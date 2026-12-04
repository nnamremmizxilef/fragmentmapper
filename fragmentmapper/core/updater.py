"""Offline-safe GitHub release checker and updater for FragmentMapper.

FragmentMapper operates completely offline by default: this module makes zero
network requests unless the user explicitly invokes ``check_for_updates()`` or
``download_asset()`` from Help -> Check for Updates.
"""
from __future__ import annotations

import json
import os
import platform
import re
import ssl
import subprocess
import sys
import tempfile
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Optional

from .. import __version__

GITHUB_OWNER = "nnamremmizxilef"
GITHUB_REPO = "fragmentmapper"
GITHUB_REPO_URL = f"https://github.com/{GITHUB_OWNER}/{GITHUB_REPO}"
GITHUB_RELEASES_URL = f"{GITHUB_REPO_URL}/releases"
GITHUB_LATEST_API = f"https://api.github.com/repos/{GITHUB_OWNER}/{GITHUB_REPO}/releases/latest"
GITHUB_RELEASES_API = f"https://api.github.com/repos/{GITHUB_OWNER}/{GITHUB_REPO}/releases?per_page=10"
GITHUB_TAGS_API = f"https://api.github.com/repos/{GITHUB_OWNER}/{GITHUB_REPO}/tags?per_page=20"


class UpdateCancelledError(RuntimeError):
    """Raised when the user cancels an in-progress update download."""


@dataclass
class ReleaseAsset:
    name: str
    download_url: str
    size: int = 0
    content_type: str = ""


@dataclass
class ReleaseInfo:
    version: str
    tag_name: str
    name: str
    body: str
    html_url: str
    published_at: str = ""
    prerelease: bool = False
    assets: list[ReleaseAsset] = field(default_factory=list)


@dataclass
class UpdateCheckResult:
    current_version: str
    latest: Optional[ReleaseInfo] = None
    update_available: bool = False
    recommended_asset: Optional[ReleaseAsset] = None
    error: str = ""


_SEMVER_RE = re.compile(r"^\s*[vV]?(\d+(?:\.\d+)*)(?:[-._+]?([0-9A-Za-z.-]+))?\s*$")


def normalize_version(version_str: str) -> str:
    """Strip a leading 'v'/'V' and surrounding whitespace."""
    s = (version_str or "").strip()
    if s[:1] in ("v", "V") and len(s) > 1 and s[1].isdigit():
        return s[1:]
    return s


def parse_version_key(version_str: str) -> tuple[tuple[int, ...], int, str]:
    """Return a comparable tuple ``(numeric_parts, is_final, prerelease_tag)``."""
    m = _SEMVER_RE.match(version_str or "")
    if not m:
        return ((0,), 0, (version_str or "").strip().lower())
    nums = tuple(int(p) for p in m.group(1).split("."))
    pre = (m.group(2) or "").strip().lower()
    is_final = 0 if pre else 1
    return (nums, is_final, pre)


def is_newer_version(candidate: str, current: str) -> bool:
    """Return True if *candidate* represents a strictly newer version than *current*."""
    c_nums, c_fin, c_pre = parse_version_key(candidate)
    cur_nums, cur_fin, cur_pre = parse_version_key(current)
    n = max(len(c_nums), len(cur_nums))
    c_pad = c_nums + (0,) * (n - len(c_nums))
    cur_pad = cur_nums + (0,) * (n - len(cur_nums))
    return (c_pad, c_fin, c_pre) > (cur_pad, cur_fin, cur_pre)


def format_bytes(size: int) -> str:
    """Format a byte count into human-readable units."""
    if size <= 0:
        return "0 B"
    for unit in ("B", "KB", "MB", "GB"):
        if size < 1024 or unit == "GB":
            return f"{size:.1f} {unit}" if unit != "B" else f"{int(size)} B"
        size = size / 1024.0
    return f"{size:.1f} GB"


def _normalize_arch(arch: Optional[str] = None) -> str:
    raw = (arch or platform.machine() or "").strip().lower()
    if raw in ("arm64", "aarch64"):
        return "arm64"
    if raw in ("x86_64", "amd64", "x64", "intel"):
        return "x86_64"
    return raw


def select_platform_asset(
    assets: list[ReleaseAsset],
    platform_name: Optional[str] = None,
    arch: Optional[str] = None,
) -> Optional[ReleaseAsset]:
    """Choose the best downloadable installer asset for the current OS & CPU."""
    if not assets:
        return None
    plat = (platform_name or sys.platform).lower()
    norm_arch = _normalize_arch(arch)

    if plat.startswith("win"):
        setup_exes = [a for a in assets if a.name.lower().endswith(".exe") and "setup" in a.name.lower()]
        if setup_exes:
            return setup_exes[0]
        any_exes = [a for a in assets if a.name.lower().endswith(".exe")]
        if any_exes:
            return any_exes[0]
        win_zips = [
            a for a in assets
            if a.name.lower().endswith(".zip") and ("win" in a.name.lower() or "portable" in a.name.lower())
        ]
        return win_zips[0] if win_zips else None

    if plat == "darwin":
        dmgs = [a for a in assets if a.name.lower().endswith(".dmg")]
        if not dmgs:
            return None
        if norm_arch == "arm64":
            for predicate in (
                lambda n: "arm64" in n or "aarch64" in n,
                lambda n: "universal" in n,
                lambda n: "x86_64" not in n and "intel" not in n and "amd64" not in n,
                lambda _n: True,
            ):
                for a in dmgs:
                    if predicate(a.name.lower()):
                        return a
        elif norm_arch == "x86_64":
            for predicate in (
                lambda n: "x86_64" in n or "intel" in n or "amd64" in n,
                lambda n: "universal" in n,
                lambda n: "arm64" not in n and "aarch64" not in n,
            ):
                for a in dmgs:
                    if predicate(a.name.lower()):
                        return a
            # Do not hand an Apple Silicon-only .dmg to an Intel Mac
            return None
        return dmgs[0]

    # Linux / other POSIX
    for ext in (".appimage", ".deb", ".rpm", ".tar.gz"):
        matches = [a for a in assets if a.name.lower().endswith(ext)]
        if matches:
            return matches[0]
    return None


def _ssl_context() -> ssl.SSLContext:
    ctx = ssl.create_default_context()
    try:
        stats = ctx.cert_store_stats()
        if stats.get("x509_ca", 0) > 0:
            return ctx
    except Exception:
        pass
    try:
        import certifi  # type: ignore
        return ssl.create_default_context(cafile=certifi.where())
    except Exception:
        return ctx


def _http_get_json(url: str, current_version: str, timeout: float = 10.0):
    req = urllib.request.Request(
        url,
        headers={
            "Accept": "application/vnd.github+json",
            "User-Agent": f"FragmentMapper/{current_version}",
            "X-GitHub-Api-Version": "2022-11-28",
        },
    )
    with urllib.request.urlopen(req, timeout=timeout, context=_ssl_context()) as resp:
        return json.loads(resp.read().decode("utf-8", errors="replace"))


def _parse_release_payload(data: dict) -> ReleaseInfo:
    tag = str(data.get("tag_name") or "").strip()
    assets: list[ReleaseAsset] = []
    for raw in data.get("assets") or []:
        url = str(raw.get("browser_download_url") or "").strip()
        name = str(raw.get("name") or "").strip()
        if name and url.startswith("https://"):
            assets.append(
                ReleaseAsset(
                    name=name,
                    download_url=url,
                    size=int(raw.get("size") or 0),
                    content_type=str(raw.get("content_type") or ""),
                )
            )
    return ReleaseInfo(
        version=normalize_version(tag),
        tag_name=tag,
        name=str(data.get("name") or tag or "Release").strip(),
        body=str(data.get("body") or "").strip(),
        html_url=str(data.get("html_url") or GITHUB_RELEASES_URL).strip(),
        published_at=str(data.get("published_at") or "").strip(),
        prerelease=bool(data.get("prerelease", False)),
        assets=assets,
    )


def check_for_updates(
    current_version: str = __version__,
    timeout: float = 10.0,
    platform_name: Optional[str] = None,
    arch: Optional[str] = None,
) -> UpdateCheckResult:
    """Query GitHub for the latest FragmentMapper release.

    Never raises network exceptions; any failure is captured in ``result.error``.
    """
    latest: Optional[ReleaseInfo] = None
    try:
        try:
            payload = _http_get_json(GITHUB_LATEST_API, current_version, timeout=timeout)
            if isinstance(payload, dict) and payload.get("tag_name"):
                latest = _parse_release_payload(payload)
        except urllib.error.HTTPError as exc:
            if exc.code != 404:
                raise
            # No formal non-prerelease published yet; fall back to /releases, then /tags
            releases = _http_get_json(GITHUB_RELEASES_API, current_version, timeout=timeout)
            if isinstance(releases, list):
                valid = [r for r in releases if isinstance(r, dict) and not r.get("draft") and r.get("tag_name")]
                if valid:
                    valid.sort(key=lambda r: parse_version_key(str(r.get("tag_name"))), reverse=True)
                    latest = _parse_release_payload(valid[0])
            if latest is None:
                tags = _http_get_json(GITHUB_TAGS_API, current_version, timeout=timeout)
                if isinstance(tags, list):
                    names = [str(t.get("name") or "").strip() for t in tags if isinstance(t, dict) and t.get("name")]
                    if names:
                        names.sort(key=parse_version_key, reverse=True)
                        best = names[0]
                        latest = ReleaseInfo(
                            version=normalize_version(best),
                            tag_name=best,
                            name=f"FragmentMapper {best}",
                            body="Tagged release on GitHub (no release notes attached yet).",
                            html_url=f"{GITHUB_REPO_URL}/releases/tag/{best}",
                            assets=[],
                        )
    except urllib.error.HTTPError as exc:
        if exc.code == 403:
            return UpdateCheckResult(
                current_version=current_version,
                error="GitHub API rate limit reached. Please try again later or open the GitHub Releases page in your browser.",
            )
        return UpdateCheckResult(
            current_version=current_version,
            error=f"GitHub returned HTTP {exc.code} while checking for updates.",
        )
    except urllib.error.URLError as exc:
        reason = getattr(exc, "reason", exc)
        return UpdateCheckResult(
            current_version=current_version,
            error=f"Could not reach GitHub (you appear to be offline or behind a firewall).\nDetails: {reason}",
        )
    except TimeoutError:
        return UpdateCheckResult(
            current_version=current_version,
            error="Connection to GitHub timed out. Check your internet connection and try again.",
        )
    except Exception as exc:
        return UpdateCheckResult(
            current_version=current_version,
            error=f"Update check failed: {exc}",
        )

    if latest is None:
        return UpdateCheckResult(
            current_version=current_version,
            latest=None,
            update_available=False,
        )

    avail = is_newer_version(latest.version, current_version)
    asset = select_platform_asset(latest.assets, platform_name=platform_name, arch=arch)
    return UpdateCheckResult(
        current_version=current_version,
        latest=latest,
        update_available=avail,
        recommended_asset=asset,
    )


def default_download_dir() -> Path:
    """Return the user's Downloads folder if writable, else a temp directory."""
    dl = Path.home() / "Downloads"
    try:
        if dl.is_dir() and os.access(dl, os.W_OK):
            return dl
    except Exception:
        pass
    fallback = Path(tempfile.gettempdir()) / "FragmentMapper_Updates"
    fallback.mkdir(parents=True, exist_ok=True)
    return fallback


def download_asset(
    asset: ReleaseAsset,
    dest_dir: Optional[Path] = None,
    progress_cb: Optional[Callable[[int, int], None]] = None,
    is_cancelled: Optional[Callable[[], bool]] = None,
    timeout: float = 30.0,
) -> Path:
    """Download *asset* to *dest_dir* with streaming progress and cancellation."""
    if not asset.download_url.startswith("https://"):
        raise ValueError("Refusing to download update over non-HTTPS URL.")

    target_dir = Path(dest_dir) if dest_dir is not None else default_download_dir()
    target_dir.mkdir(parents=True, exist_ok=True)
    safe_name = Path(asset.name).name
    if not safe_name or safe_name in (".", ".."):
        raise ValueError(f"Invalid asset filename: {asset.name!r}")

    target = target_dir / safe_name
    part = target_dir / f"{safe_name}.part"

    req = urllib.request.Request(
        asset.download_url,
        headers={"User-Agent": f"FragmentMapper/{__version__}"},
    )
    try:
        with urllib.request.urlopen(req, timeout=timeout, context=_ssl_context()) as resp:
            header_len = resp.headers.get("Content-Length")
            total = int(header_len) if header_len and header_len.isdigit() else int(asset.size or 0)
            downloaded = 0
            if progress_cb:
                progress_cb(0, total)
            with open(part, "wb") as fh:
                while True:
                    if is_cancelled and is_cancelled():
                        raise UpdateCancelledError("Download cancelled.")
                    chunk = resp.read(65536)
                    if not chunk:
                        break
                    fh.write(chunk)
                    downloaded += len(chunk)
                    if progress_cb:
                        progress_cb(downloaded, total)
        os.replace(part, target)
        return target
    except Exception:
        try:
            if part.exists():
                part.unlink()
        except Exception:
            pass
        raise


def launch_installer(file_path: Path) -> tuple[bool, str, bool]:
    """Open or launch a downloaded installer cleanly for the current OS.

    Returns ``(ok, user_message, suggest_quit)``.
    """
    path = Path(file_path).resolve()
    if not path.exists():
        return False, f"Downloaded file not found:\n{path}", False

    suffix = path.suffix.lower()
    if sys.platform.startswith("win"):
        if suffix == ".exe":
            try:
                os.startfile(str(path))  # type: ignore[attr-defined]
            except Exception:
                subprocess.Popen([str(path)], close_fds=True)
            return (
                True,
                f"Installer launched:\n{path}\n\n"
                "Close FragmentMapper now so the setup wizard can update the application cleanly.",
                True,
            )
        if suffix == ".zip":
            subprocess.Popen(["explorer", f"/select,{path}"])
            return (
                True,
                f"Portable update archive downloaded to:\n{path}\n\n"
                "Close FragmentMapper and extract the archive to replace your application folder.",
                False,
            )
        os.startfile(str(path.parent))  # type: ignore[attr-defined]
        return True, f"Update saved to:\n{path}", False

    if sys.platform == "darwin":
        if suffix == ".dmg":
            subprocess.Popen(["open", str(path)])
            return (
                True,
                f"Installer disk image opened:\n{path}\n\n"
                "Quit FragmentMapper, then drag the new FragmentMapper app into Applications (choose Replace).",
                True,
            )
        subprocess.Popen(["open", "-R", str(path)])
        return True, f"Update saved to:\n{path}", False

    # Linux / other
    try:
        subprocess.Popen(["xdg-open", str(path.parent)])
    except Exception:
        pass
    return True, f"Update saved to:\n{path}", False


def git_checkout_root() -> Optional[Path]:
    """Return the repository root if running from an unfrozen Git checkout, else None."""
    if getattr(sys, "frozen", False):
        return None
    candidate = Path(__file__).resolve().parents[2]
    if (candidate / ".git").exists():
        return candidate
    return None


def update_git_checkout(repo_root: Path) -> tuple[bool, str]:
    """Perform a safe fast-forward ``git pull --ff-only`` on a clean source checkout."""
    try:
        status = subprocess.run(
            ["git", "status", "--porcelain"],
            cwd=str(repo_root),
            capture_output=True,
            text=True,
            timeout=10,
        )
        if status.returncode != 0:
            return False, f"Unable to inspect Git status:\n{status.stderr.strip()}"
        if status.stdout.strip():
            return (
                False,
                "Local uncommitted changes were detected in your repository.\n"
                "Commit or stash your changes first, or download the standalone installer instead.",
            )
        pull = subprocess.run(
            ["git", "pull", "--ff-only"],
            cwd=str(repo_root),
            capture_output=True,
            text=True,
            timeout=60,
        )
        out = (pull.stdout + "\n" + pull.stderr).strip()
        if pull.returncode != 0:
            return False, f"Git pull could not fast-forward:\n{out}"
        return True, f"Repository updated successfully.\n\n{out}\n\nRestart FragmentMapper to use the updated version."
    except Exception as exc:
        return False, f"Git update failed: {exc}"
