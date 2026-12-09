#!/usr/bin/env python3
"""Reproducible downloader for open-access external .fsa / .hid validation datasets.

Downloads peer-reviewed, publicly archived capillary-electrophoresis datasets into
the git-ignored ``validation_data/`` directory so FragmentMapper's validation and
benchmarking suite can be reproduced independently from raw trace files without
requiring authentication tokens.

Datasets fetched (7 independent open-access studies / sources):
  1. Banayo et al. (2023) — Philippine Pigs diploid SSRs (Zenodo 8411768 / DOI 10.5061/dryad.b8gtht7gg)
  2. Lasala et al. (2018) — SW Florida Loggerhead Turtles 2013-2015 diploid SSRs (Zenodo 4931876 / DOI 10.5061/dryad.q2kf0)
  3. Lasala et al. (2020) — Loggerhead Turtles 2016 Repeat Nests diploid SSRs (Zenodo 4025140 / DOI 10.5061/dryad.t38b3k2)
  4. Vašek et al. (2017) — Plukenetia volubilis AFLP Genotyping Error Study (Zenodo 4955902 / DOI 10.5061/dryad.j702j)
  5. Poelchau & Hamrick (2012) — Central American Trees AFLP (Zenodo 4968164 / DOI 10.5061/dryad.jr421)
  6. Kuesters et al. (2025) — pooledpeaks multi-allele Schistosoma .fsa traces (DOI 10.21105/joss.07853)
  7. NCBI OSIRIS Public-Domain 6-Dye .hid CE Validation Traces (GitHub ncbi/osiris)
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import ssl
import sys
import tarfile
import urllib.parse
import urllib.request
import zipfile
from pathlib import Path
from typing import Dict, Iterable, List, Optional

ROOT = Path(__file__).resolve().parents[1]
DATA_ROOT = ROOT / "validation_data"
MANIFEST_PATH = ROOT / "benchmarks" / "dataset_manifest.sha256"
UA = "FragmentMapper-Validation/0.4.0"
POOLEDPEAKS_COMMIT = "21a777add1b4d4286d3c43a182590ff0765e6a42"
OSIRIS_COMMIT = "362c0ec02f07efde3f38bdbb2bc3dc87b4108e1a"


def _ctx() -> ssl.SSLContext:
    return ssl.create_default_context()


def _get_json(url: str, timeout: float = 30.0):
    req = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=timeout, context=_ctx()) as resp:
        return json.loads(resp.read().decode("utf-8", errors="replace"))


def _download_file(url: str, dest: Path, timeout: float = 180.0) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    part = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=timeout, context=_ctx()) as resp:
        with open(part, "wb") as fh:
            shutil.copyfileobj(resp, fh, length=131072)
    os.replace(part, dest)
    return dest


def _extract_archive(archive_path: Path, out_dir: Path) -> None:
    marker = out_dir / f".extracted_{archive_path.name}"
    if marker.exists():
        return
    out_dir.mkdir(parents=True, exist_ok=True)
    lname = archive_path.name.lower()
    if lname.endswith(".zip"):
        with zipfile.ZipFile(archive_path, "r") as zf:
            zf.extractall(out_dir)
    elif lname.endswith((".tar.gz", ".tgz", ".tar")):
        with tarfile.open(archive_path, "r:*") as tf:
            tf.extractall(out_dir, filter="data")
    # Also unpack any nested zip archives (one level deep) if present
    for nested in list(out_dir.rglob("*.zip")):
        if "__MACOSX" in nested.parts:
            continue
        sub_marker = nested.parent / f".extracted_{nested.name}"
        if not sub_marker.exists():
            try:
                with zipfile.ZipFile(nested, "r") as nzf:
                    nzf.extractall(nested.parent / nested.stem)
                sub_marker.write_text("ok\n", encoding="utf-8")
            except zipfile.BadZipFile:
                pass
    marker.write_text("ok\n", encoding="utf-8")


def _count_traces(folder: Path) -> tuple[int, int]:
    fsas = [
        p for p in folder.rglob("*")
        if p.is_file() and p.suffix.lower() == ".fsa" and "__MACOSX" not in p.parts and not p.name.startswith("._")
    ]
    hids = [
        p for p in folder.rglob("*")
        if p.is_file() and p.suffix.lower() == ".hid" and "__MACOSX" not in p.parts and not p.name.startswith("._")
    ]
    return len(fsas), len(hids)


def fetch_zenodo_record(
    slug: str,
    record_id: int,
    *,
    include_only: Optional[Iterable[str]] = None,
) -> Path:
    ds_dir = DATA_ROOT / slug
    ds_dir.mkdir(parents=True, exist_ok=True)
    print(f"\n==> [{slug}] Querying Zenodo record {record_id}...")
    rec = _get_json(f"https://zenodo.org/api/records/{record_id}")
    doi = rec.get("doi", f"zenodo.{record_id}")
    print(f"    DOI: {doi} | {rec.get('metadata', {}).get('title', '')[:80]}")
    want_set = set(include_only) if include_only else None
    for f in rec.get("files", []):
        key = str(f["key"])
        if want_set is not None and key not in want_set:
            continue
        dl_url = f["links"]["self"]
        dest = ds_dir / Path(key).name
        size_mb = float(f.get("size", 0)) / (1024 * 1024)
        if not dest.exists():
            print(f"    Downloading {dest.name} ({size_mb:.2f} MB)...")
            _download_file(dl_url, dest)
        if dest.name.lower().endswith((".zip", ".tar.gz", ".tgz")):
            print(f"    Extracting {dest.name}...")
            _extract_archive(dest, ds_dir / "extracted")
    n_fsa, n_hid = _count_traces(ds_dir)
    print(f"    Ready: {n_fsa} .fsa, {n_hid} .hid in {ds_dir}")
    return ds_dir


def fetch_pooledpeaks() -> Path:
    ds_dir = DATA_ROOT / "kuesters2025_pooledpeaks"
    ds_dir.mkdir(parents=True, exist_ok=True)
    print(f"\n==> [kuesters2025_pooledpeaks] Downloading GitHub kmkuesters/pooledpeaks@{POOLEDPEAKS_COMMIT[:10]} inst/extdata...")
    items = _get_json(f"https://api.github.com/repos/kmkuesters/pooledpeaks/contents/inst/extdata?ref={POOLEDPEAKS_COMMIT}")
    for it in items:
        if it.get("type") != "file" or not it.get("download_url"):
            continue
        dest = ds_dir / it["name"]
        if not dest.exists():
            _download_file(it["download_url"], dest)
    n_fsa, n_hid = _count_traces(ds_dir)
    print(f"    Ready: {n_fsa} .fsa, {n_hid} .hid in {ds_dir}")
    return ds_dir


def fetch_osiris_hid() -> Path:
    ds_dir = DATA_ROOT / "ncbi_osiris_hid"
    ds_dir.mkdir(parents=True, exist_ok=True)
    print(f"\n==> [ncbi_osiris_hid] Downloading public-domain 6-dye .hid traces from NCBI OSIRIS@{OSIRIS_COMMIT[:10]}...")
    folder = "osiris/docs/TestAnalysis/GlobalFilerHID"
    items = _get_json(f"https://api.github.com/repos/ncbi/osiris/contents/{folder}?ref={OSIRIS_COMMIT}")
    for it in items:
        if it.get("type") != "file" or not it.get("download_url"):
            continue
        name = str(it["name"])
        if not name.lower().endswith(".hid"):
            continue
        dest = ds_dir / name
        if not dest.exists():
            _download_file(it["download_url"], dest)
    n_fsa, n_hid = _count_traces(ds_dir)
    print(f"    Ready: {n_fsa} .fsa, {n_hid} .hid in {ds_dir}")
    return ds_dir


def _file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(131072), b""):
            h.update(chunk)
    return h.hexdigest()


def load_manifest_checksums(manifest_path: Path = MANIFEST_PATH) -> Dict[str, str]:
    out: Dict[str, str] = {}
    if not manifest_path.exists():
        return out
    for raw in manifest_path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split(None, 1)
        if len(parts) == 2 and len(parts[0]) == 64:
            out[parts[1].strip()] = parts[0].lower()
    return out


def verify_dataset_checksums(
    data_root: Path = DATA_ROOT,
    manifest_path: Path = MANIFEST_PATH,
    *,
    only_slugs: Optional[Iterable[str]] = None,
) -> tuple[int, List[str]]:
    """Verify downloaded validation files against ``dataset_manifest.sha256``."""
    expected = load_manifest_checksums(manifest_path)
    slug_set = set(only_slugs) if only_slugs else None
    verified = 0
    errors: List[str] = []
    for rel, exp_sha in sorted(expected.items()):
        slug = rel.split("/", 1)[0]
        if slug_set is not None and slug not in slug_set:
            continue
        fp = data_root / rel
        if not fp.exists():
            errors.append(f"MISSING: {rel}")
            continue
        actual = _file_sha256(fp)
        if actual != exp_sha:
            errors.append(f"SHA-256 MISMATCH: {rel} (expected {exp_sha[:12]}..., got {actual[:12]}...)")
        else:
            verified += 1
    return verified, errors


def main() -> None:
    ap = argparse.ArgumentParser(description="Download and verify open-access external .fsa/.hid validation datasets.")
    ap.add_argument(
        "--only",
        nargs="*",
        default=None,
        help="Optional subset: pigs, turtles13, turtles16, plukenetia_aflp, trees_aflp, pooledpeaks, osiris_hid",
    )
    ap.add_argument(
        "--verify-only",
        action="store_true",
        help="Only verify local files in validation_data/ against benchmarks/dataset_manifest.sha256",
    )
    ap.add_argument(
        "--skip-verify",
        action="store_true",
        help="Skip automatic SHA-256 verification after downloading",
    )
    args = ap.parse_args()
    sel = set(args.only) if args.only else {
        "pigs",
        "turtles13",
        "turtles16",
        "plukenetia_aflp",
        "trees_aflp",
        "pooledpeaks",
        "osiris_hid",
    }
    slug_map = {
        "pigs": "banayo2023_pigs",
        "turtles13": "florida_turtles_2013_2015",
        "turtles16": "florida_turtles_2016_repeats",
        "plukenetia_aflp": "plukenetia_aflp",
        "trees_aflp": "poelchau2012_trees_aflp",
        "pooledpeaks": "kuesters2025_pooledpeaks",
        "osiris_hid": "ncbi_osiris_hid",
    }
    target_slugs = [slug_map[k] for k in sel if k in slug_map]

    if not args.verify_only:
        DATA_ROOT.mkdir(parents=True, exist_ok=True)
        if "pigs" in sel:
            fetch_zenodo_record("banayo2023_pigs", 8411768)
        if "turtles13" in sel:
            fetch_zenodo_record("florida_turtles_2013_2015", 4931876)
        if "turtles16" in sel:
            fetch_zenodo_record("florida_turtles_2016_repeats", 4025140)
        if "plukenetia_aflp" in sel:
            fetch_zenodo_record("plukenetia_aflp", 4955902)
        if "trees_aflp" in sel:
            fetch_zenodo_record(
                "poelchau2012_trees_aflp",
                4968164,
                include_only=["b.simaruba.tar.gz", "aflp_profiles_by_species_genalex.xlsx"],
            )
        if "pooledpeaks" in sel:
            fetch_pooledpeaks()
        if "osiris_hid" in sel:
            fetch_osiris_hid()

    total_fsa, total_hid = _count_traces(DATA_ROOT)
    print(f"\n==> Inventory: {total_fsa:,} .fsa files and {total_hid:,} .hid files in {DATA_ROOT}")

    if not args.skip_verify:
        n_ok, errs = verify_dataset_checksums(DATA_ROOT, MANIFEST_PATH, only_slugs=target_slugs)
        if errs:
            print(f"ERROR: Dataset SHA-256 verification failed ({n_ok} ok, {len(errs)} error(s)):", file=sys.stderr)
            for e in errs:
                print(f"  - {e}", file=sys.stderr)
            sys.exit(1)
        print(f"==> SHA-256 checksum verification PASSED for all {n_ok} manifest file(s).")


if __name__ == "__main__":
    main()
