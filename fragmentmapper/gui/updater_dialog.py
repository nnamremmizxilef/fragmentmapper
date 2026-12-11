"""Interactive, opt-in GitHub update dialog for FragmentMapper.

FragmentMapper runs completely offline by default; this dialog only contacts
GitHub when explicitly opened by the user via Help -> Check for Updates.
"""
from __future__ import annotations

from pathlib import Path
from typing import Optional

from PySide6.QtCore import Qt, QThread, QUrl, Signal
from PySide6.QtGui import QDesktopServices
from PySide6.QtWidgets import (
    QApplication,
    QDialog,
    QFrame,
    QHBoxLayout,
    QLabel,
    QMessageBox,
    QPlainTextEdit,
    QProgressBar,
    QPushButton,
    QSizePolicy,
    QVBoxLayout,
)

from .. import __version__
from ..core.updater import (
    GITHUB_RELEASES_URL,
    ReleaseAsset,
    UpdateCancelledError,
    UpdateCheckResult,
    check_for_updates,
    download_asset,
    format_bytes,
    git_checkout_root,
    launch_installer,
    update_git_checkout,
)
from .common import app_pixmap
from .theme import active_theme_tokens, clamp_window_to_screen, configure_resizable_window


class _CheckWorker(QThread):
    finished_check = Signal(object)  # UpdateCheckResult

    def __init__(self, current_version: str, parent=None):
        super().__init__(parent)
        self._current_version = current_version

    def run(self) -> None:
        res = check_for_updates(self._current_version)
        self.finished_check.emit(res)


class _DownloadWorker(QThread):
    progress = Signal(int, int)  # downloaded_bytes, total_bytes
    finished_path = Signal(str)
    cancelled = Signal()
    failed = Signal(str)

    def __init__(
        self,
        asset: ReleaseAsset,
        release_assets: Optional[list[ReleaseAsset]] = None,
        parent=None,
    ):
        super().__init__(parent)
        self._asset = asset
        self._release_assets = release_assets
        self._cancel = False

    def cancel(self) -> None:
        self._cancel = True

    def run(self) -> None:
        try:
            out = download_asset(
                self._asset,
                progress_cb=lambda d, t: self.progress.emit(int(d), int(t)),
                is_cancelled=lambda: self._cancel,
                release_assets=self._release_assets,
            )
            self.finished_path.emit(str(out))
        except UpdateCancelledError:
            self.cancelled.emit()
        except Exception as exc:
            self.failed.emit(str(exc))


class UpdateDialog(QDialog):
    """Check GitHub for newer FragmentMapper releases and install updates."""

    def __init__(self, parent=None, *, auto_check: bool = True):
        super().__init__(parent)
        configure_resizable_window(self)
        self.setWindowTitle("Check for Updates — FragmentMapper")
        self.setMinimumWidth(640)
        clamp_window_to_screen(self, 680, 440, min_w=640, min_h=380)

        self._result: Optional[UpdateCheckResult] = None
        self._check_worker: Optional[_CheckWorker] = None
        self._dl_worker: Optional[_DownloadWorker] = None
        self._git_root: Optional[Path] = git_checkout_root()

        tok = active_theme_tokens()
        lay = QVBoxLayout(self)
        lay.setContentsMargins(22, 20, 22, 18)
        lay.setSpacing(12)

        # Header
        hdr = QHBoxLayout()
        hdr.setSpacing(14)
        ic_lbl = QLabel()
        pm = app_pixmap(52)
        pm.setDevicePixelRatio(2)
        ic_lbl.setPixmap(pm)
        ic_lbl.setFixedSize(52, 52)
        hdr.addWidget(ic_lbl)

        title_col = QVBoxLayout()
        title_col.setSpacing(3)
        self.title_lbl = QLabel(
            f"<div style='font-size:16px; font-weight:700; color:{tok['text']};'>FragmentMapper Updates</div>"
            f"<div style='color:{tok['text_secondary']}; font-size:12px;'>"
            f"Installed version: <b>v{__version__}</b> &nbsp;&middot;&nbsp; Offline-first (checks GitHub only on request)</div>"
        )
        self.title_lbl.setWordWrap(True)
        title_col.addWidget(self.title_lbl)
        hdr.addLayout(title_col, 1)
        lay.addLayout(hdr)

        # Status card
        self.status_card = QFrame()
        self.status_card.setObjectName("UpdateStatusCard")
        self.status_card.setStyleSheet(
            f"QFrame#UpdateStatusCard {{ background:{tok['bg_card']}; "
            f"border:1px solid {tok['border']}; border-radius:8px; }}"
        )
        card_lay = QVBoxLayout(self.status_card)
        card_lay.setContentsMargins(14, 12, 14, 12)
        card_lay.setSpacing(6)

        self.status_lbl = QLabel("Checking GitHub for newer releases...")
        self.status_lbl.setWordWrap(True)
        self.status_lbl.setTextFormat(Qt.RichText)
        card_lay.addWidget(self.status_lbl)

        self.asset_lbl = QLabel("")
        self.asset_lbl.setWordWrap(True)
        self.asset_lbl.setStyleSheet(f"color:{tok['text_secondary']}; font-size:12px;")
        self.asset_lbl.setVisible(False)
        card_lay.addWidget(self.asset_lbl)

        self.progress_bar = QProgressBar()
        self.progress_bar.setRange(0, 0)
        self.progress_bar.setTextVisible(True)
        self.progress_bar.setFixedHeight(18)
        card_lay.addWidget(self.progress_bar)

        self.progress_lbl = QLabel("")
        self.progress_lbl.setStyleSheet(f"color:{tok['text_muted']}; font-size:11px;")
        self.progress_lbl.setVisible(False)
        card_lay.addWidget(self.progress_lbl)

        lay.addWidget(self.status_card)

        # Release notes box (shown when a release is found)
        self.notes_hdr = QLabel("<b>Release Notes</b>")
        self.notes_hdr.setVisible(False)
        lay.addWidget(self.notes_hdr)

        self.notes_edit = QPlainTextEdit()
        self.notes_edit.setReadOnly(True)
        self.notes_edit.setVisible(False)
        self.notes_edit.setMinimumHeight(120)
        lay.addWidget(self.notes_edit, 1)

        # Action buttons
        btn_row = QHBoxLayout()
        btn_row.setSpacing(8)

        self.btn_web = QPushButton("GitHub Releases")
        self.btn_web.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
        self.btn_web.setToolTip("Open the FragmentMapper Releases page on GitHub in your default web browser.")
        self.btn_web.clicked.connect(self._open_release_page)
        btn_row.addWidget(self.btn_web)

        self.btn_recheck = QPushButton("Check Again")
        self.btn_recheck.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
        self.btn_recheck.setToolTip("Re-check GitHub for the latest FragmentMapper version.")
        self.btn_recheck.clicked.connect(self.start_check)
        self.btn_recheck.setVisible(False)
        btn_row.addWidget(self.btn_recheck)

        btn_row.addStretch(1)

        self.btn_git_pull = QPushButton("Git Pull")
        self.btn_git_pull.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
        self.btn_git_pull.setToolTip(
            "Fast-forward this source repository with 'git pull --ff-only' (requires a clean working tree)."
        )
        self.btn_git_pull.clicked.connect(self._run_git_update)
        self.btn_git_pull.setVisible(False)
        btn_row.addWidget(self.btn_git_pull)

        self.btn_install = QPushButton("Download && Install")
        self.btn_install.setObjectName("PrimaryButton")
        self.btn_install.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
        self.btn_install.setToolTip("Download the installer for your system and launch it to update FragmentMapper.")
        self.btn_install.clicked.connect(self._start_download)
        self.btn_install.setVisible(False)
        btn_row.addWidget(self.btn_install)

        self.btn_cancel_dl = QPushButton("Cancel Download")
        self.btn_cancel_dl.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
        self.btn_cancel_dl.clicked.connect(self._cancel_download)
        self.btn_cancel_dl.setVisible(False)
        btn_row.addWidget(self.btn_cancel_dl)

        self.btn_close = QPushButton("Close")
        self.btn_close.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
        self.btn_close.clicked.connect(self.reject)
        btn_row.addWidget(self.btn_close)

        lay.addLayout(btn_row)

        if auto_check:
            self.start_check()

    # ------------------------------------------------------------ checking
    def start_check(self) -> None:
        if self._check_worker is not None and self._check_worker.isRunning():
            return
        tok = active_theme_tokens()
        self.status_card.setStyleSheet(
            f"QFrame#UpdateStatusCard {{ background:{tok['bg_card']}; "
            f"border:1px solid {tok['border']}; border-radius:8px; }}"
        )
        self.status_lbl.setText("Checking GitHub for newer releases...")
        self.asset_lbl.setVisible(False)
        self.progress_bar.setRange(0, 0)
        self.progress_bar.setVisible(True)
        self.progress_lbl.setVisible(False)
        self.notes_hdr.setVisible(False)
        self.notes_edit.setVisible(False)
        self.btn_install.setVisible(False)
        self.btn_git_pull.setVisible(False)
        self.btn_recheck.setVisible(False)

        w = _CheckWorker(__version__, self)
        w.finished_check.connect(self.display_result)
        self._check_worker = w
        w.start()

    def display_result(self, result: UpdateCheckResult) -> None:
        self._result = result
        tok = active_theme_tokens()
        self.progress_bar.setVisible(False)
        self.progress_lbl.setVisible(False)
        self.btn_recheck.setVisible(True)

        is_dark = bool(tok.get("dark", False))
        warn_col = "#FF9F0A" if is_dark else "#B25E09"
        ok_col = "#34C759" if is_dark else "#1E7E34"

        if result.error:
            self.status_card.setStyleSheet(
                f"QFrame#UpdateStatusCard {{ background:{tok['bg_card']}; "
                f"border:1px solid {warn_col}; border-radius:8px; }}"
            )
            err_html = result.error.replace("\n", "<br>")
            self.status_lbl.setText(
                f"<b style='color:{warn_col};'>Unable to check for updates</b><br>"
                f"<span style='color:{tok['text_secondary']};'>{err_html}</span>"
            )
            self.asset_lbl.setVisible(False)
            self.notes_hdr.setVisible(False)
            self.notes_edit.setVisible(False)
            self.btn_install.setVisible(False)
            self.btn_git_pull.setVisible(False)
            return

        if result.latest is None:
            self.status_lbl.setText(
                f"<b>No published releases found on GitHub yet.</b><br>"
                f"<span style='color:{tok['text_secondary']};'>Current version: v{result.current_version}</span>"
            )
            return

        rel = result.latest
        pub_date = rel.published_at[:10] if rel.published_at else ""
        date_suffix = f" &nbsp;&middot;&nbsp; Released {pub_date}" if pub_date else ""

        if result.update_available:
            self.status_card.setStyleSheet(
                f"QFrame#UpdateStatusCard {{ background:{tok['accent_tint']}; "
                f"border:1px solid {tok['accent']}; border-radius:8px; }}"
            )
            self.status_lbl.setText(
                f"<b style='font-size:13px; color:{tok['accent']};'>"
                f"A new version of FragmentMapper is available: v{rel.version}</b>"
                f"<span style='color:{tok['text_secondary']};'>{date_suffix}</span><br>"
                f"<span style='color:{tok['text_secondary']};'>You are currently running v{result.current_version}.</span>"
            )
            asset = result.recommended_asset
            if asset is not None:
                size_str = f" ({format_bytes(asset.size)})" if asset.size > 0 else ""
                self.asset_lbl.setText(f"Installer package for this system: {asset.name}{size_str}")
                self.asset_lbl.setVisible(True)
                self.btn_install.setText("Download && Install")
                self.btn_install.setEnabled(True)
                self.btn_install.setVisible(True)
            else:
                self.asset_lbl.setText(
                    "No pre-built binary installer for this OS/architecture is attached to this release yet. "
                    "Use 'Open GitHub Releases' to inspect available files."
                )
                self.asset_lbl.setVisible(True)
                self.btn_install.setVisible(False)

            self.btn_git_pull.setVisible(self._git_root is not None)
        else:
            self.status_card.setStyleSheet(
                f"QFrame#UpdateStatusCard {{ background:{tok['bg_card']}; "
                f"border:1px solid {ok_col}; border-radius:8px; }}"
            )
            self.status_lbl.setText(
                f"<b style='color:{ok_col};'>You are up to date.</b><br>"
                f"<span style='color:{tok['text_secondary']};'>"
                f"FragmentMapper v{result.current_version} matches the latest GitHub release "
                f"(v{rel.version}{date_suffix}).</span>"
            )
            self.asset_lbl.setVisible(False)
            self.btn_install.setVisible(False)
            self.btn_git_pull.setVisible(False)

        if rel.body:
            self.notes_hdr.setText(f"<b>Release Notes — {rel.name or rel.tag_name}</b>")
            self.notes_hdr.setVisible(True)
            self.notes_edit.setPlainText(rel.body)
            self.notes_edit.setVisible(True)
        else:
            self.notes_hdr.setVisible(False)
            self.notes_edit.setVisible(False)

    # ------------------------------------------------------------ installing
    def _start_download(self) -> None:
        if not self._result or not self._result.recommended_asset:
            return
        asset = self._result.recommended_asset
        self.btn_install.setEnabled(False)
        self.btn_recheck.setEnabled(False)
        self.btn_git_pull.setEnabled(False)
        self.btn_cancel_dl.setVisible(True)
        self.progress_bar.setVisible(True)
        self.progress_bar.setRange(0, 100 if asset.size > 0 else 0)
        self.progress_bar.setValue(0)
        self.progress_lbl.setText(f"Downloading {asset.name}...")
        self.progress_lbl.setVisible(True)

        rel_assets = self._result.latest.assets if (self._result and self._result.latest) else None
        w = _DownloadWorker(asset, release_assets=rel_assets, parent=self)
        w.progress.connect(self._on_download_progress)
        w.finished_path.connect(self._on_download_done)
        w.cancelled.connect(self._on_download_cancelled)
        w.failed.connect(self._on_download_failed)
        self._dl_worker = w
        w.start()

    def _on_download_progress(self, downloaded: int, total: int) -> None:
        if total > 0:
            pct = min(100, int(downloaded * 100 / total))
            self.progress_bar.setRange(0, 100)
            self.progress_bar.setValue(pct)
            self.progress_lbl.setText(f"Downloaded {format_bytes(downloaded)} / {format_bytes(total)} ({pct}%)")
        else:
            self.progress_bar.setRange(0, 0)
            self.progress_lbl.setText(f"Downloaded {format_bytes(downloaded)}...")

    def _reset_download_ui(self) -> None:
        self.btn_cancel_dl.setVisible(False)
        self.btn_install.setEnabled(True)
        self.btn_recheck.setEnabled(True)
        self.btn_git_pull.setEnabled(True)
        self.progress_bar.setVisible(False)

    def _cancel_download(self) -> None:
        if self._dl_worker is not None and self._dl_worker.isRunning():
            self.progress_lbl.setText("Cancelling download...")
            self._dl_worker.cancel()

    def _on_download_cancelled(self) -> None:
        self._reset_download_ui()
        self.progress_lbl.setText("Download cancelled.")

    def _on_download_failed(self, msg: str) -> None:
        self._reset_download_ui()
        self.progress_lbl.setText("Download failed.")
        QMessageBox.warning(
            self,
            "Update Download Failed",
            f"Could not download the update installer:\n\n{msg}\n\n"
            "You can also download it manually from GitHub Releases.",
        )

    def _on_download_done(self, file_path: str) -> None:
        self._reset_download_ui()
        self.progress_lbl.setText(f"Saved to {file_path}")
        ok, msg, suggest_quit = launch_installer(Path(file_path))
        if not ok:
            QMessageBox.warning(self, "Could Not Open Installer", msg)
            return

        if suggest_quit:
            ans = QMessageBox.question(
                self,
                "Update Ready to Install",
                f"{msg}\n\nQuit FragmentMapper now to complete the installation?",
                QMessageBox.Yes | QMessageBox.No,
                QMessageBox.Yes,
            )
            if ans == QMessageBox.Yes:
                self.accept()
                app = QApplication.instance()
                if app is not None:
                    app.quit()
        else:
            QMessageBox.information(self, "Update Downloaded", msg)

    def _run_git_update(self) -> None:
        if self._git_root is None:
            return
        self.btn_git_pull.setEnabled(False)
        ok, msg = update_git_checkout(self._git_root)
        self.btn_git_pull.setEnabled(True)
        if ok:
            QMessageBox.information(self, "Repository Updated", msg)
        else:
            QMessageBox.warning(self, "Git Update Could Not Complete", msg)

    def _open_release_page(self) -> None:
        url = self._result.latest.html_url if (self._result and self._result.latest) else GITHUB_RELEASES_URL
        QDesktopServices.openUrl(QUrl(url))

    def reject(self) -> None:
        if self._dl_worker is not None and self._dl_worker.isRunning():
            self._dl_worker.cancel()
            self._dl_worker.wait(2500)
        if self._check_worker is not None and self._check_worker.isRunning():
            try:
                self._check_worker.finished_check.disconnect()
            except Exception:
                pass
            self._check_worker.wait(1000)
        super().reject()
