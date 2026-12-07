"""Entry point: `python -m fragmentmapper` or the packaged desktop application."""
from __future__ import annotations

import os
import sys


def default_archive_path() -> str:
    return os.path.join(os.path.expanduser("~"), "FragmentMapper", "archive.sqlite")


def main() -> None:
    if sys.platform == "win32":
        try:
            import ctypes

            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("io.github.nnamremmizxilef.fragmentmapper")
        except Exception:
            pass

    from PySide6.QtCore import QCoreApplication, QSettings, Qt
    from PySide6.QtWidgets import QApplication

    QCoreApplication.setOrganizationName("FragmentMapper")
    QCoreApplication.setApplicationName("FragmentMapper")
    QApplication.setHighDpiScaleFactorRoundingPolicy(
        Qt.HighDpiScaleFactorRoundingPolicy.PassThrough
    )

    app = QApplication(sys.argv)

    from .core.archive import Archive
    from .gui.common import app_icon
    from .gui.main_window import MainWindow
    from .gui.theme import apply_desktop_theme

    apply_desktop_theme(app)
    app.setWindowIcon(app_icon())

    path = (
        QSettings().value("archive_path", "")
        or os.environ.get("FRAGMENTMAPPER_ARCHIVE")
        or default_archive_path()
    )
    archive = Archive(str(path))
    w = MainWindow(archive)
    w.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
