"""Headless GUI smoke tests verifying main window, plot viewer, size match editor, and panel manager."""
from __future__ import annotations

import os
import sys

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtWidgets import QApplication

from fragmentmapper.core.archive import Archive
from fragmentmapper.core.mockdata import load_demo_project
from fragmentmapper.gui.library import LibraryManager
from fragmentmapper.gui.main_window import MainWindow
from fragmentmapper.gui.plotwindow import PlotWindow
from fragmentmapper.gui.sizematch import SizeMatchEditor
from fragmentmapper.gui.theme import apply_macos_pubr_theme


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance() or QApplication(sys.argv[:1])
    apply_macos_pubr_theme(app)
    return app


def test_gui_end_to_end_offline(tmp_path, qapp):
    ar = Archive(str(tmp_path / "gui_demo.sqlite"))
    info = load_demo_project(ar)
    pid = info["project_id"]

    win = MainWindow(ar)
    win.open_project(pid)
    qapp.processEvents()
    assert win.sm.rowCount() == 8
    assert win.gm.rowCount() == 64
    assert any(r["match"] == "Mismatch" for r in win.gm.rows)

    # Samples Plot window + Undo/Redo manual rename
    pw = PlotWindow(ar, win.an, pid, win.sm.rows[:4], win.undo, marker="Fsyl_02")
    qapp.processEvents()
    assert len(pw.panes) == 4
    pane0 = pw.panes[0]
    if "Fsyl_02" in pane0.calls and pane0.calls["Fsyl_02"].alleles:
        orig_allele = pane0.calls["Fsyl_02"].alleles[0].allele
        pw.rename_allele(pane0, "Fsyl_02", 0, "192")
        assert pw.panes[0].calls["Fsyl_02"].alleles[0].allele == "192"
        win.undo.undo()
        assert pw.panes[0].calls["Fsyl_02"].alleles[0].allele == orig_allele
    pw.close()

    # Size Match Editor
    sm = SizeMatchEditor(ar, win.an, pid, win.sm.rows[:2])
    qapp.processEvents()
    assert sm.cur is not None and len(sm.cur["scans"]) == 15
    sm.close()

    # Panel & Method Manager
    lm = LibraryManager(ar, lambda: pid, tab=0)
    qapp.processEvents()
    assert lm.pm.mt.rowCount() == 8
    lm.close()
    win.close()
