"""Headless GUI smoke tests verifying main window, plot viewer, size match editor, and panel manager."""
from __future__ import annotations

import os
import sys

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtWidgets import QApplication

from fragmentmapper.core.archive import Archive
from fragmentmapper.core.mockdata import load_demo_project
from fragmentmapper.core.panels import load_genemapper_kit
from fragmentmapper.core.project import ProjectAnalyser
from fragmentmapper.gui.library import LibraryManager
from fragmentmapper.gui.main_window import MainWindow
from fragmentmapper.gui.plotwindow import PlotWindow
from fragmentmapper.gui.sizematch import SizeMatchEditor
from fragmentmapper.gui.theme import apply_macos_pubr_theme

D = os.environ.get("FM_TESTDATA", os.path.join(os.path.dirname(__file__), "data"))
need = pytest.mark.skipif(not os.path.isdir(D), reason="test data not downloaded")


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance() or QApplication(sys.argv[:1])
    apply_macos_pubr_theme(app)
    return app


@need
def test_gui_end_to_end(tmp_path, qapp):
    ar = Archive(str(tmp_path / "gui_test.sqlite"))
    for p in load_genemapper_kit(os.path.join(D, "AmpFLSTR_Panels_v1.txt"), os.path.join(D, "AmpFLSTR_Bins_v1.txt")):
        ar.save_panel(p)
    pid = ar.create_project("Test Run 01")
    sids = []
    for fn in sorted(os.listdir(D)):
        if fn.endswith(".fsa") and fn != "test.fsa":
            sid, _ = ar.add_file(os.path.join(D, fn))
            if sid:
                sids.append(sid)
    ar.add_to_project(pid, sids[:4], panel="Identifiler_v1", size_standard="GS500(-250)LIZ", method="Microsatellite Default")
    ProjectAnalyser(ar).analyse_project(pid)

    win = MainWindow(ar)
    win.open_project(pid)
    qapp.processEvents()
    assert win.sm.rowCount() == 4
    assert win.gm.rowCount() > 0

    # Samples Plot window + Undo/Redo manual rename
    pw = PlotWindow(ar, win.an, pid, win.sm.rows[:2], win.undo, marker="D8S1179")
    qapp.processEvents()
    assert len(pw.panes) == 2
    pane0 = pw.panes[0]
    if "D8S1179" in pane0.calls and pane0.calls["D8S1179"].alleles:
        orig_allele = pane0.calls["D8S1179"].alleles[0].allele
        pw.rename_allele(pane0, "D8S1179", 0, "13")
        assert pw.panes[0].calls["D8S1179"].alleles[0].allele == "13"
        win.undo.undo()
        assert pw.panes[0].calls["D8S1179"].alleles[0].allele == orig_allele
    pw.close()

    # Size Match Editor
    sm = SizeMatchEditor(ar, win.an, pid, win.sm.rows[:2])
    qapp.processEvents()
    assert sm.cur is not None and len(sm.cur["scans"]) >= 10
    sm.close()

    # Panel & Method Manager
    lm = LibraryManager(ar, lambda: pid, tab=0)
    qapp.processEvents()
    assert lm.pm.mt.rowCount() > 0
    lm.close()
    win.close()


def test_gui_demo_project_offline(tmp_path, qapp):
    ar = Archive(str(tmp_path / "gui_demo.sqlite"))
    info = load_demo_project(ar)
    win = MainWindow(ar)
    win.open_project(info["project_id"])
    qapp.processEvents()
    assert win.sm.rowCount() == 8
    assert win.gm.rowCount() == 64
    # Verify historical mismatch row is detected in GenotypesModel
    assert any(r["match"] == "Mismatch" for r in win.gm.rows)
    pw = PlotWindow(ar, win.an, info["project_id"], win.sm.rows[:4], win.undo, marker="Fsyl_02")
    qapp.processEvents()
    assert len(pw.panes) == 4
    pw.close()
    win.close()
