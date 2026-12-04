"""Headless GUI tests verifying MainWindow, PlotWindow, SizeMatchEditor, LibraryManager, ArchiveBrowser, and ExportStudio."""
from __future__ import annotations

import os
import sys

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtCore import QItemSelection, QItemSelectionModel, QRectF, Qt
from PySide6.QtGui import QImage, QPainter, QPdfWriter
from PySide6.QtWidgets import QApplication

from fragmentmapper.core.archive import Archive
from fragmentmapper.core.mockdata import DEMO_PANEL_NAME, load_demo_project
from fragmentmapper.core.panels import Bin, Marker, Panel
from fragmentmapper.gui.archive_browser import ArchiveBrowser
from fragmentmapper.gui.export_studio import ExportStudioDialog
from fragmentmapper.gui.library import LibraryManager
from fragmentmapper.gui.main_window import MainWindow
from fragmentmapper.gui.models import SamplesModel
from fragmentmapper.gui.plotwindow import PlotWindow
from fragmentmapper.gui.sizematch import SizeMatchEditor
from fragmentmapper.gui.theme import apply_desktop_theme


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance() or QApplication(sys.argv[:1])
    apply_desktop_theme(app)
    return app


def test_gui_end_to_end_offline(tmp_path, qapp):
    ar = Archive(str(tmp_path / "gui_demo.sqlite"))
    for extra in ("Extra_Panel_A", "Extra_Panel_B", "Extra_Panel_C"):
        ar.save_panel(Panel(extra, "ExtraKit", [Marker("M1", "blue", 100.0, 140.0, 2, bins=[Bin("110", 110.0)])]))
    info = load_demo_project(ar)
    pid = info["project_id"]

    win = MainWindow(ar)
    win.open_project(pid)
    qapp.processEvents()
    assert win.sm.rowCount() == 8
    assert win.gm.rowCount() == 64
    assert any(r["match"] == "Mismatch" for r in win.gm.rows)

    # Project Panels Filter: restrict project dropdown to subset of installed panels
    assert len(win._available_panels()) == 4
    ar.set_project_allowed_panels(pid, [DEMO_PANEL_NAME, "Extra_Panel_A"])
    win._update_project_panels_btn()
    assert set(win._available_panels()) == {DEMO_PANEL_NAME, "Extra_Panel_A"}
    assert "(2/4)" in win.btn_proj_panels.text()
    ar.set_project_allowed_panels(pid, [])
    win._update_project_panels_btn()
    assert len(win._available_panels()) == 4

    # Batch Set + Ctrl+C / Ctrl+V on Samples table
    sel = QItemSelection(win.sp.index(0, SamplesModel.COL_PANEL), win.sp.index(2, SamplesModel.COL_PANEL))
    win.sv.selectionModel().select(sel, QItemSelectionModel.ClearAndSelect)
    win.batch_set_selected("panel", "Extra_Panel_A")
    assert all(win.sp.index(r, SamplesModel.COL_PANEL).data() == "Extra_Panel_A" for r in (0, 1, 2))

    # Copy single cell (row 3 has DEMO_PANEL_NAME) and Paste into rows 0..2
    win.sv.selectionModel().select(win.sp.index(3, SamplesModel.COL_PANEL), QItemSelectionModel.ClearAndSelect)
    win.copy_cells()
    assert QApplication.clipboard().text() == DEMO_PANEL_NAME
    win.sv.selectionModel().select(sel, QItemSelectionModel.ClearAndSelect)
    win.paste_cells()
    assert all(win.sp.index(r, SamplesModel.COL_PANEL).data() == DEMO_PANEL_NAME for r in range(8))

    # Multi-level sorting (Sample Type Asc -> Sample Name Desc)
    win.sp.set_multi_sort([(SamplesModel.COL_SAMPLE_TYPE, Qt.AscendingOrder), (3, Qt.DescendingOrder)])
    assert len(win.sp.multi_sort_specs) == 2
    assert "Multi-Sort (2)" in win.btn_s_sort.text()
    win.sp.clear_multi_sort()

    # Reviewed column + Unreviewed filter
    win.sp.setData(win.sp.index(0, SamplesModel.COL_REVIEWED), Qt.Checked, Qt.CheckStateRole)
    assert win.sm.rows[0]["reviewed"] == 1
    win.s_unrev.setChecked(True)
    qapp.processEvents()
    assert win.sp.rowCount() == 7
    win.s_unrev.setChecked(False)
    qapp.processEvents()
    assert win.sp.rowCount() == 8

    # Re-analyze after panel roundtrip so status returns to pass
    ProjectAnalyser_res = win.an.analyse_project(pid)
    assert ProjectAnalyser_res["failed"] == 0
    win.sm.load(pid)

    # Ploidy selector supports 1, 2, 3, 4, 6, 8 alleles
    win.n_alleles.setCurrentIndex(3)  # 4 alleles
    win.refresh_genotypes()
    assert "Allele 4" in win.gm.cols
    win.n_alleles.setCurrentIndex(1)  # back to 2 alleles
    win.refresh_genotypes()

    # Samples Plot window: sample checkboxes, Split Dyes, Marker bp, Edit Bins/Markers, Pan, Reviewed sync, Undo/Redo
    pw = PlotWindow(ar, win.an, pid, win.sm.rows, win.undo)
    pw.sampleReviewedChanged.connect(win._on_sample_reviewed_changed)
    qapp.processEvents()
    assert len(pw.panes) == 4

    # Samples/Page supports free type-in from 1 to 16 as well as dropdown presets
    pw.pp_cb.setCurrentText("3")
    pw._on_per_page_changed()
    qapp.processEvents()
    assert pw.per_page() == 3 and len(pw.panes) == 3

    # Split Dyes expands 3 samples x 4 visible channels = 12 sub-panes inside scroll area
    pw.split_dyes_chk.setChecked(True)
    qapp.processEvents()
    assert len(pw.panes) == 12
    assert pw.glw.minimumHeight() >= 12 * 150

    # Split Dyes + Overlay Samples collapses into 4 single-dye panes overlaying all 3 page samples
    pw.overlay_samples_chk.setChecked(True)
    qapp.processEvents()
    assert len(pw.panes) == 4
    assert all(pn.is_overlay and len(pn.curves) == 3 for pn in pw.panes)

    # Explicit Zoom Box vs Pan buttons switch ViewBox mouseMode distinctly
    pw.pan_btn.click()
    qapp.processEvents()
    assert pw.panes[0].plot.vb.state["mouseMode"] == 3  # PanMode
    pw.zoom_btn.click()
    qapp.processEvents()
    assert pw.panes[0].plot.vb.state["mouseMode"] == 1  # RectMode

    # Default Layout resets Split Dyes, Overlay Samples, channels, overlays, and checks all samples
    pw.reset_default_layout()
    qapp.processEvents()
    assert not pw.split_dyes_chk.isChecked()
    assert not pw.overlay_samples_chk.isChecked()
    assert len(pw.panes) == 4

    # Auto Y button fits Y cleanly on demand
    pw.act_autoy.trigger()
    qapp.processEvents()

    # Marker bp header text & Interactive Edit Bins/Markers handles + Pan
    pw.marker_bp_chk.setChecked(True)
    pw.edit_bins_btn.setChecked(True)
    qapp.processEvents()
    assert len(pw.panes[0].edit_regions) > 0
    pw.pan_horizontal(0.25)
    pw.edit_bins_btn.setChecked(False)

    # Batch Mark Reviewed applies to ALL checked samples & supports single-step Undo/Redo
    pw.toggle_checked_reviewed()
    qapp.processEvents()
    assert all(r["reviewed"] == 1 for r in win.sm.rows)
    assert pw.act_undo.isEnabled()
    pw.act_undo.trigger()
    qapp.processEvents()
    assert win.sm.rows[1]["reviewed"] == 0
    pw.act_redo.trigger()
    qapp.processEvents()
    assert all(r["reviewed"] == 1 for r in win.sm.rows)
    pw.act_undo.trigger()
    qapp.processEvents()

    # Undo / Redo for Bin width edit directly in Samples Plot
    p_demo = ar.panels()[DEMO_PANEL_NAME]
    m_fsyl02 = p_demo.marker("Fsyl_02")
    orig_left = m_fsyl02.bins[0].left
    pw.adjust_bin_width(pw.panes[0], m_fsyl02, m_fsyl02.bins[0], 0.25)
    qapp.processEvents()
    assert ar.panels()[DEMO_PANEL_NAME].marker("Fsyl_02").bins[0].left == pytest.approx(orig_left + 0.25)
    pw.act_undo.trigger()
    qapp.processEvents()
    assert ar.panels()[DEMO_PANEL_NAME].marker("Fsyl_02").bins[0].left == pytest.approx(orig_left)
    pw.act_redo.trigger()
    qapp.processEvents()
    assert ar.panels()[DEMO_PANEL_NAME].marker("Fsyl_02").bins[0].left == pytest.approx(orig_left + 0.25)
    pw.act_undo.trigger()
    qapp.processEvents()

    pw._batch_check_samples("flagged")
    qapp.processEvents()
    assert 1 <= len(pw.rows) < 8
    pw._batch_check_samples("all")
    qapp.processEvents()
    assert len(pw.rows) == 8

    pw.marker_cb.setCurrentText("Fsyl_02")
    qapp.processEvents()
    pane0 = pw.panes[0]
    if "Fsyl_02" in pane0.calls and pane0.calls["Fsyl_02"].alleles:
        orig_allele = pane0.calls["Fsyl_02"].alleles[0].allele
        pw.rename_allele(pane0, "Fsyl_02", 0, "192")
        assert pw.panes[0].calls["Fsyl_02"].alleles[0].allele == "192"
        pw.act_undo.trigger()
        assert pw.panes[0].calls["Fsyl_02"].alleles[0].allele == orig_allele
        pw.act_redo.trigger()
        assert pw.panes[0].calls["Fsyl_02"].alleles[0].allele == "192"
        pw.act_undo.trigger()
    pw.close()

    # Size Match Editor: 500 nt peak matched, peak fill, batch fragment exclusion + persistent draft, algorithm change
    sm = SizeMatchEditor(ar, win.an, pid, win.sm.rows)
    qapp.processEvents()
    assert sm.cur is not None and len(sm.cur["scans"]) == 15
    assert 500.0 in sm.cur["sizes"]
    assert sm.frag_table.rowCount() == 15
    assert "Kasten" not in sm.tip_lbl.text()

    # Unticking a standard fragment applies across ALL checked samples AND persists when switching samples
    sm.frag_table.item(0, 0).setCheckState(Qt.Unchecked)  # exclude 35 nt across all 8 checked samples
    qapp.processEvents()
    assert 35.0 not in sm.cur["sizes"]
    sm.list.setCurrentRow(1)
    qapp.processEvents()
    assert 35.0 not in sm.cur["sizes"]  # applied to sample 1 too
    sm.list.setCurrentRow(0)
    qapp.processEvents()
    assert 35.0 not in sm.cur["sizes"]  # persisted after switching away and back!

    # Changing algorithm updates residuals & applies across all checked samples on Apply
    sm.alg_cb.setCurrentText("poly2")
    qapp.processEvents()
    sm.apply()
    qapp.processEvents()
    assert ar.sizing(pid, win.sm.rows[1]["sample_id"]).method == "poly2"
    assert 35.0 not in ar.sizing(pid, win.sm.rows[1]["sample_id"]).ladder_sizes.tolist()
    # Restore 35 nt and local_southern
    sm.alg_cb.setCurrentText("local_southern")
    sm.frag_table.item(0, 0).setCheckState(Qt.Checked)
    sm.apply()
    qapp.processEvents()
    assert 35.0 in sm.cur["sizes"]

    # Coloured peak fill highlight when selecting peak
    sm.select_peak(sm.cur["scans"][-1])
    assert len(sm._peak_fill_items) == 2
    assert sm.btn_assign_peak.isEnabled()

    # Scale window spinboxes & Reset Zoom
    sm.x_min_sb.setValue(4000)
    sm.x_max_sb.setValue(6000)
    sm.y_max_sb.setValue(1200)
    qapp.processEvents()
    (xr0, xr1), _ = sm.p_trace.vb.viewRange()
    assert abs(xr0 - 4000) < 5 and abs(xr1 - 6000) < 5
    sm.reset_zoom()

    sm._set_checks("none")
    assert len(sm._checked_indices()) == 0
    sm._set_checks("all")
    assert len(sm._checked_indices()) == 8
    sm.bot_mode_cb.setCurrentIndex(1)  # Calibration Curve mode
    qapp.processEvents()
    sm.close()

    # Panel & Method Manager (visual map + 5 methods)
    lm = LibraryManager(ar, lambda: pid, tab=0)
    qapp.processEvents()
    assert lm.me.list.count() >= 5
    lm.close()

    # Archive Browser
    ab = ArchiveBrowser(win)
    qapp.processEvents()
    assert ab.t.rowCount() == 8
    ab.call_filter.setCurrentIndex(2)  # Off-Bin (?)
    ab.search()
    assert ab.t.rowCount() == 1
    ab.reset_filters()
    assert ab.t.rowCount() == 8
    ab.close()

    # Export & Print Studio: plot vector rendering (including Split Dyes), wide/long matrices, HTML & PDF report
    es = ExportStudioDialog(ar, win.an, pid, sample_rows=win.sm.rows[:2], initial_tab=0)
    es.exp_split_dyes_chk.setChecked(True)
    es.exp_marker_bp_chk.setChecked(True)
    qapp.processEvents()
    assert es.plot_page_count() == 2  # 2 samples * 4 dyes = 8 panes -> 2 pages at 4 panes/page
    img = QImage(800, 600, QImage.Format_ARGB32_Premultiplied)
    p = QPainter(img)
    es.render_plot_page(p, QRectF(0, 0, 800, 600), 0, dpi=96.0)
    p.end()
    es.exp_split_dyes_chk.setChecked(False)

    # Long & Wide genotype tables
    es_all = ExportStudioDialog(ar, win.an, pid, sample_rows=win.sm.rows, initial_tab=1)
    h_long, r_long = es_all.build_genotype_matrix()
    assert len(r_long) == 64
    es_all.tbl_shape_cb.setCurrentIndex(1)  # Wide matrix
    h_wide, r_wide = es_all.build_genotype_matrix()
    assert len(r_wide) == 8 and "Fsyl_01_1" in h_wide

    # Full HTML & PDF report generation
    html_str = es_all.build_report_html(embed_plots=True)
    assert "Fragment Analysis Report" in html_str and "data:image/png;base64," in html_str
    pdf_path = tmp_path / "full_report.pdf"
    writer = QPdfWriter(str(pdf_path))
    es_all._render_report_to_paged_device(writer, 150.0)
    assert pdf_path.exists() and pdf_path.stat().st_size > 1000
    es.close()
    es_all.close()
    win.close()
