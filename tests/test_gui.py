"""Headless GUI tests verifying MainWindow, PlotWindow, SizeMatchEditor, LibraryManager, ArchiveBrowser, and ExportStudio."""
from __future__ import annotations

import os
import sys

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PySide6.QtCore import QEvent, QItemSelection, QItemSelectionModel, QRectF, Qt
from PySide6.QtGui import QImage, QPainter, QPdfWriter
from PySide6.QtWidgets import QApplication

from fragmentmapper.core.archive import Archive
from fragmentmapper.core.mockdata import DEMO_PANEL_NAME, load_demo_project
from fragmentmapper.core.panels import Bin, Marker, Panel
from fragmentmapper.gui.archive_browser import ArchiveBrowser
from fragmentmapper.gui.export_studio import ExportStudioDialog
from fragmentmapper.gui.inspector import SampleInspectorDialog
from fragmentmapper.gui.library import LibraryManager
from fragmentmapper.gui.main_window import MainWindow
from fragmentmapper.gui.models import SamplesModel
from fragmentmapper.gui.plotwindow import EditMarkerOffsetCommand, PlotWindow
from fragmentmapper.gui.preferences import AppearancePreferencesDialog
from fragmentmapper.gui.sizematch import SizeMatchEditor
from fragmentmapper.gui.theme import UiPreferences, apply_desktop_theme, is_dark_theme


@pytest.fixture(scope="module")
def qapp():
    app = QApplication.instance() or QApplication(sys.argv[:1])
    apply_desktop_theme(app)
    return app


def test_gui_end_to_end_offline(tmp_path, qapp):
    ar = Archive(str(tmp_path / "gui_demo.sqlite"))
    for extra in ("Extra_Panel_A", "Extra_Panel_B", "Extra_Panel_C"):
        ar.save_panel(Panel(extra, "ExtraKit", markers=[Marker("M1", "blue", 100.0, 140.0, 2, bins=[Bin("110", 110.0)])]))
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

    # Batch Set + Undo/Redo + Ctrl+C / Ctrl+V on Samples table
    sel = QItemSelection(win.sp.index(0, SamplesModel.COL_PANEL), win.sp.index(2, SamplesModel.COL_PANEL))
    win.sv.selectionModel().select(sel, QItemSelectionModel.ClearAndSelect)
    win.batch_set_selected("panel", "Extra_Panel_A")
    assert all(win.sp.index(r, SamplesModel.COL_PANEL).data() == "Extra_Panel_A" for r in (0, 1, 2))
    # Single Undo restores all 3 rows at once; Redo re-applies
    assert win.undo.canUndo()
    win.undo.undo()
    assert all(win.sp.index(r, SamplesModel.COL_PANEL).data() == DEMO_PANEL_NAME for r in (0, 1, 2))
    win.undo.redo()
    assert all(win.sp.index(r, SamplesModel.COL_PANEL).data() == "Extra_Panel_A" for r in (0, 1, 2))

    # Copy single cell (row 3 has DEMO_PANEL_NAME) and Paste into rows 0..2
    win.sv.selectionModel().select(win.sp.index(3, SamplesModel.COL_PANEL), QItemSelectionModel.ClearAndSelect)
    win.copy_cells()
    assert QApplication.clipboard().text() == DEMO_PANEL_NAME
    win.sv.selectionModel().select(sel, QItemSelectionModel.ClearAndSelect)
    win.paste_cells()
    assert all(win.sp.index(r, SamplesModel.COL_PANEL).data() == DEMO_PANEL_NAME for r in range(8))

    # Genotype table Comment edit supports Undo/Redo
    c_col = win.gm.cols.index("Comment")
    win.gm.setData(win.gm.index(0, c_col), "check stutter", Qt.EditRole)
    assert win.gm.rows[0]["comment"] == "check stutter"
    win.undo.undo()
    assert win.gm.rows[0]["comment"] == ""
    win.undo.redo()
    assert win.gm.rows[0]["comment"] == "check stutter"
    win.undo.undo()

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

    # Split Dyes + Overlay Samples collapses into 4 single-dye panes overlaying all 8 active samples
    pw.overlay_samples_chk.setChecked(True)
    qapp.processEvents()
    assert len(pw.panes) == 4
    assert all(pn.is_overlay and len(pn.curves) == 8 for pn in pw.panes)

    # Overlay Samples cursor hover detects trace under cursor, shows sample name badge, and clears cleanly
    ov_pn = pw.panes[0]
    assert len(ov_pn.overlay_traces) == 8
    tr_target = ov_pn.overlay_traces[1]
    peak_i = int(tr_target["y"].argmax())
    ov_hit = pw._update_overlay_hover(ov_pn, float(tr_target["x"][peak_i]), float(tr_target["y"][peak_i]))
    assert ov_hit is not None
    assert ov_pn.hover_label is not None and ov_pn.hover_label.isVisible()
    assert tr_target["name"] in ov_pn.hover_label.toHtml()
    pw._clear_overlay_hover(ov_pn)
    assert not ov_pn.hover_label.isVisible()

    # Zoom / Pan Back & Forward history operates independently of data Undo/Redo
    undo_cnt_before = win.undo.index()
    pw._reset_view_history()
    (x0_a, x1_a), _ = pw.panes[0].plot.vb.viewRange()
    pw.panes[0].plot.setXRange(170.0, 210.0, padding=0.0)
    pw._commit_view_history()
    assert pw.act_zoom_back.isEnabled()
    pw.zoom_back()
    (x0_b, x1_b), _ = pw.panes[0].plot.vb.viewRange()
    assert abs(x0_b - x0_a) < 0.5 and abs(x1_b - x1_a) < 0.5
    assert pw.act_zoom_fwd.isEnabled()
    pw.zoom_forward()
    (x0_f, x1_f), _ = pw.panes[0].plot.vb.viewRange()
    assert abs(x0_f - 170.0) < 0.5 and abs(x1_f - 210.0) < 0.5
    assert win.undo.index() == undo_cnt_before  # zooming never touched data undo stack!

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

    # Marker bp header text (with zoomed-out short-name fallback) & Interactive Edit Bins/Markers handles + Pan
    pw.marker_bp_chk.setChecked(True)
    qapp.processEvents()
    # Zoom far out so marker intervals are narrow -> labels must stay visible (short-name fallback, never hidden)
    pw.panes[0].plot.setXRange(0.0, 900.0, padding=0.0)
    qapp.processEvents()
    assert any(t.isVisible() for t in pw.panes[0].marker_texts)
    # Zoom tightly into one marker -> full "(min–max bp)" label is displayed
    pw.panes[0].plot.setXRange(90.0, 160.0, padding=0.0)
    qapp.processEvents()
    assert any("bp)" in t.toPlainText() and t.isVisible() for t in pw.panes[0].marker_texts)
    pw.reset_default_layout()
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

    # Pull-Up Shading toggle: only toggles shading polygons (never jumps labels or resets Y zoom!)
    assert pw.pullup_chk.isChecked()
    pw.reset_default_layout()
    qapp.processEvents()
    pw.panes[0].plot.vb.setYRange(-100.0, 2200.0, padding=0)
    qapp.processEvents()
    y_before = pw.panes[0].plot.vb.viewRange()[1]
    lbl_before = [
        (round(t.pos().x(), 4), round(t.pos().y(), 4), round(t.anchor.y(), 4))
        for t, *_ in pw.panes[0].labels
    ]
    pw.pullup_chk.setChecked(False)
    qapp.processEvents()
    assert all(len(pn.pullup_fills) == 0 for pn in pw.panes)
    y_after_off = pw.panes[0].plot.vb.viewRange()[1]
    lbl_after_off = [
        (round(t.pos().x(), 4), round(t.pos().y(), 4), round(t.anchor.y(), 4))
        for t, *_ in pw.panes[0].labels
    ]
    assert lbl_after_off == lbl_before
    assert abs(y_after_off[1] - y_before[1]) < 1.0
    pw.pullup_chk.setChecked(True)
    qapp.processEvents()
    y_after_on = pw.panes[0].plot.vb.viewRange()[1]
    lbl_after_on = [
        (round(t.pos().x(), 4), round(t.pos().y(), 4), round(t.anchor.y(), 4))
        for t, *_ in pw.panes[0].labels
    ]
    assert lbl_after_on == lbl_before
    assert abs(y_after_on[1] - y_before[1]) < 1.0

    # Per-project Marker Mobility Offset with Undo / Redo
    pw.undo.push(EditMarkerOffsetCommand(pw, "Fsyl_02", (0.0, 1.0), (0.65, 1.0), "test offset"))
    qapp.processEvents()
    assert ar.project_marker_offsets(pid)["Fsyl_02"] == pytest.approx((0.65, 1.0))
    assert any("[off +0.65 bp]" in t.toPlainText() for t in pw.panes[0].marker_texts)
    pw.act_undo.trigger()
    qapp.processEvents()
    assert "Fsyl_02" not in ar.project_marker_offsets(pid)
    pw.act_redo.trigger()
    qapp.processEvents()
    assert "Fsyl_02" in ar.project_marker_offsets(pid)
    pw.act_undo.trigger()
    qapp.processEvents()

    # Collapsible Peak / Sizing Table drawer, Uniform Y lock & Exact Zoom To
    pw.peak_table_btn.setChecked(True)
    pw._refresh_peak_table()
    qapp.processEvents()
    assert not pw.peak_drawer.isHidden()
    assert pw.peak_table.rowCount() > 0

    pw.uniform_y_chk.setChecked(True)
    qapp.processEvents()
    y0_r = pw.panes[0].plot.vb.viewRange()[1]
    y1_r = pw.panes[1].plot.vb.viewRange()[1]
    assert abs(y0_r[1] - y1_r[1]) < 1.0

    pw.apply_exact_zoom(105.0, 145.0, 0.0, 2400.0)
    (zx0, zx1), (zy0, zy1) = pw.panes[0].plot.vb.viewRange()
    assert abs(zx0 - 105.0) < 0.5 and abs(zx1 - 145.0) < 0.5 and abs(zy1 - 2400.0) < 5.0
    pw.peak_table_btn.setChecked(False)
    pw.uniform_y_chk.setChecked(False)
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

    # Changing algorithm updates residuals & supports local Undo/Redo before Apply
    sm.alg_cb.setCurrentText("poly2")
    qapp.processEvents()
    assert sm.undo.canUndo() and sm.cur["sizing_method"] == "poly2"
    sm.undo.undo()
    qapp.processEvents()
    assert sm.cur["sizing_method"] == "local_southern"
    sm.undo.redo()
    qapp.processEvents()
    assert sm.cur["sizing_method"] == "poly2"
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

    # Scale window spinboxes + Zoom / Pan Back & Forward history + Reset Zoom
    sm._reset_view_history()
    (sx0, sx1), _ = sm.p_trace.vb.viewRange()
    sm.x_min_sb.setValue(4000)
    sm.x_max_sb.setValue(6000)
    sm.y_max_sb.setValue(1200)
    qapp.processEvents()
    sm._commit_view_history()
    (xr0, xr1), _ = sm.p_trace.vb.viewRange()
    assert abs(xr0 - 4000) < 5 and abs(xr1 - 6000) < 5
    assert sm.btn_zoom_back.isEnabled()
    sm.zoom_back()
    (bx0, bx1), _ = sm.p_trace.vb.viewRange()
    assert abs(bx0 - sx0) < 10 and abs(bx1 - sx1) < 10
    sm.zoom_forward()
    (fx0, fx1), _ = sm.p_trace.vb.viewRange()
    assert abs(fx0 - 4000) < 10 and abs(fx1 - 6000) < 10
    sm.reset_zoom()

    # Coloured peak fill highlight when selecting peak
    sm.select_peak(sm.cur["scans"][-1])
    assert len(sm._peak_fill_items) == 2
    assert sm.btn_assign_peak.isEnabled()

    sm._set_checks("none")
    assert len(sm._checked_indices()) == 0
    sm._set_checks("all")
    assert len(sm._checked_indices()) == 8

    # Override SQ button certifies sizing, supports Undo/Redo, and persists sq_override=True
    sm.btn_override_sq.click()
    qapp.processEvents()
    assert sm.cur["sq_override"] is True
    assert "Override" in sm.info.text()
    sm.undo.undo()
    qapp.processEvents()
    assert sm.cur["sq_override"] is False
    sm.undo.redo()
    qapp.processEvents()
    sm.apply()
    qapp.processEvents()
    assert ar.sizing(pid, win.sm.rows[0]["sample_id"]).sq_override is True
    sm.btn_override_sq.click()  # clear override back to normal
    sm.apply()
    qapp.processEvents()
    assert ar.sizing(pid, win.sm.rows[0]["sample_id"]).sq_override is False

    sm.bot_mode_cb.setCurrentIndex(1)  # Calibration Curve mode
    qapp.processEvents()
    sm.close()

    # Sample Inspector: Metadata tags, raw uncorrected traces & 4 EPT run telemetry plots
    insp = SampleInspectorDialog(ar, win.sm.rows[0]["sample_id"], parent=win)
    qapp.processEvents()
    assert insp.tag_table.rowCount() >= 15
    assert insp.raw_traces is not None and insp.raw_traces.shape[0] == 5
    assert len(insp.ept_plots) == 4
    insp.close()

    # Panel & Method Manager (visual map + 6 methods + enhanced baseline/calling/crosstalk controls)
    lm = LibraryManager(ar, lambda: pid, tab=2)
    qapp.processEvents()
    assert lm.me.list.count() >= 6
    # Select Peak-Preserving Baseline preset and verify controls reflect it
    idx_pp = [lm.me.list.item(i).text() for i in range(lm.me.list.count())].index(
        "Microsatellite (Peak-Preserving Baseline)"
    )
    lm.me.list.setCurrentRow(idx_pp)
    qapp.processEvents()
    assert lm.me.w["baseline_method"].currentText() == "peak_preserving"
    assert not lm.me.w["baseline_window"].isEnabled()
    assert lm.me.w["calling_mode"].currentText() == "enhanced"
    assert lm.me.w["crosstalk_mode"].currentText() == "enhanced"
    assert lm.me.w["plus_a_filter"].isChecked()
    assert lm.me.w["short_allele_dominance"].isChecked()
    assert lm.me.w["project_1bp_rescue"].isChecked()
    assert "When to use" in lm.me.method_info_lbl.text() and "Peccoud" in lm.me.method_info_lbl.text()
    assert lm.me.w["sizing_method"].toolTip() != ""
    lm.close()

    # Archive Browser + Saved Smart Filters
    ab = ArchiveBrowser(win)
    qapp.processEvents()
    assert ab.t.rowCount() == 8
    # Built-in Smart Filter: Off-Bin Calls (?)
    idx_ob = next(
        i for i in range(ab.smart_cb.count()) if "Off-Bin" in ab.smart_cb.itemText(i)
    )
    ab.smart_cb.setCurrentIndex(idx_ob)
    qapp.processEvents()
    assert ab.t.rowCount() == 1
    assert not ab.btn_del_sf.isEnabled()  # built-ins cannot be deleted

    # Save a custom Smart Filter, reload in a fresh ArchiveBrowser, verify, and delete
    ab.reset_filters()
    ab.text.setText("Beech")
    ab.search()
    assert ab.t.rowCount() == 2
    ab.save_smart_filter("My Beech Filter")
    assert ab.btn_del_sf.isEnabled()
    ab.close()

    ab2 = ArchiveBrowser(win)
    qapp.processEvents()
    idx_custom = next(i for i in range(ab2.smart_cb.count()) if ab2.smart_cb.itemText(i) == "My Beech Filter")
    ab2.smart_cb.setCurrentIndex(idx_custom)
    qapp.processEvents()
    assert ab2.t.rowCount() == 2 and ab2.text.text() == "Beech"
    ab2.delete_smart_filter()
    assert ar.saved_archive_filters() == []
    ab2.reset_filters()
    assert ab2.t.rowCount() == 8
    ab2.close()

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

    # Long, Wide & Binary 0/1 AFLP genotype tables + All-Pages Preview & Report Provenance
    es_all = ExportStudioDialog(ar, win.an, pid, sample_rows=win.sm.rows, initial_tab=1)
    h_long, r_long = es_all.build_genotype_matrix()
    assert len(r_long) == 64
    es_all.tbl_shape_cb.setCurrentIndex(1)  # Wide matrix
    h_wide, r_wide = es_all.build_genotype_matrix()
    assert len(r_wide) == 8 and "Fsyl_01_1" in h_wide
    es_all.tbl_shape_cb.setCurrentIndex(2)  # Binary 0/1 AFLP presence-absence matrix
    h_bin, r_bin = es_all.build_genotype_matrix()
    assert len(r_bin) == 8 and len(h_bin) > 10
    assert all(v in ("0", "1") for v in r_bin[0][5:])

    # Full HTML & PDF report generation with Operator, Lab, and Instrument Provenance
    es_all.tabs.setCurrentIndex(2)
    es_all.rep_author.setText("Dr. F. Analyst")
    es_all.rep_lab.setText("Molecular Ecology Lab")
    es_all.refresh_preview()
    qapp.processEvents()
    assert es_all._preview_page_count >= 2  # text pages + appended plot pages rendered together
    assert not hasattr(es_all, "print_preview")
    html_str = es_all.build_report_html(embed_plots=True)
    assert "Fragment Analysis Report" in html_str and "data:image/png;base64," in html_str
    assert "Dr. F. Analyst" in html_str and "Molecular Ecology Lab" in html_str
    assert "Instrument &amp; Capillary Run Provenance" in html_str and "CE_Analyzer_Demo" in html_str
    pdf_path = tmp_path / "full_report.pdf"
    writer = QPdfWriter(str(pdf_path))
    es_all._render_report_to_paged_device(writer, 150.0)
    assert pdf_path.exists() and pdf_path.stat().st_size > 1000
    es.close()
    es_all.close()

    # Default theme is Neutral Mist + Ocean Blue with Status Bar hidden by default
    defaults = UiPreferences()
    assert defaults.theme == "Neutral Mist"
    assert defaults.accent == "Ocean Blue"
    assert defaults.show_statusbar is False

    # Appearance & Layout Preferences: live theme/layout switching, statusbar toggle, global tooltip toggle & restoration
    orig_prefs = win.prefs
    dlg_p = AppearancePreferencesDialog(orig_prefs, parent=win)
    qapp.processEvents()
    dark_prefs = UiPreferences(
        theme="Slate Dark",
        accent="Forest Teal",
        table_density="Spacious",
        show_sidebar=False,
        show_statusbar=True,
        show_tooltips=False,
        toolbar_style="Icons Only",
        plot_grid="X Grid",
    )
    win._apply_preferences(dark_prefs, save=False, retheme_app=True)
    qapp.processEvents()
    assert is_dark_theme()
    assert win.sidebar.isHidden()
    assert not win.statusBar().isHidden()
    assert win.a_show_statusbar.isChecked()
    assert not win.a_show_tooltips.isChecked()
    assert win.sv.verticalHeader().defaultSectionSize() == 32
    # Global tooltip blocker suppresses ToolTip events when show_tooltips is False
    from fragmentmapper.gui import theme as _theme
    assert _theme._TOOLTIP_FILTER is not None
    assert _theme._TOOLTIP_FILTER.eventFilter(win, QEvent(QEvent.ToolTip)) is True
    mist_default = UiPreferences()
    win._apply_preferences(mist_default, save=False, retheme_app=True)
    assert not is_dark_theme()
    assert not win.sidebar.isHidden()
    assert win.statusBar().isHidden()
    assert not win.a_show_statusbar.isChecked()
    assert win.a_show_tooltips.isChecked()
    assert _theme._TOOLTIP_FILTER.eventFilter(win, QEvent(QEvent.ToolTip)) is False
    win._apply_preferences(orig_prefs, save=False, retheme_app=True)
    dlg_p.close()

    # Quick Export dropdown directly inside Genotypes tab (Long/Wide/Binary TSV/CSV/HTML + Clipboard + Filtered-only + inline confirmation)
    assert hasattr(win, "btn_g_export")
    q_csv = tmp_path / "quick_wide.csv"
    q_bin = tmp_path / "quick_bin.html"
    q_filt = tmp_path / "quick_filt.tsv"
    win.quick_export_genotypes("wide", "csv", path=str(q_csv), filtered_only=False)
    assert q_csv.exists() and len(q_csv.read_text(encoding="utf-8").strip().splitlines()) == 9
    assert "Saved" in win.btn_g_export.text()
    win.quick_export_genotypes("binary", "html", path=str(q_bin), filtered_only=False)
    assert q_bin.exists() and "<table>" in q_bin.read_text(encoding="utf-8")
    win.quick_export_genotypes("long", "clipboard", filtered_only=False)
    assert "Sample File\tSample Name" in QApplication.clipboard().text()
    assert "Copied" in win.btn_g_export.text()
    win._reset_quick_export_btn_text()
    assert "Quick Export" in win.btn_g_export.text()
    win.g_filter.setText("Fsyl_01")
    qapp.processEvents()
    win.quick_export_genotypes("long", "tsv", path=str(q_filt), filtered_only=True)
    assert len(q_filt.read_text(encoding="utf-8").strip().splitlines()) == 9  # header + 8 Fsyl_01 rows
    win.g_filter.clear()
    qapp.processEvents()

    # Projects sidebar tree organizer: folders, search filter (disables reordering while filtering), up/down reordering, and Sidebar Undo/Redo (including delete!)
    fid_gui = ar.create_project_folder("GUI Folder")
    pid_p1 = ar.create_project("Proj_One", folder_id=fid_gui)
    pid_p2 = ar.create_project("Proj_Two", folder_id=fid_gui)
    win.refresh_projects()
    qapp.processEvents()
    # Sidebar search filter narrows visible items cleanly & temporarily disables drag/up/down reordering
    win.proj_filter.setText("Proj_Two")
    qapp.processEvents()
    assert not win.proj_tree.dragEnabled()
    assert not win.btn_proj_up.isEnabled()
    win.proj_filter.clear()
    qapp.processEvents()
    assert win.proj_tree.dragEnabled()
    assert win.btn_proj_up.isEnabled()
    win._select_tree_item("project", pid_p2)
    win.move_selected_project_item(-1)  # move Proj_Two above Proj_One inside GUI Folder
    reordered = [p["id"] for p in ar.projects() if p["folder_id"] == fid_gui]
    assert reordered == [pid_p2, pid_p1]
    assert win.sidebar_undo.canUndo()
    win.sidebar_undo.undo()
    qapp.processEvents()
    assert [p["id"] for p in ar.projects() if p["folder_id"] == fid_gui] == [pid_p1, pid_p2]
    win.sidebar_undo.redo()
    qapp.processEvents()
    assert [p["id"] for p in ar.projects() if p["folder_id"] == fid_gui] == [pid_p2, pid_p1]
    # Sidebar Undo also restores an accidentally removed project folder & its projects
    snap_pre = ar.snapshot_project_workspace(include_project_ids=[pid_p1, pid_p2])
    ar.delete_project_folder(fid_gui, remove_projects=True)
    snap_post = ar.snapshot_project_workspace()
    from fragmentmapper.gui.main_window import SidebarWorkspaceCommand
    win.sidebar_undo.push(SidebarWorkspaceCommand(win, snap_pre, snap_post, "Remove GUI Folder", delete_missing_on_redo=True))
    qapp.processEvents()
    assert all(p["id"] not in (pid_p1, pid_p2) for p in ar.projects())
    win.sidebar_undo.undo()
    qapp.processEvents()
    assert {p["id"] for p in ar.projects() if p["folder_id"] == fid_gui} == {pid_p1, pid_p2}
    win.sidebar_undo.redo()
    qapp.processEvents()
    assert all(p["id"] not in (pid_p1, pid_p2) for p in ar.projects())
    win.refresh_projects()

    # Offline-safe Check for Updates dialog (no network call; tests UI states directly)
    from fragmentmapper.core.updater import ReleaseAsset, ReleaseInfo, UpdateCheckResult
    from fragmentmapper.gui.updater_dialog import UpdateDialog

    assert hasattr(win, "a_check_updates")
    upd_dlg = UpdateDialog(win, auto_check=False)
    rel_new = ReleaseInfo(
        version="0.2.0",
        tag_name="v0.2.0",
        name="FragmentMapper v0.2.0",
        body="New release notes",
        html_url="https://github.com/nnamremmizxilef/fragmentmapper/releases/tag/v0.2.0",
        published_at="2026-12-07T10:00:00Z",
        assets=[ReleaseAsset("FragmentMapper-0.2.0-Setup.exe", "https://example.org/setup.exe", size=50_000_000)],
    )
    upd_dlg.display_result(
        UpdateCheckResult(current_version="0.1.3", latest=rel_new, update_available=True, recommended_asset=rel_new.assets[0])
    )
    qapp.processEvents()
    assert not upd_dlg.btn_install.isHidden()
    assert "New release notes" in upd_dlg.notes_edit.toPlainText()
    upd_dlg.display_result(UpdateCheckResult(current_version="0.1.3", latest=rel_new, update_available=False))
    assert upd_dlg.btn_install.isHidden()
    upd_dlg.display_result(UpdateCheckResult(current_version="0.1.3", error="Offline test error"))
    assert upd_dlg.btn_install.isHidden()
    upd_dlg.close()

    win.close()


def test_v030_tabbed_workspace_and_ui_fixes(tmp_path, qapp):
    """Verify Priority 3 tabbed workspace (open, pop-out, dock, close), Sample Inspector button,
    Export Studio presets/swatch/NA binary, SizeMatch QToolButton arrows, PlotWindow multi-dye bins,
    and automatic reviewed reset + STALE flagging on config change."""
    from PySide6.QtWidgets import QTabBar, QToolButton
    from fragmentmapper.gui.main_window import DetachedToolWindow, ToolTabPage

    ar = Archive(str(tmp_path / "v030_gui.sqlite"))
    info = load_demo_project(ar)
    pid = info["project_id"]

    win = MainWindow(ar)
    win._apply_preferences(UiPreferences(tool_open_mode="Tabs in Main Window"), save=False, retheme_app=False)
    win.open_project(pid)
    qapp.processEvents()

    # 1. Permanent tabs 0 (Samples) and 1 (Genotypes) have no close buttons and ignore close requests
    assert win.tabs.count() == 2
    assert win.tabs.tabBar().tabButton(0, QTabBar.RightSide) is None
    assert win.tabs.tabBar().tabButton(1, QTabBar.RightSide) is None
    win._on_tab_close_requested(0)
    win._on_tab_close_requested(1)
    assert win.tabs.count() == 2

    # 2. Sample Inspector lives in Samples tab bar & Tools menu (not main toolbar) and opens as a closable tab
    assert hasattr(win, "a_inspector")
    assert win.a_inspector not in win.main_tb.actions()
    assert hasattr(win, "btn_inspect_raw")
    win.inspect_selected_sample()
    qapp.processEvents()
    assert win.tabs.count() == 3
    insp_page = win.tabs.currentWidget()
    assert isinstance(insp_page, ToolTabPage)
    assert isinstance(insp_page.tool_widget, SampleInspectorDialog)

    # 3. PlotWindow, SizeMatchEditor, LibraryManager, ArchiveBrowser, ExportStudio all open as tabs
    win.plot_selected()
    qapp.processEvents()
    assert win.tabs.count() == 4
    pw_page = win.tabs.currentWidget()
    assert isinstance(pw_page, ToolTabPage) and isinstance(pw_page.tool_widget, PlotWindow)
    pw = pw_page.tool_widget
    assert pw in win.plot_windows

    # PlotWindow zoomed-out multi-dye bins rendering check (never disappears when span > 145)
    ov = pw.panes[0].overlay
    assert ov is not None
    ov.show_bins = True
    ov.n_vis_dyes = 4
    ov._rect = QRectF(50.0, 0.0, 400.0, 2000.0)
    img_bins = QImage(300, 120, QImage.Format_ARGB32_Premultiplied)
    img_bins.fill(Qt.white)
    painter = QPainter(img_bins)
    painter.scale(300.0 / 400.0, 120.0 / 2000.0)
    painter.translate(-50.0, 0.0)
    ov.paint(painter)
    painter.end()
    # Image must no longer be pure solid white (tinted bin bands painted!)
    raw_bytes = img_bins.constBits().tobytes()
    assert any(b != 255 for b in raw_bytes)

    # 4. Pop Out live tab -> DetachedToolWindow -> Dock back as tab (preserving exact widget instance!)
    detached = win._pop_out_tab_page(pw_page)
    qapp.processEvents()
    assert isinstance(detached, DetachedToolWindow)
    assert detached.tool_widget is pw
    assert win.tabs.count() == 3
    assert pw in win.plot_windows

    re_docked = win._dock_tool_window(detached)
    qapp.processEvents()
    assert isinstance(re_docked, ToolTabPage)
    assert re_docked.tool_widget is pw
    assert win.tabs.count() == 4
    assert win.tabs.currentWidget() is re_docked

    # 5. Open Size Match Editor, Panel Manager, Archive Browser, Export Studio as tabs
    win.size_match()
    qapp.processEvents()
    sm_page = win.tabs.currentWidget()
    assert isinstance(sm_page.tool_widget, SizeMatchEditor)
    sm = sm_page.tool_widget
    assert isinstance(sm.btn_zoom_back, QToolButton) and isinstance(sm.btn_zoom_fwd, QToolButton)
    assert sm.btn_zoom_back.width() == 26 and sm.btn_zoom_back.height() == 24

    win.library(1)
    qapp.processEvents()
    lib_page = win.tabs.currentWidget()
    assert isinstance(lib_page.tool_widget, LibraryManager)
    assert lib_page.tool_widget.tabs.currentIndex() == 1
    # Re-opening Panel Manager on tab 2 switches existing tab instead of duplicating
    n_tabs_before = win.tabs.count()
    win.library(2)
    qapp.processEvents()
    assert win.tabs.count() == n_tabs_before
    assert lib_page.tool_widget.tabs.currentIndex() == 2

    win.archive_browser()
    qapp.processEvents()
    assert isinstance(win.tabs.currentWidget().tool_widget, ArchiveBrowser)

    win.open_export_studio(0)
    qapp.processEvents()
    es = win.tabs.currentWidget().tool_widget
    assert isinstance(es, ExportStudioDialog)
    # Export Studio layout presets, visible yellow swatch, and separate Output Format row
    assert es.layout_preset_cb.count() == 5
    es.layout_preset_cb.setCurrentText("Publication Figure (Journal Double-Col, 2 stacked, 600 DPI, PDF)")
    qapp.processEvents()
    assert es.panes_cb.currentData() == 2
    assert es.dpi_cb.currentData() == 600
    assert "PDF" in es.plot_fmt_cb.currentText()
    assert es.colours["yellow"].upper() == "#D99B00"
    es.tbl_shape_cb.setCurrentIndex(2)  # Binary 0/1 auto-selects NA missing code
    qapp.processEvents()
    assert es.tbl_missing_cb.currentText() == "NA"

    # 6. Closing a tool tab removes it and cleans up plot_windows
    pw_idx = win.tabs.indexOf(re_docked)
    win._on_tab_close_requested(pw_idx)
    qapp.processEvents()
    assert pw not in win.plot_windows

    # 7. Separate Windows mode opens tools directly as DetachedToolWindow
    win._apply_preferences(UiPreferences(tool_open_mode="Separate Windows"), save=False, retheme_app=False)
    win.plot_selected()
    qapp.processEvents()
    assert len(win._detached_windows) == 1
    assert isinstance(win._detached_windows[0].tool_widget, PlotWindow)
    win._detached_windows[0].close()
    qapp.processEvents()
    assert len(win._detached_windows) == 0

    # 8. Changing sample method resets reviewed=0, marks manual edits STALE, and Undo restores both!
    win.tabs.setCurrentIndex(0)
    sid0 = win.sm.rows[0]["sample_id"]
    c0 = ar.get_call(pid, sid0, "Fsyl_01")
    ar.edit_call(pid, sid0, DEMO_PANEL_NAME, c0, "manual check")
    win.sm.setData(win.sm.index(0, SamplesModel.COL_REVIEWED), Qt.Checked, Qt.CheckStateRole)
    assert win.sm.rows[0]["reviewed"] == 1
    assert "STALE" not in ar.get_call(pid, sid0, "Fsyl_01").flags

    win.sm.setData(
        win.sm.index(0, SamplesModel.COL_METHOD),
        "Microsatellite (Rolling-Minimum Baseline)",
        Qt.EditRole,
    )
    assert win.sm.rows[0]["reviewed"] == 0
    assert "STALE" in ar.get_call(pid, sid0, "Fsyl_01").flags

    win.undo.undo()
    assert win.sm.rows[0]["reviewed"] == 1
    assert "STALE" not in ar.get_call(pid, sid0, "Fsyl_01").flags

    win.close()


def test_v031_ux_improvements(tmp_path, qapp):
    """Verify v0.3.1 UX improvements:
    1) Opening any tool tab NEVER expands MainWindow size;
    2) Custom accent-colored '×' tab close button sits slightly left on transparent theme bg (no red);
    3) Projects in the Projects organizer expand to show samples directly;
    4) Project-aware Sample Inspector lives in natural places and supports switching samples in place.
    """
    from PySide6.QtCore import QSize
    from PySide6.QtGui import QColor
    from PySide6.QtWidgets import QTabBar, QTreeWidgetItem
    from fragmentmapper.gui.main_window import ProjectTreeWidget, ToolTabPage, _AccentCloseButton
    from fragmentmapper.gui.theme import active_theme_tokens

    ar = Archive(str(tmp_path / "v031_ux.sqlite"))
    info = load_demo_project(ar)
    pid = info["project_id"]

    win = MainWindow(ar)
    win._apply_preferences(
        UiPreferences(theme="Slate Dark", accent="Ocean Blue", tool_open_mode="Tabs in Main Window"),
        save=False,
        retheme_app=True,
    )
    win.open_project(pid)
    win.show()
    qapp.processEvents()
    initial_min_hint = win.minimumSizeHint()
    target_w = max(1200, initial_min_hint.width() + 20)
    target_h = max(660, initial_min_hint.height() + 20)
    win.resize(target_w, target_h)
    qapp.processEvents()
    expected_size = win.size()
    assert expected_size == QSize(target_w, target_h)

    # 1. Opening ALL 6 embedded tools must NEVER cause MainWindow to expand or grow minimumSizeHint
    for opener in (
        lambda: win.inspect_selected_sample(project_id=pid),
        lambda: win.plot_selected(),
        lambda: win.size_match(),
        lambda: win.library(0),
        lambda: win.archive_browser(),
        lambda: win.open_export_studio(0),
    ):
        opener()
        qapp.processEvents()
        assert win.size() == expected_size, f"Window expanded from {expected_size} to {win.size()}"
        assert win.minimumSizeHint().width() <= initial_min_hint.width()
        assert win.minimumSizeHint().height() <= initial_min_hint.height()

    # Switching across every tab must also keep exact window size
    for i in range(win.tabs.count()):
        win.tabs.setCurrentIndex(i)
        qapp.processEvents()
        assert win.size() == expected_size

    # 2. Custom accent-colored '×' tab close buttons (shifted slightly left, transparent bg, zero red)
    assert win.tabs.tabsClosable() is False
    tbar = win.tabs.tabBar()
    assert tbar.tabButton(0, QTabBar.RightSide) is None
    assert tbar.tabButton(1, QTabBar.RightSide) is None

    close_btn = tbar.tabButton(2, QTabBar.RightSide)
    assert isinstance(close_btn, _AccentCloseButton)
    assert close_btn.objectName() == "TabCloseButton"
    assert tbar.tabButton(2, QTabBar.LeftSide) is None

    # Render button directly onto transparent QImage to verify transparent bg & left-shifted accent '×'
    img = QImage(close_btn.size(), QImage.Format_ARGB32_Premultiplied)
    img.fill(Qt.transparent)
    close_btn.render(img)
    # Corners must be 100% transparent (no red box / opaque background)
    assert img.pixelColor(0, 0).alpha() == 0
    assert img.pixelColor(img.width() - 1, 0).alpha() == 0
    assert img.pixelColor(img.width() - 1, img.height() - 1).alpha() == 0
    # Painted pixels must sit left-of-center (cx ~ 7.5 in 22px width) and match accent color hue
    xs = [
        x
        for y in range(img.height())
        for x in range(img.width())
        if img.pixelColor(x, y).alpha() > 40
    ]
    assert xs, "Expected visible '×' glyph pixels"
    assert (sum(xs) / len(xs)) < (img.width() * 0.45), "Expected '×' to sit further left inside tab button"
    tok = active_theme_tokens()
    acc_col = QColor(str(tok["accent"]))
    # Find the highest-alpha pixel and confirm it matches Ocean Blue accent (blue > red, definitely not red!)
    opaque_cols = [
        img.pixelColor(x, y)
        for y in range(img.height())
        for x in range(img.width())
        if img.pixelColor(x, y).alpha() > 200
    ]
    assert opaque_cols
    assert any(c.blue() > c.red() and abs(c.blue() - acc_col.blue()) < 45 for c in opaque_cols)

    # Clicking the custom close button closes its tab cleanly
    n_before_close = win.tabs.count()
    last_idx = win.tabs.count() - 1
    last_close_btn = tbar.tabButton(last_idx, QTabBar.RightSide)
    assert isinstance(last_close_btn, _AccentCloseButton)
    last_close_btn.click()
    qapp.processEvents()
    assert win.tabs.count() == n_before_close - 1

    # 3. Expandable projects showing samples directly in Projects organizer
    proj_it = None
    for i in range(win.proj_tree.topLevelItemCount()):
        it = win.proj_tree.topLevelItem(i)
        if it.data(0, ProjectTreeWidget.ROLE_KIND) == "project" and int(it.data(0, ProjectTreeWidget.ROLE_ID)) == pid:
            proj_it = it
            break
    assert proj_it is not None
    assert proj_it.childIndicatorPolicy() == QTreeWidgetItem.ShowIndicator

    proj_it.setExpanded(True)
    qapp.processEvents()
    assert proj_it.childCount() == 8
    first_sample_it = proj_it.child(0)
    third_sample_it = proj_it.child(2)
    assert first_sample_it.data(0, ProjectTreeWidget.ROLE_KIND) == "sample"
    assert int(first_sample_it.data(0, ProjectTreeWidget.ROLE_PID)) == pid
    assert not bool(first_sample_it.flags() & Qt.ItemIsDragEnabled)
    assert not first_sample_it.icon(0).isNull()

    # Clicking a sample in the expanded Projects sidebar selects it in the Samples table
    third_sid = int(third_sample_it.data(0, ProjectTreeWidget.ROLE_ID))
    win._on_project_tree_clicked(third_sample_it)
    qapp.processEvents()
    sel_rows = win._selected_sample_rows()
    assert len(sel_rows) == 1 and int(sel_rows[0]["sample_id"]) == third_sid

    # Expansion state survives refresh_projects() and _persist_project_tree_structure() ignores sample children
    win.refresh_projects()
    qapp.processEvents()
    proj_it2 = win.proj_tree.topLevelItem(0)
    assert proj_it2.isExpanded()
    assert proj_it2.childCount() == 8
    win._persist_project_tree_structure("No-op reorder check")
    assert len(ar.projects()) == 1

    # Filtering by a sample name expands the project and shows matching sample(s)
    target_name = str(win.sm.rows[3]["sample_name"])
    win.proj_filter.setText(target_name)
    qapp.processEvents()
    assert win.proj_tree.topLevelItemCount() == 1
    filt_proj = win.proj_tree.topLevelItem(0)
    assert filt_proj.isExpanded()
    assert filt_proj.childCount() >= 1
    assert any(target_name in filt_proj.child(k).text(0) for k in range(filt_proj.childCount()))
    win.proj_filter.clear()
    qapp.processEvents()

    # 4. Project-aware Sample Inspector placement, sample switching, persistent tag filter, and single-instance reuse
    assert win.a_inspector not in win.main_tb.actions()
    assert hasattr(win, "btn_inspect_raw")
    win.inspect_selected_sample(project_id=pid)
    qapp.processEvents()
    insp_page = win.tabs.currentWidget()
    assert isinstance(insp_page, ToolTabPage)
    insp = insp_page.tool_widget
    assert isinstance(insp, SampleInspectorDialog)
    # Unified single-sidebar architecture: inner sidebar is hidden while docked in a tab
    # and automatically shown when popped out into a separate window
    assert insp.sample_sidebar.isHidden()
    assert insp.sample_list.count() == 8
    assert insp.close_bar.isHidden()

    # Step and switch between samples directly inside Sample Inspector
    sid_a = int(win.sm.rows[0]["sample_id"])
    sid_b = int(win.sm.rows[4]["sample_id"])
    insp.select_sample(sid_a)
    qapp.processEvents()
    assert insp.sid == sid_a
    assert "Pass" in insp.lbl_status_badge.text()
    assert insp.tag_table.rowCount() > 0
    assert insp.raw_traces is not None
    assert len(insp.ept_plots) == 4

    # Persistent tag filter survives sample switch
    insp.tag_filter.setText("Tmpr")
    qapp.processEvents()
    assert insp.tag_table.rowCount() >= 1
    insp.select_sample(sid_b)
    qapp.processEvents()
    assert insp.sid == sid_b
    assert insp.sample_row["id"] == sid_b
    assert insp.tag_filter.text() == "Tmpr"
    assert insp.tag_table.rowCount() >= 1

    insp.step_sample(1)
    qapp.processEvents()
    assert insp.sid == int(win.sm.rows[5]["sample_id"])

    # Re-invoking Sample Inspector for another sample reuses the existing tab (no duplicate!)
    tabs_before_reuse = win.tabs.count()
    sid_c = int(win.sm.rows[1]["sample_id"])
    win.inspect_selected_sample(sample_id=sid_c)
    qapp.processEvents()
    assert win.tabs.count() == tabs_before_reuse
    assert insp.sid == sid_c

    # Clicking a sample in the sidebar while Sample Inspector is active syncs the inspector live!
    proj_it3 = win.proj_tree.topLevelItem(0)
    samp_it6 = proj_it3.child(6)
    sid_6 = int(samp_it6.data(0, ProjectTreeWidget.ROLE_ID))
    win._on_project_tree_clicked(samp_it6)
    qapp.processEvents()
    assert insp.sid == sid_6

    # 5. Export Studio draft vs. publication-ready controls & live readiness banner
    win.open_export_studio(0)
    qapp.processEvents()
    es_page = win.tabs.currentWidget()
    es = es_page.tool_widget
    assert es.chk_exclude_stale.isChecked() is True
    assert es.chk_reviewed_only.isChecked() is False
    assert "Draft" in es.lbl_export_readiness.text()
    # Mark the active sample reviewed and toggle Reviewed samples only -> Publication-ready
    ar.update_project_sample(pid, sid_6, reviewed=1)
    es.all_rows = [dict(r) for r in ar.project_samples(pid)]
    es.chk_reviewed_only.setChecked(True)
    qapp.processEvents()
    assert "Publication-ready" in es.lbl_export_readiness.text()

    win.close()


def test_v041_unified_sidebar_multiselect_and_accent(tmp_path, qapp, monkeypatch):
    """Verify v0.4.1 UX & polish fixes:
    1) Neutral Mist + Ocean Blue default theme and live Accent Colour styling;
    2) Unified single-sidebar architecture (duplicate inner sidebars hidden when docked,
       automatically shown on Pop Out);
    3) Size Match Editor loads all project samples even when 1 sample is selected, supports
       ‹/› stepping + explicit Batch scope + smooth splitter resizing (low right-pane min width);
    4) Cmd/Ctrl+Click ExtendedSelection multi-select across Projects tree, PlotWindow, SizeMatch,
       and PanelManager + multi-sample live sync + QC filter chips + non-destructive multi-remove;
    5) Export & Print Studio top Sample Scope bar synced live with Projects sidebar.
    """
    from PySide6.QtWidgets import QAbstractItemView
    from dataclasses import replace
    from fragmentmapper.gui.main_window import DetachedToolWindow, ProjectTreeWidget, ToolTabPage
    from fragmentmapper.gui.theme import active_theme_tokens, build_qss

    ar = Archive(str(tmp_path / "v041_ux.sqlite"))
    info = load_demo_project(ar)
    pid = info["project_id"]

    # 1. Default theme = Neutral Mist + Ocean Blue; Accent Colour truly styles primary UI chrome
    prefs_default = UiPreferences()
    assert prefs_default.theme == "Neutral Mist"
    assert prefs_default.accent == "Ocean Blue"
    burg_prefs = UiPreferences(theme="Neutral Mist", accent="Burgundy")
    qss_burg = build_qss(burg_prefs)
    burg_hex = str(active_theme_tokens(burg_prefs)["accent"])
    assert f"background-color: {burg_hex};" in qss_burg
    assert f"border-top: 2px solid {burg_hex};" in qss_burg

    win = MainWindow(ar)
    win._apply_preferences(
        UiPreferences(theme="Neutral Mist", accent="Ocean Blue", tool_open_mode="Tabs in Main Window"),
        save=False,
        retheme_app=True,
    )
    win.open_project(pid)
    win.show()
    win.resize(max(1320, win.minimumSizeHint().width() + 40), 780)
    qapp.processEvents()

    # Live accent switch updates application QSS immediately (save=False to avoid altering host QSettings)
    win._apply_preferences(replace(win.prefs, accent="Burgundy"), save=False, retheme_app=True)
    qapp.processEvents()
    assert burg_hex in qapp.styleSheet()
    assert win.prefs.accent == "Burgundy"
    assert win._accent_actions["Burgundy"].isChecked()
    assert win.n_alleles.isVisible()
    win._apply_preferences(replace(win.prefs, accent="Ocean Blue"), save=False, retheme_app=True)
    qapp.processEvents()
    assert win.n_alleles.isVisible()

    # 2. Multi-select enabled in Projects organizer + single-row selection opens full Size Match roster
    assert win.proj_tree.selectionMode() == QAbstractItemView.ExtendedSelection
    win._select_sample_in_table(int(win.sm.rows[2]["sample_id"]))
    qapp.processEvents()
    assert len(win._selected_sample_rows()) == 1

    # Open Size Match Editor while 1 sample is selected -> MUST load all 8 project samples!
    win.size_match()
    qapp.processEvents()
    sm_page = win.tabs.currentWidget()
    assert isinstance(sm_page, ToolTabPage)
    sm = sm_page.tool_widget
    assert isinstance(sm, SizeMatchEditor)
    assert len(sm.rows) == 8
    assert sm.list.count() == 8
    assert sm.list.selectionMode() == QAbstractItemView.ExtendedSelection
    assert sm.cur["row"]["sample_id"] == int(win.sm.rows[2]["sample_id"])
    # Inner duplicate sidebar is hidden while docked; Batch scope defaults to active sample
    assert sm.sidebar.isHidden()
    assert sm.batch_scope_cb.currentData() == "active"
    assert "(1)" in sm.b_apply.text()
    assert sm.lbl_sample_pos.text() == "3/8"

    # Stepping with ‹ / › moves between samples and updates position counter
    sm.step_sample(1)
    qapp.processEvents()
    assert sm.lbl_sample_pos.text() == "4/8"
    assert sm.cur["row"]["sample_id"] == int(win.sm.rows[3]["sample_id"])
    # Switching Batch scope to All updates apply target count to 8
    idx_all = sm.batch_scope_cb.findData("all")
    sm.batch_scope_cb.setCurrentIndex(idx_all)
    qapp.processEvents()
    assert "(8)" in sm.b_apply.text()

    # Pop Out Size Match Editor -> inner SAMPLES sidebar appears AND drags left/right smoothly!
    assert sm.right_pane.minimumSizeHint().width() < 780
    sm_win = win._pop_out_tab_page(sm_page)
    qapp.processEvents()
    assert isinstance(sm_win, DetachedToolWindow)
    assert sm.sidebar.isVisible()
    sm.split.setSizes([200, 900])
    qapp.processEvents()
    w_small = sm.sidebar.width()
    sm.split.setSizes([340, 760])
    qapp.processEvents()
    w_large = sm.sidebar.width()
    assert w_large >= w_small + 80, f"SizeMatch sidebar splitter failed to resize ({w_small} -> {w_large})"
    # Re-dock -> inner sidebar hides again
    sm_page2 = win._dock_tool_window(sm_win)
    qapp.processEvents()
    assert sm.sidebar.isHidden()

    # 3. Open PlotWindow, SampleInspector, and ExportStudio as docked tabs -> inner sidebars hidden
    win.plot_selected()
    qapp.processEvents()
    pw_page = win.tabs.currentWidget()
    pw = pw_page.tool_widget
    assert isinstance(pw, PlotWindow)
    assert pw.sample_sidebar.isHidden()
    assert pw.list.selectionMode() == QAbstractItemView.ExtendedSelection
    assert len(pw.all_rows) == 8

    win.inspect_selected_sample(project_id=pid)
    qapp.processEvents()
    insp_page = win.tabs.currentWidget()
    insp = insp_page.tool_widget
    assert isinstance(insp, SampleInspectorDialog)
    assert insp.sample_sidebar.isHidden()
    insp_win = win._pop_out_tab_page(insp_page)
    qapp.processEvents()
    assert insp.sample_sidebar.isVisible()
    win._dock_tool_window(insp_win)
    qapp.processEvents()
    assert insp.sample_sidebar.isHidden()

    # Export Studio opened with 1 row selected in table defaults cleanly to ALL project samples (8/8)
    win.open_export_studio(0)
    qapp.processEvents()
    es_page = win.tabs.currentWidget()
    es = es_page.tool_widget
    assert isinstance(es, ExportStudioDialog)
    assert es.scope_cb.currentData() == "all"
    assert len(es.active_samples_and_labels()) == 8
    assert "8/8" in es.lbl_scope_count.text()

    # 4. Unified live multi-select sync from PROJECTS sidebar to ALL docked tools!
    proj_it = win.proj_tree.topLevelItem(0)
    proj_it.setExpanded(True)
    qapp.processEvents()
    assert proj_it.childCount() == 8

    win.proj_tree.clearSelection()
    for k in (1, 3, 5):
        proj_it.child(k).setSelected(True)
    win.proj_tree.setCurrentItem(proj_it.child(5), 0, QItemSelectionModel.NoUpdate)
    qapp.processEvents()

    sel_sids = {int(proj_it.child(k).data(0, ProjectTreeWidget.ROLE_ID)) for k in (1, 3, 5)}
    assert {int(r["sample_id"]) for r in win._selected_sample_rows()} == sel_sids
    assert pw.checked_sids == sel_sids and len(pw.rows) == 3
    assert sm.batch_scope_cb.currentData() == "selected"
    assert "(3)" in sm.b_apply.text()
    assert es.scope_cb.currentData() == "selected"
    assert len(es.active_samples_and_labels()) == 3
    assert "3/8" in es.lbl_scope_count.text()
    assert insp.sid == int(proj_it.child(5).data(0, ProjectTreeWidget.ROLE_ID))

    # Clicking the active project header resets docked Plot, SizeMatch, and Export Studio to ALL 8 samples
    win.proj_tree.clearSelection()
    proj_it.setSelected(True)
    win.proj_tree.setCurrentItem(proj_it)
    win._on_project_tree_clicked(proj_it)
    qapp.processEvents()
    assert len(pw.rows) == 8
    assert sm.batch_scope_cb.currentData() == "all"
    assert es.scope_cb.currentData() == "all"
    assert len(es.active_samples_and_labels()) == 8

    # 5. Sidebar QC filter chips filter expanded project samples cleanly
    win._proj_qc_btns["flagged"].click()
    qapp.processEvents()
    proj_it_f = win.proj_tree.topLevelItem(0)
    assert proj_it_f.isExpanded()
    assert 1 <= proj_it_f.childCount() < 8
    win._proj_qc_btns["all"].click()
    qapp.processEvents()
    assert win.proj_tree.topLevelItem(0).childCount() == 8

    # 6. Multi-sample removal from Projects sidebar syncs ALL open project tools non-destructively
    s_rem = [int(win.sm.rows[6]["sample_id"]), int(win.sm.rows[7]["sample_id"])]
    fsa_paths = [win.sm.rows[6]["path"], win.sm.rows[7]["path"]]
    win._remove_samples_from_projects({pid: s_rem}, confirm=False)
    qapp.processEvents()
    assert len(win.sm.rows) == 6
    assert len(pw.all_rows) == 6
    assert len(es.all_rows) == 6
    assert insp.sample_list.count() == 6
    assert all(os.path.exists(p) for p in fsa_paths)  # original .fsa files untouched on disk!

    # Live Slate Dark + Forest Teal switch preserves Alleles combo & Export Studio multi-page preview height
    win._apply_preferences(
        UiPreferences(theme="Slate Dark", accent="Forest Teal", tool_open_mode="Tabs in Main Window"),
        save=False,
        retheme_app=True,
    )
    qapp.processEvents()
    assert win.n_alleles.isVisible()
    es.tabs.setCurrentIndex(1)
    qapp.processEvents()
    assert es.preview_container.height() >= 2500
    win._apply_preferences(UiPreferences(), save=False, retheme_app=True)
    qapp.processEvents()

    # 7. Panel Manager multi-select marker deletion removes multiple selected markers at once
    from PySide6.QtWidgets import QMessageBox
    win.library(0)
    qapp.processEvents()
    lib = win.tabs.currentWidget().tool_widget
    assert lib.pm.mt.selectionMode() == QAbstractItemView.ExtendedSelection
    assert lib.pm.bt.selectionMode() == QAbstractItemView.ExtendedSelection
    n_mk_before = lib.pm.mt.rowCount()
    assert n_mk_before >= 4
    lib.pm.mt.clearSelection()
    lib.pm.mt.selectionModel().select(
        lib.pm.mt.model().index(0, 0), QItemSelectionModel.Select | QItemSelectionModel.Rows
    )
    lib.pm.mt.selectionModel().select(
        lib.pm.mt.model().index(1, 0), QItemSelectionModel.Select | QItemSelectionModel.Rows
    )
    monkeypatch.setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.Yes))
    lib.pm.del_marker()
    qapp.processEvents()
    assert lib.pm.mt.rowCount() == n_mk_before - 2

    win.close()


def test_v042_real_qt_signal_triggers_never_leak_bool(qapp, tmp_path, monkeypatch):
    """Regression test: real QAction.trigger() / QToolButton.click() (which emit checked=False)
    must open every tool cleanly without leaking bool into optional slot parameters."""
    import sys
    import traceback
    from PySide6.QtWidgets import QDialog, QInputDialog, QMessageBox
    from fragmentmapper.core.archive import Archive
    from fragmentmapper.core.mockdata import load_demo_project
    from fragmentmapper.gui.archive_browser import ArchiveBrowser
    from fragmentmapper.gui.export_studio import ExportStudioDialog
    from fragmentmapper.gui.inspector import SampleInspectorDialog
    from fragmentmapper.gui.library import LibraryManager
    from fragmentmapper.gui.main_window import MainWindow, MultiSortDialog, ToolTabPage
    from fragmentmapper.gui.plotwindow import PlotWindow
    from fragmentmapper.gui.sizematch import SizeMatchEditor

    slot_errors = []
    old_hook = sys.excepthook

    def _capture_hook(exc_type, exc_val, exc_tb):
        slot_errors.append("".join(traceback.format_exception(exc_type, exc_val, exc_tb)))

    sys.excepthook = _capture_hook
    try:
        ar = Archive(str(tmp_path / "test_signals.sqlite"))
        pid = load_demo_project(ar)["project_id"]
        win = MainWindow(ar)
        win.open_project(pid)
        win.show()
        qapp.processEvents()

        # 1. Trigger EVERY tool QAction via real Qt signal (.trigger() emits checked=False)
        for action, cls in (
            (win.a_size, SizeMatchEditor),
            (win.a_plot, PlotWindow),
            (win.a_panels, LibraryManager),
            (win.a_archive, ArchiveBrowser),
            (win.a_exp_tb, ExportStudioDialog),
            (win.a_inspector, SampleInspectorDialog),
        ):
            action.trigger()
            qapp.processEvents()
            cur = win.tabs.currentWidget()
            assert isinstance(cur, ToolTabPage) and isinstance(cur.tool_widget, cls), (
                f"{action.text()}.trigger() failed to open {cls.__name__}"
            )

        # 2. Click actual QToolButtons on the main toolbar (Size Match, Plots, Panels, Archive, Export)
        btn_expected = {
            "Size Match": SizeMatchEditor,
            "Plots": PlotWindow,
            "Panels": LibraryManager,
            "Archive": ArchiveBrowser,
            "Export": ExportStudioDialog,
        }
        clicked_names = set()
        for act_i in win.main_tb.actions():
            lbl = act_i.iconText() or act_i.text()
            if lbl in btn_expected:
                wg = win.main_tb.widgetForAction(act_i)
                assert wg is not None and wg.isVisible()
                wg.click()
                qapp.processEvents()
                cur = win.tabs.currentWidget()
                assert isinstance(cur, ToolTabPage) and isinstance(cur.tool_widget, btn_expected[lbl]), (
                    f"Toolbar click on '{lbl}' failed to open {btn_expected[lbl].__name__}"
                )
                clicked_names.add(lbl)
        assert clicked_names == set(btn_expected.keys())

        # 3. Direct bool-guard checks (simulating Qt signal connections passing False)
        win.size_match(False)
        qapp.processEvents()
        assert isinstance(win.tabs.currentWidget().tool_widget, SizeMatchEditor)

        win.open_export_studio(False)
        qapp.processEvents()
        assert isinstance(win.tabs.currentWidget().tool_widget, ExportStudioDialog)

        win.inspect_selected_sample(False)
        qapp.processEvents()
        assert isinstance(win.tabs.currentWidget().tool_widget, SampleInspectorDialog)

        # 4. Edit -> Multi-Level Sort on Genotypes tab must sort genotype columns (not leak for_genotypes=False)
        seen_sort_cols = []
        orig_init = MultiSortDialog.__init__

        def _spy_init(self_dlg, columns, *a, **kw):
            seen_sort_cols.append(list(columns))
            orig_init(self_dlg, columns, *a, **kw)

        monkeypatch.setattr(MultiSortDialog, "__init__", _spy_init)
        monkeypatch.setattr(MultiSortDialog, "exec", lambda self_dlg: QDialog.Rejected)
        monkeypatch.setattr(QInputDialog, "getText", staticmethod(lambda *a, **k: ("", False)))
        monkeypatch.setattr(QMessageBox, "information", staticmethod(lambda *a, **k: QMessageBox.Ok))

        win.tabs.setCurrentIndex(1)  # Genotypes tab
        qapp.processEvents()
        sort_action = None
        for m in win.menuBar().actions():
            sub = m.menu()
            if sub:
                for a in sub.actions():
                    if "Multi-Level Sort" in a.text():
                        sort_action = a
                        break
        assert sort_action is not None
        sort_action.trigger()
        qapp.processEvents()
        assert seen_sort_cols and seen_sort_cols[-1] == list(win.gm.cols), (
            "Edit -> Multi-Level Sort on Genotypes tab received wrong columns (bool leaked into for_genotypes!)"
        )

        # 5. Samples tab Inspect button click opens SampleInspectorDialog
        win.tabs.setCurrentIndex(0)
        qapp.processEvents()
        win.btn_inspect_raw.click()
        qapp.processEvents()
        assert isinstance(win.tabs.currentWidget().tool_widget, SampleInspectorDialog)

        win.close()
    finally:
        sys.excepthook = old_hook

    assert not slot_errors, "Uncaught Qt slot exceptions detected:\n" + "\n".join(slot_errors)


def test_v043_overlay_per_marker_review_and_laptop_windows(qapp, tmp_path):
    """Verify v0.4.3 colleague UX improvements:
    1. Overlay Samples works immediately without Split Dyes (1 combined graph with ALL active samples)
       as well as orthogonally with Split Dyes + Edit Bins.
    2. Independent per-marker reviewed (✓) vs flagged (⚑) status on the same sample, synced across
       Genotypes table, filters, Projects sidebar badges/Flagged chip, PlotWindow, and Undo/Redo.
    3. Size Match Editor & Panel Manager shrink cleanly for 13-inch laptops with native maximize/snap flags.
    """
    from PySide6.QtCore import Qt
    from fragmentmapper.core.archive import Archive
    from fragmentmapper.core.mockdata import load_demo_project
    from fragmentmapper.gui.main_window import MainWindow, ProjectTreeWidget
    from fragmentmapper.gui.preferences import UiPreferences

    ar = Archive(str(tmp_path / "test_v043.sqlite"))
    pid = load_demo_project(ar)["project_id"]
    win = MainWindow(ar)
    win.open_project(pid)
    win.show()
    qapp.processEvents()

    # 1. Overlay Samples without Split Dyes -> 1 combined graph overlaying ALL 8 samples (not capped at 4/page)
    win.a_plot.trigger()
    qapp.processEvents()
    pw = win.tabs.currentWidget().tool_widget
    assert pw.overlay_samples_chk.isEnabled()
    assert not pw.split_dyes_chk.isChecked()

    pw.overlay_samples_chk.setChecked(True)
    qapp.processEvents()
    assert not pw.split_dyes_chk.isChecked()
    assert len(pw.panes) == 1
    assert pw.panes[0].is_overlay
    assert len(pw.panes[0].overlay_rows) == 8
    assert len(pw.panes[0].overlay_traces) == 8 * len(pw.visible_dyes())

    pw.edit_bins_btn.setChecked(True)
    qapp.processEvents()
    assert len(pw.panes[0].edit_regions) > 0

    # Orthogonal Split + Overlay -> 1 pane per visible dye, each overlaying all 8 samples
    pw.split_dyes_chk.setChecked(True)
    qapp.processEvents()
    assert len(pw.panes) == len(pw.visible_dyes())
    assert all(pn.is_overlay and len(pn.overlay_rows) == 8 for pn in pw.panes)

    # Unchecking Split preserves Overlay cleanly
    pw.split_dyes_chk.setChecked(False)
    qapp.processEvents()
    assert pw.overlay_samples_chk.isEnabled() and pw.overlay_samples_chk.isChecked()
    assert len(pw.panes) == 1
    pw.edit_bins_btn.setChecked(False)
    pw.overlay_samples_chk.setChecked(False)
    qapp.processEvents()

    # 2. Per-marker reviewed vs flagged independently on the same sample
    sid0 = win.gm.rows[0]["sample_id"]
    same_sample = [r for r in win.gm.rows if r["sample_id"] == sid0]
    assert len(same_sample) >= 2
    mk_a, mk_b = same_sample[0]["marker"], same_sample[1]["marker"]

    win.gm.set_review_statuses([same_sample[0]], "reviewed")
    win.gm.set_review_statuses([same_sample[1]], "flagged")
    qapp.processEvents()

    # Genotypes table Review filter dropdown isolates flagged vs reviewed markers accurately
    win.g_review_cb.setCurrentIndex(win.g_review_cb.findData("flagged"))
    qapp.processEvents()
    assert win.gp.rowCount() == 1
    assert win.gm.rows[win.gp.mapToSource(win.gp.index(0, 0)).row()]["marker"] == mk_b

    win.g_review_cb.setCurrentIndex(win.g_review_cb.findData("reviewed"))
    qapp.processEvents()
    assert win.gp.rowCount() == 1
    assert win.gm.rows[win.gp.mapToSource(win.gp.index(0, 0)).row()]["marker"] == mk_a

    win.g_review_cb.setCurrentIndex(win.g_review_cb.findData("all"))
    qapp.processEvents()

    # Projects sidebar shows ⚑1 badge on the flagged sample and includes it in the Flagged QC chip
    proj_it = win.proj_tree.topLevelItem(0)
    proj_it.setExpanded(True)
    qapp.processEvents()
    sample_node = next(
        proj_it.child(i)
        for i in range(proj_it.childCount())
        if int(proj_it.child(i).data(0, ProjectTreeWidget.ROLE_ID)) == sid0
    )
    assert "⚑1" in sample_node.text(0)
    assert mk_b in sample_node.toolTip(0)

    # PlotWindow displays ✓ and ⚑ badges on marker bars and supports undoable marker status edits
    pn0 = next(p for p in pw.panes if p.sid == sid0)
    assert pn0.review_statuses.get(mk_a) == "reviewed"
    assert pn0.review_statuses.get(mk_b) == "flagged"
    assert any("✓" in t.textItem.toPlainText() for t in pn0.marker_texts)
    assert any("⚑" in t.textItem.toPlainText() for t in pn0.marker_texts)

    pw.set_marker_review_status(pn0, mk_b, "reviewed")
    qapp.processEvents()
    assert ar.project_call_review_statuses(pid, sid0)[(sid0, mk_b)] == "reviewed"
    win.undo.undo()
    qapp.processEvents()
    assert ar.project_call_review_statuses(pid, sid0)[(sid0, mk_b)] == "flagged"

    # 3. Laptop-friendly window shrinking & native maximize/snap flags for SizeMatch and PanelManager
    win._apply_preferences(UiPreferences(tool_open_mode="Separate Windows"), save=False, retheme_app=False)
    qapp.processEvents()

    win.a_size.trigger()
    qapp.processEvents()
    dw_sm = win._detached_windows[-1]
    assert bool(dw_sm.windowFlags() & Qt.WindowMaximizeButtonHint)
    assert dw_sm.minimumSizeHint().width() <= 640
    dw_sm.resize(640, 600)
    qapp.processEvents()
    assert dw_sm.width() <= 640 and dw_sm.height() <= 600

    win.a_panels.trigger()
    qapp.processEvents()
    dw_pm = win._detached_windows[-1]
    assert bool(dw_pm.windowFlags() & Qt.WindowMaximizeButtonHint)
    assert dw_pm.minimumSizeHint().width() <= 660
    dw_pm.resize(660, 600)
    qapp.processEvents()
    assert dw_pm.width() <= 660 and dw_pm.height() <= 600

    dw_sm.close()
    dw_pm.close()
    win.close()


def test_v044_zero_unescaped_ampersands_and_zero_clipped_controls(qapp, tmp_path):
    """Regression guard across every main surface & dialog:
    1. No unescaped single '&' (rendering as mnemonic underscore '_') in any visible button,
       checkbox, groupbox, tab, or menu action (beyond intentional top-level menu accelerators).
    2. No clipped/squashed buttons (e.g. UpdateDialog 'Download & Install', sidebar QC chips,
       SizeMatchEditor top controls at narrow laptop width, or Export Studio controls).
    """
    import re
    from PySide6.QtGui import QFont, QFontMetrics
    from PySide6.QtWidgets import QAbstractButton, QCheckBox, QGroupBox, QLabel, QRadioButton, QTabBar, QToolButton
    from fragmentmapper.core.archive import Archive
    from fragmentmapper.core.mockdata import load_demo_project
    from fragmentmapper.core.updater import ReleaseAsset, ReleaseInfo, UpdateCheckResult
    from fragmentmapper.gui.main_window import MainWindow
    from fragmentmapper.gui.preferences import AppearancePreferencesDialog, UiPreferences
    from fragmentmapper.gui.theme import apply_desktop_theme
    from fragmentmapper.gui.updater_dialog import UpdateDialog

    apply_desktop_theme(qapp, UiPreferences())
    ar = Archive(str(tmp_path / "test_v044.sqlite"))
    pid = load_demo_project(ar)["project_id"]
    win = MainWindow(ar)
    win.open_project(pid)
    win.resize(1280, 780)
    win.show()
    qapp.processEvents()

    def _assert_clean_surface(root, label: str):
        qapp.processEvents()
        for b in root.findChildren(QAbstractButton):
            if not b.isVisible() or not b.text():
                continue
            txt = b.text()
            assert not re.search(r"(?<!&)&(?!&)", txt), f"{label}: unescaped '&' in {type(b).__name__}: {txt!r}"
            disp = txt.replace("&&", "&")
            f = QFont(b.font())
            if b.objectName() == "PrimaryButton":
                f.setWeight(QFont.DemiBold)
            tw = QFontMetrics(f).horizontalAdvance(disp)
            icon_w = (b.iconSize().width() + 4) if not b.icon().isNull() else 0
            # Ensure visible text actually fits inside button width
            pad = 16 if isinstance(b, (QCheckBox, QRadioButton)) else (4 if isinstance(b, QToolButton) else 10)
            assert b.width() >= tw + icon_w + pad, (
                f"{label}: clipped {type(b).__name__} {disp!r}: w={b.width()} < need={tw + icon_w + pad} (tw={tw})"
            )
        for gb in root.findChildren(QGroupBox):
            if gb.isVisible():
                assert not re.search(r"(?<!&)&(?!&)", gb.title()), f"{label}: unescaped '&' in QGroupBox: {gb.title()!r}"
        for tb in root.findChildren(QTabBar):
            if tb.isVisible():
                for i in range(tb.count()):
                    t = tb.tabText(i)
                    assert not re.search(r"(?<!&)&(?!&)", t), f"{label}: unescaped '&' in QTabBar: {t!r}"
        for lb in root.findChildren(QLabel):
            if lb.isVisible():
                t = lb.text()
                if lb.buddy() is None:
                    assert "&&" not in t, f"{label}: literal '&&' in QLabel: {t!r}"
                else:
                    assert not re.search(r"(?<!&)&(?!&)", t), f"{label}: unescaped '&' in buddy QLabel: {t!r}"

    # 1. Menu bar items have no mid-label unescaped '&' (e.g. 'Plots & Report')
    for ma in win.menuBar().actions():
        sub = ma.menu()
        if sub:
            for a in sub.actions():
                if a.text() and not a.isSeparator():
                    assert not re.search(r" &(?!&)", a.text()), f"MenuBar unescaped '&': {a.text()!r}"

    # 2. MainWindow Samples & Genotypes + sidebar header/QC chips
    _assert_clean_surface(win, "MainWindow:Samples")
    win.tabs.setCurrentIndex(1)
    _assert_clean_surface(win, "MainWindow:Genotypes")

    # 3. Every docked tool & its sub-tabs
    for name, act in (
        ("Plots", win.a_plot),
        ("SizeMatch", win.a_size),
        ("Panels", win.a_panels),
        ("Inspector", win.a_inspector),
        ("Archive", win.a_archive),
        ("Export", win.a_exp_tb),
    ):
        act.trigger()
        qapp.processEvents()
        tw = win.tabs.currentWidget().tool_widget
        _assert_clean_surface(tw, f"Docked:{name}")
        if hasattr(tw, "tabs"):
            for ti in range(tw.tabs.count()):
                tw.tabs.setCurrentIndex(ti)
                _assert_clean_surface(tw, f"Docked:{name}:tab{ti}")

    # 4. UpdateDialog in both installer-only and git+installer modes (exact user-reported surface!)
    asset = ReleaseAsset(
        name="FragmentMapper-0.4.4-macos-arm64.dmg",
        download_url="https://example.com/a.dmg",
        size=50_000_000,
        content_type="application/octet-stream",
    )
    rel = ReleaseInfo(
        tag_name="v0.4.4",
        version="0.4.4",
        name="FragmentMapper v0.4.4",
        html_url="https://github.com/nnamremmizxilef/fragmentmapper/releases/tag/v0.4.4",
        body="Polish release",
        published_at="2026-12-11T12:00:00Z",
        prerelease=False,
        assets=[asset],
    )
    ud = UpdateDialog(parent=win, auto_check=False)
    ud._git_root = None
    ud.show()
    ud.display_result(UpdateCheckResult(current_version="0.4.3", latest=rel, update_available=True, recommended_asset=asset))
    _assert_clean_surface(ud, "UpdateDialog:installer")
    assert ud.btn_install.text() == "Download && Install"
    assert ud.btn_install.width() >= ud.btn_install.sizeHint().width()

    ud._git_root = "/fake/git/checkout"
    ud.display_result(UpdateCheckResult(current_version="0.4.3", latest=rel, update_available=True, recommended_asset=asset))
    _assert_clean_surface(ud, "UpdateDialog:git+installer")
    ud.close()

    # 5. Preferences dialog + narrow popped-out SizeMatchEditor
    pd = AppearancePreferencesDialog(win.prefs, parent=win)
    pd.show()
    _assert_clean_surface(pd, "AppearancePreferencesDialog")
    pd.close()

    win.a_size.trigger()
    qapp.processEvents()
    dw_sm = win._pop_out_tab_page(win.tabs.currentWidget())
    dw_sm.resize(700, 620)
    _assert_clean_surface(dw_sm, "Popped:SizeMatch@700")
    dw_sm.close()

    win.close()


def test_v044_bins_io_small_peaks_default_bin_width_and_global_uniform_y(qapp, tmp_path, monkeypatch):
    """End-to-end GUI verification of colleague feedback round 2 bundled into v0.4.4:
    1. Panel Manager Bins export/import roundtrip (including stale-snapshot sync, custom names, standalone *_Bins.txt).
    2. Default Bin Width (±bp) persistence, Apply to Marker/Panel, Add Bin, and ±0.10 bp Widen/Narrow steps.
    3. Selecting/replacing alleles with smaller sub-threshold trace peaks + Undo/Redo.
    4. Global Uniform Y locking identical Y-scale across all active samples and partial last pages.
    """
    import re
    import numpy as np
    from PySide6.QtWidgets import QFileDialog, QMessageBox
    from fragmentmapper.core.archive import Archive
    from fragmentmapper.core.mockdata import load_demo_project
    from fragmentmapper.core.panels import Bin
    from fragmentmapper.gui.library import PanelManager
    from fragmentmapper.gui.main_window import MainWindow

    ar = Archive(str(tmp_path / "v044_fb.sqlite"))
    info = load_demo_project(ar)
    pid = info["project_id"]

    win = MainWindow(ar)
    win.open_project(pid)
    win.show()
    qapp.processEvents()

    # --- 1. Bins export/import + stale snapshot fix + Default Bin Width ---
    win.a_panels.trigger()
    qapp.processEvents()
    lib = win.tabs.currentWidget().tool_widget
    pm = lib.pm
    assert pm.cur is not None
    pname = pm.cur.name
    orig_panel = ar.panels()[pname]
    orig_bin_count = sum(len(m.bins) for m in orig_panel.markers)
    assert orig_bin_count > 0

    # Simulate an edit made outside Panel Manager (e.g. in Samples Plot) while Panel Manager stays open
    live_p = ar.panels()[pname]
    live_p.markers[0].bins.append(Bin("999", live_p.markers[0].max_bp - 1.0, 0.42, 0.42))
    ar.save_panel(live_p)
    win._on_panel_edited_in_plot()
    qapp.processEvents()
    assert any(b.name == "999" for b in pm.cur.markers[0].bins)

    # Export with a filename that does NOT contain '_Panels' (previously caused self-select bug on import!)
    exp_panels = str(tmp_path / "MyExportedKit.txt")
    exp_bins = str(tmp_path / "MyExportedKit_Bins.txt")
    info_msgs = []
    monkeypatch.setattr(QFileDialog, "getSaveFileName", lambda *a, **kw: (exp_panels, "Text (*.txt)"))
    monkeypatch.setattr(QMessageBox, "information", lambda _p, t, m, *a, **kw: (info_msgs.append((t, m)), QMessageBox.Ok)[1])
    monkeypatch.setattr(QMessageBox, "question", lambda *a, **kw: QMessageBox.Yes)
    pm.export_kit()
    assert os.path.exists(exp_panels) and os.path.exists(exp_bins)
    assert f"{orig_bin_count + 1} allele bin(s)" in info_msgs[-1][1]
    assert PanelManager._guess_bins_path(exp_panels) == exp_bins

    # Wipe all bins, then re-import via standard 2-dialog flow
    wiped = ar.panels()[pname]
    for mk in wiped.markers:
        mk.bins = []
    ar.save_panel(wiped)
    pm.reload_from_archive()
    assert sum(len(m.bins) for m in pm.cur.markers) == 0

    dlg_seq = iter([(exp_panels, ""), (exp_bins, "")])
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *a, **kw: next(dlg_seq))
    pm.import_kit()
    qapp.processEvents()
    assert sum(len(m.bins) for m in ar.panels()[pname].markers) == orig_bin_count + 1
    assert f"{orig_bin_count + 1} allele bins" in info_msgs[-1][1]

    # Wipe bins again, then import ONLY the standalone *_Bins.txt file directly in dialog 1!
    wiped2 = ar.panels()[pname]
    for mk in wiped2.markers:
        mk.bins = []
    ar.save_panel(wiped2)
    pm.reload_from_archive()
    monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *a, **kw: (exp_bins, ""))
    pm.import_kit()
    qapp.processEvents()
    assert sum(len(m.bins) for m in ar.panels()[pname].markers) == orig_bin_count + 1
    assert f"Imported {orig_bin_count + 1} allele bin(s)" in info_msgs[-1][1]

    # --- 2. Default Bin Width (±bp) ---
    pm.default_bin_hw_spin.setValue(0.35)
    qapp.processEvents()
    assert ar.setting("default_bin_half_width") == pytest.approx(0.35)

    pm.mt.selectRow(0)
    qapp.processEvents()
    prev_n = len(pm.cur.markers[0].bins)
    pm.add_bin()
    assert len(pm.cur.markers[0].bins) == prev_n + 1
    assert pm.cur.markers[0].bins[-1].left == pytest.approx(0.35)
    assert pm.cur.markers[0].bins[-1].right == pytest.approx(0.35)

    n_mk_upd = pm.apply_default_bin_width("marker")
    assert n_mk_upd == len(pm.cur.markers[0].bins)
    assert all(b.left == pytest.approx(0.35) and b.right == pytest.approx(0.35) for b in pm.cur.markers[0].bins)

    pm.default_bin_hw_spin.setValue(0.25)
    n_pan_upd = pm.apply_default_bin_width("panel")
    assert n_pan_upd == sum(len(m.bins) for m in pm.cur.markers)
    for mk in ar.panels()[pname].markers:
        for b in mk.bins:
            assert b.left == pytest.approx(0.25) and b.right == pytest.approx(0.25)

    # Ensure PanelManager stays laptop-friendly narrow on macOS (well below 660 px Windows budget)
    assert pm.minimumSizeHint().width() <= 520

    # --- 3. Smaller / sub-threshold peak selection + ±0.10 bp bin width adjust ---
    win.a_plot.trigger()
    qapp.processEvents()
    pw = win.tabs.currentWidget().tool_widget
    assert pw._default_bin_half_width() == pytest.approx(0.25)

    pn0 = pw.panes[0]
    p0 = pw.panel(pn0)
    mk0 = p0.markers[0]
    d0 = mk0.dye_index
    # Verify ±0.10 bp widen/narrow step works cleanly
    b0 = mk0.bins[0]
    w_before = b0.left
    pw.adjust_bin_width(pn0, mk0, b0, 0.10)
    assert ar.panels()[p0.name].marker(mk0.name).bins[0].left == pytest.approx(round(w_before + 0.10, 2))
    pw.adjust_bin_width(pn0, mk0, ar.panels()[p0.name].marker(mk0.name).bins[0], -0.10)
    assert ar.panels()[p0.name].marker(mk0.name).bins[0].left == pytest.approx(w_before)

    # Refresh live Pane reference after adjust_bin_width rebuilt panes
    pn0 = pw.panes[0]
    p0 = pw.panel(pn0)
    mk0 = p0.markers[0]
    d0 = mk0.dye_index
    b0 = mk0.bins[0]

    # Inject a small 28 RFU sub-threshold peak (not in ana.peaks[d0]) at an uncalled bp inside mk0
    cur_call = pn0.calls[mk0.name]
    called_sizes = [a.size for a in cur_call.alleles]
    target_bp = None
    for cand_bp in np.linspace(mk0.min_bp + 4.0, mk0.max_bp - 4.0, 25):
        if all(abs(cand_bp - cs) > 3.0 for cs in called_sizes):
            target_bp = float(cand_bp)
            break
    assert target_bp is not None

    cd0 = pn0.cached
    k_idx = int(np.argmin(np.abs(cd0.x_bp - target_bp)))
    real_bp = float(cd0.x_bp[k_idx])
    real_scan = int(cd0.scans_bp[k_idx])
    # Craft a clean small 28 RFU Gaussian bump on the trace (below min_height so NOT in ana.peaks)
    for offset in range(-4, 5):
        kk = k_idx + offset
        ss = real_scan + offset
        val = 28.0 * float(np.exp(-0.5 * (offset / 1.4) ** 2))
        if 0 <= kk < len(cd0.y_bp[d0]):
            cd0.y_bp[d0][kk] = val
        if 0 <= ss < cd0.ana.signal.shape[1]:
            cd0.ana.signal[d0, ss] = val

    hit = pw._nearest_trace_peak(pn0, real_bp, 28.0, tol_px=14.0, preferred_dye=d0)
    assert hit is not None
    assert hit["detected"] is False
    assert hit["dye"] == d0
    assert abs(hit["raw_size"] - real_bp) < 0.25
    assert hit["height"] == pytest.approx(28.0, abs=1.0)

    cands = pw._candidate_peaks_in_marker(pn0, mk0, exclude_sizes=tuple(called_sizes))
    assert any(not c["detected"] and abs(c["raw_size"] - real_bp) < 0.25 for c in cands)

    # Add sub-threshold peak as an allele, verify persisted & undoable
    n_orig_alleles = len(cur_call.alleles)
    assert pw.add_manual_peak_allele(pn0, hit, marker=mk0) is True
    qapp.processEvents()
    assert len(pn0.calls[mk0.name].alleles) == n_orig_alleles + 1
    assert any(abs(a.size - real_bp) < 0.3 and a.edited for a in pn0.calls[mk0.name].alleles)
    pw.undo.undo()
    qapp.processEvents()
    assert len(pn0.calls[mk0.name].alleles) == n_orig_alleles

    # Replace allele 0 with the smaller peak, verify count preserved & undoable
    old_a0_size = pn0.calls[mk0.name].alleles[0].size
    assert pw.add_manual_peak_allele(pn0, hit, marker=mk0, replace_idx=0) is True
    qapp.processEvents()
    assert len(pn0.calls[mk0.name].alleles) == n_orig_alleles
    assert any(abs(a.size - real_bp) < 0.3 for a in pn0.calls[mk0.name].alleles)
    pw.undo.undo()
    qapp.processEvents()
    assert any(abs(a.size - old_a0_size) < 0.05 for a in pn0.calls[mk0.name].alleles)

    # Inspect live _build_context_menu actions for label right-click, small-peak right-click, and ±0.10 bp bin menu
    from PySide6.QtCore import QPointF

    def _collect_menu(m):
        items = []
        for act in m.actions():
            if act.text():
                items.append(act.text())
            if act.menu() is not None:
                items.extend(_collect_menu(act.menu()))
        return items

    # (a) Right-click on existing allele label
    lbl_items = _collect_menu(pw._build_context_menu(pn0, QPointF(old_a0_size, 500.0), (mk0.name, 0)))
    assert "Replace with Another Peak" in lbl_items
    assert "Add Another Peak as Allele" in lbl_items
    assert any("sub-threshold" in t for t in lbl_items)
    assert all(not re.search(r"(?<!&)&(?!&)", t) for t in lbl_items), f"Unescaped & in label menu: {lbl_items}"

    # (b) Right-click directly on the small sub-threshold peak
    pk_items = _collect_menu(pw._build_context_menu(pn0, QPointF(real_bp, 28.0), None))
    assert any(t.startswith("+ Add Peak as Allele") for t in pk_items)
    assert any("Replace" in t and "This Peak" in t for t in pk_items)
    assert all(not re.search(r"(?<!&)&(?!&)", t) for t in pk_items), f"Unescaped & in peak menu: {pk_items}"

    # (c) Right-click on a bin -> verify ±0.10 bp steps (never ±0.20 bp)
    bin_items = _collect_menu(pw._build_context_menu(pn0, QPointF(b0.size, 50.0), None))
    assert "Widen Bin (+0.10 bp)" in bin_items
    assert "Narrow Bin (-0.10 bp)" in bin_items
    assert not any("0.20 bp" in t for t in bin_items)
    assert all(not re.search(r"(?<!&)&(?!&)", t) for t in bin_items), f"Unescaped & in bin menu: {bin_items}"

    # --- 4. Global Uniform Y across ALL pages (including partial last page!) ---
    assert len(pw.rows) >= 5  # demo project has 6 samples
    pw.pp_cb.setCurrentText("4")
    pw._on_per_page_changed()
    qapp.processEvents()
    assert len(pw.panes) == 4  # Page 0: 4 panes; Page 1: 2 panes (partial last page)

    # Inject a tall 18,000 RFU spike ONLY into the last sample (on Page 1, NOT visible on Page 0!)
    last_row = pw.rows[-1]
    cd_last = pw.cached_analysis(last_row)
    assert cd_last is not None
    (x0_cur, x1_cur), _ = pw.panes[0].plot.vb.viewRange()
    mid_bp = 0.5 * (x0_cur + x1_cur)
    vis_d0 = pw.visible_dyes()[0]
    m_idx = int(np.argmin(np.abs(cd_last.x_bp - mid_bp)))
    cd_last.y_bp[vis_d0][m_idx] = 18000.0
    pw._uniform_y_cache.clear()

    # Enable Uniform Y while still on Page 0 -> Page 0 MUST scale to the 18,000 RFU peak on Page 1!
    pw.uniform_y_chk.setChecked(True)
    qapp.processEvents()
    _, (y0_p0, y1_p0) = pw.panes[0].plot.vb.viewRange()
    assert y1_p0 > 18000.0
    for pn in pw.panes:
        _, (yy0, yy1) = pn.plot.vb.viewRange()
        assert yy0 == pytest.approx(y0_p0, rel=1e-4)
        assert yy1 == pytest.approx(y1_p0, rel=1e-4)

    # Flip to Page 1 (partial last page with 2 panes) -> MUST have the EXACT SAME Y range as Page 0!
    pw.show_page(1, preserve_x=True)
    qapp.processEvents()
    assert len(pw.panes) == len(pw.rows) - 4
    for pn in pw.panes:
        _, (yy0, yy1) = pn.plot.vb.viewRange()
        assert yy0 == pytest.approx(y0_p0, rel=1e-4)
        assert yy1 == pytest.approx(y1_p0, rel=1e-4)

    # Turn Uniform Y off on Page 0 -> Page 0 scales back down to local peaks (< 16,000 RFU)
    pw.show_page(0, preserve_x=True)
    pw.uniform_y_chk.setChecked(False)
    qapp.processEvents()
    _, (_, y1_local) = pw.panes[0].plot.vb.viewRange()
    assert y1_local < 16000.0

    win.close()




