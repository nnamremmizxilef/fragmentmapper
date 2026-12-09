"""Unified Export & Print Studio for FragmentMapper.

Provides three integrated workflows with live preview and direct OS printing:
  1. Export Plots: style electropherograms (panes/grid, channel colours, line width,
     typography, labels, bins, X/Y ranges) and export to PNG, TIFF, JPEG, SVG, PDF, or Printer.
  2. Samples, Files & Genotype Table: customize sample display names / exported .fsa filenames,
     and export Long or Wide (population-genetics matrix) genotype tables in TSV, CSV, TXT, or HTML.
  3. Full Analysis Report: compile a multi-page scientific PDF / HTML / Printed document
     combining project metadata, methods/panels/bins specifications, sample SQ summary,
     genotype table, audit trail, and styled electropherogram pages.
"""
from __future__ import annotations

import base64
import csv
import datetime as _dt
import html as _html
import json
import math
import os
import shutil
from typing import Dict, List, Optional, Tuple

import numpy as np
from PySide6.QtCore import QBuffer, QIODevice, QMarginsF, QPointF, QRectF, QSize, Qt
from PySide6.QtGui import (
    QColor,
    QFont,
    QFontMetricsF,
    QImage,
    QPageLayout,
    QPageSize,
    QPainter,
    QPainterPath,
    QPdfWriter,
    QPen,
    QPixmap,
    QTextDocument,
)
from PySide6.QtPrintSupport import QPrintDialog, QPrinter
from PySide6.QtSvg import QSvgGenerator
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QColorDialog,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
    QFileDialog,
    QFormLayout,
    QFrame,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPlainTextEdit,
    QPushButton,
    QScrollArea,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from .. import __version__
from ..core.abif import AbifFile
from ..core.analysis import MarkerCall
from ..core.archive import Archive
from ..core.panels import DYE_COLOURS, DYE_HEX
from ..core.project import ProjectAnalyser
from ..core.tables import _call_flags, _panel_marker_bins, _sample_sizing_valid
from .common import app_icon
from .theme import active_theme_tokens, current_preferences, is_dark_theme, save_preferences, ui_font_family

COLOUR_PRESETS: Dict[str, Dict[str, str]] = {
    "Standard Capillary": {**DYE_HEX, "yellow": "#D99B00"},
    "Okabe-Ito (Colorblind-Safe)": {
        "blue": "#0072B2",
        "green": "#009E73",
        "yellow": "#C89D00",
        "red": "#D55E00",
        "orange": "#E69F00",
        "purple": "#CC79A7",
    },
    "Monochrome / Greyscale": {
        "blue": "#1D1D1F",
        "green": "#48484A",
        "yellow": "#636366",
        "red": "#2C2C2E",
        "orange": "#8E8E93",
        "purple": "#3A3A3C",
    },
}

LAYOUT_PRESETS: Dict[str, dict] = {
    "Lab Review Sheet (A4 Portrait, 4 stacked, 300 DPI)": {
        "page_size": "A4 Portrait (210 × 297 mm)",
        "panes": 4,
        "cols": 1,
        "split_dyes": False,
        "fmt": "PNG (Raster)",
        "dpi": 300,
    },
    "Publication Figure (Journal Double-Col, 2 stacked, 600 DPI, PDF)": {
        "page_size": "Journal Double-Column (175 × 130 mm)",
        "panes": 2,
        "cols": 1,
        "split_dyes": False,
        "fmt": "PDF (Multi-Page Vector)",
        "dpi": 600,
    },
    "Presentation Slide (16:9 Landscape, 2×2 grid, 300 DPI)": {
        "page_size": "Presentation 16:9 (280 × 158 mm)",
        "panes": 4,
        "cols": 2,
        "split_dyes": False,
        "fmt": "PNG (Raster)",
        "dpi": 300,
    },
    "Split-Dye Diagnostics (A4 Portrait, Split Dyes, 4 panes/page)": {
        "page_size": "A4 Portrait (210 × 297 mm)",
        "panes": 4,
        "cols": 1,
        "split_dyes": True,
        "fmt": "PDF (Multi-Page Vector)",
        "dpi": 300,
    },
}

PAGE_PRESETS: Dict[str, Tuple[float, float]] = {
    # (width_mm, height_mm)
    "A4 Portrait (210 × 297 mm)": (210.0, 297.0),
    "A4 Landscape (297 × 210 mm)": (297.0, 210.0),
    "Presentation 16:9 (280 × 158 mm)": (280.0, 158.0),
    "Journal Double-Column (175 × 130 mm)": (175.0, 130.0),
    "Journal Single-Column (88 × 110 mm)": (88.0, 110.0),
}


class ExportStudioDialog(QDialog):
    def __init__(
        self,
        archive: Archive,
        analyser: ProjectAnalyser,
        pid: int,
        sample_rows: Optional[List[dict]] = None,
        initial_tab: int = 0,
        initial_marker: str = "",
        initial_x_range: Optional[Tuple[float, float]] = None,
        initial_dyes: Optional[List[int]] = None,
        initial_panes: int = 4,
        parent=None,
    ):
        super().__init__(parent)
        self.ar = archive
        self.an = analyser
        self.pid = pid
        self.an.reload_library()

        all_proj_rows = [dict(r) for r in self.ar.project_samples(pid)]
        all_valid = {int(r["sample_id"]) for r in all_proj_rows}
        req_sids = {int(r["sample_id"]) for r in sample_rows if int(r["sample_id"]) in all_valid} if sample_rows else set()
        self.all_rows = all_proj_rows
        self._sidebar_sids: set[int] = req_sids if (0 < len(req_sids) < len(all_valid)) else set()
        self.initial_sids = set(self._sidebar_sids) if self._sidebar_sids else set(all_valid)
        self._syncing_scope: bool = False
        self._ana_cache = {}
        self.colours: Dict[str, str] = dict(COLOUR_PRESETS["Standard Capillary"])
        self.preview_page = 0
        self._preview_zoom = 1.0
        self._preview_page_count = 1

        proj_row = self.ar.con.execute("SELECT name FROM projects WHERE id=?", (pid,)).fetchone()
        self.proj_name = proj_row[0] if proj_row else "Project"

        self.setWindowTitle(f"Export & Print Studio — {self.proj_name}")
        self.setWindowIcon(app_icon())
        self.resize(1380, 820)

        self._build_ui(initial_tab, initial_marker, initial_x_range, initial_dyes, initial_panes)
        self.refresh_preview()

    # ------------------------------------------------------------------ UI
    def _build_ui(self, initial_tab, initial_marker, initial_x_range, initial_dyes, initial_panes):
        root = QVBoxLayout(self)
        root.setContentsMargins(10, 10, 10, 10)
        split = QSplitter(Qt.Horizontal)
        split.setChildrenCollapsible(False)
        split.setHandleWidth(6)

        # Left pane: unified Sample Scope bar + configuration tabs
        left_wrap = QWidget()
        left_wrap.setMinimumWidth(340)
        left_wrap.setMaximumWidth(620)
        ll = QVBoxLayout(left_wrap)
        ll.setContentsMargins(0, 0, 0, 0)
        ll.setSpacing(6)

        scope_card = QFrame()
        scope_card.setObjectName("SurfaceCard")
        sc_lay = QHBoxLayout(scope_card)
        sc_lay.setContentsMargins(10, 6, 10, 6)
        sc_lay.setSpacing(8)
        lbl_sc = QLabel("<b>Samples:</b>")
        sc_lay.addWidget(lbl_sc)
        self.scope_cb = QComboBox()
        self.scope_cb.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.scope_cb.setMinimumContentsLength(10)
        self.scope_cb.setToolTip(
            "Choose which samples are included across Plots, Genotype Tables, and Analysis Reports.\n"
            "Selecting samples in the Projects sidebar updates 'Selected' automatically."
        )
        self.scope_cb.currentIndexChanged.connect(self._on_scope_combo_changed)
        sc_lay.addWidget(self.scope_cb, 1)
        self.lbl_scope_count = QLabel()
        self.lbl_scope_count.setObjectName("MutedLabel")
        self.lbl_scope_count.setStyleSheet("font-size: 11px; font-weight: 600;")
        sc_lay.addWidget(self.lbl_scope_count)
        ll.addWidget(scope_card)

        self.tabs = QTabWidget()
        self._build_plots_tab(initial_marker, initial_x_range, initial_dyes, initial_panes)
        self._build_table_files_tab()
        self._build_report_tab()
        self.tabs.setCurrentIndex(initial_tab)
        self.tabs.currentChanged.connect(lambda _: self.refresh_preview())
        ll.addWidget(self.tabs, 1)
        split.addWidget(left_wrap)
        self._refresh_scope_combo(default_mode="selected" if self._sidebar_sids else "all")

        # Right all-pages live print preview pane
        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(8, 0, 0, 0)
        rl.setSpacing(6)

        pbar = QHBoxLayout()
        pbar.addWidget(QLabel("<b>Live Print Preview</b>"))
        tok = active_theme_tokens()
        self.lbl_page = QLabel("1 page")
        self.lbl_page.setStyleSheet(f"color: {tok['text_muted']}; padding: 0 8px;")
        pbar.addWidget(self.lbl_page)
        pbar.addStretch()

        self.btn_zoom_out = QToolButton()
        self.btn_zoom_out.setText("−")
        self.btn_zoom_out.setFixedSize(28, 26)
        self.btn_zoom_out.setToolTip("Zoom preview pages out")
        self.btn_zoom_out.clicked.connect(lambda: self._set_preview_zoom(self._preview_zoom - 0.15))
        self.lbl_zoom = QLabel("100%")
        self.lbl_zoom.setStyleSheet(f"color: {tok['text_muted']}; min-width: 40px;")
        self.lbl_zoom.setAlignment(Qt.AlignCenter)
        self.btn_zoom_in = QToolButton()
        self.btn_zoom_in.setText("+")
        self.btn_zoom_in.setFixedSize(28, 26)
        self.btn_zoom_in.setToolTip("Zoom preview pages in")
        self.btn_zoom_in.clicked.connect(lambda: self._set_preview_zoom(self._preview_zoom + 0.15))
        self.btn_zoom_fit = QPushButton("Reset Zoom")
        self.btn_zoom_fit.setToolTip("Reset page preview zoom to 100%")
        self.btn_zoom_fit.clicked.connect(lambda: self._set_preview_zoom(1.0))
        pbar.addWidget(self.btn_zoom_out)
        pbar.addWidget(self.lbl_zoom)
        pbar.addWidget(self.btn_zoom_in)
        pbar.addWidget(self.btn_zoom_fit)
        rl.addLayout(pbar)

        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        bg_canvas = "#1E2028" if is_dark_theme() else "#DCDCE2"
        bdr_canvas = "#353846" if is_dark_theme() else "#C7C7CC"
        self.scroll.setStyleSheet(
            f"QScrollArea {{ background-color: {bg_canvas}; border: 1px solid {bdr_canvas}; border-radius: 6px; }}"
        )
        self.preview_container = QWidget()
        self.preview_container.setStyleSheet(f"background-color: {bg_canvas};")
        self.preview_layout = QVBoxLayout(self.preview_container)
        self.preview_layout.setContentsMargins(18, 16, 18, 22)
        self.preview_layout.setSpacing(16)
        self.preview_layout.setAlignment(Qt.AlignHCenter | Qt.AlignTop)
        self.scroll.setWidget(self.preview_container)
        rl.addWidget(self.scroll, 1)

        # Universal bottom bar
        bot = QHBoxLayout()
        b_print = QPushButton("Print...")
        b_print.setToolTip("Send all previewed pages directly to a system printer or macOS/Windows PDF printer")
        b_print.clicked.connect(self.print_direct)
        self.btn_close = QPushButton("Close")
        self.btn_close.clicked.connect(self.accept)
        bot.addWidget(b_print)
        bot.addStretch()
        bot.addWidget(self.btn_close)
        rl.addLayout(bot)

        split.addWidget(right)
        split.setStretchFactor(0, 0)
        split.setStretchFactor(1, 1)
        split.setSizes([520, 760])
        root.addWidget(split)

    def set_embedded(self, embedded: bool):
        if hasattr(self, "btn_close"):
            self.btn_close.setVisible(not bool(embedded))

    def set_workspace_mode(self, embedded_in_tab: bool, show_inner_sidebar: bool = True):
        self.set_embedded(bool(embedded_in_tab))

    def apply_appearance(self, _prefs=None):
        """Live-refresh preview surround, muted labels, and dye swatches when theme or accent changes."""
        tok = active_theme_tokens()
        dark = is_dark_theme()
        bg_canvas = "#1E2028" if dark else "#DCDCE2"
        bdr_canvas = "#353846" if dark else "#C7C7CC"
        if hasattr(self, "scroll"):
            self.scroll.setStyleSheet(
                f"QScrollArea {{ background-color: {bg_canvas}; border: 1px solid {bdr_canvas}; border-radius: 6px; }}"
            )
        if hasattr(self, "preview_container"):
            self.preview_container.setStyleSheet(f"background-color: {bg_canvas};")
        if hasattr(self, "lbl_page"):
            self.lbl_page.setStyleSheet(f"color: {tok['text_muted']}; padding: 0 8px;")
        if hasattr(self, "lbl_zoom"):
            self.lbl_zoom.setStyleSheet(f"color: {tok['text_muted']}; min-width: 40px;")
        if hasattr(self, "lbl_export_readiness"):
            self.lbl_export_readiness.setStyleSheet(f"font-size: 11px; color: {tok['text_muted']};")
        if hasattr(self, "dye_col_btns"):
            self._refresh_swatch_buttons()
        self.refresh_preview()

    def refresh_samples(self):
        """Reload project samples and reviewed flags when the project changes while Export Studio is open."""
        prev_checked = self._checked_sids_in_table()
        prev_labels = {}
        if hasattr(self, "samp_table"):
            for i in range(self.samp_table.rowCount()):
                it0 = self.samp_table.item(i, 0)
                it2 = self.samp_table.item(i, 2)
                if it0 is not None and it2 is not None:
                    prev_labels[int(it0.data(Qt.UserRole))] = it2.text()
        self.all_rows = [dict(r) for r in self.ar.project_samples(self.pid)]
        valid = {int(r["sample_id"]) for r in self.all_rows}
        self._sidebar_sids = {s for s in self._sidebar_sids if s in valid}
        keep_checked = {s for s in prev_checked if s in valid} or set(valid)
        self._ana_cache.clear()
        if hasattr(self, "samp_table"):
            self.samp_table.blockSignals(True)
            try:
                self.samp_table.setRowCount(len(self.all_rows))
                for i, r in enumerate(self.all_rows):
                    sid = int(r["sample_id"])
                    it0 = QTableWidgetItem(r["file_name"])
                    it0.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled | Qt.ItemIsSelectable)
                    it0.setCheckState(Qt.Checked if sid in keep_checked else Qt.Unchecked)
                    it0.setData(Qt.UserRole, sid)
                    self.samp_table.setItem(i, 0, it0)
                    it1 = QTableWidgetItem(r.get("sample_name") or "")
                    it1.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)
                    self.samp_table.setItem(i, 1, it1)
                    stem = os.path.splitext(r["file_name"])[0]
                    it2 = QTableWidgetItem(prev_labels.get(sid, r.get("sample_name") or stem))
                    self.samp_table.setItem(i, 2, it2)
            finally:
                self.samp_table.blockSignals(False)
        self._sync_scope_combo_from_table()
        self._update_export_readiness_label()
        self.refresh_preview()

    def _reviewed_sids(self) -> set:
        return {int(r["sample_id"]) for r in self.all_rows if bool(int(r.get("reviewed") or 0))}

    def _checked_sids_in_table(self) -> set:
        out = set()
        if not hasattr(self, "samp_table"):
            return set(self.initial_sids)
        for i in range(self.samp_table.rowCount()):
            it0 = self.samp_table.item(i, 0)
            if it0 is not None and it0.checkState() == Qt.Checked:
                out.add(int(it0.data(Qt.UserRole)))
        return out

    def _refresh_scope_combo(self, default_mode: Optional[str] = None):
        if not hasattr(self, "scope_cb"):
            return
        cur_mode = default_mode or str(self.scope_cb.currentData() or "all")
        n_all = len(self.all_rows)
        n_sel = len(self._sidebar_sids)
        n_rev = len(self._reviewed_sids())
        n_chk = len(self._checked_sids_in_table())
        self._syncing_scope = True
        try:
            self.scope_cb.blockSignals(True)
            self.scope_cb.clear()
            self.scope_cb.addItem(f"All project samples ({n_all})", "all")
            if 0 < n_sel < n_all:
                self.scope_cb.addItem(f"Selected in sidebar ({n_sel})", "selected")
            self.scope_cb.addItem(f"Reviewed only ({n_rev})", "reviewed")
            if cur_mode == "custom":
                self.scope_cb.addItem(f"Custom selection ({n_chk})", "custom")
            idx = self.scope_cb.findData(cur_mode)
            if idx < 0:
                idx = 0
            self.scope_cb.setCurrentIndex(idx)
            self.scope_cb.blockSignals(False)
        finally:
            self._syncing_scope = False
        if hasattr(self, "lbl_scope_count"):
            self.lbl_scope_count.setText(f"{n_chk}/{n_all} included")

    def _on_scope_combo_changed(self, _idx: int = 0):
        if self._syncing_scope or not hasattr(self, "samp_table"):
            return
        mode = str(self.scope_cb.currentData() or "all")
        if mode == "custom":
            return
        all_valid = {int(r["sample_id"]) for r in self.all_rows}
        if mode == "selected" and self._sidebar_sids:
            target = set(self._sidebar_sids)
        elif mode == "reviewed":
            target = self._reviewed_sids()
        else:
            target = all_valid
        self.samp_table.blockSignals(True)
        try:
            for i in range(self.samp_table.rowCount()):
                it0 = self.samp_table.item(i, 0)
                if it0 is not None:
                    sid = int(it0.data(Qt.UserRole))
                    it0.setCheckState(Qt.Checked if sid in target else Qt.Unchecked)
        finally:
            self.samp_table.blockSignals(False)
        if hasattr(self, "chk_reviewed_only"):
            self.chk_reviewed_only.blockSignals(True)
            self.chk_reviewed_only.setChecked(mode == "reviewed")
            self.chk_reviewed_only.blockSignals(False)
        self._refresh_scope_combo(default_mode=mode)
        self._update_export_readiness_label()
        self._reset_and_preview()

    def _sync_scope_combo_from_table(self):
        chk = self._checked_sids_in_table()
        all_valid = {int(r["sample_id"]) for r in self.all_rows}
        rev = self._reviewed_sids()
        if chk == all_valid:
            mode = "all"
        elif self._sidebar_sids and chk == self._sidebar_sids:
            mode = "selected"
        elif chk == rev and len(rev) > 0:
            mode = "reviewed"
        else:
            mode = "custom"
        self._refresh_scope_combo(default_mode=mode)
        self._update_export_readiness_label()

    def set_external_selection(self, selected_sids: Optional[List[int]] = None):
        """Sync Export Studio sample scope live when the user selects samples in the Projects sidebar."""
        all_valid = {int(r["sample_id"]) for r in self.all_rows}
        if not all_valid:
            return
        clean = {int(s) for s in (selected_sids or []) if int(s) in all_valid}
        if 0 < len(clean) < len(all_valid):
            self._sidebar_sids = clean
            mode = "selected"
            target = clean
        else:
            self._sidebar_sids = set()
            mode = "all"
            target = all_valid
        if hasattr(self, "samp_table"):
            self.samp_table.blockSignals(True)
            try:
                for i in range(self.samp_table.rowCount()):
                    it0 = self.samp_table.item(i, 0)
                    if it0 is not None:
                        sid = int(it0.data(Qt.UserRole))
                        it0.setCheckState(Qt.Checked if sid in target else Qt.Unchecked)
            finally:
                self.samp_table.blockSignals(False)
        if hasattr(self, "chk_reviewed_only"):
            self.chk_reviewed_only.blockSignals(True)
            self.chk_reviewed_only.setChecked(False)
            self.chk_reviewed_only.blockSignals(False)
        self._refresh_scope_combo(default_mode=mode)
        self._update_export_readiness_label()
        self._reset_and_preview()

    def _wrap_tab_scroll(self, content: QWidget) -> QScrollArea:
        sa = QScrollArea()
        sa.setWidgetResizable(True)
        sa.setFrameShape(QFrame.NoFrame)
        sa.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        sa.setVerticalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        sa.setWidget(content)
        return sa

    def _build_plots_tab(self, initial_marker, initial_x_range, initial_dyes, initial_panes):
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(10)

        g_lay = QGroupBox("Page Layout && Region")
        fl = QFormLayout(g_lay)
        fl.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        fl.setSpacing(7)

        self.layout_preset_cb = QComboBox()
        self.layout_preset_cb.addItem("Custom")
        self.layout_preset_cb.addItems(list(LAYOUT_PRESETS.keys()))
        self.layout_preset_cb.setToolTip(
            "One-click export presets configuring page dimensions, pane grid, Split Dyes, file format, and DPI"
        )
        self.layout_preset_cb.currentTextChanged.connect(self._apply_layout_preset)
        fl.addRow("Layout Preset:", self.layout_preset_cb)

        self.page_size_cb = QComboBox()
        self.page_size_cb.addItems(list(PAGE_PRESETS.keys()))
        self.page_size_cb.currentIndexChanged.connect(self.refresh_preview)
        fl.addRow("Page Size:", self.page_size_cb)

        grid_row = QHBoxLayout()
        self.panes_cb = QComboBox()
        for v in ("1", "2", "4", "6", "8", "12"):
            self.panes_cb.addItem(f"{v} panes / page", int(v))
        idx_p = self.panes_cb.findData(initial_panes)
        self.panes_cb.setCurrentIndex(max(0, idx_p if idx_p >= 0 else 2))
        self.panes_cb.currentIndexChanged.connect(self._reset_and_preview)
        self.cols_cb = QComboBox()
        self.cols_cb.addItem("1 column (stacked)", 1)
        self.cols_cb.addItem("2 columns (grid)", 2)
        self.cols_cb.currentIndexChanged.connect(self.refresh_preview)
        grid_row.addWidget(self.panes_cb)
        grid_row.addWidget(self.cols_cb)
        fl.addRow("Arrangement:", grid_row)

        self.region_cb = QComboBox()
        self.region_cb.addItem("Genotyping Region (Auto)", "__geno__")
        self.region_cb.addItem("Full Trace Range", "__full__")
        self.region_cb.addItem("Custom bp Range", "__custom__")
        markers = []
        for r in self.all_rows:
            p = self.an._panels.get(r.get("panel") or "")
            if p:
                markers += [m.name for m in p.markers if m.name not in markers]
        for m in markers:
            self.region_cb.addItem(f"Marker: {m}", m)
        if initial_marker and initial_marker in markers:
            self.region_cb.setCurrentIndex(self.region_cb.findData(initial_marker))
        elif initial_x_range is not None:
            self.region_cb.setCurrentIndex(2)
        self.region_cb.currentIndexChanged.connect(self._on_region_changed)
        fl.addRow("X-Axis Region:", self.region_cb)

        xr_row = QHBoxLayout()
        self.xmin_sb = QDoubleSpinBox()
        self.xmin_sb.setRange(0.0, 2000.0)
        self.xmin_sb.setDecimals(1)
        self.xmin_sb.setValue(initial_x_range[0] if initial_x_range else 85.0)
        self.xmax_sb = QDoubleSpinBox()
        self.xmax_sb.setRange(10.0, 2000.0)
        self.xmax_sb.setDecimals(1)
        self.xmax_sb.setValue(initial_x_range[1] if initial_x_range else 295.0)
        self.xmin_sb.valueChanged.connect(self.refresh_preview)
        self.xmax_sb.valueChanged.connect(self.refresh_preview)
        xr_row.addWidget(self.xmin_sb)
        xr_row.addWidget(QLabel("to"))
        xr_row.addWidget(self.xmax_sb)
        xr_row.addWidget(QLabel("bp"))
        fl.addRow("Custom Range:", xr_row)
        self._toggle_custom_x_widgets()

        self.yscale_cb = QComboBox()
        self.yscale_cb.addItems(["Auto-scale per sample pane", "Uniform RFU scale across page"])
        self.yscale_cb.currentIndexChanged.connect(self.refresh_preview)
        fl.addRow("Y-Axis Scale:", self.yscale_cb)
        lay.addWidget(g_lay)

        # Colours & visual style
        g_style = QGroupBox("Channels, Colours && Styling")
        sf = QFormLayout(g_style)
        sf.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        sf.setSpacing(7)

        self.preset_cb = QComboBox()
        self.preset_cb.addItems(list(COLOUR_PRESETS.keys()))
        self.preset_cb.currentTextChanged.connect(self._apply_colour_preset)
        sf.addRow("Colour Palette:", self.preset_cb)

        dye_row = QHBoxLayout()
        dye_row.setSpacing(3)
        self.dye_chks: List[QCheckBox] = []
        self.dye_col_btns: Dict[str, QPushButton] = {}
        default_vis = initial_dyes if initial_dyes is not None else [0, 1, 2, 3]
        for i, dname in enumerate(DYE_COLOURS[:5]):
            chk = QCheckBox(dname[0].upper())
            chk.setChecked(i in default_vis)
            chk.toggled.connect(self.refresh_preview)
            self.dye_chks.append(chk)
            dye_row.addWidget(chk)

            cb_btn = QPushButton()
            cb_btn.setFixedSize(16, 16)
            if dname == "yellow":
                cb_btn.setToolTip(
                    "Choose colour for yellow channel (defaults to high-contrast amber-gold #D99B00 "
                    "for clear visibility on both white print pages and dark screens)"
                )
            else:
                cb_btn.setToolTip(f"Choose colour for {dname} channel")
            cb_btn.clicked.connect(lambda _=False, dn=dname: self._pick_dye_colour(dn))
            self.dye_col_btns[dname] = cb_btn
            dye_row.addWidget(cb_btn)
        dye_row.addStretch()
        self._refresh_swatch_buttons()
        sf.addRow("Channels:", dye_row)

        num_row = QHBoxLayout()
        self.lw_sb = QDoubleSpinBox()
        self.lw_sb.setRange(0.5, 3.5)
        self.lw_sb.setSingleStep(0.2)
        self.lw_sb.setValue(1.2)
        self.lw_sb.valueChanged.connect(self.refresh_preview)
        self.fs_sb = QDoubleSpinBox()
        self.fs_sb.setRange(6.0, 14.0)
        self.fs_sb.setSingleStep(0.5)
        self.fs_sb.setValue(8.5)
        self.fs_sb.valueChanged.connect(self.refresh_preview)
        num_row.addWidget(QLabel("Line (pt):"))
        num_row.addWidget(self.lw_sb)
        num_row.addSpacing(8)
        num_row.addWidget(QLabel("Font (pt):"))
        num_row.addWidget(self.fs_sb)
        sf.addRow("Stroke & Text:", num_row)

        ov_col = QVBoxLayout()
        ov_col.setSpacing(4)
        ov_r1 = QHBoxLayout()
        ov_r2 = QHBoxLayout()
        self.exp_bins_chk = QCheckBox("Bins")
        self.exp_bins_chk.setChecked(True)
        self.exp_bins_chk.toggled.connect(self.refresh_preview)
        self.exp_markers_chk = QCheckBox("Marker Bars")
        self.exp_markers_chk.setChecked(True)
        self.exp_markers_chk.toggled.connect(self.refresh_preview)
        self.exp_marker_bp_chk = QCheckBox("Marker bp")
        self.exp_marker_bp_chk.setToolTip("Show min–max bp range inside marker bars")
        self.exp_marker_bp_chk.toggled.connect(self.refresh_preview)
        self.exp_split_dyes_chk = QCheckBox("Split Dyes")
        self.exp_split_dyes_chk.setToolTip("Render each checked colour channel in its own separate pane")
        self.exp_split_dyes_chk.toggled.connect(self._reset_and_preview)
        self.exp_grid_chk = QCheckBox("Grid")
        self.exp_grid_chk.setChecked(False)
        self.exp_grid_chk.toggled.connect(self.refresh_preview)
        ov_r1.addWidget(self.exp_bins_chk)
        ov_r1.addWidget(self.exp_markers_chk)
        ov_r1.addWidget(self.exp_marker_bp_chk)
        ov_r1.addStretch()
        ov_r2.addWidget(self.exp_split_dyes_chk)
        ov_r2.addWidget(self.exp_grid_chk)
        ov_r2.addStretch()
        ov_col.addLayout(ov_r1)
        ov_col.addLayout(ov_r2)
        sf.addRow("Overlays:", ov_col)

        self.exp_lbl_cb = QComboBox()
        self.exp_lbl_cb.addItems(["Allele", "Allele + Size (bp)", "Allele + Size + RFU", "None"])
        self.exp_lbl_cb.setCurrentIndex(1)
        self.exp_lbl_cb.currentIndexChanged.connect(self.refresh_preview)
        sf.addRow("Peak Labels:", self.exp_lbl_cb)
        lay.addWidget(g_style)

        # Output format & resolution
        g_out = QGroupBox("Export Format && Resolution")
        of = QFormLayout(g_out)
        of.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        fmt_row = QHBoxLayout()
        self.plot_fmt_cb = QComboBox()
        self.plot_fmt_cb.addItems(["PNG (Raster)", "PDF (Multi-Page Vector)", "SVG (Editable Vector)", "TIFF (Publication)", "JPEG"])
        self.dpi_cb = QComboBox()
        for dpi in (150, 300, 600, 1200):
            self.dpi_cb.addItem(f"{dpi} DPI", dpi)
        self.dpi_cb.setCurrentIndex(1)  # 300 DPI default
        fmt_row.addWidget(self.plot_fmt_cb, 2)
        fmt_row.addWidget(self.dpi_cb, 1)
        of.addRow("Format / DPI:", fmt_row)

        b_exp_plots = QPushButton("Export Styled Plots...")
        b_exp_plots.setObjectName("PrimaryButton")
        b_exp_plots.clicked.connect(self.export_plots_file)
        of.addRow("", b_exp_plots)
        lay.addWidget(g_out)
        lay.addStretch()
        self.tabs.addTab(self._wrap_tab_scroll(w), "Plots")
        for cb in (self.layout_preset_cb, self.page_size_cb, self.panes_cb, self.cols_cb, self.region_cb, self.yscale_cb, self.preset_cb, self.exp_lbl_cb, self.plot_fmt_cb, self.dpi_cb):
            cb.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
            cb.setMinimumContentsLength(4)
            cb.setMinimumWidth(0)
        for sb in (self.xmin_sb, self.xmax_sb, self.lw_sb, self.fs_sb):
            sb.setMinimumWidth(56)

    def _build_table_files_tab(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(10)

        g_ren = QGroupBox("Included Samples && Custom Display / Export Names")
        rl = QVBoxLayout(g_ren)
        btn_row = QHBoxLayout()
        btn_row.setSpacing(4)
        for txt, tip, fn in (
            ("All", "Check all project samples", lambda: self._check_sample_rows(True)),
            ("None", "Uncheck all samples", lambda: self._check_sample_rows(False)),
            ("Use Names", "Reset export labels to Sample Names", self._names_from_sample),
            ("Prefix...", "Prepend a prefix to all export labels", self._names_add_prefix),
            ("Replace...", "Find and replace text in export labels", self._names_find_replace),
        ):
            b = QPushButton(txt)
            b.setToolTip(tip)
            b.setStyleSheet("padding: 3px 6px; font-size: 11px;")
            b.clicked.connect(fn)
            btn_row.addWidget(b)
        btn_row.addStretch()
        rl.addLayout(btn_row)

        self.samp_table = QTableWidget(len(self.all_rows), 3)
        self.samp_table.setMinimumWidth(0)
        self.samp_table.setAlternatingRowColors(True)
        self.samp_table.verticalHeader().setVisible(False)
        self.samp_table.verticalHeader().setDefaultSectionSize(24)
        self.samp_table.setHorizontalHeaderLabels(["File", "Sample", "Export Label"])
        self.samp_table.horizontalHeader().setMinimumSectionSize(48)
        self.samp_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        for i, r in enumerate(self.all_rows):
            sid = r["sample_id"]
            it0 = QTableWidgetItem(r["file_name"])
            it0.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled | Qt.ItemIsSelectable)
            it0.setCheckState(Qt.Checked if sid in self.initial_sids else Qt.Unchecked)
            it0.setData(Qt.UserRole, sid)
            self.samp_table.setItem(i, 0, it0)

            it1 = QTableWidgetItem(r.get("sample_name") or "")
            it1.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)
            self.samp_table.setItem(i, 1, it1)

            stem = os.path.splitext(r["file_name"])[0]
            it2 = QTableWidgetItem(r.get("sample_name") or stem)
            self.samp_table.setItem(i, 2, it2)
        self.samp_table.itemChanged.connect(self._on_samp_table_item_changed)
        rl.addWidget(self.samp_table, 1)

        b_fsa = QPushButton("Export Renamed .fsa...")
        b_fsa.setToolTip("Write unmodified copies of the checked .fsa trace files using the custom Export Labels above")
        b_fsa.clicked.connect(self.export_renamed_fsa)
        rl.addWidget(b_fsa, alignment=Qt.AlignRight)
        lay.addWidget(g_ren, 2)

        # Genotype table configuration
        g_tbl = QGroupBox("Genotype Table Styling && Export")
        tf = QFormLayout(g_tbl)
        tf.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        tf.setSpacing(6)

        self.tbl_shape_cb = QComboBox()
        self.tbl_shape_cb.addItems([
            "Long Format (1 row per Sample × Marker)",
            "Wide Matrix (1 row per Sample × Marker Columns)",
            "Binary 0/1 Matrix (AFLP Presence–Absence)",
        ])
        self.tbl_shape_cb.setToolTip(
            "Long: 1 row per Sample × Marker with full peak metrics; Wide: 1 row per sample for pop-gen tools; "
            "Binary 0/1: Sample × Bin presence (1) / absence (0) matrix for AFLP/dominant markers"
        )
        self.tbl_shape_cb.currentIndexChanged.connect(self._on_table_shape_changed)
        tf.addRow("Table Layout:", self.tbl_shape_cb)

        p_row = QHBoxLayout()
        p_row.setSpacing(5)
        self.tbl_ploidy_sb = QSpinBox()
        self.tbl_ploidy_sb.setRange(1, 8)
        self.tbl_ploidy_sb.setValue(2)
        self.tbl_ploidy_sb.setMinimumWidth(52)
        self.tbl_ploidy_sb.setToolTip("Number of allele columns exported per marker (Long & Wide layouts)")
        self.tbl_ploidy_sb.valueChanged.connect(self.refresh_preview)
        self.tbl_missing_cb = QComboBox()
        self.tbl_missing_cb.addItems(["(blank)", "0", "-9", "NA"])
        self.tbl_missing_cb.setToolTip("Placeholder code written for missing / uncalled alleles or unanalysed AFLP entries")
        self.tbl_missing_cb.currentIndexChanged.connect(self.refresh_preview)
        self.tbl_delim_cb = QComboBox()
        self.tbl_delim_cb.addItems(["Tab-Delimited (.txt / .tsv)", "Comma-Separated (.csv)", "Styled HTML Table (.html)"])
        self.tbl_delim_cb.setToolTip("Output file format for the exported genotype table")
        p_row.addWidget(self.tbl_ploidy_sb)
        p_row.addWidget(QLabel("Miss:"))
        p_row.addWidget(self.tbl_missing_cb, 1)
        tf.addRow("Alleles / Missing:", p_row)
        tf.addRow("Output Format:", self.tbl_delim_cb)

        col_grid = QWidget()
        cg = QVBoxLayout(col_grid)
        cg.setContentsMargins(0, 0, 0, 0)
        cg.setSpacing(3)
        col_r1 = QHBoxLayout()
        col_r1.setSpacing(8)
        col_r2 = QHBoxLayout()
        col_r2.setSpacing(8)
        self.chk_sizes = QCheckBox("Sizes")
        self.chk_sizes.setChecked(True)
        self.chk_heights = QCheckBox("Heights")
        self.chk_heights.setChecked(True)
        self.chk_gq = QCheckBox("GQ & Flags")
        self.chk_gq.setChecked(True)
        self.chk_hist = QCheckBox("Historical")
        self.chk_hist.setChecked(False)
        self.chk_comm = QCheckBox("Comments")
        self.chk_comm.setChecked(True)
        for c in (self.chk_sizes, self.chk_heights, self.chk_gq):
            c.toggled.connect(self.refresh_preview)
            col_r1.addWidget(c)
        col_r1.addStretch(1)
        for c in (self.chk_hist, self.chk_comm):
            c.toggled.connect(self.refresh_preview)
            col_r2.addWidget(c)
        col_r2.addStretch(1)
        cg.addLayout(col_r1)
        cg.addLayout(col_r2)
        tf.addRow("Include Fields:", col_grid)

        qc_box = QWidget()
        qb = QVBoxLayout(qc_box)
        qb.setContentsMargins(0, 0, 0, 0)
        qb.setSpacing(3)
        self.chk_exclude_stale = QCheckBox("Exclude STALE manual calls")
        self.chk_exclude_stale.setChecked(True)
        self.chk_exclude_stale.setToolTip(
            "Exclude manually edited calls marked STALE after panel, standard, sizing, or method changes"
        )
        self.chk_exclude_stale.toggled.connect(self._on_export_readiness_changed)
        self.chk_reviewed_only = QCheckBox("Reviewed samples only")
        self.chk_reviewed_only.setChecked(False)
        self.chk_reviewed_only.setToolTip(
            "Export only samples marked Reviewed for final publication-ready tables (uncheck for draft exports)"
        )
        self.chk_reviewed_only.toggled.connect(self._on_export_readiness_changed)
        qb.addWidget(self.chk_exclude_stale)
        qb.addWidget(self.chk_reviewed_only)
        tf.addRow("Readiness:", qc_box)

        self.lbl_export_readiness = QLabel()
        self.lbl_export_readiness.setWordWrap(True)
        self.lbl_export_readiness.setStyleSheet("font-size: 11px; color: #6E6E73;")
        tf.addRow("", self.lbl_export_readiness)

        b_exp_tbl = QPushButton("Export Styled Genotype Table...")
        b_exp_tbl.setObjectName("PrimaryButton")
        b_exp_tbl.clicked.connect(self.export_styled_table)
        tf.addRow("", b_exp_tbl)
        lay.addWidget(g_tbl, 1)

        self.tabs.addTab(self._wrap_tab_scroll(w), "Table && Files")
        for cb in (self.tbl_shape_cb, self.tbl_missing_cb, self.tbl_delim_cb):
            cb.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
            cb.setMinimumContentsLength(4)
            cb.setMinimumWidth(0)
        self._update_export_readiness_label()

    def _build_report_tab(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(10)

        g_meta = QGroupBox("Analysis Report Metadata && Operator")
        mf = QFormLayout(g_meta)
        prefs = current_preferences()
        self.rep_title = QLineEdit(f"Fragment Analysis Report — {self.proj_name}")
        self.rep_title.setCursorPosition(0)
        self.rep_title.setToolTip("Main document title printed at the top of the PDF/HTML report")
        self.rep_title.textChanged.connect(self.refresh_preview)
        self.rep_author = QLineEdit(prefs.operator_name)
        self.rep_author.setPlaceholderText("Operator / Analyst name (remembered for future reports)")
        self.rep_author.setToolTip("User or operator who performed the scoring (saved automatically in preferences)")
        self.rep_author.editingFinished.connect(self._persist_operator_fields)
        self.rep_author.textChanged.connect(self.refresh_preview)
        self.rep_lab = QLineEdit(prefs.lab_name)
        self.rep_lab.setPlaceholderText("Laboratory / Institute / Facility")
        self.rep_lab.setToolTip("Laboratory or organization name included in the report header")
        self.rep_lab.editingFinished.connect(self._persist_operator_fields)
        self.rep_lab.textChanged.connect(self.refresh_preview)
        self.rep_notes = QPlainTextEdit()
        self.rep_notes.setPlaceholderText("Optional run notes, QC remarks, PCR/multiplex protocol notes, or experimental summary...")
        self.rep_notes.setToolTip("Free-text notes box rendered directly below the report header")
        self.rep_notes.setMaximumHeight(68)
        self.rep_notes.textChanged.connect(self.refresh_preview)
        mf.addRow("Document Title:", self.rep_title)
        mf.addRow("Operator / Analyst:", self.rep_author)
        mf.addRow("Laboratory / Unit:", self.rep_lab)
        mf.addRow("Run && QC Notes:", self.rep_notes)
        lay.addWidget(g_meta)

        g_sec = QGroupBox("Included Document Sections")
        sl = QVBoxLayout(g_sec)
        self.sec_summary = QCheckBox("Project Overview, Control QC && Quality Summary")
        self.sec_summary.setChecked(True)
        self.sec_instrument = QCheckBox("Instrument, Capillary Run && Electrophoresis Provenance")
        self.sec_instrument.setChecked(True)
        self.sec_instrument.setToolTip(
            "Automatically lists instruments, models, plates, run dates, dye sets, voltage, injection parameters, and oven temperature from the .fsa files"
        )
        self.sec_methods = QCheckBox("Analysis Methods, Marker Offsets, Size Standards && Panels")
        self.sec_methods.setChecked(True)
        self.sec_samples = QCheckBox("Sample Inventory && Sizing Quality (SQ) Table")
        self.sec_samples.setChecked(True)
        self.sec_genotypes = QCheckBox("Genotype Calls Table (styled per 'Table && Files' tab)")
        self.sec_genotypes.setChecked(True)
        self.sec_audit = QCheckBox("Audit Trail of Manual Scoring Edits")
        self.sec_audit.setChecked(True)
        self.sec_plots = QCheckBox("Appended Electropherogram Plot Pages (styled per 'Plots' tab)")
        self.sec_plots.setChecked(True)
        for chk in (
            self.sec_summary,
            self.sec_instrument,
            self.sec_methods,
            self.sec_samples,
            self.sec_genotypes,
            self.sec_audit,
            self.sec_plots,
        ):
            chk.toggled.connect(self.refresh_preview)
            sl.addWidget(chk)
        lay.addWidget(g_sec)

        g_act = QGroupBox("Export Full Analysis Document")
        al = QHBoxLayout(g_act)
        b_pdf = QPushButton("Export Analysis Report (PDF)...")
        b_pdf.setObjectName("PrimaryButton")
        b_pdf.clicked.connect(self.export_full_pdf_report)
        b_html = QPushButton("Export Report (HTML)...")
        b_html.clicked.connect(self.export_html_report)
        al.addWidget(b_pdf)
        al.addWidget(b_html)
        lay.addWidget(g_act)
        lay.addStretch()

        self.tabs.addTab(self._wrap_tab_scroll(w), "Analysis Report")

    # --------------------------------------------------------- Helpers
    def _on_region_changed(self):
        self._toggle_custom_x_widgets()
        self.refresh_preview()

    def _toggle_custom_x_widgets(self):
        custom = self.region_cb.currentData() == "__custom__"
        self.xmin_sb.setEnabled(custom)
        self.xmax_sb.setEnabled(custom)

    def _on_table_shape_changed(self):
        is_bin = self.tbl_shape_cb.currentIndex() == 2
        self.tbl_ploidy_sb.setEnabled(not is_bin)
        if is_bin and self.tbl_missing_cb.currentIndex() in (0, 1):
            self.tbl_missing_cb.blockSignals(True)
            self.tbl_missing_cb.setCurrentText("NA")
            self.tbl_missing_cb.blockSignals(False)
        for c in (self.chk_sizes, self.chk_heights, self.chk_gq, self.chk_hist, self.chk_comm):
            c.setEnabled(self.tbl_shape_cb.currentIndex() == 0)
        self.refresh_preview()

    def _apply_layout_preset(self, name: str):
        cfg = LAYOUT_PRESETS.get(name)
        if not cfg:
            return
        widgets = (self.page_size_cb, self.panes_cb, self.cols_cb, self.exp_split_dyes_chk, self.plot_fmt_cb, self.dpi_cb)
        for w in widgets:
            w.blockSignals(True)
        try:
            self.page_size_cb.setCurrentText(cfg["page_size"])
            ip = self.panes_cb.findData(cfg["panes"])
            if ip >= 0:
                self.panes_cb.setCurrentIndex(ip)
            ic = self.cols_cb.findData(cfg["cols"])
            if ic >= 0:
                self.cols_cb.setCurrentIndex(ic)
            self.exp_split_dyes_chk.setChecked(bool(cfg["split_dyes"]))
            self.plot_fmt_cb.setCurrentText(cfg["fmt"])
            idpi = self.dpi_cb.findData(cfg["dpi"])
            if idpi >= 0:
                self.dpi_cb.setCurrentIndex(idpi)
        finally:
            for w in widgets:
                w.blockSignals(False)
        self._reset_and_preview()

    def _set_preview_zoom(self, zoom: float):
        self._preview_zoom = max(0.5, min(1.8, round(float(zoom), 2)))
        self.lbl_zoom.setText(f"{int(round(self._preview_zoom * 100))}%")
        self.refresh_preview()

    def _reset_and_preview(self):
        self.preview_page = 0
        self.refresh_preview()

    def _apply_colour_preset(self, name: str):
        if name in COLOUR_PRESETS:
            self.colours = dict(COLOUR_PRESETS[name])
            self._refresh_swatch_buttons()
            self.refresh_preview()

    def _pick_dye_colour(self, dye_name: str):
        cur = QColor(self.colours.get(dye_name, "#1D1D1F"))
        chosen = QColorDialog.getColor(cur, self, f"Select {dye_name.capitalize()} Channel Colour")
        if chosen.isValid():
            self.colours[dye_name] = chosen.name()
            self._refresh_swatch_buttons()
            self.refresh_preview()

    def _refresh_swatch_buttons(self):
        border = "1.5px solid #CBD5E1" if is_dark_theme() else "1px solid #6E6E73"
        for dname, btn in self.dye_col_btns.items():
            c = self.colours.get(dname, "#333333")
            btn.setStyleSheet(f"background-color: {c}; border: {border}; border-radius: 3px;")

    def _on_samp_table_item_changed(self, _item=None):
        self._sync_scope_combo_from_table()
        self.refresh_preview()

    def _check_sample_rows(self, checked: bool):
        self.samp_table.blockSignals(True)
        for i in range(self.samp_table.rowCount()):
            self.samp_table.item(i, 0).setCheckState(Qt.Checked if checked else Qt.Unchecked)
        self.samp_table.blockSignals(False)
        self._sync_scope_combo_from_table()
        self.refresh_preview()

    def _names_from_sample(self):
        self.samp_table.blockSignals(True)
        for i, r in enumerate(self.all_rows):
            stem = os.path.splitext(r["file_name"])[0]
            self.samp_table.item(i, 2).setText(r.get("sample_name") or stem)
        self.samp_table.blockSignals(False)
        self.refresh_preview()

    def _names_add_prefix(self):
        pref, ok = QInputDialog.getText(self, "Add Prefix", "Prefix to prepend to export labels:")
        if not ok or not pref:
            return
        self.samp_table.blockSignals(True)
        for i in range(self.samp_table.rowCount()):
            it = self.samp_table.item(i, 2)
            it.setText(pref + it.text())
        self.samp_table.blockSignals(False)
        self.refresh_preview()

    def _names_find_replace(self):
        src, ok1 = QInputDialog.getText(self, "Find & Replace", "Find substring:")
        if not ok1 or not src:
            return
        dst, ok2 = QInputDialog.getText(self, "Find & Replace", f"Replace '{src}' with:")
        if not ok2:
            return
        self.samp_table.blockSignals(True)
        for i in range(self.samp_table.rowCount()):
            it = self.samp_table.item(i, 2)
            it.setText(it.text().replace(src, dst))
        self.samp_table.blockSignals(False)
        self.refresh_preview()

    def active_samples_and_labels(self) -> List[Tuple[dict, str]]:
        out = []
        row_by_sid = {r["sample_id"]: r for r in self.all_rows}
        for i in range(self.samp_table.rowCount()):
            it0 = self.samp_table.item(i, 0)
            if it0.checkState() == Qt.Checked:
                sid = it0.data(Qt.UserRole)
                lbl = self.samp_table.item(i, 2).text().strip() or row_by_sid[sid]["file_name"]
                out.append((row_by_sid[sid], lbl))
        return out

    def _sample_ana(self, row: dict):
        sid = row["sample_id"]
        if sid not in self._ana_cache:
            self._ana_cache[sid] = self.an.analyse(self.pid, row, reuse_sizing=True, persist=False)
        return self._ana_cache[sid]

    def _sample_calls(self, sid: int) -> Dict[str, MarkerCall]:
        out = {}
        for r in self.ar.con.execute(
            "SELECT marker, call_json FROM calls WHERE project_id=? AND sample_id=?",
            (self.pid, sid),
        ):
            out[r[0]] = MarkerCall.from_dict(json.loads(r[1]))
        return out

    def _resolve_x_range_and_dyes(self, items: List[Tuple[dict, str]]) -> Tuple[Tuple[float, float], List[int]]:
        reg = self.region_cb.currentData()
        vis_dyes = [i for i, c in enumerate(self.dye_chks) if c.isChecked()]
        if reg == "__custom__":
            return (min(self.xmin_sb.value(), self.xmax_sb.value() - 1.0), self.xmax_sb.value()), vis_dyes
        if reg not in ("__geno__", "__full__"):
            # Specific marker selected
            for r, _ in items:
                p = self.an._panels.get(r.get("panel") or "")
                m = p.marker(reg) if p else None
                if m:
                    return (m.min_bp - 2.5, m.max_bp + 2.5), [m.dye_index]
        if reg == "__geno__":
            lo, hi = np.inf, -np.inf
            for r, _ in items:
                p = self.an._panels.get(r.get("panel") or "")
                if p and p.markers:
                    for m in p.markers:
                        lo = min(lo, m.min_bp)
                        hi = max(hi, m.max_bp)
            if np.isfinite(lo) and np.isfinite(hi) and hi > lo:
                return (max(0.0, lo - 5.0), hi + 5.0), vis_dyes
        return (35.0, 500.0), vis_dyes

    # ------------------------------------------------ Vector Plot Page Renderer
    def _expanded_plot_panes(self, items: List[Tuple[dict, str]], vis_dyes: List[int]) -> List[Tuple[dict, str, List[int]]]:
        if self.exp_split_dyes_chk.isChecked() and vis_dyes:
            out: List[Tuple[dict, str, List[int]]] = []
            for row, lbl in items:
                for d in vis_dyes:
                    dname = DYE_COLOURS[d].capitalize() if d < len(DYE_COLOURS) else f"Ch {d + 1}"
                    out.append((row, f"{lbl}  [{dname}]", [d]))
            return out
        return [(row, lbl, list(vis_dyes)) for row, lbl in items]

    def plot_page_count(self) -> int:
        items = self.active_samples_and_labels()
        _, vis_dyes = self._resolve_x_range_and_dyes(items)
        panes = self._expanded_plot_panes(items, vis_dyes)
        per_page = int(self.panes_cb.currentData() or 4)
        return max(1, math.ceil(len(panes) / per_page))

    def render_plot_page(self, painter: QPainter, rect: QRectF, page_idx: int, dpi: float = 96.0):
        """Render one multi-pane electropherogram page using pure vector QPainter primitives."""
        painter.save()
        painter.setRenderHint(QPainter.Antialiasing, True)
        painter.setRenderHint(QPainter.TextAntialiasing, True)
        painter.fillRect(rect, QColor("#FFFFFF"))

        items = self.active_samples_and_labels()
        if not items:
            painter.setPen(QColor("#6E6E73"))
            painter.drawText(rect, Qt.AlignCenter, "No samples checked for export.")
            painter.restore()
            return

        (x0, x1), vis_dyes = self._resolve_x_range_and_dyes(items)
        all_panes = self._expanded_plot_panes(items, vis_dyes)
        per_page = int(self.panes_cb.currentData() or 4)
        n_cols = int(self.cols_cb.currentData() or 1)
        page_items = all_panes[page_idx * per_page : (page_idx + 1) * per_page]
        n_rows = max(1, math.ceil(len(page_items) / n_cols))

        pt_to_px = dpi / 72.0
        base_fs = self.fs_sb.value()
        lw_px = max(0.8, self.lw_sb.value() * pt_to_px)
        fam = ui_font_family()

        margin = 14.0 * pt_to_px
        inner = rect.adjusted(margin, margin, -margin, -margin)
        col_gap = 14.0 * pt_to_px
        row_gap = 10.0 * pt_to_px
        cell_w = (inner.width() - (n_cols - 1) * col_gap) / n_cols
        cell_h = (inner.height() - (n_rows - 1) * row_gap) / n_rows

        # Compute shared Y max if Uniform RFU scale is chosen
        shared_ymax = 200.0
        pane_ymax_list = []
        for row, _lbl, pane_dyes in page_items:
            ana = self._sample_ana(row)
            ym = 100.0
            if ana is not None and ana.sizing.ok:
                ok = np.isfinite(ana.sizes) & (ana.sizes >= x0) & (ana.sizes <= x1)
                if np.any(ok):
                    for d in pane_dyes:
                        if d < ana.signal.shape[0]:
                            ym = max(ym, float(np.max(ana.signal[d][ok])))
            pane_ymax_list.append(ym)
            shared_ymax = max(shared_ymax, ym)

        uniform_y = self.yscale_cb.currentIndex() == 1
        show_bins = self.exp_bins_chk.isChecked()
        show_mk = self.exp_markers_chk.isChecked()
        show_mk_bp = self.exp_marker_bp_chk.isChecked()
        show_grid = self.exp_grid_chk.isChecked()
        lbl_mode = self.exp_lbl_cb.currentIndex()

        f_title = QFont(fam)
        f_title.setPointSizeF(base_fs + 0.5)
        f_title.setBold(True)
        f_tick = QFont(fam)
        f_tick.setPointSizeF(max(6.0, base_fs - 0.8))
        f_call = QFont(fam)
        f_call.setPointSizeF(max(6.0, base_fs - 0.8))
        f_call.setBold(True)

        for k, ((row, disp_lbl, pane_dyes), ym_local) in enumerate(zip(page_items, pane_ymax_list)):
            r_i, c_i = divmod(k, n_cols)
            cx = inner.left() + c_i * (cell_w + col_gap)
            cy = inner.top() + r_i * (cell_h + row_gap)
            cell = QRectF(cx, cy, cell_w, cell_h)

            is_bottom_row = (r_i == n_rows - 1) or (k + n_cols >= len(page_items))
            left_pad = 42.0 * pt_to_px
            top_pad = 16.0 * pt_to_px
            bot_pad = (24.0 if is_bottom_row else 14.0) * pt_to_px
            right_pad = 6.0 * pt_to_px

            plot_r = QRectF(
                cell.left() + left_pad,
                cell.top() + top_pad,
                max(20.0, cell.width() - left_pad - right_pad),
                max(20.0, cell.height() - top_pad - bot_pad),
            )

            ana = self._sample_ana(row)
            sq_txt = f"  ·  SQ {ana.sizing.sq:.2f}" if (ana and ana.sizing.ok) else ""
            painter.setFont(f_title)
            painter.setPen(QColor("#1D1D1F"))
            painter.drawText(
                QRectF(plot_r.left(), cell.top(), plot_r.width(), top_pad),
                Qt.AlignLeft | Qt.AlignVCenter,
                f"{disp_lbl}{sq_txt}",
            )

            ymax = (shared_ymax if uniform_y else ym_local) * (1.38 if show_mk else 1.26)
            ymin = -0.03 * ymax

            def map_x(xv):
                return plot_r.left() + (xv - x0) / max(1e-6, x1 - x0) * plot_r.width()

            def map_y(yv):
                return plot_r.bottom() - (yv - ymin) / max(1e-6, ymax - ymin) * plot_r.height()

            painter.save()
            painter.setClipRect(plot_r)

            panel = self.an._panels.get(row.get("panel") or "")
            # Gridlines
            if show_grid:
                painter.setPen(QPen(QColor(225, 228, 234), max(0.5, 0.5 * pt_to_px)))
                step_x = self._nice_step(x1 - x0, 6)
                gx = math.ceil(x0 / step_x) * step_x
                while gx <= x1:
                    px = map_x(gx)
                    painter.drawLine(QPointF(px, plot_r.top()), QPointF(px, plot_r.bottom()))
                    gx += step_x

            # Bins & Marker Bars
            if panel:
                if show_bins and (len(pane_dyes) <= 1 or (x1 - x0) <= 150.0):
                    y_bin_top = plot_r.top() + (0.16 * plot_r.height() if show_mk else 0.0)
                    for m in panel.markers:
                        if m.dye_index not in pane_dyes:
                            continue
                        for b in m.bins:
                            if b.size + b.right < x0 or b.size - b.left > x1:
                                continue
                            bx0, bx1 = map_x(b.size - b.left), map_x(b.size + b.right)
                            painter.fillRect(
                                QRectF(bx0, y_bin_top, max(1.0, bx1 - bx0), plot_r.bottom() - y_bin_top),
                                QColor(224, 228, 235, 70 if b.virtual else 125),
                            )
                if show_mk:
                    mh = 0.055 * plot_r.height()
                    painter.setFont(f_tick)
                    for m in panel.markers:
                        if m.dye_index not in pane_dyes or m.max_bp < x0 or m.min_bp > x1:
                            continue
                        rank = pane_dyes.index(m.dye_index)
                        my = plot_r.top() + rank * mh * 1.15
                        mx0, mx1 = max(plot_r.left(), map_x(m.min_bp)), min(plot_r.right(), map_x(m.max_bp))
                        dcol = QColor(self.colours.get(m.dye, "#333333"))
                        fill = QColor(dcol)
                        fill.setAlpha(30)
                        painter.fillRect(QRectF(mx0, my, max(2.0, mx1 - mx0), mh), fill)
                        painter.setPen(QPen(dcol, max(0.8, 0.9 * pt_to_px)))
                        painter.drawLine(QPointF(mx0, my), QPointF(mx1, my))
                        avail_w = mx1 - mx0
                        if avail_w > 18.0 * pt_to_px:
                            fm_m = QFontMetricsF(painter.font())
                            cands_m = (
                                [f"{m.name} ({m.min_bp:g}–{m.max_bp:g} bp)", f"{m.name} ({m.min_bp:g}–{m.max_bp:g})", m.name]
                                if show_mk_bp
                                else [m.name]
                            )
                            m_label = next((c for c in cands_m if fm_m.horizontalAdvance(c) + 4.0 * pt_to_px <= avail_w), None)
                            if m_label:
                                painter.drawText(QRectF(mx0, my, avail_w, mh * 1.3), Qt.AlignCenter, m_label)

            # Curves
            if ana is not None and ana.sizing.ok:
                ok = np.isfinite(ana.sizes) & (ana.sizes >= x0 - 1.0) & (ana.sizes <= x1 + 1.0)
                xs = ana.sizes[ok]
                if len(xs) > 1:
                    # Downsample cleanly to <= 2200 vertices for crisp fast PDF/SVG paths
                    stride = max(1, len(xs) // 2200)
                    xs_d = xs[::stride]
                    pxs = plot_r.left() + (xs_d - x0) / max(1e-6, x1 - x0) * plot_r.width()
                    for d in pane_dyes:
                        if d >= ana.signal.shape[0]:
                            continue
                        ys_d = ana.signal[d][ok][::stride]
                        pys = plot_r.bottom() - (ys_d - ymin) / max(1e-6, ymax - ymin) * plot_r.height()
                        path = QPainterPath(QPointF(float(pxs[0]), float(pys[0])))
                        for px_v, py_v in zip(pxs[1:], pys[1:]):
                            path.lineTo(float(px_v), float(py_v))
                        dname = DYE_COLOURS[d]
                        pen = QPen(QColor(self.colours.get(dname, "#1D1D1F")), lw_px)
                        pen.setJoinStyle(Qt.RoundJoin)
                        painter.setPen(pen)
                        painter.drawPath(path)

                # Peak call labels
                if lbl_mode < 3:
                    calls = self._sample_calls(row["sample_id"])
                    painter.setFont(f_call)
                    for mname, mc in calls.items():
                        di = DYE_COLOURS.index(mc.dye) if mc.dye in DYE_COLOURS else 0
                        if di not in pane_dyes:
                            continue
                        dcol = QColor(self.colours.get(mc.dye, "#1D1D1F"))
                        for a in mc.alleles:
                            if not (x0 <= a.size <= x1):
                                continue
                            px, py = map_x(a.size), map_y(a.height)
                            parts = [a.allele]
                            if lbl_mode >= 1:
                                parts.append(f"{a.size:.1f}")
                            if lbl_mode >= 2:
                                parts.append(f"{a.height:.0f}")
                            txt = " · ".join(parts) if len(parts) <= 2 else f"{parts[0]} ({parts[1]} bp, {parts[2]})"
                            bw = (len(txt) * 4.6 + 6.0) * pt_to_px
                            bh = 11.0 * pt_to_px
                            lrect = QRectF(px - bw / 2, py - bh - 3 * pt_to_px, bw, bh)
                            painter.fillRect(lrect, QColor(255, 255, 255, 220))
                            painter.setPen(QPen(QColor("#D2D2D7"), max(0.5, 0.5 * pt_to_px)))
                            painter.drawRoundedRect(lrect, 2 * pt_to_px, 2 * pt_to_px)
                            painter.setPen(QColor("#C9342B") if a.allele == "?" else dcol)
                            painter.drawText(lrect, Qt.AlignCenter, txt)

            painter.restore()

            # L-shaped axes & ticks
            axis_pen = QPen(QColor("#2C2C2E"), max(0.8, 0.9 * pt_to_px))
            painter.setPen(axis_pen)
            painter.drawLine(plot_r.topLeft(), plot_r.bottomLeft())
            painter.drawLine(plot_r.bottomLeft(), plot_r.bottomRight())

            painter.setFont(f_tick)
            painter.setPen(QColor("#3A3A3C"))
            tlen = 3.2 * pt_to_px

            # X ticks
            step_x = self._nice_step(x1 - x0, 6)
            tx = math.ceil(x0 / step_x) * step_x
            while tx <= x1:
                px = map_x(tx)
                painter.drawLine(QPointF(px, plot_r.bottom()), QPointF(px, plot_r.bottom() + tlen))
                painter.drawText(
                    QRectF(px - 22 * pt_to_px, plot_r.bottom() + tlen, 44 * pt_to_px, 11 * pt_to_px),
                    Qt.AlignCenter,
                    f"{tx:g}",
                )
                tx += step_x

            if is_bottom_row:
                painter.drawText(
                    QRectF(plot_r.left(), plot_r.bottom() + 11 * pt_to_px, plot_r.width(), 12 * pt_to_px),
                    Qt.AlignCenter,
                    "Fragment Size (bp)",
                )

            # Y ticks
            step_y = self._nice_step(ymax, 3)
            ty = 0.0
            while ty <= ymax * 0.92:
                py = map_y(ty)
                painter.drawLine(QPointF(plot_r.left() - tlen, py), QPointF(plot_r.left(), py))
                painter.drawText(
                    QRectF(cell.left(), py - 6 * pt_to_px, left_pad - tlen - 3 * pt_to_px, 12 * pt_to_px),
                    Qt.AlignRight | Qt.AlignVCenter,
                    f"{ty:.0f}",
                )
                ty += step_y

        painter.restore()

    @staticmethod
    def _nice_step(span: float, target_ticks: int = 5) -> float:
        raw = max(1e-3, span / max(1, target_ticks))
        mag = 10.0 ** math.floor(math.log10(raw))
        norm = raw / mag
        for nice in (1.0, 2.0, 5.0, 10.0):
            if norm <= nice * 1.35:
                return nice * mag
        return 10.0 * mag

    # --------------------------------------------------------- All-Pages Live Print Preview
    def _clear_preview_sheets(self):
        while self.preview_layout.count():
            item = self.preview_layout.takeAt(0)
            w = item.widget()
            if w is not None:
                w.hide()
                w.setParent(None)
                w.deleteLater()

    def _add_preview_sheet(self, img: QImage, page_num: int, total_pages: int, dpr: float = 1.5):
        disp_w = max(120, int(round(img.width() / dpr)))
        disp_h = max(120, int(round(img.height() / dpr)))

        sheet = QFrame(self.preview_container)
        sheet.setFixedSize(disp_w + 2, disp_h + 2)
        sheet.setStyleSheet(
            "QFrame { background-color: #FFFFFF; border: 1px solid #AEAEB2; border-radius: 2px; }"
        )
        sl = QVBoxLayout(sheet)
        sl.setContentsMargins(1, 1, 1, 1)
        sl.setSpacing(0)

        lbl_img = QLabel(sheet)
        lbl_img.setFixedSize(disp_w, disp_h)
        lbl_img.setAlignment(Qt.AlignCenter)
        lbl_img.setStyleSheet("border: none; background: #FFFFFF;")
        pm = QPixmap.fromImage(img)
        pm.setDevicePixelRatio(dpr)
        lbl_img.setPixmap(pm)
        sl.addWidget(lbl_img)

        self.preview_layout.addWidget(sheet, 0, Qt.AlignHCenter)
        sheet.show()

        cap = QLabel(f"Page {page_num} of {total_pages}", self.preview_container)
        cap.setFixedHeight(16)
        cap.setAlignment(Qt.AlignCenter)
        cap.setStyleSheet(
            f"color: {'#9EA3B0' if is_dark_theme() else '#515154'}; font-size: 10.5px; background: transparent;"
        )
        self.preview_layout.addWidget(cap, 0, Qt.AlignHCenter)
        cap.show()

    def _render_html_pages_to_images(
        self, html_str: str, zoom: float = 1.0, dpr: float = 1.5, max_pages: int = 24
    ) -> Tuple[List[QImage], int]:
        # Fixed logical A4 content width so HTML tables wrap identically at every zoom level
        log_w, log_h = 680.0, 960.0
        margin_l = 32.0
        doc = QTextDocument()
        doc.setHtml(html_str)
        doc.setPageSize(QSize(int(log_w), int(log_h)))
        total = max(1, doc.pageCount())
        n_show = min(total, max_pages)
        # Map logical A4 sheet onto display width ~520 * zoom logical px (x dpr backing pixels)
        fit_scale = (540.0 * zoom) / (log_w + 2.0 * margin_l)
        px_scale = fit_scale * dpr
        img_w = max(200, int(round((log_w + 2.0 * margin_l) * px_scale)))
        img_h = max(260, int(round((log_h + 2.0 * margin_l) * px_scale)))
        imgs: List[QImage] = []
        for i in range(n_show):
            img = QImage(img_w, img_h, QImage.Format_ARGB32_Premultiplied)
            img.fill(QColor("#FFFFFF"))
            p = QPainter(img)
            p.setRenderHint(QPainter.Antialiasing, True)
            p.setRenderHint(QPainter.TextAntialiasing, True)
            p.scale(px_scale, px_scale)
            p.translate(margin_l, margin_l - i * log_h)
            clip = QRectF(0.0, i * log_h, log_w, log_h)
            doc.drawContents(p, clip)
            p.end()
            imgs.append(img)
        return imgs, total

    def refresh_preview(self):
        self._clear_preview_sheets()
        tab = self.tabs.currentIndex()
        max_live = 24
        z = self._preview_zoom
        dpr = 1.5

        if tab == 0:
            n_pages = self.plot_page_count()
            self._preview_page_count = n_pages
            w_mm, h_mm = PAGE_PRESETS[self.page_size_cb.currentText()]
            scale_px_per_mm = 3.2 * z
            px_w = max(200, int(w_mm * scale_px_per_mm))
            px_h = max(160, int(h_mm * scale_px_per_mm))
            dpi = scale_px_per_mm * 25.4
            n_show = min(n_pages, max_live)
            for pg_i in range(n_show):
                img = QImage(px_w, px_h, QImage.Format_ARGB32_Premultiplied)
                p = QPainter(img)
                self.render_plot_page(p, QRectF(0, 0, px_w, px_h), pg_i, dpi=dpi)
                p.end()
                self._add_preview_sheet(img, pg_i + 1, n_pages, dpr=dpr)
            if n_pages > max_live:
                note = QLabel(f"Showing first {max_live} of {n_pages} pages (all {n_pages} pages will be exported/printed).")
                note.setStyleSheet("color:#6E6E73; font-style:italic;")
                self.preview_layout.addWidget(note, 0, Qt.AlignHCenter)
            self.lbl_page.setText(f"{n_pages} plot page{'s' if n_pages != 1 else ''}")
        elif tab == 1:
            head, rows = self.build_genotype_matrix()
            html_str = self._matrix_to_standalone_html(head, rows)
            imgs, total = self._render_html_pages_to_images(html_str, zoom=z, dpr=dpr, max_pages=max_live)
            self._preview_page_count = total
            for idx, img in enumerate(imgs):
                self._add_preview_sheet(img, idx + 1, total, dpr=dpr)
            if total > max_live:
                note = QLabel(f"Showing first {max_live} of {total} table pages (all rows will be exported/printed).")
                note.setStyleSheet("color:#6E6E73; font-style:italic;")
                self.preview_layout.addWidget(note, 0, Qt.AlignHCenter)
            self.lbl_page.setText(f"{total} table page{'s' if total != 1 else ''} · {len(rows):,} rows")
        else:
            # Full Analysis Report: paginated text sections + appended electropherogram pages
            has_text = any(
                c.isChecked()
                for c in (
                    self.sec_summary,
                    self.sec_instrument,
                    self.sec_methods,
                    self.sec_samples,
                    self.sec_genotypes,
                    self.sec_audit,
                )
            )
            doc_imgs: List[QImage] = []
            n_doc = 0
            if has_text:
                doc_imgs, n_doc = self._render_html_pages_to_images(
                    self.build_report_html(embed_plots=False), zoom=z, dpr=dpr, max_pages=max_live
                )
            n_plot = self.plot_page_count() if self.sec_plots.isChecked() else 0
            total_pages = max(1, n_doc + n_plot)
            self._preview_page_count = total_pages

            rendered = 0
            for idx, img in enumerate(doc_imgs):
                self._add_preview_sheet(img, idx + 1, total_pages, dpr=dpr)
                rendered += 1

            if n_plot > 0 and rendered < max_live:
                w_mm, h_mm = PAGE_PRESETS[self.page_size_cb.currentText()]
                scale_px_per_mm = 3.2 * z
                px_w = max(200, int(w_mm * scale_px_per_mm))
                px_h = max(160, int(h_mm * scale_px_per_mm))
                dpi = scale_px_per_mm * 25.4
                for pg_i in range(min(n_plot, max_live - rendered)):
                    img = QImage(px_w, px_h, QImage.Format_ARGB32_Premultiplied)
                    p = QPainter(img)
                    self.render_plot_page(p, QRectF(0, 0, px_w, px_h), pg_i, dpi=dpi)
                    p.end()
                    self._add_preview_sheet(img, n_doc + pg_i + 1, total_pages, dpr=dpr)
                    rendered += 1

            if total_pages > rendered:
                note = QLabel(
                    f"Showing first {rendered} of {total_pages} report pages (all {total_pages} pages will be exported/printed)."
                )
                note.setStyleSheet("color:#6E6E73; font-style:italic;")
                self.preview_layout.addWidget(note, 0, Qt.AlignHCenter)
            self.lbl_page.setText(f"{total_pages} report page{'s' if total_pages != 1 else ''}")

        # Force preview_container geometry update so QScrollArea never squashes sheets after live theme/tab switches
        self.preview_container.setMinimumSize(0, 0)
        self.preview_layout.invalidate()
        self.preview_layout.activate()
        min_sz = self.preview_layout.minimumSize()
        vp = self.scroll.viewport().size()
        self.preview_container.setMinimumHeight(min_sz.height())
        self.preview_container.resize(max(vp.width(), min_sz.width()), max(vp.height(), min_sz.height()))
        self.preview_container.updateGeometry()

    # --------------------------------------------------- Plot File Export
    def export_plots_file(self):
        fmt_txt = self.plot_fmt_cb.currentText()
        dpi = int(self.dpi_cb.currentData() or 300)
        w_mm, h_mm = PAGE_PRESETS[self.page_size_cb.currentText()]
        n_pages = self.plot_page_count()

        if "PDF" in fmt_txt:
            path, _ = QFileDialog.getSaveFileName(self, "Export Plots PDF", f"{self.proj_name}_plots.pdf", "PDF (*.pdf)")
            if not path:
                return
            writer = QPdfWriter(path)
            writer.setResolution(dpi)
            writer.setPageSize(QPageSize(QSize(int(w_mm), int(h_mm)), QPageSize.Millimeter))
            writer.setPageMargins(QMarginsF(0, 0, 0, 0))
            p = QPainter(writer)
            for pg_i in range(n_pages):
                if pg_i > 0:
                    writer.newPage()
                self.render_plot_page(p, QRectF(0, 0, writer.width(), writer.height()), pg_i, dpi=float(dpi))
            p.end()
            QMessageBox.information(self, "Plots Exported", f"Saved {n_pages}-page vector PDF to:\n{path}")
            return

        if "SVG" in fmt_txt:
            path, _ = QFileDialog.getSaveFileName(self, "Export Plots SVG", f"{self.proj_name}_plots.svg", "SVG (*.svg)")
            if not path:
                return
            px_w, px_h = int(w_mm / 25.4 * 96), int(h_mm / 25.4 * 96)
            base, cur_ext = os.path.splitext(path)
            if not cur_ext:
                cur_ext = ".svg"
            written = []
            for pg_i in range(n_pages):
                out_p = f"{base}_page{pg_i + 1}{cur_ext}" if n_pages > 1 else f"{base}{cur_ext}"
                gen = QSvgGenerator()
                gen.setFileName(out_p)
                gen.setSize(QSize(px_w, px_h))
                gen.setViewBox(QRectF(0, 0, px_w, px_h))
                p = QPainter(gen)
                self.render_plot_page(p, QRectF(0, 0, px_w, px_h), pg_i, dpi=96.0)
                p.end()
                written.append(out_p)
            QMessageBox.information(self, "SVG Exported", f"Saved {len(written)} vector SVG file(s):\n" + "\n".join(written[:6]))
            return

        ext = "png" if "PNG" in fmt_txt else ("tiff" if "TIFF" in fmt_txt else "jpg")
        path, _ = QFileDialog.getSaveFileName(
            self, f"Export Plots ({ext.upper()})", f"{self.proj_name}_plots.{ext}", f"{ext.upper()} (*.{ext})"
        )
        if not path:
            return
        px_w = int(round(w_mm / 25.4 * dpi))
        px_h = int(round(h_mm / 25.4 * dpi))
        base, cur_ext = os.path.splitext(path)
        if not cur_ext:
            cur_ext = f".{ext}"
        written = []
        for pg_i in range(n_pages):
            out_p = f"{base}_page{pg_i + 1}{cur_ext}" if n_pages > 1 else f"{base}{cur_ext}"
            img = QImage(px_w, px_h, QImage.Format_ARGB32_Premultiplied)
            dpm = int(round(dpi / 0.0254))
            img.setDotsPerMeterX(dpm)
            img.setDotsPerMeterY(dpm)
            p = QPainter(img)
            self.render_plot_page(p, QRectF(0, 0, px_w, px_h), pg_i, dpi=float(dpi))
            p.end()
            img.save(out_p)
            written.append(out_p)
        QMessageBox.information(self, "Plots Exported", f"Saved {len(written)} file(s) at {dpi} DPI:\n" + "\n".join(written[:6]))

    # ----------------------------------------- Table & Renamed Files Export
    def export_renamed_fsa(self):
        items = self.active_samples_and_labels()
        if not items:
            return
        d = QFileDialog.getExistingDirectory(self, "Select Output Folder for Renamed .fsa Copies")
        if not d:
            return
        n = 0
        for r, lbl in items:
            safe = "".join(ch if ch not in r'\/:*?"<>|' else "_" for ch in lbl).strip() or "sample"
            ext = os.path.splitext(r["file_name"])[1] or ".fsa"
            dst = os.path.join(d, safe + ("" if safe.lower().endswith(ext.lower()) else ext))
            if os.path.exists(r["path"]):
                shutil.copy2(r["path"], dst)
                n += 1
        QMessageBox.information(self, "Exported .fsa Copies", f"Copied {n} unmodified trace file(s) to:\n{d}")

    def _on_export_readiness_changed(self):
        self._update_export_readiness_label()
        self.refresh_preview()

    def _update_export_readiness_label(self):
        if not hasattr(self, "lbl_export_readiness"):
            return
        all_items = self.active_samples_and_labels()
        reviewed_only = bool(getattr(self, "chk_reviewed_only", None) and self.chk_reviewed_only.isChecked())
        exclude_stale = bool(getattr(self, "chk_exclude_stale", None) and self.chk_exclude_stale.isChecked())
        items = [
            (r, lbl)
            for r, lbl in all_items
            if (not reviewed_only or bool(int(dict(r).get("reviewed") or 0)))
        ]
        sids_set = {r["sample_id"] for r, _ in items}
        n_stale_total = 0
        for r in self.ar.project_calls(self.pid):
            if r["sample_id"] not in sids_set:
                continue
            d = dict(r)
            d.update(json.loads(r["call_json"]))
            if "STALE" in _call_flags(d):
                n_stale_total += 1
        n_rev = sum(1 for r, _ in items if bool(int(dict(r).get("reviewed") or 0)))
        n_unrev = len(items) - n_rev
        if len(items) == 0:
            self.lbl_export_readiness.setText("No samples match the current export filter.")
        elif n_unrev == 0 and (n_stale_total == 0 or exclude_stale):
            stale_note = f" ({n_stale_total} STALE call(s) excluded)" if n_stale_total else ""
            self.lbl_export_readiness.setText(
                f"Publication-ready: all {len(items)} exported sample(s) reviewed, 0 stale calls included{stale_note}."
            )
        else:
            parts = [f"Draft export: {n_rev}/{len(items)} sample(s) reviewed"]
            if n_stale_total:
                parts.append(
                    f"{n_stale_total} STALE call(s) {'excluded' if exclude_stale else 'INCLUDED'}"
                )
            self.lbl_export_readiness.setText(" · ".join(parts) + ".")

    def build_genotype_matrix(self) -> Tuple[List[str], List[List[str]]]:
        """Build headers and rows according to Table & Files configuration."""
        all_items = self.active_samples_and_labels()
        reviewed_only = bool(getattr(self, "chk_reviewed_only", None) and self.chk_reviewed_only.isChecked())
        exclude_stale = bool(getattr(self, "chk_exclude_stale", None) and self.chk_exclude_stale.isChecked())
        items = [
            (r, lbl)
            for r, lbl in all_items
            if (not reviewed_only or bool(int(dict(r).get("reviewed") or 0)))
        ]
        sids = [r["sample_id"] for r, _ in items]
        ploidy = self.tbl_ploidy_sb.value()
        miss = "" if self.tbl_missing_cb.currentIndex() == 0 else self.tbl_missing_cb.currentText()
        shape_idx = self.tbl_shape_cb.currentIndex()
        wide = shape_idx == 1
        binary_aflp = shape_idx == 2

        calls_by_sid: Dict[int, Dict[str, dict]] = {sid: {} for sid in sids}
        markers_order = []
        n_stale_total = 0
        for r in self.ar.project_calls(self.pid):
            sid = r["sample_id"]
            if sid not in calls_by_sid:
                continue
            d = dict(r)
            d.update(json.loads(r["call_json"]))
            d["panel"] = r["panel"]
            is_stale = "STALE" in _call_flags(d)
            if is_stale:
                n_stale_total += 1
                if exclude_stale:
                    continue
            calls_by_sid[sid][r["marker"]] = d
            if r["marker"] not in markers_order:
                markers_order.append(r["marker"])

        if hasattr(self, "lbl_export_readiness"):
            n_rev = sum(1 for r, _ in items if bool(int(dict(r).get("reviewed") or 0)))
            n_unrev = len(items) - n_rev
            if len(items) == 0:
                self.lbl_export_readiness.setText("No samples match the current export filter.")
            elif n_unrev == 0 and (n_stale_total == 0 or exclude_stale):
                stale_note = f" ({n_stale_total} STALE call(s) excluded)" if n_stale_total else ""
                self.lbl_export_readiness.setText(
                    f"Publication-ready: all {len(items)} exported sample(s) reviewed, 0 stale calls included{stale_note}."
                )
            else:
                parts = [f"Draft export: {n_rev}/{len(items)} sample(s) reviewed"]
                if n_stale_total:
                    parts.append(
                        f"{n_stale_total} STALE call(s) {'excluded' if exclude_stale else 'INCLUDED'}"
                    )
                self.lbl_export_readiness.setText(" · ".join(parts) + ".")

        if binary_aflp:
            # Build canonical (marker, allele_name) columns from panel bins + any extra called alleles
            bin_cols: List[Tuple[str, str]] = []
            seen_cols = set()
            panels_db = self.ar.panels()
            for r, _ in items:
                p = panels_db.get(r.get("panel") or "")
                if not p:
                    continue
                for mk in p.markers:
                    for b in mk.bins:
                        key = (mk.name, b.name)
                        if key not in seen_cols:
                            seen_cols.add(key)
                            bin_cols.append(key)
            for m in markers_order:
                extras = sorted(
                    {
                        a["allele"]
                        for sid in sids
                        if m in calls_by_sid[sid]
                        for a in calls_by_sid[sid][m].get("alleles", [])
                        if a.get("allele") and a.get("allele") != "?"
                    }
                )
                for al_name in extras:
                    key = (m, al_name)
                    if key not in seen_cols:
                        seen_cols.add(key)
                        bin_cols.append(key)

            bin_miss = miss if miss not in ("", "0") else "NA"
            head = ["Export Label", "Sample File", "Sample Name", "Status", "SQ"] + [
                f"{m}_{al}" for m, al in bin_cols
            ]
            rows_out = []
            for r, lbl in items:
                sid = r["sample_id"]
                sz = json.loads(r["sizing_json"]) if r.get("sizing_json") else None
                sq_s = f"{sz['sq']:.2f}" if sz else ""
                line = [lbl, r["file_name"], r.get("sample_name") or "", r.get("status") or "", sq_s]
                sample_ok = _sample_sizing_valid(r)
                p_obj = panels_db.get(r.get("panel") or "")
                panel_markers: Optional[set] = None
                panel_bins: Optional[Dict[str, set]] = None
                if p_obj is not None:
                    panel_markers, panel_bins = _panel_marker_bins(p_obj)
                elif r.get("panel"):
                    panel_markers, panel_bins = set(), {}
                for m, al_name in bin_cols:
                    if not sample_ok:
                        line.append(bin_miss)
                        continue
                    if panel_markers is not None:
                        if m not in panel_markers:
                            line.append(bin_miss)
                            continue
                        mk_bins = panel_bins.get(m, set()) if panel_bins is not None else set()
                        if mk_bins and al_name not in mk_bins:
                            line.append(bin_miss)
                            continue
                    c = calls_by_sid[sid].get(m)
                    if c is None or "SQ" in _call_flags(c):
                        line.append(bin_miss)
                        continue
                    called = {a["allele"] for a in c.get("alleles", [])}
                    line.append("1" if al_name in called else "0")
                rows_out.append(line)
            return head, rows_out

        if wide:
            head = ["Export Label", "Sample File", "Sample Name", "Status", "SQ"]
            for m in markers_order:
                for k in range(1, ploidy + 1):
                    head.append(f"{m}_{k}")
            rows_out = []
            for r, lbl in items:
                sid = r["sample_id"]
                sz = json.loads(r["sizing_json"]) if r.get("sizing_json") else None
                sq_s = f"{sz['sq']:.2f}" if sz else ""
                line = [lbl, r["file_name"], r.get("sample_name") or "", r.get("status") or "", sq_s]
                for m in markers_order:
                    c = calls_by_sid[sid].get(m)
                    al = [a["allele"] for a in c.get("alleles", [])] if c else []
                    raw_pl = c.get("ploidy") if c else None
                    eff_pl = max(1, int(raw_pl)) if raw_pl is not None else ploidy
                    if len(al) == 1 and eff_pl == 2:
                        al = al * 2
                    vals = al[:ploidy] + [miss] * max(0, ploidy - len(al[:ploidy]))
                    line.extend(vals)
                rows_out.append(line)
            return head, rows_out

        # Long format
        head = ["Export Label", "Sample File", "Sample Name", "Panel", "Marker", "Dye"]
        head += [f"Allele {i}" for i in range(1, ploidy + 1)]
        if self.chk_sizes.isChecked():
            head += [f"Size {i}" for i in range(1, ploidy + 1)]
        if self.chk_heights.isChecked():
            head += [f"Height {i}" for i in range(1, ploidy + 1)]
        if self.chk_gq.isChecked():
            head += ["GQ", "Flags"]
        if self.chk_hist.isChecked():
            head += ["Historical"]
        if self.chk_comm.isChecked():
            head += ["Edited", "Comment"]

        rows_out = []
        for r, lbl in items:
            sid = r["sample_id"]
            hist_map = self.ar.historical_for(r["file_name"], r.get("sample_name") or "") if self.chk_hist.isChecked() else {}
            for m in markers_order:
                c = calls_by_sid[sid].get(m)
                if not c:
                    continue
                al_objs = c.get("alleles", [])
                raw_pl = c.get("ploidy")
                eff_pl = max(1, int(raw_pl)) if raw_pl is not None else ploidy
                if len(al_objs) == 1 and eff_pl == 2:
                    al_objs = al_objs * 2
                names = [a["allele"] for a in al_objs[:ploidy]]
                names += [miss] * (ploidy - len(names))
                line = [lbl, r["file_name"], r.get("sample_name") or "", c.get("panel") or "", m, c.get("dye") or ""] + names
                if self.chk_sizes.isChecked():
                    szs = [f"{a['size']:.2f}" for a in al_objs[:ploidy]]
                    line += szs + [""] * (ploidy - len(szs))
                if self.chk_heights.isChecked():
                    hts = [f"{a['height']:.0f}" for a in al_objs[:ploidy]]
                    line += hts + [""] * (ploidy - len(hts))
                if self.chk_gq.isChecked():
                    fl_s = " ".join(c.get("flags", [])) if isinstance(c.get("flags"), list) else str(c.get("flags") or "")
                    line += [f"{c.get('gq', 0):.2f}", fl_s]
                if self.chk_hist.isChecked():
                    line += [hist_map.get(m, "")]
                if self.chk_comm.isChecked():
                    line += ["yes" if c.get("edited") else "", c.get("comment") or ""]
                rows_out.append(line)
        return head, rows_out

    def export_styled_table(self):
        head, rows = self.build_genotype_matrix()
        fmt = self.tbl_delim_cb.currentIndex()
        if fmt == 2:
            path, _ = QFileDialog.getSaveFileName(self, "Export HTML Genotype Table", f"{self.proj_name}_genotypes.html", "HTML (*.html)")
            if not path:
                return
            html_doc = self._matrix_to_standalone_html(head, rows)
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(html_doc)
            QMessageBox.information(self, "Table Exported", f"Wrote {len(rows):,} rows to:\n{path}")
            return

        delim = "\t" if fmt == 0 else ","
        ext = "txt" if fmt == 0 else "csv"
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Genotype Table", f"{self.proj_name}_genotypes.{ext}", f"Table (*.{ext} *.tsv *.csv)"
        )
        if not path:
            return
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter=delim)
            w.writerow(head)
            w.writerows(rows)
        QMessageBox.information(self, "Table Exported", f"Wrote {len(rows):,} rows to:\n{path}")

    def _matrix_to_standalone_html(self, head: List[str], rows: List[List[str]]) -> str:
        ths = "".join(f"<th>{_html.escape(h)}</th>" for h in head)
        trs = []
        for idx, r in enumerate(rows):
            bg = "#F9F9FB" if idx % 2 else "#FFFFFF"
            tds = "".join(f"<td>{_html.escape(str(v))}</td>" for v in r)
            trs.append(f"<tr style='background:{bg};'>{tds}</tr>")
        return (
            "<!DOCTYPE html><html><head><meta charset='utf-8'>"
            f"<title>{_html.escape(self.proj_name)} Genotypes</title>"
            "<style>body{font-family:-apple-system,Segoe UI,sans-serif;margin:24px;color:#1D1D1F;}"
            "table{border-collapse:collapse;width:100%;font-size:12px;}"
            "th{background:#F2F2F5;border-bottom:1.5px solid #C7C7CC;padding:6px 8px;text-align:left;}"
            "td{border-bottom:1px solid #E5E5EA;padding:5px 8px;}</style></head><body>"
            f"<h2>{_html.escape(self.proj_name)} — Genotype Table</h2>"
            f"<table><thead><tr>{ths}</tr></thead><tbody>{''.join(trs)}</tbody></table></body></html>"
        )

    # ------------------------------------------ Full Analysis Report Builder
    def _persist_operator_fields(self):
        p = current_preferences()
        op = self.rep_author.text().strip()
        lb = self.rep_lab.text().strip()
        if op != p.operator_name or lb != p.lab_name:
            p.operator_name = op
            p.lab_name = lb
            save_preferences(p)

    def _collect_run_provenance(self, items: List[Tuple[dict, str]]) -> List[dict]:
        """Extract instrument, capillary run, dye set, and electrophoresis parameters from included .fsa files."""
        grouped: Dict[Tuple[str, str, str], dict] = {}
        for r, _ in items:
            inst = r.get("instrument") or "Unknown"
            run_n = r.get("run_name") or "—"
            plate = r.get("container") or "—"
            key = (inst, run_n, plate)
            entry = grouped.get(key)
            if entry is None:
                entry = {
                    "instrument": inst,
                    "model": "",
                    "run_name": run_n,
                    "plate": plate,
                    "dates": [],
                    "dye_sets": set(),
                    "epvt": set(),
                    "invt": set(),
                    "insc": set(),
                    "tmpr": set(),
                    "sver": set(),
                    "n_samples": 0,
                }
                grouped[key] = entry
            entry["n_samples"] += 1
            if r.get("run_start"):
                entry["dates"].append(str(r["run_start"]).replace("T", " "))
            p_path = r.get("path") or ""
            if p_path and os.path.exists(p_path):
                try:
                    af = AbifFile(p_path)
                    if not entry["model"]:
                        entry["model"] = str(af.get("MODL", 1) or "")
                    ds = str(af.get("DySN", 1) or "")
                    if ds:
                        entry["dye_sets"].add(ds)
                    if isinstance(af.get("EPVt", 1), (int, float)):
                        entry["epvt"].add(f"{int(af.get('EPVt', 1)):,} V")
                    if isinstance(af.get("InVt", 1), (int, float)):
                        entry["invt"].add(f"{int(af.get('InVt', 1)):,} V")
                    if isinstance(af.get("InSc", 1), (int, float)):
                        entry["insc"].add(f"{af.get('InSc', 1)} s")
                    if isinstance(af.get("Tmpr", 1), (int, float)):
                        entry["tmpr"].add(f"{af.get('Tmpr', 1)} °C")
                    sv = str(af.get("SVER", 1) or "")
                    if sv:
                        entry["sver"].add(sv)
                except Exception:
                    pass
        return list(grouped.values())

    def build_report_html(self, embed_plots: bool = False) -> str:
        items = self.active_samples_and_labels()
        now_s = _dt.datetime.now().strftime("%Y-%m-%d %H:%M")
        title = _html.escape(self.rep_title.text().strip() or f"Analysis Report — {self.proj_name}")
        author = _html.escape(self.rep_author.text().strip())
        lab = _html.escape(self.rep_lab.text().strip())
        notes = _html.escape(self.rep_notes.toPlainText().strip()).replace("\n", "<br>")

        meta_bits = [f"Generated by <b>FragmentMapper {__version__}</b>", now_s]
        if author:
            meta_bits.append(f"Operator: <b>{author}</b>")
        if lab:
            meta_bits.append(f"Laboratory: <b>{lab}</b>")

        parts = [
            "<!DOCTYPE html><html><head><meta charset='utf-8'><style>",
            "body { font-family: -apple-system, 'Helvetica Neue', 'Segoe UI', sans-serif; color: #1D1D1F; font-size: 9.2pt; line-height: 1.4; }",
            "h1 { font-size: 15.5pt; margin: 0 0 4px 0; color: #1D1D1F; }",
            "h2 { font-size: 11pt; margin: 15px 0 6px 0; padding-bottom: 3px; border-bottom: 1px solid #C7C7CC; color: #2C2C2E; }",
            ".meta { color: #515154; font-size: 8.5pt; margin-bottom: 10px; }",
            ".notes { background: #F5F5F7; border: 1px solid #D2D2D7; padding: 7px 10px; margin-bottom: 10px; }",
            "table { border-collapse: collapse; width: 100%; font-size: 8pt; margin-bottom: 11px; }",
            "th { background-color: #F2F2F5; color: #3A3A3C; font-weight: 600; text-align: left; padding: 4px 6px; border-bottom: 1px solid #C7C7CC; }",
            "td { padding: 3.5px 6px; border-bottom: 1px solid #EBEBEF; }",
            "</style></head><body>",
            f"<h1>{title}</h1>",
            f"<div class='meta'>{' &nbsp;&middot;&nbsp; '.join(meta_bits)}</div>",
        ]
        if notes:
            parts.append(f"<div class='notes'>{notes}</div>")

        sec_num = 0
        if self.sec_summary.isChecked():
            sec_num += 1
            n_pass = sum(1 for r, _ in items if r.get("status") == "pass")
            n_rev = sum(1 for r, _ in items if r.get("reviewed"))
            sids_inc = {r["sample_id"] for r, _ in items}
            calls = [c for c in self.ar.project_calls(self.pid) if c["sample_id"] in sids_inc]
            n_ed = sum(1 for c in calls if c["edited"])
            n_fl = sum(1 for c in calls if (c["gq"] or 0) < 0.75)
            n_ctrl_cc = sum(1 for c in calls if "CC" in (c["flags"] or ""))
            n_ctrl_cm = sum(1 for c in calls if "CM" in (c["flags"] or ""))
            ctrl_txt = (
                f"{n_ctrl_cc} contam / {n_ctrl_cm} mismatch"
                if (n_ctrl_cc or n_ctrl_cm)
                else "Clean"
            )
            parts.append(f"<h2>{sec_num}. Project Overview &amp; Quality Summary</h2>")
            parts.append(
                "<table><tr><th>Project</th><th>Samples</th><th>Sizing Pass</th><th>Reviewed</th>"
                "<th>Locus Calls</th><th>Flagged (GQ&lt;0.75)</th><th>Manual Edits</th><th>Control QC</th></tr>"
                f"<tr><td>{_html.escape(self.proj_name)}</td><td>{len(items)}</td><td>{n_pass}/{len(items)}</td>"
                f"<td>{n_rev}/{len(items)}</td><td>{len(calls)}</td><td>{n_fl}</td><td>{n_ed}</td>"
                f"<td>{ctrl_txt}</td></tr></table>"
            )

        if self.sec_instrument.isChecked():
            sec_num += 1
            prov = self._collect_run_provenance(items)
            parts.append(f"<h2>{sec_num}. Instrument &amp; Capillary Run Provenance</h2>")
            prows = []
            for pv in prov:
                inst_s = f"{pv['instrument']}" + (f" ({pv['model']})" if pv["model"] else "")
                d_lo = min(pv["dates"]) if pv["dates"] else "—"
                d_hi = max(pv["dates"]) if pv["dates"] else ""
                d_rng = d_lo if (not d_hi or d_lo[:10] == d_hi[:10]) else f"{d_lo[:10]} – {d_hi[:10]}"
                run_params = " · ".join(
                    x
                    for x in (
                        "/".join(sorted(pv["epvt"])),
                        ("Inj " + "/".join(sorted(pv["invt"])) + " " + "/".join(sorted(pv["insc"]))).strip()
                        if (pv["invt"] or pv["insc"])
                        else "",
                        "/".join(sorted(pv["tmpr"])),
                    )
                    if x
                ) or "—"
                prows.append(
                    f"<tr><td><b>{_html.escape(inst_s)}</b></td><td>{_html.escape(pv['run_name'])}</td>"
                    f"<td>{_html.escape(pv['plate'])}</td><td>{_html.escape(d_rng)}</td>"
                    f"<td>{_html.escape(', '.join(sorted(pv['dye_sets'])) or '—')}</td>"
                    f"<td>{_html.escape(run_params)}</td><td>{pv['n_samples']}</td></tr>"
                )
            parts.append(
                "<table><tr><th>Instrument / Model</th><th>Run Name</th><th>Plate / Container</th>"
                "<th>Run Date</th><th>Dye Set</th><th>Run / Injection / Oven</th><th>Samples</th></tr>"
                f"{''.join(prows)}</table>"
            )

        if self.sec_methods.isChecked():
            sec_num += 1
            parts.append(f"<h2>{sec_num}. Analysis Methods, Mobility Offsets, Size Standards &amp; Panels</h2>")
            used_methods = sorted({r.get("method") or "" for r, _ in items if r.get("method")})
            used_stds = sorted({r.get("size_standard") or "" for r, _ in items if r.get("size_standard")})
            used_panels = sorted({r.get("panel") or "" for r, _ in items if r.get("panel")})

            methods_db = self.ar.methods()
            for mname in used_methods:
                m = methods_db.get(mname)
                if m:
                    parts.append(
                        f"<p><b>Method — {_html.escape(m.name)}:</b> Sizing: <code>{m.sizing_method}</code>, "
                        f"Baseline: <code>{m.baseline_method}</code> (win {m.baseline_window}), Smoothing: {m.smoothing}, "
                        f"Calling: <code>{m.calling_mode}</code> (ploidy {m.ploidy}, het ≥ {m.min_het_ratio:.2f}, "
                        f"plus-A: {'On' if m.plus_a_filter else 'Off'}, short-allele rescue: {'On' if m.short_allele_dominance else 'Off'}, "
                        f"1-bp rescue: {'On' if m.project_1bp_rescue else 'Off'}), "
                        f"Crosstalk: <code>{m.crosstalk_mode}</code> (ratio {m.pullup_ratio:.2f}), "
                        f"SQ/GQ pass ≥ {m.sq_pass:.2f}/{m.gq_pass:.2f}.</p>"
                    )
            offsets = self.ar.project_marker_offsets(self.pid)
            if offsets:
                orows = "".join(
                    f"<tr><td><b>{_html.escape(mk)}</b></td><td>{a:+.3f} bp</td><td>{b:.5f}</td></tr>"
                    for mk, (a, b) in sorted(offsets.items())
                )
                parts.append(
                    "<p><b>Per-Project Marker Mobility Offsets (y = a + b·x):</b></p>"
                    f"<table><tr><th>Marker</th><th>Shift (a)</th><th>Slope (b)</th></tr>{orows}</table>"
                )
            stds_db = self.ar.size_standards()
            for sname in used_stds:
                st = stds_db.get(sname)
                if st:
                    sz_str = ", ".join(f"{v:g}" for v in st["sizes"])
                    parts.append(f"<p><b>Size Standard — {_html.escape(sname)} ({st['dye']}):</b> {sz_str} nt</p>")

            panels_db = self.ar.panels()
            for pname in used_panels:
                p = panels_db.get(pname)
                if p and p.markers:
                    mrows = "".join(
                        f"<tr><td><b>{_html.escape(mk.name)}</b></td><td>{mk.dye}</td>"
                        f"<td>{mk.min_bp:.1f}–{mk.max_bp:.1f} bp</td><td>{mk.repeat} bp</td>"
                        f"<td>{mk.stutter_ratio:.2f}</td><td>{len(mk.bins)}</td>"
                        f"<td>{_html.escape(mk.control_alleles or '—')}</td></tr>"
                        for mk in p.markers
                    )
                    parts.append(
                        f"<p><b>Panel — {_html.escape(p.name)}</b> (Kit: {_html.escape(p.kit or '—')})</p>"
                        "<table><tr><th>Marker</th><th>Dye</th><th>Range</th><th>Repeat</th>"
                        f"<th>Stutter</th><th>Bins</th><th>Control Alleles</th></tr>{mrows}</table>"
                    )

        if self.sec_samples.isChecked():
            sec_num += 1
            parts.append(f"<h2>{sec_num}. Sample Inventory &amp; Sizing Quality</h2>")
            srows = []
            for r, lbl in items:
                sz = json.loads(r["sizing_json"]) if r.get("sizing_json") else None
                sq = (f"{sz['sq']:.2f}" + (" (Ovr)" if sz.get("sq_override") else "")) if sz else "—"
                n_m = str(len(sz["ladder_scans"])) if sz else "—"
                srows.append(
                    f"<tr><td><b>{_html.escape(lbl)}</b></td><td>{_html.escape(r['file_name'])}</td>"
                    f"<td>{_html.escape(r.get('well') or '—')}</td>"
                    f"<td>{_html.escape(r.get('sample_type') or '')}</td><td>{_html.escape(r.get('panel') or '')}</td>"
                    f"<td>{_html.escape(r.get('size_standard') or '')}</td><td>{n_m}</td><td>{sq}</td>"
                    f"<td>{_html.escape((r.get('status') or '').capitalize())}</td>"
                    f"<td>{'✓' if r.get('reviewed') else ''}</td></tr>"
                )
            parts.append(
                "<table><tr><th>Label</th><th>File</th><th>Well</th><th>Type</th><th>Panel</th>"
                f"<th>Size Standard</th><th>Matched</th><th>SQ</th><th>Status</th><th>Rev</th></tr>{''.join(srows)}</table>"
            )

        if self.sec_genotypes.isChecked():
            sec_num += 1
            parts.append(f"<h2>{sec_num}. Genotype Table</h2>")
            head, rows = self.build_genotype_matrix()
            ths = "".join(f"<th>{_html.escape(h)}</th>" for h in head)
            trs = "".join(
                "<tr>" + "".join(f"<td>{_html.escape(str(v))}</td>" for v in r) + "</tr>"
                for r in rows[:1500]
            )
            parts.append(f"<table><thead><tr>{ths}</tr></thead><tbody>{trs}</tbody></table>")

        if self.sec_audit.isChecked():
            edits = self.ar.edits(self.pid, limit=250)
            if edits:
                sec_num += 1
                parts.append(f"<h2>{sec_num}. Manual Scoring Audit Trail</h2>")
                erows = "".join(
                    f"<tr><td>{_html.escape(e['ts'] or '')}</td><td>{_html.escape(e['user'] or '')}</td>"
                    f"<td>{_html.escape(e['file_name'] or '')}</td><td>{_html.escape(e['marker'] or '')}</td>"
                    f"<td>{_html.escape(e['action'] or '')}</td><td>{_html.escape(e['before'] or '')}</td>"
                    f"<td>{_html.escape(e['after'] or '')}</td></tr>"
                    for e in edits
                )
                parts.append(
                    "<table><tr><th>Timestamp</th><th>User</th><th>Sample</th><th>Marker</th>"
                    f"<th>Action</th><th>Before</th><th>After</th></tr>{erows}</table>"
                )

        if embed_plots and self.sec_plots.isChecked():
            parts.append("<h2>Electropherogram Figures</h2>")
            w_mm, h_mm = PAGE_PRESETS[self.page_size_cb.currentText()]
            for pg_i in range(self.plot_page_count()):
                img = QImage(int(w_mm * 5.0), int(h_mm * 5.0), QImage.Format_ARGB32_Premultiplied)
                p = QPainter(img)
                self.render_plot_page(p, QRectF(0, 0, img.width(), img.height()), pg_i, dpi=127.0)
                p.end()
                buf = QBuffer()
                buf.open(QIODevice.WriteOnly)
                img.save(buf, "PNG")
                b64 = base64.b64encode(bytes(buf.data())).decode("ascii")
                parts.append(f"<div style='margin:12px 0;'><img src='data:image/png;base64,{b64}' style='max-width:100%;border:1px solid #D2D2D7;'/></div>")

        parts.append("</body></html>")
        return "".join(parts)

    def export_html_report(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Analysis Report (HTML)", f"{self.proj_name}_Analysis_Report.html", "HTML (*.html)"
        )
        if not path:
            return
        html_str = self.build_report_html(embed_plots=True)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(html_str)
        QMessageBox.information(self, "Report Exported", f"Saved standalone HTML analysis report to:\n{path}")

    def _render_report_to_paged_device(self, device, dpi: float):
        """Print formatted text sections + optional vector electropherogram pages onto QPdfWriter or QPrinter."""
        has_text_sections = any(
            c.isChecked()
            for c in (
                self.sec_summary,
                self.sec_instrument,
                self.sec_methods,
                self.sec_samples,
                self.sec_genotypes,
                self.sec_audit,
            )
        )
        include_plots = self.sec_plots.isChecked()
        only_plots_tab = self.tabs.currentIndex() == 0

        painter = QPainter(device)
        page_w, page_h = float(device.width()), float(device.height())

        if only_plots_tab or not has_text_sections:
            for pg_i in range(self.plot_page_count()):
                if pg_i > 0:
                    device.newPage()
                self.render_plot_page(painter, QRectF(0, 0, page_w, page_h), pg_i, dpi=dpi)
            painter.end()
            return

        # Render HTML report pages cleanly via QTextDocument pagination
        doc = QTextDocument()
        doc.setHtml(self.build_report_html(embed_plots=False))
        pt_per_px = 72.0 / dpi
        page_pt = QSize(int(page_w * pt_per_px), int(page_h * pt_per_px))
        doc.setPageSize(page_pt)
        n_doc_pages = doc.pageCount()

        scale = dpi / 72.0
        for i in range(n_doc_pages):
            if i > 0:
                device.newPage()
            painter.save()
            painter.scale(scale, scale)
            clip = QRectF(0, i * page_pt.height(), page_pt.width(), page_pt.height())
            painter.translate(0, -i * page_pt.height())
            doc.drawContents(painter, clip)
            painter.restore()

        if include_plots:
            for pg_i in range(self.plot_page_count()):
                device.newPage()
                self.render_plot_page(painter, QRectF(0, 0, page_w, page_h), pg_i, dpi=dpi)

        painter.end()

    def export_full_pdf_report(self):
        path, _ = QFileDialog.getSaveFileName(
            self, "Export Full Analysis Report (PDF)", f"{self.proj_name}_Analysis_Report.pdf", "PDF (*.pdf)"
        )
        if not path:
            return
        dpi = int(self.dpi_cb.currentData() or 300)
        writer = QPdfWriter(path)
        writer.setResolution(dpi)
        writer.setPageSize(QPageSize(QPageSize.A4))
        writer.setPageMargins(QMarginsF(12, 12, 12, 12), QPageLayout.Millimeter)
        self._render_report_to_paged_device(writer, float(dpi))
        QMessageBox.information(self, "Analysis Report Saved", f"Exported full PDF analysis report to:\n{path}")

    # ------------------------------------------------------- Direct Printing
    def _configure_printer(self) -> QPrinter:
        printer = QPrinter(QPrinter.HighResolution)
        if self.tabs.currentIndex() == 0:
            w_mm, h_mm = PAGE_PRESETS[self.page_size_cb.currentText()]
            printer.setPageOrientation(QPageLayout.Landscape if w_mm > h_mm else QPageLayout.Portrait)
        return printer

    def print_direct(self):
        printer = self._configure_printer()
        dlg = QPrintDialog(printer, self)
        if dlg.exec() == QDialog.Accepted:
            self._render_report_to_paged_device(printer, float(printer.resolution()))
