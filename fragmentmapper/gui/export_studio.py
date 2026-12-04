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
from PySide6.QtPrintSupport import QPrintDialog, QPrinter, QPrintPreviewDialog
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
    QVBoxLayout,
    QWidget,
)

from .. import __version__
from ..core.analysis import MarkerCall
from ..core.archive import Archive
from ..core.panels import DYE_COLOURS, DYE_HEX
from ..core.project import ProjectAnalyser
from .common import app_icon
from .theme import ui_font_family

COLOUR_PRESETS: Dict[str, Dict[str, str]] = {
    "Standard Capillary": dict(DYE_HEX),
    "Okabe-Ito (Colorblind-Safe)": {
        "blue": "#0072B2",
        "green": "#009E73",
        "yellow": "#333333",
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
        selected_sids = {r["sample_id"] for r in sample_rows} if sample_rows else {r["sample_id"] for r in all_proj_rows}
        self.all_rows = all_proj_rows
        self.initial_sids = selected_sids or {r["sample_id"] for r in all_proj_rows}
        self._ana_cache = {}
        self.colours: Dict[str, str] = dict(DYE_HEX)
        self.preview_page = 0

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

        # Left configuration tabs
        self.tabs = QTabWidget()
        self.tabs.setMinimumWidth(470)
        self.tabs.setMaximumWidth(560)
        self._build_plots_tab(initial_marker, initial_x_range, initial_dyes, initial_panes)
        self._build_table_files_tab()
        self._build_report_tab()
        self.tabs.setCurrentIndex(initial_tab)
        self.tabs.currentChanged.connect(lambda _: self.refresh_preview())
        split.addWidget(self.tabs)

        # Right live preview pane
        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(8, 0, 0, 0)
        rl.setSpacing(6)

        pbar = QHBoxLayout()
        pbar.addWidget(QLabel("<b>Live Preview</b>"))
        pbar.addStretch()
        self.btn_prev = QPushButton("◀ Prev Page")
        self.btn_prev.clicked.connect(lambda: self._step_page(-1))
        self.lbl_page = QLabel("Page 1 / 1")
        self.lbl_page.setStyleSheet("color: #515154; padding: 0 8px;")
        self.btn_next = QPushButton("Next Page ▶")
        self.btn_next.clicked.connect(lambda: self._step_page(1))
        pbar.addWidget(self.btn_prev)
        pbar.addWidget(self.lbl_page)
        pbar.addWidget(self.btn_next)
        rl.addLayout(pbar)

        self.scroll = QScrollArea()
        self.scroll.setWidgetResizable(True)
        self.scroll.setStyleSheet("QScrollArea { background-color: #DCDCE2; border: 1px solid #C7C7CC; border-radius: 6px; }")
        self.preview_lbl = QLabel()
        self.preview_lbl.setAlignment(Qt.AlignCenter)
        self.preview_lbl.setContentsMargins(16, 16, 16, 16)
        self.scroll.setWidget(self.preview_lbl)
        rl.addWidget(self.scroll, 1)

        # Universal bottom bar
        bot = QHBoxLayout()
        b_print_prev = QPushButton("Print Preview...")
        b_print_prev.clicked.connect(self.print_preview)
        b_print = QPushButton("Print Directly...")
        b_print.clicked.connect(self.print_direct)
        b_close = QPushButton("Close")
        b_close.clicked.connect(self.accept)
        bot.addWidget(b_print_prev)
        bot.addWidget(b_print)
        bot.addStretch()
        bot.addWidget(b_close)
        rl.addLayout(bot)

        split.addWidget(right)
        split.setStretchFactor(1, 1)
        root.addWidget(split)

    def _build_plots_tab(self, initial_marker, initial_x_range, initial_dyes, initial_panes):
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(10)

        g_lay = QGroupBox("Page Layout && Region")
        fl = QFormLayout(g_lay)
        fl.setSpacing(7)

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
        sf.setSpacing(7)

        self.preset_cb = QComboBox()
        self.preset_cb.addItems(list(COLOUR_PRESETS.keys()))
        self.preset_cb.currentTextChanged.connect(self._apply_colour_preset)
        sf.addRow("Colour Palette:", self.preset_cb)

        dye_row = QHBoxLayout()
        dye_row.setSpacing(5)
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
            cb_btn.setFixedSize(20, 20)
            cb_btn.setToolTip(f"Choose colour for {dname} channel")
            cb_btn.clicked.connect(lambda _=False, dn=dname: self._pick_dye_colour(dn))
            self.dye_col_btns[dname] = cb_btn
            dye_row.addWidget(cb_btn)
        dye_row.addStretch()
        self._refresh_swatch_buttons()
        sf.addRow("Channels & Swatches:", dye_row)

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
        self.tabs.addTab(w, "Plots")

    def _build_table_files_tab(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(10)

        g_ren = QGroupBox("Included Samples && Custom Display / Export Names")
        rl = QVBoxLayout(g_ren)
        btn_row = QHBoxLayout()
        for txt, fn in (
            ("Check All", lambda: self._check_sample_rows(True)),
            ("Uncheck All", lambda: self._check_sample_rows(False)),
            ("Use Sample Name", self._names_from_sample),
            ("Add Prefix...", self._names_add_prefix),
            ("Find/Replace...", self._names_find_replace),
        ):
            b = QPushButton(txt)
            b.setStyleSheet("padding: 3px 7px; font-size: 11px;")
            b.clicked.connect(fn)
            btn_row.addWidget(b)
        btn_row.addStretch()
        rl.addLayout(btn_row)

        self.samp_table = QTableWidget(len(self.all_rows), 3)
        self.samp_table.setAlternatingRowColors(True)
        self.samp_table.verticalHeader().setVisible(False)
        self.samp_table.verticalHeader().setDefaultSectionSize(24)
        self.samp_table.setHorizontalHeaderLabels(["Original File", "Sample Name", "Export Label / File Stem"])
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
        self.samp_table.itemChanged.connect(lambda _: self.refresh_preview())
        rl.addWidget(self.samp_table, 1)

        b_fsa = QPushButton("Export Renamed .fsa Trace Copies...")
        b_fsa.clicked.connect(self.export_renamed_fsa)
        rl.addWidget(b_fsa, alignment=Qt.AlignRight)
        lay.addWidget(g_ren, 2)

        # Genotype table configuration
        g_tbl = QGroupBox("Genotype Table Styling && Export")
        tf = QFormLayout(g_tbl)
        tf.setSpacing(7)

        self.tbl_shape_cb = QComboBox()
        self.tbl_shape_cb.addItems([
            "Long Format (1 row per Sample × Marker)",
            "Wide Matrix (1 row per Sample × Marker Columns)",
        ])
        tf.addRow("Table Layout:", self.tbl_shape_cb)

        p_row = QHBoxLayout()
        self.tbl_ploidy_sb = QSpinBox()
        self.tbl_ploidy_sb.setRange(1, 8)
        self.tbl_ploidy_sb.setValue(2)
        self.tbl_missing_cb = QComboBox()
        self.tbl_missing_cb.addItems(["(blank)", "0", "-9", "NA"])
        self.tbl_delim_cb = QComboBox()
        self.tbl_delim_cb.addItems(["Tab-Delimited (.txt / .tsv)", "Comma-Separated (.csv)", "Styled HTML Table (.html)"])
        p_row.addWidget(QLabel("Alleles:"))
        p_row.addWidget(self.tbl_ploidy_sb)
        p_row.addWidget(QLabel("Missing:"))
        p_row.addWidget(self.tbl_missing_cb)
        p_row.addWidget(self.tbl_delim_cb, 1)
        tf.addRow("Columns & Format:", p_row)

        col_row = QHBoxLayout()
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
        for c in (self.chk_sizes, self.chk_heights, self.chk_gq, self.chk_hist, self.chk_comm):
            c.toggled.connect(self.refresh_preview)
            col_row.addWidget(c)
        tf.addRow("Include Fields:", col_row)

        b_exp_tbl = QPushButton("Export Styled Genotype Table...")
        b_exp_tbl.setObjectName("PrimaryButton")
        b_exp_tbl.clicked.connect(self.export_styled_table)
        tf.addRow("", b_exp_tbl)
        lay.addWidget(g_tbl, 1)

        self.tabs.addTab(w, "Table && Files")

    def _build_report_tab(self):
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(10)

        g_meta = QGroupBox("Analysis Report Metadata")
        mf = QFormLayout(g_meta)
        self.rep_title = QLineEdit(f"Fragment Analysis Report — {self.proj_name}")
        self.rep_title.textChanged.connect(self.refresh_preview)
        self.rep_author = QLineEdit()
        self.rep_author.setPlaceholderText("Analyst / Laboratory name")
        self.rep_author.textChanged.connect(self.refresh_preview)
        self.rep_notes = QPlainTextEdit()
        self.rep_notes.setPlaceholderText("Optional run notes, QC remarks, or experimental summary...")
        self.rep_notes.setMaximumHeight(75)
        self.rep_notes.textChanged.connect(self.refresh_preview)
        mf.addRow("Document Title:", self.rep_title)
        mf.addRow("Prepared By:", self.rep_author)
        mf.addRow("Notes:", self.rep_notes)
        lay.addWidget(g_meta)

        g_sec = QGroupBox("Included Document Sections")
        sl = QVBoxLayout(g_sec)
        self.sec_summary = QCheckBox("Project Overview & Quality Summary")
        self.sec_summary.setChecked(True)
        self.sec_methods = QCheckBox("Analysis Methods, Size Standards & Marker Panel Specification")
        self.sec_methods.setChecked(True)
        self.sec_samples = QCheckBox("Sample Inventory & Sizing Quality (SQ) Table")
        self.sec_samples.setChecked(True)
        self.sec_genotypes = QCheckBox("Genotype Calls Table (styled per 'Table & Files' tab)")
        self.sec_genotypes.setChecked(True)
        self.sec_audit = QCheckBox("Audit Trail of Manual Scoring Edits")
        self.sec_audit.setChecked(True)
        self.sec_plots = QCheckBox("Appended Electropherogram Plot Pages (styled per 'Plots' tab)")
        self.sec_plots.setChecked(True)
        for chk in (
            self.sec_summary,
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

        self.tabs.addTab(w, "Analysis Report")

    # --------------------------------------------------------- Helpers
    def _on_region_changed(self):
        self._toggle_custom_x_widgets()
        self.refresh_preview()

    def _toggle_custom_x_widgets(self):
        custom = self.region_cb.currentData() == "__custom__"
        self.xmin_sb.setEnabled(custom)
        self.xmax_sb.setEnabled(custom)

    def _reset_and_preview(self):
        self.preview_page = 0
        self.refresh_preview()

    def _step_page(self, delta: int):
        self.preview_page = max(0, self.preview_page + delta)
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
        for dname, btn in self.dye_col_btns.items():
            c = self.colours.get(dname, "#333333")
            btn.setStyleSheet(f"background-color: {c}; border: 1px solid #8E8E93; border-radius: 3px;")

    def _check_sample_rows(self, checked: bool):
        self.samp_table.blockSignals(True)
        for i in range(self.samp_table.rowCount()):
            self.samp_table.item(i, 0).setCheckState(Qt.Checked if checked else Qt.Unchecked)
        self.samp_table.blockSignals(False)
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
                        if mx1 - mx0 > 26.0 * pt_to_px:
                            m_label = f"{m.name} ({m.min_bp:g}–{m.max_bp:g} bp)" if show_mk_bp else m.name
                            painter.drawText(QRectF(mx0, my, mx1 - mx0, mh * 1.3), Qt.AlignCenter, m_label)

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

    # --------------------------------------------------------- Live Preview
    def refresh_preview(self):
        tab = self.tabs.currentIndex()
        if tab == 0:
            n_pages = self.plot_page_count()
            self.preview_page = min(self.preview_page, n_pages - 1)
            self.lbl_page.setText(f"Plot Page {self.preview_page + 1} / {n_pages}")
            self.btn_prev.setEnabled(self.preview_page > 0)
            self.btn_next.setEnabled(self.preview_page < n_pages - 1)

            w_mm, h_mm = PAGE_PRESETS[self.page_size_cb.currentText()]
            scale_px_per_mm = 3.2
            img = QImage(int(w_mm * scale_px_per_mm), int(h_mm * scale_px_per_mm), QImage.Format_ARGB32_Premultiplied)
            p = QPainter(img)
            self.render_plot_page(p, QRectF(0, 0, img.width(), img.height()), self.preview_page, dpi=scale_px_per_mm * 25.4)
            p.end()
            pm = QPixmap.fromImage(img)
            pm.setDevicePixelRatio(1.5)
            self.preview_lbl.setPixmap(pm)
        else:
            # Render clean document preview (first page of report/table)
            self.lbl_page.setText("Document Preview")
            self.btn_prev.setEnabled(False)
            self.btn_next.setEnabled(False)
            doc = QTextDocument()
            doc.setHtml(self.build_report_html(embed_plots=False))
            doc.setPageSize(QSize(760, 1040))
            img = QImage(760, min(1100, max(540, int(doc.size().height()))), QImage.Format_ARGB32_Premultiplied)
            img.fill(QColor("#FFFFFF"))
            p = QPainter(img)
            doc.drawContents(p, QRectF(0, 0, img.width(), img.height()))
            p.end()
            self.preview_lbl.setPixmap(QPixmap.fromImage(img))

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
            gen = QSvgGenerator()
            gen.setFileName(path)
            px_w, px_h = int(w_mm / 25.4 * 96), int(h_mm / 25.4 * 96)
            gen.setSize(QSize(px_w, px_h))
            gen.setViewBox(QRectF(0, 0, px_w, px_h))
            p = QPainter(gen)
            self.render_plot_page(p, QRectF(0, 0, px_w, px_h), self.preview_page, dpi=96.0)
            p.end()
            QMessageBox.information(self, "SVG Exported", f"Saved vector SVG (page {self.preview_page + 1}) to:\n{path}")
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

    def build_genotype_matrix(self) -> Tuple[List[str], List[List[str]]]:
        """Build headers and rows according to Table & Files configuration."""
        items = self.active_samples_and_labels()
        lbl_map = {r["sample_id"]: lbl for r, lbl in items}
        sids = [r["sample_id"] for r, _ in items]
        ploidy = self.tbl_ploidy_sb.value()
        miss = "" if self.tbl_missing_cb.currentIndex() == 0 else self.tbl_missing_cb.currentText()
        wide = self.tbl_shape_cb.currentIndex() == 1

        calls_by_sid: Dict[int, Dict[str, dict]] = {sid: {} for sid in sids}
        markers_order = []
        for r in self.ar.project_calls(self.pid):
            sid = r["sample_id"]
            if sid not in calls_by_sid:
                continue
            d = dict(r)
            d.update(json.loads(r["call_json"]))
            d["panel"] = r["panel"]
            calls_by_sid[sid][r["marker"]] = d
            if r["marker"] not in markers_order:
                markers_order.append(r["marker"])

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
                    if len(al) == 1 and ploidy >= 2:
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
                if len(al_objs) == 1 and ploidy >= 2:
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
    def build_report_html(self, embed_plots: bool = False) -> str:
        items = self.active_samples_and_labels()
        now_s = _dt.datetime.now().strftime("%Y-%m-%d %H:%M")
        title = _html.escape(self.rep_title.text().strip() or f"Analysis Report — {self.proj_name}")
        author = _html.escape(self.rep_author.text().strip())
        notes = _html.escape(self.rep_notes.toPlainText().strip()).replace("\n", "<br>")

        parts = [
            "<!DOCTYPE html><html><head><meta charset='utf-8'><style>",
            "body { font-family: -apple-system, 'Helvetica Neue', 'Segoe UI', sans-serif; color: #1D1D1F; font-size: 9.5pt; line-height: 1.4; }",
            "h1 { font-size: 16pt; margin: 0 0 4px 0; color: #1D1D1F; }",
            "h2 { font-size: 11.5pt; margin: 16px 0 6px 0; padding-bottom: 3px; border-bottom: 1px solid #C7C7CC; color: #2C2C2E; }",
            ".meta { color: #6E6E73; font-size: 8.5pt; margin-bottom: 12px; }",
            ".notes { background: #F5F5F7; border: 1px solid #D2D2D7; padding: 8px 10px; margin-bottom: 12px; }",
            "table { border-collapse: collapse; width: 100%; font-size: 8.2pt; margin-bottom: 12px; }",
            "th { background-color: #F2F2F5; color: #3A3A3C; font-weight: 600; text-align: left; padding: 4px 6px; border-bottom: 1px solid #C7C7CC; }",
            "td { padding: 3.5px 6px; border-bottom: 1px solid #EBEBEF; }",
            "</style></head><body>",
            f"<h1>{title}</h1>",
            f"<div class='meta'>Generated by FragmentMapper {__version__} &nbsp;&middot;&nbsp; {now_s}"
            + (f" &nbsp;&middot;&nbsp; Analyst: <b>{author}</b>" if author else "")
            + "</div>",
        ]
        if notes:
            parts.append(f"<div class='notes'>{notes}</div>")

        if self.sec_summary.isChecked():
            n_pass = sum(1 for r, _ in items if r.get("status") == "pass")
            calls = [c for c in self.ar.project_calls(self.pid) if c["sample_id"] in {r["sample_id"] for r, _ in items}]
            n_ed = sum(1 for c in calls if c["edited"])
            n_fl = sum(1 for c in calls if (c["gq"] or 0) < 0.75)
            parts.append("<h2>1. Project Summary</h2>")
            parts.append(
                f"<table><tr><th>Project</th><th>Samples Included</th><th>Sizing Pass</th>"
                f"<th>Total Locus Calls</th><th>Flagged Calls</th><th>Manual Edits</th></tr>"
                f"<tr><td>{_html.escape(self.proj_name)}</td><td>{len(items)}</td><td>{n_pass}/{len(items)}</td>"
                f"<td>{len(calls)}</td><td>{n_fl}</td><td>{n_ed}</td></tr></table>"
            )

        if self.sec_methods.isChecked():
            parts.append("<h2>2. Analysis Methods, Size Standards &amp; Marker Panels</h2>")
            used_methods = sorted({r.get("method") or "" for r, _ in items if r.get("method")})
            used_stds = sorted({r.get("size_standard") or "" for r, _ in items if r.get("size_standard")})
            used_panels = sorted({r.get("panel") or "" for r, _ in items if r.get("panel")})

            methods_db = self.ar.methods()
            for mname in used_methods:
                m = methods_db.get(mname)
                if m:
                    parts.append(
                        f"<p><b>Method — {_html.escape(m.name)}:</b> Sizing: <code>{m.sizing_method}</code>, "
                        f"Ploidy: {m.ploidy}, Baseline window: {m.baseline_window} scans, Smoothing: {m.smoothing}, "
                        f"Stutter filter: {'On' if m.stutter_filter else 'Off'} (default {m.stutter_default:.2f}), "
                        f"Min het ratio: {m.min_het_ratio:.2f}, Pull-up ratio: {m.pullup_ratio:.2f}.</p>"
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
                        f"<td>{mk.stutter_ratio:.2f}</td><td>{len(mk.bins)}</td></tr>"
                        for mk in p.markers
                    )
                    parts.append(
                        f"<p><b>Panel — {_html.escape(p.name)}</b> (Kit: {_html.escape(p.kit or '—')})</p>"
                        "<table><tr><th>Marker</th><th>Dye</th><th>Range</th><th>Repeat</th>"
                        f"<th>Stutter</th><th>Bins</th></tr>{mrows}</table>"
                    )

        if self.sec_samples.isChecked():
            parts.append("<h2>3. Sample Inventory &amp; Sizing Quality</h2>")
            srows = []
            for r, lbl in items:
                sz = json.loads(r["sizing_json"]) if r.get("sizing_json") else None
                sq = f"{sz['sq']:.2f}" if sz else "—"
                n_m = str(len(sz["ladder_scans"])) if sz else "—"
                srows.append(
                    f"<tr><td><b>{_html.escape(lbl)}</b></td><td>{_html.escape(r['file_name'])}</td>"
                    f"<td>{_html.escape(r.get('sample_type') or '')}</td><td>{_html.escape(r.get('panel') or '')}</td>"
                    f"<td>{_html.escape(r.get('size_standard') or '')}</td><td>{n_m}</td><td>{sq}</td>"
                    f"<td>{_html.escape((r.get('status') or '').capitalize())}</td></tr>"
                )
            parts.append(
                "<table><tr><th>Label</th><th>File</th><th>Type</th><th>Panel</th>"
                f"<th>Size Standard</th><th>Matched</th><th>SQ</th><th>Status</th></tr>{''.join(srows)}</table>"
            )

        if self.sec_genotypes.isChecked():
            parts.append("<h2>4. Genotype Table</h2>")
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
                parts.append("<h2>5. Manual Scoring Audit Trail</h2>")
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
            for c in (self.sec_summary, self.sec_methods, self.sec_samples, self.sec_genotypes, self.sec_audit)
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

    def print_preview(self):
        printer = self._configure_printer()
        dlg = QPrintPreviewDialog(printer, self)
        dlg.resize(1020, 780)
        dlg.paintRequested.connect(lambda pr: self._render_report_to_paged_device(pr, float(pr.resolution())))
        dlg.exec()

    def print_direct(self):
        printer = self._configure_printer()
        dlg = QPrintDialog(printer, self)
        if dlg.exec() == QDialog.Accepted:
            self._render_report_to_paged_device(printer, float(printer.resolution()))
