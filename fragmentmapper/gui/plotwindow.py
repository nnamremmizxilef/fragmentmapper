"""High-performance electropherogram viewer, split-dye display, and in-plot bin/marker/allele editor."""
from __future__ import annotations

import copy
import json
import time
from collections import OrderedDict
from typing import Dict, List, Optional, Tuple

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QPointF, QRectF, Qt, QTimer, Signal
from PySide6.QtGui import QAction, QColor, QIntValidator, QKeySequence, QPen, QUndoCommand, QUndoStack
from PySide6.QtWidgets import (
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFormLayout,
    QFrame,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMainWindow,
    QMenu,
    QPushButton,
    QScrollArea,
    QSplitter,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..core.analysis import AlleleCall, MarkerCall, call_marker
from ..core.archive import Archive
from ..core.panels import DYE_COLOURS, DYE_HEX, Bin, Marker, Panel
from ..core.project import ProjectAnalyser, std_channel
from .common import app_icon, dye_qcolor, icon, status_icon
from .theme import plot_font, style_clean_plot
from .viewbox import SmartPlotViewBox

LABEL_MODES = ["Allele", "Allele + size", "Allele + size + height", "Hidden"]
# Distinct sample palette intentionally separate from capillary dye colours (Blue/Green/Yellow/Red/Orange)
OVERLAY_COLOURS = [
    "#1D1D1F",  # Deep graphite
    "#5B21B6",  # Deep violet
    "#0F766E",  # Dark teal
    "#9D174D",  # Plum magenta
    "#78350F",  # Espresso bronze
    "#475569",  # Slate steel
    "#86198F",  # Deep orchid
    "#3F6212",  # Dark olive
]
# Subtle channel-tinted plot backgrounds for Split Dyes + Overlay Samples panes
DYE_BG_TINT = {
    "blue": "#EEF5FF",
    "green": "#EEF9F2",
    "yellow": "#FBF8E8",
    "red": "#FDF0F0",
    "orange": "#FFF4EB",
    "purple": "#F5F0FE",
}


# ---------------------------------------------------------------- undo
class EditCallCommand(QUndoCommand):
    def __init__(
        self,
        win: "PlotWindow",
        sid: int,
        panel: str,
        old: Optional[MarkerCall],
        new: MarkerCall,
        text: str,
    ):
        super().__init__(f"{text} ({new.marker})")
        self.ar, self.pid = win.ar, win.pid
        self.win, self.sid, self.panel = win, sid, panel
        self.old, self.new, self.action = copy.deepcopy(old), copy.deepcopy(new), text

    def _notify(self):
        try:
            self.win.call_edited(self.sid)
        except RuntimeError:
            pass

    def redo(self):
        self.ar.edit_call(self.pid, self.sid, self.panel, copy.deepcopy(self.new), self.action)
        self._notify()

    def undo(self):
        self.ar.restore_call(
            self.pid, self.sid, self.panel, copy.deepcopy(self.old), self.new.marker, "undo " + self.action
        )
        self._notify()


class EditPanelCommand(QUndoCommand):
    """Undoable panel bin/marker boundary edit with automatic project marker re-calling."""

    def __init__(
        self,
        win: "PlotWindow",
        old_panel_json: str,
        new_panel_json: str,
        marker_name: str,
        text: str,
    ):
        super().__init__(f"{text} ({marker_name})")
        self.ar = win.ar
        self.win = win
        self.old_json = old_panel_json
        self.new_json = new_panel_json
        self.marker_name = marker_name

    def _apply(self, p_json: str):
        panel = Panel.from_json(p_json)
        self.ar.save_panel(panel)
        try:
            self.win._apply_panel_recall(panel, self.marker_name)
        except RuntimeError:
            pass

    def redo(self):
        self._apply(self.new_json)

    def undo(self):
        self._apply(self.old_json)


class BatchToggleReviewedCommand(QUndoCommand):
    """Undoable batch toggle of the Reviewed bookmark across one or more samples."""

    def __init__(self, win: "PlotWindow", changes: List[Tuple[int, bool, bool]], label: str = "mark reviewed"):
        super().__init__(label)
        self.ar, self.pid = win.ar, win.pid
        self.win = win
        self.changes = [(int(sid), bool(old_v), bool(new_v)) for sid, old_v, new_v in changes]

    def _apply(self, use_new: bool):
        for sid, old_v, new_v in self.changes:
            val = new_v if use_new else old_v
            self.ar.update_project_sample(self.pid, sid, reviewed=int(val))
            try:
                self.win._apply_reviewed_ui(sid, val)
            except RuntimeError:
                pass

    def redo(self):
        self._apply(True)

    def undo(self):
        self._apply(False)


# ------------------------------------------------------- graphics items
class OverlayRegionsItem(pg.GraphicsObject):
    """Fast batched renderer for allele bins and top marker range bars."""

    def __init__(
        self,
        bins_by_dye: Dict[int, List[Tuple[float, float, bool]]],
        markers: List[Tuple[float, float, str, int]],
    ):
        super().__init__()
        self.bins_by_dye = bins_by_dye
        self.markers = markers
        self._rect = QRectF()
        self.show_bins = True
        self.n_vis_dyes = 1

    def viewRangeChanged(self):
        vb = self.getViewBox()
        if vb is None or not hasattr(vb, "viewRange"):
            return
        (x0, x1), (y0, y1) = vb.viewRange()
        if not (np.isfinite(x0) and np.isfinite(x1) and np.isfinite(y0) and np.isfinite(y1)):
            return
        new_r = QRectF(x0, y0, max(1e-6, x1 - x0), max(1e-6, y1 - y0))
        if new_r != self._rect:
            self.prepareGeometryChange()
            self._rect = new_r
            self.update()

    def boundingRect(self):
        return self._rect

    def paint(self, p, *args):
        r = self._rect
        if r.isNull():
            return
        x_lo, x_hi = r.left(), r.right()
        span = x_hi - x_lo

        if self.show_bins and (self.n_vis_dyes <= 1 or span <= 145.0):
            solid_rects = []
            virt_rects = []
            y_top_bins = r.top() + r.height() * (0.82 if self.markers else 1.0)
            bh = max(0.0, y_top_bins - r.top())
            for blist in self.bins_by_dye.values():
                for b0, b1, virt in blist:
                    if b1 < x_lo or b0 > x_hi:
                        continue
                    rc = QRectF(b0, r.top(), b1 - b0, bh)
                    (virt_rects if virt else solid_rects).append(rc)
            if solid_rects:
                p.setPen(QPen(QColor(190, 195, 204, 110), 0))
                p.setBrush(QColor(226, 229, 235, 110))
                p.drawRects(solid_rects)
            if virt_rects:
                p.setPen(Qt.NoPen)
                p.setBrush(QColor(232, 235, 240, 65))
                p.drawRects(virt_rects)

        if self.markers:
            top = r.top() + r.height()
            row_h = 0.048 * r.height()
            for m0, m1, col, rank in self.markers:
                if m1 < x_lo or m0 > x_hi:
                    continue
                y_bar = top - (rank + 1) * row_h * 1.12
                fill = QColor(col)
                fill.setAlpha(26)
                p.setPen(Qt.NoPen)
                p.setBrush(fill)
                p.drawRect(QRectF(m0, y_bar, m1 - m0, row_h))
                accent = QColor(col)
                accent.setAlpha(195)
                p.setPen(QPen(accent, 0))
                p.drawLine(QPointF(m0, y_bar + row_h), QPointF(m1, y_bar + row_h))


class CachedSampleData:
    """Pre-sliced float64 arrays cached per sample to avoid per-frame allocations."""

    def __init__(self, ana):
        self.ana = ana
        n = ana.signal.shape[1]
        self.x_scan = np.arange(n, dtype=np.float64)
        self.y_scan = [np.asarray(ana.signal[d], dtype=np.float64) for d in range(ana.signal.shape[0])]
        if ana.sizing.ok:
            ok = np.isfinite(ana.sizes)
            xb = np.asarray(ana.sizes[ok], dtype=np.float64)
            order = np.argsort(xb)
            self.x_bp = xb[order]
            self.y_bp = [np.asarray(ana.signal[d][ok], dtype=np.float64)[order] for d in range(ana.signal.shape[0])]
        else:
            self.x_bp = np.zeros(0, dtype=np.float64)
            self.y_bp = [np.zeros(0, dtype=np.float64) for _ in range(ana.signal.shape[0])]


class Pane:
    """One stacked trace pane in the plot window (a single sample, one dye of a sample, or overlaid samples in one dye)."""

    def __init__(
        self,
        row: dict,
        forced_dye: Optional[int] = None,
        overlay_rows: Optional[List[dict]] = None,
    ):
        self.row = row
        self.sid = row["sample_id"]
        self.forced_dye = forced_dye  # set when Split Dyes mode is active
        self.overlay_rows: List[dict] = list(overlay_rows) if overlay_rows else []
        self.overlay_cached: List[Tuple[dict, Optional[CachedSampleData]]] = []
        self.plot: Optional[pg.PlotItem] = None
        self.cached: Optional[CachedSampleData] = None
        self.calls: Dict[str, MarkerCall] = {}
        self.labels: List = []
        self.curves: List[pg.PlotDataItem] = []
        self.overlay: Optional[OverlayRegionsItem] = None
        self.marker_texts: List[pg.TextItem] = []
        self.edit_regions: List[pg.LinearRegionItem] = []

    @property
    def is_overlay(self) -> bool:
        return len(self.overlay_rows) > 1

    @property
    def ana(self):
        return self.cached.ana if self.cached else None


class PlotWindow(QMainWindow):
    callsChanged = Signal(int)
    openSizeMatch = Signal(list)
    sampleReviewedChanged = Signal(int, bool)
    panelEdited = Signal()

    def __init__(
        self,
        archive: Archive,
        analyser: ProjectAnalyser,
        pid: int,
        rows: List[dict],
        undo: QUndoStack,
        marker: Optional[str] = None,
        parent=None,
    ):
        super().__init__(parent)
        self.ar, self.an, self.pid = archive, analyser, pid
        self.all_rows = [dict(r) for r in rows]
        self.checked_sids = {r["sample_id"] for r in self.all_rows}
        self.undo = undo
        self.page = 0
        self.cache: "OrderedDict[int, CachedSampleData]" = OrderedDict()
        self.panes: List[Pane] = []
        self.selected = None
        self.last_active_sid: Optional[int] = self.all_rows[0]["sample_id"] if self.all_rows else None
        self._fitting_y = False
        self._last_hover_t = 0.0

        self._y_timer = QTimer(self)
        self._y_timer.setSingleShot(True)
        self._y_timer.setInterval(30)
        self._y_timer.timeout.connect(self._fit_all_y_with_headroom)

        self._check_timer = QTimer(self)
        self._check_timer.setSingleShot(True)
        self._check_timer.setInterval(25)
        self._check_timer.timeout.connect(lambda: self.show_page(0, preserve_x=True))

        self.an.reload_library()
        self.setWindowTitle(f"Samples Plot — {len(rows)} sample(s)")
        self.setWindowIcon(app_icon())
        self.resize(1520, 880)
        self._build_ui()

        if marker:
            self.marker_cb.blockSignals(True)
            self.marker_cb.setCurrentText(marker)
            self.marker_cb.blockSignals(False)
            self.show_page(0)
            self.zoom_marker(marker)
        else:
            self.show_page(0)
            self.zoom_genotyping_region()

    @property
    def rows(self) -> List[dict]:
        return [r for r in self.all_rows if r["sample_id"] in self.checked_sids]

    def pane_Visible_dyes(self, pane: Pane) -> List[int]:
        if pane.forced_dye is not None:
            return [pane.forced_dye]
        return self.visible_dyes()

    # ------------------------------------------------------------- ui
    def _build_ui(self):
        tb = QToolBar("Plot")
        tb.setMovable(False)
        tb.setIconSize(pg.QtCore.QSize(15, 15))
        tb.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.addToolBar(tb)

        lbl_dye = QLabel("Channels:")
        lbl_dye.setStyleSheet("color:#515154; font-weight:600; padding-right:2px;")
        tb.addWidget(lbl_dye)

        self.dye_btns = []
        n_dyes = max((r.get("n_dyes") or 5) for r in self.all_rows) if self.all_rows else 5
        for i in range(n_dyes):
            b = QToolButton()
            b.setText(DYE_COLOURS[i][0].upper())
            b.setCheckable(True)
            b.setChecked(i != self._std_dye_index(n_dyes))
            b.setToolTip(f"Toggle {DYE_COLOURS[i]} channel")
            col = DYE_HEX[DYE_COLOURS[i]]
            b.setStyleSheet(
                f"QToolButton {{ color: #FFFFFF; background-color: {col}; font-weight: 700; "
                f"min-width: 22px; padding: 3px 5px; border-radius: 4px; border: 1px solid {col}; }}"
                f"QToolButton:!checked {{ background-color: #EAEAEE; color: #8E8E93; border: 1px solid #C7C7CC; }}"
            )
            b.toggled.connect(lambda _=None: self._on_dye_toggled())
            tb.addWidget(b)
            self.dye_btns.append(b)

        self.split_dyes_chk = QCheckBox("Split Dyes")
        self.split_dyes_chk.setToolTip(
            "Expand each sample into separate single-colour sub-panes (Blue, Green, Yellow, Red, Orange)"
        )
        self.split_dyes_chk.toggled.connect(self._on_split_dyes_toggled)
        tb.addWidget(self.split_dyes_chk)

        self.overlay_samples_chk = QCheckBox("Overlay Samples")
        self.overlay_samples_chk.setToolTip(
            "When Split Dyes is active, overlay all samples on the current page in one pane per dye channel"
        )
        self.overlay_samples_chk.setEnabled(False)
        self.overlay_samples_chk.toggled.connect(self._on_overlay_samples_toggled)
        tb.addWidget(self.overlay_samples_chk)

        tb.addSeparator()
        tb.addWidget(QLabel("Samples/Page:"))
        self.pp_cb = QComboBox()
        self.pp_cb.setEditable(True)
        self.pp_cb.setInsertPolicy(QComboBox.NoInsert)
        self.pp_cb.setFixedWidth(66)
        self.pp_cb.addItems(["1", "2", "4", "6", "8", "12", "16"])
        self.pp_cb.setValidator(QIntValidator(1, 16, self))
        self.pp_cb.setCurrentText("4" if len(self.all_rows) > 1 else "1")
        self.pp_cb.setToolTip("Choose from the dropdown or type any number from 1 to 16")
        self.pp_cb.activated.connect(lambda _: self._on_per_page_changed())
        self.pp_cb.lineEdit().editingFinished.connect(self._on_per_page_changed)
        tb.addWidget(self.pp_cb)

        tb.addWidget(QLabel("Marker:"))
        self.marker_cb = QComboBox()
        self.marker_cb.addItem("(Genotyping Region)")
        self.marker_cb.addItem("(Full Trace)")
        names = []
        for r in self.all_rows:
            p = self.an._panels.get(r.get("panel") or "")
            if p:
                names += [m.name for m in p.markers if m.name not in names]
        self.marker_cb.addItems(names)
        self.marker_cb.currentTextChanged.connect(self.zoom_marker)
        tb.addWidget(self.marker_cb)

        tb.addSeparator()
        a_reg = QAction(icon("region"), "Genotyping Region", self)
        a_reg.setShortcut("Ctrl+G")
        a_reg.setToolTip("Zoom X axis to the active panel's genotyping marker range (Ctrl+G)")
        a_reg.triggered.connect(self.zoom_genotyping_region)
        tb.addAction(a_reg)

        a_full = QAction("Full Trace", self)
        a_full.setShortcut("Ctrl+0")
        a_full.triggered.connect(self.zoom_full_trace)
        tb.addAction(a_full)

        a_reset = QAction("Default Layout", self)
        a_reset.setShortcut("Ctrl+Shift+0")
        a_reset.setToolTip(
            "Restore default dye channels, sample selection, overlays, Split Dyes off, and Genotyping Region zoom (Ctrl+Shift+0)"
        )
        a_reset.triggered.connect(self.reset_default_layout)
        tb.addAction(a_reset)

        tb.addSeparator()
        for text, key, fn in (
            ("◀ Prev", QKeySequence.MoveToPreviousPage, lambda: self.show_page(self.page - 1, preserve_x=True)),
            ("Next ▶", QKeySequence.MoveToNextPage, lambda: self.show_page(self.page + 1, preserve_x=True)),
        ):
            a = QAction(text, self)
            a.setShortcut(key)
            a.triggered.connect(fn)
            tb.addAction(a)

        # Second compact toolbar row for overlays, interactive bin/marker editing, Auto Y, pan/zoom, undo/redo, review & export
        self.addToolBarBreak()
        tb2 = QToolBar("Overlays & Editing")
        tb2.setMovable(False)
        tb2.setIconSize(pg.QtCore.QSize(15, 15))
        tb2.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.addToolBar(tb2)

        self.bins_chk = QCheckBox("Bins")
        self.bins_chk.setChecked(True)
        self.bins_chk.toggled.connect(self._toggle_bins)
        tb2.addWidget(self.bins_chk)

        self.marker_bp_chk = QCheckBox("Marker bp")
        self.marker_bp_chk.setToolTip("Show min–max bp boundaries inside marker header bars")
        self.marker_bp_chk.toggled.connect(self._refresh_marker_header_texts)
        tb2.addWidget(self.marker_bp_chk)

        self.edit_bins_btn = QToolButton()
        self.edit_bins_btn.setText("Edit Bins/Markers")
        self.edit_bins_btn.setCheckable(True)
        self.edit_bins_btn.setToolTip(
            "Interactive mode: drag marker boundaries or bin edges directly on the top trace to resize them"
        )
        self.edit_bins_btn.toggled.connect(lambda _: self.show_page(self.page, preserve_x=True))
        tb2.addWidget(self.edit_bins_btn)

        tb2.addSeparator()
        self.act_autoy = QAction("Auto Y", self)
        self.act_autoy.setShortcut("Ctrl+Shift+Y")
        self.act_autoy.setToolTip("Fit the Y-axis (RFU) on all visible panes to the peaks inside the current X window (Ctrl+Shift+Y)")
        self.act_autoy.triggered.connect(self.auto_fit_y)
        tb2.addAction(self.act_autoy)

        tb2.addWidget(QLabel("Labels:"))
        self.label_cb = QComboBox()
        self.label_cb.addItems(LABEL_MODES)
        self.label_cb.currentIndexChanged.connect(lambda _: (self.auto_fit_y(), [self.draw_labels(p) for p in self.panes]))
        tb2.addWidget(self.label_cb)

        tb2.addSeparator()
        self.drag_mode_group = QButtonGroup(self)
        self.drag_mode_group.setExclusive(True)
        self.zoom_btn = QToolButton()
        self.zoom_btn.setText("Zoom Box")
        self.zoom_btn.setCheckable(True)
        self.zoom_btn.setChecked(True)
        self.zoom_btn.setToolTip("Left-drag draws a blue zoom box (Alt+Drag still pans horizontally)")
        self.pan_btn = QToolButton()
        self.pan_btn.setText("Pan")
        self.pan_btn.setCheckable(True)
        self.pan_btn.setToolTip("Left-drag pans left/right along X (Shift+Drag still draws a zoom box)")
        self.drag_mode_group.addButton(self.zoom_btn, 0)
        self.drag_mode_group.addButton(self.pan_btn, 1)
        self.pan_btn.toggled.connect(self._toggle_mouse_mode)
        tb2.addWidget(self.zoom_btn)
        tb2.addWidget(self.pan_btn)

        for text, key, step in (("Prev Marker", Qt.Key_Left, -1), ("Next Marker", Qt.Key_Right, 1)):
            a = QAction(text, self)
            a.setShortcut(QKeySequence(key))
            a.triggered.connect(lambda _=None, s=step: self.step_marker(s))
            self.addAction(a)

        # Shift+Left / Shift+Right pans the zoomed window horizontally
        for text, key, frac in (("Pan Left", "Shift+Left", -0.25), ("Pan Right", "Shift+Right", 0.25)):
            a = QAction(text, self)
            a.setShortcut(QKeySequence(key))
            a.triggered.connect(lambda _=None, f=frac: self.pan_horizontal(f))
            self.addAction(a)

        tb2.addSeparator()
        self.act_undo = QAction("Undo", self)
        self.act_redo = QAction("Redo", self)
        self.act_undo.triggered.connect(self.undo.undo)
        self.act_redo.triggered.connect(self.undo.redo)
        if self.parent() is None:
            # Standalone window without MainWindow menu bar owns shortcuts directly
            self.act_undo.setShortcut(QKeySequence.Undo)
            self.act_redo.setShortcuts([QKeySequence.Redo, QKeySequence("Ctrl+Y")])
        self._sync_undo_actions()
        self.undo.canUndoChanged.connect(lambda *_: self._sync_undo_actions())
        self.undo.canRedoChanged.connect(lambda *_: self._sync_undo_actions())
        self.undo.undoTextChanged.connect(lambda *_: self._sync_undo_actions())
        self.undo.redoTextChanged.connect(lambda *_: self._sync_undo_actions())
        tb2.addAction(self.act_undo)
        tb2.addAction(self.act_redo)

        tb2.addSeparator()
        a_rev = QAction("✓ Mark Reviewed", self)
        a_rev.setShortcut("Ctrl+Shift+R")
        a_rev.setToolTip(
            "Mark/unmark all checked samples in the left list as Reviewed (synced with Samples table, Ctrl+Shift+R)"
        )
        a_rev.triggered.connect(self.toggle_checked_reviewed)
        tb2.addAction(a_rev)

        a_exp = QAction(icon("export"), "Export Plots...", self)
        a_exp.setShortcut("Ctrl+P")
        a_exp.triggered.connect(self.export_plots_dialog)
        tb2.addAction(a_exp)

        d = QAction("Delete Allele", self)
        d.setShortcuts([QKeySequence.Delete, QKeySequence(Qt.Key_Backspace)])
        d.triggered.connect(self.delete_selected)
        self.addAction(d)

        # Left sidebar: Checkable samples + Reviewed status + Unreviewed filter
        split = QSplitter(Qt.Horizontal)
        sidebar = QWidget()
        sidebar.setObjectName("SidebarPanel")
        sidebar.setMinimumWidth(250)
        sidebar.setMaximumWidth(320)
        sl = QVBoxLayout(sidebar)
        sl.setContentsMargins(10, 10, 10, 10)
        sl.setSpacing(6)

        hdr = QLabel("SAMPLES IN PLOT")
        hdr.setObjectName("SidebarTitle")
        sl.addWidget(hdr)

        self.sample_filter = QLineEdit()
        self.sample_filter.setPlaceholderText("Filter samples...")
        self.sample_filter.setClearButtonEnabled(True)
        self.sample_filter.textChanged.connect(self._filter_sample_list)
        sl.addWidget(self.sample_filter)

        chk_bar = QHBoxLayout()
        chk_bar.setSpacing(3)
        for lbl, mode in (("All", "all"), ("None", "none"), ("Flagged", "flagged"), ("Unreviewed", "unreviewed")):
            b = QPushButton(lbl)
            b.setStyleSheet("padding: 2px 6px; font-size: 10.5px;")
            b.clicked.connect(lambda _=False, m=mode: self._batch_check_samples(m))
            chk_bar.addWidget(b)
        chk_bar.addStretch()
        self.chk_count_lbl = QLabel()
        self.chk_count_lbl.setStyleSheet("color: #6E6E73; font-size: 11px;")
        chk_bar.addWidget(self.chk_count_lbl)
        sl.addLayout(chk_bar)

        self.list = QListWidget()
        self.list.setObjectName("SidebarList")
        self._populate_sample_list()
        self.list.itemChanged.connect(self._on_sample_item_changed)
        self.list.itemClicked.connect(self._on_sample_clicked)
        sl.addWidget(self.list, 1)

        self.glw = pg.GraphicsLayoutWidget()
        self.glw.setBackground("#FFFFFF")
        self.glw.ci.layout.setSpacing(5)
        self.glw.ci.layout.setContentsMargins(8, 8, 12, 8)
        self.glw.scene().sigMouseClicked.connect(self._clicked)
        self.glw.scene().sigMouseMoved.connect(self._moved)

        self.plot_scroll = QScrollArea()
        self.plot_scroll.setWidgetResizable(True)
        self.plot_scroll.setFrameShape(QFrame.NoFrame)
        self.plot_scroll.setWidget(self.glw)

        split.addWidget(sidebar)
        split.addWidget(self.plot_scroll)
        split.setStretchFactor(1, 1)
        self.setCentralWidget(split)
        self.status = self.statusBar()
        self.status.showMessage(
            "Drag box zooms · Wheel zooms X (Shift+Wheel scales Y) · Alt+Drag pans · Click Auto Y to refit Y · Right-click to edit alleles, bins, or markers."
        )

    def _sync_undo_actions(self):
        try:
            self.act_undo.setEnabled(self.undo.canUndo())
            self.act_redo.setEnabled(self.undo.canRedo())
            ut = self.undo.undoText()
            rt = self.undo.redoText()
            self.act_undo.setToolTip(f"Undo: {ut} (Ctrl+Z)" if ut else "Nothing to undo (Ctrl+Z)")
            self.act_redo.setToolTip(f"Redo: {rt} (Ctrl+Y / Shift+Cmd+Z)" if rt else "Nothing to redo")
        except RuntimeError:
            pass

    def _sample_item_text(self, r: dict) -> str:
        mark = "✓ " if r.get("reviewed") else ""
        sub = f" · {r['sample_name']}" if r.get("sample_name") else ""
        return f"{mark}{r['file_name']}{sub}"

    def _populate_sample_list(self):
        self.list.blockSignals(True)
        self.list.clear()
        for r in self.all_rows:
            sid = r["sample_id"]
            it = QListWidgetItem(self._sample_item_text(r))
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable | Qt.ItemIsEnabled | Qt.ItemIsSelectable)
            it.setCheckState(Qt.Checked if sid in self.checked_sids else Qt.Unchecked)
            it.setIcon(status_icon(r.get("status") or "new"))
            it.setData(Qt.UserRole, sid)
            self.list.addItem(it)
        self.list.blockSignals(False)
        self._update_checked_count()

    def _refresh_sample_list_labels(self):
        by_sid = {r["sample_id"]: r for r in self.all_rows}
        self.list.blockSignals(True)
        for i in range(self.list.count()):
            it = self.list.item(i)
            r = by_sid.get(it.data(Qt.UserRole))
            if r:
                it.setText(self._sample_item_text(r))
        self.list.blockSignals(False)

    def _filter_sample_list(self, text: str):
        q = text.strip().lower()
        for i in range(self.list.count()):
            it = self.list.item(i)
            it.setHidden(bool(q) and q not in it.text().lower())

    def _batch_check_samples(self, mode: str):
        flagged_sids = set()
        if mode == "flagged":
            for r in self.ar.con.execute(
                "SELECT DISTINCT sample_id FROM calls WHERE project_id=? AND gq < 0.75", (self.pid,)
            ):
                flagged_sids.add(r[0])
            for r in self.all_rows:
                if (r.get("status") or "new") != "pass":
                    flagged_sids.add(r["sample_id"])
        unrev_sids = {r["sample_id"] for r in self.all_rows if not r.get("reviewed")}

        self.list.blockSignals(True)
        self.checked_sids.clear()
        for i in range(self.list.count()):
            it = self.list.item(i)
            sid = it.data(Qt.UserRole)
            if it.isHidden() and mode not in ("all", "unreviewed"):
                if it.checkState() == Qt.Checked:
                    self.checked_sids.add(sid)
                continue
            chk = (
                True
                if mode == "all"
                else False
                if mode == "none"
                else (sid in flagged_sids if mode == "flagged" else sid in unrev_sids)
            )
            it.setCheckState(Qt.Checked if chk else Qt.Unchecked)
            if chk:
                self.checked_sids.add(sid)
        self.list.blockSignals(False)
        self._update_checked_count()
        self._check_timer.start()

    def _on_sample_item_changed(self, item: QListWidgetItem):
        sid = item.data(Qt.UserRole)
        if item.checkState() == Qt.Checked:
            self.checked_sids.add(sid)
        else:
            self.checked_sids.discard(sid)
        self._update_checked_count()
        self._check_timer.start()

    def _on_sample_clicked(self, item: QListWidgetItem):
        sid = item.data(Qt.UserRole)
        self.last_active_sid = sid
        active = self.rows
        idx = next((i for i, r in enumerate(active) if r["sample_id"] == sid), None)
        if idx is not None:
            target_page = idx // self.per_page()
            if target_page != self.page or self.overlay_samples_chk.isChecked():
                self.show_page(target_page, preserve_x=True)

    def _update_checked_count(self):
        n_rev = sum(1 for r in self.all_rows if r.get("reviewed"))
        self.chk_count_lbl.setText(f"{len(self.checked_sids)}/{len(self.all_rows)} ({n_rev} ✓)")

    def _on_split_dyes_toggled(self, checked: bool):
        self.overlay_samples_chk.setEnabled(checked)
        if not checked and self.overlay_samples_chk.isChecked():
            self.overlay_samples_chk.blockSignals(True)
            self.overlay_samples_chk.setChecked(False)
            self.overlay_samples_chk.blockSignals(False)
        self.show_page(self.page, preserve_x=True)

    def _on_overlay_samples_toggled(self, checked: bool):
        if checked and not self.split_dyes_chk.isChecked():
            self.split_dyes_chk.blockSignals(True)
            self.split_dyes_chk.setChecked(True)
            self.split_dyes_chk.blockSignals(False)
            self.overlay_samples_chk.setEnabled(True)
        self.show_page(self.page, preserve_x=True)

    def _on_per_page_changed(self):
        val = self.per_page()
        txt = str(val)
        if self.pp_cb.currentText() != txt:
            self.pp_cb.blockSignals(True)
            self.pp_cb.setCurrentText(txt)
            self.pp_cb.blockSignals(False)
        self.show_page(0, preserve_x=True)

    def toggle_checked_reviewed(self):
        """Toggle Reviewed bookmark across ALL checked samples in the left list (undoable)."""
        targets = [r for r in self.all_rows if r["sample_id"] in self.checked_sids]
        if not targets:
            if self.last_active_sid is not None:
                self.set_sample_reviewed(self.last_active_sid, None)
            return
        # If any checked sample is unreviewed, mark all checked as Reviewed; otherwise unmark all
        any_unrev = any(not bool(r.get("reviewed")) for r in targets)
        new_val = any_unrev
        changes = [
            (r["sample_id"], bool(r.get("reviewed")), new_val)
            for r in targets
            if bool(r.get("reviewed")) != new_val
        ]
        if not changes:
            return
        verb = "mark reviewed" if new_val else "unmark reviewed"
        self.undo.push(BatchToggleReviewedCommand(self, changes, f"{verb} ({len(changes)} samples)"))
        self.status.showMessage(
            f"{'Marked' if new_val else 'Unmarked'} {len(changes)} checked sample(s) as Reviewed.", 5000
        )

    def toggle_active_reviewed(self):
        self.toggle_checked_reviewed()

    def set_sample_reviewed(self, sid: int, state: Optional[bool] = None):
        target = next((r for r in self.all_rows if r["sample_id"] == sid), None)
        if target is None:
            return
        old_val = bool(target.get("reviewed"))
        new_val = (not old_val) if state is None else bool(state)
        if new_val == old_val:
            return
        verb = "mark reviewed" if new_val else "unmark reviewed"
        self.undo.push(BatchToggleReviewedCommand(self, [(sid, old_val, new_val)], verb))

    def _apply_reviewed_ui(self, sid: int, new_val: bool):
        target = next((r for r in self.all_rows if r["sample_id"] == sid), None)
        if target is not None:
            target["reviewed"] = int(new_val)
        self._refresh_sample_list_labels()
        self._update_checked_count()
        for pn in self.panes:
            if pn.sid == sid:
                pn.row["reviewed"] = int(new_val)
                self._update_pane_title(pn)
        self.sampleReviewedChanged.emit(sid, new_val)

    def reset_default_layout(self):
        """Restore default channels, overlays, sample checks, and Genotyping Region zoom."""
        self.sample_filter.blockSignals(True)
        self.sample_filter.clear()
        self.sample_filter.blockSignals(False)
        self._filter_sample_list("")

        self.list.blockSignals(True)
        self.checked_sids = {r["sample_id"] for r in self.all_rows}
        for i in range(self.list.count()):
            self.list.item(i).setCheckState(Qt.Checked)
        self.list.blockSignals(False)
        self._update_checked_count()

        self.split_dyes_chk.blockSignals(True)
        self.split_dyes_chk.setChecked(False)
        self.split_dyes_chk.blockSignals(False)

        self.overlay_samples_chk.blockSignals(True)
        self.overlay_samples_chk.setChecked(False)
        self.overlay_samples_chk.setEnabled(False)
        self.overlay_samples_chk.blockSignals(False)

        self.edit_bins_btn.blockSignals(True)
        self.edit_bins_btn.setChecked(False)
        self.edit_bins_btn.blockSignals(False)

        self.bins_chk.blockSignals(True)
        self.bins_chk.setChecked(True)
        self.bins_chk.blockSignals(False)

        self.marker_bp_chk.blockSignals(True)
        self.marker_bp_chk.setChecked(False)
        self.marker_bp_chk.blockSignals(False)

        self.zoom_btn.blockSignals(True)
        self.pan_btn.blockSignals(True)
        self.zoom_btn.setChecked(True)
        self.pan_btn.setChecked(False)
        self.zoom_btn.blockSignals(False)
        self.pan_btn.blockSignals(False)

        self.label_cb.blockSignals(True)
        self.label_cb.setCurrentIndex(0)
        self.label_cb.blockSignals(False)

        self.pp_cb.blockSignals(True)
        self.pp_cb.setCurrentText("4" if len(self.all_rows) > 1 else "1")
        self.pp_cb.blockSignals(False)

        n_dyes = len(self.dye_btns)
        std_idx = self._std_dye_index(n_dyes)
        for i, b in enumerate(self.dye_btns):
            b.blockSignals(True)
            b.setChecked(i != std_idx)
            b.blockSignals(False)

        self.marker_cb.blockSignals(True)
        self.marker_cb.setCurrentIndex(0)
        self.marker_cb.blockSignals(False)

        self.show_page(0, preserve_x=False)
        self.zoom_genotyping_region()
        self.status.showMessage("Restored default plot layout.", 4000)

    def pan_horizontal(self, frac: float):
        if not self.panes or self.panes[0].plot is None:
            return
        (x0, x1), _ = self.panes[0].plot.vb.viewRange()
        dx = (x1 - x0) * frac
        self.panes[0].plot.setXRange(x0 + dx, x1 + dx, padding=0)

    def _toggle_mouse_mode(self, pan: bool):
        mode = pg.ViewBox.PanMode if pan else pg.ViewBox.RectMode
        cursor = Qt.OpenHandCursor if pan else Qt.CrossCursor
        for pn in self.panes:
            if pn.plot is not None:
                pn.plot.vb.setMouseMode(mode)
                pn.plot.vb.setCursor(cursor)
        self.status.showMessage(
            "Pan mode active: Left-drag slides left/right (Shift+Drag draws a zoom box)."
            if pan
            else "Zoom Box mode active: Left-drag draws a zoom rectangle (Alt+Drag pans left/right).",
            4000,
        )

    def _toggle_bins(self, show: bool):
        for pn in self.panes:
            if pn.overlay is not None:
                pn.overlay.show_bins = show
                pn.overlay.update()

    def _refresh_marker_header_texts(self):
        for pn in self.panes:
            self._rebuild_pane_overlays(pn)

    def _on_dye_toggled(self):
        if self.split_dyes_chk.isChecked():
            self.show_page(self.page, preserve_x=True)
            return
        for pn in self.panes:
            self._rebuild_pane_overlays(pn)
        self.redraw_curves()

    def export_plots_dialog(self):
        cur_marker = self.marker_cb.currentText() if self.marker_cb.currentIndex() >= 2 else ""
        xr = self.panes[0].plot.vb.viewRange()[0] if self.panes and self.panes[0].plot else None
        if self.parent() is not None and hasattr(self.parent(), "open_export_studio"):
            self.parent().open_export_studio(
                initial_tab=0,
                sample_rows=self.rows or self.all_rows,
                marker=cur_marker,
                x_range=xr,
                visible_dyes=self.visible_dyes(),
                panes_per_page=self.per_page(),
            )
        else:
            from .export_studio import ExportStudioDialog

            dlg = ExportStudioDialog(
                self.ar,
                self.an,
                self.pid,
                sample_rows=self.rows or self.all_rows,
                initial_tab=0,
                initial_marker=cur_marker,
                initial_x_range=xr,
                initial_dyes=self.visible_dyes(),
                initial_panes=self.per_page(),
                parent=self,
            )
            dlg.exec()

    def _std_dye_index(self, n_dyes: int) -> int:
        stds = self.an._stds or {}
        for r in self.all_rows:
            st = stds.get(r.get("size_standard") or "")
            if st:
                return std_channel(st["dye"], n_dyes)
        return n_dyes - 1 if n_dyes >= 5 else -1

    def visible_dyes(self) -> List[int]:
        return [i for i, b in enumerate(self.dye_btns) if b.isChecked()]

    def per_page(self) -> int:
        try:
            v = int(self.pp_cb.currentText().strip())
        except ValueError:
            v = 4
        return max(1, min(16, v))

    def bp_mode(self) -> bool:
        return True  # Plots sized in bp when calibrated, fallback to scan automatically

    # ------------------------------------------------------------- data
    def cached_analysis(self, row) -> Optional[CachedSampleData]:
        sid = row["sample_id"]
        if sid in self.cache:
            self.cache.move_to_end(sid)
            return self.cache[sid]
        ana = self.an.analyse(self.pid, row, reuse_sizing=True, persist=False)
        if ana is None:
            return None
        cd = CachedSampleData(ana)
        self.cache[sid] = cd
        while len(self.cache) > 96:
            self.cache.popitem(last=False)
        return cd

    def load_calls(self, pane: Pane):
        pane.calls = {}
        for r in self.ar.con.execute(
            "SELECT marker, call_json FROM calls WHERE project_id=? AND sample_id=?",
            (self.pid, pane.sid),
        ):
            pane.calls[r[0]] = MarkerCall.from_dict(json.loads(r[1]))

    def panel(self, pane: Pane) -> Optional[Panel]:
        return self.an._panels.get(pane.row.get("panel") or "")

    def genotyping_bounds(self) -> Optional[Tuple[float, float]]:
        lo, hi = np.inf, -np.inf
        for r in (self.rows or self.all_rows):
            p = self.an._panels.get(r.get("panel") or "")
            if p and p.markers:
                for m in p.markers:
                    lo = min(lo, m.min_bp)
                    hi = max(hi, m.max_bp)
        if np.isfinite(lo) and np.isfinite(hi) and hi > lo:
            pad = max(4.0, 0.03 * (hi - lo))
            return (max(0.0, lo - pad), hi + pad)
        return None

    # -------------------------------------------------------- drawing
    def _update_pane_title(self, pane: Pane):
        if pane.plot is None:
            return
        if pane.is_overlay and pane.forced_dye is not None:
            dn = DYE_COLOURS[pane.forced_dye]
            dc = DYE_HEX.get(dn, "#3A3A3C")
            legend_parts = []
            for idx_o, r_o in enumerate(pane.overlay_rows[:12]):
                c_hex = OVERLAY_COLOURS[idx_o % len(OVERLAY_COLOURS)]
                glyph = "━" if idx_o < len(OVERLAY_COLOURS) else "┄"
                short_name = r_o.get("sample_name") or r_o["file_name"]
                if len(short_name) > 18:
                    short_name = short_name[:17] + "…"
                bold_s = "font-weight:700;" if r_o["sample_id"] == pane.sid else ""
                legend_parts.append(
                    f"<span style='color:{c_hex}; font-weight:700;'>{glyph}</span> "
                    f"<span style='color:#1D1D1F; {bold_s}'>{short_name}</span>"
                )
            if len(pane.overlay_rows) > 12:
                legend_parts.append(f"<span style='color:#6E6E73;'>+{len(pane.overlay_rows) - 12} more</span>")
            title = (
                f"<span style='color:{dc}; font-weight:700;'>{dn.capitalize()} Channel</span>"
                f" <span style='color:#6E6E73;'>({len(pane.overlay_rows)} overlaid)</span>"
                f"  &nbsp;&nbsp; " + " &nbsp; ".join(legend_parts)
            )
            pane.plot.setTitle(title, size="8.4pt", justify="left")
            return

        row = pane.row
        sname = f"  ·  <span style='color:#6E6E73;'>{row['sample_name']}</span>" if row.get("sample_name") else ""
        dye_tag = ""
        if pane.forced_dye is not None:
            dn = DYE_COLOURS[pane.forced_dye]
            dc = DYE_HEX.get(dn, "#3A3A3C")
            dye_tag = f"  ·  <span style='color:{dc}; font-weight:700;'>[{dn.capitalize()}]</span>"
        rev_tag = "   <span style='color:#248A3D; font-weight:700;'>✓ Reviewed</span>" if row.get("reviewed") else ""
        title = f"<span style='color:#1D1D1F; font-weight:600;'>{row['file_name']}</span>{sname}{dye_tag}"
        if pane.ana is not None and not pane.ana.sizing.ok:
            title += "   <span style='color:#C9342B; font-weight:600;'>(Sizing failed — open Size Match Editor)</span>"
        elif pane.ana is not None and pane.forced_dye in (None, self.visible_dyes()[0] if self.visible_dyes() else None):
            sq_col = "#248A3D" if pane.ana.sizing.sq >= 0.75 else "#C98A00"
            title += f"   <span style='color:{sq_col}; font-weight:600;'>SQ {pane.ana.sizing.sq:.2f}</span>"
        title += rev_tag
        pane.plot.setTitle(title, size="8.8pt", justify="left")

    def show_page(self, page: int, preserve_x: bool = False):
        active = self.rows
        if not active:
            self.glw.clear()
            self.panes = []
            p_empty = self.glw.addPlot(row=0, col=0)
            p_empty.hideAxis("left")
            p_empty.hideAxis("bottom")
            p_empty.addItem(pg.TextItem("No samples checked. Tick one or more samples in the left panel.", color="#6E6E73"))
            self.setWindowTitle("Samples Plot — 0 samples checked")
            return

        n = self.per_page()
        n_pages = max(1, (len(active) + n - 1) // n)
        page = max(0, min(page, n_pages - 1))
        self.page = page

        xr = None
        if preserve_x and self.panes and self.panes[0].plot is not None:
            xr = self.panes[0].plot.vb.viewRange()[0]

        self.glw.clear()
        self.panes = []
        self.selected = None
        first = None
        page_rows = active[page * n : (page + 1) * n]
        pan_active = self.pan_btn.isChecked()
        mouse_mode = pg.ViewBox.PanMode if pan_active else pg.ViewBox.RectMode
        cursor = Qt.OpenHandCursor if pan_active else Qt.CrossCursor
        vis_dyes = self.visible_dyes() or [0]
        split_mode = self.split_dyes_chk.isChecked()
        overlay_mode = split_mode and self.overlay_samples_chk.isChecked() and len(page_rows) > 1

        # Build list of (primary_row, forced_dye, overlay_rows) pane specs
        specs: List[Tuple[dict, Optional[int], Optional[List[dict]]]] = []
        if overlay_mode:
            primary = next((r for r in page_rows if r["sample_id"] == self.last_active_sid), page_rows[0])
            for d in vis_dyes:
                specs.append((primary, d, page_rows))
        else:
            for row in page_rows:
                if split_mode:
                    for d in vis_dyes:
                        specs.append((row, d, None))
                else:
                    specs.append((row, None, None))

        # Give each pane >= 155 px height inside the scroll area when >4 panes are shown
        self.glw.setMinimumHeight(len(specs) * 155 if len(specs) > 4 else 0)

        for i, (row, f_dye, ov_rows) in enumerate(specs):
            pane = Pane(row, forced_dye=f_dye, overlay_rows=ov_rows)
            pane.cached = self.cached_analysis(row)
            if pane.is_overlay:
                pane.overlay_cached = [(r_o, self.cached_analysis(r_o)) for r_o in pane.overlay_rows]
            self.load_calls(pane)
            vb = SmartPlotViewBox()
            plt = self.glw.addPlot(row=i, col=0, viewBox=vb)
            plt.setMenuEnabled(False)
            is_last = i == len(specs) - 1
            bp = pane.ana is not None and pane.ana.sizing.ok
            style_clean_plot(
                plt,
                bottom_label=("Fragment Size (bp)" if bp else "Scan") if is_last else "",
                left_label="RFU",
                left_width=54,
            )
            if pane.is_overlay and f_dye is not None:
                dn = DYE_COLOURS[f_dye] if f_dye < len(DYE_COLOURS) else "blue"
                plt.getViewBox().setBackgroundColor(DYE_BG_TINT.get(dn, "#F8F8FA"))
            pane.plot = plt
            self._update_pane_title(pane)
            plt.vb.setMouseMode(mouse_mode)
            plt.vb.setCursor(cursor)
            if first is None:
                first = plt
                plt.vb.sigXRangeChanged.connect(lambda *_: self._on_x_range_changed())
            else:
                plt.setXLink(first)
            plt.vb.sigRangeChanged.connect(lambda *_, pn=pane: self._place_marker_names(pn))
            self.panes.append(pane)
            self._rebuild_pane_overlays(pane)
            self.redraw_curves(pane)
            self.draw_labels(pane)

        if self.edit_bins_btn.isChecked() and self.panes:
            self._install_interactive_bin_editors(self.panes[0])

        self.setWindowTitle(
            f"Samples Plot — Page {page + 1}/{n_pages} ({len(active)} shown of {len(self.all_rows)} samples)"
        )

        page_sids = {r["sample_id"] for r in page_rows}
        self.list.blockSignals(True)
        for k in range(self.list.count()):
            it = self.list.item(k)
            it.setSelected(it.data(Qt.UserRole) in page_sids)
        self.list.blockSignals(False)

        if first is not None:
            if xr is not None:
                first.setXRange(*xr, padding=0)
            elif self.marker_cb.currentIndex() >= 2:
                self._apply_marker_xrange(self.marker_cb.currentText())
            elif self.marker_cb.currentIndex() == 0:
                bounds = self.genotyping_bounds()
                if bounds:
                    first.setXRange(*bounds, padding=0)
        self.auto_fit_y()

    def _on_x_range_changed(self):
        for pn in self.panes:
            self._place_marker_names(pn)

    def auto_fit_y(self):
        """One-shot auto-fit of Y-axis (RFU) on all visible panes with label & marker-bar headroom."""
        if self._fitting_y or not self.panes:
            return
        self._fitting_y = True
        try:
            lbl_mode = self.label_cb.currentIndex()
            base_head = {0: 1.50, 1: 1.66, 2: 1.82, 3: 1.24}.get(lbl_mode, 1.50)
            for pane in self.panes:
                if pane.plot is None or pane.cached is None:
                    continue
                vis = self.pane_Visible_dyes(pane)
                headroom = base_head + 0.08 * min(max(len(vis) - 1, 0), 4)
                (x0, x1), _ = pane.plot.vb.viewRange()
                ymax = 0.0
                sources = [cd for _, cd in pane.overlay_cached if cd is not None] if pane.is_overlay else [pane.cached]
                for cd in sources:
                    bp_c = cd.ana.sizing.ok
                    xc = cd.x_bp if bp_c else cd.x_scan
                    ysc = cd.y_bp if bp_c else cd.y_scan
                    if len(xc) == 0:
                        continue
                    i0 = int(np.searchsorted(xc, x0, side="left"))
                    i1 = int(np.searchsorted(xc, x1, side="right"))
                    if i1 > i0:
                        for d in vis:
                            if d < len(ysc):
                                ymax = max(ymax, float(np.max(ysc[d][i0:i1])))
                if ymax <= 0:
                    ymax = 200.0
                pane.plot.vb.setYRange(-0.04 * ymax, headroom * ymax, padding=0)
                self._place_marker_names(pane)
        finally:
            self._fitting_y = False

    def _fit_all_y_with_headroom(self):
        self.auto_fit_y()

    def _rebuild_pane_overlays(self, pane: Pane):
        plt = pane.plot
        if plt is None:
            return
        if pane.overlay is not None:
            plt.removeItem(pane.overlay)
            pane.overlay = None
        for t in pane.marker_texts:
            plt.removeItem(t)
        pane.marker_texts = []

        if pane.cached is None or not pane.ana.sizing.ok:
            return
        p = self.panel(pane)
        if p:
            vis = self.pane_Visible_dyes(pane)
            bins_by_dye: Dict[int, List[Tuple[float, float, bool]]] = {}
            mk = []
            for m in p.markers:
                if m.dye_index not in vis:
                    continue
                rank = vis.index(m.dye_index)
                mk.append((m.min_bp, m.max_bp, DYE_HEX.get(m.dye, "#6E6E73"), rank))
                bins_by_dye.setdefault(m.dye_index, []).extend(
                    (b.size - b.left, b.size + b.right, b.virtual) for b in m.bins
                )
            ov = OverlayRegionsItem(bins_by_dye, mk)
            ov.show_bins = self.bins_chk.isChecked()
            ov.n_vis_dyes = len(vis)
            ov.setZValue(-10)
            plt.addItem(ov, ignoreBounds=True)
            pane.overlay = ov

            show_bp = self.marker_bp_chk.isChecked()
            mfont = plot_font(7.5, bold=True)
            for m in p.markers:
                if m.dye_index in vis:
                    txt = f"{m.name} ({m.min_bp:g}–{m.max_bp:g} bp)" if show_bp else m.name
                    t = pg.TextItem(txt, color=DYE_HEX.get(m.dye, "#3A3A3C"), anchor=(0.5, 0.0))
                    t.setFont(mfont)
                    t.setZValue(5)
                    plt.addItem(t, ignoreBounds=True)
                    t._marker_x = (m.min_bp + m.max_bp) / 2.0
                    t._marker_w = m.max_bp - m.min_bp
                    t._rank = vis.index(m.dye_index)
                    pane.marker_texts.append(t)
            self._place_marker_names(pane)

    def _place_marker_names(self, pane: Pane):
        if pane.plot is None or not pane.marker_texts:
            return
        (x0, x1), (y0, y1) = pane.plot.vb.viewRange()
        ppx = self._px_per_x(pane)
        row_step = 0.048 * 1.12 * (y1 - y0)
        for it in pane.marker_texts:
            it.setPos(it._marker_x, y1 - it._rank * row_step)
            in_view = (it._marker_x + it._marker_w * 0.5 >= x0) and (it._marker_x - it._marker_w * 0.5 <= x1)
            it.setVisible(in_view and it._marker_w * ppx >= 6.2 * len(it.textItem.toPlainText()))

    def redraw_curves(self, pane: Optional[Pane] = None):
        panes = [pane] if pane else self.panes
        for pn in panes:
            if pn.plot is None:
                continue
            for c in pn.curves:
                pn.plot.removeItem(c)
            pn.curves = []
            if pn.cached is None:
                pn.plot.addItem(pg.TextItem("Size standard / method not set for this sample", color="#C9342B"))
                continue
            if pn.is_overlay and pn.forced_dye is not None:
                d = pn.forced_dye
                for idx_o, (r_o, cd_o) in enumerate(pn.overlay_cached):
                    if cd_o is None:
                        continue
                    bp_o = cd_o.ana.sizing.ok
                    xo = cd_o.x_bp if bp_o else cd_o.x_scan
                    yso = cd_o.y_bp if bp_o else cd_o.y_scan
                    if len(xo) == 0 or d >= len(yso):
                        continue
                    col_o = QColor(OVERLAY_COLOURS[idx_o % len(OVERLAY_COLOURS)])
                    is_primary = r_o["sample_id"] == pn.sid
                    width = 1.9 if is_primary else 1.2
                    style = Qt.SolidLine if idx_o < len(OVERLAY_COLOURS) else Qt.DashLine
                    if not is_primary:
                        col_o.setAlpha(215)
                    c = pg.PlotDataItem(xo, yso[d], pen=pg.mkPen(col_o, width=width, style=style))
                    c.setZValue(2 if is_primary else 1)
                    pn.plot.addItem(c)
                    c.setDownsampling(auto=True, method="peak")
                    c.setClipToView(True)
                    pn.curves.append(c)
            else:
                bp = pn.ana.sizing.ok
                x = pn.cached.x_bp if bp else pn.cached.x_scan
                ys = pn.cached.y_bp if bp else pn.cached.y_scan
                if len(x) == 0:
                    continue
                for d in self.pane_Visible_dyes(pn):
                    if d >= len(ys):
                        continue
                    col = dye_qcolor(d)
                    c = pg.PlotDataItem(x, ys[d], pen=pg.mkPen(col, width=1.2))
                    c.setZValue(1)
                    pn.plot.addItem(c)
                    c.setDownsampling(auto=True, method="peak")
                    c.setClipToView(True)
                    pn.curves.append(c)
            if not pane:
                self.draw_labels(pn)
        if not pane:
            self.auto_fit_y()

    def draw_labels(self, pane: Pane):
        if pane.plot is None:
            return
        for t, *_ in pane.labels:
            pane.plot.removeItem(t)
        pane.labels = []
        if pane.cached is None:
            return
        mode = self.label_cb.currentIndex()
        if mode == 3:
            return
        vis = self.pane_Visible_dyes(pane)
        bp = pane.ana.sizing.ok

        entries = []
        for mname, c in pane.calls.items():
            dye_i = DYE_COLOURS.index(c.dye) if c.dye in DYE_COLOURS else 0
            if dye_i not in vis:
                continue
            for k, a in enumerate(c.alleles):
                x = a.size if bp else float(a.scan)
                entries.append((x, mname, c, k, a))
        entries.sort(key=lambda e: e[0])

        ppx = self._px_per_x(pane)
        prev_px = -1e9
        stagger = 0

        for x, mname, c, k, a in entries:
            cur_px = x * ppx
            if cur_px - prev_px < 26.0:
                stagger = (stagger + 1) % 2
            else:
                stagger = 0
            prev_px = cur_px

            dcol = DYE_HEX.get(c.dye, "#3A3A3C")
            head = f"<b>{a.allele}</b>"
            sub = ""
            if mode >= 1:
                sub += f"<br><span style='color:#515154;font-size:7pt;'>{a.size:.2f}</span>"
            if mode >= 2:
                sub += f"<br><span style='color:#6E6E73;font-size:7pt;'>{a.height:.0f}</span>"
            sel = (
                self.selected
                and self.selected[0] is pane
                and self.selected[1] == mname
                and self.selected[2] == k
            )
            bg = "#FEF08A" if sel else ("#E8F1FC" if a.edited or c.edited else "rgba(255,255,255,225)")
            fg = "#C9342B" if a.allele == "?" else dcol
            bdr = "#CA8A04" if sel else ("#93B8E8" if (a.edited or c.edited) else "#D2D2D7")
            html = (
                f"<div style='background-color:{bg}; color:{fg}; border:1px solid {bdr}; "
                f"padding:0px 2px; font-size:7.5pt; line-height:1.05; text-align:center;'>{head}{sub}</div>"
            )
            anchor_y = 1.06 + (0.68 if stagger == 1 else 0.0)
            t = pg.TextItem(html=html, anchor=(0.5, anchor_y))
            t.setZValue(10)
            t.setPos(x, a.height)
            pane.plot.addItem(t, ignoreBounds=True)
            pane.labels.append((t, mname, k, x))

    # ------------------------------------ Interactive Bin & Marker Editing
    def _install_interactive_bin_editors(self, top_pane: Pane):
        """Add draggable LinearRegionItem handles on the top pane when 'Edit Bins/Markers' is active."""
        p = self.panel(top_pane)
        if not p or top_pane.plot is None:
            return
        vis = self.pane_Visible_dyes(top_pane)
        for m in p.markers:
            if m.dye_index not in vis:
                continue
            dcol = QColor(DYE_HEX.get(m.dye, "#0066CC"))
            # Draggable marker boundary region (dashed dye lines)
            m_reg = pg.LinearRegionItem(
                values=(m.min_bp, m.max_bp),
                movable=True,
                brush=pg.mkBrush(0, 0, 0, 0),
                pen=pg.mkPen(dcol, width=1.6, style=Qt.DashLine),
                hoverPen=pg.mkPen("#0066CC", width=2.2),
            )
            m_reg.setZValue(15)
            m_reg.sigRegionChangeFinished.connect(
                lambda reg=m_reg, pname=p.name, mname=m.name: self._on_marker_dragged(pname, mname, reg.getRegion())
            )
            top_pane.plot.addItem(m_reg, ignoreBounds=True)
            top_pane.edit_regions.append(m_reg)

            # Draggable allele bin regions when single-dye, marker-selected, or zoomed into <=145 bp
            (vx0, vx1), _ = top_pane.plot.vb.viewRange()
            if len(vis) <= 1 or self.marker_cb.currentIndex() >= 2 or (vx1 - vx0) <= 145.0:
                for b in m.bins:
                    b_reg = pg.LinearRegionItem(
                        values=(b.size - b.left, b.size + b.right),
                        movable=True,
                        brush=pg.mkBrush(0, 102, 204, 28),
                        pen=pg.mkPen(QColor(0, 102, 204, 150), width=1.1),
                        hoverPen=pg.mkPen("#0066CC", width=2.0),
                    )
                    b_reg.setZValue(14)
                    b_reg.sigRegionChangeFinished.connect(
                        lambda reg=b_reg, pname=p.name, mname=m.name, bname=b.name: self._on_bin_dragged(
                            pname, mname, bname, reg.getRegion()
                        )
                    )
                    top_pane.plot.addItem(b_reg, ignoreBounds=True)
                    top_pane.edit_regions.append(b_reg)

    def _apply_panel_recall(self, panel: Panel, marker_name: str):
        """Reload panel library, re-call `marker_name` across unedited project samples, and redraw."""
        self.an.reload_library()
        m = panel.marker(marker_name)
        if m is not None:
            methods = self.ar.methods()
            for r in self.all_rows:
                if r.get("panel") != panel.name:
                    continue
                sid = r["sample_id"]
                cd = self.cached_analysis(r)
                if cd is None:
                    continue
                meth = methods.get(r.get("method") or "") or next(iter(methods.values()))
                new_mc = call_marker(cd.ana, m, meth)
                cd.ana.calls[marker_name] = new_mc
                existing = self.ar.get_call(self.pid, sid, marker_name)
                if existing is None or not existing.edited:
                    with self.ar.con:
                        self.ar._write_call(self.pid, sid, panel.name, new_mc)
        self.panelEdited.emit()
        self.callsChanged.emit(0)
        self.show_page(self.page, preserve_x=True)

    def _push_panel_edit(self, old_panel_json: str, new_panel: Panel, marker_name: str, action: str):
        new_json = new_panel.to_json()
        if new_json == old_panel_json:
            return
        self.undo.push(EditPanelCommand(self, old_panel_json, new_json, marker_name, action))

    def _on_marker_dragged(self, pname: str, mname: str, bounds: Tuple[float, float]):
        p = self.an._panels.get(pname)
        m = p.marker(mname) if p else None
        if not m:
            return
        old_json = p.to_json()
        lo, hi = sorted(bounds)
        m.min_bp, m.max_bp = round(float(lo), 2), round(float(hi), 2)
        self.status.showMessage(f"Updated marker {mname} range to {m.min_bp:.2f} – {m.max_bp:.2f} bp", 6000)
        self._push_panel_edit(old_json, p, mname, "resize marker")

    def _on_bin_dragged(self, pname: str, mname: str, bname: str, bounds: Tuple[float, float]):
        p = self.an._panels.get(pname)
        m = p.marker(mname) if p else None
        b = next((x for x in m.bins if x.name == bname), None) if m else None
        if not b:
            return
        old_json = p.to_json()
        lo, hi = sorted(bounds)
        center = 0.5 * (lo + hi)
        hw = max(0.05, 0.5 * (hi - lo))
        b.size = round(float(center), 2)
        b.left = round(float(hw), 2)
        b.right = round(float(hw), 2)
        m.bins.sort(key=lambda x: x.size)
        self.status.showMessage(f"Updated bin {b.name}: {b.size:.2f} ± {b.left:.2f} bp", 6000)
        self._push_panel_edit(old_json, p, mname, f"resize bin '{b.name}'")

    def add_bin_dialog(self, pane: Pane, marker: Marker, init_size: float):
        p = self.panel(pane)
        if not p:
            return
        dlg = QDialog(self)
        dlg.setWindowTitle(f"Add Allele Bin — {marker.name}")
        fl = QFormLayout(dlg)
        e_name = QLineEdit(str(round(init_size)))
        s_size = QDoubleSpinBox()
        s_size.setRange(10.0, 2000.0)
        s_size.setDecimals(2)
        s_size.setValue(round(init_size, 2))
        s_left = QDoubleSpinBox()
        s_left.setRange(0.05, 10.0)
        s_left.setDecimals(2)
        s_left.setValue(0.50)
        s_right = QDoubleSpinBox()
        s_right.setRange(0.05, 10.0)
        s_right.setDecimals(2)
        s_right.setValue(0.50)
        c_virt = QCheckBox("Virtual bin")
        fl.addRow("Allele Name:", e_name)
        fl.addRow("Center Size (bp):", s_size)
        fl.addRow("Left Width (-bp):", s_left)
        fl.addRow("Right Width (+bp):", s_right)
        fl.addRow("", c_virt)
        btns = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        fl.addRow(btns)
        if dlg.exec() == QDialog.Accepted and e_name.text().strip():
            p_live = self.an._panels.get(p.name)
            m_live = p_live.marker(marker.name) if p_live else None
            if m_live:
                old_json = p_live.to_json()
                bname = e_name.text().strip()
                m_live.bins.append(
                    Bin(bname, s_size.value(), s_left.value(), s_right.value(), c_virt.isChecked())
                )
                m_live.bins.sort(key=lambda x: x.size)
                self._push_panel_edit(old_json, p_live, m_live.name, f"add bin '{bname}'")

    def edit_bin_dialog(self, pane: Pane, marker: Marker, b: Bin):
        p = self.panel(pane)
        if not p:
            return
        dlg = QDialog(self)
        dlg.setWindowTitle(f"Edit Bin '{b.name}' — {marker.name}")
        fl = QFormLayout(dlg)
        e_name = QLineEdit(b.name)
        s_size = QDoubleSpinBox()
        s_size.setRange(10.0, 2000.0)
        s_size.setDecimals(2)
        s_size.setValue(b.size)
        s_left = QDoubleSpinBox()
        s_left.setRange(0.05, 10.0)
        s_left.setDecimals(2)
        s_left.setValue(b.left)
        s_right = QDoubleSpinBox()
        s_right.setRange(0.05, 10.0)
        s_right.setDecimals(2)
        s_right.setValue(b.right)
        c_virt = QCheckBox("Virtual bin")
        c_virt.setChecked(b.virtual)
        fl.addRow("Allele Name:", e_name)
        fl.addRow("Center Size (bp):", s_size)
        fl.addRow("Left Width (-bp):", s_left)
        fl.addRow("Right Width (+bp):", s_right)
        fl.addRow("", c_virt)
        btns = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        fl.addRow(btns)
        if dlg.exec() == QDialog.Accepted and e_name.text().strip():
            p_live = self.an._panels.get(p.name)
            m_live = p_live.marker(marker.name) if p_live else None
            target = next((x for x in m_live.bins if x.name == b.name and abs(x.size - b.size) < 1e-4), None) if m_live else None
            if target:
                old_json = p_live.to_json()
                target.name = e_name.text().strip()
                target.size = s_size.value()
                target.left = s_left.value()
                target.right = s_right.value()
                target.virtual = c_virt.isChecked()
                m_live.bins.sort(key=lambda x: x.size)
                self._push_panel_edit(old_json, p_live, m_live.name, f"edit bin '{target.name}'")

    def adjust_bin_width(self, pane: Pane, marker: Marker, b: Bin, delta: float):
        p = self.panel(pane)
        p_live = self.an._panels.get(p.name) if p else None
        m_live = p_live.marker(marker.name) if p_live else None
        target = next((x for x in m_live.bins if x.name == b.name and abs(x.size - b.size) < 1e-4), None) if m_live else None
        if target:
            old_json = p_live.to_json()
            target.left = round(max(0.10, target.left + delta), 2)
            target.right = round(max(0.10, target.right + delta), 2)
            act = "widen" if delta > 0 else "narrow"
            self._push_panel_edit(old_json, p_live, m_live.name, f"{act} bin '{target.name}'")

    def delete_bin(self, pane: Pane, marker: Marker, b: Bin):
        p = self.panel(pane)
        p_live = self.an._panels.get(p.name) if p else None
        m_live = p_live.marker(marker.name) if p_live else None
        if m_live:
            old_json = p_live.to_json()
            m_live.bins = [x for x in m_live.bins if not (x.name == b.name and abs(x.size - b.size) < 1e-4)]
            self._push_panel_edit(old_json, p_live, m_live.name, f"delete bin '{b.name}'")

    def edit_marker_range_dialog(self, pane: Pane, marker: Marker, set_edge: Optional[Tuple[str, float]] = None):
        p = self.panel(pane)
        p_live = self.an._panels.get(p.name) if p else None
        m_live = p_live.marker(marker.name) if p_live else None
        if not m_live:
            return
        if set_edge is not None:
            old_json = p_live.to_json()
            side, val = set_edge
            if side == "left" and val < m_live.max_bp - 1.0:
                m_live.min_bp = round(val, 2)
            elif side == "right" and val > m_live.min_bp + 1.0:
                m_live.max_bp = round(val, 2)
            self._push_panel_edit(old_json, p_live, m_live.name, "resize marker range")
            return

        dlg = QDialog(self)
        dlg.setWindowTitle(f"Edit Marker Range — {m_live.name}")
        fl = QFormLayout(dlg)
        s_min = QDoubleSpinBox()
        s_min.setRange(0.0, 2000.0)
        s_min.setDecimals(2)
        s_min.setValue(m_live.min_bp)
        s_max = QDoubleSpinBox()
        s_max.setRange(1.0, 2000.0)
        s_max.setDecimals(2)
        s_max.setValue(m_live.max_bp)
        fl.addRow("Min (bp):", s_min)
        fl.addRow("Max (bp):", s_max)
        btns = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        fl.addRow(btns)
        if dlg.exec() == QDialog.Accepted and s_max.value() > s_min.value():
            old_json = p_live.to_json()
            m_live.min_bp = s_min.value()
            m_live.max_bp = s_max.value()
            self._push_panel_edit(old_json, p_live, m_live.name, "edit marker range")

    # ------------------------------------------------------ navigation
    def zoom_genotyping_region(self):
        self.marker_cb.blockSignals(True)
        self.marker_cb.setCurrentIndex(0)
        self.marker_cb.blockSignals(False)
        self._restore_non_std_dyes()
        if self.panes and self.panes[0].plot is not None:
            bounds = self.genotyping_bounds()
            if bounds:
                self.panes[0].plot.setXRange(*bounds, padding=0)
                self._fit_all_y_with_headroom()
                return
        self.zoom_full_trace()

    def zoom_full_trace(self):
        self.marker_cb.blockSignals(True)
        self.marker_cb.setCurrentIndex(1)
        self.marker_cb.blockSignals(False)
        self._restore_non_std_dyes()
        if not self.panes:
            return
        for pn in self.panes:
            if pn.cached is not None:
                x = pn.cached.x_bp if pn.ana.sizing.ok else pn.cached.x_scan
                if len(x) > 0:
                    self.panes[0].plot.setXRange(float(x[0]), float(x[-1]), padding=0.01)
                    break
        self._fit_all_y_with_headroom()

    def _restore_non_std_dyes(self):
        n_dyes = len(self.dye_btns)
        std_idx = self._std_dye_index(n_dyes)
        changed = False
        for i, b in enumerate(self.dye_btns):
            want = i != std_idx
            if b.isChecked() != want:
                b.blockSignals(True)
                b.setChecked(want)
                b.blockSignals(False)
                changed = True
        if changed:
            self._on_dye_toggled()

    def _apply_marker_xrange(self, name: str):
        for pn in self.panes:
            p = self.panel(pn)
            m = p.marker(name) if p else None
            if m and self.panes[0].plot is not None:
                self.panes[0].plot.setXRange(m.min_bp - 2.5, m.max_bp + 2.5, padding=0)
                break

    def zoom_marker(self, name: str):
        idx = self.marker_cb.currentIndex()
        if idx == 0:
            self.zoom_genotyping_region()
            return
        if idx == 1:
            self.zoom_full_trace()
            return
        for pn in self.panes:
            p = self.panel(pn)
            m = p.marker(name) if p else None
            if m:
                changed = False
                for i, b in enumerate(self.dye_btns):
                    want = i == m.dye_index
                    if b.isChecked() != want:
                        b.blockSignals(True)
                        b.setChecked(want)
                        b.blockSignals(False)
                        changed = True
                if changed:
                    if self.split_dyes_chk.isChecked():
                        self.show_page(self.page, preserve_x=False)
                        return
                    for p_it in self.panes:
                        self._rebuild_pane_overlays(p_it)
                    self.redraw_curves()
                self._apply_marker_xrange(name)
                self._fit_all_y_with_headroom()
                break

    def step_marker(self, step: int):
        n = self.marker_cb.count()
        cur = self.marker_cb.currentIndex()
        nxt = (2 if step > 0 else n - 1) if cur < 2 else (cur + step)
        if 2 <= nxt < n:
            self.marker_cb.setCurrentIndex(nxt)

    # ---------------------------------------------------------- picking
    def _pane_at(self, scene_pos):
        for pn in self.panes:
            if pn.plot is not None and pn.plot.vb.sceneBoundingRect().contains(scene_pos):
                return pn
        return None

    def _px_per_x(self, pane):
        if pane.plot is None:
            return 1.0
        vb = pane.plot.vb
        (x0, x1), _ = vb.viewRange()
        return max(1.0, vb.width()) / max(x1 - x0, 1e-9)

    def _nearest_label(self, pane, x, tol_px=9):
        best, bd = None, tol_px / self._px_per_x(pane)
        for _t, m, k, lx in pane.labels:
            if abs(lx - x) <= bd:
                best, bd = (m, k), abs(lx - x)
        return best

    def _nearest_peak(self, pane, x, y, tol_px=7):
        ana = pane.ana
        if ana is None:
            return None
        bp = ana.sizing.ok
        best, bd = None, tol_px / self._px_per_x(pane)
        for d in self.pane_Visible_dyes(pane):
            if d >= len(ana.peaks):
                continue
            px = ana.peak_sizes[d] if bp else ana.peaks[d].scan.astype(float)
            if len(px) == 0:
                continue
            pos = int(np.searchsorted(px, x))
            for j in (pos - 1, pos):
                if 0 <= j < len(px) and np.isfinite(px[j]):
                    dist = abs(float(px[j]) - x)
                    if dist <= bd:
                        best, bd = (d, j), dist
        return best

    def _moved(self, pos):
        now = time.monotonic()
        if now - self._last_hover_t < 0.025:
            return
        self._last_hover_t = now
        pn = self._pane_at(pos)
        if pn is None or pn.ana is None:
            return
        v = pn.plot.vb.mapSceneToView(pos)
        hit = self._nearest_peak(pn, v.x(), v.y())
        msg = f"{pn.row['file_name']}   ·   x = {v.x():.2f} bp"
        if hit:
            d, j = hit
            pt = pn.ana.peaks[d]
            msg += (
                f"   |   Peak: {DYE_COLOURS[d]}  ·  {pn.ana.peak_sizes[d][j]:.2f} bp  "
                f"·  scan {pt.scan[j]}  ·  {pt.height[j]:.0f} RFU  ·  area {pt.area[j]:.0f}"
                + ("  ·  SATURATED" if pt.saturated[j] else "")
                + ("  ·  pull-up?" if pn.ana.pullup[d][j] else "")
            )
        self.status.showMessage(msg)

    def _clicked(self, ev):
        pn = self._pane_at(ev.scenePos())
        if pn is None or pn.ana is None:
            return
        self.last_active_sid = pn.sid
        v = pn.plot.vb.mapSceneToView(ev.scenePos())
        lab = self._nearest_label(pn, v.x())
        if ev.button() == Qt.LeftButton:
            old = self.selected
            self.selected = (pn, lab[0], lab[1]) if lab else None
            for p in {id(x[0]): x[0] for x in (old, self.selected) if x}.values():
                self.draw_labels(p)
            if ev.double() and lab is None:
                hit = self._nearest_peak(pn, v.x(), v.y())
                if hit:
                    self.add_allele(pn, *hit)
        elif ev.button() == Qt.RightButton:
            ev.accept()
            self._context_menu(pn, v, lab, ev.screenPos())

    def _context_menu(self, pn: Pane, v, lab, screen_pos):
        menu = QMenu(self)
        p = self.panel(pn)
        vx = float(v.x())

        if lab:
            mname, k = lab
            c = pn.calls[mname]
            a = c.alleles[k]
            menu.addSection(f"{mname}: Allele {a.allele} ({a.size:.2f} bp)")
            menu.addAction("Delete Allele Call", lambda: self.delete_allele(pn, mname, k))
            sub = menu.addMenu("Rename Allele")
            m = p.marker(mname) if p else None
            if m:
                for b in m.bins:
                    sub.addAction(b.name, lambda n=b.name: self.rename_allele(pn, mname, k, n))
                sub.addSeparator()
            sub.addAction("Custom...", lambda: self.rename_allele(pn, mname, k, None))

        hit = self._nearest_peak(pn, vx, v.y())
        peak_bp = float(pn.ana.peak_sizes[hit[0]][hit[1]]) if hit else None
        if hit and not lab:
            d, j = hit
            menu.addSection(f"Peak {DYE_COLOURS[d]} · {peak_bp:.2f} bp · {pn.ana.peaks[d].height[j]:.0f} RFU")
            menu.addAction("Add Allele Call", lambda: self.add_allele(pn, d, j))

        mk = self._marker_at(pn, vx)
        if mk:
            menu.addSection(f"Marker {mk.name} ({mk.min_bp:.1f}–{mk.max_bp:.1f} bp)")
            snap_bp = peak_bp if (peak_bp is not None and mk.min_bp <= peak_bp <= mk.max_bp) else vx
            menu.addAction(f"Add Bin Here ({snap_bp:.2f} bp)...", lambda: self.add_bin_dialog(pn, mk, snap_bp))

            hit_bin = mk.bin_for(vx)
            if hit_bin:
                b_sub = menu.addMenu(f"Bin '{hit_bin.name}' ({hit_bin.size:.2f} ± {hit_bin.left:.2f} bp)")
                b_sub.addAction("Edit Bin (Name, Size & Width)...", lambda: self.edit_bin_dialog(pn, mk, hit_bin))
                b_sub.addAction("Widen Bin (+0.20 bp)", lambda: self.adjust_bin_width(pn, mk, hit_bin, 0.20))
                b_sub.addAction("Narrow Bin (-0.20 bp)", lambda: self.adjust_bin_width(pn, mk, hit_bin, -0.20))
                b_sub.addSeparator()
                b_sub.addAction(f"Delete Bin '{hit_bin.name}'", lambda: self.delete_bin(pn, mk, hit_bin))

            m_sub = menu.addMenu(f"Marker Range ({mk.name})")
            m_sub.addAction("Edit Min / Max bp...", lambda: self.edit_marker_range_dialog(pn, mk))
            m_sub.addAction(f"Set Left Boundary Here ({vx:.2f} bp)", lambda: self.edit_marker_range_dialog(pn, mk, ("left", vx)))
            m_sub.addAction(f"Set Right Boundary Here ({vx:.2f} bp)", lambda: self.edit_marker_range_dialog(pn, mk, ("right", vx)))

            menu.addSeparator()
            menu.addAction("Clear Calls (No Call)", lambda: self.clear_marker(pn, mk.name))
            menu.addAction("Restore Automatic Call", lambda: self.restore_auto(pn, mk.name))
            menu.addAction("Add/Edit Comment...", lambda: self.comment(pn, mk.name))
            menu.addAction(f"Zoom to {mk.name}", lambda: self.marker_cb.setCurrentText(mk.name))

        menu.addSeparator()
        rev_now = bool(pn.row.get("reviewed"))
        menu.addAction(
            f"Unmark {pn.row['file_name']} Reviewed" if rev_now else f"✓ Mark {pn.row['file_name']} as Reviewed",
            lambda: self.set_sample_reviewed(pn.sid, not rev_now),
        )
        menu.addAction(
            f"✓ Mark / Unmark All Checked Samples ({len(self.checked_sids)})",
            self.toggle_checked_reviewed,
        )
        menu.addAction("Auto Y (Fit Peaks)", self.auto_fit_y)
        menu.addAction("Zoom to Genotyping Region", self.zoom_genotyping_region)
        menu.addAction("Full Trace View", self.zoom_full_trace)
        menu.addAction("Default Layout", self.reset_default_layout)
        menu.addAction("Open Size Match Editor...", lambda: self.openSizeMatch.emit([pn.sid]))
        menu.addAction("Export / Print Plots...", self.export_plots_dialog)
        menu.exec(screen_pos.toPoint())

    def _marker_at(self, pn: Pane, x) -> Optional[Marker]:
        p = self.panel(pn)
        if not p:
            return None
        vis = self.pane_Visible_dyes(pn)
        cands = [m for m in p.markers if m.min_bp <= x <= m.max_bp and m.dye_index in vis]
        if cands:
            return cands[0]
        # Fallback to active Marker dropdown selection so Add Bin / Resize Boundary works just outside marker edges too
        if self.marker_cb.currentIndex() >= 2:
            m = p.marker(self.marker_cb.currentText())
            if m and m.dye_index in vis:
                return m
        return None

    # ------------------------------------------------------------ edits
    def _current(self, pn, mname) -> MarkerCall:
        c = pn.calls.get(mname)
        if c is None:
            p = self.panel(pn)
            m = p.marker(mname) if p else None
            c = MarkerCall(mname, m.dye if m else "blue")
        return c

    def _push(self, pn, old, new, text):
        p = self.panel(pn)
        self.undo.push(EditCallCommand(self, pn.sid, p.name if p else "", old, new, text))

    def add_allele(self, pn: Pane, d: int, j: int):
        size = float(pn.ana.peak_sizes[d][j])
        p = self.panel(pn)
        if p is None:
            return
        cands = [m for m in p.markers if m.dye_index == d and m.min_bp <= size <= m.max_bp]
        if not cands:
            self.status.showMessage("Peak is outside all marker windows of the panel", 4000)
            return
        m = cands[0]
        old = pn.calls.get(m.name)
        new = copy.deepcopy(self._current(pn, m.name))
        pt = pn.ana.peaks[d]
        if any(abs(a.size - size) < 0.05 for a in new.alleles):
            return
        b = m.bin_for(size)
        new.alleles.append(
            AlleleCall(
                b.name if b else "?",
                size,
                float(pt.height[j]),
                float(pt.area[j]),
                int(pt.scan[j]),
                edited=True,
            )
        )
        new.alleles.sort(key=lambda a: a.size)
        new.flags = [f for f in new.flags if f != "NC"]
        self._push(pn, old, new, "add allele")

    def delete_allele(self, pn: Pane, mname: str, k: int):
        old = pn.calls.get(mname)
        new = copy.deepcopy(old)
        del new.alleles[k]
        if not new.alleles:
            new.flags = sorted(set(new.flags) | {"NC"})
        self.selected = None
        self._push(pn, old, new, "delete allele")

    def delete_selected(self):
        if self.selected:
            pn, m, k = self.selected
            self.delete_allele(pn, m, k)

    def rename_allele(self, pn: Pane, mname: str, k: int, name: Optional[str]):
        old = pn.calls.get(mname)
        if name is None:
            name, ok = QInputDialog.getText(self, "Rename Allele", "Allele name:", text=old.alleles[k].allele)
            if not ok or not name.strip():
                return
        new = copy.deepcopy(old)
        new.alleles[k].allele = name.strip()
        new.alleles[k].edited = True
        self._push(pn, old, new, "rename allele")

    def clear_marker(self, pn: Pane, mname: str):
        old = pn.calls.get(mname)
        new = copy.deepcopy(self._current(pn, mname))
        new.alleles = []
        new.flags = ["NC"]
        self._push(pn, old, new, "no call")

    def restore_auto(self, pn: Pane, mname: str):
        auto = pn.ana.calls.get(mname)
        old = pn.calls.get(mname)
        if auto is None:
            return
        p = self.panel(pn)

        class _Restore(QUndoCommand):
            def __init__(s):
                super().__init__(f"restore automatic call ({mname})")

            def redo(s):
                self.ar.restore_call(self.pid, pn.sid, p.name, copy.deepcopy(auto), mname, "restore auto")
                self.call_edited(pn.sid)

            def undo(s):
                self.ar.restore_call(self.pid, pn.sid, p.name, copy.deepcopy(old), mname, "undo restore auto")
                self.call_edited(pn.sid)

        self.undo.push(_Restore())

    def comment(self, pn: Pane, mname: str):
        c = pn.calls.get(mname)
        text, ok = QInputDialog.getText(self, "Comment", f"Comment for {mname}:", text=c.comment if c else "")
        if ok and c is not None:
            with self.ar.con:
                self.ar.con.execute(
                    "UPDATE calls SET comment=? WHERE project_id=? AND sample_id=? AND marker=?",
                    (text, self.pid, pn.sid, mname),
                )
            self.call_edited(pn.sid)

    def call_edited(self, sid: int):
        for pn in self.panes:
            if pn.sid == sid:
                self.load_calls(pn)
                self.draw_labels(pn)
        self.callsChanged.emit(sid)

    def sizing_changed(self, sids):
        for sid in sids:
            self.cache.pop(sid, None)
        self.show_page(self.page, preserve_x=True)
