"""High-performance electropherogram viewer, split-dye display, and in-plot bin/marker/allele editor."""
from __future__ import annotations

import copy
import json
import time
from collections import OrderedDict
from typing import Dict, List, Optional, Tuple

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QEvent, QPointF, QRectF, Qt, QTimer, Signal
from PySide6.QtGui import QAction, QColor, QFontMetricsF, QIntValidator, QKeySequence, QPen, QUndoCommand, QUndoStack
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QDoubleSpinBox,
    QFormLayout,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMainWindow,
    QMenu,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..core.analysis import AlleleCall, MarkerCall, call_marker, estimate_marker_offset
from ..core.archive import Archive
from ..core.panels import DYE_COLOURS, DYE_HEX, Bin, Marker, Panel
from ..core.project import ProjectAnalyser, std_channel
from .common import app_icon, dye_qcolor, icon, status_icon
from .theme import (
    UiPreferences,
    active_theme_tokens,
    current_preferences,
    is_dark_theme,
    plot_font,
    style_clean_plot,
    theme_dye_hex,
)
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
OVERLAY_COLOURS_DARK = [
    "#F1F5F9",  # Crisp silver-white
    "#C4B5FD",  # Soft lavender
    "#5EEAD4",  # Bright teal
    "#F472B6",  # Rose plum
    "#D6B59C",  # Warm taupe
    "#94A3B8",  # Cool slate
    "#E879F9",  # Light orchid
    "#A3C9A8",  # Muted sage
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
DYE_BG_TINT_DARK = {
    "blue": "#161F2E",
    "green": "#15241D",
    "yellow": "#252216",
    "red": "#28171A",
    "orange": "#271D15",
    "purple": "#21192D",
}


def _overlay_palette() -> List[str]:
    return OVERLAY_COLOURS_DARK if is_dark_theme() else OVERLAY_COLOURS


def _overlay_bg_tint(dye_name: str) -> str:
    if not current_preferences().overlay_dye_tint:
        return str(active_theme_tokens()["plot_bg"])
    table = DYE_BG_TINT_DARK if is_dark_theme() else DYE_BG_TINT
    return table.get(dye_name, str(active_theme_tokens()["plot_bg"]))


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


class SetPlotMarkerReviewCommand(QUndoCommand):
    """Undoable per-marker review status ('', 'reviewed', 'flagged') from Samples Plot."""

    def __init__(self, win: "PlotWindow", sid: int, marker: str, old_status: str, new_status: str):
        verb = {"reviewed": "mark reviewed", "flagged": "flag for review", "": "clear review status"}[new_status]
        super().__init__(f"{verb} ({marker})")
        self.ar, self.pid = win.ar, win.pid
        self.win = win
        self.sid = int(sid)
        self.marker = str(marker)
        self.old_status = str(old_status or "")
        self.new_status = str(new_status or "")

    def _apply(self, val: str):
        self.ar.set_call_review_status(self.pid, self.sid, self.marker, val)
        try:
            self.win._apply_marker_review_ui(self.sid, self.marker, val)
        except RuntimeError:
            pass

    def redo(self):
        self._apply(self.new_status)

    def undo(self):
        self._apply(self.old_status)


class EditCommentCommand(QUndoCommand):
    """Undoable marker comment edit made from the Samples Plot context menu."""

    def __init__(self, win: "PlotWindow", sid: int, marker: str, old_text: str, new_text: str):
        super().__init__(f"edit comment ({marker})")
        self.ar, self.pid = win.ar, win.pid
        self.win = win
        self.sid = sid
        self.marker = marker
        self.old_text = old_text
        self.new_text = new_text

    def _apply(self, text: str):
        with self.ar.con:
            self.ar.con.execute(
                "UPDATE calls SET comment=? WHERE project_id=? AND sample_id=? AND marker=?",
                (text, self.pid, self.sid, self.marker),
            )
        try:
            self.win.call_edited(self.sid)
        except RuntimeError:
            pass

    def redo(self):
        self._apply(self.new_text)

    def undo(self):
        self._apply(self.old_text)


class EditMarkerOffsetCommand(QUndoCommand):
    """Undoable per-project linear marker mobility offset y = a + b*x (Peccoud, 2025)."""

    def __init__(
        self,
        win: "PlotWindow",
        marker_name: str,
        old_offset: Tuple[float, float],
        new_offset: Tuple[float, float],
        text: str = "set marker offset",
    ):
        super().__init__(f"{text} ({marker_name})")
        self.ar, self.pid = win.ar, win.pid
        self.win = win
        self.marker_name = marker_name
        self.old_off = (float(old_offset[0]), float(old_offset[1]))
        self.new_off = (float(new_offset[0]), float(new_offset[1]))

    def _apply(self, off: Tuple[float, float]):
        a, b = off
        self.ar.set_marker_offset(self.pid, self.marker_name, a, b)
        try:
            self.win._apply_marker_offset_recall(self.marker_name, off)
        except RuntimeError:
            pass

    def redo(self):
        self._apply(self.new_off)

    def undo(self):
        self._apply(self.old_off)


class _NumTableItem(QTableWidgetItem):
    """Table item that sorts numerically using a stored float value."""

    def __init__(self, text: str, num: float):
        super().__init__(text)
        self._num = float(num)

    def __lt__(self, other: QTableWidgetItem) -> bool:
        if isinstance(other, _NumTableItem):
            return self._num < other._num
        return super().__lt__(other)


def _marker_row_height_data(vb, y_span: float) -> float:
    """Marker-bar row height in Y data units, guaranteeing >= 13.5 px legibility in short multi-sample panes."""
    h_px = float(vb.sceneBoundingRect().height()) if vb is not None else 0.0
    if h_px > 20.0:
        frac = max(0.048, min(0.105, 13.5 / h_px))
        return frac * y_span
    return 0.048 * y_span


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

        if self.show_bins:
            y_top_bins = r.top() + r.height() * (0.82 if self.markers else 1.0)
            bh = max(0.0, y_top_bins - r.top())
            dark = is_dark_theme()
            if self.n_vis_dyes <= 1 or span <= 145.0:
                solid_rects = []
                virt_rects = []
                for blist in self.bins_by_dye.values():
                    for b0, b1, virt in blist:
                        if b1 < x_lo or b0 > x_hi:
                            continue
                        rc = QRectF(b0, r.top(), b1 - b0, bh)
                        (virt_rects if virt else solid_rects).append(rc)
                if solid_rects:
                    if dark:
                        p.setPen(QPen(QColor(135, 145, 165, 85), 0))
                        p.setBrush(QColor(150, 160, 185, 36))
                    else:
                        p.setPen(QPen(QColor(190, 195, 204, 110), 0))
                        p.setBrush(QColor(226, 229, 235, 110))
                    p.drawRects(solid_rects)
                if virt_rects:
                    p.setPen(Qt.NoPen)
                    p.setBrush(QColor(150, 160, 185, 20) if dark else QColor(232, 235, 240, 65))
                    p.drawRects(virt_rects)
            else:
                # Zoomed-out multi-dye overview: subtle dye-tinted bands so toggling Bins always gives visible feedback
                p.setPen(Qt.NoPen)
                for dye_idx, blist in self.bins_by_dye.items():
                    rects = []
                    for b0, b1, _virt in blist:
                        if b1 < x_lo or b0 > x_hi:
                            continue
                        rects.append(QRectF(b0, r.top(), b1 - b0, bh))
                    if rects:
                        tint = QColor(theme_dye_hex(dye_idx))
                        tint.setAlpha(24 if dark else 28)
                        p.setBrush(tint)
                        p.drawRects(rects)

        if self.markers:
            top = r.top() + r.height()
            row_h = _marker_row_height_data(self.getViewBox(), r.height())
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
            self.scans_bp = np.flatnonzero(ok)[order]
            self.y_bp = [np.asarray(ana.signal[d][ok], dtype=np.float64)[order] for d in range(ana.signal.shape[0])]
        else:
            self.x_bp = np.zeros(0, dtype=np.float64)
            self.scans_bp = np.zeros(0, dtype=np.int64)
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
        self.review_statuses: Dict[str, str] = {}
        self.labels: List = []
        self.curves: List[pg.PlotDataItem] = []
        self.pullup_fills: List[pg.PlotCurveItem] = []
        self.overlay: Optional[OverlayRegionsItem] = None
        self.marker_texts: List[pg.TextItem] = []
        self.edit_regions: List[pg.LinearRegionItem] = []
        self.overlay_traces: List[dict] = []
        self.hover_label: Optional[pg.TextItem] = None
        self.hover_dot: Optional[pg.ScatterPlotItem] = None
        self._hovered_idx: Optional[int] = None

    @property
    def is_overlay(self) -> bool:
        return len(self.overlay_rows) > 1

    @property
    def ana(self):
        return self.cached.ana if self.cached else None


class PlotWindow(QMainWindow):
    callsChanged = Signal(int)
    openSizeMatch = Signal(list)
    openSampleInspector = Signal(int)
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
        initial_checked_sids: Optional[set] = None,
    ):
        super().__init__(parent)
        self.ar, self.an, self.pid = archive, analyser, pid
        self.all_rows = [dict(r) for r in rows]
        all_valid = {int(r["sample_id"]) for r in self.all_rows}
        if initial_checked_sids is not None:
            filtered = {int(s) for s in initial_checked_sids if int(s) in all_valid}
            self.checked_sids = filtered if filtered else set(all_valid)
        else:
            self.checked_sids = set(all_valid)
        self.undo = undo
        self.page = 0
        self.cache: "OrderedDict[int, CachedSampleData]" = OrderedDict()
        self._uniform_y_cache: Dict[tuple, float] = {}
        self.panes: List[Pane] = []
        self.selected = None
        first_checked = next((r["sample_id"] for r in self.all_rows if r["sample_id"] in self.checked_sids), None)
        self.last_active_sid: Optional[int] = (
            first_checked if first_checked is not None else (self.all_rows[0]["sample_id"] if self.all_rows else None)
        )
        self._fitting_y = False
        self._last_hover_t = 0.0
        self._hovered_pane: Optional[Pane] = None

        # Independent Zoom/Pan view history (separate from Undo/Redo data edits)
        self._view_history: List[Tuple[float, float, List[Tuple[float, float]]]] = []
        self._view_idx: int = -1
        self._restoring_view: bool = False
        self._rebuilding_page: bool = False
        self._vh_timer = QTimer(self)
        self._vh_timer.setSingleShot(True)
        self._vh_timer.setInterval(260)
        self._vh_timer.timeout.connect(self._commit_view_history)

        self._y_timer = QTimer(self)
        self._y_timer.setSingleShot(True)
        self._y_timer.setInterval(30)
        self._y_timer.timeout.connect(self._fit_all_y_with_headroom)

        self._check_timer = QTimer(self)
        self._check_timer.setSingleShot(True)
        self._check_timer.setInterval(25)
        self._check_timer.timeout.connect(lambda: self.show_page(0, preserve_x=True))

        self._pt_timer = QTimer(self)
        self._pt_timer.setSingleShot(True)
        self._pt_timer.setInterval(75)
        self._pt_timer.timeout.connect(self._refresh_peak_table)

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
        self._reset_view_history()

    @property
    def rows(self) -> List[dict]:
        return [r for r in self.all_rows if r["sample_id"] in self.checked_sids]

    def pane_Visible_dyes(self, pane: Pane) -> List[int]:
        if pane.forced_dye is not None:
            return [pane.forced_dye]
        return self.visible_dyes()

    # ------------------------------------------------------------- ui
    def _build_ui(self):
        prefs = current_preferences()
        _tb_qss = (
            "QToolBar { spacing: 1px; padding: 2px 3px; }"
            "QToolButton { padding: 2px 4px; font-size: 11px; }"
            "QCheckBox { spacing: 3px; font-size: 11px; padding: 0px 2px; }"
            "QLabel { font-size: 11px; }"
            "QComboBox { padding: 2px 16px 2px 5px; min-height: 17px; font-size: 11px; }"
        )
        tb = QToolBar("Plot")
        tb.setMovable(False)
        tb.setIconSize(pg.QtCore.QSize(14, 14))
        tb.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        tb.setStyleSheet(_tb_qss)
        self.addToolBar(tb)

        self.dye_btns = []
        n_dyes = max((r.get("n_dyes") or 5) for r in self.all_rows) if self.all_rows else 5
        for i in range(n_dyes):
            b = QToolButton()
            b.setText(DYE_COLOURS[i][0].upper())
            b.setCheckable(True)
            b.setChecked(i != self._std_dye_index(n_dyes))
            b.setToolTip(f"Toggle {DYE_COLOURS[i]} channel")
            b.toggled.connect(lambda _=None: self._on_dye_toggled())
            tb.addWidget(b)
            self.dye_btns.append(b)
        self._style_dye_buttons()

        self.split_dyes_chk = QCheckBox("Split")
        self.split_dyes_chk.setToolTip(
            "Split Dyes: expand each sample into separate single-colour sub-panes (Blue, Green, Yellow, Red, Orange)"
        )
        self.split_dyes_chk.toggled.connect(self._on_split_dyes_toggled)
        tb.addWidget(self.split_dyes_chk)

        self.overlay_samples_chk = QCheckBox("Overlay")
        self.overlay_samples_chk.setToolTip(
            "Overlay Samples: plot all selected/project samples together in one graph "
            "(or one graph per dye when Split Dyes is checked) — ideal for setting allele bins"
        )
        self.overlay_samples_chk.toggled.connect(self._on_overlay_samples_toggled)
        tb.addWidget(self.overlay_samples_chk)

        tb.addSeparator()
        tb.addWidget(QLabel("Page:"))
        self.pp_cb = QComboBox()
        self.pp_cb.setEditable(True)
        self.pp_cb.setInsertPolicy(QComboBox.NoInsert)
        self.pp_cb.setFixedWidth(60)
        self.pp_cb.addItems(["1", "2", "4", "6", "8", "12", "16"])
        self.pp_cb.setValidator(QIntValidator(1, 16, self))
        init_pp = prefs.default_samples_per_page if len(self.all_rows) > 1 else 1
        self.pp_cb.setCurrentText(str(init_pp))
        self.pp_cb.setToolTip("Samples per page: choose from dropdown or type any integer from 1 to 16")
        self.pp_cb.activated.connect(lambda _: self._on_per_page_changed())
        self.pp_cb.lineEdit().editingFinished.connect(self._on_per_page_changed)
        tb.addWidget(self.pp_cb)

        tb.addWidget(QLabel("Marker:"))
        self.marker_cb = QComboBox()
        self.marker_cb.setMaximumWidth(160)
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
        self.a_reg = QAction(icon("region"), "Region", self)
        self.a_reg.setShortcut("Ctrl+G")
        self.a_reg.setShortcutContext(Qt.WidgetWithChildrenShortcut)
        self.a_reg.setToolTip("Zoom X axis to the active panel's genotyping marker range (Ctrl+G)")
        self.a_reg.triggered.connect(self.zoom_genotyping_region)
        tb.addAction(self.a_reg)

        a_full = QAction("Full", self)
        a_full.setShortcut("Ctrl+0")
        a_full.setShortcutContext(Qt.WidgetWithChildrenShortcut)
        a_full.setToolTip("Zoom X axis to the full calibrated trace (Ctrl+0)")
        a_full.triggered.connect(self.zoom_full_trace)
        tb.addAction(a_full)

        a_reset = QAction("Reset", self)
        a_reset.setShortcut("Ctrl+Shift+0")
        a_reset.setShortcutContext(Qt.WidgetWithChildrenShortcut)
        a_reset.setToolTip(
            "Restore default dye channels, sample selection, overlays, Split Dyes off, and Genotyping Region zoom (Ctrl+Shift+0)"
        )
        a_reset.triggered.connect(self.reset_default_layout)
        tb.addAction(a_reset)

        tb.addSeparator()
        for text, tip, key, fn in (
            ("◀", "Previous page (Page Up)", QKeySequence.MoveToPreviousPage, lambda: self.show_page(self.page - 1, preserve_x=True)),
            ("▶", "Next page (Page Down)", QKeySequence.MoveToNextPage, lambda: self.show_page(self.page + 1, preserve_x=True)),
        ):
            a = QAction(text, self)
            a.setToolTip(tip)
            a.setShortcut(key)
            a.setShortcutContext(Qt.WidgetWithChildrenShortcut)
            a.triggered.connect(fn)
            tb.addAction(a)

        # Second compact toolbar row for overlays, interactive bin/marker editing, Auto Y, pan/zoom, view history, undo/redo, review & export
        self.addToolBarBreak()
        tb2 = QToolBar("Overlays & Editing")
        tb2.setMovable(False)
        tb2.setIconSize(pg.QtCore.QSize(14, 14))
        tb2.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        tb2.setStyleSheet(_tb_qss)
        self.addToolBar(tb2)

        self.bins_chk = QCheckBox("Bins")
        self.bins_chk.setChecked(prefs.default_show_bins)
        self.bins_chk.setToolTip("Show allele bin shaded corridors")
        self.bins_chk.toggled.connect(self._toggle_bins)
        tb2.addWidget(self.bins_chk)

        self.marker_bp_chk = QCheckBox("Bp")
        self.marker_bp_chk.setChecked(prefs.default_show_marker_bp)
        self.marker_bp_chk.setToolTip("Show min–max bp boundaries inside marker header bars")
        self.marker_bp_chk.toggled.connect(self._refresh_marker_header_texts)
        tb2.addWidget(self.marker_bp_chk)

        self.pullup_chk = QCheckBox("Pull-Up")
        self.pullup_chk.setChecked(True)
        self.pullup_chk.setToolTip(
            "Shade detected spectral crosstalk (pull-up) peaks in the offending dye channel's colour (does not alter allele calls or label positions)"
        )
        self.pullup_chk.toggled.connect(self._toggle_pullup_shading)
        tb2.addWidget(self.pullup_chk)

        self.edit_bins_btn = QToolButton()
        self.edit_bins_btn.setText("Edit")
        self.edit_bins_btn.setCheckable(True)
        self.edit_bins_btn.setToolTip(
            "Interactive Edit Bins/Markers mode: drag marker boundaries or bin edges directly on the top trace to resize them"
        )
        self.edit_bins_btn.toggled.connect(lambda _: self.show_page(self.page, preserve_x=True))
        tb2.addWidget(self.edit_bins_btn)

        tb2.addSeparator()
        self.act_autoy = QAction("Auto Y", self)
        self.act_autoy.setShortcut("Ctrl+Shift+Y")
        self.act_autoy.setShortcutContext(Qt.WidgetWithChildrenShortcut)
        self.act_autoy.setToolTip("Fit the Y-axis (RFU) on all visible panes to the peaks inside the current X window (Ctrl+Shift+Y)")
        self.act_autoy.triggered.connect(self.auto_fit_y)
        tb2.addAction(self.act_autoy)

        self.uniform_y_chk = QCheckBox("Unif Y")
        self.uniform_y_chk.setChecked(False)
        self.uniform_y_chk.setToolTip(
            "Uniform Y: lock identical Y-axis (RFU) scale across all active samples and pages"
        )
        self.uniform_y_chk.toggled.connect(lambda _: self.auto_fit_y())
        tb2.addWidget(self.uniform_y_chk)

        self.act_zoom_to = QAction("Zoom To...", self)
        self.act_zoom_to.setShortcut("Ctrl+Shift+G")
        self.act_zoom_to.setShortcutContext(Qt.WidgetWithChildrenShortcut)
        self.act_zoom_to.setToolTip("Zoom to an exact X (bp) and optional Y (RFU) range (Ctrl+Shift+G)")
        self.act_zoom_to.triggered.connect(self.zoom_to_dialog)
        self.addAction(self.act_zoom_to)

        self.peak_table_btn = QToolButton()
        self.peak_table_btn.setText("Peaks")
        self.peak_table_btn.setCheckable(True)
        self.peak_table_btn.setChecked(False)
        self.peak_table_btn.setToolTip(
            "Toggle collapsible Peak / Sizing Table below the trace (essential for sizing-only runs and exact peak metrics)"
        )
        self.peak_table_btn.toggled.connect(self._toggle_peak_drawer)
        tb2.addWidget(self.peak_table_btn)

        self.label_cb = QComboBox()
        self.label_cb.addItems(LABEL_MODES)
        self.label_cb.setMaximumWidth(94)
        self.label_cb.setToolTip("Peak label display mode (Allele, Allele + size, Allele + size + height, or Hidden)")
        self.label_cb.setCurrentIndex(max(0, min(3, prefs.default_label_mode)))
        self.label_cb.currentIndexChanged.connect(lambda _: (self.auto_fit_y(), [self.draw_labels(p) for p in self.panes]))
        tb2.addWidget(self.label_cb)

        tb2.addSeparator()
        self.drag_mode_group = QButtonGroup(self)
        self.drag_mode_group.setExclusive(True)
        self.zoom_btn = QToolButton()
        self.zoom_btn.setText("Zoom")
        self.zoom_btn.setCheckable(True)
        self.zoom_btn.setChecked(prefs.default_drag_mode != "Pan")
        self.zoom_btn.setToolTip("Zoom Box mode: Left-drag draws a zoom box (Alt+Drag still pans horizontally)")
        self.pan_btn = QToolButton()
        self.pan_btn.setText("Pan")
        self.pan_btn.setCheckable(True)
        self.pan_btn.setChecked(prefs.default_drag_mode == "Pan")
        self.pan_btn.setToolTip("Pan mode: Left-drag pans left/right along X (Shift+Drag still draws a zoom box)")
        self.drag_mode_group.addButton(self.zoom_btn, 0)
        self.drag_mode_group.addButton(self.pan_btn, 1)
        self.pan_btn.toggled.connect(self._toggle_mouse_mode)
        tb2.addWidget(self.zoom_btn)
        tb2.addWidget(self.pan_btn)

        # Separate Zoom / Pan navigation history arrows (does not mix with data Undo/Redo)
        self.act_zoom_back = QAction(icon("back"), "", self)
        self.act_zoom_back.setShortcuts([QKeySequence("Alt+Left"), QKeySequence("[")])
        self.act_zoom_back.setShortcutContext(Qt.WidgetWithChildrenShortcut)
        self.act_zoom_back.setToolTip("Zoom / Pan Back (Alt+Left or [)")
        self.act_zoom_back.setEnabled(False)
        self.act_zoom_back.triggered.connect(self.zoom_back)
        tb2.addAction(self.act_zoom_back)

        self.act_zoom_fwd = QAction(icon("forward"), "", self)
        self.act_zoom_fwd.setShortcuts([QKeySequence("Alt+Right"), QKeySequence("]")])
        self.act_zoom_fwd.setShortcutContext(Qt.WidgetWithChildrenShortcut)
        self.act_zoom_fwd.setToolTip("Zoom / Pan Forward (Alt+Right or ])")
        self.act_zoom_fwd.setEnabled(False)
        self.act_zoom_fwd.triggered.connect(self.zoom_forward)
        tb2.addAction(self.act_zoom_fwd)

        for text, key, step in (("Prev Marker", Qt.Key_Left, -1), ("Next Marker", Qt.Key_Right, 1)):
            a = QAction(text, self)
            a.setShortcut(QKeySequence(key))
            a.setShortcutContext(Qt.WidgetWithChildrenShortcut)
            a.triggered.connect(lambda _=None, s=step: self.step_marker(s))
            self.addAction(a)

        # Shift+Left / Shift+Right pans the zoomed window horizontally
        for text, key, frac in (("Pan Left", "Shift+Left", -0.25), ("Pan Right", "Shift+Right", 0.25)):
            a = QAction(text, self)
            a.setShortcut(QKeySequence(key))
            a.setShortcutContext(Qt.WidgetWithChildrenShortcut)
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
            self.act_undo.setShortcutContext(Qt.WidgetWithChildrenShortcut)
            self.act_redo.setShortcuts([QKeySequence.Redo, QKeySequence("Ctrl+Y")])
            self.act_redo.setShortcutContext(Qt.WidgetWithChildrenShortcut)
        self._sync_undo_actions()
        self.undo.canUndoChanged.connect(lambda *_: self._sync_undo_actions())
        self.undo.canRedoChanged.connect(lambda *_: self._sync_undo_actions())
        self.undo.undoTextChanged.connect(lambda *_: self._sync_undo_actions())
        self.undo.redoTextChanged.connect(lambda *_: self._sync_undo_actions())
        tb2.addAction(self.act_undo)
        tb2.addAction(self.act_redo)

        tb2.addSeparator()
        a_rev = QAction("✓ Rev", self)
        a_rev.setShortcut("Ctrl+Shift+R")
        a_rev.setShortcutContext(Qt.WidgetWithChildrenShortcut)
        a_rev.setToolTip(
            "Mark/unmark all displayed samples as Reviewed (synced with Samples table, Ctrl+Shift+R)"
        )
        a_rev.triggered.connect(self.toggle_checked_reviewed)
        tb2.addAction(a_rev)

        self.a_exp = QAction(icon("export"), "Export", self)
        self.a_exp.setToolTip("Open Export & Print Studio for these plots (Ctrl+P)")
        self.a_exp.setShortcut("Ctrl+P")
        self.a_exp.setShortcutContext(Qt.WidgetWithChildrenShortcut)
        self.a_exp.triggered.connect(self.export_plots_dialog)
        tb2.addAction(self.a_exp)

        d = QAction("Delete Allele", self)
        d.setShortcuts([QKeySequence.Delete, QKeySequence(Qt.Key_Backspace)])
        d.setShortcutContext(Qt.WidgetWithChildrenShortcut)
        d.triggered.connect(self.delete_selected)
        self.addAction(d)

        # Left sidebar: Checkable samples + Reviewed status + Unreviewed filter
        self.main_split = QSplitter(Qt.Horizontal)
        self.main_split.setChildrenCollapsible(False)
        self.main_split.setHandleWidth(6)
        self.sample_sidebar = QWidget()
        self.sample_sidebar.setObjectName("SidebarPanel")
        self.sample_sidebar.setMinimumWidth(165)
        self.sample_sidebar.setMaximumWidth(540)
        sl = QVBoxLayout(self.sample_sidebar)
        sl.setContentsMargins(10, 10, 10, 10)
        sl.setSpacing(6)

        hdr_row = QHBoxLayout()
        hdr_row.setContentsMargins(0, 0, 0, 0)
        hdr_row.setSpacing(6)
        hdr = QLabel("SAMPLES IN PLOT")
        hdr.setObjectName("SidebarTitle")
        hdr_row.addWidget(hdr)
        hdr_row.addStretch(1)
        self.chk_count_lbl = QLabel()
        self.chk_count_lbl.setStyleSheet("color: #6E6E73; font-size: 11px;")
        hdr_row.addWidget(self.chk_count_lbl)
        sl.addLayout(hdr_row)

        self.sample_filter = QLineEdit()
        self.sample_filter.setPlaceholderText("Filter samples...")
        self.sample_filter.setClearButtonEnabled(True)
        self.sample_filter.textChanged.connect(self._filter_sample_list)
        sl.addWidget(self.sample_filter)

        chk_bar = QHBoxLayout()
        chk_bar.setContentsMargins(0, 0, 0, 0)
        chk_bar.setSpacing(3)
        for lbl, mode in (("All", "all"), ("None", "none"), ("Flagged", "flagged"), ("Unreviewed", "unreviewed")):
            b = QPushButton(lbl)
            b.setStyleSheet(
                "QPushButton { padding: 2px 6px; font-size: 10.5px; min-height: 20px; min-width: 0px; }"
            )
            b.clicked.connect(lambda _=False, m=mode: self._batch_check_samples(m))
            chk_bar.addWidget(b)
        chk_bar.addStretch(1)
        sl.addLayout(chk_bar)

        self.list = QListWidget()
        self.list.setObjectName("SidebarList")
        self.list.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.list.setContextMenuPolicy(Qt.CustomContextMenu)
        self.list.customContextMenuRequested.connect(self._sample_list_context_menu)
        self._populate_sample_list()
        self.list.itemChanged.connect(self._on_sample_item_changed)
        self.list.itemClicked.connect(self._on_sample_clicked)
        sl.addWidget(self.list, 1)

        self.glw = pg.GraphicsLayoutWidget()
        self.glw.setBackground(str(active_theme_tokens()["plot_bg"]))
        self.glw.ci.layout.setSpacing(5)
        self.glw.ci.layout.setContentsMargins(8, 8, 12, 8)
        self.glw.scene().sigMouseClicked.connect(self._clicked)
        self.glw.scene().sigMouseMoved.connect(self._moved)
        self.glw.installEventFilter(self)

        self.plot_scroll = QScrollArea()
        self.plot_scroll.setWidgetResizable(True)
        self.plot_scroll.setFrameShape(QFrame.NoFrame)
        self.plot_scroll.setWidget(self.glw)

        # Collapsible Peak / Sizing Table drawer below the trace panes
        self.peak_drawer = QWidget()
        pdl = QVBoxLayout(self.peak_drawer)
        pdl.setContentsMargins(8, 4, 8, 6)
        pdl.setSpacing(4)
        pd_hdr = QHBoxLayout()
        pd_hdr.setSpacing(10)
        lbl_pt = QLabel("PEAK / SIZING TABLE")
        lbl_pt.setObjectName("SidebarTitle")
        pd_hdr.addWidget(lbl_pt)
        self.peak_in_view_chk = QCheckBox("Only peaks in current X window")
        self.peak_in_view_chk.setChecked(True)
        self.peak_in_view_chk.toggled.connect(lambda _: self._refresh_peak_table())
        pd_hdr.addWidget(self.peak_in_view_chk)
        self.peak_called_only_chk = QCheckBox("Called alleles only")
        self.peak_called_only_chk.setChecked(False)
        self.peak_called_only_chk.toggled.connect(lambda _: self._refresh_peak_table())
        pd_hdr.addWidget(self.peak_called_only_chk)
        pd_hdr.addStretch()
        self.peak_count_lbl = QLabel("0 peaks")
        self.peak_count_lbl.setStyleSheet("color:#6E6E73; font-size:11px;")
        pd_hdr.addWidget(self.peak_count_lbl)
        b_copy_pt = QPushButton("Copy Table (TSV)")
        b_copy_pt.setStyleSheet("padding: 2px 8px; font-size: 11px;")
        b_copy_pt.clicked.connect(self._copy_peak_table)
        pd_hdr.addWidget(b_copy_pt)
        pdl.addLayout(pd_hdr)

        self.peak_table = QTableWidget(0, 9)
        self.peak_table.setHorizontalHeaderLabels(
            ["Sample", "Dye", "Marker", "Allele", "Size (bp)", "Height (RFU)", "Area", "Scan", "Flags"]
        )
        self.peak_table.setAlternatingRowColors(True)
        self.peak_table.verticalHeader().setDefaultSectionSize(22)
        self.peak_table.verticalHeader().setVisible(False)
        self.peak_table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.peak_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.peak_table.setSortingEnabled(True)
        self.peak_table.horizontalHeader().setStretchLastSection(True)
        self.peak_table.cellClicked.connect(self._on_peak_table_row_clicked)
        pdl.addWidget(self.peak_table, 1)
        self.peak_drawer.setVisible(False)

        self.right_split = QSplitter(Qt.Vertical)
        self.right_split.setChildrenCollapsible(False)
        self.right_split.setHandleWidth(6)
        self.right_split.addWidget(self.plot_scroll)
        self.right_split.addWidget(self.peak_drawer)
        self.right_split.setStretchFactor(0, 3)
        self.right_split.setStretchFactor(1, 1)

        self.main_split.addWidget(self.sample_sidebar)
        self.main_split.addWidget(self.right_split)
        self.main_split.setStretchFactor(0, 0)
        self.main_split.setStretchFactor(1, 1)
        self.main_split.setSizes([245, 960])
        self.setCentralWidget(self.main_split)

        self.status = self.statusBar()
        self.status.showMessage(
            "Drag box zooms · Wheel zooms X (Shift+Wheel scales Y) · Alt+Drag pans · Click Auto Y to refit Y · Right-click to edit alleles, bins, or markers."
        )
        self.status.setVisible(prefs.show_statusbar)

    def set_workspace_mode(self, embedded_in_tab: bool, show_inner_sidebar: bool = True):
        """Hide duplicate inner sample sidebar when docked next to the unified Projects sidebar."""
        self.sample_sidebar.setVisible(bool(show_inner_sidebar))

    def set_external_selection(self, selected_sids: Optional[List[int]] = None):
        """Sync displayed samples with selection in the main Projects sidebar."""
        if not self.all_rows:
            return
        valid = {int(r["sample_id"]) for r in self.all_rows}
        if not selected_sids:
            target = set(valid)
        else:
            target = {int(s) for s in selected_sids if int(s) in valid} or set(valid)
        self.list.blockSignals(True)
        try:
            self.checked_sids.clear()
            for i in range(self.list.count()):
                it = self.list.item(i)
                sid = int(it.data(Qt.UserRole))
                chk = sid in target
                it.setCheckState(Qt.Checked if chk else Qt.Unchecked)
                if chk:
                    self.checked_sids.add(sid)
        finally:
            self.list.blockSignals(False)
        self._update_checked_count()
        first_sid = next((int(r["sample_id"]) for r in self.all_rows if int(r["sample_id"]) in self.checked_sids), None)
        if first_sid is not None:
            self.last_active_sid = first_sid
        self.show_page(0, preserve_x=True)

    def reload_project_samples(self, rows: List[dict]):
        """Refresh the plot's sample roster when samples are added to or removed from the project."""
        new_rows = [dict(r) for r in rows]
        valid = {int(r["sample_id"]) for r in new_rows}
        prev_checked = {int(s) for s in self.checked_sids if int(s) in valid}
        # If previously all were checked, keep new additions checked too
        was_all = len(self.checked_sids) == len(self.all_rows)
        self.all_rows = new_rows
        self.checked_sids = set(valid) if (was_all or not prev_checked) else prev_checked
        for sid in list(self.cache.keys()):
            if int(sid) not in valid:
                self.cache.pop(sid, None)
        self._uniform_y_cache.clear()
        self._populate_sample_list()
        if self.all_rows:
            self.show_page(0, preserve_x=True)
        else:
            self.glw.clear()
            self.panes = []

    def _style_dye_buttons(self):
        tok = active_theme_tokens()
        for i, b in enumerate(self.dye_btns):
            col = theme_dye_hex(i)
            b.setStyleSheet(
                f"QToolButton {{ color: #FFFFFF; background-color: {col}; font-weight: 700; "
                f"min-width: 22px; padding: 3px 5px; border-radius: 4px; border: 1px solid {col}; }}"
                f"QToolButton:!checked {{ background-color: {tok['bg_tab_idle']}; color: {tok['text_muted']}; "
                f"border: 1px solid {tok['border_strong']}; }}"
            )

    def apply_appearance(self, prefs: Optional[UiPreferences] = None):
        """Re-apply theme, dye palette, gridlines, trace line width, and overlay tints live."""
        p = prefs if prefs is not None else current_preferences()
        tok = active_theme_tokens(p)
        self.status.setVisible(p.show_statusbar)
        self.glw.setBackground(str(tok["plot_bg"]))
        self._style_dye_buttons()
        self.a_reg.setIcon(icon("region"))
        self.a_exp.setIcon(icon("export"))
        self.act_zoom_back.setIcon(icon("back"))
        self.act_zoom_fwd.setIcon(icon("forward"))
        self.show_page(self.page, preserve_x=True)

    # ---------------------------------------------- Zoom / Pan View History
    def _sync_view_history_actions(self):
        can_b = self._view_idx > 0
        can_f = 0 <= self._view_idx < len(self._view_history) - 1
        self.act_zoom_back.setEnabled(can_b)
        self.act_zoom_fwd.setEnabled(can_f)
        self.act_zoom_back.setToolTip(
            f"Zoom / Pan Back ({self._view_idx}/{len(self._view_history) - 1}, Alt+Left or [)"
            if can_b
            else "Zoom / Pan Back (Alt+Left or [)"
        )
        self.act_zoom_fwd.setToolTip(
            f"Zoom / Pan Forward ({self._view_idx + 1}/{len(self._view_history) - 1}, Alt+Right or ])"
            if can_f
            else "Zoom / Pan Forward (Alt+Right or ])"
        )

    def _reset_view_history(self):
        self._vh_timer.stop()
        self._view_history = []
        self._view_idx = -1
        self._commit_view_history(force=True)

    def _schedule_view_history(self):
        if self._restoring_view or self._rebuilding_page or self._fitting_y:
            return
        self._vh_timer.start()

    def _snapshot_view(self) -> Optional[Tuple[float, float, List[Tuple[float, float]]]]:
        if not self.panes or self.panes[0].plot is None:
            return None
        (x0, x1), _ = self.panes[0].plot.vb.viewRange()
        if not (np.isfinite(x0) and np.isfinite(x1)) or x1 <= x0:
            return None
        ys: List[Tuple[float, float]] = []
        for pn in self.panes:
            if pn.plot is not None:
                _, (y0, y1) = pn.plot.vb.viewRange()
                ys.append((float(y0), float(y1)))
        return (float(x0), float(x1), ys)

    def _commit_view_history(self, force: bool = False):
        if self._restoring_view or self._rebuilding_page:
            return
        snap = self._snapshot_view()
        if snap is None:
            return
        x0, x1, ys = snap
        if not force and 0 <= self._view_idx < len(self._view_history):
            px0, px1, pys = self._view_history[self._view_idx]
            xspan = max(abs(px1 - px0), 1e-6)
            same_x = abs(x0 - px0) / xspan < 0.002 and abs(x1 - px1) / xspan < 0.002
            same_y = len(ys) == len(pys) and all(
                abs(a0 - b0) / max(abs(b1 - b0), 1.0) < 0.005 and abs(a1 - b1) / max(abs(b1 - b0), 1.0) < 0.005
                for (a0, a1), (b0, b1) in zip(ys, pys)
            )
            if same_x and same_y:
                return
        if self._view_idx < len(self._view_history) - 1:
            self._view_history = self._view_history[: self._view_idx + 1]
        self._view_history.append(snap)
        if len(self._view_history) > 50:
            self._view_history.pop(0)
        self._view_idx = len(self._view_history) - 1
        self._sync_view_history_actions()

    def _apply_view_snapshot(self, snap: Tuple[float, float, List[Tuple[float, float]]]):
        if not self.panes or self.panes[0].plot is None:
            return
        x0, x1, ys = snap
        self._vh_timer.stop()
        self._restoring_view = True
        try:
            self.panes[0].plot.setXRange(x0, x1, padding=0.0)
            if len(ys) == len(self.panes):
                for pn, (y0, y1) in zip(self.panes, ys):
                    if pn.plot is not None:
                        pn.plot.vb.setYRange(y0, y1, padding=0.0)
                        self._place_marker_names(pn)
            else:
                self.auto_fit_y()
        finally:
            self._restoring_view = False
        self._sync_view_history_actions()

    def zoom_back(self):
        if self._view_idx > 0:
            self._view_idx -= 1
            self._apply_view_snapshot(self._view_history[self._view_idx])

    def zoom_forward(self):
        if 0 <= self._view_idx < len(self._view_history) - 1:
            self._view_idx += 1
            self._apply_view_snapshot(self._view_history[self._view_idx])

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

    def _sample_list_context_menu(self, pos: QPoint):
        sel_items = self.list.selectedItems()
        if not sel_items:
            it = self.list.itemAt(pos)
            if it is not None:
                sel_items = [it]
        if not sel_items:
            return
        n = len(sel_items)
        menu = QMenu(self)
        menu.addAction(
            f"Check Selected ({n})",
            lambda: self._set_selected_items_checked(sel_items, True),
        )
        menu.addAction(
            f"Uncheck Selected ({n})",
            lambda: self._set_selected_items_checked(sel_items, False),
        )
        menu.addAction(
            f"Show Only Selected ({n})",
            lambda: self._show_only_selected_items(sel_items),
        )
        menu.exec(self.list.viewport().mapToGlobal(pos))

    def _set_selected_items_checked(self, items: List[QListWidgetItem], checked: bool):
        self.list.blockSignals(True)
        try:
            for it in items:
                it.setCheckState(Qt.Checked if checked else Qt.Unchecked)
                sid = it.data(Qt.UserRole)
                if checked:
                    self.checked_sids.add(sid)
                else:
                    self.checked_sids.discard(sid)
        finally:
            self.list.blockSignals(False)
        self._update_checked_count()
        self._check_timer.start()

    def _show_only_selected_items(self, items: List[QListWidgetItem]):
        keep = {id(it) for it in items}
        self.list.blockSignals(True)
        try:
            self.checked_sids.clear()
            for i in range(self.list.count()):
                it = self.list.item(i)
                chk = id(it) in keep
                it.setCheckState(Qt.Checked if chk else Qt.Unchecked)
                if chk:
                    self.checked_sids.add(it.data(Qt.UserRole))
        finally:
            self.list.blockSignals(False)
        self._update_checked_count()
        self._check_timer.start()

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
        self.show_page(self.page, preserve_x=True)

    def _on_overlay_samples_toggled(self, checked: bool):
        if checked and len(self.rows) <= 1:
            self.status.showMessage(
                "Overlay mode active — select 2 or more samples in the sidebar to overlay multiple samples.",
                5000,
            )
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

    def _apply_marker_review_ui(self, sid: int, marker: str, new_status: str):
        for pn in self.panes:
            if not pn.is_overlay and pn.sid == sid:
                if new_status:
                    pn.review_statuses[marker] = new_status
                else:
                    pn.review_statuses.pop(marker, None)
                self._rebuild_pane_overlays(pn)
                self._update_pane_title(pn)
        self.callsChanged.emit(self.pid)

    def set_marker_review_status(self, pn: Pane, marker: str, new_status: str):
        if pn.is_overlay:
            return
        if marker not in pn.calls:
            self.status.showMessage(f"Analyze this sample first before marking {marker}.", 4000)
            return
        norm = str(new_status or "").strip().lower()
        old_s = str(pn.review_statuses.get(marker, "") or "").strip().lower()
        if old_s == norm:
            return
        self.undo.push(SetPlotMarkerReviewCommand(self, pn.sid, marker, old_s, norm))
        lbl = {"reviewed": "✓ Reviewed", "flagged": "⚑ Flagged", "": "Unreviewed"}[norm]
        self.status.showMessage(f"{pn.row['file_name']} · {marker} marked {lbl} (Ctrl+Z to undo).", 5000)

    def reload_marker_review_statuses(self):
        """Sync per-marker ✓/⚑ badges in open panes after changes in the Genotypes table."""
        all_rev = self.ar.project_call_review_statuses(self.pid)
        for pn in self.panes:
            if pn.is_overlay:
                continue
            pn.review_statuses = {
                mk: st for (sid, mk), st in all_rev.items() if sid == pn.sid
            }
            self._rebuild_pane_overlays(pn)
            self._update_pane_title(pn)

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
        self.overlay_samples_chk.blockSignals(False)

        self.edit_bins_btn.blockSignals(True)
        self.edit_bins_btn.setChecked(False)
        self.edit_bins_btn.blockSignals(False)

        prefs = current_preferences()
        self.bins_chk.blockSignals(True)
        self.bins_chk.setChecked(prefs.default_show_bins)
        self.bins_chk.blockSignals(False)

        self.marker_bp_chk.blockSignals(True)
        self.marker_bp_chk.setChecked(prefs.default_show_marker_bp)
        self.marker_bp_chk.blockSignals(False)

        self.pullup_chk.blockSignals(True)
        self.pullup_chk.setChecked(True)
        self.pullup_chk.blockSignals(False)

        self.uniform_y_chk.blockSignals(True)
        self.uniform_y_chk.setChecked(False)
        self.uniform_y_chk.blockSignals(False)

        self.zoom_btn.blockSignals(True)
        self.pan_btn.blockSignals(True)
        self.zoom_btn.setChecked(prefs.default_drag_mode != "Pan")
        self.pan_btn.setChecked(prefs.default_drag_mode == "Pan")
        self.zoom_btn.blockSignals(False)
        self.pan_btn.blockSignals(False)

        self.label_cb.blockSignals(True)
        self.label_cb.setCurrentIndex(max(0, min(3, prefs.default_label_mode)))
        self.label_cb.blockSignals(False)

        self.pp_cb.blockSignals(True)
        self.pp_cb.setCurrentText(str(prefs.default_samples_per_page if len(self.all_rows) > 1 else 1))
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
        if self.split_dyes_chk.isChecked() or self.edit_bins_btn.isChecked():
            self.show_page(self.page, preserve_x=True)
            return
        for pn in self.panes:
            self._rebuild_pane_overlays(pn)
            self._update_pane_title(pn)
        self.redraw_curves()

    def export_plots_dialog(self):
        cur_marker = self.marker_cb.currentText() if self.marker_cb.currentIndex() >= 2 else ""
        xr = self.panes[0].plot.vb.viewRange()[0] if self.panes and self.panes[0].plot else None
        owner = self.parent()
        while owner is not None and not hasattr(owner, "open_export_studio"):
            owner = owner.parent()
        if owner is not None and hasattr(owner, "open_export_studio"):
            owner.open_export_studio(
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
        max_cache = min(300, max(128, len(self.all_rows) + 16))
        while len(self.cache) > max_cache:
            self.cache.popitem(last=False)
        return cd

    def load_calls(self, pane: Pane):
        pane.calls = {}
        pane.review_statuses = {}
        for r in self.ar.con.execute(
            "SELECT marker, call_json, COALESCE(review_status, '') FROM calls WHERE project_id=? AND sample_id=?",
            (self.pid, pane.sid),
        ):
            pane.calls[r[0]] = MarkerCall.from_dict(json.loads(r[1]))
            rs = str(r[2] or "").strip().lower()
            if rs:
                pane.review_statuses[str(r[0])] = rs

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
        tok = active_theme_tokens()
        txt_col = str(tok["text"])
        muted_col = str(tok["text_muted"])
        if pane.is_overlay:
            n_ov = len(pane.overlay_rows)
            n_active = len(self.rows)
            cap_note = f" (showing first {n_ov} of {n_active})" if n_ov < n_active else ""
            if pane.forced_dye is not None:
                dn = DYE_COLOURS[pane.forced_dye]
                dc = theme_dye_hex(dn)
                ov_pal = _overlay_palette()
                legend_parts = []
                for idx_o, r_o in enumerate(pane.overlay_rows[:10]):
                    c_hex = ov_pal[idx_o % len(ov_pal)]
                    glyph = "━" if idx_o < len(ov_pal) else "┄"
                    short_name = r_o.get("sample_name") or r_o["file_name"]
                    if len(short_name) > 18:
                        short_name = short_name[:17] + "…"
                    bold_s = "font-weight:700;" if r_o["sample_id"] == pane.sid else ""
                    legend_parts.append(
                        f"<span style='color:{c_hex}; font-weight:700;'>{glyph}</span> "
                        f"<span style='color:{txt_col}; {bold_s}'>{short_name}</span>"
                    )
                if n_ov > 10:
                    legend_parts.append(f"<span style='color:{muted_col};'>+{n_ov - 10} more (hover traces to identify)</span>")
                title = (
                    f"<span style='color:{dc}; font-weight:700;'>{dn.capitalize()} Channel</span>"
                    f" <span style='color:{muted_col};'>({n_ov} samples overlaid{cap_note})</span>"
                    f"  &nbsp;&nbsp; " + " &nbsp; ".join(legend_parts)
                )
            else:
                vis_d = self.visible_dyes() or [0]
                dye_chips = []
                for di in vis_d:
                    if di < len(DYE_COLOURS):
                        dn = DYE_COLOURS[di]
                        dc = theme_dye_hex(dn)
                        dye_chips.append(f"<span style='color:{dc}; font-weight:700;'>━ {dn.capitalize()}</span>")
                title = (
                    f"<span style='color:{txt_col}; font-weight:700;'>All-Sample Overlay</span>"
                    f" <span style='color:{muted_col};'>({n_ov} samples{cap_note})</span>"
                    f"  &nbsp;&nbsp; " + " &nbsp; ".join(dye_chips)
                    + f"  &nbsp;&nbsp; <span style='color:{muted_col};'>Hover any trace to identify sample · use Edit Bins to adjust bins</span>"
                )
            pane.plot.setTitle(title, size="8.4pt", justify="left")
            return

        row = pane.row
        sname = f"  ·  <span style='color:{muted_col};'>{row['sample_name']}</span>" if row.get("sample_name") else ""
        dye_tag = ""
        if pane.forced_dye is not None:
            dn = DYE_COLOURS[pane.forced_dye]
            dc = theme_dye_hex(dn)
            dye_tag = f"  ·  <span style='color:{dc}; font-weight:700;'>[{dn.capitalize()}]</span>"
        rev_tag = "   <span style='color:#248A3D; font-weight:700;'>✓ Reviewed</span>" if row.get("reviewed") else ""
        mk_flag_list = sorted(mk for mk, st in pane.review_statuses.items() if st == "flagged")
        mk_rev_cnt = sum(1 for st in pane.review_statuses.values() if st == "reviewed")
        mk_tags = ""
        if mk_flag_list:
            f_str = ", ".join(mk_flag_list[:4]) + (f" +{len(mk_flag_list) - 4}" if len(mk_flag_list) > 4 else "")
            f_col = "#FBBF24" if is_dark_theme() else "#B45309"
            mk_tags += f"   <span style='color:{f_col}; font-weight:700;'>⚑ {f_str}</span>"
        if mk_rev_cnt > 0 and not row.get("reviewed"):
            tot_m = len(pane.calls) or mk_rev_cnt
            r_col = "#4ADE80" if is_dark_theme() else "#15803D"
            mk_tags += f"   <span style='color:{r_col}; font-weight:600;'>✓ {mk_rev_cnt}/{tot_m}</span>"
        title = f"<span style='color:{txt_col}; font-weight:600;'>{row['file_name']}</span>{sname}{dye_tag}"
        if pane.ana is not None and not pane.ana.sizing.ok:
            title += "   <span style='color:#C9342B; font-weight:600;'>(Sizing failed — open Size Match Editor)</span>"
        elif pane.ana is not None and pane.forced_dye in (None, self.visible_dyes()[0] if self.visible_dyes() else None):
            sq_col = "#248A3D" if pane.ana.sizing.sq >= 0.75 else "#C98A00"
            ov_tag = " (Override)" if pane.ana.sizing.sq_override else ""
            title += f"   <span style='color:{sq_col}; font-weight:600;'>SQ {pane.ana.sizing.sq:.2f}{ov_tag}</span>"
        title += rev_tag + mk_tags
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

        self._rebuilding_page = True
        self._hovered_pane = None
        try:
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
            overlay_mode = self.overlay_samples_chk.isChecked() and len(active) > 1
            max_overlay_samples = 200
            ov_rows = active[:max_overlay_samples] if overlay_mode else []

            # Build list of (primary_row, forced_dye, overlay_rows) pane specs
            specs: List[Tuple[dict, Optional[int], Optional[List[dict]]]] = []
            if overlay_mode:
                primary = next((r for r in ov_rows if r["sample_id"] == self.last_active_sid), ov_rows[0])
                if split_mode:
                    for d in vis_dyes:
                        specs.append((primary, d, ov_rows))
                else:
                    specs.append((primary, None, ov_rows))
            else:
                for row in page_rows:
                    if split_mode:
                        for d in vis_dyes:
                            specs.append((row, d, None))
                    else:
                        specs.append((row, None, None))

            # Give each pane >= configured minimum height inside the scroll area when >4 panes are shown
            min_h = current_preferences().pane_min_height
            self.glw.setMinimumHeight(len(specs) * min_h if len(specs) > 4 else 0)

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
                    plt.getViewBox().setBackgroundColor(_overlay_bg_tint(dn))
                pane.plot = plt
                self._update_pane_title(pane)
                plt.vb.setMouseMode(mouse_mode)
                plt.vb.setCursor(cursor)
                if first is None:
                    first = plt
                    plt.vb.sigXRangeChanged.connect(lambda *_: self._on_x_range_changed())
                else:
                    plt.setXLink(first)
                plt.vb.sigRangeChanged.connect(lambda *_, pn=pane: self._on_pane_range_changed(pn))
                self.panes.append(pane)
                self._rebuild_pane_overlays(pane)
                self.redraw_curves(pane)

            if self.edit_bins_btn.isChecked() and self.panes:
                if overlay_mode and split_mode:
                    for pn_e in self.panes:
                        self._install_interactive_bin_editors(pn_e)
                else:
                    self._install_interactive_bin_editors(self.panes[0])

            if overlay_mode:
                self.setWindowTitle(
                    f"Samples Plot — Overlay ({len(ov_rows)} of {len(self.all_rows)} samples)"
                )
            else:
                self.setWindowTitle(
                    f"Samples Plot — Page {page + 1}/{n_pages} ({len(active)} shown of {len(self.all_rows)} samples)"
                )

            shown_sids = {r["sample_id"] for r in (ov_rows if overlay_mode else page_rows)}
            self.list.blockSignals(True)
            for k in range(self.list.count()):
                it = self.list.item(k)
                it.setSelected(it.data(Qt.UserRole) in shown_sids)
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
            for pn in self.panes:
                self.draw_labels(pn)
        finally:
            self._rebuilding_page = False
        if not preserve_x:
            self._schedule_view_history()
        if self.peak_table_btn.isChecked():
            self._pt_timer.start()

    def _on_pane_range_changed(self, pn: Pane):
        self._place_marker_names(pn)
        self._schedule_view_history()

    def _on_x_range_changed(self):
        for pn in self.panes:
            self._place_marker_names(pn)
        self._schedule_view_history()
        if self.peak_table_btn.isChecked() and self.peak_in_view_chk.isChecked():
            self._pt_timer.start()

    def _global_uniform_ymax(self, x0: float, x1: float, vis_dyes: List[int]) -> float:
        """Compute maximum RFU within [x0, x1] across ALL active samples (all pages) for Uniform Y."""
        active = self.rows
        if not active or not vis_dyes:
            return 200.0
        key = (
            round(float(x0), 2),
            round(float(x1), 2),
            tuple(vis_dyes),
            tuple(int(r["sample_id"]) for r in active),
        )
        cached_val = self._uniform_y_cache.get(key)
        if cached_val is not None:
            return cached_val

        ymax = 0.0
        use_lru = len(active) <= 300
        for r in active:
            sid = r["sample_id"]
            cd = self.cache.get(sid)
            if cd is None:
                if use_lru:
                    cd = self.cached_analysis(r)
                else:
                    ana = self.an.analyse(self.pid, r, reuse_sizing=True, persist=False)
                    cd = CachedSampleData(ana) if ana is not None else None
            if cd is None:
                continue
            bp_c = cd.ana.sizing.ok
            xc = cd.x_bp if bp_c else cd.x_scan
            ysc = cd.y_bp if bp_c else cd.y_scan
            if len(xc) == 0:
                continue
            i0 = int(np.searchsorted(xc, x0, side="left"))
            i1 = int(np.searchsorted(xc, x1, side="right"))
            if i1 > i0:
                for d in vis_dyes:
                    if d < len(ysc):
                        ymax = max(ymax, float(np.max(ysc[d][i0:i1])))
        if ymax <= 0.0:
            ymax = 200.0
        if len(self._uniform_y_cache) > 64:
            self._uniform_y_cache.clear()
        self._uniform_y_cache[key] = ymax
        return ymax

    def auto_fit_y(self):
        """One-shot auto-fit of Y-axis (RFU) on all visible panes with label & marker-bar headroom.

        When 'Uniform Y' is checked, all panes across all active samples/pages share one global RFU scale.
        """
        if self._fitting_y or not self.panes:
            return
        self._fitting_y = True
        try:
            lbl_mode = self.label_cb.currentIndex()
            base_head = {0: 1.50, 1: 1.66, 2: 1.82, 3: 1.24}.get(lbl_mode, 1.50)
            pane_stats: List[Tuple[Pane, float, float]] = []
            for pane in self.panes:
                if pane.plot is None or pane.cached is None:
                    continue
                vis = self.pane_Visible_dyes(pane)
                headroom = base_head + 0.08 * min(max(len(vis) - 1, 0), 4)
                # Ensure peaks + allele labels stay cleanly below stacked marker bars in compact multi-sample panes
                n_mrows = len({it._rank for it in pane.marker_texts}) if pane.marker_texts else 0
                if n_mrows > 0:
                    h_px = float(pane.plot.vb.sceneBoundingRect().height())
                    row_frac = _marker_row_height_data(pane.plot.vb, 1.0) * 1.12
                    bars_frac = min(0.46, n_mrows * row_frac)
                    lbl_px = {0: 32.0, 1: 42.0, 2: 52.0, 3: 6.0}.get(lbl_mode, 32.0)
                    lbl_pad = min(0.28, lbl_px / h_px) if h_px > 40.0 else (0.18 if lbl_mode < 3 else 0.04)
                    usable = max(0.28, 1.0 - bars_frac - lbl_pad)
                    headroom = max(headroom, 1.0 / usable)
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
                pane_stats.append((pane, ymax, headroom))
            if self.uniform_y_chk.isChecked() and pane_stats:
                (x0_g, x1_g), _ = pane_stats[0][0].plot.vb.viewRange()
                vis_all = self.visible_dyes() or [0]
                g_ymax = self._global_uniform_ymax(x0_g, x1_g, vis_all)
                u_ymax = max(g_ymax, max(y for _, y, _ in pane_stats))
                # Keep headroom identical across full pages and partial last pages
                u_head = base_head + 0.08 * min(max(len(vis_all) - 1, 0), 4)
                max_mrows = 0
                if self.split_dyes_chk.isChecked():
                    max_mrows = 1 if any(p.marker_texts for p, _, _ in pane_stats) else 0
                else:
                    seen_pnames = set()
                    for r_act in self.rows:
                        pname = r_act.get("panel") or ""
                        if not pname or pname in seen_pnames:
                            continue
                        seen_pnames.add(pname)
                        pl = self.an._panels.get(pname)
                        if pl:
                            dyes_here = {m.dye_index for m in pl.markers if m.dye_index in vis_all}
                            max_mrows = max(max_mrows, len(dyes_here))
                if max_mrows > 0:
                    if self.overlay_samples_chk.isChecked() and len(self.rows) > 1:
                        n_slots = len(vis_all) if self.split_dyes_chk.isChecked() else 1
                    elif self.split_dyes_chk.isChecked():
                        n_slots = min(len(self.rows), self.per_page()) * len(vis_all)
                    else:
                        n_slots = min(len(self.rows), self.per_page())
                    glw_h = float(self.glw.height())
                    est_h = max(41.0, (glw_h / max(1, n_slots)) - 52.0) if glw_h > 100.0 else 120.0
                    row_frac = max(0.048, min(0.105, 13.5 / est_h)) * 1.12
                    bars_frac = min(0.46, max_mrows * row_frac)
                    lbl_px = {0: 32.0, 1: 42.0, 2: 52.0, 3: 6.0}.get(lbl_mode, 32.0)
                    lbl_pad = min(0.28, lbl_px / est_h)
                    usable = max(0.28, 1.0 - bars_frac - lbl_pad)
                    u_head = max(u_head, 1.0 / usable)
                u_head = max(u_head, max(h for _, _, h in pane_stats))
                for pane, _, _ in pane_stats:
                    pane.plot.vb.setYRange(-0.04 * u_ymax, u_head * u_ymax, padding=0)
                    self._place_marker_names(pane)
            else:
                for pane, ymax, headroom in pane_stats:
                    pane.plot.vb.setYRange(-0.04 * ymax, headroom * ymax, padding=0)
                    self._place_marker_names(pane)
        finally:
            self._fitting_y = False
        self._schedule_view_history()

    def apply_exact_zoom(
        self,
        x_min: float,
        x_max: float,
        y_min: Optional[float] = None,
        y_max: Optional[float] = None,
    ):
        """Zoom all visible panes to an exact X (bp/scan) and optional Y (RFU) window."""
        if not self.panes or self.panes[0].plot is None or x_max <= x_min:
            return
        self.panes[0].plot.setXRange(float(x_min), float(x_max), padding=0.0)
        if y_min is not None and y_max is not None and y_max > y_min:
            for pn in self.panes:
                if pn.plot is not None:
                    pn.plot.vb.setYRange(float(y_min), float(y_max), padding=0.0)
                    self._place_marker_names(pn)
        else:
            self.auto_fit_y()
        self._commit_view_history()

    def zoom_to_dialog(self):
        """Open a compact dialog to jump to exact X (bp) and optional Y (RFU) coordinates."""
        if not self.panes or self.panes[0].plot is None:
            return
        (x0, x1), (y0, y1) = self.panes[0].plot.vb.viewRange()
        bp = self.panes[0].ana is not None and self.panes[0].ana.sizing.ok
        unit = "bp" if bp else "scan"
        dlg = QDialog(self)
        dlg.setWindowTitle(f"Zoom To Exact Range ({unit} / RFU)")
        fl = QFormLayout(dlg)
        sx0 = QDoubleSpinBox()
        sx0.setRange(-500.0, 50000.0)
        sx0.setDecimals(2)
        sx0.setValue(float(x0))
        sx1 = QDoubleSpinBox()
        sx1.setRange(-500.0, 50000.0)
        sx1.setDecimals(2)
        sx1.setValue(float(x1))
        chk_y = QCheckBox("Also set exact Y-axis (RFU) on all panes")
        chk_y.setChecked(True)
        sy0 = QDoubleSpinBox()
        sy0.setRange(-50000.0, 200000.0)
        sy0.setDecimals(0)
        sy0.setValue(round(float(y0)))
        sy1 = QDoubleSpinBox()
        sy1.setRange(-50000.0, 200000.0)
        sy1.setDecimals(0)
        sy1.setValue(round(float(y1)))
        chk_y.toggled.connect(lambda on: (sy0.setEnabled(on), sy1.setEnabled(on)))
        fl.addRow(f"X Min ({unit}):", sx0)
        fl.addRow(f"X Max ({unit}):", sx1)
        fl.addRow("", chk_y)
        fl.addRow("Y Min (RFU):", sy0)
        fl.addRow("Y Max (RFU):", sy1)
        btns = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        fl.addRow(btns)
        if dlg.exec() == QDialog.Accepted and sx1.value() > sx0.value():
            if chk_y.isChecked() and sy1.value() > sy0.value():
                self.apply_exact_zoom(sx0.value(), sx1.value(), sy0.value(), sy1.value())
            else:
                self.apply_exact_zoom(sx0.value(), sx1.value())

    # ---------------------------------------------- Collapsible Peak / Sizing Table
    def _toggle_peak_drawer(self, show: bool):
        self.peak_drawer.setVisible(show)
        if show:
            tot = max(400, self.right_split.height())
            self.right_split.setSizes([int(tot * 0.72), int(tot * 0.28)])
            self._refresh_peak_table()

    def _refresh_peak_table(self):
        if not self.peak_table_btn.isChecked():
            return
        only_in_view = self.peak_in_view_chk.isChecked()
        only_called = self.peak_called_only_chk.isChecked()
        x0, x1 = (-1e12, 1e12)
        if only_in_view and self.panes and self.panes[0].plot is not None:
            (x0, x1), _ = self.panes[0].plot.vb.viewRange()

        offsets = self.ar.project_marker_offsets(self.pid)
        rows_data = []
        seen_samples = set()
        vis_global = self.visible_dyes()

        for pn in self.panes:
            if pn.is_overlay:
                sample_items = [(r_o, cd_o, [pn.forced_dye] if pn.forced_dye is not None else vis_global) for r_o, cd_o in pn.overlay_cached]
            else:
                sample_items = [(pn.row, pn.cached, self.pane_Visible_dyes(pn))]
            for row_s, cd, dyes_s in sample_items:
                if cd is None or cd.ana is None:
                    continue
                sid = row_s["sample_id"]
                ana = cd.ana
                bp = ana.sizing.ok
                p = self.an._panels.get(row_s.get("panel") or "")
                # Map (dye_index, scan) -> (marker_name, allele_name) for called peaks
                called_map: Dict[Tuple[int, int], Tuple[str, str]] = {}
                calls_dict = pn.calls if (not pn.is_overlay and sid == pn.sid) else ana.calls
                for mname, mc in calls_dict.items():
                    di = DYE_COLOURS.index(mc.dye) if mc.dye in DYE_COLOURS else 0
                    for a in mc.alleles:
                        called_map[(di, int(a.scan))] = (mname, a.allele)
                for d in dyes_s:
                    if (sid, d) in seen_samples or d >= len(ana.peaks):
                        continue
                    seen_samples.add((sid, d))
                    pt = ana.peaks[d]
                    ps = ana.peak_sizes[d]
                    pu = ana.pullup[d]
                    pu_src = ana.pullup_source[d] if d < len(ana.pullup_source) else None
                    dye_lbl = DYE_COLOURS[d].capitalize() if d < len(DYE_COLOURS) else f"Ch{d+1}"
                    for j in range(len(pt)):
                        sc = int(pt.scan[j])
                        raw_sz = float(ps[j]) if (bp and j < len(ps)) else float("nan")
                        x_pos = raw_sz if (bp and np.isfinite(raw_sz)) else float(sc)
                        if only_in_view and not (x0 <= x_pos <= x1):
                            continue
                        hit_call = called_map.get((d, sc))
                        if only_called and hit_call is None:
                            continue
                        m_name = hit_call[0] if hit_call else ""
                        a_name = hit_call[1] if hit_call else ""
                        disp_sz = raw_sz
                        if not m_name and p is not None and bp and np.isfinite(raw_sz):
                            for mk in p.markers:
                                if mk.dye_index == d:
                                    ao, bo = offsets.get(mk.name, (0.0, 1.0))
                                    esz = ao + bo * raw_sz
                                    if mk.min_bp <= esz <= mk.max_bp:
                                        m_name = mk.name
                                        disp_sz = esz
                                        break
                        elif m_name and bp and np.isfinite(raw_sz):
                            ao, bo = offsets.get(m_name, (0.0, 1.0))
                            disp_sz = ao + bo * raw_sz
                        fl = []
                        if pt.saturated[j]:
                            fl.append("SAT")
                        if pu[j]:
                            sd = int(pu_src[j]) if pu_src is not None and j < len(pu_src) else -1
                            fl.append(f"Pull-Up ({DYE_COLOURS[sd].capitalize()})" if 0 <= sd < len(DYE_COLOURS) else "Pull-Up")
                        rows_data.append(
                            (
                                row_s.get("sample_name") or row_s["file_name"],
                                dye_lbl,
                                d,
                                m_name,
                                a_name,
                                disp_sz,
                                float(pt.height[j]),
                                float(pt.area[j]),
                                sc,
                                ", ".join(fl),
                                x_pos,
                            )
                        )

        self.peak_table.setSortingEnabled(False)
        self.peak_table.setRowCount(len(rows_data))
        for r_i, (sname, dye_lbl, d_idx, m_name, a_name, sz, h, area, sc, fl_txt, x_pos) in enumerate(rows_data):
            it_s = QTableWidgetItem(sname)
            it_s.setData(Qt.UserRole, x_pos)
            it_d = QTableWidgetItem(dye_lbl)
            it_d.setForeground(dye_qcolor(d_idx))
            it_m = QTableWidgetItem(m_name)
            it_a = QTableWidgetItem(a_name)
            it_sz = _NumTableItem(f"{sz:.2f}" if np.isfinite(sz) else "—", sz if np.isfinite(sz) else -1.0)
            it_h = _NumTableItem(f"{h:.0f}", h)
            it_ar = _NumTableItem(f"{area:.0f}", area)
            it_sc = _NumTableItem(str(sc), float(sc))
            it_fl = QTableWidgetItem(fl_txt)
            for c_i, it in enumerate((it_s, it_d, it_m, it_a, it_sz, it_h, it_ar, it_sc, it_fl)):
                self.peak_table.setItem(r_i, c_i, it)
        self.peak_table.setSortingEnabled(True)
        self.peak_table.resizeColumnsToContents()
        self.peak_count_lbl.setText(f"{len(rows_data):,} peak(s)")

    def _on_peak_table_row_clicked(self, row: int, _col: int):
        it0 = self.peak_table.item(row, 0)
        if it0 is None or not self.panes or self.panes[0].plot is None:
            return
        x_pos = it0.data(Qt.UserRole)
        if x_pos is None or not np.isfinite(x_pos):
            return
        (x0, x1), _ = self.panes[0].plot.vb.viewRange()
        if not (x0 <= x_pos <= x1):
            half = max(8.0, 0.5 * (x1 - x0))
            self.panes[0].plot.setXRange(x_pos - half, x_pos + half, padding=0.0)
            self._commit_view_history()
        sname = it0.text()
        dye = self.peak_table.item(row, 1).text() if self.peak_table.item(row, 1) else ""
        sz = self.peak_table.item(row, 4).text() if self.peak_table.item(row, 4) else ""
        h = self.peak_table.item(row, 5).text() if self.peak_table.item(row, 5) else ""
        self.status.showMessage(f"Selected peak: {sname} · {dye} · {sz} bp · {h} RFU", 5000)

    def _copy_peak_table(self):
        headers = [self.peak_table.horizontalHeaderItem(c).text() for c in range(self.peak_table.columnCount())]
        lines = ["\t".join(headers)]
        for r in range(self.peak_table.rowCount()):
            lines.append(
                "\t".join(
                    (self.peak_table.item(r, c).text() if self.peak_table.item(r, c) else "")
                    for c in range(self.peak_table.columnCount())
                )
            )
        QApplication.clipboard().setText("\n".join(lines))
        self.status.showMessage(f"Copied {self.peak_table.rowCount():,} peak rows to clipboard (TSV).", 4000)

    def open_sample_inspector(self, sid: int):
        if getattr(self, "_inspector_routed", False):
            self.openSampleInspector.emit(int(sid))
            return
        w = self.parentWidget()
        while w is not None:
            if hasattr(w, "inspect_selected_sample"):
                w.inspect_selected_sample(sample_id=int(sid), project_id=self.pid)
                return
            w = w.parentWidget()
        from .inspector import SampleInspectorDialog

        dlg = SampleInspectorDialog(self.ar, int(sid), project_id=self.pid, rows=self.rows, parent=self)
        dlg.exec()

    def _fit_all_y_with_headroom(self):
        self.auto_fit_y()

    def _marker_offset(self, marker_name: str) -> Tuple[float, float]:
        if not marker_name:
            return (0.0, 1.0)
        return self.ar.project_marker_offsets(self.pid).get(marker_name, (0.0, 1.0))

    @staticmethod
    def _inv_offset_bp(bp_val: float, off: Tuple[float, float]) -> float:
        a, b = off
        return float((bp_val - a) / (b if abs(b) > 1e-6 else 1.0))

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
            offsets = self.ar.project_marker_offsets(self.pid)
            bins_by_dye: Dict[int, List[Tuple[float, float, bool]]] = {}
            mk = []
            for m in p.markers:
                if m.dye_index not in vis:
                    continue
                off = offsets.get(m.name, (0.0, 1.0))
                rank = vis.index(m.dye_index)
                m_lo = self._inv_offset_bp(m.min_bp, off)
                m_hi = self._inv_offset_bp(m.max_bp, off)
                mk.append((m_lo, m_hi, theme_dye_hex(m.dye), rank))
                bins_by_dye.setdefault(m.dye_index, []).extend(
                    (self._inv_offset_bp(b.size - b.left, off), self._inv_offset_bp(b.size + b.right, off), b.virtual)
                    for b in m.bins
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
                    off = offsets.get(m.name, (0.0, 1.0))
                    a_off, b_off = off
                    has_off = abs(a_off) > 1e-4 or abs(b_off - 1.0) > 1e-4
                    off_tag = ""
                    if has_off:
                        off_tag = (
                            f" [off {a_off:+.2f} bp, ×{b_off:.4f}]"
                            if abs(b_off - 1.0) > 1e-4
                            else f" [off {a_off:+.2f} bp]"
                        )
                    rev_s = "" if pane.is_overlay else pane.review_statuses.get(m.name, "")
                    rev_badge = " ✓" if rev_s == "reviewed" else (" ⚑" if rev_s == "flagged" else "")
                    bare_txt = m.name + rev_badge
                    short_txt = m.name + rev_badge + off_tag
                    compact_txt = (f"{m.name}{rev_badge} ({m.min_bp:g}–{m.max_bp:g})" if show_bp else (m.name + rev_badge)) + off_tag
                    full_txt = (f"{m.name}{rev_badge} ({m.min_bp:g}–{m.max_bp:g} bp)" if show_bp else (m.name + rev_badge)) + off_tag
                    lbl_col = (
                        ("#FBBF24" if is_dark_theme() else "#B45309")
                        if rev_s == "flagged"
                        else theme_dye_hex(m.dye)
                    )
                    t = pg.TextItem(full_txt, color=lbl_col, anchor=(0.5, 0.0))
                    t.setFont(mfont)
                    t.setZValue(5)
                    plt.addItem(t, ignoreBounds=True)
                    m_lo = self._inv_offset_bp(m.min_bp, off)
                    m_hi = self._inv_offset_bp(m.max_bp, off)
                    t._marker_lo = m_lo
                    t._marker_hi = m_hi
                    t._marker_x = (m_lo + m_hi) / 2.0
                    t._marker_w = m_hi - m_lo
                    t._rank = vis.index(m.dye_index)
                    # Candidate labels ordered from most detailed to most compact; deduplicated
                    cands: List[str] = []
                    for cand in (full_txt, compact_txt, short_txt, bare_txt):
                        if cand not in cands:
                            cands.append(cand)
                    fm = QFontMetricsF(mfont)
                    t._label_candidates = [(txt, float(fm.horizontalAdvance(txt)) + 2.0) for txt in cands]
                    t._bare_txt = bare_txt
                    t._bare_px = float(fm.horizontalAdvance(bare_txt))
                    t._short_txt = short_txt
                    t._full_txt = full_txt
                    pane.marker_texts.append(t)
            self._place_marker_names(pane)

    def _place_marker_names(self, pane: Pane):
        if pane.plot is None or not pane.marker_texts:
            return
        (x0, x1), (y0, y1) = pane.plot.vb.viewRange()
        ppx = self._px_per_x(pane)
        row_step = _marker_row_height_data(pane.plot.vb, y1 - y0) * 1.12
        by_rank: Dict[int, List[Tuple[float, float, float, object]]] = {}
        for it in pane.marker_texts:
            m_lo = getattr(it, "_marker_lo", it._marker_x - it._marker_w * 0.5)
            m_hi = getattr(it, "_marker_hi", it._marker_x + it._marker_w * 0.5)
            vis_lo = max(m_lo, x0)
            vis_hi = min(m_hi, x1)
            if vis_hi <= vis_lo:
                it.setVisible(False)
                continue
            cx = 0.5 * (vis_lo + vis_hi)
            by_rank.setdefault(int(getattr(it, "_rank", 0)), []).append((cx, vis_lo, vis_hi, it))

        for rank, items in by_rank.items():
            items.sort(key=lambda tup: tup[0])
            y_pos = y1 - rank * row_step
            prev_right_px = -1e12
            for cx, vis_lo, vis_hi, it in items:
                it.setPos(cx, y_pos)
                avail_px = (vis_hi - vis_lo) * ppx
                cx_px = cx * ppx
                cands = getattr(it, "_label_candidates", None)
                chosen = None
                chosen_w = 0.0
                if cands:
                    for txt, need_px in cands:
                        if avail_px >= need_px:
                            chosen = txt
                            chosen_w = need_px
                            break
                    # Zoomed-out fallback: keep the short marker name visible whenever it
                    # does not collide horizontally with an already-placed label in the same dye row.
                    if chosen is None:
                        bare_txt = getattr(it, "_bare_txt", cands[-1][0])
                        bare_px = float(getattr(it, "_bare_px", cands[-1][1]))
                        if cx_px - 0.5 * bare_px >= prev_right_px + 4.0:
                            chosen = bare_txt
                            chosen_w = bare_px
                else:
                    full_txt = getattr(it, "_full_txt", it.textItem.toPlainText())
                    short_txt = getattr(it, "_short_txt", full_txt)
                    if avail_px >= 6.0 * len(full_txt):
                        chosen, chosen_w = full_txt, 6.0 * len(full_txt)
                    elif avail_px >= 6.0 * len(short_txt) or (cx_px - 3.0 * len(short_txt) >= prev_right_px + 4.0):
                        chosen, chosen_w = short_txt, 6.0 * len(short_txt)

                if chosen is not None and (cx_px - 0.5 * chosen_w >= prev_right_px + 2.0):
                    if it.textItem.toPlainText() != chosen:
                        it.setText(chosen)
                    it.setVisible(True)
                    prev_right_px = cx_px + 0.5 * chosen_w
                else:
                    it.setVisible(False)

    def redraw_curves(self, pane: Optional[Pane] = None):
        panes = [pane] if pane else self.panes
        lw_base = float(current_preferences().trace_line_width)
        ov_pal = _overlay_palette()
        for pn in panes:
            if pn.plot is None:
                continue
            for c in pn.curves:
                pn.plot.removeItem(c)
            pn.curves = []
            for pf in pn.pullup_fills:
                pn.plot.removeItem(pf)
            pn.pullup_fills = []
            pn.overlay_traces = []
            if pn.hover_label is not None:
                try:
                    pn.plot.removeItem(pn.hover_label)
                except Exception:
                    pass
                pn.hover_label = None
            if pn.hover_dot is not None:
                try:
                    pn.plot.removeItem(pn.hover_dot)
                except Exception:
                    pass
                pn.hover_dot = None
            pn._hovered_idx = None

            if pn.cached is None:
                pn.plot.addItem(pg.TextItem("Size standard / method not set for this sample", color="#C9342B"))
                continue
            if pn.is_overlay:
                n_ov = max(1, len(pn.overlay_cached))
                if pn.forced_dye is not None:
                    d = pn.forced_dye
                    base_alpha = 215 if n_ov <= 8 else max(70, min(195, int(1450 / n_ov)))
                    for idx_o, (r_o, cd_o) in enumerate(pn.overlay_cached):
                        if cd_o is None:
                            continue
                        bp_o = cd_o.ana.sizing.ok
                        xo = cd_o.x_bp if bp_o else cd_o.x_scan
                        yso = cd_o.y_bp if bp_o else cd_o.y_scan
                        if len(xo) == 0 or d >= len(yso):
                            continue
                        c_hex = ov_pal[idx_o % len(ov_pal)]
                        col_o = QColor(c_hex)
                        is_primary = r_o["sample_id"] == pn.sid
                        width = (lw_base + 0.5) if (is_primary and n_ov <= 12) else max(0.85, lw_base - 0.15)
                        dashed = idx_o >= len(ov_pal) and n_ov <= 16
                        style = Qt.DashLine if dashed else Qt.SolidLine
                        alpha = 245 if (is_primary and n_ov <= 12) else base_alpha
                        col_o.setAlpha(alpha)
                        zval = 2 if is_primary else 1
                        c = pg.PlotDataItem(xo, yso[d], pen=pg.mkPen(col_o, width=width, style=style))
                        c.setZValue(zval)
                        pn.plot.addItem(c)
                        c.setDownsampling(auto=True, method="peak")
                        c.setClipToView(True)
                        pn.curves.append(c)
                        pn.overlay_traces.append(
                            {
                                "sid": r_o["sample_id"],
                                "name": r_o.get("sample_name") or r_o["file_name"],
                                "file_name": r_o["file_name"],
                                "color": c_hex,
                                "dye_label": "",
                                "dashed": dashed,
                                "is_primary": is_primary,
                                "bp": bp_o,
                                "x": xo,
                                "y": yso[d],
                                "curve": c,
                                "base_width": width,
                                "base_alpha": alpha,
                                "base_z": zval,
                            }
                        )
                else:
                    vis_d = self.pane_Visible_dyes(pn)
                    base_alpha = 205 if n_ov <= 4 else max(55, min(185, int(1100 / n_ov)))
                    for idx_o, (r_o, cd_o) in enumerate(pn.overlay_cached):
                        if cd_o is None:
                            continue
                        bp_o = cd_o.ana.sizing.ok
                        xo = cd_o.x_bp if bp_o else cd_o.x_scan
                        yso = cd_o.y_bp if bp_o else cd_o.y_scan
                        if len(xo) == 0:
                            continue
                        is_primary = r_o["sample_id"] == pn.sid
                        width = (lw_base + 0.35) if (is_primary and n_ov <= 8) else max(0.8, lw_base - 0.15)
                        alpha = min(235, base_alpha + 25) if (is_primary and n_ov <= 8) else base_alpha
                        zval = 2 if is_primary else 1
                        for d in vis_d:
                            if d >= len(yso):
                                continue
                            dn = DYE_COLOURS[d] if d < len(DYE_COLOURS) else f"ch{d+1}"
                            c_hex = theme_dye_hex(dn)
                            col_o = QColor(c_hex)
                            col_o.setAlpha(alpha)
                            c = pg.PlotDataItem(xo, yso[d], pen=pg.mkPen(col_o, width=width))
                            c.setZValue(zval)
                            pn.plot.addItem(c)
                            c.setDownsampling(auto=True, method="peak")
                            c.setClipToView(True)
                            pn.curves.append(c)
                            pn.overlay_traces.append(
                                {
                                    "sid": r_o["sample_id"],
                                    "name": r_o.get("sample_name") or r_o["file_name"],
                                    "file_name": r_o["file_name"],
                                    "color": c_hex,
                                    "dye_label": dn.capitalize(),
                                    "dashed": False,
                                    "is_primary": is_primary,
                                    "bp": bp_o,
                                    "x": xo,
                                    "y": yso[d],
                                    "curve": c,
                                    "base_width": width,
                                    "base_alpha": alpha,
                                    "base_z": zval,
                                }
                            )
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
                    c = pg.PlotDataItem(x, ys[d], pen=pg.mkPen(col, width=lw_base))
                    c.setZValue(1)
                    pn.plot.addItem(c)
                    c.setDownsampling(auto=True, method="peak")
                    c.setClipToView(True)
                    pn.curves.append(c)

                self._draw_pullup_fills(pn)
            if not pane:
                self.draw_labels(pn)
        if not pane:
            self.auto_fit_y()
        if self.peak_table_btn.isChecked():
            self._pt_timer.start()

    def _draw_pullup_fills(self, pn: Pane):
        """Render spectral crosstalk (pull-up) shading polygons for *pn* without altering labels or axis ranges."""
        if pn.plot is None:
            return
        for pf in pn.pullup_fills:
            try:
                pn.plot.removeItem(pf)
            except Exception:
                pass
        pn.pullup_fills = []
        if pn.cached is None or pn.is_overlay or not self.pullup_chk.isChecked():
            return
        bp = pn.ana.sizing.ok
        n_scans = pn.ana.signal.shape[1]
        for d in self.pane_Visible_dyes(pn):
            if d >= len(pn.ana.pullup_source) or d >= len(pn.ana.peaks):
                continue
            pu_src = pn.ana.pullup_source[d]
            pt = pn.ana.peaks[d]
            for j in np.where(pu_src >= 0)[0]:
                src_d = int(pu_src[j])
                if src_d < 0 or src_d >= len(DYE_COLOURS):
                    continue
                l_sc = max(0, int(np.floor(pt.left[j])))
                r_sc = min(n_scans - 1, int(np.ceil(pt.right[j])))
                if r_sc <= l_sc:
                    continue
                seg_y = np.maximum(0.0, pn.ana.signal[d, l_sc : r_sc + 1].astype(np.float64))
                if bp:
                    seg_x = pn.ana.sizes[l_sc : r_sc + 1].astype(np.float64)
                    ok_m = np.isfinite(seg_x)
                    seg_x, seg_y = seg_x[ok_m], seg_y[ok_m]
                    if len(seg_x) < 2:
                        continue
                    ord_i = np.argsort(seg_x)
                    seg_x, seg_y = seg_x[ord_i], seg_y[ord_i]
                else:
                    seg_x = np.arange(l_sc, r_sc + 1, dtype=np.float64)
                src_hex = theme_dye_hex(src_d)
                fill_col = QColor(src_hex)
                fill_col.setAlpha(95)
                edge_col = QColor(src_hex)
                edge_col.setAlpha(185)
                fi = pg.PlotCurveItem(
                    seg_x,
                    seg_y,
                    pen=pg.mkPen(edge_col, width=1.0, style=Qt.DotLine),
                    fillLevel=0.0,
                    brush=pg.mkBrush(fill_col),
                )
                fi.setZValue(0.5)
                pn.plot.addItem(fi, ignoreBounds=True)
                pn.pullup_fills.append(fi)

    def _toggle_pullup_shading(self, _checked: bool = False):
        """Toggle pull-up shading polygons in-place without moving labels or changing the current view range."""
        for pn in self.panes:
            self._draw_pullup_fills(pn)

    def draw_labels(self, pane: Pane):
        if pane.plot is None:
            return
        for t, *_ in pane.labels:
            pane.plot.removeItem(t)
        pane.labels = []
        if pane.cached is None or pane.is_overlay:
            return
        mode = self.label_cb.currentIndex()
        if mode == 3:
            return
        vis = self.pane_Visible_dyes(pane)
        bp = pane.ana.sizing.ok

        entries = []
        offsets = self.ar.project_marker_offsets(self.pid)
        for mname, c in pane.calls.items():
            dye_i = DYE_COLOURS.index(c.dye) if c.dye in DYE_COLOURS else 0
            if dye_i not in vis:
                continue
            off = offsets.get(mname, (0.0, 1.0))
            for k, a in enumerate(c.alleles):
                x = self._inv_offset_bp(a.size, off) if bp else float(a.scan)
                entries.append((x, mname, c, k, a))
        entries.sort(key=lambda e: e[0])

        ppx = self._px_per_x(pane)
        _, (y0_v, y1_v) = pane.plot.vb.viewRange()
        y_span = max(1.0, float(y1_v - y0_v))
        prev_px = -1e9
        prev_y = -1e9
        stagger = 0

        for x, mname, c, k, a in entries:
            cur_px = x * ppx
            if cur_px - prev_px < 26.0 and abs(float(a.height) - prev_y) < 0.22 * y_span:
                stagger = (stagger + 1) % 2
            else:
                stagger = 0
            prev_px = cur_px
            prev_y = float(a.height)

            dcol = theme_dye_hex(c.dye)
            dark = is_dark_theme()
            head = f"<b>{a.allele}</b>"
            sub = ""
            sub_col1 = "#C8CCD6" if dark else "#515154"
            sub_col2 = "#9BA1B0" if dark else "#6E6E73"
            if mode >= 1:
                sub += f"<br><span style='color:{sub_col1};font-size:7pt;'>{a.size:.2f}</span>"
            if mode >= 2:
                sub += f"<br><span style='color:{sub_col2};font-size:7pt;'>{a.height:.0f}</span>"
            sel = (
                self.selected
                and self.selected[0] is pane
                and self.selected[1] == mname
                and self.selected[2] == k
            )
            if dark:
                bg = "#4A3F14" if sel else ("#1E324D" if a.edited or c.edited else "rgba(32,34,42,232)")
                bdr = "#EAB308" if sel else ("#3B82F6" if (a.edited or c.edited) else "#4A4E5E")
            else:
                bg = "#FEF08A" if sel else ("#E8F1FC" if a.edited or c.edited else "rgba(255,255,255,225)")
                bdr = "#CA8A04" if sel else ("#93B8E8" if (a.edited or c.edited) else "#D2D2D7")
            fg = "#F87171" if (dark and a.allele == "?") else ("#C9342B" if a.allele == "?" else dcol)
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
        offsets = self.ar.project_marker_offsets(self.pid)
        for m in p.markers:
            if m.dye_index not in vis:
                continue
            off = offsets.get(m.name, (0.0, 1.0))
            dcol = QColor(DYE_HEX.get(m.dye, "#0066CC"))
            # Draggable marker boundary region (dashed dye lines)
            m_reg = pg.LinearRegionItem(
                values=(self._inv_offset_bp(m.min_bp, off), self._inv_offset_bp(m.max_bp, off)),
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
                        values=(
                            self._inv_offset_bp(b.size - b.left, off),
                            self._inv_offset_bp(b.size + b.right, off),
                        ),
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
            off = self._marker_offset(marker_name)
            for r in self.all_rows:
                if r.get("panel") != panel.name:
                    continue
                sid = r["sample_id"]
                cd = self.cached_analysis(r)
                if cd is None:
                    continue
                meth = methods.get(r.get("method") or "") or next(iter(methods.values()))
                new_mc = call_marker(cd.ana, m, meth, offset=off, sample_type=r.get("sample_type") or "Sample")
                cd.ana.calls[marker_name] = new_mc
                existing = self.ar.get_call(self.pid, sid, marker_name)
                if existing is None or not existing.edited:
                    with self.ar.con:
                        self.ar._write_call(self.pid, sid, panel.name, new_mc)
        self.panelEdited.emit()
        self.callsChanged.emit(0)
        self.show_page(self.page, preserve_x=True)

    def _apply_marker_offset_recall(self, marker_name: str, off: Tuple[float, float]):
        """Update cached offsets and re-call `marker_name` across unedited project samples."""
        methods = self.ar.methods()
        a_off, b_off = off
        is_identity = abs(a_off) < 1e-6 and abs(b_off - 1.0) < 1e-6
        for cd in self.cache.values():
            if is_identity:
                cd.ana.marker_offsets.pop(marker_name, None)
            else:
                cd.ana.marker_offsets[marker_name] = off
        for r in self.all_rows:
            p = self.an._panels.get(r.get("panel") or "")
            m = p.marker(marker_name) if p else None
            if m is None:
                continue
            sid = r["sample_id"]
            cd = self.cached_analysis(r)
            if cd is None:
                continue
            if is_identity:
                cd.ana.marker_offsets.pop(marker_name, None)
            else:
                cd.ana.marker_offsets[marker_name] = off
            meth = methods.get(r.get("method") or "") or next(iter(methods.values()))
            new_mc = call_marker(cd.ana, m, meth, offset=off, sample_type=r.get("sample_type") or "Sample")
            cd.ana.calls[marker_name] = new_mc
            existing = self.ar.get_call(self.pid, sid, marker_name)
            if existing is None or not existing.edited:
                with self.ar.con:
                    self.ar._write_call(self.pid, sid, p.name, new_mc)
        self.callsChanged.emit(0)
        self.show_page(self.page, preserve_x=True)

    def auto_align_marker_offset(self, marker: Marker):
        """Estimate and apply a per-project linear mobility offset y = a + b*x for `marker`."""
        if not marker.bins:
            QMessageBox.information(
                self, "Auto-Align Marker Offset", f"Marker '{marker.name}' has no allele bins defined."
            )
            return
        obs_sizes: List[float] = []
        for r in self.all_rows:
            p = self.an._panels.get(r.get("panel") or "")
            if not p or p.marker(marker.name) is None:
                continue
            cd = self.cached_analysis(r)
            if cd is None or not cd.ana.sizing.ok or marker.dye_index >= len(cd.ana.peaks):
                continue
            d = marker.dye_index
            pt, ps, pu = cd.ana.peaks[d], cd.ana.peak_sizes[d], cd.ana.pullup[d]
            sel = np.where(
                np.isfinite(ps) & (ps >= marker.min_bp - 2.5) & (ps <= marker.max_bp + 2.5) & ~pu
            )[0]
            if len(sel) == 0:
                continue
            hmax = float(np.max(pt.height[sel]))
            strong = sel[pt.height[sel] >= 0.35 * hmax]
            obs_sizes.extend(float(ps[i]) for i in strong)

        a_new, b_new, n_matched = estimate_marker_offset(obs_sizes, marker)
        if n_matched == 0:
            QMessageBox.information(
                self,
                "Auto-Align Marker Offset",
                f"No peaks matched the bins of '{marker.name}' within alignment tolerance.",
            )
            return
        old_off = self._marker_offset(marker.name)
        new_off = (a_new, b_new)
        if abs(old_off[0] - new_off[0]) < 1e-4 and abs(old_off[1] - new_off[1]) < 1e-5:
            self.status.showMessage(
                f"Marker {marker.name} is already aligned ({n_matched} peaks matched; offset {a_new:+.2f} bp).", 5000
            )
            return
        self.undo.push(
            EditMarkerOffsetCommand(
                self, marker.name, old_off, new_off, f"auto-align offset ({a_new:+.2f} bp)"
            )
        )
        self.status.showMessage(
            f"Aligned {marker.name} for this project: y = {a_new:+.3f} + {b_new:.5f}·x ({n_matched} peaks matched).",
            7000,
        )

    def edit_marker_offset_dialog(self, marker: Marker):
        old_off = self._marker_offset(marker.name)
        dlg = QDialog(self)
        dlg.setWindowTitle(f"Run Mobility Offset — {marker.name}")
        fl = QFormLayout(dlg)
        note = QLabel(
            "Applies <b>y = a + b · x</b> to this project only without modifying the master panel.<br>"
            "<span style='color:#6E6E73;'>Example: +0.60 bp shift moves peaks right into bins shifted +0.60 bp higher.</span>"
        )
        note.setWordWrap(True)
        fl.addRow(note)

        s_a = QDoubleSpinBox()
        s_a.setRange(-15.0, 15.0)
        s_a.setDecimals(3)
        s_a.setSingleStep(0.05)
        s_a.setValue(old_off[0])
        s_b = QDoubleSpinBox()
        s_b.setRange(0.95, 1.05)
        s_b.setDecimals(5)
        s_b.setSingleStep(0.0005)
        s_b.setValue(old_off[1])
        fl.addRow("Shift a (bp):", s_a)
        fl.addRow("Slope b (1.00000 = pure shift):", s_b)
        btns = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        fl.addRow(btns)
        if dlg.exec() == QDialog.Accepted:
            new_off = (round(s_a.value(), 3), round(s_b.value(), 5))
            if abs(new_off[0] - old_off[0]) > 1e-6 or abs(new_off[1] - old_off[1]) > 1e-6:
                self.undo.push(
                    EditMarkerOffsetCommand(
                        self, marker.name, old_off, new_off, f"set offset ({new_off[0]:+.2f} bp)"
                    )
                )

    def reset_marker_offset(self, marker: Marker):
        old_off = self._marker_offset(marker.name)
        if abs(old_off[0]) < 1e-6 and abs(old_off[1] - 1.0) < 1e-6:
            return
        self.undo.push(EditMarkerOffsetCommand(self, marker.name, old_off, (0.0, 1.0), "reset offset"))
        self.status.showMessage(f"Reset project mobility offset for {marker.name} to 0.", 5000)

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
        a_off, b_off = self._marker_offset(mname)
        lo, hi = sorted((a_off + b_off * float(bounds[0]), a_off + b_off * float(bounds[1])))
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
        a_off, b_off = self._marker_offset(mname)
        lo, hi = sorted((a_off + b_off * float(bounds[0]), a_off + b_off * float(bounds[1])))
        center = 0.5 * (lo + hi)
        hw = max(0.05, 0.5 * (hi - lo))
        b.size = round(float(center), 2)
        b.left = round(float(hw), 2)
        b.right = round(float(hw), 2)
        m.bins.sort(key=lambda x: x.size)
        self.status.showMessage(f"Updated bin {b.name}: {b.size:.2f} ± {b.left:.2f} bp", 6000)
        self._push_panel_edit(old_json, p, mname, f"resize bin '{b.name}'")

    def _default_bin_half_width(self) -> float:
        try:
            v = float(self.ar.setting("default_bin_half_width", 0.50))
        except (TypeError, ValueError):
            v = 0.50
        return round(max(0.05, min(5.00, v)), 2)

    def add_bin_dialog(self, pane: Pane, marker: Marker, init_size: float):
        p = self.panel(pane)
        if not p:
            return
        def_hw = self._default_bin_half_width()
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
        s_left.setSingleStep(0.05)
        s_left.setDecimals(2)
        s_left.setValue(def_hw)
        s_right = QDoubleSpinBox()
        s_right.setRange(0.05, 10.0)
        s_right.setSingleStep(0.05)
        s_right.setDecimals(2)
        s_right.setValue(def_hw)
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
            target.left = round(max(0.05, target.left + delta), 2)
            target.right = round(max(0.05, target.right + delta), 2)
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
        off = self._marker_offset(name)
        for pn in self.panes:
            p = self.panel(pn)
            m = p.marker(name) if p else None
            if m and self.panes[0].plot is not None:
                lo = self._inv_offset_bp(m.min_bp, off)
                hi = self._inv_offset_bp(m.max_bp, off)
                self.panes[0].plot.setXRange(lo - 2.5, hi + 2.5, padding=0)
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

    def eventFilter(self, obj, ev):
        if obj is getattr(self, "glw", None) and ev.type() == QEvent.Leave:
            self._clear_overlay_hover()
        return super().eventFilter(obj, ev)

    def _clear_overlay_hover(self, pn: Optional[Pane] = None):
        target = pn if pn is not None else self._hovered_pane
        if target is None:
            return
        if target._hovered_idx is not None:
            if len(target.overlay_traces) > 32:
                if 0 <= target._hovered_idx < len(target.overlay_traces):
                    tr = target.overlay_traces[target._hovered_idx]
                    col = QColor(tr["color"])
                    col.setAlpha(tr["base_alpha"])
                    style = Qt.DashLine if tr["dashed"] else Qt.SolidLine
                    tr["curve"].setPen(pg.mkPen(col, width=tr["base_width"], style=style))
                    tr["curve"].setZValue(tr["base_z"])
            else:
                for tr in target.overlay_traces:
                    col = QColor(tr["color"])
                    col.setAlpha(tr["base_alpha"])
                    style = Qt.DashLine if tr["dashed"] else Qt.SolidLine
                    tr["curve"].setPen(pg.mkPen(col, width=tr["base_width"], style=style))
                    tr["curve"].setZValue(tr["base_z"])
            target._hovered_idx = None
        if target.hover_label is not None:
            target.hover_label.setVisible(False)
        if target.hover_dot is not None:
            target.hover_dot.setVisible(False)
        if target is self._hovered_pane:
            self._hovered_pane = None

    def _find_hovered_overlay_trace(
        self, pn: Pane, mx: float, my: float, tol_px: float = 11.0
    ) -> Optional[Tuple[int, float, float, float]]:
        if pn.plot is None or not pn.overlay_traces:
            return None
        vb = pn.plot.vb
        rect = vb.sceneBoundingRect()
        (x0, x1), (y0, y1) = vb.viewRange()
        px_per_x = max(1.0, rect.width()) / max(x1 - x0, 1e-9)
        px_per_y = max(1.0, rect.height()) / max(y1 - y0, 1e-9)
        x_tol = (tol_px + 3.0) / px_per_x

        best: Optional[Tuple[int, float, float, float]] = None
        for idx, tr in enumerate(pn.overlay_traces):
            x = tr["x"]
            y = tr["y"]
            if len(x) == 0:
                continue
            i0 = max(0, int(np.searchsorted(x, mx - x_tol, side="left")) - 1)
            i1 = min(len(x), int(np.searchsorted(x, mx + x_tol, side="right")) + 1)
            if i1 <= i0:
                continue
            xs = x[i0:i1]
            ys = y[i0:i1]
            if len(xs) == 1:
                d_px = float(np.hypot((xs[0] - mx) * px_per_x, (ys[0] - my) * px_per_y))
                cx, cy = float(xs[0]), float(ys[0])
            else:
                ax = (xs[:-1] - mx) * px_per_x
                ay = (ys[:-1] - my) * px_per_y
                bx = (xs[1:] - mx) * px_per_x
                by = (ys[1:] - my) * px_per_y
                dx = bx - ax
                dy = by - ay
                seg2 = dx * dx + dy * dy
                t = np.where(
                    seg2 > 1e-12,
                    np.clip(-(ax * dx + ay * dy) / np.maximum(seg2, 1e-12), 0.0, 1.0),
                    0.0,
                )
                dists = np.hypot(ax + t * dx, ay + t * dy)
                k = int(np.argmin(dists))
                d_px = float(dists[k])
                tk = float(t[k])
                cx = float(xs[k] + tk * (xs[k + 1] - xs[k]))
                cy = float(ys[k] + tk * (ys[k + 1] - ys[k]))
            if d_px <= tol_px and (best is None or d_px < best[3]):
                best = (idx, cx, cy, d_px)
        return best

    def _update_overlay_hover(self, pn: Pane, mx: float, my: float) -> Optional[Tuple[dict, float, float]]:
        if self._hovered_pane is not None and self._hovered_pane is not pn:
            self._clear_overlay_hover(self._hovered_pane)

        hit = self._find_hovered_overlay_trace(pn, mx, my)
        if hit is None:
            self._clear_overlay_hover(pn)
            return None

        idx, cx, cy, _ = hit
        tr = pn.overlay_traces[idx]
        if pn._hovered_idx != idx:
            if len(pn.overlay_traces) > 32:
                if pn._hovered_idx is not None and 0 <= pn._hovered_idx < len(pn.overlay_traces):
                    prev_t = pn.overlay_traces[pn._hovered_idx]
                    pcol = QColor(prev_t["color"])
                    pcol.setAlpha(prev_t["base_alpha"])
                    pstyle = Qt.DashLine if prev_t["dashed"] else Qt.SolidLine
                    prev_t["curve"].setPen(pg.mkPen(pcol, width=prev_t["base_width"], style=pstyle))
                    prev_t["curve"].setZValue(prev_t["base_z"])
                hcol = QColor(tr["color"])
                hcol.setAlpha(255)
                hstyle = Qt.DashLine if tr["dashed"] else Qt.SolidLine
                tr["curve"].setPen(pg.mkPen(hcol, width=tr["base_width"] + 1.5, style=hstyle))
                tr["curve"].setZValue(12)
            else:
                for i_t, t_item in enumerate(pn.overlay_traces):
                    col = QColor(t_item["color"])
                    style = Qt.DashLine if t_item["dashed"] else Qt.SolidLine
                    if i_t == idx:
                        col.setAlpha(255)
                        t_item["curve"].setPen(pg.mkPen(col, width=t_item["base_width"] + 1.35, style=style))
                        t_item["curve"].setZValue(12)
                    else:
                        col.setAlpha(min(95, t_item["base_alpha"]))
                        t_item["curve"].setPen(pg.mkPen(col, width=t_item["base_width"], style=style))
                        t_item["curve"].setZValue(t_item["base_z"])
            pn._hovered_idx = idx

        dark = is_dark_theme()
        tok = active_theme_tokens()
        if pn.hover_dot is None:
            pn.hover_dot = pg.ScatterPlotItem(size=8.5, symbol="o")
            pn.hover_dot.setZValue(49)
            pn.plot.addItem(pn.hover_dot, ignoreBounds=True)
        pn.hover_dot.setData(
            [cx],
            [cy],
            brush=pg.mkBrush(tr["color"]),
            pen=pg.mkPen("#181A20" if dark else "#FFFFFF", width=1.6),
        )
        pn.hover_dot.setVisible(True)

        if pn.hover_label is None:
            pn.hover_label = pg.TextItem(html="", anchor=(0.0, 1.0))
            pn.hover_label.setZValue(50)
            pn.plot.addItem(pn.hover_label, ignoreBounds=True)

        (x0, x1), (y0, y1) = pn.plot.vb.viewRange()
        x_frac = (mx - x0) / max(x1 - x0, 1e-9)
        y_frac = (my - y0) / max(y1 - y0, 1e-9)
        anc_x = 1.0 if x_frac > 0.62 else 0.0
        anc_y = 0.0 if y_frac > 0.48 else 1.0
        pn.hover_label.setAnchor((anc_x, anc_y))

        px_per_x = self._px_per_x(pn)
        rect = pn.plot.vb.sceneBoundingRect()
        px_per_y = max(1.0, rect.height()) / max(y1 - y0, 1e-9)
        off_x = (-10.0 if anc_x > 0.5 else 10.0) / px_per_x
        off_y = (-6.0 if anc_y < 0.5 else 8.0) / px_per_y

        glyph = "┄" if tr["dashed"] else "━"
        fill_col = QColor(32, 34, 42, 245) if dark else QColor(255, 255, 255, 248)
        pn.hover_label.fill = pg.mkBrush(fill_col)
        pn.hover_label.border = pg.mkPen(tr["color"], width=1.4)
        fg = str(tok["text"])
        sub_fg = str(tok["text_muted"])
        name_txt = tr["name"]
        file_sub = (
            f" <span style='color:{sub_fg}; font-size:7.6pt;'>({tr['file_name']})</span>"
            if tr["file_name"] and tr["file_name"] != name_txt
            else ""
        )
        unit = f"{cx:.2f} bp" if tr["bp"] else f"scan {cx:.0f}"
        dye_sub = f" &middot; {tr['dye_label']}" if tr.get("dye_label") else ""
        html = (
            f"<div style='color:{fg}; padding:2px 5px; font-size:8.2pt; line-height:1.25;'>"
            f"<span style='color:{tr['color']}; font-weight:700;'>{glyph}</span> "
            f"<b>{name_txt}</b>{file_sub}"
            f"<br><span style='color:{sub_fg}; font-size:7.6pt;'>{unit} &middot; {cy:,.0f} RFU{dye_sub}</span>"
            f"</div>"
        )
        pn.hover_label.setHtml(html)
        pn.hover_label.setPos(mx + off_x, my + off_y)
        pn.hover_label.setVisible(True)
        self._hovered_pane = pn
        return (tr, cx, cy)

    def _moved(self, pos):
        now = time.monotonic()
        if now - self._last_hover_t < 0.018:
            return
        self._last_hover_t = now
        pn = self._pane_at(pos)
        if pn is None or pn.ana is None:
            self._clear_overlay_hover()
            return
        v = pn.plot.vb.mapSceneToView(pos)
        if pn.is_overlay and pn.overlay_traces:
            ov_hit = self._update_overlay_hover(pn, v.x(), v.y())
            if ov_hit is not None:
                tr, cx, cy = ov_hit
                unit = f"{cx:.2f} bp" if tr["bp"] else f"scan {cx:.0f}"
                self.status.showMessage(
                    f"{tr['file_name']}   ·   {tr['name']}   ·   {unit}   ·   {cy:,.0f} RFU"
                )
                return
        else:
            self._clear_overlay_hover()
        hit = self._nearest_peak(pn, v.x(), v.y())
        msg = f"{pn.row['file_name']}   ·   x = {v.x():.2f} bp"
        if hit:
            d, j = hit
            pt = pn.ana.peaks[d]
            pu_txt = ""
            if pn.ana.pullup[d][j]:
                src_d = (
                    int(pn.ana.pullup_source[d][j])
                    if d < len(pn.ana.pullup_source) and j < len(pn.ana.pullup_source[d])
                    else -1
                )
                if 0 <= src_d < len(DYE_COLOURS):
                    pu_txt = f"  ·  Pull-up from {DYE_COLOURS[src_d].capitalize()}"
                else:
                    pu_txt = "  ·  pull-up?"
            msg += (
                f"   |   Peak: {DYE_COLOURS[d]}  ·  {pn.ana.peak_sizes[d][j]:.2f} bp  "
                f"·  scan {pt.scan[j]}  ·  {pt.height[j]:.0f} RFU  ·  area {pt.area[j]:.0f}"
                + ("  ·  SATURATED" if pt.saturated[j] else "")
                + pu_txt
            )
        self.status.showMessage(msg)

    @staticmethod
    def _estimate_local_peak_area(sig: np.ndarray, scan: int) -> float:
        n = len(sig)
        if n == 0 or not (0 <= scan < n):
            return 0.0
        h = float(sig[scan])
        if h <= 0.0:
            return 0.0
        lo = scan
        while lo > 0 and scan - lo < 12 and sig[lo - 1] > 0.1 * h and sig[lo - 1] <= sig[lo] + 1e-6:
            lo -= 1
        hi = scan
        while hi + 1 < n and hi - scan < 12 and sig[hi + 1] > 0.1 * h and sig[hi + 1] <= sig[hi] + 1e-6:
            hi += 1
        return float(np.sum(np.maximum(sig[lo : hi + 1], 0.0)))

    def _nearest_trace_peak(
        self,
        pane: Pane,
        vx: float,
        vy: float,
        tol_px: float = 14.0,
        preferred_dye: Optional[int] = None,
    ) -> Optional[dict]:
        """Find nearest peak to (vx, vy), including smaller sub-threshold trace peaks not in ana.peaks."""
        ana = pane.ana
        cd = pane.cached
        if ana is None or cd is None or pane.plot is None:
            return None
        bp = ana.sizing.ok
        vb = pane.plot.vb
        px_per_x = self._px_per_x(pane)
        _, (y0, y1) = vb.viewRange()
        px_per_y = max(1.0, float(vb.sceneBoundingRect().height())) / max(float(y1 - y0), 1e-9)
        dx_tol = tol_px / px_per_x
        vis = self.pane_Visible_dyes(pane)

        best_score = float("inf")
        best_peak: Optional[dict] = None
        detected_scans: Dict[int, set] = {}

        # 1) Check detected peaks first
        for d in vis:
            if d >= len(ana.peaks):
                continue
            px = ana.peak_sizes[d] if bp else ana.peaks[d].scan.astype(float)
            if len(px) == 0:
                continue
            pos = int(np.searchsorted(px, vx))
            i_lo = max(0, pos - 3)
            i_hi = min(len(px), pos + 4)
            pt = ana.peaks[d]
            for j in range(i_lo, i_hi):
                if not np.isfinite(px[j]):
                    continue
                dx_px = abs(float(px[j]) - vx) * px_per_x
                if dx_px > tol_px:
                    continue
                h = float(pt.height[j])
                dy_px = min(abs(h - vy) * px_per_y, 70.0)
                score = dx_px + 0.25 * dy_px - (3.0 if d == preferred_dye else 0.0)
                detected_scans.setdefault(d, set()).add(int(pt.scan[j]))
                if score < best_score:
                    best_score = score
                    best_peak = {
                        "dye": d,
                        "raw_size": float(px[j]),
                        "height": h,
                        "area": float(pt.area[j]),
                        "scan": int(pt.scan[j]),
                        "detected": True,
                        "peak_idx": j,
                    }

        # 2) Also check local maxima directly on the baseline-subtracted trace (sub-threshold / shoulder peaks)
        xc = cd.x_bp if bp else cd.x_scan
        scans_arr = cd.scans_bp if bp else None
        if len(xc) >= 3:
            i0 = max(1, int(np.searchsorted(xc, vx - dx_tol, side="left")))
            i1 = min(len(xc) - 1, int(np.searchsorted(xc, vx + dx_tol, side="right")))
            if i1 > i0:
                for d in vis:
                    if d >= ana.signal.shape[0]:
                        continue
                    y_arr = cd.y_bp[d] if bp else cd.y_scan[d]
                    win_y = y_arr[i0:i1]
                    if len(win_y) == 0:
                        continue
                    prev_y = y_arr[i0 - 1 : i1 - 1]
                    next_y = y_arr[i0 + 1 : i1 + 1]
                    is_max = (win_y >= prev_y) & (win_y >= next_y) & (win_y >= 5.0)
                    idxs = np.flatnonzero(is_max)
                    found_local = False
                    for rel_k in idxs:
                        k = i0 + int(rel_k)
                        scan_i = int(scans_arr[k]) if scans_arr is not None else int(k)
                        if any(abs(scan_i - ds) <= 2 for ds in detected_scans.get(d, ())):
                            continue
                        found_local = True
                        x_val = float(xc[k])
                        h = float(y_arr[k])
                        dx_px = abs(x_val - vx) * px_per_x
                        dy_px = min(abs(h - vy) * px_per_y, 70.0)
                        score = dx_px + 0.25 * dy_px - (3.0 if d == preferred_dye else 0.0) + 1.5
                        if score < best_score:
                            best_score = score
                            best_peak = {
                                "dye": d,
                                "raw_size": x_val,
                                "height": h,
                                "area": self._estimate_local_peak_area(ana.signal[d], scan_i),
                                "scan": scan_i,
                                "detected": False,
                                "peak_idx": None,
                            }
                    # Shoulder fallback when no detected peak and no strict local max was hit
                    if not found_local and best_peak is None:
                        narrow_tol = min(tol_px * 0.65, 8.0) / px_per_x
                        n0 = int(np.searchsorted(xc, vx - narrow_tol, side="left"))
                        n1 = int(np.searchsorted(xc, vx + narrow_tol, side="right"))
                        if n1 > n0:
                            rel_top = int(np.argmax(y_arr[n0:n1]))
                            k = n0 + rel_top
                            h = float(y_arr[k])
                            if h >= 5.0:
                                scan_i = int(scans_arr[k]) if scans_arr is not None else int(k)
                                x_val = float(xc[k])
                                dx_px = abs(x_val - vx) * px_per_x
                                dy_px = min(abs(h - vy) * px_per_y, 70.0)
                                score = dx_px + 0.25 * dy_px - (3.0 if d == preferred_dye else 0.0) + 4.0
                                if score < best_score:
                                    best_score = score
                                    best_peak = {
                                        "dye": d,
                                        "raw_size": x_val,
                                        "height": h,
                                        "area": self._estimate_local_peak_area(ana.signal[d], scan_i),
                                        "scan": scan_i,
                                        "detected": False,
                                        "peak_idx": None,
                                    }
        return best_peak

    def _candidate_peaks_in_marker(
        self,
        pane: Pane,
        mk: Marker,
        exclude_sizes: Tuple[float, ...] = (),
        max_items: int = 12,
    ) -> List[dict]:
        """Return uncalled detected and sub-threshold local-max peaks inside a marker window, tallest first."""
        ana = pane.ana
        cd = pane.cached
        if ana is None or cd is None:
            return []
        d = mk.dye_index
        if d < 0 or d >= ana.signal.shape[0]:
            return []
        bp = ana.sizing.ok
        a_off, b_off = self._marker_offset(mk.name)
        raw_lo = self._inv_offset_bp(mk.min_bp, (a_off, b_off))
        raw_hi = self._inv_offset_bp(mk.max_bp, (a_off, b_off))
        if raw_lo > raw_hi:
            raw_lo, raw_hi = raw_hi, raw_lo

        raw_cands: List[dict] = []
        # 1) Detected peaks in marker window
        if d < len(ana.peaks):
            pt = ana.peaks[d]
            px = ana.peak_sizes[d] if bp else pt.scan.astype(float)
            for j in range(len(px)):
                if not np.isfinite(px[j]):
                    continue
                eff_sz = a_off + b_off * float(px[j])
                if mk.min_bp <= eff_sz <= mk.max_bp:
                    raw_cands.append(
                        {
                            "dye": d,
                            "raw_size": float(px[j]),
                            "eff_size": eff_sz,
                            "height": float(pt.height[j]),
                            "area": float(pt.area[j]),
                            "scan": int(pt.scan[j]),
                            "detected": True,
                            "peak_idx": j,
                        }
                    )

        # 2) Sub-threshold local maxima on the trace inside the marker window
        xc = cd.x_bp if bp else cd.x_scan
        scans_arr = cd.scans_bp if bp else None
        if len(xc) >= 3:
            i0 = max(1, int(np.searchsorted(xc, raw_lo, side="left")))
            i1 = min(len(xc) - 1, int(np.searchsorted(xc, raw_hi, side="right")))
            if i1 > i0:
                y_arr = cd.y_bp[d] if bp else cd.y_scan[d]
                win_y = y_arr[i0:i1]
                local_max = float(np.max(win_y)) if len(win_y) else 0.0
                min_sub_rfu = max(5.0, min(20.0, 0.015 * local_max))
                is_max = (win_y >= y_arr[i0 - 1 : i1 - 1]) & (win_y >= y_arr[i0 + 1 : i1 + 1]) & (win_y >= min_sub_rfu)
                for rel_k in np.flatnonzero(is_max):
                    k = i0 + int(rel_k)
                    x_val = float(xc[k])
                    eff_sz = a_off + b_off * x_val
                    if not (mk.min_bp <= eff_sz <= mk.max_bp):
                        continue
                    scan_i = int(scans_arr[k]) if scans_arr is not None else int(k)
                    raw_cands.append(
                        {
                            "dye": d,
                            "raw_size": x_val,
                            "eff_size": eff_sz,
                            "height": float(y_arr[k]),
                            "area": self._estimate_local_peak_area(ana.signal[d], scan_i),
                            "scan": scan_i,
                            "detected": False,
                            "peak_idx": None,
                        }
                    )

        # Sort tallest first (preferring detected peaks on near-ties), deduplicate close peaks & exclude called sizes
        raw_cands.sort(key=lambda c: (c["height"], 1 if c["detected"] else 0), reverse=True)
        out: List[dict] = []
        for c in raw_cands:
            if any(abs(c["eff_size"] - ex) < 0.15 for ex in exclude_sizes):
                continue
            if any(abs(c["scan"] - prev["scan"]) <= 3 or abs(c["eff_size"] - prev["eff_size"]) < 0.25 for prev in out):
                continue
            b = mk.bin_for(c["eff_size"])
            c["bin_name"] = b.name if b else None
            out.append(c)
            if len(out) >= max_items:
                break
        return out

    @staticmethod
    def _format_candidate_peak_label(cand: dict) -> str:
        bin_txt = f"Bin {cand['bin_name']}" if cand.get("bin_name") else "off-bin ?"
        sub_txt = ", sub-threshold" if not cand.get("detected", True) else ""
        return f"{cand['eff_size']:.2f} bp · {cand['height']:.0f} RFU  [{bin_txt}{sub_txt}]"

    def _marker_for_peak(self, pn: Pane, d: int, raw_size: float) -> Optional[Tuple[Marker, float]]:
        p = self.panel(pn)
        if p is None:
            return None
        offsets = self.ar.project_marker_offsets(self.pid)
        for m in p.markers:
            if m.dye_index != d:
                continue
            a_off, b_off = offsets.get(m.name, (0.0, 1.0))
            eff_sz = a_off + b_off * float(raw_size)
            if m.min_bp <= eff_sz <= m.max_bp:
                return m, eff_sz
        return None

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
            if ev.double() and lab is None and not pn.is_overlay:
                mk_d = self._marker_at(pn, v.x())
                hit = self._nearest_trace_peak(
                    pn, float(v.x()), float(v.y()), preferred_dye=(mk_d.dye_index if mk_d else None)
                )
                if hit:
                    self.add_manual_peak_allele(pn, hit)
        elif ev.button() == Qt.RightButton:
            ev.accept()
            self._context_menu(pn, v, lab, ev.screenPos())

    def _build_context_menu(self, pn: Pane, v, lab) -> QMenu:
        menu = QMenu(self)
        p = self.panel(pn)
        vx = float(v.x())
        vy = float(v.y())

        mk = self._marker_at(pn, vx)
        peak_hit = (
            self._nearest_trace_peak(pn, vx, vy, preferred_dye=(mk.dye_index if mk else None))
            if not pn.is_overlay
            else None
        )
        mk_hit_pair = (
            self._marker_for_peak(pn, peak_hit["dye"], peak_hit["raw_size"]) if peak_hit is not None else None
        )
        if mk_hit_pair is not None:
            mk = mk_hit_pair[0]

        if lab and not pn.is_overlay:
            mname, k = lab
            c = pn.calls[mname]
            a = c.alleles[k]
            menu.addSection(f"{mname}: Allele {a.allele} ({a.size:.2f} bp · {a.height:.0f} RFU)")
            menu.addAction("Delete Allele Call", lambda: self.delete_allele(pn, mname, k))
            sub = menu.addMenu("Rename Allele")
            m = p.marker(mname) if p else None
            if m:
                for b in m.bins:
                    sub.addAction(b.name, lambda n=b.name: self.rename_allele(pn, mname, k, n))
                sub.addSeparator()
            sub.addAction("Custom...", lambda: self.rename_allele(pn, mname, k, None))

            if m:
                cands = self._candidate_peaks_in_marker(pn, m, exclude_sizes=tuple(x.size for x in c.alleles))
                rep_sub = menu.addMenu("Replace with Another Peak")
                add_sub = menu.addMenu("Add Another Peak as Allele")
                if cands:
                    for cand in cands:
                        lbl = self._format_candidate_peak_label(cand)
                        rep_sub.addAction(
                            lbl,
                            lambda _=False, _c=cand, _m=m, _k=k: self.add_manual_peak_allele(
                                pn, _c, marker=_m, replace_idx=_k
                            ),
                        )
                        add_sub.addAction(
                            lbl,
                            lambda _=False, _c=cand, _m=m: self.add_manual_peak_allele(pn, _c, marker=_m),
                        )
                else:
                    a_none1 = rep_sub.addAction("No other peaks in marker window")
                    a_none1.setEnabled(False)
                    a_none2 = add_sub.addAction("No other peaks in marker window")
                    a_none2.setEnabled(False)

        peak_bp = float(peak_hit["raw_size"]) if peak_hit is not None else None
        if peak_hit is not None and not pn.is_overlay:
            d = int(peak_hit["dye"])
            sub_tag = " · sub-threshold" if not peak_hit["detected"] else ""
            if mk_hit_pair is not None:
                mk_h, eff_h = mk_hit_pair
                cur_c = pn.calls.get(mk_h.name)
                already_called = cur_c is not None and any(abs(al.size - eff_h) < 0.15 for al in cur_c.alleles)
                if not already_called:
                    b_hit = mk_h.bin_for(eff_h)
                    bin_lbl = f"Bin {b_hit.name}" if b_hit else "off-bin ?"
                    menu.addSection(
                        f"Peak {DYE_COLOURS[d]} · {eff_h:.2f} bp · {peak_hit['height']:.0f} RFU{sub_tag}"
                    )
                    menu.addAction(
                        f"+ Add Peak as Allele ({bin_lbl})",
                        lambda _=False, _pk=peak_hit, _m=mk_h: self.add_manual_peak_allele(pn, _pk, marker=_m),
                    )
                    if cur_c and cur_c.alleles:
                        if lab and lab[0] == mk_h.name and 0 <= lab[1] < len(cur_c.alleles):
                            al_t = cur_c.alleles[lab[1]]
                            menu.addAction(
                                f"⇄ Replace Allele {al_t.allele} ({al_t.size:.2f} bp) with This Peak",
                                lambda _=False, _pk=peak_hit, _m=mk_h, _k=lab[1]: self.add_manual_peak_allele(
                                    pn, _pk, marker=_m, replace_idx=_k
                                ),
                            )
                        elif len(cur_c.alleles) == 1:
                            al_t = cur_c.alleles[0]
                            menu.addAction(
                                f"⇄ Replace {mk_h.name} Call ({al_t.allele}) with This Peak",
                                lambda _=False, _pk=peak_hit, _m=mk_h: self.add_manual_peak_allele(
                                    pn, _pk, marker=_m, replace_idx=0
                                ),
                            )
                        else:
                            rep_here = menu.addMenu(f"⇄ Replace {mk_h.name} Call with This Peak")
                            for idx_a, al_t in enumerate(cur_c.alleles):
                                rep_here.addAction(
                                    f"Replace {al_t.allele} ({al_t.size:.2f} bp)",
                                    lambda _=False, _pk=peak_hit, _m=mk_h, _k=idx_a: self.add_manual_peak_allele(
                                        pn, _pk, marker=_m, replace_idx=_k
                                    ),
                                )
            elif not lab and peak_hit["detected"]:
                menu.addSection(
                    f"Peak {DYE_COLOURS[d]} · {peak_bp:.2f} bp · {peak_hit['height']:.0f} RFU"
                )
                menu.addAction(
                    "Add Allele Call",
                    lambda _=False, _pk=peak_hit: self.add_manual_peak_allele(pn, _pk),
                )

        if mk:
            a_off, b_off = self._marker_offset(mk.name)
            eff_vx = a_off + b_off * vx
            eff_peak_bp = (a_off + b_off * peak_bp) if peak_bp is not None else None
            menu.addSection(f"Marker {mk.name} ({mk.min_bp:.1f}–{mk.max_bp:.1f} bp)")
            if not pn.is_overlay and not (lab and lab[0] == mk.name):
                cur_c_mk = pn.calls.get(mk.name)
                ex_sz = tuple(x.size for x in cur_c_mk.alleles) if cur_c_mk else ()
                mk_cands = self._candidate_peaks_in_marker(pn, mk, exclude_sizes=ex_sz)
                if mk_cands:
                    pick_sub = menu.addMenu(f"Pick Peak as Allele ({mk.name})")
                    for cand in mk_cands:
                        pick_sub.addAction(
                            self._format_candidate_peak_label(cand),
                            lambda _=False, _c=cand, _m=mk: self.add_manual_peak_allele(pn, _c, marker=_m),
                        )
            snap_bp = eff_peak_bp if (eff_peak_bp is not None and mk.min_bp <= eff_peak_bp <= mk.max_bp) else eff_vx
            menu.addAction(f"Add Bin Here ({snap_bp:.2f} bp)...", lambda: self.add_bin_dialog(pn, mk, snap_bp))

            hit_bin = mk.bin_for(eff_vx)
            if hit_bin:
                b_sub = menu.addMenu(f"Bin '{hit_bin.name}' ({hit_bin.size:.2f} ± {hit_bin.left:.2f} bp)")
                b_sub.addAction("Edit Bin (Name, Size && Width)...", lambda: self.edit_bin_dialog(pn, mk, hit_bin))
                b_sub.addAction("Widen Bin (+0.10 bp)", lambda: self.adjust_bin_width(pn, mk, hit_bin, 0.10))
                b_sub.addAction("Narrow Bin (-0.10 bp)", lambda: self.adjust_bin_width(pn, mk, hit_bin, -0.10))
                b_sub.addSeparator()
                b_sub.addAction(f"Delete Bin '{hit_bin.name}'", lambda: self.delete_bin(pn, mk, hit_bin))

            m_sub = menu.addMenu(f"Marker Range ({mk.name})")
            m_sub.addAction("Edit Min / Max bp...", lambda: self.edit_marker_range_dialog(pn, mk))
            m_sub.addAction(f"Set Left Boundary Here ({eff_vx:.2f} bp)", lambda: self.edit_marker_range_dialog(pn, mk, ("left", eff_vx)))
            m_sub.addAction(f"Set Right Boundary Here ({eff_vx:.2f} bp)", lambda: self.edit_marker_range_dialog(pn, mk, ("right", eff_vx)))

            has_off = abs(a_off) > 1e-4 or abs(b_off - 1.0) > 1e-4
            off_lbl = f"Run Mobility Offset ({mk.name}: {a_off:+.2f} bp)" if has_off else f"Run Mobility Offset ({mk.name})"
            off_sub = menu.addMenu(off_lbl)
            off_sub.addAction("Auto-Align Marker Offset to Bins (This Project)...", lambda: self.auto_align_marker_offset(mk))
            off_sub.addAction("Set Manual Offset (Shift / Slope)...", lambda: self.edit_marker_offset_dialog(mk))
            a_rst = off_sub.addAction("Reset Offset to 0", lambda: self.reset_marker_offset(mk))
            a_rst.setEnabled(has_off)

            if not pn.is_overlay:
                cur_rs = pn.review_statuses.get(mk.name, "")
                a_mrev = menu.addAction(
                    f"✓ Mark {mk.name} as Reviewed" + (" (active)" if cur_rs == "reviewed" else ""),
                    lambda _=False, _pn=pn, _m=mk.name: self.set_marker_review_status(_pn, _m, "reviewed"),
                )
                a_mflg = menu.addAction(
                    f"⚑ Flag {mk.name} for Later Review" + (" (active)" if cur_rs == "flagged" else ""),
                    lambda _=False, _pn=pn, _m=mk.name: self.set_marker_review_status(_pn, _m, "flagged"),
                )
                a_mclr = menu.addAction(
                    f"Clear {mk.name} Review Status",
                    lambda _=False, _pn=pn, _m=mk.name: self.set_marker_review_status(_pn, _m, ""),
                )
                a_mclr.setEnabled(bool(cur_rs))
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
        menu.addAction("Zoom To Exact bp / RFU...", self.zoom_to_dialog)
        menu.addAction("Zoom to Genotyping Region", self.zoom_genotyping_region)
        menu.addAction("Full Trace View", self.zoom_full_trace)
        menu.addAction("Default Layout", self.reset_default_layout)
        menu.addSeparator()
        menu.addAction("Toggle Peak / Sizing Table", self.peak_table_btn.toggle)
        menu.addAction("Sample Info / Raw && EPT...", lambda: self.open_sample_inspector(pn.sid))
        menu.addAction("Open Size Match Editor...", lambda: self.openSizeMatch.emit([pn.sid]))
        menu.addAction("Export / Print Plots...", self.export_plots_dialog)
        return menu

    def _context_menu(self, pn: Pane, v, lab, screen_pos):
        menu = self._build_context_menu(pn, v, lab)
        menu.exec(screen_pos.toPoint())

    def _marker_at(self, pn: Pane, x) -> Optional[Marker]:
        p = self.panel(pn)
        if not p:
            return None
        vis = self.pane_Visible_dyes(pn)
        offsets = self.ar.project_marker_offsets(self.pid)
        cands = []
        for m in p.markers:
            if m.dye_index not in vis:
                continue
            a_off, b_off = offsets.get(m.name, (0.0, 1.0))
            eff_x = a_off + b_off * float(x)
            if m.min_bp <= eff_x <= m.max_bp:
                cands.append(m)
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

    def add_manual_peak_allele(
        self,
        pn: Pane,
        peak: dict,
        *,
        marker: Optional[Marker] = None,
        replace_idx: Optional[int] = None,
    ) -> bool:
        """Add (or replace an existing allele with) any detected or sub-threshold peak on the trace."""
        if pn.is_overlay or pn.ana is None:
            return False
        d = int(peak["dye"])
        raw_size = float(peak["raw_size"])
        if marker is not None:
            a_off, b_off = self._marker_offset(marker.name)
            m, size = marker, a_off + b_off * raw_size
        else:
            pair = self._marker_for_peak(pn, d, raw_size)
            if pair is None:
                self.status.showMessage("Peak is outside all marker windows of the panel", 4000)
                return False
            m, size = pair
        old = pn.calls.get(m.name)
        new = copy.deepcopy(self._current(pn, m.name))
        b = m.bin_for(size)
        new_call = AlleleCall(
            b.name if b else "?",
            float(size),
            float(peak["height"]),
            float(peak["area"]),
            int(peak["scan"]),
            edited=True,
        )
        if replace_idx is not None and 0 <= replace_idx < len(new.alleles):
            if any(i != replace_idx and abs(a.size - size) < 0.05 for i, a in enumerate(new.alleles)):
                return False
            new.alleles[replace_idx] = new_call
            self.selected = None
            action = "replace allele with peak"
        else:
            if any(abs(a.size - size) < 0.05 for a in new.alleles):
                return False
            new.alleles.append(new_call)
            action = "add allele"
        new.alleles.sort(key=lambda a: a.size)
        new.flags = [f for f in new.flags if f != "NC"]
        self._push(pn, old, new, action)
        return True

    def add_allele(self, pn: Pane, d: int, j: int):
        if pn.ana is None or d >= len(pn.ana.peaks) or not (0 <= j < len(pn.ana.peaks[d].scan)):
            return
        pt = pn.ana.peaks[d]
        self.add_manual_peak_allele(
            pn,
            {
                "dye": d,
                "raw_size": float(pn.ana.peak_sizes[d][j]),
                "height": float(pt.height[j]),
                "area": float(pt.area[j]),
                "scan": int(pt.scan[j]),
                "detected": True,
                "peak_idx": j,
            },
        )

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
        old_text = c.comment if c else ""
        text, ok = QInputDialog.getText(self, "Comment", f"Comment for {mname}:", text=old_text)
        if ok and c is not None and text != old_text:
            self.undo.push(EditCommentCommand(self, pn.sid, mname, old_text, text))

    def call_edited(self, sid: int):
        for pn in self.panes:
            if pn.sid == sid:
                self.load_calls(pn)
                self.draw_labels(pn)
        self.callsChanged.emit(sid)
        if self.peak_table_btn.isChecked():
            self._pt_timer.start()

    def sizing_changed(self, sids):
        for sid in sids:
            self.cache.pop(sid, None)
        self._uniform_y_cache.clear()
        self.show_page(self.page, preserve_x=True)
