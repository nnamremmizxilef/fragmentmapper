"""Size Match Editor: inspect, curate, and batch-apply internal size standard calibration."""
from __future__ import annotations

import json
from typing import Dict, List, Optional, Tuple

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QPoint, QSize, Qt, QTimer, Signal
from PySide6.QtGui import QKeySequence, QShortcut, QUndoCommand, QUndoStack
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QComboBox,
    QDialog,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QMessageBox,
    QPushButton,
    QSizePolicy,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..core.archive import Archive
from ..core.panels import DYE_HEX
from ..core.peaks import find_trace_peaks, preprocess
from ..core.project import ProjectAnalyser, std_channel
from ..core.sizing import SIZING_METHODS, Calibrator, resize_manual, size_sample
from .common import app_icon, icon, status_icon
from .theme import (
    FlowLayout,
    active_theme_tokens,
    clamp_window_to_screen,
    configure_resizable_window,
    plot_font,
    style_clean_plot,
    theme_dye_hex,
)
from .viewbox import SizeMatchViewBox


class _EditDraftsCommand(QUndoCommand):
    """Undoable calibration draft snapshot for one or more samples in SizeMatchEditor."""

    def __init__(self, dlg: "SizeMatchEditor", before: Dict[int, dict], after: Dict[int, dict], text: str):
        super().__init__(text)
        self.dlg = dlg
        self.before = before
        self.after = after

    def _apply(self, snap: Dict[int, dict]):
        for sid, state in snap.items():
            d = self.dlg._drafts.get(sid)
            if d is None:
                continue
            d["scans"] = list(state["scans"])
            d["sizes"] = list(state["sizes"])
            d["sizing_method"] = state["sizing_method"]
            d["manual"] = state["manual"]
            d["sq_override"] = bool(state.get("sq_override", False))
            d["dirty"] = state["dirty"]
            self.dlg._refresh_list_item(d["idx"])
        if self.dlg.cur is not None:
            self.dlg.alg_cb.blockSignals(True)
            self.dlg.alg_cb.setCurrentText(self.dlg.cur["sizing_method"])
            self.dlg.alg_cb.blockSignals(False)
            self.dlg._sync_override_sq_btn()
            self.dlg.draw(preserve_zoom=True)

    def redo(self):
        self._apply(self.after)

    def undo(self):
        self._apply(self.before)


def _algorithm_residuals(x: np.ndarray, s: np.ndarray, alg: str) -> Tuple[np.ndarray, str]:
    """Compute true per-algorithm residuals (nt) for the Residuals plot & table.

    - poly2 / poly3: direct model fit residuals (fitted_size - nominal_size).
    - local_southern / cubic_spline: leave-one-out (LOO) cross-validation residuals
      on interior knots (since interpolating curves pass identically through every knot),
      plus 4th-order endpoint residuals for the first/last standard peaks.
    """
    n = len(x)
    if alg in ("poly2", "poly3"):
        cal = Calibrator(x, s, alg)
        r = cal.size(x, extrapolate=True) - s
        lbl = "2nd-Order Poly Residual (nt)" if alg == "poly2" else "3rd-Order Poly Residual (nt)"
        return np.nan_to_num(r, nan=0.0), lbl

    r = np.zeros(n, dtype=float)
    poly4 = np.polyval(np.polyfit(x, s, min(4, n - 1)), x) - s
    r[0] = poly4[0]
    r[-1] = poly4[-1]
    for i in range(1, n - 1):
        xm = np.delete(x, i)
        sm = np.delete(s, i)
        try:
            cal = Calibrator(xm, sm, alg)
            pred = float(cal.size(np.array([x[i]]), extrapolate=True)[0])
            r[i] = pred - s[i] if np.isfinite(pred) else poly4[i]
        except Exception:
            r[i] = poly4[i]
    lbl = "Local Southern LOO Residual (nt)" if alg == "local_southern" else "Cubic Spline LOO Residual (nt)"
    return r, lbl


class SizeMatchEditor(QDialog):
    sizingChanged = Signal(list)

    def __init__(
        self,
        archive: Archive,
        analyser: ProjectAnalyser,
        pid: int,
        rows: List[dict],
        parent=None,
        *,
        active_sample_id: Optional[int] = None,
        checked_sample_ids: Optional[set[int]] = None,
    ):
        super().__init__(parent)
        self.ar, self.an, self.pid = archive, analyser, pid
        self.rows = list(rows)
        self._embedded = False
        self._show_inner_sidebar = True
        self._external_selected_sids: set[int] = (
            set(checked_sample_ids) if checked_sample_ids is not None else {int(r["sample_id"]) for r in self.rows}
        )
        self._syncing_scope = False
        self.an.reload_library()
        configure_resizable_window(self)
        self.setWindowTitle("Size Match Editor")
        self.setWindowIcon(app_icon())
        self.setMinimumSize(0, 0)
        clamp_window_to_screen(self, 1320, 760)

        # Per-sample persistent in-memory drafts keyed by sample_id so switching samples never loses edits
        self._drafts: Dict[int, dict] = {}
        self.cur: Optional[dict] = None
        self.selected_peak_scan: Optional[float] = None
        self._peak_fill_items: list = []
        self._updating_table = False
        self._syncing_range = False
        self._status_note = ""

        # Local Undo/Redo stack (separate from Zoom/Pan history)
        self.undo = QUndoStack(self)

        # Independent Zoom/Pan history per loaded sample
        self._view_history: List[Tuple[float, float, float, float]] = []
        self._view_idx: int = -1
        self._restoring_view: bool = False
        self._vh_timer = QTimer(self)
        self._vh_timer.setSingleShot(True)
        self._vh_timer.setInterval(260)
        self._vh_timer.timeout.connect(self._commit_view_history)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.split = QSplitter(Qt.Horizontal)
        self.split.setChildrenCollapsible(False)
        self.split.setHandleWidth(6)

        # --- Left Sidebar: Checkable & Multi-Selectable Sample List ---
        self.sidebar = QWidget()
        self.sidebar.setObjectName("SidebarPanel")
        self.sidebar.setMinimumWidth(135)
        self.sidebar.setMaximumWidth(540)
        sl = QVBoxLayout(self.sidebar)
        sl.setContentsMargins(10, 10, 10, 10)
        sl.setSpacing(6)

        hdr_row = QHBoxLayout()
        hdr_row.setContentsMargins(0, 0, 0, 0)
        hdr_row.setSpacing(6)
        hdr = QLabel("SAMPLES")
        hdr.setObjectName("SidebarTitle")
        hdr_row.addWidget(hdr)
        hdr_row.addStretch(1)
        self.sel_lbl = QLabel()
        self.sel_lbl.setStyleSheet("color: #6E6E73; font-size: 11px;")
        hdr_row.addWidget(self.sel_lbl)
        sl.addLayout(hdr_row)

        self.filter_edit = QLineEdit()
        self.filter_edit.setPlaceholderText("Filter samples...")
        self.filter_edit.setClearButtonEnabled(True)
        self.filter_edit.textChanged.connect(self._apply_list_filter)
        sl.addWidget(self.filter_edit)

        self.low_sq_chk = QCheckBox("Only Low / Check SQ")
        self.low_sq_chk.toggled.connect(self._apply_list_filter)
        sl.addWidget(self.low_sq_chk)

        chk_row = FlowLayout(h_spacing=4, v_spacing=3)
        for text, mode in (("All", "all"), ("None", "none"), ("Low SQ", "low")):
            b = QPushButton(text)
            b.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
            b.setStyleSheet(
                "QPushButton { padding: 2px 9px; font-size: 11px; min-height: 20px; min-width: 0px; }"
            )
            b.clicked.connect(lambda _=False, m=mode: self._set_checks(m))
            chk_row.addWidget(b)
        sl.addLayout(chk_row)

        self.list = QListWidget()
        self.list.setObjectName("SidebarList")
        self.list.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.list.setContextMenuPolicy(Qt.CustomContextMenu)
        self.list.customContextMenuRequested.connect(self._sample_list_context_menu)
        init_row = 0
        for i, r in enumerate(self.rows):
            sid_i = int(r["sample_id"])
            it = QListWidgetItem()
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable | Qt.ItemIsEnabled | Qt.ItemIsSelectable)
            is_chk = True if checked_sample_ids is None else (sid_i in checked_sample_ids)
            it.setCheckState(Qt.Checked if is_chk else Qt.Unchecked)
            it.setData(Qt.UserRole, i)
            self.list.addItem(it)
            self._refresh_list_item(i)
            if active_sample_id is not None and sid_i == int(active_sample_id):
                init_row = i
        self.list.itemChanged.connect(lambda *_: self._update_sel_label())
        self.list.currentRowChanged.connect(self.load)
        sl.addWidget(self.list, 1)

        # --- Center + Right Workspace ---
        self.right_pane = QWidget()
        self.right_pane.setMinimumWidth(340)
        self.right_pane.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        rl = QVBoxLayout(self.right_pane)
        rl.setContentsMargins(10, 8, 10, 8)
        rl.setSpacing(6)

        _compact_btn_qss = "QPushButton { padding: 4px 10px; font-size: 11.5px; min-height: 22px; min-width: 0px; }"

        def _grp(*widgets) -> QWidget:
            gw = QWidget()
            gl = QHBoxLayout(gw)
            gl.setContentsMargins(0, 0, 0, 0)
            gl.setSpacing(4)
            for wg in widgets:
                gl.addWidget(wg)
            gw.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
            return gw

        # Top control card: Line 1 = Sample summary; Line 2 = Algorithm + Min RFU + Lower Plot + Override SQ
        ctrl_card = QFrame()
        ctrl_card.setObjectName("SurfaceCard")
        ctrl_card.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Minimum)
        cl_outer = QVBoxLayout(ctrl_card)
        cl_outer.setContentsMargins(9, 6, 9, 6)
        cl_outer.setSpacing(5)

        info_row = QHBoxLayout()
        info_row.setContentsMargins(0, 0, 0, 0)
        info_row.setSpacing(6)
        self.info = QLabel()
        self.info.setWordWrap(False)
        self.info.setMinimumWidth(0)
        self.info.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        info_row.addWidget(self.info, 1)

        self.lbl_sample_pos = QLabel()
        self.lbl_sample_pos.setStyleSheet("color: #6E6E73; font-size: 11px;")
        info_row.addWidget(self.lbl_sample_pos)

        self.btn_prev_sample = QToolButton()
        self.btn_prev_sample.setText("‹")
        self.btn_prev_sample.setFixedSize(22, 22)
        self.btn_prev_sample.setStyleSheet("QToolButton { font-size: 14px; font-weight: 600; padding: 0px; }")
        self.btn_prev_sample.setToolTip("Previous sample")
        self.btn_prev_sample.clicked.connect(lambda: self.step_sample(-1))
        info_row.addWidget(self.btn_prev_sample)

        self.btn_next_sample = QToolButton()
        self.btn_next_sample.setText("›")
        self.btn_next_sample.setFixedSize(22, 22)
        self.btn_next_sample.setStyleSheet("QToolButton { font-size: 14px; font-weight: 600; padding: 0px; }")
        self.btn_next_sample.setToolTip("Next sample")
        self.btn_next_sample.clicked.connect(lambda: self.step_sample(1))
        info_row.addWidget(self.btn_next_sample)
        cl_outer.addLayout(info_row)

        cl = FlowLayout(h_spacing=8, v_spacing=4)

        self.alg_cb = QComboBox()
        self.alg_cb.addItems(SIZING_METHODS)
        self.alg_cb.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        self.alg_cb.setToolTip(
            "Calibration curve used to map scan numbers to base pairs (local_southern is standard for SSRs)"
        )
        self.alg_cb.currentTextChanged.connect(self._on_params_changed)
        cl.addWidget(_grp(QLabel("Alg:"), self.alg_cb))

        self.min_rfu_sb = QSpinBox()
        self.min_rfu_sb.setRange(5, 10000)
        self.min_rfu_sb.setSingleStep(10)
        self.min_rfu_sb.setValue(50)
        self.min_rfu_sb.setFixedWidth(72)
        self.min_rfu_sb.setToolTip("Minimum fluorescence height (RFU) to detect candidate peaks in the size-standard channel")
        self.min_rfu_sb.valueChanged.connect(self._redetect_peaks)
        cl.addWidget(_grp(QLabel("Min RFU:"), self.min_rfu_sb))

        self.bot_mode_cb = QComboBox()
        self.bot_mode_cb.addItems(["Residuals (nt)", "Calibration Curve"])
        self.bot_mode_cb.setSizeAdjustPolicy(QComboBox.AdjustToContents)
        self.bot_mode_cb.setToolTip("Switch lower diagnostic plot between sizing residuals (nt) and the full scan→nt calibration curve")
        self.bot_mode_cb.currentIndexChanged.connect(lambda _: self.draw(preserve_zoom=True))
        cl.addWidget(_grp(QLabel("Lower:"), self.bot_mode_cb))

        self.btn_override_sq = QPushButton("Override SQ")
        self.btn_override_sq.setCheckable(True)
        self.btn_override_sq.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
        self.btn_override_sq.setStyleSheet(_compact_btn_qss)
        self.btn_override_sq.setToolTip(
            "Manually certify sizing as Pass (SQ = 1.00) for all checked samples after visually confirming every ladder peak is correct"
        )
        self.btn_override_sq.clicked.connect(self._on_override_sq_toggled)
        cl.addWidget(self.btn_override_sq)
        cl_outer.addLayout(cl)

        rl.addWidget(ctrl_card)

        # Explicit Scale Window & Peak Selection Bar (wraps cleanly on narrow laptops)
        scale_card = QFrame()
        scale_card.setObjectName("SurfaceCard")
        scale_card.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Minimum)
        zl = FlowLayout(scale_card, margin=7, h_spacing=7, v_spacing=4)

        self.x_min_sb = QSpinBox()
        self.x_min_sb.setRange(0, 200000)
        self.x_min_sb.setSingleStep(200)
        self.x_min_sb.setFixedWidth(78)
        self.x_min_sb.setKeyboardTracking(False)
        self.x_min_sb.valueChanged.connect(self._apply_spinbox_zoom)

        self.x_max_sb = QSpinBox()
        self.x_max_sb.setRange(10, 200000)
        self.x_max_sb.setSingleStep(200)
        self.x_max_sb.setValue(9000)
        self.x_max_sb.setFixedWidth(78)
        self.x_max_sb.setKeyboardTracking(False)
        self.x_max_sb.valueChanged.connect(self._apply_spinbox_zoom)
        zl.addWidget(_grp(QLabel("Scan:"), self.x_min_sb, QLabel("–"), self.x_max_sb))

        self.y_max_sb = QSpinBox()
        self.y_max_sb.setRange(20, 200000)
        self.y_max_sb.setSingleStep(100)
        self.y_max_sb.setValue(2000)
        self.y_max_sb.setFixedWidth(82)
        self.y_max_sb.setKeyboardTracking(False)
        self.y_max_sb.valueChanged.connect(self._apply_spinbox_zoom)
        zl.addWidget(_grp(QLabel("RFU:"), self.y_max_sb))

        self.btn_zoom_back = QToolButton()
        self.btn_zoom_back.setIcon(icon("back"))
        self.btn_zoom_back.setIconSize(QSize(13, 13))
        self.btn_zoom_back.setFixedSize(26, 24)
        self.btn_zoom_back.setStyleSheet("QToolButton { padding: 2px; }")
        self.btn_zoom_back.setToolTip("Zoom / Pan Back (Alt+Left)")
        self.btn_zoom_back.setEnabled(False)
        self.btn_zoom_back.clicked.connect(self.zoom_back)

        self.btn_zoom_fwd = QToolButton()
        self.btn_zoom_fwd.setIcon(icon("forward"))
        self.btn_zoom_fwd.setIconSize(QSize(13, 13))
        self.btn_zoom_fwd.setFixedSize(26, 24)
        self.btn_zoom_fwd.setStyleSheet("QToolButton { padding: 2px; }")
        self.btn_zoom_fwd.setToolTip("Zoom / Pan Forward (Alt+Right)")
        self.btn_zoom_fwd.setEnabled(False)
        self.btn_zoom_fwd.clicked.connect(self.zoom_forward)

        self.btn_reset_zoom = QPushButton("Reset")
        self.btn_reset_zoom.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
        self.btn_reset_zoom.setStyleSheet(_compact_btn_qss)
        self.btn_reset_zoom.setToolTip("Reset window to the calibrated size-standard region")
        self.btn_reset_zoom.clicked.connect(self.reset_zoom)

        self.btn_full_zoom = QPushButton("Full")
        self.btn_full_zoom.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
        self.btn_full_zoom.setStyleSheet(_compact_btn_qss)
        self.btn_full_zoom.setToolTip("Show entire capillary scan trace from scan 0 to end")
        self.btn_full_zoom.clicked.connect(self.zoom_full_trace)
        zl.addWidget(_grp(self.btn_zoom_back, self.btn_zoom_fwd, self.btn_reset_zoom, self.btn_full_zoom))

        sc_vb = QShortcut(QKeySequence("Alt+Left"), self)
        sc_vb.setContext(Qt.WidgetWithChildrenShortcut)
        sc_vb.activated.connect(self.zoom_back)
        sc_vf = QShortcut(QKeySequence("Alt+Right"), self)
        sc_vf.setContext(Qt.WidgetWithChildrenShortcut)
        sc_vf.activated.connect(self.zoom_forward)

        self.btn_assign_peak = QPushButton("Assign ▾")
        self.btn_assign_peak.setSizePolicy(QSizePolicy.Fixed, QSizePolicy.Fixed)
        self.btn_assign_peak.setStyleSheet(_compact_btn_qss)
        self.btn_assign_peak.setEnabled(False)
        self.btn_assign_peak.setToolTip("Assign or remove a standard fragment size for the highlighted peak")
        self.btn_assign_peak.clicked.connect(self._open_assign_menu_from_btn)
        zl.addWidget(self.btn_assign_peak)

        self.sel_peak_lbl = QLabel("Peak: none")
        self.sel_peak_lbl.setAlignment(Qt.AlignLeft | Qt.AlignVCenter)
        self.sel_peak_lbl.setStyleSheet("color: #6E6E73; font-size: 11px; padding-left: 2px;")
        zl.addWidget(self.sel_peak_lbl)

        rl.addWidget(scale_card)

        # Plot + Fragment Table horizontal split
        self.inner_split = QSplitter(Qt.Horizontal)
        self.inner_split.setChildrenCollapsible(False)
        self.inner_split.setHandleWidth(6)

        self.glw = pg.GraphicsLayoutWidget()
        self.glw.setBackground(str(active_theme_tokens()["plot_bg"]))
        self.glw.ci.layout.setSpacing(10)
        self.glw.ci.layout.setContentsMargins(8, 8, 10, 8)

        self.p_trace = self.glw.addPlot(row=0, col=0, viewBox=SizeMatchViewBox())
        self.p_trace.setMenuEnabled(False)
        style_clean_plot(self.p_trace, bottom_label="Scan Number", left_label="Fluorescence (RFU)", left_width=58)
        self.p_trace.vb.sigRangeChanged.connect(self._on_view_range_changed)

        self.p_fit = self.glw.addPlot(row=1, col=0)
        self.p_fit.setMenuEnabled(False)
        style_clean_plot(
            self.p_fit,
            bottom_label="Standard Fragment Length (nt)",
            left_label="Residual (nt)",
            left_width=58,
        )
        self.glw.ci.layout.setRowStretchFactor(0, 3)
        self.glw.ci.layout.setRowStretchFactor(1, 2)
        self.glw.scene().sigMouseClicked.connect(self._clicked)
        self.inner_split.addWidget(self.glw)

        # Right-side Interactive Standard Fragments Table + Explicit Batch Scope
        frag_panel = QWidget()
        frag_panel.setMinimumWidth(195)
        frag_panel.setMaximumWidth(480)
        fl = QVBoxLayout(frag_panel)
        fl.setContentsMargins(6, 0, 0, 0)
        fl.setSpacing(4)
        fl.addWidget(QLabel("<b>Standard Fragments</b> <span style='color:#6E6E73;font-size:11px;'>(untick to exclude)</span>"))

        scope_row = QHBoxLayout()
        scope_row.setContentsMargins(0, 0, 0, 0)
        scope_row.setSpacing(5)
        lbl_sc = QLabel("Batch:")
        lbl_sc.setStyleSheet("font-size: 11px; font-weight: 600;")
        scope_row.addWidget(lbl_sc)
        self.batch_scope_cb = QComboBox()
        self.batch_scope_cb.setToolTip(
            "Controls which samples receive fragment exclusions, Algorithm switches, Override SQ, and Auto-Match Batch.\n"
            "Manual peak clicks on the plot ALWAYS apply strictly to the active sample."
        )
        self.batch_scope_cb.currentIndexChanged.connect(self._on_batch_scope_changed)
        scope_row.addWidget(self.batch_scope_cb, 1)
        fl.addLayout(scope_row)

        self.scope_lbl = QLabel()
        self.scope_lbl.setMinimumWidth(0)
        self.scope_lbl.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        self.scope_lbl.setStyleSheet("color: #6E6E73; font-size: 10.5px;")
        fl.addWidget(self.scope_lbl)

        self.frag_table = QTableWidget(0, 4)
        self.frag_table.setAlternatingRowColors(True)
        self.frag_table.verticalHeader().setVisible(False)
        self.frag_table.verticalHeader().setDefaultSectionSize(22)
        self.frag_table.setStyleSheet(
            "QTableWidget::item { padding: 1px 3px; font-size: 11px; } "
            "QHeaderView::section { padding: 2px 3px; font-size: 11px; }"
        )
        self.frag_table.setHorizontalHeaderLabels(["Size", "Scan", "RFU", "Resid."])
        self.frag_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.frag_table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Interactive)
        self.frag_table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Interactive)
        self.frag_table.horizontalHeader().setSectionResizeMode(2, QHeaderView.Interactive)
        self.frag_table.setColumnWidth(0, 74)
        self.frag_table.setColumnWidth(1, 58)
        self.frag_table.setColumnWidth(2, 52)
        self.frag_table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.frag_table.itemChanged.connect(self._on_frag_toggled)
        self.frag_table.itemClicked.connect(self._on_frag_clicked)
        fl.addWidget(self.frag_table, 1)
        self.inner_split.addWidget(frag_panel)
        self.inner_split.setStretchFactor(0, 3)
        self.inner_split.setStretchFactor(1, 1)
        self.inner_split.setSizes([660, 290])

        rl.addWidget(self.inner_split, 1)

        # Quiet single-line interaction hint above compact action buttons (avoids locking horizontal splitter width)
        self.tip_lbl = QLabel(
            "Shift+Drag or Alt+Drag draws a zoom box · Drag pans · Click or right-click any peak to highlight it and assign a fragment size."
        )
        self.tip_lbl.setWordWrap(False)
        self.tip_lbl.setMinimumWidth(0)
        self.tip_lbl.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        self.tip_lbl.setStyleSheet("color: #6E6E73; font-size: 11px;")
        rl.addWidget(self.tip_lbl)

        bl = FlowLayout(h_spacing=5, v_spacing=4)

        self.btn_undo = QPushButton("Undo")
        self.btn_undo.setStyleSheet(_compact_btn_qss)
        self.btn_undo.setEnabled(False)
        self.btn_undo.clicked.connect(self.undo.undo)
        bl.addWidget(self.btn_undo)

        self.btn_redo = QPushButton("Redo")
        self.btn_redo.setStyleSheet(_compact_btn_qss)
        self.btn_redo.setEnabled(False)
        self.btn_redo.clicked.connect(self.undo.redo)
        bl.addWidget(self.btn_redo)

        self.undo.canUndoChanged.connect(lambda *_: self._sync_undo_btns())
        self.undo.canRedoChanged.connect(lambda *_: self._sync_undo_btns())
        self.undo.undoTextChanged.connect(lambda *_: self._sync_undo_btns())
        self.undo.redoTextChanged.connect(lambda *_: self._sync_undo_btns())
        self._sc_undo = QShortcut(QKeySequence.Undo, self)
        self._sc_undo.setContext(Qt.WidgetWithChildrenShortcut)
        self._sc_undo.activated.connect(self.undo.undo)
        self._sc_redo = QShortcut(QKeySequence.Redo, self)
        self._sc_redo.setContext(Qt.WidgetWithChildrenShortcut)
        self._sc_redo.activated.connect(self.undo.redo)

        b_auto = QPushButton("Auto-Match")
        b_auto.setStyleSheet(_compact_btn_qss)
        b_auto.setToolTip("Re-run automatic size-standard matching on the active sample")
        b_auto.clicked.connect(self.auto)
        bl.addWidget(b_auto)

        self.b_auto_batch = QPushButton("Auto Batch")
        self.b_auto_batch.setStyleSheet(_compact_btn_qss)
        self.b_auto_batch.setToolTip("Re-run automatic size-standard matching on all samples in the current Batch scope")
        self.b_auto_batch.clicked.connect(self.auto_checked)
        bl.addWidget(self.b_auto_batch)

        b_clr = QPushButton("Clear")
        b_clr.setStyleSheet(_compact_btn_qss)
        b_clr.setToolTip("Clear assigned size-standard peaks on the active sample")
        b_clr.clicked.connect(self.clear)
        bl.addWidget(b_clr)

        self.b_apply = QPushButton("Apply && Re-Analyze")
        self.b_apply.setObjectName("PrimaryButton")
        self.b_apply.setStyleSheet(_compact_btn_qss)
        self.b_apply.setToolTip("Save calibration edits & algorithm for all checked / modified samples and re-call genotypes")
        self.b_apply.clicked.connect(self.apply)
        bl.addWidget(self.b_apply)

        self.b_close = QPushButton("Close")
        self.b_close.setStyleSheet(_compact_btn_qss)
        self.b_close.clicked.connect(self.close)
        bl.addWidget(self.b_close)

        rl.addLayout(bl)

        self.split.addWidget(self.sidebar)
        self.split.addWidget(self.right_pane)
        self.split.setStretchFactor(0, 0)
        self.split.setStretchFactor(1, 1)
        self.split.setSizes([245, 920])
        lay.addWidget(self.split)

        self._refresh_batch_scope_combo(
            default_mode=(
                "selected"
                if (checked_sample_ids is not None and 1 < len(checked_sample_ids) < len(self.rows))
                else ("active" if (checked_sample_ids is not None and len(checked_sample_ids) == 1) else "all")
            )
        )
        self._update_sel_label()
        if self.rows:
            self.list.setCurrentRow(init_row)
            self._update_sample_nav()

    def set_workspace_mode(self, embedded_in_tab: bool, show_inner_sidebar: bool = True):
        """Hide duplicate inner sample sidebar when docked next to the unified Projects sidebar."""
        self._embedded = bool(embedded_in_tab)
        self._show_inner_sidebar = bool(show_inner_sidebar)
        if hasattr(self, "b_close"):
            self.b_close.setVisible(not self._embedded)
        if hasattr(self, "sidebar"):
            self.sidebar.setVisible(self._show_inner_sidebar)

    def set_embedded(self, embedded: bool):
        self.set_workspace_mode(embedded_in_tab=bool(embedded), show_inner_sidebar=not bool(embedded))

    def apply_appearance(self, _prefs=None):
        """Live-refresh plot background, axis labels, icons, and muted text when theme or accent changes."""
        tok = active_theme_tokens()
        muted = str(tok["text_muted"])
        if hasattr(self, "glw"):
            self.glw.setBackground(str(tok["plot_bg"]))
            style_clean_plot(
                self.p_trace,
                bottom_label="Scan Number",
                left_label="Fluorescence (RFU)",
                left_width=58,
            )
        if hasattr(self, "btn_zoom_back"):
            self.btn_zoom_back.setIcon(icon("back"))
            self.btn_zoom_fwd.setIcon(icon("forward"))
        for lbl, extra in (
            (getattr(self, "sel_lbl", None), "font-size: 11px;"),
            (getattr(self, "lbl_sample_pos", None), "font-size: 11px;"),
            (getattr(self, "sel_peak_lbl", None), "font-size: 11px; padding-left: 4px;"),
            (getattr(self, "scope_lbl", None), "font-size: 10.5px;"),
            (getattr(self, "tip_lbl", None), "font-size: 11px;"),
        ):
            if lbl is not None:
                lbl.setStyleSheet(f"color: {muted}; {extra}")
        if self.cur is not None:
            self.draw(preserve_zoom=True)

    def step_sample(self, delta: int):
        if not self.rows:
            return
        cur = max(0, self.list.currentRow())
        nxt = max(0, min(len(self.rows) - 1, cur + delta))
        if nxt != cur:
            self.list.setCurrentRow(nxt)

    def _update_sample_nav(self):
        n = len(self.rows)
        cur = self.list.currentRow()
        if hasattr(self, "lbl_sample_pos"):
            self.lbl_sample_pos.setText(f"{cur + 1}/{n}" if n > 0 and cur >= 0 else "")
            self.btn_prev_sample.setVisible(n > 1)
            self.btn_next_sample.setVisible(n > 1)
            self.btn_prev_sample.setEnabled(cur > 0)
            self.btn_next_sample.setEnabled(0 <= cur < n - 1)

    def select_sample(self, sid: int):
        """Switch active sample in Size Match Editor to *sid* if present."""
        for i, r in enumerate(self.rows):
            if int(r["sample_id"]) == int(sid):
                self.list.setCurrentRow(i)
                it = self.list.item(i)
                if it is not None:
                    self.list.scrollToItem(it)
                self._update_sample_nav()
                break

    def set_external_selection(
        self, active_sid: Optional[int] = None, selected_sids: Optional[List[int]] = None
    ):
        """Sync active sample and batch scope when user clicks/Cmd-clicks in the unified Projects sidebar."""
        valid = {int(r["sample_id"]) for r in self.rows}
        sel_clean = [int(s) for s in (selected_sids or []) if int(s) in valid]
        if active_sid is not None and int(active_sid) in valid:
            self.select_sample(int(active_sid))
        elif sel_clean:
            self.select_sample(sel_clean[0])
        if not sel_clean or len(sel_clean) == len(self.rows):
            self._external_selected_sids = set(valid)
            mode = "all"
        elif len(sel_clean) == 1:
            self._external_selected_sids = {sel_clean[0]}
            mode = "active"
        else:
            self._external_selected_sids = set(sel_clean)
            mode = "selected"
        self._refresh_batch_scope_combo(default_mode=mode)
        self._apply_batch_scope_to_checks(mode)

    def _refresh_batch_scope_combo(self, default_mode: Optional[str] = None):
        if not hasattr(self, "batch_scope_cb"):
            return
        cur_mode = default_mode or self.batch_scope_cb.currentData() or "active"
        n_all = len(self.rows)
        n_sel = len(self._external_selected_sids)
        n_low = sum(
            1
            for i in range(self.list.count())
            if self.list.item(i).data(Qt.UserRole + 1) != "pass"
        )
        self._syncing_scope = True
        try:
            self.batch_scope_cb.blockSignals(True)
            self.batch_scope_cb.clear()
            self.batch_scope_cb.addItem("This sample only", "active")
            if 1 < n_sel < n_all:
                self.batch_scope_cb.addItem(f"Selected ({n_sel})", "selected")
            self.batch_scope_cb.addItem(f"Low / Check SQ ({n_low})", "low_sq")
            self.batch_scope_cb.addItem(f"All samples ({n_all})", "all")
            idx = self.batch_scope_cb.findData(cur_mode)
            if idx < 0:
                idx = 0
            self.batch_scope_cb.setCurrentIndex(idx)
            self.batch_scope_cb.blockSignals(False)
        finally:
            self._syncing_scope = False

    def _apply_batch_scope_to_checks(self, mode: str):
        cur_row = self.list.currentRow()
        self.list.blockSignals(True)
        try:
            for i in range(self.list.count()):
                it = self.list.item(i)
                sid_i = int(self.rows[i]["sample_id"])
                st = it.data(Qt.UserRole + 1)
                if mode == "all":
                    chk = True
                elif mode == "low_sq":
                    chk = st != "pass"
                elif mode == "selected":
                    chk = sid_i in self._external_selected_sids
                else:  # "active"
                    chk = i == cur_row
                it.setCheckState(Qt.Checked if chk else Qt.Unchecked)
        finally:
            self.list.blockSignals(False)
        self._update_sel_label()

    def _on_batch_scope_changed(self, _idx: int = 0):
        if self._syncing_scope:
            return
        mode = str(self.batch_scope_cb.currentData() or "active")
        self._apply_batch_scope_to_checks(mode)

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
            lambda: self._set_items_check_state(sel_items, Qt.Checked),
        )
        menu.addAction(
            f"Uncheck Selected ({n})",
            lambda: self._set_items_check_state(sel_items, Qt.Unchecked),
        )
        menu.addAction(
            f"Check Only Selected ({n})",
            lambda: self._check_only_items(sel_items),
        )
        menu.exec(self.list.viewport().mapToGlobal(pos))

    def _set_items_check_state(self, items: List[QListWidgetItem], state: Qt.CheckState):
        self.list.blockSignals(True)
        try:
            for it in items:
                it.setCheckState(state)
        finally:
            self.list.blockSignals(False)
        self._update_sel_label()

    def _check_only_items(self, items: List[QListWidgetItem]):
        keep = {id(it) for it in items}
        self.list.blockSignals(True)
        try:
            for i in range(self.list.count()):
                it = self.list.item(i)
                it.setCheckState(Qt.Checked if id(it) in keep else Qt.Unchecked)
        finally:
            self.list.blockSignals(False)
        self._update_sel_label()

    # ---------------------------------------------- Draft State & Batch Helpers
    def _sync_undo_btns(self):
        try:
            self.btn_undo.setEnabled(self.undo.canUndo())
            self.btn_redo.setEnabled(self.undo.canRedo())
            ut, rt = self.undo.undoText(), self.undo.redoText()
            self.btn_undo.setToolTip(f"Undo: {ut}" if ut else "Nothing to undo")
            self.btn_redo.setToolTip(f"Redo: {rt}" if rt else "Nothing to redo")
        except RuntimeError:
            pass

    def _snap_drafts(self, indices: List[int]) -> Dict[int, dict]:
        snap: Dict[int, dict] = {}
        for idx in indices:
            d = self._ensure_draft(idx)
            if d is not None:
                snap[d["row"]["sample_id"]] = {
                    "scans": list(d["scans"]),
                    "sizes": list(d["sizes"]),
                    "sizing_method": d["sizing_method"],
                    "manual": bool(d["manual"]),
                    "sq_override": bool(d.get("sq_override", False)),
                    "dirty": bool(d["dirty"]),
                }
        return snap

    def _sync_view_history_btns(self):
        can_b = self._view_idx > 0
        can_f = 0 <= self._view_idx < len(self._view_history) - 1
        self.btn_zoom_back.setEnabled(can_b)
        self.btn_zoom_fwd.setEnabled(can_f)
        self.btn_zoom_back.setToolTip(
            f"Zoom / Pan Back ({self._view_idx}/{len(self._view_history) - 1}, Alt+Left)"
            if can_b
            else "Zoom / Pan Back (Alt+Left)"
        )
        self.btn_zoom_fwd.setToolTip(
            f"Zoom / Pan Forward ({self._view_idx + 1}/{len(self._view_history) - 1}, Alt+Right)"
            if can_f
            else "Zoom / Pan Forward (Alt+Right)"
        )

    def _reset_view_history(self):
        self._vh_timer.stop()
        self._view_history = []
        self._view_idx = -1
        self._commit_view_history(force=True)

    def _commit_view_history(self, force: bool = False):
        if self._restoring_view or self.cur is None:
            return
        (x0, x1), (y0, y1) = self.p_trace.vb.viewRange()
        if not all(np.isfinite([x0, x1, y0, y1])):
            return
        entry = (float(x0), float(x1), float(y0), float(y1))
        if not force and 0 <= self._view_idx < len(self._view_history):
            px0, px1, py0, py1 = self._view_history[self._view_idx]
            xspan = max(abs(px1 - px0), 1.0)
            yspan = max(abs(py1 - py0), 1.0)
            if (
                abs(x0 - px0) / xspan < 0.002
                and abs(x1 - px1) / xspan < 0.002
                and abs(y0 - py0) / yspan < 0.005
                and abs(y1 - py1) / yspan < 0.005
            ):
                return
        if self._view_idx < len(self._view_history) - 1:
            self._view_history = self._view_history[: self._view_idx + 1]
        self._view_history.append(entry)
        if len(self._view_history) > 50:
            self._view_history.pop(0)
        self._view_idx = len(self._view_history) - 1
        self._sync_view_history_btns()

    def _apply_view_entry(self, entry: Tuple[float, float, float, float]):
        x0, x1, y0, y1 = entry
        self._vh_timer.stop()
        self._restoring_view = True
        try:
            self.p_trace.setXRange(x0, x1, padding=0.0)
            self.p_trace.setYRange(y0, y1, padding=0.0)
        finally:
            self._restoring_view = False
        self._sync_view_history_btns()

    def zoom_back(self):
        if self._view_idx > 0:
            self._view_idx -= 1
            self._apply_view_entry(self._view_history[self._view_idx])

    def zoom_forward(self):
        if 0 <= self._view_idx < len(self._view_history) - 1:
            self._view_idx += 1
            self._apply_view_entry(self._view_history[self._view_idx])

    def _ensure_draft(self, idx: int) -> Optional[dict]:
        """Load sample `idx` into persistent in-memory draft cache (preserves edits when switching samples)."""
        if idx < 0 or idx >= len(self.rows):
            return None
        r = self.rows[idx]
        sid = r["sample_id"]
        if sid in self._drafts:
            return self._drafts[sid]
        std = self.an._stds.get(r["size_standard"] or "")
        if std is None:
            return None
        traces, _ = self.ar.traces(sid)
        ch = std_channel(std["dye"], traces.shape[0])
        method = self.an._methods.get(r["method"] or "") or next(iter(self.an._methods.values()))
        pre = preprocess(traces, method.baseline_window, method.smoothing)
        sig = pre[ch]
        sizing = self.ar.sizing(self.pid, sid)
        if sizing is None:
            sizing = size_sample(pre, ch, std["sizes"], method.sizing_method, method.size_std_min_height)
        pk = find_trace_peaks(sig, float(method.size_std_min_height))
        draft = {
            "idx": idx,
            "row": r,
            "std": std,
            "pre": pre,
            "sig": sig,
            "peaks": pk,
            "method": method,
            "min_rfu": int(method.size_std_min_height),
            "sizing_method": sizing.method or method.sizing_method,
            "scans": list(map(float, sizing.ladder_scans)),
            "sizes": list(map(float, sizing.ladder_sizes)),
            "manual": sizing.manual,
            "sq_override": bool(getattr(sizing, "sq_override", False)),
            "traces": traces,
            "ch": ch,
            "dirty": False,
        }
        self._drafts[sid] = draft
        return draft

    def _batch_target_indices(self) -> List[int]:
        checked = set(self._checked_indices())
        if self.cur is not None:
            checked.add(self.cur["idx"])
        return sorted(checked)

    # ---------------------------------------------- Sidebar & Filter Helpers
    def _refresh_list_item(self, idx: int):
        r = self.rows[idx]
        sid = r["sample_id"]
        std = self.an._stds.get(r.get("size_standard") or "")
        n_tot = len(std["sizes"]) if std else 0
        draft = self._drafts.get(sid)
        if draft is not None:
            res = resize_manual(draft["scans"], draft["sizes"], draft["std"]["sizes"], draft["sizing_method"])
            ov = bool(draft.get("sq_override", False)) and len(draft["scans"]) >= 4
            sq = 1.0 if ov else res.sq
            n_m = len(draft["scans"])
            star = " *" if draft.get("dirty") else ""
            ov_s = " OVR" if ov else ""
            txt = f"{r['file_name']}   ({n_m}/{n_tot} · SQ {sq:.2f}{ov_s}{star})"
            st = "pass" if sq >= 0.75 else "check" if sq >= 0.25 else "low"
        else:
            sizing = self.ar.sizing(self.pid, sid)
            if sizing is not None:
                ov = bool(getattr(sizing, "sq_override", False)) and sizing.ok
                sq = 1.0 if ov else sizing.sq
                n_m = len(sizing.ladder_scans)
                ov_s = " OVR" if ov else ""
                txt = f"{r['file_name']}   ({n_m}/{n_tot} · SQ {sq:.2f}{ov_s})"
                st = "pass" if sq >= 0.75 else "check" if sq >= 0.25 else "low"
            else:
                txt = f"{r['file_name']}   (uncalibrated)"
                st = "new"
        it = self.list.item(idx)
        self.list.blockSignals(True)
        it.setText(txt)
        it.setIcon(status_icon(st))
        it.setData(Qt.UserRole + 1, st)
        self.list.blockSignals(False)

    def _apply_list_filter(self):
        q = self.filter_edit.text().strip().lower()
        only_low = self.low_sq_chk.isChecked()
        for i in range(self.list.count()):
            it = self.list.item(i)
            st = it.data(Qt.UserRole + 1)
            hide = (bool(q) and q not in it.text().lower()) or (only_low and st == "pass")
            it.setHidden(hide)

    def _set_checks(self, mode: str):
        self.list.blockSignals(True)
        for i in range(self.list.count()):
            it = self.list.item(i)
            if it.isHidden() and mode != "all":
                continue
            st = it.data(Qt.UserRole + 1)
            chk = True if mode == "all" else (False if mode == "none" else st != "pass")
            it.setCheckState(Qt.Checked if chk else Qt.Unchecked)
        self.list.blockSignals(False)
        self._update_sel_label()

    def _checked_indices(self) -> List[int]:
        return [i for i in range(self.list.count()) if self.list.item(i).checkState() == Qt.Checked]

    def _update_sel_label(self):
        n_chk = len(self._checked_indices())
        self.sel_lbl.setText(f"{n_chk}/{len(self.rows)} checked")
        n_targets = len(self._batch_target_indices()) if self.cur is not None else n_chk
        if hasattr(self, "b_apply"):
            self.b_apply.setText(f"Apply && Re-Analyze ({max(1, n_targets)})" if self.rows else "Apply && Re-Analyze")
        if hasattr(self, "b_auto_batch"):
            self.b_auto_batch.setText(f"Auto Batch ({n_targets})" if n_targets > 1 else "Auto Batch")
        if hasattr(self, "scope_lbl"):
            if n_targets > 1:
                self.scope_lbl.setText(f"Peak clicks = 1 sample · Fragment/Alg = {n_targets} samples")
            else:
                self.scope_lbl.setText("Peak clicks & standard edits apply to active sample")

    # ------------------------------------------------- Zoom & Scale Controls
    def _on_view_range_changed(self, _vb, ranges, *_):
        if self._syncing_range or self.cur is None:
            return
        (x0, x1), (_y0, y1) = ranges
        if not (np.isfinite(x0) and np.isfinite(x1) and np.isfinite(y1)):
            return
        self._syncing_range = True
        try:
            self.x_min_sb.blockSignals(True)
            self.x_max_sb.blockSignals(True)
            self.y_max_sb.blockSignals(True)
            self.x_min_sb.setValue(max(0, int(round(x0))))
            self.x_max_sb.setValue(max(10, int(round(x1))))
            self.y_max_sb.setValue(max(20, int(round(y1))))
        finally:
            self.x_min_sb.blockSignals(False)
            self.x_max_sb.blockSignals(False)
            self.y_max_sb.blockSignals(False)
            self._syncing_range = False
        if not self._restoring_view:
            self._vh_timer.start()

    def _apply_spinbox_zoom(self):
        if self._syncing_range or self.cur is None:
            return
        x0 = float(self.x_min_sb.value())
        x1 = float(self.x_max_sb.value())
        if x1 <= x0 + 20:
            x1 = x0 + 50
        ymax = max(20.0, float(self.y_max_sb.value()))
        self._syncing_range = True
        try:
            self.p_trace.setXRange(x0, x1, padding=0.0)
            self.p_trace.setYRange(-0.04 * ymax, ymax, padding=0.0)
        finally:
            self._syncing_range = False
        if not self._restoring_view:
            self._vh_timer.start()

    def reset_zoom(self):
        c = self.cur
        if c is None:
            return
        n_scans = len(c["sig"])
        if c["scans"]:
            lo = max(0.0, min(c["scans"]) - 320.0)
            hi = min(float(n_scans), max(c["scans"]) + 320.0)
            ys = [float(c["sig"][min(max(0, int(round(x))), n_scans - 1)]) for x in c["scans"]]
            hmax = max(ys) * 1.38 if ys else 500.0
        else:
            lo, hi = 0.0, float(n_scans)
            hmax = max(200.0, float(np.max(c["sig"])) * 1.15) if n_scans else 500.0
        hmax = max(50.0, hmax)
        self.p_trace.setXRange(lo, hi, padding=0.0)
        self.p_trace.setYRange(-0.04 * hmax, hmax, padding=0.0)

    def zoom_full_trace(self):
        c = self.cur
        if c is None:
            return
        n_scans = len(c["sig"])
        hmax = max(100.0, float(np.max(c["sig"])) * 1.12) if n_scans else 500.0
        self.p_trace.setXRange(0.0, float(n_scans), padding=0.0)
        self.p_trace.setYRange(-0.04 * hmax, hmax, padding=0.0)

    # --------------------------------------- Peak Selection & Coloured Fill
    def select_peak(self, scan: Optional[float]):
        """Select a candidate peak and fill its under-curve area with translucent colour."""
        self.selected_peak_scan = float(scan) if scan is not None else None
        self._update_peak_fill_overlay()

    def _clear_peak_fill_items(self):
        for item in self._peak_fill_items:
            try:
                self.p_trace.removeItem(item)
            except Exception:
                pass
        self._peak_fill_items = []

    def _update_peak_fill_overlay(self):
        self._clear_peak_fill_items()
        c = self.cur
        if c is None or self.selected_peak_scan is None:
            self.sel_peak_lbl.setText("Peak: none")
            self.btn_assign_peak.setEnabled(False)
            return

        pk = c["peaks"]
        sig = c["sig"]
        if len(pk.scan) == 0:
            self.sel_peak_lbl.setText("Peak: none")
            self.btn_assign_peak.setEnabled(False)
            return

        j = int(np.argmin(np.abs(pk.scan - self.selected_peak_scan)))
        if abs(float(pk.scan[j]) - self.selected_peak_scan) > 3.0:
            self.sel_peak_lbl.setText("Peak: none")
            self.btn_assign_peak.setEnabled(False)
            return

        apex_scan = float(pk.scan[j])
        self.selected_peak_scan = apex_scan
        i0 = max(0, int(np.floor(pk.left[j])) - 2)
        i1 = min(len(sig) - 1, int(np.ceil(pk.right[j])) + 2)
        if i1 <= i0:
            i0 = max(0, int(round(apex_scan)) - 6)
            i1 = min(len(sig) - 1, int(round(apex_scan)) + 6)

        xs = np.arange(i0, i1 + 1, dtype=np.float64)
        ys = np.maximum(0.0, np.asarray(sig[i0 : i1 + 1], dtype=np.float64))

        fill_curve = pg.PlotCurveItem(
            xs,
            ys,
            pen=pg.mkPen("#0066CC", width=2.3),
            fillLevel=0.0,
            brush=pg.mkBrush(0, 102, 204, 105),
        )
        fill_curve.setZValue(6)
        self.p_trace.addItem(fill_curve)

        apex_dot = pg.ScatterPlotItem(
            [apex_scan],
            [float(pk.height[j])],
            size=11,
            brush=pg.mkBrush("#0066CC"),
            pen=pg.mkPen("#FFFFFF", width=1.4),
            symbol="o",
        )
        apex_dot.setZValue(8)
        self.p_trace.addItem(apex_dot)
        self._peak_fill_items = [fill_curve, apex_dot]

        assigned_txt = ""
        if apex_scan in c["scans"]:
            sz_val = c["sizes"][c["scans"].index(apex_scan)]
            assigned_txt = f" → <b>{sz_val:g} nt</b>"
        self.sel_peak_lbl.setText(
            f"Selected Peak: <b style='color:#0066CC;'>Scan {int(round(apex_scan))}</b> "
            f"({pk.height[j]:.0f} RFU){assigned_txt}"
        )
        self.btn_assign_peak.setEnabled(True)

    # ----------------------------------------------------- Load & Draw Trace
    def load(self, i: int):
        if i < 0 or i >= len(self.rows):
            return
        draft = self._ensure_draft(i)
        if draft is None:
            self.cur = None
            self.info.setText("No size standard assigned for this sample.")
            return

        self.alg_cb.blockSignals(True)
        self.min_rfu_sb.blockSignals(True)
        self.alg_cb.setCurrentText(draft["sizing_method"])
        self.min_rfu_sb.setValue(int(draft["min_rfu"]))
        self.alg_cb.blockSignals(False)
        self.min_rfu_sb.blockSignals(False)

        self.x_min_sb.setMaximum(max(100, len(draft["sig"])))
        self.x_max_sb.setMaximum(max(100, len(draft["sig"]) + 500))

        self.selected_peak_scan = None
        self._status_note = ""
        self.cur = draft
        self._update_sample_nav()
        if hasattr(self, "batch_scope_cb") and self.batch_scope_cb.currentData() == "active":
            self._apply_batch_scope_to_checks("active")
        self._sync_override_sq_btn()
        self.draw(preserve_zoom=False)
        self._reset_view_history()

    def _sync_override_sq_btn(self):
        if self.cur is None:
            self.btn_override_sq.setChecked(False)
            self.btn_override_sq.setText("Override SQ")
            return
        ov = bool(self.cur.get("sq_override", False))
        self.btn_override_sq.blockSignals(True)
        self.btn_override_sq.setChecked(ov)
        self.btn_override_sq.setText("✓ SQ Overridden" if ov else "Override SQ")
        self.btn_override_sq.blockSignals(False)

    def _on_override_sq_toggled(self, checked: bool):
        if self.cur is None:
            return
        if checked and len(self.cur["scans"]) < 4:
            QMessageBox.warning(
                self, "Override SQ", "At least 4 matched size-standard peaks are required to certify sizing."
            )
            self._sync_override_sq_btn()
            return
        targets = self._batch_target_indices()
        before = self._snap_drafts(targets)
        after = {sid: dict(st) for sid, st in before.items()}
        for idx in targets:
            d = self._ensure_draft(idx)
            if d is None:
                continue
            if checked and len(d["scans"]) < 4:
                continue
            sid = d["row"]["sample_id"]
            after[sid]["sq_override"] = bool(checked)
            after[sid]["manual"] = True
            after[sid]["dirty"] = True
        if after == before:
            self._sync_override_sq_btn()
            return
        verb = "Certified SQ = 1.00 (Override)" if checked else "Cleared SQ Override"
        self._status_note = f"{verb} for {len(targets)} sample(s) (click Apply & Re-Analyze to commit)"
        self.undo.push(_EditDraftsCommand(self, before, after, f"{'override' if checked else 'clear'} SQ ({len(targets)} samples)"))

    def _on_params_changed(self):
        if self.cur is None:
            return
        alg = self.alg_cb.currentText()
        targets = self._batch_target_indices()
        before = self._snap_drafts(targets)
        after = {sid: dict(st) for sid, st in before.items()}
        for idx in targets:
            d = self._ensure_draft(idx)
            if d is not None:
                sid = d["row"]["sample_id"]
                after[sid]["sizing_method"] = alg
                if alg != d["method"].sizing_method:
                    after[sid]["manual"] = True
                after[sid]["dirty"] = True
        if after == before:
            return
        self._status_note = f"Algorithm set to {alg} for {len(targets)} sample(s) (click Apply & Re-Analyze to commit)"
        self.undo.push(_EditDraftsCommand(self, before, after, f"set algorithm {alg} ({len(targets)} samples)"))

    def _redetect_peaks(self):
        if self.cur is None:
            return
        min_h = float(self.min_rfu_sb.value())
        self.cur["min_rfu"] = int(min_h)
        self.cur["peaks"] = find_trace_peaks(self.cur["sig"], min_h)
        self.draw(preserve_zoom=True)

    def draw(self, preserve_zoom: bool = False):
        c = self.cur
        if c is None:
            return
        saved_range = self.p_trace.vb.viewRange() if preserve_zoom else None

        self._peak_fill_items = []
        self.p_trace.clear()
        self.p_fit.clear()
        trace_col = theme_dye_hex(c["std"]["dye"])
        self.p_trace.plot(np.asarray(c["sig"], dtype=np.float64), pen=pg.mkPen(trace_col, width=1.25))
        pk = c["peaks"]
        if len(pk.scan):
            self.p_trace.plot(
                np.asarray(pk.scan, dtype=np.float64),
                np.asarray(pk.height, dtype=np.float64),
                pen=None,
                symbol="o",
                symbolSize=5,
                symbolBrush="#AEAEB2",
                symbolPen=None,
            )
        lfont = plot_font(8.0, bold=True)
        txt_col = str(active_theme_tokens()["plot_label"])
        for x, s in zip(c["scans"], c["sizes"]):
            ix = min(max(0, int(round(x))), len(c["sig"]) - 1)
            h = float(c["sig"][ix])
            t = pg.TextItem(f"{s:g}", color=txt_col, anchor=(0.5, 1.35))
            t.setFont(lfont)
            t.setZValue(9)
            t.setPos(x, h)
            self.p_trace.addItem(t)
        if c["scans"]:
            ys = [float(c["sig"][min(max(0, int(round(x))), len(c["sig"]) - 1)]) for x in c["scans"]]
            pts = self.p_trace.plot(
                c["scans"],
                ys,
                pen=None,
                symbol="t",
                symbolBrush="#248A3D",
                symbolPen=pg.mkPen("#FFFFFF", width=0.8),
                symbolSize=9,
            )
            pts.setZValue(7)

        if saved_range is not None:
            (rx0, rx1), (ry0, ry1) = saved_range
            self.p_trace.setXRange(rx0, rx1, padding=0.0)
            self.p_trace.setYRange(ry0, ry1, padding=0.0)
        else:
            self.reset_zoom()

        self._update_peak_fill_overlay()

        n = len(c["scans"])
        alg = c["sizing_method"]
        res = resize_manual(c["scans"], c["sizes"], c["std"]["sizes"], alg)
        residuals_map = {}
        rms_txt = ""
        if n >= 6:
            x, s = np.array(c["scans"], dtype=float), np.array(c["sizes"], dtype=float)
            o = np.argsort(x)
            r_vals, res_label = _algorithm_residuals(x[o], s[o], alg)
            rms = float(np.sqrt(np.mean(r_vals ** 2)))
            rms_txt = f" &nbsp;&middot;&nbsp; RMS <b>{rms:.3f} nt</b>"
            for sz_v, rv in zip(s[o], r_vals):
                residuals_map[float(sz_v)] = float(rv)

            if self.bot_mode_cb.currentIndex() == 0:
                style_clean_plot(
                    self.p_fit,
                    bottom_label="Standard Fragment Length (nt)",
                    left_label=res_label,
                    left_width=58,
                )
                band = pg.LinearRegionItem(
                    values=(-0.5, 0.5),
                    orientation="horizontal",
                    movable=False,
                    brush=pg.mkBrush(36, 138, 61, 22),
                    pen=pg.mkPen(None),
                )
                self.p_fit.addItem(band)
                self.p_fit.addLine(y=0, pen=pg.mkPen("#8E8E93", width=1.0, style=Qt.DashLine))
                self.p_fit.plot(
                    s[o],
                    r_vals,
                    pen=pg.mkPen("#6E6E73", width=1.1),
                    symbol="o",
                    symbolSize=6,
                    symbolBrush="#2C2C2E",
                    symbolPen=pg.mkPen("#FFFFFF", width=0.8),
                )
                rmax = max(0.6, float(np.max(np.abs(r_vals))) * 1.25)
                self.p_fit.setYRange(-rmax, rmax, padding=0.0)
            else:
                style_clean_plot(
                    self.p_fit,
                    bottom_label="Scan Number",
                    left_label=f"Calibrated Size — {alg} (nt)",
                    left_width=58,
                )
                try:
                    cal = Calibrator(x[o], s[o], alg)
                    grid = np.linspace(x[o][0], x[o][-1], 400)
                    y_curve = cal.size(grid)
                    self.p_fit.plot(grid, y_curve, pen=pg.mkPen("#0066CC", width=1.4))
                except Exception:
                    pass
                self.p_fit.plot(
                    x[o],
                    s[o],
                    pen=None,
                    symbol="o",
                    symbolSize=6,
                    symbolBrush="#248A3D",
                    symbolPen=pg.mkPen("#FFFFFF", width=0.8),
                )

        # Populate interactive Standard Fragments table
        self._updating_table = True
        self.frag_table.setRowCount(0)
        scan_by_size = dict(zip(c["sizes"], c["scans"]))
        for std_sz in c["std"]["sizes"]:
            row_i = self.frag_table.rowCount()
            self.frag_table.insertRow(row_i)
            matched_sc = scan_by_size.get(float(std_sz))
            it_sz = QTableWidgetItem(f"{std_sz:g}")
            it_sz.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled | Qt.ItemIsSelectable)
            it_sz.setCheckState(Qt.Checked if matched_sc is not None else Qt.Unchecked)
            it_sz.setData(Qt.UserRole, float(std_sz))
            self.frag_table.setItem(row_i, 0, it_sz)

            if matched_sc is not None:
                ix = min(max(0, int(round(matched_sc))), len(c["sig"]) - 1)
                rfu = c["sig"][ix]
                rv = residuals_map.get(float(std_sz))
                self.frag_table.setItem(row_i, 1, QTableWidgetItem(f"{int(round(matched_sc))}"))
                self.frag_table.setItem(row_i, 2, QTableWidgetItem(f"{rfu:.0f}"))
                self.frag_table.setItem(row_i, 3, QTableWidgetItem(f"{rv:+.2f}" if rv is not None else "—"))
            else:
                for col_i in (1, 2, 3):
                    self.frag_table.setItem(row_i, col_i, QTableWidgetItem("—"))
        self._updating_table = False

        missing = [v for v in c["std"]["sizes"] if v not in c["sizes"]]
        sq_ov = bool(c.get("sq_override", False)) and res.ok
        eff_sq = 1.0 if sq_ov else res.sq
        sq_col = "#248A3D" if eff_sq >= c["method"].sq_pass else "#C98A00" if eff_sq >= c["method"].sq_low else "#C9342B"
        non_mono_html = (
            " &nbsp;&middot;&nbsp; <span style='color:#C9342B; font-weight:700;'>Non-monotonic curve (SQ = 0.00)!</span>"
            if (n >= 4 and not res.monotonic)
            else ""
        )
        note_html = f" &nbsp;&middot;&nbsp; <span style='color:#0066CC;'>{self._status_note}</span>" if self._status_note else ""
        self.info.setText(
            f"<b style='font-size:12.5px;'>{c['row']['file_name']}</b> &nbsp;&middot;&nbsp; "
            f"Standard: <b>{c['row']['size_standard']}</b> &nbsp;&middot;&nbsp; "
            f"Matched: <b>{n}/{len(c['std']['sizes'])}</b> &nbsp;&middot;&nbsp; "
            f"<span style='color:{sq_col}; font-weight:700;'>SQ {eff_sq:.2f}"
            + (" (Override)" if sq_ov else "")
            + "</span>"
            f"{rms_txt}"
            f"{non_mono_html}"
            + (" &nbsp;<span style='color:#0066CC;'>(Manual)</span>" if c["manual"] else "")
            + (
                f" &nbsp;&middot;&nbsp; <span style='color:#6E6E73;'>Unmatched: {', '.join(f'{v:g}' for v in missing)}</span>"
                if missing
                else ""
            )
            + note_html
        )
        self._sync_override_sq_btn()

    def _toggle_fragment_in_draft(self, d: dict, sz: float, include: bool):
        if not include:
            if sz in d["sizes"]:
                k = d["sizes"].index(sz)
                del d["scans"][k]
                del d["sizes"][k]
                d["manual"] = True
                d["dirty"] = True
        else:
            if sz in d["sizes"]:
                return
            if len(d["scans"]) >= 2 and len(d["peaks"].scan) > 0:
                deg = min(3, len(d["scans"]) - 1)
                pred = float(np.polyval(np.polyfit(d["sizes"], d["scans"], deg), sz))
                used = set(d["scans"])
                avail = [float(s) for s in d["peaks"].scan if float(s) not in used]
                if avail:
                    best = min(avail, key=lambda s: abs(s - pred))
                    pairs = [(x, s) for x, s in zip(d["scans"], d["sizes"]) if x != best and s != sz] + [(best, sz)]
                    pairs.sort()
                    d["scans"], d["sizes"] = [p[0] for p in pairs], [p[1] for p in pairs]
                    d["manual"] = True
                    d["dirty"] = True

    def _on_frag_toggled(self, item: QTableWidgetItem):
        if self._updating_table or self.cur is None or item.column() != 0:
            return
        sz = float(item.data(Qt.UserRole))
        include = item.checkState() == Qt.Checked
        targets = self._batch_target_indices()
        before = self._snap_drafts(targets)
        n_changed = 0
        for idx in targets:
            d = self._ensure_draft(idx)
            if d is None or sz not in d["std"]["sizes"]:
                continue
            self._toggle_fragment_in_draft(d, sz, include)
            n_changed += 1
        after = self._snap_drafts(targets)
        verb = "Include" if include else "Exclude"
        self._status_note = f"{verb}d {sz:g} nt across {n_changed} sample(s) (unsaved until Apply)"
        self.undo.push(_EditDraftsCommand(self, before, after, f"{verb.lower()} {sz:g} nt ({n_changed} samples)"))

    def _on_frag_clicked(self, item: QTableWidgetItem):
        if self.cur is None:
            return
        sz = float(self.frag_table.item(item.row(), 0).data(Qt.UserRole))
        if sz in self.cur["sizes"]:
            sc = self.cur["scans"][self.cur["sizes"].index(sz)]
            self.select_peak(sc)
            (x0, x1), _ = self.p_trace.vb.viewRange()
            if sc < x0 or sc > x1 or (x1 - x0) > 2200:
                self.p_trace.setXRange(sc - 450, sc + 450, padding=0.0)

    def _build_peak_assign_menu(self, scan: float) -> QMenu:
        menu = QMenu(self)
        c = self.cur
        if c is None:
            return menu
        if scan in c["scans"]:
            k = c["scans"].index(scan)
            menu.addAction(f"Remove {c['sizes'][k]:g} nt from Peak (Scan {int(round(scan))})", lambda: self._remove(k))
            menu.addSeparator()
        sub = menu.addMenu(f"Assign Fragment Size to Peak at Scan {int(round(scan))}")
        for v in c["std"]["sizes"]:
            sub.addAction(
                f"{v:g} nt" + ("  ✓ (assigned)" if v in c["sizes"] else ""),
                lambda v=v: self._assign(scan, v),
            )
        return menu

    def _open_assign_menu_from_btn(self):
        if self.cur is None or self.selected_peak_scan is None:
            return
        menu = self._build_peak_assign_menu(self.selected_peak_scan)
        menu.exec(self.btn_assign_peak.mapToGlobal(QPoint(0, self.btn_assign_peak.height())))

    def _clicked(self, ev):
        if self.cur is None or ev.button() not in (Qt.LeftButton, Qt.RightButton):
            return
        vb = self.p_trace.vb
        if not vb.sceneBoundingRect().contains(ev.scenePos()):
            return
        x = vb.mapSceneToView(ev.scenePos()).x()
        (x0, x1), _ = vb.viewRange()
        tol = 11 * (x1 - x0) / max(vb.width(), 1)
        pk = self.cur["peaks"]
        if len(pk.scan) == 0:
            return
        j = int(np.argmin(np.abs(pk.scan - x)))
        if abs(pk.scan[j] - x) > tol:
            if ev.button() == Qt.LeftButton:
                self.select_peak(None)
            return
        scan = float(pk.scan[j])
        self.select_peak(scan)

        if ev.button() == Qt.RightButton:
            QApplication.processEvents()
            menu = self._build_peak_assign_menu(scan)
            menu.exec(ev.screenPos().toPoint())

    def _remove(self, k: int):
        c = self.cur
        if c is None:
            return
        before = self._snap_drafts([c["idx"]])
        sz_rm = c["sizes"][k]
        del c["scans"][k]
        del c["sizes"][k]
        c["manual"] = True
        c["dirty"] = True
        after = self._snap_drafts([c["idx"]])
        self.undo.push(_EditDraftsCommand(self, before, after, f"remove {sz_rm:g} nt peak"))

    def _assign(self, scan: float, size: float):
        c = self.cur
        if c is None:
            return
        before = self._snap_drafts([c["idx"]])
        pairs = [(x, s) for x, s in zip(c["scans"], c["sizes"]) if x != scan and s != size] + [(scan, size)]
        pairs.sort()
        c["scans"], c["sizes"] = [p[0] for p in pairs], [p[1] for p in pairs]
        c["manual"] = True
        c["dirty"] = True
        self.selected_peak_scan = scan
        after = self._snap_drafts([c["idx"]])
        self.undo.push(_EditDraftsCommand(self, before, after, f"assign {size:g} nt peak"))
        if any(b <= a for a, b in zip(c["sizes"], c["sizes"][1:])):
            self.info.setText(
                self.info.text() + "  <span style='color:#C9342B; font-weight:700;'>Non-monotonic assignment!</span>"
            )

    def auto(self):
        c = self.cur
        if c is None:
            return
        before = self._snap_drafts([c["idx"]])
        r = size_sample(
            c["pre"],
            c["ch"],
            c["std"]["sizes"],
            c["sizing_method"],
            float(self.min_rfu_sb.value()),
        )
        c["scans"], c["sizes"], c["manual"], c["dirty"] = (
            list(map(float, r.ladder_scans)),
            list(map(float, r.ladder_sizes)),
            False,
            True,
        )
        after = self._snap_drafts([c["idx"]])
        self._status_note = f"Auto-matched {len(c['scans'])}/{len(c['std']['sizes'])} peaks (click Apply to save)"
        self.undo.push(_EditDraftsCommand(self, before, after, "auto-match sample"))
        self.reset_zoom()

    def auto_checked(self):
        indices = self._batch_target_indices()
        if not indices:
            QMessageBox.information(self, "Auto-Match Batch", "No samples selected in the current Batch scope.")
            return
        changed_sids = []
        alg = self.alg_cb.currentText()
        min_h = float(self.min_rfu_sb.value())
        for idx in indices:
            d = self._ensure_draft(idx)
            if d is None:
                continue
            sz = size_sample(d["pre"], d["ch"], d["std"]["sizes"], alg, min_h)
            sz.manual = alg != d["method"].sizing_method
            d["scans"] = list(map(float, sz.ladder_scans))
            d["sizes"] = list(map(float, sz.ladder_sizes))
            d["sizing_method"] = alg
            d["manual"] = sz.manual
            d["dirty"] = False
            sid = d["row"]["sample_id"]
            self.ar.update_project_sample(self.pid, sid, sizing_json=json.dumps(sz.to_dict()))
            self.an.analyse(self.pid, dict(d["row"]), reuse_sizing=True, persist=True)
            changed_sids.append(sid)
            self._refresh_list_item(idx)
        self._status_note = f"Auto-matched & re-analyzed {len(changed_sids)} checked sample(s) using {alg}"
        if self.cur is not None:
            self.draw(preserve_zoom=False)
        if changed_sids:
            self.sizingChanged.emit(changed_sids)

    def clear(self):
        c = self.cur
        if c is None:
            return
        before = self._snap_drafts([c["idx"]])
        c["scans"], c["sizes"], c["manual"], c["dirty"] = [], [], True, True
        after = self._snap_drafts([c["idx"]])
        self.undo.push(_EditDraftsCommand(self, before, after, "clear matched peaks"))

    def apply(self):
        """Apply calibration edits & selected algorithm to all checked and modified samples and re-analyze."""
        alg = self.alg_cb.currentText()
        target_idxs = set(self._batch_target_indices())
        # Also include any other sample with pending unsaved edits in _drafts
        for d in self._drafts.values():
            if d.get("dirty"):
                target_idxs.add(d["idx"])
        if not target_idxs:
            return

        changed_sids = []
        for idx in sorted(target_idxs):
            d = self._ensure_draft(idx)
            if d is None:
                continue
            d["sizing_method"] = alg
            res = resize_manual(d["scans"], d["sizes"], d["std"]["sizes"], alg)
            res.manual = bool(d["manual"] or (alg != d["method"].sizing_method))
            if bool(d.get("sq_override", False)) and res.ok:
                res.sq_override = True
                res.sq = 1.0
                res.manual = True
            sid = d["row"]["sample_id"]
            self.ar.update_project_sample(self.pid, sid, sizing_json=json.dumps(res.to_dict()))
            self.an.analyse(self.pid, dict(d["row"]), reuse_sizing=True, persist=True)
            d["dirty"] = False
            changed_sids.append(sid)
            self._refresh_list_item(idx)

        self._status_note = f"✓ Applied {alg} and re-analyzed {len(changed_sids)} sample(s)"
        if changed_sids:
            self.sizingChanged.emit(changed_sids)
        self.draw(preserve_zoom=True)
