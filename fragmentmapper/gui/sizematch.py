"""Size Match Editor: inspect, curate, and batch-apply internal size standard calibration."""
from __future__ import annotations

import json
from typing import List, Optional

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QPoint, Qt, Signal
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
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..core.archive import Archive
from ..core.panels import DYE_HEX
from ..core.peaks import find_trace_peaks, preprocess
from ..core.project import ProjectAnalyser, std_channel
from ..core.sizing import SIZING_METHODS, Calibrator, resize_manual, size_sample
from .common import app_icon, status_icon
from .theme import plot_font, style_clean_plot
from .viewbox import SizeMatchViewBox


class SizeMatchEditor(QDialog):
    sizingChanged = Signal(list)

    def __init__(self, archive: Archive, analyser: ProjectAnalyser, pid: int, rows: List[dict], parent=None):
        super().__init__(parent)
        self.ar, self.an, self.pid = archive, analyser, pid
        self.rows = list(rows)
        self.an.reload_library()
        self.setWindowTitle("Size Match Editor")
        self.setWindowIcon(app_icon())
        self.resize(1420, 810)
        self.cur: Optional[dict] = None
        self.selected_peak_scan: Optional[float] = None
        self._peak_fill_items: list = []
        self._updating_table = False
        self._syncing_range = False

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        split = QSplitter(Qt.Horizontal)

        # --- Left Sidebar: Checkable & Deselectable Sample List ---
        sidebar = QWidget()
        sidebar.setObjectName("SidebarPanel")
        sidebar.setMinimumWidth(260)
        sidebar.setMaximumWidth(330)
        sl = QVBoxLayout(sidebar)
        sl.setContentsMargins(10, 10, 10, 10)
        sl.setSpacing(6)

        hdr = QLabel("SAMPLES")
        hdr.setObjectName("SidebarTitle")
        sl.addWidget(hdr)

        self.filter_edit = QLineEdit()
        self.filter_edit.setPlaceholderText("Filter samples...")
        self.filter_edit.setClearButtonEnabled(True)
        self.filter_edit.textChanged.connect(self._apply_list_filter)
        sl.addWidget(self.filter_edit)

        self.low_sq_chk = QCheckBox("Only Low / Check SQ")
        self.low_sq_chk.toggled.connect(self._apply_list_filter)
        sl.addWidget(self.low_sq_chk)

        chk_row = QHBoxLayout()
        chk_row.setSpacing(4)
        for text, mode in (("All", "all"), ("None", "none"), ("Low SQ", "low")):
            b = QPushButton(text)
            b.setStyleSheet("padding: 2px 8px; font-size: 11px;")
            b.clicked.connect(lambda _=False, m=mode: self._set_checks(m))
            chk_row.addWidget(b)
        chk_row.addStretch()
        self.sel_lbl = QLabel()
        self.sel_lbl.setStyleSheet("color: #6E6E73; font-size: 11px;")
        chk_row.addWidget(self.sel_lbl)
        sl.addLayout(chk_row)

        self.list = QListWidget()
        self.list.setObjectName("SidebarList")
        self.list.setSelectionMode(QAbstractItemView.SingleSelection)
        for i, r in enumerate(self.rows):
            it = QListWidgetItem()
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable | Qt.ItemIsEnabled | Qt.ItemIsSelectable)
            it.setCheckState(Qt.Checked)
            it.setData(Qt.UserRole, i)
            self.list.addItem(it)
            self._refresh_list_item(i)
        self.list.itemChanged.connect(lambda *_: self._update_sel_label())
        self.list.currentRowChanged.connect(self.load)
        sl.addWidget(self.list, 1)
        self._update_sel_label()

        # --- Center + Right Workspace ---
        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(12, 10, 12, 10)
        rl.setSpacing(6)

        # Top control bar (Sample info + Algorithm + Min RFU + Lower plot)
        ctrl_card = QFrame()
        ctrl_card.setObjectName("SurfaceCard")
        cl = QHBoxLayout(ctrl_card)
        cl.setContentsMargins(10, 6, 10, 6)
        cl.setSpacing(10)

        self.info = QLabel()
        self.info.setWordWrap(True)
        cl.addWidget(self.info, 1)

        cl.addWidget(QLabel("Algorithm:"))
        self.alg_cb = QComboBox()
        self.alg_cb.addItems(SIZING_METHODS)
        self.alg_cb.currentTextChanged.connect(self._on_params_changed)
        cl.addWidget(self.alg_cb)

        cl.addWidget(QLabel("Min RFU:"))
        self.min_rfu_sb = QSpinBox()
        self.min_rfu_sb.setRange(5, 10000)
        self.min_rfu_sb.setSingleStep(10)
        self.min_rfu_sb.setValue(50)
        self.min_rfu_sb.valueChanged.connect(self._redetect_peaks)
        cl.addWidget(self.min_rfu_sb)

        cl.addWidget(QLabel("Lower Plot:"))
        self.bot_mode_cb = QComboBox()
        self.bot_mode_cb.addItems(["Residuals (nt)", "Calibration Curve"])
        self.bot_mode_cb.currentIndexChanged.connect(lambda _: self.draw(preserve_zoom=True))
        cl.addWidget(self.bot_mode_cb)

        rl.addWidget(ctrl_card)

        # Explicit Scale Window & Peak Selection Bar
        scale_card = QFrame()
        scale_card.setObjectName("SurfaceCard")
        zl = QHBoxLayout(scale_card)
        zl.setContentsMargins(10, 5, 10, 5)
        zl.setSpacing(7)

        zl.addWidget(QLabel("Scan Window:"))
        self.x_min_sb = QSpinBox()
        self.x_min_sb.setRange(0, 200000)
        self.x_min_sb.setSingleStep(200)
        self.x_min_sb.setKeyboardTracking(False)
        self.x_min_sb.valueChanged.connect(self._apply_spinbox_zoom)
        zl.addWidget(self.x_min_sb)

        zl.addWidget(QLabel("–"))
        self.x_max_sb = QSpinBox()
        self.x_max_sb.setRange(10, 200000)
        self.x_max_sb.setSingleStep(200)
        self.x_max_sb.setValue(9000)
        self.x_max_sb.setKeyboardTracking(False)
        self.x_max_sb.valueChanged.connect(self._apply_spinbox_zoom)
        zl.addWidget(self.x_max_sb)

        zl.addWidget(QLabel("Max RFU:"))
        self.y_max_sb = QSpinBox()
        self.y_max_sb.setRange(20, 200000)
        self.y_max_sb.setSingleStep(100)
        self.y_max_sb.setValue(2000)
        self.y_max_sb.setKeyboardTracking(False)
        self.y_max_sb.valueChanged.connect(self._apply_spinbox_zoom)
        zl.addWidget(self.y_max_sb)

        self.btn_reset_zoom = QPushButton("Reset Zoom")
        self.btn_reset_zoom.setToolTip("Reset window to the calibrated size-standard region")
        self.btn_reset_zoom.clicked.connect(self.reset_zoom)
        zl.addWidget(self.btn_reset_zoom)

        self.btn_full_zoom = QPushButton("Full Trace")
        self.btn_full_zoom.setToolTip("Show entire capillary scan trace from scan 0 to end")
        self.btn_full_zoom.clicked.connect(self.zoom_full_trace)
        zl.addWidget(self.btn_full_zoom)

        zl.addStretch()

        self.sel_peak_lbl = QLabel("Selected Peak: none")
        self.sel_peak_lbl.setStyleSheet("color: #515154; font-size: 11.5px;")
        zl.addWidget(self.sel_peak_lbl)

        self.btn_assign_peak = QPushButton("Assign Size ▾")
        self.btn_assign_peak.setEnabled(False)
        self.btn_assign_peak.setToolTip("Assign or remove a standard fragment size for the highlighted peak")
        self.btn_assign_peak.clicked.connect(self._open_assign_menu_from_btn)
        zl.addWidget(self.btn_assign_peak)

        rl.addWidget(scale_card)

        # Plot + Fragment Table horizontal split
        inner_split = QSplitter(Qt.Horizontal)

        self.glw = pg.GraphicsLayoutWidget()
        self.glw.setBackground("#FFFFFF")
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
        inner_split.addWidget(self.glw)

        # Right-side Interactive Standard Fragments Table
        frag_panel = QWidget()
        frag_panel.setMinimumWidth(285)
        frag_panel.setMaximumWidth(345)
        fl = QVBoxLayout(frag_panel)
        fl.setContentsMargins(4, 0, 0, 0)
        fl.setSpacing(4)
        fl.addWidget(
            QLabel("<b>Standard Fragments</b> <span style='color:#6E6E73;font-size:11px;'>(untick to exclude)</span>")
        )

        self.frag_table = QTableWidget(0, 4)
        self.frag_table.setAlternatingRowColors(True)
        self.frag_table.verticalHeader().setVisible(False)
        self.frag_table.verticalHeader().setDefaultSectionSize(24)
        self.frag_table.setHorizontalHeaderLabels(["Size (nt)", "Scan", "RFU", "Residual"])
        self.frag_table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.frag_table.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeToContents)
        self.frag_table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.frag_table.itemChanged.connect(self._on_frag_toggled)
        self.frag_table.itemClicked.connect(self._on_frag_clicked)
        fl.addWidget(self.frag_table, 1)
        inner_split.addWidget(frag_panel)
        inner_split.setStretchFactor(0, 3)
        inner_split.setStretchFactor(1, 1)

        rl.addWidget(inner_split, 1)

        # Bottom action buttons
        bl = QHBoxLayout()
        tip = QLabel(
            "Shift+Drag or Alt+Drag draws a Zoom Box ('Kasten') · Drag pans · "
            "Click or right-click any peak to highlight it and assign a fragment size."
        )
        tip.setStyleSheet("color: #6E6E73; font-size: 11.5px;")
        bl.addWidget(tip)
        bl.addStretch()

        b_auto = QPushButton("Auto-Match")
        b_auto.clicked.connect(self.auto)
        bl.addWidget(b_auto)

        b_auto_chk = QPushButton("Auto-Match Checked")
        b_auto_chk.setToolTip("Re-run automatic size-standard matching on all checked samples")
        b_auto_chk.clicked.connect(self.auto_checked)
        bl.addWidget(b_auto_chk)

        b_clr = QPushButton("Clear Peaks")
        b_clr.clicked.connect(self.clear)
        bl.addWidget(b_clr)

        b_apply = QPushButton("Apply && Re-Analyze")
        b_apply.setObjectName("PrimaryButton")
        b_apply.clicked.connect(self.apply)
        bl.addWidget(b_apply)

        b_close = QPushButton("Close")
        b_close.clicked.connect(self.close)
        bl.addWidget(b_close)

        rl.addLayout(bl)

        split.addWidget(sidebar)
        split.addWidget(right)
        split.setStretchFactor(1, 1)
        lay.addWidget(split)
        if self.rows:
            self.list.setCurrentRow(0)

    # ---------------------------------------------- Sidebar & Filter Helpers
    def _refresh_list_item(self, idx: int):
        r = self.rows[idx]
        sizing = self.ar.sizing(self.pid, r["sample_id"])
        std = self.an._stds.get(r.get("size_standard") or "")
        n_tot = len(std["sizes"]) if std else 0
        if sizing is not None:
            sq = sizing.sq
            n_m = len(sizing.ladder_scans)
            txt = f"{r['file_name']}   ({n_m}/{n_tot} · SQ {sq:.2f})"
            st = "pass" if sq >= 0.75 else "check" if sq >= 0.25 else "low"
        else:
            txt = f"{r['file_name']}   (uncalibrated)"
            st = "new"
        it = self.list.item(idx)
        it.setText(txt)
        it.setIcon(status_icon(st))
        it.setData(Qt.UserRole + 1, st)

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
        self.sel_lbl.setText(f"{len(self._checked_indices())}/{len(self.rows)} checked")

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
            self.sel_peak_lbl.setText("Selected Peak: none")
            self.btn_assign_peak.setEnabled(False)
            return

        pk = c["peaks"]
        sig = c["sig"]
        if len(pk.scan) == 0:
            self.sel_peak_lbl.setText("Selected Peak: none")
            self.btn_assign_peak.setEnabled(False)
            return

        j = int(np.argmin(np.abs(pk.scan - self.selected_peak_scan)))
        if abs(float(pk.scan[j]) - self.selected_peak_scan) > 3.0:
            self.sel_peak_lbl.setText("Selected Peak: none")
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

        # Filled translucent curve under the selected peak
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
        r = self.rows[i]
        std = self.an._stds.get(r["size_standard"] or "")
        if std is None:
            self.info.setText("No size standard assigned for this sample.")
            return
        traces, _ = self.ar.traces(r["sample_id"])
        ch = std_channel(std["dye"], traces.shape[0])
        method = self.an._methods.get(r["method"] or "") or next(iter(self.an._methods.values()))
        pre = preprocess(traces, method.baseline_window, method.smoothing)
        sig = pre[ch]

        self.alg_cb.blockSignals(True)
        self.min_rfu_sb.blockSignals(True)
        sizing = self.ar.sizing(self.pid, r["sample_id"])
        if sizing is None:
            sizing = size_sample(pre, ch, std["sizes"], method.sizing_method, method.size_std_min_height)
        self.alg_cb.setCurrentText(sizing.method or method.sizing_method)
        self.min_rfu_sb.setValue(int(method.size_std_min_height))
        self.alg_cb.blockSignals(False)
        self.min_rfu_sb.blockSignals(False)

        self.x_min_sb.setMaximum(max(100, len(sig)))
        self.x_max_sb.setMaximum(max(100, len(sig) + 500))

        pk = find_trace_peaks(sig, float(self.min_rfu_sb.value()))
        self.selected_peak_scan = None
        self.cur = {
            "idx": i,
            "row": r,
            "std": std,
            "pre": pre,
            "sig": sig,
            "peaks": pk,
            "method": method,
            "sizing_method": self.alg_cb.currentText(),
            "scans": list(map(float, sizing.ladder_scans)),
            "sizes": list(map(float, sizing.ladder_sizes)),
            "manual": sizing.manual,
            "traces": traces,
            "ch": ch,
        }
        self.draw(preserve_zoom=False)

    def _on_params_changed(self):
        if self.cur is not None:
            self.cur["sizing_method"] = self.alg_cb.currentText()
            self.draw(preserve_zoom=True)

    def _redetect_peaks(self):
        if self.cur is not None:
            self.cur["peaks"] = find_trace_peaks(self.cur["sig"], float(self.min_rfu_sb.value()))
            self.draw(preserve_zoom=True)

    def draw(self, preserve_zoom: bool = False):
        c = self.cur
        if c is None:
            return
        saved_range = self.p_trace.vb.viewRange() if preserve_zoom else None

        self._peak_fill_items = []
        self.p_trace.clear()
        self.p_fit.clear()
        trace_col = DYE_HEX.get(c["std"]["dye"], "#EA580C")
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
        for x, s in zip(c["scans"], c["sizes"]):
            ix = min(max(0, int(round(x))), len(c["sig"]) - 1)
            h = float(c["sig"][ix])
            t = pg.TextItem(f"{s:g}", color="#1D1D1F", anchor=(0.5, 1.35))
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
        if n >= 6:
            x, s = np.array(c["scans"], dtype=float), np.array(c["sizes"], dtype=float)
            o = np.argsort(x)
            r_vals = np.polyval(np.polyfit(x[o], s[o], 4), x[o]) - s[o]
            for sz_v, rv in zip(s[o], r_vals):
                residuals_map[float(sz_v)] = float(rv)

            if self.bot_mode_cb.currentIndex() == 0:
                style_clean_plot(
                    self.p_fit,
                    bottom_label="Standard Fragment Length (nt)",
                    left_label="4th-Order Residual (nt)",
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
            else:
                style_clean_plot(
                    self.p_fit,
                    bottom_label="Scan Number",
                    left_label="Calibrated Size (nt)",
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
        sq_col = "#248A3D" if res.sq >= c["method"].sq_pass else "#C98A00" if res.sq >= c["method"].sq_low else "#C9342B"
        self.info.setText(
            f"<b style='font-size:12.5px;'>{c['row']['file_name']}</b> &nbsp;&middot;&nbsp; "
            f"Standard: <b>{c['row']['size_standard']}</b> &nbsp;&middot;&nbsp; "
            f"Matched: <b>{n}/{len(c['std']['sizes'])}</b> &nbsp;&middot;&nbsp; "
            f"<span style='color:{sq_col}; font-weight:700;'>SQ {res.sq:.2f}</span>"
            + (" &nbsp;<span style='color:#0066CC;'>(Manual)</span>" if c["manual"] else "")
            + (
                f" &nbsp;&middot;&nbsp; <span style='color:#6E6E73;'>Unmatched: {', '.join(f'{v:g}' for v in missing)}</span>"
                if missing
                else ""
            )
        )

    def _on_frag_toggled(self, item: QTableWidgetItem):
        if self._updating_table or self.cur is None or item.column() != 0:
            return
        sz = float(item.data(Qt.UserRole))
        c = self.cur
        if item.checkState() == Qt.Unchecked:
            if sz in c["sizes"]:
                k = c["sizes"].index(sz)
                del c["scans"][k]
                del c["sizes"][k]
                c["manual"] = True
                self.draw(preserve_zoom=True)
        else:
            if len(c["scans"]) >= 2 and len(c["peaks"].scan) > 0:
                deg = min(3, len(c["scans"]) - 1)
                pred = float(np.polyval(np.polyfit(c["sizes"], c["scans"], deg), sz))
                used = set(c["scans"])
                avail = [float(s) for s in c["peaks"].scan if float(s) not in used]
                if avail:
                    best = min(avail, key=lambda s: abs(s - pred))
                    self.selected_peak_scan = best
                    self._assign(best, sz)
                    return
            self.draw(preserve_zoom=True)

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
        # Highlight & fill the selected peak immediately so the user sees which peak is active
        self.select_peak(scan)

        if ev.button() == Qt.RightButton:
            QApplication.processEvents()
            menu = self._build_peak_assign_menu(scan)
            menu.exec(ev.screenPos().toPoint())

    def _remove(self, k: int):
        del self.cur["scans"][k]
        del self.cur["sizes"][k]
        self.cur["manual"] = True
        self.draw(preserve_zoom=True)

    def _assign(self, scan: float, size: float):
        c = self.cur
        pairs = [(x, s) for x, s in zip(c["scans"], c["sizes"]) if x != scan and s != size] + [(scan, size)]
        pairs.sort()
        c["scans"], c["sizes"] = [p[0] for p in pairs], [p[1] for p in pairs]
        c["manual"] = True
        self.selected_peak_scan = scan
        self.draw(preserve_zoom=True)
        if any(b <= a for a, b in zip(c["sizes"], c["sizes"][1:])):
            self.info.setText(
                self.info.text() + "  <span style='color:#C9342B; font-weight:700;'>Non-monotonic assignment!</span>"
            )

    def auto(self):
        c = self.cur
        if c is None:
            return
        r = size_sample(
            c["pre"],
            c["ch"],
            c["std"]["sizes"],
            c["sizing_method"],
            float(self.min_rfu_sb.value()),
        )
        c["scans"], c["sizes"], c["manual"] = (
            list(map(float, r.ladder_scans)),
            list(map(float, r.ladder_sizes)),
            False,
        )
        self.draw(preserve_zoom=False)

    def auto_checked(self):
        indices = self._checked_indices()
        if not indices:
            QMessageBox.information(self, "Auto-Match Checked", "Tick one or more samples on the left first.")
            return
        changed_sids = []
        alg = self.alg_cb.currentText()
        min_h = float(self.min_rfu_sb.value())
        for idx in indices:
            r = self.rows[idx]
            std = self.an._stds.get(r["size_standard"] or "")
            if std is None:
                continue
            traces, _ = self.ar.traces(r["sample_id"])
            ch = std_channel(std["dye"], traces.shape[0])
            method = self.an._methods.get(r["method"] or "") or next(iter(self.an._methods.values()))
            pre = preprocess(traces, method.baseline_window, method.smoothing)
            sz = size_sample(pre, ch, std["sizes"], alg, min_h)
            sid = r["sample_id"]
            self.ar.update_project_sample(self.pid, sid, sizing_json=json.dumps(sz.to_dict()))
            self.an.analyse(self.pid, dict(r), reuse_sizing=True, persist=True)
            changed_sids.append(sid)
            self._refresh_list_item(idx)
        if self.cur is not None:
            self.load(self.cur["idx"])
        if changed_sids:
            self.sizingChanged.emit(changed_sids)

    def clear(self):
        if self.cur is None:
            return
        self.cur["scans"], self.cur["sizes"], self.cur["manual"] = [], [], True
        self.draw(preserve_zoom=True)

    def apply(self):
        c = self.cur
        if c is None:
            return
        res = resize_manual(c["scans"], c["sizes"], c["std"]["sizes"], c["sizing_method"])
        res.manual = c["manual"]
        sid = c["row"]["sample_id"]
        self.ar.update_project_sample(self.pid, sid, sizing_json=json.dumps(res.to_dict()))
        row = dict(c["row"])
        self.an.analyse(self.pid, row, reuse_sizing=True, persist=True)
        self._refresh_list_item(c["idx"])
        self.sizingChanged.emit([sid])
        self.draw(preserve_zoom=True)
