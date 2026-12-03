"""ggpubr-styled Size Match Editor: inspect and curate internal size standard calibration."""
from __future__ import annotations

import json
from typing import List

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QDialog,
    QFrame,
    QHBoxLayout,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QPushButton,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

from ..core.archive import Archive
from ..core.panels import DYE_HEX
from ..core.peaks import find_trace_peaks, preprocess
from ..core.project import ProjectAnalyser, std_channel
from ..core.sizing import resize_manual, size_sample
from .common import app_icon, status_icon
from .theme import plot_font, style_pubr_plot


class SizeMatchEditor(QDialog):
    sizingChanged = Signal(list)

    def __init__(self, archive: Archive, analyser: ProjectAnalyser, pid: int, rows: List[dict], parent=None):
        super().__init__(parent)
        self.ar, self.an, self.pid, self.rows = archive, analyser, pid, rows
        self.an.reload_library()
        self.setWindowTitle("Size Match Editor — Internal Size Standard Calibration")
        self.setWindowIcon(app_icon())
        self.resize(1240, 740)
        self.changed = set()

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        split = QSplitter(Qt.Horizontal)

        sidebar = QWidget()
        sidebar.setObjectName("SidebarPanel")
        sidebar.setMinimumWidth(230)
        sidebar.setMaximumWidth(285)
        sl = QVBoxLayout(sidebar)
        sl.setContentsMargins(10, 12, 10, 12)
        hdr = QLabel("PROJECT SAMPLES")
        hdr.setObjectName("SidebarTitle")
        sl.addWidget(hdr)
        self.list = QListWidget()
        self.list.setObjectName("SidebarList")
        for r in rows:
            self.list.addItem(QListWidgetItem(r["file_name"]))
        self.list.currentRowChanged.connect(self.load)
        sl.addWidget(self.list, 1)

        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(14, 12, 14, 12)
        rl.setSpacing(10)

        info_card = QFrame()
        info_card.setObjectName("ArchiveCard")
        il = QHBoxLayout(info_card)
        il.setContentsMargins(12, 8, 12, 8)
        self.info = QLabel()
        self.info.setWordWrap(True)
        il.addWidget(self.info)
        rl.addWidget(info_card)

        self.glw = pg.GraphicsLayoutWidget()
        self.glw.setBackground("#FFFFFF")
        self.glw.ci.layout.setSpacing(12)
        self.glw.ci.layout.setContentsMargins(10, 10, 14, 10)

        self.p_trace = self.glw.addPlot(row=0, col=0)
        self.p_trace.setMenuEnabled(False)
        style_pubr_plot(self.p_trace, bottom_label="Scan Number", left_label="Fluorescence (RFU)", left_width=60)

        self.p_fit = self.glw.addPlot(row=1, col=0)
        self.p_fit.setMenuEnabled(False)
        style_pubr_plot(
            self.p_fit,
            bottom_label="Standard Fragment Length (nt)",
            left_label="4th-Order Residual (nt)",
            left_width=60,
        )
        self.glw.ci.layout.setRowStretchFactor(0, 3)
        self.glw.ci.layout.setRowStretchFactor(1, 2)
        self.glw.scene().sigMouseClicked.connect(self._clicked)
        rl.addWidget(self.glw, 1)

        bl = QHBoxLayout()
        tip = QLabel("Right-click any candidate peak on the trace to assign or remove a standard fragment size.")
        tip.setStyleSheet("color: #475569; font-size: 12px;")
        bl.addWidget(tip)
        bl.addStretch()

        b_auto = QPushButton("Auto-Match")
        b_auto.clicked.connect(self.auto)
        bl.addWidget(b_auto)

        b_clr = QPushButton("Clear All")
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
        self.cur = None
        if rows:
            self.list.setCurrentRow(0)

    def load(self, i: int):
        if i < 0:
            return
        r = self.rows[i]
        std = self.an._stds.get(r["size_standard"] or "")
        if std is None:
            self.info.setText("No size standard assigned for this sample.")
            return
        traces, _ = self.ar.traces(r["sample_id"])
        ch = std_channel(std["dye"], traces.shape[0])
        method = self.an._methods.get(r["method"] or "") or next(iter(self.an._methods.values()))
        sig = preprocess(traces, method.baseline_window, method.smoothing)[ch]
        pk = find_trace_peaks(sig, method.size_std_min_height)
        sizing = self.ar.sizing(self.pid, r["sample_id"])
        if sizing is None:
            sizing = size_sample(
                preprocess(traces, method.baseline_window, method.smoothing),
                ch,
                std["sizes"],
                method.sizing_method,
                method.size_std_min_height,
            )
        self.cur = {
            "row": r,
            "std": std,
            "sig": sig,
            "peaks": pk,
            "method": method,
            "scans": list(map(float, sizing.ladder_scans)),
            "sizes": list(map(float, sizing.ladder_sizes)),
            "manual": sizing.manual,
            "traces": traces,
            "ch": ch,
        }
        self.draw()

    def draw(self):
        c = self.cur
        self.p_trace.clear()
        self.p_fit.clear()
        trace_col = DYE_HEX.get(c["std"]["dye"], "#EA580C")
        self.p_trace.plot(np.asarray(c["sig"], dtype=np.float64), pen=pg.mkPen(trace_col, width=1.4))
        pk = c["peaks"]
        self.p_trace.plot(
            np.asarray(pk.scan, dtype=np.float64),
            np.asarray(pk.height, dtype=np.float64),
            pen=None,
            symbol="o",
            symbolSize=5,
            symbolBrush="#94A3B8",
            symbolPen=None,
        )
        lfont = plot_font(8.5, bold=True)
        for x, s in zip(c["scans"], c["sizes"]):
            h = c["sig"][int(x)]
            t = pg.TextItem(f"{s:g}", color="#0F172A", anchor=(0.5, 1.35))
            t.setFont(lfont)
            t.setPos(x, h)
            self.p_trace.addItem(t)
        if c["scans"]:
            self.p_trace.plot(
                c["scans"],
                [c["sig"][int(x)] for x in c["scans"]],
                pen=None,
                symbol="t",
                symbolBrush="#16A34A",
                symbolPen=pg.mkPen("#FFFFFF", width=0.8),
                symbolSize=10,
            )
            lo, hi = min(c["scans"]), max(c["scans"])
            self.p_trace.setXRange(lo - 300, hi + 300)
            hmax = max(c["sig"][int(x)] for x in c["scans"])
            self.p_trace.setYRange(-0.05 * hmax, 1.38 * hmax)

        n = len(c["scans"])
        res = resize_manual(c["scans"], c["sizes"], c["std"]["sizes"], c["method"].sizing_method)
        if n >= 6:
            # Subtle ±0.5 nt tolerance band
            band = pg.LinearRegionItem(
                values=(-0.5, 0.5),
                orientation="horizontal",
                movable=False,
                brush=pg.mkBrush(22, 163, 74, 24),
                pen=pg.mkPen(None),
            )
            self.p_fit.addItem(band)
            self.p_fit.addLine(y=0, pen=pg.mkPen("#94A3B8", width=1.1, style=Qt.DashLine))
            x, s = np.array(c["scans"]), np.array(c["sizes"])
            o = np.argsort(x)
            r = np.polyval(np.polyfit(x[o], s[o], 4), x[o]) - s[o]
            self.p_fit.plot(
                s[o],
                r,
                pen=pg.mkPen("#64748B", width=1.2),
                symbol="o",
                symbolSize=7,
                symbolBrush="#2563EB",
                symbolPen=pg.mkPen("#FFFFFF", width=0.8),
            )
        missing = [v for v in c["std"]["sizes"] if v not in c["sizes"]]
        sq_col = "#15803D" if res.sq >= c["method"].sq_pass else "#D97706" if res.sq >= c["method"].sq_low else "#DC2626"
        self.info.setText(
            f"<b style='font-size:13px;'>{c['row']['file_name']}</b> &nbsp;&middot;&nbsp; "
            f"Standard: <b>{c['row']['size_standard']}</b> &nbsp;&middot;&nbsp; "
            f"Matched: <b>{n}/{len(c['std']['sizes'])}</b> &nbsp;&middot;&nbsp; "
            f"<span style='color:{sq_col}; font-weight:700;'>SQ {res.sq:.2f}</span>"
            + (" &nbsp;<span style='color:#2563EB;'>(Manual)</span>" if c["manual"] else "")
            + (
                f" &nbsp;&middot;&nbsp; <span style='color:#64748B;'>Unmatched: {', '.join(f'{v:g}' for v in missing)}</span>"
                if missing
                else ""
            )
        )
        it = self.list.item(self.list.currentRow())
        it.setIcon(
            status_icon(
                "pass" if res.sq >= c["method"].sq_pass else "check" if res.sq >= c["method"].sq_low else "low"
            )
        )

    def _clicked(self, ev):
        if self.cur is None or ev.button() != Qt.RightButton:
            return
        vb = self.p_trace.vb
        if not vb.sceneBoundingRect().contains(ev.scenePos()):
            return
        x = vb.mapSceneToView(ev.scenePos()).x()
        (x0, x1), _ = vb.viewRange()
        tol = 8 * (x1 - x0) / max(vb.width(), 1)
        pk = self.cur["peaks"]
        if len(pk.scan) == 0:
            return
        j = int(np.argmin(np.abs(pk.scan - x)))
        if abs(pk.scan[j] - x) > tol:
            return
        scan = float(pk.scan[j])
        menu = QMenu(self)
        if scan in self.cur["scans"]:
            k = self.cur["scans"].index(scan)
            menu.addAction(f"Remove {self.cur['sizes'][k]:g} nt from Peak", lambda: self._remove(k))
        sub = menu.addMenu(f"Assign Fragment Size to Peak at Scan {int(scan)}")
        for v in self.cur["std"]["sizes"]:
            sub.addAction(
                f"{v:g} nt" + ("  (assigned)" if v in self.cur["sizes"] else ""),
                lambda v=v: self._assign(scan, v),
            )
        menu.exec(ev.screenPos().toPoint())

    def _remove(self, k):
        del self.cur["scans"][k]
        del self.cur["sizes"][k]
        self.cur["manual"] = True
        self.draw()

    def _assign(self, scan, size):
        c = self.cur
        pairs = [(x, s) for x, s in zip(c["scans"], c["sizes"]) if x != scan and s != size] + [(scan, size)]
        pairs.sort()
        c["scans"], c["sizes"] = [p[0] for p in pairs], [p[1] for p in pairs]
        c["manual"] = True
        if any(b <= a for a, b in zip(c["sizes"], c["sizes"][1:])):
            self.info.setText(self.info.text() + "  <span style='color:#DC2626; font-weight:700;'>Non-monotonic assignment!</span>")
        self.draw()

    def auto(self):
        c = self.cur
        r = size_sample(
            preprocess(c["traces"], c["method"].baseline_window, c["method"].smoothing),
            c["ch"],
            c["std"]["sizes"],
            c["method"].sizing_method,
            c["method"].size_std_min_height,
        )
        c["scans"], c["sizes"], c["manual"] = (
            list(map(float, r.ladder_scans)),
            list(map(float, r.ladder_sizes)),
            False,
        )
        self.draw()

    def clear(self):
        self.cur["scans"], self.cur["sizes"], self.cur["manual"] = [], [], True
        self.draw()

    def apply(self):
        c = self.cur
        if c is None:
            return
        res = resize_manual(c["scans"], c["sizes"], c["std"]["sizes"], c["method"].sizing_method)
        res.manual = c["manual"]
        sid = c["row"]["sample_id"]
        self.ar.update_project_sample(self.pid, sid, sizing_json=json.dumps(res.to_dict()))
        row = dict(c["row"])
        self.an.analyse(self.pid, row, reuse_sizing=True, persist=True)
        self.sizingChanged.emit([sid])
        self.draw()
