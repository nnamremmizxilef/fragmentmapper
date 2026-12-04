"""Sample Inspector dialog: ABIF metadata tags, raw un-baseline-corrected traces, and EPT run telemetry."""
from __future__ import annotations

import os
from typing import Dict, List, Optional

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QCheckBox,
    QDialog,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..core.abif import AbifFile
from ..core.archive import Archive
from ..core.panels import DYE_COLOURS
from ..core.peaks import preprocess
from .common import app_icon, dye_qcolor
from .theme import active_theme_tokens, style_clean_plot, theme_dye_hex


class SampleInspectorDialog(QDialog):
    """Inspect full ABIF metadata tags, raw fluorescence traces, and capillary EPT telemetry for one .fsa/.hid file."""

    def __init__(self, archive: Archive, sample_id: int, parent=None):
        super().__init__(parent)
        self.ar = archive
        self.sid = int(sample_id)
        self.setWindowTitle("Sample Info — Raw Data & EPT Run Telemetry")
        self.setWindowIcon(app_icon())
        self.resize(1120, 740)

        row = self.ar.con.execute("SELECT * FROM samples WHERE id=?", (self.sid,)).fetchone()
        self.sample_row = dict(row) if row is not None else {}
        self.abif: Optional[AbifFile] = None
        self.raw_traces: Optional[np.ndarray] = None
        self.ept: Dict[str, np.ndarray] = {}
        self.err_msg = ""

        path = self.sample_row.get("path") or ""
        if path and os.path.exists(path):
            try:
                self.abif = AbifFile(path)
                self.raw_traces = self.abif.traces()
                self.ept = self.abif.ept_telemetry()
            except Exception as exc:
                self.err_msg = str(exc)
        else:
            self.err_msg = f"Raw file not found on disk: {path or '(unknown path)'}"

        if self.sample_row.get("file_name"):
            self.setWindowTitle(f"Sample Inspector — {self.sample_row['file_name']}")

        lay = QVBoxLayout(self)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(10)

        lay.addWidget(self._build_summary_card())

        self.tabs = QTabWidget()
        self.tabs.addTab(self._build_tags_tab(), "Metadata && ABIF Tags")
        self.tabs.addTab(self._build_raw_tab(), "Raw Traces (Uncorrected)")
        self.tabs.addTab(self._build_ept_tab(), "EPT Run Telemetry")
        lay.addWidget(self.tabs, 1)

        btn_row = QHBoxLayout()
        btn_row.addStretch()
        b_close = QPushButton("Close")
        b_close.setObjectName("PrimaryButton")
        b_close.clicked.connect(self.accept)
        btn_row.addWidget(b_close)
        lay.addLayout(btn_row)

    # ------------------------------------------------------------ summary card
    def _build_summary_card(self) -> QFrame:
        card = QFrame()
        card.setObjectName("SurfaceCard")
        grid = QGridLayout(card)
        grid.setContentsMargins(12, 8, 12, 8)
        grid.setHorizontalSpacing(18)
        grid.setVerticalSpacing(4)

        r = self.sample_row
        f = self.abif
        epvt = f"{f.get('EPVt', 1):,} V" if (f and isinstance(f.get("EPVt", 1), (int, float))) else "—"
        invt = f"{f.get('InVt', 1):,} V" if (f and isinstance(f.get("InVt", 1), (int, float))) else "—"
        insc = f"{f.get('InSc', 1)} s" if (f and isinstance(f.get("InSc", 1), (int, float))) else "—"
        tmpr = f"{f.get('Tmpr', 1)} °C" if (f and isinstance(f.get("Tmpr", 1), (int, float))) else "—"
        lane = str(f.get("LANE", 1)) if (f and f.has("LANE", 1)) else "—"
        off_cnt = len(f.offscale_scans()) if f else 0

        pairs = [
            ("File:", r.get("file_name") or "—"),
            ("Sample:", r.get("sample_name") or "—"),
            ("Well / Capillary:", f"{r.get('well') or '—'}  (Lane {lane})"),
            ("Run Date:", (r.get("run_start") or "—").replace("T", " ")),
            ("Instrument:", f"{r.get('instrument') or '—'}  {('(' + r.get('model') + ')') if r.get('model') else ''}".strip()),
            ("Dye Set / Channels:", f"{r.get('dye_set') or '—'}  ({r.get('n_dyes') or 0} dyes)"),
            ("Run / Injection:", f"Run {epvt}  ·  Inj {invt} / {insc}"),
            ("Oven / Off-Scale:", f"{tmpr}  ·  {off_cnt:,} off-scale scan(s)"),
        ]
        tok = active_theme_tokens()
        muted = str(tok["text_muted"])
        for idx, (k, v) in enumerate(pairs):
            row_i, col_i = divmod(idx, 2)
            lbl_k = QLabel(f"<span style='color:{muted};'>{k}</span>")
            lbl_v = QLabel(f"<b>{v}</b>")
            lbl_v.setTextInteractionFlags(Qt.TextSelectableByMouse)
            grid.addWidget(lbl_k, row_i, col_i * 2)
            grid.addWidget(lbl_v, row_i, col_i * 2 + 1)
        grid.setColumnStretch(1, 1)
        grid.setColumnStretch(3, 1)
        return card

    # ------------------------------------------------------------ tab 1: tags
    def _build_tags_tab(self) -> QWidget:
        w = QWidget()
        vl = QVBoxLayout(w)
        vl.setContentsMargins(8, 8, 8, 8)
        vl.setSpacing(6)

        bar = QHBoxLayout()
        self.tag_filter = QLineEdit()
        self.tag_filter.setPlaceholderText("Filter ABIF tags by tag name, type, or value...")
        self.tag_filter.setClearButtonEnabled(True)
        self.tag_filter.setToolTip("Search across all binary directory tags stored in this .fsa/.hid file")
        self.tag_filter.textChanged.connect(self._filter_tags)
        bar.addWidget(self.tag_filter, 1)

        self.tag_count_lbl = QLabel()
        self.tag_count_lbl.setStyleSheet("color:#6E6E73;")
        bar.addWidget(self.tag_count_lbl)

        b_copy = QPushButton("Copy Tags (TSV)")
        b_copy.setToolTip("Copy all visible ABIF tags to the clipboard as tab-separated text")
        b_copy.clicked.connect(self._copy_tags)
        bar.addWidget(b_copy)
        vl.addLayout(bar)

        self.tag_table = QTableWidget(0, 5)
        self.tag_table.setHorizontalHeaderLabels(["Tag", "#", "Type", "Elements", "Value"])
        self.tag_table.setAlternatingRowColors(True)
        self.tag_table.verticalHeader().setDefaultSectionSize(23)
        self.tag_table.verticalHeader().setVisible(False)
        self.tag_table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.tag_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.tag_table.setSortingEnabled(True)
        self.tag_table.horizontalHeader().setStretchLastSection(True)

        self._all_tags = self.abif.all_tags() if self.abif is not None else []
        self._populate_tags(self._all_tags)
        vl.addWidget(self.tag_table, 1)

        if self.err_msg:
            err = QLabel(f"<span style='color:#C9342B;'>{self.err_msg}</span>")
            err.setWordWrap(True)
            vl.addWidget(err)
        return w

    def _populate_tags(self, tags: List[tuple]):
        self.tag_table.setSortingEnabled(False)
        self.tag_table.setRowCount(len(tags))
        for i, (nm, num, tname, cnt, val) in enumerate(tags):
            for c, txt in enumerate((nm, str(num), tname, f"{cnt:,}", val)):
                self.tag_table.setItem(i, c, QTableWidgetItem(txt))
        self.tag_table.setSortingEnabled(True)
        self.tag_table.resizeColumnsToContents()
        self.tag_table.horizontalHeader().setSectionResizeMode(4, QHeaderView.Stretch)
        self.tag_count_lbl.setText(f"{len(tags)} tag(s)")

    def _filter_tags(self, query: str):
        q = query.strip().lower()
        if not q:
            self._populate_tags(self._all_tags)
            return
        filtered = [
            row for row in self._all_tags if any(q in str(field).lower() for field in row)
        ]
        self._populate_tags(filtered)

    def _copy_tags(self):
        lines = ["Tag\t#\tType\tElements\tValue"]
        for r in range(self.tag_table.rowCount()):
            lines.append(
                "\t".join(
                    (self.tag_table.item(r, c).text() if self.tag_table.item(r, c) else "")
                    for c in range(self.tag_table.columnCount())
                )
            )
        QApplication.clipboard().setText("\n".join(lines))

    # ------------------------------------------------------------ tab 2: raw traces
    def _build_raw_tab(self) -> QWidget:
        w = QWidget()
        vl = QVBoxLayout(w)
        vl.setContentsMargins(8, 8, 8, 8)
        vl.setSpacing(6)

        bar = QHBoxLayout()
        bar.addWidget(QLabel("<b>Dye Channels:</b>"))
        self.raw_dye_btns: List[QToolButton] = []
        n_dyes = self.raw_traces.shape[0] if self.raw_traces is not None else 0
        tok = active_theme_tokens()
        for d in range(n_dyes):
            b = QToolButton()
            b.setText(DYE_COLOURS[d][0].upper() if d < len(DYE_COLOURS) else str(d + 1))
            b.setCheckable(True)
            b.setChecked(True)
            col = theme_dye_hex(d)
            b.setStyleSheet(
                f"QToolButton {{ color:#FFFFFF; background-color:{col}; font-weight:700; "
                f"min-width:22px; padding:3px 5px; border-radius:4px; border:1px solid {col}; }}"
                f"QToolButton:!checked {{ background-color:{tok['bg_tab_idle']}; color:{tok['text_muted']}; "
                f"border:1px solid {tok['border_strong']}; }}"
            )
            b.setToolTip(f"Toggle raw {DYE_COLOURS[d] if d < len(DYE_COLOURS) else d + 1} trace")
            b.toggled.connect(self._draw_raw_traces)
            bar.addWidget(b)
            self.raw_dye_btns.append(b)

        self.chk_show_baseline = QCheckBox("Overlay baseline-subtracted trace (dashed)")
        self.chk_show_baseline.setToolTip(
            "Compare the raw fluorescence trace directly against rolling-minimum baseline-subtracted signal"
        )
        self.chk_show_baseline.toggled.connect(self._draw_raw_traces)
        bar.addSpacing(12)
        bar.addWidget(self.chk_show_baseline)
        bar.addStretch()
        vl.addLayout(bar)

        self.raw_glw = pg.GraphicsLayoutWidget()
        self.raw_glw.setBackground(str(tok["plot_bg"]))
        self.raw_plot = self.raw_glw.addPlot(row=0, col=0)
        style_clean_plot(self.raw_plot, bottom_label="Scan Number", left_label="Raw Fluorescence (RFU)", left_width=64)
        vl.addWidget(self.raw_glw, 1)

        self._draw_raw_traces()
        return w

    def _draw_raw_traces(self):
        self.raw_plot.clear()
        if self.raw_traces is None:
            self.raw_plot.addItem(pg.TextItem(self.err_msg or "No raw trace data available.", color="#C9342B"))
            return
        n = self.raw_traces.shape[1]
        x = np.arange(n, dtype=np.float64)
        show_sub = self.chk_show_baseline.isChecked()
        sub = preprocess(self.raw_traces, 51, "none") if show_sub else None
        for d, btn in enumerate(self.raw_dye_btns):
            if not btn.isChecked() or d >= self.raw_traces.shape[0]:
                continue
            col = dye_qcolor(d)
            c = pg.PlotDataItem(x, np.asarray(self.raw_traces[d], dtype=np.float64), pen=pg.mkPen(col, width=1.2))
            self.raw_plot.addItem(c)
            c.setDownsampling(auto=True, method="peak")
            c.setClipToView(True)
            if sub is not None:
                c2 = pg.PlotDataItem(
                    x,
                    np.asarray(sub[d], dtype=np.float64),
                    pen=pg.mkPen(col, width=1.0, style=Qt.DashLine),
                )
                self.raw_plot.addItem(c2)
                c2.setDownsampling(auto=True, method="peak")
                c2.setClipToView(True)

    # ------------------------------------------------------------ tab 3: EPT telemetry
    def _build_ept_tab(self) -> QWidget:
        w = QWidget()
        vl = QVBoxLayout(w)
        vl.setContentsMargins(8, 8, 8, 8)
        vl.setSpacing(6)

        tip = QLabel(
            "Capillary electrophoresis telemetry (EPT) recorded during the run — sudden drops in voltage or current, "
            "or oven temperature drift, explain failed injections and shifted migration times."
        )
        tip.setWordWrap(True)
        tip.setStyleSheet("color:#6E6E73;")
        vl.addWidget(tip)

        tok = active_theme_tokens()
        self.ept_glw = pg.GraphicsLayoutWidget()
        self.ept_glw.setBackground(str(tok["plot_bg"]))
        self.ept_glw.ci.layout.setSpacing(10)
        self.ept_plots: Dict[str, pg.PlotItem] = {}

        if not self.ept:
            p0 = self.ept_glw.addPlot(row=0, col=0)
            p0.hideAxis("left")
            p0.hideAxis("bottom")
            p0.addItem(
                pg.TextItem(
                    self.err_msg or "No EPT telemetry channels (DATA5–DATA8) recorded in this file.",
                    color="#6E6E73",
                )
            )
        else:
            palette = ["#0066CC", "#248A3D", "#D97706", "#C9342B"]
            for idx, (label, arr) in enumerate(self.ept.items()):
                r_i, c_i = divmod(idx, 2)
                plt = self.ept_glw.addPlot(row=r_i, col=c_i)
                style_clean_plot(plt, bottom_label="EPT Sample Index", left_label=label, left_width=64)
                x = np.arange(len(arr), dtype=np.float64)
                col = palette[idx % len(palette)]
                plt.plot(x, arr, pen=pg.mkPen(col, width=1.5))
                plt.setTitle(
                    f"<b>{label}</b>  <span style='color:{tok['text_muted']};'>"
                    f"min {float(np.min(arr)):.1f} · med {float(np.median(arr)):.1f} · max {float(np.max(arr)):.1f}</span>",
                    size="8.6pt",
                )
                self.ept_plots[label] = plt
        vl.addWidget(self.ept_glw, 1)
        return w
