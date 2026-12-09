"""Sample Inspector: project-aware ABIF metadata tags, raw un-baseline-corrected traces, and EPT run telemetry."""
from __future__ import annotations

import json
import os
from typing import Dict, List, Optional

import numpy as np
import pyqtgraph as pg
from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtGui import QColor, QIcon, QPainter, QPixmap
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
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QSplitter,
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
from .theme import active_theme_tokens, is_dark_theme, style_clean_plot, theme_dye_hex


def sample_sizing_status(row: dict) -> tuple[str, Optional[float]]:
    """Extract ``(status, sq)`` from a project_samples row dict."""
    sq: Optional[float] = None
    sj = row.get("sizing_json")
    if sj:
        try:
            d = json.loads(sj) if isinstance(sj, str) else dict(sj)
            raw_sq = d.get("sq")
            if isinstance(raw_sq, (int, float)):
                sq = float(raw_sq)
        except Exception:
            pass
    status = str(row.get("status") or "").strip().lower()
    if status in ("pass", "check", "low", "new"):
        return status, sq
    if sq is not None:
        if sq >= 0.90:
            return "pass", sq
        if sq >= 0.70:
            return "check", sq
        return "low", sq
    return "new", sq


def status_dot_icon(status: str, dark: Optional[bool] = None) -> QIcon:
    """Render a crisp HiDPI status dot icon for sample lists and the Projects sidebar."""
    if dark is None:
        dark = is_dark_theme()
    palette = (
        {"pass": "#34D399", "check": "#FBBF24", "low": "#F87171", "new": "#6E7385"}
        if dark
        else {"pass": "#248A3D", "check": "#D97706", "low": "#C9342B", "new": "#9CA3AF"}
    )
    col = QColor(palette.get(status, palette["new"]))
    sz = 28  # 2x HiDPI for 14px logical icon
    pm = QPixmap(sz, sz)
    pm.fill(Qt.transparent)
    p = QPainter(pm)
    p.setRenderHint(QPainter.Antialiasing, True)
    p.setPen(Qt.NoPen)
    p.setBrush(col)
    p.drawEllipse(8, 8, 12, 12)
    p.end()
    pm.setDevicePixelRatio(2.0)
    return QIcon(pm)


class SampleInspectorDialog(QDialog):
    """Project-aware diagnostic inspector for ABIF metadata tags, raw fluorescence traces, and EPT telemetry."""

    sampleSelected = Signal(int)

    def __init__(
        self,
        archive: Archive,
        sample_id: Optional[int] = None,
        parent=None,
        *,
        project_id: Optional[int] = None,
        rows: Optional[List[dict]] = None,
        project_name: str = "",
    ):
        super().__init__(parent)
        self.ar = archive
        self.project_id: Optional[int] = int(project_id) if project_id is not None else None
        self.project_name: str = project_name
        if self.project_id is not None and not self.project_name:
            pr = self.ar.con.execute("SELECT name FROM projects WHERE id=?", (self.project_id,)).fetchone()
            self.project_name = str(pr["name"]) if pr is not None else ""

        self._project_mode: bool = (self.project_id is not None) or (rows is not None)
        if rows is not None:
            self.sample_rows: List[dict] = [dict(r) for r in rows]
        elif self.project_id is not None:
            self.sample_rows = [dict(r) for r in self.ar.project_samples(self.project_id)]
        elif sample_id is not None:
            row = self.ar.con.execute("SELECT * FROM samples WHERE id=?", (int(sample_id),)).fetchone()
            self.sample_rows = [dict(row)] if row is not None else []
        else:
            self.sample_rows = []

        # Normalize sample_id key across project_samples rows (sample_id) and samples rows (id)
        for r in self.sample_rows:
            if "sample_id" not in r and "id" in r:
                r["sample_id"] = int(r["id"])

        if sample_id is not None:
            self.sid: int = int(sample_id)
        elif self.sample_rows:
            self.sid = int(self.sample_rows[0]["sample_id"])
        else:
            self.sid = -1

        self.sample_row: dict = {}
        self.abif: Optional[AbifFile] = None
        self.raw_traces: Optional[np.ndarray] = None
        self.ept: Dict[str, np.ndarray] = {}
        self.err_msg: str = ""
        self._all_tags: List[tuple] = []
        self._checked_dyes: Dict[int, bool] = {}
        self._embedded: bool = False
        self._show_inner_sidebar: bool = True
        self._syncing_list: bool = False

        self.setWindowTitle("Sample Inspector — Raw Data & EPT Run Telemetry")
        self.setWindowIcon(app_icon())
        self.setMinimumSize(0, 0)
        self.resize(1160, 740)

        self._root_lay = QVBoxLayout(self)
        self._root_lay.setContentsMargins(10, 10, 10, 10)
        self._root_lay.setSpacing(8)

        self.splitter = QSplitter(Qt.Horizontal)
        self.splitter.setChildrenCollapsible(False)
        self.splitter.setHandleWidth(6)

        # --- Left Pane: Project Sample Switcher Sidebar ---
        self.sample_sidebar = self._build_sample_sidebar()
        self.splitter.addWidget(self.sample_sidebar)

        # --- Right Pane: Summary Card + Tags / Raw Traces / EPT Telemetry ---
        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(8 if self._project_mode else 0, 0, 0, 0)
        rl.setSpacing(8)
        self._right_lay = rl

        rl.addWidget(self._build_summary_card())

        self.tabs = QTabWidget()
        self.tabs.addTab(self._build_tags_tab(), "Metadata && ABIF Tags")
        self.tabs.addTab(self._build_raw_tab(), "Raw Traces (Uncorrected)")
        self.tabs.addTab(self._build_ept_tab(), "EPT Run Telemetry")
        rl.addWidget(self.tabs, 1)

        self.splitter.addWidget(right)
        self.splitter.setStretchFactor(0, 0)
        self.splitter.setStretchFactor(1, 1)
        self.splitter.setSizes([245, 900])
        self._root_lay.addWidget(self.splitter, 1)

        # Standalone modal close bar (hidden automatically when embedded in workspace tab)
        self.close_bar = QWidget()
        cb_lay = QHBoxLayout(self.close_bar)
        cb_lay.setContentsMargins(0, 0, 0, 0)
        cb_lay.addStretch()
        b_close = QPushButton("Close")
        b_close.setObjectName("PrimaryButton")
        b_close.clicked.connect(self.accept)
        cb_lay.addWidget(b_close)
        self._root_lay.addWidget(self.close_bar)

        self.sample_sidebar.setVisible(self._project_mode)
        self._populate_sample_list()
        if self.sid >= 0:
            self.select_sample(self.sid, emit_signal=False)
        else:
            self._refresh_all_views()

    # ------------------------------------------------------------ embedding API
    def set_workspace_mode(self, embedded_in_tab: bool, show_inner_sidebar: bool = True):
        """Adapt spacing, close bar, and inner sample sidebar when docked vs. popped out."""
        self._embedded = bool(embedded_in_tab)
        self._show_inner_sidebar = bool(show_inner_sidebar)
        self.close_bar.setVisible(not self._embedded)
        m = 6 if self._embedded else 10
        self._root_lay.setContentsMargins(m, m, m, m)
        show_sb = self._project_mode and self._show_inner_sidebar
        self.sample_sidebar.setVisible(show_sb)
        self._right_lay.setContentsMargins(8 if show_sb else 0, 0, 0, 0)

    def set_embedded(self, embedded: bool):
        """Adapt spacing and dialog buttons when hosted inside a MainWindow workspace tab."""
        self.set_workspace_mode(embedded_in_tab=bool(embedded), show_inner_sidebar=not bool(embedded))

    def apply_appearance(self, _prefs=None):
        """Live-refresh theme colors, status dots, and plot backgrounds."""
        tok = active_theme_tokens()
        if hasattr(self, "raw_glw"):
            self.raw_glw.setBackground(str(tok["plot_bg"]))
            style_clean_plot(
                self.raw_plot, bottom_label="Scan Number", left_label="Raw Fluorescence (RFU)", left_width=64
            )
        if hasattr(self, "ept_glw"):
            self.ept_glw.setBackground(str(tok["plot_bg"]))
        self._populate_sample_list()
        self._refresh_summary_card()
        self._rebuild_raw_dye_buttons()
        self._draw_raw_traces()
        self._rebuild_ept_plots()

    # ------------------------------------------------------------ sidebar
    def _build_sample_sidebar(self) -> QWidget:
        panel = QWidget()
        panel.setObjectName("SidebarPanel")
        panel.setMinimumWidth(165)
        panel.setMaximumWidth(540)
        sl = QVBoxLayout(panel)
        sl.setContentsMargins(8, 8, 8, 8)
        sl.setSpacing(6)

        hdr_row = QHBoxLayout()
        hdr_row.setContentsMargins(0, 0, 0, 0)
        hdr_row.setSpacing(4)
        self.lbl_samples_hdr = QLabel("SAMPLES")
        self.lbl_samples_hdr.setObjectName("SidebarTitle")
        hdr_row.addWidget(self.lbl_samples_hdr)
        hdr_row.addStretch(1)

        self.btn_prev_sample = QToolButton()
        self.btn_prev_sample.setText("‹")
        self.btn_prev_sample.setFixedSize(22, 22)
        self.btn_prev_sample.setStyleSheet("QToolButton { font-size: 14px; font-weight: 600; padding: 0px; }")
        self.btn_prev_sample.setToolTip("Previous sample")
        self.btn_prev_sample.clicked.connect(lambda: self.step_sample(-1))
        hdr_row.addWidget(self.btn_prev_sample)

        self.btn_next_sample = QToolButton()
        self.btn_next_sample.setText("›")
        self.btn_next_sample.setFixedSize(22, 22)
        self.btn_next_sample.setStyleSheet("QToolButton { font-size: 14px; font-weight: 600; padding: 0px; }")
        self.btn_next_sample.setToolTip("Next sample")
        self.btn_next_sample.clicked.connect(lambda: self.step_sample(1))
        hdr_row.addWidget(self.btn_next_sample)
        sl.addLayout(hdr_row)

        self.sample_filter = QLineEdit()
        self.sample_filter.setPlaceholderText("Filter samples...")
        self.sample_filter.setClearButtonEnabled(True)
        self.sample_filter.setToolTip("Filter samples in this project by name, file, well, or status")
        self.sample_filter.textChanged.connect(self._apply_sample_filter)
        sl.addWidget(self.sample_filter)

        self.sample_list = QListWidget()
        self.sample_list.setObjectName("SidebarList")
        self.sample_list.setIconSize(QSize(14, 14))
        self.sample_list.currentItemChanged.connect(self._on_sample_list_changed)
        sl.addWidget(self.sample_list, 1)
        return panel

    def _populate_sample_list(self):
        self._syncing_list = True
        try:
            self.sample_list.clear()
            dark = is_dark_theme()
            dot_cache: Dict[str, QIcon] = {}
            for r in self.sample_rows:
                sid = int(r["sample_id"])
                sname = str(r.get("sample_name") or "").strip() or str(r.get("file_name") or f"Sample {sid}")
                fname = str(r.get("file_name") or "")
                well = str(r.get("well") or "").strip()
                panel = str(r.get("panel") or "").strip()
                reviewed = bool(int(r.get("reviewed") or 0))
                status, sq = sample_sizing_status(r)
                if status not in dot_cache:
                    dot_cache[status] = status_dot_icon(status, dark=dark)

                label = f"{sname}  ✓" if reviewed else sname
                it = QListWidgetItem(dot_cache[status], label)
                it.setData(Qt.UserRole, sid)
                sq_txt = f"SQ {sq:.4f}" if isinstance(sq, (int, float)) else "unanalysed"
                search_blob = f"{sname} {fname} {well} {panel} {status}".lower()
                it.setData(Qt.UserRole + 1, search_blob)
                tip_parts = [f"Sample: {sname}"]
                if fname and fname != sname:
                    tip_parts.append(f"File: {fname}")
                meta = " · ".join(x for x in (well, panel, f"{status} ({sq_txt})") if x)
                if meta:
                    tip_parts.append(meta)
                it.setToolTip("\n".join(tip_parts))
                self.sample_list.addItem(it)

            self.lbl_samples_hdr.setText(f"SAMPLES ({len(self.sample_rows)})")
            self._apply_sample_filter(self.sample_filter.text() if hasattr(self, "sample_filter") else "")
            self._highlight_sid_in_list(self.sid)
        finally:
            self._syncing_list = False
        self._update_nav_buttons()

    def _apply_sample_filter(self, query: str):
        q = query.strip().lower()
        for i in range(self.sample_list.count()):
            it = self.sample_list.item(i)
            blob = str(it.data(Qt.UserRole + 1) or "")
            it.setHidden(bool(q) and (q not in blob))
        self._update_nav_buttons()

    def _highlight_sid_in_list(self, sid: int):
        for i in range(self.sample_list.count()):
            it = self.sample_list.item(i)
            if int(it.data(Qt.UserRole)) == int(sid):
                self.sample_list.setCurrentItem(it)
                self.sample_list.scrollToItem(it)
                return

    def _visible_list_indices(self) -> List[int]:
        return [i for i in range(self.sample_list.count()) if not self.sample_list.item(i).isHidden()]

    def _update_nav_buttons(self):
        vis = self._visible_list_indices()
        multi = len(self.sample_rows) > 1
        cur_row = self.sample_list.currentRow()
        pos = vis.index(cur_row) if cur_row in vis else -1
        can_prev = multi and pos > 0
        can_next = multi and (0 <= pos < len(vis) - 1)
        for btn, en in (
            (self.btn_prev_sample, can_prev),
            (self.btn_next_sample, can_next),
            (self.btn_card_prev, can_prev),
            (self.btn_card_next, can_next),
        ):
            btn.setEnabled(en)
        self.btn_card_prev.setVisible(multi)
        self.btn_card_next.setVisible(multi)

    def _on_sample_list_changed(self, current: Optional[QListWidgetItem], _prev: Optional[QListWidgetItem]):
        if self._syncing_list or current is None:
            return
        sid = current.data(Qt.UserRole)
        if sid is not None and int(sid) != self.sid:
            self.select_sample(int(sid), emit_signal=True)

    def step_sample(self, delta: int):
        """Step to the previous (-1) or next (+1) visible sample in the project list."""
        vis = self._visible_list_indices()
        if not vis:
            return
        cur_row = self.sample_list.currentRow()
        pos = vis.index(cur_row) if cur_row in vis else 0
        new_pos = max(0, min(len(vis) - 1, pos + delta))
        it = self.sample_list.item(vis[new_pos])
        if it is not None:
            self.sample_list.setCurrentItem(it)
            sid = int(it.data(Qt.UserRole))
            if sid != self.sid:
                self.select_sample(sid, emit_signal=True)

    def set_project_samples(
        self,
        project_id: Optional[int],
        rows: List[dict],
        select_sid: Optional[int] = None,
        project_name: str = "",
    ):
        """Update the inspector's project sample roster and optionally focus *select_sid*."""
        self.project_id = int(project_id) if project_id is not None else None
        if project_name:
            self.project_name = project_name
        elif self.project_id is not None:
            pr = self.ar.con.execute("SELECT name FROM projects WHERE id=?", (self.project_id,)).fetchone()
            self.project_name = str(pr["name"]) if pr is not None else ""
        self._project_mode = True
        self.sample_rows = [dict(r) for r in rows]
        for r in self.sample_rows:
            if "sample_id" not in r and "id" in r:
                r["sample_id"] = int(r["id"])
        show_sb = self._project_mode and self._show_inner_sidebar
        self.sample_sidebar.setVisible(show_sb)
        self._right_lay.setContentsMargins(8 if show_sb else 0, 0, 0, 0)
        target = int(select_sid) if select_sid is not None else self.sid
        if not any(int(r["sample_id"]) == target for r in self.sample_rows) and self.sample_rows:
            target = int(self.sample_rows[0]["sample_id"])
        self._populate_sample_list()
        if target >= 0:
            self.select_sample(target, emit_signal=False)

    # ------------------------------------------------------------ sample loading
    def select_sample(self, sample_id: int, *, emit_signal: bool = True) -> bool:
        """Load ABIF metadata, raw traces, and EPT telemetry for *sample_id* and refresh all panes."""
        sid = int(sample_id)
        row = self.ar.con.execute("SELECT * FROM samples WHERE id=?", (sid,)).fetchone()
        if row is None:
            return False
        self.sid = sid
        self.sample_row = dict(row)
        # Merge project-level fields (status, panel, sizing_json, reviewed) if present in sample_rows
        for pr in self.sample_rows:
            if int(pr.get("sample_id", -1)) == sid:
                for k in ("status", "panel", "size_standard", "method", "sizing_json", "reviewed", "sample_type"):
                    if k in pr:
                        self.sample_row[k] = pr[k]
                break

        self.abif = None
        self.raw_traces = None
        self.ept = {}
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

        fn = self.sample_row.get("file_name") or f"Sample {sid}"
        if self.project_name:
            self.setWindowTitle(f"Sample Inspector — {self.project_name} · {fn}")
        else:
            self.setWindowTitle(f"Sample Inspector — {fn}")

        self._syncing_list = True
        try:
            self._highlight_sid_in_list(sid)
        finally:
            self._syncing_list = False
        self._update_nav_buttons()
        self._refresh_all_views()
        if emit_signal:
            self.sampleSelected.emit(sid)
        return True

    def _refresh_all_views(self):
        self._refresh_summary_card()
        self._all_tags = self.abif.all_tags() if self.abif is not None else []
        self._filter_tags(self.tag_filter.text() if hasattr(self, "tag_filter") else "")
        if self.err_msg:
            self.err_lbl.setText(f"<span style='color:#C9342B;'>{self.err_msg}</span>")
            self.err_lbl.setVisible(True)
        else:
            self.err_lbl.setVisible(False)
        self._rebuild_raw_dye_buttons()
        self._draw_raw_traces()
        self._rebuild_ept_plots()

    # ------------------------------------------------------------ summary card
    def _build_summary_card(self) -> QFrame:
        card = QFrame()
        card.setObjectName("SurfaceCard")
        outer = QVBoxLayout(card)
        outer.setContentsMargins(12, 8, 12, 8)
        outer.setSpacing(6)

        hdr = QHBoxLayout()
        hdr.setContentsMargins(0, 0, 0, 0)
        hdr.setSpacing(8)
        self.lbl_sample_title = QLabel("<b>—</b>")
        self.lbl_sample_title.setTextInteractionFlags(Qt.TextSelectableByMouse)
        hdr.addWidget(self.lbl_sample_title, 1)

        self.lbl_status_badge = QLabel()
        hdr.addWidget(self.lbl_status_badge)

        self.btn_card_prev = QPushButton("‹ Prev")
        self.btn_card_prev.setToolTip("Inspect previous sample in project")
        self.btn_card_prev.clicked.connect(lambda: self.step_sample(-1))
        hdr.addWidget(self.btn_card_prev)

        self.btn_card_next = QPushButton("Next ›")
        self.btn_card_next.setToolTip("Inspect next sample in project")
        self.btn_card_next.clicked.connect(lambda: self.step_sample(1))
        hdr.addWidget(self.btn_card_next)
        outer.addLayout(hdr)

        grid = QGridLayout()
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setHorizontalSpacing(18)
        grid.setVerticalSpacing(3)

        self._summary_keys = [
            ("file", "File:"),
            ("sample", "Sample:"),
            ("well", "Well / Capillary:"),
            ("run_date", "Run Date:"),
            ("instrument", "Instrument:"),
            ("dyes", "Dye Set / Channels:"),
            ("injection", "Run / Injection:"),
            ("oven", "Oven / Off-Scale:"),
        ]
        self._summary_key_lbls: Dict[str, QLabel] = {}
        self._summary_vals: Dict[str, QLabel] = {}
        for idx, (key, title) in enumerate(self._summary_keys):
            row_i, col_i = divmod(idx, 2)
            lbl_k = QLabel(title)
            lbl_v = QLabel("<b>—</b>")
            lbl_v.setTextInteractionFlags(Qt.TextSelectableByMouse)
            grid.addWidget(lbl_k, row_i, col_i * 2)
            grid.addWidget(lbl_v, row_i, col_i * 2 + 1)
            self._summary_key_lbls[key] = lbl_k
            self._summary_vals[key] = lbl_v
        grid.setColumnStretch(1, 1)
        grid.setColumnStretch(3, 1)
        outer.addLayout(grid)
        return card

    def _refresh_summary_card(self):
        r = self.sample_row
        f = self.abif
        tok = active_theme_tokens()
        muted = str(tok["text_muted"])

        epvt = f"{f.get('EPVt', 1):,} V" if (f and isinstance(f.get("EPVt", 1), (int, float))) else "—"
        invt = f"{f.get('InVt', 1):,} V" if (f and isinstance(f.get("InVt", 1), (int, float))) else "—"
        insc = f"{f.get('InSc', 1)} s" if (f and isinstance(f.get("InSc", 1), (int, float))) else "—"
        tmpr = f"{f.get('Tmpr', 1)} °C" if (f and isinstance(f.get("Tmpr", 1), (int, float))) else "—"
        lane = str(f.get("LANE", 1)) if (f and f.has("LANE", 1)) else "—"
        off_cnt = len(f.offscale_scans()) if f else 0

        sname = str(r.get("sample_name") or "").strip()
        fname = str(r.get("file_name") or "—")
        if sname and sname != fname:
            self.lbl_sample_title.setText(
                f"<span style='font-size:13px;font-weight:700;'>{sname}</span>"
                f"&nbsp;&nbsp;<span style='color:{muted};font-size:11.5px;'>{fname}</span>"
            )
        else:
            self.lbl_sample_title.setText(f"<span style='font-size:13px;font-weight:700;'>{fname}</span>")

        status, sq = sample_sizing_status(r)
        status_disp = {"pass": "Pass", "check": "Check", "low": "Low", "new": "Unanalysed"}.get(status, status.title())
        panel = str(r.get("panel") or "").strip()
        badge_parts = []
        if panel:
            badge_parts.append(panel)
        if isinstance(sq, (int, float)):
            badge_parts.append(f"SQ {sq:.4f} ({status_disp})")
        elif status != "new":
            badge_parts.append(status_disp)
        self.lbl_status_badge.setText(
            f"<span style='color:{muted};font-size:11px;'>{'  ·  '.join(badge_parts)}</span>" if badge_parts else ""
        )

        vals = {
            "file": fname,
            "sample": sname or "—",
            "well": f"{r.get('well') or '—'}  (Lane {lane})",
            "run_date": (r.get("run_start") or "—").replace("T", " "),
            "instrument": f"{r.get('instrument') or '—'}  {('(' + r.get('model') + ')') if r.get('model') else ''}".strip(),
            "dyes": f"{r.get('dye_set') or '—'}  ({r.get('n_dyes') or 0} dyes)",
            "injection": f"Run {epvt}  ·  Inj {invt} / {insc}",
            "oven": f"{tmpr}  ·  {off_cnt:,} off-scale scan(s)",
        }
        for key, title in self._summary_keys:
            self._summary_key_lbls[key].setText(f"<span style='color:{muted};'>{title}</span>")
            self._summary_vals[key].setText(f"<b>{vals[key]}</b>")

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
        vl.addWidget(self.tag_table, 1)

        self.err_lbl = QLabel()
        self.err_lbl.setWordWrap(True)
        self.err_lbl.setVisible(False)
        vl.addWidget(self.err_lbl)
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
        filtered = [row for row in self._all_tags if any(q in str(field).lower() for field in row)]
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
        self.raw_dye_container = QWidget()
        self.raw_dye_lay = QHBoxLayout(self.raw_dye_container)
        self.raw_dye_lay.setContentsMargins(0, 0, 0, 0)
        self.raw_dye_lay.setSpacing(4)
        bar.addWidget(self.raw_dye_container)
        self.raw_dye_btns: List[QToolButton] = []

        self.chk_show_baseline = QCheckBox("Overlay baseline-subtracted trace (dashed)")
        self.chk_show_baseline.setToolTip(
            "Compare the raw fluorescence trace directly against rolling-minimum baseline-subtracted signal"
        )
        self.chk_show_baseline.toggled.connect(self._draw_raw_traces)
        bar.addSpacing(12)
        bar.addWidget(self.chk_show_baseline)
        bar.addStretch()
        vl.addLayout(bar)

        tok = active_theme_tokens()
        self.raw_glw = pg.GraphicsLayoutWidget()
        self.raw_glw.setBackground(str(tok["plot_bg"]))
        self.raw_plot = self.raw_glw.addPlot(row=0, col=0)
        style_clean_plot(self.raw_plot, bottom_label="Scan Number", left_label="Raw Fluorescence (RFU)", left_width=64)
        vl.addWidget(self.raw_glw, 1)
        return w

    def _rebuild_raw_dye_buttons(self):
        # Remember user's dye toggle preferences across sample switches
        for d, btn in enumerate(self.raw_dye_btns):
            self._checked_dyes[d] = btn.isChecked()
        while self.raw_dye_lay.count():
            item = self.raw_dye_lay.takeAt(0)
            if item.widget() is not None:
                item.widget().deleteLater()
        self.raw_dye_btns.clear()

        n_dyes = self.raw_traces.shape[0] if self.raw_traces is not None else 0
        tok = active_theme_tokens()
        for d in range(n_dyes):
            b = QToolButton()
            b.setText(DYE_COLOURS[d][0].upper() if d < len(DYE_COLOURS) else str(d + 1))
            b.setCheckable(True)
            b.setChecked(self._checked_dyes.get(d, True))
            col = theme_dye_hex(d)
            b.setStyleSheet(
                f"QToolButton {{ color:#FFFFFF; background-color:{col}; font-weight:700; "
                f"min-width:22px; padding:3px 5px; border-radius:4px; border:1px solid {col}; }}"
                f"QToolButton:!checked {{ background-color:{tok['bg_tab_idle']}; color:{tok['text_muted']}; "
                f"border:1px solid {tok['border_strong']}; }}"
            )
            b.setToolTip(f"Toggle raw {DYE_COLOURS[d] if d < len(DYE_COLOURS) else d + 1} trace")
            b.toggled.connect(self._draw_raw_traces)
            self.raw_dye_lay.addWidget(b)
            self.raw_dye_btns.append(b)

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
        self.raw_plot.autoRange()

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
        vl.addWidget(self.ept_glw, 1)
        return w

    def _rebuild_ept_plots(self):
        self.ept_glw.clear()
        self.ept_plots.clear()
        tok = active_theme_tokens()
        self.ept_glw.setBackground(str(tok["plot_bg"]))

        if not self.ept:
            p0 = self.ept_glw.addPlot(row=0, col=0)
            p0.hideAxis("left")
            p0.hideAxis("bottom")
            p0.addItem(
                pg.TextItem(
                    self.err_msg or "No EPT telemetry channels (DATA5–DATA8) recorded in this file.",
                    color=str(tok["text_muted"]),
                )
            )
            return

        palette = ["#3B82F6", "#22C55E", "#F59E0B", "#EF4444"] if tok.get("dark") else ["#0066CC", "#248A3D", "#D97706", "#C9342B"]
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
