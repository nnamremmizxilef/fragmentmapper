"""ggpubr-styled electropherogram viewer and interactive manual allele editor ('Samples Plot')."""
from __future__ import annotations

import copy
import json
from collections import OrderedDict
from typing import Dict, List, Optional

import numpy as np
import pyqtgraph as pg
import pyqtgraph.exporters
from PySide6.QtCore import QRectF, Qt, Signal
from PySide6.QtGui import QAction, QColor, QKeySequence, QPen, QUndoCommand, QUndoStack
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFileDialog,
    QInputDialog,
    QLabel,
    QListWidget,
    QListWidgetItem,
    QMainWindow,
    QMenu,
    QMessageBox,
    QSplitter,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ..core.analysis import AlleleCall, MarkerCall
from ..core.archive import Archive
from ..core.panels import DYE_COLOURS, DYE_HEX, Marker, Panel
from ..core.project import ProjectAnalyser, std_channel
from .common import app_icon, dye_qcolor, icon
from .theme import plot_font, style_pubr_plot

LABEL_MODES = ["Allele", "Allele + size", "Allele + size + height"]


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
        self.win, self.sid, self.panel = win, sid, panel
        self.old, self.new, self.action = copy.deepcopy(old), copy.deepcopy(new), text

    def redo(self):
        self.win.ar.edit_call(self.win.pid, self.sid, self.panel, copy.deepcopy(self.new), self.action)
        self.win.call_edited(self.sid)

    def undo(self):
        self.win.ar.restore_call(
            self.win.pid, self.sid, self.panel, copy.deepcopy(self.old), self.new.marker, "undo " + self.action
        )
        self.win.call_edited(self.sid)


# ------------------------------------------------------- graphics items
class BinsItem(pg.GraphicsObject):
    """ggpubr-styled subtle allele bin columns and facet-strip marker range bars."""

    def __init__(self, bins, markers):
        super().__init__()
        self.bins = bins          # list of (x0, x1, virtual)
        self.markers = markers    # list of (x0, x1, colour, rank)
        self._rect = QRectF()

    def viewRangeChanged(self):
        vb = self.getViewBox()
        if vb is None or not hasattr(vb, "viewRange"):
            return
        (x0, x1), (y0, y1) = vb.viewRange()
        self.prepareGeometryChange()
        self._rect = QRectF(x0, y0, x1 - x0, y1 - y0)
        self.update()

    def boundingRect(self):
        return self._rect

    def paint(self, p, *args):
        r = self._rect
        if r.isNull():
            return
        # Soft vertical allele bin bands
        bin_edge = QPen(QColor(148, 163, 184, 90), 0)
        for x0, x1, virtual in self.bins:
            p.setPen(Qt.NoPen if virtual else bin_edge)
            p.setBrush(QColor(203, 213, 225, 42 if virtual else 85))
            p.drawRect(QRectF(x0, r.top(), x1 - x0, r.height()))

        # ggpubr facet-like marker range header strips at the top of the plot
        top = r.top() + r.height()
        hh = 0.065 * r.height()
        for x0, x1, col, rank in self.markers:
            y_bar = top - (rank + 1) * hh
            fill = QColor(col)
            fill.setAlpha(32)
            p.setPen(Qt.NoPen)
            p.setBrush(fill)
            p.drawRect(QRectF(x0, y_bar, x1 - x0, hh * 0.88))
            # Crisp top dye accent rule
            accent = QColor(col)
            accent.setAlpha(210)
            p.setPen(QPen(accent, 0))
            p.drawLine(QRectF(x0, y_bar + hh * 0.88, x1 - x0, 0).topLeft(), QRectF(x0, y_bar + hh * 0.88, x1 - x0, 0).topRight())


class Pane:
    """One sample trace panel in the plot window."""

    def __init__(self, row: dict):
        self.row = row
        self.sid = row["sample_id"]
        self.plot: Optional[pg.PlotItem] = None
        self.ana = None
        self.calls: Dict[str, MarkerCall] = {}
        self.labels: List = []
        self.curves = []


class PlotWindow(QMainWindow):
    callsChanged = Signal(int)
    openSizeMatch = Signal(list)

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
        self.rows = rows
        self.undo = undo
        self.page = 0
        self.cache: "OrderedDict[int, object]" = OrderedDict()
        self.panes: List[Pane] = []
        self.selected = None
        self.an.reload_library()
        self.setWindowTitle(f"Samples Plot — {len(rows)} sample(s)")
        self.setWindowIcon(app_icon())
        self.resize(1360, 880)
        self._build_ui()
        if marker:
            self.marker_cb.setCurrentText(marker)
        self.show_page(0)
        if marker:
            self.zoom_marker(marker)

    # ------------------------------------------------------------- ui
    def _build_ui(self):
        tb = QToolBar("Plot")
        tb.setMovable(False)
        self.addToolBar(tb)

        lbl_dye = QLabel("Channels:")
        lbl_dye.setStyleSheet("color:#475569; font-weight:600; padding-right:2px;")
        tb.addWidget(lbl_dye)

        self.dye_btns = []
        n_dyes = max((r.get("n_dyes") or 5) for r in self.rows) if self.rows else 5
        for i in range(n_dyes):
            b = QToolButton()
            b.setText(DYE_COLOURS[i][0].upper())
            b.setCheckable(True)
            b.setChecked(i != self._std_dye_index(n_dyes))
            b.setToolTip(f"Toggle {DYE_COLOURS[i]} channel")
            col = DYE_HEX[DYE_COLOURS[i]]
            b.setStyleSheet(
                f"QToolButton {{ color: #FFFFFF; background-color: {col}; font-weight: 700; "
                f"min-width: 24px; padding: 4px 6px; border-radius: 6px; border: 1px solid {col}; }}"
                f"QToolButton:!checked {{ background-color: #F1F5F9; color: #94A3B8; border: 1px solid #CBD5E1; }}"
            )
            b.toggled.connect(lambda _=None: self.redraw_curves())
            tb.addWidget(b)
            self.dye_btns.append(b)

        tb.addSeparator()
        tb.addWidget(QLabel("Panes:"))
        self.pp_cb = QComboBox()
        self.pp_cb.addItems(["1", "2", "4", "8", "16"])
        self.pp_cb.setCurrentText("4" if len(self.rows) > 1 else "1")
        self.pp_cb.currentTextChanged.connect(lambda _: self.show_page(0))
        tb.addWidget(self.pp_cb)

        tb.addWidget(QLabel("Marker:"))
        self.marker_cb = QComboBox()
        self.marker_cb.addItem("(Full Range)")
        names = []
        for r in self.rows:
            p = self.an._panels.get(r.get("panel") or "")
            if p:
                names += [m.name for m in p.markers if m.name not in names]
        self.marker_cb.addItems(names)
        self.marker_cb.currentTextChanged.connect(self.zoom_marker)
        tb.addWidget(self.marker_cb)

        tb.addWidget(QLabel("Axis:"))
        self.units_cb = QComboBox()
        self.units_cb.addItems(["Size (bp)", "Scans"])
        self.units_cb.currentTextChanged.connect(lambda _: self.show_page(self.page))
        tb.addWidget(self.units_cb)

        self.bins_chk = QCheckBox("Bins")
        self.bins_chk.setChecked(True)
        self.bins_chk.toggled.connect(lambda _: self.show_page(self.page))
        tb.addWidget(self.bins_chk)

        tb.addWidget(QLabel("Labels:"))
        self.label_cb = QComboBox()
        self.label_cb.addItems(LABEL_MODES)
        self.label_cb.currentIndexChanged.connect(lambda _: [self.draw_labels(p) for p in self.panes])
        tb.addWidget(self.label_cb)

        tb.addSeparator()
        for text, key, fn in (
            ("◀ Prev", QKeySequence.MoveToPreviousPage, lambda: self.show_page(self.page - 1)),
            ("Next ▶", QKeySequence.MoveToNextPage, lambda: self.show_page(self.page + 1)),
        ):
            a = QAction(text, self)
            a.setShortcut(key)
            a.triggered.connect(fn)
            tb.addAction(a)

        a_full = QAction("Full Range", self)
        a_full.setShortcut("Ctrl+0")
        a_full.triggered.connect(lambda: self.marker_cb.setCurrentIndex(0))
        tb.addAction(a_full)

        for text, key, step in (("Prev Marker", Qt.Key_Left, -1), ("Next Marker", Qt.Key_Right, 1)):
            a = QAction(text, self)
            a.setShortcut(QKeySequence(key))
            a.triggered.connect(lambda _=None, s=step: self.step_marker(s))
            self.addAction(a)

        ua, ra = self.undo.createUndoAction(self, "Undo"), self.undo.createRedoAction(self, "Redo")
        ua.setShortcut(QKeySequence.Undo)
        ra.setShortcut(QKeySequence.Redo)
        tb.addAction(ua)
        tb.addAction(ra)

        tb.addSeparator()
        a_exp = QAction(icon("export"), "Export Figure...", self)
        a_exp.setToolTip("Export publication-quality PNG or SVG electropherogram figure")
        a_exp.triggered.connect(self.export_figure)
        tb.addAction(a_exp)

        d = QAction("Delete Allele", self)
        d.setShortcuts([QKeySequence.Delete, QKeySequence(Qt.Key_Backspace)])
        d.triggered.connect(self.delete_selected)
        self.addAction(d)

        split = QSplitter(Qt.Horizontal)
        sidebar = QWidget()
        sidebar.setObjectName("SidebarPanel")
        sidebar.setMinimumWidth(210)
        sidebar.setMaximumWidth(265)
        sl = QVBoxLayout(sidebar)
        sl.setContentsMargins(10, 10, 10, 10)
        hdr = QLabel("SAMPLES IN PLOT")
        hdr.setObjectName("SidebarTitle")
        sl.addWidget(hdr)
        self.list = QListWidget()
        self.list.setObjectName("SidebarList")
        for i, r in enumerate(self.rows):
            sub = f"  ·  {r['sample_name']}" if r.get("sample_name") else ""
            it = QListWidgetItem(f"{r['file_name']}{sub}")
            it.setData(Qt.UserRole, i)
            self.list.addItem(it)
        self.list.itemDoubleClicked.connect(self._jump)
        sl.addWidget(self.list, 1)

        self.glw = pg.GraphicsLayoutWidget()
        self.glw.setBackground("#FFFFFF")
        self.glw.ci.layout.setSpacing(6)
        self.glw.ci.layout.setContentsMargins(10, 10, 14, 10)
        self.glw.scene().sigMouseClicked.connect(self._clicked)
        self.glw.scene().sigMouseMoved.connect(self._moved)

        split.addWidget(sidebar)
        split.addWidget(self.glw)
        split.setStretchFactor(1, 1)
        self.setCentralWidget(split)
        self.status = self.statusBar()
        self.status.showMessage("Tip: Drag a rectangle to zoom · ←/→ steps through markers · Right-click any peak to edit calls.")

    def export_figure(self):
        path, flt = QFileDialog.getSaveFileName(
            self,
            "Export Publication Figure",
            "electropherogram.png",
            "High-Resolution PNG (*.png);;Scalable Vector Graphics (*.svg)",
        )
        if not path:
            return
        try:
            if path.lower().endswith(".svg") or "svg" in flt.lower():
                if not path.lower().endswith(".svg"):
                    path += ".svg"
                exp = pg.exporters.SVGExporter(self.glw.scene())
                exp.export(path)
            else:
                if not path.lower().endswith(".png"):
                    path += ".png"
                exp = pg.exporters.ImageExporter(self.glw.scene())
                exp.parameters()["width"] = 2400
                exp.export(path)
            self.status.showMessage(f"Saved figure to {path}", 8000)
        except Exception as e:
            QMessageBox.warning(self, "Export Failed", str(e))

    def _std_dye_index(self, n_dyes: int) -> int:
        stds = self.an._stds or {}
        for r in self.rows:
            st = stds.get(r.get("size_standard") or "")
            if st:
                return std_channel(st["dye"], n_dyes)
        return n_dyes - 1 if n_dyes >= 5 else -1

    def visible_dyes(self) -> List[int]:
        return [i for i, b in enumerate(self.dye_btns) if b.isChecked()]

    def per_page(self) -> int:
        return int(self.pp_cb.currentText())

    def bp_mode(self) -> bool:
        return self.units_cb.currentIndex() == 0

    # ------------------------------------------------------------- data
    def analysis(self, row):
        sid = row["sample_id"]
        if sid in self.cache:
            self.cache.move_to_end(sid)
            return self.cache[sid]
        ana = self.an.analyse(self.pid, row, reuse_sizing=True, persist=False)
        self.cache[sid] = ana
        while len(self.cache) > 64:
            self.cache.popitem(last=False)
        return ana

    def load_calls(self, pane: Pane):
        pane.calls = {}
        for r in self.ar.con.execute(
            "SELECT marker, call_json FROM calls WHERE project_id=? AND sample_id=?",
            (self.pid, pane.sid),
        ):
            pane.calls[r[0]] = MarkerCall.from_dict(json.loads(r[1]))

    def panel(self, pane: Pane) -> Optional[Panel]:
        return self.an._panels.get(pane.row.get("panel") or "")

    # -------------------------------------------------------- drawing
    def show_page(self, page: int):
        n = self.per_page()
        n_pages = max(1, (len(self.rows) + n - 1) // n)
        page = max(0, min(page, n_pages - 1))
        self.page = page
        xr = None
        if self.panes and self.panes[0].plot is not None:
            xr = self.panes[0].plot.vb.viewRange()[0]
        self.glw.clear()
        self.panes = []
        self.selected = None
        first = None
        page_rows = self.rows[page * n : (page + 1) * n]
        for i, row in enumerate(page_rows):
            pane = Pane(row)
            pane.ana = self.analysis(row)
            self.load_calls(pane)
            plt = self.glw.addPlot(row=i, col=0)
            plt.setMenuEnabled(False)
            is_last = i == len(page_rows) - 1
            bp = self.bp_mode() and (pane.ana is not None and pane.ana.sizing.ok)
            style_pubr_plot(
                plt,
                bottom_label=("Fragment Size (bp)" if bp else "Scan") if is_last else "",
                left_label="RFU",
                left_width=58,
            )

            sname = f"  ·  <span style='color:#475569;'>{row['sample_name']}</span>" if row.get("sample_name") else ""
            title = f"<span style='color:#0F172A; font-weight:700;'>{row['file_name']}</span>{sname}"
            if pane.ana is not None and not pane.ana.sizing.ok:
                title += "   <span style='color:#DC2626; font-weight:600;'>(Sizing failed — open Size Match Editor)</span>"
            elif pane.ana is not None:
                sq_col = "#15803D" if pane.ana.sizing.sq >= 0.75 else "#D97706"
                title += f"   <span style='color:{sq_col}; font-weight:600;'>SQ {pane.ana.sizing.sq:.2f}</span>"
            plt.setTitle(title, size="9.5pt", justify="left")
            plt.vb.setMouseMode(pg.ViewBox.RectMode)
            if first is None:
                first = plt
            else:
                plt.setXLink(first)
            pane.plot = plt
            self.panes.append(pane)
            self.draw_pane(pane)
            plt.vb.sigXRangeChanged.connect(lambda _vb, _r, pn=pane: self._fit_y_with_headroom(pn))

        self.setWindowTitle(f"Samples Plot — Page {page + 1}/{n_pages} ({len(self.rows)} samples)")
        for k in range(self.list.count()):
            self.list.item(k).setSelected(page * n <= k < (page + 1) * n)
        if xr is not None and first is not None and self.marker_cb.currentIndex() > 0:
            first.setXRange(*xr, padding=0)
        elif self.marker_cb.currentIndex() > 0:
            self.zoom_marker(self.marker_cb.currentText())
        for pn in self.panes:
            self._fit_y_with_headroom(pn)

    def _fit_y_with_headroom(self, pane: Pane):
        """Scale Y axis to visible peaks with 32% top headroom for allele callout pills and marker strips."""
        if pane.plot is None or pane.ana is None:
            return
        x = self._xdata(pane)
        if x is None:
            return
        (x0, x1), _ = pane.plot.vb.viewRange()
        vis = self.visible_dyes()
        mask = np.isfinite(x) & (x >= x0) & (x <= x1)
        ymax = 0.0
        if np.any(mask):
            for d in vis:
                if d < pane.ana.signal.shape[0]:
                    ymax = max(ymax, float(np.max(pane.ana.signal[d][mask])))
        if ymax <= 0:
            ymax = 200.0
        pane.plot.vb.setYRange(-0.04 * ymax, 1.34 * ymax, padding=0)
        self._place_marker_names(pane)

    def _xdata(self, pane: Pane):
        ana = pane.ana
        if ana is None:
            return None
        if self.bp_mode() and ana.sizing.ok:
            return ana.sizes
        return np.arange(ana.signal.shape[1], dtype=float)

    def draw_pane(self, pane: Pane):
        plt = pane.plot
        for c in pane.curves:
            plt.removeItem(c)
        pane.curves = []
        ana = pane.ana
        if ana is None:
            plt.addItem(pg.TextItem("Size standard / method not set for this sample", color="#DC2626"))
            return
        bp = self.bp_mode() and ana.sizing.ok
        p = self.panel(pane)
        if p and bp and self.bins_chk.isChecked():
            vis = self.visible_dyes()
            bins, mk = [], []
            for m in p.markers:
                if m.dye_index not in vis:
                    continue
                mk.append((m.min_bp, m.max_bp, DYE_HEX.get(m.dye, "#64748B"), vis.index(m.dye_index)))
                bins += [(b.size - b.left, b.size + b.right, b.virtual) for b in m.bins]
            bi = BinsItem(bins, mk)
            plt.addItem(bi, ignoreBounds=True)
            pane.curves.append(bi)
            mfont = plot_font(8.0, bold=True)
            for m in p.markers:
                if m.dye_index in vis:
                    t = pg.TextItem(m.name, color=DYE_HEX.get(m.dye, "#334155"), anchor=(0.5, 0.08))
                    t.setFont(mfont)
                    plt.addItem(t, ignoreBounds=True)
                    pane.curves.append(t)
                    t._marker_x = (m.min_bp + m.max_bp) / 2
                    t._marker_w = m.max_bp - m.min_bp
                    t._rank = vis.index(m.dye_index)
            plt.vb.sigRangeChanged.connect(lambda *a, pane=pane: self._place_marker_names(pane))
            plt.vb.sigResized.connect(lambda *a, pane=pane: self._place_marker_names(pane))
            self._place_marker_names(pane)
        self.redraw_curves(pane)
        self.draw_labels(pane)

    def _place_marker_names(self, pane: Pane):
        if pane.plot is None:
            return
        (_, _), (y0, y1) = pane.plot.vb.viewRange()
        ppx = self._px_per_x(pane)
        for it in pane.curves:
            if isinstance(it, pg.TextItem) and hasattr(it, "_marker_x"):
                it.setPos(it._marker_x, y1 - it._rank * 0.065 * (y1 - y0))
                it.setVisible(it._marker_w * ppx >= 8.5 * len(it.textItem.toPlainText()))

    def redraw_curves(self, pane: Optional[Pane] = None):
        panes = [pane] if pane else self.panes
        vis = self.visible_dyes()
        for pn in panes:
            if pn.ana is None:
                continue
            for c in [c for c in pn.curves if isinstance(c, pg.PlotDataItem)]:
                pn.plot.removeItem(c)
                pn.curves.remove(c)
            x = self._xdata(pn)
            ok = np.isfinite(x)
            for d in vis:
                if d >= pn.ana.signal.shape[0]:
                    continue
                col = dye_qcolor(d)
                c = pg.PlotDataItem(
                    np.asarray(x[ok], dtype=np.float64),
                    np.asarray(pn.ana.signal[d][ok], dtype=np.float64),
                    pen=pg.mkPen(col, width=1.4),
                )
                pn.plot.addItem(c)
                c.setDownsampling(auto=True, method="peak")
                c.setClipToView(True)
                pn.curves.append(c)
            self._fit_y_with_headroom(pn)
            if not pane:
                self.draw_labels(pn)

    def draw_labels(self, pane: Pane):
        for t, *_ in pane.labels:
            pane.plot.removeItem(t)
        pane.labels = []
        if pane.ana is None:
            return
        vis = self.visible_dyes()
        bp = self.bp_mode() and pane.ana.sizing.ok
        mode = self.label_cb.currentIndex()
        for mname, c in pane.calls.items():
            dye_i = DYE_COLOURS.index(c.dye) if c.dye in DYE_COLOURS else 0
            if dye_i not in vis:
                continue
            dcol = DYE_HEX.get(c.dye, "#334155")
            for k, a in enumerate(c.alleles):
                head = f"<b>{a.allele}</b>"
                sub = ""
                if mode >= 1:
                    sub += f"<br><span style='color:#475569;font-size:7.5pt;'>{a.size:.2f} bp</span>"
                if mode >= 2:
                    sub += f"<br><span style='color:#64748B;font-size:7.5pt;'>{a.height:.0f} RFU</span>"
                sel = (
                    self.selected
                    and self.selected[0] is pane
                    and self.selected[1] == mname
                    and self.selected[2] == k
                )
                bg = "#FEF08A" if sel else ("#DBEAFE" if a.edited or c.edited else "#FFFFFF")
                fg = "#DC2626" if a.allele == "?" else "#0F172A"
                bdr = "#CA8A04" if sel else dcol
                html = (
                    f"<div style='background-color:{bg}; color:{fg}; border:1px solid {bdr}; "
                    f"padding:1px 4px; font-size:8.5pt; text-align:center;'>{head}{sub}</div>"
                )
                t = pg.TextItem(html=html, anchor=(0.5, 1.05))
                x = a.size if bp else a.scan
                t.setPos(x, a.height)
                pane.plot.addItem(t, ignoreBounds=True)
                pane.labels.append((t, mname, k, x))

    # ------------------------------------------------------ navigation
    def zoom_marker(self, name: str):
        if not self.panes:
            return
        if self.marker_cb.currentIndex() <= 0 or not self.bp_mode():
            # Restore default non-ladder channels when returning to Full Range
            n_dyes = len(self.dye_btns)
            std_idx = self._std_dye_index(n_dyes)
            for i, b in enumerate(self.dye_btns):
                b.blockSignals(True)
                b.setChecked(i != std_idx)
                b.blockSignals(False)
            self.show_page(self.page)
            for pn in self.panes:
                if pn.ana is not None:
                    x = self._xdata(pn)
                    ok = np.isfinite(x)
                    if ok.any():
                        pn.plot.setXRange(x[ok][0], x[ok][-1], padding=0.01)
                        break
            return
        for pn in self.panes:
            p = self.panel(pn)
            m = p.marker(name) if p else None
            if m:
                for i, b in enumerate(self.dye_btns):
                    b.blockSignals(True)
                    b.setChecked(i == m.dye_index)
                    b.blockSignals(False)
                self.show_page(self.page)
                self.panes[0].plot.setXRange(m.min_bp - 2.5, m.max_bp + 2.5, padding=0)
                break

    def step_marker(self, step: int):
        n = self.marker_cb.count()
        i = self.marker_cb.currentIndex() + step
        if 1 <= i < n:
            self.marker_cb.setCurrentIndex(i)

    def _jump(self, item):
        self.show_page(item.data(Qt.UserRole) // self.per_page())

    # ---------------------------------------------------------- picking
    def _pane_at(self, scene_pos):
        for pn in self.panes:
            if pn.plot is not None and pn.plot.vb.sceneBoundingRect().contains(scene_pos):
                return pn
        return None

    def _px_per_x(self, pane):
        vb = pane.plot.vb
        (x0, x1), _ = vb.viewRange()
        return vb.width() / max(x1 - x0, 1e-9)

    def _nearest_label(self, pane, x, tol_px=9):
        best, bd = None, tol_px / self._px_per_x(pane)
        for _t, m, k, lx in pane.labels:
            if abs(lx - x) <= bd:
                best, bd = (m, k), abs(lx - x)
        return best

    def _nearest_peak(self, pane, x, y, tol_px=7):
        ana = pane.ana
        bp = self.bp_mode() and ana.sizing.ok
        best, bd = None, tol_px / self._px_per_x(pane)
        for d in self.visible_dyes():
            if d >= len(ana.peaks):
                continue
            px = ana.peak_sizes[d] if bp else ana.peaks[d].scan.astype(float)
            if len(px) == 0:
                continue
            j = np.nanargmin(np.abs(px - x)) if np.isfinite(px).any() else None
            if j is not None and abs(px[j] - x) <= bd:
                best, bd = (d, j), abs(px[j] - x)
        return best

    def _moved(self, pos):
        pn = self._pane_at(pos)
        if pn is None or pn.ana is None:
            return
        v = pn.plot.vb.mapSceneToView(pos)
        hit = self._nearest_peak(pn, v.x(), v.y())
        unit = "bp" if self.bp_mode() else "scan"
        msg = f"{pn.row['file_name']}   ·   x = {v.x():.2f} {unit}"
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
        hit = self._nearest_peak(pn, v.x(), v.y())
        if hit and not lab:
            d, j = hit
            size = pn.ana.peak_sizes[d][j]
            menu.addSection(f"Peak {DYE_COLOURS[d]} · {size:.2f} bp · {pn.ana.peaks[d].height[j]:.0f} RFU")
            menu.addAction("Add Allele Call", lambda: self.add_allele(pn, d, j))
        mk = self._marker_at(pn, v.x())
        if mk:
            menu.addSection(f"Marker {mk.name}")
            menu.addAction("Clear Calls (No Call)", lambda: self.clear_marker(pn, mk.name))
            menu.addAction("Restore Automatic Call", lambda: self.restore_auto(pn, mk.name))
            menu.addAction("Add/Edit Comment...", lambda: self.comment(pn, mk.name))
            menu.addAction(f"Zoom to {mk.name}", lambda: self.marker_cb.setCurrentText(mk.name))
        menu.addSeparator()
        menu.addAction("Open Size Match Editor...", lambda: self.openSizeMatch.emit([pn.sid]))
        menu.addAction("Export Figure (PNG / SVG)...", self.export_figure)
        menu.addAction("Full Range View", lambda: self.marker_cb.setCurrentIndex(0))
        menu.exec(screen_pos.toPoint())

    def _marker_at(self, pn: Pane, x) -> Optional[Marker]:
        p = self.panel(pn)
        if not p or not self.bp_mode():
            return None
        vis = self.visible_dyes()
        cands = [m for m in p.markers if m.min_bp <= x <= m.max_bp and m.dye_index in vis]
        return cands[0] if cands else None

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
        self.show_page(self.page)
