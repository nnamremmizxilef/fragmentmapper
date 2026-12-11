"""Panel Manager and library editors: visual multiplex map, regular bin generator, standards, and methods."""
from __future__ import annotations

import json
import os
from typing import Optional

from PySide6.QtCore import QRectF, QSize, Qt, QTimer, Signal
from PySide6.QtGui import QColor, QFont, QPainter, QPen
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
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
    QListWidget,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QSpinBox,
    QSplitter,
    QStyledItemDelegate,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..core.analysis import CALLING_MODES, AnalysisMethod, auto_bins, generate_aflp_panel
from ..core.archive import Archive
from ..core.panels import (
    DYE_COLOURS,
    DYE_HEX,
    Bin,
    Marker,
    Panel,
    attach_bins,
    read_bins,
    read_panels,
    write_bins,
    write_panels,
)
from ..core.peaks import BASELINE_METHODS, CROSSTALK_MODES
from ..core.project import ProjectAnalyser
from ..core.sizing import SIZING_METHODS
from .common import app_icon, dye_qcolor
from .theme import (
    FlowLayout,
    active_theme_tokens,
    clamp_window_to_screen,
    configure_resizable_window,
    theme_dye_hex,
)

MARKER_COLS = ["Marker", "Dye", "Min (bp)", "Max (bp)", "Repeat", "Stutter", "Controls"]
BIN_COLS = ["Allele", "Size (bp)", "Left (-bp)", "Right (+bp)", "Virtual"]


class _DyeDelegate(QStyledItemDelegate):
    def createEditor(self, parent, _option, _index):
        cb = QComboBox(parent)
        cb.addItems(DYE_COLOURS)
        return cb

    def setEditorData(self, editor, index):
        editor.setCurrentText(index.data(Qt.EditRole) or "blue")

    def setModelData(self, editor, model, index):
        model.setData(index, editor.currentText(), Qt.EditRole)


class _CompactTableWidget(QTableWidget):
    """QTableWidget with a modest vertical sizeHint so docked Panel Manager fits without unnecessary scrolling."""

    def __init__(self, rows: int, cols: int, pref_h: int = 104, parent=None):
        super().__init__(rows, cols, parent)
        self._pref_h = int(pref_h)

    def sizeHint(self) -> QSize:
        sh = super().sizeHint()
        return QSize(sh.width(), self._pref_h)


class PanelVisualMap(QWidget):
    """Visual multiplex layout bar showing marker bp ranges per dye channel and highlighting overlaps."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.panel: Optional[Panel] = None
        self.setFixedHeight(96)

    def set_panel(self, panel: Optional[Panel]):
        self.panel = panel
        self.update()

    def paintEvent(self, _ev):
        tok = active_theme_tokens()
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        w, h = self.width(), self.height()
        p.fillRect(0, 0, w, h, QColor(str(tok["bg_surface"])))
        p.setPen(QPen(QColor(str(tok["border"])), 1))
        p.drawRoundedRect(QRectF(0.5, 0.5, w - 1, h - 1), 5, 5)

        if not self.panel or not self.panel.markers:
            p.setPen(QColor(str(tok["text_muted"])))
            p.drawText(QRectF(0, 0, w, h), Qt.AlignCenter, "Select or create a panel to preview multiplex marker layout")
            p.end()
            return

        dyes_used = []
        for d in DYE_COLOURS:
            if any(m.dye == d for m in self.panel.markers):
                dyes_used.append(d)
        if not dyes_used:
            dyes_used = ["blue"]

        lo_bp = max(0.0, min(m.min_bp for m in self.panel.markers) - 15.0)
        hi_bp = max(lo_bp + 50.0, max(m.max_bp for m in self.panel.markers) + 15.0)

        left_pad, right_pad, top_pad, bot_pad = 64.0, 16.0, 10.0, 20.0
        usable_w = max(40.0, w - left_pad - right_pad)
        usable_h = max(20.0, h - top_pad - bot_pad)
        row_h = usable_h / len(dyes_used)

        def x_of(bp):
            return left_pad + (bp - lo_bp) / (hi_bp - lo_bp) * usable_w

        # Axis ticks
        f_small = QFont()
        f_small.setPointSizeF(8.0)
        p.setFont(f_small)
        step = 50 if (hi_bp - lo_bp) <= 400 else 100
        tick_bp = int(lo_bp // step) * step
        while tick_bp <= hi_bp:
            if tick_bp >= lo_bp:
                tx = x_of(tick_bp)
                p.setPen(QPen(QColor(str(tok["border_subtle"])), 1))
                p.drawLine(int(tx), int(top_pad), int(tx), int(h - bot_pad))
                p.setPen(QColor(str(tok["text_muted"])))
                p.drawText(QRectF(tx - 24, h - bot_pad + 2, 48, 16), Qt.AlignCenter, f"{tick_bp}")
            tick_bp += step

        # Dye lanes & marker blocks (flag same-dye overlaps in red)
        f_lbl = QFont()
        f_lbl.setPointSizeF(8.0)
        f_lbl.setBold(True)
        p.setFont(f_lbl)

        for r_idx, dye in enumerate(dyes_used):
            yc = top_pad + r_idx * row_h
            d_hex = theme_dye_hex(dye)
            col = QColor(d_hex)
            p.setPen(col)
            p.drawText(QRectF(8, yc, left_pad - 12, row_h), Qt.AlignRight | Qt.AlignVCenter, dye.capitalize())

            lane_markers = [m for m in self.panel.markers if m.dye == dye]
            for m in lane_markers:
                overlaps = any(
                    o is not m and not (o.max_bp < m.min_bp or o.min_bp > m.max_bp) for o in lane_markers
                )
                x0, x1 = x_of(m.min_bp), x_of(m.max_bp)
                bw = max(6.0, x1 - x0)
                rect = QRectF(x0, yc + 2, bw, max(10.0, row_h - 4))
                fill = QColor("#C9342B" if overlaps else d_hex)
                fill.setAlpha(55 if not overlaps else 85)
                p.setBrush(fill)
                p.setPen(QPen(QColor("#C9342B") if overlaps else col, 1.2))
                p.drawRoundedRect(rect, 3, 3)
                p.setPen(QColor(str(tok["text"])))
                if bw >= 34:
                    p.drawText(rect, Qt.AlignCenter, m.name)
        p.end()


class PanelManager(QWidget):
    changed = Signal()

    def __init__(self, archive: Archive, project_id_fn=None, parent=None):
        super().__init__(parent)
        self.ar = archive
        self.project_id_fn = project_id_fn
        self.panels = self.ar.panels()
        self.cur: Optional[Panel] = None

        lay = QVBoxLayout(self)
        lay.setContentsMargins(10, 10, 10, 10)
        lay.setSpacing(8)

        bl = FlowLayout(h_spacing=6, v_spacing=4)
        b_imp = QPushButton("Import...")
        b_imp.setObjectName("PrimaryButton")
        b_imp.setToolTip("Import Panels and Allele Bins from tab-delimited .txt files")
        b_imp.clicked.connect(self.import_kit)
        bl.addWidget(b_imp)

        for text, tip, fn in (
            ("Export...", "Export the selected kit's panels and allele bins to tab-delimited .txt files", self.export_kit),
            ("New Panel", "Create a new empty multiplex marker panel", self.new_panel),
            ("AFLP Panel...", "Automatically generate a dominant/AFLP panel and bin set from all calibrated peaks across the open project", self.generate_aflp_panel_dialog),
            ("Duplicate", "Make an editable copy of the currently selected panel", self.duplicate_panel),
            ("Delete", "Delete the currently selected panel from the archive library", self.delete_panel),
        ):
            b = QPushButton(text)
            b.setToolTip(tip)
            b.clicked.connect(fn)
            bl.addWidget(b)
        lay.addLayout(bl)

        self.vmap = PanelVisualMap()
        lay.addWidget(self.vmap)

        split = QSplitter(Qt.Horizontal)
        split.setChildrenCollapsible(False)
        split.setHandleWidth(6)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(["Kit / Panel"])
        self.tree.setMinimumWidth(135)
        self.tree.setMaximumWidth(420)
        self.tree.currentItemChanged.connect(self._select_panel)
        split.addWidget(self.tree)

        right_scroll = QScrollArea()
        right_scroll.setWidgetResizable(True)
        right_scroll.setFrameShape(QFrame.NoFrame)
        right_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(10, 0, 2, 0)
        rl.setSpacing(6)
        mk_hdr = QLabel("<b>Markers</b> <span style='color:#6E6E73;'>(double-click any cell to edit)</span>")
        mk_hdr.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        rl.addWidget(mk_hdr)

        self.mt = _CompactTableWidget(0, len(MARKER_COLS), pref_h=102)
        self.mt.setMinimumHeight(80)
        self.mt.setAlternatingRowColors(True)
        self.mt.verticalHeader().setDefaultSectionSize(25)
        self.mt.verticalHeader().setVisible(False)
        self.mt.setHorizontalHeaderLabels(MARKER_COLS)
        self.mt.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.mt.horizontalHeader().setStretchLastSection(True)
        for ci, cw in enumerate((115, 68, 86, 88, 72, 74, 90)):
            self.mt.setColumnWidth(ci, cw)
        self.mt.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.mt.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.mt.setItemDelegateForColumn(1, _DyeDelegate(self.mt))
        self.mt.currentCellChanged.connect(lambda r, *_: self._show_bins(r))
        self.mt.itemChanged.connect(self._marker_edited)
        rl.addWidget(self.mt, 2)

        mb = FlowLayout(h_spacing=6, v_spacing=4)
        for text, fn in (("Add Marker", self.add_marker), ("Delete Marker(s)", self.del_marker)):
            b = QPushButton(text)
            b.clicked.connect(fn)
            mb.addWidget(b)
        rl.addLayout(mb)

        self.bin_label = QLabel("<b>Allele Bins</b>")
        self.bin_label.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        rl.addWidget(self.bin_label)

        bhw_bar = FlowLayout(h_spacing=6, v_spacing=4)
        lbl_def_hw = QLabel("Default ±bp:")
        lbl_def_hw.setToolTip(
            "Default left/right allele bin half-width (±bp) used for new bins, Regular Bins, and Samples Plot"
        )
        bhw_bar.addWidget(lbl_def_hw)

        self.default_bin_hw_spin = QDoubleSpinBox()
        self.default_bin_hw_spin.setRange(0.05, 5.00)
        self.default_bin_hw_spin.setSingleStep(0.05)
        self.default_bin_hw_spin.setDecimals(2)
        self.default_bin_hw_spin.setSuffix(" bp")
        self.default_bin_hw_spin.setMinimumWidth(86)
        self.default_bin_hw_spin.setValue(self.default_bin_half_width())
        self.default_bin_hw_spin.setToolTip(
            "Default left/right bin half-width (±bp) applied to new bins, Regular Bins, and Samples Plot 'Add Bin Here'"
        )
        self.default_bin_hw_spin.valueChanged.connect(self._on_default_bin_hw_changed)
        bhw_bar.addWidget(self.default_bin_hw_spin)

        self.b_apply_hw_marker = QPushButton("Apply to Marker")
        self.b_apply_hw_marker.setToolTip(
            "Set Left (-bp) and Right (+bp) of all bins in the selected marker to the Default ±bp value"
        )
        self.b_apply_hw_marker.clicked.connect(lambda _=False: self.apply_default_bin_width("marker"))
        bhw_bar.addWidget(self.b_apply_hw_marker)

        self.b_apply_hw_panel = QPushButton("Apply to Panel")
        self.b_apply_hw_panel.setToolTip(
            "Set Left (-bp) and Right (+bp) of all bins across every marker in this panel to the Default ±bp value"
        )
        self.b_apply_hw_panel.clicked.connect(lambda _=False: self.apply_default_bin_width("panel"))
        bhw_bar.addWidget(self.b_apply_hw_panel)
        rl.addLayout(bhw_bar)

        self.bin_hw_status = QLabel("")
        self.bin_hw_status.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Fixed)
        self.bin_hw_status.setVisible(False)
        rl.addWidget(self.bin_hw_status)
        self._bin_hw_timer = QTimer(self)
        self._bin_hw_timer.setSingleShot(True)
        self._bin_hw_timer.setInterval(4500)
        self._bin_hw_timer.timeout.connect(lambda: self.bin_hw_status.setVisible(False))

        self.bt = _CompactTableWidget(0, len(BIN_COLS), pref_h=112)
        self.bt.setMinimumHeight(90)
        self.bt.setAlternatingRowColors(True)
        self.bt.verticalHeader().setDefaultSectionSize(25)
        self.bt.verticalHeader().setVisible(False)
        self.bt.setHorizontalHeaderLabels(BIN_COLS)
        self.bt.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.bt.horizontalHeader().setStretchLastSection(True)
        for ci, cw in enumerate((82, 94, 96, 100, 70)):
            self.bt.setColumnWidth(ci, cw)
        self.bt.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.bt.itemChanged.connect(self._bin_edited)
        rl.addWidget(self.bt, 3)

        bb = FlowLayout(h_spacing=6, v_spacing=4)
        for text, tip, fn in (
            ("Add Bin", "Append a new allele bin to the selected marker", self.add_bin),
            ("Regular Bins...", "Populate evenly spaced allele bins across a marker's bp range", self.generate_regular_bins),
            ("Delete Bin(s)", "Remove the selected allele bin row(s)", self.del_bins),
            ("Shift Bins...", "Shift all allele bin centers for this marker by a fixed ±bp offset", self.shift_bins),
            ("Auto-Bin...", "Cluster observed allele sizes from the open project into empirical bins", self.auto_bin),
        ):
            b = QPushButton(text)
            b.setToolTip(tip)
            b.clicked.connect(fn)
            bb.addWidget(b)
        rl.addLayout(bb)

        right_scroll.setWidget(right)
        split.addWidget(right_scroll)
        split.setStretchFactor(1, 1)
        split.setSizes([185, 560])
        lay.addWidget(split, 1)
        self._loading = False
        self._fill_tree()

    def _fill_tree(self, select: Optional[str] = None):
        self.tree.clear()
        kits = {}
        first_item = None
        bold_f = QFont()
        bold_f.setBold(True)
        for p in self.panels.values():
            kname = p.kit or "(Custom Panels)"
            k = kits.get(kname)
            if k is None:
                k = kits[kname] = QTreeWidgetItem(self.tree, [kname])
                k.setFont(0, bold_f)
                k.setExpanded(True)
            it = QTreeWidgetItem(k, [p.name])
            it.setData(0, Qt.UserRole, p.name)
            if first_item is None:
                first_item = it
            if p.name == select:
                self.tree.setCurrentItem(it)
        if select is None and first_item is not None:
            self.tree.setCurrentItem(first_item)

    def _select_panel(self, it, _prev=None):
        name = it.data(0, Qt.UserRole) if it else None
        self.cur = self.panels.get(name) if name else None
        self.vmap.set_panel(self.cur)
        self._show_markers()

    def _show_markers(self):
        self._loading = True
        self.mt.setRowCount(0)
        bold_f = QFont()
        bold_f.setBold(True)
        if self.cur:
            for m in self.cur.markers:
                r = self.mt.rowCount()
                self.mt.insertRow(r)
                vals = [
                    m.name,
                    m.dye,
                    f"{m.min_bp:.2f}",
                    f"{m.max_bp:.2f}",
                    str(m.repeat),
                    f"{m.stutter_ratio:.3f}",
                    m.control_alleles,
                ]
                for c, v in enumerate(vals):
                    it = QTableWidgetItem(v)
                    if c == 0:
                        it.setFont(bold_f)
                    if c == 1:
                        it.setForeground(dye_qcolor(m.dye))
                        it.setFont(bold_f)
                    self.mt.setItem(r, c, it)
        self._loading = False
        if self.cur and self.cur.markers:
            self.mt.selectRow(0)
            self._show_bins(0)
        else:
            self._show_bins(-1)

    def _marker(self, row=None) -> Optional[Marker]:
        row = self.mt.currentRow() if row is None else row
        if self.cur and 0 <= row < len(self.cur.markers):
            return self.cur.markers[row]
        return None

    def _show_bins(self, row):
        self._loading = True
        self.bt.setRowCount(0)
        m = self._marker(row)
        self.bin_label.setText(
            f"<b>Allele Bins</b>" + (f" &mdash; <b>{m.name}</b> ({len(m.bins)} bins)" if m else "")
        )
        if m:
            for b in m.bins:
                r = self.bt.rowCount()
                self.bt.insertRow(r)
                for c, v in enumerate([b.name, f"{b.size:.2f}", f"{b.left:.2f}", f"{b.right:.2f}"]):
                    self.bt.setItem(r, c, QTableWidgetItem(v))
                it = QTableWidgetItem()
                it.setFlags(Qt.ItemIsUserCheckable | Qt.ItemIsEnabled)
                it.setCheckState(Qt.Checked if b.virtual else Qt.Unchecked)
                self.bt.setItem(r, 4, it)
        self._loading = False

    def _save(self):
        if self.cur:
            self.ar.save_panel(self.cur)
            self.vmap.set_panel(self.cur)
            self.changed.emit()

    def _marker_edited(self, it):
        if self._loading or not self.cur:
            return
        m = self.cur.markers[it.row()]
        v = it.text().strip()
        try:
            if it.column() == 0:
                m.name = v
            elif it.column() == 1:
                if v.lower() not in DYE_COLOURS:
                    raise ValueError(f"Dye must be one of {DYE_COLOURS}")
                m.dye = v.lower()
                self._loading = True
                it.setForeground(dye_qcolor(m.dye))
                self._loading = False
            elif it.column() == 2:
                m.min_bp = float(v)
            elif it.column() == 3:
                m.max_bp = float(v)
            elif it.column() == 4:
                m.repeat = int(v)
            elif it.column() == 5:
                m.stutter_ratio = float(v)
            elif it.column() == 6:
                m.control_alleles = v
        except ValueError as e:
            QMessageBox.warning(self, "Invalid Value", str(e))
            self._show_markers()
            return
        self._save()

    def _bin_edited(self, it):
        if self._loading:
            return
        m = self._marker()
        if not m:
            return
        b = m.bins[it.row()]
        try:
            if it.column() == 0:
                b.name = it.text().strip()
            elif it.column() == 1:
                b.size = float(it.text())
            elif it.column() == 2:
                b.left = float(it.text())
            elif it.column() == 3:
                b.right = float(it.text())
            elif it.column() == 4:
                b.virtual = it.checkState() == Qt.Checked
        except ValueError:
            self._show_bins(self.mt.currentRow())
            return
        m.bins.sort(key=lambda x: x.size)
        self._save()

    def reload_from_archive(self):
        """Reload panels/bins from SQLite (keeps Panel Manager synced after edits in Samples Plot)."""
        cur_name = self.cur.name if self.cur else None
        self.panels = self.ar.panels()
        if hasattr(self, "default_bin_hw_spin"):
            self.default_bin_hw_spin.blockSignals(True)
            self.default_bin_hw_spin.setValue(self.default_bin_half_width())
            self.default_bin_hw_spin.blockSignals(False)
        self._fill_tree(cur_name)

    @staticmethod
    def _guess_bins_path(panels_path: str) -> str:
        stem, ext = os.path.splitext(panels_path)
        ext = ext or ".txt"
        candidates = []
        if "_Panels" in panels_path:
            candidates.append(panels_path.replace("_Panels", "_Bins"))
        if "_panels" in panels_path:
            candidates.append(panels_path.replace("_panels", "_bins"))
        candidates.append(f"{stem}_Bins{ext}")
        candidates.append(f"{stem}_bins{ext}")
        for cand in candidates:
            if cand != panels_path and os.path.exists(cand):
                return cand
        return os.path.dirname(panels_path)

    def import_kit(self):
        self.panels = self.ar.panels()
        pf, _ = QFileDialog.getOpenFileName(
            self,
            "Import Panels or Bins File (*_Panels.txt or *_Bins.txt)",
            "",
            "Text (*.txt *.tsv *.csv);;All (*)",
        )
        if not pf:
            return
        try:
            panels = read_panels(pf)
            # Direct standalone *_Bins.txt import: attach directly to matching existing panels!
            if not panels:
                bins_data = read_bins(pf)
                n_parsed = sum(
                    len(bl)
                    for k, pb in bins_data.items()
                    if k != "__binset__" and isinstance(pb, dict)
                    for bl in pb.values()
                )
                if n_parsed > 0:
                    existing = list(self.panels.values())
                    if not existing:
                        QMessageBox.information(
                            self,
                            "Import Bins",
                            "This file contains allele bins only. Import or create a Panel first, then import this Bins file.",
                        )
                        return
                    targets = existing
                    before_json = {p.name: p.to_json() for p in targets}
                    attached = attach_bins(targets, bins_data)
                    if attached == 0 and self.cur is not None:
                        targets = [self.cur]
                        before_json = {self.cur.name: self.cur.to_json()}
                        attached = attach_bins(targets, bins_data)
                    updated_panels = [p for p in targets if p.to_json() != before_json.get(p.name)]
                    for p in updated_panels:
                        self.ar.save_panel(p)
                    self.panels = self.ar.panels()
                    self._fill_tree(self.cur.name if self.cur else (updated_panels[0].name if updated_panels else None))
                    self.changed.emit()
                    if updated_panels:
                        msg = (
                            f"Imported {attached} allele bin(s) from '{os.path.basename(pf)}' "
                            f"into {len(updated_panels)} panel(s)."
                        )
                    else:
                        msg = (
                            f"Imported {attached} allele bin(s) from '{os.path.basename(pf)}' "
                            f"(already up to date)."
                        )
                    QMessageBox.information(self, "Bins Imported", msg)
                    return
                QMessageBox.warning(
                    self,
                    "Import Failed",
                    f"No panels or allele bins were recognized in '{os.path.basename(pf)}'.",
                )
                return

            guess = self._guess_bins_path(pf)
            bf, _ = QFileDialog.getOpenFileName(
                self,
                "Import Bins File (*_Bins.txt, Cancel if None)",
                guess,
                "Text (*.txt *.tsv *.csv);;All (*)",
            )
            if bf and os.path.abspath(bf) != os.path.abspath(pf):
                attach_bins(panels, read_bins(bf))
        except Exception as e:
            QMessageBox.critical(self, "Import Failed", str(e))
            return
        clash = [p.name for p in panels if p.name in self.panels]
        if clash and (
            QMessageBox.question(self, "Overwrite?", f"Overwrite existing panels: {', '.join(clash)}?")
            != QMessageBox.Yes
        ):
            panels = [p for p in panels if p.name not in clash]
            if not panels:
                QMessageBox.information(
                    self, "Import Cancelled", "Existing panels were kept unchanged."
                )
                return
        for p in panels:
            self.ar.save_panel(p)
        self.panels = self.ar.panels()
        self._fill_tree(panels[0].name if panels else None)
        self.changed.emit()
        nb = sum(len(m.bins) for p in panels for m in p.markers)
        QMessageBox.information(
            self,
            "Panels Imported",
            f"Imported {len(panels)} panel(s), {sum(len(p.markers) for p in panels)} markers, and {nb} allele bins.",
        )

    def export_kit(self):
        if not self.cur:
            return
        # Always pull latest panels/bins from SQLite (includes edits made in Samples Plot)
        cur_name = self.cur.name
        self.panels = self.ar.panels()
        self.cur = self.panels.get(cur_name, self.cur)
        kit_panels = [p for p in self.panels.values() if p.kit == self.cur.kit]
        if not kit_panels:
            kit_panels = [self.cur]
        base, _ = QFileDialog.getSaveFileName(
            self,
            "Export Panels (Bins File Written Alongside)",
            f"{self.cur.kit or self.cur.name or 'Kit'}_Panels.txt",
            "Text (*.txt)",
        )
        if not base:
            return
        stem, ext = os.path.splitext(base)
        if not ext:
            base = f"{base}.txt"
            stem, ext = os.path.splitext(base)
        write_panels(kit_panels, base)
        if "_Panels" in base:
            bpath = base.replace("_Panels", "_Bins")
        elif "_panels" in base:
            bpath = base.replace("_panels", "_bins")
        else:
            bpath = f"{stem}_Bins{ext}"
        write_bins(kit_panels, bpath)
        nm = sum(len(p.markers) for p in kit_panels)
        nb = sum(len(m.bins) for p in kit_panels for m in p.markers)
        QMessageBox.information(
            self,
            "Panels & Bins Exported",
            f"Exported {len(kit_panels)} panel(s), {nm} marker(s), and {nb} allele bin(s):\n• {base}\n• {bpath}",
        )

    def new_panel(self):
        name, ok = QInputDialog.getText(self, "New Panel", "Panel name:")
        if not ok or not name.strip():
            return
        kit, ok = QInputDialog.getText(
            self, "New Panel", "Kit (group) name:", text=self.cur.kit if self.cur else ""
        )
        p = Panel(name.strip(), kit.strip())
        self.ar.save_panel(p)
        self.panels = self.ar.panels()
        self._fill_tree(p.name)
        self.changed.emit()

    def duplicate_panel(self):
        if not self.cur:
            return
        name, ok = QInputDialog.getText(self, "Duplicate Panel", "New panel name:", text=f"{self.cur.name}_Copy")
        if not ok or not name.strip():
            return
        dup = Panel.from_json(self.cur.to_json())
        dup.name = name.strip()
        self.ar.save_panel(dup)
        self.panels = self.ar.panels()
        self._fill_tree(dup.name)
        self.changed.emit()

    def delete_panel(self):
        if self.cur and QMessageBox.question(self, "Delete Panel", f"Delete panel {self.cur.name}?") == QMessageBox.Yes:
            self.ar.delete_panel(self.cur.name)
            self.panels = self.ar.panels()
            self.cur = None
            self._fill_tree()
            self._show_markers()
            self.changed.emit()

    def add_marker(self):
        if not self.cur:
            return
        self.cur.markers.append(Marker(f"Marker{len(self.cur.markers) + 1}", "blue", 100, 200, 2))
        self._save()
        self._show_markers()
        self.mt.selectRow(len(self.cur.markers) - 1)

    def del_marker(self):
        if not self.cur:
            return
        rows = sorted({i.row() for i in self.mt.selectedIndexes()}, reverse=True)
        rows = [r for r in rows if 0 <= r < len(self.cur.markers)]
        if not rows:
            m = self._marker()
            if m is not None:
                rows = [self.cur.markers.index(m)]
        if not rows:
            return
        if len(rows) == 1:
            prompt = f"Delete marker {self.cur.markers[rows[0]].name}?"
        else:
            prompt = f"Delete {len(rows)} selected markers?"
        if QMessageBox.question(self, "Delete Marker", prompt) == QMessageBox.Yes:
            for r in rows:
                del self.cur.markers[r]
            self._save()
            self._show_markers()

    def default_bin_half_width(self) -> float:
        """Persisted default left/right allele bin half-width (±bp)."""
        try:
            val = float(self.ar.setting("default_bin_half_width", 0.50))
        except (TypeError, ValueError):
            val = 0.50
        return round(max(0.05, min(5.00, val)), 2)

    def _on_default_bin_hw_changed(self, value: float):
        hw = round(max(0.05, min(5.00, float(value))), 2)
        self.ar.set_setting("default_bin_half_width", hw)

    def _set_bin_hw_status(self, text: str):
        tok = active_theme_tokens()
        self.bin_hw_status.setText(f"<span style='color:{tok['text_muted']}; font-size:11px;'>{text}</span>")
        self.bin_hw_status.setVisible(True)
        self._bin_hw_timer.start()

    def apply_default_bin_width(self, scope: str = "marker") -> int:
        """Apply Default ±bp half-width to all bins of the selected marker or entire panel."""
        hw = self.default_bin_half_width()
        if scope == "panel":
            if not self.cur:
                return 0
            n_bins = 0
            n_mk = 0
            for mk in self.cur.markers:
                if mk.bins:
                    n_mk += 1
                    for b in mk.bins:
                        b.left = hw
                        b.right = hw
                        n_bins += 1
            if n_bins == 0:
                self._set_bin_hw_status("No bins in the selected panel to update.")
                return 0
            self._save()
            self._show_bins(self.mt.currentRow())
            self._set_bin_hw_status(f"Updated {n_bins} bin(s) across {n_mk} marker(s) to ±{hw:.2f} bp.")
            return n_bins

        m = self._marker()
        if not m or not m.bins:
            self._set_bin_hw_status("No bins in the selected marker to update.")
            return 0
        for b in m.bins:
            b.left = hw
            b.right = hw
        self._save()
        self._show_bins(self.mt.currentRow())
        self._set_bin_hw_status(f"Updated {len(m.bins)} bin(s) in {m.name} to ±{hw:.2f} bp.")
        return len(m.bins)

    def add_bin(self):
        m = self._marker()
        if not m:
            return
        size = (m.bins[-1].size + m.repeat) if m.bins else m.min_bp + m.repeat
        hw = self.default_bin_half_width()
        m.bins.append(Bin(f"{round(size)}", size, hw, hw))
        self._save()
        self._show_bins(self.mt.currentRow())

    def generate_regular_bins(self):
        m = self._marker()
        if not m:
            return
        dlg = QDialog(self)
        dlg.setWindowTitle(f"Generate Regular Bins — {m.name}")
        fl = QFormLayout(dlg)
        s_start = QDoubleSpinBox()
        s_start.setRange(10.0, 2000.0)
        s_start.setDecimals(2)
        s_start.setValue(m.min_bp + m.repeat)
        s_end = QDoubleSpinBox()
        s_end.setRange(10.0, 2000.0)
        s_end.setDecimals(2)
        s_end.setValue(m.max_bp - m.repeat)
        s_step = QDoubleSpinBox()
        s_step.setRange(1.0, 20.0)
        s_step.setDecimals(2)
        s_step.setValue(float(max(1, m.repeat)))
        s_hw = QDoubleSpinBox()
        s_hw.setRange(0.05, 5.0)
        s_hw.setSingleStep(0.05)
        s_hw.setDecimals(2)
        s_hw.setValue(self.default_bin_half_width())
        lbl_mode = QComboBox()
        lbl_mode.addItems(["Fragment size in bp (e.g. 110, 112, 114)", "Repeat count starting from integer"])
        first_rep = QSpinBox()
        first_rep.setRange(1, 500)
        first_rep.setValue(10)

        fl.addRow("Start size (bp):", s_start)
        fl.addRow("End size (bp):", s_end)
        fl.addRow("Step / repeat length (bp):", s_step)
        fl.addRow("Bin half-width (±bp):", s_hw)
        fl.addRow("Allele naming:", lbl_mode)
        fl.addRow("First repeat number (if repeat naming):", first_rep)
        btns = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        fl.addRow(btns)

        if dlg.exec() != QDialog.Accepted:
            return
        pos = s_start.value()
        step = max(0.5, s_step.value())
        hw = s_hw.value()
        rep_i = first_rep.value()
        new_bins = []
        while pos <= s_end.value() + 1e-6:
            name = str(round(pos)) if lbl_mode.currentIndex() == 0 else str(rep_i)
            new_bins.append(Bin(name=name, size=round(pos, 2), left=hw, right=hw))
            pos += step
            rep_i += 1
        m.bins = new_bins
        self._save()
        self._show_bins(self.mt.currentRow())

    def del_bins(self):
        m = self._marker()
        rows = sorted({i.row() for i in self.bt.selectedIndexes()}, reverse=True)
        if m and rows:
            for r in rows:
                del m.bins[r]
            self._save()
            self._show_bins(self.mt.currentRow())

    def shift_bins(self):
        m = self._marker()
        if not m:
            return
        off, ok = QInputDialog.getDouble(
            self, "Shift Bins", f"Offset (bp) added to all bins of {m.name}:", 0.0, -20, 20, 2
        )
        if ok and off:
            for b in m.bins:
                b.size += off
            self._save()
            self._show_bins(self.mt.currentRow())

    def auto_bin(self):
        m = self._marker()
        pid = self.project_id_fn() if self.project_id_fn else None
        if not m or pid is None:
            QMessageBox.information(
                self, "Auto-Bin", "Select a marker and open a project with analysed samples first."
            )
            return
        sizes = []
        for r in self.ar.con.execute("SELECT call_json FROM calls WHERE project_id=? AND marker=?", (pid, m.name)):
            sizes += [a["size"] for a in json.loads(r[0])["alleles"]]
        if not sizes:
            QMessageBox.information(self, "Auto-Bin", f"No allele calls found for {m.name} in the current project.")
            return
        found = auto_bins(sizes, m.repeat)
        txt = "\n".join(f"• Allele {n}: {c:.2f} ± {hw:.2f} bp  (n = {k})" for n, c, hw, k in found)
        if (
            QMessageBox.question(
                self,
                "Auto-Bin Preview",
                f"Detected {len(found)} bins from {len(sizes)} allele calls:\n\n{txt}\n\nReplace bins of {m.name}?",
            )
            == QMessageBox.Yes
        ):
            m.bins = [Bin(n, c, hw, hw) for n, c, hw, _ in found]
            self._save()
            self._show_bins(self.mt.currentRow())

    def generate_aflp_panel_dialog(self):
        """Algorithmically build a dominant/AFLP panel and bin set from pooled peaks across the open project."""
        pid = self.project_id_fn() if self.project_id_fn else None
        if pid is None:
            QMessageBox.information(
                self, "Generate AFLP Panel", "Open a project with calibrated samples first."
            )
            return
        rows = self.ar.project_samples(pid)
        if not rows:
            QMessageBox.information(self, "Generate AFLP Panel", "The open project contains no samples.")
            return

        dlg = QDialog(self)
        dlg.setWindowTitle("Generate AFLP Panel from Project")
        fl = QFormLayout(dlg)
        info = QLabel(
            "Clusters all non-pull-up peaks across calibrated project samples into non-overlapping AFLP presence–absence bins."
        )
        info.setWordWrap(True)
        fl.addRow(info)

        e_name = QLineEdit("AFLP_Auto_Panel")
        e_name.setToolTip("Name for the newly generated AFLP panel")
        fl.addRow("Panel Name:", e_name)

        dye_row = QHBoxLayout()
        dye_chks = {}
        for d in DYE_COLOURS[:5]:
            chk = QCheckBox(d.capitalize())
            chk.setChecked(d == "blue")
            chk.setToolTip(f"Include calibrated peaks from the {d} dye channel")
            dye_chks[d] = chk
            dye_row.addWidget(chk)
        fl.addRow("Analyze Dyes:", dye_row)

        s_min = QDoubleSpinBox()
        s_min.setRange(10.0, 2000.0)
        s_min.setValue(50.0)
        s_min.setToolTip("Lower fragment length limit (bp) — exclude early primer-dimer noise")
        s_max = QDoubleSpinBox()
        s_max.setRange(20.0, 2000.0)
        s_max.setValue(500.0)
        s_max.setToolTip("Upper fragment length limit (bp)")
        s_rfu = QSpinBox()
        s_rfu.setRange(5, 50000)
        s_rfu.setValue(50)
        s_rfu.setToolTip("Minimum peak amplitude (RFU) required to contribute to an AFLP bin")
        s_hw = QDoubleSpinBox()
        s_hw.setRange(0.15, 3.0)
        s_hw.setDecimals(2)
        s_hw.setSingleStep(0.05)
        s_hw.setValue(0.50)
        s_hw.setToolTip("Half-width (±bp) of each generated AFLP allele bin")
        s_min_n = QSpinBox()
        s_min_n.setRange(1, max(1, len(rows)))
        s_min_n.setValue(min(2, len(rows)))
        s_min_n.setToolTip("Minimum number of distinct samples in which a fragment peak must occur to create a bin")

        fl.addRow("Min Size (bp):", s_min)
        fl.addRow("Max Size (bp):", s_max)
        fl.addRow("Min Peak Height (RFU):", s_rfu)
        fl.addRow("Bin Half-Width (±bp):", s_hw)
        fl.addRow("Min Samples Present:", s_min_n)

        btns = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        fl.addRow(btns)

        if dlg.exec() != QDialog.Accepted:
            return
        dyes = [d for d, chk in dye_chks.items() if chk.isChecked()]
        if not dyes:
            QMessageBox.warning(self, "Generate AFLP Panel", "Select at least one dye channel.")
            return
        pname = e_name.text().strip() or "AFLP_Auto_Panel"
        an = ProjectAnalyser(self.ar)
        an.reload_library()
        analyses = []
        for r in rows:
            res = an.analyse(pid, r, reuse_sizing=True, persist=False)
            if res is not None and res.sizing.ok:
                analyses.append(res)
        if not analyses:
            QMessageBox.warning(
                self, "Generate AFLP Panel", "No calibrated samples found. Assign a Size Standard and click Analyze first."
            )
            return
        panel = generate_aflp_panel(
            panel_name=pname,
            analyses=analyses,
            dyes=dyes,
            min_bp=s_min.value(),
            max_bp=s_max.value(),
            min_rfu=float(s_rfu.value()),
            bin_half_width=s_hw.value(),
            min_samples=s_min_n.value(),
        )
        if not panel.markers:
            QMessageBox.information(
                self, "Generate AFLP Panel", "No recurring peak clusters met the criteria. Try lowering Min RFU or Min Samples."
            )
            return
        self.ar.save_panel(panel)
        self.panels = self.ar.panels()
        self._fill_tree(panel.name)
        self.changed.emit()
        summary = "\n".join(f"• {m.name} ({m.dye}): {len(m.bins)} bins" for m in panel.markers)
        QMessageBox.information(
            self,
            "AFLP Panel Generated",
            f"Saved AFLP panel '{panel.name}' from {len(analyses)} calibrated samples:\n\n{summary}\n\n"
            "Assign this panel with 'Dominant / AFLP (Presence-Absence)' and click Analyze to score, then export via "
            "Export Studio → Binary 0/1 Matrix.",
        )


class SizeStandardEditor(QWidget):
    changed = Signal()

    def __init__(self, archive: Archive, parent=None):
        super().__init__(parent)
        self.ar = archive
        lay = QHBoxLayout(self)
        lay.setContentsMargins(10, 10, 10, 10)

        split = QSplitter(Qt.Horizontal)
        split.setChildrenCollapsible(False)
        split.setHandleWidth(6)

        left_w = QWidget()
        left = QVBoxLayout(left_w)
        left.setContentsMargins(0, 0, 4, 0)
        self.list = QListWidget()
        self.list.setMinimumWidth(145)
        self.list.setMaximumWidth(360)
        self.list.currentTextChanged.connect(self._show)
        left.addWidget(self.list, 1)
        lb = FlowLayout(h_spacing=6, v_spacing=4)
        b_new = QPushButton("Duplicate")
        b_new.clicked.connect(self._duplicate)
        b_del = QPushButton("Delete")
        b_del.clicked.connect(self._delete)
        lb.addWidget(b_new)
        lb.addWidget(b_del)
        left.addLayout(lb)
        split.addWidget(left_w)

        right_scroll = QScrollArea()
        right_scroll.setWidgetResizable(True)
        right_scroll.setFrameShape(QFrame.NoFrame)
        right_w = QWidget()
        form = QVBoxLayout(right_w)
        form.setContentsMargins(8, 0, 4, 0)
        f = QFormLayout()
        f.setSpacing(10)
        self.name = QLineEdit()
        self.name.setMinimumWidth(120)
        self.name.setToolTip("Unique name for this internal size standard definition")
        self.dye = QComboBox()
        self.dye.addItems(DYE_COLOURS)
        self.dye.setToolTip("Fluorescent dye channel containing the internal size-standard ladder")
        self.sizes = QLineEdit()
        self.sizes.setMinimumWidth(120)
        self.sizes.setPlaceholderText("e.g. 35, 50, 75, 100, ...")
        self.sizes.setToolTip("Comma-separated expected fragment lengths in nucleotides (ascending order, e.g. 35, 50, 75, 100, ...)")
        f.addRow("Standard Name:", self.name)
        f.addRow("Dye Channel:", self.dye)
        f.addRow("Fragment Sizes (nt):", self.sizes)
        form.addLayout(f)

        b = QPushButton("Save Size Standard")
        b.setObjectName("PrimaryButton")
        b.clicked.connect(self._save)
        form.addWidget(b, alignment=Qt.AlignLeft)
        tip = QLabel(
            "<span style='color:#6E6E73;'>Tip: Exclude ladder fragments masked by primer peaks or showing anomalous "
            "mobility (such as the 250 nt fragment in 500-nt ladders) by saving a modified copy under a new name.</span>"
        )
        tip.setWordWrap(True)
        tip.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        form.addWidget(tip)
        form.addStretch()
        right_scroll.setWidget(right_w)
        split.addWidget(right_scroll)
        split.setStretchFactor(1, 1)
        split.setSizes([240, 560])
        lay.addWidget(split)
        self._fill()

    def _fill(self, select: Optional[str] = None):
        self.list.clear()
        items = list(self.ar.size_standards())
        self.list.addItems(items)
        if select and select in items:
            self.list.setCurrentRow(items.index(select))
        elif self.list.count():
            self.list.setCurrentRow(0)

    def _show(self, name):
        s = self.ar.size_standards().get(name)
        if s:
            self.name.setText(name)
            self.dye.setCurrentText(s["dye"])
            self.sizes.setText(", ".join(f"{v:g}" for v in s["sizes"]))

    def _duplicate(self):
        cur = self.name.text().strip() or "Standard"
        self.name.setText(f"{cur}_Custom")
        self.name.setFocus()

    def _delete(self):
        cur = self.list.currentItem().text() if self.list.currentItem() else ""
        if cur and self.list.count() > 1:
            if QMessageBox.question(self, "Delete Size Standard", f"Delete size standard '{cur}'?") == QMessageBox.Yes:
                self.ar.delete_size_standard(cur)
                self._fill()
                self.changed.emit()

    def _save(self):
        try:
            sizes = [float(x) for x in self.sizes.text().replace(";", ",").split(",") if x.strip()]
        except ValueError:
            QMessageBox.warning(self, "Invalid Input", "Fragment sizes must be numbers.")
            return
        nm = self.name.text().strip()
        if len(sizes) < 4 or not nm:
            QMessageBox.warning(self, "Invalid Input", "Please provide a name and at least 4 fragment sizes.")
            return
        self.ar.save_size_standard(nm, sizes, self.dye.currentText())
        self._fill(nm)
        self.changed.emit()


class MethodEditor(QWidget):
    changed = Signal()

    def __init__(self, archive: Archive, parent=None):
        super().__init__(parent)
        self.ar = archive
        lay = QHBoxLayout(self)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(16)

        left = QVBoxLayout()
        self.list = QListWidget()
        self.list.setMinimumWidth(155)
        self.list.setMaximumWidth(270)
        self.list.currentTextChanged.connect(self._show)
        left.addWidget(self.list, 1)
        lb = QHBoxLayout()
        b_dup = QPushButton("Duplicate")
        b_dup.clicked.connect(self._duplicate)
        b_del = QPushButton("Delete")
        b_del.clicked.connect(self._delete)
        lb.addWidget(b_dup)
        lb.addWidget(b_del)
        left.addLayout(lb)
        lay.addLayout(left, 0)

        right_scroll = QScrollArea()
        right_scroll.setWidgetResizable(True)
        right_scroll.setFrameShape(QFrame.NoFrame)
        right_host = QWidget()
        right = QVBoxLayout(right_host)
        right.setContentsMargins(0, 0, 8, 0)
        right.setSpacing(10)

        # Context-sensitive use-case guidance card for the selected analysis method
        tok = active_theme_tokens()
        self.method_info_lbl = QLabel()
        self.method_info_lbl.setWordWrap(True)
        self.method_info_lbl.setStyleSheet(
            f"background-color: {tok['accent_tint']}; color: {tok['text']}; "
            f"border: 1px solid {tok['border']}; border-left: 3px solid {tok['accent']}; "
            f"border-radius: 5px; padding: 7px 10px; font-size: 11.5px;"
        )
        self.method_info_lbl.setToolTip(
            "Recommended use case for the selected analysis method (hover over any parameter below for detailed help)"
        )
        right.addWidget(self.method_info_lbl)

        cols_row = QHBoxLayout()
        cols_row.setSpacing(14)
        f = QFormLayout()
        f.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        f.setSpacing(7)
        self.w = {}

        def add_tip_row(label_text: str, widget: QWidget, tip: str):
            lbl = QLabel(label_text)
            lbl.setToolTip(tip)
            widget.setToolTip(tip)
            f.addRow(lbl, widget)

        self.w["name"] = QLineEdit()
        self.w["name"].setMinimumWidth(165)
        add_tip_row("Method Name:", self.w["name"], "Unique name for this analysis method preset")

        def spin(key, lo, hi, dec=2, step=0.05):
            sb = QDoubleSpinBox()
            sb.setRange(lo, hi)
            sb.setDecimals(dec)
            sb.setSingleStep(step)
            sb.setMinimumWidth(110)
            self.w[key] = sb
            return sb

        self.w["sizing_method"] = QComboBox()
        self.w["sizing_method"].addItems(SIZING_METHODS)
        self.w["sizing_method"].setMinimumWidth(165)
        self.w["baseline_method"] = QComboBox()
        self.w["baseline_method"].addItems(BASELINE_METHODS)
        self.w["baseline_method"].setMinimumWidth(165)
        self.w["baseline_method"].currentTextChanged.connect(
            lambda txt: self.w["baseline_window"].setEnabled(txt != "peak_preserving")
        )
        self.w["smoothing"] = QComboBox()
        self.w["smoothing"].addItems(["none", "light", "heavy"])
        self.w["smoothing"].setMinimumWidth(165)
        self.w["baseline_window"] = QSpinBox()
        self.w["baseline_window"].setRange(0, 2001)
        self.w["baseline_window"].setMinimumWidth(110)
        self.w["ploidy"] = QSpinBox()
        self.w["ploidy"].setRange(1, 8)
        self.w["ploidy"].setMinimumWidth(110)
        self.w["calling_mode"] = QComboBox()
        self.w["calling_mode"].addItems(CALLING_MODES)
        self.w["calling_mode"].setMinimumWidth(165)
        self.w["crosstalk_mode"] = QComboBox()
        self.w["crosstalk_mode"].addItems(CROSSTALK_MODES)
        self.w["crosstalk_mode"].setMinimumWidth(165)
        self.w["stutter_filter"] = QCheckBox("Filter stutter peaks")

        add_tip_row(
            "Sizing Method:",
            self.w["sizing_method"],
            "Curve used to convert scan numbers to base pairs.\n"
            "• local_southern: standard reciprocal fit through adjacent triplets (recommended for SSRs)\n"
            "• cubic_spline: smooth interpolating spline (good for dense AFLP runs)\n"
            "• poly3 / poly2: global 3rd- or 2nd-order least-squares polynomial",
        )
        add_tip_row(
            "Size Standard Min Height (RFU):",
            spin("size_std_min_height", 1, 100000, 0, 10),
            "Minimum fluorescence amplitude (RFU) for a peak in the internal size-standard channel to be matched.",
        )
        add_tip_row(
            "Baseline Method:",
            self.w["baseline_method"],
            "How background fluorescence drift is removed before peak calling:\n"
            "• rolling_min: fast rolling-ball minimum subtraction\n"
            "• peak_preserving: 3-pass height-preserving linear baseline (Peccoud, 2025) — ideal for sloped baselines",
        )
        add_tip_row(
            "Baseline Window (scans, 0=off):",
            self.w["baseline_window"],
            "Width in scans of the rolling-minimum baseline filter (default 51; set 0 to disable). Unused in peak_preserving mode.",
        )
        add_tip_row(
            "Smoothing:",
            self.w["smoothing"],
            "Moving-average noise smoothing before peak detection:\n"
            "• none: raw signal (sharpest resolution)\n"
            "• light: 3-scan window (balanced default)\n"
            "• heavy: 5-scan window (helps noisy low-input DNA traces)",
        )
        add_tip_row(
            "Min Peak FWHM (scans):",
            spin("min_fwhm", 0, 50, 1, 0.5),
            "Minimum Full Width at Half Maximum (in scans). Rejects narrow single-scan electrical spikes.",
        )
        add_tip_row(
            "Max Alleles per Marker (Ploidy):",
            self.w["ploidy"],
            "Maximum number of allele peaks called per marker (1 = haploid, 2 = diploid, 4 = tetraploid, up to 8n). Ignored in 'aflp' mode.",
        )
        add_tip_row(
            "Allele Calling Mode:",
            self.w["calling_mode"],
            "Peak-selection strategy inside each marker window:\n"
            "• enhanced: cascading stutter chains, plus-A suppression, saturation ranking & short-allele rescue (Peccoud, 2025)\n"
            "• classic: simple single-step stutter ratio + flat heterozygote height filter\n"
            "• aflp: scores every defined bin with a non-pull-up peak (no ploidy cap; presence–absence)",
        )
        add_tip_row(
            "Min Heterozygote Height Ratio:",
            spin("min_het_ratio", 0, 1),
            "Minimum height of a secondary allele relative to the tallest allele (e.g. 0.25 = 25%). Lower to ~0.15 for polyploids.",
        )
        add_tip_row(
            "Stutter Filter:",
            self.w["stutter_filter"],
            "Suppress PCR slippage (stutter) peaks located one repeat unit shorter than true alleles. Disable for AFLP / dominant markers.",
        )
        add_tip_row(
            "Default Stutter Ratio (Classic):",
            spin("stutter_default", 0, 1),
            "Fallback stutter-to-allele height ratio used in 'classic' calling mode when a marker specifies 0.",
        )
        add_tip_row(
            "Crosstalk Detection Mode:",
            self.w["crosstalk_mode"],
            "How spectral bleed-through (pull-up) peaks from another dye channel are identified:\n"
            "• enhanced: saturation-span, crater & scaled shape-overlap (IoU ≥ 30%) detection (Peccoud, 2025)\n"
            "• simple: legacy ±1 scan height-ratio threshold",
        )
        add_tip_row(
            "Spectral Pull-Up Ratio:",
            spin("pullup_ratio", 0, 1),
            "Height ratio threshold (minor/major channel) below which aligned bleed-through peaks are flagged as pull-up (PU).",
        )
        add_tip_row(
            "SQ Pass Threshold (≥):",
            spin("sq_pass", 0, 1),
            "Minimum Sizing Quality (0–1) for a sample to receive green 'Pass' status (default 0.75).",
        )
        add_tip_row(
            "SQ Low Threshold (<):",
            spin("sq_low", 0, 1),
            "Sizing Quality below this value receives red 'Low' status; scores between Low and Pass receive yellow 'Check'.",
        )
        add_tip_row(
            "GQ Pass Threshold (≥):",
            spin("gq_pass", 0, 1),
            "Minimum Genotype Quality (0–1) for a marker call to pass without being shown under 'Flagged only'.",
        )
        add_tip_row(
            "GQ Low Threshold (<):",
            spin("gq_low", 0, 1),
            "Genotype Quality below this value is marked red 'Low' in the Genotypes table.",
        )
        cols_row.addLayout(f, 2)

        right_col = QVBoxLayout()
        g = QGroupBox("Peak Amplitude Thresholds (RFU)")
        g.setToolTip("Minimum fluorescence height (RFU) per dye channel required for a peak to be detected and scored.")
        gl = QFormLayout(g)
        gl.setSpacing(8)
        for d in DYE_COLOURS:
            sb = QSpinBox()
            sb.setRange(1, 100000)
            sb.setToolTip(f"Minimum peak detection height (RFU) in the {d} dye channel")
            self.w["h_" + d] = sb
            gl.addRow(d.capitalize() + ":", sb)
        right_col.addWidget(g)

        g_adv = QGroupBox("Enhanced Calling Options")
        gl_adv = QVBoxLayout(g_adv)
        gl_adv.setSpacing(6)
        self.w["plus_a_filter"] = QCheckBox("Filter ±1 bp plus-A adenylation shoulders")
        self.w["plus_a_filter"].setToolTip(
            "Suppress smaller ±1 bp split-peak shoulders caused by incomplete terminal +A adenylation during PCR."
        )
        self.w["short_allele_dominance"] = QCheckBox("Short-allele dominance rescue (ratio × Δbp > 4)")
        self.w["short_allele_dominance"].setToolTip(
            "Protects genuinely longer heterozygote alleles that amplify weaker than short alleles whenever (minor/major height) × Δbp > 4."
        )
        self.w["project_1bp_rescue"] = QCheckBox("Project-wide 1-bp microvariant rescue")
        self.w["project_1bp_rescue"].setToolTip(
            "Compares ±1 bp shoulder ratios across all diploid heterozygotes in the project to rescue true 1-bp microvariant alleles."
        )
        for ck in ("plus_a_filter", "short_allele_dominance", "project_1bp_rescue"):
            gl_adv.addWidget(self.w[ck])
        right_col.addWidget(g_adv)
        right_col.addStretch()
        cols_row.addLayout(right_col, 1)
        right.addLayout(cols_row)

        b = QPushButton("Save Analysis Method")
        b.setObjectName("PrimaryButton")
        b.clicked.connect(self._save)
        right.addWidget(b, alignment=Qt.AlignLeft)
        right.addStretch()
        right_scroll.setWidget(right_host)
        lay.addWidget(right_scroll, 1)
        self._fill()

    def _fill(self, select: Optional[str] = None):
        self.list.clear()
        items = list(self.ar.methods())
        self.list.addItems(items)
        if select and select in items:
            self.list.setCurrentRow(items.index(select))
        elif self.list.count():
            self.list.setCurrentRow(0)

    def _duplicate(self):
        cur = self.w["name"].text().strip() or "Method"
        self.w["name"].setText(f"{cur} Copy")
        self.w["name"].setFocus()

    def _delete(self):
        cur = self.list.currentItem().text() if self.list.currentItem() else ""
        if cur and self.list.count() > 1:
            if QMessageBox.question(self, "Delete Method", f"Delete analysis method '{cur}'?") == QMessageBox.Yes:
                self.ar.delete_method(cur)
                self._fill()
                self.changed.emit()

    def _show(self, name):
        m = self.ar.methods().get(name)
        if not m:
            return
        self._cur_desc = m.description or ""
        desc = m.description.strip()
        if not desc:
            min_rfu = int(min(m.min_height.values())) if m.min_height else 50
            desc = (
                f"Custom method — {m.sizing_method} sizing, {m.baseline_method} baseline, "
                f"{m.calling_mode} calling (ploidy {m.ploidy}, min {min_rfu} RFU)."
            )
        self.method_info_lbl.setText(f"<b>When to use '{m.name}':</b> {desc}")
        self.w["name"].setText(m.name)
        self.w["name"].setCursorPosition(0)
        for d in DYE_COLOURS:
            self.w["h_" + d].setValue(int(m.min_height.get(d, 50)))
        for k in (
            "size_std_min_height",
            "min_fwhm",
            "min_het_ratio",
            "stutter_default",
            "pullup_ratio",
            "sq_pass",
            "sq_low",
            "gq_pass",
            "gq_low",
        ):
            self.w[k].setValue(getattr(m, k))
        self.w["sizing_method"].setCurrentText(m.sizing_method)
        self.w["baseline_method"].setCurrentText(m.baseline_method)
        self.w["baseline_window"].setValue(m.baseline_window)
        self.w["baseline_window"].setEnabled(m.baseline_method != "peak_preserving")
        self.w["smoothing"].setCurrentText(m.smoothing)
        self.w["ploidy"].setValue(m.ploidy)
        self.w["calling_mode"].setCurrentText(m.calling_mode)
        self.w["crosstalk_mode"].setCurrentText(m.crosstalk_mode)
        self.w["stutter_filter"].setChecked(m.stutter_filter)
        self.w["plus_a_filter"].setChecked(m.plus_a_filter)
        self.w["short_allele_dominance"].setChecked(m.short_allele_dominance)
        self.w["project_1bp_rescue"].setChecked(m.project_1bp_rescue)

    def _save(self):
        nm = self.w["name"].text().strip() or "Method"
        m = AnalysisMethod(name=nm)
        m.min_height = {d: float(self.w["h_" + d].value()) for d in DYE_COLOURS}
        for k in (
            "size_std_min_height",
            "min_fwhm",
            "min_het_ratio",
            "stutter_default",
            "pullup_ratio",
            "sq_pass",
            "sq_low",
            "gq_pass",
            "gq_low",
        ):
            setattr(m, k, float(self.w[k].value()))
        m.sizing_method = self.w["sizing_method"].currentText()
        m.baseline_method = self.w["baseline_method"].currentText()
        m.baseline_window = int(self.w["baseline_window"].value())
        m.smoothing = self.w["smoothing"].currentText()
        m.ploidy = int(self.w["ploidy"].value())
        m.calling_mode = self.w["calling_mode"].currentText()
        m.crosstalk_mode = self.w["crosstalk_mode"].currentText()
        m.stutter_filter = self.w["stutter_filter"].isChecked()
        m.plus_a_filter = self.w["plus_a_filter"].isChecked()
        m.short_allele_dominance = self.w["short_allele_dominance"].isChecked()
        m.project_1bp_rescue = self.w["project_1bp_rescue"].isChecked()
        m.description = getattr(self, "_cur_desc", "") if nm == (self.list.currentItem().text() if self.list.currentItem() else "") else ""
        self.ar.save_method(m)
        self._fill(nm)
        self.changed.emit()


class LibraryManager(QDialog):
    """Combined manager for Panels & Bins, Size Standards, and Analysis Methods."""

    changed = Signal()

    def __init__(self, archive: Archive, project_id_fn=None, tab: int = 0, parent=None):
        super().__init__(parent)
        configure_resizable_window(self)
        self.setWindowTitle("Panel & Method Manager")
        self.setWindowIcon(app_icon())
        self.setMinimumSize(0, 0)
        clamp_window_to_screen(self, 1160, 720)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(12, 12, 12, 12)
        self.tabs = QTabWidget()
        self.pm = PanelManager(archive, project_id_fn)
        self.ss = SizeStandardEditor(archive)
        self.me = MethodEditor(archive)
        self.tabs.addTab(self.pm, "Panels && Bins")
        self.tabs.addTab(self.ss, "Size Standards")
        self.tabs.addTab(self.me, "Analysis Methods")
        self.tabs.setCurrentIndex(tab)
        for w in (self.pm, self.ss, self.me):
            w.changed.connect(self.changed.emit)
        lay.addWidget(self.tabs, 1)
        self.btn_done = QPushButton("Done")
        self.btn_done.setObjectName("PrimaryButton")
        self.btn_done.clicked.connect(self.accept)
        lay.addWidget(self.btn_done, alignment=Qt.AlignRight)

    def set_embedded(self, embedded: bool):
        if hasattr(self, "btn_done"):
            self.btn_done.setVisible(not bool(embedded))

    def apply_appearance(self, _prefs=None):
        """Live-refresh PanelVisualMap, method info card accent, and dye colors on theme/accent switch."""
        tok = active_theme_tokens()
        if hasattr(self, "pm"):
            self.pm.vmap.update()
            self.pm._show_markers()
        if hasattr(self, "me") and hasattr(self.me, "method_info_lbl"):
            self.me.method_info_lbl.setStyleSheet(
                f"background-color: {tok['accent_tint']}; color: {tok['text']}; "
                f"border: 1px solid {tok['border']}; border-left: 3px solid {tok['accent']}; "
                f"border-radius: 5px; padding: 7px 10px; font-size: 11.5px;"
            )
