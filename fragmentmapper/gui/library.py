"""Panel Manager and library editors (marker panels, bins, size standards, analysis methods)."""
from __future__ import annotations

import json
import os
from typing import Optional

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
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
    QListWidget,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from ..core.analysis import AnalysisMethod, auto_bins
from ..core.archive import Archive
from ..core.panels import (
    DYE_COLOURS,
    Bin,
    Marker,
    Panel,
    attach_bins,
    read_bins,
    read_panels,
    write_bins,
    write_panels,
)
from ..core.sizing import SIZING_METHODS
from .common import app_icon, dye_qcolor

MARKER_COLS = ["Marker", "Dye", "Min (bp)", "Max (bp)", "Repeat", "Stutter Ratio", "Control Alleles"]
BIN_COLS = ["Allele", "Size (bp)", "Left (-bp)", "Right (+bp)", "Virtual"]


class PanelManager(QWidget):
    changed = Signal()

    def __init__(self, archive: Archive, project_id_fn=None, parent=None):
        super().__init__(parent)
        self.ar = archive
        self.project_id_fn = project_id_fn
        self.panels = self.ar.panels()
        self.cur: Optional[Panel] = None

        lay = QVBoxLayout(self)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(10)

        bl = QHBoxLayout()
        b_imp = QPushButton("Import Panels + Bins (.txt)...")
        b_imp.setObjectName("PrimaryButton")
        b_imp.clicked.connect(self.import_kit)
        bl.addWidget(b_imp)

        for text, fn in (
            ("Export Panels + Bins (.txt)...", self.export_kit),
            ("New Panel", self.new_panel),
            ("Delete Panel", self.delete_panel),
        ):
            b = QPushButton(text)
            b.clicked.connect(fn)
            bl.addWidget(b)
        bl.addStretch()
        lay.addLayout(bl)

        split = QSplitter(Qt.Horizontal)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabels(["Kit / Panel"])
        self.tree.setMinimumWidth(220)
        self.tree.setMaximumWidth(280)
        self.tree.currentItemChanged.connect(self._select_panel)
        split.addWidget(self.tree)

        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(10, 0, 0, 0)
        rl.setSpacing(8)
        rl.addWidget(QLabel("<b>Markers</b> <span style='color:#64748B;'>(click any cell to edit)</span>"))

        self.mt = QTableWidget(0, len(MARKER_COLS))
        self.mt.setAlternatingRowColors(True)
        self.mt.verticalHeader().setDefaultSectionSize(26)
        self.mt.verticalHeader().setVisible(False)
        self.mt.setHorizontalHeaderLabels(MARKER_COLS)
        self.mt.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.mt.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.mt.currentCellChanged.connect(lambda r, *_: self._show_bins(r))
        self.mt.itemChanged.connect(self._marker_edited)
        rl.addWidget(self.mt, 2)

        mb = QHBoxLayout()
        for text, fn in (("Add Marker", self.add_marker), ("Delete Marker", self.del_marker)):
            b = QPushButton(text)
            b.clicked.connect(fn)
            mb.addWidget(b)
        mb.addStretch()
        rl.addLayout(mb)

        self.bin_label = QLabel("<b>Allele Bins</b>")
        rl.addWidget(self.bin_label)

        self.bt = QTableWidget(0, len(BIN_COLS))
        self.bt.setAlternatingRowColors(True)
        self.bt.verticalHeader().setDefaultSectionSize(26)
        self.bt.verticalHeader().setVisible(False)
        self.bt.setHorizontalHeaderLabels(BIN_COLS)
        self.bt.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
        self.bt.itemChanged.connect(self._bin_edited)
        rl.addWidget(self.bt, 3)

        bb = QHBoxLayout()
        for text, fn in (
            ("Add Bin", self.add_bin),
            ("Delete Bin(s)", self.del_bins),
            ("Shift Bins...", self.shift_bins),
            ("Auto-Bin from Current Project...", self.auto_bin),
        ):
            b = QPushButton(text)
            b.clicked.connect(fn)
            bb.addWidget(b)
        bb.addStretch()
        rl.addLayout(bb)

        split.addWidget(right)
        split.setStretchFactor(1, 1)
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
            f"<b>Allele Bins</b>" + (f" &mdash; <span style='color:#2563EB;'>{m.name}</span> ({len(m.bins)} bins)" if m else "")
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

    def import_kit(self):
        pf, _ = QFileDialog.getOpenFileName(self, "Import Panels File (*_Panels.txt)", "", "Text (*.txt);;All (*)")
        if not pf:
            return
        guess = pf.replace("_Panels", "_Bins").replace("_panels", "_bins")
        bf, _ = QFileDialog.getOpenFileName(
            self,
            "Import Bins File (*_Bins.txt, Cancel if None)",
            guess if os.path.exists(guess) else os.path.dirname(pf),
            "Text (*.txt);;All (*)",
        )
        try:
            panels = read_panels(pf)
            if bf:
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
        kit_panels = [p for p in self.panels.values() if p.kit == self.cur.kit]
        base, _ = QFileDialog.getSaveFileName(
            self,
            "Export Panels (Bins File Written Alongside)",
            f"{self.cur.kit or 'Kit'}_Panels.txt",
            "Text (*.txt)",
        )
        if not base:
            return
        write_panels(kit_panels, base)
        bpath = base.replace("_Panels", "_Bins") if "_Panels" in base else base[:-4] + "_Bins.txt"
        write_bins(kit_panels, bpath)
        QMessageBox.information(self, "Panels Exported", f"Written:\n• {base}\n• {bpath}")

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
        m = self._marker()
        if m and QMessageBox.question(self, "Delete Marker", f"Delete marker {m.name}?") == QMessageBox.Yes:
            self.cur.markers.remove(m)
            self._save()
            self._show_markers()

    def add_bin(self):
        m = self._marker()
        if not m:
            return
        size = (m.bins[-1].size + m.repeat) if m.bins else m.min_bp + m.repeat
        m.bins.append(Bin(f"{round(size)}", size))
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


class SizeStandardEditor(QWidget):
    changed = Signal()

    def __init__(self, archive: Archive, parent=None):
        super().__init__(parent)
        self.ar = archive
        lay = QHBoxLayout(self)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(16)
        self.list = QListWidget()
        self.list.setMaximumWidth(260)
        self.list.currentTextChanged.connect(self._show)
        lay.addWidget(self.list, 1)

        form = QVBoxLayout()
        f = QFormLayout()
        f.setSpacing(10)
        self.name = QLineEdit()
        self.dye = QComboBox()
        self.dye.addItems(DYE_COLOURS)
        self.sizes = QLineEdit()
        f.addRow("Standard Name:", self.name)
        f.addRow("Dye Channel:", self.dye)
        f.addRow("Fragment Sizes (nt, comma-separated):", self.sizes)
        form.addLayout(f)

        b = QPushButton("Save Size Standard")
        b.setObjectName("PrimaryButton")
        b.clicked.connect(self._save)
        form.addWidget(b, alignment=Qt.AlignLeft)
        tip = QLabel(
            "<span style='color:#475569;'>Tip: To exclude fragments masked by primer peaks or showing anomalous "
            "mobility (e.g. the 250 nt fragment in 500-nt ladders), edit the list and save under a new name.</span>"
        )
        tip.setWordWrap(True)
        form.addWidget(tip)
        form.addStretch()
        lay.addLayout(form, 2)
        self._fill()

    def _fill(self):
        self.list.clear()
        self.list.addItems(list(self.ar.size_standards()))
        if self.list.count():
            self.list.setCurrentRow(0)

    def _show(self, name):
        s = self.ar.size_standards().get(name)
        if s:
            self.name.setText(name)
            self.dye.setCurrentText(s["dye"])
            self.sizes.setText(", ".join(f"{v:g}" for v in s["sizes"]))

    def _save(self):
        try:
            sizes = [float(x) for x in self.sizes.text().replace(";", ",").split(",") if x.strip()]
        except ValueError:
            QMessageBox.warning(self, "Invalid Input", "Fragment sizes must be numbers.")
            return
        if len(sizes) < 4 or not self.name.text().strip():
            QMessageBox.warning(self, "Invalid Input", "Please provide a name and at least 4 fragment sizes.")
            return
        self.ar.save_size_standard(self.name.text().strip(), sizes, self.dye.currentText())
        self._fill()
        self.changed.emit()


class MethodEditor(QWidget):
    changed = Signal()

    def __init__(self, archive: Archive, parent=None):
        super().__init__(parent)
        self.ar = archive
        lay = QHBoxLayout(self)
        lay.setContentsMargins(12, 12, 12, 12)
        lay.setSpacing(16)
        self.list = QListWidget()
        self.list.setMaximumWidth(260)
        self.list.currentTextChanged.connect(self._show)
        lay.addWidget(self.list, 1)

        right = QVBoxLayout()
        cols_row = QHBoxLayout()
        f = QFormLayout()
        f.setSpacing(8)
        self.w = {}
        self.w["name"] = QLineEdit()
        f.addRow("Method Name:", self.w["name"])

        def spin(key, lo, hi, dec=2, step=0.05):
            sb = QDoubleSpinBox()
            sb.setRange(lo, hi)
            sb.setDecimals(dec)
            sb.setSingleStep(step)
            self.w[key] = sb
            return sb

        self.w["sizing_method"] = QComboBox()
        self.w["sizing_method"].addItems(SIZING_METHODS)
        self.w["smoothing"] = QComboBox()
        self.w["smoothing"].addItems(["none", "light", "heavy"])
        self.w["baseline_window"] = QSpinBox()
        self.w["baseline_window"].setRange(0, 2001)
        self.w["ploidy"] = QSpinBox()
        self.w["ploidy"].setRange(1, 8)
        self.w["stutter_filter"] = QCheckBox("Filter stutter peaks")

        f.addRow("Sizing Method:", self.w["sizing_method"])
        f.addRow("Size Standard Min Height (RFU):", spin("size_std_min_height", 1, 100000, 0, 10))
        f.addRow("Smoothing:", self.w["smoothing"])
        f.addRow("Baseline Window (scans, 0=off):", self.w["baseline_window"])
        f.addRow("Min Peak FWHM (scans):", spin("min_fwhm", 0, 50, 1, 0.5))
        f.addRow("Max Alleles per Marker (Ploidy):", self.w["ploidy"])
        f.addRow("Min Heterozygote Height Ratio:", spin("min_het_ratio", 0, 1))
        f.addRow("Stutter Filter:", self.w["stutter_filter"])
        f.addRow("Default Stutter Ratio:", spin("stutter_default", 0, 1))
        f.addRow("Spectral Pull-Up Ratio:", spin("pullup_ratio", 0, 1))
        f.addRow("SQ Pass Threshold (≥):", spin("sq_pass", 0, 1))
        f.addRow("SQ Low Threshold (<):", spin("sq_low", 0, 1))
        f.addRow("GQ Pass Threshold (≥):", spin("gq_pass", 0, 1))
        f.addRow("GQ Low Threshold (<):", spin("gq_low", 0, 1))
        cols_row.addLayout(f, 2)

        g = QGroupBox("Peak Amplitude Thresholds (RFU)")
        gl = QFormLayout(g)
        gl.setSpacing(8)
        for d in DYE_COLOURS:
            sb = QSpinBox()
            sb.setRange(1, 100000)
            self.w["h_" + d] = sb
            gl.addRow(d.capitalize() + ":", sb)
        cols_row.addWidget(g, 1)
        right.addLayout(cols_row)

        b = QPushButton("Save Analysis Method")
        b.setObjectName("PrimaryButton")
        b.clicked.connect(self._save)
        right.addWidget(b, alignment=Qt.AlignLeft)
        right.addStretch()
        lay.addLayout(right, 3)
        self._fill()

    def _fill(self):
        self.list.clear()
        self.list.addItems(list(self.ar.methods()))
        if self.list.count():
            self.list.setCurrentRow(0)

    def _show(self, name):
        m = self.ar.methods().get(name)
        if not m:
            return
        self.w["name"].setText(m.name)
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
        self.w["smoothing"].setCurrentText(m.smoothing)
        self.w["baseline_window"].setValue(m.baseline_window)
        self.w["ploidy"].setValue(m.ploidy)
        self.w["stutter_filter"].setChecked(m.stutter_filter)

    def _save(self):
        m = AnalysisMethod(name=self.w["name"].text().strip() or "Method")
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
        m.smoothing = self.w["smoothing"].currentText()
        m.baseline_window = int(self.w["baseline_window"].value())
        m.ploidy = int(self.w["ploidy"].value())
        m.stutter_filter = self.w["stutter_filter"].isChecked()
        self.ar.save_method(m)
        self._fill()
        self.changed.emit()


class LibraryManager(QDialog):
    """Combined manager for Panels & Bins, Size Standards, and Analysis Methods."""

    changed = Signal()

    def __init__(self, archive: Archive, project_id_fn=None, tab: int = 0, parent=None):
        super().__init__(parent)
        self.setWindowTitle("Panel & Method Manager")
        self.setWindowIcon(app_icon())
        self.resize(1160, 740)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(14, 14, 14, 14)
        tabs = QTabWidget()
        self.pm = PanelManager(archive, project_id_fn)
        self.ss = SizeStandardEditor(archive)
        self.me = MethodEditor(archive)
        tabs.addTab(self.pm, "Panels && Bins")
        tabs.addTab(self.ss, "Size Standards")
        tabs.addTab(self.me, "Analysis Methods")
        tabs.setCurrentIndex(tab)
        for w in (self.pm, self.ss, self.me):
            w.changed.connect(self.changed.emit)
        lay.addWidget(tabs, 1)
        b = QPushButton("Done")
        b.setObjectName("PrimaryButton")
        b.clicked.connect(self.accept)
        lay.addWidget(b, alignment=Qt.AlignRight)
