"""Multi-faceted Archive Browser for querying large historical .fsa collections."""
from __future__ import annotations

import csv
import datetime as _dt
from typing import TYPE_CHECKING

from PySide6.QtCore import QDate, Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QDateEdit,
    QDialog,
    QFileDialog,
    QFormLayout,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .common import app_icon

if TYPE_CHECKING:
    from .main_window import MainWindow


class ArchiveBrowser(QDialog):
    def __init__(self, main: "MainWindow"):
        super().__init__(main)
        self.main = main
        self.ar = main.ar
        self.setWindowTitle("Archive Browser")
        self.setWindowIcon(app_icon())
        self.resize(1320, 720)

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        split = QSplitter(Qt.Horizontal)

        # --- Left Filter Facets Sidebar ---
        sidebar = QWidget()
        sidebar.setObjectName("SidebarPanel")
        sidebar.setMinimumWidth(265)
        sidebar.setMaximumWidth(320)
        sl = QVBoxLayout(sidebar)
        sl.setContentsMargins(12, 12, 12, 12)
        sl.setSpacing(8)

        hdr = QLabel("SEARCH FACETS")
        hdr.setObjectName("SidebarTitle")
        sl.addWidget(hdr)

        form = QFormLayout()
        form.setSpacing(7)
        form.setLabelAlignment(Qt.AlignLeft)

        self.text = QLineEdit()
        self.text.setPlaceholderText("Keywords (sample, file, well...)")
        self.text.setClearButtonEnabled(True)
        self.text.returnPressed.connect(self.search)
        form.addRow("Keywords:", self.text)

        self.date_preset = QComboBox()
        self.date_preset.addItems(["All Dates", "Last 7 Days", "Last 30 Days", "This Year", "Custom Range"])
        self.date_preset.currentIndexChanged.connect(self._on_date_preset)
        form.addRow("Run Date:", self.date_preset)

        self.d_from = QDateEdit()
        self.d_from.setCalendarPopup(True)
        self.d_from.setDisplayFormat("yyyy-MM-dd")
        self.d_from.setDate(QDate.currentDate().addMonths(-1))
        self.d_to = QDateEdit()
        self.d_to.setCalendarPopup(True)
        self.d_to.setDisplayFormat("yyyy-MM-dd")
        self.d_to.setDate(QDate.currentDate())
        self.d_from.setEnabled(False)
        self.d_to.setEnabled(False)
        form.addRow("From:", self.d_from)
        form.addRow("To:", self.d_to)

        self.run_cb = QComboBox()
        form.addRow("Run:", self.run_cb)

        self.plate_cb = QComboBox()
        form.addRow("Plate:", self.plate_cb)

        self.inst_cb = QComboBox()
        form.addRow("Instrument:", self.inst_cb)

        self.proj_cb = QComboBox()
        form.addRow("Projects:", self.proj_cb)

        self.marker_cb = QComboBox()
        self.marker_cb.setEditable(True)
        form.addRow("Marker:", self.marker_cb)

        self.allele = QLineEdit()
        self.allele.setPlaceholderText("e.g. 126 or 110-130")
        self.allele.setClearButtonEnabled(True)
        self.allele.returnPressed.connect(self.search)
        form.addRow("Allele / Range:", self.allele)

        self.call_filter = QComboBox()
        self.call_filter.addItem("Any Call Status", "any")
        self.call_filter.addItem("Flagged (GQ < Pass)", "flagged")
        self.call_filter.addItem("Off-Bin (?)", "offbin")
        self.call_filter.addItem("Manually Edited", "edited")
        form.addRow("Call Filter:", self.call_filter)

        sl.addLayout(form)

        btn_search = QPushButton("Search Archive")
        btn_search.setObjectName("PrimaryButton")
        btn_search.setDefault(True)
        btn_search.clicked.connect(self.search)
        sl.addWidget(btn_search)

        btn_reset = QPushButton("Reset Filters")
        btn_reset.clicked.connect(self.reset_filters)
        sl.addWidget(btn_reset)
        sl.addStretch()

        # --- Right Results Area ---
        right = QWidget()
        rl = QVBoxLayout(right)
        rl.setContentsMargins(12, 12, 12, 12)
        rl.setSpacing(8)

        top_bar = QHBoxLayout()
        self.summary_lbl = QLabel()
        self.summary_lbl.setStyleSheet("color: #515154; font-weight: 500;")
        top_bar.addWidget(self.summary_lbl)
        top_bar.addStretch()
        b_exp = QPushButton("Export Results (.csv)...")
        b_exp.clicked.connect(self.export_csv)
        top_bar.addWidget(b_exp)
        rl.addLayout(top_bar)

        self.cols = [
            "Sample File",
            "Sample Name",
            "Run Date",
            "Run",
            "Plate",
            "Well",
            "Instrument",
            "Ch",
            "Projects",
            "Location",
        ]
        self.t = QTableWidget(0, len(self.cols))
        self.t.setAlternatingRowColors(True)
        self.t.verticalHeader().setDefaultSectionSize(25)
        self.t.verticalHeader().setVisible(False)
        self.t.horizontalHeader().setStretchLastSection(True)
        self.t.setHorizontalHeaderLabels(self.cols)
        self.t.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.t.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.t.setSortingEnabled(True)
        self.t.selectionModel().selectionChanged.connect(lambda *_: self._update_sel_summary())
        rl.addWidget(self.t, 1)

        bl = QHBoxLayout()
        self.sel_info = QLabel("0 selected")
        self.sel_info.setStyleSheet("color: #6E6E73;")
        bl.addWidget(self.sel_info)
        bl.addStretch()

        b_imp = QPushButton("Import Folder into Archive...")
        b_imp.clicked.connect(self._bulk_import_and_refresh)
        bl.addWidget(b_imp)

        b_new_proj = QPushButton("New Project from Selected...")
        b_new_proj.clicked.connect(self.create_project_from_selected)
        bl.addWidget(b_new_proj)

        b_add = QPushButton("Add Selected to Current Project")
        b_add.setObjectName("PrimaryButton")
        b_add.clicked.connect(self.add_to_current)
        bl.addWidget(b_add)
        rl.addLayout(bl)

        split.addWidget(sidebar)
        split.addWidget(right)
        split.setStretchFactor(1, 1)
        lay.addWidget(split)

        self._last_rows = []
        self._populate_facets()
        self.search()

    def _populate_facets(self):
        facets = self.ar.archive_facets()
        for cb, items, all_txt in (
            (self.run_cb, facets["runs"], "All Runs"),
            (self.plate_cb, facets["plates"], "All Plates"),
            (self.inst_cb, facets["instruments"], "All Instruments"),
        ):
            cb.clear()
            cb.addItem(all_txt, "")
            for it in items:
                cb.addItem(it, it)

        self.proj_cb.clear()
        self.proj_cb.addItem("All Archived Samples", "any")
        self.proj_cb.addItem("Unassigned (In 0 Projects)", "unassigned")
        for p in self.ar.projects():
            self.proj_cb.addItem(f"In Project: {p['name']}", str(p["id"]))

        self.marker_cb.clear()
        self.marker_cb.addItem("")
        for m in facets["markers"]:
            self.marker_cb.addItem(m)

    def _on_date_preset(self, idx: int):
        custom = idx == 4
        self.d_from.setEnabled(custom)
        self.d_to.setEnabled(custom)

    def _date_bounds(self):
        idx = self.date_preset.currentIndex()
        today = _dt.date.today()
        if idx == 0:
            return "", ""
        if idx == 1:
            return (today - _dt.timedelta(days=7)).isoformat(), ""
        if idx == 2:
            return (today - _dt.timedelta(days=30)).isoformat(), ""
        if idx == 3:
            return f"{today.year}-01-01", ""
        return self.d_from.date().toString("yyyy-MM-dd"), self.d_to.date().toString("yyyy-MM-dd")

    def reset_filters(self):
        self.text.clear()
        self.date_preset.setCurrentIndex(0)
        self.run_cb.setCurrentIndex(0)
        self.plate_cb.setCurrentIndex(0)
        self.inst_cb.setCurrentIndex(0)
        self.proj_cb.setCurrentIndex(0)
        self.marker_cb.setCurrentText("")
        self.allele.clear()
        self.call_filter.setCurrentIndex(0)
        self.search()

    def search(self):
        d_from, d_to = self._date_bounds()
        rows = self.ar.search_samples(
            text=self.text.text().strip(),
            date_from=d_from,
            date_to=d_to,
            marker=self.marker_cb.currentText().strip(),
            allele=self.allele.text().strip(),
            run_name=self.run_cb.currentData() or "",
            container=self.plate_cb.currentData() or "",
            instrument=self.inst_cb.currentData() or "",
            project_filter=self.proj_cb.currentData() or "any",
            call_filter=self.call_filter.currentData() or "any",
        )
        self._last_rows = rows
        self.t.setSortingEnabled(False)
        self.t.setRowCount(len(rows))
        runs_seen = set()
        for i, r in enumerate(rows):
            if r["run_name"]:
                runs_seen.add(r["run_name"])
            vals = [
                r["file_name"],
                r["sample_name"],
                (r["run_start"] or "").replace("T", " "),
                r["run_name"],
                r["container"],
                r["well"],
                r["instrument"],
                str(r["n_dyes"] or ""),
                str(r["n_projects"] if "n_projects" in r.keys() else ""),
                r["path"],
            ]
            for c, v in enumerate(vals):
                it = QTableWidgetItem(str(v or ""))
                it.setData(Qt.UserRole, r["id"])
                self.t.setItem(i, c, it)
        self.t.setSortingEnabled(True)
        self.t.resizeColumnsToContents()
        self.summary_lbl.setText(
            f"Showing {len(rows):,} of {self.ar.count_samples():,} archived trace files  ·  "
            f"{len(runs_seen):,} run(s)"
            + ("  (capped at 5,000)" if len(rows) >= 5000 else "")
        )
        self._update_sel_summary()

    def _selected_ids(self):
        return sorted({self.t.item(i.row(), 0).data(Qt.UserRole) for i in self.t.selectionModel().selectedRows()})

    def _update_sel_summary(self):
        n = len(self.t.selectionModel().selectedRows()) if self.t.selectionModel() else 0
        self.sel_info.setText(f"{n:,} row(s) selected")

    def _bulk_import_and_refresh(self):
        self.main.bulk_import()
        self._populate_facets()
        self.search()

    def export_csv(self):
        if not self._last_rows:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export Archive Search Results", "archive_results.csv", "CSV (*.csv)")
        if not path:
            return
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(self.cols)
            for row_i in range(self.t.rowCount()):
                w.writerow([self.t.item(row_i, c).text() for c in range(self.t.columnCount())])
        QMessageBox.information(self, "Exported", f"Exported {self.t.rowCount():,} rows to {path}")

    def create_project_from_selected(self):
        ids = self._selected_ids() or [r["id"] for r in self._last_rows]
        if not ids:
            return
        name, ok = QInputDialog.getText(self, "New Project from Archive", f"Project name ({len(ids)} samples):")
        if not ok or not name.strip():
            return
        try:
            pid = self.ar.create_project(name.strip())
        except Exception as e:
            QMessageBox.warning(self, "New Project", str(e))
            return
        panel, std, method = self.main._defaults()
        self.ar.add_to_project(pid, ids, panel, std, method)
        self.main.refresh_projects()
        self.main.open_project(pid)
        self.accept()

    def add_to_current(self):
        if not self.main._need_project():
            return
        ids = self._selected_ids()
        if not ids:
            QMessageBox.information(self, "Select Samples", "Select one or more rows in the table first.")
            return
        panel, std, method = self.main._defaults()
        n = self.ar.add_to_project(self.main.pid, ids, panel, std, method)
        self.main.sm.load(self.main.pid)
        self.main.refresh_projects()
        QMessageBox.information(self, "Samples Added", f"{n} sample(s) added to the current project.")
