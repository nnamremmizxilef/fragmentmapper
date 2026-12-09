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
    QFrame,
    QHBoxLayout,
    QInputDialog,
    QLabel,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QScrollArea,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .common import app_icon
from .theme import active_theme_tokens

if TYPE_CHECKING:
    from .main_window import MainWindow


BUILTIN_SMART_FILTERS = [
    ("Recent 30 Days", {"date_preset": 2}),
    ("Unassigned Samples (0 Projects)", {"project_filter": "unassigned"}),
    ("Flagged Calls (GQ < Pass)", {"call_filter": "flagged"}),
    ("Off-Bin Calls (?)", {"call_filter": "offbin"}),
    ("Manually Edited Calls", {"call_filter": "edited"}),
]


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
        split.setChildrenCollapsible(False)
        split.setHandleWidth(6)

        # --- Left Filter Facets Sidebar (scrollable so short screens never clip buttons) ---
        sidebar_scroll = QScrollArea()
        sidebar_scroll.setWidgetResizable(True)
        sidebar_scroll.setFrameShape(QFrame.NoFrame)
        sidebar_scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        sidebar_scroll.setMinimumWidth(270)
        sidebar_scroll.setMaximumWidth(400)

        sidebar = QWidget()
        sidebar.setObjectName("SidebarPanel")
        sl = QVBoxLayout(sidebar)
        sl.setContentsMargins(12, 12, 12, 12)
        sl.setSpacing(8)

        sf_hdr = QLabel("SMART FILTERS")
        sf_hdr.setObjectName("SidebarTitle")
        sl.addWidget(sf_hdr)

        self.smart_cb = QComboBox()
        self.smart_cb.setToolTip("Apply a built-in or saved smart search filter")
        self.smart_cb.currentIndexChanged.connect(self._on_smart_filter_changed)
        sl.addWidget(self.smart_cb)

        sf_btns = QHBoxLayout()
        sf_btns.setSpacing(5)
        self.btn_save_sf = QPushButton("Save Filter...")
        self.btn_save_sf.setToolTip("Save the current search facets as a reusable Smart Filter")
        self.btn_save_sf.clicked.connect(lambda: self.save_smart_filter())
        self.btn_del_sf = QPushButton("Del")
        self.btn_del_sf.setToolTip("Delete the selected custom Smart Filter")
        self.btn_del_sf.setEnabled(False)
        self.btn_del_sf.clicked.connect(self.delete_smart_filter)
        sf_btns.addWidget(self.btn_save_sf, 1)
        sf_btns.addWidget(self.btn_del_sf)
        sl.addLayout(sf_btns)

        hdr = QLabel("SEARCH FACETS")
        hdr.setObjectName("SidebarTitle")
        sl.addWidget(hdr)

        form = QFormLayout()
        form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        form.setSpacing(6)
        form.setLabelAlignment(Qt.AlignLeft)

        self.text = QLineEdit()
        self.text.setPlaceholderText("Keywords (sample, file, well...)")
        self.text.setToolTip("Multi-keyword search across sample names, filenames, runs, plates, wells, and notes (space-separated AND tokens)")
        self.text.setClearButtonEnabled(True)
        self.text.returnPressed.connect(self.search)
        form.addRow("Keywords:", self.text)

        self.date_preset = QComboBox()
        self.date_preset.addItems(["All Dates", "Last 7 Days", "Last 30 Days", "This Year", "Custom Range"])
        self.date_preset.setToolTip("Filter archived trace files by acquisition run date")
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
        self.run_cb.setToolTip("Filter by capillary electrophoresis run name")
        form.addRow("Run:", self.run_cb)

        self.plate_cb = QComboBox()
        self.plate_cb.setToolTip("Filter by plate / container identifier")
        form.addRow("Plate:", self.plate_cb)

        self.inst_cb = QComboBox()
        self.inst_cb.setToolTip("Filter by electrophoresis instrument")
        form.addRow("Instrument:", self.inst_cb)

        self.proj_cb = QComboBox()
        self.proj_cb.setToolTip("Filter by project membership (including Unassigned samples in 0 projects)")
        form.addRow("Projects:", self.proj_cb)

        self.marker_cb = QComboBox()
        self.marker_cb.setEditable(True)
        self.marker_cb.setToolTip("Restrict genotype filters to a specific marker locus")
        form.addRow("Marker:", self.marker_cb)

        self.allele = QLineEdit()
        self.allele.setPlaceholderText("e.g. 126 or 110-130")
        self.allele.setToolTip("Find samples carrying an exact allele name (e.g. 126) or numeric size range (e.g. 110-130)")
        self.allele.setClearButtonEnabled(True)
        self.allele.returnPressed.connect(self.search)
        form.addRow("Allele / Range:", self.allele)

        self.call_filter = QComboBox()
        self.call_filter.addItem("Any Call Status", "any")
        self.call_filter.addItem("Flagged (GQ < Pass)", "flagged")
        self.call_filter.addItem("Off-Bin (?)", "offbin")
        self.call_filter.addItem("Manually Edited", "edited")
        self.call_filter.setToolTip("Filter samples by locus call quality status")
        form.addRow("Call Filter:", self.call_filter)

        sl.addLayout(form)
        for cb in (self.smart_cb, self.date_preset, self.run_cb, self.plate_cb, self.inst_cb, self.proj_cb, self.marker_cb, self.call_filter):
            cb.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
            cb.setMinimumContentsLength(5)
            cb.setMinimumWidth(0)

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
        tok = active_theme_tokens()
        self.summary_lbl = QLabel()
        self.summary_lbl.setStyleSheet(f"color: {tok['text_secondary']}; font-weight: 500;")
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
        self.t.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.t.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.t.setSortingEnabled(True)
        self.t.selectionModel().selectionChanged.connect(lambda *_: self._update_sel_summary())
        rl.addWidget(self.t, 1)

        bl = QHBoxLayout()
        self.sel_info = QLabel("0 selected")
        self.sel_info.setStyleSheet(f"color: {tok['text_muted']};")
        bl.addWidget(self.sel_info)
        bl.addStretch()

        b_imp = QPushButton("Import Folder...")
        b_imp.setToolTip("Recursively index all .fsa/.hid trace files inside a folder into the local SQLite archive")
        b_imp.clicked.connect(self._bulk_import_and_refresh)
        bl.addWidget(b_imp)

        b_new_proj = QPushButton("New Project...")
        b_new_proj.setToolTip("Create a new project containing the selected archive rows")
        b_new_proj.clicked.connect(self.create_project_from_selected)
        bl.addWidget(b_new_proj)

        b_add = QPushButton("Add to Project")
        b_add.setObjectName("PrimaryButton")
        b_add.setToolTip("Add the selected archive rows to the currently open project")
        b_add.clicked.connect(self.add_to_current)
        bl.addWidget(b_add)
        rl.addLayout(bl)

        sidebar_scroll.setWidget(sidebar)
        split.addWidget(sidebar_scroll)
        split.addWidget(right)
        split.setStretchFactor(1, 1)
        lay.addWidget(split)

        self._last_rows = []
        self._populate_facets()
        self._populate_smart_filters()
        self.search()

    def apply_appearance(self, _prefs=None):
        tok = active_theme_tokens()
        if hasattr(self, "summary_lbl"):
            self.summary_lbl.setStyleSheet(f"color: {tok['text_secondary']}; font-weight: 500;")
        if hasattr(self, "sel_info"):
            self.sel_info.setStyleSheet(f"color: {tok['text_muted']};")

    def _populate_smart_filters(self, select_name: str = ""):
        self.smart_cb.blockSignals(True)
        self.smart_cb.clear()
        self.smart_cb.addItem("(Custom / Manual Search)", None)
        for nm, cfg in BUILTIN_SMART_FILTERS:
            self.smart_cb.addItem(f"★ {nm}", {"name": nm, "builtin": True, "cfg": dict(cfg)})
        saved = self.ar.saved_archive_filters()
        if saved:
            self.smart_cb.insertSeparator(self.smart_cb.count())
            for item in saved:
                if isinstance(item, dict) and item.get("name"):
                    self.smart_cb.addItem(
                        str(item["name"]),
                        {"name": str(item["name"]), "builtin": False, "cfg": dict(item.get("cfg", {}))},
                    )
        if select_name:
            for idx in range(self.smart_cb.count()):
                d = self.smart_cb.itemData(idx)
                if isinstance(d, dict) and d.get("name") == select_name:
                    self.smart_cb.setCurrentIndex(idx)
                    break
        self.smart_cb.blockSignals(False)
        d_cur = self.smart_cb.currentData()
        self.btn_del_sf.setEnabled(isinstance(d_cur, dict) and not d_cur.get("builtin", True))

    def _current_filter_dict(self) -> dict:
        return {
            "text": self.text.text().strip(),
            "date_preset": int(self.date_preset.currentIndex()),
            "d_from": self.d_from.date().toString("yyyy-MM-dd"),
            "d_to": self.d_to.date().toString("yyyy-MM-dd"),
            "run_name": self.run_cb.currentData() or "",
            "container": self.plate_cb.currentData() or "",
            "instrument": self.inst_cb.currentData() or "",
            "project_filter": self.proj_cb.currentData() or "any",
            "marker": self.marker_cb.currentText().strip(),
            "allele": self.allele.text().strip(),
            "call_filter": self.call_filter.currentData() or "any",
        }

    def _apply_filter_dict(self, cfg: dict):
        self.text.setText(str(cfg.get("text", "")))
        dp = int(cfg.get("date_preset", 0))
        self.date_preset.setCurrentIndex(max(0, min(4, dp)))
        if cfg.get("d_from"):
            qdf = QDate.fromString(str(cfg["d_from"]), "yyyy-MM-dd")
            if qdf.isValid():
                self.d_from.setDate(qdf)
        if cfg.get("d_to"):
            qdt = QDate.fromString(str(cfg["d_to"]), "yyyy-MM-dd")
            if qdt.isValid():
                self.d_to.setDate(qdt)
        self._on_date_preset(self.date_preset.currentIndex())

        for cb, key, default in (
            (self.run_cb, "run_name", ""),
            (self.plate_cb, "container", ""),
            (self.inst_cb, "instrument", ""),
            (self.proj_cb, "project_filter", "any"),
            (self.call_filter, "call_filter", "any"),
        ):
            want = cfg.get(key, default)
            idx = cb.findData(want)
            cb.setCurrentIndex(idx if idx >= 0 else 0)
        self.marker_cb.setCurrentText(str(cfg.get("marker", "")))
        self.allele.setText(str(cfg.get("allele", "")))
        self.search()

    def _on_smart_filter_changed(self, _idx: int):
        data = self.smart_cb.currentData()
        self.btn_del_sf.setEnabled(isinstance(data, dict) and not data.get("builtin", True))
        if isinstance(data, dict):
            self._apply_filter_dict(data.get("cfg", {}))

    def save_smart_filter(self, name: str = ""):
        if not name:
            name, ok = QInputDialog.getText(self, "Save Smart Filter", "Smart filter name:")
            if not ok or not name.strip():
                return
        nm = name.strip()
        cfg = self._current_filter_dict()
        saved = [f for f in self.ar.saved_archive_filters() if isinstance(f, dict) and f.get("name") != nm]
        saved.append({"name": nm, "cfg": cfg})
        self.ar.save_archive_filters(saved)
        self._populate_smart_filters(select_name=nm)

    def delete_smart_filter(self):
        data = self.smart_cb.currentData()
        if not isinstance(data, dict) or data.get("builtin", True):
            return
        nm = data.get("name", "")
        saved = [f for f in self.ar.saved_archive_filters() if isinstance(f, dict) and f.get("name") != nm]
        self.ar.save_archive_filters(saved)
        self._populate_smart_filters()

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
        self.smart_cb.blockSignals(True)
        self.smart_cb.setCurrentIndex(0)
        self.smart_cb.blockSignals(False)
        self.btn_del_sf.setEnabled(False)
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
