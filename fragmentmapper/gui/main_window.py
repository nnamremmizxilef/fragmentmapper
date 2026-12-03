"""Main window: macOS-style project sidebar, Samples tab, and Genotypes tab."""
from __future__ import annotations

import json
import os
import shutil
from typing import List, Optional

from PySide6.QtCore import QSettings, QSize, Qt, QTimer
from PySide6.QtGui import QAction, QKeySequence, QUndoStack
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDialog,
    QFileDialog,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMainWindow,
    QMessageBox,
    QProgressDialog,
    QPushButton,
    QSplitter,
    QTableView,
    QTableWidget,
    QTableWidgetItem,
    QTabWidget,
    QToolBar,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from .. import __version__
from ..core.archive import Archive
from ..core.mockdata import load_demo_project
from ..core.project import ProjectAnalyser
from ..core.tables import read_genotype_table, write_genotype_table
from .common import Worker, app_icon, app_pixmap, icon
from .library import LibraryManager
from .models import ComboDelegate, GenotypesModel, SamplesModel, SortFilterProxy, sample_type_items
from .plotwindow import PlotWindow
from .sizematch import SizeMatchEditor


class MainWindow(QMainWindow):
    def __init__(self, archive: Archive):
        super().__init__()
        self.ar = archive
        self.an = ProjectAnalyser(archive)
        self.pid: Optional[int] = None
        self.undo = QUndoStack(self)
        self.plot_windows: List[PlotWindow] = []
        self.setWindowIcon(app_icon())
        self.resize(1440, 880)
        self._build()
        self.refresh_projects()
        last = self.ar.setting("last_project")
        if last is not None:
            self.open_project(last)
        self._update_title()

    # -------------------------------------------------------------- ui
    def _build(self):
        mb = self.menuBar()

        def act(menu, text, fn, key=None, ic=None):
            a = QAction(text, self)
            if key:
                a.setShortcut(QKeySequence(key))
            if ic:
                a.setIcon(icon(ic))
            a.triggered.connect(fn)
            menu.addAction(a)
            return a

        f = mb.addMenu("&File")
        act(f, "New Project...", self.new_project, "Ctrl+N")
        act(f, "Load Demo Project (Mock Data)", self.load_demo, "Ctrl+Shift+D", "plot")
        act(f, "Rename Project...", self.rename_project)
        act(f, "Delete Project...", self.delete_project)
        f.addSeparator()
        self.a_add = act(f, "Add Samples...", self.add_samples, "Ctrl+K", "add")
        act(f, "Add Folder to Project...", self.add_folder)
        f.addSeparator()
        act(f, "Import Folder into Archive (Bulk)...", self.bulk_import)
        act(f, "Import GeneMapper Genotypes Table (Historical)...", self.import_gm_table)
        f.addSeparator()
        self.a_export = act(f, "Export Genotypes Table...", self.export_table, "Ctrl+E", "export")
        act(f, "Export Sample Files (Original .fsa)...", self.export_fsa)
        f.addSeparator()
        act(f, "Change Archive Location...", self.change_archive)
        act(f, "Quit", self.close, "Ctrl+Q")

        e = mb.addMenu("&Edit")
        ua, ra = self.undo.createUndoAction(self, "Undo"), self.undo.createRedoAction(self, "Redo")
        ua.setShortcut(QKeySequence.Undo)
        ra.setShortcut(QKeySequence.Redo)
        e.addAction(ua)
        e.addAction(ra)
        e.addSeparator()
        act(e, "Fill Down", self.fill_down, "Ctrl+D")
        act(e, "Remove Selected Samples from Project", self.remove_samples)

        an = mb.addMenu("&Analysis")
        self.a_analyse = act(an, "Analyze", self.analyse, "Ctrl+R", "analyse")
        act(an, "Re-analyze All (Redo Automatic Sizing)", lambda: self.analyse(force=True))
        self.a_plot = act(an, "Display Plots", self.plot_selected, "Ctrl+L", "plot")
        self.a_size = act(an, "Size Match Editor", self.size_match, "Ctrl+M", "sizematch")

        t = mb.addMenu("&Tools")
        self.a_panels = act(t, "Panel Manager", lambda: self.library(0), "Ctrl+J", "panels")
        act(t, "Size Standards...", lambda: self.library(1))
        act(t, "Analysis Methods...", lambda: self.library(2))
        self.a_archive = act(t, "Archive Browser", self.archive_browser, "Ctrl+F", "search")
        act(t, "Audit Trail...", self.audit_trail)

        h = mb.addMenu("&Help")
        act(h, "About FragmentMapper", self.about)

        # Clean macOS-style toolbar with icon + label
        tb = QToolBar("Main")
        tb.setMovable(False)
        tb.setIconSize(QSize(18, 18))
        tb.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)

        tb.addAction(self.a_add)

        # Prominent emerald Analyze button (familiar GeneMapper green action)
        self.btn_analyse = QToolButton()
        self.btn_analyse.setObjectName("AnalyzeToolBtn")
        self.btn_analyse.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.btn_analyse.setIcon(icon("analyse_white"))
        self.btn_analyse.setText("Analyze")
        self.btn_analyse.setToolTip("Run size calibration and allele calling (Ctrl+R)")
        self.btn_analyse.clicked.connect(lambda: self.analyse(False))
        tb.addWidget(self.btn_analyse)

        tb.addSeparator()
        for a in (self.a_plot, self.a_size, self.a_panels, self.a_archive, self.a_export):
            tb.addAction(a)

        spacer = QWidget()
        spacer.setSizePolicy(spacer.sizePolicy().Policy.Expanding, spacer.sizePolicy().Policy.Preferred)
        tb.addWidget(spacer)

        lbl_cols = QLabel("Ploidy columns:")
        lbl_cols.setStyleSheet("color: #475569; font-weight: 500; padding-right: 4px;")
        tb.addWidget(lbl_cols)
        self.n_alleles = QComboBox()
        self.n_alleles.addItems(["2 alleles", "4 alleles", "6 alleles"])
        self.n_alleles.currentIndexChanged.connect(lambda _: self.refresh_genotypes())
        tb.addWidget(self.n_alleles)
        self.addToolBar(tb)

        # Main horizontal splitter: sleek macOS sidebar + main workspace
        main_split = QSplitter(Qt.Horizontal)
        main_split.setChildrenCollapsible(False)

        sidebar = QWidget()
        sidebar.setObjectName("SidebarPanel")
        sidebar.setMinimumWidth(225)
        sidebar.setMaximumWidth(290)
        dl = QVBoxLayout(sidebar)
        dl.setContentsMargins(12, 14, 12, 12)
        dl.setSpacing(8)

        # Brand header inside sidebar
        brand_row = QHBoxLayout()
        brand_ic = QLabel()
        pm = app_pixmap(28)
        pm.setDevicePixelRatio(2)
        brand_ic.setPixmap(pm)
        brand_ic.setFixedSize(28, 28)
        brand_row.addWidget(brand_ic)
        brand_txt = QLabel("<b>FragmentMapper</b>")
        brand_txt.setStyleSheet("font-size: 14px; color: #0F172A;")
        brand_row.addWidget(brand_txt)
        brand_row.addStretch()
        dl.addLayout(brand_row)

        proj_hdr = QLabel("PROJECTS")
        proj_hdr.setObjectName("SidebarTitle")
        dl.addWidget(proj_hdr)

        self.proj_list = QListWidget()
        self.proj_list.setObjectName("SidebarList")
        self.proj_list.itemClicked.connect(lambda it: self.open_project(it.data(Qt.UserRole)))
        dl.addWidget(self.proj_list, 1)

        btn_new = QPushButton("+  New Project")
        btn_new.setObjectName("PrimaryButton")
        btn_new.clicked.connect(self.new_project)
        dl.addWidget(btn_new)

        btn_demo = QPushButton("Load Demo Project")
        btn_demo.setToolTip(
            "Generate an offline 8-sample microsatellite demo project with mock .fsa traces, "
            "panels/bins, QC edge cases, and historical GeneMapper calls (Ctrl+Shift+D)"
        )
        btn_demo.clicked.connect(self.load_demo)
        dl.addWidget(btn_demo)

        ar_card = QFrame()
        ar_card.setObjectName("ArchiveCard")
        ar_lay = QVBoxLayout(ar_card)
        ar_lay.setContentsMargins(10, 8, 10, 8)
        self.archive_label = QLabel()
        self.archive_label.setWordWrap(True)
        self.archive_label.setStyleSheet("color: #475569; font-size: 11px;")
        ar_lay.addWidget(self.archive_label)
        dl.addWidget(ar_card)

        main_split.addWidget(sidebar)

        # Right workspace area
        workspace = QWidget()
        wl = QVBoxLayout(workspace)
        wl.setContentsMargins(14, 12, 14, 12)
        wl.setSpacing(10)

        # Quick workflow banner
        self.banner = QFrame()
        self.banner.setObjectName("HintBanner")
        bl = QHBoxLayout(self.banner)
        bl.setContentsMargins(12, 7, 12, 7)
        hint = QLabel(
            "<span style='color:#1E40AF; font-weight:600;'>Workflow:</span> "
            "<span style='color:#334155;'>"
            "1. Create/select a project  &rarr;  "
            "2. Add <code>.fsa</code> files  &rarr;  "
            "3. Set <b>Panel</b> &amp; <b>Size Standard</b> (<code>Ctrl+D</code> fills down)  &rarr;  "
            "4. Click <b>Analyze</b>  &rarr;  "
            "5. Double-click any row to inspect &amp; score traces."
            "</span>"
        )
        hint.setWordWrap(True)
        bl.addWidget(hint)
        wl.addWidget(self.banner)

        # Tabs: Samples & Genotypes
        self.tabs = QTabWidget()

        # --- Samples tab ---
        self.sm = SamplesModel(self.ar)
        self.sp = SortFilterProxy()
        self.sp.setSourceModel(self.sm)
        self.sv = QTableView()
        self.sv.setModel(self.sp)
        self.sv.setSortingEnabled(True)
        self.sv.setAlternatingRowColors(True)
        self.sv.setSelectionBehavior(QAbstractItemView.SelectItems)
        self.sv.setEditTriggers(QAbstractItemView.DoubleClicked | QAbstractItemView.SelectedClicked)
        self.sv.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.sv.horizontalHeader().setStretchLastSection(True)
        self.sv.verticalHeader().setDefaultSectionSize(28)
        self.sv.verticalHeader().setVisible(False)
        self.sv.setItemDelegateForColumn(3, ComboDelegate(sample_type_items, self))
        self.sv.setItemDelegateForColumn(4, ComboDelegate(lambda: [""] + list(self.ar.panels()), self))
        self.sv.setItemDelegateForColumn(5, ComboDelegate(lambda: [""] + list(self.ar.size_standards()), self))
        self.sv.setItemDelegateForColumn(6, ComboDelegate(lambda: list(self.ar.methods()), self))
        self.sv.doubleClicked.connect(self._sample_dclick)

        sw = QWidget()
        sl = QVBoxLayout(sw)
        sl.setContentsMargins(10, 10, 10, 10)
        sl.setSpacing(8)
        sf_row = QHBoxLayout()
        self.s_filter = QLineEdit()
        self.s_filter.setPlaceholderText("Filter samples by file, sample name, panel, well, or status...")
        self.s_filter.setClearButtonEnabled(True)
        self.s_filter.textChanged.connect(self.sp.setFilterFixedString)
        sf_row.addWidget(self.s_filter, 1)
        btn_fill = QPushButton("Fill Down (Ctrl+D)")
        btn_fill.setToolTip("Copy top selected cell value down to all selected rows")
        btn_fill.clicked.connect(self.fill_down)
        sf_row.addWidget(btn_fill)
        sl.addLayout(sf_row)
        sl.addWidget(self.sv)
        self.tabs.addTab(sw, "Samples")

        # --- Genotypes tab ---
        self.gm = GenotypesModel(self.ar)
        self.gp = SortFilterProxy()
        self.gp.setSourceModel(self.gm)
        self.gv = QTableView()
        self.gv.setModel(self.gp)
        self.gv.setSortingEnabled(True)
        self.gv.setAlternatingRowColors(True)
        self.gv.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.gv.horizontalHeader().setStretchLastSection(True)
        self.gv.verticalHeader().setDefaultSectionSize(28)
        self.gv.verticalHeader().setVisible(False)
        self.gv.doubleClicked.connect(self._genotype_dclick)

        gw = QWidget()
        gl = QVBoxLayout(gw)
        gl.setContentsMargins(10, 10, 10, 10)
        gl.setSpacing(8)
        fl = QHBoxLayout()
        self.g_filter = QLineEdit()
        self.g_filter.setPlaceholderText("Filter genotypes by sample, marker, allele, dye, or flag...")
        self.g_filter.setClearButtonEnabled(True)
        self.g_filter.textChanged.connect(self.gp.setFilterFixedString)
        fl.addWidget(self.g_filter, 1)
        self.c_flag = QCheckBox("Flagged only (GQ < Pass)")
        self.c_flag.toggled.connect(self._gfilter)
        self.c_mis = QCheckBox("Mismatches vs. Historical")
        self.c_mis.toggled.connect(self._gfilter)
        fl.addWidget(self.c_flag)
        fl.addWidget(self.c_mis)
        gl.addLayout(fl)
        gl.addWidget(self.gv)
        self.tabs.addTab(gw, "Genotypes")

        self.tabs.currentChanged.connect(lambda i: self.refresh_genotypes() if i == 1 else None)
        wl.addWidget(self.tabs, 1)
        main_split.addWidget(workspace)
        main_split.setStretchFactor(1, 1)
        self.setCentralWidget(main_split)
        self.statusBar().showMessage("Ready.")

    def _gfilter(self):
        self.gp.only_flagged = self.c_flag.isChecked()
        self.gp.only_mismatch = self.c_mis.isChecked()
        self.gp.invalidateFilter()

    def _update_title(self):
        name = ""
        if self.pid is not None:
            r = self.ar.con.execute("SELECT name FROM projects WHERE id=?", (self.pid,)).fetchone()
            name = r[0] if r else ""
        self.setWindowTitle(f"FragmentMapper {__version__}" + (f"  —  {name}" if name else ""))
        db_short = os.path.basename(self.ar.db_path)
        self.archive_label.setText(
            f"<b style='color:#1E293B;'>Archive:</b> {db_short}<br>"
            f"<b>{self.ar.count_samples():,}</b> indexed <code>.fsa</code> files<br>"
            f"<b>{self.ar.count_historical():,}</b> historical calls"
        )
        self.archive_label.setToolTip(self.ar.db_path)

    # -------------------------------------------------------- projects
    def refresh_projects(self):
        self.proj_list.clear()
        for r in self.ar.projects():
            it = QListWidgetItem(f"{r['name']}   ({r['n']})")
            it.setData(Qt.UserRole, r["id"])
            it.setToolTip(f"Last modified: {r['modified']}")
            self.proj_list.addItem(it)
            if r["id"] == self.pid:
                it.setSelected(True)

    def open_project(self, pid):
        if not self.ar.con.execute("SELECT 1 FROM projects WHERE id=?", (pid,)).fetchone():
            return
        self.pid = pid
        self.ar.set_setting("last_project", pid)
        self.undo.clear()
        self.sm.load(pid)
        self.sv.resizeColumnsToContents()
        self.refresh_genotypes()
        self._update_title()
        self.refresh_projects()

    def new_project(self):
        name, ok = QInputDialog.getText(self, "New Project", "Project name:")
        if ok and name.strip():
            try:
                pid = self.ar.create_project(name.strip())
            except Exception as e:
                QMessageBox.warning(self, "New Project", str(e))
                return
            self.open_project(pid)

    def load_demo(self):
        def job(_cb):
            return load_demo_project(self.ar)

        def done(info):
            self.an.reload_library()
            self.refresh_projects()
            self.open_project(info["project_id"])
            QMessageBox.information(
                self,
                "Demo Project Loaded",
                f"Loaded <b>{info['project_name']}</b> ({info['n_samples']} synthetic ABIF <code>.fsa</code> samples, "
                f"panel <b>{info['panel_name']}</b>).<br><br>"
                "Included scenarios to explore:<br>"
                "• <b>A01–A02:</b> Clean heterozygote &amp; homozygote diploid calls<br>"
                "• <b>A03:</b> Historical GeneMapper mismatch (<i>Genotypes &rarr; Mismatches vs. Historical</i>)<br>"
                "• <b>A04:</b> Novel off-bin microvariant (<code>?</code>) for manual scoring practice<br>"
                "• <b>A05–A06:</b> Low RFU, heterozygote imbalance &amp; saturated pull-up flags<br>"
                "• <b>A07–A08:</b> Positive &amp; Negative (water blank) controls<br><br>"
                "Double-click any row in <b>Samples</b> or <b>Genotypes</b> to inspect the electropherograms.",
            )

        self._run(job, "Generating mock .fsa traces & scoring demo project...", done)

    def rename_project(self):
        if self.pid is None:
            return
        name, ok = QInputDialog.getText(self, "Rename Project", "New name:")
        if ok and name.strip():
            self.ar.rename_project(self.pid, name.strip())
            self.refresh_projects()
            self._update_title()

    def delete_project(self):
        if self.pid is None:
            return
        ans = QMessageBox.question(
            self,
            "Delete Project",
            "Delete this project?\n\nOriginal sample files and the archive index are kept; "
            "only calls and edits inside this project are removed.",
        )
        if ans == QMessageBox.Yes:
            self.ar.delete_project(self.pid)
            self.pid = None
            self.sm.load(None)
            self.gm.load(None)
            self.refresh_projects()
            self._update_title()

    def _need_project(self) -> bool:
        if self.pid is None:
            QMessageBox.information(self, "No Project Open", "Create or select a project in the left sidebar first.")
            return False
        return True

    def _defaults(self):
        return (
            self.ar.setting("default_panel", ""),
            self.ar.setting("default_std", ""),
            self.ar.setting("default_method", "Microsatellite Default"),
        )

    def add_samples(self):
        if not self._need_project():
            return
        files, _ = QFileDialog.getOpenFileNames(
            self,
            "Add Sample Files",
            self.ar.setting("last_dir", ""),
            "ABI Sample Files (*.fsa *.hid);;All Files (*)",
        )
        if files:
            self.ar.set_setting("last_dir", os.path.dirname(files[0]))
            self._add_paths(files)

    def add_folder(self):
        if not self._need_project():
            return
        d = QFileDialog.getExistingDirectory(
            self, "Add All Sample Files in Folder (Recursive)", self.ar.setting("last_dir", "")
        )
        if d:
            self.ar.set_setting("last_dir", d)
            files = [
                os.path.join(r, n)
                for r, _, ns in os.walk(d)
                for n in ns
                if n.lower().endswith((".fsa", ".hid"))
            ]
            self._add_paths(sorted(files))

    def _add_paths(self, files):
        panel, std, method = self._defaults()
        pid = self.pid

        def job(cb):
            ids, errs = [], []
            for i, f in enumerate(files):
                sid, st = self.ar.add_file(f)
                ids.append(sid) if sid else errs.append(f"{os.path.basename(f)}: {st}")
                if not cb(i + 1, len(files), f):
                    break
            n = self.ar.add_to_project(pid, ids, panel, std, method)
            return n, errs

        self._run(job, "Adding samples...", lambda res: self._added(*res))

    def _added(self, n, errs):
        self.sm.load(self.pid)
        self.sv.resizeColumnsToContents()
        self.refresh_projects()
        self._update_title()
        msg = (
            f"{n} sample(s) added.\n\nSet Panel, Size Standard, and Analysis Method "
            "(select cells and press Ctrl+D to fill down), then click Analyze."
        )
        if errs:
            msg += "\n\nUnreadable files:\n" + "\n".join(errs[:20])
        QMessageBox.information(self, "Samples Added", msg)

    def remove_samples(self):
        rows = self._selected_sample_rows()
        if rows and (
            QMessageBox.question(self, "Remove Samples", f"Remove {len(rows)} sample(s) from this project?")
            == QMessageBox.Yes
        ):
            self.ar.remove_from_project(self.pid, [r["sample_id"] for r in rows])
            self.sm.load(self.pid)
            self.refresh_genotypes()
            self.refresh_projects()

    def fill_down(self):
        idx = sorted(self.sv.selectionModel().selectedIndexes(), key=lambda i: (i.column(), i.row()))
        if not idx:
            return
        by_col = {}
        for i in idx:
            by_col.setdefault(i.column(), []).append(i)
        for col, items in by_col.items():
            if self.sm.EDITABLE.get(col) is None:
                continue
            val = items[0].data(Qt.EditRole)
            for i in items[1:]:
                self.sp.setData(i, val, Qt.EditRole)
        for col, key in ((4, "default_panel"), (5, "default_std"), (6, "default_method")):
            if col in by_col:
                self.ar.set_setting(key, by_col[col][0].data(Qt.EditRole))

    def _selected_sample_rows(self) -> List[dict]:
        rows = sorted({self.sp.mapToSource(i).row() for i in self.sv.selectionModel().selectedIndexes()})
        return [self.sm.rows[r] for r in rows]

    # -------------------------------------------------------- analysis
    def analyse(self, force: bool = False):
        if not self._need_project():
            return
        missing = [r for r in self.sm.rows if not r["size_standard"]]
        if missing:
            QMessageBox.warning(
                self,
                "Analyze",
                f"{len(missing)} sample(s) have no Size Standard assigned.\n\n"
                "Set Size Standard (and Panel) in the Samples tab first.",
            )
            return
        pid = self.pid
        if force:
            with self.ar.con:
                self.ar.con.execute(
                    "UPDATE project_samples SET sizing_json=NULL WHERE project_id=? AND "
                    "(sizing_json IS NULL OR sizing_json NOT LIKE '%\"manual\": true%')",
                    (pid,),
                )

        def job(cb):
            return ProjectAnalyser(self.ar).analyse_project(pid, progress=cb)

        self._run(job, "Analyzing samples...", self._analysed)

    def _analysed(self, stats):
        self.sm.load(self.pid)
        self.sv.resizeColumnsToContents()
        self.refresh_genotypes()
        for w in self.plot_windows:
            w.sizing_changed([r["sample_id"] for r in self.sm.rows])
        self.statusBar().showMessage(
            f"Analysis complete — Analysed: {stats['analysed']}, Skipped: {stats['skipped']}, Failed: {stats['failed']}",
            10000,
        )

    def refresh_genotypes(self):
        n = (2, 4, 6)[self.n_alleles.currentIndex()]
        if self.gm.n != n:
            self.gm.n = n
            self.gm.cols = self.gm._cols()
        m = self.ar.methods()
        gp = next(iter(m.values())) if m else None
        self.gm.load(self.pid, gp.gq_pass if gp else 0.75, gp.gq_low if gp else 0.25)
        self.gv.resizeColumnsToContents()

    # ------------------------------------------------------------ plots
    def _open_plot(self, rows, marker=None):
        if not rows:
            QMessageBox.information(self, "Display Plots", "Select one or more samples first.")
            return
        w = PlotWindow(self.ar, self.an, self.pid, rows, self.undo, marker, parent=self)
        w.setAttribute(Qt.WA_DeleteOnClose)
        w.callsChanged.connect(lambda _sid: self._calls_changed())
        w.openSizeMatch.connect(lambda sids: self.size_match([r for r in self.sm.rows if r["sample_id"] in sids]))
        w.destroyed.connect(lambda *_: self.plot_windows.remove(w) if w in self.plot_windows else None)
        self.plot_windows.append(w)
        w.show()

    def _calls_changed(self):
        QTimer.singleShot(0, self.refresh_genotypes)

    def plot_selected(self):
        if not self._need_project():
            return
        if self.tabs.currentIndex() == 1:
            rows = sorted({self.gp.mapToSource(i).row() for i in self.gv.selectionModel().selectedIndexes()})
            sids = list(dict.fromkeys(self.gm.rows[r]["sample_id"] for r in rows))
            srows = [r for sid in sids for r in self.sm.rows if r["sample_id"] == sid] or self.sm.rows
            markers = {self.gm.rows[r]["marker"] for r in rows}
            self._open_plot(srows, markers.pop() if len(markers) == 1 else None)
        else:
            rows = self._selected_sample_rows() or self.sm.rows
            self._open_plot(rows)

    def _sample_dclick(self, idx):
        if self.sm.EDITABLE.get(self.sp.mapToSource(idx).column()) is None:
            self._open_plot([self.sm.rows[self.sp.mapToSource(idx).row()]])

    def _genotype_dclick(self, idx):
        if self.gm.cols[idx.column()] == "Comment":
            return
        g = self.gm.rows[self.gp.mapToSource(idx).row()]
        rows = [r for r in self.sm.rows if r["sample_id"] == g["sample_id"]]
        self._open_plot(rows, g["marker"])

    def size_match(self, rows=None):
        if not self._need_project():
            return
        rows = rows or self._selected_sample_rows() or self.sm.rows
        dlg = SizeMatchEditor(self.ar, self.an, self.pid, rows, parent=self)
        dlg.sizingChanged.connect(self._sizing_changed)
        dlg.exec()

    def _sizing_changed(self, sids):
        self.sm.load(self.pid)
        self.refresh_genotypes()
        for w in self.plot_windows:
            w.sizing_changed(sids)

    def library(self, tab=0):
        dlg = LibraryManager(self.ar, lambda: self.pid, tab, parent=self)
        dlg.changed.connect(self.an.reload_library)
        dlg.exec()
        self.an.reload_library()

    # ------------------------------------------------------ import/export
    def bulk_import(self):
        d = QFileDialog.getExistingDirectory(self, "Index All .fsa/.hid Files Below This Folder")
        if not d:
            return
        copy = (
            QMessageBox.question(
                self,
                "Bulk Archive Import",
                "Copy sample files into the managed archive folder?\n\n"
                "• Yes: byte-identical copies are stored alongside the archive database.\n"
                "• No: files are indexed in place at their current location.",
            )
            == QMessageBox.Yes
        )
        if copy and not self.ar.managed_dir:
            self.ar.managed_dir = os.path.join(os.path.dirname(self.ar.db_path), "fsa")

        def job(cb):
            return self.ar.import_folder(d, copy, cb)

        self._run(
            job,
            "Indexing sample files...",
            lambda st: (
                self._update_title(),
                QMessageBox.information(
                    self,
                    "Bulk Import Complete",
                    f"Added: {st['added']:,}\nAlready indexed: {st['duplicate']:,}\nUnreadable: {st['error']:,}",
                ),
            ),
        )

    def import_gm_table(self):
        f, _ = QFileDialog.getOpenFileName(
            self, "GeneMapper Genotypes Table", "", "Tab-Delimited Text (*.txt *.tsv);;All Files (*)"
        )
        if not f:
            return
        try:
            rows = read_genotype_table(f)
        except Exception as e:
            QMessageBox.critical(self, "Import Failed", str(e))
            return
        n = self.ar.import_historical(rows, os.path.basename(f))
        self.refresh_genotypes()
        self._update_title()
        QMessageBox.information(
            self,
            "Historical Genotypes Imported",
            f"{n:,} historical genotype rows imported.\n\n"
            "Calls are matched automatically by Sample File or Sample Name and compared in the 'Historical' column.",
        )

    def export_table(self):
        if not self._need_project():
            return
        f, _ = QFileDialog.getSaveFileName(
            self, "Export Genotypes Table", "genotypes.txt", "Tab-Delimited Text (*.txt)"
        )
        if not f:
            return
        rows = []
        for r in self.ar.project_calls(self.pid):
            d = dict(r)
            d.update(json.loads(r["call_json"]))
            d["panel"] = r["panel"]
            rows.append(d)
        n = write_genotype_table(rows, f, (2, 4, 6)[self.n_alleles.currentIndex()])
        self.statusBar().showMessage(f"Exported {n:,} genotype rows to {f}", 10000)

    def export_fsa(self):
        rows = self._selected_sample_rows() or self.sm.rows
        if not rows:
            return
        d = QFileDialog.getExistingDirectory(self, "Copy Original Unmodified Sample Files To")
        if not d:
            return
        n = 0
        for r in rows:
            dst = os.path.join(d, r["file_name"])
            if os.path.exists(r["path"]) and not os.path.exists(dst):
                shutil.copy2(r["path"], dst)
                n += 1
        QMessageBox.information(
            self,
            "Sample Files Exported",
            f"{n} unmodified sample file(s) copied.\n\n"
            "Original ABIF files are never modified and can be re-imported directly into GeneMapper.",
        )

    def change_archive(self):
        f, _ = QFileDialog.getSaveFileName(
            self,
            "Select Archive Database (New or Existing)",
            self.ar.db_path,
            "SQLite Archive (*.sqlite)",
            options=QFileDialog.DontConfirmOverwrite,
        )
        if f:
            QSettings().setValue("archive_path", f)
            QMessageBox.information(self, "Archive Location Updated", "Restart FragmentMapper to open the selected archive.")

    # ----------------------------------------------------- browser/audit
    def archive_browser(self):
        ArchiveBrowser(self).exec()

    def audit_trail(self):
        dlg = QDialog(self)
        dlg.setWindowTitle("Audit Trail — Manual Scoring History")
        dlg.resize(960, 520)
        lay = QVBoxLayout(dlg)
        lay.setContentsMargins(14, 14, 14, 14)
        t = QTableWidget(0, 7)
        t.setAlternatingRowColors(True)
        t.verticalHeader().setDefaultSectionSize(26)
        t.verticalHeader().setVisible(False)
        t.horizontalHeader().setStretchLastSection(True)
        t.setHorizontalHeaderLabels(["Timestamp", "User", "Sample File", "Marker", "Action", "Before", "After"])
        for e in self.ar.edits(self.pid):
            r = t.rowCount()
            t.insertRow(r)
            for c, v in enumerate(
                [e["ts"], e["user"], e["file_name"], e["marker"], e["action"], e["before"], e["after"]]
            ):
                t.setItem(r, c, QTableWidgetItem(str(v or "")))
        t.resizeColumnsToContents()
        lay.addWidget(t)
        btn = QPushButton("Close")
        btn.clicked.connect(dlg.accept)
        lay.addWidget(btn, alignment=Qt.AlignRight)
        dlg.exec()

    def about(self):
        dlg = QDialog(self)
        dlg.setWindowTitle("About FragmentMapper")
        dlg.setFixedWidth(480)
        lay = QVBoxLayout(dlg)
        lay.setContentsMargins(24, 24, 24, 20)
        lay.setSpacing(12)

        top = QHBoxLayout()
        ic_lbl = QLabel()
        pm = app_pixmap(72)
        pm.setDevicePixelRatio(2)
        ic_lbl.setPixmap(pm)
        ic_lbl.setFixedSize(72, 72)
        top.addWidget(ic_lbl)

        title_lbl = QLabel(
            f"<div style='font-size:18px; font-weight:700; color:#0F172A;'>FragmentMapper {__version__}</div>"
            "<div style='color:#475569; margin-top:4px;'>Open-source capillary-electrophoresis fragment analysis "
            "and microsatellite genotyping for macOS, Windows, and Linux.</div>"
        )
        title_lbl.setWordWrap(True)
        top.addWidget(title_lbl, 1)
        lay.addLayout(top)

        body = QLabel(
            "• Reads Applied Biosystems ABIF (<code>.fsa</code>, <code>.hid</code>) files strictly read-only.<br>"
            "• Calibration: Local Southern (Elder &amp; Southern, 1983), cubic spline, and polynomial fits.<br>"
            "• High-capacity SQLite archive indexing tens to hundreds of thousands of historical traces.<br><br>"
            "<span style='color:#64748B; font-size:11px;'>Not affiliated with or endorsed by Thermo Fisher Scientific. "
            "GeneMapper, GeneScan, LIZ, and Applied Biosystems are trademarks of Thermo Fisher Scientific.</span>"
        )
        body.setWordWrap(True)
        lay.addWidget(body)

        ok_btn = QPushButton("OK")
        ok_btn.setObjectName("PrimaryButton")
        ok_btn.clicked.connect(dlg.accept)
        lay.addWidget(ok_btn, alignment=Qt.AlignRight)
        dlg.exec()

    # ----------------------------------------------------------- worker
    def _run(self, fn, label, on_done):
        dlg = QProgressDialog(label, "Cancel", 0, 0, self)
        dlg.setWindowModality(Qt.WindowModal)
        dlg.setMinimumDuration(300)
        w = Worker(fn, self)
        w.progress.connect(lambda i, n, t: (dlg.setMaximum(n), dlg.setValue(i), dlg.setLabelText(f"{label}\n{t}")))
        dlg.canceled.connect(w.cancel)
        w.done.connect(lambda res: (dlg.close(), on_done(res)))
        w.failed.connect(lambda tb: (dlg.close(), QMessageBox.critical(self, "Error", tb[-2000:])))
        w.start()
        self._worker = w


class ArchiveBrowser(QDialog):
    def __init__(self, main: MainWindow):
        super().__init__(main)
        self.main = main
        self.ar = main.ar
        self.setWindowTitle("Archive Browser — Historical Sample Search")
        self.resize(1180, 660)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(14, 14, 14, 14)
        lay.setSpacing(10)

        f = QHBoxLayout()
        self.text = QLineEdit()
        self.text.setPlaceholderText("Sample / file / run / plate contains...")
        self.d_from = QLineEdit()
        self.d_from.setPlaceholderText("From YYYY-MM-DD")
        self.d_from.setMaximumWidth(145)
        self.d_to = QLineEdit()
        self.d_to.setPlaceholderText("To YYYY-MM-DD")
        self.d_to.setMaximumWidth(145)
        self.marker = QLineEdit()
        self.marker.setPlaceholderText("Marker")
        self.marker.setMaximumWidth(130)
        self.allele = QLineEdit()
        self.allele.setPlaceholderText("Allele")
        self.allele.setMaximumWidth(110)
        b = QPushButton("Search")
        b.setObjectName("PrimaryButton")
        b.setDefault(True)
        b.clicked.connect(self.search)
        for w in (self.text, self.d_from, self.d_to, self.marker, self.allele, b):
            f.addWidget(w)
        lay.addLayout(f)

        self.t = QTableWidget(0, 8)
        self.t.setAlternatingRowColors(True)
        self.t.verticalHeader().setDefaultSectionSize(26)
        self.t.verticalHeader().setVisible(False)
        self.t.horizontalHeader().setStretchLastSection(True)
        self.t.setHorizontalHeaderLabels(
            ["Sample File", "Sample Name", "Run Date", "Run", "Plate", "Well", "Instrument", "Location"]
        )
        self.t.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.t.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.t.setSortingEnabled(True)
        lay.addWidget(self.t, 1)

        bl = QHBoxLayout()
        self.count = QLabel()
        self.count.setStyleSheet("color: #475569;")
        bl.addWidget(self.count)
        bl.addStretch()
        b_imp = QPushButton("Import Folder into Archive...")
        b_imp.clicked.connect(self.main.bulk_import)
        bl.addWidget(b_imp)
        b_add = QPushButton("Add Selected to Current Project")
        b_add.setObjectName("PrimaryButton")
        b_add.clicked.connect(self.add)
        bl.addWidget(b_add)
        lay.addLayout(bl)
        self.search()

    def search(self):
        rows = self.ar.search_samples(
            self.text.text().strip(),
            self.d_from.text().strip(),
            self.d_to.text().strip(),
            self.marker.text().strip(),
            self.allele.text().strip(),
        )
        self.t.setSortingEnabled(False)
        self.t.setRowCount(len(rows))
        for i, r in enumerate(rows):
            vals = [
                r["file_name"],
                r["sample_name"],
                (r["run_start"] or "").replace("T", " "),
                r["run_name"],
                r["container"],
                r["well"],
                r["instrument"],
                r["path"],
            ]
            for c, v in enumerate(vals):
                it = QTableWidgetItem(str(v or ""))
                it.setData(Qt.UserRole, r["id"])
                self.t.setItem(i, c, it)
        self.t.setSortingEnabled(True)
        self.t.resizeColumnsToContents()
        self.count.setText(
            f"{len(rows):,} hit(s) of {self.ar.count_samples():,} archived sample files"
            + (" (limited to 5,000)" if len(rows) >= 5000 else "")
        )

    def add(self):
        if not self.main._need_project():
            return
        ids = sorted({self.t.item(i.row(), 0).data(Qt.UserRole) for i in self.t.selectionModel().selectedRows()})
        panel, std, method = self.main._defaults()
        n = self.ar.add_to_project(self.main.pid, ids, panel, std, method)
        self.main.sm.load(self.main.pid)
        self.main.refresh_projects()
        QMessageBox.information(self, "Samples Added", f"{n} sample(s) added to the project.")
