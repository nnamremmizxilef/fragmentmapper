"""Main window: minimal macOS-style project sidebar, Samples tab, and Genotypes tab."""
from __future__ import annotations

from dataclasses import replace
import json
import os
import shutil
from typing import Dict, List, Optional, Tuple

from PySide6.QtCore import QItemSelectionModel, QPoint, QPointF, QSettings, QSize, Qt, QTimer, QUrl, Signal
from PySide6.QtGui import (
    QAction,
    QActionGroup,
    QColor,
    QDesktopServices,
    QKeySequence,
    QPainter,
    QPen,
    QUndoCommand,
    QUndoStack,
)
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFileDialog,
    QFormLayout,
    QFrame,
    QGridLayout,
    QHBoxLayout,
    QHeaderView,
    QInputDialog,
    QLabel,
    QLayout,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QMainWindow,
    QMenu,
    QMessageBox,
    QProgressDialog,
    QPushButton,
    QSizePolicy,
    QSplitter,
    QTableView,
    QTableWidget,
    QTableWidgetItem,
    QTabBar,
    QTabWidget,
    QToolBar,
    QToolButton,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from .. import __version__
from ..core.archive import Archive
from ..core.mockdata import load_demo_project
from ..core.project import ProjectAnalyser
from ..core.tables import (
    build_binary_aflp_rows,
    build_long_genotype_rows,
    build_wide_genotype_rows,
    format_tabular_text,
    read_genotype_table,
    write_genotype_table,
    write_tabular_file,
)
from .archive_browser import ArchiveBrowser
from .common import Worker, app_icon, app_pixmap, icon
from .export_studio import ExportStudioDialog
from .inspector import SampleInspectorDialog, sample_sizing_status, status_dot_icon
from .library import LibraryManager
from .models import ComboDelegate, GenotypesModel, SamplesModel, SortFilterProxy, sample_type_items
from .plotwindow import PlotWindow
from .preferences import AppearancePreferencesDialog
from .sizematch import SizeMatchEditor
from .theme import (
    ACCENT_PRESETS,
    STANDARD_RESIZABLE_WINDOW_FLAGS,
    TABLE_DENSITY_PX,
    THEME_PRESETS,
    UiPreferences,
    active_theme_tokens,
    apply_desktop_theme,
    clamp_window_to_screen,
    current_preferences,
    is_dark_theme,
    load_preferences,
    save_preferences,
)

PLOIDY_CHOICES = (1, 2, 3, 4, 6, 8)


class ProjectPanelsDialog(QDialog):
    """Select which installed panels are shown in dropdown menus for the active project."""

    def __init__(self, all_panels: List[str], active_panels: List[str], parent=None):
        super().__init__(parent)
        self.setWindowTitle("Project Panels Filter")
        self.resize(440, 480)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(14, 14, 14, 12)
        lay.setSpacing(8)

        desc = QLabel(
            "Choose which panels appear in the <b>Panel</b> dropdown for this project. "
            "When many panels are installed on a shared computer, filtering keeps dropdowns short and focused.<br>"
            "<span style='color:#6E6E73;'>Tip: If all or none are ticked, every installed panel remains available.</span>"
        )
        desc.setWordWrap(True)
        lay.addWidget(desc)

        self.search = QLineEdit()
        self.search.setPlaceholderText("Search panels...")
        self.search.setClearButtonEnabled(True)
        self.search.textChanged.connect(self._filter)
        lay.addWidget(self.search)

        btn_row = QHBoxLayout()
        b_all = QPushButton("Select All")
        b_none = QPushButton("Clear All")
        b_all.clicked.connect(lambda: self._set_all(True))
        b_none.clicked.connect(lambda: self._set_all(False))
        btn_row.addWidget(b_all)
        btn_row.addWidget(b_none)
        btn_row.addStretch()
        self.count_lbl = QLabel()
        self.count_lbl.setStyleSheet("color:#6E6E73; font-size:11px;")
        btn_row.addWidget(self.count_lbl)
        lay.addLayout(btn_row)

        self.list = QListWidget()
        active_set = set(active_panels)
        check_all = len(active_set) == 0
        for p in all_panels:
            it = QListWidgetItem(p)
            it.setFlags(it.flags() | Qt.ItemIsUserCheckable | Qt.ItemIsEnabled)
            it.setCheckState(Qt.Checked if (check_all or p in active_set) else Qt.Unchecked)
            self.list.addItem(it)
        self.list.itemChanged.connect(lambda *_: self._update_count())
        lay.addWidget(self.list, 1)
        self._update_count()

        btns = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        lay.addWidget(btns)

    def _filter(self, q: str):
        ql = q.strip().lower()
        for i in range(self.list.count()):
            it = self.list.item(i)
            it.setHidden(bool(ql) and ql not in it.text().lower())

    def _set_all(self, checked: bool):
        self.list.blockSignals(True)
        for i in range(self.list.count()):
            it = self.list.item(i)
            if not it.isHidden():
                it.setCheckState(Qt.Checked if checked else Qt.Unchecked)
        self.list.blockSignals(False)
        self._update_count()

    def _update_count(self):
        n_chk = sum(1 for i in range(self.list.count()) if self.list.item(i).checkState() == Qt.Checked)
        self.count_lbl.setText(f"{n_chk}/{self.list.count()} selected")

    def selected_subset(self) -> List[str]:
        total = self.list.count()
        checked = [self.list.item(i).text() for i in range(total) if self.list.item(i).checkState() == Qt.Checked]
        if len(checked) == 0 or len(checked) == total:
            return []  # Empty list means "no restriction — show all panels"
        return checked


class MultiSortDialog(QDialog):
    """Configure up to 3 sorting levels (e.g. Sample Name -> Panel -> Well)."""

    def __init__(self, columns: List[str], current_specs: List[Tuple[int, Qt.SortOrder]], parent=None):
        super().__init__(parent)
        self.setWindowTitle("Multi-Level Sort")
        self.setMinimumWidth(420)
        lay = QVBoxLayout(self)
        lay.setContentsMargins(14, 14, 14, 12)
        lay.setSpacing(10)

        hint = QLabel(
            "Sort rows by up to three columns in priority order "
            "(for example: <b>Sample Name</b> &rarr; <b>Panel</b> &rarr; <b>Well</b>).<br>"
            "<span style='color:#6E6E73;'>Tip: You can also hold <b>Shift</b> while clicking column headers.</span>"
        )
        hint.setWordWrap(True)
        lay.addWidget(hint)

        form = QFormLayout()
        form.setSpacing(8)
        self.col_cbs: List[QComboBox] = []
        self.ord_cbs: List[QComboBox] = []
        labels = ["Sort by:", "Then by:", "Then by:"]
        for lvl in range(3):
            row_w = QWidget()
            rl = QHBoxLayout(row_w)
            rl.setContentsMargins(0, 0, 0, 0)
            rl.setSpacing(6)
            c_cb = QComboBox()
            c_cb.addItem("(None)", -1)
            for idx, name in enumerate(columns):
                c_cb.addItem(name, idx)
            o_cb = QComboBox()
            o_cb.addItem("Ascending (A → Z / 0 → 9)", Qt.AscendingOrder)
            o_cb.addItem("Descending (Z → A / 9 → 0)", Qt.DescendingOrder)

            if lvl < len(current_specs):
                col_i, order = current_specs[lvl]
                pos = c_cb.findData(col_i)
                if pos >= 0:
                    c_cb.setCurrentIndex(pos)
                o_cb.setCurrentIndex(0 if order == Qt.AscendingOrder else 1)
            elif lvl == 0 and columns:
                c_cb.setCurrentIndex(1)

            rl.addWidget(c_cb, 2)
            rl.addWidget(o_cb, 2)
            form.addRow(labels[lvl], row_w)
            self.col_cbs.append(c_cb)
            self.ord_cbs.append(o_cb)
        lay.addLayout(form)

        bot = QHBoxLayout()
        b_clear = QPushButton("Reset Sort")
        b_clear.clicked.connect(self._clear_all)
        bot.addWidget(b_clear)
        bot.addStretch()
        btns = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        btns.accepted.connect(self.accept)
        btns.rejected.connect(self.reject)
        bot.addWidget(btns)
        lay.addLayout(bot)

    def _clear_all(self):
        for cb in self.col_cbs:
            cb.setCurrentIndex(0)
        self.accept()

    def specs(self) -> List[Tuple[int, Qt.SortOrder]]:
        out: List[Tuple[int, Qt.SortOrder]] = []
        for c_cb, o_cb in zip(self.col_cbs, self.ord_cbs):
            col_i = int(c_cb.currentData())
            if col_i >= 0:
                out.append((col_i, o_cb.currentData()))
        return out


class SidebarWorkspaceCommand(QUndoCommand):
    """Persistent Undo/Redo command for Projects sidebar organization and non-destructive removals."""

    def __init__(
        self,
        win: "MainWindow",
        before_snap: dict,
        after_snap: dict,
        label: str,
        *,
        delete_missing_on_redo: bool = False,
        delete_missing_on_undo: bool = False,
    ):
        super().__init__(label)
        self._win = win
        self._before = before_snap
        self._after = after_snap
        self._del_redo = delete_missing_on_redo
        self._del_undo = delete_missing_on_undo
        self._first_redo = True

    def redo(self):
        if self._first_redo:
            self._first_redo = False
            return
        self._win.ar.restore_project_workspace(self._after, delete_missing_projects=self._del_redo)
        self._win._sync_active_project_after_sidebar_change()

    def undo(self):
        self._win.ar.restore_project_workspace(self._before, delete_missing_projects=self._del_undo)
        self._win._sync_active_project_after_sidebar_change()


class ProjectTreeWidget(QTreeWidget):
    """Draggable, folder-capable project organizer tree with expandable sample lists."""

    ROLE_KIND = Qt.UserRole
    ROLE_ID = Qt.UserRole + 1
    ROLE_PID = Qt.UserRole + 2

    structureChanged = Signal()
    deleteRequested = Signal()
    renameRequested = Signal()
    undoRequested = Signal()
    redoRequested = Signal()

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("SidebarTree")
        self.setHeaderHidden(True)
        self.setColumnCount(1)
        self.setIndentation(14)
        self.setAnimated(True)
        self.setIconSize(QSize(15, 15))
        self.setDragEnabled(True)
        self.setAcceptDrops(True)
        self.setDropIndicatorShown(True)
        self.setDragDropMode(QAbstractItemView.InternalMove)
        self.setDefaultDropAction(Qt.MoveAction)
        self.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.setContextMenuPolicy(Qt.CustomContextMenu)
        self.setExpandsOnDoubleClick(False)

    def dropEvent(self, ev):
        sel = self.selectedItems()
        cur = self.currentItem()
        if any(it.data(0, self.ROLE_KIND) == "sample" for it in sel) or (
            cur is not None and cur.data(0, self.ROLE_KIND) == "sample"
        ):
            ev.ignore()
            return
        # Prevent dropping onto or inside sample lists / projects (only folders accept children)
        target = self.itemAt(ev.position().toPoint())
        if target is not None:
            tkind = target.data(0, self.ROLE_KIND)
            if tkind == "sample":
                ev.ignore()
                return
            if tkind == "project" and self.dropIndicatorPosition() == QAbstractItemView.OnItem:
                ev.ignore()
                return
        super().dropEvent(ev)
        self.structureChanged.emit()

    def drawBranches(self, painter: QPainter, rect, index):
        tok = active_theme_tokens()
        painter.save()
        painter.fillRect(rect, QColor(str(tok["bg_sidebar"])))
        item = self.itemFromIndex(index)
        has_kids = item is not None and (
            item.childCount() > 0 or item.childIndicatorPolicy() == QTreeWidgetItem.ShowIndicator
        )
        if has_kids:
            ind = max(12, self.indentation())
            cx = rect.right() - ind * 0.5 + 1.0
            cy = rect.center().y() + 0.5
            painter.setRenderHint(QPainter.Antialiasing, True)
            pen = QPen(QColor(str(tok["text_secondary"])), 1.55)
            pen.setCapStyle(Qt.RoundCap)
            pen.setJoinStyle(Qt.RoundJoin)
            painter.setPen(pen)
            if self.isExpanded(index):
                painter.drawLine(QPointF(cx - 3.3, cy - 1.5), QPointF(cx, cy + 2.0))
                painter.drawLine(QPointF(cx, cy + 2.0), QPointF(cx + 3.3, cy - 1.5))
            else:
                painter.drawLine(QPointF(cx - 1.5, cy - 3.3), QPointF(cx + 2.0, cy))
                painter.drawLine(QPointF(cx + 2.0, cy), QPointF(cx - 1.5, cy + 3.3))
        painter.restore()

    def keyPressEvent(self, ev):
        if ev.matches(QKeySequence.Undo):
            self.undoRequested.emit()
            return
        if ev.matches(QKeySequence.Redo):
            self.redoRequested.emit()
            return
        if ev.key() in (Qt.Key_Delete, Qt.Key_Backspace):
            if self.selectedItems() or self.currentItem() is not None:
                self.deleteRequested.emit()
                return
        elif ev.key() == Qt.Key_F2:
            if self.currentItem() is not None:
                self.renameRequested.emit()
                return
        super().keyPressEvent(ev)


class SamplesTableView(QTableView):
    """QTableView that preserves multi-row target list when double-clicking a selected dropdown cell."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.batch_proxy_rows: List[int] = []

    def mousePressEvent(self, ev):
        idx = self.indexAt(ev.position().toPoint())
        if ev.button() == Qt.LeftButton and idx.isValid() and self.selectionModel() is not None:
            cur_rows = sorted({i.row() for i in self.selectionModel().selectedIndexes()})
            if len(cur_rows) > 1 and idx.row() in cur_rows and idx.column() in SamplesModel.EDITABLE:
                self.batch_proxy_rows = cur_rows
            elif not (ev.modifiers() & (Qt.ShiftModifier | Qt.ControlModifier)):
                self.batch_proxy_rows = []
        super().mousePressEvent(ev)

    def mouseDoubleClickEvent(self, ev):
        idx = self.indexAt(ev.position().toPoint())
        if idx.isValid() and idx.column() not in SamplesModel.EDITABLE:
            self.batch_proxy_rows = []
        super().mouseDoubleClickEvent(ev)


class _AccentCloseButton(QToolButton):
    """Minimal accent-colored '×' close button rendered directly on the tab background (no red box)."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("TabCloseButton")
        self.setCursor(Qt.PointingHandCursor)
        self.setFixedSize(22, 18)
        self.setToolTip("Close tab")
        self.setFocusPolicy(Qt.NoFocus)
        self._hovered = False

    def enterEvent(self, ev):
        self._hovered = True
        self.update()
        super().enterEvent(ev)

    def leaveEvent(self, ev):
        self._hovered = False
        self.update()
        super().leaveEvent(ev)

    def paintEvent(self, _ev):
        tok = active_theme_tokens()
        col = QColor(str(tok["accent"]))
        if self._hovered or self.isDown():
            col = col.lighter(126) if tok.get("dark") else col.darker(120)
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing, True)
        pen = QPen(col, 1.9 if (self._hovered or self.isDown()) else 1.55)
        pen.setCapStyle(Qt.RoundCap)
        p.setPen(pen)
        # Sit slightly left inside the RightSide slot so it breathes from the tab's right edge
        cx = 5.5
        cy = self.height() * 0.5
        r = 3.5
        p.drawLine(QPointF(cx - r, cy - r), QPointF(cx + r, cy + r))
        p.drawLine(QPointF(cx + r, cy - r), QPointF(cx - r, cy + r))
        p.end()


class _ConstrainedToolHost(QWidget):
    """Layout-isolated host container so embedded tools fill available space without expanding MainWindow."""

    def __init__(self, tool_widget: QWidget, parent=None):
        super().__init__(parent)
        self.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Ignored)
        self.setMinimumSize(0, 0)
        self.tool_widget: Optional[QWidget] = tool_widget
        tool_widget.setParent(self)
        tool_widget.setWindowFlags(Qt.Widget)
        tool_widget.setMinimumSize(0, 0)
        tool_widget.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Ignored)
        tool_widget.show()
        self._sync_child_geometry()

    def minimumSizeHint(self) -> QSize:
        return QSize(0, 0)

    def sizeHint(self) -> QSize:
        return QSize(640, 420)

    def _sync_child_geometry(self):
        if self.tool_widget is not None:
            self.tool_widget.setGeometry(0, 0, self.width(), self.height())

    def resizeEvent(self, ev):
        super().resizeEvent(ev)
        self._sync_child_geometry()

    def showEvent(self, ev):
        super().showEvent(ev)
        self._sync_child_geometry()

    def detach_widget(self) -> Optional[QWidget]:
        w = self.tool_widget
        self.tool_widget = None
        if w is not None:
            w.setParent(None)
        return w


class ToolTabPage(QWidget):
    """Closable workspace tab container wrapping an embedded tool widget with a Pop Out header."""

    popOutRequested = Signal(object)
    closeRequested = Signal(object)

    def __init__(
        self,
        tool_widget: QWidget,
        title: str,
        icon_name: str,
        tool_key: str = "",
        project_scoped: bool = True,
        parent=None,
    ):
        super().__init__(parent)
        self.tool_widget = tool_widget
        self.tab_title = title
        self.icon_name = icon_name
        self.tool_key = tool_key
        self.project_scoped = project_scoped
        self._detached = False
        self._closing = False

        self.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Ignored)
        self.setMinimumSize(0, 0)

        lay = QVBoxLayout(self)
        lay.setSizeConstraint(QLayout.SetNoConstraint)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)

        self.hdr = QFrame()
        self.hdr.setObjectName("ToolTabHeader")
        self.hdr.setFixedHeight(30)
        hl = QHBoxLayout(self.hdr)
        hl.setContentsMargins(10, 2, 8, 2)
        hl.setSpacing(6)

        self.title_lbl = QLabel(f"<b>{title}</b>")
        self.title_lbl.setStyleSheet("font-size: 11.5px;")
        hl.addWidget(self.title_lbl)
        hl.addStretch(1)

        self.btn_popout = QToolButton()
        self.btn_popout.setIcon(icon("popout"))
        self.btn_popout.setIconSize(QSize(13, 13))
        self.btn_popout.setText("Pop Out")
        self.btn_popout.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.btn_popout.setStyleSheet("QToolButton { padding: 2px 7px; font-size: 11px; }")
        self.btn_popout.setToolTip("Detach this tool into a separate top-level window")
        self.btn_popout.clicked.connect(lambda: self.popOutRequested.emit(self))
        hl.addWidget(self.btn_popout)
        lay.addWidget(self.hdr)

        if hasattr(tool_widget, "set_workspace_mode"):
            tool_widget.set_workspace_mode(True, show_inner_sidebar=False)
        elif hasattr(tool_widget, "set_embedded"):
            tool_widget.set_embedded(True)
        self._host = _ConstrainedToolHost(tool_widget, self)
        lay.addWidget(self._host, 1)

        if isinstance(tool_widget, QDialog):
            tool_widget.finished.connect(self._on_embedded_finished)

    def minimumSizeHint(self) -> QSize:
        return QSize(0, 0)

    def sizeHint(self) -> QSize:
        return QSize(640, 420)

    def _on_embedded_finished(self, _res: int = 0):
        if not self._detached and not self._closing:
            self._closing = True
            self.closeRequested.emit(self)

    def detach_widget(self) -> QWidget:
        self._detached = True
        if isinstance(self.tool_widget, QDialog):
            try:
                self.tool_widget.finished.disconnect(self._on_embedded_finished)
            except Exception:
                pass
        self._host.detach_widget()
        return self.tool_widget

    def refresh_icons(self):
        self.btn_popout.setIcon(icon("popout"))


class DetachedToolWindow(QWidget):
    """Top-level popped-out tool window with a one-click Dock as Tab action."""

    dockRequested = Signal(object)
    windowClosed = Signal(object)

    def __init__(
        self,
        tool_widget: QWidget,
        title: str,
        icon_name: str,
        tool_key: str = "",
        project_scoped: bool = True,
        parent=None,
    ):
        super().__init__(parent, STANDARD_RESIZABLE_WINDOW_FLAGS)
        self.tool_widget = tool_widget
        self.tab_title = title
        self.icon_name = icon_name
        self.tool_key = tool_key
        self.project_scoped = project_scoped
        self._docking = False

        self.setWindowTitle(tool_widget.windowTitle() or title)
        self.setWindowIcon(app_icon())
        self.setMinimumSize(460, 340)
        sz = tool_widget.size()
        clamp_window_to_screen(self, max(sz.width(), 1020), max(sz.height(), 660))

        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)

        self.hdr = QFrame()
        self.hdr.setObjectName("ToolTabHeader")
        self.hdr.setFixedHeight(30)
        hl = QHBoxLayout(self.hdr)
        hl.setContentsMargins(10, 2, 8, 2)
        hl.setSpacing(6)
        self.title_lbl = QLabel(f"<b>{title}</b>")
        self.title_lbl.setStyleSheet("font-size: 11.5px;")
        hl.addWidget(self.title_lbl)
        hl.addStretch(1)

        self.btn_dock = QToolButton()
        self.btn_dock.setIcon(icon("dock"))
        self.btn_dock.setIconSize(QSize(13, 13))
        self.btn_dock.setText("Dock as Tab")
        self.btn_dock.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.btn_dock.setStyleSheet("QToolButton { padding: 2px 7px; font-size: 11px; }")
        self.btn_dock.setToolTip("Dock this tool back into the main window as a workspace tab")
        self.btn_dock.clicked.connect(lambda: self.dockRequested.emit(self))
        hl.addWidget(self.btn_dock)
        lay.addWidget(self.hdr)

        self.body_lay = QVBoxLayout()
        self.body_lay.setContentsMargins(0, 0, 0, 0)
        self.body_lay.setSpacing(0)
        lay.addLayout(self.body_lay, 1)

        if hasattr(tool_widget, "set_workspace_mode"):
            tool_widget.set_workspace_mode(True, show_inner_sidebar=True)
        elif hasattr(tool_widget, "set_embedded"):
            tool_widget.set_embedded(True)
        tool_widget.setParent(self)
        tool_widget.setWindowFlags(Qt.Widget)
        tool_widget.setMinimumSize(0, 0)
        tool_widget.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Preferred)
        self.body_lay.addWidget(tool_widget)
        tool_widget.show()

        if isinstance(tool_widget, QDialog):
            tool_widget.finished.connect(self._on_inner_finished)

    def _on_inner_finished(self, _res: int = 0):
        if not self._docking:
            self.close()

    def detach_widget(self) -> QWidget:
        self._docking = True
        if isinstance(self.tool_widget, QDialog):
            try:
                self.tool_widget.finished.disconnect(self._on_inner_finished)
            except Exception:
                pass
        self.body_lay.removeWidget(self.tool_widget)
        self.tool_widget.setParent(None)
        return self.tool_widget

    def refresh_icons(self):
        self.btn_dock.setIcon(icon("dock"))

    def closeEvent(self, ev):
        if not self._docking:
            self.windowClosed.emit(self)
        super().closeEvent(ev)


class MainWindow(QMainWindow):
    def __init__(self, archive: Archive):
        super().__init__()
        self.ar = archive
        self.an = ProjectAnalyser(archive)
        self.pid: Optional[int] = None
        self.undo = QUndoStack(self)
        self.sidebar_undo = QUndoStack(self)
        self._quick_export_filtered_only: bool = False
        self._quick_export_exclude_stale: bool = True
        self._quick_export_reviewed_only: bool = False
        self._quick_export_timer = QTimer(self)
        self._quick_export_timer.setSingleShot(True)
        self._quick_export_timer.timeout.connect(self._reset_quick_export_btn_text)
        self.plot_windows: List[PlotWindow] = []
        self._tool_pages: List[ToolTabPage] = []
        self._detached_windows: List[DetachedToolWindow] = []
        self._plot_counter: int = 0
        self._expanded_projects: set[int] = set()
        self._pending_sidebar_sample: Optional[Tuple[int, int]] = None
        self._proj_qc_filter: str = "all"
        self.prefs: UiPreferences = current_preferences()
        self.setWindowIcon(app_icon())
        clamp_window_to_screen(self, 1420, 840)
        self._build()
        self._apply_preferences(self.prefs, save=False, retheme_app=False)
        self._restore_window_layout()
        self.refresh_projects()
        last = self.ar.setting("last_project")
        if last is not None:
            self.open_project(last)
        if self.prefs.default_tab in (0, 1):
            self.tabs.setCurrentIndex(self.prefs.default_tab)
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
            a.triggered.connect(lambda _checked=False, _fn=fn: _fn())
            menu.addAction(a)
            return a

        f = mb.addMenu("&File")
        act(f, "New Project...", self.new_project, "Ctrl+N")
        act(f, "New Project Folder...", self.new_project_folder)
        act(f, "Import Folder as Project(s)...", self.import_folder_as_projects)
        act(f, "Load Demo Project (Mock Data)", self.load_demo, "Ctrl+Shift+D", "plot")
        act(f, "Project Panels Filter...", self.configure_project_panels)
        act(f, "Rename Project...", self.rename_project)
        act(f, "Remove Project from Viewer...", self.delete_project)
        f.addSeparator()
        a_add = act(f, "Add Samples...", self.add_samples, "Ctrl+K", "add")
        a_add.setIconText("Add Samples")
        self.a_add = a_add
        act(f, "Add Folder to Project...", self.add_folder)
        f.addSeparator()
        act(f, "Import Folder into Archive (Bulk)...", self.bulk_import)
        act(f, "Import Historical Genotypes Table...", self.import_historical_table)
        f.addSeparator()
        self.a_export_studio = act(
            f, "Export Analysis, Plots && Report...", self._trigger_export_shortcut, "Ctrl+P", "report"
        )
        act(f, "Export Plots Studio...", lambda: self.open_export_studio(0), None, "export")
        self.a_export = act(f, "Quick Export Genotypes Table...", self.export_table, "Ctrl+E")
        act(f, "Export Original Sample Files (.fsa)...", self.export_fsa)
        f.addSeparator()
        act(f, "Change Archive Location...", self.change_archive)
        act(f, "Quit", self.close, "Ctrl+Q")

        e = mb.addMenu("&Edit")
        self.a_undo = QAction("Undo", self)
        self.a_undo.setShortcut(QKeySequence.Undo)
        self.a_undo.setShortcutContext(Qt.WindowShortcut)
        self.a_undo.triggered.connect(self._context_undo)
        self.a_redo = QAction("Redo", self)
        self.a_redo.setShortcuts([QKeySequence.Redo, QKeySequence("Ctrl+Y")])
        self.a_redo.setShortcutContext(Qt.WindowShortcut)
        self.a_redo.triggered.connect(self._context_redo)
        e.addAction(self.a_undo)
        e.addAction(self.a_redo)
        e.addSeparator()
        a_copy = QAction("Copy Selected Cells", self)
        a_copy.setShortcut(QKeySequence.Copy)
        a_copy.triggered.connect(self.copy_cells)
        e.addAction(a_copy)
        a_paste = QAction("Paste into Selected Cells", self)
        a_paste.setShortcut(QKeySequence.Paste)
        a_paste.triggered.connect(self.paste_cells)
        e.addAction(a_paste)
        act(e, "Fill Down", self.fill_down, "Ctrl+D")
        act(e, "Multi-Level Sort...", self.open_multi_sort)
        e.addSeparator()
        act(e, "Mark Selected Samples as Reviewed", lambda: self.batch_set_selected("reviewed", 1))
        act(e, "Clear Reviewed Mark on Selected", lambda: self.batch_set_selected("reviewed", 0))
        e.addSeparator()
        act(e, "Remove Selected Samples from Project", self.remove_samples)

        # Native macOS app menu Settings... (Cmd+,) via PreferencesRole
        a_prefs_role = QAction("Settings...", self)
        a_prefs_role.setMenuRole(QAction.PreferencesRole)
        a_prefs_role.setShortcut(QKeySequence.Preferences)
        a_prefs_role.triggered.connect(self.open_preferences)
        e.addAction(a_prefs_role)

        # --- View menu: quick appearance & layout customization ---
        v = mb.addMenu("&View")

        m_theme = v.addMenu("Theme")
        self._theme_group = QActionGroup(self)
        self._theme_group.setExclusive(True)
        self._theme_actions = {}
        for tname in THEME_PRESETS:
            ta = QAction(tname, self)
            ta.setCheckable(True)
            ta.setData(tname)
            ta.triggered.connect(lambda _=False, n=tname: self._set_pref("theme", n))
            self._theme_group.addAction(ta)
            m_theme.addAction(ta)
            self._theme_actions[tname] = ta

        m_accent = v.addMenu("Accent Colour")
        self._accent_group = QActionGroup(self)
        self._accent_group.setExclusive(True)
        self._accent_actions = {}
        for aname in ACCENT_PRESETS:
            aa = QAction(aname, self)
            aa.setCheckable(True)
            aa.setData(aname)
            aa.triggered.connect(lambda _=False, n=aname: self._set_pref("accent", n))
            self._accent_group.addAction(aa)
            m_accent.addAction(aa)
            self._accent_actions[aname] = aa

        m_dens = v.addMenu("Table Row Density")
        self._density_group = QActionGroup(self)
        self._density_group.setExclusive(True)
        self._density_actions = {}
        for dname in TABLE_DENSITY_PX:
            da = QAction(dname, self)
            da.setCheckable(True)
            da.setData(dname)
            da.triggered.connect(lambda _=False, n=dname: self._set_pref("table_density", n))
            self._density_group.addAction(da)
            m_dens.addAction(da)
            self._density_actions[dname] = da

        v.addSeparator()
        self.a_show_sidebar = QAction("Show Projects Sidebar", self)
        self.a_show_sidebar.setCheckable(True)
        self.a_show_sidebar.setShortcut("Ctrl+B")
        self.a_show_sidebar.toggled.connect(lambda on: self._set_pref("show_sidebar", bool(on)))
        v.addAction(self.a_show_sidebar)

        self.a_toolbar_labels = QAction("Show Toolbar Labels", self)
        self.a_toolbar_labels.setCheckable(True)
        self.a_toolbar_labels.toggled.connect(
            lambda on: self._set_pref("toolbar_style", "Icons & Text" if on else "Icons Only")
        )
        v.addAction(self.a_toolbar_labels)

        self.a_show_statusbar = QAction("Show Status Bar", self)
        self.a_show_statusbar.setCheckable(True)
        self.a_show_statusbar.toggled.connect(lambda on: self._set_pref("show_statusbar", bool(on)))
        v.addAction(self.a_show_statusbar)

        self.a_show_tooltips = QAction("Show Hover Tooltips", self)
        self.a_show_tooltips.setCheckable(True)
        self.a_show_tooltips.setToolTip("Show or hide cursor hover explanations across controls, parameters, and table headers")
        self.a_show_tooltips.toggled.connect(lambda on: self._set_pref("show_tooltips", bool(on)))
        v.addAction(self.a_show_tooltips)

        self.a_tabbed_tools = QAction("Open Tools as Tabs in Main Window", self)
        self.a_tabbed_tools.setCheckable(True)
        self.a_tabbed_tools.setToolTip(
            "Open Plots, Size Match Editor, Panel Manager, Sample Inspector, Archive Browser, and Export Studio "
            "as closable tabs inside the main window instead of separate windows"
        )
        self.a_tabbed_tools.toggled.connect(
            lambda on: self._set_pref("tool_open_mode", "Tabs in Main Window" if on else "Separate Windows")
        )
        v.addAction(self.a_tabbed_tools)

        v.addSeparator()
        a_appearance = QAction("Appearance && Layout...", self)
        a_appearance.setMenuRole(QAction.NoRole)
        a_appearance.triggered.connect(self.open_preferences)
        v.addAction(a_appearance)
        act(v, "Reset Appearance && Layout to Defaults", self.reset_appearance_defaults)

        an = mb.addMenu("&Analysis")
        self.a_analyse = act(an, "Analyze", self.analyse, "Ctrl+R", "analyse")
        act(an, "Re-analyze All (Redo Automatic Sizing)", lambda: self.analyse(force=True))
        self.a_plot = act(an, "Display Plots", self.plot_selected, "Ctrl+L", "plot")
        self.a_plot.setIconText("Plots")
        self.a_size = act(an, "Size Match Editor", self.size_match, "Ctrl+M", "sizematch")
        self.a_size.setIconText("Size Match")

        t = mb.addMenu("&Tools")
        self.a_panels = act(t, "Panel Manager", lambda: self.library(0), "Ctrl+J", "panels")
        self.a_panels.setIconText("Panels")
        act(t, "Size Standards...", lambda: self.library(1))
        act(t, "Analysis Methods...", lambda: self.library(2))
        self.a_inspector = act(
            t, "Sample Inspector (Raw Data && EPT)...", self.inspect_selected_sample, "Ctrl+I", "inspector"
        )
        self.a_inspector.setToolTip(
            "Inspect raw ABIF tags, uncorrected fluorescence traces, and EPT run telemetry across project samples (Ctrl+I)"
        )
        self.a_archive = act(t, "Archive Browser", self.archive_browser, "Ctrl+F", "search")
        self.a_archive.setIconText("Archive")
        act(t, "Audit Trail...", self.audit_trail)

        h = mb.addMenu("&Help")
        self.a_check_updates = act(h, "Check for Updates...", self.check_for_updates)
        self.a_check_updates.setToolTip(
            "Check GitHub for a newer release of FragmentMapper (network is only contacted when you click this)."
        )
        h.addSeparator()
        act(h, "About FragmentMapper", self.about)

        # Minimal toolbar
        tb = QToolBar("Main")
        tb.setMovable(False)
        tb.setIconSize(QSize(16, 16))
        tb.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.main_tb = tb

        tb.addAction(self.a_add)

        self.btn_analyse = QToolButton()
        self.btn_analyse.setObjectName("AnalyzeToolBtn")
        self.btn_analyse.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
        self.btn_analyse.setIcon(icon("analyse"))
        self.btn_analyse.setText("Analyze")
        self.btn_analyse.setToolTip("Run size calibration and allele calling (Ctrl+R)")
        self.btn_analyse.clicked.connect(lambda: self.analyse(False))
        tb.addWidget(self.btn_analyse)

        tb.addSeparator()
        for a in (self.a_plot, self.a_size, self.a_panels, self.a_archive):
            tb.addAction(a)
        tb.addSeparator()

        self.a_exp_tb = QAction(icon("export"), "Export", self)
        self.a_exp_tb.setToolTip(
            "Open Export & Print Studio for Plots, Tables, File Renaming, and Full PDF/HTML Reports (Ctrl+P)"
        )
        self.a_exp_tb.triggered.connect(lambda: self.open_export_studio(2))
        tb.addAction(self.a_exp_tb)

        spacer = QWidget()
        spacer.setSizePolicy(spacer.sizePolicy().Policy.Expanding, spacer.sizePolicy().Policy.Preferred)
        tb.addWidget(spacer)

        self.lbl_cols = QLabel("Alleles:")
        self.lbl_cols.setStyleSheet("padding-right: 4px;")
        tb.addWidget(self.lbl_cols)
        self.n_alleles = QComboBox()
        for k in PLOIDY_CHOICES:
            self.n_alleles.addItem(f"{k} allele{'s' if k > 1 else ''}", k)
        self.n_alleles.setCurrentIndex(1)  # 2 alleles default
        self.n_alleles.setMinimumWidth(104)
        self.n_alleles.setToolTip("Choose how many allele/size/height columns to display per marker (diploid = 2, polyploid = 3–8)")
        self.n_alleles.currentIndexChanged.connect(lambda _: self.refresh_genotypes())
        tb.addWidget(self.n_alleles)
        self.addToolBar(tb)

        # Main horizontal splitter: neutral sidebar + clean data workspace
        self.main_split = QSplitter(Qt.Horizontal)
        self.main_split.setChildrenCollapsible(False)
        self.main_split.setHandleWidth(6)

        self.sidebar = QWidget()
        self.sidebar.setObjectName("SidebarPanel")
        self.sidebar.setMinimumWidth(236)
        self.sidebar.setMaximumWidth(480)
        dl = QVBoxLayout(self.sidebar)
        dl.setContentsMargins(10, 12, 10, 10)
        dl.setSpacing(6)

        proj_hdr_row = QHBoxLayout()
        proj_hdr_row.setContentsMargins(0, 0, 0, 0)
        proj_hdr_row.setSpacing(1)
        proj_hdr = QLabel("PROJECTS")
        proj_hdr.setObjectName("SidebarTitle")
        proj_hdr.setSizePolicy(QSizePolicy.Minimum, QSizePolicy.Fixed)
        proj_hdr_row.addWidget(proj_hdr)
        proj_hdr_row.addStretch(1)

        def _mini_btn(ic_name: str, tip: str, slot):
            b = QToolButton()
            b.setAutoRaise(True)
            b.setIcon(icon(ic_name))
            b.setIconSize(QSize(12, 12))
            b.setFixedSize(18, 18)
            b.setStyleSheet(
                "QToolButton { padding: 1px; border: none; border-radius: 4px; background: transparent; }"
            )
            b.setToolTip(tip)
            b.clicked.connect(lambda _checked=False, _slot=slot: _slot())
            return b

        self.btn_proj_undo = _mini_btn("undo", "Undo Projects sidebar change (Cmd/Ctrl+Z while Projects tree is focused)", self.sidebar_undo.undo)
        self.btn_proj_redo = _mini_btn("redo", "Redo Projects sidebar change (Cmd+Shift+Z / Ctrl+Y while Projects tree is focused)", self.sidebar_undo.redo)
        self.btn_proj_undo.setEnabled(False)
        self.btn_proj_redo.setEnabled(False)
        self.sidebar_undo.canUndoChanged.connect(self.btn_proj_undo.setEnabled)
        self.sidebar_undo.canRedoChanged.connect(self.btn_proj_redo.setEnabled)
        self.sidebar_undo.undoTextChanged.connect(
            lambda txt: self.btn_proj_undo.setToolTip(
                f"Undo {txt} (Cmd/Ctrl+Z while Projects tree is focused)"
                if txt
                else "Undo Projects sidebar change (Cmd/Ctrl+Z while Projects tree is focused)"
            )
        )
        self.sidebar_undo.redoTextChanged.connect(
            lambda txt: self.btn_proj_redo.setToolTip(
                f"Redo {txt} (Cmd+Shift+Z / Ctrl+Y while Projects tree is focused)"
                if txt
                else "Redo Projects sidebar change (Cmd+Shift+Z / Ctrl+Y while Projects tree is focused)"
            )
        )
        self.btn_proj_folder = _mini_btn("folder_add", "Create a new folder in the Projects organizer", self.new_project_folder)
        self.btn_proj_up = _mini_btn("up", "Move selected project or folder up", lambda: self.move_selected_project_item(-1))
        self.btn_proj_down = _mini_btn("down", "Move selected project or folder down", lambda: self.move_selected_project_item(1))
        self.btn_proj_del = _mini_btn(
            "trash",
            "Remove selected project or folder from the viewer (never deletes .fsa files on disk; undoable)",
            self.remove_selected_project_item,
        )
        for mb_btn in (
            self.btn_proj_undo,
            self.btn_proj_redo,
            self.btn_proj_folder,
            self.btn_proj_up,
            self.btn_proj_down,
            self.btn_proj_del,
        ):
            proj_hdr_row.addWidget(mb_btn)
        dl.addLayout(proj_hdr_row)

        self.proj_filter = QLineEdit()
        self.proj_filter.setPlaceholderText("Filter projects & samples...")
        self.proj_filter.setClearButtonEnabled(True)
        self.proj_filter.setToolTip("Quickly filter folders, projects, and sample names in the sidebar")
        self.proj_filter.textChanged.connect(lambda _: self.refresh_projects())
        dl.addWidget(self.proj_filter)

        qc_grid = QGridLayout()
        qc_grid.setContentsMargins(0, 0, 0, 0)
        qc_grid.setHorizontalSpacing(4)
        qc_grid.setVerticalSpacing(3)
        qc_grid.setColumnStretch(0, 41)
        qc_grid.setColumnStretch(1, 59)
        self._proj_qc_group = QButtonGroup(self)
        self._proj_qc_group.setExclusive(True)
        self._proj_qc_btns: Dict[str, QToolButton] = {}
        for idx_q, (mode_key, lbl, tip) in enumerate((
            ("all", "All", "Show all samples in expanded projects"),
            ("unreviewed", "Unreviewed", "Show only samples not yet marked Reviewed"),
            ("low_sq", "Low SQ", "Show only samples with Low / Check / Failed sizing quality"),
            ("flagged", "Flagged", "Show only samples with Low SQ, GQ < 0.75, or manually flagged markers (⚑)"),
        )):
            b = QToolButton()
            b.setText(lbl)
            b.setCheckable(True)
            b.setChecked(mode_key == "all")
            b.setToolTip(tip)
            b.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
            b.setStyleSheet("QToolButton { padding: 2px 6px; font-size: 11px; min-height: 21px; }")
            b.clicked.connect(lambda _=False, mk=mode_key: self._set_proj_qc_filter(mk))
            self._proj_qc_group.addButton(b)
            self._proj_qc_btns[mode_key] = b
            qc_grid.addWidget(b, idx_q // 2, idx_q % 2)
        dl.addLayout(qc_grid)

        self.proj_tree = ProjectTreeWidget()
        self.proj_tree.setToolTip(
            "Unified project & sample navigator: expand any project to browse samples, "
            "click or Cmd/Ctrl-click samples to sync active tools (Plot, Size Match, Inspector, Export), "
            "drag-and-drop projects/folders to organize, or right-click for batch actions "
            "(original .fsa files on disk are never touched)."
        )
        self.proj_tree.itemClicked.connect(self._on_project_tree_clicked)
        self.proj_tree.itemSelectionChanged.connect(self._on_project_tree_selection_changed)
        self.proj_tree.itemDoubleClicked.connect(self._on_project_tree_dclicked)
        self.proj_tree.itemExpanded.connect(lambda it: self._on_tree_item_expanded(it, True))
        self.proj_tree.itemCollapsed.connect(lambda it: self._on_tree_item_expanded(it, False))
        self.proj_tree.structureChanged.connect(self._persist_project_tree_structure)
        self.proj_tree.customContextMenuRequested.connect(self._project_tree_context_menu)
        self.proj_tree.deleteRequested.connect(self.remove_selected_project_item)
        self.proj_tree.renameRequested.connect(self._rename_selected_tree_item)
        self.proj_tree.undoRequested.connect(self.sidebar_undo.undo)
        self.proj_tree.redoRequested.connect(self.sidebar_undo.redo)
        dl.addWidget(self.proj_tree, 1)

        btn_new = QPushButton("+  New Project")
        btn_new.setObjectName("PrimaryButton")
        btn_new.setToolTip("Create a new empty project in the selected folder (Ctrl+N)")
        btn_new.clicked.connect(lambda _checked=False: self.new_project())
        dl.addWidget(btn_new)

        btn_imp_folder = QPushButton("Import Folder...")
        btn_imp_folder.setToolTip(
            "Import a local or network/server folder directly as a Project — "
            "or import a parent folder of plate subfolders as a Project Folder with one Project per plate"
        )
        btn_imp_folder.clicked.connect(lambda _checked=False: self.import_folder_as_projects())
        dl.addWidget(btn_imp_folder)

        btn_demo = QPushButton("Load Demo Project")
        btn_demo.setToolTip(
            "Generate an offline 8-sample microsatellite demo project with mock .fsa traces, "
            "panels/bins, QC edge cases, and historical reference calls (Ctrl+Shift+D)"
        )
        btn_demo.clicked.connect(self.load_demo)
        dl.addWidget(btn_demo)

        ar_card = QFrame()
        ar_card.setObjectName("ArchiveCard")
        ar_lay = QVBoxLayout(ar_card)
        ar_lay.setContentsMargins(9, 7, 9, 7)
        self.archive_label = QLabel()
        self.archive_label.setWordWrap(True)
        self.archive_label.setStyleSheet("font-size: 11px;")
        ar_lay.addWidget(self.archive_label)
        dl.addWidget(ar_card)

        self.main_split.addWidget(self.sidebar)

        # Right workspace area — clean, minimal, focused on tables
        workspace = QWidget()
        wl = QVBoxLayout(workspace)
        wl.setContentsMargins(10, 10, 10, 10)
        wl.setSpacing(0)

        self.tabs = QTabWidget()
        self.tabs.setTabsClosable(False)
        self.tabs.setUsesScrollButtons(True)
        self.tabs.setMovable(False)
        self.tabs.tabCloseRequested.connect(self._on_tab_close_requested)
        tbar = self.tabs.tabBar()
        tbar.setContextMenuPolicy(Qt.CustomContextMenu)
        tbar.customContextMenuRequested.connect(self._tab_bar_context_menu)

        # --- Samples tab ---
        self.sm = SamplesModel(self.ar, undo_stack=self.undo)
        self.sp = SortFilterProxy()
        self.sp.setSourceModel(self.sm)
        self.sv = SamplesTableView()
        self.sv.setModel(self.sp)
        self.sv.setSortingEnabled(True)
        self.sv.sortByColumn(-1, Qt.AscendingOrder)
        self.sv.setAlternatingRowColors(True)
        self.sv.setSelectionBehavior(QAbstractItemView.SelectItems)
        self.sv.setEditTriggers(QAbstractItemView.DoubleClicked | QAbstractItemView.EditKeyPressed)
        self.sv.horizontalHeader().setSectionResizeMode(QHeaderView.Interactive)
        self.sv.horizontalHeader().setStretchLastSection(True)
        self.sv.verticalHeader().setDefaultSectionSize(26)
        self.sv.verticalHeader().setVisible(False)
        self.sv.setContextMenuPolicy(Qt.CustomContextMenu)
        self.sv.customContextMenuRequested.connect(self._samples_context_menu)

        self.sv.setItemDelegateForColumn(
            SamplesModel.COL_SAMPLE_TYPE, ComboDelegate(sample_type_items, self.sv, self)
        )
        self.sv.setItemDelegateForColumn(
            SamplesModel.COL_PANEL, ComboDelegate(lambda: [""] + self._available_panels(), self.sv, self)
        )
        self.sv.setItemDelegateForColumn(
            SamplesModel.COL_STD, ComboDelegate(lambda: [""] + list(self.ar.size_standards()), self.sv, self)
        )
        self.sv.setItemDelegateForColumn(
            SamplesModel.COL_METHOD, ComboDelegate(lambda: list(self.ar.methods()), self.sv, self)
        )
        self.sv.doubleClicked.connect(self._sample_dclick)
        self.sp.multiSortChanged.connect(self._update_sort_buttons)

        sw = QWidget()
        sl = QVBoxLayout(sw)
        sl.setContentsMargins(8, 8, 8, 8)
        sl.setSpacing(6)
        sf_row = QHBoxLayout()
        sf_row.setSpacing(6)
        self.s_filter = QLineEdit()
        self.s_filter.setMinimumWidth(65)
        self.s_filter.setPlaceholderText("Filter samples by file, sample name, panel, well, or status...")
        self.s_filter.setClearButtonEnabled(True)
        self.s_filter.textChanged.connect(self.sp.setFilterFixedString)
        sf_row.addWidget(self.s_filter, 1)

        self.s_unrev = QCheckBox("Unreviewed")
        self.s_unrev.setToolTip("Show only samples not yet marked as Reviewed (helpful when resuming large runs)")
        self.s_unrev.toggled.connect(self._sfilter)
        sf_row.addWidget(self.s_unrev)

        self.btn_batch = QPushButton("Set Selected ▾")
        self.btn_batch.setStyleSheet("padding: 4px 10px;")
        self.btn_batch.setToolTip(
            "Assign Panel, Size Standard, Analysis Method, Sample Type, or Reviewed status to all selected samples at once"
        )
        self.btn_batch.clicked.connect(self._show_batch_menu)
        sf_row.addWidget(self.btn_batch)

        self.btn_proj_panels = QPushButton("Panels...")
        self.btn_proj_panels.setStyleSheet("padding: 4px 10px;")
        self.btn_proj_panels.setToolTip(
            "Filter which installed panels appear in the Panel dropdown for this project"
        )
        self.btn_proj_panels.clicked.connect(self.configure_project_panels)
        sf_row.addWidget(self.btn_proj_panels)

        self.btn_s_sort = QPushButton("Multi-Sort...")
        self.btn_s_sort.setStyleSheet("padding: 4px 10px;")
        self.btn_s_sort.setToolTip("Sort samples by multiple columns (e.g. Sample Name → Panel), or Shift+Click headers")
        self.btn_s_sort.clicked.connect(lambda: self.open_multi_sort(for_genotypes=False))
        sf_row.addWidget(self.btn_s_sort)

        btn_fill = QPushButton("Fill Down")
        btn_fill.setStyleSheet("padding: 4px 10px;")
        btn_fill.setToolTip("Copy top selected cell value down to all selected rows (Ctrl+D)")
        btn_fill.clicked.connect(self.fill_down)
        sf_row.addWidget(btn_fill)

        self.btn_inspect_raw = QPushButton("Inspector")
        self.btn_inspect_raw.setStyleSheet("padding: 4px 10px;")
        self.btn_inspect_raw.setIcon(icon("inspector"))
        self.btn_inspect_raw.setIconSize(QSize(14, 14))
        self.btn_inspect_raw.setToolTip(
            "Open the project-wide Sample Inspector to examine ABIF metadata tags, raw uncorrected fluorescence traces, "
            "and capillary EPT run telemetry, with instant switching between samples (Ctrl+I)"
        )
        self.btn_inspect_raw.clicked.connect(lambda: self.inspect_selected_sample())
        sf_row.addWidget(self.btn_inspect_raw)

        sl.addLayout(sf_row)
        sl.addWidget(self.sv)
        self.tabs.addTab(sw, "Samples")

        # --- Genotypes tab ---
        self.gm = GenotypesModel(self.ar, undo_stack=self.undo)
        self.gm.reviewStatusChanged.connect(self._on_marker_review_changed)
        self.gp = SortFilterProxy()
        self.gp.setSourceModel(self.gm)
        self.gv = QTableView()
        self.gv.setModel(self.gp)
        self.gv.setSortingEnabled(True)
        self.gv.sortByColumn(-1, Qt.AscendingOrder)
        self.gv.setAlternatingRowColors(True)
        self.gv.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.gv.setSelectionMode(QAbstractItemView.ExtendedSelection)
        self.gv.setContextMenuPolicy(Qt.CustomContextMenu)
        self.gv.customContextMenuRequested.connect(self._genotypes_context_menu)
        self.gv.horizontalHeader().setStretchLastSection(True)
        self.gv.verticalHeader().setDefaultSectionSize(26)
        self.gv.verticalHeader().setVisible(False)
        self.gv.doubleClicked.connect(self._genotype_dclick)
        self.gp.multiSortChanged.connect(self._update_sort_buttons)

        gw = QWidget()
        gl = QVBoxLayout(gw)
        gl.setContentsMargins(8, 8, 8, 8)
        gl.setSpacing(6)
        fl = QHBoxLayout()
        fl.setSpacing(6)
        self.g_filter = QLineEdit()
        self.g_filter.setMinimumWidth(60)
        self.g_filter.setPlaceholderText("Filter genotypes by sample, marker, allele, dye, or flag...")
        self.g_filter.setClearButtonEnabled(True)
        self.g_filter.textChanged.connect(self.gp.setFilterFixedString)
        fl.addWidget(self.g_filter, 1)
        self.c_flag = QCheckBox("Flagged")
        self.c_flag.setToolTip("Show only calls with GQ below Pass threshold or manually flagged (⚑)")
        self.c_flag.toggled.connect(self._gfilter)
        self.c_mis = QCheckBox("Mismatches")
        self.c_mis.setToolTip("Show only calls mismatching imported Historical reference genotypes")
        self.c_mis.toggled.connect(self._gfilter)
        fl.addWidget(self.c_flag)
        fl.addWidget(self.c_mis)

        self.g_review_cb = QComboBox()
        self.g_review_cb.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.g_review_cb.setMinimumContentsLength(8)
        self.g_review_cb.setToolTip("Filter individual marker calls by manual review status")
        self.g_review_cb.addItem("Review: All", "all")
        self.g_review_cb.addItem("⚑ Flagged", "flagged")
        self.g_review_cb.addItem("✓ Reviewed", "reviewed")
        self.g_review_cb.addItem("Unreviewed", "unreviewed")
        self.g_review_cb.currentIndexChanged.connect(lambda _idx=0: self._gfilter())
        fl.addWidget(self.g_review_cb)

        self.btn_g_rev = QPushButton("✓ Review")
        self.btn_g_rev.setStyleSheet("padding: 4px 10px;")
        self.btn_g_rev.setToolTip("Mark selected marker row(s) as Reviewed (independently per marker; undoable)")
        self.btn_g_rev.clicked.connect(lambda _=False: self._set_selected_genotypes_review("reviewed"))
        fl.addWidget(self.btn_g_rev)

        self.btn_g_flag = QPushButton("⚑ Flag")
        self.btn_g_flag.setStyleSheet("padding: 4px 10px;")
        self.btn_g_flag.setToolTip("Flag selected marker row(s) to inspect again later (independently per marker; undoable)")
        self.btn_g_flag.clicked.connect(lambda _=False: self._set_selected_genotypes_review("flagged"))
        fl.addWidget(self.btn_g_flag)

        self.btn_g_sort = QPushButton("Sort...")
        self.btn_g_sort.setStyleSheet("padding: 4px 10px;")
        self.btn_g_sort.setToolTip("Sort genotypes by multiple columns (e.g. Marker → Sample Name)")
        self.btn_g_sort.clicked.connect(lambda _=False: self.open_multi_sort(for_genotypes=True))
        fl.addWidget(self.btn_g_sort)

        self.btn_g_export = QPushButton("Export ▾")
        self.btn_g_export.setStyleSheet("padding: 4px 10px;")
        self.btn_g_export.setToolTip(
            "Fast one-click export of the genotype table as Long, Wide Matrix, or Binary 0/1 "
            "in .txt/.tsv, .csv, .html, or directly to the clipboard without opening Export Studio"
        )
        self.btn_g_export.clicked.connect(self._show_quick_export_menu)
        fl.addWidget(self.btn_g_export)

        gl.addLayout(fl)
        gl.addWidget(self.gv)
        self.tabs.addTab(gw, "Genotypes")

        # Permanent tabs (0 = Samples, 1 = Genotypes) never show close buttons
        for perm_i in (0, 1):
            self.tabs.tabBar().setTabButton(perm_i, QTabBar.RightSide, None)
            self.tabs.tabBar().setTabButton(perm_i, QTabBar.LeftSide, None)

        self.tabs.currentChanged.connect(self._on_workspace_tab_changed)
        wl.addWidget(self.tabs, 1)
        self.main_split.addWidget(workspace)
        self.main_split.setStretchFactor(1, 1)
        self.main_split.setSizes([248, max(760, self.width() - 248)])
        self.setCentralWidget(self.main_split)
        self.statusBar().showMessage(
            "Ready — Double-click dropdown cells to edit (applies to all selected rows) · Ctrl+C / Ctrl+V copies & pastes cells · View menu customizes theme & layout."
        )

    # ---------------------------------------- Appearance & Layout Preferences
    def _set_pref(self, key: str, value):
        if getattr(self.prefs, key, None) == value:
            return
        new_prefs = replace(self.prefs, **{key: value})
        self._apply_preferences(new_prefs, save=True, retheme_app=True)

    def open_preferences(self):
        dlg = AppearancePreferencesDialog(self.prefs, parent=self)
        dlg.preferencesApplied.connect(lambda p: self._apply_preferences(p, save=True, retheme_app=True))
        dlg.exec()

    def reset_appearance_defaults(self):
        self._apply_preferences(UiPreferences(), save=True, retheme_app=True)
        self.main_split.setSizes([248, max(600, self.width() - 248)])
        self.statusBar().showMessage("Appearance and workspace layout restored to defaults.", 5000)

    def _refresh_toolbar_icons(self):
        self.a_add.setIcon(icon("add"))
        self.a_analyse.setIcon(icon("analyse"))
        self.btn_analyse.setIcon(icon("analyse"))
        self.a_plot.setIcon(icon("plot"))
        self.a_size.setIcon(icon("sizematch"))
        self.a_inspector.setIcon(icon("inspector"))
        if hasattr(self, "btn_inspect_raw"):
            self.btn_inspect_raw.setIcon(icon("inspector"))
        self.a_panels.setIcon(icon("panels"))
        self.a_archive.setIcon(icon("search"))
        self.a_exp_tb.setIcon(icon("export"))
        self.a_export_studio.setIcon(icon("report"))
        tbar = self.tabs.tabBar()
        for tp in self._tool_pages:
            tp.refresh_icons()
            idx = self.tabs.indexOf(tp)
            if idx >= 0:
                self.tabs.setTabIcon(idx, icon(tp.icon_name))
                cb = tbar.tabButton(idx, QTabBar.RightSide)
                if cb is not None:
                    cb.update()
        for dw in self._detached_windows:
            dw.refresh_icons()
        if hasattr(self, "btn_proj_folder"):
            self.btn_proj_undo.setIcon(icon("undo"))
            self.btn_proj_redo.setIcon(icon("redo"))
            self.btn_proj_folder.setIcon(icon("folder_add"))
            self.btn_proj_up.setIcon(icon("up"))
            self.btn_proj_down.setIcon(icon("down"))
            self.btn_proj_del.setIcon(icon("trash"))
        if hasattr(self, "proj_tree"):
            self.refresh_projects()

    def _apply_preferences(self, prefs: UiPreferences, save: bool = True, retheme_app: bool = True):
        self.prefs = prefs
        if save:
            save_preferences(prefs)
        app = QApplication.instance()
        if retheme_app and app is not None:
            apply_desktop_theme(app, prefs)

        # Toolbar display mode
        tb_style_map = {
            "Icons & Text": Qt.ToolButtonTextBesideIcon,
            "Icons Only": Qt.ToolButtonIconOnly,
            "Text Only": Qt.ToolButtonTextOnly,
        }
        tb_style = tb_style_map.get(prefs.toolbar_style, Qt.ToolButtonTextBesideIcon)
        self.main_tb.setToolButtonStyle(tb_style)
        self.btn_analyse.setToolButtonStyle(tb_style)
        self._refresh_toolbar_icons()
        if self.main_tb.layout() is not None:
            self.main_tb.layout().invalidate()
            self.main_tb.layout().activate()
        self.n_alleles.setVisible(True)

        # Sidebar & Status bar
        self.sidebar.setVisible(prefs.show_sidebar)
        self.statusBar().setVisible(prefs.show_statusbar)

        # Table row density
        row_h = TABLE_DENSITY_PX.get(prefs.table_density, 26)
        self.sv.verticalHeader().setDefaultSectionSize(row_h)
        self.gv.verticalHeader().setDefaultSectionSize(row_h)
        self.sv.viewport().update()
        self.gv.viewport().update()

        # Sync View menu check states without re-triggering signals
        for name, act_item in self._theme_actions.items():
            act_item.blockSignals(True)
            act_item.setChecked(name == prefs.theme)
            act_item.blockSignals(False)
        for name, act_item in self._accent_actions.items():
            act_item.blockSignals(True)
            act_item.setChecked(name == prefs.accent)
            act_item.blockSignals(False)
        for name, act_item in self._density_actions.items():
            act_item.blockSignals(True)
            act_item.setChecked(name == prefs.table_density)
            act_item.blockSignals(False)
        for act_item, val in (
            (self.a_show_sidebar, prefs.show_sidebar),
            (self.a_toolbar_labels, prefs.toolbar_style != "Icons Only"),
            (self.a_show_statusbar, prefs.show_statusbar),
            (self.a_show_tooltips, prefs.show_tooltips),
            (self.a_tabbed_tools, prefs.tool_open_mode == "Tabs in Main Window"),
        ):
            act_item.blockSignals(True)
            act_item.setChecked(val)
            act_item.blockSignals(False)

        self._update_title()
        tbar = self.tabs.tabBar()
        tbar.update()
        for idx in range(tbar.count()):
            btn = tbar.tabButton(idx, QTabBar.RightSide)
            if btn is not None:
                btn.update()

        # Propagate live appearance updates to ALL open docked & detached tools
        for w in list(self.plot_windows):
            if hasattr(w, "apply_appearance"):
                w.apply_appearance(prefs)
        for tp in list(self._tool_pages):
            if not isinstance(tp.tool_widget, PlotWindow) and hasattr(tp.tool_widget, "apply_appearance"):
                tp.tool_widget.apply_appearance(prefs)
        for dw in list(self._detached_windows):
            if not isinstance(dw.tool_widget, PlotWindow) and hasattr(dw.tool_widget, "apply_appearance"):
                dw.tool_widget.apply_appearance(prefs)

    def _restore_window_layout(self):
        if not self.prefs.remember_geometry:
            return
        s = QSettings("FragmentMapper", "FragmentMapper")
        geo = s.value("main_window/geometry")
        if geo is not None:
            try:
                self.restoreGeometry(geo)
            except Exception:
                pass
        sp = s.value("main_window/splitter")
        if sp is not None:
            try:
                self.main_split.restoreState(sp)
            except Exception:
                pass

    def closeEvent(self, ev):
        for dw in list(self._detached_windows):
            try:
                dw.close()
            except Exception:
                pass
        if self.prefs.remember_geometry:
            s = QSettings("FragmentMapper", "FragmentMapper")
            s.setValue("main_window/geometry", self.saveGeometry())
            s.setValue("main_window/splitter", self.main_split.saveState())
            s.sync()
        super().closeEvent(ev)

    def _current_ploidy_cols(self) -> int:
        return int(self.n_alleles.currentData() or 2)

    def _available_panels(self) -> List[str]:
        all_p = list(self.ar.panels())
        if self.pid is None:
            return all_p
        allowed = self.ar.project_allowed_panels(self.pid)
        if not allowed:
            return all_p
        allowed_set = set(allowed)
        filtered = [p for p in all_p if p in allowed_set]
        return filtered if filtered else all_p

    def _update_project_panels_btn(self):
        all_p = list(self.ar.panels())
        allowed = self.ar.project_allowed_panels(self.pid) if self.pid is not None else []
        if allowed and len(allowed) < len(all_p):
            self.btn_proj_panels.setText(f"Panels ({len(allowed)}/{len(all_p)})")
        else:
            self.btn_proj_panels.setText("Panels...")

    def configure_project_panels(self):
        if not self._need_project():
            return
        all_p = list(self.ar.panels())
        if not all_p:
            QMessageBox.information(
                self, "Project Panels", "No panels are stored yet. Open Tools → Panel Manager to create or import panels."
            )
            return
        cur = self.ar.project_allowed_panels(self.pid)
        dlg = ProjectPanelsDialog(all_p, cur, parent=self)
        if dlg.exec() == QDialog.Accepted:
            subset = dlg.selected_subset()
            self.ar.set_project_allowed_panels(self.pid, subset)
            self._update_project_panels_btn()
            n_txt = f"{len(subset)} of {len(all_p)}" if subset else f"all {len(all_p)}"
            self.statusBar().showMessage(f"Project Panel dropdowns updated: showing {n_txt} panel(s).", 6000)

    def _sfilter(self):
        self.sp.only_unreviewed = self.s_unrev.isChecked()
        self.sp.invalidate()

    def _gfilter(self):
        self.gp.only_flagged = self.c_flag.isChecked()
        self.gp.only_mismatch = self.c_mis.isChecked()
        self.gp.review_filter = str(self.g_review_cb.currentData() or "all") if hasattr(self, "g_review_cb") else "all"
        self.gp.invalidate()

    def _selected_genotype_rows(self) -> List[dict]:
        if self.gv.selectionModel() is None:
            return []
        src_rows = sorted(
            {self.gp.mapToSource(idx).row() for idx in self.gv.selectionModel().selectedRows()}
        )
        return [self.gm.rows[r] for r in src_rows if 0 <= r < len(self.gm.rows)]

    def _set_selected_genotypes_review(self, status: str):
        sel = self._selected_genotype_rows()
        if not sel:
            QMessageBox.information(
                self,
                "Marker Review Status",
                "Select one or more rows in the Genotypes table first (Cmd/Ctrl+Click or Shift+Click for multiple).",
            )
            return
        n = self.gm.set_review_statuses(sel, status)
        if n > 0:
            lbl = {"reviewed": "✓ Reviewed", "flagged": "⚑ Flagged", "": "Unreviewed"}[status]
            self.statusBar().showMessage(f"Set {n} marker call(s) to {lbl} (Ctrl+Z to undo).", 5000)

    def _on_marker_review_changed(self, pid: int):
        if pid != self.pid:
            return
        for w in list(self.plot_windows):
            if w.pid == pid and hasattr(w, "reload_marker_review_statuses"):
                w.reload_marker_review_statuses()
        self.refresh_projects()

    def _genotypes_context_menu(self, pos: QPoint):
        if self.pid is None:
            return
        idx = self.gv.indexAt(pos)
        if idx.isValid() and not self.gv.selectionModel().isRowSelected(idx.row(), QModelIndex()):
            self.gv.selectRow(idx.row())
        sel = self._selected_genotype_rows()
        if not sel:
            return
        menu = QMenu(self)
        n = len(sel)
        lbl_target = f"{sel[0]['marker']}" if n == 1 else f"{n} selected markers"
        menu.addAction(
            f"✓ Mark {lbl_target} as Reviewed",
            lambda _=False: self._set_selected_genotypes_review("reviewed"),
        )
        menu.addAction(
            f"⚑ Flag {lbl_target} for Later Review",
            lambda _=False: self._set_selected_genotypes_review("flagged"),
        )
        menu.addAction(
            f"Clear Review Status ({lbl_target})",
            lambda _=False: self._set_selected_genotypes_review(""),
        )
        menu.addSeparator()
        first = sel[0]
        menu.addAction(
            f"Inspect {first['marker']} in Samples Plot",
            lambda _=False, g=first: self._open_plot(
                [r for r in self.sm.rows if r["sample_id"] == g["sample_id"]], g["marker"]
            ),
        )
        menu.exec(self.gv.viewport().mapToGlobal(pos))

    def _update_sort_buttons(self):
        ns = len(self.sp.multi_sort_specs)
        self.btn_s_sort.setText(f"Multi-Sort ({ns})" if ns > 1 else "Multi-Sort...")
        ng = len(self.gp.multi_sort_specs)
        self.btn_g_sort.setText(f"Multi-Sort ({ng})" if ng > 1 else "Multi-Sort...")

    def open_multi_sort(self, for_genotypes: Optional[bool] = None):
        if for_genotypes is None:
            for_genotypes = self.tabs.currentIndex() == 1
        if for_genotypes:
            cols = list(self.gm.cols)
            proxy = self.gp
        else:
            cols = list(SamplesModel.COLS)
            proxy = self.sp
        dlg = MultiSortDialog(cols, proxy.multi_sort_specs, parent=self)
        if dlg.exec() == QDialog.Accepted:
            specs = dlg.specs()
            proxy.set_multi_sort(specs)
            if specs:
                desc = " → ".join(
                    f"{cols[c]} ({'Asc' if o == Qt.AscendingOrder else 'Desc'})" for c, o in specs
                )
                self.statusBar().showMessage(f"Sorted by: {desc}", 7000)
            else:
                self.statusBar().showMessage("Sort order reset.", 4000)

    # ------------------------------------ Batch Edit & Copy/Paste on Samples
    def _build_batch_menu(self, menu: QMenu):
        sel_rows = self._selected_proxy_rows()
        n = len(sel_rows)
        suffix = f" ({n} selected)" if n else ""

        m_panel = menu.addMenu(f"Set Panel{suffix}")
        m_panel.addAction("(Clear Panel)", lambda: self.batch_set_selected("panel", ""))
        for p in self._available_panels():
            m_panel.addAction(p, lambda v=p: self.batch_set_selected("panel", v))

        m_std = menu.addMenu(f"Set Size Standard{suffix}")
        m_std.addAction("(Clear Size Standard)", lambda: self.batch_set_selected("size_standard", ""))
        for s in self.ar.size_standards():
            m_std.addAction(s, lambda v=s: self.batch_set_selected("size_standard", v))

        m_meth = menu.addMenu(f"Set Analysis Method{suffix}")
        for m in self.ar.methods():
            m_meth.addAction(m, lambda v=m: self.batch_set_selected("method", v))

        m_type = menu.addMenu(f"Set Sample Type{suffix}")
        for st in sample_type_items():
            m_type.addAction(st, lambda v=st: self.batch_set_selected("sample_type", v))

        menu.addSeparator()
        menu.addAction("✓ Mark Selected as Reviewed", lambda: self.batch_set_selected("reviewed", 1))
        menu.addAction("Clear Reviewed Mark on Selected", lambda: self.batch_set_selected("reviewed", 0))

    def _show_batch_menu(self):
        if not self._need_project():
            return
        menu = QMenu(self)
        self._build_batch_menu(menu)
        menu.exec(self.btn_batch.mapToGlobal(QPoint(0, self.btn_batch.height())))

    def _samples_context_menu(self, pos: QPoint):
        if self.pid is None:
            return
        menu = QMenu(self)
        self._build_batch_menu(menu)
        menu.addSeparator()
        menu.addAction("Copy Selected Cells (Ctrl+C)", self.copy_cells)
        menu.addAction("Paste into Selected Cells (Ctrl+V)", self.paste_cells)
        menu.addAction("Fill Down (Ctrl+D)", self.fill_down)
        menu.addSeparator()
        menu.addAction("Display Plots for Selected (Ctrl+L)", lambda _checked=False: self.plot_selected())
        menu.addAction("Size Match Editor for Selected (Ctrl+M)", lambda _checked=False: self.size_match())
        menu.addAction("Sample Info / Raw Data && EPT... (Ctrl+I)", lambda _checked=False: self.inspect_selected_sample())
        menu.addSeparator()
        menu.addAction("Remove Selected from Project", self.remove_samples)
        menu.exec(self.sv.viewport().mapToGlobal(pos))

    def _selected_proxy_rows(self) -> List[int]:
        if self.sv.selectionModel() is None:
            return []
        return sorted({i.row() for i in self.sv.selectionModel().selectedIndexes()})

    def batch_set_selected(self, field: str, value):
        if not self._need_project():
            return
        proxy_rows = self._selected_proxy_rows()
        if not proxy_rows:
            QMessageBox.information(self, "No Selection", "Select one or more samples in the Samples table first.")
            return
        col_map = {
            "reviewed": SamplesModel.COL_REVIEWED,
            "sample_type": SamplesModel.COL_SAMPLE_TYPE,
            "panel": SamplesModel.COL_PANEL,
            "size_standard": SamplesModel.COL_STD,
            "method": SamplesModel.COL_METHOD,
        }
        col = col_map[field]
        role = Qt.CheckStateRole if field == "reviewed" else Qt.EditRole
        set_val = (Qt.Checked if value else Qt.Unchecked) if field == "reviewed" else value
        src_rows = sorted({self.sp.mapToSource(self.sp.index(r, 0)).row() for r in proxy_rows})
        self.undo.beginMacro(f"set {field.replace('_', ' ')} ({len(src_rows)} samples)")
        try:
            for sr in src_rows:
                self.sm.setData(self.sm.index(sr, col), set_val, role)
        finally:
            self.undo.endMacro()
        default_keys = {"panel": "default_panel", "size_standard": "default_std", "method": "default_method"}
        if field in default_keys and value:
            self.ar.set_setting(default_keys[field], value)
        self.statusBar().showMessage(f"Updated {field.replace('_', ' ')} across {len(src_rows)} selected sample(s).", 5000)

    def copy_cells(self):
        view = self.gv if self.tabs.currentIndex() == 1 else self.sv
        if view.selectionModel() is None:
            return
        idxs = view.selectionModel().selectedIndexes()
        if not idxs:
            return
        rows = sorted({i.row() for i in idxs})
        cols = sorted({i.column() for i in idxs})
        lookup = {(i.row(), i.column()): i for i in idxs}
        model = view.model()
        lines = []
        for r in rows:
            vals = []
            for c in cols:
                idx = lookup.get((r, c))
                if idx is None:
                    vals.append("")
                else:
                    v = model.data(idx, Qt.EditRole)
                    if v is None or v == "":
                        v = model.data(idx, Qt.DisplayRole)
                    vals.append("" if v is None else str(v))
            lines.append("\t".join(vals))
        QApplication.clipboard().setText("\n".join(lines))
        self.statusBar().showMessage(f"Copied {len(rows)} row(s) × {len(cols)} column(s) to clipboard.", 4000)

    def paste_cells(self):
        if self.tabs.currentIndex() == 1:
            # Allow pasting into Comment column in Genotypes tab if selected
            raw = QApplication.clipboard().text()
            if not raw or self.gv.selectionModel() is None:
                return
            val = raw.splitlines()[0].split("\t")[0].strip()
            comment_col = self.gm.cols.index("Comment")
            target_rows = sorted({i.row() for i in self.gv.selectionModel().selectedIndexes()})
            self.undo.beginMacro(f"paste comment ({len(target_rows)} rows)")
            try:
                for r in target_rows:
                    self.gp.setData(self.gp.index(r, comment_col), val, Qt.EditRole)
            finally:
                self.undo.endMacro()
            return

        if self.pid is None or self.sv.selectionModel() is None:
            return
        raw = QApplication.clipboard().text()
        if raw is None or raw == "":
            return
        raw_clean = raw.rstrip("\r\n")
        grid = [line.split("\t") for line in raw_clean.splitlines()] if raw_clean else [[""]]
        idxs = self.sv.selectionModel().selectedIndexes()
        if not idxs:
            return

        editable_cols = set(SamplesModel.EDITABLE.keys()) | {SamplesModel.COL_REVIEWED}
        sel_rows = sorted({i.row() for i in idxs})
        sel_cols = sorted({i.column() for i in idxs})
        n_updated = 0

        if len(grid) == 1 and len(grid[0]) == 1:
            # Single copied value -> map all selected editable cells to source indices first
            val = grid[0][0].strip()
            src_targets = [
                self.sp.mapToSource(i) for i in idxs if i.column() in editable_cols
            ]
            if src_targets:
                self.undo.beginMacro(f"paste into {len(src_targets)} cell(s)")
                try:
                    for si in src_targets:
                        if self.sm.setData(si, val, Qt.EditRole):
                            n_updated += 1
                finally:
                    self.undo.endMacro()
        elif len(grid) == 1 and len(grid[0]) > 1:
            c0 = sel_cols[0]
            src_targets = []
            for r in sel_rows:
                for dc, val in enumerate(grid[0]):
                    c = c0 + dc
                    if c < self.sp.columnCount() and c in editable_cols:
                        src_targets.append((self.sp.mapToSource(self.sp.index(r, c)), val.strip()))
            if src_targets:
                self.undo.beginMacro(f"paste into {len(src_targets)} cell(s)")
                try:
                    for si, val in src_targets:
                        if self.sm.setData(si, val, Qt.EditRole):
                            n_updated += 1
                finally:
                    self.undo.endMacro()
        else:
            r0, c0 = sel_rows[0], sel_cols[0]
            src_targets = []
            for dr, row_vals in enumerate(grid):
                r = r0 + dr
                if r >= self.sp.rowCount():
                    break
                for dc, val in enumerate(row_vals):
                    c = c0 + dc
                    if c < self.sp.columnCount() and c in editable_cols:
                        src_targets.append((self.sp.mapToSource(self.sp.index(r, c)), val.strip()))
            if src_targets:
                self.undo.beginMacro(f"paste into {len(src_targets)} cell(s)")
                try:
                    for si, val in src_targets:
                        if self.sm.setData(si, val, Qt.EditRole):
                            n_updated += 1
                finally:
                    self.undo.endMacro()

        self.statusBar().showMessage(f"Pasted clipboard into {n_updated} cell(s).", 4000)

    def _update_title(self):
        name = ""
        if self.pid is not None:
            r = self.ar.con.execute("SELECT name FROM projects WHERE id=?", (self.pid,)).fetchone()
            name = r[0] if r else ""
        self.setWindowTitle(f"FragmentMapper {__version__}" + (f"  —  {name}" if name else ""))
        db_short = os.path.basename(self.ar.db_path)
        tok = active_theme_tokens()
        self.archive_label.setText(
            f"<b style='color:{tok['text']};'>Archive:</b> {db_short}<br>"
            f"<b>{self.ar.count_samples():,}</b> indexed <code>.fsa</code> files<br>"
            f"<b>{self.ar.count_historical():,}</b> historical calls"
        )
        self.archive_label.setToolTip(self.ar.db_path)
        self._update_project_panels_btn()

    # -------------------------------------------------------- projects & folders
    def _sync_active_project_after_sidebar_change(self):
        """Reconcile active project view after a sidebar Undo/Redo or structural change."""
        if self.pid is not None:
            still_ok = self.ar.con.execute("SELECT 1 FROM projects WHERE id=?", (self.pid,)).fetchone()
            if still_ok:
                self.sm.load(self.pid)
                self.refresh_genotypes()
                self.refresh_projects()
                self._update_title()
                return
        remaining = self.ar.projects()
        if remaining:
            self.open_project(int(remaining[0]["id"]))
        else:
            self.pid = None
            self.ar.set_setting("last_project", None)
            self.sm.load(None)
            self.gm.load(None)
            self.refresh_projects()
            self._update_title()

    def _record_sidebar_change(
        self,
        before_snap: dict,
        label: str,
        *,
        include_after_project_ids: Optional[List[int]] = None,
        delete_missing_on_redo: bool = False,
        delete_missing_on_undo: bool = False,
    ):
        after_snap = self.ar.snapshot_project_workspace(include_project_ids=include_after_project_ids)
        self.sidebar_undo.push(
            SidebarWorkspaceCommand(
                self,
                before_snap,
                after_snap,
                label,
                delete_missing_on_redo=delete_missing_on_redo,
                delete_missing_on_undo=delete_missing_on_undo,
            )
        )

    def _set_proj_qc_filter(self, mode: str):
        self._proj_qc_filter = mode if mode in ("all", "low_sq", "flagged", "unreviewed") else "all"
        if self._proj_qc_filter != "all" and self.pid is not None:
            self._expanded_projects.add(int(self.pid))
        self.refresh_projects()

    def _project_samples_matching(self, pid: int, flt: str) -> List[dict]:
        """Return project_samples rows matching text *flt* and the active sidebar QC chip filter."""
        rows = [dict(r) for r in self.ar.project_samples(pid)]
        qc = getattr(self, "_proj_qc_filter", "all")
        if qc == "low_sq":
            rows = [r for r in rows if sample_sizing_status(r)[0] != "pass"]
        elif qc == "flagged":
            low_gq_sids = {
                int(x[0])
                for x in self.ar.con.execute(
                    "SELECT DISTINCT sample_id FROM calls WHERE project_id=? AND (gq < 0.75 OR review_status = 'flagged')",
                    (int(pid),),
                )
            }
            rows = [
                r
                for r in rows
                if sample_sizing_status(r)[0] != "pass" or int(r["sample_id"]) in low_gq_sids
            ]
        elif qc == "unreviewed":
            rows = [r for r in rows if not bool(int(r.get("reviewed") or 0))]
        if not flt:
            return rows
        q = flt.lower()
        return [
            r
            for r in rows
            if q in str(r.get("sample_name") or "").lower()
            or q in str(r.get("file_name") or "").lower()
            or q in str(r.get("well") or "").lower()
        ]

    def _populate_project_sample_children(
        self, proj_item: QTreeWidgetItem, pid: int, flt: str = "", pending_sample: Optional[Tuple[int, int]] = None
    ) -> Optional[QTreeWidgetItem]:
        """Populate sample child items directly under a project node in the Projects sidebar."""
        proj_item.takeChildren()
        rows = self._project_samples_matching(pid, flt)
        if not rows:
            if getattr(self, "_proj_qc_filter", "all") != "all" or flt:
                ph = QTreeWidgetItem(["(No matching samples)"])
                ph.setData(0, ProjectTreeWidget.ROLE_KIND, "placeholder")
                ph.setFlags(Qt.NoItemFlags)
                proj_item.addChild(ph)
            else:
                proj_item.setChildIndicatorPolicy(QTreeWidgetItem.DontShowIndicator)
            return None
        dark = is_dark_theme()
        dot_cache: dict[str, object] = {}
        call_rev = self.ar.project_call_review_statuses(pid)
        flagged_by_sid: Dict[int, List[str]] = {}
        reviewed_by_sid: Dict[int, List[str]] = {}
        for (c_sid, c_mk), c_st in call_rev.items():
            if c_st == "flagged":
                flagged_by_sid.setdefault(c_sid, []).append(c_mk)
            elif c_st == "reviewed":
                reviewed_by_sid.setdefault(c_sid, []).append(c_mk)
        matched_sel: Optional[QTreeWidgetItem] = None
        for r in rows:
            sid = int(r["sample_id"])
            sname = str(r.get("sample_name") or "").strip() or str(r.get("file_name") or f"Sample {sid}")
            fname = str(r.get("file_name") or "")
            well = str(r.get("well") or "").strip()
            panel = str(r.get("panel") or "").strip()
            reviewed = bool(int(r.get("reviewed") or 0))
            status, sq = sample_sizing_status(r)
            if status not in dot_cache:
                dot_cache[status] = status_dot_icon(status, dark=dark)
            f_mks = sorted(flagged_by_sid.get(sid, []))
            r_mks = sorted(reviewed_by_sid.get(sid, []))
            badges = []
            if reviewed:
                badges.append("✓")
            if f_mks:
                badges.append(f"⚑{len(f_mks)}")
            label = f"{sname}  {' '.join(badges)}" if badges else sname
            ch = QTreeWidgetItem([label])
            ch.setData(0, ProjectTreeWidget.ROLE_KIND, "sample")
            ch.setData(0, ProjectTreeWidget.ROLE_ID, sid)
            ch.setData(0, ProjectTreeWidget.ROLE_PID, int(pid))
            ch.setIcon(0, dot_cache[status])
            ch.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable)
            sq_txt = f"SQ {sq:.4f}" if isinstance(sq, (int, float)) else "unanalysed"
            tip = [f"Sample: {sname}"]
            if fname and fname != sname:
                tip.append(f"File: {fname}")
            meta = "  ·  ".join(x for x in (well, panel, f"{status} ({sq_txt})") if x)
            if meta:
                tip.append(meta)
            if f_mks:
                tip.append(f"⚑ Flagged markers: {', '.join(f_mks)}")
            if r_mks:
                tip.append(f"✓ Reviewed markers: {', '.join(r_mks)}")
            tip.append("Click to select · Double-click to plot · Right-click to inspect raw/EPT")
            ch.setToolTip(0, "\n".join(tip))
            proj_item.addChild(ch)
            if pending_sample is not None and pending_sample == (int(pid), sid):
                matched_sel = ch
        return matched_sel

    def refresh_projects(self):
        """Rebuild the hierarchical Projects sidebar tree from SQLite with expandable sample lists."""
        # Preserve active project's selected sample IDs across non-project-switching refreshes (e.g. Mark Reviewed)
        prev_sel_samples: set[Tuple[int, int]] = set()
        if self._pending_sidebar_sample is None and self.pid is not None:
            for sit in self.proj_tree.selectedItems():
                if (
                    sit.data(0, ProjectTreeWidget.ROLE_KIND) == "sample"
                    and int(sit.data(0, ProjectTreeWidget.ROLE_PID)) == int(self.pid)
                    and sit.data(0, ProjectTreeWidget.ROLE_ID) is not None
                ):
                    prev_sel_samples.add((int(self.pid), int(sit.data(0, ProjectTreeWidget.ROLE_ID))))

        self.proj_tree.blockSignals(True)
        try:
            self.proj_tree.clear()
            folders = list(self.ar.project_folders())
            projs = list(self.ar.projects())
            flt = self.proj_filter.text().strip().lower() if hasattr(self, "proj_filter") else ""
            # Prevent filtered-view drag-and-drop or up/down moves from overwriting hidden sibling sort_order
            can_reorder = not bool(flt)
            self.proj_tree.setDragEnabled(can_reorder)
            self.proj_tree.setAcceptDrops(can_reorder)
            if hasattr(self, "btn_proj_up"):
                self.btn_proj_up.setEnabled(can_reorder)
                self.btn_proj_down.setEnabled(can_reorder)
                tip_suffix = "" if can_reorder else " (clear filter box to reorder)"
                self.btn_proj_up.setToolTip(f"Move selected project or folder up{tip_suffix}")
                self.btn_proj_down.setToolTip(f"Move selected project or folder down{tip_suffix}")

            folder_ic = icon("folder")
            proj_ic = icon("plot")
            srv_ic = icon("server")
            off_ic = icon("offline")

            # Group children by parent_folder_id (None = root), merging folders and projects by sort_order
            children_by_parent: dict[Optional[int], List[Tuple[int, int, str, object]]] = {}
            for f in folders:
                pfid = f["parent_id"]
                children_by_parent.setdefault(pfid, []).append((int(f["sort_order"] or 0), 0, "folder", f))
            for p in projs:
                pfid = p["folder_id"]
                children_by_parent.setdefault(pfid, []).append((int(p["sort_order"] or 0), 1, "project", p))

            valid_fids = {int(f["id"]) for f in folders}
            for pfid in list(children_by_parent.keys()):
                if pfid is not None and pfid not in valid_fids:
                    children_by_parent.setdefault(None, []).extend(children_by_parent.pop(pfid))

            pending_sample = self._pending_sidebar_sample
            self._pending_sidebar_sample = None
            selected_item: Optional[QTreeWidgetItem] = None

            # Precompute sample matches per project when filtering
            sample_match_pids: set[int] = set()
            if flt:
                for p in projs:
                    pid_c = int(p["id"])
                    if flt not in str(p["name"]).lower() and self._project_samples_matching(pid_c, flt):
                        sample_match_pids.add(pid_c)

            def _subtree_matches(parent_fid: Optional[int]) -> bool:
                if not flt:
                    return True
                for _, _, kind, row in children_by_parent.get(parent_fid, []):
                    if flt in str(row["name"]).lower():
                        return True
                    if kind == "project" and int(row["id"]) in sample_match_pids:
                        return True
                    if kind == "folder" and _subtree_matches(int(row["id"])):
                        return True
                return False

            def _populate(parent_widget_or_item, parent_fid: Optional[int], force_show: bool = False):
                nonlocal selected_item
                entries = sorted(children_by_parent.get(parent_fid, []), key=lambda x: (x[0], x[1]))
                for _ord, _tie, kind, row in entries:
                    name_s = str(row["name"])
                    if kind == "folder":
                        fid = int(row["id"])
                        self_match = not flt or force_show or (flt in name_s.lower())
                        if not self_match and not _subtree_matches(fid):
                            continue
                        it = QTreeWidgetItem([name_s])
                        it.setData(0, ProjectTreeWidget.ROLE_KIND, "folder")
                        it.setData(0, ProjectTreeWidget.ROLE_ID, fid)
                        it.setIcon(0, folder_ic)
                        it.setFlags(
                            Qt.ItemIsEnabled
                            | Qt.ItemIsSelectable
                            | Qt.ItemIsDragEnabled
                            | Qt.ItemIsDropEnabled
                        )
                        it.setToolTip(0, f"Folder: {name_s}\nDrag projects or subfolders here; right-click to manage.")
                        if parent_widget_or_item is self.proj_tree:
                            self.proj_tree.addTopLevelItem(it)
                        else:
                            parent_widget_or_item.addChild(it)
                        _populate(it, fid, force_show=self_match)
                        it.setExpanded(True if flt else bool(row["expanded"]))
                    else:
                        pid_v = int(row["id"])
                        name_match = (not flt) or force_show or (flt in name_s.lower())
                        has_sample_match = pid_v in sample_match_pids
                        if not name_match and not has_sample_match:
                            continue
                        src_info = self.ar.project_source_info(pid_v)
                        loc = src_info["location"]
                        is_offline = bool(src_info["offline"])
                        loc_tag = {"server": "Server", "mixed": "Local + Server", "local": "Local"}.get(loc, "Empty")
                        n_samples = int(row["n"] or 0)
                        label = f"{name_s}   ({n_samples})"
                        if is_offline:
                            label += "  [offline]"
                        it = QTreeWidgetItem([label])
                        it.setData(0, ProjectTreeWidget.ROLE_KIND, "project")
                        it.setData(0, ProjectTreeWidget.ROLE_ID, pid_v)
                        it.setData(0, ProjectTreeWidget.ROLE_PID, pid_v)
                        it.setIcon(0, off_ic if is_offline else (srv_ic if loc in ("server", "mixed") else proj_ic))
                        it.setFlags(Qt.ItemIsEnabled | Qt.ItemIsSelectable | Qt.ItemIsDragEnabled)
                        if n_samples > 0:
                            it.setChildIndicatorPolicy(QTreeWidgetItem.ShowIndicator)
                        tip_lines = [
                            f"Project: {name_s}",
                            f"Samples: {n_samples}  ·  Source: {loc_tag}",
                        ]
                        if src_info["common_dir"]:
                            tip_lines.append(f"Folder: {src_info['common_dir']}")
                        if is_offline:
                            tip_lines.append(
                                f"Offline/Unreachable: {src_info['n_missing']} of {src_info['n_total']} trace file(s) not currently mounted "
                                "(tables remain readable; mount drive or right-click → Relink Source Folder)."
                            )
                        tip_lines.append("Expand arrow to browse samples directly · Right-click to inspect or manage")
                        tip_lines.append(f"Last modified: {row['modified']}")
                        it.setToolTip(0, "\n".join(tip_lines))
                        if parent_widget_or_item is self.proj_tree:
                            self.proj_tree.addTopLevelItem(it)
                        else:
                            parent_widget_or_item.addChild(it)

                        sample_sel_it: Optional[QTreeWidgetItem] = None
                        if n_samples > 0 and (pid_v in self._expanded_projects or has_sample_match):
                            sample_flt = "" if name_match else flt
                            sample_sel_it = self._populate_project_sample_children(
                                it, pid_v, flt=sample_flt, pending_sample=pending_sample
                            )
                            it.setExpanded(True)

                        if sample_sel_it is not None:
                            selected_item = sample_sel_it
                        elif pid_v == self.pid and selected_item is None:
                            selected_item = it

            _populate(self.proj_tree, None)

            restored_samples: List[QTreeWidgetItem] = []
            if prev_sel_samples and pending_sample is None:
                def _collect_prev(parent_it: Optional[QTreeWidgetItem]):
                    cnt = self.proj_tree.topLevelItemCount() if parent_it is None else parent_it.childCount()
                    for idx_c in range(cnt):
                        ch = self.proj_tree.topLevelItem(idx_c) if parent_it is None else parent_it.child(idx_c)
                        if ch.data(0, ProjectTreeWidget.ROLE_KIND) == "sample":
                            key = (int(ch.data(0, ProjectTreeWidget.ROLE_PID)), int(ch.data(0, ProjectTreeWidget.ROLE_ID)))
                            if key in prev_sel_samples:
                                restored_samples.append(ch)
                        else:
                            _collect_prev(ch)

                _collect_prev(None)

            if restored_samples:
                for rs in restored_samples:
                    par = rs.parent()
                    while par is not None:
                        par.setExpanded(True)
                        par = par.parent()
                    rs.setSelected(True)
                self.proj_tree.setCurrentItem(restored_samples[-1], 0, QItemSelectionModel.NoUpdate)
            elif selected_item is not None:
                par = selected_item.parent()
                while par is not None:
                    par.setExpanded(True)
                    par = par.parent()
                selected_item.setSelected(True)
                self.proj_tree.setCurrentItem(selected_item)
        finally:
            self.proj_tree.blockSignals(False)

    def _select_samples_in_table(self, sids: List[int]):
        """Highlight one or more *sids* in the Samples table and scroll to the first."""
        if not sids or self.sv.selectionModel() is None:
            return
        sid_set = {int(s) for s in sids}
        sm_sel = self.sv.selectionModel()
        sm_sel.clearSelection()
        first_proxy = None
        for i, r in enumerate(self.sm.rows):
            if int(r["sample_id"]) in sid_set:
                pidx = self.sp.mapFromSource(self.sm.index(i, 0))
                if pidx.isValid():
                    sm_sel.select(pidx, QItemSelectionModel.Select | QItemSelectionModel.Rows)
                    if first_proxy is None:
                        first_proxy = pidx
        if first_proxy is not None:
            sm_sel.setCurrentIndex(first_proxy, QItemSelectionModel.NoUpdate)
            self.sv.scrollTo(first_proxy, QAbstractItemView.PositionAtCenter)

    def _select_sample_in_table(self, sid: int):
        """Highlight and scroll to *sid* in the Samples table."""
        self._select_samples_in_table([int(sid)])

    def _sidebar_selected_sample_ids_for_active_project(self) -> List[int]:
        if self.pid is None or not hasattr(self, "proj_tree"):
            return []
        out: List[int] = []
        for it in self.proj_tree.selectedItems():
            if (
                it.data(0, ProjectTreeWidget.ROLE_KIND) == "sample"
                and int(it.data(0, ProjectTreeWidget.ROLE_PID)) == self.pid
            ):
                sid = int(it.data(0, ProjectTreeWidget.ROLE_ID))
                if sid not in out:
                    out.append(sid)
        return out

    def _sync_docked_tools_with_sidebar_selection(
        self, active_sid: Optional[int] = None, selected_sids: Optional[List[int]] = None
    ):
        """Propagate unified Projects sidebar selection live to all docked workspace tool tabs."""
        if self.pid is None:
            return
        for tp in list(self._tool_pages):
            tw = tp.tool_widget
            if isinstance(tw, PlotWindow) and tw.pid == self.pid:
                tw.set_external_selection(selected_sids)
            elif isinstance(tw, SizeMatchEditor) and tw.pid == self.pid:
                tw.set_external_selection(active_sid=active_sid, selected_sids=selected_sids)
            elif isinstance(tw, SampleInspectorDialog) and tw.project_id == self.pid:
                if active_sid is not None:
                    tw.select_sample(int(active_sid), emit_signal=False)
            elif isinstance(tw, ExportStudioDialog) and tw.pid == self.pid:
                tw.set_external_selection(selected_sids)

    def _on_project_tree_selection_changed(self):
        """Sync Samples table and all docked tools whenever sidebar selection changes (click, Cmd/Shift-click, arrows)."""
        sel_items = self.proj_tree.selectedItems()
        if not sel_items:
            return
        sel_samples = [it for it in sel_items if it.data(0, ProjectTreeWidget.ROLE_KIND) == "sample"]
        sel_non_samples = [it for it in sel_items if it.data(0, ProjectTreeWidget.ROLE_KIND) in ("project", "folder")]
        if sel_samples and not sel_non_samples:
            same_proj_sids = [
                int(it.data(0, ProjectTreeWidget.ROLE_ID))
                for it in sel_samples
                if self.pid is not None and int(it.data(0, ProjectTreeWidget.ROLE_PID)) == self.pid
            ]
            if not same_proj_sids:
                return
            cur = self.proj_tree.currentItem()
            if (
                cur is not None
                and cur.data(0, ProjectTreeWidget.ROLE_KIND) == "sample"
                and int(cur.data(0, ProjectTreeWidget.ROLE_PID)) == self.pid
            ):
                active_sid = int(cur.data(0, ProjectTreeWidget.ROLE_ID))
            else:
                active_sid = same_proj_sids[-1]
            self._select_samples_in_table(same_proj_sids)
            self._sync_docked_tools_with_sidebar_selection(active_sid=active_sid, selected_sids=same_proj_sids)
        elif len(sel_items) == 1 and sel_items[0].data(0, ProjectTreeWidget.ROLE_KIND) == "project":
            pid_sel = int(sel_items[0].data(0, ProjectTreeWidget.ROLE_ID))
            if pid_sel == self.pid:
                # Selecting the active project header cleanly shows all project samples across docked tools
                self._sync_docked_tools_with_sidebar_selection(active_sid=None, selected_sids=None)

    def _on_project_tree_clicked(self, item: QTreeWidgetItem, _col: int = 0):
        if item is None:
            return
        sel_items = self.proj_tree.selectedItems()
        sel_samples = [it for it in sel_items if it.data(0, ProjectTreeWidget.ROLE_KIND) == "sample"]
        kind = item.data(0, ProjectTreeWidget.ROLE_KIND)
        item_id = item.data(0, ProjectTreeWidget.ROLE_ID)
        if kind == "project" and item_id is not None:
            if len(sel_items) <= 1:
                if int(item_id) != self.pid:
                    self.open_project(int(item_id))
                else:
                    self._sync_docked_tools_with_sidebar_selection(active_sid=None, selected_sids=None)
        elif kind == "sample" and item_id is not None:
            sid = int(item_id)
            pid = int(item.data(0, ProjectTreeWidget.ROLE_PID))
            self._expanded_projects.add(pid)
            if len(sel_samples) > 1:
                if self.pid is not None:
                    same_proj_sids = [
                        int(it.data(0, ProjectTreeWidget.ROLE_ID))
                        for it in sel_samples
                        if int(it.data(0, ProjectTreeWidget.ROLE_PID)) == self.pid
                    ]
                    if same_proj_sids:
                        self._select_samples_in_table(same_proj_sids)
                        self._sync_docked_tools_with_sidebar_selection(active_sid=sid, selected_sids=same_proj_sids)
                return
            if pid != self.pid:
                self._pending_sidebar_sample = (pid, sid)
                self.open_project(pid)
            self._select_sample_in_table(sid)
            self._sync_docked_tools_with_sidebar_selection(active_sid=sid, selected_sids=[sid])

    def _on_project_tree_dclicked(self, item: QTreeWidgetItem, _col: int = 0):
        if item is None:
            return
        kind = item.data(0, ProjectTreeWidget.ROLE_KIND)
        if kind in ("folder", "project"):
            item.setExpanded(not item.isExpanded())
        elif kind == "sample":
            sid = int(item.data(0, ProjectTreeWidget.ROLE_ID))
            pid = int(item.data(0, ProjectTreeWidget.ROLE_PID))
            self._expanded_projects.add(pid)
            if pid != self.pid:
                self._pending_sidebar_sample = (pid, sid)
                self.open_project(pid)
            rows = [r for r in self.sm.rows if int(r["sample_id"]) == sid]
            if rows:
                self._open_plot(rows)

    def _on_tree_item_expanded(self, item: QTreeWidgetItem, expanded: bool):
        if item is None:
            return
        kind = item.data(0, ProjectTreeWidget.ROLE_KIND)
        item_id = item.data(0, ProjectTreeWidget.ROLE_ID)
        if item_id is None:
            return
        if kind == "folder":
            self.ar.set_folder_expanded(int(item_id), expanded)
        elif kind == "project":
            pid = int(item_id)
            if expanded:
                self._expanded_projects.add(pid)
                if item.childCount() == 0:
                    flt = self.proj_filter.text().strip().lower() if hasattr(self, "proj_filter") else ""
                    self._populate_project_sample_children(item, pid, flt=flt)
            else:
                self._expanded_projects.discard(pid)

    def _persist_project_tree_structure(self, label: str = "Reorder Projects"):
        """Walk the Projects tree after drag-and-drop or reordering, save to SQLite, and record Undo."""
        if hasattr(self, "proj_filter") and self.proj_filter.text().strip():
            # Never persist partial/filtered tree order over hidden siblings
            self.refresh_projects()
            return
        before = self.ar.snapshot_project_workspace()

        def _walk(parent_item: Optional[QTreeWidgetItem], parent_fid: Optional[int]):
            count = self.proj_tree.topLevelItemCount() if parent_item is None else parent_item.childCount()
            ordered: List[Tuple[str, int]] = []
            for i in range(count):
                ch = self.proj_tree.topLevelItem(i) if parent_item is None else parent_item.child(i)
                kind = str(ch.data(0, ProjectTreeWidget.ROLE_KIND))
                if kind not in ("folder", "project"):
                    continue
                item_id = int(ch.data(0, ProjectTreeWidget.ROLE_ID))
                ordered.append((kind, item_id))
            self.ar.reorder_project_items(parent_fid, ordered)
            for i in range(count):
                ch = self.proj_tree.topLevelItem(i) if parent_item is None else parent_item.child(i)
                if ch.data(0, ProjectTreeWidget.ROLE_KIND) == "folder":
                    _walk(ch, int(ch.data(0, ProjectTreeWidget.ROLE_ID)))

        _walk(None, None)
        self._record_sidebar_change(before, label)

    def _selected_folder_context(self) -> Optional[int]:
        """Return the folder ID of the currently selected folder (or ancestor folder of selected project/sample)."""
        it = self.proj_tree.currentItem()
        while it is not None:
            if it.data(0, ProjectTreeWidget.ROLE_KIND) == "folder":
                return int(it.data(0, ProjectTreeWidget.ROLE_ID))
            it = it.parent()
        return None

    def new_project_folder(self, parent_id: Optional[int] = None):
        if isinstance(parent_id, bool):
            parent_id = None
        if parent_id is None:
            it = self.proj_tree.currentItem()
            if it is not None and it.data(0, ProjectTreeWidget.ROLE_KIND) == "folder":
                parent_id = int(it.data(0, ProjectTreeWidget.ROLE_ID))
        name, ok = QInputDialog.getText(self, "New Project Folder", "Folder name:")
        if ok and name.strip():
            before = self.ar.snapshot_project_workspace()
            fid = self.ar.create_project_folder(name.strip(), parent_id=parent_id)
            self._record_sidebar_change(before, f"Create Folder '{name.strip()}'")
            self.refresh_projects()
            self._select_tree_item("folder", fid)

    def _select_tree_item(self, kind: str, item_id: int):
        def _find(parent_item: Optional[QTreeWidgetItem]):
            n = self.proj_tree.topLevelItemCount() if parent_item is None else parent_item.childCount()
            for i in range(n):
                ch = self.proj_tree.topLevelItem(i) if parent_item is None else parent_item.child(i)
                if ch.data(0, ProjectTreeWidget.ROLE_KIND) == kind and int(ch.data(0, ProjectTreeWidget.ROLE_ID)) == item_id:
                    return ch
                hit = _find(ch)
                if hit is not None:
                    return hit
            return None

        target = _find(None)
        if target is not None:
            self.proj_tree.setCurrentItem(target)

    def move_selected_project_item(self, delta: int):
        """Move the currently selected project or folder up (-1) or down (+1) among its siblings."""
        if hasattr(self, "proj_filter") and self.proj_filter.text().strip():
            return
        it = self.proj_tree.currentItem()
        if it is None:
            return
        kind = str(it.data(0, ProjectTreeWidget.ROLE_KIND))
        if kind not in ("folder", "project"):
            return
        item_id = int(it.data(0, ProjectTreeWidget.ROLE_ID))
        par = it.parent()
        if par is None:
            idx = self.proj_tree.indexOfTopLevelItem(it)
            new_idx = idx + delta
            if not (0 <= new_idx < self.proj_tree.topLevelItemCount()):
                return
            taken = self.proj_tree.takeTopLevelItem(idx)
            self.proj_tree.insertTopLevelItem(new_idx, taken)
            self.proj_tree.setCurrentItem(taken)
        else:
            idx = par.indexOfChild(it)
            new_idx = idx + delta
            if not (0 <= new_idx < par.childCount()):
                return
            taken = par.takeChild(idx)
            par.insertChild(new_idx, taken)
            self.proj_tree.setCurrentItem(taken)
        self._persist_project_tree_structure("Move Up" if delta < 0 else "Move Down")
        self._select_tree_item(kind, item_id)

    def _move_item_to_folder(self, kind: str, item_id: int, target_fid: Optional[int]):
        before = self.ar.snapshot_project_workspace()
        if kind == "folder":
            self.ar.move_project_folder(item_id, target_fid)
            lbl = "Move Folder"
        else:
            self.ar.move_project(item_id, target_fid)
            lbl = "Move Project"
        self._record_sidebar_change(before, lbl)
        self.refresh_projects()
        self._select_tree_item(kind, item_id)

    def _rename_selected_tree_item(self):
        it = self.proj_tree.currentItem()
        if it is None:
            return
        kind = it.data(0, ProjectTreeWidget.ROLE_KIND)
        if kind not in ("folder", "project"):
            return
        item_id = int(it.data(0, ProjectTreeWidget.ROLE_ID))
        if kind == "folder":
            self.rename_project_folder(item_id)
        else:
            self.rename_project(item_id)

    def rename_project_folder(self, folder_id: int):
        r = self.ar.con.execute("SELECT name FROM project_folders WHERE id=?", (folder_id,)).fetchone()
        cur_name = r["name"] if r else ""
        name, ok = QInputDialog.getText(self, "Rename Folder", "New folder name:", text=cur_name)
        if ok and name.strip() and name.strip() != cur_name:
            before = self.ar.snapshot_project_workspace()
            self.ar.rename_project_folder(folder_id, name.strip())
            self._record_sidebar_change(before, f"Rename Folder '{cur_name}'")
            self.refresh_projects()
            self._select_tree_item("folder", folder_id)

    def remove_selected_project_item(self):
        sel = self.proj_tree.selectedItems()
        if len(sel) > 1:
            sel_samples = [it for it in sel if it.data(0, ProjectTreeWidget.ROLE_KIND) == "sample"]
            sel_non_samples = [it for it in sel if it.data(0, ProjectTreeWidget.ROLE_KIND) in ("project", "folder")]
            if sel_samples and not sel_non_samples:
                by_pid: Dict[int, List[int]] = {}
                for it in sel_samples:
                    p = int(it.data(0, ProjectTreeWidget.ROLE_PID))
                    by_pid.setdefault(p, []).append(int(it.data(0, ProjectTreeWidget.ROLE_ID)))
                self._remove_samples_from_projects(by_pid)
                return
            if sel_non_samples:
                self._remove_multiple_projects_and_folders(sel_non_samples)
                return

        it = sel[0] if len(sel) == 1 else self.proj_tree.currentItem()
        if it is None:
            if self.pid is not None:
                self.delete_project(self.pid)
            return
        kind = it.data(0, ProjectTreeWidget.ROLE_KIND)
        raw_id = it.data(0, ProjectTreeWidget.ROLE_ID)
        if kind not in ("folder", "project", "sample") or raw_id is None:
            return
        item_id = int(raw_id)
        if kind == "folder":
            self.delete_project_folder(item_id)
        elif kind == "sample":
            pid = int(it.data(0, ProjectTreeWidget.ROLE_PID))
            self._remove_single_sample_from_project(pid, item_id)
        else:
            self.delete_project(item_id)

    def _remove_samples_from_projects(self, by_pid: Dict[int, List[int]], *, confirm: bool = True):
        total = sum(len(v) for v in by_pid.values())
        if total == 0:
            return
        if confirm:
            ans = QMessageBox.question(
                self,
                "Remove Samples from Project",
                f"Remove <b>{total}</b> selected sample(s) from the project viewer?<br><br>"
                "<i>Original .fsa/.hid files on disk are never deleted or modified.</i>",
            )
            if ans != QMessageBox.Yes:
                return
        for pid_v, sids in by_pid.items():
            self.ar.remove_from_project(int(pid_v), [int(s) for s in sids])
        if self.pid in by_pid:
            self.sm.load(self.pid)
            self.refresh_genotypes()
            self._sync_open_project_tools_after_sample_change()
        self.refresh_projects()

    def _remove_multiple_projects_and_folders(self, items: List[QTreeWidgetItem], *, confirm: bool = True):
        pids = sorted({int(it.data(0, ProjectTreeWidget.ROLE_ID)) for it in items if it.data(0, ProjectTreeWidget.ROLE_KIND) == "project"})
        fids = sorted({int(it.data(0, ProjectTreeWidget.ROLE_ID)) for it in items if it.data(0, ProjectTreeWidget.ROLE_KIND) == "folder"})
        n_total = len(pids) + len(fids)
        if n_total == 0:
            return
        if confirm:
            ans = QMessageBox.question(
                self,
                "Remove Items from Viewer",
                f"Remove <b>{n_total}</b> selected item(s) ({len(pids)} project(s), {len(fids)} folder(s)) from the Projects panel?<br><br>"
                "<i>Original .fsa/.hid files on disk are never deleted or modified. You can undo this in the Projects sidebar.</i>",
            )
            if ans != QMessageBox.Yes:
                return
        all_pids = set(pids)
        for fid in fids:
            all_pids.update(self._collect_subtree_project_ids(fid))
        before = self.ar.snapshot_project_workspace(include_project_ids=sorted(all_pids))
        removed_pids = set()
        for pid_v in pids:
            self.ar.delete_project(pid_v)
            removed_pids.add(pid_v)
        for fid in fids:
            removed_pids.update(self.ar.delete_project_folder(fid, remove_projects=True))
        self._record_sidebar_change(before, f"Remove {n_total} Items", delete_missing_on_redo=True)
        if self.pid in removed_pids:
            self._clear_or_switch_after_project_delete()
        else:
            self.refresh_projects()

    def _move_multiple_items_to_folder(self, items: List[QTreeWidgetItem], target_fid: Optional[int]):
        before = self.ar.snapshot_project_workspace()
        for it in items:
            kind = it.data(0, ProjectTreeWidget.ROLE_KIND)
            item_id = int(it.data(0, ProjectTreeWidget.ROLE_ID))
            if kind == "folder" and item_id != target_fid and (
                target_fid is None or not self.ar._is_folder_descendant(target_fid, item_id)
            ):
                self.ar.move_project_folder(item_id, target_fid)
            elif kind == "project":
                self.ar.move_project(item_id, target_fid)
        self._record_sidebar_change(before, f"Move {len(items)} Items")
        self.refresh_projects()

    def _reveal_sample_file(self, sid: int):
        row = self.ar.con.execute("SELECT path, file_name FROM samples WHERE id=?", (int(sid),)).fetchone()
        path = str(row["path"]) if row else ""
        folder = os.path.dirname(path) if path else ""
        if not folder or not os.path.exists(folder):
            QMessageBox.information(
                self,
                "Trace File Not Mounted",
                f"The trace file folder is not currently reachable:\n{path or '(unknown path)'}",
            )
            return
        QDesktopServices.openUrl(QUrl.fromLocalFile(folder))

    def _remove_single_sample_from_project(self, pid: int, sid: int):
        row = self.ar.con.execute("SELECT sample_name, file_name FROM samples WHERE id=?", (int(sid),)).fetchone()
        sname = (str(row["sample_name"] or "").strip() or str(row["file_name"])) if row else f"Sample {sid}"
        ans = QMessageBox.question(
            self,
            "Remove Sample from Project",
            f"Remove sample <b>{sname}</b> from this project?<br><br>"
            "<i>Original .fsa/.hid files on disk are never deleted or modified.</i>",
        )
        if ans == QMessageBox.Yes:
            self.ar.remove_from_project(int(pid), [int(sid)])
            if int(pid) == self.pid:
                self.sm.load(self.pid)
                self.refresh_genotypes()
                self._sync_open_project_tools_after_sample_change()
            self.refresh_projects()

    def _collect_subtree_project_ids(self, folder_id: int) -> List[int]:
        to_visit = [folder_id]
        fids: List[int] = []
        while to_visit:
            fid = to_visit.pop()
            fids.append(fid)
            for k in self.ar.con.execute("SELECT id FROM project_folders WHERE parent_id=?", (fid,)):
                to_visit.append(int(k["id"]))
        if not fids:
            return []
        ph = ",".join("?" for _ in fids)
        return [int(r["id"]) for r in self.ar.con.execute(f"SELECT id FROM projects WHERE folder_id IN ({ph})", fids)]

    def delete_project_folder(self, folder_id: int):
        r = self.ar.con.execute("SELECT name FROM project_folders WHERE id=?", (folder_id,)).fetchone()
        if not r:
            return
        fname = r["name"]
        has_kids = bool(
            self.ar.con.execute("SELECT 1 FROM projects WHERE folder_id=? LIMIT 1", (folder_id,)).fetchone()
            or self.ar.con.execute("SELECT 1 FROM project_folders WHERE parent_id=? LIMIT 1", (folder_id,)).fetchone()
        )
        if not has_kids:
            ans = QMessageBox.question(
                self,
                "Remove Folder from Viewer",
                f"Remove empty folder <b>{fname}</b> from the Projects panel?<br><br>"
                "<i>No files on disk (Finder / Explorer) are affected. You can undo this with Cmd/Ctrl+Z.</i>",
            )
            if ans == QMessageBox.Yes:
                before = self.ar.snapshot_project_workspace()
                self.ar.delete_project_folder(folder_id, remove_projects=False)
                self._record_sidebar_change(before, f"Remove Folder '{fname}'")
                self.refresh_projects()
            return

        dlg = QDialog(self)
        dlg.setWindowTitle("Remove Folder from Viewer")
        dlg.setMinimumWidth(450)
        lay = QVBoxLayout(dlg)
        lay.setSpacing(10)
        lbl = QLabel(
            f"Folder <b>{fname}</b> contains projects or subfolders.<br><br>"
            "<b>Your original <code>.fsa</code> / <code>.hid</code> files in Finder / Explorer will NEVER be deleted or modified.</b><br>"
            "<i>This action can also be undone in the Projects sidebar.</i><br><br>"
            "Choose how to remove this folder from FragmentMapper:"
        )
        lbl.setWordWrap(True)
        lay.addWidget(lbl)

        btn_row = QHBoxLayout()
        btn_keep = QPushButton("Remove Folder Only (Keep Projects)")
        btn_keep.setObjectName("PrimaryButton")
        btn_all = QPushButton("Remove Folder && Projects")
        btn_cancel = QPushButton("Cancel")
        choice = {"mode": None}
        btn_keep.clicked.connect(lambda: (choice.update(mode="keep"), dlg.accept()))
        btn_all.clicked.connect(lambda: (choice.update(mode="all"), dlg.accept()))
        btn_cancel.clicked.connect(dlg.reject)
        btn_row.addWidget(btn_keep)
        btn_row.addWidget(btn_all)
        btn_row.addWidget(btn_cancel)
        lay.addLayout(btn_row)

        if dlg.exec() != QDialog.Accepted or not choice["mode"]:
            return
        remove_all = choice["mode"] == "all"
        sub_pids = self._collect_subtree_project_ids(folder_id) if remove_all else []
        before = self.ar.snapshot_project_workspace(include_project_ids=sub_pids)
        removed_pids = self.ar.delete_project_folder(folder_id, remove_projects=remove_all)
        self._record_sidebar_change(
            before,
            f"Remove Folder '{fname}'",
            delete_missing_on_redo=remove_all,
        )
        if self.pid in removed_pids:
            self._clear_or_switch_after_project_delete()
        else:
            self.refresh_projects()

    def import_folder_as_projects(self, target_folder_id: Optional[int] = None):
        """Import a local or server directory directly as a Project (or Folder of Plate Projects)."""
        if isinstance(target_folder_id, bool):
            target_folder_id = None
        if target_folder_id is None:
            target_folder_id = self._selected_folder_context()
        d = QFileDialog.getExistingDirectory(self, "Import Local or Server Folder as Project(s)")
        if not d:
            return
        base_name = os.path.basename(os.path.normpath(d)) or "Imported_Folder"

        # Inspect direct .fsa/.hid vs immediate subfolders containing .fsa/.hid
        direct_files = [
            os.path.join(d, fn)
            for fn in sorted(os.listdir(d))
            if os.path.isfile(os.path.join(d, fn)) and fn.lower().endswith((".fsa", ".hid"))
        ]
        sub_plates: List[Tuple[str, List[str]]] = []
        for entry in sorted(os.listdir(d)):
            sub_p = os.path.join(d, entry)
            if not os.path.isdir(sub_p):
                continue
            found: List[str] = []
            for r, _, files in os.walk(sub_p):
                for fn in sorted(files):
                    if fn.lower().endswith((".fsa", ".hid")):
                        found.append(os.path.join(r, fn))
            if found:
                sub_plates.append((entry, found))

        all_files = list(direct_files)
        for _, flist in sub_plates:
            all_files.extend(flist)
        if not all_files:
            QMessageBox.information(self, "Import Folder", f"No <code>.fsa</code> or <code>.hid</code> files were found inside:<br>{d}")
            return

        split_mode = False
        if len(sub_plates) >= 2:
            dlg = QDialog(self)
            dlg.setWindowTitle("Import Folder Layout")
            dlg.setMinimumWidth(440)
            lay = QVBoxLayout(dlg)
            lay.setSpacing(10)
            lbl = QLabel(
                f"Folder <b>{base_name}</b> contains <b>{len(sub_plates)} subfolders</b> with "
                f"<b>{len(all_files)}</b> total trace files.<br><br>"
                "How would you like to organize them in the Projects sidebar?<br>"
                "<i>(Original files stay strictly read-only in their current location.)</i>"
            )
            lbl.setWordWrap(True)
            lay.addWidget(lbl)
            row = QHBoxLayout()
            b_split = QPushButton(f"Project Folder ({len(sub_plates)} Sub-Projects)")
            b_split.setObjectName("PrimaryButton")
            b_one = QPushButton("Single Combined Project")
            b_can = QPushButton("Cancel")
            picked = {"mode": None}
            b_split.clicked.connect(lambda: (picked.update(mode="split"), dlg.accept()))
            b_one.clicked.connect(lambda: (picked.update(mode="one"), dlg.accept()))
            b_can.clicked.connect(dlg.reject)
            row.addWidget(b_split)
            row.addWidget(b_one)
            row.addWidget(b_can)
            lay.addLayout(row)
            if dlg.exec() != QDialog.Accepted or not picked["mode"]:
                return
            split_mode = picked["mode"] == "split"

        def _unique_proj_name(desired: str) -> str:
            existing = {r["name"] for r in self.ar.projects()}
            if desired not in existing:
                return desired
            k = 2
            while f"{desired}_{k}" in existing:
                k += 1
            return f"{desired}_{k}"

        p_def, s_def, m_def = self._defaults()
        before = self.ar.snapshot_project_workspace()
        created_pids: List[int] = []

        if split_mode:
            new_fid = self.ar.create_project_folder(base_name, parent_id=target_folder_id)
            groups: List[Tuple[str, List[str]]] = []
            if direct_files:
                groups.append((f"{base_name}_Root", direct_files))
            groups.extend(sub_plates)
            for gname, gfiles in groups:
                pid_new = self.ar.create_project(_unique_proj_name(gname), folder_id=new_fid)
                sids = []
                for fp in gfiles:
                    sid, _ = self.ar.add_file(fp)
                    if sid is not None:
                        sids.append(sid)
                if sids:
                    self.ar.add_to_project(pid_new, sids, p_def, s_def, m_def)
                created_pids.append(pid_new)
        else:
            pid_new = self.ar.create_project(_unique_proj_name(base_name), folder_id=target_folder_id)
            sids = []
            for fp in all_files:
                sid, _ = self.ar.add_file(fp)
                if sid is not None:
                    sids.append(sid)
            if sids:
                self.ar.add_to_project(pid_new, sids, p_def, s_def, m_def)
            created_pids.append(pid_new)

        self._record_sidebar_change(
            before,
            f"Import Folder '{base_name}'",
            include_after_project_ids=created_pids,
            delete_missing_on_undo=True,
        )
        if created_pids:
            self.open_project(created_pids[0])
        else:
            self.refresh_projects()

    def reveal_project_folder(self, pid: int):
        """Open the source directory holding this project's raw traces in Finder / Explorer."""
        info = self.ar.project_source_info(pid)
        cdir = info.get("common_dir") or ""
        if not cdir or not os.path.exists(cdir):
            QMessageBox.information(
                self,
                "Source Folder Not Mounted",
                f"The source folder is not currently reachable:\n{cdir or '(no samples in project)'}\n\n"
                "Mount the network/server drive or right-click → Relink Source Folder...",
            )
            return
        QDesktopServices.openUrl(QUrl.fromLocalFile(cdir))

    def relink_project_folder(self, pid: int):
        """Relink a moved or remounted local/server folder for project *pid* verifying SHA-1 integrity."""
        new_dir = QFileDialog.getExistingDirectory(self, "Select New Local or Server Folder Containing .fsa/.hid Files")
        if not new_dir:
            return
        res = self.ar.relink_project_folder(pid, new_dir)
        self.refresh_projects()
        if pid == self.pid:
            self.sm.load(self.pid)
        mismatch = int(res.get("checksum_mismatch", 0))
        extra = (
            f"\n• SHA-1 checksum mismatch (rejected for data safety): {mismatch}"
            if mismatch > 0
            else ""
        )
        QMessageBox.information(
            self,
            "Source Folder Relinked",
            f"Relink complete:\n• Relinked: {res['matched']}\n• Already valid: {res['unchanged']}\n"
            f"• Still missing: {res['missing']}{extra}\n\nAll sizing, allele calls, and manual edits were preserved.",
        )

    def copy_project_traces_locally(self, pid: int):
        """Copy a server-backed project's .fsa/.hid files locally for offline work (originals untouched)."""
        dest = QFileDialog.getExistingDirectory(self, "Choose Local Destination Folder for Offline Trace Copies")
        if not dest:
            return
        res = self.ar.copy_project_traces_locally(pid, dest)
        self.refresh_projects()
        if pid == self.pid:
            self.sm.load(self.pid)
        QMessageBox.information(
            self,
            "Offline Local Copy Complete",
            f"Copied {res['copied']} trace file(s) to:\n{dest}\n"
            f"(Skipped already local/existing: {res['skipped']}, Unreachable: {res['missing']})\n\n"
            "Original files on the source drive were left untouched.",
        )

    def _project_tree_context_menu(self, pos: QPoint):
        it = self.proj_tree.itemAt(pos)
        menu = QMenu(self)
        if it is None:
            menu.addAction("New Project...", lambda: self.new_project(folder_id=None))
            menu.addAction("New Folder...", lambda: self.new_project_folder(parent_id=None))
            menu.addAction("Import Folder as Project(s)...", lambda: self.import_folder_as_projects(target_folder_id=None))
            if self.sidebar_undo.canUndo() or self.sidebar_undo.canRedo():
                menu.addSeparator()
                if self.sidebar_undo.canUndo():
                    menu.addAction(f"Undo {self.sidebar_undo.undoText()}", self.sidebar_undo.undo)
                if self.sidebar_undo.canRedo():
                    menu.addAction(f"Redo {self.sidebar_undo.redoText()}", self.sidebar_undo.redo)
            menu.exec(self.proj_tree.viewport().mapToGlobal(pos))
            return

        if not it.isSelected():
            self.proj_tree.clearSelection()
            it.setSelected(True)
            self.proj_tree.setCurrentItem(it)

        sel_items = self.proj_tree.selectedItems()
        sel_samples = [x for x in sel_items if x.data(0, ProjectTreeWidget.ROLE_KIND) == "sample"]
        sel_non_samples = [x for x in sel_items if x.data(0, ProjectTreeWidget.ROLE_KIND) in ("project", "folder")]

        # Multi-selection context menu for Cmd/Ctrl/Shift-selected samples or projects/folders
        if len(sel_items) > 1:
            if sel_samples and not sel_non_samples:
                by_pid: Dict[int, List[int]] = {}
                for sx in sel_samples:
                    p_i = int(sx.data(0, ProjectTreeWidget.ROLE_PID))
                    by_pid.setdefault(p_i, []).append(int(sx.data(0, ProjectTreeWidget.ROLE_ID)))
                n_s = len(sel_samples)
                if len(by_pid) == 1:
                    only_pid = next(iter(by_pid.keys()))
                    sids_sel = set(by_pid[only_pid])
                    menu.addAction(
                        f"Display Plots ({n_s} samples)",
                        lambda: (
                            self.open_project(only_pid) if only_pid != self.pid else None,
                            self._open_plot([r for r in self.sm.rows if int(r["sample_id"]) in sids_sel]),
                        ),
                    )
                    menu.addAction(
                        f"Size Match Editor ({n_s} checked)",
                        lambda: (
                            self.open_project(only_pid) if only_pid != self.pid else None,
                            self.size_match([r for r in self.sm.rows if int(r["sample_id"]) in sids_sel]),
                        ),
                    )
                    menu.addAction(
                        f"Export && Print Studio ({n_s} samples)...",
                        lambda: (
                            self.open_project(only_pid) if only_pid != self.pid else None,
                            self.open_export_studio(
                                2, sample_rows=[r for r in self.sm.rows if int(r["sample_id"]) in sids_sel]
                            ),
                        ),
                    )
                    menu.addAction(
                        "Inspect Project Samples (Raw Data && EPT)...",
                        lambda: self.inspect_selected_sample(
                            sample_id=by_pid[only_pid][0], project_id=only_pid
                        ),
                    )
                    menu.addAction(
                        "Show in Samples Table",
                        lambda: (
                            self.open_project(only_pid) if only_pid != self.pid else None,
                            self.tabs.setCurrentIndex(0),
                            self._select_samples_in_table(by_pid[only_pid]),
                        ),
                    )
                    menu.addSeparator()
                menu.addAction(
                    f"Remove {n_s} Samples from Project...",
                    lambda: self._remove_samples_from_projects(by_pid),
                )
                menu.exec(self.proj_tree.viewport().mapToGlobal(pos))
                return
            if sel_non_samples:
                mv_menu = menu.addMenu(f"Move {len(sel_non_samples)} Items To")
                mv_menu.addAction(
                    "(Top Level)",
                    lambda: self._move_multiple_items_to_folder(sel_non_samples, None),
                )
                for f in self.ar.project_folders():
                    fid = int(f["id"])
                    mv_menu.addAction(
                        str(f["name"]),
                        lambda _=False, target_fid=fid: self._move_multiple_items_to_folder(sel_non_samples, target_fid),
                    )
                menu.addSeparator()
                menu.addAction(
                    f"Remove {len(sel_non_samples)} Items from Viewer...",
                    lambda: self._remove_multiple_projects_and_folders(sel_non_samples),
                )
                menu.exec(self.proj_tree.viewport().mapToGlobal(pos))
                return

        kind = it.data(0, ProjectTreeWidget.ROLE_KIND)
        raw_id = it.data(0, ProjectTreeWidget.ROLE_ID)
        if kind not in ("folder", "project", "sample") or raw_id is None:
            return
        item_id = int(raw_id)

        can_reorder = not (hasattr(self, "proj_filter") and bool(self.proj_filter.text().strip()))
        if kind == "folder":
            menu.addAction("New Project in Folder...", lambda: self.new_project(folder_id=item_id))
            menu.addAction("Import Folder Here...", lambda: self.import_folder_as_projects(target_folder_id=item_id))
            menu.addAction("New Subfolder...", lambda: self.new_project_folder(parent_id=item_id))
            menu.addSeparator()
            menu.addAction("Rename Folder...", lambda: self.rename_project_folder(item_id))
            a_up = menu.addAction("Move Up", lambda: self.move_selected_project_item(-1))
            a_dn = menu.addAction("Move Down", lambda: self.move_selected_project_item(1))
            a_up.setEnabled(can_reorder)
            a_dn.setEnabled(can_reorder)
            mv_menu = menu.addMenu("Move Folder To")
            mv_menu.addAction("(Top Level)", lambda: self._move_item_to_folder("folder", item_id, None))
            for f in self.ar.project_folders():
                fid = int(f["id"])
                if fid != item_id and not self.ar._is_folder_descendant(fid, item_id):
                    mv_menu.addAction(
                        str(f["name"]),
                        lambda _=False, target_fid=fid: self._move_item_to_folder("folder", item_id, target_fid),
                    )
            menu.addSeparator()
            menu.addAction("Remove Folder from Viewer...", lambda: self.delete_project_folder(item_id))
        elif kind == "sample":
            pid_s = int(it.data(0, ProjectTreeWidget.ROLE_PID))
            menu.addAction(
                "Inspect Sample (Raw Data && EPT)...",
                lambda: self.inspect_selected_sample(sample_id=item_id, project_id=pid_s),
            )
            menu.addAction(
                "Display Plot",
                lambda: (
                    self.open_project(pid_s) if pid_s != self.pid else None,
                    self._open_plot([r for r in self.sm.rows if int(r["sample_id"]) == item_id]),
                ),
            )
            menu.addAction(
                "Size Match Editor",
                lambda: (
                    self.open_project(pid_s) if pid_s != self.pid else None,
                    self.size_match([r for r in self.sm.rows if int(r["sample_id"]) == item_id]),
                ),
            )
            menu.addAction(
                "Export && Print Studio...",
                lambda: (
                    self.open_project(pid_s) if pid_s != self.pid else None,
                    self.open_export_studio(
                        2, sample_rows=[r for r in self.sm.rows if int(r["sample_id"]) == item_id]
                    ),
                ),
            )
            menu.addAction(
                "Show in Samples Table",
                lambda: (
                    self.open_project(pid_s) if pid_s != self.pid else None,
                    self.tabs.setCurrentIndex(0),
                    self._select_sample_in_table(item_id),
                ),
            )
            menu.addSeparator()
            menu.addAction("Reveal Trace File in Finder / Explorer", lambda: self._reveal_sample_file(item_id))
            menu.addAction(
                "Remove Sample from Project...",
                lambda: self._remove_single_sample_from_project(pid_s, item_id),
            )
        else:
            menu.addAction("Open Project", lambda: self.open_project(item_id))
            if it.childIndicatorPolicy() == QTreeWidgetItem.ShowIndicator or it.childCount() > 0:
                menu.addAction(
                    "Collapse Samples" if it.isExpanded() else "Expand Samples",
                    lambda: it.setExpanded(not it.isExpanded()),
                )
            menu.addSeparator()
            menu.addAction(
                "Inspect Project Samples (Raw Data && EPT)...",
                lambda: self.inspect_selected_sample(project_id=item_id),
            )
            menu.addAction(
                "Display Project Plots",
                lambda: (self.open_project(item_id) if item_id != self.pid else None, self._open_plot(self.sm.rows)),
            )
            menu.addAction(
                "Size Match Editor",
                lambda: (self.open_project(item_id) if item_id != self.pid else None, self.size_match(self.sm.rows)),
            )
            menu.addSeparator()
            menu.addAction("Rename Project...", lambda: self.rename_project(item_id))
            a_up = menu.addAction("Move Up", lambda: self.move_selected_project_item(-1))
            a_dn = menu.addAction("Move Down", lambda: self.move_selected_project_item(1))
            a_up.setEnabled(can_reorder)
            a_dn.setEnabled(can_reorder)
            mv_menu = menu.addMenu("Move to Folder")
            mv_menu.addAction("(Top Level)", lambda: self._move_item_to_folder("project", item_id, None))
            for f in self.ar.project_folders():
                fid = int(f["id"])
                mv_menu.addAction(
                    str(f["name"]),
                    lambda _=False, target_fid=fid: self._move_item_to_folder("project", item_id, target_fid),
                )
            menu.addSeparator()
            menu.addAction("Reveal Source Folder in Finder / Explorer", lambda: self.reveal_project_folder(item_id))
            menu.addAction("Relink Source Folder...", lambda: self.relink_project_folder(item_id))
            menu.addAction("Copy Traces Locally (Offline Copy)...", lambda: self.copy_project_traces_locally(item_id))
            menu.addSeparator()
            menu.addAction("Remove Project from Viewer...", lambda: self.delete_project(item_id))

        if self.sidebar_undo.canUndo() or self.sidebar_undo.canRedo():
            menu.addSeparator()
            if self.sidebar_undo.canUndo():
                menu.addAction(f"Undo {self.sidebar_undo.undoText()}", self.sidebar_undo.undo)
            if self.sidebar_undo.canRedo():
                menu.addAction(f"Redo {self.sidebar_undo.redoText()}", self.sidebar_undo.redo)

        menu.exec(self.proj_tree.viewport().mapToGlobal(pos))

    def open_project(self, pid):
        if not self.ar.con.execute("SELECT 1 FROM projects WHERE id=?", (pid,)).fetchone():
            return
        if self.pid is not None and int(self.pid) != int(pid):
            self._close_project_scoped_tools()
        self.pid = pid
        self.ar.set_setting("last_project", pid)
        self.undo.clear()
        self.sm.load(pid)
        self.sv.resizeColumnsToContents()
        self.refresh_genotypes()
        self._update_title()
        self.refresh_projects()

    def new_project(self, folder_id: Optional[int] = None):
        if isinstance(folder_id, bool):
            folder_id = None
        if folder_id is None:
            folder_id = self._selected_folder_context()
        name, ok = QInputDialog.getText(self, "New Project", "Project name:")
        if ok and name.strip():
            before = self.ar.snapshot_project_workspace()
            try:
                pid = self.ar.create_project(name.strip(), folder_id=folder_id)
            except Exception as e:
                QMessageBox.warning(self, "New Project", str(e))
                return
            self._record_sidebar_change(
                before,
                f"Create Project '{name.strip()}'",
                include_after_project_ids=[pid],
                delete_missing_on_undo=True,
            )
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
                f"Loaded <b>{info['project_name']}</b> ({info['n_samples']} synthetic <code>.fsa</code> samples, "
                f"panel <b>{info['panel_name']}</b>).<br><br>"
                "Included scenarios:<br>"
                "• <b>A01–A02:</b> Clean heterozygote &amp; homozygote diploid calls<br>"
                "• <b>A03:</b> Historical reference mismatch (<i>Genotypes &rarr; Mismatches vs. Historical</i>)<br>"
                "• <b>A04:</b> Novel off-bin microvariant (<code>?</code>) for manual scoring<br>"
                "• <b>A05–A06:</b> Low RFU, heterozygote imbalance &amp; saturated pull-up flags<br>"
                "• <b>A07–A08:</b> Positive &amp; Negative (water blank) controls",
            )

        self._run(job, "Generating demo traces & scoring project...", done)

    def rename_project(self, pid: Optional[int] = None):
        if isinstance(pid, bool) or pid is None:
            pid = self.pid
        if pid is None:
            return
        r = self.ar.con.execute("SELECT name FROM projects WHERE id=?", (pid,)).fetchone()
        cur_name = r["name"] if r else ""
        name, ok = QInputDialog.getText(self, "Rename Project", "New name:", text=cur_name)
        if ok and name.strip() and name.strip() != cur_name:
            before = self.ar.snapshot_project_workspace()
            try:
                self.ar.rename_project(pid, name.strip())
            except Exception as e:
                QMessageBox.warning(self, "Rename Project", str(e))
                return
            self._record_sidebar_change(before, f"Rename Project '{cur_name}'")
            self.refresh_projects()
            self._update_title()

    def _clear_or_switch_after_project_delete(self):
        remaining = self.ar.projects()
        if remaining:
            self.open_project(int(remaining[0]["id"]))
        else:
            self.pid = None
            self.ar.set_setting("last_project", None)
            self.sm.load(None)
            self.gm.load(None)
            self.refresh_projects()
            self._update_title()

    def delete_project(self, pid: Optional[int] = None):
        if isinstance(pid, bool) or pid is None:
            pid = self.pid
        if pid is None:
            return
        r = self.ar.con.execute("SELECT name FROM projects WHERE id=?", (pid,)).fetchone()
        pname = r["name"] if r else "this project"

        dlg = QDialog(self)
        dlg.setWindowTitle("Remove Project from Viewer")
        dlg.setMinimumWidth(450)
        lay = QVBoxLayout(dlg)
        lay.setSpacing(10)
        lbl = QLabel(
            f"Remove project <b>{pname}</b> from FragmentMapper?<br><br>"
            "<b>Your original <code>.fsa</code> / <code>.hid</code> files in Finder / Explorer will NOT be deleted or modified.</b><br>"
            "Only the project view and its scoring/edit records inside FragmentMapper's workspace are removed "
            "(and you can undo this immediately with Cmd/Ctrl+Z in the Projects sidebar)."
        )
        lbl.setWordWrap(True)
        lay.addWidget(lbl)

        chk_purge = QCheckBox(
            "Also remove sample entries no longer used by any other project from the Archive index (disk files are never touched)"
        )
        chk_purge.setChecked(False)
        lay.addWidget(chk_purge)

        btns = QDialogButtonBox(QDialogButtonBox.Yes | QDialogButtonBox.Cancel)
        btns.button(QDialogButtonBox.Yes).setText("Remove from Viewer")
        btns.accepted.connect(dlg.accept)
        btns.rejected.connect(dlg.reject)
        lay.addWidget(btns)

        if dlg.exec() == QDialog.Accepted:
            was_active = pid == self.pid
            before = self.ar.snapshot_project_workspace(include_project_ids=[pid])
            self.ar.delete_project(pid, purge_unreferenced_samples=chk_purge.isChecked())
            self._record_sidebar_change(before, f"Remove Project '{pname}'", delete_missing_on_redo=True)
            if was_active:
                self._clear_or_switch_after_project_delete()
            else:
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
            "Electropherogram Trace Files (*.fsa *.hid);;All Files (*)",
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
        self._sync_open_project_tools_after_sample_change()
        self._update_title()
        msg = (
            f"{n} sample(s) added.\n\nSet Panel, Size Standard, and Analysis Method "
            "(select multiple samples and double-click a dropdown, or use 'Set for Selected ▾'), then click Analyze."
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
            self._sync_open_project_tools_after_sample_change()

    def fill_down(self):
        idx = sorted(self.sv.selectionModel().selectedIndexes(), key=lambda i: (i.column(), i.row()))
        if not idx:
            return
        by_col = {}
        for i in idx:
            by_col.setdefault(i.column(), []).append(i)
        editable_cols = set(SamplesModel.EDITABLE.keys()) | {SamplesModel.COL_REVIEWED}
        self.undo.beginMacro("fill down")
        try:
            for col, items in by_col.items():
                if col not in editable_cols:
                    continue
                val = items[0].data(Qt.EditRole)
                src_targets = [self.sp.mapToSource(i) for i in items[1:]]
                for si in src_targets:
                    self.sm.setData(si, val, Qt.EditRole)
        finally:
            self.undo.endMacro()
        for col, key in (
            (SamplesModel.COL_PANEL, "default_panel"),
            (SamplesModel.COL_STD, "default_std"),
            (SamplesModel.COL_METHOD, "default_method"),
        ):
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
        if self.pid in self._expanded_projects:
            self.refresh_projects()
        self._sync_open_sample_inspector()
        for container in list(self._tool_pages) + list(self._detached_windows):
            if isinstance(container.tool_widget, ExportStudioDialog) and container.tool_widget.pid == self.pid:
                container.tool_widget.refresh_samples()
        for w in self.plot_windows:
            w.sizing_changed([r["sample_id"] for r in self.sm.rows])
        n_stale = self.ar.count_stale_calls(self.pid) if self.pid is not None else 0
        stale_txt = (
            f" · {n_stale} manual edit(s) flagged STALE after configuration change"
            if n_stale > 0
            else ""
        )
        self.statusBar().showMessage(
            f"Analysis complete — Analysed: {stats['analysed']}, Skipped: {stats['skipped']}, "
            f"Failed: {stats['failed']}{stale_txt}",
            10000,
        )

    def refresh_genotypes(self):
        n = self._current_ploidy_cols()
        if self.gm.n != n:
            self.gm.n = n
            self.gm.cols = self.gm._cols()
        m = self.ar.methods()
        gp = next(iter(m.values())) if m else None
        self.gm.load(self.pid, gp.gq_pass if gp else 0.75, gp.gq_low if gp else 0.25)
        self.gv.resizeColumnsToContents()

    # ---------------------------------------- Workspace Tabs & Pop-Out Manager
    def _active_tool_widget(self) -> Optional[QWidget]:
        w = self.tabs.currentWidget()
        return w.tool_widget if isinstance(w, ToolTabPage) else None

    def _on_workspace_tab_changed(self, idx: int):
        if idx == 1:
            self.refresh_genotypes()
        w = self.tabs.widget(idx)
        if isinstance(w, ToolTabPage):
            w.tool_widget.setFocus(Qt.OtherFocusReason)

    def _context_undo(self):
        tw = self._active_tool_widget()
        if isinstance(tw, SizeMatchEditor):
            tw.undo.undo()
            return
        if self.proj_tree.hasFocus() and self.sidebar_undo.canUndo():
            self.sidebar_undo.undo()
            return
        self.undo.undo()

    def _context_redo(self):
        tw = self._active_tool_widget()
        if isinstance(tw, SizeMatchEditor):
            tw.undo.redo()
            return
        if self.proj_tree.hasFocus() and self.sidebar_undo.canRedo():
            self.sidebar_undo.redo()
            return
        self.undo.redo()

    def _trigger_export_shortcut(self):
        tw = self._active_tool_widget()
        if isinstance(tw, PlotWindow):
            tw.export_plots_dialog()
            return
        self.open_export_studio(2)

    @staticmethod
    def _configure_tool_shortcuts(widget: QWidget, embedded: bool):
        if isinstance(widget, SizeMatchEditor):
            if hasattr(widget, "_sc_undo"):
                widget._sc_undo.setEnabled(not embedded)
            if hasattr(widget, "_sc_redo"):
                widget._sc_redo.setEnabled(not embedded)
        elif isinstance(widget, PlotWindow):
            if hasattr(widget, "a_exp"):
                widget.a_exp.setShortcut(QKeySequence() if embedded else QKeySequence("Ctrl+P"))

    def _find_tool_by_key(self, key: str):
        if not key:
            return None, None
        for tp in self._tool_pages:
            if tp.tool_key == key:
                return tp, "tab"
        for dw in self._detached_windows:
            if dw.tool_key == key:
                return dw, "window"
        return None, None

    def _attach_tab_close_button(self, idx: int, page: ToolTabPage):
        """Attach a crisp accent-colored '×' close button directly on the tab background."""
        tbar = self.tabs.tabBar()
        btn = _AccentCloseButton(tbar)
        btn.clicked.connect(lambda _=False, p=page: self._close_tab_page(p))
        tbar.setTabButton(idx, QTabBar.LeftSide, None)
        tbar.setTabButton(idx, QTabBar.RightSide, btn)

    def _open_tool(
        self,
        widget: QWidget,
        title: str,
        icon_name: str,
        *,
        tool_key: str = "",
        project_scoped: bool = True,
        replace_existing: bool = False,
    ) -> QWidget:
        if tool_key:
            existing, kind = self._find_tool_by_key(tool_key)
            if existing is not None:
                if replace_existing:
                    if kind == "tab":
                        self._close_tab_page(existing)
                    else:
                        existing.close()
                else:
                    if kind == "tab":
                        idx = self.tabs.indexOf(existing)
                        if idx >= 0:
                            self.tabs.setCurrentIndex(idx)
                    else:
                        existing.show()
                        existing.raise_()
                        existing.activateWindow()
                    return existing.tool_widget

        if self.prefs.tool_open_mode == "Separate Windows":
            self._configure_tool_shortcuts(widget, embedded=False)
            dw = DetachedToolWindow(
                widget, title, icon_name, tool_key=tool_key, project_scoped=project_scoped, parent=None
            )
            dw.dockRequested.connect(self._dock_tool_window)
            dw.windowClosed.connect(self._on_detached_window_closed)
            self._detached_windows.append(dw)
            dw.show()
            dw.raise_()
            return widget

        self._configure_tool_shortcuts(widget, embedded=True)
        page = ToolTabPage(
            widget, title, icon_name, tool_key=tool_key, project_scoped=project_scoped, parent=self.tabs
        )
        page.popOutRequested.connect(self._pop_out_tab_page)
        page.closeRequested.connect(self._close_tab_page)
        self._tool_pages.append(page)
        idx = self.tabs.addTab(page, icon(icon_name), title.replace("&", "&&"))
        self._attach_tab_close_button(idx, page)
        self.tabs.setCurrentIndex(idx)
        return widget

    def _pop_out_tab_page(self, page: ToolTabPage) -> DetachedToolWindow:
        idx = self.tabs.indexOf(page)
        if idx >= 0:
            self.tabs.removeTab(idx)
        if page in self._tool_pages:
            self._tool_pages.remove(page)
        widget = page.detach_widget()
        title, icon_name, tool_key, pscoped = page.tab_title, page.icon_name, page.tool_key, page.project_scoped
        page.deleteLater()

        self._configure_tool_shortcuts(widget, embedded=False)
        dw = DetachedToolWindow(
            widget, title, icon_name, tool_key=tool_key, project_scoped=pscoped, parent=None
        )
        dw.dockRequested.connect(self._dock_tool_window)
        dw.windowClosed.connect(self._on_detached_window_closed)
        self._detached_windows.append(dw)
        dw.show()
        dw.raise_()
        dw.activateWindow()
        return dw

    def _dock_tool_window(self, dw: DetachedToolWindow) -> ToolTabPage:
        if dw in self._detached_windows:
            self._detached_windows.remove(dw)
        widget = dw.detach_widget()
        title, icon_name, tool_key, pscoped = dw.tab_title, dw.icon_name, dw.tool_key, dw.project_scoped
        dw.close()
        dw.deleteLater()

        self._configure_tool_shortcuts(widget, embedded=True)
        page = ToolTabPage(
            widget, title, icon_name, tool_key=tool_key, project_scoped=pscoped, parent=self.tabs
        )
        page.popOutRequested.connect(self._pop_out_tab_page)
        page.closeRequested.connect(self._close_tab_page)
        self._tool_pages.append(page)
        idx = self.tabs.addTab(page, icon(icon_name), title.replace("&", "&&"))
        self._attach_tab_close_button(idx, page)
        self.tabs.setCurrentIndex(idx)
        return page

    def _cleanup_tool_widget(self, widget: QWidget):
        if isinstance(widget, PlotWindow) and widget in self.plot_windows:
            self.plot_windows.remove(widget)
        if isinstance(widget, LibraryManager):
            self.an.reload_library()
            self._update_project_panels_btn()

    def _close_tab_page(self, page: ToolTabPage):
        if page not in self._tool_pages and self.tabs.indexOf(page) < 0:
            return
        idx = self.tabs.indexOf(page)
        if idx >= 2:
            self.tabs.removeTab(idx)
        if page in self._tool_pages:
            self._tool_pages.remove(page)
        self._cleanup_tool_widget(page.tool_widget)
        page.deleteLater()

    def _on_detached_window_closed(self, dw: DetachedToolWindow):
        if dw in self._detached_windows:
            self._detached_windows.remove(dw)
        self._cleanup_tool_widget(dw.tool_widget)
        dw.deleteLater()

    def _on_tab_close_requested(self, idx: int):
        if idx < 2:
            return
        w = self.tabs.widget(idx)
        if isinstance(w, ToolTabPage):
            self._close_tab_page(w)

    def _tab_bar_context_menu(self, pos: QPoint):
        idx = self.tabs.tabBar().tabAt(pos)
        if idx < 2:
            return
        w = self.tabs.widget(idx)
        if not isinstance(w, ToolTabPage):
            return
        menu = QMenu(self)
        menu.addAction("Pop Out to Separate Window", lambda: self._pop_out_tab_page(w))
        menu.addAction("Close Tab", lambda: self._close_tab_page(w))
        if len(self._tool_pages) > 1:
            menu.addSeparator()
            menu.addAction(
                "Close Other Tool Tabs",
                lambda: [self._close_tab_page(p) for p in list(self._tool_pages) if p is not w],
            )
        menu.exec(self.tabs.tabBar().mapToGlobal(pos))

    def _close_project_scoped_tools(self):
        for tp in list(self._tool_pages):
            if tp.project_scoped:
                self._close_tab_page(tp)
        for dw in list(self._detached_windows):
            if dw.project_scoped:
                dw.close()

    # ------------------------------------------------------------ plots
    def _open_plot(self, rows, marker=None):
        if not rows:
            QMessageBox.information(self, "Display Plots", "Select one or more samples first.")
            return
        self._plot_counter += 1
        all_rows = list(self.sm.rows) if self.sm.rows else list(rows)
        req_sids = {int(r["sample_id"]) for r in rows}
        all_sids = {int(r["sample_id"]) for r in all_rows}
        use_all = bool(all_rows) and req_sids.issubset(all_sids)
        plot_rows = all_rows if use_all else list(rows)
        init_checked = req_sids if (use_all and len(req_sids) < len(all_sids)) else None
        w = PlotWindow(
            self.ar,
            self.an,
            self.pid,
            plot_rows,
            self.undo,
            marker,
            parent=self,
            initial_checked_sids=init_checked,
        )
        w.callsChanged.connect(lambda _sid: self._calls_changed())
        w.sampleReviewedChanged.connect(self._on_sample_reviewed_changed)
        w.panelEdited.connect(self._on_panel_edited_in_plot)
        w.openSizeMatch.connect(lambda sids: self.size_match([r for r in self.sm.rows if r["sample_id"] in sids]))
        w.openSampleInspector.connect(lambda sid: self.inspect_selected_sample(sample_id=sid))
        w._inspector_routed = True
        w.destroyed.connect(lambda *_: self.plot_windows.remove(w) if w in self.plot_windows else None)
        self.plot_windows.append(w)
        if marker:
            tab_title = f"Plots — {marker}"
        elif len(rows) == 1:
            sname = str(rows[0].get("sample_name") or rows[0].get("file_name") or "Sample")
            tab_title = f"Plot: {sname[:20]}"
        else:
            tab_title = "Samples Plot" if self._plot_counter == 1 else f"Samples Plot ({self._plot_counter})"
        self._open_tool(w, tab_title, "plot", project_scoped=True)

    def _on_sample_reviewed_changed(self, sid: int, reviewed: bool):
        self.sm.set_reviewed_for_sid(sid, reviewed)
        self.sp.invalidate()
        if self.pid in self._expanded_projects:
            self.refresh_projects()
        self._sync_open_sample_inspector()
        for container in list(self._tool_pages) + list(self._detached_windows):
            if isinstance(container.tool_widget, ExportStudioDialog) and container.tool_widget.pid == self.pid:
                container.tool_widget.refresh_samples()

    def _on_panel_edited_in_plot(self):
        self.an.reload_library()
        self.refresh_genotypes()
        for container in list(self._tool_pages) + list(self._detached_windows):
            tw = container.tool_widget
            if isinstance(tw, LibraryManager) and hasattr(tw, "pm"):
                tw.pm.reload_from_archive()

    def _calls_changed(self):
        QTimer.singleShot(0, self._refresh_after_calls_changed)

    def _refresh_after_calls_changed(self):
        self.refresh_genotypes()
        self.refresh_projects()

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
        src_col = self.sp.mapToSource(idx).column()
        if src_col not in SamplesModel.EDITABLE and src_col != SamplesModel.COL_REVIEWED:
            self._open_plot([self.sm.rows[self.sp.mapToSource(idx).row()]])

    def _genotype_dclick(self, idx):
        if self.gm.cols[idx.column()] == "Comment":
            return
        g = self.gm.rows[self.gp.mapToSource(idx).row()]
        rows = [r for r in self.sm.rows if r["sample_id"] == g["sample_id"]]
        self._open_plot(rows, g["marker"])

    def size_match(self, rows=None):
        if isinstance(rows, bool):
            rows = None
        if not self._need_project():
            return
        all_rows = list(self.sm.rows)
        if not all_rows:
            QMessageBox.information(self, "Size Match Editor", "Add at least one sample to the project first.")
            return
        sel_rows = list(rows) if rows is not None else self._selected_sample_rows()
        if sel_rows and len(sel_rows) < len(all_rows):
            checked_ids: Optional[set[int]] = {int(r["sample_id"]) for r in sel_rows}
            active_sid = int(sel_rows[0]["sample_id"])
        else:
            checked_ids = None
            active_sid = int(sel_rows[0]["sample_id"]) if sel_rows else int(all_rows[0]["sample_id"])
        dlg = SizeMatchEditor(
            self.ar,
            self.an,
            self.pid,
            all_rows,
            parent=self,
            active_sample_id=active_sid,
            checked_sample_ids=checked_ids,
        )
        dlg.sizingChanged.connect(self._sizing_changed)
        self._open_tool(
            dlg, "Size Match Editor", "sizematch", tool_key="size_match", project_scoped=True, replace_existing=True
        )

    def _sync_open_sample_inspector(self):
        """Refresh the sample list inside an open Sample Inspector if it belongs to the active project."""
        existing, _kind = self._find_tool_by_key("sample_inspector")
        if existing is not None and isinstance(existing.tool_widget, SampleInspectorDialog):
            if self.pid is not None and existing.tool_widget.project_id == self.pid:
                existing.tool_widget.set_project_samples(self.pid, list(self.sm.rows))

    def _sync_open_project_tools_after_sample_change(self):
        """Keep all open project-scoped tools in sync whenever samples are added to or removed from the active project."""
        self._sync_open_sample_inspector()
        rows_now = list(self.sm.rows)
        for w in list(self.plot_windows):
            if w.pid == self.pid and hasattr(w, "reload_project_samples"):
                w.reload_project_samples(rows_now)
        for container in list(self._tool_pages) + list(self._detached_windows):
            tw = container.tool_widget
            if isinstance(tw, ExportStudioDialog) and tw.pid == self.pid:
                tw.refresh_samples()
            elif isinstance(tw, SizeMatchEditor) and tw.pid == self.pid:
                valid_ids = {int(r["sample_id"]) for r in rows_now}
                old_ids = {int(r["sample_id"]) for r in tw.rows}
                if valid_ids != old_ids:
                    if not rows_now:
                        if isinstance(container, ToolTabPage):
                            self._close_tab_page(container)
                        else:
                            container.close()
                    else:
                        if isinstance(container, ToolTabPage):
                            self._close_tab_page(container)
                        else:
                            container.close()
                        self.size_match(rows_now)

    def inspect_selected_sample(self, sample_id: Optional[int] = None, project_id: Optional[int] = None):
        if isinstance(sample_id, bool):
            sample_id = None
        if isinstance(project_id, bool):
            project_id = None
        if project_id is not None and int(project_id) != self.pid:
            self.open_project(int(project_id))
        if not self._need_project():
            return
        all_rows = list(self.sm.rows)
        if not all_rows:
            QMessageBox.information(self, "Sample Inspector", "Add at least one sample to the project first.")
            return

        if sample_id is not None:
            sid = int(sample_id)
        else:
            sel = self._selected_sample_rows()
            sid = int(sel[0]["sample_id"]) if sel else int(all_rows[0]["sample_id"])

        r_proj = self.ar.con.execute("SELECT name FROM projects WHERE id=?", (self.pid,)).fetchone()
        proj_name = str(r_proj["name"]) if r_proj else ""

        existing, kind = self._find_tool_by_key("sample_inspector")
        if (
            existing is not None
            and isinstance(existing.tool_widget, SampleInspectorDialog)
            and existing.tool_widget.project_id == self.pid
        ):
            existing.tool_widget.set_project_samples(self.pid, all_rows, select_sid=sid, project_name=proj_name)
            if kind == "tab":
                idx = self.tabs.indexOf(existing)
                if idx >= 0:
                    self.tabs.setCurrentIndex(idx)
            else:
                existing.show()
                existing.raise_()
                existing.activateWindow()
            return

        dlg = SampleInspectorDialog(
            self.ar,
            sid,
            project_id=self.pid,
            rows=all_rows,
            project_name=proj_name,
            parent=self,
        )
        self._open_tool(
            dlg,
            "Sample Inspector",
            "inspector",
            tool_key="sample_inspector",
            project_scoped=True,
            replace_existing=True,
        )

    def _sizing_changed(self, sids):
        self.sm.load(self.pid)
        self.refresh_genotypes()
        if self.pid in self._expanded_projects:
            self.refresh_projects()
        self._sync_open_sample_inspector()
        for container in list(self._tool_pages) + list(self._detached_windows):
            if isinstance(container.tool_widget, ExportStudioDialog) and container.tool_widget.pid == self.pid:
                container.tool_widget.refresh_samples()
        for w in self.plot_windows:
            w.sizing_changed(sids)

    def library(self, tab=0):
        existing, kind = self._find_tool_by_key("library")
        if existing is not None:
            if hasattr(existing.tool_widget, "tabs"):
                existing.tool_widget.tabs.setCurrentIndex(tab)
            if kind == "tab":
                idx = self.tabs.indexOf(existing)
                if idx >= 0:
                    self.tabs.setCurrentIndex(idx)
            else:
                existing.show()
                existing.raise_()
                existing.activateWindow()
            return
        dlg = LibraryManager(self.ar, lambda: self.pid, tab, parent=self)
        dlg.changed.connect(lambda: (self.an.reload_library(), self._update_project_panels_btn()))
        self._open_tool(dlg, "Panel Manager", "panels", tool_key="library", project_scoped=False)

    # ---------------------------------------------- Export & Print Studio
    def open_export_studio(
        self,
        initial_tab: int = 2,
        sample_rows: Optional[List[dict]] = None,
        marker: str = "",
        x_range=None,
        visible_dyes=None,
        panes_per_page: int = 4,
    ):
        if isinstance(initial_tab, bool):
            initial_tab = 2
        if not self._need_project():
            return
        if sample_rows is not None:
            rows = sample_rows
        else:
            sb_sids = self._sidebar_selected_sample_ids_for_active_project()
            if sb_sids:
                sb_set = set(sb_sids)
                sel = [r for r in self.sm.rows if int(r["sample_id"]) in sb_set]
            else:
                sel = self._selected_sample_rows()
            # Default cleanly to Selected only when the user explicitly multi-selected a subset;
            # otherwise export all project samples so a single accidental table click never surprises.
            rows = sel if (2 <= len(sel) < len(self.sm.rows)) else None
        dlg = ExportStudioDialog(
            self.ar,
            self.an,
            self.pid,
            sample_rows=rows,
            initial_tab=initial_tab,
            initial_marker=marker,
            initial_x_range=x_range,
            initial_dyes=visible_dyes,
            initial_panes=panes_per_page,
            parent=self,
        )
        dlg.tbl_ploidy_sb.setValue(self._current_ploidy_cols())
        self._open_tool(
            dlg,
            "Export & Print Studio",
            "export",
            tool_key="export_studio",
            project_scoped=True,
            replace_existing=True,
        )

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

    def import_historical_table(self):
        f, _ = QFileDialog.getOpenFileName(
            self, "Import Historical Genotypes Table", "", "Genotype Tables (*.txt *.tsv *.csv);;All Files (*)"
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

    def _collect_genotype_export_rows(self, filtered_only: bool = False) -> Tuple[List[dict], List[dict]]:
        """Return ``(sample_rows, call_rows)`` for the active project (optionally filtered to visible Genotypes rows)."""
        all_samples = [dict(r) for r in self.ar.project_samples(self.pid)]
        for r in all_samples:
            sj = r.get("sizing_json")
            if sj:
                try:
                    r["sq"] = json.loads(sj).get("sq")
                except Exception:
                    r["sq"] = None
            else:
                r["sq"] = None

        all_calls: List[dict] = []
        for r in self.ar.project_calls(self.pid):
            d = dict(r)
            d.update(json.loads(r["call_json"]))
            d["panel"] = r["panel"]
            all_calls.append(d)

        if not filtered_only:
            return all_samples, all_calls

        visible_keys = set()
        visible_sids = set()
        for row_i in range(self.gp.rowCount()):
            src_row = self.gp.mapToSource(self.gp.index(row_i, 0)).row()
            if 0 <= src_row < len(self.gm.rows):
                gr = self.gm.rows[src_row]
                visible_keys.add((int(gr["sample_id"]), str(gr["marker"])))
                visible_sids.add(int(gr["sample_id"]))
        filt_calls = [c for c in all_calls if (int(c["sample_id"]), str(c["marker"])) in visible_keys]
        filt_samples = [s for s in all_samples if int(s["sample_id"]) in visible_sids]
        return filt_samples, filt_calls

    def build_quick_export_matrix(
        self,
        shape: str = "long",
        *,
        filtered_only: bool = False,
        missing: str = "",
        exclude_stale: Optional[bool] = None,
        reviewed_only: Optional[bool] = None,
    ) -> Tuple[List[str], List[List[str]]]:
        """Build ``(headers, rows)`` in ``long``, ``wide``, or ``binary`` shape for fast export."""
        samples, calls = self._collect_genotype_export_rows(filtered_only=filtered_only)
        use_ex_stale = self._quick_export_exclude_stale if exclude_stale is None else bool(exclude_stale)
        use_rev_only = self._quick_export_reviewed_only if reviewed_only is None else bool(reviewed_only)
        if use_rev_only:
            rev_sids = {int(s["sample_id"]) for s in samples if bool(int(s.get("reviewed") or 0))}
            samples = [s for s in samples if int(s["sample_id"]) in rev_sids]
            calls = [c for c in calls if int(c["sample_id"]) in rev_sids]
        ploidy = self._current_ploidy_cols()
        if shape == "wide":
            return build_wide_genotype_rows(
                samples, calls, n_alleles=ploidy, missing=missing, exclude_stale=use_ex_stale, reviewed_only=use_rev_only
            )
        if shape == "binary":
            return build_binary_aflp_rows(
                samples, calls, panels_db=self.ar.panels(), missing=missing or "NA",
                exclude_stale=use_ex_stale, reviewed_only=use_rev_only,
            )
        return build_long_genotype_rows(calls, n_alleles=ploidy, missing=missing, exclude_stale=use_ex_stale)

    def _reset_quick_export_btn_text(self):
        if hasattr(self, "btn_g_export"):
            self.btn_g_export.setText("Quick Export ▾")

    def _flash_quick_export_feedback(self, label: str):
        if hasattr(self, "btn_g_export"):
            self.btn_g_export.setText(label)
            self._quick_export_timer.start(2500)

    def quick_export_genotypes(
        self,
        shape: str = "long",
        fmt: str = "tsv",
        *,
        path: Optional[str] = None,
        filtered_only: Optional[bool] = None,
    ) -> int:
        """One-click genotype export to .txt/.tsv, .csv, .html, or clipboard without Export Studio."""
        if not self._need_project():
            return 0
        use_filt = self._quick_export_filtered_only if filtered_only is None else bool(filtered_only)
        headers, rows = self.build_quick_export_matrix(shape, filtered_only=use_filt)

        if fmt == "clipboard":
            QApplication.clipboard().setText(format_tabular_text(headers, rows, delimiter="\t"))
            self.statusBar().showMessage(f"Copied {len(rows):,} {shape} genotype row(s) to clipboard.", 6000)
            self._flash_quick_export_feedback(f"✓ Copied ({len(rows):,})")
            return len(rows)

        if path is None:
            ext_map = {
                "tsv": ("genotypes.txt", "Tab-Delimited Text (*.txt *.tsv)"),
                "csv": ("genotypes.csv", "Comma-Separated Values (*.csv)"),
                "html": ("genotypes.html", "Styled HTML Table (*.html)"),
            }
            base, flt_str = ext_map.get(fmt, ("genotypes.txt", "Tab-Delimited Text (*.txt *.tsv)"))
            prefix = {"long": "genotypes_long", "wide": "genotypes_wide", "binary": "genotypes_aflp_01"}.get(shape, "genotypes")
            default_name = prefix + os.path.splitext(base)[1]
            path, _ = QFileDialog.getSaveFileName(self, "Quick Export Genotypes", default_name, flt_str)
            if not path:
                return 0

        n = write_tabular_file(headers, rows, path, fmt=fmt, title=f"FragmentMapper Genotypes ({shape.title()})")
        self.statusBar().showMessage(f"Exported {n:,} genotype row(s) ({shape}, {fmt.upper()}) to {path}", 10000)
        self._flash_quick_export_feedback(f"✓ Saved ({n:,})")
        return n

    def _show_quick_export_menu(self):
        if not self._need_project():
            return
        menu = QMenu(self)

        vis_n = self.gp.rowCount()
        tot_n = self.gm.rowCount()
        a_filt = QAction(f"Export currently filtered rows only ({vis_n:,} / {tot_n:,} rows)", menu)
        a_filt.setCheckable(True)
        a_filt.setChecked(self._quick_export_filtered_only)
        a_filt.toggled.connect(lambda on: setattr(self, "_quick_export_filtered_only", bool(on)))
        menu.addAction(a_filt)

        n_stale = self.ar.count_stale_calls(self.pid) if self.pid is not None else 0
        a_stale = QAction(f"Exclude STALE manual calls ({n_stale} in project)", menu)
        a_stale.setCheckable(True)
        a_stale.setChecked(self._quick_export_exclude_stale)
        a_stale.toggled.connect(lambda on: setattr(self, "_quick_export_exclude_stale", bool(on)))
        menu.addAction(a_stale)

        a_rev = QAction("Reviewed samples only (publication-ready)", menu)
        a_rev.setCheckable(True)
        a_rev.setChecked(self._quick_export_reviewed_only)
        a_rev.toggled.connect(lambda on: setattr(self, "_quick_export_reviewed_only", bool(on)))
        menu.addAction(a_rev)
        menu.addSeparator()

        m_long = menu.addMenu("Long Format (Sample × Marker)")
        m_long.addAction("Tab-Delimited (.txt / .tsv)...", lambda: self.quick_export_genotypes("long", "tsv"))
        m_long.addAction("CSV (.csv)...", lambda: self.quick_export_genotypes("long", "csv"))
        m_long.addAction("HTML Table (.html)...", lambda: self.quick_export_genotypes("long", "html"))
        m_long.addSeparator()
        m_long.addAction("Copy Long Table to Clipboard", lambda: self.quick_export_genotypes("long", "clipboard"))

        m_wide = menu.addMenu("Wide Matrix (Sample × Marker Columns)")
        m_wide.addAction("Tab-Delimited (.txt / .tsv)...", lambda: self.quick_export_genotypes("wide", "tsv"))
        m_wide.addAction("CSV (.csv)...", lambda: self.quick_export_genotypes("wide", "csv"))
        m_wide.addAction("HTML Table (.html)...", lambda: self.quick_export_genotypes("wide", "html"))
        m_wide.addSeparator()
        m_wide.addAction("Copy Wide Matrix to Clipboard", lambda: self.quick_export_genotypes("wide", "clipboard"))

        m_bin = menu.addMenu("Binary 0/1 Matrix (AFLP Presence–Absence)")
        m_bin.addAction("Tab-Delimited (.txt / .tsv)...", lambda: self.quick_export_genotypes("binary", "tsv"))
        m_bin.addAction("CSV (.csv)...", lambda: self.quick_export_genotypes("binary", "csv"))
        m_bin.addAction("HTML Table (.html)...", lambda: self.quick_export_genotypes("binary", "html"))
        m_bin.addSeparator()
        m_bin.addAction("Copy Binary 0/1 Matrix to Clipboard", lambda: self.quick_export_genotypes("binary", "clipboard"))

        menu.addSeparator()
        menu.addAction("Open Full Export && Print Studio...", lambda: self.open_export_studio(1))
        menu.exec(self.btn_g_export.mapToGlobal(QPoint(0, self.btn_g_export.height())))

    def export_table(self):
        if not self._need_project():
            return
        filters = ";;".join(
            [
                "Tab-Delimited Long (*.txt *.tsv)",
                "CSV Long (*.csv)",
                "Tab-Delimited Wide Matrix (*.txt *.tsv)",
                "CSV Wide Matrix (*.csv)",
                "Binary 0/1 AFLP Matrix (*.csv)",
                "Styled HTML Table (*.html)",
            ]
        )
        f, chosen = QFileDialog.getSaveFileName(self, "Quick Export Genotypes Table", "genotypes.txt", filters)
        if not f:
            return
        fl = f.lower()
        if "Binary" in chosen:
            shape, fmt = "binary", ("tsv" if fl.endswith((".txt", ".tsv")) else "csv")
        elif "Wide" in chosen:
            shape = "wide"
            fmt = "csv" if ("CSV" in chosen or fl.endswith(".csv")) else ("html" if fl.endswith(".html") else "tsv")
        elif "HTML" in chosen or fl.endswith(".html"):
            shape, fmt = "long", "html"
        elif "CSV" in chosen or fl.endswith(".csv"):
            shape, fmt = "long", "csv"
        else:
            shape, fmt = "long", "tsv"
        self.quick_export_genotypes(shape, fmt, path=f, filtered_only=self._quick_export_filtered_only)

    def export_fsa(self):
        rows = self._selected_sample_rows() or self.sm.rows
        if not rows:
            return
        d = QFileDialog.getExistingDirectory(self, "Copy Original Unmodified Sample Files To")
        if not d:
            return
        n = 0
        for r in rows:
            src = str(r["path"])
            if not os.path.exists(src):
                continue
            fname = str(r["file_name"])
            dst = os.path.join(d, fname)
            if os.path.exists(dst):
                if os.path.abspath(src) == os.path.abspath(dst):
                    continue
                parent_tag = os.path.basename(os.path.dirname(src)).replace(" ", "_")
                stem, ext = os.path.splitext(fname)
                cand = os.path.join(d, f"{parent_tag}_{fname}") if parent_tag else os.path.join(d, f"{stem}_{r['sample_id']}{ext}")
                if os.path.exists(cand):
                    cand = os.path.join(d, f"{stem}_{r['sample_id']}{ext}")
                dst = cand
            shutil.copy2(src, dst)
            n += 1
        QMessageBox.information(
            self,
            "Sample Files Exported",
            f"{n} unmodified sample file(s) copied.\n\n"
            "Original trace files are never modified and remain compatible with any ABIF-compliant software.",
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
            QMessageBox.information(
                self, "Archive Location Updated", "Restart FragmentMapper to open the selected archive."
            )

    # ----------------------------------------------------- browser/audit
    def archive_browser(self):
        existing, kind = self._find_tool_by_key("archive_browser")
        if existing is not None:
            if hasattr(existing.tool_widget, "search"):
                existing.tool_widget.search()
            if kind == "tab":
                idx = self.tabs.indexOf(existing)
                if idx >= 0:
                    self.tabs.setCurrentIndex(idx)
            else:
                existing.show()
                existing.raise_()
                existing.activateWindow()
            return
        dlg = ArchiveBrowser(self)
        self._open_tool(dlg, "Archive Browser", "search", tool_key="archive_browser", project_scoped=False)

    def audit_trail(self):
        dlg = QDialog(self)
        dlg.setWindowTitle("Audit Trail — Manual Scoring History")
        dlg.resize(960, 520)
        lay = QVBoxLayout(dlg)
        lay.setContentsMargins(12, 12, 12, 12)
        t = QTableWidget(0, 7)
        t.setAlternatingRowColors(True)
        t.verticalHeader().setDefaultSectionSize(25)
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

    def check_for_updates(self):
        from .updater_dialog import UpdateDialog
        UpdateDialog(self).exec()

    def about(self):
        dlg = QDialog(self)
        dlg.setWindowTitle("About FragmentMapper")
        dlg.setFixedWidth(460)
        lay = QVBoxLayout(dlg)
        lay.setContentsMargins(24, 24, 24, 20)
        lay.setSpacing(12)

        top = QHBoxLayout()
        ic_lbl = QLabel()
        pm = app_pixmap(64)
        pm.setDevicePixelRatio(2)
        ic_lbl.setPixmap(pm)
        ic_lbl.setFixedSize(64, 64)
        top.addWidget(ic_lbl)

        tok = active_theme_tokens()
        title_lbl = QLabel(
            f"<div style='font-size:17px; font-weight:700; color:{tok['text']};'>FragmentMapper {__version__}</div>"
            f"<div style='color:{tok['text_secondary']}; margin-top:3px;'>Capillary-electrophoresis fragment analysis "
            "and microsatellite genotyping for macOS, Windows, and Linux.</div>"
        )
        title_lbl.setWordWrap(True)
        top.addWidget(title_lbl, 1)
        lay.addLayout(top)

        body = QLabel(
            "• Works completely offline — network access is only used when you click Check for Updates.<br>"
            "• Reads <code>.fsa</code> / <code>.hid</code> trace files strictly read-only.<br>"
            "• Calibration: Local Southern (Elder &amp; Southern, 1983), cubic spline, and polynomial fits.<br>"
            "• Local SQLite archive indexing historical capillary runs for fast multi-facet search.<br><br>"
            f"<span style='color:{tok['text_muted']}; font-size:11px;'>Independent open-source software project, not affiliated "
            "with or endorsed by any commercial instrument or software vendor.</span>"
        )
        body.setWordWrap(True)
        lay.addWidget(body)

        btn_row = QHBoxLayout()
        upd_btn = QPushButton("Check for Updates...")
        upd_btn.setToolTip("Check GitHub for newer FragmentMapper releases.")
        upd_btn.clicked.connect(lambda: (dlg.accept(), self.check_for_updates()))
        btn_row.addWidget(upd_btn)
        btn_row.addStretch(1)
        ok_btn = QPushButton("OK")
        ok_btn.setObjectName("PrimaryButton")
        ok_btn.clicked.connect(dlg.accept)
        btn_row.addWidget(ok_btn)
        lay.addLayout(btn_row)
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
