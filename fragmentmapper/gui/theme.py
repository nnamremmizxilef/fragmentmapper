"""Modern macOS desktop theme + ggpubr publication plot styling for FragmentMapper."""
from __future__ import annotations

import sys

import pyqtgraph as pg
from PySide6.QtCore import Qt
from PySide6.QtGui import QColor, QFont, QFontDatabase, QPalette
from PySide6.QtWidgets import QApplication


def ui_font_family() -> str:
    """Pick a clean native UI font across macOS, Windows, and Linux."""
    families = set(QFontDatabase.families())
    if sys.platform == "darwin":
        for cand in (".AppleSystemUIFont", "SF Pro Text", "Helvetica Neue", "Inter"):
            if cand in families or cand == ".AppleSystemUIFont":
                return cand
    elif sys.platform == "win32":
        for cand in ("Segoe UI Variable Text", "Segoe UI", "Inter"):
            if cand in families:
                return cand
    for cand in ("Inter", "SF Pro Text", "Helvetica Neue", "Segoe UI", "DejaVu Sans"):
        if cand in families:
            return cand
    return "Sans Serif"


def plot_font(size_pt: float = 9.0, bold: bool = False) -> QFont:
    f = QFont(ui_font_family())
    f.setPointSizeF(size_pt)
    f.setBold(bold)
    return f


QSS = """
/* --- Base surfaces --- */
QMainWindow, QDialog {
    background-color: #F4F6F9;
    color: #0F172A;
}

QWidget {
    color: #0F172A;
    selection-background-color: #DBEAFE;
    selection-color: #0F172A;
}

/* --- Menu bar & menus --- */
QMenuBar {
    background-color: #FFFFFF;
    border-bottom: 1px solid #E2E8F0;
    padding: 2px 6px;
}
QMenuBar::item {
    background: transparent;
    padding: 5px 10px;
    border-radius: 5px;
    color: #1E293B;
}
QMenuBar::item:selected {
    background-color: #EFF6FF;
    color: #1D4ED8;
}
QMenu {
    background-color: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 8px;
    padding: 5px;
}
QMenu::item {
    padding: 6px 24px 6px 12px;
    border-radius: 5px;
    color: #0F172A;
}
QMenu::item:selected {
    background-color: #2563EB;
    color: #FFFFFF;
}
QMenu::separator {
    height: 1px;
    background: #E2E8F0;
    margin: 4px 8px;
}

/* --- Toolbars --- */
QToolBar {
    background-color: #FFFFFF;
    border-bottom: 1px solid #E2E8F0;
    spacing: 6px;
    padding: 6px 12px;
}
QToolBar::separator {
    width: 1px;
    background-color: #E2E8F0;
    margin: 4px 6px;
}
QToolButton {
    background-color: transparent;
    border: 1px solid transparent;
    border-radius: 6px;
    padding: 5px 10px;
    font-weight: 500;
    color: #1E293B;
}
QToolButton:hover {
    background-color: #F1F5F9;
    border-color: #E2E8F0;
}
QToolButton:pressed {
    background-color: #E2E8F0;
}
QToolButton#AnalyzeToolBtn {
    background-color: #16A34A;
    color: #FFFFFF;
    border: 1px solid #15803D;
    border-radius: 6px;
    padding: 5px 14px;
    font-weight: 600;
}
QToolButton#AnalyzeToolBtn:hover {
    background-color: #15803D;
}

/* --- Left macOS Finder-style Sidebar --- */
QWidget#SidebarPanel {
    background-color: #EEF2F7;
    border-right: 1px solid #DCE3EC;
}
QLabel#SidebarTitle {
    color: #475569;
    font-size: 11px;
    font-weight: 700;
    letter-spacing: 0.6px;
    padding: 4px 4px 2px 4px;
}
QListWidget#SidebarList {
    background-color: transparent;
    border: none;
    outline: none;
    padding: 2px;
}
QListWidget#SidebarList::item {
    padding: 7px 10px;
    margin: 1px 0px;
    border-radius: 7px;
    color: #1E293B;
}
QListWidget#SidebarList::item:hover {
    background-color: #E2E8F0;
}
QListWidget#SidebarList::item:selected {
    background-color: #FFFFFF;
    color: #1D4ED8;
    font-weight: 600;
    border: 1px solid #CBD5E1;
}
QFrame#ArchiveCard {
    background-color: #FFFFFF;
    border: 1px solid #DCE3EC;
    border-radius: 8px;
}

/* --- Workflow quick-start banner --- */
QFrame#HintBanner {
    background-color: #EFF6FF;
    border: 1px solid #BFDBFE;
    border-radius: 8px;
}

/* --- Modern Segmented Tabs --- */
QTabWidget::pane {
    background-color: #FFFFFF;
    border: 1px solid #DCE3EC;
    border-radius: 8px;
    top: -1px;
}
QTabBar::tab {
    background-color: #E8EEF5;
    color: #475569;
    border: 1px solid #DCE3EC;
    border-bottom: none;
    padding: 7px 18px;
    margin-right: 4px;
    border-top-left-radius: 7px;
    border-top-right-radius: 7px;
    font-weight: 600;
}
QTabBar::tab:hover:!selected {
    background-color: #F1F5F9;
    color: #1E293B;
}
QTabBar::tab:selected {
    background-color: #FFFFFF;
    color: #1D4ED8;
    border-bottom: 2px solid #FFFFFF;
}

/* --- Tables (ggpubr clean scientific data grid) --- */
QTableView, QTableWidget, QTreeWidget, QListWidget {
    background-color: #FFFFFF;
    alternate-background-color: #F9FBFD;
    border: 1px solid #E2E8F0;
    border-radius: 7px;
    gridline-color: #EEF2F6;
    outline: none;
    selection-background-color: #DBEAFE;
    selection-color: #0F172A;
}
QTableView::item, QTableWidget::item, QTreeWidget::item {
    padding: 3px 8px;
}
QTableView::item:selected, QTableWidget::item:selected, QTreeWidget::item:selected {
    background-color: #DBEAFE;
    color: #0F172A;
}
QHeaderView {
    background-color: #F8FAFC;
    border: none;
}
QHeaderView::section {
    background-color: #F8FAFC;
    color: #475569;
    font-weight: 600;
    padding: 6px 8px;
    border: none;
    border-bottom: 1.5px solid #CBD5E1;
    border-right: 1px solid #EEF2F6;
}
QHeaderView::section:hover {
    background-color: #F1F5F9;
    color: #0F172A;
}

/* --- Inputs --- */
QLineEdit, QComboBox, QSpinBox, QDoubleSpinBox {
    background-color: #FFFFFF;
    border: 1px solid #CBD5E1;
    border-radius: 6px;
    padding: 5px 9px;
    min-height: 20px;
    color: #0F172A;
}
QLineEdit:focus, QComboBox:focus, QSpinBox:focus, QDoubleSpinBox:focus {
    border: 1.5px solid #2563EB;
}
QComboBox::drop-down {
    border: none;
    width: 22px;
}

/* --- Buttons --- */
QPushButton {
    background-color: #FFFFFF;
    color: #1E293B;
    border: 1px solid #CBD5E1;
    border-radius: 6px;
    padding: 6px 14px;
    font-weight: 500;
}
QPushButton:hover {
    background-color: #F8FAFC;
    border-color: #94A3B8;
}
QPushButton:pressed {
    background-color: #E2E8F0;
}
QPushButton#PrimaryButton {
    background-color: #2563EB;
    color: #FFFFFF;
    border: 1px solid #1D4ED8;
    font-weight: 600;
}
QPushButton#PrimaryButton:hover {
    background-color: #1D4ED8;
}
QPushButton#SuccessButton {
    background-color: #16A34A;
    color: #FFFFFF;
    border: 1px solid #15803D;
    font-weight: 600;
}
QPushButton#SuccessButton:hover {
    background-color: #15803D;
}

/* --- GroupBox & Splitters --- */
QGroupBox {
    background-color: #FFFFFF;
    border: 1px solid #E2E8F0;
    border-radius: 8px;
    margin-top: 12px;
    padding-top: 10px;
    font-weight: 600;
}
QGroupBox::title {
    subcontrol-origin: margin;
    left: 10px;
    padding: 0 5px;
    color: #334155;
}
QSplitter::handle {
    background-color: #E2E8F0;
}
QSplitter::handle:horizontal {
    width: 1px;
}
QSplitter::handle:vertical {
    height: 1px;
}

/* --- Status bar --- */
QStatusBar {
    background-color: #FFFFFF;
    border-top: 1px solid #E2E8F0;
    color: #475569;
}

/* --- Modern slim scrollbars --- */
QScrollBar:vertical {
    background: transparent;
    width: 10px;
    margin: 2px;
}
QScrollBar::handle:vertical {
    background: #CBD5E1;
    min-height: 28px;
    border-radius: 4px;
}
QScrollBar::handle:vertical:hover {
    background: #94A3B8;
}
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical {
    height: 0px;
}
QScrollBar:horizontal {
    background: transparent;
    height: 10px;
    margin: 2px;
}
QScrollBar::handle:horizontal {
    background: #CBD5E1;
    min-width: 28px;
    border-radius: 4px;
}
QScrollBar::handle:horizontal:hover {
    background: #94A3B8;
}
QScrollBar::add-line:horizontal, QScrollBar::sub-line:horizontal {
    width: 0px;
}
"""


def apply_macos_pubr_theme(app: QApplication) -> None:
    """Configure Fusion base + macOS light palette + clean typography + QSS."""
    app.setStyle("Fusion")

    font = QFont(ui_font_family())
    font.setPointSize(10 if sys.platform != "darwin" else 13)
    app.setFont(font)

    pal = QPalette()
    pal.setColor(QPalette.Window, QColor("#F4F6F9"))
    pal.setColor(QPalette.WindowText, QColor("#0F172A"))
    pal.setColor(QPalette.Base, QColor("#FFFFFF"))
    pal.setColor(QPalette.AlternateBase, QColor("#F9FBFD"))
    pal.setColor(QPalette.ToolTipBase, QColor("#0F172A"))
    pal.setColor(QPalette.ToolTipText, QColor("#FFFFFF"))
    pal.setColor(QPalette.Text, QColor("#0F172A"))
    pal.setColor(QPalette.Button, QColor("#FFFFFF"))
    pal.setColor(QPalette.ButtonText, QColor("#1E293B"))
    pal.setColor(QPalette.BrightText, QColor("#DC2626"))
    pal.setColor(QPalette.Highlight, QColor("#DBEAFE"))
    pal.setColor(QPalette.HighlightedText, QColor("#0F172A"))
    app.setPalette(pal)
    app.setStyleSheet(QSS)

    pg.setConfigOptions(antialias=True, background="#FFFFFF", foreground="#1E293B")


def style_pubr_plot(
    plt: pg.PlotItem,
    bottom_label: str = "",
    left_label: str = "",
    left_width: int = 56,
    show_x_grid: bool = True,
) -> None:
    """Apply R ggpubr::theme_pubr() styling to a PyQtGraph PlotItem.

    Clean L-shaped axes (left + bottom only, no top/right box), crisp dark-slate
    axis spines, outward ticks, sans-serif typography, and subtle optional grid.
    """
    plt.showAxis("top", False)
    plt.showAxis("right", False)
    plt.showGrid(x=show_x_grid, y=False, alpha=0.08)

    spine_pen = pg.mkPen("#1E293B", width=1.2)
    tick_pen = pg.mkPen("#334155", width=1.0)
    tick_font = plot_font(8.5)
    label_style = {"color": "#1E293B", "font-size": "9pt"}

    for side in ("left", "bottom"):
        ax = plt.getAxis(side)
        ax.setPen(spine_pen)
        ax.setTickPen(tick_pen)
        ax.setTextPen(pg.mkPen("#334155"))
        ax.setStyle(tickFont=tick_font, tickLength=-5, autoExpandTextSpace=True)

    if left_width:
        plt.getAxis("left").setWidth(left_width)
    if bottom_label:
        plt.setLabel("bottom", bottom_label, **label_style)
    if left_label:
        plt.setLabel("left", left_label, **label_style)
    plt.getViewBox().setBackgroundColor("#FFFFFF")
    plt.setContentsMargins(4, 4, 8, 2)
