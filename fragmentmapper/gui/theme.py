"""Minimal Apple-inspired neutral grey desktop theme and clean scientific plot styling."""
from __future__ import annotations

import os
import sys

import pyqtgraph as pg
from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import QColor, QFont, QFontDatabase, QPainter, QPalette, QPen
from PySide6.QtWidgets import QApplication, QProxyStyle, QStyle


def _arrow_url(fname: str) -> str:
    local = os.path.join(os.path.dirname(os.path.dirname(__file__)), "resources", fname)
    if os.path.exists(local):
        return local.replace("\\", "/")
    meipass = getattr(sys, "_MEIPASS", None)
    if meipass:
        bundled = os.path.join(meipass, "fragmentmapper", "resources", fname)
        if os.path.exists(bundled):
            return bundled.replace("\\", "/")
    return local.replace("\\", "/")


class CleanFusionStyle(QProxyStyle):
    """Fusion proxy style that paints crisp, Retina-sharp rounded checkboxes everywhere
    (QListWidget, QTableView, QTableWidget, QCheckBox) without dark transparent-backing artefacts."""

    def __init__(self):
        super().__init__("Fusion")

    def drawPrimitive(self, element, option, painter: QPainter, widget=None):
        if element == QStyle.PE_IndicatorCheckBox:
            r = QRectF(option.rect).adjusted(1.5, 1.5, -1.5, -1.5)
            side = min(r.width(), r.height())
            box = QRectF(
                r.center().x() - side / 2.0,
                r.center().y() - side / 2.0,
                side,
                side,
            )
            checked = bool(option.state & QStyle.State_On)
            partial = bool(option.state & QStyle.State_NoChange)
            enabled = bool(option.state & QStyle.State_Enabled)
            hovered = bool(option.state & QStyle.State_MouseOver)

            painter.save()
            painter.setRenderHint(QPainter.Antialiasing, True)
            if checked or partial:
                fill = QColor("#0066CC") if enabled else QColor("#A8C5E8")
                border = QColor("#0055B3") if enabled else QColor("#98B6D8")
                painter.setBrush(fill)
                painter.setPen(QPen(border, 1.0))
                painter.drawRoundedRect(box, 3.2, 3.2)

                pen = QPen(QColor("#FFFFFF"), max(1.6, side * 0.14))
                pen.setCapStyle(Qt.RoundCap)
                pen.setJoinStyle(Qt.RoundJoin)
                painter.setPen(pen)
                if partial:
                    y_mid = box.center().y()
                    painter.drawLine(
                        QPointF(box.left() + side * 0.25, y_mid),
                        QPointF(box.right() - side * 0.25, y_mid),
                    )
                else:
                    p1 = QPointF(box.left() + side * 0.23, box.top() + side * 0.52)
                    p2 = QPointF(box.left() + side * 0.43, box.top() + side * 0.73)
                    p3 = QPointF(box.left() + side * 0.78, box.top() + side * 0.29)
                    painter.drawLine(p1, p2)
                    painter.drawLine(p2, p3)
            else:
                fill = QColor("#FFFFFF") if enabled else QColor("#EFEFF4")
                border = QColor("#6E6E73") if (hovered and enabled) else (QColor("#AEAEB2") if enabled else QColor("#D1D1D6"))
                painter.setBrush(fill)
                painter.setPen(QPen(border, 1.15))
                painter.drawRoundedRect(box, 3.2, 3.2)
            painter.restore()
            return
        super().drawPrimitive(element, option, painter, widget)


def ui_font_family() -> str:
    """Select native system UI font across macOS, Windows, and Linux."""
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


def plot_font(size_pt: float = 8.5, bold: bool = False) -> QFont:
    f = QFont(ui_font_family())
    f.setPointSizeF(size_pt)
    f.setBold(bold)
    return f


QSS = """
/* --- Neutral macOS greyscale surfaces --- */
QMainWindow, QDialog {
    background-color: #ECECEE;
    color: #1D1D1F;
}

QWidget {
    color: #1D1D1F;
    selection-background-color: #D8E6F7;
    selection-color: #1D1D1F;
}

/* --- Menu bar & menus --- */
QMenuBar {
    background-color: #F5F5F7;
    border-bottom: 1px solid #D2D2D7;
    padding: 2px 6px;
}
QMenuBar::item {
    background: transparent;
    padding: 4px 9px;
    border-radius: 4px;
    color: #1D1D1F;
}
QMenuBar::item:selected {
    background-color: #E2E2E7;
}
QMenu {
    background-color: #FAFAFC;
    border: 1px solid #C7C7CC;
    border-radius: 6px;
    padding: 4px;
}
QMenu::item {
    padding: 5px 22px 5px 10px;
    border-radius: 4px;
    color: #1D1D1F;
}
QMenu::item:selected {
    background-color: #0066CC;
    color: #FFFFFF;
}
QMenu::separator {
    height: 1px;
    background: #E0E0E5;
    margin: 4px 6px;
}

/* --- Unified minimal toolbar --- */
QToolBar {
    background-color: #F5F5F7;
    border-bottom: 1px solid #D2D2D7;
    spacing: 4px;
    padding: 4px 10px;
}
QToolBar::separator {
    width: 1px;
    background-color: #D8D8DD;
    margin: 4px 6px;
}
QToolButton {
    background-color: transparent;
    border: 1px solid transparent;
    border-radius: 5px;
    padding: 4px 9px;
    font-weight: 500;
    color: #1D1D1F;
}
QToolButton:hover {
    background-color: #E5E5EA;
    border-color: #D2D2D7;
}
QToolButton:pressed, QToolButton:checked {
    background-color: #D8D8DE;
    border-color: #C7C7CC;
}
QToolButton:disabled {
    color: #AEAEB2;
}
QToolButton#AnalyzeToolBtn {
    background-color: #FFFFFF;
    color: #1D1D1F;
    border: 1px solid #B8C4B8;
    border-radius: 5px;
    padding: 4px 12px;
    font-weight: 600;
}
QToolButton#AnalyzeToolBtn:hover {
    background-color: #F0F6F1;
    border-color: #248A3D;
}

/* --- Left macOS Sidebar --- */
QWidget#SidebarPanel {
    background-color: #E4E4E9;
    border-right: 1px solid #CFCFD4;
}
QLabel#SidebarTitle {
    color: #6E6E73;
    font-size: 10.5px;
    font-weight: 600;
    letter-spacing: 0.5px;
    padding: 4px 4px 2px 4px;
}
QListWidget#SidebarList {
    background-color: #E4E4E9;
    border: none;
    outline: none;
    padding: 1px;
}
QListWidget#SidebarList::item {
    padding: 5px 8px;
    margin: 1px 0px;
    border-radius: 5px;
    color: #1D1D1F;
}
QListWidget#SidebarList::item:hover {
    background-color: #DADAE0;
}
QListWidget#SidebarList::item:selected {
    background-color: #CFCFD6;
    color: #1D1D1F;
    font-weight: 600;
}
QFrame#ArchiveCard, QFrame#SurfaceCard {
    background-color: #F5F5F7;
    border: 1px solid #D2D2D7;
    border-radius: 6px;
}

/* --- Segmented / Clean Tabs --- */
QTabWidget::pane {
    background-color: #FFFFFF;
    border: 1px solid #D2D2D7;
    border-radius: 6px;
    top: -1px;
}
QTabBar::tab {
    background-color: #E4E4E9;
    color: #515154;
    border: 1px solid #D2D2D7;
    border-bottom: none;
    padding: 5px 16px;
    margin-right: 3px;
    border-top-left-radius: 5px;
    border-top-right-radius: 5px;
    font-weight: 500;
}
QTabBar::tab:hover:!selected {
    background-color: #ECECF0;
    color: #1D1D1F;
}
QTabBar::tab:selected {
    background-color: #FFFFFF;
    color: #1D1D1F;
    font-weight: 600;
    border-bottom: 1px solid #FFFFFF;
}

/* --- Clean Data Tables --- */
QTableView, QTableWidget, QTreeWidget, QListWidget {
    background-color: #FFFFFF;
    alternate-background-color: #F8F8FA;
    border: 1px solid #D2D2D7;
    border-radius: 5px;
    gridline-color: #EBEBEF;
    outline: none;
    selection-background-color: #DCE7F7;
    selection-color: #1D1D1F;
}
QTableView::item, QTableWidget::item, QTreeWidget::item {
    padding: 2px 7px;
}
QTableView::item:selected, QTableWidget::item:selected, QTreeWidget::item:selected {
    background-color: #DCE7F7;
    color: #1D1D1F;
}
QHeaderView {
    background-color: #F2F2F5;
    border: none;
}
QHeaderView::section {
    background-color: #F2F2F5;
    color: #515154;
    font-weight: 600;
    padding: 5px 7px;
    border: none;
    border-bottom: 1px solid #D2D2D7;
    border-right: 1px solid #E5E5EA;
}
QHeaderView::section:hover {
    background-color: #E8E8ED;
    color: #1D1D1F;
}

/* --- Inputs --- */
QLineEdit, QPlainTextEdit, QTextEdit {
    background-color: #FFFFFF;
    border: 1px solid #C7C7CC;
    border-radius: 5px;
    padding: 4px 8px;
    min-height: 19px;
    color: #1D1D1F;
}
QComboBox {
    background-color: #FFFFFF;
    border: 1px solid #C7C7CC;
    border-radius: 5px;
    padding: 4px 24px 4px 8px;
    min-height: 19px;
    color: #1D1D1F;
}
QSpinBox, QDoubleSpinBox, QDateEdit {
    background-color: #FFFFFF;
    border: 1px solid #C7C7CC;
    border-radius: 5px;
    padding: 4px 22px 4px 7px;
    min-height: 19px;
    color: #1D1D1F;
}
QLineEdit:focus, QComboBox:focus, QSpinBox:focus, QDoubleSpinBox:focus, QDateEdit:focus {
    border: 1.5px solid #0066CC;
}
QComboBox::drop-down {
    subcontrol-origin: padding;
    subcontrol-position: top right;
    width: 20px;
    border-left: 1px solid #E5E5EA;
    border-top-right-radius: 5px;
    border-bottom-right-radius: 5px;
    background-color: #F7F7FA;
}
QComboBox::drop-down:hover {
    background-color: #EAEAEF;
}
QComboBox::down-arrow {
    image: url("__CHEV_DOWN__");
    width: 10px;
    height: 10px;
}
QComboBox::down-arrow:disabled {
    image: url("__CHEV_DOWN_DIS__");
}
QSpinBox::up-button, QDoubleSpinBox::up-button, QDateEdit::up-button {
    subcontrol-origin: border;
    subcontrol-position: top right;
    width: 19px;
    border-left: 1px solid #D8D8DD;
    border-bottom: 1px solid #E5E5EA;
    border-top-right-radius: 4px;
    background-color: #F5F5F7;
}
QSpinBox::up-button:hover, QDoubleSpinBox::up-button:hover, QDateEdit::up-button:hover {
    background-color: #E5E5EA;
}
QSpinBox::down-button, QDoubleSpinBox::down-button, QDateEdit::down-button {
    subcontrol-origin: border;
    subcontrol-position: bottom right;
    width: 19px;
    border-left: 1px solid #D8D8DD;
    border-top-right-radius: 0px;
    border-bottom-right-radius: 4px;
    background-color: #F5F5F7;
}
QSpinBox::down-button:hover, QDoubleSpinBox::down-button:hover, QDateEdit::down-button:hover {
    background-color: #E5E5EA;
}
QSpinBox::up-arrow, QDoubleSpinBox::up-arrow, QDateEdit::up-arrow {
    image: url("__CHEV_UP__");
    width: 9px;
    height: 9px;
}
QSpinBox::up-arrow:disabled, QDoubleSpinBox::up-arrow:disabled, QDateEdit::up-arrow:disabled {
    image: url("__CHEV_UP_DIS__");
}
QSpinBox::down-arrow, QDoubleSpinBox::down-arrow, QDateEdit::down-arrow {
    image: url("__CHEV_DOWN__");
    width: 9px;
    height: 9px;
}
QSpinBox::down-arrow:disabled, QDoubleSpinBox::down-arrow:disabled, QDateEdit::down-arrow:disabled {
    image: url("__CHEV_DOWN_DIS__");
}

/* --- Apple-style neutral & graphite buttons --- */
QPushButton {
    background-color: #FFFFFF;
    color: #1D1D1F;
    border: 1px solid #C7C7CC;
    border-radius: 5px;
    padding: 5px 12px;
    font-weight: 500;
}
QPushButton:hover {
    background-color: #F5F5F7;
    border-color: #AEAEB2;
}
QPushButton:pressed {
    background-color: #E5E5EA;
}
QPushButton:disabled {
    color: #AEAEB2;
    background-color: #F2F2F5;
    border-color: #DCDCE0;
}
QPushButton#PrimaryButton {
    background-color: #2C2C2E;
    color: #FFFFFF;
    border: 1px solid #1C1C1E;
    font-weight: 600;
}
QPushButton#PrimaryButton:hover {
    background-color: #3A3A3C;
}
QPushButton#PrimaryButton:pressed {
    background-color: #1C1C1E;
}

/* --- GroupBox & Splitters --- */
QGroupBox {
    background-color: #F9F9FB;
    border: 1px solid #D8D8DD;
    border-radius: 6px;
    margin-top: 10px;
    padding-top: 8px;
    font-weight: 600;
}
QGroupBox::title {
    subcontrol-origin: margin;
    left: 9px;
    padding: 0 4px;
    color: #515154;
}
QSplitter::handle {
    background-color: #D2D2D7;
}
QSplitter::handle:horizontal {
    width: 1px;
}
QSplitter::handle:vertical {
    height: 1px;
}

/* --- Status bar --- */
QStatusBar {
    background-color: #F5F5F7;
    border-top: 1px solid #D2D2D7;
    color: #515154;
    font-size: 11.5px;
}

/* --- Slim macOS scrollbars --- */
QScrollBar:vertical {
    background: transparent;
    width: 9px;
    margin: 2px;
}
QScrollBar::handle:vertical {
    background: #C7C7CC;
    min-height: 28px;
    border-radius: 4px;
}
QScrollBar::handle:vertical:hover {
    background: #8E8E93;
}
QScrollBar::add-line:vertical, QScrollBar::sub-line:vertical {
    height: 0px;
}
QScrollBar:horizontal {
    background: transparent;
    height: 9px;
    margin: 2px;
}
QScrollBar::handle:horizontal {
    background: #C7C7CC;
    min-width: 28px;
    border-radius: 4px;
}
QScrollBar::handle:horizontal:hover {
    background: #8E8E93;
}
QScrollBar::add-line:horizontal, QScrollBar::sub-line:horizontal {
    width: 0px;
}
"""


def apply_desktop_theme(app: QApplication) -> None:
    """Configure minimal neutral-grey macOS desktop palette and typography."""
    app.setStyle(CleanFusionStyle())

    font = QFont(ui_font_family())
    font.setPointSize(10 if sys.platform != "darwin" else 12)
    app.setFont(font)

    pal = QPalette()
    pal.setColor(QPalette.Window, QColor("#ECECEE"))
    pal.setColor(QPalette.WindowText, QColor("#1D1D1F"))
    pal.setColor(QPalette.Base, QColor("#FFFFFF"))
    pal.setColor(QPalette.AlternateBase, QColor("#F8F8FA"))
    pal.setColor(QPalette.ToolTipBase, QColor("#2C2C2E"))
    pal.setColor(QPalette.ToolTipText, QColor("#FFFFFF"))
    pal.setColor(QPalette.Text, QColor("#1D1D1F"))
    pal.setColor(QPalette.Button, QColor("#FFFFFF"))
    pal.setColor(QPalette.ButtonText, QColor("#1D1D1F"))
    pal.setColor(QPalette.BrightText, QColor("#C9342B"))
    pal.setColor(QPalette.Highlight, QColor("#DCE7F7"))
    pal.setColor(QPalette.HighlightedText, QColor("#1D1D1F"))
    app.setPalette(pal)
    qss = (
        QSS.replace("__CHEV_UP__", _arrow_url("chevron_up.png"))
        .replace("__CHEV_DOWN__", _arrow_url("chevron_down.png"))
        .replace("__CHEV_UP_DIS__", _arrow_url("chevron_up_disabled.png"))
        .replace("__CHEV_DOWN_DIS__", _arrow_url("chevron_down_disabled.png"))
    )
    app.setStyleSheet(qss)

    # Disable software antialiasing globally for snappy 60 FPS interactive trace zooming;
    # high-resolution exports enable antialiasing explicitly.
    pg.setConfigOptions(antialias=False, background="#FFFFFF", foreground="#1D1D1F")


# Backward-compatible alias
apply_macos_pubr_theme = apply_desktop_theme


def style_clean_plot(
    plt: pg.PlotItem,
    bottom_label: str = "",
    left_label: str = "",
    left_width: int = 54,
    show_x_grid: bool = False,
    show_y_grid: bool = False,
    font_pt: float = 8.5,
) -> None:
    """Apply clean L-shaped scientific axes (left + bottom only, crisp outward ticks)."""
    plt.showAxis("top", False)
    plt.showAxis("right", False)
    plt.showGrid(x=show_x_grid, y=show_y_grid, alpha=0.10)

    spine_pen = pg.mkPen("#2C2C2E", width=1.1)
    tick_pen = pg.mkPen("#515154", width=1.0)
    tick_font = plot_font(font_pt)
    label_style = {"color": "#1D1D1F", "font-size": f"{font_pt + 0.5:.1f}pt"}

    for side in ("left", "bottom"):
        ax = plt.getAxis(side)
        ax.setPen(spine_pen)
        ax.setTickPen(tick_pen)
        ax.setTextPen(pg.mkPen("#3A3A3C"))
        ax.setStyle(tickFont=tick_font, tickLength=-4, autoExpandTextSpace=True)

    if left_width:
        plt.getAxis("left").setWidth(left_width)
    plt.setLabel("bottom", bottom_label, **label_style) if bottom_label else plt.showLabel("bottom", False)
    plt.setLabel("left", left_label, **label_style) if left_label else plt.showLabel("left", False)
    plt.getViewBox().setBackgroundColor("#FFFFFF")
    plt.setContentsMargins(4, 3, 8, 2)


style_pubr_plot = style_clean_plot
