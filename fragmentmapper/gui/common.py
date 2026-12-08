"""Shared GUI helpers: crisp monochrome SF-style icons, understated status dots, worker thread."""
from __future__ import annotations

import os
import sys
import traceback

from PySide6.QtCore import QPointF, QRectF, Qt, QThread, Signal
from PySide6.QtGui import QColor, QIcon, QPainter, QPainterPath, QPen, QPixmap, QPolygonF

from ..core.panels import DYE_COLOURS, DYE_HEX
from .theme import icon_stroke_color, theme_dye_hex


def _resources_dir() -> str:
    local = os.path.join(os.path.dirname(os.path.dirname(__file__)), "resources")
    if os.path.exists(os.path.join(local, "icon.png")):
        return local
    meipass = getattr(sys, "_MEIPASS", None)
    if meipass:
        bundled = os.path.join(meipass, "fragmentmapper", "resources")
        if os.path.exists(bundled):
            return bundled
    return local


RES_DIR = _resources_dir()
STATUS_COLOURS = {
    "pass": "#248A3D",
    "check": "#C98A00",
    "low": "#C9342B",
    "new": "#AEAEB2",
}
ICON_STROKE = "#3A3A3C"


def dye_qcolor(i_or_name) -> QColor:
    return QColor(theme_dye_hex(i_or_name))


def app_icon() -> QIcon:
    p = os.path.join(RES_DIR, "icon.png")
    return QIcon(p) if os.path.exists(p) else QIcon(_draw(lambda q, s: _peaks(q, s)))


def app_pixmap(size: int = 96) -> QPixmap:
    p = os.path.join(RES_DIR, "icon.png")
    if os.path.exists(p):
        pm = QPixmap(p)
        return pm.scaled(size * 2, size * 2, Qt.KeepAspectRatio, Qt.SmoothTransformation)
    return _draw(lambda q, s: _peaks(q, s), size)


def _draw(fn, size: int = 20) -> QPixmap:
    scale = 2
    pm = QPixmap(size * scale, size * scale)
    pm.setDevicePixelRatio(scale)
    pm.fill(Qt.transparent)
    q = QPainter(pm)
    q.setRenderHint(QPainter.Antialiasing)
    fn(q, float(size))
    q.end()
    return pm


def _pen(colour: str = "", width: float = 1.45) -> QPen:
    pen = QPen(QColor(colour or icon_stroke_color()), width)
    pen.setCapStyle(Qt.RoundCap)
    pen.setJoinStyle(Qt.RoundJoin)
    return pen


def _peaks(q: QPainter, s: float):
    path = QPainterPath()
    path.moveTo(s * 0.10, s * 0.82)
    path.lineTo(s * 0.22, s * 0.82)
    path.cubicTo(s * 0.27, s * 0.82, s * 0.28, s * 0.34, s * 0.33, s * 0.34)
    path.cubicTo(s * 0.38, s * 0.34, s * 0.39, s * 0.82, s * 0.44, s * 0.82)
    path.cubicTo(s * 0.49, s * 0.82, s * 0.51, s * 0.16, s * 0.56, s * 0.16)
    path.cubicTo(s * 0.61, s * 0.16, s * 0.63, s * 0.82, s * 0.68, s * 0.82)
    path.cubicTo(s * 0.72, s * 0.82, s * 0.74, s * 0.48, s * 0.78, s * 0.48)
    path.cubicTo(s * 0.82, s * 0.48, s * 0.84, s * 0.82, s * 0.90, s * 0.82)
    q.setPen(_pen("", 1.45))
    q.drawPath(path)


def icon(kind: str) -> QIcon:
    stroke = icon_stroke_color()

    def play_green(q: QPainter, s: float):
        q.setBrush(QColor("#248A3D"))
        q.setPen(Qt.NoPen)
        q.drawPolygon(
            QPolygonF([QPointF(s * 0.26, s * 0.18), QPointF(s * 0.82, s * 0.50), QPointF(s * 0.26, s * 0.82)])
        )

    def plus(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.55))
        q.drawLine(QPointF(s * 0.50, s * 0.20), QPointF(s * 0.50, s * 0.80))
        q.drawLine(QPointF(s * 0.20, s * 0.50), QPointF(s * 0.80, s * 0.50))

    def ruler(q: QPainter, s: float):
        q.setBrush(Qt.NoBrush)
        q.setPen(_pen(stroke, 1.35))
        q.drawRoundedRect(QRectF(s * 0.10, s * 0.30, s * 0.80, s * 0.40), 2.5, 2.5)
        for i in range(1, 6):
            x = s * (0.10 + 0.133 * i)
            q.drawLine(QPointF(x, s * 0.30), QPointF(x, s * (0.45 if i % 2 else 0.54)))

    def bins(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.3))
        q.setBrush(Qt.NoBrush)
        q.drawLine(QPointF(s * 0.12, s * 0.20), QPointF(s * 0.88, s * 0.20))
        for i in range(3):
            q.drawRoundedRect(QRectF(s * (0.14 + 0.27 * i), s * 0.34, s * 0.18, s * 0.50), 1.5, 1.5)

    def export_ic(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.4))
        q.setBrush(Qt.NoBrush)
        q.drawRoundedRect(QRectF(s * 0.18, s * 0.42, s * 0.64, s * 0.42), 2.5, 2.5)
        q.drawLine(QPointF(s * 0.50, s * 0.62), QPointF(s * 0.50, s * 0.15))
        q.drawLine(QPointF(s * 0.34, s * 0.30), QPointF(s * 0.50, s * 0.15))
        q.drawLine(QPointF(s * 0.66, s * 0.30), QPointF(s * 0.50, s * 0.15))

    def doc_ic(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.35))
        q.setBrush(Qt.NoBrush)
        q.drawRoundedRect(QRectF(s * 0.20, s * 0.12, s * 0.60, s * 0.76), 2.5, 2.5)
        for y in (0.34, 0.50, 0.66):
            q.drawLine(QPointF(s * 0.32, s * y), QPointF(s * 0.68, s * y))

    def search(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.45))
        q.setBrush(Qt.NoBrush)
        q.drawEllipse(QRectF(s * 0.16, s * 0.16, s * 0.46, s * 0.46))
        q.drawLine(QPointF(s * 0.56, s * 0.56), QPointF(s * 0.84, s * 0.84))

    def zoom_region(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.35))
        q.setBrush(Qt.NoBrush)
        q.drawLine(QPointF(s * 0.16, s * 0.22), QPointF(s * 0.16, s * 0.78))
        q.drawLine(QPointF(s * 0.84, s * 0.22), QPointF(s * 0.84, s * 0.78))
        q.drawLine(QPointF(s * 0.24, s * 0.50), QPointF(s * 0.76, s * 0.50))
        q.drawLine(QPointF(s * 0.36, s * 0.38), QPointF(s * 0.24, s * 0.50))
        q.drawLine(QPointF(s * 0.36, s * 0.62), QPointF(s * 0.24, s * 0.50))
        q.drawLine(QPointF(s * 0.64, s * 0.38), QPointF(s * 0.76, s * 0.50))
        q.drawLine(QPointF(s * 0.64, s * 0.62), QPointF(s * 0.76, s * 0.50))

    def nav_back(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.6))
        q.drawLine(QPointF(s * 0.62, s * 0.22), QPointF(s * 0.34, s * 0.50))
        q.drawLine(QPointF(s * 0.34, s * 0.50), QPointF(s * 0.62, s * 0.78))

    def nav_fwd(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.6))
        q.drawLine(QPointF(s * 0.38, s * 0.22), QPointF(s * 0.66, s * 0.50))
        q.drawLine(QPointF(s * 0.66, s * 0.50), QPointF(s * 0.38, s * 0.78))

    def folder_ic(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.35))
        q.setBrush(Qt.NoBrush)
        path = QPainterPath()
        path.moveTo(s * 0.12, s * 0.26)
        path.lineTo(s * 0.40, s * 0.26)
        path.lineTo(s * 0.48, s * 0.35)
        path.lineTo(s * 0.88, s * 0.35)
        path.lineTo(s * 0.88, s * 0.78)
        path.lineTo(s * 0.12, s * 0.78)
        path.closeSubpath()
        q.drawPath(path)

    def folder_add_ic(q: QPainter, s: float):
        folder_ic(q, s)
        q.setPen(_pen(stroke, 1.35))
        q.drawLine(QPointF(s * 0.50, s * 0.46), QPointF(s * 0.50, s * 0.68))
        q.drawLine(QPointF(s * 0.39, s * 0.57), QPointF(s * 0.61, s * 0.57))

    def arrow_up_ic(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.55))
        q.drawLine(QPointF(s * 0.24, s * 0.62), QPointF(s * 0.50, s * 0.34))
        q.drawLine(QPointF(s * 0.50, s * 0.34), QPointF(s * 0.76, s * 0.62))

    def arrow_down_ic(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.55))
        q.drawLine(QPointF(s * 0.24, s * 0.38), QPointF(s * 0.50, s * 0.66))
        q.drawLine(QPointF(s * 0.50, s * 0.66), QPointF(s * 0.76, s * 0.38))

    def trash_ic(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.35))
        q.setBrush(Qt.NoBrush)
        q.drawLine(QPointF(s * 0.18, s * 0.28), QPointF(s * 0.82, s * 0.28))
        q.drawLine(QPointF(s * 0.38, s * 0.28), QPointF(s * 0.41, s * 0.18))
        q.drawLine(QPointF(s * 0.41, s * 0.18), QPointF(s * 0.59, s * 0.18))
        q.drawLine(QPointF(s * 0.59, s * 0.18), QPointF(s * 0.62, s * 0.28))
        q.drawRoundedRect(QRectF(s * 0.25, s * 0.28, s * 0.50, s * 0.54), 1.8, 1.8)
        q.drawLine(QPointF(s * 0.42, s * 0.41), QPointF(s * 0.42, s * 0.70))
        q.drawLine(QPointF(s * 0.58, s * 0.41), QPointF(s * 0.58, s * 0.70))

    def undo_ic(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.45))
        q.setBrush(Qt.NoBrush)
        q.drawLine(QPointF(s * 0.22, s * 0.42), QPointF(s * 0.38, s * 0.26))
        q.drawLine(QPointF(s * 0.22, s * 0.42), QPointF(s * 0.38, s * 0.58))
        path = QPainterPath()
        path.moveTo(s * 0.24, s * 0.42)
        path.lineTo(s * 0.62, s * 0.42)
        path.cubicTo(s * 0.82, s * 0.42, s * 0.82, s * 0.74, s * 0.60, s * 0.74)
        path.lineTo(s * 0.38, s * 0.74)
        q.drawPath(path)

    def redo_ic(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.45))
        q.setBrush(Qt.NoBrush)
        q.drawLine(QPointF(s * 0.78, s * 0.42), QPointF(s * 0.62, s * 0.26))
        q.drawLine(QPointF(s * 0.78, s * 0.42), QPointF(s * 0.62, s * 0.58))
        path = QPainterPath()
        path.moveTo(s * 0.76, s * 0.42)
        path.lineTo(s * 0.38, s * 0.42)
        path.cubicTo(s * 0.18, s * 0.42, s * 0.18, s * 0.74, s * 0.40, s * 0.74)
        path.lineTo(s * 0.62, s * 0.74)
        q.drawPath(path)

    def server_ic(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.3))
        q.setBrush(Qt.NoBrush)
        q.drawRoundedRect(QRectF(s * 0.14, s * 0.18, s * 0.72, s * 0.26), 2.0, 2.0)
        q.drawRoundedRect(QRectF(s * 0.14, s * 0.54, s * 0.72, s * 0.26), 2.0, 2.0)
        q.drawPoint(QPointF(s * 0.28, s * 0.31))
        q.drawPoint(QPointF(s * 0.28, s * 0.67))
        q.drawLine(QPointF(s * 0.56, s * 0.31), QPointF(s * 0.74, s * 0.31))
        q.drawLine(QPointF(s * 0.56, s * 0.67), QPointF(s * 0.74, s * 0.67))

    def offline_ic(q: QPainter, s: float):
        q.setPen(_pen("#E59400", 1.5))
        q.setBrush(Qt.NoBrush)
        path = QPainterPath()
        path.moveTo(s * 0.50, s * 0.16)
        path.lineTo(s * 0.86, s * 0.82)
        path.lineTo(s * 0.14, s * 0.82)
        path.closeSubpath()
        q.drawPath(path)
        q.drawLine(QPointF(s * 0.50, s * 0.40), QPointF(s * 0.50, s * 0.60))
        q.drawPoint(QPointF(s * 0.50, s * 0.71))

    def inspector_ic(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.35))
        q.setBrush(Qt.NoBrush)
        q.drawRoundedRect(QRectF(s * 0.12, s * 0.16, s * 0.76, s * 0.68), 2.5, 2.5)
        path = QPainterPath()
        path.moveTo(s * 0.22, s * 0.56)
        path.lineTo(s * 0.34, s * 0.56)
        path.lineTo(s * 0.43, s * 0.32)
        path.lineTo(s * 0.54, s * 0.68)
        path.lineTo(s * 0.64, s * 0.46)
        path.lineTo(s * 0.78, s * 0.46)
        q.drawPath(path)

    def popout_ic(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.35))
        q.setBrush(Qt.NoBrush)
        q.drawRoundedRect(QRectF(s * 0.16, s * 0.32, s * 0.52, s * 0.52), 2.0, 2.0)
        q.drawLine(QPointF(s * 0.46, s * 0.54), QPointF(s * 0.84, s * 0.16))
        q.drawLine(QPointF(s * 0.58, s * 0.16), QPointF(s * 0.84, s * 0.16))
        q.drawLine(QPointF(s * 0.84, s * 0.16), QPointF(s * 0.84, s * 0.42))

    def dock_ic(q: QPainter, s: float):
        q.setPen(_pen(stroke, 1.35))
        q.setBrush(Qt.NoBrush)
        q.drawRoundedRect(QRectF(s * 0.16, s * 0.16, s * 0.68, s * 0.68), 2.0, 2.0)
        q.drawLine(QPointF(s * 0.16, s * 0.38), QPointF(s * 0.84, s * 0.38))
        q.drawLine(QPointF(s * 0.46, s * 0.16), QPointF(s * 0.46, s * 0.38))

    fns = {
        "analyse": play_green,
        "analyse_white": play_green,
        "add": plus,
        "sizematch": ruler,
        "panels": bins,
        "plot": _peaks,
        "export": export_ic,
        "report": doc_ic,
        "search": search,
        "region": zoom_region,
        "back": nav_back,
        "forward": nav_fwd,
        "folder": folder_ic,
        "folder_add": folder_add_ic,
        "up": arrow_up_ic,
        "down": arrow_down_ic,
        "trash": trash_ic,
        "undo": undo_ic,
        "redo": redo_ic,
        "server": server_ic,
        "offline": offline_ic,
        "inspector": inspector_ic,
        "popout": popout_ic,
        "dock": dock_ic,
    }
    return QIcon(_draw(fns.get(kind, _peaks), 18))


def status_icon(status: str) -> QIcon:
    """Minimal macOS-style semantic status indicator dot."""
    st = status if status in STATUS_COLOURS else ("low" if str(status).startswith("error") else "new")

    def f(q: QPainter, s: float):
        col = QColor(STATUS_COLOURS[st])
        if st == "new":
            q.setBrush(Qt.NoBrush)
            q.setPen(QPen(col, 1.4))
            q.drawEllipse(QRectF(s * 0.26, s * 0.26, s * 0.48, s * 0.48))
        else:
            q.setPen(Qt.NoPen)
            q.setBrush(col)
            q.drawEllipse(QRectF(s * 0.24, s * 0.24, s * 0.52, s * 0.52))

    return QIcon(_draw(f, 14))


class Worker(QThread):
    """Runs fn(progress_callback) in a background thread. progress(i, n, text)."""

    progress = Signal(int, int, str)
    done = Signal(object)
    failed = Signal(str)

    def __init__(self, fn, parent=None):
        super().__init__(parent)
        self.fn = fn
        self._cancel = False

    def cancel(self):
        self._cancel = True

    def run(self):
        try:
            res = self.fn(self._cb)
            self.done.emit(res)
        except Exception:
            self.failed.emit(traceback.format_exc())

    def _cb(self, i, n, text=""):
        self.progress.emit(i, n, os.path.basename(str(text)))
        return not self._cancel
