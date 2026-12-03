"""Shared GUI helpers: Retina/HiDPI vector icons, semantic badges, worker thread."""
from __future__ import annotations

import os
import traceback

from PySide6.QtCore import QPointF, QRectF, Qt, QThread, Signal
from PySide6.QtGui import QColor, QIcon, QPainter, QPainterPath, QPen, QPixmap, QPolygonF

from ..core.panels import DYE_COLOURS, DYE_HEX

RES_DIR = os.path.join(os.path.dirname(os.path.dirname(__file__)), "resources")
STATUS_COLOURS = {
    "pass": "#16A34A",
    "check": "#D97706",
    "low": "#DC2626",
    "new": "#94A3B8",
}


def dye_qcolor(i_or_name) -> QColor:
    name = (
        DYE_COLOURS[i_or_name]
        if isinstance(i_or_name, int) and i_or_name < len(DYE_COLOURS)
        else i_or_name
    )
    return QColor(DYE_HEX.get(str(name), "#475569"))


def app_icon() -> QIcon:
    p = os.path.join(RES_DIR, "icon.png")
    return QIcon(p) if os.path.exists(p) else QIcon(_draw(lambda q, s: _peaks(q, s)))


def app_pixmap(size: int = 96) -> QPixmap:
    p = os.path.join(RES_DIR, "icon.png")
    if os.path.exists(p):
        pm = QPixmap(p)
        return pm.scaled(size * 2, size * 2, Qt.KeepAspectRatio, Qt.SmoothTransformation)
    return _draw(lambda q, s: _peaks(q, s), size)


def _draw(fn, size: int = 24) -> QPixmap:
    scale = 2
    pm = QPixmap(size * scale, size * scale)
    pm.setDevicePixelRatio(scale)
    pm.fill(Qt.transparent)
    q = QPainter(pm)
    q.setRenderHint(QPainter.Antialiasing)
    fn(q, float(size))
    q.end()
    return pm


def _peaks(q: QPainter, s: float):
    for colour, x0, h in (("#1D6FE8", 0.24, 0.56), ("#16A34A", 0.50, 0.76), ("#DC2626", 0.76, 0.46)):
        path = QPainterPath()
        path.moveTo(s * (x0 - 0.17), s * 0.86)
        path.cubicTo(
            s * (x0 - 0.06), s * 0.86,
            s * (x0 - 0.05), s * (0.86 - h),
            s * x0, s * (0.86 - h),
        )
        path.cubicTo(
            s * (x0 + 0.05), s * (0.86 - h),
            s * (x0 + 0.06), s * 0.86,
            s * (x0 + 0.17), s * 0.86,
        )
        pen = QPen(QColor(colour), max(1.8, s / 12.0))
        pen.setCapStyle(Qt.RoundCap)
        q.setPen(pen)
        q.drawPath(path)


def icon(kind: str) -> QIcon:
    def play(q: QPainter, s: float):
        q.setBrush(QColor("#FFFFFF"))
        q.setPen(Qt.NoPen)
        q.drawPolygon(
            QPolygonF([QPointF(s * 0.28, s * 0.18), QPointF(s * 0.84, s * 0.50), QPointF(s * 0.28, s * 0.82)])
        )

    def play_green(q: QPainter, s: float):
        q.setBrush(QColor("#16A34A"))
        q.setPen(Qt.NoPen)
        q.drawPolygon(
            QPolygonF([QPointF(s * 0.24, s * 0.16), QPointF(s * 0.84, s * 0.50), QPointF(s * 0.24, s * 0.84)])
        )

    def plus(q: QPainter, s: float):
        pen = QPen(QColor("#2563EB"), s / 9.0)
        pen.setCapStyle(Qt.RoundCap)
        q.setPen(pen)
        q.drawLine(QPointF(s * 0.5, s * 0.2), QPointF(s * 0.5, s * 0.8))
        q.drawLine(QPointF(s * 0.2, s * 0.5), QPointF(s * 0.8, s * 0.5))

    def ruler(q: QPainter, s: float):
        q.setBrush(QColor("#FFF7ED"))
        pen = QPen(QColor("#EA580C"), s / 14.0)
        q.setPen(pen)
        q.drawRoundedRect(QRectF(s * 0.10, s * 0.32, s * 0.80, s * 0.36), 3.0, 3.0)
        for i in range(1, 7):
            x = s * (0.10 + 0.115 * i)
            q.drawLine(QPointF(x, s * 0.32), QPointF(x, s * (0.46 if i % 2 else 0.54)))

    def bins(q: QPainter, s: float):
        q.setPen(Qt.NoPen)
        q.setBrush(QColor("#2563EB"))
        q.drawRoundedRect(QRectF(s * 0.08, s * 0.12, s * 0.84, s * 0.14), 2.0, 2.0)
        q.setBrush(QColor("#94A3B8"))
        for i in range(4):
            q.drawRoundedRect(QRectF(s * (0.11 + 0.21 * i), s * 0.33, s * 0.13, s * 0.53), 2.0, 2.0)

    def export_ic(q: QPainter, s: float):
        pen = QPen(QColor("#334155"), s / 11.0)
        pen.setCapStyle(Qt.RoundCap)
        pen.setJoinStyle(Qt.RoundJoin)
        q.setPen(pen)
        q.drawLine(QPointF(s * 0.50, s * 0.16), QPointF(s * 0.50, s * 0.64))
        q.drawLine(QPointF(s * 0.32, s * 0.46), QPointF(s * 0.50, s * 0.64))
        q.drawLine(QPointF(s * 0.68, s * 0.46), QPointF(s * 0.50, s * 0.64))
        q.drawLine(QPointF(s * 0.20, s * 0.82), QPointF(s * 0.80, s * 0.82))

    def search(q: QPainter, s: float):
        pen = QPen(QColor("#475569"), s / 11.0)
        pen.setCapStyle(Qt.RoundCap)
        q.setPen(pen)
        q.drawEllipse(QRectF(s * 0.16, s * 0.16, s * 0.46, s * 0.46))
        q.drawLine(QPointF(s * 0.56, s * 0.56), QPointF(s * 0.84, s * 0.84))

    fns = {
        "analyse": play_green,
        "analyse_white": play,
        "add": plus,
        "sizematch": ruler,
        "panels": bins,
        "plot": _peaks,
        "export": export_ic,
        "search": search,
    }
    return QIcon(_draw(fns.get(kind, _peaks), 22))


def status_icon(status: str) -> QIcon:
    st = status if status in STATUS_COLOURS else ("low" if str(status).startswith("error") else "new")

    def f(q: QPainter, s: float):
        col = QColor(STATUS_COLOURS[st])
        if st == "pass":
            q.setPen(Qt.NoPen)
            q.setBrush(col)
            q.drawRoundedRect(QRectF(s * 0.14, s * 0.14, s * 0.72, s * 0.72), 3.5, 3.5)
            pen = QPen(QColor("#FFFFFF"), 1.7)
            pen.setCapStyle(Qt.RoundCap)
            pen.setJoinStyle(Qt.RoundJoin)
            q.setPen(pen)
            q.drawLine(QPointF(s * 0.30, s * 0.52), QPointF(s * 0.45, s * 0.66))
            q.drawLine(QPointF(s * 0.45, s * 0.66), QPointF(s * 0.71, s * 0.35))
        elif st == "check":
            q.setPen(Qt.NoPen)
            q.setBrush(col)
            q.drawPolygon(
                QPolygonF([QPointF(s * 0.50, s * 0.12), QPointF(s * 0.88, s * 0.84), QPointF(s * 0.12, s * 0.84)])
            )
            pen = QPen(QColor("#FFFFFF"), 1.6)
            pen.setCapStyle(Qt.RoundCap)
            q.setPen(pen)
            q.drawLine(QPointF(s * 0.50, s * 0.38), QPointF(s * 0.50, s * 0.60))
            q.drawPoint(QPointF(s * 0.50, s * 0.73))
        elif st == "low":
            q.setPen(Qt.NoPen)
            q.setBrush(col)
            q.drawEllipse(QRectF(s * 0.14, s * 0.14, s * 0.72, s * 0.72))
            pen = QPen(QColor("#FFFFFF"), 1.6)
            pen.setCapStyle(Qt.RoundCap)
            q.setPen(pen)
            q.drawLine(QPointF(s * 0.35, s * 0.35), QPointF(s * 0.65, s * 0.65))
            q.drawLine(QPointF(s * 0.65, s * 0.35), QPointF(s * 0.35, s * 0.65))
        else:
            q.setBrush(Qt.NoBrush)
            q.setPen(QPen(col, 1.7))
            q.drawEllipse(QRectF(s * 0.22, s * 0.22, s * 0.56, s * 0.56))

    return QIcon(_draw(f, 16))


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
