"""Custom PyQtGraph ViewBoxes supporting laboratory mouse ergonomics for Pan, Box-Zoom, and Wheel."""
from __future__ import annotations

import pyqtgraph as pg
from PySide6.QtCore import Qt
from PySide6.QtGui import QBrush, QColor, QPen


def _lab_wheel_zoom(vb: pg.ViewBox, ev, axis=None):
    """Smooth electropherogram wheel zoom:
      - Plain Wheel: zoom horizontally (X-axis bp/scan) around the cursor, keeping Y baseline intact.
      - Shift + Wheel: scale Y-axis (RFU height) while keeping baseline anchored near 0.
    """
    delta = ev.delta()
    if delta == 0:
        ev.ignore()
        return
    factor = 1.0014 ** (-delta)
    mods = ev.modifiers()

    if axis == 1 or (mods & Qt.ShiftModifier):
        # Vertical RFU scale with baseline anchored near 0
        _, (y0, y1) = vb.viewRange()
        top = max(20.0, y1 * factor)
        vb.setYRange(-0.04 * top, top, padding=0.0)
        ev.accept()
        return

    # Horizontal X-axis zoom around cursor position
    (x0, x1), _ = vb.viewRange()
    center = vb.mapSceneToView(ev.scenePos()).x()
    new_x0 = center - (center - x0) * factor
    new_x1 = center + (x1 - center) * factor
    if new_x1 - new_x0 > 0.25:
        vb.setXRange(new_x0, new_x1, padding=0.0)
    ev.accept()


class SmartPlotViewBox(pg.ViewBox):
    """ViewBox for Samples Plot (default RectMode box-zoom):
      - Plain Left-Drag or Shift + Left-Drag: draw Zoom Box and zoom in on release.
      - Alt + Left-Drag or Middle-Drag: smooth Pan left/right/up/down while zoomed in.
      - Wheel: zoom X-axis around cursor; Shift + Wheel: scale Y-axis RFU height.
    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.rbScaleBox.setPen(QPen(QColor(0, 102, 204, 220), 1.3, Qt.DashLine))
        self.rbScaleBox.setBrush(QBrush(QColor(0, 102, 204, 42)))

    def wheelEvent(self, ev, axis=None):
        _lab_wheel_zoom(self, ev, axis=axis)

    def mouseDragEvent(self, ev, axis=None):
        mods = ev.modifiers()
        btn = ev.button()

        if btn == Qt.MiddleButton or (btn == Qt.LeftButton and (mods & Qt.AltModifier)):
            orig = self.state["mouseMode"]
            if orig != pg.ViewBox.PanMode:
                self.state["mouseMode"] = pg.ViewBox.PanMode
                try:
                    super().mouseDragEvent(ev, axis=axis)
                finally:
                    self.state["mouseMode"] = orig
                return

        if btn == Qt.LeftButton and (mods & Qt.ShiftModifier):
            orig = self.state["mouseMode"]
            if orig != pg.ViewBox.RectMode:
                self.state["mouseMode"] = pg.ViewBox.RectMode
                try:
                    super().mouseDragEvent(ev, axis=axis)
                finally:
                    self.state["mouseMode"] = orig
                return

        super().mouseDragEvent(ev, axis=axis)


class SizeMatchViewBox(pg.ViewBox):
    """ViewBox for Size Match Editor:
      - Shift + Left-Drag OR Alt + Left-Drag: draw visible Zoom Box ('Kasten-Selection')
        and zoom into that window on release.
      - Plain Left-Drag or Middle-Drag: smooth pan across the trace.
      - Wheel: zoom X-axis scans around cursor; Shift + Wheel: scale Y-axis RFU height.
    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.setMouseMode(pg.ViewBox.PanMode)
        self.rbScaleBox.setPen(QPen(QColor(0, 102, 204, 230), 1.4, Qt.DashLine))
        self.rbScaleBox.setBrush(QBrush(QColor(0, 102, 204, 48)))

    def wheelEvent(self, ev, axis=None):
        _lab_wheel_zoom(self, ev, axis=axis)

    def mouseDragEvent(self, ev, axis=None):
        mods = ev.modifiers()
        btn = ev.button()

        if btn == Qt.LeftButton and (mods & (Qt.ShiftModifier | Qt.AltModifier)):
            orig = self.state["mouseMode"]
            self.state["mouseMode"] = pg.ViewBox.RectMode
            try:
                super().mouseDragEvent(ev, axis=axis)
            finally:
                self.state["mouseMode"] = orig
            return

        super().mouseDragEvent(ev, axis=axis)
