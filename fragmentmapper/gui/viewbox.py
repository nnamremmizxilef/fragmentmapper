"""Custom PyQtGraph ViewBoxes supporting laboratory mouse ergonomics for Pan, Box-Zoom, and Wheel."""
from __future__ import annotations

from typing import Optional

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
        _, (y0, y1) = vb.viewRange()
        top = max(20.0, y1 * factor)
        vb.setYRange(-0.04 * top, top, padding=0.0)
        ev.accept()
        return

    (x0, x1), _ = vb.viewRange()
    center = vb.mapSceneToView(ev.scenePos()).x()
    new_x0 = center - (center - x0) * factor
    new_x1 = center + (x1 - center) * factor
    if new_x1 - new_x0 > 0.25:
        vb.setXRange(new_x0, new_x1, padding=0.0)
    ev.accept()


def _style_zoom_box(vb: pg.ViewBox):
    box = vb.rbScaleBox
    box.setPen(QPen(QColor(0, 102, 204, 225), 1.35, Qt.DashLine))
    box.setBrush(QBrush(QColor(0, 102, 204, 44)))


class SmartPlotViewBox(pg.ViewBox):
    """ViewBox for Samples Plot:
      - Zoom Box mode (default): Left-Drag draws a blue zoom rectangle and zooms on release.
      - Pan mode (or Alt+Left-Drag / Middle-Drag in any mode): pans smoothly horizontally along X
        without drifting the Y baseline off-screen.
      - Shift + Left-Drag in Pan mode: temporarily draws a zoom box.
      - Wheel: zoom X-axis around cursor; Shift + Wheel: scale Y-axis RFU height.
    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self._drag_action: Optional[str] = None
        _style_zoom_box(self)

    def wheelEvent(self, ev, axis=None):
        _lab_wheel_zoom(self, ev, axis=axis)

    def mouseDragEvent(self, ev, axis=None):
        btn = ev.button()
        mods = ev.modifiers()

        # Lock the drag action on drag start so releasing Alt/Shift before mouse release never misfires
        if ev.isStart():
            if btn == Qt.MiddleButton or (btn == Qt.LeftButton and (mods & Qt.AltModifier)):
                self._drag_action = "pan_x"
            elif btn == Qt.LeftButton and (mods & Qt.ShiftModifier):
                self._drag_action = "box"
            elif btn == Qt.LeftButton:
                self._drag_action = "pan_x" if self.state["mouseMode"] == pg.ViewBox.PanMode else "box"
            else:
                self._drag_action = None

        action = self._drag_action
        if ev.isFinish():
            self._drag_action = None

        if action == "pan_x" and axis is None:
            orig = self.state["mouseMode"]
            self.state["mouseMode"] = pg.ViewBox.PanMode
            try:
                # axis=0 pans cleanly horizontally without floating the Y baseline off-screen
                super().mouseDragEvent(ev, axis=0)
            finally:
                self.state["mouseMode"] = orig
            return

        if action == "box" and axis is None:
            _style_zoom_box(self)
            orig = self.state["mouseMode"]
            self.state["mouseMode"] = pg.ViewBox.RectMode
            try:
                super().mouseDragEvent(ev, axis=None)
            finally:
                self.state["mouseMode"] = orig
            return

        super().mouseDragEvent(ev, axis=axis)


class SizeMatchViewBox(pg.ViewBox):
    """ViewBox for Size Match Editor:
      - Shift + Left-Drag OR Alt + Left-Drag: draw visible blue zoom box and zoom in on release.
      - Plain Left-Drag or Middle-Drag: smooth horizontal pan across the trace.
      - Wheel: zoom X-axis scans around cursor; Shift + Wheel: scale Y-axis RFU height.
    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.setMouseMode(pg.ViewBox.PanMode)
        self._drag_action: Optional[str] = None
        _style_zoom_box(self)

    def wheelEvent(self, ev, axis=None):
        _lab_wheel_zoom(self, ev, axis=axis)

    def mouseDragEvent(self, ev, axis=None):
        btn = ev.button()
        mods = ev.modifiers()

        if ev.isStart():
            if btn == Qt.LeftButton and (mods & (Qt.ShiftModifier | Qt.AltModifier)):
                self._drag_action = "box"
            elif btn in (Qt.LeftButton, Qt.MiddleButton):
                self._drag_action = "pan_x"
            else:
                self._drag_action = None

        action = self._drag_action
        if ev.isFinish():
            self._drag_action = None

        if action == "box" and axis is None:
            _style_zoom_box(self)
            orig = self.state["mouseMode"]
            self.state["mouseMode"] = pg.ViewBox.RectMode
            try:
                super().mouseDragEvent(ev, axis=None)
            finally:
                self.state["mouseMode"] = orig
            return

        if action == "pan_x" and axis is None:
            orig = self.state["mouseMode"]
            self.state["mouseMode"] = pg.ViewBox.PanMode
            try:
                super().mouseDragEvent(ev, axis=0)
            finally:
                self.state["mouseMode"] = orig
            return

        super().mouseDragEvent(ev, axis=axis)
