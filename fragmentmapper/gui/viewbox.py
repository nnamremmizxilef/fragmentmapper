"""Custom PyQtGraph ViewBoxes supporting laboratory mouse ergonomics for Pan and Box-Zoom."""
from __future__ import annotations

import pyqtgraph as pg
from PySide6.QtCore import Qt
from PySide6.QtGui import QBrush, QColor, QPen


class SmartPlotViewBox(pg.ViewBox):
    """ViewBox for Samples Plot (default RectMode box-zoom):
      - Plain Left-Drag or Shift + Left-Drag: draw Zoom Box and zoom in on release.
      - Alt + Left-Drag or Middle-Drag: smooth Pan left/right/up/down while zoomed in.
    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.rbScaleBox.setPen(QPen(QColor(0, 102, 204, 220), 1.3, Qt.DashLine))
        self.rbScaleBox.setBrush(QBrush(QColor(0, 102, 204, 42)))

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
    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.setMouseMode(pg.ViewBox.PanMode)
        self.rbScaleBox.setPen(QPen(QColor(0, 102, 204, 230), 1.4, Qt.DashLine))
        self.rbScaleBox.setBrush(QBrush(QColor(0, 102, 204, 48)))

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
