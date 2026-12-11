"""Customizable Apple-inspired desktop themes, persistent UI/layout preferences, and plot styling."""
from __future__ import annotations

from dataclasses import asdict, dataclass
import os
import re
import sys
from typing import Dict, Optional

import pyqtgraph as pg
from PySide6.QtCore import QEvent, QObject, QPoint, QPointF, QRect, QRectF, QSettings, QSize, Qt
from PySide6.QtGui import QColor, QFont, QFontDatabase, QGuiApplication, QPainter, QPalette, QPen
from PySide6.QtWidgets import QApplication, QLayout, QProxyStyle, QSizePolicy, QStyle

from ..core.panels import DYE_COLOURS, DYE_HEX


# ---------------------------------------------------------------------------
# Theme presets, accent palettes, and dye palettes
# ---------------------------------------------------------------------------

THEME_PRESETS: Dict[str, Dict[str, object]] = {
    "Neutral Mist": {
        "dark": False,
        "desc": "Balanced cool neutral greyscale (default)",
        "bg_window": "#ECECEE",
        "bg_toolbar": "#F5F5F7",
        "bg_sidebar": "#E4E4E9",
        "bg_surface": "#FFFFFF",
        "bg_alt_row": "#F8F8FA",
        "bg_card": "#F5F5F7",
        "bg_group": "#F9F9FB",
        "bg_header": "#F2F2F5",
        "bg_header_hover": "#E8E8ED",
        "bg_input_btn": "#F5F5F7",
        "bg_tab_idle": "#E4E4E9",
        "bg_tab_hover": "#ECECF0",
        "bg_menu": "#FAFAFC",
        "bg_hover": "#E5E5EA",
        "bg_pressed": "#D8D8DE",
        "bg_sidebar_hover": "#DADAE0",
        "bg_sidebar_sel": "#CFCFD6",
        "bg_btn": "#FFFFFF",
        "bg_btn_hover": "#F5F5F7",
        "bg_btn_dis": "#F2F2F5",
        "border": "#D2D2D7",
        "border_strong": "#C7C7CC",
        "border_subtle": "#EBEBEF",
        "border_sidebar": "#CFCFD4",
        "text": "#1D1D1F",
        "text_secondary": "#515154",
        "text_muted": "#6E6E73",
        "text_disabled": "#AEAEB2",
        "tooltip_bg": "#2C2C2E",
        "tooltip_fg": "#FFFFFF",
        "scroll_handle": "#C7C7CC",
        "scroll_hover": "#8E8E93",
        "primary_bg": "#2C2C2E",
        "primary_hover": "#3A3A3C",
        "primary_pressed": "#1C1C1E",
        "primary_border": "#1C1C1E",
        "primary_fg": "#FFFFFF",
        "analyse_bg": "#FFFFFF",
        "analyse_border": "#B8C4B8",
        "analyse_hover_bg": "#F0F6F1",
        "analyse_hover_border": "#248A3D",
        "plot_bg": "#FFFFFF",
        "plot_spine": "#2C2C2E",
        "plot_tick": "#515154",
        "plot_text": "#3A3A3C",
        "plot_label": "#1D1D1F",
        "icon_stroke": "#3A3A3C",
        "row_mismatch": "#FCEEEE",
        "row_edited": "#EEF4FC",
        "row_reviewed": "#F1F8F4",
    },
    "Pure Light": {
        "dark": False,
        "desc": "Crisp high-contrast white studio workspace",
        "bg_window": "#F7F7F9",
        "bg_toolbar": "#FFFFFF",
        "bg_sidebar": "#F1F2F6",
        "bg_surface": "#FFFFFF",
        "bg_alt_row": "#FAFAFC",
        "bg_card": "#FFFFFF",
        "bg_group": "#FFFFFF",
        "bg_header": "#F5F6F8",
        "bg_header_hover": "#ECEEF2",
        "bg_input_btn": "#F7F8FA",
        "bg_tab_idle": "#EFEFF4",
        "bg_tab_hover": "#F5F5FA",
        "bg_menu": "#FFFFFF",
        "bg_hover": "#ECEEF2",
        "bg_pressed": "#E0E3EA",
        "bg_sidebar_hover": "#E6E8EE",
        "bg_sidebar_sel": "#DCE0EA",
        "bg_btn": "#FFFFFF",
        "bg_btn_hover": "#F5F6F8",
        "bg_btn_dis": "#F5F5F7",
        "border": "#DCDDE3",
        "border_strong": "#CBCED6",
        "border_subtle": "#EFEFF3",
        "border_sidebar": "#DCDDE3",
        "text": "#141416",
        "text_secondary": "#4A4A50",
        "text_muted": "#6E6E75",
        "text_disabled": "#B0B0B8",
        "tooltip_bg": "#1F1F23",
        "tooltip_fg": "#FFFFFF",
        "scroll_handle": "#CBCED6",
        "scroll_hover": "#8E929E",
        "primary_bg": "#1D1D1F",
        "primary_hover": "#323236",
        "primary_pressed": "#111113",
        "primary_border": "#111113",
        "primary_fg": "#FFFFFF",
        "analyse_bg": "#FFFFFF",
        "analyse_border": "#AFC4B4",
        "analyse_hover_bg": "#EDF7F0",
        "analyse_hover_border": "#248A3D",
        "plot_bg": "#FFFFFF",
        "plot_spine": "#1D1D1F",
        "plot_tick": "#48484D",
        "plot_text": "#2E2E32",
        "plot_label": "#141416",
        "icon_stroke": "#2C2C30",
        "row_mismatch": "#FDF0F0",
        "row_edited": "#EEF5FF",
        "row_reviewed": "#F0F9F3",
    },
    "Warm Paper": {
        "dark": False,
        "desc": "Low-glare warm alabaster tones for long review sessions",
        "bg_window": "#EFECE6",
        "bg_toolbar": "#F7F4EE",
        "bg_sidebar": "#E7E3DA",
        "bg_surface": "#FDFBF7",
        "bg_alt_row": "#F6F3EC",
        "bg_card": "#F7F4EE",
        "bg_group": "#FAF7F1",
        "bg_header": "#EFECE5",
        "bg_header_hover": "#E6E2D9",
        "bg_input_btn": "#F4F0E8",
        "bg_tab_idle": "#E7E3DA",
        "bg_tab_hover": "#EFECE5",
        "bg_menu": "#FBF9F4",
        "bg_hover": "#E5E0D7",
        "bg_pressed": "#D9D3C8",
        "bg_sidebar_hover": "#DDD8CE",
        "bg_sidebar_sel": "#D2CCC0",
        "bg_btn": "#FDFBF7",
        "bg_btn_hover": "#F4F0E8",
        "bg_btn_dis": "#EFECE6",
        "border": "#D5CFC4",
        "border_strong": "#C6BFB2",
        "border_subtle": "#EAE5DC",
        "border_sidebar": "#CEC8BC",
        "text": "#23201C",
        "text_secondary": "#544F47",
        "text_muted": "#726C62",
        "text_disabled": "#ABA49A",
        "tooltip_bg": "#2F2B26",
        "tooltip_fg": "#FAF8F5",
        "scroll_handle": "#C6BFB2",
        "scroll_hover": "#8E877C",
        "primary_bg": "#36312B",
        "primary_hover": "#49433B",
        "primary_pressed": "#23201C",
        "primary_border": "#23201C",
        "primary_fg": "#FAF8F5",
        "analyse_bg": "#FDFBF7",
        "analyse_border": "#B8C4B4",
        "analyse_hover_bg": "#EFF6EF",
        "analyse_hover_border": "#248A3D",
        "plot_bg": "#FDFBF7",
        "plot_spine": "#36312B",
        "plot_tick": "#5B544B",
        "plot_text": "#3D3831",
        "plot_label": "#23201C",
        "icon_stroke": "#3D3831",
        "row_mismatch": "#FAEAEA",
        "row_edited": "#ECF2FA",
        "row_reviewed": "#EEF6EF",
    },
    "Slate Dark": {
        "dark": True,
        "desc": "Modern low-light dark interface with high-contrast traces",
        "bg_window": "#1C1D22",
        "bg_toolbar": "#24262D",
        "bg_sidebar": "#202229",
        "bg_surface": "#282A33",
        "bg_alt_row": "#2D303A",
        "bg_card": "#262831",
        "bg_group": "#24262E",
        "bg_header": "#23252D",
        "bg_header_hover": "#2E313C",
        "bg_input_btn": "#2F323D",
        "bg_tab_idle": "#202229",
        "bg_tab_hover": "#2B2E38",
        "bg_menu": "#262832",
        "bg_hover": "#333642",
        "bg_pressed": "#3D4150",
        "bg_sidebar_hover": "#2C2F3A",
        "bg_sidebar_sel": "#373B4A",
        "bg_btn": "#2E313C",
        "bg_btn_hover": "#383C4A",
        "bg_btn_dis": "#252730",
        "border": "#3A3D4A",
        "border_strong": "#4A4E5E",
        "border_subtle": "#323542",
        "border_sidebar": "#333642",
        "text": "#ECEEF2",
        "text_secondary": "#B6BAC6",
        "text_muted": "#8E93A2",
        "text_disabled": "#636877",
        "tooltip_bg": "#111216",
        "tooltip_fg": "#F5F6FA",
        "scroll_handle": "#4A4E5E",
        "scroll_hover": "#6D7286",
        "primary_bg": "#3A3E4D",
        "primary_hover": "#484D5F",
        "primary_pressed": "#2B2E3A",
        "primary_border": "#575C70",
        "primary_fg": "#FFFFFF",
        "analyse_bg": "#25352C",
        "analyse_border": "#356B49",
        "analyse_hover_bg": "#2B4635",
        "analyse_hover_border": "#42A55F",
        "plot_bg": "#181A20",
        "plot_spine": "#9BA1B0",
        "plot_tick": "#8E93A2",
        "plot_text": "#C8CCD6",
        "plot_label": "#ECEEF2",
        "icon_stroke": "#D6D9E2",
        "row_mismatch": "#422328",
        "row_edited": "#22324A",
        "row_reviewed": "#1F3629",
    },
}

ACCENT_PRESETS: Dict[str, Dict[str, str]] = {
    "Ocean Blue": {
        "accent": "#0066CC",
        "accent_hover": "#0055B3",
        "tint_light": "#DCE7F7",
        "tint_dark": "#1E3A5F",
        "accent_dark": "#3B8CE8",
    },
    "Graphite": {
        "accent": "#48484A",
        "accent_hover": "#363638",
        "tint_light": "#E0E0E5",
        "tint_dark": "#3D404B",
        "accent_dark": "#8E8E98",
    },
    "Forest Teal": {
        "accent": "#0F766E",
        "accent_hover": "#115E59",
        "tint_light": "#D7EFEA",
        "tint_dark": "#17423E",
        "accent_dark": "#2AA69C",
    },
    "Indigo": {
        "accent": "#4F46E5",
        "accent_hover": "#4338CA",
        "tint_light": "#E1E2FA",
        "tint_dark": "#2C2960",
        "accent_dark": "#7B74F2",
    },
    "Burgundy": {
        "accent": "#9D174D",
        "accent_hover": "#831843",
        "tint_light": "#F7DDE8",
        "tint_dark": "#4E1E34",
        "accent_dark": "#D94680",
    },
}

DYE_PALETTES: Dict[str, Dict[str, str]] = {
    "Standard Capillary": dict(DYE_HEX),
    "High Contrast": {
        "blue": "#0055E6",
        "green": "#008A2E",
        "yellow": "#C27D00",
        "red": "#DC143C",
        "orange": "#E85D04",
        "purple": "#7B2CBF",
    },
    "Colourblind-Safe": {
        "blue": "#0072B2",
        "green": "#009E73",
        "yellow": "#D69E00",
        "red": "#D55E00",
        "orange": "#E69F00",
        "purple": "#CC79A7",
    },
}

FONT_SCALE_OFFSETS = {
    "Compact": -1,
    "Standard": 0,
    "Comfortable": 1,
    "Large": 2,
}

TABLE_DENSITY_PX = {
    "Compact": 22,
    "Standard": 26,
    "Spacious": 32,
}

TRACE_WIDTH_PRESETS = {
    "Thin (1.0 px)": 1.0,
    "Standard (1.3 px)": 1.3,
    "Bold (1.8 px)": 1.8,
}

PANE_HEIGHT_PRESETS = {
    "Compact (130 px)": 130,
    "Standard (155 px)": 155,
    "Tall (200 px)": 200,
}


@dataclass
class UiPreferences:
    """User-customizable desktop appearance and workspace layout preferences."""

    # Look & Theme
    theme: str = "Neutral Mist"
    accent: str = "Ocean Blue"
    font_scale: str = "Standard"
    table_density: str = "Standard"
    dye_palette: str = "Standard Capillary"

    # Main Window Layout & Guidance
    show_sidebar: bool = True
    toolbar_style: str = "Icons & Text"  # "Icons & Text", "Icons Only", "Text Only"
    show_statusbar: bool = False
    show_tooltips: bool = True
    default_tab: int = 0  # 0 = Samples, 1 = Genotypes
    tool_open_mode: str = "Tabs in Main Window"  # "Tabs in Main Window" or "Separate Windows"
    remember_geometry: bool = True

    # Report Identity (persisted across sessions)
    operator_name: str = ""
    lab_name: str = ""

    # Samples Plot Defaults
    default_samples_per_page: int = 4
    default_drag_mode: str = "Zoom Box"  # "Zoom Box" or "Pan"
    default_label_mode: int = 0  # 0..3
    trace_line_width: float = 1.3
    pane_min_height: int = 155
    plot_grid: str = "None"  # "None", "X Grid", "X & Y Grid"
    default_show_bins: bool = True
    default_show_marker_bp: bool = False
    overlay_dye_tint: bool = True


_ACTIVE_PREFS: UiPreferences = UiPreferences()


def _settings_obj() -> QSettings:
    return QSettings("FragmentMapper", "FragmentMapper")


def _to_bool(val, default: bool) -> bool:
    if isinstance(val, bool):
        return val
    if isinstance(val, str):
        return val.strip().lower() in ("1", "true", "yes", "on")
    if val is None:
        return default
    return bool(val)


def load_preferences() -> UiPreferences:
    """Load saved UI/layout preferences from QSettings, falling back cleanly to defaults."""
    s = _settings_obj()
    defaults = UiPreferences()
    s.beginGroup("ui_preferences")
    try:
        theme = str(s.value("theme", defaults.theme))
        if theme not in THEME_PRESETS:
            theme = defaults.theme
        accent = str(s.value("accent", defaults.accent))
        if accent not in ACCENT_PRESETS:
            accent = defaults.accent
        font_scale = str(s.value("font_scale", defaults.font_scale))
        if font_scale not in FONT_SCALE_OFFSETS:
            font_scale = defaults.font_scale
        table_density = str(s.value("table_density", defaults.table_density))
        if table_density not in TABLE_DENSITY_PX:
            table_density = defaults.table_density
        dye_palette = str(s.value("dye_palette", defaults.dye_palette))
        if dye_palette not in DYE_PALETTES:
            dye_palette = defaults.dye_palette
        toolbar_style = str(s.value("toolbar_style", defaults.toolbar_style))
        if toolbar_style not in ("Icons & Text", "Icons Only", "Text Only"):
            toolbar_style = defaults.toolbar_style
        tool_open_mode = str(s.value("tool_open_mode", defaults.tool_open_mode))
        if tool_open_mode not in ("Tabs in Main Window", "Separate Windows"):
            tool_open_mode = defaults.tool_open_mode
        drag_mode = str(s.value("default_drag_mode", defaults.default_drag_mode))
        if drag_mode not in ("Zoom Box", "Pan"):
            drag_mode = defaults.default_drag_mode
        plot_grid = str(s.value("plot_grid", defaults.plot_grid))
        if plot_grid not in ("None", "X Grid", "X & Y Grid"):
            plot_grid = defaults.plot_grid

        try:
            spp = max(1, min(16, int(s.value("default_samples_per_page", defaults.default_samples_per_page))))
        except Exception:
            spp = defaults.default_samples_per_page
        try:
            lbl = max(0, min(3, int(s.value("default_label_mode", defaults.default_label_mode))))
        except Exception:
            lbl = defaults.default_label_mode
        try:
            tab = 1 if int(s.value("default_tab", defaults.default_tab)) == 1 else 0
        except Exception:
            tab = defaults.default_tab
        try:
            lw = max(0.7, min(3.0, float(s.value("trace_line_width", defaults.trace_line_width))))
        except Exception:
            lw = defaults.trace_line_width
        try:
            pmh = max(100, min(300, int(s.value("pane_min_height", defaults.pane_min_height))))
        except Exception:
            pmh = defaults.pane_min_height

        return UiPreferences(
            theme=theme,
            accent=accent,
            font_scale=font_scale,
            table_density=table_density,
            dye_palette=dye_palette,
            show_sidebar=_to_bool(s.value("show_sidebar", defaults.show_sidebar), defaults.show_sidebar),
            toolbar_style=toolbar_style,
            show_statusbar=_to_bool(s.value("show_statusbar", defaults.show_statusbar), defaults.show_statusbar),
            show_tooltips=_to_bool(s.value("show_tooltips", defaults.show_tooltips), defaults.show_tooltips),
            default_tab=tab,
            tool_open_mode=tool_open_mode,
            remember_geometry=_to_bool(s.value("remember_geometry", defaults.remember_geometry), defaults.remember_geometry),
            operator_name=str(s.value("operator_name", defaults.operator_name) or ""),
            lab_name=str(s.value("lab_name", defaults.lab_name) or ""),
            default_samples_per_page=spp,
            default_drag_mode=drag_mode,
            default_label_mode=lbl,
            trace_line_width=lw,
            pane_min_height=pmh,
            plot_grid=plot_grid,
            default_show_bins=_to_bool(s.value("default_show_bins", defaults.default_show_bins), defaults.default_show_bins),
            default_show_marker_bp=_to_bool(
                s.value("default_show_marker_bp", defaults.default_show_marker_bp), defaults.default_show_marker_bp
            ),
            overlay_dye_tint=_to_bool(s.value("overlay_dye_tint", defaults.overlay_dye_tint), defaults.overlay_dye_tint),
        )
    finally:
        s.endGroup()


def save_preferences(prefs: UiPreferences) -> None:
    """Persist UI/layout preferences to QSettings."""
    global _ACTIVE_PREFS
    _ACTIVE_PREFS = prefs
    s = _settings_obj()
    s.beginGroup("ui_preferences")
    for k, v in asdict(prefs).items():
        s.setValue(k, v)
    s.endGroup()
    s.sync()


def current_preferences() -> UiPreferences:
    return _ACTIVE_PREFS


def active_theme_tokens(prefs: Optional[UiPreferences] = None) -> Dict[str, object]:
    p = prefs or _ACTIVE_PREFS
    base = dict(THEME_PRESETS.get(p.theme, THEME_PRESETS["Neutral Mist"]))
    acc = ACCENT_PRESETS.get(p.accent, ACCENT_PRESETS["Ocean Blue"])
    is_dark = bool(base["dark"])
    base["accent"] = acc["accent_dark"] if is_dark else acc["accent"]
    base["accent_hover"] = acc["accent"] if is_dark else acc["accent_hover"]
    base["accent_tint"] = acc["tint_dark"] if is_dark else acc["tint_light"]
    return base


def is_dark_theme(prefs: Optional[UiPreferences] = None) -> bool:
    return bool(active_theme_tokens(prefs)["dark"])


def icon_stroke_color(prefs: Optional[UiPreferences] = None) -> str:
    return str(active_theme_tokens(prefs)["icon_stroke"])


DYE_PALETTES_DARK: Dict[str, Dict[str, str]] = {
    "Standard Capillary": {
        "blue": "#3B82F6",
        "green": "#22C55E",
        "yellow": "#EAB308",
        "red": "#EF4444",
        "orange": "#F97316",
        "purple": "#A855F7",
    },
    "High Contrast": {
        "blue": "#60A5FA",
        "green": "#34D399",
        "yellow": "#FACC15",
        "red": "#F87171",
        "orange": "#FB923C",
        "purple": "#C084FC",
    },
    "Colourblind-Safe": {
        "blue": "#56B4E9",
        "green": "#2DD4BF",
        "yellow": "#F0E442",
        "red": "#F97316",
        "orange": "#FBBF24",
        "purple": "#F472B6",
    },
}


def theme_dye_hex(i_or_name, prefs: Optional[UiPreferences] = None) -> str:
    p = prefs or _ACTIVE_PREFS
    dark = is_dark_theme(p)
    table = DYE_PALETTES_DARK if dark else DYE_PALETTES
    pal = table.get(p.dye_palette, table["Standard Capillary"])
    name = (
        DYE_COLOURS[i_or_name]
        if isinstance(i_or_name, int) and 0 <= i_or_name < len(DYE_COLOURS)
        else str(i_or_name)
    )
    return pal.get(name, DYE_HEX.get(name, "#3A3A3C"))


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
    (QListWidget, QTableView, QTableWidget, QCheckBox) adapted to the active theme & accent."""

    def __init__(self, accent_hex: str = "#0066CC", accent_hover_hex: str = "#0055B3", dark: bool = False):
        super().__init__("Fusion")
        self._accent = QColor(accent_hex)
        self._accent_border = QColor(accent_hover_hex)
        self._dark = dark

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
                fill = QColor(self._accent)
                border = QColor(self._accent_border)
                if not enabled:
                    fill.setAlpha(115)
                    border.setAlpha(115)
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
                if self._dark:
                    fill = QColor("#24262E") if enabled else QColor("#202229")
                    border = (
                        QColor("#9BA1B0")
                        if (hovered and enabled)
                        else (QColor("#5C6072") if enabled else QColor("#3A3D4A"))
                    )
                else:
                    fill = QColor("#FFFFFF") if enabled else QColor("#EFEFF4")
                    border = (
                        QColor("#6E6E73")
                        if (hovered and enabled)
                        else (QColor("#AEAEB2") if enabled else QColor("#D1D1D6"))
                    )
                painter.setBrush(fill)
                painter.setPen(QPen(border, 1.15))
                painter.drawRoundedRect(box, 3.2, 3.2)
            painter.restore()
            return
        if element == QStyle.PE_IndicatorBranch:
            if option.state & QStyle.State_Children:
                painter.save()
                painter.setRenderHint(QPainter.Antialiasing, True)
                cx = option.rect.center().x() + 0.5
                cy = option.rect.center().y() + 0.5
                hovered = bool(option.state & QStyle.State_MouseOver)
                if self._dark:
                    col = QColor("#ECEEF2") if hovered else QColor("#9BA1B0")
                else:
                    col = QColor("#1D1D1F") if hovered else QColor("#6E6E73")
                pen = QPen(col, 1.55)
                pen.setCapStyle(Qt.RoundCap)
                pen.setJoinStyle(Qt.RoundJoin)
                painter.setPen(pen)
                if option.state & QStyle.State_Open:
                    # Downward chevron '▾'
                    painter.drawLine(QPointF(cx - 3.3, cy - 1.5), QPointF(cx, cy + 2.0))
                    painter.drawLine(QPointF(cx, cy + 2.0), QPointF(cx + 3.3, cy - 1.5))
                else:
                    # Rightward chevron '▸'
                    painter.drawLine(QPointF(cx - 1.5, cy - 3.3), QPointF(cx + 2.0, cy))
                    painter.drawLine(QPointF(cx + 2.0, cy), QPointF(cx - 1.5, cy + 3.3))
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
    offset = FONT_SCALE_OFFSETS.get(_ACTIVE_PREFS.font_scale, 0) * 0.5
    f = QFont(ui_font_family())
    f.setPointSizeF(max(6.5, size_pt + offset))
    f.setBold(bold)
    return f


QSS_TEMPLATE = """
/* --- Theme surfaces --- */
QMainWindow, QDialog {
    background-color: {bg_window};
    color: {text};
}

QWidget {
    color: {text};
    selection-background-color: {accent_tint};
    selection-color: {text};
}

/* --- Menu bar & menus --- */
QMenuBar {
    background-color: {bg_toolbar};
    border-bottom: 1px solid {border};
    padding: 2px 6px;
}
QMenuBar::item {
    background: transparent;
    padding: 4px 9px;
    border-radius: 4px;
    color: {text};
}
QMenuBar::item:selected {
    background-color: {bg_hover};
}
QMenu {
    background-color: {bg_menu};
    border: 1px solid {border_strong};
    border-radius: 6px;
    padding: 4px;
}
QMenu::item {
    padding: 5px 22px 5px 10px;
    border-radius: 4px;
    color: {text};
}
QMenu::item:selected {
    background-color: {accent};
    color: #FFFFFF;
}
QMenu::separator {
    height: 1px;
    background: {border};
    margin: 4px 6px;
}

/* --- Unified minimal toolbar --- */
QToolBar {
    background-color: {bg_toolbar};
    border-bottom: 1px solid {border};
    spacing: 4px;
    padding: 4px 10px;
}
QToolBar::separator {
    width: 1px;
    background-color: {border};
    margin: 4px 6px;
}
QToolButton {
    background-color: transparent;
    border: 1px solid transparent;
    border-radius: 5px;
    padding: 4px 7px;
    font-weight: 500;
    color: {text};
}
QToolButton:hover {
    background-color: {bg_hover};
    border-color: {border};
}
QToolButton:pressed, QToolButton:checked {
    background-color: {accent_tint};
    border-color: {accent};
    color: {text};
}
QToolButton:disabled {
    color: {text_disabled};
}
QToolButton#AnalyzeToolBtn {
    background-color: {accent_tint};
    color: {text};
    border: 1px solid {accent};
    border-radius: 5px;
    padding: 4px 12px;
    font-weight: 600;
}
QToolButton#AnalyzeToolBtn:hover {
    background-color: {accent};
    color: #FFFFFF;
    border-color: {accent_hover};
}

/* --- Left Sidebar --- */
QWidget#SidebarPanel {
    background-color: {bg_sidebar};
    border-right: 1px solid {border_sidebar};
}
QLabel#SidebarTitle {
    color: {text_muted};
    font-size: 10.5px;
    font-weight: 600;
    letter-spacing: 0.5px;
    padding: 4px 4px 2px 4px;
}
QListWidget#SidebarList, QTreeWidget#SidebarTree {
    background-color: {bg_sidebar};
    border: none;
    outline: none;
    padding: 1px;
    selection-background-color: transparent;
    show-decoration-selected: 0;
}
QListWidget#SidebarList::item, QTreeWidget#SidebarTree::item {
    padding: 4px 6px;
    margin: 1px 0px;
    border-radius: 5px;
    color: {text};
}
QListWidget#SidebarList::item:hover, QTreeWidget#SidebarTree::item:hover {
    background-color: {bg_sidebar_hover};
}
QListWidget#SidebarList::item:selected, QTreeWidget#SidebarTree::item:selected {
    background-color: {accent_tint};
    color: {text};
    font-weight: 600;
}
QTreeWidget#SidebarTree::branch,
QTreeWidget#SidebarTree::branch:selected,
QTreeWidget#SidebarTree::branch:hover,
QTreeWidget#SidebarTree::branch:selected:!active {
    background-color: {bg_sidebar};
}
QFrame#ArchiveCard, QFrame#SurfaceCard {
    background-color: {bg_card};
    border: 1px solid {border};
    border-radius: 6px;
}
QFrame#ToolTabHeader {
    background-color: {bg_toolbar};
    border-bottom: 1px solid {border};
}

/* --- Clean Tabs --- */
QTabWidget::pane {
    background-color: {bg_surface};
    border: 1px solid {border};
    border-radius: 6px;
    top: -1px;
}
QTabBar::tab {
    background-color: {bg_tab_idle};
    color: {text_secondary};
    border: 1px solid {border};
    border-bottom: none;
    padding: 5px 12px 5px 14px;
    margin-right: 3px;
    border-top-left-radius: 5px;
    border-top-right-radius: 5px;
    font-weight: 500;
}
QTabBar::tab:hover:!selected {
    background-color: {bg_tab_hover};
    color: {text};
}
QTabBar::tab:selected {
    background-color: {bg_surface};
    color: {text};
    font-weight: 600;
    border-top: 2px solid {accent};
    border-bottom: 1px solid {bg_surface};
}
QToolButton#TabCloseButton,
QToolButton#TabCloseButton:hover,
QToolButton#TabCloseButton:pressed,
QToolButton#TabCloseButton:focus {
    background: transparent;
    background-color: transparent;
    border: none;
    padding: 0px;
    margin: 0px;
}

/* --- Clean Data Tables --- */
QTableView, QTableWidget, QTreeWidget, QListWidget {
    background-color: {bg_surface};
    alternate-background-color: {bg_alt_row};
    border: 1px solid {border};
    border-radius: 5px;
    gridline-color: {border_subtle};
    outline: none;
    selection-background-color: {accent_tint};
    selection-color: {text};
}
QTableView::item, QTableWidget::item, QTreeWidget::item {
    padding: 2px 7px;
}
QTableView::item:selected, QTableWidget::item:selected, QTreeWidget::item:selected {
    background-color: {accent_tint};
    color: {text};
}
QHeaderView {
    background-color: {bg_header};
    border: none;
}
QHeaderView::section {
    background-color: {bg_header};
    color: {text_secondary};
    font-weight: 600;
    padding: 5px 7px;
    border: none;
    border-bottom: 1px solid {border};
    border-right: 1px solid {border_subtle};
}
QHeaderView::section:hover {
    background-color: {bg_header_hover};
    color: {text};
}

/* --- Inputs --- */
QLineEdit, QPlainTextEdit, QTextEdit {
    background-color: {bg_surface};
    border: 1px solid {border_strong};
    border-radius: 5px;
    padding: 4px 8px;
    min-height: 19px;
    color: {text};
}
QComboBox {
    background-color: {bg_surface};
    border: 1px solid {border_strong};
    border-radius: 5px;
    padding: 4px 24px 4px 8px;
    min-height: 19px;
    color: {text};
}
QComboBox QAbstractItemView {
    background-color: {bg_menu};
    color: {text};
    border: 1px solid {border_strong};
    selection-background-color: {accent};
    selection-color: #FFFFFF;
}
QSpinBox, QDoubleSpinBox, QDateEdit {
    background-color: {bg_surface};
    border: 1px solid {border_strong};
    border-radius: 5px;
    padding: 4px 22px 4px 7px;
    min-height: 19px;
    color: {text};
}
QLineEdit:focus, QComboBox:focus, QSpinBox:focus, QDoubleSpinBox:focus, QDateEdit:focus {
    border: 1.5px solid {accent};
}
QComboBox::drop-down {
    subcontrol-origin: padding;
    subcontrol-position: top right;
    width: 20px;
    border-left: 1px solid {border};
    border-top-right-radius: 5px;
    border-bottom-right-radius: 5px;
    background-color: {bg_input_btn};
}
QComboBox::drop-down:hover {
    background-color: {bg_hover};
}
QComboBox::down-arrow {
    image: url("{chev_down}");
    width: 10px;
    height: 10px;
}
QComboBox::down-arrow:disabled {
    image: url("{chev_down_dis}");
}
QSpinBox::up-button, QDoubleSpinBox::up-button, QDateEdit::up-button {
    subcontrol-origin: border;
    subcontrol-position: top right;
    width: 19px;
    border-left: 1px solid {border};
    border-bottom: 1px solid {border_subtle};
    border-top-right-radius: 4px;
    background-color: {bg_input_btn};
}
QSpinBox::up-button:hover, QDoubleSpinBox::up-button:hover, QDateEdit::up-button:hover {
    background-color: {bg_hover};
}
QSpinBox::down-button, QDoubleSpinBox::down-button, QDateEdit::down-button {
    subcontrol-origin: border;
    subcontrol-position: bottom right;
    width: 19px;
    border-left: 1px solid {border};
    border-top-right-radius: 0px;
    border-bottom-right-radius: 4px;
    background-color: {bg_input_btn};
}
QSpinBox::down-button:hover, QDoubleSpinBox::down-button:hover, QDateEdit::down-button:hover {
    background-color: {bg_hover};
}
QSpinBox::up-arrow, QDoubleSpinBox::up-arrow, QDateEdit::up-arrow {
    image: url("{chev_up}");
    width: 9px;
    height: 9px;
}
QSpinBox::up-arrow:disabled, QDoubleSpinBox::up-arrow:disabled, QDateEdit::up-arrow:disabled {
    image: url("{chev_up_dis}");
}
QSpinBox::down-arrow, QDoubleSpinBox::down-arrow, QDateEdit::down-arrow {
    image: url("{chev_down}");
    width: 9px;
    height: 9px;
}
QSpinBox::down-arrow:disabled, QDoubleSpinBox::down-arrow:disabled, QDateEdit::down-arrow:disabled {
    image: url("{chev_down_dis}");
}

/* --- Neutral & primary buttons --- */
QPushButton {
    background-color: {bg_btn};
    color: {text};
    border: 1px solid {border_strong};
    border-radius: 5px;
    padding: 5px 12px;
    font-weight: 500;
}
QPushButton:hover {
    background-color: {bg_btn_hover};
    border-color: {text_muted};
}
QPushButton:pressed {
    background-color: {bg_pressed};
}
QPushButton:disabled {
    color: {text_disabled};
    background-color: {bg_btn_dis};
    border-color: {border};
}
QPushButton#PrimaryButton {
    background-color: {accent};
    color: #FFFFFF;
    border: 1px solid {accent_hover};
    font-weight: 600;
    padding: 5px 15px;
}
QPushButton#PrimaryButton:hover {
    background-color: {accent_hover};
    border-color: {accent_hover};
}
QPushButton#PrimaryButton:pressed {
    background-color: {accent_hover};
}

/* --- GroupBox & Splitters --- */
QGroupBox {
    background-color: {bg_group};
    border: 1px solid {border};
    border-radius: 6px;
    margin-top: 10px;
    padding-top: 8px;
    font-weight: 600;
}
QGroupBox::title {
    subcontrol-origin: margin;
    left: 9px;
    padding: 0 4px;
    color: {text_secondary};
}
QSplitter::handle {
    background-color: transparent;
}
QSplitter::handle:horizontal {
    width: 6px;
    border-left: 1px solid {border};
    margin: 0px;
}
QSplitter::handle:vertical {
    height: 6px;
    border-top: 1px solid {border};
    margin: 0px;
}
QSplitter::handle:horizontal:hover,
QSplitter::handle:horizontal:pressed {
    border-left: 2px solid {accent};
}
QSplitter::handle:vertical:hover,
QSplitter::handle:vertical:pressed {
    border-top: 2px solid {accent};
}

/* --- Status bar --- */
QStatusBar {
    background-color: {bg_toolbar};
    border-top: 1px solid {border};
    color: {text_secondary};
    font-size: 11.5px;
}

/* --- Slim scrollbars --- */
QScrollBar:vertical {
    background: transparent;
    width: 9px;
    margin: 2px;
}
QScrollBar::handle:vertical {
    background: {scroll_handle};
    min-height: 28px;
    border-radius: 4px;
}
QScrollBar::handle:vertical:hover {
    background: {scroll_hover};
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
    background: {scroll_handle};
    min-width: 28px;
    border-radius: 4px;
}
QScrollBar::handle:horizontal:hover {
    background: {scroll_hover};
}
QScrollBar::add-line:horizontal, QScrollBar::sub-line:horizontal {
    width: 0px;
}
"""


def build_qss(prefs: Optional[UiPreferences] = None) -> str:
    tok = active_theme_tokens(prefs)
    dark = bool(tok["dark"])
    suffix = "_dark" if dark else ""
    fmt = dict(tok)
    fmt["chev_up"] = _arrow_url(f"chevron_up{suffix}.png")
    fmt["chev_down"] = _arrow_url(f"chevron_down{suffix}.png")
    fmt["chev_up_dis"] = _arrow_url(f"chevron_up{suffix}_disabled.png")
    fmt["chev_down_dis"] = _arrow_url(f"chevron_down{suffix}_disabled.png")
    return re.sub(
        r"\{([a-z0-9_]+)\}",
        lambda m: str(fmt[m.group(1)]) if m.group(1) in fmt else m.group(0),
        QSS_TEMPLATE,
    )


class _GlobalTooltipFilter(QObject):
    """App-wide event filter that suppresses hover tooltips whenever the user disables them."""

    def eventFilter(self, obj, ev):
        if ev.type() == QEvent.ToolTip and not _ACTIVE_PREFS.show_tooltips:
            return True
        return False


_TOOLTIP_FILTER: Optional[_GlobalTooltipFilter] = None


def apply_desktop_theme(app: QApplication, prefs: Optional[UiPreferences] = None) -> UiPreferences:
    """Apply the selected desktop theme, accent colour, font scale, tooltip policy, and plot defaults."""
    global _ACTIVE_PREFS, _TOOLTIP_FILTER
    p = prefs if prefs is not None else load_preferences()
    _ACTIVE_PREFS = p
    if _TOOLTIP_FILTER is None:
        _TOOLTIP_FILTER = _GlobalTooltipFilter(app)
        app.installEventFilter(_TOOLTIP_FILTER)
    tok = active_theme_tokens(p)
    dark = bool(tok["dark"])

    app.setStyle(CleanFusionStyle(str(tok["accent"]), str(tok["accent_hover"]), dark=dark))

    base_pt = 10 if sys.platform != "darwin" else 12
    pt = max(8, base_pt + FONT_SCALE_OFFSETS.get(p.font_scale, 0))
    font = QFont(ui_font_family())
    font.setPointSize(pt)
    app.setFont(font)

    pal = QPalette()
    pal.setColor(QPalette.Window, QColor(str(tok["bg_window"])))
    pal.setColor(QPalette.WindowText, QColor(str(tok["text"])))
    pal.setColor(QPalette.Base, QColor(str(tok["bg_surface"])))
    pal.setColor(QPalette.AlternateBase, QColor(str(tok["bg_alt_row"])))
    pal.setColor(QPalette.ToolTipBase, QColor(str(tok["tooltip_bg"])))
    pal.setColor(QPalette.ToolTipText, QColor(str(tok["tooltip_fg"])))
    pal.setColor(QPalette.Text, QColor(str(tok["text"])))
    pal.setColor(QPalette.PlaceholderText, QColor(str(tok["text_muted"])))
    pal.setColor(QPalette.Button, QColor(str(tok["bg_btn"])))
    pal.setColor(QPalette.ButtonText, QColor(str(tok["text"])))
    pal.setColor(QPalette.BrightText, QColor("#C9342B"))
    pal.setColor(QPalette.Highlight, QColor(str(tok["accent_tint"])))
    pal.setColor(QPalette.HighlightedText, QColor(str(tok["text"])))
    pal.setColor(QPalette.Link, QColor(str(tok["accent"])))
    app.setPalette(pal)
    app.setStyleSheet(build_qss(p))
    for w in app.topLevelWidgets():
        w.update()

    pg.setConfigOptions(antialias=False, background=str(tok["plot_bg"]), foreground=str(tok["plot_label"]))
    return p


# Backward-compatible alias
apply_macos_pubr_theme = apply_desktop_theme


def style_clean_plot(
    plt: pg.PlotItem,
    bottom_label: str = "",
    left_label: str = "",
    left_width: int = 54,
    show_x_grid: Optional[bool] = None,
    show_y_grid: Optional[bool] = None,
    font_pt: float = 8.5,
) -> None:
    """Apply clean L-shaped scientific axes (left + bottom only, outward ticks) respecting the active theme."""
    tok = active_theme_tokens()
    p = _ACTIVE_PREFS
    if show_x_grid is None:
        show_x_grid = p.plot_grid in ("X Grid", "X & Y Grid")
    if show_y_grid is None:
        show_y_grid = p.plot_grid == "X & Y Grid"

    plt.showAxis("top", False)
    plt.showAxis("right", False)
    plt.showGrid(x=show_x_grid, y=show_y_grid, alpha=0.14 if tok["dark"] else 0.10)

    spine_pen = pg.mkPen(str(tok["plot_spine"]), width=1.1)
    tick_pen = pg.mkPen(str(tok["plot_tick"]), width=1.0)
    tick_font = plot_font(font_pt)
    label_style = {"color": str(tok["plot_label"]), "font-size": f"{font_pt + 0.5:.1f}pt"}

    for side in ("left", "bottom"):
        ax = plt.getAxis(side)
        ax.setPen(spine_pen)
        ax.setTickPen(tick_pen)
        ax.setTextPen(pg.mkPen(str(tok["plot_text"])))
        ax.setStyle(tickFont=tick_font, tickLength=-4, autoExpandTextSpace=True)

    if left_width:
        plt.getAxis("left").setWidth(left_width)
    plt.setLabel("bottom", bottom_label, **label_style) if bottom_label else plt.showLabel("bottom", False)
    plt.setLabel("left", left_label, **label_style) if left_label else plt.showLabel("left", False)
    plt.getViewBox().setBackgroundColor(str(tok["plot_bg"]))
    plt.setContentsMargins(4, 3, 8, 2)


style_pubr_plot = style_clean_plot


class FlowLayout(QLayout):
    """Responsive wrapping horizontal layout so button bars wrap instead of blocking window shrinking."""

    def __init__(self, parent=None, margin: int = 0, h_spacing: int = 6, v_spacing: int = 4):
        super().__init__(parent)
        self._items: list = []
        self._h_space = int(h_spacing)
        self._v_space = int(v_spacing)
        self.setContentsMargins(margin, margin, margin, margin)

    def __del__(self):
        while self._items:
            item = self._items.pop()
            del item

    def addItem(self, item):
        self._items.append(item)

    def count(self) -> int:
        return len(self._items)

    def itemAt(self, index: int):
        return self._items[index] if 0 <= index < len(self._items) else None

    def takeAt(self, index: int):
        return self._items.pop(index) if 0 <= index < len(self._items) else None

    def expandingDirections(self):
        return Qt.Orientations(0)

    def hasHeightForWidth(self) -> bool:
        return True

    def heightForWidth(self, width: int) -> int:
        return self._do_layout(QRect(0, 0, width, 0), test_only=True)

    def setGeometry(self, rect: QRect):
        super().setGeometry(rect)
        self._do_layout(rect, test_only=False)

    def sizeHint(self) -> QSize:
        return self.minimumSize()

    def minimumSize(self) -> QSize:
        size = QSize(0, 0)
        for item in self._items:
            size = size.expandedTo(item.minimumSize())
        m = self.contentsMargins()
        size += QSize(m.left() + m.right(), m.top() + m.bottom())
        return size

    def _do_layout(self, rect: QRect, test_only: bool) -> int:
        m = self.contentsMargins()
        eff = rect.adjusted(m.left(), m.top(), -m.right(), -m.bottom())
        x = eff.x()
        y = eff.y()
        line_h = 0
        for item in self._items:
            w = item.widget()
            if w is not None and w.isHidden():
                continue
            w_hint = item.sizeHint()
            next_x = x + w_hint.width() + self._h_space
            if next_x - self._h_space > eff.right() and line_h > 0:
                x = eff.x()
                y = y + line_h + self._v_space
                next_x = x + w_hint.width() + self._h_space
                line_h = 0
            if not test_only:
                item.setGeometry(QRect(QPoint(x, y), w_hint))
            x = next_x
            line_h = max(line_h, w_hint.height())
        return y + line_h - rect.y() + m.bottom()


STANDARD_RESIZABLE_WINDOW_FLAGS = (
    Qt.Window
    | Qt.WindowTitleHint
    | Qt.WindowSystemMenuHint
    | Qt.WindowMinimizeButtonHint
    | Qt.WindowMaximizeButtonHint
    | Qt.WindowCloseButtonHint
)


def configure_resizable_window(widget) -> None:
    """Give top-level tool windows native OS minimize/maximize/snap flags."""
    widget.setWindowFlags(STANDARD_RESIZABLE_WINDOW_FLAGS)


def clamp_window_to_screen(
    widget,
    pref_w: int,
    pref_h: int,
    *,
    min_w: int = 520,
    min_h: int = 380,
    fill_ratio: float = 0.92,
) -> QSize:
    """Resize *widget* to fit comfortably within the active display's available geometry."""
    w, h = int(pref_w), int(pref_h)
    screen = None
    try:
        screen = widget.screen() or QGuiApplication.primaryScreen()
    except Exception:
        screen = QGuiApplication.primaryScreen()
    if screen is not None:
        avail = screen.availableGeometry()
        if avail.width() >= 640 and avail.height() >= 480:
            max_w = max(min_w, int(avail.width() * fill_ratio))
            max_h = max(min_h, int(avail.height() * fill_ratio))
            w = min(w, max_w)
            h = min(h, max_h)
    widget.resize(w, h)
    return QSize(w, h)
