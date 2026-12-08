"""Appearance & Layout Preferences dialog with live theme preview."""
from __future__ import annotations

from dataclasses import replace

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QFormLayout,
    QFrame,
    QGroupBox,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QTabWidget,
    QVBoxLayout,
    QWidget,
)

from .common import app_icon
from .theme import (
    ACCENT_PRESETS,
    DYE_PALETTES,
    FONT_SCALE_OFFSETS,
    PANE_HEIGHT_PRESETS,
    TABLE_DENSITY_PX,
    THEME_PRESETS,
    TRACE_WIDTH_PRESETS,
    UiPreferences,
    active_theme_tokens,
    theme_dye_hex,
)


class AppearancePreferencesDialog(QDialog):
    """Tabbed dialog allowing users to customize software appearance, layout, and plot defaults."""

    preferencesApplied = Signal(object)  # emits UiPreferences

    def __init__(self, prefs: UiPreferences, parent=None):
        super().__init__(parent)
        self._orig = replace(prefs)
        self._cur = replace(prefs)
        self.setWindowTitle("Appearance & Layout Preferences")
        self.setWindowIcon(app_icon())
        self.resize(620, 520)
        self._build()
        self._load_into_widgets(self._cur)

    def _build(self):
        lay = QVBoxLayout(self)
        lay.setContentsMargins(14, 12, 14, 12)
        lay.setSpacing(10)

        self.tabs = QTabWidget()
        lay.addWidget(self.tabs, 1)

        # -------------------------------------------------- Tab 1: Appearance
        t_app = QWidget()
        al = QVBoxLayout(t_app)
        al.setContentsMargins(12, 12, 12, 12)
        al.setSpacing(10)

        g_theme = QGroupBox("Theme && Accent")
        gf = QFormLayout(g_theme)
        gf.setSpacing(8)

        self.theme_cb = QComboBox()
        for name, cfg in THEME_PRESETS.items():
            self.theme_cb.addItem(f"{name}  —  {cfg['desc']}", name)
        self.theme_cb.currentIndexChanged.connect(self._update_preview_strip)
        gf.addRow("Colour Theme:", self.theme_cb)

        self.accent_cb = QComboBox()
        for name in ACCENT_PRESETS:
            self.accent_cb.addItem(name, name)
        self.accent_cb.currentIndexChanged.connect(self._update_preview_strip)
        gf.addRow("Accent Colour:", self.accent_cb)

        self.dye_cb = QComboBox()
        for name in DYE_PALETTES:
            self.dye_cb.addItem(name, name)
        self.dye_cb.currentIndexChanged.connect(self._update_preview_strip)
        gf.addRow("Dye Channel Palette:", self.dye_cb)

        al.addWidget(g_theme)

        # Compact live swatch preview bar
        self.preview_frame = QFrame()
        self.preview_frame.setFixedHeight(74)
        pl = QHBoxLayout(self.preview_frame)
        pl.setContentsMargins(12, 8, 12, 8)
        pl.setSpacing(10)
        self.prev_sidebar = QLabel("Sidebar")
        self.prev_sidebar.setAlignment(Qt.AlignCenter)
        self.prev_sidebar.setFixedWidth(84)
        self.prev_surface = QLabel("Sample Table & Electropherograms")
        self.prev_surface.setAlignment(Qt.AlignCenter)
        self.prev_accent = QLabel("Active Selection")
        self.prev_accent.setAlignment(Qt.AlignCenter)
        self.prev_accent.setFixedWidth(122)
        self.prev_dyes = QLabel()
        self.prev_dyes.setAlignment(Qt.AlignCenter)
        self.prev_dyes.setFixedWidth(96)
        for w in (self.prev_sidebar, self.prev_surface, self.prev_accent, self.prev_dyes):
            pl.addWidget(w, 1 if w is self.prev_surface else 0)
        al.addWidget(self.preview_frame)

        g_typo = QGroupBox("Typography && Table Spacing")
        tf = QFormLayout(g_typo)
        tf.setSpacing(8)

        self.font_cb = QComboBox()
        for name in FONT_SCALE_OFFSETS:
            self.font_cb.addItem(name, name)
        tf.addRow("Interface Text Size:", self.font_cb)

        self.density_cb = QComboBox()
        for name, px in TABLE_DENSITY_PX.items():
            self.density_cb.addItem(f"{name} ({px} px rows)", name)
        tf.addRow("Table Row Density:", self.density_cb)

        al.addWidget(g_typo)
        al.addStretch()
        self.tabs.addTab(t_app, "Appearance")

        # -------------------------------------------------- Tab 2: Layout
        t_lay = QWidget()
        ll = QVBoxLayout(t_lay)
        ll.setContentsMargins(12, 12, 12, 12)
        ll.setSpacing(10)

        g_ws = QGroupBox("Main Window Layout")
        wf = QFormLayout(g_ws)
        wf.setSpacing(9)

        self.sidebar_chk = QCheckBox("Show Projects Sidebar on the left (Cmd/Ctrl+B)")
        wf.addRow("", self.sidebar_chk)

        self.statusbar_chk = QCheckBox("Show bottom Status Bar hints and analysis summaries")
        wf.addRow("", self.statusbar_chk)

        self.tooltips_chk = QCheckBox("Show hover explanation tooltips across controls && parameters")
        self.tooltips_chk.setToolTip(
            "When unchecked, disables all cursor hover help tooltips across every window and dialog (also toggleable from the View menu)"
        )
        wf.addRow("", self.tooltips_chk)

        self.toolbar_cb = QComboBox()
        self.toolbar_cb.addItems(["Icons & Text", "Icons Only", "Text Only"])
        wf.addRow("Toolbar Display:", self.toolbar_cb)

        self.default_tab_cb = QComboBox()
        self.default_tab_cb.addItem("Samples Table", 0)
        self.default_tab_cb.addItem("Genotypes Table", 1)
        wf.addRow("Default Active Tab:", self.default_tab_cb)

        self.tool_mode_cb = QComboBox()
        self.tool_mode_cb.addItems(["Tabs in Main Window", "Separate Windows"])
        self.tool_mode_cb.setToolTip(
            "Open Plots, Size Match Editor, Panel Manager, Sample Inspector, Archive Browser, "
            "and Export Studio as closable tabs inside the main window (with Pop Out / Dock buttons) "
            "or as separate top-level windows"
        )
        wf.addRow("Tool Windows:", self.tool_mode_cb)

        self.remember_geo_chk = QCheckBox("Remember window size, position, and sidebar width across sessions")
        wf.addRow("", self.remember_geo_chk)

        ll.addWidget(g_ws)

        g_id = QGroupBox("Default Report Operator && Laboratory")
        idf = QFormLayout(g_id)
        idf.setSpacing(8)
        self.operator_ed = QLineEdit()
        self.operator_ed.setPlaceholderText("e.g. Dr. Jane Doe (auto-filled in Analysis Reports)")
        self.operator_ed.setToolTip("Default operator / analyst name automatically inserted into exported Analysis Reports")
        self.lab_ed = QLineEdit()
        self.lab_ed.setPlaceholderText("e.g. Molecular Ecology Laboratory")
        self.lab_ed.setToolTip("Default laboratory or institution name included in Analysis Report headers")
        idf.addRow("Operator / Analyst:", self.operator_ed)
        idf.addRow("Laboratory / Unit:", self.lab_ed)
        ll.addWidget(g_id)

        note = QLabel(
            "Tip: Quick theme, accent, sidebar, tooltip, and density toggles are also available directly from the View menu."
        )
        note.setWordWrap(True)
        note.setStyleSheet("font-size: 11.5px; opacity: 0.8;")
        ll.addWidget(note)
        ll.addStretch()
        self.tabs.addTab(t_lay, "Layout")

        # -------------------------------------------------- Tab 3: Plots
        t_plt = QWidget()
        pl_lay = QVBoxLayout(t_plt)
        pl_lay.setContentsMargins(12, 12, 12, 12)
        pl_lay.setSpacing(10)

        g_plot = QGroupBox("Samples Plot Defaults")
        pf = QFormLayout(g_plot)
        pf.setSpacing(8)

        self.spp_sb = QSpinBox()
        self.spp_sb.setRange(1, 16)
        pf.addRow("Default Samples / Page:", self.spp_sb)

        self.drag_cb = QComboBox()
        self.drag_cb.addItems(["Zoom Box", "Pan"])
        pf.addRow("Default Mouse Drag Tool:", self.drag_cb)

        self.label_cb = QComboBox()
        self.label_cb.addItems(["Allele", "Allele + size", "Allele + size + height", "Hidden"])
        pf.addRow("Default Allele Labels:", self.label_cb)

        self.width_cb = QComboBox()
        for label, val in TRACE_WIDTH_PRESETS.items():
            self.width_cb.addItem(label, val)
        pf.addRow("Trace Line Thickness:", self.width_cb)

        self.pane_h_cb = QComboBox()
        for label, val in PANE_HEIGHT_PRESETS.items():
            self.pane_h_cb.addItem(label, val)
        pf.addRow("Multi-Pane Row Height:", self.pane_h_cb)

        self.grid_cb = QComboBox()
        self.grid_cb.addItems(["None", "X Grid", "X & Y Grid"])
        pf.addRow("Background Gridlines:", self.grid_cb)

        self.bins_chk = QCheckBox("Show allele bins by default")
        pf.addRow("", self.bins_chk)

        self.marker_bp_chk = QCheckBox("Show marker min–max bp in marker bars by default")
        pf.addRow("", self.marker_bp_chk)

        self.overlay_tint_chk = QCheckBox("Tint channel backgrounds softly in Overlay Samples mode")
        pf.addRow("", self.overlay_tint_chk)

        pl_lay.addWidget(g_plot)
        pl_lay.addStretch()
        self.tabs.addTab(t_plt, "Plots")

        # -------------------------------------------------- Action buttons
        btn_row = QHBoxLayout()
        btn_reset = QPushButton("Reset to Defaults")
        btn_reset.clicked.connect(self._reset_defaults)
        btn_row.addWidget(btn_reset)
        btn_row.addStretch()

        btn_cancel = QPushButton("Cancel")
        btn_cancel.clicked.connect(self._cancel)
        btn_row.addWidget(btn_cancel)

        btn_apply = QPushButton("Apply")
        btn_apply.clicked.connect(self._apply)
        btn_row.addWidget(btn_apply)

        btn_ok = QPushButton("OK")
        btn_ok.setObjectName("PrimaryButton")
        btn_ok.setDefault(True)
        btn_ok.clicked.connect(self._ok)
        btn_row.addWidget(btn_ok)

        lay.addLayout(btn_row)

    def _select_combo_data(self, cb: QComboBox, target):
        for i in range(cb.count()):
            if cb.itemData(i) == target:
                cb.setCurrentIndex(i)
                return
        idx = cb.findText(str(target))
        if idx >= 0:
            cb.setCurrentIndex(idx)

    def _load_into_widgets(self, p: UiPreferences):
        self._select_combo_data(self.theme_cb, p.theme)
        self._select_combo_data(self.accent_cb, p.accent)
        self._select_combo_data(self.dye_cb, p.dye_palette)
        self._select_combo_data(self.font_cb, p.font_scale)
        self._select_combo_data(self.density_cb, p.table_density)

        self.sidebar_chk.setChecked(p.show_sidebar)
        self.statusbar_chk.setChecked(p.show_statusbar)
        self.tooltips_chk.setChecked(p.show_tooltips)
        self._select_combo_data(self.toolbar_cb, p.toolbar_style)
        self._select_combo_data(self.default_tab_cb, p.default_tab)
        self._select_combo_data(self.tool_mode_cb, p.tool_open_mode)
        self.remember_geo_chk.setChecked(p.remember_geometry)
        self.operator_ed.setText(p.operator_name)
        self.lab_ed.setText(p.lab_name)

        self.spp_sb.setValue(p.default_samples_per_page)
        self._select_combo_data(self.drag_cb, p.default_drag_mode)
        self.label_cb.setCurrentIndex(max(0, min(3, p.default_label_mode)))
        # Closest trace width preset
        best_w = min(TRACE_WIDTH_PRESETS.values(), key=lambda v: abs(v - p.trace_line_width))
        self._select_combo_data(self.width_cb, best_w)
        best_h = min(PANE_HEIGHT_PRESETS.values(), key=lambda v: abs(v - p.pane_min_height))
        self._select_combo_data(self.pane_h_cb, best_h)
        self._select_combo_data(self.grid_cb, p.plot_grid)
        self.bins_chk.setChecked(p.default_show_bins)
        self.marker_bp_chk.setChecked(p.default_show_marker_bp)
        self.overlay_tint_chk.setChecked(p.overlay_dye_tint)

        self._update_preview_strip()

    def build_preferences(self) -> UiPreferences:
        return UiPreferences(
            theme=str(self.theme_cb.currentData() or "Neutral Mist"),
            accent=str(self.accent_cb.currentData() or "Ocean Blue"),
            font_scale=str(self.font_cb.currentData() or "Standard"),
            table_density=str(self.density_cb.currentData() or "Standard"),
            dye_palette=str(self.dye_cb.currentData() or "Standard Capillary"),
            show_sidebar=self.sidebar_chk.isChecked(),
            toolbar_style=self.toolbar_cb.currentText(),
            show_statusbar=self.statusbar_chk.isChecked(),
            show_tooltips=self.tooltips_chk.isChecked(),
            default_tab=int(self.default_tab_cb.currentData() or 0),
            tool_open_mode=self.tool_mode_cb.currentText(),
            remember_geometry=self.remember_geo_chk.isChecked(),
            operator_name=self.operator_ed.text().strip(),
            lab_name=self.lab_ed.text().strip(),
            default_samples_per_page=int(self.spp_sb.value()),
            default_drag_mode=self.drag_cb.currentText(),
            default_label_mode=int(self.label_cb.currentIndex()),
            trace_line_width=float(self.width_cb.currentData() or 1.3),
            pane_min_height=int(self.pane_h_cb.currentData() or 155),
            plot_grid=self.grid_cb.currentText(),
            default_show_bins=self.bins_chk.isChecked(),
            default_show_marker_bp=self.marker_bp_chk.isChecked(),
            overlay_dye_tint=self.overlay_tint_chk.isChecked(),
        )

    def _update_preview_strip(self):
        p = self.build_preferences()
        tok = active_theme_tokens(p)
        self.preview_frame.setStyleSheet(
            f"QFrame {{ background-color: {tok['bg_window']}; border: 1px solid {tok['border']}; border-radius: 7px; }}"
        )
        self.prev_sidebar.setStyleSheet(
            f"background-color: {tok['bg_sidebar']}; color: {tok['text']}; "
            f"border: 1px solid {tok['border']}; border-radius: 5px; font-weight: 600; font-size: 11px;"
        )
        self.prev_surface.setStyleSheet(
            f"background-color: {tok['bg_surface']}; color: {tok['text']}; "
            f"border: 1px solid {tok['border']}; border-radius: 5px; font-size: 11px;"
        )
        self.prev_accent.setStyleSheet(
            f"background-color: {tok['accent']}; color: #FFFFFF; "
            f"border-radius: 5px; font-weight: 600; font-size: 11px;"
        )
        dots = "".join(
            f"<span style='color:{theme_dye_hex(d, p)}; font-size:15px;'>●</span> "
            for d in ("blue", "green", "yellow", "red", "orange")
        )
        self.prev_dyes.setText(dots.strip())
        self.prev_dyes.setStyleSheet(
            f"background-color: {tok['plot_bg']}; border: 1px solid {tok['border']}; border-radius: 5px;"
        )

    def _reset_defaults(self):
        self._load_into_widgets(UiPreferences())

    def _apply(self):
        self._cur = self.build_preferences()
        self.preferencesApplied.emit(self._cur)

    def _ok(self):
        self._apply()
        self.accept()

    def _cancel(self):
        # Revert if Apply had been clicked mid-session
        if self._cur != self._orig:
            self.preferencesApplied.emit(self._orig)
        self.reject()
