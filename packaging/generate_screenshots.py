"""Render high-DPI product screenshots of FragmentMapper for README.md."""
from __future__ import annotations

import os
import sys
import tempfile

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PIL import Image, ImageDraw, ImageFont
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QApplication, QWidget

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)

from fragmentmapper.core.archive import Archive
from fragmentmapper.core.mockdata import DEMO_PANEL_NAME, load_demo_project
from fragmentmapper.core.panels import Bin, Marker, Panel
from fragmentmapper.gui.export_studio import ExportStudioDialog
from fragmentmapper.gui.inspector import SampleInspectorDialog
from fragmentmapper.gui.library import LibraryManager
from fragmentmapper.gui.main_window import MainWindow
from fragmentmapper.gui.plotwindow import PlotWindow
from fragmentmapper.gui.sizematch import SizeMatchEditor
from fragmentmapper.gui.theme import UiPreferences, apply_desktop_theme

OUT_DIR = os.path.join(ROOT, "docs", "images")


def _badge_font(size: int = 13):
    for cand in (
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
        "/System/Library/Fonts/Helvetica.ttc",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
    ):
        if os.path.exists(cand):
            try:
                return ImageFont.truetype(cand, size)
            except Exception:
                pass
    return ImageFont.load_default()


def grab_annotated(widget: QWidget, out_path: str, callouts=()):
    """Grab QWidget screenshot and overlay minimal graphite numbered callout badges."""
    QApplication.processEvents()
    pm = widget.grab()
    tmp = out_path + ".raw.png"
    pm.save(tmp)
    im = Image.open(tmp).convert("RGBA")
    os.remove(tmp)

    if callouts:
        overlay = Image.new("RGBA", im.size, (0, 0, 0, 0))
        d = ImageDraw.Draw(overlay)
        r = 12
        fnt = _badge_font(13)
        for num, x, y in callouts:
            d.ellipse([x - r - 2, y - r - 2, x + r + 2, y + r + 2], fill=(236, 238, 242, 235))
            d.ellipse([x - r, y - r, x + r, y + r], fill=(46, 50, 62, 255))
            txt = str(num)
            bb = d.textbbox((0, 0), txt, font=fnt)
            tw, th = bb[2] - bb[0], bb[3] - bb[1]
            d.text((x - tw / 2 - bb[0], y - th / 2 - bb[1] - 0.5), txt, fill=(255, 255, 255, 255), font=fnt)
        im = Image.alpha_composite(im, overlay)

    im.save(out_path)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmpdir:
        db_path = os.path.join(tmpdir, "FragmentMapper_Archive.sqlite")
        ar = Archive(db_path)

        for extra_name, extra_kit in (
            ("Beech_SSR_PanelA", "Forest_Genetics"),
            ("Spruce_Multiplex_B", "Forest_Genetics"),
            ("Alpine_Flora_SSR1", "Ecology_Panels"),
        ):
            ep = Panel(
                name=extra_name,
                kit=extra_kit,
                markers=[
                    Marker(
                        "Locus_01",
                        "blue",
                        100.0,
                        160.0,
                        2,
                        0.10,
                        "112,118",
                        bins=[Bin("112", 112.0), Bin("118", 118.0)],
                    )
                ],
            )
            ar.save_panel(ep)

        fid_field = ar.create_project_folder("Field Campaigns 2026")
        ar.create_project("2025_Beech_Provenance", folder_id=fid_field)
        ar.create_project("2026_Spruce_Transect", folder_id=fid_field)
        info = load_demo_project(ar)
        pid = info["project_id"]

        samples = ar.project_samples(pid)
        a01_sid = samples[0]["sample_id"]
        a02_sid = samples[1]["sample_id"]
        ar.update_project_sample(pid, a01_sid, reviewed=1)
        ar.update_project_sample(pid, a02_sid, reviewed=1)
        ar.set_project_allowed_panels(pid, [DEMO_PANEL_NAME, "Beech_SSR_PanelA"])

        mc = ar.get_call(pid, a01_sid, "Fsyl_02")
        if mc and mc.alleles:
            mc.alleles[0].edited = True
            mc.comment = "Verified control allele"
            ar.edit_call(pid, a01_sid, DEMO_PANEL_NAME, mc, "verify allele")

        app = QApplication.instance() or QApplication(sys.argv[:1])
        prefs = UiPreferences(theme="Slate Dark", accent="Graphite", show_statusbar=False)
        apply_desktop_theme(app, prefs)

        # 1. Main Window — Samples tab
        win = MainWindow(ar)
        win._apply_preferences(prefs, save=False, retheme_app=True)
        win.resize(1480, 640)
        win.open_project(pid)
        win.show()
        QApplication.processEvents()

        grab_annotated(
            win,
            os.path.join(OUT_DIR, "01_samples_tab.png"),
            callouts=[
                (1, 195, 195),   # Projects sidebar + Load Demo
                (2, 196, 38),    # Analyze button
                (3, 412, 222),   # Reviewed checkbox column
                (4, 1085, 138),  # Set for Selected, Project Panels filter & Multi-Sort
                (5, 1265, 42),   # Export / Report Studio button
            ],
        )

        # 2. Samples Plot (checkable samples, Split Dyes, Marker bp, Edit Bins/Markers, Mark Reviewed)
        pw = PlotWindow(ar, win.an, pid, win.sm.rows, win.undo, marker="Fsyl_02")
        pw.resize(1520, 820)
        pw.label_cb.setCurrentIndex(1)
        pw.marker_bp_chk.setChecked(True)
        pw.show()
        QApplication.processEvents()
        grab_annotated(
            pw,
            os.path.join(OUT_DIR, "02_electropherogram_plot.png"),
            callouts=[
                (1, 205, 152),   # Sample checkboxes & All/None/Flagged/Unrev filter
                (2, 248, 18),    # Channel toggles & Split Dyes
                (3, 215, 52),    # Marker bp & Edit Bins/Markers mode
                (4, 835, 148),   # Marker header bar (with min-max bp) & allele bins
                (5, 1175, 52),   # Mark Reviewed & Export Plots Studio
            ],
        )
        pw.close()

        # 3. Main Window — Genotypes tab
        win.resize(1680, 640)
        win.tabs.setCurrentIndex(1)
        win.g_filter.setText("Paab_03")
        win.refresh_genotypes()
        win.gv.setColumnWidth(1, 205)
        win.gv.setColumnWidth(2, 140)
        QApplication.processEvents()
        grab_annotated(
            win,
            os.path.join(OUT_DIR, "03_genotypes_tab.png"),
            callouts=[
                (1, 560, 138),   # Real-time filter bar
                (2, 1320, 138),  # Flagged, Historical mismatch & Multi-Sort controls
                (3, 1360, 255),  # Historical concordance & Mismatch highlight
            ],
        )

        # 4. Size Match Editor (500 nt matched + coloured peak fill + Scale Window & Reset Zoom)
        sm = SizeMatchEditor(ar, win.an, pid, win.sm.rows)
        sm.resize(1420, 760)
        sm.list.setCurrentRow(0)
        if sm.cur and sm.cur["scans"]:
            sm.select_peak(sm.cur["scans"][-1])  # Highlight 500 nt peak with blue fill
        sm.show()
        QApplication.processEvents()
        grab_annotated(
            sm,
            os.path.join(OUT_DIR, "04_size_match_editor.png"),
            callouts=[
                (1, 215, 130),   # Checkable/deselectable sample list + Low SQ filter
                (2, 610, 66),    # Explicit Scan/RFU window limits & Reset Zoom
                (3, 1380, 260),  # Coloured filled selected peak (500 nt)
                (4, 680, 540),   # Residuals / Calibration Curve panel
                (5, 1620, 240),  # Interactive Standard Fragments table
            ],
        )
        sm.close()

        # 5. Panel & Method Manager (showing Visual Multiplex Layout Map!)
        lm = LibraryManager(ar, lambda: pid, tab=0)
        lm.resize(1220, 750)
        lm.pm._fill_tree(DEMO_PANEL_NAME)
        lm.show()
        QApplication.processEvents()
        grab_annotated(
            lm,
            os.path.join(OUT_DIR, "05_panel_manager.png"),
            callouts=[
                (1, 610, 135),   # Visual multiplex layout bar
                (2, 195, 315),   # Kit / Panel tree
                (3, 730, 310),   # Editable multi-dye Markers table
                (4, 520, 665),   # Generate Regular Bins, Shift Bins & Auto-Bin
            ],
        )
        lm.close()

        # 6. Export & Print Studio (live styled plot preview + format/DPI/colour controls + Report tab)
        es = ExportStudioDialog(ar, win.an, pid, sample_rows=win.sm.rows[:4], initial_tab=0)
        es.resize(1380, 790)
        es.show()
        QApplication.processEvents()
        grab_annotated(
            es,
            os.path.join(OUT_DIR, "06_export_studio.png"),
            callouts=[
                (1, 240, 32),    # Plots / Table & Files / Analysis Report tabs
                (2, 260, 345),   # Channel colour swatches, Split Dyes & overlay styling
                (3, 260, 625),   # PNG / PDF / SVG / TIFF & DPI export controls
                (4, 930, 360),   # Live multi-pane vector preview & Direct Print
            ],
        )
        es.close()

        # 7. Analysis Methods Editor (with live "When to use" guidance banner)
        lm_meth = LibraryManager(ar, lambda: pid, tab=2)
        lm_meth.resize(1240, 740)
        items = lm_meth.me.list.findItems("Microsatellite Default", Qt.MatchExactly)
        if items:
            lm_meth.me.list.setCurrentItem(items[0])
        lm_meth.show()
        QApplication.processEvents()
        grab_annotated(lm_meth, os.path.join(OUT_DIR, "07_method_editor.png"))
        lm_meth.close()

        # 8. Sample Inspector (EPT Run Telemetry 2x2 diagnostic plots)
        insp = SampleInspectorDialog(ar, a01_sid, parent=win)
        insp.resize(1120, 720)
        insp.tabs.setCurrentIndex(2)
        insp.show()
        QApplication.processEvents()
        grab_annotated(insp, os.path.join(OUT_DIR, "08_sample_inspector_ept.png"))
        insp.close()

        win.close()
    print(f"Screenshots written to {OUT_DIR}")


if __name__ == "__main__":
    main()
