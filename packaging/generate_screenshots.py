"""Render high-DPI annotated screenshots of FragmentMapper for README.md.

Uses FragmentMapper's self-contained synthetic ForestSSR dataset (`mockdata.py`)
so screenshots run 100% offline and contain zero third-party commercial kit names.
"""
from __future__ import annotations

import os
import sys
import tempfile

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PIL import Image, ImageDraw, ImageFont
from PySide6.QtWidgets import QApplication, QWidget

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)

from fragmentmapper.core.archive import Archive
from fragmentmapper.core.mockdata import DEMO_PANEL_NAME, load_demo_project
from fragmentmapper.core.panels import Bin, Marker, Panel
from fragmentmapper.gui.library import LibraryManager
from fragmentmapper.gui.main_window import MainWindow
from fragmentmapper.gui.plotwindow import PlotWindow
from fragmentmapper.gui.sizematch import SizeMatchEditor
from fragmentmapper.gui.theme import apply_macos_pubr_theme

OUT_DIR = os.path.join(ROOT, "docs", "images")


def _badge_font(size: int = 14):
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
    """Grab QWidget screenshot and overlay crisp numbered callout badges [(num, x, y), ...]."""
    QApplication.processEvents()
    pm = widget.grab()
    tmp = out_path + ".raw.png"
    pm.save(tmp)
    im = Image.open(tmp).convert("RGBA")
    os.remove(tmp)

    if callouts:
        overlay = Image.new("RGBA", im.size, (0, 0, 0, 0))
        d = ImageDraw.Draw(overlay)
        r = 13
        fnt = _badge_font(14)
        for num, x, y in callouts:
            d.ellipse([x - r - 3, y - r - 3, x + r + 3, y + r + 3], fill=(255, 255, 255, 240))
            d.ellipse([x - r, y - r, x + r, y + r], fill=(37, 99, 235, 255))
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

        # Add a couple of additional forest/ecology panels in the library tree for realism
        for extra_name, extra_kit in (
            ("Beech_SSR_PanelA", "WSL_Forest_Genetics"),
            ("Spruce_Multiplex_B", "WSL_Forest_Genetics"),
            ("Alpine_Flora_SSR1", "Ecology_Panels"),
        ):
            ep = Panel(
                name=extra_name,
                kit=extra_kit,
                markers=[
                    Marker("Locus_01", "blue", 100.0, 160.0, 2, 0.10, "112,118", bins=[Bin("112", 112.0), Bin("118", 118.0)])
                ],
            )
            ar.save_panel(ep)

        ar.create_project("2025_Beech_Provenance")
        ar.create_project("2026_Spruce_Transect")
        info = load_demo_project(ar)
        pid = info["project_id"]

        # Illustrate one manual allele verification with comment on A01 Fsyl_02
        samples = ar.project_samples(pid)
        a01_sid = samples[0]["sample_id"]
        mc = ar.get_call(pid, a01_sid, "Fsyl_02")
        if mc and mc.alleles:
            mc.alleles[0].edited = True
            mc.comment = "Verified control allele"
            ar.edit_call(pid, a01_sid, DEMO_PANEL_NAME, mc, "verify allele")

        app = QApplication.instance() or QApplication(sys.argv[:1])
        apply_macos_pubr_theme(app)

        # 1. Main Window — Samples tab
        win = MainWindow(ar)
        win.resize(1440, 690)
        win.open_project(pid)
        win.show()
        QApplication.processEvents()

        grab_annotated(
            win,
            os.path.join(OUT_DIR, "01_samples_tab.png"),
            callouts=[
                (1, 202, 232),   # Left Projects sidebar + Load Demo Project
                (2, 118, 42),    # Add Samples toolbar button
                (3, 224, 42),    # Green Analyze button
                (4, 1085, 290),  # Editable Panel & Size Standard columns + Fill Down
                (5, 396, 152),   # Genotypes tab switch
            ],
        )

        # 2. Electropherogram Viewer (ggpubr style, stacked 4 samples, zoomed on Fsyl_02 showing clean + off-bin '?')
        pw = PlotWindow(ar, win.an, pid, win.sm.rows[:4], win.undo, marker="Fsyl_02")
        pw.resize(1620, 820)
        pw.label_cb.setCurrentIndex(1)  # Allele + size
        pw.show()
        QApplication.processEvents()
        grab_annotated(
            pw,
            os.path.join(OUT_DIR, "02_electropherogram_plot.png"),
            callouts=[
                (1, 232, 20),    # Dye channel pills
                (2, 515, 20),    # Marker selector
                (3, 815, 116),   # Marker header strip & allele bins
                (4, 710, 165),   # Allele call badge above peak
                (5, 1480, 20),   # Navigation & Export Figure controls
            ],
        )
        pw.close()

        # 3. Main Window — Genotypes tab (showing Historical, Match, Edited, and Flagged rows)
        win.resize(1760, 690)
        win.tabs.setCurrentIndex(1)
        win.g_filter.setText("Paab_03")
        win.refresh_genotypes()
        win.gv.setColumnWidth(1, 210)
        win.gv.setColumnWidth(2, 145)
        QApplication.processEvents()
        grab_annotated(
            win,
            os.path.join(OUT_DIR, "03_genotypes_tab.png"),
            callouts=[
                (1, 610, 206),   # Instant filter bar
                (2, 1450, 186),  # Flagged & Historical mismatch toggles
                (3, 1410, 322),  # Historical reference comparison & Mismatch highlight
            ],
        )

        # 4. Size Match Editor (showing 500-nt Orange ladder + anomalous unlabelled 250 nt peak + ±0.5 nt band)
        sm = SizeMatchEditor(ar, win.an, pid, win.sm.rows)
        sm.resize(1260, 720)
        sm.list.setCurrentRow(0)
        sm.show()
        QApplication.processEvents()
        grab_annotated(
            sm,
            os.path.join(OUT_DIR, "04_size_match_editor.png"),
            callouts=[
                (1, 795, 32),    # SQ 1.00 calibration summary
                (2, 835, 185),   # Matched ladder peaks (emerald triangles + fragment sizes)
                (3, 835, 545),   # 4th-order polynomial residual curve inside ±0.5 nt green band
            ],
        )
        sm.close()

        # 5. Panel & Method Manager (selecting ForestSSR_Multiplex_v1!)
        lm = LibraryManager(ar, lambda: pid, tab=0)
        lm.resize(1180, 720)
        lm.pm._fill_tree(DEMO_PANEL_NAME)
        lm.show()
        QApplication.processEvents()
        grab_annotated(
            lm,
            os.path.join(OUT_DIR, "05_panel_manager.png"),
            callouts=[
                (1, 240, 64),    # Import Panels + Bins (.txt)
                (2, 205, 250),   # Kit / Panel tree (ForestSSR_Multiplex_v1)
                (3, 730, 215),   # Editable multi-dye Markers table
                (4, 835, 635),   # Shift Bins & Auto-Bin actions
            ],
        )
        lm.close()
        win.close()
    print(f"Screenshots written to {OUT_DIR}")


if __name__ == "__main__":
    main()
