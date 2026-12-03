"""Render high-DPI annotated screenshots of FragmentMapper for README.md.

Runs offscreen on real Identifiler .fsa test files (downloaded via tests/get_test_data.sh)
and writes clean callout-annotated PNG images into docs/images/.
"""
from __future__ import annotations

import json
import os
import sys
import tempfile

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from PIL import Image, ImageDraw, ImageFont
from PySide6.QtWidgets import QApplication, QWidget

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, ROOT)

from fragmentmapper.core.archive import Archive
from fragmentmapper.core.panels import load_genemapper_kit
from fragmentmapper.core.project import ProjectAnalyser
from fragmentmapper.core.tables import read_genotype_table, write_genotype_table
from fragmentmapper.gui.library import LibraryManager
from fragmentmapper.gui.main_window import MainWindow
from fragmentmapper.gui.plotwindow import PlotWindow
from fragmentmapper.gui.sizematch import SizeMatchEditor
from fragmentmapper.gui.theme import apply_macos_pubr_theme

DATA_DIR = os.path.join(ROOT, "tests", "data")
OUT_DIR = os.path.join(ROOT, "docs", "images")


def _badge_font(size: int = 15):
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
    if not os.path.isdir(DATA_DIR):
        raise SystemExit("Run `bash tests/get_test_data.sh` before generating screenshots.")
    os.makedirs(OUT_DIR, exist_ok=True)

    with tempfile.TemporaryDirectory() as tmpdir:
        db_path = os.path.join(tmpdir, "FragmentMapper_LabArchive.sqlite")
        ar = Archive(db_path)

        for kit_p, kit_b in (
            ("AmpFLSTR_Panels_v1.txt", "AmpFLSTR_Bins_v1.txt"),
            ("Promega_Panels_v1.txt", "Promega_Bins_v1.txt"),
        ):
            for p in load_genemapper_kit(os.path.join(DATA_DIR, kit_p), os.path.join(DATA_DIR, kit_b)):
                ar.save_panel(p)

        ar.create_project("2025_Beech_SSR_Survey")
        ar.create_project("2026_Spruce_Provenance")
        pid = ar.create_project("Run_2026_12_Validation")

        # Use the 4 genuine 5-dye ABI Identifiler .fsa runs from seqinr
        sids = []
        for fn in sorted(os.listdir(DATA_DIR)):
            if fn.endswith(".fsa") and fn not in ("test.fsa", "samplefsa2ps.fsa"):
                sid, _ = ar.add_file(os.path.join(DATA_DIR, fn))
                if sid:
                    sids.append(sid)

        ar.add_to_project(
            pid,
            sids,
            panel="Identifiler_v1",
            size_standard="GS500(-250)LIZ",
            method="Microsatellite Default",
        )
        ProjectAnalyser(ar).analyse_project(pid)

        # Seed historical GeneMapper calls + one historical mismatch + one manual edit
        calls = ar.project_calls(pid)
        hist_file = os.path.join(tmpdir, "gm_historical.txt")
        write_genotype_table(
            [{**dict(r), **json.loads(r["call_json"]), "panel": r["panel"]} for r in calls],
            hist_file,
        )
        hist_rows = read_genotype_table(hist_file)
        for hr in hist_rows:
            if hr["marker"] == "D21S11" and "FAC321" in hr["sample_file"]:
                hr["alleles"] = ["29", "31.2"]  # illustrate historical mismatch row
                break
        ar.import_historical(hist_rows, "GeneMapper_v4_Export.txt")

        fac_rows = [r for r in ar.project_samples(pid) if "FAC321" in r["file_name"]]
        target_sid = fac_rows[0]["sample_id"]
        mc = ar.get_call(pid, target_sid, "D8S1179")
        if mc and mc.alleles:
            mc.alleles[0].allele = "13"
            mc.alleles[0].edited = True
            mc.comment = "Verified manual bin call"
            ar.edit_call(pid, target_sid, "Identifiler_v1", mc, "rename allele")

        app = QApplication.instance() or QApplication(sys.argv[:1])
        apply_macos_pubr_theme(app)

        # 1. Main Window — Samples tab
        win = MainWindow(ar)
        win.resize(1420, 680)
        win.open_project(pid)
        win.show()
        QApplication.processEvents()

        grab_annotated(
            win,
            os.path.join(OUT_DIR, "01_samples_tab.png"),
            callouts=[
                (1, 202, 232),   # Left Projects sidebar
                (2, 118, 42),    # Add Samples toolbar button
                (3, 224, 42),    # Green Analyze button
                (4, 1185, 290),  # Panel / Size Standard editable columns + Fill Down
                (5, 396, 152),   # Genotypes tab switch
            ],
        )

        # 2. Electropherogram Viewer (ggpubr style, stacked 4 samples, zoomed on D8S1179)
        pw = PlotWindow(ar, win.an, pid, win.sm.rows[:4], win.undo, marker="D8S1179")
        pw.resize(1640, 820)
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
                (4, 925, 165),   # Allele call pill above peak (blue = manually verified)
                (5, 1510, 20),   # Export Figure button
            ],
        )
        pw.close()

        # 3. Main Window — Genotypes tab (showing Historical, Match, Edited, and Comment columns clearly)
        win.resize(1760, 680)
        win.tabs.setCurrentIndex(1)
        win.g_filter.setText("1_FAC321")
        win.refresh_genotypes()
        win.gv.sortByColumn(4, win.gv.horizontalHeader().sortIndicatorOrder().AscendingOrder)
        win.gv.setColumnWidth(1, 175)
        win.gv.setColumnWidth(2, 130)
        QApplication.processEvents()
        grab_annotated(
            win,
            os.path.join(OUT_DIR, "03_genotypes_tab.png"),
            callouts=[
                (1, 610, 206),   # Instant filter bar
                (2, 1450, 186),  # Flagged & Historical mismatch toggles
                (3, 1460, 505),  # Pink Mismatch & Blue Manual-Edited rows with Historical comparison
            ],
        )

        # 4. Size Match Editor (on genuine 5-dye ABI GS500 LIZ sample -> SQ 1.00!)
        sm = SizeMatchEditor(ar, win.an, pid, win.sm.rows)
        sm.resize(1260, 720)
        sm.list.setCurrentRow(0)
        sm.show()
        QApplication.processEvents()
        grab_annotated(
            sm,
            os.path.join(OUT_DIR, "04_size_match_editor.png"),
            callouts=[
                (1, 725, 32),    # SQ 1.00 summary header
                (2, 835, 185),   # Matched ladder peaks (emerald triangles + fragment sizes)
                (3, 835, 545),   # 4th-order polynomial residual curve inside ±0.5 nt green band
            ],
        )
        sm.close()

        # 5. Panel & Method Manager (selecting Identifiler_v1!)
        lm = LibraryManager(ar, lambda: pid, tab=0)
        lm.resize(1180, 720)
        lm.pm._fill_tree("Identifiler_v1")
        lm.show()
        QApplication.processEvents()
        grab_annotated(
            lm,
            os.path.join(OUT_DIR, "05_panel_manager.png"),
            callouts=[
                (1, 290, 64),    # Import GeneMapper Panels + Bins
                (2, 185, 305),   # Kit / Panel tree (Identifiler_v1 selected)
                (3, 730, 195),   # Editable multi-dye Markers table
                (4, 835, 635),   # Shift Bins & Auto-Bin actions
            ],
        )
        lm.close()
        win.close()
    print(f"Screenshots written to {OUT_DIR}")


if __name__ == "__main__":
    main()
