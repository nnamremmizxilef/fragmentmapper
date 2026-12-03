<p align="center">
  <img src="docs/images/app_icon.png" alt="FragmentMapper Icon" width="128" />
</p>

<h1 align="center">FragmentMapper</h1>

<p align="center">
  <b>Open-source capillary-electrophoresis fragment analysis &amp; microsatellite genotyping for macOS, Windows, and Linux</b><br/>
  <i>A familiar GeneMapper-style workflow with a modern macOS desktop interface and publication-ready <code>ggpubr</code> electropherograms — licence-free and offline-ready.</i>
</p>

---

## Overview

**FragmentMapper** reads Applied Biosystems ABIF raw capillary-electrophoresis trace files (`.fsa`, `.hid`) directly and reproduces the established **GeneMapper** scoring workflow (**Samples** &rarr; **Analyze** &rarr; **Samples Plot** &rarr; **Genotypes** &rarr; **Export**), so laboratory technicians can transition with minimal retraining.

- **Read-only raw data safety:** Original `.fsa` / `.hid` files are never modified and remain 100% compatible with Applied Biosystems software at all times.
- **High-capacity historical archive:** Indexes tens to hundreds of thousands of `.fsa` files in a lightweight SQLite database without duplicating fluorescence arrays into memory.
- **Historical GeneMapper comparison:** Imports previously exported GeneMapper genotype tables and automatically highlights discrepancies (`Mismatch`) alongside new calls.
- **Publication-ready figures:** `ggpubr`-styled stacked electropherograms and size-calibration plots with one-click high-DPI **PNG** and **SVG** export.
- **Scriptable CLI:** Includes `fragmentmapper-cli` (`python -m fragmentmapper.cli`) for headless batch scoring on Linux servers or HPC clusters.

> **Version status (`0.1.0`):** Functional first release tested on public ABIF STR datasets (`seqinr` / Biopython). Before routine production scoring on your laboratory's markers, follow the [Validation Before Production Use](#validation-before-production-use) checklist below.

---

## Easy Installation for Laboratory Technicians

You can run FragmentMapper either as a **standalone desktop app** (with its own icon in Applications / Start Menu — no Python or terminal commands needed) or via the **one-click launcher** directly from this folder.

### Option A — Standalone Installer (Recommended for Lab Computers)

Ask your lab administrator for the latest installer built from this GitLab repository (or download it from GitLab **Build &rarr; Artifacts** on tagged releases):

| Operating System | Installer File | How to Install & Launch |
| :--- | :--- | :--- |
| **macOS** (Apple Silicon & Intel) | `FragmentMapper-0.1.0-macos-*.dmg` | 1. Double-click the `.dmg` file and drag **FragmentMapper** into **Applications**.<br>2. **First launch only:** Because the app is not commercially Apple-notarised, **right-click** (or Control-click) **FragmentMapper** in Applications &rarr; click **Open** &rarr; confirm **Open**.<br>*(On macOS Sequoia 15+, if blocked, open **System Settings &rarr; Privacy & Security**, scroll down, and click **Open Anyway**.)* After the first launch, open normally from Applications or the Dock. |
| **Windows 10 / 11** | `FragmentMapper-0.1.0-Setup.exe` | 1. Double-click `FragmentMapper-0.1.0-Setup.exe`.<br>2. **First launch only:** If Windows SmartScreen appears, click **More info** &rarr; **Run anyway**.<br>3. Leave **Create a desktop shortcut** checked and click **Install**. Launch anytime from the Desktop or Start Menu icon. |

### Option B — Quick Double-Click Launch from Folder (No Installer Needed)

If you downloaded or cloned this folder directly onto a Mac or Windows PC with Python 3.10+ installed:

- **On macOS:** Double-click **`Start_FragmentMapper_Mac.command`** in the `fragmentmapper` folder. *(First launch automatically sets up a local environment in ~20 seconds, then opens FragmentMapper.)*
- **On Windows:** Double-click **`Start_FragmentMapper_Windows.bat`** in the `fragmentmapper` folder.

### Try It Immediately Without Your Own `.fsa` Files (Built-in Mock Data)

Once FragmentMapper opens, click **Load Demo Project** in the left sidebar (or choose **File &rarr; Load Demo Project (Mock Data)**, `Ctrl+Shift+D` / `Cmd+Shift+D`). Completely offline, FragmentMapper generates and scores **`Demo_Microsatellite_Run`** — an 8-locus, 4-dye microsatellite multiplex (`ForestSSR_Multiplex_v1`) with 8 synthetic ABIF `.fsa` trace files covering every routine scoring scenario:

- **Wells `A01–A02`:** Clean diploid heterozygotes and homozygotes (`Pass`, `SQ 1.00`).
- **Well `A03`:** Clean sample with an intentional **Historical GeneMapper mismatch** (`Paab_03`) for testing *Mismatches vs. Historical*.
- **Well `A04`:** Novel **off-bin microvariant (`?`)** at `Fsyl_02` for practicing right-click manual allele assignment or bin creation.
- **Wells `A05–A06`:** Low-RFU / heterozygote imbalance (`LP`, `HB`) and CCD saturation + spectral pull-up (`SP`) examples for QC review.
- **Wells `A07–A08`:** `Positive Control` reference genotype and `Negative Control` water blank (`NC`).

---

## Quick Reference: GeneMapper &rarr; FragmentMapper

| Task in GeneMapper | Equivalent in FragmentMapper | Shortcut |
| :--- | :--- | :--- |
| *File &rarr; New Project* | Left Sidebar &rarr; **+ New Project** (or *File &rarr; New Project...*) | `Ctrl+N` / `Cmd+N` |
| *(Training / evaluation run)* | Left Sidebar &rarr; **Load Demo Project** (*File &rarr; Load Demo Project (Mock Data)*) | `Ctrl+Shift+D` / `Cmd+Shift+D` |
| *File &rarr; Add Samples to Project* | Toolbar &rarr; **+ Add Samples** (or *File &rarr; Add Folder to Project...*) | `Ctrl+K` / `Cmd+K` |
| Set *Panel*, *Size Standard*, *Method* + Fill Down | Click cell dropdowns in **Samples** tab, select column range &rarr; **Fill Down** | `Ctrl+D` / `Cmd+D` |
| Green **Analyze** button | Green **&#9654; Analyze** button in toolbar | `Ctrl+R` / `Cmd+R` |
| *Display Plots* | Toolbar &rarr; **Display Plots** (or **double-click** any sample / genotype row) | `Ctrl+L` / `Cmd+L` |
| *Size Match Editor* | Toolbar &rarr; **Size Match Editor** | `Ctrl+M` / `Cmd+M` |
| *Panel Manager* | Toolbar &rarr; **Panel Manager** (*Panels & Bins*, *Size Standards*, *Methods*) | `Ctrl+J` / `Cmd+J` |
| Quality badges (*SQ* / *GQ*) | Green check (`Pass`), Amber triangle (`Check`), Red cross (`Low`) | — |
| *File &rarr; Export Table* | Toolbar &rarr; **Export Genotypes Table** (GeneMapper tab-delimited `.txt`) | `Ctrl+E` / `Cmd+E` |

---

## Illustrated Tour of Functions

### 1. Project Management & Sample Setup (`Samples` Tab)

![FragmentMapper Samples Tab](docs/images/01_samples_tab.png)

1. **Projects Sidebar:** Create, switch between, or organise scoring projects. The bottom **Archive** card shows the active SQLite archive and total indexed `.fsa` files + historical GeneMapper calls.
2. **Add Samples (`Ctrl+K`):** Add individual `.fsa`/`.hid` files or recursively import entire run folders. Duplicate files are automatically detected via SHA-1 checksums.
3. **Analyze (`Ctrl+R`):** Runs baseline subtraction, internal size-standard matching, Local Southern (or spline/polynomial) calibration, stutter filtering, and automatic allele binning.
4. **Editable Sample Columns & Fill Down (`Ctrl+D`):** Assign `Sample Type`, `Panel`, `Size Standard` (e.g. `GS500LIZ`, `GS500(-250)LIZ`, `GS600LIZ_v2`), and `Analysis Method`. Select cells down a column and press **Fill Down (`Ctrl+D`)** just like in GeneMapper.
5. **Samples / Genotypes Tabs:** Switch seamlessly between sample-level quality (`SQ`) and marker-by-marker allele calls (`GQ`).

---

### 2. Interactive `ggpubr`-Styled Electropherograms (`Samples Plot`)

![FragmentMapper Electropherogram Viewer](docs/images/02_electropherogram_plot.png)

1. **Fluorescent Dye Toggles:** Show or hide individual dye channels (`B`, `G`, `Y`, `R`, `O`) with synchronized X-axes across **1, 2, 4, 8, or 16 stacked sample panes**.
2. **Marker Navigation (`←` / `→`):** Jump directly to a marker window (automatically isolating that marker's dye channel and bp range) or step through markers rapidly with the **Left / Right arrow keys**. Press `Ctrl+0` for full-range view.
3. **Marker Strips & Allele Bins:** Clean dye-tinted marker header bars and vertical grey allele bin columns (lighter shading for virtual bins) span each trace.
4. **Interactive Manual Scoring (`Right-Click` & `Double-Click`):**
   - **Right-click an allele badge:** Delete the allele call, rename it to any bin in the marker (or a custom off-ladder microvariant), clear the marker (`No Call`), or restore the automatic call.
   - **Double-click or right-click an uncalled peak:** Add an allele call directly on that peak.
   - **Visual audit cues:** Manually curated calls are tinted soft blue; off-bin calls show a red `?`; every edit supports full **Undo / Redo (`Ctrl+Z` / `Ctrl+Y`)** and is logged with timestamp and username in *Tools &rarr; Audit Trail*.
5. **Page Navigation & Publication Export:** Step through multi-plate sample pages (`PageUp` / `PageDown`) or click **Export Figure...** to save a 2400 px publication-ready PNG or vector SVG.

---

### 3. Genotype Review & Historical GeneMapper Comparison (`Genotypes` Tab)

![FragmentMapper Genotypes Tab](docs/images/03_genotypes_tab.png)

1. **Instant Search Bar:** Filter thousands of called genotypes in real time by sample name, file name, marker, allele, dye, or quality flag.
2. **One-Click QC Filters:** Toggle **Flagged only (GQ < Pass)** to review only uncertain calls (`OB` off-bin, `HB` heterozygote imbalance, `LP` low peak, `XP` extra peaks, `SP` saturation, `PU` pull-up), or **Mismatches vs. Historical** when validating against past GeneMapper exports.
3. **Side-by-Side Historical Verification:** Imported GeneMapper tables populate the `Historical` and `Match` columns automatically. Disagreements are highlighted in soft red (`Mismatch`), while manually curated calls are marked `Manual` with editable technician comments. Double-clicking any row opens the electropherogram zoomed directly onto that sample and marker.

---

### 4. Internal Size Standard Calibration (`Size Match Editor`)

![FragmentMapper Size Match Editor](docs/images/04_size_match_editor.png)

1. **Calibration Summary:** Displays matched fragment count, sizing quality (`SQ`), and any unmatched size-standard peaks (e.g. primer-masked low fragments).
2. **Interactive Ladder Trace:** Shows the preprocessed LIZ/ROX channel with candidate peaks (grey dots) and matched standard fragments (green triangles + nominal sizes in nt). **Right-click any peak** to manually assign or remove a fragment size when primer dimers or pull-up disturb automatic matching.
3. **4th-Order Residual Diagnostic Plot:** Displays per-fragment residuals against a shaded **`±0.5 nt` tolerance band** so anomalous peaks (such as the classic `250 nt` GS500 fragment) are immediately visible.

---

### 5. Marker Panels, Allele Bins & Analysis Methods (`Panel Manager`)

![FragmentMapper Panel Manager](docs/images/05_panel_manager.png)

1. **Import / Export GeneMapper Kits:** Directly imports and exports GeneMapper `*_Panels.txt` and `*_Bins.txt` files.
2. **Kit & Panel Hierarchy:** Organises multiplex panels cleanly by chemistry kit.
3. **Direct Marker Editing:** Edit dye channels, min/max bp ranges, repeat unit lengths, stutter ratios, and control alleles inline.
4. **Bin Curation, Global Bin Shifting & Auto-Binning:** Add/delete bins, apply a uniform bp offset (**Shift Bins...**) to compensate for instrument/polymer shifts, or automatically cluster allele bins (**Auto-Bin from Current Project...**) from empirical project peaks. Separate tabs also let you customise **Size Standards** and **Analysis Methods** (per-dye RFU thresholds, ploidy `1–8`, smoothing, baseline window, stutter & pull-up ratios).

---

## Migrating Historical GeneMapper Data & ABI Compatibility

```mermaid
flowchart LR
    ABI["ABI Genetic Analyzer<br/>(.fsa / .hid raw traces)"] -->|"Read-only import<br/>(never modified)"| FM["FragmentMapper<br/>Local Desktop App + SQLite Archive"]
    GM_OLD["Existing GeneMapper<br/>Panels, Bins &amp; Exported Tables"] -->|"Import *_Panels.txt,<br/>*_Bins.txt &amp; Genotypes .txt"| FM
    FM -->|"Export unmodified .fsa,<br/>*_Panels.txt, *_Bins.txt,<br/>Genotypes .txt"| ABI_OUT["ABI / GeneMapper /<br/>Downstream R &amp; Population Genetics"]
```

### Recommended Migration Steps (While You Still Have GeneMapper Access)

1. **Index all historical `.fsa` folders:** Use *File &rarr; Import Folder into Archive (Bulk)...* to index decades of `.fsa` / `.hid` files (~1.5 ms per file on local SSD; traces stay on disk and are loaded on demand). Search across all runs anytime via *Tools &rarr; Archive Browser (`Ctrl+F`)*.
2. **Export Panels & Bin Sets from GeneMapper:** In GeneMapper's *Panel Manager*, choose *File &rarr; Export Panels* and *Export Bin Sets*, then load them in FragmentMapper via *Tools &rarr; Panel Manager &rarr; Import GeneMapper Panels + Bins...*.
3. **Export Historical Scored Genotypes:** GeneMapper stores manual allele edits inside proprietary Java-serialised `.ser` project files rather than inside `.fsa` files. Export your historical project **Genotypes Tables** as tab-delimited `.txt` files from GeneMapper and import them via *File &rarr; Import GeneMapper Genotypes Table (Historical)...*.

### Applied Biosystems Format Compatibility Summary

| Data Type | ABI / GeneMapper Format | Compatibility in FragmentMapper |
| :--- | :--- | :--- |
| Raw electropherograms | `.fsa`, `.hid` (ABIF) | **Full (read-only)** — *File &rarr; Export Sample Files* copies byte-identical originals back out. |
| Marker panels & allele bins | `*_Panels.txt`, `*_Bins.txt` | **Supported** — imports & writes GeneMapper v3.x tab-delimited format *(verify once on your GeneMapper version before relying on round-trip re-import)*. |
| Genotype results tables | Tab-delimited `.txt` / `.tsv` | **Full** — imports arbitrary GeneMapper column orders and exports standard `Allele / Size / Height / Peak Area` tables. |
| Complete analysed projects | `.ser` (Java-serialised) | **Not supported** — corrected genotypes exchange via tab-delimited tables rather than `.ser` binaries. |

---

## Command-Line Interface & Developer Setup

### Running from Source (Developers / Bioinformaticians)

Requires **Python &ge; 3.10** (or [`uv`](https://docs.astral.sh/uv/)):

```bash
pip install -r requirements.txt
python -m fragmentmapper
```

### Headless Batch Analysis (`fragmentmapper.cli`)

Run reproducible scoring or archive indexing on Linux servers or HPC clusters without opening a GUI:

```bash
# 1. Score a folder of .fsa files and write a GeneMapper-compatible genotype table
python -m fragmentmapper.cli analyse \
    --panels Kit_Panels.txt \
    --bins Kit_Bins.txt \
    --panel MyPanel \
    --std "GS500(-250)LIZ" \
    -o genotypes.txt \
    run01/*.fsa

# 2. Check internal size-standard matching quality across a run
python -m fragmentmapper.cli sizing --std GS600LIZ_v2 run01/*.fsa

# 3. Bulk-index historical .fsa directories into a SQLite archive
python -m fragmentmapper.cli index --archive lab_archive.sqlite /Volumes/LabArchive/SSR_Runs

# 4. Generate an offline demo archive + synthetic .fsa trace files
python -m fragmentmapper.cli demo --archive demo.sqlite
```

### Building Standalone Installers Locally or via GitLab CI

- **macOS (`.app` + `.dmg`):**
  ```bash
  bash packaging/build_macos.sh
  ```
  Produces `dist/FragmentMapper.app` and `dist/FragmentMapper-0.1.0-macos-<arch>.dmg`.
- **Windows (`Setup.exe` or Portable `.zip`):**
  ```bat
  packaging\build_windows.bat
  ```
  Produces `dist\FragmentMapper-0.1.0-Setup.exe` (when [Inno Setup](https://jrsoftware.org/isinfo.php) `iscc` is on `PATH`) or a portable `.zip` bundle.
- **GitLab CI/CD (`.gitlab-ci.yml`):** Automatically runs the full `pytest` suite on every push, and provides `package-linux`, `package-macos`, and `package-windows` build jobs on `v*` version tags or manual pipeline triggers.

### Running Automated Tests & Regenerating Screenshots

```bash
bash tests/get_test_data.sh              # fetches public seqinr + Biopython ABIF reference files
python -m pytest -v tests                # runs core + headless Qt GUI test suites
python packaging/generate_screenshots.py # regenerates docs/images/*.png
```

---

## Algorithms, Data Storage & Validation

### Analytical Basis & Literature References

- **ABIF Parsing:** Follows Applied Biosystems' *ABIF File Format Specification* (2006/2009).
- **Size Calibration:** Defaults to **Local Southern** — reciprocal size–mobility curves fitted locally through neighbouring triplets of standards and averaged across adjacent intervals (Southern, 1979; Elder & Southern, 1983), matching standard forensic and microsatellite practice. Global 2nd/3rd-order polynomials and interpolating cubic splines are also selectable.
- **Size Standard Definitions:** Built-in fragment definitions (`GS500LIZ`, `GS500(-250)LIZ`, `GS500ROX`, `GS500(-250)ROX`, `GS600LIZ_v2`) follow Thermo Fisher product specifications; `GS500(-250)` excludes the anomalously migrating `250 nt` fragment.
- **Configurable Heuristics:** Dynamic-programming ladder matching with robust cubic refinement, `SQ` / `GQ` quality scoring (`0–1` scale, inspired by but not numerically identical to GeneMapper's proprietary PQVs), stutter filtering, spectral pull-up flagging, and single-linkage auto-binning are transparent, open-source heuristics adjustable in *Tools &rarr; Analysis Methods*.

1. Southern EM (1979). Measurement of DNA length by gel electrophoresis. *Analytical Biochemistry*, 100(2), 319–323.
2. Elder JK, Southern EM (1983). Measurement of DNA length by gel electrophoresis II: comparison of methods for relating mobility to fragment length. *Analytical Biochemistry*, 128(1), 227–231. doi:10.1016/0003-2697(83)90369-X
3. Charif D, Lobry JR (2007). SeqinR 1.0-2: a contributed package to the R project for statistical computing devoted to biological sequences retrieval and analysis. *Structural Approaches to Sequence Evolution*, Springer, 207–232.

### Validation Before Production Use

1. Select **&ge; 100 historical `.fsa` samples** previously scored and curated in GeneMapper across several plates and marker panels.
2. Import the `.fsa` files, your exported `*_Panels.txt` / `*_Bins.txt`, and the exported GeneMapper genotypes table.
3. Click **Analyze**, open the **Genotypes** tab, and check **Mismatches vs. Historical** to inspect marker-by-marker concordance and apply small systematic bin offsets (**Shift Bins...**) if required.

### Archive Storage Note

By default, FragmentMapper stores its index in `~/FragmentMapper/archive.sqlite` (changeable via *File &rarr; Change Archive Location...* or `FRAGMENTMAPPER_ARCHIVE`). SQLite's rollback journal (`DELETE` mode) is used so an archive file can reside on a network share for **single-user-at-a-time** access; however, multiple technicians should not write to the exact same `.sqlite` file simultaneously over a network filesystem — give each workstation its own project archive (and exchange scored tables) until a central PostgreSQL backend is added.

---

## Repository Structure

```text
fragmentmapper/
├── fragmentmapper/              # Main Python package
│   ├── __main__.py              # Desktop GUI entry point (`python -m fragmentmapper`)
│   ├── cli.py                   # Headless CLI (`python -m fragmentmapper.cli`)
│   ├── core/                    # GUI-independent ABIF parser, sizing, allele caller, SQLite archive
│   ├── gui/                     # PySide6 + PyQtGraph macOS/ggpubr desktop interface
│   └── resources/               # Bundled runtime app icon
├── packaging/                   # PyInstaller spec, macOS .dmg & Windows Setup.exe builders, icon & screenshot scripts
├── docs/images/                 # High-DPI annotated documentation screenshots & app icon
├── icon/                        # Original high-resolution FragmentMapper artwork
├── tests/                       # Core + headless GUI pytest suite & reference data fetcher
├── Start_FragmentMapper_Mac.command
├── Start_FragmentMapper_Windows.bat
├── .gitlab-ci.yml               # GitLab CI/CD test & multi-OS installer pipeline
├── pyproject.toml
└── requirements.txt
```

---

## License & Disclaimer

Released under the [MIT License](LICENSE).

*FragmentMapper is an independent open-source project and is not affiliated with or endorsed by Thermo Fisher Scientific. GeneMapper, GeneScan, LIZ, ROX, Identifiler, and Applied Biosystems are trademarks of Thermo Fisher Scientific.*
