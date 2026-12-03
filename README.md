<p align="center">
  <img src="docs/images/app_icon.png" alt="FragmentMapper Icon" width="128" />
</p>

<h1 align="center">FragmentMapper</h1>

<p align="center">
  <b>Open-source capillary-electrophoresis fragment analysis &amp; microsatellite genotyping for macOS, Windows, and Linux</b><br/>
  <i>Established desktop fragment-scoring workflow with a modern macOS interface and publication-ready <code>ggpubr</code> electropherograms — licence-free and offline-ready.</i>
</p>

---

## Overview

**FragmentMapper** reads capillary-electrophoresis fluorescence trace files (`.fsa`, `.hid`) directly and provides a streamlined desktop workflow (**Samples** &rarr; **Analyze** &rarr; **Samples Plot** &rarr; **Genotypes** &rarr; **Export**) alongside a scalable local archive and command-line batch engine.

- **Read-only raw data integrity:** Original `.fsa` / `.hid` trace files are opened strictly read-only and are never altered on disk.
- **High-capacity historical archive:** Indexes tens to hundreds of thousands of `.fsa` files in a single SQLite database without duplicating fluorescence trace arrays into memory.
- **Historical reference comparison:** Imports previously curated tab-delimited genotype tables and automatically highlights discrepancies (`Mismatch`) alongside newly called alleles.
- **Publication-ready figures:** `ggpubr`-styled stacked electropherograms and size-calibration diagnostics with one-click high-DPI **PNG** and **SVG** export.
- **Scriptable CLI:** Includes `fragmentmapper-cli` (`python -m fragmentmapper.cli`) for reproducible batch analysis on workstations, Linux servers, or HPC clusters.

> **Version status (`0.1.0`):** Functional first release verified on synthetic benchmark traces and public capillary-electrophoresis datasets. Before routine production scoring on new marker sets, follow the [Validation Protocol](#validation-before-production-use) below.

---

## Installation & Quick Start

FragmentMapper can be installed as a standalone desktop application (with its own application icon and zero external Python dependencies), launched directly via one-click scripts in this repository, or run from a Python environment.

### 1. Standalone Desktop Installers (macOS & Windows)

> [!NOTE]
> Compiled `.dmg` and `.exe` installers are large OS-specific binaries (`~90–120 MB`) and are therefore placed in `dist/` (git-ignored) or attached to **GitLab Releases / shared lab storage** rather than committed directly into Git source history. Because PyInstaller bundles native OS libraries, each installer is built once on its target operating system:
> - **Build on macOS:** Run `bash packaging/build_macos.sh` &rarr; creates `dist/FragmentMapper.app` and `dist/FragmentMapper-0.1.0-macos-<arch>.dmg`.
> - **Build on Windows:** Run `packaging\build_windows.bat` on any Windows 10/11 PC &rarr; creates `dist\FragmentMapper-0.1.0-Setup.exe` (with [Inno Setup](https://jrsoftware.org/isinfo.php)) or `dist\FragmentMapper-0.1.0-Windows-Portable.zip`.

Once distributed to lab workstations (via shared network drive or GitLab **Deploy &rarr; Releases**):

| Platform | Package | Installation Notes |
| :--- | :--- | :--- |
| **macOS** (Apple Silicon & Intel) | `FragmentMapper-0.1.0-macos-*.dmg` | 1. Open the `.dmg` image and drag **FragmentMapper** into **Applications**.<br>2. **First launch:** Because the bundle is not commercially notarised, **right-click** (or Control-click) **FragmentMapper** in Applications &rarr; select **Open** &rarr; confirm **Open**.<br>*(On macOS Sequoia 15+, if prompted, allow the app under **System Settings &rarr; Privacy & Security &rarr; Open Anyway**.)* Subsequent launches work normally from Applications or the Dock. |
| **Windows 10 / 11** | `FragmentMapper-0.1.0-Setup.exe` | 1. Run `FragmentMapper-0.1.0-Setup.exe` *(or extract the `-Windows-Portable.zip` archive)*.<br>2. **First launch:** If Windows SmartScreen appears, select **More info** &rarr; **Run anyway**.<br>3. Complete the setup wizard to add Desktop and Start Menu shortcuts. |

### 2. Direct Folder Launchers (No Installer Build Required)

On any workstation with Python 3.10+ (or `uv`) installed, FragmentMapper can be launched directly from a cloned or downloaded copy of this repository:

- **macOS:** Double-click **`Start_FragmentMapper_Mac.command`** *(first run automatically creates a local `.venv` environment and installs dependencies).*
- **Windows:** Double-click **`Start_FragmentMapper_Windows.bat`**.
- **Terminal / Cross-platform:**
  ```bash
  pip install -r requirements.txt
  python -m fragmentmapper
  ```

### 3. Built-in Demo Dataset (Offline Mock Data)

To explore every feature immediately without external `.fsa` files, click **Load Demo Project** in the left sidebar (or choose **File &rarr; Load Demo Project (Mock Data)**, `Ctrl+Shift+D` / `Cmd+Shift+D`). FragmentMapper synthesises and analyses **`Demo_Microsatellite_Run`** — an 8-locus, 4-dye microsatellite multiplex (`ForestSSR_Multiplex_v1`) across 8 `.fsa` trace files covering common scoring and quality-control cases:

- **Wells `A01–A02`:** Clean diploid heterozygotes and homozygotes (`Pass`, `SQ 1.00`).
- **Well `A03`:** Diploid sample paired with an intentional **Historical reference mismatch** (`Paab_03`) for testing concordance review.
- **Well `A04`:** Novel **off-bin microvariant (`?`)** at `Fsyl_02` (`194.14 bp`) for testing interactive allele assignment and bin editing.
- **Wells `A05–A06`:** Low-RFU / heterozygote imbalance (`LP`, `HB`) and detector saturation + spectral pull-up (`SP`) examples.
- **Wells `A07–A08`:** `Positive Control` reference genotype and `Negative Control` water blank (`NC`).

---

## Keyboard Shortcuts & Workflow Summary

| Step / Operation | Location in FragmentMapper | Shortcut |
| :--- | :--- | :--- |
| Create a new project | Left Sidebar &rarr; **+ New Project** (*File &rarr; New Project...*) | `Ctrl+N` / `Cmd+N` |
| Load offline mock demo project | Left Sidebar &rarr; **Load Demo Project** (*File &rarr; Load Demo Project (Mock Data)*) | `Ctrl+Shift+D` / `Cmd+Shift+D` |
| Add `.fsa` / `.hid` trace files | Toolbar &rarr; **+ Add Samples** (or *File &rarr; Add Folder to Project...*) | `Ctrl+K` / `Cmd+K` |
| Fill *Panel*, *Size Standard*, *Method* down rows | Select cells in **Samples** tab &rarr; **Fill Down** | `Ctrl+D` / `Cmd+D` |
| Run size calibration & allele calling | Green **&#9654; Analyze** button in toolbar | `Ctrl+R` / `Cmd+R` |
| Open stacked electropherograms | Toolbar &rarr; **Display Plots** (or **double-click** any sample / genotype row) | `Ctrl+L` / `Cmd+L` |
| Inspect / edit size-standard calibration | Toolbar &rarr; **Size Match Editor** | `Ctrl+M` / `Cmd+M` |
| Edit panels, allele bins, standards & methods | Toolbar &rarr; **Panel Manager** | `Ctrl+J` / `Cmd+J` |
| Search across archived `.fsa` runs | Toolbar &rarr; **Archive Browser** | `Ctrl+F` / `Cmd+F` |
| Step between markers in plot view | **Samples Plot** window | `←` / `→` |
| Undo / Redo manual allele edits | **Samples Plot** or *Edit* menu | `Ctrl+Z` / `Ctrl+Y` |
| Export genotypes table | Toolbar &rarr; **Export Genotypes Table** (tab-delimited `.txt`) | `Ctrl+E` / `Cmd+E` |

---

## Interface & Scoring Guide

### 1. Project Management & Sample Setup (`Samples` Tab)

![FragmentMapper Samples Tab](docs/images/01_samples_tab.png)

1. **Projects Sidebar:** Create, rename, or switch between scoring projects, or load the built-in **Demo Project**. The **Archive** summary card tracks total indexed `.fsa` trace files and imported historical reference calls.
2. **Add Samples (`Ctrl+K`):** Import individual `.fsa`/`.hid` files or scan run directories recursively. Duplicate files are identified automatically via SHA-1 hashes.
3. **Analyze (`Ctrl+R`):** Runs rolling-ball baseline subtraction, size-standard peak matching, Local Southern (or spline/polynomial) calibration, stutter filtering, and bin assignment.
4. **Editable Sample Settings & Fill Down (`Ctrl+D`):** Assign `Sample Type`, `Panel`, `Size Standard` (e.g. `Standard_500_Orange`, `Standard_500(-250)_Orange`, `Standard_600_Orange`), and `Analysis Method` across selected rows.
5. **Samples / Genotypes Views:** Toggle between sample-level sizing quality (`SQ`) and locus-level allele calls (`GQ`).

---

### 2. Interactive `ggpubr`-Styled Electropherograms (`Samples Plot`)

![FragmentMapper Electropherogram Viewer](docs/images/02_electropherogram_plot.png)

1. **Fluorescent Channel Toggles:** Show or hide individual dye channels (`B`, `G`, `Y`, `R`, `O`) with linked X-axis zoom across **1, 2, 4, 8, or 16 stacked sample panes**.
2. **Marker Navigation (`←` / `→`):** Select a marker from the dropdown (automatically isolating its dye channel and size window) or step across markers with the **Left / Right arrow keys** (`Ctrl+0` resets to full range).
3. **Marker Strips & Allele Bins:** Dye-accented marker range headers and vertical grey allele bin columns (lighter shading for virtual bins) span each trace.
4. **Interactive Manual Curation (`Right-Click` & `Double-Click`):**
   - **Right-click an allele call badge:** Delete the call, reassign it to any defined bin or custom microvariant label, set the locus to `No Call`, or restore the automatic call.
   - **Double-click or right-click an uncalled peak:** Add an allele call directly on that peak.
   - **Audit trail & Undo/Redo:** Manually edited calls are highlighted in soft blue, off-bin peaks display a red `?`, and every change supports full **Undo / Redo (`Ctrl+Z` / `Ctrl+Y`)** while recording user, timestamp, and before/after state in *Tools &rarr; Audit Trail*.
5. **Page Navigation & Figure Export:** Step across sample pages (`PageUp` / `PageDown`) or click **Export Figure...** to save a 2400 px publication PNG or vector SVG.

---

### 3. Genotype Review & Historical Reference Comparison (`Genotypes` Tab)

![FragmentMapper Genotypes Tab](docs/images/03_genotypes_tab.png)

1. **Real-Time Filter Bar:** Filter genotypes across large projects by sample name, file name, marker, allele, dye, or quality flag.
2. **Quality & Concordance Toggles:** Filter to **Flagged only (GQ < Pass)** to focus review on uncertain calls (`OB` off-bin, `HB` heterozygote imbalance, `LP` low peak, `XP` extra peaks, `SP` saturation, `PU` pull-up), or **Mismatches vs. Historical** when comparing against archived datasets.
3. **Historical Concordance Highlighting:** Imported reference tables populate the `Historical` and `Match` columns automatically, highlighting discrepancies in soft red (`Mismatch`) and manual edits in soft blue (`Manual`). Double-clicking any row opens the corresponding trace zoomed to that locus.

---

### 4. Internal Size-Standard Calibration (`Size Match Editor`)

![FragmentMapper Size Match Editor](docs/images/04_size_match_editor.png)

1. **Calibration Summary:** Reports matched standard peaks, sizing quality (`SQ`), and any unmatched ladder fragments.
2. **Interactive Standard Trace:** Displays the preprocessed size-standard channel with detected candidate peaks (grey circles) and assigned ladder sizes (green triangles). **Right-click any peak** to manually assign or remove a fragment length when primer peaks or artefacts affect automatic matching.
3. **4th-Order Polynomial Residual Plot:** Plots per-fragment residuals against a shaded **`±0.5 nt` tolerance band** so shifted fragments (such as the `250 nt` fragment in 500-nt ladders) are immediately apparent.

---

### 5. Marker Panels, Allele Bins & Analysis Methods (`Panel Manager`)

![FragmentMapper Panel Manager](docs/images/05_panel_manager.png)

1. **Import / Export Panel & Bin Definitions:** Reads and writes standard tab-delimited `*_Panels.txt` and `*_Bins.txt` files.
2. **Kit & Panel Tree:** Groups multiplex panels cleanly by kit or project series.
3. **Inline Marker Editing:** Edit dye assignments, bp ranges, repeat unit lengths, stutter ratios, and control alleles directly in the table.
4. **Bin Editing, Global Bin Shifting & Auto-Binning:** Add or remove bins, apply a constant bp offset (**Shift Bins...**) to account for run/polymer shifts, or empirically cluster bins (**Auto-Bin from Current Project...**) from project peak sizes. Dedicated tabs also configure custom **Size Standards** and **Analysis Methods** (per-dye RFU thresholds, ploidy `1–8`, smoothing, baseline window, stutter, and pull-up ratios).

---

## Archiving & Importing Existing Lab Data

```mermaid
flowchart LR
    INST["Capillary Genetic Analyzer<br/>(.fsa / .hid raw trace files)"] -->|"Read-only import<br/>(never modified)"| FM["FragmentMapper<br/>Desktop Application + SQLite Archive"]
    HIST["Existing Lab Panels, Bins<br/>&amp; Curated Genotype Tables"] -->|"Import *_Panels.txt,<br/>*_Bins.txt &amp; Genotypes .txt"| FM
    FM -->|"Export unmodified .fsa,<br/>*_Panels.txt, *_Bins.txt,<br/>Genotypes .txt"| DOWN["External Trace Tools /<br/>R &amp; Population Genetics Pipelines"]
```

### Recommended Archive Setup

1. **Bulk-index historical `.fsa` directories:** Use *File &rarr; Import Folder into Archive (Bulk)...* to index existing `.fsa` / `.hid` folders (~1.5 ms per file on local SSD; fluorescence arrays remain on disk and are decoded on demand). Query across all archived runs anytime via *Tools &rarr; Archive Browser (`Ctrl+F`)*.
2. **Import existing Panels & Bin Sets:** Export your laboratory's marker panels and bin sets as tab-delimited text (`*_Panels.txt` and `*_Bins.txt`) and load them via *Tools &rarr; Panel Manager &rarr; Import Panels + Bins (.txt)...*.
3. **Import Historical Curated Genotypes:** Import previously scored tab-delimited genotype tables (containing `Sample File` or `Sample Name`, `Marker`, and `Allele 1..n` columns) via *File &rarr; Import Historical Genotypes Table...* to retain historical calls alongside raw traces.

### File Format Support

| Data Type | File Format | Support in FragmentMapper |
| :--- | :--- | :--- |
| Raw electropherograms | `.fsa`, `.hid` | **Full (read-only)** — *File &rarr; Export Sample Files* copies byte-identical originals back out. |
| Marker panels & allele bins | `*_Panels.txt`, `*_Bins.txt` | **Supported** — imports & exports standard tab-delimited panel and bin definitions. |
| Genotype results tables | Tab-delimited `.txt` / `.tsv` | **Full** — imports flexible column layouts and exports `Allele / Size / Height / Peak Area` tables. |
| Proprietary binary project files | `.ser` (Java-serialised) | **Not supported** — curated calls are exchanged via open tab-delimited tables. |

---

## Command-Line Interface & Packaging

### Headless Batch Analysis (`fragmentmapper.cli`)

```bash
# 1. Score a folder of .fsa files and write a tab-delimited genotype table
python -m fragmentmapper.cli analyse \
    --panels Kit_Panels.txt \
    --bins Kit_Bins.txt \
    --panel MyPanel \
    --std "Standard_500(-250)_Orange" \
    -o genotypes.txt \
    run01/*.fsa

# 2. Inspect internal size-standard matching quality across a run
python -m fragmentmapper.cli sizing --std Standard_600_Orange run01/*.fsa

# 3. Bulk-index historical .fsa directories into a SQLite archive
python -m fragmentmapper.cli index --archive lab_archive.sqlite /Volumes/LabArchive/SSR_Runs

# 4. Generate an offline demo archive + synthetic .fsa trace files
python -m fragmentmapper.cli demo --archive demo.sqlite
```

### Building Standalone Installers & Running Tests

- **macOS (`.app` + `.dmg`):** `bash packaging/build_macos.sh`
- **Windows (`Setup.exe` or Portable `.zip`):** `packaging\build_windows.bat`
- **GitLab CI/CD (`.gitlab-ci.yml`):** Runs `pytest` automatically on every push and provides `package-linux`, `package-macos`, and `package-windows` jobs on `v*` tags or manual triggers.
- **Test suite & screenshot generation:**
  ```bash
  python -m pytest -v tests
  python packaging/generate_screenshots.py
  ```

---

## Algorithms, Data Storage & Validation

### Analytical Basis & Literature References

- **Trace File Decoding:** Reads binary directory entries (`DATA1–DATA4`, `DATA105–DATA106`, run metadata, and off-scale scan tags) from standard `.fsa` / `.hid` trace files.
- **Size Calibration:** Defaults to **Local Southern** — reciprocal size–mobility curves fitted locally through neighbouring triplets of standards and averaged across adjacent intervals (Southern, 1979; Elder & Southern, 1983). Global 2nd/3rd-order polynomials and interpolating cubic splines are also available.
- **Size Standard Definitions:** Includes 500-nt and 600-nt single-stranded ladder presets (`Standard_500_Orange`, `Standard_500(-250)_Orange`, `Standard_500_Red`, `Standard_500(-250)_Red`, `Standard_600_Orange`), plus full custom ladder creation in *Tools &rarr; Size Standards*.
- **Configurable Heuristics:** Dynamic-programming ladder matching with iterative cubic outlier refinement, `SQ` / `GQ` quality metrics (`0–1` scale), stutter filtering, spectral pull-up detection, and single-linkage auto-binning are open-source rules configurable under *Tools &rarr; Analysis Methods*.

1. Southern EM (1979). Measurement of DNA length by gel electrophoresis. *Analytical Biochemistry*, 100(2), 319–323.
2. Elder JK, Southern EM (1983). Measurement of DNA length by gel electrophoresis II: comparison of methods for relating mobility to fragment length. *Analytical Biochemistry*, 128(1), 227–231. doi:10.1016/0003-2697(83)90369-X
3. Covarrubias-Pazaran G, Diaz-Garcia L, Schlautman B, Salazar W, Zalapa J (2016). Fragman: an R package for fragment analysis. *BMC Genetics*, 17, 62. doi:10.1186/s12863-016-0365-6

### Validation Before Production Use

1. Select **&ge; 100 `.fsa` samples** previously curated across multiple plates and marker panels in your laboratory.
2. Import the `.fsa` files, your `*_Panels.txt` / `*_Bins.txt` definitions, and your curated reference genotypes table.
3. Run **Analyze**, open the **Genotypes** tab, and enable **Mismatches vs. Historical** to evaluate per-locus concordance and apply any systematic bin offsets (**Shift Bins...**) if required.

### Archive Storage Note

By default, FragmentMapper stores its index at `~/FragmentMapper/archive.sqlite` (configurable under *File &rarr; Change Archive Location...* or via `FRAGMENTMAPPER_ARCHIVE`). SQLite's rollback journal (`DELETE` mode) is enabled so an archive file can reside on a network share for **single-user-at-a-time** access; for concurrent multi-workstation editing, maintain per-project or per-workstation `.sqlite` archives (and exchange tab-delimited genotype tables) until a central PostgreSQL backend is added.

---

## Repository Structure

```text
fragmentmapper/
├── fragmentmapper/              # Main Python package
│   ├── __main__.py              # Desktop GUI entry point (`python -m fragmentmapper`)
│   ├── cli.py                   # Headless CLI (`python -m fragmentmapper.cli`)
│   ├── core/                    # GUI-independent trace reader, sizing, allele caller, mock generator, SQLite archive
│   ├── gui/                     # PySide6 + PyQtGraph macOS/ggpubr desktop interface
│   └── resources/               # Bundled runtime app icon
├── packaging/                   # PyInstaller spec, macOS .dmg & Windows Setup.exe builders, icon & screenshot scripts
├── docs/images/                 # High-DPI annotated documentation screenshots & app icon
├── icon/                        # Original high-resolution FragmentMapper artwork
├── tests/                       # Self-contained core & headless GUI pytest suite
├── Start_FragmentMapper_Mac.command
├── Start_FragmentMapper_Windows.bat
├── .gitlab-ci.yml               # GitLab CI/CD test & multi-OS installer pipeline
├── pyproject.toml
└── requirements.txt
```

---

## License

Released under the [MIT License](LICENSE).

*FragmentMapper is an independent open-source software project and is not affiliated with or endorsed by any commercial instrument or software manufacturer.*
