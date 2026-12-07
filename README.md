<p align="center">
  <img src="docs/images/app_icon.png" alt="FragmentMapper Icon" width="120" />
</p>

<h1 align="center">FragmentMapper</h1>

<p align="center">
  <b>Capillary-electrophoresis fragment analysis &amp; microsatellite genotyping for macOS, Windows, and Linux</b><br/>
  <i>Fast interactive trace scoring, internal size-standard calibration, multiplex panel management, searchable run archiving, and print-ready reporting — licence-free and offline.</i><br/><br/>
  <a href="https://github.com/nnamremmizxilef/fragmentmapper/releases/latest"><b>&#11015;&#65039; Download Installers (macOS &amp; Windows)</b></a>
  &nbsp;&middot;&nbsp;
  <a href="docs/FragmentMapper_Manual.pdf"><b>&#128214; Full User Manual (PDF)</b></a>
  &nbsp;&middot;&nbsp;
  <a href="https://github.com/nnamremmizxilef/fragmentmapper/issues"><b>&#128027; Report a Bug / Request a Feature</b></a>
</p>

---

## What FragmentMapper Does

**FragmentMapper** is a desktop application and command-line toolkit for scoring capillary-electrophoresis fluorescence traces (`.fsa` and `.hid` files), such as microsatellite (SSR / STR) and presence-absence (AFLP) runs.

- **Non-destructive raw data handling:** Original `.fsa` and `.hid` trace files are opened strictly **read-only** and are never modified on disk.
- **Fast interactive electropherograms:** Inspect stacked multi-dye traces or split channels into individual dye panes, pan and zoom smoothly across large sample sets, edit allele calls and bin/marker boundaries directly on the trace, and track your progress with synced **Reviewed** bookmarks.
- **Reliable size-standard calibration:** Automatic dynamic-programming ladder matching with Local Southern, cubic spline, and polynomial calibration curves, backed by an interactive **Size Match Editor** for inspecting residuals and curating difficult traces.
- **Unified Export & Print Studio:** Style multi-pane electropherograms, customize sample/file names, format Long or Wide (locus-matrix) genotype tables, and export or print complete multi-page **PDF / HTML Analysis Reports** directly.
- **Searchable local archive:** Index large multi-year collections of `.fsa` and `.hid` files in a lightweight SQLite database and search runs by sample, plate, run date, marker, allele range, or quality flag.

---

## Installation & Launching

FragmentMapper can be installed as a standalone desktop application (bundling Python and all libraries inside the app), launched directly from this folder, or run from the command line.

### Option A — Standalone Desktop Installers (macOS, Windows & Linux)

Download the latest pre-built packages from [**GitHub Releases**](https://github.com/nnamremmizxilef/fragmentmapper/releases/latest):

| Platform | Installer / Package | Setup Instructions |
| :--- | :--- | :--- |
| **macOS** (Apple Silicon) | `FragmentMapper-0.2.1-macos-arm64.dmg` | 1. Double-click the `.dmg` file and drag **FragmentMapper** into **Applications**.<br>2. **First launch only:** Because the app is not commercially Apple-notarised, **right-click** (or Control-click) **FragmentMapper** in Applications &rarr; click **Open** &rarr; confirm **Open**.<br>*(On macOS Sequoia 15+, if blocked, open **System Settings &rarr; Privacy & Security**, scroll down, and click **Open Anyway**.)* After the first launch, open normally from Applications or the Dock. |
| **Windows 10 / 11** | `FragmentMapper-0.2.1-Setup.exe` | 1. Double-click `FragmentMapper-0.2.1-Setup.exe` *(or extract `FragmentMapper-0.2.1-Windows-Portable.zip`)*.<br>2. **First launch only:** If Windows SmartScreen appears, click **More info** &rarr; **Run anyway**.<br>3. Complete the installer to add Desktop and Start Menu shortcuts. |
| **Linux** (`x86_64`) | `FragmentMapper-0.2.1-Linux-x86_64.tar.gz` | Extract with `tar -xzf FragmentMapper-0.2.1-Linux-x86_64.tar.gz` and run `./FragmentMapper/FragmentMapper`. |

<details>
<summary>Building installers locally from source (for developers)</summary>

- **macOS:** `bash packaging/build_macos.sh` &rarr; writes `dist/FragmentMapper.app` and `dist/FragmentMapper-<version>-macos-<arch>.dmg`.
- **Windows:** `packaging\build_windows.bat` &rarr; writes `dist\FragmentMapper-<version>-Setup.exe` (or Portable `.zip`).
- **Linux:** `python packaging/make_icons.py && python -m PyInstaller packaging/fragmentmapper.spec --noconfirm` &rarr; writes `dist/FragmentMapper/`.

</details>

### Offline Operation & Optional Update Checks (`Help` &rarr; `Check for Updates...`)

FragmentMapper runs **100% offline** with zero background telemetry or startup network calls — suitable for air-gapped laboratory workstations. When an internet connection is available and you want to check for a newer version, click **`Help` &rarr; `Check for Updates...`** (or the **`Check for Updates...`** button inside *About FragmentMapper*):

- Checks the latest release on [GitHub](https://github.com/nnamremmizxilef/fragmentmapper/releases) only when explicitly requested, displaying release notes and the matching installer for your OS (`Setup.exe` / Portable `.zip` on Windows, `.dmg` on macOS).
- Clicking **`Download & Install Update`** streams the installer with live progress & cancel support and launches it cleanly (source checkouts also offer one-click fast-forward **`Update via Git Pull`**).

### Option B — Direct Folder Launchers (From Cloned Repository)

If Python 3.10+ (or `uv`) is installed on your computer, you can run FragmentMapper directly without building an installer:

- **macOS:** Double-click **`Start_FragmentMapper_Mac.command`** *(automatically sets up `.venv` on first launch)*.
- **Windows:** Double-click **`Start_FragmentMapper_Windows.bat`**.
- **Terminal (macOS / Linux / Windows):**
  ```bash
  pip install -r requirements.txt
  python -m fragmentmapper
  ```

### Try It Immediately with the Built-In Demo Dataset

No `.fsa` files on hand yet? Click **Load Demo Project** in the left sidebar (`Ctrl+Shift+D` / `Cmd+Shift+D`). FragmentMapper generates and scores **`Demo_Microsatellite_Run`** — 8 synthetic `.fsa` trace files across an 8-locus, 4-dye microsatellite panel (`ForestSSR_Multiplex_v1`) designed to demonstrate every real-world scenario:

- **`A01–A02`:** Clean diploid heterozygotes and homozygotes (`Pass`, `SQ 1.00`).
- **`A03`:** Sample with an intentional **Historical reference mismatch** at `Paab_03` (`126/135` vs historical `126/138`).
- **`A04`:** Novel **off-bin microvariant (`?`)** at `Fsyl_02` (`194.14 bp`) for practicing manual scoring or adding a new bin.
- **`A05–A06`:** Low peak height / heterozygote imbalance (`LP`, `HB`) and detector saturation + spectral pull-up (`SP`).
- **`A07–A08`:** `Positive Control` reference tree and `Negative Control` water blank (`NC`).

---

## Step-by-Step Workflow in 5 Minutes

1. **Create a Project & Add Samples:** Click **+ New Project** in the left sidebar, then click **+ Add Samples** (`Ctrl+K`) to pick `.fsa`/`.hid` files — or *File &rarr; Add Folder to Project...* to add an entire plate folder at once.
2. **Assign Panel, Size Standard & Analysis Method:**
   - Select all rows (`Ctrl+A`), then either click **Set for Selected &#9662;** above the table or **double-click** any dropdown cell (`Panel`, `Size Standard`, `Analysis Method`, or `Sample Type`) — choosing an option applies it to **all selected samples** at once.
   - Working on a shared computer with 20+ panels installed? Click **Project Panels...** to tick only the panels relevant to your project so dropdown menus stay short and tidy.
3. **Run Automatic Scoring:** Click **&#9654; Analyze** (`Ctrl+R`). FragmentMapper subtracts baseline drift, matches the internal size standard (`SQ`), calibrates scan numbers into base pairs (`bp`), filters stutter and pull-up peaks, and calls alleles (`GQ`).
4. **Inspect Calibration & Review Traces:**
   - If any sample shows a yellow (`Check`) or red (`Low`) status dot, open **Size Match Editor** (`Ctrl+M`) to inspect its size-standard peaks.
   - Click **Display Plots** (`Ctrl+L`) or double-click any sample/genotype row to inspect traces, adjust calls or bins by right-clicking, and press **&#10003; Mark Reviewed** (`Ctrl+Shift+R`) as you finish each sample.
5. **Export Results or Print an Analysis Report:** Click **Export / Report...** (`Ctrl+P`) to export styled figures (`PNG`, `PDF`, `SVG`, `TIFF`, `JPEG`), Long or Wide genotype matrices (`.txt`, `.tsv`, `.csv`, `.html`), renamed `.fsa` copies, or a complete multi-page **PDF Analysis Report**.

---

## Detailed Guide to Every Window

### 1. Project Sidebar & `Samples` Tab

![FragmentMapper Samples Tab](docs/images/01_samples_tab.png)

1. **Projects Sidebar Organizer (Local & Network/Server Folders + Undo/Redo):** Organize projects into **nested folders** (`+Folder`), search rapidly via **`Filter projects...`**, reorder projects or folders via **drag-and-drop** or the header **`↑` / `↓`** controls, rename items (`F2` or right-click), or click **`Import Folder...`** to import a local or mounted network/server folder directly as a Project (or import a parent folder of plate subfolders as a Project Folder with one Project per plate). Projects automatically display **Local**, **Network/Server**, or **Offline** icons with source-folder tooltips, and right-clicking any project offers **`Reveal Source Folder`**, **`Relink Source Folder...`** (when a server mount or folder moves, preserving all scoring and edits), and **`Copy Traces Locally (Offline Copy)...`**. Removing a project or folder (`Delete` or trash button) strictly removes only the entry from FragmentMapper's workspace while **never deleting or modifying original `.fsa`/`.hid` files on disk** — and the dedicated **Sidebar Undo / Redo** buttons (`Cmd+Z` / `Ctrl+Z` when the sidebar has focus) can undo every sidebar move, rename, reorder, import, or accidental removal cleanly. The **Archive** card at the bottom tracks indexed trace files and historical reference calls.
2. **Analyze (`Ctrl+R`):** Runs size calibration and allele calling across the active project. Manual allele edits and manual size-standard calibrations are preserved automatically when re-analyzing (*Analysis &rarr; Re-analyze All* forces fresh automatic sizing if needed).
3. **`Reviewed` Bookmark Column & `Unreviewed only` Filter:** Tick **Reviewed** in the table — or press **&#10003; Mark Reviewed** inside `Samples Plot` — to bookmark completed samples with a subtle green row tint. If you are interrupted mid-plate on a large dataset, tick **Unreviewed only** to pick up right where you left off.
4. **Fast Table Editing, Filtering & Multi-Level Sorting:**
   - **2-Click Dropdowns & Batch Assignment:** Double-clicking `Sample Type`, `Panel`, `Size Standard`, or `Analysis Method` opens the dropdown menu immediately; if multiple rows are selected, your choice updates **every selected sample**. You can also use **Set for Selected &#9662;** or right-click any selection.
   - **Spreadsheet Copy & Paste (`Ctrl+C` / `Ctrl+V`), Fill Down (`Ctrl+D`) & Undo/Redo (`Ctrl+Z`):** Copy any cell, row, or rectangular block of cells (`Ctrl+C` / `Cmd+C`) and paste (`Ctrl+V` / `Cmd+V`) across selected samples. Copying a single cell and pasting onto 50 selected rows fills all 50 rows cleanly. All sample-table dropdown edits, batch assignments, Fill Down, pastes, and `Reviewed` toggles support full **Undo / Redo (`Ctrl+Z` / `Ctrl+Y` or `Cmd+Z` / `Cmd+Shift+Z`)** — including restoring a previous size calibration if you accidentally change a sample's Size Standard.
   - **Project Panels (`Project Panels...`):** Restricts the project's `Panel` dropdown to only the panels ticked for this project, avoiding long scrolling lists when dozens of panels are stored in the archive.
   - **Multi-Sort (`Multi-Sort...` or `Shift+Click` headers):** Sort by up to three columns in priority order — for example `Sample Name` (Ascending) &rarr; `Panel` (Ascending) &rarr; `Well` (Ascending).
5. **Export / Report Studio (`Ctrl+P`) & Allele Columns Selector:** Launch the unified export window, or choose how many allele columns (`1, 2, 3, 4, 6, or 8 alleles`) to display for haploid, diploid, or polyploid organisms.

---

### 2. Electropherogram Viewer & In-Plot Editor (`Samples Plot`)

![FragmentMapper Electropherogram Viewer](docs/images/02_electropherogram_plot.png)

1. **Sample Visibility List:** Tick individual samples on or off in the plot without removing them from your project, filter by name, or click **All**, **None**, **Flagged** (only samples with quality warnings), or **Unreviewed** (only samples not yet reviewed).
2. **Dye Channels, `Split Dyes` & `Overlay Samples`:**
   - Toggle individual dye channels (`B`, `G`, `Y`, `R`, `O`) on or off, and choose **Samples/Page** from the dropdown (`1, 2, 4, 6, 8, 12, 16`) or type any custom number from **`1` to `16`**.
   - Tick **`Split Dyes`** to expand each sample into separate single-colour sub-panes (Blue, Green, Yellow, Red, Orange).
   - Tick **`Overlay Samples`** alongside `Split Dyes` to stack **one lightly dye-tinted pane per channel** (soft blue, green, yellow, red, or orange shading) with all samples on the current page overlaid using distinct non-dye colours and solid/dashed line styles. **Hovering your mouse over any overlaid line** highlights that sample's curve and shows a floating badge right at the cursor with its sample name, size (bp), and RFU height — ideal for comparing replicates, controls, or allele bin alignment side by side.
3. **Marker Overlays, Pull-Up Shading, Run Mobility Offsets & Direct In-Plot Bin Editing:**
   - **`Bins`:** Shows shaded vertical allele bin corridors (dashed/lighter shading indicates virtual bins). In multi-dye overview zoom, overlapping bins from different dyes are hidden automatically until you zoom into a region (`<= 145 bp`) or view a single dye.
   - **`Marker bp`:** Optionally displays each marker's exact `min–max bp` boundaries inside its coloured top bar (e.g. `Fsyl_02 (168.0–232.0 bp)`), automatically falling back to the compact marker name when zoomed far out so labels remain legible at every zoom level.
   - **`Pull-Up Shading`:** Shades detected spectral crosstalk (pull-up) peaks in the **offending dye channel's colour** (e.g., blue fill inside a green bleed-through peak) and names the causing dye in the status bar on hover — toggling shading on or off never alters allele calls, label positions, or Y-axis zoom.
   - **Per-Project `Run Mobility Offset`:** Right-click any marker &rarr; **`Run Mobility Offset`** to **Auto-Align Marker Offset to Bins** (robust linear fit `y = a + b·x`), set a manual shift/slope, or reset to `0`. This corrects polymer, capillary, or temperature drift for the active project **without altering master panel definitions**, shifts visual bin overlays live, and supports full Undo/Redo.
   - **`Edit Bins/Markers` Mode:** Activates draggable handles directly on the top trace so you can drag marker `min_bp` / `max_bp` edges or widen/narrow individual allele bins visually with the mouse.
   - **Right-Click Binning & Marker Menu (Available Anytime):** No special mode is needed to add or edit bins — simply **right-click** inside any marker on the plot to choose **`Add Bin Here...`**, **`Edit Bin...`**, **`Widen Bin (+0.2 bp)`**, **`Narrow Bin (-0.2 bp)`**, **`Delete Bin`**, or **`Edit Marker Range (min–max bp)...`**. Saving updates the panel and immediately re-calls that marker across your project.
4. **Zooming, Panning, Uniform Y, Peak Table & Manual Allele Curation:**
   - **Zoom, `Uniform Y` & `Zoom To...`:** Drag a rectangle (`Left-Drag` or `Shift+Left-Drag`) to zoom into any region, scroll the **Mouse Wheel** to zoom horizontally in bp (or **`Shift + Wheel`** to scale Y-axis RFU height while keeping the baseline anchored), click **Genotyping Region** (`Ctrl+G`), select a marker (`←` / `→`), click **`Auto Y`** (`Ctrl+Shift+Y`), tick **`Uniform Y`** to lock an identical RFU scale across all panes on the page, press **`Ctrl+Shift+G`** (or right-click &rarr; **`Zoom To Exact bp / RFU...`**) for exact numeric coordinates, or click **`Default Layout`** (`Ctrl+Shift+0`).
   - **Collapsible `Peak Table` Drawer:** Click **`Peak Table`** in the toolbar to open a live sortable Sizing / Peak Table beneath the traces listing every detected peak (`Sample, Dye, Marker, Allele, Size bp, Height RFU, Area, Scan, Flags`), with `Only peaks in current X window` and `Called alleles only` filters, click-to-center navigation, and one-click `Copy Table (TSV)` — works in **sizing-only runs** (no panel assigned) as well.
   - **Pan Left / Right & Zoom History (`‹` / `›`):** Click **`Pan`** in the toolbar (cursor changes to a hand; plain Left-Drag slides horizontally along bp), or stay in **`Zoom Box`** mode and hold **`Alt + Left-Drag`** (Option+Drag on macOS, Middle-Drag, or **`Shift+←` / `Shift+→`**). Use the dedicated **`‹` / `›` Zoom Back & Forward** arrows next to `Pan` (**`Alt+←` / `Alt+→`** or **`[` / `]`**) to step through your zoom/pan history without ever undoing a data edit.
   - **Edit Allele Calls & Sample Inspector:** **Right-click** any allele label to delete it, rename/assign it to a bin, clear the marker to `No Call`, add a comment, or restore the automatic call; **double-click** (or right-click) any uncalled peak to add an allele call; or right-click &rarr; **`Sample Info / Raw & EPT...`** to inspect raw traces and capillary telemetry. Every allele, bin, marker-range, offset, comment, and reviewed edit supports full **Undo / Redo (`Ctrl+Z` / `Ctrl+Y` or `Cmd+Z` / `Cmd+Shift+Z`)** and is logged in *Tools &rarr; Audit Trail*.
5. **Batch Review Bookmark (`✓ Mark Reviewed`) & `Export Plots...`:** Clicking **`✓ Mark Reviewed`** (`Ctrl+Shift+R`) marks (or unmarks) **all checked samples** in the left list at once and syncs immediately with the `Samples` table (right-click a trace to mark a single sample). Click **`Export Plots...`** (`Ctrl+P`) to open the plot styling & export studio.

---

### 3. `Genotypes` Tab, Quality Scores & Flags Explained

![FragmentMapper Genotypes Tab](docs/images/03_genotypes_tab.png)

1. **Instant Search Filter & `Quick Export ▾`:** Filter across thousands of locus calls by sample file, sample name, panel, marker, allele, dye, or flag — and click **`Quick Export ▾`** (or press `Ctrl+E`) directly above the table to save **Long**, **Wide Matrix**, or **Binary 0/1 (AFLP)** genotype tables in **`.txt`/`.tsv`, `.csv`, or `.html`**, or **Copy to Clipboard**, without opening Export Studio (including an optional **Export currently filtered rows only** toggle).
2. **Quality, Historical Mismatch & Multi-Sort Controls:** Focus exclusively on **Flagged only (GQ < Pass)** calls, **Mismatches vs. Historical** reference genotypes, or sort by multiple columns (e.g. `Marker` &rarr; `Sample Name`).
3. **Color-Coded Review Cues:** Rows that differ from imported historical genotypes are highlighted in soft red (`Mismatch`), while manually curated calls are highlighted in soft blue (`Manual`). Double-clicking any row opens `Samples Plot` zoomed directly to that sample and marker.

#### Plain-Language Guide to Quality Scores & Flags

| Metric / Code | Meaning | How to Interpret & Act |
| :--- | :--- | :--- |
| **`SQ`** *(Sizing Quality, `0.00–1.00`)* | Measures how completely and smoothly the internal size standard matched expected fragment lengths (`Pass >= 0.75`, `Check 0.25–0.74`, `Low < 0.25`). | If `SQ < 0.75`, open **Size Match Editor (`Ctrl+M`)** to check for a missing peak, primer spike, or capillary drop-out. |
| **`GQ`** *(Genotype Quality, `0.00–1.00`)* | Confidence score of a marker's allele call, starting at `1.00` (scaled by `SQ`) and penalised when quality flags below are triggered. | Sort or filter by **Flagged only (`GQ < Pass`)** to inspect uncertain calls first while leaving clean `Pass` calls untouched. |
| **`OB`** *(Off-Bin — shown as `?`)* | A called peak fell inside the marker range (`min_bp..max_bp`) but outside every defined allele bin. | Double-click the row to inspect the peak: either assign it to a nearby bin, right-click &rarr; **Add Bin Here...** if it is a genuine novel allele, or delete it if it is noise. |
| **`LP`** *(Low Peak)* | At least one called allele is above the detection threshold (`min_rfu`) but below `2× min_rfu`. | Verify that the peak has clean morphology above baseline noise, or re-amplify if signal is weak across markers. |
| **`HB`** *(Heterozygote Imbalance)* | The shorter-height allele in a heterozygote is below the method's `min_het_ratio` (default `< 30%` of the taller allele's height). | Check whether the minor peak is true allelic dropout/imbalance or an elevated stutter peak. |
| **`XP`** *(Extra Peaks)* | More candidate peaks exceeded the threshold than allowed by the method's `ploidy` (e.g. >2 peaks in a diploid method). | Inspect for sample contamination, DNA mixture, uncompensated pull-up, or polyploidy. |
| **`SP`** *(Saturated Peak)* | Detector saturation / off-scale fluorescence plateau detected near the peak apex. | Peak apex position and height ratio can shift slightly under saturation; check for pull-up in other channels or dilute the PCR product if needed. |
| **`PU`** *(Spectral Pull-Up)* | Spectral crosstalk bleed-through detected via saturation-region/crater analysis or scaled peak shape overlap (IoU &ge; 30%, horizontal alignment &lt; 30%) against a taller peak in another dye channel. | Shaded in the offending dye channel's colour inside `Samples Plot` (with **Pull-Up** enabled) and excluded automatically from allele calling. |
| **`CC`** *(Control Contamination)* | Unexpected peak(s) detected in a sample marked `Negative Control`. | Check PCR blanks, pipetting cross-contamination, or well-to-well bleed. |
| **`CM`** *(Control Mismatch)* | Called alleles in a `Positive Control` sample do not match the marker's expected `Control Alleles`. | Verify control sample identity or check for capillary run mobility drift. |
| **`NC`** *(No Call)* | No valid allele peak met the calling criteria in this marker's window (expected in `Negative Control` blanks). | Confirm blank controls show `NC` without `CC`; for real samples, check whether amplification failed or the allele shifted outside `min_bp..max_bp`. |

---

### 4. Internal Size-Standard Calibration (`Size Match Editor`)

![FragmentMapper Size Match Editor](docs/images/04_size_match_editor.png)

1. **Sample Selection Sidebar & Persistent Drafts:** Filter samples by name or **Only Low / Check SQ**, and tick or untick samples in bulk (**All**, **None**, **Low SQ**). Fragment exclusions, algorithm selections, and **Apply & Re-Analyze** apply across **all checked samples** (and unsaved edits stay intact as you switch between samples until applied).
2. **Explicit Scale Window, Box-Selection Zoom & View History:**
   - Limit the visible window precisely using the **`Scan Window`** (`min – max`) and **`Max RFU`** spinboxes, step back and forth through zooms/pans using **`‹` / `›`** (`Alt+←` / `Alt+→`), click **`Reset Zoom`** to snap back to the calibrated ladder region, or click **`Full Trace`** to view scan `0` to end.
   - Hold **`Shift + Left-Drag`** or **`Alt + Left-Drag`** anywhere on the trace to draw a translucent blue **zoom box** and zoom straight into that window on release; plain mouse drag pans smoothly along the scan axis.
3. **Coloured Peak-Area Highlight, Assignment & Local Undo/Redo:** Clicking or right-clicking any candidate peak fills the **entire area under that peak in blue** and displays its scan number and RFU height in the top bar — so you always see unmistakably which peak you are assigning or removing via **Right-Click** or **Assign Size &#9662;**. All fragment exclusions, peak assignments, algorithm switches, and Auto-Match/Clear actions support local **Undo / Redo** (`Ctrl+Z` / `Cmd+Z`) right inside the editor before committing with **Apply & Re-Analyze**.
4. **Per-Algorithm Residuals & Calibration Curve:** Switch the lower plot between **Residuals (nt)** (true polynomial fit residuals for `poly2`/`poly3`, leave-one-out cross-validation residuals for `local_southern`/`cubic_spline`, plus overall `RMS`) and the full **Calibration Curve** (`Scan` &rarr; `nt`).
5. **Interactive `Standard Fragments` Table & `Override SQ`:** Lists every expected fragment size in the standard along with its matched scan, RFU height, and algorithm residual. Untick any size to exclude it across all checked samples, click a row to highlight and center that peak, or click **`Override SQ`** to manually certify a visually verified sample as `Pass` (`SQ 1.00 (Override)`, undoable and persisted) so minor capillary non-linearity does not penalize downstream `GQ` scores.

---

### 5. Panel, Size Standard & Analysis Method Manager (`Panel Manager`)

![FragmentMapper Panel Manager](docs/images/05_panel_manager.png)

1. **Visual Multiplex Layout Map:** Displays every marker bar organized by dye channel along a base-pair axis, automatically warning in red if two markers in the same dye channel overlap in size range.
2. **Kit & Panel Organiser:** Group panels by kit, import or export standard tab-delimited `*_Panels.txt` and `*_Bins.txt` files, or create, duplicate, and delete panels.
3. **Inline Marker Editor:** Double-click to edit marker names, dye channels (via colour dropdown), `Min (bp)` / `Max (bp)` boundaries, repeat unit (`2` dinucleotide, `3` trinucleotide, `4` tetranucleotide, etc.), stutter filter ratio, and positive-control alleles.
4. **Rapid Bin Creation & Calibration Tools:**
   - **Generate Regular Bins...:** Automatically populate an evenly spaced allele ladder (e.g. `110` to `150 bp` in steps of `2 bp` with `±0.5 bp` width) in one step.
   - **Shift Bins...:** Shift all bins in a marker by a constant `±bp` offset when switching instruments, polymers, or dye labels.
   - **Auto-Bin from Project...:** Cluster observed peak sizes across all calibrated samples in the open project into empirical allele bins.
   - **Generate AFLP Panel...:** Pool all non-pull-up peaks across calibrated project samples for selected dyes, cluster recurring peaks into non-overlapping AFLP presence–absence bins, and save a ready-to-use dominant panel in one step.

#### When to Use Which Analysis Method (*Tools &rarr; Analysis Methods...*)

![FragmentMapper Analysis Methods](docs/images/07_method_editor.png)

Clicking any preset in **Analysis Methods** displays a live **"When to use"** recommendation banner at the top of the editor, and hovering over any parameter shows an inline explanation at your cursor (globally toggleable via *View &rarr; Show Hover Tooltips*):

| Method Name | Ploidy | Min RFU | When to Use |
| :--- | :---: | :---: | :--- |
| **`Microsatellite Default`** | `2` | `50` | **First choice for routine diploid SSR / STR runs** (2–6 bp repeats). Local Southern sizing, rolling-minimum baseline, enhanced stutter-chain / plus-A / short-allele-dominance calling, and shape-overlap crosstalk detection. |
| **`Microsatellite (Peak-Preserving Baseline)`** | `2` | `50` | **Use when traces have sloped, drifting, or elevated baselines** (e.g. strong dye-blob tails or noisy capillaries). Applies 3-pass peak-preserving linear baseline subtraction (Peccoud, 2025) to flatten troughs to 0 RFU while preserving true peak apex heights. |
| **`Polyploid Microsatellite (4n)`** | `4` | `40` | **Use for tetraploid plants, crops, or polyploid taxa** (`ploidy = 4`, relaxed `0.15` peak-height ratio for uneven allele dosage such as 3:1 or 2:1:1). Raise ploidy up to `8` for hexaploids/octoploids. |
| **`Low-Input / High Sensitivity`** | `2` | `20` | **Use for degraded, ancient, herbarium, faecal, or weak PCR DNA** yielding low peaks (`20–80 RFU`). Lowers thresholds to `20 RFU` and enables heavy smoothing — inspect `LP`-flagged calls carefully. |
| **`Strict QC (High Stringency)`** | `2` | `150` | **Use for allelic ladders, positive-control reference panels, or strict validation sets** where only strong, well-balanced peaks (`>= 150 RFU`, `SQ/GQ >= 0.85`) should pass automatically. |
| **`Dominant / AFLP (Presence-Absence)`** | Unlimited | `50` | **Use for dominant multi-band assays (AFLP, ISSR, RAPD).** Uses `aflp` calling mode (cubic spline sizing, no stutter filter, no ploidy cap) scoring every occupied bin. Pair with **Generate AFLP Panel...** and **Binary 0/1 Matrix** export. |

> **About Ploidy & Allele Columns (`1–8`):** Each Analysis Method sets the maximum number of alleles called per marker (`ploidy = 1..8`, ignored in unlimited `aflp` mode), while the **Allele columns** selector in the top-right toolbar (`1, 2, 3, 4, 6, 8 alleles`) controls how many `Allele / Size / Height` columns are displayed in the `Genotypes` tab and quick table exports.

---

### 6. Sample Inspector: Metadata, Raw Traces & EPT Run Telemetry (`Ctrl+I`)

![FragmentMapper Sample Inspector EPT Telemetry](docs/images/08_sample_inspector_ept.png)

Right-click any sample in the `Samples` table or `Samples Plot` (or open *Tools &rarr; Sample Inspector (Raw Data & EPT)...*) to inspect the underlying read-only `.fsa`/`.hid` file across three diagnostic tabs:

1. **Metadata & ABIF Tags:** Run summary card (instrument, model, capillary/lane, run voltage `EPVt`, injection voltage/time `InVt`/`InSc`, oven temperature `Tmpr`, off-scale scan count) plus a searchable, TSV-copyable table of every binary tag in the file.
2. **Raw Traces (Uncorrected):** Plot raw fluorescence channels per dye with an optional dashed baseline-subtracted overlay to verify preprocessing.
3. **EPT Run Telemetry:** 2×2 diagnostic plots of capillary **Voltage (kV)** (`DATA5`), **Current (µA)** (`DATA6`), **Power (W)** (`DATA7`), and **Oven Temperature (°C)** (`DATA8`) to spot injection dropouts or temperature drift immediately.

---

### 7. Unified Export & Print Studio (`Export / Report...`)

![FragmentMapper Export Studio](docs/images/06_export_studio.png)

Open via **Export / Report...** (`Ctrl+P`) in the main toolbar or **Export Plots...** inside `Samples Plot`:

1. **Three Integrated Workflows:**
   - **`Plots` Tab:** Choose page size (A4 Portrait/Landscape, Presentation 16:9, Journal Single/Double Column), panes per page (`1–12`), `1` or `2` columns, X-axis region (`Genotyping Region`, `Full Trace`, `Custom bp`, or single `Marker`), Y-axis scaling (`Auto-scale per sample` or `Uniform RFU across page`), colour palette (*Standard Capillary*, *Okabe-Ito Colorblind-Safe*, *Monochrome*, or custom per-dye colour swatches), stroke/font sizes, and overlays (`Bins`, `Marker Bars`, `Marker bp`, `Split Dyes`, `Grid`). Export all pages to **PNG, multi-page vector PDF, editable SVG, publication TIFF, or JPEG** at **150, 300, 600, or 1200 DPI**.
   - **`Table & Files` Tab:** Rename sample display labels or export clean renamed `.fsa` file copies (with prefix and find/replace tools), and export genotype tables in **Long Format** (*1 row per Sample × Marker*), **Wide Matrix Format** (*1 row per Sample × Marker columns*, ready for R/`adegenet`/`poppr`/Structure/GenAlEx), or **Binary 0/1 Matrix (AFLP Presence–Absence)** (*Sample × Bin `0`/`1` presence/absence*) with configurable missing-data codes (`blank`, `0`, `-9`, `NA`) in **TSV/TXT, CSV, or styled HTML**.
   - **`Analysis Report` Tab:** Enter your **Operator / Analyst** name and **Laboratory / Unit** (remembered automatically across sessions) and compile a complete, self-contained **multi-page PDF or HTML Analysis Document** including: Project Overview & Control QC Summary, **Instrument & Capillary Run Provenance** (instrument/model, run/plate IDs, run dates, dye set, run/injection voltages, injection time, oven temperature), Analysis Methods & Active Mobility Offsets, Size Standards & Panel Specifications, Sample Inventory & SQ Table, Genotype Table, Audit Trail, and Appended Electropherogram Pages.
2. **All-Pages Live Print Preview & Direct Printing:** The right-hand preview continuously renders **every page** of the active export (with zoom controls), matching printed output 1:1 — click **`Print...`** to print directly to any system printer.

---

## Appearance & Layout Customization (`View` Menu & `Settings...`)

Personalise FragmentMapper's look and workspace ergonomics at any time via the **`View`** menu or **`FragmentMapper` &rarr; `Settings...`** (`Cmd+,` on macOS / **`View` &rarr; `Appearance & Layout...`** on all platforms). Preferences persist automatically across restarts:

- **Themes & Accent Colours:** Ships in **Slate Dark** with **Graphite** accent by default to match the app icon, and switches live between **Slate Dark**, **Neutral Mist**, **Pure Light**, and **Warm Paper**, paired with 5 accent colours (*Graphite*, *Ocean Blue*, *Forest Teal*, *Indigo*, *Burgundy*).
- **Dye Channel Palettes:** Choose *Standard Capillary*, *High Contrast*, or *Colourblind-Safe* channel colours across traces and headers.
- **Typography & Table Density:** Adjust interface text size (*Compact*, *Standard*, *Comfortable*, *Large*) and table row spacing (*Compact*, *Standard*, *Spacious*).
- **Workspace Layout & Toggleable Hover Tooltips:** Toggle the left Projects sidebar (`Ctrl+B` / `Cmd+B`), switch toolbar style (*Icons & Text*, *Icons Only*, *Text Only*), optionally enable the bottom status bar (**`View` &rarr; `Show Status Bar`**, hidden by default for a cleaner workspace), turn interactive hover help explanations on or off globally (**`View` &rarr; `Show Hover Tooltips`** or in `Settings...`), set default **Operator / Laboratory** report metadata, choose the default startup tab, and remember window geometry & splitter widths across sessions.
- **Plot Defaults:** Configure default `Samples/Page` (`1–16`), default drag tool (`Zoom Box` vs `Pan`), default allele label format, trace line thickness, multi-pane scroll height, background gridlines, default `Bins` / `Marker bp` visibility, and overlay channel background tinting — or reset everything in one click via **`View` &rarr; `Reset Appearance & Layout to Defaults`**.

---

## Multi-Faceted Archive Browser (`Tools` &rarr; `Archive Browser`)

FragmentMapper indexes `.fsa` metadata and genotype calls in SQLite without copying bulky trace arrays into RAM, allowing fast multi-facet search across large historical run archives (`Ctrl+F`):

- **Saved Smart Filters (`SMART FILTERS`):** One-click built-in presets (*Recent 30 Days*, *Unassigned Samples*, *Flagged Calls*, *Off-Bin Calls*, *Manually Edited Calls*) plus **`Save Filter...`** / **`Delete`** to persist your own recurring multi-facet queries in the archive database.
- **Multi-keyword search** across sample names, file names, run names, plate/container IDs, wells, and notes.
- **Run date presets** (*Any Date*, *Last 7 Days*, *Last 30 Days*, *Last Year*, or custom `YYYY-MM-DD` range).
- **Facet dropdowns** for **Run Name**, **Plate / Container**, **Instrument**, and **Project Membership** (including *Unassigned — in 0 projects*).
- **Genotype-level search** by **Marker**, **Exact Allele or Numeric Allele Range** (e.g. `194` or `110-130`), and **Call Quality** (*Flagged*, *Off-Bin `?`*, or *Manually Edited*).
- **One-click actions:** Add selected results to the current project, create a **New Project from Selected**, or export matching metadata to CSV.

---

## Keyboard & Mouse Reference

| Window | Action | Shortcut / Gesture |
| :--- | :--- | :--- |
| **Main Window** | New Project / Load Demo Project | `Ctrl+N` / `Ctrl+Shift+D` *(macOS: `Cmd`)* |
| **Main Window** | Add Sample `.fsa` Files | `Ctrl+K` |
| **Main Window** | Copy / Paste Selected Table Cells | `Ctrl+C` / `Ctrl+V` |
| **Main Window** | Fill Top Cell Value Down Selected Rows | `Ctrl+D` |
| **Main Window** | Double-Click Dropdown Cell (`Panel`, `Std`, `Method`, `Type`) | Opens list immediately & applies to all selected rows |
| **Main Window** | Multi-Column Header Sort | `Shift + Left-Click` column headers *(or click `Multi-Sort...`)* |
| **Main Window** | Run Analysis (`Analyze`) | `Ctrl+R` |
| **Main Window** | Open `Samples Plot` / `Size Match Editor` / `Panel Manager` | `Ctrl+L` / `Ctrl+M` / `Ctrl+J` |
| **Main Window** | Open `Sample Inspector (Raw & EPT)` / `Archive Browser` / `Export Studio` | `Ctrl+I` / `Ctrl+F` / `Ctrl+P` |
| **Main Window** | Appearance & Layout Preferences / Toggle Sidebar | `Cmd+,` *(or `View` &rarr; `Appearance & Layout...`)* / `Ctrl+B` |
| **Main Window** | Undo / Redo Table Edits (Dropdowns, Batch, Fill Down, Paste, Comments) | `Ctrl+Z` / `Ctrl+Y` *(macOS: `Cmd+Z` / `Cmd+Shift+Z`)* |
| **Samples Plot** | Box-Zoom into Region / Wheel X-Zoom (`Shift+Wheel` Y) | `Left-Drag` / `Wheel` (`Shift+Wheel`) |
| **Samples Plot** | **Pan Left / Right While Zoomed In** | **`Alt + Left-Drag`** *(or Middle-Drag, or `Shift+←` / `Shift+→`)* |
| **Samples Plot** | **Zoom / Pan Back & Forward** *(separate from Undo/Redo)* | **`Alt+←` / `Alt+→`** *(or `[` / `]`, or `‹` / `›` buttons)* |
| **Samples Plot** | Step Previous / Next Marker | `←` / `→` |
| **Samples Plot** | Genotyping Region / Full Trace / **Default Layout** | `Ctrl+G` / `Ctrl+0` / **`Ctrl+Shift+0`** |
| **Samples Plot** | **Auto Y** / **Zoom To Exact bp & RFU** | **`Ctrl+Shift+Y`** / **`Ctrl+Shift+G`** |
| **Samples Plot** | Previous / Next Page of Samples | `PageUp` / `PageDown` |
| **Samples Plot** | Mark Checked Samples as **Reviewed** | `Ctrl+Shift+R` |
| **Samples Plot** | Edit Allele Call, Add/Edit Bin, or Resize Marker | `Right-Click` on peak, bin, or marker |
| **Samples Plot** | Undo / Redo (Alleles, Bins, Markers, Comments, Reviewed) | `Ctrl+Z` / `Ctrl+Y` *(macOS: `Cmd+Z` / `Cmd+Shift+Z`)* |
| **Size Match Editor** | **Draw Zoom Box & Zoom on Release** | **`Shift + Left-Drag`** or **`Alt + Left-Drag`** |
| **Size Match Editor** | Pan Across Trace / **Zoom Back & Forward** | `Left-Drag` / **`Alt+←` & `Alt+→`** |
| **Size Match Editor** | Highlight Peak (Blue Fill) & Assign Fragment Size | `Left-Click` + **Assign Size &#9662;**, or `Right-Click` peak |
| **Size Match Editor** | Undo / Redo (Fragments, Peaks, Algorithm, Auto-Match) | `Ctrl+Z` / `Ctrl+Shift+Z` *(macOS: `Cmd+Z` / `Cmd+Shift+Z`)* |

---

## Command-Line Interface (`fragmentmapper.cli`)

For automated server pipelines, reproducible scripts, or bulk archive indexing:

```bash
# 1. Score .fsa files headlessly and export a tab-delimited genotype table
python -m fragmentmapper.cli analyse \
    --panels Kit_Panels.txt \
    --bins Kit_Bins.txt \
    --panel MyPanel \
    --std "Standard_500(-250)_Orange" \
    -o genotypes.txt \
    run01/*.fsa

# 2. Check internal size-standard matching quality across a folder of .fsa files
python -m fragmentmapper.cli sizing --std "Standard_500(-250)_Orange" run01/*.fsa

# 3. Bulk-index historical .fsa folders into an archive database
python -m fragmentmapper.cli index --archive lab_archive.sqlite /Volumes/Archive/SSR_Runs

# 4. Create an offline demo archive with synthetic .fsa traces
python -m fragmentmapper.cli demo --archive demo.sqlite
```

---

## Algorithms, Data Compatibility & Validation

### Supported File Formats

| Data Type | Format | Support |
| :--- | :--- | :--- |
| Raw fluorescence traces | `.fsa`, unencrypted `.hid` (ABIF binary) | **Read-only import** (automatic legacy Model 310 `MTRX(4)` spectral deconvolution; encrypted ABIF v3.00 `.hid` cleanly detected & reported) + lossless original/renamed file export. |
| Marker panels & allele bins | Tab-delimited `*_Panels.txt`, `*_Bins.txt` | **Full import & export** via *Tools &rarr; Panel Manager*. |
| Genotype tables | `.txt`, `.tsv`, `.csv`, `.html` | **Long & Wide formats** + historical reference table import. |
| Analysis reports & figures | `.pdf`, `.svg`, `.png`, `.tiff`, `.jpg`, `.html` | **Vector & high-DPI raster** export + direct OS printing. |

### Scientific Methods, Provenance & Open-Source Ecosystem

FragmentMapper combines **clean-room implementations of published capillary-electrophoresis methods** with **FragmentMapper's own algorithmic components**, documented in full in [`docs/FragmentMapper_Manual.pdf`](docs/FragmentMapper_Manual.pdf):

- **Literature-Adapted Methods (Clean-Room Implementations from Published Descriptions):**
  - **Local Southern Calibration (Centered Singularity-Free Möbius Form):** Reciprocal hyperbolic mobility curves averaged over overlapping consecutive triplets (Southern, 1979; Elder & Southern, 1983), formulated in centered Möbius form $L(m) = L_2 + a(m-m_2)/(1+b(m-m_2))$ so collinear ladder intervals reduce smoothly to exact linear interpolation with full float64 precision (zero catastrophic cancellation), alongside interpolating cubic splines and 2nd/3rd-order polynomials. Built-in standards include `Standard_500_Orange`, `Standard_500(-250)_Orange`, `Standard_500_Red`, `Standard_500(-250)_Red`, `Standard_400HD_Red`, `Standard_500_23frag_Red`, and `Standard_600_Orange`.
  - **3-Pass Peak-Preserving Baseline Subtraction (`peak_preserving`):** Iteratively delineates contiguous peaks (`r = 0.7, 0.7, 0.5`) and subtracts sloped background down to 0 RFU while preserving peak apex heights (adapted from Peccoud, 2025).
  - **Spectral Crosstalk (Pull-Up) Detection:** Identifies saturated spans (attributing the causing dye at the first saturated scan), saturation-edge "crater" artefacts, and non-saturated bleed-through peaks via scaled shape overlap (`IoU >= 30%`, horizontal alignment `< 30%`, and cross-trace ratio consistency; adapted from Peccoud, 2025).
  - **Enhanced Microsatellite Calling (1–8n) & Per-Project Mobility Offset (`y = a + b·x`):** Cascading stutter clustering with a motif-aware 1-repeat heterozygote guard (with geometric `n-2` stutter confirmation for tri/tetra/pentanucleotides), `±1 bp` plus-A shoulder filtering, short-allele dominance rescue (`ratio × Δbp > 4`), diploid cohort 1-bp microvariant rescue, and two-pass non-aliasing per-project linear mobility offsets (adapted from Peccoud, 2025, generalized to arbitrary ploidy `1–8n`; all written cleanly from the published methods description under the MIT License).
- **FragmentMapper Original Formulations:**
  - **Dynamic-Programming Internal Ladder Matcher:** Matches observed size-standard peaks to nominal fragment lengths by minimizing interval mobility-rate changes with endpoint-compression modelling (resolving closely spaced terminal peaks such as `490` / `500 nt`) and iterative polynomial outlier refinement.
  - **Composite Quality Metrics (`SQ` & `GQ`):** Sizing Quality (`SQ = coverage × polynomial-smoothness`) and additive flag-weighted Genotype Quality (`GQ = clip(1 - Σ w_f, 0, 1)`), with full equations in Chapter 8 of the User Manual.
  - **Empirical AFLP Panel Generator:** Pools non-pull-up peaks across calibrated samples and clusters recurring bands into non-overlapping presence–absence bins (`aflp` unlimited-bin calling + Binary 0/1 matrix export).
- **Related Open-Source Tools:** FragmentMapper complements existing open-source fragment-analysis tools — including **STRyper** (macOS desktop GUI, GPL; Peccoud, 2025), **Fragman** (R package; Covarrubias-Pazaran et al., 2016), **Fraggler** (Python CLI/package; Rosenbaum & Larsson, 2024), **pooledpeaks** (R package for pooled samples; Kuesters et al., 2025), **OSIRIS** (forensic STR analysis), and **FragalyseQt** — by providing a unified cross-platform GUI + CLI, SQLite laboratory archive, and diploid/polyploid SSR + AFLP workflows under an MIT license.

#### References

1. Peccoud J (2025). STRyper: a macOS application for microsatellite genotyping and chromatogram management. *PLOS ONE*, 20(2), e0318806. https://doi.org/10.1371/journal.pone.0318806
2. Elder JK, Southern EM (1983). Measurement of DNA length by gel electrophoresis II: comparison of methods for relating mobility to fragment length. *Analytical Biochemistry*, 128(1), 227–231. https://doi.org/10.1016/0003-2697(83)90369-X
3. Southern EM (1979). Measurement of DNA length by gel electrophoresis. *Analytical Biochemistry*, 100(2), 319–323. https://doi.org/10.1016/0003-2697(79)90235-5
4. Covarrubias-Pazaran G, Diaz-Garcia L, Schlautman B, Salazar W, Zalapa J (2016). Fragman: an R package for fragment analysis. *BMC Genetics*, 17, 62. https://doi.org/10.1186/s12863-016-0365-6
5. Rosenbaum W, Larsson P (2024). Fraggler: A Python Package and CLI Tool for Automated Fragment Analysis. *Journal of Open Source Software*, 9(100), 6869. https://doi.org/10.21105/joss.06869
6. Kuesters KM, Blanton JM, Kovach JD, Blank WA, et al. (2025). pooledpeaks: Open-Source Fragment Scoring and Analysis Workflow for Population Genetic Analyses of Microsatellite Markers in Pooled Samples. *Journal of Open Source Software*, 10(109), 7853. https://doi.org/10.21105/joss.07853

### External Validation & Performance Benchmarks (`benchmarks/`)

FragmentMapper was validated reproducibly against **4,782 publicly archived `.fsa` traces** from **6 independent peer-reviewed studies** (spanning 3 capillary instrument generations, 4- and 5-dye chemistries, 4 internal size standards, diploid SSRs, pooled multi-allele SSRs, and dominant AFLP assays, plus 8 public-domain encrypted ABIF v3.00 `.hid` robustness checks). Every metric below can be reproduced directly from the original raw archives via `python benchmarks/download_datasets.py && python benchmarks/run_validation.py` (full report in [`benchmarks/results/VALIDATION_REPORT.md`](benchmarks/results/VALIDATION_REPORT.md)).

![FragmentMapper External Validation and Benchmarks](docs/images/09_validation_benchmarks.png)

#### 1. Multi-Study ABIF Parsing, EPT Telemetry & Zero-Touch Calibration (`n = 4,782` `.fsa` Traces)

| External Study (DOI) | Instrument & Assay | Size Standard | Traces | Parsed & EPT | Auto-Calib Pass (`SQ ≥ 0.75`) | Median `SQ` | Median LOO `\|Δbp\|` |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| **Banayo et al. (2023)** — Philippine Pigs (`10.5061/dryad.b8gtht7gg`) | 3730xl, 4-dye Diploid SSR | `Standard_400HD_Red` | 1,518 | 100.0% | **1,518 / 1,518 (100.0%)** | 1.000 | **0.092 bp** |
| **SW Florida Loggerhead Turtles 2013–2015** (`10.5061/dryad.q2kf0`) | 3730, 5-dye Diploid SSR | `Standard_500(-250)_Orange` | 929 | 100.0% | **900 / 929 (96.9%)** | 0.949 | 0.689 bp |
| **Loggerhead Turtles 2016 Repeat Nests** (`10.5061/dryad.t38b3k2`) | 3730, 5-dye Diploid SSR | `Standard_500(-250)_Orange` | 611 | 100.0% | **579 / 611 (94.8%)** | 0.942 | 0.588 bp |
| ***Plukenetia volubilis* AFLP Errors** (`10.5061/dryad.j702j`) | **Model 310 (`MTRX`)**, 5-dye AFLP | `Standard_600_Orange` | 852 | 100.0% | **849 / 852 (99.7%)** | 1.000 | 0.229 bp |
| **Poelchau & Hamrick (2012)** — *B. simaruba* (`10.5061/dryad.jr421`) | 3730, 4-dye Dominant AFLP | `Standard_500_23frag_Red` | 860 | 100.0% | **853 / 860 (99.2%)** | 1.000 | 0.139 bp |
| **Kuesters et al. (2025)** — `pooledpeaks` (`10.21105/joss.07853`) | **3730 + 3200**, 5-dye Pooled SSR | `Standard_600_Orange` | 12 | 100.0% | **12 / 12 (100.0%)** | 1.000 | 0.151 bp |
| **Total (6 Independent Peer-Reviewed Studies)** | **3 instrument gens, 4- & 5-dye** | **4 size standards** | **4,782** | **100.0%** | **4,711 / 4,782 (98.52%)** | — | **0.184 bp** |

- **Sizing Algorithm Precision (Leave-One-Out Cross-Validation, `n = 4,711` calibrated traces):** `local_southern` achieves the lowest median LOO sizing error (**`0.1837 bp`**, IQR `0.3766 bp`), outperforming `poly3` (`0.1848 bp`, IQR `0.5400 bp`), `cubic_spline` (`0.2219 bp`, IQR `0.4874 bp`), and `poly2` (`0.7415 bp`, IQR `0.8333 bp`).
- **Encrypted ABIF v3.00 `.hid` Robustness:** **8 / 8** encrypted 6-dye v3.00 `.hid` files (NCBI OSIRIS public-domain test suite) are cleanly flagged (`data_kind="encrypted"`) and rejected with a clear `ABIFError` without crashing or leaking binary bytes into headers.

#### 2. Empirical Genotype Concordance, Multi-Allele Recovery & Reproducibility

| Benchmark Dataset & Protocol | Comparisons | Key Measured Accuracy / Reproducibility |
| :--- | ---: | :--- |
| **Banayo et al. (2023) Philippine Pigs** (196 pigs × 20 ISAG–FAO dinucleotide SSRs, strict 5-fold CV empirical kit bins — zero test leakage) | 3,761 unseen diploid genotypes (`7,522` alleles) | **All unseen calls:** **92.69%** allele / **87.42%** exact diploid genotype concordance.<br>**Automated Pass Gate (`GQ ≥ 0.75`, 71.2% of calls):** **96.71%** allele / **94.36%** exact genotype concordance *(vs. 70.30% in `GQ < 0.75` flagged calls — >5× error enrichment for targeted visual review)*. |
| **Banayo et al. (2023) Cross-Plate Anchor Runs** (`S0005` across 25 independent CE plates) | 25 plates (`18` `N182` + `7` `Q475`) | **96.0%** cross-plate genotype repeatability; **0.076 bp** primary-allele sizing SD (**0.111 bp** median across alleles). |
| **SW Florida Loggerhead Sea Turtles 2016** (37 individuals × 7 tetranucleotide SSRs, 100% unsupervised `Run Mobility Offset`) | 259 diploid genotypes (`518` alleles) | **All calls (unsupervised):** **94.21%** allele / **89.58%** exact diploid genotype concordance.<br>**Automated Pass Gate (`GQ ≥ 0.75`, 68.0% of calls):** **97.16%** allele / **94.32%** exact diploid genotype concordance *(zero kit training data)*. |
| **Poelchau & Hamrick (2012) *B. simaruba* AFLP** (588 trees × 152 published loci, zero-touch nominal bins) | 89,376 binary 0/1 calls (+ 39 `_rep_` pairs) | **79.64%** binary concordance (F1 **79.44%**, κ = **0.593**); **73.60%** technical replicate repeatability across 39 `_rep_` trace pairs. |
| **Kuesters et al. (2025) `pooledpeaks`** (6 `a`/`b` replicate pairs across 2012 Model 3730 & 2022 Model 3200 + `Shae_10` pooled frequencies) | 122 shared peaks + 33 frequency points | **0.042 bp** median replicate `\|Δbp\|` (sizing SD **0.096 bp** overall, **0.049 bp** on Model 3200); **Pearson *r* = 0.9999** (`MAE = 0.0017`) vs. published pooled allele frequencies. |

#### 3. Computational Throughput, Memory & SQLite Archive Scalability

- **End-to-End Batch Scoring (`banayo2023_pigs`):** All **1,518 `.fsa` traces** (`4,306` locus calls, full preprocessing + sizing + crosstalk + enhanced calling) completed in **36.74 s** (**41.3 traces/s**, **117.2 calls/s**) with **233.5 MB** peak RSS memory on a single Apple Silicon laptop core.
- **SQLite Archive Scaling (`1,000 → 100,000` indexed samples):**

| Indexed Samples | Batch Index Rate | SQLite File Size | Multi-Facet Search `p50` | Multi-Facet Search `p95` |
| ---: | ---: | ---: | ---: | ---: |
| **1,000** | 107,386 /s | 0.82 MB | **0.11 ms** | 0.58 ms |
| **10,000** | 93,247 /s | 6.80 MB | **0.73 ms** | 3.55 ms |
| **50,000** | 84,588 /s | 33.95 MB | **2.95 ms** | 18.06 ms |
| **100,000** | 73,511 /s | 68.41 MB | **6.08 ms** | 37.84 ms |

#### 4. Head-to-Head Peer Comparison: FragmentMapper vs. `Fragman` (R) & `Fraggler` (Python)

To benchmark FragmentMapper directly against established open-source capillary-electrophoresis tools on identical hardware and data, we evaluated **FragmentMapper `v0.2.1`**, **`Fragman 1.1.0`** (R/CRAN; Covarrubias-Pazaran et al., 2016), and **`Fraggler 3.0.3`** (Python/PyPI; Rosenbaum & Larsson, 2024) on the **exact same external `.fsa` traces, size standards, RFU thresholds, and cross-validation folds** — with each tool calibrating its own empirical kit bins strictly on its own 4 training folds (zero test leakage, zero cross-tool curve-offset bias; reproducible via `python benchmarks/run_peer_comparison.py`, full report in [`benchmarks/results/PEER_COMPARISON.md`](benchmarks/results/PEER_COMPARISON.md)).

![FragmentMapper Head-to-Head Peer Benchmarks](docs/images/10_peer_comparison.png)

| Benchmark Dimension | **FragmentMapper `v0.2.1`** | **`Fragman 1.1.0` (R)** | **`Fraggler 3.0.3` (Python)** |
| :--- | :---: | :---: | :---: |
| **6-Study Zero-Touch Calibration** (`n = 512` stratified traces) | **98.6%** (`505/512`, `SQ ≥ 0.75`) | 92.0% (`471/512`, `corr ≥ 0.99`) | 27.7% (`142/512`, spline fit)* |
| **Matched-Trace LOO Sizing Error** (`n = 464` FM vs. Fragman / `n = 122` all 3) | **0.234 bp** (`0.106 bp` on 3-way) | 0.886 bp (`0.381 bp` on 3-way) | — (`0.143 bp`, P95 `14.24 bp` on 3-way) |
| **Banayo Pigs 20-SSR (`n = 3,761` unseen 5-fold CV, self-calibrated)** | **87.42% GT / 92.69% alleles**<br>(`GQ ≥ 0.75`: **94.36% GT / 96.71% alleles**) | 55.89% GT / 67.44% alleles | 43.84% GT / 64.22% alleles† |
| **Florida Turtles 7-SSR (`n = 259`, 100% unsupervised)** | **89.58% GT / 94.21% alleles**<br>(`GQ ≥ 0.75`: **94.32% GT / 97.16% alleles**) | 36.29% GT / 53.67% alleles<br>*(nominal: 18.92% / 40.73%)* | 0.00% *(0/37 calibrated on `500(-250)`)* |
| **6-Study Calibration Speed** (`n = 512` traces) | **124.0 traces/s** (`4.1 s`) | 4.5 traces/s (`112.9 s`, **27.6× slower**) | 40.7 traces/s (`12.6 s`, **3.0× slower**) |
| **Banayo 20-SSR Cohort Speed** (`n = 1,324` traces, 5-fold CV) | **41.8 traces/s** (`31.7 s`) | 5.7 traces/s (`230.3 s`, **7.3× slower**) | 32.0 traces/s (`41.4 s`, **1.3× slower**) |

*\*`Fraggler` was given the explicit known size-standard channel (stock auto-channel detection selected the true ladder channel on 60.7% of traces because it also scans EPT channels `DATA5–8`); its hardcoded `multiplier=2` inter-peak distance check rejects the `200 → 300 nt` gap in `Standard_500(-250)_Orange`. `Fragman 1.1.0` reads 2012 Model 3730 `pooledpeaks` traces (`6/6`) but fails on 2022 Model 3200 `DATA5`-format traces (`0/6`). †`Fraggler` is a general fragment-sizing toolkit without dedicated SSR stutter-chain modeling.*

### Recommended Validation Before Routine Production Use

When migrating an existing marker set into FragmentMapper:
1. Import **&ge; 100 previously scored `.fsa` files**, your `*_Panels.txt` and `*_Bins.txt` files, and your historical genotypes table (*File &rarr; Import Historical Genotypes Table...*).
2. Click **Analyze**, switch to the **Genotypes** tab, and tick **Mismatches vs. Historical** to verify concordance across loci and apply any systematic polymer/instrument bin offset (**Shift Bins...** or **Run Mobility Offset**) if needed.

---

## Citation, Acknowledgments, Contributing & License

- **Citation:** See [`CITATION.cff`](CITATION.cff) (or click **Cite this repository** in the GitHub sidebar).
- **Development Acknowledgment:** FragmentMapper was conceived, designed, directed, and scientifically validated by Felix Zimmermann, with **Gemini 4 Neon** used as an AI-assisted development tool during software implementation, testing, and documentation.
- **Contributing:** Bug reports, validation datasets, and pull requests are welcome — see [`CONTRIBUTING.md`](CONTRIBUTING.md).
- **License:** Released under the [MIT License](LICENSE) (Copyright © 2026 Felix Zimmermann).

*FragmentMapper is an independent open-source software project and is not affiliated with or endorsed by any commercial instrument or software manufacturer.*
