<p align="center">
  <img src="docs/images/app_icon.png" alt="FragmentMapper Icon" width="108" />
</p>

<h1 align="center">FragmentMapper</h1>

<p align="center">
  Offline desktop and CLI software for capillary-electrophoresis fragment analysis and microsatellite genotyping.<br/>
  Runs natively on macOS, Windows, and Linux — open source under the MIT License.
</p>

<p align="center">
  <a href="https://github.com/nnamremmizxilef/fragmentmapper/releases/latest">Download Installers</a>
  &nbsp;&middot;&nbsp;
  <a href="docs/FragmentMapper_Manual.pdf">User Manual (PDF)</a>
  &nbsp;&middot;&nbsp;
  <a href="benchmarks/results/VALIDATION_REPORT.md">Validation Report</a>
  &nbsp;&middot;&nbsp;
  <a href="https://github.com/nnamremmizxilef/fragmentmapper/issues">Report an Issue</a>
</p>

---

FragmentMapper opens raw `.fsa` and unencrypted `.hid` capillary-electrophoresis traces strictly read-only, calibrates internal size standards, scores diploid and multi-allelic microsatellites (plus experimental AFLP presence–absence runs), and exports tables, figures, and PDF reports. Everything runs locally on your machine with no license server and no background network calls.

![FragmentMapper main workspace](docs/images/01_samples_tab.png)

## Install

Download a standalone installer for your platform from [GitHub Releases](https://github.com/nnamremmizxilef/fragmentmapper/releases/latest):

| Platform | File | First-launch note |
| :--- | :--- | :--- |
| macOS (Apple Silicon) | `FragmentMapper-0.4.4-macos-arm64.dmg` | Drag to Applications. On first launch, right-click &rarr; Open (or allow in System Settings &rarr; Privacy & Security). |
| Windows 10 / 11 | `FragmentMapper-0.4.4-Setup.exe` *(or Portable `.zip`)* | If SmartScreen prompts, click More info &rarr; Run anyway. |
| Linux (`x86_64`) | `FragmentMapper-0.4.4-Linux-x86_64.tar.gz` | Extract and run `./FragmentMapper/FragmentMapper`. |

Or run directly from source with Python 3.10+:

```bash
pip install -r requirements.txt
python -m fragmentmapper
```

On macOS or Windows you can also double-click `Start_FragmentMapper_Mac.command` or `Start_FragmentMapper_Windows.bat` in the repository folder. To check for updates later when online, use **Help &rarr; Check for Updates...** (downloads are verified against the release `SHA256SUMS.txt` manifest before installation).

## Quick Start

Want to explore the interface before loading lab data? Click **Load Demo Project** (`Ctrl+Shift+D`) in the sidebar. It builds an offline 8-sample microsatellite run covering clean calls, a historical mismatch, an off-bin microvariant, low-signal/pull-up peaks, and positive/negative controls.

For your own plates:

1. Create a project (**+ New Project**) or import an entire plate folder (**Import Folder...**). Expand any project in the sidebar to jump straight to individual samples.
2. Assign a **Panel**, **Size Standard**, and **Analysis Method** (select rows and use **Set for Selected** or double-click any dropdown cell to apply to all selected rows).
3. Click **Analyze** (`Ctrl+R`) to calibrate ladders and call alleles.
4. Check any yellow or red sizing flags in **Size Match Editor** (`Ctrl+M`), then review traces in **Display Plots** (`Ctrl+L`). Right-click any peak or bin to edit calls, adjust bins, or align a per-project mobility offset, and tick **Reviewed** as you go.
5. Export genotype tables (**Quick Export** above the Genotypes table) or open **Export / Report** (`Ctrl+P`) for vector figures, renamed `.fsa` copies, and full PDF reports.

## Main Features

- **Unified Sidebar & Tabbed Workspace:** Group runs into nested folders, expand projects directly in the `PROJECTS` sidebar with quick QC filter chips (`All`, `Low SQ`, `Flagged`, `Unrev`), and `Cmd`/`Ctrl`-click multiple samples to sync docked tools (`Samples Plot`, `Size Match Editor`, `Sample Inspector`, `Export & Print Studio`) live — no duplicate inner sidebars when docked, with one-click **Pop Out** restoring each tool's own sample sidebar for dual-monitor work. Moving or removing items never touches raw `.fsa` files on disk, and relinking moved folders checks SHA-1 file hashes.
- **Interactive Electropherograms:** Stack channels or split dyes into separate panes, overlay multiple samples per channel with hover inspection, toggle shaded spectral pull-up peaks, open the live Peak Table drawer, and edit calls, bins, or per-project mobility offsets with full Undo/Redo.
- **Size Match Editor & Sample Inspector:** Always loads the full project roster with `‹ / ›` sample stepping, single-sample manual peak assignment, and an explicit `Batch:` scope selector (`This sample only`, `Selected`, `Low / Check SQ`, or `All samples`) for ladder fragment exclusions, algorithm switches, and `Override SQ`. Open **Sample Inspector** (`Ctrl+I`, right-click any project/sample, or click **Inspect Raw / EPT** in the Samples tab) to browse raw traces, ABIF tags, and 2×2 capillary EPT telemetry.
- **Export & Print Studio:** A top `Samples:` scope bar synced live with your sidebar selection controls which samples are included across Plots, Tables, and PDF Reports. Export Long, Wide, or Binary 0/1 (AFLP) tables in TSV, CSV, or HTML with explicit controls to exclude `STALE` manual edits (flagged automatically whenever settings change) and filter to **Reviewed samples only**.
- **Local SQLite Archive:** Index multi-year run folders and search across plates, dates, instruments, markers, allele ranges, and quality flags (`Ctrl+F`) with saved smart filters.

![Electropherogram viewer](docs/images/02_electropherogram_plot.png)

![Project-aware Sample Inspector and EPT telemetry](docs/images/08_sample_inspector_ept.png)

![Export and Print Studio](docs/images/06_export_studio.png)

Full window-by-window walkthroughs, quality flag definitions (`SQ`, `GQ`, `OB`, `LP`, `HB`, `PU`, `SP`, `STALE`), method recommendations, keyboard shortcuts, and algorithm equations are in the [User Manual (PDF)](docs/FragmentMapper_Manual.pdf).

## Command-Line Interface

FragmentMapper also ships a headless CLI for batch runs and server pipelines:

```bash
# Score .fsa files and write a tab-delimited genotype table
python -m fragmentmapper.cli analyse \
    --panels Kit_Panels.txt --bins Kit_Bins.txt \
    --panel MyPanel --std "Standard_500(-250)_Orange" \
    -o genotypes.txt run01/*.fsa

# Check size-standard calibration across a folder
python -m fragmentmapper.cli sizing --std "Standard_500(-250)_Orange" run01/*.fsa

# Index historical .fsa folders into a searchable SQLite archive
python -m fragmentmapper.cli index --archive lab_archive.sqlite /path/to/SSR_Runs
```

## Built-In Size Standards & Reagent Compatibility

FragmentMapper uses vendor-neutral preset names in the GUI and CLI. Pick the preset matching your internal size-standard tube (custom fragment-length vectors can also be added in **Panel Manager**):

| Preset Name | Dye | Fragments (nt) | Compatible Commercial Reagent Standard |
| :--- | :--- | :--- | :--- |
| `Standard_500_Orange` | Orange | 16 (35–500) | GeneScan™ 500 LIZ™ |
| `Standard_500(-250)_Orange` | Orange | 15 (35–500, no 250) | GeneScan™ 500 LIZ™ (excluding anomalous 250 nt peak) |
| `Standard_500_Red` | Red | 16 (35–500) | GeneScan™ 500 ROX™ |
| `Standard_500(-250)_Red` | Red | 15 (35–500, no 250) | GeneScan™ 500 ROX™ (excluding 250 nt peak) |
| `Standard_400HD_Red` | Red | 21 (50–400) | GeneScan™ 400HD ROX™ |
| `Standard_500_23frag_Red` | Red | 23 (70–500) | 23-fragment 70–500 nt ROX™ / Red AFLP ladder |
| `Standard_600_Orange` | Orange | 36 (20–600) | GeneScan™ 600 LIZ™ (v2.0) |

## Benchmarks & Validation (`v0.4.0`–`v0.4.4` Analytical Core)

All benchmarks follow the protocol in [`benchmarks/PROTOCOL.md`](benchmarks/PROTOCOL.md), using SHA-256-verified public datasets (`benchmarks/dataset_manifest.sha256`) and installable environment files (`benchmarks/requirements_bench.txt`, `benchmarks/requirements_fraggler.txt`, `benchmarks/install_r_deps.R`). Benchmarks ran cleanly on commits `83443ae` / `78ff87c` (`git_dirty=false`); all analytical algorithm and export modules (`abif.py`, `peaks.py`, `sizing.py`, `analysis.py`, `panels.py`, `project.py`, `tables.py`) remain byte-identical across `v0.4.0`–`v0.4.4` (`v0.4.1`–`v0.4.4` add GUI workflows/polish and the per-marker `calls.review_status` metadata column in `archive.py` with zero changes to sizing, peak calling, or genotype scoring logic).

> **Scope & upcoming freeze note:** All six public datasets below were visible during v0.1.4–v0.3.0 development. Cross-validation on these cohorts therefore measures bin-learning generalization and developmental behavior rather than an untouched prospective test. `v0.4.4` is open for colleague usability feedback; prior to accessing unseen laboratory validation runs, the planned **`v0.5.0`** release will be frozen and archived on Zenodo under Section 5 of [`benchmarks/PROTOCOL.md`](benchmarks/PROTOCOL.md) (primary/secondary metrics, permitted dataset-specific panel/bin inputs, and no-post-hoc-retuning rule). Algorithm-seeded ladder annotations from v0.3.0 were removed in v0.4.0 to eliminate incorporation bias; independent human manual ladder labeling is supported via the interactive GUI `benchmarks/annotate_ladders_blind.py` (not an automated script — it displays raw ladder fluorescence and unlabeled peak candidates without loading any tool's predictions).

![Validation benchmarks](docs/images/09_validation_benchmarks.png)

### Multi-Dataset Calibration (`n = 4,782` `.fsa` traces)

| Dataset | Instrument & Assay | Size Standard | Traces | Pass (`SQ ≥ 0.75`) | Median LOO `\|Δbp\|` |
| :--- | :--- | :--- | ---: | ---: | ---: |
| Banayo et al. (2023) — Pigs | 3730xl, 4-dye SSR | `Standard_400HD_Red` | 1,518 | 100.0% | 0.092 bp |
| Lasala et al. (2018) — Turtles 2013–15 | 3730, 5-dye SSR | `Standard_500(-250)_Orange` | 929 | 95.8% | 0.688 bp |
| Lasala et al. (2020) — Turtles 2016 | 3730, 5-dye SSR | `Standard_500(-250)_Orange` | 611 | 93.0% | 0.582 bp |
| Vašek et al. (2017) — *Plukenetia* | Model 310 (`MTRX`), 5-dye AFLP | `Standard_600_Orange` | 852 | 99.7% | 0.229 bp |
| Poelchau & Hamrick (2012) — *B. simaruba* | 3730, 4-dye AFLP | `Standard_500_23frag_Red` | 860 | 99.2% | 0.139 bp |
| Kuesters et al. (2025) — `pooledpeaks` | 3730 + SeqStudio, 5-dye SSR | `Standard_600_Orange` | 12 | 100.0% | 0.151 bp |
| **Total (6 datasets, 5 groups)** | **4 models, 4- & 5-dye** | **4 standards** | **4,782** | **98.08%** | **0.1825 bp** |

- All 4,782 `.fsa` traces parsed with 100% EPT telemetry recovery; 8/8 encrypted ABIF v3.00 `.hid` files (NCBI OSIRIS) were cleanly detected and rejected. Automatic `MTRX(4)` deconvolution lifted legacy Model 310 calibration from 90.0% to 100.0% (`n = 100`).
- **Banayo et al. (2023) Philippine pigs (196 individuals × 20 SSRs, `n = 3,761` genotypes; whole-pig clustered bootstrap 95% CIs):**
  - **Whole-plate transfer (headline new-plate estimate):** **82.32%** exact diploid GT (`81.01–83.62%`) / **89.62%** alleles when holding out intact CE laboratory plates (`AbifFile.header().container`, 6–13 plates per multiplex panel `G1`–`G7`; `95.20%` GT within `GQ ≥ 0.75` with `67.0%` retained / `33.0%` flagged). Under identical settings (`peak_preserving`, `120 RFU`, `±0.65 bp`), holding out individuals rather than whole plates yields **86.71%** GT (`85.48–87.95%`), giving an exact same-config plate effect of **−4.39 percentage points**.
  - **Shipped `Microsatellite Default` (`50 RFU`, `peak_preserving`, `+1-bp rescue`, `auto_bins`, individual-grouped CV):** **84.37%** GT (`82.77–85.92%`); **94.03%** GT at `GQ ≥ 0.75` (`70.0%` retained, `30.1%` flagged).
  - **Nested 5×4 CV (inner grid tuning, individual-grouped upper bound):** **88.04%** exact diploid GT (`86.88–89.22%`) / **93.17%** alleles; **95.58%** GT at `GQ ≥ 0.75` (`71.6%` retained, `28.4%` flagged), flagging 38/42 (90.5%) unseen test alleles.
  - **Baseline trade-off (`120 RFU`, `±0.65 bp`):** `rolling_min` edges out `peak_preserving` on flat-baseline Banayo pigs (**87.64%** vs. **86.71%**, paired whole-pig Δ = `-0.93%`, cluster 95% CI `-1.63` to `-0.26%`, cluster perm. *p* = `0.014`). `peak_preserving` remains the shipped default because it avoids under-calling peaks on sloping-baseline 5-dye traces (e.g., `+6.57 pp` on Lasala et al. turtles: `89.58%` vs. `83.01%`); `rolling_min` is one click away in the Method Editor for clean flat-baseline plates.
  - **Cross-plate repeatability:** Across 25 `S0005` anchor runs (`Anchor samples/`, excluded from CV folds and with anchor IDs `N182`/`Q475` excluded from bin fitting), repeatability was **96.0%** (sizing SD min `0.076`, median `0.111`, max `0.140 bp`).
- **Developmental & experimental checks:** Lasala et al. (2020) loggerhead turtles (37-animal family; bins from `llz526*.txt`): 89.58% GT (`84.56–93.82%`) with `peak_preserving` vs. 83.01% with `rolling_min`. Poelchau & Hamrick (2012) *B. simaruba* AFLP (preliminary/experimental, uncurated bins, 89,072 binary calls): 79.70% concordance (`79.09–80.29%`) and 74.45% replicate repeatability across 38 pairs (manual bin/RFU curation is required for production AFLP). Kuesters et al. (2025) `pooledpeaks`: replicate sizing SD 0.0964 bp (`≤ 0.8 bp`, 122/211 peaks) and software-to-software `Shae_10` frequency agreement *r* = 0.9999 (`n = 33`).
- **Speed & archive scaling:** End-to-end scoring of 1,518 Banayo traces took 35.9 s (42.3 traces/s). Real `.fsa` disk indexing (`Archive.import_folder`) indexed 1,518 files in 2.10 s (722 files/s). Across 100,000 indexed records (69.3 MB SQLite), multi-facet search stays at 5.0 ms median (33.9 ms p95).

### Peer Comparison: FragmentMapper vs. Fragman (R) & Fraggler (Python, Sizing Only)

Evaluated on identical stratified `.fsa` traces (`n = 512`) under harmonized calibration criteria (`≥ 6` peaks, 200-point monotonic fitted curve, `≥ 6`-peak median LOO `≤ 1.0 bp`) and identical global 5-fold CV splits on Banayo pigs where both FragmentMapper and Fragman learn training bins strictly via their own callers (`call_marker` vs. `Fragman::score.markers`). `Fraggler` has no diploid SSR caller and is evaluated on sizing only. Full tables and RFU sensitivity sweeps are in [`benchmarks/results/PEER_COMPARISON.md`](benchmarks/results/PEER_COMPARISON.md).

![Peer comparison benchmarks](docs/images/10_peer_comparison.png)

| Benchmark | FragmentMapper `v0.4.0` | Fragman `1.1.0` (R) | Fraggler `3.0.3` (Python) |
| :--- | :---: | :---: | :---: |
| Harmonized calibration, defaults (`n = 512`) | **94.5%** (`50 RFU`) | 56.2% (`100 RFU`) | 19.3% (`200 RFU`) |
| Harmonized calibration, matched `50 / 100 / 200 RFU` | **94.5% / 93.2% / 90.6%** | 58.6% / 56.2% / 56.2% | 19.3% / 19.5% / 19.3% |
| Matched interior LOO error (`n = 460` common traces) | **0.234 bp** | 0.881 bp | — *(0.135 bp on 3-way `n = 114`)* |
| Banayo pigs 5-fold CV — matched `120 RFU / ±0.65 bp` | **86.68%** (`85.40–87.93%`) | 57.14% (`54.66–59.58%`) | *Excluded (sizing only)* |
| Banayo pigs 5-fold CV — documented defaults | **84.37%** (`82.72–85.93%`) | 36.96% (`34.74–39.20%`) | *Excluded (sizing only)* |
| Speed (512 calibration / 1,324 pig cohort) | **49.8 / 41.2 traces/s** | 4.9 / 5.3 traces/s | 45.0 traces/s / — |

Paired whole-pig cluster-bootstrap differences on Banayo pigs are **+29.54%** (95% CI `+27.20` to `+31.92%`, cluster perm. *p* < `0.0001`) at matched 120 RFU and **+47.41%** (95% CI `+45.15` to `+49.49%`, cluster perm. *p* < `0.0001`) at documented defaults. Where peer tools fail reflects specific chemistry and instrument scope rather than RFU tuning:
- **Fragman 1.1.0:** Passes its own `r ≥ 0.99` check on `97.1%` (`497/512`) of traces and `83%` unified on Banayo 400HD-ROX, but `209/497` traces exceed the harmonized `LOO ≤ 1.0 bp` gate under global `deg ≤ 5` polynomials (mainly 500-Orange turtles at `22–30%` and undeconvolved Model 310 traces at `65%`), and `storing.inds(channels=5)` fails to parse `6/6` 2022 SeqStudio `DATA5` files. In Banayo genotyping, `score.markers` lacks a dinucleotide 1-repeat heterozygote guard and drops weaker peaks at its `200 RFU / ±0.50 bp` default.
- **Fraggler 3.0.3 (sizing only):** Performs well on standard 4-dye 400HD-ROX (`93.0%` unified, `0.125 bp` LOO on Banayo pigs) and `50%` unified on `pooledpeaks`, confirming the harness works cleanly within Fraggler's clinical target scope; all remaining failures (`0/400`) stem from non-uniform/250-nt-excluded turtle ladders (`6–10%` even with built-in `ROX500`), the 23-fragment red AFLP ladder (`0%`), and un-deconvolved Model 310 traces (`0%` unified).

See [`VALIDATION_REPORT.md`](benchmarks/results/VALIDATION_REPORT.md) and [`PEER_COMPARISON.md`](benchmarks/results/PEER_COMPARISON.md) for complete breakdowns, per-fold tables, and quality-gate triage rates.

## References

- **Methods & peer tools:** Southern (1979) *Anal. Biochem.* 100:319–323; Elder & Southern (1983) *Anal. Biochem.* 128:227–231; Varma & Simon (2006) *BMC Bioinformatics* 7:91; Roberts et al. (2017) *Ecography* 40:913–929; Covarrubias-Pazaran et al. (2016) *BMC Genetics* 17:62 (`Fragman`); Rosenbaum & Larsson (2024) *JOSS* 9:6869 (`Fraggler`); Peccoud (2025) *PLOS ONE* 20:e0318806 (`STRyper`).
- **Validation datasets:** Banayo et al. (2023) `10.5061/dryad.b8gtht7gg`; Lasala et al. (2018) *PLOS ONE* 13:e0191615 (`10.5061/dryad.q2kf0`); Lasala et al. (2020) *Ecol. Evol.* 10:163–174 (`10.5061/dryad.t38b3k2`); Vašek et al. (2017) *PLOS ONE* 12:e0184259 (`10.5061/dryad.j702j`); Poelchau & Hamrick (2012) `10.5061/dryad.jr421`; Kuesters et al. (2025) *JOSS* 10:7853 (`10.21105/joss.07853`).

## Citation, Contributing & License

- **Citation:** Use [`CITATION.cff`](CITATION.cff) or GitHub's *Cite this repository* button.
- **Contributing:** Bug reports, validation datasets, and pull requests are welcome — see [`CONTRIBUTING.md`](CONTRIBUTING.md).
- **License & AI disclosure:** MIT License (Copyright © 2026 Felix Zimmermann). Standalone installers dynamically bundle PySide6/Qt under LGPLv3; see [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md). AI coding assistance was used during software implementation, documentation, and testing; all code and benchmark outputs were verified through 47 automated tests (macOS, Windows, and Linux CI), visual GUI inspection, and reproducible public benchmarks.

*GeneScan™, LIZ™, ROX™, and SeqStudio™ are trademarks of their respective owners and are mentioned solely to indicate reagent and instrument compatibility. FragmentMapper is an independent open-source project and is not affiliated with or endorsed by any commercial instrument or software manufacturer.*
