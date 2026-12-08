# FragmentMapper v0.3.0 — Reproducible External Validation & Performance Report

Generated reproducibly via `benchmarks/download_datasets.py` (checksums in `benchmarks/dataset_manifest.sha256`, pinned environments in `benchmarks/requirements_bench.txt`) and `benchmarks/run_validation.py` from **4,782 publicly archived `.fsa` traces** across **6 datasets from 5 independent research groups** (plus **8 encrypted ABIF v3.00 `.hid` robustness checks**).

Per-sample and per-locus audit tables are exported alongside this report in `benchmarks/results/pigs_cv_calls.csv`, `benchmarks/results/turtles_calls.csv`, and `benchmarks/results/per_locus_summary.csv`.

## 1. Multi-Dataset ABIF Compatibility, EPT Telemetry & Automated Calibration

| Dataset (DOI) | Assay / Instrument | Size Standard | Traces | Parsed | EPT | Pass (`SQ ≥ 0.75`) | Unified Pass (`LOO ≤ 1 bp`) | Median `SQ` | Median LOO `|Δbp|` | Speed |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Banayo et al. (2023) — Philippine Pigs (20 SSRs) (`10.5061/dryad.b8gtht7gg`) | Diploid SSR (4-dye) (3730) | `Standard_400HD_Red` | 1,518 | 100.0% | 100.0% | **1,518 / 1,518 (100.0%)** | 100.0% | 1.000 | 0.092 bp | 38.7 /s |
| SW Florida Loggerhead Sea Turtles 2013–2015 (SSRs) (`10.5061/dryad.q2kf0`) | Diploid SSR (5-dye) (3730) | `Standard_500(-250)_Orange` | 929 | 100.0% | 100.0% | **890 / 929 (95.8%)** | 78.9% | 0.947 | 0.688 bp | 62.0 /s |
| Loggerhead Sea Turtles 2016 Repeat Nests (SSRs) (`10.5061/dryad.t38b3k2`) | Diploid SSR + Repeats (5-dye) (3730) | `Standard_500(-250)_Orange` | 611 | 100.0% | 100.0% | **568 / 611 (93.0%)** | 90.0% | 0.941 | 0.582 bp | 61.7 /s |
| Plukenetia volubilis AFLP Genotyping Errors (`10.5061/dryad.j702j`) | Dominant AFLP (5-dye, Model 310) (310) | `Standard_600_Orange` | 852 | 100.0% | 100.0% | **849 / 852 (99.7%)** | 99.8% | 0.833 | 0.229 bp | 22.7 /s |
| Poelchau & Hamrick (2012) — B. simaruba AFLP (`10.5061/dryad.jr421`) | Dominant AFLP (4-dye) (3730) | `Standard_500_23frag_Red` | 860 | 100.0% | 100.0% | **853 / 860 (99.2%)** | 99.5% | 1.000 | 0.139 bp | 43.4 /s |
| Kuesters et al. (2025) — pooledpeaks Schistosoma (`10.21105/joss.07853`) | Pooled Multi-Allele SSR (5-dye) (3730/SeqStudio (3200)) | `Standard_600_Orange` | 12 | 100.0% | 100.0% | **12 / 12 (100.0%)** | 100.0% | 1.000 | 0.151 bp | 14.1 /s |
| **Total (6 Datasets, 5 Research Groups)** | **4 instrument models, 4- & 5-dye** | **4 standards** | **4,782** | **100.0%** | **100.0%** | **4,690 / 4,782 (98.08%)** (97.65–98.43%) | **94.50%** | — | **0.182 bp** | **39.1 /s** |

- **Legacy Model 310 Multicomponent Deconvolution (`MTRX(4)`) Ablation** (*Plukenetia volubilis*, `n = 100` traces): without automatic `MTRX(4)` spectral deconvolution, calibration passed on **90.0%** (`90/100`); with automatic `MTRX(4)` deconvolution enabled in `AbifFile.traces()`, calibration increased to **100.0%** (`100/100`).
- **Encrypted ABIF v3.00 `.hid` Robustness Check** (NCBI OSIRIS public-domain 6-dye v3.00 .hid suite (github.com/ncbi/osiris@362c0ec)): **8/8** encrypted `.hid` files were cleanly detected (`data_kind="encrypted"`) and rejected with a descriptive `ABIFError`.

### 1B. Independent 50-Trace Ladder Peak-Identity Ground-Truth Validation

Evaluated on `benchmarks/annotated_ladders_50.json` (**49 valid ladders** with **1,043 verified physical ladder peaks** and **2,312 non-ladder candidate peaks**, plus **1 failed/noise-only capillary injection**):

- **Exact Fragment-Identity Sensitivity (Recall):** **97.22%** 95% CI (96.04–98.06%) (`1,014 / 1,043` peaks within `±4` scans with exact size label).
- **Exact Fragment-Identity Precision:** **96.20%** 95% CI (94.87–97.20%) (`0` wrong-label + `40` spurious peaks).
- **Exact Fragment-Identity F1:** **96.71%**.
- **Non-Ladder Candidate Specificity:** **98.27%** 95% CI (97.65–98.73%) against `2,312` background/crosstalk candidate peaks.
- **Full-Ladder Exact Trace Match:** **24 / 49 (49.0%)** valid traces matched every single peak with zero errors.
- **Failed-Injection Specificity Control:** **1 / 1** cleanly rejected (`SQ < 0.75`).

## 2. Internal Size-Standard Calibration Algorithm Precision (Interior LOO)

Leave-one-out cross-validation of interior ladder fragments across all calibrated traces (`SQ ≥ 0.75`):

| Calibration Method | Calibrated Traces | Median `|Δbp|` | IQR `|Δbp|` | 95th Percentile `|Δbp|` | Mean `|Δbp|` |
|---|---:|---:|---:|---:|---:|
| `local_southern` | 4,690 | **0.1825 bp** | 0.3751 bp | 1.0043 bp | 0.3197 bp |
| `cubic_spline` | 4,690 | **0.2208 bp** | 0.4812 bp | 1.0919 bp | 0.3799 bp |
| `poly3` | 4,690 | **0.1829 bp** | 0.5363 bp | 0.9052 bp | 0.3481 bp |
| `poly2` | 4,690 | **0.6854 bp** | 0.8299 bp | 1.9899 bp | 0.9783 bp |

## 3. Empirical Diploid Microsatellite Concordance vs. Published Reference Genotypes

All calls are evaluated strictly: incomplete off-bin calls (`?`) are never dropped or duplicated into homozygotes (`120/?` is scored strictly discordant).

### 3A. Banayo et al. (2023) — Philippine Pigs (196 Individuals × 20 ISAG–FAO Dinucleotide SSRs, `10.5061/dryad.b8gtht7gg`)

Strict 5-fold cross-validated empirical bin calibration (training-fold-only allele catalogues and marker search bounds; zero test-fold alleles in bin definitions):

| Evaluation Tier / Preset | Held-Out Calls | Allele Concordance (95% CI) | Exact Diploid GT Concordance (95% CI) | Off-Bin `?` Rate |
|---|---:|---:|---:|---:|
| Tier 1 — Uncalibrated Nominal Integer Bins (`120 RFU`) | 3,761 | 39.91% | 26.62% (25.23–28.05%) | 66.55% |
| Tier 2 — Unsupervised `Run Mobility Offset` on Nominal Bins (`120 RFU`) | 3,761 | 60.29% | 45.92% (44.33–47.51%) | 34.09% |
| Tier 3 — Leak-Free 5-Fold CV (`120 RFU`, `peak_preserving`, **All held-out calls**) | 3,761 | **92.20%** (91.57–92.78%) | **86.52%** (85.39–87.57%) | 5.80% |
| Tier 3 — Leak-Free 5-Fold CV (`120 RFU`, in-catalogue subset only) | 3,725 | 92.70% | 87.36% (86.25–88.38%) | — |
| Tier 3 — Automated Pass Gate (`GQ ≥ 0.75`, **71.0%** of held-out calls) | 2,670 | **96.72%** (96.21–97.17%) | **94.38%** (93.44–95.19%) | — |
| Tier 3 — Flagged for Visual Review (`GQ < 0.75`, 29.0% of calls) | 1,091 | 81.12% | 67.28% | — |
| Shipped `Microsatellite Default` (`50 RFU`, `peak_preserving`, all held-out) | 3,761 | 91.48% | 85.80% (84.65–86.88%) (`GQ≥0.75`: 94.04% on 71.3%) | 6.54% |
| Ablation: Legacy `rolling_min` Baseline (`120 RFU`, all held-out) | 3,761 | 92.86% | 87.64% (86.55–88.65%) (`GQ≥0.75`: 95.42% on 70.8%) | 5.58% |

- **Novel Held-Out Alleles:** `36` held-out test genotypes carried at least one rare allele absent from the 4 training folds; FragmentMapper flagged **33 / 36 (91.7%)** cleanly as off-bin (`?`/`OB`) or `GQ < 0.75` for visual review.
- **Why Tier 2 Unsupervised Offset is ~46%:** Without a kit `Bins.txt` file, several Banayo dinucleotide markers exhibit systematic ±2–4 bp dye/kit offsets exceeding one repeat unit; unsupervised nearest-integer shift locks onto the wrong repeat phase, confirming why kit bin definitions (Tier 3) or visual bin alignment are required for dinucleotide panels.

**Discordant-Call Failure-Mode Breakdown (Tier 3, `120 RFU`, all held-out calls):**

| Failure Category | Count |
|---|---:|
| Off-Bin / Residual Mobility Shift (OB) | 218 |
| 1-Repeat (2 bp) Stutter / Calibration Shift | 176 |
| Saturation / Spectral Pull-Up (SP/PU) | 42 |
| Extra Allele / Stutter Called as Het | 26 |
| Other Peak / Multi-Peak Ambiguity | 26 |
| Allelic Dropout / Stutter-Suppressed Het | 19 |

### 3B. SW Florida Loggerhead Sea Turtles (2016) — 37 Individuals × 7 Tetranucleotide SSRs (`10.5061/dryad.t38b3k2`)

> **Developmental Evaluation Note:** Nominal allele lists derived from published locus summaries; algorithm parameters were refined during development prior to the v0.3.0 freeze (not an independent out-of-sample test).

| Evaluation Tier / Preset | Locus Calls | Allele Concordance (95% CI) | Exact Diploid GT Concordance (95% CI) |
|---|---:|---:|---:|
| Tier 1 — Nominal Bins (`150 RFU`) | 259 | 51.16% | 38.61% (32.89–44.66%) |
| Tier 2 — `Run Mobility Offset` (`150 RFU`, `peak_preserving`, all calls) | 259 | **94.21%** (91.85–95.91%) | **89.58%** (85.26–92.74%) |
| Tier 2 — Automated Pass Gate (`GQ ≥ 0.75`, 68.0% of calls) | 176 | **97.16%** | **94.32%** (89.86–96.88%) |
| Shipped `Microsatellite Default` (`50 RFU`, `peak_preserving`, +Offset) | 259 | 94.21% | 89.58% (`GQ≥0.75`: 94.35% on 68.3%) |
| Ablation: Legacy `rolling_min` (`150 RFU`, +Offset) | 259 | 89.77% | 83.01% (`GQ≥0.75`: 94.05% on 64.9%) |

## 4. Preliminary AFLP Scoring, Pooled-Peak Agreement & Replicate Reproducibility

- **Poelchau & Hamrick (2012) *Bursera simaruba* AFLP (Preliminary / Experimental)** (`10.5061/dryad.jr421`, **586 calibrated trees × 152 loci = 89,072 binary 0/1 calls**): uncurated nominal-bin concordance **79.70%** 95% CI (79.44–79.97%) (sensitivity 78.72%, specificity 80.69%, F1 79.50%, Cohen's κ = 0.5941). *Caveat:* AFLP support is preliminary/experimental and requires manual bin curation and locus-specific RFU thresholds to reach publication-grade error rates.
- **AFLP Technical Replicate Repeatability** (`38` `_rep_` pairs, `5,776` locus comparisons): **74.45%** 95% CI (73.31–75.55%) (mismatch error **25.55%**, median Jaccard **0.5905**).
- **Banayo et al. (2023) 25 Cross-Plate Anchor Runs (`S0005`)** (`25` runs, `25` locus calls): genotype repeatability **96.00%** 95% CI (80.46–99.29%); cross-plate sizing SD across allele series: **min 0.0763 bp**, **median 0.1107 bp**, **max 0.1400 bp**.
- **Kuesters et al. (2025) `pooledpeaks` Technical Replicates & Software Agreement** (`10.21105/joss.07853`, 6 `a`/`b` pairs across 2012 Model 3730 & 2022 SeqStudio `MODL 3200`, `211` peaks detected in replicate `a`):
  - At `≤ 0.8 bp` matching cutoff: `122/211` (57.8%) matched peaks, median `|Δbp|` = **0.0419 bp**, SD = **0.0964 bp** (2012 Model 3730: `0.1467 bp`; 2022 SeqStudio: `0.0488 bp`).
  - At `≤ 1.0 bp` matching cutoff: `130/211` (61.6%) matched peaks, median `|Δbp|` = **0.0501 bp**, SD = **0.1871 bp**.
  - **Software-to-Software Pooled Frequency Agreement (proof of concept, `Shae_10`, `n = 33` allele-pool points):** Pearson *r* = **0.9999** (MAE = `0.0017`) against published `pooledpeaks` R output.

## 5. Computational Throughput, Real Disk Indexing & SQLite Scalability

- **End-to-End Batch Scoring (`banayo2023_pigs`):** `1,518` `.fsa` traces (`4,306` locus calls) in **39.50 s** (**38.4 traces/s**, **109.0 calls/s**), peak RSS **497.3 MB**.
- **Real `.fsa` Disk-Read + ABIF Parse + SHA-1 Indexing (`Archive.import_folder`):** `1,518` real Banayo `.fsa` files indexed in **2.13 s** (**711.3 files/s**, SQLite DB `1.14 MB`).
- **Synthetic SQLite Archive Scaling (raw SQLite metadata batch insert & indexed query latency, `1k → 100k` samples):**

| Indexed Samples | Raw SQLite Metadata Insert Rate | SQLite DB Size | Multi-Facet Search p50 | Multi-Facet Search p95 |
|---:|---:|---:|---:|---:|
| 1,000 | 83,243 rows/s | 0.83 MB | **0.13 ms** | 0.67 ms |
| 10,000 | 87,933 rows/s | 6.89 MB | **0.64 ms** | 3.48 ms |
| 50,000 | 80,935 rows/s | 34.41 MB | **2.61 ms** | 18.51 ms |
| 100,000 | 69,687 rows/s | 69.35 MB | **5.82 ms** | 38.94 ms |

## 6. Fair Head-to-Head Peer Comparison (Fragman & Fraggler-Sizing)

Evaluated reproducibly via `benchmarks/run_peer_comparison.py` (full report in [`PEER_COMPARISON.md`](PEER_COMPARISON.md)). `Fraggler` is benchmarked strictly on native size-standard calibration/sizing and excluded from diploid SSR genotyping.

- **6-Dataset Unified Objective Calibration (`n = 512`, monotonic + `≥ 6` peaks + median interior LOO `≤ 1.0 bp`):** FragmentMapper **94.5%** vs. Fragman `1.1.0` **56.2%** vs. Fraggler `3.0.3` **19.3%**.
- **50-Trace Independent Ladder Peak-Identity F1:** FragmentMapper **96.7%** vs. Fragman **55.5%** vs. Fraggler **38.7%**.
- **Matched-Subset Interior LOO Sizing Error (`n = 461` commonly calibrated traces):** FragmentMapper **0.2334 bp** vs. Fragman **0.8838 bp**.
- **Banayo Pigs 20-SSR (`n = 3,761` leak-free 5-fold CV, training-fold-only catalogues):** FragmentMapper **86.52%** exact GT / **92.20%** alleles (**94.38%** / **96.72%** at `GQ ≥ 0.75`) vs. Fragman **55.81%** / **67.28%**.
- **Loggerhead Turtles 7-SSR (`n = 259`, developmental):** FragmentMapper **89.58%** exact GT / **94.21%** alleles (**94.32%** at `GQ ≥ 0.75`) vs. Fragman (shifted) **36.29%** / **53.67%**.
- **Throughput:** 6-dataset calibration **48.4 traces/s** (10.5× vs. Fragman, 1.3× vs. Fraggler); Banayo 20-SSR cohort **38.8 traces/s** (6.7× vs. Fragman).
