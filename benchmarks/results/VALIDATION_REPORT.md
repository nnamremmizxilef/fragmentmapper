# FragmentMapper v0.1.4 — Independent External Validation & Performance Report

Generated reproducibly via `benchmarks/download_datasets.py` and `benchmarks/run_validation.py` from **4,782 publicly archived `.fsa` traces** across **6 independent peer-reviewed studies** (plus **8 encrypted ABIF v3.00 `.hid` robustness checks**).

## 1. Multi-Study ABIF Compatibility, EPT Telemetry & Zero-Touch Calibration

| Study (DOI) | Assay / Instrument | Size Standard | Traces | Parsed | EPT Telemetry | Auto-Calib Pass (`SQ ≥ 0.75`) | Median `SQ` | Median LOO `|Δbp|` | Speed |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| Banayo et al. (2023) — Philippine Pigs (20 SSRs) (`10.5061/dryad.b8gtht7gg`) | Diploid SSR (4-dye) (3730) | `Standard_400HD_Red` | 1,518 | 100.0% | 100.0% | **1,518 / 1,518 (100.0%)** | 1.000 | 0.092 bp | 75.6 /s |
| SW Florida Loggerhead Sea Turtles 2013–2015 (SSRs) (`10.5061/dryad.q2kf0`) | Diploid SSR (5-dye) (3730) | `Standard_500(-250)_Orange` | 929 | 100.0% | 100.0% | **900 / 929 (96.9%)** | 0.949 | 0.689 bp | 112.2 /s |
| Loggerhead Sea Turtles 2016 Repeat Nests (SSRs) (`10.5061/dryad.t38b3k2`) | Diploid SSR + Repeats (5-dye) (3730) | `Standard_500(-250)_Orange` | 611 | 100.0% | 100.0% | **579 / 611 (94.8%)** | 0.942 | 0.588 bp | 109.0 /s |
| Plukenetia volubilis AFLP Genotyping Errors (`10.5061/dryad.j702j`) | Dominant AFLP (5-dye, Model 310) (310) | `Standard_600_Orange` | 852 | 100.0% | 100.0% | **849 / 852 (99.7%)** | 1.000 | 0.229 bp | 55.4 /s |
| Poelchau & Hamrick (2012) — B. simaruba AFLP (`10.5061/dryad.jr421`) | Dominant AFLP (4-dye) (3730) | `Standard_500_23frag_Red` | 860 | 100.0% | 100.0% | **853 / 860 (99.2%)** | 1.000 | 0.139 bp | 129.0 /s |
| Kuesters et al. (2025) — pooledpeaks Schistosoma (`10.21105/joss.07853`) | Pooled Multi-Allele SSR (5-dye) (3200/3730) | `Standard_600_Orange` | 12 | 100.0% | 100.0% | **12 / 12 (100.0%)** | 1.000 | 0.151 bp | 30.0 /s |
| **Total (6 Peer-Reviewed Studies)** | **3 instrument gens, 4- & 5-dye** | **4 standards** | **4,782** | **100.0%** | **100.0%** | **4,711 / 4,782 (98.52%)** | — | **0.184 bp** | **84.8 /s** |

- **Legacy Model 310 Multicomponent Deconvolution (`MTRX(4)`) Ablation** (*Plukenetia volubilis*, `n = 100` traces): without automatic `MTRX(4)` spectral deconvolution, auto-calibration passed on **98.0%** (`98/100`); with automatic `MTRX(4)` deconvolution enabled in `AbifFile.traces()`, auto-calibration jumped to **100.0%** (`100/100`).
- **Encrypted ABIF v3.00 `.hid` Robustness Check** (NCBI OSIRIS public-domain 6-dye v3.00 .hid suite (github.com/ncbi/osiris)): **8/8** encrypted `.hid` files were cleanly detected (`data_kind="encrypted"`) and rejected with a descriptive `ABIFError` without crashing or leaking raw bytes into metadata fields.

## 2. Internal Size-Standard Calibration Algorithm Precision (LOO Cross-Validation)

Leave-one-out cross-validation of every interior ladder fragment across all calibrated traces (`SQ ≥ 0.75`):

| Calibration Method | Calibrated Traces | Median `|Δbp|` | IQR `|Δbp|` | 95th Percentile `|Δbp|` | Mean `|Δbp|` |
|---|---:|---:|---:|---:|---:|
| `local_southern` | 4,711 | **0.1837 bp** | 0.3766 bp | 1.0099 bp | 0.3223 bp |
| `cubic_spline` | 4,711 | **0.2219 bp** | 0.4874 bp | 1.0952 bp | 0.3830 bp |
| `poly3` | 4,711 | **0.1848 bp** | 0.5400 bp | 0.9105 bp | 0.3526 bp |
| `poly2` | 4,711 | **0.7415 bp** | 0.8333 bp | 2.0000 bp | 0.9852 bp |

## 3. Empirical Diploid Microsatellite Concordance vs Published Reference Genotypes

### 3A. Banayo et al. (2023) — Philippine Pigs (196 Individuals × 20 ISAG–FAO Dinucleotide SSRs, `10.5061/dryad.b8gtht7gg`)

| Evaluation Tier | Locus Calls | Allele Concordance | Exact Diploid Genotype Concordance |
|---|---:|---:|---:|
| Tier 1 — Zero-Touch Uncalibrated Nominal Integer Bins (no kit `Bins.txt`) | 3,761 | 40.03% | 26.85% |
| Tier 2 — Strict 5-Fold CV Empirical Kit Bins (all unseen test calls) | 3,761 | **92.69%** | **87.42%** |
| Tier 2 — Automated Pass Gate (`GQ ≥ 0.75`, 71.2% of unseen calls) | 2,677 | **96.71%** | **94.36%** |
| Tier 2 — Flagged for Visual Review (`GQ < 0.75`) | 1,084 | 82.75% | 70.30% |

**Discordant-Call Failure-Mode Breakdown (Tier 2, all calls):**

| Failure Category | Count |
|---|---:|
| Off-Bin / Residual Mobility Shift (OB) | 181 |
| 1-Repeat (2 bp) Stutter / Calibration Shift | 178 |
| Saturation / Spectral Pull-Up (SP/PU) | 44 |
| Extra Allele / Stutter Called as Het | 26 |
| Other Peak / Multi-Peak Ambiguity | 26 |
| Allelic Dropout / Stutter-Suppressed Het | 18 |

### 3B. SW Florida Loggerhead Sea Turtles (2016) — 37 Individuals × 7 Tetranucleotide SSRs (`10.5061/dryad.t38b3k2`)

| Evaluation Tier | Locus Calls | Allele Concordance | Exact Diploid Genotype Concordance |
|---|---:|---:|---:|
| Tier 1 — Zero-Touch Nominal Bins | 259 | 48.65% | 33.59% |
| Tier 2 — Unsupervised `Run Mobility Offset` (all calls) | 259 | **81.47%** | **64.09%** |
| Tier 2 — Automated Pass Gate (`GQ ≥ 0.75`, 56.8% of calls) | 147 | **92.18%** | **84.35%** |

## 4. Dominant AFLP Scoring, Multi-Allele Pooled Peaks & Replicate Reproducibility

- **Poelchau & Hamrick (2012) *Bursera simaruba* AFLP** (`10.5061/dryad.jr421`, **588 trees × 152 loci = 89,376 binary 0/1 calls**): overall concordance **79.64%** (sensitivity 78.63%, specificity 80.65%, F1 79.44%, Cohen's κ = 0.5928).
- **AFLP Technical Replicate Repeatability** (`39` `_rep_` pairs, `5,928` locus comparisons): **73.60%** binary repeatability (mismatch error rate **26.40%**, median Jaccard **0.5833**).
- **Banayo et al. (2023) 25 Cross-Plate Anchor Runs** (`25` independent CE plates, `25` locus calls): genotype repeatability **96.00%**, median cross-plate sizing SD **0.1107 bp**.
- **Kuesters et al. (2025) `pooledpeaks` Technical Replicates & Pooled Frequencies** (`10.21105/joss.07853`, 6 `a`/`b` replicate pairs across 2012 Model 3730 & 2022 Model 3200/3500 runs, `122` shared peaks): replicate sizing SD **0.0964 bp** (median `|Δbp|` = 0.0419 bp; 2012 3730 SD = 0.1467 bp, 2022 3200 SD = 0.0488 bp); pooled `Shae_10` allele-frequency correlation against published frequencies **Pearson *r* = 0.9999** (MAE = 0.0017).

## 5. Computational Throughput, Peak Memory & SQLite Archive Scalability

- **Full End-to-End Batch Scoring** (`banayo2023_pigs`, `1,518` `.fsa` traces, `4,306` locus calls): **35.65 s** (**42.6 traces/s**, **120.8 calls/s**), peak RSS **257.7 MB**.

| Indexed Samples | Batch Index Rate | SQLite DB Size | Multi-Facet Search p50 | Multi-Facet Search p95 |
|---:|---:|---:|---:|---:|
| 1,000 | 112,098 /s | 0.82 MB | **0.09 ms** | 0.55 ms |
| 10,000 | 98,706 /s | 6.80 MB | **0.60 ms** | 3.21 ms |
| 50,000 | 87,871 /s | 33.95 MB | **2.69 ms** | 16.44 ms |
| 100,000 | 78,184 /s | 68.41 MB | **5.26 ms** | 35.67 ms |
