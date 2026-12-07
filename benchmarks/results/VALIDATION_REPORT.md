# FragmentMapper v0.2.1 — Independent External Validation & Performance Report

Generated reproducibly via `benchmarks/download_datasets.py` and `benchmarks/run_validation.py` from **4,782 publicly archived `.fsa` traces** across **6 independent peer-reviewed studies** (plus **8 encrypted ABIF v3.00 `.hid` robustness checks**).

## 1. Multi-Study ABIF Compatibility, EPT Telemetry & Zero-Touch Calibration

| Study (DOI) | Assay / Instrument | Size Standard | Traces | Parsed | EPT Telemetry | Auto-Calib Pass (`SQ ≥ 0.75`) | Median `SQ` | Median LOO `|Δbp|` | Speed |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| Banayo et al. (2023) — Philippine Pigs (20 SSRs) (`10.5061/dryad.b8gtht7gg`) | Diploid SSR (4-dye) (3730) | `Standard_400HD_Red` | 1,518 | 100.0% | 100.0% | **1,518 / 1,518 (100.0%)** | 1.000 | 0.092 bp | 76.2 /s |
| SW Florida Loggerhead Sea Turtles 2013–2015 (SSRs) (`10.5061/dryad.q2kf0`) | Diploid SSR (5-dye) (3730) | `Standard_500(-250)_Orange` | 929 | 100.0% | 100.0% | **900 / 929 (96.9%)** | 0.949 | 0.689 bp | 112.0 /s |
| Loggerhead Sea Turtles 2016 Repeat Nests (SSRs) (`10.5061/dryad.t38b3k2`) | Diploid SSR + Repeats (5-dye) (3730) | `Standard_500(-250)_Orange` | 611 | 100.0% | 100.0% | **579 / 611 (94.8%)** | 0.942 | 0.588 bp | 113.3 /s |
| Plukenetia volubilis AFLP Genotyping Errors (`10.5061/dryad.j702j`) | Dominant AFLP (5-dye, Model 310) (310) | `Standard_600_Orange` | 852 | 100.0% | 100.0% | **849 / 852 (99.7%)** | 1.000 | 0.229 bp | 56.4 /s |
| Poelchau & Hamrick (2012) — B. simaruba AFLP (`10.5061/dryad.jr421`) | Dominant AFLP (4-dye) (3730) | `Standard_500_23frag_Red` | 860 | 100.0% | 100.0% | **853 / 860 (99.2%)** | 1.000 | 0.139 bp | 128.0 /s |
| Kuesters et al. (2025) — pooledpeaks Schistosoma (`10.21105/joss.07853`) | Pooled Multi-Allele SSR (5-dye) (3200/3730) | `Standard_600_Orange` | 12 | 100.0% | 100.0% | **12 / 12 (100.0%)** | 1.000 | 0.151 bp | 30.2 /s |
| **Total (6 Peer-Reviewed Studies)** | **3 instrument gens, 4- & 5-dye** | **4 standards** | **4,782** | **100.0%** | **100.0%** | **4,711 / 4,782 (98.52%)** | — | **0.184 bp** | **85.6 /s** |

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
| Tier 1 — Zero-Touch Nominal Bins | 259 | 51.16% | 38.61% |
| Tier 2 — Unsupervised `Run Mobility Offset` (all calls) | 259 | **94.21%** | **89.58%** |
| Tier 2 — Automated Pass Gate (`GQ ≥ 0.75`, 68.0% of calls) | 176 | **97.16%** | **94.32%** |

## 4. Dominant AFLP Scoring, Multi-Allele Pooled Peaks & Replicate Reproducibility

- **Poelchau & Hamrick (2012) *Bursera simaruba* AFLP** (`10.5061/dryad.jr421`, **588 trees × 152 loci = 89,376 binary 0/1 calls**): overall concordance **79.64%** (sensitivity 78.63%, specificity 80.65%, F1 79.44%, Cohen's κ = 0.5928).
- **AFLP Technical Replicate Repeatability** (`39` `_rep_` pairs, `5,928` locus comparisons): **73.60%** binary repeatability (mismatch error rate **26.40%**, median Jaccard **0.5833**).
- **Banayo et al. (2023) 25 Cross-Plate Anchor Runs** (`25` independent CE plates, `25` locus calls): genotype repeatability **96.00%**, median cross-plate sizing SD **0.1107 bp**.
- **Kuesters et al. (2025) `pooledpeaks` Technical Replicates & Pooled Frequencies** (`10.21105/joss.07853`, 6 `a`/`b` replicate pairs across 2012 Model 3730 & 2022 Model 3200/3500 runs, `122` shared peaks): replicate sizing SD **0.0964 bp** (median `|Δbp|` = 0.0419 bp; 2012 3730 SD = 0.1467 bp, 2022 3200 SD = 0.0488 bp); pooled `Shae_10` allele-frequency correlation against published frequencies **Pearson *r* = 0.9999** (MAE = 0.0017).

## 5. Computational Throughput, Peak Memory & SQLite Archive Scalability

- **Full End-to-End Batch Scoring** (`banayo2023_pigs`, `1,518` `.fsa` traces, `4,306` locus calls): **36.74 s** (**41.3 traces/s**, **117.2 calls/s**), peak RSS **233.5 MB**.

| Indexed Samples | Batch Index Rate | SQLite DB Size | Multi-Facet Search p50 | Multi-Facet Search p95 |
|---:|---:|---:|---:|---:|
| 1,000 | 107,386 /s | 0.82 MB | **0.11 ms** | 0.58 ms |
| 10,000 | 93,247 /s | 6.80 MB | **0.73 ms** | 3.55 ms |
| 50,000 | 84,588 /s | 33.95 MB | **2.95 ms** | 18.06 ms |
| 100,000 | 73,511 /s | 68.41 MB | **6.08 ms** | 37.84 ms |

## 6. Head-to-Head Peer Comparison (Fragman & Fraggler)

Evaluated reproducibly via `benchmarks/run_peer_comparison.py` on identical external `.fsa` traces, size standards, RFU thresholds, and per-tool self-calibrated 5-fold CV folds (full report in [`PEER_COMPARISON.md`](PEER_COMPARISON.md)):

- **6-Study Zero-Touch Calibration (`n = 512` traces):** FragmentMapper **98.6%** vs. Fragman `1.1.0` **92.0%** vs. Fraggler `3.0.3` **27.7%**.
- **Matched-Trace LOO Sizing Error (`n = 464` common traces):** FragmentMapper **0.2341 bp** vs. Fragman **0.8863 bp**.
- **Banayo Pigs 20-SSR (`n = 3,761` unseen 5-fold CV, self-calibrated):** FragmentMapper **87.42%** exact GT / **92.69%** alleles (**94.36%** / **96.71%** at `GQ ≥ 0.75`) vs. Fragman **55.89%** / **67.44%** vs. Fraggler **43.84%** / **64.22%**.
- **Loggerhead Turtles 7-SSR (`n = 259`, 100% unsupervised):** FragmentMapper **89.58%** exact GT / **94.21%** alleles (**94.32%** / **97.16%** at `GQ ≥ 0.75`) vs. Fragman (unsupervised shifted) **36.29%** / **53.67%** vs. Fraggler **0.00%**.
- **Throughput:** 6-study calibration **124.0 traces/s** (27.6× vs. Fragman, 3.0× vs. Fraggler); Banayo 20-SSR cohort **41.8 traces/s** (7.3× vs. Fragman, 1.3× vs. Fraggler).
