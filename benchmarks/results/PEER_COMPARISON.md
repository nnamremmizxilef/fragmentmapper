# FragmentMapper v0.3.0 — Fair Head-to-Head Peer Comparison (Fragman & Fraggler-Sizing)

Reproducible comparison of **FragmentMapper v0.3.0** against **Fragman 1.1.0** (R/CRAN; Covarrubias-Pazaran et al., 2016) and **Fraggler 3.0.3** (Python/PyPI; Rosenbaum & Larsson, 2024) using pinned environments (`benchmarks/requirements_bench.txt`) on identical publicly archived `.fsa` traces, identical size standards, identical RFU thresholds, and identical leak-free 5-fold CV splits (training-fold-only allele catalogues and marker search windows).

> **Scope & Fairness Policy:**
> - **`Fragman 1.1.0`** is run with its complete documented R workflow (`storing.inds` + `ladder.info.attach(method="iter2", ladd.init.thresh=100)` + `score.markers(ploidy=2, shift=0.8)`).
> - **`Fraggler 3.0.3`** is designed as a general fragment/paralogue-ratio sizing toolkit without a diploid microsatellite stutter-calling engine. It is therefore evaluated **strictly on native size-standard calibration, LOO precision, and 50-trace ladder peak identity** (and explicitly **excluded** from diploid SSR genotyping). The explicit known size-standard channel is supplied to `Fraggler` because its stock auto-channel detector selected the true ladder channel on 60.74% of traces. On both Florida Loggerhead Turtle datasets, `Fraggler` is also evaluated using its built-in `ROX500` ladder (including the `250 nt` fragment).
> - **`STRyper` (Peccoud, 2025):** Native macOS Swift GUI application without a headless CLI batch runner; compared architecturally in the documentation and scheduled for the interactive multi-operator evaluation study.

## 1. Multi-Dataset Calibration (`n = 512` Stratified Traces, Unified & Native Criteria)

**Unified objective pass criterion:** strictly monotonic scan-to-size fit, `≥ 6` assigned ladder peaks, and median interior LOO `|Δbp| ≤ 1.0 bp` (computed with each tool's own calibration model).

| External Dataset (Size Standard) | Traces | FM Unified (Native `SQ≥0.75`) | Fragman Unified (Native `r≥0.99`) | Fraggler Unified (Native Fit) | FM LOO `|Δbp|` | Fragman LOO `|Δbp|` | Fraggler LOO `|Δbp|` |
|---|---:|---:|---:|---:|---:|---:|---:|
| Pigs SSR (400HD-R) | 100 | **100.0%** (100.0%) | 83.0% (83.0%) | 93.0% (94.0%) | **0.090 bp** | 0.315 bp | 0.125 bp |
| Turtles 13–15 (500-O) | 100 | **84.0%** (95.0%) | 22.0% (99.0%) | 0.0% (2.0%; ROX500: 10%) | **0.658 bp** | 1.182 bp | 33.281 bp |
| Turtles 2016 (500-O) | 100 | **88.0%** (95.0%) | 30.0% (100.0%) | 0.0% (1.0%; ROX500: 6%) | **0.613 bp** | 1.093 bp | 17.702 bp |
| Plukenetia 310 (600-O) | 100 | **100.0%** (100.0%) | 65.0% (100.0%) | 0.0% (35.0%) | **0.228 bp** | 0.874 bp | 10.072 bp |
| B. simaruba AFLP (500-R) | 100 | **100.0%** (100.0%) | 82.0% (83.0%) | 0.0% (0.0%) | **0.138 bp** | 0.132 bp | — |
| pooledpeaks (600-O) | 12 | **100.0%** (100.0%) | 50.0% (50.0%) | 50.0% (83.3%) | **0.151 bp** | 0.339 bp | 0.725 bp |
| **Overall (`n = 512` traces, 6 datasets)** | **512** | **94.5%** (98.0%) | **56.2%** (92.0%) | **19.3%** (27.7%) | **0.2233 bp** *(n=502)* | 0.8971 bp *(n=471)* | 0.1365 bp *(n=142)* |

**Matched-Subset Interior LOO Precision (commonly calibrated traces):**
- **FragmentMapper vs. Fragman (`n = 461` commonly calibrated traces):** FragmentMapper (`local_southern`) **0.2334 bp** median (P95 `1.01 bp`) vs. Fragman (`5th-order poly`) **0.8838 bp** median (P95 `1.49 bp`).
- **All Three Tools (`n = 121` commonly calibrated traces):** FragmentMapper **0.1055 bp** (P95 `0.26 bp`) vs. Fragman **0.3789 bp** (P95 `1.15 bp`) vs. Fraggler **0.1425 bp** (P95 `14.00 bp`).
- **Modern 5-dye (`DATA5`) SeqStudio compatibility:** On `pooledpeaks`, `Fragman 1.1.0` parses the 2012 Model 3730 files (`6/6`) but fails on all `6/6` 2022 **SeqStudio (`MODL 3200`)** files because `Fragman::storing.inds(channels=5)` hardcodes `DATA.105` instead of `DATA5`; FragmentMapper parses and calibrates all `12/12` (`100%`).
- **Non-uniform ladder gaps & `250 nt` sensitivity check:** On both Florida Loggerhead Turtle datasets, `Fraggler 3.0.3` calibrates `1–2%` with `Standard_500(-250)_Orange` AND similarly low rates even when given its own built-in `ROX500` (including the `250 nt` fragment), because its contiguous spacing check rejects the anomalous `250 nt` migration / `200→300 nt` gap.

## 1B. Independent 50-Trace Ladder Peak-Identity Ground Truth (`benchmarks/annotated_ladders_50.json`)

Evaluated across `49` valid ladders (`1,043` verified physical ladder peaks, `2,312` non-ladder candidate peaks) plus `1` authentic failed/noise-only capillary injection (`poelchau2012_trees_aflp__04`):

| Tool | Exact Peak-Identity Sensitivity (95% CI) | Precision | Exact F1 | Non-Ladder Specificity | Full-Ladder Exact Traces | Failed Injection Rejected |
|---|---:|---:|---:|---:|---:|---:|
| **FragmentMapper v0.3.0** | **97.22%** (96.04–98.06%) | **96.20%** | **96.71%** | **98.27%** | **24/49** | **1/1** |
| **Fragman 1.1.0 (R, `corr ≥ 0.99`)** | 54.65% (51.62–57.65%) | 56.44% | 55.53% | 83.09% | 6/49 | 1/1 |
| **Fraggler 3.0.3 (Python)** | 27.80% (25.17–30.60%) | 63.60% | 38.69% | 96.76% | 8/49 | 1/1 |

## 2. Fair Diploid Microsatellite Genotyping (FragmentMapper vs. Fragman)

### 2A. Banayo et al. (2023) Philippine Pigs — 196 Pigs × 20 Dinucleotide SSRs (Leak-Free 5-Fold CV, `120 RFU`)

Both tools build their allele catalogues, search windows, and empirical kit bin centres strictly from the 4 training folds (`novel_allele_n = 36` held-out test genotypes carry rare alleles absent from training). Off-bin `?` calls are strictly scored discordant.

| Tool & Scoring Protocol | Held-Out Calls | Allele Concordance (95% CI) | Exact Diploid GT Concordance (95% CI) | Cohort Runtime | Throughput |
|---|---:|---:|---:|---:|---:|
| **FragmentMapper v0.3.0 (All held-out calls)** | 3,761 | **92.20%** (91.57–92.78%) | **86.52%** (85.39–87.57%) | **34.2 s** | **38.8 traces/s** |
| **FragmentMapper v0.3.0 (`GQ ≥ 0.75` Pass Gate, 71.0% of calls)** | 2,670 | **96.72%** (96.21–97.17%) | **94.38%** (93.44–95.19%) | *(same run)* | *(built-in QC)* |
| **Fragman 1.1.0 (R, `score.markers`, leak-free 5-fold CV)** | 3,761 | 67.28% (66.21–68.33%) | 55.81% (54.22–57.39%) | 226.5 s | 5.8 traces/s |

### 2B. SW Florida Loggerhead Sea Turtles 2016 — 37 Individuals × 7 Tetranucleotide SSRs (Developmental Evaluation, `150 RFU`)

> **Developmental Evaluation Note:** Nominal allele lists were derived from published locus summaries and algorithm parameters were refined during development prior to freezing `v0.3.0`.

| Tool & Protocol | Locus Calls | Allele Concordance (95% CI) | Exact Diploid GT Concordance (95% CI) | Runtime |
|---|---:|---:|---:|---:|
| **FragmentMapper v0.3.0 — Tier 1 (Nominal Bins)** | 259 | 51.16% | 38.61% (32.89–44.66%) | 1.57 s |
| **FragmentMapper v0.3.0 — Tier 2 (`Run Mobility Offset`, all calls)** | 259 | **94.21%** (91.85–95.91%) | **89.58%** (85.26–92.74%) | *(included)* |
| **FragmentMapper v0.3.0 — Tier 2 (`GQ ≥ 0.75` Pass Gate, 68.0%)** | 176 | **97.16%** | **94.32%** (89.86–96.88%) | *(built-in QC)* |
| **Fragman 1.1.0 (R) — Tier 1 (Nominal Bins)** | 259 | 40.73% | 18.92% (14.62–24.13%) | 6.09 s |
| **Fragman 1.1.0 (R) — Tier 2 (Unsupervised Per-Marker Median Shift)** | 259 | 53.67% (49.36–57.92%) | 36.29% (30.68–42.31%) | *(included)* |

## 3. Wall-Clock Throughput Summary (Same Workstation)

| Benchmark Workload | FragmentMapper | Fragman (R) | Fraggler (Python) | FragmentMapper Speedup |
|---|---:|---:|---:|---:|
| 6-Dataset Calibration (`n = 512` traces) | **48.4 traces/s** (10.6 s) | 4.6 traces/s (112.3 s) | 38.7 traces/s (13.2 s) | **10.5×** vs Fragman, **1.3×** vs Fraggler |
| Banayo 20-SSR Cohort (`n = 1,324` traces, 5-fold CV) | **38.8 traces/s** (34.2 s) | 5.8 traces/s (226.5 s) | *(excluded — sizing only)* | **6.7×** vs Fragman |
