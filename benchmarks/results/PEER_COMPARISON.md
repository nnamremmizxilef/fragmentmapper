# FragmentMapper v0.2.1 — Head-to-Head Peer Comparison (Fragman & Fraggler)

Reproducible head-to-head comparison of **FragmentMapper v0.2.1** against two widely used open-source capillary-electrophoresis tools — **Fragman 1.1.0** (R/CRAN; Covarrubias-Pazaran et al., 2016) and **Fraggler 3.0.3** (Python/PyPI; Rosenbaum & Larsson, 2024) — evaluated on the **exact same external `.fsa` traces**, **identical size-standard definitions**, **identical RFU peak thresholds**, and **identical 5-fold cross-validation splits** (with every tool calibrating its own empirical kit bins strictly on its own 4 training folds so there is zero test leakage and zero cross-tool curve-offset bias).

> **Scope & Fairness Note:** Each peer tool was invoked with its documented idiomatic parameters (`Fragman`: `storing.inds` + `ladder.info.attach(method="iter2", ladd.init.thresh=100)` + `score.markers(ploidy=2, shift=0.8)`; `Fraggler`: `FsaFile` + `fit_ladder(min_size_standard_height=200, min_distance_between_peaks=20)` with the **explicit known size-standard channel** supplied because stock `find_size_standard_channel()` scans EPT voltage/current channels `DATA5–8` and auto-selected the true ladder channel on only 60.74% of traces). Note also that `Fraggler` is designed as a general fragment/peak sizing toolkit without built-in SSR stutter-chain modeling.

## 1. Multi-Study Zero-Touch Size-Standard Calibration & LOO Precision (`n = 512` Stratified Traces)

| External Study (Size Standard) | Traces | FragmentMapper Pass (`SQ ≥ 0.75`) | Fragman Pass (`corr ≥ 0.99`) | Fraggler Pass (`spline fit`) | FragmentMapper LOO `|Δbp|` | Fragman LOO `|Δbp|` | Fraggler LOO `|Δbp|` |
|---|---:|---:|---:|---:|---:|---:|---:|
| Pigs SSR (400HD-R) | 100 | **100.0%** (100) | 83.0% (83) | 94.0% (94) | **0.090 bp** | 0.315 bp | 0.125 bp |
| Turtles 13-15 (500-O) | 100 | **97.0%** (97) | 99.0% (99) | 2.0% (2) | **0.718 bp** | 1.182 bp | 33.281 bp |
| Turtles 2016 (500-O) | 100 | **96.0%** (96) | 100.0% (100) | 1.0% (1) | **0.634 bp** | 1.093 bp | 17.702 bp |
| Plukenetia 310 (600-O) | 100 | **100.0%** (100) | 100.0% (100) | 35.0% (35) | **0.228 bp** | 0.874 bp | 10.072 bp |
| B. simaruba AFLP (500-R) | 100 | **100.0%** (100) | 83.0% (83) | 0.0% (0) | **0.138 bp** | 0.132 bp | — |
| pooledpeaks (600-O) | 12 | **100.0%** (12) | 50.0% (6) | 83.3% (10) | **0.151 bp** | 0.339 bp | 0.725 bp |
| **Overall Pass Rate (`n = 512` traces, 6 studies)** | **512** | **98.6%** (505) | **92.0%** (471) | **27.7%** (142) | **0.2242 bp** *(n=505)* | 0.8971 bp *(n=471)* | 0.1365 bp *(n=142)* |

**Matched-Subset Interior LOO Precision (zero survivorship bias — identical calibrated traces):**
- **FragmentMapper vs. Fragman (`n = 464` common calibrated traces):** FragmentMapper (`local_southern`) **0.2341 bp** median (P95 `1.02 bp`) vs. Fragman (`5th-order poly`) **0.8863 bp** median (P95 `1.49 bp`).
- **All Three Tools (`n = 122` common calibrated traces, mostly Banayo Pigs & Plukenetia):** FragmentMapper **0.1057 bp** (P95 `0.26 bp`) vs. Fragman **0.3807 bp** (P95 `1.14 bp`) vs. Fraggler **0.1430 bp** (P95 `14.24 bp`).
- **Modern 5-dye (`DATA5`) compatibility:** On `pooledpeaks`, `Fragman 1.1.0` reads the 2012 Model 3730 files (`6/6`) but fails on all `6/6` 2022 Model 3200 files because `Fragman::storing.inds(channels=5)` hardcodes `DATA.105` instead of `DATA5`; FragmentMapper handles both seamlessly (`12/12 = 100%`).
- **Non-uniform ladder gaps (`Standard_500(-250)_Orange`):** `Fraggler 3.0.3`'s hardcoded `multiplier=2` maximum inter-peak distance check rejects the `200 → 300 nt` (`100 nt`) gap, limiting calibration on the two Florida turtle studies (`1–2%`), while FragmentMapper passes `97.0%` / `96.0%`.

## 2. Head-to-Head Diploid Microsatellite Genotyping Concordance

### 2A. Banayo et al. (2023) Philippine Pigs — 196 Pigs × 20 Dinucleotide SSRs (`3,761` Unseen 5-Fold CV Genotypes, Self-Calibrated Per Tool, `120 RFU`)

| Tool & Scoring Protocol | Unseen Test Calls | Allele Concordance | Exact Diploid GT Concordance | Cohort Runtime | Throughput |
|---|---:|---:|---:|---:|---:|
| **FragmentMapper v0.2.1 (All unseen calls)** | 3,761 | **92.69%** | **87.42%** | **31.7 s** | **41.8 traces/s** |
| **FragmentMapper v0.2.1 (`GQ ≥ 0.75` Pass Gate, 71.2% of calls)** | 2,677 | **96.71%** | **94.36%** | *(same run)* | *(built-in QC)* |
| **Fragman 1.1.0 (R, `score.markers`, self-calibrated 5-fold CV)** | 3,761 | 67.44% | 55.89% | 230.3 s | 5.7 traces/s |
| **Fraggler 3.0.3 (Python, `fit_ladder` + top-2 peak bins, self-calibrated 5-fold CV)** | 3,761 | 64.22% | 43.84% | 41.4 s | 32.0 traces/s |

### 2B. SW Florida Loggerhead Sea Turtles 2016 — 37 Individuals × 7 Tetranucleotide SSRs (`259` Genotypes, 100% Unsupervised, `150 RFU`)

| Tool & Protocol | Locus Calls | Allele Concordance | Exact Diploid GT Concordance | Runtime |
|---|---:|---:|---:|---:|
| **FragmentMapper v0.2.1 — Tier 1 (Nominal Bins)** | 259 | 51.16% | 38.61% | 1.50 s |
| **FragmentMapper v0.2.1 — Tier 2 (Unsupervised `Run Mobility Offset`, all calls)** | 259 | **94.21%** | **89.58%** | *(included)* |
| **FragmentMapper v0.2.1 — Tier 2 (`GQ ≥ 0.75` Pass Gate, 68.0%)** | 176 | **97.16%** | **94.32%** | *(built-in QC)* |
| **Fragman 1.1.0 (R) — Tier 1 (Nominal Bins)** | 259 | 40.73% | 18.92% | 6.28 s |
| **Fragman 1.1.0 (R) — Tier 2 (Unsupervised Per-Marker Median Shift)** | 259 | 53.67% | 36.29% | *(included)* |
| **Fraggler 3.0.3 (Python) — Tier 1 (Nominal Bins)** | 259 | 0.00% | 0.00% | 0.25 s |

> **Diagnostic Case Study (`LLZ526` / `E97_H1`):** Although `Fragman` reports `corr = 0.9998` on `Standard_500(-250)_Orange`, its global-correlation ladder finder mis-assigns the `200 nt` ladder peak onto an adjacent `+65 scan` sample crosstalk bleed-through peak (`scan 2714` vs true `2649`), causing its 5th-order polynomial to drift `-1.9 to -3.3 bp` across the `200–300 nt` gap. FragmentMapper's crosstalk-aware DP interval-rate matcher selects the true `200 nt` peak cleanly.

## 3. Wall-Clock Throughput Summary (Same Workstation)

| Benchmark Workload | FragmentMapper | Fragman (R) | Fraggler (Python) | FragmentMapper Speedup |
|---|---:|---:|---:|---:|
| 6-Study Calibration (`n = 512` traces) | **124.0 traces/s** (4.1 s) | 4.5 traces/s (112.9 s) | 40.7 traces/s (12.6 s) | **27.6×** vs Fragman, **3.0×** vs Fraggler |
| Banayo 20-SSR Cohort (`n = 1,324` traces, 5-fold CV) | **41.8 traces/s** (31.7 s) | 5.7 traces/s (230.3 s) | 32.0 traces/s (41.4 s) | **7.3×** vs Fragman, **1.3×** vs Fraggler |
