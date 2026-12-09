# FragmentMapper v0.4.0 — Reproducible Validation & Performance Report

Executed under Sections 1–4 of [`benchmarks/PROTOCOL.md`](../PROTOCOL.md) (Git commit `78ff87c6025c`, dirty=`False`, Sections 1–4 protocol SHA-256 `f753c74fd276e779`; `fragmentmapper/` Git tree SHA `b57605965b5fe324f56337563353c9f79550cf96`, byte-identical to frozen release `v0.4.0` — zero package code changes after benchmark execution; Section 5 of `PROTOCOL.md` pre-registers prospective external validation prior to tagging). Datasets verified via `benchmarks/download_datasets.py --verify-only` against `benchmarks/dataset_manifest.sha256` (**4,782 publicly archived `.fsa` traces** across **6 datasets from 5 independent research groups**, plus **8 encrypted ABIF v3.00 `.hid` robustness checks**).

> **Scope & Developmental Disclosure:** All public datasets below were visible during v0.1.4–v0.3.0 algorithm development. Nested and grouped cross-validation cleanly evaluates bin learning and hyperparameter selection without fold leakage, while prospective validation of the frozen v0.4.0 software requires an unseen external dataset (planned separately). All genotyping and AFLP confidence intervals use clustered bootstrap resampling of whole individuals/trees (`B = 2,000`, `seed = 42`).

Per-sample and per-locus audit tables are exported alongside this report in `benchmarks/results/pigs_cv_calls.csv`, `benchmarks/results/turtles_calls.csv`, and `benchmarks/results/per_locus_summary.csv`.

## 1. Multi-Dataset ABIF Compatibility, EPT Telemetry & Automated Calibration

| Dataset (DOI) | Assay / Instrument | Size Standard | Traces | Parsed | EPT | Pass (`SQ ≥ 0.75`) | Unified Pass (`LOO ≤ 1 bp`) | Median `SQ` | Median LOO `|Δbp|` | Speed |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Banayo et al. (2023) — Philippine Pigs (20 SSRs) (`10.5061/dryad.b8gtht7gg`) | Diploid SSR (4-dye) (3730) | `Standard_400HD_Red` | 1,518 | 100.0% | 100.0% | **1,518 / 1,518 (100.0%)** | 100.0% | 1.000 | 0.092 bp | 40.7 /s |
| Lasala et al. (2018) — Loggerhead Turtles 2013–2015 (`10.5061/dryad.q2kf0`) | Diploid SSR (5-dye) (3730) | `Standard_500(-250)_Orange` | 929 | 100.0% | 100.0% | **890 / 929 (95.8%)** | 78.9% | 0.947 | 0.688 bp | 67.2 /s |
| Lasala et al. (2020) — Loggerhead Turtles 2016 Repeats (`10.5061/dryad.t38b3k2`) | Diploid SSR + Repeats (5-dye) (3730) | `Standard_500(-250)_Orange` | 611 | 100.0% | 100.0% | **568 / 611 (93.0%)** | 90.0% | 0.941 | 0.582 bp | 67.4 /s |
| Vašek et al. (2017) — Plukenetia volubilis AFLP (`10.5061/dryad.j702j`) | Dominant AFLP (5-dye, Model 310) (310) | `Standard_600_Orange` | 852 | 100.0% | 100.0% | **849 / 852 (99.7%)** | 99.8% | 0.833 | 0.229 bp | 24.5 /s |
| Poelchau & Hamrick (2012) — B. simaruba AFLP (`10.5061/dryad.jr421`) | Dominant AFLP (4-dye) (3730) | `Standard_500_23frag_Red` | 860 | 100.0% | 100.0% | **853 / 860 (99.2%)** | 99.5% | 1.000 | 0.139 bp | 47.0 /s |
| Kuesters et al. (2025) — pooledpeaks Schistosoma (`10.21105/joss.07853`) | Pooled Multi-Allele SSR (5-dye) (3730/SeqStudio (3200)) | `Standard_600_Orange` | 12 | 100.0% | 100.0% | **12 / 12 (100.0%)** | 100.0% | 1.000 | 0.151 bp | 15.5 /s |
| **Total (6 Datasets, 5 Research Groups)** | **4 instrument models, 4- & 5-dye** | **4 standards** | **4,782** | **100.0%** | **100.0%** | **4,690 / 4,782 (98.08%)** (97.65–98.43%) | **94.50%** | — | **0.182 bp** | **41.9 /s** |

- **Legacy Model 310 Multicomponent Deconvolution (`MTRX(4)`) Ablation** (Vašek et al., 2017, `n = 100` traces): without automatic `MTRX(4)` spectral deconvolution, calibration passed on **90.0%** (`90/100`); with automatic `MTRX(4)` deconvolution enabled in `AbifFile.traces()`, calibration increased to **100.0%** (`100/100`).
- **Encrypted ABIF v3.00 `.hid` Robustness Check** (NCBI OSIRIS public-domain 6-dye v3.00 .hid suite (github.com/ncbi/osiris@362c0ec)): **8/8** encrypted `.hid` files were cleanly detected (`data_kind="encrypted"`) and rejected with a descriptive `ABIFError`.
- **Blinded Ladder Peak-Identity Validation:** The algorithm-seeded 50-trace ladder ground-truth script used in v0.3.0 was removed in v0.4.0 to eliminate incorporation bias. Independent blinded human ladder annotation and evaluation is supported via the standalone **interactive manual-labeling GUI** `benchmarks/annotate_ladders_blind.py` (not an automated script — it displays raw ladder fluorescence and unlabeled SciPy peak candidates for human clicking without loading predictions from any tool).

## 2. Internal Size-Standard Calibration Algorithm Precision (Interior LOO)

Leave-one-out cross-validation of interior ladder fragments across all calibrated traces (`SQ ≥ 0.75`):

| Calibration Method | Calibrated Traces | Median `|Δbp|` | IQR `|Δbp|` | 95th Percentile `|Δbp|` | Mean `|Δbp|` |
|---|---:|---:|---:|---:|---:|
| `local_southern` | 4,690 | **0.1825 bp** | 0.3751 bp | 1.0043 bp | 0.3197 bp |
| `cubic_spline` | 4,690 | **0.2208 bp** | 0.4812 bp | 1.0919 bp | 0.3799 bp |
| `poly3` | 4,690 | **0.1829 bp** | 0.5363 bp | 0.9052 bp | 0.3481 bp |
| `poly2` | 4,690 | **0.6854 bp** | 0.8299 bp | 1.9899 bp | 0.9783 bp |

## 3. Empirical Diploid Microsatellite Concordance vs. Published Reference Genotypes

All calls are evaluated strictly: off-bin calls (`?`) are never dropped or duplicated into homozygotes (`120/?` is scored strictly discordant). All confidence intervals below are **95% whole-individual clustered bootstrap CIs** (`B = 2,000`).

### 3A. Banayo et al. (2023) — Philippine Pigs (196 Individuals × 20 ISAG–FAO Dinucleotide SSRs, `10.5061/dryad.b8gtht7gg`)

> **Developmental CV Note:** Banayo et al. (2023) was visible during v0.1.4-v0.3.0 development. Nested and grouped 5-fold CV cleanly evaluates bin-learning and hyperparameter selection without fold leakage, but prospective validation of the frozen v0.4.0 algorithm requires an unseen external dataset.

All 20 loci of each individual share one global 5-fold assignment (`seed = 42`). Allele catalogues, marker search bounds, and empirical bin positions are learned strictly from training folds (including Tier 1 and Tier 2). Shipped-default runs apply `apply_project_1bp_rescue` on isolated per-fold copies, matching the GUI and CLI.

| Evaluation Tier / Preset | Held-Out Calls | Allele Concordance (Cluster 95% CI) | Exact Diploid GT Concordance (Cluster 95% CI) | `GQ ≥ 0.75` Pass Gate (Retained / Flagged) | Off-Bin `?` |
|---|---:|---:|---:|---:|---:|
| Tier 1 — Leak-Free Training-Catalogue Nominal (`120 RFU`) | 3,761 | 39.82% (38.72–40.89%) | 26.54% (25.30–27.76%) | 79.72% (26.5% / 73.5%) | 66.71% |
| Tier 2 — Leak-Free Test-Fold Unsupervised Offset (`120 RFU`) | 3,761 | 61.01% (60.03–62.03%) | 46.72% (45.50–48.01%) | 69.49% (52.5% / 47.5%) | 32.23% |
| **Tier 3 — Nested 5×4 CV (inner grid tuning, all held-out)** | 3,761 | **93.17%** (92.43–93.89%) | **88.04%** (86.88–89.22%) | **95.58%** (94.47–96.58%) (71.6% / 28.4%) | 5.48% |
| Tier 3 — Shipped Default (`50 RFU`, `+1-bp rescue`, `auto_bins`) | 3,761 | 90.32% (89.25–91.37%) | 84.37% (82.77–85.92%) | 94.03% (70.0% / 30.1%) | 8.11% |
| Tier 3 — Shipped Default (`50 RFU`, `+1-bp rescue`, `±0.65 bp`) | 3,761 | 91.57% (90.78–92.36%) | 85.91% (84.67–87.16%) | 94.19% (71.3% / 28.7%) | 6.62% |
| Ablation: Shipped Default without 1-bp rescue (`50 RFU`, `±0.65`) | 3,761 | 91.58% (90.80–92.36%) | 85.93% (84.71–87.21%) | 94.19% (71.3% / 28.7%) | 6.59% |
| Tier 3 — Fixed `120 RFU`, `peak_preserving`, `±0.65 bp` | 3,761 | 92.36% (91.63–93.10%) | 86.71% (85.48–87.95%) | 94.43% (71.1% / 28.9%) | 5.72% |
| Ablation: Fixed `120 RFU`, `rolling_min`, `±0.65 bp` | 3,761 | 92.87% (92.15–93.62%) | 87.64% (86.48–88.83%) | 95.53% (70.8% / 29.2%) | 5.72% |
| **Plate-Grouped Transfer Sensitivity** (`120 RFU`, `peak_preserving`, `±0.65 bp`, whole-plate folds per group) | 3,761 | 89.62% (88.75–90.45%) | **82.32%** (81.01–83.62%) | 95.20% (67.0% / 33.0%) | 11.06% |

- **Same-Config Plate Transfer Effect:** Comparing identical fixed settings (`peak_preserving`, `120 RFU`, `±0.65 bp`) across individual-grouped CV (**86.71%**, cluster 95% CI `85.48–87.95%`) versus intact whole-plate holdout (**82.32%**, `81.01–83.62%`) isolates a **−4.39 percentage-point** cross-plate transfer drop. Because users apply trained bins to newly run plates, **82.32%** is the conservative new-plate headline estimate (`95.20%` within `GQ ≥ 0.75`, `67.0%` retained / `33.0%` flagged).
- **Baseline Default Trade-Off:** At `120 RFU`, `rolling_min` outperforms `peak_preserving` by `+0.93 pp` on flat-baseline Banayo pigs (`87.64%` vs. `86.71%`, cluster perm. *p* = `0.0142`), whereas `peak_preserving` outperforms `rolling_min` by `+6.57 pp` on sloping-baseline 5-dye turtle traces (`89.58%` vs. `83.01%`). `peak_preserving` is kept as the shipped default to prevent apex underestimation on sloping baselines, while `rolling_min` remains selectable in the Method Editor for flat-baseline cohorts.
- **Novel Held-Out Alleles (Nested 5×4 CV):** `42` held-out test genotypes carried at least one rare allele absent from the 4 training folds; FragmentMapper flagged **38 / 42 (90.5%)** cleanly as off-bin (`?`/`OB`) or `GQ < 0.75` for visual review (in-catalogue exact GT: **89.03%** on `3,719` calls).

**Nested 5×4 CV Outer-Fold Selections & Test Accuracy:**

| Outer Fold | Chosen `(baseline, min_rfu, ±bin_hw)` | Inner 4-Fold GT | Outer Test GT | Outer Test Alleles | Held-Out Calls |
|---:|---|---:|---:|---:|---:|
| Fold 0 | `rolling_min`, `50 RFU`, `±0.8 bp` | 87.84% | **88.96%** | 93.60% | 734 |
| Fold 1 | `rolling_min`, `50 RFU`, `±0.8 bp` | 87.73% | **88.06%** | 92.85% | 762 |
| Fold 2 | `rolling_min`, `50 RFU`, `±0.8 bp` | 87.50% | **87.38%** | 92.90% | 753 |
| Fold 3 | `rolling_min`, `50 RFU`, `±0.8 bp` | 87.97% | **88.01%** | 93.08% | 759 |
| Fold 4 | `rolling_min`, `50 RFU`, `±0.8 bp` | 88.10% | **87.78%** | 93.43% | 753 |

**Cluster-Valid Paired Comparisons (Whole-Pig Cluster Bootstrap Diff 95% CI + Whole-Individual Sign-Flip Permutation Test, `n = 196` pigs):**

| Comparison (`A` vs `B`) | `A` Exact GT | `B` Exact GT | Paired Δ (`A - B`, Cluster 95% CI) | Pigs (`A > B` / `B > A` / Tied) | Cluster Perm. *p* |
|---|---:|---:|---:|---:|---:|
| peak_preserving (120 RFU) vs. rolling_min (120 RFU) | 86.71% | 87.64% | -0.93% (-1.63 to -0.26%) | 39 / 70 / 86 | 0.0142 |
| Shipped Default +1bp rescue vs. Shipped Default no rescue | 85.91% | 85.93% | -0.03% (-0.08 to +0.00%) | 0 / 1 / 194 | 1.0000 |
| Nested 5x4 CV vs. Shipped Default (auto_bins + 1bp rescue) | 88.04% | 84.37% | +3.67% (+2.49 to +4.90%) | 94 / 28 / 73 | < 0.0001 |

**Laboratory Plate Distribution Within Each Multiplex Marker Panel (`G1`–`G7` are 7 distinct marker panels, not plates; CE plate IDs read from `AbifFile.header().container`):**

| Multiplex Marker Panel | Individuals | Distinct Lab Plates | Largest Single Plate (`n`, % of panel) | Whole-Plate Transfer Exact GT |
|---|---:|---:|---|---:|
| `G1` | 187 | 6 | `H211022-002-re` (168, 89.8%) | 62.57% |
| `G2` | 194 | 8 | `H211029-002-re` (163, 84.0%) | 83.68% |
| `G3` | 186 | 11 | `H220114-003-re` (115, 61.8%) | 92.35% |
| `G4` | 183 | 8 | `H220114-003-re` (91, 49.7%) | 82.58% |
| `G5` | 187 | 8 | `H211109-001-re` (152, 81.3%) | 79.32% |
| `G6` | 193 | 10 | `H211109-001-re` (94, 48.7%) | 84.28% |
| `G7` | 194 | 13 | `H211221-003-re` (87, 44.9%) | 91.36% |

**Discordant-Call Failure-Mode Breakdown (Global 5-Fold CV, `120 RFU`, all held-out calls):**

| Failure Category | Count |
|---|---:|
| Off-Bin / Residual Mobility Shift (OB) | 215 |
| 1-Repeat (2 bp) Stutter / Calibration Shift | 171 |
| Saturation / Spectral Pull-Up (SP/PU) | 44 |
| Extra Allele / Stutter Called as Het | 26 |
| Other Peak / Multi-Peak Ambiguity | 25 |
| Allelic Dropout / Stutter-Suppressed Het | 19 |

### 3B. Lasala et al. (2020) — SW Florida Loggerhead Sea Turtles (Developmental: 37 Individuals × 7 Tetranucleotide SSRs, `10.5061/dryad.t38b3k2`)

> **Developmental Diagnostic Note:** Single-family developmental dataset (mother + 36 hatchlings; Lasala et al., 2020). Nominal allele bins are derived directly from the llz526*.txt genotypes of the same 37 animals and algorithm settings were inspected during development prior to the v0.4.0 freeze; excluded from head-to-head peer benchmarking and reported strictly as a developmental diagnostic. Confidence intervals use whole-individual clustered bootstrap resampling (B=2,000, n=37 individuals).

| Evaluation Tier / Preset | Locus Calls | Allele Concordance (Cluster 95% CI) | Exact Diploid GT Concordance (Cluster 95% CI) | `GQ ≥ 0.75` Pass Gate (Retained / Flagged) |
|---|---:|---:|---:|---:|
| Tier 1 — Nominal Bins (`150 RFU`) | 259 | 51.16% | 38.61% (34.36–43.24%) | — |
| Tier 2 — `Run Mobility Offset` (`150 RFU`, `peak_preserving`) | 259 | **94.21%** (91.31–96.72%) | **89.58%** (84.56–93.82%) | 94.32% (90.68–97.70%) (68.0% / 32.0%) |
| Shipped `Microsatellite Default` (`50 RFU`, `peak_preserving`, +Offset) | 259 | 94.21% (91.31–96.72%) | 89.58% (84.56–93.82%) | 94.35% (68.3% / 31.7%) |
| Ablation: Legacy `rolling_min` (`150 RFU`, +Offset) | 259 | 89.77% (85.14–93.82%) | 83.01% (76.83–89.19%) | 94.05% (64.9% / 35.1%) |

## 4. Preliminary AFLP Scoring, Pooled-Peak Agreement & Replicate Reproducibility

- **Poelchau & Hamrick (2012) *Bursera simaruba* AFLP (Preliminary / Experimental)** (`10.5061/dryad.jr421`, **586 calibrated trees × 152 loci = 89,072 binary 0/1 calls**): uncurated nominal-bin concordance **79.70%** (tree-clustered 95% CI (79.09–80.29%); sensitivity 78.72%, specificity 80.69%, F1 79.50%, Cohen's κ = 0.5941). *Caveat:* AFLP support is preliminary/experimental and requires manual bin curation and locus-specific RFU thresholds.
- **AFLP Technical Replicate Repeatability** (`38` `_rep_` pairs, `5,776` locus comparisons): **74.45%** (pair-clustered 95% CI (70.97–77.77%); mismatch error **25.55%**, median Jaccard **0.5905**).
- **Banayo et al. (2023) 25 Cross-Plate Anchor Runs (`S0005`)** (`25` runs in `Anchor samples/`, excluded from all CV folds; anchor animals `N182` and `Q475` also explicitly excluded from `S0005` bin fitting): genotype repeatability **96.00%**; cross-plate sizing SD across allele series: **min 0.0763 bp**, **median 0.1107 bp**, **max 0.1400 bp**.
- **Kuesters et al. (2025) `pooledpeaks` Technical Replicates & Software Agreement** (`10.21105/joss.07853`, 6 `a`/`b` pairs across 2012 Model 3730 & 2022 SeqStudio `MODL 3200`, `211` peaks detected in replicate `a`):
  - At `≤ 0.8 bp` matching cutoff: `122/211` (57.8%) matched peaks, median `|Δbp|` = **0.0419 bp**, SD = **0.0964 bp** (2012 Model 3730: `0.1467 bp`; 2022 SeqStudio: `0.0488 bp`).
  - At `≤ 1.0 bp` matching cutoff: `130/211` (61.6%) matched peaks, median `|Δbp|` = **0.0501 bp**, SD = **0.1871 bp**.
  - **Software-to-Software Pooled Frequency Agreement (proof of concept, `Shae_10`, `n = 33` allele-pool points):** Pearson *r* = **0.9999** (MAE = `0.0017`) against published `pooledpeaks` R output.

## 5. Computational Throughput, Real Disk Indexing & SQLite Scalability

- **End-to-End Batch Scoring (Banayo et al., 2023):** `1,518` `.fsa` traces (`4,306` locus calls) in **35.90 s** (**42.3 traces/s**, **120.0 calls/s**), peak RSS **767.8 MB**.
- **Real `.fsa` Disk-Read + ABIF Parse + SHA-1 Indexing (`Archive.import_folder`):** `1,518` real Banayo `.fsa` files indexed in **2.10 s** (**721.6 files/s**, SQLite DB `1.14 MB`).
- **Synthetic SQLite Archive Scaling (raw SQLite metadata batch insert & indexed query latency, `1k → 100k` samples):**

| Indexed Samples | Raw SQLite Metadata Insert Rate | SQLite DB Size | Multi-Facet Search p50 | Multi-Facet Search p95 |
|---:|---:|---:|---:|---:|
| 1,000 | 90,174 rows/s | 0.83 MB | **0.10 ms** | 0.58 ms |
| 10,000 | 90,099 rows/s | 6.89 MB | **0.60 ms** | 3.24 ms |
| 50,000 | 86,627 rows/s | 34.41 MB | **2.33 ms** | 15.79 ms |
| 100,000 | 74,482 rows/s | 69.35 MB | **4.99 ms** | 33.91 ms |

## 6. Fair Head-to-Head Peer Comparison (Fragman & Fraggler-Sizing)

Evaluated reproducibly via `benchmarks/run_peer_comparison.py` under `benchmarks/PROTOCOL.md` (full report in [`PEER_COMPARISON.md`](PEER_COMPARISON.md)). `Fraggler` is benchmarked strictly on native size-standard calibration/sizing and excluded from diploid SSR genotyping; the developmental turtle cohort is excluded from head-to-head genotyping tables.

- **6-Dataset Unified Objective Calibration (`n = 512`, harmonized: monotonic 200-pt curve + `≥ 6` peaks + `≥ 6`-peak median interior LOO `≤ 1.0 bp` at documented tool defaults):** FragmentMapper (`50 RFU`) **94.5%** vs. Fragman `1.1.0` (`100 RFU`) **56.2%** vs. Fraggler `3.0.3` (`200 RFU`) **19.3%** (matched-RFU sweep at 50 / 100 / 200 RFU reported in `PEER_COMPARISON.md`).
- **Matched-Subset Interior LOO Sizing Error (`n = 460` commonly calibrated traces):** FragmentMapper **0.2338 bp** vs. Fragman **0.8812 bp**.
- **Banayo et al. (2023) Pigs 20-SSR (`n = 3,761` global 5-fold CV, both tools learning training bins via their own callers):**
  - *Matched `120 RFU / ±0.65 bp`:* FragmentMapper **86.68%** (85.40–87.93%) exact GT vs. Fragman (`score.markers`-trained) **57.14%** (54.66–59.58%) (paired Δ = **+29.54%**, whole-pig cluster 95% CI `+27.20` to `+31.92%`, cluster perm. *p* = `< 0.0001`).
  - *Documented Defaults (FM `50 RFU + 1-bp rescue` vs. Fragman `200 RFU / ±0.50 bp`):* FragmentMapper **84.37%** (82.72–85.93%) exact GT vs. Fragman **36.96%** (34.74–39.20%) (paired Δ = **+47.41%**, whole-pig cluster 95% CI `+45.15` to `+49.49%`, cluster perm. *p* = `< 0.0001`).
- **Throughput:** 6-dataset calibration **49.8 traces/s** (10.2× vs. Fragman, 1.1× vs. Fraggler); Banayo 20-SSR cohort **41.2 traces/s** (7.8× vs. Fragman).
