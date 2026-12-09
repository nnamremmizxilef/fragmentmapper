# FragmentMapper v0.4.0 — Fair Head-to-Head Peer Comparison (Fragman & Fraggler-Sizing)

Executed under Sections 1–4 of [`benchmarks/PROTOCOL.md`](../PROTOCOL.md) (Git commit `83443ae33635`, dirty=`False`, Sections 1–4 protocol SHA-256 `f753c74fd276e779`; `fragmentmapper/` Git tree SHA `b57605965b5fe324f56337563353c9f79550cf96`, byte-identical to frozen release `v0.4.0` — zero package code changes after benchmark execution). Compares **FragmentMapper v0.4.0** against **Fragman 1.1.0** (R/CRAN; Covarrubias-Pazaran et al., 2016) and **Fraggler 3.0.3** (Python/PyPI; Rosenbaum & Larsson, 2024) on identical publicly archived `.fsa` traces, identical size-standard definitions, harmonized calibration criteria, and an identical global individual-grouped 5-fold CV split.

> **Scope & Fairness Policy:**
> - **Harmonized calibration criteria across all three tools:** `≥ 6` assigned ladder peaks, strictly monotonic **fitted calibration curve** evaluated on 200 dense scan grid points, and median interior LOO `|Δbp| ≤ 1.0 bp` across `k ≥ 6` peaks using each tool's own calibration model.
> - **Threshold transparency:** Table 1A compares each tool at its **documented default ladder threshold** (`FragmentMapper 50 RFU`, `Fragman 100 RFU`, `Fraggler 200 RFU`), while Table 1B sweeps **identical matched RFU thresholds** (`50`, `100`, `200 RFU`) across all three tools.
> - **`Fragman 1.1.0` genotyping fairness:** Both tools learn empirical training bins strictly from their own native callers (`FragmentMapper::call_marker` vs. `Fragman::score.markers` with its full native stutter logic — zero custom peak-picking helpers) under both **matched settings (`120 RFU / ±0.65 bp`)** and **documented defaults**.
> - **`Fraggler 3.0.3` scope:** Evaluated strictly on native size-standard calibration and sizing (excluded from diploid SSR genotyping). The known ladder channel is supplied explicitly because its stock auto-channel detector selected the true ladder channel on 60.7% of traces. On both loggerhead turtle datasets, `Fraggler` is also evaluated with its built-in `ROX500` ladder.
> - **Excluded from head-to-head genotyping:** The Lasala et al. (2020) loggerhead turtle family cohort (bins derived from `llz526*.txt` of the same 37 animals) and algorithm-seeded ladder annotations are excluded from peer benchmarking.
> - **`STRyper` (Peccoud, 2025):** Native macOS Swift GUI application without a scriptable headless CLI batch runner; compared architecturally in the documentation and planned for interactive multi-operator evaluation.

## 1A. Multi-Dataset Calibration (`n = 512` Stratified Traces, Documented Tool Defaults)

Documented tool defaults: FragmentMapper `50 RFU`, Fragman `100 RFU`, Fraggler `200 RFU`.

| External Dataset (Size Standard) | Traces | FM Unified (Native `SQ≥0.75`) | Fragman Unified (Native `r≥0.99`) | Fraggler Unified (Native Fit) | FM LOO `|Δbp|` | Fragman LOO `|Δbp|` | Fraggler LOO `|Δbp|` |
|---|---:|---:|---:|---:|---:|---:|---:|
| Banayo et al. 2023 (400HD-R) | 100 | **100.0%** (100.0%) | 83.0% (94.0%) | 93.0% (94.0%) | **0.090 bp** | 0.315 bp | 0.125 bp |
| Lasala et al. 2018 (500-O) | 100 | **84.0%** (95.0%) | 22.0% (100.0%) | 0.0% (2.0%; ROX500: 10%) | **0.658 bp** | 1.182 bp | 32.107 bp |
| Lasala et al. 2020 (500-O) | 100 | **88.0%** (95.0%) | 30.0% (100.0%) | 0.0% (1.0%; ROX500: 6%) | **0.613 bp** | 1.093 bp | 17.702 bp |
| Vašek et al. 2017 (310, 600-O) | 100 | **100.0%** (100.0%) | 65.0% (100.0%) | 0.0% (35.0%) | **0.228 bp** | 0.874 bp | 9.267 bp |
| Poelchau & Hamrick 2012 (500-R) | 100 | **100.0%** (100.0%) | 82.0% (97.0%) | 0.0% (0.0%) | **0.138 bp** | 0.131 bp | — |
| Kuesters et al. 2025 (600-O) | 12 | **100.0%** (100.0%) | 50.0% (50.0%) | 50.0% (83.3%) | **0.151 bp** | 0.339 bp | 0.725 bp |
| **Overall (`n = 512` traces, 6 datasets)** | **512** | **94.5%** (98.0%) | **56.2%** (97.1%) | **19.3%** (27.7%) | **0.2233 bp** *(n=502)* | 0.8950 bp *(n=470)* | 0.1344 bp *(n=135)* |

## 1B. Matched-RFU Threshold Sensitivity Sweep (`50`, `100`, `200` RFU — Harmonized Unified Pass)

| Matched Ladder RFU Threshold | FragmentMapper Unified Pass | Fragman Unified Pass | Fraggler Unified Pass |
|---:|---:|---:|---:|
| `50 RFU` | **484 / 512 (94.5%)** | 300 / 512 (58.6%) | 99 / 512 (19.3%) |
| `100 RFU` | **477 / 512 (93.2%)** | 288 / 512 (56.2%) | 100 / 512 (19.5%) |
| `200 RFU` | **464 / 512 (90.6%)** | 288 / 512 (56.2%) | 99 / 512 (19.3%) |

**Matched-Subset Interior LOO Precision (commonly calibrated traces):**
- **FragmentMapper vs. Fragman (`n = 460` commonly calibrated traces):** FragmentMapper (`local_southern`) **0.2338 bp** median (P95 `1.01 bp`) vs. Fragman (`deg ≤ 5 poly`) **0.8812 bp** median (P95 `1.49 bp`).
- **All Three Tools (`n = 114` commonly calibrated traces):** FragmentMapper **0.1025 bp** vs. Fragman **0.3617 bp** vs. Fraggler **0.1353 bp**.
- **Modern 5-dye (`DATA5`) SeqStudio compatibility:** On Kuesters et al. (2025) `pooledpeaks`, `Fragman 1.1.0` parses the 2012 Model 3730 files (`6/6`) but fails on all `6/6` 2022 **SeqStudio (`MODL 3200`)** files because `Fragman::storing.inds(channels=5)` reads `DATA.105` rather than `DATA5`; FragmentMapper calibrates all `12/12` (`100%`).
- **Per-tool failure-cause breakdown (scope vs. configuration):**
  - **Fragman 1.1.0 (`56.2%` unified calibration; `57.14%` matched / `36.96%` default genotyping):** Passes its own Pearson `r ≥ 0.99` gate on `97.1%` (`497/512`) of traces and `83.0%` unified on Banayo 400HD-ROX, but `209/497` natively accepted traces fail the harmonized `LOO ≤ 1.0 bp` / monotonicity gate under global `deg ≤ 5` polynomials (concentrated in 500-Orange turtle cohorts at `22–30%` unified / `1.09–1.18 bp` LOO and un-deconvolved Model 310 *Plukenetia* at `65%` unified / `0.87 bp` LOO), plus `6/6` SeqStudio `DATA5` parse failures. In Banayo genotyping, `score.markers` lacks a dinucleotide 1-repeat heterozygote guard and per-dye baseline/crosstalk filtering, and at its documented `200 RFU / ±0.50 bp` default drops dimmer alleles.
  - **Fraggler 3.0.3 (`19.3%` unified calibration; sizing only):** Achieves `93.0%` unified (`0.125 bp` LOO) on Banayo 4-dye 400HD-ROX and `50.0%` unified (`83.3%` native) on `pooledpeaks`, confirming clean execution on traces matching its clinical/PRT target chemistry. The remaining `0/400` failures are invariant to RFU thresholds (`99/100/99` across `50/100/200 RFU`) and stem from scope limits: contiguous ladder-spacing checks rejecting 250-nt-excluded turtle ladders (`0%` custom; `6–10%` even with native `ROX500`) and the 23-fragment `70–500 nt` red AFLP ladder (`0%`), plus missing Model 310 `MTRX(4)` colour deconvolution (`35%` native, `0%` unified, `9.27 bp` LOO).

## 2. Fair Diploid Microsatellite Genotyping (FragmentMapper vs. Fragman)

Evaluated on **Banayo et al. (2023) Philippine Pigs** (`196 pigs × 20 ISAG–FAO SSRs`, `n = 3,761` expected genotypes) using one global individual-grouped 5-fold split (`seed = 42`). Both tools build training allele catalogues, `±8 bp` marker windows, and empirical kit bin centres strictly from the 4 training folds using **each tool's own allele caller** (`novel_allele_n = 45` held-out test genotypes carry rare alleles unseen in training; off-bin `?` calls and failed calibrations remain in the denominator and count as discordant). All 95% CIs are **whole-pig clustered bootstrap intervals (`B = 2,000`)**.

### 2A. Symmetric All-Call Head-to-Head Comparison

| Protocol & Tool | Held-Out Calls | Allele Concordance (Cluster 95% CI) | Exact Diploid GT Concordance (Cluster 95% CI) | Paired Δ GT (Cluster 95% CI) | Cluster Perm. *p* |
|---|---:|---:|---:|---:|---:|
| **Matched (`120 RFU`, `±0.65 bp`) — FragmentMapper v0.4.0** | 3,761 | **92.34%** (91.58–93.08%) | **86.68%** (85.40–87.93%) | **+29.54%** (+27.20 to +31.92%) | `< 0.0001` |
| **Matched (`120 RFU`, `±0.65 bp`, `ladd=100`) — Fragman 1.1.0** | 3,761 | 65.05% (62.50–67.53%) | 57.14% (54.66–59.58%) | *(reference)* | — |
| **Doc. Default (`50 RFU + 1-bp rescue`, `auto_bins`) — FragmentMapper v0.4.0** | 3,761 | **90.32%** (89.20–91.37%) | **84.37%** (82.72–85.93%) | **+47.41%** (+45.15 to +49.49%) | `< 0.0001` |
| **Doc. Default (`200 RFU`, `±0.50 bp`, `ladd=200`) — Fragman 1.1.0** | 3,761 | 41.74% (39.44–44.11%) | 36.96% (34.74–39.20%) | *(reference)* | — |

### 2B. FragmentMapper Built-In Quality-Gate Triage (Not Shown in Symmetric Bar Chart)

Because `Fragman` does not output a per-genotype quality score (`GQ`), FragmentMapper's `GQ ≥ 0.75` review filter is reported separately alongside its exact flagged fraction:

| FragmentMapper Preset | Retained (`GQ ≥ 0.75`) | Flagged for Review (`GQ < 0.75`) | Pass-Gate Exact GT (Cluster 95% CI) | Pass-Gate Alleles | Flagged Exact GT |
|---|---:|---:|---:|---:|---:|
| Matched (`120 RFU`, `±0.65 bp`) | 2,673 (71.1%) | 1,088 (28.9%) | **94.43%** (93.35–95.47%) | 96.76% | 67.65% |
| Shipped Default (`50 RFU + 1-bp rescue`, `auto_bins`) | 2,631 (70.0%) | 1,130 (30.1%) | **94.03%** (92.91–95.14%) | 96.39% | 61.86% |

## 3. Wall-Clock Throughput Summary (Same Workstation)

| Benchmark Workload | FragmentMapper | Fragman (R) | Fraggler (Python) | FragmentMapper Speedup |
|---|---:|---:|---:|---:|
| 6-Dataset Calibration (`n = 512` traces, defaults) | **49.8 traces/s** (10.3 s) | 4.9 traces/s (104.5 s) | 45.0 traces/s (11.4 s) | **10.2×** vs Fragman, **1.1×** vs Fraggler |
| Banayo 20-SSR Cohort (`n = 1,324` traces, 5-fold CV, matched 120 RFU) | **41.2 traces/s** (32.1 s) | 5.3 traces/s (248.0 s) | *(excluded — sizing only)* | **7.8×** vs Fragman |
