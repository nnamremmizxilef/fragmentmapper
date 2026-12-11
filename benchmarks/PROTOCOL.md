# FragmentMapper v0.4.0 — Frozen Benchmark & Validation Protocol

This protocol fixes every dataset role, cross-validation split, hyperparameter grid, harmonized calibration criterion, peer-comparison rule, and statistical test **prior to executing the v0.4.0 benchmark suite**. Every benchmark JSON output records the exact Git commit SHA and SHA-256 hash of this protocol file.

> **Important Scope Notice (Developmental vs. Prospective Validation):**
> All six publicly archived external datasets below were inspected during FragmentMapper v0.1.4–v0.3.0 development. Accordingly, cross-validation results on these cohorts measure **empirical bin-learning generalization and developmental benchmark behavior**, not an untouched prospective test of the calling algorithm. Prospective validation will be executed once on previously unseen, independently scored capillary-electrophoresis runs using the planned **`v0.5.0`** freeze release (after colleague usability feedback on `v0.4.x`) without modifying any code or parameters.

---

## 1. Datasets, Provenance, and Roles

All raw archives are fetched via `benchmarks/download_datasets.py` and verified automatically against `benchmarks/dataset_manifest.sha256` (34 files, SHA-256).

| Dataset | Citation | DOI / Immutable Source | Traces | Role in v0.4.0 |
|---|---|---|---|---|
| Philippine pigs (20 dinucleotide SSRs) | Banayo et al. (2023) | `10.5061/dryad.b8gtht7gg` (Zenodo `8411768`) | 1,518 `.fsa` | Developmental calibration, nested/grouped 5-fold CV, plate-transfer check, anchor repeatability, throughput |
| SW Florida loggerhead turtles 2013–2015 | Lasala et al. (2018) | `10.5061/dryad.q2kf0` (Zenodo `4931876`) | 929 `.fsa` | Multi-instrument calibration & interior LOO precision |
| SW Florida loggerhead turtles 2016 repeats | Lasala et al. (2020) | `10.5061/dryad.t38b3k2` (Zenodo `4025140`) | 611 `.fsa` | Multi-instrument calibration + developmental 37-individual family SSR check (*bins derived from `llz526*.txt` genotypes of the same 37 animals; excluded from head-to-head peer comparison*) |
| *Plukenetia volubilis* AFLP (Model 310) | Vašek et al. (2017) | `10.5061/dryad.j702j` (Zenodo `4955902`) | 852 `.fsa` | Legacy Model 310 `MTRX(4)` deconvolution ablation & calibration |
| *Bursera simaruba* AFLP | Poelchau & Hamrick (2012) | `10.5061/dryad.jr421` (Zenodo `4968164`) | 860 `.fsa` | Preliminary/experimental AFLP binary concordance & replicate repeatability |
| *Schistosoma* multi-allele `pooledpeaks` | Kuesters et al. (2025) | `10.21105/joss.07853` (`kmkuesters/pooledpeaks@21a777add1`) | 12 `.fsa` | Technical replicate sizing SD (Model 3730 + SeqStudio) & software-to-software pooled allele-frequency agreement |
| NCBI OSIRIS 6-dye `.hid` | NCBI OSIRIS | `ncbi/osiris@362c0ec02f` | 8 `.hid` | Encrypted ABIF v3.00 clean-rejection robustness check |

### Ladder Peak-Identity Validation Policy
Algorithm-derived ladder annotations suffer from incorporation bias and are **excluded** from `v0.4.0`. Independent ladder-matching validation requires blind manual annotation without access to any tool's predictions; `benchmarks/annotate_ladders_blind.py` provides a standalone **interactive human manual-labeling GUI** (not an automated script) that renders raw ladder fluorescence and unlabeled SciPy peak candidates without loading predictions from any tool, plus an independent evaluator for future human-annotated benchmarks.

---

## 2. Primary Endpoints & Statistical Inference

1. **Primary genotyping endpoint:** **Exact diploid genotype concordance**, computed over **all expected sample × locus pairs** (failed calibrations and no-calls remain in the denominator and are reported explicitly). Incomplete or off-bin calls (`?`) are never collapsed or duplicated into homozygotes and always count as discordant.
2. **Quality-gate reporting:** Wherever FragmentMapper's `GQ ≥ 0.75` pass gate is reported, both the **retained fraction (`GQ ≥ 0.75`)** and **flagged fraction (`GQ < 0.75`)** are reported alongside pass-gate accuracy.
3. **Clustered confidence intervals:** For multi-locus cohorts (Banayo pigs: 196 individuals × 20 loci; Poelchau AFLP: 586 trees × 152 loci; Lasala turtles: 37 individuals × 7 loci), 95% confidence intervals are computed via **nonparametric cluster bootstrap resampling whole individuals** (`B = 2,000` replicates, `seed = 42`, percentile interval). Single-trace proportions (e.g. 512-trace calibration pass rate) report 95% Wilson score CIs.
4. **Cluster-valid paired comparisons:** Because 20 loci from one individual are correlated (violating the independence assumption of ordinary locus-level McNemar's tests), all head-to-head comparisons on identical genotypes (`FragmentMapper` vs. `Fragman`, `peak_preserving` vs. `rolling_min`, with vs. without 1-bp rescue) report:
   - **Paired whole-individual cluster bootstrap 95% CI** on the concordance difference $\Delta\%$ (`B = 2,000`, `seed = 42`, resampling identical individual indices for both methods), and
   - **Two-sided paired whole-individual sign-flip permutation test** (`10,000` permutations flipping method labels per whole individual, preserving arbitrary cross-locus correlation within each individual).

---

## 3. Banayo et al. (2023) Microsatellite Cross-Validation Protocol

### 3.1 Global Individual-Grouped 5-Fold Split
All `196` pigs in `DRYAD_DATASET_A.txt` are deterministically permuted with `np.random.default_rng(42).permutation(sorted(truth.keys()))` and assigned `fold = idx % 5`. Every multiplex group (`G1`–`G7`, all 20 loci) of a given pig stays in the **exact same outer fold**, shared identically between FragmentMapper and Fragman.

### 3.2 Strict Training-Only Learning (All Tiers)
Within each outer fold `f ∈ {0..4}`:
- **Allele catalogue & marker search window:** Built exclusively from the 4 training folds (`train_alleles`, `lo = min(train_alleles) - 8 bp`, `hi = max(train_alleles) + 8 bp`). Held-out test genotypes containing alleles unseen in training are retained in the denominator and counted as discordant when uncallable.
- **Tier 1 (Leak-Free Nominal) & Tier 2 (Leak-Free Unsupervised Offset):** Both use the fold's training-only nominal marker `tr_nom_mk`. Tier 2 estimates `estimate_marker_offset` solely from the **unlabeled test-fold traces** (no access to test genotypes), mimicking unsupervised alignment of a nominal panel to a new run.
- **Tier 3 (Empirical Bin Calibration):** Empirical bin centres are fitted strictly on training pigs using the evaluated tool's own allele caller (`call_marker` for FragmentMapper; `Fragman::score.markers` for Fragman), rejecting outlier medians `|med - nominal| > 7.0 bp` and interpolating missing training alleles via robust linear regression (`_robust_linear_fit`).

### 3.3 Nested 5 × 4 Cross-Validation Grid (Hyperparameter Selection)
To avoid optimism bias from fixing settings after inspecting CV performance (Varma & Simon, 2006), nested CV optimizes settings strictly inside each outer training set via an inner 4-fold individual-grouped split over the pre-specified 12-point grid:
- `baseline_method ∈ {"peak_preserving", "rolling_min"}`
- `min_height ∈ {50.0, 120.0}` RFU
- `bin_half_width ∈ {0.50, 0.65, 0.80}` bp

The combination maximizing inner exact diploid genotype concordance is refit on the full outer training partition and scored **once** on the untouched outer test fold. Selected settings and per-fold accuracy are reported for all 5 outer folds.

### 3.4 Fixed Presets & Shipped Default With Project-Wide 1-bp Rescue
- **Shipped `Microsatellite Default` (`50 RFU`, `peak_preserving`):** Evaluated **exactly as users run it in the GUI and CLI**, including `apply_project_1bp_rescue` applied on deep-copied per-fold test analyses so rescue mutations never leak across folds. Reported both with FragmentMapper's `auto_bins` width rule (`half_width = clip(max(0.40, 2 * SD_train), 0.40, 0.85)`) and fixed `±0.65 bp`.
- **Baseline ablation:** `120 RFU peak_preserving` vs. `120 RFU rolling_min` (`±0.65 bp`), compared with paired whole-individual cluster bootstrap 95% CI and whole-individual sign-flip permutation test.

### 3.5 Whole-Plate Transfer Sensitivity & Anchor Isolation
`G1`–`G7` in Banayo et al. (2023) are **seven distinct multiplex marker panels** (2–3 SSR loci each, 20 loci total), *not* laboratory plates. For plate-transfer validation, **within each multiplex panel `G1`–`G7`**, actual laboratory capillary-electrophoresis plate IDs are read from `AbifFile(path).header().container` (falling back to `run_name`; `6`–`13` distinct laboratory plates per multiplex panel). Whole laboratory plates are assigned intact to folds (`k = min(5, n_plates)`, `seed = 1`, load-balanced by pig count per fold; Roberts et al., 2017) so bins learned on one set of physical plates are tested on unseen physical plates of the same multiplex panel. Because `G1` (89.8%), `G2` (84.0%), and `G5` (81.3%) concentrate most pigs on a single dominant plate, the complete plates-per-multiplex-panel table is reported alongside transfer concordance.

Repeated cross-plate anchor controls (`25` `.fsa` files in `Anchor samples/` for animals `N182` and `Q475`) never enter any cross-validation fold; when scoring `S0005` anchor repeatability, both anchor animal IDs (`N182`, `Q475`) are also explicitly excluded from empirical bin fitting.

---

## 4. Harmonized Multi-Tool Peer Comparison Protocol

Benchmarked tools (pinned in `benchmarks/requirements_bench.txt`, `benchmarks/requirements_fraggler.txt`, and `benchmarks/install_r_deps.R`):
- **FragmentMapper `v0.4.0`** (Python)
- **Fragman `1.1.0`** (R/CRAN; Covarrubias-Pazaran et al., 2016)
- **Fraggler `3.0.3`** (Python/PyPI; Rosenbaum & Larsson, 2024) — **sizing/calibration only** (excluded from diploid SSR genotyping)

### 4.1 512-Trace Calibration & RFU Threshold Sensitivity
All three tools are evaluated on the identical 512-trace stratified manifest across all 6 `.fsa` datasets under **harmonized objective criteria**:
1. `≥ 6` assigned ladder peaks,
2. Strictly monotonic **fitted calibration curve** evaluated on 200 dense scan grid points spanning `[min_scan, max_scan]`, and
3. Interior leave-one-out `|Δbp| ≤ 1.0 bp` computed on all `k ≥ 6` interior peaks (`1 .. k-2`) using each tool's own calibration model (`local_southern` for FragmentMapper, `deg = min(5, n_train - 1)` polynomial for Fragman, quadratic B-spline for Fraggler).

Calibration is reported both under **Documented Tool Defaults** (`FragmentMapper 50 RFU`, `Fragman 100 RFU`, `Fraggler 200 RFU`) and under a **Matched-Threshold RFU Sensitivity Sweep** (`50`, `100`, `200` RFU applied identically to all three tools).

### 4.2 Fair Diploid SSR Genotyping (`FragmentMapper` vs. `Fragman`)
Evaluated on Banayo et al. (2023) pigs (`196 pigs × 20 SSRs`) using the identical global individual 5-fold split, identical training allele catalogues and `±8 bp` marker windows, and **each tool's own native caller** on training folds (`call_marker` for FragmentMapper; `Fragman::score.markers` with its native stutter rules for Fragman—no custom peak-picking routine):
1. **Matched settings (`120 RFU`, `±0.65 bp` empirical bins & matching tolerance)**, and
2. **Documented defaults** (`FragmentMapper` shipped `Microsatellite Default` `50 RFU` + `apply_project_1bp_rescue` vs. `Fragman` documented defaults `init.thresh = 200`, `ladd.init.thresh = 200`, `window = 0.50`).

Head-to-head charts show symmetric all-call bars only (no tool-specific filtered bar) with clustered individual-bootstrap 95% CIs; developmental turtles are excluded from head-to-head peer tables and figures.

---

## 5. Prospective External Validation Freezing Protocol (Pre-Registered for Upcoming `v0.5.0` Freeze)

Sections 1–4 above (executed under protocol SHA-256 `f753c74fd276e779` on commit `83443ae`; all analytical algorithm modules `abif.py`, `peaks.py`, `sizing.py`, `analysis.py`, `panels.py`, `project.py`, and `tables.py` remain byte-identical across `v0.4.0`–`v0.4.4`, with `v0.4.3`–`v0.4.4` adding only the `calls.review_status` UI metadata column in `archive.py` and GUI polish) govern the developmental and peer-comparison benchmarks on publicly archived cohorts. This section pre-registers the **prospective external validation protocol** prior to locking **`v0.5.0`** (after colleague UX review of `v0.4.4`) and accessing any previously unseen laboratory validation dataset.

### 5.1 Frozen Software, Algorithms & Default Parameters (Target: `v0.5.0`)
1. **Planned frozen codebase:** Release tag `v0.5.0` (to be tagged and archived with an immutable Zenodo DOI after incorporating colleague UX feedback on `v0.4.4` and confirming green 3-OS remote CI across macOS, Windows, and Linux; `v0.4.4` is **not** the frozen validation tag). All sizing, peak-calling, and scoring algorithm modules (`abif.py`, `peaks.py`, `sizing.py`, `analysis.py`, `panels.py`, `project.py`, `tables.py`) remain locked to benchmarked commit `83443ae` unless explicitly re-benchmarked prior to tagging `v0.5.0`.
2. **Frozen default analysis preset (`Microsatellite Default`):**
   - `sizing_method = "local_southern"`, `min_ladder_height = 50.0 RFU`, `sq_pass = 0.75`, `sq_low = 0.50`
   - `baseline_method = "peak_preserving"`, `smoothing = "light"`, `min_peak_fwhm = 2.0` scans
   - `calling_mode = "enhanced"`, `crosstalk_mode = "enhanced"`, `min_height = 50.0 RFU` (per dye), `min_het_ratio = 0.25`, `plus_a_filter = True`, `short_allele_dominance = True`, `project_1bp_rescue = True`, `gq_pass = 0.75`
   - `auto_bins` empirical bin half-width rule: `half_width = clip(max(0.40, 2.0 * SD_train), 0.40, 0.85)` bp (unless pre-existing laboratory kit bin widths are supplied by the external dataset's panel/bin files).

### 5.2 Pre-Defined Primary & Secondary Evaluation Metrics
- **Primary endpoints:**
  1. **Exact diploid genotype concordance** computed over **all expected sample × locus pairs** (failed calibrations and no-calls retained in the denominator; off-bin `?` calls never collapsed or duplicated into homozygotes and always scored strictly discordant), with **whole-individual clustered nonparametric bootstrap 95% CIs** (`B = 2,000`, `seed = 42`).
  2. **Harmonized internal size-standard calibration pass rate** (`≥ 6` assigned ladder peaks, strictly monotonic 200-point fitted curve, and median interior LOO `|Δbp| ≤ 1.0 bp`) with 95% Wilson CI.
- **Secondary endpoints:**
  1. **Allele-level concordance** (whole-individual clustered bootstrap 95% CI).
  2. **Quality-gate (`GQ ≥ 0.75`) exact diploid genotype concordance**, always reported **jointly with** the retained fraction (`GQ ≥ 0.75`) and flagged fraction (`GQ < 0.75`).
  3. **Unseen / novel allele flagging sensitivity** (fraction of held-out genotypes carrying alleles absent from calibration/training that are flagged `OB` or `GQ < 0.75`).
  4. **Interior ladder LOO sizing error** (`median`, `IQR`, and `95th percentile` `|Δbp|`).
  5. **Whole-plate transfer concordance** (withholding intact physical CE plates identified via `AbifFile.header().container` whenever multi-plate metadata exist) and **technical replicate repeatability / sizing SD** where replicate runs exist.
  6. **Paired software comparison & throughput:** Wall-clock traces/s and paired whole-individual cluster-bootstrap difference 95% CI + two-sided whole-individual sign-flip permutation test (`10,000` permutations) when comparing the frozen `v0.5.0` release against peer tools or historical reference calls on identical genotypes.

### 5.3 Pre-Defined Permitted Dataset-Specific Adjustments
To reflect realistic laboratory operation without introducing test-set leakage, **only** the following dataset-specific inputs are permitted when scoring a prospective external dataset:
1. **Assay panel & dye specification:** Marker names, dye channel assignments, repeat motif lengths, biological ploidy (`1–8`), and nominal locus size windows taken from the assay's existing laboratory or published kit definition.
2. **Internal size-standard selection:** Selection of the matching built-in size-standard preset (or supply of the laboratory's documented fragment-length vector if a non-built-in commercial ladder was used).
3. **Strictly held-out empirical bin calibration / unsupervised offset:** Either (a) pre-existing laboratory `*_Panels.txt` / `*_Bins.txt` files created independently of FragmentMapper, (b) unsupervised per-project linear mobility offset (`estimate_marker_offset`, using zero reference genotypes), or (c) empirical bin-centre fitting learned **strictly on a separate calibration/training partition** (via individual-grouped and, where plates exist, whole-plate-grouped cross-validation) such that **no reference genotype from any test individual is ever used during bin fitting, allele catalogue construction, or marker-window definition**.

### 5.4 Strict No-Post-Hoc-Retuning Reporting Rule
No algorithm code, calling heuristic, baseline mode, RFU threshold, or evaluation criterion may be modified after inspecting test performance on the external validation dataset. If prospective validation reveals weaknesses, edge cases, or lower accuracy on specific markers/plates, those frozen `v0.5.0` findings and their failure-mode taxonomy will be **reported transparently as-is**. Any substantive algorithmic changes motivated by those findings will be developed in a subsequent version and will require a **separate, previously unused confirmatory dataset** for prospective evaluation.
