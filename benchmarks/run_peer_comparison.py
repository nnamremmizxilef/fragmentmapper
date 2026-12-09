#!/usr/bin/env python3
"""Fair head-to-head peer comparison: FragmentMapper vs. Fragman (R) & Fraggler (Python, sizing-only).

Executes the frozen v0.4.0 protocol (benchmarks/PROTOCOL.md) on identical publicly archived
.fsa traces, identical size-standard definitions, harmonized calibration criteria, and an
identical global individual-grouped 5-fold cross-validation split:

  1. Multi-dataset automated size-standard calibration (n = 512 stratified traces across
     6 datasets from 5 independent research groups) evaluated under harmonized criteria
     (>= 6 assigned ladder peaks, monotonic 200-pt fitted calibration curve, and >= 6-peak
     median interior LOO |Δbp| <= 1.0 bp) at BOTH documented tool defaults (FM 50 RFU,
     Fragman 100 RFU, Fraggler 200 RFU) AND a matched-RFU sensitivity sweep (50, 100, 200 RFU).
     On both loggerhead turtle datasets, Fraggler is also evaluated with its built-in ROX500.
  2. Fair diploid microsatellite genotyping (FragmentMapper vs. Fragman ONLY; Fraggler is
     explicitly excluded because it is a general fragment-sizing toolkit without SSR stutter
     modeling; developmental turtles are excluded from head-to-head peer benchmarking):
       - Banayo et al. (2023) Philippine Pigs (196 pigs x 20 ISAG-FAO SSRs), global
         individual-grouped 5-fold CV where BOTH tools learn empirical training bins strictly
         from their own native allele callers (FragmentMapper call_marker vs. Fragman
         score.markers with its native stutter rules — zero custom peak-picking helpers):
           (a) Matched settings (120 RFU, +/-0.65 bp bins & matching tolerance), and
           (b) Documented defaults (FragmentMapper 50 RFU + apply_project_1bp_rescue +
               auto_bins width rule vs. Fragman init.thresh=200, ladd.init.thresh=200, window=0.50).
       - Inference uses whole-pig clustered bootstrap 95% CIs (B = 2,000, seed = 42),
         paired individual-cluster bootstrap diff 95% CIs (identical pig resampling indices),
         and two-sided whole-individual sign-flip permutation tests (10,000 permutations).

Prerequisites (installable specs in benchmarks/requirements_bench.txt,
benchmarks/requirements_fraggler.txt, and benchmarks/install_r_deps.R):
  - FragmentMapper: .venv/bin/python
  - Fragman 1.1.0:  Rscript with .r_bench_lib
  - Fraggler 3.0.3: .venv_bench/bin/python

Outputs:
  - benchmarks/results/peer_comparison.json
  - benchmarks/results/PEER_COMPARISON.md
  - docs/images/10_peer_comparison.png
"""
from __future__ import annotations

import copy
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from benchmarks.run_validation import (
    DATA_ROOT,
    RESULTS_DIR,
    _diploid_match,
    _iter_traces,
    _pct,
    _robust_linear_fit,
    _wilson_ci,
)
from benchmarks.stats_utils import (
    cluster_bootstrap_ci,
    git_and_protocol_provenance,
    global_individual_folds,
    paired_cluster_bootstrap_diff_ci,
    paired_cluster_permutation_test,
)
from fragmentmapper import __version__
from fragmentmapper.core.abif import AbifFile
from fragmentmapper.core.analysis import (
    AnalysisMethod,
    SampleAnalysis,
    analyse_traces,
    apply_project_1bp_rescue,
    call_marker,
)
from fragmentmapper.core.panels import Bin, Marker, Panel
from fragmentmapper.core.sizing import BUILTIN_SIZE_STANDARDS, Calibrator, size_sample

DOCS_IMG_DIR = ROOT / "docs" / "images"
DYE_TO_CH = {"blue": 1, "green": 2, "yellow": 3, "red": 4, "orange": 5}
RFU_SWEEP = [50, 100, 200]


def _stratified_sample(paths: List[Path], k: int) -> List[Path]:
    if len(paths) <= k:
        return list(paths)
    idxs = np.linspace(0, len(paths) - 1, k, dtype=int)
    return [paths[int(i)] for i in idxs]


def _fm_loo_single(scans: np.ndarray, sizes: np.ndarray) -> List[float]:
    n = len(scans)
    if n < 6:
        return []
    errs: List[float] = []
    for i in range(1, n - 1):
        try:
            cal = Calibrator(np.delete(scans, i), np.delete(sizes, i), "local_southern")
            pred = float(cal.size(np.array([float(scans[i])], dtype=float))[0])
            if np.isfinite(pred):
                errs.append(min(abs(pred - float(sizes[i])), 50.0))
        except Exception:
            pass
    return errs


def build_shared_manifest() -> Tuple[dict, dict]:
    """Construct the exact shared manifest used by FragmentMapper, Fragman, and Fraggler."""
    study_specs = [
        ("banayo2023_pigs", "Banayo et al. 2023 (400HD-R)", 4, 4, "Standard_400HD_Red", 100),
        ("florida_turtles_2013_2015", "Lasala et al. 2018 (500-O)", 5, 5, "Standard_500(-250)_Orange", 100),
        ("florida_turtles_2016_repeats", "Lasala et al. 2020 (500-O)", 5, 5, "Standard_500(-250)_Orange", 100),
        ("plukenetia_aflp", "Vašek et al. 2017 (310, 600-O)", 5, 5, "Standard_600_Orange", 100),
        ("poelchau2012_trees_aflp", "Poelchau & Hamrick 2012 (500-R)", 4, 4, "Standard_500_23frag_Red", 100),
        ("kuesters2025_pooledpeaks", "Kuesters et al. 2025 (600-O)", 5, 5, "Standard_600_Orange", 12),
    ]
    calib_studies = []
    for slug, label, n_ch, l_ch, std_name, k in study_specs:
        files = _stratified_sample(_iter_traces(DATA_ROOT / slug, ".fsa"), k)
        calib_studies.append(
            {
                "slug": slug,
                "label": label,
                "n_channels": n_ch,
                "ladder_channel": l_ch,
                "std_name": std_name,
                "ladder_sizes": [float(x) for x in BUILTIN_SIZE_STANDARDS[std_name]],
                "files": [str(p.resolve()) for p in files],
            }
        )

    # Banayo et al. (2023) Philippine Pigs: global individual-grouped 5-fold CV (seed=42)
    ds_dir = DATA_ROOT / "banayo2023_pigs"
    fsa_root = ds_dir / "extracted" / "Microsatellite raw data .fsa Banayo 2023"
    gt_lines = (ds_dir / "DRYAD_DATASET_A.txt").read_text(encoding="utf-8", errors="replace").splitlines()
    hdr = gt_lines[0].split("\t")
    marker_cols: Dict[str, Tuple[int, int]] = {}
    for ci in range(2, len(hdr) - 1, 2):
        m = re.sub(r"\([AB]\)$", "", hdr[ci].strip())
        if m:
            marker_cols[m] = (ci, ci + 1)
    p_truth: Dict[str, Dict[str, Tuple[str, str]]] = {}
    for ln in gt_lines[1:]:
        parts = ln.split("\t")
        if len(parts) < 4 or not parts[0].strip():
            continue
        ind = parts[0].strip()
        if ind.lower().startswith(("min", "max", "count", "unique", "allele")):
            break
        if not parts[1].strip():
            continue
        row_gt = {}
        for m, (ia, ib) in marker_cols.items():
            a1 = parts[ia].strip() if ia < len(parts) else ""
            a2 = parts[ib].strip() if ib < len(parts) else ""
            if a1 and a2 and a1.isdigit() and a2.isdigit():
                row_gt[m] = (a1, a2)
        if row_gt:
            p_truth[ind] = row_gt

    global_fold_of = global_individual_folds(p_truth.keys(), k=5, seed=42)

    groups: Dict[str, List[Tuple[str, str]]] = {
        "G1": [("S0155", "blue"), ("S0026", "green"), ("S0005", "yellow")],
        "G2": [("Sw830", "blue"), ("Sw2410", "green"), ("S0355", "yellow")],
        "G3": [("Sw632", "blue"), ("Sw24", "green"), ("Swr1941", "yellow")],
        "G4": [("S0228", "blue"), ("Sw936", "yellow")],
        "G5": [("S0097", "blue"), ("Sw122", "green"), ("Sw857", "yellow")],
        "G6": [("IGF1", "blue"), ("Sw240", "green"), ("Sw2406", "yellow")],
        "G7": [("S0226", "blue"), ("Sw72", "green"), ("S0090", "yellow")],
    }
    std400 = BUILTIN_SIZE_STANDARDS["Standard_400HD_Red"]

    panel_groups = []
    for g, mlist in groups.items():
        gdir = fsa_root / g
        all_fsas = sorted(gdir.glob("*.fsa"))
        by_stem = {p.stem.upper(): p for p in all_fsas}
        markers_meta = [{"name": mk, "dye": dye, "channel": DYE_TO_CH[dye]} for mk, dye in mlist]
        ind_to_path: Dict[str, Path] = {}
        for ind in p_truth:
            exact_key = f"{g}{ind}".upper()
            if exact_key in by_stem:
                ind_to_path[ind] = by_stem[exact_key]
            else:
                pat = re.compile(rf"^{re.escape(exact_key)}(?:[rab]|_retrial|_rep)?$", re.IGNORECASE)
                for fp in all_fsas:
                    if pat.match(fp.stem):
                        ind_to_path[ind] = fp
                        break
        inds_sorted = sorted(ind_to_path.keys())
        panel_groups.append(
            {
                "panel": g,
                "pig_ids": inds_sorted,
                "files": [str(ind_to_path[ind].resolve()) for ind in inds_sorted],
                "folds": [int(global_fold_of[ind]) for ind in inds_sorted],
                "markers_meta": markers_meta,
            }
        )

    pigs_job = {
        "ladder_sizes": [float(x) for x in std400],
        "truth": {ind: {m: [a, b] for m, (a, b) in row.items()} for ind, row in p_truth.items()},
        "panel_groups": panel_groups,
    }
    manifest = {
        "rfu_sweep_thresholds": RFU_SWEEP,
        "calib_studies": calib_studies,
        "pigs_job": pigs_job,
    }
    return manifest, p_truth


def _run_fm_pigs_cv(
    pj: dict,
    meth: AnalysisMethod,
    bin_hw: Optional[float],
    use_1bp_rescue: bool,
    label_str: str,
) -> dict:
    """Run FragmentMapper on the shared global 5-fold CV manifest.

    If ``bin_hw`` is None, uses FragmentMapper's own ``auto_bins`` half-width rule:
    ``clip(max(0.40, 2.0 * SD_train), 0.40, 0.85)`` (default 0.55 bp when n < 2).
    """
    l_sz_p = np.asarray(pj["ladder_sizes"], dtype=float)
    truth_map = pj["truth"]
    t0 = time.perf_counter()
    cv_calls: Dict[str, List[str]] = {}
    cv_gqs: Dict[str, float] = {}
    novel_pair_keys = set()
    n_p_traces = 0
    n_p_cal_ok = 0

    for grp in pj["panel_groups"]:
        ana_by_pig: Dict[str, SampleAnalysis] = {}
        fold_of: Dict[str, int] = {}
        for fp, pid, fk in zip(grp["files"], grp["pig_ids"], grp["folds"]):
            n_p_traces += 1
            fold_of[pid] = int(fk)
            af = AbifFile(fp)
            ana = analyse_traces(af.traces(), 3, l_sz_p, meth, panel=None, offscale=af.offscale_scans())
            if ana.sizing.ok and ana.sizing.sq >= 0.75:
                n_p_cal_ok += 1
            ana_by_pig[pid] = ana

        for fk in range(5):
            train_pigs = [pid for pid, pf in fold_of.items() if pf != fk]
            test_pigs = [pid for pid, pf in fold_of.items() if pf == fk]

            cal_markers: List[Marker] = []
            for mk_meta in grp["markers_meta"]:
                mname = mk_meta["name"]
                dye = mk_meta["dye"]
                train_als_set = set()
                for pid in train_pigs:
                    tp_raw = truth_map.get(pid, {}).get(mname)
                    if tp_raw:
                        train_als_set.add(int(tp_raw[0]))
                        train_als_set.add(int(tp_raw[1]))
                train_als = sorted(train_als_set)
                if not train_als:
                    continue
                lo_tr = float(min(train_als) - 8.0)
                hi_tr = float(max(train_als) + 8.0)
                tr_nom_mk = Marker(
                    mname,
                    dye,
                    lo_tr,
                    hi_tr,
                    repeat=2,
                    bins=[Bin(str(a), float(a), 0.55, 0.55) for a in train_als],
                )

                obs_for_al: Dict[int, List[float]] = defaultdict(list)
                for pid in train_pigs:
                    tp_raw = truth_map.get(pid, {}).get(mname)
                    if not tp_raw:
                        continue
                    t_a, t_b = sorted([int(tp_raw[0]), int(tp_raw[1])])
                    mc_raw = call_marker(ana_by_pig[pid], tr_nom_mk, meth)
                    csz = sorted([float(a.size) for a in mc_raw.alleles])
                    if t_a == t_b and len(csz) == 1:
                        obs_for_al[t_a].append(csz[0])
                    elif t_a != t_b and len(csz) == 2:
                        obs_for_al[t_a].append(csz[0])
                        obs_for_al[t_b].append(csz[1])

                xs, ys, med_map, sd_map = [], [], {}, {}
                for ai, vals in obs_for_al.items():
                    if vals:
                        mv = float(np.median(vals))
                        if abs(mv - ai) <= 7.0:
                            med_map[ai] = mv
                            sd_map[ai] = float(np.std(vals, ddof=1)) if len(vals) >= 2 else 0.25
                            xs.append(float(ai))
                            ys.append(mv)
                slope, intercept = _robust_linear_fit(xs, ys)
                cal_bins = []
                for a in train_als:
                    ctr = med_map[a] if a in med_map else float(intercept + slope * a)
                    if bin_hw is None:
                        hw = float(np.clip(max(0.40, 2.0 * sd_map[a]), 0.40, 0.85)) if a in sd_map else 0.55
                    else:
                        hw = float(bin_hw)
                    cal_bins.append(Bin(str(a), ctr, hw, hw))
                cal_markers.append(Marker(mname, dye, lo_tr, hi_tr, repeat=2, bins=cal_bins))

                for pid in test_pigs:
                    tp_raw = truth_map.get(pid, {}).get(mname)
                    if tp_raw and (int(tp_raw[0]) not in train_als_set or int(tp_raw[1]) not in train_als_set):
                        novel_pair_keys.add(f"{pid}||{mname}")

            cal_panel = Panel(f"CV_{grp['panel']}_f{fk}", "PigSSR", markers=cal_markers)
            fold_test_anas: Dict[str, SampleAnalysis] = {}
            rescue_records = []
            for idx_s, pid in enumerate(test_pigs):
                ana_copy = copy.copy(ana_by_pig[pid])
                ana_copy.calls = {}
                for cmk in cal_markers:
                    ana_copy.calls[cmk.name] = call_marker(ana_copy, cmk, meth)
                fold_test_anas[pid] = ana_copy
                if use_1bp_rescue:
                    rescue_records.append((idx_s, cal_panel.name, meth.name, ana_copy, set()))

            if use_1bp_rescue and len(rescue_records) >= 3:
                apply_project_1bp_rescue(
                    rescue_records,
                    {cal_panel.name: cal_panel},
                    {meth.name: meth},
                )

            for pid, ana_copy in fold_test_anas.items():
                for cmk in cal_markers:
                    mc = ana_copy.calls[cmk.name]
                    k_id = f"{pid}||{cmk.name}"
                    cv_calls[k_id] = [a.allele for a in mc.alleles]
                    cv_gqs[k_id] = float(mc.gq)

    dt = time.perf_counter() - t0
    print(
        f"  [FragmentMapper pigs {label_str}] TOTAL {n_p_traces} traces in {dt:.2f}s "
        f"({n_p_traces / max(dt, 1e-6):.1f} traces/s)"
    )
    return {
        "n_traces": n_p_traces,
        "n_calibrated": n_p_cal_ok,
        "wall_sec": round(dt, 2),
        "traces_per_sec": round(n_p_traces / max(dt, 1e-6), 1),
        "cv_calls": cv_calls,
        "cv_gqs": cv_gqs,
        "novel_pair_keys": sorted(novel_pair_keys),
    }


def run_fragmentmapper_head_to_head(manifest: dict) -> dict:
    """Run FragmentMapper on the exact same manifest and timing boundary as Fragman and Fraggler."""
    print("\n--- Running FragmentMapper on shared peer-comparison manifest ---")
    rfu_thresholds = [int(x) for x in manifest.get("rfu_sweep_thresholds", RFU_SWEEP)]
    rfu_sweep_out: Dict[str, Dict[str, dict]] = {str(t): {} for t in rfu_thresholds}
    calib_out = {}
    all_loo: List[float] = []

    for st in manifest["calib_studies"]:
        slug = st["slug"]
        files = st["files"]
        l_ch0 = int(st["ladder_channel"]) - 1
        l_sz = np.asarray(st["ladder_sizes"], dtype=float)

        # Documented default min_height = 50 RFU (timed for throughput)
        t0 = time.perf_counter()
        n_parsed = 0
        n_pass75 = 0
        n_pass_unified = 0
        st_loo: List[float] = []
        loo_by_idx: Dict[str, float] = {}
        loaded_traces: List[Optional[np.ndarray]] = []
        for idx_f, fp in enumerate(files):
            try:
                af = AbifFile(fp)
                tr = af.traces()
                loaded_traces.append(tr)
                n_parsed += 1
                ch = min(l_ch0, tr.shape[0] - 1)
                sr = size_sample(tr, ch, l_sz, method="local_southern", min_height=50.0)
                if sr.ok and sr.monotonic and len(sr.ladder_scans) >= 6:
                    errs = _fm_loo_single(sr.ladder_scans, sr.ladder_sizes)
                    med_e = float(np.median(errs)) if errs else None
                    if med_e is not None and med_e <= 1.0:
                        n_pass_unified += 1
                    if sr.sq >= 0.75:
                        n_pass75 += 1
                        if med_e is not None:
                            st_loo.append(med_e)
                            all_loo.append(med_e)
                            loo_by_idx[str(idx_f)] = round(med_e, 5)
            except Exception:
                loaded_traces.append(None)
        dt = time.perf_counter() - t0

        rfu_sweep_out["50"][slug] = {
            "n_files": len(files),
            "n_pass_unified": n_pass_unified,
            "n_pass_native": n_pass75,
        }

        # Matched-RFU sensitivity sweep (100, 200 RFU)
        for thr in rfu_thresholds:
            if thr == 50:
                continue
            nt_nat = 0
            nt_uni = 0
            for tr in loaded_traces:
                if tr is None:
                    continue
                ch = min(l_ch0, tr.shape[0] - 1)
                sr = size_sample(tr, ch, l_sz, method="local_southern", min_height=float(thr))
                if sr.ok and sr.monotonic and len(sr.ladder_scans) >= 6:
                    errs = _fm_loo_single(sr.ladder_scans, sr.ladder_sizes)
                    if errs and float(np.median(errs)) <= 1.0:
                        nt_uni += 1
                    if sr.sq >= 0.75:
                        nt_nat += 1
            rfu_sweep_out[str(thr)][slug] = {
                "n_files": len(files),
                "n_pass_unified": nt_uni,
                "n_pass_native": nt_nat,
            }

        calib_out[slug] = {
            "n_files": len(files),
            "n_parsed": n_parsed,
            "n_pass": n_pass75,
            "n_pass_unified": n_pass_unified,
            "loo_median_bp": round(float(np.median(st_loo)), 4) if st_loo else None,
            "loo_p95_bp": round(float(np.percentile(st_loo, 95)), 4) if st_loo else None,
            "loo_by_idx": loo_by_idx,
            "wall_sec": round(dt, 2),
            "traces_per_sec": round(len(files) / max(dt, 1e-6), 1),
        }
        print(
            f"  [FragmentMapper calib] {slug:28s} | n={len(files):3d} | unified@50={n_pass_unified:3d} "
            f"(@100={rfu_sweep_out['100'][slug]['n_pass_unified']:3d}, @200={rfu_sweep_out['200'][slug]['n_pass_unified']:3d}) | "
            f"LOO={calib_out[slug]['loo_median_bp']} bp | {calib_out[slug]['traces_per_sec']:5.1f}/s"
        )

    pj = manifest["pigs_job"]
    meth_matched = AnalysisMethod(
        name="Microsatellite_Matched_120RFU",
        calling_mode="enhanced",
        crosstalk_mode="enhanced",
        baseline_method="peak_preserving",
        min_height={d: 120.0 for d in ("blue", "green", "yellow", "red", "orange", "purple")},
        min_het_ratio=0.25,
        ploidy=2,
        plus_a_filter=True,
        short_allele_dominance=True,
        project_1bp_rescue=False,
    )
    meth_default = AnalysisMethod()  # Shipped Microsatellite Default (50 RFU, peak_preserving, 1-bp rescue ON)

    pigs_matched = _run_fm_pigs_cv(pj, meth_matched, bin_hw=0.65, use_1bp_rescue=False, label_str="matched_120RFU")
    pigs_default = _run_fm_pigs_cv(pj, meth_default, bin_hw=None, use_1bp_rescue=True, label_str="shipped_default_50RFU_1bp")

    return {
        "tool": "FragmentMapper",
        "version": __version__,
        "calib_studies": calib_out,
        "calib_rfu_sweep": rfu_sweep_out,
        "calib_loo_overall": {
            "n_traces": len(all_loo),
            "median_bp": round(float(np.median(all_loo)), 4) if all_loo else None,
            "iqr_bp": round(float(np.percentile(all_loo, 75) - np.percentile(all_loo, 25)), 4) if all_loo else None,
            "p95_bp": round(float(np.percentile(all_loo, 95)), 4) if all_loo else None,
        },
        "pigs_matched": pigs_matched,
        "pigs_default": pigs_default,
    }


def _eval_pigs_clustered(
    cv_calls: Dict[str, List[str]],
    p_truth: dict,
    expected_pairs: List[Tuple[str, str]],
    novel_keys: set,
    gqs_map: Optional[Dict[str, float]] = None,
) -> Tuple[dict, Dict[Tuple[str, str], int]]:
    """Evaluate Banayo pigs CV calls with whole-pig clustered bootstrap 95% CIs."""
    tot_gt = ok_gt = tot_al = ok_al = offbin_n = 0
    in_cat_gt = in_cat_ok = 0
    pass_gt = pass_ok = pass_al = pass_al_ok = 0
    flag_gt = flag_ok = 0

    gt_by_ind: Dict[str, List[int]] = defaultdict(list)
    al_by_ind: Dict[str, List[int]] = defaultdict(list)
    pass_by_ind: Dict[str, List[int]] = defaultdict(list)
    hits_map: Dict[Tuple[str, str], int] = {}

    for pid, mname in expected_pairs:
        tp = p_truth[pid][mname]
        k_id = f"{pid}||{mname}"
        called = cv_calls.get(k_id, [])
        if isinstance(called, str):
            called = [called]
        ex, h, _, has_ob = _diploid_match(called, tp)
        ex_i = int(ex)
        hits_map[(pid, mname)] = ex_i
        tot_gt += 1
        ok_gt += ex_i
        tot_al += 2
        ok_al += h
        offbin_n += int(has_ob)
        gt_by_ind[pid].append(ex_i)
        al_by_ind[pid].extend([1] * h + [0] * (2 - h))
        if k_id not in novel_keys:
            in_cat_gt += 1
            in_cat_ok += ex_i
        if gqs_map is not None:
            if gqs_map.get(k_id, 0.0) >= 0.75:
                pass_gt += 1
                pass_ok += ex_i
                pass_al += 2
                pass_al_ok += h
                pass_by_ind[pid].append(ex_i)
            else:
                flag_gt += 1
                flag_ok += ex_i

    gt_cl = {k: (sum(v), len(v)) for k, v in gt_by_ind.items()}
    al_cl = {k: (sum(v), len(v)) for k, v in al_by_ind.items()}
    out = {
        "n_individuals": len(gt_by_ind),
        "n_genotypes": tot_gt,
        "genotype_concordance_pct": _pct(ok_gt, tot_gt),
        "genotype_ci95": list(cluster_bootstrap_ci(gt_cl)),
        "allele_concordance_pct": _pct(ok_al, tot_al),
        "allele_ci95": list(cluster_bootstrap_ci(al_cl)),
        "offbin_pct": _pct(offbin_n, tot_gt),
        "novel_allele_n": len(novel_keys),
        "in_catalogue_n": in_cat_gt,
        "in_catalogue_genotype_concordance_pct": _pct(in_cat_ok, in_cat_gt),
    }
    if gqs_map is not None:
        pass_cl = {k: (sum(v), len(v)) for k, v in pass_by_ind.items()}
        out["pass_gate_n"] = pass_gt
        out["pass_gate_pct"] = _pct(pass_gt, tot_gt)
        out["flagged_n"] = flag_gt
        out["flagged_pct"] = _pct(flag_gt, tot_gt)
        out["pass_gate_genotype_concordance_pct"] = _pct(pass_ok, pass_gt)
        out["pass_gate_genotype_ci95"] = list(cluster_bootstrap_ci(pass_cl))
        out["pass_gate_allele_concordance_pct"] = _pct(pass_al_ok, pass_al)
        out["flagged_genotype_concordance_pct"] = _pct(flag_ok, flag_gt)
    return out, hits_map


def _paired_tool_comparison(
    fm_hits: Dict[Tuple[str, str], int],
    fman_hits: Dict[Tuple[str, str], int],
    expected_pairs: List[Tuple[str, str]],
) -> dict:
    a_only = b_only = both_ok = both_bad = 0
    cl_a: Dict[str, List[int]] = defaultdict(list)
    cl_b: Dict[str, List[int]] = defaultdict(list)
    for pid, mname in expected_pairs:
        ha = fm_hits[(pid, mname)]
        hb = fman_hits[(pid, mname)]
        cl_a[pid].append(ha)
        cl_b[pid].append(hb)
        if ha == 1 and hb == 1:
            both_ok += 1
        elif ha == 1 and hb == 0:
            a_only += 1
        elif ha == 0 and hb == 1:
            b_only += 1
        else:
            both_bad += 1
    tot = len(expected_pairs)
    cl_a_t = {k: (sum(v), len(v)) for k, v in cl_a.items()}
    cl_b_t = {k: (sum(v), len(v)) for k, v in cl_b.items()}
    diff_pt, diff_lo, diff_hi = paired_cluster_bootstrap_diff_ci(cl_a_t, cl_b_t)
    perm = paired_cluster_permutation_test(cl_a_t, cl_b_t, n_perm=10000, seed=42)
    return {
        "n_paired": tot,
        "fm_only": a_only,
        "fragman_only": b_only,
        "both_correct": both_ok,
        "both_wrong": both_bad,
        "diff_pct": diff_pt,
        "diff_ci95_cluster_bootstrap": [diff_lo, diff_hi],
        **perm,
    }


def _compute_matched_loo(fm_res: dict, fman_res: dict, fgl_res: dict, slugs: List[str]) -> dict:
    """Compute matched-subset interior LOO medians across commonly calibrated traces."""
    fm_vs_fman: Tuple[List[float], List[float]] = ([], [])
    all_three: Tuple[List[float], List[float], List[float]] = ([], [], [])
    for slug in slugs:
        m_fm = fm_res["calib_studies"][slug].get("loo_by_idx", {})
        m_fman = fman_res["calib_studies"][slug].get("loo_by_idx", {})
        m_fgl = fgl_res["calib_studies"][slug].get("loo_by_idx", {})
        for k in set(m_fm.keys()) & set(m_fman.keys()):
            fm_vs_fman[0].append(float(m_fm[k]))
            fm_vs_fman[1].append(float(m_fman[k]))
        for k in set(m_fm.keys()) & set(m_fman.keys()) & set(m_fgl.keys()):
            all_three[0].append(float(m_fm[k]))
            all_three[1].append(float(m_fman[k]))
            all_three[2].append(float(m_fgl[k]))

    def _stats(xs: List[float]) -> Optional[dict]:
        if not xs:
            return None
        arr = np.asarray(xs, dtype=float)
        return {
            "median_bp": round(float(np.median(arr)), 4),
            "p95_bp": round(float(np.percentile(arr, 95)), 4),
        }

    return {
        "matched_fm_vs_fragman": {
            "n_common_traces": len(fm_vs_fman[0]),
            "fragmentmapper": _stats(fm_vs_fman[0]),
            "fragman": _stats(fm_vs_fman[1]),
        },
        "matched_all_three": {
            "n_common_traces": len(all_three[0]),
            "fragmentmapper": _stats(all_three[0]),
            "fragman": _stats(all_three[1]),
            "fraggler": _stats(all_three[2]),
        },
    }


def render_peer_comparison_figure(summary: dict, out_png: Path) -> None:
    """Render caption-ready 2x2 light-background peer-comparison figure (300 DPI, Okabe-Ito, no baked-in title)."""
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtCore import QPointF, QRectF, Qt
    from PySide6.QtGui import QColor, QFont, QImage, QPainter, QPainterPath, QPen
    from PySide6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication([])
    _ = app

    W, H = 1960, 1220
    img = QImage(W, H, QImage.Format_ARGB32_Premultiplied)
    img.fill(QColor("#FFFFFF"))
    p = QPainter(img)
    p.setRenderHint(QPainter.Antialiasing, True)
    p.setRenderHint(QPainter.TextAntialiasing, True)

    BG_CARD = QColor("#FFFFFF")
    BDR_CARD = QColor("#CBD5E1")
    TXT_HI = QColor("#0F172A")
    TXT_MID = QColor("#475569")
    TXT_DIM = QColor("#64748B")
    GRID_COL = QColor("#E2E8F0")

    COL_FM = QColor("#009E73")        # Okabe-Ito bluish green
    COL_FRAGMAN = QColor("#0072B2")   # Okabe-Ito blue
    COL_FRAGGLER = QColor("#E69F00")  # Okabe-Ito orange

    fam = "Helvetica Neue" if sys.platform == "darwin" else "DejaVu Sans"

    def _font(sz: float, bold: bool = False) -> QFont:
        f = QFont(fam)
        f.setPointSizeF(sz)
        f.setBold(bold)
        return f

    # Compact legend strip at top — NO baked-in figure title or subtitle (caption-ready)
    leg_items = [
        (COL_FM, f"FragmentMapper v{summary['version']}"),
        (COL_FRAGMAN, f"Fragman {summary['tools']['fragman']['version']} (R)"),
        (COL_FRAGGLER, f"Fraggler {summary['tools']['fraggler']['version']} (Sizing only)"),
    ]
    lx = 36
    for col, lbl in leg_items:
        p.fillRect(QRectF(lx, 20, 14, 14), col)
        p.setFont(_font(10.5, bold=True))
        p.setPen(TXT_HI)
        p.drawText(QRectF(lx + 20, 16, 226, 22), Qt.AlignLeft | Qt.AlignVCenter, lbl)
        lx += 242

    pad_x, pad_top, gap = 36, 52, 26
    cw = (W - 2 * pad_x - gap) / 2.0
    ch = (H - pad_top - 32 - gap) / 2.0
    cards = [
        QRectF(pad_x, pad_top, cw, ch),
        QRectF(pad_x + cw + gap, pad_top, cw, ch),
        QRectF(pad_x, pad_top + ch + gap, cw, ch),
        QRectF(pad_x + cw + gap, pad_top + ch + gap, cw, ch),
    ]
    for r in cards:
        path = QPainterPath()
        path.addRoundedRect(r, 8, 8)
        p.fillPath(path, BG_CARD)
        p.setPen(QPen(BDR_CARD, 1.3))
        p.drawPath(path)

    def _card_hdr(r: QRectF, tag: str, label: str):
        p.setFont(_font(14.5, bold=True))
        p.setPen(TXT_HI)
        p.drawText(QRectF(r.left() + 18, r.top() + 12, 26, 26), Qt.AlignLeft | Qt.AlignVCenter, tag)
        p.setFont(_font(12.2, bold=True))
        p.drawText(QRectF(r.left() + 44, r.top() + 12, r.width() - 62, 26), Qt.AlignLeft | Qt.AlignVCenter, label)

    # ---------------- Panel A: Harmonized Unified Calibration Pass Rate (Documented Defaults)
    rA = cards[0]
    tot_c = summary["multi_study_calibration"]["totals"]
    _card_hdr(
        rA,
        "A",
        f"Harmonized Calibration Pass (n = {tot_c['n_files']}, Documented Defaults: "
        f"FM {tot_c['fragmentmapper_unified_pct']:.1f}% · Fragman {tot_c['fragman_unified_pct']:.1f}% · Fraggler {tot_c['fraggler_unified_pct']:.1f}%)",
    )
    st_rows = summary["multi_study_calibration"]["per_study"]
    gx0, gx1 = rA.left() + 236, rA.right() - 56
    gy0, gy1 = rA.top() + 54, rA.bottom() - 34
    for pct in (0, 25, 50, 75, 100):
        xx = gx0 + (gx1 - gx0) * (pct / 100.0)
        p.setPen(QPen(GRID_COL, 1.0, Qt.DashLine))
        p.drawLine(QPointF(xx, gy0), QPointF(xx, gy1))
        p.setFont(_font(9.0))
        p.setPen(TXT_DIM)
        p.drawText(QRectF(xx - 22, gy1 + 4, 44, 18), Qt.AlignCenter, f"{pct}%")

    row_h = (gy1 - gy0) / len(st_rows)
    for idx, sr in enumerate(st_rows):
        yc = gy0 + idx * row_h + row_h * 0.5
        p.setFont(_font(9.2, bold=True))
        p.setPen(TXT_HI)
        p.drawText(QRectF(rA.left() + 10, yc - 14, 218, 28), Qt.AlignRight | Qt.AlignVCenter, sr["label"])
        bh = min(14.0, row_h * 0.25)
        vals = [
            (sr["fragmentmapper_unified_pct"], COL_FM),
            (sr["fragman_unified_pct"], COL_FRAGMAN),
            (sr["fraggler_unified_pct"], COL_FRAGGLER),
        ]
        for k, (val, col) in enumerate(vals):
            by = yc + (k - 1) * (bh + 2.5) - bh * 0.5
            bw = max(2.0, (gx1 - gx0) * (val / 100.0)) if val > 0 else 2.0
            p.fillRect(QRectF(gx0, by, bw, bh), col)
            p.setFont(_font(8.3, bold=(k == 0)))
            p.setPen(TXT_HI if k == 0 else TXT_MID)
            p.drawText(QRectF(gx0 + bw + 5, by - 2, 50, bh + 4), Qt.AlignLeft | Qt.AlignVCenter, f"{val:.0f}%")

    # ---------------- Panel B: Symmetric All-Call Diploid SSR Genotyping (Banayo Pigs ONLY, Clustered 95% CI)
    rB = cards[1]
    pm = summary["banayo_pigs_5fold_cv"]["matched_120rfu"]
    pd = summary["banayo_pigs_5fold_cv"]["documented_defaults"]
    _card_hdr(
        rB,
        "B",
        f"Banayo et al. 2023 Pigs 5-Fold CV (n = {pm['fragmentmapper']['n_genotypes']:,}, All Calls, Cluster 95% CI)",
    )
    b_groups = [
        (
            "Matched 120 RFU\nExact GT",
            (pm["fragmentmapper"]["genotype_concordance_pct"], pm["fragmentmapper"]["genotype_ci95"]),
            (pm["fragman"]["genotype_concordance_pct"], pm["fragman"]["genotype_ci95"]),
        ),
        (
            "Matched 120 RFU\nAlleles",
            (pm["fragmentmapper"]["allele_concordance_pct"], pm["fragmentmapper"]["allele_ci95"]),
            (pm["fragman"]["allele_concordance_pct"], pm["fragman"]["allele_ci95"]),
        ),
        (
            "Doc. Defaults\nExact GT",
            (pd["fragmentmapper"]["genotype_concordance_pct"], pd["fragmentmapper"]["genotype_ci95"]),
            (pd["fragman"]["genotype_concordance_pct"], pd["fragman"]["genotype_ci95"]),
        ),
        (
            "Doc. Defaults\nAlleles",
            (pd["fragmentmapper"]["allele_concordance_pct"], pd["fragmentmapper"]["allele_ci95"]),
            (pd["fragman"]["allele_concordance_pct"], pd["fragman"]["allele_ci95"]),
        ),
    ]
    bx0, bx1 = rB.left() + 62, rB.right() - 26
    by0, by1 = rB.top() + 68, rB.bottom() - 58
    for pct in (0, 25, 50, 75, 100):
        yy = by1 - (by1 - by0) * (pct / 100.0)
        p.setPen(QPen(GRID_COL, 1.0, Qt.DashLine))
        p.drawLine(QPointF(bx0, yy), QPointF(bx1, yy))
        p.setFont(_font(9.0))
        p.setPen(TXT_DIM)
        p.drawText(QRectF(rB.left() + 10, yy - 9, 46, 18), Qt.AlignRight | Qt.AlignVCenter, f"{pct}%")

    gw = (bx1 - bx0) / len(b_groups)
    for gi, (lbl, v_fm, v_fman) in enumerate(b_groups):
        xc = bx0 + gi * gw + gw * 0.5
        bar_w = min(56.0, gw * 0.30)
        bars = [
            (v_fm[0], v_fm[1], COL_FM, True),
            (v_fman[0], v_fman[1], COL_FRAGMAN, False),
        ]
        tot_bw = len(bars) * bar_w + 10.0
        sx = xc - tot_bw * 0.5
        for bi, (val, ci, col, bold_v) in enumerate(bars):
            bh = (by1 - by0) * (max(0.0, min(100.0, val)) / 100.0)
            rx = sx + bi * (bar_w + 10.0)
            p.fillRect(QRectF(rx, by1 - bh, bar_w, max(1.5, bh) if val > 0 else 0.0), col)
            top_y_lbl = by1 - bh - 18
            if ci is not None and ci[1] > ci[0]:
                ylo = by1 - (by1 - by0) * (ci[0] / 100.0)
                yhi = by1 - (by1 - by0) * (ci[1] / 100.0)
                xm = rx + bar_w * 0.5
                p.setPen(QPen(TXT_HI, 1.4))
                p.drawLine(QPointF(xm, ylo), QPointF(xm, yhi))
                p.drawLine(QPointF(xm - 5, ylo), QPointF(xm + 5, ylo))
                p.drawLine(QPointF(xm - 5, yhi), QPointF(xm + 5, yhi))
                top_y_lbl = min(top_y_lbl, yhi - 18)
            p.setFont(_font(8.8, bold=bold_v))
            p.setPen(TXT_HI if bold_v else TXT_MID)
            p.drawText(QRectF(rx - 8, top_y_lbl, bar_w + 16, 16), Qt.AlignCenter, f"{val:.1f}%")
        p.setFont(_font(9.5, bold=True))
        p.setPen(TXT_HI)
        p.drawText(QRectF(xc - gw * 0.48, by1 + 8, gw * 0.96, 38), Qt.AlignCenter, lbl)

    # ---------------- Panel C: Per-Dataset Interior LOO Sizing Error + Matched-RFU Sweep Callout
    rC = cards[2]
    m_loo = summary["multi_study_calibration"]["matched_loo"]["matched_fm_vs_fragman"]
    m_fm = m_loo["fragmentmapper"]["median_bp"] if m_loo["fragmentmapper"] else 0.0
    m_fman = m_loo["fragman"]["median_bp"] if m_loo["fragman"] else 0.0
    _card_hdr(
        rC,
        "C",
        f"Interior LOO Error (|Δbp|, Matched n = {m_loo['n_common_traces']}: FM {m_fm:.3f} vs Fragman {m_fman:.3f} bp)",
    )
    cx0, cx1 = rC.left() + 236, rC.right() - 82
    cy0, cy1 = rC.top() + 54, rC.bottom() - 72
    x_cap = 1.50
    for k in range(5):
        v = x_cap * k / 4.0
        xx = cx0 + (cx1 - cx0) * (k / 4.0)
        p.setPen(QPen(GRID_COL, 1.0, Qt.DashLine))
        p.drawLine(QPointF(xx, cy0), QPointF(xx, cy1))
        p.setFont(_font(9.0))
        p.setPen(TXT_DIM)
        p.drawText(QRectF(xx - 26, cy1 + 3, 52, 16), Qt.AlignCenter, f"{v:.2f} bp")

    crh = (cy1 - cy0) / len(st_rows)
    for idx, sr in enumerate(st_rows):
        yc = cy0 + idx * crh + crh * 0.5
        p.setFont(_font(9.1, bold=True))
        p.setPen(TXT_HI)
        p.drawText(QRectF(rC.left() + 10, yc - 14, 218, 28), Qt.AlignRight | Qt.AlignVCenter, sr["label"])
        bh = min(12.5, crh * 0.25)
        entries = [
            (sr["fragmentmapper_loo_bp"], COL_FM, True),
            (sr["fragman_loo_bp"], COL_FRAGMAN, False),
            (sr["fraggler_loo_bp"], COL_FRAGGLER, False),
        ]
        for k, (val, col, is_fm) in enumerate(entries):
            by = yc + (k - 1) * (bh + 2.2) - bh * 0.5
            if val is None:
                p.setFont(_font(8.0))
                p.setPen(TXT_DIM)
                p.drawText(QRectF(cx0 + 4, by - 2, 74, bh + 4), Qt.AlignLeft | Qt.AlignVCenter, "n/a (0 fit)")
                continue
            clipped = val > x_cap
            bw = max(3.0, (cx1 - cx0) * (min(val, x_cap) / x_cap))
            p.fillRect(QRectF(cx0, by, bw, bh), col)
            p.setFont(_font(8.2, bold=is_fm))
            p.setPen(TXT_HI if is_fm else TXT_MID)
            lbl_v = f"{val:.1f} bp ▶" if clipped else f"{val:.3f} bp"
            p.drawText(QRectF(cx0 + bw + 5, by - 2, 76, bh + 4), Qt.AlignLeft | Qt.AlignVCenter, lbl_v)

    sw = summary["multi_study_calibration"]["rfu_sweep_totals"]
    box_sw = QRectF(rC.left() + 18, rC.bottom() - 40, rC.width() - 36, 28)
    p.setPen(QPen(BDR_CARD, 1.0))
    p.setBrush(QColor("#F8FAFC"))
    p.drawRoundedRect(box_sw, 5, 5)
    p.setPen(TXT_HI)
    p.setFont(_font(8.8, bold=True))
    p.drawText(
        box_sw.adjusted(10, 0, -10, 0),
        Qt.AlignLeft | Qt.AlignVCenter,
        f"Matched-RFU Unified Pass (50 / 100 / 200 RFU):  "
        f"FM {sw['50']['fm_pct']:.1f}% / {sw['100']['fm_pct']:.1f}% / {sw['200']['fm_pct']:.1f}%  ·  "
        f"Fragman {sw['50']['fragman_pct']:.1f}% / {sw['100']['fragman_pct']:.1f}% / {sw['200']['fragman_pct']:.1f}%  ·  "
        f"Fraggler {sw['50']['fraggler_pct']:.1f}% / {sw['100']['fraggler_pct']:.1f}% / {sw['200']['fraggler_pct']:.1f}%",
    )

    # ---------------- Panel D: Wall-Clock Throughput (Traces / Sec, Higher Is Better)
    rD = cards[3]
    spd = summary["throughput_comparison"]
    _card_hdr(
        rD,
        "D",
        f"Wall-Clock Throughput (Traces / Sec, Same Workstation; n = 512 & n = {spd['pigs_cohort']['n_traces']:,})",
    )
    d_rows = [
        ("6-Dataset Calibration\n(FragmentMapper)", spd["calib_512"]["fragmentmapper_tps"], COL_FM, True),
        ("6-Dataset Calibration\n(Fraggler, Python)", spd["calib_512"]["fraggler_tps"], COL_FRAGGLER, False),
        ("6-Dataset Calibration\n(Fragman, R)", spd["calib_512"]["fragman_tps"], COL_FRAGMAN, False),
        ("Banayo 20-SSR Cohort\n(FragmentMapper)", spd["pigs_cohort"]["fragmentmapper_tps"], COL_FM, True),
        ("Banayo 20-SSR Cohort\n(Fragman, R)", spd["pigs_cohort"]["fragman_tps"], COL_FRAGMAN, False),
    ]
    dx0, dx1 = rD.left() + 195, rD.right() - 88
    dy0, dy1 = rD.top() + 58, rD.bottom() - 34
    max_tps = max(x[1] for x in d_rows)
    x_ceil = max(20.0, float(np.ceil(max_tps / 20.0) * 20.0))
    for k in range(5):
        v = x_ceil * k / 4.0
        xx = dx0 + (dx1 - dx0) * (k / 4.0)
        p.setPen(QPen(GRID_COL, 1.0, Qt.DashLine))
        p.drawLine(QPointF(xx, dy0), QPointF(xx, dy1))
        p.setFont(_font(9.0))
        p.setPen(TXT_DIM)
        p.drawText(QRectF(xx - 26, dy1 + 4, 52, 18), Qt.AlignCenter, f"{v:.0f}/s")

    drh = (dy1 - dy0) / len(d_rows)
    for idx, (lbl, tps, col, is_fm) in enumerate(d_rows):
        yc = dy0 + idx * drh + drh * 0.5
        if idx == 3:
            p.setPen(QPen(BDR_CARD, 1.2, Qt.DotLine))
            p.drawLine(QPointF(rD.left() + 20, dy0 + 3 * drh), QPointF(rD.right() - 20, dy0 + 3 * drh))
        p.setFont(_font(9.5, bold=is_fm))
        p.setPen(TXT_HI if is_fm else TXT_MID)
        p.drawText(QRectF(rD.left() + 14, yc - 18, 172, 36), Qt.AlignRight | Qt.AlignVCenter, lbl)
        bh = min(28.0, drh * 0.52)
        bw = max(3.0, (dx1 - dx0) * (tps / x_ceil))
        p.fillRect(QRectF(dx0, yc - bh * 0.5, bw, bh), col)
        p.setFont(_font(9.8, bold=is_fm))
        p.setPen(TXT_HI if is_fm else TXT_MID)
        p.drawText(QRectF(dx0 + bw + 8, yc - 12, 76, 24), Qt.AlignLeft | Qt.AlignVCenter, f"{tps:.1f} /s")

    p.end()
    img.setDotsPerMeterX(11811)
    img.setDotsPerMeterY(11811)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    img.save(str(out_png), "PNG")
    print(f"\n==> Saved caption-ready light-background peer-comparison figure: {out_png}")


def write_peer_markdown(summary: dict, out_md: Path) -> None:
    prov = summary.get("provenance", {})
    fm_v = summary["version"]
    fman_v = summary["tools"]["fragman"]["version"]
    fgl_v = summary["tools"]["fraggler"]["version"]
    cal = summary["multi_study_calibration"]
    mloo = cal["matched_loo"]
    pm = summary["banayo_pigs_5fold_cv"]["matched_120rfu"]
    pd = summary["banayo_pigs_5fold_cv"]["documented_defaults"]
    spd = summary["throughput_comparison"]

    def _fbp(v, prec: int = 3) -> str:
        return f"{v:.{prec}f} bp" if v is not None else "—"

    def _ci(pair) -> str:
        return f"({pair[0]:.2f}–{pair[1]:.2f}%)"

    def _fmt_p(pv: float) -> str:
        return "< 0.0001" if pv < 1e-4 else f"{pv:.4f}"

    lines = [
        f"# FragmentMapper v{fm_v} — Fair Head-to-Head Peer Comparison (Fragman & Fraggler-Sizing)",
        "",
        f"Executed under frozen protocol [`benchmarks/PROTOCOL.md`](../PROTOCOL.md) "
        f"(Git commit `{prov.get('git_commit', 'unknown')[:12]}`, dirty=`{prov.get('git_dirty')}`, "
        f"protocol SHA-256 `{str(prov.get('protocol_sha256', ''))[:16]}`). "
        f"Compares **FragmentMapper v{fm_v}** against **Fragman {fman_v}** (R/CRAN; Covarrubias-Pazaran et al., 2016) "
        f"and **Fraggler {fgl_v}** (Python/PyPI; Rosenbaum & Larsson, 2024) on identical publicly archived `.fsa` traces, "
        f"identical size-standard definitions, harmonized calibration criteria, and an identical global individual-grouped 5-fold CV split.",
        "",
        "> **Scope & Fairness Policy:**",
        f"> - **Harmonized calibration criteria across all three tools:** `≥ 6` assigned ladder peaks, strictly monotonic **fitted calibration curve** evaluated on 200 dense scan grid points, and median interior LOO `|Δbp| ≤ 1.0 bp` across `k ≥ 6` peaks using each tool's own calibration model.",
        f"> - **Threshold transparency:** Table 1A compares each tool at its **documented default ladder threshold** (`FragmentMapper 50 RFU`, `Fragman 100 RFU`, `Fraggler 200 RFU`), while Table 1B sweeps **identical matched RFU thresholds** (`50`, `100`, `200 RFU`) across all three tools.",
        f"> - **`Fragman {fman_v}` genotyping fairness:** Both tools learn empirical training bins strictly from their own native callers (`FragmentMapper::call_marker` vs. `Fragman::score.markers` with its full native stutter logic — zero custom peak-picking helpers) under both **matched settings (`120 RFU / ±0.65 bp`)** and **documented defaults**.",
        f"> - **`Fraggler {fgl_v}` scope:** Evaluated strictly on native size-standard calibration and sizing (excluded from diploid SSR genotyping). The known ladder channel is supplied explicitly because its stock auto-channel detector selected the true ladder channel on {summary['tools']['fraggler']['auto_channel_detection']['pct_correct']}% of traces. On both loggerhead turtle datasets, `Fraggler` is also evaluated with its built-in `ROX500` ladder.",
        "> - **Excluded from head-to-head genotyping:** The Lasala et al. (2020) loggerhead turtle family cohort (bins derived from `llz526*.txt` of the same 37 animals) and algorithm-seeded ladder annotations are excluded from peer benchmarking.",
        "> - **`STRyper` (Peccoud, 2025):** Native macOS Swift GUI application without a scriptable headless CLI batch runner; compared architecturally in the documentation and planned for interactive multi-operator evaluation.",
        "",
        "## 1A. Multi-Dataset Calibration (`n = 512` Stratified Traces, Documented Tool Defaults)",
        "",
        "Documented tool defaults: FragmentMapper `50 RFU`, Fragman `100 RFU`, Fraggler `200 RFU`.",
        "",
        "| External Dataset (Size Standard) | Traces | FM Unified (Native `SQ≥0.75`) | Fragman Unified (Native `r≥0.99`) | Fraggler Unified (Native Fit) | FM LOO `|Δbp|` | Fragman LOO `|Δbp|` | Fraggler LOO `|Δbp|` |",
        "|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for sr in cal["per_study"]:
        fgl_extra = ""
        if sr.get("fraggler_native_rox500_pass") is not None:
            fgl_extra = f"; ROX500: {sr['fraggler_native_rox500_pass']}%"
        lines.append(
            f"| {sr['label']} | {sr['n_files']} "
            f"| **{sr['fragmentmapper_unified_pct']:.1f}%** ({sr['fragmentmapper_pass_pct']:.1f}%) "
            f"| {sr['fragman_unified_pct']:.1f}% ({sr['fragman_pass_pct']:.1f}%) "
            f"| {sr['fraggler_unified_pct']:.1f}% ({sr['fraggler_pass_pct']:.1f}%{fgl_extra}) "
            f"| **{_fbp(sr['fragmentmapper_loo_bp'])}** | {_fbp(sr['fragman_loo_bp'])} | {_fbp(sr['fraggler_loo_bp'])} |"
        )
    tot = cal["totals"]
    m2 = mloo["matched_fm_vs_fragman"]
    m3 = mloo["matched_all_three"]
    lines.append(
        f"| **Overall (`n = {tot['n_files']}` traces, 6 datasets)** | **{tot['n_files']}** "
        f"| **{tot['fragmentmapper_unified_pct']:.1f}%** ({tot['fragmentmapper_pass_pct']:.1f}%) "
        f"| **{tot['fragman_unified_pct']:.1f}%** ({tot['fragman_pass_pct']:.1f}%) "
        f"| **{tot['fraggler_unified_pct']:.1f}%** ({tot['fraggler_pass_pct']:.1f}%) "
        f"| **{_fbp(cal['loo_overall']['fragmentmapper']['median_bp'], 4)}** *(n={cal['loo_overall']['fragmentmapper']['n_traces']})* "
        f"| {_fbp(cal['loo_overall']['fragman']['median_bp'], 4)} *(n={cal['loo_overall']['fragman']['n_traces']})* "
        f"| {_fbp(cal['loo_overall']['fraggler']['median_bp'], 4)} *(n={cal['loo_overall']['fraggler']['n_traces']})* |"
    )

    lines += [
        "",
        "## 1B. Matched-RFU Threshold Sensitivity Sweep (`50`, `100`, `200` RFU — Harmonized Unified Pass)",
        "",
        "| Matched Ladder RFU Threshold | FragmentMapper Unified Pass | Fragman Unified Pass | Fraggler Unified Pass |",
        "|---:|---:|---:|---:|",
    ]
    for thr in RFU_SWEEP:
        row_s = cal["rfu_sweep_totals"][str(thr)]
        lines.append(
            f"| `{thr} RFU` | **{row_s['fm_n']} / {tot['n_files']} ({row_s['fm_pct']:.1f}%)** "
            f"| {row_s['fragman_n']} / {tot['n_files']} ({row_s['fragman_pct']:.1f}%) "
            f"| {row_s['fraggler_n']} / {tot['n_files']} ({row_s['fraggler_pct']:.1f}%) |"
        )

    lines += [
        "",
        "**Matched-Subset Interior LOO Precision (commonly calibrated traces):**",
        f"- **FragmentMapper vs. Fragman (`n = {m2['n_common_traces']}` commonly calibrated traces):** FragmentMapper (`local_southern`) **{_fbp(m2['fragmentmapper']['median_bp'], 4)}** median (P95 `{_fbp(m2['fragmentmapper']['p95_bp'], 2)}`) vs. Fragman (`deg ≤ 5 poly`) **{_fbp(m2['fragman']['median_bp'], 4)}** median (P95 `{_fbp(m2['fragman']['p95_bp'], 2)}`).",
        f"- **All Three Tools (`n = {m3['n_common_traces']}` commonly calibrated traces):** FragmentMapper **{_fbp(m3['fragmentmapper']['median_bp'], 4)}** vs. Fragman **{_fbp(m3['fragman']['median_bp'], 4)}** vs. Fraggler **{_fbp(m3['fraggler']['median_bp'], 4)}**.",
        f"- **Modern 5-dye (`DATA5`) SeqStudio compatibility:** On Kuesters et al. (2025) `pooledpeaks`, `Fragman {fman_v}` parses the 2012 Model 3730 files (`6/6`) but fails on all `6/6` 2022 **SeqStudio (`MODL 3200`)** files because `Fragman::storing.inds(channels=5)` reads `DATA.105` rather than `DATA5`; FragmentMapper calibrates all `12/12` (`100%`).",
        "",
        "## 2. Fair Diploid Microsatellite Genotyping (FragmentMapper vs. Fragman)",
        "",
        f"Evaluated on **Banayo et al. (2023) Philippine Pigs** (`196 pigs × 20 ISAG–FAO SSRs`, `n = {pm['fragmentmapper']['n_genotypes']:,}` expected genotypes) using one global individual-grouped 5-fold split (`seed = 42`). Both tools build training allele catalogues, `±8 bp` marker windows, and empirical kit bin centres strictly from the 4 training folds using **each tool's own allele caller** (`novel_allele_n = {pm['fragmentmapper']['novel_allele_n']}` held-out test genotypes carry rare alleles unseen in training; off-bin `?` calls and failed calibrations remain in the denominator and count as discordant). All 95% CIs are **whole-pig clustered bootstrap intervals (`B = 2,000`)**.",
        "",
        "### 2A. Symmetric All-Call Head-to-Head Comparison",
        "",
        "| Protocol & Tool | Held-Out Calls | Allele Concordance (Cluster 95% CI) | Exact Diploid GT Concordance (Cluster 95% CI) | Paired Δ GT (Cluster 95% CI) | Cluster Perm. *p* |",
        "|---|---:|---:|---:|---:|---:|",
        f"| **Matched (`120 RFU`, `±0.65 bp`) — FragmentMapper v{fm_v}** | {pm['fragmentmapper']['n_genotypes']:,} | **{pm['fragmentmapper']['allele_concordance_pct']:.2f}%** {_ci(pm['fragmentmapper']['allele_ci95'])} | **{pm['fragmentmapper']['genotype_concordance_pct']:.2f}%** {_ci(pm['fragmentmapper']['genotype_ci95'])} | **{pm['paired_comparison']['diff_pct']:+.2f}%** ({pm['paired_comparison']['diff_ci95_cluster_bootstrap'][0]:+.2f} to {pm['paired_comparison']['diff_ci95_cluster_bootstrap'][1]:+.2f}%) | `{_fmt_p(pm['paired_comparison']['p_value'])}` |",
        f"| **Matched (`120 RFU`, `±0.65 bp`, `ladd=100`) — Fragman {fman_v}** | {pm['fragman']['n_genotypes']:,} | {pm['fragman']['allele_concordance_pct']:.2f}% {_ci(pm['fragman']['allele_ci95'])} | {pm['fragman']['genotype_concordance_pct']:.2f}% {_ci(pm['fragman']['genotype_ci95'])} | *(reference)* | — |",
        f"| **Doc. Default (`50 RFU + 1-bp rescue`, `auto_bins`) — FragmentMapper v{fm_v}** | {pd['fragmentmapper']['n_genotypes']:,} | **{pd['fragmentmapper']['allele_concordance_pct']:.2f}%** {_ci(pd['fragmentmapper']['allele_ci95'])} | **{pd['fragmentmapper']['genotype_concordance_pct']:.2f}%** {_ci(pd['fragmentmapper']['genotype_ci95'])} | **{pd['paired_comparison']['diff_pct']:+.2f}%** ({pd['paired_comparison']['diff_ci95_cluster_bootstrap'][0]:+.2f} to {pd['paired_comparison']['diff_ci95_cluster_bootstrap'][1]:+.2f}%) | `{_fmt_p(pd['paired_comparison']['p_value'])}` |",
        f"| **Doc. Default (`200 RFU`, `±0.50 bp`, `ladd=200`) — Fragman {fman_v}** | {pd['fragman']['n_genotypes']:,} | {pd['fragman']['allele_concordance_pct']:.2f}% {_ci(pd['fragman']['allele_ci95'])} | {pd['fragman']['genotype_concordance_pct']:.2f}% {_ci(pd['fragman']['genotype_ci95'])} | *(reference)* | — |",
        "",
        "### 2B. FragmentMapper Built-In Quality-Gate Triage (Not Shown in Symmetric Bar Chart)",
        "",
        "Because `Fragman` does not output a per-genotype quality score (`GQ`), FragmentMapper's `GQ ≥ 0.75` review filter is reported separately alongside its exact flagged fraction:",
        "",
        "| FragmentMapper Preset | Retained (`GQ ≥ 0.75`) | Flagged for Review (`GQ < 0.75`) | Pass-Gate Exact GT (Cluster 95% CI) | Pass-Gate Alleles | Flagged Exact GT |",
        "|---|---:|---:|---:|---:|---:|",
        f"| Matched (`120 RFU`, `±0.65 bp`) | {pm['fragmentmapper']['pass_gate_n']:,} ({pm['fragmentmapper']['pass_gate_pct']:.1f}%) | {pm['fragmentmapper']['flagged_n']:,} ({pm['fragmentmapper']['flagged_pct']:.1f}%) | **{pm['fragmentmapper']['pass_gate_genotype_concordance_pct']:.2f}%** {_ci(pm['fragmentmapper']['pass_gate_genotype_ci95'])} | {pm['fragmentmapper']['pass_gate_allele_concordance_pct']:.2f}% | {pm['fragmentmapper']['flagged_genotype_concordance_pct']:.2f}% |",
        f"| Shipped Default (`50 RFU + 1-bp rescue`, `auto_bins`) | {pd['fragmentmapper']['pass_gate_n']:,} ({pd['fragmentmapper']['pass_gate_pct']:.1f}%) | {pd['fragmentmapper']['flagged_n']:,} ({pd['fragmentmapper']['flagged_pct']:.1f}%) | **{pd['fragmentmapper']['pass_gate_genotype_concordance_pct']:.2f}%** {_ci(pd['fragmentmapper']['pass_gate_genotype_ci95'])} | {pd['fragmentmapper']['pass_gate_allele_concordance_pct']:.2f}% | {pd['fragmentmapper']['flagged_genotype_concordance_pct']:.2f}% |",
        "",
        "## 3. Wall-Clock Throughput Summary (Same Workstation)",
        "",
        "| Benchmark Workload | FragmentMapper | Fragman (R) | Fraggler (Python) | FragmentMapper Speedup |",
        "|---|---:|---:|---:|---:|",
        f"| 6-Dataset Calibration (`n = 512` traces, defaults) | **{spd['calib_512']['fragmentmapper_tps']:.1f} traces/s** ({spd['calib_512']['fragmentmapper_sec']:.1f} s) | {spd['calib_512']['fragman_tps']:.1f} traces/s ({spd['calib_512']['fragman_sec']:.1f} s) | {spd['calib_512']['fraggler_tps']:.1f} traces/s ({spd['calib_512']['fraggler_sec']:.1f} s) | **{spd['calib_512']['fragmentmapper_tps'] / max(spd['calib_512']['fragman_tps'], 0.1):.1f}×** vs Fragman, **{spd['calib_512']['fragmentmapper_tps'] / max(spd['calib_512']['fraggler_tps'], 0.1):.1f}×** vs Fraggler |",
        f"| Banayo 20-SSR Cohort (`n = {spd['pigs_cohort']['n_traces']:,}` traces, 5-fold CV, matched 120 RFU) | **{spd['pigs_cohort']['fragmentmapper_tps']:.1f} traces/s** ({spd['pigs_cohort']['fragmentmapper_sec']:.1f} s) | {spd['pigs_cohort']['fragman_tps']:.1f} traces/s ({spd['pigs_cohort']['fragman_sec']:.1f} s) | *(excluded — sizing only)* | **{spd['pigs_cohort']['fragmentmapper_tps'] / max(spd['pigs_cohort']['fragman_tps'], 0.1):.1f}×** vs Fragman |",
    ]
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"==> Saved peer-comparison report: {out_md}")


def main() -> None:
    t_start = time.perf_counter()
    prov = git_and_protocol_provenance(ROOT)
    print("=== Building Shared Head-to-Head Peer-Comparison Manifest (v0.4.0 Protocol) ===")
    manifest, p_truth = build_shared_manifest()

    with tempfile.TemporaryDirectory(prefix="fm_peer_") as td:
        man_path = Path(td) / "manifest.json"
        fragman_out_path = Path(td) / "fragman_out.json"
        fraggler_out_path = Path(td) / "fraggler_out.json"
        man_path.write_text(json.dumps(manifest), encoding="utf-8")

        fm_res = run_fragmentmapper_head_to_head(manifest)

        print("\n--- Running Fragman (R) worker on identical manifest ---")
        subprocess.run(
            ["Rscript", str(ROOT / "benchmarks" / "fragman_worker.R"), str(man_path), str(fragman_out_path)],
            cwd=str(ROOT),
            check=True,
        )
        fman_res = json.loads(fragman_out_path.read_text(encoding="utf-8"))

        print("\n--- Running Fraggler (Python, sizing-only) worker on identical manifest ---")
        fraggler_py = ROOT / ".venv_bench" / "bin" / "python"
        if not fraggler_py.exists():
            raise FileNotFoundError(f"Fraggler benchmark venv not found at {fraggler_py}")
        env = dict(os.environ)
        env["MPLCONFIGDIR"] = "/tmp/mpl_bench"
        subprocess.run(
            [str(fraggler_py), str(ROOT / "benchmarks" / "fraggler_worker.py"), str(man_path), str(fraggler_out_path)],
            cwd=str(ROOT),
            env=env,
            check=True,
        )
        fgl_res = json.loads(fraggler_out_path.read_text(encoding="utf-8"))

    # Aggregate 6-dataset calibration (documented defaults + matched-RFU sweep)
    per_study = []
    tot_n = tot_fm = tot_fman = tot_fgl = 0
    tot_fm_u = tot_fman_u = tot_fgl_u = 0
    sec_fm = sec_fman = sec_fgl = 0.0
    slugs = []
    for st in manifest["calib_studies"]:
        slug = st["slug"]
        slugs.append(slug)
        n_f = len(st["files"])
        fm_s = fm_res["calib_studies"][slug]
        fman_s = fman_res["calib_studies"][slug]
        fgl_s = fgl_res["calib_studies"][slug]
        tot_n += n_f
        tot_fm += fm_s["n_pass"]
        tot_fman += fman_s["n_pass_corr99"]
        tot_fgl += fgl_s["n_pass"]
        tot_fm_u += fm_s["n_pass_unified"]
        tot_fman_u += fman_s["n_pass_unified"]
        tot_fgl_u += fgl_s["n_pass_unified"]
        sec_fm += fm_s["wall_sec"]
        sec_fman += fman_s["wall_sec"]
        sec_fgl += fgl_s["wall_sec"]
        per_study.append(
            {
                "slug": slug,
                "label": st["label"],
                "n_files": n_f,
                "fragmentmapper_pass": fm_s["n_pass"],
                "fragmentmapper_pass_pct": _pct(fm_s["n_pass"], n_f),
                "fragmentmapper_unified": fm_s["n_pass_unified"],
                "fragmentmapper_unified_pct": _pct(fm_s["n_pass_unified"], n_f),
                "fragmentmapper_loo_bp": fm_s["loo_median_bp"],
                "fragman_parsed": fman_s["n_parsed"],
                "fragman_pass": fman_s["n_pass_corr99"],
                "fragman_pass_pct": _pct(fman_s["n_pass_corr99"], n_f),
                "fragman_unified": fman_s["n_pass_unified"],
                "fragman_unified_pct": _pct(fman_s["n_pass_unified"], n_f),
                "fragman_pass_corr95": fman_s["n_pass_corr95"],
                "fragman_loo_bp": fman_s["loo_median_bp"],
                "fraggler_pass": fgl_s["n_pass"],
                "fraggler_pass_pct": _pct(fgl_s["n_pass"], n_f),
                "fraggler_unified": fgl_s["n_pass_unified"],
                "fraggler_unified_pct": _pct(fgl_s["n_pass_unified"], n_f),
                "fraggler_native_rox500_pass": fgl_s.get("n_pass_native_rox500"),
                "fraggler_loo_bp": fgl_s["loo_median_bp"],
            }
        )

    rfu_sweep_totals = {}
    for thr in RFU_SWEEP:
        tk = str(thr)
        fm_n = sum(int(fm_res["calib_rfu_sweep"][tk][sl]["n_pass_unified"]) for sl in slugs)
        fman_n = sum(int(fman_res["calib_rfu_sweep"][tk][sl]["n_pass_unified"]) for sl in slugs)
        fgl_n = sum(int(fgl_res["calib_rfu_sweep"][tk][sl]["n_pass_unified"]) for sl in slugs)
        rfu_sweep_totals[tk] = {
            "fm_n": fm_n,
            "fm_pct": _pct(fm_n, tot_n),
            "fragman_n": fman_n,
            "fragman_pct": _pct(fman_n, tot_n),
            "fraggler_n": fgl_n,
            "fraggler_pct": _pct(fgl_n, tot_n),
        }

    matched_loo = _compute_matched_loo(fm_res, fman_res, fgl_res, slugs)

    expected_pig_pairs: List[Tuple[str, str]] = []
    for grp in manifest["pigs_job"]["panel_groups"]:
        mnames = [mk["name"] for mk in grp["markers_meta"]]
        for pid in grp["pig_ids"]:
            for mname in mnames:
                if mname in p_truth.get(pid, {}):
                    expected_pig_pairs.append((pid, mname))
    novel_keys = set(fm_res["pigs_matched"]["novel_pair_keys"])

    fm_m_eval, fm_m_hits = _eval_pigs_clustered(
        fm_res["pigs_matched"]["cv_calls"], p_truth, expected_pig_pairs, novel_keys, gqs_map=fm_res["pigs_matched"]["cv_gqs"]
    )
    fman_m_eval, fman_m_hits = _eval_pigs_clustered(
        fman_res["pigs_matched"]["cv_calls"], p_truth, expected_pig_pairs, novel_keys
    )
    paired_m = _paired_tool_comparison(fm_m_hits, fman_m_hits, expected_pig_pairs)

    fm_d_eval, fm_d_hits = _eval_pigs_clustered(
        fm_res["pigs_default"]["cv_calls"], p_truth, expected_pig_pairs, novel_keys, gqs_map=fm_res["pigs_default"]["cv_gqs"]
    )
    fman_d_eval, fman_d_hits = _eval_pigs_clustered(
        fman_res["pigs_default"]["cv_calls"], p_truth, expected_pig_pairs, novel_keys
    )
    paired_d = _paired_tool_comparison(fm_d_hits, fman_d_hits, expected_pig_pairs)

    summary = {
        "version": __version__,
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "provenance": prov,
        "tools": {
            "fragmentmapper": {"name": "FragmentMapper", "version": __version__},
            "fragman": {"name": "Fragman", "version": fman_res["version"], "r_version": fman_res["r_version"]},
            "fraggler": {
                "name": "Fraggler",
                "version": fgl_res["version"],
                "python_version": fgl_res["python_version"],
                "scope_note": fgl_res["scope_note"],
                "auto_channel_detection": fgl_res["auto_channel_detection"],
            },
            "stryper_note": (
                "STRyper (Peccoud, 2025) is a native macOS Swift GUI application without a scriptable "
                "headless CLI batch runner; compared architecturally and planned for interactive operator evaluation."
            ),
        },
        "multi_study_calibration": {
            "per_study": per_study,
            "totals": {
                "n_files": tot_n,
                "fragmentmapper_pass": tot_fm,
                "fragmentmapper_pass_pct": _pct(tot_fm, tot_n),
                "fragmentmapper_unified": tot_fm_u,
                "fragmentmapper_unified_pct": _pct(tot_fm_u, tot_n),
                "fragmentmapper_unified_ci95": list(_wilson_ci(tot_fm_u, tot_n)),
                "fragman_pass": tot_fman,
                "fragman_pass_pct": _pct(tot_fman, tot_n),
                "fragman_unified": tot_fman_u,
                "fragman_unified_pct": _pct(tot_fman_u, tot_n),
                "fragman_unified_ci95": list(_wilson_ci(tot_fman_u, tot_n)),
                "fraggler_pass": tot_fgl,
                "fraggler_pass_pct": _pct(tot_fgl, tot_n),
                "fraggler_unified": tot_fgl_u,
                "fraggler_unified_pct": _pct(tot_fgl_u, tot_n),
                "fraggler_unified_ci95": list(_wilson_ci(tot_fgl_u, tot_n)),
            },
            "rfu_sweep_totals": rfu_sweep_totals,
            "rfu_sweep_by_tool": {
                "fragmentmapper": fm_res["calib_rfu_sweep"],
                "fragman": fman_res["calib_rfu_sweep"],
                "fraggler": fgl_res["calib_rfu_sweep"],
            },
            "loo_overall": {
                "fragmentmapper": fm_res["calib_loo_overall"],
                "fragman": fman_res["calib_loo_overall"],
                "fraggler": fgl_res["calib_loo_overall"],
            },
            "matched_loo": matched_loo,
        },
        "banayo_pigs_5fold_cv": {
            "matched_120rfu": {
                "fragmentmapper": fm_m_eval,
                "fragman": fman_m_eval,
                "paired_comparison": paired_m,
            },
            "documented_defaults": {
                "fragmentmapper": fm_d_eval,
                "fragman": fman_d_eval,
                "paired_comparison": paired_d,
            },
            "fraggler_excluded_reason": "Fraggler is a general fragment-sizing toolkit without an SSR stutter/genotyping engine.",
        },
        "throughput_comparison": {
            "calib_512": {
                "n_traces": tot_n,
                "fragmentmapper_sec": round(sec_fm, 2),
                "fragmentmapper_tps": round(tot_n / max(sec_fm, 1e-6), 1),
                "fragman_sec": round(sec_fman, 2),
                "fragman_tps": round(tot_n / max(sec_fman, 1e-6), 1),
                "fraggler_sec": round(sec_fgl, 2),
                "fraggler_tps": round(tot_n / max(sec_fgl, 1e-6), 1),
            },
            "pigs_cohort": {
                "n_traces": fm_res["pigs_matched"]["n_traces"],
                "fragmentmapper_sec": fm_res["pigs_matched"]["wall_sec"],
                "fragmentmapper_tps": fm_res["pigs_matched"]["traces_per_sec"],
                "fragman_sec": fman_res["pigs_matched"]["wall_sec"],
                "fragman_tps": fman_res["pigs_matched"]["traces_per_sec"],
            },
        },
        "total_runtime_sec": round(time.perf_counter() - t_start, 2),
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    json_p = RESULTS_DIR / "peer_comparison.json"
    md_p = RESULTS_DIR / "PEER_COMPARISON.md"
    png_p = DOCS_IMG_DIR / "10_peer_comparison.png"
    json_p.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n==> Saved peer-comparison JSON: {json_p}")
    write_peer_markdown(summary, md_p)
    render_peer_comparison_figure(summary, png_p)

    print("\n=== HEAD-TO-HEAD SUMMARY (v0.4.0 PROTOCOL) ===")
    print(
        f"  Unified Calibration (defaults, n={tot_n}): FM={summary['multi_study_calibration']['totals']['fragmentmapper_unified_pct']}% | "
        f"Fragman={summary['multi_study_calibration']['totals']['fragman_unified_pct']}% | "
        f"Fraggler={summary['multi_study_calibration']['totals']['fraggler_unified_pct']}%"
    )
    for thr in RFU_SWEEP:
        sw = rfu_sweep_totals[str(thr)]
        print(f"    Matched {thr:3d} RFU: FM={sw['fm_pct']}% | Fragman={sw['fragman_pct']}% | Fraggler={sw['fraggler_pct']}%")
    print(
        f"  Banayo Pigs Matched 120 RFU (n={fm_m_eval['n_genotypes']}): "
        f"FM={fm_m_eval['genotype_concordance_pct']}% {fm_m_eval['genotype_ci95']} vs "
        f"Fragman={fman_m_eval['genotype_concordance_pct']}% {fman_m_eval['genotype_ci95']} "
        f"(Δ={paired_m['diff_pct']:+.2f}%, cluster CI {paired_m['diff_ci95_cluster_bootstrap']}, cluster perm p={paired_m['p_value']})"
    )
    print(
        f"  Banayo Pigs Doc. Defaults (n={fm_d_eval['n_genotypes']}): "
        f"FM={fm_d_eval['genotype_concordance_pct']}% {fm_d_eval['genotype_ci95']} vs "
        f"Fragman={fman_d_eval['genotype_concordance_pct']}% {fman_d_eval['genotype_ci95']} "
        f"(Δ={paired_d['diff_pct']:+.2f}%, cluster CI {paired_d['diff_ci95_cluster_bootstrap']}, cluster perm p={paired_d['p_value']})"
    )
    print(f"==> Head-to-head comparison completed in {summary['total_runtime_sec']}s")


if __name__ == "__main__":
    main()
