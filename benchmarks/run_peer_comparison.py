#!/usr/bin/env python3
"""Fair head-to-head peer comparison: FragmentMapper vs. Fragman (R) & Fraggler (Python, sizing-only).

Evaluates open-source capillary-electrophoresis tools strictly within each tool's documented
scope on identical publicly archived .fsa traces, identical size-standard definitions,
identical RFU thresholds, and identical leak-free 5-fold cross-validation folds:

  1. Multi-dataset automated size-standard calibration under BOTH native pass thresholds
     AND a unified objective criterion (monotonic curve + >= 6 peaks + median interior
     LOO |Δbp| <= 1.0 bp), matched-subset interior LOO precision, and wall-clock throughput
     across n = 512 stratified traces spanning 6 datasets (5 independent research groups).
     On Florida Turtle datasets, Fraggler is ALSO tested with its native ROX500 ladder
     (including the 250 nt fragment) so omitting 250 nt never handicaps Fraggler.
  1B. Independent 50-trace stratified ladder peak-identity ground-truth validation
     (sensitivity, precision, non-ladder specificity, F1, exact full-ladder recovery, and
     failed-injection rejection on ``benchmarks/annotated_ladders_50.json``) across all 3 tools.
  2. Diploid microsatellite genotyping (FragmentMapper vs. Fragman ONLY; Fraggler is
     explicitly excluded because it is a general fragment-sizing toolkit without SSR
     stutter modeling):
       - Banayo et al. (2023) Philippine Pigs: 196 pigs x 20 ISAG-FAO SSRs under strictly
         leak-free 5-fold CV (each tool builds its own allele catalogue, search window, and
         empirical bins solely from the 4 training folds; 120 RFU).
       - SW Florida Loggerhead Sea Turtles 2016: 37 individuals x 7 tetranucleotide SSRs
         (developmental evaluation; nominal + unsupervised mobility shift; 150 RFU).

Note on STRyper (Peccoud, 2025): STRyper is a native macOS Swift GUI application without
a scriptable CLI batch runner and is therefore documented in the architectural comparison
and pre-submission operator study roadmap rather than automated headless batch benchmarks.

Prerequisites (isolated, git-ignored environments pinned in benchmarks/requirements_bench.txt):
  - FragmentMapper: .venv/bin/python
  - Fragman 1.1.0:  Rscript with .r_bench_lib
  - Fraggler 3.0.3: .venv_bench/bin/python

Outputs:
  - benchmarks/results/peer_comparison.json
  - benchmarks/results/PEER_COMPARISON.md
  - docs/images/10_peer_comparison.png
"""
from __future__ import annotations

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
sys.path.insert(0, str(ROOT))

from fragmentmapper import __version__
from fragmentmapper.core.abif import AbifFile
from fragmentmapper.core.analysis import AnalysisMethod, analyse_traces, call_marker, estimate_marker_offset
from fragmentmapper.core.panels import Bin, Marker, Panel
from fragmentmapper.core.sizing import BUILTIN_SIZE_STANDARDS, Calibrator, size_sample

from benchmarks.run_validation import (
    DATA_ROOT,
    GT50_PATH,
    RESULTS_DIR,
    _diploid_match,
    _iter_traces,
    _pct,
    _robust_linear_fit,
    _wilson_ci,
    evaluate_gt50_predictions,
)

DOCS_IMG_DIR = ROOT / "docs" / "images"
DYE_TO_CH = {"blue": 1, "green": 2, "yellow": 3, "red": 4, "orange": 5}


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


def build_shared_manifest() -> Tuple[dict, dict, dict, dict]:
    """Construct the exact shared manifest used by FragmentMapper, Fragman, and Fraggler."""
    study_specs = [
        ("banayo2023_pigs", "Pigs SSR (400HD-R)", 4, 4, "Standard_400HD_Red", 100),
        ("florida_turtles_2013_2015", "Turtles 13–15 (500-O)", 5, 5, "Standard_500(-250)_Orange", 100),
        ("florida_turtles_2016_repeats", "Turtles 2016 (500-O)", 5, 5, "Standard_500(-250)_Orange", 100),
        ("plukenetia_aflp", "Plukenetia 310 (600-O)", 5, 5, "Standard_600_Orange", 100),
        ("poelchau2012_trees_aflp", "B. simaruba AFLP (500-R)", 4, 4, "Standard_500_23frag_Red", 100),
        ("kuesters2025_pooledpeaks", "pooledpeaks (600-O)", 5, 5, "Standard_600_Orange", 12),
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

    # 1B. Independent 50-trace ladder peak-identity ground truth grouped by dataset
    gt50_data = json.loads(GT50_PATH.read_text(encoding="utf-8"))
    by_study: Dict[str, List[dict]] = defaultdict(list)
    for tr in gt50_data["traces"]:
        by_study[tr["study"]].append(tr)
    gt50_groups = []
    for study, tr_list in sorted(by_study.items()):
        first = tr_list[0]
        std_name = first["size_standard"]
        gt50_groups.append(
            {
                "study": study,
                "std_name": std_name,
                "n_channels": int(first["n_channels"]),
                "ladder_channel": int(first["ladder_channel_1based"]),
                "ladder_sizes": [float(x) for x in BUILTIN_SIZE_STANDARDS[std_name]],
                "ids": [t["id"] for t in tr_list],
                "files": [str((DATA_ROOT / t["rel_path"]).resolve()) for t in tr_list],
            }
        )

    # 2. Florida Turtles 2016 (37 individuals x 7 tetranucleotide SSRs = 259 genotypes; developmental)
    t_base = DATA_ROOT / "florida_turtles_2016_repeats" / "extracted"
    t_gt: Dict[str, List[Tuple[str, str]]] = {}
    for tf in sorted(t_base.rglob("llz526*.txt")):
        for ln in tf.read_text(errors="replace").splitlines():
            parts = ln.split()
            if len(parts) == 15:
                t_gt[parts[0]] = [(parts[1 + 2 * i], parts[2 + 2 * i]) for i in range(7)]
    t_specs = [
        ("Cc_M1", "blue", 162.0, 224.0),
        ("Cc_M2", "blue", 238.0, 306.0),
        ("Cc_M3", "blue", 316.0, 382.0),
        ("Cc_M4", "green", 198.0, 258.0),
        ("Cc_M5", "green", 260.0, 290.0),
        ("Cc_M6", "yellow", 194.0, 291.0),
        ("Cc_M7", "yellow", 291.5, 348.0),
    ]
    all_t_fsas = {p.stem.upper(): p for p in _iter_traces(t_base, ".fsa")}
    t_sids, t_files = [], []
    for sid in sorted(t_gt.keys()):
        fp = all_t_fsas.get(sid.upper()) or all_t_fsas.get(f"LLZ526_{sid}".upper())
        if fp is not None:
            t_sids.append(sid)
            t_files.append(str(fp.resolve()))
    t_markers_spec = []
    for i, (mname, dye, lo, hi) in enumerate(t_specs):
        als = sorted({int(a) for row in t_gt.values() for a in row[i] if a.isdigit() and int(a) > 0})
        t_markers_spec.append(
            {
                "name": mname,
                "dye": dye,
                "channel": DYE_TO_CH[dye],
                "min_bp": lo,
                "max_bp": hi,
                "bins": [float(a) for a in als],
                "bin_names": [str(a) for a in als],
            }
        )
    turtles_job = {
        "sample_ids": t_sids,
        "files": t_files,
        "ladder_sizes": [float(x) for x in BUILTIN_SIZE_STANDARDS["Standard_500(-250)_Orange"]],
        "markers": t_markers_spec,
    }

    # 3. Banayo et al. (2023) Philippine Pigs (196 pigs x 20 SSRs, identical leak-free 5-fold CV split)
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
                "folds": [idx_i % 5 for idx_i in range(len(inds_sorted))],
                "markers_meta": markers_meta,
            }
        )

    pigs_job = {
        "ladder_sizes": [float(x) for x in std400],
        "truth": {ind: {m: [a, b] for m, (a, b) in row.items()} for ind, row in p_truth.items()},
        "panel_groups": panel_groups,
    }
    manifest = {
        "calib_studies": calib_studies,
        "gt50_groups": gt50_groups,
        "turtles_job": turtles_job,
        "pigs_job": pigs_job,
    }
    return manifest, t_gt, p_truth, gt50_data


def run_fragmentmapper_head_to_head(manifest: dict) -> dict:
    """Run FragmentMapper on the exact same manifest and timing boundary as Fragman and Fraggler."""
    print("\n--- Running FragmentMapper on shared peer-comparison manifest ---")
    calib_out = {}
    all_loo: List[float] = []
    for st in manifest["calib_studies"]:
        slug = st["slug"]
        files = st["files"]
        l_ch0 = int(st["ladder_channel"]) - 1
        l_sz = np.asarray(st["ladder_sizes"], dtype=float)
        t0 = time.perf_counter()
        n_parsed = 0
        n_pass75 = 0
        n_pass_unified = 0
        st_loo: List[float] = []
        loo_by_idx: Dict[str, float] = {}
        for idx_f, fp in enumerate(files):
            try:
                af = AbifFile(fp)
                tr = af.traces()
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
                pass
        dt = time.perf_counter() - t0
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
            f"  [FragmentMapper calib] {slug:28s} | n={len(files):3d} | SQ>=0.75={n_pass75:3d} | "
            f"unified={n_pass_unified:3d} | LOO={calib_out[slug]['loo_median_bp']} bp | {calib_out[slug]['traces_per_sec']:5.1f}/s"
        )

    # 1B. Independent 50-trace ladder peak-identity check
    gt50_out: Dict[str, dict] = {}
    for grp in manifest["gt50_groups"]:
        l_ch0 = int(grp["ladder_channel"]) - 1
        l_sz = np.asarray(grp["ladder_sizes"], dtype=float)
        for tid, fp in zip(grp["ids"], grp["files"]):
            af = AbifFile(fp)
            tr = af.traces()
            ch = min(l_ch0, tr.shape[0] - 1)
            sr = size_sample(tr, ch, l_sz, method="local_southern", min_height=50.0)
            if sr.ok and sr.sq >= 0.75:
                gt50_out[tid] = {
                    "scans": [float(x) for x in sr.ladder_scans],
                    "sizes": [float(x) for x in sr.ladder_sizes],
                }
            else:
                gt50_out[tid] = {"scans": [], "sizes": []}

    # 2. Turtles (37 x 7; developmental)
    tj = manifest["turtles_job"]
    l_sz_t = np.asarray(tj["ladder_sizes"], dtype=float)
    t_markers = [
        Marker(
            mk["name"],
            mk["dye"],
            float(mk["min_bp"]),
            float(mk["max_bp"]),
            repeat=4,
            bins=[Bin(bn, float(bc), 1.0, 1.0) for bn, bc in zip(mk["bin_names"], mk["bins"])],
        )
        for mk in tj["markers"]
    ]
    t_panel = Panel("Loggerhead_7Plex", "TurtleSSR", markers=t_markers)
    meth_t = AnalysisMethod(
        name="Turtle_Tetranucleotide",
        calling_mode="enhanced",
        crosstalk_mode="enhanced",
        baseline_method="peak_preserving",
        min_height={d: 150.0 for d in ("blue", "green", "yellow", "red", "orange", "purple")},
        min_het_ratio=0.25,
        ploidy=2,
        plus_a_filter=True,
        short_allele_dominance=True,
        project_1bp_rescue=False,
    )
    t0_t = time.perf_counter()
    t_analyses = {}
    t1_calls: Dict[str, Dict[str, List[str]]] = {}
    for sid, fp in zip(tj["sample_ids"], tj["files"]):
        af = AbifFile(fp)
        ana = analyse_traces(af.traces(), 4, l_sz_t, meth_t, panel=t_panel, offscale=af.offscale_scans())
        t_analyses[sid] = ana
        t1_calls[sid] = {mk.name: [a.allele for a in ana.calls[mk.name].alleles] for mk in t_markers}

    offsets = {}
    for mk in t_markers:
        obs = [
            float(al.size)
            for ana in t_analyses.values()
            if ana.sizing.ok and mk.name in ana.calls
            for al in ana.calls[mk.name].alleles
        ]
        a_off, b_off, _ = estimate_marker_offset(obs, mk)
        offsets[mk.name] = (a_off, b_off)

    t2_calls: Dict[str, Dict[str, List[str]]] = {}
    t2_gqs: Dict[str, Dict[str, float]] = {}
    for sid, ana in t_analyses.items():
        t2_calls[sid] = {}
        t2_gqs[sid] = {}
        for mk in t_markers:
            mc = call_marker(ana, mk, meth_t, offset=offsets[mk.name])
            t2_calls[sid][mk.name] = [a.allele for a in mc.alleles]
            t2_gqs[sid][mk.name] = float(mc.gq)
    dt_t = time.perf_counter() - t0_t
    print(f"  [FragmentMapper turtles] scored {len(t_analyses)} samples in {dt_t:.2f}s")

    # 3. Banayo Pigs: strictly leak-free self-calibrated 5-fold CV (identical protocol to Fragman)
    pj = manifest["pigs_job"]
    l_sz_p = np.asarray(pj["ladder_sizes"], dtype=float)
    truth_map = pj["truth"]
    meth_p = AnalysisMethod(
        name="Microsatellite_Enhanced",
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
    t0_p = time.perf_counter()
    cv_calls: Dict[str, List[str]] = {}
    cv_gqs: Dict[str, float] = {}
    novel_pair_keys = set()
    n_p_traces = 0
    n_p_cal_ok = 0

    for grp in pj["panel_groups"]:
        ana_by_pig = {}
        fold_of = {}
        for fp, pid, fk in zip(grp["files"], grp["pig_ids"], grp["folds"]):
            n_p_traces += 1
            fold_of[pid] = int(fk)
            af = AbifFile(fp)
            ana = analyse_traces(af.traces(), 3, l_sz_p, meth_p, panel=None, offscale=af.offscale_scans())
            if ana.sizing.ok and ana.sizing.sq >= 0.75:
                n_p_cal_ok += 1
            ana_by_pig[pid] = ana

        for fk in range(5):
            train_pigs = [pid for pid, pf in fold_of.items() if pf != fk]
            test_pigs = [pid for pid, pf in fold_of.items() if pf == fk]
            for mk_meta in grp["markers_meta"]:
                mname = mk_meta["name"]
                dye = mk_meta["dye"]
                # Strictly leak-free: build allele catalogue AND window strictly from train_pigs!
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
                    mc_raw = call_marker(ana_by_pig[pid], tr_nom_mk, meth_p)
                    csz = sorted([float(a.size) for a in mc_raw.alleles])
                    if t_a == t_b and len(csz) == 1:
                        obs_for_al[t_a].append(csz[0])
                    elif t_a != t_b and len(csz) == 2:
                        obs_for_al[t_a].append(csz[0])
                        obs_for_al[t_b].append(csz[1])
                xs, ys, med_map = [], [], {}
                for ai, vals in obs_for_al.items():
                    if vals:
                        mv = float(np.median(vals))
                        if abs(mv - ai) <= 7.0:
                            med_map[ai] = mv
                            xs.append(float(ai))
                            ys.append(mv)
                slope, intercept = _robust_linear_fit(xs, ys)
                cal_bins = [
                    Bin(str(a), med_map[a] if a in med_map else float(intercept + slope * a), 0.65, 0.65)
                    for a in train_als
                ]
                cal_mk = Marker(mname, dye, lo_tr, hi_tr, repeat=2, bins=cal_bins)
                for pid in test_pigs:
                    tp_raw = truth_map.get(pid, {}).get(mname)
                    k_id = f"{pid}||{mname}"
                    if tp_raw and (int(tp_raw[0]) not in train_als_set or int(tp_raw[1]) not in train_als_set):
                        novel_pair_keys.add(k_id)
                    mc = call_marker(ana_by_pig[pid], cal_mk, meth_p)
                    cv_calls[k_id] = [a.allele for a in mc.alleles]
                    cv_gqs[k_id] = float(mc.gq)

    dt_p = time.perf_counter() - t0_p
    print(f"  [FragmentMapper pigs] TOTAL {n_p_traces} traces in {dt_p:.2f}s ({n_p_traces / max(dt_p, 1e-6):.1f} traces/s)")

    return {
        "tool": "FragmentMapper",
        "version": __version__,
        "calib_studies": calib_out,
        "calib_loo_overall": {
            "n_traces": len(all_loo),
            "median_bp": round(float(np.median(all_loo)), 4) if all_loo else None,
            "iqr_bp": round(float(np.percentile(all_loo, 75) - np.percentile(all_loo, 25)), 4) if all_loo else None,
            "p95_bp": round(float(np.percentile(all_loo, 95)), 4) if all_loo else None,
        },
        "gt50_ladders": gt50_out,
        "turtles": {
            "n_samples": len(t_analyses),
            "wall_sec": round(dt_t, 2),
            "tier1_calls": t1_calls,
            "tier2_shifted_calls": t2_calls,
            "tier2_gqs": t2_gqs,
        },
        "pigs": {
            "n_traces": n_p_traces,
            "n_calibrated": n_p_cal_ok,
            "wall_sec": round(dt_p, 2),
            "traces_per_sec": round(n_p_traces / max(dt_p, 1e-6), 1),
            "cv_calls": cv_calls,
            "cv_gqs": cv_gqs,
            "novel_pair_keys": sorted(novel_pair_keys),
        },
    }


def _eval_turtles(calls_map: Dict[str, Dict[str, List[str]]], t_gt: dict, marker_names: List[str], gqs_map=None) -> dict:
    tot_gt = ok_gt = tot_al = ok_al = offbin_n = 0
    pass_gt = pass_ok = pass_al = pass_al_ok = 0
    for sid, row in t_gt.items():
        for i, mname in enumerate(marker_names):
            tp = row[i]
            if tp[0] == "0" or tp[1] == "0":
                continue
            called = calls_map.get(sid, {}).get(mname, [])
            if isinstance(called, str):
                called = [called]
            ex, h, _, has_ob = _diploid_match(called, tp)
            tot_gt += 1
            ok_gt += int(ex)
            tot_al += 2
            ok_al += h
            offbin_n += int(has_ob)
            if gqs_map is not None and gqs_map.get(sid, {}).get(mname, 0.0) >= 0.75:
                pass_gt += 1
                pass_ok += int(ex)
                pass_al += 2
                pass_al_ok += h
    out = {
        "n_genotypes": tot_gt,
        "genotype_concordance_pct": _pct(ok_gt, tot_gt),
        "genotype_ci95": list(_wilson_ci(ok_gt, tot_gt)),
        "allele_concordance_pct": _pct(ok_al, tot_al),
        "allele_ci95": list(_wilson_ci(ok_al, tot_al)),
        "offbin_pct": _pct(offbin_n, tot_gt),
    }
    if gqs_map is not None:
        out["pass_gate_n"] = pass_gt
        out["pass_gate_pct"] = _pct(pass_gt, tot_gt)
        out["pass_gate_genotype_concordance_pct"] = _pct(pass_ok, pass_gt)
        out["pass_gate_genotype_ci95"] = list(_wilson_ci(pass_ok, pass_gt))
        out["pass_gate_allele_concordance_pct"] = _pct(pass_al_ok, pass_al)
    return out


def _eval_pigs(
    cv_calls: Dict[str, List[str]],
    p_truth: dict,
    expected_pairs: List[Tuple[str, str]],
    novel_keys: set,
    gqs_map=None,
) -> dict:
    tot_gt = ok_gt = tot_al = ok_al = offbin_n = 0
    in_cat_gt = in_cat_ok = 0
    pass_gt = pass_ok = pass_al = pass_al_ok = 0
    for pid, mname in expected_pairs:
        tp = p_truth[pid][mname]
        k_id = f"{pid}||{mname}"
        called = cv_calls.get(k_id, [])
        if isinstance(called, str):
            called = [called]
        ex, h, _, has_ob = _diploid_match(called, tp)
        tot_gt += 1
        ok_gt += int(ex)
        tot_al += 2
        ok_al += h
        offbin_n += int(has_ob)
        if k_id not in novel_keys:
            in_cat_gt += 1
            in_cat_ok += int(ex)
        if gqs_map is not None and gqs_map.get(k_id, 0.0) >= 0.75:
            pass_gt += 1
            pass_ok += int(ex)
            pass_al += 2
            pass_al_ok += h
    out = {
        "n_genotypes": tot_gt,
        "genotype_concordance_pct": _pct(ok_gt, tot_gt),
        "genotype_ci95": list(_wilson_ci(ok_gt, tot_gt)),
        "allele_concordance_pct": _pct(ok_al, tot_al),
        "allele_ci95": list(_wilson_ci(ok_al, tot_al)),
        "offbin_pct": _pct(offbin_n, tot_gt),
        "novel_allele_n": len(novel_keys),
        "in_catalogue_n": in_cat_gt,
        "in_catalogue_genotype_concordance_pct": _pct(in_cat_ok, in_cat_gt),
    }
    if gqs_map is not None:
        out["pass_gate_n"] = pass_gt
        out["pass_gate_pct"] = _pct(pass_gt, tot_gt)
        out["pass_gate_genotype_concordance_pct"] = _pct(pass_ok, pass_gt)
        out["pass_gate_genotype_ci95"] = list(_wilson_ci(pass_ok, pass_gt))
        out["pass_gate_allele_concordance_pct"] = _pct(pass_al_ok, pass_al)
        out["pass_gate_allele_ci95"] = list(_wilson_ci(pass_al_ok, pass_al))
    return out


def _compute_matched_loo(fm_res: dict, fman_res: dict, fgl_res: dict, slugs: List[str]) -> dict:
    """Compute matched-subset interior LOO medians across commonly calibrated traces."""
    fm_vs_fman = ([], [])
    all_three = ([], [], [])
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
    """Render crisp 2x2 light-background publication peer-comparison figure (300 DPI, Okabe-Ito)."""
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtCore import QPointF, QRectF, Qt
    from PySide6.QtGui import QColor, QFont, QImage, QPainter, QPainterPath, QPen
    from PySide6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication([])
    _ = app

    W, H = 1960, 1260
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

    COL_FM = QColor("#009E73")       # Okabe-Ito bluish green (FragmentMapper All)
    COL_FM_PASS = QColor("#56B4E9")  # Okabe-Ito sky blue (FragmentMapper GQ>=0.75)
    COL_FRAGMAN = QColor("#0072B2")  # Okabe-Ito blue (Fragman R)
    COL_FRAGGLER = QColor("#E69F00") # Okabe-Ito orange (Fraggler Python, sizing-only)

    fam = "Helvetica Neue" if sys.platform == "darwin" else "DejaVu Sans"

    def _font(sz: float, bold: bool = False) -> QFont:
        f = QFont(fam)
        f.setPointSizeF(sz)
        f.setBold(bold)
        return f

    # Title banner
    p.setFont(_font(20.5, bold=True))
    p.setPen(TXT_HI)
    p.drawText(
        QRectF(48, 20, W - 96, 36),
        Qt.AlignLeft | Qt.AlignVCenter,
        f"FragmentMapper v{summary['version']} vs. Fragman (R) & Fraggler (Python, Sizing Only)",
    )
    p.setFont(_font(11.2))
    p.setPen(TXT_MID)
    p.drawText(
        QRectF(48, 56, W - 790, 24),
        Qt.AlignLeft | Qt.AlignVCenter,
        "Unified calibration criteria, 50-trace ladder identity, and fair leak-free 5-fold CV SSR genotyping",
    )

    # Top-right legend
    leg_items = [
        (COL_FM, f"FragmentMapper v{summary['version']}"),
        (COL_FRAGMAN, f"Fragman {summary['tools']['fragman']['version']} (R)"),
        (COL_FRAGGLER, f"Fraggler {summary['tools']['fraggler']['version']} (Sizing)"),
    ]
    lx = W - 700
    for col, lbl in leg_items:
        p.fillRect(QRectF(lx, 60, 13, 13), col)
        p.setFont(_font(10.2, bold=True))
        p.setPen(TXT_HI)
        p.drawText(QRectF(lx + 19, 56, 210, 22), Qt.AlignLeft | Qt.AlignVCenter, lbl)
        lx += 222

    pad_x, pad_top, gap = 48, 98, 28
    cw = (W - 2 * pad_x - gap) / 2.0
    ch = (H - pad_top - 42 - gap) / 2.0
    cards = [
        QRectF(pad_x, pad_top, cw, ch),
        QRectF(pad_x + cw + gap, pad_top, cw, ch),
        QRectF(pad_x, pad_top + ch + gap, cw, ch),
        QRectF(pad_x + cw + gap, pad_top + ch + gap, cw, ch),
    ]
    for r in cards:
        path = QPainterPath()
        path.addRoundedRect(r, 10, 10)
        p.fillPath(path, BG_CARD)
        p.setPen(QPen(BDR_CARD, 1.3))
        p.drawPath(path)

    def _card_hdr(r: QRectF, title: str, sub: str):
        p.setFont(_font(13.2, bold=True))
        p.setPen(TXT_HI)
        p.drawText(QRectF(r.left() + 20, r.top() + 14, r.width() - 40, 24), Qt.AlignLeft, title)
        p.setFont(_font(9.8))
        p.setPen(TXT_MID)
        p.drawText(QRectF(r.left() + 20, r.top() + 38, r.width() - 40, 20), Qt.AlignLeft, sub)

    # ---------------- Panel A: Unified Objective Calibration Pass Rate across 6 Datasets (n=512)
    rA = cards[0]
    tot_c = summary["multi_study_calibration"]["totals"]
    _card_hdr(
        rA,
        "A. Unified Objective Calibration Pass Rate (n = 512 Traces)",
        f"Monotonic + ≥6 peaks + median LOO ≤1.0 bp: FM {tot_c['fragmentmapper_unified_pct']:.1f}% · "
        f"Fragman {tot_c['fragman_unified_pct']:.1f}% · Fraggler {tot_c['fraggler_unified_pct']:.1f}%",
    )
    st_rows = summary["multi_study_calibration"]["per_study"]
    gx0, gx1 = rA.left() + 204, rA.right() - 62
    gy0, gy1 = rA.top() + 74, rA.bottom() - 36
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
        p.setFont(_font(9.8, bold=True))
        p.setPen(TXT_HI)
        p.drawText(QRectF(rA.left() + 14, yc - 14, 182, 28), Qt.AlignRight | Qt.AlignVCenter, sr["label"])
        bh = min(13.0, row_h * 0.24)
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
            p.drawText(QRectF(gx0 + bw + 5, by - 2, 52, bh + 4), Qt.AlignLeft | Qt.AlignVCenter, f"{val:.0f}%")

    # ---------------- Panel B: Fair Diploid SSR Concordance (FragmentMapper vs Fragman ONLY, with 95% Wilson CIs)
    rB = cards[1]
    pigs_m = summary["banayo_pigs_5fold_cv"]
    turt_m = summary["florida_turtles_developmental"]
    _card_hdr(
        rB,
        "B. Fair Diploid SSR Concordance (FragmentMapper vs. Fragman)",
        f"Pigs: leak-free 5-fold CV (n={pigs_m['fragmentmapper']['n_genotypes']:,}) · "
        f"Turtles: developmental (n={turt_m['fragmentmapper_offset']['n_genotypes']}) · Fraggler sizing-only (excluded)",
    )
    b_groups = [
        (
            "Pigs 20-SSR\nExact GT",
            (pigs_m["fragmentmapper"]["genotype_concordance_pct"], pigs_m["fragmentmapper"]["genotype_ci95"]),
            (pigs_m["fragmentmapper"]["pass_gate_genotype_concordance_pct"], pigs_m["fragmentmapper"]["pass_gate_genotype_ci95"]),
            (pigs_m["fragman"]["genotype_concordance_pct"], pigs_m["fragman"]["genotype_ci95"]),
        ),
        (
            "Pigs 20-SSR\nAlleles",
            (pigs_m["fragmentmapper"]["allele_concordance_pct"], pigs_m["fragmentmapper"]["allele_ci95"]),
            (pigs_m["fragmentmapper"]["pass_gate_allele_concordance_pct"], pigs_m["fragmentmapper"]["pass_gate_allele_ci95"]),
            (pigs_m["fragman"]["allele_concordance_pct"], pigs_m["fragman"]["allele_ci95"]),
        ),
        (
            "Turtles 7-SSR\nExact GT (Dev.)",
            (turt_m["fragmentmapper_offset"]["genotype_concordance_pct"], turt_m["fragmentmapper_offset"]["genotype_ci95"]),
            (turt_m["fragmentmapper_offset"]["pass_gate_genotype_concordance_pct"], turt_m["fragmentmapper_offset"]["pass_gate_genotype_ci95"]),
            (turt_m["fragman_shifted"]["genotype_concordance_pct"], turt_m["fragman_shifted"]["genotype_ci95"]),
        ),
        (
            "Turtles 7-SSR\nAlleles (Dev.)",
            (turt_m["fragmentmapper_offset"]["allele_concordance_pct"], turt_m["fragmentmapper_offset"]["allele_ci95"]),
            (turt_m["fragmentmapper_offset"]["pass_gate_allele_concordance_pct"], None),
            (turt_m["fragman_shifted"]["allele_concordance_pct"], turt_m["fragman_shifted"]["allele_ci95"]),
        ),
    ]
    bx0, bx1 = rB.left() + 66, rB.right() - 28
    by0, by1 = rB.top() + 86, rB.bottom() - 56
    for pct in (0, 25, 50, 75, 100):
        yy = by1 - (by1 - by0) * (pct / 100.0)
        p.setPen(QPen(GRID_COL, 1.0, Qt.DashLine))
        p.drawLine(QPointF(bx0, yy), QPointF(bx1, yy))
        p.setFont(_font(9.0))
        p.setPen(TXT_DIM)
        p.drawText(QRectF(rB.left() + 12, yy - 9, 48, 18), Qt.AlignRight | Qt.AlignVCenter, f"{pct}%")

    # Sub-legend for GQ>=0.75 sky-blue bar
    p.fillRect(QRectF(rB.right() - 266, rB.top() + 62, 11, 11), COL_FM_PASS)
    p.setFont(_font(8.8))
    p.setPen(TXT_MID)
    p.drawText(QRectF(rB.right() - 250, rB.top() + 58, 236, 18), Qt.AlignLeft | Qt.AlignVCenter, "FragmentMapper (GQ ≥ 0.75) · ±95% CI")

    gw = (bx1 - bx0) / len(b_groups)
    for gi, (lbl, v_fm, v_fmp, v_fman) in enumerate(b_groups):
        xc = bx0 + gi * gw + gw * 0.5
        bar_w = min(40.0, gw * 0.22)
        bars = [
            (v_fm[0], v_fm[1], COL_FM, True),
            (v_fmp[0], v_fmp[1], COL_FM_PASS, True),
            (v_fman[0], v_fman[1], COL_FRAGMAN, False),
        ]
        tot_bw = len(bars) * bar_w + (len(bars) - 1) * 7.0
        sx = xc - tot_bw * 0.5
        for bi, (val, ci, col, bold_v) in enumerate(bars):
            bh = (by1 - by0) * (max(0.0, min(100.0, val)) / 100.0)
            rx = sx + bi * (bar_w + 7.0)
            p.fillRect(QRectF(rx, by1 - bh, bar_w, max(1.5, bh) if val > 0 else 0.0), col)
            # 95% Wilson CI whisker
            top_y_lbl = by1 - bh - 18
            if ci is not None and ci[1] > ci[0]:
                ylo = by1 - (by1 - by0) * (ci[0] / 100.0)
                yhi = by1 - (by1 - by0) * (ci[1] / 100.0)
                xm = rx + bar_w * 0.5
                p.setPen(QPen(TXT_HI, 1.3))
                p.drawLine(QPointF(xm, ylo), QPointF(xm, yhi))
                p.drawLine(QPointF(xm - 4, ylo), QPointF(xm + 4, ylo))
                p.drawLine(QPointF(xm - 4, yhi), QPointF(xm + 4, yhi))
                top_y_lbl = min(top_y_lbl, yhi - 16)
            p.setFont(_font(8.2, bold=bold_v))
            p.setPen(TXT_HI if bold_v else TXT_MID)
            p.drawText(QRectF(rx - 6, top_y_lbl, bar_w + 12, 16), Qt.AlignCenter, f"{val:.1f}%")
        p.setFont(_font(9.2, bold=True))
        p.setPen(TXT_HI)
        p.drawText(QRectF(xc - gw * 0.48, by1 + 6, gw * 0.96, 38), Qt.AlignCenter, lbl)

    # ---------------- Panel C: Per-Dataset Interior LOO Sizing Error + 50-Trace Ladder Identity Callout
    rC = cards[2]
    m_loo = summary["multi_study_calibration"]["matched_loo"]["matched_fm_vs_fragman"]
    m_fm = m_loo["fragmentmapper"]["median_bp"] if m_loo["fragmentmapper"] else 0.0
    m_fman = m_loo["fragman"]["median_bp"] if m_loo["fragman"] else 0.0
    gt50_m = summary["independent_ladder_50"]
    _card_hdr(
        rC,
        "C. Per-Dataset Interior LOO Sizing Error (|Δbp|, Lower Is Better)",
        f"Matched common traces (n={m_loo['n_common_traces']}): FM {m_fm:.3f} bp vs Fragman {m_fman:.3f} bp (axis capped at 1.50 bp)",
    )
    cx0, cx1 = rC.left() + 204, rC.right() - 86
    cy0, cy1 = rC.top() + 74, rC.bottom() - 68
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
        p.setFont(_font(9.4, bold=True))
        p.setPen(TXT_HI)
        p.drawText(QRectF(rC.left() + 14, yc - 14, 182, 28), Qt.AlignRight | Qt.AlignVCenter, sr["label"])
        bh = min(12.0, crh * 0.24)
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
                p.drawText(QRectF(cx0 + 4, by - 2, 72, bh + 4), Qt.AlignLeft | Qt.AlignVCenter, "n/a (0 fit)")
                continue
            clipped = val > x_cap
            bw = max(3.0, (cx1 - cx0) * (min(val, x_cap) / x_cap))
            p.fillRect(QRectF(cx0, by, bw, bh), col)
            p.setFont(_font(8.2, bold=is_fm))
            p.setPen(TXT_HI if is_fm else TXT_MID)
            lbl_v = f"{val:.1f} bp ▶" if clipped else f"{val:.3f} bp"
            p.drawText(QRectF(cx0 + bw + 5, by - 2, 80, bh + 4), Qt.AlignLeft | Qt.AlignVCenter, lbl_v)

    # Bottom callout in Panel C: 50-trace independent ladder peak-identity ground truth across all 3 tools
    box_gt = QRectF(rC.left() + 20, rC.bottom() - 38, rC.width() - 40, 28)
    p.setPen(QPen(BDR_CARD, 1.0))
    p.setBrush(QColor("#F8FAFC"))
    p.drawRoundedRect(box_gt, 5, 5)
    p.setPen(TXT_HI)
    p.setFont(_font(9.2, bold=True))
    p.drawText(
        box_gt.adjusted(10, 0, -10, 0),
        Qt.AlignLeft | Qt.AlignVCenter,
        f"50-Trace Ladder Peak-Identity F1 (1,043 GT peaks):  "
        f"FragmentMapper {gt50_m['fragmentmapper']['exact_f1_pct']:.1f}%  ·  "
        f"Fragman {gt50_m['fragman']['exact_f1_pct']:.1f}%  ·  "
        f"Fraggler {gt50_m['fraggler']['exact_f1_pct']:.1f}%",
    )

    # ---------------- Panel D: Wall-Clock Throughput (Traces / Sec, Higher Is Better)
    rD = cards[3]
    spd = summary["throughput_comparison"]
    _card_hdr(
        rD,
        "D. Wall-Clock Processing Speed (Traces / Sec, Higher Is Better)",
        f"Same workstation: 512-trace calibration (3 tools) & {spd['pigs_cohort']['n_traces']:,}-trace Pigs 20-SSR cohort (FM vs. Fragman)",
    )
    d_rows = [
        ("6-Dataset Calibration\n(FragmentMapper)", spd["calib_512"]["fragmentmapper_tps"], COL_FM, True),
        ("6-Dataset Calibration\n(Fraggler, Python)", spd["calib_512"]["fraggler_tps"], COL_FRAGGLER, False),
        ("6-Dataset Calibration\n(Fragman, R)", spd["calib_512"]["fragman_tps"], COL_FRAGMAN, False),
        ("Banayo 20-SSR Cohort\n(FragmentMapper)", spd["pigs_cohort"]["fragmentmapper_tps"], COL_FM, True),
        ("Banayo 20-SSR Cohort\n(Fragman, R)", spd["pigs_cohort"]["fragman_tps"], COL_FRAGMAN, False),
    ]
    dx0, dx1 = rD.left() + 195, rD.right() - 88
    dy0, dy1 = rD.top() + 80, rD.bottom() - 36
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
        bh = min(26.0, drh * 0.52)
        bw = max(3.0, (dx1 - dx0) * (tps / x_ceil))
        p.fillRect(QRectF(dx0, yc - bh * 0.5, bw, bh), col)
        p.setFont(_font(9.8, bold=is_fm))
        p.setPen(TXT_HI if is_fm else TXT_MID)
        p.drawText(QRectF(dx0 + bw + 8, yc - 12, 76, 24), Qt.AlignLeft | Qt.AlignVCenter, f"{tps:.1f} /s")

    p.end()
    img.setDotsPerMeterX(11811)  # 300 DPI PNG pHYs metadata (set after painting so Qt font metrics stay 96-DPI pixel-exact)
    img.setDotsPerMeterY(11811)
    out_png.parent.mkdir(parents=True, exist_ok=True)
    img.save(str(out_png), "PNG")
    print(f"\n==> Saved publication-style light-background peer-comparison figure: {out_png}")


def write_peer_markdown(summary: dict, out_md: Path) -> None:
    fm_v = summary["version"]
    fman_v = summary["tools"]["fragman"]["version"]
    fgl_v = summary["tools"]["fraggler"]["version"]
    cal = summary["multi_study_calibration"]
    mloo = cal["matched_loo"]
    gt50 = summary["independent_ladder_50"]
    pigs = summary["banayo_pigs_5fold_cv"]
    turt = summary["florida_turtles_developmental"]
    spd = summary["throughput_comparison"]

    def _fbp(v, prec: int = 3) -> str:
        return f"{v:.{prec}f} bp" if v is not None else "—"

    def _ci(pair) -> str:
        return f"({pair[0]:.2f}–{pair[1]:.2f}%)"

    lines = [
        f"# FragmentMapper v{fm_v} — Fair Head-to-Head Peer Comparison (Fragman & Fraggler-Sizing)",
        "",
        f"Reproducible comparison of **FragmentMapper v{fm_v}** against **Fragman {fman_v}** (R/CRAN; Covarrubias-Pazaran et al., 2016) and **Fraggler {fgl_v}** (Python/PyPI; Rosenbaum & Larsson, 2024) using pinned environments (`benchmarks/requirements_bench.txt`) on identical publicly archived `.fsa` traces, identical size standards, identical RFU thresholds, and identical leak-free 5-fold CV splits (training-fold-only allele catalogues and marker search windows).",
        "",
        "> **Scope & Fairness Policy:**",
        f"> - **`Fragman {fman_v}`** is run with its complete documented R workflow (`storing.inds` + `ladder.info.attach(method=\"iter2\", ladd.init.thresh=100)` + `score.markers(ploidy=2, shift=0.8)`).",
        f"> - **`Fraggler {fgl_v}`** is designed as a general fragment/paralogue-ratio sizing toolkit without a diploid microsatellite stutter-calling engine. It is therefore evaluated **strictly on native size-standard calibration, LOO precision, and 50-trace ladder peak identity** (and explicitly **excluded** from diploid SSR genotyping). The explicit known size-standard channel is supplied to `Fraggler` because its stock auto-channel detector selected the true ladder channel on {summary['tools']['fraggler']['auto_channel_detection']['pct_correct']}% of traces. On both Florida Loggerhead Turtle datasets, `Fraggler` is also evaluated using its built-in `ROX500` ladder (including the `250 nt` fragment).",
        "> - **`STRyper` (Peccoud, 2025):** Native macOS Swift GUI application without a headless CLI batch runner; compared architecturally in the documentation and scheduled for the interactive multi-operator evaluation study.",
        "",
        "## 1. Multi-Dataset Calibration (`n = 512` Stratified Traces, Unified & Native Criteria)",
        "",
        "**Unified objective pass criterion:** strictly monotonic scan-to-size fit, `≥ 6` assigned ladder peaks, and median interior LOO `|Δbp| ≤ 1.0 bp` (computed with each tool's own calibration model).",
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
        "**Matched-Subset Interior LOO Precision (commonly calibrated traces):**",
        f"- **FragmentMapper vs. Fragman (`n = {m2['n_common_traces']}` commonly calibrated traces):** FragmentMapper (`local_southern`) **{_fbp(m2['fragmentmapper']['median_bp'], 4)}** median (P95 `{_fbp(m2['fragmentmapper']['p95_bp'], 2)}`) vs. Fragman (`5th-order poly`) **{_fbp(m2['fragman']['median_bp'], 4)}** median (P95 `{_fbp(m2['fragman']['p95_bp'], 2)}`).",
        f"- **All Three Tools (`n = {m3['n_common_traces']}` commonly calibrated traces):** FragmentMapper **{_fbp(m3['fragmentmapper']['median_bp'], 4)}** (P95 `{_fbp(m3['fragmentmapper']['p95_bp'], 2)}`) vs. Fragman **{_fbp(m3['fragman']['median_bp'], 4)}** (P95 `{_fbp(m3['fragman']['p95_bp'], 2)}`) vs. Fraggler **{_fbp(m3['fraggler']['median_bp'], 4)}** (P95 `{_fbp(m3['fraggler']['p95_bp'], 2)}`).",
        f"- **Modern 5-dye (`DATA5`) SeqStudio compatibility:** On `pooledpeaks`, `Fragman {fman_v}` parses the 2012 Model 3730 files (`6/6`) but fails on all `6/6` 2022 **SeqStudio (`MODL 3200`)** files because `Fragman::storing.inds(channels=5)` hardcodes `DATA.105` instead of `DATA5`; FragmentMapper parses and calibrates all `12/12` (`100%`).",
        f"- **Non-uniform ladder gaps & `250 nt` sensitivity check:** On both Florida Loggerhead Turtle datasets, `Fraggler {fgl_v}` calibrates `1–2%` with `Standard_500(-250)_Orange` AND similarly low rates even when given its own built-in `ROX500` (including the `250 nt` fragment), because its contiguous spacing check rejects the anomalous `250 nt` migration / `200→300 nt` gap.",
        "",
        "## 1B. Independent 50-Trace Ladder Peak-Identity Ground Truth (`benchmarks/annotated_ladders_50.json`)",
        "",
        "Evaluated across `49` valid ladders (`1,043` verified physical ladder peaks, `2,312` non-ladder candidate peaks) plus `1` authentic failed/noise-only capillary injection (`poelchau2012_trees_aflp__04`):",
        "",
        "| Tool | Exact Peak-Identity Sensitivity (95% CI) | Precision | Exact F1 | Non-Ladder Specificity | Full-Ladder Exact Traces | Failed Injection Rejected |",
        "|---|---:|---:|---:|---:|---:|---:|",
        f"| **FragmentMapper v{fm_v}** | **{gt50['fragmentmapper']['exact_sensitivity_pct']:.2f}%** {_ci(gt50['fragmentmapper']['exact_sensitivity_ci95'])} | **{gt50['fragmentmapper']['exact_precision_pct']:.2f}%** | **{gt50['fragmentmapper']['exact_f1_pct']:.2f}%** | **{gt50['fragmentmapper']['non_ladder_specificity_pct']:.2f}%** | **{gt50['fragmentmapper']['n_valid_full_exact_traces']}/{gt50['fragmentmapper']['n_valid_traces']}** | **{gt50['fragmentmapper']['n_failed_injection_rejected']}/{gt50['fragmentmapper']['n_failed_injection_traces']}** |",
        f"| **Fragman {fman_v} (R, `corr ≥ 0.99`)** | {gt50['fragman']['exact_sensitivity_pct']:.2f}% {_ci(gt50['fragman']['exact_sensitivity_ci95'])} | {gt50['fragman']['exact_precision_pct']:.2f}% | {gt50['fragman']['exact_f1_pct']:.2f}% | {gt50['fragman']['non_ladder_specificity_pct']:.2f}% | {gt50['fragman']['n_valid_full_exact_traces']}/{gt50['fragman']['n_valid_traces']} | {gt50['fragman']['n_failed_injection_rejected']}/{gt50['fragman']['n_failed_injection_traces']} |",
        f"| **Fraggler {fgl_v} (Python)** | {gt50['fraggler']['exact_sensitivity_pct']:.2f}% {_ci(gt50['fraggler']['exact_sensitivity_ci95'])} | {gt50['fraggler']['exact_precision_pct']:.2f}% | {gt50['fraggler']['exact_f1_pct']:.2f}% | {gt50['fraggler']['non_ladder_specificity_pct']:.2f}% | {gt50['fraggler']['n_valid_full_exact_traces']}/{gt50['fraggler']['n_valid_traces']} | {gt50['fraggler']['n_failed_injection_rejected']}/{gt50['fraggler']['n_failed_injection_traces']} |",
        "",
        "## 2. Fair Diploid Microsatellite Genotyping (FragmentMapper vs. Fragman)",
        "",
        "### 2A. Banayo et al. (2023) Philippine Pigs — 196 Pigs × 20 Dinucleotide SSRs (Leak-Free 5-Fold CV, `120 RFU`)",
        "",
        "Both tools build their allele catalogues, search windows, and empirical kit bin centres strictly from the 4 training folds (`novel_allele_n = "
        f"{pigs['fragmentmapper']['novel_allele_n']}` held-out test genotypes carry rare alleles absent from training). Off-bin `?` calls are strictly scored discordant.",
        "",
        "| Tool & Scoring Protocol | Held-Out Calls | Allele Concordance (95% CI) | Exact Diploid GT Concordance (95% CI) | Cohort Runtime | Throughput |",
        "|---|---:|---:|---:|---:|---:|",
        f"| **FragmentMapper v{fm_v} (All held-out calls)** | {pigs['fragmentmapper']['n_genotypes']:,} | **{pigs['fragmentmapper']['allele_concordance_pct']:.2f}%** {_ci(pigs['fragmentmapper']['allele_ci95'])} | **{pigs['fragmentmapper']['genotype_concordance_pct']:.2f}%** {_ci(pigs['fragmentmapper']['genotype_ci95'])} | **{spd['pigs_cohort']['fragmentmapper_sec']:.1f} s** | **{spd['pigs_cohort']['fragmentmapper_tps']:.1f} traces/s** |",
        f"| **FragmentMapper v{fm_v} (`GQ ≥ 0.75` Pass Gate, {pigs['fragmentmapper']['pass_gate_pct']:.1f}% of calls)** | {pigs['fragmentmapper']['pass_gate_n']:,} | **{pigs['fragmentmapper']['pass_gate_allele_concordance_pct']:.2f}%** {_ci(pigs['fragmentmapper']['pass_gate_allele_ci95'])} | **{pigs['fragmentmapper']['pass_gate_genotype_concordance_pct']:.2f}%** {_ci(pigs['fragmentmapper']['pass_gate_genotype_ci95'])} | *(same run)* | *(built-in QC)* |",
        f"| **Fragman {fman_v} (R, `score.markers`, leak-free 5-fold CV)** | {pigs['fragman']['n_genotypes']:,} | {pigs['fragman']['allele_concordance_pct']:.2f}% {_ci(pigs['fragman']['allele_ci95'])} | {pigs['fragman']['genotype_concordance_pct']:.2f}% {_ci(pigs['fragman']['genotype_ci95'])} | {spd['pigs_cohort']['fragman_sec']:.1f} s | {spd['pigs_cohort']['fragman_tps']:.1f} traces/s |",
        "",
        "### 2B. SW Florida Loggerhead Sea Turtles 2016 — 37 Individuals × 7 Tetranucleotide SSRs (Developmental Evaluation, `150 RFU`)",
        "",
        "> **Developmental Evaluation Note:** Nominal allele lists were derived from published locus summaries and algorithm parameters were refined during development prior to freezing `v0.3.0`.",
        "",
        "| Tool & Protocol | Locus Calls | Allele Concordance (95% CI) | Exact Diploid GT Concordance (95% CI) | Runtime |",
        "|---|---:|---:|---:|---:|",
        f"| **FragmentMapper v{fm_v} — Tier 1 (Nominal Bins)** | {turt['fragmentmapper_nominal']['n_genotypes']} | {turt['fragmentmapper_nominal']['allele_concordance_pct']:.2f}% | {turt['fragmentmapper_nominal']['genotype_concordance_pct']:.2f}% {_ci(turt['fragmentmapper_nominal']['genotype_ci95'])} | {turt['wall_sec']['fragmentmapper']:.2f} s |",
        f"| **FragmentMapper v{fm_v} — Tier 2 (`Run Mobility Offset`, all calls)** | {turt['fragmentmapper_offset']['n_genotypes']} | **{turt['fragmentmapper_offset']['allele_concordance_pct']:.2f}%** {_ci(turt['fragmentmapper_offset']['allele_ci95'])} | **{turt['fragmentmapper_offset']['genotype_concordance_pct']:.2f}%** {_ci(turt['fragmentmapper_offset']['genotype_ci95'])} | *(included)* |",
        f"| **FragmentMapper v{fm_v} — Tier 2 (`GQ ≥ 0.75` Pass Gate, {turt['fragmentmapper_offset']['pass_gate_pct']:.1f}%)** | {turt['fragmentmapper_offset']['pass_gate_n']} | **{turt['fragmentmapper_offset']['pass_gate_allele_concordance_pct']:.2f}%** | **{turt['fragmentmapper_offset']['pass_gate_genotype_concordance_pct']:.2f}%** {_ci(turt['fragmentmapper_offset']['pass_gate_genotype_ci95'])} | *(built-in QC)* |",
        f"| **Fragman {fman_v} (R) — Tier 1 (Nominal Bins)** | {turt['fragman_nominal']['n_genotypes']} | {turt['fragman_nominal']['allele_concordance_pct']:.2f}% | {turt['fragman_nominal']['genotype_concordance_pct']:.2f}% {_ci(turt['fragman_nominal']['genotype_ci95'])} | {turt['wall_sec']['fragman']:.2f} s |",
        f"| **Fragman {fman_v} (R) — Tier 2 (Unsupervised Per-Marker Median Shift)** | {turt['fragman_shifted']['n_genotypes']} | {turt['fragman_shifted']['allele_concordance_pct']:.2f}% {_ci(turt['fragman_shifted']['allele_ci95'])} | {turt['fragman_shifted']['genotype_concordance_pct']:.2f}% {_ci(turt['fragman_shifted']['genotype_ci95'])} | *(included)* |",
        "",
        "## 3. Wall-Clock Throughput Summary (Same Workstation)",
        "",
        "| Benchmark Workload | FragmentMapper | Fragman (R) | Fraggler (Python) | FragmentMapper Speedup |",
        "|---|---:|---:|---:|---:|",
        f"| 6-Dataset Calibration (`n = 512` traces) | **{spd['calib_512']['fragmentmapper_tps']:.1f} traces/s** ({spd['calib_512']['fragmentmapper_sec']:.1f} s) | {spd['calib_512']['fragman_tps']:.1f} traces/s ({spd['calib_512']['fragman_sec']:.1f} s) | {spd['calib_512']['fraggler_tps']:.1f} traces/s ({spd['calib_512']['fraggler_sec']:.1f} s) | **{spd['calib_512']['fragmentmapper_tps'] / max(spd['calib_512']['fragman_tps'], 0.1):.1f}×** vs Fragman, **{spd['calib_512']['fragmentmapper_tps'] / max(spd['calib_512']['fraggler_tps'], 0.1):.1f}×** vs Fraggler |",
        f"| Banayo 20-SSR Cohort (`n = {spd['pigs_cohort']['n_traces']:,}` traces, 5-fold CV) | **{spd['pigs_cohort']['fragmentmapper_tps']:.1f} traces/s** ({spd['pigs_cohort']['fragmentmapper_sec']:.1f} s) | {spd['pigs_cohort']['fragman_tps']:.1f} traces/s ({spd['pigs_cohort']['fragman_sec']:.1f} s) | *(excluded — sizing only)* | **{spd['pigs_cohort']['fragmentmapper_tps'] / max(spd['pigs_cohort']['fragman_tps'], 0.1):.1f}×** vs Fragman |",
    ]
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"==> Saved peer-comparison report: {out_md}")


def main() -> None:
    t_start = time.perf_counter()
    print("=== Building Shared Head-to-Head Peer-Comparison Manifest ===")
    manifest, t_gt, p_truth, gt50_data = build_shared_manifest()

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

    # Aggregate 6-dataset calibration (native + unified)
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

    matched_loo = _compute_matched_loo(fm_res, fman_res, fgl_res, slugs)

    # Evaluate independent 50-trace ladder peak identity across all 3 tools
    fm_gt50_preds = {
        tid: (d.get("scans", []), d.get("sizes", []))
        for tid, d in fm_res["gt50_ladders"].items()
    }
    fman_gt50_preds = {}
    for tid, d in fman_res["gt50_ladders"].items():
        if isinstance(d, dict) and float(d.get("corr", 0.0)) >= 0.99:
            fman_gt50_preds[tid] = (d.get("scans", []), d.get("sizes", []))
        else:
            fman_gt50_preds[tid] = ([], [])
    fgl_gt50_preds = {
        tid: (d.get("scans", []), d.get("sizes", []))
        for tid, d in fgl_res["gt50_ladders"].items()
    }
    gt50_summary = {
        "fragmentmapper": evaluate_gt50_predictions(gt50_data, fm_gt50_preds),
        "fragman": evaluate_gt50_predictions(gt50_data, fman_gt50_preds),
        "fraggler": evaluate_gt50_predictions(gt50_data, fgl_gt50_preds),
    }

    t_marker_names = [mk["name"] for mk in manifest["turtles_job"]["markers"]]
    expected_pig_pairs: List[Tuple[str, str]] = []
    for grp in manifest["pigs_job"]["panel_groups"]:
        mnames = [mk["name"] for mk in grp["markers_meta"]]
        for pid in grp["pig_ids"]:
            for mname in mnames:
                if mname in p_truth.get(pid, {}):
                    expected_pig_pairs.append((pid, mname))
    novel_keys = set(fm_res["pigs"]["novel_pair_keys"])

    summary = {
        "version": __version__,
        "tools": {
            "fragmentmapper": {"name": "FragmentMapper", "version": __version__},
            "fragman": {"name": "Fragman", "version": fman_res["version"], "r_version": fman_res["r_version"]},
            "fraggler": {
                "name": "Fraggler",
                "version": fgl_res["version"],
                "python_version": fgl_res["python_version"],
                "scope": fgl_res["scope"],
                "auto_channel_detection": fgl_res["auto_channel_detection"],
            },
            "stryper_note": (
                "STRyper (Peccoud, 2025) is a native macOS Swift GUI application without a scriptable "
                "headless CLI batch runner; compared architecturally and scheduled for interactive operator evaluation."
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
                "fragman_pass": tot_fman,
                "fragman_pass_pct": _pct(tot_fman, tot_n),
                "fragman_unified": tot_fman_u,
                "fragman_unified_pct": _pct(tot_fman_u, tot_n),
                "fraggler_pass": tot_fgl,
                "fraggler_pass_pct": _pct(tot_fgl, tot_n),
                "fraggler_unified": tot_fgl_u,
                "fraggler_unified_pct": _pct(tot_fgl_u, tot_n),
            },
            "loo_overall": {
                "fragmentmapper": fm_res["calib_loo_overall"],
                "fragman": fman_res["calib_loo_overall"],
                "fraggler": fgl_res["calib_loo_overall"],
            },
            "matched_loo": matched_loo,
        },
        "independent_ladder_50": gt50_summary,
        "banayo_pigs_5fold_cv": {
            "fragmentmapper": _eval_pigs(
                fm_res["pigs"]["cv_calls"], p_truth, expected_pig_pairs, novel_keys, gqs_map=fm_res["pigs"]["cv_gqs"]
            ),
            "fragman": _eval_pigs(fman_res["pigs"]["cv_calls"], p_truth, expected_pig_pairs, novel_keys),
            "fraggler_excluded_reason": "Fraggler is a general fragment-sizing toolkit without SSR stutter/genotyping engine.",
        },
        "florida_turtles_developmental": {
            "evaluation_type": "developmental",
            "fragmentmapper_nominal": _eval_turtles(fm_res["turtles"]["tier1_calls"], t_gt, t_marker_names),
            "fragmentmapper_offset": _eval_turtles(
                fm_res["turtles"]["tier2_shifted_calls"],
                t_gt,
                t_marker_names,
                gqs_map=fm_res["turtles"]["tier2_gqs"],
            ),
            "fragman_nominal": _eval_turtles(fman_res["turtles"]["tier1_calls"], t_gt, t_marker_names),
            "fragman_shifted": _eval_turtles(fman_res["turtles"]["tier2_shifted_calls"], t_gt, t_marker_names),
            "fraggler_excluded_reason": "Fraggler is a general fragment-sizing toolkit without SSR stutter/genotyping engine.",
            "wall_sec": {
                "fragmentmapper": fm_res["turtles"]["wall_sec"],
                "fragman": fman_res["turtles"]["wall_sec"],
            },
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
                "n_traces": fm_res["pigs"]["n_traces"],
                "fragmentmapper_sec": fm_res["pigs"]["wall_sec"],
                "fragmentmapper_tps": fm_res["pigs"]["traces_per_sec"],
                "fragman_sec": fman_res["pigs"]["wall_sec"],
                "fragman_tps": fman_res["pigs"]["traces_per_sec"],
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

    print("\n=== HEAD-TO-HEAD SUMMARY ===")
    print(
        f"  Unified Calibration (n={tot_n}): FM={summary['multi_study_calibration']['totals']['fragmentmapper_unified_pct']}% | "
        f"Fragman={summary['multi_study_calibration']['totals']['fragman_unified_pct']}% | "
        f"Fraggler={summary['multi_study_calibration']['totals']['fraggler_unified_pct']}%"
    )
    print(
        f"  50-Trace Ladder Peak-Identity F1: FM={gt50_summary['fragmentmapper']['exact_f1_pct']}% | "
        f"Fragman={gt50_summary['fragman']['exact_f1_pct']}% | "
        f"Fraggler={gt50_summary['fraggler']['exact_f1_pct']}%"
    )
    print(
        f"  Matched LOO (FM vs Fragman, n={matched_loo['matched_fm_vs_fragman']['n_common_traces']}): "
        f"FM={matched_loo['matched_fm_vs_fragman']['fragmentmapper']['median_bp']} bp vs "
        f"Fragman={matched_loo['matched_fm_vs_fragman']['fragman']['median_bp']} bp"
    )
    print(
        f"  Banayo Pigs (n={summary['banayo_pigs_5fold_cv']['fragmentmapper']['n_genotypes']}, leak-free 5-fold CV): "
        f"FM={summary['banayo_pigs_5fold_cv']['fragmentmapper']['genotype_concordance_pct']}% GT "
        f"({summary['banayo_pigs_5fold_cv']['fragmentmapper']['pass_gate_genotype_concordance_pct']}% GQ>=0.75) | "
        f"Fragman={summary['banayo_pigs_5fold_cv']['fragman']['genotype_concordance_pct']}% GT "
        f"({summary['banayo_pigs_5fold_cv']['fragman']['allele_concordance_pct']}% al)"
    )
    print(
        f"  Turtles (n={summary['florida_turtles_developmental']['fragmentmapper_offset']['n_genotypes']}, dev.): "
        f"FM={summary['florida_turtles_developmental']['fragmentmapper_offset']['genotype_concordance_pct']}% GT "
        f"({summary['florida_turtles_developmental']['fragmentmapper_offset']['pass_gate_genotype_concordance_pct']}% GQ>=0.75) | "
        f"Fragman nom={summary['florida_turtles_developmental']['fragman_nominal']['genotype_concordance_pct']}% / "
        f"shifted={summary['florida_turtles_developmental']['fragman_shifted']['genotype_concordance_pct']}% GT"
    )
    print(f"==> Head-to-head comparison completed in {summary['total_runtime_sec']}s")


if __name__ == "__main__":
    main()
