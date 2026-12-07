#!/usr/bin/env python3
"""Fair, reproducible head-to-head worker for Fraggler (Python/PyPI, Rosenbaum & Larsson, 2024).

Usage: .venv_bench/bin/python benchmarks/fraggler_worker.py <manifest.json> <output.json>
"""
from __future__ import annotations

import contextlib
import io
import json
import os
import sys
import time
import warnings
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_bench")
warnings.filterwarnings("ignore")

import numpy as np
from scipy import signal
from sklearn.linear_model import LinearRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import SplineTransformer

from fraggler import fraggler as fg


def _fraggler_version() -> str:
    try:
        from importlib.metadata import version

        return version("fraggler")
    except Exception:
        return "3.x"


def _robust_linear_fit(xs: List[float], ys: List[float]) -> Tuple[float, float]:
    xa = np.asarray(xs, dtype=float)
    ya = np.asarray(ys, dtype=float)
    if len(xa) == 0:
        return 1.0, 0.0
    if len(xa) == 1:
        return 1.0, float(ya[0] - xa[0])
    good = np.abs(ya - xa) <= 8.0
    if np.sum(good) >= 2:
        xa, ya = xa[good], ya[good]
    slopes = []
    for i in range(len(xa)):
        for j in range(i + 1, len(xa)):
            dx = xa[j] - xa[i]
            if abs(dx) >= 1.5:
                s = (ya[j] - ya[i]) / dx
                if 0.85 <= s <= 1.15:
                    slopes.append(s)
    slope = float(np.median(slopes)) if slopes else 1.0
    intercept = float(np.median(ya - slope * xa))
    return slope, intercept


def _compute_fraggler_loo(scans: np.ndarray, sizes: np.ndarray) -> List[float]:
    """Compute interior leave-one-out |Δbp| using Fraggler's own quadratic B-spline regression model."""
    n = len(scans)
    if n < 6 or len(sizes) != n:
        return []
    if np.any(np.diff(scans) <= 0):
        return []
    errs: List[float] = []
    for i in range(1, n - 1):
        x_tr = np.delete(scans, i).reshape(-1, 1)
        y_tr = np.delete(sizes, i)
        try:
            model = make_pipeline(
                SplineTransformer(degree=2, n_knots=3, extrapolation="continue"),
                LinearRegression(fit_intercept=True),
            )
            model.fit(x_tr, y_tr)
            pred = float(model.predict(np.array([[scans[i]]]))[0])
            if np.isfinite(pred):
                errs.append(min(abs(pred - float(sizes[i])), 50.0))
        except Exception:
            pass
    return errs


def _resolve_std_channel(fsa_dict: dict, ladder_ch_1based: int) -> Optional[str]:
    if ladder_ch_1based <= 4:
        key = f"DATA{ladder_ch_1based}"
        return key if key in fsa_dict else None
    for cand in ("DATA105", "DATA5"):
        if cand in fsa_dict:
            return cand
    return None


def _fit_one_fraggler(
    fp: str,
    ladder_key: str,
    ladder_ch_1based: int,
    min_h: int = 200,
    min_dist: int = 20,
    explicit_channel: bool = True,
):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf), contextlib.redirect_stderr(buf):
        try:
            fsa = fg.FsaFile(
                str(fp),
                ladder_key,
                sample_channel="DATA1",
                min_distance_between_peaks=min_dist,
                min_size_standard_height=min_h,
            )
        except Exception:
            return None, False
        true_ch = _resolve_std_channel(fsa.fsa, ladder_ch_1based)
        auto_ok = (fsa.size_standard_channel == true_ch) and (true_ch is not None)
        if explicit_channel and true_ch is not None:
            fsa.size_standard_channel = true_ch
            fsa.size_standard = np.array(fsa.fsa[true_ch])
        res = fg.fit_ladder(fsa)
        if res is None or not getattr(res, "fitted_to_model", False):
            return None, auto_ok
        return res, auto_ok


def _extract_top2_peaks(fsa, ch_1based: int, min_bp: float, max_bp: float, min_height: float) -> List[float]:
    """Extract up to 2 highest peaks (>=25% of tallest) in marker window from Fraggler's calibrated trace."""
    key = f"DATA{ch_1based}"
    if key not in fsa.fsa or fsa.ladder_model is None:
        return []
    y = np.asarray(fsa.fsa[key], dtype=float)
    y = np.maximum(0.0, y - float(np.percentile(y, 15)))
    x_scans = np.arange(len(y), dtype=float).reshape(-1, 1)
    bps = fsa.ladder_model.predict(x_scans)
    pks, props = signal.find_peaks(y, height=min_height, distance=5)
    if len(pks) == 0:
        return []
    pk_bp = bps[pks]
    pk_h = props["peak_heights"]
    inw = np.where(np.isfinite(pk_bp) & (pk_bp >= min_bp) & (pk_bp <= max_bp))[0]
    if len(inw) == 0:
        return []
    ord_i = inw[np.argsort(-pk_h[inw])]
    hmax = float(pk_h[ord_i[0]])
    chosen: List[float] = []
    for idx in ord_i:
        if float(pk_h[idx]) < 0.25 * hmax:
            break
        sz = float(pk_bp[idx])
        if not chosen or all(abs(sz - c) >= 1.5 for c in chosen):
            chosen.append(sz)
            if len(chosen) >= 2:
                break
    return sorted(chosen)


def _assign_bins(sizes: List[float], bins: List[float], bin_names: List[str], tol: float) -> List[str]:
    if not sizes or not bins:
        return []
    bin_arr = np.asarray(bins, dtype=float)
    out: List[str] = []
    for sz in sizes:
        j = int(np.argmin(np.abs(bin_arr - sz)))
        out.append(bin_names[j] if abs(float(bin_arr[j]) - sz) <= tol else "?")
    return out


def main() -> None:
    if len(sys.argv) < 3:
        sys.exit("Usage: fraggler_worker.py <manifest.json> <output.json>")
    manifest = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    out_path = Path(sys.argv[2])

    # 1. Multi-study calibration
    calib_out: Dict[str, dict] = {}
    all_loo: List[float] = []
    auto_ch_total = 0
    auto_ch_correct = 0

    for st in manifest.get("calib_studies", []):
        slug = st["slug"]
        files = st["files"]
        l_ch = int(st["ladder_channel"])
        l_sz = np.asarray(st["ladder_sizes"], dtype=float)
        lkey = f"BENCH_{slug}"
        fg.LADDERS[lkey] = {"sizes": l_sz}

        t0 = time.perf_counter()
        n_pass = 0
        n_auto_ok = 0
        st_loo: List[float] = []
        loo_by_idx: Dict[str, float] = {}
        for idx_f, fp in enumerate(files):
            res, auto_ok = _fit_one_fraggler(fp, lkey, l_ch, min_h=200, min_dist=20, explicit_channel=True)
            auto_ch_total += 1
            if auto_ok:
                auto_ch_correct += 1
                n_auto_ok += 1
            if res is not None:
                n_pass += 1
                errs = _compute_fraggler_loo(np.asarray(res.best_size_standard, dtype=float), l_sz)
                if errs:
                    med_e = float(np.median(errs))
                    st_loo.append(med_e)
                    all_loo.append(med_e)
                    loo_by_idx[str(idx_f)] = round(med_e, 5)
        dt = time.perf_counter() - t0
        calib_out[slug] = {
            "n_files": len(files),
            "n_pass": n_pass,
            "n_auto_channel_correct": n_auto_ok,
            "loo_median_bp": round(float(np.median(st_loo)), 4) if st_loo else None,
            "loo_p95_bp": round(float(np.percentile(st_loo, 95)), 4) if st_loo else None,
            "loo_by_idx": loo_by_idx,
            "wall_sec": round(dt, 2),
            "traces_per_sec": round(len(files) / max(dt, 1e-6), 1),
        }
        print(
            f"  [Fraggler calib] {slug:28s} | n={len(files):3d} | pass={n_pass:3d} "
            f"| auto_ch_ok={n_auto_ok:3d} | LOO={calib_out[slug]['loo_median_bp']} bp | {calib_out[slug]['traces_per_sec']:5.1f}/s"
        )

    # 2. Florida Turtles 2016 (37 x 7)
    turtles_out = None
    tj = manifest.get("turtles_job")
    if tj:
        l_sz = np.asarray(tj["ladder_sizes"], dtype=float)
        fg.LADDERS["BENCH_TURTLES"] = {"sizes": l_sz}
        t0 = time.perf_counter()
        tier1_calls: Dict[str, Dict[str, List[str]]] = {}
        n_ok = 0
        for sid, fp in zip(tj["sample_ids"], tj["files"]):
            res, _ = _fit_one_fraggler(fp, "BENCH_TURTLES", 5, min_h=200, min_dist=20, explicit_channel=True)
            tier1_calls[sid] = {}
            if res is None:
                for mk in tj["markers"]:
                    tier1_calls[sid][mk["name"]] = []
                continue
            n_ok += 1
            for mk in tj["markers"]:
                pks = _extract_top2_peaks(res, int(mk["channel"]), float(mk["min_bp"]), float(mk["max_bp"]), 150.0)
                tier1_calls[sid][mk["name"]] = _assign_bins(
                    pks, [float(x) for x in mk["bins"]], [str(x) for x in mk["bin_names"]], tol=1.0
                )
        dt = time.perf_counter() - t0
        turtles_out = {
            "n_samples": len(tj["sample_ids"]),
            "n_calibrated": n_ok,
            "wall_sec": round(dt, 2),
            "tier1_calls": tier1_calls,
        }
        print(f"  [Fraggler turtles] calibrated={n_ok}/{len(tj['sample_ids'])} in {dt:.2f}s")

    # 3. Banayo Pigs Self-Calibrated 5-Fold CV (all 196 pigs)
    pigs_out = None
    pj = manifest.get("pigs_job")
    if pj:
        l_sz = np.asarray(pj["ladder_sizes"], dtype=float)
        truth_map = pj["truth"]
        fg.LADDERS["BENCH_PIGS"] = {"sizes": l_sz}
        t0 = time.perf_counter()
        n_traces = 0
        n_cal_ok = 0
        cv_calls: Dict[str, List[str]] = {}

        for grp in pj["panel_groups"]:
            # Extract Fraggler's own calibrated peaks once per trace
            peaks_by_pig: Dict[str, Dict[str, List[float]]] = {}
            fold_of: Dict[str, int] = {}
            for fp, pid, fk in zip(grp["files"], grp["pig_ids"], grp["folds"]):
                n_traces += 1
                fold_of[pid] = int(fk)
                res, _ = _fit_one_fraggler(fp, "BENCH_PIGS", 4, min_h=200, min_dist=20, explicit_channel=True)
                peaks_by_pig[pid] = {}
                if res is None:
                    for mk in grp["markers_meta"]:
                        peaks_by_pig[pid][mk["name"]] = []
                    continue
                n_cal_ok += 1
                for mk in grp["markers_meta"]:
                    peaks_by_pig[pid][mk["name"]] = _extract_top2_peaks(
                        res, int(mk["channel"]), float(mk["min_bp"]), float(mk["max_bp"]), 120.0
                    )

            # Strict 5-fold CV: Fraggler builds its OWN training-fold empirical kit bins, scores held-out fold blindly
            for fk in range(5):
                train_pigs = [pid for pid, pf in fold_of.items() if pf != fk]
                test_pigs = [pid for pid, pf in fold_of.items() if pf == fk]
                for mk in grp["markers_meta"]:
                    mname = mk["name"]
                    als_int = [int(a) for a in mk["alleles"]]
                    obs_by_al: Dict[int, List[float]] = defaultdict(list)
                    for pid in train_pigs:
                        tp_raw = truth_map.get(pid, {}).get(mname)
                        if not tp_raw:
                            continue
                        t_a, t_b = sorted([int(tp_raw[0]), int(tp_raw[1])])
                        csz = peaks_by_pig[pid].get(mname, [])
                        if t_a == t_b and len(csz) == 1:
                            obs_by_al[t_a].append(csz[0])
                        elif t_a != t_b and len(csz) == 2:
                            obs_by_al[t_a].append(csz[0])
                            obs_by_al[t_b].append(csz[1])
                    xs, ys, med_map = [], [], {}
                    for ai, vals in obs_by_al.items():
                        if vals:
                            mv = float(np.median(vals))
                            if abs(mv - ai) <= 7.0:
                                med_map[ai] = mv
                                xs.append(float(ai))
                                ys.append(mv)
                    slope, intercept = _robust_linear_fit(xs, ys)
                    bins = [med_map[a] if a in med_map else float(intercept + slope * a) for a in als_int]
                    bin_names = [str(a) for a in als_int]
                    for pid in test_pigs:
                        cv_calls[f"{pid}||{mname}"] = _assign_bins(
                            peaks_by_pig[pid].get(mname, []), bins, bin_names, tol=0.65
                        )

        dt = time.perf_counter() - t0
        pigs_out = {
            "n_traces": n_traces,
            "n_calibrated": n_cal_ok,
            "wall_sec": round(dt, 2),
            "traces_per_sec": round(n_traces / max(dt, 1e-6), 1),
            "cv_calls": cv_calls,
        }
        print(
            f"  [Fraggler pigs] calibrated={n_cal_ok}/{n_traces} in {dt:.2f}s "
            f"({pigs_out['traces_per_sec']} traces/s)"
        )

    out_obj = {
        "tool": "Fraggler",
        "version": _fraggler_version(),
        "python_version": sys.version.split()[0],
        "auto_channel_detection": {
            "n_tested": auto_ch_total,
            "n_correct": auto_ch_correct,
            "pct_correct": round(100.0 * auto_ch_correct / max(auto_ch_total, 1), 2),
        },
        "calib_studies": calib_out,
        "calib_loo_overall": {
            "n_traces": len(all_loo),
            "median_bp": round(float(np.median(all_loo)), 4) if all_loo else None,
            "iqr_bp": round(float(np.percentile(all_loo, 75) - np.percentile(all_loo, 25)), 4) if all_loo else None,
            "p95_bp": round(float(np.percentile(all_loo, 95)), 4) if all_loo else None,
        },
        "turtles": turtles_out,
        "pigs": pigs_out,
    }
    out_path.write_text(json.dumps(out_obj, indent=2), encoding="utf-8")
    print(f"==> Wrote Fraggler results to: {out_path}")


if __name__ == "__main__":
    main()
