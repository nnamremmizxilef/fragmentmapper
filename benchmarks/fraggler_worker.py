#!/usr/bin/env python3
"""Fair, reproducible head-to-head size-standard calibration worker for Fraggler (Python/PyPI).

Follows benchmarks/PROTOCOL.md (v0.4.0):
  - Evaluates Fraggler (Rosenbaum & Larsson, 2024) strictly within its intended scope:
    native size-standard ladder matching, B-spline sizing calibration, curve monotonicity,
    and interior LOO precision (excluded from diploid SSR genotyping).
  - Evaluates both Fraggler's documented default (min_size_standard_height=200) and a
    matched-RFU sensitivity sweep (50, 100, 200 RFU), plus native ROX500 on both turtle cohorts.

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
from pathlib import Path
from typing import Dict, List, Optional

os.environ.setdefault("MPLCONFIGDIR", "/tmp/mpl_bench")
warnings.filterwarnings("ignore")

import numpy as np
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


def _fit_fraggler_spline(scans: np.ndarray, sizes: np.ndarray):
    model = make_pipeline(
        SplineTransformer(degree=2, n_knots=3, extrapolation="continue"),
        LinearRegression(fit_intercept=True),
    )
    model.fit(scans.reshape(-1, 1), sizes)
    return model


def _is_fraggler_curve_monotonic(scans: np.ndarray, sizes: np.ndarray) -> bool:
    n = len(scans)
    if n < 6 or len(sizes) != n:
        return False
    if np.any(~np.isfinite(scans)) or np.any(~np.isfinite(sizes)):
        return False
    if np.any(np.diff(scans) <= 0) or np.any(np.diff(sizes) <= 0):
        return False
    try:
        model = _fit_fraggler_spline(scans, sizes)
        grid = np.linspace(float(scans[0]), float(scans[-1]), 200).reshape(-1, 1)
        pred = model.predict(grid)
        return bool(np.all(np.isfinite(pred)) and np.all(np.diff(pred) > 0))
    except Exception:
        return False


def _compute_fraggler_loo(scans: np.ndarray, sizes: np.ndarray) -> List[float]:
    """Compute interior leave-one-out |Δbp| using Fraggler's own quadratic B-spline regression model."""
    n = len(scans)
    if n < 6 or len(sizes) != n:
        return []
    if np.any(np.diff(scans) <= 0) or np.any(np.diff(sizes) <= 0):
        return []
    errs: List[float] = []
    for i in range(1, n - 1):
        x_tr = np.delete(scans, i)
        y_tr = np.delete(sizes, i)
        try:
            model = _fit_fraggler_spline(x_tr, y_tr)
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


def main() -> None:
    if len(sys.argv) < 3:
        sys.exit("Usage: fraggler_worker.py <manifest.json> <output.json>")
    manifest = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    out_path = Path(sys.argv[2])

    rfu_thresholds = [int(x) for x in manifest.get("rfu_sweep_thresholds", [50, 100, 200])]
    rfu_sweep_out: Dict[str, Dict[str, dict]] = {str(t): {} for t in rfu_thresholds}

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

        # Documented default min_h = 200 RFU
        t0 = time.perf_counter()
        n_pass = 0
        n_pass_unified = 0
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
                sc_arr = np.asarray(res.best_size_standard, dtype=float)
                mono = _is_fraggler_curve_monotonic(sc_arr, l_sz)
                errs = _compute_fraggler_loo(sc_arr, l_sz) if mono else []
                if errs:
                    med_e = float(np.median(errs))
                    st_loo.append(med_e)
                    all_loo.append(med_e)
                    loo_by_idx[str(idx_f)] = round(med_e, 5)
                    if mono and med_e <= 1.0:
                        n_pass_unified += 1
        dt = time.perf_counter() - t0

        rfu_sweep_out["200"][slug] = {
            "n_files": len(files),
            "n_pass_unified": n_pass_unified,
            "n_pass_native": n_pass,
        }

        # Matched-RFU sensitivity sweep (50, 100 RFU)
        for thr in rfu_thresholds:
            if thr == 200:
                continue
            nt_pass = 0
            nt_uni = 0
            for fp in files:
                res, _ = _fit_one_fraggler(fp, lkey, l_ch, min_h=thr, min_dist=20, explicit_channel=True)
                if res is not None:
                    nt_pass += 1
                    sc_arr = np.asarray(res.best_size_standard, dtype=float)
                    if _is_fraggler_curve_monotonic(sc_arr, l_sz):
                        errs = _compute_fraggler_loo(sc_arr, l_sz)
                        if errs and float(np.median(errs)) <= 1.0:
                            nt_uni += 1
            rfu_sweep_out[str(thr)][slug] = {
                "n_files": len(files),
                "n_pass_unified": nt_uni,
                "n_pass_native": nt_pass,
            }

        # Native ROX500 sensitivity check on Standard_500(-250)_Orange studies
        native_500_pass = None
        if st.get("std_name") == "Standard_500(-250)_Orange":
            n500 = 0
            for fp in files:
                r500, _ = _fit_one_fraggler(fp, "ROX500", l_ch, min_h=200, min_dist=20, explicit_channel=True)
                if r500 is not None:
                    n500 += 1
            native_500_pass = n500

        calib_out[slug] = {
            "n_files": len(files),
            "n_pass": n_pass,
            "n_pass_unified": n_pass_unified,
            "n_pass_native_rox500": native_500_pass,
            "n_auto_channel_ok": n_auto_ok,
            "loo_median_bp": round(float(np.median(st_loo)), 4) if st_loo else None,
            "loo_p95_bp": round(float(np.percentile(st_loo, 95)), 4) if st_loo else None,
            "loo_by_idx": loo_by_idx,
            "wall_sec": round(dt, 2),
            "traces_per_sec": round(len(files) / max(dt, 1e-6), 1),
        }
        print(
            f"  [Fraggler calib] {slug:28s} | n={len(files):3d} | unified@200={n_pass_unified:3d} "
            f"(@50={rfu_sweep_out['50'][slug]['n_pass_unified']:3d}, @100={rfu_sweep_out['100'][slug]['n_pass_unified']:3d}) | "
            f"LOO={calib_out[slug]['loo_median_bp']} bp | {calib_out[slug]['traces_per_sec']:5.1f}/s"
        )

    out_obj = {
        "tool": "Fraggler",
        "version": _fraggler_version(),
        "python_version": sys.version.split()[0],
        "scope_note": "Evaluated strictly on native size-standard calibration and sizing; excluded from diploid SSR genotyping.",
        "auto_channel_detection": {
            "n_total": auto_ch_total,
            "n_correct": auto_ch_correct,
            "pct_correct": round(100.0 * auto_ch_correct / max(auto_ch_total, 1), 1),
        },
        "calib_studies": calib_out,
        "calib_rfu_sweep": rfu_sweep_out,
        "calib_loo_overall": {
            "n_traces": len(all_loo),
            "median_bp": round(float(np.median(all_loo)), 4) if all_loo else None,
            "iqr_bp": round(float(np.percentile(all_loo, 75) - np.percentile(all_loo, 25)), 4) if all_loo else None,
            "p95_bp": round(float(np.percentile(all_loo, 95)), 4) if all_loo else None,
        },
    }
    out_path.write_text(json.dumps(out_obj, indent=2), encoding="utf-8")
    print(f"==> Wrote Fraggler results to: {out_path}")


if __name__ == "__main__":
    main()
