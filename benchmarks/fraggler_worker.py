#!/usr/bin/env python3
"""Fair, reproducible head-to-head size-standard calibration worker for Fraggler (Python/PyPI).

Evaluates Fraggler (Rosenbaum & Larsson, 2024) strictly within its intended scope:
native size-standard ladder matching, B-spline sizing calibration, interior LOO precision,
and independent 50-trace ladder peak-identity accuracy. Fraggler is intentionally NOT
evaluated on diploid microsatellite genotyping (it has no built-in SSR stutter/genotyping engine).

On the two Florida Loggerhead Turtle datasets (Standard_500(-250)_Orange), Fraggler is ALSO
evaluated with its own native ROX500 ladder (14 fragments [75..500] including 250 nt) so
Fraggler is never handicapped by omitting the 250 nt peak.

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


def _compute_fraggler_loo(scans: np.ndarray, sizes: np.ndarray) -> List[float]:
    """Compute interior leave-one-out |Δbp| using Fraggler's own quadratic B-spline regression model."""
    n = len(scans)
    if n < 6 or len(sizes) != n:
        return []
    if np.any(np.diff(scans) <= 0) or np.any(np.diff(sizes) <= 0):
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


def main() -> None:
    if len(sys.argv) < 3:
        sys.exit("Usage: fraggler_worker.py <manifest.json> <output.json>")
    manifest = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
    out_path = Path(sys.argv[2])

    # 1. Multi-study calibration (native sizing only)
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
                errs = _compute_fraggler_loo(sc_arr, l_sz)
                if errs:
                    med_e = float(np.median(errs))
                    st_loo.append(med_e)
                    all_loo.append(med_e)
                    loo_by_idx[str(idx_f)] = round(med_e, 5)
                    if med_e <= 1.0:
                        n_pass_unified += 1
        dt = time.perf_counter() - t0

        # Sensitivity check: on Standard_500(-250)_Orange studies, also test Fraggler's native ROX500 (incl. 250 nt)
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
            "n_auto_channel_correct": n_auto_ok,
            "loo_median_bp": round(float(np.median(st_loo)), 4) if st_loo else None,
            "loo_p95_bp": round(float(np.percentile(st_loo, 95)), 4) if st_loo else None,
            "loo_by_idx": loo_by_idx,
            "wall_sec": round(dt, 2),
            "traces_per_sec": round(len(files) / max(dt, 1e-6), 1),
        }
        extra = f" | native_ROX500={native_500_pass:3d}" if native_500_pass is not None else ""
        print(
            f"  [Fraggler calib] {slug:28s} | n={len(files):3d} | pass={n_pass:3d} | unified={n_pass_unified:3d}"
            f"{extra} | auto_ch_ok={n_auto_ok:3d} | LOO={calib_out[slug]['loo_median_bp']} bp | {calib_out[slug]['traces_per_sec']:5.1f}/s"
        )

    # 2. Independent 50-trace ground-truth ladder identity check
    gt50_out: Dict[str, dict] = {}
    for grp in manifest.get("gt50_groups", []):
        l_ch = int(grp["ladder_channel"])
        l_sz = np.asarray(grp["ladder_sizes"], dtype=float)
        lkey = f"GT50_{grp['study']}"
        fg.LADDERS[lkey] = {"sizes": l_sz}
        for tid, fp in zip(grp["ids"], grp["files"]):
            res, _ = _fit_one_fraggler(fp, lkey, l_ch, min_h=200, min_dist=20, explicit_channel=True)
            if res is not None and getattr(res, "best_size_standard", None) is not None:
                sc = [float(x) for x in res.best_size_standard]
                gt50_out[tid] = {"scans": sc, "sizes": [float(s) for s in l_sz[: len(sc)]]}
            else:
                gt50_out[tid] = {"scans": [], "sizes": []}

    out_obj = {
        "tool": "Fraggler",
        "version": _fraggler_version(),
        "python_version": sys.version.split()[0],
        "scope": "Native size-standard calibration and sizing only (excluded from SSR genotyping)",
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
        "gt50_ladders": gt50_out,
    }
    out_path.write_text(json.dumps(out_obj, indent=2), encoding="utf-8")
    print(f"==> Wrote Fraggler sizing-only results to: {out_path}")


if __name__ == "__main__":
    main()
