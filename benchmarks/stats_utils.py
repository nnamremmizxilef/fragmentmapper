"""Shared statistical and grouped cross-validation utilities for FragmentMapper benchmarks.

Implements benchmarks/PROTOCOL.md (v0.4.0):
  - Global individual-grouped K-fold splits (reused identically across FragmentMapper & Fragman)
  - Whole-plate grouped splits for run-transfer sensitivity checks
  - Nonparametric cluster bootstrap 95% CIs resampling whole individuals (B=2000, seed=42)
  - Paired individual-cluster bootstrap 95% CI on concordance difference (Delta%)
  - Exact / continuity-corrected two-sided paired McNemar's test
  - Reproducible Git commit & PROTOCOL.md SHA-256 provenance capture
"""
from __future__ import annotations

import hashlib
import math
import subprocess
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Sequence, Tuple

import numpy as np
from scipy.stats import binomtest, chi2


def global_individual_folds(individuals: Iterable[str], k: int = 5, seed: int = 42) -> Dict[str, int]:
    """Deterministic global individual-to-fold map keeping all loci/panels of an individual together."""
    uniq = sorted({str(x) for x in individuals})
    rng = np.random.default_rng(seed)
    perm = list(rng.permutation(uniq))
    return {ind: int(i % k) for i, ind in enumerate(perm)}


def plate_grouped_folds(
    path_by_ind: Mapping[str, Path | str],
    k: int = 5,
    seed: int = 1,
) -> Tuple[Dict[str, int], int, Dict[str, int]]:
    """Assign whole capillary plates to folds, balancing individual count per fold.

    Returns ``(fold_of_ind, effective_k, plate_counts)``.
    """
    from fragmentmapper.core.abif import AbifFile

    plate_of: Dict[str, str] = {}
    plate_counts: Dict[str, int] = {}
    for ind, p in sorted(path_by_ind.items()):
        h = AbifFile(str(p)).header()
        pl = (h.container or h.run_name or "unknown").strip() or "unknown"
        plate_of[ind] = pl
        plate_counts[pl] = plate_counts.get(pl, 0) + 1

    plates = sorted(plate_counts.keys())
    if not plates:
        return {}, 0, {}
    rng = np.random.default_rng(seed)
    rng.shuffle(plates)
    # Sort descending by plate size (after deterministic tie-breaking shuffle) for greedy load balancing
    plates.sort(key=lambda pl: -plate_counts[pl])
    eff_k = min(int(k), len(plates))
    loads = [0] * eff_k
    fold_of_plate: Dict[str, int] = {}
    for pl in plates:
        f = int(np.argmin(loads))
        fold_of_plate[pl] = f
        loads[f] += plate_counts[pl]
    fold_of_ind = {ind: fold_of_plate[pl] for ind, pl in plate_of.items()}
    return fold_of_ind, eff_k, dict(sorted(plate_counts.items(), key=lambda kv: (-kv[1], kv[0])))


def cluster_bootstrap_ci(
    hits_and_totals_by_cluster: Mapping[str, Tuple[int, int]],
    *,
    n_boot: int = 2000,
    seed: int = 42,
) -> Tuple[float, float]:
    """95% nonparametric cluster bootstrap CI (%) resampling whole individuals with replacement."""
    items = [(int(h), int(n)) for h, n in hits_and_totals_by_cluster.values() if int(n) > 0]
    m = len(items)
    if m == 0:
        return (0.0, 0.0)
    hits_arr = np.array([x[0] for x in items], dtype=np.float64)
    tot_arr = np.array([x[1] for x in items], dtype=np.float64)
    if m == 1:
        val = round(100.0 * hits_arr[0] / tot_arr[0], 2)
        return (val, val)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, m, size=(n_boot, m))
    boot_pcts = 100.0 * hits_arr[idx].sum(axis=1) / np.maximum(tot_arr[idx].sum(axis=1), 1.0)
    lo, hi = np.percentile(boot_pcts, [2.5, 97.5])
    return (round(float(lo), 2), round(float(hi), 2))


def paired_cluster_bootstrap_diff_ci(
    cluster_hits_a: Mapping[str, Tuple[int, int]],
    cluster_hits_b: Mapping[str, Tuple[int, int]],
    *,
    n_boot: int = 2000,
    seed: int = 42,
) -> Tuple[float, float, float]:
    """Paired cluster-bootstrap 95% CI on concordance difference ``acc(A) - acc(B)`` in percentage points.

    Resamples the exact same individual IDs for both methods in each replicate.
    Returns ``(point_diff_pct, ci_lo_pct, ci_hi_pct)``.
    """
    keys = sorted(set(cluster_hits_a.keys()) & set(cluster_hits_b.keys()))
    if not keys:
        return (0.0, 0.0, 0.0)
    ha = np.array([cluster_hits_a[k][0] for k in keys], dtype=np.float64)
    na = np.array([cluster_hits_a[k][1] for k in keys], dtype=np.float64)
    hb = np.array([cluster_hits_b[k][0] for k in keys], dtype=np.float64)
    nb = np.array([cluster_hits_b[k][1] for k in keys], dtype=np.float64)
    point = 100.0 * (ha.sum() / max(na.sum(), 1.0) - hb.sum() / max(nb.sum(), 1.0))
    m = len(keys)
    if m == 1:
        v = round(float(point), 2)
        return (v, v, v)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, m, size=(n_boot, m))
    diff_boot = 100.0 * (
        ha[idx].sum(axis=1) / np.maximum(na[idx].sum(axis=1), 1.0)
        - hb[idx].sum(axis=1) / np.maximum(nb[idx].sum(axis=1), 1.0)
    )
    lo, hi = np.percentile(diff_boot, [2.5, 97.5])
    return (round(float(point), 2), round(float(lo), 2), round(float(hi), 2))


def mcnemar_test(hits_a: Sequence[int], hits_b: Sequence[int]) -> dict:
    """Two-sided paired McNemar test on matched binary outcomes (1=correct, 0=discordant)."""
    if len(hits_a) != len(hits_b) or len(hits_a) == 0:
        return {"n_pairs": 0, "only_a": 0, "only_b": 0, "diff_pct": 0.0, "p_value": 1.0, "method": "none"}
    a = np.asarray(hits_a, dtype=int)
    b = np.asarray(hits_b, dtype=int)
    only_a = int(np.sum((a == 1) & (b == 0)))
    only_b = int(np.sum((a == 0) & (b == 1)))
    n_disc = only_a + only_b
    diff_pct = round(100.0 * (float(np.mean(a)) - float(np.mean(b))), 2)
    if n_disc == 0:
        p_val = 1.0
        meth = "exact_binomial"
    elif n_disc < 25:
        p_val = float(binomtest(min(only_a, only_b), n_disc, 0.5, alternative="two-sided").pvalue)
        meth = "exact_binomial"
    else:
        stat = ((abs(only_a - only_b) - 1.0) ** 2) / float(n_disc)
        p_val = float(chi2.sf(stat, df=1))
        meth = "chi2_continuity_corrected"
    return {
        "n_pairs": int(len(a)),
        "only_a": only_a,
        "only_b": only_b,
        "diff_pct": diff_pct,
        "p_value": float(f"{p_val:.4e}") if p_val < 1e-4 else round(p_val, 5),
        "method": meth,
    }


def git_and_protocol_provenance(root: Path) -> dict:
    """Record current Git HEAD commit SHA, clean/dirty state, and PROTOCOL.md SHA-256."""
    commit = ""
    dirty = None
    try:
        commit = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=str(root), text=True, stderr=subprocess.DEVNULL
        ).strip()
        st = subprocess.check_output(
            ["git", "status", "--porcelain"], cwd=str(root), text=True, stderr=subprocess.DEVNULL
        ).strip()
        dirty = bool(st)
    except Exception:
        pass
    proto = root / "benchmarks" / "PROTOCOL.md"
    proto_sha = hashlib.sha256(proto.read_bytes()).hexdigest() if proto.exists() else ""
    return {
        "git_commit": commit,
        "git_dirty": dirty,
        "protocol_file": "benchmarks/PROTOCOL.md",
        "protocol_sha256": proto_sha,
    }
