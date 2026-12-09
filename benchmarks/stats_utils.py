"""Shared statistical and grouped cross-validation utilities for FragmentMapper benchmarks.

Implements benchmarks/PROTOCOL.md (v0.4.0):
  - Global individual-grouped K-fold splits (reused identically across FragmentMapper & Fragman)
  - Whole-plate grouped splits for run-transfer sensitivity checks
  - Nonparametric cluster bootstrap 95% CIs resampling whole individuals (B=2000, seed=42)
  - Paired individual-cluster bootstrap 95% CI on concordance difference (Delta%)
  - Two-sided paired whole-individual sign-flip permutation test (cluster-valid)
  - Reproducible Git commit & PROTOCOL.md SHA-256 provenance capture
"""
from __future__ import annotations

import hashlib
import math
import subprocess
from pathlib import Path
from typing import Dict, Iterable, List, Mapping, Sequence, Tuple

import numpy as np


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


def paired_cluster_permutation_test(
    cluster_hits_a: Mapping[str, Tuple[int, int]],
    cluster_hits_b: Mapping[str, Tuple[int, int]],
    *,
    n_perm: int = 10000,
    seed: int = 42,
) -> dict:
    """Two-sided cluster-valid paired permutation test flipping method labels at the whole-individual level.

    Each individual ``i`` contributes ``(hits_a_i, n_i)`` and ``(hits_b_i, n_i)``. Under the null
    hypothesis of exchangeability between methods A and B, flipping the sign of ``hits_a_i - hits_b_i``
    independently for each whole individual preserves arbitrary cross-locus correlation within every
    individual. Returns paired cluster counts, point difference (%), and finite-sample permutation p-value.
    """
    keys = sorted(set(cluster_hits_a.keys()) & set(cluster_hits_b.keys()))
    if not keys:
        return {
            "n_clusters": 0,
            "n_pairs": 0,
            "clusters_a_better": 0,
            "clusters_b_better": 0,
            "clusters_tied": 0,
            "diff_pct": 0.0,
            "p_value": 1.0,
            "method": "paired_individual_sign_flip_permutation",
        }
    ha = np.array([cluster_hits_a[k][0] for k in keys], dtype=np.float64)
    na = np.array([cluster_hits_a[k][1] for k in keys], dtype=np.float64)
    hb = np.array([cluster_hits_b[k][0] for k in keys], dtype=np.float64)
    nb = np.array([cluster_hits_b[k][1] for k in keys], dtype=np.float64)
    diffs = ha - hb
    tot_n = float(np.maximum(na.sum(), nb.sum()))
    obs = float(np.abs(diffs.sum()))
    diff_pct = round(100.0 * (ha.sum() / max(na.sum(), 1.0) - hb.sum() / max(nb.sum(), 1.0)), 2)

    a_better = int(np.sum(diffs > 0))
    b_better = int(np.sum(diffs < 0))
    tied = int(np.sum(diffs == 0))

    if obs == 0.0:
        p_val = 1.0
    else:
        rng = np.random.default_rng(seed)
        signs = rng.choice(np.array([-1.0, 1.0]), size=(n_perm, len(keys)))
        perm_stats = np.abs(signs @ diffs)
        exceed = int(np.sum(perm_stats >= obs - 1e-12))
        p_val = float((exceed + 1) / (n_perm + 1))

    return {
        "n_clusters": int(len(keys)),
        "n_pairs": int(tot_n),
        "clusters_a_better": a_better,
        "clusters_b_better": b_better,
        "clusters_tied": tied,
        "diff_pct": diff_pct,
        "p_value": round(p_val, 5) if p_val >= 1e-4 else float(f"{p_val:.4e}"),
        "n_permutations": int(n_perm),
        "method": "paired_individual_sign_flip_permutation",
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
