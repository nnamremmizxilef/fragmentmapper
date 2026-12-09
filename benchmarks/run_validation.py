#!/usr/bin/env python3
"""Reproducible external validation & performance benchmarking suite for FragmentMapper v0.4.0.

Follows benchmarks/PROTOCOL.md (frozen prior to execution; Git commit & protocol SHA-256
logged in validation_summary.json). Evaluates FragmentMapper across 4,782 publicly archived
.fsa traces from 6 datasets (5 independent research groups), plus 8 encrypted ABIF v3.00 .hid
robustness checks, verified via benchmarks/dataset_manifest.sha256.
"""
from __future__ import annotations

import copy
import csv
import json
import math
import os
import re
try:
    import resource
except ImportError:  # Windows has no POSIX resource module
    resource = None  # type: ignore[assignment]
import sys
import tempfile
import time
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from benchmarks.stats_utils import (
    cluster_bootstrap_ci,
    git_and_protocol_provenance,
    global_individual_folds,
    paired_cluster_bootstrap_diff_ci,
    paired_cluster_permutation_test,
    plate_grouped_folds,
)
from fragmentmapper import __version__
from fragmentmapper.core.abif import ABIFError, AbifFile
from fragmentmapper.core.analysis import (
    AnalysisMethod,
    SampleAnalysis,
    analyse_traces,
    apply_project_1bp_rescue,
    call_marker,
    estimate_marker_offset,
)
from fragmentmapper.core.archive import Archive
from fragmentmapper.core.panels import Bin, Marker, Panel
from fragmentmapper.core.peaks import find_trace_peaks, preprocess
from fragmentmapper.core.sizing import (
    BUILTIN_SIZE_STANDARDS,
    SIZING_METHODS,
    Calibrator,
    size_sample,
)

DATA_ROOT = ROOT / "validation_data"
RESULTS_DIR = ROOT / "benchmarks" / "results"
FIG_PATH = ROOT / "docs" / "images" / "09_validation_benchmarks.png"


# ------------------------------------------------------------------ helpers
def _iter_traces(folder: Path, ext: str = ".fsa") -> List[Path]:
    ext_l = ext.lower()
    return sorted(
        p
        for p in folder.rglob("*")
        if p.is_file()
        and p.suffix.lower() == ext_l
        and "__MACOSX" not in p.parts
        and not p.name.startswith("._")
    )


def _read_xlsx_sheet(xlsx_path: Path, sheet_index: int = 1) -> List[List[str]]:
    """Minimal stdlib XLSX reader (no external openpyxl dependency required)."""
    with zipfile.ZipFile(xlsx_path) as zf:
        sst: List[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in root.iter():
                if si.tag.endswith("}si"):
                    sst.append("".join(t.text or "" for t in si.iter() if t.tag.endswith("}t")))
        sheet_xml = f"xl/worksheets/sheet{sheet_index}.xml"
        sroot = ET.fromstring(zf.read(sheet_xml))
        rows: List[List[str]] = []
        for r in sroot.iter():
            if not r.tag.endswith("}row"):
                continue
            vals: List[str] = []
            for c in r:
                if not c.tag.endswith("}c"):
                    continue
                t = c.attrib.get("t")
                v = next((ch.text for ch in c if ch.tag.endswith("}v")), "")
                if t == "s" and v:
                    vals.append(sst[int(v)])
                else:
                    vals.append(v or "")
            rows.append(vals)
        return rows


def _peak_rss_mb() -> float:
    if resource is None:
        return 0.0
    ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return float(ru) / (1024 * 1024) if sys.platform == "darwin" else float(ru) / 1024.0


def _pct(num: int, den: int) -> float:
    return round(100.0 * num / den, 2) if den > 0 else 0.0


def _wilson_ci(k: int, n: int, z: float = 1.959963984540054) -> Tuple[float, float]:
    """95% Wilson score confidence interval for a binomial proportion (returned in %)."""
    if n <= 0:
        return (0.0, 0.0)
    p = k / n
    z2 = z * z
    denom = 1.0 + z2 / n
    center = (p + z2 / (2.0 * n)) / denom
    half = (z / denom) * math.sqrt((p * (1.0 - p) + z2 / (4.0 * n)) / n)
    lo = max(0.0, center - half) * 100.0
    hi = min(1.0, center + half) * 100.0
    return (round(lo, 2), round(hi, 2))


def _diploid_match(called: Sequence[str], truth: Tuple[str, str]) -> Tuple[bool, int, int, bool]:
    """Compare called diploid genotype against published (a1, a2).

    Off-bin calls ('?') are NEVER dropped or duplicated into a homozygote (so e.g.
    ['120', '?'] vs ('120', '120') is strictly incomplete/discordant: exact=False,
    hits=1, n_called=2, has_offbin=True).

    Returns (exact_genotype_match, matched_alleles_0_to_2, called_allele_count, has_offbin).
    """
    t_pair = sorted([str(truth[0]).strip(), str(truth[1]).strip()])
    raw = [str(a).strip() for a in called if str(a).strip()]
    if not raw:
        return False, 0, 0, False

    has_offbin = any(a == "?" for a in raw)
    if len(raw) == 1:
        if raw[0] == "?":
            return False, 0, 1, True
        c_pair = [raw[0], raw[0]]
    else:
        c_pair = sorted(raw[:2])

    exact = (not has_offbin) and (c_pair == t_pair)

    rem = list(t_pair)
    hits = 0
    for a in c_pair:
        if a != "?" and a in rem:
            hits += 1
            rem.remove(a)
    return exact, hits, len(raw), has_offbin


def _classify_discordance(
    called_objs,
    flags: Sequence[str],
    truth: Tuple[str, str],
) -> str:
    """Categorize why an automated diploid call disagreed with the published genotype."""
    t_pair = sorted([str(truth[0]), str(truth[1])])
    t_nums = sorted([float(truth[0]), float(truth[1])])
    c_names = [a.allele for a in called_objs]
    if not c_names:
        return "No-Call / Low Signal (NC/LH)"
    if "?" in c_names or "OB" in flags:
        return "Off-Bin / Residual Mobility Shift (OB)"
    if "SP" in flags or "PU" in flags:
        return "Saturation / Spectral Pull-Up (SP/PU)"
    c_pair = [c_names[0], c_names[0]] if len(c_names) == 1 else sorted(c_names[:2])
    c_nums = []
    for x in c_pair:
        try:
            c_nums.append(float(x))
        except ValueError:
            return "Other / Ambiguous Bin"
    c_nums.sort()
    if all(abs(c - t) <= 1.01 for c, t in zip(c_nums, t_nums)) and any(abs(c - t) > 0.01 for c, t in zip(c_nums, t_nums)):
        return "1-bp Shift / Plus-A Adenylation"
    t_hom = t_pair[0] == t_pair[1]
    c_hom = c_pair[0] == c_pair[1]
    if t_hom and not c_hom:
        return "Extra Allele / Stutter Called as Het"
    if not t_hom and c_hom:
        if c_pair[0] in t_pair:
            return "Allelic Dropout / Stutter-Suppressed Het"
        return "Homozygote Shift / Other"
    if any(abs(c - t) == 2.0 for c, t in zip(c_nums, t_nums)):
        return "1-Repeat (2 bp) Stutter / Calibration Shift"
    return "Other Peak / Multi-Peak Ambiguity"


# ------------------------------------------------ Pillar 1 & 2: Calibration + LOO
def benchmark_calibration_and_loo() -> dict:
    """Run parsing, EPT coverage, auto-calibration, and LOO precision across all 4,782 .fsa traces."""
    print("\n=== Pillar 1 & 2: Multi-Dataset ABIF Parsing, Auto-Calibration & LOO Precision ===")
    study_specs = [
        {
            "slug": "banayo2023_pigs",
            "label": "Banayo et al. (2023) — Philippine Pigs (20 SSRs)",
            "doi": "10.5061/dryad.b8gtht7gg",
            "folder": DATA_ROOT / "banayo2023_pigs" / "extracted",
            "std_channel": 3,
            "std_name": "Standard_400HD_Red",
            "assay": "Diploid SSR (4-dye)",
        },
        {
            "slug": "florida_turtles_2013_2015",
            "label": "Lasala et al. (2018) — Loggerhead Turtles 2013–2015",
            "doi": "10.5061/dryad.q2kf0",
            "folder": DATA_ROOT / "florida_turtles_2013_2015" / "extracted",
            "std_channel": 4,
            "std_name": "Standard_500(-250)_Orange",
            "assay": "Diploid SSR (5-dye)",
        },
        {
            "slug": "florida_turtles_2016_repeats",
            "label": "Lasala et al. (2020) — Loggerhead Turtles 2016 Repeats",
            "doi": "10.5061/dryad.t38b3k2",
            "folder": DATA_ROOT / "florida_turtles_2016_repeats" / "extracted",
            "std_channel": 4,
            "std_name": "Standard_500(-250)_Orange",
            "assay": "Diploid SSR + Repeats (5-dye)",
        },
        {
            "slug": "plukenetia_aflp",
            "label": "Vašek et al. (2017) — Plukenetia volubilis AFLP",
            "doi": "10.5061/dryad.j702j",
            "folder": DATA_ROOT / "plukenetia_aflp" / "extracted",
            "std_channel": 4,
            "std_name": "Standard_600_Orange",
            "assay": "Dominant AFLP (5-dye, Model 310)",
        },
        {
            "slug": "poelchau2012_trees_aflp",
            "label": "Poelchau & Hamrick (2012) — B. simaruba AFLP",
            "doi": "10.5061/dryad.jr421",
            "folder": DATA_ROOT / "poelchau2012_trees_aflp" / "extracted",
            "std_channel": 3,
            "std_name": "Standard_500_23frag_Red",
            "assay": "Dominant AFLP (4-dye)",
        },
        {
            "slug": "kuesters2025_pooledpeaks",
            "label": "Kuesters et al. (2025) — pooledpeaks Schistosoma",
            "doi": "10.21105/joss.07853",
            "folder": DATA_ROOT / "kuesters2025_pooledpeaks",
            "std_channel": 4,
            "std_name": "Standard_600_Orange",
            "assay": "Pooled Multi-Allele SSR (5-dye)",
        },
    ]

    study_results = []
    loo_by_method: Dict[str, List[float]] = {m: [] for m in SIZING_METHODS}
    loo_by_std: Dict[str, Dict[str, List[float]]] = defaultdict(lambda: {m: [] for m in SIZING_METHODS})
    total_files = 0
    total_parsed = 0
    total_ept = 0
    total_pass75 = 0
    total_pass90 = 0
    total_pass_unified = 0
    total_time = 0.0

    mtrx_ablation = {"n_tested": 0, "pass_without_mtrx": 0, "pass_with_mtrx": 0}

    for spec in study_specs:
        files = _iter_traces(spec["folder"], ".fsa")
        std_sizes = BUILTIN_SIZE_STANDARDS[spec["std_name"]]
        t0 = time.perf_counter()
        parsed = 0
        ept_cnt = 0
        models = Counter()
        n_dyes_set = Counter()
        sqs: List[float] = []
        n_matched: List[int] = []
        n_pass_unified = 0
        study_loo: Dict[str, List[float]] = {m: [] for m in SIZING_METHODS}

        for idx, fpath in enumerate(files):
            try:
                af = AbifFile(str(fpath))
                h = af.header()
                tr = af.traces()
                parsed += 1
                mod_raw = h.model.strip() or "unknown"
                mod_lbl = "SeqStudio (3200)" if mod_raw == "3200" else mod_raw
                models[mod_lbl] += 1
                n_dyes_set[h.n_dyes] += 1
                if af.ept_telemetry():
                    ept_cnt += 1
            except Exception:
                continue

            sr = size_sample(tr, spec["std_channel"], std_sizes)
            sqs.append(float(sr.sq))
            n_matched.append(len(sr.ladder_sizes))

            if spec["slug"] == "plukenetia_aflp" and idx < 100:
                mtrx_ablation["n_tested"] += 1
                if sr.ok and sr.sq >= 0.75:
                    mtrx_ablation["pass_with_mtrx"] += 1
                tr_raw = af.traces(apply_matrix=False)
                sr_raw = size_sample(tr_raw, spec["std_channel"], std_sizes)
                if sr_raw.ok and sr_raw.sq >= 0.75:
                    mtrx_ablation["pass_without_mtrx"] += 1

            # Leave-one-out cross-validation of interior ladder fragments
            if sr.ok and sr.monotonic and len(sr.ladder_scans) >= 6:
                xs = sr.ladder_scans
                ys = sr.ladder_sizes
                ls_med = None
                for m_name in SIZING_METHODS:
                    errs = []
                    for i in range(1, len(xs) - 1):
                        xi = np.delete(xs, i)
                        yi = np.delete(ys, i)
                        try:
                            pred = float(Calibrator(xi, yi, m_name).size([xs[i]])[0])
                            if math.isfinite(pred):
                                errs.append(abs(pred - float(ys[i])))
                        except Exception:
                            pass
                    if errs:
                        med_e = float(np.median(errs))
                        if m_name == "local_southern":
                            ls_med = med_e
                        if sr.sq >= 0.75:
                            study_loo[m_name].append(med_e)
                            loo_by_method[m_name].append(med_e)
                            loo_by_std[spec["std_name"]][m_name].append(med_e)
                if ls_med is not None and ls_med <= 1.0:
                    n_pass_unified += 1

        dt = time.perf_counter() - t0
        p75 = sum(1 for x in sqs if x >= 0.75)
        p90 = sum(1 for x in sqs if x >= 0.90)
        total_files += len(files)
        total_parsed += parsed
        total_ept += ept_cnt
        total_pass75 += p75
        total_pass90 += p90
        total_pass_unified += n_pass_unified
        total_time += dt

        rec = {
            "slug": spec["slug"],
            "label": spec["label"],
            "doi": spec["doi"],
            "assay": spec["assay"],
            "models": dict(models),
            "n_dyes": dict(n_dyes_set),
            "size_standard": spec["std_name"],
            "std_fragments": len(std_sizes),
            "n_files": len(files),
            "n_parsed": parsed,
            "parse_pct": _pct(parsed, len(files)),
            "n_ept": ept_cnt,
            "ept_pct": _pct(ept_cnt, len(files)),
            "n_pass_sq75": p75,
            "pass_sq75_pct": _pct(p75, len(files)),
            "pass_sq75_ci95": list(_wilson_ci(p75, len(files))),
            "n_pass_sq90": p90,
            "pass_sq90_pct": _pct(p90, len(files)),
            "n_pass_unified": n_pass_unified,
            "pass_unified_pct": _pct(n_pass_unified, len(files)),
            "median_sq": round(float(np.median(sqs)), 4) if sqs else 0.0,
            "median_matched": round(float(np.median(n_matched)), 1) if n_matched else 0.0,
            "wall_sec": round(dt, 2),
            "traces_per_sec": round(len(files) / max(dt, 1e-6), 1),
            "loo_local_southern_median_bp": round(float(np.median(study_loo["local_southern"])), 4)
            if study_loo["local_southern"]
            else None,
            "loo_local_southern_p95_bp": round(float(np.percentile(study_loo["local_southern"], 95)), 4)
            if study_loo["local_southern"]
            else None,
        }
        study_results.append(rec)
        print(
            f"  {spec['slug']:28s} | n={len(files):4d} | SQ>=0.75={p75:4d} ({rec['pass_sq75_pct']:5.1f}%) | "
            f"unified={n_pass_unified:4d} ({rec['pass_unified_pct']:5.1f}%) | "
            f"med_SQ={rec['median_sq']:.3f} | LOO_LS={rec['loo_local_southern_median_bp']:.3f} bp | {rec['traces_per_sec']:5.1f}/s"
        )

    # Encrypted v3.00 .hid robustness check (NCBI OSIRIS)
    hid_files = _iter_traces(DATA_ROOT / "ncbi_osiris_hid", ".hid")
    hid_clean_reject = 0
    for hf in hid_files:
        af = AbifFile(str(hf))
        h = af.header()
        assert isinstance(h.model, str) and all(isinstance(d, str) for d in h.dye_names)
        assert h.data_kind == "encrypted"
        try:
            af.traces()
        except ABIFError as exc:
            if "encrypted" in str(exc).lower():
                hid_clean_reject += 1

    loo_summary = {}
    for m_name in SIZING_METHODS:
        arr = np.asarray(loo_by_method[m_name], dtype=float)
        loo_summary[m_name] = {
            "n_traces": int(len(arr)),
            "median_bp": round(float(np.median(arr)), 4),
            "iqr_bp": round(float(np.percentile(arr, 75) - np.percentile(arr, 25)), 4),
            "p95_bp": round(float(np.percentile(arr, 95)), 4),
            "mean_bp": round(float(np.mean(arr)), 4),
        }
        print(
            f"  LOO [{m_name:14s}] (n={len(arr):4d}): median={loo_summary[m_name]['median_bp']:.4f} bp, "
            f"IQR={loo_summary[m_name]['iqr_bp']:.4f} bp, P95={loo_summary[m_name]['p95_bp']:.4f} bp"
        )

    loo_by_std_summary = {}
    for sname, mdict in loo_by_std.items():
        loo_by_std_summary[sname] = {
            m_name: {
                "n_traces": len(vals),
                "median_bp": round(float(np.median(vals)), 4),
                "p95_bp": round(float(np.percentile(vals, 95)), 4),
            }
            for m_name, vals in mdict.items()
            if vals
        }

    return {
        "studies": study_results,
        "totals": {
            "n_datasets_fsa": len(study_results),
            "n_research_groups": 5,
            "n_files": total_files,
            "n_parsed": total_parsed,
            "parse_pct": _pct(total_parsed, total_files),
            "n_ept": total_ept,
            "ept_pct": _pct(total_ept, total_files),
            "n_pass_sq75": total_pass75,
            "pass_sq75_pct": _pct(total_pass75, total_files),
            "pass_sq75_ci95": list(_wilson_ci(total_pass75, total_files)),
            "n_pass_sq90": total_pass90,
            "pass_sq90_pct": _pct(total_pass90, total_files),
            "n_pass_unified": total_pass_unified,
            "pass_unified_pct": _pct(total_pass_unified, total_files),
            "total_wall_sec": round(total_time, 2),
            "overall_traces_per_sec": round(total_files / max(total_time, 1e-6), 1),
        },
        "abi310_mtrx_ablation": {
            **mtrx_ablation,
            "pass_without_mtrx_pct": _pct(mtrx_ablation["pass_without_mtrx"], mtrx_ablation["n_tested"]),
            "pass_with_mtrx_pct": _pct(mtrx_ablation["pass_with_mtrx"], mtrx_ablation["n_tested"]),
        },
        "encrypted_hid_check": {
            "source": "NCBI OSIRIS public-domain 6-dye v3.00 .hid suite (github.com/ncbi/osiris@362c0ec)",
            "n_files": len(hid_files),
            "n_cleanly_detected_and_rejected": hid_clean_reject,
        },
        "loo_algorithms_overall": loo_summary,
        "loo_by_size_standard": loo_by_std_summary,
    }


def _robust_linear_fit(xs: Sequence[float], ys: Sequence[float]) -> Tuple[float, float]:
    """Robust Theil-Sen median-slope linear fit (immune to single dropped-allele outliers)."""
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


def _summarize_cv_records(
    records: List[dict],
    *,
    n_boot: int = 2000,
    seed: int = 42,
) -> dict:
    """Summarize per-(individual, marker) evaluation records with clustered individual-bootstrap 95% CIs."""
    n_gt = len(records)
    gt_exact = sum(int(r["exact"]) for r in records)
    n_al = 2 * n_gt
    al_match = sum(int(r["al_hits"]) for r in records)
    offbin_n = sum(int(r["has_ob"]) for r in records)
    nocall_n = sum(1 for r in records if int(r["n_called"]) == 0)
    novel_n = sum(int(r["has_novel"]) for r in records)
    novel_flagged = sum(int(r["novel_flagged"]) for r in records)
    in_cat = [r for r in records if not r["has_novel"]]
    pass_recs = [r for r in records if float(r["gq"]) >= 0.75]
    flag_recs = [r for r in records if float(r["gq"]) < 0.75]

    def _cluster_map(sub_recs: List[dict], key: str, denom_per_rec: int = 1) -> Dict[str, Tuple[int, int]]:
        cm: Dict[str, List[int]] = {}
        for r in sub_recs:
            ind = str(r["ind"])
            cur = cm.get(ind)
            if cur is None:
                cm[ind] = [int(r[key]), denom_per_rec]
            else:
                cur[0] += int(r[key])
                cur[1] += denom_per_rec
        return {k: (v[0], v[1]) for k, v in cm.items()}

    gt_ci = cluster_bootstrap_ci(_cluster_map(records, "exact", 1), n_boot=n_boot, seed=seed)
    al_ci = cluster_bootstrap_ci(_cluster_map(records, "al_hits", 2), n_boot=n_boot, seed=seed)
    in_gt_ci = cluster_bootstrap_ci(_cluster_map(in_cat, "exact", 1), n_boot=n_boot, seed=seed)
    pg_gt_ci = cluster_bootstrap_ci(_cluster_map(pass_recs, "exact", 1), n_boot=n_boot, seed=seed)
    pg_al_ci = cluster_bootstrap_ci(_cluster_map(pass_recs, "al_hits", 2), n_boot=n_boot, seed=seed)

    return {
        "n_individuals": len({str(r["ind"]) for r in records}),
        "n_genotypes": n_gt,
        "genotype_concordance_pct": _pct(gt_exact, n_gt),
        "genotype_ci95": list(gt_ci),
        "ci_method": "cluster_bootstrap_individuals_B2000",
        "allele_concordance_pct": _pct(al_match, n_al),
        "allele_ci95": list(al_ci),
        "nocall_or_failed_n": nocall_n,
        "nocall_or_failed_pct": _pct(nocall_n, n_gt),
        "offbin_n": offbin_n,
        "offbin_pct": _pct(offbin_n, n_gt),
        "novel_allele_n": novel_n,
        "novel_allele_flagged_ob_or_lowgq_n": novel_flagged,
        "novel_allele_flagged_pct": _pct(novel_flagged, novel_n),
        "in_catalogue_n": len(in_cat),
        "in_catalogue_genotype_concordance_pct": _pct(sum(int(r["exact"]) for r in in_cat), len(in_cat)),
        "in_catalogue_genotype_ci95": list(in_gt_ci),
        "in_catalogue_allele_concordance_pct": _pct(sum(int(r["al_hits"]) for r in in_cat), 2 * len(in_cat)),
        "pass_gate_n": len(pass_recs),
        "pass_gate_pct": _pct(len(pass_recs), n_gt),
        "pass_gate_genotype_concordance_pct": _pct(sum(int(r["exact"]) for r in pass_recs), len(pass_recs)),
        "pass_gate_genotype_ci95": list(pg_gt_ci),
        "pass_gate_allele_concordance_pct": _pct(sum(int(r["al_hits"]) for r in pass_recs), 2 * len(pass_recs)),
        "pass_gate_allele_ci95": list(pg_al_ci),
        "flagged_n": len(flag_recs),
        "flagged_pct": _pct(len(flag_recs), n_gt),
        "flagged_genotype_concordance_pct": _pct(sum(int(r["exact"]) for r in flag_recs), len(flag_recs)),
        "flagged_allele_concordance_pct": _pct(sum(int(r["al_hits"]) for r in flag_recs), 2 * len(flag_recs)),
    }


def _make_pig_method(baseline: str, min_rfu: float, project_1bp_rescue: bool = False) -> AnalysisMethod:
    return AnalysisMethod(
        name=f"Pig_{baseline}_{int(min_rfu)}RFU{'_1bp' if project_1bp_rescue else ''}",
        calling_mode="enhanced",
        crosstalk_mode="enhanced",
        baseline_method=baseline,
        min_height={d: float(min_rfu) for d in ("blue", "green", "yellow", "red", "orange", "purple")},
        min_het_ratio=0.25,
        ploidy=2,
        plus_a_filter=True,
        short_allele_dominance=True,
        project_1bp_rescue=project_1bp_rescue,
    )


def _records_to_cluster_hits(records: List[dict]) -> Dict[str, Tuple[int, int]]:
    cm: Dict[str, List[int]] = {}
    for r in records:
        ind = str(r["ind"])
        cur = cm.get(ind)
        if cur is None:
            cm[ind] = [int(r["exact"]), 1]
        else:
            cur[0] += int(r["exact"])
            cur[1] += 1
    return {k: (v[0], v[1]) for k, v in cm.items()}


def _compare_paired_record_sets(recs_a: List[dict], recs_b: List[dict], label_a: str, label_b: str) -> dict:
    map_a = {(r["ind"], r["marker"]): int(r["exact"]) for r in recs_a}
    map_b = {(r["ind"], r["marker"]): int(r["exact"]) for r in recs_b}
    common = sorted(set(map_a.keys()) & set(map_b.keys()))
    hits_a = [map_a[k] for k in common]
    hits_b = [map_b[k] for k in common]
    cl_a: Dict[str, List[int]] = defaultdict(list)
    cl_b: Dict[str, List[int]] = defaultdict(list)
    for ind, mk in common:
        cl_a[str(ind)].append(map_a[(ind, mk)])
        cl_b[str(ind)].append(map_b[(ind, mk)])
    cl_a_t = {k: (sum(v), len(v)) for k, v in cl_a.items()}
    cl_b_t = {k: (sum(v), len(v)) for k, v in cl_b.items()}
    diff_pt, diff_lo, diff_hi = paired_cluster_bootstrap_diff_ci(cl_a_t, cl_b_t)
    perm = paired_cluster_permutation_test(cl_a_t, cl_b_t, n_perm=10000, seed=42)
    return {
        "comparison": f"{label_a} vs {label_b}",
        "label_a": label_a,
        "label_b": label_b,
        "gt_a_pct": round(100.0 * sum(hits_a) / max(len(hits_a), 1), 2),
        "gt_b_pct": round(100.0 * sum(hits_b) / max(len(hits_b), 1), 2),
        "diff_pct": diff_pt,
        "diff_ci95_cluster_bootstrap": [diff_lo, diff_hi],
        **perm,
    }


# -------------------------------------------- Pillar 3A & 4A: Banayo 2023 Pigs
def benchmark_banayo_pigs() -> Tuple[dict, List[dict]]:
    """Developmental nested & grouped 5-fold CV (196 pigs x 20 markers) + plate transfer + anchors + throughput."""
    print("\n=== Pillar 3A, 4A & 6A: Banayo et al. (2023) Philippine Pigs (Nested & Grouped 5-Fold CV) ===")
    ds_dir = DATA_ROOT / "banayo2023_pigs"
    txt_path = ds_dir / "DRYAD_DATASET_A.txt"
    fsa_root = ds_dir / "extracted" / "Microsatellite raw data .fsa Banayo 2023"

    lines = txt_path.read_text(errors="replace").splitlines()
    hdr = lines[0].split("\t")
    marker_cols: Dict[str, Tuple[int, int]] = {}
    for i in range(2, len(hdr) - 1, 2):
        m = re.sub(r"\([AB]\)$", "", hdr[i].strip())
        if m:
            marker_cols[m] = (i, i + 1)

    truth: Dict[str, Dict[str, Tuple[str, str]]] = {}
    for ln in lines[1:]:
        parts = ln.split("\t")
        if len(parts) < 4 or not parts[0].strip():
            continue
        ind = parts[0].strip()
        if ind.lower().startswith(("min", "max", "count", "unique", "allele")):
            break
        if not parts[1].strip():
            continue
        row_gt: Dict[str, Tuple[str, str]] = {}
        for m, (ia, ib) in marker_cols.items():
            a1 = parts[ia].strip() if ia < len(parts) else ""
            a2 = parts[ib].strip() if ib < len(parts) else ""
            if a1 and a2 and a1.isdigit() and a2.isdigit():
                row_gt[m] = (a1, a2)
        if row_gt:
            truth[ind] = row_gt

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

    # Global individual-to-fold assignment shared across ALL 7 multiplex groups and Fragman peer comparison
    global_fold_of = global_individual_folds(truth.keys(), k=5, seed=42)

    # 1. Measure primary end-to-end throughput cleanly on all 1,518 Banayo traces (including 25 anchors)
    meth_throughput = _make_pig_method("peak_preserving", 120.0, project_1bp_rescue=False)
    t_all_start = time.perf_counter()
    n_total_traces_scored = 0
    n_total_calls_scored = 0

    chosen_paths_by_group: Dict[str, Dict[str, Path]] = {}
    cached_raw_by_group: Dict[str, Dict[str, Tuple[np.ndarray, np.ndarray]]] = {}
    analyses_cache: Dict[Tuple[str, float], Dict[str, Dict[str, SampleAnalysis]]] = {
        (b, r): {} for b in ("peak_preserving", "rolling_min") for r in (50.0, 120.0)
    }
    plates_per_group: Dict[str, dict] = {}
    plate_folds_by_group: Dict[str, Tuple[Dict[str, int], int]] = {}

    for g, mlist in groups.items():
        gdir = fsa_root / g
        all_fsas = sorted(gdir.glob("*.fsa"))
        by_stem = {p.stem.upper(): p for p in all_fsas}
        # Lightweight window-only panel for end-to-end throughput timing (zero ground-truth alleles)
        tp_panel = Panel(
            f"Timing_{g}",
            "ISAG-FAO-20",
            markers=[Marker(mk, dye, 70.0, 360.0, repeat=2) for mk, dye in mlist],
        )
        all_group_ana: Dict[Path, SampleAnalysis] = {}
        raw_by_path: Dict[Path, Tuple[np.ndarray, np.ndarray]] = {}
        for fpath in all_fsas:
            af = AbifFile(str(fpath))
            tr = af.traces()
            offs = af.offscale_scans()
            ana = analyse_traces(tr, 3, std400, meth_throughput, panel=tp_panel, offscale=offs)
            all_group_ana[fpath] = ana
            raw_by_path[fpath] = (tr, offs)
            n_total_traces_scored += 1
            n_total_calls_scored += len(mlist)

        chosen_paths: Dict[str, Path] = {}
        for ind in sorted(truth.keys()):
            exact_key = f"{g}{ind}".upper()
            if exact_key in by_stem:
                chosen_paths[ind] = by_stem[exact_key]
            else:
                pat = re.compile(rf"^{re.escape(exact_key)}(?:[rab]|_retrial|_rep)?$", re.IGNORECASE)
                for fp in all_fsas:
                    if pat.match(fp.stem):
                        chosen_paths[ind] = fp
                        break
        chosen_paths_by_group[g] = chosen_paths
        cached_raw_by_group[g] = {ind: raw_by_path[fp] for ind, fp in chosen_paths.items()}
        analyses_cache[("peak_preserving", 120.0)][g] = {ind: all_group_ana[fp] for ind, fp in chosen_paths.items()}

        pfold_map, pk, pcounts = plate_grouped_folds(chosen_paths, k=5, seed=1)
        plate_folds_by_group[g] = (pfold_map, pk)
        top_plate_name = next(iter(pcounts.keys()), "unknown")
        top_plate_n = pcounts[top_plate_name] if pcounts else 0
        tot_g = sum(pcounts.values())
        plates_per_group[g] = {
            "n_individuals": tot_g,
            "n_plates": len(pcounts),
            "largest_plate_name": top_plate_name,
            "largest_plate_n": top_plate_n,
            "largest_plate_pct": _pct(top_plate_n, tot_g),
            "plate_counts": pcounts,
        }

    # Stop primary single-pass throughput timer right after G1..G7 scoring (anchor loop timed separately below)
    t_groups_elapsed = time.perf_counter() - t_all_start
    peak_rss_single_pass = _peak_rss_mb()

    print("  Plates per multiplex group (AbifFile.header().container):")
    for g in sorted(plates_per_group):
        pg = plates_per_group[g]
        print(
            f"    {g}: {pg['n_plates']:2d} plates, n={pg['n_individuals']} pigs "
            f"(largest plate: {pg['largest_plate_n']} = {pg['largest_plate_pct']:.1f}%)"
        )

    # Pre-cache trace analyses for the remaining 3 (baseline, min_rfu) grid points
    for b in ("peak_preserving", "rolling_min"):
        for rfu in (50.0, 120.0):
            if (b, rfu) == ("peak_preserving", 120.0):
                continue
            m_cfg = _make_pig_method(b, rfu, project_1bp_rescue=False)
            for g in groups:
                analyses_cache[(b, rfu)][g] = {
                    ind: analyse_traces(tr, 3, std400, m_cfg, panel=None, offscale=offs)
                    for ind, (tr, offs) in cached_raw_by_group[g].items()
                }

    # Helper: fit strictly training-only empirical bins for one group's markers
    def _fit_group_bins(
        g_name: str,
        train_inds: List[str],
        baseline: str,
        min_rfu: float,
        bin_hw: float | str,
    ) -> Dict[str, Tuple[Marker, set]]:
        meth_fit = _make_pig_method(baseline, min_rfu, project_1bp_rescue=False)
        ana_g = analyses_cache[(baseline, min_rfu)][g_name]
        fitted: Dict[str, Tuple[Marker, set]] = {}
        for mk_name, dye in groups[g_name]:
            train_als_set = set()
            for ind in train_inds:
                if ind in truth and mk_name in truth[ind]:
                    train_als_set.add(int(truth[ind][mk_name][0]))
                    train_als_set.add(int(truth[ind][mk_name][1]))
            train_als = sorted(train_als_set)
            if not train_als:
                continue
            lo_tr = float(min(train_als) - 8.0)
            hi_tr = float(max(train_als) + 8.0)
            tr_nom_mk = Marker(
                mk_name,
                dye,
                lo_tr,
                hi_tr,
                repeat=2,
                bins=[Bin(str(a), float(a), 0.55, 0.55) for a in train_als],
            )
            obs_for_al: Dict[int, List[float]] = defaultdict(list)
            for ind in train_inds:
                if ind not in ana_g or mk_name not in truth[ind]:
                    continue
                t_a, t_b = sorted([int(truth[ind][mk_name][0]), int(truth[ind][mk_name][1])])
                mc_tr = call_marker(ana_g[ind], tr_nom_mk, meth_fit)
                csz = sorted([float(a.size) for a in mc_tr.alleles])
                if t_a == t_b and len(csz) == 1:
                    obs_for_al[t_a].append(csz[0])
                elif t_a != t_b and len(csz) == 2:
                    obs_for_al[t_a].append(csz[0])
                    obs_for_al[t_b].append(csz[1])

            xs, ys, med_map, sd_map = [], [], {}, {}
            for al_int, vals in obs_for_al.items():
                if vals:
                    med_v = float(np.median(vals))
                    if abs(med_v - al_int) <= 7.0:
                        med_map[al_int] = med_v
                        xs.append(float(al_int))
                        ys.append(med_v)
                        if len(vals) >= 2:
                            sd_map[al_int] = float(np.std(vals, ddof=1))
            slope, intercept = _robust_linear_fit(xs, ys)
            med_sd = float(np.median(list(sd_map.values()))) if sd_map else 0.25
            cal_bins = []
            for a in train_als:
                center = med_map[a] if a in med_map else float(intercept + slope * a)
                if bin_hw == "auto":
                    sd_a = sd_map.get(a, med_sd)
                    hw = float(min(0.85, max(0.40, 2.0 * sd_a)))
                else:
                    hw = float(bin_hw)
                cal_bins.append(Bin(str(a), center, hw, hw))
            fitted[mk_name] = (Marker(mk_name, dye, lo_tr, hi_tr, repeat=2, bins=cal_bins), train_als_set)
        return fitted

    # Helper: score a test fold for one group (optionally applying project-wide 1-bp rescue on isolated copies!)
    def _score_group_fold(
        g_name: str,
        test_inds: List[str],
        fitted: Dict[str, Tuple[Marker, set]],
        baseline: str,
        min_rfu: float,
        fold_idx: int,
        *,
        apply_1bp_rescue: bool = False,
        collect_details: bool = False,
    ) -> List[dict]:
        meth_sc = _make_pig_method(baseline, min_rfu, project_1bp_rescue=apply_1bp_rescue)
        ana_g = analyses_cache[(baseline, min_rfu)][g_name]
        panel_markers = [fitted[mk][0] for mk, _ in groups[g_name] if mk in fitted]
        fold_panel = Panel(f"Fold_{g_name}_{fold_idx}", "ISAG-FAO-20", markers=panel_markers)

        # Call each test individual on an isolated SampleAnalysis copy so 1-bp rescue never leaks across folds
        test_calls_by_ind: Dict[str, Dict[str, object]] = {}
        rescue_records = []
        for idx_s, ind in enumerate(test_inds):
            if ind not in ana_g:
                continue
            orig_ana = ana_g[ind]
            calls_i = {}
            for mk_obj in panel_markers:
                calls_i[mk_obj.name] = call_marker(orig_ana, mk_obj, meth_sc)
            if apply_1bp_rescue:
                ana_copy = copy.copy(orig_ana)
                ana_copy.calls = dict(calls_i)
                rescue_records.append((idx_s, fold_panel.name, meth_sc.name, ana_copy, set()))
                test_calls_by_ind[ind] = ana_copy.calls
            else:
                test_calls_by_ind[ind] = calls_i

        if apply_1bp_rescue and len(rescue_records) >= 3:
            apply_project_1bp_rescue(
                rescue_records,
                {fold_panel.name: fold_panel},
                {meth_sc.name: meth_sc},
            )

        out_recs: List[dict] = []
        for ind in test_inds:
            if ind not in test_calls_by_ind:
                continue
            for mk_name, dye in groups[g_name]:
                if mk_name not in truth.get(ind, {}) or mk_name not in fitted:
                    continue
                _, train_als_set = fitted[mk_name]
                t_gt = truth[ind][mk_name]
                t_a_int, t_b_int = int(t_gt[0]), int(t_gt[1])
                has_novel = (t_a_int not in train_als_set) or (t_b_int not in train_als_set)
                mc = test_calls_by_ind[ind][mk_name]
                c_names = [a.allele for a in mc.alleles]
                ex, hits, n_called, has_ob = _diploid_match(c_names, t_gt)
                nov_flag = int(has_novel and (has_ob or ("OB" in mc.flags) or (mc.gq < 0.75)))
                rec = {
                    "ind": ind,
                    "panel": g_name,
                    "fold": fold_idx,
                    "marker": mk_name,
                    "dye": dye,
                    "exact": int(ex),
                    "al_hits": hits,
                    "n_called": n_called,
                    "has_ob": int(has_ob),
                    "has_novel": int(has_novel),
                    "novel_flagged": nov_flag,
                    "gq": float(mc.gq),
                }
                if collect_details:
                    d_cat = "" if ex else _classify_discordance(mc.alleles, mc.flags, t_gt)
                    rec.update(
                        {
                            "truth_a1": t_gt[0],
                            "truth_a2": t_gt[1],
                            "called_alleles": "/".join(c_names) if c_names else "NC",
                            "called_sizes_bp": "/".join(f"{a.size:.2f}" for a in mc.alleles),
                            "flags": ",".join(mc.flags),
                            "discordance_category": d_cat,
                        }
                    )
                out_recs.append(rec)
        return out_recs

    # 2. Strictly leak-free Tier 1 (Nominal from training pigs) & Tier 2 (Offset from unlabeled test traces)
    tier1_recs: List[dict] = []
    tier2_recs: List[dict] = []
    meth_t12 = _make_pig_method("peak_preserving", 120.0, project_1bp_rescue=False)
    for fk in range(5):
        train_all = [ind for ind, f in global_fold_of.items() if f != fk]
        test_all = [ind for ind, f in global_fold_of.items() if f == fk]
        for g, mlist in groups.items():
            ana_g = analyses_cache[("peak_preserving", 120.0)][g]
            for mk_name, dye in mlist:
                train_als = sorted(
                    {
                        int(a)
                        for ind in train_all
                        if mk_name in truth.get(ind, {})
                        for a in truth[ind][mk_name]
                    }
                )
                if not train_als:
                    continue
                tr_nom_mk = Marker(
                    mk_name,
                    dye,
                    float(min(train_als) - 8.0),
                    float(max(train_als) + 8.0),
                    repeat=2,
                    bins=[Bin(str(a), float(a), 0.55, 0.55) for a in train_als],
                )
                # Tier 1 on test fold + collect unlabeled test peak sizes for Tier 2 unsupervised offset
                unlabeled_test_sizes: List[float] = []
                t1_by_ind = {}
                for ind in test_all:
                    if ind not in ana_g:
                        continue
                    mc1 = call_marker(ana_g[ind], tr_nom_mk, meth_t12)
                    t1_by_ind[ind] = mc1
                    if ana_g[ind].sizing.ok:
                        unlabeled_test_sizes.extend(float(a.size) for a in mc1.alleles)
                a_off, b_off, _ = estimate_marker_offset(unlabeled_test_sizes, tr_nom_mk)
                for ind in test_all:
                    if ind not in t1_by_ind or mk_name not in truth.get(ind, {}):
                        continue
                    t_gt = truth[ind][mk_name]
                    mc1 = t1_by_ind[ind]
                    ex1, h1, nc1, ob1 = _diploid_match([a.allele for a in mc1.alleles], t_gt)
                    tier1_recs.append(
                        {
                            "ind": ind, "marker": mk_name, "exact": int(ex1), "al_hits": h1,
                            "n_called": nc1, "has_ob": int(ob1), "has_novel": 0, "novel_flagged": 0, "gq": float(mc1.gq),
                        }
                    )
                    mc2 = call_marker(ana_g[ind], tr_nom_mk, meth_t12, offset=(a_off, b_off))
                    ex2, h2, nc2, ob2 = _diploid_match([a.allele for a in mc2.alleles], t_gt)
                    tier2_recs.append(
                        {
                            "ind": ind, "marker": mk_name, "exact": int(ex2), "al_hits": h2,
                            "n_called": nc2, "has_ob": int(ob2), "has_novel": 0, "novel_flagged": 0, "gq": float(mc2.gq),
                        }
                    )

    # 3. Fixed-preset Global Individual 5-Fold CV evaluations
    def _run_fixed_global_cv(
        baseline: str,
        min_rfu: float,
        bin_hw: float | str,
        *,
        apply_1bp_rescue: bool = False,
        collect_details: bool = False,
    ) -> Tuple[List[dict], List[dict]]:
        all_recs: List[dict] = []
        fold_rows: List[dict] = []
        s0005_bins_local: List[Bin] = []
        for fk in range(5):
            train_all = [ind for ind, f in global_fold_of.items() if f != fk]
            test_all = [ind for ind, f in global_fold_of.items() if f == fk]
            f_recs: List[dict] = []
            for g in groups:
                fitted = _fit_group_bins(g, train_all, baseline, min_rfu, bin_hw)
                if collect_details and fk == 0 and g == "G1" and "S0005" in fitted:
                    s0005_bins_local = list(fitted["S0005"][0].bins)
                f_recs.extend(
                    _score_group_fold(
                        g, test_all, fitted, baseline, min_rfu, fk,
                        apply_1bp_rescue=apply_1bp_rescue, collect_details=collect_details,
                    )
                )
            all_recs.extend(f_recs)
            fold_rows.append(
                {
                    "fold": fk,
                    "n_individuals": len({r["ind"] for r in f_recs}),
                    "n_genotypes": len(f_recs),
                    "genotype_concordance_pct": _pct(sum(r["exact"] for r in f_recs), len(f_recs)),
                    "allele_concordance_pct": _pct(sum(r["al_hits"] for r in f_recs), 2 * len(f_recs)),
                }
            )
        if collect_details and s0005_bins_local:
            nonlocal s0005_full_bins
            s0005_full_bins = s0005_bins_local
        return all_recs, fold_rows

    s0005_full_bins: List[Bin] = []
    recs_120_pp, folds_120_pp = _run_fixed_global_cv("peak_preserving", 120.0, 0.65, apply_1bp_rescue=False, collect_details=True)
    recs_120_rm, _ = _run_fixed_global_cv("rolling_min", 120.0, 0.65, apply_1bp_rescue=False)
    recs_def_rescue_auto, folds_def_rescue = _run_fixed_global_cv("peak_preserving", 50.0, "auto", apply_1bp_rescue=True)
    recs_def_rescue_065, _ = _run_fixed_global_cv("peak_preserving", 50.0, 0.65, apply_1bp_rescue=True)
    recs_def_norescue_065, _ = _run_fixed_global_cv("peak_preserving", 50.0, 0.65, apply_1bp_rescue=False)

    # 4. Nested 5-Fold x 4-Fold Individual-Grouped CV (Varma & Simon 2006)
    GRID = [
        (b, r, w)
        for b in ("peak_preserving", "rolling_min")
        for r in (50.0, 120.0)
        for w in (0.50, 0.65, 0.80)
    ]
    nested_recs: List[dict] = []
    nested_fold_details: List[dict] = []
    for fk in range(5):
        outer_train = [ind for ind, f in global_fold_of.items() if f != fk]
        outer_test = [ind for ind, f in global_fold_of.items() if f == fk]
        inner_fold_of = global_individual_folds(outer_train, k=4, seed=100 + fk)

        best_cfg = GRID[0]
        best_inner_acc = -1.0
        for cfg in GRID:
            b_c, r_c, w_c = cfg
            in_hits = 0
            in_tot = 0
            for gi in range(4):
                itr = [ind for ind, f in inner_fold_of.items() if f != gi]
                ite = [ind for ind, f in inner_fold_of.items() if f == gi]
                for g in groups:
                    fitted_in = _fit_group_bins(g, itr, b_c, r_c, w_c)
                    irecs = _score_group_fold(g, ite, fitted_in, b_c, r_c, gi, apply_1bp_rescue=False)
                    in_hits += sum(r["exact"] for r in irecs)
                    in_tot += len(irecs)
            acc_in = in_hits / max(in_tot, 1)
            if acc_in > best_inner_acc:
                best_inner_acc = acc_in
                best_cfg = cfg

        b_best, r_best, w_best = best_cfg
        outer_recs_f: List[dict] = []
        for g in groups:
            fitted_out = _fit_group_bins(g, outer_train, b_best, r_best, w_best)
            outer_recs_f.extend(
                _score_group_fold(g, outer_test, fitted_out, b_best, r_best, fk, apply_1bp_rescue=False)
            )
        nested_recs.extend(outer_recs_f)
        nested_fold_details.append(
            {
                "outer_fold": fk,
                "chosen_baseline": b_best,
                "chosen_min_rfu": r_best,
                "chosen_bin_hw_bp": w_best,
                "inner_cv_gt_concordance_pct": round(100.0 * best_inner_acc, 2),
                "n_individuals": len({r["ind"] for r in outer_recs_f}),
                "n_genotypes": len(outer_recs_f),
                "outer_test_gt_concordance_pct": _pct(sum(r["exact"] for r in outer_recs_f), len(outer_recs_f)),
                "outer_test_allele_concordance_pct": _pct(sum(r["al_hits"] for r in outer_recs_f), 2 * len(outer_recs_f)),
            }
        )

    # 5. Plate-Grouped Transfer Sensitivity CV (whole plates kept together per group G1..G7)
    plate_cv_recs: List[dict] = []
    plate_cv_by_group: Dict[str, dict] = {}
    for g in groups:
        pfold_map, eff_k = plate_folds_by_group[g]
        g_recs: List[dict] = []
        for fk in range(eff_k):
            tr_p = [ind for ind, f in pfold_map.items() if f != fk]
            te_p = [ind for ind, f in pfold_map.items() if f == fk]
            if not tr_p or not te_p:
                continue
            fitted_p = _fit_group_bins(g, tr_p, "peak_preserving", 120.0, 0.65)
            g_recs.extend(_score_group_fold(g, te_p, fitted_p, "peak_preserving", 120.0, fk, apply_1bp_rescue=False))
        plate_cv_recs.extend(g_recs)
        plate_cv_by_group[g] = {
            "n_plates": plates_per_group[g]["n_plates"],
            "largest_plate_pct": plates_per_group[g]["largest_plate_pct"],
            "n_genotypes": len(g_recs),
            "genotype_concordance_pct": _pct(sum(r["exact"] for r in g_recs), len(g_recs)),
            "allele_concordance_pct": _pct(sum(r["al_hits"] for r in g_recs), 2 * len(g_recs)),
        }

    # 6. Score the 25 Cross-Plate Anchor samples on S0005 (explicitly excluding anchor IDs N182 & Q475 from bin fitting!)
    anchor_dir = fsa_root / "Anchor samples"
    anchor_fsas = sorted(anchor_dir.glob("*.fsa"))
    anchor_excluded_ids = ("N182", "Q475")
    non_anchor_train_inds = [ind for ind in sorted(truth.keys()) if ind.upper() not in anchor_excluded_ids]
    s0005_panel_bins = _fit_group_bins("G1", non_anchor_train_inds, "peak_preserving", 120.0, 0.65)["S0005"][0].bins
    s0005_anc_mk = Marker("S0005", "yellow", 190.0, 270.0, repeat=2, bins=s0005_panel_bins)
    anc_panel = Panel("Anchor_S0005", "ISAG-FAO-20", markers=[s0005_anc_mk])
    anchor_sizes: Dict[Tuple[str, int], List[float]] = defaultdict(list)
    anchor_calls: Dict[str, List[Tuple[str, ...]]] = defaultdict(list)
    t_anc_start = time.perf_counter()
    for fp in anchor_fsas:
        af = AbifFile(str(fp))
        tr = af.traces()
        ana = analyse_traces(tr, 3, std400, meth_throughput, panel=anc_panel, offscale=af.offscale_scans())
        n_total_traces_scored += 1
        n_total_calls_scored += 1
        aid = fp.stem.split()[0].upper()
        mc = ana.calls["S0005"]
        als = sorted(mc.alleles, key=lambda a: a.size)
        for idx_a, al in enumerate(als[:2]):
            anchor_sizes[(aid, idx_a)].append(float(al.size))
        anchor_calls[aid].append(tuple(sorted(mc.allele_names())))

    t_all_elapsed = t_groups_elapsed + (time.perf_counter() - t_anc_start)
    peak_rss = peak_rss_single_pass

    # Export per-sample pigs_cv_calls.csv & per-marker summary
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    discordance_modes = Counter(r["discordance_category"] for r in recs_120_pp if not r["exact"])
    pigs_csv = RESULTS_DIR / "pigs_cv_calls.csv"
    if recs_120_pp:
        csv_fields = [
            "ind", "panel", "fold", "marker", "dye", "truth_a1", "truth_a2",
            "called_alleles", "called_sizes_bp", "gq", "flags", "exact", "al_hits",
            "has_ob", "has_novel", "discordance_category",
        ]
        with open(pigs_csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=csv_fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(recs_120_pp)

    per_marker_cv: Dict[str, dict] = {}
    per_locus_csv_rows: List[dict] = []
    for g, mlist in groups.items():
        for mk_name, dye in mlist:
            m_recs = [r for r in recs_120_pp if r["marker"] == mk_name]
            ms = _summarize_cv_records(m_recs)
            per_marker_cv[mk_name] = {
                "panel": g,
                "dye": dye,
                "n_gt": ms["n_genotypes"],
                "gt_concordance_pct": ms["genotype_concordance_pct"],
                "gt_ci95": ms["genotype_ci95"],
                "al_concordance_pct": ms["allele_concordance_pct"],
                "pass_gate_pct": ms["pass_gate_pct"],
                "flagged_pct": ms["flagged_pct"],
                "pass_gt_concordance_pct": ms["pass_gate_genotype_concordance_pct"],
                "offbin_pct": ms["offbin_pct"],
                "novel_allele_n": ms["novel_allele_n"],
            }
            per_locus_csv_rows.append(
                {
                    "study": "banayo2023_pigs_global_5fold_cv",
                    "marker": mk_name,
                    "dye": dye,
                    "repeat": 2,
                    "n_genotypes": ms["n_genotypes"],
                    "gt_concordance_pct": ms["genotype_concordance_pct"],
                    "gt_ci95_lo": ms["genotype_ci95"][0],
                    "gt_ci95_hi": ms["genotype_ci95"][1],
                    "allele_concordance_pct": ms["allele_concordance_pct"],
                    "pass_gate_pct": ms["pass_gate_pct"],
                    "flagged_pct": ms["flagged_pct"],
                    "pass_gt_concordance_pct": ms["pass_gate_genotype_concordance_pct"],
                    "offbin_pct": ms["offbin_pct"],
                    "novel_allele_n": ms["novel_allele_n"],
                }
            )

    anchor_sds, anchor_ranges = [], []
    anchor_rep_hits = anchor_rep_tot = 0
    for aid, call_list in anchor_calls.items():
        if len(call_list) < 2:
            continue
        mode_call = Counter(call_list).most_common(1)[0][0]
        anchor_rep_hits += sum(1 for c in call_list if c == mode_call)
        anchor_rep_tot += len(call_list)
    for key, vals in anchor_sizes.items():
        if len(vals) >= 3:
            anchor_sds.append(float(np.std(vals, ddof=1)))
            anchor_ranges.append(float(np.max(vals) - np.min(vals)))

    t1_sum = _summarize_cv_records(tier1_recs)
    t2_sum = _summarize_cv_records(tier2_recs)
    nested_sum = _summarize_cv_records(nested_recs)
    cv_120_sum = _summarize_cv_records(recs_120_pp)
    cv_rm_sum = _summarize_cv_records(recs_120_rm)
    cv_def_auto_sum = _summarize_cv_records(recs_def_rescue_auto)
    cv_def_065_sum = _summarize_cv_records(recs_def_rescue_065)
    cv_def_nores_sum = _summarize_cv_records(recs_def_norescue_065)
    plate_cv_sum = _summarize_cv_records(plate_cv_recs)

    paired_tests = {
        "peak_preserving_vs_rolling_min_120rfu": _compare_paired_record_sets(
            recs_120_pp, recs_120_rm, "peak_preserving (120 RFU)", "rolling_min (120 RFU)"
        ),
        "shipped_default_with_vs_without_1bp_rescue": _compare_paired_record_sets(
            recs_def_rescue_065, recs_def_norescue_065, "Shipped Default +1bp rescue", "Shipped Default no rescue"
        ),
        "nested_cv_vs_shipped_default_auto": _compare_paired_record_sets(
            nested_recs, recs_def_rescue_auto, "Nested 5x4 CV", "Shipped Default (auto_bins + 1bp rescue)"
        ),
    }

    res = {
        "evaluation_role": "developmental_cross_validation",
        "evaluation_note": (
            "Banayo et al. (2023) was visible during v0.1.4-v0.3.0 development. Nested and grouped 5-fold CV "
            "cleanly evaluates bin-learning and hyperparameter selection without fold leakage, but prospective "
            "validation of the frozen v0.4.0 algorithm requires an unseen external dataset."
        ),
        "n_individuals_in_truth": len(truth),
        "n_markers": 20,
        "plates_per_group": plates_per_group,
        "tier1_leak_free_nominal": t1_sum,
        "tier2_leak_free_unsupervised_offset": t2_sum,
        "tier3_nested_5x4_cv": {**nested_sum, "per_outer_fold": nested_fold_details},
        "tier3_global_cv_120rfu_peak_preserving": {**cv_120_sum, "per_fold": folds_120_pp},
        "tier3_global_cv_120rfu_rolling_min": cv_rm_sum,
        "tier3_shipped_default_50rfu_1bp_rescue_autobins": {**cv_def_auto_sum, "per_fold": folds_def_rescue},
        "tier3_shipped_default_50rfu_1bp_rescue_065": cv_def_065_sum,
        "tier3_shipped_default_50rfu_no_rescue_065": cv_def_nores_sum,
        "plate_grouped_transfer_sensitivity": {**plate_cv_sum, "by_group": plate_cv_by_group},
        "paired_statistical_tests": paired_tests,
        "discordance_taxonomy": dict(discordance_modes.most_common()),
        "per_marker_cv": per_marker_cv,
        "cross_plate_anchors": {
            "n_anchor_runs": len(anchor_fsas),
            "anchor_ids_excluded_from_bin_fit": list(anchor_excluded_ids),
            "n_locus_calls": anchor_rep_tot,
            "genotype_repeatability_pct": _pct(anchor_rep_hits, anchor_rep_tot),
            "genotype_repeatability_ci95": list(_wilson_ci(anchor_rep_hits, anchor_rep_tot)),
            "n_allele_series": len(anchor_sds),
            "min_sizing_sd_bp": round(float(min(anchor_sds)), 4) if anchor_sds else 0.0,
            "median_sizing_sd_bp": round(float(np.median(anchor_sds)), 4) if anchor_sds else 0.0,
            "max_sizing_sd_bp": round(float(np.max(anchor_sds)), 4) if anchor_sds else 0.0,
            "median_range_bp": round(float(np.median(anchor_ranges)), 4) if anchor_ranges else 0.0,
        },
        "throughput_benchmark": {
            "n_traces_scored": n_total_traces_scored,
            "n_locus_calls_scored": n_total_calls_scored,
            "wall_sec": round(t_all_elapsed, 2),
            "traces_per_sec": round(n_total_traces_scored / max(t_all_elapsed, 1e-6), 1),
            "calls_per_sec": round(n_total_calls_scored / max(t_all_elapsed, 1e-6), 1),
            "peak_rss_mb": round(peak_rss, 1),
        },
    }
    print(
        f"  Tier 1 (Leak-Free Nominal):       GT={t1_sum['genotype_concordance_pct']}% {t1_sum['genotype_ci95']} | "
        f"Allele={t1_sum['allele_concordance_pct']}% (n={t1_sum['n_genotypes']})"
    )
    print(
        f"  Tier 2 (Leak-Free Test Offset):   GT={t2_sum['genotype_concordance_pct']}% {t2_sum['genotype_ci95']} | "
        f"Allele={t2_sum['allele_concordance_pct']}%"
    )
    print(
        f"  Tier 3 Nested 5x4 CV (unbiased):  GT={nested_sum['genotype_concordance_pct']}% (cluster 95% CI {nested_sum['genotype_ci95'][0]}–{nested_sum['genotype_ci95'][1]}%) | "
        f"Allele={nested_sum['allele_concordance_pct']}% | GQ>=0.75 ({nested_sum['pass_gate_pct']}%, flagged {nested_sum['flagged_pct']}%): GT={nested_sum['pass_gate_genotype_concordance_pct']}%"
    )
    for fd in nested_fold_details:
        print(
            f"    Fold {fd['outer_fold']}: chosen=({fd['chosen_baseline']}, {int(fd['chosen_min_rfu'])} RFU, ±{fd['chosen_bin_hw_bp']} bp) "
            f"inner={fd['inner_cv_gt_concordance_pct']}% -> outer test GT={fd['outer_test_gt_concordance_pct']}% (n={fd['n_genotypes']})"
        )
    print(
        f"  Tier 3 Shipped Default (+1bp, auto_bins): GT={cv_def_auto_sum['genotype_concordance_pct']}% {cv_def_auto_sum['genotype_ci95']} | "
        f"(±0.65: {cv_def_065_sum['genotype_concordance_pct']}% vs no-rescue {cv_def_nores_sum['genotype_concordance_pct']}%, cluster perm p={paired_tests['shipped_default_with_vs_without_1bp_rescue']['p_value']})"
    )
    print(
        f"  Tier 3 Baseline Ablation (120 RFU): PP={cv_120_sum['genotype_concordance_pct']}% vs RM={cv_rm_sum['genotype_concordance_pct']}% "
        f"(Δ={paired_tests['peak_preserving_vs_rolling_min_120rfu']['diff_pct']:+.2f}%, cluster CI {paired_tests['peak_preserving_vs_rolling_min_120rfu']['diff_ci95_cluster_bootstrap']}, cluster perm p={paired_tests['peak_preserving_vs_rolling_min_120rfu']['p_value']})"
    )
    print(
        f"  Plate-Grouped Transfer Sensitivity: GT={plate_cv_sum['genotype_concordance_pct']}% {plate_cv_sum['genotype_ci95']} (n={plate_cv_sum['n_genotypes']})"
    )
    print(
        f"  25 Plate Anchors (S0005): repeatability={res['cross_plate_anchors']['genotype_repeatability_pct']}%, "
        f"min/med/max SD={res['cross_plate_anchors']['min_sizing_sd_bp']:.4f} / "
        f"{res['cross_plate_anchors']['median_sizing_sd_bp']:.4f} / {res['cross_plate_anchors']['max_sizing_sd_bp']:.4f} bp"
    )
    print(
        f"  End-to-End Throughput: {n_total_traces_scored} traces in {t_all_elapsed:.2f}s "
        f"({res['throughput_benchmark']['traces_per_sec']} traces/s, peak RSS {peak_rss:.1f} MB)"
    )
    return res, per_locus_csv_rows


# -------------------------------------------- Pillar 4B: Florida Turtles 2016
def benchmark_florida_turtles_colony() -> Tuple[dict, List[dict]]:
    """Developmental tetranucleotide SSR evaluation on LLZ526 mother + 36 hatchlings (7 loci = 259 genotypes)."""
    print("\n=== Pillar 4B: Florida Loggerhead Sea Turtles 2016 (Developmental 7-Locus SSR Evaluation) ===")
    base = DATA_ROOT / "florida_turtles_2016_repeats" / "extracted"
    gt: Dict[str, List[Tuple[str, str]]] = {}
    for tf in sorted(base.rglob("llz526*.txt")):
        for ln in tf.read_text(errors="replace").splitlines():
            parts = ln.split()
            if len(parts) == 15:
                gt[parts[0]] = [(parts[1 + 2 * i], parts[2 + 2 * i]) for i in range(7)]

    m_specs = [
        ("Cc_M1", "blue", 162.0, 224.0),
        ("Cc_M2", "blue", 238.0, 306.0),
        ("Cc_M3", "blue", 316.0, 382.0),
        ("Cc_M4", "green", 198.0, 258.0),
        ("Cc_M5", "green", 260.0, 290.0),
        ("Cc_M6", "yellow", 194.0, 291.0),
        ("Cc_M7", "yellow", 291.5, 348.0),
    ]
    markers = []
    for i, (mname, dye, lo, hi) in enumerate(m_specs):
        als = sorted({int(a) for row in gt.values() for a in row[i] if a.isdigit() and int(a) > 0})
        bins = [Bin(str(a), float(a), 1.0, 1.0) for a in als]
        markers.append(Marker(mname, dye, lo, hi, repeat=4, bins=bins))
    panel = Panel("Loggerhead_7Plex", "TurtleSSR", markers=markers)

    meth_default = AnalysisMethod()
    meth_150_pp = AnalysisMethod(
        name="Turtle_150RFU_PeakPreserving",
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
    meth_150_rm = AnalysisMethod(
        name="Turtle_150RFU_RollingMin",
        calling_mode="enhanced",
        crosstalk_mode="enhanced",
        baseline_method="rolling_min",
        min_height={d: 150.0 for d in ("blue", "green", "yellow", "red", "orange", "purple")},
        min_het_ratio=0.25,
        ploidy=2,
        plus_a_filter=True,
        short_allele_dominance=True,
        project_1bp_rescue=False,
    )
    std500 = BUILTIN_SIZE_STANDARDS["Standard_500(-250)_Orange"]

    all_fsas = {p.stem.upper(): p for p in _iter_traces(base, ".fsa")}
    raw_traces: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
    for sid in sorted(gt.keys()):
        fp = all_fsas.get(sid.upper()) or all_fsas.get(f"LLZ526_{sid}".upper())
        if fp is None:
            continue
        af = AbifFile(str(fp))
        raw_traces[sid] = (af.traces(), af.offscale_scans())

    def _eval_turtle_method(meth_obj: AnalysisMethod, collect_rows: bool = False):
        analyses = {
            sid: analyse_traces(tr, 4, std500, meth_obj, panel=panel, offscale=offs)
            for sid, (tr, offs) in raw_traces.items()
        }
        offsets: Dict[str, Tuple[float, float]] = {}
        for mk in panel.markers:
            obs = [
                float(al.size)
                for ana in analyses.values()
                if ana.sizing.ok and mk.name in ana.calls
                for al in ana.calls[mk.name].alleles
            ]
            a_off, b_off, _ = estimate_marker_offset(obs, mk)
            offsets[mk.name] = (a_off, b_off)

        t1 = Counter()
        t2 = Counter()
        disc = Counter()
        per_mk = {mk.name: Counter() for mk in panel.markers}
        call_rows = []
        t1_by_ind: Dict[str, List[int]] = defaultdict(list)
        t2_gt_by_ind: Dict[str, List[int]] = defaultdict(list)
        t2_al_by_ind: Dict[str, List[int]] = defaultdict(list)
        t2_pass_by_ind: Dict[str, List[int]] = defaultdict(list)
        for sid, ana in sorted(analyses.items()):
            for i, mk in enumerate(panel.markers):
                truth_pair = gt[sid][i]
                if truth_pair[0] == "0" or truth_pair[1] == "0":
                    continue
                mc1 = ana.calls[mk.name]
                c1_names = [a.allele for a in mc1.alleles]
                ex1, h1, _, ob1 = _diploid_match(c1_names, truth_pair)
                t1["n_gt"] += 1
                t1["gt_exact"] += int(ex1)
                t1["n_al"] += 2
                t1["al_match"] += h1
                t1["offbin_n"] += int(ob1)
                t1_by_ind[sid].append(int(ex1))

                mc2 = call_marker(ana, mk, meth_obj, offset=offsets[mk.name])
                c2_names = [a.allele for a in mc2.alleles]
                ex2, h2, _, ob2 = _diploid_match(c2_names, truth_pair)
                t2_gt_by_ind[sid].append(int(ex2))
                t2_al_by_ind[sid].extend([1] * h2 + [0] * (2 - h2))
                for acc in (t2, per_mk[mk.name]):
                    acc["n_gt"] += 1
                    acc["gt_exact"] += int(ex2)
                    acc["n_al"] += 2
                    acc["al_match"] += h2
                    acc["offbin_n"] += int(ob2)
                    if mc2.gq >= 0.75:
                        acc["pass_gt"] += 1
                        acc["pass_exact"] += int(ex2)
                        acc["pass_al"] += 2
                        acc["pass_al_match"] += h2
                    else:
                        acc["flag_gt"] += 1
                        acc["flag_exact"] += int(ex2)
                if mc2.gq >= 0.75:
                    t2_pass_by_ind[sid].append(int(ex2))
                d_cat = "" if ex2 else _classify_discordance(mc2.alleles, mc2.flags, truth_pair)
                if not ex2:
                    disc[d_cat] += 1
                if collect_rows:
                    call_rows.append(
                        {
                            "individual": sid,
                            "marker": mk.name,
                            "dye": mk.dye,
                            "truth_a1": truth_pair[0],
                            "truth_a2": truth_pair[1],
                            "nominal_alleles": "/".join(c1_names) if c1_names else "NC",
                            "offset_alleles": "/".join(c2_names) if c2_names else "NC",
                            "called_sizes_bp": "/".join(f"{a.size:.2f}" for a in mc2.alleles),
                            "gq": round(float(mc2.gq), 3),
                            "flags": ",".join(mc2.flags),
                            "exact_match": int(ex2),
                            "matched_alleles": h2,
                            "has_offbin": int(ob2),
                            "discordance_category": d_cat,
                        }
                    )
        cl = {
            "t1_gt": {k: (sum(v), len(v)) for k, v in t1_by_ind.items()},
            "t2_gt": {k: (sum(v), len(v)) for k, v in t2_gt_by_ind.items()},
            "t2_al": {k: (sum(v), len(v)) for k, v in t2_al_by_ind.items()},
            "t2_pass": {k: (sum(v), len(v)) for k, v in t2_pass_by_ind.items()},
        }
        return t1, t2, disc, per_mk, call_rows, cl

    t1_150, t2_150, disc_150, per_mk_150, call_rows_150, cl_150 = _eval_turtle_method(meth_150_pp, collect_rows=True)
    t1_def, t2_def, _, _, _, cl_def = _eval_turtle_method(meth_default, collect_rows=False)
    _, t2_rm, _, _, _, cl_rm = _eval_turtle_method(meth_150_rm, collect_rows=False)

    # Export turtles_calls.csv
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    turt_csv = RESULTS_DIR / "turtles_calls.csv"
    if call_rows_150:
        with open(turt_csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(call_rows_150[0].keys()))
            w.writeheader()
            w.writerows(call_rows_150)

    def _pack_t2(c: Counter, cl: dict) -> dict:
        return {
            "n_genotypes": c["n_gt"],
            "genotype_concordance_pct": _pct(c["gt_exact"], c["n_gt"]),
            "genotype_ci95": list(cluster_bootstrap_ci(cl["t2_gt"])),
            "allele_concordance_pct": _pct(c["al_match"], c["n_al"]),
            "allele_ci95": list(cluster_bootstrap_ci(cl["t2_al"])),
            "offbin_n": c["offbin_n"],
            "offbin_pct": _pct(c["offbin_n"], c["n_gt"]),
            "pass_gate_n": c["pass_gt"],
            "pass_gate_pct": _pct(c["pass_gt"], c["n_gt"]),
            "flagged_pct": _pct(c["flag_gt"], c["n_gt"]),
            "pass_gate_genotype_concordance_pct": _pct(c["pass_exact"], c["pass_gt"]),
            "pass_gate_genotype_ci95": list(cluster_bootstrap_ci(cl["t2_pass"])),
            "pass_gate_allele_concordance_pct": _pct(c["pass_al_match"], c["pass_al"]),
            "flagged_n": c["flag_gt"],
            "flagged_genotype_concordance_pct": _pct(c["flag_exact"], c["flag_gt"]),
        }

    per_locus_csv_rows = []
    per_marker_out = {}
    for mk in panel.markers:
        c = per_mk_150[mk.name]
        gt_ci = _wilson_ci(c["gt_exact"], c["n_gt"])
        per_marker_out[mk.name] = {
            "dye": mk.dye,
            "n_gt": c["n_gt"],
            "gt_concordance_pct": _pct(c["gt_exact"], c["n_gt"]),
            "gt_ci95": list(gt_ci),
            "al_concordance_pct": _pct(c["al_match"], c["n_al"]),
            "pass_gate_pct": _pct(c["pass_gt"], c["n_gt"]),
            "flagged_pct": _pct(c["flag_gt"], c["n_gt"]),
            "pass_gt_concordance_pct": _pct(c["pass_exact"], c["pass_gt"]),
            "offbin_pct": _pct(c["offbin_n"], c["n_gt"]),
        }
        per_locus_csv_rows.append(
            {
                "study": "lasala2020_turtles_developmental",
                "marker": mk.name,
                "dye": mk.dye,
                "repeat": 4,
                "n_genotypes": c["n_gt"],
                "gt_concordance_pct": _pct(c["gt_exact"], c["n_gt"]),
                "gt_ci95_lo": gt_ci[0],
                "gt_ci95_hi": gt_ci[1],
                "allele_concordance_pct": _pct(c["al_match"], c["n_al"]),
                "pass_gate_pct": _pct(c["pass_gt"], c["n_gt"]),
                "flagged_pct": _pct(c["flag_gt"], c["n_gt"]),
                "pass_gt_concordance_pct": _pct(c["pass_exact"], c["pass_gt"]),
                "offbin_pct": _pct(c["offbin_n"], c["n_gt"]),
                "novel_allele_n": 0,
            }
        )

    res = {
        "evaluation_type": "developmental",
        "evaluation_note": (
            "Single-family developmental dataset (mother + 36 hatchlings; Lasala et al., 2020). "
            "Nominal allele bins are derived directly from the llz526*.txt genotypes of the same 37 animals "
            "and algorithm settings were inspected during development prior to the v0.4.0 freeze; excluded from "
            "head-to-head peer benchmarking and reported strictly as a developmental diagnostic. "
            "Confidence intervals use whole-individual clustered bootstrap resampling (B=2,000, n=37 individuals)."
        ),
        "n_individuals": len(raw_traces),
        "n_markers": 7,
        "tier1_nominal_150rfu": {
            "n_genotypes": t1_150["n_gt"],
            "genotype_concordance_pct": _pct(t1_150["gt_exact"], t1_150["n_gt"]),
            "genotype_ci95": list(cluster_bootstrap_ci(cl_150["t1_gt"])),
            "allele_concordance_pct": _pct(t1_150["al_match"], t1_150["n_al"]),
            "offbin_pct": _pct(t1_150["offbin_n"], t1_150["n_gt"]),
        },
        "tier2_mobility_offset_150rfu": _pack_t2(t2_150, cl_150),
        "tier2_shipped_default_50rfu": _pack_t2(t2_def, cl_def),
        "tier2_ablation_rolling_min_150rfu": _pack_t2(t2_rm, cl_rm),
        "per_marker": per_marker_out,
        "discordance_taxonomy": dict(disc_150.most_common()),
    }
    t2m = res["tier2_mobility_offset_150rfu"]
    t2d = res["tier2_shipped_default_50rfu"]
    t2r = res["tier2_ablation_rolling_min_150rfu"]
    print(
        f"  Tier 1 (Nominal, 150 RFU):     GT={res['tier1_nominal_150rfu']['genotype_concordance_pct']}% | "
        f"Allele={res['tier1_nominal_150rfu']['allele_concordance_pct']}% (n={t1_150['n_gt']})"
    )
    print(
        f"  Tier 2 (+Offset, 150 RFU PP):  GT={t2m['genotype_concordance_pct']}% "
        f"(95% CI {t2m['genotype_ci95'][0]}–{t2m['genotype_ci95'][1]}%) | "
        f"Allele={t2m['allele_concordance_pct']}% | GQ>=0.75 ({t2m['pass_gate_pct']}%): "
        f"GT={t2m['pass_gate_genotype_concordance_pct']}%, Allele={t2m['pass_gate_allele_concordance_pct']}%"
    )
    print(
        f"  Tier 2 Shipped Default (50 RFU): GT={t2d['genotype_concordance_pct']}% | "
        f"GQ>=0.75 ({t2d['pass_gate_pct']}%): GT={t2d['pass_gate_genotype_concordance_pct']}%"
    )
    print(
        f"  Tier 2 Ablation (150 RFU RM):    GT={t2r['genotype_concordance_pct']}% | "
        f"GQ>=0.75 ({t2r['pass_gate_pct']}%): GT={t2r['pass_gate_genotype_concordance_pct']}%"
    )
    return res, per_locus_csv_rows


# -------------------------------------------- Pillar 3B & 5A: Poelchau 2012 AFLP
def benchmark_poelchau_aflp() -> dict:
    """Preliminary/experimental dominant AFLP binary scoring on Bursera simaruba trees & replicate pairs."""
    print("\n=== Pillar 3B & 5A: Poelchau & Hamrick (2012) B. simaruba AFLP (Preliminary / Experimental) ===")
    ds_dir = DATA_ROOT / "poelchau2012_trees_aflp"
    rows = _read_xlsx_sheet(ds_dir / "aflp_profiles_by_species_genalex.xlsx", sheet_index=1)
    locus_names = rows[2][2:]
    dye_map = {"fam": "blue", "hex": "green", "ned": "yellow"}
    loci_by_dye: Dict[str, List[Tuple[int, str, float]]] = defaultdict(list)
    for col_i, col_name in enumerate(locus_names):
        parts = col_name.strip().lower().split("_")
        if len(parts) == 2 and parts[0] in dye_map:
            try:
                bp = float(parts[1])
                loci_by_dye[dye_map[parts[0]]].append((col_i, col_name.strip(), bp))
            except ValueError:
                pass

    markers = []
    for dye in ("blue", "green", "yellow"):
        loci = loci_by_dye[dye]
        if not loci:
            continue
        bps = [x[2] for x in loci]
        bins = [Bin(name, bp, 0.65, 0.65) for _, name, bp in loci]
        markers.append(Marker(f"AFLP_{dye}", dye, min(bps) - 5.0, max(bps) + 5.0, repeat=1, bins=bins))
    panel = Panel("B_simaruba_AFLP", "AFLP", markers=markers)

    meth = AnalysisMethod(
        name="AFLP_Presence_Absence",
        calling_mode="aflp",
        crosstalk_mode="enhanced",
        baseline_method="rolling_min",
        min_height={d: 80.0 for d in ("blue", "green", "yellow", "red", "orange", "purple")},
        stutter_filter=False,
        plus_a_filter=False,
    )
    std23 = BUILTIN_SIZE_STANDARDS["Standard_500_23frag_Red"]

    truth_aflp: Dict[str, List[int]] = {}
    for r in rows[3:]:
        if not r or not r[0].strip():
            continue
        ind = r[0].strip()
        vals = [1 if (2 + i < len(r) and r[2 + i].strip() == "1") else 0 for i in range(len(locus_names))]
        truth_aflp[ind] = vals

    fsas = _iter_traces(ds_dir / "extracted", ".fsa")
    primary_by_ind: Dict[str, Path] = {}
    rep_by_ind: Dict[str, Path] = {}
    for fp in fsas:
        m = re.search(r"(BUSI[0-9-]+)", fp.name)
        if not m:
            continue
        ind = m.group(1)
        if "_rep_" in fp.name.lower():
            rep_by_ind[ind] = fp
        elif ind not in primary_by_ind:
            primary_by_ind[ind] = fp

    def _score_binary(fp: Path) -> Optional[set]:
        af = AbifFile(str(fp))
        ana = analyse_traces(af.traces(), 3, std23, meth, panel=panel, offscale=af.offscale_scans())
        if not ana.sizing.ok or ana.sizing.sq < 0.75:
            return None
        present = set()
        for mk in panel.markers:
            mc = ana.calls.get(mk.name)
            if mc:
                for al in mc.alleles:
                    if al.allele and al.allele != "?":
                        present.add(al.allele)
        return present

    tp = tn = fp_cnt = fn = 0
    n_trees_scored = 0
    scored_primary: Dict[str, set] = {}
    tree_clusters: Dict[str, Tuple[int, int]] = {}
    for ind, fp in sorted(primary_by_ind.items()):
        if ind not in truth_aflp:
            continue
        present = _score_binary(fp)
        if present is None:
            continue
        scored_primary[ind] = present
        n_trees_scored += 1
        tvec = truth_aflp[ind]
        t_agree = 0
        for i, lname in enumerate(locus_names):
            pred = 1 if lname in present else 0
            obs = tvec[i]
            if pred == 1 and obs == 1:
                tp += 1
                t_agree += 1
            elif pred == 0 and obs == 0:
                tn += 1
                t_agree += 1
            elif pred == 1 and obs == 0:
                fp_cnt += 1
            else:
                fn += 1
        tree_clusters[ind] = (t_agree, len(locus_names))

    rep_pairs = 0
    rep_agree = 0
    rep_total = 0
    jaccards = []
    rep_clusters: Dict[str, Tuple[int, int]] = {}
    for ind, rep_fp in sorted(rep_by_ind.items()):
        if ind not in scored_primary:
            continue
        p_set = scored_primary[ind]
        r_set = _score_binary(rep_fp)
        if r_set is None:
            continue
        rep_pairs += 1
        p_ag = 0
        for lname in locus_names:
            rep_total += 1
            if (lname in p_set) == (lname in r_set):
                rep_agree += 1
                p_ag += 1
        rep_clusters[ind] = (p_ag, len(locus_names))
        union = len(p_set | r_set)
        if union > 0:
            jaccards.append(len(p_set & r_set) / union)

    tot = tp + tn + fp_cnt + fn
    acc = _pct(tp + tn, tot)
    sens = _pct(tp, tp + fn)
    spec = _pct(tn, tn + fp_cnt)
    prec = _pct(tp, tp + fp_cnt)
    f1 = round(2.0 * tp / max(2 * tp + fp_cnt + fn, 1) * 100.0, 2)
    po = (tp + tn) / max(tot, 1)
    pe = ((tp + fp_cnt) * (tp + fn) + (tn + fn) * (tn + fp_cnt)) / max(tot * tot, 1)
    kappa = round((po - pe) / max(1.0 - pe, 1e-9), 4)

    res = {
        "evaluation_status": "preliminary_experimental",
        "caveat": (
            "AFLP presence/absence scoring is preliminary/experimental and requires manual bin "
            "definition and locus-specific RFU threshold curation (no empirical AFLP bin-width "
            "optimization or per-locus normalization was applied here). Confidence intervals use "
            "whole-tree / whole-replicate-pair clustered bootstrap resampling (B=2,000)."
        ),
        "n_trees_scored": n_trees_scored,
        "n_loci": len(locus_names),
        "n_binary_calls": tot,
        "tp": tp,
        "tn": tn,
        "fp": fp_cnt,
        "fn": fn,
        "concordance_pct": acc,
        "concordance_ci95": list(cluster_bootstrap_ci(tree_clusters)),
        "sensitivity_pct": sens,
        "specificity_pct": spec,
        "precision_pct": prec,
        "f1_pct": f1,
        "cohens_kappa": kappa,
        "technical_replicates": {
            "n_pairs": rep_pairs,
            "n_binary_comparisons": rep_total,
            "binary_repeatability_pct": _pct(rep_agree, rep_total),
            "binary_repeatability_ci95": list(cluster_bootstrap_ci(rep_clusters)),
            "mismatch_error_pct": round(100.0 - _pct(rep_agree, rep_total), 2),
            "median_jaccard": round(float(np.median(jaccards)), 4) if jaccards else 0.0,
        },
    }
    print(
        f"  Preliminary AFLP concordance ({n_trees_scored} trees x {len(locus_names)} loci = {tot:,} calls): "
        f"acc={acc}%, sens={sens}%, spec={spec}%, F1={f1}%, kappa={kappa:.4f}"
    )
    print(
        f"  Technical replicates ({rep_pairs} pairs): repeatability={res['technical_replicates']['binary_repeatability_pct']}% "
        f"(mismatch error={res['technical_replicates']['mismatch_error_pct']}%, Jaccard={res['technical_replicates']['median_jaccard']:.4f})"
    )
    return res


# ------------------------------------ Pillar 3C & 5B: Kuesters 2025 pooledpeaks
def benchmark_pooledpeaks() -> dict:
    """Technical replicate sizing SD across 2012 (Model 3730) & 2022 (SeqStudio) + software-to-software freq agreement."""
    print("\n=== Pillar 3C & 5B: Kuesters et al. (2025) pooledpeaks Replicates & Software Agreement ===")
    ds_dir = DATA_ROOT / "kuesters2025_pooledpeaks"
    std600 = BUILTIN_SIZE_STANDARDS["Standard_600_Orange"]
    fsas = sorted(ds_dir.glob("*.fsa"))

    pairs = [
        ("2012_23.2", "23.2a_I_A01_2012-07-18.fsa", "23.2b_I_A07_2012-07-18.fsa"),
        ("2012_30.3", "30.3a_I_B01_2012-07-18.fsa", "30.3b_I_B07_2012-07-18.fsa"),
        ("2012_33.1", "33.1a_I_C01_2012-07-18.fsa", "33.1b_I_C07_2012-07-18.fsa"),
        ("2022_Shaem.1", "Multiplex_set_I_Shaem.1a_1_Sample_20221028_215632.fsa", "Multiplex_set_I_Shaem.1b_1_Sample_20221028_232301.fsa"),
        ("2022_Shaem.3", "Multiplex_set_I_Shaem.3a_2_Sample_20221028_215633.fsa", "Multiplex_set_I_Shaem.3b_2_Sample_20221028_232302.fsa"),
        ("2022_Shaem.4", "Multiplex_set_I_Shaem.4a_3_Sample_20221028_215634.fsa", "Multiplex_set_I_Shaem.4b_3_Sample_20221028_232303.fsa"),
    ]

    def _pair_sd(ds: List[float]) -> float:
        return round(float(np.sqrt(np.mean(np.square(ds)) / 2.0)), 4) if ds else 0.0

    total_peaks_a = 0
    all_min_dists: List[Tuple[str, float]] = []
    peak_cache = {}
    for label, fa, fb in pairs:
        pa, pb = ds_dir / fa, ds_dir / fb
        siga = preprocess(AbifFile(str(pa)).traces())
        sigb = preprocess(AbifFile(str(pb)).traces())
        cala = size_sample(siga, 4, std600).calibrator()
        calb = size_sample(sigb, 4, std600).calibrator()
        peak_cache[label] = (siga, cala, sigb, calb)
        for ch in range(4):
            pka = find_trace_peaks(siga[ch], min_height=250.0)
            pkb = find_trace_peaks(sigb[ch], min_height=250.0)
            bpa = cala.size(pka.scan)
            bpb = calb.size(pkb.scan)
            bpa = bpa[np.isfinite(bpa) & (bpa >= 80) & (bpa <= 500)]
            bpb = bpb[np.isfinite(bpb) & (bpb >= 80) & (bpb <= 500)]
            total_peaks_a += len(bpa)
            if len(bpa) == 0 or len(bpb) == 0:
                continue
            for va in bpa:
                d = float(np.min(np.abs(bpb - va)))
                all_min_dists.append((label, d))

    cutoffs = {}
    for cut in (0.8, 1.0):
        d_all = [d for _, d in all_min_dists if d <= cut]
        d_2012 = [d for lbl, d in all_min_dists if d <= cut and lbl.startswith("2012")]
        d_2022 = [d for lbl, d in all_min_dists if d <= cut and lbl.startswith("2022")]
        cutoffs[f"{cut:.1f}_bp"] = {
            "cutoff_bp": cut,
            "n_total_peaks_rep_a": total_peaks_a,
            "n_matched_shared_peaks": len(d_all),
            "matched_pct_of_rep_a": _pct(len(d_all), total_peaks_a),
            "median_abs_diff_bp": round(float(np.median(d_all)), 4) if d_all else 0.0,
            "overall_replicate_sd_bp": _pair_sd(d_all),
            "run2012_3730_sd_bp": _pair_sd(d_2012),
            "run2022_seqstudio_sd_bp": _pair_sd(d_2022),
        }

    # Software-to-software allele-frequency agreement on Shae_10 (proof of concept, n = 15 points)
    mf_lines = (ds_dir / "Multiplex_frequencies.txt").read_text(errors="replace").splitlines()
    pub_shae10: Dict[str, Dict[int, float]] = {"Shaem.1": {}, "Shaem.3": {}, "Shaem.4": {}}
    in_shae10 = False
    for ln in mf_lines[1:]:
        parts = ln.split("\t")
        if len(parts) < 5:
            continue
        key = parts[1].strip()
        if key == "Shae_10":
            in_shae10 = True
            continue
        if in_shae10:
            if parts[2].strip() == "NA":
                break
            if key == "n":
                continue
            try:
                bp_int = int(float(key))
                pub_shae10["Shaem.1"][bp_int] = float(parts[2])
                pub_shae10["Shaem.3"][bp_int] = float(parts[3])
                pub_shae10["Shaem.4"][bp_int] = float(parts[4])
            except ValueError:
                pass

    pub_vec, obs_vec = [], []
    for sample_key in ("Shaem.1", "Shaem.3", "Shaem.4"):
        siga, cala, sigb, calb = peak_cache[f"2022_{sample_key}"]
        al_heights: Dict[int, List[float]] = defaultdict(list)
        for sig, cal in ((siga, cala), (sigb, calb)):
            pk = find_trace_peaks(sig[0], min_height=100.0)
            bps = cal.size(pk.scan)
            ok = np.isfinite(bps) & (bps >= 170) & (bps <= 205)
            for bp_int in pub_shae10[sample_key]:
                if bp_int < 170 or bp_int > 205:
                    continue
                mask = ok & (np.abs((bps + 0.6) - bp_int) <= 1.2)
                al_heights[bp_int].append(float(pk.height[mask].max()) if np.any(mask) else 0.0)
        mean_h = {k: float(np.mean(v)) for k, v in al_heights.items()}
        tot_h = sum(mean_h.values()) or 1.0
        for bp_int, pf in sorted(pub_shae10[sample_key].items()):
            if 170 <= bp_int <= 205:
                pub_vec.append(pf)
                obs_vec.append(mean_h.get(bp_int, 0.0) / tot_h)

    r_corr = float(np.corrcoef(pub_vec, obs_vec)[0, 1]) if len(pub_vec) >= 3 else 0.0
    mae_freq = float(np.mean(np.abs(np.asarray(pub_vec) - np.asarray(obs_vec)))) if pub_vec else 0.0

    c08 = cutoffs["0.8_bp"]
    c10 = cutoffs["1.0_bp"]
    res = {
        "n_files": len(fsas),
        "n_replicate_pairs": len(pairs),
        "instruments": {"run2012": "Model 3730", "run2022": "SeqStudio (ABIF MODL 3200)"},
        "cutoff_sensitivity": cutoffs,
        "n_matched_shared_peaks": c08["n_matched_shared_peaks"],
        "n_total_peaks_rep_a": total_peaks_a,
        "overall_replicate_median_abs_diff_bp": c08["median_abs_diff_bp"],
        "overall_replicate_sd_bp": c08["overall_replicate_sd_bp"],
        "run2012_3730_sd_bp": c08["run2012_3730_sd_bp"],
        "run2022_seqstudio_sd_bp": c08["run2022_seqstudio_sd_bp"],
        "software_agreement_note": (
            "Software-to-software allele-frequency agreement (proof of concept comparing "
            "FragmentMapper peak-height ratios vs. published pooledpeaks R package output on Shae_10)."
        ),
        "pooled_shae10_allele_freq_pearson_r": round(r_corr, 4),
        "pooled_shae10_allele_freq_mae": round(mae_freq, 4),
        "pooled_shae10_n_allele_points": len(pub_vec),
    }
    print(
        f"  6 Replicate Pairs (rep-a total={total_peaks_a}): "
        f"<=0.8 bp: {c08['n_matched_shared_peaks']}/{total_peaks_a} ({c08['matched_pct_of_rep_a']:.1f}%), "
        f"med={c08['median_abs_diff_bp']:.4f} bp, SD={c08['overall_replicate_sd_bp']:.4f} bp "
        f"(2012 3730: {c08['run2012_3730_sd_bp']:.4f}, 2022 SeqStudio: {c08['run2022_seqstudio_sd_bp']:.4f})"
    )
    print(
        f"    <=1.0 bp: {c10['n_matched_shared_peaks']}/{total_peaks_a} ({c10['matched_pct_of_rep_a']:.1f}%), "
        f"med={c10['median_abs_diff_bp']:.4f} bp, SD={c10['overall_replicate_sd_bp']:.4f} bp"
    )
    print(
        f"  Software-to-software pooled frequency agreement (Shae_10, n={len(pub_vec)}): r = {r_corr:.4f}, MAE = {mae_freq:.4f}"
    )
    return res


# -------------------------------------------- Pillar 6B: Real Disk Indexing + SQLite Scaling
def benchmark_sqlite_scalability() -> dict:
    """Measure real .fsa disk-read + SHA-1 indexing separately from synthetic 1k-100k SQLite scaling."""
    print("\n=== Pillar 6B: Real .fsa Disk Indexing & Synthetic 1k->100k SQLite Archive Scalability ===")

    # Part A: Real .fsa disk read + ABIF parse + SHA-1 hashing via Archive.import_folder()
    pigs_folder = DATA_ROOT / "banayo2023_pigs" / "extracted"
    with tempfile.TemporaryDirectory(prefix="fm_real_idx_") as tmp_real:
        real_db = os.path.join(tmp_real, "real_index.sqlite")
        ar_real = Archive(real_db)
        t_r0 = time.perf_counter()
        imp_stats = ar_real.import_folder(str(pigs_folder))
        dt_real = time.perf_counter() - t_r0
        added = int(imp_stats.get("added", 0))
        skipped = int(imp_stats.get("duplicate", 0))
        n_errs = int(imp_stats.get("error", 0))
        real_db_mb = os.path.getsize(real_db) / (1024 * 1024)
        real_indexing = {
            "source": "banayo2023_pigs (real .fsa disk read + ABIF header parse + SHA-1 hash + SQLite insert)",
            "n_files_indexed": added,
            "n_skipped": skipped,
            "n_errors": n_errs,
            "wall_sec": round(dt_real, 2),
            "files_per_sec": round(added / max(dt_real, 1e-6), 1),
            "db_size_mb": round(real_db_mb, 2),
        }
        print(
            f"  Real .fsa disk indexing: {added:,} files in {dt_real:.2f}s "
            f"({real_indexing['files_per_sec']:.1f} files/s, DB={real_db_mb:.2f} MB)"
        )

    # Part B: Synthetic SQLite metadata batch insert & indexed multi-facet query latency (1k -> 100k)
    scales = [1_000, 10_000, 50_000, 100_000]
    rows_out = []
    with tempfile.TemporaryDirectory(prefix="fm_bench_") as tmpdir:
        db_path = os.path.join(tmpdir, "scale.sqlite")
        ar = Archive(db_path)
        pid = ar.create_project("Scale_Bench")
        cur_n = 0
        markers = [f"SSR_{k:02d}" for k in range(1, 9)]
        runs = [f"Run_2026_Plate{k:03d}" for k in range(1, 101)]

        for target in scales:
            to_add = target - cur_n
            t_ins0 = time.perf_counter()
            s_rows = []
            ps_rows = []
            c_rows = []
            for idx in range(cur_n + 1, target + 1):
                well = f"{chr(65 + (idx % 8))}{(idx % 12) + 1:02d}"
                rname = runs[idx % len(runs)]
                fname = f"Sample_{idx:06d}_{well}.fsa"
                sname = f"Pop{(idx % 20) + 1:02d}_Ind{idx:06d}"
                s_rows.append(
                    (
                        f"/archive/{rname}/{fname}",
                        fname,
                        sname,
                        well,
                        rname,
                        "2026-06-01T12:00:00",
                        "3730xl",
                        "3730",
                        "G5",
                        "500_Orange",
                        '["6-FAM","VIC","NED","PET","Orange"]',
                        5,
                        6000,
                        f"sha1_{idx:08d}",
                        "2026-06-01T12:05:00",
                    )
                )
                ps_rows.append(
                    (pid, idx, "Sample", "BenchPanel", "Standard_500_Orange", "Default", "pass", "", 0, "cfg0")
                )
                m0 = markers[idx % len(markers)]
                al1 = 120 + 2 * (idx % 15)
                al2 = al1 + 2 * ((idx // 7) % 6)
                flags = "OB" if (idx % 37 == 0) else ("HB" if (idx % 29 == 0) else "")
                gq = 0.55 if flags else 0.96
                c_rows.append(
                    (pid, idx, m0, "BenchPanel", "blue", f"{al1}/{al2}", gq, flags, 0, "", "{}", "cfg0")
                )

            with ar.con:
                ar.con.executemany(
                    "INSERT INTO samples (path,file_name,sample_name,well,run_name,run_start,"
                    "instrument,model,dye_set,size_standard_tag,dye_names,n_dyes,n_scans,sha1,imported_at) "
                    "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                    s_rows,
                )
                ar.con.executemany(
                    "INSERT INTO project_samples (project_id,sample_id,sample_type,panel,"
                    "size_standard,method,status,sizing_json,reviewed,config_hash) "
                    "VALUES (?,?,?,?,?,?,?,?,?,?)",
                    ps_rows,
                )
                ar.con.executemany(
                    "INSERT INTO calls (project_id,sample_id,marker,panel,dye,alleles,"
                    "gq,flags,edited,comment,call_json,config_hash) "
                    "VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
                    c_rows,
                )
            dt_ins = time.perf_counter() - t_ins0
            cur_n = target
            db_mb = os.path.getsize(db_path) / (1024 * 1024)

            q_lat_ms = []
            queries = [
                {"text": "Pop05", "limit": 200},
                {"marker": "SSR_03", "call_filter": "offbin", "limit": 200},
                {"marker": "SSR_01", "allele": "124-130", "limit": 200},
                {"run_name": "Run_2026_Plate010", "limit": 200},
                {"text": "Ind00050", "call_filter": "flagged", "limit": 200},
            ]
            for _ in range(3):
                for q in queries:
                    t_q0 = time.perf_counter()
                    _ = ar.search_samples(**q)
                    q_lat_ms.append((time.perf_counter() - t_q0) * 1000.0)

            rec = {
                "n_samples": target,
                "batch_added": to_add,
                "batch_insert_sec": round(dt_ins, 3),
                "metadata_insert_rate_per_sec": round(to_add / max(dt_ins, 1e-6), 0),
                "db_size_mb": round(db_mb, 2),
                "query_p50_ms": round(float(np.median(q_lat_ms)), 2),
                "query_p95_ms": round(float(np.percentile(q_lat_ms, 95)), 2),
            }
            rows_out.append(rec)
            print(
                f"  Synthetic metadata n={target:7,d} | +{to_add:6,d} in {dt_ins:5.2f}s ({rec['metadata_insert_rate_per_sec']:,.0f}/s) | "
                f"DB={db_mb:5.2f} MB | search p50={rec['query_p50_ms']:5.2f} ms, p95={rec['query_p95_ms']:5.2f} ms"
            )
    return {"real_disk_indexing": real_indexing, "synthetic_scales": rows_out}


# -------------------------------------------- Publication-Style Light-Background Figure
def render_validation_figure(summary: dict, out_path: Path) -> None:
    """Render a caption-ready 2x2 light-background publication figure (300 DPI, Okabe-Ito, no baked-in title)."""
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtCore import QPointF, QRectF, Qt
    from PySide6.QtGui import QColor, QFont, QImage, QPainter, QPainterPath, QPen
    from PySide6.QtWidgets import QApplication

    app = QApplication.instance() or QApplication(sys.argv[:1])
    _ = app

    W, H = 2000, 1220
    img = QImage(W, H, QImage.Format_ARGB32)
    img.fill(QColor("#FFFFFF"))

    p = QPainter(img)
    p.setRenderHint(QPainter.Antialiasing, True)
    p.setRenderHint(QPainter.TextAntialiasing, True)

    bg_card = QColor("#FFFFFF")
    bg_track = QColor("#F1F5F9")
    border_c = QColor("#CBD5E1")
    grid_c = QColor("#E2E8F0")
    txt_main = QColor("#0F172A")
    txt_muted = QColor("#475569")

    col_green = QColor("#009E73")
    col_blue = QColor("#0072B2")
    col_sky = QColor("#56B4E9")
    col_orange = QColor("#E69F00")
    col_vermil = QColor("#D55E00")
    col_purple = QColor("#CC79A7")

    fam = "Helvetica Neue" if sys.platform == "darwin" else "DejaVu Sans"

    def _font(sz: float, bold: bool = False) -> QFont:
        f = QFont(fam)
        f.setPointSizeF(sz)
        f.setBold(bold)
        return f

    # Caption-ready layout: NO baked-in figure title or subtitle; crisp panel tags (A-D) only
    margin = 36
    gap = 26
    top_y = 32
    cw = (W - 2 * margin - gap) / 2.0
    ch = (H - top_y - margin - gap) / 2.0
    cards = [
        QRectF(margin, top_y, cw, ch),
        QRectF(margin + cw + gap, top_y, cw, ch),
        QRectF(margin, top_y + ch + gap, cw, ch),
        QRectF(margin + cw + gap, top_y + ch + gap, cw, ch),
    ]

    def draw_card(rect: QRectF, tag: str, label: str) -> QRectF:
        p.setPen(QPen(border_c, 1.3))
        p.setBrush(bg_card)
        p.drawRoundedRect(rect, 8, 8)
        p.setPen(txt_main)
        p.setFont(_font(15, bold=True))
        p.drawText(QRectF(rect.x() + 20, rect.y() + 14, 28, 26), Qt.AlignLeft | Qt.AlignVCenter, tag)
        p.setFont(_font(12.5, bold=True))
        p.drawText(QRectF(rect.x() + 48, rect.y() + 14, rect.width() - 68, 26), Qt.AlignLeft | Qt.AlignVCenter, label)
        return QRectF(rect.x() + 22, rect.y() + 54, rect.width() - 44, rect.height() - 72)

    tot = summary["calibration"]["totals"]

    # ---------------- Panel A: Auto-Calibration Pass Rate across 6 Datasets
    inner_a = draw_card(
        cards[0],
        "A",
        f"Automated Size-Standard Calibration (n = {tot['n_files']:,} .fsa traces; overall {tot['pass_sq75_pct']:.2f}%)",
    )
    short_names = {
        "banayo2023_pigs": "Banayo et al. 2023 (400HD-R, n=1,518)",
        "florida_turtles_2013_2015": "Lasala et al. 2018 (500-O, n=929)",
        "florida_turtles_2016_repeats": "Lasala et al. 2020 (500-O, n=611)",
        "plukenetia_aflp": "Vašek et al. 2017 (310, 600-O, n=852)",
        "poelchau2012_trees_aflp": "Poelchau & Hamrick 2012 (500-R, n=860)",
        "kuesters2025_pooledpeaks": "Kuesters et al. 2025 (600-O, n=12)",
    }
    studies = summary["calibration"]["studies"]
    row_h = (inner_a.height() - 26) / len(studies)
    lbl_w = 304
    bar_x0 = inner_a.x() + lbl_w
    bar_w_max = inner_a.width() - lbl_w - 72
    for gx_pct in (0, 25, 50, 75, 100):
        gx = bar_x0 + bar_w_max * (gx_pct / 100.0)
        p.setPen(QPen(grid_c, 1.0, Qt.DashLine))
        p.drawLine(QPointF(gx, inner_a.y()), QPointF(gx, inner_a.bottom() - 24))
        p.setPen(txt_muted)
        p.setFont(_font(9.5))
        p.drawText(QRectF(gx - 24, inner_a.bottom() - 20, 48, 18), Qt.AlignCenter, f"{gx_pct}%")

    for i, st in enumerate(studies):
        cy = inner_a.y() + i * row_h + (row_h - 28) * 0.5
        bh = min(28.0, row_h * 0.56)
        p.setPen(txt_main)
        p.setFont(_font(10.5))
        p.drawText(
            QRectF(inner_a.x(), cy, lbl_w - 10, bh),
            Qt.AlignRight | Qt.AlignVCenter,
            short_names.get(st["slug"], st["slug"]),
        )
        p.setPen(Qt.NoPen)
        p.setBrush(bg_track)
        p.drawRoundedRect(QRectF(bar_x0, cy, bar_w_max, bh), 4, 4)
        val = st["pass_sq75_pct"]
        col = col_green if val >= 98.0 else col_blue
        p.setBrush(col)
        p.drawRoundedRect(QRectF(bar_x0, cy, bar_w_max * (val / 100.0), bh), 4, 4)
        p.setPen(txt_main)
        p.setFont(_font(10.8, bold=True))
        p.drawText(QRectF(bar_x0 + bar_w_max + 8, cy, 62, bh), Qt.AlignLeft | Qt.AlignVCenter, f"{val:.1f}%")

    # ---------------- Panel B: Sizing Algorithm LOO Precision
    loo = summary["calibration"]["loo_algorithms_overall"]
    n_loo = loo["local_southern"]["n_traces"]
    inner_b = draw_card(
        cards[1],
        "B",
        f"Interior Ladder LOO Error (|Δbp|, n = {n_loo:,} calibrated traces)",
    )
    meth_order = [
        ("local_southern", "Local Southern", col_green),
        ("cubic_spline", "Cubic Spline", col_blue),
        ("poly3", "3rd-Order Poly", col_orange),
        ("poly2", "2nd-Order Poly", col_vermil),
    ]
    max_bp = max(loo[m]["p95_bp"] for m, _, _ in meth_order) * 1.18
    bx_left = inner_b.x() + 62
    bx_w = inner_b.width() - 80
    by_top = inner_b.y() + 18
    by_h = inner_b.height() - 62
    for tick in np.linspace(0, round(max_bp, 1), 5):
        gy = by_top + by_h * (1.0 - tick / max_bp)
        p.setPen(QPen(grid_c, 1.0, Qt.DashLine))
        p.drawLine(QPointF(bx_left, gy), QPointF(bx_left + bx_w, gy))
        p.setPen(txt_muted)
        p.setFont(_font(9.5))
        p.drawText(QRectF(inner_b.x(), gy - 9, 54, 18), Qt.AlignRight | Qt.AlignVCenter, f"{tick:.2f} bp")

    group_w = bx_w / len(meth_order)
    for i, (mkey, mlabel, col) in enumerate(meth_order):
        cx = bx_left + (i + 0.5) * group_w
        bw = 44.0
        med_v = loo[mkey]["median_bp"]
        p95_v = loo[mkey]["p95_bp"]
        h_med = by_h * (med_v / max_bp)
        h_p95 = by_h * (p95_v / max_bp)
        p.setPen(Qt.NoPen)
        p.setBrush(col)
        p.drawRoundedRect(QRectF(cx - bw - 4, by_top + by_h - h_med, bw, h_med), 4, 4)
        col_dim = QColor(col)
        col_dim.setAlpha(105)
        p.setBrush(col_dim)
        p.drawRoundedRect(QRectF(cx + 4, by_top + by_h - h_p95, bw, h_p95), 4, 4)
        p.setPen(txt_main)
        p.setFont(_font(10, bold=True))
        p.drawText(QRectF(cx - bw - 14, by_top + by_h - h_med - 22, bw + 20, 18), Qt.AlignCenter, f"{med_v:.3f}")
        p.setPen(txt_muted)
        p.setFont(_font(9.5))
        p.drawText(QRectF(cx - 8, by_top + by_h - h_p95 - 22, bw + 24, 18), Qt.AlignCenter, f"P95: {p95_v:.2f}")
        p.setPen(txt_main)
        p.setFont(_font(11))
        p.drawText(QRectF(cx - group_w / 2, by_top + by_h + 10, group_w, 22), Qt.AlignCenter, mlabel)

    # Legend for Panel B
    p.setFont(_font(10))
    p.setBrush(col_green)
    p.setPen(Qt.NoPen)
    p.drawRoundedRect(QRectF(bx_left + bx_w - 224, inner_b.y() + 2, 13, 13), 3, 3)
    p.setPen(txt_muted)
    p.drawText(QRectF(bx_left + bx_w - 206, inner_b.y() - 1, 94, 20), Qt.AlignLeft | Qt.AlignVCenter, "Median |Δbp|")
    c_dim = QColor(col_green)
    c_dim.setAlpha(105)
    p.setBrush(c_dim)
    p.setPen(Qt.NoPen)
    p.drawRoundedRect(QRectF(bx_left + bx_w - 104, inner_b.y() + 2, 13, 13), 3, 3)
    p.setPen(txt_muted)
    p.drawText(QRectF(bx_left + bx_w - 86, inner_b.y() - 1, 82, 20), Qt.AlignLeft | Qt.AlignVCenter, "95th %ile")

    # ---------------- Panel C: Empirical Concordance & Repeatability (%)
    pigs = summary["banayo_pigs"]
    p_nest = pigs["tier3_nested_5x4_cv"]
    p_def = pigs["tier3_shipped_default_50rfu_1bp_rescue_autobins"]
    p_plt = pigs["plate_grouped_transfer_sensitivity"]
    turt = summary["florida_turtles_colony"]
    t_off = turt["tier2_mobility_offset_150rfu"]
    aflp = summary["poelchau_aflp"]
    pp = summary["pooledpeaks"]
    inner_c = draw_card(
        cards[2],
        "C",
        "Developmental Concordance & Technical Repeatability (%, clustered 95% CI)",
    )
    c_bars = [
        (f"Pigs Nested 5×4 CV (GQ≥0.75, {p_nest['pass_gate_pct']:.0f}%)", p_nest["pass_gate_genotype_concordance_pct"], p_nest["pass_gate_genotype_ci95"], col_green),
        ("Pigs Nested 5×4 CV (All Alleles)", p_nest["allele_concordance_pct"], p_nest["allele_ci95"], col_blue),
        ("Pigs Nested 5×4 CV (All Exact GT)", p_nest["genotype_concordance_pct"], p_nest["genotype_ci95"], col_sky),
        ("Pigs Shipped Default (+1-bp, auto_bins)", p_def["genotype_concordance_pct"], p_def["genotype_ci95"], col_sky),
        ("Pigs Plate-Transfer Sensitivity (Exact GT)", p_plt["genotype_concordance_pct"], p_plt["genotype_ci95"], col_orange),
        ("Pigs 25-Plate Anchors (Repeatability)", pigs["cross_plate_anchors"]["genotype_repeatability_pct"], None, col_green),
        ("Turtles 7-SSR Dev. (All Exact GT)", t_off["genotype_concordance_pct"], t_off["genotype_ci95"], col_blue),
        (f"B. simaruba Prelim. AFLP ({aflp['n_binary_calls'] // 1000}k 0/1)", aflp["concordance_pct"], aflp["concordance_ci95"], col_purple),
        (f"B. simaruba AFLP Reps ({aflp['technical_replicates']['n_pairs']} pairs)", aflp["technical_replicates"]["binary_repeatability_pct"], aflp["technical_replicates"]["binary_repeatability_ci95"], col_purple),
    ]
    callout_h = 34
    plot_h_c = inner_c.height() - callout_h - 24
    c_row_h = plot_h_c / len(c_bars)
    c_lbl_w = 300
    cx0 = inner_c.x() + c_lbl_w
    cw_max = inner_c.width() - c_lbl_w - 72
    for gx_pct in (0, 25, 50, 75, 100):
        gx = cx0 + cw_max * (gx_pct / 100.0)
        p.setPen(QPen(grid_c, 1.0, Qt.DashLine))
        p.drawLine(QPointF(gx, inner_c.y()), QPointF(gx, inner_c.y() + plot_h_c))
        p.setPen(txt_muted)
        p.setFont(_font(9.0))
        p.drawText(QRectF(gx - 20, inner_c.y() + plot_h_c + 2, 40, 16), Qt.AlignCenter, f"{gx_pct}%")
    for i, (lbl, val, ci, col) in enumerate(c_bars):
        cy = inner_c.y() + i * c_row_h + 2
        bh = min(20.0, c_row_h * 0.64)
        p.setPen(txt_main)
        p.setFont(_font(10.0))
        p.drawText(QRectF(inner_c.x(), cy, c_lbl_w - 10, bh), Qt.AlignRight | Qt.AlignVCenter, lbl)
        p.setPen(Qt.NoPen)
        p.setBrush(bg_track)
        p.drawRoundedRect(QRectF(cx0, cy, cw_max, bh), 4, 4)
        p.setBrush(col)
        p.drawRoundedRect(QRectF(cx0, cy, cw_max * (max(0.0, min(val, 100.0)) / 100.0), bh), 4, 4)
        if ci is not None and ci[1] > ci[0]:
            xlo = cx0 + cw_max * (max(0.0, min(ci[0], 100.0)) / 100.0)
            xhi = cx0 + cw_max * (max(0.0, min(ci[1], 100.0)) / 100.0)
            ym = cy + bh * 0.5
            p.setPen(QPen(txt_main, 1.3))
            p.drawLine(QPointF(xlo, ym), QPointF(xhi, ym))
            p.drawLine(QPointF(xlo, ym - 4), QPointF(xlo, ym + 4))
            p.drawLine(QPointF(xhi, ym - 4), QPointF(xhi, ym + 4))
        p.setPen(txt_main)
        p.setFont(_font(10.0, bold=True))
        p.drawText(QRectF(cx0 + cw_max + 8, cy, 62, bh), Qt.AlignLeft | Qt.AlignVCenter, f"{val:.1f}%")

    box_c = QRectF(inner_c.x(), inner_c.bottom() - callout_h + 2, inner_c.width(), callout_h - 4)
    p.setPen(QPen(border_c, 1.0))
    p.setBrush(QColor("#F8FAFC"))
    p.drawRoundedRect(box_c, 5, 5)
    p.setPen(txt_muted)
    p.setFont(_font(9.0))
    p.drawText(
        box_c.adjusted(10, 0, -10, 0),
        Qt.AlignLeft | Qt.AlignVCenter,
        f"Kuesters et al. 2025: rep. SD = {pp['overall_replicate_sd_bp']:.3f} bp "
        f"(3730: {pp['run2012_3730_sd_bp']:.3f}; SeqStudio: {pp['run2022_seqstudio_sd_bp']:.3f}) • "
        f"Shae_10 software agreement r = {pp['pooled_shae10_allele_freq_pearson_r']:.4f} (n={pp['pooled_shae10_n_allele_points']})",
    )

    # ---------------- Panel D: SQLite Archive Scalability (1k -> 100k) + Real .fsa Disk Indexing
    sq = summary["sqlite_scalability"]
    scales = sq["synthetic_scales"]
    ridx = sq["real_disk_indexing"]
    tp_bench = pigs["throughput_benchmark"]
    inner_d = draw_card(
        cards[3],
        "D",
        f"SQLite Archive Scaling (1k → 100k) · Disk Index {ridx['files_per_sec']:.0f}/s · Score {tp_bench['traces_per_sec']:.1f}/s",
    )
    dx_left = inner_d.x() + 64
    dx_w = inner_d.width() - 134
    dy_top = inner_d.y() + 26
    dy_h = inner_d.height() - 74
    max_ms = max(max(s["query_p95_ms"] for s in scales) * 1.28, 10.0)
    max_mb = max(s["db_size_mb"] for s in scales) * 1.25

    for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
        gy = dy_top + dy_h * (1.0 - frac)
        p.setPen(QPen(grid_c, 1.0, Qt.DashLine))
        p.drawLine(QPointF(dx_left, gy), QPointF(dx_left + dx_w, gy))
        p.setPen(col_blue)
        p.setFont(_font(9.5))
        p.drawText(QRectF(inner_d.x(), gy - 9, 58, 18), Qt.AlignRight | Qt.AlignVCenter, f"{max_ms * frac:.1f} ms")
        p.setPen(col_orange)
        p.drawText(QRectF(dx_left + dx_w + 8, gy - 9, 60, 18), Qt.AlignLeft | Qt.AlignVCenter, f"{max_mb * frac:.0f} MB")

    pts_p50, pts_p95 = [], []
    step_x = dx_w / max(len(scales) - 1, 1)
    for i, sc in enumerate(scales):
        px = dx_left + i * step_x
        bh_mb = dy_h * (sc["db_size_mb"] / max_mb)
        c_mb = QColor(col_orange)
        c_mb.setAlpha(75)
        p.setPen(Qt.NoPen)
        p.setBrush(c_mb)
        p.drawRoundedRect(QRectF(px - 22, dy_top + dy_h - bh_mb, 44, bh_mb), 4, 4)

        py50 = dy_top + dy_h * (1.0 - sc["query_p50_ms"] / max_ms)
        py95 = dy_top + dy_h * (1.0 - sc["query_p95_ms"] / max_ms)
        pts_p50.append(QPointF(px, py50))
        pts_p95.append(QPointF(px, py95))

        p.setPen(txt_main)
        p.setFont(_font(11, bold=True))
        p.drawText(QRectF(px - 40, dy_top + dy_h + 8, 80, 20), Qt.AlignCenter, f"{sc['n_samples'] // 1000}k")
        p.setPen(txt_muted)
        p.setFont(_font(9.5))
        p.drawText(QRectF(px - 45, dy_top + dy_h + 27, 90, 16), Qt.AlignCenter, f"{sc['db_size_mb']:.1f} MB")

    def draw_polyline(pts: List[QPointF], color: QColor, style=Qt.SolidLine):
        path = QPainterPath(pts[0])
        for pt in pts[1:]:
            path.lineTo(pt)
        p.setPen(QPen(color, 2.8, style))
        p.setBrush(Qt.NoBrush)
        p.drawPath(path)
        p.setBrush(color)
        for pt in pts:
            p.drawEllipse(pt, 5.0, 5.0)

    draw_polyline(pts_p95, col_vermil, Qt.DashLine)
    draw_polyline(pts_p50, col_blue, Qt.SolidLine)
    for idx_pt, (pt, sc) in enumerate(zip(pts_p50, scales)):
        p.setPen(col_blue)
        p.setFont(_font(9.5, bold=True))
        if idx_pt <= 1:
            p.drawText(QRectF(pt.x() + 10, pt.y() - 18, 62, 16), Qt.AlignLeft | Qt.AlignVCenter, f"{sc['query_p50_ms']:.2f} ms")
        else:
            p.drawText(QRectF(pt.x() - 36, pt.y() - 24, 72, 18), Qt.AlignCenter, f"{sc['query_p50_ms']:.1f} ms")
    for idx_pt, (pt95, sc) in enumerate(zip(pts_p95, scales)):
        if idx_pt >= 1:
            p.setPen(col_vermil)
            p.setFont(_font(9.5, bold=True))
            y_off = -26 if idx_pt == 1 else -24
            p.drawText(QRectF(pt95.x() - 44, pt95.y() + y_off, 88, 18), Qt.AlignCenter, f"{sc['query_p95_ms']:.1f} ms")

    lx = dx_left + 8
    ly = dy_top - 16
    for col, txt in ((col_blue, "Query p50 (ms)"), (col_vermil, "Query p95 (ms)"), (col_orange, "SQLite Size (MB)")):
        p.setBrush(col)
        p.setPen(Qt.NoPen)
        p.drawRoundedRect(QRectF(lx, ly, 12, 12), 3, 3)
        p.setPen(txt_muted)
        p.setFont(_font(9.8))
        p.drawText(QRectF(lx + 18, ly - 3, 120, 18), Qt.AlignLeft | Qt.AlignVCenter, txt)
        lx += 136

    p.end()
    img.setDotsPerMeterX(11811)
    img.setDotsPerMeterY(11811)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    img.save(str(out_path))
    print(f"\n==> Saved caption-ready light-background benchmark figure: {out_path}")


# -------------------------------------------- Markdown Report Writer
def write_markdown_report(summary: dict, out_path: Path) -> None:
    prov = summary.get("provenance", {})
    cal = summary["calibration"]
    tot = cal["totals"]
    pigs = summary["banayo_pigs"]
    p_nest = pigs["tier3_nested_5x4_cv"]
    p_120 = pigs["tier3_global_cv_120rfu_peak_preserving"]
    p_rm = pigs["tier3_global_cv_120rfu_rolling_min"]
    p_def_auto = pigs["tier3_shipped_default_50rfu_1bp_rescue_autobins"]
    p_def_065 = pigs["tier3_shipped_default_50rfu_1bp_rescue_065"]
    p_def_nores = pigs["tier3_shipped_default_50rfu_no_rescue_065"]
    p_plt = pigs["plate_grouped_transfer_sensitivity"]
    p_tests = pigs["paired_statistical_tests"]
    turt = summary["florida_turtles_colony"]
    t_off = turt["tier2_mobility_offset_150rfu"]
    t_def = turt["tier2_shipped_default_50rfu"]
    t_rm = turt["tier2_ablation_rolling_min_150rfu"]
    aflp = summary["poelchau_aflp"]
    pp = summary["pooledpeaks"]
    sq = summary["sqlite_scalability"]
    ridx = sq["real_disk_indexing"]
    mtrx = cal["abi310_mtrx_ablation"]
    hid = cal["encrypted_hid_check"]

    def _ci(pair) -> str:
        return f"({pair[0]:.2f}–{pair[1]:.2f}%)"

    def _fmt_p(pv: float) -> str:
        return "< 0.0001" if pv < 1e-4 else f"{pv:.4f}"

    lines = [
        f"# FragmentMapper v{__version__} — Reproducible Validation & Performance Report",
        "",
        f"Executed under frozen protocol [`benchmarks/PROTOCOL.md`](../PROTOCOL.md) "
        f"(Git commit `{prov.get('git_commit', 'unknown')[:12]}`, dirty=`{prov.get('git_dirty')}`, "
        f"protocol SHA-256 `{str(prov.get('protocol_sha256', ''))[:16]}`). "
        f"Datasets verified via `benchmarks/download_datasets.py --verify-only` against `benchmarks/dataset_manifest.sha256` "
        f"(**{tot['n_files']:,} publicly archived `.fsa` traces** across **{tot['n_datasets_fsa']} datasets from {tot['n_research_groups']} independent research groups**, plus **{hid['n_files']} encrypted ABIF v3.00 `.hid` robustness checks**).",
        "",
        "> **Scope & Developmental Disclosure:** All public datasets below were visible during v0.1.4–v0.3.0 algorithm development. "
        "Nested and grouped cross-validation cleanly evaluates bin learning and hyperparameter selection without fold leakage, "
        "while prospective validation of the frozen v0.4.0 software requires an unseen external dataset (planned separately). "
        "All genotyping and AFLP confidence intervals use clustered bootstrap resampling of whole individuals/trees (`B = 2,000`, `seed = 42`).",
        "",
        "Per-sample and per-locus audit tables are exported alongside this report in `benchmarks/results/pigs_cv_calls.csv`, `benchmarks/results/turtles_calls.csv`, and `benchmarks/results/per_locus_summary.csv`.",
        "",
        "## 1. Multi-Dataset ABIF Compatibility, EPT Telemetry & Automated Calibration",
        "",
        "| Dataset (DOI) | Assay / Instrument | Size Standard | Traces | Parsed | EPT | Pass (`SQ ≥ 0.75`) | Unified Pass (`LOO ≤ 1 bp`) | Median `SQ` | Median LOO `|Δbp|` | Speed |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for st in cal["studies"]:
        mod_str = "/".join(sorted(st["models"].keys()))
        loo_s = f"{st['loo_local_southern_median_bp']:.3f} bp" if st["loo_local_southern_median_bp"] is not None else "—"
        lines.append(
            f"| {st['label']} (`{st['doi']}`) | {st['assay']} ({mod_str}) | `{st['size_standard']}` | "
            f"{st['n_files']:,} | {st['parse_pct']:.1f}% | {st['ept_pct']:.1f}% | "
            f"**{st['n_pass_sq75']:,} / {st['n_files']:,} ({st['pass_sq75_pct']:.1f}%)** | "
            f"{st['pass_unified_pct']:.1f}% | {st['median_sq']:.3f} | {loo_s} | {st['traces_per_sec']:.1f} /s |"
        )
    lines.extend(
        [
            f"| **Total ({tot['n_datasets_fsa']} Datasets, {tot['n_research_groups']} Research Groups)** | **4 instrument models, 4- & 5-dye** | **4 standards** | "
            f"**{tot['n_files']:,}** | **{tot['parse_pct']:.1f}%** | **{tot['ept_pct']:.1f}%** | "
            f"**{tot['n_pass_sq75']:,} / {tot['n_files']:,} ({tot['pass_sq75_pct']:.2f}%)** {_ci(tot['pass_sq75_ci95'])} | "
            f"**{tot['pass_unified_pct']:.2f}%** | — | **{cal['loo_algorithms_overall']['local_southern']['median_bp']:.3f} bp** | **{tot['overall_traces_per_sec']:.1f} /s** |",
            "",
            f"- **Legacy Model 310 Multicomponent Deconvolution (`MTRX(4)`) Ablation** (Vašek et al., 2017, `n = {mtrx['n_tested']}` traces): without automatic `MTRX(4)` spectral deconvolution, calibration passed on **{mtrx['pass_without_mtrx_pct']:.1f}%** (`{mtrx['pass_without_mtrx']}/{mtrx['n_tested']}`); with automatic `MTRX(4)` deconvolution enabled in `AbifFile.traces()`, calibration increased to **{mtrx['pass_with_mtrx_pct']:.1f}%** (`{mtrx['pass_with_mtrx']}/{mtrx['n_tested']}`).",
            f"- **Encrypted ABIF v3.00 `.hid` Robustness Check** ({hid['source']}): **{hid['n_cleanly_detected_and_rejected']}/{hid['n_files']}** encrypted `.hid` files were cleanly detected (`data_kind=\"encrypted\"`) and rejected with a descriptive `ABIFError`.",
            "- **Blinded Ladder Peak-Identity Validation:** The algorithm-seeded 50-trace ladder ground-truth script used in v0.3.0 was removed in v0.4.0 to eliminate incorporation bias. Independent blinded manual ladder annotation and evaluation is supported via the standalone tool `benchmarks/annotate_ladders_blind.py` (which displays raw ladder fluorescence and unlabeled SciPy peak candidates without loading predictions from any tool).",
            "",
            "## 2. Internal Size-Standard Calibration Algorithm Precision (Interior LOO)",
            "",
            "Leave-one-out cross-validation of interior ladder fragments across all calibrated traces (`SQ ≥ 0.75`):",
            "",
            "| Calibration Method | Calibrated Traces | Median `|Δbp|` | IQR `|Δbp|` | 95th Percentile `|Δbp|` | Mean `|Δbp|` |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for m_name in SIZING_METHODS:
        d = cal["loo_algorithms_overall"][m_name]
        lines.append(
            f"| `{m_name}` | {d['n_traces']:,} | **{d['median_bp']:.4f} bp** | {d['iqr_bp']:.4f} bp | "
            f"{d['p95_bp']:.4f} bp | {d['mean_bp']:.4f} bp |"
        )

    lines.extend(
        [
            "",
            "## 3. Empirical Diploid Microsatellite Concordance vs. Published Reference Genotypes",
            "",
            "All calls are evaluated strictly: off-bin calls (`?`) are never dropped or duplicated into homozygotes (`120/?` is scored strictly discordant). All confidence intervals below are **95% whole-individual clustered bootstrap CIs** (`B = 2,000`).",
            "",
            "### 3A. Banayo et al. (2023) — Philippine Pigs (196 Individuals × 20 ISAG–FAO Dinucleotide SSRs, `10.5061/dryad.b8gtht7gg`)",
            "",
            f"> **Developmental CV Note:** {pigs['evaluation_note']}",
            "",
            "All 20 loci of each individual share one global 5-fold assignment (`seed = 42`). Allele catalogues, marker search bounds, and empirical bin positions are learned strictly from training folds (including Tier 1 and Tier 2). Shipped-default runs apply `apply_project_1bp_rescue` on isolated per-fold copies, matching the GUI and CLI.",
            "",
            "| Evaluation Tier / Preset | Held-Out Calls | Allele Concordance (Cluster 95% CI) | Exact Diploid GT Concordance (Cluster 95% CI) | `GQ ≥ 0.75` Pass Gate (Retained / Flagged) | Off-Bin `?` |",
            "|---|---:|---:|---:|---:|---:|",
            f"| Tier 1 — Leak-Free Training-Catalogue Nominal (`120 RFU`) | {pigs['tier1_leak_free_nominal']['n_genotypes']:,} | {pigs['tier1_leak_free_nominal']['allele_concordance_pct']:.2f}% {_ci(pigs['tier1_leak_free_nominal']['allele_ci95'])} | {pigs['tier1_leak_free_nominal']['genotype_concordance_pct']:.2f}% {_ci(pigs['tier1_leak_free_nominal']['genotype_ci95'])} | {pigs['tier1_leak_free_nominal']['pass_gate_genotype_concordance_pct']:.2f}% ({pigs['tier1_leak_free_nominal']['pass_gate_pct']:.1f}% / {pigs['tier1_leak_free_nominal']['flagged_pct']:.1f}%) | {pigs['tier1_leak_free_nominal']['offbin_pct']:.2f}% |",
            f"| Tier 2 — Leak-Free Test-Fold Unsupervised Offset (`120 RFU`) | {pigs['tier2_leak_free_unsupervised_offset']['n_genotypes']:,} | {pigs['tier2_leak_free_unsupervised_offset']['allele_concordance_pct']:.2f}% {_ci(pigs['tier2_leak_free_unsupervised_offset']['allele_ci95'])} | {pigs['tier2_leak_free_unsupervised_offset']['genotype_concordance_pct']:.2f}% {_ci(pigs['tier2_leak_free_unsupervised_offset']['genotype_ci95'])} | {pigs['tier2_leak_free_unsupervised_offset']['pass_gate_genotype_concordance_pct']:.2f}% ({pigs['tier2_leak_free_unsupervised_offset']['pass_gate_pct']:.1f}% / {pigs['tier2_leak_free_unsupervised_offset']['flagged_pct']:.1f}%) | {pigs['tier2_leak_free_unsupervised_offset']['offbin_pct']:.2f}% |",
            f"| **Tier 3 — Nested 5×4 CV (inner grid tuning, all held-out)** | {p_nest['n_genotypes']:,} | **{p_nest['allele_concordance_pct']:.2f}%** {_ci(p_nest['allele_ci95'])} | **{p_nest['genotype_concordance_pct']:.2f}%** {_ci(p_nest['genotype_ci95'])} | **{p_nest['pass_gate_genotype_concordance_pct']:.2f}%** {_ci(p_nest['pass_gate_genotype_ci95'])} ({p_nest['pass_gate_pct']:.1f}% / {p_nest['flagged_pct']:.1f}%) | {p_nest['offbin_pct']:.2f}% |",
            f"| Tier 3 — Shipped Default (`50 RFU`, `+1-bp rescue`, `auto_bins`) | {p_def_auto['n_genotypes']:,} | {p_def_auto['allele_concordance_pct']:.2f}% {_ci(p_def_auto['allele_ci95'])} | {p_def_auto['genotype_concordance_pct']:.2f}% {_ci(p_def_auto['genotype_ci95'])} | {p_def_auto['pass_gate_genotype_concordance_pct']:.2f}% ({p_def_auto['pass_gate_pct']:.1f}% / {p_def_auto['flagged_pct']:.1f}%) | {p_def_auto['offbin_pct']:.2f}% |",
            f"| Tier 3 — Shipped Default (`50 RFU`, `+1-bp rescue`, `±0.65 bp`) | {p_def_065['n_genotypes']:,} | {p_def_065['allele_concordance_pct']:.2f}% {_ci(p_def_065['allele_ci95'])} | {p_def_065['genotype_concordance_pct']:.2f}% {_ci(p_def_065['genotype_ci95'])} | {p_def_065['pass_gate_genotype_concordance_pct']:.2f}% ({p_def_065['pass_gate_pct']:.1f}% / {p_def_065['flagged_pct']:.1f}%) | {p_def_065['offbin_pct']:.2f}% |",
            f"| Ablation: Shipped Default without 1-bp rescue (`50 RFU`, `±0.65`) | {p_def_nores['n_genotypes']:,} | {p_def_nores['allele_concordance_pct']:.2f}% {_ci(p_def_nores['allele_ci95'])} | {p_def_nores['genotype_concordance_pct']:.2f}% {_ci(p_def_nores['genotype_ci95'])} | {p_def_nores['pass_gate_genotype_concordance_pct']:.2f}% ({p_def_nores['pass_gate_pct']:.1f}% / {p_def_nores['flagged_pct']:.1f}%) | {p_def_nores['offbin_pct']:.2f}% |",
            f"| Tier 3 — Fixed `120 RFU`, `peak_preserving`, `±0.65 bp` | {p_120['n_genotypes']:,} | {p_120['allele_concordance_pct']:.2f}% {_ci(p_120['allele_ci95'])} | {p_120['genotype_concordance_pct']:.2f}% {_ci(p_120['genotype_ci95'])} | {p_120['pass_gate_genotype_concordance_pct']:.2f}% ({p_120['pass_gate_pct']:.1f}% / {p_120['flagged_pct']:.1f}%) | {p_120['offbin_pct']:.2f}% |",
            f"| Ablation: Fixed `120 RFU`, `rolling_min`, `±0.65 bp` | {p_rm['n_genotypes']:,} | {p_rm['allele_concordance_pct']:.2f}% {_ci(p_rm['allele_ci95'])} | {p_rm['genotype_concordance_pct']:.2f}% {_ci(p_rm['genotype_ci95'])} | {p_rm['pass_gate_genotype_concordance_pct']:.2f}% ({p_rm['pass_gate_pct']:.1f}% / {p_rm['flagged_pct']:.1f}%) | {p_rm['offbin_pct']:.2f}% |",
            f"| **Plate-Grouped Transfer Sensitivity** (whole-plate folds per group) | {p_plt['n_genotypes']:,} | {p_plt['allele_concordance_pct']:.2f}% {_ci(p_plt['allele_ci95'])} | {p_plt['genotype_concordance_pct']:.2f}% {_ci(p_plt['genotype_ci95'])} | {p_plt['pass_gate_genotype_concordance_pct']:.2f}% ({p_plt['pass_gate_pct']:.1f}% / {p_plt['flagged_pct']:.1f}%) | {p_plt['offbin_pct']:.2f}% |",
            "",
            f"- **Novel Held-Out Alleles (Nested 5×4 CV):** `{p_nest['novel_allele_n']}` held-out test genotypes carried at least one rare allele absent from the 4 training folds; FragmentMapper flagged **{p_nest['novel_allele_flagged_ob_or_lowgq_n']} / {p_nest['novel_allele_n']} ({p_nest['novel_allele_flagged_pct']:.1f}%)** cleanly as off-bin (`?`/`OB`) or `GQ < 0.75` for visual review (in-catalogue exact GT: **{p_nest['in_catalogue_genotype_concordance_pct']:.2f}%** on `{p_nest['in_catalogue_n']:,}` calls).",
            "",
            "**Nested 5×4 CV Outer-Fold Selections & Test Accuracy:**",
            "",
            "| Outer Fold | Chosen `(baseline, min_rfu, ±bin_hw)` | Inner 4-Fold GT | Outer Test GT | Outer Test Alleles | Held-Out Calls |",
            "|---:|---|---:|---:|---:|---:|",
        ]
    )
    for fd in p_nest["per_outer_fold"]:
        lines.append(
            f"| Fold {fd['outer_fold']} | `{fd['chosen_baseline']}`, `{int(fd['chosen_min_rfu'])} RFU`, `±{fd['chosen_bin_hw_bp']} bp` | "
            f"{fd['inner_cv_gt_concordance_pct']:.2f}% | **{fd['outer_test_gt_concordance_pct']:.2f}%** | "
            f"{fd['outer_test_allele_concordance_pct']:.2f}% | {fd['n_genotypes']} |"
        )

    lines.extend(
        [
            "",
            "**Cluster-Valid Paired Comparisons (Whole-Pig Cluster Bootstrap Diff 95% CI + Whole-Individual Sign-Flip Permutation Test, `n = 196` pigs):**",
            "",
            "| Comparison (`A` vs `B`) | `A` Exact GT | `B` Exact GT | Paired Δ (`A - B`, Cluster 95% CI) | Pigs (`A > B` / `B > A` / Tied) | Cluster Perm. *p* |",
            "|---|---:|---:|---:|---:|---:|",
        ]
    )
    for tk in (
        "peak_preserving_vs_rolling_min_120rfu",
        "shipped_default_with_vs_without_1bp_rescue",
        "nested_cv_vs_shipped_default_auto",
    ):
        pt = p_tests[tk]
        dci = pt["diff_ci95_cluster_bootstrap"]
        lines.append(
            f"| {pt['label_a']} vs. {pt['label_b']} | {pt['gt_a_pct']:.2f}% | {pt['gt_b_pct']:.2f}% | "
            f"{pt['diff_pct']:+.2f}% ({dci[0]:+.2f} to {dci[1]:+.2f}%) | "
            f"{pt['clusters_a_better']} / {pt['clusters_b_better']} / {pt['clusters_tied']} | {_fmt_p(pt['p_value'])} |"
        )

    lines.extend(
        [
            "",
            "**Laboratory Plate Distribution Within Each Multiplex Marker Panel (`G1`–`G7` are 7 distinct marker panels, not plates; CE plate IDs read from `AbifFile.header().container`):**",
            "",
            "| Multiplex Marker Panel | Individuals | Distinct Lab Plates | Largest Single Plate (`n`, % of panel) | Whole-Plate Transfer Exact GT |",
            "|---|---:|---:|---|---:|",
        ]
    )
    for g, pinfo in sorted(pigs["plates_per_group"].items()):
        pg_gt = p_plt["by_group"].get(g, {}).get("genotype_concordance_pct", 0.0)
        lines.append(
            f"| `{g}` | {pinfo['n_individuals']} | {pinfo['n_plates']} | "
            f"`{pinfo['largest_plate_name']}` ({pinfo['largest_plate_n']}, {pinfo['largest_plate_pct']:.1f}%) | {pg_gt:.2f}% |"
        )

    lines.extend(
        [
            "",
            "**Discordant-Call Failure-Mode Breakdown (Global 5-Fold CV, `120 RFU`, all held-out calls):**",
            "",
            "| Failure Category | Count |",
            "|---|---:|",
        ]
    )
    for cat, cnt in pigs["discordance_taxonomy"].items():
        lines.append(f"| {cat} | {cnt:,} |")

    lines.extend(
        [
            "",
            "### 3B. Lasala et al. (2020) — SW Florida Loggerhead Sea Turtles (Developmental: 37 Individuals × 7 Tetranucleotide SSRs, `10.5061/dryad.t38b3k2`)",
            "",
            f"> **Developmental Diagnostic Note:** {turt['evaluation_note']}",
            "",
            "| Evaluation Tier / Preset | Locus Calls | Allele Concordance (Cluster 95% CI) | Exact Diploid GT Concordance (Cluster 95% CI) | `GQ ≥ 0.75` Pass Gate (Retained / Flagged) |",
            "|---|---:|---:|---:|---:|",
            f"| Tier 1 — Nominal Bins (`150 RFU`) | {turt['tier1_nominal_150rfu']['n_genotypes']} | {turt['tier1_nominal_150rfu']['allele_concordance_pct']:.2f}% | {turt['tier1_nominal_150rfu']['genotype_concordance_pct']:.2f}% {_ci(turt['tier1_nominal_150rfu']['genotype_ci95'])} | — |",
            f"| Tier 2 — `Run Mobility Offset` (`150 RFU`, `peak_preserving`) | {t_off['n_genotypes']} | **{t_off['allele_concordance_pct']:.2f}%** {_ci(t_off['allele_ci95'])} | **{t_off['genotype_concordance_pct']:.2f}%** {_ci(t_off['genotype_ci95'])} | {t_off['pass_gate_genotype_concordance_pct']:.2f}% {_ci(t_off['pass_gate_genotype_ci95'])} ({t_off['pass_gate_pct']:.1f}% / {t_off['flagged_pct']:.1f}%) |",
            f"| Shipped `Microsatellite Default` (`50 RFU`, `peak_preserving`, +Offset) | {t_def['n_genotypes']} | {t_def['allele_concordance_pct']:.2f}% {_ci(t_def['allele_ci95'])} | {t_def['genotype_concordance_pct']:.2f}% {_ci(t_def['genotype_ci95'])} | {t_def['pass_gate_genotype_concordance_pct']:.2f}% ({t_def['pass_gate_pct']:.1f}% / {t_def['flagged_pct']:.1f}%) |",
            f"| Ablation: Legacy `rolling_min` (`150 RFU`, +Offset) | {t_rm['n_genotypes']} | {t_rm['allele_concordance_pct']:.2f}% {_ci(t_rm['allele_ci95'])} | {t_rm['genotype_concordance_pct']:.2f}% {_ci(t_rm['genotype_ci95'])} | {t_rm['pass_gate_genotype_concordance_pct']:.2f}% ({t_rm['pass_gate_pct']:.1f}% / {t_rm['flagged_pct']:.1f}%) |",
            "",
            "## 4. Preliminary AFLP Scoring, Pooled-Peak Agreement & Replicate Reproducibility",
            "",
            f"- **Poelchau & Hamrick (2012) *Bursera simaruba* AFLP (Preliminary / Experimental)** (`10.5061/dryad.jr421`, **{aflp['n_trees_scored']} calibrated trees × {aflp['n_loci']} loci = {aflp['n_binary_calls']:,} binary 0/1 calls**): uncurated nominal-bin concordance **{aflp['concordance_pct']:.2f}%** (tree-clustered 95% CI {_ci(aflp['concordance_ci95'])}; sensitivity {aflp['sensitivity_pct']:.2f}%, specificity {aflp['specificity_pct']:.2f}%, F1 {aflp['f1_pct']:.2f}%, Cohen's κ = {aflp['cohens_kappa']:.4f}). *Caveat:* AFLP support is preliminary/experimental and requires manual bin curation and locus-specific RFU thresholds.",
            f"- **AFLP Technical Replicate Repeatability** (`{aflp['technical_replicates']['n_pairs']}` `_rep_` pairs, `{aflp['technical_replicates']['n_binary_comparisons']:,}` locus comparisons): **{aflp['technical_replicates']['binary_repeatability_pct']:.2f}%** (pair-clustered 95% CI {_ci(aflp['technical_replicates']['binary_repeatability_ci95'])}; mismatch error **{aflp['technical_replicates']['mismatch_error_pct']:.2f}%**, median Jaccard **{aflp['technical_replicates']['median_jaccard']:.4f}**).",
            f"- **Banayo et al. (2023) 25 Cross-Plate Anchor Runs (`S0005`)** (`{pigs['cross_plate_anchors']['n_anchor_runs']}` runs in `Anchor samples/`, excluded from all CV folds; anchor animals `N182` and `Q475` also explicitly excluded from `S0005` bin fitting): genotype repeatability **{pigs['cross_plate_anchors']['genotype_repeatability_pct']:.2f}%**; cross-plate sizing SD across allele series: **min {pigs['cross_plate_anchors']['min_sizing_sd_bp']:.4f} bp**, **median {pigs['cross_plate_anchors']['median_sizing_sd_bp']:.4f} bp**, **max {pigs['cross_plate_anchors']['max_sizing_sd_bp']:.4f} bp**.",
            f"- **Kuesters et al. (2025) `pooledpeaks` Technical Replicates & Software Agreement** (`10.21105/joss.07853`, 6 `a`/`b` pairs across 2012 Model 3730 & 2022 SeqStudio `MODL 3200`, `{pp['n_total_peaks_rep_a']}` peaks detected in replicate `a`):",
            f"  - At `≤ 0.8 bp` matching cutoff: `{pp['cutoff_sensitivity']['0.8_bp']['n_matched_shared_peaks']}/{pp['n_total_peaks_rep_a']}` ({pp['cutoff_sensitivity']['0.8_bp']['matched_pct_of_rep_a']:.1f}%) matched peaks, median `|Δbp|` = **{pp['cutoff_sensitivity']['0.8_bp']['median_abs_diff_bp']:.4f} bp**, SD = **{pp['cutoff_sensitivity']['0.8_bp']['overall_replicate_sd_bp']:.4f} bp** (2012 Model 3730: `{pp['cutoff_sensitivity']['0.8_bp']['run2012_3730_sd_bp']:.4f} bp`; 2022 SeqStudio: `{pp['cutoff_sensitivity']['0.8_bp']['run2022_seqstudio_sd_bp']:.4f} bp`).",
            f"  - At `≤ 1.0 bp` matching cutoff: `{pp['cutoff_sensitivity']['1.0_bp']['n_matched_shared_peaks']}/{pp['n_total_peaks_rep_a']}` ({pp['cutoff_sensitivity']['1.0_bp']['matched_pct_of_rep_a']:.1f}%) matched peaks, median `|Δbp|` = **{pp['cutoff_sensitivity']['1.0_bp']['median_abs_diff_bp']:.4f} bp**, SD = **{pp['cutoff_sensitivity']['1.0_bp']['overall_replicate_sd_bp']:.4f} bp**.",
            f"  - **Software-to-Software Pooled Frequency Agreement (proof of concept, `Shae_10`, `n = {pp['pooled_shae10_n_allele_points']}` allele-pool points):** Pearson *r* = **{pp['pooled_shae10_allele_freq_pearson_r']:.4f}** (MAE = `{pp['pooled_shae10_allele_freq_mae']:.4f}`) against published `pooledpeaks` R output.",
            "",
            "## 5. Computational Throughput, Real Disk Indexing & SQLite Scalability",
            "",
            f"- **End-to-End Batch Scoring (Banayo et al., 2023):** `{pigs['throughput_benchmark']['n_traces_scored']:,}` `.fsa` traces (`{pigs['throughput_benchmark']['n_locus_calls_scored']:,}` locus calls) in **{pigs['throughput_benchmark']['wall_sec']:.2f} s** (**{pigs['throughput_benchmark']['traces_per_sec']:.1f} traces/s**, **{pigs['throughput_benchmark']['calls_per_sec']:.1f} calls/s**), peak RSS **{pigs['throughput_benchmark']['peak_rss_mb']:.1f} MB**.",
            f"- **Real `.fsa` Disk-Read + ABIF Parse + SHA-1 Indexing (`Archive.import_folder`):** `{ridx['n_files_indexed']:,}` real Banayo `.fsa` files indexed in **{ridx['wall_sec']:.2f} s** (**{ridx['files_per_sec']:.1f} files/s**, SQLite DB `{ridx['db_size_mb']:.2f} MB`).",
            "- **Synthetic SQLite Archive Scaling (raw SQLite metadata batch insert & indexed query latency, `1k → 100k` samples):**",
            "",
            "| Indexed Samples | Raw SQLite Metadata Insert Rate | SQLite DB Size | Multi-Facet Search p50 | Multi-Facet Search p95 |",
            "|---:|---:|---:|---:|---:|",
        ]
    )
    for sc in sq["synthetic_scales"]:
        lines.append(
            f"| {sc['n_samples']:,} | {int(sc['metadata_insert_rate_per_sec']):,} rows/s | {sc['db_size_mb']:.2f} MB | **{sc['query_p50_ms']:.2f} ms** | {sc['query_p95_ms']:.2f} ms |"
        )

    peer_json = RESULTS_DIR / "peer_comparison.json"
    if peer_json.exists():
        pr = json.loads(peer_json.read_text(encoding="utf-8"))
        pc = pr["multi_study_calibration"]["totals"]
        ml = pr["multi_study_calibration"]["matched_loo"]["matched_fm_vs_fragman"]
        ppig_m = pr["banayo_pigs_5fold_cv"]["matched_120rfu"]
        ppig_d = pr["banayo_pigs_5fold_cv"]["documented_defaults"]
        pspd = pr["throughput_comparison"]
        lines.extend(
            [
                "",
                "## 6. Fair Head-to-Head Peer Comparison (Fragman & Fraggler-Sizing)",
                "",
                "Evaluated reproducibly via `benchmarks/run_peer_comparison.py` under `benchmarks/PROTOCOL.md` (full report in [`PEER_COMPARISON.md`](PEER_COMPARISON.md)). `Fraggler` is benchmarked strictly on native size-standard calibration/sizing and excluded from diploid SSR genotyping; the developmental turtle cohort is excluded from head-to-head genotyping tables.",
                "",
                f"- **6-Dataset Unified Objective Calibration (`n = {pc['n_files']}`, harmonized: monotonic 200-pt curve + `≥ 6` peaks + `≥ 6`-peak median interior LOO `≤ 1.0 bp` at documented tool defaults):** FragmentMapper (`50 RFU`) **{pc['fragmentmapper_unified_pct']:.1f}%** vs. Fragman `{pr['tools']['fragman']['version']}` (`100 RFU`) **{pc['fragman_unified_pct']:.1f}%** vs. Fraggler `{pr['tools']['fraggler']['version']}` (`200 RFU`) **{pc['fraggler_unified_pct']:.1f}%** (matched-RFU sweep at 50 / 100 / 200 RFU reported in `PEER_COMPARISON.md`).",
                f"- **Matched-Subset Interior LOO Sizing Error (`n = {ml['n_common_traces']}` commonly calibrated traces):** FragmentMapper **{ml['fragmentmapper']['median_bp']:.4f} bp** vs. Fragman **{ml['fragman']['median_bp']:.4f} bp**.",
                f"- **Banayo et al. (2023) Pigs 20-SSR (`n = {ppig_m['fragmentmapper']['n_genotypes']:,}` global 5-fold CV, both tools learning training bins via their own callers):**",
                f"  - *Matched `120 RFU / ±0.65 bp`:* FragmentMapper **{ppig_m['fragmentmapper']['genotype_concordance_pct']:.2f}%** {_ci(ppig_m['fragmentmapper']['genotype_ci95'])} exact GT vs. Fragman (`score.markers`-trained) **{ppig_m['fragman']['genotype_concordance_pct']:.2f}%** {_ci(ppig_m['fragman']['genotype_ci95'])} (paired Δ = **{ppig_m['paired_comparison']['diff_pct']:+.2f}%**, whole-pig cluster 95% CI `{ppig_m['paired_comparison']['diff_ci95_cluster_bootstrap'][0]:+.2f}` to `{ppig_m['paired_comparison']['diff_ci95_cluster_bootstrap'][1]:+.2f}%`, cluster perm. *p* = `{_fmt_p(ppig_m['paired_comparison']['p_value'])}`).",
                f"  - *Documented Defaults (FM `50 RFU + 1-bp rescue` vs. Fragman `200 RFU / ±0.50 bp`):* FragmentMapper **{ppig_d['fragmentmapper']['genotype_concordance_pct']:.2f}%** {_ci(ppig_d['fragmentmapper']['genotype_ci95'])} exact GT vs. Fragman **{ppig_d['fragman']['genotype_concordance_pct']:.2f}%** {_ci(ppig_d['fragman']['genotype_ci95'])} (paired Δ = **{ppig_d['paired_comparison']['diff_pct']:+.2f}%**, whole-pig cluster 95% CI `{ppig_d['paired_comparison']['diff_ci95_cluster_bootstrap'][0]:+.2f}` to `{ppig_d['paired_comparison']['diff_ci95_cluster_bootstrap'][1]:+.2f}%`, cluster perm. *p* = `{_fmt_p(ppig_d['paired_comparison']['p_value'])}`).",
                f"- **Throughput:** 6-dataset calibration **{pspd['calib_512']['fragmentmapper_tps']:.1f} traces/s** ({pspd['calib_512']['fragmentmapper_tps'] / max(pspd['calib_512']['fragman_tps'], 0.1):.1f}× vs. Fragman, {pspd['calib_512']['fragmentmapper_tps'] / max(pspd['calib_512']['fraggler_tps'], 0.1):.1f}× vs. Fraggler); Banayo 20-SSR cohort **{pspd['pigs_cohort']['fragmentmapper_tps']:.1f} traces/s** ({pspd['pigs_cohort']['fragmentmapper_tps'] / max(pspd['pigs_cohort']['fragman_tps'], 0.1):.1f}× vs. Fragman).",
            ]
        )
    lines.append("")

    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"==> Saved validation report: {out_path}")


def main() -> None:
    if not DATA_ROOT.exists():
        raise SystemExit(
            f"validation_data/ not found at {DATA_ROOT}. Run `python benchmarks/download_datasets.py` first."
        )
    t_start = time.perf_counter()
    prov = git_and_protocol_provenance(ROOT)
    cal_res = benchmark_calibration_and_loo()
    pigs_res, pigs_locus_rows = benchmark_banayo_pigs()
    turt_res, turt_locus_rows = benchmark_florida_turtles_colony()
    aflp_res = benchmark_poelchau_aflp()
    pp_res = benchmark_pooledpeaks()
    sq_res = benchmark_sqlite_scalability()

    # Export combined per_locus_summary.csv
    all_locus_rows = pigs_locus_rows + turt_locus_rows
    if all_locus_rows:
        locus_csv = RESULTS_DIR / "per_locus_summary.csv"
        with open(locus_csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(all_locus_rows[0].keys()))
            w.writeheader()
            w.writerows(all_locus_rows)
        print(f"\n==> Saved per-locus summary CSV: {locus_csv}")

    summary = {
        "version": __version__,
        "generated_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "provenance": prov,
        "calibration": cal_res,
        "banayo_pigs": pigs_res,
        "florida_turtles_colony": turt_res,
        "poelchau_aflp": aflp_res,
        "pooledpeaks": pp_res,
        "sqlite_scalability": sq_res,
        "total_benchmark_wall_sec": round(time.perf_counter() - t_start, 2),
    }

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    json_path = RESULTS_DIR / "validation_summary.json"
    json_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"==> Saved JSON summary: {json_path}")

    write_markdown_report(summary, RESULTS_DIR / "VALIDATION_REPORT.md")
    render_validation_figure(summary, FIG_PATH)
    print(f"\n==> Complete validation suite finished in {summary['total_benchmark_wall_sec']:.1f}s")


if __name__ == "__main__":
    main()
