"""Analysis pipeline: preprocessing -> sizing -> peak & crosstalk detection -> allele calling.

Quality flags (open-source rule set for Sizing Quality and Genotype Quality):
  SQ  sizing quality below threshold      OB  peak outside any bin ('?')
  LP  allele peak below min height        HB  heterozygote imbalance
  XP  extra / supplementary peaks         SP  saturated (off-scale) peak
  PU  allele peak flagged as pull-up      NC  no call
  CC  negative control contamination      CM  positive control allele mismatch
GQ = 1 - sum(weights of raised flags), clipped to 0..1.

Enhanced microsatellite calling incorporates stutter-chain clustering, plus-A
adenylation suppression, saturation-aware peak ranking, short-allele dominance
rescue, and project-wide 1-bp heterozygote vs. adenylation rescue adapted from
Peccoud (2025, PLOS ONE 20(2): e0318806), generalized to arbitrary ploidy (1-8n).
"""
from __future__ import annotations

import json
import re
from dataclasses import asdict, dataclass, field
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

from .panels import DYE_COLOURS, Bin, Marker, Panel
from .peaks import PeakTable, detect_crosstalk, find_trace_peaks, preprocess
from .sizing import SizingResult, size_sample

CALLING_MODES = ["enhanced", "classic", "aflp"]

FLAG_WEIGHTS = {
    "SQ": 1.0,
    "NC": 1.0,
    "OB": 0.5,
    "LP": 0.3,
    "HB": 0.3,
    "XP": 0.2,
    "SP": 0.5,
    "PU": 0.3,
    "CC": 0.6,
    "CM": 0.6,
    "STALE": 0.3,
}


@dataclass
class AnalysisMethod:
    name: str = "Microsatellite Default"
    min_height: Dict[str, float] = field(
        default_factory=lambda: {
            "blue": 50,
            "green": 50,
            "yellow": 50,
            "red": 50,
            "orange": 50,
            "purple": 50,
        }
    )
    size_std_min_height: float = 50.0
    sizing_method: str = "local_southern"
    baseline_method: str = "peak_preserving"  # peak_preserving (Peccoud 2025) | rolling_min
    baseline_window: int = 51              # scans for rolling_min; 0 = off
    smoothing: str = "light"               # none | light | heavy
    min_fwhm: float = 1.0                  # scans
    size_range: tuple = (0.0, 2000.0)
    ploidy: int = 2                        # max alleles called per marker (1-8)
    min_het_ratio: float = 0.25            # minor/major peak height to call heterozygote
    stutter_filter: bool = True
    stutter_default: float = 0.15          # used in classic mode when marker defines none
    calling_mode: str = "enhanced"         # enhanced (Peccoud 2025) | classic
    plus_a_filter: bool = True             # suppress +-1 bp incomplete adenylation shoulders
    short_allele_dominance: bool = True    # protect longer alleles when ratio * delta_bp > 4
    project_1bp_rescue: bool = True        # cross-sample 1-bp microvariant vs. adenylation check
    crosstalk_mode: str = "enhanced"       # enhanced (Peccoud 2025) | simple
    pullup_ratio: float = 0.1
    sq_pass: float = 0.75
    sq_low: float = 0.25
    gq_pass: float = 0.75
    gq_low: float = 0.25
    description: str = ""

    def to_json(self) -> str:
        return json.dumps(asdict(self))

    @classmethod
    def from_json(cls, s: str) -> "AnalysisMethod":
        d = json.loads(s)
        if "size_range" in d:
            d["size_range"] = tuple(d["size_range"])
        return cls(**{k: v for k, v in d.items() if k in cls.__dataclass_fields__})


def builtin_methods() -> List[AnalysisMethod]:
    """Standard analysis method presets covering common fragment-analysis applications."""
    return [
        AnalysisMethod(
            name="Microsatellite Default",
            baseline_method="peak_preserving",
            description=(
                "Recommended default for routine diploid SSR / STR genotyping (2–6 bp repeats). "
                "Uses Local Southern calibration, 3-pass peak-preserving baseline subtraction (Peccoud, 2025), "
                "enhanced shape-overlap crosstalk detection, and stutter-chain / plus-A / short-allele-dominance calling."
            ),
        ),
        AnalysisMethod(
            name="Microsatellite (Rolling-Minimum Baseline)",
            baseline_method="rolling_min",
            baseline_window=51,
            smoothing="light",
            calling_mode="enhanced",
            crosstalk_mode="enhanced",
            plus_a_filter=True,
            short_allele_dominance=True,
            project_1bp_rescue=True,
            description=(
                "Fast rolling-minimum baseline alternative for clean, flat-baseline capillary runs. "
                "Uses Local Southern calibration and enhanced stutter-chain / crosstalk calling with a 51-scan "
                "rolling-minimum baseline filter."
            ),
        ),
        AnalysisMethod(
            name="Microsatellite (Peak-Preserving Baseline)",
            baseline_method="peak_preserving",
            smoothing="light",
            calling_mode="enhanced",
            crosstalk_mode="enhanced",
            plus_a_filter=True,
            short_allele_dominance=True,
            project_1bp_rescue=True,
            description=(
                "Explicit 3-pass peak-preserving linear baseline preset (Peccoud, 2025) for runs with sloped, "
                "drifting, or elevated fluorescence baselines. Flattens troughs to 0 RFU while preserving peak apex heights."
            ),
        ),
        AnalysisMethod(
            name="Multi-Allelic Microsatellite (up to 4 alleles)",
            ploidy=4,
            min_height={d: 40.0 for d in DYE_COLOURS},
            min_het_ratio=0.15,
            stutter_filter=True,
            stutter_default=0.12,
            calling_mode="enhanced",
            project_1bp_rescue=False,
            description=(
                "Configurable multi-allelic fragment scoring (up to 4 alleles per locus; no polyploid allele-dosage "
                "inference). Relaxes the secondary peak-height ratio (0.15) to retain lower-amplitude alleles alongside "
                "major peaks without duplicating single peaks."
            ),
        ),
        AnalysisMethod(
            name="Low-Input / High Sensitivity",
            ploidy=2,
            min_height={d: 20.0 for d in DYE_COLOURS},
            size_std_min_height=25.0,
            smoothing="heavy",
            min_het_ratio=0.20,
            description=(
                "Use for degraded, ancient, herbarium, non-invasive, or low-concentration DNA yielding weak "
                "peaks (20–80 RFU). Lowers peak thresholds to 20 RFU and enables heavy smoothing — inspect "
                "low-peak (LP) calls carefully to rule out baseline noise."
            ),
        ),
        AnalysisMethod(
            name="Strict QC (High Stringency)",
            ploidy=2,
            min_height={d: 150.0 for d in DYE_COLOURS},
            min_het_ratio=0.35,
            pullup_ratio=0.08,
            sq_pass=0.85,
            gq_pass=0.85,
            description=(
                "Use for allelic ladders, positive control reference trees, or strict validation sets where "
                "only clean high-amplitude peaks (≥ 150 RFU, SQ/GQ ≥ 0.85, tight pull-up and heterozygote "
                "balance) should pass automatically."
            ),
        ),
        AnalysisMethod(
            name="Dominant / AFLP (Presence-Absence)",
            ploidy=8,
            sizing_method="cubic_spline",
            baseline_method="rolling_min",
            min_height={d: 50.0 for d in DYE_COLOURS},
            min_het_ratio=0.10,
            stutter_filter=False,
            calling_mode="aflp",
            plus_a_filter=False,
            short_allele_dominance=False,
            project_1bp_rescue=False,
            description=(
                "Experimental dominant presence–absence scoring for AFLP profiles. Scores every defined bin containing a "
                "non-pull-up peak ≥ 50 RFU with no ploidy cap or stutter removal. Requires manual bin and per-locus RFU "
                "curation; pair with 'Generate AFLP Panel...' in Panel Manager and 'Binary 0/1 Matrix' in Export Studio."
            ),
        ),
    ]


@dataclass
class AlleleCall:
    allele: str
    size: float
    height: float
    area: float
    scan: int
    edited: bool = False


@dataclass
class MarkerCall:
    marker: str
    dye: str
    alleles: List[AlleleCall] = field(default_factory=list)
    flags: List[str] = field(default_factory=list)
    gq: float = 0.0
    edited: bool = False
    comment: str = ""
    ploidy: int = 2

    def allele_names(self, ploidy: Optional[int] = None) -> List[str]:
        eff_ploidy = self.ploidy if ploidy is None else max(1, int(ploidy))
        names = [a.allele for a in self.alleles]
        if len(names) == 1 and eff_ploidy == 2:
            names = names * 2  # diploid homozygote convention (A/A); never invent polyploid dosage
        return names

    def to_dict(self):
        return asdict(self)

    @classmethod
    def from_dict(cls, d):
        d = dict(d)
        d["alleles"] = [AlleleCall(**a) for a in d.get("alleles", [])]
        valid_fields = {f.name for f in cls.__dataclass_fields__.values()}
        d = {k: v for k, v in d.items() if k in valid_fields}
        return cls(**d)


@dataclass
class SampleAnalysis:
    sizing: SizingResult
    signal: np.ndarray                      # preprocessed traces (dyes x scans)
    sizes: np.ndarray                       # nt per scan (NaN outside ladder)
    peaks: List[PeakTable]                  # per dye
    peak_sizes: List[np.ndarray]
    pullup: List[np.ndarray]
    calls: Dict[str, MarkerCall] = field(default_factory=dict)
    pullup_source: List[np.ndarray] = field(default_factory=list)  # offending dye index per peak (-1 = none)
    marker_offsets: Dict[str, Tuple[float, float]] = field(default_factory=dict)


def gq_from_flags(flags: List[str]) -> float:
    return float(np.clip(1.0 - sum(FLAG_WEIGHTS.get(f, 0.2) for f in set(flags)), 0.0, 1.0))


def apply_marker_offset(size_bp: float, offset: Tuple[float, float] = (0.0, 1.0)) -> float:
    """Apply linear mobility offset y = a + b * x (Peccoud, 2025)."""
    a, b = offset
    return float(a + b * size_bp)


def estimate_marker_offset(
    peak_sizes: Sequence[float],
    marker: Marker,
    allow_slope: bool = True,
) -> Tuple[float, float, int]:
    """Estimate per-project linear offset (a, b) aligning observed marker peaks to defined bins.

    Uses a two-pass non-aliasing matcher (respecting half the local inter-bin gap so peaks
    cannot alias across adjacent repeats) followed by robust median-per-bin linear regression
    (capturing polymer-dependent scale factors in [0.93, 1.07]). Returns (a, b, n_matched),
    falling back to pure shift (a, 1.0) when fewer than 4 distinct bins are represented or
    the bin span is < 12 bp.
    """
    if not marker.bins or not peak_sizes:
        return 0.0, 1.0, 0
    bin_centers = np.sort(np.array([b.size for b in marker.bins], dtype=float))
    rep = max(int(marker.repeat), 1)
    base_tol = max(0.95, 0.48 * rep)
    wide_cap = 2.6 if rep >= 3 else base_tol

    def _match(a_cur: float, b_cur: float, refine: bool) -> Tuple[np.ndarray, np.ndarray]:
        om: List[float] = []
        bm: List[float] = []
        for sz in peak_sizes:
            if not np.isfinite(sz):
                continue
            if sz < marker.min_bp - 3.0 or sz > marker.max_bp + 3.0:
                continue
            pred = a_cur + b_cur * float(sz)
            dists = np.abs(bin_centers - pred)
            j = int(np.argmin(dists))
            d1 = float(dists[j])
            if refine:
                lim = max(0.85, 0.35 * rep)
            else:
                if len(bin_centers) >= 2:
                    adj = []
                    if j > 0:
                        adj.append(float(bin_centers[j] - bin_centers[j - 1]))
                    if j + 1 < len(bin_centers):
                        adj.append(float(bin_centers[j + 1] - bin_centers[j]))
                    lim = min(wide_cap, max(base_tol, 0.45 * min(adj)))
                else:
                    lim = wide_cap
            if d1 <= lim:
                om.append(float(sz))
                bm.append(float(bin_centers[j]))
        return np.asarray(om, dtype=float), np.asarray(bm, dtype=float)

    def _fit(oa: np.ndarray, ba: np.ndarray) -> Tuple[float, float]:
        shift = float(np.median(ba - oa))
        distinct_bins = np.unique(ba)
        if allow_slope and len(distinct_bins) >= 4 and (distinct_bins.max() - distinct_bins.min()) >= 12.0:
            bx = np.array([float(np.median(oa[ba == bc])) for bc in distinct_bins], dtype=float)
            by = np.array([float(bc) for bc in distinct_bins], dtype=float)
            slope, intercept = np.polyfit(bx, by, 1)
            slope_f, intercept_f = float(slope), float(intercept)
            mean_shift = abs(intercept_f + (slope_f - 1.0) * float(np.mean(bx)))
            if 0.93 <= slope_f <= 1.07 and mean_shift <= wide_cap:
                return intercept_f, slope_f
        return shift, 1.0

    obs_arr, bin_arr = _match(0.0, 1.0, refine=False)
    if len(obs_arr) == 0:
        return 0.0, 1.0, 0
    a1, b1 = _fit(obs_arr, bin_arr)
    obs2, bin2 = _match(a1, b1, refine=True)
    if len(obs2) >= max(3, int(0.6 * len(obs_arr))):
        a2, b2 = _fit(obs2, bin2)
        return round(a2, 3), round(b2, 5), int(len(obs2))
    return round(a1, 3), round(b1, 5), int(len(obs_arr))


def analyse_traces(
    traces: np.ndarray,
    std_channel: int,
    ladder,
    method: AnalysisMethod,
    panel: Optional[Panel] = None,
    sizing: Optional[SizingResult] = None,
    offscale=None,
    marker_offsets: Optional[Dict[str, Tuple[float, float]]] = None,
    sample_type: str = "Sample",
) -> SampleAnalysis:
    min_h_ref = min(method.min_height.values()) if method.min_height else 50.0
    sig = preprocess(
        traces,
        method.baseline_window,
        method.smoothing,
        baseline_method=method.baseline_method,
        min_height=min_h_ref,
    )
    if sizing is None or not sizing.ok:
        sizing = size_sample(sig, std_channel, ladder, method.sizing_method, method.size_std_min_height)
    elif not sizing.manual and sizing.method != method.sizing_method:
        sizing = SizingResult(
            sizing.ladder_scans,
            sizing.ladder_sizes,
            method.sizing_method,
            1.0 if sizing.sq_override else sizing.sq,
            sizing.manual,
            sizing.unmatched_sizes,
            sq_override=sizing.sq_override,
            monotonic=sizing.monotonic,
        )
        if len(sizing.ladder_scans) >= 4:
            try:
                sizing.monotonic = sizing.calibrator().monotonic
            except Exception:
                sizing.monotonic = False
            if not sizing.monotonic:
                sizing.sq = 0.0
    elif sizing.sq_override and sizing.ok and sizing.sq < 1.0:
        sizing.sq = 1.0
    n = sig.shape[1]
    if sizing.ok:
        cal = sizing.calibrator()
        if not cal.monotonic:
            sizing.monotonic = False
            sizing.sq = 0.0
            cal, sizes = None, np.full(n, np.nan)
        else:
            sizes = cal.size(np.arange(n))
    else:
        cal, sizes = None, np.full(n, np.nan)
    peaks, psizes = [], []
    for d in range(sig.shape[0]):
        colour = DYE_COLOURS[d] if d < len(DYE_COLOURS) else "blue"
        pt = find_trace_peaks(sig[d], method.min_height.get(colour, 50), method.min_fwhm, offscale)
        peaks.append(pt)
        psizes.append(cal.size(pt.scan) if cal is not None else np.full(len(pt), np.nan))
    pull, pull_src = detect_crosstalk(
        sig,
        peaks,
        offscale=offscale,
        ratio=method.pullup_ratio,
        mode=method.crosstalk_mode,
    )
    offsets = dict(marker_offsets) if marker_offsets else {}
    res = SampleAnalysis(sizing, sig, sizes, peaks, psizes, pull, {}, pull_src, offsets)
    if panel is not None:
        for m in panel.markers:
            off = offsets.get(m.name, (0.0, 1.0))
            res.calls[m.name] = call_marker(res, m, method, offset=off, sample_type=sample_type)
    return res


def _call_marker_enhanced(
    pt: PeakTable,
    eff_ps: np.ndarray,
    sel: np.ndarray,
    m: Marker,
    method: AnalysisMethod,
) -> Tuple[np.ndarray, bool]:
    """Cluster-based microsatellite calling (Peccoud, 2025, S1 Text pp. 5-7), generalized to 1-8n.

    Returns (selected_peak_indices_sorted_by_size, has_supplementary_peak).
    """
    motif = float(max(m.repeat, 1))
    # Motif-aware 1-repeat stutter guard: dinucleotides routinely show up to ~65% stutter
    # (Peccoud 2025 uses 0.70), whereas trinucleotides (~45%) and tetra/pentanucleotides (~35%)
    # have far lower polymerase slippage and must not delete true 1-repeat heterozygotes.
    base_guard = 0.35 if motif >= 4.0 else (0.45 if motif >= 3.0 else 0.70)
    left_guard = max(base_guard, float(m.stutter_ratio) if m.stutter_ratio > 0 else 0.0)
    sat_counts = pt.sat_scans if pt.sat_scans is not None else pt.saturated.astype(int)

    # Sort candidates by position for neighbor traversal, and build rank order (-sat_scans, -height)
    order_pos = sel[np.argsort(eff_ps[sel])]
    n_c = len(order_pos)
    pos_of = {int(idx): pos for pos, idx in enumerate(order_pos)}
    ranked = sorted(order_pos.tolist(), key=lambda i: (-int(sat_counts[i]), -float(pt.height[i])))

    is_child: Set[int] = set()
    has_children: Set[int] = set()

    # Step 1: Identify stutter-chain and plus-A adenylation children for each reference peak
    for ref in ranked:
        if ref in is_child:
            continue
        ref_pos = pos_of[ref]
        ref_h = float(pt.height[ref])

        # Inspect left neighbors (shorter fragments: decreasing position)
        cur = ref
        cur_kind = "ref"  # "ref" | "stutter"
        cur_h = ref_h
        for p in range(ref_pos - 1, -1, -1):
            nbr = int(order_pos[p])
            if nbr in is_child:
                continue
            gap = float(eff_ps[cur] - eff_ps[nbr])
            if gap > motif + 0.5:
                break
            nbr_h = float(pt.height[nbr])
            # Check stutter (motif +- 0.5 bp, strictly monotonically decreasing height)
            if abs(gap - motif) <= 0.5 and nbr_h < cur_h:
                # 1-repeat heterozygote guard (motif-aware with geometric n-2 confirmation):
                # A strong -1 repeat peak above left_guard is only stutter if a further -2 repeat
                # peak exists with a geometrically consistent ratio (r2 >= 0.45 * r1), preventing
                # a true shorter allele's own small (~8-15%) stutter from deleting the shorter allele.
                r1 = nbr_h / max(ref_h, 1e-6)
                geom_frac = 0.40 if motif >= 3.0 else 0.20
                if cur_kind == "ref" and r1 >= left_guard:
                    found_next_stutter = False
                    for q in range(p - 1, -1, -1):
                        q_idx = int(order_pos[q])
                        q_gap = float(eff_ps[nbr] - eff_ps[q_idx])
                        if q_gap > motif + 0.5:
                            break
                        if abs(q_gap - motif) <= 0.5:
                            q_h = float(pt.height[q_idx])
                            r2 = q_h / max(nbr_h, 1e-6)
                            if q_h < nbr_h and r2 >= geom_frac * r1:
                                found_next_stutter = True
                                break
                    if not found_next_stutter:
                        break
                is_child.add(nbr)
                has_children.add(ref)
                cur = nbr
                cur_h = nbr_h
                cur_kind = "stutter"
                continue
            # Check -1 bp incomplete-adenylation shoulder attached directly to current repeat peak.
            # Never advance `cur` onto an adenylation shoulder so shoulders cannot chain across
            # multiple bp or climb upward into an independent true allele.
            if method.plus_a_filter and 0.5 <= gap <= 1.5 and nbr_h < cur_h:
                is_child.add(nbr)
                has_children.add(ref)
                continue

        # Inspect right neighbors (longer fragments: increasing position)
        cur = ref
        cur_kind = "ref"
        cur_h = ref_h
        for p in range(ref_pos + 1, n_c):
            nbr = int(order_pos[p])
            if nbr in is_child:
                continue
            gap = float(eff_ps[nbr] - eff_ps[cur])
            if gap > motif + 0.5:
                break
            nbr_h = float(pt.height[nbr])
            # Right stutter only if height < 30% of reference and strictly decreasing
            if abs(gap - motif) <= 0.5 and nbr_h < 0.30 * ref_h and nbr_h < cur_h:
                is_child.add(nbr)
                has_children.add(ref)
                cur = nbr
                cur_h = nbr_h
                cur_kind = "stutter"
                continue
            # +1 bp adenylation shoulder attached directly to current repeat peak (never chains)
            if method.plus_a_filter and 0.5 <= gap <= 1.5 and nbr_h < cur_h:
                if cur == ref or nbr_h < 0.50 * cur_h:
                    is_child.add(nbr)
                    has_children.add(ref)
                    continue

    # Step 2: Promote alleles in ranked order & flag supplementary peaks (Peccoud 2025 lines 170-181)
    chosen: List[int] = []
    supplementary = False
    for idx in ranked:
        if idx in is_child:
            continue
        if not chosen:
            chosen.append(idx)
            continue
        prev = chosen[-1]
        h_prev = max(float(pt.height[prev]), 1e-6)
        h_cur = float(pt.height[idx])
        ratio = h_cur / h_prev
        dbp = abs(float(eff_ps[idx] - eff_ps[prev]))

        promote = False
        if len(chosen) < method.ploidy:
            if eff_ps[idx] < eff_ps[prev]:
                # Guard close left neighbor (+-1 repeat) against unchained stutter; use min_het_ratio for distant alleles
                req = max(left_guard, method.min_het_ratio) if dbp <= motif + 0.5 else method.min_het_ratio
                promote = ratio >= req
            else:
                # Right neighbor: standard ratio or short-allele dominance rescue (ratio * delta_bp > 4)
                req_r = max(0.30, method.min_het_ratio) if method.ploidy <= 2 else method.min_het_ratio
                promote = ratio >= req_r or (method.short_allele_dominance and ratio * dbp > 4.0 and ratio >= 0.08)

        if promote:
            chosen.append(idx)
        else:
            # Non-child peak not promoted -> supplementary peak warning if substantial
            if ratio >= 0.20 or (idx in has_children and ratio >= 0.12):
                supplementary = True

    arr = np.array(chosen, dtype=int)
    arr = arr[np.argsort(eff_ps[arr])]
    return arr, supplementary


def _apply_control_qc(mc: MarkerCall, m: Marker, method: AnalysisMethod, sample_type: str) -> MarkerCall:
    """Apply automated Positive Control expected-allele & Negative Control contamination checks."""
    stype = (sample_type or "Sample").strip().lower()
    if stype == "negative control":
        if mc.alleles:
            mc.flags = sorted(set(mc.flags) | {"CC"})
            mc.gq = gq_from_flags(mc.flags)
    elif stype == "positive control" and m.control_alleles.strip():
        exp = [tok for tok in re.split(r"[,;/\s]+", m.control_alleles.strip()) if tok]
        if exp:
            if len(exp) == 1 and method.ploidy == 2:
                exp = exp * 2
            got = sorted(mc.allele_names(method.ploidy))
            if got != sorted(exp):
                mc.flags = sorted(set(mc.flags) | {"CM"})
                mc.gq = gq_from_flags(mc.flags)
    return mc


def _marker_outside_calibrated_span(
    res: SampleAnalysis,
    m: Marker,
    offset: Tuple[float, float],
    called_sizes: Sequence[float] = (),
) -> bool:
    """Return True if marker [min_bp, max_bp] or any called peak extends beyond calibrated ladder span."""
    cal_lo, cal_hi = res.sizing.cal_min_bp, res.sizing.cal_max_bp
    if not (np.isfinite(cal_lo) and np.isfinite(cal_hi)):
        return True
    a_off, b_off = offset
    eff_lo = a_off + b_off * cal_lo
    eff_hi = a_off + b_off * cal_hi
    if eff_lo > eff_hi:
        eff_lo, eff_hi = eff_hi, eff_lo
    if m.min_bp < eff_lo - 1e-6 or m.max_bp > eff_hi + 1e-6:
        return True
    for sz in called_sizes:
        if not np.isfinite(sz) or sz < eff_lo - 1e-6 or sz > eff_hi + 1e-6:
            return True
    return False


def _finalize_marker_call(
    res: SampleAnalysis,
    m: Marker,
    method: AnalysisMethod,
    keep: np.ndarray,
    eff_ps: np.ndarray,
    extra_xp: bool,
    pullup_in_range: bool,
    sample_type: str = "Sample",
    is_aflp: bool = False,
    offset: Tuple[float, float] = (0.0, 1.0),
) -> MarkerCall:
    d = m.dye_index
    pt = res.peaks[d]
    mc = MarkerCall(m.name, m.dye, ploidy=1 if is_aflp else max(1, int(method.ploidy)))
    flags: List[str] = []
    if extra_xp and not is_aflp:
        flags.append("XP")
    for i in keep:
        sz = float(eff_ps[i])
        b = m.bin_for(sz)
        name = b.name if b is not None else ("?" if m.bins else f"{sz:.0f}")
        if b is None and m.bins:
            flags.append("OB")
        mc.alleles.append(AlleleCall(name, sz, float(pt.height[i]), float(pt.area[i]), int(pt.scan[i])))
        if pt.saturated[i]:
            flags.append("SP")
    if not is_aflp and len(mc.alleles) == 2 and min(a.height for a in mc.alleles) < 0.5 * max(a.height for a in mc.alleles):
        flags.append("HB")
    thr = method.min_height.get(m.dye, 50)
    if any(a.height < 2 * thr for a in mc.alleles):
        flags.append("LP")
    if pullup_in_range and not mc.alleles:
        flags.append("PU")
    if res.sizing.sq < method.sq_pass or _marker_outside_calibrated_span(
        res, m, offset, [a.size for a in mc.alleles]
    ):
        flags.append("SQ")
    mc.flags = sorted(set(flags))
    mc.gq = gq_from_flags(mc.flags)
    return _apply_control_qc(mc, m, method, sample_type)


def call_marker(
    res: SampleAnalysis,
    m: Marker,
    method: AnalysisMethod,
    offset: Optional[Tuple[float, float]] = None,
    sample_type: str = "Sample",
) -> MarkerCall:
    d = m.dye_index
    mc = MarkerCall(m.name, m.dye, ploidy=1 if method.calling_mode == "aflp" else max(1, int(method.ploidy)))
    if not res.sizing.ok or d >= len(res.peaks):
        mc.flags = ["SQ", "NC"]
        mc.gq = 0.0
        return mc
    pt, ps, pu = res.peaks[d], res.peak_sizes[d], res.pullup[d]
    off = offset if offset is not None else res.marker_offsets.get(m.name, (0.0, 1.0))
    a_off, b_off = off
    eff_ps = a_off + b_off * ps
    span_bad = _marker_outside_calibrated_span(res, m, off)

    in_win = np.isfinite(eff_ps) & (eff_ps >= m.min_bp) & (eff_ps <= m.max_bp)
    sel = np.where(in_win & ~pu)[0]
    pullup_in_range = bool(np.any(in_win & pu))
    if len(sel) == 0:
        mc.flags = (
            ["NC"]
            + (["SQ"] if (res.sizing.sq < method.sq_low or span_bad) else [])
            + (["PU"] if pullup_in_range else [])
        )
        mc.gq = 0.0
        return _apply_control_qc(mc, m, method, sample_type)

    # AFLP / Dominant presence-absence mode: score tallest peak per defined bin (no ploidy cap)
    if method.calling_mode == "aflp":
        if m.bins:
            chosen_idxs: List[int] = []
            for b in m.bins:
                in_b = [int(i) for i in sel if b.contains(float(eff_ps[i]))]
                if in_b:
                    best_i = max(in_b, key=lambda idx: float(pt.height[idx]))
                    if best_i not in chosen_idxs:
                        chosen_idxs.append(best_i)
            keep = np.array(chosen_idxs, dtype=int)
        else:
            keep = sel
        if len(keep) == 0:
            mc.flags = ["NC"] + (["SQ"] if (res.sizing.sq < method.sq_low or span_bad) else [])
            mc.gq = 0.0
            return _apply_control_qc(mc, m, method, sample_type)
        keep = keep[np.argsort(eff_ps[keep])]
        return _finalize_marker_call(
            res, m, method, keep, eff_ps, False, pullup_in_range, sample_type, is_aflp=True, offset=off
        )

    if method.calling_mode == "enhanced" and method.stutter_filter:
        keep, extra_xp = _call_marker_enhanced(pt, eff_ps, sel, m, method)
        return _finalize_marker_call(res, m, method, keep, eff_ps, extra_xp, pullup_in_range, sample_type, offset=off)

    # Classic calling mode (simple single-step stutter filter + flat ratio)
    keep_list = []
    ratio = m.stutter_ratio if m.stutter_ratio > 0 else method.stutter_default
    for i in sel:
        is_stutter = False
        if method.stutter_filter:
            for j in sel:
                if j == i or pt.height[j] <= pt.height[i]:
                    continue
                if abs((eff_ps[j] - eff_ps[i]) - m.repeat) <= 0.6 and pt.height[i] <= ratio * pt.height[j]:
                    is_stutter = True
                    break
        if not is_stutter:
            keep_list.append(i)
    keep = np.array(keep_list, int)
    hmax = pt.height[keep].max()
    keep = keep[pt.height[keep] >= method.min_het_ratio * hmax]
    extra_xp = len(keep) > method.ploidy
    keep = keep[np.argsort(-pt.height[keep])][: method.ploidy]
    keep = keep[np.argsort(eff_ps[keep])]
    return _finalize_marker_call(res, m, method, keep, eff_ps, extra_xp, pullup_in_range, sample_type, offset=off)


def apply_project_1bp_rescue(
    sample_records: List[Tuple[int, str, str, SampleAnalysis, Set[str]]],
    panels: Dict[str, Panel],
    methods: Dict[str, AnalysisMethod],
    marker_offsets: Optional[Dict[str, Tuple[float, float]]] = None,
) -> List[Tuple[int, str, str, MarkerCall]]:
    """Project-wide 1-bp heterozygote vs. adenylation rescue (Peccoud, 2025, S1 Text lines 182-197).

    sample_records: list of (sid, panel_name, method_name, SampleAnalysis, manually_edited_markers).
    Returns list of (sid, panel_name, marker_name, updated_MarkerCall) for promoted calls.
    """
    offsets = marker_offsets or {}
    # Group candidate records by (panel_name, marker_name)
    by_marker: Dict[Tuple[str, str], List[dict]] = {}

    for sid, pname, mname_method, ana, edited_markers in sample_records:
        panel = panels.get(pname)
        meth = methods.get(mname_method)
        if panel is None or meth is None:
            continue
        if meth.ploidy != 2 or meth.calling_mode != "enhanced" or not (meth.plus_a_filter and meth.project_1bp_rescue):
            continue
        if not ana.sizing.ok:
            continue
        for m in panel.markers:
            if m.name in edited_markers:
                continue
            mc = ana.calls.get(m.name)
            if mc is None or not mc.alleles or mc.edited:
                continue
            d = m.dye_index
            if d >= len(ana.peaks):
                continue
            pt, ps, pu = ana.peaks[d], ana.peak_sizes[d], ana.pullup[d]
            a_off, b_off = offsets.get(m.name, ana.marker_offsets.get(m.name, (0.0, 1.0)))
            eff_ps = a_off + b_off * ps
            in_win = np.where(np.isfinite(eff_ps) & (eff_ps >= m.min_bp) & (eff_ps <= m.max_bp) & ~pu)[0]
            called_scans = {a.scan for a in mc.alleles}

            max_l, max_s = 0.0, 0.0
            best_cand = None  # (ratio, dir_str, peak_idx)
            for a in mc.alleles:
                if a.height <= 0:
                    continue
                for idx in in_win:
                    if int(pt.scan[idx]) in called_scans:
                        continue
                    diff = float(eff_ps[idx] - a.size)
                    if 0.5 <= diff <= 1.5:
                        r_l = float(pt.height[idx]) / a.height
                        if r_l > max_l:
                            max_l = r_l
                        if best_cand is None or r_l > best_cand[0]:
                            best_cand = (r_l, "L", int(idx))
                    elif -1.5 <= diff <= -0.5:
                        r_s = float(pt.height[idx]) / a.height
                        if r_s > max_s:
                            max_s = r_s
                        if best_cand is None or r_s > best_cand[0]:
                            best_cand = (r_s, "S", int(idx))

            by_marker.setdefault((pname, m.name), []).append(
                {
                    "sid": sid,
                    "panel": panel,
                    "marker": m,
                    "method": meth,
                    "ana": ana,
                    "mc": mc,
                    "eff_ps": eff_ps,
                    "is_het": len(mc.alleles) >= 2,
                    "L": max_l,
                    "S": max_s,
                    "best": best_cand,
                }
            )

    promoted: List[Tuple[int, str, str, MarkerCall]] = []
    for (pname, marker_name), recs in by_marker.items():
        hets = [r for r in recs if r["is_het"]]
        homs = [r for r in recs if not r["is_het"]]
        if len(hets) < 2 or len(homs) < 1:
            continue
        mean_l = float(np.mean([r["L"] for r in hets]))
        mean_s = float(np.mean([r["S"] for r in hets]))
        for r in homs:
            cand = r["best"]
            if cand is None:
                continue
            ratio, direction, pk_idx = cand
            ok = (direction == "L" and ratio > 6.0 * mean_l and ratio >= 0.5) or (
                direction == "S" and ratio > 6.0 * mean_s and ratio >= 0.5
            )
            if not ok:
                continue
            m = r["marker"]
            ana = r["ana"]
            pt = ana.peaks[m.dye_index]
            eff_ps = r["eff_ps"]
            existing_scans = {a.scan for a in r["mc"].alleles}
            # Combine existing allele index + promoted peak index
            cur_idxs = [int(np.argmin(np.abs(pt.scan - sc))) for sc in existing_scans if len(pt.scan)]
            if pk_idx not in cur_idxs:
                cur_idxs.append(pk_idx)
            keep = np.array(cur_idxs, dtype=int)
            keep = keep[np.argsort(eff_ps[keep])]
            in_win_pu = bool(
                np.any(np.isfinite(eff_ps) & (eff_ps >= m.min_bp) & (eff_ps <= m.max_bp) & ana.pullup[m.dye_index])
            )
            off = offsets.get(m.name, ana.marker_offsets.get(m.name, (0.0, 1.0)))
            new_mc = _finalize_marker_call(ana, m, r["method"], keep, eff_ps, "XP" in r["mc"].flags, in_win_pu, offset=off)
            ana.calls[marker_name] = new_mc
            promoted.append((r["sid"], pname, marker_name, new_mc))
    return promoted


def quality_class(value: float, pass_thr: float, low_thr: float) -> str:
    if value >= pass_thr:
        return "pass"
    if value < low_thr:
        return "low"
    return "check"


# --------------------------------------------------------------- auto-binning
def auto_bins(sizes: List[float], repeat: int, tol: float = 0.0, min_count: int = 1):
    """Cluster observed allele sizes into bins."""
    x = np.sort(np.asarray([s for s in sizes if np.isfinite(s)], float))
    if len(x) == 0:
        return []
    gap = max(0.5, 0.35 * max(repeat, 1))
    groups, cur = [], [x[0]]
    for v in x[1:]:
        if v - cur[-1] > gap:
            groups.append(cur)
            cur = [v]
        else:
            cur.append(v)
    groups.append(cur)
    out = []
    for g in groups:
        if len(g) < min_count:
            continue
        g = np.asarray(g)
        c = float(np.median(g))
        hw = float(max(0.4, tol, 2 * g.std(ddof=1) if len(g) > 2 else 0.0))
        out.append((f"{round(c)}", round(c, 2), round(hw, 2), len(g)))
    return out


def generate_aflp_panel(
    panel_name: str,
    analyses: Sequence[SampleAnalysis],
    dyes: Sequence[str] = ("blue",),
    min_bp: float = 50.0,
    max_bp: float = 500.0,
    min_rfu: float = 50.0,
    bin_half_width: float = 0.50,
    min_samples: int = 2,
    kit: str = "AFLP_Panels",
) -> Panel:
    """Algorithmically generate an AFLP dominant panel and bin set from pooled peaks across calibrated samples."""
    panel = Panel(name=panel_name, kit=kit, binset=f"{panel_name}_Bins")
    hw = max(0.15, float(bin_half_width))
    gap_lim = 2.0 * hw
    max_span = 2.4 * hw
    min_n = max(1, int(min_samples))

    for d_name in dyes:
        if d_name not in DYE_COLOURS:
            continue
        d_idx = DYE_COLOURS.index(d_name)
        pts: List[Tuple[float, int]] = []
        for s_i, ana in enumerate(analyses):
            if ana is None or not ana.sizing.ok or d_idx >= len(ana.peaks):
                continue
            pt = ana.peaks[d_idx]
            ps = ana.peak_sizes[d_idx]
            pu = ana.pullup[d_idx]
            for j in range(len(pt)):
                sz = float(ps[j])
                if not np.isfinite(sz) or pu[j]:
                    continue
                if min_bp <= sz <= max_bp and float(pt.height[j]) >= min_rfu:
                    pts.append((sz, s_i))
        if not pts:
            continue
        pts.sort(key=lambda x: x[0])
        clusters: List[List[Tuple[float, int]]] = [[pts[0]]]
        for sz, s_i in pts[1:]:
            cur = clusters[-1]
            if (sz - cur[-1][0]) <= gap_lim and (sz - cur[0][0]) <= max_span:
                cur.append((sz, s_i))
            else:
                clusters.append([(sz, s_i)])

        bins: List[Bin] = []
        used_names: Set[str] = set()
        for cl in clusters:
            n_distinct = len({s_i for _, s_i in cl})
            if n_distinct < min_n:
                continue
            center = round(float(np.median([sz for sz, _ in cl])), 2)
            # Prevent overlapping neighbouring bins by clamping half-width to half midpoint gap
            b_name = f"{center:.1f}"
            if b_name in used_names:
                b_name = f"{center:.2f}"
            used_names.add(b_name)
            bins.append(Bin(name=b_name, size=center, left=round(hw, 2), right=round(hw, 2)))

        # Resolve any slight bin boundary overlap cleanly
        for k in range(len(bins) - 1):
            gap = bins[k + 1].size - bins[k].size
            if bins[k].right + bins[k + 1].left >= gap:
                half_g = max(0.10, round(0.45 * gap, 2))
                bins[k].right = min(bins[k].right, half_g)
                bins[k + 1].left = min(bins[k + 1].left, half_g)

        if bins:
            panel.markers.append(
                Marker(
                    name=f"AFLP_{d_name.capitalize()}",
                    dye=d_name,
                    min_bp=round(float(min_bp), 2),
                    max_bp=round(float(max_bp), 2),
                    repeat=1,
                    stutter_ratio=0.0,
                    bins=bins,
                )
            )
    return panel
