"""Analysis pipeline: preprocessing -> sizing -> peak detection -> allele calls.

Quality flags (open-source rule set for Sizing Quality and Genotype Quality):
  SQ  sizing quality below threshold      OB  peak outside any bin ('?')
  LP  allele peak below min height        HB  heterozygote imbalance
  XP  more candidate peaks than ploidy    SP  saturated (off-scale) peak
  PU  allele peak flagged as pull-up      NC  no call
GQ = 1 - sum(weights of raised flags), clipped to 0..1.
"""
from __future__ import annotations

import json
from dataclasses import asdict, dataclass, field
from typing import Dict, List, Optional

import numpy as np

from .panels import DYE_COLOURS, Marker, Panel
from .peaks import PeakTable, find_trace_peaks, flag_pullup, preprocess
from .sizing import SizingResult, size_sample

FLAG_WEIGHTS = {
    "SQ": 1.0,
    "NC": 1.0,
    "OB": 0.5,
    "LP": 0.3,
    "HB": 0.3,
    "XP": 0.2,
    "SP": 0.5,
    "PU": 0.3,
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
    baseline_window: int = 51        # scans; 0 = off
    smoothing: str = "light"         # none | light | heavy
    min_fwhm: float = 1.0            # scans
    size_range: tuple = (0.0, 2000.0)
    ploidy: int = 2                  # max alleles called per marker
    min_het_ratio: float = 0.25      # minor/major peak height to call heterozygote
    stutter_filter: bool = True
    stutter_default: float = 0.15    # used when the marker defines none
    pullup_ratio: float = 0.1
    sq_pass: float = 0.75
    sq_low: float = 0.25
    gq_pass: float = 0.75
    gq_low: float = 0.25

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
        AnalysisMethod(name="Microsatellite Default"),
        AnalysisMethod(
            name="Polyploid Microsatellite (4n)",
            ploidy=4,
            min_height={d: 40.0 for d in DYE_COLOURS},
            min_het_ratio=0.15,
            stutter_filter=True,
            stutter_default=0.12,
        ),
        AnalysisMethod(
            name="Low-Input / High Sensitivity",
            ploidy=2,
            min_height={d: 20.0 for d in DYE_COLOURS},
            size_std_min_height=25.0,
            smoothing="heavy",
            min_het_ratio=0.20,
        ),
        AnalysisMethod(
            name="Strict QC (High Stringency)",
            ploidy=2,
            min_height={d: 150.0 for d in DYE_COLOURS},
            min_het_ratio=0.35,
            pullup_ratio=0.08,
            sq_pass=0.85,
            gq_pass=0.85,
        ),
        AnalysisMethod(
            name="Dominant / AFLP (Presence-Absence)",
            ploidy=8,
            sizing_method="cubic_spline",
            min_height={d: 50.0 for d in DYE_COLOURS},
            min_het_ratio=0.10,
            stutter_filter=False,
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

    def allele_names(self, ploidy: int = 2) -> List[str]:
        names = [a.allele for a in self.alleles]
        if len(names) == 1 and ploidy >= 2:
            names = names * 2  # diploid homozygote shown as A/A
        return names

    def to_dict(self):
        return asdict(self)

    @classmethod
    def from_dict(cls, d):
        d = dict(d)
        d["alleles"] = [AlleleCall(**a) for a in d.get("alleles", [])]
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


def gq_from_flags(flags: List[str]) -> float:
    return float(np.clip(1.0 - sum(FLAG_WEIGHTS.get(f, 0.2) for f in set(flags)), 0.0, 1.0))


def analyse_traces(
    traces: np.ndarray,
    std_channel: int,
    ladder,
    method: AnalysisMethod,
    panel: Optional[Panel] = None,
    sizing: Optional[SizingResult] = None,
    offscale=None,
) -> SampleAnalysis:
    sig = preprocess(traces, method.baseline_window, method.smoothing)
    if sizing is None or not sizing.ok:
        sizing = size_sample(sig, std_channel, ladder, method.sizing_method, method.size_std_min_height)
    elif not sizing.manual and sizing.method != method.sizing_method:
        sizing = SizingResult(
            sizing.ladder_scans,
            sizing.ladder_sizes,
            method.sizing_method,
            sizing.sq,
            sizing.manual,
            sizing.unmatched_sizes,
        )
    n = sig.shape[1]
    if sizing.ok:
        cal = sizing.calibrator()
        sizes = cal.size(np.arange(n))
    else:
        cal, sizes = None, np.full(n, np.nan)
    peaks, psizes = [], []
    for d in range(sig.shape[0]):
        colour = DYE_COLOURS[d] if d < len(DYE_COLOURS) else "blue"
        pt = find_trace_peaks(sig[d], method.min_height.get(colour, 50), method.min_fwhm, offscale)
        peaks.append(pt)
        psizes.append(cal.size(pt.scan) if cal is not None else np.full(len(pt), np.nan))
    pull = flag_pullup(peaks, method.pullup_ratio)
    res = SampleAnalysis(sizing, sig, sizes, peaks, psizes, pull)
    if panel is not None:
        for m in panel.markers:
            res.calls[m.name] = call_marker(res, m, method)
    return res


def call_marker(res: SampleAnalysis, m: Marker, method: AnalysisMethod) -> MarkerCall:
    d = m.dye_index
    mc = MarkerCall(m.name, m.dye)
    if not res.sizing.ok or d >= len(res.peaks):
        mc.flags = ["SQ", "NC"]
        mc.gq = 0.0
        return mc
    pt, ps, pu = res.peaks[d], res.peak_sizes[d], res.pullup[d]
    sel = np.where(np.isfinite(ps) & (ps >= m.min_bp) & (ps <= m.max_bp) & ~pu)[0]
    pullup_in_range = np.any(np.isfinite(ps) & (ps >= m.min_bp) & (ps <= m.max_bp) & pu)
    if len(sel) == 0:
        mc.flags = ["NC"] + (["SQ"] if res.sizing.sq < method.sq_low else [])
        mc.gq = 0.0
        return mc
    keep = []
    ratio = m.stutter_ratio if m.stutter_ratio > 0 else method.stutter_default
    for i in sel:
        is_stutter = False
        if method.stutter_filter:
            for j in sel:
                if j == i or pt.height[j] <= pt.height[i]:
                    continue
                if abs((ps[j] - ps[i]) - m.repeat) <= 0.6 and pt.height[i] <= ratio * pt.height[j]:
                    is_stutter = True
                    break
        if not is_stutter:
            keep.append(i)
    keep = np.array(keep, int)
    hmax = pt.height[keep].max()
    keep = keep[pt.height[keep] >= method.min_het_ratio * hmax]
    flags = []
    if len(keep) > method.ploidy:
        flags.append("XP")
    keep = keep[np.argsort(-pt.height[keep])][: method.ploidy]
    keep = keep[np.argsort(ps[keep])]
    for i in keep:
        b = m.bin_for(ps[i])
        name = b.name if b is not None else ("?" if m.bins else f"{ps[i]:.0f}")
        if b is None and m.bins:
            flags.append("OB")
        mc.alleles.append(AlleleCall(name, float(ps[i]), float(pt.height[i]), float(pt.area[i]), int(pt.scan[i])))
        if pt.saturated[i]:
            flags.append("SP")
    if len(mc.alleles) == 2 and min(a.height for a in mc.alleles) < 0.5 * max(a.height for a in mc.alleles):
        flags.append("HB")
    thr = method.min_height.get(m.dye, 50)
    if any(a.height < 2 * thr for a in mc.alleles):
        flags.append("LP")
    if pullup_in_range and not mc.alleles:
        flags.append("PU")
    if res.sizing.sq < method.sq_pass:
        flags.append("SQ")
    mc.flags = sorted(set(flags))
    mc.gq = gq_from_flags(mc.flags)
    return mc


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
