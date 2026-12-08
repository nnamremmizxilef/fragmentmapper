"""Internal size standard matching and scan -> base-pair calibration.

Ladder matching
---------------
Candidate peaks in the size-standard channel are matched to the expected
fragment lengths with dynamic programming. The cost of a match penalises
changes in local migration rate (scans per nucleotide) between successive
ladder intervals, which in capillary electrophoresis vary slowly with
fragment length. Leading/trailing fragments may be left unmatched (primer
peak masking, short run times) at a fixed penalty. This algorithm is our
own open-source design.

Calibration methods
-------------------
local_southern : reciprocal relation L = L0 + c / (m - m0), fitted exactly
    through three neighbouring standards, averaging the curve from the two
    standards below + one above with the curve from one below + two above
    (Elder & Southern 1983, Anal. Biochem. 128:227-231; Southern 1979,
    Anal. Biochem. 100:319-323). Standard method in capillary fragment analysis.
cubic_spline   : interpolating cubic spline through the standards.
poly2 / poly3  : global least-squares polynomials of order 2 or 3.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Sequence

import numpy as np
from scipy.interpolate import CubicSpline

from .peaks import find_trace_peaks

# Common internal size-standard fragment length definitions (nt).
BUILTIN_SIZE_STANDARDS = {
    "Standard_500_Orange": [35, 50, 75, 100, 139, 150, 160, 200, 250, 300, 340, 350, 400, 450, 490, 500],
    # 250 nt fragment is frequently excluded when showing mobility shift
    "Standard_500(-250)_Orange": [35, 50, 75, 100, 139, 150, 160, 200, 300, 340, 350, 400, 450, 490, 500],
    "Standard_500_Red": [35, 50, 75, 100, 139, 150, 160, 200, 250, 300, 340, 350, 400, 450, 490, 500],
    "Standard_500(-250)_Red": [35, 50, 75, 100, 139, 150, 160, 200, 300, 340, 350, 400, 450, 490, 500],
    "Standard_400HD_Red": [
        50, 60, 90, 100, 120, 150, 160, 180, 190, 200, 220, 240, 260, 280, 290, 300, 320, 340, 360, 380, 400,
    ],
    "Standard_500_23frag_Red": [
        70, 80, 90, 100, 120, 140, 160, 180, 190, 200, 220, 240, 260, 280, 300, 320, 340, 360, 380, 400, 450, 490, 500,
    ],
    "Standard_600_Orange": [
        20, 40, 60, 80, 100, 114, 120, 140, 160, 180, 200, 214, 220, 240, 250, 260,
        280, 300, 314, 320, 340, 360, 380, 400, 414, 420, 440, 460, 480, 500, 514,
        520, 540, 560, 580, 600,
    ],
}

SIZING_METHODS = ["local_southern", "cubic_spline", "poly3", "poly2"]


@dataclass
class SizingResult:
    ladder_scans: np.ndarray            # scans of matched standard peaks
    ladder_sizes: np.ndarray            # their nominal sizes (nt)
    method: str = "local_southern"
    sq: float = 0.0                     # sizing quality 0..1 (own definition)
    manual: bool = False
    unmatched_sizes: List[float] = field(default_factory=list)
    candidate_scans: np.ndarray = field(default_factory=lambda: np.zeros(0))
    sq_override: bool = False
    monotonic: bool = True

    @property
    def ok(self) -> bool:
        return len(self.ladder_scans) >= 4 and bool(self.monotonic)

    @property
    def cal_min_bp(self) -> float:
        return float(np.min(self.ladder_sizes)) if len(self.ladder_sizes) > 0 else float("nan")

    @property
    def cal_max_bp(self) -> float:
        return float(np.max(self.ladder_sizes)) if len(self.ladder_sizes) > 0 else float("nan")

    @property
    def completeness(self) -> float:
        n_matched = len(self.ladder_sizes)
        n_expected = n_matched + len(self.unmatched_sizes)
        return float(n_matched / n_expected) if n_expected > 0 else 0.0

    def to_dict(self) -> dict:
        return {
            "ladder_scans": [float(x) for x in self.ladder_scans],
            "ladder_sizes": [float(x) for x in self.ladder_sizes],
            "method": self.method,
            "sq": float(self.sq),
            "manual": self.manual,
            "unmatched_sizes": [float(x) for x in self.unmatched_sizes],
            "sq_override": bool(self.sq_override),
            "monotonic": bool(self.monotonic),
        }

    @classmethod
    def from_dict(cls, d: dict) -> "SizingResult":
        return cls(
            np.asarray(d["ladder_scans"], float),
            np.asarray(d["ladder_sizes"], float),
            d.get("method", "local_southern"),
            d.get("sq", 0.0),
            d.get("manual", False),
            d.get("unmatched_sizes", []),
            sq_override=bool(d.get("sq_override", False)),
            monotonic=bool(d.get("monotonic", True)),
        )

    def calibrator(self) -> "Calibrator":
        return Calibrator(self.ladder_scans, self.ladder_sizes, self.method)


# ---------------------------------------------------------------- calibration
def _southern3(m: np.ndarray, L: np.ndarray):
    """Exact reciprocal fit through 3 points; returns (m0, L0, c).

    (L - L0)(m - m0) = c  <=>  m*L = m0*L + L0*m + (c - L0*m0), linear in
    (m0, L0, d = c - L0*m0)."""
    A = np.column_stack([L, m, np.ones(3)])
    m0, L0, d = np.linalg.solve(A, m * L)
    return m0, L0, d + L0 * m0


def _southern3_stable(m: np.ndarray, L: np.ndarray):
    """Numerically stable centered Möbius form of Elder & Southern's 3-point hyperbola.

    Represents L(m) = L2 + a*(m - m2) / (1 + b*(m - m2)) passing exactly through
    (m0, L0), (m1, L1), (m2, L2). Algebraically identical to L0 + c/(m - m0)
    whenever the 3 points have non-zero curvature, and smoothly reduces to exact
    linear interpolation (b = 0) with full float64 precision when the 3 points
    are collinear or nearly collinear (eliminating catastrophic cancellation).
    """
    m1, m2, m3 = float(m[0]), float(m[1]), float(m[2])
    L1, L2, L3 = float(L[0]), float(L[1]), float(L[2])
    u1, u3 = m1 - m2, m3 - m2
    if abs(u1) < 1e-12 or abs(u3) < 1e-12 or abs(L3 - L1) < 1e-12:
        return None
    s1 = (L1 - L2) / u1
    s3 = (L3 - L2) / u3
    b = (s1 - s3) / (L3 - L1)
    a = 0.5 * (s1 * (1.0 + b * u1) + s3 * (1.0 + b * u3))
    return (m2, L2, a, b)


class Calibrator:
    """Maps scan numbers (float) to fragment size (nt)."""

    def __init__(self, scans: Sequence[float], sizes: Sequence[float], method: str = "local_southern"):
        order = np.argsort(scans)
        self.x = np.asarray(scans, float)[order]
        self.y = np.asarray(sizes, float)[order]
        self.method = method
        if len(self.x) < 4:
            raise ValueError("at least 4 matched standard peaks are required")
        if method == "local_southern":
            n = len(self.x)
            self._curves = [_southern3_stable(self.x[i : i + 3], self.y[i : i + 3]) for i in range(n - 2)]
        elif method == "cubic_spline":
            self._spline = CubicSpline(self.x, self.y, extrapolate=True)
        elif method in ("poly2", "poly3"):
            self._poly = np.polyfit(self.x, self.y, 2 if method == "poly2" else 3)
        else:
            raise ValueError(f"unknown sizing method {method}")
        self.monotonic = bool(
            np.all(np.diff(self.x) > 0) and np.all(np.diff(self.y) > 0) and self.is_monotonic()
        )

    def is_monotonic(self, n_grid: int = 1000) -> bool:
        """Verify strict monotonicity across the full calibrated domain [x[0], x[-1]]."""
        if len(self.x) < 2 or self.x[-1] <= self.x[0]:
            return False
        grid = np.linspace(self.x[0], self.x[-1], max(16, int(n_grid)))
        vals = self.size(grid)
        return bool(np.all(np.isfinite(vals)) and np.all(np.diff(vals) > 0))

    @staticmethod
    def _eval(curve, m):
        if curve is None:
            return np.full_like(m, np.nan)
        m2, L2, a, b = curve
        u = m - m2
        denom = 1.0 + b * u
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.where(np.abs(denom) > 1e-12, L2 + (a * u) / denom, np.nan)

    def size(self, scans, extrapolate: bool = False) -> np.ndarray:
        m = np.atleast_1d(np.asarray(scans, float))
        if self.method == "local_southern":
            out = np.full(m.shape, np.nan)
            n = len(self.x)
            idx = np.clip(np.searchsorted(self.x, m) - 1, 0, n - 2)
            for i in np.unique(idx):
                sel = idx == i
                vals = []
                if i - 1 >= 0:
                    vals.append(self._eval(self._curves[i - 1], m[sel]))
                if i + 2 <= n - 1:
                    vals.append(self._eval(self._curves[i], m[sel]))
                if vals:
                    stacked = np.vstack(vals)
                    valid_cols = np.any(np.isfinite(stacked), axis=0)
                    col_out = np.full(stacked.shape[1], np.nan)
                    if np.any(valid_cols):
                        col_out[valid_cols] = np.nanmean(stacked[:, valid_cols], axis=0)
                    out[sel] = col_out
                else:
                    out[sel] = np.nan
        elif self.method == "cubic_spline":
            out = self._spline(m)
        else:
            out = np.polyval(self._poly, m)
        if not extrapolate:
            out = np.where((m < self.x[0]) | (m > self.x[-1]), np.nan, out)
        return out

    def scan_of(self, size: float) -> float:
        """Inverse mapping (numerical), for plotting bins in scan space."""
        grid = np.linspace(self.x[0], self.x[-1], 4000)
        s = self.size(grid)
        ok = np.isfinite(s)
        return float(np.interp(size, s[ok], grid[ok]))


def sizing_quality(scans: np.ndarray, sizes: np.ndarray, ladder: Sequence[float]) -> float:
    """Sizing quality on a 0..1 scale combining full ladder completeness, interior continuity, and smoothness."""
    n = len(scans)
    if n < 6:
        return 0.0
    order = np.argsort(scans)
    x = np.asarray(scans, float)[order]
    s = np.asarray(sizes, float)[order]
    if np.any(np.diff(x) <= 0) or np.any(np.diff(s) <= 0):
        return 0.0
    lad = np.asarray(sorted(ladder), float)
    full_cov = min(n, len(lad)) / max(len(lad), 1)
    inside = lad[(lad >= s.min()) & (lad <= s.max())]
    interior_cov = n / max(len(inside), n)
    coverage = full_cov * (0.75 + 0.25 * interior_cov)
    r = np.polyval(np.polyfit(x, s, 4), x) - s
    fit = float(np.clip(1.0 - max(0.0, np.median(np.abs(r)) - 0.5) / 1.0, 0.0, 1.0))
    return float(np.clip(coverage * fit, 0.0, 1.0))


def refine_match(xm: np.ndarray, sm: np.ndarray, peaks_x: np.ndarray, ladder: Sequence[float],
                 tol_nt: float = 3.2, outlier_nt: float = 3.8, n_iter: int = 5):
    """Robust refinement of a ladder match.

    Uses iterative polynomial outlier rejection and local-slope endpoint
    prediction so terminal closely-spaced fragments (e.g. 490/500 nt with
    end-of-capillary compression) are captured reliably.
    """
    lad = np.asarray(sorted(ladder), float)
    px = np.sort(np.asarray(peaks_x, float))
    xm, sm = np.asarray(xm, float), np.asarray(sm, float)
    for _ in range(n_iter):
        if len(xm) < 5:
            break
        deg = 4 if len(xm) >= 9 else (3 if len(xm) >= 7 else 2)
        for _o in range(3):
            fwd = np.polyfit(xm, sm, deg)
            res = np.abs(np.polyval(fwd, xm) - sm)
            if res.max() <= outlier_nt or len(xm) <= 5:
                break
            keep = res < res.max()
            xm, sm = xm[keep], sm[keep]
        inv = np.polyfit(sm, xm, deg)
        # Local linear endpoint models (first 4 and last 4 matched points) avoid cubic run-off at 35/50 and 490/500
        k_end = min(4, len(xm))
        inv_low = np.polyfit(sm[:k_end], xm[:k_end], 1)
        inv_high = np.polyfit(sm[-k_end:], xm[-k_end:], 1)

        lo = np.searchsorted(lad, sm.min()) - 1
        hi = np.searchsorted(lad, sm.max()) + 1
        targets = lad[max(lo, 0) : min(hi + 1, len(lad))]
        new_x, new_s = [], []
        for idx_t, size in enumerate(targets):
            if size < sm.min():
                pred = float(np.polyval(inv_low, size))
                rate = abs(float(inv_low[0]))
            elif size > sm.max():
                pred = float(np.polyval(inv_high, size))
                rate = abs(float(inv_high[0]))
            else:
                pred = float(np.polyval(inv, size))
                rate = abs(float(np.polyval(np.polyder(inv), size)))
            rate = max(rate, 1.0)

            # Allow slightly wider window on terminal/tightly-spaced steps (e.g. 490 -> 500 nt)
            eff_tol = tol_nt * (1.35 if (size >= lad[-1] or size <= lad[0]) else 1.0)
            j = int(np.searchsorted(px, pred))
            best = None
            min_scan = (new_x[-1] + max(3.0, 0.35 * (size - new_s[-1]) * rate)) if new_x else -1e9
            for jj in (j - 2, j - 1, j, j + 1):
                if 0 <= jj < len(px) and px[jj] >= min_scan and abs(px[jj] - pred) <= eff_tol * rate:
                    if best is None or abs(px[jj] - pred) < abs(best - pred):
                        best = float(px[jj])
            if best is not None:
                new_x.append(best)
                new_s.append(float(size))
        new_x_arr, new_s_arr = np.asarray(new_x), np.asarray(new_s)
        if len(new_x_arr) == len(xm) and np.array_equal(new_x_arr, xm) and np.array_equal(new_s_arr, sm):
            break
        xm, sm = new_x_arr, new_s_arr
    return xm, sm


# --------------------------------------------------------------- matching
def _candidate_peaks(
    traces: np.ndarray,
    std_channel: int,
    min_height: float,
    max_candidates: int,
    n_expected: int = 16,
):
    pk = find_trace_peaks(traces[std_channel], min_height=min_height)
    if len(pk.scan) == 0:
        return np.zeros(0), np.zeros(0), np.zeros(0)
    scans, heights = pk.scan.astype(float), pk.height.astype(float)
    all_scans = scans.copy()
    others = [c for c in range(traces.shape[0]) if c != std_channel]
    tall = heights > 2.0 * np.median(heights)
    bad = np.zeros(len(scans), bool)
    for k, s in enumerate(scans.astype(int)):
        lo, hi = max(0, s - 2), s + 3
        if heights[k] >= 28000.0:
            # Saturated dye-front / primer-blob spike across multiple channels
            n_co = sum(traces[c, lo:hi].max() > 0.5 * heights[k] for c in others)
            bad[k] = n_co >= 2
        elif tall[k]:
            # True strong spectral pull-up from much taller peaks in >=2 other dyes
            n_co = sum(traces[c, lo:hi].max() > 1.5 * heights[k] for c in others)
            bad[k] = n_co >= 2
    scans, heights = scans[~bad], heights[~bad]
    if len(heights) > 5:
        # Estimate typical ladder amplitude from the top n_expected unsaturated peaks
        # (never diluted by low-amplitude background bumps when many noise peaks exist)
        unsat = heights[heights < 30000.0]
        pool = unsat if len(unsat) >= max(4, n_expected // 2) else heights
        top_k = min(len(pool), max(int(n_expected), 8))
        ref = float(np.median(np.sort(pool)[-top_k:]))
        keep = heights <= max(4.0 * ref, 500.0)
        scans, heights = scans[keep], heights[keep]
    if len(scans) > max_candidates:
        top = np.sort(np.argsort(heights)[-max_candidates:])
        scans, heights = scans[top], heights[top]
    return scans, heights, all_scans


def match_ladder(cand: np.ndarray, sizes: Sequence[float], max_end_skip: int = 4,
                 skip_penalty: float = 7.5, sigma: float = 0.085):
    """Dynamic programming assignment of ladder sizes to candidate scans."""
    x = np.asarray(cand, float)
    s = np.asarray(sizes, float)
    M, K = len(x), len(s)
    if M < 4 or K < 4:
        return np.zeros(0), np.zeros(0)
    INF = 1e18
    dx = x[None, :] - x[:, None]
    valid = dx > 0
    logdx = np.where(valid, np.log(np.where(valid, dx, 1.0)), 0.0)
    cost = np.full((M, M), INF)
    best_total, best_end = INF, None
    back: List[np.ndarray] = [None] * K
    layers: List[np.ndarray] = [None] * K
    for k in range(1, K):
        if k - 1 <= max_end_skip:
            init = np.where(valid.T, skip_penalty * (k - 1), INF)
            new_start = init < cost
            cost = np.where(new_start, init, cost)
            if back[k] is not None:
                back[k] = np.where(new_start, -1, back[k])
            else:
                back[k] = np.full((M, M), -1)
        layers[k] = cost
        if k >= K - 1 - max_end_skip:
            j, i = np.unravel_index(np.argmin(cost), cost.shape)
            tot = cost[j, i] + skip_penalty * (K - 1 - k)
            if tot < best_total:
                best_total, best_end = tot, (k, j, i)
        if k == K - 1:
            break
        lr1 = logdx - np.log(s[k] - s[k - 1])
        lr2 = logdx - np.log(s[k + 1] - s[k])
        step = np.minimum(((lr2[:, None, :] - lr1.T[:, :, None]) / sigma) ** 2, 25.0)
        step = np.where(valid.T[:, :, None] & valid[:, None, :], step, INF)
        tot = cost[:, :, None] + step
        arg = np.argmin(tot, axis=1)
        newc = np.take_along_axis(tot, arg[:, None, :], axis=1)[:, 0, :]
        cost = np.minimum(newc.T, INF)
        back[k + 1] = arg.T
    if best_end is None or best_total >= INF / 2:
        return np.zeros(0), np.zeros(0)
    k, j, i = best_end
    path = [(k, j), (k - 1, i)]
    while True:
        kk, jj = path[-2]
        _, ii = path[-1]
        prev = back[kk][jj, ii]
        if prev < 0:
            break
        path.append((kk - 2, prev))
    path = path[::-1]
    return x[[p[1] for p in path]], s[[p[0] for p in path]]


def size_sample(traces: np.ndarray, std_channel: int, sizes: Sequence[float],
                method: str = "local_southern", min_height: float = 50.0) -> SizingResult:
    """Detect, match and calibrate the internal size standard of one sample."""
    sizes = sorted(float(v) for v in sizes)
    max_cand = min(max(3 * len(sizes), 48), 72)
    cand, _, all_peaks = _candidate_peaks(
        traces, std_channel, min_height, max_candidates=max_cand, n_expected=len(sizes)
    )
    end_skip = max(4, len(sizes) // 4)
    ms, sz = match_ladder(cand, sizes, max_end_skip=end_skip)
    if len(ms) >= 5:
        ms, sz = refine_match(ms, sz, all_peaks, sizes)
    res = SizingResult(ms, sz, method, candidate_scans=all_peaks)
    res.unmatched_sizes = [v for v in sizes if v not in set(sz.tolist())]
    if len(ms) >= 4:
        try:
            cal = res.calibrator()
            res.monotonic = cal.monotonic
        except Exception:
            res.monotonic = False
        if res.ok:
            res.sq = sizing_quality(ms, sz, sizes)
    return res


def resize_manual(scans: Sequence[float], sizes: Sequence[float], ladder: Sequence[float],
                  method: str = "local_southern") -> SizingResult:
    """Sizing from a user-edited ladder assignment (Size Match Editor)."""
    order = np.argsort(scans)
    x, s = np.asarray(scans, float)[order], np.asarray(sizes, float)[order]
    res = SizingResult(x, s, method, manual=True)
    res.unmatched_sizes = [v for v in ladder if v not in set(s.tolist())]
    if len(x) >= 4:
        try:
            cal = res.calibrator()
            res.monotonic = cal.monotonic
        except Exception:
            res.monotonic = False
        if res.ok:
            res.sq = sizing_quality(x, s, ladder)
    return res
