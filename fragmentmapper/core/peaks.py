"""Signal preprocessing, peak detection, and spectral crosstalk (pull-up) detection.

Includes:
  - Rolling-minimum baseline subtraction (default) and 3-pass peak-preserving
    baseline subtraction (Peccoud, 2025, PLOS ONE 20(2): e0318806).
  - Saturation-aware and shape-overlap spectral crosstalk detection identifying
    the offending dye channel (Peccoud, 2025, S1 Text).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional, Tuple

import numpy as np
from scipy.ndimage import minimum_filter1d, uniform_filter1d
from scipy.signal import find_peaks, peak_widths

_trapz = getattr(np, "trapezoid", getattr(np, "trapz", None))

SMOOTHING = {"none": 1, "light": 3, "heavy": 5}  # moving-average window (scans)
BASELINE_METHODS = ["rolling_min", "peak_preserving"]
CROSSTALK_MODES = ["enhanced", "simple"]


def baseline_correct(y: np.ndarray, window: int = 51) -> np.ndarray:
    """Subtract a running-minimum baseline smoothed with a moving average
    ('rolling ball'-type estimate). window in scans; 0 disables."""
    if window <= 1:
        return y
    base = uniform_filter1d(minimum_filter1d(y, size=window, mode="nearest"), size=window, mode="nearest")
    return y - base


def _delineate_contiguous_peaks(y: np.ndarray, threshold: float, rel_ratio: float) -> List[Tuple[int, int, int]]:
    """Delineate contiguous peaks (start, apex, end) via Peccoud (2025) S1 Text lines 7-14."""
    n = len(y)
    if n < 3:
        return []
    vals = y.tolist()
    peaks: List[Tuple[int, int, int]] = []
    l_val = vals[0]
    s_l = 0
    h_val = vals[0]
    s_h = 0
    for s_f, f in enumerate(vals):
        if f > h_val:
            h_val = f
            s_h = s_f
        elif h_val > threshold and l_val <= rel_ratio * h_val and f <= rel_ratio * h_val:
            peaks.append((s_l, s_h, s_f))
            # Next peak starts at this trough
            l_val = f
            s_l = s_f
            h_val = f
            s_h = s_f
            continue
        if f < l_val:
            l_val = f
            s_l = s_f
            if h_val <= threshold or l_val > rel_ratio * h_val:
                # Reset high watermark before a valid peak has risen
                if s_h < s_l:
                    h_val = f
                    s_h = s_f
    # Refine contiguous right boundaries: extend each peak's end to next peak's start
    if len(peaks) >= 2:
        refined = []
        for i in range(len(peaks) - 1):
            st, ap, _ = peaks[i]
            nxt_st = peaks[i + 1][0]
            refined.append((st, ap, max(ap, nxt_st)))
        refined.append(peaks[-1])
        return refined
    return peaks


def baseline_correct_peak_preserving(
    y: np.ndarray,
    min_height: float = 50.0,
    preserve_height: bool = True,
) -> np.ndarray:
    """Three-pass peak-preserving linear baseline subtraction (Peccoud, 2025, Fig. S1).

    Three rounds of peak delineation (r = 0.7, 0.7, 0.5) each followed by linear
    baseline segment subtraction between peak feet. When preserve_height is True,
    subtracts v = y_base * (h - f) / (h - y_base) inside peaks so peak feet drop
    to 0 RFU while true apex heights are preserved.
    """
    arr = np.asarray(y, dtype=np.float64).copy()
    n = len(arr)
    if n < 5:
        return arr.astype(np.float32)

    # Shift negative baseline noise floor up slightly only for ratio comparison; track raw offset
    floor = float(np.percentile(arr, 5))
    if floor < 0.0:
        arr -= floor
    thr = max(15.0, float(min_height))

    for r in (0.7, 0.7, 0.5):
        peaks = _delineate_contiguous_peaks(arr, thr, r)
        if not peaks:
            # Fallback gentle baseline subtraction if trace has no peaks above threshold
            arr = np.maximum(0.0, arr - float(np.percentile(arr, 20)))
            break
        out = arr.copy()
        prev_end = 0
        for st, ap, en in peaks:
            # Between previous peak and this peak: linear baseline subtraction
            if st > prev_end:
                seg = arr[prev_end : st + 1]
                base = np.linspace(arr[prev_end], arr[st], st - prev_end + 1)
                out[prev_end : st + 1] = np.maximum(0.0, seg - np.maximum(0.0, base))
            # Inside peak [st, en]
            if en > st:
                seg = arr[st : en + 1]
                base = np.linspace(arr[st], arr[en], en - st + 1)
                h = float(arr[ap])
                if preserve_height and h > 1e-6:
                    denom = np.maximum(h - base, 1e-6)
                    v = np.where(base > 0.0, base * (h - seg) / denom, 0.0)
                    v = np.maximum(0.0, v)
                else:
                    v = np.maximum(0.0, base)
                out[st : en + 1] = np.maximum(0.0, seg - v)
            prev_end = en
        if prev_end < n - 1:
            seg = arr[prev_end:n]
            base = np.linspace(arr[prev_end], arr[n - 1], n - prev_end)
            out[prev_end:n] = np.maximum(0.0, seg - np.maximum(0.0, base))
        arr = out
    return arr.astype(np.float32)


def preprocess(
    traces: np.ndarray,
    baseline_window: int = 51,
    smoothing: str = "light",
    baseline_method: str = "rolling_min",
    min_height: float = 50.0,
) -> np.ndarray:
    out = np.empty_like(traces, dtype=np.float32)
    w = SMOOTHING.get(smoothing, 1)
    for c in range(traces.shape[0]):
        y = traces[c].astype(np.float32)
        if baseline_method == "peak_preserving":
            y = baseline_correct_peak_preserving(y, min_height=min_height, preserve_height=True)
        else:
            y = baseline_correct(y, baseline_window)
        if w > 1:
            y = uniform_filter1d(y, size=w, mode="nearest")
        out[c] = y
    return out


@dataclass
class PeakTable:
    scan: np.ndarray       # int, apex scan
    height: np.ndarray     # RFU
    area: np.ndarray       # RFU x scans
    fwhm: np.ndarray       # scans
    left: np.ndarray       # scan, ~10 % height
    right: np.ndarray
    saturated: np.ndarray  # bool
    sat_scans: Optional[np.ndarray] = None  # int, count of saturated scans within peak

    def __post_init__(self):
        if self.sat_scans is None:
            self.sat_scans = self.saturated.astype(int)

    def __len__(self):
        return len(self.scan)

    def subset(self, mask) -> "PeakTable":
        return PeakTable(
            *(
                getattr(self, f)[mask]
                for f in ("scan", "height", "area", "fwhm", "left", "right", "saturated", "sat_scans")
            )
        )


def _contiguous_spans(scans: np.ndarray) -> List[Tuple[int, int]]:
    """Group sorted integer scan numbers into contiguous [start, end] intervals."""
    if scans is None or len(scans) == 0:
        return []
    s = np.unique(np.asarray(scans, dtype=int))
    if len(s) == 0:
        return []
    breaks = np.where(np.diff(s) > 1)[0]
    starts = np.concatenate(([0], breaks + 1))
    ends = np.concatenate((breaks, [len(s) - 1]))
    return [(int(s[a]), int(s[b])) for a, b in zip(starts, ends)]


def find_trace_peaks(
    y: np.ndarray,
    min_height: float = 50.0,
    min_fwhm: float = 1.0,
    offscale=None,
) -> PeakTable:
    """Local maxima >= min_height with prominence >= 0.5*min_height."""
    y = np.asarray(y, dtype=np.float64)
    idx, props = find_peaks(y, height=min_height, prominence=0.5 * min_height, plateau_size=1)
    if len(idx) == 0:
        z = np.zeros(0)
        return PeakTable(z.astype(int), z, z, z, z, z, z.astype(bool), z.astype(int))
    w50 = peak_widths(y, idx, rel_height=0.5)[0]
    keep = w50 >= min_fwhm
    idx, w50 = idx[keep], w50[keep]
    plateau = props["plateau_sizes"][keep]
    _, _, l90, r90 = peak_widths(y, idx, rel_height=0.9)
    area = np.array([_trapz(y[int(a) : int(np.ceil(b)) + 1]) for a, b in zip(l90, r90)])
    sat = plateau >= 3
    sat_cnt = np.where(sat, plateau.astype(int), 0)
    if offscale is not None and len(offscale):
        off_arr = np.sort(np.asarray(offscale, dtype=int))
        for k, (a, b, apex) in enumerate(zip(l90, r90, idx)):
            lo = max(0, int(np.floor(a)))
            hi = int(np.ceil(b))
            i0 = int(np.searchsorted(off_arr, lo, side="left"))
            i1 = int(np.searchsorted(off_arr, hi, side="right"))
            cnt = i1 - i0
            if cnt > 0:
                sat[k] = True
                sat_cnt[k] = max(int(sat_cnt[k]), cnt)
            elif np.any((off_arr >= apex - 1) & (off_arr <= apex + 1)):
                sat[k] = True
                sat_cnt[k] = max(int(sat_cnt[k]), 1)
    return PeakTable(idx.astype(int), y[idx], area, w50, l90, r90, sat, sat_cnt)


def flag_pullup(tables, ratio: float = 0.1, window: int = 1):
    """Simple legacy pull-up mask: peak lies within `window` scans of a peak in
    another dye that is >= 1/ratio times taller."""
    flags = []
    for d, t in enumerate(tables):
        f = np.zeros(len(t), bool)
        for e, u in enumerate(tables):
            if e == d or len(u) == 0 or len(t) == 0:
                continue
            pos = np.searchsorted(u.scan, t.scan)
            for off in (-1, 0):
                j = np.clip(pos + off, 0, len(u) - 1)
                near = np.abs(u.scan[j] - t.scan) <= window
                f |= near & (t.height <= ratio * u.height[j])
        flags.append(f)
    return flags


def detect_crosstalk(
    signal: np.ndarray,
    tables: List[PeakTable],
    offscale=None,
    ratio: float = 0.1,
    mode: str = "enhanced",
) -> Tuple[List[np.ndarray], List[np.ndarray]]:
    """Detect spectral crosstalk (pull-up) peaks and identify the causing dye channel.

    Returns (pullup_masks, pullup_sources) where pullup_sources[d][j] is the
    index of the offending dye channel (-1 if peak j is not crosstalk).

    When mode == 'enhanced', applies saturation-region & crater detection plus
    scaled shape-overlap (IoU >= 30%) and horizontal alignment (< 30% signed
    difference) criteria from Peccoud (2025, S1 Text pp. 2-4).
    """
    n_dyes, n_scans = signal.shape
    masks = [np.zeros(len(t), dtype=bool) for t in tables]
    sources = [np.full(len(t), -1, dtype=int) for t in tables]

    if mode == "simple":
        for d, t in enumerate(tables):
            if len(t) == 0:
                continue
            for j in range(len(t)):
                best_e, best_h = -1, 0.0
                s_j = int(t.scan[j])
                h_j = float(t.height[j])
                for e, u in enumerate(tables):
                    if e == d or len(u) == 0:
                        continue
                    pos = int(np.searchsorted(u.scan, s_j))
                    for off in (-1, 0):
                        k = int(np.clip(pos + off, 0, len(u) - 1))
                        if abs(int(u.scan[k]) - s_j) <= 1 and h_j <= ratio * float(u.height[k]):
                            if float(u.height[k]) > best_h:
                                best_h = float(u.height[k])
                                best_e = e
                if best_e >= 0:
                    masks[d][j] = True
                    sources[d][j] = best_e
        return masks, sources

    sig = np.asarray(signal, dtype=np.float64)

    # 1. Delineate saturated regions from offScaleScans (or plateau-saturated peaks if none recorded)
    sat_scans_list: List[np.ndarray] = []
    if offscale is not None and len(offscale):
        sat_scans_list.append(np.asarray(offscale, dtype=int))
    else:
        for t in tables:
            for k in np.where(t.saturated)[0]:
                a = max(0, int(np.floor(t.left[k])))
                b = min(n_scans - 1, int(np.ceil(t.right[k])))
                sat_scans_list.append(np.arange(a, b + 1, dtype=int))

    sat_regions: List[Tuple[int, int, int]] = []
    if sat_scans_list:
        all_sat = np.concatenate(sat_scans_list)
        for r0, r1 in _contiguous_spans(all_sat):
            if 0 <= r0 < n_scans:
                # Causing channel is the one with highest fluorescence at the FIRST scan of saturation (before clipping)
                cause_d = int(np.argmax(sig[:, r0]))
                sat_regions.append((r0, min(r1, n_scans - 1), cause_d))

    # Flag saturation-induced crosstalk and saturation-edge 'crater' artifacts
    for d, t in enumerate(tables):
        if len(t) == 0:
            continue
        for j in range(len(t)):
            apex = int(t.scan[j])
            h_j = float(t.height[j])
            for r0, r1, cause_d in sat_regions:
                if cause_d == d:
                    continue
                if r0 <= apex <= r1:
                    pre = float(sig[d, max(0, r0 - 1)])
                    post = float(sig[d, min(n_scans - 1, r1 + 1)])
                    if h_j >= 2.0 * max(pre, 0.0) and h_j >= 2.0 * max(post, 0.0):
                        masks[d][j] = True
                        sources[d][j] = cause_d
                        break
                elif (abs(apex - r0) <= 4 or abs(apex - r1) <= 4) and r1 >= r0:
                    # Crater artifact: small sharp spike at edge of saturated region dropping steeply inside
                    in_min = float(np.min(sig[d, r0 : r1 + 1]))
                    cause_h = float(sig[cause_d, r0])
                    if h_j < 0.45 * max(cause_h, 1.0) and in_min < 0.35 * max(h_j, 1.0):
                        masks[d][j] = True
                        sources[d][j] = cause_d
                        break

    # 2. Non-saturated shape-overlap (IoU >= 30%) and horizontal-alignment (< 30%) crosstalk
    # Collect candidate crosstalk pairs (d, j, cause_e, peak_ratio) first for cross-trace consistency check
    candidates: List[Tuple[int, int, int, float]] = []
    for d, t in enumerate(tables):
        if len(t) == 0:
            continue
        for j in range(len(t)):
            if masks[d][j]:
                continue
            apex = int(t.scan[j])
            h_j = float(t.height[j])
            if h_j <= 0.0:
                continue

            # Find channel with highest fluorescence at peak apex that is >= 1.6x taller
            best_e = -1
            best_he = 0.0
            for e in range(n_dyes):
                if e == d:
                    continue
                he = float(sig[e, apex])
                if he >= 1.6 * h_j and he > best_he:
                    best_he = he
                    best_e = e
            if best_e < 0:
                continue

            # Determine comparison span covering both peaks
            u = tables[best_e]
            l_j = max(0, int(np.floor(t.left[j])))
            r_j = min(n_scans - 1, int(np.ceil(t.right[j])))
            w0, w1 = l_j, r_j
            apex_e = apex
            if len(u) > 0:
                pos = int(np.searchsorted(u.scan, apex))
                k_e = int(np.clip(pos, 0, len(u) - 1))
                if pos > 0 and abs(int(u.scan[pos - 1]) - apex) < abs(int(u.scan[k_e]) - apex):
                    k_e = pos - 1
                if abs(int(u.scan[k_e]) - apex) <= 6:
                    apex_e = int(u.scan[k_e])
                    w0 = min(w0, max(0, int(np.floor(u.left[k_e]))))
                    w1 = max(w1, min(n_scans - 1, int(np.ceil(u.right[k_e]))))
            w0 = max(0, max(w0, apex - 25))
            w1 = min(n_scans - 1, min(w1, apex + 25))
            if w1 <= w0:
                continue

            yf = np.maximum(0.0, sig[d, w0 : w1 + 1])
            yc_raw = np.maximum(0.0, sig[best_e, w0 : w1 + 1])
            scale_ref = max(float(np.max(yc_raw)), best_he, 1e-6)
            yc = yc_raw * (h_j / scale_ref)

            # Criterion 1: Intersection / Union >= 30%
            inter = float(np.sum(np.minimum(yf, yc)))
            union = float(np.sum(np.maximum(yf, yc)))
            if union <= 1e-6 or (inter / union) < 0.30:
                continue

            # Criterion 2: Horizontal alignment via sign-flipped difference around each apex (< 30% combined area)
            comb_area = float(np.sum(yf) + np.sum(yc))
            if comb_area <= 1e-6:
                continue
            scans_w = np.arange(w0, w1 + 1)
            diff = yc - yf
            s1 = float(np.sum(np.where(scans_w > apex, -diff, diff)))
            s2 = float(np.sum(np.where(scans_w > apex_e, -diff, diff)))
            if abs(s1) >= 0.30 * comb_area or abs(s2) >= 0.30 * comb_area:
                continue

            candidates.append((d, j, best_e, h_j / best_he))

    # Criterion 3: Cross-trace ratio consistency (Peccoud 2025 lines 78-83)
    # Verify whether another tall peak in cause_e also exhibits signal in d at a similar ratio,
    # or accept directly if peak is clearly strong pull-up (<= ratio) or only one tall peak exists in cause_e.
    for d, j, e, r_obs in candidates:
        u = tables[e]
        other_tall = [k for k in range(len(u)) if abs(int(u.scan[k]) - int(tables[d].scan[j])) > 8 and float(u.height[k]) >= 0.4 * float(sig[e, int(tables[d].scan[j])])]
        if not other_tall or r_obs <= max(ratio, 0.12):
            masks[d][j] = True
            sources[d][j] = e
            continue
        # Check if at least one other tall peak in e also produces proportional signal in d
        consistent = False
        for k in other_tall:
            sc_k = int(u.scan[k])
            hk = float(u.height[k])
            if hk <= 0:
                continue
            d_at_k = float(np.max(sig[d, max(0, sc_k - 1) : min(n_scans, sc_k + 2)]))
            r_other = d_at_k / hk
            if 0.25 * r_obs <= r_other <= 3.5 * r_obs:
                consistent = True
                break
        if consistent:
            masks[d][j] = True
            sources[d][j] = e

    return masks, sources
