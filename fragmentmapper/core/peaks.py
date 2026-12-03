"""Signal preprocessing and peak detection for electropherogram traces."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.ndimage import minimum_filter1d, uniform_filter1d
from scipy.signal import find_peaks, peak_widths

SMOOTHING = {"none": 1, "light": 3, "heavy": 5}  # moving-average window (scans)


def baseline_correct(y: np.ndarray, window: int = 51) -> np.ndarray:
    """Subtract a running-minimum baseline smoothed with a moving average
    ('rolling ball'-type estimate). window in scans; 0 disables."""
    if window <= 1:
        return y
    base = uniform_filter1d(minimum_filter1d(y, size=window, mode="nearest"), size=window, mode="nearest")
    return y - base


def preprocess(traces: np.ndarray, baseline_window: int = 51, smoothing: str = "light") -> np.ndarray:
    out = np.empty_like(traces, dtype=np.float32)
    w = SMOOTHING.get(smoothing, 1)
    for c in range(traces.shape[0]):
        y = traces[c].astype(np.float32)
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

    def __len__(self):
        return len(self.scan)

    def subset(self, mask) -> "PeakTable":
        return PeakTable(*(getattr(self, f)[mask] for f in
                           ("scan", "height", "area", "fwhm", "left", "right", "saturated")))


def find_trace_peaks(y: np.ndarray, min_height: float = 50.0, min_fwhm: float = 1.0,
                     offscale=None) -> PeakTable:
    """Local maxima >= min_height with prominence >= 0.5*min_height."""
    y = np.asarray(y, dtype=np.float64)
    idx, props = find_peaks(y, height=min_height, prominence=0.5 * min_height, plateau_size=1)
    if len(idx) == 0:
        z = np.zeros(0)
        return PeakTable(z.astype(int), z, z, z, z, z, z.astype(bool))
    w50 = peak_widths(y, idx, rel_height=0.5)[0]
    keep = w50 >= min_fwhm
    idx, w50 = idx[keep], w50[keep]
    plateau = props["plateau_sizes"][keep]
    _, _, l90, r90 = peak_widths(y, idx, rel_height=0.9)
    area = np.array([np.trapezoid(y[int(a) : int(np.ceil(b)) + 1]) for a, b in zip(l90, r90)])
    sat = plateau >= 3
    if offscale is not None and len(offscale):
        sat |= np.isin(idx, offscale) | np.isin(idx - 1, offscale) | np.isin(idx + 1, offscale)
    return PeakTable(idx.astype(int), y[idx], area, w50, l90, r90, sat)


def flag_pullup(tables, ratio: float = 0.1, window: int = 1):
    """Boolean mask per dye: peak lies within `window` scans of a peak in
    another dye that is >= 1/ratio times taller (spectral bleed-through)."""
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
