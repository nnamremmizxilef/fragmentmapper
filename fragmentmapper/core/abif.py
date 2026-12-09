"""Reader for capillary-electrophoresis trace files (.fsa, .hid, .ab1).

Implements the binary directory structure of standard .fsa / .ab1 trace files.
Files are opened strictly read-only and are never modified.

Only the metadata tags needed for fragment analysis are decoded eagerly; trace
arrays are decoded on request, so header-only scans of large archives
are cheap.
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import os
import struct
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Tuple

import numpy as np

# Element type codes from the ABIF specification
_BYTE, _CHAR, _WORD, _SHORT, _LONG = 1, 2, 3, 4, 5
_FLOAT, _DOUBLE, _DATE, _TIME = 7, 8, 10, 11
_PSTRING, _CSTRING = 18, 19

_NUMERIC = {
    _BYTE: ">B",
    _WORD: ">H",
    _SHORT: ">h",
    _LONG: ">i",
    _FLOAT: ">f",
    _DOUBLE: ">d",
}

_TYPE_NAMES = {
    _BYTE: "uint8",
    _CHAR: "char",
    _WORD: "uint16",
    _SHORT: "int16",
    _LONG: "int32",
    _FLOAT: "float32",
    _DOUBLE: "float64",
    _DATE: "date",
    _TIME: "time",
    _PSTRING: "pString",
    _CSTRING: "cString",
}

# Electrophoresis run telemetry tags (EPT: voltage, current, power, oven temperature)
EPT_TAGS = [
    ("DATA", 5, "Voltage (kV)", 0.01),       # stored in 10 V units (1500 -> 15.0 kV)
    ("DATA", 6, "Current (µA)", 1.0),        # microamperes
    ("DATA", 7, "Power (W)", 0.1),           # stored in 0.1 W (100 mW) units
    ("DATA", 8, "Oven Temp (°C)", 1.0),      # degrees Celsius
]

# Trace tags. In fragment-analysis files DATA1-4 (+DATA105, DATA106 for 5/6
# dyes) hold the dye-separated, non-baseline-corrected signal that fragment
# analysis software works from. DATA9-12 (+205) are "analysed" channels that
# exist mainly in sequencing (.ab1) files and are only used as a fallback.
RAW_TAGS = [("DATA", 1), ("DATA", 2), ("DATA", 3), ("DATA", 4), ("DATA", 105), ("DATA", 106)]
ANALYSED_TAGS = [("DATA", 9), ("DATA", 10), ("DATA", 11), ("DATA", 12), ("DATA", 205), ("DATA", 206)]

# Conventional capillary-electrophoresis dye colour names by channel position
DYE_COLOURS = ["blue", "green", "yellow", "red", "orange", "purple"]


class ABIFError(Exception):
    pass


@dataclass
class DirEntry:
    name: str
    number: int
    etype: int
    esize: int
    nelem: int
    dsize: int
    offset: int  # absolute offset, or -1 if data is stored inline
    inline: bytes


@dataclass
class FsaHeader:
    """Metadata of an FSA file; cheap to obtain (no trace decoding)."""

    path: str
    file_name: str
    sample_name: str = ""
    well: str = ""
    run_name: str = ""
    container: str = ""
    instrument: str = ""
    model: str = ""
    run_start: Optional[str] = None  # ISO timestamp
    dye_set: str = ""
    size_standard: str = ""
    dye_names: List[str] = field(default_factory=list)
    n_dyes: int = 0
    n_scans: int = 0
    data_kind: str = ""  # 'analysed' or 'raw'
    sha1: str = ""


class AbifFile:
    """Lazy ABIF reader. `AbifFile(path).header()` / `.traces()`."""

    def __init__(self, path: str):
        self.path = os.fspath(path)
        try:
            with open(self.path, "rb") as fh:
                self._buf = fh.read()
        except OSError as exc:
            raise ABIFError(f"{self.path}: could not read file ({exc})") from exc
        if len(self._buf) < 34 or self._buf[:4] != b"ABIF":
            raise ABIFError(f"{self.path}: not a valid ABIF file")
        try:
            self.version = struct.unpack(">H", self._buf[4:6])[0]
            self.entries: Dict[Tuple[str, int], DirEntry] = {}
            self._read_directory()
        except ABIFError:
            raise
        except (struct.error, ValueError, IndexError, OverflowError) as exc:
            raise ABIFError(f"{self.path}: malformed ABIF directory ({exc})") from exc

    # ------------------------------------------------------------------ io
    def _read_entry(self, off: int) -> DirEntry:
        if off < 0 or off + 28 > len(self._buf):
            raise ABIFError(f"{self.path}: truncated directory entry at offset {off}")
        raw = self._buf[off : off + 28]
        name, number, etype, esize, nelem, dsize, doff, _ = struct.unpack(">4sihhiiii", raw)
        inline = raw[20:24]
        offset = -1 if dsize <= 4 else doff
        return DirEntry(name.decode("latin-1"), number, etype, esize, nelem, dsize, offset, inline)

    def _read_directory(self) -> None:
        root = self._read_entry(6)
        if root.nelem < 0 or root.offset < 0 or root.offset + 28 * root.nelem > len(self._buf):
            raise ABIFError(f"{self.path}: corrupt directory")
        for i in range(root.nelem):
            e = self._read_entry(root.offset + 28 * i)
            self.entries[(e.name, e.number)] = e

    def _bytes(self, e: DirEntry) -> bytes:
        if e.dsize < 0:
            raise ABIFError(f"{self.path}: negative data size in tag ({e.name}, {e.number})")
        if e.offset < 0:
            return e.inline[: e.dsize]
        if e.offset + e.dsize > len(self._buf):
            raise ABIFError(f"{self.path}: truncated tag payload ({e.name}, {e.number})")
        return self._buf[e.offset : e.offset + e.dsize]

    def has(self, name: str, number: int = 1) -> bool:
        return (name, number) in self.entries

    def get(self, name: str, number: int = 1, default=None):
        """Decode one tag. Returns str, number, tuple or numpy array."""
        e = self.entries.get((name, number))
        if e is None:
            return default
        try:
            data = self._bytes(e)
        except ABIFError:
            return default
        t = e.etype
        try:
            if t == _CHAR:
                return data.rstrip(b"\x00").decode("latin-1")
            if t == _PSTRING:
                return data[1 : 1 + data[0]].decode("latin-1") if data else ""
            if t == _CSTRING:
                return data.split(b"\x00", 1)[0].decode("latin-1")
            if t == _DATE:
                y, m, d = struct.unpack(">hBB", data[:4])
                return _dt.date(y, m, d)
            if t == _TIME:
                h, mi, s, hs = struct.unpack(">BBBB", data[:4])
                return _dt.time(h, mi, s, hs * 10000)
            if t in _NUMERIC:
                dt = np.dtype(_NUMERIC[t])
                if e.nelem < 0 or len(data) < e.nelem * dt.itemsize:
                    return default
                arr = np.frombuffer(data, dtype=dt, count=e.nelem)
                return arr.item() if e.nelem == 1 else arr.astype(arr.dtype.newbyteorder("="))
        except (struct.error, ValueError, IndexError, OverflowError):
            return default
        return data  # unknown / user type: raw bytes

    def _get_str(self, name: str, number: int = 1, default: str = "") -> str:
        """Decode a metadata tag as a safe string (never leaking raw encrypted bytes)."""
        v = self.get(name, number, None)
        if v is None:
            return default
        if isinstance(v, str):
            return v
        if isinstance(v, (bytes, bytearray)):
            return default
        return str(v)

    def is_encrypted(self) -> bool:
        """Return True if trace DATA tags use encrypted ABIF v3.00 element types (etype >= 28)."""
        for tag in RAW_TAGS + ANALYSED_TAGS:
            e = self.entries.get(tag)
            if e is not None and e.etype >= 28:
                return True
        return False

    # ------------------------------------------------------------- traces
    def trace_tags(self) -> Tuple[List[Tuple[str, int]], str]:
        tags = [t for t in RAW_TAGS if t in self.entries]
        if len(tags) >= 4:
            return tags, "raw"
        tags = [t for t in ANALYSED_TAGS if t in self.entries]
        return tags, "analysed"

    def traces(self, kind: str = "auto", apply_matrix: bool = True) -> np.ndarray:
        """Return an (n_dyes, n_scans) float32 array of dye-separated fluorescence.

        For legacy single-capillary instruments (e.g. model 310) that store raw
        CCD filter channels with a positive dark-current baseline alongside a
        spectral multicomponent matrix ``MTRX(4)``, baseline subtraction and
        spectral deconvolution are applied automatically when *apply_matrix* is True.
        """
        if self.is_encrypted():
            raise ABIFError(
                f"{self.path}: encrypted ABIF v{self.version / 100:.2f} .hid trace tags are not "
                "supported; please export unencrypted .fsa/.hid traces from the instrument"
            )
        if kind == "raw":
            tags = [t for t in RAW_TAGS if t in self.entries]
            resolved_kind = "raw"
        elif kind == "analysed":
            tags = [t for t in ANALYSED_TAGS if t in self.entries]
            resolved_kind = "analysed"
        else:
            tags, resolved_kind = self.trace_tags()
        if not tags:
            raise ABIFError(f"{self.path}: no trace data")
        arrs = []
        for t in tags:
            raw_v = self.get(*t)
            if isinstance(raw_v, (bytes, bytearray)) or raw_v is None:
                raise ABIFError(f"{self.path}: unsupported/encrypted trace payload in {t}")
            arrs.append(np.asarray(raw_v, dtype=np.float32))
        n = min(len(a) for a in arrs)
        mat = np.vstack([a[:n] for a in arrs])

        # Apply embedded multicomponent matrix MTRX(4) for un-deconvolved legacy CCD files.
        # Standard ABIF MTRX(4) stores the scaled (x1000) inverse spectral-overlap matrix
        # (positive diagonal, negative off-diagonals). Verify matrix orientation & conditioning
        # before applying so a forward (positive off-diagonal) or singular matrix is handled safely.
        if apply_matrix and resolved_kind == "raw" and ("MTRX", 4) in self.entries:
            mtrx_raw = self.get("MTRX", 4)
            n_ch = mat.shape[0]
            if (
                isinstance(mtrx_raw, np.ndarray)
                and mtrx_raw.size == n_ch * n_ch
                and all(float(np.median(mat[c])) > 100.0 for c in range(n_ch))
            ):
                M = mtrx_raw.astype(np.float64).reshape(n_ch, n_ch) / 1000.0
                if np.all(np.isfinite(M)) and np.all(np.diag(M) > 0):
                    off_mask = ~np.eye(n_ch, dtype=bool)
                    off = M[off_mask]
                    n_neg = int(np.sum(off < -1e-6))
                    n_pos = int(np.sum(off > 1e-6))
                    M_inv: Optional[np.ndarray] = None
                    if n_neg >= n_pos:
                        # Already an inverse spectral deconvolution matrix (standard ABIF MTRX(4))
                        M_inv = M
                    else:
                        # Forward spectral-overlap matrix (positive off-diagonals): invert if well-conditioned
                        try:
                            if float(np.linalg.cond(M)) < 1e4:
                                cand = np.linalg.inv(M)
                                if np.all(np.isfinite(cand)) and np.all(np.diag(cand) > 0):
                                    M_inv = cand
                        except np.linalg.LinAlgError:
                            M_inv = None
                    if M_inv is not None:
                        from .peaks import baseline_correct

                        bc = np.vstack([baseline_correct(mat[c], window=101) for c in range(n_ch)]).astype(np.float64)
                        deconv = np.maximum(0.0, M_inv @ bc)
                        if np.all(np.isfinite(deconv)):
                            mat = deconv.astype(np.float32)
        return mat

    def offscale_scans(self) -> np.ndarray:
        v = self.get("OfSc", 1)
        if v is None or isinstance(v, (bytes, bytearray)):
            return np.zeros(0, dtype=np.int64)
        return np.atleast_1d(np.asarray(v, dtype=np.int64))

    def dye_names(self) -> List[str]:
        n = self.get("Dye#", 1) or len(self.trace_tags()[0])
        return [self._get_str("DyeN", i) or f"Dye{i}" for i in range(1, int(n) + 1)]

    def ept_telemetry(self) -> Dict[str, np.ndarray]:
        """Return electrophoresis run telemetry arrays (Voltage, Current, Power, Oven Temp) if present."""
        out: Dict[str, np.ndarray] = {}
        for tag, num, label, scale in EPT_TAGS:
            if (tag, num) in self.entries:
                v = self.get(tag, num)
                if isinstance(v, np.ndarray) and len(v) > 1:
                    out[label] = np.asarray(v, dtype=np.float64) * scale
        return out

    def all_tags(self) -> List[Tuple[str, int, str, int, str]]:
        """Return sorted list of (tag_name, number, type_label, count, formatted_value) for all ABIF tags."""
        rows: List[Tuple[str, int, str, int, str]] = []
        for (name, num), entry in sorted(self.entries.items()):
            tname = _TYPE_NAMES.get(entry.etype, f"type({entry.etype})")
            val = self.get(name, num)
            if isinstance(val, np.ndarray):
                if len(val) <= 8:
                    preview = ", ".join(str(x) for x in val.tolist())
                else:
                    preview = (
                        f"[{len(val):,} values]  min={float(np.min(val)):g}, "
                        f"median={float(np.median(val)):g}, max={float(np.max(val)):g}"
                    )
            elif isinstance(val, (bytes, bytearray)):
                preview = f"<{len(val)} bytes>"
            elif isinstance(val, (_dt.date, _dt.time)):
                preview = val.isoformat()
            else:
                preview = str(val)
            rows.append((name, num, tname, entry.nelem, preview))
        return rows

    # ------------------------------------------------------------- header
    def header(self) -> FsaHeader:
        tags, kind = self.trace_tags()
        run_start = None
        d, t = self.get("RUND", 1), self.get("RUNT", 1)
        if isinstance(d, _dt.date):
            run_start = _dt.datetime.combine(d, t if isinstance(t, _dt.time) else _dt.time()).isoformat()
        n_scans = self.get("SCAN", 1)
        if not isinstance(n_scans, int):
            n_scans = self.entries[tags[0]].nelem if tags else 0
        return FsaHeader(
            path=os.path.abspath(self.path),
            file_name=os.path.basename(self.path),
            sample_name=self._get_str("SpNm", 1) or self._get_str("SMPL", 1),
            well=self._get_str("TUBE", 1),
            run_name=self._get_str("RunN", 1),
            container=self._get_str("CTNM", 1) or self._get_str("CTID", 1),
            instrument=self._get_str("MCHN", 1),
            model=self._get_str("MODL", 1),
            run_start=run_start,
            dye_set=self._get_str("DySN", 1),
            size_standard=self._get_str("StdF", 1),
            dye_names=self.dye_names(),
            n_dyes=len(tags),
            n_scans=int(n_scans),
            data_kind="encrypted" if self.is_encrypted() else kind,
            sha1=hashlib.sha1(self._buf).hexdigest(),
        )


def read_header(path: str) -> FsaHeader:
    return AbifFile(path).header()


def read_traces(path: str, kind: str = "auto") -> np.ndarray:
    return AbifFile(path).traces(kind)
