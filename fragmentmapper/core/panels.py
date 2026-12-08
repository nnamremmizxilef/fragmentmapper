"""Marker panels and allele bins, with standard tab-delimited text import/export.

Supports standard '<Kit>_Panels.txt' and '<Kit>_Bins.txt' tab-delimited kit
definitions distributed with public STR reference datasets such as the
seqinr R package (Charif & Lobry 2007).
"""
from __future__ import annotations

import json
import re
from dataclasses import asdict, dataclass, field
from typing import Dict, List, Optional

DYE_COLOURS = ["blue", "green", "yellow", "red", "orange", "purple"]
# High-contrast capillary dye palette (yellow channel displayed as dark slate for legibility on white)
DYE_HEX = {
    "blue": "#1D6FE8",
    "green": "#16A34A",
    "yellow": "#1E293B",
    "red": "#DC2626",
    "orange": "#EA580C",
    "purple": "#7C3AED",
}


def validate_dye(dye: str) -> str:
    """Validate and normalize a dye colour name against DYE_COLOURS."""
    d = str(dye or "").strip().lower()
    if d not in DYE_COLOURS:
        raise ValueError(f"Unknown dye colour: {dye!r} (expected one of {', '.join(DYE_COLOURS)})")
    return d


@dataclass
class Bin:
    name: str
    size: float
    left: float = 0.5
    right: float = 0.5
    virtual: bool = False

    def contains(self, s: float) -> bool:
        return self.size - self.left <= s <= self.size + self.right


@dataclass
class Marker:
    name: str
    dye: str
    min_bp: float
    max_bp: float
    repeat: int = 2
    stutter_ratio: float = 0.0
    control_alleles: str = ""
    allele_list: str = ""
    bins: List[Bin] = field(default_factory=list)

    def __post_init__(self) -> None:
        self.dye = validate_dye(self.dye)

    @property
    def dye_index(self) -> int:
        return DYE_COLOURS.index(validate_dye(self.dye))

    def bin_for(self, size: float) -> Optional[Bin]:
        hits = [b for b in self.bins if b.contains(size)]
        if not hits:
            return None
        return min(hits, key=lambda b: abs(b.size - size))


@dataclass
class Panel:
    name: str
    kit: str = ""
    binset: str = ""
    markers: List[Marker] = field(default_factory=list)

    def marker(self, name: str) -> Optional[Marker]:
        return next((m for m in self.markers if m.name == name), None)

    def to_json(self) -> str:
        return json.dumps(asdict(self))

    @classmethod
    def from_json(cls, s: str) -> "Panel":
        d = json.loads(s)
        markers = [
            Marker(**{**m, "bins": [Bin(**b) for b in m.get("bins", [])]})
            for m in d.pop("markers", [])
        ]
        return cls(markers=markers, **d)


# ------------------------------------------------------------------ parsing
def _lines(path: str) -> List[str]:
    with open(path, "rb") as fh:
        raw = fh.read().decode("latin-1")
    return [ln for ln in re.split(r"\r\n|\r|\n", raw)]


def _num(s: str):
    try:
        return float(s.strip())
    except ValueError:
        return None


def _parse_marker(fields: List[str]) -> Optional[Marker]:
    t = [f.strip() for f in fields if f.strip() != ""]
    if len(t) < 4:
        return None
    name = t[0]
    di = next((i for i, x in enumerate(t[1:4], 1) if x.lower() in DYE_COLOURS), None)
    if di is None:
        return None
    lo, hi = _num(t[di + 1]), _num(t[di + 2])
    if lo is None or hi is None:
        return None
    rest = t[di + 3 :]
    repeat, stutter, control, alleles = 2, 0.0, "", ""
    si = next(
        (
            i
            for i, x in enumerate(rest)
            if i >= 1
            and re.fullmatch(r"\d*\.\d+", x)
            and float(x) < 1
            and re.fullmatch(r"\d{1,2}", rest[i - 1])
        ),
        None,
    )
    if si is not None:
        repeat, stutter = int(rest[si - 1]), float(rest[si])
        control = " ".join(rest[: si - 1])
        tail = rest[si + 1 :]
        if tail and tail[0].lower() == "none":
            tail = tail[1:]
        alleles = " ".join(tail)
    elif rest and re.fullmatch(r"\d{1,2}", rest[0]):
        repeat = int(rest[0])
    return Marker(name, t[di].lower(), lo, hi, repeat, stutter, control, alleles.strip().rstrip(","))


def read_panels(path: str) -> List[Panel]:
    kit = ""
    panels: List[Panel] = []
    for ln in _lines(path):
        if not ln.strip() or ln.startswith("#"):
            continue
        f = ln.split("\t")
        key = f[0].strip().rstrip(":").lower()
        if key == "chemistry kit":
            kit = next((x.strip() for x in f[1:] if x.strip()), "")
        elif key in ("version", "kit type"):
            continue
        elif key == "panel":
            name = next((x.strip() for x in f[1:] if x.strip()), f"Panel{len(panels) + 1}")
            panels.append(Panel(name=name, kit=kit))
        elif panels:
            m = _parse_marker(f)
            if m:
                panels[-1].markers.append(m)
    return panels


def read_bins(path: str) -> Dict[str, Dict[str, List[Bin]]]:
    """Returns {panel_name: {marker_name: [Bin, ...]}}; also binset name under '__binset__'."""
    out: Dict[str, Dict[str, List[Bin]]] = {}
    binset = ""
    panel = marker = None
    for ln in _lines(path):
        if not ln.strip() or ln.startswith("#"):
            continue
        f = [x.strip() for x in ln.split("\t")]
        key = f[0].lower()
        if key == "binset name":
            binset = f[1] if len(f) > 1 else ""
        elif key == "panel name":
            panel = f[1]
            out.setdefault(panel, {})
        elif key == "marker name":
            marker = f[1]
            if panel is None:
                panel = ""
                out.setdefault(panel, {})
            out[panel].setdefault(marker, [])
        elif key in ("version", "chemistry kit"):
            continue
        elif marker is not None and len(f) >= 2 and _num(f[1]) is not None:
            left = _num(f[2]) if len(f) > 2 and _num(f[2]) is not None else 0.5
            right = _num(f[3]) if len(f) > 3 and _num(f[3]) is not None else 0.5
            virtual = any(x.lower() == "virtual" for x in f[4:])
            out[panel][marker].append(Bin(f[0], float(f[1]), left, right, virtual))
    out["__binset__"] = binset  # type: ignore[assignment]
    return out


def attach_bins(panels: List[Panel], bins: dict) -> None:
    binset = bins.get("__binset__", "")
    for p in panels:
        pb = bins.get(p.name, {})
        if pb:
            p.binset = binset
        for m in p.markers:
            if m.name in pb:
                m.bins = sorted(pb[m.name], key=lambda b: b.size)


# ------------------------------------------------------------------ writing
def write_panels(panels: List[Panel], path: str, kit: Optional[str] = None) -> None:
    kit = kit or (panels[0].kit if panels else "Kit") or "Kit"
    rows = ["Version\tGM v 3.0", "Kit type:\tMICROSATELLITE", f"Chemistry Kit\t{kit}\tnone"]
    for p in panels:
        rows.append(f"Panel\t{p.name}\tnull")
        for m in p.markers:
            alleles = m.allele_list or ", ".join(b.name for b in m.bins)
            rows.append(
                "\t".join(
                    [
                        m.name,
                        m.dye,
                        f"{m.min_bp:.2f}",
                        f"{m.max_bp:.2f}",
                        m.control_alleles or "",
                        str(m.repeat),
                        f"{m.stutter_ratio:.3f}",
                        "none",
                        alleles + ("," if alleles else ""),
                    ]
                )
            )
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("\r\n".join(rows) + "\r\n")


def write_bins(panels: List[Panel], path: str, binset: Optional[str] = None, kit: Optional[str] = None) -> None:
    kit = kit or (panels[0].kit if panels else "Kit") or "Kit"
    binset = binset or (panels[0].binset if panels else "") or f"{kit}_Bins"
    rows = ["Version\tGM v 3.0", f"Chemistry Kit\t{kit}", f"BinSet Name\t{binset}"]
    for p in panels:
        rows.append(f"Panel Name\t{p.name}")
        for m in p.markers:
            rows.append(f"Marker Name\t{m.name}")
            for b in m.bins:
                row = f"{b.name}\t{b.size:.2f}\t{b.left:.2f}\t{b.right:.2f}"
                rows.append(row + ("\tvirtual" if b.virtual else ""))
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write("\r\n".join(rows) + "\r\n")


def load_panel_kit(panels_path: str, bins_path: Optional[str] = None) -> List[Panel]:
    panels = read_panels(panels_path)
    if bins_path:
        attach_bins(panels, read_bins(bins_path))
    return panels
