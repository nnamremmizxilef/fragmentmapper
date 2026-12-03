"""Genotype table import/export in standard tab-delimited text format.

Export columns: Sample File, Sample Name, Panel, Marker, Dye, Allele 1..n,
Size 1..n, Height 1..n, Peak Area 1..n, GQ, Flags, Edited, Comments.
Import is column-name driven (case-insensitive) so historical genotype tables
exported with any column selection/order can be read, as long as they
contain 'Sample File' or 'Sample Name', 'Marker' and 'Allele 1'.
"""
from __future__ import annotations

import csv
import re
from typing import Dict, Iterable, List


def write_genotype_table(rows: Iterable[dict], path: str, n_alleles: int = 2) -> int:
    head = ["Sample File", "Sample Name", "Panel", "Marker", "Dye"]
    head += [f"Allele {i}" for i in range(1, n_alleles + 1)]
    head += [f"Size {i}" for i in range(1, n_alleles + 1)]
    head += [f"Height {i}" for i in range(1, n_alleles + 1)]
    head += [f"Peak Area {i}" for i in range(1, n_alleles + 1)]
    head += ["GQ", "Flags", "Edited", "Comments"]
    n = 0
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\r\n")
        w.writerow(head)
        for r in rows:
            al = r.get("alleles", [])
            names = [a["allele"] for a in al]
            if len(names) == 1 and n_alleles >= 2:
                al = al * 2
                names = names * 2

            def col(key, fmt):
                v = [fmt(a[key]) for a in al[:n_alleles]]
                return v + [""] * (n_alleles - len(v))

            w.writerow(
                [
                    r.get("file_name", ""),
                    r.get("sample_name", ""),
                    r.get("panel", ""),
                    r.get("marker", ""),
                    r.get("dye", ""),
                ]
                + (names[:n_alleles] + [""] * (n_alleles - len(names[:n_alleles])))
                + col("size", lambda x: f"{x:.2f}")
                + col("height", lambda x: f"{x:.0f}")
                + col("area", lambda x: f"{x:.0f}")
                + [
                    f"{r.get('gq', 0):.2f}",
                    " ".join(r.get("flags", [])),
                    "yes" if r.get("edited") else "",
                    r.get("comment", ""),
                ]
            )
            n += 1
    return n


def read_genotype_table(path: str) -> List[Dict]:
    """Returns rows: {sample_file, sample_name, panel, marker, alleles[], sizes[], heights[]}."""
    with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        text = fh.read()
    lines = [ln for ln in re.split(r"\r\n|\r|\n", text) if ln.strip()]
    if not lines:
        return []
    header = [h.strip() for h in lines[0].split("\t")]
    low = [h.lower() for h in header]

    def idx(*names):
        for n in names:
            if n in low:
                return low.index(n)
        return None

    i_file = idx("sample file", "sample file name", "sample.file.name")
    i_name = idx("sample name", "sample.name")
    i_panel = idx("panel")
    i_marker = idx("marker")
    if i_marker is None or (i_file is None and i_name is None):
        raise ValueError("table needs 'Marker' and 'Sample File' or 'Sample Name' columns")
    numbered = {}
    for k, h in enumerate(low):
        m = re.fullmatch(r"(allele|size|height|peak area)\s*(\d+)", h)
        if m:
            numbered.setdefault(m.group(1), {})[int(m.group(2))] = k
    rows = []
    for ln in lines[1:]:
        f = ln.split("\t")
        g = lambda i: f[i].strip() if i is not None and i < len(f) else ""

        def series(kind):
            cols = numbered.get(kind, {})
            return [g(cols[j]) for j in sorted(cols)]

        alleles = series("allele")
        keep = [j for j, a in enumerate(alleles) if a]
        pick = lambda xs: [xs[j] for j in keep if j < len(xs)]
        rows.append(
            {
                "sample_file": g(i_file),
                "sample_name": g(i_name),
                "panel": g(i_panel),
                "marker": g(i_marker),
                "alleles": pick(alleles),
                "sizes": pick(series("size")),
                "heights": pick(series("height")),
            }
        )
    return rows
