"""Genotype table import/export in standard tab-delimited text format.

Export columns: Sample File, Sample Name, Panel, Marker, Dye, Allele 1..n,
Size 1..n, Height 1..n, Peak Area 1..n, GQ, Flags, Edited, Comments.
Import is column-name driven (case-insensitive) so historical genotype tables
exported with any column selection/order can be read, as long as they
contain 'Sample File' or 'Sample Name', 'Marker' and 'Allele 1'.
"""
from __future__ import annotations

import csv
import html
import io
import json
import re
from typing import Dict, Iterable, List, Optional, Sequence, Tuple


def build_long_genotype_rows(
    rows: Iterable[dict],
    n_alleles: int = 2,
    missing: str = "",
) -> Tuple[List[str], List[List[str]]]:
    """Build Long-format genotype headers and string rows (1 row per Sample x Marker)."""
    head = ["Sample File", "Sample Name", "Panel", "Marker", "Dye"]
    head += [f"Allele {i}" for i in range(1, n_alleles + 1)]
    head += [f"Size {i}" for i in range(1, n_alleles + 1)]
    head += [f"Height {i}" for i in range(1, n_alleles + 1)]
    head += [f"Peak Area {i}" for i in range(1, n_alleles + 1)]
    head += ["GQ", "Flags", "Edited", "Comments"]
    out: List[List[str]] = []
    for r in rows:
        al = list(r.get("alleles", []))
        names = [a["allele"] for a in al]
        if len(names) == 1 and n_alleles == 2:
            al = al * 2
            names = names * 2

        def _col(key: str, fmt):
            v = [fmt(a[key]) for a in al[:n_alleles]]
            return v + [missing] * (n_alleles - len(v))

        a_vals = names[:n_alleles] + [missing] * (n_alleles - len(names[:n_alleles]))
        out.append(
            [
                str(r.get("file_name", "")),
                str(r.get("sample_name", "")),
                str(r.get("panel", "")),
                str(r.get("marker", "")),
                str(r.get("dye", "")),
            ]
            + a_vals
            + _col("size", lambda x: f"{x:.2f}")
            + _col("height", lambda x: f"{x:.0f}")
            + _col("area", lambda x: f"{x:.0f}")
            + [
                f"{float(r.get('gq', 0)):.2f}",
                " ".join(r.get("flags", [])),
                "yes" if r.get("edited") else "",
                str(r.get("comment", "")),
            ]
        )
    return head, out


def build_wide_genotype_rows(
    sample_rows: Sequence[dict],
    call_rows: Iterable[dict],
    n_alleles: int = 2,
    missing: str = "",
) -> Tuple[List[str], List[List[str]]]:
    """Build Wide-matrix genotype headers and rows (1 row per Sample, Marker_1..n columns)."""
    sids = [int(r["sample_id"]) for r in sample_rows]
    calls_by_sid: Dict[int, Dict[str, dict]] = {sid: {} for sid in sids}
    markers_order: List[str] = []
    for c in call_rows:
        sid = int(c["sample_id"])
        if sid not in calls_by_sid:
            continue
        m = str(c["marker"])
        calls_by_sid[sid][m] = c
        if m not in markers_order:
            markers_order.append(m)

    head = ["Sample File", "Sample Name", "Panel", "Status", "SQ"]
    for m in markers_order:
        for k in range(1, n_alleles + 1):
            head.append(f"{m}_{k}")

    out: List[List[str]] = []
    for r in sample_rows:
        sid = int(r["sample_id"])
        sq_v = r.get("sq")
        sq_txt = f"{float(sq_v):.2f}" if sq_v is not None else ""
        row = [
            str(r.get("file_name", "")),
            str(r.get("sample_name", "")),
            str(r.get("panel", "") or ""),
            str(r.get("status", "") or ""),
            sq_txt,
        ]
        for m in markers_order:
            d = calls_by_sid[sid].get(m)
            als = [a["allele"] for a in d.get("alleles", [])] if d else []
            if len(als) == 1 and n_alleles == 2:
                als = als * 2
            vals = als[:n_alleles] + [missing] * (n_alleles - len(als[:n_alleles]))
            row.extend(vals)
        out.append(row)
    return head, out


def _sample_sizing_valid(sample_row: dict) -> bool:
    status = str(sample_row.get("status") or "").strip().lower()
    if status.startswith("error") or status in ("", "new", "fail"):
        return False
    sjson = sample_row.get("sizing_json")
    if sjson:
        try:
            sd = json.loads(sjson) if isinstance(sjson, str) else sjson
            if not sd.get("monotonic", True) or len(sd.get("ladder_scans", [])) < 4:
                return False
        except Exception:
            return False
    return True


def _call_flags(call_dict: dict) -> List[str]:
    fl = call_dict.get("flags", [])
    if isinstance(fl, str):
        return [f for f in fl.split() if f]
    return [str(f) for f in fl if f]


def build_binary_aflp_rows(
    sample_rows: Sequence[dict],
    call_rows: Iterable[dict],
    panels_db: Optional[Dict[str, object]] = None,
    missing: str = "NA",
) -> Tuple[List[str], List[List[str]]]:
    """Build Binary 0/1 AFLP presence-absence headers and rows (1 row per Sample x Bin).

    Unanalysed samples, failed-sizing samples (``status`` not ``pass``/``check``,
    invalid calibration, or ``SQ`` flag on the marker call), and markers absent
    from a sample's assigned panel emit *missing* (``"NA"`` by default) rather
    than false-absence ``"0"``.
    """
    sids = [int(r["sample_id"]) for r in sample_rows]
    calls_by_sid: Dict[int, Dict[str, dict]] = {sid: {} for sid in sids}
    markers_order: List[str] = []
    for c in call_rows:
        sid = int(c["sample_id"])
        if sid not in calls_by_sid:
            continue
        m = str(c["marker"])
        calls_by_sid[sid][m] = c
        if m not in markers_order:
            markers_order.append(m)

    bin_cols: List[Tuple[str, str]] = []
    seen = set()
    if panels_db:
        for r in sample_rows:
            p = panels_db.get(r.get("panel") or "")
            if not p:
                continue
            for mk in getattr(p, "markers", []):
                for b in getattr(mk, "bins", []):
                    key = (mk.name, b.name)
                    if key not in seen:
                        seen.add(key)
                        bin_cols.append(key)
    for m in markers_order:
        extras = sorted(
            {
                a["allele"]
                for sid in sids
                if m in calls_by_sid[sid]
                for a in calls_by_sid[sid][m].get("alleles", [])
                if a.get("allele") and a.get("allele") != "?"
            }
        )
        for al_name in extras:
            key = (m, al_name)
            if key not in seen:
                seen.add(key)
                bin_cols.append(key)

    head = ["Sample File", "Sample Name", "Panel", "Status", "SQ"] + [f"{m}_{al}" for m, al in bin_cols]
    out: List[List[str]] = []
    for r in sample_rows:
        sid = int(r["sample_id"])
        sq_v = r.get("sq")
        sq_txt = f"{float(sq_v):.2f}" if sq_v is not None else ""
        row = [
            str(r.get("file_name", "")),
            str(r.get("sample_name", "")),
            str(r.get("panel", "") or ""),
            str(r.get("status", "") or ""),
            sq_txt,
        ]
        sample_ok = _sample_sizing_valid(r)
        sample_panel_markers: Optional[set] = None
        if panels_db:
            p_obj = panels_db.get(r.get("panel") or "")
            if p_obj is not None:
                sample_panel_markers = {mk.name for mk in getattr(p_obj, "markers", [])}
            elif r.get("panel"):
                sample_panel_markers = set()
        for m, al_name in bin_cols:
            if not sample_ok:
                row.append(missing)
                continue
            if sample_panel_markers is not None and m not in sample_panel_markers:
                row.append(missing)
                continue
            d = calls_by_sid[sid].get(m)
            if d is None or "SQ" in _call_flags(d):
                row.append(missing)
                continue
            called = {a.get("allele") for a in d.get("alleles", [])}
            row.append("1" if al_name in called else "0")
        out.append(row)
    return head, out


def format_tabular_text(headers: Sequence[str], rows: Sequence[Sequence[str]], delimiter: str = "\t") -> str:
    """Serialize *headers* and *rows* into TSV or CSV text (suitable for files or clipboard)."""
    buf = io.StringIO()
    w = csv.writer(buf, delimiter=delimiter, lineterminator="\n")
    w.writerow(headers)
    for row in rows:
        w.writerow(row)
    return buf.getvalue()


def write_tabular_file(
    headers: Sequence[str],
    rows: Sequence[Sequence[str]],
    path: str,
    fmt: str = "tsv",
    title: str = "FragmentMapper Genotypes",
) -> int:
    """Write *headers* and *rows* to *path* as ``tsv``, ``csv``, or ``html``."""
    fmt_l = fmt.lower().lstrip(".")
    if fmt_l == "html":
        th = "".join(f"<th>{html.escape(str(h))}</th>" for h in headers)
        body_rows = []
        for r in rows:
            tds = "".join(f"<td>{html.escape(str(v))}</td>" for v in r)
            body_rows.append(f"<tr>{tds}</tr>")
        doc = (
            "<!DOCTYPE html><html><head><meta charset='utf-8'>"
            f"<title>{html.escape(title)}</title>"
            "<style>body{font-family:-apple-system,Segoe UI,Roboto,sans-serif;margin:20px;color:#1d1d1f;}"
            "table{border-collapse:collapse;font-size:12px;width:100%;}"
            "th,td{border:1px solid #d2d2d7;padding:4px 8px;text-align:left;}"
            "th{background:#f2f2f5;font-weight:600;}tr:nth-child(even){background:#fafafa;}</style></head>"
            f"<body><h2>{html.escape(title)}</h2><table><thead><tr>{th}</tr></thead>"
            f"<tbody>{''.join(body_rows)}</tbody></table></body></html>\n"
        )
        with open(path, "w", encoding="utf-8", newline="") as fh:
            fh.write(doc)
        return len(rows)

    delim = "," if fmt_l == "csv" else "\t"
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter=delim, lineterminator="\r\n")
        w.writerow(headers)
        for r in rows:
            w.writerow(r)
    return len(rows)


def write_genotype_table(rows: Iterable[dict], path: str, n_alleles: int = 2) -> int:
    head, out = build_long_genotype_rows(rows, n_alleles=n_alleles)
    return write_tabular_file(head, out, path, fmt="tsv")


def read_genotype_table(path: str) -> List[Dict]:
    """Returns rows: {sample_file, sample_name, panel, marker, alleles[], sizes[], heights[]}.

    Automatically handles tab-delimited (.txt/.tsv), comma-separated (.csv), and semicolon-separated tables.
    """
    with open(path, "r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        text = fh.read()
    lines = [ln for ln in re.split(r"\r\n|\r|\n", text) if ln.strip()]
    if not lines:
        return []
    first = lines[0]
    if "\t" in first:
        delim = "\t"
    elif first.count(";") > first.count(","):
        delim = ";"
    elif "," in first:
        delim = ","
    else:
        delim = "\t"
    parsed = list(csv.reader(io.StringIO("\n".join(lines)), delimiter=delim))
    if not parsed:
        return []
    header = [h.strip() for h in parsed[0]]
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
    for f in parsed[1:]:
        if not any(cell.strip() for cell in f):
            continue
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
