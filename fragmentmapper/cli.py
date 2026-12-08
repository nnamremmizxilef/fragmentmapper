"""Command-line interface for scripted, reproducible fragment analysis (no GUI needed).

Examples
--------
  python -m fragmentmapper.cli analyse --panels Kit_Panels.txt --bins Kit_Bins.txt \
      --panel MyPanel --std "Standard_500(-250)_Orange" -o genotypes.txt run1/*.fsa
  python -m fragmentmapper.cli sizing --std Standard_600_Orange run1/*.fsa
  python -m fragmentmapper.cli index --archive lab.sqlite /data/fsa_archive
"""
from __future__ import annotations

import argparse
import glob
import sys

from .core.abif import AbifFile
from .core.analysis import AnalysisMethod, analyse_traces, apply_project_1bp_rescue
from .core.panels import load_panel_kit
from .core.project import std_channel
from .core.sizing import BUILTIN_SIZE_STANDARDS
from .core.tables import write_genotype_table


def _files(patterns):
    out = []
    for p in patterns:
        out += sorted(glob.glob(p)) or [p]
    return out


def _std(args):
    if args.std_sizes:
        return [float(x) for x in args.std_sizes.split(",")], args.std_dye
    sizes = BUILTIN_SIZE_STANDARDS[args.std]
    return sizes, ("orange" if "orange" in args.std.lower() else "red")


def cmd_sizing(args):
    sizes, dye = _std(args)
    m = AnalysisMethod(sizing_method=args.method)
    print("file\tn_matched\tSQ\tunmatched")
    for f in _files(args.files):
        tr = AbifFile(f).traces()
        r = analyse_traces(tr, std_channel(dye, tr.shape[0]), sizes, m).sizing
        print(f"{f}\t{len(r.ladder_scans)}\t{r.sq:.2f}\t{','.join(f'{v:g}' for v in r.unmatched_sizes)}")


def cmd_analyse(args):
    sizes, dye = _std(args)
    panels = {p.name: p for p in load_panel_kit(args.panels, args.bins)}
    if args.panel not in panels:
        sys.exit(f"panel {args.panel!r} not found; available: {', '.join(panels)}")
    panel = panels[args.panel]
    m = AnalysisMethod(
        sizing_method=args.method,
        ploidy=args.ploidy,
        baseline_method=getattr(args, "baseline", "peak_preserving"),
        project_1bp_rescue=not getattr(args, "no_1bp_rescue", False),
    )
    for d in m.min_height:
        m.min_height[d] = args.min_height
    analysed = []
    records = []
    for idx, f in enumerate(_files(args.files)):
        a = AbifFile(f)
        h = a.header()
        tr = a.traces()
        res = analyse_traces(tr, std_channel(dye, tr.shape[0]), sizes, m, panel, offscale=a.offscale_scans())
        analysed.append((idx, h, res))
        records.append((idx, panel.name, m.name, res, set()))
        print(f"{h.file_name}: SQ {res.sizing.sq:.2f}", file=sys.stderr)

    if m.project_1bp_rescue and len(records) >= 3:
        promoted = apply_project_1bp_rescue(records, {panel.name: panel}, {m.name: m})
        by_idx = {idx: res for idx, _h, res in analysed}
        for sid, _pname, _mname, new_mc in promoted:
            if sid in by_idx:
                by_idx[sid].calls[new_mc.marker] = new_mc
        if promoted:
            print(f"1-bp rescue promoted {len(promoted)} call(s)", file=sys.stderr)

    rows = []
    for _idx, h, res in analysed:
        for c in res.calls.values():
            rows.append(
                {
                    "file_name": h.file_name,
                    "sample_name": h.sample_name,
                    "panel": panel.name,
                    "marker": c.marker,
                    "dye": c.dye,
                    "gq": c.gq,
                    "flags": c.flags,
                    "alleles": [vars(x) for x in c.alleles],
                }
            )
    n = write_genotype_table(rows, args.output, args.ploidy)
    print(f"{n} rows -> {args.output}", file=sys.stderr)


def cmd_index(args):
    from .core.archive import Archive

    ar = Archive(args.archive)
    for folder in args.folders:
        st = ar.import_folder(
            folder,
            progress=lambda i, n, f: (print(f"\r{i}/{n}", end="", file=sys.stderr), True)[1],
        )
        print(
            f"\n{folder}: added {st['added']}, duplicates {st['duplicate']}, errors {st['error']}",
            file=sys.stderr,
        )


def cmd_demo(args):
    from .core.archive import Archive
    from .core.mockdata import load_demo_project

    ar = Archive(args.archive)
    info = load_demo_project(ar, args.fsa_dir)
    print(
        f"Demo project {info['project_name']!r} ({info['n_samples']} samples, panel {info['panel_name']!r}) "
        f"written to {args.archive} (traces in {info['demo_dir']})"
    )


def main(argv=None):
    ap = argparse.ArgumentParser(prog="fragmentmapper-cli")
    sub = ap.add_subparsers(dest="cmd", required=True)

    def common(p):
        p.add_argument("--std", default="Standard_500_Orange", choices=list(BUILTIN_SIZE_STANDARDS))
        p.add_argument("--std-sizes", help="custom standard: comma-separated sizes (overrides --std)")
        p.add_argument("--std-dye", default="orange")
        p.add_argument(
            "--method",
            default="local_southern",
            choices=["local_southern", "cubic_spline", "poly3", "poly2"],
        )
        p.add_argument("files", nargs="+")

    p = sub.add_parser("sizing", help="size-standard matching report")
    common(p)
    p.set_defaults(fn=cmd_sizing)

    p = sub.add_parser("analyse", help="call alleles and write a tab-delimited genotype table")
    common(p)
    p.add_argument("--panels", required=True)
    p.add_argument("--bins")
    p.add_argument("--panel", required=True)
    p.add_argument("--ploidy", type=int, default=2)
    p.add_argument("--min-height", type=float, default=50)
    p.add_argument(
        "--baseline",
        default="peak_preserving",
        choices=["peak_preserving", "rolling_min"],
        help="baseline subtraction method (default: peak_preserving)",
    )
    p.add_argument(
        "--no-1bp-rescue",
        action="store_true",
        help="disable project-wide 1-bp heterozygote vs. adenylation rescue",
    )
    p.add_argument("-o", "--output", default="genotypes.txt")
    p.set_defaults(fn=cmd_analyse)

    p = sub.add_parser("index", help="index folders of .fsa files into an archive database")
    p.add_argument("--archive", required=True)
    p.add_argument("folders", nargs="+")
    p.set_defaults(fn=cmd_index)

    p = sub.add_parser("demo", help="generate an offline demo project with synthetic .fsa mock data")
    p.add_argument("--archive", required=True, help="target SQLite archive path")
    p.add_argument("--fsa-dir", default=None, help="optional directory for generated mock .fsa files")
    p.set_defaults(fn=cmd_demo)

    args = ap.parse_args(argv)
    args.fn(args)


if __name__ == "__main__":
    main()
