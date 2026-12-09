#!/usr/bin/env python3
"""Blind standalone size-standard ladder annotation tool and independent evaluator.

Designed to prevent incorporation bias during ladder-matching validation:
  - During annotation (GUI mode), this tool NEVER invokes FragmentMapper's
    ``size_sample``, Fragman, or Fraggler. It displays ONLY the raw (or simple
    rolling-percentile baseline-subtracted) ladder channel trace, unlabeled
    ``scipy.signal.find_peaks`` candidate dots, and the expected fragment sizes.
  - Annotators assign fragment sizes manually with per-peak confidence
    (``high``, ``medium``, ``uncertain``) or mark ambiguous/blank traces.
  - Unassigned candidate peak scan positions are stored explicitly in
    ``non_ladder_candidate_scans`` so downstream evaluation computes true
    peak-level specificity without synthetic negative assumptions.
  - In ``--evaluate <annotations.json>`` mode, FragmentMapper (and optionally
    Fragman / Fraggler outputs) are scored blindly against the frozen human
    annotations, alongside human-label leave-one-out interpolation precision.

Usage:
  # Launch blind annotation GUI on the default stratified 50-trace manifest:
  python benchmarks/annotate_ladders_blind.py --annotator your_initials --output benchmarks/human_ladders_50.json

  # Evaluate FragmentMapper against a completed human annotation file:
  python benchmarks/annotate_ladders_blind.py --evaluate benchmarks/human_ladders_50.json
"""
from __future__ import annotations

import argparse
import datetime as _dt
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy.ndimage import percentile_filter
from scipy.signal import find_peaks

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from fragmentmapper.core.abif import AbifFile
from fragmentmapper.core.sizing import BUILTIN_SIZE_STANDARDS

DATA_ROOT = ROOT / "validation_data"

DEFAULT_SPECS = [
    ("banayo2023_pigs", "Standard_400HD_Red", 4, 3, 10),
    ("florida_turtles_2013_2015", "Standard_500(-250)_Orange", 5, 4, 10),
    ("florida_turtles_2016_repeats", "Standard_500(-250)_Orange", 5, 4, 10),
    ("plukenetia_aflp", "Standard_600_Orange", 5, 4, 8),
    ("poelchau2012_trees_aflp", "Standard_500_23frag_Red", 4, 3, 8),
    ("kuesters2025_pooledpeaks", "Standard_600_Orange", 5, 4, 4),
]


def _iter_fsas(folder: Path) -> List[Path]:
    if not folder.is_dir():
        return []
    return sorted(
        p
        for p in folder.rglob("*")
        if p.is_file()
        and p.suffix.lower() == ".fsa"
        and "__MACOSX" not in p.parts
        and not p.name.startswith("._")
    )


def _stratified(paths: List[Path], k: int) -> List[Path]:
    if len(paths) <= k:
        return list(paths)
    idxs = np.linspace(0, len(paths) - 1, k, dtype=int)
    return [paths[int(i)] for i in idxs]


def build_blind_manifest(data_root: Path = DATA_ROOT) -> List[dict]:
    """Build deterministic stratified list of 50 traces (zero algorithm predictions)."""
    entries: List[dict] = []
    idx = 0
    for ds_slug, std_name, n_ch, lad_ch0, k in DEFAULT_SPECS:
        ds_dir = data_root / ds_slug
        chosen = _stratified(_iter_fsas(ds_dir), k)
        std_sizes = [float(x) for x in BUILTIN_SIZE_STANDARDS[std_name]]
        for fp in chosen:
            idx += 1
            entries.append(
                {
                    "trace_id": f"T{idx:02d}_{ds_slug}",
                    "dataset": ds_slug,
                    "rel_path": str(fp.relative_to(data_root)),
                    "size_standard": std_name,
                    "n_channels": n_ch,
                    "ladder_channel_1based": lad_ch0 + 1,
                    "expected_sizes_bp": std_sizes,
                }
            )
    return entries


def detect_unlabeled_candidates(
    raw_ladder: np.ndarray,
    *,
    min_height: float = 40.0,
    min_distance: int = 12,
    subtract_baseline: bool = True,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Detect generic unlabeled SciPy peak candidates without any ladder-matching logic."""
    sig = np.asarray(raw_ladder, dtype=np.float64)
    if subtract_baseline and len(sig) > 101:
        base = percentile_filter(sig, percentile=10, size=101)
        sig = np.maximum(0.0, sig - base)
    pks, props = find_peaks(
        sig,
        height=float(min_height),
        distance=int(min_distance),
        prominence=max(20.0, 0.5 * float(min_height)),
    )
    return sig, pks.astype(float), props["peak_heights"].astype(float)


def compute_manual_loo_errors(scans: List[float], sizes: List[float]) -> List[float]:
    """Leave-one-out Local Southern interpolation error (bp) on human-annotated ladder peaks."""
    from fragmentmapper.core.sizing import local_southern

    sc = np.asarray(scans, dtype=float)
    sz = np.asarray(sizes, dtype=float)
    if len(sc) < 6:
        return []
    order = np.argsort(sc)
    sc, sz = sc[order], sz[order]
    errs: List[float] = []
    for i in range(1, len(sc) - 1):
        sub_sc = np.delete(sc, i)
        sub_sz = np.delete(sz, i)
        pred = float(local_southern(sub_sc, sub_sz, np.array([sc[i]]))[0])
        if np.isfinite(pred):
            errs.append(abs(pred - float(sz[i])))
    return errs


def evaluate_human_annotations(
    annotations_path: Path,
    data_root: Path = DATA_ROOT,
    *,
    min_height: float = 50.0,
    scan_tol: float = 6.0,
) -> dict:
    """Evaluate FragmentMapper blindly against frozen human-annotated ladder JSON."""
    from fragmentmapper.core.sizing import size_sample

    doc = json.loads(annotations_path.read_text(encoding="utf-8"))
    if not doc.get("blind", False):
        raise ValueError("Refusing to evaluate an annotation file not marked blind=true.")

    records = doc.get("traces", [])
    tp = fp = fn = tn = 0
    exact_ladders = 0
    evaluated_traces = 0
    human_loo_all: List[float] = []
    per_trace: List[dict] = []

    for rec in records:
        status = rec.get("status", "pending")
        if status != "annotated":
            continue
        ann = [a for a in rec.get("annotations", []) if a.get("confidence", "high") != "uncertain"]
        if not ann:
            continue
        fp_abs = data_root / rec["rel_path"]
        if not fp_abs.exists():
            continue
        evaluated_traces += 1
        gt_by_size = {float(a["size_bp"]): float(a["scan"]) for a in ann}
        non_ladder_scans = [float(x) for x in rec.get("non_ladder_candidate_scans", [])]
        human_loo = compute_manual_loo_errors(list(gt_by_size.values()), list(gt_by_size.keys()))
        human_loo_all.extend(human_loo)

        tr = AbifFile(str(fp_abs)).traces()
        ch0 = min(int(rec["ladder_channel_1based"]) - 1, tr.shape[0] - 1)
        std_sizes = np.asarray(rec["expected_sizes_bp"], dtype=float)
        sr = size_sample(tr, ch0, std_sizes, method="local_southern", min_height=min_height)
        pred_pairs = (
            list(zip(sr.ladder_scans.astype(float).tolist(), sr.ladder_sizes.astype(float).tolist()))
            if (sr.ok and sr.monotonic)
            else []
        )

        matched_gt = set()
        t_tp = t_fp = 0
        fp_on_nonladder = 0
        for p_sc, p_sz in pred_pairs:
            gt_sc = gt_by_size.get(float(p_sz))
            if gt_sc is not None and abs(p_sc - gt_sc) <= scan_tol:
                t_tp += 1
                matched_gt.add(float(p_sz))
            else:
                t_fp += 1
                if any(abs(p_sc - nl) <= scan_tol for nl in non_ladder_scans):
                    fp_on_nonladder += 1
        t_fn = len(gt_by_size) - len(matched_gt)
        t_tn = max(0, len(non_ladder_scans) - fp_on_nonladder)
        tp += t_tp
        fp += t_fp
        fn += t_fn
        tn += t_tn
        is_exact = (t_tp == len(gt_by_size)) and (t_fp == 0)
        if is_exact:
            exact_ladders += 1
        per_trace.append(
            {
                "trace_id": rec["trace_id"],
                "n_gt": len(gt_by_size),
                "tp": t_tp,
                "fp": t_fp,
                "fn": t_fn,
                "tn": t_tn,
                "exact_ladder": is_exact,
                "human_loo_median_bp": round(float(np.median(human_loo)), 4) if human_loo else None,
            }
        )

    sens = tp / max(1, tp + fn)
    prec = tp / max(1, tp + fp)
    f1 = (2 * prec * sens / (prec + sens)) if (prec + sens) > 0 else 0.0
    spec = tn / max(1, tn + fp)
    return {
        "annotations_file": str(annotations_path),
        "annotator": doc.get("annotator", ""),
        "evaluated_traces": evaluated_traces,
        "tp": tp,
        "fp": fp,
        "fn": fn,
        "tn": tn,
        "sensitivity_pct": round(100.0 * sens, 2),
        "precision_pct": round(100.0 * prec, 2),
        "f1_pct": round(100.0 * f1, 2),
        "specificity_pct": round(100.0 * spec, 2),
        "complete_ladder_pct": round(100.0 * exact_ladders / max(1, evaluated_traces), 2),
        "human_gt_loo_median_bp": round(float(np.median(human_loo_all)), 4) if human_loo_all else None,
        "per_trace": per_trace,
    }


def launch_gui(output_path: Path, annotator: str, data_root: Path = DATA_ROOT) -> None:
    """Launch the standalone blind ladder annotation window (zero tool predictions loaded)."""
    import pyqtgraph as pg
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import (
        QApplication,
        QCheckBox,
        QComboBox,
        QHBoxLayout,
        QLabel,
        QLineEdit,
        QListWidget,
        QListWidgetItem,
        QMainWindow,
        QMessageBox,
        QPushButton,
        QSplitter,
        QTableWidget,
        QTableWidgetItem,
        QVBoxLayout,
        QWidget,
    )

    if output_path.exists():
        doc = json.loads(output_path.read_text(encoding="utf-8"))
        traces = doc.get("traces", [])
    else:
        traces = [
            {
                **m,
                "annotator": annotator,
                "status": "pending",
                "annotations": [],
                "non_ladder_candidate_scans": [],
                "notes": "",
            }
            for m in build_blind_manifest(data_root)
        ]
        doc = {
            "schema_version": "1.0",
            "blind": True,
            "annotator": annotator,
            "created_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(),
            "traces": traces,
        }

    class BlindAnnotatorWindow(QMainWindow):
        def __init__(self):
            super().__init__()
            self.setWindowTitle("Blind Ladder Annotator (No Algorithm Predictions)")
            self.resize(1360, 780)
            self._cur_idx = 0
            self._cur_cand_scans = np.zeros(0, dtype=float)
            self._cur_cand_heights = np.zeros(0, dtype=float)
            self._cur_sig = np.zeros(0, dtype=float)

            root = QWidget()
            self.setCentralWidget(root)
            lay = QVBoxLayout(root)

            top = QHBoxLayout()
            top.addWidget(QLabel("<b>Annotator:</b>"))
            self.ed_ann = QLineEdit(doc.get("annotator") or annotator)
            self.ed_ann.setMaximumWidth(160)
            top.addWidget(self.ed_ann)
            top.addSpacing(12)
            top.addWidget(QLabel("Confidence:"))
            self.cb_conf = QComboBox()
            self.cb_conf.addItems(["high", "medium", "uncertain"])
            top.addWidget(self.cb_conf)
            self.chk_base = QCheckBox("Baseline-subtracted view")
            self.chk_base.setChecked(True)
            self.chk_base.toggled.connect(lambda _: self._load_trace(self._cur_idx))
            top.addWidget(self.chk_base)
            top.addStretch(1)
            b_mark_none = QPushButton("Mark Blank / No Ladder")
            b_mark_none.clicked.connect(lambda: self._set_status("no_ladder_signal"))
            top.addWidget(b_mark_none)
            b_mark_amb = QPushButton("Mark Ambiguous")
            b_mark_amb.clicked.connect(lambda: self._set_status("ambiguous"))
            top.addWidget(b_mark_amb)
            b_clear = QPushButton("Clear Trace Labels")
            b_clear.clicked.connect(self._clear_trace)
            top.addWidget(b_clear)
            b_save = QPushButton("Save JSON")
            b_save.clicked.connect(self._save)
            top.addWidget(b_save)
            lay.addLayout(top)

            split = QSplitter(Qt.Horizontal)

            # Left: trace list
            self.trace_list = QListWidget()
            self.trace_list.setMaximumWidth(260)
            self.trace_list.currentRowChanged.connect(self._load_trace)
            split.addWidget(self.trace_list)

            # Center: raw trace + clickable unlabeled SciPy candidates
            center = QWidget()
            cl = QVBoxLayout(center)
            self.lbl_info = QLabel()
            cl.addWidget(self.lbl_info)
            self.plot = pg.PlotWidget()
            self.plot.setBackground("w")
            self.plot.setLabel("bottom", "Scan Number")
            self.plot.setLabel("left", "Ladder Channel Fluorescence (RFU)")
            self.plot.showGrid(x=True, y=True, alpha=0.2)
            cl.addWidget(self.plot, 1)
            split.addWidget(center)

            # Right: expected fragment sizes to assign (click size -> click peak dot on plot)
            right = QWidget()
            right.setMaximumWidth(270)
            rl = QVBoxLayout(right)
            rl.addWidget(QLabel("<b>1. Select size (bp), 2. Click peak dot</b>"))
            self.size_table = QTableWidget(0, 3)
            self.size_table.setHorizontalHeaderLabels(["Size (bp)", "Scan", "Conf"])
            rl.addWidget(self.size_table, 1)
            split.addWidget(right)

            split.setSizes([240, 860, 260])
            lay.addWidget(split, 1)

            self._refresh_trace_list()
            if traces:
                self.trace_list.setCurrentRow(0)

        def _refresh_trace_list(self):
            cur = self.trace_list.currentRow()
            self.trace_list.blockSignals(True)
            self.trace_list.clear()
            for t in traces:
                st = t.get("status", "pending")
                n_a = len(t.get("annotations", []))
                prefix = "✓ " if st == "annotated" else ("? " if st in ("ambiguous", "no_ladder_signal") else "○ ")
                self.trace_list.addItem(QListWidgetItem(f"{prefix}{t['trace_id']} ({n_a})"))
            if 0 <= cur < len(traces):
                self.trace_list.setCurrentRow(cur)
            self.trace_list.blockSignals(False)

        def _load_trace(self, idx: int):
            if not (0 <= idx < len(traces)):
                return
            self._cur_idx = idx
            rec = traces[idx]
            fp = data_root / rec["rel_path"]
            self.lbl_info.setText(
                f"<b>{rec['trace_id']}</b> · Standard: <b>{rec['size_standard']}</b> · "
                f"Channel {rec['ladder_channel_1based']} · Status: {rec.get('status', 'pending')}"
            )
            self.plot.clear()
            if not fp.exists():
                self.lbl_info.setText(f"Missing trace file: {fp}")
                return
            tr = AbifFile(str(fp)).traces()
            ch0 = min(int(rec["ladder_channel_1based"]) - 1, tr.shape[0] - 1)
            sig, c_sc, c_h = detect_unlabeled_candidates(
                tr[ch0], subtract_baseline=self.chk_base.isChecked()
            )
            self._cur_sig, self._cur_cand_scans, self._cur_cand_heights = sig, c_sc, c_h
            self._redraw_plot()
            self._refresh_size_table()

        def _redraw_plot(self):
            rec = traces[self._cur_idx]
            self.plot.clear()
            x = np.arange(len(self._cur_sig), dtype=float)
            self.plot.plot(x, self._cur_sig, pen=pg.mkPen("#D97706", width=1.1))

            ann_map = {round(float(a["scan"]), 1): a for a in rec.get("annotations", [])}
            spots = []
            for sc, h in zip(self._cur_cand_scans, self._cur_cand_heights):
                matched = ann_map.get(round(float(sc), 1))
                brush = pg.mkBrush("#0F766E") if matched else pg.mkBrush("#6B7280")
                spots.append({"pos": (sc, h), "data": float(sc), "brush": brush, "size": 9 if matched else 7})
            scatter = pg.ScatterPlotItem(spots=spots, pen=pg.mkPen("w", width=0.8))
            scatter.sigClicked.connect(self._on_peak_clicked)
            self.plot.addItem(scatter)
            for a in rec.get("annotations", []):
                sc = float(a["scan"])
                idx_s = min(max(0, int(round(sc))), len(self._cur_sig) - 1)
                txt = pg.TextItem(f"{a['size_bp']:g}", color="#0F766E", anchor=(0.5, 1.2))
                txt.setPos(sc, float(self._cur_sig[idx_s]))
                self.plot.addItem(txt)

        def _refresh_size_table(self):
            rec = traces[self._cur_idx]
            by_sz = {float(a["size_bp"]): a for a in rec.get("annotations", [])}
            sizes = rec["expected_sizes_bp"]
            self.size_table.setRowCount(len(sizes))
            for i, sz in enumerate(sizes):
                a = by_sz.get(float(sz))
                self.size_table.setItem(i, 0, QTableWidgetItem(f"{sz:g}"))
                self.size_table.setItem(i, 1, QTableWidgetItem(f"{a['scan']:.0f}" if a else ""))
                self.size_table.setItem(i, 2, QTableWidgetItem(str(a["confidence"]) if a else ""))
            self.size_table.resizeColumnsToContents()

        def _on_peak_clicked(self, _plot, points):
            if not points:
                return
            row = self.size_table.currentRow()
            if row < 0:
                QMessageBox.information(self, "Select Size", "Select a fragment size row on the right first.")
                return
            rec = traces[self._cur_idx]
            sz = float(rec["expected_sizes_bp"][row])
            scan = float(points[0].data())
            conf = self.cb_conf.currentText()
            anns = [a for a in rec.get("annotations", []) if float(a["size_bp"]) != sz]
            anns.append({"scan": scan, "size_bp": sz, "confidence": conf})
            anns.sort(key=lambda a: float(a["size_bp"]))
            rec["annotations"] = anns
            assigned_scans = {round(float(a["scan"]), 1) for a in anns}
            rec["non_ladder_candidate_scans"] = [
                float(sc) for sc in self._cur_cand_scans if round(float(sc), 1) not in assigned_scans
            ]
            rec["status"] = "annotated"
            rec["annotator"] = self.ed_ann.text().strip() or annotator
            rec["annotated_utc"] = _dt.datetime.now(_dt.timezone.utc).isoformat()
            self._redraw_plot()
            self._refresh_size_table()
            if row + 1 < self.size_table.rowCount():
                self.size_table.setCurrentCell(row + 1, 0)
            self._refresh_trace_list()

        def _set_status(self, st: str):
            rec = traces[self._cur_idx]
            rec["status"] = st
            rec["annotations"] = []
            rec["non_ladder_candidate_scans"] = [float(sc) for sc in self._cur_cand_scans]
            rec["annotator"] = self.ed_ann.text().strip() or annotator
            self._redraw_plot()
            self._refresh_size_table()
            self._refresh_trace_list()

        def _clear_trace(self):
            rec = traces[self._cur_idx]
            rec["annotations"] = []
            rec["non_ladder_candidate_scans"] = [float(sc) for sc in self._cur_cand_scans]
            rec["status"] = "pending"
            self._redraw_plot()
            self._refresh_size_table()
            self._refresh_trace_list()

        def _save(self):
            doc["annotator"] = self.ed_ann.text().strip() or annotator
            doc["updated_utc"] = _dt.datetime.now(_dt.timezone.utc).isoformat()
            output_path.parent.mkdir(parents=True, exist_ok=True)
            output_path.write_text(json.dumps(doc, indent=2), encoding="utf-8")
            QMessageBox.information(self, "Saved", f"Saved blind annotations to:\n{output_path}")

    app = QApplication.instance() or QApplication(sys.argv)
    win = BlindAnnotatorWindow()
    win.show()
    app.exec()


def main() -> None:
    ap = argparse.ArgumentParser(description="Blind standalone ladder annotator & independent evaluator.")
    ap.add_argument("--annotator", default="operator_01", help="Annotator ID / initials stored in provenance")
    ap.add_argument(
        "--output",
        type=Path,
        default=ROOT / "benchmarks" / "human_ladders_50.json",
        help="Path to read/write blind human ladder annotations JSON",
    )
    ap.add_argument("--data-root", type=Path, default=DATA_ROOT, help="Directory holding validation_data/")
    ap.add_argument("--evaluate", type=Path, default=None, help="Evaluate FragmentMapper against a frozen human JSON")
    args = ap.parse_args()

    if args.evaluate is not None:
        res = evaluate_human_annotations(args.evaluate, data_root=args.data_root)
        print(json.dumps(res, indent=2))
        return
    launch_gui(args.output, args.annotator, data_root=args.data_root)


if __name__ == "__main__":
    main()
