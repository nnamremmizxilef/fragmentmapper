"""Table models, instant-popup delegates, and multi-level sort/filter proxies."""
from __future__ import annotations

import json
from typing import List, Optional, Tuple

from PySide6.QtCore import (
    QAbstractTableModel,
    QModelIndex,
    QSortFilterProxyModel,
    Qt,
    QTimer,
    Signal,
)
from PySide6.QtGui import QBrush, QColor, QFont, QUndoCommand, QUndoStack
from PySide6.QtWidgets import QAbstractItemDelegate, QApplication, QComboBox, QStyledItemDelegate, QTableView

from ..core.analysis import quality_class
from ..core.archive import SAMPLE_TYPES, Archive
from .common import dye_qcolor, status_icon
from .theme import active_theme_tokens

MISMATCH_BG = QColor("#FCEEEE")
EDITED_BG = QColor("#EEF4FC")
REVIEWED_BG = QColor("#F1F8F4")


class EditSampleCellCommand(QUndoCommand):
    """Undoable edit of a sample row's panel/standard/method/type/reviewed state (restoring sizing, status, & stale edits)."""

    def __init__(
        self,
        model: "SamplesModel",
        pid: int,
        sid: int,
        old_state: dict,
        new_state: dict,
        text: str,
        *,
        mark_stale: bool = False,
        old_edited_calls: Optional[List[dict]] = None,
    ):
        super().__init__(text)
        self.model = model
        self.pid = pid
        self.sid = sid
        self.old_state = dict(old_state)
        self.new_state = dict(new_state)
        self.mark_stale = bool(mark_stale)
        self.old_edited_calls = list(old_edited_calls) if old_edited_calls else []

    def redo(self):
        self.model._apply_row_state(self.pid, self.sid, self.new_state, mark_stale=self.mark_stale)

    def undo(self):
        self.model._apply_row_state(
            self.pid,
            self.sid,
            self.old_state,
            restore_edited_calls=self.old_edited_calls if self.mark_stale else None,
        )


class EditGenotypeCommentCommand(QUndoCommand):
    """Undoable edit of a marker comment in the Genotypes table."""

    def __init__(self, model: "GenotypesModel", pid: int, sid: int, marker: str, old_val: str, new_val: str):
        super().__init__(f"edit comment ({marker})")
        self.model = model
        self.pid = pid
        self.sid = sid
        self.marker = marker
        self.old_val = old_val
        self.new_val = new_val

    def redo(self):
        self.model._apply_comment(self.pid, self.sid, self.marker, self.new_val)

    def undo(self):
        self.model._apply_comment(self.pid, self.sid, self.marker, self.old_val)


class SetMarkerReviewStatusCommand(QUndoCommand):
    """Undoable batch update of per-marker review_status ('', 'reviewed', 'flagged')."""

    def __init__(self, model: "GenotypesModel", pid: int, changes: List[Tuple[int, str, str, str]], label: str):
        super().__init__(label)
        self.model = model
        self.pid = pid
        self.changes = list(changes)  # [(sid, marker, old_status, new_status)]

    def redo(self):
        self.model._apply_review_statuses(self.pid, [(sid, mk, new_s) for sid, mk, _, new_s in self.changes])

    def undo(self):
        self.model._apply_review_statuses(self.pid, [(sid, mk, old_s) for sid, mk, old_s, _ in self.changes])


def _compare_values(va, vb) -> int:
    if va == vb:
        return 0
    if va is None:
        return -1
    if vb is None:
        return 1
    try:
        return -1 if va < vb else 1
    except TypeError:
        sa, sb = str(va).lower(), str(vb).lower()
        if sa == sb:
            return 0
        return -1 if sa < sb else 1


class SamplesModel(QAbstractTableModel):
    COLS = [
        "Status",
        "Reviewed",
        "Sample File",
        "Sample Name",
        "Sample Type",
        "Panel",
        "Size Standard",
        "Analysis Method",
        "SQ",
        "Run Name",
        "Well",
        "Run Date",
        "Instrument",
    ]
    KEYS = [
        None,
        "reviewed",
        "file_name",
        "sample_name",
        "sample_type",
        "panel",
        "size_standard",
        "method",
        None,
        "run_name",
        "well",
        "run_start",
        "instrument",
    ]
    COL_REVIEWED = 1
    COL_SAMPLE_TYPE = 4
    COL_PANEL = 5
    COL_STD = 6
    COL_METHOD = 7
    COL_SQ = 8
    COL_WELL = 10
    COL_RUN_DATE = 11

    EDITABLE = {
        COL_SAMPLE_TYPE: "sample_type",
        COL_PANEL: "panel",
        COL_STD: "size_standard",
        COL_METHOD: "method",
    }
    edited = Signal()

    def __init__(self, archive: Archive, undo_stack: Optional[QUndoStack] = None):
        super().__init__()
        self.ar = archive
        self.undo_stack = undo_stack
        self.pid: Optional[int] = None
        self.rows: List[dict] = []

    def load(self, pid: Optional[int]):
        self.beginResetModel()
        self.pid = pid
        self.rows = []
        if pid is not None:
            for r in self.ar.project_samples(pid):
                d = dict(r)
                sz = json.loads(d["sizing_json"]) if d.get("sizing_json") else None
                d["sq"] = sz["sq"] if sz else None
                d["manual"] = bool(sz and sz.get("manual"))
                d["reviewed"] = int(bool(d.get("reviewed")))
                self.rows.append(d)
        self.endResetModel()

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self, parent=QModelIndex()):
        return len(self.COLS)

    COL_TIPS = {
        "Status": "Overall sizing status: Green = Pass (SQ ≥ pass), Yellow = Check, Red = Low / failed sizing.",
        "Reviewed": "Manual review bookmark (synced with Samples Plot). Filter via 'Unreviewed only'.",
        "Sample File": "Original .fsa or .hid trace filename (opened strictly read-only).",
        "Sample Name": "Sample identifier stored inside the ABIF header.",
        "Sample Type": "Sample, Positive Control (auto-checked against marker Control Alleles -> CM flag), Negative Control (checked for contamination -> CC flag), or Allelic Ladder.",
        "Panel": "Multiplex marker & allele-bin panel assigned to this sample (double-click to change across selected rows; leave blank for sizing-only).",
        "Size Standard": "Internal fluorescent DNA size-standard ladder used to calibrate scan → bp.",
        "Analysis Method": "Scoring preset controlling baseline subtraction, crosstalk detection, ploidy, and allele calling.",
        "SQ": "Sizing Quality (0.00–1.00). Measures completeness and linearity of the internal size standard match.",
        "Run Name": "Electrophoresis run identifier from the instrument header.",
        "Well": "96-/384-well plate position.",
        "Run Date": "Acquisition timestamp from the instrument.",
        "Instrument": "Capillary electrophoresis instrument identifier.",
    }

    def headerData(self, s, o, role=Qt.DisplayRole):
        if o == Qt.Horizontal:
            if role == Qt.DisplayRole:
                return self.COLS[s]
            if role == Qt.ToolTipRole:
                return self.COL_TIPS.get(self.COLS[s])
        return None

    def flags(self, idx):
        if not idx.isValid():
            return Qt.NoItemFlags
        f = Qt.ItemIsEnabled | Qt.ItemIsSelectable
        if idx.column() == self.COL_REVIEWED:
            f |= Qt.ItemIsUserCheckable
        elif idx.column() in self.EDITABLE:
            f |= Qt.ItemIsEditable
        return f

    def data(self, idx, role=Qt.DisplayRole):
        if not idx.isValid():
            return None
        r = self.rows[idx.row()]
        c = idx.column()
        if role == Qt.DecorationRole and c == 0:
            return status_icon(r["status"] or "new")
        if role == Qt.CheckStateRole and c == self.COL_REVIEWED:
            return Qt.Checked if r.get("reviewed") else Qt.Unchecked
        if role == Qt.TextAlignmentRole:
            if c == self.COL_SQ:
                return int(Qt.AlignRight | Qt.AlignVCenter)
            if c in (self.COL_REVIEWED, self.COL_WELL):
                return int(Qt.AlignCenter)
        if role == Qt.BackgroundRole and r.get("reviewed"):
            return QBrush(QColor(str(active_theme_tokens()["row_reviewed"])))
        if role == Qt.DisplayRole:
            if c == 0:
                st = r["status"] or "new"
                return st.capitalize() if st in ("pass", "check", "low", "new") else st
            if c == self.COL_REVIEWED:
                return ""
            if c == self.COL_SQ:
                if r["sq"] is None:
                    return ""
                return f"{r['sq']:.2f}" + (" (manual)" if r["manual"] else "")
            v = r.get(self.KEYS[c])
            if c == self.COL_RUN_DATE and v:
                return v.replace("T", " ")
            return v if v is not None else ""
        if role == Qt.EditRole:
            if c == self.COL_REVIEWED:
                return "Reviewed" if r.get("reviewed") else ""
            if c in (0, self.COL_SQ):
                return self.data(idx, Qt.DisplayRole)
            v = r.get(self.KEYS[c])
            return v if v is not None else ""
        if role == Qt.UserRole:
            if c == self.COL_REVIEWED:
                return int(bool(r.get("reviewed")))
            if c == self.COL_SQ:
                return r["sq"] if r["sq"] is not None else -1.0
            return self.data(idx, Qt.DisplayRole)
        if role == Qt.ToolTipRole:
            if c == 0 and str(r["status"]).startswith("error"):
                return r["status"]
            if c == self.COL_REVIEWED:
                return "Mark sample as reviewed/edited (synced with Samples Plot)"
        return None

    def _row_snapshot(self, r: dict) -> dict:
        return {
            "sample_type": r.get("sample_type") or "",
            "panel": r.get("panel") or "",
            "size_standard": r.get("size_standard") or "",
            "method": r.get("method") or "",
            "reviewed": int(bool(r.get("reviewed"))),
            "status": r.get("status") or "new",
            "sizing_json": r.get("sizing_json"),
            "sq": r.get("sq"),
            "manual": bool(r.get("manual")),
        }

    def _apply_row_state(
        self,
        pid: int,
        sid: int,
        state: dict,
        *,
        mark_stale: bool = False,
        restore_edited_calls: Optional[List[dict]] = None,
    ):
        db_fields = {
            "sample_type": state["sample_type"],
            "panel": state["panel"],
            "size_standard": state["size_standard"],
            "method": state["method"],
            "reviewed": state["reviewed"],
            "status": state["status"],
            "sizing_json": state["sizing_json"],
        }
        self.ar.update_project_sample(pid, sid, **db_fields)
        if mark_stale:
            self.ar.mark_edited_calls_stale(pid, sid)
        elif restore_edited_calls is not None:
            self.ar.restore_edited_calls(pid, sid, restore_edited_calls)
        if self.pid == pid:
            for row_i, r in enumerate(self.rows):
                if r["sample_id"] == sid:
                    r.update(state)
                    self.dataChanged.emit(self.index(row_i, 0), self.index(row_i, self.columnCount() - 1))
                    break
        self.edited.emit()

    def setData(self, idx, value, role=Qt.EditRole):
        if not idx.isValid() or self.pid is None:
            return False
        c = idx.column()
        r = self.rows[idx.row()]

        if c == self.COL_REVIEWED and role in (Qt.CheckStateRole, Qt.EditRole):
            if role == Qt.CheckStateRole:
                val_int = getattr(value, "value", value)
                rev = 1 if val_int == int(Qt.Checked.value) else 0
            else:
                sval = str(value).strip().lower()
                rev = 1 if sval in ("1", "true", "yes", "reviewed", "checked", "x", "✓") else 0
            if int(bool(r.get("reviewed"))) == rev:
                return False
            old_state = self._row_snapshot(r)
            new_state = dict(old_state)
            new_state["reviewed"] = rev
            desc = "mark reviewed" if rev else "clear reviewed"
            if self.undo_stack is not None:
                self.undo_stack.push(EditSampleCellCommand(self, self.pid, r["sample_id"], old_state, new_state, desc))
            else:
                self._apply_row_state(self.pid, r["sample_id"], new_state)
            return True

        if role != Qt.EditRole or c not in self.EDITABLE:
            return False
        key = self.EDITABLE[c]
        value_str = "" if value is None else str(value)
        if (r.get(key) or "") == value_str:
            return False
        old_state = self._row_snapshot(r)
        new_state = dict(old_state)
        new_state[key] = value_str
        config_changed = key in ("panel", "size_standard", "method")
        if key == "size_standard":
            new_state["sizing_json"] = None
            new_state["sq"] = None
            new_state["manual"] = False
        if config_changed:
            new_state["status"] = "new"
            new_state["reviewed"] = 0
        old_edited = self.ar.snapshot_edited_calls(self.pid, r["sample_id"]) if config_changed else []
        desc = f"set {key.replace('_', ' ')}"
        if self.undo_stack is not None:
            self.undo_stack.push(
                EditSampleCellCommand(
                    self,
                    self.pid,
                    r["sample_id"],
                    old_state,
                    new_state,
                    desc,
                    mark_stale=config_changed and bool(old_edited),
                    old_edited_calls=old_edited,
                )
            )
        else:
            self._apply_row_state(
                self.pid,
                r["sample_id"],
                new_state,
                mark_stale=config_changed and bool(old_edited),
            )
        return True

    def set_reviewed_for_sid(self, sid: int, reviewed: bool):
        rev = 1 if reviewed else 0
        for row_i, r in enumerate(self.rows):
            if r["sample_id"] == sid:
                r["reviewed"] = rev
                self.dataChanged.emit(self.index(row_i, 0), self.index(row_i, self.columnCount() - 1))
                break


class ComboDelegate(QStyledItemDelegate):
    """Dropdown delegate that pops open immediately on double-click and propagates to multi-row selections."""

    def __init__(self, items_fn, table_view: Optional[QTableView] = None, parent=None):
        super().__init__(parent)
        self.items_fn = items_fn
        self.view = table_view

    def createEditor(self, parent, option, index):
        cb = QComboBox(parent)
        cb.addItems(self.items_fn())
        cb.activated.connect(lambda _i, ed=cb: self._commit_and_close(ed))

        def _popup():
            try:
                if cb.isVisible():
                    cb.showPopup()
            except RuntimeError:
                pass

        QTimer.singleShot(0, _popup)
        return cb

    def _commit_and_close(self, editor: QComboBox):
        self.commitData.emit(editor)
        self.closeEditor.emit(editor, QAbstractItemDelegate.NoHint)

    def setEditorData(self, editor, index):
        editor.blockSignals(True)
        editor.setCurrentText(index.data(Qt.EditRole) or "")
        editor.blockSignals(False)

    def setModelData(self, editor, model, index):
        val = editor.currentText()
        col = index.column()
        if self.view is not None and self.view.selectionModel() is not None:
            sel_idxs = self.view.selectionModel().selectedIndexes()
            sel_proxy_rows = sorted({i.row() for i in sel_idxs})
            saved_batch = list(getattr(self.view, "batch_proxy_rows", []))
            if len(saved_batch) > 1 and index.row() in saved_batch:
                sel_proxy_rows = saved_batch
                self.view.batch_proxy_rows = []
            if len(sel_proxy_rows) > 1 and index.row() in sel_proxy_rows:
                if hasattr(model, "mapToSource") and model.sourceModel() is not None:
                    src_model = model.sourceModel()
                    src_targets = [
                        (model.mapToSource(model.index(r, col)).row(), model.mapToSource(model.index(r, col)).column())
                        for r in sel_proxy_rows
                    ]
                    undo = getattr(src_model, "undo_stack", None)
                    col_lbl = SamplesModel.COLS[col] if col < len(SamplesModel.COLS) else "cell"
                    if undo is not None:
                        undo.beginMacro(f"set {col_lbl} ({len(src_targets)} samples)")
                    try:
                        for sr, sc in src_targets:
                            src_model.setData(src_model.index(sr, sc), val, Qt.EditRole)
                    finally:
                        if undo is not None:
                            undo.endMacro()
                    return
                for r in sel_proxy_rows:
                    model.setData(model.index(r, col), val, Qt.EditRole)
                return
        model.setData(index, val, Qt.EditRole)


def sample_type_items():
    return SAMPLE_TYPES


class GenotypesModel(QAbstractTableModel):
    BASE = ["Status", "Sample File", "Sample Name", "Panel", "Marker", "Dye"]
    TAIL = ["GQ", "Flags", "Review", "Historical", "Match", "Edited", "Comment"]

    reviewStatusChanged = Signal(int)

    def __init__(self, archive: Archive, n_alleles: int = 2, undo_stack: Optional[QUndoStack] = None):
        super().__init__()
        self.ar = archive
        self.undo_stack = undo_stack
        self.n = n_alleles
        self.pid = None
        self.rows: List[dict] = []
        self.cols = self._cols()

    def _cols(self):
        a = [f"Allele {i}" for i in range(1, self.n + 1)]
        s = [f"Size {i}" for i in range(1, self.n + 1)]
        h = [f"Height {i}" for i in range(1, self.n + 1)]
        return self.BASE + a + s + h + self.TAIL

    def load(self, pid, gq_pass=0.75, gq_low=0.25):
        self.beginResetModel()
        self.pid = pid
        self.rows = []
        hist_cache = {}
        if pid is not None:
            for r in self.ar.project_calls(pid):
                d = dict(r)
                c = json.loads(d["call_json"])
                d["al"] = c["alleles"]
                d["names"] = d["alleles"].split("/") if d["alleles"] else []
                key = (d["file_name"], d["sample_name"])
                if key not in hist_cache:
                    hist_cache[key] = self.ar.historical_for(*key)
                d["hist"] = hist_cache[key].get(d["marker"], "")
                d["match"] = "" if not d["hist"] else ("Pass" if _same(d["hist"], d["alleles"]) else "Mismatch")
                d["status"] = quality_class(d["gq"] or 0, gq_pass, gq_low)
                d["review_status"] = str(d.get("review_status") or "").strip().lower()
                self.rows.append(d)
        self.endResetModel()

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self, parent=QModelIndex()):
        return len(self.cols)

    COL_TIPS = {
        "Status": "Genotype call quality class derived from GQ (Green = Pass, Yellow = Check, Red = Low).",
        "Sample File": "Source .fsa/.hid trace filename.",
        "Sample Name": "Sample name from trace header.",
        "Panel": "Panel defining this marker and its allele bins.",
        "Marker": "Locus / marker name (double-click row to jump straight to this marker in Samples Plot).",
        "Dye": "Fluorescent dye channel of this marker.",
        "GQ": "Genotype Quality (0.00–1.00), penalized when quality flags (OB, LP, HB, XP, SP, PU, CC, CM, SQ, STALE, NC) are raised.",
        "Flags": "Quality flags: OB=Off-Bin (?), LP=Low Peak, HB=Het Imbalance, XP=Extra Peak, SP=Saturated, PU=Pull-Up, CC=Neg Control Contamination, CM=Pos Control Mismatch, SQ=Sizing Quality, STALE=Manual Edit Predates Config Change, NC=No Call.",
        "Review": "Per-marker review status for this sample: ✓ Reviewed or ⚑ Flagged (right-click rows or use Review/Flag buttons to mark individual markers independently).",
        "Historical": "Previously imported reference genotype for concordance validation.",
        "Match": "Concordance between current call and imported Historical reference (Pass / Mismatch).",
        "Edited": "Indicates manually curated calls (preserved automatically during re-analysis).",
        "Comment": "Editable per-locus note (double-click to edit; supports Undo/Redo and exports to reports).",
    }

    def headerData(self, s, o, role=Qt.DisplayRole):
        if o == Qt.Horizontal:
            if role == Qt.DisplayRole:
                return self.cols[s]
            if role == Qt.ToolTipRole:
                col = self.cols[s]
                if col in self.COL_TIPS:
                    return self.COL_TIPS[col]
                if col.startswith("Allele "):
                    return "Called allele bin name ('?' indicates an off-bin peak outside defined bins)."
                if col.startswith("Size "):
                    return "Calibrated fragment length in base pairs (bp), including any active project marker offset."
                if col.startswith("Height "):
                    return "Peak fluorescence amplitude in Relative Fluorescence Units (RFU)."
        return None

    def flags(self, idx):
        f = Qt.ItemIsEnabled | Qt.ItemIsSelectable
        if self.cols[idx.column()] == "Comment":
            f |= Qt.ItemIsEditable
        return f

    def _value(self, r, name):
        if name == "Status":
            return r["status"].capitalize()
        if name == "Sample File":
            return r["file_name"]
        if name == "Sample Name":
            return r["sample_name"]
        if name == "Panel":
            return r["panel"]
        if name == "Marker":
            return r["marker"]
        if name == "Dye":
            return r["dye"]
        if name.startswith("Allele "):
            i = int(name.split()[1]) - 1
            return r["names"][i] if i < len(r["names"]) else ""
        if name.startswith("Size ") or name.startswith("Height "):
            i = int(name.split()[1]) - 1
            al = r["al"] * 2 if (len(r["al"]) == 1 and self.n == 2 and len(r["names"]) == 2) else r["al"]
            if i >= len(al):
                return None
            return round(al[i]["size"], 2) if name.startswith("Size") else int(al[i]["height"])
        if name == "GQ":
            return round(r["gq"] or 0, 2)
        if name == "Flags":
            return r["flags"]
        if name == "Review":
            rs = r.get("review_status") or ""
            if rs == "reviewed":
                return "✓ Reviewed"
            if rs == "flagged":
                return "⚑ Flagged"
            return ""
        if name == "Historical":
            return r["hist"]
        if name == "Match":
            return r["match"]
        if name == "Edited":
            return "Manual" if r["edited"] else ""
        if name == "Comment":
            return r["comment"]
        return None

    def data(self, idx, role=Qt.DisplayRole):
        r = self.rows[idx.row()]
        name = self.cols[idx.column()]
        if role == Qt.DecorationRole and name == "Status":
            return status_icon(r["status"])
        if role == Qt.TextAlignmentRole:
            if name.startswith(("Size ", "Height ")) or name == "GQ":
                return int(Qt.AlignRight | Qt.AlignVCenter)
            if name.startswith("Allele ") or name in ("Match", "Edited", "Review"):
                return int(Qt.AlignCenter)
        if role == Qt.FontRole and (
            name.startswith("Allele ") or (name == "Review" and (r.get("review_status") or "") in ("reviewed", "flagged"))
        ):
            f = QFont()
            f.setBold(True)
            return f
        if role in (Qt.DisplayRole, Qt.EditRole):
            v = self._value(r, name)
            return "" if v is None else (v if not isinstance(v, float) else f"{v:.2f}")
        if role == Qt.UserRole:
            v = self._value(r, name)
            return -1 if v is None else v
        if role == Qt.BackgroundRole:
            tok = active_theme_tokens()
            dark = bool(tok["dark"])
            if r["match"] == "Mismatch":
                return QBrush(QColor(str(tok["row_mismatch"])))
            if (r.get("review_status") or "") == "flagged":
                return QBrush(QColor("#3A2A14" if dark else "#FFF4E5"))
            if r["edited"]:
                return QBrush(QColor(str(tok["row_edited"])))
        if role == Qt.ForegroundRole:
            dark = bool(active_theme_tokens()["dark"])
            if name == "Dye":
                return QBrush(dye_qcolor(r["dye"]))
            if name == "Review":
                rs = r.get("review_status") or ""
                if rs == "reviewed":
                    return QBrush(QColor("#4ADE80" if dark else "#15803D"))
                if rs == "flagged":
                    return QBrush(QColor("#FBBF24" if dark else "#B45309"))
            if name == "Match" and r["match"] == "Mismatch":
                return QBrush(QColor("#F87171" if dark else "#B91C1C"))
            if name == "Match" and r["match"] == "Pass":
                return QBrush(QColor("#4ADE80" if dark else "#15803D"))
        return None

    def _apply_review_statuses(self, pid: int, updates: List[Tuple[int, str, str]]):
        for sid, marker, status in updates:
            self.ar.set_call_review_status(pid, sid, marker, status)
        if self.pid == pid and updates:
            upd_map = {(int(sid), str(mk)): str(st) for sid, mk, st in updates}
            for row_i, r in enumerate(self.rows):
                key = (int(r["sample_id"]), str(r["marker"]))
                if key in upd_map:
                    r["review_status"] = upd_map[key]
                    self.dataChanged.emit(self.index(row_i, 0), self.index(row_i, len(self.cols) - 1))
        self.reviewStatusChanged.emit(pid)

    def set_review_statuses(self, target_rows: Sequence[dict], new_status: str) -> int:
        if self.pid is None:
            return 0
        norm = str(new_status or "").strip().lower()
        if norm not in ("", "reviewed", "flagged"):
            return 0
        changes: List[Tuple[int, str, str, str]] = []
        for r in target_rows:
            old_s = str(r.get("review_status") or "").strip().lower()
            if old_s != norm:
                changes.append((int(r["sample_id"]), str(r["marker"]), old_s, norm))
        if not changes:
            return 0
        verb = {"reviewed": "mark reviewed", "flagged": "flag for review", "": "clear review status"}[norm]
        lbl = f"{verb} ({len(changes)} marker{'s' if len(changes) != 1 else ''})"
        if self.undo_stack is not None:
            self.undo_stack.push(SetMarkerReviewStatusCommand(self, self.pid, changes, lbl))
        else:
            self._apply_review_statuses(self.pid, [(sid, mk, ns) for sid, mk, _, ns in changes])
        return len(changes)

    def _apply_comment(self, pid: int, sid: int, marker: str, value: str):
        with self.ar.con:
            self.ar.con.execute(
                "UPDATE calls SET comment=? WHERE project_id=? AND sample_id=? AND marker=?",
                (value, pid, sid, marker),
            )
        if self.pid == pid:
            c_idx = self.cols.index("Comment")
            for row_i, r in enumerate(self.rows):
                if r["sample_id"] == sid and r["marker"] == marker:
                    r["comment"] = value
                    idx = self.index(row_i, c_idx)
                    self.dataChanged.emit(idx, idx)
                    break

    def setData(self, idx, value, role=Qt.EditRole):
        if self.cols[idx.column()] != "Comment" or self.pid is None:
            return False
        r = self.rows[idx.row()]
        new_val = "" if value is None else str(value)
        old_val = r.get("comment") or ""
        if new_val == old_val:
            return False
        if self.undo_stack is not None:
            self.undo_stack.push(EditGenotypeCommentCommand(self, self.pid, r["sample_id"], r["marker"], old_val, new_val))
        else:
            self._apply_comment(self.pid, r["sample_id"], r["marker"], new_val)
        return True


def _same(a: str, b: str) -> bool:
    norm = lambda s: sorted(x.strip() for x in s.split("/") if x.strip())
    return norm(a) == norm(b)


class SortFilterProxy(QSortFilterProxyModel):
    """Supports text search, Reviewed/Mismatch/Flagged filters, and multi-level sorting."""

    multiSortChanged = Signal()

    def __init__(self):
        super().__init__()
        self.setSortRole(Qt.UserRole)
        self.setFilterCaseSensitivity(Qt.CaseInsensitive)
        self.setFilterKeyColumn(-1)
        self.only_mismatch = False
        self.only_flagged = False
        self.only_unreviewed = False
        self.review_filter = "all"  # 'all', 'flagged', 'reviewed', 'unreviewed'
        self.multi_sort_specs: List[Tuple[int, Qt.SortOrder]] = []
        self._use_multi_specs = False
        self._internal_sorting = False

    def set_multi_sort(self, specs: List[Tuple[int, Qt.SortOrder]]):
        cleaned: List[Tuple[int, Qt.SortOrder]] = []
        seen = set()
        for col, order in specs:
            if col >= 0 and col not in seen:
                cleaned.append((int(col), order))
                seen.add(int(col))
        self.multi_sort_specs = cleaned
        self._internal_sorting = True
        try:
            if not cleaned:
                self._use_multi_specs = False
                super().sort(-1, Qt.AscendingOrder)
            else:
                self._use_multi_specs = True
                self.invalidate()
                # Always pass AscendingOrder to Qt so Qt never inverts secondary sort orders
                super().sort(0, Qt.AscendingOrder)
        finally:
            self._internal_sorting = False
        self.multiSortChanged.emit()

    def clear_multi_sort(self):
        self.set_multi_sort([])

    def sort(self, column: int, order: Qt.SortOrder = Qt.AscendingOrder):
        if self._internal_sorting:
            super().sort(column, order)
            return
        if column < 0:
            self._use_multi_specs = False
            self.multi_sort_specs = []
            super().sort(column, order)
            self.multiSortChanged.emit()
            return

        mods = QApplication.keyboardModifiers()
        if mods & Qt.ShiftModifier and self.multi_sort_specs:
            updated = []
            found = False
            for c, o in self.multi_sort_specs:
                if c == column:
                    updated.append((column, order))
                    found = True
                else:
                    updated.append((c, o))
            if not found:
                updated.append((column, order))
            self.set_multi_sort(updated)
            return

        self._use_multi_specs = False
        self.multi_sort_specs = [(column, order)]
        super().sort(column, order)
        self.multiSortChanged.emit()

    def lessThan(self, a: QModelIndex, b: QModelIndex) -> bool:
        if self._use_multi_specs and self.multi_sort_specs:
            src = self.sourceModel()
            ra, rb = a.row(), b.row()
            for col, order in self.multi_sort_specs:
                va = src.index(ra, col).data(Qt.UserRole)
                vb = src.index(rb, col).data(Qt.UserRole)
                cmp = _compare_values(va, vb)
                if cmp != 0:
                    return (cmp < 0) if order == Qt.AscendingOrder else (cmp > 0)
            return ra < rb

        va, vb = a.data(Qt.UserRole), b.data(Qt.UserRole)
        return _compare_values(va, vb) < 0

    def filterAcceptsRow(self, row, parent):
        m = self.sourceModel()
        if isinstance(m, SamplesModel):
            r = m.rows[row]
            if self.only_unreviewed and r.get("reviewed"):
                return False
        elif isinstance(m, GenotypesModel):
            r = m.rows[row]
            rs = str(r.get("review_status") or "").strip().lower()
            if self.only_mismatch and r["match"] != "Mismatch":
                return False
            if self.only_flagged and r["status"] == "pass" and rs != "flagged":
                return False
            if self.review_filter == "flagged" and rs != "flagged":
                return False
            if self.review_filter == "reviewed" and rs != "reviewed":
                return False
            if self.review_filter == "unreviewed" and rs != "":
                return False
        return super().filterAcceptsRow(row, parent)
