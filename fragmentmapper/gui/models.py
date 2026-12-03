"""Table models for the Samples and Genotypes tabs."""
from __future__ import annotations

import json
from typing import List, Optional

from PySide6.QtCore import QAbstractTableModel, QModelIndex, QSortFilterProxyModel, Qt, Signal
from PySide6.QtGui import QBrush, QColor, QFont
from PySide6.QtWidgets import QComboBox, QStyledItemDelegate

from ..core.analysis import quality_class
from ..core.archive import SAMPLE_TYPES, Archive
from .common import dye_qcolor, status_icon

MISMATCH_BG = QColor("#FEE2E2")
EDITED_BG = QColor("#EFF6FF")


class SamplesModel(QAbstractTableModel):
    COLS = [
        "Status",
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
    EDITABLE = {3: "sample_type", 4: "panel", 5: "size_standard", 6: "method"}
    edited = Signal()

    def __init__(self, archive: Archive):
        super().__init__()
        self.ar = archive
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
                self.rows.append(d)
        self.endResetModel()

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self, parent=QModelIndex()):
        return len(self.COLS)

    def headerData(self, s, o, role=Qt.DisplayRole):
        if o == Qt.Horizontal and role == Qt.DisplayRole:
            return self.COLS[s]
        return None

    def flags(self, idx):
        f = Qt.ItemIsEnabled | Qt.ItemIsSelectable
        if idx.column() in self.EDITABLE:
            f |= Qt.ItemIsEditable
        return f

    def data(self, idx, role=Qt.DisplayRole):
        r = self.rows[idx.row()]
        c = idx.column()
        if role == Qt.DecorationRole and c == 0:
            return status_icon(r["status"] or "new")
        if role == Qt.TextAlignmentRole and c in (7, 9):
            return int(Qt.AlignRight | Qt.AlignVCenter) if c == 7 else int(Qt.AlignCenter)
        if role in (Qt.DisplayRole, Qt.EditRole):
            if c == 0:
                st = r["status"] or "new"
                return st.capitalize() if st in ("pass", "check", "low", "new") else st
            if c == 7:
                if r["sq"] is None:
                    return ""
                return f"{r['sq']:.2f}" + (" (manual)" if r["manual"] else "")
            v = r.get(self.KEYS[c])
            if c == 10 and v:
                return v.replace("T", " ")
            return v if v is not None else ""
        if role == Qt.UserRole:
            if c == 7:
                return r["sq"] if r["sq"] is not None else -1
            return self.data(idx, Qt.DisplayRole)
        if role == Qt.ToolTipRole and c == 0 and str(r["status"]).startswith("error"):
            return r["status"]
        return None

    def setData(self, idx, value, role=Qt.EditRole):
        if role != Qt.EditRole or idx.column() not in self.EDITABLE:
            return False
        key = self.EDITABLE[idx.column()]
        r = self.rows[idx.row()]
        if r.get(key) == value:
            return False
        r[key] = value
        fields = {key: value}
        if key in ("size_standard",):
            fields["sizing_json"] = None
            r["sq"] = None
        if key != "sample_type":
            fields["status"] = "new"
            r["status"] = "new"
        self.ar.update_project_sample(self.pid, r["sample_id"], **fields)
        self.dataChanged.emit(self.index(idx.row(), 0), self.index(idx.row(), self.columnCount() - 1))
        self.edited.emit()
        return True


class ComboDelegate(QStyledItemDelegate):
    def __init__(self, items_fn, parent=None):
        super().__init__(parent)
        self.items_fn = items_fn

    def createEditor(self, parent, option, index):
        cb = QComboBox(parent)
        cb.addItems(self.items_fn())
        return cb

    def setEditorData(self, editor, index):
        editor.setCurrentText(index.data(Qt.EditRole) or "")

    def setModelData(self, editor, model, index):
        model.setData(index, editor.currentText(), Qt.EditRole)


def sample_type_items():
    return SAMPLE_TYPES


class GenotypesModel(QAbstractTableModel):
    BASE = ["Status", "Sample File", "Sample Name", "Panel", "Marker", "Dye"]
    TAIL = ["GQ", "Flags", "Historical", "Match", "Edited", "Comment"]

    def __init__(self, archive: Archive, n_alleles: int = 2):
        super().__init__()
        self.ar = archive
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
                self.rows.append(d)
        self.endResetModel()

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self, parent=QModelIndex()):
        return len(self.cols)

    def headerData(self, s, o, role=Qt.DisplayRole):
        if o == Qt.Horizontal and role == Qt.DisplayRole:
            return self.cols[s]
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
            al = r["al"] * 2 if len(r["al"]) == 1 else r["al"]
            if i >= len(al):
                return None
            return round(al[i]["size"], 2) if name.startswith("Size") else int(al[i]["height"])
        if name == "GQ":
            return round(r["gq"] or 0, 2)
        if name == "Flags":
            return r["flags"]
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
            if name.startswith("Allele ") or name in ("Match", "Edited"):
                return int(Qt.AlignCenter)
        if role == Qt.FontRole and name.startswith("Allele "):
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
            if r["match"] == "Mismatch":
                return QBrush(MISMATCH_BG)
            if r["edited"]:
                return QBrush(EDITED_BG)
        if role == Qt.ForegroundRole:
            if name == "Dye":
                return QBrush(dye_qcolor(r["dye"]))
            if name == "Match" and r["match"] == "Mismatch":
                return QBrush(QColor("#B91C1C"))
            if name == "Match" and r["match"] == "Pass":
                return QBrush(QColor("#15803D"))
        return None

    def setData(self, idx, value, role=Qt.EditRole):
        if self.cols[idx.column()] != "Comment":
            return False
        r = self.rows[idx.row()]
        r["comment"] = value
        with self.ar.con:
            self.ar.con.execute(
                "UPDATE calls SET comment=? WHERE project_id=? AND sample_id=? AND marker=?",
                (value, self.pid, r["sample_id"], r["marker"]),
            )
        self.dataChanged.emit(idx, idx)
        return True


def _same(a: str, b: str) -> bool:
    norm = lambda s: sorted(x.strip() for x in s.split("/") if x.strip())
    return norm(a) == norm(b)


class SortFilterProxy(QSortFilterProxyModel):
    def __init__(self):
        super().__init__()
        self.setSortRole(Qt.UserRole)
        self.setFilterCaseSensitivity(Qt.CaseInsensitive)
        self.setFilterKeyColumn(-1)
        self.only_mismatch = False
        self.only_flagged = False

    def lessThan(self, a, b):
        va, vb = a.data(Qt.UserRole), b.data(Qt.UserRole)
        try:
            return va < vb
        except TypeError:
            return str(va) < str(vb)

    def filterAcceptsRow(self, row, parent):
        m = self.sourceModel()
        if isinstance(m, GenotypesModel):
            r = m.rows[row]
            if self.only_mismatch and r["match"] != "Mismatch":
                return False
            if self.only_flagged and r["status"] == "pass":
                return False
        return super().filterAcceptsRow(row, parent)
