"""SQLite archive: sample index, projects, calls, audit trail, settings.

Design: fluorescence traces are NOT stored in the database. Original .fsa
files stay where they are (or in a managed archive folder) and are read on
demand; the database holds metadata, sizing, calls and the edit history.
This keeps the database lightweight for indexing large multi-year collections of
samples while keeping raw trace files untouched on disk.
"""
from __future__ import annotations

import datetime as _dt
import getpass
import hashlib
import json
import os
import shutil
import sqlite3
import threading
from collections import OrderedDict
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import numpy as np

from .. import __version__
from .abif import ABIFError, AbifFile
from .analysis import FLAG_WEIGHTS, AnalysisMethod, MarkerCall, builtin_methods
from .panels import Panel, validate_dye
from .sizing import BUILTIN_SIZE_STANDARDS, SizingResult

# Rollback journal (not WAL): WAL does not work on network filesystems, and
# archives are often kept on a lab file server (sqlite.org/wal.html).
SCHEMA = """
PRAGMA journal_mode=DELETE;
CREATE TABLE IF NOT EXISTS samples (
    id INTEGER PRIMARY KEY, sha1 TEXT UNIQUE, path TEXT, file_name TEXT,
    sample_name TEXT, well TEXT, run_name TEXT, container TEXT,
    instrument TEXT, model TEXT, run_start TEXT, dye_set TEXT,
    size_standard_tag TEXT, dye_names TEXT, n_dyes INTEGER, n_scans INTEGER,
    data_kind TEXT, file_size INTEGER, imported_at TEXT, notes TEXT DEFAULT ''
);
CREATE INDEX IF NOT EXISTS ix_samples_name ON samples(sample_name);
CREATE INDEX IF NOT EXISTS ix_samples_file ON samples(file_name);
CREATE INDEX IF NOT EXISTS ix_samples_run ON samples(run_start);
CREATE INDEX IF NOT EXISTS ix_samples_run_name ON samples(run_name);
CREATE INDEX IF NOT EXISTS ix_samples_sort ON samples(run_start DESC, file_name);
CREATE TABLE IF NOT EXISTS project_folders (
    id INTEGER PRIMARY KEY, name TEXT NOT NULL, parent_id INTEGER DEFAULT NULL,
    sort_order INTEGER DEFAULT 0, expanded INTEGER DEFAULT 1
);
CREATE TABLE IF NOT EXISTS projects (
    id INTEGER PRIMARY KEY, name TEXT UNIQUE, created TEXT, modified TEXT,
    notes TEXT DEFAULT '', allowed_panels TEXT DEFAULT '[]',
    folder_id INTEGER DEFAULT NULL, sort_order INTEGER DEFAULT 0
);
CREATE TABLE IF NOT EXISTS project_samples (
    project_id INTEGER, sample_id INTEGER, sample_type TEXT DEFAULT 'Sample',
    panel TEXT, size_standard TEXT, method TEXT, status TEXT DEFAULT 'new',
    sizing_json TEXT, reviewed INTEGER DEFAULT 0, config_hash TEXT DEFAULT '',
    PRIMARY KEY (project_id, sample_id)
);
CREATE INDEX IF NOT EXISTS ix_project_samples_sample ON project_samples(sample_id);
CREATE TABLE IF NOT EXISTS calls (
    project_id INTEGER, sample_id INTEGER, marker TEXT, panel TEXT, dye TEXT,
    alleles TEXT, gq REAL, flags TEXT, edited INTEGER DEFAULT 0, comment TEXT DEFAULT '',
    call_json TEXT, config_hash TEXT DEFAULT '', review_status TEXT DEFAULT '',
    PRIMARY KEY (project_id, sample_id, marker)
);
CREATE INDEX IF NOT EXISTS ix_calls_marker ON calls(marker, alleles);
CREATE INDEX IF NOT EXISTS ix_calls_sample ON calls(sample_id);
CREATE INDEX IF NOT EXISTS ix_calls_marker_sample ON calls(marker, sample_id);
CREATE INDEX IF NOT EXISTS ix_calls_gq ON calls(gq, sample_id);
CREATE TABLE IF NOT EXISTS edits (
    id INTEGER PRIMARY KEY, ts TEXT, user TEXT, project_id INTEGER, sample_id INTEGER,
    marker TEXT, action TEXT, before TEXT, after TEXT
);
CREATE TABLE IF NOT EXISTS historical_calls (
    id INTEGER PRIMARY KEY, source TEXT, sample_file TEXT, sample_name TEXT,
    panel TEXT, marker TEXT, alleles TEXT, sizes TEXT, heights TEXT, imported_at TEXT
);
CREATE INDEX IF NOT EXISTS ix_hist_file ON historical_calls(sample_file, marker);
CREATE INDEX IF NOT EXISTS ix_hist_name ON historical_calls(sample_name, marker);
CREATE TABLE IF NOT EXISTS panels (name TEXT PRIMARY KEY, kit TEXT, json TEXT);
CREATE TABLE IF NOT EXISTS size_standards (name TEXT PRIMARY KEY, dye TEXT, sizes TEXT);
CREATE TABLE IF NOT EXISTS methods (name TEXT PRIMARY KEY, json TEXT);
CREATE TABLE IF NOT EXISTS settings (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE IF NOT EXISTS marker_offsets (
    project_id INTEGER, marker TEXT, a REAL DEFAULT 0.0, b REAL DEFAULT 1.0,
    PRIMARY KEY (project_id, marker)
);
"""

SAMPLE_TYPES = ["Sample", "Positive Control", "Negative Control", "Allelic Ladder"]


def _now() -> str:
    return _dt.datetime.now().isoformat(timespec="seconds")


class TraceCache:
    """Small LRU cache of decoded traces keyed by (abspath, mtime_ns, size)."""

    def __init__(self, capacity: int = 256):
        self.capacity = capacity
        self._d: "OrderedDict[Tuple[str, int, int], Tuple[np.ndarray, np.ndarray]]" = OrderedDict()
        self._lock = threading.Lock()

    def clear(self) -> None:
        with self._lock:
            self._d.clear()

    def get(self, path: str):
        ap = os.path.abspath(path)
        st = os.stat(ap)
        key = (ap, st.st_mtime_ns, st.st_size)
        with self._lock:
            if key in self._d:
                self._d.move_to_end(key)
                return self._d[key]
        f = AbifFile(ap)
        val = (f.traces(), f.offscale_scans())
        with self._lock:
            for old_k in [k for k in self._d if k[0] == ap and k != key]:
                self._d.pop(old_k, None)
            self._d[key] = val
            while len(self._d) > self.capacity:
                self._d.popitem(last=False)
        return val


TRACES = TraceCache()


class Archive:
    def __init__(self, db_path: str, managed_dir: Optional[str] = None):
        self.db_path = db_path
        os.makedirs(os.path.dirname(os.path.abspath(db_path)) or ".", exist_ok=True)
        self.managed_dir = managed_dir
        self._local = threading.local()
        self.con.executescript(SCHEMA)
        self._migrate_schema()
        self._seed_defaults()

    def _migrate_schema(self):
        """Ensure new columns exist on older archive SQLite files."""
        p_cols = {r[1] for r in self.con.execute("PRAGMA table_info(projects)")}
        if "allowed_panels" not in p_cols:
            with self.con:
                self.con.execute("ALTER TABLE projects ADD COLUMN allowed_panels TEXT DEFAULT '[]'")
        if "folder_id" not in p_cols:
            with self.con:
                self.con.execute("ALTER TABLE projects ADD COLUMN folder_id INTEGER DEFAULT NULL")
        if "sort_order" not in p_cols:
            with self.con:
                self.con.execute("ALTER TABLE projects ADD COLUMN sort_order INTEGER DEFAULT 0")
        ps_cols = {r[1] for r in self.con.execute("PRAGMA table_info(project_samples)")}
        if "reviewed" not in ps_cols:
            with self.con:
                self.con.execute("ALTER TABLE project_samples ADD COLUMN reviewed INTEGER DEFAULT 0")
        if "config_hash" not in ps_cols:
            with self.con:
                self.con.execute("ALTER TABLE project_samples ADD COLUMN config_hash TEXT DEFAULT ''")
        c_cols = {r[1] for r in self.con.execute("PRAGMA table_info(calls)")}
        if "config_hash" not in c_cols:
            with self.con:
                self.con.execute("ALTER TABLE calls ADD COLUMN config_hash TEXT DEFAULT ''")
        if "review_status" not in c_cols:
            with self.con:
                self.con.execute("ALTER TABLE calls ADD COLUMN review_status TEXT DEFAULT ''")

    @property
    def con(self) -> sqlite3.Connection:
        c = getattr(self._local, "con", None)
        if c is None:
            c = sqlite3.connect(self.db_path, timeout=30)
            c.row_factory = sqlite3.Row
            self._local.con = c
        return c

    def _seed_defaults(self):
        with self.con:
            for name, sizes in BUILTIN_SIZE_STANDARDS.items():
                dye = "orange" if "orange" in name.lower() else "red"
                self.con.execute(
                    "INSERT OR IGNORE INTO size_standards VALUES (?,?,?)",
                    (name, dye, json.dumps(sizes)),
                )
            for m in builtin_methods():
                self.con.execute("INSERT OR IGNORE INTO methods VALUES (?,?)", (m.name, m.to_json()))

    # ------------------------------------------------------------ settings
    def setting(self, key: str, default=None):
        r = self.con.execute("SELECT value FROM settings WHERE key=?", (key,)).fetchone()
        return json.loads(r[0]) if r else default

    def set_setting(self, key: str, value) -> None:
        with self.con:
            self.con.execute("INSERT OR REPLACE INTO settings VALUES (?,?)", (key, json.dumps(value)))

    # ------------------------------------------------------- sample import
    def add_file(self, path: str, copy_to_managed: bool = False) -> Tuple[Optional[int], str]:
        """Index one FSA file. Duplicate detection by SHA-1."""
        try:
            h = AbifFile(path).header()
        except (ABIFError, OSError, ValueError, KeyError, IndexError) as e:
            return None, f"error: {e}"
        r = self.con.execute("SELECT id, path FROM samples WHERE sha1=?", (h.sha1,)).fetchone()
        if r:
            if not os.path.exists(r["path"]) and os.path.exists(h.path):
                with self.con:
                    self.con.execute("UPDATE samples SET path=? WHERE id=?", (h.path, r["id"]))
            return r["id"], "duplicate"
        stored = h.path
        if copy_to_managed and self.managed_dir:
            sub = os.path.join(self.managed_dir, h.sha1[:2])
            os.makedirs(sub, exist_ok=True)
            stored = os.path.join(sub, f"{h.sha1[:10]}_{h.file_name}")
            if not os.path.exists(stored):
                shutil.copy2(h.path, stored)
        with self.con:
            cur = self.con.execute(
                """INSERT INTO samples (sha1, path, file_name, sample_name, well, run_name, container,
                   instrument, model, run_start, dye_set, size_standard_tag, dye_names, n_dyes, n_scans,
                   data_kind, file_size, imported_at) VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)""",
                (
                    h.sha1,
                    stored,
                    h.file_name,
                    h.sample_name,
                    h.well,
                    h.run_name,
                    h.container,
                    h.instrument,
                    h.model,
                    h.run_start,
                    h.dye_set,
                    h.size_standard,
                    json.dumps(h.dye_names),
                    h.n_dyes,
                    h.n_scans,
                    h.data_kind,
                    os.path.getsize(path),
                    _now(),
                ),
            )
        return cur.lastrowid, "added"

    def import_folder(
        self,
        folder: str,
        copy_to_managed: bool = False,
        progress: Optional[Callable[[int, int, str], bool]] = None,
        extensions=(".fsa", ".hid"),
    ) -> Dict[str, int]:
        files = []
        for root, _dirs, names in os.walk(folder):
            files += [os.path.join(root, n) for n in names if n.lower().endswith(extensions)]
        files.sort()
        stats = {"added": 0, "duplicate": 0, "error": 0, "ids": []}
        for i, f in enumerate(files):
            sid, st = self.add_file(f, copy_to_managed)
            key = "error" if st.startswith("error") else st
            stats[key] += 1
            if sid:
                stats["ids"].append(sid)
            if progress and progress(i + 1, len(files), f) is False:
                break
        return stats

    def sample(self, sid: int) -> sqlite3.Row:
        return self.con.execute("SELECT * FROM samples WHERE id=?", (sid,)).fetchone()

    def traces(self, sid: int):
        return TRACES.get(self.sample(sid)["path"])

    def archive_facets(self) -> dict:
        """Distinct metadata values for populating Archive Browser filter dropdowns."""
        runs = [r[0] for r in self.con.execute("SELECT DISTINCT run_name FROM samples WHERE run_name!='' ORDER BY run_name")]
        plates = [r[0] for r in self.con.execute("SELECT DISTINCT container FROM samples WHERE container!='' ORDER BY container")]
        insts = [r[0] for r in self.con.execute("SELECT DISTINCT instrument FROM samples WHERE instrument!='' ORDER BY instrument")]
        markers = [r[0] for r in self.con.execute("SELECT DISTINCT marker FROM calls ORDER BY marker")]
        return {"runs": runs, "plates": plates, "instruments": insts, "markers": markers}

    def search_samples(
        self,
        text: str = "",
        date_from: str = "",
        date_to: str = "",
        marker: str = "",
        allele: str = "",
        limit: int = 5000,
        run_name: str = "",
        container: str = "",
        instrument: str = "",
        project_filter: str = "any",
        call_filter: str = "any",
    ) -> List[sqlite3.Row]:
        q = (
            "SELECT DISTINCT s.*, "
            "(SELECT COUNT(*) FROM project_samples ps2 WHERE ps2.sample_id = s.id) AS n_projects "
            "FROM samples s"
        )
        cond, args = [], []
        need_calls = bool(marker or allele or call_filter != "any")
        if need_calls:
            q += " JOIN calls c ON c.sample_id = s.id"
            if marker:
                cond.append("c.marker = ?")
                args.append(marker)
            if allele:
                if "-" in allele and all(p.strip().replace(".", "", 1).isdigit() for p in allele.split("-", 1)):
                    lo_s, hi_s = allele.split("-", 1)
                    lo_v, hi_v = float(lo_s), float(hi_s)
                    # Match numeric allele tokens inside lo..hi inside SQLite via cast or post-filter
                    cond.append("c.alleles != ''")
                else:
                    cond.append("('/' || c.alleles || '/') LIKE ?")
                    args.append(f"%/{allele}/%")
            if call_filter == "flagged":
                cond.append("c.gq < 0.75")
            elif call_filter == "offbin":
                cond.append("(' ' || c.flags || ' ') LIKE '% OB %'")
            elif call_filter == "edited":
                cond.append("c.edited = 1")

        if project_filter == "unassigned":
            cond.append("NOT EXISTS (SELECT 1 FROM project_samples ps WHERE ps.sample_id = s.id)")
        elif project_filter not in ("", "any") and str(project_filter).isdigit():
            cond.append("EXISTS (SELECT 1 FROM project_samples ps WHERE ps.sample_id = s.id AND ps.project_id = ?)")
            args.append(int(project_filter))

        for tok in text.split():
            cond.append(
                "(s.sample_name LIKE ? OR s.file_name LIKE ? OR s.run_name LIKE ? "
                "OR s.container LIKE ? OR s.well LIKE ? OR s.notes LIKE ?)"
            )
            args += [f"%{tok}%"] * 6

        if run_name:
            cond.append("s.run_name = ?")
            args.append(run_name)
        if container:
            cond.append("s.container = ?")
            args.append(container)
        if instrument:
            cond.append("s.instrument = ?")
            args.append(instrument)
        if date_from:
            cond.append("s.run_start >= ?")
            args.append(date_from)
        if date_to:
            cond.append("s.run_start <= ?")
            args.append(date_to + "T23:59:59")
        if cond:
            q += " WHERE " + " AND ".join(cond)
        q += " ORDER BY s.run_start DESC, s.file_name LIMIT ?"
        args.append(limit)
        rows = self.con.execute(q, args).fetchall()

        # Optional post-filter if allele range `lo-hi` was requested
        if allele and "-" in allele and all(p.strip().replace(".", "", 1).isdigit() for p in allele.split("-", 1)):
            lo_v, hi_v = map(float, allele.split("-", 1))
            valid_ids = set()
            mq = "SELECT sample_id, alleles FROM calls" + (" WHERE marker=?" if marker else "")
            margs = (marker,) if marker else ()
            for cr in self.con.execute(mq, margs):
                for tok in (cr["alleles"] or "").split("/"):
                    try:
                        val = float(tok)
                        if lo_v <= val <= hi_v:
                            valid_ids.add(cr["sample_id"])
                            break
                    except ValueError:
                        pass
            rows = [r for r in rows if r["id"] in valid_ids]
        return rows

    def count_samples(self) -> int:
        return self.con.execute("SELECT COUNT(*) FROM samples").fetchone()[0]

    # ------------------------------------------------------------ library
    def panels(self) -> Dict[str, Panel]:
        return {
            r["name"]: Panel.from_json(r["json"])
            for r in self.con.execute("SELECT * FROM panels ORDER BY kit, name")
        }

    def save_panel(self, p: Panel) -> None:
        with self.con:
            self.con.execute("INSERT OR REPLACE INTO panels VALUES (?,?,?)", (p.name, p.kit, p.to_json()))

    def delete_panel(self, name: str) -> None:
        with self.con:
            self.con.execute("DELETE FROM panels WHERE name=?", (name,))

    def size_standards(self) -> Dict[str, dict]:
        return {
            r["name"]: {"dye": r["dye"], "sizes": json.loads(r["sizes"])}
            for r in self.con.execute("SELECT * FROM size_standards ORDER BY name")
        }

    def save_size_standard(self, name: str, sizes: List[float], dye: str = "orange") -> None:
        validate_dye(dye)
        with self.con:
            self.con.execute(
                "INSERT OR REPLACE INTO size_standards VALUES (?,?,?)",
                (name, dye, json.dumps(sorted(sizes))),
            )

    def delete_size_standard(self, name: str) -> None:
        with self.con:
            self.con.execute("DELETE FROM size_standards WHERE name=?", (name,))

    def methods(self) -> Dict[str, AnalysisMethod]:
        return {
            r["name"]: AnalysisMethod.from_json(r["json"])
            for r in self.con.execute("SELECT * FROM methods ORDER BY name")
        }

    def save_method(self, m: AnalysisMethod) -> None:
        with self.con:
            self.con.execute("INSERT OR REPLACE INTO methods VALUES (?,?)", (m.name, m.to_json()))

    def delete_method(self, name: str) -> None:
        with self.con:
            self.con.execute("DELETE FROM methods WHERE name=?", (name,))

    # ------------------------------------------------------------ projects & folders
    def _next_sort_order(self, folder_id: Optional[int]) -> int:
        if folder_id is None:
            f_max = self.con.execute(
                "SELECT COALESCE(MAX(sort_order), -1) FROM project_folders WHERE parent_id IS NULL"
            ).fetchone()[0]
            p_max = self.con.execute(
                "SELECT COALESCE(MAX(sort_order), -1) FROM projects WHERE folder_id IS NULL"
            ).fetchone()[0]
        else:
            f_max = self.con.execute(
                "SELECT COALESCE(MAX(sort_order), -1) FROM project_folders WHERE parent_id=?", (folder_id,)
            ).fetchone()[0]
            p_max = self.con.execute(
                "SELECT COALESCE(MAX(sort_order), -1) FROM projects WHERE folder_id=?", (folder_id,)
            ).fetchone()[0]
        return int(max(f_max, p_max)) + 1

    def project_folders(self) -> List[sqlite3.Row]:
        return self.con.execute(
            "SELECT * FROM project_folders ORDER BY sort_order ASC, name COLLATE NOCASE ASC, id ASC"
        ).fetchall()

    def create_project_folder(self, name: str, parent_id: Optional[int] = None) -> int:
        order = self._next_sort_order(parent_id)
        with self.con:
            cur = self.con.execute(
                "INSERT INTO project_folders (name, parent_id, sort_order, expanded) VALUES (?,?,?,1)",
                (name.strip(), parent_id, order),
            )
        return int(cur.lastrowid)

    def rename_project_folder(self, folder_id: int, name: str) -> None:
        with self.con:
            self.con.execute("UPDATE project_folders SET name=? WHERE id=?", (name.strip(), folder_id))

    def set_folder_expanded(self, folder_id: int, expanded: bool) -> None:
        with self.con:
            self.con.execute("UPDATE project_folders SET expanded=? WHERE id=?", (1 if expanded else 0, folder_id))

    def _is_folder_descendant(self, candidate_parent_id: Optional[int], folder_id: int) -> bool:
        cur = candidate_parent_id
        seen = set()
        while cur is not None:
            if cur == folder_id:
                return True
            if cur in seen:
                break
            seen.add(cur)
            r = self.con.execute("SELECT parent_id FROM project_folders WHERE id=?", (cur,)).fetchone()
            cur = r["parent_id"] if r else None
        return False

    def move_project_folder(
        self, folder_id: int, parent_id: Optional[int], sort_order: Optional[int] = None
    ) -> None:
        if self._is_folder_descendant(parent_id, folder_id):
            return
        if sort_order is None:
            sort_order = self._next_sort_order(parent_id)
        with self.con:
            self.con.execute(
                "UPDATE project_folders SET parent_id=?, sort_order=? WHERE id=?",
                (parent_id, int(sort_order), folder_id),
            )

    def delete_project_folder(
        self,
        folder_id: int,
        remove_projects: bool = False,
        purge_unreferenced_samples: bool = False,
    ) -> List[int]:
        """Remove a project folder from the workspace viewer (never touches files on disk).

        If *remove_projects* is False, child folders and projects are moved up to the
        folder's parent. If True, all nested folders and projects inside are removed
        from the SQLite workspace. Returns IDs of any deleted projects.
        """
        row = self.con.execute("SELECT parent_id FROM project_folders WHERE id=?", (folder_id,)).fetchone()
        if not row:
            return []
        parent_id = row["parent_id"]
        if not remove_projects:
            with self.con:
                self.con.execute("UPDATE project_folders SET parent_id=? WHERE parent_id=?", (parent_id, folder_id))
                self.con.execute("UPDATE projects SET folder_id=? WHERE folder_id=?", (parent_id, folder_id))
                self.con.execute("DELETE FROM project_folders WHERE id=?", (folder_id,))
            return []

        # Collect entire descendant folder subtree
        to_visit = [folder_id]
        all_fids: List[int] = []
        while to_visit:
            fid = to_visit.pop()
            all_fids.append(fid)
            kids = self.con.execute("SELECT id FROM project_folders WHERE parent_id=?", (fid,)).fetchall()
            to_visit.extend(int(k["id"]) for k in kids)

        placeholders = ",".join("?" for _ in all_fids)
        pids = [
            int(r["id"])
            for r in self.con.execute(f"SELECT id FROM projects WHERE folder_id IN ({placeholders})", all_fids)
        ]
        for pid in pids:
            self.delete_project(pid, purge_unreferenced_samples=False)
        with self.con:
            self.con.execute(f"DELETE FROM project_folders WHERE id IN ({placeholders})", all_fids)
            if purge_unreferenced_samples:
                self.con.execute(
                    "DELETE FROM samples WHERE id NOT IN (SELECT DISTINCT sample_id FROM project_samples)"
                )
        return pids

    def projects(self) -> List[sqlite3.Row]:
        return self.con.execute(
            """SELECT p.*, (SELECT COUNT(*) FROM project_samples ps WHERE ps.project_id=p.id) AS n
               FROM projects p ORDER BY p.sort_order ASC, p.modified DESC, p.id ASC"""
        ).fetchall()

    def create_project(self, name: str, folder_id: Optional[int] = None) -> int:
        order = self._next_sort_order(folder_id)
        with self.con:
            cur = self.con.execute(
                "INSERT INTO projects (name, created, modified, folder_id, sort_order) VALUES (?,?,?,?,?)",
                (name, _now(), _now(), folder_id, order),
            )
        return cur.lastrowid

    def rename_project(self, pid: int, name: str) -> None:
        with self.con:
            self.con.execute("UPDATE projects SET name=?, modified=? WHERE id=?", (name, _now(), pid))

    def move_project(self, pid: int, folder_id: Optional[int], sort_order: Optional[int] = None) -> None:
        if sort_order is None:
            sort_order = self._next_sort_order(folder_id)
        with self.con:
            self.con.execute(
                "UPDATE projects SET folder_id=?, sort_order=? WHERE id=?",
                (folder_id, int(sort_order), pid),
            )

    def reorder_project_items(
        self, parent_folder_id: Optional[int], ordered_items: List[Tuple[str, int]]
    ) -> None:
        """Persist exact sibling order (folders and projects mixed) under *parent_folder_id*."""
        with self.con:
            for idx, (kind, item_id) in enumerate(ordered_items):
                if kind == "folder":
                    if not self._is_folder_descendant(parent_folder_id, item_id):
                        self.con.execute(
                            "UPDATE project_folders SET parent_id=?, sort_order=? WHERE id=?",
                            (parent_folder_id, idx, item_id),
                        )
                elif kind == "project":
                    self.con.execute(
                        "UPDATE projects SET folder_id=?, sort_order=? WHERE id=?",
                        (parent_folder_id, idx, item_id),
                    )

    def delete_project(self, pid: int, purge_unreferenced_samples: bool = False) -> None:
        """Remove a project from the local SQLite workspace (never deletes raw files on disk)."""
        with self.con:
            for t in ("project_samples", "calls", "edits", "marker_offsets"):
                self.con.execute(f"DELETE FROM {t} WHERE project_id=?", (pid,))
            self.con.execute("DELETE FROM projects WHERE id=?", (pid,))
            if purge_unreferenced_samples:
                self.con.execute(
                    "DELETE FROM samples WHERE id NOT IN (SELECT DISTINCT sample_id FROM project_samples)"
                )

    def snapshot_project_workspace(self, include_project_ids: Optional[Sequence[int]] = None) -> dict:
        """Capture lightweight folder/project hierarchy (plus full rows for specified projects) for Undo/Redo."""
        snap: dict = {
            "folders": [dict(r) for r in self.con.execute("SELECT * FROM project_folders ORDER BY id")],
            "projects_meta": [
                dict(r)
                for r in self.con.execute(
                    "SELECT id, name, folder_id, sort_order FROM projects ORDER BY id"
                )
            ],
            "full_projects": {},
        }
        if include_project_ids:
            for pid in set(int(x) for x in include_project_ids):
                prow = self.con.execute("SELECT * FROM projects WHERE id=?", (pid,)).fetchone()
                if not prow:
                    continue
                snap["full_projects"][pid] = {
                    "project": dict(prow),
                    "samples": [
                        dict(r)
                        for r in self.con.execute(
                            "SELECT DISTINCT s.* FROM samples s "
                            "JOIN project_samples ps ON ps.sample_id=s.id WHERE ps.project_id=?",
                            (pid,),
                        )
                    ],
                    "project_samples": [
                        dict(r) for r in self.con.execute("SELECT * FROM project_samples WHERE project_id=?", (pid,))
                    ],
                    "calls": [dict(r) for r in self.con.execute("SELECT * FROM calls WHERE project_id=?", (pid,))],
                    "edits": [dict(r) for r in self.con.execute("SELECT * FROM edits WHERE project_id=?", (pid,))],
                    "marker_offsets": [
                        dict(r) for r in self.con.execute("SELECT * FROM marker_offsets WHERE project_id=?", (pid,))
                    ],
                }
        return snap

    def restore_project_workspace(self, snap: dict, delete_missing_projects: bool = False) -> None:
        """Restore folder hierarchy, ordering, renames, and any snapshotted deleted projects."""
        sample_cols = (
            "id", "sha1", "path", "file_name", "sample_name", "well", "run_name", "container",
            "instrument", "model", "run_start", "dye_set", "size_standard_tag", "dye_names",
            "n_dyes", "n_scans", "data_kind", "file_size", "imported_at", "notes",
        )
        s_ph = ",".join("?" for _ in sample_cols)
        s_col_sql = ",".join(sample_cols)
        with self.con:
            self.con.execute("DELETE FROM project_folders")
            for f in snap.get("folders", []):
                self.con.execute(
                    "INSERT INTO project_folders (id, name, parent_id, sort_order, expanded) VALUES (?,?,?,?,?)",
                    (f["id"], f["name"], f["parent_id"], f["sort_order"], f["expanded"]),
                )

            # Re-insert any deleted projects (and any purged samples) included in full_projects
            for pid, pdata in snap.get("full_projects", {}).items():
                for srow in pdata.get("samples", []):
                    self.con.execute(
                        f"INSERT OR IGNORE INTO samples ({s_col_sql}) VALUES ({s_ph})",
                        tuple(srow.get(c) for c in sample_cols),
                    )
                p = pdata["project"]
                self.con.execute(
                    "INSERT OR REPLACE INTO projects "
                    "(id, name, created, modified, notes, allowed_panels, folder_id, sort_order) "
                    "VALUES (?,?,?,?,?,?,?,?)",
                    (
                        p["id"],
                        p["name"],
                        p["created"],
                        p["modified"],
                        p.get("notes", ""),
                        p.get("allowed_panels", "[]"),
                        p.get("folder_id"),
                        p.get("sort_order", 0),
                    ),
                )
                for t_name, cols in (
                    (
                        "project_samples",
                        (
                            "project_id", "sample_id", "sample_type", "panel", "size_standard",
                            "method", "status", "sizing_json", "reviewed", "config_hash",
                        ),
                    ),
                    (
                        "calls",
                        (
                            "project_id", "sample_id", "marker", "panel", "dye", "alleles",
                            "gq", "flags", "edited", "comment", "call_json", "config_hash",
                        ),
                    ),
                    (
                        "edits",
                        ("id", "ts", "user", "project_id", "sample_id", "marker", "action", "before", "after"),
                    ),
                    (
                        "marker_offsets",
                        ("project_id", "marker", "a", "b"),
                    ),
                ):
                    self.con.execute(f"DELETE FROM {t_name} WHERE project_id=?", (pid,))
                    ph = ",".join("?" for _ in cols)
                    col_sql = ",".join(cols)
                    for row in pdata.get(t_name, []):
                        self.con.execute(
                            f"INSERT OR REPLACE INTO {t_name} ({col_sql}) VALUES ({ph})",
                            tuple(row.get(c, "" if c == "config_hash" else None) for c in cols),
                        )

            snap_pids = {int(pm["id"]) for pm in snap.get("projects_meta", [])}
            if delete_missing_projects:
                cur_pids = {int(r[0]) for r in self.con.execute("SELECT id FROM projects")}
                for extra_pid in cur_pids - snap_pids:
                    for t in ("project_samples", "calls", "edits", "marker_offsets"):
                        self.con.execute(f"DELETE FROM {t} WHERE project_id=?", (extra_pid,))
                    self.con.execute("DELETE FROM projects WHERE id=?", (extra_pid,))

            # Apply names, folder_id, and sort_order to existing projects
            for pm in snap.get("projects_meta", []):
                self.con.execute(
                    "UPDATE projects SET name=?, folder_id=?, sort_order=? WHERE id=?",
                    (pm["name"], pm["folder_id"], pm["sort_order"], pm["id"]),
                )

    @staticmethod
    def _is_network_path(path: str) -> bool:
        """Heuristic check for mounted network/server paths on macOS, Windows, and Linux."""
        if not path:
            return False
        if path.startswith("\\\\") or path.startswith("//"):
            return True
        norm = path.replace("\\", "/")
        if norm.startswith("/Volumes/"):
            parts = norm.split("/")
            vol = parts[2].lower() if len(parts) > 2 else ""
            if vol and vol not in ("macintosh hd", "macintosh hd - data"):
                return True
        if norm.startswith(("/mnt/", "/net/", "/smb/", "/nfs/", "/run/user/")):
            return True
        return False

    def project_source_info(self, pid: int) -> dict:
        """Summarize where a project's raw .fsa/.hid files live (local vs server) and whether reachable."""
        rows = self.con.execute(
            "SELECT s.path FROM project_samples ps JOIN samples s ON s.id = ps.sample_id WHERE ps.project_id=?",
            (pid,),
        ).fetchall()
        paths = [str(r["path"]) for r in rows if r["path"]]
        if not paths:
            return {"location": "empty", "n_total": 0, "n_missing": 0, "offline": False, "common_dir": ""}
        n_net = sum(1 for p in paths if self._is_network_path(p))
        n_loc = len(paths) - n_net
        if n_net and n_loc:
            loc = "mixed"
        elif n_net:
            loc = "server"
        else:
            loc = "local"
        dirs = [os.path.dirname(p) for p in paths]
        dir_ok = {d: os.path.exists(d) for d in set(dirs)}
        if n_net > 0 and len(paths) > 200:
            # Avoid hundreds of slow SMB/NFS stat calls during sidebar refresh: check all
            # unique directories plus an evenly-spaced probe subset of files inside mounted dirs.
            present_dir_paths = [p for p in paths if dir_ok.get(os.path.dirname(p), False)]
            missing_dir_count = len(paths) - len(present_dir_paths)
            step = max(1, len(present_dir_paths) // 64)
            probes = present_dir_paths[::step][:64]
            probe_missing = sum(1 for p in probes if not os.path.exists(p))
            n_missing = missing_dir_count + probe_missing
        else:
            n_missing = sum(
                1 for p in paths if not (dir_ok.get(os.path.dirname(p), False) and os.path.exists(p))
            )
        try:
            common_dir = os.path.commonpath(dirs) if dirs else ""
        except ValueError:
            common_dir = dirs[0] if dirs else ""
        return {
            "location": loc,
            "n_total": len(paths),
            "n_missing": n_missing,
            "offline": n_missing > 0,
            "common_dir": common_dir,
        }

    def relink_project_folder(self, pid: int, new_dir: str) -> dict:
        """Relink moved/remounted .fsa/.hid files for project *pid* verifying SHA-1 integrity."""
        by_name: Dict[str, List[str]] = {}
        for root, _, files in os.walk(new_dir):
            for fn in files:
                if fn.lower().endswith((".fsa", ".hid")):
                    by_name.setdefault(fn.lower(), []).append(os.path.join(root, fn))
        rows = self.con.execute(
            "SELECT s.id, s.file_name, s.path, s.sha1 FROM project_samples ps "
            "JOIN samples s ON s.id = ps.sample_id WHERE ps.project_id=?",
            (pid,),
        ).fetchall()
        matched = unchanged = missing = checksum_mismatch = 0
        with self.con:
            for r in rows:
                cands = by_name.get(str(r["file_name"]).lower(), [])
                if not cands:
                    if os.path.exists(str(r["path"])):
                        unchanged += 1
                    else:
                        missing += 1
                    continue
                expected_sha = str(r["sha1"] or "").strip().lower()
                chosen: Optional[str] = None
                if expected_sha:
                    for cp in cands:
                        try:
                            if self._file_sha1(cp).lower() == expected_sha:
                                chosen = cp
                                break
                        except Exception:
                            pass
                    if chosen is None:
                        checksum_mismatch += 1
                        continue
                else:
                    chosen = cands[0]
                if os.path.abspath(chosen) == os.path.abspath(str(r["path"])):
                    unchanged += 1
                else:
                    self.con.execute("UPDATE samples SET path=? WHERE id=?", (chosen, int(r["id"])))
                    matched += 1
        return {
            "matched": matched,
            "unchanged": unchanged,
            "missing": missing,
            "checksum_mismatch": checksum_mismatch,
        }

    @staticmethod
    def _file_sha1(path: str) -> str:
        h = hashlib.sha1()
        with open(path, "rb") as fh:
            for chunk in iter(lambda: fh.read(65536), b""):
                h.update(chunk)
        return h.hexdigest()

    def copy_project_traces_locally(self, pid: int, dest_dir: str) -> dict:
        """Copy reachable raw traces of *pid* to *dest_dir* (read-only copy) and point samples to local copies."""
        os.makedirs(dest_dir, exist_ok=True)
        rows = self.con.execute(
            "SELECT s.id, s.file_name, s.path, s.sha1 FROM project_samples ps "
            "JOIN samples s ON s.id = ps.sample_id WHERE ps.project_id=?",
            (pid,),
        ).fetchall()
        copied = skipped = missing = 0
        with self.con:
            for r in rows:
                src = str(r["path"])
                if not os.path.exists(src):
                    missing += 1
                    continue
                fname = str(r["file_name"])
                dst = os.path.join(dest_dir, fname)
                if os.path.abspath(src) == os.path.abspath(dst):
                    skipped += 1
                    continue
                if os.path.exists(dst):
                    # Avoid clobbering/aliasing distinct files that share a filename (e.g. Plate1/A01.fsa vs Plate2/A01.fsa)
                    src_sha = str(r["sha1"] or "")
                    same_file = False
                    if src_sha:
                        try:
                            same_file = self._file_sha1(dst) == src_sha
                        except Exception:
                            same_file = False
                    if same_file:
                        skipped += 1
                        self.con.execute("UPDATE samples SET path=? WHERE id=?", (dst, int(r["id"])))
                        continue
                    stem, ext = os.path.splitext(fname)
                    parent_tag = os.path.basename(os.path.dirname(src)).replace(" ", "_")
                    cand = os.path.join(dest_dir, f"{parent_tag}_{fname}") if parent_tag else os.path.join(dest_dir, f"{stem}_{r['id']}{ext}")
                    if os.path.exists(cand):
                        cand = os.path.join(dest_dir, f"{stem}_{r['id']}{ext}")
                    dst = cand
                shutil.copy2(src, dst)
                copied += 1
                self.con.execute("UPDATE samples SET path=? WHERE id=?", (dst, int(r["id"])))
        return {"copied": copied, "skipped": skipped, "missing": missing}

    def touch(self, pid: int) -> None:
        with self.con:
            self.con.execute("UPDATE projects SET modified=? WHERE id=?", (_now(), pid))

    def project_allowed_panels(self, pid: Optional[int]) -> List[str]:
        if pid is None:
            return []
        r = self.con.execute("SELECT allowed_panels FROM projects WHERE id=?", (pid,)).fetchone()
        if not r or not r[0]:
            return []
        try:
            return [str(x) for x in json.loads(r[0])]
        except Exception:
            return []

    def set_project_allowed_panels(self, pid: int, panel_names: List[str]) -> None:
        with self.con:
            self.con.execute(
                "UPDATE projects SET allowed_panels=?, modified=? WHERE id=?",
                (json.dumps(sorted(set(panel_names))), _now(), pid),
            )

    def project_marker_offsets(self, pid: Optional[int]) -> Dict[str, Tuple[float, float]]:
        """Per-project linear mobility offsets y = a + b*x per marker (Peccoud, 2025)."""
        if pid is None:
            return {}
        return {
            r["marker"]: (float(r["a"]), float(r["b"]))
            for r in self.con.execute("SELECT marker, a, b FROM marker_offsets WHERE project_id=?", (pid,))
        }

    def set_marker_offset(self, pid: int, marker: str, a: float, b: float = 1.0) -> None:
        with self.con:
            if abs(a) < 1e-6 and abs(b - 1.0) < 1e-6:
                self.con.execute("DELETE FROM marker_offsets WHERE project_id=? AND marker=?", (pid, marker))
            else:
                self.con.execute(
                    "INSERT OR REPLACE INTO marker_offsets (project_id, marker, a, b) VALUES (?,?,?,?)",
                    (pid, marker, float(a), float(b)),
                )
        self.touch(pid)

    def clear_marker_offsets(self, pid: int) -> None:
        with self.con:
            self.con.execute("DELETE FROM marker_offsets WHERE project_id=?", (pid,))
        self.touch(pid)

    def saved_archive_filters(self) -> List[dict]:
        """Saved Smart Filter presets for Archive Browser."""
        vals = self.setting("saved_archive_filters", [])
        return vals if isinstance(vals, list) else []

    def save_archive_filters(self, filters: List[dict]) -> None:
        self.set_setting("saved_archive_filters", list(filters))

    def add_to_project(
        self,
        pid: int,
        sample_ids: Iterable[int],
        panel: str = "",
        size_standard: str = "",
        method: str = "",
    ) -> int:
        n = 0
        with self.con:
            for sid in sample_ids:
                cur = self.con.execute(
                    """INSERT OR IGNORE INTO project_samples (project_id, sample_id, panel, size_standard, method)
                       VALUES (?,?,?,?,?)""",
                    (pid, sid, panel, size_standard, method),
                )
                n += cur.rowcount
        self.touch(pid)
        return n

    def remove_from_project(self, pid: int, sample_ids: Iterable[int]) -> None:
        with self.con:
            for sid in sample_ids:
                self.con.execute("DELETE FROM project_samples WHERE project_id=? AND sample_id=?", (pid, sid))
                self.con.execute("DELETE FROM calls WHERE project_id=? AND sample_id=?", (pid, sid))

    def project_samples(self, pid: int) -> List[sqlite3.Row]:
        return self.con.execute(
            """SELECT ps.*, s.file_name, s.sample_name, s.well, s.run_name, s.run_start, s.path,
                      s.dye_names, s.n_dyes, s.instrument, s.size_standard_tag
               FROM project_samples ps JOIN samples s ON s.id = ps.sample_id
               WHERE ps.project_id=? ORDER BY s.run_start, s.well, s.file_name""",
            (pid,),
        ).fetchall()

    def update_project_sample(self, pid: int, sid: int, **fields) -> None:
        allowed = {
            "sample_type", "panel", "size_standard", "method",
            "status", "sizing_json", "reviewed", "config_hash",
        }
        sets = {k: v for k, v in fields.items() if k in allowed}
        if not sets:
            return
        with self.con:
            self.con.execute(
                f"UPDATE project_samples SET {', '.join(k + '=?' for k in sets)} "
                "WHERE project_id=? AND sample_id=?",
                (*sets.values(), pid, sid),
            )

    @staticmethod
    def _manual_sizing_signature(sizing_json: Optional[str]) -> Optional[dict]:
        """Return a canonical signature of manual ladder assignments when ``manual`` is True."""
        if not sizing_json:
            return None
        try:
            sd = json.loads(sizing_json) if isinstance(sizing_json, str) else dict(sizing_json)
            if not sd.get("manual"):
                return None
            return {
                "manual": True,
                "method": str(sd.get("method") or ""),
                "ladder_scans": [round(float(x), 3) for x in sd.get("ladder_scans", [])],
                "ladder_sizes": [round(float(x), 3) for x in sd.get("ladder_sizes", [])],
            }
        except Exception:
            return None

    def sample_config_hash(
        self,
        pid: int,
        panel_name: str = "",
        std_name: str = "",
        method_name: str = "",
        sample_type: str = "Sample",
        sizing_json: Optional[str] = None,
    ) -> str:
        """Stable hash of the active analysis configuration (software version, sample type, panel/bins,
        size standard, method, marker offsets, and manual ladder assignments)."""
        p_row = self.con.execute("SELECT json FROM panels WHERE name=?", (panel_name,)).fetchone()
        s_row = self.con.execute("SELECT dye, sizes FROM size_standards WHERE name=?", (std_name,)).fetchone()
        m_row = self.con.execute("SELECT json FROM methods WHERE name=?", (method_name,)).fetchone()
        payload = {
            "software_version": __version__,
            "sample_type": str(sample_type or "Sample"),
            "panel": panel_name,
            "panel_json": p_row["json"] if p_row else "",
            "std": std_name,
            "std_dye": s_row["dye"] if s_row else "",
            "std_sizes": s_row["sizes"] if s_row else "",
            "method": method_name,
            "method_json": m_row["json"] if m_row else "",
            "offsets": sorted(self.project_marker_offsets(pid).items()),
            "manual_sizing": self._manual_sizing_signature(sizing_json),
        }
        raw = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
        return hashlib.sha256(raw).hexdigest()[:16]

    def sample_ploidy(self, pid: int, sid: int) -> int:
        r = self.con.execute(
            "SELECT method FROM project_samples WHERE project_id=? AND sample_id=?",
            (pid, sid),
        ).fetchone()
        if r and r["method"]:
            mr = self.con.execute("SELECT json FROM methods WHERE name=?", (r["method"],)).fetchone()
            if mr and mr["json"]:
                try:
                    return max(1, int(AnalysisMethod.from_json(mr["json"]).ploidy))
                except Exception:
                    pass
        return 2

    def _current_sample_config_hash(self, pid: int, sid: int) -> str:
        r = self.con.execute(
            "SELECT panel, size_standard, method, sample_type, sizing_json "
            "FROM project_samples WHERE project_id=? AND sample_id=?",
            (pid, sid),
        ).fetchone()
        if not r:
            return ""
        return self.sample_config_hash(
            pid,
            r["panel"] or "",
            r["size_standard"] or "",
            r["method"] or "",
            sample_type=r["sample_type"] or "Sample",
            sizing_json=r["sizing_json"],
        )

    def sizing(self, pid: int, sid: int) -> Optional[SizingResult]:
        r = self.con.execute(
            "SELECT sizing_json FROM project_samples WHERE project_id=? AND sample_id=?",
            (pid, sid),
        ).fetchone()
        return SizingResult.from_dict(json.loads(r[0])) if r and r[0] else None

    # --------------------------------------------------------------- calls
    @staticmethod
    def _recompute_gq(flags: Sequence[str]) -> float:
        return round(max(0.0, 1.0 - sum(FLAG_WEIGHTS.get(f, 0.25) for f in flags)), 2)

    def save_calls(
        self,
        pid: int,
        sid: int,
        panel: str,
        calls: Dict[str, MarkerCall],
        keep_edited: bool = True,
        ploidy: Optional[int] = None,
        config_hash: str = "",
    ) -> None:
        eff_ploidy = self.sample_ploidy(pid, sid) if ploidy is None else max(1, int(ploidy))
        with self.con:
            edited = set()
            prev_review: Dict[str, str] = {}
            if keep_edited:
                prev_review = {
                    str(rr["marker"]): str(rr["review_status"] or "")
                    for rr in self.con.execute(
                        "SELECT marker, review_status FROM calls WHERE project_id=? AND sample_id=?",
                        (pid, sid),
                    ).fetchall()
                }
                for er in self.con.execute(
                    "SELECT marker, panel, config_hash, call_json FROM calls "
                    "WHERE project_id=? AND sample_id=? AND edited=1",
                    (pid, sid),
                ).fetchall():
                    mk = str(er["marker"])
                    edited.add(mk)
                    old_hash = str(er["config_hash"] or "")
                    old_panel = str(er["panel"] or "")
                    stale_changed = (
                        (bool(config_hash) and bool(old_hash) and old_hash != config_hash)
                        or (bool(panel) and bool(old_panel) and old_panel != panel)
                    )
                    if stale_changed and er["call_json"]:
                        mc = MarkerCall.from_dict(json.loads(er["call_json"]))
                        if "STALE" not in mc.flags:
                            mc.flags.append("STALE")
                            mc.gq = self._recompute_gq(mc.flags)
                            self._write_call(
                                pid, sid, old_panel or panel, mc,
                                ploidy=eff_ploidy, config_hash=old_hash,
                                review_status=prev_review.get(mk, ""),
                            )
                self.con.execute("DELETE FROM calls WHERE project_id=? AND sample_id=? AND edited=0", (pid, sid))
            else:
                self.con.execute("DELETE FROM calls WHERE project_id=? AND sample_id=?", (pid, sid))
            for m, c in calls.items():
                if m in edited:
                    continue
                self._write_call(
                    pid, sid, panel, c,
                    ploidy=eff_ploidy, config_hash=config_hash,
                    review_status=prev_review.get(m, ""),
                )

    def snapshot_edited_calls(self, pid: int, sid: int) -> List[dict]:
        return [
            dict(r)
            for r in self.con.execute(
                "SELECT * FROM calls WHERE project_id=? AND sample_id=? AND edited=1",
                (pid, sid),
            ).fetchall()
        ]

    def mark_edited_calls_stale(self, pid: int, sid: int) -> int:
        """Mark all manually edited calls on *(pid, sid)* with the STALE flag."""
        rows = self.con.execute(
            "SELECT marker, panel, config_hash, call_json FROM calls "
            "WHERE project_id=? AND sample_id=? AND edited=1",
            (pid, sid),
        ).fetchall()
        if not rows:
            return 0
        ploidy = self.sample_ploidy(pid, sid)
        n = 0
        with self.con:
            for r in rows:
                if not r["call_json"]:
                    continue
                mc = MarkerCall.from_dict(json.loads(r["call_json"]))
                if "STALE" not in mc.flags:
                    mc.flags.append("STALE")
                    mc.gq = self._recompute_gq(mc.flags)
                    self._write_call(
                        pid, sid, str(r["panel"] or ""), mc,
                        ploidy=ploidy, config_hash=str(r["config_hash"] or ""),
                    )
                    n += 1
        return n

    def restore_edited_calls(self, pid: int, sid: int, rows: Sequence[dict]) -> None:
        """Restore exact snapshotted edited calls (used by Undo/Redo)."""
        cols = (
            "project_id", "sample_id", "marker", "panel", "dye", "alleles",
            "gq", "flags", "edited", "comment", "call_json", "config_hash", "review_status",
        )
        ph = ",".join("?" for _ in cols)
        col_sql = ",".join(cols)
        with self.con:
            for r in rows:
                self.con.execute(
                    f"INSERT OR REPLACE INTO calls ({col_sql}) VALUES ({ph})",
                    tuple(r.get(c, "" if c in ("config_hash", "review_status") else None) for c in cols),
                )

    def count_stale_calls(self, pid: int, sids: Optional[Sequence[int]] = None) -> int:
        if sids:
            ph = ",".join("?" for _ in sids)
            r = self.con.execute(
                f"SELECT COUNT(*) FROM calls WHERE project_id=? AND sample_id IN ({ph}) "
                "AND (' ' || flags || ' ') LIKE '% STALE %'",
                (pid, *sids),
            ).fetchone()
        else:
            r = self.con.execute(
                "SELECT COUNT(*) FROM calls WHERE project_id=? AND (' ' || flags || ' ') LIKE '% STALE %'",
                (pid,),
            ).fetchone()
        return int(r[0]) if r else 0

    def _write_call(
        self,
        pid,
        sid,
        panel,
        c: MarkerCall,
        ploidy: int = 2,
        config_hash: str = "",
        review_status: Optional[str] = None,
    ):
        c.ploidy = max(1, int(ploidy))
        if review_status is None:
            prev = self.con.execute(
                "SELECT review_status FROM calls WHERE project_id=? AND sample_id=? AND marker=?",
                (pid, sid, c.marker),
            ).fetchone()
            eff_review = str(prev[0] or "") if prev else ""
        else:
            eff_review = str(review_status or "").strip().lower()
            if eff_review not in ("", "reviewed", "flagged"):
                eff_review = ""
        self.con.execute(
            "INSERT OR REPLACE INTO calls "
            "(project_id, sample_id, marker, panel, dye, alleles, gq, flags, edited, comment, call_json, config_hash, review_status) "
            "VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?)",
            (
                pid,
                sid,
                c.marker,
                panel,
                c.dye,
                "/".join(c.allele_names(ploidy=c.ploidy)),
                c.gq,
                " ".join(c.flags),
                int(c.edited),
                c.comment,
                json.dumps(c.to_dict()),
                config_hash,
                eff_review,
            ),
        )

    def set_call_review_status(self, pid: int, sid: int, marker: str, status: str) -> str:
        """Set per-marker review status ('', 'reviewed', or 'flagged') and log audit trail."""
        norm = str(status or "").strip().lower()
        if norm not in ("", "reviewed", "flagged"):
            raise ValueError(f"Invalid marker review_status: {status!r} (expected '', 'reviewed', or 'flagged')")
        row = self.con.execute(
            "SELECT review_status FROM calls WHERE project_id=? AND sample_id=? AND marker=?",
            (pid, sid, marker),
        ).fetchone()
        old = str(row[0] or "") if row else ""
        if row is not None:
            with self.con:
                self.con.execute(
                    "UPDATE calls SET review_status=? WHERE project_id=? AND sample_id=? AND marker=?",
                    (norm, pid, sid, marker),
                )
                if norm != old:
                    self.con.execute(
                        "INSERT INTO edits (ts, user, project_id, sample_id, marker, action, before, after) "
                        "VALUES (?,?,?,?,?,?,?,?)",
                        (_now(), getpass.getuser(), pid, sid, marker, "marker_review_status", old or "unreviewed", norm or "unreviewed"),
                    )
        return old

    def project_call_review_statuses(
        self, pid: int, sid: Optional[int] = None
    ) -> Dict[Tuple[int, str], str]:
        """Return {(sample_id, marker): review_status} for all reviewed/flagged calls in *pid*."""
        if sid is not None:
            rows = self.con.execute(
                "SELECT sample_id, marker, review_status FROM calls "
                "WHERE project_id=? AND sample_id=? AND COALESCE(review_status, '') != ''",
                (pid, sid),
            ).fetchall()
        else:
            rows = self.con.execute(
                "SELECT sample_id, marker, review_status FROM calls "
                "WHERE project_id=? AND COALESCE(review_status, '') != ''",
                (pid,),
            ).fetchall()
        return {(int(r[0]), str(r[1])): str(r[2]) for r in rows}

    def get_call(self, pid: int, sid: int, marker: str) -> Optional[MarkerCall]:
        r = self.con.execute(
            "SELECT call_json FROM calls WHERE project_id=? AND sample_id=? AND marker=?",
            (pid, sid, marker),
        ).fetchone()
        return MarkerCall.from_dict(json.loads(r[0])) if r else None

    def edit_call(
        self,
        pid: int,
        sid: int,
        panel: str,
        new: MarkerCall,
        action: str,
        ploidy: Optional[int] = None,
        config_hash: Optional[str] = None,
    ) -> None:
        """Store a manual edit and append to the audit trail."""
        eff_ploidy = self.sample_ploidy(pid, sid) if ploidy is None else max(1, int(ploidy))
        eff_hash = self._current_sample_config_hash(pid, sid) if config_hash is None else config_hash
        old = self.get_call(pid, sid, new.marker)
        new.edited = True
        if "STALE" in new.flags:
            new.flags = [f for f in new.flags if f != "STALE"]
            new.gq = self._recompute_gq(new.flags)
        with self.con:
            self._write_call(pid, sid, panel, new, ploidy=eff_ploidy, config_hash=eff_hash)
            self.con.execute(
                "INSERT INTO edits (ts, user, project_id, sample_id, marker, action, before, after) "
                "VALUES (?,?,?,?,?,?,?,?)",
                (
                    _now(),
                    getpass.getuser(),
                    pid,
                    sid,
                    new.marker,
                    action,
                    "/".join(old.allele_names(ploidy=eff_ploidy)) if old else "",
                    "/".join(new.allele_names(ploidy=eff_ploidy)),
                ),
            )
        self.touch(pid)

    def restore_call(
        self,
        pid: int,
        sid: int,
        panel: str,
        call: Optional[MarkerCall],
        marker: str,
        action: str = "undo",
        ploidy: Optional[int] = None,
        config_hash: Optional[str] = None,
    ) -> None:
        eff_ploidy = self.sample_ploidy(pid, sid) if ploidy is None else max(1, int(ploidy))
        eff_hash = self._current_sample_config_hash(pid, sid) if config_hash is None else config_hash
        cur = self.get_call(pid, sid, marker)
        with self.con:
            if call is None:
                self.con.execute(
                    "DELETE FROM calls WHERE project_id=? AND sample_id=? AND marker=?",
                    (pid, sid, marker),
                )
            else:
                self._write_call(pid, sid, panel, call, ploidy=eff_ploidy, config_hash=eff_hash)
            self.con.execute(
                "INSERT INTO edits (ts, user, project_id, sample_id, marker, action, before, after) "
                "VALUES (?,?,?,?,?,?,?,?)",
                (
                    _now(),
                    getpass.getuser(),
                    pid,
                    sid,
                    marker,
                    action,
                    "/".join(cur.allele_names(ploidy=eff_ploidy)) if cur else "",
                    "/".join(call.allele_names(ploidy=eff_ploidy)) if call else "",
                ),
            )

    def project_calls(self, pid: int) -> List[sqlite3.Row]:
        return self.con.execute(
            """SELECT c.*, s.file_name, s.sample_name FROM calls c JOIN samples s ON s.id=c.sample_id
               WHERE c.project_id=? ORDER BY s.file_name, c.marker""",
            (pid,),
        ).fetchall()

    def edits(self, pid: Optional[int] = None, limit: int = 2000) -> List[sqlite3.Row]:
        q = """SELECT e.*, s.file_name FROM edits e LEFT JOIN samples s ON s.id=e.sample_id"""
        args: list = []
        if pid is not None:
            q += " WHERE e.project_id=?"
            args.append(pid)
        q += " ORDER BY e.id DESC LIMIT ?"
        return self.con.execute(q, args + [limit]).fetchall()

    # ---------------------------------------------------- historical calls
    def import_historical(self, rows: List[dict], source: str) -> int:
        with self.con:
            for r in rows:
                self.con.execute(
                    """INSERT INTO historical_calls (source, sample_file, sample_name, panel, marker,
                       alleles, sizes, heights, imported_at) VALUES (?,?,?,?,?,?,?,?,?)""",
                    (
                        source,
                        r["sample_file"],
                        r["sample_name"],
                        r["panel"],
                        r["marker"],
                        "/".join(r["alleles"]),
                        "/".join(r["sizes"]),
                        "/".join(r["heights"]),
                        _now(),
                    ),
                )
        return len(rows)

    def historical_for(self, file_name: str, sample_name: str = "") -> Dict[str, str]:
        """Previously scored historical calls for one sample: {marker: 'A/B'}."""
        stem = os.path.splitext(file_name)[0]
        rows = self.con.execute(
            """SELECT marker, alleles FROM historical_calls
               WHERE sample_file IN (?, ?) ORDER BY id""",
            (file_name, stem),
        ).fetchall()
        if not rows and sample_name:
            rows = self.con.execute(
                "SELECT marker, alleles FROM historical_calls WHERE sample_name=? ORDER BY id",
                (sample_name,),
            ).fetchall()
        out = {}
        for r in rows:
            a = r["alleles"].split("/") if r["alleles"] else []
            if len(a) == 1:
                a = a * 2
            out[r["marker"]] = "/".join(a)
        return out

    def count_historical(self) -> int:
        return self.con.execute("SELECT COUNT(*) FROM historical_calls").fetchone()[0]
