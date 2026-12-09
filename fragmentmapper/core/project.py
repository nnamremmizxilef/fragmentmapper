"""Project-level analysis: runs the pipeline for project samples, applies
per-project marker mobility offsets and project-wide 1-bp rescue, and persists
sizing and calls. GUI-independent, usable from scripts."""
from __future__ import annotations

import json
from typing import Callable, Dict, List, Optional, Set, Tuple

from .analysis import SampleAnalysis, analyse_traces, apply_project_1bp_rescue, quality_class
from .archive import Archive
from .panels import DYE_COLOURS, validate_dye


def std_channel(dye: str, n_dyes: int) -> int:
    norm = validate_dye(dye)
    idx = DYE_COLOURS.index(norm)
    if n_dyes <= 0 or idx >= n_dyes:
        raise ValueError(
            f"Size-standard dye {dye!r} maps to channel {idx}, "
            f"but trace only has {n_dyes} dye channel(s)."
        )
    return idx


class ProjectAnalyser:
    def __init__(self, archive: Archive):
        self.ar = archive
        self._panels = None
        self._stds = None
        self._methods = None

    def reload_library(self):
        self._panels = self.ar.panels()
        self._stds = self.ar.size_standards()
        self._methods = self.ar.methods()

    def analyse(
        self,
        pid: int,
        row,
        reuse_sizing: bool = True,
        persist: bool = True,
        marker_offsets: Optional[Dict[str, Tuple[float, float]]] = None,
    ) -> Optional[SampleAnalysis]:
        if self._panels is None:
            self.reload_library()
        sid = row["sample_id"]
        std_name = row["size_standard"] or ""
        panel_name = row["panel"] or ""
        std = self._stds.get(std_name)
        method = self._methods.get(row["method"] or "") or next(iter(self._methods.values()))
        panel = self._panels.get(panel_name)
        traces, offscale = self.ar.traces(sid)
        if std is None:
            return None
        ch = std_channel(std["dye"], traces.shape[0])
        sizing = self.ar.sizing(pid, sid) if reuse_sizing else None
        offsets = marker_offsets if marker_offsets is not None else self.ar.project_marker_offsets(pid)
        res = analyse_traces(
            traces,
            ch,
            std["sizes"],
            method,
            panel,
            sizing,
            offscale,
            marker_offsets=offsets,
            sample_type=row["sample_type"] or "Sample",
        )
        if persist:
            status = quality_class(res.sizing.sq, method.sq_pass, method.sq_low)
            sizing_str = json.dumps(res.sizing.to_dict())
            cfg_hash = self.ar.sample_config_hash(
                pid,
                panel_name,
                std_name,
                method.name,
                sample_type=row["sample_type"] or "Sample",
                sizing_json=sizing_str,
            )
            self.ar.update_project_sample(
                pid,
                sid,
                sizing_json=sizing_str,
                status=status,
                config_hash=cfg_hash,
            )
            if panel is not None:
                eff_ploidy = 1 if method.calling_mode == "aflp" else max(1, int(method.ploidy))
                self.ar.save_calls(
                    pid,
                    sid,
                    panel.name,
                    res.calls,
                    ploidy=eff_ploidy,
                    config_hash=cfg_hash,
                )
        return res

    def analyse_project(
        self,
        pid: int,
        only_new: bool = False,
        progress: Optional[Callable[[int, int, str], bool]] = None,
    ) -> Dict[str, int]:
        self.reload_library()
        rows = self.ar.project_samples(pid)
        if only_new:
            rows = [r for r in rows if r["status"] == "new"]
        offsets = self.ar.project_marker_offsets(pid)
        stats = {"analysed": 0, "skipped": 0, "failed": 0, "rescued_1bp": 0}
        records: List[Tuple[int, str, str, SampleAnalysis, Set[str]]] = []
        cfg_by_sid: Dict[int, Tuple[int, str]] = {}

        # Collect manually edited markers so project-wide 1-bp rescue never overrides manual curation
        edited_by_sid: Dict[int, Set[str]] = {}
        for er in self.ar.con.execute("SELECT sample_id, marker FROM calls WHERE project_id=? AND edited=1", (pid,)):
            edited_by_sid.setdefault(int(er["sample_id"]), set()).add(str(er["marker"]))

        for i, r in enumerate(rows):
            try:
                res = self.analyse(pid, r, reuse_sizing=True, persist=True, marker_offsets=offsets)
                if res is not None:
                    stats["analysed"] += 1
                    pname = r["panel"] or ""
                    std_name = r["size_standard"] or ""
                    meth_obj = self._methods.get(r["method"] or "") or next(iter(self._methods.values()))
                    mname = meth_obj.name
                    sid_i = int(r["sample_id"])
                    eff_ploidy = 1 if meth_obj.calling_mode == "aflp" else max(1, int(meth_obj.ploidy))
                    cfg_by_sid[sid_i] = (
                        eff_ploidy,
                        self.ar.sample_config_hash(
                            pid,
                            pname,
                            std_name,
                            mname,
                            sample_type=r["sample_type"] or "Sample",
                            sizing_json=json.dumps(res.sizing.to_dict()),
                        ),
                    )
                    records.append((sid_i, pname, mname, res, edited_by_sid.get(sid_i, set())))
                else:
                    stats["skipped"] += 1
            except Exception as e:
                self.ar.update_project_sample(pid, r["sample_id"], status=f"error: {e}"[:200])
                stats["failed"] += 1
            if progress and progress(i + 1, len(rows), r["file_name"]) is False:
                break

        # Project-wide 1-bp heterozygote vs. adenylation rescue (Peccoud, 2025)
        if len(records) >= 3:
            promoted = apply_project_1bp_rescue(records, self._panels, self._methods, marker_offsets=offsets)
            if promoted:
                with self.ar.con:
                    for sid, pname, _mname, new_mc in promoted:
                        ploidy, cfg_hash = cfg_by_sid.get(sid, (2, ""))
                        self.ar._write_call(pid, sid, pname, new_mc, ploidy=ploidy, config_hash=cfg_hash)
                stats["rescued_1bp"] = len(promoted)

        self.ar.touch(pid)
        return stats
