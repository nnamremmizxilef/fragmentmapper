"""Core tests on real ABIF files and GeneMapper panel/bin files.

Reference data (downloaded by tests/get_test_data.sh, not redistributed):
  seqinr R package inst/abif (Charif & Lobry 2007), GPL-2
  Biopython Tests/Abi/test.fsa
"""
from __future__ import annotations

import json
import os
import shutil

import numpy as np
import pytest

from fragmentmapper.cli import main as cli_main
from fragmentmapper.core.abif import AbifFile
from fragmentmapper.core.analysis import AnalysisMethod, analyse_traces, auto_bins
from fragmentmapper.core.archive import Archive
from fragmentmapper.core.mockdata import DEMO_PANEL_NAME, DEMO_PROJECT_NAME, load_demo_project
from fragmentmapper.core.panels import load_genemapper_kit, write_bins, write_panels
from fragmentmapper.core.project import ProjectAnalyser
from fragmentmapper.core.sizing import BUILTIN_SIZE_STANDARDS, Calibrator, _southern3, size_sample
from fragmentmapper.core.tables import read_genotype_table, write_genotype_table

D = os.environ.get("FM_TESTDATA", os.path.join(os.path.dirname(__file__), "data"))
need = pytest.mark.skipif(not os.path.isdir(D), reason="test data not downloaded")
GS500 = BUILTIN_SIZE_STANDARDS["GS500LIZ"]


def test_southern_exact_through_points():
    m = np.array([3000.0, 3400.0, 3900.0])
    L0, m0, c = 20.0, 1500.0, 160000.0
    L = L0 + c / (m - m0)
    fm0, fL0, fc = _southern3(m, L)
    assert np.allclose([fm0, fL0, fc], [m0, L0, c])


def test_calibrator_methods_reproduce_standards():
    x = np.array([2774, 3109, 3622, 3749, 3869, 4369, 4936, 5554, 5991, 6114, 6682, 7213, 7636, 7731.0])
    s = np.array([75, 100, 139, 150, 160, 200, 250, 300, 340, 350, 400, 450, 490, 500.0])
    for meth in ("local_southern", "cubic_spline"):
        assert np.allclose(Calibrator(x, s, meth).size(x), s, atol=1e-6)
    y = Calibrator(x, s).size(np.arange(2774, 7731))
    assert np.all(np.diff(y) > 0)


@need
@pytest.mark.parametrize(
    "fname,expect",
    [
        ("2_FAC321_0000205983_B02_004.fsa", {75: 2774, 250: 4936, 500: 7731}),
        ("1_0000206138_C01_005.fsa", {75: 2837, 340: 6090, 500: 7843}),
    ],
)
def test_ladder_matching(fname, expect):
    tr = AbifFile(os.path.join(D, fname)).traces()
    r = size_sample(tr, 4, GS500)
    got = dict(zip(r.ladder_sizes.astype(int).tolist(), r.ladder_scans.astype(int).tolist()))
    for k, v in expect.items():
        assert got[k] == v
    assert r.sq >= 0.75


@need
def test_panels_roundtrip(tmp_path):
    ps = load_genemapper_kit(os.path.join(D, "Promega_Panels_v1.txt"), os.path.join(D, "Promega_Bins_v1.txt"))
    tpox = ps[0].marker("TPOX")
    assert (tpox.dye, tpox.repeat, tpox.stutter_ratio, tpox.control_alleles) == ("yellow", 4, 0.06, "8")
    write_panels(ps, tmp_path / "p.txt")
    write_bins(ps, tmp_path / "b.txt")
    ps2 = load_genemapper_kit(str(tmp_path / "p.txt"), str(tmp_path / "b.txt"))
    key = lambda P: [
        (p.name, [(m.name, m.dye, m.min_bp, m.max_bp, m.repeat, [(b.name, b.size) for b in m.bins]) for m in p.markers])
        for p in P
    ]
    assert key(ps) == key(ps2)


@need
def test_calls_reproducible_between_injections():
    ps = load_genemapper_kit(os.path.join(D, "AmpFLSTR_Panels_v1.txt"), os.path.join(D, "AmpFLSTR_Bins_v1.txt"))
    p = next(x for x in ps if x.name == "Identifiler_v1")
    res = []
    for f in ("1_FAC321_0000205983_B02_004.fsa", "2_FAC321_0000205983_B02_004.fsa"):
        r = analyse_traces(AbifFile(os.path.join(D, f)).traces(), 4, GS500, AnalysisMethod(), p)
        res.append({m: [a.size for a in c.alleles] for m, c in r.calls.items()})
    assert res[0].keys() == res[1].keys()
    for m in res[0]:
        assert len(res[0][m]) == len(res[1][m])
        assert np.allclose(res[0][m], res[1][m], atol=0.5), m


def test_auto_bins():
    rng = np.random.default_rng(1)
    obs = np.concatenate([rng.normal(150.1, 0.1, 20), rng.normal(152.2, 0.1, 15), rng.normal(158.0, 0.1, 5)])
    b = auto_bins(obs, repeat=2)
    assert [x[0] for x in b] == ["150", "152", "158"]


@need
def test_archive_project_and_tables(tmp_path):
    ar = Archive(str(tmp_path / "a.sqlite"))
    src = tmp_path / "in"
    src.mkdir()
    for f in os.listdir(D):
        if f.endswith(".fsa"):
            shutil.copy(os.path.join(D, f), src / f)
    st = ar.import_folder(str(src))
    assert st["added"] >= 5 and st["error"] == 0
    assert ar.import_folder(str(src))["duplicate"] == st["added"]
    ps = load_genemapper_kit(os.path.join(D, "AmpFLSTR_Panels_v1.txt"), os.path.join(D, "AmpFLSTR_Bins_v1.txt"))
    for p in ps:
        ar.save_panel(p)
    pid = ar.create_project("t")
    fac = [r["id"] for r in ar.search_samples("FAC321")]
    ar.add_to_project(pid, fac, panel="Identifiler_v1", size_standard="GS500LIZ", method="Microsatellite Default")
    stats = ProjectAnalyser(ar).analyse_project(pid)
    assert stats["analysed"] == 2
    rows = ar.project_calls(pid)
    assert len(rows) == 32
    # Manual edit survives re-analysis and is audited
    sid = fac[0]
    c = ar.get_call(pid, sid, "D8S1179")
    c.alleles = c.alleles[:1]
    c.alleles[0].allele = "12"
    ar.edit_call(pid, sid, "Identifiler_v1", c, "rename")
    ProjectAnalyser(ar).analyse_project(pid)
    assert ar.get_call(pid, sid, "D8S1179").allele_names() == ["12", "12"]
    assert len(ar.edits(pid)) == 1
    # Export / import table
    out = tmp_path / "g.txt"
    n = write_genotype_table([{**dict(r), **json.loads(r["call_json"]), "panel": r["panel"]} for r in rows], str(out))
    back = read_genotype_table(str(out))
    assert len(back) == n == 32
    ar.import_historical(back, "test")
    h = ar.historical_for(rows[0]["file_name"])
    assert len(h) == 16


@need
def test_cli_analyse(tmp_path):
    out = tmp_path / "cli_genotypes.txt"
    cli_main(
        [
            "analyse",
            "--panels",
            os.path.join(D, "AmpFLSTR_Panels_v1.txt"),
            "--bins",
            os.path.join(D, "AmpFLSTR_Bins_v1.txt"),
            "--panel",
            "Identifiler_v1",
            "--std",
            "GS500LIZ",
            "-o",
            str(out),
            os.path.join(D, "1_FAC321_0000205983_B02_004.fsa"),
        ]
    )
    rows = read_genotype_table(str(out))
    assert len(rows) == 16


def test_mock_demo_project_offline(tmp_path):
    ar = Archive(str(tmp_path / "demo.sqlite"))
    info = load_demo_project(ar)
    assert info["project_name"] == DEMO_PROJECT_NAME
    assert info["panel_name"] == DEMO_PANEL_NAME
    assert info["n_samples"] == 8
    samples = ar.project_samples(info["project_id"])
    assert len(samples) == 8
    assert all(s["status"] == "pass" for s in samples)
    calls = ar.project_calls(info["project_id"])
    assert len(calls) == 64
    # Verify expected demo scenarios: clean calls, OB microvariant, SP saturation, NC blank, historical mismatch
    flags_all = [c["flags"] for c in calls]
    assert any("OB" in f for f in flags_all)
    assert any("SP" in f for f in flags_all)
    assert any("NC" in f for f in flags_all)
    hist_a03 = ar.historical_for("Demo_A03_Spruce_003.fsa")
    assert hist_a03["Paab_03"] == "126/138"
    # Re-running load_demo_project refreshes idempotently without duplicating samples
    info2 = load_demo_project(ar)
    assert len(ar.project_samples(info2["project_id"])) == 8
