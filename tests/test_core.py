"""Core unit and integration tests for FragmentMapper."""
from __future__ import annotations

import json
import os

import numpy as np
import pytest

from fragmentmapper.cli import main as cli_main
from fragmentmapper.core.abif import AbifFile
from fragmentmapper.core.analysis import AnalysisMethod, analyse_traces, auto_bins
from fragmentmapper.core.archive import Archive
from fragmentmapper.core.mockdata import (
    DEMO_PANEL_NAME,
    DEMO_PROJECT_NAME,
    build_demo_panel,
    load_demo_project,
)
from fragmentmapper.core.panels import load_panel_kit, write_bins, write_panels
from fragmentmapper.core.project import ProjectAnalyser
from fragmentmapper.core.sizing import BUILTIN_SIZE_STANDARDS, Calibrator, _southern3, size_sample
from fragmentmapper.core.tables import read_genotype_table, write_genotype_table

D = os.environ.get("FM_TESTDATA", os.path.join(os.path.dirname(__file__), "data"))
STD500 = BUILTIN_SIZE_STANDARDS["Standard_500_Orange"]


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


def test_panels_roundtrip(tmp_path):
    ps = [build_demo_panel()]
    p_file = tmp_path / "panels.txt"
    b_file = tmp_path / "bins.txt"
    write_panels(ps, str(p_file))
    write_bins(ps, str(b_file))
    ps2 = load_panel_kit(str(p_file), str(b_file))
    key = lambda P: [
        (
            p.name,
            [
                (m.name, m.dye, m.min_bp, m.max_bp, m.repeat, [(b.name, b.size) for b in m.bins])
                for m in p.markers
            ],
        )
        for p in P
    ]
    assert key(ps) == key(ps2)


def test_auto_bins():
    rng = np.random.default_rng(1)
    obs = np.concatenate([rng.normal(150.1, 0.1, 20), rng.normal(152.2, 0.1, 15), rng.normal(158.0, 0.1, 5)])
    b = auto_bins(obs, repeat=2)
    assert [x[0] for x in b] == ["150", "152", "158"]


def test_mock_demo_project_and_edit_audit(tmp_path):
    ar = Archive(str(tmp_path / "demo.sqlite"))
    info = load_demo_project(ar)
    assert info["project_name"] == DEMO_PROJECT_NAME
    assert info["panel_name"] == DEMO_PANEL_NAME
    assert info["n_samples"] == 8
    samples = ar.project_samples(info["project_id"])
    assert len(samples) == 8
    assert all(s["status"] == "pass" for s in samples)
    # SHA-1 duplicate detection on re-importing demo folder
    assert ar.import_folder(info["demo_dir"])["duplicate"] == 8

    calls = ar.project_calls(info["project_id"])
    assert len(calls) == 64
    flags_all = [c["flags"] for c in calls]
    assert any("OB" in f for f in flags_all)
    assert any("SP" in f for f in flags_all)
    assert any("NC" in f for f in flags_all)

    # Manual edit survives re-analysis and appends to audit trail
    pid = info["project_id"]
    sid = samples[0]["sample_id"]
    c = ar.get_call(pid, sid, "Fsyl_01")
    c.alleles = c.alleles[:1]
    c.alleles[0].allele = "112"
    ar.edit_call(pid, sid, DEMO_PANEL_NAME, c, "rename")
    ProjectAnalyser(ar).analyse_project(pid)
    assert ar.get_call(pid, sid, "Fsyl_01").allele_names() == ["112", "112"]
    assert len(ar.edits(pid)) == 1

    # Genotype table round-trip
    out = tmp_path / "genotypes.txt"
    n = write_genotype_table(
        [{**dict(r), **json.loads(r["call_json"]), "panel": r["panel"]} for r in ar.project_calls(pid)],
        str(out),
    )
    back = read_genotype_table(str(out))
    assert len(back) == n == 64

    # Historical reference comparison
    hist_a03 = ar.historical_for("Demo_A03_Spruce_003.fsa")
    assert hist_a03["Paab_03"] == "126/138"

    # Idempotent refresh
    info2 = load_demo_project(ar)
    assert len(ar.project_samples(info2["project_id"])) == 8


def test_cli_demo_and_analyse(tmp_path):
    ar_path = tmp_path / "cli.sqlite"
    fsa_dir = tmp_path / "fsa"
    cli_main(["demo", "--archive", str(ar_path), "--fsa-dir", str(fsa_dir)])
    p_file = tmp_path / "p.txt"
    b_file = tmp_path / "b.txt"
    panel = build_demo_panel()
    write_panels([panel], str(p_file))
    write_bins([panel], str(b_file))
    out = tmp_path / "out.txt"
    cli_main(
        [
            "analyse",
            "--panels",
            str(p_file),
            "--bins",
            str(b_file),
            "--panel",
            DEMO_PANEL_NAME,
            "--std",
            "Standard_500(-250)_Orange",
            "-o",
            str(out),
            str(fsa_dir / "Demo_A01_Beech_001.fsa"),
        ]
    )
    rows = read_genotype_table(str(out))
    assert len(rows) == 8


@pytest.mark.skipif(not os.path.isdir(D), reason="external reference data not downloaded")
@pytest.mark.parametrize(
    "fname,expect",
    [
        ("2_FAC321_0000205983_B02_004.fsa", {75: 2774, 250: 4936, 500: 7731}),
        ("1_0000206138_C01_005.fsa", {75: 2837, 340: 6090, 500: 7843}),
    ],
)
def test_external_fsa_ladder_matching(fname, expect):
    fpath = os.path.join(D, fname)
    if not os.path.exists(fpath):
        pytest.skip(f"{fname} not present")
    tr = AbifFile(fpath).traces()
    r = size_sample(tr, 4, STD500)
    got = dict(zip(r.ladder_sizes.astype(int).tolist(), r.ladder_scans.astype(int).tolist()))
    for k, v in expect.items():
        assert got[k] == v
    assert r.sq >= 0.75
