"""Core unit and integration tests for FragmentMapper."""
from __future__ import annotations

import json
import os

import numpy as np
import pytest

from fragmentmapper.cli import main as cli_main
from fragmentmapper.core.abif import AbifFile
from fragmentmapper.core.analysis import (
    AnalysisMethod,
    SampleAnalysis,
    analyse_traces,
    apply_project_1bp_rescue,
    auto_bins,
    call_marker,
    estimate_marker_offset,
    generate_aflp_panel,
)
from fragmentmapper.core.archive import Archive
from fragmentmapper.core.mockdata import (
    DEMO_PANEL_NAME,
    DEMO_PROJECT_NAME,
    build_demo_panel,
    load_demo_project,
)
from fragmentmapper.core.panels import Bin, Marker, Panel, load_panel_kit, write_bins, write_panels
from fragmentmapper.core.peaks import PeakTable, baseline_correct_peak_preserving, detect_crosstalk, find_trace_peaks
from fragmentmapper.core.project import ProjectAnalyser
from fragmentmapper.core.sizing import BUILTIN_SIZE_STANDARDS, Calibrator, SizingResult, _southern3, size_sample
from fragmentmapper.core.tables import read_genotype_table, write_genotype_table

D = os.environ.get("FM_TESTDATA", os.path.join(os.path.dirname(__file__), "data"))
STD500 = BUILTIN_SIZE_STANDARDS["Standard_500_Orange"]
STD500_NO250 = BUILTIN_SIZE_STANDARDS["Standard_500(-250)_Orange"]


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


def test_standard_500_minus_250_matches_500_peak_under_end_compression():
    """Verify Standard_500(-250)_Orange reliably matches the terminal 500 nt peak
    even when capillary end-compression shrinks the 490->500 scan spacing by ~16%."""
    sizes = np.array(STD500_NO250, dtype=float)
    # Realistic scan positions with terminal compression between 490 and 500
    scans = np.array(
        [2220, 2430, 2774, 3109, 3622, 3749, 3869, 4369, 5554, 5991, 6114, 6682, 7213, 7636, 7724],
        dtype=float,
    )
    n_scans = 8400
    grid = np.arange(n_scans, dtype=float)
    orange = np.zeros(n_scans, dtype=np.float32)
    for sc in scans:
        orange += (850.0 * np.exp(-0.5 * ((grid - sc) / 3.4) ** 2)).astype(np.float32)
    traces = np.zeros((5, n_scans), dtype=np.float32)
    traces[4] = orange

    res = size_sample(traces, 4, STD500_NO250)
    matched_sizes = res.ladder_sizes.astype(int).tolist()
    assert 500 in matched_sizes
    assert len(matched_sizes) == len(STD500_NO250)
    assert abs(res.ladder_scans[-1] - 7724) <= 1
    assert res.sq >= 0.85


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

    # Project panel filter & sample reviewed persistence
    pid = info["project_id"]
    sid = samples[0]["sample_id"]
    assert ar.project_allowed_panels(pid) == []
    ar.set_project_allowed_panels(pid, [DEMO_PANEL_NAME])
    assert ar.project_allowed_panels(pid) == [DEMO_PANEL_NAME]
    ar.set_project_allowed_panels(pid, [])

    ar.update_project_sample(pid, sid, reviewed=1)
    assert ar.project_samples(pid)[0]["reviewed"] == 1
    ar.update_project_sample(pid, sid, reviewed=0)

    # Manual edit survives re-analysis and appends to audit trail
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

    # Built-in analysis methods seeded
    methods = ar.methods()
    assert len(methods) >= 6
    assert "Microsatellite (Peak-Preserving Baseline)" in methods
    assert "Polyploid Microsatellite (4n)" in methods
    assert "Dominant / AFLP (Presence-Absence)" in methods

    # Multi-faceted archive search (multi-token, allele range, call filter, facets)
    facets = ar.archive_facets()
    assert len(facets["runs"]) >= 1 and len(facets["markers"]) == 8
    assert len(ar.search_samples(text="Beech A01")) == 1
    assert len(ar.search_samples(marker="Fsyl_02", call_filter="offbin")) == 1
    assert len(ar.search_samples(marker="Fsyl_01", allele="108-112")) >= 3
    assert len(ar.search_samples(project_filter="unassigned")) == 0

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
    # Both Standard_500_Orange and Standard_500(-250)_Orange must match the 500 nt peak
    r = size_sample(tr, 4, STD500)
    got = dict(zip(r.ladder_sizes.astype(int).tolist(), r.ladder_scans.astype(int).tolist()))
    for k, v in expect.items():
        assert got[k] == v
    assert r.sq >= 0.75

    r_no250 = size_sample(tr, 4, STD500_NO250)
    got_no250 = dict(zip(r_no250.ladder_sizes.astype(int).tolist(), r_no250.ladder_scans.astype(int).tolist()))
    assert got_no250[500] == expect[500]
    assert r_no250.sq >= 0.75


def test_baseline_peak_preserving():
    """3-pass peak-preserving baseline drops troughs near 0 while preserving true apex heights."""
    n = 400
    x = np.arange(n, dtype=float)
    slope_base = 250.0 - 0.35 * x
    raw = slope_base + 1200.0 * np.exp(-0.5 * ((x - 140.0) / 3.0) ** 2) + 700.0 * np.exp(-0.5 * ((x - 260.0) / 3.0) ** 2)
    corr = baseline_correct_peak_preserving(raw, min_height=50.0, preserve_height=True)
    # Trough far from peaks is brought near zero
    assert float(np.median(corr[40:100])) < 15.0
    assert float(np.median(corr[180:220])) < 15.0
    # Peak apex heights are preserved near their original raw amplitudes (>1250 and >750)
    assert float(corr[140]) > 1250.0
    assert float(corr[260]) > 750.0


def test_detect_crosstalk_enhanced():
    """Enhanced crosstalk flags aligned pull-up and saturation bleed with exact source dye, preserving true peaks."""
    n = 600
    x = np.arange(n, dtype=float)
    sig = np.zeros((4, n), dtype=np.float32)
    # 1. Tall blue peak at scan 150 with exact-aligned green pull-up (7%)
    sig[0] += (5000.0 * np.exp(-0.5 * ((x - 150.0) / 3.0) ** 2)).astype(np.float32)
    sig[1] += (350.0 * np.exp(-0.5 * ((x - 150.0) / 3.0) ** 2)).astype(np.float32)
    # 2. Saturated blue peak at scan 320 with green bleed inside saturated span
    sat_blue = np.minimum(32000.0, 45000.0 * np.exp(-0.5 * ((x - 320.0) / 4.0) ** 2))
    sig[0] += sat_blue.astype(np.float32)
    sig[1] += (1800.0 * np.exp(-0.5 * ((x - 320.0) / 3.2) ** 2)).astype(np.float32)
    offscale = np.where(sat_blue >= 31999.0)[0]
    # 3. Genuine independent green peak at scan 460
    sig[1] += (1200.0 * np.exp(-0.5 * ((x - 460.0) / 3.0) ** 2)).astype(np.float32)

    tables = [find_trace_peaks(sig[d], min_height=50.0, min_fwhm=1.0, offscale=offscale) for d in range(4)]
    masks, sources = detect_crosstalk(sig, tables, offscale=offscale, ratio=0.1, mode="enhanced")

    # Green channel has 3 peaks: 150 (pull-up from blue=0), 320 (sat pull-up from blue=0), 460 (genuine)
    g_scans = tables[1].scan.tolist()
    assert len(g_scans) == 3
    idx_150 = int(np.argmin(np.abs(tables[1].scan - 150)))
    idx_320 = int(np.argmin(np.abs(tables[1].scan - 320)))
    idx_460 = int(np.argmin(np.abs(tables[1].scan - 460)))
    assert masks[1][idx_150] and sources[1][idx_150] == 0
    assert masks[1][idx_320] and sources[1][idx_320] == 0
    assert not masks[1][idx_460] and sources[1][idx_460] == -1


def _synthetic_sample_analysis(peak_specs, n_dyes=4):
    """Build a minimal SampleAnalysis with synthetic peaks at specified (bp, height, sat_scans) in dye 0."""
    n = 1000
    sizes = np.linspace(50.0, 300.0, n)
    sig = np.zeros((n_dyes, n), dtype=np.float32)
    scans = np.array([int(np.argmin(np.abs(sizes - bp))) for bp, _, _ in peak_specs], dtype=int)
    ps = np.array([float(bp) for bp, _, _ in peak_specs], dtype=float)
    heights = np.array([float(h) for _, h, _ in peak_specs], dtype=float)
    sat_cnt = np.array([int(sc) for _, _, sc in peak_specs], dtype=int)
    pt0 = PeakTable(
        scan=scans,
        height=heights,
        area=heights * 4.0,
        fwhm=np.full(len(scans), 3.0),
        left=scans - 4.0,
        right=scans + 4.0,
        saturated=sat_cnt > 0,
        sat_scans=sat_cnt,
    )
    empty_pt = PeakTable(
        np.zeros(0, int), np.zeros(0), np.zeros(0), np.zeros(0), np.zeros(0), np.zeros(0), np.zeros(0, bool)
    )
    peaks = [pt0] + [empty_pt] * (n_dyes - 1)
    psizes = [ps] + [np.zeros(0)] * (n_dyes - 1)
    pullup = [np.zeros(len(p), bool) for p in peaks]
    pull_src = [np.full(len(p), -1, int) for p in peaks]
    sizing = SizingResult(
        np.array([100.0, 300.0, 600.0, 900.0]),
        np.array([75.0, 125.0, 200.0, 275.0]),
        "local_southern",
        0.99,
    )
    return SampleAnalysis(sizing, sig, sizes, peaks, psizes, pullup, {}, pull_src, {})


def test_enhanced_microsatellite_calling():
    """Verify stutter-chain suppression, 1-repeat het guard, plus-A filtering, short-allele rescue, and 4n polyploidy."""
    m = Marker(
        "M_Test",
        "blue",
        100.0,
        200.0,
        repeat=2,
        bins=[Bin(str(sz), float(sz), 0.5, 0.5) for sz in range(110, 180, 1)],
    )
    meth = AnalysisMethod(calling_mode="enhanced", ploidy=2, min_het_ratio=0.25)

    # 1. Cascading stutter chain (-2 bp and -4 bp) -> calls only main allele 120
    res_stut = _synthetic_sample_analysis([(116.0, 280.0, 0), (118.0, 900.0, 0), (120.0, 2000.0, 0)])
    mc_stut = call_marker(res_stut, m, meth)
    assert [a.allele for a in mc_stut.alleles] == ["120"]

    # 2. 1-repeat heterozygote guard (118 at 80% of 120, no -4 stutter) -> calls 118 and 120
    res_1rep = _synthetic_sample_analysis([(118.0, 1600.0, 0), (120.0, 2000.0, 0)])
    mc_1rep = call_marker(res_1rep, m, meth)
    assert [a.allele for a in mc_1rep.alleles] == ["118", "120"]

    # 3. Plus-A adenylation shoulder (+1 bp smaller than allele) -> calls only 150
    res_pa = _synthetic_sample_analysis([(150.0, 2200.0, 0), (151.0, 950.0, 0)])
    mc_pa = call_marker(res_pa, m, meth)
    assert [a.allele for a in mc_pa.alleles] == ["150"]

    # 4. Short-allele dominance rescue: ratio = 600/4000 = 0.15 < 0.25, but 0.15 * 50 bp = 7.5 > 4
    res_sad = _synthetic_sample_analysis([(120.0, 4000.0, 0), (170.0, 600.0, 0)])
    mc_sad = call_marker(res_sad, m, meth)
    assert [a.allele for a in mc_sad.alleles] == ["120", "170"]

    # 5. Polyploid 4n preserves up to 4 alleles cleanly
    meth_4n = AnalysisMethod(calling_mode="enhanced", ploidy=4, min_het_ratio=0.15)
    res_4n = _synthetic_sample_analysis([(112.0, 1500.0, 0), (120.0, 1800.0, 0), (128.0, 1400.0, 0), (136.0, 1100.0, 0)])
    mc_4n = call_marker(res_4n, m, meth_4n)
    assert [a.allele for a in mc_4n.alleles] == ["112", "120", "128", "136"]


def test_project_1bp_rescue():
    """Project-wide rescue distinguishes a true 1-bp microvariant heterozygote from plus-A adenylation."""
    m = Marker(
        "M_1bp",
        "blue",
        100.0,
        160.0,
        repeat=2,
        bins=[Bin(str(sz), float(sz), 0.4, 0.4) for sz in range(115, 136)],
    )
    panel = Panel("P1", "Kit1", markers=[m])
    meth = AnalysisMethod(name="M", calling_mode="enhanced", ploidy=2, plus_a_filter=True, project_1bp_rescue=True)

    # Two reference heterozygotes with negligible +1 bp shoulders
    ana1 = _synthetic_sample_analysis([(120.0, 2000.0, 0), (130.0, 1900.0, 0)])
    ana2 = _synthetic_sample_analysis([(122.0, 2100.0, 0), (132.0, 1800.0, 0)])
    # Third sample is a genuine 120/121 1-bp heterozygote (ratio 0.85)
    ana3 = _synthetic_sample_analysis([(120.0, 2000.0, 0), (121.0, 1700.0, 0)])
    for ana in (ana1, ana2, ana3):
        ana.calls[m.name] = call_marker(ana, m, meth)
    # Single-sample calling initially suppresses 121 as plus-A
    assert [a.allele for a in ana3.calls[m.name].alleles] == ["120"]

    recs = [
        (1, panel.name, meth.name, ana1, set()),
        (2, panel.name, meth.name, ana2, set()),
        (3, panel.name, meth.name, ana3, set()),
    ]
    promoted = apply_project_1bp_rescue(recs, {panel.name: panel}, {meth.name: meth})
    assert len(promoted) == 1 and promoted[0][0] == 3
    assert [a.allele for a in ana3.calls[m.name].alleles] == ["120", "121"]


def test_marker_offset_and_archive_persistence(tmp_path):
    """Per-project linear marker offset aligns drifted runs to bins and persists alongside saved Smart Filters."""
    m = Marker(
        "M_Drift",
        "blue",
        108.0,
        132.0,
        repeat=2,
        bins=[Bin(str(sz), float(sz), 0.45, 0.45) for sz in (110, 114, 118, 122, 126)],
    )
    # Peaks systematically shifted -0.75 bp (outside +-0.45 bp bins!)
    drifted = [109.25, 113.25, 117.25, 121.25, 125.25]
    a, b, n_matched = estimate_marker_offset(drifted, m)
    assert n_matched == 5
    assert abs((a + b * 117.25) - 118.0) < 0.05

    meth = AnalysisMethod(calling_mode="enhanced")
    ana = _synthetic_sample_analysis([(113.25, 2000.0, 0), (121.25, 1800.0, 0)])
    mc_raw = call_marker(ana, m, meth)
    assert "OB" in mc_raw.flags
    mc_corr = call_marker(ana, m, meth, offset=(a, b))
    assert "OB" not in mc_corr.flags
    assert [al.allele for al in mc_corr.alleles] == ["114", "122"]

    ar = Archive(str(tmp_path / "offsets.sqlite"))
    pid = ar.create_project("RunDrift")
    ar.set_marker_offset(pid, "M_Drift", a, b)
    got = ar.project_marker_offsets(pid)
    assert "M_Drift" in got and abs(got["M_Drift"][0] - a) < 1e-6
    ar.set_marker_offset(pid, "M_Drift", 0.0, 1.0)
    assert "M_Drift" not in ar.project_marker_offsets(pid)

    ar.save_archive_filters([{"name": "Beech Flagged", "cfg": {"text": "Beech", "call_filter": "flagged"}}])
    assert ar.saved_archive_filters()[0]["name"] == "Beech Flagged"


def test_control_qc_flags_and_sq_override():
    """Verify CC (Negative Control contamination), CM (Positive Control mismatch), and sq_override round-trip."""
    m = Marker(
        "M_Ctrl",
        "blue",
        100.0,
        150.0,
        repeat=2,
        control_alleles="110,116",
        bins=[Bin(str(sz), float(sz), 0.5, 0.5) for sz in (110, 114, 116, 120)],
    )
    meth = AnalysisMethod(calling_mode="enhanced", ploidy=2)

    # Clean Positive Control matches 110/116 -> no CM flag
    ana_pos_ok = _synthetic_sample_analysis([(110.0, 1800.0, 0), (116.0, 1750.0, 0)])
    mc_ok = call_marker(ana_pos_ok, m, meth, sample_type="Positive Control")
    assert "CM" not in mc_ok.flags

    # Mismatched Positive Control (110/120 instead of 110/116) -> CM flag raised
    ana_pos_bad = _synthetic_sample_analysis([(110.0, 1800.0, 0), (120.0, 1750.0, 0)])
    mc_bad = call_marker(ana_pos_bad, m, meth, sample_type="Positive Control")
    assert "CM" in mc_bad.flags and mc_bad.gq < 0.75

    # Clean Negative Control (no peaks) -> NC only, no CC
    ana_neg_ok = _synthetic_sample_analysis([])
    mc_neg_ok = call_marker(ana_neg_ok, m, meth, sample_type="Negative Control")
    assert "NC" in mc_neg_ok.flags and "CC" not in mc_neg_ok.flags

    # Contaminated Negative Control (unexpected peak at 110) -> CC flag raised
    ana_neg_bad = _synthetic_sample_analysis([(110.0, 600.0, 0)])
    mc_neg_bad = call_marker(ana_neg_bad, m, meth, sample_type="Negative Control")
    assert "CC" in mc_neg_bad.flags and mc_neg_bad.gq < 0.75

    # SizingResult sq_override JSON round-trip
    sr = SizingResult(np.array([100.0, 200.0, 300.0, 400.0]), np.array([75.0, 100.0, 150.0, 200.0]), "local_southern", 1.0, True, sq_override=True)
    sr2 = SizingResult.from_dict(sr.to_dict())
    assert sr2.sq_override is True and sr2.sq == 1.0


def test_aflp_panel_generation_and_unlimited_calling(tmp_path):
    """AFLP panel generator clusters recurring peaks and AFLP calling scores >8 bands without ploidy cap."""
    # 12 bands in dye 0 across 3 samples (plus 1 singleton artifact only in sample 0)
    shared_bp = [70.0, 82.0, 95.0, 108.0, 121.0, 134.0, 148.0, 162.0, 177.0, 191.0, 205.0, 220.0]
    a1 = _synthetic_sample_analysis([(bp + 0.05, 900.0, 0) for bp in shared_bp] + [(240.0, 500.0, 0)])
    a2 = _synthetic_sample_analysis([(bp - 0.04, 850.0, 0) for bp in shared_bp])
    a3 = _synthetic_sample_analysis([(bp + 0.02, 880.0, 0) for bp in shared_bp[:10]])

    panel = generate_aflp_panel(
        "AFLP_Test",
        [a1, a2, a3],
        dyes=["blue"],
        min_bp=50.0,
        max_bp=300.0,
        min_rfu=50.0,
        bin_half_width=0.5,
        min_samples=2,
    )
    assert len(panel.markers) == 1
    m_aflp = panel.markers[0]
    assert len(m_aflp.bins) == 12  # singleton 240.0 excluded!

    meth_aflp = AnalysisMethod(name="AFLP", calling_mode="aflp", stutter_filter=False)
    mc1 = call_marker(a1, m_aflp, meth_aflp)
    assert len(mc1.alleles) == 12  # all 12 bands scored (no 8-allele cap!)
    assert "XP" not in mc1.flags and "HB" not in mc1.flags

    # Also verify ABIF EPT telemetry & all_tags on demo FSA files
    ar = Archive(str(tmp_path / "ept_demo.sqlite"))
    info = load_demo_project(ar)
    sample0 = ar.project_samples(info["project_id"])[0]
    af = AbifFile(sample0["path"])
    ept = af.ept_telemetry()
    assert len(ept) == 4 and "Voltage (kV)" in ept and "Oven Temp (°C)" in ept
    tags = af.all_tags()
    assert any(t[0] == "EPVt" for t in tags)


def test_updater_version_comparison_asset_selection_and_offline_handling(monkeypatch):
    """Updater compares semver correctly, picks OS/arch installers safely, and degrades cleanly offline."""
    import urllib.error

    from fragmentmapper.core import updater

    assert updater.is_newer_version("v0.1.3", "0.1.2")
    assert updater.is_newer_version("0.1.10", "0.1.2")
    assert updater.is_newer_version("0.2.0", "0.1.9")
    assert updater.is_newer_version("0.1.2", "0.1.2-rc1")
    assert not updater.is_newer_version("v0.1.2", "0.1.2")
    assert not updater.is_newer_version("0.1.1", "0.1.2")

    assets = [
        updater.ReleaseAsset("FragmentMapper-0.2.0-Setup.exe", "https://example.org/setup.exe", size=90_000_000),
        updater.ReleaseAsset("FragmentMapper-0.2.0-Windows-Portable.zip", "https://example.org/win.zip", size=88_000_000),
        updater.ReleaseAsset("FragmentMapper-0.2.0-macos-arm64.dmg", "https://example.org/mac-arm64.dmg", size=70_000_000),
    ]
    assert updater.select_platform_asset(assets, platform_name="win32").name.endswith("Setup.exe")
    assert updater.select_platform_asset(assets[1:], platform_name="win32").name.endswith("Windows-Portable.zip")
    assert updater.select_platform_asset(assets, platform_name="darwin", arch="arm64").name.endswith("arm64.dmg")
    # Intel macOS must not be handed an arm64-only .dmg
    assert updater.select_platform_asset(assets, platform_name="darwin", arch="x86_64") is None

    # Mocked GitHub API response (strictly offline test)
    payload = {
        "tag_name": "v0.2.0",
        "name": "FragmentMapper v0.2.0",
        "body": "- Improved calibration",
        "html_url": "https://github.com/nnamremmizxilef/fragmentmapper/releases/tag/v0.2.0",
        "published_at": "2026-12-05T10:00:00Z",
        "assets": [
            {
                "name": "FragmentMapper-0.2.0-Setup.exe",
                "browser_download_url": "https://github.com/nnamremmizxilef/fragmentmapper/releases/download/v0.2.0/FragmentMapper-0.2.0-Setup.exe",
                "size": 91_234_567,
            }
        ],
    }
    monkeypatch.setattr(updater, "_http_get_json", lambda url, ver, timeout=10.0: payload)
    res = updater.check_for_updates("0.1.2", platform_name="win32")
    assert res.error == ""
    assert res.update_available is True
    assert res.latest is not None and res.latest.version == "0.2.0"
    assert res.recommended_asset is not None and res.recommended_asset.name.endswith("Setup.exe")

    # Mocked offline failure must return graceful error string without raising
    def _offline(*_a, **_kw):
        raise urllib.error.URLError("nodename nor servname provided")

    monkeypatch.setattr(updater, "_http_get_json", _offline)
    res_off = updater.check_for_updates("0.1.3")
    assert res_off.update_available is False
    assert "offline" in res_off.error.lower() or "reach github" in res_off.error.lower()


def test_project_folders_reordering_and_non_destructive_delete(tmp_path):
    """Nested project folders, reordering, cycle guard, and non-destructive project removal never touch disk files."""
    ar = Archive(str(tmp_path / "folders.sqlite"))
    info = load_demo_project(ar)
    pid_demo = info["project_id"]
    disk_files = [s["path"] for s in ar.project_samples(pid_demo)]
    assert len(disk_files) == 8 and all(os.path.exists(p) for p in disk_files)

    f_root = ar.create_project_folder("Field 2026")
    f_sub = ar.create_project_folder("Beech", parent_id=f_root)
    pid_a = ar.create_project("Run_A", folder_id=f_sub)
    pid_b = ar.create_project("Run_B", folder_id=f_sub)

    # Cycle guard prevents moving parent folder into its own descendant
    ar.move_project_folder(f_root, f_sub)
    row_root = ar.con.execute("SELECT parent_id FROM project_folders WHERE id=?", (f_root,)).fetchone()
    assert row_root["parent_id"] is None

    # Reorder siblings inside f_sub: Run_B before Run_A
    ar.reorder_project_items(f_sub, [("project", pid_b), ("project", pid_a)])
    sub_projs = [p["id"] for p in ar.projects() if p["folder_id"] == f_sub]
    assert sub_projs == [pid_b, pid_a]

    # Deleting folder with remove_projects=False moves contained projects up to parent folder
    ar.delete_project_folder(f_sub, remove_projects=False)
    assert all(p["folder_id"] == f_root for p in ar.projects() if p["id"] in (pid_a, pid_b))

    # Non-destructive project deletion removes DB project but leaves original .fsa files untouched on disk
    ar.delete_project(pid_demo, purge_unreferenced_samples=False)
    assert all(p["id"] != pid_demo for p in ar.projects())
    assert ar.count_samples() == 8  # archive index kept when purge=False
    assert all(os.path.exists(p) for p in disk_files)

    # Deleting folder with remove_projects=True removes subtree projects from viewer only
    removed = ar.delete_project_folder(f_root, remove_projects=True, purge_unreferenced_samples=True)
    assert set(removed) == {pid_a, pid_b}
    assert ar.projects() == [] and ar.project_folders() == []
    assert all(os.path.exists(p) for p in disk_files)
