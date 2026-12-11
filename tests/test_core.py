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
from fragmentmapper.core.tables import (
    build_binary_aflp_rows,
    build_long_genotype_rows,
    build_wide_genotype_rows,
    format_tabular_text,
    read_genotype_table,
    write_genotype_table,
    write_tabular_file,
)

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
    assert "Multi-Allelic Microsatellite (up to 4 alleles)" in methods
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


@pytest.mark.parametrize(
    "sample_id,compression",
    [
        ("Synth_EndComp_B02", 0.68),
        ("Synth_EndComp_C01", 0.76),
    ],
)
def test_end_compressed_fsa_ladder_matching(tmp_path, sample_id, compression):
    """Self-contained regression for severe 490/500 nt end-compression on both 500 and 500(-250) standards."""
    from fragmentmapper.core.mockdata import write_abif_fsa

    sizes = np.array(STD500, dtype=float)
    # Realistic smooth capillary migration with severe compression between 490 and 500 nt
    scans = 1850.0 + 12.1 * sizes - 0.0005 * (sizes ** 2)
    # Apply end-compression specifically on the 490 -> 500 nt terminal interval
    scans[-1] = scans[-2] + (scans[-1] - scans[-2]) * compression
    scans = np.round(scans)

    n_scans = 8400
    grid = np.arange(n_scans, dtype=float)
    tr = np.zeros((5, n_scans), dtype=np.float32)
    for sc in scans:
        tr[4] += (1800.0 * np.exp(-0.5 * ((grid - sc) / 2.8) ** 2)).astype(np.float32)
    # Add realistic primer-dimer noise early in the trace
    tr[4] += (3500.0 * np.exp(-0.5 * ((grid - 420.0) / 15.0) ** 2)).astype(np.float32)

    fpath = tmp_path / f"{sample_id}.fsa"
    write_abif_fsa(str(fpath), tr, sample_id, "B02", run_name="EndCompRun")

    loaded = AbifFile(str(fpath)).traces()
    r = size_sample(loaded, 4, STD500)
    got = dict(zip(r.ladder_sizes.astype(int).tolist(), r.ladder_scans.astype(int).tolist()))
    assert abs(got[75] - int(scans[2])) <= 1
    assert abs(got[250] - int(scans[8])) <= 1
    assert abs(got[500] - int(scans[-1])) <= 1
    assert r.sq >= 0.90

    r_no250 = size_sample(loaded, 4, STD500_NO250)
    got_no250 = dict(zip(r_no250.ladder_sizes.astype(int).tolist(), r_no250.ladder_scans.astype(int).tolist()))
    assert abs(got_no250[500] - int(scans[-1])) <= 1
    assert r_no250.sq >= 0.90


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

    # 6. Regression: +1 bp adenylation shoulders + intervening stutter never chain across to swallow a distant 2nd allele
    res_chain = _synthetic_sample_analysis([
        (143.9, 8200.0, 0), (144.8, 1100.0, 0), (145.8, 15600.0, 0), (146.8, 720.0, 0), (147.7, 900.0, 0),
        (153.6, 1460.0, 0), (155.5, 3450.0, 0), (156.3, 790.0, 0), (157.5, 7600.0, 0), (158.5, 1050.0, 0), (159.5, 12700.0, 0),
    ])
    m_chain = Marker("M_Chain", "blue", 135.0, 170.0, repeat=2, bins=[Bin(str(sz), float(sz), 0.6, 0.6) for sz in range(140, 166, 2)])
    mc_chain = call_marker(res_chain, m_chain, meth)
    assert [a.allele for a in mc_chain.alleles] == ["146", "160"]


def test_local_southern_collinear_numerical_stability():
    """Verify centered Möbius Local Southern stays smooth, exact, and strictly monotonic on collinear ladder intervals."""
    # Exact 10.800 scans/bp collinear segment across (120, 150, 160, 180) as observed on real 3730xl Standard_400HD_Red runs
    sizes = np.array([50, 60, 90, 100, 120, 150, 160, 180, 190, 200, 220], dtype=float)
    scans = np.array([1394, 1492, 1794, 1901, 2106, 2430, 2538, 2754, 2863, 2972, 3198], dtype=float)
    cal = Calibrator(scans, sizes, "local_southern")
    assert all(c is not None for c in cal._curves)
    assert np.allclose(cal.size(scans), sizes, atol=1e-9)
    grid = np.arange(2106.0, 2754.0, 1.0)
    vals = cal.size(grid)
    assert np.all(np.isfinite(vals))
    assert np.all(np.diff(vals) > 0.05)  # strictly increasing, zero flat catastrophic-cancellation plateaus
    assert abs(float(cal.size([2484.0])[0]) - 155.0) < 0.02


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


def test_quick_export_formats_long_wide_binary_and_html(tmp_path):
    """Verify Long, Wide, Binary 0/1 builders and TSV/CSV/HTML tabular writers."""
    ar = Archive(str(tmp_path / "exp.sqlite"))
    info = load_demo_project(ar)
    pid = info["project_id"]
    s_rows = [dict(r) for r in ar.project_samples(pid)]
    c_rows = [{**dict(r), **json.loads(r["call_json"]), "panel": r["panel"]} for r in ar.project_calls(pid)]

    h_long, r_long = build_long_genotype_rows(c_rows, n_alleles=2)
    assert len(r_long) == 64 and "Allele 1" in h_long and "GQ" in h_long

    h_wide, r_wide = build_wide_genotype_rows(s_rows, c_rows, n_alleles=2)
    assert len(r_wide) == 8 and "Fsyl_01_1" in h_wide and "Fsyl_01_2" in h_wide

    h_bin, r_bin = build_binary_aflp_rows(s_rows, c_rows, panels_db=ar.panels())
    assert len(r_bin) == 8 and len(h_bin) > 10
    assert all(v in ("0", "1") for v in r_bin[0][5:])

    tsv_txt = format_tabular_text(h_wide, r_wide, delimiter="\t")
    assert "\t" in tsv_txt and len(tsv_txt.strip().splitlines()) == 9

    csv_p = tmp_path / "wide.csv"
    html_p = tmp_path / "binary.html"
    assert write_tabular_file(h_wide, r_wide, str(csv_p), fmt="csv") == 8
    assert write_tabular_file(h_bin, r_bin, str(html_p), fmt="html", title="AFLP Test") == 8
    assert "," in csv_p.read_text(encoding="utf-8")
    html_doc = html_p.read_text(encoding="utf-8")
    assert "<table>" in html_doc and "AFLP Test" in html_doc


def test_workspace_snapshot_source_info_relink_and_offline_copy(tmp_path):
    """Verify network-path detection, relinking moved folders, local offline copy, and workspace snapshot restore."""
    import shutil

    ar = Archive(str(tmp_path / "ws.sqlite"))
    info = load_demo_project(ar)
    pid = info["project_id"]
    orig_dir = info["demo_dir"]

    # Network vs local path heuristics
    assert Archive._is_network_path(r"\\fileserver\lab\run01\A01.fsa") is True
    assert Archive._is_network_path("/Volumes/LabNAS/plate1/A01.fsa") is True
    assert Archive._is_network_path("/mnt/ce_server/plate1/A01.fsa") is True
    assert Archive._is_network_path("/Volumes/Macintosh HD/Users/test/A01.fsa") is False
    assert Archive._is_network_path("/Users/test/data/A01.fsa") is False

    src = ar.project_source_info(pid)
    assert src["location"] == "local" and src["n_total"] == 8 and src["offline"] is False

    # Move raw traces to a new directory -> offline detected -> relink restores online without losing calls
    moved_dir = tmp_path / "relocated_traces"
    shutil.move(orig_dir, moved_dir)
    src_off = ar.project_source_info(pid)
    assert src_off["offline"] is True and src_off["n_missing"] == 8

    rel_res = ar.relink_project_folder(pid, str(moved_dir))
    assert rel_res["matched"] == 8 and rel_res["missing"] == 0
    assert ar.project_source_info(pid)["offline"] is False
    assert len(ar.project_calls(pid)) == 64

    # Copy traces locally keeps originals intact and points project to local mirror
    local_mirror = tmp_path / "offline_mirror"
    cp_res = ar.copy_project_traces_locally(pid, str(local_mirror))
    assert cp_res["copied"] == 8 and cp_res["missing"] == 0
    assert len(list(local_mirror.glob("*.fsa"))) == 8
    assert len(list(moved_dir.glob("*.fsa"))) == 8

    # Workspace snapshot restores deleted project + folders + calls + edits cleanly
    fid = ar.create_project_folder("Archive Folder")
    ar.move_project(pid, fid)
    snap_before = ar.snapshot_project_workspace(include_project_ids=[pid])
    ar.delete_project_folder(fid, remove_projects=True, purge_unreferenced_samples=False)
    assert ar.projects() == [] and ar.project_folders() == []

    ar.restore_project_workspace(snap_before, delete_missing_projects=True)
    assert len(ar.project_folders()) == 1 and ar.project_folders()[0]["name"] == "Archive Folder"
    assert len(ar.projects()) == 1 and ar.projects()[0]["id"] == pid
    assert len(ar.project_calls(pid)) == 64


def test_size_sample_noise_resilience_and_new_standards():
    """Verify _candidate_peaks ignores dense low-amplitude background noise and supports 400HD, 23-frag Red, and truncated 600."""
    rng = np.random.default_rng(7)
    n_scans = 8600
    grid = np.arange(n_scans, dtype=float)

    # 1. Standard_500(-250)_Orange buried in 55 background noise bumps + 4 saturated primer spikes
    std500 = BUILTIN_SIZE_STANDARDS["Standard_500(-250)_Orange"]
    scans = 1600.0 + (np.asarray(std500, float) - 35.0) * 6.2
    tr = np.zeros((5, n_scans), dtype=np.float32)
    for sc in scans:
        tr[4] += (4800.0 * np.exp(-0.5 * ((grid - sc) / 3.2) ** 2)).astype(np.float32)
    for sc in np.linspace(900.0, 5200.0, 55):
        if np.min(np.abs(scans - sc)) > 20.0:
            tr[4] += (float(rng.uniform(80.0, 260.0)) * np.exp(-0.5 * ((grid - sc) / 2.5) ** 2)).astype(np.float32)
    for sc in (1480.0, 1500.0, 1520.0, 1540.0):
        for c in range(5):
            tr[c] += (32000.0 * np.exp(-0.5 * ((grid - sc) / 2.5) ** 2)).astype(np.float32)
    r500 = size_sample(tr, 4, std500)
    assert r500.ok and len(r500.ladder_sizes) == len(std500) and r500.sq >= 0.90

    # 2. Standard_400HD_Red (21 fragments) and Standard_500_23frag_Red (23 fragments)
    for std_name in ("Standard_400HD_Red", "Standard_500_23frag_Red"):
        std = BUILTIN_SIZE_STANDARDS[std_name]
        tr4 = np.zeros((4, n_scans), dtype=np.float32)
        sc4 = 1200.0 + (np.asarray(std, float) - std[0]) * 12.0
        for sc in sc4:
            tr4[3] += (1800.0 * np.exp(-0.5 * ((grid - sc) / 3.0) ** 2)).astype(np.float32)
        res = size_sample(tr4, 3, std)
        assert res.ok and len(res.ladder_sizes) == len(std) and res.sq >= 0.95

    # 3. Truncated Standard_600_Orange stopping at 500 nt (30 of 36 fragments)
    std600 = BUILTIN_SIZE_STANDARDS["Standard_600_Orange"]
    tr6 = np.zeros((5, n_scans), dtype=np.float32)
    sub600 = [s for s in std600 if s <= 500]
    sc6 = 1200.0 + (np.asarray(sub600, float) - 20.0) * 11.0
    for sc in sc6:
        tr6[4] += (1500.0 * np.exp(-0.5 * ((grid - sc) / 3.0) ** 2)).astype(np.float32)
    r6 = size_sample(tr6, 4, std600)
    assert r6.ok and len(r6.ladder_sizes) == len(sub600)
    assert r6.completeness == pytest.approx(30.0 / 36.0)
    assert 0.80 <= r6.sq < 0.90


def test_abif_encrypted_v3_hid_clean_rejection(tmp_path):
    """Encrypted ABIF v3.00 .hid files (etype >= 28) never leak raw bytes in header() and raise clean ABIFError on traces()."""
    import struct
    from fragmentmapper.core.abif import ABIFError

    p = tmp_path / "encrypted_v3.hid"
    # Build minimal valid ABIF v3.00 directory with encrypted MODL (etype=30) and DATA1..4 (etype=28)
    payload = b"\xde\xad\xbe\xef\x11\x22\x33\x44"
    dir_off = 128 + len(payload)
    entries = [
        (b"MODL", 1, 30, 1, 8, 8, 128),
        (b"DATA", 1, 28, 1, 8, 8, 128),
        (b"DATA", 2, 28, 1, 8, 8, 128),
        (b"DATA", 3, 28, 1, 8, 8, 128),
        (b"DATA", 4, 28, 1, 8, 8, 128),
    ]
    buf = bytearray(b"ABIF" + struct.pack(">H", 300))
    buf += struct.pack(">4sihhiiii", b"tdir", 1, 1023, 28, len(entries), 28 * len(entries), dir_off, 0)
    buf += b"\x00" * (128 - len(buf))
    buf += payload
    for tag, num, etype, esize, nelem, dsize, doff in entries:
        buf += struct.pack(">4sihhiiii", tag, num, etype, esize, nelem, dsize, doff, 0)
    p.write_bytes(bytes(buf))

    af = AbifFile(str(p))
    hdr = af.header()
    assert af.is_encrypted() is True
    assert hdr.data_kind == "encrypted"
    assert isinstance(hdr.model, str) and hdr.model == ""
    assert all(isinstance(d, str) for d in hdr.dye_names)
    with pytest.raises(ABIFError, match="encrypted"):
        af.traces()


def test_tetranucleotide_1repeat_het_and_two_pass_offset():
    """Motif-aware stutter guard keeps 1-repeat tetranucleotide hets; 2-pass offset fits wide polymer scale shifts."""
    from fragmentmapper.core.analysis import AnalysisMethod, SampleAnalysis, call_marker, estimate_marker_offset
    from fragmentmapper.core.peaks import PeakTable
    from fragmentmapper.core.sizing import SizingResult

    mk = Marker(
        "Tetra_M5",
        "green",
        250.0,
        310.0,
        repeat=4,
        bins=[Bin("264", 264.0, 1.0, 1.0), Bin("268", 268.0, 1.0, 1.0), Bin("272", 272.0, 1.0, 1.0)],
    )
    # 1-repeat tetranucleotide heterozygote: 268 (68% of 272) has its own small 9% stutter at 264
    pt = PeakTable(
        scan=np.array([2640.0, 2680.0, 2720.0]),
        height=np.array([280.0, 3100.0, 4550.0]),
        area=np.array([800.0, 9000.0, 13000.0]),
        left=np.array([2635.0, 2675.0, 2715.0]),
        right=np.array([2645.0, 2685.0, 2725.0]),
        fwhm=np.array([6.0, 6.0, 6.0]),
        saturated=np.array([False, False, False]),
        sat_scans=np.array([0, 0, 0]),
    )
    ps = np.array([264.1, 268.1, 272.2])
    empty_pt = PeakTable(
        np.array([]), np.array([]), np.array([]), np.array([]), np.array([]), np.array([]), np.array([], bool), np.array([], int)
    )
    sizing = SizingResult(
        np.array([1000.0, 2000.0, 3500.0, 5000.0]),
        np.array([100.0, 200.0, 350.0, 500.0]),
        "local_southern",
        0.99,
        False,
        [],
    )
    ana = SampleAnalysis(
        sizing=sizing,
        signal=np.zeros((5, 10)),
        sizes=np.linspace(100, 500, 10),
        peaks=[empty_pt, pt, empty_pt, empty_pt, empty_pt],
        peak_sizes=[np.array([]), ps, np.array([]), np.array([]), np.array([])],
        pullup=[np.array([], bool), np.array([False, False, False]), np.array([], bool), np.array([], bool), np.array([], bool)],
        calls={},
        pullup_source=[np.array([], int), np.array([-1, -1, -1]), np.array([], int), np.array([], int), np.array([], int)],
        marker_offsets={},
    )
    meth = AnalysisMethod(name="TestTetra", calling_mode="enhanced", min_het_ratio=0.25, ploidy=2)
    mc = call_marker(ana, mk, meth)
    assert [a.allele for a in mc.alleles] == ["268", "272"]

    # Two-pass non-aliasing mobility offset recovers polymer linear scaling (slope ~1.055, +-2.0 bp edge shift)
    mk_wide = Marker(
        "Tetra_M2",
        "blue",
        238.0,
        306.0,
        repeat=4,
        bins=[Bin(str(x), float(x), 1.0, 1.0) for x in (248, 268, 276, 296)],
    )
    # True linear relation: y_true = -14.5 + 1.056 * x_obs -> obs = (y + 14.5) / 1.056
    obs_peaks = []
    for true_bp in (248.0, 268.0, 276.0, 296.0):
        obs_bp = (true_bp + 14.5) / 1.056
        obs_peaks.extend([obs_bp - 0.05, obs_bp, obs_bp + 0.04])
    a_est, b_est, n_est = estimate_marker_offset(obs_peaks, mk_wide)
    assert n_est == len(obs_peaks)
    assert abs(b_est - 1.056) < 0.005
    for true_bp in (248.0, 268.0, 276.0, 296.0):
        obs_bp = (true_bp + 14.5) / 1.056
        assert abs((a_est + b_est * obs_bp) - true_bp) < 0.15


def test_workspace_snapshot_restores_purged_samples_and_copy_collision_safety(tmp_path):
    """Undo after purge_unreferenced_samples=True restores samples intact; offline copy disambiguates filename collisions."""
    import shutil

    # Generate two valid distinct .fsa files using load_demo_project in a separate scratch archive
    src_ar = Archive(str(tmp_path / "src_demo.sqlite"))
    src_info = load_demo_project(src_ar)
    demo_rows = src_ar.project_samples(src_info["project_id"])

    ar = Archive(str(tmp_path / "undo_purge.sqlite"))
    p1_dir = tmp_path / "Plate1"
    p2_dir = tmp_path / "Plate2"
    p1_dir.mkdir()
    p2_dir.mkdir()
    f1 = p1_dir / "A01.fsa"
    f2 = p2_dir / "A01.fsa"
    shutil.copy2(demo_rows[0]["path"], f1)
    shutil.copy2(demo_rows[1]["path"], f2)

    pid = ar.create_project("Collision_Test")
    sid1, _ = ar.add_file(str(f1))
    sid2, _ = ar.add_file(str(f2))
    ar.add_to_project(pid, [sid1, sid2], "", "", "")
    assert len(ar.project_samples(pid)) == 2

    # Offline local copy must preserve BOTH distinct A01.fsa files instead of overwriting/aliasing Plate2 onto Plate1
    dest = tmp_path / "LocalCopy"
    res = ar.copy_project_traces_locally(pid, str(dest))
    assert res["copied"] == 2 and res["missing"] == 0
    rows_after_copy = ar.project_samples(pid)
    paths_after_copy = {r["path"] for r in rows_after_copy}
    assert len(paths_after_copy) == 2
    assert all(os.path.exists(p) for p in paths_after_copy)

    # Snapshot + delete with purge_unreferenced_samples=True + restore must bring back BOTH samples rows
    snap = ar.snapshot_project_workspace(include_project_ids=[pid])
    ar.delete_project(pid, purge_unreferenced_samples=True)
    assert ar.count_samples() == 0
    assert ar.projects() == []

    ar.restore_project_workspace(snap)
    assert ar.count_samples() == 2
    assert len(ar.project_samples(pid)) == 2


def test_read_genotype_table_csv_and_tsv_roundtrip(tmp_path):
    """Quick Export CSV and TSV genotype tables round-trip cleanly through read_genotype_table()."""
    from fragmentmapper.core.tables import build_long_genotype_rows, read_genotype_table, write_tabular_file

    sample_calls = [
        {
            "file_name": "S01.fsa",
            "sample_name": "Tree_01",
            "panel": "Beech_8Plex",
            "marker": "Fsyl_01",
            "dye": "blue",
            "alleles": [
                {"allele": "112", "size": 112.10, "height": 2100.0, "area": 6400.0},
                {"allele": "124", "size": 124.05, "height": 1850.0, "area": 5500.0},
            ],
            "gq": 0.98,
            "flags": [],
            "edited": False,
            "comment": "clean",
        }
    ]
    headers, rows = build_long_genotype_rows(sample_calls, n_alleles=2)
    csv_p = tmp_path / "long.csv"
    tsv_p = tmp_path / "long.tsv"
    write_tabular_file(headers, rows, str(csv_p), fmt="csv")
    write_tabular_file(headers, rows, str(tsv_p), fmt="tsv")
    for p in (csv_p, tsv_p):
        parsed = read_genotype_table(str(p))
        assert len(parsed) == 1
        assert parsed[0]["sample_file"] == "S01.fsa"
        assert parsed[0]["marker"] == "Fsyl_01"
        assert parsed[0]["alleles"] == ["112", "124"]


# =====================================================================
# v0.3.0 Priority 1A / 1B / 2 Data-Safety & Scientific Regression Tests
# =====================================================================


def test_abif_malformed_and_truncated_files_raise_abif_error(tmp_path):
    """Truncated, empty, wrong-magic, or out-of-bounds ABIF files cleanly raise ABIFError."""
    import struct
    from fragmentmapper.core.abif import ABIFError

    # Empty & wrong-magic files
    empty = tmp_path / "empty.fsa"
    empty.write_bytes(b"")
    with pytest.raises(ABIFError):
        AbifFile(str(empty))

    wrong = tmp_path / "wrong.fsa"
    wrong.write_bytes(b"NOTABIF" + b"\x00" * 128)
    with pytest.raises(ABIFError):
        AbifFile(str(wrong))

    short = tmp_path / "short.fsa"
    short.write_bytes(b"ABIF\x00\x65" + b"\x00" * 10)
    with pytest.raises(ABIFError):
        AbifFile(str(short))

    # Directory pointing past EOF
    oob_dir = tmp_path / "oob_dir.fsa"
    buf = bytearray(b"ABIF" + struct.pack(">H", 101))
    buf += struct.pack(">4sihhiiii", b"tdir", 1, 1023, 28, 10, 280, 99999, 0)
    buf += b"\x00" * (128 - len(buf))
    oob_dir.write_bytes(bytes(buf))
    with pytest.raises(ABIFError):
        AbifFile(str(oob_dir))

    # Negative dsize entry inside directory
    bad_ent = tmp_path / "bad_ent.fsa"
    buf2 = bytearray(b"ABIF" + struct.pack(">H", 101))
    buf2 += struct.pack(">4sihhiiii", b"tdir", 1, 1023, 28, 1, 28, 128, 0)
    buf2 += b"\x00" * (128 - len(buf2))
    buf2 += struct.pack(">4sihhiiii", b"DATA", 1, 4, 2, 10, -20, 0, 0)
    bad_ent.write_bytes(bytes(buf2))
    af = AbifFile(str(bad_ent))
    with pytest.raises(ABIFError):
        af.traces()


def test_abif_mtrx_direction_reduces_spectral_bleedthrough(tmp_path):
    """ABIF MTRX(4) stores the inverse multicomponent matrix: M @ bc suppresses spectral crosstalk."""
    import struct

    n = 400
    grid = np.arange(n, dtype=float)
    # True isolated single-channel peaks (1 per channel at distinct scans)
    true_sig = np.zeros((4, n), dtype=float)
    centers = [80.0, 160.0, 240.0, 320.0]
    for ch, c in enumerate(centers):
        true_sig[ch] = 4000.0 * np.exp(-0.5 * ((grid - c) / 3.0) ** 2)

    # Forward spectral crosstalk mixing matrix C (diagonal 1.0, positive off-diagonals)
    C = np.array(
        [
            [1.00, 0.22, 0.05, 0.01],
            [0.18, 1.00, 0.24, 0.04],
            [0.03, 0.16, 1.00, 0.20],
            [0.01, 0.04, 0.15, 1.00],
        ],
        dtype=float,
    )
    M = np.linalg.inv(C)  # ABIF MTRX(4) stores inverse multicomponent matrix (scaled x1000)
    mixed_raw = np.round(500.0 + C @ true_sig).astype(np.int16)  # +500 dark-current CCD baseline

    # Write minimal valid ABIF with DATA1..4 (raw) and MTRX(4) (int16 scaled x1000, row-major)
    payload = bytearray()
    entries = []
    for ch in range(4):
        off = 128 + len(payload)
        raw_bytes = mixed_raw[ch].astype(">i2").tobytes()
        payload += raw_bytes
        entries.append((b"DATA", ch + 1, 4, 2, n, len(raw_bytes), off))
    mtrx_off = 128 + len(payload)
    mtrx_bytes = np.round(M * 1000.0).astype(">i2").tobytes()
    payload += mtrx_bytes
    entries.append((b"MTRX", 4, 4, 2, 16, len(mtrx_bytes), mtrx_off))

    dir_off = 128 + len(payload)
    buf = bytearray(b"ABIF" + struct.pack(">H", 101))
    buf += struct.pack(">4sihhiiii", b"tdir", 1, 1023, 28, len(entries), 28 * len(entries), dir_off, 0)
    buf += b"\x00" * (128 - len(buf))
    buf += payload
    for tag, num, etype, esize, nelem, dsize, doff in entries:
        buf += struct.pack(">4sihhiiii", tag, num, etype, esize, nelem, dsize, doff, 0)

    p = tmp_path / "mtrx_test.fsa"
    p.write_bytes(bytes(buf))
    deconv = AbifFile(str(p)).traces()
    assert deconv.shape == (4, n)

    # Off-channel bleed-through at each true peak center must drop near 0 after M @ bc
    raw_no_base = mixed_raw.astype(float) - 500.0
    raw_bleed = []
    deconv_bleed = []
    for ch, c in enumerate(centers):
        ci = int(c)
        others = [k for k in range(4) if k != ch]
        raw_bleed.append(float(np.max(np.abs(raw_no_base[others, ci])) / raw_no_base[ch, ci]))
        deconv_bleed.append(float(np.max(np.abs(deconv[others, ci])) / deconv[ch, ci]))
    assert np.median(raw_bleed) > 0.18
    assert np.median(deconv_bleed) < 0.02


def test_trace_cache_invalidates_on_file_modification(tmp_path):
    """TraceCache keys by (abspath, mtime_ns, size) so overwritten .fsa files never serve stale traces."""
    import shutil
    from fragmentmapper.core.archive import TraceCache

    ar = Archive(str(tmp_path / "tc.sqlite"))
    info = load_demo_project(ar)
    rows = ar.project_samples(info["project_id"])

    target = tmp_path / "live_sample.fsa"
    shutil.copy2(rows[0]["path"], target)
    cache = TraceCache(capacity=8)
    tr1, _ = cache.get(str(target))

    # Overwrite target with a different sample (guaranteed different content/size or mtime)
    shutil.copy2(rows[1]["path"], target)
    st = os.stat(target)
    os.utime(target, ns=(st.st_atime_ns, st.st_mtime_ns + 5_000_000_000))
    tr2, _ = cache.get(str(target))
    assert not np.allclose(tr1, tr2)


def test_unknown_dye_raises_value_error(tmp_path):
    """Unknown or out-of-range dye colours fail loudly with ValueError instead of silent channel fallback."""
    from fragmentmapper.core.project import std_channel

    with pytest.raises(ValueError, match="Unknown dye"):
        Marker("BadM", "magenta", 100.0, 200.0)

    with pytest.raises(ValueError, match="Unknown dye"):
        std_channel("magenta", 5)

    with pytest.raises(ValueError, match="only has 4"):
        std_channel("orange", 4)

    ar = Archive(str(tmp_path / "dye.sqlite"))
    with pytest.raises(ValueError, match="Unknown dye"):
        ar.save_size_standard("BadStd", [100.0, 200.0], dye="magenta")


def test_sq_endpoint_penalty_monotonicity_and_calibrated_span():
    """SQ penalizes missing ladder endpoints, rejects non-monotonic fits, and flags extrapolated markers."""
    from fragmentmapper.core.sizing import resize_manual

    # 1. Truncated 10/16 Standard_500_Orange must score < 0.75 (not 1.00!)
    std500 = BUILTIN_SIZE_STANDARDS["Standard_500_Orange"]
    sub10 = std500[:10]
    sc10 = [1200.0 + (s - 35.0) * 10.0 for s in sub10]
    r_trunc = resize_manual(sc10, sub10, std500, "local_southern")
    assert r_trunc.completeness == pytest.approx(10.0 / len(std500))
    assert r_trunc.sq < 0.75

    # 2. Non-monotonic manual assignment must set monotonic=False, sq=0.0, ok=False
    r_nonmono = resize_manual([1000.0, 2000.0, 3000.0, 4000.0], [100.0, 300.0, 200.0, 400.0], std500, "local_southern")
    assert r_nonmono.monotonic is False
    assert r_nonmono.sq == 0.0
    assert r_nonmono.ok is False

    # 3. Marker outside calibrated [cal_min_bp, cal_max_bp] raises SQ flag
    m_extrap = Marker("ExtrapM", "blue", 450.0, 560.0, repeat=2, bins=[Bin("520", 520.0, 0.5, 0.5)])
    meth = AnalysisMethod(calling_mode="enhanced", ploidy=2)
    pt = PeakTable(
        scan=np.array([5200.0]),
        height=np.array([1500.0]),
        area=np.array([4500.0]),
        left=np.array([5195.0]),
        right=np.array([5205.0]),
        fwhm=np.array([5.0]),
        saturated=np.array([False]),
        sat_scans=np.array([0]),
    )
    empty_pt = PeakTable(
        np.array([]), np.array([]), np.array([]), np.array([]), np.array([]), np.array([]), np.array([], bool), np.array([], int)
    )
    sr_span = SizingResult(
        np.array([1000.0, 2000.0, 3000.0, 4000.0]),
        np.array([75.0, 150.0, 300.0, 480.0]),
        "local_southern",
        0.95,
        False,
        [],
    )
    ana = SampleAnalysis(
        sizing=sr_span,
        signal=np.zeros((5, 10)),
        sizes=np.linspace(75.0, 480.0, 10),
        peaks=[pt, empty_pt, empty_pt, empty_pt, empty_pt],
        peak_sizes=[np.array([520.0]), np.array([]), np.array([]), np.array([]), np.array([])],
        pullup=[np.array([False]), np.array([], bool), np.array([], bool), np.array([], bool), np.array([], bool)],
        calls={},
        pullup_source=[np.array([-1]), np.array([], int), np.array([], int), np.array([], int), np.array([], int)],
    )
    mc = call_marker(ana, m_extrap, meth)
    assert "SQ" in mc.flags


def test_polyploid_single_peak_never_duplicated(tmp_path):
    """Single peak is duplicated to A/A ONLY for diploid (ploidy==2), never for ploidy > 2."""
    from fragmentmapper.core.analysis import AlleleCall, MarkerCall

    mc = MarkerCall("M_Poly", "blue", [AlleleCall("120", 120.0, 1800.0, 5000.0, 1200.0)], 1.0, [])
    assert mc.allele_names(ploidy=2) == ["120", "120"]
    assert mc.allele_names(ploidy=1) == ["120"]
    assert mc.allele_names(ploidy=4) == ["120"]

    row_dict = {
        "sample_id": 1,
        "file_name": "P1.fsa",
        "sample_name": "Poly1",
        "panel": "PolyPanel",
        "marker": "M_Poly",
        "dye": "blue",
        "alleles": [{"allele": "120", "size": 120.0, "height": 1800.0, "area": 5000.0}],
        "gq": 1.0,
        "flags": [],
        "edited": False,
        "comment": "",
    }
    _, r_long4 = build_long_genotype_rows([row_dict], n_alleles=4, missing="")
    assert r_long4[0][5:9] == ["120", "", "", ""]
    _, r_long2 = build_long_genotype_rows([row_dict], n_alleles=2, missing="")
    assert r_long2[0][5:7] == ["120", "120"]

    s_rows = [{"sample_id": 1, "file_name": "P1.fsa", "sample_name": "Poly1", "panel": "PolyPanel", "status": "pass", "sq": 0.99}]
    _, r_wide4 = build_wide_genotype_rows(s_rows, [row_dict], n_alleles=4, missing="")
    assert r_wide4[0][5:9] == ["120", "", "", ""]
    _, r_wide2 = build_wide_genotype_rows(s_rows, [row_dict], n_alleles=2, missing="")
    assert r_wide2[0][5:7] == ["120", "120"]


def test_aflp_binary_missing_data_vs_true_absence():
    """Binary 0/1 AFLP export outputs NA for unanalysed/SQ-failed/out-of-panel rows and 0 only for valid absences."""
    p_a = Panel("PanelA", "Kit", markers=[Marker("AFLP_B", "blue", 50, 200, bins=[Bin("100", 100.0), Bin("120", 120.0)])])
    p_b = Panel("PanelB", "Kit", markers=[Marker("OtherM", "green", 50, 200, bins=[Bin("150", 150.0)])])
    panels = {"PanelA": p_a, "PanelB": p_b}
    samples = [
        {"sample_id": 1, "file_name": "S1.fsa", "sample_name": "PassPresent", "panel": "PanelA", "status": "pass", "sq": 0.98},
        {"sample_id": 2, "file_name": "S2.fsa", "sample_name": "PassNC", "panel": "PanelA", "status": "pass", "sq": 0.96},
        {"sample_id": 3, "file_name": "S3.fsa", "sample_name": "Unanalysed", "panel": "PanelA", "status": "new", "sq": None},
        {"sample_id": 4, "file_name": "S4.fsa", "sample_name": "FailedSQ", "panel": "PanelA", "status": "low", "sq": 0.15},
        {"sample_id": 5, "file_name": "S5.fsa", "sample_name": "OtherPanel", "panel": "PanelB", "status": "pass", "sq": 0.97},
    ]
    calls = [
        {"sample_id": 1, "marker": "AFLP_B", "alleles": [{"allele": "100"}], "flags": []},
        {"sample_id": 2, "marker": "AFLP_B", "alleles": [], "flags": ["NC"]},
        {"sample_id": 4, "marker": "AFLP_B", "alleles": [], "flags": ["SQ", "NC"]},
        {"sample_id": 5, "marker": "OtherM", "alleles": [{"allele": "150"}], "flags": []},
    ]
    head, rows = build_binary_aflp_rows(samples, calls, panels_db=panels, missing="NA")
    # Columns after metadata: AFLP_B_100, AFLP_B_120, OtherM_150
    assert head[5:] == ["AFLP_B_100", "AFLP_B_120", "OtherM_150"]
    assert rows[0][5:] == ["1", "0", "NA"]   # S1: 100 present, 120 absent, OtherM not in PanelA
    assert rows[1][5:] == ["0", "0", "NA"]   # S2: valid pass NC -> true absences 0/0
    assert rows[2][5:] == ["NA", "NA", "NA"] # S3: unanalysed -> NA
    assert rows[3][5:] == ["NA", "NA", "NA"] # S4: SQ failed -> NA
    assert rows[4][5:] == ["NA", "NA", "1"]  # S5: PanelB -> PanelA markers NA, OtherM_150 = 1


def test_relink_rejects_sha1_checksum_mismatch(tmp_path):
    """relink_project_folder verifies SHA-1 even for unique filename matches and rejects swapped files."""
    import shutil

    ar = Archive(str(tmp_path / "relink_sha.sqlite"))
    info = load_demo_project(ar)
    pid = info["project_id"]
    orig_rows = ar.project_samples(pid)
    orig_dir = info["demo_dir"]

    bad_dir = tmp_path / "swapped_traces"
    bad_dir.mkdir()
    # Place sample 1's bytes under sample 0's filename!
    shutil.copy2(orig_rows[1]["path"], bad_dir / orig_rows[0]["file_name"])
    # Move original folder away so sample 0 is missing
    shutil.move(orig_dir, tmp_path / "archived_away")

    res = ar.relink_project_folder(pid, str(bad_dir))
    assert res["matched"] == 0
    assert res["checksum_mismatch"] == 1
    assert res["missing"] == 7


def test_stale_manual_edits_and_config_hash(tmp_path):
    """Manual edits get STALE flag when sample configuration changes and clear STALE upon re-confirmation."""
    ar = Archive(str(tmp_path / "stale.sqlite"))
    info = load_demo_project(ar)
    pid = info["project_id"]
    sid = ar.project_samples(pid)[0]["sample_id"]

    # Manual edit on Fsyl_01
    c = ar.get_call(pid, sid, "Fsyl_01")
    c.alleles = c.alleles[:1]
    c.alleles[0].allele = "112"
    ar.edit_call(pid, sid, DEMO_PANEL_NAME, c, "manual rename")
    assert "STALE" not in ar.get_call(pid, sid, "Fsyl_01").flags

    # Switch sample method -> re-analyse -> manual edit preserved with STALE flag
    ar.update_project_sample(pid, sid, method="Microsatellite (Rolling-Minimum Baseline)")
    ProjectAnalyser(ar).analyse_project(pid)
    c_after = ar.get_call(pid, sid, "Fsyl_01")
    assert c_after.edited is True
    assert c_after.allele_names() == ["112", "112"]
    assert "STALE" in c_after.flags
    assert ar.count_stale_calls(pid, [sid]) == 1

    # Re-confirming/editing clears STALE
    ar.edit_call(pid, sid, DEMO_PANEL_NAME, c_after, "re-confirm")
    assert "STALE" not in ar.get_call(pid, sid, "Fsyl_01").flags
    assert ar.count_stale_calls(pid, [sid]) == 0


def test_cli_analyse_runs_project_1bp_rescue(tmp_path):
    """CLI analyse executes project-wide 1-bp rescue identically to GUI ProjectAnalyser (and honors --no-1bp-rescue)."""
    from fragmentmapper.core.mockdata import write_abif_fsa

    m = Marker(
        "M_1bp",
        "blue",
        105.0,
        145.0,
        repeat=2,
        stutter_ratio=0.35,
        bins=[Bin(str(x), float(x), 0.4, 0.4) for x in range(116, 136)],
    )
    panel = Panel("P1bp", "Kit1bp", markers=[m])
    p_file = tmp_path / "p.txt"
    b_file = tmp_path / "b.txt"
    write_panels([panel], str(p_file))
    write_bins([panel], str(b_file))

    std = BUILTIN_SIZE_STANDARDS["Standard_500(-250)_Orange"]
    n_scans = 8000
    grid = np.arange(n_scans, dtype=float)
    bp_to_scan = lambda bp: 1400.0 + (bp - 35.0) * 11.0

    # Two clean reference heterozygotes without +1 bp shoulders + one genuine 120/121 1-bp heterozygote (ratio 0.85)
    fsa_paths = []
    specs = [
        ("S1.fsa", [(120.0, 2200.0), (130.0, 2000.0)]),
        ("S2.fsa", [(122.0, 2300.0), (132.0, 1950.0)]),
        ("S3.fsa", [(120.0, 2200.0), (121.0, 1870.0)]),
        ("S4.fsa", [(124.0, 2500.0)]),
    ]
    for fn, pks in specs:
        tr = np.zeros((5, n_scans), dtype=np.float32)
        for s in std:
            tr[4] += (2200.0 * np.exp(-0.5 * ((grid - bp_to_scan(s)) / 2.6) ** 2)).astype(np.float32)
        for bp, h in pks:
            tr[0] += (h * np.exp(-0.5 * ((grid - bp_to_scan(bp)) / 2.0) ** 2)).astype(np.float32)
        fp = tmp_path / fn
        write_abif_fsa(str(fp), tr, fn[:-4], "A01", run_name="Run1")
        fsa_paths.append(str(fp))

    out_rescue = tmp_path / "with_rescue.txt"
    cli_main(
        [
            "analyse",
            "--panels", str(p_file),
            "--bins", str(b_file),
            "--panel", "P1bp",
            "--std", "Standard_500(-250)_Orange",
            "-o", str(out_rescue),
            *fsa_paths,
        ]
    )
    rows_r = {r["sample_file"]: r["alleles"] for r in read_genotype_table(str(out_rescue))}
    assert rows_r["S3.fsa"] == ["120", "121"]
    assert rows_r["S4.fsa"] == ["124", "124"]

    out_no_rescue = tmp_path / "no_rescue.txt"
    cli_main(
        [
            "analyse",
            "--panels", str(p_file),
            "--bins", str(b_file),
            "--panel", "P1bp",
            "--std", "Standard_500(-250)_Orange",
            "--no-1bp-rescue",
            "-o", str(out_no_rescue),
            *fsa_paths,
        ]
    )
    rows_nr = {r["sample_file"]: r["alleles"] for r in read_genotype_table(str(out_no_rescue))}
    assert rows_nr["S3.fsa"] == ["120", "120"]


def test_updater_sha256_manifest_and_download_verification(tmp_path, monkeypatch):
    """Updater parses SHA256SUMS.txt, verifies downloaded bytes, and rejects tampered downloads."""
    import hashlib
    import io
    from fragmentmapper.core import updater

    payload = b"FragmentMapper installer test payload v0.3.0"
    good_sha = hashlib.sha256(payload).hexdigest()
    bad_sha = "0" * 64

    manifest_txt = f"{good_sha}  FragmentMapper-0.3.0-Setup.exe\n{bad_sha} *OtherFile.dmg\n"
    parsed = updater.parse_sha256_manifest(manifest_txt)
    assert parsed["FragmentMapper-0.3.0-Setup.exe"] == good_sha
    assert parsed["OtherFile.dmg"] == bad_sha

    asset = updater.ReleaseAsset("FragmentMapper-0.3.0-Setup.exe", "https://example.org/setup.exe", size=len(payload))
    chk_asset = updater.ReleaseAsset("SHA256SUMS.txt", "https://example.org/SHA256SUMS.txt", size=len(manifest_txt))
    assert updater.find_checksum_asset([asset, chk_asset], asset.name) is chk_asset

    class _FakeResp(io.BytesIO):
        def __init__(self, data: bytes):
            super().__init__(data)
            self.headers = {"Content-Length": str(len(data))}

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

    def _fake_urlopen(req, timeout=30.0, context=None):
        if req.full_url.endswith("SHA256SUMS.txt"):
            return _FakeResp(manifest_txt.encode("utf-8"))
        return _FakeResp(payload)

    monkeypatch.setattr(updater.urllib.request, "urlopen", _fake_urlopen)

    out_ok = updater.download_asset(asset, dest_dir=tmp_path, release_assets=[asset, chk_asset])
    assert out_ok.exists() and out_ok.read_bytes() == payload
    assert updater.verify_file_sha256(out_ok, good_sha) is True

    # Tampered checksum must raise ChecksumMismatchError and leave no .part file
    with pytest.raises(updater.ChecksumMismatchError):
        updater.download_asset(asset, dest_dir=tmp_path / "bad", expected_sha256=bad_sha)
    assert not list((tmp_path / "bad").glob("*.part"))
    assert not (tmp_path / "bad" / asset.name).exists()

    # Missing SHA256SUMS.txt must also refuse automatic install by default (require_checksum=True)
    with pytest.raises(updater.ChecksumMismatchError):
        updater.download_asset(asset, dest_dir=tmp_path / "nochk", release_assets=[asset])
    assert not (tmp_path / "nochk" / asset.name).exists()


def test_benchmark_diploid_match_offbin_not_duplicated():
    """Off-bin calls ('120/?') must NEVER be collapsed into homozygote '120/120'."""
    from benchmarks.run_validation import _diploid_match, _wilson_ci

    # Critical regression: ['120', '?'] vs ('120', '120') must be discordant (exact=False, hits=1, has_offbin=True)
    exact, hits, n_called, has_ob = _diploid_match(["120", "?"], ("120", "120"))
    assert exact is False
    assert hits == 1
    assert n_called == 2
    assert has_ob is True

    # ['120', '?'] vs ('120', '124') -> exact=False, hits=1, has_offbin=True
    assert _diploid_match(["120", "?"], ("120", "124")) == (False, 1, 2, True)
    # ['?'] alone -> exact=False, hits=0, n_called=1, has_offbin=True
    assert _diploid_match(["?"], ("120", "120")) == (False, 0, 1, True)
    # Clean single peak ['120'] vs homozygote ('120', '120') -> exact=True, hits=2
    assert _diploid_match(["120"], ("120", "120")) == (True, 2, 1, False)
    # Clean heterozygote ['124', '120'] vs ('120', '124') -> exact=True, hits=2
    assert _diploid_match(["124", "120"], ("120", "124")) == (True, 2, 2, False)
    # Empty call -> exact=False, hits=0, n_called=0, has_offbin=False
    assert _diploid_match([], ("120", "124")) == (False, 0, 0, False)

    # Wilson 95% CI sanity
    lo, hi = _wilson_ci(90, 100)
    assert 82.0 < lo < 90.0 < hi < 95.5


def test_v040_mtrx_forward_inverse_and_singular_handling(tmp_path):
    """AbifFile.traces() handles standard inverse MTRX(4), auto-inverts forward MTRX(4), and guards singular matrices."""
    import struct

    n = 400
    x = np.arange(n, dtype=float)
    pure = np.zeros((4, n), dtype=np.float64)
    pure[0] = 2000.0 * np.exp(-0.5 * ((x - 150.0) / 3.0) ** 2)
    pure[1] = 1800.0 * np.exp(-0.5 * ((x - 250.0) / 3.0) ** 2)
    pure[2] = 1600.0 * np.exp(-0.5 * ((x - 300.0) / 3.0) ** 2)
    pure[3] = 1500.0 * np.exp(-0.5 * ((x - 350.0) / 3.0) ** 2)

    S_fwd = np.array(
        [
            [1.00, 0.25, 0.00, 0.00],
            [0.20, 1.00, 0.15, 0.00],
            [0.00, 0.15, 1.00, 0.10],
            [0.00, 0.00, 0.10, 1.00],
        ],
        dtype=np.float64,
    )
    S_inv = np.linalg.inv(S_fwd)
    mixed = np.round((S_fwd @ pure) + 300.0).astype(np.int16)  # positive dark-current baseline

    def _write_with_mtrx(fp, M_mat):
        payload = bytearray()
        entries = []
        base_off = 128
        for ch_i in range(4):
            b = mixed[ch_i].astype(">i2").tobytes()
            entries.append((b"DATA", ch_i + 1, 4, 2, n, len(b), base_off + len(payload)))
            payload.extend(b)
        mb = np.round(M_mat.ravel() * 1000.0).astype(">i2").tobytes()
        entries.append((b"MTRX", 4, 4, 2, 16, len(mb), base_off + len(payload)))
        payload.extend(mb)
        dir_off = base_off + len(payload)
        hdr = bytearray(b"ABIF" + struct.pack(">H", 101))
        hdr += struct.pack(">4sihhiiii", b"tdir", 1, 1023, 28, len(entries), 28 * len(entries), dir_off, 0)
        hdr += b"\x00" * (128 - len(hdr))
        dir_bytes = bytearray()
        for nm, num, et, es, ne, ds, off in entries:
            dir_bytes += struct.pack(">4sihhiiii", nm, num, et, es, ne, ds, off, 0)
        fp.write_bytes(bytes(hdr) + bytes(payload) + bytes(dir_bytes))

    # 1. Standard inverse MTRX(4) reduces bleed-through into ch1 at scan 150
    f_inv = tmp_path / "inv.fsa"
    _write_with_mtrx(f_inv, S_inv)
    tr_inv = AbifFile(str(f_inv)).traces()
    assert tr_inv[0, 150] > 1500.0
    assert tr_inv[1, 150] < 80.0

    # 2. Forward MTRX(4) (positive off-diagonals) is detected and inverted cleanly
    f_fwd = tmp_path / "fwd.fsa"
    _write_with_mtrx(f_fwd, S_fwd)
    tr_fwd = AbifFile(str(f_fwd)).traces()
    assert tr_fwd[0, 150] > 1500.0
    assert tr_fwd[1, 150] < 80.0

    # 3. Singular matrix falls back safely without NaN/Inf
    f_sing = tmp_path / "sing.fsa"
    _write_with_mtrx(f_sing, np.ones((4, 4), dtype=np.float64))
    tr_sing = AbifFile(str(f_sing)).traces()
    assert np.all(np.isfinite(tr_sing))


def test_v040_aflp_low_status_and_per_bin_panel_check():
    """AFLP binary export emits NA for status='low' AND for bins absent from a sample's assigned panel."""
    from fragmentmapper.core.panels import Bin, Marker, Panel
    from fragmentmapper.core.tables import build_binary_aflp_rows

    p1 = Panel("P1", "Kit", markers=[Marker("M1", "blue", 80, 200, 1, bins=[Bin("100", 100.0, 0.6, 0.6), Bin("120", 120.0, 0.6, 0.6)])])
    p2 = Panel("P2", "Kit", markers=[Marker("M1", "blue", 80, 200, 1, bins=[Bin("100", 100.0, 0.6, 0.6), Bin("140", 140.0, 0.6, 0.6)])])
    panels_db = {"P1": p1, "P2": p2}

    samples = [
        {"sample_id": 1, "file_name": "s1.fsa", "sample_name": "S1", "panel": "P1", "status": "pass", "sq": 0.99, "reviewed": 1},
        {"sample_id": 2, "file_name": "s2.fsa", "sample_name": "S2", "panel": "P2", "status": "pass", "sq": 0.99, "reviewed": 1},
        {"sample_id": 3, "file_name": "s3.fsa", "sample_name": "S3", "panel": "P1", "status": "low", "sq": 0.42, "reviewed": 0},
    ]
    calls = [
        {"sample_id": 1, "marker": "M1", "alleles": [{"allele": "100"}], "flags": []},
        {"sample_id": 2, "marker": "M1", "alleles": [{"allele": "140"}], "flags": []},
        {"sample_id": 3, "marker": "M1", "alleles": [{"allele": "100"}], "flags": []},
    ]
    head, rows = build_binary_aflp_rows(samples, calls, panels_db=panels_db, missing="NA")
    # Columns: M1_100, M1_120, M1_140
    idx100, idx120, idx140 = head.index("M1_100"), head.index("M1_120"), head.index("M1_140")
    # S1 (P1 has 100 & 120, NOT 140) -> 1, 0, NA
    assert (rows[0][idx100], rows[0][idx120], rows[0][idx140]) == ("1", "0", "NA")
    # S2 (P2 has 100 & 140, NOT 120) -> 0, NA, 1
    assert (rows[1][idx100], rows[1][idx120], rows[1][idx140]) == ("0", "NA", "1")
    # S3 (status='low') -> all NA, NEVER false '0'!
    assert (rows[2][idx100], rows[2][idx120], rows[2][idx140]) == ("NA", "NA", "NA")


def test_v040_biological_ploidy_decoupled_from_export_columns():
    """Single-peak homozygote duplication follows biological ploidy, not the selected export column count."""
    from fragmentmapper.core.tables import build_long_genotype_rows, build_wide_genotype_rows

    samples = [
        {"sample_id": 1, "file_name": "hap.fsa", "sample_name": "Hap", "panel": "P", "status": "pass", "sq": 0.99, "reviewed": 1},
        {"sample_id": 2, "file_name": "dip.fsa", "sample_name": "Dip", "panel": "P", "status": "pass", "sq": 0.99, "reviewed": 1},
    ]
    calls = [
        {
            "sample_id": 1, "file_name": "hap.fsa", "sample_name": "Hap", "panel": "P",
            "marker": "M1", "dye": "blue", "ploidy": 1, "gq": 1.0, "flags": [],
            "alleles": [{"allele": "150", "size": 150.0, "height": 900.0, "area": 4000.0}],
        },
        {
            "sample_id": 2, "file_name": "dip.fsa", "sample_name": "Dip", "panel": "P",
            "marker": "M1", "dye": "blue", "ploidy": 2, "gq": 1.0, "flags": [],
            "alleles": [{"allele": "160", "size": 160.0, "height": 900.0, "area": 4000.0}],
        },
    ]
    # Haploid exported in 2-column table must NOT be duplicated!
    _, long2 = build_long_genotype_rows(calls, n_alleles=2, missing="")
    assert long2[0][5:7] == ["150", ""]
    assert long2[1][5:7] == ["160", "160"]

    # Diploid homozygote exported in 4-column table MUST still preserve diploid A/A duplication!
    _, long4 = build_long_genotype_rows(calls, n_alleles=4, missing="")
    assert long4[0][5:9] == ["150", "", "", ""]
    assert long4[1][5:9] == ["160", "160", "", ""]

    _, wide4 = build_wide_genotype_rows(samples, calls, n_alleles=4, missing="")
    assert wide4[0][5:9] == ["150", "", "", ""]
    assert wide4[1][5:9] == ["160", "160", "", ""]


def test_v040_config_hash_provenance_and_export_readiness(tmp_path):
    """sample_config_hash captures sample_type, software version, and manual sizing; exports filter STALE & unreviewed."""
    from fragmentmapper.core.tables import build_long_genotype_rows, build_wide_genotype_rows

    ar = Archive(str(tmp_path / "prov.sqlite"))
    info = load_demo_project(ar)
    pid = info["project_id"]
    rows = ar.project_samples(pid)
    sid0 = int(rows[0]["sample_id"])

    h_base = ar.sample_config_hash(pid, DEMO_PANEL_NAME, "Standard_500(-250)_Orange", "Microsatellite Default", sample_type="Sample")
    h_ctrl = ar.sample_config_hash(pid, DEMO_PANEL_NAME, "Standard_500(-250)_Orange", "Microsatellite Default", sample_type="Positive Control")
    assert h_base != h_ctrl

    man_sz1 = json.dumps({"manual": True, "method": "local_southern", "ladder_scans": [100, 200, 300, 400], "ladder_sizes": [50, 100, 150, 200]})
    man_sz2 = json.dumps({"manual": True, "method": "local_southern", "ladder_scans": [100, 205, 300, 400], "ladder_sizes": [50, 100, 150, 200]})
    h_m1 = ar.sample_config_hash(pid, DEMO_PANEL_NAME, "Standard_500(-250)_Orange", "Microsatellite Default", sizing_json=man_sz1)
    h_m2 = ar.sample_config_hash(pid, DEMO_PANEL_NAME, "Standard_500(-250)_Orange", "Microsatellite Default", sizing_json=man_sz2)
    assert h_base != h_m1 and h_m1 != h_m2

    # Export readiness filtering (exclude_stale & reviewed_only)
    s_list = [
        {"sample_id": 1, "file_name": "a.fsa", "sample_name": "A", "panel": "P", "status": "pass", "sq": 0.99, "reviewed": 1},
        {"sample_id": 2, "file_name": "b.fsa", "sample_name": "B", "panel": "P", "status": "pass", "sq": 0.99, "reviewed": 0},
    ]
    c_list = [
        {"sample_id": 1, "file_name": "a.fsa", "sample_name": "A", "panel": "P", "marker": "M1", "dye": "blue", "ploidy": 2, "gq": 1.0, "flags": [], "alleles": [{"allele": "110", "size": 110.0, "height": 500.0, "area": 1000.0}]},
        {"sample_id": 1, "file_name": "a.fsa", "sample_name": "A", "panel": "P", "marker": "M2", "dye": "blue", "ploidy": 2, "gq": 0.5, "flags": ["STALE"], "alleles": [{"allele": "120", "size": 120.0, "height": 500.0, "area": 1000.0}]},
        {"sample_id": 2, "file_name": "b.fsa", "sample_name": "B", "panel": "P", "marker": "M1", "dye": "blue", "ploidy": 2, "gq": 1.0, "flags": [], "alleles": [{"allele": "112", "size": 112.0, "height": 500.0, "area": 1000.0}]},
    ]
    _, l_all = build_long_genotype_rows(c_list, exclude_stale=False)
    _, l_clean = build_long_genotype_rows(c_list, exclude_stale=True)
    assert len(l_all) == 3 and len(l_clean) == 2
    _, w_rev = build_wide_genotype_rows(s_list, c_list, exclude_stale=True, reviewed_only=True)
    assert len(w_rev) == 1 and w_rev[0][1] == "A"


def test_v040_benchmark_stats_utils_and_blind_annotator(tmp_path):
    """Clustered bootstrap CIs, paired individual permutation test, global folds, and blind annotator behave cleanly."""
    from benchmarks.annotate_ladders_blind import detect_unlabeled_candidates, evaluate_human_annotations
    from benchmarks.stats_utils import (
        cluster_bootstrap_ci,
        global_individual_folds,
        paired_cluster_bootstrap_diff_ci,
        paired_cluster_permutation_test,
    )

    # Global individual folds are deterministic and balanced
    ids = [f"P{i:03d}" for i in range(50)]
    f1 = global_individual_folds(ids, k=5, seed=42)
    f2 = global_individual_folds(reversed(ids), k=5, seed=42)
    assert f1 == f2
    assert set(f1.values()) == {0, 1, 2, 3, 4}
    assert all(sum(1 for v in f1.values() if v == fk) == 10 for fk in range(5))

    # Cluster bootstrap CI & paired diff CI
    cl_a = {f"I{i}": (9, 10) for i in range(30)}
    cl_b = {f"I{i}": (7, 10) for i in range(30)}
    lo, hi = cluster_bootstrap_ci(cl_a, n_boot=500, seed=42)
    assert lo == pytest.approx(90.0) and hi == pytest.approx(90.0)
    dpt, dlo, dhi = paired_cluster_bootstrap_diff_ci(cl_a, cl_b, n_boot=500, seed=42)
    assert dpt == pytest.approx(20.0) and dlo == pytest.approx(20.0) and dhi == pytest.approx(20.0)

    # Cluster-valid paired individual sign-flip permutation test
    perm_sig = paired_cluster_permutation_test(cl_a, cl_b, n_perm=2000, seed=42)
    assert perm_sig["n_clusters"] == 30 and perm_sig["clusters_a_better"] == 30
    assert perm_sig["p_value"] < 0.001
    perm_eq = paired_cluster_permutation_test(cl_a, cl_a, n_perm=500, seed=42)
    assert perm_eq["p_value"] == pytest.approx(1.0) and perm_eq["clusters_tied"] == 30

    # Blind ladder annotator: unlabeled SciPy peak detection & strict blind=True enforcement
    sig = np.zeros(1000, dtype=float)
    for center in (200, 400, 600, 800):
        sig += 500.0 * np.exp(-0.5 * ((np.arange(1000) - center) / 3.0) ** 2)
    _, cand_scans, cand_heights = detect_unlabeled_candidates(sig, min_height=30.0)
    assert len(cand_scans) == 4 and len(cand_heights) == 4
    assert all(abs(sc - exp) <= 1.0 for sc, exp in zip(cand_scans, (200, 400, 600, 800)))

    # Non-blind JSON must be rejected by evaluate_human_annotations
    bad_gt = tmp_path / "non_blind.json"
    bad_gt.write_text(json.dumps({"blind": False, "traces": []}), encoding="utf-8")
    with pytest.raises(ValueError, match="blind"):
        evaluate_human_annotations(bad_gt, data_root=tmp_path)


def test_v043_per_marker_review_status_migration_and_preservation(tmp_path):
    """Per-marker review_status ('reviewed' / 'flagged') migrates legacy DBs, logs audits,
    allows different statuses across markers of the same sample, and persists across re-analysis."""
    import sqlite3
    from fragmentmapper.core.mockdata import load_demo_project

    db_path = tmp_path / "v043_review.sqlite"
    ar = Archive(str(db_path))
    info = load_demo_project(ar)
    pid = info["project_id"]
    calls = ar.project_calls(pid)
    sid0 = int(calls[0]["sample_id"])
    same_sample = [c for c in calls if int(c["sample_id"]) == sid0]
    assert len(same_sample) >= 2
    mk_a, mk_b = str(same_sample[0]["marker"]), str(same_sample[1]["marker"])

    # Independent per-marker statuses on the same sample
    assert ar.set_call_review_status(pid, sid0, mk_a, "reviewed") == ""
    assert ar.set_call_review_status(pid, sid0, mk_b, "flagged") == ""
    with pytest.raises(ValueError):
        ar.set_call_review_status(pid, sid0, mk_a, "invalid_status")

    st = ar.project_call_review_statuses(pid, sid0)
    assert st[(sid0, mk_a)] == "reviewed"
    assert st[(sid0, mk_b)] == "flagged"

    # Audit log recorded both transitions
    edits = [e for e in ar.edits(pid) if e["action"] == "marker_review_status"]
    assert len(edits) == 2

    # Preserved across automatic re-analysis (save_calls with keep_edited=True) and manual call edits
    mc_a = ar.get_call(pid, sid0, mk_a)
    mc_b = ar.get_call(pid, sid0, mk_b)
    panel_name = str(same_sample[0]["panel"])
    ar.save_calls(pid, sid0, panel_name, {mk_a: mc_a, mk_b: mc_b}, keep_edited=True)
    st_after = ar.project_call_review_statuses(pid, sid0)
    assert st_after[(sid0, mk_a)] == "reviewed"
    assert st_after[(sid0, mk_b)] == "flagged"

    mc_b.comment = "Check split peak"
    ar.edit_call(pid, sid0, panel_name, mc_b, "comment")
    assert ar.project_call_review_statuses(pid, sid0)[(sid0, mk_b)] == "flagged"

    # Clearing resets cleanly
    assert ar.set_call_review_status(pid, sid0, mk_b, "") == "flagged"
    assert (sid0, mk_b) not in ar.project_call_review_statuses(pid, sid0)
    ar.con.close()

    # Legacy DB without review_status column migrates cleanly on Archive() open
    legacy_path = tmp_path / "legacy_calls.sqlite"
    con = sqlite3.connect(str(legacy_path))
    con.execute(
        "CREATE TABLE calls (project_id INTEGER, sample_id INTEGER, marker TEXT, panel TEXT, "
        "dye TEXT, alleles TEXT, gq REAL, flags TEXT, edited INTEGER DEFAULT 0, "
        "comment TEXT DEFAULT '', call_json TEXT, PRIMARY KEY (project_id, sample_id, marker))"
    )
    con.commit()
    con.close()
    ar_leg = Archive(str(legacy_path))
    cols = {r[1] for r in ar_leg.con.execute("PRAGMA table_info(calls)")}
    assert "review_status" in cols and "config_hash" in cols
    ar_leg.con.close()


def test_v044_bins_roundtrip_edge_cases_and_isolation(tmp_path):
    """Bins export/import handles UTF-8 umlauts/BOM, colons, German commas/semicolons,
    renamed panels, and never leaks bins across distinct named panels."""
    from fragmentmapper.core.panels import attach_bins, read_bins, read_panels, write_bins, write_panels

    # 1. Roundtrip with UTF-8 umlauts
    p_de = Panel(
        name="Bäume_Panel",
        kit="Wald_Kit",
        markers=[
            Marker(
                "Märker_Ü1",
                "blue",
                100.0,
                160.0,
                repeat=2,
                bins=[Bin("118", 118.25, 0.35, 0.35), Bin("122", 122.50, 0.40, 0.45, True)],
            )
        ],
    )
    pf = tmp_path / "Wald_Kit_Panels.txt"
    bf = tmp_path / "Wald_Kit_Bins.txt"
    write_panels([p_de], str(pf))
    write_bins([p_de], str(bf))

    loaded = read_panels(str(pf))
    assert len(loaded) == 1 and loaded[0].name == "Bäume_Panel"
    assert loaded[0].markers[0].name == "Märker_Ü1"
    n_att = attach_bins(loaded, read_bins(str(bf)))
    assert n_att == 2
    assert [(b.name, b.size, b.left, b.right, b.virtual) for b in loaded[0].markers[0].bins] == [
        ("118", 118.25, 0.35, 0.35, False),
        ("122", 122.50, 0.40, 0.45, True),
    ]

    # 2. UTF-8 BOM + trailing colons + German decimal commas & semicolons
    de_csv = tmp_path / "German_Bins.txt"
    de_csv.write_bytes(
        "\ufeffVersion;GM v 3.0\r\n"
        "BinSet Name:;MeinSet\r\n"
        "Panel Name:;Panel_B\r\n"
        "Marker Name:;SSR1\r\n"
        "140;140,25;0,30;0,35\r\n"
        "144;144,75;0,30;0,30;virtual\r\n".encode("utf-8")
    )
    parsed = read_bins(str(de_csv))
    assert parsed["__binset__"] == "MeinSet"

    # 3. Isolation: Panel_A and Panel_B both contain marker 'SSR1', file names Panel_B -> Panel_A untouched!
    p_a = Panel("Panel_A", "K", markers=[Marker("SSR1", "blue", 100, 200, bins=[Bin("100", 100.0, 0.5, 0.5)])])
    p_b = Panel("Panel_B", "K", markers=[Marker("SSR1", "blue", 100, 200)])
    n2 = attach_bins([p_a, p_b], parsed)
    assert n2 == 2
    assert [b.name for b in p_a.markers[0].bins] == ["100"]  # untouched!
    assert [(b.name, b.size, b.left, b.right, b.virtual) for b in p_b.markers[0].bins] == [
        ("140", 140.25, 0.30, 0.35, False),
        ("144", 144.75, 0.30, 0.30, True),
    ]

    # 4. Fallback when user renamed panel ('Panel_B' in file -> 'Renamed_Panel' in archive)
    p_ren = Panel("Renamed_Panel", "K", markers=[Marker("ssr1", "blue", 100, 200)])
    assert attach_bins([p_ren], parsed) == 2
    assert len(p_ren.markers[0].bins) == 2



