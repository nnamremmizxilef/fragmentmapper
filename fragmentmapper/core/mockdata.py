"""Offline synthetic ABIF (.fsa) generator and 1-click Demo Project builder.

Generates spec-compliant ABIF (.fsa) trace files on disk,
a 4-dye 8-locus microsatellite multiplex panel with allele bins, 8 realistic
samples (clean diploids, homozygotes, microvariant off-bin allele, low-signal /
heterozygote imbalance, saturation + spectral pull-up, positive & negative
controls), and historical reference calls for validation testing.
"""
from __future__ import annotations

import os
import struct
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .archive import Archive
from .panels import Bin, Marker, Panel
from .project import ProjectAnalyser
from .sizing import BUILTIN_SIZE_STANDARDS

_SHORT = 4
_LONG = 5
_DATE = 10
_TIME = 11
_PSTRING = 18

DEMO_PROJECT_NAME = "Demo_Microsatellite_Run"
DEMO_PANEL_NAME = "ForestSSR_Multiplex_v1"
DEMO_KIT_NAME = "ForestSSR_Demo_Kit"


def _pack_pstring(text: str) -> Tuple[int, int, int, bytes]:
    raw = text.encode("latin-1", errors="replace")[:254]
    payload = bytes([len(raw)]) + raw
    return _PSTRING, 1, len(payload), payload


def _pack_short_array(values: np.ndarray) -> Tuple[int, int, int, bytes]:
    arr = np.clip(np.rint(values), -32000, 32767).astype(">i2")
    payload = arr.tobytes()
    return _SHORT, 2, len(arr), payload


def _pack_long_array(values: Sequence[int]) -> Tuple[int, int, int, bytes]:
    arr = np.asarray(values, dtype=">i4")
    payload = arr.tobytes()
    return _LONG, 4, len(arr), payload


def write_abif_fsa(
    path: str,
    traces: np.ndarray,
    sample_name: str,
    well: str,
    run_name: str = "DemoRun_2026_01",
    container: str = "Plate_SSR_Demo01",
    instrument: str = "CE_Analyzer_Demo",
    run_date: Tuple[int, int, int] = (2026, 11, 28),
    run_time: Tuple[int, int, int] = (10, 15, 0),
    offscale_scans: Sequence[int] = (),
) -> str:
    """Write a valid 5-dye capillary-electrophoresis (.fsa) trace file."""
    n_dyes, n_scans = traces.shape
    raw_tags = [1, 2, 3, 4, 105, 106][:n_dyes]
    dye_labels = ["Blue", "Green", "Yellow", "Red", "Orange", "Purple"][:n_dyes]

    items: List[Tuple[bytes, int, int, int, int, bytes]] = []

    def add(tag: str, number: int, etype: int, esize: int, nelem: int, payload: bytes):
        items.append((tag.encode("latin-1"), number, etype, esize, nelem, payload))

    for ch_idx, tag_num in enumerate(raw_tags):
        add("DATA", tag_num, *_pack_short_array(traces[ch_idx]))

    add("Dye#", 1, _SHORT, 2, 1, struct.pack(">h", n_dyes))
    for i, dname in enumerate(dye_labels, start=1):
        add("DyeN", i, *_pack_pstring(dname))

    add("DySN", 1, *_pack_pstring("5Dye_Set"))
    add("StdF", 1, *_pack_pstring("Standard_500_Orange"))
    add("SpNm", 1, *_pack_pstring(sample_name))
    add("SMPL", 1, *_pack_pstring(sample_name))
    add("TUBE", 1, *_pack_pstring(well))
    add("RunN", 1, *_pack_pstring(run_name))
    add("CTNM", 1, *_pack_pstring(container))
    add("MCHN", 1, *_pack_pstring(instrument))
    add("MODL", 1, *_pack_pstring("CE_24Cap"))
    add("RUND", 1, _DATE, 4, 1, struct.pack(">hBB", *run_date))
    add("RUNT", 1, _TIME, 4, 1, struct.pack(">BBBB", run_time[0], run_time[1], run_time[2], 0))
    add("SCAN", 1, _LONG, 4, 1, struct.pack(">i", n_scans))
    add("EPVt", 1, _LONG, 4, 1, struct.pack(">i", 15000))
    add("InVt", 1, _LONG, 4, 1, struct.pack(">i", 1000))
    add("InSc", 1, _SHORT, 2, 1, struct.pack(">h", 10))
    add("Tmpr", 1, _SHORT, 2, 1, struct.pack(">h", 60))
    add("LANE", 1, _SHORT, 2, 1, struct.pack(">h", max(1, (sum(ord(c) for c in well) % 24) + 1)))
    # Synthetic EPT run telemetry (DATA5=Voltage 10V, DATA6=Current uA, DATA7=Power 0.1W, DATA8=Temp C)
    n_ept = 200
    ramp = np.minimum(1.0, np.arange(n_ept, dtype=float) / 6.0)
    ept_v = np.round(1500.0 * ramp)
    ept_c = np.round((105.0 - 4.0 * np.linspace(0.0, 1.0, n_ept)) * ramp)
    ept_p = np.round(15.0 * ramp)
    ept_t = np.full(n_ept, 60.0)
    add("DATA", 5, *_pack_short_array(ept_v))
    add("DATA", 6, *_pack_short_array(ept_c))
    add("DATA", 7, *_pack_short_array(ept_p))
    add("DATA", 8, *_pack_short_array(ept_t))
    if offscale_scans:
        add("OfSc", 1, *_pack_long_array(offscale_scans))

    # Layout: 128-byte header (magic + version + root DirEntry), then data blobs, then directory
    blobs = bytearray()
    dir_bytes = bytearray()
    data_start = 128

    for tag_b, number, etype, esize, nelem, payload in items:
        dsize = len(payload)
        if dsize <= 4:
            inline = payload.ljust(4, b"\x00")
            dir_bytes += struct.pack(">4sihhii4si", tag_b, number, etype, esize, nelem, dsize, inline, 0)
        else:
            doff = data_start + len(blobs)
            blobs += payload
            if len(blobs) % 2 == 1:
                blobs += b"\x00"
            dir_bytes += struct.pack(">4sihhiiii", tag_b, number, etype, esize, nelem, dsize, doff, 0)

    dir_offset = data_start + len(blobs)
    header = bytearray(128)
    header[0:4] = b"ABIF"
    header[4:6] = struct.pack(">H", 101)
    header[6:34] = struct.pack(
        ">4sihhiiii",
        b"tdir",
        1,
        1023,
        28,
        len(items),
        len(dir_bytes),
        dir_offset,
        0,
    )

    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    with open(path, "wb") as fh:
        fh.write(header)
        fh.write(blobs)
        fh.write(dir_bytes)
    return path


def build_demo_panel() -> Panel:
    """Create an 8-locus 4-dye microsatellite multiplex panel with allele bins."""
    specs = [
        # (name, dye, min_bp, max_bp, repeat, stutter, alleles, ctrl)
        ("Fsyl_01", "blue", 92.0, 142.0, 2, 0.12, [102, 104, 106, 108, 110, 112, 114, 116, 118, 120, 124, 128], "110,116"),
        ("Fsyl_02", "blue", 168.0, 232.0, 4, 0.08, [180, 184, 188, 192, 196, 200, 204, 208, 212, 216, 220], "188,200"),
        ("Paab_03", "green", 104.0, 162.0, 3, 0.10, [114, 117, 120, 123, 126, 129, 132, 135, 138, 141, 144], "123,132"),
        ("Paab_04", "green", 190.0, 265.0, 4, 0.08, [202, 206, 210, 214, 218, 222, 226, 230, 234, 238, 242], "214,226"),
        ("Qrob_05", "yellow", 110.0, 174.0, 2, 0.12, [122, 124, 126, 128, 130, 132, 134, 136, 138, 140, 144], "128,134"),
        ("Qrob_06", "yellow", 205.0, 285.0, 4, 0.07, [218, 222, 226, 230, 234, 238, 242, 246, 250, 254, 258], "230,242"),
        ("Pab_07", "red", 98.0, 158.0, 3, 0.09, [109, 112, 115, 118, 121, 124, 127, 130, 133, 136, 139], "118,127"),
        ("Pab_08", "red", 185.0, 260.0, 4, 0.08, [196, 200, 204, 208, 212, 216, 220, 224, 228, 232, 236], "208,216"),
    ]
    panel = Panel(name=DEMO_PANEL_NAME, kit=DEMO_KIT_NAME, binset=f"{DEMO_KIT_NAME}_Bins")
    for name, dye, lo, hi, rep, stut, alleles, ctrl in specs:
        bins = [Bin(name=str(a), size=float(a), left=0.55, right=0.55) for a in alleles]
        panel.markers.append(
            Marker(
                name=name,
                dye=dye,
                min_bp=lo,
                max_bp=hi,
                repeat=rep,
                stutter_ratio=stut,
                control_alleles=ctrl,
                allele_list=", ".join(str(a) for a in alleles),
                bins=bins,
            )
        )
    return panel


def _scan_of_bp(bp: float, offset_scans: float = 0.0) -> float:
    """Realistic smooth non-linear capillary mobility mapping (bp -> scan)."""
    # Maps 35..500 bp smoothly onto ~1850..7600 scans with realistic slight curvature
    return 1420.0 + offset_scans + 11.85 * bp + 0.0011 * (bp ** 2)


def _add_peak(trace: np.ndarray, center_scan: float, height: float, sigma: float = 3.8):
    n = len(trace)
    lo = max(0, int(center_scan - 6 * sigma))
    hi = min(n, int(center_scan + 6 * sigma) + 1)
    if lo >= hi:
        return
    x = np.arange(lo, hi, dtype=np.float64)
    trace[lo:hi] += height * np.exp(-0.5 * ((x - center_scan) / sigma) ** 2)


def _synthesise_sample_traces(
    rng: np.random.Generator,
    marker_Map: Dict[str, Marker],
    genotype_calls: Dict[str, List[Tuple[float, float]]],
    scan_shift: float = 0.0,
    pullup_peak: Optional[Tuple[int, float, float]] = None,
) -> Tuple[np.ndarray, List[int]]:
    """Synthesise a 5-channel (Blue, Green, Yellow, Red, Orange) trace array."""
    n_scans = 8400
    traces = np.zeros((5, n_scans), dtype=np.float64)
    x = np.arange(n_scans, dtype=np.float64)

    # Gentle realistic baseline drift + low detector noise + early primer-dimer hump
    for ch in range(5):
        drift = 18.0 + 4.0 * np.sin(x / 1400.0 + ch * 0.6)
        noise = rng.normal(0.0, 2.2, size=n_scans)
        primer_flash = (420.0 if ch < 4 else 260.0) * np.exp(-0.5 * ((x - (980.0 + ch * 8)) / 24.0) ** 2)
        traces[ch] = np.maximum(0.0, drift + noise + primer_flash)

    # Channel 4 (Orange): 500-nt internal size standard (with realistic -1.75 nt anomaly on 250 bp)
    for sz in BUILTIN_SIZE_STANDARDS["Standard_500_Orange"]:
        eff_sz = sz - 1.75 if sz == 250 else float(sz)
        sc = _scan_of_bp(eff_sz, scan_shift)
        h = rng.uniform(680.0, 920.0)
        _add_peak(traces[4], sc, h, sigma=3.5)

    # Marker alleles + realistic -1 repeat stutter peaks + subtle +A / tailing feel
    for mname, peaks_spec in genotype_calls.items():
        m = marker_Map[mname]
        ch = m.dye_index
        for bp_size, height in peaks_spec:
            sc = _scan_of_bp(bp_size, scan_shift)
            _add_peak(traces[ch], sc, height, sigma=3.8 + 0.002 * bp_size)
            # Realistic stutter peak 1 repeat unit shorter (~55% of marker stutter threshold)
            stut_h = height * max(0.04, 0.55 * m.stutter_ratio)
            stut_sc = _scan_of_bp(bp_size - m.repeat, scan_shift)
            _add_peak(traces[ch], stut_sc, stut_h, sigma=3.6)

    offscale: List[int] = []
    if pullup_peak is not None:
        src_ch, bp_pos, sat_height = pullup_peak
        sc = _scan_of_bp(bp_pos, scan_shift)
        _add_peak(traces[src_ch], sc, sat_height, sigma=4.4)
        # Clip apex flat to mimic CCD saturation + record OfSc off-scale scans
        apex = int(round(sc))
        for k in range(apex - 2, apex + 3):
            if 0 <= k < n_scans:
                traces[src_ch, k] = 8200.0
                offscale.append(k)
        # Bleed-through (pull-up) into adjacent dye channel (~5% height at exact same scan)
        adj_ch = (src_ch + 1) % 4
        _add_peak(traces[adj_ch], sc, 360.0, sigma=3.9)

    return traces, offscale


def load_demo_project(archive: Archive, demo_dir: Optional[str] = None) -> dict:
    """Create (or refresh) a complete offline Demo Project inside `archive`.

    Returns summary dict `{project_id, project_name, n_samples, demo_dir}`.
    """
    if demo_dir is None:
        demo_dir = os.path.join(os.path.dirname(os.path.abspath(archive.db_path)), "demo_fsa")
    os.makedirs(demo_dir, exist_ok=True)

    panel = build_demo_panel()
    archive.save_panel(panel)
    marker_map = {m.name: m for m in panel.markers}

    rng = np.random.default_rng(20261203)

    # 8 instructive samples covering every routine laboratory scoring scenario
    sample_defs = [
        (
            "Demo_A01_Beech_001.fsa",
            "Fsyl_Beech_001",
            "A01",
            "Sample",
            {
                "Fsyl_01": [(110.02, 1850), (116.04, 1720)],
                "Fsyl_02": [(188.05, 1640), (200.01, 1510)],
                "Paab_03": [(123.02, 1920), (132.00, 1790)],
                "Paab_04": [(214.04, 1480), (226.02, 1390)],
                "Qrob_05": [(128.01, 1560), (134.03, 1490)],
                "Qrob_06": [(230.00, 1350), (242.04, 1290)],
                "Pab_07": [(118.02, 1680), (127.01, 1590)],
                "Pab_08": [(208.03, 1420), (216.02, 1360)],
            },
            None,
        ),
        (
            "Demo_A02_Beech_002.fsa",
            "Fsyl_Beech_002",
            "A02",
            "Sample",
            {
                "Fsyl_01": [(112.01, 2150)],  # Homozygote
                "Fsyl_02": [(184.02, 1580), (196.03, 1490)],
                "Paab_03": [(120.00, 2050)],  # Homozygote
                "Paab_04": [(210.02, 1520), (222.01, 1440)],
                "Qrob_05": [(126.03, 1620), (136.02, 1510)],
                "Qrob_06": [(226.04, 1780)],  # Homozygote
                "Pab_07": [(115.01, 1490), (124.02, 1410)],
                "Pab_08": [(204.00, 1390), (220.03, 1310)],
            },
            None,
        ),
        (
            "Demo_A03_Spruce_003.fsa",
            "Paab_Spruce_003",
            "A03",
            "Sample",
            {
                "Fsyl_01": [(108.00, 1740), (114.02, 1660)],
                "Fsyl_02": [(192.01, 1590), (204.04, 1520)],
                "Paab_03": [(126.03, 1810), (135.01, 1720)],
                "Paab_04": [(218.00, 1490), (230.02, 1410)],
                "Qrob_05": [(130.02, 1650), (138.01, 1570)],
                "Qrob_06": [(234.03, 1430), (246.00, 1370)],
                "Pab_07": [(121.02, 1620), (130.04, 1540)],
                "Pab_08": [(212.01, 1460), (224.02, 1390)],
            },
            None,
        ),
        (
            "Demo_A04_Microvariant_OffBin.fsa",
            "Qrob_Oak_OffBin",
            "A04",
            "Sample",
            {
                "Fsyl_01": [(110.01, 1690), (116.02, 1610)],
                # Off-bin microvariant at 194.1 bp (between 192 and 196 bins -> '?' OB flag!)
                "Fsyl_02": [(188.02, 1580), (194.10, 1520)],
                "Paab_03": [(123.01, 1750), (129.02, 1680)],
                "Paab_04": [(214.00, 1440), (226.03, 1380)],
                "Qrob_05": [(124.02, 1590), (132.01, 1510)],
                "Qrob_06": [(222.02, 1390), (238.04, 1320)],
                "Pab_07": [(112.00, 1610), (127.02, 1530)],
                "Pab_08": [(200.03, 1410), (216.01, 1350)],
            },
            None,
        ),
        (
            "Demo_A05_Imbalance_LowRFU.fsa",
            "Qrob_Oak_LowRFU",
            "A05",
            "Sample",
            {
                # Low peak (LP) & heterozygote imbalance (HB) for QC review practice
                "Fsyl_01": [(106.02, 85), (118.01, 78)],
                "Fsyl_02": [(188.00, 1650), (200.03, 560)],
                "Paab_03": [(117.02, 1540), (126.01, 1470)],
                "Paab_04": [(206.03, 1390), (218.02, 1320)],
                "Qrob_05": [(128.00, 92), (134.02, 84)],
                "Qrob_06": [(230.01, 1360), (242.02, 1290)],
                "Pab_07": [(118.03, 1520), (133.01, 1460)],
                "Pab_08": [(208.00, 1380), (228.02, 1310)],
            },
            None,
        ),
        (
            "Demo_A06_Saturated_PullUp.fsa",
            "Fsyl_Saturated_006",
            "A06",
            "Sample",
            {
                "Fsyl_01": [(110.00, 1780), (120.02, 1690)],
                "Fsyl_02": [(188.01, 1540), (208.03, 1470)],
                "Paab_03": [(123.02, 1690), (138.01, 1610)],
                "Paab_04": [(214.03, 1450), (234.00, 1390)],
                "Qrob_05": [(128.02, 1580), (140.01, 1490)],
                "Qrob_06": [(230.03, 1370), (250.02, 1310)],
                "Pab_07": [(118.01, 1640), (127.03, 1550)],
                "Pab_08": [(208.02, 1410), (216.00, 1360)],
            },
            # Saturated peak in Blue at 110 bp causing pull-up bleed into Green channel
            (0, 110.00, 8600.0),
        ),
        (
            "Demo_A07_PositiveControl.fsa",
            "PosCtrl_RefTree",
            "A07",
            "Positive Control",
            {
                "Fsyl_01": [(110.00, 1900), (116.00, 1820)],
                "Fsyl_02": [(188.00, 1750), (200.00, 1680)],
                "Paab_03": [(123.00, 1860), (132.00, 1790)],
                "Paab_04": [(214.00, 1620), (226.00, 1550)],
                "Qrob_05": [(128.00, 1710), (134.00, 1640)],
                "Qrob_06": [(230.00, 1580), (242.00, 1510)],
                "Pab_07": [(118.00, 1770), (127.00, 1690)],
                "Pab_08": [(208.00, 1590), (216.00, 1520)],
            },
            None,
        ),
        (
            "Demo_A08_NegativeControl.fsa",
            "NegCtrl_WaterBlank",
            "A08",
            "Negative Control",
            {},  # Blank: internal size standard present, no SSR amplicons
            None,
        ),
    ]

    # Recreate demo project cleanly if it already exists
    existing = archive.con.execute("SELECT id FROM projects WHERE name=?", (DEMO_PROJECT_NAME,)).fetchone()
    if existing:
        archive.delete_project(existing["id"])
    archive.con.execute("DELETE FROM historical_calls WHERE source='Demo_Historical_Calls.txt'")
    archive.con.commit()

    pid = archive.create_project(DEMO_PROJECT_NAME)
    sids_and_types: List[Tuple[int, str, str, str, dict]] = []

    for idx, (fname, sname, well, stype, gcalls, pullup) in enumerate(sample_defs):
        shift = float((idx - 3.5) * 6.0)
        traces, offscale = _synthesise_sample_traces(rng, marker_map, gcalls, scan_shift=shift, pullup_peak=pullup)
        fpath = os.path.join(demo_dir, fname)
        write_abif_fsa(
            fpath,
            traces,
            sample_name=sname,
            well=well,
            run_time=(10, 15 + idx * 3, 0),
            offscale_scans=offscale,
        )
        sid, _ = archive.add_file(fpath)
        if sid is not None:
            sids_and_types.append((sid, stype, fname, sname, gcalls))

    archive.add_to_project(
        pid,
        [x[0] for x in sids_and_types],
        panel=DEMO_PANEL_NAME,
        size_standard="Standard_500(-250)_Orange",
        method="Microsatellite Default",
    )
    for sid, stype, *_ in sids_and_types:
        if stype != "Sample":
            archive.update_project_sample(pid, sid, sample_type=stype)

    ProjectAnalyser(archive).analyse_project(pid)

    # Seed historical reference calls for samples A01..A03, with 1 intentional historical mismatch on A03 Paab_03
    hist_rows = []
    for _sid, _stype, fname, sname, gcalls in sids_and_types[:3]:
        for mname, peaks_spec in gcalls.items():
            alleles = [str(round(bp)) for bp, _h in peaks_spec]
            if len(alleles) == 1:
                alleles = alleles * 2
            if fname == "Demo_A03_Spruce_003.fsa" and mname == "Paab_03":
                alleles = ["126", "138"]  # Intentional discrepancy vs 126/135 to showcase Historical Mismatch filter!
            hist_rows.append(
                {
                    "sample_file": fname,
                    "sample_name": sname,
                    "panel": DEMO_PANEL_NAME,
                    "marker": mname,
                    "alleles": alleles,
                    "sizes": [f"{bp:.2f}" for bp, _h in peaks_spec],
                    "heights": [f"{h:.0f}" for _bp, h in peaks_spec],
                }
            )
    archive.import_historical(hist_rows, "Demo_Historical_Calls.txt")

    archive.set_setting("default_panel", DEMO_PANEL_NAME)
    archive.set_setting("default_std", "Standard_500(-250)_Orange")
    archive.set_setting("default_method", "Microsatellite Default")

    return {
        "project_id": pid,
        "project_name": DEMO_PROJECT_NAME,
        "panel_name": DEMO_PANEL_NAME,
        "n_samples": len(sids_and_types),
        "demo_dir": demo_dir,
    }
