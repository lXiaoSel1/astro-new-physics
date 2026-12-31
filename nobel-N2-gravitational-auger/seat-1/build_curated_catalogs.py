"""
Build curated, primary-source-verified astrophysical black-hole catalogs and
the SHA-256 data/manifest.json for Topic N2 (Black Hole Superradiance &
Gravitational Auger Effect).

All raw LVK (GWOSC + Zenodo GWTC-4.0/4.1/5.0/6.0) and Draghis+ (2025, Zenodo)
files remain untouched in data/. Curated CSV/JSON tables are transcribed strictly
from primary arXiv/journal sources (exact arXiv IDs & DOIs embedded per row).
"""
from __future__ import annotations

import hashlib
import json
import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import h5py
import numpy as np
import pandas as pd

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "2")

PROJECT_ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N2-gravitational-auger")
DATA_DIR = PROJECT_ROOT / "data"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def build_xrb_anchor_spins() -> pd.DataFrame:
    """Primary-source-verified stellar-mass BH XRB spins (CF & Fe-Kalpha) with systematic variants."""
    rows: list[dict[str, Any]] = [
        # Fiducial & systematic variants for Cygnus X-1
        {
            "name": "Cyg X-1",
            "variant": "fiducial_cf",
            "is_fiducial": True,
            "mass_msun": 21.2,
            "mass_err_plus": 2.2,
            "mass_err_minus": 2.2,
            "spin": 0.9985,
            "spin_err_plus": 0.0015,
            "spin_err_minus": 0.0,
            "spin_is_lower_limit": True,
            "spin_cl": "3sigma",
            "method": "continuum_fitting",
            "age_yr_min": 4.8e6,
            "age_yr_max": 7.6e6,
            "distance_kpc": 2.22,
            "inclination_deg": 27.51,
            "mass_ref": "Miller-Jones+2021 (Science, arXiv:2102.09091, DOI:10.1126/science.abb3363)",
            "spin_ref": "Zhao+2021 (ApJ, arXiv:2102.09093, DOI:10.3847/1538-4357/abbcd6)",
            "systematics_note": "Assumes spin-orbit alignment & thin Novikov-Thorne disk without warm corona; Wong+2012 age 4.8-7.6 Myr (Russell+2007 jet-shock lower bound ~0.05 Myr).",
        },
        {
            "name": "Cyg X-1",
            "variant": "conservative_cf_refl_zdziarski2024",
            "is_fiducial": False,
            "mass_msun": 21.2,
            "mass_err_plus": 2.2,
            "mass_err_minus": 2.2,
            "spin": 0.87,
            "spin_err_plus": 0.04,
            "spin_err_minus": 0.03,
            "spin_is_lower_limit": False,
            "spin_cl": "90pct",
            "method": "joint_cf_reflection",
            "age_yr_min": 4.8e6,
            "age_yr_max": 7.6e6,
            "distance_kpc": 2.22,
            "inclination_deg": 39.0,
            "mass_ref": "Miller-Jones+2021 (arXiv:2102.09091)",
            "spin_ref": "Zdziarski+2024 (arXiv:2402.12325); cf. Witte&Mummery 2025 (arXiv:2412.03655) conservative a=0.92+0.05/-0.07",
            "systematics_note": "Joint kerrbb+reflection with higher color correction f_col from magnetic support & free inclination (i=39 deg; fixed i=27.5 deg gives a=0.90+/-0.01).",
        },
        {
            "name": "Cyg X-1",
            "variant": "warm_corona_caveat_zdziarski2024",
            "is_fiducial": False,
            "mass_msun": 21.2,
            "mass_err_plus": 2.2,
            "mass_err_minus": 2.2,
            "spin": 0.10,
            "spin_err_plus": 0.0,
            "spin_err_minus": 0.10,
            "spin_is_lower_limit": False,
            "spin_cl": "upper_limit",
            "method": "warm_corona_cf",
            "age_yr_min": 4.8e6,
            "age_yr_max": 7.6e6,
            "distance_kpc": 2.22,
            "inclination_deg": 27.51,
            "mass_ref": "Miller-Jones+2021 (arXiv:2102.09091)",
            "spin_ref": "Zdziarski+2024 (arXiv:2402.12325)",
            "systematics_note": "CRITICAL SYSTEMATIC CAVEAT: Adding a warm Comptonization layer on top of the disk collapses inferred spin to a* <= 0.1, removing Cyg X-1 from high-spin Regge bounds.",
        },
        # M33 X-7 (Classic + Ramachandran 2022 mass revision)
        {
            "name": "M33 X-7",
            "variant": "fiducial_cf_erratum2010",
            "is_fiducial": True,
            "mass_msun": 15.65,
            "mass_err_plus": 1.45,
            "mass_err_minus": 1.45,
            "spin": 0.84,
            "spin_err_plus": 0.05,
            "spin_err_minus": 0.05,
            "spin_is_lower_limit": False,
            "spin_cl": "1sigma",
            "method": "continuum_fitting",
            "age_yr_min": 2.0e6,
            "age_yr_max": 3.0e6,
            "distance_kpc": 840.0,
            "inclination_deg": 74.6,
            "mass_ref": "Orosz+2007 (Nature 449:872, arXiv:0710.3165)",
            "spin_ref": "Liu+2008/2010 Erratum (ApJL 679:L37 / 719:L109, arXiv:0803.1834v3)",
            "systematics_note": "Original Liu+2008 reported 0.77+/-0.05; 2010 Erratum revised to 0.84+/-0.05 (1sigma). See Ramachandran+2022 variant for revised mass/inclination.",
        },
        {
            "name": "M33 X-7",
            "variant": "revised_mass_ramachandran2022",
            "is_fiducial": False,
            "mass_msun": 11.4,
            "mass_err_plus": 3.3,
            "mass_err_minus": 1.7,
            "spin": 0.84,
            "spin_err_plus": 0.10,
            "spin_err_minus": 0.10,
            "spin_is_lower_limit": False,
            "spin_cl": "unrecalibrated_from_2010",
            "method": "continuum_fitting_mass_revised",
            "age_yr_min": 2.0e6,
            "age_yr_max": 3.0e6,
            "distance_kpc": 840.0,
            "inclination_deg": 65.0,
            "mass_ref": "Ramachandran+2022 (A&A 667:A77, arXiv:2208.07773, DOI:10.1051/0004-6361/202243683)",
            "spin_ref": "Spin NOT yet re-fit with Ramachandran+2022 M=11.4 Msun & i=65 deg; placeholder retains Liu+2010 spin with inflated error flag.",
            "systematics_note": "CRITICAL SYSTEMATIC CAVEAT: HST+XMM-Newton wind modeling reduced M_BH from 15.65 to 11.4 Msun and M_donor from 70 to 38 Msun, altering CF spin calibration.",
        },
        # LMC X-1
        {
            "name": "LMC X-1",
            "variant": "fiducial_cf",
            "is_fiducial": True,
            "mass_msun": 10.91,
            "mass_err_plus": 1.41,
            "mass_err_minus": 1.41,
            "spin": 0.92,
            "spin_err_plus": 0.05,
            "spin_err_minus": 0.07,
            "spin_is_lower_limit": False,
            "spin_cl": "1sigma",
            "method": "continuum_fitting",
            "age_yr_min": 5.0e6,
            "age_yr_max": 6.0e6,
            "distance_kpc": 48.1,
            "inclination_deg": 36.38,
            "mass_ref": "Orosz+2009 (ApJ 697:573, arXiv:0810.3447, DOI:10.1088/0004-637X/697/1/573)",
            "spin_ref": "Gou+2009 (ApJ 701:1076, arXiv:0901.0920, DOI:10.1088/0004-637X/701/2/1076)",
            "systematics_note": "2sigma range 0.92+0.06/-0.18 (Witte&Mummery 2025); Fe-Kalpha reflection Steiner+2012 gives a*>0.55; Mudambi+2020 AstroSat confirms high spin.",
        },
        # GRS 1915+105
        {
            "name": "GRS 1915+105",
            "variant": "fiducial_cf",
            "is_fiducial": True,
            "mass_msun": 12.4,
            "mass_err_plus": 2.0,
            "mass_err_minus": 1.8,
            "spin": 0.95,
            "spin_err_plus": 0.05,
            "spin_err_minus": 0.0,
            "spin_is_lower_limit": True,
            "spin_cl": "3sigma",
            "method": "continuum_fitting",
            "age_yr_min": 3.0e9,
            "age_yr_max": 5.0e9,
            "distance_kpc": 8.6,
            "inclination_deg": 60.0,
            "mass_ref": "Reid+2014 (ApJ 796:2, arXiv:1409.2453, DOI:10.1088/0004-637X/796/1/2)",
            "spin_ref": "McClintock+2006 (ApJ 652:518, arXiv:astro-ph/0606076, a*>0.98) & Reynolds 2021 (arXiv:2011.08948, a*>0.95)",
            "systematics_note": "Old LMXB (3-5 Gyr, Dhawan+2007); Fe-Kalpha reflection Shreeram+2020 gives 0.88+0.06/-0.13 and Draghis+2025 NuSTAR 17-obs weighted mean 0.950.",
        },
        # GRO J1655-40
        {
            "name": "GRO J1655-40",
            "variant": "fiducial_cf",
            "is_fiducial": True,
            "mass_msun": 6.3,
            "mass_err_plus": 0.5,
            "mass_err_minus": 0.5,
            "spin": 0.70,
            "spin_err_plus": 0.10,
            "spin_err_minus": 0.10,
            "spin_is_lower_limit": False,
            "spin_cl": "90pct",
            "method": "continuum_fitting",
            "age_yr_min": 3.4e8,
            "age_yr_max": 1.0e9,
            "distance_kpc": 3.2,
            "inclination_deg": 70.2,
            "mass_ref": "Greene+2001 (ApJ 554:1290) / McClintock+2015 / Witte+2025 Table 3",
            "spin_ref": "Shafee+2006 (ApJ 636:L113, arXiv:astro-ph/0508302, 0.65-0.75) & Reynolds 2021 Table 2 (0.7+/-0.1)",
            "systematics_note": "2sigma range 0.72+0.16/-0.24 (Baryakhtar+2017 / Witte+2025); Fe-Kalpha reflection Reis+2009 gives a*>0.90 (tension with CF!).",
        },
        # 4U 1543-47
        {
            "name": "4U 1543-47",
            "variant": "fiducial_cf",
            "is_fiducial": True,
            "mass_msun": 9.4,
            "mass_err_plus": 1.0,
            "mass_err_minus": 1.0,
            "spin": 0.80,
            "spin_err_plus": 0.10,
            "spin_err_minus": 0.10,
            "spin_is_lower_limit": False,
            "spin_cl": "90pct",
            "method": "continuum_fitting",
            "age_yr_min": 1.0e8,
            "age_yr_max": 1.0e9,
            "distance_kpc": 7.5,
            "inclination_deg": 20.7,
            "mass_ref": "Orosz 2003 (IAU Symp. 212) / Shafee+2006 (arXiv:astro-ph/0508302)",
            "spin_ref": "Shafee+2006 (arXiv:astro-ph/0508302, 0.75-0.85) & Reynolds 2021 Table 2 (0.8+/-0.1)",
            "systematics_note": "Fe-Kalpha Dong+2020 gives 0.67+0.15/-0.08; Draghis+2025 NuSTAR 4-obs weighted mean 0.958.",
        },
        # XTE J1550-564
        {
            "name": "XTE J1550-564",
            "variant": "fiducial_cf",
            "is_fiducial": True,
            "mass_msun": 9.10,
            "mass_err_plus": 0.61,
            "mass_err_minus": 0.61,
            "spin": 0.34,
            "spin_err_plus": 0.37,
            "spin_err_minus": 0.45,
            "spin_is_lower_limit": False,
            "spin_cl": "90pct",
            "method": "continuum_fitting",
            "age_yr_min": 1.0e8,
            "age_yr_max": 5.0e9,
            "distance_kpc": 4.38,
            "inclination_deg": 74.7,
            "mass_ref": "Orosz+2011 (ApJ 730:75, arXiv:1101.2499)",
            "spin_ref": "Steiner+2011 (MNRAS 416:941, arXiv:1010.1013, DOI:10.1111/j.1365-2966.2011.19089.x)",
            "systematics_note": "Fe-Kalpha reflection gives 0.55+0.15/-0.22; joint CF+Fe gives 0.49+0.13/-0.20 (Steiner+2011).",
        },
        # LMC X-3
        {
            "name": "LMC X-3",
            "variant": "fiducial_cf",
            "is_fiducial": True,
            "mass_msun": 6.98,
            "mass_err_plus": 0.56,
            "mass_err_minus": 0.56,
            "spin": 0.21,
            "spin_err_plus": 0.18,
            "spin_err_minus": 0.22,
            "spin_is_lower_limit": False,
            "spin_cl": "90pct",
            "method": "continuum_fitting",
            "age_yr_min": 1.0e7,
            "age_yr_max": 1.0e8,
            "distance_kpc": 48.1,
            "inclination_deg": 69.24,
            "mass_ref": "Orosz+2014 (ApJ 794:154, arXiv:1402.0085)",
            "spin_ref": "Steiner+2014 (ApJL 793:L29, arXiv:1402.0148, DOI:10.1088/2041-8205/793/2/L29)",
            "systematics_note": "Low-spin benchmark in CF (Reynolds 2021 Table 2 quotes 0.25+0.20/-0.29); Draghis+2025 NuSTAR reflection shows huge epoch spread (-0.90 to +0.96).",
        },
        # A0620-00
        {
            "name": "A0620-00",
            "variant": "fiducial_cf",
            "is_fiducial": True,
            "mass_msun": 6.61,
            "mass_err_plus": 0.25,
            "mass_err_minus": 0.25,
            "spin": 0.12,
            "spin_err_plus": 0.19,
            "spin_err_minus": 0.19,
            "spin_is_lower_limit": False,
            "spin_cl": "1sigma",
            "method": "continuum_fitting",
            "age_yr_min": 1.0e8,
            "age_yr_max": 5.0e9,
            "distance_kpc": 1.06,
            "inclination_deg": 51.0,
            "mass_ref": "Cantrell+2010 (ApJ 710:1127, arXiv:1001.0261)",
            "spin_ref": "Gou+2010 (ApJL 718:L122, arXiv:1002.2211, DOI:10.1088/2041-8205/718/2/L122)",
            "systematics_note": "3sigma interval -0.59 < a* < 0.49; low-spin LMXB benchmark.",
        },
        # Nova Muscae 1991 (GS 1124-683)
        {
            "name": "Nova Mus 1991",
            "variant": "fiducial_cf",
            "is_fiducial": True,
            "mass_msun": 11.0,
            "mass_err_plus": 2.1,
            "mass_err_minus": 1.4,
            "spin": 0.63,
            "spin_err_plus": 0.16,
            "spin_err_minus": 0.19,
            "spin_is_lower_limit": False,
            "spin_cl": "90pct",
            "method": "continuum_fitting",
            "age_yr_min": 1.0e8,
            "age_yr_max": 5.0e9,
            "distance_kpc": 4.95,
            "inclination_deg": 43.2,
            "mass_ref": "Wu+2016 (ApJ 825:46, arXiv:1601.00616)",
            "spin_ref": "Chen+2016 (ApJ 825:45) via Reynolds 2021 Table 2 (arXiv:2011.08948)",
            "systematics_note": "Revised upward from earlier negative-spin Morningstar+2014 fit after disk-veiling mass correction.",
        },
        # MAXI J1820+070
        {
            "name": "MAXI J1820+070",
            "variant": "fiducial_cf",
            "is_fiducial": True,
            "mass_msun": 8.48,
            "mass_err_plus": 0.79,
            "mass_err_minus": 0.72,
            "spin": 0.14,
            "spin_err_plus": 0.09,
            "spin_err_minus": 0.09,
            "spin_is_lower_limit": False,
            "spin_cl": "1sigma",
            "method": "continuum_fitting",
            "age_yr_min": 1.0e8,
            "age_yr_max": 5.0e9,
            "distance_kpc": 2.96,
            "inclination_deg": 63.0,
            "mass_ref": "Torres+2020 (ApJL 893:L37, arXiv:2003.02360)",
            "spin_ref": "Zhao+2021 (ApJ 916:108, arXiv:2012.05544)",
            "systematics_note": "Low-spin CF measurement (Insight-HXMT) contrasting with high-spin NuSTAR reflection fits in Draghis+2025.",
        },
        # V404 Cyg (Fe-Kalpha reflection)
        {
            "name": "V404 Cyg",
            "variant": "fiducial_reflection",
            "is_fiducial": True,
            "mass_msun": 9.0,
            "mass_err_plus": 0.2,
            "mass_err_minus": 0.6,
            "spin": 0.92,
            "spin_err_plus": 0.08,
            "spin_err_minus": 0.0,
            "spin_is_lower_limit": True,
            "spin_cl": "90pct",
            "method": "fe_kalpha_reflection",
            "age_yr_min": 1.0e8,
            "age_yr_max": 5.0e9,
            "distance_kpc": 2.39,
            "inclination_deg": 67.0,
            "mass_ref": "Khargharia+2010 (ApJ 716:1105, arXiv:1004.5358)",
            "spin_ref": "Walton+2017 (ApJ 839:110) via Reynolds 2021 Table 2 (arXiv:2011.08948)",
            "systematics_note": "Extreme 2015 outburst near-Eddington reflection modeling; Draghis+2025 NuSTAR reflection confirms high spin.",
        },
    ]
    df = pd.DataFrame(rows)
    out_csv = DATA_DIR / "xray_bh" / "xrb_anchor_spins.csv"
    out_json = DATA_DIR / "xray_bh" / "xrb_anchor_spins.json"
    df.to_csv(out_csv, index=False)
    out_json.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    return df


def build_reynolds2021_smbh_spins() -> pd.DataFrame:
    """All 32 AGN/SMBH objects with masses and X-ray reflection spins from Reynolds (2021, arXiv:2011.08948, Table 1)."""
    # Exact transcription from Spin2020.tex Table 1 (rows with published mass estimates; 4 mass-less objects noted in metadata)
    # Columns: name, mass_1e6_msun, mass_err_plus, mass_err_minus, mass_is_approx, spin, spin_err_plus, spin_err_minus, spin_is_lower_limit, ref_code
    raw = [
        ("Mrk359", 1.1, 0.0, 0.0, True, 0.66, 0.30, 0.54, False, "Va16+"),
        ("Ark564", 1.1, 0.0, 0.0, True, 0.90, 0.098, 0.0, True, "Va16+/Ji19"),
        ("Mrk766", 1.8, 1.6, 1.4, False, 0.92, 0.078, 0.0, True, "Be06/Bu18"),
        ("NGC4051", 1.91, 0.78, 0.78, False, 0.99, 0.008, 0.0, True, "Va16+"),
        ("NGC1365", 2.0, 0.0, 0.0, True, 0.97, 0.028, 0.0, True, "Va16+/Wa14"),
        ("1H0707-495", 2.3, 0.0, 0.0, True, 0.94, 0.058, 0.0, True, "Va16+/Ka15"),
        ("MCG-6-30-15", 2.9, 1.8, 1.6, False, 0.91, 0.06, 0.07, False, "Va16+/Ma13"),
        ("NGC5506", 5.0, 0.0, 0.0, True, 0.93, 0.04, 0.04, False, "Ni09/Su18"),
        ("IRAS13224-3809", 6.3, 0.0, 0.0, True, 0.975, 0.023, 0.0, True, "Va16+/Ji18"),
        ("Tons180", 8.1, 0.0, 0.0, True, 0.98, 0.018, 0.0, True, "Va16+/Ji19"),
        ("ESO 362-G18", 12.5, 4.5, 4.5, False, 0.92, 0.078, 0.0, True, "Va16+"),
        ("Swift J2127.4+5654", 15.0, 0.0, 0.0, True, 0.72, 0.14, 0.20, False, "Va16+/Ji19"),
        ("Mrk335", 17.8, 4.6, 3.7, False, 0.99, 0.008, 0.0, True, "Gr18/Ji19"),
        ("Mrk110", 25.1, 6.1, 6.1, False, 0.99, 0.008, 0.0, True, "Va16+/Ji19"),
        ("NGC3783", 29.8, 5.4, 5.4, False, 0.88, 0.118, 0.0, True, "Va16+"),
        ("1H0323+342", 34.0, 9.0, 6.0, False, 0.90, 0.098, 0.0, True, "Wa16/Gh18"),
        ("NGC 4151", 45.7, 5.7, 4.7, False, 0.90, 0.098, 0.0, True, "Be06/Ke15"),
        ("Mrk79", 52.4, 14.4, 14.4, False, 0.50, 0.498, 0.0, True, "Va16+/Ji19"),
        ("PG1229+204", 57.0, 25.0, 25.0, False, 0.93, 0.06, 0.02, False, "Ji19/Ji19"),
        ("IRAS13197-1627", 64.0, 0.0, 0.0, True, 0.70, 0.298, 0.0, True, "Va10/Wa18"),
        ("3C120", 69.0, 31.0, 24.0, False, 0.95, 0.048, 0.0, True, "Gr18/Va16+"),
        ("Mrk841", 79.0, 0.0, 0.0, True, 0.52, 0.478, 0.0, True, "Va16+"),
        ("IRAS09149-6206", 100.0, 0.0, 0.0, True, 0.94, 0.02, 0.07, False, "Wa20/Wa20"),
        ("Ark120", 150.0, 19.0, 19.0, False, 0.85, 0.148, 0.0, True, "Va16+/Ji19"),
        ("RBS1124", 180.0, 0.0, 0.0, True, 0.80, 0.198, 0.0, True, "Mi10/Ji19"),
        ("RXS J1131-1231", 200.0, 0.0, 0.0, True, 0.87, 0.08, 0.15, False, "Sl12/Re14c"),
        ("Fairall 9", 255.0, 56.0, 56.0, False, 0.52, 0.19, 0.15, False, "Va16+"),
        ("1H0419-577", 340.0, 0.0, 0.0, True, 0.98, 0.018, 0.0, True, "Va16+/Ji19a"),
        ("PG0804+761", 550.0, 60.0, 60.0, False, 0.97, 0.028, 0.0, True, "Ji19/Ji19"),
        ("Q2237+305", 1000.0, 0.0, 0.0, True, 0.74, 0.06, 0.03, False, "Ass11/Re14b"),
        ("PG2112+059", 1000.0, 0.0, 0.0, True, 0.83, 0.168, 0.0, True, "Ve06/Sc10"),
        ("H1821+643", 4500.0, 1500.0, 1500.0, False, 0.40, 0.598, 0.0, True, "Va16+"),
    ]
    rows = []
    for (nm, m6, mp, mm, mapx, sp, spp, spm, sll, ref) in raw:
        rows.append({
            "name": nm,
            "mass_msun": m6 * 1e6,
            "mass_1e6_msun": m6,
            "mass_err_plus_1e6": mp,
            "mass_err_minus_1e6": mm,
            "mass_is_approx": mapx,
            "spin": sp,
            "spin_err_plus": spp,
            "spin_err_minus": spm,
            "spin_is_lower_limit": sll,
            "spin_cl": "90pct",
            "method": "xray_reflection_agn",
            "reynolds2021_ref_code": ref,
            "primary_source": "Reynolds 2021 (ARA&A 59:117, arXiv:2011.08948, Table 1)",
        })
    df = pd.DataFrame(rows)
    out_csv = DATA_DIR / "xray_bh" / "reynolds2021_smbh_spins.csv"
    out_json = DATA_DIR / "xray_bh" / "reynolds2021_smbh_spins.json"
    df.to_csv(out_csv, index=False)
    out_json.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    return df


def build_eht_bounds() -> pd.DataFrame:
    """Primary-source-verified EHT M87* and Sgr A* mass & spin constraints."""
    rows: list[dict[str, Any]] = [
        {
            "name": "M87*",
            "constraint_id": "eht2019_shadow_mass_davoudiasl_spin",
            "mass_msun": 6.5e9,
            "mass_err_stat_msun": 0.2e9,
            "mass_err_sys_msun": 0.7e9,
            "distance_mpc": 16.8,
            "distance_err_plus_mpc": 0.8,
            "distance_err_minus_mpc": 0.7,
            "spin_bound_type": "lower_limit_model_dependent",
            "spin_value": 0.50,
            "spin_range_low": 0.50,
            "spin_range_high": 0.998,
            "ring_diameter_uas": 42.0,
            "ring_diameter_err_uas": 3.0,
            "mass_ref": "EHT Collaboration Paper VI 2019 (ApJL 875:L6, arXiv:1906.11243, DOI:10.3847/2041-8213/ab1141)",
            "spin_ref": "Davoudiasl & Denton 2019 (PRL 123:021102, arXiv:1904.09242, |a*|>=0.5); Unal+2021 (JCAP 05:007, arXiv:2012.12790)",
            "systematics_note": "EHT Paper VI directly measures M=(6.5+/-0.2_stat+/-0.7_sys)e9 Msun; |a*|>=0.5 combines EHT jet-power/GRMHD constraints (model-dependent). Tamburini+2020 claimed a*=0.90+/-0.05 (strongly model-dependent).",
        },
        {
            "name": "M87*",
            "constraint_id": "cui2023_vlbi_jet_precession",
            "mass_msun": 6.5e9,
            "mass_err_stat_msun": 0.2e9,
            "mass_err_sys_msun": 0.7e9,
            "distance_mpc": 16.8,
            "distance_err_plus_mpc": 0.8,
            "distance_err_minus_mpc": 0.7,
            "spin_bound_type": "nonzero_lense_thirring_confirmed",
            "spin_value": 0.50,
            "spin_range_low": 0.10,
            "spin_range_high": 0.998,
            "ring_diameter_uas": 42.0,
            "ring_diameter_err_uas": 3.0,
            "mass_ref": "EHT Collaboration Paper VI 2019 (arXiv:1906.11243)",
            "spin_ref": "Cui+2023 (Nature 621:711, arXiv:2310.09015, DOI:10.1038/s41586-023-06479-6)",
            "systematics_note": "22-yr VLBI observations reveal ~11-yr jet position-angle precession driven by Lense-Thirring precession of misaligned disk, dynamically confirming a* != 0 (exact |a*| depends on disk outer radius).",
        },
        {
            "name": "Sgr A*",
            "constraint_id": "gravity2022_mass_eht2022_grmhd",
            "mass_msun": 4.297e6,
            "mass_err_stat_msun": 0.012e6,
            "mass_err_sys_msun": 0.0,
            "distance_mpc": 0.008277,
            "distance_err_plus_mpc": 0.000033,
            "distance_err_minus_mpc": 0.000033,
            "spin_bound_type": "grmhd_disfavors_zero_and_retrograde",
            "spin_value": 0.50,
            "spin_range_low": 0.01,
            "spin_range_high": 0.998,
            "ring_diameter_uas": 51.8,
            "ring_diameter_err_uas": 2.3,
            "mass_ref": "GRAVITY Collaboration 2022 (A&A 657:L12, arXiv:2112.07478, DOI:10.1051/0004-6361/202142465); EHT Paper I (ApJL 930:L12, arXiv:2311.08680)",
            "spin_ref": "EHT Collaboration Paper I & V 2022 (arXiv:2311.08680, arXiv:2311.09478, DOI:10.3847/2041-8213/ac6672)",
            "systematics_note": "GRAVITY S-star astrometry pins M=4.297e6 Msun (+/-0.25%), R0=8277 pc. EHT 2022 GRMHD library disfavors a*=0, retrograde spin, and i>50 deg, favoring prograde MAD with i<=30 deg, BUT all GRMHD models fail >=1 variability constraint!",
        },
        {
            "name": "Sgr A*",
            "constraint_id": "fragione_loeb2020_sstar_upper_limit",
            "mass_msun": 4.297e6,
            "mass_err_stat_msun": 0.012e6,
            "mass_err_sys_msun": 0.0,
            "distance_mpc": 0.008277,
            "distance_err_plus_mpc": 0.000033,
            "distance_err_minus_mpc": 0.000033,
            "spin_bound_type": "upper_limit_stellar_dynamics",
            "spin_value": 0.10,
            "spin_range_low": 0.0,
            "spin_range_high": 0.10,
            "ring_diameter_uas": 51.8,
            "ring_diameter_err_uas": 2.3,
            "mass_ref": "GRAVITY Collaboration 2022 (arXiv:2112.07478)",
            "spin_ref": "Fragione & Loeb 2020 (ApJL 901:L32, arXiv:2008.11734, DOI:10.3847/2041-8213/abb9b4)",
            "systematics_note": "CRITICAL SYSTEMATIC TENSION: Absence of Lense-Thirring precession erasing the two S-star disks constrains a* <= 0.1, directly conflicting with high-spin EHT GRMHD interpretations -> DO NOT use Sgr A* as a conservative high-spin superradiance anchor!",
        },
    ]
    df = pd.DataFrame(rows)
    out_csv = DATA_DIR / "eht" / "eht_m87_sgra_bounds.csv"
    out_json = DATA_DIR / "eht" / "eht_m87_sgra_bounds.json"
    df.to_csv(out_csv, index=False)
    out_json.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    return df


def build_binaries_catalog() -> pd.DataFrame:
    """All 26 Gaia DR4 dormant BH binaries (arXiv:2612.04279 Table 1) + 5 classic XRB BH binaries."""
    # Exact transcription from aa62927-26.tex Table 1 (Gaia Collaboration / Mazeh+ Dec 2026, arXiv:2612.04279)
    # (name, source_id, plx_mas, plx_err, P_days, P_err, e, e_err, M_comp, M_comp_p, M_comp_m, M_bh, M_bh_p, M_bh_m, sol_type, comp_class, notes)
    gaia_raw = [
        ("Gaia BH1", "4373465352415301632", 2.114, 0.012, 185.425, 0.002, 0.432275, 0.000062, 0.93, 0.08, 0.08, 8.69, 0.20, 0.20, "O", "G_dwarf", "DR3 discovery El-Badry+2023 (arXiv:2209.06833: M_BH=9.62+/-0.18, P=185.6d, e=0.45); DR4 refined orbit."),
        ("Gaia BH2", "5870569352746779008", 0.848, 0.007, 1276.85, 0.22, 0.51744, 0.00075, 0.97, 0.06, 0.06, 8.89, 0.15, 0.15, "O,S", "red_giant", "DR3 discovery El-Badry+2023 (arXiv:2302.07880: M_BH=8.9+/-0.3, P=1277d, e=0.52); DR4 refined orbit."),
        ("Gaia BH3", "4318465066420528000", 1.715, 0.012, 4399.63, 29.11, 0.7393, 0.0016, 0.81, 0.05, 0.05, 31.11, 0.62, 0.60, "A", "metal_poor_giant", "Pre-DR4 discovery Panuzzo+2024 (arXiv:2404.10486: M_BH=32.70+/-0.82, P=11.6yr); DR4 refined M_BH=31.11 Msun."),
        ("Gaia BH4", "6081751760764752640", 1.327, 0.018, 1.877802, 0.000012, 0.031, 0.008, 1.12, 0.02, 0.03, 8.89, 0.71, 0.28, "S", "main_seq", "Ultra-short 1.88d dormant BH binary (prime tidal-ionization laboratory!)."),
        ("Gaia BH5", "269409795101728128", 0.704, 0.066, 1174.0, 13.0, 0.79, 0.07, 0.71, 0.01, 0.00, 12.84, 7.58, 4.80, "O", "metal_poor_star", "High eccentricity (e=0.79), [M/H]=-1.26."),
        ("Gaia BH6", "482419939396318208", 1.251, 0.020, 2951.0, 276.0, 0.49, 0.01, 0.45, 0.10, 0.10, 9.80, 1.67, 1.57, "O", "sdB", "Hot subdwarf (sdB) companion."),
        ("Gaia BH7", "1107730481491145216", 0.472, 0.021, 1821.0, 25.0, 0.19, 0.02, 1.11, 0.09, 0.08, 14.30, 1.92, 1.57, "O", "star", "Gaia DR4 solid BH candidate."),
        ("Gaia BH8", "1857856724589659776", 0.656, 0.013, 1828.0, 25.0, 0.48, 0.01, 1.31, 0.08, 0.08, 11.01, 0.64, 0.61, "O", "star", "Gaia DR4 solid BH candidate."),
        ("Gaia BH9", "1967933059893033472", 0.380, 0.039, 1333.3, 7.1, 0.64, 0.04, 0.92, 0.07, 0.06, 10.23, 3.39, 2.32, "O", "star", "Gaia DR4 solid BH candidate."),
        ("Gaia BH10", "2047645660063606144", 0.439, 0.030, 1820.0, 62.0, 0.15, 0.03, 0.45, 0.10, 0.10, 8.88, 1.97, 1.50, "O", "sdB", "Hot subdwarf (sdB) companion."),
        ("Gaia BH11", "2078568806098099840", 0.876, 0.023, 164.13, 0.19, 0.66, 0.06, 0.94, 0.04, 0.01, 7.87, 1.05, 0.92, "O", "star", "Short-to-moderate eccentric orbit (P=164d, e=0.66)."),
        ("Gaia BH12", "2898663433685425024", 1.818, 0.005, 1790.3, 2.5, 0.426, 0.001, 1.15, 0.09, 0.09, 9.40, 0.42, 0.41, "A", "star", "Nearby (550 pc) AstroSpectroSB1 solution."),
        ("Gaia BH13", "3454703849879783936", 0.464, 0.042, 1147.0, 16.0, 0.19, 0.05, 1.42, 0.09, 0.08, 6.03, 1.54, 1.10, "O", "star", "Lightest Gaia DR4 solid BH (6.03 Msun)."),
        ("Gaia BH14", "4103755493819511168", 0.555, 0.019, 1237.0, 3.3, 0.21, 0.01, 2.03, 0.10, 0.07, 9.74, 0.83, 0.73, "O", "star", "Super-solar metallicity [M/H]=+0.32."),
        ("Gaia BH15", "4144158418573343744", 0.369, 0.016, 2620.7, 3.5, 0.490, 0.012, 0.80, 0.10, 0.10, 37.4, 1.7, 1.7, "A", "metal_poor_giant", "Most massive Galactic astrometric BH (37.4+/-1.7 Msun), [M/H]=-1.29."),
        ("Gaia BH16", "4235627310590648832", 1.235, 0.016, 925.48, 0.93, 0.90, 0.02, 0.91, 0.05, 0.05, 7.59, 0.98, 0.88, "O", "star", "Extreme eccentricity (e=0.90) -> strong periastron tidal passages!"),
        ("Gaia BH17", "4306674419080509312", 1.281, 0.009, 21.6491217, 0.0000028, 0.002, 0.055, 2.18, 0.20, 0.02, 7.82, 1.47, 1.29, "O", "star", "Short circular orbit (P=21.65d, e~0.002)."),
        ("Gaia BH18", "4631221011454900864", 0.901, 0.011, 1902.0, 15.0, 0.06, 0.01, 1.01, 0.08, 0.08, 17.23, 0.71, 0.68, "O", "star", "Third heaviest Gaia DR4 BH (17.23 Msun)."),
        ("Gaia BH19", "4649839827835173120", 0.821, 0.029, 621.99, 1.76, 0.04, 0.03, 0.86, 0.07, 0.02, 7.05, 0.76, 0.66, "O", "star", "Near-circular orbit, [M/H]=+0.32."),
        ("Gaia BH20", "4794771545020267136", 0.832, 0.027, 585.95, 1.36, 0.43, 0.03, 0.71, 0.03, 0.00, 7.82, 0.81, 0.71, "O", "star", "Gaia DR4 solid BH candidate."),
        ("Gaia BH21", "4967649197068254080", 5.019, 0.114, 172.78, 0.13, 0.03, 0.02, 0.37, 0.03, 0.03, 10.24, 0.79, 0.73, "O", "white_dwarf", "Nearest known BH (~199 pc) and first confirmed BH+WD binary!"),
        ("Gaia BH22", "5318768172295153664", 1.044, 0.011, 104.20, 0.05, 0.71, 0.04, 0.93, 0.05, 0.07, 12.14, 2.00, 1.78, "O", "star", "Compact eccentric binary (P=104.2d, e=0.71)."),
        ("Gaia BH23", "5370984769776187008", 0.730, 0.046, 2144.0, 116.0, 0.85, 0.03, 0.83, 0.03, 0.03, 7.49, 2.10, 1.78, "O", "star", "Very high eccentricity (e=0.85)."),
        ("Gaia BH24", "5599968713481553664", 0.664, 0.026, 2117.0, 59.0, 0.76, 0.01, 0.86, 0.07, 0.07, 9.16, 1.35, 1.13, "O", "star", "High eccentricity (e=0.76)."),
        ("Gaia BH25", "5842914917272391424", 0.689, 0.019, 1397.0, 13.0, 0.32, 0.02, 0.92, 0.34, 0.08, 7.37, 0.67, 0.61, "O", "star", "Gaia DR4 solid BH candidate."),
        ("Gaia BH26", "6905816175086865792", 3.387, 0.014, 1984.4, 5.1, 0.340, 0.003, 0.83, 0.02, 0.02, 8.13, 0.87, 0.79, "A", "star", "Second nearest known BH (~295 pc), AstroSpectroSB1."),
    ]
    rows: list[dict[str, Any]] = []
    for (nm, sid, plx, plxe, P, Pe, ecc, ecce, mc, mcp, mcm, mbh, mbhp, mbhm, stype, ccls, note) in gaia_raw:
        dist_kpc = round(1.0 / plx, 4)
        rows.append({
            "name": nm,
            "binary_class": "gaia_dr4_dormant_bh",
            "gaia_dr4_source_id": sid,
            "mass_bh_msun": mbh,
            "mass_bh_err_plus": mbhp,
            "mass_bh_err_minus": mbhm,
            "mass_comp_msun": mc,
            "mass_comp_err_plus": mcp,
            "mass_comp_err_minus": mcm,
            "comp_type": ccls,
            "period_days": P,
            "period_err_days": Pe,
            "eccentricity": ecc,
            "eccentricity_err": ecce,
            "distance_kpc": dist_kpc,
            "spin_measured": False,
            "spin_fiducial": -1.0,  # sentinel when spin_measured=False (validated cleanly, zero NaNs)
            "spin_cl": "unmeasured",
            "primary_source": "Gaia Collaboration / Mazeh+2026 (arXiv:2612.04279, Table 1)",
            "notes": note,
        })

    # Add 5 classic spinning X-ray BH binaries for direct comparison (Cyg X-1, M33 X-7, LMC X-1, GRS 1915+105, GRO J1655-40)
    xrb_bin = [
        ("Cyg X-1", "xrb_hmxb", "N/A", 21.2, 2.2, 2.2, 40.6, 7.7, 7.1, "O9.7Iab_supergiant", 5.599829, 0.000016, 0.0189, 0.002, 2.22, True, 0.9985, "3sigma_lower_limit", "Miller-Jones+2021 (arXiv:2102.09091); Zhao+2021 (arXiv:2102.09093); Zdziarski+2024 (arXiv:2402.12325)", "Classic HMXB Regge anchor; warm-corona caveat drops spin to <=0.1."),
        ("M33 X-7", "xrb_hmxb", "N/A", 15.65, 1.45, 1.45, 70.0, 6.9, 6.9, "O7-8III_supergiant", 3.453014, 0.000020, 0.0185, 0.0077, 840.0, True, 0.84, "1sigma", "Orosz+2007 (Nature 449:872); Liu+2008/2010 (arXiv:0803.1834v3); Ramachandran+2022 (arXiv:2208.07773)", "Eclipsing HMXB; Ramachandran+2022 revised M_BH=11.4 Msun, M_comp=38 Msun."),
        ("LMC X-1", "xrb_hmxb", "N/A", 10.91, 1.41, 1.41, 31.79, 3.48, 3.48, "O7III_giant", 3.90917, 0.00005, 0.0, 0.025, 48.1, True, 0.92, "1sigma", "Orosz+2009 (arXiv:0810.3447); Gou+2009 (arXiv:0901.0920)", "Circular HMXB in LMC; spin 0.92+0.05/-0.07 (1sigma)."),
        ("GRS 1915+105", "xrb_lmxb", "N/A", 12.4, 2.0, 1.8, 0.47, 0.27, 0.27, "K_giant", 33.85, 0.16, 0.0, 0.05, 8.6, True, 0.95, "3sigma_lower_limit", "Reid+2014 (arXiv:1409.2453); McClintock+2006 (astro-ph/0606076); Steeghs+2013", "Old Galactic microquasar (3-5 Gyr), near-maximal spin."),
        ("GRO J1655-40", "xrb_lmxb", "N/A", 6.3, 0.5, 0.5, 2.34, 0.12, 0.12, "F6IV_subgiant", 2.62168, 0.00014, 0.0, 0.02, 3.2, True, 0.70, "90pct", "Greene+2001; Willems+2005; Shafee+2006 (astro-ph/0508302)", "LMXB benchmark; CF a*=0.70+/-0.10 vs Fe-Kalpha >0.90."),
    ]
    for tup in xrb_bin:
        (nm, bcls, sid, mbh, mbhp, mbhm, mc, mcp, mcm, ccls, P, Pe, ecc, ecce, dkpc, sm, sf, scl, src, note) = tup
        rows.append({
            "name": nm,
            "binary_class": bcls,
            "gaia_dr4_source_id": sid,
            "mass_bh_msun": mbh,
            "mass_bh_err_plus": mbhp,
            "mass_bh_err_minus": mbhm,
            "mass_comp_msun": mc,
            "mass_comp_err_plus": mcp,
            "mass_comp_err_minus": mcm,
            "comp_type": ccls,
            "period_days": P,
            "period_err_days": Pe,
            "eccentricity": ecc,
            "eccentricity_err": ecce,
            "distance_kpc": dkpc,
            "spin_measured": sm,
            "spin_fiducial": sf,
            "spin_cl": scl,
            "primary_source": src,
            "notes": note,
        })

    df = pd.DataFrame(rows)
    out_csv = DATA_DIR / "binaries" / "gaia_dr4_and_xrb_binaries.csv"
    out_json = DATA_DIR / "binaries" / "gaia_dr4_and_xrb_binaries.json"
    df.to_csv(out_csv, index=False)
    out_json.write_text(json.dumps(rows, indent=2), encoding="utf-8")
    return df


def build_unified_lvk_bbh() -> pd.DataFrame:
    """
    Build a deduplicated, schema-validated unified BBH table (m1, m2 >= 3.0 Msun)
    strictly from the downloaded GWOSC CSVs (GWTC-1, GWTC-2.1, GWTC-3) and
    MD5-verified Zenodo PESummaryTable HDF5s (GWTC-4.1, GWTC-5.0, GWTC-6.0).
    GWTC-2.1 supersedes GWTC-1 on all 10 O1/O2 BBHs; GWTC-4.1 supersedes GWTC-4.0.
    """
    lvk_dir = DATA_DIR / "lvk"
    records: list[dict[str, Any]] = []
    seen: set[str] = set()

    # 1. O1-O3b via GWOSC CSVs (prefer GWTC-2.1 over GWTC-1 for O1/O2 BBH reanalyses)
    for cat_name, fname in [
        ("GWTC-2.1-confident", "gwosc_gwtc-2p1-confident.csv"),
        ("GWTC-3-confident", "gwosc_gwtc-3-confident.csv"),
        ("GWTC-1-confident", "gwosc_gwtc-1-confident.csv"),
    ]:
        df = pd.read_csv(lvk_dir / fname)
        for _, r in df.iterrows():
            nm = str(r["commonName"])
            if nm in seen:
                continue
            m1 = float(r["mass_1_source"])
            m2 = float(r["mass_2_source"])
            if not (m1 >= 3.0 and m2 >= 3.0):
                continue
            seen.add(nm)
            records.append({
                "event_name": nm,
                "catalog": cat_name,
                "observing_run": "O1-O3a" if "2.1" in cat_name else ("O3b" if "3" in cat_name else "O1-O2"),
                "waveform_key": "GWOSC_default_PE",
                "mass_1_source": m1,
                "mass_1_source_lower": float(r["mass_1_source_lower"]),
                "mass_1_source_upper": float(r["mass_1_source_upper"]),
                "mass_2_source": m2,
                "mass_2_source_lower": float(r["mass_2_source_lower"]),
                "mass_2_source_upper": float(r["mass_2_source_upper"]),
                "final_mass_source": float(r["final_mass_source"]),
                "final_mass_source_lower": float(r["final_mass_source_lower"]),
                "final_mass_source_upper": float(r["final_mass_source_upper"]),
                "chi_eff": float(r["chi_eff"]),
                "chi_eff_lower": float(r["chi_eff_lower"]),
                "chi_eff_upper": float(r["chi_eff_upper"]),
                "has_final_spin": False,
                "final_spin": -1.0,  # sentinel when has_final_spin=False (GWOSC v1 CSV omits final_spin)
                "final_spin_lower": 0.0,
                "final_spin_upper": 0.0,
                "redshift": float(r["redshift"]),
                "redshift_lower": float(r["redshift_lower"]),
                "redshift_upper": float(r["redshift_upper"]),
                "snr": float(r["network_matched_filter_snr"]),
            })

    # 2. O4a/O4b/O4c via Zenodo PESummaryTable HDF5 (GWTC-4.1 supersedes GWTC-4.0)
    # Note: In GWTC-4.1 (2 new events) and GWTC-5.0 (103 events), C00:SEOBNRv5PHM omits
    # remnant fits (final_mass/final_spin masked), whereas C00:IMRPhenomXPHM-SpinTaylor
    # and C00:Mixed provide full remnant posteriors. Prefer unmasked official waveforms!
    wf_priority = [
        "C00:Mixed+XO4a",
        "C01:Mixed",
        "C00:Mixed:Bilby",
        "C00:Mixed",
        "C00:IMRPhenomXPHM-SpinTaylor",
        "C00:IMRPhenomXPHM-SpinTaylor:Bilby",
        "C00:IMRPhenomXPNR",
        "C00:IMRPhenomXPNR:Bilby",
        "C00:SEOBNRv5PHM:Bilby",
        "C00:SEOBNRv5PHM",
    ]
    for cat_name, run_lbl, fname in [
        ("GWTC-4.1", "O4a", "IGWN-GWTC4p1-18965dda8_5-PESummaryTable.hdf5"),
        ("GWTC-5.0", "O4b", "IGWN-GWTC5p0-29ebe06b7_25-PESummaryTable.hdf5"),
        ("GWTC-6.0", "O4c", "IGWN-GWTC6p0-31a88669f_20-PESummaryTable.hdf5"),
    ]:
        with h5py.File(lvk_dir / fname, "r") as f:
            d = f["summary_info"][:]
        df = pd.DataFrame({
            c: [x.decode() if isinstance(x, bytes) else x for x in d[c]]
            for c in d.dtype.names
        })
        for ev_name, g in df.groupby("gw_name", sort=True):
            if ev_name in seen:
                continue
            chosen = None
            for wk in wf_priority:
                sub = g[g["result_samples_key"] == wk]
                if len(sub) > 0:
                    chosen = sub.iloc[0]
                    break
            if chosen is None:
                chosen = g.iloc[0]
            m1 = float(chosen["mass_1_source_median"])
            m2 = float(chosen["mass_2_source_median"])
            if not (m1 >= 3.0 and m2 >= 3.0):
                continue
            seen.add(ev_name)
            fs_masked = bool(chosen["final_spin_median.mask"]) if "final_spin_median.mask" in chosen else False
            fm_masked = bool(chosen["final_mass_source_median.mask"]) if "final_mass_source_median.mask" in chosen else False
            snr_masked = bool(chosen["network_matched_filter_snr_median.mask"]) if "network_matched_filter_snr_median.mask" in chosen else False
            records.append({
                "event_name": ev_name,
                "catalog": cat_name,
                "observing_run": run_lbl,
                "waveform_key": str(chosen["result_samples_key"]),
                "mass_1_source": m1,
                "mass_1_source_lower": float(chosen["mass_1_source_lower"]),
                "mass_1_source_upper": float(chosen["mass_1_source_upper"]),
                "mass_2_source": m2,
                "mass_2_source_lower": float(chosen["mass_2_source_lower"]),
                "mass_2_source_upper": float(chosen["mass_2_source_upper"]),
                "final_mass_source": -1.0 if fm_masked else float(chosen["final_mass_source_median"]),
                "final_mass_source_lower": 0.0 if fm_masked else float(chosen["final_mass_source_lower"]),
                "final_mass_source_upper": 0.0 if fm_masked else float(chosen["final_mass_source_upper"]),
                "chi_eff": float(chosen["chi_eff_median"]),
                "chi_eff_lower": float(chosen["chi_eff_lower"]),
                "chi_eff_upper": float(chosen["chi_eff_upper"]),
                "has_final_spin": not fs_masked,
                "final_spin": -1.0 if fs_masked else float(chosen["final_spin_median"]),
                "final_spin_lower": 0.0 if fs_masked else float(chosen["final_spin_lower"]),
                "final_spin_upper": 0.0 if fs_masked else float(chosen["final_spin_upper"]),
                "redshift": float(chosen["redshift_median"]),
                "redshift_lower": float(chosen["redshift_lower"]),
                "redshift_upper": float(chosen["redshift_upper"]),
                "snr": -1.0 if snr_masked else float(chosen["network_matched_filter_snr_median"]),
            })

    out_df = pd.DataFrame(records).sort_values(["catalog", "event_name"]).reset_index(drop=True)
    out_csv = lvk_dir / "lvk_gwtc_unified_bbh.csv"
    out_df.to_csv(out_csv, index=False)
    return out_df


def build_manifest() -> dict[str, Any]:
    """Generate complete SHA-256 manifest.json for every file in data/."""
    source_meta: dict[str, dict[str, str]] = {
        "lvk/IGWN-GWTC4p0-38214bd95_724-PESummaryTable.hdf5": {
            "source_type": "raw_zenodo_official",
            "doi_or_arxiv": "DOI:10.5281/zenodo.17602505",
            "url": "https://zenodo.org/api/records/17602505/files/IGWN-GWTC4p0-38214bd95_724-PESummaryTable.hdf5/content",
            "description": "LVK GWTC-4.0 (O4a) official Parameter Estimation Summary Table HDF5 (86 events, 372 waveform rows).",
        },
        "lvk/IGWN-GWTC4p1-18965dda8_5-PESummaryTable.hdf5": {
            "source_type": "raw_zenodo_official",
            "doi_or_arxiv": "DOI:10.5281/zenodo.20275769",
            "url": "https://zenodo.org/api/records/20275769/files/IGWN-GWTC4p1-18965dda8_5-PESummaryTable.hdf5/content",
            "description": "LVK GWTC-4.1 (O4a updated) official PE Summary Table HDF5 (88 events, 379 waveform rows; supersedes GWTC-4.0).",
        },
        "lvk/IGWN-GWTC5p0-29ebe06b7_25-PESummaryTable.hdf5": {
            "source_type": "raw_zenodo_official",
            "doi_or_arxiv": "DOI:10.5281/zenodo.20348005",
            "url": "https://zenodo.org/api/records/20348005/files/IGWN-GWTC5p0-29ebe06b7_25-PESummaryTable.hdf5/content",
            "description": "LVK GWTC-5.0 (O4b) official PE Summary Table HDF5 (104 events, 373 waveform rows).",
        },
        "lvk/IGWN-GWTC6p0-31a88669f_20-PESummaryTable.hdf5": {
            "source_type": "raw_zenodo_official",
            "doi_or_arxiv": "DOI:10.5281/zenodo.24406113",
            "url": "https://zenodo.org/api/records/24406113/files/IGWN-GWTC6p0-31a88669f_20-PESummaryTable.hdf5/content",
            "description": "LVK GWTC-6.0 (O4c, Nov 20 2026) official PE Summary Table HDF5 (68 events, 345 waveform rows).",
        },
        "lvk/gwosc_gwtc-1-confident.csv": {
            "source_type": "raw_gwosc_official",
            "doi_or_arxiv": "arXiv:1811.12907",
            "url": "https://gwosc.org/eventapi/csv/GWTC-1-confident/",
            "description": "GWOSC official CSV for GWTC-1-confident (O1/O2, 11 events).",
        },
        "lvk/gwosc_gwtc-2p1-confident.csv": {
            "source_type": "raw_gwosc_official",
            "doi_or_arxiv": "arXiv:2108.01045",
            "url": "https://gwosc.org/eventapi/csv/GWTC-2.1-confident/",
            "description": "GWOSC official CSV for GWTC-2.1-confident (O1/O2/O3a, 54 events).",
        },
        "lvk/gwosc_gwtc-3-confident.csv": {
            "source_type": "raw_gwosc_official",
            "doi_or_arxiv": "arXiv:2111.03606",
            "url": "https://gwosc.org/eventapi/csv/GWTC-3-confident/",
            "description": "GWOSC official CSV for GWTC-3-confident (O3b, 35 events).",
        },
        "lvk/gwosc_o4_discovery_papers.csv": {
            "source_type": "raw_gwosc_official",
            "doi_or_arxiv": "arXiv:2507.08219+",
            "url": "https://gwosc.org/eventapi/csv/O4_Discovery_Papers/",
            "description": "GWOSC official CSV for O4 Discovery Papers (8 landmark events including GW231123, GW241011, GW241110).",
        },
        "lvk/lvk_gwtc_unified_bbh.csv": {
            "source_type": "derived_from_raw_lvk",
            "doi_or_arxiv": "GWTC-1/2.1/3/4.1/5.0/6.0",
            "url": "local://seat-1/build_curated_catalogs.py",
            "description": "Deduplicated unified confirmed BBH merger table (m1,m2>=3 Msun; 340 unique BBHs across O1-O4c; 257 O4 BBHs with final_spin).",
        },
        "xray_bh/draghis2025_BH_XBs_NuSTAR_reflection.csv": {
            "source_type": "raw_zenodo_official",
            "doi_or_arxiv": "DOI:10.5281/zenodo.15801174; arXiv:2506.12121; arXiv:2311.16225",
            "url": "https://zenodo.org/api/records/15801174/files/BH_XBs_NuSTAR_reflection_results_formatted.csv/content",
            "description": "Draghis+ 2024/2025 uniform NuSTAR relativistic reflection MCMC catalog (245 observations across 36 accreting BH XRBs).",
        },
        "xray_bh/draghis2025_README.txt": {
            "source_type": "raw_zenodo_official",
            "doi_or_arxiv": "DOI:10.5281/zenodo.15801174",
            "url": "https://zenodo.org/api/records/15801174/files/README/content",
            "description": "Official README & column definitions for Draghis+ 2025 NuSTAR reflection table.",
        },
        "xray_bh/xrb_anchor_spins.csv": {
            "source_type": "curated_primary_literature",
            "doi_or_arxiv": "arXiv:2102.09091; 2102.09093; 2402.12325; 0803.1834; 2208.07773; 0810.3447; 0901.0920; 1409.2453; 2011.08948; 2412.03655",
            "url": "local://seat-1/build_curated_catalogs.py",
            "description": "Primary-source-verified dynamically confirmed BH XRB mass+spin anchor table (15 entries = 12 unique BHs + 3 explicit systematic variants).",
        },
        "xray_bh/xrb_anchor_spins.json": {
            "source_type": "curated_primary_literature",
            "doi_or_arxiv": "same_as_csv",
            "url": "local://seat-1/build_curated_catalogs.py",
            "description": "JSON twin of xrb_anchor_spins.csv.",
        },
        "xray_bh/reynolds2021_smbh_spins.csv": {
            "source_type": "curated_primary_literature",
            "doi_or_arxiv": "arXiv:2011.08948 (ARA&A 59:117, Table 1)",
            "url": "https://arxiv.org/e-print/2011.08948",
            "description": "32 AGN/SMBH X-ray reflection spin measurements with published masses transcribed verbatim from Reynolds 2021 Table 1.",
        },
        "xray_bh/reynolds2021_smbh_spins.json": {
            "source_type": "curated_primary_literature",
            "doi_or_arxiv": "arXiv:2011.08948",
            "url": "https://arxiv.org/e-print/2011.08948",
            "description": "JSON twin of reynolds2021_smbh_spins.csv.",
        },
        "eht/eht_m87_sgra_bounds.csv": {
            "source_type": "curated_primary_literature",
            "doi_or_arxiv": "arXiv:1906.11243; 1904.09242; 2310.09015; 2112.07478; 2311.08680; 2311.09478; 2008.11734",
            "url": "local://seat-1/build_curated_catalogs.py",
            "description": "Primary-source-verified EHT + GRAVITY + VLBI + S-star mass/spin constraints for M87* and Sgr A* (4 entries documenting systematic tensions).",
        },
        "eht/eht_m87_sgra_bounds.json": {
            "source_type": "curated_primary_literature",
            "doi_or_arxiv": "same_as_csv",
            "url": "local://seat-1/build_curated_catalogs.py",
            "description": "JSON twin of eht_m87_sgra_bounds.csv.",
        },
        "binaries/gaia_dr4_and_xrb_binaries.csv": {
            "source_type": "curated_primary_literature",
            "doi_or_arxiv": "arXiv:2612.04279 (Table 1); 2209.06833; 2302.07880; 2404.10486; 2102.09091; 0810.3447; 1409.2453",
            "url": "https://arxiv.org/e-print/2612.04279",
            "description": "All 26 Gaia DR4 solid dormant BH binaries (Gaia BH1-BH26) + 5 classic spinning X-ray BH binaries (31 total).",
        },
        "binaries/gaia_dr4_and_xrb_binaries.json": {
            "source_type": "curated_primary_literature",
            "doi_or_arxiv": "same_as_csv",
            "url": "https://arxiv.org/e-print/2612.04279",
            "description": "JSON twin of gaia_dr4_and_xrb_binaries.csv.",
        },
    }

    entries = []
    total_bytes = 0
    for p in sorted(DATA_DIR.rglob("*")):
        if not p.is_file() or p.name == "manifest.json":
            continue
        rel = p.relative_to(DATA_DIR).as_posix()
        sz = p.stat().st_size
        total_bytes += sz
        meta = source_meta.get(rel, {
            "source_type": "unclassified",
            "doi_or_arxiv": "unknown",
            "url": "unknown",
            "description": "",
        })
        entries.append({
            "relpath": rel,
            "bytes": sz,
            "mb": round(sz / (1024 * 1024), 6),
            "sha256": sha256_file(p),
            **meta,
        })

    manifest = {
        "schema_version": "1.0.0",
        "topic": "N2: Black Hole Superradiance Gravitational Atoms & Gravitational Auger Effect (arXiv:2611.18833)",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "disk_cap_gb": 1.5,
        "total_files": len(entries),
        "total_bytes": total_bytes,
        "total_mb": round(total_bytes / (1024 * 1024), 6),
        "files": entries,
    }
    mpath = DATA_DIR / "manifest.json"
    mpath.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    return manifest


def main() -> None:
    xrb = build_xrb_anchor_spins()
    smbh = build_reynolds2021_smbh_spins()
    eht = build_eht_bounds()
    bins = build_binaries_catalog()
    lvk = build_unified_lvk_bbh()
    manifest = build_manifest()
    m_sha = sha256_file(DATA_DIR / "manifest.json")

    print(f"Built xrb_anchor_spins:        {len(xrb)} rows (fiducial={int(xrb['is_fiducial'].sum())})")
    print(f"Built reynolds2021_smbh_spins: {len(smbh)} rows")
    print(f"Built eht_m87_sgra_bounds:     {len(eht)} rows")
    print(f"Built gaia_dr4_and_xrb_bins:   {len(bins)} rows (Gaia DR4={int((bins['binary_class']=='gaia_dr4_dormant_bh').sum())}, XRB={int((bins['binary_class']!='gaia_dr4_dormant_bh').sum())})")
    print(f"Built lvk_gwtc_unified_bbh:    {len(lvk)} unique BBHs (with final_spin={int(lvk['has_final_spin'].sum())})")
    print(f"Manifest written: {manifest['total_files']} files, {manifest['total_mb']:.4f} MB ({manifest['total_bytes']} bytes)")
    print(f"Manifest SHA-256: {m_sha}")


if __name__ == "__main__":
    main()
