#!/usr/bin/env python3
"""
Seat N3-1 Wave 2 Script 2: Gaia eDR3 (8,600 Massive WDs) + O'Brien+2024 (1,078 40pc WDs)
Composition, Q-Branch & 3D Galactocentric Kinematic Enrichment.

Outputs:
  - Updates data/manifest.json additively with gentilefusillo2021_gaia_edr3_massive_wd_pm.tsv
  - Exports seat-1/wave2_gaia_wd_enriched.json (strict RFC-8259 JSON, zero NaN/Inf)

Hardware: CPU-only, 2 threads max, RAM < 2 GB, ZERO GPU.
"""

from __future__ import annotations

import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "2"

import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord, Galactocentric
import astropy.units as u
from scipy import stats

SEAT1_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SEAT1_DIR.parent
sys.path.insert(0, str(SEAT1_DIR))

import aqn_data_loader as dl  # noqa: E402

# Galactocentric reference frame (GRAVITY 2019 + Schoenrich+2010; locked to Seat 3 R_sun=8.2 kpc)
R_SUN_KPC = 8.2
Z_SUN_KPC = 0.025
U_SUN_KMS = 11.1
V_SUN_TOT_KMS = 244.48  # v_LSR (232.24) + V_pec (12.24)
W_SUN_KMS = 7.25
SIGMA_RV_MARGIN_KMS = 40.0


def clean_json(obj: Any) -> Any:
    if isinstance(obj, dict):
        return {str(k): clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        v = float(obj)
        return v if math.isfinite(v) else None
    if obj is None or isinstance(obj, str):
        return obj
    return str(obj)


def assert_strict_rfc8259(path: Path) -> None:
    def _bad(c: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant in {path}: {c}")

    with open(path, "r", encoding="utf-8") as f:
        json.loads(f.read(), parse_constant=_bad)


def update_manifest_with_pm() -> str:
    """Additively register gentilefusillo2021_gaia_edr3_massive_wd_pm.tsv in data/manifest.json."""
    pm_path = dl.DATA_DIR / "whitedwarfs" / "gentilefusillo2021_gaia_edr3_massive_wd_pm.tsv"
    if not pm_path.exists():
        raise FileNotFoundError(f"Missing PM table: {pm_path}")

    df_pm, _ = dl._read_vizier_tsv(pm_path)
    for c in ["PM", "e_PM", "pmRA", "e_pmRA", "pmDE", "e_pmDE"]:
        df_pm[c] = pd.to_numeric(df_pm[c], errors="coerce")
    nan_map = {c: int(df_pm[c].isna().sum()) for c in ["WDJname", "GaiaEDR3", "pmRA", "e_pmRA", "pmDE", "e_pmDE"]}
    if any(v > 0 for v in nan_map.values()):
        raise ValueError(f"Unexpected NaNs in GF21 PM table: {nan_map}")
    if len(df_pm) != 8600:
        raise ValueError(f"Expected 8600 rows in GF21 PM table, got {len(df_pm)}")

    with open(dl.MANIFEST_PATH, "r", encoding="utf-8") as f:
        manifest = json.load(f)

    pm_entry = {
        "id": "gentilefusillo2021_gaia_edr3_massive_wd_pm",
        "pillar": "D_Gaia_WhiteDwarfs",
        "relpath": "whitedwarfs/gentilefusillo2021_gaia_edr3_massive_wd_pm.tsv",
        "size_bytes": int(pm_path.stat().st_size),
        "size_mb": round(pm_path.stat().st_size / 1e6, 4),
        "sha256": dl.sha256_file(pm_path),
        "rows": int(len(df_pm)),
        "cols": int(len(df_pm.columns)),
        "required_nonnull_verified": nan_map,
        "citation": "Gentile Fusillo et al. 2021, MNRAS 508, 3877 (arXiv:2106.07669; VizieR J/MNRAS/508/3877/maincat)",
        "source_url": "http://vizier.china-vo.org/viz-bin/asu-tsv?-source=J/MNRAS/508/3877/maincat&Pwd=%3E0.75&MassH=%3E%3D0.95&RPlx=%3E10&-out=WDJname,GaiaEDR3,PM,e_PM,pmRA,e_pmRA,pmDE,e_pmDE&-out.max=unlimited",
        "query_filter": "Wave-2 lightweight proper-motion supplement matched 1-to-1 to the exact 8,600 massive Gaia eDR3 WDs",
    }

    existing_ids = [d["id"] for d in manifest["datasets"]]
    if pm_entry["id"] in existing_ids:
        idx = existing_ids.index(pm_entry["id"])
        manifest["datasets"][idx] = pm_entry
    else:
        manifest["datasets"].append(pm_entry)

    manifest["total_files"] = len(manifest["datasets"])
    manifest["total_bytes"] = int(sum(d["size_bytes"] for d in manifest["datasets"]))
    manifest["total_mb"] = round(manifest["total_bytes"] / 1e6, 4)
    manifest["updated_wave2_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    with open(dl.MANIFEST_PATH, "w", encoding="utf-8", newline="\n") as f:
        json.dump(manifest, f, indent=2)
    assert_strict_rfc8259(dl.MANIFEST_PATH)
    return dl.sha256_file(dl.MANIFEST_PATH)


def calibrate_cooling_age_model(ob: pd.DataFrame) -> Dict[str, Any]:
    """
    Calibrate an empirical massive-WD cooling-age law:
      log10(tau_Gyr) = c0 + c1 * log10(Teff / 1e4 K) + c2 * (Mass - 1.0)
    directly against REAL O'Brien+2024 40pc Gaia DR3 spectroscopic WDs with Mass >= 0.85 M_sun.
    """
    sub = ob[(ob["Mass_Msun"] >= 0.85) & ob["Teff"].notna() & ob["Agec_Gyr"].notna() & (ob["Agec_Gyr"] > 0)].copy()
    x1 = np.log10(sub["Teff"].to_numpy(dtype=float) / 1e4)
    x2 = sub["Mass_Msun"].to_numpy(dtype=float) - 1.0
    y = np.log10(sub["Agec_Gyr"].to_numpy(dtype=float))
    X = np.column_stack([np.ones_like(x1), x1, x2])
    coef, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
    pred = X @ coef
    rms_dex = float(np.sqrt(np.mean((y - pred) ** 2)))
    return {
        "provenance": "[MODEL] log-linear fit calibrated to [REAL] O'Brien+2024 Agec_Gyr (M >= 0.85 Msun)",
        "n_calib_stars": int(len(sub)),
        "c0_intercept": float(coef[0]),
        "c1_log10_Teff_1e4": float(coef[1]),
        "c2_Mass_minus_1": float(coef[2]),
        "rms_residual_dex": rms_dex,
    }


def compute_galactocentric_kinematics(df: pd.DataFrame) -> pd.DataFrame:
    """
    Compute exact 3D Galactocentric positions (R_gc, phi_gc, z_gc) and cylindrical
    velocities (v_R, v_phi, v_z) under zero-RV (v_rad = 0), plus exact analytical
    linear LOS projection sensitivity d(v_R, v_phi, v_z)/dv_rad and astrometric error.
    Convention: v_phi > 0 is prograde Galactic rotation (Sun at v_phi = +244.48 km/s).
    """
    galcen_frame = Galactocentric(
        galcen_distance=R_SUN_KPC * u.kpc,
        z_sun=Z_SUN_KPC * u.kpc,
        galcen_v_sun=[U_SUN_KMS, V_SUN_TOT_KMS, W_SUN_KMS] * (u.km / u.s),
    )

    ra = df["RA_ICRS"].to_numpy(dtype=float)
    dec = df["DE_ICRS"].to_numpy(dtype=float)
    dist = df["dist_pc"].to_numpy(dtype=float)
    pmra = df["pmRA"].to_numpy(dtype=float)
    pmde = df["pmDE"].to_numpy(dtype=float)
    e_pmra = df["e_pmRA"].to_numpy(dtype=float)
    e_pmde = df["e_pmDE"].to_numpy(dtype=float)
    e_plx = df["e_Plx"].to_numpy(dtype=float)
    plx = df["Plx"].to_numpy(dtype=float)

    sc0 = SkyCoord(
        ra=ra * u.deg,
        dec=dec * u.deg,
        distance=dist * u.pc,
        pm_ra_cosdec=pmra * u.mas / u.yr,
        pm_dec=pmde * u.mas / u.yr,
        radial_velocity=np.zeros_like(ra) * u.km / u.s,
        frame="icrs",
    )
    gc0 = sc0.transform_to(galcen_frame)

    # Perturb radial velocity by +1 km/s to obtain exact linear RV Jacobian (n_hat in GC cylindrical basis!)
    sc1 = SkyCoord(
        ra=ra * u.deg,
        dec=dec * u.deg,
        distance=dist * u.pc,
        pm_ra_cosdec=pmra * u.mas / u.yr,
        pm_dec=pmde * u.mas / u.yr,
        radial_velocity=np.ones_like(ra) * u.km / u.s,
        frame="icrs",
    )
    gc1 = sc1.transform_to(galcen_frame)

    # Astropy Galactocentric is right-handed with Sun at (-R_sun, 0, z_sun) and Galactic rotation in +y at the Sun!
    # Therefore cylindrical basis at (x, y):
    #   e_R = (x/R, y/R, 0)
    #   e_phi_prograde = (y/R, -x/R, 0)  <-- check at Sun (-8.2, 0): e_phi_prograde = (0, +1, 0), so v_phi = +244.48 km/s!
    x = gc0.x.to(u.kpc).value
    y = gc0.y.to(u.kpc).value
    z = gc0.z.to(u.kpc).value
    R_gc = np.hypot(x, y)
    phi_gc = np.arctan2(y, x)

    vx0 = gc0.v_x.to(u.km / u.s).value
    vy0 = gc0.v_y.to(u.km / u.s).value
    vz0 = gc0.v_z.to(u.km / u.s).value

    dvx_drv = gc1.v_x.to(u.km / u.s).value - vx0
    dvy_drv = gc1.v_y.to(u.km / u.s).value - vy0
    dvz_drv = gc1.v_z.to(u.km / u.s).value - vz0

    er_x, er_y = x / R_gc, y / R_gc
    ep_x, ep_y = y / R_gc, -x / R_gc  # prograde clockwise as seen from NGP: at (-R,0), ep = (0,+1)

    v_R = er_x * vx0 + er_y * vy0
    v_phi = ep_x * vx0 + ep_y * vy0
    v_z = vz0

    dvR_drv = er_x * dvx_drv + er_y * dvy_drv
    dvphi_drv = ep_x * dvx_drv + ep_y * dvy_drv
    dvz_drv_c = dvz_drv

    # Heliocentric tangential speed & astrometric uncertainty (4.74047 km/s per mas/yr at 1 kpc)
    pm_tot = np.hypot(pmra, pmde)
    v_tan_helio = 4.74047 * pm_tot * (dist / 1000.0)
    rel_d_err = np.abs(e_plx / np.maximum(plx, 1e-6))
    pm_err = np.hypot(e_pmra, e_pmde)
    e_v_tan_astrom = 4.74047 * (dist / 1000.0) * np.hypot(pm_err, pm_tot * rel_d_err)

    out = df.copy()
    out["R_gc_kpc"] = R_gc
    out["phi_gc_rad"] = phi_gc
    out["z_gc_kpc"] = z
    out["v_R_zeroRV_kms"] = v_R
    out["v_phi_zeroRV_kms"] = v_phi
    out["v_z_zeroRV_kms"] = v_z
    out["v_tot_zeroRV_kms"] = np.sqrt(v_R ** 2 + v_phi ** 2 + v_z ** 2)
    out["L_z_zeroRV_kpc_kms"] = R_gc * v_phi
    out["dvR_dvrad"] = dvR_drv
    out["dvphi_dvrad"] = dvphi_drv
    out["dvz_dvrad"] = dvz_drv_c
    out["e_v_phi_RV40_kms"] = np.abs(dvphi_drv) * SIGMA_RV_MARGIN_KMS
    out["v_tan_helio_kms"] = v_tan_helio
    out["e_v_tan_astrom_kms"] = e_v_tan_astrom
    return out


def main() -> None:
    manifest_sha = update_manifest_with_pm()
    print(f"[PASS] Updated data/manifest.json with GF21 PM table | sha256={manifest_sha}", flush=True)

    gf = dl.load_gf21_massive_wds()
    pm_path = dl.DATA_DIR / "whitedwarfs" / "gentilefusillo2021_gaia_edr3_massive_wd_pm.tsv"
    df_pm, _ = dl._read_vizier_tsv(pm_path)
    for c in ["PM", "e_PM", "pmRA", "e_pmRA", "pmDE", "e_pmDE"]:
        df_pm[c] = pd.to_numeric(df_pm[c], errors="coerce")

    # Exact 1-to-1 join on GaiaEDR3
    gf = gf.merge(df_pm[["GaiaEDR3", "PM", "e_PM", "pmRA", "e_pmRA", "pmDE", "e_pmDE"]], on="GaiaEDR3", how="inner")
    assert len(gf) == 8600, f"Merge mismatch: got {len(gf)} != 8600"

    # Cross-match against O'Brien+2024 40pc Gaia DR3 spectroscopic WD sample (Gaia eDR3/DR3 source_id identical)
    ob = dl.load_obrien2024_40pc_wds()
    ob_sub = ob[["GaiaDR3", "SpType", "Comp", "Mass_Msun", "Massc_Msun", "Agec_Gyr"]].rename(
        columns={
            "GaiaDR3": "GaiaEDR3",
            "SpType": "OB24_SpType",
            "Comp": "OB24_Comp",
            "Mass_Msun": "OB24_Mass_Msun",
            "Massc_Msun": "OB24_Massc_Msun",
            "Agec_Gyr": "OB24_Agec_Gyr",
        }
    )
    gf = gf.merge(ob_sub, on="GaiaEDR3", how="left")

    # Calibrate empirical massive-WD cooling age law on O'Brien+2024 real cooling ages
    age_cal = calibrate_cooling_age_model(ob)
    log10_tau = (
        age_cal["c0_intercept"]
        + age_cal["c1_log10_Teff_1e4"] * np.log10(np.maximum(gf["TeffH"].to_numpy(dtype=float), 2000.0) / 1e4)
        + age_cal["c2_Mass_minus_1"] * (gf["MassH"].to_numpy(dtype=float) - 1.0)
    )
    gf["tau_cool_est_Gyr"] = np.clip(10.0 ** log10_tau, 0.005, 13.5)

    # 3D Galactocentric kinematics
    gf = compute_galactocentric_kinematics(gf)

    # Sanity check: thin-disk peak of v_phi should be ~ +225..245 km/s!
    med_vphi = float(gf["v_phi_zeroRV_kms"].median())
    print(f"Median v_phi_zeroRV across 8,600 massive WDs = {med_vphi:+.2f} km/s (expected ~ +220..240 km/s)", flush=True)
    assert 190.0 < med_vphi < 260.0, f"Sign/frame error in v_phi: median={med_vphi}"

    # Composition stratification (strictly honoring Seat 4 Front 3D!)
    m = gf["MassH"].to_numpy(dtype=float)
    gf["comp_stratum"] = np.where(
        m < 1.05,
        "CO_canonical_0p95_1p05",
        np.where(m < 1.20, "ONe_or_COmerger_1p05_1p20", "ultra_massive_ge_1p20"),
    )

    # Q-branch cooling-halt flag (Cheng+2019; Bedard, Blouin & Cheng 2024, arXiv:2409.04419v1)
    gmag = gf["GMAG"].to_numpy(dtype=float)
    bprp = gf["BP-RP"].to_numpy(dtype=float)
    teff = gf["TeffH"].to_numpy(dtype=float)
    gf["on_Q_branch_CMD"] = (
        (m >= 1.05) & (m <= 1.26) & (gmag >= 12.8) & (gmag <= 14.0) & (bprp >= -0.10) & (bprp <= 0.40)
    )
    gf["in_Q_branch_mass_Teff"] = (m >= 1.08) & (m <= 1.23) & (teff >= 6500.0) & (teff <= 14500.0)

    # Kinematic population classification
    vphi = gf["v_phi_zeroRV_kms"].to_numpy(dtype=float)
    vz = gf["v_z_zeroRV_kms"].to_numpy(dtype=float)
    vr = gf["v_R_zeroRV_kms"].to_numpy(dtype=float)
    low_rv_sens = np.abs(gf["dvphi_dvrad"].to_numpy(dtype=float)) < 0.40
    gf["low_RV_vphi_sensitivity"] = low_rv_sens
    gf["kin_class"] = np.where(
        vphi < 80.0,
        "plunging_or_halo",
        np.where((vphi >= 180.0) & (np.abs(vz) < 45.0) & (np.abs(vr) < 80.0), "thin_disk_prograde", "thick_disk"),
    )

    # First-look quantitative diagnostic of Seat 3's Cheapest Kill-Test (plunging vs circular cooling age!)
    tomography_checks: Dict[str, Any] = {}
    for sname, smask in [
        ("CO_canonical_0p95_1p05", m < 1.05),
        ("ONe_or_COmerger_1p05_1p20", (m >= 1.05) & (m < 1.20)),
        ("ultra_massive_ge_1p20", m >= 1.20),
        ("ultra_massive_ge_1p20_nonQ", (m >= 1.20) & (~gf["on_Q_branch_CMD"].to_numpy())),
    ]:
        sub = gf[smask]
        sub_lo = sub[sub["low_RV_vphi_sensitivity"]]
        plung = sub[sub["v_phi_zeroRV_kms"] < 80.0]
        circ = sub[sub["v_phi_zeroRV_kms"] >= 200.0]
        plung_lo = sub_lo[sub_lo["v_phi_zeroRV_kms"] < 80.0]
        circ_lo = sub_lo[sub_lo["v_phi_zeroRV_kms"] >= 200.0]

        def _welch(a: pd.Series, b: pd.Series) -> Dict[str, Any]:
            if len(a) < 5 or len(b) < 5:
                return {"n_lo": int(len(a)), "n_hi": int(len(b)), "welch_t": None, "p_val": None}
            t_stat, p_val = stats.ttest_ind(a.to_numpy(dtype=float), b.to_numpy(dtype=float), equal_var=False)
            return {
                "n_lo": int(len(a)),
                "n_hi": int(len(b)),
                "mean_lo": float(a.mean()),
                "med_lo": float(a.median()),
                "mean_hi": float(b.mean()),
                "med_hi": float(b.median()),
                "welch_t": float(t_stat),
                "p_val": float(p_val),
            }

        thick_or_halo = sub[sub["v_phi_zeroRV_kms"] < 180.0]
        thick_or_halo_lo = sub_lo[sub_lo["v_phi_zeroRV_kms"] < 180.0]
        tomography_checks[sname] = {
            "vphi_lt80_vs_ge200_tau_Gyr": _welch(plung["tau_cool_est_Gyr"], circ["tau_cool_est_Gyr"]),
            "vphi_lt80_vs_ge200_lowRV_tau_Gyr": _welch(plung_lo["tau_cool_est_Gyr"], circ_lo["tau_cool_est_Gyr"]),
            "vphi_lt180_vs_ge200_tau_Gyr": _welch(thick_or_halo["tau_cool_est_Gyr"], circ["tau_cool_est_Gyr"]),
            "vphi_lt180_vs_ge200_lowRV_tau_Gyr": _welch(thick_or_halo_lo["tau_cool_est_Gyr"], circ_lo["tau_cool_est_Gyr"]),
            "vphi_lt180_vs_ge200_TeffH_K": _welch(thick_or_halo["TeffH"], circ["TeffH"]),
        }

    # Build compact, strict RFC-8259 JSON for Seat 2, Seat 3, Seat 4 consumption
    export_cols = [
        "WDJname", "GaiaEDR3", "RA_ICRS", "DE_ICRS", "GLON", "GLAT",
        "Plx", "e_Plx", "RPlx", "Pwd", "RUWE", "dist_pc",
        "PM", "e_PM", "pmRA", "e_pmRA", "pmDE", "e_pmDE",
        "Gmag", "GMAG", "BP-RP", "meanAV",
        "TeffH", "e_TeffH", "loggH", "e_loggH", "MassH", "e_MassH",
        "TeffHe", "MassHe", "Massmix",
        "R_gc_kpc", "z_gc_kpc", "v_R_zeroRV_kms", "v_phi_zeroRV_kms", "v_z_zeroRV_kms",
        "v_tot_zeroRV_kms", "L_z_zeroRV_kpc_kms", "dvR_dvrad", "dvphi_dvrad", "dvz_dvrad",
        "e_v_phi_RV40_kms", "v_tan_helio_kms", "e_v_tan_astrom_kms",
        "tau_cool_est_Gyr", "comp_stratum", "on_Q_branch_CMD", "in_Q_branch_mass_Teff",
        "kin_class", "low_RV_vphi_sensitivity",
        "OB24_SpType", "OB24_Comp", "OB24_Agec_Gyr",
    ]
    # Compact columnar representation keeps 8,600-star JSON crisp (~4-5 MB) and super fast to load in numpy/pandas!
    columns_dict = {col: gf[col].tolist() for col in export_cols}

    # Also include the 43 massive (>= 0.95 M_sun) volume-complete 40 pc O'Brien+2024 spectroscopic WDs
    ob_mass = ob[ob["Mass_Msun"] >= 0.95].copy()
    ob40_summary = {
        "n_total_40pc": int(len(ob)),
        "n_massive_ge_0p95": int(len(ob_mass)),
        "n_CO_0p95_1p05": int(((ob_mass["Mass_Msun"] >= 0.95) & (ob_mass["Mass_Msun"] < 1.05)).sum()),
        "n_ONe_ge_1p05": int((ob_mass["Mass_Msun"] >= 1.05).sum()),
        "n_matched_in_GF21_8600": int(gf["OB24_SpType"].notna().sum()),
        "massive_40pc_SpType_counts": ob_mass["SpType"].value_counts().to_dict(),
        "massive_40pc_Agec_median_Gyr": float(ob_mass["Agec_Gyr"].median()),
        "massive_40pc_Agec_max_Gyr": float(ob_mass["Agec_Gyr"].max()),
        "massive_40pc_records": ob_mass[
            ["Name", "GaiaDR3", "dist_pc", "SpType", "Comp", "Teff", "logg", "Mass_Msun", "Massc_Msun", "Agec_Gyr"]
        ].to_dict(orient="records"),
    }

    summary = {
        "n_gf21_massive_wds": int(len(gf)),
        "selection_cuts": "Pwd > 0.75, MassH >= 0.95 M_sun, RPlx = Plx/e_Plx > 10",
        "composition_strata_counts": gf["comp_stratum"].value_counts().to_dict(),
        "kinematic_class_counts": gf["kin_class"].value_counts().to_dict(),
        "n_on_Q_branch_CMD": int(gf["on_Q_branch_CMD"].sum()),
        "n_in_Q_branch_mass_Teff": int(gf["in_Q_branch_mass_Teff"].sum()),
        "n_low_RV_vphi_sensitivity_abs_nphi_lt_0p4": int(gf["low_RV_vphi_sensitivity"].sum()),
        "n_plunging_or_halo_total": int((gf["v_phi_zeroRV_kms"] < 80.0).sum()),
        "n_plunging_or_halo_low_RV_sens": int(((gf["v_phi_zeroRV_kms"] < 80.0) & gf["low_RV_vphi_sensitivity"]).sum()),
        "n_retrograde_vphi_lt_0": int((gf["v_phi_zeroRV_kms"] < 0.0).sum()),
        "v_phi_zeroRV_percentiles_p05_p50_p95_kms": [
            float(gf["v_phi_zeroRV_kms"].quantile(0.05)),
            float(gf["v_phi_zeroRV_kms"].quantile(0.50)),
            float(gf["v_phi_zeroRV_kms"].quantile(0.95)),
        ],
        "tau_cool_est_percentiles_p10_p50_p90_max_Gyr": [
            float(gf["tau_cool_est_Gyr"].quantile(0.10)),
            float(gf["tau_cool_est_Gyr"].quantile(0.50)),
            float(gf["tau_cool_est_Gyr"].quantile(0.90)),
            float(gf["tau_cool_est_Gyr"].max()),
        ],
        "first_look_orbital_tomography_checks": tomography_checks,
        "obrien2024_40pc_validation": ob40_summary,
    }

    payload = {
        "schema_version": "2.0",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "provenance": {
            "real_catalogs": [
                {"id": "gf21_massive_wd", "sha256": dl.sha256_file(dl.DATA_DIR / "whitedwarfs" / "gentilefusillo2021_gaia_edr3_massive_wd.tsv")},
                {"id": "gf21_massive_wd_pm", "sha256": dl.sha256_file(pm_path)},
                {"id": "obrien2024_40pc_wd", "sha256": dl.sha256_file(dl.DATA_DIR / "whitedwarfs" / "obrien2024_gaia_dr3_40pc_wd.tsv")},
            ],
            "galactocentric_frame": {
                "R_sun_kpc": R_SUN_KPC,
                "z_sun_kpc": Z_SUN_KPC,
                "v_sun_kms": [U_SUN_KMS, V_SUN_TOT_KMS, W_SUN_KMS],
                "prograde_vphi_sign": "+1 (Sun = +244.48 km/s)",
                "sigma_RV_margin_kms": SIGMA_RV_MARGIN_KMS,
            },
            "cooling_age_calibration": age_cal,
            "Q_branch_reference": "Cheng, Cummings & Menard 2019 (ApJ 886, 100); Bedard, Blouin & Cheng 2024 (arXiv:2409.04419v1)",
        },
        "summary": summary,
        "n_rows": int(len(gf)),
        "columns": columns_dict,
    }

    out_path = SEAT1_DIR / "wave2_gaia_wd_enriched.json"
    with open(out_path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(clean_json(payload), f, allow_nan=False)
    assert_strict_rfc8259(out_path)
    out_sha = dl.sha256_file(out_path)
    print(f"[PASS] Wrote {out_path} ({out_path.stat().st_size/1e6:.3f} MB) | sha256={out_sha}", flush=True)
    print("Summary:", json.dumps(clean_json({k: v for k, v in summary.items() if k != "obrien2024_40pc_validation"}), indent=2), flush=True)
    print("O'Brien 40pc massive validation:", json.dumps(clean_json({k: v for k, v in ob40_summary.items() if k != "massive_40pc_records"}), indent=2), flush=True)


if __name__ == "__main__":
    main()
