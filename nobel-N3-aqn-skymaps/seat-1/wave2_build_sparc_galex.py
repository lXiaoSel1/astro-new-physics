#!/usr/bin/env python3
"""
Seat N3-1 Wave 2 Script 1: SPARC x Bouquin+2018 GALEX Real Radial Profile Master Builder
Outputs: seat-1/wave2_sparc_galex_matched.json (strict RFC-8259 JSON, zero NaN/Inf)

Provenance rules:
  - Raw SPARC Table 1/2, Bouquin+2018 table1/table3, LVLS/GdP/LT fields are strictly [REAL].
  - Derived DM inversions, Burkert/NFW fits, HI exponential profiles anchored to (M_HI, R_HI),
    and AQN spatial templates are explicitly tagged [MODEL].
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
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.optimize import brentq, least_squares

SEAT1_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = SEAT1_DIR.parent
sys.path.insert(0, str(SEAT1_DIR))

import aqn_data_loader as dl  # noqa: E402

# Physical constants locked to aqn_data_loader.UNITS
G_CGS = dl.UNITS["G_NEWTON_CGS"]
M_SUN_G = dl.UNITS["M_SUN_G"]
PC_CM = dl.UNITS["PC_CM"]
KPC_CM = dl.UNITS["KPC_CM"]
GEV_TO_G = dl.UNITS["GEV_TO_G"]
M_PROTON_G = dl.UNITS["M_PROTON_G"]
ARCSEC_TO_RAD = dl.UNITS["ARCSEC_TO_RAD"]

# G in (kpc * (km/s)^2 / M_sun)
G_KPC_KMS2_MSUN = G_CGS * M_SUN_G / (KPC_CM * 1e10)  # 4.300917270e-6
# 1 M_sun / kpc^3 -> GeV / cm^3
MSUN_KPC3_TO_GEV_CM3 = (M_SUN_G / (KPC_CM ** 3)) / GEV_TO_G  # 3.7966e-8
# 1 M_sun / pc^2 -> N_HI [cm^-2] (pure H)
MSUN_PC2_TO_NHI_CM2 = (M_SUN_G / (PC_CM ** 2)) / M_PROTON_G  # 1.2484e20

UPS_DISK_CANON = 0.5
UPS_BUL_CANON = 0.7
H_HI_BENCH_KPC = 0.20


def clean_json(obj: Any) -> Any:
    """Recursively convert numpy types and replace NaN/Inf with None for strict RFC-8259 JSON."""
    if isinstance(obj, dict):
        return {str(k): clean_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [clean_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        return val if math.isfinite(val) else None
    if obj is None or isinstance(obj, str):
        return obj
    return str(obj)


def assert_strict_rfc8259(path: Path) -> None:
    def _bad(c: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant encountered in {path}: {c}")

    with open(path, "r", encoding="utf-8") as f:
        json.loads(f.read(), parse_constant=_bad)


def signed_sq(v: np.ndarray) -> np.ndarray:
    return np.sign(v) * (v ** 2)


def solve_hi_exponential(m_hi_msun: float, r_hi_kpc: float, r_disk_kpc: float) -> Tuple[float, float, str]:
    """
    Solve exact thin exponential HI disk Sigma_HI(r) = Sigma0 * exp(-r / R_g)
    calibrated to SPARC Table 1 measured M_HI and R_HI (where Sigma_HI(R_HI) = 1 M_sun/pc^2).
    Relation: 2*pi*Sigma0*R_g^2 = M_HI and Sigma0*exp(-R_HI/R_g) = 1 M_sun/pc^2
      => (R_HI / R_g)^2 * exp(-R_HI / R_g) = (2*pi * 1.0 * R_HI_pc^2) / M_HI.
    """
    if m_hi_msun <= 0 or not np.isfinite(m_hi_msun):
        return 0.0, max(r_disk_kpc, 1.0), "zero_HI"

    if r_hi_kpc > 0 and np.isfinite(r_hi_kpc):
        r_hi_pc = r_hi_kpc * 1e3
        rhs = (2.0 * np.pi * (r_hi_pc ** 2)) / m_hi_msun  # = u^2 * exp(-u), u = R_HI / R_g
        # Maximum of u^2 exp(-u) is 4*e^-2 = 0.54134 at u = 2
        if 0.0 < rhs < 0.5410:
            # Take the physical outer-disk branch u > 2 (R_HI > 2 R_g, typical of HI disks)
            try:
                u_sol = brentq(lambda u: (u ** 2) * math.exp(-u) - rhs, 2.0001, 40.0)
                r_g_kpc = r_hi_kpc / u_sol
                sigma0 = math.exp(u_sol)  # since Sigma(R_HI) = 1 M_sun/pc^2
                return float(sigma0), float(r_g_kpc), "exact_MHI_RHI_exp"
            except ValueError:
                pass
        # Fallback when rhs >= 0.541 (compact/flat HI core where peak ~ 1 M_sun/pc^2): set R_g = R_HI / 2
        r_g_kpc = max(r_hi_kpc / 2.0, 0.3)
        sigma0 = m_hi_msun / (2.0 * np.pi * (r_g_kpc * 1e3) ** 2)
        return float(sigma0), float(r_g_kpc), "compact_RHI_half_exp"

    # Fallback when R_HI == 0 in SPARC Table 1: canonical R_g = 1.7 * R_disk
    r_g_kpc = max(1.7 * r_disk_kpc, 0.5) if (r_disk_kpc > 0 and np.isfinite(r_disk_kpc)) else 2.0
    sigma0 = m_hi_msun / (2.0 * np.pi * (r_g_kpc * 1e3) ** 2)
    return float(sigma0), float(r_g_kpc), "fallback_1p7_Rdisk"


def burkert_v2(r_kpc: np.ndarray, log10_rho0_gev: float, log10_rc_kpc: float) -> np.ndarray:
    rho0_msun_kpc3 = (10.0 ** log10_rho0_gev) / MSUN_KPC3_TO_GEV_CM3
    rc = 10.0 ** log10_rc_kpc
    x = np.maximum(r_kpc / rc, 1e-6)
    m_enc = np.pi * rho0_msun_kpc3 * (rc ** 3) * (np.log(1.0 + x ** 2) + 2.0 * np.log(1.0 + x) - 2.0 * np.arctan(x))
    return G_KPC_KMS2_MSUN * m_enc / np.maximum(r_kpc, 1e-6)


def burkert_rho_gev(r_kpc: np.ndarray, rho0_gev: float, rc_kpc: float) -> np.ndarray:
    x = np.maximum(r_kpc / rc_kpc, 1e-6)
    return rho0_gev / ((1.0 + x) * (1.0 + x ** 2))


def nfw_v2(r_kpc: np.ndarray, log10_rhos_gev: float, log10_rs_kpc: float) -> np.ndarray:
    rhos_msun_kpc3 = (10.0 ** log10_rhos_gev) / MSUN_KPC3_TO_GEV_CM3
    rs = 10.0 ** log10_rs_kpc
    x = np.maximum(r_kpc / rs, 1e-6)
    m_enc = 4.0 * np.pi * rhos_msun_kpc3 * (rs ** 3) * (np.log(1.0 + x) - x / (1.0 + x))
    return G_KPC_KMS2_MSUN * m_enc / np.maximum(r_kpc, 1e-6)


def nfw_rho_gev(r_kpc: np.ndarray, rhos_gev: float, rs_kpc: float) -> np.ndarray:
    x = np.maximum(r_kpc / rs_kpc, 1e-6)
    return rhos_gev / (x * ((1.0 + x) ** 2))


def fit_halos(r_kpc: np.ndarray, v_dm2: np.ndarray, e_v_dm2: np.ndarray) -> Dict[str, Any]:
    """Fit Burkert cored and NFW cuspy halos to V_DM^2(r) with propagated errors."""
    valid = np.isfinite(r_kpc) & (r_kpc > 0) & np.isfinite(v_dm2) & np.isfinite(e_v_dm2) & (e_v_dm2 > 0)
    r = r_kpc[valid]
    y = v_dm2[valid]
    sig = np.maximum(e_v_dm2[valid], 10.0)  # floor prevents zero-error lock

    if len(r) < 3 or np.nanmax(y) <= 0:
        return {
            "fit_ok": False,
            "n_fit_pts": int(len(r)),
            "core_vs_cusp": "insufficient_data",
        }

    def res_bur(p: np.ndarray) -> np.ndarray:
        return (burkert_v2(r, p[0], p[1]) - y) / sig

    def res_nfw(p: np.ndarray) -> np.ndarray:
        return (nfw_v2(r, p[0], p[1]) - y) / sig

    # Multi-start least squares for global stability
    best_bur = None
    for p0 in [(-0.5, 0.3), (-1.5, 0.8), (0.3, -0.2)]:
        sol = least_squares(res_bur, p0, bounds=([-4.0, -1.0], [3.0, 2.2]), max_nfev=400)
        if best_bur is None or sol.cost < best_bur.cost:
            best_bur = sol

    best_nfw = None
    for p0 in [(-1.0, 0.8), (-2.0, 1.3), (0.0, 0.3)]:
        sol = least_squares(res_nfw, p0, bounds=([-4.5, -0.5], [2.5, 2.5]), max_nfev=400)
        if best_nfw is None or sol.cost < best_nfw.cost:
            best_nfw = sol

    chi2_bur = float(2.0 * best_bur.cost)
    chi2_nfw = float(2.0 * best_nfw.cost)
    dof = max(int(len(r) - 2), 1)
    dchi2 = chi2_nfw - chi2_bur

    rho0_bur = float(10.0 ** best_bur.x[0])
    rc_bur = float(10.0 ** best_bur.x[1])
    rhos_nfw = float(10.0 ** best_nfw.x[0])
    rs_nfw = float(10.0 ** best_nfw.x[1])

    if dchi2 > 4.0 and rc_bur < 5.0 * float(np.max(r)):
        cls = "cored"
    elif dchi2 < -4.0:
        cls = "cuspy"
    else:
        cls = "ambiguous"

    return {
        "fit_ok": True,
        "n_fit_pts": int(len(r)),
        "dof": dof,
        "rho0_Bur_GeV_cm3": rho0_bur,
        "rc_Bur_kpc": rc_bur,
        "chi2_Bur": chi2_bur,
        "red_chi2_Bur": chi2_bur / dof,
        "rhos_NFW_GeV_cm3": rhos_nfw,
        "rs_NFW_kpc": rs_nfw,
        "chi2_NFW": chi2_nfw,
        "red_chi2_NFW": chi2_nfw / dof,
        "delta_chi2_NFW_minus_Bur": dchi2,
        "core_vs_cusp": cls,
    }


def nonparam_rho_dm(
    r_kpc: np.ndarray,
    v_obs: np.ndarray,
    e_v_obs: np.ndarray,
    v_gas: np.ndarray,
    v_disk: np.ndarray,
    v_bul: np.ndarray,
    rng: np.random.Generator,
    n_mc: int = 200,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Exact nonparametric spherical DM density inversion:
      rho_DM(r) = (1 / (4*pi*G*r^2)) * d(r * V_DM^2(r)) / dr
    with Monte Carlo propagation of e_Vobs(r).
    """
    v_bary2 = signed_sq(v_gas) + UPS_DISK_CANON * signed_sq(v_disk) + UPS_BUL_CANON * signed_sq(v_bul)
    v_dm2 = (v_obs ** 2) - v_bary2
    e_v_dm2 = 2.0 * np.abs(v_obs) * e_v_obs + (e_v_obs ** 2)

    if len(r_kpc) < 2:
        return v_dm2, e_v_dm2, np.full_like(r_kpc, np.nan), np.full_like(r_kpc, np.nan)

    def _inv(v2: np.ndarray) -> np.ndarray:
        drv = np.gradient(r_kpc * v2, r_kpc)
        rho_msun_kpc3 = drv / (4.0 * np.pi * G_KPC_KMS2_MSUN * np.maximum(r_kpc, 1e-6) ** 2)
        return rho_msun_kpc3 * MSUN_KPC3_TO_GEV_CM3

    rho_nom = _inv(v_dm2)
    # Propagate e_Vobs via MC draws (keeps exact finite-difference Jacobian correlations)
    draws = rng.normal(loc=v_obs[:, None], scale=e_v_obs[:, None], size=(len(r_kpc), n_mc))
    v2_draws = (draws ** 2) - v_bary2[:, None]
    rho_draws = np.empty_like(v2_draws)
    for j in range(n_mc):
        rho_draws[:, j] = _inv(v2_draws[:, j])
    e_rho = np.std(rho_draws, axis=1, ddof=1)
    return v_dm2, e_v_dm2, rho_nom, e_rho


def compute_vif_diagnostics(
    t_aqn: np.ndarray,
    sigma_hi: np.ndarray,
    sigma_star: np.ndarray,
    weights: np.ndarray,
) -> Dict[str, Any]:
    """Compute weighted Pearson r(AQN, Sigma_HI) and exact VIF against {1, Sigma_HI} and {1, Sigma_star, Sigma_HI, Sigma_HI^1.4}."""
    m = (
        np.isfinite(t_aqn)
        & np.isfinite(sigma_hi)
        & np.isfinite(sigma_star)
        & np.isfinite(weights)
        & (weights > 0)
        & (t_aqn > 0)
        & (sigma_hi > 0)
    )
    if int(m.sum()) < 5:
        return {"n_vif_bins": int(m.sum()), "pearson_r_AQN_NHI": None, "vif_const_NHI": None, "vif_full_4nuis": None}

    t = t_aqn[m]
    s_hi = sigma_hi[m]
    s_st = np.maximum(sigma_star[m], 0.0)
    w = np.sqrt(weights[m])

    # Unweighted Pearson r between t_aqn and Sigma_HI
    if np.std(t) > 0 and np.std(s_hi) > 0:
        r_pear = float(np.corrcoef(t, s_hi)[0, 1])
    else:
        r_pear = None

    def _vif(X_nuis: np.ndarray) -> Optional[float]:
        tw = w * t
        Xw = w[:, None] * X_nuis
        if np.linalg.norm(tw) == 0:
            return None
        # QR projection
        Q, _ = np.linalg.qr(Xw, mode="reduced")
        # Remove zero/degenerate columns if rank-deficient via SVD
        U, svals, _ = np.linalg.svd(Xw, full_matrices=False)
        keep = svals > (1e-12 * svals[0]) if len(svals) > 0 and svals[0] > 0 else np.zeros(0, dtype=bool)
        if not np.any(keep):
            return 1.0
        Uk = U[:, keep]
        proj = Uk @ (Uk.T @ tw)
        resid = tw - proj
        eta2 = float(np.dot(resid, resid) / np.dot(tw, tw))
        if eta2 <= 1e-15:
            return 1e15
        return float(1.0 / eta2)

    X2 = np.column_stack([np.ones_like(t), s_hi])
    X4 = np.column_stack([np.ones_like(t), s_st, s_hi, s_hi ** 1.4])
    return {
        "n_vif_bins": int(m.sum()),
        "pearson_r_AQN_NHI": r_pear,
        "vif_const_NHI": _vif(X2),
        "vif_full_4nuis": _vif(X4),
    }


def main() -> None:
    rng = np.random.default_rng(20261230)

    sp1 = dl.load_sparc_table()
    sp2 = dl.load_sparc_mass_models()
    bq1 = dl.load_bouquin_table1()
    bq3 = dl.load_bouquin_sparc_radial_profiles()
    master = dl.build_sparc_galex_master()

    # Alias map matching Bouquin norm_name -> SPARC norm_name
    alias_to_sparc = {
        "UGC8024": "DDO154",
        "UGC8320": "DDO168",
        "UGC5272": "DDO64",
        "UGC3966": "DDO47",
        "UGC4305": "UGC4305",
        "WLM": "UGCA444",
    }

    bq1 = bq1.copy()
    bq1["sparc_key"] = bq1["norm_name"].map(lambda x: alias_to_sparc.get(x, x))
    bq3 = bq3.copy()
    bq3["sparc_key"] = bq3["norm_name"].map(lambda x: alias_to_sparc.get(x, x))

    sp_by_key = {row["norm_name"]: row for _, row in master.iterrows()}
    bq1_by_key = {row["sparc_key"]: row for _, row in bq1.drop_duplicates("sparc_key").iterrows()}

    matched_keys = sorted(set(bq3["sparc_key"]).intersection(set(sp_by_key.keys())))
    print(f"Building SPARC x Bouquin+2018 matched catalog for {len(matched_keys)} galaxies...", flush=True)

    galaxies_out: List[Dict[str, Any]] = []
    n_cored = n_cuspy = n_ambig = 0
    n_dwarfs = 0
    n_overlap_ge6 = 0
    total_galex_bins = 0
    total_overlap_bins = 0

    for skey in matched_keys:
        mrow = sp_by_key[skey]
        brow = bq1_by_key.get(skey)
        g_sp2 = sp2[sp2["norm_name"] == skey].sort_values("Rad_kpc").reset_index(drop=True)
        g_bq3 = bq3[bq3["sparc_key"] == skey].sort_values("sma").reset_index(drop=True)

        d_mpc = float(mrow["D_Mpc"])
        r_hi_kpc = float(mrow["RHI_kpc"])
        m_hi_msun = float(mrow["MHI_Msun"])
        r_disk_kpc = float(mrow["Rdisk_kpc"])
        v_flat = float(mrow["Vflat_kms"])
        t_morph = int(mrow["T"])

        # Galactic coordinates from Bouquin+2018 J2000 RA/Dec
        ra_deg = float(brow["RAJ2000"]) if brow is not None and pd.notna(brow["RAJ2000"]) else np.nan
        dec_deg = float(brow["DEJ2000"]) if brow is not None and pd.notna(brow["DEJ2000"]) else np.nan
        if np.isfinite(ra_deg) and np.isfinite(dec_deg):
            sc = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")
            glon = float(sc.galactic.l.deg)
            glat = float(sc.galactic.b.deg)
            in_de = bool(180.0 <= glon <= 360.0)
        else:
            glon = glat = np.nan
            in_de = False

        # SPARC radial mass-model inversion
        r_sp = g_sp2["Rad_kpc"].to_numpy(dtype=float)
        v_obs = g_sp2["Vobs_kms"].to_numpy(dtype=float)
        e_v_obs = g_sp2["e_Vobs_kms"].to_numpy(dtype=float)
        v_gas = g_sp2["Vgas_kms"].to_numpy(dtype=float)
        v_disk = g_sp2["Vdisk_kms"].to_numpy(dtype=float)
        v_bul = g_sp2["Vbul_kms"].to_numpy(dtype=float)
        sb_disk = g_sp2["SBdisk_Lsun_pc2"].to_numpy(dtype=float)
        sb_bul = g_sp2["SBbul_Lsun_pc2"].to_numpy(dtype=float)

        v_dm2, e_v_dm2, rho_np, e_rho_np = nonparam_rho_dm(r_sp, v_obs, e_v_obs, v_gas, v_disk, v_bul, rng)
        v_dm = np.sign(v_dm2) * np.sqrt(np.abs(v_dm2))
        e_v_dm = e_v_dm2 / np.maximum(2.0 * np.sqrt(np.abs(v_dm2)), 1.0)

        halo = fit_halos(r_sp, v_dm2, e_v_dm2)
        if halo.get("core_vs_cusp") == "cored":
            n_cored += 1
        elif halo.get("core_vs_cusp") == "cuspy":
            n_cuspy += 1
        else:
            n_ambig += 1

        if halo.get("fit_ok"):
            rho_bur_sp = burkert_rho_gev(r_sp, halo["rho0_Bur_GeV_cm3"], halo["rc_Bur_kpc"])
            rho_nfw_sp = nfw_rho_gev(r_sp, halo["rhos_NFW_GeV_cm3"], halo["rs_NFW_kpc"])
            r_hi_over_rc = (r_hi_kpc / halo["rc_Bur_kpc"]) if r_hi_kpc > 0 else None
            r_max_over_rc = float(np.max(r_sp)) / halo["rc_Bur_kpc"] if len(r_sp) > 0 else None
        else:
            rho_bur_sp = np.full_like(r_sp, np.nan)
            rho_nfw_sp = np.full_like(r_sp, np.nan)
            r_hi_over_rc = None
            r_max_over_rc = None

        # HI exponential disk model anchored to SPARC Table 1 (M_HI, R_HI)
        sig0_hi, r_g_kpc, hi_method = solve_hi_exponential(m_hi_msun, r_hi_kpc, r_disk_kpc)
        sig_hi_sp = sig0_hi * np.exp(-r_sp / r_g_kpc)
        n_hi_col_sp = sig_hi_sp * MSUN_PC2_TO_NHI_CM2
        n_hi_vol_sp = n_hi_col_sp / (2.0 * H_HI_BENCH_KPC * KPC_CM)
        sig_star_sp = UPS_DISK_CANON * sb_disk + UPS_BUL_CANON * sb_bul

        # Effective DM-gas encounter velocity: v_eff = sqrt(V_obs^2 + 3 * sigma_DM^2)
        v_char = v_flat if v_flat > 0 else (float(np.max(v_obs)) if len(v_obs) > 0 else 50.0)
        sigma_dm_1d = v_char / math.sqrt(2.0)
        dv_eff_sp = np.sqrt(v_obs ** 2 + 3.0 * (sigma_dm_1d ** 2))

        # GALEX radial bins projected into kpc at SPARC distance D_Mpc
        sma_arcsec = g_bq3["sma"].to_numpy(dtype=float)
        r_gal_kpc = sma_arcsec * ARCSEC_TO_RAD * (d_mpc * 1e3)
        mu_fuv = g_bq3["muFUV"].to_numpy(dtype=float)
        e_mu_fuv = g_bq3["e_muFUV"].to_numpy(dtype=float)
        mu_nuv = g_bq3["muNUV"].to_numpy(dtype=float)
        e_mu_nuv = g_bq3["e_muNUV"].to_numpy(dtype=float)
        fn_mag = g_bq3["FN"].to_numpy(dtype=float)
        e_fn_mag = g_bq3["e_FN"].to_numpy(dtype=float)
        i_fuv_cu = g_bq3["I_FUV_CU"].to_numpy(dtype=float)
        i_nuv_cu = g_bq3["I_NUV_CU"].to_numpy(dtype=float)
        # Error propagation: dI / I = 0.4 * ln(10) * dmu
        ln10_04 = 0.4 * math.log(10.0)
        e_i_fuv_cu = i_fuv_cu * ln10_04 * e_mu_fuv
        e_i_nuv_cu = i_nuv_cu * ln10_04 * e_mu_nuv
        mu36 = pd.to_numeric(g_bq3["mu36corr"], errors="coerce").to_numpy(dtype=float) if "mu36corr" in g_bq3.columns else np.full_like(r_gal_kpc, np.nan)

        r_min_sp = float(np.min(r_sp)) if len(r_sp) > 0 else 0.0
        r_max_sp = float(np.max(r_sp)) if len(r_sp) > 0 else 0.0
        in_sparc = (r_gal_kpc >= 0.5 * r_min_sp) & (r_gal_kpc <= 1.15 * r_max_sp)

        # Interpolate SPARC quantities onto GALEX radii (without extrapolating outside SPARC span)
        if len(r_sp) >= 2:
            rho_np_g = np.interp(r_gal_kpc, r_sp, rho_np, left=np.nan, right=np.nan)
            e_rho_np_g = np.interp(r_gal_kpc, r_sp, e_rho_np, left=np.nan, right=np.nan)
            sig_star_g = np.interp(r_gal_kpc, r_sp, sig_star_sp, left=sig_star_sp[0], right=0.0)
            dv_eff_g = np.interp(r_gal_kpc, r_sp, dv_eff_sp, left=dv_eff_sp[0], right=dv_eff_sp[-1])
        else:
            rho_np_g = np.full_like(r_gal_kpc, np.nan)
            e_rho_np_g = np.full_like(r_gal_kpc, np.nan)
            sig_star_g = np.full_like(r_gal_kpc, np.nan)
            dv_eff_g = np.full_like(r_gal_kpc, v_char * math.sqrt(2.5))

        if halo.get("fit_ok"):
            if halo["chi2_Bur"] <= halo["chi2_NFW"]:
                rho_best_g = burkert_rho_gev(r_gal_kpc, halo["rho0_Bur_GeV_cm3"], halo["rc_Bur_kpc"])
                best_model_name = "Burkert"
            else:
                rho_best_g = nfw_rho_gev(r_gal_kpc, halo["rhos_NFW_GeV_cm3"], halo["rs_NFW_kpc"])
                best_model_name = "NFW"
        else:
            rho_best_g = rho_np_g
            best_model_name = "nonparam"

        sig_hi_g = sig0_hi * np.exp(-r_gal_kpc / r_g_kpc)
        n_hi_col_g = sig_hi_g * MSUN_PC2_TO_NHI_CM2
        n_hi_vol_g = n_hi_col_g / (2.0 * H_HI_BENCH_KPC * KPC_CM)
        t_aqn_g = np.maximum(rho_best_g, 0.0) * n_hi_col_g / np.maximum(dv_eff_g, 1.0)

        overlap_mask = in_sparc & np.isfinite(mu_fuv) & np.isfinite(e_mu_fuv) & (e_mu_fuv > 0)
        n_ov = int(overlap_mask.sum())
        total_galex_bins += len(r_gal_kpc)
        total_overlap_bins += n_ov
        if n_ov >= 6:
            n_overlap_ge6 += 1

        # VIF diagnostics on overlapping GALEX bins
        w_ov = np.where(overlap_mask, 1.0 / np.maximum(e_i_fuv_cu, 1e-6) ** 2, 0.0)
        vif_info = compute_vif_diagnostics(t_aqn_g, sig_hi_g, sig_star_g, w_ov)

        # Direct real-data radial FUV-NUV color vs ln(Sigma_HI) slope (test of N3-3 color lock-in!)
        # Note: FUV-NUV = -2.5 log10(F_FUV/F_NUV); N3-3 predicts outward reddening (FUV-NUV increases as ln(Sigma_HI) decreases -> slope d(FUV-NUV)/d(ln Sigma_HI) < 0!)
        cmask = overlap_mask & np.isfinite(fn_mag) & np.isfinite(e_fn_mag) & (e_fn_mag > 0) & (sig_hi_g > 0)
        if int(cmask.sum()) >= 5:
            x_ln = np.log(sig_hi_g[cmask])
            y_fn = fn_mag[cmask]
            w_fn = 1.0 / (e_fn_mag[cmask] ** 2)
            A = np.column_stack([np.ones_like(x_ln), x_ln])
            AtW = A.T * w_fn
            cov = np.linalg.pinv(AtW @ A)
            beta = cov @ (AtW @ y_fn)
            dFN_dlnHI = float(beta[1])
            e_dFN_dlnHI = float(math.sqrt(max(cov[1, 1], 0.0)))
        else:
            dFN_dlnHI = None
            e_dFN_dlnHI = None

        is_dwarf = bool((t_morph >= 8) or (0 < v_flat <= 85.0) or (m_hi_msun / max(float(mrow["L36_1e9Lsun"]) * 1e9, 1.0) >= 1.0))
        if is_dwarf:
            n_dwarfs += 1

        ebv_aux = None
        for col in ("EBV_LVLS", "EBV_GdP", "EBV_LT"):
            if pd.notna(mrow.get(col)):
                ebv_aux = float(mrow[col])
                break

        sp_rows = []
        for idx in range(len(r_sp)):
            sp_rows.append(
                {
                    "Rad_kpc": r_sp[idx],
                    "Vobs_kms": v_obs[idx],
                    "e_Vobs_kms": e_v_obs[idx],
                    "Vgas_kms": v_gas[idx],
                    "Vdisk_kms": v_disk[idx],
                    "Vbul_kms": v_bul[idx],
                    "SBdisk_Lsun_pc2": sb_disk[idx],
                    "SBbul_Lsun_pc2": sb_bul[idx],
                    "V_DM_kms": v_dm[idx],
                    "e_V_DM_kms": e_v_dm[idx],
                    "rho_DM_nonparam_GeV_cm3": rho_np[idx],
                    "e_rho_DM_nonparam_GeV_cm3": e_rho_np[idx],
                    "rho_DM_Bur_GeV_cm3": rho_bur_sp[idx],
                    "rho_DM_NFW_GeV_cm3": rho_nfw_sp[idx],
                    "Sigma_HI_Msun_pc2": sig_hi_sp[idx],
                    "N_HI_cm2": n_hi_col_sp[idx],
                    "n_HI_cm3": n_hi_vol_sp[idx],
                    "Sigma_star_Msun_pc2": sig_star_sp[idx],
                    "dv_eff_kms": dv_eff_sp[idx],
                }
            )

        gal_rows = []
        for idx in range(len(r_gal_kpc)):
            gal_rows.append(
                {
                    "sma_arcsec": sma_arcsec[idx],
                    "r_kpc": r_gal_kpc[idx],
                    "ell": float(g_bq3["ell"].iloc[idx]),
                    "muFUV": mu_fuv[idx],
                    "e_muFUV": e_mu_fuv[idx],
                    "I_FUV_CU": i_fuv_cu[idx],
                    "e_I_FUV_CU": e_i_fuv_cu[idx],
                    "muNUV": mu_nuv[idx],
                    "e_muNUV": e_mu_nuv[idx],
                    "I_NUV_CU": i_nuv_cu[idx],
                    "e_I_NUV_CU": e_i_nuv_cu[idx],
                    "FN_mag": fn_mag[idx],
                    "e_FN_mag": e_fn_mag[idx],
                    "mu36corr": mu36[idx],
                    "in_sparc_range": bool(in_sparc[idx]),
                    "rho_DM_nonparam_GeV_cm3": rho_np_g[idx],
                    "e_rho_DM_nonparam_GeV_cm3": e_rho_np_g[idx],
                    "rho_DM_best_GeV_cm3": rho_best_g[idx],
                    "Sigma_HI_Msun_pc2": sig_hi_g[idx],
                    "N_HI_cm2": n_hi_col_g[idx],
                    "n_HI_cm3": n_hi_vol_g[idx],
                    "Sigma_star_Msun_pc2": sig_star_g[idx],
                    "dv_eff_kms": dv_eff_g[idx],
                    "t_AQN_geom_GeV_cm5_per_kms": t_aqn_g[idx],
                }
            )

        galaxies_out.append(
            {
                "sparc_name": str(mrow["Galaxy"]),
                "bouquin_name": str(g_bq3["Name"].iloc[0]),
                "norm_name": skey,
                "is_gas_rich_dwarf": is_dwarf,
                "T_Hubble": t_morph,
                "Q_SPARC": int(mrow["Q"]),
                "D_Mpc": d_mpc,
                "e_D_Mpc": float(mrow["e_D_Mpc"]),
                "Inc_deg": float(mrow["Inc_deg"]),
                "e_Inc_deg": float(mrow["e_Inc_deg"]),
                "L36_1e9Lsun": float(mrow["L36_1e9Lsun"]),
                "Reff_kpc": float(mrow["Reff_kpc"]),
                "Rdisk_kpc": r_disk_kpc,
                "MHI_Msun": m_hi_msun,
                "RHI_kpc": r_hi_kpc,
                "Vflat_kms": v_flat,
                "e_Vflat_kms": float(mrow["e_Vflat_kms"]),
                "sigma_DM_1D_kms": sigma_dm_1d,
                "RA_deg": ra_deg,
                "Dec_deg": dec_deg,
                "GLON_deg": glon,
                "GLAT_deg": glat,
                "in_eROSITA_DE": in_de,
                "FUVmag_Bouquin": float(brow["FUVmag"]) if brow is not None and pd.notna(brow["FUVmag"]) else None,
                "NUVmag_Bouquin": float(brow["NUVmag"]) if brow is not None and pd.notna(brow["NUVmag"]) else None,
                "FUVexp_s": float(brow["FUVexp"]) if brow is not None and pd.notna(brow["FUVexp"]) else None,
                "NUVexp_s": float(brow["NUVexp"]) if brow is not None and pd.notna(brow["NUVexp"]) else None,
                "EBV_aux": ebv_aux,
                "halo_fit": {
                    **halo,
                    "best_halo_model": best_model_name,
                    "R_HI_over_rc": r_hi_over_rc,
                    "R_max_over_rc": r_max_over_rc,
                },
                "hi_disk_model": {
                    "provenance": "[MODEL] anchored to [REAL] SPARC MHI & RHI",
                    "method": hi_method,
                    "Sigma0_HI_Msun_pc2": sig0_hi,
                    "R_HI_scale_kpc": r_g_kpc,
                    "H_HI_kpc": H_HI_BENCH_KPC,
                },
                "diagnostics": {
                    "n_sparc_bins": int(len(r_sp)),
                    "n_galex_bins": int(len(r_gal_kpc)),
                    "n_overlap_bins": n_ov,
                    **vif_info,
                    "dFN_dlnSigmaHI_mag_per_efold": dFN_dlnHI,
                    "e_dFN_dlnSigmaHI": e_dFN_dlnHI,
                },
                "sparc_radial_profile": sp_rows,
                "galex_radial_profile": gal_rows,
            }
        )

    # Summary statistics over gas-rich dwarfs with >= 6 overlap bins
    dw_vifs = [
        g["diagnostics"]["vif_full_4nuis"]
        for g in galaxies_out
        if g["is_gas_rich_dwarf"] and g["diagnostics"]["n_overlap_bins"] >= 6 and g["diagnostics"]["vif_full_4nuis"] is not None
    ]
    dw_rhi_rc = [
        g["halo_fit"]["R_HI_over_rc"]
        for g in galaxies_out
        if g["is_gas_rich_dwarf"] and g["halo_fit"].get("R_HI_over_rc") is not None
    ]
    dw_slopes = [
        g["diagnostics"]["dFN_dlnSigmaHI_mag_per_efold"]
        for g in galaxies_out
        if g["is_gas_rich_dwarf"] and g["diagnostics"]["dFN_dlnSigmaHI_mag_per_efold"] is not None
    ]

    payload = {
        "schema_version": "2.0",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "provenance": {
            "real_catalogs": [
                {"id": "sparc_table1", "sha256": dl.sha256_file(dl.DATA_DIR / "sparc" / "SPARC_Lelli2016c.mrt")},
                {"id": "sparc_mass_models", "sha256": dl.sha256_file(dl.DATA_DIR / "sparc" / "MassModels_Lelli2016c.mrt")},
                {"id": "bouquin2018_table1", "sha256": dl.sha256_file(dl.DATA_DIR / "galex" / "bouquin2018_s4g_galex_table1.tsv")},
                {"id": "bouquin2018_sparc_radial", "sha256": dl.sha256_file(dl.DATA_DIR / "galex" / "bouquin2018_sparc_galex_radial_profiles.tsv")},
            ],
            "model_assumptions": {
                "Ups_disk_3p6": UPS_DISK_CANON,
                "Ups_bul_3p6": UPS_BUL_CANON,
                "H_HI_bench_kpc": H_HI_BENCH_KPC,
                "Bouquin2018_GALEX_extinction": "Already corrected for Galactic foreground extinction (SFD98/CCM89) per Bouquin et al. 2018 Sec 2.4",
                "seed": 20261230,
                "n_mc_rc_prop": 200,
            },
        },
        "summary": {
            "n_galaxies_matched": len(galaxies_out),
            "n_gas_rich_dwarfs": n_dwarfs,
            "n_total_galex_bins": total_galex_bins,
            "n_total_overlap_bins": total_overlap_bins,
            "n_galaxies_overlap_ge6": n_overlap_ge6,
            "halo_classification": {"cored": n_cored, "cuspy": n_cuspy, "ambiguous": n_ambig},
            "gas_rich_dwarf_R_HI_over_rc_median": float(np.median(dw_rhi_rc)) if dw_rhi_rc else None,
            "gas_rich_dwarf_R_HI_over_rc_p25_p75": [float(np.percentile(dw_rhi_rc, 25)), float(np.percentile(dw_rhi_rc, 75))] if dw_rhi_rc else None,
            "gas_rich_dwarf_VIF_4nuis_median": float(np.median(dw_vifs)) if dw_vifs else None,
            "gas_rich_dwarf_VIF_4nuis_min_max": [float(np.min(dw_vifs)), float(np.max(dw_vifs))] if dw_vifs else None,
            "gas_rich_dwarf_dFN_dlnSigmaHI_median": float(np.median(dw_slopes)) if dw_slopes else None,
            "gas_rich_dwarf_dFN_dlnSigmaHI_frac_negative_outward_reddening": float(np.mean([s < 0 for s in dw_slopes])) if dw_slopes else None,
        },
        "galaxies": galaxies_out,
    }

    out_path = SEAT1_DIR / "wave2_sparc_galex_matched.json"
    with open(out_path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(clean_json(payload), f, indent=2, allow_nan=False)
    assert_strict_rfc8259(out_path)
    out_sha = dl.sha256_file(out_path)
    print(f"[PASS] Wrote {out_path} ({out_path.stat().st_size/1e6:.3f} MB) | sha256={out_sha}", flush=True)
    print("Summary:", json.dumps(clean_json(payload["summary"]), indent=2), flush=True)

    # Print top 12 gas-rich dwarfs for immediate visual check
    print("\nTop gas-rich SPARC x GALEX dwarfs (overlap >= 6):")
    print(f"{'Galaxy':12s} {'T':>2s} {'Vflat':>5s} {'Halo':>9s} {'dChi2':>7s} {'rc_kpc':>6s} {'RHI/rc':>6s} {'Nov':>3s} {'r(AQN,HI)':>9s} {'VIF_4':>9s} {'dFN/dlnHI':>10s}")
    for g in galaxies_out:
        if g["is_gas_rich_dwarf"] and g["diagnostics"]["n_overlap_bins"] >= 6:
            hf = g["halo_fit"]
            dg = g["diagnostics"]
            print(
                f"{g['sparc_name']:12s} {g['T_Hubble']:2d} {g['Vflat_kms']:5.1f} {str(hf.get('core_vs_cusp')):9s} "
                f"{(hf.get('delta_chi2_NFW_minus_Bur') or 0):7.1f} {(hf.get('rc_Bur_kpc') or 0):6.2f} "
                f"{(hf.get('R_HI_over_rc') or 0):6.2f} {dg['n_overlap_bins']:3d} "
                f"{(dg.get('pearson_r_AQN_NHI') or 0):9.4f} {(dg.get('vif_full_4nuis') or 0):9.1f} "
                f"{(dg.get('dFN_dlnSigmaHI_mag_per_efold') or 0):+10.4f}"
            )


if __name__ == "__main__":
    main()
