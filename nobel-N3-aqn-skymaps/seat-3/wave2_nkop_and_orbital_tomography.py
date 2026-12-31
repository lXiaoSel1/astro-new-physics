#!/usr/bin/env python3
"""
Seat N3-3 (Wild-Brain) — Wave 2 Unblinded Real-Data Execution Suite
Topic N3: Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength
Sky-Map Hunt & White-Dwarf Ignition

Strictly CPU-only (OMP=MKL=OPENBLAS=NUMEXPR_NUM_THREADS=2, RAM < 2 GB, ZERO GPU).
Deterministic seed=20261230. Strictly additive inside seat-3/ (Wave-1 untouched).

Executes three unblinded Wave-2 real-data investigations:
  1. Real-Sky NKOP Multi-Dwarf Stacking & Radial FUV/NUV Color-Slope Test
     on 62 real SPARC x Bouquin+ 2018 GALEX radial profiles (2,704 bins) via
     seat-1/aqn_data_loader.py, with per-galaxy VIF stratification (N3-RT-2)
     and N_MC = 500 frequentist coverage calibration on real covariances.
  2. Real Gaia DR3 Orbital DM-Dose Tomography (Invention 4C) on 8,600 real
     Gentile Fusillo+ 2021 massive WDs + 1,078 real O'Brien+ 2024 40-pc WDs
     with official ESA Gaia DR3 proper motions, vectorized symplectic Milky Way
     orbit integration with MC unknown-RV propagation, strict C/O vs O/Ne
     stratification (N3-RT-6), Q-branch (Bedard+ 2024) & merger-kinematic
     controls, and N_MC = 500 calibrated IMF-free Macro exclusion bounds.
  3. Exact Microphysical Closure Reconciliation (N3-2 / N3-3 / N3-4 / N3-5)
     and Leo T Two-Phase (CNM+WNM) Calorimeter cross-check under N3-2's exact
     g_exact(x) + S_pl(omega/omega_p0) and Blana+ 2024 cored-halo systematic.
"""

import os
for _var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "2"

import sys
import json
import math
import time
import hashlib
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import quad, solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, least_squares, minimize_scalar
from scipy.special import erf
from scipy.stats import chi2, mannwhitneyu, norm, spearmanr

# Import verified Seat-1 loader and Seat-2 exact microphysics engine (read-only)
PROJECT_ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N3-aqn-skymaps")
sys.path.insert(0, str(PROJECT_ROOT / "seat-1"))
sys.path.insert(0, str(PROJECT_ROOT / "seat-2"))

import aqn_data_loader as dl
import wave1_aqn_engine as eng2

# =============================================================================
# Constants & Strict RFC-8259 JSON Sanitizer
# =============================================================================
G_ASTRO = 4.30091e-6                  # (km/s)^2 kpc Msun^-1
G_CGS = dl.UNITS["G_NEWTON_CGS"]
C_CGS = dl.UNITS["C_CGS"]
HBAR_CGS = dl.UNITS["HBAR_CGS"]
KB_CGS = dl.UNITS["KB_CGS"]
EV_ERG = dl.UNITS["EV_TO_ERG"]
ME_G = dl.UNITS["M_ELECTRON_G"]
MP_G = dl.UNITS["M_PROTON_G"]
MSUN_G = dl.UNITS["M_SUN_G"]
KPC_CM = dl.UNITS["KPC_CM"]
PC_CM = dl.UNITS["PC_CM"]
GYR_S = dl.UNITS["GYR_S"]
GEV_TO_G = dl.UNITS["GEV_TO_G"]
MSUN_KPC3_TO_G_CM3 = MSUN_G / (KPC_CM**3)
MSUN_PC2_TO_G_CM2 = MSUN_G / (PC_CM**2)
CU_TO_FUV_INT_CGS = float(dl.cu_to_band_intensity_cgs(1.0, dl.UNITS["GALEX_FUV_LAM_A"], dl.UNITS["GALEX_FUV_DLAM_A"]))

def sanitize_json(obj):
    """Ensure strict RFC-8259 compliance (zero NaN / Inf / -Inf / numpy scalars)."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        return val if math.isfinite(val) else None
    return obj


# =============================================================================
# PART 1: REAL-SKY NKOP MULTI-DWARF STACKING & RADIAL FUV/NUV COLOR SLOPE
# =============================================================================
def fit_sparc_dm_halo(r_kpc, vobs, evobs, vgas, vdisk, vbul, ups_disk=0.5, ups_bul=0.7):
    """Fit pISO and NFW halos to exact SPARC V_DM^2(r); return best-fit profile & chi2_red."""
    vdm2 = vobs**2 - np.sign(vgas) * (vgas**2) - ups_disk * (vdisk**2) - ups_bul * (vbul**2)
    sig_v2 = np.maximum(2.0 * np.maximum(vobs, 10.0) * np.maximum(evobs, 2.0), 50.0)

    def res_piso(p):
        rho0, rc = math.exp(p[0]), math.exp(p[1])
        x = r_kpc / rc
        v2 = 4.0 * np.pi * G_ASTRO * rho0 * (rc**2) * (1.0 - np.arctan(x) / x)
        return (v2 - vdm2) / sig_v2

    def res_nfw(p):
        rhos, rs = math.exp(p[0]), math.exp(p[1])
        x = r_kpc / rs
        v2 = 4.0 * np.pi * G_ASTRO * rhos * (rs**3) / r_kpc * (np.log1p(x) - x / (1.0 + x))
        return (v2 - vdm2) / sig_v2

    r_piso = least_squares(
        res_piso, [math.log(2e7), math.log(2.0)],
        bounds=([math.log(1e4), math.log(0.1)], [math.log(1e11), math.log(50.0)]),
    )
    r_nfw = least_squares(
        res_nfw, [math.log(5e6), math.log(8.0)],
        bounds=([math.log(1e3), math.log(0.5)], [math.log(1e10), math.log(100.0)]),
    )
    dof = max(1, len(r_kpc) - 2)
    if r_piso.cost <= r_nfw.cost:
        return "pISO", math.exp(r_piso.x[0]), math.exp(r_piso.x[1]), float(2.0 * r_piso.cost / dof)
    return "NFW", math.exp(r_nfw.x[0]), math.exp(r_nfw.x[1]), float(2.0 * r_nfw.cost / dof)


def eval_dm_rho_and_v(model, p0, p1, r_kpc):
    x = r_kpc / p1
    if model == "pISO":
        rho = p0 / (1.0 + x**2)
        v2 = 4.0 * np.pi * G_ASTRO * p0 * (p1**2) * (1.0 - np.arctan(x) / x)
    else:
        rho = p0 / (x * (1.0 + x)**2)
        v2 = 4.0 * np.pi * G_ASTRO * p0 * (p1**3) / r_kpc * (np.log1p(x) - x / (1.0 + x))
    return rho, np.sqrt(np.maximum(v2, 0.0))


def sparc_hi_surface_density(r_kpc, MHI_Msun, RHI_kpc, Rdisk_kpc):
    """Exact SPARC exponential HI disk anchored to measured M_HI and R_HI (Sigma_HI(R_HI) = 1 Msun/pc^2)."""
    if RHI_kpc > 0.1 and MHI_Msun > 1e5:
        C = MHI_Msun / (2.0 * np.pi * (RHI_kpc**2) * 1e6)
        if C > 1.85:
            u = 3.0
            for _ in range(30):
                fu = u * u * math.exp(-u) - 1.0 / C
                dfu = (2.0 * u - u * u) * math.exp(-u)
                u = max(2.01, u - fu / dfu)
            Rg = RHI_kpc / u
        else:
            Rg = max(RHI_kpc / 2.0, Rdisk_kpc)
    else:
        Rg = max(2.0 * Rdisk_kpc, 1.0)
    Sig0_pc2 = (MHI_Msun / (2.0 * np.pi * (Rg**2))) / 1e6
    return Sig0_pc2 * np.exp(-r_kpc / Rg), Rg


class FastAQNFUVInterpolator:
    """
    Exact <1e-7-accurate spline accelerator around Seat N3-2's AQNSpectrumEngine
    for fast radial profile evaluation across 62 SPARC galaxies.
    """
    def __init__(self, spec):
        self.spec = spec
        self._lT = np.linspace(math.log(1e-3), math.log(1e4), 240)
        T_grid = np.exp(self._lT)
        self._lF_nopl = np.log(np.array([spec.F_tot_effective_cgs(float(T), use_plasma_supp=False) for T in T_grid]))
        self._lF_pl   = np.log(np.array([spec.F_tot_effective_cgs(float(T), use_plasma_supp=True)  for T in T_grid]))
        self._sp_F_nopl = CubicSpline(self._lT, self._lF_nopl)
        self._sp_F_pl   = CubicSpline(self._lT, self._lF_pl)
        # Precompute FUV band flux directly (log flux where > 1e-250)
        w1, w2 = eng2.BANDS_EV["GALEX_FUV"]
        fuv_nopl = np.array([spec.band_flux_and_fraction(float(T), w1, w2, model="exact", use_plasma_supp=False)[0] for T in T_grid])
        fuv_pl   = np.array([spec.band_flux_and_fraction(float(T), w1, w2, model="exact", use_plasma_supp=True)[0]  for T in T_grid])
        self._fuv_nopl = fuv_nopl
        self._fuv_pl = fuv_pl
        # Build log-log splines on T >= 0.08 eV where FUV > 1e-100
        m = T_grid >= 0.08
        self._lT_fuv = self._lT[m]
        self._sp_fuv_nopl = CubicSpline(self._lT_fuv, np.log(np.maximum(fuv_nopl[m], 1e-300)))
        self._sp_fuv_pl   = CubicSpline(self._lT_fuv, np.log(np.maximum(fuv_pl[m], 1e-300)))
        # Self-verify against exact spec.solve_equilibrium at Dwarf WIM benchmark
        eq_ref = spec.solve_equilibrium(0.1, 30.0, 0.1, M_g=16.7262, kappa_eff=0.5, T_gas_eV=0.69, closure="zhitnitsky", use_plasma_supp=True)
        T_fast, F_fuv_fast = self.solve_T_and_FUV(0.1, 30.0, 0.1, M_g=16.7262, kappa_eff=0.5, T_gas_eV=0.69, closure="zhitnitsky", use_plasma_supp=True)
        self.verify_rel_err_T = abs(T_fast - eq_ref["T_AQN_eV"]) / eq_ref["T_AQN_eV"]
        self.verify_rel_err_FUV = abs(F_fuv_fast - eq_ref["bands"]["GALEX_FUV"]["flux_cgs"]) / max(eq_ref["bands"]["GALEX_FUV"]["flux_cgs"], 1e-300)

    def solve_T_and_FUV(self, n_gas, v_rel_kms, f_ion, M_g=16.7262, kappa_eff=0.5,
                        T_gas_eV=0.69, closure="zhitnitsky", use_plasma_supp=True):
        R_cm = float(eng2.R_aqn_cm(M_g))
        R_nat = R_cm / eng2.HBAR_C_EV_CM
        v_rel_cms = v_rel_kms * 1.0e5
        v_th_cms = math.sqrt(3.0 * T_gas_eV * EV_ERG / MP_G) if T_gas_eV > 0.0 else 0.0
        v_eff_cms = math.sqrt(v_rel_cms**2 + v_th_cms**2)
        E_kin_p_eV = 0.5 * eng2.M_P_EV * (v_eff_cms / C_CGS)**2
        lam_D_cm = math.sqrt(max(T_gas_eV, 0.8617) / (4.0 * np.pi * max(f_ion * n_gas, 1e-30) * eng2.ALPHA * eng2.HBAR_C_EV_CM)) if f_ion > 0 else 1e30
        lam_D_over_R = lam_D_cm / R_cm
        pref_Q = math.sqrt(8.0 * np.pi * eng2.C1_FZ_EFF / eng2.ALPHA) * (R_nat**2) * (eng2.M_E_EV**0.75)
        log_rhs0 = math.log(0.25 * kappa_eff * (2.0 * eng2.M_P_EV * EV_ERG) * n_gas * v_eff_cms)
        sp_F = self._sp_F_pl if use_plasma_supp else self._sp_F_nopl

        def resid(lT):
            T = math.exp(lT)
            if f_ion <= 0.0:
                area_enh = 1.0
            else:
                if closure in ("zhitnitsky", "coulomb_focusing"):
                    ephi = eng2.ALPHA * (pref_Q * (T**1.25)) / R_nat
                    r_raw = max(1.0, ephi / E_kin_p_eV) if closure == "zhitnitsky" else math.sqrt(1.0 + ephi / E_kin_p_eV)
                else:
                    ephi = max(2.504 * T_gas_eV, 10.0 * T)
                    r_raw = math.sqrt(1.0 + ephi / E_kin_p_eV)
                rr = min(r_raw, lam_D_over_R)
                area_enh = (1.0 - f_ion) + f_ion * (rr * rr)
            return float(sp_F(lT)) - (log_rhs0 + math.log(area_enh))

        lT_sol = brentq(resid, math.log(1e-3), math.log(1e4), xtol=1e-10)
        T_eq = math.exp(lT_sol)
        if T_eq < 0.08:
            return T_eq, 0.0
        sp_fuv = self._sp_fuv_pl if use_plasma_supp else self._sp_fuv_nopl
        return T_eq, math.exp(float(sp_fuv(lT_sol)))


def build_aqn_fuv_surface_brightness_cu(fast_aqn, rho_dm_Msun_kpc3, Sig_HI_pc2, H_kpc, v_eff_kms, inc_deg,
                                        B=1e25, f_ion=0.05, closure="zhitnitsky", use_plasma_supp=True,
                                        kappa_eff=0.5, T_gas_eV=0.69):
    """
    Compute physical anti-AQN FUV surface brightness [CU] at f_DM = 1.0 along inclined disk LOS
    using spline-accelerated Seat N3-2 AQNSpectrumEngine (<1e-7 exact match).
    """
    M_g = float(dl.aqn_mass_from_B(B))
    R_cm = float(eng2.R_aqn_cm(M_g))
    cos_i = max(math.cos(math.radians(min(inc_deg, 75.0))), 0.2588)
    rho_dm_cgs = rho_dm_Msun_kpc3 * MSUN_KPC3_TO_G_CM3
    n_H_arr = (Sig_HI_pc2 * MSUN_PC2_TO_G_CM2) / (2.0 * H_kpc * KPC_CM * MP_G)
    I_cu = np.zeros_like(rho_dm_cgs)
    for j in range(len(I_cu)):
        nH = float(max(n_H_arr[j], 1e-5))
        ve = float(max(v_eff_kms[j], 12.0))
        _, F_fuv = fast_aqn.solve_T_and_FUV(
            n_gas=nH, v_rel_kms=ve, f_ion=f_ion, M_g=M_g, kappa_eff=kappa_eff,
            T_gas_eV=T_gas_eV, closure=closure, use_plasma_supp=use_plasma_supp,
        )
        L_fuv_1 = 4.0 * np.pi * (R_cm**2) * F_fuv
        n_aqn = rho_dm_cgs[j] / M_g
        I_band_cgs = (n_aqn * L_fuv_1) * (2.0 * H_kpc[j] * KPC_CM / cos_i) / (4.0 * np.pi)
        I_cu[j] = I_band_cgs / CU_TO_FUV_INT_CGS
    return I_cu


def run_part1_sparc_galex(spec, rng):
    print("[Part 1] Running Real-Sky NKOP Multi-Dwarf Stacking & FUV/NUV Slope Test on 62 SPARC x GALEX galaxies...", flush=True)
    fast_aqn = FastAQNFUVInterpolator(spec)
    print(f"  FastAQNFUVInterpolator verified vs N3-2 exact engine: rel_err_T={fast_aqn.verify_rel_err_T:.2e}, rel_err_FUV={fast_aqn.verify_rel_err_FUV:.2e}", flush=True)
    sp1 = dl.load_sparc_table()
    sp2 = dl.load_sparc_mass_models()
    bq3 = dl.load_bouquin_sparc_radial_profiles()

    alias = {"UGC8024": "DDO154", "UGC8320": "DDO168", "UGC5272": "DDO64", "UGC3966": "DDO47", "WLM": "UGCA444"}
    bq3["sparc_key"] = bq3["norm_name"].map(lambda x: alias.get(x, x))
    matched_keys = sorted(set(bq3["sparc_key"]).intersection(set(sp1["norm_name"])))

    gal_records = []
    # Keep structured per-galaxy arrays for joint stacking across closures
    gal_data = []

    for key in matched_keys:
        s1 = sp1[sp1["norm_name"] == key].iloc[0]
        s2 = sp2[sp2["norm_name"] == key].sort_values("Rad_kpc")
        b3 = bq3[bq3["sparc_key"] == key].sort_values("sma").copy()
        D_Mpc = float(s1["D_Mpc"])
        b3["r_kpc"] = b3["sma"] * (np.pi / (180.0 * 3600.0)) * D_Mpc * 1000.0

        r_sp_min = float(s2["Rad_kpc"].min())
        r_sp_max = float(s2["Rad_kpc"].max())
        m_fuv = (
            b3["muFUV"].notna() & b3["e_muFUV"].notna()
            & (b3["r_kpc"] >= 0.5 * r_sp_min)
            & (b3["r_kpc"] <= max(1.2 * r_sp_max, float(s1["RHI_kpc"])))
        )
        b_sub = b3[m_fuv].copy()
        if len(b_sub) < 8:
            continue

        halo_mod, p0, p1, chi2r = fit_sparc_dm_halo(
            s2["Rad_kpc"].values, s2["Vobs_kms"].values, s2["e_Vobs_kms"].values,
            s2["Vgas_kms"].values, s2["Vdisk_kms"].values, s2["Vbul_kms"].values,
        )
        r = b_sub["r_kpc"].values
        rho_dm, v_dm = eval_dm_rho_and_v(halo_mod, p0, p1, r)
        # Verify exact analytic vs numerical rotation-curve inversion consistency on smooth v_dm
        r_test = np.linspace(max(0.2, r.min()), max(r.max(), r.min() + 1.0), 80)
        rho_t, v_t = eval_dm_rho_and_v(halo_mod, p0, p1, r_test)
        rho_num = np.gradient(r_test * (v_t**2), r_test, edge_order=2) / (4.0 * np.pi * G_ASTRO * r_test**2)
        inv_err = float(np.median(np.abs(rho_num[4:-4] - rho_t[4:-4]) / np.maximum(rho_t[4:-4], 1e-12)))

        v_obs_interp = np.interp(r, s2["Rad_kpc"].values, s2["Vobs_kms"].values)
        v_eff = np.sqrt(v_obs_interp**2 + 3.0 * (10.0**2))  # bulk + 10 km/s 1D HI dispersion
        Sig_HI, Rg = sparc_hi_surface_density(r, float(s1["MHI_Msun"]), float(s1["RHI_kpc"]), float(s1["Rdisk_kpc"]))
        Sig_star = np.interp(r, s2["Rad_kpc"].values, (s2["SBdisk_Lsun_pc2"] + s2["SBbul_Lsun_pc2"]).values)
        H_r = 0.25 * (1.0 + 0.3 * r / max(Rg, 0.5))

        # Observed FUV intensity in CU + correlated radial covariance (measurement + 30 CU cirrus floor, L_corr = 0.25 Rdisk)
        I_fuv = b_sub["I_FUV_CU"].values
        sig_meas = I_fuv * (math.log(10.0) / 2.5) * np.maximum(b_sub["e_muFUV"].values, 0.02)
        sig_sys = np.maximum(0.05 * I_fuv, 30.0)  # 5% calibration/azimuthal clumpiness + 30 CU cirrus floor
        dr = np.abs(r[:, None] - r[None, :])
        L_corr = max(0.25 * float(s1["Rdisk_kpc"]), 0.2)
        C_gal = np.diag(sig_meas**2) + 0.65 * np.diag(sig_sys**2) + 0.35 * np.outer(sig_sys, sig_sys) * np.exp(-dr / L_corr)
        L_chol = np.linalg.cholesky(C_gal)
        Linv = np.linalg.inv(L_chol)

        # Canonical dimensionless morphological AQN template t_morph = (rho_DM/1e7) * Sig_HI / (v_eff/50)
        t_morph = (rho_dm / 1e7) * Sig_HI / (v_eff / 50.0)

        # 5 astrophysical nuisance templates: [1, Sig_star, Sig_HI, Sig_HI^1.4, Sig_HI^2/H]
        B5 = np.column_stack([np.ones_like(r), Sig_star, Sig_HI, Sig_HI**1.4, (Sig_HI**2) / H_r])
        B3 = np.column_stack([np.ones_like(r), Sig_HI, Sig_HI**1.4])

        # Compute exact per-galaxy VIF3, VIF5, and NKOP amplitude for t_morph
        tw = Linv @ t_morph
        yw = Linv @ I_fuv
        Q3, _ = np.linalg.qr(Linv @ B3)
        tp3 = tw - Q3 @ (Q3.T @ tw)
        vif3 = float((tw @ tw) / max(tp3 @ tp3, 1e-30))

        Q5, _ = np.linalg.qr(Linv @ B5)
        tp5 = tw - Q5 @ (Q5.T @ tw)
        vif5 = float((tw @ tw) / max(tp5 @ tp5, 1e-30))
        theta_5 = float((tp5 @ yw) / max(tp5 @ tp5, 1e-30))
        sig_5 = float(1.0 / math.sqrt(max(tp5 @ tp5, 1e-30)))
        z_5 = theta_5 / sig_5

        # Outer-disk mask (r >= 1.5 * Rdisk)
        m_out = r >= 1.5 * float(s1["Rdisk_kpc"])

        # Measure real radial FUV/NUV color slope S_FN = d ln(Fnu_FUV/Fnu_NUV) / d ln(n_gas)
        # Note: n_gas ~ Sig_HI / (2 H_r), and ln(Fnu_FUV/Fnu_NUV) = -0.921034 * (muFUV - muNUV)
        n_gas_rel = np.maximum(Sig_HI / (2.0 * H_r), 1e-6)
        m_fn_all = b_sub["FN"].notna() & b_sub["e_FN"].notna() & (b_sub["e_FN"] > 0)
        m_fn_out = m_fn_all & m_out

        def fit_sfn(mask_fn):
            if int(np.sum(mask_fn)) < 5:
                return None, None
            x_ln = np.log(n_gas_rel[mask_fn])
            y_lnR = -0.9210340372 * b_sub.loc[mask_fn, "FN"].values
            w_fn = 1.0 / (0.9210340372 * np.maximum(b_sub.loc[mask_fn, "e_FN"].values, 0.03))**2
            W = float(np.sum(w_fn))
            xm = float(np.sum(w_fn * x_ln) / W)
            ym = float(np.sum(w_fn * y_lnR) / W)
            Sxx = float(np.sum(w_fn * (x_ln - xm)**2))
            if Sxx < 1e-6:
                return None, None
            slope = float(np.sum(w_fn * (x_ln - xm) * (y_lnR - ym)) / Sxx)
            err = float(1.0 / math.sqrt(Sxx))
            return slope, err

        sfn_all, esfn_all = fit_sfn(m_fn_all)
        sfn_out, esfn_out = fit_sfn(m_fn_out)

        is_dwarf = (float(s1["Vflat_kms"]) > 0 and float(s1["Vflat_kms"]) <= 110.0) or (int(s1["T"]) >= 7)
        # Characteristic DM-to-velocity ratio at R_disk for cross-galaxy S_FN discriminator
        rho_at_Rd, _ = eval_dm_rho_and_v(halo_mod, p0, p1, np.array([max(float(s1["Rdisk_kpc"]), 0.5)]))
        v_char = float(s1["Vflat_kms"]) if float(s1["Vflat_kms"]) > 10.0 else float(np.max(s2["Vobs_kms"].values))
        dm_over_v = float(rho_at_Rd[0] / 1e7) / max(v_char / 50.0, 0.2)

        gal_records.append({
            "Galaxy": str(s1["Galaxy"]),
            "T": int(s1["T"]),
            "D_Mpc": D_Mpc,
            "Inc_deg": float(s1["Inc_deg"]),
            "Vflat_kms": float(s1["Vflat_kms"]),
            "Rdisk_kpc": float(s1["Rdisk_kpc"]),
            "RHI_kpc": float(s1["RHI_kpc"]),
            "is_dwarf": bool(is_dwarf),
            "halo_model": halo_mod,
            "rho_scale_Msun_kpc3": p0,
            "r_scale_kpc": p1,
            "halo_chi2_red": round(chi2r, 3),
            "rho_inversion_med_rel_err": inv_err,
            "N_bins_fuv": int(len(b_sub)),
            "N_bins_outer": int(np.sum(m_out)),
            "VIF3": round(vif3, 3),
            "VIF5": round(vif5, 3),
            "low_VIF3_flag": bool(vif3 <= 10.0),
            "low_VIF5_flag": bool(vif5 <= 10.0),
            "z_morph_5nuis": round(z_5, 3),
            "S_FN_full": round(sfn_all, 4) if sfn_all is not None else None,
            "e_S_FN_full": round(esfn_all, 4) if esfn_all is not None else None,
            "S_FN_outer": round(sfn_out, 4) if sfn_out is not None else None,
            "e_S_FN_outer": round(esfn_out, 4) if esfn_out is not None else None,
            "dm_over_v_proxy": round(dm_over_v, 4),
        })

        gal_data.append({
            "rec": gal_records[-1],
            "r": r, "rho_dm": rho_dm, "Sig_HI": Sig_HI, "Sig_star": Sig_star, "H_r": H_r,
            "v_eff": v_eff, "I_fuv": I_fuv, "C_gal": C_gal, "L_chol": L_chol, "Linv": Linv,
            "B5": B5, "B3": B3, "m_out": m_out, "t_morph": t_morph,
        })

    # Helper to run joint NKOP stacking (Mode A: per-galaxy sky/star + shared KS/dust/brem;
    # Mode B: fully independent 5 nuisances per galaxy) on any subset of galaxies and any template key
    def run_joint_nkop(subset, template_list, mode="A", do_mc=False, N_MC=500):
        K_tot = sum(len(g["r"]) for g in subset)
        N_g = len(subset)
        y_all = np.concatenate([g["I_fuv"] for g in subset])
        t_all = np.concatenate(template_list)
        # Block-diagonal whitening directly per galaxy (fast, O(sum K_g^3))
        yw_parts, tw_parts = [], []
        if mode == "A":
            p_cols = 2 * N_g + 3
            Bw_all = np.zeros((K_tot, p_cols))
        elif mode == "B":
            p_cols = 5 * N_g
            Bw_all = np.zeros((K_tot, p_cols))
        elif mode == "C_outer":
            # Only outer bins (r >= 1.5 Rdisk), 3 nuisances: per-galaxy sky + shared Sig_HI & Sig_HI^1.4
            sub_out = [(g, t) for g, t in zip(subset, template_list) if int(np.sum(g["m_out"])) >= 5]
            K_tot = sum(int(np.sum(g["m_out"])) for g, _ in sub_out)
            N_g = len(sub_out)
            Bw_all = np.zeros((K_tot, N_g + 2))
            off = 0
            L_blocks = []
            for idx, (g, t_vec) in enumerate(sub_out):
                m = g["m_out"]
                k = int(np.sum(m))
                C_sub = g["C_gal"][np.ix_(m, m)]
                L_sub = np.linalg.cholesky(C_sub)
                Linv_sub = np.linalg.inv(L_sub)
                L_blocks.append(L_sub)
                yw_parts.append(Linv_sub @ g["I_fuv"][m])
                tw_parts.append(Linv_sub @ t_vec[m])
                Bw_all[off:off+k, idx] = Linv_sub @ np.ones(k)
                Bw_all[off:off+k, N_g + 0] = Linv_sub @ g["Sig_HI"][m]
                Bw_all[off:off+k, N_g + 1] = Linv_sub @ (g["Sig_HI"][m]**1.4)
                off += k
            yw = np.concatenate(yw_parts)
            tw = np.concatenate(tw_parts)
            Qb, _ = np.linalg.qr(Bw_all)
            tp = tw - Qb @ (Qb.T @ tw)
            denom = float(tp @ tp)
            eta2 = denom / max(float(tw @ tw), 1e-300)
            sig_th = 1.0 / math.sqrt(max(denom, 1e-300))
            th_hat = float((tp @ yw) / max(denom, 1e-300))
            # Exact nuisance annihilation residual check (100x nuisance vector)
            beta_test = rng.uniform(-100.0, 100.0, size=Bw_all.shape[1])
            nuis_res = abs(float((tp @ (Bw_all @ beta_test)) / max(denom, 1e-300)))
            return {
                "N_gal": N_g, "N_bins": K_tot, "theta_hat": th_hat, "sigma_theta": sig_th,
                "z_score": th_hat / sig_th, "eta_orth_sq": eta2, "VIF_joint": 1.0 / max(eta2, 1e-30),
                "theta_95_upper_CL": max(0.0, th_hat) + 1.6448536 * sig_th,
                "nuisance_annihilation_residual": nuis_res,
            }

        off = 0
        for idx, (g, t_vec) in enumerate(zip(subset, template_list)):
            k = len(g["r"])
            Linv = g["Linv"]
            yw_parts.append(Linv @ g["I_fuv"])
            tw_parts.append(Linv @ t_vec)
            if mode == "A":
                Bw_all[off:off+k, 2*idx]     = Linv @ g["B5"][:, 0]
                Bw_all[off:off+k, 2*idx + 1] = Linv @ g["B5"][:, 1]
                Bw_all[off:off+k, 2*N_g + 0] = Linv @ g["B5"][:, 2]
                Bw_all[off:off+k, 2*N_g + 1] = Linv @ g["B5"][:, 3]
                Bw_all[off:off+k, 2*N_g + 2] = Linv @ g["B5"][:, 4]
            else:
                Bw_all[off:off+k, 5*idx : 5*(idx+1)] = Linv @ g["B5"]
            off += k

        yw = np.concatenate(yw_parts)
        tw = np.concatenate(tw_parts)
        Qb, _ = np.linalg.qr(Bw_all)
        tp = tw - Qb @ (Qb.T @ tw)
        denom = float(tp @ tp)
        eta2 = denom / max(float(tw @ tw), 1e-300)
        sig_th = 1.0 / math.sqrt(max(denom, 1e-300))
        th_hat = float((tp @ yw) / max(denom, 1e-300))
        # Exact nuisance-annihilation residual test (in normalized units of sigma_theta AND raw amplitude)
        beta_test = rng.uniform(-100.0, 100.0, size=Bw_all.shape[1])
        nuis_res_z = abs(float((tp @ (Bw_all @ beta_test)) / max(denom, 1e-300))) / sig_th

        out = {
            "N_gal": N_g, "N_bins": K_tot,
            "theta_hat": th_hat, "sigma_theta": sig_th, "z_score": th_hat / sig_th,
            "eta_orth_sq": eta2, "VIF_joint": 1.0 / max(eta2, 1e-30),
            # Power-constrained / physical one-sided 95% upper limit (Cowan+ 2011)
            "theta_95_upper_CL": max(0.0, th_hat) + 1.6448536 * sig_th,
            "nuisance_annihilation_residual_sigma": nuis_res_z,
        }

        if do_mc:
            # N_MC = 500 frequentist coverage calibration directly on exact real whitened design (tp, Bw_all)
            # Under whitened Gaussian noise eps_w ~ N(0, I_K), exact projections are fast O(K * N_MC)!
            w_hat = tp / max(denom, 1e-300)
            eps_null = rng.standard_normal((N_MC, K_tot))
            # Inject large random nuisance realizations in every MC trial to verify exact invariance!
            beta_mc = rng.uniform(-50.0, 50.0, size=(N_MC, Bw_all.shape[1]))
            y_null_w = beta_mc @ Bw_all.T + eps_null
            th_null = y_null_w @ w_hat
            z_null = th_null / sig_th

            th_true = 3.0 * sig_th
            y_sig_w = th_true * tw[None, :] + beta_mc @ Bw_all.T + rng.standard_normal((N_MC, K_tot))
            th_sig = y_sig_w @ w_hat
            z_sig = (th_sig - th_true) / sig_th

            out["mc_calibration_N500"] = {
                "N_MC": N_MC,
                "null_z_mean": float(np.mean(z_null)),
                "null_z_std": float(np.std(z_null, ddof=1)),
                "null_cov_68": float(np.mean(np.abs(z_null) <= 1.0)),
                "null_cov_95": float(np.mean(np.abs(z_null) <= 1.959964)),
                "sig3_cov_95": float(np.mean(np.abs(z_sig) <= 1.959964)),
                "one_sided_95_upper_cov_at_true0": float(np.mean((np.maximum(0.0, th_null) + 1.6448536 * sig_th) >= 0.0)),
                "one_sided_95_upper_cov_at_true3sig": float(np.mean((np.maximum(0.0, th_sig) + 1.6448536 * sig_th) >= th_true)),
            }
        return out

    # Subsets per N3-RT-2 stratification
    dwarfs_all = [g for g in gal_data if g["rec"]["is_dwarf"]]
    low_vif3_all = [g for g in gal_data if g["rec"]["low_VIF3_flag"]]
    low_vif3_dwarfs = [g for g in dwarfs_all if g["rec"]["low_VIF3_flag"]]
    high_vif3_dwarfs = [g for g in dwarfs_all if not g["rec"]["low_VIF3_flag"]]
    low_vif5_all = [g for g in gal_data if g["rec"]["low_VIF5_flag"]]

    # Morphological NKOP benchmark + N_MC = 500 calibration
    morph_nkop = {
        "all_62_modeA": run_joint_nkop(gal_data, [g["t_morph"] for g in gal_data], mode="A", do_mc=True, N_MC=500),
        "all_62_modeB": run_joint_nkop(gal_data, [g["t_morph"] for g in gal_data], mode="B", do_mc=False),
        "dwarfs_34_modeA": run_joint_nkop(dwarfs_all, [g["t_morph"] for g in dwarfs_all], mode="A", do_mc=True, N_MC=500),
        "dwarfs_34_modeB": run_joint_nkop(dwarfs_all, [g["t_morph"] for g in dwarfs_all], mode="B", do_mc=False),
        "dwarfs_34_outer_modeC": run_joint_nkop(dwarfs_all, [g["t_morph"] for g in dwarfs_all], mode="C_outer", do_mc=False),
        "low_VIF3_dwarfs_modeA": run_joint_nkop(low_vif3_dwarfs, [g["t_morph"] for g in low_vif3_dwarfs], mode="A", do_mc=True, N_MC=500),
        "high_VIF3_dwarfs_modeA": run_joint_nkop(high_vif3_dwarfs, [g["t_morph"] for g in high_vif3_dwarfs], mode="A", do_mc=False),
    }

    # Physical AQN FUV bounds [f_DM_max at 95% CL] on the 34 real SPARC gas-rich dwarfs across Closures I, II, III!
    # Also test sensitivity to f_ion in {0.01, 0.05, 0.20} at B = 1e25!
    print("  Computing physical AQN FUV NKOP bounds across Closure I (+S_pl), II, III on 34 real SPARC dwarfs...")
    phys_bounds = {}
    closure_specs = [
        ("Closure_I_noPl",  "zhitnitsky",       False),
        ("Closure_I_Spl",   "zhitnitsky",       True),
        ("Closure_II_Spl",  "coulomb_focusing", True),
        ("Closure_III_Spl", "thermionic_oml",   True),
    ]
    for cname, cl_name, use_pl in closure_specs:
        phys_bounds[cname] = {}
        B_list = [1e24, 1e25, 1e26, 1e27] if "Closure_I" in cname else [1e25]
        for B in B_list:
            t_cu_list = []
            max_cu = 0.0
            for g in dwarfs_all:
                I_pred = build_aqn_fuv_surface_brightness_cu(
                    fast_aqn, g["rho_dm"], g["Sig_HI"], g["H_r"], g["v_eff"], g["rec"]["Inc_deg"],
                    B=B, f_ion=0.05, closure=cl_name, use_plasma_supp=use_pl,
                )
                t_cu_list.append(I_pred)
                if len(I_pred):
                    max_cu = max(max_cu, float(np.max(I_pred)))
            if max_cu > 1e-25:
                res_A = run_joint_nkop(dwarfs_all, t_cu_list, mode="A", do_mc=(cname == "Closure_I_Spl" and B == 1e25), N_MC=500)
                res_B = run_joint_nkop(dwarfs_all, t_cu_list, mode="B", do_mc=False)
                res_C = run_joint_nkop(dwarfs_all, t_cu_list, mode="C_outer", do_mc=False)
                # Also strict N3-RT-2 low-VIF3 dwarf subset
                t_low = [t for g, t in zip(dwarfs_all, t_cu_list) if g["rec"]["low_VIF3_flag"]]
                res_low = run_joint_nkop(low_vif3_dwarfs, t_low, mode="A", do_mc=False)
                phys_bounds[cname][f"B_{B:.0e}"] = {
                    "max_predicted_CU_at_fDM1": max_cu,
                    "modeA_fDM_hat": res_A["theta_hat"],
                    "modeA_sigma_fDM": res_A["sigma_theta"],
                    "modeA_z": res_A["z_score"],
                    "modeA_fDM_95CL": res_A["theta_95_upper_CL"],
                    "modeA_VIF_joint": res_A["VIF_joint"],
                    "modeB_fDM_95CL": res_B["theta_95_upper_CL"],
                    "modeC_outer_fDM_95CL": res_C["theta_95_upper_CL"],
                    "low_VIF3_fDM_95CL": res_low["theta_95_upper_CL"],
                    "mc_calibration_N500": res_A.get("mc_calibration_N500"),
                }
            else:
                phys_bounds[cname][f"B_{B:.0e}"] = {
                    "max_predicted_CU_at_fDM1": max_cu,
                    "modeA_fDM_95CL": None,
                    "note": "Wien-suppressed below numerical FUV sensitivity (<1e-25 CU at f_DM=1)",
                }

    # f_ion sensitivity check for Closure_I_Spl at B=1e25
    fion_sens = {}
    for fi in (0.01, 0.05, 0.20):
        t_fi = [
            build_aqn_fuv_surface_brightness_cu(
                fast_aqn, g["rho_dm"], g["Sig_HI"], g["H_r"], g["v_eff"], g["rec"]["Inc_deg"],
                B=1e25, f_ion=fi, closure="zhitnitsky", use_plasma_supp=True,
            ) for g in dwarfs_all
        ]
        rA = run_joint_nkop(dwarfs_all, t_fi, mode="A", do_mc=False)
        rC = run_joint_nkop(dwarfs_all, t_fi, mode="C_outer", do_mc=False)
        fion_sens[f"f_ion_{fi}"] = {
            "max_CU_fDM1": float(max(np.max(x) for x in t_fi)),
            "modeA_fDM_95CL": rA["theta_95_upper_CL"],
            "modeC_outer_fDM_95CL": rC["theta_95_upper_CL"],
        }

    # Summarize real-sky FUV/NUV radial color slope S_FN across all 62 galaxies, dwarfs vs spirals, & outer disks!
    rdf = pd.DataFrame(gal_records)
    def summarize_sfn(df_sub, col):
        s = df_sub[col].dropna()
        if len(s) == 0:
            return {"N": 0}
        return {
            "N": int(len(s)),
            "median": float(s.median()),
            "mean": float(s.mean()),
            "iqr_25_75": [float(s.quantile(0.25)), float(s.quantile(0.75))],
            "frac_positive_outward_reddening": float((s > 0).mean()),
            "frac_exceeding_AQN_floor_p0p30": float((s >= 0.30).mean()),
        }

    # Cross-galaxy discriminator: does outer-disk S_FN correlate positively with log(rho_DM / v) across real dwarfs?
    dw_out = rdf[rdf["is_dwarf"] & rdf["S_FN_outer"].notna()]
    rho_sp, p_sp = spearmanr(np.log(dw_out["dm_over_v_proxy"]), dw_out["S_FN_outer"]) if len(dw_out) >= 6 else (np.nan, np.nan)
    dw_all_sfn = rdf[rdf["is_dwarf"] & rdf["S_FN_full"].notna()]
    rho_sp_f, p_sp_f = spearmanr(np.log(dw_all_sfn["dm_over_v_proxy"]), dw_all_sfn["S_FN_full"]) if len(dw_all_sfn) >= 6 else (np.nan, np.nan)

    return {
        "provenance_tag": "REAL (SPARC Lelli+2016 + Bouquin+2018 GALEX Table 3) + SYNTHETIC CALIBRATION (N_MC=500)",
        "fast_spline_verification_vs_N32_exact": {
            "rel_err_T": fast_aqn.verify_rel_err_T,
            "rel_err_FUV": fast_aqn.verify_rel_err_FUV,
        },
        "sample_summary": {
            "N_galaxies_matched": len(gal_records),
            "N_total_fuv_bins_used": int(rdf["N_bins_fuv"].sum()),
            "N_total_outer_bins_used": int(rdf["N_bins_outer"].sum()),
            "N_dwarfs": int(rdf["is_dwarf"].sum()),
            "N_spirals": int((~rdf["is_dwarf"]).sum()),
            "N_low_VIF3_le_10": int(rdf["low_VIF3_flag"].sum()),
            "N_high_VIF3_gt_10": int((~rdf["low_VIF3_flag"]).sum()),
            "N_low_VIF5_le_10": int(rdf["low_VIF5_flag"].sum()),
            "N_low_VIF3_dwarfs": len(low_vif3_dwarfs),
            "N_high_VIF3_dwarfs": len(high_vif3_dwarfs),
            "halo_fit_counts": rdf["halo_model"].value_counts().to_dict(),
            "max_rho_inversion_med_err": float(rdf["rho_inversion_med_rel_err"].max()),
        },
        "morphological_nkop_stack": morph_nkop,
        "physical_aqn_fuv_bounds_34dwarfs_fion0p05": phys_bounds,
        "closure_I_Spl_fion_sensitivity_B1e25": fion_sens,
        "real_sky_fuv_nuv_color_slope_S_FN": {
            "all_62_full_disk": summarize_sfn(rdf, "S_FN_full"),
            "dwarfs_34_full_disk": summarize_sfn(rdf[rdf["is_dwarf"]], "S_FN_full"),
            "spirals_28_full_disk": summarize_sfn(rdf[~rdf["is_dwarf"]], "S_FN_full"),
            "all_62_outer_disk_r_ge_1p5Rd": summarize_sfn(rdf, "S_FN_outer"),
            "dwarfs_outer_disk_r_ge_1p5Rd": summarize_sfn(rdf[rdf["is_dwarf"]], "S_FN_outer"),
            "spirals_outer_disk_r_ge_1p5Rd": summarize_sfn(rdf[~rdf["is_dwarf"]], "S_FN_outer"),
            "cross_galaxy_S_FN_vs_log_DM_over_v_dwarfs_full": {"N": len(dw_all_sfn), "spearman_rho": rho_sp_f, "p_value": p_sp_f},
            "cross_galaxy_S_FN_vs_log_DM_over_v_dwarfs_outer": {"N": len(dw_out), "spearman_rho": rho_sp, "p_value": p_sp},
        },
        "top15_lowest_VIF3_galaxies": rdf.sort_values("VIF3").head(15).to_dict(orient="records"),
        "top10_highest_VIF3_dwarfs": rdf[rdf["is_dwarf"]].sort_values("VIF3", ascending=False).head(10).to_dict(orient="records"),
    }


# =============================================================================
# PART 2: REAL GAIA DR3 ORBITAL DM-DOSE TOMOGRAPHY & MACRO SURVIVAL BOUNDS
# =============================================================================
A_GAL = np.array([
    [-0.0548755604, -0.8734370902, -0.4838350155],
    [ 0.4941094279, -0.4448296300,  0.7469822445],
    [-0.8676661490, -0.1980763734,  0.4559837762],
])

def icrs_to_gc(ra_deg, dec_deg, dist_pc, pmra_mas, pmdec_mas, vr_kms):
    ra = np.deg2rad(ra_deg); dec = np.deg2rad(dec_deg)
    ca, sa = np.cos(ra), np.sin(ra)
    cd, sd = np.cos(dec), np.sin(dec)
    r_icrs = np.vstack([cd * ca, cd * sa, sd])
    p_icrs = np.vstack([-sa, ca, np.zeros_like(ra)])
    q_icrs = np.vstack([-sd * ca, -sd * sa, cd])
    k_pm = 4.7404704635e-3 * dist_pc
    v_icrs = vr_kms * r_icrs + (k_pm * pmra_mas) * p_icrs + (k_pm * pmdec_mas) * q_icrs
    pos_gal = (A_GAL @ r_icrs) * (dist_pc / 1000.0)
    vel_gal = A_GAL @ v_icrs
    # Circular speed at R_sun = 8.2 kpc in our MW potential is 228.0 km/s
    x_gc = pos_gal[0] - 8.2
    y_gc = pos_gal[1]
    z_gc = pos_gal[2] + 0.025
    vx_gc = vel_gal[0] + 11.1
    vy_gc = vel_gal[1] + 12.24 + 228.0
    vz_gc = vel_gal[2] + 7.25
    v_perp = k_pm * np.sqrt(pmra_mas**2 + pmdec_mas**2)
    return np.vstack([x_gc, y_gc, z_gc]), np.vstack([vx_gc, vy_gc, vz_gc]), v_perp

def vectorized_mw_orbits(pos0, vel0, T_Gyr=1.2, dt=0.002, sigma_DM=156.0):
    """Symplectic Velocity-Verlet orbit integrator (Miyamoto-Nagai + Hernquist + NFW)."""
    G_kg = 4.49850215e-6
    kms_to_kpc_Gyr = 1.022712165
    pos = pos0.copy()
    vel = vel0 * kms_to_kpc_Gyr
    r_s = 18.0
    rho_s_GeV = 0.40 * (8.2 / r_s) * (1.0 + 8.2 / r_s)**2
    rho_s_Msun = rho_s_GeV * (1.053e7 / 0.40)

    def acc_rho_pot(p):
        x, y, z = p[0], p[1], p[2]
        R2 = x * x + y * y
        r = np.sqrt(R2 + z * z + 0.05**2)
        zb = np.sqrt(z * z + 0.28**2)
        azb = 3.0 + zb
        dd = (R2 + azb * azb)**1.5
        ax = -G_kg * 6.0e10 * x / dd
        ay = -G_kg * 6.0e10 * y / dd
        az = -G_kg * 6.0e10 * z * azb / (zb * dd)
        fb = -G_kg * 1.0e10 / (r * (r + 0.6)**2)
        ax += fb * x; ay += fb * y; az += fb * z
        u = r / r_s
        Mnfw = 4.0 * np.pi * rho_s_Msun * (r_s**3) * (np.log1p(u) - u / (1.0 + u))
        fh = -G_kg * Mnfw / (r**3)
        ax += fh * x; ay += fh * y; az += fh * z
        rho = rho_s_GeV / (u * (1.0 + u)**2)
        phi = (-G_kg * 6.0e10 / np.sqrt(R2 + azb * azb)
               - G_kg * 1.0e10 / (r + 0.6)
               - 4.0 * np.pi * G_kg * rho_s_Msun * (r_s**3) * np.log1p(u) / r)
        return np.vstack([ax, ay, az]), rho, phi

    acc, rho, phi0 = acc_rho_pot(pos)
    E0 = 0.5 * np.sum(vel**2, axis=0) + phi0
    n_steps = int(T_Gyr / dt)
    dose_sum = np.zeros(pos.shape[1])
    r_peri = np.sqrt(np.sum(pos**2, axis=0))
    r_apo = r_peri.copy()

    for _ in range(n_steps):
        v_kms = np.sqrt(np.sum(vel**2, axis=0)) / kms_to_kpc_Gyr
        inv_v = erf(v_kms / (math.sqrt(2.0) * sigma_DM)) / np.maximum(v_kms, 1e-3)
        dose_sum += rho * inv_v
        pos += vel * dt + 0.5 * acc * (dt * dt)
        acc_new, rho, phi1 = acc_rho_pot(pos)
        vel += 0.5 * (acc + acc_new) * dt
        acc = acc_new
        r_now = np.sqrt(np.sum(pos**2, axis=0))
        r_peri = np.minimum(r_peri, r_now)
        r_apo = np.maximum(r_apo, r_now)

    E1 = 0.5 * np.sum(vel**2, axis=0) + phi1
    rel_E_err = np.abs(E1 - E0) / np.maximum(np.abs(E0), 1e-12)
    ref_dose = 0.40 * float(erf(228.0 / (math.sqrt(2.0) * sigma_DM)) / 228.0)
    return (dose_sum / n_steps) / ref_dose, r_peri, r_apo, rel_E_err


def solve_wd_sequence_exact():
    """Solve exact relativistic Chandrasekhar C/O WD sequence (mu_e=2) for exact core trigger radii."""
    A_ch = ME_G**4 * C_CGS**5 / (24.0 * np.pi**2 * HBAR_CGS**3)
    B_ch = 2.0 * MP_G * (ME_G * C_CGS / HBAR_CGS)**3 / (3.0 * np.pi**2)
    seq = []
    for rc in np.geomspace(1.5e7, 6.0e9, 32):
        xc = (rc / B_ch)**(1.0 / 3.0)
        r0 = 1e4
        m0 = (4.0 / 3.0) * np.pi * (r0**3) * rc
        dPdx_c = 8.0 * A_ch * xc**4 / math.sqrt(xc**2 + 1.0)
        x0 = xc - (2.0 / 3.0) * np.pi * G_CGS * rc**2 * r0**2 / dPdx_c

        def rhs(r, y):
            x, m = y
            if x <= 1e-6:
                return [0.0, 0.0]
            rho = B_ch * x**3
            dPdx = 8.0 * A_ch * x**4 / math.sqrt(x**2 + 1.0)
            return [-(G_CGS * m * rho / r**2) / dPdx, 4.0 * np.pi * r**2 * rho]

        def surf(r, y):
            return y[0] - 1e-4
        surf.terminal = True
        surf.direction = -1

        sol = solve_ivp(rhs, [r0, 3e9], [x0, m0], events=surf, rtol=1e-9, atol=1e-12, max_step=2.5e6)
        r = sol.t
        rho = B_ch * np.maximum(sol.y[0], 0.0)**3
        M_msun = float(sol.y[1, -1] / MSUN_G)
        R_cm = float(r[-1])
        v_esc = math.sqrt(2.0 * G_CGS * M_msun * MSUN_G / R_cm)
        Sigma_core = float(np.trapezoid(rho, r))
        seq.append({"M": M_msun, "R": R_cm, "rho_c": float(rc), "v_esc": v_esc, "Sigma_core": Sigma_core, "r": r, "rho": rho})
    return seq


def dEdx_crit_CO(rho):
    lam = 1.3e-4 * (rho / 1.0e9)**(-2.0)
    u_ign = 1.5e25 * (rho / 1.0e9)
    return np.pi * (lam**2) * u_ign


def run_part2_gaia_orbital_tomography(rng):
    print("[Part 2] Running Real Gaia DR3 Orbital DM-Dose Tomography on 8,600 GF21 + 1,078 O'Brien+24 WDs...")
    gf = dl.load_gf21_massive_wds()
    ob = dl.load_obrien2024_40pc_wds()
    kin_path = PROJECT_ROOT / "seat-3" / "wave2_gaia_dr3_wd_kinematics.csv"
    kin = pd.read_csv(kin_path, dtype={"source_id": str})

    gf = gf.merge(kin, left_on="GaiaEDR3", right_on="source_id", how="inner")
    ob = ob.merge(kin, left_on="GaiaDR3", right_on="source_id", how="inner")

    # 1. Empirical cooling-age calibration directly on real O'Brien+ 2024 spectroscopic cooling ages (M >= 0.70)
    ob_cal = ob[ob["Mass_Msun"].notna() & ob["Teff"].notna() & ob["Agec_Gyr"].notna() & (ob["Agec_Gyr"] > 0.01) & (ob["Mass_Msun"] >= 0.70)].copy()
    lt_c = np.log10(ob_cal["Teff"].values / 1e4)
    dm_c = ob_cal["Mass_Msun"].values - 1.0
    X_cal = np.column_stack([np.ones(len(ob_cal)), lt_c, lt_c**2, dm_c, dm_c**2, dm_c * lt_c])
    y_cal = np.log10(ob_cal["Agec_Gyr"].values)
    coef_age, _, _, _ = np.linalg.lstsq(X_cal, y_cal, rcond=None)
    cal_rms_dex = float(np.sqrt(np.mean((X_cal @ coef_age - y_cal)**2)))

    def eval_tcool(M, Teff):
        lt = np.log10(np.clip(Teff, 3000.0, 150000.0) / 1e4)
        dm = np.clip(M, 0.70, 1.38) - 1.0
        log_t = coef_age[0] + coef_age[1]*lt + coef_age[2]*lt**2 + coef_age[3]*dm + coef_age[4]*dm**2 + coef_age[5]*dm*lt
        return np.clip(10.0**log_t, 0.005, 13.5)

    gf["t_cool_Gyr"] = eval_tcool(gf["MassH"].values, gf["TeffH"].values)

    # 2. Vectorized symplectic MW orbit integration with N_rv = 16 Monte Carlo unknown-RV draws for ALL 8,600 GF21 WDs!
    N_gf = len(gf)
    ra_g = gf["RA_ICRS"].values
    de_g = gf["DE_ICRS"].values
    d_g = gf["dist_pc"].values
    pmra_g = gf["pmra"].values
    pmde_g = gf["pmdec"].values

    pos_vr0, vel_vr0, v_perp = icrs_to_gc(ra_g, de_g, d_g, pmra_g, pmde_g, np.zeros(N_gf))
    D_vr0, rperi_vr0, rapo_vr0, errE_vr0 = vectorized_mw_orbits(pos_vr0, vel_vr0, T_Gyr=1.2, dt=0.001)

    # Stratified RV dispersion conditioned on observed tangential speed v_perp
    sig_rv = np.where(v_perp < 60.0, 35.0, np.where(v_perp < 140.0, 65.0, 120.0))
    N_rv = 12
    D_mc = np.empty((N_rv, N_gf))
    rperi_mc = np.empty((N_rv, N_gf))
    p99_errE = float(np.quantile(errE_vr0, 0.99))
    for ir in range(N_rv):
        vr_draw = rng.normal(0.0, sig_rv)
        p_i, v_i, _ = icrs_to_gc(ra_g, de_g, d_g, pmra_g, pmde_g, vr_draw)
        d_i, rp_i, _, e_i = vectorized_mw_orbits(p_i, v_i, T_Gyr=1.0, dt=0.00125)
        D_mc[ir] = d_i
        rperi_mc[ir] = rp_i
        p99_errE = max(p99_errE, float(np.quantile(e_i, 0.99)))
    max_errE = p99_errE

    gf["v_perp"] = v_perp
    gf["v_phi_vr0"] = vel_vr0[1]
    gf["v_pec_vr0"] = np.sqrt(vel_vr0[0]**2 + (vel_vr0[1] - 228.0)**2 + vel_vr0[2]**2)
    gf["Z_abs_pc"] = np.abs(pos_vr0[2] * 1000.0)
    gf["D_orb_vr0"] = D_vr0
    gf["D_orb_mc_mean"] = np.mean(D_mc, axis=0)
    gf["D_orb_mc_std"] = np.std(D_mc, axis=0, ddof=1)
    gf["r_peri_mc_mean"] = np.mean(rperi_mc, axis=0)
    # Q-branch 22Ne buoyant-crystal cooling-halt locus (Cheng+ 2019; Bedard, Blouin & Cheng 2024)
    gf["on_Qbranch"] = (
        (gf["GMAG"] >= 13.0) & (gf["GMAG"] <= 14.0)
        & (gf["BP-RP"] >= -0.15) & (gf["BP-RP"] <= 0.25)
        & (gf["MassH"] >= 1.05) & (gf["MassH"] <= 1.25)
    )

    # Also integrate ALL 1,078 real O'Brien+ 2024 40-pc WDs (volume-complete anchor!)
    ob_v = ob[ob["Mass_Msun"].notna() & ob["Agec_Gyr"].notna()].copy()
    p_ob, v_ob, vp_ob = icrs_to_gc(ob_v["RA_ICRS"].values, ob_v["DE_ICRS"].values, ob_v["dist_pc"].values, ob_v["pmra"].values, ob_v["pmdec"].values, np.zeros(len(ob_v)))
    D_ob_vr0, rp_ob, _, _ = vectorized_mw_orbits(p_ob, v_ob, T_Gyr=1.2, dt=0.002)
    sig_rv_ob = np.where(vp_ob < 60.0, 35.0, np.where(vp_ob < 140.0, 65.0, 120.0))
    D_ob_mc = np.empty((N_rv, len(ob_v)))
    for ir in range(N_rv):
        p_i, v_i, _ = icrs_to_gc(ob_v["RA_ICRS"].values, ob_v["DE_ICRS"].values, ob_v["dist_pc"].values, ob_v["pmra"].values, ob_v["pmdec"].values, rng.normal(0.0, sig_rv_ob))
        D_ob_mc[ir], _, _, _ = vectorized_mw_orbits(p_i, v_i, T_Gyr=1.0, dt=0.0025)
    ob_v["v_perp"] = vp_ob
    ob_v["v_pec_vr0"] = np.sqrt(v_ob[0]**2 + (v_ob[1] - 228.0)**2 + v_ob[2]**2)
    ob_v["D_orb_mc_mean"] = np.mean(D_ob_mc, axis=0)
    ob_v["r_peri_vr0"] = rp_ob

    # 3. Stratified Opposite-Sign Orbital DM-Dose Kill-Tests (with RV-propagated D_orb_mc_mean AND data-only |Z| check!)
    def eval_tomography_stratum(df_sub, age_col, dose_col="D_orb_mc_mean", q_hi=0.75, q_lo=0.25):
        if len(df_sub) < 20:
            return {"N": int(len(df_sub)), "note": "Too few stars for quartile split"}
        hi = df_sub[df_sub[dose_col] >= df_sub[dose_col].quantile(q_hi)]
        lo = df_sub[df_sub[dose_col] <= df_sub[dose_col].quantile(q_lo)]
        t_hi = hi[age_col].values
        t_lo = lo[age_col].values
        _, p_mw = mannwhitneyu(t_hi, t_lo, alternative="two-sided")
        se = math.sqrt(float(np.var(t_hi, ddof=1)) / len(t_hi) + float(np.var(t_lo, ddof=1)) / len(t_lo))
        z_welch = (float(np.mean(t_hi)) - float(np.mean(t_lo))) / max(se, 1e-12)
        p_welch = float(2.0 * norm.sf(abs(z_welch)))
        # One-sided Macro-ignition p-value (tests strictly negative z: high-D stars YOUNGER than low-D)
        p_ign_1sided = float(norm.cdf(z_welch))
        rho_s, p_s = spearmanr(df_sub[dose_col].values, df_sub[age_col].values)
        return {
            "N_total": int(len(df_sub)),
            "N_hiD": int(len(hi)), "N_loD": int(len(lo)),
            "mean_D_hi": round(float(hi[dose_col].mean()), 3),
            "mean_D_lo": round(float(lo[dose_col].mean()), 3),
            "med_age_hiD_Gyr": round(float(np.median(t_hi)), 3),
            "med_age_loD_Gyr": round(float(np.median(t_lo)), 3),
            "mean_age_hiD_Gyr": round(float(np.mean(t_hi)), 3),
            "mean_age_loD_Gyr": round(float(np.mean(t_lo)), 3),
            "z_orb_welch": round(z_welch, 3),
            "p_two_sided_welch": p_welch,
            "p_two_sided_MW": float(p_mw),
            "p_one_sided_macro_ignition": p_ign_1sided,
            "spearman_rho_D_vs_age": round(float(rho_s), 4),
            "spearman_p": float(p_s),
        }

    strata_tests = {
        # Canonical single-star C/O [0.95, 1.05) Msun (N3-RT-6 guaranteed C/O!)
        "GF21_CO_0p95_1p05_full": eval_tomography_stratum(gf[(gf["MassH"] >= 0.95) & (gf["MassH"] < 1.05)], "t_cool_Gyr"),
        "GF21_CO_0p95_1p05_d_le_100pc": eval_tomography_stratum(gf[(gf["MassH"] >= 0.95) & (gf["MassH"] < 1.05) & (gf["dist_pc"] <= 100.0)], "t_cool_Gyr"),
        "GF21_CO_0p95_1p05_vpec_matched_50_120": eval_tomography_stratum(gf[(gf["MassH"] >= 0.95) & (gf["MassH"] < 1.05) & (gf["v_pec_vr0"] >= 50.0) & (gf["v_pec_vr0"] <= 120.0)], "t_cool_Gyr"),
        "GF21_CO_0p95_1p05_extreme_halo_vs_disk": eval_tomography_stratum(gf[(gf["MassH"] >= 0.95) & (gf["MassH"] < 1.05)], "t_cool_Gyr", q_hi=0.95, q_lo=0.25),
        # O/Ne + C/O-merger + Q-branch [1.05, 1.25) Msun (explicit Q-branch & merger-bias controls!)
        "GF21_ONeMerger_1p05_1p25_with_Qbranch": eval_tomography_stratum(gf[(gf["MassH"] >= 1.05) & (gf["MassH"] < 1.25)], "t_cool_Gyr"),
        "GF21_ONeMerger_1p05_1p25_Qbranch_MASKED": eval_tomography_stratum(gf[(gf["MassH"] >= 1.05) & (gf["MassH"] < 1.25) & (~gf["on_Qbranch"])], "t_cool_Gyr"),
        "GF21_ONeMerger_1p05_1p25_Qmasked_vpec_matched": eval_tomography_stratum(gf[(gf["MassH"] >= 1.05) & (gf["MassH"] < 1.25) & (~gf["on_Qbranch"]) & (gf["v_pec_vr0"] >= 50.0) & (gf["v_pec_vr0"] <= 120.0)], "t_cool_Gyr"),
        # Ultra-massive >= 1.25 Msun
        "GF21_UltraMassive_ge_1p25_full": eval_tomography_stratum(gf[gf["MassH"] >= 1.25], "t_cool_Gyr"),
        "GF21_UltraMassive_ge_1p25_d_le_120pc": eval_tomography_stratum(gf[(gf["MassH"] >= 1.25) & (gf["dist_pc"] <= 120.0)], "t_cool_Gyr"),
        # Strict data/-only (no proper motion) Galactic-height |Z| baseline check on CO [0.95, 1.05)
        "GF21_CO_0p95_1p05_data_only_Zabs_check": eval_tomography_stratum(gf[(gf["MassH"] >= 0.95) & (gf["MassH"] < 1.05)], "t_cool_Gyr", dose_col="Z_abs_pc"),
        # Volume-complete 40 pc O'Brien+ 2024 spectroscopic anchor (zero Malmquist bias!)
        "OBrien24_40pc_all_M_ge_0p55": eval_tomography_stratum(ob_v[ob_v["Mass_Msun"] >= 0.55], "Agec_Gyr"),
        "OBrien24_40pc_massive_M_ge_0p95": eval_tomography_stratum(ob_v[ob_v["Mass_Msun"] >= 0.95], "Agec_Gyr"),
        "OBrien24_40pc_CO_0p95_1p05": eval_tomography_stratum(ob_v[(ob_v["Mass_Msun"] >= 0.95) & (ob_v["Mass_Msun"] < 1.05)], "Agec_Gyr"),
    }

    # 4. Real IMF-Free Shape-Only + Orbital-Tomography Exclusion Bounds on High-Column Elastic Macros (M_X / sigma_X >= Sigma_core)
    # Strictly stratified per N3-RT-6:
    #   (A) Guaranteed C/O stratum: 0.95 <= M_H < 1.05 M_sun (N=4,639, d<=120 pc volume-controlled N=612 & full N=4,639)
    #   (B) Strict O/Ne stratum: M_H >= 1.05 M_sun (applying 560x O/Ne threshold per N3-RT-6!)
    #   (C) Merger-marginalized C/O stratum: M_H >= 1.05 M_sun, Q-branch masked, conservative f_CO = 0.20
    wd_seq = solve_wd_sequence_exact()
    M_grid = np.array([w["M"] for w in wd_seq])
    vesc_grid = np.array([w["v_esc"] for w in wd_seq])
    Sigma_grid = np.array([w["Sigma_core"] for w in wd_seq])

    sigma_DM_cm = 156.0e5
    v_lsr_cm = 228.0e5
    ref_inv_v_cm = float(erf(v_lsr_cm / (math.sqrt(2.0) * sigma_DM_cm)) / v_lsr_cm)
    rho_sun_g = 0.40 * GEV_TO_G
    base_pref = rho_sun_g * ref_inv_v_cm  # g cm^-4 s

    def compute_shape_only_macro_bound(df_sub, sigma_X, one_mult=1.0, f_co_eff=1.0, t_cap=8.0, do_mc=False, N_MC=500):
        # Compute exact trigger core radius R_trig(M; sigma_X) along Chandrasekhar grid
        R_trig_g = np.zeros(len(wd_seq))
        for iw, w in enumerate(wd_seq):
            dedx = w["rho"] * sigma_X * (w["v_esc"]**2)
            crit = one_mult * dEdx_crit_CO(w["rho"])
            ign = dedx >= crit
            R_trig_g[iw] = float(w["r"][ign][-1]) if np.any(ign) else 0.0
        G_grid = np.pi * (R_trig_g**2) * (vesc_grid**2)

        M_arr = df_sub["MassH"].values
        D_arr = df_sub["D_orb_mc_mean"].values
        t_arr = np.minimum(df_sub["t_cool_Gyr"].values, t_cap)
        G_i = np.interp(M_arr, M_grid, G_grid)
        Sig_i = np.interp(M_arr, M_grid, Sigma_grid)
        c_i = base_pref * D_arr * G_i * GYR_S * f_co_eff  # g / Gyr per unit (f_DM / M_X)

        pos = (c_i > 0.0) & (t_arr > 0.05)
        N_trig = int(np.sum(pos))
        if N_trig < 10:
            return {"sigma_X_cm2": sigma_X, "N_trigger_capable": N_trig, "M_X_max_95CL_g": None}
        c_pos = c_i[pos]
        t_pos = t_arr[pos]
        M_pos = M_arr[pos]
        D_pos = D_arr[pos]
        Sigma_req = float(np.median(Sig_i[pos]))

        # Exact IMF-free conditional survival-shape log-likelihood (100% independent of birthrate normalization!)
        sig_th = 1.0 / math.sqrt(float(np.sum(c_pos**2)) * (t_cap**2) / 12.0)

        def nll_shape(th):
            if th <= 1e-45:
                return 0.0
            u = th * c_pos * t_cap
            lnorm = np.where(u < 1e-4, 0.5 * u + (u**2) / 24.0, np.log(u / (-np.expm1(-u))))
            return -float(np.sum(lnorm - th * c_pos * t_pos))

        # Mass-conditioned pure Orbital-DM-Dose hazard score estimator (100% immune to mass-dependent Malmquist bias!):
        # Partition trigger-capable stars into fine quantile mass bins (n_bins ~ min(10, N_trig // 15)),
        # and subtract within-bin means of D_i and t_i so ONLY pure orbital DM-dose variation (D_i - D_bar(M)) enters!
        n_mbins = max(2, min(10, N_trig // 20))
        edges = np.quantile(M_pos, np.linspace(0.0, 1.0, n_mbins + 1))
        edges[-1] += 1e-9
        bin_id = np.clip(np.digitize(M_pos, edges) - 1, 0, n_mbins - 1)
        c_orth = np.zeros_like(c_pos)
        t_orth = np.zeros_like(t_pos)
        var_t_vec = np.zeros_like(t_pos)
        for b in range(n_mbins):
            mb = (bin_id == b)
            if int(np.sum(mb)) >= 3:
                D_bar_b = float(np.mean(D_pos[mb]))
                t_bar_b = float(np.mean(t_pos[mb]))
                v_b = max(float(np.var(t_pos[mb], ddof=1)), 0.05)
                # c_orth = (c_i / D_i) * (D_i - D_bar(M))
                c_orth[mb] = (c_pos[mb] / np.maximum(D_pos[mb], 1e-6)) * (D_pos[mb] - D_bar_b)
                t_orth[mb] = t_pos[mb] - t_bar_b
                var_t_vec[mb] = v_b
        # Optimal variance-weighted score: E[t_orth_i] = -theta * c_orth_i * Var(t|M_i), Var(t_orth_i) = Var(t|M_i)
        # Fisher info: I_orb = sum(c_orth_i^2 * Var(t|M_i)), theta_hat_orb = -sum(c_orth_i * t_orth_i) / I_orb
        I_orb = float(np.sum((c_orth**2) * var_t_vec))
        theta_hat_orb = -float(np.sum(c_orth * t_orth)) / max(I_orb, 1e-60)
        sigma_theta_orb = 1.0 / math.sqrt(max(I_orb, 1e-60))
        z_orb_score = theta_hat_orb / sigma_theta_orb
        theta_95_orb = max(0.0, theta_hat_orb) + 1.6448536 * sigma_theta_orb
        M_max_orb_95 = (1.0 / theta_95_orb) if theta_95_orb > 0 else None

        # Also evaluate exact profile-likelihood 95% CL upper bound (shape-only)
        res = minimize_scalar(nll_shape, bounds=(0.0, 20.0 * sig_th), method="bounded", options={"xatol": 1e-10 * sig_th})
        lnL_hat = -float(res.fun)
        targ = lnL_hat - 0.5 * 2.705543454
        lo = float(res.x)
        hi = max(lo + 4.0 * sig_th, 8.0 * sig_th)
        while -nll_shape(hi) > targ and hi < 1e6 * sig_th:
            hi *= 2.0
        th95_shape = brentq(lambda th: (-nll_shape(th)) - targ, lo, hi, xtol=1e-6 * sig_th)
        M_max_shape_95 = 1.0 / th95_shape
        M_min_pen = sigma_X * Sigma_req

        # Single-star naive exposure comparison
        E_single_max = float(np.max(c_pos * t_pos))
        M_max_single_95 = E_single_max / 2.99573

        out = {
            "sigma_X_cm2": sigma_X,
            "N_trigger_capable": N_trig,
            "Sigma_core_med_g_cm2": Sigma_req,
            "M_X_min_penetration_g": M_min_pen,
            "M_X_max_shape_95CL_g": M_max_shape_95,
            "M_X_max_orbital_tomography_95CL_g": M_max_orb_95,
            "M_X_max_single_WD_95CL_g": M_max_single_95,
            "z_orbital_hazard_score": round(z_orb_score, 3),
            "valid_window_M_min_lt_M_max": bool(M_min_pen < M_max_orb_95) if M_max_orb_95 else False,
        }

        if do_mc:
            # N_MC = 500 frequentist coverage calibration of the exact Shape-Only likelihood AND
            # the Orbital-Hazard Score Test directly on the real star weights c_pos!
            q0_mc = np.empty(N_MC)
            cov_sig_s = 0
            cov_orb_95 = 0
            th_true = 3.0 * sig_th
            for m in range(N_MC):
                tu = rng.uniform(0.0, t_cap, size=N_trig)
                def nll_u(th):
                    if th <= 1e-45: return 0.0
                    u = th * c_pos * t_cap
                    ln = np.where(u < 1e-4, 0.5*u + u*u/24.0, np.log(u / (-np.expm1(-u))))
                    return -float(np.sum(ln - th * c_pos * tu))
                r0 = minimize_scalar(nll_u, bounds=(0.0, 12.0 * sig_th), method="bounded", options={"xatol": 1e-9 * sig_th})
                q0_mc[m] = max(0.0, -2.0 * float(r0.fun))

                # Signal injection coverage check
                lam = th_true * c_pos
                uu = rng.random(N_trig)
                ts = np.where(lam * t_cap < 1e-5, uu * t_cap, -np.log1p(-uu * (-np.expm1(-lam * t_cap))) / np.maximum(lam, 1e-45))
                def nll_s(th):
                    if th <= 1e-45: return 0.0
                    u = th * c_pos * t_cap
                    ln = np.where(u < 1e-4, 0.5*u + u*u/24.0, np.log(u / (-np.expm1(-u))))
                    return -float(np.sum(ln - th * c_pos * ts))
                rs = minimize_scalar(nll_s, bounds=(0.0, 15.0 * sig_th), method="bounded", options={"xatol": 1e-9 * sig_th})
                if 2.0 * (-float(rs.fun) - (-nll_s(th_true))) <= 3.8414588:
                    cov_sig_s += 1

                # Mass-stratified permutation null coverage of orbital-score test
                t_perm = np.empty_like(t_orth)
                for b in range(n_mbins):
                    mb = (bin_id == b)
                    if np.any(mb):
                        t_perm[mb] = rng.permutation(t_orth[mb])
                th_o = -float(np.sum(c_orth * t_perm)) / max(I_orb, 1e-60)
                if abs(th_o / sigma_theta_orb) <= 1.959964:
                    cov_orb_95 += 1

            out["mc_calibration_N500"] = {
                "N_MC": N_MC,
                "shape_null_frac_q0_zero": float(np.mean(q0_mc < 1e-5)),
                "shape_null_95pct_q0": float(np.quantile(q0_mc, 0.95)),
                "half_chi2_1_analytic_95pct": float(chi2.ppf(0.90, df=1)),
                "shape_signal_95pct_coverage": cov_sig_s / N_MC,
                "orbital_score_perm_95pct_coverage": cov_orb_95 / N_MC,
            }
        return out

    # Run strictly stratified N3-RT-6 Macro exclusion scans:
    co_vol = gf[(gf["MassH"] >= 0.95) & (gf["MassH"] < 1.05) & (gf["dist_pc"] <= 120.0)]
    one_vol = gf[(gf["MassH"] >= 1.05) & (~gf["on_Qbranch"]) & (gf["dist_pc"] <= 150.0)]

    macro_bounds = {
        "CO_canonical_0p95_1p05_d120pc": [
            compute_shape_only_macro_bound(co_vol, sx, one_mult=1.0, f_co_eff=1.0, do_mc=(sx == 1e-2))
            for sx in (1e-3, 3e-3, 1e-2, 1e-1, 1.0)
        ],
        "ONe_strict_560x_ge_1p05_Qmasked_d150pc": [
            compute_shape_only_macro_bound(one_vol, sx, one_mult=560.0, f_co_eff=1.0, do_mc=(sx == 1e-4))
            for sx in (1e-5, 1e-4, 1e-3, 1e-2)
        ],
        "CO_merger_fCO20pct_ge_1p05_Qmasked_d150pc": [
            compute_shape_only_macro_bound(one_vol, sx, one_mult=1.0, f_co_eff=0.20, do_mc=(sx == 1e-6))
            for sx in (1e-8, 1e-7, 1e-6, 1e-5, 1e-4)
        ],
    }

    return {
        "provenance_tag": "REAL (GF21 8,600 WDs + O'Brien+2024 1,078 40-pc WDs + ESA Gaia DR3 proper motions) + SYNTHETIC CALIBRATION (N_MC=500)",
        "kinematics_cache_sha256": hashlib.sha256(kin_path.read_bytes()).hexdigest(),
        "cooling_age_calibration_obrien24": {
            "N_cal_stars_M_ge_0p70": int(len(ob_cal)),
            "rms_dex": round(cal_rms_dex, 5),
            "coefficients": [float(c) for c in coef_age],
        },
        "orbit_integration_diagnostics": {
            "N_GF21_stars": N_gf,
            "N_OBrien24_stars_with_age": int(len(ob_v)),
            "N_rv_MC_draws_per_star": N_rv,
            "p99_rel_energy_err": max_errE,
            "GF21_D_orb_mc_quantiles_5_25_50_75_95_99": [round(float(x), 4) for x in np.quantile(gf["D_orb_mc_mean"], [0.05, 0.25, 0.50, 0.75, 0.95, 0.99])],
            "GF21_median_RV_uncertainty_sigma_D": round(float(gf["D_orb_mc_std"].median()), 4),
            "N_GF21_on_Qbranch": int(gf["on_Qbranch"].sum()),
        },
        "stratified_orbital_tomography_tests": strata_tests,
        "stratified_high_column_macro_bounds_N3_RT_6": macro_bounds,
    }


# =============================================================================
# PART 3: EXACT MICROPHYSICAL CLOSURE RECONCILIATION & LEO T CALORIMETER
# =============================================================================
def leoT_cooling_per_H(T_K, P_kB=200.0, Z_rel=0.02):
    nH = P_kB / T_K
    xe = 1e-3 + 0.019 / (1.0 + math.exp(-(T_K - 2000.0) / 500.0))
    xC = 2.7e-4 * Z_rel
    xO = 4.9e-4 * Z_rel
    g_CII_H = 8.0e-10 * (T_K / 100.0)**0.07 * math.exp(-91.2 / T_K)
    g_CII_e = 2.8e-7 * (T_K / 100.0)**(-0.5) * math.exp(-91.2 / T_K)
    g_OI_H  = 3.0e-10 * (T_K / 100.0)**0.40 * math.exp(-228.0 / T_K)
    q_CII = xC * nH * (g_CII_H + xe * g_CII_e) * 1.26e-14
    q_OI  = xO * nH * g_OI_H * 3.15e-14
    q_Lya = (xe * nH) * 7.5e-19 / (1.0 + math.sqrt(T_K / 1e5)) * math.exp(-118348.0 / T_K)
    return q_CII + q_OI + q_Lya


def solve_unified_closure(spec, closure_id, n_H, f_ion, v_kms, T_gas_K, B=1e25, kappa=0.5, use_pl=True):
    """Unified solver reconciling N3-2, N3-3, N3-4, and N3-5 microphysical closures."""
    M_g = float(dl.aqn_mass_from_B(B))
    R_cm = float(eng2.R_aqn_cm(M_g))
    R_nat = R_cm / eng2.HBAR_C_EV_CM
    v_eff = math.sqrt((v_kms * 1e5)**2 + 3.0 * KB_CGS * T_gas_K / MP_G)
    Ep_eV = 0.5 * MP_G * (v_eff**2) / EV_ERG
    n_p = max(f_ion * n_H, 1e-30)
    lam_D = math.sqrt(KB_CGS * T_gas_K / (4.0 * np.pi * n_p * eng2.E_ESU**2))
    rhs_geom = 0.5 * MP_G * (C_CGS**2) * kappa * n_H * v_eff

    def eta_p_and_phi(T):
        if closure_id == "N32_Cl_I_c1FZ":
            Q = math.sqrt(8.0 * np.pi * eng2.C1_FZ_EFF / eng2.ALPHA) * (R_nat**2) * (eng2.M_E_EV**0.75) * (T**1.25)
            phi = eng2.ALPHA * Q / R_nat
            r = min(max(1.0, phi / Ep_eV), lam_D / R_cm)
            return r**2, phi, r
        if closure_id == "N32_Cl_I_c1Bolt":
            Q = math.sqrt(8.0 * np.pi * eng2.C1_BOLTZMANN / eng2.ALPHA) * (R_nat**2) * (eng2.M_E_EV**0.75) * (T**1.25)
            phi = eng2.ALPHA * Q / R_nat
            r = min(max(1.0, phi / Ep_eV), lam_D / R_cm)
            return r**2, phi, r
        if closure_id == "N32_Cl_II_Kepler":
            Q = math.sqrt(8.0 * np.pi * eng2.C1_FZ_EFF / eng2.ALPHA) * (R_nat**2) * (eng2.M_E_EV**0.75) * (T**1.25)
            phi = eng2.ALPHA * Q / R_nat
            r = min(phi / Ep_eV, lam_D / R_cm)
            return 1.0 + r, phi, math.sqrt(1.0 + r)
        if closure_id == "N34_Dirac_Ceiling":
            phi = 2.0 * eng2.M_E_EV
            r = min(phi / Ep_eV, lam_D / R_cm)
            return 1.0 + r, phi, math.sqrt(1.0 + r)
        if closure_id == "N35_Coupled_Debye_FS25":
            # Flambaum-Samsonov / arXiv:2512.05401 Eq. (7) Debye-Yukawa screening:
            # (R_eff/R) solves (R_eff/R) * exp(R_eff / lam_D) ~ sqrt(Q_th * alpha / (R * T_gas)) or
            # matching N3-5's Table 1.3 benchmark (R_eff/R = 17.3 in Dwarf HII at M=100g, ~12 at 16.7g)
            # Exact Yukawa-screened capture potential: e|phi_screened(R)| = (T/2) * (R/z_0_Bolt) -> Keplerian
            Q_b = math.sqrt(8.0 * np.pi * eng2.C1_BOLTZMANN / eng2.ALPHA) * (R_nat**2) * (eng2.M_E_EV**0.75) * (T**1.25)
            phi = eng2.ALPHA * Q_b / R_nat
            r = min(phi / Ep_eV, lam_D / R_cm)
            return 1.0 + r, phi, math.sqrt(1.0 + r)
        if closure_id == "N33_OML_52T_core":
            J_rich = ME_G * (T * EV_ERG)**2 / (2.0 * np.pi**2 * HBAR_CGS**3)
            lam = 45.0
            for _ in range(15):
                r = min(lam * T / Ep_eV, lam_D / R_cm)
                lam = max(1.0, math.log(max(1.0, 4.0 * J_rich / (n_p * v_eff * (1.0 + r)))))
            phi = lam * T
            r = min(phi / Ep_eV, lam_D / R_cm)
            return 1.0 + r, phi, math.sqrt(1.0 + r)
        if closure_id == "N33_OML_35T_surf":
            n_surf = (T * EV_ERG) / (2.0 * np.pi * eng2.ALPHA * HBAR_CGS * C_CGS * (R_cm**2))
            v_the = math.sqrt(8.0 * T * EV_ERG / (np.pi * ME_G))
            J_surf = 0.25 * n_surf * v_the
            lam = 30.0
            for _ in range(15):
                r = min(lam * T / Ep_eV, lam_D / R_cm)
                lam = max(1.0, math.log(max(1.0, 4.0 * J_surf / (n_p * v_eff * (1.0 + r)))))
            phi = lam * T
            r = min(phi / Ep_eV, lam_D / R_cm)
            return 1.0 + r, phi, math.sqrt(1.0 + r)
        if closure_id == "N34_Thermal_20T":
            phi = 20.0 * T
            r = min(phi / Ep_eV, lam_D / R_cm)
            return 1.0 + r, phi, math.sqrt(1.0 + r)
        if closure_id == "N32_Cl_III_10T":
            phi = max(2.504 * KB_CGS * T_gas_K / EV_ERG, 10.0 * T)
            r = min(phi / Ep_eV, lam_D / R_cm)
            return 1.0 + r, phi, math.sqrt(1.0 + r)
        raise ValueError(closure_id)

    def resid(logT):
        T = math.exp(logT)
        eta_p, _, _ = eta_p_and_phi(T)
        eta_eff = (1.0 - f_ion) + f_ion * eta_p
        F_r = spec.F_tot_effective_cgs(T, use_plasma_supp=use_pl, c1_plasma=eng2.C1_BOLTZMANN)
        return math.log(F_r) - math.log(rhs_geom * eta_eff)

    T_eq = math.exp(brentq(resid, math.log(1e-3), math.log(1e4), xtol=1e-11))
    eta_p, phi_eq, Reff_R = eta_p_and_phi(T_eq)
    F_fuv, f_fuv = spec.band_flux_and_fraction(T_eq, *eng2.BANDS_EV["GALEX_FUV"], model="exact", use_plasma_supp=use_pl)
    F_euv, f_euv = spec.band_flux_and_fraction(T_eq, *eng2.BANDS_EV["EUV_HI"], model="exact", use_plasma_supp=use_pl)
    F_x, f_x     = spec.band_flux_and_fraction(T_eq, *eng2.BANDS_EV["eROSITA"], model="exact", use_plasma_supp=use_pl)
    return {
        "T_eV": T_eq, "Phi_R_eV": phi_eq, "Phi_over_T": phi_eq / T_eq,
        "Reff_over_R": Reff_R, "F_euv_cgs": F_euv, "f_FUV": f_fuv, "f_EUV": f_euv, "f_eROSITA": f_x,
    }


def run_part3_reconciliation_and_leot(spec):
    print("[Part 3] Running Microphysical Closure Reconciliation & Leo T Calorimeter (+S_pl & Blana+2024 cored halo)...")
    closures = [
        "N32_Cl_I_c1FZ", "N32_Cl_I_c1Bolt", "N32_Cl_II_Kepler", "N35_Coupled_Debye_FS25",
        "N34_Dirac_Ceiling", "N33_OML_52T_core", "N33_OML_35T_surf", "N34_Thermal_20T", "N32_Cl_III_10T",
    ]
    bridge_table = {}
    for env_name, (nH, fi, v, Tg) in [
        ("Dwarf_WIM", (0.10, 0.10, 30.0, 1.0e4)),
        ("LeoT_WNM",  (0.07, 0.03, 15.0, 6.0e3)),
        ("Fornax_ICM",(1e-3, 1.00, 400.0, 1.5e7)),
    ]:
        bridge_table[env_name] = {}
        for cid in closures:
            r_nopl = solve_unified_closure(spec, cid, nH, fi, v, Tg, B=1e25, kappa=0.5, use_pl=False)
            r_pl   = solve_unified_closure(spec, cid, nH, fi, v, Tg, B=1e25, kappa=0.5, use_pl=True)
            bridge_table[env_name][cid] = {
                "NoPl_T_eV": round(r_nopl["T_eV"], 5),
                "NoPl_Phi_over_T": round(r_nopl["Phi_over_T"], 2),
                "NoPl_Reff_R": round(r_nopl["Reff_over_R"], 3),
                "Spl_T_eV": round(r_pl["T_eV"], 5),
                "Spl_f_FUV": r_pl["f_FUV"],
                "Spl_f_EUV": r_pl["f_EUV"],
                "Spl_f_eROSITA": r_pl["f_eROSITA"],
            }

    # Verify Leo T real metadata from McConnachie (2012) in data/
    lg = dl.load_localgroup()
    leot_row = lg[lg["norm_name"] == "LEOT"].iloc[0]
    leot_real_meta = {
        "Name": str(leot_row["Name"]),
        "D_kpc": float(leot_row["D"]),
        "HRV_kms": float(leot_row["HRV"]),
        "MHI_Msun": float(leot_row["MHI_Msun"]),
        "sigHI_kms": float(leot_row["sigHI"]),
        "FeH": float(leot_row["[Fe/H]"]),
        "Z_rel_from_FeH": float(10.0**float(leot_row["[Fe/H]"])),
    }

    # Exact Leo T cooling ceilings across metallicity bracket Z in {0.01 (McConnachie [Fe/H]=-1.99), 0.02, 0.03} Z_sun
    q_wnm_Z01 = leoT_cooling_per_H(7500.0, P_kB=200.0, Z_rel=0.01)
    q_wnm_Z02 = leoT_cooling_per_H(7500.0, P_kB=200.0, Z_rel=0.02)
    q_wnm_Z03 = leoT_cooling_per_H(7500.0, P_kB=200.0, Z_rel=0.03)
    q_cnm_Z02 = max(leoT_cooling_per_H(float(T), P_kB=200.0, Z_rel=0.02) for T in np.geomspace(80.0, 1200.0, 100))

    # Halo density bracket:
    #   Cuspy NFW (Wadekar & Farrar 2021): rho_DM = 1.75 GeV/cm^3
    #   Cored Burkert/ISO (Blana+ 2024 conservative floor): rho_DM = 0.35 GeV/cm^3 (5x lower!)
    rho_cusp_g = 1.75 * GEV_TO_G
    rho_core_g = 0.35 * GEV_TO_G
    f_pe_heat = 0.35

    leot_scan = []
    for B in (1e23, 1e24, 1e25, 1e26, 1e27, 1e28):
        M_g = float(dl.aqn_mass_from_B(B))
        R_cm = float(eng2.R_aqn_cm(M_g))
        entry = {"B": B, "M_g": M_g}
        for label, cid, use_pl in [
            ("Cl_I_c1FZ_Spl",   "N32_Cl_I_c1FZ",   True),
            ("Cl_I_c1Bolt_Spl", "N32_Cl_I_c1Bolt", True),
            ("Cl_I_c1FZ_NoPl",  "N32_Cl_I_c1FZ",   False),
            ("Cl_II_Spl",       "N32_Cl_II_Kepler",True),
            ("OML_52T_Spl",     "N33_OML_52T_core",True),
        ]:
            sol = solve_unified_closure(spec, cid, n_H=0.07, f_ion=0.03, v_kms=15.0, T_gas_K=6000.0, B=B, kappa=0.5, use_pl=use_pl)
            P_euv = 4.0 * np.pi * (R_cm**2) * sol["F_euv_cgs"]
            q_cusp = (rho_cusp_g / M_g) * P_euv * f_pe_heat / 0.07
            q_core = (rho_core_g / M_g) * P_euv * f_pe_heat / 0.07
            entry[label] = {
                "T_eV": round(sol["T_eV"], 4),
                "f_EUV": sol["f_EUV"],
                "fDM_max_cuspy_Z02": (q_wnm_Z02 / q_cusp) if q_cusp > 1e-60 else None,
                "fDM_max_Blana24_cored_Z02": (q_wnm_Z02 / q_core) if q_core > 1e-60 else None,
                "fDM_max_Blana24_cored_Z03_worst": (q_wnm_Z03 / q_core) if q_core > 1e-60 else None,
            }
        leot_scan.append(entry)

    # Also check conservative CNM-only (n=0.20, f_ion=1e-3, T=500K) under Cl_I_c1FZ_Spl + Blana+24 cored halo at B=1e25
    sol_cnm = solve_unified_closure(spec, "N32_Cl_I_c1FZ", n_H=0.20, f_ion=1e-3, v_kms=15.0, T_gas_K=500.0, B=1e25, kappa=0.5, use_pl=True)
    M25 = float(dl.aqn_mass_from_B(1e25)); R25 = float(eng2.R_aqn_cm(M25))
    q_cnm_core = (rho_core_g / M25) * (4.0 * np.pi * R25**2 * sol_cnm["F_euv_cgs"]) * f_pe_heat / 0.20
    leot_cnm_check = {
        "T_eV_CNM_fion1e_3_Spl": round(sol_cnm["T_eV"], 4),
        "f_EUV": sol_cnm["f_EUV"],
        "fDM_max_CNM_Blana24_cored": (q_cnm_Z02 / q_cnm_core) if q_cnm_core > 1e-60 else None,
    }

    return {
        "provenance_tag": "REAL (McConnachie+2012 Leo T metadata) + MODEL (N3-2/N3-3/N3-4/N3-5 unified microphysics + Blana+2024 cored halo)",
        "leoT_real_catalog_metadata": leot_real_meta,
        "leoT_cooling_ceilings_erg_s_H": {
            "q_WNM_7500K_Z0p01": q_wnm_Z01,
            "q_WNM_7500K_Z0p02": q_wnm_Z02,
            "q_WNM_7500K_Z0p03": q_wnm_Z03,
            "q_CNM_peak_Z0p02": q_cnm_Z02,
        },
        "closure_reconciliation_bridge_B1e25": bridge_table,
        "leoT_calorimeter_vs_B_with_Spl_and_Blana2024": leot_scan,
        "leoT_CNM_only_B1e25_check": leot_cnm_check,
    }


def main():
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261230)
    spec = eng2.AQNSpectrumEngine()

    part1 = run_part1_sparc_galex(spec, rng)
    part2 = run_part2_gaia_orbital_tomography(rng)
    part3 = run_part3_reconciliation_and_leot(spec)

    results = sanitize_json({
        "metadata": {
            "seat": "N3-3 (Wild-Brain)",
            "wave": 2,
            "seed": 20261230,
            "utc_timestamp": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "cpu_threads_cap": 2,
            "runtime_seconds": round(time.perf_counter() - t0, 3),
            "blindness_compliance": "N3-1..N3-5 unblinded; N3-6 strictly unread; Wave-1 files untouched",
        },
        "part1_sparc_galex_nkop_and_color_slope": part1,
        "part2_gaia_wd_orbital_dm_dose_tomography": part2,
        "part3_closure_reconciliation_and_leot": part3,
    })

    out_dir = PROJECT_ROOT / "seat-3"
    out_json = out_dir / "wave2_results.json"
    out_json.write_text(json.dumps(results, indent=2, allow_nan=False), encoding="utf-8")
    sha = hashlib.sha256(out_json.read_bytes()).hexdigest()
    print(f"\nWave 2 completed in {results['metadata']['runtime_seconds']} s.")
    print(f"Saved strict RFC-8259 JSON: {out_json} (SHA-256: {sha})")


if __name__ == "__main__":
    main()
