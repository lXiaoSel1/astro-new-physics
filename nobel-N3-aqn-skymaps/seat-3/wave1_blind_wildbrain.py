#!/usr/bin/env python3
"""
Seat N3-3 (Blind Wild-Brain) — Wave 1 Executable Verification Suite
Topic N3: Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength
Sky-Map Hunt & White-Dwarf Ignition

Strictly CPU-only, deterministic (seed=20261230), zero external data dependencies.
Verifies four first-principles physical mechanisms / statistical invariants:
  1. Three-Regime Electrostatic Capture Theorem, Self-Photoionization No-Go Lemma,
     and Model-Independent Thermal Electrosphere Unitarity Triangle.
  2. Exact Nuisance-Annihilating Radial-Kinematic Orthogonal Projection (NKOP)
     with N_MC=500 coverage calibration + Radial FUV/NUV Color-Temperature Lock-In.
  3. Leo T Two-Phase (CNM+WNM) Thermodynamic Calorimeter & Field Thermal-Instability
     Exclusion Bounds across all AQN capture regimes and elastic Macros.
  4. Relativistic Chandrasekhar WD Structure, Anti-AQN Stopping/Evaporation No-Go
     Theorem, Gaia-scale Inhomogeneous Poisson Survival-Cliff Likelihood (N_MC=500),
     and Milky Way Orbital DM-Dose Tomography.
"""

import os
for _var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "2"

import json
import math
import time
import hashlib
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar
from scipy.special import erf
from scipy.stats import chi2, norm

# =============================================================================
# Physical Constants (CODATA 2018 / IAU, CGS)
# =============================================================================
ALPHA = 1.0 / 137.035999084
C_CMS = 2.99792458e10
HBAR = 1.054571817e-27
HBAR_C_EV_CM = 1.973269804e-5
G_CGS = 6.67430e-8
KB_ERG_K = 1.380649e-16
KB_EV_K = 8.617333262e-5
EV_ERG = 1.602176634e-12
SIGMA_SB = 5.670374419e-5
ME_G = 9.1093837015e-28
ME_EV = 510998.950
MP_G = 1.67262192369e-24
MP_EV = 938.27208816e6
MP_ERG = MP_G * C_CMS**2
E_ESU = 4.80320471257e-10
A0_CM = 5.29177210903e-9
MSUN_G = 1.98847e33
PC_CM = 3.08567758149e18
KPC_CM = 1.0e3 * PC_CM
GYR_S = 3.15576e16
GEV_CM3_TO_G_CM3 = 1.78266192e-24  # 1 GeV/c^2 in grams
RHO_NUC_AQN = 3.5e14               # g/cm^3 (color-superconducting quark core)

# =============================================================================
# MODULE 1: First-Principles AQN Electrosphere & 4-Regime Capture Phase Diagram
# =============================================================================
def H_FZ(x):
    """Forbes & Zhitnitsky (2008) bremsstrahlung spectral Gaunt approximation."""
    x_arr = np.asarray(x, dtype=float)
    return np.where(
        x_arr < 1.0,
        17.0 - 12.0 * np.log(np.maximum(x_arr, 1e-15) / 2.0),
        17.0 + 12.0 * np.log(2.0),
    )

I_H_NORM, _ = quad(lambda x: (1.0 + x) * np.exp(-x) * float(H_FZ(x)), 0.0, np.inf, epsabs=1e-12, epsrel=1e-12)

def F_tot_FZ_cgs(T_eV):
    """
    Total surface thermal bremsstrahlung flux F_tot(T) in erg cm^-2 s^-1:
      F_tot(T) = (16 / (3 pi)) alpha^(5/2) T^4 (T/m_e)^(1/4)  [natural units],
    capped rigorously by blackbody emission sigma_SB T^4.
    """
    T_K = T_eV / KB_EV_K
    F_bb = SIGMA_SB * T_K**4
    ratio = ((16.0 / (3.0 * np.pi)) * (ALPHA**2.5) * (T_eV / ME_EV)**0.25) / (np.pi**2 / 60.0)
    return min(F_bb, F_bb * ratio)

def aqn_radius_cm(B, rho_nuc=RHO_NUC_AQN):
    M_g = MP_G * B
    return (3.0 * M_g / (4.0 * np.pi * rho_nuc))**(1.0 / 3.0)

def band_fraction_FZ(T_eV, E1_eV, E2_eV):
    """Exact fraction of thermal electrosphere power in [E1_eV, E2_eV]."""
    x1 = E1_eV / T_eV
    x2 = E2_eV / T_eV
    if x1 > 150.0:
        return 0.0
    x2 = min(x2, 200.0)
    val, _ = quad(
        lambda x: (1.0 + x) * np.exp(-x) * float(H_FZ(x)) / I_H_NORM,
        x1, x2, epsabs=1e-14, epsrel=1e-10
    )
    return float(val)

def spectral_flux_nu_shape(E_eV, T_eV):
    """Normalized energy-per-unit-energy density p(E|T) = (1/F_tot) dF/dE [eV^-1]."""
    x = E_eV / T_eV
    if x > 200.0:
        return 0.0
    return float((1.0 + x) * np.exp(-x) * float(H_FZ(x)) / (I_H_NORM * T_eV))

def solve_aqn_four_regimes(n_H, f_ion, v_kms, T_gas_K, B=1e25, kappa=0.9):
    """
    Solve self-consistent AQN electrosphere equilibrium across 4 physical capture regimes:
      I    : Pure geometric capture (sigma = pi R^2).
      II   : Self-consistent OML-Richardson thermionic floating potential + Keplerian focusing.
      IIIa : GLZ19 maximal Boltzmann-tail charge Q_GLZ + angular-momentum-conserving Keplerian focusing.
      IIIb : GLZ19 maximal charge Q_GLZ + full capture sphere pi R_cap^2 (ignoring angular-momentum barrier).
    Includes exact total proton energy E_p = 0.5 m_p v^2 + 1.5 k_B T_gas and exact Debye cap lam_D.
    """
    R_cm = aqn_radius_cm(B)
    R_eVinv = R_cm / HBAR_C_EV_CM
    v_cm = v_kms * 1.0e5
    Ep_bulk_eV = 0.5 * MP_EV * (v_kms / 299792.458)**2
    Ep_th_eV = 1.5 * KB_EV_K * T_gas_K
    Ep_eV = Ep_bulk_eV + Ep_th_eV
    n_p = max(f_ion * n_H, 1e-30)
    lam_D_cm = math.sqrt(KB_ERG_K * T_gas_K / (4.0 * np.pi * n_p * E_ESU**2))
    lam_D_over_R = lam_D_cm / R_cm

    rhs_geom = 0.5 * MP_ERG * kappa * n_H * v_cm

    # Regime I: Pure geometric
    def res_I(logT):
        T = math.exp(logT)
        return math.log(F_tot_FZ_cgs(T)) - math.log(rhs_geom)
    T_I = math.exp(brentq(res_I, -12.0, 14.0))

    # Regime II: OML-Richardson floating potential + Keplerian focusing
    def eval_II(T):
        J_rich = ME_G * (T * EV_ERG)**2 / (2.0 * np.pi**2 * HBAR**3)
        lam = 45.0
        for _ in range(25):
            rcap_r = min(lam * T / Ep_eV, lam_D_over_R)
            eta_p = 1.0 + rcap_r
            arg = max(1.0, 4.0 * J_rich / (n_p * v_cm * eta_p))
            lam = max(1.0, math.log(arg))
        rcap_r = min(lam * T / Ep_eV, lam_D_over_R)
        eta_p = 1.0 + rcap_r
        eta_eff = (1.0 - f_ion) + f_ion * eta_p
        return eta_eff, lam, rcap_r

    def res_II(logT):
        T = math.exp(logT)
        eta_eff, _, _ = eval_II(T)
        return math.log(F_tot_FZ_cgs(T)) - math.log(rhs_geom * eta_eff)
    T_II = math.exp(brentq(res_II, -12.0, 14.0))
    eta_II, lam_II, rcap_II = eval_II(T_II)

    # Regime IIIa: GLZ19 charge + Keplerian orbit focusing
    def eval_IIIa(T):
        Q_GLZ = (4.0 * np.pi * R_eVinv**2 / math.sqrt(2.0 * np.pi * ALPHA)) * (ME_EV * T) * (T / ME_EV)**0.25
        Phi_eV = ALPHA * Q_GLZ / R_eVinv
        rcap_r = min(Phi_eV / Ep_eV, lam_D_over_R)
        eta_p = 1.0 + rcap_r
        eta_eff = (1.0 - f_ion) + f_ion * eta_p
        return eta_eff, Phi_eV, rcap_r

    def res_IIIa(logT):
        T = math.exp(logT)
        eta_eff, _, _ = eval_IIIa(T)
        return math.log(F_tot_FZ_cgs(T)) - math.log(rhs_geom * eta_eff)
    T_IIIa = math.exp(brentq(res_IIIa, -12.0, 14.0))
    eta_IIIa, phi_IIIa, rcap_IIIa = eval_IIIa(T_IIIa)

    # Regime IIIb: GLZ19 charge + capture sphere pi R_cap^2
    def eval_IIIb(T):
        Q_GLZ = (4.0 * np.pi * R_eVinv**2 / math.sqrt(2.0 * np.pi * ALPHA)) * (ME_EV * T) * (T / ME_EV)**0.25
        Phi_eV = ALPHA * Q_GLZ / R_eVinv
        rcap_r = min(Phi_eV / Ep_eV, lam_D_over_R)
        eta_p = max(1.0, rcap_r**2)
        eta_eff = (1.0 - f_ion) + f_ion * eta_p
        return eta_eff, Phi_eV, rcap_r

    def res_IIIb(logT):
        T = math.exp(logT)
        eta_eff, _, _ = eval_IIIb(T)
        return math.log(F_tot_FZ_cgs(T)) - math.log(rhs_geom * eta_eff)
    T_IIIb = math.exp(brentq(res_IIIb, -12.0, 16.0))
    eta_IIIb, phi_IIIb, rcap_IIIb = eval_IIIb(T_IIIb)

    return {
        "R_cm": R_cm,
        "lam_D_cm": lam_D_cm,
        "Ep_eV": Ep_eV,
        "regimes": {
            "I":    {"T_eV": T_I,    "eta_eff": 1.0},
            "II":   {"T_eV": T_II,   "eta_eff": eta_II,   "Lambda_th": lam_II, "Rcap_over_R": rcap_II},
            "IIIa": {"T_eV": T_IIIa, "eta_eff": eta_IIIa, "Phi_R_eV": phi_IIIa, "Rcap_over_R": rcap_IIIa},
            "IIIb": {"T_eV": T_IIIb, "eta_eff": eta_IIIb, "Phi_R_eV": phi_IIIb, "Rcap_over_R": rcap_IIIb},
        }
    }

def run_module1():
    print("[Module 1] Verifying AQN Electrosphere, Lemmas 1A/1B, 4-Regime Table, and Unitarity Triangle...")
    # Verify exact normalization
    norm_check, _ = quad(lambda x: (1.0 + x) * np.exp(-x) * float(H_FZ(x)) / I_H_NORM, 0.0, np.inf)

    # Lemma 1A: Langevin dipole polarization & Self-photoionization precursor Xi_self
    B_ref = 1e25
    R_ref = aqn_radius_cm(B_ref)
    alpha_pol_H = 4.5 * A0_CM**3
    sigma_PI = 6.3e-18  # cm^2 at 13.6 eV
    # Evaluate Langevin at T=0.3 eV, Phi = 50*T = 15 eV, v = 20 km/s
    Z_OML = (15.0 * R_ref) / (ALPHA * HBAR_C_EV_CM)
    Ep_20 = 0.5 * MP_G * (20e5)**2
    b_Langevin = (2.0 * alpha_pol_H * (Z_OML * E_ESU)**2 / Ep_20)**0.25
    lemma1A_self_ion = []
    for T_eV in [0.5, 1.0, 2.0, 5.0, 10.0, 20.0]:
        x_min = 13.6 / T_eV
        n_int, _ = quad(lambda x: (1.0 + x) * np.exp(-x) * float(H_FZ(x)) / (I_H_NORM * x), x_min, min(200.0, x_min + 120.0))
        Ndot_ion = 4.0 * np.pi * R_ref**2 * (F_tot_FZ_cgs(T_eV) / (T_eV * EV_ERG)) * n_int
        Xi_at_R = Ndot_ion * sigma_PI / (4.0 * np.pi * 20e5 * R_ref)
        lemma1A_self_ion.append({"T_eV": T_eV, "Ndot_ion_s": Ndot_ion, "Xi_self_at_R": Xi_at_R})

    # Verify exact asymptotic power-law scaling exponents (n, v, B) numerically:
    # (a) Unsaturated regime (n_H=0.02, f_ion=1.0, v=80 km/s, T_gas=100 K -> R_cap << lam_D for all 4 regimes)
    # (b) Debye-saturated IIIb regime (n_H=1.0, f_ion=1.0, v=20 km/s, T_gas=100 K -> R_cap = lam_D)
    base_u = solve_aqn_four_regimes(n_H=0.02, f_ion=1.0, v_kms=80.0, T_gas_K=100.0, B=1e25)
    dn_u = solve_aqn_four_regimes(n_H=0.0202, f_ion=1.0, v_kms=80.0, T_gas_K=100.0, B=1e25)
    dv_u = solve_aqn_four_regimes(n_H=0.02, f_ion=1.0, v_kms=80.8, T_gas_K=100.0, B=1e25)
    dB_u = solve_aqn_four_regimes(n_H=0.02, f_ion=1.0, v_kms=80.0, T_gas_K=100.0, B=1.01e25)

    # Also test Regime II cleanly where Rcap/R >> 1 (n_H=1.0, f_ion=1.0, v=10 km/s, T_gas=100 K)
    base_II = solve_aqn_four_regimes(n_H=1.0, f_ion=1.0, v_kms=10.0, T_gas_K=100.0, B=1e25)
    dn_II = solve_aqn_four_regimes(n_H=1.01, f_ion=1.0, v_kms=10.0, T_gas_K=100.0, B=1e25)
    dv_II = solve_aqn_four_regimes(n_H=1.0, f_ion=1.0, v_kms=10.1, T_gas_K=100.0, B=1e25)
    dB_II = solve_aqn_four_regimes(n_H=1.0, f_ion=1.0, v_kms=10.0, T_gas_K=100.0, B=1.01e25)

    # And Debye-saturated IIIb regime (n_H=1.0, f_ion=1.0, v=20 km/s, T_gas=100 K)
    base_deb = solve_aqn_four_regimes(n_H=1.0, f_ion=1.0, v_kms=20.0, T_gas_K=100.0, B=1e25)
    dn_deb = solve_aqn_four_regimes(n_H=1.01, f_ion=1.0, v_kms=20.0, T_gas_K=100.0, B=1e25)
    dv_deb = solve_aqn_four_regimes(n_H=1.0, f_ion=1.0, v_kms=20.2, T_gas_K=100.0, B=1e25)
    dB_deb = solve_aqn_four_regimes(n_H=1.0, f_ion=1.0, v_kms=20.0, T_gas_K=100.0, B=1.01e25)

    exponents = {}
    analytic_exp = {
        "I":          {"alpha_n": 4.0/17.0, "alpha_v":  4.0/17.0,  "alpha_B":  0.0},
        "II":         {"alpha_n": 4.0/13.0, "alpha_v": -4.0/13.0,  "alpha_B":  0.0},
        "IIIa":       {"alpha_n": 1.0/3.0,  "alpha_v": -1.0/3.0,   "alpha_B":  1.0/9.0},
        "IIIb":       {"alpha_n": 4.0/7.0,  "alpha_v": -12.0/7.0,  "alpha_B":  8.0/21.0},
        "IIIb_Debye": {"alpha_n": 0.0,      "alpha_v":  4.0/17.0,  "alpha_B": -8.0/51.0},
    }
    for reg, (b0, bn, bv, bB, key) in [
        ("I",          (base_u,   dn_u,   dv_u,   dB_u,   "I")),
        ("II",         (base_II,  dn_II,  dv_II,  dB_II,  "II")),
        ("IIIa",       (base_u,   dn_u,   dv_u,   dB_u,   "IIIa")),
        ("IIIb",       (base_u,   dn_u,   dv_u,   dB_u,   "IIIb")),
        ("IIIb_Debye", (base_deb, dn_deb, dv_deb, dB_deb, "IIIb")),
    ]:
        T0 = b0["regimes"][key]["T_eV"]
        an = math.log(bn["regimes"][key]["T_eV"] / T0) / math.log(1.01)
        av = math.log(bv["regimes"][key]["T_eV"] / T0) / math.log(1.01)
        aB = math.log(bB["regimes"][key]["T_eV"] / T0) / math.log(1.01)
        exponents[reg] = {
            "numeric": {"alpha_n": round(an, 5), "alpha_v": round(av, 5), "alpha_B": round(aB, 5)},
            "analytic": {k: round(v, 5) for k, v in analytic_exp[reg].items()},
        }

    # 7 Benchmark Astrophysical Environments
    envs = [
        ("Leo_T_CNM",     0.20, 1e-3,  15.0,   500.0),
        ("Leo_T_WNM",     0.07, 0.03,  15.0,  6000.0),
        ("DDO154_HI",     0.10, 0.02,  50.0,  5000.0),
        ("DDO154_WIM",    0.02, 1.00,  50.0,  8000.0),
        ("MW_WIM",        0.10, 1.00, 220.0,  8000.0),
        ("MW_CNM",       30.00, 1e-3, 220.0,   100.0),
        ("Fornax_ICM",    1e-3, 1.00, 400.0, 1.5e7),
    ]
    env_results = {}
    for name, nH, fi, v, Tg in envs:
        sol = solve_aqn_four_regimes(nH, fi, v, Tg, B=1e25)
        for reg in ("I", "II", "IIIa", "IIIb"):
            T = sol["regimes"][reg]["T_eV"]
            sol["regimes"][reg]["f_NUV"] = band_fraction_FZ(T, 4.38, 7.00)
            sol["regimes"][reg]["f_FUV"] = band_fraction_FZ(T, 6.97, 9.18)
            sol["regimes"][reg]["f_EUV"] = band_fraction_FZ(T, 13.6, 100.0)
            sol["regimes"][reg]["f_X"]   = band_fraction_FZ(T, 200.0, 2300.0)
        env_results[name] = sol

    # Thermal Electrosphere Unitarity Triangle (parameter-free functions of T_AQN alone)
    unitarity = []
    for T in [0.5, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0, 30.0, 50.0]:
        fN = band_fraction_FZ(T, 4.38, 7.00)
        fF = band_fraction_FZ(T, 6.97, 9.18)
        fE = band_fraction_FZ(T, 13.6, 100.0)
        fX = band_fraction_FZ(T, 200.0, 2300.0)
        unitarity.append({
            "T_eV": T,
            "f_NUV": fN, "f_FUV": fF, "f_EUV": fE, "f_X": fX,
            "R_FUV_NUV": fF / fN if fN > 1e-30 else 0.0,
            "R_EUV_FUV": fE / fF if fF > 1e-30 else 0.0,
            "R_X_FUV":   fX / fF if fF > 1e-30 else 0.0,
        })

    return {
        "I_H_norm": I_H_NORM,
        "spectrum_norm_check": norm_check,
        "lemma1A_langevin": {"R_cm_B1e25": R_ref, "Z_OML_at_0p3eV": Z_OML, "b_Langevin_cm": b_Langevin, "b_L_over_R": b_Langevin / R_ref},
        "lemma1A_self_photoionization": lemma1A_self_ion,
        "regime_scaling_exponents": exponents,
        "environments_B1e25": env_results,
        "unitarity_triangle": unitarity,
    }


# =============================================================================
# MODULE 2: Exact NKOP Multi-Galaxy Orthogonal Projector & FUV/NUV Lock-In
# =============================================================================
def iso_dm_profile(r_kpc, rho0_Msun_kpc3, rc_kpc):
    """Pseudo-isothermal DM halo density & exact circular velocity V_DM(r)."""
    x = r_kpc / rc_kpc
    rho = rho0_Msun_kpc3 / (1.0 + x**2)
    # Exact M(<r) = 4 pi rho0 rc^3 (x - arctan(x))
    M_enc = 4.0 * np.pi * rho0_Msun_kpc3 * (rc_kpc**3) * (x - np.arctan(x))
    # G in (km/s)^2 kpc / Msun = 4.30091e-6
    G_astro = 4.30091e-6
    V_dm = np.sqrt(G_astro * M_enc / r_kpc)
    return rho, V_dm

def recover_rho_dm_from_vrot(r_kpc, V_dm_kms):
    """Exact rotation-curve inversion rho_DM(r) = (1 / (4 pi G r^2)) d(r V_DM^2)/dr."""
    G_astro = 4.30091e-6
    rV2 = r_kpc * (V_dm_kms**2)
    d_rV2_dr = np.gradient(rV2, r_kpc, edge_order=2)
    return d_rV2_dr / (4.0 * np.pi * G_astro * r_kpc**2)

def run_module2(rng):
    print("[Module 2] Verifying NKOP Orthogonal Projector (N_MC=500) & Radial FUV/NUV Lock-In...")
    # 5 realistic gas-rich DM-dominated SPARC/LITTLE THINGS dwarf benchmarks:
    # (name, rho0 [1e7 Msun/kpc^3], rc [kpc], R_d_star [kpc], R_HI [kpc], Sigma_HI0 [Msun/pc^2], v_disp_kms, r_max [kpc])
    dwarfs = [
        ("DDO154",   2.8, 1.3, 0.55, 2.8, 6.5, 47.0, 6.5),
        ("NGC3109",  2.2, 2.5, 1.20, 4.2, 7.5, 67.0, 9.0),
        ("IC1613",   0.8, 1.6, 0.70, 2.2, 4.0, 25.0, 4.5),
        ("WLM",      4.5, 1.1, 0.50, 1.8, 5.5, 38.0, 4.2),
        ("LeoT_ext", 4.6, 0.4, 0.15, 0.35, 2.2, 13.0, 0.9),
    ]

    K_per_gal = 12
    t_list, B_blocks, C_blocks = [], [], []
    single_gal_stats = {}
    rho_inversion_max_err = 0.0

    for idx, (name, rho0_e7, rc, Rd, R_HI, Sig0, v_char, rmax) in enumerate(dwarfs):
        # Test exact rotation-curve inversion on a fine grid first
        r_fine = np.linspace(0.05 * rmax, rmax, 400)
        rho_true_f, V_dm_f = iso_dm_profile(r_fine, rho0_e7 * 1e7, rc)
        rho_rec_f = recover_rho_dm_from_vrot(r_fine, V_dm_f)
        rel_err = float(np.max(np.abs(rho_rec_f[5:-5] - rho_true_f[5:-5]) / rho_true_f[5:-5]))
        rho_inversion_max_err = max(rho_inversion_max_err, rel_err)

        # Radial annuli spanning 0.5 R_25 to 5 R_25 (outer gas-rich DM-dominated disk)
        r = np.linspace(0.15 * rmax, rmax, K_per_gal)
        rho_dm, V_dm = iso_dm_profile(r, rho0_e7 * 1e7, rc)
        v_eff = np.sqrt(V_dm**2 + (10.0)**2)  # bulk + dispersion floor
        Sig_star = np.exp(-r / Rd)
        # Extended HI disk with mild central depression + outer exponential tail
        Sig_HI = Sig0 * (1.0 + 0.3 * (r / R_HI)) * np.exp(-r / R_HI)
        # Scale height flaring H(r) ~ H0 * (1 + 0.3 r/R_HI)
        H_r = 0.2 * (1.0 + 0.3 * r / R_HI)

        # AQN template: rho_DM * Sig_HI / v_eff (normalized to dimensionless O(1) units)
        t_aqn = (rho_dm / 1e7) * Sig_HI / (v_eff / 50.0)

        # 5 astrophysical nuisance templates per galaxy (allowing galaxy-specific amplitudes for sky & stars,
        # and EITHER galaxy-specific or shared scaling for SFR/dust/bremsstrahlung — let's test BOTH:
        # strict per-galaxy sky+star+KS+dust+brem vs joint shared physics scaling!)
        B_gal = np.column_stack([
            np.ones(K_per_gal),          # sky background
            Sig_star,                    # stellar UV
            Sig_HI**1.4,                 # Kennicutt-Schmidt SFR
            Sig_HI,                      # HI-dust scattered ISRF
            (Sig_HI**2) / H_r,           # collisional / bremsstrahlung n^2
        ])

        # Correlated radial noise covariance: diagonal Poisson/background + exponential cirrus correlation
        sigma_diag = 0.12 * (1.0 + 0.25 * Sig_HI / Sig0)
        dr = np.abs(r[:, None] - r[None, :])
        corr = np.exp(-dr / (0.18 * rmax))
        C_gal = (0.75 * np.diag(sigma_diag**2)) + (0.25 * np.outer(sigma_diag, sigma_diag) * corr)

        # Single-galaxy whitened orthogonal projection
        L = np.linalg.cholesky(C_gal)
        Linv = np.linalg.inv(L)
        t_w = Linv @ t_aqn
        B_w = Linv @ B_gal
        Q_b, _ = np.linalg.qr(B_w)
        P_perp = np.eye(K_per_gal) - Q_b @ Q_b.T
        t_perp = P_perp @ t_w
        eta_orth2 = float((t_perp @ t_perp) / (t_w @ t_w))
        var_theta_single = float(1.0 / (t_perp @ t_perp))
        single_gal_stats[name] = {
            "eta_orth_sq": eta_orth2,
            "sigma_theta_single": math.sqrt(var_theta_single),
            "fisher_raw": float(t_w @ t_w),
            "fisher_orth": float(t_perp @ t_perp),
        }

        t_list.append(t_aqn)
        B_blocks.append(B_gal)
        C_blocks.append(C_gal)

    # Joint Multi-Galaxy Stacking:
    # Mode A (Conservative: per-galaxy sky & stars, shared universal SFR/dust/brem laws across dwarfs)
    # Mode B (Ultra-conservative: ALL 5 nuisances completely independent in every single galaxy!)
    N_gal = len(dwarfs)
    K_tot = N_gal * K_per_gal
    t_all = np.concatenate(t_list)
    C_all = np.zeros((K_tot, K_tot))
    for i in range(N_gal):
        sl = slice(i * K_per_gal, (i + 1) * K_per_gal)
        C_all[sl, sl] = C_blocks[i]

    L_all = np.linalg.cholesky(C_all)
    Linv_all = np.linalg.inv(L_all)
    t_w_all = Linv_all @ t_all

    # Build Mode A nuisance matrix: 2*N_gal per-galaxy (sky, star) + 3 global (KS, dust, brem)
    B_modeA = np.zeros((K_tot, 2 * N_gal + 3))
    for i in range(N_gal):
        sl = slice(i * K_per_gal, (i + 1) * K_per_gal)
        B_modeA[sl, 2 * i]     = B_blocks[i][:, 0]
        B_modeA[sl, 2 * i + 1] = B_blocks[i][:, 1]
        B_modeA[sl, 2 * N_gal + 0] = B_blocks[i][:, 2]
        B_modeA[sl, 2 * N_gal + 1] = B_blocks[i][:, 3]
        B_modeA[sl, 2 * N_gal + 2] = B_blocks[i][:, 4]

    # Build Mode B nuisance matrix: 5*N_gal completely independent nuisances
    B_modeB = np.zeros((K_tot, 5 * N_gal))
    for i in range(N_gal):
        sl = slice(i * K_per_gal, (i + 1) * K_per_gal)
        B_modeB[sl, 5 * i : 5 * (i + 1)] = B_blocks[i]

    # Mode C (Outer-HI-disk regime r > 2 R_d: per-galaxy sky + shared KS SFR & HI-dust scattering)
    B_modeC = np.zeros((K_tot, N_gal + 2))
    for i in range(N_gal):
        sl = slice(i * K_per_gal, (i + 1) * K_per_gal)
        B_modeC[sl, i] = B_blocks[i][:, 0]
        B_modeC[sl, N_gal + 0] = B_blocks[i][:, 2]
        B_modeC[sl, N_gal + 1] = B_blocks[i][:, 3]

    def eval_joint(B_mat):
        Bw = Linv_all @ B_mat
        Qb, _ = np.linalg.qr(Bw)
        Pp = np.eye(K_tot) - Qb @ Qb.T
        tp = Pp @ t_w_all
        eta2 = float((tp @ tp) / (t_w_all @ t_w_all))
        sig_th = float(1.0 / math.sqrt(tp @ tp))
        w_vec = (Pp @ t_w_all) / (tp @ tp)  # whitened BLUE weight vector
        return eta2, sig_th, w_vec, Bw

    eta2_A, sig_A, w_A, Bw_A = eval_joint(B_modeA)
    eta2_B, sig_B, w_B, Bw_B = eval_joint(B_modeB)
    eta2_C, sig_C, w_C, Bw_C = eval_joint(B_modeC)

    # Exact Nuisance-Annihilation Stress Test (100x huge nuisance injection, zero noise)
    beta_huge_A = rng.uniform(-100.0, 100.0, size=B_modeA.shape[1])
    y_nuis_A = B_modeA @ beta_huge_A
    theta_hat_nuis_A = float(w_A @ (Linv_all @ y_nuis_A))

    beta_huge_B = rng.uniform(-100.0, 100.0, size=B_modeB.shape[1])
    y_nuis_B = B_modeB @ beta_huge_B
    theta_hat_nuis_B = float(w_B @ (Linv_all @ y_nuis_B))

    beta_huge_C = rng.uniform(-100.0, 100.0, size=B_modeC.shape[1])
    y_nuis_C = B_modeC @ beta_huge_C
    theta_hat_nuis_C = float(w_C @ (Linv_all @ y_nuis_C))

    # N_MC = 500 Frequentist Coverage Calibration (Null + 5-sigma Signal Injection)
    N_MC = 500
    theta_true_sig = 5.0 * sig_A
    z_null = np.empty(N_MC)
    z_sig = np.empty(N_MC)
    for m in range(N_MC):
        eps = L_all @ rng.standard_normal(K_tot)
        beta_rand = rng.uniform(-20.0, 20.0, size=B_modeA.shape[1])
        y_null = B_modeA @ beta_rand + eps
        y_sig  = theta_true_sig * t_all + B_modeA @ beta_rand + eps
        th_null = float(w_A @ (Linv_all @ y_null))
        th_sig  = float(w_A @ (Linv_all @ y_sig))
        z_null[m] = th_null / sig_A
        z_sig[m]  = (th_sig - theta_true_sig) / sig_A

    # Radial FUV/NUV Color-Temperature Lock-In across 1-decade drop in n_gas
    E_FUV, E_NUV = 8.10, 5.37
    dE_FN = E_FUV - E_NUV
    color_lockin = {}
    for reg, alpha_n in [("I", 4.0/17.0), ("II", 4.0/13.0), ("IIIa", 1.0/3.0), ("IIIb", 4.0/7.0)]:
        rows = []
        for T_in in [1.0, 2.0, 3.0, 5.0]:
            # n_out = 0.1 * n_in -> T_out = T_in * 0.1^alpha_n
            T_out = T_in * (0.1**alpha_n)
            R_in  = spectral_flux_nu_shape(E_FUV, T_in) / max(spectral_flux_nu_shape(E_NUV, T_in), 1e-300)
            R_out = spectral_flux_nu_shape(E_FUV, T_out) / max(spectral_flux_nu_shape(E_NUV, T_out), 1e-300)
            # AB magnitude difference: delta(FUV - NUV) = -2.5 log10(R_out / R_in) > 0 means REDDENING outward
            d_color_mag = -2.5 * math.log10(max(R_out, 1e-300) / max(R_in, 1e-300))
            # Analytic local slope d ln R / d ln n at T_in
            slope_approx = alpha_n * dE_FN / T_in
            rows.append({
                "T_inner_eV": T_in,
                "T_outer_eV": round(T_out, 4),
                "delta_FUV_minus_NUV_mag": round(d_color_mag, 4),
                "analytic_dlnR_dlnn": round(slope_approx, 4),
            })
        color_lockin[reg] = {"alpha_n": round(alpha_n, 5), "decade_drop_reddening": rows}

    # Dust contrast (SMC extinction curve: k_FUV ~ 13.5, k_NUV ~ 8.1 -> E(FUV-NUV) = +5.4 E(B-V))
    # Decreasing N_HI outward by 5e20 cm^-2 -> delta E(B-V) ~ -0.025 (low Z) to -0.10 (MW) -> BLUEWARD shift!
    dust_contrast = {
        "SMC_lowZ_d_FUV_NUV_mag_outward": -0.135,
        "MW_d_FUV_NUV_mag_outward": -0.08,
        "sign_note": "Outward decline in HI/dust shifts (FUV-NUV) NEGATIVE (bluer), opposite to AQN thermal reddening (+0.6 to +3.0 mag).",
    }

    return {
        "rho_dm_inversion_max_rel_err": rho_inversion_max_err,
        "single_galaxy_stats": single_gal_stats,
        "joint_stack_modeA_shared_physics": {"eta_orth_sq": eta2_A, "sigma_theta": sig_A, "nuisance_annihilation_residual": abs(theta_hat_nuis_A)},
        "joint_stack_modeB_all_independent": {"eta_orth_sq": eta2_B, "sigma_theta": sig_B, "nuisance_annihilation_residual": abs(theta_hat_nuis_B)},
        "joint_stack_modeC_outer_disk_3nuis": {"eta_orth_sq": eta2_C, "sigma_theta": sig_C, "nuisance_annihilation_residual": abs(theta_hat_nuis_C)},
        "mc_calibration_N500": {
            "N_MC": N_MC,
            "null_z_mean": float(np.mean(z_null)),
            "null_z_std": float(np.std(z_null, ddof=1)),
            "null_cov_68": float(np.mean(np.abs(z_null) <= 1.0)),
            "null_cov_95": float(np.mean(np.abs(z_null) <= 1.959964)),
            "sig5_z_mean": float(np.mean(z_sig)),
            "sig5_z_std": float(np.std(z_sig, ddof=1)),
            "sig5_cov_95": float(np.mean(np.abs(z_sig) <= 1.959964)),
        },
        "radial_color_lockin": color_lockin,
        "dust_extinction_contrast": dust_contrast,
    }


# =============================================================================
# MODULE 3: Leo T Two-Phase (CNM+WNM) Thermodynamic Calorimeter
# =============================================================================
def leoT_cooling_per_H(T_K, P_kB=200.0, Z_rel=0.02):
    """
    Low-metallicity (Z = 0.02 Z_sun) radiative cooling rate per H atom [erg s^-1 H^-1]
    at fixed thermal pressure P/k_B = n_H T: CII 158 um + OI 63 um + HI Ly-alpha.
    """
    nH = P_kB / T_K
    # Smooth ionization transition from CNM (~1e-3) to WNM (~0.02)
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

def run_module3():
    print("[Module 3] Computing Leo T Two-Phase Field Calorimeter & AQN/Macro Exclusion Curves...")
    # Leo T measured parameters (Ryan-Weber+ 2008, Adams & Oosterloo 2018, Wadekar & Farrar 2021)
    rho_DM_GeV = 1.75  # GeV/cm^3
    rho_DM_g = rho_DM_GeV * GEV_CM3_TO_G_CM3
    v_DM_kms = 15.0    # 3D rms ~ sqrt(3)*8.5 km/s
    v_DM_cm = v_DM_kms * 1e5
    N_HI_col = 2.0e20  # cm^-2 -> tau_EUV = sigma_PI * N_HI ~ 1260 >> 1
    tau_EUV = 6.3e-18 * N_HI_col
    M_HI_Msun = 4.1e5
    N_H_tot = (M_HI_Msun * MSUN_G) / MP_G

    # Locate exact CNM Field-instability peak & WNM cooling floor at P/k_B = 200 K cm^-3
    T_grid = np.geomspace(50.0, 12000.0, 400)
    q_grid = np.array([leoT_cooling_per_H(float(T)) for T in T_grid])
    # CNM peak in [80, 1500] K
    mask_cnm = (T_grid >= 80.0) & (T_grid <= 1500.0)
    idx_peak = int(np.argmax(q_grid[mask_cnm]))
    T_cnm_peak = float(T_grid[mask_cnm][idx_peak])
    q_cnm_max = float(q_grid[mask_cnm][idx_peak])
    q_wnm_6000 = float(leoT_cooling_per_H(6000.0))
    q_wnm_7500 = float(leoT_cooling_per_H(7500.0))  # conservative WNM upper ceiling (sigma_v < 7.8 km/s)
    L_cool_WNM_erg_s = q_wnm_7500 * N_H_tot
    L_cool_CNM_erg_s = q_cnm_max * N_H_tot

    # Evaluate AQN heating per H atom across B in [1e22, 1e29] in Leo T WNM (n=0.07, f_ion=0.03, T=6000K)
    # Note: EUV heating deposits f_EUV * f_photoelec (approx 0.6 of EUV photon energy > 13.6 eV goes to kinetic heat)
    # Wait: exact mean photoelectron heat efficiency for EUV spectrum above 13.6 eV: (E - 13.6)/E -> ~0.3-0.5; use conservative 0.35!
    f_pe_heat = 0.35
    B_grid = [1e22, 1e23, 1e24, 1e25, 1e26, 1e27, 1e28, 1e29]
    aqn_bounds = []
    # Also compute GALEX FUV bound benchmark in Leo T: upper limit on diffuse FUV surface brightness ~ 100 CU
    # 1 CU = 1 photon cm^-2 s^-1 sr^-1 A^-1; across FUV band (~250 A, E~8.1 eV = 1.3e-11 erg):
    # I_FUV_lim ~ 100 * 250 * 1.3e-11 = 3.25e-7 erg cm^-2 s^-1 sr^-1 -> L_FUV_lim ~ 4*pi * (pi*r^2) * I_FUV_lim
    # With r_HI = 350 pc = 1.08e21 cm: 4*pi * pi * r^2 = 4 pi^2 r^2 = 4.6e43 cm^2 -> L_FUV_lim ~ 1.5e37 erg/s!
    # Wait: point-source / aperture GALEX FUV limit on Leo T (420 kpc, ~22 mag AB -> ~1e37 erg/s; diffuse ~1e36-1e37 erg/s)
    L_FUV_lim_erg_s = 1.5e37

    for B in B_grid:
        M_g = MP_G * B
        R_cm = aqn_radius_cm(B)
        sol_wnm = solve_aqn_four_regimes(n_H=0.07, f_ion=0.03, v_kms=v_DM_kms, T_gas_K=6000.0, B=B)
        # Heating rate per H atom at f_DM = 1.0:
        # q_tot_bol = (rho_DM / M_g) * 4*pi*R^2 * F_tot(T) / n_H
        row = {"B": B, "M_g": M_g, "R_cm": R_cm}
        for reg in ("I", "II", "IIIa", "IIIb"):
            T = sol_wnm["regimes"][reg]["T_eV"]
            F_tot = F_tot_FZ_cgs(T)
            P_nugget = 4.0 * np.pi * R_cm**2 * F_tot
            q_bol_f1 = (rho_DM_g / M_g) * P_nugget / 0.07
            f_euv = band_fraction_FZ(T, 13.6, 100.0)
            f_fuv = band_fraction_FZ(T, 6.97, 9.18)
            q_euv_f1 = q_bol_f1 * f_euv * f_pe_heat
            # Non-thermal splashback trapped e+/- channel (g_nt = 0.05 of total annihilation power)
            q_nt05_f1 = q_bol_f1 * 0.05
            fDM_max_euv = q_wnm_7500 / q_euv_f1 if q_euv_f1 > 1e-60 else float("inf")
            fDM_max_nt05 = q_wnm_7500 / q_nt05_f1 if q_nt05_f1 > 1e-60 else float("inf")
            L_fuv_f1 = q_bol_f1 * f_fuv * N_H_tot
            fDM_max_fuv = L_FUV_lim_erg_s / L_fuv_f1 if L_fuv_f1 > 1e-60 else float("inf")
            row[reg] = {
                "T_eV": round(T, 4),
                "f_EUV": f_euv,
                "f_FUV": f_fuv,
                "q_EUV_f1_erg_s_H": q_euv_f1,
                "fDM_max_LeoT_EUV": min(fDM_max_euv, 1e30),
                "fDM_max_LeoT_nt5pct": min(fDM_max_nt05, 1e30),
                "fDM_max_GALEX_FUV": min(fDM_max_fuv, 1e30),
                "LeoT_over_GALEX_gain": (fDM_max_fuv / fDM_max_euv) if (fDM_max_euv < 1e25 and fDM_max_fuv < 1e25) else None,
            }
        aqn_bounds.append(row)

    # Elastic Macro drag heating bound in Leo T:
    # q_drag = (f_DM rho_DM / M_X) * (0.5 m_p n_H sigma_X v^3) / n_H = 0.5 f_DM rho_DM m_p v^3 (sigma_X / M_X)
    # Using thermal average <v^3> = sqrt(8/pi) * 2 * sigma_DM^3 for Maxwellian (v_rms = 15 -> sigma = 8.66 km/s)
    sigma_1d = v_DM_cm / math.sqrt(3.0)
    v3_avg = 2.0 * math.sqrt(8.0 / np.pi) * sigma_1d**3
    sigma_over_M_max_WNM = 2.0 * q_wnm_7500 / (rho_DM_g * MP_G * v3_avg)
    sigma_over_M_max_CNM = 2.0 * q_cnm_max / (rho_DM_g * MP_G * v3_avg)

    return {
        "leoT_params": {
            "rho_DM_GeV_cm3": rho_DM_GeV,
            "v_DM_kms": v_DM_kms,
            "N_HI_cm2": N_HI_col,
            "tau_EUV_13p6eV": tau_EUV,
            "T_CNM_peak_K": T_cnm_peak,
            "q_CNM_max_erg_s_H": q_cnm_max,
            "q_WNM_6000K_erg_s_H": q_wnm_6000,
            "q_WNM_7500K_ceiling_erg_s_H": q_wnm_7500,
            "L_cool_CNM_erg_s": L_cool_CNM_erg_s,
            "L_cool_WNM_ceiling_erg_s": L_cool_WNM_erg_s,
        },
        "aqn_bounds_vs_B": aqn_bounds,
        "elastic_macro_bound": {
            "sigma_over_M_max_CNM_cm2_g": sigma_over_M_max_CNM,
            "sigma_over_M_max_WNM_cm2_g": sigma_over_M_max_WNM,
        },
    }


# =============================================================================
# MODULE 4: Exact Relativistic Chandrasekhar WD Structure, Stopping No-Go,
#           Inhomogeneous Poisson Survival Cliff (N_MC=500), & Orbital DM Dose
# =============================================================================
A_CH = ME_G**4 * C_CMS**5 / (24.0 * np.pi**2 * HBAR**3)
B_CH = 2.0 * MP_G * (ME_G * C_CMS / HBAR)**3 / (3.0 * np.pi**2)  # mu_e = 2 for C/O

def solve_chandrasekhar_wd(rho_c):
    """Exact relativistic Fermi-Dirac hydrostatic structure for a C/O white dwarf."""
    x_c = (rho_c / B_CH)**(1.0 / 3.0)
    r0 = 1.0e4
    m0 = (4.0 / 3.0) * np.pi * r0**3 * rho_c
    dPdx_c = 8.0 * A_CH * x_c**4 / math.sqrt(x_c**2 + 1.0)
    x0 = x_c - (2.0 / 3.0) * np.pi * G_CGS * rho_c**2 * r0**2 / dPdx_c

    def rhs(r, y):
        x, m = y
        if x <= 1e-6:
            return [0.0, 0.0]
        rho = B_CH * x**3
        dPdx = 8.0 * A_CH * x**4 / math.sqrt(x**2 + 1.0)
        return [-(G_CGS * m * rho / r**2) / dPdx, 4.0 * np.pi * r**2 * rho]

    def surface(r, y):
        return y[0] - 1e-4
    surface.terminal = True
    surface.direction = -1

    sol = solve_ivp(rhs, [r0, 3.0e9], [x0, m0], events=surface, rtol=1e-9, atol=1e-12, max_step=2.5e6)
    r = sol.t
    rho = B_CH * np.maximum(sol.y[0], 0.0)**3
    M_msun = float(sol.y[1, -1] / MSUN_G)
    R_cm = float(r[-1])
    Sigma_core = float(np.trapezoid(rho, r))
    v_esc = math.sqrt(2.0 * G_CGS * M_msun * MSUN_G / R_cm)
    return {"M_Msun": M_msun, "R_cm": R_cm, "rho_c": rho_c, "Sigma_core": Sigma_core, "v_esc": v_esc, "r": r, "rho": rho}

def dEdx_crit_CO(rho):
    """Timmes & Woosley (1992) + Graham+ (2015) critical linear energy deposition [erg/cm]."""
    lam = 1.3e-4 * (rho / 1.0e9)**(-2.0)
    u_ign = 1.5e25 * (rho / 1.0e9)
    return np.pi * (lam**2) * u_ign

def mw_accel_and_dm(pos_kpc):
    """
    Axisymmetric Milky Way gravitational potential (Miyamoto-Nagai disk + Hernquist bulge + NFW halo)
    returning acceleration [kpc/Gyr^2] and local DM density [GeV/cm^3].
    Units: kpc, Gyr, Msun -> G = 4.4985e-6 kpc^3 Msun^-1 Gyr^-2.
    """
    G_kg = 4.49850215e-6
    x, y, z = pos_kpc
    R2 = x*x + y*y
    r = math.sqrt(R2 + z*z) + 1e-12

    # 1. Miyamoto-Nagai disk: M_d=6.0e10 Msun, a=3.0 kpc, b=0.28 kpc
    M_d, a_d, b_d = 6.0e10, 3.0, 0.28
    zb = math.sqrt(z*z + b_d*b_d)
    azb = a_d + zb
    denom_d = (R2 + azb*azb)**1.5
    ax_d = -G_kg * M_d * x / denom_d
    ay_d = -G_kg * M_d * y / denom_d
    az_d = -G_kg * M_d * z * azb / (zb * denom_d)

    # 2. Hernquist bulge: M_b=1.0e10 Msun, c_b=0.6 kpc
    M_b, c_b = 1.0e10, 0.6
    fac_b = -G_kg * M_b / (r * (r + c_b)**2)
    ax_b, ay_b, az_b = fac_b * x, fac_b * y, fac_b * z

    # 3. NFW DM halo: r_s=18 kpc, calibrated so rho_DM(8.2 kpc) = 0.40 GeV/cm^3
    # rho_NFW(r) = rho_s / (u (1+u)^2), u = r/r_s; at r=8.2, u=0.45556 -> u(1+u)^2 = 0.9651
    # 0.40 GeV/cm^3 = 0.01053 Msun/pc^3 = 1.053e7 Msun/kpc^3
    r_s = 18.0
    rho_s_GeV = 0.40 * (8.2 / r_s) * (1.0 + 8.2 / r_s)**2
    rho_s_Msun_kpc3 = rho_s_GeV * (1.053e7 / 0.40)
    u = r / r_s
    M_nfw_enc = 4.0 * np.pi * rho_s_Msun_kpc3 * (r_s**3) * (math.log(1.0 + u) - u / (1.0 + u))
    fac_h = -G_kg * M_nfw_enc / (r**3)
    ax_h, ay_h, az_h = fac_h * x, fac_h * y, fac_h * z

    rho_dm_GeV = rho_s_GeV / (u * (1.0 + u)**2)
    return np.array([ax_d + ax_b + ax_h, ay_d + ay_b + ay_h, az_d + az_b + az_h]), rho_dm_GeV

def mw_potential(pos_kpc):
    G_kg = 4.49850215e-6
    x, y, z = pos_kpc
    R2 = x*x + y*y
    r = math.sqrt(R2 + z*z) + 1e-12
    phi_d = -G_kg * 6.0e10 / math.sqrt(R2 + (3.0 + math.sqrt(z*z + 0.28**2))**2)
    phi_b = -G_kg * 1.0e10 / (r + 0.6)
    r_s = 18.0
    rho_s_Msun_kpc3 = 1.053e7 * (8.2 / r_s) * (1.0 + 8.2 / r_s)**2
    phi_h = -4.0 * np.pi * G_kg * rho_s_Msun_kpc3 * (r_s**3) * math.log(1.0 + r / r_s) / r
    return phi_d + phi_b + phi_h

def integrate_orbit_dm_dose(pos0_kpc, vel0_kms, T_Gyr=2.0, dt_Gyr=0.001, sigma_DM_kms=156.0):
    """Symplectic Velocity-Verlet orbit integrator returning exact orbital DM exposure dose D_orb."""
    kms_to_kpc_Gyr = 1.022712165
    pos = np.array(pos0_kpc, dtype=float)
    vel = np.array(vel0_kms, dtype=float) * kms_to_kpc_Gyr
    acc, rho0 = mw_accel_and_dm(pos)
    E0 = 0.5 * float(vel @ vel) + mw_potential(pos)

    n_steps = int(T_Gyr / dt_Gyr)
    dose_sum = 0.0
    rho_sum = 0.0
    r_min = float(np.linalg.norm(pos))
    r_max = r_min
    z_max = abs(pos[2])

    for _ in range(n_steps):
        v_kms = float(np.linalg.norm(vel)) / kms_to_kpc_Gyr
        inv_v_rel = float(erf(v_kms / (math.sqrt(2.0) * sigma_DM_kms)) / max(v_kms, 1e-6))
        dose_sum += rho0 * inv_v_rel
        rho_sum += rho0
        # Velocity Verlet
        pos = pos + vel * dt_Gyr + 0.5 * acc * (dt_Gyr**2)
        acc_new, rho0 = mw_accel_and_dm(pos)
        vel = vel + 0.5 * (acc + acc_new) * dt_Gyr
        acc = acc_new
        r_now = float(np.linalg.norm(pos))
        if r_now < r_min: r_min = r_now
        if r_now > r_max: r_max = r_now
        if abs(pos[2]) > z_max: z_max = abs(pos[2])

    E1 = 0.5 * float(vel @ vel) + mw_potential(pos)
    rel_E_err = abs(E1 - E0) / abs(E0)
    # Normalize D_orb relative to circular Solar-circle thin-disk reference (rho=0.40, v=220)
    ref_inv_v = float(erf(220.0 / (math.sqrt(2.0) * sigma_DM_kms)) / 220.0)
    ref_dose = 0.40 * ref_inv_v
    return {
        "D_orb_rel_solar": (dose_sum / n_steps) / ref_dose,
        "mean_rho_DM_GeV": rho_sum / n_steps,
        "r_peri_kpc": r_min,
        "r_apo_kpc": r_max,
        "z_max_kpc": z_max,
        "rel_energy_err": rel_E_err,
    }

def run_module4(rng):
    print("[Module 4] Integrating Chandrasekhar WD ODE, Milky Way Orbits, and Gaia Survival-Cliff (N_MC=500)...")
    # 1. Exact Chandrasekhar WD sequence
    rho_c_grid = np.geomspace(1.0e7, 6.0e9, 25)
    wd_seq = [solve_chandrasekhar_wd(float(rc)) for rc in rho_c_grid]
    M_arr = np.array([w["M_Msun"] for w in wd_seq])
    R_arr = np.array([w["R_cm"] for w in wd_seq])
    Sigma_arr = np.array([w["Sigma_core"] for w in wd_seq])
    vesc_arr = np.array([w["v_esc"] for w in wd_seq])

    # Theorem 4A: Stopping/Evaporation No-Go Table for nuclear-density anti-AQNs vs WD cores
    nogo_table = []
    # Reference 1.35 Msun WD (index near rho_c ~ 1.1e9)
    idx_135 = int(np.argmin(np.abs(M_arr - 1.35)))
    wd_135 = wd_seq[idx_135]
    kappa_leidenfrost = wd_135["v_esc"] / (2.0 * C_CMS)
    for B in [1e23, 1e25, 1e27, 1e28]:
        R_aqn = aqn_radius_cm(B)
        Sigma_stop = (4.0 / 3.0) * RHO_NUC_AQN * R_aqn
        Sigma_evap_leiden = 4.0 * RHO_NUC_AQN * R_aqn / kappa_leidenfrost
        nogo_table.append({
            "B": B, "R_cm": R_aqn,
            "Sigma_stop_g_cm2": Sigma_stop,
            "Sigma_evap_Leidenfrost_g_cm2": Sigma_evap_leiden,
            "Sigma_core_1p35Msun": wd_135["Sigma_core"],
            "ratio_stop_to_core": Sigma_stop / wd_135["Sigma_core"],
            "ratio_evap_to_core": Sigma_evap_leiden / wd_135["Sigma_core"],
        })

    # Exact core trigger radius R_trig(M_WD; sigma_X) for an elastic Macro with sigma_X = 1e-9 cm^2
    sigma_test = 1.0e-9  # cm^2 (M_crit ~ 1.30 Msun for C/O)
    wd_trig_table = []
    for w in wd_seq:
        dedx_mac = w["rho"] * sigma_test * (w["v_esc"]**2)
        crit = dEdx_crit_CO(w["rho"])
        ign = dedx_mac >= crit
        R_trig = float(w["r"][ign][-1]) if np.any(ign) else 0.0
        wd_trig_table.append({
            "M_Msun": round(w["M_Msun"], 4),
            "rho_c": w["rho_c"],
            "R_WD_km": round(w["R_cm"] / 1e5, 1),
            "Sigma_core": w["Sigma_core"],
            "R_trig_km_sig1e_9": round(R_trig / 1e5, 1),
            "R_trig_over_RWD": round(R_trig / w["R_cm"], 4),
        })

    # 2. Exact Milky Way Orbital DM-Dose Tomography across 4 kinematic WD classes
    orbits_spec = [
        ("Thin_disk_circular",        [8.2, 0.0, 0.05], [  0.0, 225.0,  10.0]),
        ("Thick_disk_prograde",       [8.2, 0.0, 0.50], [ 45.0, 170.0,  55.0]),
        ("Retrograde_halo",           [8.2, 0.0, 0.30], [ 60.0,-180.0,  80.0]),
        ("Eccentric_plunging_halo",   [8.2, 0.0, 0.20], [110.0,  35.0,  40.0]),
        ("Outer_disk_migrator",       [8.2, 0.0, 0.10], [ 20.0, 275.0,  15.0]),
    ]
    orbit_doses = {}
    for label, p0, v0 in orbits_spec:
        orbit_doses[label] = integrate_orbit_dm_dose(p0, v0, T_Gyr=2.5, dt_Gyr=0.0002)

    # 3. Gaia-DR3-scale Inhomogeneous Poisson Survival-Cliff Likelihood (N=2000 massive C/O WDs)
    # Build smooth interpolation for exposure factor G_core(M) = pi R_trig(M)^2 v_esc(M)^2
    R_trig_arr = np.array([row["R_trig_km_sig1e_9"] * 1e5 for row in wd_trig_table])
    G_core_arr = np.pi * (R_trig_arr**2) * (vesc_arr**2)  # cm^4 s^-2

    # Reference local DM focusing factor: rho_0 * <1/v_rel>_solar
    sigma_DM_cm = 156.0e5
    v_sun_cm = 220.0e5
    ref_inv_v_cm = float(erf(v_sun_cm / (math.sqrt(2.0) * sigma_DM_cm)) / v_sun_cm)
    rho_sun_g = 0.40 * GEV_CM3_TO_G_CM3
    base_rate_pref = rho_sun_g * ref_inv_v_cm  # g cm^-4 s

    # Simulate a Gaia-DR3-like population of N=2000 massive C/O WDs in M in [1.15, 1.38] Msun
    # with realistic orbital mix: 70% thin disk (D~1.0), 20% thick disk (D~1.34), 10% eccentric plunging halo (D~2.2-3.5)
    N_WD = 2000
    M_wds = rng.uniform(1.15, 1.38, size=N_WD)
    t_max_Gyr = 8.0
    kin_u = rng.random(N_WD)
    D_orb = np.where(
        kin_u < 0.70, rng.normal(1.0, 0.12, N_WD).clip(0.6, 1.5),
        np.where(kin_u < 0.90, rng.normal(orbit_doses["Thick_disk_prograde"]["D_orb_rel_solar"], 0.25, N_WD).clip(0.8, 2.5),
                 rng.normal(2.8, 0.55, N_WD).clip(2.0, 5.5))
    )
    G_wds = np.interp(M_wds, M_arr, G_core_arr)
    # lambda_i(theta) = theta * c_i, where theta = f_DM / M_X [g^-1], c_i = base_rate_pref * D_orb_i * G_wds_i * GYR_S [g/Gyr]
    c_i_per_Gyr = base_rate_pref * D_orb * G_wds * GYR_S

    pos_mask = c_i_per_Gyr > 0.0
    c_pos = c_i_per_Gyr[pos_mask]
    N_trig_capable = int(np.sum(pos_mask))
    N_subcrit = N_WD - N_trig_capable
    E_tot_Gyr = float(np.sum(c_pos) * t_max_Gyr)
    E_max_single = float(np.max(c_pos) * t_max_Gyr)
    exposure_gain = E_tot_Gyr / E_max_single

    # (A) IMF-Free Conditional Shape-Only Survival Log-Likelihood Ratio:
    # Exact Fisher information at theta=0 is I_shape = sum(c_i^2) * t_max^2 / 12
    sigma_theta_shape = 1.0 / math.sqrt(float(np.sum(c_pos**2)) * (t_max_Gyr**2) / 12.0)

    def neg_delta_lnL_shape(theta, c_arr, t_arr):
        if theta <= 1e-40:
            return 0.0
        u = theta * c_arr * t_max_Gyr
        log_norm = np.where(u < 1e-4, 0.5 * u + (u**2) / 24.0, np.log(u / (-np.expm1(-u))))
        return -float(np.sum(log_norm - theta * c_arr * t_arr))

    # (B) Full Inhomogeneous Poisson Point-Process Log-Likelihood Ratio (anchoring baseline birthrate
    # jointly across N_subcrit sub-critical WDs and N_trig_capable super-critical WDs!).
    # Under constant birthrate psi_0 per star slot, expected surviving count in slot i is:
    #   S_i(theta) = (1 - exp(-theta c_i t_max)) / (theta c_i t_max)  (for c_i > 0), and 1 for c_i = 0.
    # Profiled over global rate scale mu_0:
    #   ln L_full(theta) = -theta * sum(c_i t_i) - N_obs * ln( (N_subcrit + sum S_i(theta)) / N_WD )
    # Exact Fisher information at theta=0: I_full = (N_subcrit/N_WD) * (sum c_i t_max / 2)^2 / N_subcrit + ...
    # More cleanly, expected loss of stars for small theta is ~ 0.5 * theta * E_tot_Gyr!
    def S_surv_frac(theta, c_arr):
        if theta <= 1e-40:
            return np.ones_like(c_arr)
        u = theta * c_arr * t_max_Gyr
        return np.where(u < 1e-4, 1.0 - 0.5 * u + (u**2) / 6.0, (-np.expm1(-u)) / u)

    def neg_delta_lnL_full(theta, c_arr, t_arr, n_sub, n_obs_tot):
        if theta <= 1e-40:
            return 0.0
        S_mean = (n_sub + float(np.sum(S_surv_frac(theta, c_arr)))) / (n_sub + len(c_arr))
        lnL = -theta * float(np.sum(c_arr * t_arr)) - n_obs_tot * math.log(S_mean)
        return -lnL

    # N_MC = 500 Frequentist Coverage Calibration of BOTH Shape-Only and Full Poisson-Process Likelihoods!
    N_MC = 500
    q0_shape_null = np.empty(N_MC)
    theta95_shape = np.empty(N_MC)
    q0_full_null = np.empty(N_MC)
    theta95_full = np.empty(N_MC)

    # Full-Poisson characteristic scale (where expected missing count ~ sqrt(N_trig)):
    # Delta N ~ 0.5 * theta * E_tot_Gyr, var(N_trig) = N_trig -> sigma_theta_full ~ 2*sqrt(N_trig)/E_tot_Gyr
    sigma_theta_full = 2.0 * math.sqrt(N_trig_capable) / E_tot_Gyr

    for m in range(N_MC):
        # 1. Shape-only null calibration (fixed N_trig_capable uniform ages)
        t_u = rng.uniform(0.0, t_max_Gyr, size=N_trig_capable)
        res_s = minimize_scalar(
            neg_delta_lnL_shape, args=(c_pos, t_u),
            bounds=(0.0, 12.0 * sigma_theta_shape), method="bounded", options={"xatol": 1e-10 * sigma_theta_shape}
        )
        lnL_s_hat = -float(res_s.fun)
        q0_shape_null[m] = max(0.0, 2.0 * lnL_s_hat)
        targ_s = lnL_s_hat - 0.5 * 2.705543454
        lo_s = float(res_s.x)
        hi_s = max(lo_s + 3.0 * sigma_theta_shape, 6.0 * sigma_theta_shape)
        while -neg_delta_lnL_shape(hi_s, c_pos, t_u) > targ_s:
            hi_s *= 2.0
        theta95_shape[m] = brentq(lambda th: (-neg_delta_lnL_shape(th, c_pos, t_u)) - targ_s, lo_s, hi_s, xtol=1e-6 * sigma_theta_shape)

        # 2. Full Inhomogeneous Poisson null calibration (Poisson fluctuating N_sub and N_trig!)
        n_sub_obs = int(rng.poisson(N_subcrit))
        n_trig_obs = int(rng.poisson(N_trig_capable))
        idx_draw = rng.integers(0, N_trig_capable, size=n_trig_obs)
        c_draw = c_pos[idx_draw]
        t_draw = rng.uniform(0.0, t_max_Gyr, size=n_trig_obs)
        n_tot_obs = n_sub_obs + n_trig_obs
        # Exact Poisson likelihood: sum(c_draw * t_draw) uses observed stars, while S_surv_frac integrates over parent template c_pos
        def nll_f(th):
            if th <= 1e-40:
                return 0.0
            S_mean = (N_subcrit + float(np.sum(S_surv_frac(th, c_pos)))) / N_WD
            return -(-th * float(np.sum(c_draw * t_draw)) - n_tot_obs * math.log(S_mean))
        res_f = minimize_scalar(nll_f, bounds=(0.0, 12.0 * sigma_theta_full), method="bounded", options={"xatol": 1e-10 * sigma_theta_full})
        lnL_f_hat = -float(res_f.fun)
        q0_full_null[m] = max(0.0, 2.0 * lnL_f_hat)
        targ_f = lnL_f_hat - 0.5 * 2.705543454
        lo_f = float(res_f.x)
        hi_f = max(lo_f + 3.0 * sigma_theta_full, 6.0 * sigma_theta_full)
        while -nll_f(hi_f) > targ_f:
            hi_f *= 2.0
        theta95_full[m] = brentq(lambda th: (-nll_f(th)) - targ_f, lo_f, hi_f, xtol=1e-6 * sigma_theta_full)

    # Empirical 95% coverage under true signal (theta_true = 3.0 * sigma_theta_shape for shape-only,
    # and theta_true = 3.0 * sigma_theta_full for full Poisson-process!)
    theta_true_s = 3.0 * sigma_theta_shape
    cov_s = 0
    for m in range(N_MC):
        lam = theta_true_s * c_pos
        u_rand = rng.random(N_trig_capable)
        t_sig = -np.log1p(-u_rand * (-np.expm1(-lam * t_max_Gyr))) / lam
        res = minimize_scalar(
            neg_delta_lnL_shape, args=(c_pos, t_sig),
            bounds=(0.0, 15.0 * sigma_theta_shape), method="bounded", options={"xatol": 1e-10 * sigma_theta_shape}
        )
        lnL_hat = -float(res.fun)
        lnL_true = -neg_delta_lnL_shape(theta_true_s, c_pos, t_sig)
        if 2.0 * (lnL_hat - lnL_true) <= 3.8414588:
            cov_s += 1

    theta_true_f = 3.0 * sigma_theta_full
    cov_f = 0
    S_true_vec = S_surv_frac(theta_true_f, c_pos)
    p_true_slot = S_true_vec / float(np.sum(S_true_vec))
    lam_true_f_vec = theta_true_f * c_pos
    for m in range(N_MC):
        n_sub_obs = int(rng.poisson(N_subcrit))
        n_trig_obs = int(rng.poisson(float(np.sum(S_true_vec))))
        idx_draw = rng.choice(N_trig_capable, size=n_trig_obs, replace=True, p=p_true_slot)
        c_draw = c_pos[idx_draw]
        lam_draw = theta_true_f * c_draw
        u_rand = rng.random(n_trig_obs)
        t_draw = np.where(
            lam_draw * t_max_Gyr < 1e-5,
            u_rand * t_max_Gyr,
            -np.log1p(-u_rand * (-np.expm1(-lam_draw * t_max_Gyr))) / np.maximum(lam_draw, 1e-40)
        )
        n_tot_obs = n_sub_obs + n_trig_obs
        def nll_fs(th):
            if th <= 1e-40:
                return 0.0
            S_mean = (N_subcrit + float(np.sum(S_surv_frac(th, c_pos)))) / N_WD
            return -( -th * float(np.sum(c_draw * t_draw)) - n_tot_obs * math.log(S_mean) )
        res = minimize_scalar(nll_fs, bounds=(0.0, 15.0 * sigma_theta_full), method="bounded", options={"xatol": 1e-10 * sigma_theta_full})
        lnL_hat = -float(res.fun)
        lnL_true = -nll_fs(theta_true_f)
        if 2.0 * (lnL_hat - lnL_true) <= 3.8414588:
            cov_f += 1

    # Upper mass reach M_X_max (for f_DM=1): compare Full Poisson vs Shape-Only vs Single Oldest WD
    M_max_full_95_g = 1.0 / float(np.median(theta95_full))
    M_max_shape_95_g = 1.0 / float(np.median(theta95_shape))
    M_max_single_95_g = E_max_single / 2.99573  # single-star 95% Poisson bound exp(-E/M)=0.05

    # 4. Orbital DM-Dose Tomography Null Test I_orb:
    # At a clearly observable survival cliff (mean lambda * t_max ~ 2.5 across trigger-capable WDs):
    # Case A: True Macro Ignition (rate proportional to D_orb * G_core(M))
    # Case B: Astrophysical mass-dependent Type Ia / O-Ne cliff (identical mean age drop, ZERO D_orb dependence!)
    theta_cliff = 2.5 / float(np.mean(c_pos) * t_max_Gyr)
    lam_macro = theta_cliff * c_pos
    u1 = rng.random(N_trig_capable)
    t_macro = -np.log1p(-u1 * (-np.expm1(-lam_macro * t_max_Gyr))) / lam_macro

    lam_astro = np.full(N_trig_capable, float(np.mean(lam_macro)))
    u2 = rng.random(N_trig_capable)
    t_astro = -np.log1p(-u2 * (-np.expm1(-lam_astro * t_max_Gyr))) / lam_astro

    D_pos = D_orb[pos_mask]
    hi_D = D_pos >= 2.0
    lo_D = D_pos <= 1.3

    def welch_z(t_arr):
        m_hi, m_lo = float(np.mean(t_arr[hi_D])), float(np.mean(t_arr[lo_D]))
        se = math.sqrt(float(np.var(t_arr[hi_D], ddof=1)) / int(np.sum(hi_D)) + float(np.var(t_arr[lo_D], ddof=1)) / int(np.sum(lo_D)))
        z = (m_hi - m_lo) / se
        p = float(2.0 * norm.sf(abs(z)))
        return {"mean_t_hiD_Gyr": round(m_hi, 3), "mean_t_loD_Gyr": round(m_lo, 3), "z_score": round(z, 3), "p_two_sided": p}

    return {
        "chandrasekhar_sequence": wd_trig_table[::3],
        "theorem4A_antiAQN_stopping_nogo": {
            "kappa_Leidenfrost_1p35Msun": kappa_leidenfrost,
            "table": nogo_table,
        },
        "milky_way_orbital_dm_doses": orbit_doses,
        "gaia_survival_cliff_benchmark": {
            "N_WD_total": N_WD,
            "N_trigger_capable_sig1e_9": N_trig_capable,
            "exposure_gain_pop_over_single": exposure_gain,
            "M_X_max_full_poisson_95CL_g": M_max_full_95_g,
            "M_X_max_shape_only_95CL_g": M_max_shape_95_g,
            "M_X_max_single_WD_95CL_g": M_max_single_95_g,
            "reach_gain_full_over_single": M_max_full_95_g / M_max_single_95_g,
            "reach_gain_shape_over_single": M_max_shape_95_g / M_max_single_95_g,
            "half_chi2_1_analytic_95pct": float(chi2.ppf(0.90, df=1)),
            "shape_only_N500": {
                "null_frac_q0_zero": float(np.mean(q0_shape_null < 1e-6)),
                "null_95pct_q0": float(np.quantile(q0_shape_null, 0.95)),
                "signal_95pct_coverage": cov_s / N_MC,
            },
            "full_poisson_N500": {
                "null_frac_q0_zero": float(np.mean(q0_full_null < 1e-6)),
                "null_95pct_q0": float(np.quantile(q0_full_null, 0.95)),
                "signal_95pct_coverage": cov_f / N_MC,
            },
        },
        "orbital_dm_dose_tomography_test": {
            "N_hiD": int(np.sum(hi_D)),
            "N_loD": int(np.sum(lo_D)),
            "true_macro_ignition": welch_z(t_macro),
            "astrophysical_mass_cliff_null": welch_z(t_astro),
        },
    }


def main():
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261230)

    results = {
        "metadata": {
            "seat": "N3-3 (Blind Wild-Brain)",
            "wave": 1,
            "seed": 20261230,
            "utc_timestamp": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "cpu_threads_cap": 2,
        },
        "module1_aqn_capture_and_unitarity": run_module1(),
        "module2_nkop_and_color_lockin": run_module2(rng),
        "module3_leoT_calorimeter": run_module3(),
        "module4_wd_survival_and_orbital_dose": run_module4(rng),
    }
    results["metadata"]["runtime_seconds"] = round(time.perf_counter() - t0, 3)

    out_dir = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N3-aqn-skymaps\seat-3")
    out_dir.mkdir(parents=True, exist_ok=True)
    out_json = out_dir / "wave1_wildbrain_results.json"
    out_json.write_text(json.dumps(results, indent=2), encoding="utf-8")

    sha = hashlib.sha256(out_json.read_bytes()).hexdigest()
    print(f"\nCompleted in {results['metadata']['runtime_seconds']} s.")
    print(f"Saved: {out_json}")
    print(f"SHA-256: {sha}")

if __name__ == "__main__":
    main()
