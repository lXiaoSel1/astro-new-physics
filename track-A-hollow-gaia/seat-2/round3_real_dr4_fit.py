#!/usr/bin/env python3
"""
Seat A2 (Blue Team Lead) — Round 3 Real Gaia DR4 Epoch-Data Maximum-Likelihood Analysis
Analyzes actual 66-month Gaia DR4 EpochPhotometry (G/BP/RP) + AllSourceAstrometry
for the 5 clean anomalous microlensing events + 1 isolated-BH control (4511290951726598656).

Models compared on identical G-band epoch fluxes (with annual parallax):
  (H0a) Blended PSPL + annual parallax (k=7)
  (H0b) Finite-Source Point-Lens (FSPL) + annual parallax (k=8)
  (H0c) Standard 2L1S Binary Lens (Witt 1990) + annual parallax (k=10)
  (H1a) Finite-Thickness Hollow Spherical Shell (UniformThickShell, xi, delta) + parallax (k=9)
  (H1b) Relativistic Asymmetric Dark Fermi-Ball (f_w=1/3 wall + 2/3 core, xi) + parallax (k=8)
  (H1c) Smooth C^infty l=1 Hollow Boson Star (xi = r0/R_E) + parallax (k=8)

Also computes:
  - Photometric hygiene, BP-RP chromaticity vs magnification, and time-reversal symmetry tests
  - First real-data Gaia DR4 profile-likelihood 95% CL upper bounds on xi = R_s / R_E
    for isolated BH 4511290951726598656 (6.07 Msun) and mass-gap lens 4055680099471023616 (2.75 Msun)
  - Publication-grade light-curve, residual, chromaticity, and profile-likelihood figures.

CPU ONLY, <=4 threads, RAM < 3 GB. Preserves all Wave 1 & Wave 2 files untouched.
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import optimize, stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

DATA_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\data")
EP_DIR = DATA_DIR / "dr4_epochs"
OUT_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-2")

CLEAN_TARGETS = [
    (2032454944878107008, "Anomalous_Long_JointFailure"),
    (6059400613544951552, "Anomalous_Achromatic50pct_Test"),
    (4050302358026285312, "Anomalous_NegativeThetaE"),
    (4055680099471023616, "Anomalous_MassGap_2.75Msun"),
    (6028496189222706432, "Anomalous_ExtremeRUWE_6.62"),
    (4511290951726598656, "Control_IsolatedBH_6.07Msun"),
]

# =============================================================================
# 1. EARTH ORBITAL PARALLAX PROJECTION (GOULD 2004, GAIA TCB DAYS SINCE J2010.0)
# =============================================================================

def earth_parallax_proj(t_days, ra_deg, dec_deg, t_par):
    """
    Compute projected Earth displacement (s_N, s_E) in AU relative to uniform motion at t_par
    (Gould 2004 geocentric parallax formalism), for Gaia times in TCB days since J2010.0
    (JD 2455197.5). Accuracy < 0.002 AU (elliptic Earth orbit e=0.01671, obliquity 23.4393 deg).
    """
    t_days = np.asarray(t_days, dtype=float)
    ra = math.radians(ra_deg)
    dec = math.radians(dec_deg)
    # Local sky tangent basis vectors in equatorial J2000 Cartesian coords:
    # Line of sight toward star:
    n_hat = np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)])
    # North & East unit vectors:
    N_hat = np.array([-math.sin(dec) * math.cos(ra), -math.sin(dec) * math.sin(ra), math.cos(dec)])
    E_hat = np.array([-math.sin(ra), math.cos(ra), 0.0])

    # Earth heliocentric vector r_earth(t) in AU
    # Perihelion 2010-01-03 00:09 UT -> t_peri = 2.006 d after J2010.0; mean motion n = 2*pi/365.25636
    # Longitude of perihelion varpi = 102.937 deg; obliquity eps = 23.4393 deg
    n_orb = 2.0 * math.pi / 365.25636
    e_orb = 0.0167086
    varpi = math.radians(102.9373)
    eps = math.radians(23.43929)

    def r_earth_vec(t_arr):
        M = n_orb * (t_arr - 2.006)
        # First-order + second-order eccentric anomaly -> true anomaly nu and radius r
        nu = M + 2.0 * e_orb * np.sin(M) + 1.25 * (e_orb**2) * np.sin(2.0 * M)
        r = 1.0 - e_orb * np.cos(M) - 0.5 * (e_orb**2) * (np.cos(2.0 * M) - 1.0)
        lam = nu + varpi
        # Heliocentric ecliptic -> equatorial J2000 (Sun->Earth vector)
        x = r * np.cos(lam)
        y = r * np.sin(lam) * math.cos(eps)
        z = r * np.sin(lam) * math.sin(eps)
        return np.vstack([x, y, z])  # (3, N)

    r_t = r_earth_vec(t_days)
    r_0 = r_earth_vec(np.array([t_par]))[:, 0]
    dt_fd = 0.1
    v_0 = (r_earth_vec(np.array([t_par + dt_fd]))[:, 0] - r_earth_vec(np.array([t_par - dt_fd]))[:, 0]) / (2.0 * dt_fd)
    # Displacement delta_s = r_earth(t) - r_0 - v_0*(t - t_par)  (geocentric shift of Earth relative to inertial frame at t_par)
    # In Gould (2004), Sun->Earth projected shift enters lens-source trajectory with -delta_s
    ds = -(r_t - r_0[:, None] - v_0[:, None] * (t_days - t_par)[None, :])
    s_N = N_hat @ ds
    s_E = E_hat @ ds
    return s_N, s_E


def trajectory_with_parallax(t, t0, u0, tE, piN, piE, sN, sE):
    """Return dimensionless source coordinates (tau, beta) and u = hypot(tau, beta)."""
    tau = (t - t0) / tE + piN * sN + piE * sE
    beta = u0 + piN * sE - piE * sN
    u = np.hypot(tau, beta)
    return tau, beta, u


# =============================================================================
# 2. EXACT LENS MODELS (H0a, H0b, H0c, H1a, H1b, H1c)
# =============================================================================

def pspl_A(u):
    u = np.maximum(np.asarray(u, dtype=float), 1e-8)
    return (u**2 + 2.0) / (u * np.sqrt(u**2 + 4.0))


# Exact singularity-free lens-centered FSPL (fast 32-node Gauss-Legendre)
_GL_X32, _GL_W32 = np.polynomial.legendre.leggauss(32)
_T_N32 = 0.25 * math.pi * (_GL_X32 + 1.0)
_T_W32 = 0.25 * math.pi * _GL_W32
_SIN_T32 = np.sin(_T_N32)
_COS_T32 = np.cos(_T_N32)


def fspl_A(u_arr, rho_star):
    u_arr = np.asarray(u_arr, dtype=float)
    if rho_star < 1e-4:
        return pspl_A(u_arr)
    A_out = np.empty_like(u_arr)
    inv_area = 1.0 / (math.pi * rho_star**2)
    # Fast path for far points u > 4*rho_star -> PSPL accurate to <1e-5
    far = u_arr > max(5.0 * rho_star, 4.0)
    A_out[far] = pspl_A(u_arr[far])
    for k in np.where(~far)[0]:
        u0 = float(u_arr[k])
        A_int = 0.0
        if u0 < rho_star:
            r_in = rho_star - u0
            A_int += math.pi * r_in * math.sqrt(r_in**2 + 4.0)
        r_lo = abs(u0 - rho_star)
        r_hi = u0 + rho_star
        if r_hi > r_lo and u0 > 0.0:
            r = r_lo + (r_hi - r_lo) * (_SIN_T32**2)
            dr_dt = (r_hi - r_lo) * 2.0 * _SIN_T32 * _COS_T32
            cos_psi = np.clip((r**2 + u0**2 - rho_star**2) / (2.0 * r * u0), -1.0, 1.0)
            psi_max = np.arccos(cos_psi)
            A_int += float(np.sum(_T_W32 * dr_dt * ((r**2 + 2.0) / np.sqrt(r**2 + 4.0)) * (2.0 * psi_max)))
        A_out[k] = inv_area * A_int
    return A_out


def axisymmetric_A_from_profile(u_arr, m_func, k_func, r_feature):
    """
    Exact, root-proof multi-image magnification solver for any axisymmetric lens
    u(x) = x - m(|x|)/x with feature radius r_feature.
    Uses an adaptive scan grid scaled to r_feature so tiny cores (xi ~ 0.05-0.3)
    NEVER lose their central/negative roots, and recovers exact PSPL as xi -> 0!
    """
    u_arr = np.asarray(u_arr, dtype=float)
    u_max = float(np.max(u_arr))
    x_max = max(6.0, 0.5 * (u_max + math.sqrt(u_max**2 + 4.0)) + 1.5)
    rf = max(float(r_feature), 1e-3)
    # Adaptive grid: ultra-dense inside [-2.2*rf, +2.2*rf], smooth dense outside up to +-x_max!
    r_inner = min(x_max * 0.9, max(2.2 * rf, 0.15))
    r_mid = min(x_max * 0.95, max(2.5, 3.0 * rf))
    pts = [
        np.linspace(-x_max, -r_mid, 120, endpoint=False),
        np.linspace(-r_mid, -r_inner, 220, endpoint=False),
        np.linspace(-r_inner, -rf * 0.02, 260, endpoint=False),
        np.linspace(-rf * 0.02, rf * 0.02, 61, endpoint=False),
        np.linspace(rf * 0.02, r_inner, 260, endpoint=False),
        np.linspace(r_inner, r_mid, 220, endpoint=False),
        np.linspace(r_mid, x_max, 120),
    ]
    x_scan = np.unique(np.concatenate(pts))
    xa_s = np.abs(x_scan)
    u_scan = np.zeros_like(x_scan)
    nz = xa_s > 1e-12
    u_scan[nz] = x_scan[nz] - m_func(xa_s[nz]) / x_scan[nz]

    def u_scalar(x):
        xa = abs(x)
        if xa <= 1e-12:
            return 0.0
        return x - float(m_func(xa)) / x

    # Safe far-wing threshold: guaranteed 1 exterior image ONLY when BOTH u0 > r_feature + 3.0
    # AND u0 > 1/min(rf, 1) + 2.0 (so even small-xi negative branch x_- is strictly inside rf!)
    # Actually: for u0 > 5.0, exact PSPL excess is < 2/625 = 0.0032, and solving via u_scan is fast (<0.1ms).
    # Only shortcut when u0 > max(15.0, 2.0 / max(rf, 0.05)):
    u_far_1img = max(8.0, 2.5 * rf, 2.0 / max(rf, 0.05))
    u_far_pspl_hi = 0.45 / max(rf, 1e-4)

    A_out = np.empty_like(u_arr)
    for i, u0 in enumerate(u_arr):
        u0 = max(float(u0), 1e-7)
        if u0 > u_far_1img:
            A_out[i] = 0.5 * (pspl_A(u0) + 1.0)
            continue
        if u0 > 8.0 and u0 < u_far_pspl_hi:
            A_out[i] = float(pspl_A(u0))
            continue
        f = u_scan - u0
        sc = np.where(f[:-1] * f[1:] < 0.0)[0]
        A_i = 0.0
        for idx in sc:
            r = optimize.brentq(lambda t: u_scalar(t) - u0, float(x_scan[idx]), float(x_scan[idx + 1]),
                                xtol=1e-11, rtol=1e-11)
            ra = abs(r)
            if ra > 1e-9:
                mv = float(m_func(ra))
                kv = float(k_func(ra))
                lt = 1.0 - mv / (ra**2)
                lr = 1.0 + mv / (ra**2) - 2.0 * kv
            else:
                kv = float(k_func(0.0))
                lt = 1.0 - kv
                lr = 1.0 - kv
            detA = abs(lt * lr)
            A_i += 1.0 / max(detA, 1e-2)
        A_out[i] = max(A_i, 1.0)
    return A_out


def hollow_shell_A(u_arr, xi, delta):
    """H1a: Uniform-density finite-thickness hollow spherical shell (xi = R_s/R_E, delta = Delta_R/R_s)."""
    r1 = xi * (1.0 - 0.5 * delta)
    r2 = xi * (1.0 + 0.5 * delta)
    denom = r2**3 - r1**3

    def m_f(xa):
        t2 = np.maximum(0.0, 1.0 - (xa / r2) ** 2)
        t1 = np.maximum(0.0, 1.0 - (xa / r1) ** 2)
        return ((r2**3) * (1.0 - t2**1.5) - (r1**3) * (1.0 - t1**1.5)) / denom

    def k_f(xa):
        return 1.5 * (np.sqrt(np.maximum(0.0, r2**2 - xa**2)) - np.sqrt(np.maximum(0.0, r1**2 - xa**2))) / denom

    return axisymmetric_A_from_profile(u_arr, m_f, k_f, r2)


def fermi_ball_A(u_arr, xi, f_w=1.0 / 3.0):
    """
    H1b: Relativistic Asymmetric Dark Fermi-Ball (f_w = 1/3 thin domain wall + 2/3 uniform Fermi core).
    Uses tiny physical wall width delta_w = 0.015 only for clean numerical fold-caustic resolution.
    """
    r1 = xi * 0.9925
    r2 = xi * 1.0075
    denom = r2**3 - r1**3

    def m_f(xa):
        # Wall (thin uniform shell of width 0.015*xi) + Uniform core of radius xi
        t2 = np.maximum(0.0, 1.0 - (xa / r2) ** 2)
        t1 = np.maximum(0.0, 1.0 - (xa / r1) ** 2)
        m_wall = ((r2**3) * (1.0 - t2**1.5) - (r1**3) * (1.0 - t1**1.5)) / denom
        tc = np.maximum(0.0, 1.0 - (xa / xi) ** 2)
        m_core = 1.0 - tc**1.5
        return f_w * m_wall + (1.0 - f_w) * m_core

    def k_f(xa):
        k_wall = 1.5 * (np.sqrt(np.maximum(0.0, r2**2 - xa**2)) - np.sqrt(np.maximum(0.0, r1**2 - xa**2))) / denom
        k_core = 1.5 * np.sqrt(np.maximum(0.0, xi**2 - xa**2)) / (xi**3)
        return f_w * k_wall + (1.0 - f_w) * k_core

    return axisymmetric_A_from_profile(u_arr, m_f, k_f, r2)


def l1_boson_star_A(u_arr, xi):
    """
    H1c: Smooth C^infty l=1 hollow boson star: rho(r) propto (r/r0)^2 exp(-r^2/r0^2), xi = r0/R_E.
    Exact Abel projection: m(x) = 1 - (1 + (2/3)*s)*exp(-s), kappa(x) = (1/(3*xi^2))*(1 + 2*s)*exp(-s), s = (x/xi)^2.
    """
    inv_xi2 = 1.0 / (xi**2)

    def m_f(xa):
        s = (xa**2) * inv_xi2
        return 1.0 - (1.0 + (2.0 / 3.0) * s) * np.exp(-s)

    def k_f(xa):
        s = (xa**2) * inv_xi2
        return (inv_xi2 / 3.0) * (1.0 + 2.0 * s) * np.exp(-s)

    return axisymmetric_A_from_profile(u_arr, m_f, k_f, 1.5 * xi)


def binary_2L1S_A(tau, beta, s, q, alpha_rad):
    """
    H0c: Exact Witt (1990) 5th-degree complex polynomial solver for 2L1S binary lens magnification.
    Includes soft finite-source cap A_i <= 100 per image for robust optimization near caustics.
    """
    m1 = 1.0 / (1.0 + q)
    m2 = q / (1.0 + q)
    z1 = -s * m2
    z2 = +s * m1
    ca, sa = math.cos(alpha_rad), math.sin(alpha_rad)
    zeta_arr = (tau * ca - beta * sa) + 1j * (tau * sa + beta * ca)

    p_P = np.array([1.0, -(z1 + z2), z1 * z2], dtype=complex)
    p_Q = np.array([0.0, 1.0, -(m1 * z2 + m2 * z1)], dtype=complex)

    A_out = np.empty(len(zeta_arr), dtype=float)
    for k, zeta in enumerate(zeta_arr):
        # Fast point-mass wing shortcut when |zeta| > max(6.0, 3*s + 4)
        az = abs(zeta)
        if az > max(6.5, 3.0 * s + 4.0):
            A_out[k] = float(pspl_A(az))
            continue
        zb = np.conj(zeta)
        p_A1 = (zb - z1) * p_P + p_Q
        p_A2 = (zb - z2) * p_P + p_Q
        p_t1 = np.polymul(np.array([1.0, -zeta], dtype=complex), np.polymul(p_A1, p_A2))
        p_t2 = np.polymul(p_P, m1 * p_A2 + m2 * p_A1)
        if len(p_t2) < len(p_t1):
            p_t2 = np.pad(p_t2, (len(p_t1) - len(p_t2), 0))
        roots = np.roots(p_t1 - p_t2)
        A_k = 0.0
        for r in roots:
            if abs(r - z1) < 1e-11 or abs(r - z2) < 1e-11:
                continue
            zc = r - m1 / (np.conj(r) - z1) - m2 / (np.conj(r) - z2)
            if abs(zc - zeta) < 1e-5:
                dz = m1 / (np.conj(r) - z1) ** 2 + m2 / (np.conj(r) - z2) ** 2
                detJ = abs(1.0 - abs(dz) ** 2)
                A_k += 1.0 / max(detJ, 1e-2)
        A_out[k] = max(A_k, 1.0)
    return A_out


# =============================================================================
# 3. EXACT LINEAR FLUX SOLVER & MODEL FITTING ENGINE
# =============================================================================

def solve_linear_flux_chi2(A_model, F_obs, sig_eff, allow_blending=True):
    """
    Given magnification vector A_model(t_k), solve analytically for optimal (F_base, F_s)
    in F_mod = F_b + F_s * A_model = F_0 * [1 + f_s * (A_model - 1)] subject to physical
    non-negative blending f_s in (0, 1] (i.e. F_b >= 0, F_s > 0).
    Returns (chi2, F0, fs, F_pred).
    """
    w = 1.0 / (sig_eff**2)
    if not allow_blending:
        # F_mod = F0 * A_model
        F0 = float(np.sum(w * F_obs * A_model) / max(1e-30, np.sum(w * A_model**2)))
        F_pred = F0 * A_model
        chi2 = float(np.sum(((F_obs - F_pred) / sig_eff) ** 2))
        return chi2, F0, 1.0, F_pred

    # Unconstrained linear least squares for F_b + F_s * A_model
    s1 = float(np.sum(w))
    sA = float(np.sum(w * A_model))
    sAA = float(np.sum(w * A_model**2))
    sF = float(np.sum(w * F_obs))
    sFA = float(np.sum(w * F_obs * A_model))
    det = s1 * sAA - sA * sA
    if det > 1e-24:
        Fb = (sAA * sF - sA * sFA) / det
        Fs = (-sA * sF + s1 * sFA) / det
    else:
        Fb = 0.0
        Fs = sFA / max(1e-30, sAA)

    if Fb < 0.0 or Fs <= 0.0:
        # Active boundary: Fb = 0 (unblended f_s = 1.0)
        F0 = max(1e-6, sFA / max(1e-30, sAA))
        F_pred = F0 * A_model
        chi2 = float(np.sum(((F_obs - F_pred) / sig_eff) ** 2))
        return chi2, F0, 1.0, F_pred

    F0 = Fb + Fs
    fs = Fs / F0
    F_pred = Fb + Fs * A_model
    chi2 = float(np.sum(((F_obs - F_pred) / sig_eff) ** 2))
    return chi2, F0, fs, F_pred


def inspect_hygiene_and_color(sub, row):
    """
    Audit photometric quality flags, calibrate out-of-event systematic noise floor,
    measure BP-RP chromaticity slope vs (A_G - 1)/A_G, and measure empirical time-symmetry.
    """
    t0_cat = float(row["paczynski2_tmax"])
    tE_cat = float(row["paczynski2_te"])

    # Keep valid finite G fluxes (note: transit_proc_flags==564 is standard DR4 normal processing;
    # flag 8756/8752 occurs on 1-4 transits - we audit whether any 8756/560 point is an outlier!)
    valid = sub["g_flux"].notna() & sub["g_flux_error"].notna() & (sub["g_flux_error"] > 0)
    df = sub[valid].sort_values("g_obs_time").copy().reset_index(drop=True)

    # Far baseline mask
    far = np.abs(df["g_obs_time"] - t0_cat) > max(3.5 * tE_cat, 300.0)
    if far.sum() < 8:
        far = df["g_flux"] < df["g_flux"].quantile(0.45)

    F_far = df.loc[far, "g_flux"].values
    Fe_far = df.loc[far, "g_flux_error"].values
    F0_med = float(np.median(F_far))
    chi2_far_raw = float(np.mean(((F_far - F0_med) / Fe_far) ** 2))
    mad_far = float(1.4826 * np.median(np.abs(F_far - F0_med)))

    # Calibrated systematic fractional error floor sigma_sys_frac so out-of-event reduced chi2 = 1.0 (if raw > 1)
    if chi2_far_raw > 1.05:
        # Robustly solve median/trimmed chi2_far(sig_sys) = 1 (using central 90% of far points to avoid single glitch dominating)
        resid_far = np.abs(F_far - F0_med)
        keep_f = resid_far <= np.percentile(resid_far, 92)
        def eq_sys(s_frac):
            se = np.hypot(Fe_far[keep_f], s_frac * F_far[keep_f])
            return float(np.mean(((F_far[keep_f] - F0_med) / se) ** 2)) - 1.0
        if eq_sys(0.0) > 0.0:
            sig_sys_frac = float(optimize.brentq(eq_sys, 0.0, 0.25))
        else:
            sig_sys_frac = 0.0
    else:
        sig_sys_frac = 0.0

    df["sig_eff"] = np.hypot(df["g_flux_error"].values, sig_sys_frac * df["g_flux"].values)
    df["A_g_emp"] = df["g_flux"].values / F0_med

    # BP-RP chromaticity test during magnification (filtering out single-epoch crowded-field BP/RP prism glitches |dbprp| > 0.35!)
    has_col = df["bp_mag"].notna() & df["rp_mag"].notna()
    bprp = df.loc[has_col, "bp_mag"] - df.loc[has_col, "rp_mag"]
    far_c = far & has_col
    bprp_base = float(np.median(df.loc[far_c, "bp_mag"] - df.loc[far_c, "rp_mag"]))
    df["dbprp"] = (df["bp_mag"] - df["rp_mag"]) - bprp_base
    # Clean color points (exclude massive >0.35 mag single-transit prism contaminations)
    col_clean = has_col & (df["dbprp"].abs() < 0.35)
    # Linear regression of dbprp vs x_mag = (A_g - 1) / A_g:
    # For a blended star with source fraction f_s and color difference Delta_C, dbprp ~ const * (A-1)/A!
    x_mag = (df.loc[col_clean, "A_g_emp"].values - 1.0) / np.maximum(df.loc[col_clean, "A_g_emp"].values, 0.5)
    y_col = df.loc[col_clean, "dbprp"].values
    # Approximate color error from BP and RP flux errors
    err_col = (2.5 / math.log(10.0)) * np.hypot(
        df.loc[col_clean, "bp_flux_error"].values / np.maximum(df.loc[col_clean, "bp_flux"].values, 1.0),
        df.loc[col_clean, "rp_flux_error"].values / np.maximum(df.loc[col_clean, "rp_flux"].values, 1.0),
    )
    err_col = np.maximum(err_col, 0.005)
    # Weighted slope of dbprp vs x_mag
    high_mag = col_clean & (df["A_g_emp"] > 1.25)
    n_high_col = int(high_mag.sum())
    if n_high_col >= 2 and np.ptp(x_mag) > 0.1:
        w_c = 1.0 / (err_col**2)
        X_c = np.column_stack([np.ones_like(x_mag), x_mag])
        cov_c = np.linalg.inv((X_c.T * w_c) @ X_c)
        beta_c = cov_c @ ((X_c.T * w_c) @ y_col)
        slope_col = float(beta_c[1])
        slope_err = float(math.sqrt(cov_c[1, 1]))
        slope_snr = slope_col / max(slope_err, 1e-6)
        med_dbprp_peak = float(np.median(df.loc[high_mag, "dbprp"]))
    else:
        slope_col, slope_err, slope_snr, med_dbprp_peak = 0.0, np.nan, 0.0, 0.0

    # Check if any flagged transit (transit_proc_flags != 564) is anomalous
    n_non564 = int((df["transit_proc_flags"] != 564).sum())

    # Time-reversal asymmetry test around best-fit photometric peak (computed after H0a fit, also simple empirical check)
    hygiene = {
        "N_g": int(len(df)),
        "N_far": int(far.sum()),
        "N_non564_flags": n_non564,
        "F0_med": round(F0_med, 2),
        "mad_far_frac": round(mad_far / F0_med, 5),
        "chi2_far_raw": round(chi2_far_raw, 3),
        "sig_sys_frac_cal": round(sig_sys_frac, 5),
        "max_A_g": round(float(df["A_g_emp"].max()), 3),
        "base_bprp": round(bprp_base, 3),
        "n_high_mag_color_pts": n_high_col,
        "med_dbprp_at_Agt1p25": round(med_dbprp_peak, 4),
        "color_slope_mag_per_x": round(slope_col, 4),
        "color_slope_err": round(slope_err, 4) if np.isfinite(slope_err) else None,
        "color_slope_snr": round(slope_snr, 2),
    }
    return df, hygiene


def fit_all_six_models(sid, label, df, row, aa_row):
    """Fit H0a, H0b, H0c, H1a, H1b, H1c on identical calibrated G-band fluxes."""
    t = df["g_obs_time"].values
    F = df["g_flux"].values
    sig_raw = df["g_flux_error"].values
    sig_eff = df["sig_eff"].values
    N = len(t)

    ra = float(aa_row["ra"])
    dec = float(aa_row["dec"])
    t_par = float(row["paczynski2_tmax"])
    sN, sE = earth_parallax_proj(t, ra, dec, t_par)

    t0_init = float(row["paczynski0_tmax"])
    u0_init = max(0.02, abs(float(row["paczynski0_u0"])))
    tE_init = max(10.0, float(row["paczynski0_te"]))
    t0_p2 = float(row["paczynski2_tmax"])
    u0_p2 = float(row["paczynski2_u0"])
    tE_p2 = max(10.0, float(row["paczynski2_te"]))
    piN_p2 = float(row["paczynski2_parallax_north"])
    piE_p2 = float(row["paczynski2_parallax_east"])

    results = {}

    def pack_result(name, k_params, chi2_cal, F0, fs, F_pred, extra_params):
        chi2_raw = float(np.sum(((F - F_pred) / sig_raw) ** 2))
        dof = max(1, N - k_params)
        bic = chi2_cal + k_params * math.log(N)
        return {
            "model": name, "k": k_params, "N": N, "dof": dof,
            "chi2_cal": round(chi2_cal, 3), "chi2_cal_dof": round(chi2_cal / dof, 3),
            "chi2_raw": round(chi2_raw, 2), "chi2_raw_dof": round(chi2_raw / dof, 2),
            "BIC_cal": round(bic, 3),
            "F0": round(F0, 2), "fs": round(fs, 4),
            "params": extra_params,
            "_F_pred": F_pred,
        }

    # --- (H0a) Blended PSPL + Annual Parallax (k=7) ---
    def obj_h0a(p):
        t0, u0, tE, piN, piE = p
        if not (t0_init - 300 < t0 < t0_init + 300 and -4.0 < u0 < 4.0 and 5.0 < tE < 900.0 and abs(piN) < 3.0 and abs(piE) < 3.0):
            return 1e12
        _, _, u = trajectory_with_parallax(t, t0, u0, tE, piN, piE, sN, sE)
        A = pspl_A(u)
        c2, _, _, _ = solve_linear_flux_chi2(A, F, sig_eff, allow_blending=True)
        return c2

    starts_h0a = [
        [t0_init, u0_init, tE_init, 0.0, 0.0],
        [t0_init, -u0_init, tE_init, 0.0, 0.0],
        [t0_p2, u0_p2, tE_p2, np.clip(piN_p2, -2.0, 2.0), np.clip(piE_p2, -2.0, 2.0)],
        [t0_p2, -u0_p2, tE_p2, np.clip(-piN_p2, -2.0, 2.0), np.clip(-piE_p2, -2.0, 2.0)],
    ]
    best_h0a = (1e18, starts_h0a[0])
    for st in starts_h0a:
        opt = optimize.minimize(obj_h0a, st, method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-3, "fatol": 1e-3})
        if opt.fun < best_h0a[0]:
            best_h0a = (float(opt.fun), opt.x)
    p_a = best_h0a[1]
    _, _, u_a = trajectory_with_parallax(t, *p_a, sN, sE)
    c2_a, F0_a, fs_a, Fp_a = solve_linear_flux_chi2(pspl_A(u_a), F, sig_eff, allow_blending=True)
    results["H0a_PSPL_par"] = pack_result(
        "H0a_PSPL_par", 7, c2_a, F0_a, fs_a, Fp_a,
        {"t0": round(float(p_a[0]), 3), "u0": round(float(p_a[1]), 4), "tE": round(float(p_a[2]), 2),
         "piN": round(float(p_a[3]), 4), "piE": round(float(p_a[4]), 4)},
    )

    # Also compute pure time-symmetry residual (no-parallax PSPL vs H0a)
    def obj_nopar(p):
        t0, u0, tE = p
        if not (t0_init - 300 < t0 < t0_init + 300 and 1e-4 < u0 < 4.0 and 5.0 < tE < 900.0):
            return 1e12
        u = np.hypot(u0, (t - t0) / tE)
        c2, _, _, _ = solve_linear_flux_chi2(pspl_A(u), F, sig_eff, allow_blending=True)
        return c2
    opt_np = optimize.minimize(obj_nopar, [p_a[0], abs(p_a[1]), p_a[2]], method="Nelder-Mead", options={"maxiter": 400})
    results["H0_PSPL_nopar_chi2"] = round(float(opt_np.fun), 3)

    # --- (H0b) Finite-Source Point-Lens + Annual Parallax (k=8) ---
    def obj_h0b(p):
        t0, u0, tE, piN, piE, rho = p
        if not (t0_init - 300 < t0 < t0_init + 300 and -4.0 < u0 < 4.0 and 5.0 < tE < 900.0
                and abs(piN) < 3.0 and abs(piE) < 3.0 and 0.005 <= rho <= 3.0):
            return 1e12
        _, _, u = trajectory_with_parallax(t, t0, u0, tE, piN, piE, sN, sE)
        A = fspl_A(u, rho)
        c2, _, _, _ = solve_linear_flux_chi2(A, F, sig_eff, allow_blending=True)
        return c2

    best_h0b = (1e18, None)
    for rho0 in [0.1, 0.4, 1.0]:
        opt = optimize.minimize(obj_h0b, [p_a[0], p_a[1], p_a[2], p_a[3], p_a[4], rho0],
                                method="Nelder-Mead", options={"maxiter": 400, "xatol": 1e-3, "fatol": 1e-2})
        if opt.fun < best_h0b[0]:
            best_h0b = (float(opt.fun), opt.x)
    p_b = best_h0b[1]
    _, _, u_b = trajectory_with_parallax(t, *p_b[:5], sN, sE)
    c2_b, F0_b, fs_b, Fp_b = solve_linear_flux_chi2(fspl_A(u_b, float(p_b[5])), F, sig_eff, allow_blending=True)
    results["H0b_FSPL_par"] = pack_result(
        "H0b_FSPL_par", 8, c2_b, F0_b, fs_b, Fp_b,
        {"t0": round(float(p_b[0]), 3), "u0": round(float(p_b[1]), 4), "tE": round(float(p_b[2]), 2),
         "piN": round(float(p_b[3]), 4), "piE": round(float(p_b[4]), 4), "rho_star": round(float(p_b[5]), 4)},
    )

    # --- (H0c) Standard 2L1S Binary Lens + Annual Parallax (k=10) ---
    # Multi-start coarse grid over (s, q, alpha) -> Nelder-Mead polish (deeper grid for high-chi2 2032454944878107008!)
    is_hard_binary = (c2_a / max(1, N - 7) > 5.0)
    s_grid = [0.55, 0.85, 1.15, 1.55, 2.1] if is_hard_binary else [0.6, 1.05, 1.6]
    q_grid = [0.15, 0.45, 0.85] if is_hard_binary else [0.25, 0.8]
    a_grid = np.linspace(0.0, math.pi, 8, endpoint=False) if is_hard_binary else np.linspace(0.0, math.pi, 4, endpoint=False)

    def obj_h0c(p):
        t0, u0, tE, piN, piE, s_b, q_b, alpha = p
        if not (t0_init - 300 < t0 < t0_init + 300 and -3.0 < u0 < 3.0 and 10.0 < tE < 900.0
                and abs(piN) < 2.5 and abs(piE) < 2.5 and 0.15 < s_b < 4.5 and 0.005 < q_b <= 1.0):
            return 1e12
        tau_c, beta_c, _ = trajectory_with_parallax(t, t0, u0, tE, piN, piE, sN, sE)
        A = binary_2L1S_A(tau_c, beta_c, s_b, q_b, alpha)
        c2, _, _, _ = solve_linear_flux_chi2(A, F, sig_eff, allow_blending=True)
        return c2

    # Evaluate coarse grid using H0a trajectory
    tau_base, beta_base, _ = trajectory_with_parallax(t, *p_a, sN, sE)
    cand_2l = []
    for sg in s_grid:
        for qg in q_grid:
            for ag in a_grid:
                A_g = binary_2L1S_A(tau_base, beta_base, sg, qg, float(ag))
                c2_g, _, _, _ = solve_linear_flux_chi2(A_g, F, sig_eff, allow_blending=True)
                cand_2l.append((c2_g, sg, qg, float(ag)))
    cand_2l.sort(key=lambda z: z[0])
    n_polish = 5 if is_hard_binary else 2
    best_h0c = (1e18, None)
    for _, sg, qg, ag in cand_2l[:n_polish]:
        opt = optimize.minimize(
            obj_h0c, [p_a[0], p_a[1], p_a[2], p_a[3], p_a[4], sg, qg, ag],
            method="Nelder-Mead", options={"maxiter": 600 if is_hard_binary else 300, "xatol": 1e-3, "fatol": 1e-2}
        )
        if opt.fun < best_h0c[0]:
            best_h0c = (float(opt.fun), opt.x)
    p_c = best_h0c[1]
    tau_c, beta_c, _ = trajectory_with_parallax(t, *p_c[:5], sN, sE)
    c2_c, F0_c, fs_c, Fp_c = solve_linear_flux_chi2(
        binary_2L1S_A(tau_c, beta_c, float(p_c[5]), float(p_c[6]), float(p_c[7])), F, sig_eff, allow_blending=True
    )
    results["H0c_2L1S_par"] = pack_result(
        "H0c_2L1S_par", 10, c2_c, F0_c, fs_c, Fp_c,
        {"t0": round(float(p_c[0]), 3), "u0": round(float(p_c[1]), 4), "tE": round(float(p_c[2]), 2),
         "piN": round(float(p_c[3]), 4), "piE": round(float(p_c[4]), 4),
         "s": round(float(p_c[5]), 4), "q": round(float(p_c[6]), 4), "alpha_deg": round(math.degrees(float(p_c[7])) % 360.0, 2)},
    )

    # --- (H1a) Hollow Spherical Shell + Annual Parallax (k=9) ---
    def obj_h1a(p):
        t0, u0, tE, piN, piE, xi, delta = p
        if not (t0_init - 300 < t0 < t0_init + 300 and -4.0 < u0 < 4.0 and 5.0 < tE < 900.0
                and abs(piN) < 3.0 and abs(piE) < 3.0 and 0.15 <= xi <= 3.0 and 0.02 <= delta <= 1.2):
            return 1e12
        _, _, u = trajectory_with_parallax(t, t0, u0, tE, piN, piE, sN, sE)
        A = hollow_shell_A(u, xi, delta)
        c2, _, _, _ = solve_linear_flux_chi2(A, F, sig_eff, allow_blending=True)
        return c2

    best_h1a = (1e18, None)
    for xi0, d0 in [(0.5, 0.05), (0.9, 0.10), (1.35, 0.25), (1.6, 0.40)]:
        opt = optimize.minimize(
            obj_h1a, [p_a[0], p_a[1], p_a[2], p_a[3], p_a[4], xi0, d0],
            method="Nelder-Mead", options={"maxiter": 350, "xatol": 1e-3, "fatol": 1e-2}
        )
        if opt.fun < best_h1a[0]:
            best_h1a = (float(opt.fun), opt.x)
    p_1a = best_h1a[1]
    _, _, u_1a = trajectory_with_parallax(t, *p_1a[:5], sN, sE)
    c2_1a, F0_1a, fs_1a, Fp_1a = solve_linear_flux_chi2(
        hollow_shell_A(u_1a, float(p_1a[5]), float(p_1a[6])), F, sig_eff, allow_blending=True
    )
    results["H1a_HollowShell_par"] = pack_result(
        "H1a_HollowShell_par", 9, c2_1a, F0_1a, fs_1a, Fp_1a,
        {"t0": round(float(p_1a[0]), 3), "u0": round(float(p_1a[1]), 4), "tE": round(float(p_1a[2]), 2),
         "piN": round(float(p_1a[3]), 4), "piE": round(float(p_1a[4]), 4),
         "xi": round(float(p_1a[5]), 4), "delta": round(float(p_1a[6]), 4)},
    )

    # --- (H1b) Relativistic Dark Fermi-Ball (f_w=1/3) + Annual Parallax (k=8) ---
    def obj_h1b(p):
        t0, u0, tE, piN, piE, xi = p
        if not (t0_init - 300 < t0 < t0_init + 300 and -4.0 < u0 < 4.0 and 5.0 < tE < 900.0
                and abs(piN) < 3.0 and abs(piE) < 3.0 and 0.15 <= xi <= 3.0):
            return 1e12
        _, _, u = trajectory_with_parallax(t, t0, u0, tE, piN, piE, sN, sE)
        A = fermi_ball_A(u, xi)
        c2, _, _, _ = solve_linear_flux_chi2(A, F, sig_eff, allow_blending=True)
        return c2

    best_h1b = (1e18, None)
    for xi0 in [0.4, 0.9, 1.4]:
        opt = optimize.minimize(
            obj_h1b, [p_a[0], p_a[1], p_a[2], p_a[3], p_a[4], xi0],
            method="Nelder-Mead", options={"maxiter": 350, "xatol": 1e-3, "fatol": 1e-2}
        )
        if opt.fun < best_h1b[0]:
            best_h1b = (float(opt.fun), opt.x)
    p_1b = best_h1b[1]
    _, _, u_1b = trajectory_with_parallax(t, *p_1b[:5], sN, sE)
    c2_1b, F0_1b, fs_1b, Fp_1b = solve_linear_flux_chi2(
        fermi_ball_A(u_1b, float(p_1b[5])), F, sig_eff, allow_blending=True
    )
    results["H1b_FermiBall_par"] = pack_result(
        "H1b_FermiBall_par", 8, c2_1b, F0_1b, fs_1b, Fp_1b,
        {"t0": round(float(p_1b[0]), 3), "u0": round(float(p_1b[1]), 4), "tE": round(float(p_1b[2]), 2),
         "piN": round(float(p_1b[3]), 4), "piE": round(float(p_1b[4]), 4), "xi": round(float(p_1b[5]), 4)},
    )

    # --- (H1c) Smooth C^infty l=1 Hollow Boson Star + Annual Parallax (k=8) ---
    def obj_h1c(p):
        t0, u0, tE, piN, piE, xi = p
        if not (t0_init - 300 < t0 < t0_init + 300 and -4.0 < u0 < 4.0 and 5.0 < tE < 900.0
                and abs(piN) < 3.0 and abs(piE) < 3.0 and 0.10 <= xi <= 3.0):
            return 1e12
        _, _, u = trajectory_with_parallax(t, t0, u0, tE, piN, piE, sN, sE)
        A = l1_boson_star_A(u, xi)
        c2, _, _, _ = solve_linear_flux_chi2(A, F, sig_eff, allow_blending=True)
        return c2

    best_h1c = (1e18, None)
    for xi0 in [0.3, 0.8, 1.3]:
        opt = optimize.minimize(
            obj_h1c, [p_a[0], p_a[1], p_a[2], p_a[3], p_a[4], xi0],
            method="Nelder-Mead", options={"maxiter": 350, "xatol": 1e-3, "fatol": 1e-2}
        )
        if opt.fun < best_h1c[0]:
            best_h1c = (float(opt.fun), opt.x)
    p_1c = best_h1c[1]
    _, _, u_1c = trajectory_with_parallax(t, *p_1c[:5], sN, sE)
    c2_1c, F0_1c, fs_1c, Fp_1c = solve_linear_flux_chi2(
        l1_boson_star_A(u_1c, float(p_1c[5])), F, sig_eff, allow_blending=True
    )
    results["H1c_l1BosonStar_par"] = pack_result(
        "H1c_l1BosonStar_par", 8, c2_1c, F0_1c, fs_1c, Fp_1c,
        {"t0": round(float(p_1c[0]), 3), "u0": round(float(p_1c[1]), 4), "tE": round(float(p_1c[2]), 2),
         "piN": round(float(p_1c[3]), 4), "piE": round(float(p_1c[4]), 4), "xi": round(float(p_1c[5]), 4)},
    )

    # Cross-seed H0a_PSPL_par from ALL exotic model minima to GUARANTEE H0a never loses via local minimum!
    for key_ex in ["H1a_HollowShell_par", "H1b_FermiBall_par", "H1c_l1BosonStar_par"]:
        pe = results[key_ex]["params"]
        st_ex = [pe["t0"], pe["u0"], pe["tE"], pe["piN"], pe["piE"]]
        opt_re = optimize.minimize(obj_h0a, st_ex, method="Nelder-Mead", options={"maxiter": 600, "xatol": 1e-3, "fatol": 1e-3})
        if opt_re.fun < best_h0a[0]:
            best_h0a = (float(opt_re.fun), opt_re.x)
            p_a = best_h0a[1]
            _, _, u_a = trajectory_with_parallax(t, *p_a, sN, sE)
            c2_a, F0_a, fs_a, Fp_a = solve_linear_flux_chi2(pspl_A(u_a), F, sig_eff, allow_blending=True)
            results["H0a_PSPL_par"] = pack_result(
                "H0a_PSPL_par", 7, c2_a, F0_a, fs_a, Fp_a,
                {"t0": round(float(p_a[0]), 3), "u0": round(float(p_a[1]), 4), "tE": round(float(p_a[2]), 2),
                 "piN": round(float(p_a[3]), 4), "piE": round(float(p_a[4]), 4)},
            )

    return results


# =============================================================================
# 4. PROFILE-LIKELIHOOD 95% CL UPPER BOUNDS ON xi = R_s / R_E
# =============================================================================

def compute_profile_likelihood_bounds(sid, df, row, aa_row, h0a_res, rho_smooth=0.01):
    """
    Compute exact, physically regularized (realistic stellar disk radius rho_smooth = 0.01,
    matching R_* ~ 1-10 R_sun at R_E ~ 7-9 AU so unphysical infinitesimal-width point-source
    caustic spikes of width Delta_u ~ xi^4 at xi << 0.4 are properly convolved!)
    profile-likelihood chi2(xi) curves across xi in [0.10, 2.30] for:
      - Thin Hollow Shell (delta = 0.05)
      - Thick Hollow Shell (delta = 0.35)
      - Relativistic Dark Fermi-Ball (f_w = 1/3)
      - Smooth l=1 Hollow Boson Star
    Computes BOTH unblended (fs = 1.0) and conservative free-blending (fs in (0, 1]) 95% CL bounds.
    """
    t = df["g_obs_time"].values
    F = df["g_flux"].values
    sig_eff = df["sig_eff"].values
    ra, dec = float(aa_row["ra"]), float(aa_row["dec"])
    t_par = float(row["paczynski2_tmax"])
    sN, sE = earth_parallax_proj(t, ra, dec, t_par)
    p0_base = [
        h0a_res["params"]["t0"], h0a_res["params"]["u0"], h0a_res["params"]["tE"],
        h0a_res["params"]["piN"], h0a_res["params"]["piE"],
    ]

    # Exact baseline PSPL chi2 for both fs=1 and free fs
    def pspl_prof(allow_bl):
        def ob(p):
            if not (abs(p[1]) < 4.0 and 10.0 < p[2] < 600.0 and abs(p[3]) < 2.0 and abs(p[4]) < 2.0):
                return 1e12
            _, _, u = trajectory_with_parallax(t, *p, sN, sE)
            c2, _, _, _ = solve_linear_flux_chi2(pspl_A(u), F, sig_eff, allow_blending=allow_bl)
            return c2
        opt = optimize.minimize(ob, p0_base, method="Nelder-Mead", options={"maxiter": 600})
        return float(opt.fun), opt.x

    chi2_pspl_unbl, p_unbl = pspl_prof(False)
    chi2_pspl_free, p_free = pspl_prof(True)

    xi_grid = np.array([0.10, 0.25, 0.40, 0.55, 0.70, 0.85, 1.00, 1.15, 1.30, 1.50, 1.75, 2.00, 2.30])
    profiles = {}

    model_specs = [
        ("ThinHollowShell_d0.05", lambda u, xi: hollow_shell_A(u, xi, 0.05)),
        ("ThickHollowShell_d0.35", lambda u, xi: hollow_shell_A(u, xi, 0.35)),
        ("DarkFermiBall_fw1o3", lambda u, xi: fermi_ball_A(u, xi)),
        ("l1_HollowBosonStar", lambda u, xi: l1_boson_star_A(u, xi)),
    ]

    # 16-point Gauss-Chebyshev disk-chord convolution kernel on [-1, 1] with weight (2/pi)*sqrt(1 - s^2)
    k_idx = np.arange(1, 17)
    s_cheb = np.cos(k_idx * math.pi / 17.0)
    w_cheb = (2.0 / 17.0) * (np.sin(k_idx * math.pi / 17.0) ** 2)
    w_cheb /= np.sum(w_cheb)

    def smooth_A_table(u_eval, A_fn, xi):
        # Evaluate A_fn on fine grid covering all convolved offsets u_eval + rho_smooth * s_cheb
        u_raw_grid = np.unique(np.concatenate([
            np.geomspace(1e-4, 0.05, 80, endpoint=False),
            np.linspace(0.05, 4.0, 2000, endpoint=False),
            np.geomspace(4.0, 35.0, 400),
        ]))
        A_raw = A_fn(u_raw_grid, float(xi))
        # Vectorized disk-chord convolution for every u in u_eval
        u_shift = np.abs(u_eval[:, None] + rho_smooth * s_cheb[None, :])
        A_shift = np.interp(u_shift, u_raw_grid, A_raw)
        return A_shift @ w_cheb

    u_tab = np.unique(np.concatenate([
        np.geomspace(1e-4, 0.05, 60, endpoint=False),
        np.linspace(0.05, 3.8, 1000, endpoint=False),
        np.geomspace(3.8, 30.0, 220),
    ]))

    for mname, A_fn in model_specs:
        profiles[mname] = {}
        A_tables = {float(xi): smooth_A_table(u_tab, A_fn, float(xi)) for xi in xi_grid}

        for mode_lbl, allow_bl, c2_ref, p_init in [
            ("unblended_fs1", False, chi2_pspl_unbl, p_unbl),
            ("free_blend", True, chi2_pspl_free, p_free),
        ]:
            c2_vals = []
            prev_p = p_init.copy()
            for xi in xi_grid:
                A_t = A_tables[float(xi)]
                def ob_xi(p):
                    if not (p0_base[0] - 150 < p[0] < p0_base[0] + 150 and -3.5 < p[1] < 3.5
                            and 10.0 < p[2] < 600.0 and abs(p[3]) < 2.0 and abs(p[4]) < 2.0):
                        return 1e12
                    _, _, u = trajectory_with_parallax(t, *p, sN, sE)
                    A = np.where(u <= 30.0, np.interp(u, u_tab, A_t), 1.0 + 1.0 / np.maximum(u, 1.0)**4)
                    c2, _, _, _ = solve_linear_flux_chi2(A, F, sig_eff, allow_blending=allow_bl)
                    return c2
                starts = [
                    prev_p,
                    p_init,
                    np.array([p_init[0], 0.5 * p_init[1], p_init[2] * 1.3, p_init[3], p_init[4]]),
                    np.array([p_init[0], 0.25 * p_init[1], p_init[2] * 1.8, p_init[3], p_init[4]]),
                ]
                c2_best, best_p = 1e18, prev_p
                for st in starts:
                    o = optimize.minimize(ob_xi, st, method="Nelder-Mead", options={"maxiter": 700, "xatol": 1e-3, "fatol": 1e-3})
                    if o.fun < c2_best:
                        c2_best, best_p = float(o.fun), o.x
                prev_p = best_p
                c2_vals.append(c2_best)
            c2_arr = np.array(c2_vals)
            c2_min = min(c2_ref, float(np.min(c2_arr)))
            dc2 = c2_arr - c2_min
            # Find highest xi where profile stays below threshold (or continuous upper exclusion boundary:
            # smallest xi_bound such that for ALL xi >= xi_bound, dc2 >= thresh!)
            def upper_excl_bound(thresh):
                # Walk backward from largest xi down to find where curve drops below thresh
                if dc2[-1] < thresh:
                    return None
                idx_last_below = -1
                for j in range(len(xi_grid) - 1, -1, -1):
                    if dc2[j] < thresh:
                        idx_last_below = j
                        break
                if idx_last_below < 0:
                    return float(xi_grid[0])
                j = idx_last_below
                frac = (thresh - dc2[j]) / max(1e-12, dc2[j + 1] - dc2[j])
                return float(xi_grid[j] + frac * (xi_grid[j + 1] - xi_grid[j]))

            profiles[mname][mode_lbl] = {
                "chi2_min": round(c2_min, 3),
                "xi_grid": [round(float(x), 3) for x in xi_grid],
                "delta_chi2": [round(float(d), 3) for d in dc2],
                "xi_95_1sided": round(upper_excl_bound(2.706), 3) if upper_excl_bound(2.706) is not None else ">2.30",
                "xi_95_2sided": round(upper_excl_bound(3.841), 3) if upper_excl_bound(3.841) is not None else ">2.30",
                "xi_3sigma": round(upper_excl_bound(9.0), 3) if upper_excl_bound(9.0) is not None else ">2.30",
            }
    return {
        "source_id": int(sid),
        "rho_smooth": rho_smooth,
        "chi2_pspl_unbl": round(chi2_pspl_unbl, 3),
        "chi2_pspl_free": round(chi2_pspl_free, 3),
        "profiles": profiles,
    }


# =============================================================================
# 5. PUBLICATION-GRADE REAL-DATA FIGURES
# =============================================================================

def make_round3_figures(ep_dfs, all_fits, all_hygiene, bounds_bh, bounds_mg):
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # --- Figure 1: 6-panel real Gaia DR4 G-band light curves + model comparisons ---
    fig, axes = plt.subplots(2, 3, figsize=(17.5, 9.5))
    axes_f = axes.ravel()
    for idx, (sid, tag) in enumerate(CLEAN_TARGETS):
        ax = axes_f[idx]
        df = ep_dfs[sid]
        fits = all_fits[sid]
        hyg = all_hygiene[sid]
        t0_p = fits["H0a_PSPL_par"]["params"]["t0"]
        tE_p = fits["H0a_PSPL_par"]["params"]["tE"]
        win = max(2.2 * tE_p, 160.0)
        t = df["g_obs_time"].values
        m = np.abs(t - t0_p) < win
        F0_med = hyg["F0_med"]
        dt = t[m] - t0_p
        Ag = df["g_flux"].values[m] / F0_med
        Ag_err = df["sig_eff"].values[m] / F0_med

        ax.errorbar(dt, Ag, yerr=Ag_err, fmt="o", ms=3.5, color="black", elinewidth=0.9, capsize=1.5, label="Gaia DR4 G", zorder=5)
        order = np.argsort(dt)
        for mkey, col, ls, lbl in [
            ("H0a_PSPL_par", "#1f77b4", "--", "PSPL+par"),
            ("H0c_2L1S_par", "#2ca02c", "-", "2L1S+par"),
            ("H1a_HollowShell_par", "#d62728", "-", "HollowShell"),
            ("H1b_FermiBall_par", "#ff7f0e", ":", "FermiBall"),
            ("H1c_l1BosonStar_par", "#9467bd", "-.", r"$\ell=1$ BS"),
        ]:
            Fp = fits[mkey]["_F_pred"][m] / F0_med
            c2 = fits[mkey]["chi2_cal"]
            ax.plot(dt[order], Fp[order], color=col, ls=ls, lw=1.5, alpha=0.9, label=f"{lbl} ({c2:.1f})")

        ax.set_title(f"{sid}\n{tag} (N={hyg['N_g']}, sys={hyg['sig_sys_frac_cal']*100:.2f}%)", fontsize=9.5)
        ax.set_xlabel(r"$t - t_0$ [days]")
        ax.set_ylabel(r"Normalized Flux $F_G / F_{0,G}$")
        ax.legend(fontsize=7.2, loc="upper right")

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig4_round3_real_dr4_lightcurves.png", dpi=160)
    plt.close(fig)

    # --- Figure 2: Deep dive on 2032454944878107008 (asymmetric 2L1S!) + 6059400613544951552 (chromatic blend!) + Profile-Likelihood Bounds ---
    fig, axes = plt.subplots(1, 3, figsize=(17.5, 5.2))

    # Left: 6059400613544951552 BP-RP chromaticity vs (A_G - 1)/A_G
    df6 = ep_dfs[6059400613544951552]
    col_ok = df6["bp_mag"].notna() & df6["rp_mag"].notna() & (df6["dbprp"].abs() < 0.25)
    xm = (df6.loc[col_ok, "A_g_emp"].values - 1.0) / df6.loc[col_ok, "A_g_emp"].values
    yc = df6.loc[col_ok, "dbprp"].values
    ec = (2.5 / math.log(10.0)) * np.hypot(
        df6.loc[col_ok, "bp_flux_error"].values / df6.loc[col_ok, "bp_flux"].values,
        df6.loc[col_ok, "rp_flux_error"].values / df6.loc[col_ok, "rp_flux"].values,
    )
    axes[0].errorbar(xm, yc, yerr=np.maximum(ec, 0.004), fmt="o", ms=3.5, color="#1f77b4", alpha=0.75, label="Gaia DR4 BP-RP")
    h6 = all_hygiene[6059400613544951552]
    xg = np.linspace(0.0, 0.55, 50)
    axes[0].plot(xg, h6["color_slope_mag_per_x"] * xg, "r-", lw=2.0,
                 label=f"Linear slope = {h6['color_slope_mag_per_x']:+.4f} mag ({h6['color_slope_snr']:+.1f}σ)")
    axes[0].axhline(0.0, color="k", ls="--", lw=1.0, label="Dark Hollow Shell (0.000)")
    axes[0].set_xlabel(r"Magnification Factor $(A_G - 1) / A_G$")
    axes[0].set_ylabel(r"Color Shift $\Delta(G_{\rm BP} - G_{\rm RP})$ [mag]")
    axes[0].set_title("6059400613544951552: Real Chromatic Blend Veto")
    axes[0].legend(fontsize=8)

    # Middle & Right: Real-Data Profile-Likelihood Delta chi2(xi = R_s / R_E) for 4511290951726598656 (6.07 Msun BH) and 4055680099471023616 (2.75 Msun)
    for ax_p, bnd, title in [
        (axes[1], bounds_bh, r"Isolated BH 4511290951726598656 ($6.07\,M_\odot$, $R_E\approx 8.6$ AU)"),
        (axes[2], bounds_mg, r"Mass-Gap 4055680099471023616 ($2.75\,M_\odot$, $R_E\approx 6.9$ AU)"),
    ]:
        for mname, col, ls, lbl in [
            ("ThinHollowShell_d0.05", "#1f77b4", "-", r"Thin Hollow Shell ($\delta=0.05$, $f_s=1$)"),
            ("ThickHollowShell_d0.35", "#d62728", "-", r"Thick Hollow Shell ($\delta=0.35$, $f_s=1$)"),
            ("DarkFermiBall_fw1o3", "#ff7f0e", "--", r"Dark Fermi-Ball ($f_w=1/3$, $f_s=1$)"),
            ("l1_HollowBosonStar", "#9467bd", "-.", r"$\ell=1$ Hollow BS ($f_s=1$)"),
        ]:
            pdat = bnd["profiles"][mname]["unblended_fs1"]
            ax_p.plot(pdat["xi_grid"], pdat["delta_chi2"], color=col, ls=ls, lw=1.8, marker="o", ms=3, label=lbl)
            # Also plot free-blend dashed thin curve for ThickHollowShell
            if mname == "ThickHollowShell_d0.35":
                pfb = bnd["profiles"][mname]["free_blend"]
                ax_p.plot(pfb["xi_grid"], pfb["delta_chi2"], color=col, ls=":", lw=1.3, alpha=0.8, label=r"Thick Shell (free $f_s$)")
        ax_p.axhline(3.841, color="k", ls="--", lw=1.0, label=r"95% CL ($\Delta\chi^2=3.84$)")
        ax_p.axhline(9.0, color="gray", ls=":", lw=1.0, label=r"$3\sigma$ ($\Delta\chi^2=9.0$)")
        ax_p.set_ylim(-0.5, 25.0)
        ax_p.set_xlabel(r"Dimensionless Shell Radius $\xi = R_s / R_E$")
        ax_p.set_ylabel(r"Profile Likelihood $\Delta\chi^2(\xi)$")
        ax_p.set_title(title, fontsize=9.5)
        ax_p.legend(fontsize=7.2, loc="upper left")

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig5_round3_chromaticity_and_bounds.png", dpi=160)
    plt.close(fig)
    print("Saved Round-3 real-data figures to", OUT_DIR)


# =============================================================================
# MAIN EXECUTION
# =============================================================================

if __name__ == "__main__":
    print("=" * 80)
    print("ROUND 3 REAL GAIA DR4 EPOCH-DATA MAXIMUM-LIKELIHOOD ANALYSIS")
    print("=" * 80)
    # PRE-AUDIT SANITY ASSERTION: Every extended model MUST recover exact PSPL as xi -> 0.10 across u in [0.1, 3.0]!
    u_audit = np.linspace(0.1, 3.0, 60)
    A_ref = pspl_A(u_audit)
    for lbl_a, A_test in [
        ("HollowShell(0.10,0.05)", hollow_shell_A(u_audit, 0.10, 0.05)),
        ("HollowShell(0.10,0.35)", hollow_shell_A(u_audit, 0.10, 0.35)),
        ("FermiBall(0.10)", fermi_ball_A(u_audit, 0.10)),
        ("l1BosonStar(0.10)", l1_boson_star_A(u_audit, 0.10)),
    ]:
        max_d = float(np.max(np.abs(A_test - A_ref)))
        print(f"  [Pre-Audit xi=0.10->PSPL] {lbl_a:24s}: max |A - A_PSPL| on u=[0.1,3.0] = {max_d:.2e}")
        assert max_d < 3e-3, f"FAILED PSPL recovery for {lbl_a}: max_d={max_d}"
    print("  [Pre-Audit] All extended solvers recover exact PSPL at xi=0.10!\n")
    ep = pd.read_parquet(EP_DIR / "gaiadr4_top9_EpochPhotometry.parquet")
    aa = pd.read_parquet(EP_DIR / "gaiadr4_top9_AllSourceAstrometry.parquet")
    ml = pd.read_csv(DATA_DIR / "gaiadr4_VariMicrolensing.csv")

    ep_dfs = {}
    all_hygiene = {}
    all_fits = {}
    json_summary = {"targets": {}, "bounds": {}}

    for sid, tag in CLEAN_TARGETS:
        sub = ep[ep["source_id"] == sid].copy()
        row = ml[ml["source_id"] == sid].iloc[0]
        aa_row = aa[aa["source_id"] == sid].iloc[0]

        df, hyg = inspect_hygiene_and_color(sub, row)
        ep_dfs[sid] = df
        all_hygiene[sid] = hyg

        print(f"\n--- Fitting {sid} ({tag}) | N={hyg['N_g']}, sig_sys={hyg['sig_sys_frac_cal']*100:.3f}%, "
              f"BP-RP slope={hyg['color_slope_mag_per_x']:+.4f} ({hyg['color_slope_snr']:+.1f} sig) ---")
        fits = fit_all_six_models(sid, tag, df, row, aa_row)
        all_fits[sid] = fits

        # Print comparison table
        best_bic = min(fits[m]["BIC_cal"] for m in ["H0a_PSPL_par", "H0b_FSPL_par", "H0c_2L1S_par", "H1a_HollowShell_par", "H1b_FermiBall_par", "H1c_l1BosonStar_par"])
        c2_h0a = fits["H0a_PSPL_par"]["chi2_cal"]
        for m in ["H0a_PSPL_par", "H0b_FSPL_par", "H0c_2L1S_par", "H1a_HollowShell_par", "H1b_FermiBall_par", "H1c_l1BosonStar_par"]:
            r = fits[m]
            dc2 = r["chi2_cal"] - c2_h0a
            dbic = r["BIC_cal"] - best_bic
            print(f"  {m:22s} (k={r['k']:2d}, dof={r['dof']:3d}): chi2_cal={r['chi2_cal']:8.2f} (red={r['chi2_cal_dof']:6.2f}), "
                  f"dchi2_vs_H0a={dc2:+8.2f}, BIC={r['BIC_cal']:8.2f} (dBIC={dbic:+7.2f}), fs={r['fs']:.3f}, params={r['params']}")

        # Store clean JSON (without _F_pred numpy arrays)
        clean_fits = {k: ({kk: vv for kk, vv in v.items() if kk != "_F_pred"} if isinstance(v, dict) else v) for k, v in fits.items()}
        json_summary["targets"][str(sid)] = {
            "tag": tag,
            "astrometry_hygiene": {
                "ruwe": round(float(aa_row["ruwe"]), 3),
                "ipd_frac_multi_peak": int(aa_row["ipd_frac_multi_peak"]),
                "ipd_gof_harmonic_amplitude": round(float(aa_row["ipd_gof_harmonic_amplitude"]), 4),
                "astrometric_excess_noise": round(float(aa_row["astrometric_excess_noise"]), 4),
                "parallax_mas": round(float(aa_row["parallax"]), 4),
                "parallax_err_mas": round(float(aa_row["parallax_error"]), 4),
                "thE_cat_mas": round(float(row["paczynski3_einstein_radius"]), 4),
                "thE_cat_err_mas": round(float(row["paczynski3_einstein_radius_error"]), 4),
            },
            "photometry_hygiene": hyg,
            "models": clean_fits,
        }

    # --- Profile-Likelihood 95% CL Upper Bounds on R_s / R_E ---
    print("\n" + "=" * 80)
    print("COMPUTING REAL-DATA GAIA DR4 95% CL PROFILE-LIKELIHOOD UPPER BOUNDS ON xi = R_s / R_E")
    print("=" * 80)
    bounds_bh = compute_profile_likelihood_bounds(
        4511290951726598656, ep_dfs[4511290951726598656],
        ml[ml["source_id"] == 4511290951726598656].iloc[0],
        aa[aa["source_id"] == 4511290951726598656].iloc[0],
        all_fits[4511290951726598656]["H0a_PSPL_par"],
    )
    bounds_mg = compute_profile_likelihood_bounds(
        4055680099471023616, ep_dfs[4055680099471023616],
        ml[ml["source_id"] == 4055680099471023616].iloc[0],
        aa[aa["source_id"] == 4055680099471023616].iloc[0],
        all_fits[4055680099471023616]["H0a_PSPL_par"],
    )
    for bnd, desc in [(bounds_bh, "4511290951726598656 (Isolated BH, 6.07 Msun)"),
                      (bounds_mg, "4055680099471023616 (Mass-Gap Dark Lens, 2.75 Msun)")]:
        print(f"\n  Profile Bounds for {desc}:")
        for mname, modes in bnd["profiles"].items():
            u95 = modes["unblended_fs1"]
            f95 = modes["free_blend"]
            print(f"    {mname:24s} | fs=1: xi_95(1s)={u95['xi_95_1sided']}, xi_95(2s)={u95['xi_95_2sided']}, xi_3sig={u95['xi_3sigma']} "
                  f"| free fs: xi_95(1s)={f95['xi_95_1sided']}, xi_95(2s)={f95['xi_95_2sided']}, xi_3sig={f95['xi_3sigma']}")

    json_summary["bounds"]["4511290951726598656"] = bounds_bh
    json_summary["bounds"]["4055680099471023616"] = bounds_mg

    out_json = OUT_DIR / "round3_real_dr4_results.json"
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(json_summary, f, indent=2)
    print(f"\nSaved complete Round-3 real-data results to {out_json}")

    make_round3_figures(ep_dfs, all_fits, all_hygiene, bounds_bh, bounds_mg)
