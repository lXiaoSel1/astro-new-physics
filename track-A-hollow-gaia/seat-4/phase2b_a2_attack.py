#!/usr/bin/env python3
"""
Seat A4 (Red Team Adversary) — Round 4 Phase 2B Merciless Pre-Codex Audit of Seat A2's DR4 Results
Hardware cap: CPU ONLY, <= 2 threads, RAM < 2 GB.
Preserves all prior Seat-4 files untouched. Read-only access to Seat-2 deliverables.

Audit Scope (4 Independent Forensic Fronts):
  Front 1 — Full JSON & Report Consistency Audit:
    * Verify ALL 681 grid points for nested violations (chi2_free <= chi2_fs1 + 1e-6).
    * Re-derive Tier A (null-anchored) & Tier B (profile-likelihood) intervals directly from JSON
      and compare line-by-line against round4_bulletproof_report.md (catching any discrepancy,
      unreproducible check like the reported '0/24 free_blend' table entry, or ULENS-0323 xi->0 exclusion!).
  Front 2 — Completely Independent 2D Polar Finite-Source Flux Cross-Check + Erratum & Birkhoff Verification:
    * Independent image-plane 2D polar integrator (ZERO shared code with A2) on all 4 models.
    * Cross-check A_2D(u; rho=0.01) directly against A2's Axisymmetric2DLens at caustic-crossing
      and exterior-wall optima, AND verify A2's saved chi2 values on ULENS-0826 & ULENS-0323.
    * Independently verify A2's delta_crit(xi) erratum table, l=1 BS xi_crit=0.6539, and the
      Birkhoff exterior plateau (chi2_ext=103.9535, tE=127.30 d, u0=-0.4235, r_+(u_min)=1.2338).
  Front 3 — Hard Off-Grid Counterexample Hunt (Gate G6 — Codex's Brutal Acceptance Criterion!):
    * Probe >= 44 off-grid midpoint & adversarial xi values inside EVERY claimed excluded interval
      (Tier A null-anchored wall AND Tier B disconnected gaps/slivers/outer walls; BOTH fs=1 AND free_blend;
      ALL 4 models on BOTH ULENS-0826 AND ULENS-0323), using STRONGER global optimization than A2
      (16 diverse seeds covering +/-u0, Birkhoff exterior branch, low-u0 small-fs interior branch,
      flipped/zero parallax, shifted t0 + SciPy Differential Evolution + Powell + Nelder-Mead polish,
      verified with UN-INTERPOLATED exact 2D polar integration!).
    * Specifically hunt:
      (a) Narrow excluded slivers on ULENS-0826 (ThinShell 0.260, ThickShell [0.228,0.235] & [0.249,0.250] & [0.386,0.418],
          l1 BS [0.088,0.100], [0.131,0.144], [0.634,0.670]!),
      (b) ThickShell free_blend cliff anomaly [1.054, 1.305] where 5-sigma jumped from 1.067 to 1.305!,
      (c) ALL Birkhoff gaps & outer Tier A/B walls across ULENS-0826 & ULENS-0323!
  Front 4 — Deep Forensics on ULENS-0323 73-Day ELL Modeling, Error-Floor Bias & MC Calibration:
    * Check microlensing-wing contamination of A2's far3 = |t - 2948| > 250 d baseline (where A_PSPL ~ 1.045!).
    * Check frozen P_orb=73.0620 d (fitted on unblended frozen PSPL) vs joint free-P_orb + blended PSPL!
    * Audit unconstrained linear ELL amplitudes (A1, A2) across all 373 ULENS-0323 grid points (do they go unphysical/negative flux?).
    * Test Magnified Source-ELL [A*(1+ELL)] vs Unmagnified Blend-ELL [Fb*(1+ELL)+Fs*A] directly on real DR4 data!
    * Run a 30-seed real-timestamp MC null calibration DIRECTLY on ULENS-0323 (84 epochs + 73d ELL + blending)
      to test whether A2's ULENS-0826 threshold (6.929) is severely under-calibrated for ULENS-0323!
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import sys
import json
import math
import time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import optimize, interpolate

DATA_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\data")
EP_DIR = DATA_DIR / "dr4_epochs"
SEAT2_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-2")
SEAT4_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4")

t_start_global = time.time()

print("=" * 94)
print("SEAT A4 (RED TEAM) — ROUND 4 PHASE 2B ADVERSARIAL PRE-CODEX AUDIT OF SEAT A2 DR4 RESULTS")
print("=" * 94)

# =============================================================================
# 0. INDEPENDENT PARALLAX, DATA LOADER, & 2D POLAR FINITE-SOURCE INTEGRATOR
# =============================================================================

def earth_parallax_proj(t_days, ra_deg, dec_deg, t_par):
    t_days = np.asarray(t_days, dtype=float)
    ra = math.radians(ra_deg)
    dec = math.radians(dec_deg)
    N_hat = np.array([-math.sin(dec) * math.cos(ra), -math.sin(dec) * math.sin(ra), math.cos(dec)])
    E_hat = np.array([-math.sin(ra), math.cos(ra), 0.0])
    n_orb = 2.0 * math.pi / 365.25636
    e_orb = 0.0167086
    varpi = math.radians(102.9373)
    eps = math.radians(23.43929)

    def r_vec(t_arr):
        M = n_orb * (t_arr - 2.006)
        nu = M + 2.0 * e_orb * np.sin(M) + 1.25 * (e_orb**2) * np.sin(2.0 * M)
        r = 1.0 - e_orb * np.cos(M) - 0.5 * (e_orb**2) * (np.cos(2.0 * M) - 1.0)
        lam = nu + varpi
        return np.vstack([r * np.cos(lam), r * np.sin(lam) * math.cos(eps), r * np.sin(lam) * math.sin(eps)])

    r_t = r_vec(t_days)
    r_0 = r_vec(np.array([t_par]))[:, 0]
    v_0 = (r_vec(np.array([t_par + 0.1]))[:, 0] - r_vec(np.array([t_par - 0.1]))[:, 0]) / 0.2
    ds = -(r_t - r_0[:, None] - v_0[:, None] * (t_days - t_par)[None, :])
    return N_hat @ ds, E_hat @ ds


def traj_u(t, t0, u0, tE, piN, piE, sN, sE):
    tau = (t - t0) / tE + piN * sN + piE * sE
    beta = u0 + piN * sE - piE * sN
    return np.hypot(tau, beta)


def pspl_A(u):
    u = np.maximum(np.asarray(u, dtype=float), 1e-10)
    return (u**2 + 2.0) / (u * np.sqrt(u**2 + 4.0))


def make_a4_lens_funcs(model_name, xi):
    """Independent Seat-A4 mass m(x) and convergence k(x) functions for all 4 families + PointMass."""
    xi = float(xi)
    if model_name == "ThinHollowShell_d0.05":
        r1, r2 = xi * 0.975, xi * 1.025
        den = r2**3 - r1**3
        m_f = lambda x: ((r2**3) * (1.0 - np.maximum(0.0, 1.0 - (np.asarray(x, dtype=float) / r2)**2)**1.5)
                         - (r1**3) * (1.0 - np.maximum(0.0, 1.0 - (np.asarray(x, dtype=float) / r1)**2)**1.5)) / den
        k_f = lambda x: 1.5 * (np.sqrt(np.maximum(0.0, r2**2 - np.asarray(x, dtype=float)**2))
                               - np.sqrt(np.maximum(0.0, r1**2 - np.asarray(x, dtype=float)**2))) / den
        return m_f, k_f, r2, (r1, r2)
    elif model_name == "ThickHollowShell_d0.35":
        r1, r2 = xi * 0.825, xi * 1.175
        den = r2**3 - r1**3
        m_f = lambda x: ((r2**3) * (1.0 - np.maximum(0.0, 1.0 - (np.asarray(x, dtype=float) / r2)**2)**1.5)
                         - (r1**3) * (1.0 - np.maximum(0.0, 1.0 - (np.asarray(x, dtype=float) / r1)**2)**1.5)) / den
        k_f = lambda x: 1.5 * (np.sqrt(np.maximum(0.0, r2**2 - np.asarray(x, dtype=float)**2))
                               - np.sqrt(np.maximum(0.0, r1**2 - np.asarray(x, dtype=float)**2))) / den
        return m_f, k_f, r2, (r1, r2)
    elif model_name == "DarkFermiBall_fw1o3":
        f_w = 1.0 / 3.0
        r1, r2 = xi * 0.9925, xi * 1.0075
        den = r2**3 - r1**3
        def m_f(x):
            x = np.asarray(x, dtype=float)
            mw = ((r2**3) * (1.0 - np.maximum(0.0, 1.0 - (x / r2)**2)**1.5)
                  - (r1**3) * (1.0 - np.maximum(0.0, 1.0 - (x / r1)**2)**1.5)) / den
            mc = 1.0 - np.maximum(0.0, 1.0 - (x / xi)**2)**1.5
            return f_w * mw + (1.0 - f_w) * mc
        def k_f(x):
            x = np.asarray(x, dtype=float)
            kw = 1.5 * (np.sqrt(np.maximum(0.0, r2**2 - x**2)) - np.sqrt(np.maximum(0.0, r1**2 - x**2))) / den
            kc = 1.5 * np.sqrt(np.maximum(0.0, xi**2 - x**2)) / (xi**3)
            return f_w * kw + (1.0 - f_w) * kc
        return m_f, k_f, r2, (r1, xi, r2)
    elif model_name == "l1_HollowBosonStar":
        inv2 = 1.0 / (xi**2)
        m_f = lambda x: 1.0 - (1.0 + (2.0 / 3.0) * (np.asarray(x, dtype=float)**2) * inv2) * np.exp(-(np.asarray(x, dtype=float)**2) * inv2)
        k_f = lambda x: (inv2 / 3.0) * (1.0 + 2.0 * (np.asarray(x, dtype=float)**2) * inv2) * np.exp(-(np.asarray(x, dtype=float)**2) * inv2)
        return m_f, k_f, 1.4 * xi, ()
    elif model_name == "PointMass":
        return (lambda x: np.ones_like(np.asarray(x, dtype=float))), (lambda x: np.zeros_like(np.asarray(x, dtype=float))), 0.1, ()
    else:
        raise ValueError(model_name)


# Precompute 24-pt Gauss-Legendre sin^2-mapped endpoint nodes for Seat A4's independent 2D polar integrator
_GL24_U, _GL24_W = np.polynomial.legendre.leggauss(24)
_T24 = 0.5 * (_GL24_U + 1.0)
_W24 = 0.5 * _GL24_W
_S24 = 0.5 * (1.0 - np.cos(math.pi * _T24))
_WS24 = _W24 * (0.5 * math.pi * np.sin(math.pi * _T24))


def build_a4_exact_2d_polar_integrator(model_name, xi, rho_star=0.01):
    """
    Completely independent Seat-A4 exact 2D image-plane polar finite-source integrator!
    Includes explicit knots at shell wall slope discontinuities AND exact root-splitting at
    |u(x)| = |u0 +/- rho_*| + analytic full-disk area pi*(kb^2 - ka^2).
    """
    m_f, k_f, rf, extra_breaks = make_a4_lens_funcs(model_name, xi)
    rf = max(float(rf), 1e-3)
    x_max = 35.0
    parts = [
        np.geomspace(1e-6, min(0.05 * rf, 1e-2), 180, endpoint=False),
        np.linspace(min(0.05 * rf, 1e-2), 1.4 * rf, 1800, endpoint=False),
        np.linspace(1.4 * rf, max(3.5, 2.5 * rf), 1200, endpoint=False),
        np.linspace(max(3.5, 2.5 * rf), 12.0, 600, endpoint=False),
        np.geomspace(12.0, x_max, 300),
    ]
    if extra_breaks:
        b_lo, b_hi = min(extra_breaks), max(extra_breaks)
        parts.append(np.linspace(max(1e-6, 0.96 * b_lo), min(x_max, 1.04 * b_hi), 300))
        parts.append(np.array(extra_breaks, dtype=float))
    x_grid = np.unique(np.concatenate(parts))
    u_signed_grid = x_grid - m_f(x_grid) / x_grid
    u_abs_grid = np.abs(u_signed_grid)

    # Locate exact zeros of u(x) and local extrema of |u(x)| to cluster fast interpolator around caustics!
    caustic_us = []
    du_sign = np.diff(u_signed_grid)
    ext_idx = np.where(du_sign[:-1] * du_sign[1:] <= 0.0)[0] + 1
    for idx in ext_idx:
        if 0 < idx < len(x_grid) - 1:
            caustic_us.append(float(u_abs_grid[idx]))
    for b in extra_breaks:
        caustic_us.append(abs(float(b) - float(m_f(b)) / float(b)))
    caustic_us = sorted(set(round(u, 6) for u in caustic_us if 0.0 < u < 28.0))

    def u_abs_scalar(x):
        return abs(x - float(m_f(x)) / x)

    def eval_exact(u0_arr):
        u0_arr = np.atleast_1d(np.asarray(u0_arr, dtype=float))
        inv_area = 1.0 / (math.pi * rho_star**2)
        out = np.empty_like(u0_arr)
        for k, u0 in enumerate(u0_arr):
            u0 = abs(float(u0))
            if u0 > 28.0:
                out[k] = 1.0 + 1.0 / (u0**4)
                continue
            lo = abs(u0 - rho_star)
            hi = u0 + rho_star
            inner_thresh = max(0.0, rho_star - u0)

            seg_lo = np.minimum(u_abs_grid[:-1], u_abs_grid[1:])
            idx_act = np.where(seg_lo <= hi)[0]
            if len(idx_act) == 0:
                out[k] = 1.0
                continue

            area_img = 0.0
            breaks = np.where(np.diff(idx_act) > 1)[0]
            starts = np.concatenate([[idx_act[0]], idx_act[breaks + 1]])
            ends = np.concatenate([idx_act[breaks], [idx_act[-1]]])

            for i0, i1 in zip(starts, ends):
                xa_run, xb_run = float(x_grid[i0]), float(x_grid[i1 + 1])
                knots = [xa_run, xb_run]
                # Include explicit shell wall slope breaks inside this run!
                for eb in extra_breaks:
                    if xa_run < eb < xb_run:
                        knots.append(float(eb))
                # Include u(x)=0 crossings inside this run (|u(x)| cusp)!
                sa = u_signed_grid[i0 : i1 + 1]
                sb = u_signed_grid[i0 + 1 : i1 + 2]
                for c in np.where(sa * sb < 0.0)[0]:
                    ci = i0 + c
                    knots.append(optimize.brentq(lambda xx: xx - float(m_f(xx)) / xx,
                                                 float(x_grid[ci]), float(x_grid[ci + 1]), xtol=1e-13))
                thresholds = [hi] if u0 < 1e-12 else [lo, hi]
                for th in thresholds:
                    fa = u_abs_grid[i0 : i1 + 1] - th
                    fb = u_abs_grid[i0 + 1 : i1 + 2] - th
                    for c in np.where(fa * fb <= 0.0)[0]:
                        ci = i0 + c
                        xa, xb = float(x_grid[ci]), float(x_grid[ci + 1])
                        va, vb = float(fa[c]), float(fb[c])
                        if va == 0.0:
                            knots.append(xa)
                        elif vb == 0.0:
                            knots.append(xb)
                        else:
                            knots.append(optimize.brentq(lambda xx: u_abs_scalar(xx) - th, xa, xb, xtol=1e-13))
                knots.sort()
                dedup_k = [knots[0]]
                for kn in knots[1:]:
                    if kn - dedup_k[-1] > 1e-12:
                        dedup_k.append(kn)
                for ka, kb in zip(dedup_k[:-1], dedup_k[1:]):
                    xmid = 0.5 * (ka + kb)
                    umid = u_abs_scalar(xmid)
                    if umid > hi + 1e-12:
                        continue
                    if u0 < rho_star and umid <= inner_thresh - 1e-12:
                        area_img += math.pi * (kb * kb - ka * ka)
                    elif u0 >= 1e-12:
                        xm = ka + (kb - ka) * _S24
                        wm = (kb - ka) * _WS24
                        ua = np.abs(xm - m_f(xm) / xm)
                        cpsi = np.clip((ua**2 + u0**2 - rho_star**2) / (2.0 * np.maximum(ua, 1e-15) * u0), -1.0, 1.0)
                        area_img += float(np.sum(wm * xm * (2.0 * np.arccos(cpsi))))
            out[k] = max(inv_area * area_img, 1.0)
        return out

    def build_pchip():
        parts_u = [
            np.linspace(0.0, max(0.05, 3.0 * rho_star), 30, endpoint=False),
            np.linspace(max(0.05, 3.0 * rho_star), 3.0, 180, endpoint=False),
            np.geomspace(3.0, 28.0, 80),
        ]
        for uc in caustic_us:
            parts_u.append(np.linspace(max(0.0, uc - 3.0 * rho_star), min(28.0, uc + 3.0 * rho_star), 41))
            parts_u.append(np.linspace(max(0.0, uc - 10.0 * rho_star), min(28.0, uc + 10.0 * rho_star), 21))
        ug = np.unique(np.concatenate(parts_u))
        Ag = eval_exact(ug)
        return interpolate.PchipInterpolator(ug, Ag, extrapolate=False)

    return eval_exact, build_pchip, caustic_us


def solve_linear_flux_a4(A_model, F_obs, sig_eff, allow_blending=True, ell_trig=None, return_coeffs=False):
    w = 1.0 / sig_eff
    if ell_trig is None:
        if not allow_blending:
            Aw, Fw = A_model * w, F_obs * w
            F0 = max(1e-6, float(np.dot(Aw, Fw) / max(1e-30, np.dot(Aw, Aw))))
            chi2 = float(np.sum(((F_obs - F0 * A_model) * w) ** 2))
            return (chi2, F0, 1.0, None) if return_coeffs else (chi2, F0, 1.0)
        w2 = w**2
        s1, sA, sAA = float(np.sum(w2)), float(np.sum(w2 * A_model)), float(np.sum(w2 * A_model**2))
        sF, sFA = float(np.sum(w2 * F_obs)), float(np.sum(w2 * F_obs * A_model))
        det = s1 * sAA - sA * sA
        Fb, Fs = ((sAA * sF - sA * sFA) / det, (-sA * sF + s1 * sFA) / det) if det > 1e-24 else (-1.0, 0.0)
        if Fb < 0.0 or Fs <= 0.0:
            F0 = max(1e-6, sFA / max(1e-30, sAA))
            chi2 = float(np.sum(((F_obs - F0 * A_model) * w) ** 2))
            return (chi2, F0, 1.0, None) if return_coeffs else (chi2, F0, 1.0)
        chi2 = float(np.sum(((F_obs - (Fb + Fs * A_model)) * w) ** 2))
        return (chi2, Fb + Fs, Fs / (Fb + Fs), None) if return_coeffs else (chi2, Fb + Fs, Fs / (Fb + Fs))
    else:
        c1, s1, c2, s2 = ell_trig
        X_src = np.column_stack([A_model, A_model * c1, A_model * s1, A_model * c2, A_model * s2])
        Xw_s = X_src * w[:, None]
        Fw = F_obs * w
        cf0, _, _, _ = np.linalg.lstsq(Xw_s, Fw, rcond=None)
        if cf0[0] <= 0.0:
            cf0[0] = 1e-6
        chi2_0 = float(np.sum((Fw - Xw_s @ cf0) ** 2))
        if not allow_blending:
            return (chi2_0, float(cf0[0]), 1.0, cf0) if return_coeffs else (chi2_0, float(cf0[0]), 1.0)
        X_full = np.column_stack([np.ones_like(A_model), X_src])
        Xw_f = X_full * w[:, None]
        cf1, _, _, _ = np.linalg.lstsq(Xw_f, Fw, rcond=None)
        if cf1[0] >= 0.0 and cf1[1] > 0.0:
            chi2_1 = float(np.sum((Fw - Xw_f @ cf1) ** 2))
            if chi2_1 <= chi2_0:
                return (chi2_1, float(cf1[0] + cf1[1]), float(cf1[1] / (cf1[0] + cf1[1])), cf1) if return_coeffs else (chi2_1, float(cf1[0] + cf1[1]), float(cf1[1] / (cf1[0] + cf1[1])))
        return (chi2_0, float(cf0[0]), 1.0, np.concatenate([[0.0], cf0])) if return_coeffs else (chi2_0, float(cf0[0]), 1.0)


# =============================================================================
# LOAD REAL GAIA DR4 DATA + SEAT A2 ROUND 4 JSON
# =============================================================================
with open(SEAT2_DIR / "round4_bulletproof_results.json", "r", encoding="utf-8") as f:
    a2_res = json.load(f)

ep = pd.read_parquet(EP_DIR / "gaiadr4_top9_EpochPhotometry.parquet")
aa = pd.read_parquet(EP_DIR / "gaiadr4_top9_AllSourceAstrometry.parquet")
ml = pd.read_csv(DATA_DIR / "gaiadr4_VariMicrolensing.csv")

# ULENS-0826
sid8 = 4511290951726598656
sub8 = ep[(ep["source_id"] == sid8) & ep["g_flux"].notna()].sort_values("g_obs_time").copy()
row8 = ml[ml["source_id"] == sid8].iloc[0]
aa8 = aa[aa["source_id"] == sid8].iloc[0]
t8, F8, sig8 = sub8["g_obs_time"].values, sub8["g_flux"].values, sub8["g_flux_error"].values
sN8, sE8 = earth_parallax_proj(t8, float(aa8["ra"]), float(aa8["dec"]), float(row8["paczynski2_tmax"]))

# ULENS-0323
sid3 = 4055680099471023616
sub3 = ep[(ep["source_id"] == sid3) & ep["g_flux"].notna()].sort_values("g_obs_time").copy()
row3 = ml[ml["source_id"] == sid3].iloc[0]
aa3 = aa[aa["source_id"] == sid3].iloc[0]
t3, F3, Fe3 = sub3["g_obs_time"].values, sub3["g_flux"].values, sub3["g_flux_error"].values
sN3, sE3 = earth_parallax_proj(t3, float(aa3["ra"]), float(aa3["dec"]), float(row3["paczynski2_tmax"]))

# Reconstruct A2's exact ULENS-0323 ELL trig & sig3 (AND later test alternative ELL models in Front 4!)
P_ell_a2 = float(a2_res["ulens_0323_kaczmarek_2612_06217"]["P_orb_fit_d"])
sig_stoch_a2 = float(a2_res["ulens_0323_kaczmarek_2612_06217"]["residual_stoch_floor_pct"]) / 100.0
# Recompute exact sig_stoch_3 from A2's formula so float precision matches identically
w1_3_a2, w2_3_a2 = 2.0 * math.pi * t3 / P_ell_a2, 4.0 * math.pi * t3 / P_ell_a2
ell_trig_3_a2 = (np.cos(w1_3_a2), np.sin(w1_3_a2), np.cos(w2_3_a2), np.sin(w2_3_a2))
far3_a2 = np.abs(t3 - 2948.0) > 250.0
X_far_a2 = np.column_stack([np.ones(far3_a2.sum()), np.cos(w1_3_a2[far3_a2]), np.sin(w1_3_a2[far3_a2]),
                            np.cos(w2_3_a2[far3_a2]), np.sin(w2_3_a2[far3_a2])])
cf_far_a2, _, _, _ = np.linalg.lstsq(X_far_a2 / Fe3[far3_a2, None], F3[far3_a2] / Fe3[far3_a2], rcond=None)
res_far3_a2 = F3[far3_a2] - X_far_a2 @ cf_far_a2
dof_far3_a2 = int(far3_a2.sum()) - 5
sig_stoch_exact = float(optimize.brentq(lambda sf: float(np.sum((res_far3_a2 / np.hypot(Fe3[far3_a2], sf * F3[far3_a2]))**2)) / dof_far3_a2 - 1.0, 0.0, 0.15))
sig3_a2 = np.hypot(Fe3, sig_stoch_exact * F3)

print(f"Loaded ULENS-0826 (N={len(t8)}) and ULENS-0323 (N={len(t3)}, A2 P_orb={P_ell_a2:.4f}d, sig_stoch={sig_stoch_exact*100:.4f}%)")

metrics = {"front1": {}, "front2": {}, "front3": {}, "front4": {}}

# =============================================================================
# FRONT 1 — FULL JSON & REPORT CONSISTENCY AUDIT (ALL 681 GRID POINTS!)
# =============================================================================
print("\n" + "=" * 94)
print("[FRONT 1] FULL JSON & REPORT CONSISTENCY AUDIT (681 GRID POINTS + TIER A/B + REPRODUCIBILITY)")
print("=" * 94)

emp95 = float(a2_res["calibration_0826"]["calibrated_95_threshold"])
f1_summary = {}
total_pts = 0
total_nest_viol = 0
xi0_excluded_0323 = []

for tkey in ["profile_ULENS_0826", "profile_ULENS_0323"]:
    prof = a2_res[tkey]
    c_pm1 = float(prof["chi2_pointmass_fs1"])
    c_pm2 = float(prof["chi2_pointmass_free"])
    f1_summary[tkey] = {}
    print(f"\n  Target: {tkey} (PSPL fs=1: {c_pm1:.4f}, free: {c_pm2:.4f}, emp95={emp95:.4f})")
    for mname, md in prof["models"].items():
        xs = np.array(md["xi_grid"], dtype=float)
        c1 = np.array(md["unblended_fs1"]["chi2"], dtype=float)
        c2 = np.array(md["free_blend"]["chi2"], dtype=float)
        dc1_null = c1 - c_pm1
        dc2_null = c2 - c_pm2
        nv = int(np.sum(c2 > c1 + 1e-6))
        total_pts += len(xs)
        total_nest_viol += nv

        # Compute exact Tier A null-anchored outer bounds (smallest xi above which ALL points > th)
        def null_outer(dc_arr, th):
            # Walk backward from rightmost point to find last point <= th, interpolate
            below = np.where(dc_arr <= th)[0]
            if len(below) == 0:
                return float(xs[0])
            j = int(below[-1])
            if j == len(xs) - 1:
                return None
            frac = (th - dc_arr[j]) / max(1e-12, dc_arr[j + 1] - dc_arr[j])
            return round(float(xs[j] + np.clip(frac, 0.0, 1.0) * (xs[j + 1] - xs[j])), 4)

        ta1_95, ta1_3s, ta1_5s = null_outer(dc1_null, emp95), null_outer(dc1_null, 9.0), null_outer(dc1_null, 25.0)
        ta2_95, ta2_3s, ta2_5s = null_outer(dc2_null, emp95), null_outer(dc2_null, 9.0), null_outer(dc2_null, 25.0)

        # Check whether xi -> 0 (PSPL null) is EXCLUDED under Tier B emp95!
        c1_min = float(md["unblended_fs1"]["chi2_min"])
        c2_min = float(md["free_blend"]["chi2_min"])
        dc_null_vs_min_1 = c_pm1 - c1_min
        dc_null_vs_min_2 = c_pm2 - c2_min
        if tkey == "profile_ULENS_0323":
            if dc_null_vs_min_1 > emp95:
                xi0_excluded_0323.append((mname, "fs=1", round(dc_null_vs_min_1, 3)))
            if dc_null_vs_min_2 > emp95:
                xi0_excluded_0323.append((mname, "free", round(dc_null_vs_min_2, 3)))

        # Inspect suspicious spots (narrow gaps, non-monotonic spikes in dc1/dc2)
        print(f"    {mname:22s} ({len(xs):2d} pts, nest_viol={nv}):")
        print(f"      Tier A null-anchored (fs=1 / free): 95%>{ta1_95}/{ta2_95}, 3s>{ta1_3s}/{ta2_3s}, 5s>{ta1_5s}/{ta2_5s}")
        print(f"      Null PSPL vs chi2_min: fs1={dc_null_vs_min_1:+.3f}, free={dc_null_vs_min_2:+.3f} (excl @ 6.93? fs1={dc_null_vs_min_1>emp95}, free={dc_null_vs_min_2>emp95})")
        print(f"      Tier B emp95 allowed fs1 : {md['unblended_fs1']['allowed_emp95']}")
        print(f"      Tier B emp95 allowed free: {md['free_blend']['allowed_emp95']}")

        # Inspect ThickHollowShell free_blend anomaly between 1.04 and 1.35 on ULENS-0826!
        if tkey == "profile_ULENS_0826" and mname == "ThickHollowShell_d0.35":
            mask_anom = (xs >= 1.00) & (xs <= 1.40)
            print("      [INSPECT ThickShell ULENS-0826 cliff 1.00..1.40]:")
            for x_, a_, b_, fs_ in zip(xs[mask_anom], c1[mask_anom], c2[mask_anom], np.array(md["free_blend"]["fs_best"])[mask_anom]):
                print(f"        xi={x_:7.5f}: chi2_fs1={a_:8.3f} (d_null={a_-c_pm1:+7.2f}), chi2_free={b_:8.3f} (d_null={b_-c_pm2:+7.2f}, fs={fs_:.3f})")

        f1_summary[tkey][mname] = {
            "n_pts": len(xs), "nested_violations": nv,
            "tierA_fs1": [ta1_95, ta1_3s, ta1_5s], "tierA_free": [ta2_95, ta2_3s, ta2_5s],
            "pspl_minus_min_fs1": round(dc_null_vs_min_1, 4), "pspl_minus_min_free": round(dc_null_vs_min_2, 4),
            "tierB_allowed_fs1": md["unblended_fs1"]["allowed_emp95"],
            "tierB_allowed_free": md["free_blend"]["allowed_emp95"],
        }

# Check JSON spotcheck reproducibility gap
adv8_n = a2_res["adversarial_spotcheck_0826"]["n_tested"]
adv3_n = a2_res["adversarial_spotcheck_0323"]["n_tested"]
has_free_flag_in_json = any("counterexample_free" in d for d in a2_res["adversarial_spotcheck_0826"]["details"])
print(f"\n  [REPRODUCIBILITY CHECK] Total nested violations in JSON: {total_nest_viol}/{total_pts}")
print(f"  [REPRODUCIBILITY CHECK] JSON spotchecks: ULENS-0826 n={adv8_n}, ULENS-0323 n={adv3_n} (total={adv8_n+adv3_n}); free_blend check persisted in JSON/code? {has_free_flag_in_json}!")
print(f"  [ULENS-0323 SELF-CONTRADICTION] Model-modes falsely excluding true point-mass BH (xi=0) at emp95=6.93: {len(xi0_excluded_0323)}/8 -> {xi0_excluded_0323}")

metrics["front1"] = {
    "total_pts": total_pts, "total_nested_violations": total_nest_viol,
    "json_spotcheck_counts": [adv8_n, adv3_n], "free_blend_spotcheck_persisted": has_free_flag_in_json,
    "ulens0323_xi0_falsely_excluded": xi0_excluded_0323, "summary": f1_summary,
}

# =============================================================================
# FRONT 2 — INDEPENDENT 2D POLAR FLUX CROSS-CHECK + ERRATUM + BIRKHOFF CHECK
# =============================================================================
print("\n" + "=" * 94)
print("[FRONT 2] INDEPENDENT 2D POLAR INTEGRATOR CROSS-CHECK vs A2 + ERRATUM + BIRKHOFF PLATEAU")
print("=" * 94)

# Import A2's make_lens_model strictly read-only for direct function-level cross-check
sys.path.insert(0, str(SEAT2_DIR))
import round4_bulletproof_dr4 as a2_mod

flux_xcheck = {}
for mname in ["ThinHollowShell_d0.05", "ThickHollowShell_d0.35", "DarkFermiBall_fw1o3", "l1_HollowBosonStar"]:
    # Test at BOTH caustic-forming optimum (best_xi on ULENS-0826) AND exterior/cliff regime (xi=0.90, 1.15)!
    best_xi = float(a2_res["profile_ULENS_0826"]["models"][mname]["unblended_fs1"]["best_xi"])
    best_p = np.array(a2_res["profile_ULENS_0826"]["models"][mname]["unblended_fs1"]["best_params"], dtype=float)
    a2_c2_best = float(a2_res["profile_ULENS_0826"]["models"][mname]["unblended_fs1"]["chi2_min"])

    u_best = traj_u(t8, *best_p, sN8, sE8)
    eval_a4, _, _ = build_a4_exact_2d_polar_integrator(mname, best_xi, rho_star=0.01)
    lo_a2 = a2_mod.make_lens_model(mname, best_xi)
    A_a4 = eval_a4(u_best)
    A_a2 = np.array([lo_a2.A_2d_exact(float(uv), 0.01) if uv <= 28.0 else 1.0 + 1.0 / (uv**4) for uv in u_best])
    rel_diff_best = float(np.max(np.abs(A_a4 - A_a2) / A_a2))
    c2_a4_best, _, _ = solve_linear_flux_a4(A_a4, F8, sig8, allow_blending=False)

    # Also test right across caustic & cliff at xi = 0.70 and xi = 1.10 on dense u_test
    u_dense_chk = np.array([0.005, 0.05, 0.30, 0.55, 0.75, 0.90, 1.15, 1.60, 2.40])
    max_rel_extra = 0.0
    for xi_chk in [0.70, 1.10]:
        ev_chk, _, _ = build_a4_exact_2d_polar_integrator(mname, xi_chk, rho_star=0.01)
        lo_chk = a2_mod.make_lens_model(mname, xi_chk)
        Aa4_c = ev_chk(u_dense_chk)
        Aa2_c = np.array([lo_chk.A_2d_exact(float(uv), 0.01) for uv in u_dense_chk])
        max_rel_extra = max(max_rel_extra, float(np.max(np.abs(Aa4_c - Aa2_c) / Aa2_c)))

    print(f"  {mname:22s} @ best_xi={best_xi:.3f}: max|A_A4-A_A2|/A = {rel_diff_best:.2e}, "
          f"chi2_A4={c2_a4_best:.4f} vs A2_JSON={a2_c2_best:.4f} (diff={c2_a4_best-a2_c2_best:+.5f}) | extra(0.7,1.1)={max_rel_extra:.2e}")
    flux_xcheck[mname] = {
        "best_xi": best_xi, "max_rel_diff_at_best": rel_diff_best,
        "chi2_a4": round(c2_a4_best, 5), "chi2_a2_json": a2_c2_best,
        "max_rel_diff_extra_0p7_1p1": max_rel_extra,
    }

# Verify A2's delta_crit(xi) erratum table independently!
print("\n  [ERRATUM TABLE VERIFICATION: Uniform Hollow Shell delta_crit(xi) & l=1 BS xi_crit]")
def min_dudx_shell(xi, delta):
    r1, r2 = xi * (1.0 - 0.5 * delta), xi * (1.0 + 0.5 * delta)
    den = r2**3 - r1**3
    # Minimum of du/dr occurs inside the wall r in [r1, r2]!
    r_g = np.linspace(max(1e-6, r1), r2, 4000)
    m_v = ((r2**3) * (1.0 - np.maximum(0.0, 1.0 - (r_g / r2)**2)**1.5)
           - (r1**3) * (1.0 - np.maximum(0.0, 1.0 - (r_g / r1)**2)**1.5)) / den
    k_v = 1.5 * (np.sqrt(np.maximum(0.0, r2**2 - r_g**2)) - np.sqrt(np.maximum(0.0, r1**2 - r_g**2))) / den
    du = 1.0 + m_v / (r_g**2) - 2.0 * k_v
    return float(np.min(du))

erratum_check = {}
a2_claimed_dcrit = {0.70: 1.6104, 1.00: 0.7466, 1.20: 0.4517, 1.50: 0.2274, 2.00: 0.0871}
for xi_e, a2_dc in a2_claimed_dcrit.items():
    dc_ind = float(optimize.brentq(lambda d: min_dudx_shell(xi_e, d), 1e-4, 1.999, xtol=1e-6))
    md_35 = min_dudx_shell(xi_e, 0.35)
    print(f"    xi={xi_e:.2f}: A4 delta_crit={dc_ind:.4f} vs A2={a2_dc:.4f} (diff={dc_ind-a2_dc:+.4f}) | min(du/dr)@d=0.35 = {md_35:+.5f}")
    erratum_check[f"xi_{xi_e:.2f}"] = {"a4_dcrit": round(dc_ind, 5), "a2_dcrit": a2_dc, "min_dudx_d035": round(md_35, 5)}

# Check l=1 BS xi_crit
def min_dudx_l1(xi):
    r_g = np.linspace(1e-5, 3.0 * xi, 5000)
    z = (r_g / xi)**2
    m_v = 1.0 - (1.0 + (2.0 / 3.0) * z) * np.exp(-z)
    k_v = (1.0 / (3.0 * xi**2)) * (1.0 + 2.0 * z) * np.exp(-z)
    return float(np.min(1.0 + m_v / (r_g**2) - 2.0 * k_v))

xi_crit_l1 = float(optimize.brentq(min_dudx_l1, 0.1, 2.0, xtol=1e-6))
print(f"    l=1 Hollow Boson Star: A4 xi_crit={xi_crit_l1:.4f} vs A2=0.6539 (diff={xi_crit_l1-0.6539:+.4f})")
erratum_check["l1_BS_xi_crit"] = {"a4": round(xi_crit_l1, 5), "a2": 0.6539}

# Independently verify Birkhoff exterior plateau A_+(u) = 0.5 + 0.5 * A_PSPL(u) on ULENS-0826!
def ob_birkhoff(p):
    if not (2260 < p[0] < 2560 and -3.5 < p[1] < 3.5 and 10 < p[2] < 600 and abs(p[3]) < 2 and abs(p[4]) < 2):
        return 1e12
    u = traj_u(t8, *p, sN8, sE8)
    A_ext = 0.5 + 0.5 * pspl_A(u)
    c2, _, _ = solve_linear_flux_a4(A_ext, F8, sig8, allow_blending=False)
    return c2

r_birk = optimize.minimize(ob_birkhoff, [2413.0, -0.42, 127.0, 0.01, -0.07], method="Nelder-Mead",
                           options={"maxiter": 4000, "xatol": 1e-7, "fatol": 1e-7})
u_birk = traj_u(t8, *r_birk.x, sN8, sE8)
u_min_birk = float(np.min(u_birk))
r_plus_min = 0.5 * (u_min_birk + math.sqrt(u_min_birk**2 + 4.0))
piE_birk = math.hypot(r_birk.x[3], r_birk.x[4])
print(f"\n  [BIRKHOFF EXTERIOR PLATEAU VERIFICATION ON ULENS-0826]")
print(f"    A4 exact chi2_ext = {r_birk.fun:.4f} (A2: 103.9535) | u0={r_birk.x[1]:.4f}, tE={r_birk.x[2]:.2f} d (A2: 127.30 d), piE={piE_birk:.4f} (A2: 0.0709)")
print(f"    u_min = {u_min_birk:.4f} -> r_+(u_min) = {r_plus_min:.4f} (A2: 1.2338)")
metrics["front2"] = {
    "flux_xcheck": flux_xcheck, "erratum_check": erratum_check,
    "birkhoff_plateau_0826": {
        "chi2_ext": round(float(r_birk.fun), 5), "params": [round(float(v), 5) for v in r_birk.x],
        "u_min": round(u_min_birk, 5), "r_plus_min": round(r_plus_min, 5), "piE": round(piE_birk, 5),
    }
}

# =============================================================================
# FRONT 3 — HARD OFF-GRID COUNTEREXAMPLE HUNT (GATE G6, >= 44 POINTS!)
# =============================================================================
print("\n" + "=" * 94)
print("[FRONT 3] HARD OFF-GRID COUNTEREXAMPLE HUNT (GATE G6 — DIFFERENTIAL EVOLUTION + 16 SEEDS)")
print("=" * 94)

def a4_global_attack_at_xi(model_name, xi_val, t, F, sig, sN, sE, p_pm_fs1, p_pm_free, ell_trig,
                           extra_seeds=(), rho_star=0.01, use_de=True):
    """
    MERCILESS Global + Multi-Start Optimizer (STRONGER than Seat A2!):
      1. Builds independent Seat-A4 2D polar PCHIP table.
      2. Runs 14+ diverse physical seeds (incl. +/-u0, Birkhoff exterior branch, low-u0 small-fs
         interior branch, zero/flipped parallax, shifted t0) + optional Differential Evolution!
      3. Evaluates BOTH fs=1 AND strictly-nested free_blend, verified with UN-INTERPOLATED exact 2D polar flux!
    """
    eval_exact, build_pchip, _ = build_a4_exact_2d_polar_integrator(model_name, xi_val, rho_star=rho_star)
    pchip = build_pchip()
    t0_ref = float(p_pm_fs1[0])

    def run_mode(allow_bl, base_seeds, de_flag):
        def eval_fast(p):
            t0, u0, tE, piN, piE = p
            if not (t0_ref - 150.0 < t0 < t0_ref + 150.0 and -3.5 < u0 < 3.5 and 10.0 < tE < 600.0
                    and abs(piN) < 2.0 and abs(piE) < 2.0):
                return 1e12
            u = traj_u(t, t0, u0, tE, piN, piE, sN, sE)
            A = np.where(u <= 28.0, pchip(u), 1.0 + 1.0 / np.maximum(u, 1.0)**4)
            c2, _, _ = solve_linear_flux_a4(np.maximum(A, 1.0), F, sig, allow_blending=allow_bl, ell_trig=ell_trig)
            return c2

        def eval_ex(p):
            u = traj_u(t, *p, sN, sE)
            A = eval_exact(u)
            return solve_linear_flux_a4(A, F, sig, allow_blending=allow_bl, ell_trig=ell_trig)

        # Rank all seeds
        scored = []
        for s in base_seeds:
            val = eval_fast(s)
            if val < 1e11:
                scored.append((val, np.array(s, dtype=float)))
        scored.sort(key=lambda z: z[0])

        best_c = 1e18
        best_p = scored[0][1].copy()

        # Run Nelder-Mead + Powell on top 5 distinct seeds
        for idx_s, (_, st) in enumerate(scored[:5]):
            o1 = optimize.minimize(eval_fast, st, method="Nelder-Mead",
                                   options={"maxiter": 500, "xatol": 5e-4, "fatol": 5e-4})
            pc, cc = o1.x, float(o1.fun)
            if idx_s < 3 or cc < best_c + 6.0:
                bnds = [(t0_ref - 149.0, t0_ref + 149.0), (-3.49, 3.49), (10.5, 595.0), (-1.99, 1.99), (-1.99, 1.99)]
                o2 = optimize.minimize(eval_fast, pc, method="Powell", bounds=bnds,
                                       options={"maxfev": 1600, "xtol": 1e-3, "ftol": 1e-3})
                if o2.fun < cc:
                    pc, cc = o2.x, float(o2.fun)
                o3 = optimize.minimize(eval_fast, pc, method="Nelder-Mead",
                                       options={"maxiter": 300, "xatol": 2e-4, "fatol": 2e-4})
                if o3.fun < cc:
                    pc, cc = o3.x, float(o3.fun)
            if cc < best_c:
                best_c, best_p = cc, pc

        # Global Differential Evolution escape search!
        if de_flag:
            de_bnds = [
                (t0_ref - 55.0, t0_ref + 55.0),
                (-1.6, 1.6),
                (35.0, 320.0),
                (-0.6, 0.6),
                (-0.6, 0.6),
            ]
            de_res = optimize.differential_evolution(
                eval_fast, de_bnds, maxiter=22, popsize=7, tol=1e-2, seed=2026 + int(round(xi_val * 1000)),
                polish=False, workers=1
            )
            if de_res.fun < best_c + 3.0:
                o_de = optimize.minimize(eval_fast, de_res.x, method="Nelder-Mead",
                                         options={"maxiter": 500, "xatol": 3e-4, "fatol": 3e-4})
                if o_de.fun < best_c:
                    best_c, best_p = float(o_de.fun), o_de.x

        # Final UN-INTERPOLATED exact 2D polar verification!
        c_ex, _, fs_ex = eval_ex(best_p)
        # Also verify top raw seed in case PCHIP had tiny edge ripple
        c_s0, _, fs_s0 = eval_ex(scored[0][1])
        if c_s0 < c_ex:
            c_ex, best_p, fs_ex = c_s0, scored[0][1], fs_s0
        return float(c_ex), best_p, float(fs_ex)

    p = p_pm_fs1
    diverse_seeds = list(extra_seeds) + [
        p,
        np.array([p[0], -p[1], p[2], p[3], p[4]]),
        np.array([p[0], -0.4235, 127.3, 0.01, -0.071]),     # Birkhoff exterior branch (-u0)
        np.array([p[0], +0.4235, 127.3, 0.01, -0.071]),     # Birkhoff exterior branch (+u0)
        np.array([p[0], 0.25 * p[1], 2.0 * p[2], p[3], p[4]]),   # Deep blend/interior branch
        np.array([p[0], -0.25 * p[1], 2.0 * p[2], -p[3], -p[4]]),
        np.array([p[0], 0.12, 260.0, 0.0, 0.0]),            # Ultra-small u0 / small fs branch
        np.array([p[0], -0.12, 260.0, 0.0, 0.0]),
        np.array([p[0], 0.65 * p[1], 1.3 * p[2], 0.0, 0.0]),
        np.array([p[0], 1.2 * p[1], 0.80 * p[2], p[3], p[4]]),
        np.array([p[0] + 15.0, p[1], p[2], p[3], p[4]]),
        np.array([p[0] - 15.0, p[1], p[2], p[3], p[4]]),
    ]

    c1, p1, _ = run_mode(False, diverse_seeds, use_de)
    seeds_free = [p1, p_pm_free] + diverse_seeds
    c2, p2, fs2 = run_mode(True, seeds_free, use_de)
    # Guarantee strict nesting on exact 2D evaluation
    if c2 > c1 + 1e-7:
        u1 = traj_u(t, *p1, sN, sE)
        c2_chk, _, fs_chk = solve_linear_flux_a4(eval_exact(u1), F, sig, allow_blending=True, ell_trig=ell_trig)
        if c2_chk < c2:
            c2, p2, fs2 = float(c2_chk), p1.copy(), float(fs_chk)
    return c1, p1, c2, p2, fs2


# Build adversarial off-grid probe list targeting EVERY claimed excluded gap, narrow sliver, and outer wall!
# Format: (target_key, model_name, xi_probe, tag_desc)
probe_list = [
    # --- ULENS-0826: ThinHollowShell_d0.05 (Tier A >1.085; Tier B fs1: [0.05,0.26],[0.26,0.409]; free: [0.05,0.490]) ---
    ("profile_ULENS_0826", "ThinHollowShell_d0.05", 0.2598, "sliver_split_0.260"),
    ("profile_ULENS_0826", "ThinHollowShell_d0.05", 0.4500, "TierB_fs1_gap"),
    ("profile_ULENS_0826", "ThinHollowShell_d0.05", 0.5250, "TierB_both_gap"),
    ("profile_ULENS_0826", "ThinHollowShell_d0.05", 0.6400, "TierB_both_gap"),
    ("profile_ULENS_0826", "ThinHollowShell_d0.05", 0.9200, "Birkhoff_plateau_TierB_excl"),
    ("profile_ULENS_0826", "ThinHollowShell_d0.05", 1.0950, "TierA_cliff_just_outside"),
    ("profile_ULENS_0826", "ThinHollowShell_d0.05", 1.1800, "TierA_outer_wall"),

    # --- ULENS-0826: ThickHollowShell_d0.35 (Tier A >1.054; Tier B fs1: [0.05,0.228],[0.235,0.249],[0.250,0.340]; free: [0.05,0.386],[0.418,0.426]) ---
    ("profile_ULENS_0826", "ThickHollowShell_d0.35", 0.2315, "TINY_SLIVER_fs1_[0.228,0.235]"),
    ("profile_ULENS_0826", "ThickHollowShell_d0.35", 0.2496, "TINY_SLIVER_fs1_[0.249,0.250]"),
    ("profile_ULENS_0826", "ThickHollowShell_d0.35", 0.3000, "Codex_xi030_recheck"),
    ("profile_ULENS_0826", "ThickHollowShell_d0.35", 0.3500, "Phase1_xi035_recheck"),
    ("profile_ULENS_0826", "ThickHollowShell_d0.35", 0.4020, "NARROW_GAP_free_[0.386,0.418]"),
    ("profile_ULENS_0826", "ThickHollowShell_d0.35", 0.5600, "TierB_both_gap"),
    ("profile_ULENS_0826", "ThickHollowShell_d0.35", 0.8800, "Birkhoff_plateau_TierB_excl"),
    ("profile_ULENS_0826", "ThickHollowShell_d0.35", 1.0620, "TierA_cliff_just_outside"),
    ("profile_ULENS_0826", "ThickHollowShell_d0.35", 1.1400, "SUSPICIOUS_free_blend_5sig_shelf"),
    ("profile_ULENS_0826", "ThickHollowShell_d0.35", 1.2400, "SUSPICIOUS_free_blend_5sig_shelf"),

    # --- ULENS-0826: DarkFermiBall_fw1o3 (Tier A >1.213; Tier B fs1: [0.05,0.358],[0.805,1.213]; free: [0.05,0.455],[0.805,1.213]) ---
    ("profile_ULENS_0826", "DarkFermiBall_fw1o3", 0.5100, "TierB_both_gap"),
    ("profile_ULENS_0826", "DarkFermiBall_fw1o3", 0.6500, "TierB_both_gap"),
    ("profile_ULENS_0826", "DarkFermiBall_fw1o3", 0.7700, "TierB_both_gap_near_island"),
    ("profile_ULENS_0826", "DarkFermiBall_fw1o3", 1.2250, "TierA_cliff_just_outside"),
    ("profile_ULENS_0826", "DarkFermiBall_fw1o3", 1.3800, "TierA_outer_wall"),

    # --- ULENS-0826: l1_HollowBosonStar (Tier A >1.204; Tier B fs1: [0.05,0.088],[0.100,0.131],[0.144,0.173],[0.535,0.634],[0.670,1.169]) ---
    ("profile_ULENS_0826", "l1_HollowBosonStar", 0.0920, "TINY_POCKET_[0.088,0.100]"),
    ("profile_ULENS_0826", "l1_HollowBosonStar", 0.1375, "TINY_POCKET_fs1_[0.131,0.144]"),
    ("profile_ULENS_0826", "l1_HollowBosonStar", 0.2850, "TierB_both_gap"),
    ("profile_ULENS_0826", "l1_HollowBosonStar", 0.4200, "TierB_both_gap"),
    ("profile_ULENS_0826", "l1_HollowBosonStar", 0.6520, "TINY_POCKET_caustic_birth_[0.634,0.670]"),
    ("profile_ULENS_0826", "l1_HollowBosonStar", 1.1850, "TierB_outer_between_1.169_1.204"),
    ("profile_ULENS_0826", "l1_HollowBosonStar", 1.2300, "TierA_outer_wall"),

    # --- ULENS-0323 (+ 73.062 d ELL): ALL 4 MODELS across Tier B gaps & Tier A walls ---
    ("profile_ULENS_0323", "ThinHollowShell_d0.05", 0.3050, "0323_Thin_gap_fs1"),
    ("profile_ULENS_0323", "ThinHollowShell_d0.05", 0.4380, "0323_Thin_gap_fs1"),
    ("profile_ULENS_0323", "ThinHollowShell_d0.05", 0.9100, "0323_Thin_gap_free_[0.849,0.980]"),
    ("profile_ULENS_0323", "ThinHollowShell_d0.05", 1.1100, "0323_Thin_TierA_wall"),

    ("profile_ULENS_0323", "ThickHollowShell_d0.35", 0.4800, "0323_Thick_gap_fs1"),
    ("profile_ULENS_0323", "ThickHollowShell_d0.35", 0.8700, "0323_Thick_gap_free_[0.760,1.000]"),
    ("profile_ULENS_0323", "ThickHollowShell_d0.35", 1.1600, "0323_Thick_TierA_wall"),

    ("profile_ULENS_0323", "DarkFermiBall_fw1o3", 0.6100, "0323_DFB_gap_fs1"),
    ("profile_ULENS_0323", "DarkFermiBall_fw1o3", 1.0100, "0323_DFB_gap_both_[0.882,1.131]"),
    ("profile_ULENS_0323", "DarkFermiBall_fw1o3", 1.3250, "0323_DFB_TierA_wall"),

    ("profile_ULENS_0323", "l1_HollowBosonStar", 0.2100, "0323_l1_gap_both_[0.162,0.260]"),
    ("profile_ULENS_0323", "l1_HollowBosonStar", 0.5480, "0323_l1_gap_both_[0.539,0.560]"),
    ("profile_ULENS_0323", "l1_HollowBosonStar", 0.6800, "0323_l1_gap_fs1"),
    ("profile_ULENS_0323", "l1_HollowBosonStar", 0.9450, "0323_l1_TierA_free_wall"),
    ("profile_ULENS_0323", "l1_HollowBosonStar", 1.0500, "0323_l1_TierA_both_wall"),
]

print(f"  Running HARD OFF-GRID ATTACK on {len(probe_list)} points (Differential Evolution + 14 multi-starts + exact 2D polar)...")

def in_any_interval(x, intervals):
    return any(lo - 1e-4 <= x <= hi + 1e-4 for lo, hi in intervals)

attack_results = []
kills_tierA_fs1, kills_tierA_free = [], []
kills_tierB_fs1, kills_tierB_free = [], []
new_global_min_beats = []

for idx_p, (tkey, mname, xi_p, tag) in enumerate(probe_list):
    prof = a2_res[tkey]
    md = prof["models"][mname]
    c_pm1, c_pm2 = float(prof["chi2_pointmass_fs1"]), float(prof["chi2_pointmass_free"])
    p_pm1 = np.array(prof["p_pointmass_fs1"], dtype=float)
    p_pm2 = np.array(prof["p_pointmass_free"], dtype=float)
    c1_min_a2 = float(md["unblended_fs1"]["chi2_min"])
    c2_min_a2 = float(md["free_blend"]["chi2_min"])
    int_b1 = md["unblended_fs1"]["allowed_emp95"]
    int_b2 = md["free_blend"]["allowed_emp95"]
    ta1_95 = f1_summary[tkey][mname]["tierA_fs1"][0]
    ta2_95 = f1_summary[tkey][mname]["tierA_free"][0]

    # Seed with A2's best_params too!
    extra_s = [
        np.array(md["unblended_fs1"]["best_params"], dtype=float),
        np.array(md["free_blend"]["best_params"], dtype=float),
    ]

    if tkey == "profile_ULENS_0826":
        t_d, F_d, sig_d, sN_d, sE_d, ell_d = t8, F8, sig8, sN8, sE8, None
    else:
        t_d, F_d, sig_d, sN_d, sE_d, ell_d = t3, F3, sig3_a2, sN3, sE3, ell_trig_3_a2

    c1_a4, p1_a4, c2_a4, p2_a4, fs2_a4 = a4_global_attack_at_xi(
        mname, xi_p, t_d, F_d, sig_d, sN_d, sE_d, p_pm1, p_pm2, ell_d, extra_seeds=extra_s, use_de=True
    )

    # Evaluate whether A2 formally claimed this xi_p was EXCLUDED under Tier A or Tier B!
    claimed_excl_A1 = (ta1_95 is not None) and (xi_p > ta1_95 + 1e-4)
    claimed_excl_A2 = (ta2_95 is not None) and (xi_p > ta2_95 + 1e-4)
    claimed_excl_B1 = not in_any_interval(xi_p, int_b1)
    claimed_excl_B2 = not in_any_interval(xi_p, int_b2)

    dc_null_1 = c1_a4 - c_pm1
    dc_null_2 = c2_a4 - c_pm2
    dc_prof_1 = c1_a4 - c1_min_a2
    dc_prof_2 = c2_a4 - c2_min_a2

    kill_A1 = claimed_excl_A1 and (dc_null_1 <= emp95 - 0.02)
    kill_A2 = claimed_excl_A2 and (dc_null_2 <= emp95 - 0.02)
    kill_B1 = claimed_excl_B1 and (dc_prof_1 <= emp95 - 0.02)
    kill_B2 = claimed_excl_B2 and (dc_prof_2 <= emp95 - 0.02)

    beat_min1 = (c1_a4 < c1_min_a2 - 0.05)
    beat_min2 = (c2_a4 < c2_min_a2 - 0.05)

    rec = {
        "target": tkey, "model": mname, "xi": xi_p, "tag": tag,
        "chi2_fs1_a4": round(c1_a4, 4), "chi2_free_a4": round(c2_a4, 4), "fs_free_a4": round(fs2_a4, 4),
        "dc_null_fs1": round(dc_null_1, 3), "dc_null_free": round(dc_null_2, 3),
        "dc_prof_fs1": round(dc_prof_1, 3), "dc_prof_free": round(dc_prof_2, 3),
        "claimed_excl_A1": claimed_excl_A1, "claimed_excl_A2": claimed_excl_A2,
        "claimed_excl_B1": claimed_excl_B1, "claimed_excl_B2": claimed_excl_B2,
        "KILL_A1": kill_A1, "KILL_A2": kill_A2, "KILL_B1": kill_B1, "KILL_B2": kill_B2,
        "BEAT_GLOBAL_MIN_FS1": beat_min1, "BEAT_GLOBAL_MIN_FREE": beat_min2,
        "p_fs1_a4": [round(float(v), 5) for v in p1_a4],
        "p_free_a4": [round(float(v), 5) for v in p2_a4],
    }
    attack_results.append(rec)

    flags = []
    if kill_A1:
        kills_tierA_fs1.append(rec); flags.append("KILL_TierA_fs1!")
    if kill_A2:
        kills_tierA_free.append(rec); flags.append("KILL_TierA_free!")
    if kill_B1:
        kills_tierB_fs1.append(rec); flags.append("KILL_TierB_fs1!")
    if kill_B2:
        kills_tierB_free.append(rec); flags.append("KILL_TierB_free!")
    if beat_min1 or beat_min2:
        new_global_min_beats.append(rec); flags.append("NEW_GLOBAL_MIN!")

    flag_str = " ".join(flags) if flags else "HELD"
    print(f"  [{idx_p+1:2d}/{len(probe_list)}] {tkey[-4:]}/{mname[:10]:10s} xi={xi_p:6.4f} ({tag[:26]:26s}) | "
          f"c1={c1_a4:7.2f} (dA={dc_null_1:+6.2f}, dB={dc_prof_1:+6.2f}) | "
          f"c2={c2_a4:7.2f} (dA={dc_null_2:+6.2f}, dB={dc_prof_2:+6.2f}, fs={fs2_a4:.2f}) -> {flag_str}")

print(f"\n  [GATE G6 SUMMARY OVER {len(probe_list)} HARD OFF-GRID PROBES]:")
print(f"    Tier A Null-Anchored Kills: fs=1 -> {len(kills_tierA_fs1)}, free -> {len(kills_tierA_free)}")
print(f"    Tier B Profile-Lik.  Kills: fs=1 -> {len(kills_tierB_fs1)}, free -> {len(kills_tierB_free)}")
print(f"    Global Minima Beaten (>0.05): {len(new_global_min_beats)}")

metrics["front3"] = {
    "n_probes": len(probe_list),
    "n_kills_tierA_fs1": len(kills_tierA_fs1), "n_kills_tierA_free": len(kills_tierA_free),
    "n_kills_tierB_fs1": len(kills_tierB_fs1), "n_kills_tierB_free": len(kills_tierB_free),
    "n_global_min_beaten": len(new_global_min_beats),
    "details": attack_results,
}

# =============================================================================
# FRONT 4 — DEEP FORENSICS ON ULENS-0323 73-DAY ELL MODELING & MC CALIBRATION
# =============================================================================
print("\n" + "=" * 94)
print("[FRONT 4] DEEP FORENSICS ON ULENS-0323 73-DAY ELL MODELING, BIAS & REAL-CADENCE MC")
print("=" * 94)

# 4A. Microlensing wing contamination of A2's far3 = |t - 2948| > 250 d!
p_pm3_fs1 = np.array(a2_res["profile_ULENS_0323"]["p_pointmass_fs1"], dtype=float)
p_pm3_free = np.array(a2_res["profile_ULENS_0323"]["p_pointmass_free"], dtype=float)
u3_pm1 = traj_u(t3, *p_pm3_fs1, sN3, sE3)
A3_pm1 = pspl_A(u3_pm1)
u3_pm2 = traj_u(t3, *p_pm3_free, sN3, sE3)
A3_pm2 = pspl_A(u3_pm2)

far_250 = np.abs(t3 - 2948.0) > 250.0
far_400 = np.abs(t3 - 2948.0) > 400.0
max_A_in_far250 = float(np.max(A3_pm1[far_250]))
max_A_in_far400 = float(np.max(A3_pm1[far_400]))
n_gt1pct_far250 = int(np.sum(A3_pm1[far_250] > 1.01))

# Recompute sig_stoch using: (i) A2's >250d flat baseline, (ii) >400d flat baseline, (iii) full PSPL+ELL residuals!
def solve_stoch_floor(mask, use_A_pspl=False, allow_bl=False):
    if not use_A_pspl:
        X = np.column_stack([np.ones(mask.sum()), np.cos(w1_3_a2[mask]), np.sin(w1_3_a2[mask]),
                             np.cos(w2_3_a2[mask]), np.sin(w2_3_a2[mask])])
        cf, _, _, _ = np.linalg.lstsq(X / Fe3[mask, None], F3[mask] / Fe3[mask], rcond=None)
        res = F3[mask] - X @ cf
        dof = int(mask.sum()) - 5
    else:
        A_m = A3_pm2[mask] if allow_bl else A3_pm1[mask]
        cols = [A_m, A_m * np.cos(w1_3_a2[mask]), A_m * np.sin(w1_3_a2[mask]),
                A_m * np.cos(w2_3_a2[mask]), A_m * np.sin(w2_3_a2[mask])]
        if allow_bl:
            cols = [np.ones(mask.sum())] + cols
        X = np.column_stack(cols)
        cf, _, _, _ = np.linalg.lstsq(X / Fe3[mask, None], F3[mask] / Fe3[mask], rcond=None)
        res = F3[mask] - X @ cf
        dof = int(mask.sum()) - (11 if allow_bl else 10)
    def eq(sf):
        se = np.hypot(Fe3[mask], sf * F3[mask])
        return float(np.sum((res / se)**2)) / max(1, dof) - 1.0
    return float(optimize.brentq(eq, 0.0, 0.15)) if eq(0.0) > 0.0 else 0.0

sf_250_flat = solve_stoch_floor(far_250, False)
sf_400_flat = solve_stoch_floor(far_400, False)
sf_all_pspl_fs1 = solve_stoch_floor(np.ones(len(t3), dtype=bool), True, False)
sf_all_pspl_free = solve_stoch_floor(np.ones(len(t3), dtype=bool), True, True)

print(f"  [4A] Microlensing Wing Contamination of A2's far3 (|t-2948|>250 d, N={far_250.sum()}):")
print(f"       max A_PSPL inside far3(>250d) = {max_A_in_far250:.4f} ({n_gt1pct_far250} epochs with A > 1.01!) vs far(>400d, N={far_400.sum()}): max A = {max_A_in_far400:.4f}")
print(f"       Residual stochastic floor: A2(>250d flat) = {sf_250_flat*100:.3f}% | (>400d flat) = {sf_400_flat*100:.3f}% | (full PSPL+ELL fs=1) = {sf_all_pspl_fs1*100:.3f}% | (full PSPL+ELL free) = {sf_all_pspl_free*100:.3f}%")
print(f"       NOTE: Because A2's far3(>250d) includes 4.5% microlensing wings, sig_stoch was OVER-INFLATED by {(sf_250_flat/sf_400_flat - 1)*100:+.1f}% vs >400d ({(sf_250_flat/sf_all_pspl_free - 1)*100:+.1f}% vs full PSPL+ELL), making chi2_PSPL_free = 51.09 / 73 dof = 0.70 (UNDER-DISPERSED!)")

# 4B. Period Sensitivity (Frozen unblended P_orb=73.062 d vs Joint Free P_orb + Blending) & Source-ELL vs Blend-ELL!
def fit_pspl_ell_variant(mode="src_ell", allow_bl=True, sig_use=sig3_a2):
    """
    mode='src_ell':   F = F_b + F_s * A * [1 + a1 c1 + b1 s1 + a2 c2 + b2 s2]  (A2's model)
    mode='blend_ell': F = F_b * [1 + a1 c1 + b1 s1 + a2 c2 + b2 s2] + F_s * A  (unmagnified blend ELL)
    """
    w = 1.0 / sig_use
    Fw = F3 * w
    def ob(p):
        t0, u0, tE, piN, piE, Porb = p
        if not (2850 < t0 < 3050 and -3.0 < u0 < 3.0 and 20 < tE < 400 and abs(piN) < 1.5 and abs(piE) < 1.5 and 71.0 < Porb < 75.0):
            return 1e12
        u = traj_u(t3, t0, u0, tE, piN, piE, sN3, sE3)
        A = pspl_A(u)
        w1, w2 = 2.0 * math.pi * t3 / Porb, 4.0 * math.pi * t3 / Porb
        c1, s1, c2, s2 = np.cos(w1), np.sin(w1), np.cos(w2), np.sin(w2)
        if mode == "src_ell":
            chi2, _, _ = solve_linear_flux_a4(A, F3, sig_use, allow_blending=allow_bl, ell_trig=(c1, s1, c2, s2))
            return chi2
        else:
            # Blend ELL: F = F_b + b_c1*c1 + b_s1*s1 + b_c2*c2 + b_s2*s2 + F_s*A (requires F_b >= 0, F_s > 0)
            X = np.column_stack([np.ones_like(A), c1, s1, c2, s2, A])
            Xw = X * w[:, None]
            cf, _, _, _ = np.linalg.lstsq(Xw, Fw, rcond=None)
            if cf[0] < 0.0 or cf[5] <= 0.0:
                return 1e11
            return float(np.sum((Fw - Xw @ cf)**2))
    best = None
    for P0 in [72.96, 73.062, 73.20]:
        st = np.append(p_pm3_free if allow_bl else p_pm3_fs1, P0)
        r = optimize.minimize(ob, st, method="Nelder-Mead", options={"maxiter": 2500, "xatol": 1e-5, "fatol": 1e-5})
        if best is None or r.fun < best.fun:
            best = r
    return float(best.fun), best.x

c2_src_fs1, p_src_fs1 = fit_pspl_ell_variant("src_ell", False, sig3_a2)
c2_src_free, p_src_free = fit_pspl_ell_variant("src_ell", True, sig3_a2)
c2_bld_free, p_bld_free = fit_pspl_ell_variant("blend_ell", True, sig3_a2)

# Also compare on RAW photon errors Fe3 (no stochastic floor bias!)
c2_src_free_raw, p_src_free_raw = fit_pspl_ell_variant("src_ell", True, Fe3)
c2_bld_free_raw, p_bld_free_raw = fit_pspl_ell_variant("blend_ell", True, Fe3)

# Extract physical source-alone fractional ELL amplitudes (A1, A2) for A2's PSPL free-blend fit (f_s = 0.273)!
_, _, fs_pm3_chk, cf_pm3_free = solve_linear_flux_a4(A3_pm2, F3, sig3_a2, allow_blending=True, ell_trig=ell_trig_3_a2, return_coeffs=True)
# cf_pm3_free = [F_b, F_s, F_s*a1, F_s*b1, F_s*a2, F_s*b2]
amp1_src_alone = math.hypot(cf_pm3_free[2], cf_pm3_free[3]) / cf_pm3_free[1]
amp2_src_alone = math.hypot(cf_pm3_free[4], cf_pm3_free[5]) / cf_pm3_free[1]
min_mod_src = float(np.min(1.0 + (cf_pm3_free[2]*ell_trig_3_a2[0] + cf_pm3_free[3]*ell_trig_3_a2[1]
                                  + cf_pm3_free[4]*ell_trig_3_a2[2] + cf_pm3_free[5]*ell_trig_3_a2[3]) / cf_pm3_free[1]))

print(f"\n  [4B] Period Sensitivity & Magnified Source-ELL vs Unmagnified Blend-ELL on ULENS-0323:")
print(f"       A2 frozen P_orb=73.0620 d -> PSPL chi2(sig3): fs1={a2_res['profile_ULENS_0323']['chi2_pointmass_fs1']:.4f}, free={a2_res['profile_ULENS_0323']['chi2_pointmass_free']:.4f}")
print(f"       Joint free P_orb (sig3): Src-ELL fs1={c2_src_fs1:.4f} (P={p_src_fs1[5]:.4f}d) | Src-ELL free={c2_src_free:.4f} (P={p_src_free[5]:.4f}d) | Blend-ELL free={c2_bld_free:.4f} (P={p_bld_free[5]:.4f}d)")
print(f"       Joint free P_orb (RAW Fe3): Src-ELL free={c2_src_free_raw:.2f} (P={p_src_free_raw[5]:.4f}d) vs Blend-ELL free={c2_bld_free_raw:.2f} (P={p_bld_free_raw[5]:.4f}d) (Delta={c2_bld_free_raw - c2_src_free_raw:+.2f}!)")
print(f"       CRITICAL PHYSICS CHECK at A2's PSPL free-blend optimum (fs={fs_pm3_chk:.3f}):")
print(f"         Intrinsic SOURCE-ALONE ELL amplitudes: A1_src={amp1_src_alone*100:.2f}%, A2_src={amp2_src_alone*100:.2f}% (peak-to-peak ~ {2*amp2_src_alone*100:.1f}%!!), min(1+ELL)={min_mod_src:.3f}")

# 4C. Audit unconstrained ELL amplitudes at ALL ULENS-0323 best_params + our Front-3 optima!
print(f"\n  [4C] Audit of Unconstrained Linear ELL Amplitudes at ULENS-0323 Optima:")
ell_amp_audit = {}
for mname, md in a2_res["profile_ULENS_0323"]["models"].items():
    bp2 = np.array(md["free_blend"]["best_params"], dtype=float)
    bxi2 = float(md["free_blend"]["best_xi"])
    ev_m, _, _ = build_a4_exact_2d_polar_integrator(mname, max(bxi2, 0.05), rho_star=0.01)
    u_m = traj_u(t3, *bp2, sN3, sE3)
    A_m = ev_m(u_m)
    c_m, _, fs_m, cf_m = solve_linear_flux_a4(A_m, F3, sig3_a2, allow_blending=True, ell_trig=ell_trig_3_a2, return_coeffs=True)
    a1_s = math.hypot(cf_m[2], cf_m[3]) / cf_m[1]
    a2_s = math.hypot(cf_m[4], cf_m[5]) / cf_m[1]
    min_fac = float(np.min(1.0 + (cf_m[2]*ell_trig_3_a2[0] + cf_m[3]*ell_trig_3_a2[1]
                                  + cf_m[4]*ell_trig_3_a2[2] + cf_m[5]*ell_trig_3_a2[3]) / cf_m[1]))
    print(f"       {mname:22s} @ xi={bxi2:.3f}: fs={fs_m:.3f}, A1_src={a1_s*100:5.2f}%, A2_src={a2_s*100:5.2f}%, min(1+ELL)={min_fac:.3f}")
    ell_amp_audit[mname] = {"best_xi": bxi2, "fs": round(fs_m, 4), "A1_src_pct": round(a1_s*100, 2),
                            "A2_src_pct": round(a2_s*100, 2), "min_1_plus_ELL": round(min_fac, 4)}

# Check minimum fs across ALL 373 ULENS-0323 grid points!
min_fs_323 = {}
for mname, md in a2_res["profile_ULENS_0323"]["models"].items():
    fs_arr = np.array(md["free_blend"]["fs_best"], dtype=float)
    min_fs_323[mname] = {"min_fs": float(np.min(fs_arr)), "xi_at_min_fs": float(md["xi_grid"][int(np.argmin(fs_arr))])}
print(f"       Minimum fs across all ULENS-0323 grid points: {min_fs_323}")

# 4D. Independent 30-Seed Real-Timestamp MC Null Calibration DIRECTLY on ULENS-0323 (84 epochs + 73d ELL)!
print(f"\n  [4D] Independent 30-Seed Real-Timestamp MC Null Calibration DIRECTLY on ULENS-0323 (ThickHollowShell_d0.35):")
# Build noiseless true PSPL + 73d ELL light curve on exact 84 timestamps of ULENS-0323
_, _, _, cf_true3_fs1 = solve_linear_flux_a4(A3_pm1, F3, sig3_a2, allow_blending=False, ell_trig=ell_trig_3_a2, return_coeffs=True)
X_true3_fs1 = np.column_stack([A3_pm1, A3_pm1*ell_trig_3_a2[0], A3_pm1*ell_trig_3_a2[1],
                               A3_pm1*ell_trig_3_a2[2], A3_pm1*ell_trig_3_a2[3]])
F_clean_323 = X_true3_fs1 @ cf_true3_fs1

xi_mc3 = np.array([0.05, 0.20, 0.30, 0.38, 0.45, 0.52, 0.60, 0.70, 0.80, 0.90, 1.00, 1.12, 1.25, 1.45])
pm_ev3, pm_pc3_fn, _ = build_a4_exact_2d_polar_integrator("PointMass", 0.1, rho_star=0.01)
pm_pc3 = pm_pc3_fn()
pc3_tables = {}
for xm in xi_mc3:
    _, pcfn, _ = build_a4_exact_2d_polar_integrator("ThickHollowShell_d0.35", float(xm), rho_star=0.01)
    pc3_tables[float(xm)] = pcfn()

rng3 = np.random.default_rng(202612309)
T3_fs1, T3_free = [], []
t0_3ref = float(p_pm3_fs1[0])

def fast_min_323(F_syn, pc, p_st, allow_bl):
    def ob(p):
        if not (t0_3ref - 80 < p[0] < t0_3ref + 80 and -3.0 < p[1] < 3.0 and 20 < p[2] < 400 and abs(p[3]) < 1.5 and abs(p[4]) < 1.5):
            return 1e12
        u = traj_u(t3, *p, sN3, sE3)
        A = np.where(u <= 28.0, pc(u), 1.0 + 1.0 / np.maximum(u, 1.0)**4)
        c2, _, _ = solve_linear_flux_a4(np.maximum(A, 1.0), F_syn, sig3_a2, allow_blending=allow_bl, ell_trig=ell_trig_3_a2)
        return c2
    o = optimize.minimize(ob, p_st, method="Nelder-Mead", options={"maxiter": 220, "xatol": 3e-3, "fatol": 1e-2})
    return float(o.fun), o.x

n_mc3 = 30
for m in range(n_mc3):
    Fsyn = F_clean_323 + rng3.normal(0.0, sig3_a2)
    cp1, pp1 = fast_min_323(Fsyn, pm_pc3, p_pm3_fs1, False)
    cp2, pp2 = fast_min_323(Fsyn, pm_pc3, pp1, True)
    cp2 = min(cp2, cp1)
    min1, min2 = cp1, cp2
    pw1, pw2 = pp1, pp2
    for xm in xi_mc3:
        pc = pc3_tables[float(xm)]
        c1, p1 = fast_min_323(Fsyn, pc, pw1, False)
        c1b, p1b = fast_min_323(Fsyn, pc, pp1, False)
        if c1b < c1:
            c1, p1 = c1b, p1b
        pw1 = p1
        if c1 < min1:
            min1 = c1
        c2, p2 = fast_min_323(Fsyn, pc, p1, True)
        c2b, p2b = fast_min_323(Fsyn, pc, pw2, True)
        if c2b < c2:
            c2, p2 = c2b, p2b
        c2 = min(c2, c1)
        pw2 = p2
        if c2 < min2:
            min2 = c2
    T3_fs1.append(max(0.0, cp1 - min1))
    T3_free.append(max(0.0, cp2 - min2))

T3_1 = np.array(T3_fs1)
T3_2 = np.array(T3_free)
print(f"       ULENS-0323 30-seed Null MC (10-param ELL + blend on exact 84 epochs):")
print(f"         fs=1 : median={np.median(T3_1):.3f}, q95={np.quantile(T3_1, 0.95):.3f}, max={np.max(T3_1):.3f}, P(T>6.93)={np.mean(T3_1>6.929)*100:.1f}%")
print(f"         free : median={np.median(T3_2):.3f}, q95={np.quantile(T3_2, 0.95):.3f}, max={np.max(T3_2):.3f}, P(T>6.93)={np.mean(T3_2>6.929)*100:.1f}%")
print(f"         Observed ULENS-0323 T_obs (PSPL - min_xi): fs=1 = 8.47..9.70, free = 5.84..8.80!")

metrics["front4"] = {
    "wing_contamination": {
        "max_A_far250": round(max_A_in_far250, 5), "n_gt1pct_far250": n_gt1pct_far250,
        "max_A_far400": round(max_A_in_far400, 5),
        "sig_stoch_a2_far250_pct": round(sf_250_flat * 100, 4),
        "sig_stoch_far400_pct": round(sf_400_flat * 100, 4),
        "sig_stoch_full_pspl_fs1_pct": round(sf_all_pspl_fs1 * 100, 4),
        "sig_stoch_full_pspl_free_pct": round(sf_all_pspl_free * 100, 4),
    },
    "period_and_ell_location": {
        "sig3_src_ell_fs1": {"chi2": round(c2_src_fs1, 4), "P_orb": round(float(p_src_fs1[5]), 4)},
        "sig3_src_ell_free": {"chi2": round(c2_src_free, 4), "P_orb": round(float(p_src_free[5]), 4)},
        "sig3_blend_ell_free": {"chi2": round(c2_bld_free, 4), "P_orb": round(float(p_bld_free[5]), 4)},
        "raw_Fe3_src_ell_free": {"chi2": round(c2_src_free_raw, 2), "P_orb": round(float(p_src_free_raw[5]), 4)},
        "raw_Fe3_blend_ell_free": {"chi2": round(c2_bld_free_raw, 2), "P_orb": round(float(p_bld_free_raw[5]), 4)},
        "pspl_free_src_alone_A1_pct": round(amp1_src_alone * 100, 2),
        "pspl_free_src_alone_A2_pct": round(amp2_src_alone * 100, 2),
        "pspl_free_min_1_plus_ELL": round(min_mod_src, 4),
    },
    "ell_amp_audit": ell_amp_audit,
    "min_fs_grid_0323": min_fs_323,
    "mc_calibration_0323_30seeds": {
        "T_fs1_median": round(float(np.median(T3_1)), 3),
        "T_fs1_q95": round(float(np.quantile(T3_1, 0.95)), 3),
        "T_fs1_max": round(float(np.max(T3_1)), 3),
        "P_fs1_gt_6p93": round(float(np.mean(T3_1 > 6.929)), 4),
        "T_free_median": round(float(np.median(T3_2)), 3),
        "T_free_q95": round(float(np.quantile(T3_2, 0.95)), 3),
        "T_free_max": round(float(np.max(T3_2)), 3),
        "P_free_gt_6p93": round(float(np.mean(T3_2 > 6.929)), 4),
    },
}

out_json = SEAT4_DIR / "phase2b_a2_attack_metrics.json"
with open(out_json, "w", encoding="utf-8") as f:
    json.dump(metrics, f, indent=2)
print(f"\nSaved complete Phase 2B adversarial audit metrics to {out_json} (wall time: {time.time() - t_start_global:.1f}s)")
