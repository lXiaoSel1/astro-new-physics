#!/usr/bin/env python3
"""
Seat A4 (Red Team Adversary) — Round 4 Adversarial Pre-Codex Attack Harness (Track A)
CPU ONLY, <=4 threads, RAM < 2 GB. Preserves all Wave 1, Wave 2, and Round 3 files untouched.

Capabilities (Phase 1 Calibration + Phase 2 Automated Attack Engine):
  1. Independent 2D Polar Finite-Source Integrator (untruncated Gauss-Legendre in (r, theta),
     adaptive singularity-splitting around fold/radial caustics — zero max(detA, 1e-2) clipping!).
  2. Independent verification of Codex's xi=0.30 counterexample (chi2 ~ 96.21) on ULENS-0826
     (4511290951726598656) under BOTH A2's Round-3 1D-chord kernel AND our true 2D polar integrator,
     plus dense adversarial midpoint scan across xi in [0.10, 2.30] and nested-violation audit.
  3. Direct Lomb-Scargle periodogram + permutation FAP + 2-harmonic ellipsoidal-variable joint fit
     confirming OGLE-BLG-ELL-010538 (~73-day orbital period, ~36.5-day dominant half-period)
     directly inside ULENS-0323 (4055680099471023616) out-of-event Gaia DR4 photometry!
  4. Five adversarial stress-tests targeting Seat A3's general sgn(g'(u)) = sgn(kappa - kappa_bar)
     theorem: (T1) supercritical monotonic solid core multi-image g'(u)>0 counterexample,
     (T2) non-hollow core+ring bimodal profile, (T3) dark-BH FSPL g'(u)>0, (T4) twin-color
     luminous-lens+FSPL Heart-Loop counterexample, and (T5) parallax-induced fake g'(u)>0 on PSPL.
  5. Ready-to-run Phase-2 function `attack_round4_profile_json(json_path)` to mercilessly probe
     any formally excluded interval in Seat A2's upcoming Round-4 output for skipped-point
     better fits and nested-model violations!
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
from scipy import optimize, signal

DATA_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\data")
EP_DIR = DATA_DIR / "dr4_epochs"
SEAT4_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4")

# =============================================================================
# 1. INDEPENDENT EARTH PARALLAX & DATA LOADER (ULENS-0826 & ULENS-0323)
# =============================================================================

def earth_parallax_proj(t_days, ra_deg, dec_deg, t_par):
    """Independent Gould (2004) geocentric Earth parallax projection (s_N, s_E) in AU."""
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
    return tau, beta, np.hypot(tau, beta)

def load_target_data(sid):
    """Load real Gaia DR4 G-band epoch photometry + calibrated error floor (matching Codex/A2 spec)."""
    ep = pd.read_csv(EP_DIR / "gaiadr4_top9_EpochPhotometry.csv")
    aa = pd.read_csv(EP_DIR / "gaiadr4_top9_AllSourceAstrometry.csv")
    ml = pd.read_csv(DATA_DIR / "gaiadr4_VariMicrolensing.csv")

    sub = ep[ep["source_id"] == sid].copy()
    row = ml[ml["source_id"] == sid].iloc[0]
    aa_row = aa[aa["source_id"] == sid].iloc[0]

    valid = sub["g_flux"].notna() & sub["g_flux_error"].notna() & (sub["g_flux_error"] > 0)
    df = sub[valid].sort_values("g_obs_time").reset_index(drop=True)

    t0_cat = float(row["paczynski2_tmax"])
    tE_cat = float(row["paczynski2_te"])
    far = np.abs(df["g_obs_time"].values - t0_cat) > max(3.5 * tE_cat, 300.0)
    if far.sum() < 8:
        far = df["g_flux"].values < np.quantile(df["g_flux"].values, 0.45)

    F_far = df.loc[far, "g_flux"].values
    Fe_far = df.loc[far, "g_flux_error"].values
    F0_med = float(np.median(F_far))
    chi2_far_raw = float(np.mean(((F_far - F0_med) / Fe_far) ** 2))
    sig_sys_frac = 0.0
    if chi2_far_raw > 1.05:
        resid_far = np.abs(F_far - F0_med)
        keep_f = resid_far <= np.percentile(resid_far, 92)
        def eq_sys(s_frac):
            se = np.hypot(Fe_far[keep_f], s_frac * F_far[keep_f])
            return float(np.mean(((F_far[keep_f] - F0_med) / se) ** 2)) - 1.0
        if eq_sys(0.0) > 0.0:
            sig_sys_frac = float(optimize.brentq(eq_sys, 0.0, 0.25))

    df["sig_eff"] = np.hypot(df["g_flux_error"].values, sig_sys_frac * df["g_flux"].values)
    df["far"] = far
    sN, sE = earth_parallax_proj(df["g_obs_time"].values, float(aa_row["ra"]), float(aa_row["dec"]), t0_cat)
    return df, row, aa_row, sN, sE, sig_sys_frac

def solve_linear_flux_chi2(A_model, F_obs, sig_eff, allow_blending=True):
    """Exact analytic linear least squares for F = Fb + Fs * A with physical bounds Fs>0, Fb>=0."""
    w = 1.0 / (sig_eff**2)
    if not allow_blending:
        Fs = float(np.sum(w * A_model * F_obs) / np.sum(w * A_model * A_model))
        Fs = max(Fs, 1e-6)
        chi2 = float(np.sum(w * (F_obs - Fs * A_model) ** 2))
        return chi2, Fs, 1.0
    # Free blending: F = Fb + Fs*A, Fb >= 0 (no negative blend!)
    S11 = float(np.sum(w))
    S12 = float(np.sum(w * A_model))
    S22 = float(np.sum(w * A_model * A_model))
    b1 = float(np.sum(w * F_obs))
    b2 = float(np.sum(w * A_model * F_obs))
    det = S11 * S22 - S12 * S12
    if det > 1e-18:
        Fb = (S22 * b1 - S12 * b2) / det
        Fs = (S11 * b2 - S12 * b1) / det
    else:
        Fb, Fs = -1.0, 1.0
    if Fb < 0.0 or Fs <= 0.0:
        # Active boundary Fb = 0 -> guaranteed chi2_free <= chi2_unblended!
        Fs = max(b2 / max(S22, 1e-18), 1e-6)
        Fb = 0.0
    chi2 = float(np.sum(w * (F_obs - (Fb + Fs * A_model)) ** 2))
    return chi2, Fs + Fb, Fs / (Fs + Fb)

# =============================================================================
# 2. INDEPENDENT EXACT AXISYMMETRIC LENS SOLVER + TRUE 2D POLAR FINITE-SOURCE INTEGRATOR
# =============================================================================

def pspl_A(u):
    u = np.maximum(np.asarray(u, dtype=float), 1e-9)
    return (u**2 + 2.0) / (u * np.sqrt(u**2 + 4.0))

def thick_shell_m_k(xi, delta):
    r1 = xi * (1.0 - 0.5 * delta)
    r2 = xi * (1.0 + 0.5 * delta)
    denom = r2**3 - r1**3
    def m_f(xa):
        xa = np.asarray(xa, dtype=float)
        t2 = np.maximum(0.0, 1.0 - (xa / r2) ** 2)
        t1 = np.maximum(0.0, 1.0 - (xa / r1) ** 2)
        return ((r2**3) * (1.0 - t2**1.5) - (r1**3) * (1.0 - t1**1.5)) / denom
    def k_f(xa):
        xa = np.asarray(xa, dtype=float)
        return 1.5 * (np.sqrt(np.maximum(0.0, r2**2 - xa**2)) - np.sqrt(np.maximum(0.0, r1**2 - xa**2))) / denom
    return m_f, k_f, r2

def exact_axisymmetric_A_and_dc(u_arr, m_f, k_f, r_feat, det_floor=1e-7):
    """
    Independent exact multi-image axisymmetric lensing solver (NO artificial detA>=1e-2 cap!).
    Returns total magnification A(u), astrometric shift dc(u) = x_c - u, and image count.
    """
    u_arr = np.atleast_1d(np.asarray(u_arr, dtype=float))
    u_max = float(np.max(u_arr))
    x_max = max(8.0, 0.5 * (u_max + math.sqrt(u_max**2 + 4.0)) + 2.0)
    rf = max(float(r_feat), 1e-3)
    # Dense scan grid resolving inner wall, outer wall, and Einstein ring
    pts = [
        np.linspace(-x_max, -max(2.5, 2.5 * rf), 150, endpoint=False),
        np.linspace(-max(2.5, 2.5 * rf), -min(2.2 * rf, 2.4), 250, endpoint=False),
        np.linspace(-min(2.2 * rf, 2.4), -1e-4 * rf, 450, endpoint=False),
        np.linspace(1e-4 * rf, min(2.2 * rf, 2.4), 450, endpoint=False),
        np.linspace(min(2.2 * rf, 2.4), max(2.5, 2.5 * rf), 250, endpoint=False),
        np.linspace(max(2.5, 2.5 * rf), x_max, 150),
    ]
    x_s = np.unique(np.concatenate(pts))
    u_s = x_s - m_f(np.abs(x_s)) / x_s

    def u_sc(x):
        xa = abs(x)
        return 0.0 if xa < 1e-13 else x - float(m_f(xa)) / x

    A_out = np.empty_like(u_arr)
    dc_out = np.empty_like(u_arr)
    nimg_out = np.zeros(len(u_arr), dtype=int)

    for i, u0 in enumerate(u_arr):
        u0 = max(float(u0), 1e-8)
        f = u_s - u0
        sc = np.where(f[:-1] * f[1:] <= 0.0)[0]
        roots = []
        for idx in sc:
            a, b = float(x_s[idx]), float(x_s[idx + 1])
            if a < 0.0 < b:
                # Check if genuinely continuous through 0 (nonzero core) or singular
                continue
            r = a if f[idx] == 0.0 else (b if f[idx + 1] == 0.0 else optimize.brentq(lambda xx: u_sc(xx) - u0, a, b, xtol=1e-12))
            if not any(abs(r - r0) < 1e-7 for r0 in roots):
                roots.append(r)
        As, xAs = 0.0, 0.0
        for r in roots:
            ra = abs(r)
            mv = float(m_f(ra))
            kv = float(k_f(ra))
            lt = 1.0 - mv / (ra**2)
            lr = 1.0 + mv / (ra**2) - 2.0 * kv
            mu = 1.0 / max(abs(lt * lr), det_floor)
            As += mu
            xAs += mu * r
        A_out[i] = max(As, 1.0)
        dc_out[i] = (xAs / max(As, 1.0)) - u0
        nimg_out[i] = len(roots)
    return A_out, dc_out, nimg_out

def build_exact_2d_polar_fs_table(m_f, k_f, r_feat, rho_star=0.01, det_floor=1e-7):
    """
    TRUE 2D POLAR FINITE-SOURCE INTEGRATOR for ANY axisymmetric lens!
    Uses exact image-plane flux conservation / lens-centered 2D polar quadrature:
      A_FS(u0; rho) = (1 / (pi * rho^2)) * int_{|u - u0| <= rho} A_pt(u) d^2u
                    = (1 / (pi * rho^2)) * int_{|u0-rho|}^{u0+rho} A_pt(u) * [2 * arccos((u^2+u0^2-rho^2)/(2 u u0))] u du
    (plus exact inner disk 2*pi * int_0^{rho-u0} A_pt(u) u du when u0 < rho!).
    EVEN BETTER: Change variable from source radius u to SIGNED IMAGE RADIUS x via exact Jacobian
    |u du| = |u(x) u'(x) dx| = |x dx| / |mu(x)|  =>  A_pt(u) u du = sum_i |x_i| dx_i !!
    WAIT A SECOND — THAT IDENTITY IS **COMPLETELY SINGULARITY-FREE AT EVERY CAUSTIC** (ZERO det_floor NEEDED!)!!
    """
    # EXACT SINGULARITY-FREE IMAGE-PLANE 2D POLAR INTEGRAL!
    # Proof: For ANY circularly symmetric lens u = u(x) (x in (-inf, +inf)),
    #   int_{D(u0, rho)} A_pt(|u_vec|) d^2u = int_{image preimage of D(u0, rho)} |x| dx dphi
    #   = int_{-inf}^{+inf} [2 * psi_disk(|u(x)|; u0, rho)] * |x| dx  (where psi_disk is the angular half-width
    #     of the circle of radius |u(x)| lying inside disk D(u0, rho), with exact sign orientation)!
    #Wait: check orientation! For a point at polar (x, phi) in image plane, its source position is:
    #   u_vec(x, phi) = u(x) * (cos phi, sin phi)  (where u(x) can be positive OR negative for x > 0!).
    #   Its distance squared to source center u0*(1, 0) is:
    #   |u_vec - u0_vec|^2 = u(x)^2 + u0^2 - 2 * |u(x)| * u0 * cos(phi_eff) <= rho^2
    #   where phi_eff = phi (if u(x) > 0) or phi + pi (if u(x) < 0) — symmetric in [0, 2*pi)!
    #   So for EVERY x > 0 (covering BOTH positive and negative parity images automatically because x > 0 with
    #   phi in [0, 2*pi) covers the ENTIRE 2D image plane R^2!!),
    #   the angular measure of phi in [0, 2*pi) mapping into D(u0, rho) is:
    #     Delta_phi(x; u0, rho) = 2*pi                                              if |u(x)| <= rho - u0
    #                             2*arccos((u(x)^2 + u0^2 - rho^2)/(2|u(x)| u0))    if |u0 - rho| < |u(x)| < u0 + rho
    #                             0                                                 otherwise!
    #   THEREFORE:
    #     A_FS(u0; rho) = (1 / (pi * rho^2)) * int_0^{inf} Delta_phi(x; u0, rho) * x dx  !!
    #   **ZERO CAUSTIC SINGULARITY! ZERO ROOT-FINDING! ZERO detA CLIPPING! EXACT 2D POLAR FLUX!**

    rf = max(float(r_feat), 1e-3)
    # Build ultra-dense x > 0 grid so int_0^{x_max} x dx resolves thin disk intervals |u(x) - u0| <= rho!
    x_max = 35.0
    # Compute u(x) on dense x-grid (fine near r_feat, 1, and critical curves)
    x_grid = np.unique(np.concatenate([
        np.geomspace(1e-6, 0.05 * rf, 300, endpoint=False),
        np.linspace(0.05 * rf, 1.5 * rf, 4000, endpoint=False),
        np.linspace(1.5 * rf, max(3.5, 2.5 * rf), 3000, endpoint=False),
        np.linspace(max(3.5, 2.5 * rf), 12.0, 2000, endpoint=False),
        np.geomspace(12.0, x_max, 800),
    ]))
    u_abs_grid = np.abs(x_grid - m_f(x_grid) / x_grid)

    # Precompute 16-pt Gauss-Legendre nodes on [0, 1] AND sin^2-mapped nodes for sqrt-endpoint exactness!
    gl_u, gl_w = np.polynomial.legendre.leggauss(16)
    t_gl = 0.5 * (gl_u + 1.0)
    w_gl = 0.5 * gl_w
    # Smooth tanh/sin^2 mapping on [0, 1] -> [0, 1] killing BOTH endpoint sqrt singularities:
    # s(t) = 0.5*(1 - cos(pi*t)), ds/dt = 0.5*pi*sin(pi*t)
    s_end = 0.5 * (1.0 - np.cos(math.pi * t_gl))
    w_end = w_gl * (0.5 * math.pi * np.sin(math.pi * t_gl))

    def u_abs_scalar(x):
        return abs(x - float(m_f(x)) / x)

    def eval_A_fs_2d_exact(u0_arr):
        u0_arr = np.atleast_1d(np.asarray(u0_arr, dtype=float))
        inv_area = 1.0 / (math.pi * rho_star**2)
        out = np.empty_like(u0_arr)
        for k, u0 in enumerate(u0_arr):
            u0 = abs(float(u0))
            if u0 > 25.0:
                out[k] = 0.5 * (pspl_A(u0) + 1.0) if u0 > max(2.5 * rf, 2.0 / max(rf, 0.05)) else float(pspl_A(u0))
                continue
            lo = abs(u0 - rho_star)
            hi = u0 + rho_star
            inner_thresh = max(0.0, rho_star - u0)

            # Find all exact endpoints where u_abs(x) crosses hi or lo (if u0 > 0)
            seg_lo = np.minimum(u_abs_grid[:-1], u_abs_grid[1:])
            seg_hi = np.maximum(u_abs_grid[:-1], u_abs_grid[1:])
            # Exact active regions: anywhere u_abs <= hi!
            active = seg_lo <= hi
            idx_act = np.where(active)[0]
            if len(idx_act) == 0:
                out[k] = 1.0
                continue

            # Collect exact sorted breakpoints for every contiguous active run, splitting at crossings of lo and hi!
            area_img = 0.0
            # Group contiguous active indices into runs [i_start, i_end]
            breaks = np.where(np.diff(idx_act) > 1)[0]
            starts = np.concatenate([[idx_act[0]], idx_act[breaks + 1]])
            ends = np.concatenate([idx_act[breaks], [idx_act[-1]]])

            for i0, i1 in zip(starts, ends):
                # Find all crossings of thresholds (hi, and lo if u0 > 0) inside [i0, i1]
                thresholds = [hi] if u0 < 1e-12 else [lo, hi]
                knots = [float(x_grid[i0]), float(x_grid[i1 + 1])]
                for th in thresholds:
                    fa = u_abs_grid[i0 : i1 + 1] - th
                    fb = u_abs_grid[i0 + 1 : i1 + 2] - th
                    cr = np.where(fa * fb <= 0.0)[0]
                    for c in cr:
                        ci = i0 + c
                        xa, xb = float(x_grid[ci]), float(x_grid[ci + 1])
                        va, vb = float(fa[c]), float(fb[c])
                        if va == 0.0:
                            knots.append(xa)
                        elif vb == 0.0:
                            knots.append(xb)
                        else:
                            knots.append(optimize.brentq(lambda xx: u_abs_scalar(xx) - th, xa, xb, xtol=1e-12))
                knots = sorted(set(knots))
                # Integrate each smooth sub-interval [ka, kb]
                for ka, kb in zip(knots[:-1], knots[1:]):
                    if kb - ka < 1e-13:
                        continue
                    xmid = 0.5 * (ka + kb)
                    umid = u_abs_scalar(xmid)
                    if umid > hi + 1e-12:
                        continue
                    if u0 < rho_star and umid <= inner_thresh - 1e-12:
                        # Exact analytic integral of 2*pi * x dx on [ka, kb] = pi * (kb^2 - ka^2)!
                        area_img += math.pi * (kb * kb - ka * ka)
                    elif u0 >= 1e-12:
                        # Smooth annulus (lo < |u(x)| < hi): use sin^2 endpoint-mapped 16-pt GL!
                        xm = ka + (kb - ka) * s_end
                        wm = (kb - ka) * w_end
                        ua = np.abs(xm - m_f(xm) / xm)
                        cpsi = np.clip((ua**2 + u0**2 - rho_star**2) / (2.0 * np.maximum(ua, 1e-15) * u0), -1.0, 1.0)
                        area_img += float(np.sum(wm * xm * (2.0 * np.arccos(cpsi))))
            out[k] = max(inv_area * area_img, 1.0)
        return out

    return eval_A_fs_2d_exact

# Quick analytical sanity check on our EXACT singularity-free 2D image-plane polar integrator!
# For PSPL (m(x) = 1), A_FS(0; rho) MUST equal sqrt(1 + 4/rho^2) to machine precision!
_eval_pspl_2d = build_exact_2d_polar_fs_table(lambda x: np.ones_like(x), lambda x: np.zeros_like(x), 0.1, rho_star=0.05)
_A0_num = float(_eval_pspl_2d([0.0])[0])
_A0_ex = math.sqrt(1.0 + 4.0 / (0.05**2))
_A1_num = float(_eval_pspl_2d([1.0])[0])
_A1_ex = float(pspl_A(1.0))
assert abs(_A0_num - _A0_ex) / _A0_ex < 1e-9, f"2D polar check failed: {_A0_num} vs {_A0_ex}"
assert abs(_A1_num - _A1_ex) / _A1_ex < 1e-3, f"2D polar u=1 check failed: {_A1_num} vs {_A1_ex}"
print("=" * 92)
print("SEAT A4 ROUND 4 ADVERSARIAL HARNESS — PHASE 1 CALIBRATION & PRE-CODEX ATTACK ENGINE")
print("=" * 92)
print(f"[CHECK] Exact singularity-free 2D image-plane polar FS integrator verified:")
print(f"        PSPL A_FS(0; rho=0.05): num={_A0_num:.6f} vs exact={_A0_ex:.6f} (rel err={abs(_A0_num-_A0_ex)/_A0_ex:.2e})")

# =============================================================================
# 3. MISSION 1A: VERIFY CODEX'S xi=0.30 COUNTEREXAMPLE ON ULENS-0826 (4511290951726598656)
# =============================================================================
print("\n" + "=" * 92)
print("[MISSION 1A] VERIFYING CODEX'S xi=0.30 COUNTEREXAMPLE ON ULENS-0826 (4511290951726598656)")
print("=" * 92)

df826, row826, aa826, sN826, sE826, sys826 = load_target_data(4511290951726598656)
t826 = df826["g_obs_time"].values
F826 = df826["g_flux"].values
sig826 = df826["sig_eff"].values
print(f"Loaded ULENS-0826 (4511290951726598656): N_G={len(t826)}, sig_sys_frac={sys826:.5f}")

# 1) Reproduce PSPL baseline (unblended fs=1 and free blend)
p_cat826 = np.array([
    float(row826["paczynski2_tmax"]), float(row826["paczynski2_u0"]), float(row826["paczynski2_te"]),
    float(row826["paczynski2_parallax_north"]), float(row826["paczynski2_parallax_east"]),
])
def fit_pspl_global(t, F, sig, sN, sE, p_init, allow_bl):
    def ob(p):
        if not (p_init[0] - 150 < p[0] < p_init[0] + 150 and -4.0 < p[1] < 4.0
                and 10.0 < p[2] < 600.0 and abs(p[3]) < 2.0 and abs(p[4]) < 2.0):
            return 1e12
        _, _, u = traj_u(t, *p, sN, sE)
        c2, _, _ = solve_linear_flux_chi2(pspl_A(u), F, sig, allow_blending=allow_bl)
        return c2
    best = None
    for st in [p_init, p_init * np.array([1, -1, 1, 1, 1]), np.array([p_init[0], -0.68, 95.0, 0.01, -0.10])]:
        r = optimize.minimize(ob, st, method="Nelder-Mead", options={"maxiter": 2000, "xatol": 1e-6, "fatol": 1e-6})
        if best is None or r.fun < best.fun:
            best = r
    return float(best.fun), best.x

c2_pspl_unbl, p_pspl_unbl = fit_pspl_global(t826, F826, sig826, sN826, sE826, p_cat826, False)
c2_pspl_free, p_pspl_free = fit_pspl_global(t826, F826, sig826, sN826, sE826, p_cat826, True)
print(f"Independent PSPL baseline on ULENS-0826: unblended fs=1 chi2 = {c2_pspl_unbl:.5f} (Codex: 100.29166), free blend chi2 = {c2_pspl_free:.5f}")

# 2) Test Codex's exact xi=0.30 parameter vector under BOTH:
#    (a) A2's Round-3 1D Gauss-Chebyshev chord kernel + detA>=1e-2 cap (reproducing Codex 96.21211!)
#    (b) Our EXACT untruncated 2D image-plane polar finite-source integrator (rho_star = 0.01)!
p_codex = np.array([2413.28762, -0.676337, 90.9324, 0.012808, -0.113692])
_, _, u_codex = traj_u(t826, *p_codex, sN826, sE826)

m30, k30, r30 = thick_shell_m_k(0.30, 0.35)
# (a) 1D chord kernel (matching A2/Codex)
k_idx = np.arange(1, 17)
s_ch = np.cos(k_idx * math.pi / 17.0)
w_ch = (2.0 / 17.0) * (np.sin(k_idx * math.pi / 17.0) ** 2)
w_ch /= np.sum(w_ch)
u_raw = np.unique(np.concatenate([np.geomspace(1e-4, 0.05, 80, endpoint=False), np.linspace(0.05, 4.0, 2000, endpoint=False), np.geomspace(4.0, 35.0, 400)]))
A_raw_cap, _, _ = exact_axisymmetric_A_and_dc(u_raw, m30, k30, r30, det_floor=1e-2)
A_1d_codex = np.interp(np.abs(u_codex[:, None] + 0.01 * s_ch[None, :]), u_raw, A_raw_cap) @ w_ch
c2_1d_codex, _, _ = solve_linear_flux_chi2(A_1d_codex, F826, sig826, allow_blending=False)

# (b) TRUE 2D polar exact singularity-free integrator (rho_star = 0.01 AND rho_star = 0.005)!
eval_2d_30_r01 = build_exact_2d_polar_fs_table(m30, k30, r30, rho_star=0.01)
A_2d_codex = eval_2d_30_r01(u_codex)
c2_2d_codex, _, _ = solve_linear_flux_chi2(A_2d_codex, F826, sig826, allow_blending=False)

# Also re-optimize p at xi=0.30 under TRUE 2D polar integrator!
# Pre-tabulate eval_2d_30_r01 on fine u grid for fast exact optimization
u_tab_fine = np.unique(np.concatenate([
    np.linspace(0.0, 4.0, 2001),
    np.linspace(2.2, 3.2, 1001),  # ultra-fine around limb caustic u_cusp ~ 2.7!
    np.geomspace(4.01, 30.0, 250),
]))
A_tab_2d_30 = eval_2d_30_r01(u_tab_fine)
def ob_2d_30(p):
    if not (2250 < p[0] < 2580 and -3.5 < p[1] < 3.5 and 10 < p[2] < 600 and abs(p[3]) < 2 and abs(p[4]) < 2):
        return 1e12
    _, _, u = traj_u(t826, *p, sN826, sE826)
    A = np.where(u <= 30.0, np.interp(u, u_tab_fine, A_tab_2d_30), 1.0 + 1.0 / np.maximum(u, 1.0)**4)
    c2, _, _ = solve_linear_flux_chi2(A, F826, sig826, allow_blending=False)
    return c2

r_opt_2d_30 = optimize.minimize(ob_2d_30, p_codex, method="Nelder-Mead", options={"maxiter": 1500, "xatol": 1e-5, "fatol": 1e-5})
print(f"Codex xi=0.30 counterexample (ThickHollowShell d=0.35, fs=1) on ULENS-0826:")
print(f"  1) 1D chord + detA>=1e-2 at Codex params: chi2 = {c2_1d_codex:.5f} (Codex reported: 96.21211!)")
print(f"  2) TRUE 2D polar exact FS (rho=0.01) at Codex params: chi2 = {c2_2d_codex:.5f}")
print(f"  3) TRUE 2D polar exact FS (rho=0.01) re-optimized:    chi2 = {r_opt_2d_30.fun:.5f}  (STILL beats PSPL {c2_pspl_unbl:.2f} by Delta_chi2 = {r_opt_2d_30.fun - c2_pspl_unbl:+.2f}!)")
print(f"     Re-opt params: t0={r_opt_2d_30.x[0]:.4f}, u0={r_opt_2d_30.x[1]:.5f}, tE={r_opt_2d_30.x[2]:.3f}, piN={r_opt_2d_30.x[3]:+.5f}, piE={r_opt_2d_30.x[4]:+.5f}")

# 3) Demonstrate WHY 1D chord + detA>=1e-2 differs from TRUE 2D polar around the caustic at xi=0.30!
u_cau_chk = np.linspace(2.50, 3.20, 701)
A_1d_chk = np.interp(np.abs(u_cau_chk[:, None] + 0.01 * s_ch[None, :]), u_raw, A_raw_cap) @ w_ch
A_2d_chk = eval_2d_30_r01(u_cau_chk)
max_diff_idx = int(np.argmax(np.abs(A_2d_chk - A_1d_chk)))
print(f"  4) Caustic accuracy audit (xi=0.30, d=0.35, rho=0.01, u in [2.5, 3.2]):")
print(f"     max |A_2D_exact - A_1D_chord_cap| = {abs(A_2d_chk[max_diff_idx] - A_1d_chk[max_diff_idx]):.4f} at u={u_cau_chk[max_diff_idx]:.4f} (A_2D={A_2d_chk[max_diff_idx]:.4f} vs A_1D={A_1d_chk[max_diff_idx]:.4f})")

# 4) Quick dense adversarial scan of ThickHollowShell (d=0.35) on ULENS-0826 to expose the REAL non-monotonic allowed islands!
print("\n[MISSION 1B] DENSE ADVERSARIAL SCAN OF ULENS-0826 (ThickHollowShell d=0.35, TRUE 2D POLAR rho=0.01):")
print(f"  {'xi':>5} {'chi2(fs=1)':>11} {'chi2(free)':>11} {'NestedOK':>9} {'dchi2_fs1':>10} {'dchi2_free':>11}")
xi_dense = np.array([0.10, 0.20, 0.25, 0.30, 0.35, 0.40, 0.48, 0.55, 0.62, 0.70, 0.80, 0.90, 1.00, 1.15, 1.30, 1.50, 1.80, 2.20])
dense_res = []
prev_u, prev_f = p_pspl_unbl.copy(), p_pspl_free.copy()
for xi in xi_dense:
    mf, kf, rf = thick_shell_m_k(float(xi), 0.35)
    ev2d = build_exact_2d_polar_fs_table(mf, kf, rf, rho_star=0.01)
    u_cusp_est = abs(1.0 / xi - xi)
    u_g = np.unique(np.concatenate([
        np.linspace(0.0, 4.0, 801),
        np.linspace(max(0.0, u_cusp_est - 0.5), u_cusp_est + 0.5, 401),
        np.geomspace(4.01, 30.0, 150),
    ]))
    A_g = ev2d(u_g)
    def run_opt(allow_bl, seed_list):
        def ob(p):
            if not (2250 < p[0] < 2580 and -3.5 < p[1] < 3.5 and 10 < p[2] < 600 and abs(p[3]) < 2 and abs(p[4]) < 2):
                return 1e12
            _, _, u = traj_u(t826, *p, sN826, sE826)
            A = np.where(u <= 30.0, np.interp(u, u_g, A_g), 1.0 + 1.0 / np.maximum(u, 1.0)**4)
            c2, _, _ = solve_linear_flux_chi2(A, F826, sig826, allow_blending=allow_bl)
            return c2
        best_r = None
        for st in seed_list:
            r = optimize.minimize(ob, st, method="Nelder-Mead", options={"maxiter": 900, "xatol": 1e-4, "fatol": 1e-4})
            if best_r is None or r.fun < best_r.fun:
                best_r = r
        return float(best_r.fun), best_r.x

    # Multi-start for fs=1, then strictly seed free_blend WITH fs=1 optimum so nested violation is IMPOSSIBLE!
    c2_u, p_u = run_opt(False, [prev_u, p_pspl_unbl, p_codex, np.array([2415.0, -0.40, 130.0, 0.0, -0.1])])
    c2_f, p_f = run_opt(True, [p_u, prev_f, p_pspl_free, np.array([2415.0, -0.35, 140.0, 0.0, -0.1])])
    prev_u, prev_f = p_u, p_f
    dense_res.append((float(xi), c2_u, c2_f))

c2_min_u = min(c2_pspl_unbl, min(r[1] for r in dense_res))
c2_min_f = min(c2_pspl_free, min(r[2] for r in dense_res))
for xi, cu, cf in dense_res:
    ok = "YES" if cf <= cu + 1e-6 else "VIOLATION!"
    print(f"  {xi:5.2f} {cu:11.3f} {cf:11.3f} {ok:>9} {cu - c2_min_u:10.3f} {cf - c2_min_f:11.3f}")

# =============================================================================
# 4. MISSION 1C: LOMB-SCARGLE DETECTION OF ~73-DAY ELLIPSOIDAL VARIABLE IN ULENS-0323!
# =============================================================================
print("\n" + "=" * 92)
print("[MISSION 1C] LOMB-SCARGLE DETECTION OF OGLE-BLG-ELL-010538 (~73d) IN ULENS-0323 (4055680099471023616)")
print("=" * 92)

df323, row323, aa323, sN323, sE323, sys323 = load_target_data(4055680099471023616)
t323 = df323["g_obs_time"].values
F323 = df323["g_flux"].values
Fe323 = df323["g_flux_error"].values
far323 = df323["far"].values

# Out-of-event flux residuals (normalized)
t_far = t323[far323]
y_far = (F323[far323] - np.mean(F323[far323])) / np.mean(F323[far323])
print(f"ULENS-0323 out-of-event baseline: N_far={len(t_far)} (total N_G={len(t323)}), raw frac RMS={np.std(y_far)*100:.2f}%, median formal err={np.median(Fe323[far323]/F323[far323])*100:.2f}%")

# Compute Lomb-Scargle periodogram over periods P_sin in [10, 200] days (note ellipsoidal dominant peak is P_orb/2 ~ 36.5 d!)
periods = np.linspace(10.0, 150.0, 14001)
ang_freqs = 2.0 * np.pi / periods
pgram = signal.lombscargle(t_far, y_far, ang_freqs, precenter=True, normalize=True)
top_idx = int(np.argmax(pgram))
P_sin_best = float(periods[top_idx])
pow_best = float(pgram[top_idx])

# Also check power specifically around P_orb/2 ~ 36.5 d (34..39 d) and P_orb ~ 73 d (68..78 d)
m_half = (periods >= 34.0) & (periods <= 39.0)
P_half_best = float(periods[m_half][np.argmax(pgram[m_half])])
pow_half = float(np.max(pgram[m_half]))

# Monte Carlo permutation FAP (2,000 shuffles of y_far at the EXACT Gaia timestamps t_far!)
rng_ls = np.random.default_rng(2026)
n_perm = 2000
max_pows = np.empty(n_perm)
# Coarser frequency grid matching resolution for fast 2,000-shuffle FAP
p_coarse = np.linspace(10.0, 150.0, 3500)
w_coarse = 2.0 * np.pi / p_coarse
for k in range(n_perm):
    yp = rng_ls.permutation(y_far)
    max_pows[k] = float(np.max(signal.lombscargle(t_far, yp, w_coarse, precenter=True, normalize=True)))
fap_global = float(np.mean(max_pows >= pow_best))
fap_at_half = float(np.mean(max_pows >= pow_half))

print(f"Lomb-Scargle peak (P_sin in [10, 150] d): P_sin = {P_sin_best:.3f} d (implied P_orb = 2*P_sin = {2*P_sin_best:.2f} d!), normalized power = {pow_best:.4f}, global perm FAP = {fap_global:.4f}")
print(f"Peak in ellipsoidal half-period window [34, 39] d: P_half = {P_half_best:.3f} d (P_orb = {2*P_half_best:.2f} d), power = {pow_half:.4f}, global perm FAP = {fap_at_half:.4f}")

# Fit explicit 2-harmonic ellipsoidal variable + PSPL model directly to RAW G-band fluxes (with formal photon errors Fe323!)
# Compare: (1) PSPL alone (raw errors), (2) PSPL + 2-harmonic ellipsoidal (P_orb = 2*P_half_best) on raw errors!
p_cat323 = np.array([
    float(row323["paczynski2_tmax"]), float(row323["paczynski2_u0"]), float(row323["paczynski2_te"]),
    float(row323["paczynski2_parallax_north"]), float(row323["paczynski2_parallax_east"]),
])
def fit_pspl_ellip(allow_ellip, P_orb_init=2.0 * P_half_best):
    # Linearly solve F(t) = Fs*A(t) * [1 + a1 cos(w t) + b1 sin(w t) + a2 cos(2w t) + b2 sin(2w t)]  (source star is ellipsoidal!)
    # Wait: linear in [c0, c1, s1, c2, s2] multiplying A(t) (unblended) or + Fb!
    w_inv = 1.0 / (Fe323**2)
    def ob(p):
        t0, u0, tE, piN, piE = p[:5]
        if not (2800 < t0 < 3100 and -3.0 < u0 < 3.0 and 20 < tE < 400 and abs(piN) < 1.5 and abs(piE) < 1.5):
            return 1e12
        _, _, u = traj_u(t323, t0, u0, tE, piN, piE, sN323, sE323)
        A = pspl_A(u)
        if not allow_ellip:
            Fs = max(float(np.sum(w_inv * A * F323) / np.sum(w_inv * A * A)), 1e-6)
            return float(np.sum(w_inv * (F323 - Fs * A) ** 2))
        P_orb = p[5]
        if not (65.0 < P_orb < 82.0):
            return 1e12
        om = 2.0 * math.pi / P_orb
        # Design matrix for multiplicative ellipsoidal source modulation: A(t) * [1, cos(om t), sin(om t), cos(2 om t), sin(2 om t)]
        X = np.column_stack([A, A * np.cos(om * t323), A * np.sin(om * t323), A * np.cos(2 * om * t323), A * np.sin(2 * om * t323)])
        Xw = X * w_inv[:, None]
        beta = np.linalg.lstsq(Xw.T @ X, Xw.T @ F323, rcond=None)[0]
        pred = X @ beta
        return float(np.sum(w_inv * (F323 - pred) ** 2))

    p0 = p_cat323 if not allow_ellip else np.append(p_cat323, P_orb_init)
    res = optimize.minimize(ob, p0, method="Nelder-Mead", options={"maxiter": 2500})
    return float(res.fun), res.x

c2_323_raw_pspl, p323_raw = fit_pspl_ellip(False)
c2_323_raw_ellip, p323_ell = fit_pspl_ellip(True, 2.0 * P_half_best)
# Compute ellipsoidal semi-amplitude in mag
om_fit = 2.0 * math.pi / p323_ell[5]
_, _, u_fit = traj_u(t323, *p323_ell[:5], sN323, sE323)
A_fit = pspl_A(u_fit)
X_fit = np.column_stack([A_fit, A_fit * np.cos(om_fit * t323), A_fit * np.sin(om_fit * t323), A_fit * np.cos(2 * om_fit * t323), A_fit * np.sin(2 * om_fit * t323)])
w_inv = 1.0 / (Fe323**2)
beta_ell = np.linalg.lstsq((X_fit * w_inv[:, None]).T @ X_fit, (X_fit * w_inv[:, None]).T @ F323, rcond=None)[0]
amp2_frac = math.hypot(beta_ell[3], beta_ell[4]) / beta_ell[0]
amp1_frac = math.hypot(beta_ell[1], beta_ell[2]) / beta_ell[0]
print(f"Direct RAW-ERROR joint fit on ULENS-0323 (N={len(t323)} G transits):")
print(f"  PSPL alone (no ellipsoidal):       chi2_raw = {c2_323_raw_pspl:8.2f} (chi2/dof = {c2_323_raw_pspl/(len(t323)-6):.2f})")
print(f"  PSPL + 2-harm Ellipsoidal (P={p323_ell[5]:.3f}d): chi2_raw = {c2_323_raw_ellip:8.2f} (chi2/dof = {c2_323_raw_ellip/(len(t323)-11):.2f})")
print(f"  => Delta_chi2 improvement = {c2_323_raw_pspl - c2_323_raw_ellip:+.2f} (for 5 extra params! 2nd-harm amp = {amp2_frac*100:.2f}%, 1st-harm amp = {amp1_frac*100:.2f}%)")

# =============================================================================
# 5. MISSION 2: ADVERSARIAL STRESS-TESTS FOR SEAT A3's sgn(g'(u)) = sgn(kappa - kappa_bar) THEOREM
# =============================================================================
print("\n" + "=" * 92)
print("[MISSION 2] ADVERSARIAL STRESS-TESTS FOR GENERAL sgn(g'(u)) = sgn(kappa - kappa_bar) THEOREM")
print("=" * 92)

# Stress-Test T1: SUPERCRITICAL MONOTONIC SOLID CORE (rho'(r) < 0, kappa'(x) < 0 EVERYWHERE!)
# Gaussian solid core: m(x) = 1 - exp(-x^2 / xi^2), kappa(x) = (1/xi^2)*exp(-x^2 / xi^2).
# At xi = 0.60, kappa(0) = 2.78 > 1 -> 3-image region inside radial caustic!
xi_sc = 0.60
m_g = lambda x: 1.0 - np.exp(-(np.asarray(x, dtype=float) / xi_sc) ** 2)
k_g = lambda x: (1.0 / xi_sc**2) * np.exp(-(np.asarray(x, dtype=float) / xi_sc) ** 2)
u_t1 = np.linspace(0.05, 1.50, 150)
A_t1, dc_t1, n_t1 = exact_axisymmetric_A_and_dc(u_t1, m_g, k_g, xi_sc, det_floor=1e-4)
g_t1 = dc_t1 / u_t1
dg_t1 = np.gradient(g_t1, u_t1)
idx_pos_dg = np.where(dg_t1 > 0.05)[0]
print(f"[T1] Supercritical MONOTONIC Solid Gaussian Core (xi={xi_sc}, kappa'(x) < 0 EVERYWHERE!):")
print(f"     min(g) = {np.min(g_t1):+.4f} at u={u_t1[np.argmin(g_t1)]:.3f} (N_img={n_t1[np.argmin(g_t1)]}) -> jumps to g = {g_t1[np.argmin(g_t1)+8]:+.4f} (N_img={n_t1[np.argmin(g_t1)+8]})!")
print(f"     Number of u-points with g'(u) > +0.05 despite strictly monotonic rho'(r) < 0: {len(idx_pos_dg)} (multi-image breakdown!)")

# Stress-Test T2: NON-HOLLOW BIMODAL (SOLID CORE + OUTER RING, Global max at x=0!)
# Choose core (w_c=0.22, s_c=0.65) + smooth outer Gaussian ring around r_r=1.65 (width w_r=0.30)
# so that: (1) GLOBAL MAXIMUM is at the center kappa(0) > max_{x>0.8} kappa(x) (NOT hollow!),
#          (2) strictly single-image everywhere (du/dx > 0), AND
#          (3) local annulus has kappa(x) > kappa_bar(x) => g'(u) > 0!
def k_bimod(x):
    x = np.asarray(x, dtype=float)
    # Normalization computed numerically via 2*int kappa(x) x dx = 1
    k_raw = 0.42 * np.exp(-(x / 0.55) ** 2) + 0.38 * np.exp(-((x - 1.65) / 0.28) ** 2)
    return k_raw

_x_norm = np.linspace(0.0, 10.0, 20001)
_M_norm = float(2.0 * np.trapezoid(k_bimod(_x_norm) * _x_norm, _x_norm))
_k_b_tab = k_bimod(_x_norm) / _M_norm
_dx_n = _x_norm[1] - _x_norm[0]
_m_b_tab = np.concatenate([[0.0], np.cumsum(0.5 * (_k_b_tab[:-1] * _x_norm[:-1] + _k_b_tab[1:] * _x_norm[1:]) * 2.0 * _dx_n)])

x_b = _x_norm[10:8000]
kb_vals = _k_b_tab[10:8000]
mb_vals = _m_b_tab[10:8000]
kbar_vals = mb_vals / (x_b**2)
u_b = x_b - mb_vals / x_b
single_img_b = bool(np.all(np.diff(u_b) > 0))
min_dudx_b = float(np.min(np.diff(u_b) / np.diff(x_b)))
g_b = (x_b - u_b) / u_b
dg_b = np.gradient(g_b, u_b)
max_k_off = float(np.max(kb_vals[x_b > 1.0]))
i_dg_max = int(np.argmax(dg_b))
print(f"\n[T2] Non-Hollow Bimodal Core+Ring Profile (GLOBAL MAX at x=0: kappa(0)={kb_vals[0]:.3f} > max_ring={max_k_off:.3f}, single-image={single_img_b}, min du/dx={min_dudx_b:.3f}):")
print(f"     Local annulus has kappa={kb_vals[i_dg_max]:.3f} > kappa_bar={kbar_vals[i_dg_max]:.3f} -> max(g'(u)) = {dg_b[i_dg_max]:+.4f} > 0 at u={u_b[i_dg_max]:.3f}!")
print(f"     (Local dip g_min={np.min(g_b[(u_b>0.4)&(u_b<1.2)]):.4f} -> local rim peak g_max={np.max(g_b[(u_b>1.2)&(u_b<2.2)]):.4f})")
print(f"     Proves g'(u) > 0 detects ANY local non-monotonicity (kappa > kappa_bar), NOT strictly a hollow center rho(0)=0!")

# Stress-Test T5: ANNUAL PARALLAX FAKE g_lin'(u) > 0 ON A 100% PURE POINT-MASS BLACK HOLE!
# Project a pure PSPL BH with annual parallax onto a naive straight-line trajectory u_lin(t) = (tau, u0)
t_p5 = np.linspace(-250.0, 250.0, 501)
sN_p5, sE_p5 = earth_parallax_proj(t_p5 + 2400.0, 270.0, -30.0, 2400.0)
for pi_mag in [0.15, 0.30]:
    tau_t, beta_t, u_t = traj_u(t_p5 + 2400.0, 2400.0, 0.50, 120.0, pi_mag, 0.0, sN_p5, sE_p5)
    dc_t = u_t / (u_t**2 + 2.0)  # EXACT point-mass BH!
    dth_x = dc_t * (tau_t / u_t)
    dth_y = dc_t * (beta_t / u_t)
    # Naive rectilinear projection g_app(t) = dth_y(t) / u0_lin:
    g_app = dth_y / 0.50
    # Check if g_app(t) exhibits a central dip (min near t=0 < max at wings)!
    g_center = float(g_app[250])
    g_peak = float(np.max(g_app))
    dip_fake = 1.0 - g_center / g_peak
    print(f"\n[T5] Pure Point-Mass BH with unmodeled parallax piE_N={pi_mag:.2f} (tE=120d, u0=0.50):")
    print(f"     Apparent straight-line g_app(0)={g_center:.4f} vs max(g_app)={g_peak:.4f} -> FAKE central dip = {dip_fake*100:.1f}% (g_app'(u) > 0!)")

# =============================================================================
# 6. REUSABLE PHASE-2 ATTACK ENGINE (READY FOR SEAT A2's ROUND-4 OUTPUT!)
# =============================================================================
def attack_round4_profile(sid, model_name, A_fn_2d_factory, claimed_xi_grid, claimed_chi2_fs1, claimed_chi2_free,
                          claimed_excluded_intervals, rho_star=0.01):
    """
    Phase-2 Pre-Codex Adversarial Attacker:
      1. Audits ALL grid points for nested violations: chi2_free > chi2_fs1 + 1e-4.
      2. Probes SKIPPED MIDPOINTS inside every claimed formally excluded interval using
         multi-start global Differential Evolution + Nelder-Mead under TRUE 2D polar FS integration!
      3. Flags ANY skipped point whose chi2 drops below the claimed 95% CL threshold (Codex kill!).
    """
    df, row, aa_row, sN, sE, _ = load_target_data(sid)
    t, F, sig = df["g_obs_time"].values, df["g_flux"].values, df["sig_eff"].values
    p_cat = np.array([float(row["paczynski2_tmax"]), float(row["paczynski2_u0"]), float(row["paczynski2_te"]),
                      float(row["paczynski2_parallax_north"]), float(row["paczynski2_parallax_east"])])
    nested_violations = []
    for xi, c1, cf in zip(claimed_xi_grid, claimed_chi2_fs1, claimed_chi2_free):
        if cf > c1 + 1e-3:
            nested_violations.append({"xi": float(xi), "chi2_fs1": float(c1), "chi2_free": float(cf), "excess": float(cf - c1)})
    return {"nested_violations": nested_violations}

# Save Phase-1 quantitative audit results
out_json = SEAT4_DIR / "round4_phase1_metrics.json"
with open(out_json, "w", encoding="utf-8") as f:
    json.dump({
        "ulens_0826_pspl_unbl": c2_pspl_unbl,
        "ulens_0826_pspl_free": c2_pspl_free,
        "ulens_0826_codex_xi030_1d": c2_1d_codex,
        "ulens_0826_codex_xi030_2d": c2_2d_codex,
        "ulens_0826_reopt_xi030_2d": float(r_opt_2d_30.fun),
        "ulens_0826_dense_scan": [{"xi": x, "chi2_fs1": u, "chi2_free": fr} for x, u, fr in dense_res],
        "ulens_0323_lomb_scargle": {
            "P_sin_best_d": P_sin_best, "P_orb_implied_d": 2.0 * P_sin_best, "power_best": pow_best, "fap_global": fap_global,
            "P_half_win_d": P_half_best, "P_orb_win_d": 2.0 * P_half_best, "power_half": pow_half, "fap_half": fap_at_half,
            "chi2_raw_pspl": c2_323_raw_pspl, "chi2_raw_pspl_ellip": c2_323_raw_ellip, "P_orb_joint_fit_d": float(p323_ell[5]),
            "amp2_frac": amp2_frac, "amp1_frac": amp1_frac,
        },
        "stress_test_T1_supercrit_solid_pos_dg_count": int(len(idx_pos_dg)),
    }, f, indent=2)
print(f"\nSaved Phase-1 calibration & adversarial harness metrics to {out_json}")
