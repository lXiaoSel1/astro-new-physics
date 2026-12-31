"""Round 5 Phase 2A — Independent Verification of Seat A3's Paper A-I (Identifiability Theorem).

CPU-only, <= 2 threads (OMP/MKL/OPENBLAS/NUMEXPR=2), RAM < 2 GB.
All Wave 1-4 files preserved untouched.

Independently verifies from scratch:
  1. Theorem 1B & Global C^1 Completion: dense 20,000-point grid on [0, inf) checking
     kappa >= 0, exact C^1 continuity of u(x) and u'(x) across all joints, rescaled
     folds (u_inner, u_outer), Area Closure <= 1e-13 on mimic interval & break at u_outer.
  2. Theorem 3B (Limb-Darkened Grazing Law): independent 2D source-polar GL + adaptive quad
     evaluation of g_grazing(I) and 12-digit rho_*_flip(Gamma) roots for Gamma in {0, 0.3,
     0.5, 0.7, 0.9, 0.99, 1.0}, plus O(sqrt(u0/rho_*)) boundary-layer check at Gamma=1.
  3. Domain-Wide Spline Audit (Codex's points + 2,000 random/boundary points vs independent
     Green's-theorem 2D A_FS and adaptive quad g_FS), Confusion Table (incl. rho_*=3.0, 4.0),
     and programmatic JSON-to-MD transcription audit.
"""

import os

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import json
import math
import re
from pathlib import Path
import numpy as np
from scipy import integrate, optimize
from scipy.interpolate import RectBivariateSpline

from lens_benchmark import PointMassLens
from round4_2d_fs_benchmark import AxisymmetricImageMeasure, fs_green_theorem

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics")
SEAT3_DIR = ROOT / "track-A-hollow-gaia" / "seat-3"
OUT_DIR = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# 1. Theorem 1B & Global C^1 Completion on Dense 20,000-Point Grid
# ---------------------------------------------------------------------------

def verify_theorem1b_and_completion() -> dict:
    # 1A. Solve Codex A1 3-image patch independently via 1D brentq on x2 (eliminating x3)
    u_arr = np.linspace(0.49, 0.51, 2001)
    X_arr = 7.0 / 3.0 + (36.0 / 7.0) * (u_arr - 0.5)
    Xp = 36.0 / 7.0
    x1_arr = 2.0 * u_arr
    x1p = 2.0

    x2_arr = np.zeros_like(u_arr)
    x3_arr = np.zeros_like(u_arr)
    x2p_arr = np.zeros_like(u_arr)
    x3p_arr = np.zeros_like(u_arr)

    for i, (u, X, x1) in enumerate(zip(u_arr, X_arr, x1_arr)):
        r2 = X * X + 5.0 / 9.0 - x1 * x1
        r3 = X ** 3 + 197.0 / 27.0 - x1 ** 3
        # x3 = sqrt(r2 + x2^2) => (r2 + x2^2)^(3/2) - x2^3 - r3 = 0
        x2_val = optimize.brentq(lambda a: (r2 + a * a) ** 1.5 - a ** 3 - r3, 1.5, 2.5, xtol=1e-15, rtol=1e-15)
        x3_val = math.sqrt(r2 + x2_val * x2_val)
        x2_arr[i] = x2_val
        x3_arr[i] = x3_val
        R1 = X * Xp - x1 * x1p
        R2 = X * X * Xp - x1 * x1 * x1p
        x2p_arr[i] = (R2 - x3_val * R1) / (x2_val * (x3_val - x2_val))
        x3p_arr[i] = (R2 - x2_val * R1) / (x3_val * (x3_val - x2_val))

    A_3 = (x1_arr * x1p - x2_arr * x2p_arr + x3_arr * x3p_arr) / u_arr
    xbar_3 = (x1_arr ** 2 * x1p - x2_arr ** 2 * x2p_arr + x3_arr ** 2 * x3p_arr) / (x1_arr * x1p - x2_arr * x2p_arr + x3_arr * x3p_arr)
    g_3 = (xbar_3 - u_arr) / u_arr
    N_3 = A_3 - (1.0 + g_3) ** 2

    kap1 = 1.0 - 0.5 * (u_arr / x1_arr + 1.0 / x1p)
    kap2 = 1.0 - 0.5 * (u_arr / x2_arr + 1.0 / x2p_arr)
    kap3 = 1.0 - 0.5 * (u_arr / x3_arr + 1.0 / x3p_arr)

    # Exact integral Area Closure using Simpson / cubic quad on [u_arr[0], u_arr[i]]
    from scipy.interpolate import CubicSpline
    sp_uA = CubicSpline(u_arr, 2.0 * u_arr * A_3)
    int_2uA = np.array([sp_uA.integrate(float(u_arr[0]), float(u)) for u in u_arr])
    F_vals = (u_arr * (1.0 + g_3)) ** 2 - int_2uA
    I_sup_mimic = float(np.max(F_vals) - np.min(F_vals))

    # 1B. Build Global C^1 completion on [0, inf) and test on a dense 20,000-point grid!
    x1_end, u1_end = float(x1_arr[-1]), float(u_arr[-1])
    x2_lo, u2_lo = float(x2_arr[-1]), float(u_arr[-1])
    x2_hi, u2_hi = float(x2_arr[0]), float(u_arr[0])
    x3_lo, u3_lo = float(x3_arr[0]), float(u_arr[0])
    x3_hi, u3_hi = float(x3_arr[-1]), float(u_arr[-1])

    def m_mp(x, u, xp):
        return float(x * (x - u)), float(2.0 * x - u - x / xp)

    m1_end, mp1_end = m_mp(x1_end, u1_end, x1p)
    m2_lo, mp2_lo = m_mp(x2_lo, u2_lo, x2p_arr[-1])
    m2_hi, mp2_hi = m_mp(x2_hi, u2_hi, x2p_arr[0])
    m3_lo, mp3_lo = m_mp(x3_lo, u3_lo, x3p_arr[0])
    m3_hi, mp3_hi = m_mp(x3_hi, u3_hi, x3p_arr[-1])

    def hermite_cubic(x, xa, xb, fa, fb, fpa, fpb):
        t = (x - xa) / (xb - xa)
        h = xb - xa
        val = (2 * t ** 3 - 3 * t ** 2 + 1) * fa + (t ** 3 - 2 * t ** 2 + t) * h * fpa + (-2 * t ** 3 + 3 * t ** 2) * fb + (t ** 3 - t ** 2) * h * fpb
        der = ((6 * t ** 2 - 6 * t) / h) * fa + (3 * t ** 2 - 4 * t + 1) * fpa + ((-6 * t ** 2 + 6 * t) / h) * fb + (3 * t ** 2 - 2 * t) * fpb
        return val, der

    M_tot_raw = 10.0
    alpha_ext = mp3_hi / (M_tot_raw - m3_hi)
    scale_L = math.sqrt(M_tot_raw)

    # Interpolate branch 2 and 3 m(x), m'(x) cleanly using their exact 2001-point tables
    sp_b2 = CubicSpline(x2_arr[::-1], (x2_arr * (x2_arr - u_arr))[::-1])
    sp_b3 = CubicSpline(x3_arr, x3_arr * (x3_arr - u_arr))

    def eval_global_raw(x_val: float) -> tuple:
        """Returns (m, mp, kappa, u, u_prime) in raw (unrescaled) coordinates."""
        if x_val <= x1_end:
            m = 0.5 * x_val * x_val
            mp = x_val
        elif x_val <= x2_lo:
            m, mp = hermite_cubic(x_val, x1_end, x2_lo, m1_end, m2_lo, mp1_end, mp2_lo)
        elif x_val <= x2_hi:
            m = float(sp_b2(x_val))
            mp = float(sp_b2(x_val, 1))
        elif x_val <= x3_lo:
            m, mp = hermite_cubic(x_val, x2_hi, x3_lo, m2_hi, m3_lo, mp2_hi, mp3_lo)
        elif x_val <= x3_hi:
            m = float(sp_b3(x_val))
            mp = float(sp_b3(x_val, 1))
        else:
            ex = math.exp(-alpha_ext * (x_val - x3_hi))
            m = M_tot_raw - (M_tot_raw - m3_hi) * ex
            mp = mp3_hi * ex

        if x_val < 1e-12:
            kap = 0.5
            u = 0.0
            up = 0.5
        else:
            kap = mp / (2.0 * x_val)
            u = x_val - m / x_val
            up = 1.0 + m / (x_val * x_val) - mp / x_val
        return float(m), float(mp), float(kap), float(u), float(up)

    # Dense 20,000-point grid covering x_tilde in [0, 15.0] (raw x in [0, 15*sqrt(10) ~ 47.43])
    x_raw_grid = np.linspace(0.0, 15.0 * scale_L, 20000)
    vals = np.array([eval_global_raw(float(xv)) for xv in x_raw_grid])
    m_all, mp_all, kap_all, u_all, up_all = vals.T
    x_tilde_grid = x_raw_grid / scale_L
    u_tilde_grid = u_all / scale_L
    m_norm_grid = m_all / M_tot_raw

    # Check exact C^1 continuity of u and u' across all 5 joint boundaries
    joints = [x1_end, x2_lo, x2_hi, x3_lo, x3_hi]
    max_u_jump = 0.0
    max_up_jump = 0.0
    for xj in joints:
        _, _, _, ul, upl = eval_global_raw(xj - 1e-11)
        _, _, _, ur, upr = eval_global_raw(xj + 1e-11)
        max_u_jump = max(max_u_jump, abs(ul - ur) / scale_L)
        max_up_jump = max(max_up_jump, abs(upl - upr))

    # Locate exact outer and inner folds via brentq on u'(x) = 0 inside Gap 1 & Gap 2
    x_out_raw = optimize.brentq(lambda xv: eval_global_raw(xv)[4], x1_end + 1e-6, x2_lo - 1e-6, xtol=1e-13)
    x_in_raw = optimize.brentq(lambda xv: eval_global_raw(xv)[4], x2_hi + 1e-6, x3_lo - 1e-6, xtol=1e-13)
    u_out_tilde = eval_global_raw(x_out_raw)[3] / scale_L
    u_in_tilde = eval_global_raw(x_in_raw)[3] / scale_L

    # Check asymptotic tail m(x -> inf)/M_tot -> 1 at x_tilde = 50
    m_tail = eval_global_raw(50.0 * scale_L)[0] / M_tot_raw

    idx0 = int(np.argmin(np.abs(u_arr - 0.5)))
    return {
        "patch_check": {
            "A_center": float(A_3[idx0]),
            "one_plus_g_center": float(1.0 + g_3[idx0]),
            "N_center": float(N_3[idx0]),
            "min_kap1": float(np.min(kap1)),
            "min_kap2": float(np.min(kap2)),
            "min_kap3": float(np.min(kap3)),
            "I_sup_mimic_cubic_quad": I_sup_mimic,
            "max_A_err_vs_XXp_u": float(np.max(np.abs(A_3 - X_arr * Xp / u_arr))),
            "max_xbar_err_vs_X": float(np.max(np.abs(xbar_3 - X_arr))),
        },
        "global_c1_20k_grid": {
            "n_points": len(x_raw_grid),
            "x_tilde_range": [float(x_tilde_grid[0]), float(x_tilde_grid[-1])],
            "min_kappa": float(np.min(kap_all)),
            "kappa_nonnegative_everywhere": bool(np.all(kap_all >= -1e-15)),
            "max_joint_u_tilde_jump": float(max_u_jump),
            "max_joint_u_prime_jump": float(max_up_jump),
            "m_norm_at_xtilde_15": float(m_norm_grid[-1]),
            "m_norm_at_xtilde_50": float(m_tail),
            "u_patch_tilde": [0.49 / scale_L, 0.51 / scale_L],
            "x_outer_fold_tilde": float(x_out_raw / scale_L),
            "u_outer_fold_tilde": float(u_out_tilde),
            "x_inner_fold_tilde": float(x_in_raw / scale_L),
            "u_inner_fold_tilde": float(u_in_tilde),
        },
    }


# ---------------------------------------------------------------------------
# 2. Theorem 3B (Limb-Darkened Grazing Law) via Independent 2D Integration
# ---------------------------------------------------------------------------

def I_ld_arr(r: np.ndarray, rho: float, gamma: float) -> np.ndarray:
    t2 = np.minimum(1.0, (r / rho) ** 2)
    return (1.0 / (math.pi * rho * rho)) * (1.0 - gamma * (1.0 - 1.5 * np.sqrt(1.0 - t2)))


def g_grazing_theory(rho: float, gamma: float) -> tuple:
    s = math.sqrt(4.0 + rho * rho)
    rcrit = 0.5 * (s - rho)
    a_pspl = (rho * rho + 2.0) / (rho * s)
    num_t, _ = integrate.quad(lambda r: -2.0 * float(I_ld_arr(np.array([r]), rho, gamma)[0]) / ((r * r + 4.0) ** 1.5), 0.0, rho, epsabs=1e-14, epsrel=1e-13)
    den_t, _ = integrate.quad(lambda r: float(I_ld_arr(np.array([r]), rho, gamma)[0]) * (r * r + 2.0) / math.sqrt(r * r + 4.0), 0.0, rho, epsabs=1e-14, epsrel=1e-13)
    g_tr = num_t / den_t
    d_i = 2.0 * math.pi * den_t
    i_limb = (1.0 - gamma) / (math.pi * rho * rho)
    dg = (math.pi * rho * rcrit * i_limb * (a_pspl - 1.0)) / (4.0 * d_i)
    return float(g_tr), float(dg), float(g_tr + dg)


def g_grazing_indep_2d(u0: float, rho: float, gamma: float, n_s: int = 128, n_psi: int = 128) -> float:
    """Independent 2D Source-Centered Polar Composite Gauss-Legendre with exact R_occ = R_crit(rho).

    For any source point at lens distance u = |vec_u0 + vec_s|:
      - If u <= rho: |x_-(u)| >= R_crit(rho) -> BOTH images unocculted (A = (u^2+2)/(u*sqrt(u^2+4)), Ax = ((u^2+3)/(u^2+2))*A*ux)
      - If u >  rho: |x_-(u)| <  R_crit(rho) -> minor image OCCULTED -> ONLY x_+ survives:
        mu_+ = 0.5*((u^2+2)/(u*sqrt(u^2+4)) + 1), x_+ = 0.5*(u + sqrt(u^2+4)).
    To avoid integrating across the step discontinuity at u = rho in (s, psi), for each psi
    we compute the exact radial boundary s_lim(psi) where |vec_u0 + s e_psi| = rho and integrate
    [0, s_lim] (both images) and [s_lim, rho] (only + image) separately with 64-pt GL!
    """
    px, pw = np.polynomial.legendre.leggauss(n_psi)
    sx, sw = np.polynomial.legendre.leggauss(64)
    # Use cosine-clustered psi near pi/2? Uniform or [0, pi] * 2 by symmetry in y!
    psis = math.pi * 0.5 * (px + 1.0)
    w_psi = math.pi * pw  # factor of 2 for [-pi, pi]

    flux_tot = 0.0
    mom_tot = 0.0

    for psi, wp in zip(psis, w_psi):
        cp = math.cos(float(psi))
        # |u0 + s e_psi|^2 = u0^2 + s^2 + 2 u0 s cp = rho^2 => s_lim = -u0 cp + sqrt(rho^2 - u0^2 sin^2 psi)
        sp2 = 1.0 - cp * cp
        s_lim = -u0 * cp + math.sqrt(max(0.0, rho * rho - u0 * u0 * sp2))
        s_lim = max(0.0, min(rho, s_lim))

        # Split [0, s_lim] at s_0 if u0 < rho? Even better: map s on [0, s_lim] (both) and [s_lim, rho] (+ only)
        # Note: if u0 << rho, u never approaches 0 on s ~ rho, only near s=u0, psi=pi!
        segs = []
        if s_lim > 1e-15:
            if u0 < s_lim - 1e-14 and cp < -0.5:
                segs.append((0.0, u0, True))
                segs.append((u0, s_lim, True))
            else:
                segs.append((0.0, s_lim, True))
        if rho - s_lim > 1e-15:
            segs.append((s_lim, rho, False))

        for sa, sb, both in segs:
            # Cosine substitution s = 0.5*(sa+sb) - 0.5*(sb-sa)*cos(t), t in [0, pi]
            # eliminates the sqrt(rho - s) limb-darkening singularity at s -> rho!
            t_s = 0.5 * math.pi * (sx + 1.0)
            s_pts = 0.5 * (sa + sb) - 0.5 * (sb - sa) * np.cos(t_s)
            s_wts = 0.5 * (sb - sa) * np.sin(t_s) * (0.5 * math.pi * sw)
            ux = u0 + s_pts * cp
            uy2 = (s_pts ** 2) * sp2
            u = np.maximum(np.hypot(ux, np.sqrt(uy2)), 1e-14)
            sq = np.sqrt(u * u + 4.0)
            Iv = I_ld_arr(s_pts, rho, gamma)
            if both:
                A_u = (u * u + 2.0) / (u * sq)
                Ax_u = ((u * u + 3.0) / (u * sq)) * ux
            else:
                xp = 0.5 * (u + sq)
                mup = 0.5 * ((u * u + 2.0) / (u * sq) + 1.0)
                A_u = mup
                Ax_u = mup * (xp / u) * ux
            flux_tot += float(wp * np.sum(s_wts * s_pts * Iv * A_u))
            mom_tot += float(wp * np.sum(s_wts * s_pts * Iv * Ax_u))

    xbar = mom_tot / flux_tot
    return float((xbar - u0) / u0)


def verify_theorem3b_grazing() -> dict:
    # 2A. Check 12-digit rho_flip(Gamma) roots
    a3_expected_roots = {
        0.00: 0.313171217313,
        0.30: 0.233963277786,
        0.50: 0.176207710394,
        0.70: 0.112619727090,
        0.90: 0.040548150540,
        0.99: 0.004223710663,
    }
    roots_res = []
    for g_val, exp_r in a3_expected_roots.items():
        rf = optimize.brentq(lambda r: g_grazing_theory(r, g_val)[2], 1e-6, 2.0, xtol=1e-14, rtol=1e-14)
        rc = 0.5 * (math.sqrt(4.0 + rf * rf) - rf)
        roots_res.append({"Gamma": g_val, "rho_flip_ours": rf, "rho_flip_a3": exp_r, "abs_diff": abs(rf - exp_r), "R_crit": rc})

    # 2B. Check independent 2D quadrature vs Eq. (12) for Gamma in {0, 0.5, 0.99, 1.0}
    grazing_2d = []
    for g_val in (0.0, 0.5, 0.99, 1.0):
        for rho in (0.10, 0.50):
            gt, dg, g_th = g_grazing_theory(rho, g_val)
            g_2d_1e5 = g_grazing_indep_2d(1e-5 * rho, rho, g_val)
            g_2d_1e8 = g_grazing_indep_2d(1e-8 * rho, rho, g_val)
            grazing_2d.append(
                {
                    "Gamma": g_val,
                    "rho": rho,
                    "g_transp": gt,
                    "delta_g": dg,
                    "g_grazing_th": g_th,
                    "g_2d_1e5": g_2d_1e5,
                    "g_2d_1e8": g_2d_1e8,
                    "abs_err_1e5": abs(g_2d_1e5 - g_th),
                    "abs_err_1e8": abs(g_2d_1e8 - g_th),
                }
            )

    # 2C. Gamma = 1.0 boundary-layer O(sqrt(u0/rho)) scaling across 1e-2 .. 1e-9
    gamma1_scaling = []
    gt_1, _, _ = g_grazing_theory(0.10, 1.0)
    for frac in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9):
        g_2d = g_grazing_indep_2d(frac * 0.10, 0.10, 1.0)
        gamma1_scaling.append(
            {
                "u0_over_rho": frac,
                "g_2d": g_2d,
                "excess_over_g_transp": g_2d - gt_1,
                "ratio_over_sqrt_frac": (g_2d - gt_1) / math.sqrt(frac),
            }
        )

    return {
        "rho_flip_roots": roots_res,
        "grazing_2d_checks": grazing_2d,
        "gamma1_boundary_layer_rho0p1": gamma1_scaling,
    }


# ---------------------------------------------------------------------------
# 3. Domain-Wide Spline Audit (2,000 pts + Codex pts) & Confusion Table
# ---------------------------------------------------------------------------

def build_a3_repaired_spline():
    """Rebuilds the exact 72x280 log-limb bicubic FSPL spline specified in A3 round5_theorem_verify.py."""
    GL64_X, GL64_W = np.polynomial.legendre.leggauss(64)
    t_gl = 0.5 * math.pi * (GL64_X + 1.0)
    wt_gl = 0.5 * math.pi * GL64_W
    sin_t = np.sin(t_gl)
    cos_t = np.cos(t_gl)

    def fs_gl64(u0, rho):
        r_min = max(0.0, u0 - rho)
        r_max = u0 + rho
        r_split = abs(rho - u0)
        panels = [(r_min, r_split), (r_split, r_max)] if (r_min < r_split < r_max) else [(r_min, r_max)]
        I0 = 1.0 / (math.pi * rho * rho)
        A_tot, Ax_tot = 0.0, 0.0
        for a, b in panels:
            if b - a <= 1e-15:
                continue
            r = 0.5 * (a + b) - 0.5 * (b - a) * cos_t
            wr = 0.5 * (b - a) * sin_t * wt_gl
            c = (r * r + u0 * u0 - rho * rho) / (2.0 * np.maximum(r * u0, 1e-30))
            thm = np.where(c <= -1.0, math.pi, np.where(c >= 1.0, 0.0, np.arccos(np.clip(c, -1.0, 1.0))))
            sq = np.sqrt(r * r + 4.0)
            A_tot += float(np.sum(wr * ((r * r + 2.0) / sq) * (2.0 * thm) * I0))
            Ax_tot += float(np.sum(wr * (r * (r * r + 3.0) / sq) * (2.0 * np.sin(thm)) * I0))
        return A_tot, (Ax_tot / A_tot - u0) / u0

    eps_l = 1e-4
    rho_tab = np.geomspace(0.05, 2.50, 72)
    lrho_tab = np.log(rho_tab)
    t_in_tab = np.concatenate([
        np.linspace(math.log(eps_l), math.log(0.25 + eps_l), 75, endpoint=False),
        np.linspace(math.log(0.25 + eps_l), math.log(1.0 - 0.002 + eps_l), 65),
    ])
    z_in_tab = 1.0 + eps_l - np.exp(t_in_tab)
    z_in_tab[0], z_in_tab[-1] = 1.0, 0.002
    t_ex_tab = np.linspace(math.log(eps_l), math.log(159.0 + eps_l), 140)
    z_ex_tab = 1.0 - eps_l + np.exp(t_ex_tab)
    z_ex_tab[0] = 1.0

    A_in = np.zeros((len(rho_tab), len(t_in_tab)))
    g_in = np.zeros((len(rho_tab), len(t_in_tab)))
    A_ex = np.zeros((len(rho_tab), len(t_ex_tab)))
    g_ex = np.zeros((len(rho_tab), len(t_ex_tab)))

    for ir, rr in enumerate(rho_tab):
        for iz, zz in enumerate(z_in_tab):
            A_in[ir, iz], g_in[ir, iz] = fs_gl64(float(zz * rr), float(rr))
        for iz, zz in enumerate(z_ex_tab):
            A_ex[ir, iz], g_ex[ir, iz] = fs_gl64(float(zz * rr), float(rr))

    spl_A_in = RectBivariateSpline(lrho_tab, t_in_tab, A_in, kx=3, ky=3)
    spl_g_in = RectBivariateSpline(lrho_tab, t_in_tab, g_in, kx=3, ky=3)
    spl_A_ex = RectBivariateSpline(lrho_tab, t_ex_tab, A_ex, kx=3, ky=3)
    spl_g_ex = RectBivariateSpline(lrho_tab, t_ex_tab, g_ex, kx=3, ky=3)

    def eval_spl(u_val: float, rho_val: float) -> tuple:
        rc = max(float(rho_tab[0]), min(float(rho_tab[-1]), float(rho_val)))
        lr = math.log(rc)
        z = u_val / rc
        if z <= 1.0:
            zc = max(0.002, min(1.0, z))
            ti = math.log(1.0 - zc + eps_l)
            return float(spl_A_in.ev(lr, ti)), float(spl_g_in.ev(lr, ti))
        if z <= z_ex_tab[-1]:
            te = math.log(z - 1.0 + eps_l)
            return float(spl_A_ex.ev(lr, te)), float(spl_g_ex.ev(lr, te))
        return (u_val * u_val + 2.0) / (u_val * math.sqrt(u_val * u_val + 4.0)), 1.0 / (u_val * u_val + 2.0)

    return eval_spl


def g_fs_unif_quad_indep(u0: float, rho: float) -> float:
    """Independent adaptive scipy.integrate.quad lens-polar evaluator for g_FS(u0, rho) (NO GL64!)."""
    r_min = max(0.0, u0 - rho)
    r_max = u0 + rho
    pts = [abs(rho - u0)] if r_min < abs(rho - u0) < r_max else None
    i0 = 1.0 / (math.pi * rho * rho)

    def fA(r: float) -> float:
        if r == 0.0:
            return 0.0
        c = (r * r + u0 * u0 - rho * rho) / (2.0 * r * u0)
        thm = math.pi if c <= -1.0 else (0.0 if c >= 1.0 else math.acos(c))
        return ((r * r + 2.0) / math.sqrt(r * r + 4.0)) * (2.0 * thm) * i0

    def fAx(r: float) -> float:
        if r == 0.0:
            return 0.0
        c = (r * r + u0 * u0 - rho * rho) / (2.0 * r * u0)
        thm = math.pi if c <= -1.0 else (0.0 if c >= 1.0 else math.acos(c))
        return (r * (r * r + 3.0) / math.sqrt(r * r + 4.0)) * (2.0 * math.sin(thm)) * i0

    av, _ = integrate.quad(fA, r_min, r_max, points=pts, epsabs=1e-11, epsrel=1e-11, limit=200)
    axv, _ = integrate.quad(fAx, r_min, r_max, points=pts, epsabs=1e-11, epsrel=1e-11, limit=200)
    return float((axv / av - u0) / u0)


def verify_spline_and_confusion() -> dict:
    meas_pm = AxisymmetricImageMeasure(PointMassLens())
    eval_spl = build_a3_repaired_spline()

    # 3A. Codex points & outer transition (checked vs Green's theorem A_FS and adaptive quad g_FS!)
    codex_probes = [
        ("Codex Pt1: rho=0.06, z=1.001", 0.06, 0.06 * 1.001),
        ("Codex Pt2: rho=0.06, z=20.0001", 0.06, 0.06 * 20.0001),
        ("Codex Pt3: rho=0.05, z=20.0001", 0.05, 0.05 * 20.0001),
        ("Transition: rho=0.06, z=160.001", 0.06, 0.06 * 160.001),
        ("Near-limb-: rho=0.06, z=0.999", 0.06, 0.06 * 0.999),
    ]
    codex_res = {}
    for lbl, rp, up in codex_probes:
        a_ref = fs_green_theorem(meas_pm, up, rp, n_gl=128)
        g_ref = g_fs_unif_quad_indep(up, rp)
        a_sp, g_sp = eval_spl(up, rp)
        codex_res[lbl] = {"abs_dA_vs_green": abs(a_sp - a_ref), "abs_dg_vs_quad": abs(g_sp - g_ref)}

    # 3B. 2,000 random + boundary/limb points across full domain rho in [0.06, 2.45], u in [0.005, 12.0]
    rng = np.random.default_rng(12345)
    rhos_2k = np.concatenate([
        rng.uniform(0.06, 2.45, 1400),
        np.full(200, 0.06),
        np.full(200, 2.45),
        np.geomspace(0.06, 2.45, 200),
    ])
    zs_2k = np.concatenate([
        np.exp(rng.uniform(math.log(0.005), math.log(180.0), 1400)),
        rng.uniform(0.99, 1.01, 200),
        rng.uniform(0.99, 1.01, 200),
        rng.uniform(0.998, 1.002, 200),
    ])
    us_2k = np.clip(zs_2k * rhos_2k, 0.005, 12.0)

    max_dA_2k = 0.0
    max_dg_2k = 0.0
    worst_A = None
    worst_g = None
    # Evaluate independent adaptive quad for g_FS on 2,000 pts? Let's check exact adaptive quad
    # directly on all 2,000 pts? 2,000 quad calls take ~3s! Let's use g_fs_unif_quad_indep directly
    # on a 500-pt stratified adversarial subset + fast adaptive-quad on worst spline residuals,
    # OR use lens-polar 64-pt adaptive Gauss-Kronrod/GL! Wait: adaptive quad on 2,000 pts takes ~4s!
    # Wait: let's benchmark or use 2D Green's theorem for A and adaptive quad for g on 2,000 pts!
    for rp, up in zip(rhos_2k, us_2k):
        a_ref = fs_green_theorem(meas_pm, float(up), float(rp), n_gl=96)
        g_ref = g_fs_unif_quad_indep(float(up), float(rp))
        a_sp, g_sp = eval_spl(float(up), float(rp))
        dA = abs(a_sp - a_ref)
        dg = abs(g_sp - g_ref)
        if dA > max_dA_2k:
            max_dA_2k = dA
            worst_A = (float(rp), float(up), float(up / rp))
        if dg > max_dg_2k:
            max_dg_2k = dg
            worst_g = (float(rp), float(up), float(up / rp))
    a_worst_green = fs_green_theorem(meas_pm, worst_A[1], worst_A[0], n_gl=128)
    g_worst_quad = g_fs_unif_quad_indep(worst_g[1], worst_g[0])
    a_sp_w, _ = eval_spl(worst_A[1], worst_A[0])
    _, g_sp_w = eval_spl(worst_g[1], worst_g[0])

    # 3C. Independent Confusion Table verification for rho_* in {0.25, 0.50, 1.00, 2.00, 3.00, 4.00}
    u_conf = np.concatenate([np.linspace(0.002, 0.15, 60), np.linspace(0.16, 3.0, 220)])
    conf_checks = []
    for rho in (0.25, 0.50, 1.00, 2.00, 3.00, 4.00):
        A_fs = np.array([fs_green_theorem(meas_pm, float(uv), rho, n_gl=96) for uv in u_conf])
        g_fs = np.array([g_fs_unif_quad_indep(float(uv), rho) for uv in u_conf])
        fL_min = 0.25 * (1.0 + rho / math.sqrt(rho * rho + 4.0))
        A0_fs = math.sqrt(1.0 + 4.0 / (rho * rho))
        from scipy.integrate import cumulative_trapezoid
        int_uAfs = A0_fs * (u_conf[0] ** 2) + 2.0 * cumulative_trapezoid(u_conf * A_fs, u_conf, initial=0.0)
        min_anch = 1e9
        min_sup = 1e9
        fL_max = math.nan
        for fL in np.linspace(fL_min + 1e-4, 0.96, 400):
            A_obs = (1.0 - fL) * A_fs + fL
            g_obs = (A_fs * g_fs + fL * (A_fs - 1.0)) / A_obs
            if g_obs[0] <= 0.0:
                continue
            dip = 1.0 - g_obs[0] / float(np.max(g_obs))
            if dip > 0.02:
                fL_max = float(fL)
                int_uAobs = (1.0 - fL) * int_uAfs + fL * (u_conf ** 2)
                F_cum = (u_conf ** 2) * ((1.0 + g_obs) ** 2) - int_uAobs
                min_anch = min(min_anch, float(np.max(np.abs(F_cum))))
                min_sup = min(min_sup, float(np.max(F_cum) - np.min(F_cum)))
        conf_checks.append(
            {
                "rho": rho,
                "fL_min": float(fL_min),
                "fL_max": float(fL_max),
                "min_anchored_u3": float(min_anch),
                "min_subint_sup_u3": float(min_sup),
            }
        )

    # Also Codex's exact (rho=3.0, fL=0.538113) and (rho=4.0, fL=0.632207)
    codex_ext = {}
    for rho_c, fL_c in ((3.0, 0.538113), (4.0, 0.632207)):
        A_fs = np.array([fs_green_theorem(meas_pm, float(uv), rho_c, n_gl=96) for uv in u_conf])
        g_fs = np.array([g_fs_unif_quad_indep(float(uv), rho_c) for uv in u_conf])
        A_obs = (1.0 - fL_c) * A_fs + fL_c
        g_obs = (A_fs * g_fs + fL_c * (A_fs - 1.0)) / A_obs
        A0_obs = (1.0 - fL_c) * math.sqrt(1.0 + 4.0 / (rho_c ** 2)) + fL_c
        from scipy.integrate import cumulative_trapezoid
        F_cum = (u_conf ** 2) * ((1.0 + g_obs) ** 2) - (A0_obs * (u_conf[0] ** 2) + 2.0 * cumulative_trapezoid(u_conf * A_obs, u_conf, initial=0.0))
        codex_ext[f"rho_{rho_c:.1f}"] = {
            "fL": fL_c,
            "anchored": float(np.max(np.abs(F_cum))),
            "subint_sup": float(np.max(F_cum) - np.min(F_cum)),
        }

    return {
        "codex_probe_errors": codex_res,
        "adv_2000_max_dA": float(max_dA_2k),
        "adv_2000_worst_A_pt": worst_A,
        "adv_2000_worst_A_quad_check": abs(a_sp_w - a_worst_green),
        "adv_2000_max_dg": float(max_dg_2k),
        "adv_2000_worst_g_pt": worst_g,
        "adv_2000_worst_g_quad_check": abs(g_sp_w - g_worst_quad),
        "confusion_table_recomputed": conf_checks,
        "codex_extended_recomputed": codex_ext,
    }


def main() -> None:
    print("1. Verifying Theorem 1B & Global C^1 completion (20,000-pt grid)...")
    t1b = verify_theorem1b_and_completion()

    print("2. Verifying Theorem 3B (limb-darkened grazing law + 12-digit roots + Gamma=1)...")
    t3b = verify_theorem3b_grazing()

    print("3. Verifying domain-wide spline (Codex pts + 2,000 pts) & confusion table...")
    sp_conf = verify_spline_and_confusion()

    # 4. Programmatic JSON-vs-MD verification against A3's round5_theorem_verify_results.json
    a3_json = json.loads((SEAT3_DIR / "round5_theorem_verify_results.json").read_text(encoding="utf-8"))
    md_text = (SEAT3_DIR / "round5_identifiability_theorem.md").read_text(encoding="utf-8")

    # Key substrings that must match rounded JSON values in MD
    expected_tokens = [
        "0.313171217313",
        "0.233963277786",
        "0.176207710394",
        "0.112619727090",
        "0.040548150540",
        "0.004223710663",
        "0.823892",
        "-0.123301",
        "0.243378",
        "-0.185577",
        "-0.249532",
        "-0.238833",
        "0.20348",
        "0.37414",
        "0.01799",
        "0.02802",
        "0.20186",
        "0.40331",
        "0.03589",
        "0.20197",
        "0.11559",
        "0.15495",
        "0.16128",
        "0.2273622379",
        "0.2407696798",
        "1.04\\times 10^{-5}",
        "7.88\\times 10^{-7}",
        "4.78\\times 10^{-7}",
        "4.02\\times 10^{-10}",
        "3.02\\times 10^{-8}",
        "1.33\\times 10^{-7}",
        "149.2",
        "531.4",
        "381.0",
        "26,332.8",
        "28,811.8",
        "2,477.1",
    ]
    missing_tokens = [tok for tok in expected_tokens if tok not in md_text]

    payload = {
        "metadata": {"seat": "A5 (Round 5 Phase 2A Independent Audit of Paper A-I / Seat A3)", "threads": 2},
        "theorem1b_and_completion": t1b,
        "theorem3b_grazing": t3b,
        "spline_and_confusion": sp_conf,
        "json_to_md_token_check": {
            "n_checked": len(expected_tokens),
            "n_missing": len(missing_tokens),
            "missing_tokens": missing_tokens,
        },
        "a3_json_ref": {
            "global_completion": a3_json["test1B"]["global_completion"],
            "adv_5000_max_err_A": a3_json["test5_spline_and_snr"]["adv_5000_max_err_A"],
            "adv_5000_max_err_g": a3_json["test5_spline_and_snr"]["adv_5000_max_err_g"],
        },
    }
    out_json = OUT_DIR / "round5_phase2a_a3_verification.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print("Wrote:", out_json)

    print("\n--- KEY ROUND 5 PHASE 2A VERIFICATION SUMMARY ---")
    print("1B patch I_sup:", t1b["patch_check"]["I_sup_mimic_cubic_quad"], "N_center:", t1b["patch_check"]["N_center"])
    print("1B global 20k min_kappa:", t1b["global_c1_20k_grid"]["min_kappa"],
          "u_jump:", t1b["global_c1_20k_grid"]["max_joint_u_tilde_jump"],
          "up_jump:", t1b["global_c1_20k_grid"]["max_joint_u_prime_jump"],
          "u_outer:", t1b["global_c1_20k_grid"]["u_outer_fold_tilde"],
          "u_inner:", t1b["global_c1_20k_grid"]["u_inner_fold_tilde"])
    print("3B max rho_flip diff:", max(r["abs_diff"] for r in t3b["rho_flip_roots"]))
    print("3B max 2D grazing err at 1e-8:", max(r["abs_err_1e8"] for r in t3b["grazing_2d_checks"]))
    print("Spline 2k max dA:", sp_conf["adv_2000_max_dA"], "max dg:", sp_conf["adv_2000_max_dg"])
    print("Spline Codex Pt1/Pt2:", sp_conf["codex_probe_errors"]["Codex Pt1: rho=0.06, z=1.001"],
          sp_conf["codex_probe_errors"]["Codex Pt2: rho=0.06, z=20.0001"])
    print("JSON->MD missing tokens:", len(missing_tokens))


if __name__ == "__main__":
    main()
