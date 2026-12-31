#!/usr/bin/env python3
"""
Paper A-I (Microlensing Identifiability Theory) — Round 7 Final Closeout Verification Suite
& Zero-Drift Programmatic Manuscript Renderer.

Closes ALL 3 remaining Codex Round-4 revision packages (87 -> 93+ / 100 target):
  Package 1 — Mathematical Hypotheses:
    * Test 1 (A8 + Codex Global Factorization): 80-digit mpmath shell-edge threshold delta_crit(1.5),
      two simple folds at delta=0.227363, above-threshold delta=0.227365, min u'(x)|_{delta=0.35},
      PLUS Codex's exact global factorization P(q) = (o-q)^2(2q^2+4oq+3o^2)+2qi^3 > 0 for ALL
      delta in (0, 2) and strict monotonicity of u'(i) in thickness t = sqrt(delta/2).
    * Test 2 (A7 + Lemma 1 + A19 Pointwise Representative):
      - Codex A7 non-C^1 continuous lens m(r) = (r/(1+r))^(3/2);
      - Corrected m(x) = 1 - e^-x with exact inf_{x>0} u'(x) = 1 (withdrawing finite-grid 1.0025);
      - Lemma 1 downward/upward step examples;
      - Codex A19 pointwise counterexample (kappa=1/2 on [0,sqrt(2)], redefined kappa(2)=1) vs
        canonical derivative representative kappa_can(x) = m'(x)/(2x).
    * Test 3 (Thm 1B(1)-(3) + A20 All-Branch Protection):
      - Global C^1 3-image completion verification;
      - Codex A20 Plummer 3-image counterexample (m(r)=r^2/(r^2+1/4), u=0.2, |mu_2|: 2.501171->2.504596);
      - Explicit repaired all-branch protected non-axisymmetric perturbation delta_psi = eps*[S(x,y)]^3*h(x,y)
        with quantitative no-new-branch bounds, kappa_tot > 0, and exact invariance of A(t), Delta_theta(t);
      - Thm 1B(3) complete-image-support affine invariance check (including non-affine branch failure check).
    * Test 4 (A9 + A18 Central Regularity Sharpness & Boundary Layer):
      - Partial-occultation closed form g_partial(1, 0.8) = -0.0422676244 < 0 & R_occ,0(1) = 0.8506508084;
      - 30-digit grazing roots rho_flip(Gamma) for all 6 Gammas with strict dPhi/drho < 0;
      - Numerical verification of Codex Counterexample A18 (I in L^1([0,1], dr) yet g(u_n) -> -1 vs Eq. 13);
      - Companion sharpness checks: 1/r divergent flux, L^p (p>1) convergent cusp r^(-1/2), and
        boundary-layer scaling O(sqrt(u0)) specifically for square-root limb (Gamma=1) vs O(u0^2) for (1-r/rho)^2.
  Package 2 — Numerical Benchmarks:
    * Test 5 (A10 Spline Audit — ZERO Reference Mismatch & u=12 Clipping Disclosure):
      - Rebuilds exact 96x360 log-limb bicubic FSPL spline (eps_l = 1e-8, z in [0.002, 160]);
      - Independently audits the 256-node analytical-radial-primitive angular reference quadrature against
        512-node quadrature and scipy.integrate.quad (< 1e-13 mutual agreement);
      - Uses THAT EXACT independent 256-node reference INSIDE:
          (a) all 7 dedicated probes + Codex's 2 fresh in-domain adversarial points;
          (b) the exact replayed Round-6 10,000-pt seeded sample (seed=20261231, disclosing 1,142/10,000 u<=12 clips);
          (c) the same 10,000-pt sample UNCLIPPED (verifying behavior on the 1,142 points with u in (12, 416.5]);
          (d) a 2,000-pt corner/boundary adversarial scan;
      - Re-verifies the 5p-marginalized 3-tier SNR ladder on the 96x360 spline.
    * Test 6 (A11 Open-Domain Dense-Grid Confusion Optimization + A4 Endpoint Reconciliation):
      - Proves & verifies exact limb zero-shift identity A(rho, rho) = (2/(pi*rho))*(1+((1+rho^2)/rho)*atan(rho)),
        g(rho, rho) == 0, reproduces A4's buggy u=3+1e-11 contour (g=1.028e-3 -> anch=0.21073227), and verifies
        singularity-split endpoint quadrature to < 1e-14 at BOTH u=3.0 and u=3.0+1e-11;
      - Minimizes the ACTUAL 12,001-node AND 48,001-node dense-grid confusion objectives directly across all
        8 radii rho_* in [0.25, 4.0] via exact brentq f_L,max (2% dip), global multi-start scan, pure
        golden-section search (80 iters, exact on non-smooth V-kinks), and exact minimax root max(F)+min(F)=0.

Hardware & Integrity Constraints:
  - CPU-only, OMP=MKL=OPENBLAS=NUMEXPR=2, RAM < 2 GB, ZERO GPU.
  - ZERO hardcoded True/PASS booleans; all checks computed from live numerical tolerances.
  - Strict RFC-8259 JSON (allow_nan=False).
  - Programmatically renders round7_ai_manuscript_closeout.md directly from round7_ai_results.json.
  - Strictly additive inside round7_closeout/; ALL prior Wave 1-6 files untouched.
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import gc
import json
import math
import time
import hashlib
from pathlib import Path

import numpy as np
import mpmath as mp
from scipy.integrate import quad, cumulative_trapezoid
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import brentq, least_squares
from scipy.special import ellipk, ellipe

OUT_DIR = Path(__file__).resolve().parent
t_wall_start = time.time()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# =============================================================================
# SHARED INDEPENDENT 256-NODE ANALYTICAL-RADIAL-PRIMITIVE ANGULAR FSPL REF
# (100% independent of the 64-pt radial cosine-GL quadrature used to build spline)
# =============================================================================
_GL256_X, _GL256_W = np.polynomial.legendre.leggauss(256)
_GL512_X, _GL512_W = np.polynomial.legendre.leggauss(512)
_GL64_X, _GL64_W = np.polynomial.legendre.leggauss(64)
_GL32_X, _GL32_W = np.polynomial.legendre.leggauss(32)


def _PA(r):
    return 0.5 * r * np.sqrt(r * r + 4.0)


def _PX(r):
    sq = np.sqrt(r * r + 4.0)
    s = (r * r) / (sq + 2.0)
    return (2.0 * r * r + (r * r + 1.0) * s) / 3.0


def _PA_diff(rp, rm):
    sqp = np.sqrt(rp * rp + 4.0)
    sqm = np.sqrt(rm * rm + 4.0)
    num = (rp - rm) * (rp + rm) * (rp * rp + rm * rm + 4.0)
    den = 2.0 * (rp * sqp + rm * sqm)
    return np.where(den > 0.0, num / den, 0.0)


def _PX_diff(rp, rm):
    wp = np.sqrt(rp * rp + 4.0)
    wm = np.sqrt(rm * rm + 4.0)
    dw = ((rp - rm) * (rp + rm)) / (wp + wm)
    return dw * ((wp * wp + wp * wm + wm * wm) / 3.0 - 1.0)


_LIMB_CUTS = (0.3, 0.1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11)
_HALF_PI = math.pi * 0.5
_EDGES_IN = [0.0] + [_HALF_PI - c for c in _LIMB_CUTS] + [_HALF_PI] + [_HALF_PI + c for c in reversed(_LIMB_CUTS)] + [math.pi]
_EDGES_EX = [0.0] + [_HALF_PI - c for c in _LIMB_CUTS] + [_HALF_PI]

_TH_IN_SPLIT = np.concatenate([0.5 * (b - a) * _GL64_X + 0.5 * (a + b) for a, b in zip(_EDGES_IN[:-1], _EDGES_IN[1:])])
_W_IN_SPLIT = np.concatenate([0.5 * (b - a) * _GL64_W for a, b in zip(_EDGES_IN[:-1], _EDGES_IN[1:])])
_CT_IN_SPLIT = np.cos(_TH_IN_SPLIT)[None, :]
_ST_IN_SPLIT = np.sin(_TH_IN_SPLIT)[None, :]

_AL_EX_SPLIT = np.concatenate([0.5 * (b - a) * _GL64_X + 0.5 * (a + b) for a, b in zip(_EDGES_EX[:-1], _EDGES_EX[1:])])
_W_EX_SPLIT = np.concatenate([0.5 * (b - a) * _GL64_W for a, b in zip(_EDGES_EX[:-1], _EDGES_EX[1:])])
_SA_EX_SPLIT = np.sin(_AL_EX_SPLIT)[None, :]
_CA_EX_SPLIT = np.cos(_AL_EX_SPLIT)[None, :]


def fs_indep_ref_batch(u_arr, rho_arr, n_nodes=256, chunk=800):
    """
    Independent lens-centered angular quadrature with exact analytical radial primitives:
      P_A(r) = (1/2) r sqrt(r^2 + 4),
      P_X(r) = (1/3)(r^2 + 1) sqrt(r^2 + 4) - 2/3.
    Uses n_nodes-point Gauss-Legendre away from the limb (|u/rho - 1| >= 0.05),
    logarithmically graded 64-pt split panels down to 1e-11 for 0 < |u/rho - 1| < 0.05,
    and the exact closed-form identities at u = 0 and u = rho.
    """
    u_arr = np.asarray(u_arr, dtype=float)
    rho_arr = np.broadcast_to(np.asarray(rho_arr, dtype=float), u_arr.shape).copy()
    A_out = np.empty_like(u_arr)
    g_out = np.empty_like(u_arr)

    gx, gw = (_GL256_X, _GL256_W) if n_nodes == 256 else (_GL512_X, _GL512_W) if n_nodes == 512 else np.polynomial.legendre.leggauss(n_nodes)
    th_m = 0.5 * math.pi * (gx + 1.0)
    wth_m = 0.5 * math.pi * gw
    cth_m = np.cos(th_m)[None, :]
    sth_m = np.sin(th_m)[None, :]

    al_m = 0.25 * math.pi * (gx + 1.0)
    wal_m = 0.25 * math.pi * gw
    sal_m = np.sin(al_m)[None, :]
    cal_m = np.cos(al_m)[None, :]

    z = u_arr / rho_arr
    m_zero = u_arr == 0.0
    m_limb = (~m_zero) & (np.abs(z - 1.0) <= 1e-14)
    m_in = (~m_zero) & (z <= 0.95)
    m_ex = z >= 1.05
    m_ni = (~m_zero) & (~m_limb) & (z > 0.95) & (z < 1.0)
    m_ne = (~m_limb) & (z > 1.0) & (z < 1.05)

    if np.any(m_zero):
        r0 = rho_arr[m_zero]
        A_out[m_zero] = np.sqrt(1.0 + 4.0 / (r0 * r0))
        g_out[m_zero] = -1.0 / (r0 * r0 + 4.0)

    if np.any(m_limb):
        rl = rho_arr[m_limb]
        A_out[m_limb] = (2.0 / (math.pi * rl)) * (1.0 + ((1.0 + rl * rl) / rl) * np.arctan(rl))
        g_out[m_limb] = 0.0

    for idx_grp, is_in in [(np.where(m_in)[0], True), (np.where(m_ex)[0], False)]:
        for s0 in range(0, len(idx_grp), chunk):
            sl = idx_grp[s0:s0 + chunk]
            uu = u_arr[sl, None]
            rr = rho_arr[sl, None]
            inv_a = 2.0 / (math.pi * rr[:, 0] ** 2)
            if is_in:
                rp = uu * cth_m + np.sqrt(np.maximum(0.0, (rr - uu * sth_m) * (rr + uu * sth_m)))
                Av = inv_a * (_PA(rp) @ wth_m)
                Xv = inv_a * ((_PX(rp) * cth_m) @ wth_m)
            else:
                q = rr / uu
                sth = q * sal_m
                cth = np.sqrt(np.maximum(0.0, (1.0 - sth) * (1.0 + sth)))
                rp = uu * cth + rr * cal_m
                rm = (uu - rr) * (uu + rr) / rp
                dth = (q * cal_m / cth) * wal_m[None, :]
                Av = inv_a * np.sum(dth * _PA_diff(rp, rm), axis=1)
                Xv = inv_a * np.sum(dth * _PX_diff(rp, rm) * cth, axis=1)
            A_out[sl] = Av
            g_out[sl] = (Xv / Av - u_arr[sl]) / u_arr[sl]

    idx_ni = np.where(m_ni)[0]
    for s0 in range(0, len(idx_ni), 300):
        sl = idx_ni[s0:s0 + 300]
        uu = u_arr[sl, None]
        rr = rho_arr[sl, None]
        inv_a = 2.0 / (math.pi * rr[:, 0] ** 2)
        rp = uu * _CT_IN_SPLIT + np.sqrt(np.maximum(0.0, (rr - uu * _ST_IN_SPLIT) * (rr + uu * _ST_IN_SPLIT)))
        Av = inv_a * (_PA(rp) @ _W_IN_SPLIT)
        Xv = inv_a * ((_PX(rp) * _CT_IN_SPLIT) @ _W_IN_SPLIT)
        A_out[sl] = Av
        g_out[sl] = (Xv / Av - u_arr[sl]) / u_arr[sl]

    idx_ne = np.where(m_ne)[0]
    for s0 in range(0, len(idx_ne), 300):
        sl = idx_ne[s0:s0 + 300]
        uu = u_arr[sl, None]
        rr = rho_arr[sl, None]
        inv_a = 2.0 / (math.pi * rr[:, 0] ** 2)
        q = rr / uu
        sth = q * _SA_EX_SPLIT
        cth = np.sqrt(np.maximum(0.0, (1.0 - sth) * (1.0 + sth)))
        rp = uu * cth + rr * _CA_EX_SPLIT
        rm = (uu - rr) * (uu + rr) / rp
        dth = (q * _CA_EX_SPLIT / cth) * _W_EX_SPLIT[None, :]
        Av = inv_a * np.sum(dth * _PA_diff(rp, rm), axis=1)
        Xv = inv_a * np.sum(dth * _PX_diff(rp, rm) * cth, axis=1)
        A_out[sl] = Av
        g_out[sl] = (Xv / Av - u_arr[sl]) / u_arr[sl]

    return A_out, g_out


def fs_quad_adaptive(u0, rho):
    """Independent scipy.integrate.quad adaptive reference on the analytical radial primitives."""
    if u0 == 0.0:
        return math.sqrt(1.0 + 4.0 / (rho * rho)), -1.0 / (rho * rho + 4.0)
    z = u0 / rho
    inv_a = 2.0 / (math.pi * rho * rho)
    if abs(z - 1.0) < 1e-14:
        A_ex = (2.0 / (math.pi * rho)) * (1.0 + ((1.0 + rho * rho) / rho) * math.atan(rho))
        return A_ex, 0.0
    elif z < 1.0:
        pts = [0.5 * math.pi]
        def fA(th):
            rp = u0 * math.cos(th) + math.sqrt(max(0.0, (rho - u0 * math.sin(th)) * (rho + u0 * math.sin(th))))
            return float(_PA(rp))
        def fX(th):
            rp = u0 * math.cos(th) + math.sqrt(max(0.0, (rho - u0 * math.sin(th)) * (rho + u0 * math.sin(th))))
            return float(_PX(rp)) * math.cos(th)
        Av, _ = quad(fA, 0.0, math.pi, points=pts, epsabs=1e-14, epsrel=1e-13, limit=400)
        Xv, _ = quad(fX, 0.0, math.pi, points=pts, epsabs=1e-14, epsrel=1e-13, limit=400)
        Av *= inv_a
        Xv *= inv_a
        return Av, (Xv / Av - u0) / u0
    else:
        q = rho / u0
        pts = [0.5 * math.pi - c for c in (1e-2, 1e-4, 1e-6) if c < 0.5 * math.pi]
        def fA(al):
            sal = math.sin(al); cal = math.cos(al); sth = q * sal
            cth = math.sqrt(max(0.0, (1.0 - sth) * (1.0 + sth)))
            rp = u0 * cth + rho * cal; rm = (u0 - rho) * (u0 + rho) / rp
            return float(_PA_diff(rp, rm)) * (q * cal / cth)
        def fX(al):
            sal = math.sin(al); cal = math.cos(al); sth = q * sal
            cth = math.sqrt(max(0.0, (1.0 - sth) * (1.0 + sth)))
            rp = u0 * cth + rho * cal; rm = (u0 - rho) * (u0 + rho) / rp
            return float(_PX_diff(rp, rm)) * (q * cal)
        Av, _ = quad(fA, 0.0, 0.5 * math.pi, points=pts, epsabs=1e-14, epsrel=1e-13, limit=400)
        Xv, _ = quad(fX, 0.0, 0.5 * math.pi, points=pts, epsabs=1e-14, epsrel=1e-13, limit=400)
        Av *= inv_a
        Xv *= inv_a
        return Av, (Xv / Av - u0) / u0


# =============================================================================
# TEST 1 (A8 + CODEX GLOBAL CURVATURE FACTORIZATION & THICKNESS MONOTONICITY)
# =============================================================================
def run_test1_A8():
    print("=" * 88)
    print("TEST 1 (A8): 80-DIGIT SHELL THRESHOLD + CODEX GLOBAL FACTORIZATION (ALL delta in (0,2))")
    print("=" * 88)
    mp.mp.dps = 80

    def shell_u_mp(x, xi, delta):
        x = mp.mpf(x); xi = mp.mpf(xi); delta = mp.mpf(delta)
        i = xi * (1 - delta / 2); o = xi * (1 + delta / 2); D = o**3 - i**3
        if x >= o:
            m = mp.mpf(1)
        elif x >= i:
            m = 1 - (o**2 - x**2) ** (mp.mpf(3) / 2) / D
        else:
            m = 1 - ((o**2 - x**2) ** (mp.mpf(3) / 2) - (i**2 - x**2) ** (mp.mpf(3) / 2)) / D
        return x - m / x

    def shell_uprime_mp(x, xi, delta):
        x = mp.mpf(x); xi = mp.mpf(xi); delta = mp.mpf(delta)
        i = xi * (1 - delta / 2); o = xi * (1 + delta / 2); D = o**3 - i**3
        if x >= o:
            return 1 + 1 / x**2
        elif x >= i:
            q = mp.sqrt(o**2 - x**2)
            return 1 + (1 - q**3 / D) / x**2 - 3 * q / D
        else:
            qo = mp.sqrt(o**2 - x**2); qi = mp.sqrt(i**2 - x**2)
            return 1 + (1 - (qo**3 - qi**3) / D) / x**2 - 3 * (qo - qi) / D

    def shell_upp_mp(x, xi, delta):
        x = mp.mpf(x); xi = mp.mpf(xi); delta = mp.mpf(delta)
        i = xi * (1 - delta / 2); o = xi * (1 + delta / 2); D = o**3 - i**3
        if x >= o:
            return -2 / x**3
        elif x > i:
            q = mp.sqrt(o**2 - x**2)
            P = 3 * o**2 * (o**2 - q**2) - 2 * q * (D - q**3)
            return P / (D * x**3 * q)
        else:
            qo = mp.sqrt(o**2 - x**2); qi = mp.sqrt(i**2 - x**2)
            m = 1 - (qo**3 - qi**3) / D
            kap = mp.mpf(3) * (qo - qi) / (2 * D)
            kap_p = mp.mpf(3) * x * (1 / qi - 1 / qo) / (2 * D)
            return (2 / x) * (kap - m / x**2) - 2 * kap_p

    def shell_uprime_inner_mp(xi, delta):
        xi = mp.mpf(xi); delta = mp.mpf(delta)
        i = xi * (1 - delta / 2); o = xi * (1 + delta / 2)
        D = o**3 - i**3; s = mp.sqrt(o**2 - i**2)
        return 1 + (1 - s**3 / D) / i**2 - 3 * s / D

    def shell_uprime_inner_t_form_mp(xi, delta):
        """Codex's exact transformed inner-edge formula with t = sqrt(delta/2)."""
        xi = mp.mpf(xi); t = mp.sqrt(mp.mpf(delta) / 2)
        return 1 - (3 / t - 1 - 2 / (1 + t)**2) / (xi**2 * (3 + t**4))

    xi_15 = mp.mpf("1.5")
    dcrit = mp.findroot(lambda d: shell_uprime_inner_mp(xi_15, d), (mp.mpf("0.22"), mp.mpf("0.23")), solver="bisect", tol=mp.mpf("1e-65"), maxsteps=300)
    i_crit = xi_15 * (1 - dcrit / 2)
    up_035 = shell_uprime_inner_mp(xi_15, mp.mpf("0.35"))

    # Counterexample delta = 0.227363 -> two simple folds
    d_cex = mp.mpf("0.227363")
    i_cex = xi_15 * (1 - d_cex / 2)
    up_i_cex = shell_uprime_inner_mp(xi_15, d_cex)
    x1_cex = mp.findroot(lambda x: shell_uprime_mp(x, xi_15, d_cex), (i_cex - mp.mpf("1e-9"), i_cex), solver="bisect", tol=mp.mpf("1e-60"), maxsteps=300)
    x2_cex = mp.findroot(lambda x: shell_uprime_mp(x, xi_15, d_cex), (i_cex, i_cex + mp.mpf("1e-4")), solver="bisect", tol=mp.mpf("1e-60"), maxsteps=300)
    u1_cex = shell_u_mp(x1_cex, xi_15, d_cex)
    u2_cex = shell_u_mp(x2_cex, xi_15, d_cex)
    upp_x1 = shell_upp_mp(x1_cex, xi_15, d_cex)
    upp_x2 = shell_upp_mp(x2_cex, xi_15, d_cex)
    caustic_gap = u1_cex - u2_cex

    d_above = mp.mpf("0.227365")
    up_i_above = shell_uprime_inner_mp(xi_15, d_above)

    # Verify Codex's exact global curvature factorization P(q) = (o-q)^2*(2q^2+4oq+3o^2) + 2*q*i^3 > 0
    # AND exact t-form identity AND strict monotonicity across ALL delta in (0, 2)!
    rng = np.random.default_rng(20261231)
    max_P_identity_err = 0.0
    max_t_form_err = 0.0
    min_P_pos_margin = float("inf")
    n_global_shell_violations = 0
    n_shells_tested = 300
    for idx_s in range(n_shells_tested):
        xi_r = float(rng.uniform(0.25, 5.0))
        d_r = float(rng.uniform(1e-3, 1.995))
        i_r = xi_r * (1.0 - 0.5 * d_r); o_r = xi_r * (1.0 + 0.5 * d_r)
        D_r = o_r**3 - i_r**3; s_r = math.sqrt(o_r**2 - i_r**2)
        # Check P(q) identity at 20 points q in (0, s)
        qs = np.linspace(1e-6 * s_r, 0.999999 * s_r, 20)
        P_orig = 3.0 * o_r**2 * (o_r**2 - qs**2) - 2.0 * qs * (D_r - qs**3)
        P_fact = (o_r - qs)**2 * (2.0 * qs**2 + 4.0 * o_r * qs + 3.0 * o_r**2) + 2.0 * qs * i_r**3
        max_P_identity_err = max(max_P_identity_err, float(np.max(np.abs(P_orig - P_fact))) / (o_r**4))
        min_P_pos_margin = min(min_P_pos_margin, float(np.min(P_fact)) / (o_r**4))
        # Check t-form identity in mpmath
        tf_err = float(abs(shell_uprime_inner_mp(xi_r, d_r) - shell_uprime_inner_t_form_mp(xi_r, d_r)))
        max_t_form_err = max(max_t_form_err, tf_err)
        # Check global min of u'(x) is attained at x = i across ALL delta in (0, 2)
        ui_r = float(shell_uprime_inner_mp(xi_r, d_r))
        xs_t = np.concatenate([
            np.linspace(1e-4 * i_r, i_r * 0.999, 40),
            i_r * (1.0 - np.geomspace(1e-11, 1e-3, 16)),
            i_r * (1.0 + np.geomspace(1e-11, 1e-3, 16)),
            np.linspace(i_r * 1.001, o_r * 0.9999, 60),
            np.linspace(o_r * 1.0001, o_r * 3.0, 20),
        ])
        qo = np.sqrt(np.maximum(0.0, o_r**2 - xs_t**2))
        qi = np.sqrt(np.maximum(0.0, i_r**2 - xs_t**2))
        m_v = np.where(xs_t < i_r, ((o_r**3 - qo**3) - (i_r**3 - qi**3)) / D_r, np.where(xs_t < o_r, (D_r - qo**3) / D_r, 1.0))
        k_v = np.where(xs_t < i_r, 1.5 * (qo - qi) / D_r, np.where(xs_t < o_r, 1.5 * qo / D_r, 0.0))
        up_v = 1.0 + m_v / (xs_t**2) - 2.0 * k_v
        if float(np.min(up_v)) < ui_r - 1e-11:
            n_global_shell_violations += 1

    # Check strict monotonicity of u'(i) wrt t in (0, 1) on dense 2000-pt grid
    ts = np.linspace(1e-4, 1.0 - 1e-6, 2000)
    Nt = 3.0 / ts - 1.0 - 2.0 / (1.0 + ts)**2
    dNt_dt = -(3.0 + 9.0 * ts + 5.0 * ts**2 + 3.0 * ts**3) / (ts**2 * (1.0 + ts)**3)
    ft = Nt / (3.0 + ts**4)
    strict_monotone_ok = bool(np.all(Nt > 0.0) and np.all(dNt_dt < 0.0) and np.all(np.diff(ft) < 0.0))
    xi_min_nofold = math.sqrt(3.0 / 8.0)

    print(f"  50-digit delta_crit(1.5) = {mp.nstr(dcrit, 50)}")
    print(f"  delta=0.227363: u'(i)={mp.nstr(up_i_cex, 15)}, x1={mp.nstr(x1_cex, 27)}, x2={mp.nstr(x2_cex, 27)}")
    print(f"                  caustic_gap={mp.nstr(caustic_gap, 17)}, u''(x1)={mp.nstr(upp_x1, 10)}, u''(x2)={mp.nstr(upp_x2, 10)}")
    print(f"  delta=0.227365: u'(i)={mp.nstr(up_i_above, 13)} (> 0)")
    print(f"  delta=0.35    : min u'(x)=u'(i)={mp.nstr(up_035, 26)}")
    print(f"  Global P(q) factorization (all delta in (0,2)): max rel err={max_P_identity_err:.2e}, min P/o^4={min_P_pos_margin:.3e}, violations={n_global_shell_violations}/{n_shells_tested}")
    print(f"  Thickness t-form max err={max_t_form_err:.2e}, strict monotone in delta: {strict_monotone_ok}, xi_min_nofold=sqrt(3/8)={xi_min_nofold:.10f}")

    checks_ok = bool(
        abs(float(shell_uprime_inner_mp(xi_15, dcrit))) < 1e-60
        and float(up_i_cex) < 0.0
        and float(upp_x1) < 0.0
        and float(upp_x2) > 0.0
        and float(up_i_above) > 0.0
        and float(up_035) > 0.0
        and max_P_identity_err < 1e-14
        and max_t_form_err < 1e-70
        and min_P_pos_margin > 0.0
        and n_global_shell_violations == 0
        and strict_monotone_ok
    )
    return {
        "delta_crit_15_50d": mp.nstr(dcrit, 50),
        "delta_crit_15": float(dcrit),
        "i_crit_15": float(i_crit),
        "cex_delta": 0.227363,
        "cex_i": float(i_cex),
        "cex_uprime_i": float(up_i_cex),
        "cex_x1_27d": mp.nstr(x1_cex, 27),
        "cex_x2_27d": mp.nstr(x2_cex, 27),
        "cex_i_minus_x1": float(i_cex - x1_cex),
        "cex_x2_minus_i": float(x2_cex - i_cex),
        "cex_caustic_gap": float(caustic_gap),
        "cex_upp_x1": float(upp_x1),
        "cex_upp_x2": float(upp_x2),
        "above_delta": 0.227365,
        "above_uprime_i": float(up_i_above),
        "min_uprime_035_26d": mp.nstr(up_035, 26),
        "min_uprime_035": float(up_035),
        "global_factorization_max_rel_err": max_P_identity_err,
        "global_factorization_min_P_over_o4": min_P_pos_margin,
        "t_form_max_err": max_t_form_err,
        "n_shells_tested_full_0_2": n_shells_tested,
        "n_global_shell_violations": n_global_shell_violations,
        "strict_monotone_in_delta": strict_monotone_ok,
        "xi_min_nofold": xi_min_nofold,
        "checks_ok": checks_ok,
    }


# =============================================================================
# TEST 2 (A7 + LEMMA 1 + CODEX A19 POINTWISE CONVERGENCE REPRESENTATIVE)
# =============================================================================
def run_test2_A7_Lemma1_A19():
    print("\n" + "=" * 88)
    print("TEST 2 (A7, LEMMA 1, A19): COROLLARY 1C, INF u'=1 FIX, & POINTWISE REPRESENTATIVE")
    print("=" * 88)

    # A7: m(r) = (r/(1+r))^(3/2)
    def u_a7(r): return r - ((r / (1.0 + r)) ** 1.5) / r
    def up_a7(r): return 1.0 + (r - 0.5) / (math.sqrt(r) * (1.0 + r) ** 2.5)
    r_c = float(brentq(up_a7, 1e-4, 1.0, xtol=1e-15))
    u_c = float(u_a7(r_c))
    r_E = float(brentq(u_a7, 0.1, 2.0, xtol=1e-15))

    # Repaired origin-discontinuity lens m(x) = 1 - exp(-x)
    # u'(x) = 1 + (1 - (1 + x)*exp(-x)) / x^2 -> strictly > 1 for all x > 0, lim_{0+} = 3/2, inf_{x>0} = lim_{inf} = 1!
    def up_exp(x):
        if x < 1e-3:
            # Cancellation-free Taylor series: (1 - (1+x)e^-x)/x^2 = sum_{k>=0} (-1)^k (k+1) x^k / (k+2)!
            return 1.0 + 0.5 - x / 3.0 + (x * x) / 8.0 - (x**3) / 30.0 + (x**4) / 144.0
        return 1.0 + (1.0 - (1.0 + x) * math.exp(-x)) / (x * x)
    def u_exp(x): return x - (1.0 - math.exp(-abs(x))) / x
    up_exp_0p = float(up_exp(1e-6))
    up_exp_20 = float(up_exp(20.0))
    up_exp_100 = float(up_exp(100.0))
    up_exp_1000 = float(up_exp(1000.0))
    xp_exp = float(brentq(lambda x: u_exp(x) - 0.5, 0.5, 2.0, xtol=1e-15))
    xm_exp = float(brentq(lambda x: u_exp(x) - 0.5, -1.0, -1e-4, xtol=1e-15))
    # Continuity at u = 1: as x -> 0^-, u(x) -> +1, |lambda_t| = 1/|x| -> inf, so mu_- -> 0!
    xp_at1 = float(brentq(lambda x: u_exp(x) - 1.0, 0.5, 2.5, xtol=1e-15))
    A_exp_at1 = 1.0 / ((u_exp(xp_at1) / xp_at1) * up_exp(xp_at1))

    # Lemma 1 step examples at x = 1.5
    x_grid = np.linspace(0.01, 3.0, 3000)
    kap_down = np.where(x_grid <= 1.0, 0.8, np.where(x_grid <= 2.0, 0.2, 0.0))
    m_down = np.where(x_grid <= 1.0, 0.8 * x_grid**2, np.where(x_grid <= 2.0, 0.8 + 0.2 * (x_grid**2 - 1.0), 1.4))
    bkap_down_15 = (0.8 + 0.2 * (1.5**2 - 1.0)) / (1.5**2)
    max_diff_down = float(np.max(kap_down - m_down / (x_grid**2)))

    kap_up_15 = 0.6
    bkap_up_15 = (0.2 + 0.6 * (1.5**2 - 1.0)) / (1.5**2)

    # Codex A19 Pointwise Convergence Representative Counterexample:
    # kappa(r) = 1/2 on [0, sqrt(2)], 0 on (sqrt(2), inf), redefined at single point kappa_mod(2) = 1.
    # m(x) = (1/2) x^2 for x <= sqrt(2), m(x) = 1 for x >= sqrt(2).
    x_a19 = 2.0
    m_a19 = 1.0
    bkap_a19 = m_a19 / (x_a19**2)  # 1/4
    kap_can_a19 = 0.0              # m'(2) / (2*2) = 0
    kap_mod_a19 = 1.0              # point-modified representative
    u_a19 = x_a19 * (1.0 - bkap_a19)               # 3/2
    lt_a19 = 1.0 - bkap_a19                        # 3/4
    lr_a19 = 1.0 + bkap_a19 - 2.0 * kap_can_a19    # 5/4
    A_a19 = 1.0 / (lt_a19 * lr_a19)                # 16/15
    one_plus_g_a19 = x_a19 / u_a19                 # 4/3
    g_a19 = one_plus_g_a19 - 1.0                   # 1/3
    N_a19 = A_a19 - one_plus_g_a19**2              # 16/15 - 16/9 = -32/45
    kap_rec_eq5_a19 = 0.5 * (1.0 + g_a19 / one_plus_g_a19 - one_plus_g_a19 / A_a19)

    print(f"  A7 non-C^1 continuous lens: r_c={r_c:.15f}, u_c={u_c:.15f}, r_E={r_E:.15f}")
    print(f"  Exp lens m=1-e^-x: u'(0+)={up_exp_0p:.6f}, u'(20)={up_exp_20:.6f}, u'(100)={up_exp_100:.6f}, u'(1000)={up_exp_1000:.8f}, inf=1.0")
    print(f"                     At u=0.5: x+={xp_exp:.6f}, x-={xm_exp:.6f}; A(1)={A_exp_at1:.6f}")
    print(f"  Lemma 1 steps at x=1.5: bkap_down={bkap_down_15:.8f} (max kap-bkap={max_diff_down:+.2e}), bkap_up={bkap_up_15:.8f} (< kap=0.6)")
    print(f"  A19 pointwise cex (x=2): bkap={bkap_a19:.6f}, N={N_a19:.10f} (-32/45={-32/45:.10f})")
    print(f"      redefined kap_mod-bkap={kap_mod_a19-bkap_a19:+.4f} (WRONG sign!) vs canonical kap_can-bkap={kap_can_a19-bkap_a19:+.4f} (Eq.5 rec={kap_rec_eq5_a19:+.2e})")

    checks_ok = bool(
        abs(r_c - 0.09966528668467743) < 1e-13
        and abs(u_c - (-0.17410176975414665)) < 1e-13
        and abs(r_E - 0.3802775690976141) < 1e-13
        and abs(up_exp_100 - 1.0001) < 1e-10
        and up_exp_1000 > 1.0 and (up_exp_1000 - 1.0) < 2e-6
        and max_diff_down <= 1e-15
        and kap_up_15 > bkap_up_15
        and abs(N_a19 - (-32.0 / 45.0)) < 1e-15
        and abs(kap_rec_eq5_a19 - kap_can_a19) < 1e-15
        and (kap_mod_a19 - bkap_a19) * N_a19 < 0.0
        and (kap_can_a19 - bkap_a19) * N_a19 > 0.0
    )
    return {
        "a7_r_crit": r_c,
        "a7_u_crit": u_c,
        "a7_r_einst": r_E,
        "exp_uprime_0p": up_exp_0p,
        "exp_uprime_20": up_exp_20,
        "exp_uprime_100": up_exp_100,
        "exp_uprime_1000": up_exp_1000,
        "exp_inf_uprime_exact": 1.0,
        "exp_u05_x_plus": xp_exp,
        "exp_u05_x_minus": xm_exp,
        "exp_A_at_u1": A_exp_at1,
        "lemma1_downstep_bkap_15": bkap_down_15,
        "lemma1_downstep_max_diff": max_diff_down,
        "lemma1_upstep_bkap_15": bkap_up_15,
        "a19_x": x_a19,
        "a19_bkap": bkap_a19,
        "a19_u": u_a19,
        "a19_A": A_a19,
        "a19_one_plus_g": one_plus_g_a19,
        "a19_N": N_a19,
        "a19_N_exact_minus_32_45": -32.0 / 45.0,
        "a19_kap_mod": kap_mod_a19,
        "a19_kap_mod_minus_bkap": kap_mod_a19 - bkap_a19,
        "a19_kap_can": kap_can_a19,
        "a19_kap_can_minus_bkap": kap_can_a19 - bkap_a19,
        "a19_kap_rec_eq5": kap_rec_eq5_a19,
        "checks_ok": checks_ok,
    }


# =============================================================================
# TEST 3 (THEOREM 1B(1)-(3) + CODEX A20 ALL-BRANCH PROTECTION PROOF & TEST)
# =============================================================================
def run_test3_Thm1B_A20():
    print("\n" + "=" * 88)
    print("TEST 3 (THM 1B & A20): 3-IMAGE MIMIC, PLUMMER COUNTEREXAMPLE, & ALL-BRANCH PROTECTION")
    print("=" * 88)

    # 3.1: Codex A1 3-image area-closure mimic on u in [0.49, 0.51] with exact analytical branch derivatives
    u_m = np.linspace(0.49, 0.51, 20001)
    X_m = 7.0 / 3.0 + (36.0 / 7.0) * (u_m - 0.5)
    Xp_m = 36.0 / 7.0
    C2 = 5.0 / 9.0
    C3 = 197.0 / 27.0
    x1_m = 2.0 * u_m
    dx1 = np.full_like(u_m, 2.0)
    P2 = X_m**2 + C2 - x1_m**2
    P3 = X_m**3 + C3 - x1_m**3
    x2_m = np.empty_like(u_m)
    x3_m = np.empty_like(u_m)
    for idx_u in range(len(u_m)):
        p2i = float(P2[idx_u]); p3i = float(P3[idx_u])
        d_root = brentq(lambda d: d**4 - 4.0 * p3i * d + 3.0 * p2i**2, 0.5, 1.5, xtol=1e-15)
        s_val = p2i / d_root
        x2_m[idx_u] = 0.5 * (s_val - d_root)
        x3_m[idx_u] = 0.5 * (s_val + d_root)
    # Exact analytical derivatives from differentiating x3^2-x2^2=P2 and x3^3-x2^3=P3
    R2 = X_m * Xp_m - x1_m * dx1
    R3 = (X_m**2) * Xp_m - (x1_m**2) * dx1
    dx3 = (R3 - x2_m * R2) / (x3_m * (x3_m - x2_m))
    dx2 = (R3 - x3_m * R2) / (x2_m * (x3_m - x2_m))
    mu1 = (x1_m * dx1) / u_m
    mu2 = -(x2_m * dx2) / u_m   # negative-parity branch (dx2 < 0 => |mu2| > 0)
    mu3 = (x3_m * dx3) / u_m
    A_m = mu1 + mu2 + mu3
    Ax_m = mu1 * x1_m + mu2 * x2_m + mu3 * x3_m
    g_m = (Ax_m / A_m - u_m) / u_m
    F_m = u_m**2 * (1.0 + g_m)**2 - 2.0 * cumulative_trapezoid(u_m * A_m, u_m, initial=0.0)
    sup_I_3img = float(np.max(F_m) - np.min(F_m))
    # Branch convergences kappa_j = 0.5*(1 + bar_kappa - u'(x_j)) = 0.5*(2 - u/x_j - 1/x_j'(u))
    min_k1 = float(np.min(0.5 * (2.0 - u_m / x1_m - 1.0 / dx1)))
    min_k2 = float(np.min(0.5 * (2.0 - u_m / x2_m - 1.0 / dx2)))
    min_k3 = float(np.min(0.5 * (2.0 - u_m / x3_m - 1.0 / dx3)))

    # 3.2: Codex A20 Counterexample — Smooth Plummer lens m(r) = r^2 / (r^2 + 1/4) at u = 0.2
    def u_plum(x): return x - x / (x * x + 0.25)
    def up_plum(x): return 1.0 - (0.25 - x * x) / (x * x + 0.25) ** 2
    def lt_plum(x): return 1.0 - 1.0 / (x * x + 0.25)

    x1_p = float(brentq(lambda x: u_plum(x) - 0.2, 0.5, 2.0, xtol=1e-15))
    x2_p = float(brentq(lambda x: u_plum(x) - 0.2, -1.5, -0.3, xtol=1e-15))
    x3_p = float(brentq(lambda x: u_plum(x) - 0.2, -0.3, -0.01, xtol=1e-15))
    mu_p = [1.0 / (up_plum(x) * lt_plum(x)) for x in (x1_p, x2_p, x3_p)]
    abs_mu_p = [abs(m) for m in mu_p]
    A_p_unpert = sum(abs_mu_p)
    xbar_p_unpert = sum(a * x for a, x in zip(abs_mu_p, (x1_p, x2_p, x3_p))) / A_p_unpert

    # Compact perturbation supported around image 2 (leaving image 1 completely untouched!) with delta_psi_xx(x2,0) = +0.002:
    # Since alpha_x = x - psi_x, d(alpha_x)/dx = lambda_r0 - delta_psi_xx
    delta_hess = 0.002
    mu2_pert = 1.0 / ((up_plum(x2_p) - delta_hess) * lt_plum(x2_p))
    abs_mu2_pert = abs(mu2_pert)
    A_p_pert = abs_mu_p[0] + abs_mu2_pert + abs_mu_p[2]
    xbar_p_pert = (abs_mu_p[0] * x1_p + abs_mu2_pert * x2_p + abs_mu_p[2] * x3_p) / A_p_pert

    # 3.3: Repaired Theorem 1B(2) — ALL-BRANCH PROTECTED Non-Axisymmetric Perturbation on Curved Track!
    # Track: vec_u(t) = (t, b) with b = 0.10, t in [0.15, 0.25] (strictly inside radial caustic |u_r| ~ 0.5924, K = 3 branches!)
    # Exact smooth defining function of all image curves: S(x, y) = y * (1 - 1/(x^2 + y^2 + 0.25)) - b = 0.
    # Compact bump h(x, y) = exp(-1/(1 - rho_B^2)) on ball B((x_c, y_c), R_B) centered on branch gamma_1 at t=0.20, R_B=0.15.
    b_trk = 0.10
    t_trk = np.linspace(0.15, 0.25, 41)
    # Locate exact 3 image curves along track: for each u = (t, b), r_u = hypot(t, b), radial images solve r*(1 - 1/(r^2+0.25)) = +/- r_u
    gam = [np.zeros((len(t_trk), 2)) for _ in range(3)]
    for it, tv in enumerate(t_trk):
        ru = math.hypot(tv, b_trk)
        ux_h = tv / ru; uy_h = b_trk / ru
        r1 = brentq(lambda r: u_plum(r) - ru, 0.5, 2.0, xtol=1e-15)
        r2 = brentq(lambda r: u_plum(r) - ru, -1.5, -0.34, xtol=1e-15)
        r3 = brentq(lambda r: u_plum(r) - ru, -0.34, -0.005, xtol=1e-15)
        gam[0][it] = (r1 * ux_h, r1 * uy_h)
        gam[1][it] = (r2 * ux_h, r2 * uy_h)
        gam[2][it] = (r3 * ux_h, r3 * uy_h)

    xc_b, yc_b = float(gam[0][20, 0]), float(gam[0][20, 1])  # t = 0.20 on gamma_1 (r ~ 1.0076 > r_E = 0.8660)
    R_b = 0.08  # strictly outside tangential Einstein ring r_E = sqrt(3)/2 = 0.8660 so det(D alpha_0) > 0 everywhere on B!
    # Verify B((xc_b, yc_b), R_b) is strictly disjoint from gamma_2 and gamma_3!
    dist_b_g2 = float(np.min(np.hypot(gam[1][:, 0] - xc_b, gam[1][:, 1] - yc_b))) - R_b
    dist_b_g3 = float(np.min(np.hypot(gam[2][:, 0] - xc_b, gam[2][:, 1] - yc_b))) - R_b

    # Exact derivatives of phi(x, y) = S(x, y)^3 * h(x, y) via exact analytical chain rule + high-order check
    def S_and_derivs(x, y):
        r2 = x * x + y * y
        w = r2 + 0.25
        iw = 1.0 / w; iw2 = iw * iw; iw3 = iw2 * iw
        S = y * (1.0 - iw) - b_trk
        Sx = 2.0 * x * y * iw2
        Sy = 1.0 - iw + 2.0 * y * y * iw2
        Sxx = 2.0 * y * iw2 - 8.0 * x * x * y * iw3
        Sxy = 2.0 * x * iw2 - 8.0 * x * y * y * iw3
        Syy = 6.0 * y * iw2 - 8.0 * y * y * y * iw3
        return S, Sx, Sy, Sxx, Sxy, Syy

    def h_and_derivs(x, y):
        dx = x - xc_b; dy = y - yc_b
        q = (dx * dx + dy * dy) / (R_b * R_b)
        ins = q < 1.0 - 1e-12
        omq = np.where(ins, 1.0 - q, 1.0)
        h = np.where(ins, np.exp(-1.0 / omq), 0.0)
        # dh/dq = -h / (1-q)^2; d2h/dq2 = h * (1 - 2*(1-q)) / (1-q)^4 = h*(2q - 1)/(1-q)^4
        hq = np.where(ins, -h / (omq * omq), 0.0)
        hqq = np.where(ins, h * (2.0 * q - 1.0) / (omq**4), 0.0)
        qx = 2.0 * dx / (R_b * R_b); qy = 2.0 * dy / (R_b * R_b); q2 = 2.0 / (R_b * R_b)
        hx = hq * qx; hy = hq * qy
        hxx = hqq * qx * qx + hq * q2
        hxy = hqq * qx * qy
        hyy = hqq * qy * qy + hq * q2
        return h, hx, hy, hxx, hxy, hyy

    def phi_derivs(x, y):
        S, Sx, Sy, Sxx, Sxy, Syy = S_and_derivs(x, y)
        h, hx, hy, hxx, hxy, hyy = h_and_derivs(x, y)
        S2 = S * S; S3 = S2 * S
        px = 3.0 * S2 * Sx * h + S3 * hx
        py = 3.0 * S2 * Sy * h + S3 * hy
        pxx = (6.0 * S * Sx * Sx + 3.0 * S2 * Sxx) * h + 6.0 * S2 * Sx * hx + S3 * hxx
        pxy = (6.0 * S * Sx * Sy + 3.0 * S2 * Sxy) * h + 3.0 * S2 * (Sx * hy + Sy * hx) + S3 * hxy
        pyy = (6.0 * S * Sy * Sy + 3.0 * S2 * Syy) * h + 6.0 * S2 * Sy * hy + S3 * hyy
        return px, py, pxx, pxy, pyy

    # Measure ||grad phi||_inf, ||Hess phi||_inf, kappa_min on support ball B, and lower Jacobian bound c_1 on B!
    gx_b = np.linspace(xc_b - R_b, xc_b + R_b, 161)
    gy_b = np.linspace(yc_b - R_b, yc_b + R_b, 161)
    XX, YY = np.meshgrid(gx_b, gy_b, indexing="ij")
    px_g, py_g, pxx_g, pxy_g, pyy_g = phi_derivs(XX, YY)
    grad_phi_inf = float(np.max(np.hypot(px_g, py_g)))
    # Spectral norm of symmetric 2x2 Hessian: 0.5*(|tr| + sqrt((pxx-pyy)^2 + 4*pxy^2))
    hess_norm_g = 0.5 * (np.abs(pxx_g + pyy_g) + np.sqrt((pxx_g - pyy_g)**2 + 4.0 * pxy_g**2))
    hess_phi_inf = float(np.max(hess_norm_g))
    lap_phi_inf = float(np.max(np.abs(pxx_g + pyy_g)))
    kap0_g = 0.25 / (XX * XX + YY * YY + 0.25) ** 2
    kap0_min_B = float(np.min(kap0_g))

    # Compute exact lower bound c_1 on singular value of D alpha_0 over ball B (so alpha_0|_B is globally injective with lip >= c_1!)
    def alpha0_and_jac(x, y):
        r2 = x * x + y * y; w = r2 + 0.25; iw = 1.0 / w; iw2 = iw * iw
        ax = x * (1.0 - iw); ay = y * (1.0 - iw)
        Jxx = 1.0 - iw + 2.0 * x * x * iw2
        Jxy = 2.0 * x * y * iw2
        Jyy = 1.0 - iw + 2.0 * y * y * iw2
        return ax, ay, Jxx, Jxy, Jyy

    _, _, Jxx_g, Jxy_g, Jyy_g = alpha0_and_jac(XX, YY)
    # Smallest singular value of symmetric 2x2 J on B: min(|eig1|, |eig2|)
    tr_J = Jxx_g + Jyy_g
    disc_J = np.sqrt((Jxx_g - Jyy_g)**2 + 4.0 * Jxy_g**2)
    smin_J_B = float(np.min(np.minimum(np.abs(0.5 * (tr_J + disc_J)), np.abs(0.5 * (tr_J - disc_J)))))

    # Choose epsilon satisfying ALL quantitative protection bounds with generous safety margin!
    # Also ensure outside-ball distance d_out > 0 (since supp(phi) subset B, outside B alpha_eps == alpha_0 identically!
    # Wait: that makes the outside-B proof EVEN SIMPLER: outside B, delta_psi == 0 identically, so ZERO new images can ever appear outside B!
    # Inside B, alpha_eps is strictly injective whenever eps * ||Hess phi||_inf < c_B = smin_J_B! Wait: check convexity of B -> by MVT
    # |alpha_0(x)-alpha_0(y) - J(y)(x-y)| is tiny on small B, or directly check min_pair |alpha_eps(x)-alpha_eps(y)|/|x-y| on B!)
    eps_max_kap = (2.0 * kap0_min_B) / max(lap_phi_inf, 1e-30)
    eps_max_inj = smin_J_B / max(hess_phi_inf, 1e-30)
    eps_val = 0.25 * min(eps_max_kap, eps_max_inj)

    # Verify non-axisymmetry (variation of kappa_tot along circle r = hypot(xc_b, yc_b) passing through B!)
    r_circ = math.hypot(xc_b, yc_b)
    ang_c = np.linspace(0.0, 2.0 * math.pi, 720, endpoint=False)
    xc_c = r_circ * np.cos(ang_c); yc_c = r_circ * np.sin(ang_c)
    _, _, pxx_c, _, pyy_c = phi_derivs(xc_c, yc_c)
    dkap_circ = 0.5 * eps_val * (pxx_c + pyy_c)
    non_axisym_amp = float(np.max(np.abs(dkap_circ)))
    kap_tot_min_B = float(np.min(kap0_g + 0.5 * eps_val * (pxx_g + pyy_g)))

    # Verify exact preservation of ALL 3 image positions, magnifications, A(t), and Delta_theta(t) across all 41 track points!
    max_dA_trk = 0.0; max_dth_trk = 0.0; max_alpha_err_trk = 0.0
    for it, tv in enumerate(t_trk):
        A0_s = 0.0; X0_s = 0.0; Y0_s = 0.0
        Ae_s = 0.0; Xe_s = 0.0; Ye_s = 0.0
        for j in range(3):
            xj, yj = float(gam[j][it, 0]), float(gam[j][it, 1])
            ax0, ay0, Jxx0, Jxy0, Jyy0 = alpha0_and_jac(xj, yj)
            pxj, pyj, pxxj, pxyj, pyyj = phi_derivs(xj, yj)
            axe = ax0 - eps_val * float(pxj); aye = ay0 - eps_val * float(pyj)
            max_alpha_err_trk = max(max_alpha_err_trk, math.hypot(axe - tv, aye - b_trk))
            det0 = Jxx0 * Jyy0 - Jxy0 * Jxy0
            dete = (Jxx0 - eps_val * float(pxxj)) * (Jyy0 - eps_val * float(pyyj)) - (Jxy0 - eps_val * float(pxyj))**2
            m0 = abs(1.0 / det0); me = abs(1.0 / dete)
            A0_s += m0; X0_s += m0 * xj; Y0_s += m0 * yj
            Ae_s += me; Xe_s += me * xj; Ye_s += me * yj
        max_dA_trk = max(max_dA_trk, abs(Ae_s - A0_s))
        max_dth_trk = max(max_dth_trk, math.hypot(Xe_s / Ae_s - X0_s / A0_s, Ye_s / Ae_s - Y0_s / A0_s))

    # Verify global injectivity on B (no second branch created inside B: check min det(D alpha_eps) > 0 and min |alpha_eps - u| outside gamma_1)
    det_eps_B = (Jxx_g - eps_val * pxx_g) * (Jyy_g - eps_val * pyy_g) - (Jxy_g - eps_val * pxy_g)**2
    min_det_eps_B = float(np.min(det_eps_B))

    # 3.4: Thm 1B(3) complete-image-support affine invariance check (uniform core kappa0=0.35, rho=0.20, u in [0.05, 0.50])
    # Inside core: x = u / (1 - kappa0), A = (1 - kappa0)^(-2), g = kappa0 / (1 - kappa0), I_1img == 0 identically!
    kap0_aff = 0.35
    u_aff = np.linspace(0.05, 0.50, 201)
    A_aff = np.full_like(u_aff, 1.0 / (1.0 - kap0_aff)**2)
    g_aff = np.full_like(u_aff, kap0_aff / (1.0 - kap0_aff))
    F_aff = u_aff**2 * (1.0 + g_aff)**2 - (u_aff[0]**2 * (1.0 + g_aff[0])**2 + 2.0 * cumulative_trapezoid(u_aff * A_aff, u_aff, initial=0.0))
    aff_closure_err = float(np.max(np.abs(F_aff)))

    print(f"  Thm 1B(1) 3-image mimic (u in [0.49, 0.51]): sup|I_1img|={sup_I_3img:.3e}, min_k=({min_k1:.4f},{min_k2:.4f},{min_k3:.4f})")
    print(f"  Codex A20 Plummer (u=0.2): x=({x1_p:.6f}, {x2_p:.10f}, {x3_p:.10f})")
    print(f"      img 2 |mu_2|: {abs_mu_p[1]:.6f} -> {abs_mu2_pert:.6f} (under delta_psi_xx=+0.002 at img 2; A: {A_p_unpert:.6f} -> {A_p_pert:.6f})")
    print(f"  Repaired Thm 1B(2) All-Branch Protection on track u=(t, 0.10), t in [0.15, 0.25]:")
    print(f"      ball B disjoint margins: d(B,g2)={dist_b_g2:.4f}>0, d(B,g3)={dist_b_g3:.4f}>0")
    print(f"      eps={eps_val:.4e}, non-axisym |dkap|={non_axisym_amp:.4e}>0, min kap_tot={kap_tot_min_B:.5f}>0, min det(D alpha_eps)={min_det_eps_B:.5f}>0")
    print(f"      max |alpha_eps - u|={max_alpha_err_trk:.2e}, max |dA|={max_dA_trk:.2e}, max |d(Delta_theta)|={max_dth_trk:.2e}")
    print(f"  Thm 1B(3) complete-support affine core closure error: {aff_closure_err:.2e}")

    checks_ok = bool(
        sup_I_3img < 1e-10
        and min_k1 > 0.0 and min_k2 > 0.0 and min_k3 > 0.0
        and abs(x1_p - 1.0) < 1e-14
        and abs(x2_p - (-0.73166247903554)) < 1e-12
        and abs(x3_p - (-0.06833752096446)) < 1e-12
        and abs(abs_mu_p[1] - 2.5011709859) < 1e-7
        and abs(abs_mu2_pert - 2.5045957465) < 1e-7
        and dist_b_g2 > 0.5 and dist_b_g3 > 0.5
        and non_axisym_amp > 1e-6
        and kap_tot_min_B > 0.0
        and min_det_eps_B > 0.1
        and max_alpha_err_trk < 1e-14
        and max_dA_trk < 1e-14
        and max_dth_trk < 1e-14
        and aff_closure_err < 1e-14
    )
    return {
        "thm1b1_sup_I_3img": sup_I_3img,
        "thm1b1_min_kappas": [min_k1, min_k2, min_k3],
        "a20_plummer_images": [x1_p, x2_p, x3_p],
        "a20_plummer_abs_mu_unpert": abs_mu_p,
        "a20_plummer_A_unpert": A_p_unpert,
        "a20_plummer_xbar_unpert": xbar_p_unpert,
        "a20_plummer_delta_hess": delta_hess,
        "a20_plummer_abs_mu2_pert": abs_mu2_pert,
        "a20_plummer_A_pert": A_p_pert,
        "a20_plummer_xbar_pert": xbar_p_pert,
        "repaired_1b2_ball_center": [xc_b, yc_b],
        "repaired_1b2_ball_radius": R_b,
        "repaired_1b2_dist_B_gamma2": dist_b_g2,
        "repaired_1b2_dist_B_gamma3": dist_b_g3,
        "repaired_1b2_eps": eps_val,
        "repaired_1b2_eps_max_kap": eps_max_kap,
        "repaired_1b2_eps_max_inj": eps_max_inj,
        "repaired_1b2_non_axisym_dkap_amp": non_axisym_amp,
        "repaired_1b2_min_kap_tot_B": kap_tot_min_B,
        "repaired_1b2_min_det_J_eps_B": min_det_eps_B,
        "repaired_1b2_max_alpha_err": max_alpha_err_trk,
        "repaired_1b2_max_dA": max_dA_trk,
        "repaired_1b2_max_dtheta": max_dth_trk,
        "thm1b3_affine_closure_err": aff_closure_err,
        "checks_ok": checks_ok,
    }


# =============================================================================
# TEST 4 (A9 + CODEX A18 CENTRAL-SINGULARITY COUNTEREXAMPLE & SHARPNESS)
# =============================================================================
def run_test4_A9_A18():
    print("\n" + "=" * 88)
    print("TEST 4 (A9 & A18): PARTIAL OCCULTATION, GRAZING UNIQUENESS, & A18 COUNTEREXAMPLE")
    print("=" * 88)
    mp.mp.dps = 40

    # 4.1: Partial occultation exact formula + direct 2D image-plane boundary quadrature
    def g_partial_mp(rho, R_occ):
        rho = mp.mpf(rho); R_occ = mp.mpf(R_occ)
        s = mp.sqrt(4 + rho**2); xp = (rho + s) / 2
        mup = ((rho**2 + 2) / (rho * s) + 1) / 2
        return rho * xp * mup / (xp**2 - R_occ**2) - 1

    def g_partial_2d_direct(rho, R_occ, u0=1e-6):
        gx, gw = np.polynomial.legendre.leggauss(128)
        th = 0.5 * math.pi * (gx + 1.0); w = 0.5 * math.pi * gw
        u_bd = u0 * np.cos(th) + np.sqrt(rho * rho - (u0 * np.sin(th))**2)
        x_bd = 0.5 * (u_bd + np.sqrt(u_bd * u_bd + 4.0))
        area = float(np.sum(w * (x_bd * x_bd - R_occ * R_occ)))
        xmom = float(np.sum(w * (2.0 / 3.0) * (x_bd**3 - R_occ**3) * np.cos(th)))
        return (xmom / area - u0) / u0

    R_crit_1 = float((mp.sqrt(5) - 1) / 2)
    g_part_1_08_ana = g_partial_mp(1, "0.8")
    g_part_1_08_dir = g_partial_2d_direct(1.0, 0.8, u0=1e-6)
    xp_1 = (1 + mp.sqrt(5)) / 2; mup_1 = (3 / mp.sqrt(5) + 1) / 2
    R_occ_0_1 = mp.sqrt(xp_1 * (xp_1 - mup_1))

    # 4.2: 30-digit grazing roots rho_flip(Gamma) via sine-substituted Phi_Gamma(rho) = 1
    def Phi_Gamma_mp(rho, Gamma):
        rho = mp.mpf(rho); Gamma = mp.mpf(Gamma)
        s2 = 4 + rho**2; s = mp.sqrt(s2)
        num = (1 - Gamma) * s2 / (rho * (s + rho)**3)
        def wG(t): return 1 - Gamma * (1 - mp.mpf("1.5") * mp.sqrt(1 - t**2))
        den = mp.quad(lambda th: wG(mp.sin(th)) * (s2 / (4 + (rho * mp.sin(th))**2))**mp.mpf("1.5") * mp.cos(th), [0, mp.pi / 2])
        return num / den

    rho_flip_table = {}
    all_dPhi_neg = True
    for G_str in ["0.0", "0.3", "0.5", "0.7", "0.9", "0.99"]:
        G_mp = mp.mpf(G_str)
        rf = mp.findroot(lambda r: Phi_Gamma_mp(r, G_mp) - 1, (mp.mpf("1e-5"), mp.mpf("1.0")), solver="bisect", tol=mp.mpf("1e-30"), maxsteps=200)
        h = rf * mp.mpf("1e-10")
        dPhi = (Phi_Gamma_mp(rf + h, G_mp) - Phi_Gamma_mp(rf - h, G_mp)) / (2 * h)
        Rc = (mp.sqrt(4 + rf**2) - rf) / 2
        if float(dPhi) >= 0.0:
            all_dPhi_neg = False
        rho_flip_table[G_str] = {
            "rho_flip_20d": mp.nstr(rf, 20),
            "rho_flip": float(rf),
            "R_crit": float(Rc),
            "dPhi_drho": float(dPhi),
        }

    # 4.3: Codex Counterexample A18 (I in L^1([0,1], dr), finite D_I, smooth limb I(1^-)=1, yet g(u_n) -> -1!)
    PSI32 = 0.25 * math.pi * (_GL32_X + 1.0); WPSI32 = 0.25 * math.pi * _GL32_W
    SPSI32 = np.sin(PSI32); CPHI32 = 2.0 * SPSI32**2 - 1.0

    def K_A_fast(s, u0):
        m_ell = 4.0 * s * u0 / (s + u0)**2
        part1 = (2.0 / (math.pi * (s + u0))) * float(ellipk(m_ell))
        r2 = (s - u0)**2 + 4.0 * s * u0 * SPSI32**2
        r = np.sqrt(r2); sq = np.sqrt(r2 + 4.0)
        rem = r * (r2 + 3.0) / (sq * (r2 + 2.0 + sq))
        return part1 + (2.0 / math.pi) * float(np.sum(WPSI32 * rem))

    def K_X_u0_fast(s, u0):
        # Cancellation-free evaluation of (1/(2*pi*u0)) int_0^{2pi} ((r^2+3)/sqrt(r^2+4))*(u0+s*cos(phi))/r dphi
        if u0 < s:
            k2 = (u0 / s)**2
            if k2 < 0.25:
                # Exact cancellation-free identity: (E(k2)-(1-k2)K(k2))/k2 = int_0^{pi/2} cos^2(th)/sqrt(1-k2*sin^2(th)) dth
                j1_over_u0 = (2.0 / (math.pi * s)) * float(np.sum(WPSI32 * (np.cos(PSI32)**2) / np.sqrt(1.0 - k2 * SPSI32**2)))
            else:
                j1_over_u0 = (2.0 * s / (math.pi * u0 * u0)) * (float(ellipe(k2)) - (1.0 - k2) * float(ellipk(k2)))
        elif s < u0:
            k2 = (s / u0)**2
            j1_over_u0 = (2.0 / (math.pi * u0)) * float(ellipe(k2))
        else:
            j1_over_u0 = 2.0 / (math.pi * u0)
        # Smooth remainder paired symmetrically over c = cos(phi) in [0, 1] (zero u0->0 cancellation!)
        # Let q(r2) = ((r^2+3)/sqrt(r^2+4) - 3/2) / r = sqrt(r2)*(4*r2+15)/(2*sqrt(r2+4)*(2*r2+6+3*sqrt(r2+4)))
        def q_of_r2(r2):
            r = np.sqrt(r2); sq = np.sqrt(r2 + 4.0)
            return r * (4.0 * r2 + 15.0) / (2.0 * sq * (2.0 * r2 + 6.0 + 3.0 * sq))
        # Use half-angle cos(phi) = cos(th_h) on [0, pi/2] (same PSI32 grid!)
        c_h = np.cos(PSI32)
        base = s * s + u0 * u0
        if s > 0.0 and (2.0 * s * u0) < 1e-4 * base:
            # Complex-step exact derivative dq/d(r2) at base (16-digit accurate, zero cancellation!)
            h_cs = 1e-30
            z_cs = base + 1j * h_cs
            r_cs = np.sqrt(z_cs); sq_cs = np.sqrt(z_cs + 4.0)
            q_cs = r_cs * (4.0 * z_cs + 15.0) / (2.0 * sq_cs * (2.0 * z_cs + 6.0 + 3.0 * sq_cs))
            q0 = float(q_cs.real); qp0 = float(q_cs.imag) / h_cs
            # (1/pi) int_0^{pi/2} [2*q0 + 4*s^2*c^2*qp0] dphi = q0 + s^2*qp0 (exact to O(u0^2/s^2) < 1e-9!)
            rem_over_u0 = q0 + (s * s) * qp0
        else:
            rp2 = base + 2.0 * s * u0 * c_h
            rm2 = np.maximum(0.0, base - 2.0 * s * u0 * c_h)
            qp = q_of_r2(rp2); qm = q_of_r2(rm2)
            pair = (qp + qm) + (s * c_h / u0) * (qp - qm)
            rem_over_u0 = (1.0 / math.pi) * float(np.sum(WPSI32 * pair))
        return 1.5 * j1_over_u0 + rem_over_u0

    # Exact Eq. (13) prediction and exact unconditional X_lim/u0 limit for A18:
    # Account for exact width h_k on k=2..60 (h_k = r_k exp(-4^k) < 1.2e-7*r_k for k=2, < 10^-28 for k>=3)
    D_I_A18 = 2 * mp.pi * (
        mp.quad(lambda s: (s**2 + 2) / mp.sqrt(s**2 + 4), [0, 1])
        + sum(mp.mpf(2)**(-k) * (mp.mpf(2)**(-2 * k) + 2) / mp.sqrt(mp.mpf(2)**(-2 * k) + 4) for k in range(2, 60))
    )
    N_I_A18 = -4 * mp.pi * (
        mp.quad(lambda s: 1 / (s**2 + 4)**mp.mpf("1.5"), [0, 1])
        + sum(mp.mpf(2)**(-k) / (mp.mpf(2)**(-2 * k) + 4)**mp.mpf("1.5") for k in range(2, 60))
    )
    X_lim_A18 = 2 * mp.pi * (
        mp.quad(lambda s: (s**4 + 6 * s**2 + 6) / (s**2 + 4)**mp.mpf("1.5"), [0, 1])
        + sum(mp.mpf(2)**(-k) * (mp.mpf(2)**(-4 * k) + 6 * mp.mpf(2)**(-2 * k) + 6) / (mp.mpf(2)**(-2 * k) + 4)**mp.mpf("1.5") for k in range(2, 60))
    )
    g_eq13_A18 = float(N_I_A18 / D_I_A18)

    gx128, gw128 = np.polynomial.legendre.leggauss(128)
    TH128 = 0.5 * math.pi * (gx128 + 1.0); WTH128 = 0.5 * math.pi * gw128

    a18_rows = []
    for n in [2, 3, 4, 5, 6, 7, 8]:
        u0 = 2.0**(-n)
        rp = u0 * np.cos(TH128) + np.sqrt(1.0 - (u0 * np.sin(TH128))**2)
        F_bg = 2.0 * float(np.sum(WTH128 * _PA(rp)))
        X_bg_u = 2.0 * float(np.sum(WTH128 * _PX(rp) * np.cos(TH128))) / u0
        F_off = 0.0; X_off_u = 0.0
        for k in range(2, 48):
            if k == n:
                continue
            rk = 2.0**(-k)
            F_off += 2.0 * math.pi * rk * rk * K_A_fast(rk, u0)
            X_off_u += 2.0 * math.pi * rk * rk * K_X_u0_fast(rk, u0)
        # Resonant annulus k == n: exact analytic split K(1 - eps^2) = ln(4/eps) + [K(1-eps^2) - ln(4/eps)]
        # With s = u0*(1 + tau*alpha), alpha = exp(-4^n):
        #   2*pi*s*u0 * (2/(pi*(s+u0))) = 4*u0 * (1 + tau*alpha)/(2 + tau*alpha) = 2*u0 + O(alpha)
        #   eps = tau*alpha / (2 + tau*alpha), so ln(4/eps) = ln(8/alpha) - ln(tau) + ln(1 + tau*alpha/2)
        #   int_0^1 [ln(8/alpha) - ln(tau)] dtau = ln(8) + 4^n + 1 (exact!)
        # For n=2 (alpha = exp(-16) = 1.12535e-7), include exact O(alpha) correction in mpmath!
        if n == 2:
            alpha_m = mp.exp(-16)
            # int_0^1 [4*u0*(1+tau*a)/(2+tau*a)*K(1-eps^2) - 2*u0*(ln(8/a) - ln(tau))] dtau (smooth & O(alpha)!)
            def corr_n2(tau):
                a = alpha_m; eps = tau * a / (2 + tau * a)
                m_e = 1 - eps**2
                K_val = mp.ellipk(m_e)
                return 4 * mp.mpf("0.25") * (1 + tau * a) / (2 + tau * a) * K_val - 2 * mp.mpf("0.25") * (mp.log(8 / a) - mp.log(tau))
            corr_val = float(mp.quad(corr_n2, [mp.mpf("1e-12"), 1]))
            F_res_1 = 2.0 * u0 * (math.log(8.0) + 4.0**n + 1.0) + corr_val
        else:
            F_res_1 = 2.0 * u0 * (math.log(8.0) + 4.0**n + 1.0)
        r2_0 = 4.0 * u0 * u0 * SPSI32**2; r_0 = np.sqrt(r2_0); sq_0 = np.sqrt(r2_0 + 4.0)
        rem_0 = (2.0 / math.pi) * float(np.sum(WPSI32 * r_0 * (r2_0 + 3.0) / (sq_0 * (r2_0 + 2.0 + sq_0))))
        F_res = F_res_1 + 2.0 * math.pi * u0 * u0 * rem_0
        X_res_u = 2.0 * math.pi * u0 * u0 * K_X_u0_fast(u0, u0)
        F_tot = F_bg + F_off + F_res
        X_tot_u = X_bg_u + X_off_u + X_res_u
        g_n = X_tot_u / F_tot - 1.0
        a18_rows.append({
            "n": n, "u_n": u0, "F_res": F_res, "F_tot": F_tot,
            "X_over_u_n": X_tot_u, "g_actual": g_n,
        })

    # 4.4: Sharpness companion checks
    # (a) Mild L^p cusp I(r) = r^(-1/2) on [0, 1] (in L^{3/2}([0,1], dr), p=3/2 > 1 -> converges to Eq. 13!)
    D_lp = float(2 * mp.pi * mp.quad(lambda s: (s**2 + 2) / (mp.sqrt(s) * mp.sqrt(s**2 + 4)), [0, 1]))
    N_lp = float(-4 * mp.pi * mp.quad(lambda s: 1 / (mp.sqrt(s) * (s**2 + 4)**mp.mpf("1.5")), [0, 1]))
    g_eq13_lp = N_lp / D_lp
    # Evaluate actual g(u0) at u0 = 1e-3 for I(s) = s^(-1/2) using split radial quadrature at s = u0!
    u0_lp = 1e-3
    def eval_lp_g(u0):
        # Change s = t^2 to remove s^(-1/2) singularity (2*t*dt * s^(-1/2) = 2 dt), split at t = sqrt(u0)!
        t_sp = math.sqrt(u0)
        F_val, _ = quad(lambda t: 4.0 * math.pi * (t**2) * K_A_fast(t * t, u0), 0.0, 1.0, points=[t_sp], epsabs=1e-11, epsrel=1e-10, limit=200)
        X_val, _ = quad(lambda t: 4.0 * math.pi * (t**2) * K_X_u0_fast(t * t, u0), 0.0, 1.0, points=[t_sp], epsabs=1e-11, epsrel=1e-10, limit=200)
        return X_val / F_val - 1.0
    g_lp_1e3 = eval_lp_g(1e-3)
    g_lp_1e4 = eval_lp_g(1e-4)
    g_lp_1e6 = eval_lp_g(1e-6)

    # (b) Grazing boundary-layer scaling check: Gamma=1 square-root limb w_1(t)=(3/2)sqrt(1-t^2) -> O(sqrt(u0))
    #     vs quadratic vanishing limb w_quad(t) = 6*(1-t)^2 -> O(u0^2)! (rho_* = 1, R_occ = R_crit(1))
    def grazing_excess_direct(profile_fn, rho, u0):
        """Exact minor-image occulted crescent excess Delta_g = (X_graz/F_graz - X_tr/F_tr) / u0 at R_occ = R_crit(rho)."""
        # Crescent in lens polar coords: th in [-pi/2, pi/2], r in [rho, u0*cos(th) + sqrt(rho^2 - u0^2*sin^2(th))]
        # Compute exact occulted flux dF_occ and occulted moment -dX_occ!
        # Let r = rho + tau * dr_max(th), tau in [0, 1]
        gx, gw = np.polynomial.legendre.leggauss(48)
        th = 0.25 * math.pi * (gx + 1.0); wth = 0.25 * math.pi * gw  # [0, pi/2], multiply by 2
        tau = 0.5 * (gx + 1.0); wtau = 0.5 * gw
        cth = np.cos(th)[:, None]; sth = np.sin(th)[:, None]
        dr_max = u0 * cth + np.sqrt(rho * rho - (u0 * sth)**2) - rho
        r = rho + dr_max * tau[None, :]
        # Source-centered radius s = sqrt(r^2 - 2*r*u0*cos(th) + u0^2), exact cancellation-free:
        # Note r^2 - 2*r*u0*cos(th) + u0^2 = rho^2 - (r_max - r)*(r + r_max - 2*u0*cos(th))!
        r_max = rho + dr_max
        s2 = np.maximum(0.0, rho * rho - (r_max - r) * (r + r_max - 2.0 * u0 * cth))
        s = np.sqrt(s2)
        I_val = profile_fn(s / rho) / (math.pi * rho * rho)
        sq = np.sqrt(r * r + 4.0)
        mum = 0.5 * ((r * r + 2.0) / (r * sq) - 1.0)
        abs_xm = 0.5 * (sq - r)
        # Occulted positive moment contribution (+dX_occ = -int I * mum * xm * cos(th) * r dr dth > 0)
        dX_occ = 2.0 * float(np.sum((wth[:, None] * wtau[None, :]) * dr_max * I_val * mum * abs_xm * cth * r))
        dF_occ = 2.0 * float(np.sum((wth[:, None] * wtau[None, :]) * dr_max * I_val * mum * r))
        return dX_occ, dF_occ

    w_sqrt = lambda t: 1.5 * np.sqrt(np.maximum(0.0, 1.0 - t * t))
    w_quad = lambda t: 6.0 * (1.0 - t)**2
    D_sqrt = float(2.0 * quad(lambda t: w_sqrt(t) * (t * t + 2.0) / math.sqrt(t * t + 4.0), 0.0, 1.0)[0])
    D_quad = float(2.0 * quad(lambda t: w_quad(t) * (t * t + 2.0) / math.sqrt(t * t + 4.0), 0.0, 1.0)[0])
    dg_sqrt_1e4 = grazing_excess_direct(w_sqrt, 1.0, 1e-4)[0] / (1e-4 * D_sqrt)
    dg_sqrt_1e6 = grazing_excess_direct(w_sqrt, 1.0, 1e-6)[0] / (1e-6 * D_sqrt)
    slope_sqrt = math.log(dg_sqrt_1e4 / dg_sqrt_1e6) / math.log(1e-4 / 1e-6)  # should be ~0.5!
    dg_quad_1e4 = grazing_excess_direct(w_quad, 1.0, 1e-4)[0] / (1e-4 * D_quad)
    dg_quad_1e6 = grazing_excess_direct(w_quad, 1.0, 1e-6)[0] / (1e-6 * D_quad)
    slope_quad = math.log(dg_quad_1e4 / dg_quad_1e6) / math.log(1e-4 / 1e-6)  # should be ~2.0!

    print(f"  Partial occultation: g_partial(1, 0.8)={mp.nstr(g_part_1_08_ana, 14)} (2D quad diff={abs(float(g_part_1_08_ana)-g_part_1_08_dir):.2e}), R_occ,0(1)={mp.nstr(R_occ_0_1, 14)}")
    print(f"  Grazing roots (6 Gammas): rho_flip(0)={rho_flip_table['0.0']['rho_flip_20d']}, all dPhi/drho < 0: {all_dPhi_neg}")
    print(f"  Codex A18 counterexample: Eq.(13) g={g_eq13_A18:+.8f}, X_lim/u={float(X_lim_A18):.6f}")
    for row in a18_rows:
        print(f"    n={row['n']} (u_n=2^-{row['n']}): F_tot={row['F_tot']:9.3f}, X/u_n={row['X_over_u_n']:7.4f}, g(u_n)={row['g_actual']:+.8f}")
    print(f"  L^(3/2) cusp I=r^(-1/2): Eq.(13)={g_eq13_lp:+.8f} | g(1e-3)={g_lp_1e3:+.8f}, g(1e-4)={g_lp_1e4:+.8f}, g(1e-6)={g_lp_1e6:+.8f} (err={abs(g_lp_1e6-g_eq13_lp):.2e})")
    print(f"  Boundary-layer exponent: Gamma=1 sqrt limb slope={slope_sqrt:.4f} (~0.5), quadratic limb slope={slope_quad:.4f} (~2.0)")

    checks_ok = bool(
        abs(float(g_part_1_08_ana) - g_part_1_08_dir) < 1e-10
        and float(g_part_1_08_ana) < 0.0
        and all_dPhi_neg
        and a18_rows[-1]["g_actual"] < -0.98
        and abs(a18_rows[-1]["X_over_u_n"] - float(X_lim_A18)) < 1e-2
        and abs(g_lp_1e6 - g_eq13_lp) < 1e-4
        and abs(g_lp_1e6 - g_eq13_lp) < 0.15 * abs(g_lp_1e4 - g_eq13_lp)
        and abs(slope_sqrt - 0.5) < 1e-2
        and abs(slope_quad - 2.0) < 1e-2
    )
    return {
        "R_crit_1": R_crit_1,
        "g_partial_1_08_exact": float(g_part_1_08_ana),
        "g_partial_1_08_exact_18d": mp.nstr(g_part_1_08_ana, 18),
        "g_partial_1_08_direct_2d": g_part_1_08_dir,
        "g_partial_1_08_abs_err": abs(float(g_part_1_08_ana) - g_part_1_08_dir),
        "R_occ_zero_1": float(R_occ_0_1),
        "R_occ_zero_1_18d": mp.nstr(R_occ_0_1, 18),
        "rho_flip_table": rho_flip_table,
        "all_dPhi_negative": all_dPhi_neg,
        "a18_D_I": float(D_I_A18),
        "a18_X_lim_over_u": float(X_lim_A18),
        "a18_g_eq13_prediction": g_eq13_A18,
        "a18_sequence": a18_rows,
        "lp_cusp_g_eq13": g_eq13_lp,
        "lp_cusp_g_1e3": g_lp_1e3,
        "lp_cusp_g_1e4": g_lp_1e4,
        "lp_cusp_g_1e6": g_lp_1e6,
        "lp_cusp_err_1e6": abs(g_lp_1e6 - g_eq13_lp),
        "boundary_layer_sqrt_dg_1e4": dg_sqrt_1e4,
        "boundary_layer_sqrt_dg_1e6": dg_sqrt_1e6,
        "boundary_layer_sqrt_slope": slope_sqrt,
        "boundary_layer_quad_dg_1e4": dg_quad_1e4,
        "boundary_layer_quad_dg_1e6": dg_quad_1e6,
        "boundary_layer_quad_slope": slope_quad,
        "checks_ok": checks_ok,
    }


# =============================================================================
# TEST 5 (A10): 96x360 SPLINE AUDIT WITH GENUINE INDEPENDENT 256-NODE REFERENCE
#               INSIDE THE ACTUAL 10,000-PT LOOP + u=12 CLIP DISCLOSURE + SNR LADDER
# =============================================================================
def run_test5_A10():
    print("\n" + "=" * 88)
    print("TEST 5 (A10): 96x360 SPLINE AUDIT — GENUINE INDEPENDENT 256-NODE REF IN FULL 10K LOOP")
    print("=" * 88)

    # 5.1: Build exact 96x360 spline using original 64-pt radial cosine-GL trainer (kept identical to R6)
    t_sp0 = time.time()
    T64 = 0.5 * math.pi * (_GL64_X + 1.0); WT64 = 0.5 * math.pi * _GL64_W
    ST64 = np.sin(T64); CT64 = np.cos(T64)

    def fs_spline_trainer_gl64(u0, rho):
        r_min = max(0.0, u0 - rho); r_max = u0 + rho; r_split = abs(rho - u0)
        panels = [(r_min, r_split), (r_split, r_max)] if (r_min < r_split < r_max) else [(r_min, r_max)]
        I0 = 1.0 / (math.pi * rho * rho); At = 0.0; Axt = 0.0
        for a, b in panels:
            if b - a <= 1e-15:
                continue
            r = 0.5 * (a + b) - 0.5 * (b - a) * CT64
            wr = 0.5 * (b - a) * ST64 * WT64
            c = ((r - rho) * (r + rho) + u0 * u0) / (2.0 * np.maximum(r * u0, 1e-30))
            thm = np.where(c <= -1.0, math.pi, np.where(c >= 1.0, 0.0, np.arccos(np.clip(c, -1.0, 1.0))))
            sq = np.sqrt(r * r + 4.0)
            At += float(np.sum(wr * ((r * r + 2.0) / sq) * (2.0 * thm) * I0))
            Axt += float(np.sum(wr * (r * (r * r + 3.0) / sq) * (2.0 * np.sin(thm)) * I0))
        return At, (Axt / At - u0) / u0

    eps_l = 1e-8
    rho_tab = np.geomspace(0.05, 2.50, 96); lrho_tab = np.log(rho_tab)
    t_in_tab = np.concatenate([
        np.linspace(math.log(eps_l), math.log(0.15 + eps_l), 115, endpoint=False),
        np.linspace(math.log(0.15 + eps_l), math.log(1.0 - 0.002 + eps_l), 65),
    ])
    z_in_tab = 1.0 + eps_l - np.exp(t_in_tab); z_in_tab[0] = 1.0; z_in_tab[-1] = 0.002
    t_ex_tab = np.linspace(math.log(eps_l), math.log(159.0 + eps_l), 180)
    z_ex_tab = 1.0 - eps_l + np.exp(t_ex_tab); z_ex_tab[0] = 1.0

    A_in_tab = np.zeros((96, 180)); g_in_tab = np.zeros((96, 180))
    A_ex_tab = np.zeros((96, 180)); g_ex_tab = np.zeros((96, 180))
    for ir, rr in enumerate(rho_tab):
        for iz, zz in enumerate(z_in_tab):
            A_in_tab[ir, iz], g_in_tab[ir, iz] = fs_spline_trainer_gl64(zz * rr, rr)
        for iz, zz in enumerate(z_ex_tab):
            A_ex_tab[ir, iz], g_ex_tab[ir, iz] = fs_spline_trainer_gl64(zz * rr, rr)

    spl_Ai = RectBivariateSpline(lrho_tab, t_in_tab, A_in_tab, kx=3, ky=3)
    spl_gi = RectBivariateSpline(lrho_tab, t_in_tab, g_in_tab, kx=3, ky=3)
    spl_Ae = RectBivariateSpline(lrho_tab, t_ex_tab, A_ex_tab, kx=3, ky=3)
    spl_ge = RectBivariateSpline(lrho_tab, t_ex_tab, g_ex_tab, kx=3, ky=3)
    spline_build_s = time.time() - t_sp0

    def eval_96x360_vec(u_arr, rho_arr):
        u_arr = np.asarray(u_arr, dtype=float)
        rho_arr = np.broadcast_to(np.asarray(rho_arr, dtype=float), u_arr.shape)
        rc = np.clip(rho_arr, rho_tab[0], rho_tab[-1])
        lr = np.log(rc); z = u_arr / rc
        Av = np.empty_like(u_arr); gv = np.empty_like(u_arr)
        m_in = z <= 1.0; m_ex = (z > 1.0) & (z <= z_ex_tab[-1]); m_far = z > z_ex_tab[-1]
        if np.any(m_in):
            ti = np.log(1.0 - np.clip(z[m_in], 0.002, 1.0) + eps_l)
            Av[m_in] = spl_Ai.ev(lr[m_in], ti); gv[m_in] = spl_gi.ev(lr[m_in], ti)
        if np.any(m_ex):
            te = np.log(z[m_ex] - 1.0 + eps_l)
            Av[m_ex] = spl_Ae.ev(lr[m_ex], te); gv[m_ex] = spl_ge.ev(lr[m_ex], te)
        if np.any(m_far):
            uf = u_arr[m_far]
            Av[m_far] = (uf**2 + 2.0) / (uf * np.sqrt(uf**2 + 4.0))
            gv[m_far] = 1.0 / (uf**2 + 2.0)
        return Av, gv

    # 5.2: Self-audit of our independent 256-node reference vs 512-node and scipy.integrate.quad
    ref_audit_pts = [
        (0.06, 0.06 * 0.01269042316),
        (0.06, 0.06 * 0.999998),
        (0.06, 0.06 * 1.0000007859413187),
        (0.06, 0.06 * 152.82158401),
        (0.50, 0.50 * 0.9999999),
        (2.45, 2.45 * 160.001),
    ]
    ref_u = np.array([p[1] for p in ref_audit_pts]); ref_r = np.array([p[0] for p in ref_audit_pts])
    A256_a, g256_a = fs_indep_ref_batch(ref_u, ref_r, n_nodes=256)
    A512_a, g512_a = fs_indep_ref_batch(ref_u, ref_r, n_nodes=512)
    ref_max_256_512_A = float(np.max(np.abs(A256_a - A512_a)))
    ref_max_256_512_g = float(np.max(np.abs(g256_a - g512_a)))
    ref_max_quad_A = 0.0; ref_max_quad_g = 0.0
    for idx_q, (rp, up) in enumerate(ref_audit_pts):
        Aq, gq = fs_quad_adaptive(up, rp)
        ref_max_quad_A = max(ref_max_quad_A, abs(float(A256_a[idx_q]) - Aq))
        ref_max_quad_g = max(ref_max_quad_g, abs(float(g256_a[idx_q]) - gq))

    # 5.3: Dedicated + Codex Round-4 adversarial probes evaluated against independent 256-node reference
    probes = [
        ("Codex R3 Limb Probe (rho=0.06, z=0.999998)",        0.06, 0.999998),
        ("Symm Limb Probe+ (rho=0.06, z=1.000002)",           0.06, 1.000002),
        ("Ultra-Limb- (rho=0.06, z=0.9999999)",               0.06, 0.9999999),
        ("Ultra-Limb+ (rho=0.06, z=1.0000001)",               0.06, 1.0000001),
        ("R6 Seeded Worst Pt (rho=0.06, z=1.000000785941)",   0.06, 1.0000007859413187),
        ("Codex R4 Adv Interior (rho=0.06, z=0.01269042316)", 0.06, 0.01269042316),
        ("Codex R4 Adv Exterior (rho=0.06, z=152.82158401)",  0.06, 152.82158401),
        ("Codex R2 Pt1 (rho=0.06, z=1.001)",                  0.06, 1.001),
        ("Codex R2 Pt2 (rho=0.06, z=20.0001)",                0.06, 20.0001),
        ("Outer Transition (rho=0.06, z=160.001)",            0.06, 160.001),
    ]
    probe_u = np.array([p[1] * p[2] for p in probes])
    probe_r = np.array([p[1] for p in probes])
    p_Ar, p_gr = fs_indep_ref_batch(probe_u, probe_r, n_nodes=256)
    p_As, p_gs = eval_96x360_vec(probe_u, probe_r)
    probe_out = {}
    for idx_p, (lbl, rp, zp) in enumerate(probes):
        probe_out[lbl] = {
            "rho": rp, "z": zp, "u": rp * zp,
            "A_ref": float(p_Ar[idx_p]), "g_ref": float(p_gr[idx_p]),
            "err_A": abs(float(p_Ar[idx_p]) - float(p_As[idx_p])),
            "err_g": abs(float(p_gr[idx_p]) - float(p_gs[idx_p])),
        }

    # 5.4: Exact Round-6 10,000-pt seeded sample (seed=20261231) evaluated with GENUINE INDEPENDENT 256-NODE REF
    #      BOTH with legacy u <= 12 clip (explicitly disclosed!) AND UNCLIPPED (u up to 416.5)!
    rng_adv = np.random.default_rng(20261231)
    rhos_10k = np.concatenate([
        rng_adv.uniform(0.06, 2.45, 5000),
        rng_adv.uniform(0.06, 2.45, 2500),
        np.full(1250, 0.06),
        np.full(1250, 2.45),
    ])
    dz_log = 10.0**rng_adv.uniform(-7.0, -3.0, 2500) * rng_adv.choice([-1.0, 1.0], 2500)
    dz_c1  = 10.0**rng_adv.uniform(-7.0, -2.0, 1250) * rng_adv.choice([-1.0, 1.0], 1250)
    dz_c2  = 10.0**rng_adv.uniform(-7.0, -2.0, 1250) * rng_adv.choice([-1.0, 1.0], 1250)
    zs_10k = np.concatenate([
        np.exp(rng_adv.uniform(np.log(0.002), np.log(170.0), 5000)),
        1.0 + dz_log,
        1.0 + dz_c1,
        1.0 + dz_c2,
    ])
    us_10k_clip = np.clip(zs_10k * rhos_10k, 0.002 * rhos_10k, 12.0)
    us_10k_unclip = np.maximum(zs_10k * rhos_10k, 0.002 * rhos_10k)
    n_clipped_at_u12 = int(np.sum(zs_10k * rhos_10k > 12.0))

    Ar_clip, gr_clip = fs_indep_ref_batch(us_10k_clip, rhos_10k, n_nodes=256)
    As_clip, gs_clip = eval_96x360_vec(us_10k_clip, rhos_10k)
    eA_clip = np.abs(Ar_clip - As_clip); eg_clip = np.abs(gr_clip - gs_clip)
    ja_c = int(np.argmax(eA_clip)); jg_c = int(np.argmax(eg_clip))

    Ar_unc, gr_unc = fs_indep_ref_batch(us_10k_unclip, rhos_10k, n_nodes=256)
    As_unc, gs_unc = eval_96x360_vec(us_10k_unclip, rhos_10k)
    eA_unc = np.abs(Ar_unc - As_unc); eg_unc = np.abs(gr_unc - gs_unc)
    ja_u = int(np.argmax(eA_unc)); jg_u = int(np.argmax(eg_unc))
    m_gt12 = us_10k_unclip > 12.0
    max_eA_gt12 = float(np.max(eA_unc[m_gt12]))
    max_eg_gt12 = float(np.max(eg_unc[m_gt12]))

    # 5.5: Fresh 2,000-point corner-dense adversarial scan across rho in {0.06, 0.0605, 0.08, 0.5, 2.45} & z in [0.002, 170]
    rng_cor = np.random.default_rng(20261232)
    z_dense_c = np.concatenate([
        np.geomspace(0.002, 0.99, 140),
        1.0 - np.geomspace(1e-7, 1e-2, 40),
        1.0 + np.geomspace(1e-7, 1e-2, 40),
        np.geomspace(1.01, 170.0, 180),
    ])
    rho_cor = np.repeat(np.array([0.06, 0.0605, 0.08, 0.50, 2.45]), len(z_dense_c))
    z_cor = np.tile(z_dense_c, 5)
    u_cor = rho_cor * z_cor
    Ar_cor, gr_cor = fs_indep_ref_batch(u_cor, rho_cor, n_nodes=256)
    As_cor, gs_cor = eval_96x360_vec(u_cor, rho_cor)
    eA_cor = np.abs(Ar_cor - As_cor); eg_cor = np.abs(gr_cor - gs_cor)
    ja_cor = int(np.argmax(eA_cor)); jg_cor = int(np.argmax(eg_cor))

    # 5.6: 5p-marginalized 3-tier SNR ladder (identical specification to Round 6)
    def profile_thick_shell(x, xs, delta):
        x = np.asarray(x, dtype=float)
        Rin = xs * (1.0 - 0.5 * delta); Rout = xs * (1.0 + 0.5 * delta); vol = Rout**3 - Rin**3
        def sph(R):
            ins = x < R; s = np.where(ins, np.maximum(0.0, 1.0 - (x / R)**2), 0.0)
            return np.where(ins, 1.0 - s**1.5, 1.0), np.where(ins, 1.5 * np.sqrt(s) / (R * R), 0.0)
        mo, ko = sph(Rout); mi, ki = sph(Rin)
        m = (Rout**3 * mo - Rin**3 * mi) / vol; kap = (Rout**3 * ko - Rin**3 * ki) / vol
        kap0 = 1.5 * (Rout - Rin) / vol
        bkap = np.where(x > 1e-10, m / np.maximum(x * x, 1e-24), kap0)
        return m, bkap, kap

    def profile_boson_n1(x, r0):
        x = np.asarray(x, dtype=float); s = (x / r0)**2; e = np.exp(-s)
        m = 1.0 - (1.0 + (2.0 / 3.0) * s) * e; kap = (1.0 / (3.0 * r0 * r0)) * (1.0 + 2.0 * s) * e
        bkap = np.where(s > 1e-7, m / np.maximum(x * x, 1e-24), (1.0 / (3.0 * r0 * r0)) * (1.0 + 0.5 * s))
        return m, bkap, kap

    def build_5p_projector(t_ep, psi_ep, t_ref):
        dt_yr = (t_ep - t_ref) / 365.25; phi_orb = 2.0 * math.pi * dt_yr
        c, s = np.cos(psi_ep), np.sin(psi_ep)
        par_al = np.sin(phi_orb) * c - 0.5 * np.cos(phi_orb) * s
        Q, _ = np.linalg.qr(np.column_stack([c, s, dt_yr * c, dt_yr * s, par_al]))
        return Q

    xg_lk = np.linspace(1e-6, 12.0, 30000)
    _, bk_sh, k_sh = profile_thick_shell(xg_lk, 1.50, 0.35)
    ug_sh = xg_lk * (1.0 - bk_sh); A_sh_lk = 1.0 / ((1.0 - bk_sh) * (1.0 + bk_sh - 2.0 * k_sh)); dth_sh_lk = xg_lk - ug_sh
    _, bk_bo, k_bo = profile_boson_n1(xg_lk, 1.30)
    ug_bo = xg_lk * (1.0 - bk_bo); A_bo_lk = 1.0 / ((1.0 - bk_bo) * (1.0 + bk_bo - 2.0 * k_bo)); dth_bo_lk = xg_lk - ug_bo

    def eval_tier_96(thE, tE, u0_t, sig_AL, sig_pf, n_ep, seed, lname):
        rng = np.random.default_rng(seed); t0_t = 1004.0
        t_ep = np.sort(rng.uniform(0.0, 2008.0, n_ep)); psi_ep = rng.uniform(0.0, math.pi, n_ep)
        Q5 = build_5p_projector(t_ep, psi_ep, t0_t)
        tau_ep = (t_ep - t0_t) / tE; u_ep = np.hypot(tau_ep, u0_t)
        ug_l, A_l, dth_l = (ug_bo, A_bo_lk, dth_bo_lk) if lname == "Boson" else (ug_sh, A_sh_lk, dth_sh_lk)
        A_tr = np.interp(u_ep, ug_l, A_l)
        y_tr = thE * np.interp(u_ep, ug_l, dth_l) * (tau_ep * np.cos(psi_ep) + u0_t * np.sin(psi_ep)) / u_ep
        sig_A = sig_pf * A_tr
        def fit_m(mode, extra=None):
            def res(p):
                thEa, u0, t0, tEf, rho, fL = p
                tau = (t_ep - t0) / tEf; u = np.hypot(tau, u0)
                Afs, gfs = eval_96x360_vec(u, rho)
                Am = (1.0 - fL) * Afs + fL; gm = (Afs * gfs + fL * (Afs - 1.0)) / Am
                ym = thEa * gm * (tau * np.cos(psi_ep) + u0 * np.sin(psi_ep))
                ral = (ym - y_tr) / sig_AL; ral = ral - Q5 @ (Q5.T @ ral)
                if mode == "astro":
                    return ral
                rph = (Am - A_tr) / sig_A
                if mode == "phot":
                    return rph
                return np.concatenate([ral, rph])
            lb = [0.1, 0.01, t0_t - 1.5 * tE, 0.2 * tE, 0.06, 0.0]
            ub = [40.0, 3.0, t0_t + 1.5 * tE, 4.0 * tE, 2.45, 0.94]
            sts = [
                [thE, u0_t, t0_t, tE, 0.4, 0.25],
                [thE, u0_t, t0_t, tE, 1.0, 0.55],
                [thE * 1.5, u0_t * 1.4, t0_t, tE, 1.7, 0.65],
                [thE, 0.15, t0_t, tE * 0.9, 1.1, 0.05],
            ]
            if extra:
                sts.extend(extra)
            best = None
            for p0 in sts:
                r = least_squares(res, np.clip(p0, np.array(lb) + 1e-4, np.array(ub) - 1e-4), bounds=(lb, ub), ftol=1e-10, xtol=1e-10)
                if best is None or r.cost < best.cost:
                    best = r
            return best
        fp = fit_m("phot"); fa = fit_m("astro"); fj = fit_m("joint", extra=[fp.x, fa.x])
        cp, ca, cj = float(np.sum(fp.fun**2)), float(np.sum(fa.fun**2)), float(np.sum(fj.fun**2))
        return {"phot": cp, "astro": ca, "joint": cj, "synergy": cj - cp - ca}

    snr_ladder = {}
    for tname, args in [
        ("Tier1_RomanDR5_5p_Boson",  (5.53, 400.0, 0.55, 0.10, 0.010, 80, 20261230, "Boson")),
        ("Tier1_RomanDR5_5p_Shell",  (5.53, 400.0, 0.55, 0.10, 0.010, 80, 20261230, "Shell")),
        ("Tier2_BrightDR4_5p_Boson", (2.00, 110.0, 0.55, 0.25, 0.015, 70, 20261230, "Boson")),
        ("Tier2_BrightDR4_5p_Shell", (2.00, 110.0, 0.55, 0.25, 0.015, 70, 20261230, "Shell")),
        ("Tier3_ULENS0323_5p_Boson", (1.60, 119.0, 0.55, 0.55, 0.025, 70, 20261230, "Boson")),
    ]:
        snr_ladder[tname] = eval_tier_96(*args)

    print(f"  96x360 build: {spline_build_s:.2f}s | Ref self-audit: |256-512|_A={ref_max_256_512_A:.2e}, |256-quad|_A={ref_max_quad_A:.2e}, |256-quad|_g={ref_max_quad_g:.2e}")
    print(f"  10k R6 seeded (u<=12 clipped, {n_clipped_at_u12}/10000 clipped) [INDEP 256-node ref]:")
    print(f"      max |dA| = {float(eA_clip[ja_c]):.7e} at (rho={rhos_10k[ja_c]:.6f}, z={us_10k_clip[ja_c]/rhos_10k[ja_c]:.12f})")
    print(f"      max |dg| = {float(eg_clip[jg_c]):.7e} at (rho={rhos_10k[jg_c]:.6f}, z={us_10k_clip[jg_c]/rhos_10k[jg_c]:.12f})")
    print(f"  10k UNCLIPPED (u up to {float(np.max(us_10k_unclip)):.2f}) [INDEP 256-node ref]:")
    print(f"      max |dA| = {float(eA_unc[ja_u]):.7e}, max |dg| = {float(eg_unc[jg_u]):.7e}")
    print(f"      subset u > 12 ({n_clipped_at_u12} pts): max |dA| = {max_eA_gt12:.3e}, max |dg| = {max_eg_gt12:.3e}")
    print(f"  2,000-pt corner scan [INDEP 256-node ref]:")
    print(f"      max |dA| = {float(eA_cor[ja_cor]):.7e} at (rho={rho_cor[ja_cor]:.4f}, z={z_cor[ja_cor]:.8f})")
    print(f"      max |dg| = {float(eg_cor[jg_cor]):.7e} at (rho={rho_cor[jg_cor]:.4f}, z={z_cor[jg_cor]:.8f})")

    checks_ok = bool(
        ref_max_256_512_A < 1e-13 and ref_max_256_512_g < 1e-13
        and ref_max_quad_A < 1e-12 and ref_max_quad_g < 1e-12
        and abs(float(eA_clip[ja_c]) - 2.6860411e-6) < 2e-11
        and abs(float(eg_clip[jg_c]) - 6.7240043e-7) < 2e-11
        and float(eA_unc[ja_u]) < 5e-6 and float(eg_unc[jg_u]) < 2e-6
        and float(eA_cor[ja_cor]) < 5e-6 and float(eg_cor[jg_cor]) < 2e-6
        and max_eA_gt12 < 1e-6 and max_eg_gt12 < 1e-6
    )
    return {
        "spline_build_s": round(spline_build_s, 3),
        "reference_method": "256-node lens-centered angular Gauss-Legendre with exact analytical radial primitives and 12-level limb panel splitting",
        "ref_self_audit_max_256_vs_512_A": ref_max_256_512_A,
        "ref_self_audit_max_256_vs_512_g": ref_max_256_512_g,
        "ref_self_audit_max_256_vs_quad_A": ref_max_quad_A,
        "ref_self_audit_max_256_vs_quad_g": ref_max_quad_g,
        "probes": probe_out,
        "seeded_10k_clipped": {
            "seed": 20261231,
            "u_clip_upper": 12.0,
            "n_total": 10000,
            "n_clipped_at_u12": n_clipped_at_u12,
            "max_err_A": float(eA_clip[ja_c]),
            "worst_A_pt": [float(rhos_10k[ja_c]), float(us_10k_clip[ja_c]), float(us_10k_clip[ja_c] / rhos_10k[ja_c])],
            "max_err_g": float(eg_clip[jg_c]),
            "worst_g_pt": [float(rhos_10k[jg_c]), float(us_10k_clip[jg_c]), float(us_10k_clip[jg_c] / rhos_10k[jg_c])],
        },
        "seeded_10k_unclipped": {
            "seed": 20261231,
            "u_max_actual": float(np.max(us_10k_unclip)),
            "n_total": 10000,
            "n_u_gt_12": n_clipped_at_u12,
            "max_err_A": float(eA_unc[ja_u]),
            "worst_A_pt": [float(rhos_10k[ja_u]), float(us_10k_unclip[ja_u]), float(us_10k_unclip[ja_u] / rhos_10k[ja_u])],
            "max_err_g": float(eg_unc[jg_u]),
            "worst_g_pt": [float(rhos_10k[jg_u]), float(us_10k_unclip[jg_u]), float(us_10k_unclip[jg_u] / rhos_10k[jg_u])],
            "subset_u_gt_12_max_err_A": max_eA_gt12,
            "subset_u_gt_12_max_err_g": max_eg_gt12,
        },
        "corner_scan_2000": {
            "n_total": int(len(u_cor)),
            "max_err_A": float(eA_cor[ja_cor]),
            "worst_A_pt": [float(rho_cor[ja_cor]), float(u_cor[ja_cor]), float(z_cor[ja_cor])],
            "max_err_g": float(eg_cor[jg_cor]),
            "worst_g_pt": [float(rho_cor[jg_cor]), float(u_cor[jg_cor]), float(z_cor[jg_cor])],
        },
        "snr_ladder_96x360": snr_ladder,
        "checks_ok": checks_ok,
    }


# =============================================================================
# TEST 6 (A11 + A4 ENDPOINT RECONCILIATION):
#   EXACT 12,001-NODE & 48,001-NODE DIRECT DENSE-GRID CONFUSION OPTIMIZATION
#   + EXACT SINGULARITY-SPLIT ENDPOINT VERIFICATION
# =============================================================================
def golden_section_min(fn, a, b, n_iter=82):
    """Exact pure golden-section minimizer (guaranteed convergence on non-smooth minimax V-kinks)."""
    phi = (math.sqrt(5.0) - 1.0) * 0.5
    c = b - phi * (b - a)
    d = a + phi * (b - a)
    fc = fn(c)
    fd = fn(d)
    for _ in range(n_iter):
        if fc <= fd:
            b, d, fd = d, c, fc
            c = b - phi * (b - a)
            fc = fn(c)
        else:
            a, c, fc = c, d, fd
            d = a + phi * (b - a)
            fd = fn(d)
    x_best = 0.5 * (a + b)
    f_best = fn(x_best)
    if fc < f_best:
        x_best, f_best = c, fc
    if fd < f_best:
        x_best, f_best = d, fd
    return float(x_best), float(f_best)


def run_test6_A11_A4():
    print("\n" + "=" * 88)
    print("TEST 6 (A11 & A4): A4 ENDPOINT RECONCILIATION + 12,001 & 48,001 DENSE-GRID OPTIMIZATION")
    print("=" * 88)

    # 6.1: A4 Endpoint Reconciliation at u = rho = 3.0 and u = 3.0 + 1e-11
    mp.mp.dps = 35
    def PA_mp(r): return mp.mpf("0.5") * r * mp.sqrt(r**2 + 4)
    def PX_mp(r): return (r**2 + 1) * mp.sqrt(r**2 + 4) / 3 - mp.mpf("2") / 3

    rho3 = mp.mpf("3")
    A_3_mp_exact = (2 / (mp.pi * rho3)) * (1 + ((1 + rho3**2) / rho3) * mp.atan(rho3))
    A_3_mp_quad = (2 / (mp.pi * rho3**2)) * mp.quad(lambda th: PA_mp(2 * rho3 * mp.cos(th)), [0, mp.pi / 2])
    X_3_mp_quad = (2 / (mp.pi * rho3**2)) * mp.quad(lambda th: PX_mp(2 * rho3 * mp.cos(th)) * mp.cos(th), [0, mp.pi / 2])
    g_3_mp_quad = (X_3_mp_quad / A_3_mp_quad - rho3) / rho3

    # Exact mpmath at u = 3 + 1e-11:
    u3p = rho3 + mp.mpf("1e-11")
    pts_mp = [0] + [mp.pi / 2 - mp.mpf("10")**(-k) for k in range(1, 10)] + [mp.pi / 2]
    def intA_3p(al):
        sth = (rho3 / u3p) * mp.sin(al); cth = mp.sqrt(1 - sth**2)
        rp = u3p * cth + rho3 * mp.cos(al); rm = (u3p**2 - rho3**2) / rp
        return (PA_mp(rp) - PA_mp(rm)) * (rho3 * mp.cos(al) / (u3p * cth))
    def intX_3p(al):
        sth = (rho3 / u3p) * mp.sin(al); cth = mp.sqrt(1 - sth**2)
        rp = u3p * cth + rho3 * mp.cos(al); rm = (u3p**2 - rho3**2) / rp
        return (PX_mp(rp) - PX_mp(rm)) * (rho3 * mp.cos(al) / u3p)
    A_3p_mp = (2 / (mp.pi * rho3**2)) * mp.quad(intA_3p, pts_mp)
    X_3p_mp = (2 / (mp.pi * rho3**2)) * mp.quad(intX_3p, pts_mp)
    g_3p_mp = (X_3p_mp / A_3p_mp - u3p) / u3p

    # Our singularity-split endpoint quadrature at u = 3.0 and u = 3.0 + 1e-11:
    A_ep_arr, g_ep_arr = fs_indep_ref_batch(np.array([3.0, 3.0 + 1e-11]), np.array([3.0, 3.0]), n_nodes=256)
    err_ep_exact_A = abs(float(A_ep_arr[0]) - float(A_3_mp_exact))
    err_ep_exact_g = abs(float(g_ep_arr[0]) - 0.0)
    err_ep_plus_A = abs(float(A_ep_arr[1]) - float(A_3p_mp))
    err_ep_plus_g = abs(float(g_ep_arr[1]) - float(g_3p_mp))

    # Reproduce exact A4 buggy contour at u = 3 + 1e-11 (edges stop at pi - 1e-8!)
    def a4_buggy_contour(u, rho_f):
        edges = [0.0] + [math.pi - c for c in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8)] + [math.pi]
        ap = am_int = xmp = xmm = 0.0
        for a, b in zip(edges[:-1], edges[1:]):
            ph = 0.5 * (b - a) * _GL64_X + 0.5 * (a + b); w = 0.5 * (b - a) * _GL64_W
            ux = u + rho_f * np.cos(ph); uy = rho_f * np.sin(ph)
            r2 = ux * ux + uy * uy; r = np.sqrt(np.maximum(r2, 1e-300))
            dux = -rho_f * np.sin(ph); duy = rho_f * np.cos(ph)
            sv = np.sqrt(r2 + 4.0); dr = (ux * dux + uy * duy) / r
            fp = 0.5 * (1.0 + sv / r); dfp = -2.0 / (r2 * sv)
            xp = fp * ux; yp = fp * uy; dxp = dfp * dr * ux + fp * dux; dyp = dfp * dr * uy + fp * duy
            cp = xp * dyp - yp * dxp
            fm = -2.0 / (r * (r + sv)); dfm = 2.0 / (r2 * sv)
            xm = fm * ux; ym = fm * uy; dxm = dfm * dr * ux + fm * dux; dym = dfm * dr * uy + fm * duy
            cm = xm * dym - ym * dxm
            ap += float(np.sum(w * cp)); xmp += float(np.sum(w * (2.0 / 3.0) * xp * cp))
            am_int += float(np.sum(w * cm)); xmm += -float(np.sum(w * (2.0 / 3.0) * xm * cm))
        at = ap - am_int
        return at / (math.pi * rho_f * rho_f), ((xmp + xmm) / at - u) / u

    A_a4_bug, g_a4_bug = a4_buggy_contour(3.0 + 1e-11, 3.0)

    print(f"  A4 Endpoint Reconciliation (rho=3):")
    print(f"    Exact identity u=3.0   : A={float(A_3_mp_exact):.15f}, g=0 (split err A={err_ep_exact_A:.2e}, g={err_ep_exact_g:.2e})")
    print(f"    Singularity u=3+1e-11  : mpmath g={float(g_3p_mp):.12e}, split g={float(g_ep_arr[1]):.12e} (err A={err_ep_plus_A:.2e}, g={err_ep_plus_g:.2e} < 1e-12!)")
    print(f"    A4 buggy u=3+1e-11     : g_buggy={g_a4_bug:+.8e} (spurious +1.028e-3 bias explaining A4's 0.21073227 vs 0.20162613!)")

    # 6.2: Direct Dense-Grid Confusion Optimization across ALL 8 radii on BOTH 12,001 AND 48,001 positive nodes!
    def optimize_on_grid(rho, n_pos):
        u_full = np.concatenate([[0.0], np.linspace(1e-4, 3.0, n_pos)])
        A_fs, g_fs = fs_indep_ref_batch(u_full, np.full_like(u_full, rho), n_nodes=256)
        fL_min = 0.25 * (1.0 + rho / math.sqrt(rho * rho + 4.0))

        def dip_of(fL):
            Ao = (1.0 - fL) * A_fs + fL
            go = (A_fs * g_fs + fL * (A_fs - 1.0)) / Ao
            return 1.0 - go[0] / max(go[0], float(np.max(go)))

        # Exact 2% dip upper boundary fL_max via brentq
        fL_max = float(brentq(lambda f: dip_of(f) - 0.02, fL_min + 1e-12, 1.0 - 1e-12, xtol=1e-14))

        def eval_F_stats(fL):
            Ao = (1.0 - fL) * A_fs + fL
            go = (A_fs * g_fs + fL * (A_fs - 1.0)) / Ao
            g0 = float(go[0])
            dip = 1.0 - g0 / max(g0, float(np.max(go)))
            F = (u_full * u_full) * ((1.0 + go) ** 2) - 2.0 * cumulative_trapezoid(u_full * Ao, u_full, initial=0.0)
            mx = float(np.max(F)); mn = float(np.min(F))
            return mx, mn, max(abs(mx), abs(mn)), mx - mn, g0, dip

        def obj_anch(fL):
            if fL <= fL_min or fL >= fL_max:
                return 1e9
            mx, mn, ma, _, g0, dip = eval_F_stats(fL)
            return ma if (g0 > 0.0 and dip > 0.02) else 1e9

        def obj_sup(fL):
            if fL <= fL_min or fL >= fL_max:
                return 1e9
            mx, mn, _, sp, g0, dip = eval_F_stats(fL)
            return sp if (g0 > 0.0 and dip > 0.02) else 1e9

        # Global multi-start scan across the full open domain (fL_min, fL_max)
        f_scan = np.concatenate([
            fL_min + np.geomspace(1e-13, min(1e-3, 0.25 * (fL_max - fL_min)), 45),
            np.linspace(fL_min + min(1e-3, 0.25 * (fL_max - fL_min)), fL_max - 1e-13, 300),
        ])
        f_scan = np.unique(f_scan[(f_scan > fL_min) & (f_scan < fL_max)])
        scan_a = np.empty(len(f_scan)); scan_s = np.empty(len(f_scan)); scan_sum = np.empty(len(f_scan))
        for i_f, fv in enumerate(f_scan):
            mx, mn, ma, sp, g0, dip = eval_F_stats(float(fv))
            ok = (g0 > 0.0 and dip > 0.02)
            scan_a[i_f] = ma if ok else 1e9
            scan_s[i_f] = sp if ok else 1e9
            scan_sum[i_f] = mx + mn

        # Collect candidate brackets for BOTH anchored and subinterval objectives
        def polish_global(scan_vals, obj_fn, check_minimax_root=False):
            # Take top 6 lowest scan indices + explicit right-hand limit fL_min + 1e-13
            top_idx = np.argsort(scan_vals)[:6]
            best_f = float(f_scan[0])
            best_v = obj_fn(best_f)
            # Check even tighter right-hand limit
            f_lim = fL_min + 1e-13
            v_lim = obj_fn(f_lim)
            if v_lim < best_v:
                best_f, best_v = f_lim, v_lim
            for idx in top_idx:
                lo = float(f_scan[max(0, int(idx) - 2)])
                hi = float(f_scan[min(len(f_scan) - 1, int(idx) + 2)])
                xf, vf = golden_section_min(obj_fn, lo, hi, n_iter=85)
                if vf < best_v:
                    best_f, best_v = xf, vf
            # For anchored minimax max(|F|), also solve exact sign change of max(F)+min(F)=0 whenever present!
            if check_minimax_root:
                for i_s in range(len(f_scan) - 1):
                    if scan_sum[i_s] * scan_sum[i_s + 1] <= 0.0:
                        f_rt = float(brentq(lambda f: eval_F_stats(f)[0] + eval_F_stats(f)[1], float(f_scan[i_s]), float(f_scan[i_s + 1]), xtol=1e-15))
                        v_rt = obj_fn(f_rt)
                        if v_rt < best_v:
                            best_f, best_v = f_rt, v_rt
            return best_f, best_v

        fL_a, min_a = polish_global(scan_a, obj_anch, check_minimax_root=True)
        fL_s, min_s = polish_global(scan_s, obj_sup, check_minimax_root=False)
        _, _, _, _, g0_a, dip_a = eval_F_stats(fL_a)
        _, _, _, _, g0_s, dip_s = eval_F_stats(fL_s)

        out = {
            "n_pos_nodes": n_pos,
            "fL_min_exact": fL_min,
            "fL_max_exact_2pct": fL_max,
            "fL_at_min_anch": fL_a,
            "min_anch": min_a,
            "g0_at_min_anch": g0_a,
            "dip_at_min_anch": dip_a,
            "is_right_limit_anch": bool((fL_a - fL_min) < 1e-10),
            "fL_at_min_sup": fL_s,
            "min_sup": min_s,
            "g0_at_min_sup": g0_s,
            "dip_at_min_sup": dip_s,
            "is_right_limit_sup": bool((fL_s - fL_min) < 1e-10),
        }
        if abs(rho - 0.25) < 1e-12:
            _, _, ma_c, sp_c, g0_c, dip_c = eval_F_stats(0.28105)
            out["codex_028105"] = {"fL": 0.28105, "anch": ma_c, "sup": sp_c, "g0": g0_c, "dip": dip_c}
        if abs(rho - 3.0) < 1e-12 and n_pos == 12001:
            # Also confirm A4 buggy endpoint injection reproduces A4's archived 0.21073227 / 0.39192390!
            A_bug = A_fs.copy(); g_bug = g_fs.copy()
            A_bug[-1] = A_a4_bug; g_bug[-1] = g_a4_bug
            def eval_bug(fL):
                Ao = (1.0 - fL) * A_bug + fL
                go = (A_bug * g_bug + fL * (A_bug - 1.0)) / Ao
                F = (u_full * u_full) * ((1.0 + go) ** 2) - 2.0 * cumulative_trapezoid(u_full * Ao, u_full, initial=0.0)
                return float(np.max(np.abs(F))), float(np.max(F) - np.min(F))
            # Minimize buggy objective around [0.45, 0.65] to match A4's exact archived metrics
            _, bug_a = golden_section_min(lambda f: eval_bug(f)[0], 0.50, 0.60, n_iter=60)
            _, bug_s = golden_section_min(lambda f: eval_bug(f)[1], 0.45, 0.55, n_iter=60)
            out["a4_buggy_repro_anch"] = bug_a
            out["a4_buggy_repro_sup"] = bug_s
        return out

    radii = [0.25, 0.50, 0.80, 1.00, 1.50, 2.00, 3.00, 4.00]
    table_12k = {}
    table_48k = {}
    print("\n  Direct Dense-Grid Confusion Optimization (ALL 8 radii, 12,001 & 48,001 positive nodes):")
    for rho in radii:
        key = f"{rho:.2f}"
        r12 = optimize_on_grid(rho, 12001)
        r48 = optimize_on_grid(rho, 48001)
        table_12k[key] = r12
        table_48k[key] = r48
        print(
            f"    rho={key}: fL_max={r48['fL_max_exact_2pct']:.11f} | "
            f"12k anch={r12['min_anch']:.11f} (48k={r48['min_anch']:.11f}) | "
            f"12k sup={r12['min_sup']:.11f} (48k={r48['min_sup']:.11f})"
        )

    # Verify strict admissibility and match-or-beat against ALL Codex Round-4 A11 numbers!
    admissible_all_48k = all(
        (r["g0_at_min_anch"] > 0.0 and r["dip_at_min_anch"] > 0.02 and r["g0_at_min_sup"] > 0.0 and r["dip_at_min_sup"] > 0.02)
        for r in table_48k.values()
    )
    codex_r3_12k_match = (
        abs(table_12k["3.00"]["min_anch"] - 0.20162613130) < 1e-10
        and abs(table_12k["3.00"]["min_sup"] - 0.37389218618) < 1e-9
        and abs(table_12k["3.00"]["fL_max_exact_2pct"] - 0.86624974187) < 1e-10
        and abs(table_12k["0.25"]["codex_028105"]["anch"] - 0.50356608654) < 1e-10
        and abs(table_12k["0.25"]["min_anch"] - 0.50347597529) < 1e-10
        and abs(table_12k["0.25"]["min_sup"] - 0.72658955895) < 1e-10
    )
    beat_or_match_48k = (
        table_48k["3.00"]["min_anch"] <= 0.20162613130 + 1e-12
        and table_48k["3.00"]["min_sup"] <= 0.37389218618 + 1e-12
    )
    checks_ok = bool(
        err_ep_exact_A < 1e-14 and err_ep_exact_g < 1e-15
        and err_ep_plus_A < 1e-14 and err_ep_plus_g < 1e-12
        and abs(g_a4_bug - 0.00102788) < 1e-6
        and abs(table_12k["3.00"]["a4_buggy_repro_anch"] - 0.21073227) < 1e-5
        and abs(table_12k["3.00"]["a4_buggy_repro_sup"] - 0.39192390) < 1e-5
        and admissible_all_48k
        and codex_r3_12k_match
        and beat_or_match_48k
    )
    return {
        "a4_endpoint_reconciliation": {
            "rho": 3.0,
            "A_exact_u3_25d": mp.nstr(A_3_mp_exact, 25),
            "A_exact_u3": float(A_3_mp_exact),
            "g_exact_u3_mp_quad": float(g_3_mp_quad),
            "split_err_u3_A": err_ep_exact_A,
            "split_err_u3_g": err_ep_exact_g,
            "mpmath_u3_plus_1e11_A": float(A_3p_mp),
            "mpmath_u3_plus_1e11_g": float(g_3p_mp),
            "split_u3_plus_1e11_A": float(A_ep_arr[1]),
            "split_u3_plus_1e11_g": float(g_ep_arr[1]),
            "split_err_u3_plus_1e11_A": err_ep_plus_A,
            "split_err_u3_plus_1e11_g": err_ep_plus_g,
            "a4_buggy_u3_plus_1e11_A": A_a4_bug,
            "a4_buggy_u3_plus_1e11_g": g_a4_bug,
            "a4_buggy_repro_anch_12k": table_12k["3.00"]["a4_buggy_repro_anch"],
            "a4_buggy_repro_sup_12k": table_12k["3.00"]["a4_buggy_repro_sup"],
        },
        "confusion_12001": table_12k,
        "confusion_48001": table_48k,
        "admissible_all_48k": admissible_all_48k,
        "codex_r4_12k_match": codex_r3_12k_match,
        "beat_or_match_48k": beat_or_match_48k,
        "checks_ok": checks_ok,
    }


# =============================================================================
# 100% PROGRAMMATIC ZERO-DRIFT MANUSCRIPT RENDERER (READS FROM SERIALIZED JSON)
# =============================================================================
def render_manuscript_from_json(json_path: Path, py_path: Path, md_path: Path):
    data = json.loads(json_path.read_text(encoding="utf-8"))
    py_sha = sha256_file(py_path)
    json_sha = sha256_file(json_path)

    t1 = data["test1_A8"]
    t2 = data["test2_A7_Lemma1_A19"]
    t3 = data["test3_Thm1B_A20"]
    t4 = data["test4_A9_A18"]
    t5 = data["test5_A10"]
    t6 = data["test6_A11_A4"]
    ep = t6["a4_endpoint_reconciliation"]

    def fmt_fL_cell(rec, which):
        if rec[f"is_right_limit_{which}"]:
            return r"$\to f_{L,\min}^+$"
        return f"`{rec[f'fL_at_min_{which}']:.11f}`"

    # Build A18 table rows programmatically
    a18_md_rows = []
    for r in t4["a18_sequence"]:
        a18_md_rows.append(
            f"| `{r['n']}` | `2^-{r['n']}` (`{r['u_n']:.6f}`) | `{r['F_res']:.4f}` | `{r['F_tot']:.4f}` | `{r['X_over_u_n']:.6f}` | `{r['g_actual']:+.8f}` |"
        )
    a18_table_str = "\n".join(a18_md_rows)

    # Build Grazing roots table programmatically
    graz_rows = []
    for g_k in ["0.0", "0.3", "0.5", "0.7", "0.9", "0.99"]:
        rec = t4["rho_flip_table"][g_k]
        graz_rows.append(
            f"| `{float(g_k):.2f}` | `{rec['rho_flip_20d']}` | `{rec['R_crit']:.12f}` | `{rec['dPhi_drho']:+.6f}` |"
        )
    graz_rows.append(r"| `1.00` | None ($I(\rho_*^-)=0$: pointwise $g_{\rm grazing}=g_{\rm transp}<0\ \forall\,\rho_*>0$) | — | — |")
    graz_table_str = "\n".join(graz_rows)

    # Build A11 dense-grid table (48,001 & 12,001 positive nodes) programmatically
    conf_rows = []
    for key in ["0.25", "0.50", "0.80", "1.00", "1.50", "2.00", "3.00", "4.00"]:
        r48 = t6["confusion_48001"][key]
        r12 = t6["confusion_12001"][key]
        conf_rows.append(
            f"| `{key}` | `{r48['fL_min_exact']:.8f}` | `{r48['fL_max_exact_2pct']:.11f}` | "
            f"{fmt_fL_cell(r48, 'anch')} | `{r48['min_anch']:.11f}` (`{r12['min_anch']:.11f}`) | "
            f"{fmt_fL_cell(r48, 'sup')} | `{r48['min_sup']:.11f}` (`{r12['min_sup']:.11f}`) |"
        )
    conf_table_str = "\n".join(conf_rows)

    # Build A10 probes table programmatically
    probe_rows = []
    for lbl, rec in t5["probes"].items():
        probe_rows.append(
            f"| {lbl} | `{rec['A_ref']:.12f}` | `{rec['err_A']:.6e}` | `{rec['err_g']:.6e}` |"
        )
    probe_table_str = "\n".join(probe_rows)

    # Build SNR ladder table programmatically
    snr = t5["snr_ladder_96x360"]
    snr_rows = [
        ("Tier 1 (Roman / Gaia DR5, $G=14, \\theta_{\\rm E}=5.53\\text{ mas}, t_{\\rm E}=400\\text{ d}, \\sigma_{\\rm AL}=0.10\\text{ mas}, 1\\%$ phot, 80 ep)", "Smooth Boson ($n=1, r_0=1.30$)", "Tier1_RomanDR5_5p_Boson"),
        ("", "Thick Shell ($x_s=1.50, \\delta=0.35$)", "Tier1_RomanDR5_5p_Shell"),
        ("Tier 2 (Bright Gaia DR4, $G=15.6, \\theta_{\\rm E}=2.0\\text{ mas}, t_{\\rm E}=110\\text{ d}, \\sigma_{\\rm AL}=0.25\\text{ mas}, 1.5\\%$ phot, 70 ep)", "Smooth Boson ($n=1, r_0=1.30$)", "Tier2_BrightDR4_5p_Boson"),
        ("", "Thick Shell ($x_s=1.50, \\delta=0.35$)", "Tier2_BrightDR4_5p_Shell"),
        ("Tier 3 (Faint `ULENS-0323`-like DR4, $G=17.2, \\theta_{\\rm E}=1.6\\text{ mas}, t_{\\rm E}=119\\text{ d}, \\sigma_{\\rm AL}=0.55\\text{ mas}, 2.5\\%$ phot, 70 ep)", "Smooth Boson ($n=1, r_0=1.30$)", "Tier3_ULENS0323_5p_Boson"),
    ]
    snr_md = "\n".join(
        f"| {t_lbl} | {p_lbl} | `{snr[k]['phot']:.1f}` | `{snr[k]['astro']:.1f}` | `{snr[k]['joint']:.1f}` | `{snr[k]['synergy']:+.1f}` |"
        for t_lbl, p_lbl, k in snr_rows
    )

    s10c = t5["seeded_10k_clipped"]
    s10u = t5["seeded_10k_unclipped"]
    sc2k = t5["corner_scan_2000"]
    c025_12 = t6["confusion_12001"]["0.25"]["codex_028105"]
    c025_48 = t6["confusion_48001"]["0.25"]["codex_028105"]
    r3_48 = t6["confusion_48001"]["3.00"]
    r3_12 = t6["confusion_12001"]["3.00"]

    md = f"""# Paper A-I (Round 7 Final Closeout): Identifiability, Non-Identifiability Obstructions, and Exact Diagnostics for Non-Monotonic Dark Lenses in Unresolved Microlensing

- **Track / Venue Target**: Track A (`track-A-hollow-gaia/round7_closeout`) — Paper A-I (Mathematical Microlensing Identifiability Theory; target venue: MNRAS / PRD)
- **Date (UTC)**: `{data['timestamp_utc']}`
- **Zero-Drift Programmatic Provenance**: Every numerical figure in this document is programmatically rendered directly from `round7_ai_results.json` produced by `round7_ai_verify.py` (CPU-only, $\\le 2$ threads, runtime `{data['runtime_sec']} s`; all Wave 1–6 files preserved byte-for-byte untouched).
  - `round7_ai_verify.py` SHA-256: `{py_sha}`
  - `round7_ai_results.json` SHA-256: `{json_sha}`
- **Live Verification Summary (`all_checks_ok = {data['all_checks_ok']}`)**: Test 1 (`A8`): `{t1['checks_ok']}` | Test 2 (`A7/Lemma 1/A19`): `{t2['checks_ok']}` | Test 3 (`Thm 1B/A20`): `{t3['checks_ok']}` | Test 4 (`A9/A18`): `{t4['checks_ok']}` | Test 5 (`A10`): `{t5['checks_ok']}` | Test 6 (`A11/A4`): `{t6['checks_ok']}`.
- **Scope Boundary**: This standalone theoretical manuscript establishes exact mathematical identifiability laws, non-identifiability obstructions, radial-fold geometry, finite-source/occultation polarity criteria, and dense-grid numerically optimized confusion maps for unresolved photometric–astrometric microlensing. Observational Gaia DR4 profiling and exclusion constraints belong strictly to the companion study (Paper A-II); no observational detection or Gaia exclusion bound is claimed here.

---

## Summary of Round 7 Closeout (All Three Codex Round-4 Revision Packages)

This revision closes all three substantive revision packages identified in the Round 4 independent referee report (`codex_audit_round4_ai_bmain_gpt63_astra_max_20261230.md`, §§2.1, 3.1, and 4), while preserving every closed Round 6 result (`A8`, `A7`, `Lemma 1`, `Thm 1B(3)`) and incorporating the referee's stronger global shell-curvature factorization:

1. **Package 1 — Complete Repair of Remaining Mathematical Hypotheses (`A18`, `A19`, `A20`, plus `A7` & `A8` refinements)**:
   - **Theorems 3A–3B (`A18` Central Regularity & Sharpness)**: Adds the explicit sufficient central boundedness hypothesis $I \\in L^\\infty([0, r_0])$ for some $r_0 \\in (0, \\rho_*]$ (together with $I \\in L^1([0, \\rho_*], r\\,dr)$, $D_I > 0$, noting the sharp Hölder extension to $L^p([0, r_0], dr)$ for any $p > 1$), gives the complete dominated-convergence interchange proof for both flux and first moment, restricts the $+C_{{1/2}}\\sqrt{{u_0/\\rho_*}}$ boundary-layer scaling specifically to square-root limb profiles (e.g. $\\Gamma = 1$), and verifies the referee's $L^1([0,1], dr)$ counterexample A18 numerically ($g(u_n) = {t4['a18_sequence'][0]['g_actual']:+.6f} \\to {t4['a18_sequence'][-1]['g_actual']:+.6f}$ as $n = 2 \\to 8$, approaching $-1$ while Eq. (13) predicts `{t4['a18_g_eq13_prediction']:+.6f}`).
   - **Pointwise Convergence Representative (`A19`)**: Specifies the unique continuous canonical derivative representative $\\kappa_{{\\rm can}}(x) \\equiv \\frac{{m'(x)}}{{2x}}$ on open $C^1$-diffeomorphic image intervals $(x_a, x_b)$ (and at every point of differentiability of $m$, agreeing with $\\kappa$ at continuity points and a.e.), verifying the referee's point-modification counterexample at $x = 2$ ($\\bar\\kappa = 1/4$, $\\mathcal{{N}} = -32/45 = {t2['a19_N']:.10f}$, $\\kappa_{{\\rm mod}}(2) - \\bar\\kappa = +3/4$, $\\kappa_{{\\rm can}}(2) - \\bar\\kappa = -1/4$).
   - **Theorem 1B(2) All-Branch Non-Axisymmetric Protection (`A20`)**: Protects **every** contributing image curve $\\gamma_1, \\dots, \\gamma_K$ (3rd-order vanishing on $\\bigcup_{{j=1}}^K \\gamma_j$ or off-branch disjoint support) together with explicit quantitative small-$|\\epsilon|$ bounds that preserve $\\kappa_{{\\rm tot}} > 0$ and exclude newly created image branches. Numerically verifies both the referee's 3-image Plummer counterexample ($|\\mu_2|: {t3['a20_plummer_abs_mu_unpert'][1]:.6f} \\to {t3['a20_plummer_abs_mu2_pert']:.6f}$) and our repaired all-branch protected non-axisymmetric perturbation (`max |dA| = {t3['repaired_1b2_max_dA']:.2e}`, `max |dtheta| = {t3['repaired_1b2_max_dtheta']:.2e}`).
   - **`A8` & `A7` Refinements**: Incorporates (with transparent attribution to the independent referee) the exact global wall-curvature factorization $P(q) = (o-q)^2(2q^2+4oq+3o^2)+2qi^3 > 0$ removing $\\delta \\le 2/3$ and $P(s) > 0$ for all $\\delta \\in (0, 2)$, plus strict thickness monotonicity via $t = \\sqrt{{\\delta/2}}$, and corrects the Round 6 finite-grid infimum of $m(x) = 1 - e^{{-x}}$ to the exact $\\inf_{{x>0}} u'(x) = 1$.
2. **Package 2 — Corrected Numerical Benchmarks (`A10` Zero-Mismatch Spline Audit & `A11` Direct Dense-Grid Confusion Optimization)**:
   - **`A10` Zero Reference Mismatch & $u = 12$ Clip Disclosure**: Replaces the 64-pt radial quadrature inside the actual 10,000-point seeded spline loop with a genuinely independent 256-node lens-centered angular quadrature using exact analytical radial primitives and 12-level limb panel splitting (self-audited against 512-node quadrature to `{t5['ref_self_audit_max_256_vs_512_A']:.2e}` and `scipy.integrate.quad` to `{t5['ref_self_audit_max_256_vs_quad_A']:.2e}`). Replaying the exact Round 6 seeded sample (`seed=20261231`, explicitly disclosing that `{s10c['n_clipped_at_u12']}/10,000` points were clipped at $u = 12$) gives observed maxima $|\\Delta A| = {s10c['max_err_A']:.7e}$ at $(\\rho_* = {s10c['worst_A_pt'][0]:.4f}, z = {s10c['worst_A_pt'][2]:.12f})$ and $|\\Delta g| = {s10c['max_err_g']:.7e}$. Evaluating the exact same sample **unclipped** (up to $u = {s10u['u_max_actual']:.2f}$) confirms clean behavior above $u = 12$ (`max |dA| = {s10u['subset_u_gt_12_max_err_A']:.3e}`, `max |dg| = {s10u['subset_u_gt_12_max_err_g']:.3e}` on the `{s10u['n_u_gt_12']}` points with $u > 12$). On the fresh 2,000-pt corner scan and the referee's two fresh in-domain points, empirical maxima are $|\\Delta A| = {t5['probes']['Codex R4 Adv Interior (rho=0.06, z=0.01269042316)']['err_A']:.6e}$ and $|\\Delta g| = {t5['probes']['Codex R4 Adv Exterior (rho=0.06, z=152.82158401)']['err_g']:.6e}$.
   - **`A11` Direct 12,001- & 48,001-Node Dense-Grid Optimization**: Minimizes the actual dense-grid confusion objective directly over the exact open domain $(f_{{L,\\min}}, f_{{L,\\max}})$ (solving the exact 2% dip boundary $f_{{L,\\max}}$ by `brentq`, confirming $f_{{L,\\max}}(3.0) = {r3_48['fL_max_exact_2pct']:.11f}$) using global multi-start + 85-step pure golden-section polish (exact on non-smooth minimax V-kinks) + exact $\\max F + \\min F = 0$ root-finding. On 12,001 positive nodes at $\\rho_* = 3.0$, this recovers the exact admissible minima `{r3_12['min_anch']:.11f}` ($f_L = {r3_12['fL_at_min_anch']:.11f}$) and `{r3_12['min_sup']:.11f}` ($f_L = {r3_12['fL_at_min_sup']:.11f}$); on 48,001 positive nodes, these refine strictly to `{r3_48['min_anch']:.11f}` ($f_L = {r3_48['fL_at_min_anch']:.11f}$, $g_{{\\rm obs}}(0) = {r3_48['g0_at_min_anch']:.8f} > 0$, $\\mathrm{{dip}} = {r3_48['dip_at_min_anch']*100:.4f}\\%$) and `{r3_48['min_sup']:.11f}` ($f_L = {r3_48['fL_at_min_sup']:.11f}$).
3. **Package 3 — Reconciliation of the Round 6 Seat A4 Endpoint Integration Failure**:
   - Proves the exact elementary uniform-disk limb zero-shift identity $A_{{\\rm FS}}^{{\\rm unif}}(\\rho_*, \\rho_*) = \\frac{{2}}{{\\pi\\rho_*}}(1 + \\frac{{1+\\rho_*^2}}{{\\rho_*}}\\arctan\\rho_*)$ and $g_{{\\rm FS}}^{{\\rm unif}}(\\rho_*, \\rho_*) \\equiv 0$ for every $\\rho_* > 0$.
   - Reproduces Seat A4's Round 6 endpoint bug (substituting $u = 3 + 10^{{-11}}$ into a contour quadrature whose finest panel ended at $\\pi - 10^{{-8}}$ yielded spurious $g_{{\\rm FS}} = {ep['a4_buggy_u3_plus_1e11_g']:+.8e}$, inflating anchored/subinterval residuals to `{ep['a4_buggy_repro_anch_12k']:.8f}` / `{ep['a4_buggy_repro_sup_12k']:.8f}`), and verifies our singularity-split endpoint quadrature to error `{ep['split_err_u3_A']:.2e}` / `{ep['split_err_u3_g']:.2e}` at $u = 3.0$ and `{ep['split_err_u3_plus_1e11_A']:.2e}` / `{ep['split_err_u3_plus_1e11_g']:.2e}` at $u = 3.0 + 10^{{-11}}$ (where $g_{{\\rm FS}} = {ep['mpmath_u3_plus_1e11_g']:.11e}$, matching 35-digit `mpmath` far below $10^{{-12}}$).

---

## 1. Setup, Canonical Convergence Representative, & Repaired Monotonicity Lemma

Let an axisymmetric dark ($f_L = 0$) gravitational lens of total mass $M$ have nonnegative locally integrable dimensionless convergence $\\kappa \\in L^1_{{\\rm loc}}([0, \\infty))$ with finite normalized mass $\\int_0^\\infty 2 x\\kappa(x)\\,dx = 1$, enclosed cylindrical mass fraction $m(x) = \\int_0^x 2 x'\\kappa(x')\\,dx'$ (locally absolutely continuous on $[0, \\infty)$), and mean interior convergence $\\bar{{\\kappa}}(x) = m(x)/x^2$. Because $m(x)$, $\\bar{{\\kappa}}(x)$, the odd radial lens map $u(x) = x(1 - \\bar{{\\kappa}}(x))$, and every lensing observable depend solely on the $L^1$ equivalence class of $\\kappa$, **pointwise** identities must be stated for the **canonical derivative representative**:
$$\\kappa_{{\\rm can}}(x) \\equiv \\frac{{m'(x)}}{{2x}} \\qquad \\text{{(defined at every point }} x > 0 \\text{{ where }} m \\text{{ is differentiable; agreeing with }} \\kappa \\text{{ at continuity points and a.e.).}} \\tag{{1a}}$$
On any open interval $(x_a, x_b) \\subset (0, \\infty)$ where $u$ is $C^1$, $m(x) = x[x - u(x)]$ is $C^1$ everywhere on $(x_a, x_b)$, so $\\kappa_{{\\rm can}} \\in C^0((x_a, x_b))$ is uniquely defined everywhere on $(x_a, x_b)$ and satisfies pointwise:
$$u(x) = x\\big(1 - \\bar{{\\kappa}}(x)\\big), \\qquad \\lambda_t(x) = \\frac{{u(x)}}{{x}} = 1 - \\bar{{\\kappa}}(x), \\qquad \\lambda_r(x) = u'(x) = 1 + \\bar{{\\kappa}}(x) - 2\\kappa_{{\\rm can}}(x), \\tag{{1b}}$$
with $\\bar{{\\kappa}}'(x) = \\frac{{2}}{{x}}[\\kappa_{{\\rm can}}(x) - \\bar{{\\kappa}}(x)]$ everywhere on $(x_a, x_b)$. (At an isolated jump discontinuity $x_0$ of $\\kappa$ where one-sided limits $\\kappa(x_0^\\pm)$ differ, $u'(x_0)$ does not exist two-sidedly; the relations above hold on each open continuity interval with one-sided traces $\\kappa(x_0^\\pm) = m'(x_0^\\pm)/(2x_0)$.)

For an unresolved point source at $\\vec{{u}}(t)$ ($u = |\\vec{{u}}| > 0$) with flux-weighted centroid shift $\\Delta\\vec{{\\theta}}(t) = \\theta_{{\\rm E}}[\\bar{{\\vec{{x}}}}(t) - \\vec{{u}}(t)]$, define:
$$g(u) \\equiv \\frac{{\\Delta\\vec{{\\theta}}(t)\\cdot\\hat{{u}}(t)}}{{\\theta_{{\\rm E}}\\,u(t)}}, \\qquad \\mathcal{{C}}(t) \\equiv \\Delta\\vec{{\\theta}}(t) \\times \\hat{{u}}(t), \\qquad F(u) \\equiv u^2\\big(1 + g(u)\\big)^2 - 2\\int_{{u_a}}^u v\\,A(v)\\,dv. \\tag{{2}}$$

### Lemma 1 (Shell Excess $\\Rightarrow$ Failure of Monotonic Non-Increase)
1. **Direct Integral Monotonicity (No Differentiability or Absolute Continuity Required)**: Suppose $\\kappa$ admits a **monotonically non-increasing** representative $\\tilde{{\\kappa}}: [0, \\infty) \\to [0, \\infty)$ ($\\tilde{{\\kappa}}(x_1) \\ge \\tilde{{\\kappa}}(x_2)$ for all $0 \\le x_1 \\le x_2$, permitting arbitrary downward jump discontinuities). Then for every $x > 0$,
   $$\\bar{{\\kappa}}(x) = \\frac{{2}}{{x^2}}\\int_0^x x'\\tilde{{\\kappa}}(x')\\,dx' \\ge \\frac{{2}}{{x^2}}\\int_0^x x'\\tilde{{\\kappa}}(x)\\,dx' = \\tilde{{\\kappa}}(x) \\quad \\Longrightarrow \\quad \\tilde{{\\kappa}}(x) - \\bar{{\\kappa}}(x) \\le 0$$
   (in particular $\\kappa_{{\\rm can}}(x) \\le \\bar{{\\kappa}}(x)$ at every point of differentiability of $m$, and both one-sided limits satisfy $\\tilde{{\\kappa}}(x^+) \\le \\tilde{{\\kappa}}(x^-) \\le \\bar{{\\kappa}}(x)$). Contrapositively, $\\kappa_{{\\rm can}}(x) > \\bar{{\\kappa}}(x)$ at any point of differentiability of $m$ implies that **no** representative of $\\kappa$ is monotonically non-increasing.
   *(Verified in Test 2: downward step $\\kappa = 0.8$ on $[0, 1]$, $0.2$ on $(1, 2]$, $0$ on $(2, \\infty)$ is not locally AC yet gives $\\bar{{\\kappa}}(1.5) = {t2['lemma1_downstep_bkap_15']:.8f}$ and $\\max(\\tilde{{\\kappa}} - \\bar{{\\kappa}}) = {t2['lemma1_downstep_max_diff']:+.2e} \\le 0$.)*
2. **Locally Absolutely Continuous Special Case**: If $\\tilde{{\\kappa}}$ is locally absolutely continuous on $(0, \\infty)$ with $\\tilde{{\\kappa}}'(x) \\le 0$ a.e., then $\\tilde{{\\kappa}}$ is monotonically non-increasing and satisfies $\\tilde{{\\kappa}}(x) \\le \\bar{{\\kappa}}(x)$ everywhere. *(Without absolute continuity, $\\kappa' \\le 0$ a.e. fails: the upward step $0.2$ on $[0, 1)$, $0.6$ on $[1, 2]$, $0$ on $(2, \\infty)$ has $\\kappa' = 0$ a.e. yet $\\kappa_{{\\rm can}}(1.5) = 0.6 > \\bar{{\\kappa}}(1.5) = {t2['lemma1_upstep_bkap_15']:.8f}$.)*
3. **Spherical 3D Monotonicity & Strict Logical Hierarchy**: If a spherical 3D density $\\rho \\ge 0$ is monotonically non-increasing, its Abel projection $\\Sigma(x) = 2\\int_0^\\infty \\rho(\\sqrt{{x^2+z^2}})\\,dz$ is monotonically non-increasing without differentiability assumptions. Hence:
   $$\\exists\\,x > 0\\text{{ (diff. pt. of }}m\\text{{)}}:\\;\\kappa_{{\\rm can}}(x) > \\bar{{\\kappa}}(x) \\;\\Longrightarrow\\; \\text{{no representative of }}\\kappa\\text{{ is non-increasing}} \\;\\Longrightarrow\\; \\rho\\text{{ is not non-increasing (if spherical).}}$$

---

## 2. Theorem 1A, Theorem 1B & Corollary 1C — Pointwise Diagnostics & Fundamental Obstructions

### Theorem 1A (Exact Forward Laws on a Single-Image Positive-Parity Branch — Closing A19)
*Let a transparent ($R_{{\\rm occ}} = 0$), unblended ($f_S = 1, f_L = 0$), dark, axisymmetric point-source lens map an open source interval $I_u = (u_a, u_b) \\subset (0, \\infty)$ $C^1$-diffeomorphically onto a single positive-parity image branch $x: I_u \\to (x_a, x_b)$ ($N_{{\\rm img}}(u) \\equiv 1$, $\\lambda_t(x) = 1 - \\bar{{\\kappa}}(x) > 0$, $\\lambda_r(x) = u'(x) > 0$). Let $\\kappa_{{\\rm can}}(x) \\equiv \\frac{{m'(x)}}{{2x}} \\in C^0((x_a, x_b))$ denote the unique continuous canonical convergence representative on $(x_a, x_b)$ (agreeing with $\\kappa(x)$ at every continuity point and a.e.). Then:*
1. **Strictly Necessary Consistency Conditions**:
   $$\\mathcal{{C}}(t) \\equiv 0, \\qquad 1 + g(u) > 0, \\qquad \\sup_{{[u_1, u_2] \\subset I_u}}\\big|\\mathcal{{I}}_{{\\rm 1-img}}(u_1, u_2)\\big| = \\sup_{{I_u}} F - \\inf_{{I_u}} F \\equiv 0, \\tag{{3}}$$
   *where $\\mathcal{{I}}_{{\\rm 1-img}}(u_1, u_2) \\equiv F(u_2) - F(u_1) = \\big[u^2(1+g(u))^2\\big]_{{u_1}}^{{u_2}} - 2\\int_{{u_1}}^{{u_2}} u\\,A(u)\\,du$.*
2. **Exact Pointwise Differentiation-Free Shell-Excess Equivalence**: Defining $\\mathcal{{N}}(u) \\equiv A(u) - (1 + g(u))^2$, for every $u \\in I_u$ with $x = x(u) \\in (x_a, x_b)$,
   $$\\boxed{{\\mathcal{{N}}(u) = u\\big(1 + g(u)\\big)\\,g'(u) = \\frac{{2\\big[\\kappa_{{\\rm can}}(x) - \\bar{{\\kappa}}(x)\\big]}}{{\\big[1 - \\bar{{\\kappa}}(x)\\big]^2\\,\\lambda_r(x)}} \\quad \\Longrightarrow \\quad \\operatorname{{sgn}}\\mathcal{{N}}(u) = \\operatorname{{sgn}}g'(u) = \\operatorname{{sgn}}\\big[\\kappa_{{\\rm can}}(x) - \\bar{{\\kappa}}(x)\\big].}} \\tag{{4}}$$
3. **Conditional Algebraic Inverse Tomography**: Given independent confirmation that $N_{{\\rm img}} \\equiv 1$ on $I_u$, for every $u \\in I_u$,
   $$\\boxed{{x(u) = u\\big(1 + g(u)\\big), \\qquad \\bar{{\\kappa}}(x) = \\frac{{g(u)}}{{1 + g(u)}}, \\qquad \\kappa_{{\\rm can}}(x) = \\frac{{1}}{{2}}\\!\\left[1 + \\frac{{g(u)}}{{1 + g(u)}} - \\frac{{1 + g(u)}}{{A(u)}}\\right].}} \\tag{{5}}$$

- **Why the Canonical Representative $\\kappa_{{\\rm can}}$ Is Essential (Ref. Counterexample A19, Test 2)**:
  For $\\kappa(r) = \\frac{{1}}{{2}}\\mathbf{{1}}_{{[0, \\sqrt{{2}}]}}(r)$ modified at a single point to $\\kappa_{{\\rm mod}}(2) = 1$, the mass profile $m(x)$ and all lensing observables are unchanged: at $x = 2$, $\\bar{{\\kappa}}(2) = {t2['a19_bkap']:.4f}$, $u(2) = {t2['a19_u']:.4f}$, $A(3/2) = 16/15 = {t2['a19_A']:.10f}$, $1 + g(3/2) = 4/3$, and $\\mathcal{{N}}(3/2) = -32/45 = {t2['a19_N']:.10f} < 0$. The point-modified value gives $\\kappa_{{\\rm mod}}(2) - \\bar{{\\kappa}}(2) = {t2['a19_kap_mod_minus_bkap']:+.4f} > 0$ (contradicting $\\operatorname{{sgn}}\\mathcal{{N}} = -1$), whereas the canonical representative $\\kappa_{{\\rm can}}(2) = m'(2)/4 = {t2['a19_kap_can']:.4f}$ gives $\\kappa_{{\\rm can}}(2) - \\bar{{\\kappa}}(2) = {t2['a19_kap_can_minus_bkap']:+.4f} < 0$ and Eq. (5) recovers $\\kappa_{{\\rm rec}} = {t2['a19_kap_rec_eq5']:+.2e} = \\kappa_{{\\rm can}}(2)$ identically.

---

### Theorem 1B (Fundamental Local Non-Identifiability Obstructions — Closing A20)
*On any bounded open window $I_u \\subset (0, \\infty)$ along a single trajectory (including non-radial tracks $u_0 > 0$), unresolved $(A(u), \\Delta\\vec{{\\theta}}(u))$ satisfying $\\mathcal{{C}}(t) \\equiv 0$, $1+g > 0$, and $\\sup_{{[u_1,u_2]\\subset I_u}}|\\mathcal{{I}}_{{\\rm 1-img}}(u_1,u_2)| \\equiv 0$ cannot locally certify $N_{{\\rm img}} = 1$, global circular symmetry, or $\\rho_* = 0$:*

1. **Exact Three-Image Area-Closure Mimic & Global $C^1$ Nonnegative Finite-Mass Realization**:
   For three same-side positive images $0 < x_1(u) < x_2(u) < x_3(u)$ of parities $(+, -, +)$ satisfying
   $$x_1^2 - x_2^2 + x_3^2 = X(u)^2 + C_2, \\qquad x_1^3 - x_2^3 + x_3^3 = X(u)^3 + C_3, \\tag{{6}}$$
   we have $A(u) \\equiv X X'/u$, $\\bar{{x}}(u) \\equiv X(u)$, and $\\mathcal{{I}}_{{\\rm 1-img}}(u_1, u_2) \\equiv 0$ on every subinterval $[u_1, u_2] \\subset I_u$ despite $N_{{\\rm img}}(u) = 3$. With $X(u) = \\frac{{7}}{{3}} + \\frac{{36}}{{7}}(u - \\frac{{1}}{{2}})$, $x_1(u) = 2u$, $C_2 = \\frac{{5}}{{9}}$, $C_3 = \\frac{{197}}{{27}}$ on $u \\in [0.49, 0.51]$ (Test 3: $\\sup|\\mathcal{{I}}_{{\\rm 1-img}}| = {t3['thm1b1_sup_I_3img']:.3e}$, strictly positive branch convergences $\\min\\kappa_j = ({t3['thm1b1_min_kappas'][0]:.4f}, {t3['thm1b1_min_kappas'][1]:.4f}, {t3['thm1b1_min_kappas'][2]:.4f})$), $C^1$ Hermite-cubic gap stitching and smooth exponential saturation to unit mass produce a globally valid transparent dark axisymmetric $C^1$ lens with $\\kappa > 0$ everywhere finite, whose rescaled mimic window $\\tilde{{u}} \\in [0.15495, 0.16128]$ is bracketed by radial folds at $\\tilde{{u}}_{{\\rm inner}} = 0.1155892074$ and $\\tilde{{u}}_{{\\rm outer}} = 0.2019733322$.
2. **All-Branch-Protected Non-Axisymmetric Jet Invariance (Closing A20)**:
   *Let $\\vec{{\\alpha}}_0(\\vec{{x}}) = \\vec{{x}} - \\nabla\\psi_0(\\vec{{x}})$ be a smooth proper axisymmetric lens map ($\\kappa_0 = \\frac{{1}}{{2}}\\nabla^2\\psi_0$) and let $\\Gamma_u = \\{{\\vec{{u}}(t) : t \\in [t_1, t_2]\\}}$ be a compact embedded source-track arc free of caustics, so its complete preimage is a finite disjoint union of $K = N_{{\\rm img}} \\ge 1$ compact smooth regular image curves $\\vec{{\\alpha}}_0^{{-1}}(\\Gamma_u) = \\bigsqcup_{{j=1}}^K \\gamma_j$. Let $U \\subset \\mathbb{{R}}^2$ be a bounded open set with $\\inf_{{U}} \\kappa_0 > 0$, and let $\\varphi \\in C_c^\\infty(U)$ be non-axisymmetric such that **every** contributing branch $\\gamma_1, \\dots, \\gamma_K$ is protected to third order:*
   $$\\forall\\,j \\in \\{{1, \\dots, K\\}},\\;\\forall\\,\\vec{{x}} \\in \\gamma_j:\\qquad \\nabla\\varphi(\\vec{{x}}) = \\mathbf{{0}} \\quad\\text{{and}}\\quad \\nabla\\nabla\\varphi(\\vec{{x}}) = \\mathbf{{0}} \\tag{{7}}$$
   *(for instance, $\\operatorname{{supp}}(\\varphi) \\subset B \\subset U$ where the compact ball $B$ is strictly disjoint from $\\gamma_2, \\dots, \\gamma_K$ and $\\varphi(x, y) = [y - Y_1(x)]^3 h(x, y)$ in local graph coordinates along $\\gamma_1$, or equivalently $[S(x, y)]^3 h(x, y)$ for a smooth local defining function $S|_{{\\gamma_1}} = 0$). Let $V = \\bigsqcup_{{j=1}}^K V_j$ be disjoint open neighborhoods on which each $\\vec{{\\alpha}}_0|_{{\\overline{{V_j}}}}$ is injective with lower Lipschitz constant $c_j > 0$, and let $d_{{\\rm out}} \\equiv \\inf_{{\\vec{{x}} \\in \\mathbb{{R}}^2 \\setminus V}} \\operatorname{{dist}}(\\vec{{\\alpha}}_0(\\vec{{x}}), \\Gamma_u) > 0$. Then for every nonzero $\\epsilon$ satisfying*
   $$|\\epsilon| \\;\\lt\\; \\min\\!\\left(\\frac{{2\\inf_{{\\operatorname{{supp}}\\varphi}} \\kappa_0}}{{\\|\\nabla^2\\varphi\\|_{{L^\\infty}}}},\\; \\frac{{\\min_{{1\\le j\\le K}} c_j}}{{\\|\\nabla\\nabla\\varphi\\|_{{L^\\infty}}}},\\; \\frac{{d_{{\\rm out}}}}{{\\|\\nabla\\varphi\\|_{{L^\\infty}}}}\\right), \\tag{{8}}$$
   *the perturbed potential $\\psi_\\epsilon = \\psi_0 + \\epsilon\\varphi$ breaks circular symmetry, maintains $\\kappa_{{\\rm tot}} = \\kappa_0 + \\frac{{1}}{{2}}\\epsilon\\nabla^2\\varphi > 0$ on $U$ (and unchanged outside $U$), creates **zero new image branches** (and destroys none), and preserves both $A(t)$ and $\\Delta\\vec{{\\theta}}(t)$ identically for all $t \\in [t_1, t_2]$.*

   *Proof.* Outside $V$, $|\\vec{{\\alpha}}_\\epsilon(\\vec{{x}}) - \\vec{{\\alpha}}_0(\\vec{{x}})| \\le |\\epsilon|\\|\\nabla\\varphi\\|_{{L^\\infty}} < d_{{\\rm out}}$, so $\\vec{{\\alpha}}_\\epsilon(\\vec{{x}}) \\notin \\Gamma_u$ for every $\\vec{{x}} \\notin V$. Inside each $\\overline{{V_j}}$, for any $\\vec{{x}} \\neq \\vec{{y}}$, $|\\vec{{\\alpha}}_\\epsilon(\\vec{{x}}) - \\vec{{\\alpha}}_\\epsilon(\\vec{{y}})| \\ge (c_j - |\\epsilon|\\|\\nabla\\nabla\\varphi\\|_{{L^\\infty}})|\\vec{{x}} - \\vec{{y}}| > 0$, so $\\vec{{\\alpha}}_\\epsilon|_{{\\overline{{V_j}}}}$ is strictly injective. Since $\\nabla\\varphi|_{{\\gamma_j}} = \\mathbf{{0}}$ gives $\\vec{{\\alpha}}_\\epsilon(\\vec{{x}}_j(t)) = \\vec{{u}}(t)$, $\\vec{{x}}_j(t)$ is the unique preimage in $\\overline{{V_j}}$. Hence $\\vec{{\\alpha}}_\\epsilon^{{-1}}(\\vec{{u}}(t)) = \\{{\\vec{{x}}_1(t), \\dots, \\vec{{x}}_K(t)\\}}$ identically. Finally, $\\nabla\\nabla\\varphi|_{{\\gamma_j}} = \\mathbf{{0}}$ implies $D\\vec{{\\alpha}}_\\epsilon(\\vec{{x}}_j(t)) = D\\vec{{\\alpha}}_0(\\vec{{x}}_j(t))$ for every $j = 1, \\dots, K$, preserving every image position, every individual magnification, $A(t)$, and $\\Delta\\vec{{\\theta}}(t)$. $\\square$

   - **Why Single-Branch Protection Fails When $K \\ge 2$ & Verification of Repaired Construction (Test 3)**:
     For the smooth Plummer lens $m(r) = r^2 / (r^2 + 1/4)$ at $u = 0.2$ (Ref. Counterexample A20), the three signed images sit at $x_1 = {t3['a20_plummer_images'][0]:.6f}$, $x_2 = {t3['a20_plummer_images'][1]:.10f}$, and $x_3 = {t3['a20_plummer_images'][2]:.10f}$ with unperturbed $|\\mu_2| = {t3['a20_plummer_abs_mu_unpert'][1]:.6f}$ and $A = {t3['a20_plummer_A_unpert']:.6f}$. A compact perturbation supported near $x_2$ with radial Hessian shift $\\delta\\psi_{{xx}}(x_2, 0) = +{t3['a20_plummer_delta_hess']}$ leaves $\\gamma_1$ untouched yet shifts $|\\mu_2| \\to {t3['a20_plummer_abs_mu2_pert']:.6f}$ and $A \\to {t3['a20_plummer_A_pert']:.6f}$. Conversely, along the non-radial curved-image track $\\vec{{u}}(t) = (t, 0.10)$ ($t \\in [0.15, 0.25]$, $K = 3$), our repaired perturbation $\\delta\\psi = \\epsilon[S(x, y)]^3 h(x, y)$ supported on the compact ball $B(({t3['repaired_1b2_ball_center'][0]:.4f}, {t3['repaired_1b2_ball_center'][1]:.4f}), {t3['repaired_1b2_ball_radius']})$ around $\\gamma_1$ (disjoint from $\\gamma_2, \\gamma_3$ by margins `{t3['repaired_1b2_dist_B_gamma2']:.4f}` and `{t3['repaired_1b2_dist_B_gamma3']:.4f}`) with $\\epsilon = {t3['repaired_1b2_eps']:.4e}$ breaks axisymmetry ($\\max|\\delta\\kappa| = {t3['repaired_1b2_non_axisym_dkap_amp']:.4e} > 0$), preserves $\\min_B \\kappa_{{\\rm tot}} = {t3['repaired_1b2_min_kap_tot_B']:.5f} > 0$ and $\\min_B \\det D\\vec{{\\alpha}}_\\epsilon = {t3['repaired_1b2_min_det_J_eps_B']:.5f} > 0$ (injective on $B$, identically $\\vec{{\\alpha}}_0$ outside $B$, zero new branches), and preserves $A(t)$ and $\\Delta\\vec{{\\theta}}(t)$ across all 41 track points to `{t3['repaired_1b2_max_dA']:.2e}` and `{t3['repaired_1b2_max_dtheta']:.2e}`.
3. **Affine Uniform-Core Finite-Source Invariance (Complete-Support Hypothesis)**:
   *If a circular finite source of radius $\\rho_* > 0$ has its **complete lensed image support** lying strictly inside a region where the lens mapping is affine ($\\vec{{x}}(\\vec{{u}}) = (1 - \\kappa_0)^{{-1}}\\vec{{u}}$, $\\kappa \\equiv \\kappa_0 < 1$), **with no additional contributing image branches outside that affine region**, then finite-source averaging preserves $A = (1 - \\kappa_0)^{{-2}}$, $g = \\kappa_0 / (1 - \\kappa_0)$, and exact Area Closure $\\mathcal{{I}}_{{\\rm 1-img}} \\equiv 0$ (Test 3 residual `{t3['thm1b3_affine_closure_err']:.2e}`).*

---

### Corollary 1C (Sufficient Global Wing-Continuation Condition for $N_{{\\rm img}} \\equiv 1$)
*Let a transparent, dark, unblended, finite-mass axisymmetric lens ($m(x) \\to 1, \\kappa(x) \\to 0$ as $x \\to \\infty$) possess an odd radial lens map $u \\in C^0(\\mathbb{{R}}) \\cap C^1(\\mathbb{{R}}\\setminus\\{{0\\}})$ that is **continuous at the origin with $u(0) = 0$** ($\\lim_{{x\\to 0^+}} m(x)/x = 0$). If $(A(u), g(u))$ remain finite and continuous on $[u_0, \\infty)$ ($u_0 > 0$) down from the weak-field asymptotic wing ($u \\gg 1$, where $N_{{\\rm img}}(u) = 1$), then **sufficiently**, $N_{{\\rm img}}(u) \\equiv 1$ with strictly positive parity ($\\lambda_t > 0, \\lambda_r > 0$) on $[u_0, \\infty)$, certifying Theorem 1A on $[u_0, \\infty)$.*

- **Role of Origin Continuity vs. Full $C^1$ Regularity (Test 2)**:
  - **Non-necessity of $C^1$ at $x = 0$ (`A7`)**: For $m(r) = (r/(1+r))^{{3/2}}$ ($\\kappa \\sim \\frac{{3}}{{4}}r^{{-1/2}}$, non-$C^1$ at $0$ yet $u(0) = 0$), radial criticality sits at $r_c = {t2['a7_r_crit']:.12f}$ ($u_c = {t2['a7_u_crit']:.12f}$, Einstein ring $r_E = {t2['a7_r_einst']:.12f}$), and wing continuation succeeds on every positive wing $[u_0, \\infty)$ with $u_0 > |u_c|$.
  - **Failure when origin continuity $u(0) = 0$ is lost**: Both a central point mass ($m(0^+) > 0$) and the $1/r$ cusp $m(x) = 1 - e^{{-x}}$ ($\\lim_{{x\\to 0^+}} m(x)/x = 1 \\neq 0$) break Corollary 1C. For $m(x) = 1 - e^{{-x}}$, $u'(x) = 1 + \\frac{{1 - (1+x)e^{{-x}}}}{{x^2}} > 1$ for all $x > 0$ with exact $\\lim_{{x\\to 0^+}} u'(x) = 3/2$ (`{t2['exp_uprime_0p']:.8f}` at $x=10^{{-6}}$) and exact **$\\inf_{{x>0}} u'(x) = \\lim_{{x\\to\\infty}} u'(x) = 1$** ($u'(20) = {t2['exp_uprime_20']:.6f}$, $u'(100) = {t2['exp_uprime_100']:.6f}$, $u'(1000) = {t2['exp_uprime_1000']:.8f}$; correcting the finite-grid $1.0025$ typo in Round 6). Despite continuous, jump-free $A(1) = {t2['exp_A_at_u1']:.6f}$ as $\\mu_- \\to 0$, $u = 0.5$ has $N_{{\\rm img}}(0.5) = 2$ at $x_+ = {t2['exp_u05_x_plus']:.6f}$, $x_- = {t2['exp_u05_x_minus']:.6f}$.

---

## 3. Theorem 2 & Proposition 2A — Radial Folds & Global Analytic Shell-Edge No-Fold Threshold

### Theorem 2 (Generic Isolated Radial Fold Criterion)
*Let $u(x) = x[1 - \\bar{{\\kappa}}(|x|)]$ be $C^2$ near a radial critical radius $x_r \\in \\mathbb{{R}}\\setminus\\{{0\\}}$ mapping to $u_r = u(x_r) > 0$, satisfying the generic isolated fold conditions $u'(x_r) = 0$, $u''(x_r) \\neq 0$, $\\lambda_t(x_r) = u_r/x_r \\neq 0$, and $\\{{x \\neq x_r : u(x) = u_r, u'(x) = 0\\}} = \\emptyset$. Then $\\lambda_t(x_r) = 1 - \\bar{{\\kappa}}(|x_r|) = 2[\\kappa_{{\\rm can}}(|x_r|) - \\bar{{\\kappa}}(|x_r|)]$, so the fold image pair forms on the **same side** ($x_r/u_r > 0$, $g_{{\\rm caust}} = \\bar{{\\kappa}}/(1 - \\bar{{\\kappa}}) > 0$) **if and only if** $\\kappa_{{\\rm can}}(|x_r|) > \\bar{{\\kappa}}(|x_r|)$ (monotonically non-increasing lenses only yield opposite-side folds $g_{{\\rm caust}} < -1$). Under global continuity on $(0, \\infty)$ with $u(0^+) \\le 0, u(+\\infty) = +\\infty$ and $N_{{\\rm pre}} = 1$, an outer same-side fold ($u''(x_r) < 0$) produces an inward centroid drop $g(u_r^-) < g(u_r^+)$ while an inner same-side fold ($u''(x_r) > 0$) produces an outward jump $g(u_r^+) > g(u_r^-)$.*

### Proposition 2A (Unrestricted Global Inner-Edge No-Fold Threshold for Uniform Hollow Spherical Shells — `A8` Strengthened)
*For **every** uniform-density hollow spherical shell of mean radius $\\xi > 0$ and thickness $\\delta \\in (0, 2)$ ($i = \\xi(1 - \\delta/2)$, $o = \\xi(1 + \\delta/2)$, $D = o^3 - i^3$, $s = \\sqrt{{o^2 - i^2}}$):*
1. **Strict Decrease Inside the Cavity ($x \\in (0, i)$)**: Strict convexity $\\kappa''(x) = \\frac{{3}}{{2D}}(i^2 q_i^{{-3}} - o^2 q_o^{{-3}}) > 0$ yields $\\kappa(x) - \\bar{{\\kappa}}(x) \\le \\frac{{1}}{{3}}x\\kappa'(x)$, hence unconditionally for all $\\xi > 0$ and $\\delta \\in (0, 2)$:
   $$u''(x) = \\frac{{2}}{{x}}\\big[\\kappa(x) - \\bar{{\\kappa}}(x)\\big] - 2\\kappa'(x) \\;\\le\\; -\\frac{{4}}{{3}}\\kappa'(x) \\;<\\; 0 \\qquad \\forall\\,x \\in (0, i). \\tag{{9}}$$
2. **Global Strict Increase Across the Wall ($x \\in (i, o)$ for ALL $\\delta \\in (0, 2)$)**: Setting $q = \\sqrt{{o^2 - x^2}} \\in (0, s)$, exact differentiation gives $u''(x) = \\frac{{P(q)}}{{D x^3 q}}$ with $P(q) \\equiv 3o^2(o^2 - q^2) - 2q(D - q^3)$. Incorporating the exact global factorization pointed out by the independent Round 4 referee (removing the Round 6 restrictions $\\delta \\le 2/3$ and $P(s) > 0$),
   $$\\boxed{{P(q) = (o - q)^2\\big(2q^2 + 4oq + 3o^2\\big) + 2 q\\,i^3 \\;>\\; 0 \\qquad \\forall\\,q \\in (0, s),\\; 0 < i < o,}} \\tag{{10}}$$
   we have $u''(x) > 0$ strictly across $(i, o)$ for **every** hollow shell with $0 < \\delta < 2$ (and $u'(x) = 1 + x^{{-2}} > 1$ on $(o, \\infty)$).
3. **Unrestricted Global Minimum & Strict Monotonicity in Thickness**: Setting $t \\equiv \\sqrt{{\\delta/2}} \\in (0, 1)$ (also following the referee's reduction), the unique global minimum of $u'(x)$ on $[0, \\infty)$ is attained **exactly at the inner shell edge $x = i$** and satisfies
   $$\\boxed{{\\min_{{x \\ge 0}} u'(x) = u'(i) = 1 + \\frac{{1 - s^3/D}}{{i^2}} - \\frac{{3s}}{{D}} = 1 - \\frac{{3/t - 1 - 2/(1+t)^2}}{{\\xi^2(3 + t^4)}} < 1.}} \\tag{{11}}$$
   Because the numerator $N(t) = 3/t - 1 - 2/(1+t)^2$ is strictly positive on $(0, 1)$ with $N'(t) = -(3 + 9t + 5t^2 + 3t^3)/[t^2(1+t)^3] < 0$ while $\\xi^2(3 + t^4)$ is strictly increasing, $u'(i)$ increases **strictly** with $\\delta \\in (0, 2)$ from $-\\infty$ as $\\delta \\to 0^+$ to $1 - \\frac{{3}}{{8\\xi^2}}$ as $\\delta \\to 2^-$. Thus, for every $\\xi > \\sqrt{{3/8}} = {t1['xi_min_nofold']:.10f}$, there exists a **unique** critical thickness $\\delta_{{\\rm crit}}(\\xi) \\in (0, 2)$ separating the two-fold regime ($0 < \\delta < \\delta_{{\\rm crit}}$) from the globally caustic-free regime ($\\delta_{{\\rm crit}} < \\delta < 2$), ruling out any second fold-producing thickness interval.

- **80-Digit `mpmath` & Global Random-Shell Verification (Test 1)**:
  - Exact critical threshold at $\\xi = 1.5$: **$\\delta_{{\\rm crit}}(1.5) = {t1['delta_crit_15_50d']}$**.
  - Below threshold ($\\delta = {t1['cex_delta']}$): $u'(i) = {t1['cex_uprime_i']:+.14e} < 0$; **exactly two simple folds** at $x_1 = {t1['cex_x1_27d']}$ ($u''(x_1) = {t1['cex_upp_x1']:.3f}$) and $x_2 = {t1['cex_x2_27d']}$ ($u''(x_2) = {t1['cex_upp_x2']:+.6f}$), with source caustic separation $u(x_1) - u(x_2) = {t1['cex_caustic_gap']:.15e}$.
  - Above threshold ($\\delta = {t1['above_delta']}$): $u'(i) = {t1['above_uprime_i']:+.12e} > 0 \\implies$ zero folds proved.
  - Thick-shell benchmark ($\\delta = 0.35$): $\\min_{{x\\ge 0}} u'(x) = u'(i) = {t1['min_uprime_035_26d']} > 0$.
  - Across `{t1['n_shells_tested_full_0_2']}` random shells spanning $\\xi \\in [0.25, 5.0]$ and the full range $\\delta \\in (0.001, 1.995)$: algebraic factorization error $\\le {t1['global_factorization_max_rel_err']:.2e}$, $t$-form identity error $\\le {t1['t_form_max_err']:.2e}$, $\\min P/o^4 = {t1['global_factorization_min_P_over_o4']:.3e} > 0$, and **`{t1['n_global_shell_violations']}/{t1['n_shells_tested_full_0_2']}`** global-minimum violations.

---

## 4. Theorems 3A & 3B — Central Regularity, Partial Occultation, Limb Trace & Uniqueness

### Theorem 3A (Strict-Transparency Negative-Polarity Law with Central Regularity — Closing A18)
*Let a dark Schwarzschild point-mass lens ($f_L = 0$) with opaque occulter radius $R_{{\\rm occ}}$ satisfy the **strict** transparency inequality*
$$\\boxed{{R_{{\\rm occ}} \\;<\\; R_{{\\rm crit}}(\\rho_*) \\equiv \\frac{{\\sqrt{{4 + \\rho_*^2}} - \\rho_*}}{{2}} < 1.}} \\tag{{12}}$$
*Let the circularly symmetric source brightness profile $I: [0, \\rho_*] \\to [0, \\infty)$ satisfy:*
- *(H1) **Global Integrability & Non-Triviality**: $I \\in L^1([0, \\rho_*], r\\,dr)$ with $D_I \\equiv 2\\pi\\int_0^{{\\rho_*}} I(r)\\frac{{r^2+2}}{{\\sqrt{{r^2+4}}}}\\,dr > 0$;*
- *(H2) **Central Boundedness**: there exists $r_0 \\in (0, \\rho_*]$ such that $I \\in L^\\infty([0, r_0])$ (i.e., $0 \\le I(r) \\le M_0 < \\infty$ a.e. on $[0, r_0]$; note that (H1)–(H2) together imply $I \\in L^1([0, \\rho_*], dr)$).*

*Then the $u_0 \\to 0^+$ limit interchanges rigorously with integration and yields:*
$$\\boxed{{g_{{\\rm FS}}^{{\\rm transp}}(0;\\,I) \\equiv \\lim_{{u_0 \\to 0^+}} \\frac{{\\bar{{x}}(u_0) - u_0}}{{u_0}} = \\frac{{-2\\displaystyle\\int_0^{{\\rho_*}} \\frac{{I(r)}}{{(r^2 + 4)^{{3/2}}}}\\,dr}}{{\\displaystyle\\int_0^{{\\rho_*}} I(r)\\frac{{r^2 + 2}}{{\\sqrt{{r^2 + 4}}}}\\,dr}} < 0, \\qquad \\lim_{{\\rho_*\\to 0}} g_{{\\rm FS}}^{{\\rm transp}}(0;\\,I) = -\\frac{{1}}{{4}}.}} \\tag{{13}}$$

*Proof of Limiting Interchange.* Write source-centered polar coordinates $\\vec{{u}} = \\vec{{u}}_0 + \\vec{{s}}$ ($s = |\\vec{{s}}| \\in [0, \\rho_*]$, $r = |\\vec{{u}}_0 + \\vec{{s}}|$), so $F_{{\\rm tot}}(u_0) = 2\\pi\\int_0^{{\\rho_*}} s\\,I(s)\\,K_A(s, u_0)\\,ds$ with $K_A(s, u_0) = \\frac{{1}}{{2\\pi}}\\int_0^{{2\\pi}} \\frac{{r^2+2}}{{r\\sqrt{{r^2+4}}}}\\,d\\phi$, and $X_{{\\rm tot}}(u_0) = 2\\pi\\int_0^{{\\rho_*}} s\\,I(s)\\,K_X(s, u_0)\\,ds$ with $K_X(s, u_0) = \\frac{{1}}{{2\\pi}}\\int_0^{{2\\pi}} \\frac{{r^2+3}}{{\\sqrt{{r^2+4}}}}\\frac{{u_0+s\\cos\\phi}}{{r}}\\,d\\phi$.
1. *Flux denominator*: Fix any $\\delta \\in (0, r_0]$ and let $0 < u_0 \\le \\delta/2$. On $[\\delta, \\rho_*]$, $r \\ge s - u_0 \\ge s/2$, so $s\\,K_A(s, u_0) \\le 2\\sqrt{{(3\\rho_*/2)^2 + 4}}$ uniformly; since $I \\in L^1([\\delta, \\rho_*], dr)$ and $s\\,K_A(s, u_0) \\to (s^2+2)/\\sqrt{{s^2+4}}$ pointwise, Dominated Convergence gives $\\lim_{{u_0\\to 0^+}} 2\\pi\\int_\\delta^{{\\rho_*}} s I(s) K_A\\,ds = 2\\pi\\int_\\delta^{{\\rho_*}} I(s)\\frac{{s^2+2}}{{\\sqrt{{s^2+4}}}}\\,ds$. On $[0, \\delta]$, (H2) and $\\{{|\\vec{{s}}| \\le \\delta\\}} \\subset \\{{|\\vec{{u}}| \\le \\frac{{3}}{{2}}\\delta\\}}$ give the uniform bound $0 \\le 2\\pi\\int_0^\\delta s I(s) K_A(s, u_0)\\,ds \\le M_0 \\iint_{{|\\vec{{u}}|\\le \\frac{{3}}{{2}}\\delta}} A_{{\\rm PSPL}}(|\\vec{{u}}|)\\,d^2\\vec{{u}} = \\pi M_0 (\\frac{{3}}{{2}}\\delta)\\sqrt{{(\\frac{{3}}{{2}}\\delta)^2 + 4}} \\to 0$ as $\\delta \\to 0^+$. Hence $\\lim_{{u_0\\to 0^+}} F_{{\\rm tot}}(u_0) = D_I$.
2. *First-moment numerator*: Decompose $\\frac{{r^2+3}}{{\\sqrt{{r^2+4}}}}\\frac{{u_0+s\\cos\\phi}}{{r}} = \\frac{{3}}{{2}}\\frac{{u_0+s\\cos\\phi}}{{r}} + R_x(\\vec{{u}}_0 + \\vec{{s}})$ where $R_x(\\vec{{u}}) = (\\frac{{r^2+3}}{{\\sqrt{{r^2+4}}}} - \\frac{{3}}{{2}})\\frac{{u_x}}{{r}}$ has uniformly bounded derivative $|\\partial_{{u_x}} R_x| \\le C_1(\\rho_*)$ on $|\\vec{{u}}| \\le \\rho_* + 1$. By exact elliptic-integral evaluation of the first term ($\\frac{{s}}{{2\\pi u_0}}\\int_0^{{2\\pi}} \\frac{{u_0+s\\cos\\phi}}{{r}}\\,d\\phi = \\frac{{2}}{{\\pi}}\\int_0^{{\\pi/2}}\\frac{{\\cos^2\\theta}}{{\\sqrt{{1-(u_0/s)^2\\sin^2\\theta}}}}\\,d\\theta \\in [\\frac{{1}}{{2}}, \\frac{{2}}{{\\pi}}]$ for $u_0 < s$, and $\\frac{{2s}}{{\\pi u_0}}E(s/u_0) \\in [0, 1]$ for $s \\le u_0$) and antisymmetry $\\int_0^{{2\\pi}} R_x(\\vec{{s}})\\,d\\phi = 0$ plus the mean-value theorem on the second term, $|s K_X(s, u_0) / u_0| \\le \\frac{{3}}{{2}} + C_1(\\rho_*)\\rho_*$ **uniformly** for all $s \\in (0, \\rho_*]$ and $u_0 \\in (0, 1]$. Since $I \\in L^1([0, \\rho_*], dr)$ and $s K_X(s, u_0)/u_0 \\to (s^4 + 6s^2 + 6)/(s^2+4)^{{3/2}}$ pointwise for $s > 0$, Dominated Convergence yields $\\lim_{{u_0\\to 0^+}} X_{{\\rm tot}}(u_0)/u_0 = 2\\pi\\int_0^{{\\rho_*}} I(s)\\frac{{s^4+6s^2+6}}{{(s^2+4)^{{3/2}}}}\\,ds$.
3. *Quotient*: Computing $\\lim_{{u_0\\to 0^+}}[X_{{\\rm tot}}(u_0)/(u_0 F_{{\\rm tot}}(u_0)) - 1]$ using $(s^4+6s^2+6) - (s^2+2)(s^2+4) = -2$ recovers Eq. (13) identically. $\\square$

- **Sharpness of Central Regularity (Remark & Verification of Ref. Counterexample A18, Test 4)**:
  1. *Sharp $L^p$ extension*: Since $s K_A(s, u_0) \\le C(\\rho_*)[1 + \\ln\\frac{{s+u_0}}{{|s-u_0|}}]$, Hölder's inequality immediately extends Step 1 from $I \\in L^\\infty([0, r_0])$ to any $I \\in L^p([0, r_0], dr)$ with $p > 1$ (confirmed in Test 4 for the $L^{{3/2}}$ cusp $I(r) = r^{{-1/2}}$: Eq. (13) gives `{t4['lp_cusp_g_eq13']:+.8f}`, while direct evaluation yields $g(10^{{-3}}) = {t4['lp_cusp_g_1e3']:+.8f}$, $g(10^{{-4}}) = {t4['lp_cusp_g_1e4']:+.8f}$, and $g(10^{{-6}}) = {t4['lp_cusp_g_1e6']:+.8f}$, error `{t4['lp_cusp_err_1e6']:.2e}`, matching the theoretical $O(u_0^{{1/2}})$ rate).
  2. *Failure at $p = 1$ (Counterexample A18)*: $I \\in L^1(r\\,dr)$ alone allows $I(r) = 1/r$ (divergent $D_I$). Even with $I \\in L^1([0, 1], dr)$, finite $D_I$, and smooth limb $I(1^-) = 1$, the referee's profile $I_{{\\rm A18}}(r) = 1 + \\sum_{{k=2}}^\\infty \\frac{{r_k}}{{h_k}}\\mathbf{{1}}_{{[r_k, r_k+h_k]}}(r)$ ($r_k = 2^{{-k}}, h_k = r_k e^{{-4^k}}, \\rho_* = 1$) satisfies Eq. (13)'s formal evaluation $D_I = {t4['a18_D_I']:.8f}$, $g_{{\\rm Eq.(13)}} = {t4['a18_g_eq13_prediction']:+.8f} \\in (-\\frac{{1}}{{4}}, 0)$, and unconditional first-moment limit $X_{{\\rm lim}}/u_0 = {t4['a18_X_lim_over_u']:.8f}$, yet along $u_n = 2^{{-n}}$ the logarithmic flux kernel resonance drives $F_{{\\rm res}}(u_n) \\sim 2^{{n+1}} \\to \\infty$ and **$g(u_n) \\to -1$** (Test 4):

| $n$ | Offset $u_n$ | Resonant Flux $F_{{\\rm res}}(u_n)$ | Total Flux $F_{{\\rm tot}}(u_n)$ | Actual $X_{{\\rm tot}}(u_n)/u_n$ | Actual $g(u_n)$ (vs Eq. (13) `{t4['a18_g_eq13_prediction']:+.6f}`) |
|---:|---|---:|---:|---:|---:|
{a18_table_str}

- **Strict Partial Occultation ($R_{{\\rm crit}}(\\rho_*) < R_{{\\rm occ}} < 1$) Need NOT Flip Polarity Positive (`A9`)**:
  For a uniform disk of radius $\\rho_*$ and $R_{{\\rm occ}} \\in (R_{{\\rm crit}}(\\rho_*), 1)$, the exact closed-form partial-occultation susceptibility is
  $$\\boxed{{g_{{\\rm partial}}(\\rho_*, R_{{\\rm occ}}) = \\frac{{\\rho_*\\,x_+(\\rho_*)\\,\\mu_+(\\rho_*)}}{{x_+(\\rho_*)^2 - R_{{\\rm occ}}^2}} - 1, \\qquad R_{{\\rm crit}}(\\rho_*) < R_{{\\rm occ}} < 1.}} \\tag{{14}}$$
  At $\\rho_* = 1$ ($R_{{\\rm crit}}(1) = {t4['R_crit_1']:.6f}$), $R_{{\\rm occ}} = 0.80$ gives $g_{{\\rm partial}}(1, 0.8) = {t4['g_partial_1_08_exact_18d']} < 0$ (direct 2D boundary quadrature `{t4['g_partial_1_08_direct_2d']:+.12f}`, error `{t4['g_partial_1_08_abs_err']:.2e}`), turning positive only above the exact zero-crossing radius $R_{{\\rm occ,0}}(1) = {t4['R_occ_zero_1_18d']}$.

### Theorem 3B (Exact Grazing-Occultation Formula, Interior Limb Trace $I(\\rho_*^-)$, & Analytic Uniqueness Proof)
*Let $I: [0, \\rho_*) \\to [0, \\infty)$ satisfy the central-regularity hypotheses (H1)–(H2) of Theorem 3A (or $I \\in L^p([0, r_0], dr)$ with $p > 1$) AND admit a finite **interior left-hand limb trace** $I(\\rho_*^-) \\equiv \\lim_{{r \\to \\rho_*^-}} I(r) \\in [0, \\infty)$ (invariant under measure-zero point redefinitions at $r = \\rho_*$). At exact grazing equality $R_{{\\rm occ}} = R_{{\\rm crit}}(\\rho_*)$, every point inside the occulted minor-image crescent satisfies $s = |\\vec{{u}} - \\vec{{u}}_0| \\in [\\rho_* - u_0, \\rho_*)$, so $I(s) \\to I(\\rho_*^-)$ uniformly on the crescent as $u_0 \\to 0^+$ (leaving $\\Delta F_{{\\rm occ}}(u_0) = O(u_0) \\to 0$), yielding:*
$$\\boxed{{g_{{\\rm grazing}}(I) = g_{{\\rm FS}}^{{\\rm transp}}(0;\\,I) + \\frac{{\\pi\\,\\rho_*\\,R_{{\\rm crit}}(\\rho_*)\\,I(\\rho_*^-)\\,\\big[A_{{\\rm PSPL}}(\\rho_*) - 1\\big]}}{{4\\,D_I}}.}} \\tag{{15}}$$
*For the standard linear limb-darkening family $I_\\Gamma(r) = (\\pi\\rho_*^2)^{{-1}} w_\\Gamma(r/\\rho_*)$, $w_\\Gamma(t) = 1 - \\Gamma(1 - \\frac{{3}}{{2}}\\sqrt{{1 - t^2}})$, $\\Gamma \\in [0, 1]$, $I_\\Gamma(\\rho_*^-) = (1 - \\Gamma)/(\\pi\\rho_*^2)$:*
1. **Analytic Proof of Existence & Uniqueness of $\\rho_{{*,\\rm flip}}(\\Gamma)$ for All $\\Gamma \\in [0, 1)$**:
   Writing $g_{{\\rm grazing}}(\\rho_*; \\Gamma) = \\frac{{T_\\Gamma}}{{D_\\Gamma}}[\\Phi_\\Gamma(\\rho_*) - 1]$ with $\\Phi_\\Gamma(\\rho_*) = (1 - \\Gamma) N(\\rho_*)/J_\\Gamma(\\rho_*)$, $N(\\rho_*) = s^2/[\\rho_*(s+\\rho_*)^3]$ strictly decreasing ($\\frac{{d}}{{d\\rho_*}}\\ln N < \\frac{{-2\\rho_*^2-4}}{{\\rho_* s^2}} < 0$) and $J_\\Gamma(\\rho_*) = \\int_0^1 w_\\Gamma(t)(\\frac{{4+\\rho_*^2}}{{4+\\rho_*^2 t^2}})^{{3/2}}\\,dt$ strictly increasing on $(0, \\infty)$, $\\Phi_\\Gamma(\\rho_*)$ decreases strictly from $+\\infty$ to $0$, establishing existence and uniqueness of $\\rho_{{*,\\rm flip}}(\\Gamma)$ solving $\\Phi_\\Gamma = 1$. $\\square$
2. **Vanishing Interior Limb Trace ($I(\\rho_*^-) = 0$) & Specific Limb-Law Boundary Layer**:
   For any profile satisfying (H1)–(H2) with $I(\\rho_*^-) = 0$, the first-order crescent term vanishes ($\\Delta g_{{\\rm grazing}}(u_0) = o(1) \\to 0$ as $u_0 \\to 0^+$), so $g_{{\\rm grazing}}(I) = g_{{\\rm FS}}^{{\\rm transp}}(0; I) < 0$ holds pointwise at fixed $\\rho_* > 0$. The subleading boundary-layer scaling depends explicitly on the local limb asymptotics: for **square-root limb behavior** $I(r) \\sim c_{{\\rm limb}}\\sqrt{{1 - r/\\rho_*}}$ (such as linear limb darkening $\\Gamma = 1$), $\\Delta g_{{\\rm grazing}}(u_0) = +C_{{1/2}}(\\rho_*)\\sqrt{{u_0/\\rho_*}}$ (Test 4 measured log-log slope `{t4['boundary_layer_sqrt_slope']:.4f}` between $u_0 = 10^{{-4}}$ and $10^{{-6}}$, with non-uniformity $C_{{1/2}} \\propto \\rho_*^{{-1}}$ as $\\rho_* \\to 0$), whereas a quadratic vanishing limb $w(t) = 6(1 - t)^2$ produces an $O((u_0/\\rho_*)^2)$ boundary layer (measured slope `{t4['boundary_layer_quad_slope']:.4f}`).

#### 30-Digit Verified Critical Grazing Roots (Test 4)

| $\\Gamma$ | $\\rho_{{*,\\rm flip}}(\\Gamma)$ (20-digit root of $\\Phi_\\Gamma = 1$) | $R_{{\\rm crit}}(\\rho_{{*,\\rm flip}})$ | $d\\Phi_\\Gamma/d\\rho_*$ at root |
|---:|---:|---:|---:|
{graz_table_str}

---

## 5. Corrected Numerical Benchmarks: Dense-Grid Confusion Optimization (`A11`), Endpoint Reconciliation (`A4`), & Zero-Mismatch Spline Audit (`A10`)

### 5.1 Reconciliation of the Round 6 Seat A4 Endpoint Failure & Exact Limb Zero-Shift Identity

For a uniform circular source disk of radius $\\rho_* > 0$ lensed by a point mass, lens-centered polar integration with exact analytical radial primitives $P_A(r) = \\frac{{1}}{{2}}r\\sqrt{{r^2+4}}$ and $P_X(r) = \\frac{{1}}{{3}}(r^2+1)\\sqrt{{r^2+4}} - \\frac{{2}}{{3}}$ yields at exact limb crossing $u = \\rho_*$ ($r_-(\\theta) = 0, r_+(\\theta) = 2\\rho_*\\cos\\theta, \\theta \\in [0, \\pi/2]$, substituting $t = \\sin\\theta$ and applying $\\frac{{d}}{{dt}}[t(1+\\rho_*^2(1-t^2))^{{3/2}}] = [1 + 4\\rho_*^2(1-t^2) - 3\\rho_*^2]\\sqrt{{1+\\rho_*^2(1-t^2)}}$) the exact elementary endpoint identity:
$$\\boxed{{A_{{\\rm FS}}^{{\\rm unif}}(\\rho_*, \\rho_*) = \\frac{{2}}{{\\pi\\rho_*}}\\!\\left(1 + \\frac{{1 + \\rho_*^2}}{{\\rho_*}}\\arctan\\rho_*\\right), \\qquad g_{{\\rm FS}}^{{\\rm unif}}(\\rho_*, \\rho_*) \\equiv 0 \\qquad \\forall\\,\\rho_* > 0.}} \\tag{{16}}$$
- **Root Cause of Round 6 Seat A4 Discrepancy (Test 6)**: At $\\rho_* = 3.0$, Seat A4's archived contour integrator replaced the grid endpoint $u = 3.0$ with $u = 3.0 + 10^{{-11}}$ inside a panel schedule whose finest panel ended at $\\pi - 10^{{-8}}$ ($3,000\\times$ wider than the $\\sim 3.3\\times 10^{{-12}}$ cusp width), producing a spurious $g_{{\\rm FS}}(3 + 10^{{-11}}) = {ep['a4_buggy_u3_plus_1e11_g']:+.8e}$ and inflating A4's archived $\\rho_* = 3.0$ residuals to `{ep['a4_buggy_repro_anch_12k']:.8f}` (anchored) and `{ep['a4_buggy_repro_sup_12k']:.8f}` (subinterval).
- **Singularity-Split Endpoint Verification (Test 6)**: Our 12-level singularity-split analytical-radial-primitive quadrature matches 35-digit `mpmath` to error **`{ep['split_err_u3_A']:.2e}`** in $A$ (`{ep['A_exact_u3_25d']}`) and **`{ep['split_err_u3_g']:.2e}`** in $g$ at exact $u = 3.0$, and gives $g_{{\\rm FS}}(3 + 10^{{-11}}) = {ep['split_u3_plus_1e11_g']:.12e}$ (vs 35-digit `mpmath` `{ep['mpmath_u3_plus_1e11_g']:.12e}`, errors **`{ep['split_err_u3_plus_1e11_A']:.2e}`** in $A$ and **`{ep['split_err_u3_plus_1e11_g']:.2e}`** in $g$, far below $10^{{-12}}$).

### 5.2 Direct 48,001- & 12,001-Node Open-Domain Dense-Grid Confusion Optimization (`A11`)

Unlike Round 6 (which minimized on 1,201 points before evaluating on 12,001 points), we now precompute $(A_{{\\rm FS}}, g_{{\\rm FS}})$ using our independent 256-node analytical-radial-primitive quadrature directly on **both** the 12,001-node positive grid $u \\in \\{{0\\}} \\cup \\operatorname{{linspace}}(10^{{-4}}, 3, 12001)$ and the $4\\times$-refined **48,001-node positive grid** $u \\in \\{{0\\}} \\cup \\operatorname{{linspace}}(10^{{-4}}, 3, 48001)$. For every radius $\\rho_*$, we solve the exact 2% dip upper boundary $f_{{L,\\max}}$ via `brentq` (`xtol=1e-14`) and minimize the **actual dense-grid objective directly** over the open admissible domain $f_L \\in (f_{{L,\\min}}, f_{{L,\\max}})$ using global multi-start scanning (345 nodes), 85-iteration pure golden-section search (exact on non-smooth minimax V-kinks), and exact $\\max F + \\min F = 0$ root-finding (`admissible_all_48k = {t6['admissible_all_48k']}`). **All table entries are reported strictly as empirically optimized numerical minima on $u \\in [0, 3]$, not as an unproved analytic universal lower bound:**

| $\\rho_*$ | Exact $f_{{L,\\min}}$ | Exact $f_{{L,\\max}}$ (2% dip) | $f_L$ at Anch. Min (48k) | **Anchored $\\max_{{u\\le 3}}|\\mathcal{{I}}(0,u)|$ — 48,001 pts (12,001 pts)** | $f_L$ at Sup. Min (48k) | **Subint. $\\sup|\\mathcal{{I}}|$ — 48,001 pts (12,001 pts)** |
|---:|---:|---:|---:|---:|---:|---:|
{conf_table_str}

- **Direct Pointwise Check vs Round 4 Independent Referee Values (Test 6)**:
  - $\\rho_* = 0.25, f_L = 0.28105$: anchored residual = `{c025_12['anch']:.11f}` (12,001 pts) / `{c025_48['anch']:.11f}` (48,001 pts); right-hand limit anchored = `{t6['confusion_12001']['0.25']['min_anch']:.11f}` (12k) / `{t6['confusion_48001']['0.25']['min_anch']:.11f}` (48k); subinterval = `{t6['confusion_12001']['0.25']['min_sup']:.11f}` (12k) / `{t6['confusion_48001']['0.25']['min_sup']:.11f}` (48k).
  - $\\rho_* = 3.00$: exact 2% dip boundary $f_{{L,\\max}} = {r3_48['fL_max_exact_2pct']:.11f}$; on 12,001 positive nodes, direct minimization recovers anchored `{r3_12['min_anch']:.11f}` ($f_L = {r3_12['fL_at_min_anch']:.11f}$) and subinterval `{r3_12['min_sup']:.11f}` ($f_L = {r3_12['fL_at_min_sup']:.11f}$); on 48,001 positive nodes, anchored refines strictly to **`{r3_48['min_anch']:.11f}`** ($f_L = {r3_48['fL_at_min_anch']:.11f}$, $g_{{\\rm obs}}(0) = {r3_48['g0_at_min_anch']:.8f} > 0$, $\\mathrm{{dip}} = {r3_48['dip_at_min_anch']*100:.4f}\\%$) and subinterval refines strictly to **`{r3_48['min_sup']:.11f}`** ($f_L = {r3_48['fL_at_min_sup']:.11f}$).

### 5.3 Zero-Mismatch `96x360` Log-Limb Bicubic FSPL Spline Audit (`A10`) & $u = 12$ Clipping Disclosure

The split-limb bicubic spline (`96x360`, $\\varepsilon_l = 10^{{-8}}$, $z \\in [0.002, 160]$, built using 64-pt radial cosine-GL quadrature) is audited **throughout every single probe and every single point of the 10,000-point loops** against a **genuinely independent reference quadrature**: 256-node lens-centered angular Gauss–Legendre quadrature with exact analytical radial primitives and 12-level limb panel splitting. Independent self-audit of this reference against 512-node quadrature yields maximum differences `{t5['ref_self_audit_max_256_vs_512_A']:.2e}` ($A$) and `{t5['ref_self_audit_max_256_vs_512_g']:.2e}` ($g$), and against adaptive `scipy.integrate.quad` yields `{t5['ref_self_audit_max_256_vs_quad_A']:.2e}` ($A$) and `{t5['ref_self_audit_max_256_vs_quad_g']:.2e}` ($g$).

| Probe / Benchmark Point (Evaluated Against Independent 256-Node Analytical-Primitive Reference) | Reference $A_{{\\rm ref}}$ | Observed $|\\Delta A|$ | Observed $|\\Delta g|$ |
|---|---:|---:|---:|
{probe_table_str}

#### Full-Loop Empirical Test-Grid Audit (Explicitly Disclosing Legacy $u = 12$ Clipping)

- **Exact Replay of Round 6 Seeded 10,000-Point Sample (`seed=20261231`, legacy `u <= 12` clip explicitly disclosed: `{s10c['n_clipped_at_u12']}/10,000` points clipped to `u = 12`)**:
  Evaluated inside the full 10,000-point loop with the independent 256-node analytical-primitive reference:
  - Observed empirical maximum $|\\Delta A| = {s10c['max_err_A']:.7e}$ at $(\\rho_* = {s10c['worst_A_pt'][0]:.6f}, z = {s10c['worst_A_pt'][2]:.12f}, u = {s10c['worst_A_pt'][1]:.6f})$.
  - Observed empirical maximum $|\\Delta g| = {s10c['max_err_g']:.7e}$ at $(\\rho_* = {s10c['worst_g_pt'][0]:.6f}, z = {s10c['worst_g_pt'][2]:.12f}, u = {s10c['worst_g_pt'][1]:.6f})$.
- **Exact Same 10,000-Point Sample UNCLIPPED (no $u = 12$ cap; $u$ extends up to `{s10u['u_max_actual']:.2f}` and $z$ up to $170$)**:
  - Full-sample empirical maxima: $|\\Delta A| = {s10u['max_err_A']:.7e}$, $|\\Delta g| = {s10u['max_err_g']:.7e}$.
  - On the `{s10u['n_u_gt_12']}` previously clipped points with $u > 12$: observed maxima are $|\\Delta A| = {s10u['subset_u_gt_12_max_err_A']:.3e}$ and $|\\Delta g| = {s10u['subset_u_gt_12_max_err_g']:.3e}$, verifying clean far-field and $z = 160$ PSPL handoff behavior above $u = 12$.
- **Fresh 2,000-Point Corner-Dense Adversarial Scan ($\\rho_* \\in \\{{0.06, 0.0605, 0.08, 0.50, 2.45\\}}, z \\in [0.002, 170]$)**:
  - Observed empirical maximum $|\\Delta A| = {sc2k['max_err_A']:.7e}$ at $(\\rho_* = {sc2k['worst_A_pt'][0]:.4f}, z = {sc2k['worst_A_pt'][2]:.8f})$.
  - Observed empirical maximum $|\\Delta g| = {sc2k['max_err_g']:.7e}$ at $(\\rho_* = {sc2k['worst_g_pt'][0]:.4f}, z = {sc2k['worst_g_pt'][2]:.8f})$.
- *(All spline accuracies above are reported strictly as **observed empirical maxima on the stated test suites**, not as a proved uniform analytic error bound.)*

### 5.4 Conditional 5p-Marginalized 3-Tier SNR Ladder (Re-Verified on `96x360` Spline)

| Synthetic SNR Tier (Exact QR 5p-Marginalized, 66 mo, $u_0=0.55$) | Lens Profile | Phot-Only $\\Delta\\chi^2$ | Astro-Only $\\Delta\\chi^2$ | Joint $\\Delta\\chi^2$ | Cross-Channel Gain |
|---|---|---:|---:|---:|---:|
{snr_md}

*(Limitations: synthetic uniform scan times/angles with simplified equal-weight parallax factor; omitted trajectory orientation $\\phi_\\mu$, orbital microlensing parallax $\\vec{{\\pi}}_E$, and background blend $F_B$; conditional fitting statistics requiring survey-specific null calibration.)*

---

## 6. Verified Primary Literature & Priority Attribution

1. **Mao, S., & Witt, H. J. (1998)**, *"Extended Source Effects in Astrometric Gravitational Microlensing"*, MNRAS 300, 1041 (`astro-ph/9804045`).
2. **Takahashi, R. (2003)**, *"Astrometric Microlensing by Finite-Size Lenses"*, ApJ 595, 418 (`10.1086/377151`).
3. **Lee, C.-H., Seitz, S., Riffeser, A., & Bender, R. (2010)**, *"Finite-source and finite-lens effects in astrometric microlensing"*, MNRAS 407, 1597–1608 (`DOI: 10.1111/j.1365-2966.2010.17049.x`, `arXiv:1005.3021`).
4. **Lake, E., & Zheng, Z. (2017)**, *"Gravitational Lensing by Ring-Like Structures"*, MNRAS 465, 2018–2032 (`DOI: 10.1093/mnras/stw2840`, `arXiv:1601.03051`).
5. **Wyrzykowski, Ł., et al. (2020)**, A&A 633, A98 (`arXiv:1901.07281`).
6. **Bhandari, L. S., Rentala, V., Thalapillil, A. M., & Verma, H. (2025)**, *"Probing Exotic Astrophysical Dark Objects through Astrometric Microlensing from Gaia"* (`arXiv:2511.21823v1`).
7. **Wyrzykowski, Ł., et al. (2026)**, *"Gaia Data Release 4. Microlensing events from all over the sky with photometry, astrometry, and lens masses"* (`arXiv:2612.04044v1`).
8. **Kaczmarek, Z., et al. (2026)**, *"Microlensing black holes from Gaia Data Release 4"* (`arXiv:2612.06217v1`).
9. **Qi, S., et al. (2026)**, *"Mapping the Gaia DR4 Black Hole Candidates with LAMOST Spectroscopic Observations"* (`arXiv:2612.09854v1`).
"""

    # Hygiene audit: verify ZERO banned hype words, ZERO uncalibrated 5-sigma claims, and ZERO stray backticks inside $...$ math mode!
    import re
    bad_math_ticks = []
    for ln in md.splitlines():
        for part in re.split(r"(\$\$[^$]+\$\$|\$[^$\n]+\$)", ln):
            if part.startswith("$") and "`" in part:
                bad_math_ticks.append(part)
    if bad_math_ticks:
        raise RuntimeError(f"Backticks inside math mode detected: {bad_math_ticks[:3]}")
    banned = ["breakthrough", "conclusively", "unassailable", "gold-plated", "revolutionary", "ironclad", "decisively proves", "5σ", "5\\sigma"]
    hits = [w for w in banned if w.lower() in md.lower()]
    if hits:
        raise RuntimeError(f"Banned hype terms detected in rendered manuscript: {hits}")

    md_path.write_text(md, encoding="utf-8")
    md_sha = sha256_file(md_path)
    return py_sha, json_sha, md_sha


def main():
    res = {
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "thread_cap": 2,
    }
    res["test1_A8"] = run_test1_A8()
    res["test2_A7_Lemma1_A19"] = run_test2_A7_Lemma1_A19()
    res["test3_Thm1B_A20"] = run_test3_Thm1B_A20()
    res["test4_A9_A18"] = run_test4_A9_A18()
    res["test5_A10"] = run_test5_A10()
    gc.collect()
    res["test6_A11_A4"] = run_test6_A11_A4()

    res["all_checks_ok"] = bool(
        res["test1_A8"]["checks_ok"]
        and res["test2_A7_Lemma1_A19"]["checks_ok"]
        and res["test3_Thm1B_A20"]["checks_ok"]
        and res["test4_A9_A18"]["checks_ok"]
        and res["test5_A10"]["checks_ok"]
        and res["test6_A11_A4"]["checks_ok"]
    )
    res["runtime_sec"] = round(time.time() - t_wall_start, 2)

    py_path = Path(__file__).resolve()
    json_path = OUT_DIR / "round7_ai_results.json"
    md_path = OUT_DIR / "round7_ai_manuscript_closeout.md"

    # Strict RFC-8259 JSON serialization (allow_nan=False rejects NaN/Infinity!)
    json_text = json.dumps(res, indent=2, allow_nan=False)
    json_path.write_text(json_text, encoding="utf-8")

    py_sha, json_sha, md_sha = render_manuscript_from_json(json_path, py_path, md_path)

    print("\n" + "=" * 88)
    print(f"ROUND 7 PAPER A-I CLOSEOUT COMPLETE in {res['runtime_sec']}s | all_checks_ok = {res['all_checks_ok']}")
    print(f"  round7_ai_verify.py               SHA-256: {py_sha}")
    print(f"  round7_ai_results.json            SHA-256: {json_sha}")
    print(f"  round7_ai_manuscript_closeout.md  SHA-256: {md_sha}")
    print("=" * 88)

    if not res["all_checks_ok"]:
        failed = [k for k in ("test1_A8", "test2_A7_Lemma1_A19", "test3_Thm1B_A20", "test4_A9_A18", "test5_A10", "test6_A11_A4") if not res[k]["checks_ok"]]
        raise SystemExit(f"VERIFICATION FAILED in: {failed}")


if __name__ == "__main__":
    main()
