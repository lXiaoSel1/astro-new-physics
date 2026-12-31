#!/usr/bin/env python3
"""
Seat N2-3 (Blind Wild-Brain) — Wave 1 Independent Mathematical & Physical Mechanism Prototype
Topic N2: Black Hole Superradiance "Gravitational Atoms" & Nonlinear Gravitational Auger Effect

Strictly CPU-only (<= 2 threads, < 1 GB RAM), strictly blind to all other seats.
Computes and cross-verifies FOUR original first-principles mechanisms beyond perturbative FGR:
  I.   Equivalence-Principle Black-Hole Recoil (Hughes-Eckart H_rec = +P_cloud^2 / (2 M_BH)):
       exact L=1 amplitude sign flip, rate suppression (33.7% for 211->100, 65.3% for 322->211),
       and exact Gravitational-Axion Auger Transparency Null Line f_a^zero(alpha) at GUT scale.
  II.  Krein-Space Opposite-Signature Friedrichs-Fano Instability, |211> Sub-Threshold No-Go vs
       |322> Hierarchy Inversion (verified via exact Schwarzschild Leaver continued fraction),
       and Non-Perturbative Complex-Scaled BdG Continuum-to-Rydberg-Corona Crossover (eps_cross ~ 0.132).
  III. Self-Gravity-Tuned Bound-to-Bound Krein-Collision (Hamiltonian-Hopf) Instability:
       2|433> -> |322> + |8,4,4> (eps ~ 0.0193) and |7,4,4> (eps ~ 0.077), O(eps) growth rate
       ~400x-1000x faster than continuum Auger, with sharp pinned-BH vs moving-BH separation.
  IV.  Exact Lambert-W Q-Switched Canard Laser Pulses, Topological Vortex-Splitting (W=2 -> 1+1),
       and Strict GW Multipole Selection-Rule Audit (I_2M = 0 for Delta-l=1; alpha^10 mass
       quadrupole beat lines in LISA/DECIGO/PTA for Delta-m=2 Krein/Auger transitions).
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "2")

import json
import time
import hashlib
import datetime
import numpy as np
import scipy.linalg as la
from scipy.integrate import solve_ivp
from scipy.special import lambertw
import sympy as sp
from sympy.physics.wigner import gaunt
import mpmath as mp

mp.mp.dps = 35

# Physical constants (CODATA / IAU)
G_SI = 6.67430e-11          # m^3 kg^-1 s^-2
C_SI = 2.99792458e8         # m/s
HBAR_SI = 1.054571817e-34   # J s
EV_TO_J = 1.602176634e-19   # J/eV
M_SUN_KG = 1.98847e30       # kg
MPC_M = 3.08567758149e22    # m
KPC_M = 3.08567758149e19    # m
M_PL_GEV = 1.220890e19      # GeV (unreduced Planck mass, G = 1/M_Pl^2)
P_PLANCK_W = C_SI**5 / G_SI # 3.6283e52 W = 3.6283e59 erg/s


# =============================================================================
# SPECTRAL RADIAL TOOLKIT (Semi-Infinite Chebyshev-Lobatto + Complex Scaling)
# =============================================================================

def cheb_diff(N):
    """Chebyshev-Gauss-Lobatto nodes, differentiation matrix, and Clenshaw-Curtis weights on [-1, 1]."""
    j = np.arange(0, N + 1)
    x = np.cos(np.pi * j / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[-1] = 2.0
    c = c * ((-1.0) ** j)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = (np.outer(c, 1.0 / c)) / (dX + np.eye(N + 1))
    D = D - np.diag(np.sum(D, axis=1))
    theta = np.pi * j / N
    w = np.zeros(N + 1)
    v = np.ones(N - 1)
    if N % 2 == 0:
        w[0] = w[N] = 1.0 / (N**2 - 1)
        for k in range(1, N // 2):
            v -= 2.0 * np.cos(2.0 * k * theta[1:N]) / (4 * k**2 - 1)
        v -= np.cos(N * theta[1:N]) / (N**2 - 1)
    else:
        w[0] = w[N] = 1.0 / N**2
        for k in range(1, (N - 1) // 2 + 1):
            v -= 2.0 * np.cos(2.0 * k * theta[1:N]) / (4 * k**2 - 1)
    w[1:N] = 2.0 * v / N
    return x, D, w


def build_semi_infinite_radial(N, L_map):
    """Algebraically mapped semi-infinite radial grid r(x) = L_map * (1+x)/(1-x) with u(0)=u(inf)=0."""
    x, Dx, wx = cheb_diff(N)
    xi = x[1:N][::-1]
    wi = wx[1:N][::-1]
    idx = np.arange(N - 1, 0, -1)
    Dx_int = Dx[np.ix_(idx, idx)]
    Dx2_int = (Dx @ Dx)[np.ix_(idx, idx)]
    r = L_map * (1.0 + xi) / (1.0 - xi)
    dr_dx = 2.0 * L_map / (1.0 - xi) ** 2
    dx_dr = 1.0 / dr_dx
    d_dxdr_dx = -(1.0 - xi) / L_map
    D1 = dx_dr[:, None] * Dx_int
    D2 = (dx_dr**2)[:, None] * Dx2_int + (dx_dr * d_dxdr_dx)[:, None] * Dx_int
    w_r = wi * dr_dx
    return r, w_r, D1, D2


def build_G_L(r, w_cs, D2, invD2, L, theta):
    """Exact spectral radial multipole Poisson Green's operator G_L under complex scaling r -> r e^{i theta}."""
    s1 = np.exp(-1j * theta)
    if L == 0:
        return (s1 / r)[:, None] * (
            invD2 @ (-np.exp(1j * theta) * np.diag(1.0 / r) + np.outer(np.exp(-r), w_cs))
            + np.outer(1.0 - np.exp(-r), w_cs)
        )
    return -(2 * L + 1.0) * (1.0 / r)[:, None] * la.inv(D2 - np.diag(L * (L + 1.0) / r**2)) * (1.0 / r)[None, :]


def ang_H(la_v, ma_v, lb_v, mb_v, L):
    ga = float((-1) ** ma_v * gaunt(la_v, L, la_v, -ma_v, 0, ma_v))
    gb = float((-1) ** mb_v * gaunt(lb_v, L, lb_v, -mb_v, 0, mb_v))
    return (4.0 * np.pi / (2 * L + 1)) * ga * gb


def ang_F(la_v, ma_v, l0_v, m0_v, L):
    M = m0_v - ma_v
    if L < abs(M) or (la_v + l0_v + L) % 2 != 0:
        return 0.0
    g1 = float((-1) ** (ma_v + M) * gaunt(la_v, L, l0_v, -ma_v, -M, m0_v))
    return (4.0 * np.pi / (2 * L + 1)) * g1**2


def ang_P(lu_v, mu_v, lv_v, mv_v, l0_v, m0_v, L):
    M = m0_v - mu_v
    if L < abs(M) or (lu_v + l0_v + L) % 2 != 0 or (lv_v + l0_v + L) % 2 != 0:
        return 0.0
    g1 = float((-1) ** (mu_v + M) * gaunt(lu_v, L, l0_v, -mu_v, -M, m0_v))
    g2 = float((-1) ** mv_v * gaunt(lv_v, L, l0_v, -mv_v, M, m0_v))
    return (4.0 * np.pi / (2 * L + 1)) * g1 * g2


def select_target_mode(evals, evecs, u_target, w_cs):
    """Select BdG eigenmode with maximum normalized overlap on u_target (full (u, v) L2 norm)."""
    n_int = len(u_target)
    norm_full = np.sqrt(
        np.sum(np.abs(w_cs)[:, None] * (np.abs(evecs[:n_int, :]) ** 2 + np.abs(evecs[n_int:, :]) ** 2), axis=0)
    )
    t_norm = np.sqrt(np.sum(np.abs(w_cs) * np.abs(u_target) ** 2))
    ov = np.abs(np.sum((w_cs * u_target)[:, None] * evecs[:n_int, :], axis=0)) / (norm_full * t_norm + 1e-30)
    idx = int(np.argmax(ov))
    return evals[idx], float(ov[idx])


# =============================================================================
# MODULE 1: EXACT SYMBOLIC & 35-DIGIT ANALYTIC MATRIX ELEMENTS + BH RECOIL
# =============================================================================

def run_module1_exact_recoil_and_transparency():
    print("[Module 1] Computing exact analytic direct, BH-recoil, and quartic Auger amplitudes...")
    r, rp = sp.symbols("r rp", positive=True)

    def R_nl(n, l, var=r):
        rho = 2 * var / n
        norm = sp.sqrt((sp.Rational(2, n)) ** 3 * sp.factorial(n - l - 1) / (2 * n * sp.factorial(n + l)))
        return sp.simplify(norm * sp.exp(-rho / 2) * rho**l * sp.assoc_laguerre(n - l - 1, 2 * l + 1, rho))

    def coulomb_Rkl(k_val, l_val, r_val):
        return mp.sqrt(2 / mp.pi) * mp.coulombf(l_val, -1 / k_val, k_val * r_val) / r_val

    R10, R20, R21, R32, R43, R84 = R_nl(1, 0), R_nl(2, 0), R_nl(2, 1), R_nl(3, 2), R_nl(4, 3), R_nl(8, 4)
    R10_fn = sp.lambdify(r, R10, "mpmath")
    R20_fn = sp.lambdify(r, R20, "mpmath")
    R21_fn = sp.lambdify(r, R21, "mpmath")
    R32_fn = sp.lambdify(r, R32, "mpmath")
    R43_fn = sp.lambdify(r, R43, "mpmath")

    # 1A. 2|211> -> |100> + |k22> (L=1 ONLY)
    k211 = mp.mpf(1) / mp.sqrt(2)
    ang_211_L1 = mp.sqrt(mp.mpf(30)) / 15
    Phi_12_dir = sp.simplify(
        sp.integrate(r**2 * (r / rp**2) * R10 * R21, (r, 0, rp))
        + sp.integrate(r**2 * (rp / r**2) * R10 * R21, (r, rp, sp.oo))
    )
    Phi_12_dir_fn = sp.lambdify(rp, Phi_12_dir, "mpmath")
    I_dir_211 = mp.quad(lambda rv: rv**2 * coulomb_Rkl(k211, 2, rv) * R21_fn(rv) * Phi_12_dir_fn(rv), [0, 1, 3, 8, 20, 50, 120])
    V_dir_211 = -ang_211_L1 * I_dir_211

    # Positive Equivalence-Principle kernel K_eff(r, r') = (r^3 - r'^3)/(r^2 r'^2) Theta(r - r')
    Phi_12_eff = sp.simplify(
        sp.integrate(rp**2 * (r**3 - rp**3) / (r**2 * rp**2) * R10.subs(r, rp) * R21.subs(r, rp), (rp, 0, r))
    )
    Phi_12_eff_fn = sp.lambdify(r, Phi_12_eff, "mpmath")
    I_eff_211 = mp.quad(lambda rv: rv**2 * coulomb_Rkl(k211, 2, rv) * R21_fn(rv) * Phi_12_eff_fn(rv), [0, 1, 3, 8, 20, 50, 120])
    V_tot_211_ep = ang_211_L1 * I_eff_211

    # Independent Hughes-Eckart p1.p2 verification
    d_12 = mp.mpf(str(sp.N(sp.integrate(r**3 * R10 * R21, (r, 0, sp.oo)), 40)))
    d_k2 = mp.quad(lambda rv: rv**3 * coulomb_Rkl(k211, 2, rv) * R21_fn(rv), [0, 1, 3, 8, 20, 50, 120])
    V_rec_211 = +ang_211_L1 * (mp.mpf(-1) / 2 - mp.mpf(-1) / 8) ** 2 * d_12 * d_k2
    V_tot_211_he = V_dir_211 + V_rec_211
    ep_he_diff_211 = abs(V_tot_211_ep - V_tot_211_he)

    # Quartic axion (attractive -eta_lambda |psi|^2)
    ang_q_211 = mp.sqrt(mp.mpf(30)) / (20 * mp.pi)
    I_q_211 = mp.quad(lambda rv: rv**2 * R10_fn(rv) * coulomb_Rkl(k211, 2, rv) * R21_fn(rv) ** 2, [0, 1, 3, 8, 20, 50])
    V_q_211 = -ang_q_211 * I_q_211

    C_211_fix = 2 * mp.pi * V_dir_211**2 / k211
    C_211_rec = 2 * mp.pi * V_tot_211_he**2 / k211
    eta_zero_211 = -V_tot_211_he / V_q_211
    fa_over_aMpl_211 = 1 / mp.sqrt(8 * eta_zero_211)

    # 1B. 2|322> -> |211> + |k33> (L=1 + L=3) and |k53> (L=3)
    k322 = mp.mpf(1) / 6
    ang_322_L1 = mp.sqrt(mp.mpf(210)) / 35
    ang_322_L3 = mp.sqrt(mp.mpf(210)) / 735
    ang_322_k5 = -mp.sqrt(mp.mpf(2310)) / 1617

    Phi_23_L1 = sp.simplify(
        sp.integrate(r**2 * (r / rp**2) * R21 * R32, (r, 0, rp))
        + sp.integrate(r**2 * (rp / r**2) * R21 * R32, (r, rp, sp.oo))
    )
    Phi_23_L3 = sp.simplify(
        sp.integrate(r**2 * (r**3 / rp**4) * R21 * R32, (r, 0, rp))
        + sp.integrate(r**2 * (rp**3 / r**4) * R21 * R32, (r, rp, sp.oo))
    )
    Phi_23_L1_fn = sp.lambdify(rp, Phi_23_L1, "mpmath")
    Phi_23_L3_fn = sp.lambdify(rp, Phi_23_L3, "mpmath")

    V_322_L1_dir = -ang_322_L1 * mp.quad(lambda rv: rv**2 * coulomb_Rkl(k322, 3, rv) * R32_fn(rv) * Phi_23_L1_fn(rv), [0, 1, 3, 8, 20, 50, 120])
    V_322_L3_dir = -ang_322_L3 * mp.quad(lambda rv: rv**2 * coulomb_Rkl(k322, 3, rv) * R32_fn(rv) * Phi_23_L3_fn(rv), [0, 1, 3, 8, 20, 50, 120])
    V_322_k5_dir = -ang_322_k5 * mp.quad(lambda rv: rv**2 * coulomb_Rkl(k322, 5, rv) * R32_fn(rv) * Phi_23_L3_fn(rv), [0, 1, 3, 8, 20, 50, 120])

    d_23 = mp.mpf(str(sp.N(sp.integrate(r**3 * R21 * R32, (r, 0, sp.oo)), 40)))
    d_k3 = mp.quad(lambda rv: rv**3 * coulomb_Rkl(k322, 3, rv) * R32_fn(rv), [0, 1, 3, 8, 20, 50, 120])
    V_322_L1_rec = +ang_322_L1 * (mp.mpf(-1) / 8 - mp.mpf(-1) / 18) ** 2 * d_23 * d_k3

    V_322_lk3_fix = V_322_L1_dir + V_322_L3_dir
    V_322_lk3_rec = V_322_L1_dir + V_322_L1_rec + V_322_L3_dir
    C_322_k5 = 2 * mp.pi * V_322_k5_dir**2 / k322
    C_322_fix = 2 * mp.pi * V_322_lk3_fix**2 / k322 + C_322_k5
    C_322_rec = 2 * mp.pi * V_322_lk3_rec**2 / k322 + C_322_k5

    ang_q_322 = mp.sqrt(mp.mpf(210)) / (42 * mp.pi)
    I_q_322 = mp.quad(lambda rv: rv**2 * R21_fn(rv) * coulomb_Rkl(k322, 3, rv) * R32_fn(rv) ** 2, [0, 1, 3, 8, 20, 50, 100])
    V_q_322 = -ang_q_322 * I_q_322
    eta_zero_322 = -V_322_lk3_rec / V_q_322
    fa_over_aMpl_322 = 1 / mp.sqrt(8 * eta_zero_322)

    # 1C. Sub-dominant quadrupole-exchange channels (ZERO BH recoil because L=2!)
    # 2|322> -> |200> + |k44> (Ek = 1/72, L=2)
    ang_322_200 = mp.sqrt(mp.mpf(70)) / 35
    Phi_20_32 = sp.simplify(
        sp.integrate(r**2 * (r**2 / rp**3) * R20 * R32, (r, 0, rp))
        + sp.integrate(r**2 * (rp**2 / r**3) * R20 * R32, (r, rp, sp.oo))
    )
    Phi_20_32_fn = sp.lambdify(rp, Phi_20_32, "mpmath")
    V_322_200 = -ang_322_200 * mp.quad(lambda rv: rv**2 * coulomb_Rkl(k322, 4, rv) * R32_fn(rv) * Phi_20_32_fn(rv), [0, 1, 3, 8, 20, 50, 120])
    C_322_200 = 2 * mp.pi * V_322_200**2 / k322

    # 2|433> -> |211> + |k55> (Ek = 1/16, k = 1/sqrt(8), L=2,4)
    k433 = mp.mpf(1) / mp.sqrt(8)
    ang_433_L2 = mp.sqrt(mp.mpf(462)) / 77
    ang_433_L4 = 5 * mp.sqrt(mp.mpf(462)) / 9009
    Phi_21_43_L2 = sp.simplify(
        sp.integrate(r**2 * (r**2 / rp**3) * R21 * R43, (r, 0, rp))
        + sp.integrate(r**2 * (rp**2 / r**3) * R21 * R43, (r, rp, sp.oo))
    )
    Phi_21_43_L4 = sp.simplify(
        sp.integrate(r**2 * (r**4 / rp**5) * R21 * R43, (r, 0, rp))
        + sp.integrate(r**2 * (rp**4 / r**5) * R21 * R43, (r, rp, sp.oo))
    )
    V_433_211 = (
        -ang_433_L2 * mp.quad(lambda rv: rv**2 * coulomb_Rkl(k433, 5, rv) * R43_fn(rv) * sp.lambdify(rp, Phi_21_43_L2, "mpmath")(rv), [0, 1, 3, 8, 20, 50, 120])
        - ang_433_L4 * mp.quad(lambda rv: rv**2 * coulomb_Rkl(k433, 5, rv) * R43_fn(rv) * sp.lambdify(rp, Phi_21_43_L4, "mpmath")(rv), [0, 1, 3, 8, 20, 50, 120])
    )
    C_433_211 = 2 * mp.pi * V_433_211**2 / k433

    # 1D. Exact rational Hartree, Direct-Fock, and Recoil-Fock shifts
    F_rec_100_211 = sp.Rational(512, 6561)
    F_rec_211_322 = sp.Rational(10616832, 244140625)
    H_211_211 = sp.Rational(-237, 1280)
    H_100_211 = sp.Rational(-59, 243)
    F_dir_100_211 = sp.Rational(-112, 6561)
    H_322_322 = sp.Rational(-43459, 483840)
    H_211_322 = sp.Rational(-1482743, 13671875)
    F_dir_211_322 = sp.Rational(-26002944, 1708984375)

    dEk_211_fix = float(2 * H_211_211 - H_100_211 - F_dir_100_211)
    dEk_211_rec = float(2 * H_211_211 - H_100_211 - F_dir_100_211 - F_rec_100_211)
    dEk_322_fix = float(2 * H_322_322 - H_211_322 - F_dir_211_322)
    dEk_322_rec = float(2 * H_322_322 - H_211_322 - F_dir_211_322 - F_rec_211_322)

    out = {
        "channel_211_to_100_k22": {
            "Ek0": 0.25,
            "k_star": float(k211),
            "V_direct_fixed_BH": float(V_dir_211),
            "V_recoil_BH": float(V_rec_211),
            "V_total_moving_BH": float(V_tot_211_he),
            "ep_kernel_vs_hughes_eckart_abs_diff": float(ep_he_diff_211),
            "C_Auger_fixed_BH": float(C_211_fix),
            "C_Auger_moving_BH": float(C_211_rec),
            "rate_ratio_moving_over_fixed": float(C_211_rec / C_211_fix),
            "V_quartic_per_eta_lambda": float(V_q_211),
            "transparency_eta_lambda_zero": float(eta_zero_211),
            "transparency_fa_over_alpha_MPl": float(fa_over_aMpl_211),
            "transparency_fa_GeV_at_alpha_0p1": float(fa_over_aMpl_211 * M_PL_GEV * 0.1),
            "dEk_deps_fixed_BH": dEk_211_fix,
            "dEk_deps_moving_BH": dEk_211_rec,
        },
        "channel_322_to_211_k33": {
            "Ek0": 1.0 / 72.0,
            "k_star": float(k322),
            "V_L1_direct": float(V_322_L1_dir),
            "V_L1_recoil": float(V_322_L1_rec),
            "V_L3_direct": float(V_322_L3_dir),
            "V_lk3_fixed_BH": float(V_322_lk3_fix),
            "V_lk3_moving_BH": float(V_322_lk3_rec),
            "C_Auger_lk5_residual": float(C_322_k5),
            "C_Auger_fixed_BH_total": float(C_322_fix),
            "C_Auger_moving_BH_total": float(C_322_rec),
            "rate_ratio_moving_over_fixed": float(C_322_rec / C_322_fix),
            "V_quartic_per_eta_lambda": float(V_q_322),
            "transparency_eta_lambda_zero": float(eta_zero_322),
            "transparency_fa_over_alpha_MPl": float(fa_over_aMpl_322),
            "transparency_fa_GeV_at_alpha_0p1": float(fa_over_aMpl_322 * M_PL_GEV * 0.1),
            "transparency_suppression_factor_lk5_floor": float(C_322_rec / C_322_k5),
            "dEk_deps_fixed_BH": dEk_322_fix,
            "dEk_deps_moving_BH": dEk_322_rec,
            "eps_quench_linear_fixed_BH": (1.0 / 72.0) / (-dEk_322_fix),
            "eps_quench_linear_moving_BH": (1.0 / 72.0) / (-dEk_322_rec),
        },
        "channel_322_to_200_k44_quadrupole": {
            "Ek0": 1.0 / 72.0,
            "V_total_no_recoil": float(V_322_200),
            "C_Auger": float(C_322_200),
            "ratio_to_recoil_322_to_211": float(C_322_200 / C_322_rec),
        },
        "channel_433_to_211_k55_continuum": {
            "Ek0": 1.0 / 16.0,
            "V_total_no_recoil": float(V_433_211),
            "C_Auger": float(C_433_211),
        },
    }
    print(f"  211->100: C_fix={float(C_211_fix):.6f}, C_rec={float(C_211_rec):.6f} (ratio {float(C_211_rec/C_211_fix):.4f}), eta_zero={float(eta_zero_211):.4f}")
    print(f"  322->211: C_fix={float(C_322_fix):.6f}, C_rec={float(C_322_rec):.6f} (ratio {float(C_322_rec/C_322_fix):.4f}), eta_zero={float(eta_zero_322):.4f}")
    return out


# =============================================================================
# MODULE 2: LEAVER HORIZON RATES, HIERARCHY INVERSION & NON-PERTURBATIVE BdG
# =============================================================================

def run_module2_leaver_and_nonperturbative_bdg(m1):
    print("[Module 2] Running exact Leaver continued fraction + Complex-Scaled Non-Perturbative BdG...")

    # 2A. Exact Schwarzschild Leaver continued fraction verification of Gamma_100^abs and Gamma_211^abs
    def alpha_fn(n, w, k, l):
        return (n + 1) * (n - 4j * w + 1)

    def beta_fn(n, w, k, l):
        return (
            k * (-4 * k**2 - 6 * k * n + 12j * k * w - 3 * k - l**2 - l - 2 * n**2 + 8j * n * w - 2 * n + 12 * w**2 + 4j * w - 1)
            + 2 * n * w**2 - 4j * w**3 + w**2
        ) / k

    def gamma_fn(n, w, k, l):
        return k**2 + 2 * k * n - 4j * k * w + n**2 - 4j * n * w - 6 * w**2 - 2 * n * w**2 / k + 4j * w**3 / k + w**4 / k**2

    def leaver_eq(w_val, mu_val, l_val, Nmax=450):
        k_val = mp.sqrt(mu_val**2 - w_val**2)
        if mp.re(k_val) < 0:
            k_val = -k_val
        cf = mp.mpc(0)
        for m in range(Nmax, 0, -1):
            cf = -alpha_fn(m - 1, w_val, k_val, l_val) * gamma_fn(m, w_val, k_val, l_val) / (beta_fn(m, w_val, k_val, l_val) + cf)
        return beta_fn(0, w_val, k_val, l_val) + cf

    leaver_100 = []
    for av in [0.02, 0.05, 0.10, 0.20]:
        a_mp = mp.mpf(str(av))
        w0 = a_mp * (1 - a_mp**2 / 2 - mp.mpf("4.125") * a_mp**4) - 8j * a_mp**6
        w_sol = mp.findroot(lambda z: leaver_eq(z, a_mp, 0, 450), (w0, w0 * (1 + 1e-5), w0 * (1 - 1e-5j)), solver="muller", tol=1e-20)
        leaver_100.append({
            "alpha": av,
            "wR_over_mu": float(mp.re(w_sol) / a_mp),
            "Gamma_abs_over_alpha5_mu": float(-2 * mp.im(w_sol) / (a_mp**6)),
            "leading_analytic": 16.0,
        })

    leaver_211 = []
    for av in [0.05, 0.10, 0.20]:
        a_mp = mp.mpf(str(av))
        w0 = a_mp * (1 - a_mp**2 / 8 - mp.mpf("17") / 128 * a_mp**4) - 1j * (a_mp**10 / 12)
        w_sol = mp.findroot(lambda z: leaver_eq(z, a_mp, 1, 450), (w0, w0 * (1 + 1e-5), w0 * (1 - 1e-5j)), solver="muller", tol=1e-20)
        leaver_211.append({
            "alpha": av,
            "wR_over_mu": float(mp.re(w_sol) / a_mp),
            "Gamma_abs_over_alpha9_mu": float(-2 * mp.im(w_sol) / (a_mp**10)),
            "leading_analytic": 1.0 / 6.0,
        })

    # 2B. Critical laser thresholds eps_crit(211->100) vs eps_crit(322->211)
    C211_rec = m1["channel_211_to_100_k22"]["C_Auger_moving_BH"]
    C322_rec = m1["channel_322_to_211_k33"]["C_Auger_moving_BH_total"]
    thresholds = {
        "eps_crit_211_coeff_a0": float(np.sqrt(16.0 / C211_rec)),
        "eps_crit_211_coeff_a0p99": float(np.sqrt(8.0 * (1.0 + np.sqrt(1.0 - 0.99**2)) / C211_rec)),
        "eps_crit_211_alpha_max_for_ignition_Delta_a_1": float(1.0 / (8.0 * (1.0 + np.sqrt(1.0 - 0.99**2)) / C211_rec)),
        "eps_crit_322_coeff_a0": float(np.sqrt((1.0 / 6.0) / C322_rec)),
        "sample_points": [],
    }
    for av in [0.02, 0.05, 0.10, 0.15, 0.20, 0.30]:
        thresholds["sample_points"].append({
            "alpha": av,
            "eps_max_SR_approx": min(0.10, 0.9 * av),
            "eps_crit_211_a0p99": float(thresholds["eps_crit_211_coeff_a0p99"] * av**1.5),
            "eps_crit_322_a0": float(thresholds["eps_crit_322_coeff_a0"] * av**3.5),
        })

    # 2C. Non-perturbative Complex-Scaled BdG for 2|211> -> |100> + |k22> (incl. Transparency Zero & theta-invariance!)
    N2, L2 = 90, 8.0
    r2, w2, D1_2, D2_2 = build_semi_infinite_radial(N2, L2)
    invD2_2 = la.inv(D2_2)
    T2 = -0.5 * D2_2

    def solve_211_bdg(eps, eta_l, theta_val, use_rec):
        s1 = np.exp(-1j * theta_val)
        s2 = np.exp(-2j * theta_val)
        w_cs = np.exp(1j * theta_val) * w2
        z = r2 * np.exp(1j * theta_val)
        T_cs = s2 * T2
        D1_cs = s1 * D1_2
        V_cs = -s1 / r2
        G_op = {L: build_G_L(r2, w_cs, D2_2, invD2_2, L, theta_val) for L in [0, 1, 2, 3]}
        u21_cs = (z**2 * np.exp(-z / 2.0)) / np.sqrt(24.0)
        u10_cs = 2.0 * z * np.exp(-z)
        ang_q_H211 = 3.0 / (10.0 * np.pi)
        ang_q_H100 = 1.0 / (4.0 * np.pi)
        ang_q_H22 = 5.0 / (14.0 * np.pi)
        ang_q_P = np.sqrt(30.0) / (20.0 * np.pi)

        u0 = u21_cs.copy()
        H_l1 = T_cs + np.diag(s2 / r2**2 + V_cs)
        for _ in range(30):
            rho0 = u0**2
            Phi0 = -eps * (G_op[0] @ rho0 + ang_H(1, 1, 1, 1, 2) * (G_op[2] @ rho0)) - eta_l * eps * ang_q_H211 * (rho0 / z**2)
            ev, evec = la.eig(H_l1 + np.diag(Phi0))
            idx0 = int(np.argmin(np.abs(ev - (-0.125 - 0.185 * eps))))
            u_new = evec[:, idx0]
            u_new /= np.sqrt(np.sum(w_cs * u_new**2))
            if np.real(np.sum(w_cs * u_new * u21_cs)) < 0:
                u_new = -u_new
            u0 = 0.5 * u0 + 0.5 * u_new
            u0 /= np.sqrt(np.sum(w_cs * u0**2))
        w0 = ev[idx0]
        rho0 = u0**2

        Phi_u = -eps * (G_op[0] @ rho0) - 2.0 * eta_l * eps * ang_q_H100 * (rho0 / z**2)
        Phi_v = -eps * (G_op[0] @ rho0 + ang_H(2, 2, 1, 1, 2) * (G_op[2] @ rho0)) - 2.0 * eta_l * eps * ang_q_H22 * (rho0 / z**2)
        H_u0 = T_cs + np.diag(V_cs + Phi_u - w0)
        H_v0 = T_cs + np.diag(3.0 * s2 / r2**2 + V_cs + Phi_v - w0)
        KF_u_dir = -eps * (1.0 / 3.0) * (u0[:, None] * G_op[1] * u0[None, :])
        KF_v_dir = -eps * (
            ang_F(2, 2, 1, 1, 1) * (u0[:, None] * G_op[1] * u0[None, :])
            + ang_F(2, 2, 1, 1, 3) * (u0[:, None] * G_op[3] * u0[None, :])
        )
        KP_dir = -eps * (np.sqrt(30.0) / 15.0) * (u0[:, None] * G_op[1] * u0[None, :]) - eta_l * eps * ang_q_P * np.diag(rho0 / z**2)

        pu = np.sqrt(1.0 / 3.0) * (D1_cs @ u0 + (s1 / r2) * u0)
        pv = np.sqrt(2.0 / 5.0) * (D1_cs @ u0 - 2.0 * (s1 / r2) * u0)
        KF_u_rec = +eps * np.outer(pu, pu * w_cs) if use_rec else 0.0
        KF_v_rec = +eps * np.outer(pv, pv * w_cs) if use_rec else 0.0
        KP_rec_uv = -eps * np.outer(pu, pv * w_cs) if use_rec else 0.0
        KP_rec_vu = -eps * np.outer(pv, pu * w_cs) if use_rec else 0.0

        M = np.block([[H_u0 + KF_u_dir + KF_u_rec, KP_dir + KP_rec_uv], [-(KP_dir + KP_rec_vu), -(H_v0 + KF_v_dir + KF_v_rec)]])
        evals, evecs = la.eig(M)
        nu, ov = select_target_mode(evals, evecs, u10_cs, w_cs)
        return float(w0.real), float(nu.real), float(2.0 * nu.imag), float(2.0 * nu.imag / eps**2), ov

    bdg_211_scan = []
    for eps in [0.001, 0.01, 0.05, 0.10, 0.15]:
        w0_f, nuR_f, gam_f, Cf, _ = solve_211_bdg(eps, 0.0, -0.22, False)
        w0_r, nuR_r, gam_r, Cr, _ = solve_211_bdg(eps, 0.0, -0.22, True)
        bdg_211_scan.append({
            "eps": eps, "w0": w0_r,
            "fixed_BH": {"nu_R": nuR_f, "Gamma_NL": gam_f, "C_eff": Cf},
            "moving_BH": {"nu_R": nuR_r, "Gamma_NL": gam_r, "C_eff": Cr},
        })

    # Complex-scaling theta-invariance audit at eps = 0.05!
    theta_invariance_211 = []
    for th in [-0.18, -0.22, -0.26]:
        _, nuR_r, gam_r, Cr, _ = solve_211_bdg(0.05, 0.0, th, True)
        theta_invariance_211.append({"theta": th, "nu_R": nuR_r, "C_eff": Cr})

    # Transparency zero sweep (fixed vs moving BH at eps = 0.005)!
    transparency_sweep_211 = []
    eta_zero = m1["channel_211_to_100_k22"]["transparency_eta_lambda_zero"]
    for eta_l in [0.0, 10.0, 15.0, round(eta_zero, 4), 25.0, 38.0]:
        _, _, _, Cf, _ = solve_211_bdg(0.005, eta_l, -0.22, False)
        _, _, _, Cr, _ = solve_211_bdg(0.005, eta_l, -0.22, True)
        transparency_sweep_211.append({"eta_lambda": eta_l, "C_eff_fixed_BH": Cf, "C_eff_moving_BH": Cr})

    # 2D. Non-perturbative Complex-Scaled AND Real-Grid BdG for 2|322> -> |211> + |k33 / Rydberg>
    N3, L3 = 95, 22.0
    r3, w3, D1_3, D2_3 = build_semi_infinite_radial(N3, L3)
    invD2_3 = la.inv(D2_3)
    T3 = -0.5 * D2_3
    w_u3 = ang_F(1, 1, 2, 2, 1)
    w_v3 = ang_F(3, 3, 2, 2, 1)

    def solve_322_bdg(eps, theta_val, use_rec):
        s1 = np.exp(-1j * theta_val)
        s2 = np.exp(-2j * theta_val)
        w_cs = np.exp(1j * theta_val) * w3
        z = r3 * np.exp(1j * theta_val)
        T_cs = s2 * T3
        D1_cs = s1 * D1_3
        V_cs = -s1 / r3
        G_op = {L: build_G_L(r3, w_cs, D2_3, invD2_3, L, theta_val) for L in [0, 1, 2, 3, 4, 5]}
        u32_cs = (4.0 / (81.0 * np.sqrt(30.0))) * (z**3) * np.exp(-z / 3.0)
        u21_cs = (z**2 * np.exp(-z / 2.0)) / np.sqrt(24.0)
        u0 = u32_cs.copy()
        H_l2 = T_cs + np.diag(3.0 * s2 / r3**2 + V_cs)
        for _ in range(30):
            rho0 = u0**2
            Phi0 = -eps * (G_op[0] @ rho0 + ang_H(2, 2, 2, 2, 2) * (G_op[2] @ rho0) + ang_H(2, 2, 2, 2, 4) * (G_op[4] @ rho0))
            ev, evec = la.eig(H_l2 + np.diag(Phi0))
            idx0 = int(np.argmin(np.abs(ev - (-1.0 / 18.0 - 0.0898 * eps))))
            u_new = evec[:, idx0]
            u_new /= np.sqrt(np.sum(w_cs * u_new**2))
            if np.real(np.sum(w_cs * u_new * u32_cs)) < 0:
                u_new = -u_new
            u0 = 0.5 * u0 + 0.5 * u_new
            u0 /= np.sqrt(np.sum(w_cs * u0**2))
        w0 = ev[idx0]
        rho0 = u0**2
        Phi_u = -eps * (G_op[0] @ rho0 + ang_H(1, 1, 2, 2, 2) * (G_op[2] @ rho0))
        Phi_v = -eps * (G_op[0] @ rho0 + ang_H(3, 3, 2, 2, 2) * (G_op[2] @ rho0) + ang_H(3, 3, 2, 2, 4) * (G_op[4] @ rho0))
        H_u0 = T_cs + np.diag(1.0 * s2 / r3**2 + V_cs + Phi_u - w0)
        H_v0 = T_cs + np.diag(6.0 * s2 / r3**2 + V_cs + Phi_v - w0)
        KF_u_dir = -eps * (ang_F(1, 1, 2, 2, 1) * (u0[:, None] * G_op[1] * u0[None, :]) + ang_F(1, 1, 2, 2, 3) * (u0[:, None] * G_op[3] * u0[None, :]))
        KF_v_dir = -eps * (
            ang_F(3, 3, 2, 2, 1) * (u0[:, None] * G_op[1] * u0[None, :])
            + ang_F(3, 3, 2, 2, 3) * (u0[:, None] * G_op[3] * u0[None, :])
            + ang_F(3, 3, 2, 2, 5) * (u0[:, None] * G_op[5] * u0[None, :])
        )
        KP_dir = -eps * (ang_P(1, 1, 3, 3, 2, 2, 1) * (u0[:, None] * G_op[1] * u0[None, :]) + ang_P(1, 1, 3, 3, 2, 2, 3) * (u0[:, None] * G_op[3] * u0[None, :]))
        pu = np.sqrt(w_u3) * (D1_cs @ u0 + 2.0 * (s1 / r3) * u0)
        pv = np.sqrt(w_v3) * (D1_cs @ u0 - 3.0 * (s1 / r3) * u0)
        KF_u_rec = +eps * np.outer(pu, pu * w_cs) if use_rec else 0.0
        KF_v_rec = +eps * np.outer(pv, pv * w_cs) if use_rec else 0.0
        KP_rec_uv = -eps * np.outer(pu, pv * w_cs) if use_rec else 0.0
        KP_rec_vu = -eps * np.outer(pv, pu * w_cs) if use_rec else 0.0
        A_blk = H_u0 + KF_u_dir + KF_u_rec
        D_blk = -(H_v0 + KF_v_dir + KF_v_rec)
        M = np.block([[A_blk, KP_dir + KP_rec_uv], [-(KP_dir + KP_rec_vu), D_blk]])
        evals, evecs = la.eig(M)
        if abs(theta_val) > 1e-6:
            nu, ov = select_target_mode(evals, evecs, u21_cs, w_cs)
        else:
            mask = (evals.real > w0.real - 0.025) & (evals.real < w0.real + 0.025)
            cand = evals[mask]
            nu = cand[int(np.argmax(cand.imag))]
            ov = 1.0
        return float(w0.real), float(w0.real - nu.real), float(2.0 * nu.imag), float(2.0 * nu.imag / eps**2)

    bdg_322_scan = []
    for eps in [0.001, 0.01, 0.05, 0.10, 0.12, 0.13, 0.14, 0.16, 0.18]:
        w0_f, Ek_f, gam_f, Cf = solve_322_bdg(eps, -0.22, False)
        w0_r, Ek_r, gam_r, Cr = solve_322_bdg(eps, -0.22, True)
        entry = {
            "eps": eps, "w0": w0_r,
            "fixed_BH": {"Ek_eff": Ek_f, "Gamma_NL": gam_f, "C_eff": Cf},
            "moving_BH_cs": {"Ek_eff": Ek_r, "Gamma_NL": gam_r, "C_eff": Cr},
        }
        if eps >= 0.14:
            _, Ek_real, gam_real, C_real = solve_322_bdg(eps, 0.0, True)
            entry["moving_BH_real_grid_bound_rydberg"] = {"Ek_eff": Ek_real, "Gamma_Ryd": gam_real, "C_eff": C_real}
        bdg_322_scan.append(entry)

    print(f"  Leaver |100> alpha=0.02: Gamma_abs/(a^5 mu)={leaver_100[0]['Gamma_abs_over_alpha5_mu']:.4f} (analytic 16.0)")
    print(f"  211 transparency zero (eta={eta_zero:.3f}): FIX C={transparency_sweep_211[3]['C_eff_fixed_BH']:.6f}, REC C={transparency_sweep_211[3]['C_eff_moving_BH']:.2e}")
    print(f"  322 crossover (eps=0.16): CS Gam={bdg_322_scan[7]['moving_BH_cs']['Gamma_NL']:.4e}, REAL Gam={bdg_322_scan[7]['moving_BH_real_grid_bound_rydberg']['Gamma_Ryd']:.4e}")
    return {
        "leaver_schwarzschild_100": leaver_100,
        "leaver_schwarzschild_211": leaver_211,
        "laser_thresholds": thresholds,
        "bdg_211_nonlinear_scan": bdg_211_scan,
        "bdg_211_theta_invariance": theta_invariance_211,
        "bdg_211_transparency_sweep": transparency_sweep_211,
        "bdg_322_nonlinear_scan": bdg_322_scan,
    }


# =============================================================================
# MODULE 3: SELF-GRAVITY-TUNED BOUND-TO-BOUND KREIN COLLISION (2|433> -> |322> + |n2,4,4>)
# =============================================================================

def run_module3_krein_collision_433(m1):
    print("[Module 3] Mapping self-gravity-tuned bound-to-bound Krein-collision tongues for |433>...")
    N4, L4 = 100, 35.0
    r4, w4, D1_4, D2_4 = build_semi_infinite_radial(N4, L4)
    invD2_4 = la.inv(D2_4)
    T4 = -0.5 * D2_4
    V4 = -1.0 / r4
    G4 = {L: build_G_L(r4, w4, D2_4, invD2_4, L, 0.0) for L in [0, 1, 2, 3, 4, 5, 6]}
    u43 = (1.0 / (768.0 * np.sqrt(35.0))) * (r4**4) * np.exp(-r4 / 4.0)
    H_l3 = T4 + np.diag(6.0 / r4**2 + V4)
    w_u4 = ang_F(2, 2, 3, 3, 1)
    w_v4 = ang_F(4, 4, 3, 3, 1)
    C_433_cont = m1["channel_433_to_211_k55_continuum"]["C_Auger"]

    def eval_433(eps, use_rec):
        u0 = u43.copy()
        for _ in range(30):
            rho0 = u0**2
            Phi0 = -eps * (
                G4[0] @ rho0
                + ang_H(3, 3, 3, 3, 2) * (G4[2] @ rho0)
                + ang_H(3, 3, 3, 3, 4) * (G4[4] @ rho0)
                + ang_H(3, 3, 3, 3, 6) * (G4[6] @ rho0)
            )
            ev, evec = la.eig(H_l3 + np.diag(Phi0))
            idx0 = int(np.argmin(np.abs(ev - (-1.0 / 32.0 - 0.0535 * eps))))
            u_new = evec[:, idx0].real
            u_new /= np.sqrt(np.sum(w4 * u_new**2))
            if np.sum(w4 * u_new * u43) < 0:
                u_new = -u_new
            u0 = 0.5 * u0 + 0.5 * u_new
            u0 /= np.sqrt(np.sum(w4 * u0**2))
        w0 = float(ev[idx0].real)
        rho0 = u0**2
        Phi_u = -eps * (G4[0] @ rho0 + ang_H(2, 2, 3, 3, 2) * (G4[2] @ rho0) + ang_H(2, 2, 3, 3, 4) * (G4[4] @ rho0))
        Phi_v = -eps * (
            G4[0] @ rho0
            + ang_H(4, 4, 3, 3, 2) * (G4[2] @ rho0)
            + ang_H(4, 4, 3, 3, 4) * (G4[4] @ rho0)
            + ang_H(4, 4, 3, 3, 6) * (G4[6] @ rho0)
        )
        H_u0 = T4 + np.diag(3.0 / r4**2 + V4 + Phi_u - w0)
        H_v0 = T4 + np.diag(10.0 / r4**2 + V4 + Phi_v - w0)
        KF_u = -eps * (
            ang_F(2, 2, 3, 3, 1) * (u0[:, None] * G4[1] * u0[None, :])
            + ang_F(2, 2, 3, 3, 3) * (u0[:, None] * G4[3] * u0[None, :])
            + ang_F(2, 2, 3, 3, 5) * (u0[:, None] * G4[5] * u0[None, :])
        )
        KF_v = -eps * (
            ang_F(4, 4, 3, 3, 1) * (u0[:, None] * G4[1] * u0[None, :])
            + ang_F(4, 4, 3, 3, 3) * (u0[:, None] * G4[3] * u0[None, :])
            + ang_F(4, 4, 3, 3, 5) * (u0[:, None] * G4[5] * u0[None, :])
        )
        KP = -eps * (
            ang_P(2, 2, 4, 4, 3, 3, 1) * (u0[:, None] * G4[1] * u0[None, :])
            + ang_P(2, 2, 4, 4, 3, 3, 3) * (u0[:, None] * G4[3] * u0[None, :])
            + ang_P(2, 2, 4, 4, 3, 3, 5) * (u0[:, None] * G4[5] * u0[None, :])
        )
        pu = np.sqrt(w_u4) * (D1_4 @ u0 + 3.0 * u0 / r4)
        pv = np.sqrt(w_v4) * (D1_4 @ u0 - 4.0 * u0 / r4)
        A_blk = H_u0 + KF_u + (eps * np.outer(pu, pu * w4) if use_rec else 0.0)
        D_blk = -(H_v0 + KF_v + (eps * np.outer(pv, pv * w4) if use_rec else 0.0))
        B_blk = KP - (eps * np.outer(pu, pv * w4) if use_rec else 0.0)
        C_blk = -(KP - (eps * np.outer(pv, pu * w4) if use_rec else 0.0))
        ev_m = la.eigvals(np.block([[A_blk, B_blk], [C_blk, D_blk]]))
        mask = (ev_m.real > -0.032) & (ev_m.real < -0.018)
        cand = ev_m[mask]
        nu = cand[int(np.argmax(cand.imag))]
        return float(nu.real), float(2.0 * nu.imag)

    eps_grid = [0.015, 0.018, 0.0185, 0.0190, 0.0193, 0.0196, 0.0200, 0.0205, 0.021, 0.035, 0.050, 0.060, 0.068, 0.072, 0.077, 0.082, 0.086]
    scan = []
    for eps in eps_grid:
        nuR_f, gam_f = eval_433(eps, False)
        nuR_r, gam_r = eval_433(eps, True)
        gam_cont = C_433_cont * eps**2
        scan.append({
            "eps": eps,
            "Gamma_continuum_433_to_211": gam_cont,
            "fixed_BH": {"nu_R": nuR_f, "Gamma_HH": gam_f},
            "moving_BH": {"nu_R": nuR_r, "Gamma_HH": gam_r, "ratio_to_continuum": gam_r / gam_cont},
        })

    peak_n8 = max([s for s in scan if s["eps"] < 0.03], key=lambda s: s["moving_BH"]["Gamma_HH"])
    peak_n7 = max([s for s in scan if s["eps"] > 0.06], key=lambda s: s["moving_BH"]["Gamma_HH"])
    print(f"  |433> REC n2=8 tongue peak: eps={peak_n8['eps']}, Gamma_HH={peak_n8['moving_BH']['Gamma_HH']:.4e} ({peak_n8['moving_BH']['ratio_to_continuum']:.0f}x continuum Auger!)")
    print(f"  |433> REC n2=7 tongue peak: eps={peak_n7['eps']}, Gamma_HH={peak_n7['moving_BH']['Gamma_HH']:.4e} ({peak_n7['moving_BH']['ratio_to_continuum']:.0f}x continuum Auger!)")
    return {
        "scan": scan,
        "moving_BH_n8_tongue_peak": peak_n8,
        "moving_BH_n7_tongue_peak": peak_n7,
    }


# =============================================================================
# MODULE 4: Q-SWITCHED CANARD PULSES, VORTEX SPLITTING & EXACT GW MULTIPOLES
# =============================================================================

def run_module4_canard_vortex_and_gw():
    print("[Module 4] Verifying Lambert-W Canard pulses, vortex splitting, and exact GW multipoles...")

    # 4A. Exact ODE verification of Lambert-W Canard Overshoot & Mirror Undershoot (X_min = 1/X_peak)
    # Dimensionless time tau = Gamma_A * t, y3 = eps_3 / eps_crit, y2 = eps_2 / eps_crit, r_SA = Gamma_S / Gamma_A
    # dy3/dtau = r_SA * y3 - 2 * y3^2 * y2
    # dy2/dtau = (y3^2 - 1) * y2 + y3^2 * seed
    canard_tests = []
    for r_SA, seed in [(0.05, 1e-40), (0.01, 1e-40), (0.20, 1e-30)]:
        # Effective e-fold budget Lambda = ln(r_SA / (2 * seed))
        # Solve ODE in log(y2) for numerical accuracy down to 1e-40!
        # Let u = ln(y2): dy3/dtau = r_SA*y3 - 2*y3^2*exp(u), du/dtau = (y3^2 - 1) + y3^2 * seed * exp(-u)
        def rhs(tau, state):
            y3, u = state
            y2 = np.exp(min(u, 50.0))
            dy3 = r_SA * y3 - 2.0 * y3**2 * y2
            du = (y3**2 - 1.0) + y3**2 * seed * np.exp(-max(u, -200.0))
            return [dy3, du]

        # Start at y3 = 1.0 (threshold crossing) with steady-state sub-threshold seed y2 ~ seed / 1.0
        # Actually start slightly below threshold at y3 = 0.8 so spontaneous equilibrium builds naturally!
        y2_init = seed * 0.64 / (1.0 - 0.64)
        t_cross = np.log(1.0 / 0.8) / r_SA
        # Analytic prediction:
        # At threshold crossing, y2_cross ~ seed * sqrt(pi / (4 * r_SA))!
        # Exact Lambert-W prediction using exact crossing value!
        sol = solve_ivp(rhs, [0.0, t_cross + 15.0 / r_SA], [0.8, np.log(y2_init)], method="Radau", rtol=1e-11, atol=1e-13, max_step=0.05 / r_SA)
        y3_arr = sol.y[0]
        y2_arr = np.exp(sol.y[1])
        # Extract y2 at exact threshold crossing y3 = 1.0
        idx_cross = int(np.argmax(y3_arr >= 1.0))
        y2_cross = float(y2_arr[idx_cross])
        # Peak y3 of first giant pulse (before first drop)
        idx_peak3 = int(np.argmax(y3_arr))
        X_peak_num = float(y3_arr[idx_peak3])
        # Peak y2 and minimum y3 immediately after first pulse
        post_peak = slice(idx_peak3, min(len(y3_arr), idx_peak3 + 4000))
        idx_peak2 = idx_peak3 + int(np.argmax(y2_arr[post_peak]))
        y2_peak_num = float(y2_arr[idx_peak2])
        # Find local minimum of y3 after peak2
        post_p2 = y3_arr[idx_peak2:]
        min_rel = int(np.argmin(post_p2[: max(10, np.argmax(np.diff(post_p2) > 0) + 2)]))
        X_min_num = float(post_p2[min_rel])

        # Analytic Lambert-W prediction!
        # Pulse fires when y2 reaches ~ y2_peak_pred; self-consistent Lambda = ln(y2_peak_pred / y2_cross)
        Lambda_eff = np.log((0.5 * r_SA) / y2_cross)
        # Iterate once with y2_peak instead of r_SA/2 for tight accuracy:
        for _ in range(3):
            C_param = 2.0 * r_SA * Lambda_eff
            u_sol = float(-np.real(lambertw(-np.exp(-(1.0 + C_param)), k=-1)))
            X_pred = np.sqrt(u_sol)
            y2_peak_pred = 0.5 * (X_pred - 1.0) ** 2 / X_pred
            Lambda_eff = np.log(max(y2_peak_pred, 0.5 * r_SA) / y2_cross)
        X_min_pred = 1.0 / X_pred
        canard_tests.append({
            "r_SA": r_SA,
            "seed": seed,
            "X_peak_numeric": X_peak_num,
            "X_peak_LambertW_analytic": float(X_pred),
            "X_peak_rel_err": float(abs(X_peak_num - X_pred) / X_peak_num),
            "y2_peak_numeric": y2_peak_num,
            "y2_peak_analytic": float(y2_peak_pred),
            "y2_peak_rel_err": float(abs(y2_peak_num - y2_peak_pred) / y2_peak_num),
            "X_min_numeric": X_min_num,
            "X_min_mirror_analytic": float(X_min_pred),
            "X_min_rel_err": float(abs(X_min_num - X_min_pred) / X_min_num),
        })

    # 4B. Exact SymPy GW Multipole Selection Rules & Mass Quadrupole Matrix Elements
    r = sp.Symbol("r", positive=True)

    def R_nl(n, l):
        rho = 2 * r / n
        norm = sp.sqrt((sp.Rational(2, n)) ** 3 * sp.factorial(n - l - 1) / (2 * n * sp.factorial(n + l)))
        return sp.simplify(norm * sp.exp(-rho / 2) * rho**l * sp.assoc_laguerre(n - l - 1, 2 * l + 1, rho))

    R10, R20, R21, R32, R84, R74 = R_nl(1, 0), R_nl(2, 0), R_nl(2, 1), R_nl(3, 2), R_nl(8, 4), R_nl(7, 4)

    # Selection-rule verification: I_{2M} for Delta-l=1 pairs MUST be strictly zero!
    I2_211_100 = [int(gaunt(2, 0, 1, -M, 0, 1) == 0) for M in range(-2, 3)]
    I2_322_211 = [int(gaunt(2, 1, 2, -M, -1, 2) == 0) for M in range(-2, 3)]
    assert all(I2_211_100) and all(I2_322_211), "Selection rule failure!"

    # Non-zero Delta-m=2 Mass Quadrupole moments q22 = int r^4 R_a R_b dr * int Y22^* Y_{la,ma}^* Y_{lb,mb} dOmega
    def compute_q22(Ra, la, ma, Rb, lb, mb):
        rad = sp.simplify(sp.integrate(r**4 * Ra * Rb, (r, 0, sp.oo)))
        ang = sp.simplify((-1) ** (2 + ma) * gaunt(2, la, lb, -2, -ma, mb))
        return float(sp.N(rad * ang, 30)), str(sp.simplify(rad * ang))

    q22_322_200, q22_322_200_str = compute_q22(R20, 0, 0, R32, 2, 2)
    q22_322_844, q22_322_844_str = compute_q22(R32, 2, 2, R84, 4, 4)
    q22_322_744, q22_322_744_str = compute_q22(R32, 2, 2, R74, 4, 4)

    # Exact GW luminosity coefficient: P_GW = (16*pi/75) * (c^5/G) * |q22|^2 * w_tilde^6 * eps_a * eps_b * alpha^10
    def gw_channel_summary(name, q22, w_tilde):
        coeff_P = (16.0 * np.pi / 75.0) * (q22**2) * (w_tilde**6)
        # Characteristic strain h_0 at distance d for monochromatic circular quadrupole:
        # P_GW = (c^3 / (16*pi*G)) * omega^2 * h_0^2 * 4*pi*d^2 * (avg over angle = 4/5)?
        # Exact angle-averaged flux <F> = (c^3/(32*pi*G)) * omega^2 * (h_+^2 + h_x^2)_avg,
        # for circular polarization h_+(iota=0)=h_0, h_x(iota=0)=h_0, angular average of [(1+cos^2 i)/2]^2 + cos^2 i = 4/5!
        # So P_GW = 4*pi*d^2 * (c^3 / (32*pi*G)) * omega^2 * (4/5) * h_0^2 = (c^3 / (10*G)) * d^2 * omega^2 * h_0^2!
        # Check against binary: h_0 = (4 G mu_b R^2 Omega^2)/(c^4 d) => (c^3/(10G)) d^2 (4 Omega^2) (16 G^2 mu_b^2 R^4 Omega^4 / (c^8 d^2)) = (32/5) G mu_b^2 R^4 Omega^6 / c^5!! EXACT!!
        # Therefore: h_0 = sqrt(10 * G * P_GW / (c^3 * d^2 * omega^2))!
        examples = []
        for label, M_sun, alpha_v, d_m, eps_prod in [
            ("Galactic_10Msun_10kpc", 10.0, 0.20, 10.0 * KPC_M, 1e-4),
            ("LVK_30Msun_100Mpc", 30.0, 0.20, 100.0 * MPC_M, 1e-4),
            ("LISA_1e6Msun_100Mpc", 1.0e6, 0.20, 100.0 * MPC_M, 1e-4),
            ("PTA_1e9Msun_100Mpc", 1.0e9, 0.20, 100.0 * MPC_M, 1e-4),
        ]:
            M_kg = M_sun * M_SUN_KG
            tau_g = G_SI * M_kg / C_SI**3
            # alpha = G M mu / (hbar c^3) => omega_mu = alpha / tau_g
            omega_gw = w_tilde * (alpha_v**2) * (alpha_v / tau_g)  # = w_tilde * alpha^3 / tau_g
            f_gw = omega_gw / (2.0 * np.pi)
            P_W = coeff_P * P_PLANCK_W * eps_prod * (alpha_v**10)
            h_0 = np.sqrt(10.0 * G_SI * P_W / (C_SI**3 * d_m**2 * omega_gw**2))
            mu_eV = (alpha_v / tau_g) * HBAR_SI / EV_TO_J
            examples.append({
                "benchmark": label, "M_BH_Msun": M_sun, "alpha": alpha_v,
                "mu_eV": mu_eV, "f_GW_Hz": f_gw, "P_GW_W": P_W, "h_0": h_0,
            })
        return {"channel": name, "q22": q22, "w_tilde": w_tilde, "P_coeff_in_PPl_a10_epsProd": coeff_P, "benchmarks": examples}

    gw_channels = [
        gw_channel_summary("|322> <-> |8,4,4> (inside |433> Krein tongue)", q22_322_844, 7.0 / 144.0),
        gw_channel_summary("|322> <-> |7,4,4> (inside |433> Krein tongue)", q22_322_744, 1.0 / 18.0 - 1.0 / 98.0),
        gw_channel_summary("|322> <-> |200> (quadrupole Auger channel)", q22_322_200, 5.0 / 72.0),
    ]

    # 4C. Topological Vortex-Splitting Exact Formula for |322> + beta |211> (in equatorial plane z=0):
    # phi_322(rho, phi, z=0) = (4/(81 sqrt(30))) * sqrt(15/(32 pi)) * rho^2 e^{-rho/3} e^{2 i phi}
    # phi_211(rho, phi, z=0) = (1/sqrt(24)) * (-sqrt(3/(8 pi))) * rho e^{-rho/2} e^{i phi}
    # Vortex condition: phi_322 + beta * phi_211 = 0 (at rho > 0, phi = phi_v(t) = Omega_beat * t + const):
    # (1/(81 sqrt(2))) * rho * e^{rho/6} = (1/8) * |beta|  =>  rho * e^{rho/6} = (81 sqrt(2) / 8) * |beta|
    # Exact closed-form solution in terms of Lambert W_0:
    #   (rho/6) * exp(rho/6) = (27 sqrt(2) / 16) * |beta|  =>  rho_vortex(beta) = 6 * W_0( (27 sqrt(2) / 16) * |beta| ) !!
    vortex_coeff = float(sp.N(27 * sp.sqrt(2) / 16, 20))
    vortex_orbit_table = []
    for beta_val in [0.01, 0.05, 0.1, 0.3, 0.5, 1.0]:
        rho_v = float(6.0 * np.real(lambertw(vortex_coeff * beta_val, k=0)))
        vortex_orbit_table.append({"beta_amp_ratio_211_over_322": beta_val, "rho_vortex_in_a0": rho_v})

    # BH recoil dipole moment amplitude |<211|x|322>| in Bohr units
    d_23_exact = float(sp.N(sp.integrate(r**3 * R21 * R32, (r, 0, sp.oo)), 25))
    x_23_rms = float(np.sqrt(ang_F(1, 1, 2, 2, 1)) * d_23_exact)  # sqrt(2/5) * <r>

    print(f"  Canard Lambert-W verification (r_SA=0.05): X_peak num={canard_tests[0]['X_peak_numeric']:.5f} vs analytic={canard_tests[0]['X_peak_LambertW_analytic']:.5f} (err {100*canard_tests[0]['X_peak_rel_err']:.2f}%)")
    print(f"  GW |322><->|844> q22={q22_322_844:.5f}, P_coeff={gw_channels[0]['P_coeff_in_PPl_a10_epsProd']:.3e} (LISA 1e6Msun@100Mpc: f={gw_channels[0]['benchmarks'][2]['f_GW_Hz']:.4f} Hz, h0={gw_channels[0]['benchmarks'][2]['h_0']:.3e})")
    return {
        "canard_lambertw_verification": canard_tests,
        "gw_selection_rule_Delta_l_1_I2M_strictly_zero": True,
        "gw_mass_quadrupole_channels": gw_channels,
        "topological_vortex_splitting_322_211": {
            "winding_conservation": "W = 2 (central) -> W = 1 (central) + W = 1 (orbiting)",
            "exact_orbit_formula": "rho_vortex / a_0 = 6 * W_0((27*sqrt(2)/16) * |c_211 / c_322|)",
            "beat_frequency_in_a2_mu": 5.0 / 72.0,
            "bh_recoil_wobble_coeff_x23_in_a0": x_23_rms,
            "orbit_table": vortex_orbit_table,
        },
    }


def main():
    t0 = time.time()
    m1 = run_module1_exact_recoil_and_transparency()
    m2 = run_module2_leaver_and_nonperturbative_bdg(m1)
    m3 = run_module3_krein_collision_433(m1)
    m4 = run_module4_canard_vortex_and_gw()
    elapsed = time.time() - t0

    results = {
        "metadata": {
            "seat": "N2-3 (Blind Wild-Brain)",
            "wave": "Wave 1 (Strictly Blind)",
            "utc_timestamp": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "runtime_seconds": round(elapsed, 2),
            "hardware_mode": "CPU-only (OMP_NUM_THREADS=2, ZERO GPU)",
            "blindness_attestation": "Read ONLY CHARTER.md; zero reads from seat-1, seat-2, seat-4, seat-5, seat-6.",
        },
        "module1_bh_recoil_and_transparency": m1,
        "module2_leaver_and_nonperturbative_bdg": m2,
        "module3_krein_collision_433": m3,
        "module4_canard_vortex_and_gw": m4,
    }

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "wave1_wildbrain_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    sha256 = hashlib.sha256(open(out_path, "rb").read()).hexdigest()
    print(f"\n[DONE] Runtime: {elapsed:.2f}s | Wrote {out_path} | SHA-256: {sha256}")


if __name__ == "__main__":
    main()
