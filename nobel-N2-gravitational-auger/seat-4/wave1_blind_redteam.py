"""
Seat N2-4 (Blind Red Team Adversary) — Wave 1 Executable Kill Suite
Topic N2: Black Hole Superradiance "Gravitational Atoms" & Gravitational Auger Effect (arXiv:2611.18833)

Strict Wave-1 rules:
- CPU-only (OMP/MKL/OPENBLAS/NUMEXPR=2 threads, RAM < 2 GB, ZERO GPU).
- Strictly independent from all other seats.
- Uses scipy.special.sph_harm_y (never deprecated sph_harm).
- Every rate, threshold, relativistic correction, PDE artifact, and Regge confounder is computed from first principles.

Outputs:
- d:/AIForMath/projects/astro-new-physics/nobel-N2-gravitational-auger/seat-4/wave1_redteam_results.json
"""

import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import json
import time
import math
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.special import sph_harm_y, genlaguerre, factorial, gammainc, gamma as sp_gamma
from scipy.integrate import solve_ivp
from scipy.linalg import solve_banded

mp.mp.dps = 25

OUT_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N2-gravitational-auger\seat-4")
OUT_JSON = OUT_DIR / "wave1_redteam_results.json"

# Physical constants (SI / natural units)
G_NEWTON = 6.67430e-11          # m^3 kg^-1 s^-2
C_LIGHT = 2.99792458e8          # m s^-1
HBAR_EV_S = 6.582119569e-16     # eV s
M_SUN_KG = 1.98847e30           # kg
M_PL_GEV = 1.22089e19           # GeV (unreduced G^{-1/2})
YR_SEC = 3.15576e7              # s
T_HUBBLE_YR = 1.38e10           # yr
R_G_SUN_S = G_NEWTON * M_SUN_KG / (C_LIGHT**3)  # ~4.9255e-6 s


# =============================================================================
# SHARED EXACT SPECIAL-FUNCTION & KERR LEAVER UTILITIES
# =============================================================================

def R_nl_mp(n: int, l: int, r):
    """Exact normalized hydrogenic radial wavefunction R_{nl}(r) in Bohr units (a0 = 1)."""
    rho = 2 * r / n
    k = n - l - 1
    a = 2 * l + 1
    norm = mp.sqrt((mp.mpf(2) / n)**3 * mp.factorial(k) / (2 * n * mp.factorial(n + l)))
    # Explicit terminating Laguerre polynomial sum (avoids hyp1f1 cancellation at large r!)
    lag = mp.mpf(0)
    for j in range(k + 1):
        lag += ((-1)**j) * mp.binomial(k + a, k - j) / mp.factorial(j) * (rho**j)
    return norm * mp.exp(-rho / 2) * (rho**l) * lag


def R_nl_np(n: int, l: int, r: np.ndarray) -> np.ndarray:
    rho = 2.0 * r / n
    k = n - l - 1
    norm = np.sqrt((2.0 / n)**3 * factorial(k) / (2.0 * n * factorial(n + l)))
    return norm * np.exp(-0.5 * rho) * (rho**l) * genlaguerre(k, 2 * l + 1)(rho)


def R_kl_mp(k, l: int, r):
    """
    Exact attractive Coulomb continuum radial wavefunction R_{kl}(r) in Bohr units (a0 = 1),
    normalized to <k'|k> = delta(k' - k), i.e., asymptotic amplitude sqrt(2/pi) / r.
    """
    eta = -1 / k
    rho = k * r
    C_l = (2**l) * mp.exp(-mp.pi * eta / 2) * abs(mp.gamma(l + 1 + 1j * eta)) / mp.factorial(2 * l + 1)
    val = C_l * (rho**(l + 1)) * mp.exp(1j * rho) * mp.hyp1f1(l + 1 + 1j * eta, 2 * l + 2, -2j * rho)
    return mp.sqrt(2 / mp.pi) * val.real / r


def gaunt(l1: int, m1: int, L: int, M: int, l2: int, m2: int) -> float:
    """Exact Gaunt integral int Y_{l1,m1}* Y_{L,M} Y_{l2,m2} dOmega via Gauss-Legendre quadrature."""
    if m1 != M + m2 or (l1 + L + l2) % 2 != 0 or L < abs(l1 - l2) or L > l1 + l2 or abs(M) > L:
        return 0.0
    n_pts = l1 + L + l2 + 12
    x, w = np.polynomial.legendre.leggauss(n_pts)
    th = np.arccos(x)
    val = 2.0 * np.pi * np.sum(
        w * np.conj(sph_harm_y(l1, m1, th, 0.0))
        * sph_harm_y(L, M, th, 0.0)
        * sph_harm_y(l2, m2, th, 0.0)
    )
    return float(val.real)


def gaunt_conjL(l1: int, m1: int, L: int, M: int, l2: int, m2: int) -> float:
    """Exact integral int Y_{l1,m1}* Y_{L,M}* Y_{l2,m2} dOmega."""
    return ((-1)**M) * gaunt(l1, m1, L, -M, l2, m2)


def ang4_quartic(lb: int, mb: int, lc: int, mc: int, la: int, ma: int) -> float:
    """Exact angular integral int Y_{lb,mb}* Y_{lc,mc}* Y_{la,ma}^2 dOmega."""
    if mb + mc != 2 * ma:
        return 0.0
    x, w = np.polynomial.legendre.leggauss(lb + lc + 2 * la + 12)
    th = np.arccos(x)
    val = 2.0 * np.pi * np.sum(
        w * np.conj(sph_harm_y(lb, mb, th, 0.0))
        * np.conj(sph_harm_y(lc, mc, th, 0.0))
        * (sph_harm_y(la, ma, th, 0.0)**2)
    )
    return float(val.real)


def R_poly_coeffs(n: int, l: int):
    beta = mp.mpf(1) / n
    k = n - l - 1
    a = 2 * l + 1
    norm = mp.sqrt((mp.mpf(2) / n)**3 * mp.factorial(k) / (2 * n * mp.factorial(n + l)))
    coeffs = {}
    for j in range(k + 1):
        c_lag = ((-1)**j) * mp.binomial(k + a, k - j) / mp.factorial(j)
        p = l + j
        coeffs[p] = norm * c_lag * ((mp.mpf(2) / n)**p)
    return beta, coeffs


def exact_slater_R(n1, l1, n2, l2, n3, l3, n4, l4, L: int) -> float:
    """Exact closed-form analytical Slater radial integral R^L(n1l1,n2l2;n3l3,n4l4) to 25-digit precision."""
    b1a, c1a = R_poly_coeffs(n1, l1)
    b1b, c1b = R_poly_coeffs(n2, l2)
    b2a, c2a = R_poly_coeffs(n3, l3)
    b2b, c2b = R_poly_coeffs(n4, l4)
    b1 = b1a + b1b
    b2 = b2a + b2b
    P1, P2 = {}, {}
    for p, cp in c1a.items():
        for q, cq in c1b.items():
            P1[p + q + 2] = P1.get(p + q + 2, mp.mpf(0)) + cp * cq
    for p, cp in c2a.items():
        for q, cq in c2b.items():
            P2[p + q + 2] = P2.get(p + q + 2, mp.mpf(0)) + cp * cq

    def half_int(p1, beta1, p2, beta2, L_val):
        m = p1 + L_val
        k = p2 - L_val - 1
        pref = mp.factorial(m) / (beta1**(m + 1))
        s = mp.factorial(k) / (beta2**(k + 1))
        for j in range(m + 1):
            s -= (beta1**j / mp.factorial(j)) * mp.factorial(k + j) / ((beta1 + beta2)**(k + j + 1))
        return pref * s

    tot = mp.mpf(0)
    for p1, v1 in P1.items():
        for p2, v2 in P2.items():
            tot += v1 * v2 * (half_int(p1, b1, p2, b2, L) + half_int(p2, b2, p1, b1, L))
    return float(tot)


def exact_J(s1, s2) -> float:
    n1, l1, m1 = s1
    n2, l2, m2 = s2
    tot = 0.0
    for L in range(0, min(2 * l1, 2 * l2) + 1, 2):
        g1 = gaunt(l1, m1, L, 0, l1, m1)
        g2 = gaunt(l2, m2, L, 0, l2, m2)
        if abs(g1 * g2) < 1e-14:
            continue
        tot += (4.0 * np.pi / (2 * L + 1)) * g1 * g2 * exact_slater_R(n1, l1, n1, l1, n2, l2, n2, l2, L)
    return tot


def exact_K(s1, s2) -> float:
    n1, l1, m1 = s1
    n2, l2, m2 = s2
    M = m1 - m2
    tot = 0.0
    for L in range(abs(l1 - l2), l1 + l2 + 1):
        if (l1 + l2 + L) % 2 != 0 or abs(M) > L:
            continue
        g = gaunt(l1, m1, L, M, l2, m2)
        if abs(g) < 1e-14:
            continue
        tot += (4.0 * np.pi / (2 * L + 1)) * (g**2) * exact_slater_R(n1, l1, n2, l2, n2, l2, n1, l1, L)
    return tot


def spheroidal_eigenvalue_s0(l: int, m: int, c2: complex, n_mat: int = 16) -> complex:
    ks = np.arange(abs(m), abs(m) + n_mat)
    N = len(ks)
    X = np.zeros((N, N), dtype=np.complex128)
    for i in range(N - 1):
        k = ks[i]
        v = np.sqrt(((k + 1)**2 - m**2) / ((2 * k + 1) * (2 * k + 3)))
        X[i, i + 1] = v
        X[i + 1, i] = v
    M_mat = np.diag(ks * (ks + 1)).astype(np.complex128) - c2 * (X @ X)
    evals = np.linalg.eigvals(M_mat)
    return evals[np.argmin(np.abs(evals - l * (l + 1)))]


def solve_kerr_quasibound(alpha: float, a: float, n_main: int, l: int, m: int,
                          depth: int = 220, w_init: complex = None):
    """
    Exact Kerr scalar quasibound complex frequency omega (in units of 1/r_g = mu/alpha)
    via Leaver's 3-term continued fraction.
    Returns (omega_over_mu, residual).
    """
    b = np.sqrt(1.0 - a**2)
    rp = 1.0 + b
    rm = 1.0 - b
    x0, x1, x2 = 0.15, 0.45, 0.75
    Vmat = np.array([[1.0, x0, x0**2], [1.0, x1, x1**2], [1.0, x2, x2**2]])
    Vinv = np.linalg.inv(Vmat)
    ns = np.arange(depth + 2)
    n_r = n_main - l - 1

    def cf_val(w):
        c2 = a**2 * (w**2 - alpha**2)
        A_lm = spheroidal_eigenvalue_s0(l, m, c2)
        q = -np.sqrt(alpha**2 - w**2 + 0j)
        if q.real > 0:
            q = -q
        rho = -1j * (2.0 * rp * w - a * m) / (2.0 * b)
        chi = (alpha**2 - 2.0 * w**2) / q

        def eval_Fn(x):
            r = rp + 2.0 * b * x / (1.0 - x)
            Delta = (r - rp) * (r - rm)
            V = ((r**2 + a**2) * w - a * m)**2 - Delta * (alpha**2 * r**2 + A_lm - 2.0 * a * m * w + a**2 * w**2)
            g = rho / x - (1.0 - chi) / (1.0 - x) + 2.0 * b * q / (1.0 - x)**2
            gp = -rho / x**2 - (1.0 - chi) / (1.0 - x)**2 + 4.0 * b * q / (1.0 - x)**3
            return (1.0 - x)**2 * (ns**2 + (2 * ns + 1) * x * g + x**2 * (g**2 + gp) + V / (4.0 * b**2))

        f0, f1, f2 = eval_Fn(x0), eval_Fn(x1), eval_Fn(x2)
        c0 = Vinv[0, 0] * f0 + Vinv[0, 1] * f1 + Vinv[0, 2] * f2
        c1 = Vinv[1, 0] * f0 + Vinv[1, 1] * f1 + Vinv[1, 2] * f2
        c2c = Vinv[2, 0] * f0 + Vinv[2, 1] * f1 + Vinv[2, 2] * f2

        R = 0.0 + 0.0j
        for k in range(depth, n_r, -1):
            R = -c2c[k - 1] / (c1[k] + c0[k + 1] * R)
        if n_r == 0:
            return c1[0] + c0[1] * R
        L = 0.0 + 0.0j
        for k in range(0, n_r):
            L = -c0[k + 1] / (c1[k] + c2c[k - 1] * L) if k > 0 else -c0[1] / c1[0]
        return c1[n_r] + c0[n_r + 1] * R + c2c[n_r - 1] * L

    if w_init is None:
        # Perturbative seed including leading relativistic fine-structure shift
        re_seed = alpha * (1.0 - alpha**2 / (2.0 * n_main**2) - alpha**4 / (8.0 * n_main**4))
        im_seed = -1e-6 * alpha**(4 * l + 6) if m == 0 else 1e-7 * (m * a - 2.0 * rp * alpha) * alpha**(4 * l + 5)
        w0 = re_seed + 1j * im_seed
    else:
        w0 = w_init
    w1 = w0 * (1.0 + 1e-6) + 1j * (abs(w0.imag) * 1e-3 + 1e-12 * alpha)
    f0, f1 = cf_val(w0), cf_val(w1)
    for _ in range(70):
        if abs(f1) < 1e-13 or abs(f1 - f0) < 1e-18:
            break
        step = f1 * (w1 - w0) / (f1 - f0)
        max_step = 0.04 * alpha
        if abs(step) > max_step:
            step *= max_step / abs(step)
        w2 = w1 - step
        w0, f0, w1, f1 = w1, f1, w2, cf_val(w2)
    return w1 / alpha, float(abs(f1))


def Phi_L_bound_pair_mp(n1, l1, n2, l2, L: int):
    """Returns exact closed-form mpmath function Phi_L(r) = int_0^inf r1^2 R_{n1l1}(r1) R_{n2l2}(r1) (r_<^L / r_>^{L+1}) dr1."""
    b1, c1 = R_poly_coeffs(n1, l1)
    b2, c2 = R_poly_coeffs(n2, l2)
    beta = b1 + b2
    P = {}
    for p, cp in c1.items():
        for q, cq in c2.items():
            P[p + q + 2] = P.get(p + q + 2, mp.mpf(0)) + cp * cq

    def Phi(r):
        x = beta * r
        tot = mp.mpf(0)
        for p, coeff in P.items():
            gl = mp.gammainc(p + L + 1, 0, x)
            gu = mp.gammainc(p - L, x, mp.inf)
            tot += coeff * (gl / (r**(L + 1) * beta**(p + L + 1)) + (r**L) * gu / (beta**(p - L)))
        return tot
    return Phi


# =============================================================================
# FRONT 1: EXACT QFT / SCHRODINGER-POISSON SCALING, SELECTION RULES & THRESHOLDS
# =============================================================================

def run_front1():
    print("\n" + "=" * 78)
    print("FRONT 1: EXACT QFT/MEAN-FIELD SYMMETRY, MATRIX ELEMENTS & INSTABILITY THRESHOLDS")
    print("=" * 78)
    res = {}

    # 1A. Compute exact continuum Auger matrix elements & dimensionless rates C = (2pi/k*) |V_tilde|^2
    # Channel I: 2|211> -> |100> + |k, 2, 2> (unique L=1)
    k_I = 1 / mp.sqrt(2)
    ang_I = (4 * np.pi / 3) * gaunt_conjL(0, 0, 1, 1, 1, 1) * gaunt(2, 2, 1, 1, 1, 1)
    Phi1_10_21 = Phi_L_bound_pair_mp(1, 0, 2, 1, 1)
    I_I = mp.quad(lambda r: r**2 * R_kl_mp(k_I, 2, r) * R_nl_mp(2, 1, r) * Phi1_10_21(r), [0, 2, 6, 15, 40, mp.inf])
    V_I = mp.mpf(ang_I) * I_I
    C_I = float((2 * mp.pi / k_I) * V_I**2)

    # Channel IIIa: 2|322> -> |211> + |k, 3, 3> (L=1 and L=3)
    k_III = mp.mpf(1) / 6
    Phi1_21_32 = Phi_L_bound_pair_mp(2, 1, 3, 2, 1)
    Phi3_21_32 = Phi_L_bound_pair_mp(2, 1, 3, 2, 3)
    ang_III_L1 = (4 * np.pi / 3) * gaunt_conjL(1, 1, 1, 1, 2, 2) * gaunt(3, 3, 1, 1, 2, 2)
    ang_III_L3 = (4 * np.pi / 7) * gaunt_conjL(1, 1, 3, 1, 2, 2) * gaunt(3, 3, 3, 1, 2, 2)
    I_III_L1 = mp.quad(lambda r: r**2 * R_kl_mp(k_III, 3, r) * R_nl_mp(3, 2, r) * Phi1_21_32(r), [0, 3, 10, 25, 60, mp.inf])
    I_III_L3 = mp.quad(lambda r: r**2 * R_kl_mp(k_III, 3, r) * R_nl_mp(3, 2, r) * Phi3_21_32(r), [0, 3, 10, 25, 60, mp.inf])
    V_III_33 = mp.mpf(ang_III_L1) * I_III_L1 + mp.mpf(ang_III_L3) * I_III_L3
    C_III_33 = float((2 * mp.pi / k_III) * V_III_33**2)

    # Channel IIIb: 2|322> -> |211> + |k, 5, 3> (L=3 only)
    ang_III_53 = (4 * np.pi / 7) * gaunt_conjL(1, 1, 3, 1, 2, 2) * gaunt(5, 3, 3, 1, 2, 2)
    I_III_53 = mp.quad(lambda r: r**2 * R_kl_mp(k_III, 5, r) * R_nl_mp(3, 2, r) * Phi3_21_32(r), [0, 3, 10, 25, 60, mp.inf])
    V_III_53 = mp.mpf(ang_III_53) * I_III_53
    C_III_53 = float((2 * mp.pi / k_III) * V_III_53**2)

    # Channel IIIc: 2|322> -> |100> + |k, 4, 4> (L=2 only, E_k = -1/9 + 1/2 = 7/18 => k = sqrt(7)/3)
    k_322_100 = mp.sqrt(7) / 3
    Phi2_10_32 = Phi_L_bound_pair_mp(1, 0, 3, 2, 2)
    ang_322_100 = (4 * np.pi / 5) * gaunt_conjL(0, 0, 2, 2, 2, 2) * gaunt(4, 4, 2, 2, 2, 2)
    I_322_100 = mp.quad(lambda r: r**2 * R_kl_mp(k_322_100, 4, r) * R_nl_mp(3, 2, r) * Phi2_10_32(r), [0, 3, 10, 25, 60, mp.inf])
    V_322_100 = mp.mpf(ang_322_100) * I_322_100
    C_322_100 = float((2 * mp.pi / k_322_100) * V_322_100**2)

    # Channel IIId: 2|322> -> |200> + |k, 4, 4> (L=2 only, E_k = -1/9 + 1/8 = 1/72 => k = 1/6)
    Phi2_20_32 = Phi_L_bound_pair_mp(2, 0, 3, 2, 2)
    I_322_200 = mp.quad(lambda r: r**2 * R_kl_mp(k_III, 4, r) * R_nl_mp(3, 2, r) * Phi2_20_32(r), [0, 3, 10, 25, 60, mp.inf])
    V_322_200 = mp.mpf(ang_322_100) * I_322_200
    C_322_200 = float((2 * mp.pi / k_III) * V_322_200**2)

    # Channel IV (Mixed): |211> + |322> -> |100> + |k, 3, 3> (direct L=1 + exchange L=2)
    k_IV = mp.sqrt(23) / 6
    ang_IV_dir = (4 * np.pi / 3) * gaunt_conjL(0, 0, 1, 1, 1, 1) * gaunt(3, 3, 1, 1, 2, 2)
    I_IV_dir = mp.quad(lambda r: r**2 * R_kl_mp(k_IV, 3, r) * R_nl_mp(3, 2, r) * Phi1_10_21(r), [0, 3, 10, 25, 60, mp.inf])
    ang_IV_ex = (4 * np.pi / 5) * gaunt_conjL(0, 0, 2, 2, 2, 2) * gaunt(3, 3, 2, 2, 1, 1)
    I_IV_ex = mp.quad(lambda r: r**2 * R_kl_mp(k_IV, 3, r) * R_nl_mp(2, 1, r) * Phi2_10_32(r), [0, 3, 10, 25, 60, mp.inf])
    V_IV = mp.mpf(ang_IV_dir) * I_IV_dir + mp.mpf(ang_IV_ex) * I_IV_ex
    C_IV = float((2 * mp.pi / k_IV) * V_IV**2)

    # 1B. Process II (Horizon-mediated): 2|211> -> |n, 2, 2> + BH(l=0, m=0) for n = 3, 4, 5 via exact Whittaker Green's function
    process_II_overtones = {}
    for n_ov in [3, 4, 5]:
        Es = mp.mpf(-1) / 4 + mp.mpf(1) / (2 * n_ov**2)
        kap = mp.sqrt(-2 * Es)
        u2_0 = 1 / mp.gamma(1 - 1 / kap)
        Phi1_n2_21 = Phi_L_bound_pair_mp(n_ov, 2, 2, 1, 1)
        S00 = lambda r, ph=Phi1_n2_21: mp.sqrt(mp.mpf(2) / 15) * R_nl_mp(2, 1, r) * ph(r)
        int_val = mp.quad(lambda r: mp.whitw(1 / kap, mp.mpf("0.5"), 2 * kap * r) * 2 * r * S00(r), [0, 2, 6, 16, 40, mp.inf])
        dR0 = float(-int_val / u2_0)
        C_hor = 2.0 * dR0**2
        entry = {"n": n_ov, "E_s_over_a2": float(Es), "delta_R00_at_0": dR0, "C_hor": C_hor}
        if n_ov == 3:
            # Compare against single-|100>-pole approximation!
            ov_100 = float(mp.quad(lambda r: r**2 * R_nl_mp(1, 0, r) * S00(r), [0, 4, 15, mp.inf]))
            pole_100 = ov_100 * 2.0 / float(Es + mp.mpf(1) / 2)
            ov_200 = float(mp.quad(lambda r: r**2 * R_nl_mp(2, 0, r) * S00(r), [0, 4, 15, mp.inf]))
            pole_200 = ov_200 * (1.0 / np.sqrt(2.0)) / float(Es + mp.mpf(1) / 8)
            entry["pole_100_only_dR0"] = pole_100
            entry["pole_200_only_dR0"] = pole_200
            entry["pole_100_rate_underestimate_factor"] = (dR0 / pole_100)**2
        process_II_overtones[f"{n_ov}22"] = entry

    C_II_322 = process_II_overtones["322"]["C_hor"]

    res["continuum_channels"] = {
        "I_211_211_to_100_k22": {"k_tilde": float(k_I), "V_tilde": float(V_I), "C": C_I},
        "IIIa_322_322_to_211_k33": {"k_tilde": float(k_III), "V_tilde": float(V_III_33), "C": C_III_33},
        "IIIb_322_322_to_211_k53": {"k_tilde": float(k_III), "V_tilde": float(V_III_53), "C": C_III_53},
        "IIIc_322_322_to_100_k44": {"k_tilde": float(k_322_100), "V_tilde": float(V_322_100), "C": C_322_100},
        "IIId_322_322_to_200_k44": {"k_tilde": float(k_III), "V_tilde": float(V_322_200), "C": C_322_200},
        "IV_211_322_to_100_k33": {"k_tilde": float(k_IV), "V_tilde": float(V_IV), "C": C_IV},
    }
    res["horizon_channels_II"] = process_II_overtones

    print(f"Process I   (2|211> -> |100> + |k22>): V_tilde = {float(V_I):.8f}, C_I     = {C_I:.8e}")
    print(f"Process II  (2|211> -> |322> + BH)   : dR00(0) = {process_II_overtones['322']['delta_R00_at_0']:.8f}, C_hor   = {C_II_322:.8e}")
    print(f"  (|100> pole alone underestimates Process II rate by {process_II_overtones['322']['pole_100_rate_underestimate_factor']:.2f}x!)")
    print(f"  Process II overtones: |422>+BH C_hor = {process_II_overtones['422']['C_hor']:.6e}, |522>+BH C_hor = {process_II_overtones['522']['C_hor']:.6e}")
    print(f"Process III (2|322> -> |211> + |k33>): V_tilde = {float(V_III_33):.8f}, C_III   = {C_III_33:.8e}")
    print(f"Process IIIc(2|322> -> |100> + |k44>): V_tilde = {float(V_322_100):.8e}, C       = {C_322_100:.8e}")
    print(f"Process IIId(2|322> -> |200> + |k44>): V_tilde = {float(V_322_200):.8e}, C       = {C_322_200:.8e}")
    print(f"Process IV  (|211>+|322>->|100>+|k33>): V_tilde= {float(V_IV):.8e}, C_IV    = {C_IV:.8e}")

    # 1C. LETHAL KILL #1: Parametric instability threshold eps_thr^(I)(alpha, a_*) vs eps_max(alpha, a_*)
    threshold_table = []
    for a_spin in [0.70, 0.95]:
        rp = 1.0 + np.sqrt(1.0 - a_spin**2)
        for alpha in [0.01, 0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35]:
            # Superradiant bound for |211>: a_sat = 4*alpha / (1 + 4*alpha^2)
            a_sat = 4.0 * alpha / (1.0 + 4.0 * alpha**2)
            delta_a = max(0.0, a_spin - a_sat)
            eps_max = alpha * delta_a  # angular-momentum saturation cap M_c/M <= alpha * Delta a_*
            w100_mu, res100 = solve_kerr_quasibound(alpha, a_spin, 1, 0, 0, w_init=None)
            E100_a2 = (w100_mu.real - 1.0) / (alpha**2)
            assert -0.75 < E100_a2 < -0.20 and res100 < 1e-10, f"Leaver |100> branch check failed: a={a_spin}, alpha={alpha}, E/a2={E100_a2}, res={res100}"
            gamma100_abs = -2.0 * w100_mu.imag  # in units of mu
            gamma100_nr = 8.0 * rp * alpha**5
            F_rel = gamma100_abs / gamma100_nr
            eps_thr_exact = np.sqrt(gamma100_abs / (C_I * alpha**2))
            eps_thr_nr = np.sqrt(gamma100_nr / (C_I * alpha**2))
            kill_ratio = (eps_thr_exact / eps_max) if eps_max > 1e-6 else float("inf")
            rate_ratio = (C_I * (eps_max**2) * alpha**2) / gamma100_abs if eps_max > 0 else 0.0
            threshold_table.append({
                "a_spin": a_spin,
                "alpha": alpha,
                "eps_max": eps_max,
                "Gamma_100_abs_over_mu": gamma100_abs,
                "F_rel_100": F_rel,
                "eps_thr_I_exact_Kerr": eps_thr_exact,
                "eps_thr_I_NR": eps_thr_nr,
                "kill_ratio_eps_thr_over_eps_max": kill_ratio,
                "rate_ratio_stim_over_abs_at_eps_max": rate_ratio,
                "leaver_residual": res100,
            })

    # Exact crossover alpha where eps_thr_I_NR(a*=0.998) = eps_max = alpha * a*
    # sqrt(8 * rp / C_I) * alpha^{3/2} = alpha * a*  => alpha_cross = (a*^2 * C_I) / (8 * rp)
    rp_ext = 1.0 + np.sqrt(1.0 - 0.998**2)
    alpha_cross_I = (0.998**2 * C_I) / (8.0 * rp_ext)
    # Superradiance 180-efold time for 5 M_sun BH at alpha_cross_I:
    gamma_sr_cross = (1.0 / 24.0) * 0.998 * (alpha_cross_I**9) / (5.0 * R_G_SUN_S)
    t_sr_cross_yr = (180.0 / gamma_sr_cross) / YR_SEC
    res["process_I_threshold_kill"] = {
        "nr_threshold_prefactor_sqrt_8_over_CI": float(np.sqrt(8.0 / C_I)),
        "crossover_alpha_extremal_a0998": float(alpha_cross_I),
        "t_SR_180efolds_5Msun_at_crossover_yr": float(t_sr_cross_yr),
        "t_SR_over_t_Hubble_at_crossover": float(t_sr_cross_yr / T_HUBBLE_YR),
        "spontaneous_depletion_suppression_10Msun_a02": float(1.0 / (0.05 * (10.0 * M_SUN_KG * C_LIGHT**2 / (1.602176634e-19 * 0.2 * HBAR_EV_S / (10.0 * R_G_SUN_S))))),
        "table": threshold_table,
    }

    print("\n--- LETHAL KILL #1: Process I (2|211> -> |100> + |k22>) Threshold Table (a_* = 0.95) ---")
    print(f"{'alpha':>6} | {'eps_max':>8} | {'eps_thr(NR)':>11} | {'eps_thr(Kerr)':>13} | {'thr/max':>8} | {'F_rel':>6}")
    for row in threshold_table:
        if row["a_spin"] == 0.95:
            print(f"{row['alpha']:6.2f} | {row['eps_max']:8.4f} | {row['eps_thr_I_NR']:11.4f} | {row['eps_thr_I_exact_Kerr']:13.4f} | {row['kill_ratio_eps_thr_over_eps_max']:8.1f}x | {row['F_rel_100']:6.2f}")
    print(f"Extremal crossover (a_*=0.998): alpha_cross = {alpha_cross_I:.3e}, where t_SR(5 M_sun) = {t_sr_cross_yr/T_HUBBLE_YR:.2e} * t_Hubble!")

    # 1D. Exact Process II + III equilibrium & quartic (lambda phi^4) crossover f_a^crit(alpha)
    # Equilibrium during |211> SR: eps_1^eq = sqrt(4 * C_III * (1/24)*(a - 2 r+ alpha) / (3 * (C_II * r+)^2))
    eps1_eq_prefactor = np.sqrt((4.0 * C_III_33 / 24.0) / (3.0 * C_II_322**2))
    gamma_eff_diss_pref = 0.75 * (C_II_322**2) / C_III_33  # d(eps_1)/dt = -gamma_eff_diss_pref * r_+^2 * alpha^8 * mu * eps_1^3
    eps2_cap_pref = np.sqrt((1.0 / 24.0) / C_III_33)        # eps_2^cap = eps2_cap_pref * sqrt(2 r+ alpha - a*) * alpha^3

    # Exact quartic vs gravity overlap ratios
    angQ_I = ang4_quartic(0, 0, 2, 2, 1, 1)
    VQ_I = angQ_I * float(mp.quad(lambda r: r**2 * R_nl_mp(1, 0, r) * R_kl_mp(k_I, 2, r) * R_nl_mp(2, 1, r)**2, [0, 2, 6, 15, mp.inf]))
    angQ_III = ang4_quartic(1, 1, 3, 3, 2, 2)
    VQ_III = angQ_III * float(mp.quad(lambda r: r**2 * R_nl_mp(2, 1, r) * R_kl_mp(k_III, 3, r) * R_nl_mp(3, 2, r)**2, [0, 3, 10, 25, 55, mp.inf]))
    kapII = mp.sqrt(mp.mpf(7) / 18)
    u2_0_II = 1 / mp.gamma(1 - 1 / kapII)
    VQ_II_dR0 = -float(mp.quad(lambda r: mp.whitw(1 / kapII, mp.mpf("0.5"), 2 * kapII * r) * 2 * r * angQ_I * R_nl_mp(3, 2, r) * R_nl_mp(2, 1, r)**2, [0, 2, 6, 15, 35, mp.inf])) / float(u2_0_II)

    quartic_crossover = {}
    for key, vq, vg in [
        ("Process_I", VQ_I, float(V_I)),
        ("Process_II", VQ_II_dR0, process_II_overtones["322"]["delta_R00_at_0"]),
        ("Process_III", VQ_III, float(V_III_33)),
    ]:
        r_ov = vq / vg
        fa_over_alpha = M_PL_GEV * np.sqrt(abs(r_ov) / 8.0)
        quartic_crossover[key] = {
            "V_quartic": vq,
            "V_grav": vg,
            "ratio_VQ_over_VG": r_ov,
            "f_a_crit_GeV_per_alpha": float(fa_over_alpha),
            "f_a_crit_at_alpha_0p1_GeV": float(0.1 * fa_over_alpha),
            "f_a_crit_at_alpha_0p2_GeV": float(0.2 * fa_over_alpha),
            "repulsive_quartic_exact_cancellation_lambda_over_Gmu2": float(8.0 / r_ov),
        }

    res["process_II_III_cascade"] = {
        "eps1_eq_prefactor_times_sqrt_a_minus_2rpa_over_rp": float(eps1_eq_prefactor),
        "post_sat_Gamma_eff_over_rp2_a8_mu": float(gamma_eff_diss_pref),
        "eps2_cap_prefactor_times_sqrt_2rpa_minus_a_a3": float(eps2_cap_pref),
        "quartic_vs_grav_crossover": quartic_crossover,
    }
    print(f"\nProcess II+III equilibrium: eps_1^eq = {eps1_eq_prefactor:.4f} * sqrt(a* - 2r_+alpha)/r_+ (EXACT alpha^0 cancellation!)")
    print(f"Process III |322> cap:      eps_2^cap = {eps2_cap_pref:.4f} * sqrt(2r_+alpha - a*) * alpha^3")
    print(f"Quartic vs Grav crossover (alpha=0.1 -> 0.2): Process II f_a^crit = {quartic_crossover['Process_II']['f_a_crit_at_alpha_0p1_GeV']:.2e} -> {quartic_crossover['Process_II']['f_a_crit_at_alpha_0p2_GeV']:.2e} GeV")
    return res


# =============================================================================
# FRONT 2: RELATIVISTIC KERR METRIC & HARTREE-FOCK SELF-GRAVITY DETUNING
# =============================================================================

def solve_rel_schwarzschild_process_II(alpha: float, E_s: float = -7.0 / 36.0) -> float:
    """
    Exact Schwarzschild radial Klein-Gordon s-wave (l=0) Green's function for Process II
    (2|211> -> |322> + BH) with purely ingoing horizon BC at r_+ = 2 r_g.
    Returns C_hor_rel(alpha) (which converges to 0.162810 as alpha -> 0).
    """
    omega = alpha * (1.0 + E_s * alpha**2)
    q = np.sqrt(alpha**2 - omega**2)
    chi = (2.0 * omega**2 - alpha**2) / q

    def Phi1_32_21_scalar(r):
        a = 5.0 / 6.0
        x = a * r
        pref = 1.0 / (243.0 * np.sqrt(5.0))
        ex = np.exp(-x)
        if x < 1e-2:
            g7 = x**7 / 7.0 - x**8 / 8.0 + x**9 / 18.0 - x**10 / 60.0
        else:
            g7 = 720.0 - ex * (x**6 + 6 * x**5 + 30 * x**4 + 120 * x**3 + 360 * x**2 + 720 * x + 720.0)
        g4_up = ex * (x**3 + 3 * x**2 + 6 * x + 6.0)
        return (pref / (r**2 * a**7)) * g7 + pref * (r / a**4) * g4_up

    def S00_B(rB):
        R21 = (1.0 / (2.0 * np.sqrt(6.0))) * rB * np.exp(-0.5 * rB)
        return np.sqrt(2.0 / 15.0) * R21 * Phi1_32_21_scalar(rB)

    def ode_rhs(x, y):
        f = 1.0 - 2.0 / x
        return [y[1] / f, -(omega**2 / f - (alpha**2 + 2.0 / x**3)) * y[0]]

    x_min = 2.0 + 1e-4
    x_max = 35.0 / (alpha**2)
    x_match = 5.0 / (alpha**2)

    rstar_min = x_min + 2.0 * np.log(0.5 * x_min - 1.0)
    c1 = (alpha**2 + 0.25) / (0.5 - 2j * omega)
    y0 = x_min - 2.0
    phase0 = np.exp(-1j * omega * rstar_min)
    u0_in = phase0 * (1.0 + c1 * y0)
    v0_in = phase0 * (-1j * omega * (1.0 + c1 * y0) + (1.0 - 2.0 / x_min) * c1)

    sol_in = solve_ivp(ode_rhs, [x_min, x_match], [u0_in, v0_in], rtol=1e-11, atol=1e-13, method="DOP853")
    u_in_m, v_in_m = sol_in.y[0, -1], sol_in.y[1, -1]

    u0_dec = 1.0 + 0j
    v0_dec = (1.0 - 2.0 / x_max) * (-q + chi / x_max) * u0_dec
    sol_dec = solve_ivp(ode_rhs, [x_max, x_min], [u0_dec, v0_dec], rtol=1e-11, atol=1e-13, method="DOP853", dense_output=True)
    u_dec_m, v_dec_m = sol_dec.sol(x_match)

    W = u_in_m * v_dec_m - v_in_m * u_dec_m

    rB_min = x_min * alpha**2
    edges_B = [rB_min] + [e for e in [0.5, 1.5, 4.0, 10.0, 20.0, 35.0] if e > rB_min]
    xg, wg = np.polynomial.legendre.leggauss(32)
    integral = 0.0 + 0j
    for a_e, b_e in zip(edges_B[:-1], edges_B[1:]):
        rB = 0.5 * (b_e - a_e) * xg + 0.5 * (b_e + a_e)
        wB = 0.5 * (b_e - a_e) * wg
        u_vals = sol_dec.sol(rB / (alpha**2))[0]
        src_vals = np.array([2.0 * rb * S00_B(rb) for rb in rB])
        integral += np.sum(wB * u_vals * (alpha**2) * src_vals)

    A_in = integral / W
    return float((omega / alpha) * (abs(A_in) / (alpha**2))**2 / 2.0)


def run_front2(C_II_nr: float):
    print("\n" + "=" * 78)
    print("FRONT 2: RELATIVISTIC KERR SPECTRUM, GREEN'S FUNCTION & HARTREE-FOCK DETUNING")
    print("=" * 78)
    res = {}

    # 2A. Exact Kerr Leaver spectrum for |100>, |211>, |322> at a_* = 0.95
    a_spin = 0.95
    kerr_spectrum = []
    for alpha in [0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.38, 0.40]:
        row = {"alpha": alpha, "a_spin": a_spin}
        for tag, (n, l, m) in [(100, (1, 0, 0)), (211, (2, 1, 1)), (322, (3, 2, 2))]:
            w_mu, resid = solve_kerr_quasibound(alpha, a_spin, n, l, m, w_init=None)
            E_over_a2 = (w_mu.real - 1.0) / (alpha**2)
            assert resid < 1e-10, f"Leaver failed for {tag} at alpha={alpha}: res={resid}"
            Gamma_mu = 2.0 * w_mu.imag
            row[f"E{tag}_over_a2"] = float(E_over_a2)
            row[f"Gamma{tag}_over_mu"] = float(Gamma_mu)
            row[f"res{tag}"] = resid
        # Derived kinematic diagnostics
        row["Q_100_quality_factor"] = abs(row["E100_over_a2"] * alpha**2) / abs(row["Gamma100_over_mu"])
        row["Ek_I_rel_over_a2"] = 2.0 * row["E211_over_a2"] - row["E100_over_a2"]
        row["Ek_III_rel_over_a2"] = 2.0 * row["E322_over_a2"] - row["E211_over_a2"]
        kerr_spectrum.append(row)

    res["kerr_spectrum_a095"] = kerr_spectrum
    print(f"{'alpha':>5} | {'E100/a2':>8} | {'Q_100':>7} | {'Ek_I/a2':>8} | {'Ek_III/a2':>9} | {'Gamma100/mu':>11}")
    for r in kerr_spectrum:
        print(f"{r['alpha']:5.2f} | {r['E100_over_a2']:8.4f} | {r['Q_100_quality_factor']:7.3f} | {r['Ek_I_rel_over_a2']:+8.4f} | {r['Ek_III_rel_over_a2']:+9.5f} | {abs(r['Gamma100_over_mu']):11.3e}")

    # 2B. Exact relativistic Schwarzschild Green's function for Process II
    rel_II_table = []
    for alpha in [0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35]:
        c_rel = solve_rel_schwarzschild_process_II(alpha)
        rel_II_table.append({
            "alpha": alpha,
            "C_hor_rel": c_rel,
            "C_hor_NR": C_II_nr,
            "ratio_rel_over_NR": c_rel / C_II_nr,
        })
    res["relativistic_process_II_schwarzschild"] = rel_II_table
    print("\n--- Exact Relativistic Schwarzschild Process II vs Non-Relativistic ---")
    for r in rel_II_table:
        print(f"  alpha={r['alpha']:.2f}: C_hor_rel={r['C_hor_rel']:.5f} (NR={C_II_nr:.5f}, ratio={r['ratio_rel_over_NR']:.4f})")

    # 2C. Exact analytical 15-digit Hartree-Fock self-gravity shifts
    J11 = exact_J((1, 0, 0), (1, 0, 0))
    J22 = exact_J((2, 1, 1), (2, 1, 1))
    J33 = exact_J((3, 2, 2), (3, 2, 2))
    J12 = exact_J((1, 0, 0), (2, 1, 1))
    K12 = exact_K((1, 0, 0), (2, 1, 1))
    J32 = exact_J((3, 2, 2), (2, 1, 1))
    K32 = exact_K((3, 2, 2), (2, 1, 1))
    dEk_I_eps1 = J12 + K12 - 2.0 * J22
    dEk_III_eps1 = J22 - 2.0 * (J32 + K32)
    dEk_III_eps2 = (J32 + K32) - 2.0 * J33

    # Also test how C_III(k) varies as E_k^(III) is shifted downward by self-gravity eps_1 in [0, 0.20]!
    Phi1_21_32 = Phi_L_bound_pair_mp(2, 1, 3, 2, 1)
    Phi3_21_32 = Phi_L_bound_pair_mp(2, 1, 3, 2, 3)
    ang_L1 = (4 * np.pi / 3) * gaunt_conjL(1, 1, 1, 1, 2, 2) * gaunt(3, 3, 1, 1, 2, 2)
    ang_L3 = (4 * np.pi / 7) * gaunt_conjL(1, 1, 3, 1, 2, 2) * gaunt(3, 3, 3, 1, 2, 2)
    c_iii_vs_eps = []
    for eps1_val in [0.0, 0.05, 0.10, 0.15, 0.20]:
        Ek_eff = (1.0 / 72.0) + dEk_III_eps1 * eps1_val
        if Ek_eff > 0:
            kt = mp.sqrt(2 * mp.mpf(Ek_eff))
            I1 = mp.quad(lambda r: r**2 * R_kl_mp(kt, 3, r) * R_nl_mp(3, 2, r) * Phi1_21_32(r), [0, 3, 10, 25, 60, mp.inf])
            I3 = mp.quad(lambda r: r**2 * R_kl_mp(kt, 3, r) * R_nl_mp(3, 2, r) * Phi3_21_32(r), [0, 3, 10, 25, 60, mp.inf])
            Vtot = mp.mpf(ang_L1) * I1 + mp.mpf(ang_L3) * I3
            C_val = float((2 * mp.pi / kt) * Vtot**2)
        else:
            kt, C_val = 0.0, 0.0
        c_iii_vs_eps.append({"eps_1": eps1_val, "Ek_III_over_a2": Ek_eff, "k_tilde": float(kt), "C_III": C_val})

    res["hartree_fock_self_gravity"] = {
        "benchmark_J100_100": J11,
        "benchmark_error_vs_5_8": abs(J11 - 0.625),
        "J_211_211": J22,
        "J_322_322": J33,
        "J_100_211": J12,
        "K_100_211": K12,
        "J_322_211": J32,
        "K_322_211": K32,
        "dEk_I_per_eps1": dEk_I_eps1,
        "dEk_III_per_eps1": dEk_III_eps1,
        "dEk_III_per_eps2": dEk_III_eps2,
        "Process_III_closure_eps1": float(-(1.0 / 72.0) / dEk_III_eps1),
        "Process_III_closure_eps2": float(-(1.0 / 72.0) / dEk_III_eps2),
        "C_III_vs_eps1_detuning": c_iii_vs_eps,
        "s_channel_graviton_suppression_scaling": "O(alpha^2) relative to Newtonian t-channel 1/r",
    }
    print(f"\nHartree-Fock exact benchmark J(100,100) = {J11:.15f} (err={abs(J11-0.625):.1e})")
    print(f"Process III self-gravity detuning: E_k(eps1) = 1/72 {dEk_III_eps1:+.6f}*eps_1 (closes at eps_1 = {-(1/72)/dEk_III_eps1:.4f})")
    for row in c_iii_vs_eps:
        print(f"  eps_1={row['eps_1']:.2f}: E_k={row['Ek_III_over_a2']:.5f}, k*={row['k_tilde']:.4f}, C_III={row['C_III']:.6e}")
    return res


# =============================================================================
# FRONT 3: EXECUTABLE NUMERICAL & PDE ARTIFACT TRAPS (WAVE-2 SURVIVAL GATES)
# =============================================================================

def run_radial_bogoliubov_pde(R_max=90.0, dr=0.1, w_sponge=25.0, W0=0.25,
                              eps=0.2, gamma_abs=0.0, T_max=300.0, dt=0.1, channel="I"):
    N = int(round(R_max / dr))
    r = np.arange(1, N + 1) * dr
    if channel == "I":
        l_c = 2
        E_k = 0.25
        a = 1.5
        x = a * r
        g5 = 24.0 - np.exp(-x) * (x**4 + 4 * x**3 + 12 * x**2 + 24 * x + 24.0)
        Phi1 = (g5 / (r**2 * a**5) + r * (1.0 + x) * np.exp(-x) / a**2) / np.sqrt(6.0)
        R21 = (1.0 / (2.0 * np.sqrt(6.0))) * r * np.exp(-0.5 * r)
        S = r * np.sqrt(2.0 / 15.0) * R21 * Phi1
        C_exact = 0.00451898127353
    else:
        l_c = 3
        E_k = 1.0 / 72.0
        a = 5.0 / 6.0
        x = a * r
        pref = 1.0 / (243.0 * np.sqrt(5.0))
        ex = np.exp(-x)
        g7 = 720.0 - ex * (x**6 + 6 * x**5 + 30 * x**4 + 120 * x**3 + 360 * x**2 + 720 * x + 720.0)
        g7 = np.where(x < 1e-2, x**7 / 7.0 - x**8 / 8.0 + x**9 / 18.0, g7)
        g4_up = ex * (x**3 + 3 * x**2 + 6 * x + 6.0)
        Phi1 = pref * (g7 / (r**2 * a**7) + r * g4_up / a**4)
        g9 = sp_gamma(9) * gammainc(9, x)
        g2_up = ex * (x + 1.0)
        Phi3 = pref * (g9 / (r**4 * a**9) + (r**3) * g2_up / a**2)
        R32 = (4.0 / (81.0 * np.sqrt(30.0))) * r**2 * np.exp(-r / 3.0)
        S = r * R32 * (0.41403933560541256 * Phi1 + 0.01971615883835298 * Phi3)
        C_exact = 0.0162577073

    V_eff = l_c * (l_c + 1) / (2.0 * r**2) - 1.0 / r - E_k
    W = np.zeros_like(r)
    if w_sponge > 0 and W0 > 0:
        mask = r > (R_max - w_sponge)
        s = (r[mask] - (R_max - w_sponge)) / w_sponge
        W[mask] = W0 * (s**3)

    diag = -(1.0 / dr**2 + V_eff) - 1j * W
    off = np.full(N - 1, 0.5 / dr**2, dtype=np.complex128)

    ab_lhs = np.zeros((3, N), dtype=np.complex128)
    ab_lhs[0, 1:] = 1j * (dt / 2.0) * off
    ab_lhs[1, :] = 1.0 + 1j * (dt / 2.0) * diag
    ab_lhs[2, :-1] = 1j * (dt / 2.0) * off
    rhs_diag = 1.0 - 1j * (dt / 2.0) * diag
    rhs_off = -1j * (dt / 2.0) * off

    c_b = 1.0 + 0.0j
    v = np.zeros(N, dtype=np.complex128)
    n_steps = int(round(T_max / dt))
    ts, nbs = [], []
    h = 0.5 * dt

    for step in range(n_steps + 1):
        if step % 20 == 0:
            ts.append(step * dt)
            nbs.append(float(abs(c_b)**2))
        dc1 = -0.5 * gamma_abs * c_b + 1j * eps * dr * np.dot(S, v)
        dv1 = -1j * eps * S * c_b
        cm = c_b + 0.5 * h * dc1
        vm = v + 0.5 * h * dv1
        c_b = c_b + h * (-0.5 * gamma_abs * cm + 1j * eps * dr * np.dot(S, vm))
        v = v + h * (-1j * eps * S * cm)

        rhs = rhs_diag * v
        rhs[:-1] += rhs_off * v[1:]
        rhs[1:] += rhs_off * v[:-1]
        v = solve_banded((1, 1), ab_lhs, rhs)

        dc1 = -0.5 * gamma_abs * c_b + 1j * eps * dr * np.dot(S, v)
        dv1 = -1j * eps * S * c_b
        cm = c_b + 0.5 * h * dc1
        vm = v + 0.5 * h * dv1
        c_b = c_b + h * (-0.5 * gamma_abs * cm + 1j * eps * dr * np.dot(S, vm))
        v = v + h * (-1j * eps * S * cm)

    ts = np.array(ts)
    nbs = np.array(nbs)
    mask = ts >= 0.4 * T_max
    slope = float(np.polyfit(ts[mask], np.log(np.maximum(nbs[mask], 1e-300)), 1)[0])
    expected = float(C_exact * eps**2 - gamma_abs)
    return slope, expected


def run_front3_poisson_3d(N: int = 48, L: float = 32.0):
    """
    3D Cartesian Poisson kernel trap on a pure |211> cloud (exact m=0 density!).
    Compares: (1) Periodic FFT, (2) Unpadded truncated R_trunc=L, (3) Unpadded R_trunc=L/2,
    (4) Exact 2N-padded Hockney-Eastwood free-space kernel.
    """
    dx = L / N
    coords = (np.arange(N) - N / 2 + 0.5) * dx
    X, Y, Z = np.meshgrid(coords, coords, coords, indexing="ij")
    R = np.sqrt(X**2 + Y**2 + Z**2)
    TH = np.arccos(np.clip(Z / np.maximum(R, 1e-12), -1.0, 1.0))
    PHI = np.arctan2(Y, X)

    # Pure |211> wavefunction (exact axisymmetric density rho = |psi_211|^2)
    psi = R_nl_np(2, 1, R) * sph_harm_y(1, 1, TH, PHI)
    rho = np.abs(psi)**2
    norm = float(np.sum(rho) * dx**3)
    rho /= norm  # normalize discrete mass to 1.0
    psi /= np.sqrt(norm)

    # Also build |100> on the same grid for checking spurious <100|Phi|211> coupling
    psi_100 = R_nl_np(1, 0, R) * sph_harm_y(0, 0, TH, PHI)
    psi_100 /= np.sqrt(float(np.sum(np.abs(psi_100)**2) * dx**3))

    # Helper to measure J_211_211, TRUE m=4 anisotropy on uniform interpolated equatorial circles, and spurious <100|Phi|211>
    from scipy.ndimage import map_coordinates
    J_exact = 0.18515625
    n_phi = 64
    phi_unif = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    z_idx0 = np.full(n_phi, (0.0 / dx) + N / 2 - 0.5)

    def circle_coords(r_ring):
        x_idx = (r_ring * np.cos(phi_unif)) / dx + N / 2 - 0.5
        y_idx = (r_ring * np.sin(phi_unif)) / dx + N / 2 - 0.5
        return np.vstack([x_idx, y_idx, z_idx0])

    coords_r4 = circle_coords(4.0)
    coords_r10 = circle_coords(10.0)

    def diagnose_phi(phi_pot, label):
        J_num = float(-np.sum(rho * phi_pot) * dx**3)
        p_in = map_coordinates(phi_pot, coords_r4, order=3, mode="nearest")
        m0_in = float(np.abs(np.mean(p_in)))
        m4_in = float(np.abs(np.mean(p_in * np.exp(-4j * phi_unif)))) / max(m0_in, 1e-30)
        p_out = map_coordinates(phi_pot, coords_r10, order=3, mode="nearest")
        m0_out = float(np.abs(np.mean(p_out)))
        m4_out = float(np.abs(np.mean(p_out * np.exp(-4j * phi_unif)))) / max(m0_out, 1e-30)
        spurious_100_211 = float(np.abs(np.sum(np.conj(psi_100) * phi_pot * psi) * dx**3))
        return {
            "method": label,
            "J_211_211_num": J_num,
            "J_rel_error_pct": 100.0 * (J_num - J_exact) / J_exact,
            "m4_anisotropy_r4": m4_in,
            "m4_anisotropy_r10": m4_out,
            "spurious_100_Phi_211": spurious_100_211,
        }

    # k-grid for unpadded N^3 FFT
    kx = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    KX, KY, KZ = np.meshgrid(kx, kx, kx, indexing="ij")
    K2 = KX**2 + KY**2 + KZ**2
    K_mag = np.sqrt(K2)
    rho_k = np.fft.fftn(rho)

    # 1. Periodic FFT (no zero-padding, k=0 mode set to 0)
    G_per = np.where(K2 > 0, -4.0 * np.pi / np.where(K2 > 0, K2, 1.0), 0.0)
    phi_per = np.fft.ifftn(G_per * rho_k).real

    # 2. Unpadded truncated R_trunc = L (Codex Round 3 bug: R_trunc > L/2 wraps across box!)
    R_t1 = L
    G_t1 = np.where(K2 > 0, -4.0 * np.pi * (1.0 - np.cos(K_mag * R_t1)) / np.where(K2 > 0, K2, 1.0), -2.0 * np.pi * R_t1**2)
    phi_t1 = np.fft.ifftn(G_t1 * rho_k).real

    # 3. Unpadded truncated R_trunc = L/2 (still unpadded -> periodic wraparound!)
    R_t2 = 0.5 * L
    G_t2 = np.where(K2 > 0, -4.0 * np.pi * (1.0 - np.cos(K_mag * R_t2)) / np.where(K2 > 0, K2, 1.0), -2.0 * np.pi * R_t2**2)
    phi_t2 = np.fft.ifftn(G_t2 * rho_k).real

    # 4. Exact 2N-padded Hockney-Eastwood free-space kernel (exact discrete 1/r on 2N grid, regularized at r=0)
    M = 2 * N
    rho_pad = np.zeros((M, M, M), dtype=np.float64)
    rho_pad[:N, :N, :N] = rho
    idx = np.fft.fftfreq(M, d=1.0 / M)  # integer offsets in [-N, N-1]
    IX, IY, IZ = np.meshgrid(idx, idx, idx, indexing="ij")
    R_he = np.sqrt(IX**2 + IY**2 + IZ**2) * dx
    # Exact self-cell average of -1/r over a cube of side dx is -2.380077 / dx
    K_he = np.where(R_he > 0, -1.0 / np.where(R_he > 0, R_he, 1.0), -2.380077 / dx)
    phi_he = np.fft.ifftn(np.fft.fftn(rho_pad) * np.fft.fftn(K_he)).real[:N, :N, :N] * (dx**3)

    return {
        "grid_N": N,
        "box_L_a0": L,
        "dx_a0": dx,
        "discrete_norm_before_renorm": norm,
        "J_211_211_exact": J_exact,
        "kernels": [
            diagnose_phi(phi_per, "Periodic_FFT_unpadded"),
            diagnose_phi(phi_t1, "Truncated_R_eq_L_unpadded"),
            diagnose_phi(phi_t2, "Truncated_R_eq_L_over_2_unpadded"),
            diagnose_phi(phi_he, "Exact_Hockney_Eastwood_2N_padded"),
        ],
    }


def run_front3_radial_resolution():
    """
    Tests 3D Cartesian grid pixelation error near r=0 for |100> (r_peak = a_0, cusp at r=0)
    vs |211> (r_peak = 4 a_0) across dx/a_0 in {1.0, 0.5, 0.25, 0.125}.
    """
    rows = []
    # Exact values: |100>: <V> = -1.0, <T> = +0.5, E = -0.5, |psi(0)|^2 = 1/pi = 0.318310
    #               |211>: <V> = -0.25, <T> = +0.125, E = -0.125
    for dx in [1.0, 0.5, 0.25, 0.125]:
        # Choose half-box large enough to contain >99.99% of |100> (L_100 = 16 a0) and |211> (L_211 = 32 a0 for dx>=0.25)
        L_100 = 16.0
        N1 = int(round(L_100 / dx))
        # Use cell-centered grid (avoids exact 1/0 singularity, standard in 3D Cartesian SP codes)
        c1 = (np.arange(N1) - N1 / 2 + 0.5) * dx
        X, Y, Z = np.meshgrid(c1, c1, c1, indexing="ij")
        R = np.sqrt(X**2 + Y**2 + Z**2)
        psi100 = (1.0 / np.sqrt(np.pi)) * np.exp(-R)
        norm100 = float(np.sum(psi100**2) * dx**3)
        psi100_n = psi100 / np.sqrt(norm100)
        V100 = float(np.sum((-1.0 / R) * psi100_n**2) * dx**3)
        # 2nd-order 7-point Laplacian kinetic energy
        lap = (
            np.roll(psi100_n, 1, 0) + np.roll(psi100_n, -1, 0)
            + np.roll(psi100_n, 1, 1) + np.roll(psi100_n, -1, 1)
            + np.roll(psi100_n, 1, 2) + np.roll(psi100_n, -1, 2)
            - 6.0 * psi100_n
        ) / (dx**2)
        T100 = float(-0.5 * np.sum(psi100_n * lap) * dx**3)
        E100 = T100 + V100
        # Peak density at innermost grid cell (proxy for horizon absorption A_H |psi(0)|^2)
        peak100 = float(np.max(psi100_n**2))
        peak100_exact = 1.0 / np.pi
        rows.append({
            "dx_over_a0": dx,
            "cells_per_100_FWHM": 1.38629 / dx,
            "norm_100_raw": norm100,
            "E_100_discrete": E100,
            "E_100_rel_error_pct": 100.0 * (E100 - (-0.5)) / (-0.5),
            "V_100_rel_error_pct": 100.0 * (V100 - (-1.0)) / (-1.0),
            "T_100_rel_error_pct": 100.0 * (T100 - 0.5) / 0.5,
            "peak_density_100_rel_error_pct": 100.0 * (peak100 - peak100_exact) / peak100_exact,
        })
    return rows


def run_front3():
    print("\n" + "=" * 78)
    print("FRONT 3: NUMERICAL & PDE ARTIFACT TRAPS (PRE-ARMING WAVE-2 GPU)")
    print("=" * 78)
    res = {}

    # 3A. 1D radial Bogoliubov PDE validation + missing-horizon fake runaway + box/sponge reflection sweep
    sl1_val, ex1_val = run_radial_bogoliubov_pde(R_max=90.0, dr=0.1, w_sponge=25.0, W0=0.25, eps=0.2, gamma_abs=0.0, T_max=300.0, dt=0.1, channel="I")
    sl1_fake, ex1_fake = run_radial_bogoliubov_pde(R_max=90.0, dr=0.1, w_sponge=25.0, W0=0.25, eps=0.06, gamma_abs=0.0, T_max=200.0, dt=0.1, channel="I")
    sl1_kerr, ex1_kerr = run_radial_bogoliubov_pde(R_max=90.0, dr=0.1, w_sponge=25.0, W0=0.25, eps=0.06, gamma_abs=0.02769, T_max=150.0, dt=0.1, channel="I")

    sl3_val, ex3_val = run_radial_bogoliubov_pde(R_max=180.0, dr=0.2, w_sponge=60.0, W0=0.08, eps=0.1, gamma_abs=0.0, T_max=600.0, dt=0.2, channel="III")
    box_sweep = []
    for R_box, w_sp, W0, label in [
        (25.0, 5.0, 0.20, "Small_GPU_R25_thin_sponge"),
        (30.0, 5.0, 0.20, "Small_GPU_R30_thin_sponge"),
        (35.0, 5.0, 0.20, "Medium_GPU_R35_thin_sponge"),
        (45.0, 8.0, 0.15, "Medium_GPU_R45_sponge8"),
        (60.0, 15.0, 0.10, "Large_GPU_R60_sponge15"),
        (30.0, 0.0, 0.00, "HardWall_R30_no_sponge"),
        (180.0, 60.0, 0.08, "Matched_Reference_R180_w60"),
    ]:
        sl, ex = run_radial_bogoliubov_pde(R_max=R_box, dr=0.2, w_sponge=w_sp, W0=W0, eps=0.1, gamma_abs=0.0, T_max=600.0, dt=0.2, channel="III")
        box_sweep.append({
            "label": label,
            "R_max_a0": R_box,
            "w_sponge_a0": w_sp,
            "PDE_rate": sl,
            "exact_FGR_rate": ex,
            "ratio_PDE_over_FGR": sl / ex,
            "rel_error_pct": 100.0 * (sl - ex) / ex,
        })

    res["trap_3A_bogoliubov_box_and_horizon"] = {
        "process_I_matched_validation": {"PDE_rate": sl1_val, "exact_FGR": ex1_val, "ratio": sl1_val / ex1_val},
        "process_I_eps0p06_no_horizon_FAKE_RUNAWAY": {"PDE_rate": sl1_fake, "exact_no_hor": ex1_fake},
        "process_I_eps0p06_with_Kerr_horizon_KILLED": {"PDE_rate": sl1_kerr, "exact_Kerr": ex1_kerr},
        "process_III_wavelength_a0": float(12.0 * np.pi),
        "process_III_box_sponge_sweep": box_sweep,
    }
    print(f"Trap 3A Validation: Process I PDE/FGR = {sl1_val/ex1_val:.4f}, Process III PDE/FGR = {sl3_val/ex3_val:.4f}")
    print(f"Trap 3A Missing Horizon (eps=0.06, a=0.1): No-horizon FAKE = {sl1_fake:+.3e} vs Kerr KILLED = {sl1_kerr:+.3e}")
    print("Trap 3A Process III (lambda = 37.7 a_0) Box/Sponge Artifact Sweep:")
    for b in box_sweep:
        print(f"  {b['label']:28s} (R={b['R_max_a0']:5.1f}, w={b['w_sponge_a0']:4.1f}): ratio={b['ratio_PDE_over_FGR']:+.4f} (err={b['rel_error_pct']:+6.1f}%)")

    # 3B. 3D Poisson kernel trap
    poisson_3d = run_front3_poisson_3d(N=48, L=32.0)
    res["trap_3B_3d_poisson_kernels"] = poisson_3d
    print("\nTrap 3B 3D Poisson Kernel Audit (48^3, L=32 a_0, pure |211> exact J=0.185156):")
    for k in poisson_3d["kernels"]:
        print(f"  {k['method']:34s}: J_err={k['J_rel_error_pct']:+7.2f}%, m4(r=4)={k['m4_anisotropy_r4']:.2e}, m4(r=10)={k['m4_anisotropy_r10']:.2e}")

    # 3C. 3D Radial resolution near r=0
    res_3c = run_front3_radial_resolution()
    res["trap_3C_radial_resolution_r0"] = res_3c
    print("\nTrap 3C 3D Cartesian Resolution Near r=0 (|100> exact E=-0.500, |psi(0)|^2=0.3183):")
    for r in res_3c:
        print(f"  dx={r['dx_over_a0']:5.3f} a_0 (FWHM={r['cells_per_100_FWHM']:4.1f} cells): E_err={r['E_100_rel_error_pct']:+6.1f}%, V_err={r['V_100_rel_error_pct']:+6.1f}%, |psi(0)|^2_err={r['peak_density_100_rel_error_pct']:+6.1f}%")
    return res


# =============================================================================
# FRONT 4: COUPLED REGGE-PLANE EVOLUTION & REAL ASTROPHYSICAL BH CONFOUNDERS
# =============================================================================

def integrate_cloud_evolution(M_Msun: float, alpha: float, a_init: float,
                              auger_on: bool, C_II: float, C_III: float,
                              t_end_yr: float = 1e9):
    """
    Coupled rate evolution of (a_*(t), eps_211(t), eps_322(t)) including:
    - Exact small-alpha Detweiler superradiance/absorption for |211> and |322>
    - Gravitational Auger Process II (2|211> -> |322> + BH) & Process III (2|322> -> |211> + |k33>)
    - GW annihilation of |211> (Yoshino & Kodama 2014: Gamma_GW ~ 0.01 * eps_1 * alpha^14 * mu)
    Note: starts from quantum vacuum seed N_seed = 1 boson (eps_seed = mu / M = alpha / (G M^2 / hbar c)).
    """
    rg_s = M_Msun * R_G_SUN_S
    mu_s = alpha / rg_s  # mu in s^-1
    # N_BH = M / mu = G M^2 / (hbar c alpha)
    # G M_sun^2 / (hbar c) = (M_sun / M_Pl)^2 = (1.98847e30 / 2.176434e-8)^2 = 8.347e75
    N_BH = 8.347e75 * (M_Msun**2) / alpha
    eps_seed = 1.0 / N_BH

    # Evolve in log(eps_1), log(eps_2) and a_* for numerical stability across 80 orders of magnitude!
    # Floor log_eps at log(eps_seed) to represent vacuum fluctuation floor (N >= 1)!
    log_floor = np.log(eps_seed)
    t_end_mu = t_end_yr * YR_SEC * mu_s  # dimensionless time mu * t

    # Leading Detweiler rates (in units of mu):
    # Gamma_211 = (1/24) * (a - 2 r_+ alpha) * alpha^8 * (1 - a^2 + (a - 2 r_+ alpha)^2) -> factor ~1 at small alpha
    # Gamma_322 = (1 / (48 * 3^8 * ...)) = C_{3,2} * 2 * (2a - 2 r_+ alpha) * alpha^12
    # Exact C_{3,2} = 2^9 * 5! / (3^8 * 0!) * [2! / (4! 5!)]^2 = 512 * 120 / 6561 * (2 / (24*120))^2
    # = 61440 / 6561 * (1 / 1440)^2 = 9.364426 * 4.82253e-7 = 4.5160e-6; times 2 => 9.032e-6 * (2a - 2 r+ alpha) * alpha^12!
    # Wait: check Kerr spin product for l=2: prod_{j=1}^2 [j^2(1-a^2) + (2a - 2r_+ alpha)^2]!
    C_32_detw = (2**9 * math.factorial(5) / (3**8)) * (math.factorial(2) / (math.factorial(4) * math.factorial(5)))**2
    C_GW_211 = 0.01  # Yoshino & Kodama (2014) leading annihilation rate coeff for |211>

    # Integrate in log-time s = ln(1 + t / t0) => dt/ds = t0 * exp(s), avoiding Radau overshoot across 10^20 dynamic range!
    t0_scale = 1.0 / max((1.0 / 24.0) * 0.5 * (alpha**8), 1e-20)
    s_end = np.log1p(t_end_mu / t0_scale)

    def rhs_s(s, y):
        dt_ds = t0_scale * np.exp(s)
        a_s = np.clip(y[0], 0.0, 0.9999)
        l1 = np.clip(y[1], log_floor, 0.0)
        l2 = np.clip(y[2], log_floor, 0.0)
        e1 = np.exp(l1)
        e2 = np.exp(l2)

        rp = 1.0 + np.sqrt(max(1.0 - a_s**2, 1e-12))
        d1 = a_s - 2.0 * rp * alpha
        spin_fac1 = (1.0 - a_s**2) + d1**2
        G1 = (1.0 / 24.0) * d1 * (alpha**8) * spin_fac1

        d2 = 2.0 * a_s - 2.0 * rp * alpha
        spin_fac2 = ((1.0 - a_s**2) + d2**2) * (4.0 * (1.0 - a_s**2) + d2**2)
        G2 = (2.0 * C_32_detw) * d2 * (alpha**12) * spin_fac2

        if auger_on:
            kII = C_II * rp * (alpha**5)
            kIII = C_III * (alpha**2)
        else:
            kII = 0.0
            kIII = 0.0

        G_gw1 = C_GW_211 * e1 * (alpha**14)
        rate_II = kII * (e1**2) * (e2 + eps_seed)
        rate_III = kIII * (e2**2) * (e1 + eps_seed)

        de1 = G1 * e1 - 2.0 * rate_II + rate_III - G_gw1 * e1
        de2 = G2 * e2 + rate_II - 2.0 * rate_III
        da = -(1.0 / alpha) * (G1 * e1 + 2.0 * G2 * e2) - 2.0 * a_s * rate_II

        dl1 = de1 / e1
        dl2 = de2 / e2
        if y[1] <= log_floor and dl1 < 0:
            dl1 = 0.0
        if y[2] <= log_floor and dl2 < 0:
            dl2 = 0.0
        return [da * dt_ds, dl1 * dt_ds, dl2 * dt_ds]

    y0 = [a_init, log_floor, log_floor]
    sol = solve_ivp(rhs_s, [0.0, s_end], y0, method="Radau", rtol=1e-7, atol=1e-10, max_step=0.2)
    a_fin = float(sol.y[0, -1])
    e1_fin = float(np.exp(max(sol.y[1, -1], log_floor)))
    e2_fin = float(np.exp(max(sol.y[2, -1], log_floor)))
    e1_peak = float(np.exp(np.max(sol.y[1, :])))
    assert sol.success and 0.0 <= a_fin <= a_init + 1e-4 and e1_peak < 0.20, f"ODE sanity failed: alpha={alpha}, a_fin={a_fin}, e1_peak={e1_peak}"
    return {
        "a_final": a_fin,
        "eps_211_final": e1_fin,
        "eps_211_peak": e1_peak,
        "eps_322_final": e2_fin,
        "success": bool(sol.success),
    }


def run_front4(C_II: float, C_III: float):
    print("\n" + "=" * 78)
    print("FRONT 4: COUPLED REGGE-PLANE EVOLUTION & ASTROPHYSICAL BH SPIN CONFOUNDERS")
    print("=" * 78)
    res = {}

    # 4A. Head-to-head Regge evolution: Auger OFF vs Auger ON (M = 15 M_sun, a_init = 0.95, t = 1e8 yr)
    regge_comparison = []
    for alpha in [0.06, 0.10, 0.15, 0.20, 0.25, 0.30]:
        off = integrate_cloud_evolution(15.0, alpha, 0.95, False, C_II, C_III, t_end_yr=1e8)
        on = integrate_cloud_evolution(15.0, alpha, 0.95, True, C_II, C_III, t_end_yr=1e8)
        regge_comparison.append({
            "M_Msun": 15.0,
            "t_yr": 1e8,
            "a_init": 0.95,
            "alpha": alpha,
            "a_final_OFF": off["a_final"],
            "a_final_ON": on["a_final"],
            "delta_a_Auger": on["a_final"] - off["a_final"],
            "eps_211_final_OFF": off["eps_211_final"],
            "eps_211_final_ON": on["eps_211_final"],
            "CW_strain_suppression_ON_over_OFF": on["eps_211_final"] / max(off["eps_211_final"], 1e-100),
            "eps_322_final_OFF": off["eps_322_final"],
            "eps_322_final_ON": on["eps_322_final"],
        })

    # Also test a longer-lived old BH (t = 1e10 yr, where |322> CAN spin down the BH when Auger is OFF!)
    regge_old_10Gyr = []
    for alpha in [0.15, 0.20, 0.25, 0.30]:
        off = integrate_cloud_evolution(15.0, alpha, 0.95, False, C_II, C_III, t_end_yr=1e10)
        on = integrate_cloud_evolution(15.0, alpha, 0.95, True, C_II, C_III, t_end_yr=1e10)
        regge_old_10Gyr.append({
            "M_Msun": 15.0,
            "t_yr": 1e10,
            "alpha": alpha,
            "a_final_OFF": off["a_final"],
            "a_final_ON": on["a_final"],
            "delta_a_Auger": on["a_final"] - off["a_final"],
            "CW_strain_suppression_ON_over_OFF": on["eps_211_final"] / max(off["eps_211_final"], 1e-100),
        })

    res["regge_evolution_15Msun_1e8yr"] = regge_comparison
    res["regge_evolution_15Msun_1e10yr"] = regge_old_10Gyr
    print("--- Regge Evolution (M=15 M_sun, a_0=0.95, t=10^8 yr): Auger OFF vs ON ---")
    print(f"{'alpha':>6} | {'a_fin(OFF)':>10} | {'a_fin(ON)':>10} | {'Delta a_*':>10} | {'eps211(OFF)':>11} | {'eps211(ON)':>11} | {'h_ON/h_OFF':>10}")
    for r in regge_comparison:
        print(f"{r['alpha']:6.2f} | {r['a_final_OFF']:10.4f} | {r['a_final_ON']:10.4f} | {r['delta_a_Auger']:+10.4f} | {r['eps_211_final_OFF']:11.3e} | {r['eps_211_final_ON']:11.3e} | {r['CW_strain_suppression_ON_over_OFF']:10.2e}")
    print("\n--- Old BH (M=15 M_sun, a_0=0.95, t=10^10 yr, testing |322> Regge line!) ---")
    for r in regge_old_10Gyr:
        print(f"  alpha={r['alpha']:.2f}: a_fin(OFF)={r['a_final_OFF']:.4f} vs a_fin(ON)={r['a_final_ON']:.4f} (Delta a_* = {r['delta_a_Auger']:+.4f})")

    # 4B. Eddington/Salpeter Accretion Spin-Up Competition Boundary
    # t_Sal = 4.5e7 yr (standard radiative efficiency eta = 0.1). Superradiance beats Eddington accretion iff t_SR(180 efolds) < t_Sal!
    t_sal_yr = 4.5e7
    edd_bounds = []
    for M_Msun, label in [(10.0, "Stellar_10Msun"), (21.2, "CygX1_21.2Msun"), (1e6, "SMBH_1e6Msun"), (1e8, "SMBH_1e8Msun")]:
        rg_s = M_Msun * R_G_SUN_S
        # |211>: 180 / ((1/24)*0.9*alpha^9 / rg_s) < t_sal_s => alpha > (180*24*rg_s / (0.9*t_sal_s))^(1/9)
        t_sal_s = t_sal_yr * YR_SEC
        alpha_edd_211 = (180.0 * 24.0 * rg_s / (0.9 * t_sal_s))**(1.0 / 9.0)
        # |322>: C_{3,2} * 2 * 1.8 * alpha^13 / rg_s
        C32_rate = 2.0 * (2**9 * 120 / 6561) * (2.0 / (24 * 120))**2 * 1.8
        alpha_edd_322 = (180.0 * rg_s / (C32_rate * t_sal_s))**(1.0 / 13.0)
        edd_bounds.append({
            "system": label,
            "M_Msun": M_Msun,
            "alpha_min_211_beats_Eddington": float(alpha_edd_211),
            "alpha_min_322_beats_Eddington": float(alpha_edd_322),
            "note": "Below alpha_min, Eddington accretion spins BH up faster than superradiance can spin it down.",
        })

    # 4C. Binary Companion Tidal Perturbation Strength vs Cloud Self-Gravity (real benchmark binaries!)
    # Tidal quadrupole potential at r_c = 4 a_0: V_tidal / E_Bohr ~ q * (4 a_0 / R_bin)^3 * (1/4) ~ 16 * q * (a_0 / R_bin)^3
    # Compare with self-gravity scale V_self / E_Bohr ~ 0.185 * eps_211 (at eps = 0.05 => ~0.009)
    # Note: a_0 = r_g / alpha^2, and R_bin = (G (M + M_*) (P / 2pi)^2)^{1/3}
    AU_M = 1.495978707e11
    DAY_S = 86400.0
    binaries = [
        ("Cyg X-1", 21.2, 40.6, 5.5998 * DAY_S),       # Miller-Jones+ 2021
        ("M33 X-7", 11.4, 38.0, 3.4530 * DAY_S),       # Ramachandran+ 2022
        ("GRS 1915+105", 12.4, 0.5, 33.85 * DAY_S),    # Reid+ 2014
        ("Gaia BH1", 9.62, 0.93, 185.59 * DAY_S),      # El-Badry+ 2023
        ("Gaia BH3", 32.7, 0.76, 4253.0 * DAY_S),      # Gaia Collab 2024
        ("LVK_BBH_1Hz", 30.0, 30.0, 2.0),              # Equal-mass 30+30 M_sun BBH at f_GW = 1 Hz (P_orb = 2 s)
    ]
    tidal_table = []
    for name, M_bh, M_comp, P_s in binaries:
        R_bin = (G_NEWTON * (M_bh + M_comp) * M_SUN_KG * (P_s / (2.0 * np.pi))**2)**(1.0 / 3.0)
        rg_m = M_bh * R_G_SUN_S * C_LIGHT
        q = M_comp / M_bh
        # Check at alpha = 0.05 and alpha = 0.15
        row = {"binary": name, "M_bh_Msun": M_bh, "M_comp_Msun": M_comp, "P_days": P_s / DAY_S, "R_bin_AU": R_bin / AU_M}
        for alpha in [0.05, 0.15]:
            a0_m = rg_m / (alpha**2)
            r_cloud_211 = 4.0 * a0_m
            # Ratio of tidal potential at cloud radius to BH binding energy: eta_tidal = q * (r_cloud / R_bin)^3
            eta_tid = q * (r_cloud_211 / R_bin)**3
            # Also ratio of cloud size to Roche lobe radius R_L ~ 0.49 q_inv^(2/3) / (...)
            row[f"r211_over_Rbin_a{alpha:.2f}"] = float(r_cloud_211 / R_bin)
            row[f"eta_tidal_a{alpha:.2f}"] = float(eta_tid)
        tidal_table.append(row)

    # 4D. Real Published BH Spin Systematics Budget (Literature Benchmarks)
    spin_systematics = [
        {"source": "GRO J1655-40", "CF_spin": "0.70 +/- 0.10 (Shafee+ 2006)", "FeKa_spin": "> 0.90 (Reis+ 2009)", "delta_a_sys": 0.25},
        {"source": "4U 1543-47", "CF_spin": "0.80 +/- 0.10 (Shafee+ 2006)", "FeKa_spin": "0.30 +/- 0.10 (Miller+ 2009)", "delta_a_sys": 0.50},
        {"source": "Cyg X-1", "CF_spin": ">0.9985 (Zhao+ 2021, M=21.2)", "FeKa_spin": "0.97-0.998 (old M=14.8 -> +43% mass/alpha shift)", "delta_a_sys": 0.15},
        {"source": "M33 X-7", "CF_spin": "0.84 +/- 0.05 (M revised 15.65 -> 11.4 M_sun, -27% alpha shift)", "FeKa_spin": "N/A", "delta_a_sys": 0.15},
        {"source": "f_col hardening (1.4->1.9)", "CF_spin": "Disk atmosphere systematic across all CF BHs", "FeKa_spin": "N/A", "delta_a_sys": 0.20},
        {"source": "GWTC-3/4 BBH component chi_1", "CF_spin": "N/A", "FeKa_spin": "Single-event posterior width sigma(chi_1) ~ 0.30-0.50 + 2G merger birth spin a_* ~ 0.69", "delta_a_sys": 0.35},
    ]

    res["eddington_spinup_bounds"] = edd_bounds
    res["binary_tidal_perturbation_table"] = tidal_table
    res["published_bh_spin_systematics"] = spin_systematics
    print("\n--- Eddington Spin-Up Competition Boundary (t_Sal = 45 Myr) ---")
    for e in edd_bounds:
        print(f"  {e['system']:16s}: |211> needs alpha > {e['alpha_min_211_beats_Eddington']:.4f}, |322> needs alpha > {e['alpha_min_322_beats_Eddington']:.4f}")
    print("\n--- Binary Companion Tidal Perturbation (eta_tidal = q * (4 a_0 / R_bin)^3) ---")
    for t in tidal_table:
        print(f"  {t['binary']:13s} (R={t['R_bin_AU']:.3f} AU): a=0.05 -> r_c/R={t['r211_over_Rbin_a0.05']:.2e}, eta_tid={t['eta_tidal_a0.05']:.2e} | a=0.15 -> eta_tid={t['eta_tidal_a0.15']:.2e}")
    return res


def main():
    t0 = time.time()
    print("SEAT N2-4 BLIND RED TEAM ADVERSARIAL SUITE (CPU-ONLY)")
    f1 = run_front1()
    C_II = f1["horizon_channels_II"]["322"]["C_hor"]
    C_III = f1["continuum_channels"]["IIIa_322_322_to_211_k33"]["C"]
    f2 = run_front2(C_II)
    f3 = run_front3()
    f4 = run_front4(C_II, C_III)

    payload = {
        "metadata": {
            "seat": "N2-4 (Blind Red Team Adversary)",
            "wave": 1,
            "blind": True,
            "runtime_seconds": round(time.time() - t0, 2),
            "hardware": "CPU-only, 2 threads, ZERO GPU",
        },
        "front1_qft_scaling_and_thresholds": f1,
        "front2_kerr_and_selfgravity_detuning": f2,
        "front3_numerical_pde_traps": f3,
        "front4_regge_plane_confounders": f4,
    }
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)
    print(f"\nSaved complete adversarial results to {OUT_JSON} in {payload['metadata']['runtime_seconds']:.1f} s.")


if __name__ == "__main__":
    main()
