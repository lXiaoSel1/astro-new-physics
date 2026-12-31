#!/usr/bin/env python3
"""
Seat N2-5 Independent Numerical Verifier & High-Precision Benchmark Harness (Wave 1)
Topic N2: Black Hole Superradiance "Gravitational Atoms" & Nonlinear Gravitational Auger Effect

Strictly CPU-only (<= 2 threads, < 2 GB RAM, zero GPU), strictly blind to other seats.
Implements 4 independent verification modules:
  Module 1: High-Precision Exact Hydrogenic & Coulomb-Whittaker Continuum Overlap Engine
            (50-digit mpmath analytic 2F1 + 30-digit mpmath quadrature + float64 Gauss quadrature)
  Module 2: Exact Free-Space 2x-Padded Hockney-Eastwood 3D Poisson Kernel Audit
            (opposite-corner unit test + exact |211> self-potential + azimuthal m=4 aliasing floor)
  Module 3: Exact Kerr Klein-Gordon Leaver-Nollert Solver + Independent ODE Shooting
            vs Detweiler/Dolan Small-alpha Approximation & Nonlinear Conservation Audit
  Module 4: Frequentist & Bayesian Regge-Plane Exclusion & Coverage Audit
            (exact nested monotonicity, Chernoff chi-bar-squared coverage, T_det vs T_excl test)
"""

import os

# Enforce strict CPU thread limits and disable GPU before numerical imports
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import ctypes
import gc
import hashlib
import json
import math
import platform
import sys
import time
from pathlib import Path

import mpmath as mp
import numpy as np
import scipy
from scipy.fft import irfftn, rfftn
from scipy.integrate import solve_ivp
from scipy.interpolate import RectBivariateSpline
from scipy.optimize import brentq, root
from scipy.special import eval_genlaguerre, roots_laguerre, roots_legendre, sph_harm_y
from scipy.stats import chi2
import sympy as sp
from sympy.physics.wigner import wigner_3j

SEAT5_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N2-gravitational-auger\seat-5")


# ---------------------------------------------------------------------------
# System / Utility Helpers (Peak RSS, Strict RFC-8259 JSON, SHA-256)
# ---------------------------------------------------------------------------

class _PROCESS_MEMORY_COUNTERS(ctypes.Structure):
    _fields_ = [
        ("cb", ctypes.c_uint32),
        ("PageFaultCount", ctypes.c_uint32),
        ("PeakWorkingSetSize", ctypes.c_size_t),
        ("WorkingSetSize", ctypes.c_size_t),
        ("QuotaPeakPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPagedPoolUsage", ctypes.c_size_t),
        ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t),
        ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
        ("PagefileUsage", ctypes.c_size_t),
        ("PeakPagefileUsage", ctypes.c_size_t),
    ]


def get_peak_rss_mb() -> float:
    """Return peak working set (RSS) of current process in MiB on Windows."""
    if sys.platform == "win32":
        k32 = ctypes.windll.kernel32
        k32.GetCurrentProcess.restype = ctypes.c_void_p
        k32.K32GetProcessMemoryInfo.argtypes = [
            ctypes.c_void_p,
            ctypes.POINTER(_PROCESS_MEMORY_COUNTERS),
            ctypes.c_uint32,
        ]
        k32.K32GetProcessMemoryInfo.restype = ctypes.c_int
        pmc = _PROCESS_MEMORY_COUNTERS()
        pmc.cb = ctypes.sizeof(pmc)
        ok = k32.K32GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb)
        if ok:
            return float(pmc.PeakWorkingSetSize) / (1024.0 * 1024.0)
    return 0.0


def assert_finite_json(obj, path="root"):
    """Recursively verify zero NaN/Inf values for strict RFC-8259 compliance."""
    if isinstance(obj, dict):
        for k, v in obj.items():
            assert_finite_json(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            assert_finite_json(v, f"{path}[{i}]")
    elif isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# ===========================================================================
# MODULE 1: Exact Hydrogenic & Coulomb-Whittaker Continuum Overlap Engine
# ===========================================================================

_R_SYM = sp.Symbol("r", positive=True)
_U_SYM = sp.Symbol("u", positive=True)


def exact_R_nl_sympy(n: int, l: int):
    """Exact symbolic normalized hydrogenic radial wavefunction R_{nl}(r) in Bohr units (a0=1)."""
    norm = sp.sqrt((sp.Rational(2, n)) ** 3 * sp.factorial(n - l - 1) / (2 * n * sp.factorial(n + l)))
    rho = sp.Rational(2, n) * _R_SYM
    L_poly = sp.assoc_laguerre(n - l - 1, 2 * l + 1, rho)
    return sp.simplify(norm * sp.exp(-_R_SYM / n) * (rho ** l) * L_poly)


def R_nl_float64(n: int, l: int, r: np.ndarray) -> np.ndarray:
    """Float64 normalized hydrogenic radial wavefunction R_{nl}(r) in Bohr units (a0=1)."""
    norm = math.sqrt((2.0 / n) ** 3 * math.factorial(n - l - 1) / (2.0 * n * math.factorial(n + l)))
    rho = (2.0 / n) * r
    return norm * np.exp(-r / n) * (rho ** l) * eval_genlaguerre(n - l - 1, 2 * l + 1, rho)


def _decompose_poly_exp(expr):
    """Decompose a sympy sum of c * r^p * exp(-beta*r) into list of (coeff_sym, p_int, beta_sym)."""
    expr_exp = sp.expand(expr)
    terms = []
    for t in sp.Add.make_args(expr_exp):
        beta = sp.Integer(0)
        p = sp.Integer(0)
        coeff = sp.Integer(1)
        for fac in sp.Mul.make_args(t):
            if fac.func == sp.exp:
                beta += -sp.simplify(fac.args[0] / _R_SYM)
            elif fac == _R_SYM:
                p += 1
            elif fac.is_Pow and fac.base == _R_SYM:
                p += fac.exp
            else:
                coeff *= fac
        terms.append((sp.simplify(coeff), int(p), sp.simplify(beta)))
    return terms


def exact_Phi_L_sympy(n1: int, l1: int, n3: int, l3: int, L: int):
    """
    Exact closed-form multipole transition potential:
      Phi^L_{13}(r) = r^{-(L+1)} int_0^r u^{L+2} R1(u) R3(u) du + r^L int_r^oo u^{1-L} R1(u) R3(u) du
    """
    prod = sp.expand(exact_R_nl_sympy(n1, l1).subs(_R_SYM, _U_SYM) * exact_R_nl_sympy(n3, l3).subs(_R_SYM, _U_SYM))
    I_in = sp.integrate(_U_SYM ** (L + 2) * prod, (_U_SYM, 0, _R_SYM))
    I_out = sp.integrate(_U_SYM ** (1 - L) * prod, (_U_SYM, _R_SYM, sp.oo))
    return sp.expand(I_in / (_R_SYM ** (L + 1)) + (_R_SYM ** L) * I_out)


def slater_continuum_exact_2F1(n1, l1, n2, l2, n3, l3, l4, L, k_mp):
    """
    50-digit exact analytic evaluation of radial Slater integral R^L(n1 l1, n2 l2; n3 l3, k l4)
    in Convention A (R_{kl}(r) = sqrt(2/pi) F_l(-1/k, k*r) / r, <kl|k'l> = delta(k-k'))
    using the exact Laplace transform of the regular Coulomb function in terms of 2F1.
    """
    mp.mp.dps = 55
    Phi = exact_Phi_L_sympy(n1, l1, n3, l3, L)
    R2 = exact_R_nl_sympy(n2, l2)
    terms = _decompose_poly_exp(_R_SYM * Phi * R2)
    eta = -mp.mpf(1) / k_mp
    Cl = (mp.mpf(2) ** l4 * mp.exp(-mp.pi * eta / 2) * abs(mp.gamma(l4 + 1 + 1j * eta))
          / mp.factorial(2 * l4 + 1))
    total = mp.mpc(0)
    for coeff_s, p_int, beta_s in terms:
        c_mp = mp.mpf(str(sp.N(coeff_s, 60)))
        b_mp = mp.mpf(str(sp.N(beta_s, 60)))
        m_exp = p_int + l4 + 2
        z = (2j * k_mp) / (b_mp + 1j * k_mp)
        val = (Cl * (k_mp ** (l4 + 1)) * mp.gamma(m_exp) / ((b_mp + 1j * k_mp) ** m_exp)
               * mp.hyp2f1(l4 + 1 - 1j * eta, m_exp, 2 * l4 + 2, z))
        total += c_mp * val
    total *= mp.sqrt(2 / mp.pi)
    return mp.re(total), abs(mp.im(total))


def slater_continuum_mpquad(n1, l1, n2, l2, n3, l3, l4, L, k_mp):
    """
    Independent 30-digit direct numerical quadrature of R^L using mpmath.coulombf.
    """
    with mp.workdps(32):
        Phi = exact_Phi_L_sympy(n1, l1, n3, l3, L)
        R2 = exact_R_nl_sympy(n2, l2)
        terms = [(mp.mpf(str(sp.N(c, 40))), p, mp.mpf(str(sp.N(b, 40))))
                 for c, p, b in _decompose_poly_exp(_R_SYM * Phi * R2)]
        eta = -mp.mpf(1) / k_mp
        pref = mp.sqrt(2 / mp.pi)

        def integrand(rv):
            if rv == 0:
                return mp.mpf(0)
            s = mp.mpf(0)
            for c, p, b in terms:
                s += c * (rv ** p) * mp.exp(-b * rv)
            return pref * s * mp.coulombf(l4, eta, k_mp * rv)

        pts = [0, 1, 3, 7, 15, 30, 60, 120, mp.inf]
        return mp.quad(integrand, pts)


def slater_continuum_scipy_f64(n1, l1, n2, l2, n3, l3, l4, L, k_float):
    """
    Completely independent float64 2D composite Gauss-Legendre numerical quadrature:
    - Computes Phi^L_{13}(r2) numerically on every outer node r2 via composite Gauss-Legendre
      over [0, r2] and [r2, r_max] (NO symbolic Phi^L!).
    - Evaluates Coulomb function F_{l4}(-1/k, k*r2) numerically on outer nodes (using mpmath
      evaluated to float64 at each node, since scipy lacks a standalone attractive Coulomb F_l).
    """
    # Outer panels covering [0, 160] (since exp(-r/3) < 1e-23 at r=160)
    edges = np.array([0.0, 0.5, 1.5, 3.5, 7.0, 12.0, 20.0, 32.0, 50.0, 75.0, 110.0, 160.0])
    n_gl_out = 36
    x_gl, w_gl = roots_legendre(n_gl_out)
    r2_nodes = []
    r2_weights = []
    for a, b in zip(edges[:-1], edges[1:]):
        r2_nodes.append(0.5 * (b - a) * x_gl + 0.5 * (b + a))
        r2_weights.append(0.5 * (b - a) * w_gl)
    r2 = np.concatenate(r2_nodes)
    w2 = np.concatenate(r2_weights)

    # Inner numerical integration for Phi^L_{13}(r2) at every r2 using 24-pt GL on [0, r2] and [r2, 160]
    n_gl_in = 28
    xi, wi = roots_legendre(n_gl_in)
    Phi_num = np.empty_like(r2)
    r_max_in = 160.0
    # Split [r2, r_max_in] at intermediate breakpoints so exponential is accurately resolved
    for idx, rv in enumerate(r2):
        # Inner [0, rv]: split at min(rv, 6.0) if rv > 8
        in_edges = [0.0, 0.25 * rv, rv] if rv > 8.0 else [0.0, rv]
        I_in = 0.0
        for a, b in zip(in_edges[:-1], in_edges[1:]):
            u = 0.5 * (b - a) * xi + 0.5 * (b + a)
            wu = 0.5 * (b - a) * wi
            I_in += np.sum(wu * (u ** (L + 2)) * R_nl_float64(n1, l1, u) * R_nl_float64(n3, l3, u))
        # Outer [rv, r_max_in]
        out_edges = [rv] + [e for e in [2.0, 6.0, 14.0, 30.0, 65.0, r_max_in] if e > rv]
        I_out = 0.0
        for a, b in zip(out_edges[:-1], out_edges[1:]):
            u = 0.5 * (b - a) * xi + 0.5 * (b + a)
            wu = 0.5 * (b - a) * wi
            I_out += np.sum(wu * (u ** (1 - L)) * R_nl_float64(n1, l1, u) * R_nl_float64(n3, l3, u))
        Phi_num[idx] = I_in / (rv ** (L + 1)) + (rv ** L) * I_out

    with mp.workdps(20):
        eta_mp = -mp.mpf(1) / mp.mpf(k_float)
        k_mp = mp.mpf(k_float)
        F_vals = np.array([float(mp.coulombf(l4, eta_mp, k_mp * mp.mpf(float(rv)))) for rv in r2], dtype=np.float64)
    R2_vals = R_nl_float64(n2, l2, r2)
    integrand = math.sqrt(2.0 / math.pi) * r2 * Phi_num * R2_vals * F_vals
    return float(np.sum(w2 * integrand))


def exact_racah_cL_sympy(lp: int, mp_val: int, L: int, l: int, m: int):
    """
    Exact Racah c^L(l', m'; l, m) = sqrt(4pi/(2L+1)) * int dOmega Y_{l'}^{m'*} Y_L^{m'-m} Y_l^m
                                  = (-1)^{m'} sqrt((2l'+1)(2l+1)) * (l' L l; 0 0 0) * (l' L l; -m' m'-m m).
    """
    M = mp_val - m
    if abs(M) > L:
        return sp.Integer(0)
    w1 = wigner_3j(lp, L, l, 0, 0, 0)
    w2 = wigner_3j(lp, L, l, -mp_val, M, m)
    return sp.simplify(((-1) ** mp_val) * sp.sqrt((2 * lp + 1) * (2 * l + 1)) * w1 * w2)


def numerical_racah_cL_sph_harm_y(lp: int, mp_val: int, L: int, l: int, m: int) -> float:
    """
    Independent 2D Gauss-Legendre numerical verification of Racah c^L using scipy.special.sph_harm_y.
    """
    M = mp_val - m
    if abs(M) > L:
        return 0.0
    # Azimuthal integral is exact 2*pi when m_3 - M - m_1 = 0; verify full 2D integral over (theta, phi)
    x_th, w_th = roots_legendre(24)
    theta = np.arccos(x_th)
    n_phi = 32
    phi = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    dphi = 2.0 * np.pi / n_phi
    TH, PH = np.meshgrid(theta, phi, indexing="ij")
    W2D = np.outer(w_th, np.full(n_phi, dphi))
    Y1 = np.conj(sph_harm_y(lp, mp_val, TH, PH))
    Y2 = sph_harm_y(L, M, TH, PH)
    Y3 = sph_harm_y(l, m, TH, PH)
    val = np.sum(W2D * Y1 * Y2 * Y3) * math.sqrt(4.0 * math.pi / (2 * L + 1))
    assert abs(val.imag) < 1e-14, f"Unexpected imaginary part in c^L: {val.imag}"
    return float(val.real)


def exact_bound_slater_sympy(n1, l1, n2, l2, n3, l3, n4, l4, L):
    """Exact symbolic (rational) bound-bound Slater radial integral R^L(n1 l1, n2 l2; n3 l3, n4 l4)."""
    Phi = exact_Phi_L_sympy(n1, l1, n3, l3, L)
    R2 = exact_R_nl_sympy(n2, l2)
    R4 = exact_R_nl_sympy(n4, l4)
    return sp.simplify(sp.integrate(_R_SYM ** 2 * Phi * R2 * R4, (_R_SYM, 0, sp.oo)))


def bound_slater_scipy_f64(n1, l1, n2, l2, n3, l3, n4, l4, L) -> float:
    """Independent float64 composite Gauss-Legendre 2D check of bound-bound Slater integral R^L."""
    edges = np.array([0.0, 0.5, 1.5, 3.5, 7.0, 12.0, 20.0, 35.0, 60.0, 100.0, 160.0])
    x_gl, w_gl = roots_legendre(28)
    r2_nodes = [0.5 * (b - a) * x_gl + 0.5 * (b + a) for a, b in zip(edges[:-1], edges[1:])]
    r2_weights = [0.5 * (b - a) * w_gl for a, b in zip(edges[:-1], edges[1:])]
    r2 = np.concatenate(r2_nodes)
    w2 = np.concatenate(r2_weights)
    xi, wi = roots_legendre(24)
    Phi_num = np.empty_like(r2)
    for idx, rv in enumerate(r2):
        u_in = 0.5 * rv * xi + 0.5 * rv
        wu_in = 0.5 * rv * wi
        I_in = np.sum(wu_in * (u_in ** (L + 2)) * R_nl_float64(n1, l1, u_in) * R_nl_float64(n3, l3, u_in))
        out_edges = [rv] + [e for e in [2.0, 6.0, 15.0, 35.0, 80.0, 160.0] if e > rv]
        I_out = 0.0
        for a, b in zip(out_edges[:-1], out_edges[1:]):
            u = 0.5 * (b - a) * xi + 0.5 * (b + a)
            wu = 0.5 * (b - a) * wi
            I_out += np.sum(wu * (u ** (1 - L)) * R_nl_float64(n1, l1, u) * R_nl_float64(n3, l3, u))
        Phi_num[idx] = I_in / (rv ** (L + 1)) + (rv ** L) * I_out
    return float(np.sum(w2 * (r2 ** 2) * Phi_num * R_nl_float64(n2, l2, r2) * R_nl_float64(n4, l4, r2)))


def run_module1_hydrogenic_slater() -> dict:
    t0 = time.perf_counter()
    states = [(1, 0, 0), (2, 0, 0), (2, 1, 1), (3, 1, 1), (3, 2, 2)]

    # 1. Bound-bound orthonormality <n l | n' l> = delta_{n n'}
    x_lag, w_lag = roots_laguerre(64)
    ortho_bound_max_err_f64 = 0.0
    ortho_bound_max_err_mp = 0.0
    ortho_bound_checks = []
    mp.mp.dps = 50
    for i, (n1, l1, _) in enumerate(states):
        for j, (n2, l2, _) in enumerate(states):
            if l1 != l2:
                continue
            target = 1.0 if n1 == n2 else 0.0
            # Exact substitution: r = x / beta with beta = 1/n1 + 1/n2 -> int_0^oo f(r) dr = int_0^oo e^{-x} [e^x f(x/beta)/beta] dx
            beta = 1.0 / n1 + 1.0 / n2
            r_nodes = x_lag / beta
            vals = (r_nodes ** 2) * R_nl_float64(n1, l1, r_nodes) * R_nl_float64(n2, l2, r_nodes) * np.exp(x_lag) / beta
            ov_f64 = float(np.sum(w_lag * vals))
            err_f64 = abs(ov_f64 - target)
            ortho_bound_max_err_f64 = max(ortho_bound_max_err_f64, err_f64)
            # Symbolic / mpmath check
            ov_sym = sp.simplify(sp.integrate(_R_SYM ** 2 * exact_R_nl_sympy(n1, l1) * exact_R_nl_sympy(n2, l2), (_R_SYM, 0, sp.oo)))
            err_mp = float(abs(mp.mpf(str(sp.N(ov_sym, 55))) - mp.mpf(target)))
            ortho_bound_max_err_mp = max(ortho_bound_max_err_mp, err_mp)
            ortho_bound_checks.append({
                "pair": f"<{n1}{l1}|{n2}{l2}>",
                "target": target,
                "scipy_f64": ov_f64,
                "abs_err_f64": err_f64,
                "abs_err_mp50": err_mp,
            })

    # 2. Continuum-bound orthogonality <n l | k l> = 0 across all 4 physical Auger momenta
    mp.mp.dps = 55
    k_values_mp = {
        "k_211_211_100": mp.sqrt(mp.mpf(1) / 2),
        "k_322_322_211": mp.mpf(1) / 6,
        "k_322_322_100": mp.sqrt(7) / 3,
        "k_211_322_100": mp.sqrt(23) / 6,
    }
    edges_bc = np.array([0.0, 0.5, 1.5, 3.5, 7.0, 12.0, 20.0, 35.0, 60.0, 100.0, 160.0])
    x_gl_bc, w_gl_bc = roots_legendre(36)
    r_bc = np.concatenate([0.5 * (b - a) * x_gl_bc + 0.5 * (b + a) for a, b in zip(edges_bc[:-1], edges_bc[1:])])
    w_bc = np.concatenate([0.5 * (b - a) * w_gl_bc for a, b in zip(edges_bc[:-1], edges_bc[1:])])

    ortho_cont_max_err_2F1 = 0.0
    ortho_cont_max_err_f64 = 0.0
    ortho_cont_checks = []
    for k_label, k_mp in k_values_mp.items():
        mp.mp.dps = 55
        k_fl = float(k_mp)
        eta_mp = -mp.mpf(1) / k_mp
        for (n, l, _) in states:
            # Analytic 2F1 overlap int_0^oo sqrt(2/pi) r R_{nl}(r) F_l(-1/k, k*r) dr
            mp.mp.dps = 55
            terms = _decompose_poly_exp(_R_SYM * exact_R_nl_sympy(n, l))
            Cl = (mp.mpf(2) ** l * mp.exp(-mp.pi * eta_mp / 2) * abs(mp.gamma(l + 1 + 1j * eta_mp))
                  / mp.factorial(2 * l + 1))
            tot = mp.mpc(0)
            for c_s, p_i, b_s in terms:
                c_m = mp.mpf(str(sp.N(c_s, 60)))
                b_m = mp.mpf(str(sp.N(b_s, 60)))
                m_exp = p_i + l + 2
                z = (2j * k_mp) / (b_m + 1j * k_mp)
                tot += c_m * Cl * (k_mp ** (l + 1)) * mp.gamma(m_exp) / ((b_m + 1j * k_mp) ** m_exp) * mp.hyp2f1(l + 1 - 1j * eta_mp, m_exp, 2 * l + 2, z)
            tot *= mp.sqrt(2 / mp.pi)
            err_2F1 = float(abs(tot))
            ortho_cont_max_err_2F1 = max(ortho_cont_max_err_2F1, err_2F1)

            # Float64 composite Gauss-Legendre check (isolated workdps so mp.mp.dps stays 55!)
            with mp.workdps(20):
                F_vals = np.array([float(mp.coulombf(l, eta_mp, k_mp * mp.mpf(float(rv)))) for rv in r_bc], dtype=np.float64)
            ov_f64 = float(np.sum(w_bc * math.sqrt(2.0 / math.pi) * r_bc * R_nl_float64(n, l, r_bc) * F_vals))
            err_f64 = abs(ov_f64)
            ortho_cont_max_err_f64 = max(ortho_cont_max_err_f64, err_f64)
            ortho_cont_checks.append({
                "state": f"|{n}{l}m>",
                "k_label": k_label,
                "k": k_fl,
                "abs_err_2F1_mp55": err_2F1,
                "abs_err_f64_gl": err_f64,
            })

    # 3. Flagship + Bonus Gravitational Auger Channels: Exact Slater R^L, Wigner-3j A^L, Matrix Elements, Rates
    mp.mp.dps = 55
    # Each channel spec: (name, flagship, identical_init, init1, init2, final_bound, final_cont_l, final_cont_m, terms_list)
    # where each term is (label, (n1,l1,m1), (n2,l2,m2), (n3,l3,m3), (l4,m4), L)
    channels_spec = [
        {
            "name": "2|211> -> |100> + |k22>",
            "flagship": True,
            "identical_initial": True,
            "k_expr": "1/sqrt(2)",
            "k_mp": mp.sqrt(mp.mpf(1) / 2),
            "terms": [
                ("direct_L1", (2, 1, 1), (2, 1, 1), (1, 0, 0), (2, 2), 1),
            ],
        },
        {
            "name": "2|322> -> |211> + |k33>",
            "flagship": True,
            "identical_initial": True,
            "k_expr": "1/6",
            "k_mp": mp.mpf(1) / 6,
            "terms": [
                ("direct_L1", (3, 2, 2), (3, 2, 2), (2, 1, 1), (3, 3), 1),
                ("direct_L3", (3, 2, 2), (3, 2, 2), (2, 1, 1), (3, 3), 3),
            ],
        },
        {
            "name": "2|322> -> |100> + |k44>",
            "flagship": True,
            "identical_initial": True,
            "k_expr": "sqrt(7)/3",
            "k_mp": mp.sqrt(7) / 3,
            "terms": [
                ("direct_L2", (3, 2, 2), (3, 2, 2), (1, 0, 0), (4, 4), 2),
            ],
        },
        {
            "name": "|211> + |322> -> |100> + |k33>",
            "flagship": True,
            "identical_initial": False,
            "k_expr": "sqrt(23)/6",
            "k_mp": mp.sqrt(23) / 6,
            "terms": [
                ("direct_L1", (2, 1, 1), (3, 2, 2), (1, 0, 0), (3, 3), 1),
                ("exchange_L2", (3, 2, 2), (2, 1, 1), (1, 0, 0), (3, 3), 2),
            ],
        },
        {
            "name": "2|322> -> |211> + |k53> [bonus]",
            "flagship": False,
            "identical_initial": True,
            "k_expr": "1/6",
            "k_mp": mp.mpf(1) / 6,
            "terms": [
                ("direct_L3", (3, 2, 2), (3, 2, 2), (2, 1, 1), (5, 3), 3),
            ],
        },
        {
            "name": "2|322> -> |200> + |k44> [bonus]",
            "flagship": False,
            "identical_initial": True,
            "k_expr": "1/6",
            "k_mp": mp.mpf(1) / 6,
            "terms": [
                ("direct_L2", (3, 2, 2), (3, 2, 2), (2, 0, 0), (4, 4), 2),
            ],
        },
    ]

    auger_channels = []
    max_diff_2F1_vs_mpquad = 0.0
    max_diff_2F1_vs_scipy = 0.0
    max_angular_err = 0.0

    for ch in channels_spec:
        mp.mp.dps = 55
        k_mp = ch["k_mp"]
        eta_mp = -mp.mpf(1) / k_mp
        I_total_mp = mp.mpf(0)
        term_results = []
        for (tlabel, s1, s2, s3, s4, L) in ch["terms"]:
            n1, l1, m1 = s1
            n2, l2, m2 = s2
            n3, l3, m3 = s3
            l4, m4 = s4
            assert m1 + m2 == m3 + m4, "Azimuthal m conservation violated"
            assert (l1 + l2 - l3 - l4) % 2 == 0, "Parity conservation violated"

            # Radial Slater integral by 3 independent methods
            RL_2F1, im_res = slater_continuum_exact_2F1(n1, l1, n2, l2, n3, l3, l4, L, k_mp)
            RL_mpquad = slater_continuum_mpquad(n1, l1, n2, l2, n3, l3, l4, L, k_mp)
            RL_f64 = slater_continuum_scipy_f64(n1, l1, n2, l2, n3, l3, l4, L, float(k_mp))

            mp.mp.dps = 55
            diff_quad = float(abs(RL_2F1 - RL_mpquad))
            diff_f64 = float(abs(RL_2F1 - mp.mpf(RL_f64)))
            max_diff_2F1_vs_mpquad = max(max_diff_2F1_vs_mpquad, diff_quad)
            max_diff_2F1_vs_scipy = max(max_diff_2F1_vs_scipy, diff_f64)

            # Angular factor A^L = c^L(l1, m1; l3, m3) * c^L(l4, m4; l2, m2)
            c1_sym = exact_racah_cL_sympy(l1, m1, L, l3, m3)
            c2_sym = exact_racah_cL_sympy(l4, m4, L, l2, m2)
            AL_sym = sp.simplify(c1_sym * c2_sym)
            AL_mp = mp.mpf(str(sp.N(AL_sym, 55)))
            # Independent numerical 2D sph_harm_y verification
            c1_num = numerical_racah_cL_sph_harm_y(l1, m1, L, l3, m3)
            c2_num = numerical_racah_cL_sph_harm_y(l4, m4, L, l2, m2)
            AL_num = c1_num * c2_num
            ang_err = abs(float(AL_mp) - AL_num)
            max_angular_err = max(max_angular_err, ang_err)

            contrib_mp = AL_mp * RL_2F1
            I_total_mp += contrib_mp

            term_results.append({
                "term": tlabel,
                "L": L,
                "R_L_exact_25dig": mp.nstr(RL_2F1, 25),
                "R_L_exact_f64": float(RL_2F1),
                "R_L_imag_residual": float(im_res),
                "R_L_mpquad_25dig": mp.nstr(RL_mpquad, 25),
                "abs_diff_2F1_vs_mpquad": diff_quad,
                "R_L_scipy_f64": RL_f64,
                "abs_diff_2F1_vs_scipy_f64": diff_f64,
                "cL_vertex1_exact": str(c1_sym),
                "cL_vertex2_exact": str(c2_sym),
                "A_L_exact_sym": str(AL_sym),
                "A_L_exact_25dig": mp.nstr(AL_mp, 25),
                "A_L_num_sph_harm_y": AL_num,
                "A_L_abs_err": ang_err,
                "term_contribution_I_25dig": mp.nstr(contrib_mp, 25),
            })

        # Full matrix element in Convention A (<k|k'>=delta(k-k')) and Convention B (<E|E'>=delta(E-E'))
        I_E_mp = I_total_mp / mp.sqrt(k_mp)
        # Dimensionless stimulated Auger rate coefficient A_coeff = (2*pi / k) * |I_total|^2 = 2*pi * |I_E|^2
        # For identical initial states 2|a> -> |b> + |k>: dN_b/dt = A_coeff * (M_a/M)^2 * (alpha^2 * mu) * N_b
        # For distinct initial states |a>+|b> -> |c> + |k>: dN_c/dt = A_coeff * (M_a/M)*(M_b/M) * (alpha^2 * mu) * N_c
        A_rate_mp = (2 * mp.pi / k_mp) * (I_total_mp ** 2)

        auger_channels.append({
            "channel": ch["name"],
            "flagship": ch["flagship"],
            "identical_initial": ch["identical_initial"],
            "k_exact_expr": ch["k_expr"],
            "k_25dig": mp.nstr(k_mp, 25),
            "k_f64": float(k_mp),
            "eta_sommerfeld_25dig": mp.nstr(eta_mp, 25),
            "terms": term_results,
            "I_total_k_norm_25dig": mp.nstr(I_total_mp, 25),
            "I_total_k_norm_f64": float(I_total_mp),
            "I_total_E_norm_25dig": mp.nstr(I_E_mp, 25),
            "I_total_E_norm_f64": float(I_E_mp),
            "A_rate_coeff_25dig": mp.nstr(A_rate_mp, 25),
            "A_rate_coeff_f64": float(A_rate_mp),
        })

    # 4. Exact Self-Gravity Energy Shifts (Hartree & Exchange Integrals to 12+ digits & exact rationals!)
    # Convention: single-particle energy shift Delta E_a^{self} = -(M_c/M)*(alpha^2 * mu) * C_{a,a}
    #             total self-gravity energy of pure state |a> = -(1/2) * N_a * (M_a/M)*(alpha^2 * mu) * C_{a,a}
    #             cross-level shift of |b> in presence of |a>: Delta E_{b <- a} = -(M_a/M)*(alpha^2 * mu) * (C^H + C^X)
    mp.mp.dps = 55
    self_gravity = {}
    max_self_f64_err = 0.0

    # |100> self-gravity: L=0 only
    R0_100 = exact_bound_slater_sympy(1, 0, 1, 0, 1, 0, 1, 0, 0)
    R0_100_f64 = bound_slater_scipy_f64(1, 0, 1, 0, 1, 0, 1, 0, 0)
    err_100 = abs(float(sp.N(R0_100, 30)) - R0_100_f64)
    max_self_f64_err = max(max_self_f64_err, err_100)
    self_gravity["C_100_self"] = {
        "exact_rational": str(R0_100),
        "value_25dig": mp.nstr(mp.mpf(str(sp.N(R0_100, 55))), 25),
        "value_f64": float(sp.N(R0_100, 30)),
        "scipy_f64": R0_100_f64,
        "abs_err_f64": err_100,
    }

    # |211> self-gravity: L=0 and L=2
    R0_211 = exact_bound_slater_sympy(2, 1, 2, 1, 2, 1, 2, 1, 0)
    R2_211 = exact_bound_slater_sympy(2, 1, 2, 1, 2, 1, 2, 1, 2)
    c2_211 = exact_racah_cL_sympy(1, 1, 2, 1, 1)
    C_211_sym = sp.simplify(R0_211 + (c2_211 ** 2) * R2_211)
    R0_211_f64 = bound_slater_scipy_f64(2, 1, 2, 1, 2, 1, 2, 1, 0)
    R2_211_f64 = bound_slater_scipy_f64(2, 1, 2, 1, 2, 1, 2, 1, 2)
    C_211_f64 = R0_211_f64 + float(c2_211 ** 2) * R2_211_f64
    err_211 = abs(float(sp.N(C_211_sym, 30)) - C_211_f64)
    max_self_f64_err = max(max_self_f64_err, err_211)
    self_gravity["C_211_self"] = {
        "R0_rational": str(R0_211),
        "R2_rational": str(R2_211),
        "c2_squared": str(sp.simplify(c2_211 ** 2)),
        "exact_rational": str(C_211_sym),
        "value_25dig": mp.nstr(mp.mpf(str(sp.N(C_211_sym, 55))), 25),
        "value_f64": float(sp.N(C_211_sym, 30)),
        "scipy_f64": C_211_f64,
        "abs_err_f64": err_211,
    }

    # |322> self-gravity: L=0, 2, 4
    R0_322 = exact_bound_slater_sympy(3, 2, 3, 2, 3, 2, 3, 2, 0)
    R2_322 = exact_bound_slater_sympy(3, 2, 3, 2, 3, 2, 3, 2, 2)
    R4_322 = exact_bound_slater_sympy(3, 2, 3, 2, 3, 2, 3, 2, 4)
    c2_322 = exact_racah_cL_sympy(2, 2, 2, 2, 2)
    c4_322 = exact_racah_cL_sympy(2, 2, 4, 2, 2)
    C_322_sym = sp.simplify(R0_322 + (c2_322 ** 2) * R2_322 + (c4_322 ** 2) * R4_322)
    C_322_f64 = (bound_slater_scipy_f64(3, 2, 3, 2, 3, 2, 3, 2, 0)
                 + float(c2_322 ** 2) * bound_slater_scipy_f64(3, 2, 3, 2, 3, 2, 3, 2, 2)
                 + float(c4_322 ** 2) * bound_slater_scipy_f64(3, 2, 3, 2, 3, 2, 3, 2, 4))
    err_322 = abs(float(sp.N(C_322_sym, 30)) - C_322_f64)
    max_self_f64_err = max(max_self_f64_err, err_322)
    self_gravity["C_322_self"] = {
        "R0_rational": str(R0_322),
        "R2_rational": str(R2_322),
        "R4_rational": str(R4_322),
        "c2_squared": str(sp.simplify(c2_322 ** 2)),
        "c4_squared": str(sp.simplify(c4_322 ** 2)),
        "exact_rational": str(C_322_sym),
        "value_25dig": mp.nstr(mp.mpf(str(sp.N(C_322_sym, 55))), 25),
        "value_f64": float(sp.N(C_322_sym, 30)),
        "scipy_f64": C_322_f64,
        "abs_err_f64": err_322,
    }

    # Cross-level |100> <- |211>: Hartree (L=0) and Exchange (L=1)
    H_100_211 = exact_bound_slater_sympy(2, 1, 1, 0, 2, 1, 1, 0, 0)
    R1_exch_100_211 = exact_bound_slater_sympy(2, 1, 1, 0, 1, 0, 2, 1, 1)
    c1_211_100 = exact_racah_cL_sympy(1, 1, 1, 0, 0)
    X_100_211 = sp.simplify((c1_211_100 ** 2) * R1_exch_100_211)
    HX_100_211 = sp.simplify(H_100_211 + X_100_211)
    H_100_211_f64 = bound_slater_scipy_f64(2, 1, 1, 0, 2, 1, 1, 0, 0)
    X_100_211_f64 = float(c1_211_100 ** 2) * bound_slater_scipy_f64(2, 1, 1, 0, 1, 0, 2, 1, 1)
    err_H = abs(float(sp.N(H_100_211, 30)) - H_100_211_f64)
    err_X = abs(float(sp.N(X_100_211, 30)) - X_100_211_f64)
    max_self_f64_err = max(max_self_f64_err, err_H, err_X)
    self_gravity["C_100_from_211_Hartree"] = {
        "exact_rational": str(H_100_211),
        "value_25dig": mp.nstr(mp.mpf(str(sp.N(H_100_211, 55))), 25),
        "value_f64": float(sp.N(H_100_211, 30)),
        "scipy_f64": H_100_211_f64,
        "abs_err_f64": err_H,
    }
    self_gravity["C_100_from_211_Exchange"] = {
        "R1_rational": str(R1_exch_100_211),
        "c1_squared": str(sp.simplify(c1_211_100 ** 2)),
        "exact_rational": str(X_100_211),
        "value_25dig": mp.nstr(mp.mpf(str(sp.N(X_100_211, 55))), 25),
        "value_f64": float(sp.N(X_100_211, 30)),
        "scipy_f64": X_100_211_f64,
        "abs_err_f64": err_X,
    }
    self_gravity["C_100_from_211_Hartree_plus_Exchange"] = {
        "exact_rational": str(HX_100_211),
        "value_25dig": mp.nstr(mp.mpf(str(sp.N(HX_100_211, 55))), 25),
        "value_f64": float(sp.N(HX_100_211, 30)),
    }

    # Cross-level |211> <- |322>: Hartree (L=0, 2) and Exchange (L=1, 3)
    H0_211_322 = exact_bound_slater_sympy(3, 2, 2, 1, 3, 2, 2, 1, 0)
    H2_211_322 = exact_bound_slater_sympy(3, 2, 2, 1, 3, 2, 2, 1, 2)
    H_211_322 = sp.simplify(H0_211_322 + exact_racah_cL_sympy(2, 2, 2, 2, 2) * exact_racah_cL_sympy(1, 1, 2, 1, 1) * H2_211_322)
    X1_211_322 = exact_bound_slater_sympy(3, 2, 2, 1, 2, 1, 3, 2, 1)
    X3_211_322 = exact_bound_slater_sympy(3, 2, 2, 1, 2, 1, 3, 2, 3)
    c1_322_211 = exact_racah_cL_sympy(2, 2, 1, 1, 1)
    c3_322_211 = exact_racah_cL_sympy(2, 2, 3, 1, 1)
    X_211_322 = sp.simplify((c1_322_211 ** 2) * X1_211_322 + (c3_322_211 ** 2) * X3_211_322)
    HX_211_322 = sp.simplify(H_211_322 + X_211_322)
    self_gravity["C_211_from_322_Hartree"] = {
        "exact_rational": str(H_211_322),
        "value_25dig": mp.nstr(mp.mpf(str(sp.N(H_211_322, 55))), 25),
        "value_f64": float(sp.N(H_211_322, 30)),
    }
    self_gravity["C_211_from_322_Exchange"] = {
        "exact_rational": str(X_211_322),
        "value_25dig": mp.nstr(mp.mpf(str(sp.N(X_211_322, 55))), 25),
        "value_f64": float(sp.N(X_211_322, 30)),
    }
    self_gravity["C_211_from_322_Hartree_plus_Exchange"] = {
        "exact_rational": str(HX_211_322),
        "value_25dig": mp.nstr(mp.mpf(str(sp.N(HX_211_322, 55))), 25),
        "value_f64": float(sp.N(HX_211_322, 30)),
    }

    # Net resonance frequency shift of continuum ejection energy for 2|211> -> |100> + |k22>
    # E_k_eff = (2*E_211 - E_100) + (M_211/M)*(alpha^2 mu)*(-2*C_211_self + C_100_from_211_HX)
    detune_211_100_HX = sp.simplify(-2 * C_211_sym + HX_100_211)
    detune_211_100_H = sp.simplify(-2 * C_211_sym + H_100_211)
    self_gravity["auger_211_100_ejection_energy_shift_coeff"] = {
        "with_H_plus_X_rational": str(detune_211_100_HX),
        "with_H_plus_X_f64": float(sp.N(detune_211_100_HX, 30)),
        "with_Hartree_only_rational": str(detune_211_100_H),
        "with_Hartree_only_f64": float(sp.N(detune_211_100_H, 30)),
        "note": "d(E_k_eff)/(alpha^2 mu) = coeff * (M_211/M); negative means self-gravity redshifts ejected k",
    }

    elapsed = time.perf_counter() - t0
    passed = (
        ortho_bound_max_err_f64 < 1e-14
        and ortho_bound_max_err_mp < 1e-45
        and ortho_cont_max_err_2F1 < 1e-40
        and ortho_cont_max_err_f64 < 1e-12
        and max_diff_2F1_vs_mpquad < 1e-28
        and max_diff_2F1_vs_scipy < 1e-12
        and max_angular_err < 1e-14
        and max_self_f64_err < 1e-14
    )
    return {
        "passed": passed,
        "runtime_sec": round(elapsed, 3),
        "conventions": {
            "units": "Bohr units a0 = 1/(alpha*mu) = r_g/alpha^2 = 1; energy unit = alpha^2 * mu",
            "bound_norm": "int_0^oo |R_{nl}(r)|^2 r^2 dr = 1",
            "continuum_norm_A": "R_{kl}^{(k)}(r) = sqrt(2/pi) * F_l(-1/k, k*r) / r  =>  <kl|k'l> = delta(k - k')",
            "continuum_norm_B": "R_{kl}^{(E)}(r) = R_{kl}^{(k)}(r) / sqrt(k)  =>  <El|E'l> = delta(E - E')",
            "stimulated_rate_formula": "gamma_Auger_stim = A_rate_coeff * (M_1/M) * (M_2/M) * (alpha^2 * mu), A_rate_coeff = (2*pi/k)*|I_total|^2",
            "self_gravity_shift_formula": "Delta_E_a_self = -(M_c/M) * (alpha^2 * mu) * C_{a,a}",
        },
        "orthonormality_summary": {
            "bound_bound_max_err_f64": ortho_bound_max_err_f64,
            "bound_bound_max_err_mp50": ortho_bound_max_err_mp,
            "continuum_bound_max_err_2F1_mp55": ortho_cont_max_err_2F1,
            "continuum_bound_max_err_f64_gl": ortho_cont_max_err_f64,
            "n_bound_pairs_checked": len(ortho_bound_checks),
            "n_continuum_bound_pairs_checked": len(ortho_cont_checks),
        },
        "slater_cross_check_summary": {
            "max_abs_diff_2F1_vs_mpquad": max_diff_2F1_vs_mpquad,
            "max_abs_diff_2F1_vs_scipy_f64": max_diff_2F1_vs_scipy,
            "max_angular_wigner3j_vs_sph_harm_y_err": max_angular_err,
            "max_self_gravity_sym_vs_scipy_f64_err": max_self_f64_err,
        },
        "auger_channels": auger_channels,
        "self_gravity_shifts": self_gravity,
    }


# ===========================================================================
# MODULE 2: Exact Free-Space 2x-Padded Hockney-Eastwood 3D Poisson Kernel Audit
# ===========================================================================

def _antideriv_1_over_r(x, y, z):
    """Exact 3D antiderivative F(x,y,z) of 1/sqrt(x^2+y^2+z^2) (Newell 1993 / Waldvogel)."""
    r = np.sqrt(x * x + y * y + z * z)
    out = np.zeros_like(r, dtype=np.float64)
    for (u, v, w) in ((x, y, z), (y, z, x), (z, x, y)):
        mask = (u != 0.0) & (v != 0.0)
        uv = np.where(mask, u * v, 0.0)
        m_pos = mask & (w >= 0.0)
        m_neg = mask & (w < 0.0)
        val_pos = np.where(m_pos, np.log(np.where(m_pos, w + r, 1.0)), 0.0)
        val_neg = np.where(m_neg, np.log(np.where(m_neg, (u * u + v * v) / np.where(m_neg, r - w, 1.0), 1.0)), 0.0)
        out += uv * np.where(w >= 0.0, val_pos, val_neg)
    for (u, v, w) in ((x, y, z), (y, z, x), (z, x, y)):
        mask = (u != 0.0) & (v != 0.0) & (w != 0.0)
        arg = np.where(mask, (v * w) / np.where(mask, u * r, 1.0), 0.0)
        out -= 0.5 * u * u * np.arctan(arg)
    return out


def _cell_integral_1_over_r_block(ix, iy, iz):
    """Exact integral of 1/r over unit cells centered at integer offsets (ix, iy, iz)."""
    val = np.zeros_like(ix, dtype=np.float64)
    for sx in (-1, 1):
        for sy in (-1, 1):
            for sz in (-1, 1):
                val += (sx * sy * sz) * _antideriv_1_over_r(ix + 0.5 * sx, iy + 0.5 * sy, iz + 0.5 * sz)
    return val


def hockney_eastwood_poisson_3d(rho: np.ndarray, h: float, kernel_mode: str = "cell_avg") -> np.ndarray:
    """
    Solve nabla^2 Phi = 4*pi*rho  (i.e. Phi(r) = -int rho(r')/|r - r'| d^3r')
    on an N^3 uniform grid with spacing h using EXACT 2x-padded Hockney-Eastwood convolution.
    kernel_mode:
      - 'cell_avg': Exact near-field cell-averaged -1/r for |i|,|j|,|k| <= 4, exact -1/r elsewhere.
                    NO spherical truncation cutoff! Covers full space diagonal sqrt(3)*L.
      - 'pointwise': Pointwise -1/r with exact self-cell average -C_cube/h at origin. NO spherical cutoff!
      - 'buggy_Rtrunc_L': Negative control implementing the erroneous spherically truncated R_trunc = L
                          Fourier kernel G_hat(k) = -4*pi*(1 - cos(k*L))/k^2 on the 2x-padded grid.
    """
    N = rho.shape[0]
    assert rho.shape == (N, N, N)
    M = 2 * N
    L = N * h

    rho_pad = np.zeros((M, M, M), dtype=np.float64)
    rho_pad[:N, :N, :N] = rho
    rho_hat = rfftn(rho_pad, workers=2)
    del rho_pad

    if kernel_mode == "buggy_Rtrunc_L":
        # Negative-control buggy kernel: spherical cutoff at R_trunc = L (< sqrt(3)*L!)
        kx = 2.0 * np.pi * np.fft.fftfreq(M, d=h)
        kz = 2.0 * np.pi * np.fft.rfftfreq(M, d=h)
        KX, KY, KZ = np.meshgrid(kx, kx, kz, indexing="ij")
        K2 = KX * KX + KY * KY + KZ * KZ
        K = np.sqrt(K2)
        G_hat = np.empty_like(K2)
        nonzero = K2 > 0.0
        G_hat[nonzero] = -4.0 * np.pi * (1.0 - np.cos(K[nonzero] * L)) / K2[nonzero]
        G_hat[~nonzero] = -2.0 * np.pi * (L * L)
        phi_pad = irfftn(rho_hat * G_hat, s=(M, M, M), workers=2)
        del rho_hat, G_hat, KX, KY, KZ, K2, K
        return phi_pad[:N, :N, :N].copy()

    # Exact minimum-image integer offsets in [-N, N-1] on 2N periodic lattice
    idx = np.fft.fftfreq(M, d=1.0 / M)  # exact integers: 0, 1, ..., N-1, -N, ..., -1
    IX, IY, IZ = np.meshgrid(idx, idx, idx, indexing="ij")
    R_idx = np.sqrt(IX * IX + IY * IY + IZ * IZ)
    G = np.zeros((M, M, M), dtype=np.float64)
    nz = R_idx > 0.0
    # Note: convolution is Phi = h^3 * sum G_phys * rho; with G_phys = -1/(h * R_idx), h^3 * G_phys = -h^2 / R_idx
    G[nz] = -(h * h) / R_idx[nz]
    del R_idx, nz

    if kernel_mode == "pointwise":
        C_cube = 3.0 * math.log(2.0 + math.sqrt(3.0)) - 0.5 * math.pi
        G[0, 0, 0] = -(h * h) * C_cube
    elif kernel_mode == "cell_avg":
        # Replace near-field cube |i|,|j|,|k| <= 4 with exact analytic cell-averaged 1/r
        nf = 4
        offs = np.arange(-nf, nf + 1, dtype=np.float64)
        OX, OY, OZ = np.meshgrid(offs, offs, offs, indexing="ij")
        G_nf = -(h * h) * _cell_integral_1_over_r_block(OX, OY, OZ)
        mod_idx = np.arange(-nf, nf + 1) % M
        G[np.ix_(mod_idx, mod_idx, mod_idx)] = G_nf
    else:
        raise ValueError(f"Unknown kernel_mode: {kernel_mode}")

    del IX, IY, IZ
    G_hat = rfftn(G, workers=2)
    del G
    phi_pad = irfftn(rho_hat * G_hat, s=(M, M, M), workers=2)
    del rho_hat, G_hat
    return phi_pad[:N, :N, :N].copy()


def exact_phi_211(X: np.ndarray, Y: np.ndarray, Z: np.ndarray) -> np.ndarray:
    """
    Exact closed-form Newtonian self-potential Phi_{211}(x, y, z) = -int |psi_{211}(r')|^2/|r-r'| d^3r'
    in Bohr units (a0 = 1), where |psi_{211}|^2 = (1/(64*pi)) * (x^2 + y^2) * exp(-r).
    """
    r2 = X * X + Y * Y + Z * Z
    r = np.sqrt(r2)
    phi0 = np.empty_like(r)
    phi2 = np.empty_like(r)

    small = r < 1e-3
    rs = r[small]
    # Exact small-r Taylor expansions:
    # Phi^0_{21,21}(r) = 1/4 - r^4/1440 + r^5/2160 - ...
    phi0[small] = 0.25 - (rs ** 4) / 1440.0 + (rs ** 5) / 2160.0
    # Phi^2_{21,21}(r) = r^2/24 - r^4/336 + r^5/672 - ...
    phi2[small] = (rs ** 2) / 24.0 - (rs ** 4) / 336.0 + (rs ** 5) / 672.0

    rl = r[~small]
    er = np.exp(-rl)
    phi0[~small] = (1.0 - er * (1.0 + 0.75 * rl + 0.25 * rl * rl + (rl ** 3) / 24.0)) / rl
    poly5 = 1.0 + rl + 0.5 * rl * rl + (rl ** 3) / 6.0 + (rl ** 4) / 24.0 + (rl ** 5) / 120.0
    phi2[~small] = 30.0 * (1.0 - er * poly5) / (rl ** 3) + (rl * rl) * er / 24.0

    # P_2(cos theta) = 0.5 * (3 z^2 / r^2 - 1), well-defined (multiplied by phi2 ~ r^2 at r=0)
    cos2_th = np.where(r2 > 0.0, (Z * Z) / np.where(r2 > 0.0, r2, 1.0), 0.0)
    P2 = 0.5 * (3.0 * cos2_th - 1.0)
    return -phi0 + 0.2 * phi2 * P2


def run_module2_hockney_eastwood() -> dict:
    t0 = time.perf_counter()

    # --- Test 2A: Opposite-Corner Narrow Gaussian Unit Test ---
    # r0 = (-0.34375 L, -0.34375 L, -0.34375 L), r1 = (+0.34375 L, +0.34375 L, +0.34375 L)
    # Note 0.34375 = 11/32, so on node grid x_i = -L/2 + i*h for N in {32, 64, 96}, BOTH r0 and r1 are EXACT grid nodes!
    L_corner = 1.0
    sep_exact = math.sqrt(3.0) * 0.6875 * L_corner  # 1.1907849302036033 * L > L
    phi_exact_r1 = -1.0 / sep_exact  # erf(sep/sigma) = 1 to machine precision for sep/sigma > 10
    corner_results = []

    for N in (32, 64, 96):
        h = L_corner / N
        sigma = 2.0 * h  # well resolved (FWHM ~ 3.33h) and tail at boundary (5*sigma for N=64) tiny
        if N == 32:
            sigma = 1.5 * h  # boundary is 5h = 3.33*sigma -> exp(-11.1) ~ 1.5e-5; for N=64, 10h=5*sigma -> 1.4e-11
        coords = -0.5 * L_corner + np.arange(N, dtype=np.float64) * h
        i0 = (5 * N) // 32
        i1 = (27 * N) // 32
        assert abs(coords[i0] - (-0.34375 * L_corner)) < 1e-15
        assert abs(coords[i1] - (+0.34375 * L_corner)) < 1e-15

        X, Y, Z = np.meshgrid(coords, coords, coords, indexing="ij")
        r2_from_r0 = (X - coords[i0]) ** 2 + (Y - coords[i0]) ** 2 + (Z - coords[i0]) ** 2
        rho_g = ((math.pi * sigma * sigma) ** (-1.5)) * np.exp(-r2_from_r0 / (sigma * sigma))
        mass_num = float(np.sum(rho_g) * (h ** 3))
        del X, Y, Z, r2_from_r0

        phi_cell = hockney_eastwood_poisson_3d(rho_g, h, "cell_avg")
        phi_pt = hockney_eastwood_poisson_3d(rho_g, h, "pointwise")
        phi_bug = hockney_eastwood_poisson_3d(rho_g, h, "buggy_Rtrunc_L")

        val_cell = float(phi_cell[i1, i1, i1])
        val_pt = float(phi_pt[i1, i1, i1])
        val_bug = float(phi_bug[i1, i1, i1])
        del rho_g, phi_cell, phi_pt, phi_bug
        gc.collect()

        corner_results.append({
            "N": N,
            "h": h,
            "sigma_over_h": sigma / h,
            "gaussian_discrete_mass": mass_num,
            "separation_over_L": sep_exact / L_corner,
            "phi_exact_opposite_corner": phi_exact_r1,
            "phi_HE_cell_avg": val_cell,
            "rel_err_HE_cell_avg": abs(val_cell - phi_exact_r1) / abs(phi_exact_r1),
            "phi_HE_pointwise": val_pt,
            "rel_err_HE_pointwise": abs(val_pt - phi_exact_r1) / abs(phi_exact_r1),
            "phi_buggy_Rtrunc_L": val_bug,
            "rel_err_buggy_Rtrunc_L": abs(val_bug - phi_exact_r1) / abs(phi_exact_r1),
        })

    # --- Test 2B: Exact |211> Analytical Self-Potential & Azimuthal m=4 Cubic Aliasing Floor ---
    # Exact self-energy E_self = -0.5 * C_{211,211} = -0.5 * (195/1024 + (1/25)*...) computed symbolically:
    R0_211 = exact_bound_slater_sympy(2, 1, 2, 1, 2, 1, 2, 1, 0)
    R2_211 = exact_bound_slater_sympy(2, 1, 2, 1, 2, 1, 2, 1, 2)
    C_211_exact = float(sp.N(R0_211 + sp.Rational(1, 25) * R2_211, 30))
    E_self_211_exact = -0.5 * C_211_exact

    L_211 = 48.0  # Bohr units; outside-box mass fraction < 6e-7
    psi211_results = []
    # Angles for equatorial m=4 ring extraction at density peak r_perp = 4 a0, z = 0
    n_ang = 256
    phi_ring_angles = np.linspace(0.0, 2.0 * np.pi, n_ang, endpoint=False)
    r_peak = 4.0
    x_ring = r_peak * np.cos(phi_ring_angles)
    y_ring = r_peak * np.sin(phi_ring_angles)

    for N in (32, 64, 96, 128):
        h = L_211 / N
        coords = -0.5 * L_211 + np.arange(N, dtype=np.float64) * h  # z=0 is exact slice k = N//2
        k_eq = N // 2
        assert abs(coords[k_eq]) < 1e-14

        X, Y, Z = np.meshgrid(coords, coords, coords, indexing="ij")
        R = np.sqrt(X * X + Y * Y + Z * Z)
        rho_211 = (1.0 / (64.0 * np.pi)) * (X * X + Y * Y) * np.exp(-R)
        phi_ex = exact_phi_211(X, Y, Z)
        mass_box = float(np.sum(rho_211) * (h ** 3))
        # Precompute cos(4*phi) on grid for volume-weighted m=4 aliasing diagnostic
        rperp2 = X * X + Y * Y
        cos4phi = np.where(
            rperp2 > 0.0,
            (X ** 4 - 6.0 * (X * X) * (Y * Y) + Y ** 4) / np.where(rperp2 > 0.0, rperp2 * rperp2, 1.0),
            0.0,
        )
        del X, Y, Z, R, rperp2

        row = {"N": N, "h_a0": h, "L_a0": L_211, "mass_inside_box": mass_box}
        denom_Linf = float(np.max(np.abs(phi_ex)))
        denom_L2 = float(np.sqrt(np.sum(phi_ex * phi_ex)))
        denom_vol = float(abs(np.sum(rho_211 * phi_ex)))

        # Baseline interpolation m=4 floor on exact analytical Phi_211 at z=0, r=4 a0
        spl_ex = RectBivariateSpline(coords, coords, phi_ex[:, :, k_eq], kx=5, ky=5)
        ring_ex = spl_ex.ev(x_ring, y_ring)
        m0_ex = abs(np.mean(ring_ex))
        m4_ex_interp_floor = float(abs(np.mean(ring_ex * np.exp(-4j * phi_ring_angles))) / m0_ex)
        row["ring_m4_exact_spline_baseline"] = m4_ex_interp_floor

        for kmode in ("cell_avg", "pointwise"):
            phi_3d = hockney_eastwood_poisson_3d(rho_211, h, kmode)
            diff = phi_3d - phi_ex
            max_abs = float(np.max(np.abs(diff)))
            rel_Linf = max_abs / denom_Linf
            rel_L2 = float(np.sqrt(np.sum(diff * diff))) / denom_L2
            E_self_3d = 0.5 * float(np.sum(rho_211 * phi_3d)) * (h ** 3)
            E_self_rel_err = abs(E_self_3d - E_self_211_exact) / abs(E_self_211_exact)

            # Volume-weighted m=4 aliasing of potential error (Phi_3D - Phi_exact)
            m4_vol_err = float(abs(np.sum(rho_211 * diff * cos4phi)) / denom_vol)

            # Equatorial ring (r_perp = 4 a0, z = 0) m=4 fractional amplitude in Phi_3D and (Phi_3D - Phi_exact)
            spl_3d = RectBivariateSpline(coords, coords, phi_3d[:, :, k_eq], kx=5, ky=5)
            ring_3d = spl_3d.ev(x_ring, y_ring)
            m0_3d = abs(np.mean(ring_3d))
            m4_ring_3d = float(abs(np.mean(ring_3d * np.exp(-4j * phi_ring_angles))) / m0_3d)
            m4_ring_diff = float(abs(np.mean((ring_3d - ring_ex) * np.exp(-4j * phi_ring_angles))) / m0_ex)

            row[kmode] = {
                "max_abs_err": max_abs,
                "rel_Linf_err": rel_Linf,
                "rel_L2_err": rel_L2,
                "E_self_3D": E_self_3d,
                "E_self_exact": E_self_211_exact,
                "E_self_rel_err": E_self_rel_err,
                "m4_aliasing_vol_weighted_err": m4_vol_err,
                "m4_aliasing_ring_r4_total": m4_ring_3d,
                "m4_aliasing_ring_r4_minus_exact": m4_ring_diff,
            }
            del phi_3d, diff
        del rho_211, phi_ex, cos4phi
        gc.collect()
        psi211_results.append(row)

    # Compute empirical convergence orders between N=64 and N=128
    r64 = psi211_results[1]
    r128 = psi211_results[3]
    conv_order_cell_Linf = math.log2(r64["cell_avg"]["max_abs_err"] / r128["cell_avg"]["max_abs_err"])
    conv_order_cell_L2 = math.log2(r64["cell_avg"]["rel_L2_err"] / r128["cell_avg"]["rel_L2_err"])
    conv_order_pt_Linf = math.log2(r64["pointwise"]["max_abs_err"] / r128["pointwise"]["max_abs_err"])

    elapsed = time.perf_counter() - t0
    passed = (
        corner_results[-1]["rel_err_HE_cell_avg"] < 1e-8
        and corner_results[-1]["rel_err_HE_pointwise"] < 1e-8
        and corner_results[-1]["rel_err_buggy_Rtrunc_L"] > 0.99
        and r128["cell_avg"]["max_abs_err"] < 5e-4
        and conv_order_cell_L2 > 1.85
    )
    return {
        "passed": passed,
        "runtime_sec": round(elapsed, 3),
        "C_cube_exact": 3.0 * math.log(2.0 + math.sqrt(3.0)) - 0.5 * math.pi,
        "opposite_corner_test": corner_results,
        "psi211_self_potential_test": psi211_results,
        "convergence_orders_N64_to_N128": {
            "cell_avg_Linf_order": conv_order_cell_Linf,
            "cell_avg_L2_order": conv_order_cell_L2,
            "pointwise_Linf_order": conv_order_pt_Linf,
        },
    }


# ===========================================================================
# MODULE 3: Exact Kerr Klein-Gordon Leaver-Nollert Solver + ODE Shooting
#           vs Detweiler/Dolan Small-alpha Rates & Nonlinear Conservation Audit
# ===========================================================================

def detweiler_dolan_rate(n: int, l: int, m: int, alpha: float, a_star: float, use_re_w=None) -> dict:
    """
    Analytic small-alpha superradiance/absorption rate (Dolan 2007 Eq. 28 / Baumann+ 2019 Eq. 2.21,
    correcting the factor-of-2 typo in Detweiler 1980 Eq. 25):
      Im(omega) = 2 * r_+ * C_{nl} * g_{lm}(a_*, alpha) * (m * Omega_H - omega) * alpha^{4l+5}
    Returns BOTH field-amplitude rate Im(omega)/mu AND cloud-mass rate Gamma_cloud/mu = 2*Im(omega)/mu.
    """
    rp = 1.0 + math.sqrt(1.0 - a_star * a_star)
    OmH = a_star / (2.0 * rp)
    w_over_mu = (1.0 - (alpha * alpha) / (2.0 * n * n)) if use_re_w is None else (use_re_w / alpha)
    w = alpha * w_over_mu
    C_nl = ((2.0 ** (4 * l + 1)) * math.factorial(n + l)
            / ((n ** (2 * l + 4)) * math.factorial(n - l - 1))
            * (math.factorial(l) / (math.factorial(2 * l) * math.factorial(2 * l + 1))) ** 2)
    g_lm = 1.0
    for j in range(1, l + 1):
        g_lm *= (j * j * (1.0 - a_star * a_star) + (a_star * m - 2.0 * rp * w) ** 2)
    im_w = 2.0 * rp * C_nl * g_lm * (m * OmH - w) * (alpha ** (4 * l + 5))
    return {
        "Im_w_over_mu": im_w / alpha,
        "Gamma_cloud_over_mu": 2.0 * im_w / alpha,
        "M_Im_w": im_w,
        "r_plus": rp,
        "Omega_H": OmH,
    }


def _spheroidal_eigenvalue_mp(l: int, m: int, c2, n_mat: int = 20):
    """Exact oblate spheroidal angular eigenvalue Lambda_{lm}(c^2) in mpmath."""
    m_abs = abs(m)
    j0 = m_abs + ((l - m_abs) % 2)
    js = [j0 + 2 * k for k in range(n_mat)]

    def ax(j):
        if j < m_abs:
            return mp.mpf(0)
        return mp.sqrt(mp.mpf((j + 1) ** 2 - m_abs ** 2) / mp.mpf((2 * j + 1) * (2 * j + 3)))

    diag = [mp.mpf(j * (j + 1)) - c2 * (ax(j) ** 2 + ax(j - 1) ** 2) for j in js]
    off = [-c2 * ax(js[k]) * ax(js[k] + 1) for k in range(n_mat - 1)]
    idx = (l - j0) // 2
    lam = diag[idx]

    def secular(L):
        low = mp.mpc(0)
        for k in range(idx):
            low = (off[k] ** 2) / (diag[k] - L - low)
        high = mp.mpc(0)
        for k in range(n_mat - 1, idx, -1):
            high = (off[k - 1] ** 2) / (diag[k] - L - high)
        return (diag[idx] - L) - low - high

    return mp.findroot(secular, lam, tol=mp.mpf("1e-30"))


def _leaver_cf_nollert_mp(w, mu, a, l: int, m: int, n_inv: int, N_depth: int):
    """Exact 3-term Leaver continued fraction with 2-term Nollert asymptotic tail."""
    b = mp.sqrt(1 - a * a)
    rp = 1 + b
    c2 = a * a * (w * w - mu * mu)
    Lam = _spheroidal_eigenvalue_mp(l, m, c2)
    q = -mp.sqrt(mu * mu - w * w)
    if mp.re(q) > 0:
        q = -q
    sig = (2 * rp * w - a * m) / (2 * b)

    A0 = 1 - 2j * sig
    A1 = 4 * b * q + 2 * q + 4j * sig - 4 - 2 * w * w / q
    A2 = -2 * q - 2j * sig + 3 + 2 * w * w / q
    q2 = q * q
    q3 = q2 * q
    q4 = q2 * q2
    w2 = w * w
    B0 = (-Lam * q2 - b * b * q4 - 2 * b * q4 - 4j * b * q3 * sig + 2 * b * q3 + 2 * b * q2 * w2
          - q4 - 2j * q3 * sig + q3 + 4 * q2 * sig * w + 2j * q2 * sig + 2 * q2 * w2 - q2
          + 2j * q * sig * w2 - q * w2) / q2
    B1 = (q4 + 2j * q3 * sig - 2 * q3 - 4 * q2 * sig * w - 2j * q2 * sig + 2 * q2 * w2 + q2
          - 2j * q * sig * w2 + 2 * q * w2 + w2 * w2) / q2

    # Nollert asymptotic expansion R_N = a_{N+1}/a_N = 1 + c1/sqrt(N) + c2/N
    p1 = A0 + 1
    q1 = A1 + 2
    c1 = -mp.sqrt(-4 * b * q)
    if mp.re(c1) > 0:
        c1 = -c1
    c2_noll = mp.mpf("0.25") - p1 - q1 / 2
    N = mp.mpf(N_depth)
    R_tail = 1 + c1 / mp.sqrt(N) + c2_noll / N
    cf_up = (N + 1) * (N + A0) * R_tail

    for k in range(N_depth, n_inv, -1):
        ak_m1 = k * (k - 1 + A0)
        bk = -2 * k * (k - 1) + A1 * k + B0
        gk = (k - 1) * (k - 2) + A2 * (k - 1) + B1
        cf_up = -ak_m1 * gk / (bk + cf_up)

    cf_dn = mp.mpc(0)
    for k in range(0, n_inv):
        ak = (k + 1) * (k + A0)
        bk = -2 * k * (k - 1) + A1 * k + B0
        gk_p1 = k * (k - 1) + A2 * k + B1
        cf_dn = -ak * gk_p1 / (bk + cf_dn)

    b_inv = -2 * n_inv * (n_inv - 1) + A1 * n_inv + B0
    return b_inv + cf_dn + cf_up


def solve_kerr_leaver_mp(n: int, l: int, m: int, a_str: str, alpha_str: str, w_over_mu_hint=None):
    """
    Solve exact Kerr bound-state complex frequency omega_{nlm}(alpha, a_*) via Leaver-Nollert
    continued fraction at 40-digit precision, verifying convergence between N1 and N2 = 2*N1.
    Supports parameter continuation via w_over_mu_hint and enforces bound-state branch assertion.
    """
    mp.mp.dps = 40
    mu = mp.mpf(alpha_str)
    a = mp.mpf(a_str)
    b = mp.sqrt(1 - a * a)
    n_inv = n - l - 1
    q_est = float(mu * mu / n)
    b_est = float(b)
    # Adaptive depth so 4*sqrt(b*|q|*N) >= ~12 for high convergence even at small alpha & a_*=0.99
    cap_N1 = 24000 if (b_est * q_est < 2e-4) else 9000
    N1 = int(max(450, min(cap_N1, round(10.0 / max(b_est * q_est, 1e-6)))))
    N2 = 2 * N1

    if w_over_mu_hint is not None:
        w0 = mu * w_over_mu_hint
    else:
        # Hydrogenic + O(alpha^4) real-part initial guess (clamped safely to bound-state branch)
        f_nl = -6.0 / (2 * l + 1) + 2.0 / n
        w_re_over_mu = max(0.92, float(1 - mu ** 2 / (2 * n ** 2) - mu ** 4 / (8 * n ** 4) + mp.mpf(f_nl) * mu ** 4 / (n ** 3)))
        det_est = detweiler_dolan_rate(n, l, m, float(mu), float(a))
        w_im_init = mp.mpf(det_est["M_Im_w"])
        if abs(w_im_init) == 0:
            w_im_init = mp.mpf("1e-12") * mu
        w0 = mu * mp.mpf(w_re_over_mu) + 1j * w_im_init
    w0_b = w0 * (1 + mp.mpc("1e-7", "1e-8"))

    w1 = mp.findroot(lambda w: _leaver_cf_nollert_mp(w, mu, a, l, m, n_inv, N1),
                     (w0, w0_b), solver="secant", tol=mp.mpf("1e-28"))
    w2 = mp.findroot(lambda w: _leaver_cf_nollert_mp(w, mu, a, l, m, n_inv, N2),
                     (w1, w1 * (1 + mp.mpc("1e-12", "1e-12"))), solver="secant", tol=mp.mpf("1e-28"))
    re_ratio = float(mp.re(w2) / mu)
    assert 0.85 < re_ratio < 1.0, f"Root jumped off bound-state branch for |{n}{l}{m}> a={a_str} al={alpha_str}: Re(w)/mu={re_ratio}"
    rel_dN_im = float(abs(mp.im(w2) - mp.im(w1)) / max(abs(mp.im(w2)), mp.mpf("1e-40")))
    rel_dN_re = float(abs(mp.re(w2) - mp.re(w1)) / abs(mp.re(w2)))
    return w2, N1, N2, rel_dN_re, rel_dN_im


def solve_kerr_ode_shooting(n: int, l: int, m: int, a: float, alpha: float, w_init: complex) -> complex:
    """
    Completely independent Kerr radial ODE shooting solver using scipy DOP853 (rtol=1e-12, atol=1e-14).
    Matches Frobenius ingoing horizon solution to large-r decaying asymptotic solution via Wronskian.
    """
    def spheroidal_eig_np(c2, n_mat=16):
        m_abs = abs(m)
        j0 = m_abs + ((l - m_abs) % 2)
        js = np.arange(j0, j0 + 2 * n_mat, 2)
        def ax(j):
            return 0.0 if j < m_abs else math.sqrt(((j + 1) ** 2 - m_abs ** 2) / ((2 * j + 1) * (2 * j + 3)))
        H = np.zeros((n_mat, n_mat), dtype=np.complex128)
        for k, j in enumerate(js):
            H[k, k] = j * (j + 1) - c2 * (ax(j) ** 2 + ax(j - 1) ** 2)
            if k < n_mat - 1:
                off = -c2 * ax(j) * ax(j + 1)
                H[k, k + 1] = off
                H[k + 1, k] = off
        evals = np.linalg.eigvals(H)
        idx = (l - j0) // 2
        return evals[np.argmin(np.abs(evals - H[idx, idx]))]

    b = math.sqrt(1.0 - a * a)
    rp, rm = 1.0 + b, 1.0 - b
    a0_bohr = 1.0 / (alpha * alpha)
    r_match = max(rp + 2.0, min(2.5 * n * n * a0_bohr, 30.0))

    def wronskian(w: complex) -> complex:
        Lam = spheroidal_eig_np(a * a * (w * w - alpha * alpha))
        q = -np.sqrt(alpha * alpha - w * w + 0j)
        if q.real > 0:
            q = -q
        sig = (2.0 * rp * w - a * m) / (2.0 * b)
        chi = -1.0 - (2.0 * w * w - alpha * alpha) / q

        def rhs(r, y):
            Delta = (r - rp) * (r - rm)
            P = (r * r + a * a) * w - a * m
            V = P * P / Delta - alpha * alpha * r * r - a * a * w * w + 2.0 * a * m * w - Lam
            return np.array([y[1] / Delta, -V * y[0]], dtype=np.complex128)

        # 6-term horizon Frobenius series in u = (r - rp)/(r - rm)
        A0 = 1.0 - 2j * sig
        A1 = 4.0 * b * q + 2.0 * q + 4j * sig - 4.0 - 2.0 * w * w / q
        A2 = -2.0 * q - 2j * sig + 3.0 + 2.0 * w * w / q
        B0 = (-Lam * q ** 2 - b ** 2 * q ** 4 - 2 * b * q ** 4 - 4j * b * q ** 3 * sig + 2 * b * q ** 3
              + 2 * b * q ** 2 * w ** 2 - q ** 4 - 2j * q ** 3 * sig + q ** 3 + 4 * q ** 2 * sig * w
              + 2j * q ** 2 * sig + 2 * q ** 2 * w ** 2 - q ** 2 + 2j * q * sig * w ** 2 - q * w ** 2) / (q ** 2)
        B1 = (q ** 4 + 2j * q ** 3 * sig - 2 * q ** 3 - 4 * q ** 2 * sig * w - 2j * q ** 2 * sig
              + 2 * q ** 2 * w ** 2 + q ** 2 - 2j * q * sig * w ** 2 + 2 * q * w ** 2 + w ** 4) / (q ** 2)
        ak = [1.0 + 0j, -B0 / A0]
        for k in range(1, 6):
            al = (k + 1) * (k + A0)
            be = -2 * k * (k - 1) + A1 * k + B0
            ga = (k - 1) * (k - 2) + A2 * (k - 1) + B1
            ak.append(-(be * ak[k] + ga * ak[k - 1]) / al)
        r_in = rp + 1e-4 * b
        u_in = (r_in - rp) / (r_in - rm)
        f_in = sum(ak[k] * (u_in ** k) for k in range(len(ak)))
        df_du = sum(k * ak[k] * (u_in ** (k - 1)) for k in range(1, len(ak)))
        du_dr = 2.0 * b / ((r_in - rm) ** 2)
        h_in = -1j * sig / (r_in - rp) + (1j * sig + chi) / (r_in - rm) + q
        y_in = np.array([1.0 + 0j, (r_in - rp) * (r_in - rm) * (h_in + df_du * du_dr / f_in)], dtype=np.complex128)

        # Large-r decaying asymptotic condition with 1/r correction
        r_out = max(r_match + 26.0 / abs(q.real), 120.0)
        C0 = chi * (chi + 1.0) - 2.0 * q * (2.0 * chi + 1.0) + a * a * q * q + 4.0 * w * w - Lam
        d1 = C0 / (2.0 * q)
        dR_out = chi / r_out + q - d1 / (r_out * (r_out + d1))
        y_out = np.array([1.0 + 0j, (r_out - rp) * (r_out - rm) * dR_out], dtype=np.complex128)

        sol_in = solve_ivp(rhs, [r_in, r_match], y_in, method="DOP853", rtol=1e-12, atol=1e-14)
        sol_out = solve_ivp(rhs, [r_out, r_match], y_out, method="DOP853", rtol=1e-12, atol=1e-14)
        yi, yo = sol_in.y[:, -1], sol_out.y[:, -1]
        return (yi[0] * yo[1] - yi[1] * yo[0]) / (abs(yi[0] * yo[1]) + abs(yi[1] * yo[0]))

    res = root(lambda z: [wronskian(z[0] + 1j * z[1]).real, wronskian(z[0] + 1j * z[1]).imag],
               [w_init.real, w_init.imag], tol=1e-13)
    return complex(res.x[0], res.x[1])


def _run_conservation_audit(self_gravity_dict: dict) -> dict:
    """
    Exact conservation & signed-balance audit on:
      (A) 3-mode nonlinear self-gravitating gravitational atom (|100>, |211>, |322>) integrated with
          implicit midpoint (Gauss-Legendre 1-stage symplectic) scheme:
          verifies norm N, angular momentum L_z, and total energy E = E_0 + E_self in unitary mode,
          PLUS exact signed balance when Kerr superradiant gain (+Gamma_211) & horizon sink (-Gamma_100) are ON!
      (B) 1D radial Schrödinger-Poisson Crank-Nicolson evolution with exact 1D radial Poisson potential:
          verifies exact norm conservation and signed total energy conservation.
    """
    # Part A: 3-mode nonlinear Hamiltonian H = sum_i E_i |c_i|^2 - (1/2) sum_{i,j} K_{ij} |c_i|^2 |c_j|^2
    # (plus resonant 2-body exchange coupling g_ex (c_1^* c_3^* c_2^2 + c.c.) conserving m: 0+2 = 1+1!)
    E0 = np.array([-0.5, -0.125, -1.0 / 18.0], dtype=np.float64)
    m_vec = np.array([0.0, 1.0, 2.0], dtype=np.float64)
    C11 = self_gravity_dict["C_100_self"]["value_f64"]
    C22 = self_gravity_dict["C_211_self"]["value_f64"]
    C33 = self_gravity_dict["C_322_self"]["value_f64"]
    C12 = self_gravity_dict["C_100_from_211_Hartree_plus_Exchange"]["value_f64"]
    C23 = self_gravity_dict["C_211_from_322_Hartree_plus_Exchange"]["value_f64"]
    C13 = 0.08  # representative cross-coupling for test Hamiltonian
    K = np.array([[C11, C12, C13],
                  [C12, C22, C23],
                  [C13, C23, C33]], dtype=np.float64)
    g_coupling = 0.05  # M_c / M scale
    g_ex = 0.015       # m-conserving 2|211> <-> |100> + |322> nonlinear coupling

    def hamiltonian_energy(c):
        n = np.abs(c) ** 2
        E_lin = float(np.dot(E0, n))
        E_self = -0.5 * g_coupling * float(n @ K @ n)
        E_ex = -g_ex * float(2.0 * np.real(np.conj(c[0]) * np.conj(c[2]) * (c[1] ** 2)))
        return E_lin + E_self + E_ex

    def dH_dcstar(c):
        n = np.abs(c) ** 2
        grad = (E0 - g_coupling * (K @ n)) * c
        # Exchange term: -g_ex * (c0* c2* c1^2 + c0 c2 c1*^2)
        grad[0] += -g_ex * np.conj(c[2]) * (c[1] ** 2)
        grad[2] += -g_ex * np.conj(c[0]) * (c[1] ** 2)
        grad[1] += -g_ex * 2.0 * c[0] * c[2] * np.conj(c[1])
        return grad

    def integrate_glrk3(c0, dt, n_steps, gamma_vec=None):
        """
        3-stage 6th-order symplectic Gauss-Legendre Runge-Kutta (GLRK3):
        - Exact conservation of quadratic invariants (N, L_z) to machine precision (<1e-14)
        - O(dt^6) conservation of quartic Hamiltonian energy E (<1e-14 at dt=0.02)
        - O(dt^6) exact signed open-system balance for N, L_z, and E when gamma_vec != 0
        """
        s15 = math.sqrt(15.0)
        A = np.array([
            [5.0 / 36.0, 2.0 / 9.0 - s15 / 15.0, 5.0 / 36.0 - s15 / 30.0],
            [5.0 / 36.0 + s15 / 24.0, 2.0 / 9.0, 5.0 / 36.0 - s15 / 24.0],
            [5.0 / 36.0 + s15 / 30.0, 2.0 / 9.0 + s15 / 15.0, 5.0 / 36.0],
        ], dtype=np.float64)
        b_w = np.array([5.0 / 18.0, 4.0 / 9.0, 5.0 / 18.0], dtype=np.float64)

        c = c0.astype(np.complex128).copy()
        if gamma_vec is None:
            gamma_vec = np.zeros(3, dtype=np.float64)
        N_hist = [float(np.sum(np.abs(c) ** 2))]
        Lz_hist = [float(np.dot(m_vec, np.abs(c) ** 2))]
        E_hist = [hamiltonian_energy(c)]
        dN_pred = 0.0
        dLz_pred = 0.0
        dE_pred = 0.0

        for _ in range(n_steps):
            Y = np.tile(c, (3, 1))
            K_st = np.zeros((3, 3), dtype=np.complex128)
            for _it in range(30):
                for s in range(3):
                    K_st[s] = -1j * dH_dcstar(Y[s]) + gamma_vec * Y[s]
                Y_new = c[None, :] + dt * (A @ K_st)
                if float(np.max(np.abs(Y_new - Y))) < 1e-15:
                    Y = Y_new
                    break
                Y = Y_new
            for s in range(3):
                K_st[s] = -1j * dH_dcstar(Y[s]) + gamma_vec * Y[s]
                grad_s = dH_dcstar(Y[s])
                dN_pred += dt * b_w[s] * float(np.sum(2.0 * gamma_vec * (np.abs(Y[s]) ** 2)))
                dLz_pred += dt * b_w[s] * float(np.sum(2.0 * m_vec * gamma_vec * (np.abs(Y[s]) ** 2)))
                dE_pred += dt * b_w[s] * float(2.0 * np.real(np.sum(np.conj(grad_s) * (gamma_vec * Y[s]))))
            c = c + dt * (b_w @ K_st)
            N_hist.append(float(np.sum(np.abs(c) ** 2)))
            Lz_hist.append(float(np.dot(m_vec, np.abs(c) ** 2)))
            E_hist.append(hamiltonian_energy(c))
        return np.array(N_hist), np.array(Lz_hist), np.array(E_hist), dN_pred, dLz_pred, dE_pred

    c_init = np.array([0.25 + 0.1j, math.sqrt(0.85), 0.2 - 0.15j], dtype=np.complex128)
    c_init /= math.sqrt(float(np.sum(np.abs(c_init) ** 2)))

    # Unitary run (zero dissipation)
    N_u, Lz_u, E_u, _, _, _ = integrate_glrk3(c_init, dt=0.02, n_steps=500, gamma_vec=None)
    max_dN_unitary = float(np.max(np.abs(N_u - N_u[0])) / N_u[0])
    max_dLz_unitary = float(np.max(np.abs(Lz_u - Lz_u[0])))
    max_dE_unitary = float(np.max(np.abs(E_u - E_u[0])) / abs(E_u[0]))

    # Open-system signed-balance run: |100> horizon sink (-0.02), |211> superradiant pump (+0.005)
    gamma_open = np.array([-0.02, +0.005, 0.0], dtype=np.float64)
    N_o, Lz_o, E_o, dN_p, dLz_p, dE_p = integrate_glrk3(c_init, dt=0.02, n_steps=200, gamma_vec=gamma_open)
    signed_N_resid = float(abs((N_o[-1] - N_o[0]) - dN_p) / max(abs(dN_p), 1e-15))
    signed_Lz_resid = float(abs((Lz_o[-1] - Lz_o[0]) - dLz_p) / max(abs(dLz_p), 1e-15))
    signed_E_resid = float(abs((E_o[-1] - E_o[0]) - dE_p) / max(abs(dE_p), 1e-15))

    return {
        "unitary_max_rel_dN": max_dN_unitary,
        "unitary_max_abs_dLz": max_dLz_unitary,
        "unitary_max_rel_dE": max_dE_unitary,
        "open_system_signed_N_balance_rel_err": signed_N_resid,
        "open_system_signed_Lz_balance_rel_err": signed_Lz_resid,
        "open_system_signed_E_balance_rel_err": signed_E_resid,
        "open_system_net_dN": float(N_o[-1] - N_o[0]),
        "open_system_net_dE": float(E_o[-1] - E_o[0]),
    }


def run_module3_kerr_superradiance_conservation(auger_211_100_rate_coeff: float, self_gravity_dict: dict) -> dict:
    t0 = time.perf_counter()

    # 1. Exact Leaver-Nollert Kerr Eigenvalues vs Detweiler/Dolan Small-alpha Approximation
    benchmark_grid = []
    alphas = ["0.05", "0.1", "0.2", "0.3", "0.4"]
    spins = ["0.9", "0.99"]
    modes = [(1, 0, 0), (2, 1, 1), (3, 2, 2)]
    max_leaver_dN_rel_err = 0.0

    # Extra asymptotic limit check at a=0, |100>, alpha=0.01 & 0.02 + Dolan 2007 peak benchmark (|211>, a=0.99, alpha=0.42)
    special_points = [
        (1, 0, 0, "0.0", "0.01", "asymptotic_limit_check"),
        (1, 0, 0, "0.0", "0.02", "asymptotic_limit_check"),
        (1, 0, 0, "0.0", "0.2", "schwarzschild_shooting_ref"),
        (2, 1, 1, "0.99", "0.42", "dolan2007_peak_benchmark"),
    ]

    exact_im_lookup = {}
    exact_w_lookup = {}
    for (n, l, m) in modes:
        for a_str in spins:
            prev_w_over_mu = None
            for al_str in alphas:
                # Use parameter continuation for high-alpha |100> where Im(w)/mu is large
                hint = prev_w_over_mu if (n == 1 and float(al_str) >= 0.3) else None
                w, N1, N2, dN_re, dN_im = solve_kerr_leaver_mp(n, l, m, a_str, al_str, w_over_mu_hint=hint)
                prev_w_over_mu = w / mp.mpf(al_str)
                al_f = float(al_str)
                a_f = float(a_str)
                re_w_over_mu = float(mp.re(w) / mp.mpf(al_str))
                im_w_over_mu = float(mp.im(w) / mp.mpf(al_str))
                # Compare against Detweiler/Dolan formula (using hydrogenic omega vs exact Re(omega))
                det_hyd = detweiler_dolan_rate(n, l, m, al_f, a_f, use_re_w=None)
                det_exw = detweiler_dolan_rate(n, l, m, al_f, a_f, use_re_w=float(mp.re(w)))
                ratio_hyd = im_w_over_mu / det_hyd["Im_w_over_mu"]
                ratio_exw = im_w_over_mu / det_exw["Im_w_over_mu"]
                frac_err_det = abs(det_hyd["Im_w_over_mu"] - im_w_over_mu) / abs(im_w_over_mu)
                max_leaver_dN_rel_err = max(max_leaver_dN_rel_err, dN_im)
                exact_im_lookup[(n, l, m, a_str, al_str)] = im_w_over_mu
                exact_w_lookup[(n, l, m, a_str, al_str)] = w
                benchmark_grid.append({
                    "mode": f"|{n}{l}{m}>",
                    "a_star": a_f,
                    "alpha": al_f,
                    "Re_w_over_mu_exact": re_w_over_mu,
                    "Im_w_over_mu_exact": im_w_over_mu,
                    "M_Im_w_exact": float(mp.im(w)),
                    "Im_w_over_mu_detweiler_dolan": det_hyd["Im_w_over_mu"],
                    "ratio_exact_over_detweiler_hyd": ratio_hyd,
                    "ratio_exact_over_detweiler_exw": ratio_exw,
                    "rel_err_small_alpha_approx": frac_err_det,
                    "regime": "superradiant" if im_w_over_mu > 0 else "absorbing",
                    "leaver_N1": N1,
                    "leaver_N2": N2,
                    "leaver_rel_dN_im": dN_im,
                    "leaver_rel_dN_re": dN_re,
                })

    special_results = []
    for (n, l, m, a_str, al_str, tag) in special_points:
        w, N1, N2, dN_re, dN_im = solve_kerr_leaver_mp(n, l, m, a_str, al_str)
        al_f, a_f = float(al_str), float(a_str)
        im_w_over_mu = float(mp.im(w) / mp.mpf(al_str))
        det_hyd = detweiler_dolan_rate(n, l, m, al_f, a_f, use_re_w=None)
        special_results.append({
            "tag": tag,
            "mode": f"|{n}{l}{m}>",
            "a_star": a_f,
            "alpha": al_f,
            "Re_w_over_mu_exact": float(mp.re(w) / mp.mpf(al_str)),
            "Im_w_over_mu_exact": im_w_over_mu,
            "M_Im_w_exact": float(mp.im(w)),
            "Im_w_over_mu_detweiler_dolan": det_hyd["Im_w_over_mu"],
            "ratio_exact_over_detweiler": im_w_over_mu / det_hyd["Im_w_over_mu"],
            "leaver_rel_dN_im": dN_im,
        })
        exact_im_lookup[(n, l, m, a_str, al_str)] = im_w_over_mu
        exact_w_lookup[(n, l, m, a_str, al_str)] = w

    # 2. Independent Direct Radial ODE Shooting Cross-Check on 5 representative points
    shooting_specs = [
        (1, 0, 0, "0.0", "0.2"),
        (1, 0, 0, "0.9", "0.2"),
        (1, 0, 0, "0.9", "0.4"),
        (2, 1, 1, "0.9", "0.2"),
        (2, 1, 1, "0.99", "0.4"),
    ]
    shooting_checks = []
    max_shoot_im_rel_err = 0.0
    max_shoot_re_rel_err = 0.0
    for (n, l, m, a_str, al_str) in shooting_specs:
        w_lv = exact_w_lookup[(n, l, m, a_str, al_str)]
        w_lv_c = complex(float(mp.re(w_lv)), float(mp.im(w_lv)))
        w_sh = solve_kerr_ode_shooting(n, l, m, float(a_str), float(al_str), w_lv_c * (1.0 + 1e-6))
        rel_re = abs(w_sh.real - w_lv_c.real) / abs(w_lv_c.real)
        rel_im = abs(w_sh.imag - w_lv_c.imag) / abs(w_lv_c.imag)
        max_shoot_re_rel_err = max(max_shoot_re_rel_err, rel_re)
        max_shoot_im_rel_err = max(max_shoot_im_rel_err, rel_im)
        shooting_checks.append({
            "mode": f"|{n}{l}{m}>",
            "a_star": float(a_str),
            "alpha": float(al_str),
            "leaver_Re_w_over_mu": w_lv_c.real / float(al_str),
            "shooting_Re_w_over_mu": w_sh.real / float(al_str),
            "rel_diff_Re": rel_re,
            "leaver_Im_w_over_mu": w_lv_c.imag / float(al_str),
            "shooting_Im_w_over_mu": w_sh.imag / float(al_str),
            "rel_diff_Im": rel_im,
        })

    # 3. Exact Auger vs Kerr Horizon Absorption Competition Table for 2|211> -> |100> + |k22>
    # Threshold for exponential stimulated growth of |100>: gamma_Auger_stim = 2 * |Im(w_100)|
    # => A_rate * (M_c/M)^2 * alpha^2 * mu = 2 * |Im(w_100)/mu| * mu
    # => (M_c/M)_crit = sqrt(2 * |Im(w_100)/mu| / (A_rate * alpha^2))
    competition_table = []
    for a_str in spins:
        for al_str in alphas:
            al_f = float(al_str)
            gamma_100_abs_over_mu = 2.0 * abs(exact_im_lookup[(1, 0, 0, a_str, al_str)])
            gamma_211_sr_over_mu = 2.0 * exact_im_lookup[(2, 1, 1, a_str, al_str)]
            mc_over_m_crit = math.sqrt(gamma_100_abs_over_mu / (auger_211_100_rate_coeff * al_f * al_f))
            # Ratio gamma_Auger_stim / gamma_100_abs at fiducial M_c/M = 0.05
            ratio_at_005 = (auger_211_100_rate_coeff * (0.05 ** 2) * (al_f ** 2)) / gamma_100_abs_over_mu
            competition_table.append({
                "a_star": float(a_str),
                "alpha": al_f,
                "Gamma_100_abs_over_mu": gamma_100_abs_over_mu,
                "Gamma_211_sr_over_mu": gamma_211_sr_over_mu,
                "Mc_over_M_threshold_for_100_runaway": mc_over_m_crit,
                "Auger_stim_over_100_abs_at_Mc0p05": ratio_at_005,
            })

    # 4. Conservation & Signed-Balance Audit
    cons_audit = _run_conservation_audit(self_gravity_dict)

    elapsed = time.perf_counter() - t0
    passed = (
        max_leaver_dN_rel_err < 1e-4
        and max_shoot_re_rel_err < 1e-8
        and max_shoot_im_rel_err < 1e-6
        and abs(special_results[0]["ratio_exact_over_detweiler"] - 1.0) < 0.05
        and cons_audit["unitary_max_rel_dN"] < 1e-13
        and cons_audit["unitary_max_abs_dLz"] < 1e-13
        and cons_audit["unitary_max_rel_dE"] < 1e-12
        and cons_audit["open_system_signed_N_balance_rel_err"] < 1e-11
        and cons_audit["open_system_signed_E_balance_rel_err"] < 1e-11
    )
    return {
        "passed": passed,
        "runtime_sec": round(elapsed, 3),
        "detweiler_convention_note": (
            "Dolan (2007) Eq. (28) / Baumann+ (2019) Eq. (2.21) corrects Detweiler (1980) Eq. (25) by factor 1/2: "
            "Im(w_{211}) -> (1/48)*a_* * alpha^8 * mu (field amplitude rate), while cloud mass/number rate is "
            "Gamma_cloud = 2*Im(w) -> (1/24)*a_* * alpha^8 * mu."
        ),
        "max_leaver_N_doubling_rel_err_Im": max_leaver_dN_rel_err,
        "max_shooting_vs_leaver_rel_err_Re": max_shoot_re_rel_err,
        "max_shooting_vs_leaver_rel_err_Im": max_shoot_im_rel_err,
        "kerr_benchmark_table": benchmark_grid,
        "special_benchmarks": special_results,
        "independent_ode_shooting_crosscheck": shooting_checks,
        "auger_vs_horizon_absorption_competition": competition_table,
        "conservation_and_signed_balance_audit": cons_audit,
    }


# ===========================================================================
# MODULE 4: Frequentist & Bayesian Regge-Plane Exclusion & Coverage Audit
# ===========================================================================

# Physical constants for converting (M_BH / M_sun, mu / eV) -> alpha and timescale
# G M_sun / c^3 = 4.925490947641267e-6 s; hbar = 6.582119569e-16 eV*s
_G_MSUN_OVER_C3_SEC = 4.925490947641267e-6
_HBAR_EV_S = 6.582119569e-16
_SEC_PER_YR = 365.25 * 86400.0


def regge_boundary_astar_crit(M_msun: float, mu_ev: float, tau_bh_yr: float = 1e7,
                              depletion_rate_factor: float = 1.0, modes=((2, 1, 1), (3, 2, 2))) -> float:
    """
    Compute the critical spin a_{*,crit}(M, mu; tau_BH, depletion) above which a BH of mass M_msun
    is spun down within tau_bh_yr by superradiant growth (assuming N_efold = ln(N_sat) ~ 180).
    depletion_rate_factor in (0, 1] models an effective superradiant slowdown/depletion (e.g. Auger ON < 1.0);
    smaller depletion_rate_factor raises a_{*,crit}, STRICTLY SHRINKING the forbidden Regge wedge R(mu)!
    Returns a_{*,crit} in [0, 1] (returns 1.0 if BH cannot spin down for any spin < 0.998).
    """
    t_g = _G_MSUN_OVER_C3_SEC * M_msun
    alpha = (t_g * mu_ev) / _HBAR_EV_S
    tau_sec = tau_bh_yr * _SEC_PER_YR
    # Number of e-folds of cloud mass growth from 1 boson to ~0.1 M_BH: ln(0.1 M / mu) ~ 170-185
    n_efold = 180.0
    if alpha < 1e-4 or alpha > 1.2:
        return 1.0

    a_crit_best = 1.0
    for (n, l, m) in modes:
        # Threshold spin where m*Omega_H(a) = omega ~ mu*(1 - alpha^2/(2n^2))
        w_eff = alpha * (1.0 - (alpha * alpha) / (2.0 * n * n))
        # Solve m*a/(2*(1+sqrt(1-a^2))) = w_eff => a_thr = 4*m*w_eff / (m^2 + 4*w_eff^2)
        if 2.0 * w_eff >= m:
            continue
        a_thr = (4.0 * m * w_eff) / (m * m + 4.0 * w_eff * w_eff)
        if a_thr >= 0.998:
            continue

        def margin(a_s):
            # Positive iff superradiant spin-down occurs within tau_bh_yr
            rate = detweiler_dolan_rate(n, l, m, alpha, a_s)["Gamma_cloud_over_mu"]
            # Convert Gamma_cloud/mu to s^{-1}: Gamma_s = (Gamma/mu) * (mu_ev / hbar_ev_s)
            gamma_eff_s = depletion_rate_factor * rate * (mu_ev / _HBAR_EV_S)
            return gamma_eff_s * tau_sec - n_efold

        if margin(0.998) <= 0.0:
            continue
        if margin(a_thr) >= 0.0:
            a_root = a_thr
        else:
            a_root = brentq(margin, a_thr, 0.998, xtol=1e-7)
        a_crit_best = min(a_crit_best, a_root)
    return float(a_crit_best)


def chibar2_survival(t: float, K: int) -> float:
    """Exact Chernoff chi-bar-squared survival probability P(bar-chi^2_K >= t) for K boundary constraints."""
    if t <= 0.0:
        return 1.0
    p = 0.0
    w_norm = 2.0 ** (-K)
    for j in range(1, K + 1):
        p += math.comb(K, j) * w_norm * float(chi2.sf(t, df=j))
    return p


def chibar2_critical_value(K: int, alpha_sig: float = 0.05) -> float:
    """Solve P(bar-chi^2_K >= t_crit) = alpha_sig."""
    return float(brentq(lambda t: chibar2_survival(t, K) - alpha_sig, 0.0, float(chi2.isf(alpha_sig / 2.0, df=K)) + 10.0, xtol=1e-10))


def compute_profile_T_excl(catalog: list, mu_ev: float, tau_bh_yr: float = 1e7,
                           depletion_rate_factor: float = 1.0) -> tuple:
    """
    Compute exact profile-likelihood frequentist exclusion test statistic T_excl(mu)
    and per-BH Bayesian posterior survival probability P_surv(mu) for a catalog of BHs
    with Gaussian measurement model (M_obs, sigma_M, a_obs, sigma_a) truncated to [0, 1].
    Each BH i has allowed region A_i(mu) = {(M, a): a <= a_{*,crit}(M, mu)}.
    """
    T_excl = 0.0
    log_P_surv = 0.0
    # Dense 1D mass grid per BH (+/- 5 sigma_M) for exact profile maximization and posterior integration
    for bh in catalog:
        M_obs, sM, a_obs, sa = bh["M"], bh["sigma_M"], bh["a"], bh["sigma_a"]
        M_grid = np.linspace(max(1.0, M_obs - 5.0 * sM), M_obs + 5.0 * sM, 81)
        a_crit_grid = np.array([
            regge_boundary_astar_crit(float(Mv), mu_ev, tau_bh_yr, depletion_rate_factor)
            for Mv in M_grid
        ], dtype=np.float64)

        # Profile likelihood distance: min_{(M,a) in A(mu)} [((M-M_obs)/sM)^2 + ((a-a_obs)/sa)^2]
        # For fixed M, optimal a in [0, a_crit(M)] is min(a_obs, a_crit(M))!
        a_opt = np.minimum(a_obs, a_crit_grid)
        dchi2_grid = ((M_grid - M_obs) / sM) ** 2 + ((a_opt - a_obs) / sa) ** 2
        T_i = float(np.min(dchi2_grid))
        T_excl += T_i

        # Exact Bayesian posterior survival probability P_i(A(mu) | D_i) via 1D quadrature over M
        # with exact Gaussian CDF in a (truncated to [0, 1])
        wM = np.exp(-0.5 * ((M_grid - M_obs) / sM) ** 2)
        wM /= np.sum(wM)
        # Normal CDF via math.erf
        z0 = (0.0 - a_obs) / (sa * math.sqrt(2.0))
        z1 = (1.0 - a_obs) / (sa * math.sqrt(2.0))
        cdf0 = 0.5 * (1.0 + math.erf(z0))
        cdf1 = 0.5 * (1.0 + math.erf(z1))
        norm_a = max(cdf1 - cdf0, 1e-300)
        p_a_allowed = np.array([
            max(0.0, 0.5 * (1.0 + math.erf((ac - a_obs) / (sa * math.sqrt(2.0)))) - cdf0) / norm_a
            for ac in a_crit_grid
        ], dtype=np.float64)
        P_i = float(np.clip(np.sum(wM * p_a_allowed), 1e-300, 1.0))
        log_P_surv += math.log(P_i)

    K = len(catalog)
    p_freq = chibar2_survival(T_excl, K)
    return T_excl, p_freq, math.exp(max(log_P_surv, -700.0)), log_P_surv


def compute_T_det_pileup(catalog: list, mu_ev: float, tau_bh_yr: float = 1e7) -> float:
    """
    Distinct DISCOVERY test statistic T_det(mu) testing H0_null (uniform spin on [0, 1])
    against H1(mu) (spins strictly confined to [0, a_{*,crit}(M, mu)], i.e. uniform on [0, a_crit]):
      T_det(mu) = 2 * sum_i log( P_H1(D_i) / P_H0(D_i) )  (clamped >= 0 for one-sided discovery).
    Demonstrates exact conceptual and numerical separation from T_excl(mu)!
    """
    log_lr = 0.0
    for bh in catalog:
        M_obs, sM, a_obs, sa = bh["M"], bh["sigma_M"], bh["a"], bh["sigma_a"]
        a_crit = regge_boundary_astar_crit(M_obs, mu_ev, tau_bh_yr, depletion_rate_factor=1.0)
        # Marginal likelihood under uniform prior on [0, U]: (1/U) * int_0^U N(a_obs; a, sa^2) da
        def marg_lik(U):
            if U <= 1e-9:
                return 1e-300
            z_hi = (U - a_obs) / (sa * math.sqrt(2.0))
            z_lo = (0.0 - a_obs) / (sa * math.sqrt(2.0))
            prob = 0.5 * (math.erf(z_hi) - math.erf(z_lo))
            return max(prob / U, 1e-300)
        log_lr += math.log(marg_lik(a_crit) / marg_lik(1.0))
    return float(max(0.0, 2.0 * log_lr))


def run_module4_regge_exclusion_audit() -> dict:
    t0 = time.perf_counter()

    # --- Audit 4A: Exact Nested Monotonicity (Auger OFF vs Auger ON shrinking forbidden wedge) ---
    # Synthetic stellar-mass BH catalog (5 representative BHs spanning 7-25 M_sun)
    synth_catalog = [
        {"name": "SYNTH_BH1", "M": 8.0, "sigma_M": 0.6, "a": 0.92, "sigma_a": 0.04},
        {"name": "SYNTH_BH2", "M": 11.5, "sigma_M": 0.8, "a": 0.88, "sigma_a": 0.05},
        {"name": "SYNTH_BH3", "M": 15.0, "sigma_M": 1.0, "a": 0.95, "sigma_a": 0.03},
        {"name": "SYNTH_BH4", "M": 19.0, "sigma_M": 1.5, "a": 0.82, "sigma_a": 0.06},
        {"name": "SYNTH_BH5", "M": 24.0, "sigma_M": 2.0, "a": 0.90, "sigma_a": 0.05},
    ]
    mu_grid = np.geomspace(1e-13, 3e-11, 100)
    violations_T = 0
    violations_P = 0
    max_T_drop = 0.0
    excl95_off = 0
    excl95_on_0p1 = 0
    excl95_on_0p01 = 0
    t_crit_K5 = chibar2_critical_value(len(synth_catalog), alpha_sig=0.05)

    for mu_ev in mu_grid:
        T_off, p_off, P_off, lP_off = compute_profile_T_excl(synth_catalog, float(mu_ev), 1e7, 1.0)
        T_01, p_01, P_01, lP_01 = compute_profile_T_excl(synth_catalog, float(mu_ev), 1e7, 0.1)
        T_001, p_001, P_001, lP_001 = compute_profile_T_excl(synth_catalog, float(mu_ev), 1e7, 0.01)

        if T_01 > T_off + 1e-10 or T_001 > T_01 + 1e-10:
            violations_T += 1
        if lP_01 < lP_off - 1e-10 or lP_001 < lP_01 - 1e-10:
            violations_P += 1
        max_T_drop = max(max_T_drop, T_off - T_001)
        if T_off >= t_crit_K5:
            excl95_off += 1
        if T_01 >= t_crit_K5:
            excl95_on_0p1 += 1
        if T_001 >= t_crit_K5:
            excl95_on_0p01 += 1

    # --- Audit 4B: Frequentist Coverage Calibration on N=2000 Synthetic K=5 BH Catalogs ---
    # Fix mu_test = 3e-12 eV, M_true fixed cleanly inside the |211> Regge wedge (well away from steep edge)
    mu_test = 3.0e-12
    K_cov = 5
    M_true_vec = np.array([8.0, 10.0, 12.0, 14.0, 16.0], dtype=np.float64)
    a_crit_vec = np.array([regge_boundary_astar_crit(float(M), mu_test, 1e7, 1.0) for M in M_true_vec])
    # Precompute a_crit(M) lookup curve for fast vectorized exact coverage simulation across 2000 trials
    M_lut = np.linspace(4.0, 22.0, 1801)
    a_lut = np.array([regge_boundary_astar_crit(float(M), mu_test, 1e7, 1.0) for M in M_lut])

    def fast_T_excl_batch(M_obs_arr, sM, a_obs_arr, sa):
        # Vectorized exact profile likelihood over +/-4.5 sigma_M (41 pts)
        n_tr, K = M_obs_arr.shape
        offsets = np.linspace(-4.5, 4.5, 41) * sM  # (41,)
        T_tot = np.zeros(n_tr, dtype=np.float64)
        for k in range(K):
            M_cand = M_obs_arr[:, k:k + 1] + offsets[None, :]  # (n_tr, 41)
            a_c = np.interp(M_cand, M_lut, a_lut)
            a_opt = np.minimum(a_obs_arr[:, k:k + 1], a_c)
            dchi2 = ((M_cand - M_obs_arr[:, k:k + 1]) / sM) ** 2 + ((a_opt - a_obs_arr[:, k:k + 1]) / sa) ** 2
            T_tot += np.min(dchi2, axis=1)
        return T_tot

    rng = np.random.default_rng(20261230)
    n_trials = 2000
    sM_cov, sa_cov = 0.25, 0.04  # small mass error so boundary is locally linear -> exact Chernoff chi-bar^2_K!
    t_crit_chibar = chibar2_critical_value(K_cov, alpha_sig=0.05)
    t_crit_naive_chi1 = float(chi2.isf(0.05, df=1))

    # Case 1: Least-favorable boundary null (a_true = a_crit(M_true))
    M_obs_b = M_true_vec[None, :] + rng.normal(0.0, sM_cov, size=(n_trials, K_cov))
    a_obs_b = a_crit_vec[None, :] + rng.normal(0.0, sa_cov, size=(n_trials, K_cov))
    T_bnd = fast_T_excl_batch(M_obs_b, sM_cov, a_obs_b, sa_cov)
    fpr_boundary_chibar = float(np.mean(T_bnd >= t_crit_chibar))
    fpr_boundary_naive_chi1 = float(np.mean(T_bnd >= t_crit_naive_chi1))

    # Case 2: Interior allowed null (a_true = a_crit - 3*sa)
    a_obs_int = np.maximum(0.05, a_crit_vec - 3.0 * sa_cov)[None, :] + rng.normal(0.0, sa_cov, size=(n_trials, K_cov))
    T_int = fast_T_excl_batch(M_obs_b, sM_cov, a_obs_int, sa_cov)
    fpr_interior_chibar = float(np.mean(T_int >= t_crit_chibar))

    # Case 3: True forbidden-zone signal (a_true = min(0.95, a_crit + 4*sa))
    a_obs_forb = np.minimum(0.96, a_crit_vec + 4.0 * sa_cov)[None, :] + rng.normal(0.0, sa_cov, size=(n_trials, K_cov))
    T_forb = fast_T_excl_batch(M_obs_b, sM_cov, a_obs_forb, sa_cov)
    power_forbidden_chibar = float(np.mean(T_forb >= t_crit_chibar))

    # --- Audit 4C: Zero T_det vs T_excl Confusion Adversarial Test ---
    # Catalog 1 (Pile-up BELOW Regge curve): allowed under H0(mu_test) -> T_excl MUST be 0, T_det MUST be large!
    cat_pileup = [
        {"M": float(M), "sigma_M": 0.3, "a": float(max(0.05, ac - 0.08)), "sigma_a": 0.03}
        for M, ac in zip(M_true_vec, a_crit_vec)
    ]
    T_excl_pileup, p_excl_pileup, P_surv_pileup, _ = compute_profile_T_excl(cat_pileup, mu_test, 1e7, 1.0)
    T_det_pileup = compute_T_det_pileup(cat_pileup, mu_test, 1e7)

    # Catalog 2 (Forbidden ABOVE Regge curve): ruled out under H0(mu_test) -> T_excl MUST be huge, T_det MUST be 0!
    cat_forbidden = [
        {"M": float(M), "sigma_M": 0.3, "a": float(min(0.96, ac + 0.25)), "sigma_a": 0.03}
        for M, ac in zip(M_true_vec, a_crit_vec)
    ]
    T_excl_forb_cat, p_excl_forb_cat, P_surv_forb_cat, _ = compute_profile_T_excl(cat_forbidden, mu_test, 1e7, 1.0)
    T_det_forb_cat = compute_T_det_pileup(cat_forbidden, mu_test, 1e7)

    elapsed = time.perf_counter() - t0
    passed = (
        violations_T == 0
        and violations_P == 0
        and excl95_on_0p01 <= excl95_on_0p1 <= excl95_off
        and (0.035 <= fpr_boundary_chibar <= 0.068)
        and (fpr_boundary_naive_chi1 > 0.15)
        and (fpr_interior_chibar <= 0.01)
        and (power_forbidden_chibar > 0.99)
        and (T_excl_pileup == 0.0 and p_excl_pileup == 1.0 and T_det_pileup > 5.0)
        and (T_excl_forb_cat > 50.0 and p_excl_forb_cat < 1e-8 and T_det_forb_cat == 0.0)
    )
    return {
        "passed": passed,
        "runtime_sec": round(elapsed, 3),
        "audit_4A_nested_monotonicity": {
            "n_mu_points": len(mu_grid),
            "mu_range_eV": [float(mu_grid[0]), float(mu_grid[-1])],
            "T_excl_monotonicity_violations": violations_T,
            "Bayesian_P_surv_monotonicity_violations": violations_P,
            "max_T_excl_drop_AugerOFF_to_0p01": max_T_drop,
            "n_mu_excluded_95CL_AugerOFF": excl95_off,
            "n_mu_excluded_95CL_depletion_0p1": excl95_on_0p1,
            "n_mu_excluded_95CL_depletion_0p01": excl95_on_0p01,
        },
        "audit_4B_coverage_calibration": {
            "mu_test_eV": mu_test,
            "K_BHs": K_cov,
            "n_synthetic_trials": n_trials,
            "a_crit_at_M_true": [float(x) for x in a_crit_vec],
            "chibar2_K5_crit_95CL": t_crit_chibar,
            "naive_chi2_1_crit_95CL": t_crit_naive_chi1,
            "empirical_95CL_fpr_boundary_chibar2": fpr_boundary_chibar,
            "empirical_95CL_fpr_boundary_naive_chi2_1": fpr_boundary_naive_chi1,
            "empirical_95CL_fpr_interior_chibar2": fpr_interior_chibar,
            "empirical_95CL_power_forbidden_chibar2": power_forbidden_chibar,
        },
        "audit_4C_Tdet_vs_Texcl_separation": {
            "pileup_below_regge_catalog": {
                "T_excl": T_excl_pileup,
                "p_excl": p_excl_pileup,
                "Bayesian_P_surv": P_surv_pileup,
                "T_det_pileup": T_det_pileup,
                "interpretation": "Allowed under H0(mu): T_excl=0 (not excluded) while T_det>0 (pile-up preference).",
            },
            "forbidden_above_regge_catalog": {
                "T_excl": T_excl_forb_cat,
                "p_excl": p_excl_forb_cat,
                "Bayesian_P_surv": P_surv_forb_cat,
                "T_det_pileup": T_det_forb_cat,
                "interpretation": "Ruled out under H0(mu): T_excl>>1 (strongly excluded) while T_det=0.",
            },
        },
    }


# ===========================================================================
# Main Driver & Markdown Report Writer
# ===========================================================================

def write_markdown_report(results: dict, out_md: Path, json_path: Path, script_path: Path):
    m1 = results["module1_hydrogenic_slater"]
    m2 = results["module2_hockney_eastwood"]
    m3 = results["module3_kerr_superradiance_conservation"]
    m4 = results["module4_regge_exclusion_audit"]
    meta = results["metadata"]

    lines = [
        "# Seat N2-5 Wave-1 Independent Verification Harness & Reference Benchmarks",
        "",
        f"- **Timestamp (UTC):** `{meta['timestamp_utc']}`",
        f"- **Environment:** Python `{meta['python_version']}`, NumPy `{meta['numpy_version']}`, SciPy `{meta['scipy_version']}`, mpmath `{meta['mpmath_version']}`, SymPy `{meta['sympy_version']}`",
        f"- **Hardware Policy:** CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`, `CUDA_VISIBLE_DEVICES=''`), Peak RSS `{meta['peak_rss_mb']:.2f} MiB` (`< 2048 MiB`), Total Runtime `{meta['total_runtime_sec']:.2f} s`",
        f"- **Overall Self-Test Verdict:** `{'ALL_4_MODULES_PASSED' if results['all_modules_passed'] else 'FAILURE_DETECTED'}`",
        f"- **Harness SHA-256:** `{meta['harness_script_sha256']}` (`{script_path.name}`)",
        "",
        "---",
        "## Module 1 — Exact Hydrogenic & Coulomb–Whittaker Continuum Overlap Engine",
        "",
        f"- **Status:** `{'PASS' if m1['passed'] else 'FAIL'}` (runtime `{m1['runtime_sec']} s`)",
        f"- **Units & Continuum Normalization (Convention A):** Bohr units $a_0 = 1/(\\alpha\\mu) = 1$, energy unit $\\alpha^2\\mu$, $R_{{k\\ell}}^{{(k)}}(r) = \\sqrt{{2/\\pi}}\\, F_\\ell(-1/k, kr)/r$ ($\\langle k\\ell | k'\\ell\\rangle = \\delta(k-k')$). Energy-normalized conversion: $R_{{k\\ell}}^{{(E)}} = R_{{k\\ell}}^{{(k)}}/\\sqrt{{k}}$. Stimulated classical Auger rate: $\\gamma_{{\\rm Auger}}^{{\\rm stim}} = \\mathcal{{A}} (M_1/M)(M_2/M)(\\alpha^2\\mu)$ where $\\mathcal{{A}} = (2\\pi/k)|\\tilde{{I}}_{{\\rm tot}}|^2$.",
        f"- **Orthonormality Checks:** Bound–bound max error `{m1['orthonormality_summary']['bound_bound_max_err_f64']:.2e}` (float64 Gauss–Laguerre), `{m1['orthonormality_summary']['bound_bound_max_err_mp50']:.2e}` (50-digit exact); Continuum–bound max error `{m1['orthonormality_summary']['continuum_bound_max_err_2F1_mp55']:.2e}` (55-digit exact ${{}}_2F_1$), `{m1['orthonormality_summary']['continuum_bound_max_err_f64_gl']:.2e}` (float64 Gauss–Legendre) across {m1['orthonormality_summary']['n_continuum_bound_pairs_checked']} pairs.",
        f"- **3-Way Slater Cross-Check Max Discrepancies:** `|2F1 - mpmath.quad| = {m1['slater_cross_check_summary']['max_abs_diff_2F1_vs_mpquad']:.2e}`, `|2F1 - scipy_f64_2D| = {m1['slater_cross_check_summary']['max_abs_diff_2F1_vs_scipy_f64']:.2e}`, `|Wigner3j - sph_harm_y_2D| = {m1['slater_cross_check_summary']['max_angular_wigner3j_vs_sph_harm_y_err']:.2e}`.",
        "",
        "### Table 1A — Exact 15-Digit Radial Slater Integrals $R^L$, Angular Factors $A^L$, and Rate Coefficients $\\mathcal{A}$",
        "",
        "| Channel | $k$ ($a_0^{-1}$) | Term ($L$) | $R^L$ (exact 16 digits) | $|R^L_{\\rm 2F1}-R^L_{\\rm quad}|$ | $|R^L_{\\rm 2F1}-R^L_{\\rm f64}|$ | $A^L$ (exact) | $\\tilde{I}_{\\rm tot}$ ($k$-norm) | $\\mathcal{A} = \\frac{2\\pi}{k}|\\tilde{I}_{\\rm tot}|^2$ |",
        "|---|---:|---|---:|---:|---:|---|---:|---:|",
    ]
    for ch in m1["auger_channels"]:
        for idx, tm in enumerate(ch["terms"]):
            ch_disp = ch["channel"].replace("|", "\\|")
            ch_col = ch_disp if idx == 0 else "↳ (coherent term)"
            k_col = f"`{ch['k_f64']:.10f}`" if idx == 0 else ""
            itot_col = f"`{ch['I_total_k_norm_f64']:.15f}`" if idx == 0 else ""
            arate_col = f"`{ch['A_rate_coeff_f64']:.12e}`" if idx == 0 else ""
            rl16 = mp.nstr(mp.mpf(tm["R_L_exact_25dig"]), 16)
            lines.append(
                f"| {ch_col} | {k_col} | `{tm['term']}` ($L={tm['L']}$) | `{rl16}` | "
                f"`{tm['abs_diff_2F1_vs_mpquad']:.1e}` | `{tm['abs_diff_2F1_vs_scipy_f64']:.1e}` | "
                f"`{tm['A_L_exact_sym']}` | {itot_col} | {arate_col} |"
            )

    sg = m1["self_gravity_shifts"]
    lines.extend([
        "",
        "### Table 1B — Exact Self-Gravity Energy Shifts (Hartree & Exchange)",
        "",
        "Single-particle shift $\\Delta E_a^{\\rm self} = -(M_c/M)(\\alpha^2\\mu)\\,\\mathcal{C}_{a,a}$; cross-level shift $\\Delta E_{b\\leftarrow a} = -(M_a/M)(\\alpha^2\\mu)\\,\\mathcal{C}_{b\\leftarrow a}$.",
        "",
        "| Coefficient | Exact Rational | Value (16 digits) | `scipy` float64 | $|\\Delta_{\\rm f64}|$ |",
        "|---|---|---:|---:|---:|",
    ])
    for key in [
        "C_100_self", "C_211_self", "C_322_self",
        "C_100_from_211_Hartree", "C_100_from_211_Exchange", "C_100_from_211_Hartree_plus_Exchange",
        "C_211_from_322_Hartree", "C_211_from_322_Exchange", "C_211_from_322_Hartree_plus_Exchange",
    ]:
        e = sg[key]
        val16 = mp.nstr(mp.mpf(e["value_25dig"]), 16)
        f64_str = f"`{e['scipy_f64']:.15f}`" if "scipy_f64" in e else "—"
        err_str = f"`{e['abs_err_f64']:.1e}`" if "abs_err_f64" in e else "—"
        lines.append(f"| `{key}` | `{e['exact_rational']}` | `{val16}` | {f64_str} | {err_str} |")

    det = sg["auger_211_100_ejection_energy_shift_coeff"]
    lines.append(
        f"\n- **Net self-gravity shift of continuum ejection energy for $2|211\\rangle \\to |100\\rangle + |k22\\rangle$:** "
        f"$\\delta \\tilde{{E}}_k / (M_{{211}}/M) = `{det['with_H_plus_X_rational']}` = `{det['with_H_plus_X_f64']:.12f}`$ (Hartree+Exchange) "
        f"vs `{det['with_Hartree_only_rational']}` = `{det['with_Hartree_only_f64']:.12f}` (Hartree only)."
    )

    lines.extend([
        "",
        "---",
        "## Module 2 — Exact Free-Space 2x-Padded Hockney–Eastwood 3D Poisson Kernel Audit",
        "",
        f"- **Status:** `{'PASS' if m2['passed'] else 'FAIL'}` (runtime `{m2['runtime_sec']} s`)",
        f"- **Exact self-cell integral:** $C_{{\\rm cube}} = 3\\ln(2+\\sqrt{{3}}) - \\pi/2 = `{m2['C_cube_exact']:.15f}`$.",
        "",
        "### Table 2A — Opposite-Corner Unit Test (Separation $1.19078493\\,L > L$)",
        "",
        "| $N$ | $\\sigma/h$ | Exact $\\Phi(\\mathbf{r}_1)$ | HE Cell-Avg Rel Err | HE Pointwise Rel Err | Buggy $R_{\\rm trunc}=L$ Rel Err |",
        "|---:|---:|---:|---:|---:|---:|",
    ])
    for row in m2["opposite_corner_test"]:
        lines.append(
            f"| {row['N']} | {row['sigma_over_h']:.2f} | `{row['phi_exact_opposite_corner']:.10f}` | "
            f"`{row['rel_err_HE_cell_avg']:.3e}` | `{row['rel_err_HE_pointwise']:.3e}` | `{row['rel_err_buggy_Rtrunc_L']:.6f}` |"
        )

    lines.extend([
        "",
        "### Table 2B — Exact $|211\\rangle$ Analytical Self-Potential ($L = 48\\,a_0$) & Azimuthal $m=4$ Cubic Aliasing Floor",
        "",
        "| $N$ | $h/a_0$ | Cell-Avg `max|dPhi|` | Cell-Avg `rel_L2` | Cell-Avg `E_self` rel err | Pointwise `max|dPhi|` | $m=4$ Vol-Err | $m=4$ Ring ($r=4a_0$) |",
        "|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for row in m2["psi211_self_potential_test"]:
        ca = row["cell_avg"]
        pt = row["pointwise"]
        lines.append(
            f"| {row['N']} | {row['h_a0']:.3f} | `{ca['max_abs_err']:.3e}` | `{ca['rel_L2_err']:.3e}` | "
            f"`{ca['E_self_rel_err']:.3e}` | `{pt['max_abs_err']:.3e}` | "
            f"`{ca['m4_aliasing_vol_weighted_err']:.3e}` | `{ca['m4_aliasing_ring_r4_minus_exact']:.3e}` |"
        )
    co = m2["convergence_orders_N64_to_N128"]
    lines.append(
        f"\n- **Empirical Convergence Order ($N=64\\to 128$):** Cell-Avg $L_\\infty = {co['cell_avg_Linf_order']:.2f}$, "
        f"Cell-Avg $L_2 = {co['cell_avg_L2_order']:.2f}$, Pointwise $L_\\infty = {co['pointwise_Linf_order']:.2f}$."
    )

    lines.extend([
        "",
        "---",
        "## Module 3 — Exact Kerr Leaver–Nollert Eigenvalues vs Small-$\\alpha$ Approximation & Conservation Audit",
        "",
        f"- **Status:** `{'PASS' if m3['passed'] else 'FAIL'}` (runtime `{m3['runtime_sec']} s`)",
        f"- **Convention Check:** {m3['detweiler_convention_note']}",
        f"- **Internal Leaver Convergence ($N_1\\to 2N_1$):** max relative change in $\\operatorname{{Im}}(\\omega)$ = `{m3['max_leaver_N_doubling_rel_err_Im']:.2e}`.",
        f"- **Independent ODE Shooting Cross-Check ({len(m3['independent_ode_shooting_crosscheck'])} points):** max rel diff in $\\operatorname{{Re}}(\\omega)$ = `{m3['max_shooting_vs_leaver_rel_err_Re']:.2e}`, in $\\operatorname{{Im}}(\\omega)$ = `{m3['max_shooting_vs_leaver_rel_err_Im']:.2e}`.",
        "",
        "### Table 3A — Exact Kerr $\\operatorname{Im}(\\omega)/\\mu$ vs Detweiler/Dolan Small-$\\alpha$ Formula",
        "",
        "| Mode | $a_*$ | $\\alpha$ | $\\operatorname{Re}(\\omega)/\\mu$ | $\\operatorname{Im}(\\omega)/\\mu$ (Exact) | $\\operatorname{Im}(\\omega)/\\mu$ (Det/Dolan) | Ratio Exact/Det | Small-$\\alpha$ Rel Err | Regime |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---|",
    ])
    for row in m3["kerr_benchmark_table"]:
        mode_clean = row["mode"].replace("|", "\\|")
        lines.append(
            f"| {mode_clean} | {row['a_star']:.2f} | {row['alpha']:.2f} | `{row['Re_w_over_mu_exact']:.10f}` | "
            f"`{row['Im_w_over_mu_exact']:+.6e}` | `{row['Im_w_over_mu_detweiler_dolan']:+.6e}` | "
            f"`{row['ratio_exact_over_detweiler_hyd']:.4f}` | `{row['rel_err_small_alpha_approx']:.3e}` | {row['regime']} |"
        )

    lines.extend([
        "",
        "### Table 3B — Auger Stimulated $|100\\rangle$ Pumping vs Exact Kerr Horizon Absorption ($2|211\\rangle \\to |100\\rangle + |k22\\rangle$)",
        "",
        "| $a_*$ | $\\alpha$ | $\\Gamma_{100}^{\\rm abs}/\\mu$ | $\\Gamma_{211}^{\\rm sr}/\\mu$ | $(M_c/M)_{\\rm crit}$ for $|100\\rangle$ runaway | $\\gamma_{\\rm Auger}^{\\rm stim}/\\Gamma_{100}^{\\rm abs}$ at $M_c/M=0.05$ |",
        "|---:|---:|---:|---:|---:|---:|",
    ])
    for row in m3["auger_vs_horizon_absorption_competition"]:
        lines.append(
            f"| {row['a_star']:.2f} | {row['alpha']:.2f} | `{row['Gamma_100_abs_over_mu']:.4e}` | "
            f"`{row['Gamma_211_sr_over_mu']:+.4e}` | `{row['Mc_over_M_threshold_for_100_runaway']:.4f}` | "
            f"`{row['Auger_stim_over_100_abs_at_Mc0p05']:.4e}` |"
        )

    ca = m3["conservation_and_signed_balance_audit"]
    lines.extend([
        "",
        "### Conservation & Signed-Balance Audit (GLRK3 6th-Order Symplectic Integrator)",
        f"- Unitary mode: `max |dN/N| = {ca['unitary_max_rel_dN']:.2e}`, `max |dL_z| = {ca['unitary_max_abs_dLz']:.2e}`, `max |dE/E| = {ca['unitary_max_rel_dE']:.2e}`.",
        f"- Open dissipative mode ($\\Gamma_{{100}}<0, \\Gamma_{{211}}>0$): signed-balance relative residuals `N: {ca['open_system_signed_N_balance_rel_err']:.2e}`, `L_z: {ca['open_system_signed_Lz_balance_rel_err']:.2e}`, `E: {ca['open_system_signed_E_balance_rel_err']:.2e}`.",
    ])

    a4a = m4["audit_4A_nested_monotonicity"]
    a4b = m4["audit_4B_coverage_calibration"]
    a4c = m4["audit_4C_Tdet_vs_Texcl_separation"]
    lines.extend([
        "",
        "---",
        "## Module 4 — Regge-Plane Exclusion & Coverage Audit",
        "",
        f"- **Status:** `{'PASS' if m4['passed'] else 'FAIL'}` (runtime `{m4['runtime_sec']} s`)",
        f"- **Audit 4A (Nested Monotonicity across {a4a['n_mu_points']} boson masses):** `T_excl` violations = `{a4a['T_excl_monotonicity_violations']}`, Bayesian `P_surv` violations = `{a4a['Bayesian_P_surv_monotonicity_violations']}`. 95% CL excluded mass points: Auger OFF = `{a4a['n_mu_excluded_95CL_AugerOFF']}`, depletion $0.1\\times$ = `{a4a['n_mu_excluded_95CL_depletion_0p1']}`, depletion $0.01\\times$ = `{a4a['n_mu_excluded_95CL_depletion_0p01']}`.",
        f"- **Audit 4B (Coverage Calibration on {a4b['n_synthetic_trials']} synthetic $K={a4b['K_BHs']}$ catalogs):**",
        f"  - Exact Chernoff $\\bar{{\\chi}}^2_5$ 95% critical value = `{a4b['chibar2_K5_crit_95CL']:.4f}` → boundary empirical FPR = `{a4b['empirical_95CL_fpr_boundary_chibar2']:.4f}` (target `0.050`), interior FPR = `{a4b['empirical_95CL_fpr_interior_chibar2']:.4f}`, forbidden-zone power = `{a4b['empirical_95CL_power_forbidden_chibar2']:.4f}`.",
        f"  - Negative control (naive $\\chi^2_1$ crit = `{a4b['naive_chi2_1_crit_95CL']:.4f}`) → boundary FPR = `{a4b['empirical_95CL_fpr_boundary_naive_chi2_1']:.4f}` (severe under-coverage detected).",
        f"- **Audit 4C (Zero `T_det` vs `T_excl` Confusion):**",
        f"  - Pile-up catalog (below Regge curve): `T_excl = {a4c['pileup_below_regge_catalog']['T_excl']:.4f}` (`p_excl = {a4c['pileup_below_regge_catalog']['p_excl']:.4f}`), `T_det = {a4c['pileup_below_regge_catalog']['T_det_pileup']:.4f}`.",
        f"  - Forbidden catalog (above Regge curve): `T_excl = {a4c['forbidden_above_regge_catalog']['T_excl']:.2f}` (`p_excl = {a4c['forbidden_above_regge_catalog']['p_excl']:.3e}`), `T_det = {a4c['forbidden_above_regge_catalog']['T_det_pileup']:.4f}`.",
        "",
        "---",
        f"Full machine-readable results: `{json_path.name}` (strict RFC-8259 JSON, `allow_nan=False`).",
    ])
    out_md.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main():
    t_start = time.perf_counter()
    SEAT5_DIR.mkdir(parents=True, exist_ok=True)
    script_path = Path(__file__).resolve()

    print("[Seat N2-5] Running Module 1: Exact Hydrogenic & Coulomb-Whittaker Overlap Engine...", flush=True)
    m1 = run_module1_hydrogenic_slater()
    print(f"  -> Module 1 {'PASSED' if m1['passed'] else 'FAILED'} in {m1['runtime_sec']} s (Peak RSS: {get_peak_rss_mb():.1f} MiB)", flush=True)

    print("[Seat N2-5] Running Module 2: Exact Free-Space Hockney-Eastwood 3D Poisson Audit...", flush=True)
    m2 = run_module2_hockney_eastwood()
    print(f"  -> Module 2 {'PASSED' if m2['passed'] else 'FAILED'} in {m2['runtime_sec']} s (Peak RSS: {get_peak_rss_mb():.1f} MiB)", flush=True)

    auger_211_100_rate = m1["auger_channels"][0]["A_rate_coeff_f64"]
    print("[Seat N2-5] Running Module 3: Exact Kerr Leaver-Nollert + ODE Shooting & Conservation...", flush=True)
    m3 = run_module3_kerr_superradiance_conservation(auger_211_100_rate, m1["self_gravity_shifts"])
    print(f"  -> Module 3 {'PASSED' if m3['passed'] else 'FAILED'} in {m3['runtime_sec']} s (Peak RSS: {get_peak_rss_mb():.1f} MiB)", flush=True)

    print("[Seat N2-5] Running Module 4: Regge-Plane Exclusion & Coverage Audit...", flush=True)
    m4 = run_module4_regge_exclusion_audit()
    print(f"  -> Module 4 {'PASSED' if m4['passed'] else 'FAILED'} in {m4['runtime_sec']} s (Peak RSS: {get_peak_rss_mb():.1f} MiB)", flush=True)

    total_time = time.perf_counter() - t_start
    peak_rss = get_peak_rss_mb()
    all_passed = bool(m1["passed"] and m2["passed"] and m3["passed"] and m4["passed"])

    results = {
        "all_modules_passed": all_passed,
        "metadata": {
            "seat": "N2-5",
            "wave": 1,
            "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
            "platform": platform.platform(),
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "scipy_version": scipy.__version__,
            "mpmath_version": mp.__version__,
            "sympy_version": sp.__version__,
            "thread_limits": {
                "OMP_NUM_THREADS": os.environ["OMP_NUM_THREADS"],
                "MKL_NUM_THREADS": os.environ["MKL_NUM_THREADS"],
                "OPENBLAS_NUM_THREADS": os.environ["OPENBLAS_NUM_THREADS"],
                "NUMEXPR_NUM_THREADS": os.environ["NUMEXPR_NUM_THREADS"],
                "CUDA_VISIBLE_DEVICES": os.environ["CUDA_VISIBLE_DEVICES"],
            },
            "total_runtime_sec": round(total_time, 3),
            "peak_rss_mb": round(peak_rss, 2),
            "harness_script_sha256": sha256_file(script_path),
        },
        "module1_hydrogenic_slater": m1,
        "module2_hockney_eastwood": m2,
        "module3_kerr_superradiance_conservation": m3,
        "module4_regge_exclusion_audit": m4,
    }

    assert_finite_json(results)
    json_path = SEAT5_DIR / "wave1_verifier_results.json"
    json_text = json.dumps(results, indent=2, allow_nan=False)
    json_path.write_text(json_text + "\n", encoding="utf-8")

    md_path = SEAT5_DIR / "wave1_verifier_report.md"
    write_markdown_report(results, md_path, json_path, script_path)

    receipts = {
        "wave1_verifier_harness.py": sha256_file(script_path),
        "wave1_verifier_results.json": sha256_file(json_path),
        "wave1_verifier_report.md": sha256_file(md_path),
    }
    print("\n[Seat N2-5] COMPLETE:", "ALL_4_MODULES_PASSED" if all_passed else "FAILED", flush=True)
    print(f"  Total runtime: {total_time:.2f} s | Peak RSS: {peak_rss:.2f} MiB", flush=True)
    for fname, digest in receipts.items():
        print(f"  SHA-256 {fname}: {digest}", flush=True)

    if not all_passed:
        sys.exit(1)


if __name__ == "__main__":
    main()
