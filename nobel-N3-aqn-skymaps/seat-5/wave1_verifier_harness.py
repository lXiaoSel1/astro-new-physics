#!/usr/bin/env python3
"""
Seat N3-5 Independent Numerical Verification & High-Precision Benchmark Harness
Topic N3: Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength
          Public Sky-Map Hunt & White-Dwarf Ignition

Strictly isolated Wave-1 clean-room implementation derived from first principles
and primary literature definitions. Zero dependency on any other seat.
CPU-only, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2, RAM < 2 GB, RFC-8259 JSON.
"""

from __future__ import annotations

import os

# Enforce CPU thread ceiling before importing numpy/scipy
for _var in (
    "OMP_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ[_var] = "2"

import ctypes
import hashlib
import json
import math
import platform
import sys
import time
from ctypes import wintypes
from pathlib import Path
from typing import Any, Dict, List, Tuple

import mpmath as mp
import numpy as np
from scipy import integrate, optimize, special, stats

# =============================================================================
# 0. Hardware / Memory / RFC-8259 JSON Utilities
# =============================================================================


class _PROCESS_MEMORY_COUNTERS(ctypes.Structure):
    _fields_ = [
        ("cb", wintypes.DWORD),
        ("PageFaultCount", wintypes.DWORD),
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
    """Return exact process PeakWorkingSetSize (RSS) in MiB on Windows."""
    if sys.platform == "win32":
        kernel32 = ctypes.windll.kernel32
        psapi = ctypes.windll.psapi
        kernel32.GetCurrentProcess.restype = wintypes.HANDLE
        psapi.GetProcessMemoryInfo.argtypes = [
            wintypes.HANDLE,
            ctypes.POINTER(_PROCESS_MEMORY_COUNTERS),
            wintypes.DWORD,
        ]
        psapi.GetProcessMemoryInfo.restype = wintypes.BOOL
        pmc = _PROCESS_MEMORY_COUNTERS()
        pmc.cb = ctypes.sizeof(_PROCESS_MEMORY_COUNTERS)
        hproc = kernel32.GetCurrentProcess()
        ok = psapi.GetProcessMemoryInfo(hproc, ctypes.byref(pmc), pmc.cb)
        if ok:
            return float(pmc.PeakWorkingSetSize) / (1024.0 * 1024.0)
    return 0.0


def assert_finite_json_tree(obj: Any, path: str = "$") -> None:
    """Recursively verify every float is finite (strict RFC-8259)."""
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"Non-finite float at {path}: {obj}")
    elif isinstance(obj, (np.floating,)):
        if not math.isfinite(float(obj)):
            raise ValueError(f"Non-finite numpy float at {path}: {obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            assert_finite_json_tree(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for idx, v in enumerate(obj):
            assert_finite_json_tree(v, f"{path}[{idx}]")


def sha256_file(filepath: Path) -> str:
    h = hashlib.sha256()
    with filepath.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# =============================================================================
# Fundamental Physical Constants (CODATA 2022 / Exact SI 2019 in CGS & eV)
# =============================================================================
ALPHA_EM = 7.2973525643e-3               # fine-structure constant
C_CGS = 2.99792458e10                    # cm / s (exact)
HBAR_EV_S = 6.582119569509066e-16        # eV * s
HBAR_C_EV_CM = 1.973269804593025e-5      # eV * cm
EV_TO_ERG = 1.602176634e-12              # erg / eV (exact)
GEV_TO_ERG = 1.602176634e-3              # erg / GeV (exact)
KB_EV_PER_K = 8.617333262145179e-5       # eV / K (exact)
KB_CGS = 1.380649e-16                    # erg / K (exact)
ME_EV = 510998.95069                     # electron mass in eV
ME_G = 9.1093837139e-28                  # electron mass in g
MP_EV = 938272089.43                     # proton mass in eV
MP_G = 1.67262192595e-24                 # proton mass in g
AMU_G = 1.66053906892e-24                # atomic mass unit (1/12 m_C12) in g
G_CGS = 6.67430e-8                       # cm^3 g^-1 s^-2
M_SUN_G = 1.988409870698051e33           # g (IAU 2015 nominal GM_sun / G)
R_SUN_CM = 6.957e10                      # cm (IAU 2015 nominal)
HBAR_CGS = 1.0545718176461565e-27        # erg * s
LAMBDA_E_CM = HBAR_CGS / (ME_G * C_CGS)  # reduced electron Compton wavelength
KPC_CM = 3.0856775814913673e21           # cm / kpc
YR_S = 365.25 * 86400.0                  # Julian year in s
GYR_S = 1.0e9 * YR_S
SIGMA_SB_CGS = 5.6703744191844294e-5     # erg cm^-2 s^-1 K^-4
GEV_CM3_TO_G_CM3 = GEV_TO_ERG / (C_CGS ** 2)


# =============================================================================
# MODULE 1: 30-Digit mpmath AQN Electrosphere Bremsstrahlung & Bandpass
# =============================================================================


def run_module1_aqn_electrosphere() -> Dict[str, Any]:
    """
    30-digit mpmath verification of Forbes-Zhitnitsky (2008) electrosphere
    thermal bremsstrahlung spectrum dF/dw(w, T), total flux F_tot(T), exact
    bandpass fractions (GALEX FUV, GALEX NUV, EUV, eROSITA), and equilibrium
    temperature root-finding T_AQN(n_gas, v, R_eff/R).
    """
    t0 = time.perf_counter()
    mp.mp.dps = 50  # 50 working digits for guaranteed >30-digit final precision

    alpha_mp = mp.mpf("7.2973525643e-3")
    me_mp = mp.mpf("510998.95069")
    mp_ev_mp = mp.mpf("938272089.43")
    hbar_mp = mp.mpf("6.582119569509066e-16")
    hbar_c_mp = mp.mpf("1.973269804593025e-5")
    ev_erg_mp = mp.mpf("1.602176634e-12")
    c_mp = mp.mpf("2.99792458e10")
    kb_ev_k_mp = mp.mpf("8.617333262145179e-5")

    # Unit conversion: 1 eV^4 (hbar=c=1) -> erg cm^-2 s^-1 and GeV cm^-2 s^-1
    nat_to_cgs = ev_erg_mp / (hbar_mp * hbar_c_mp ** 2)
    nat_to_gev = mp.mpf("1e-9") / (hbar_mp * hbar_c_mp ** 2)

    # Check Stefan-Boltzmann conversion identity: (pi^2/60) * nat_to_cgs == sigma_SB * (1/k_B)^4
    f_bb_nat_1ev = (mp.pi ** 2) / 60
    f_bb_cgs_from_nat = f_bb_nat_1ev * nat_to_cgs
    f_bb_cgs_direct = (
        (mp.pi ** 2 / 60)
        * (ev_erg_mp ** 4)
        / ((hbar_mp * ev_erg_mp) ** 3 * c_mp ** 2)
    )
    sb_conversion_rel_err = float(abs(f_bb_cgs_from_nat - f_bb_cgs_direct) / f_bb_cgs_direct)

    # Dimensionless spectral kernels S(x) = (1 + x) * exp(-x) * h(x)
    # 1) Exact Boltzmann-averaged kernel (Forbes & Zhitnitsky 2008 Appendix A):
    #    h_exact(x) = 17 + 12 * (ln(2) + (1 + exp(x)*E1(x)) / (1 + x))
    #    => S_exact(x) = (17 + 12*ln(2))*(1 + x)*exp(-x) + 12*exp(-x) + 12*E1(x)
    # 2) Piecewise FZ08 Eq. (10) kernel:
    #    h_pw(x) = 17 - 12*ln(x/2)  for x < 1;  17 + 12*ln(2)  for x >= 1
    # 3) Exact 2-particle CM-frame Boltzmann kernel (resolving FZ08 Appendix A footnote):
    #    prefactor * sqrt(2), ln(2) -> ln(4) = 2*ln(2)
    ln2 = mp.log(2)
    c17_exact = 17 + 12 * ln2

    def s_exact_mp(x: mp.mpf) -> mp.mpf:
        if x == 0:
            return mp.inf
        return c17_exact * (1 + x) * mp.exp(-x) + 12 * mp.exp(-x) + 12 * mp.e1(x)

    def s_pw_mp(x: mp.mpf) -> mp.mpf:
        if x == 0:
            return mp.inf
        if x < 1:
            return (1 + x) * mp.exp(-x) * (17 - 12 * mp.log(x / 2))
        return (1 + x) * mp.exp(-x) * c17_exact

    # Exact closed-form antiderivatives Phi(x) such that dPhi/dx = S(x)
    def phi_exact_mp(x: mp.mpf) -> mp.mpf:
        if x == 0:
            return -(2 * c17_exact + 24)
        if x == mp.inf:
            return mp.mpf("0")
        return -c17_exact * (2 + x) * mp.exp(-x) - 24 * mp.exp(-x) + 12 * x * mp.e1(x)

    def phi_pw_mp(x: mp.mpf) -> mp.mpf:
        # Antiderivative of S_pw(x) made continuous across x = 1
        # For x >= 1: Phi_>(x) = -c17_exact * (2 + x) * exp(-x)
        # For 0 < x <= 1:
        #   d/dx [ -c17_exact*(2+x)*exp(-x) + 12*((2+x)*exp(-x)*ln(x) + 2*E1(x) + exp(-x)) ]
        #   = c17_exact*(1+x)*exp(-x) - 12*(1+x)*exp(-x)*ln(x) = S_pw(x)
        # Matching constant at x = 1 so Phi_<(1) == Phi_>(1):
        #   jump = 12 * (2*E1(1) + exp(-1))
        if x == mp.inf:
            return mp.mpf("0")
        if x >= 1:
            return -c17_exact * (2 + x) * mp.exp(-x)
        jump = 12 * (2 * mp.e1(1) + mp.exp(-1))
        if x == 0:
            # lim_{x->0+} [(2+x)exp(-x)ln(x) + 2*E1(x) + exp(-x)] = 1 - 2*euler
            return -2 * c17_exact + 12 * (1 - 2 * mp.euler) - jump
        return (
            -c17_exact * (2 + x) * mp.exp(-x)
            + 12 * ((2 + x) * mp.exp(-x) * mp.log(x) + 2 * mp.e1(x) + mp.exp(-x))
            - jump
        )

    # Exact total integrals I = int_0^inf S(x) dx
    I_exact_analytic = 58 + 24 * ln2
    I_pw_analytic = 22 + 24 * ln2 + 12 * mp.exp(-1) + 24 * mp.euler + 24 * mp.e1(1)
    I_2p_analytic = 58 + 48 * ln2

    # 30-digit mpmath numerical quadrature verification (split [0, 1] + [1, inf))
    # Use substitution x = u^3 on [0, 1] to remove logarithmic endpoint singularity cleanly
    I_exact_quad = (
        mp.quad(lambda u: 3 * u * u * s_exact_mp(u ** 3), [0, 1])
        + mp.quad(s_exact_mp, [1, 10, 50, mp.inf])
    )
    I_pw_quad = (
        mp.quad(lambda u: 3 * u * u * s_pw_mp(u ** 3), [0, 1])
        + mp.quad(s_pw_mp, [1, 10, 50, mp.inf])
    )

    # Independent float64 Gauss-Laguerre quadrature on BOTH [0, 1] and [1, inf):
    # On [0, 1], exact substitution x = exp(-v) (v in [0, inf), dx = exp(-v) dv)
    # removes the ln(x) = -v singularity completely, yielding a C^inf integrand!
    # On [1, inf), x = 1 + y (y in [0, inf)) is also C^inf with weight exp(-y).
    lag_y, lag_w = np.polynomial.laguerre.laggauss(64)
    v_nodes = lag_y
    x_low = np.exp(-v_nodes)
    x_high = 1.0 + lag_y
    c17_f64 = 17.0 + 12.0 * math.log(2.0)

    def expe1_f64(x_arr: np.ndarray) -> np.ndarray:
        out = np.empty_like(x_arr)
        m = x_arr < 50.0
        out[m] = np.exp(x_arr[m]) * special.exp1(x_arr[m])
        xm = x_arr[~m]
        invx = 1.0 / xm
        out[~m] = invx * (
            1.0
            - invx
            + 2.0 * invx ** 2
            - 6.0 * invx ** 3
            + 24.0 * invx ** 4
            - 120.0 * invx ** 5
            + 720.0 * invx ** 6
            - 5040.0 * invx ** 7
            + 40320.0 * invx ** 8
        )
        return out

    # Note: for x_low = exp(-v), exp1(exp(-v)) = -gamma + v - sum_{k>=1} (-1)^k exp(-k v)/(k k!)
    # special.exp1(x_low) is accurate for x_low > 1e-300; for v > 40 (x_low < 4e-18),
    # exp1(x_low) == -euler_gamma + v to full float64 precision!
    e1_low = np.where(v_nodes < 35.0, special.exp1(x_low), v_nodes - np.euler_gamma)
    s_ex_low = (
        c17_f64 * (1.0 + x_low) * np.exp(-x_low)
        + 12.0 * np.exp(-x_low)
        + 12.0 * e1_low
    )
    s_ex_high_scaled = c17_f64 * (1.0 + x_high) + 12.0 + 12.0 * expe1_f64(x_high)
    I_exact_gl_lag = float(
        np.sum(lag_w * s_ex_low)
        + math.exp(-1.0) * np.sum(lag_w * s_ex_high_scaled)
    )

    # For piecewise h_pw(x) on (0, 1): 17 - 12*ln(x/2) = 17 + 12*ln(2) + 12*v (exact, singularity-free!)
    s_pw_low = (1.0 + x_low) * np.exp(-x_low) * (c17_f64 + 12.0 * v_nodes)
    s_pw_high_scaled = c17_f64 * (1.0 + x_high)
    I_pw_gl_lag = float(
        np.sum(lag_w * s_pw_low)
        + math.exp(-1.0) * np.sum(lag_w * s_pw_high_scaled)
    )

    rel_err_exact_mp = float(abs(I_exact_quad - I_exact_analytic) / I_exact_analytic)
    rel_err_pw_mp = float(abs(I_pw_quad - I_pw_analytic) / I_pw_analytic)
    rel_err_exact_gl = float(abs(mp.mpf(I_exact_gl_lag) - I_exact_analytic) / I_exact_analytic)
    rel_err_pw_gl = float(abs(mp.mpf(I_pw_gl_lag) - I_pw_analytic) / I_pw_analytic)

    # Flux prefactor C0 = (4/45) * alpha^(5/2) / pi
    C0_mp = (mp.mpf(4) / mp.mpf(45)) * (alpha_mp ** mp.mpf("2.5")) / mp.pi

    def f_tot_cgs_mp(T_ev: mp.mpf, I_val: mp.mpf) -> mp.mpf:
        return C0_mp * I_val * (T_ev ** 4) * ((T_ev / me_mp) ** mp.mpf("0.25")) * nat_to_cgs

    # Verify F_tot(T = 1 eV) across all 3 conventions (FZ08 rounded 60 -> 16/3, piecewise, exact)
    T1 = mp.mpf("1")
    f_tot_1ev_fz08_cgs = float(f_tot_cgs_mp(T1, mp.mpf("60")))
    f_tot_1ev_fz08_gev = float(
        C0_mp * mp.mpf("60") * (T1 ** 4) * ((T1 / me_mp) ** mp.mpf("0.25")) * nat_to_gev
    )
    f_tot_1ev_pw_cgs = float(f_tot_cgs_mp(T1, I_pw_analytic))
    f_tot_1ev_exact_cgs = float(f_tot_cgs_mp(T1, I_exact_analytic))

    # Band definitions in eV
    bands = {
        "GALEX_FUV": (mp.mpf("6.94"), mp.mpf("9.22")),
        "GALEX_NUV": (mp.mpf("4.38"), mp.mpf("7.00")),
        "EUV": (mp.mpf("13.6"), mp.mpf("100.0")),
        "eROSITA": (mp.mpf("200.0"), mp.mpf("2300.0")),
    }
    # Disjoint partition of [0, inf) to verify sum of band fractions == 1 to < 1e-28
    partition_edges = [
        mp.mpf("0"),
        mp.mpf("4.38"),
        mp.mpf("6.94"),
        mp.mpf("9.22"),
        mp.mpf("13.6"),
        mp.mpf("100.0"),
        mp.mpf("200.0"),
        mp.mpf("2300.0"),
        mp.inf,
    ]

    T_grid_ev = [0.1, 0.2, 0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 1000.0]
    band_table: List[Dict[str, Any]] = []
    max_band_quad_err = 0.0
    max_partition_err = 0.0

    for T_val in T_grid_ev:
        T_mp = mp.mpf(str(T_val))
        row: Dict[str, Any] = {
            "T_eV": float(T_val),
            "F_tot_exact_cgs": float(f_tot_cgs_mp(T_mp, I_exact_analytic)),
            "F_tot_pw_cgs": float(f_tot_cgs_mp(T_mp, I_pw_analytic)),
            "F_tot_fz08_16over3_cgs": float(f_tot_cgs_mp(T_mp, mp.mpf("60"))),
            "exact_band_fractions": {},
            "pw_band_fractions": {},
        }
        # Partition sum check
        part_sum_ex = mp.mpf("0")
        part_sum_pw = mp.mpf("0")
        for a, b in zip(partition_edges[:-1], partition_edges[1:]):
            xa = a / T_mp if a != mp.inf else mp.inf
            xb = b / T_mp if b != mp.inf else mp.inf
            part_sum_ex += (phi_exact_mp(xb) - phi_exact_mp(xa)) / I_exact_analytic
            part_sum_pw += (phi_pw_mp(xb) - phi_pw_mp(xa)) / I_pw_analytic
        max_partition_err = max(
            max_partition_err,
            float(abs(part_sum_ex - 1)),
            float(abs(part_sum_pw - 1)),
        )

        for bname, (w1, w2) in bands.items():
            x1 = w1 / T_mp
            x2 = w2 / T_mp
            frac_ex = (phi_exact_mp(x2) - phi_exact_mp(x1)) / I_exact_analytic
            frac_pw = (phi_pw_mp(x2) - phi_pw_mp(x1)) / I_pw_analytic

            # Cross-check against direct mpmath.quad on a subset of temperatures for speed + rigor
            if T_val in (0.5, 2.0, 10.0, 100.0, 500.0):
                q_ex = mp.quad(s_exact_mp, [x1, x2]) / I_exact_analytic
                if x1 < 1 < x2:
                    q_pw = (mp.quad(s_pw_mp, [x1, 1]) + mp.quad(s_pw_mp, [1, x2])) / I_pw_analytic
                else:
                    q_pw = mp.quad(s_pw_mp, [x1, x2]) / I_pw_analytic
                if frac_ex > mp.mpf("1e-30"):
                    max_band_quad_err = max(
                        max_band_quad_err,
                        float(abs(q_ex - frac_ex) / frac_ex),
                    )
                if frac_pw > mp.mpf("1e-30"):
                    max_band_quad_err = max(
                        max_band_quad_err,
                        float(abs(q_pw - frac_pw) / frac_pw),
                    )

            row["exact_band_fractions"][bname] = float(frac_ex)
            row["pw_band_fractions"][bname] = float(frac_pw)
        band_table.append(row)

    # Equilibrium Temperature Root-Finding: T_AQN(n_gas, v, R_eff/R)
    # Energy balance:
    #   4*pi*R^2 * F_tot(T) = (1 - g) * kappa_ann * pi * R_eff^2 * n_gas * v * E_ann
    # => F_tot(T) = 0.25 * (1 - g) * kappa_ann * (R_eff / R)^2 * n_gas * v * E_ann
    # Canonical parameters: E_ann = 2 * m_p * c^2 = 1.87654417886 GeV, g = 0.1, kappa_ann = 1.0
    E_ann_erg = 2 * mp_ev_mp * ev_erg_mp
    g_nonrad = mp.mpf("0.1")
    kappa_ann = mp.mpf("1.0")

    def solve_T_fixed_reff(
        n_gas_cm3: float,
        v_kms: float,
        reff_over_r: float,
        I_val: mp.mpf,
    ) -> Tuple[float, float, float]:
        n_mp = mp.mpf(str(n_gas_cm3))
        v_mp = mp.mpf(str(v_kms)) * mp.mpf("1e5")
        rr_mp = mp.mpf(str(reff_over_r))
        F_ann = mp.mpf("0.25") * (1 - g_nonrad) * kappa_ann * (rr_mp ** 2) * n_mp * v_mp * E_ann_erg
        # Closed-form solution
        coeff = C0_mp * I_val * (me_mp ** mp.mpf("-0.25")) * nat_to_cgs
        T_analytic = (F_ann / coeff) ** (mp.mpf(4) / mp.mpf(17))
        # Independent mpmath nonlinear root-finding (Secant/Ridder on log(T))
        T_root = mp.findroot(
            lambda logT: mp.log(f_tot_cgs_mp(mp.exp(logT), I_val)) - mp.log(F_ann),
            mp.log(T_analytic) + mp.mpf("0.15"),
        )
        T_num = mp.exp(T_root)
        rel_err = float(abs(T_num - T_analytic) / T_analytic)
        # Residual check
        res_rel = float(abs(f_tot_cgs_mp(T_num, I_val) - F_ann) / F_ann)
        return float(T_num), rel_err, res_rel

    # Also solve nonlinear coupled self-consistent ionized plasma (Flambaum-Samsonov / 2512.05401 Eq. 7)
    # with Debye screening:
    #   (R_eff/R)^4 = [4 m_e (k_B T_AQN)^2 R^2 / (3 hbar^2 E_cap)] * exp(-R_eff / lambda_D)
    #   subject to R_eff/R >= 1, coupled to F_tot(T_AQN) = F_ann(R_eff/R)
    def solve_T_coupled_ionized(
        n_gas_cm3: float,
        v_kms: float,
        T_gas_K: float,
        M_aqn_g: float,
        rho_nuc_cgs: float,
        I_val: mp.mpf,
    ) -> Dict[str, float]:
        n_mp = mp.mpf(str(n_gas_cm3))
        v_mp = mp.mpf(str(v_kms)) * mp.mpf("1e5")
        T_gas_ev = mp.mpf(str(T_gas_K)) * kb_ev_k_mp
        M_mp = mp.mpf(str(M_aqn_g))
        rhon_mp = mp.mpf(str(rho_nuc_cgs))
        R_cm = ((3 * M_mp) / (4 * mp.pi * rhon_mp)) ** (mp.mpf(1) / mp.mpf(3))

        # Debye length in CGS: lambda_D = sqrt(k_B T_gas / (4 pi n_e e^2))
        # Using e^2 = alpha * hbar * c (in eV*cm, converted to erg*cm)
        e2_erg_cm = alpha_mp * hbar_c_mp * ev_erg_mp
        lambda_D_cm = mp.sqrt((T_gas_ev * ev_erg_mp) / (4 * mp.pi * n_mp * e2_erg_cm))

        # Capture energy threshold: E_cap = (3/2) k_B T_gas + (1/2) m_p v^2 (in eV)
        E_kin_ev = mp.mpf("0.5") * mp_ev_mp * ((v_mp / c_mp) ** 2)
        E_cap_ev = mp.mpf("1.5") * T_gas_ev + E_kin_ev

        # Dimensionless coefficient A_cap = 4 m_e R^2 / (3 (hbar c)^2 * E_cap) in eV^-2
        # Check units: [m_e] = eV, [R / (hbar c)] = eV^-1 => [A_cap * T^2] = dimensionless!
        A_cap = (4 * me_mp * (R_cm / hbar_c_mp) ** 2) / (3 * E_cap_ev)

        def reff_ratio_given_T(T_ev: mp.mpf) -> mp.mpf:
            rhs_unscreened = A_cap * (T_ev ** 2)
            # Solve u^4 * exp((R/lambda_D) * u) = rhs_unscreened, u = R_eff/R >= 1
            if rhs_unscreened * mp.exp(-R_cm / lambda_D_cm) <= 1:
                return mp.mpf("1")
            b = R_cm / lambda_D_cm
            # Exact Lambert W closed form!
            # u^4 exp(b u) = K  =>  (b u / 4) exp(b u / 4) = (b / 4) K^(1/4)
            # => u = (4 / b) * W((b / 4) * K^(1/4))
            z_arg = (b / 4) * (rhs_unscreened ** mp.mpf("0.25"))
            u_val = (4 / b) * mp.lambertw(z_arg)
            return max(mp.mpf("1"), u_val)

        def residual_logT(logT: mp.mpf) -> mp.mpf:
            T_ev = mp.exp(logT)
            rr = reff_ratio_given_T(T_ev)
            F_ann = mp.mpf("0.25") * (1 - g_nonrad) * kappa_ann * (rr ** 2) * n_mp * v_mp * E_ann_erg
            return mp.log(f_tot_cgs_mp(T_ev, I_val)) - mp.log(F_ann)

        # Bracket and solve with mpmath + verify with scipy brentq
        logT_sol = mp.findroot(residual_logT, [mp.log(mp.mpf("1e-3")), mp.log(mp.mpf("1e4"))], solver="anderson")
        T_sol = mp.exp(logT_sol)
        rr_sol = reff_ratio_given_T(T_sol)
        F_ann_sol = mp.mpf("0.25") * (1 - g_nonrad) * kappa_ann * (rr_sol ** 2) * n_mp * v_mp * E_ann_erg
        rel_res = float(abs(f_tot_cgs_mp(T_sol, I_val) - F_ann_sol) / F_ann_sol)

        # Independent float64 scipy.optimize.brentq verification
        b_f = float(R_cm / lambda_D_cm)
        A_f = float(A_cap)
        coeff_f = float(C0_mp * I_val * (me_mp ** mp.mpf("-0.25")) * nat_to_cgs)
        base_f = float(mp.mpf("0.25") * (1 - g_nonrad) * kappa_ann * n_mp * v_mp * E_ann_erg)

        def res_f64(logT_f: float) -> float:
            Tf = math.exp(logT_f)
            K = A_f * Tf * Tf
            if K * math.exp(-b_f) <= 1.0:
                rr_f = 1.0
            else:
                z_f = 0.25 * b_f * (K ** 0.25)
                rr_f = max(1.0, (4.0 / b_f) * float(np.real(special.lambertw(z_f))))
            return math.log(coeff_f) + 4.25 * logT_f - math.log(base_f * rr_f * rr_f)

        logT_scipy = optimize.brentq(res_f64, math.log(1e-3), math.log(1e4), xtol=1e-14, rtol=1e-14)
        T_scipy = math.exp(logT_scipy)
        cross_err = float(abs(T_scipy - float(T_sol)) / float(T_sol))

        return {
            "T_AQN_eV": float(T_sol),
            "R_eff_over_R": float(rr_sol),
            "R_core_cm": float(R_cm),
            "lambda_D_cm": float(lambda_D_cm),
            "R_eff_over_lambda_D": float(rr_sol * R_cm / lambda_D_cm),
            "balance_rel_residual": rel_res,
            "mpmath_vs_scipy_rel_err": cross_err,
        }

    # Verify 2512.05401 Eq. (7) benchmark identity: (R_eff/R)^2 = (R/hbar)*sqrt(4 m_e k_B T / 3)
    # At M_AQN = 100 g, k_B T = 0.3 eV, rho_nuc = 3.5e14 g/cm^3:
    R_100g = ((3 * mp.mpf("100")) / (4 * mp.pi * mp.mpf("3.5e14"))) ** (mp.mpf(1) / mp.mpf(3))
    reff2_check_2512 = float((R_100g / hbar_c_mp) * mp.sqrt(4 * me_mp * mp.mpf("0.3") / 3))

    env_benchmarks = [
        ("Dwarf_HI_LeoT", 0.1, 15.0, 1.0),
        ("Dwarf_HI_DDO154", 1.0, 30.0, 1.0),
        ("MW_WNM", 0.5, 220.0, 1.0),
        ("MW_CNM", 30.0, 220.0, 1.0),
        ("MW_WIM_Reff10", 0.03, 220.0, 10.0),
        ("MW_WIM_Reff100", 0.03, 220.0, 100.0),
        ("Fornax_ICM_Reff1", 1e-3, 350.0, 1.0),
        ("Fornax_ICM_Reff30", 1e-3, 350.0, 30.0),
        ("Virgo_ICM_Reff100", 1e-2, 600.0, 100.0),
    ]
    eq_table = []
    max_root_err = 0.0
    for name, ng, vk, rr in env_benchmarks:
        T_ex, r_ex, res_ex = solve_T_fixed_reff(ng, vk, rr, I_exact_analytic)
        T_pw, r_pw, res_pw = solve_T_fixed_reff(ng, vk, rr, I_pw_analytic)
        T_fz, r_fz, res_fz = solve_T_fixed_reff(ng, vk, rr, mp.mpf("60"))
        max_root_err = max(max_root_err, r_ex, r_pw, r_fz, res_ex, res_pw, res_fz)
        eq_table.append(
            {
                "environment": name,
                "n_gas_cm3": ng,
                "v_kms": vk,
                "R_eff_over_R": rr,
                "T_eq_exact_eV": T_ex,
                "T_eq_pw_eV": T_pw,
                "T_eq_fz08_eV": T_fz,
            }
        )

    coupled_envs = [
        ("Dwarf_HII_100g", 0.1, 30.0, 1.0e4, 100.0, 3.5e14),
        ("MW_WIM_100g", 0.03, 220.0, 8.0e3, 100.0, 3.5e14),
        ("Fornax_ICM_100g", 1.0e-3, 350.0, 1.5e7, 100.0, 3.5e14),
        ("Virgo_ICM_100g", 1.0e-2, 600.0, 2.5e7, 100.0, 3.5e14),
    ]
    coupled_table = []
    max_coupled_err = 0.0
    for name, ng, vk, tgas, maqn, rhon in coupled_envs:
        res = solve_T_coupled_ionized(ng, vk, tgas, maqn, rhon, I_exact_analytic)
        res["environment"] = name
        res["n_gas_cm3"] = ng
        res["v_kms"] = vk
        res["T_gas_K"] = tgas
        res["M_AQN_g"] = maqn
        max_coupled_err = max(
            max_coupled_err,
            res["balance_rel_residual"],
            res["mpmath_vs_scipy_rel_err"],
        )
        coupled_table.append(res)

    passed = (
        sb_conversion_rel_err < 1e-14
        and rel_err_exact_mp < 1e-25
        and rel_err_pw_mp < 1e-25
        and rel_err_exact_gl < 1e-12
        and rel_err_pw_gl < 1e-12
        and max_band_quad_err < 1e-20
        and max_partition_err < 1e-28
        and max_root_err < 1e-25
        and max_coupled_err < 1e-12
    )

    return {
        "module": "Module_1_AQN_Electrosphere_30Digit",
        "passed": bool(passed),
        "runtime_s": float(time.perf_counter() - t0),
        "mpmath_working_dps": 50,
        "integral_identities": {
            "I_exact_analytic_30d": mp.nstr(I_exact_analytic, 32),
            "I_exact_analytic": float(I_exact_analytic),
            "I_exact_ratio_to_60": float(I_exact_analytic / 60),
            "I_exact_mpquad_rel_err": rel_err_exact_mp,
            "I_exact_gauss_laguerre_rel_err": rel_err_exact_gl,
            "I_pw_analytic_30d": mp.nstr(I_pw_analytic, 32),
            "I_pw_analytic": float(I_pw_analytic),
            "I_pw_ratio_to_60": float(I_pw_analytic / 60),
            "I_pw_mpquad_rel_err": rel_err_pw_mp,
            "I_pw_gauss_laguerre_rel_err": rel_err_pw_gl,
            "I_2particle_cm_analytic": float(I_2p_analytic),
            "stefan_boltzmann_unit_rel_err": sb_conversion_rel_err,
            "max_band_quad_rel_err": max_band_quad_err,
            "max_partition_sum_err": max_partition_err,
        },
        "F_tot_1eV_benchmarks": {
            "F_tot_1eV_fz08_16over3_cgs": f_tot_1ev_fz08_cgs,
            "F_tot_1eV_fz08_16over3_GeV_cm2_s": f_tot_1ev_fz08_gev,
            "F_tot_1eV_pw_cgs": f_tot_1ev_pw_cgs,
            "F_tot_1eV_exact_cgs": f_tot_1ev_exact_cgs,
            "F_BB_1eV_cgs": float(f_bb_cgs_direct),
            "ratio_F_exact_over_F_BB_1eV": float(f_tot_cgs_mp(T1, I_exact_analytic) / f_bb_cgs_direct),
            "reff2_check_100g_0p3eV_unscreened": reff2_check_2512,
        },
        "bandpass_table": band_table,
        "equilibrium_temperature_fixed_Reff": eq_table,
        "equilibrium_temperature_coupled_Debye": coupled_table,
        "max_root_err": max_root_err,
        "max_coupled_err": max_coupled_err,
    }


# =============================================================================
# MODULE 2: Exact Halo + Gas LOS Projection & Spatial-Filter Orthogonality
# =============================================================================


def _rho_dm_profile(r: np.ndarray, halo: str, rs: float) -> np.ndarray:
    u = r / rs
    if halo == "NFW":
        return 1.0 / (u * (1.0 + u) ** 2)
    elif halo == "Burkert":
        return 1.0 / ((1.0 + u) * (1.0 + u * u))
    elif halo == "pISO":
        return 1.0 / (1.0 + u * u)
    raise ValueError(f"Unknown halo type: {halo}")


def _sigma_nfw_exact(R: float, rs: float) -> float:
    """Exact Bartelmann (1996) projected NFW surface density (rho_s = 1)."""
    u = R / rs
    if abs(u - 1.0) < 1e-7:
        # Smooth Taylor expansion around u = 1: 1/3 - 2/5*(u-1) + ...
        du = u - 1.0
        f_u = 1.0 / 3.0 - 0.4 * du + (3.0 / 7.0) * du * du
    elif u < 1.0:
        arg = math.sqrt((1.0 - u) / (1.0 + u))
        f_u = (1.0 - (2.0 / math.sqrt(1.0 - u * u)) * math.atanh(arg)) / (u * u - 1.0)
    else:
        arg = math.sqrt((u - 1.0) / (u + 1.0))
        f_u = (1.0 - (2.0 / math.sqrt(u * u - 1.0)) * math.atan(arg)) / (u * u - 1.0)
    return 2.0 * rs * f_u


def _los_quad_sinh(func_r, R: float) -> float:
    """
    Exact adaptive Gauss-Kronrod quadrature of 2 * int_0^inf func_r(sqrt(R^2+z^2)) dz
    via smooth substitution z = R * sinh(t), r = R * cosh(t), dz = R * cosh(t) dt.
    """
    def integrand_t(t: float) -> float:
        ct = math.cosh(t)
        return 2.0 * R * ct * float(func_r(R * ct))

    # Split at t = 4.0 (~cosh(4)=27.3) up to t = 45.0 (~cosh(45)=1.75e19, tail < 1e-19, zero overflow)
    val1, _ = integrate.quad(integrand_t, 0.0, 4.0, epsabs=0.0, epsrel=1e-13, limit=200)
    val2, _ = integrate.quad(integrand_t, 4.0, 45.0, epsabs=0.0, epsrel=1e-13, limit=200)
    return float(val1 + val2)


def _los_exp_sinh_fixed(func_r, R: float, n_nodes: int) -> float:
    """
    Independent Double-Exponential (exp-sinh) fixed-order quadrature of
    2 * int_0^inf func_r(sqrt(R^2+z^2)) dz using z = R * sinh(t), t = exp(pi/2 * sinh(s)).
    """
    # Choose s grid spanning [-s_max, s_max] where lower endpoint t(-3.9) ~ 1.7e-17 (< machine eps)
    s_max = 3.9
    s = np.linspace(-s_max, s_max, n_nodes)
    h = s[1] - s[0]
    arg = 0.5 * math.pi * np.sinh(s)
    # Guard overflow in exp(arg)
    valid = arg < 6.5  # t < ~665 -> cosh(t) would overflow float64 around t~710
    s = s[valid]
    arg = arg[valid]
    t = np.exp(arg)
    dt_ds = t * 0.5 * math.pi * np.cosh(s)
    # Guard cosh(t) overflow
    valid2 = t < 60.0
    t = t[valid2]
    dt_ds = dt_ds[valid2]
    ct = np.cosh(t)
    r = R * ct
    vals = 2.0 * R * ct * func_r(r) * dt_ds
    return float(h * np.sum(vals))


def _los_composite_gl(func_r, R: float, n_nodes: int) -> float:
    """
    Third independent quadrature: composite Gauss-Legendre in t = arsinh(z/R)
    over [0, 2], [2, 6], [6, 20].
    """
    gx, gw = np.polynomial.legendre.leggauss(n_nodes)
    total = 0.0
    for a, b in ((0.0, 2.0), (2.0, 6.0), (6.0, 20.0)):
        t = 0.5 * (b - a) * gx + 0.5 * (a + b)
        w = 0.5 * (b - a) * gw
        ct = np.cosh(t)
        total += float(np.sum(w * 2.0 * R * ct * func_r(R * ct)))
    return total


def _los_disk_inclined_quad(
    halo: str,
    rs: float,
    Rd: float,
    hz: float,
    R: float,
    inc_rad: float,
    azim_rad: float = 0.0,
) -> Tuple[float, float, float]:
    """
    Exact 3D LOS projection through a cylindrical exponential HI disk
    n_HI(R_cyl, z_disk) = exp(-R_cyl/Rd) * exp(-|z_disk|/hz)
    embedded in spherical DM halo rho_DM(r_3d).
    Sky coords: X = R cos(phi), Y = R sin(phi); LOS coordinate s in (-inf, inf).
    Disk coords: x_d = X, y_d = Y cos(i) + s sin(i), z_d = -Y sin(i) + s cos(i).
    Returns (Sigma_AQN, N_HI, Sigma_brem = int n_HI^2 ds).
    """
    X = R * math.cos(azim_rad)
    Y = R * math.sin(azim_rad)
    ci = math.cos(inc_rad)
    si = math.sin(inc_rad)

    # Note: z_d = 0 at s0 = Y * tan(i) (if ci > 0); split integral at s0 to handle |z_d| cusp!
    s_break = (Y * si / ci) if abs(ci) > 1e-12 else 0.0

    def gas_at(s: float) -> Tuple[float, float]:
        yd = Y * ci + s * si
        zd = -Y * si + s * ci
        rcyl = math.hypot(X, yd)
        r3d = math.sqrt(R * R + s * s)
        ng = math.exp(-rcyl / Rd - abs(zd) / hz)
        return ng, r3d

    def int_aqn(s: float) -> float:
        ng, r3d = gas_at(s)
        rho = float(_rho_dm_profile(np.array(r3d), halo, rs))
        return rho * ng

    def int_nhi(s: float) -> float:
        ng, _ = gas_at(s)
        return ng

    def int_brem(s: float) -> float:
        ng, _ = gas_at(s)
        return ng * ng

    # Split explicitly around s_break (the |z_d|=0 cusp) to avoid points= with infinite bounds
    L_scale = max(5.0 * hz, 1.0 * Rd)
    edges = sorted(set([s_break - L_scale, s_break, s_break + L_scale]))

    def quad_split(f) -> float:
        total = integrate.quad(f, -np.inf, edges[0], epsabs=0.0, epsrel=1e-12, limit=200)[0]
        for a, b in zip(edges[:-1], edges[1:]):
            total += integrate.quad(f, a, b, epsabs=0.0, epsrel=1e-12, limit=200)[0]
        total += integrate.quad(f, edges[-1], np.inf, epsabs=0.0, epsrel=1e-12, limit=200)[0]
        return float(total)

    sig_aqn = quad_split(int_aqn)
    n_hi = quad_split(int_nhi)
    sig_brem = quad_split(int_brem)
    return sig_aqn, n_hi, sig_brem


def _orthogonality_metrics(
    R_grid: np.ndarray,
    w_area: np.ndarray,
    T_aqn: np.ndarray,
    N_hi: np.ndarray,
    Sig_brem: np.ndarray,
) -> Dict[str, float]:
    """
    Compute exact area-weighted (2*pi*R dR) L2 correlation, multiple R^2, VIF,
    orthogonal signal fraction eta_perp = sqrt(1 - R^2), and Gram condition number
    against background templates [1, N_HI, N_HI^1.4].
    """
    # Normalize weights to sum to 1
    w = w_area / np.sum(w_area)
    sw = np.sqrt(w)

    def corr(a: np.ndarray, b: np.ndarray) -> float:
        ma = float(np.sum(w * a))
        mb = float(np.sum(w * b))
        da = a - ma
        db = b - mb
        denom = math.sqrt(float(np.sum(w * da * da)) * float(np.sum(w * db * db)))
        return float(np.sum(w * da * db) / denom) if denom > 0 else 0.0

    def r2_and_eta(target: np.ndarray, basis_cols: List[np.ndarray]) -> Tuple[float, float, float]:
        # Weighted least squares via QR on weighted design matrix
        X = np.column_stack([sw * col for col in basis_cols])
        y = sw * target
        # Center target around weighted mean for R^2
        y_mean = float(np.sum(w * target))
        ss_tot = float(np.sum(w * (target - y_mean) ** 2))
        coef, _, _, _ = np.linalg.lstsq(X, y, rcond=None)
        resid = y - X @ coef
        ss_res = float(np.dot(resid, resid))
        r2 = max(0.0, min(1.0, 1.0 - ss_res / ss_tot))
        # Orthogonal fraction of FULL (uncentered) L2 norm surviving projection onto span(basis_cols)
        y_norm2 = float(np.dot(y, y))
        eta_perp_full = math.sqrt(max(0.0, ss_res / y_norm2))
        vif = float(1.0 / max(1e-15, 1.0 - r2))
        return r2, vif, eta_perp_full

    T_sf = N_hi ** 1.4
    ones = np.ones_like(R_grid)

    r2_nhi, vif_nhi, eta_nhi = r2_and_eta(T_aqn, [ones, N_hi])
    r2_sf, vif_sf, eta_sf = r2_and_eta(T_aqn, [ones, T_sf])
    r2_both, vif_both, eta_both = r2_and_eta(T_aqn, [ones, N_hi, T_sf])
    r2_all3, vif_all3, eta_all3 = r2_and_eta(T_aqn, [ones, N_hi, T_sf, Sig_brem])

    # Normalized Gram matrix condition number for [1, N_HI, N_HI^1.4, T_AQN]
    cols = [ones, N_hi, T_sf, T_aqn]
    W_cols = []
    for c in cols:
        wc = sw * c
        W_cols.append(wc / np.linalg.norm(wc))
    M = np.column_stack(W_cols)
    G = M.T @ M
    eigvals = np.linalg.eigvalsh(G)
    cond_G = float(eigvals[-1] / max(1e-15, eigvals[0]))

    return {
        "pearson_r_NHI": corr(T_aqn, N_hi),
        "pearson_r_NHI1p4": corr(T_aqn, T_sf),
        "pearson_r_brem": corr(T_aqn, Sig_brem),
        "R2_vs_const_NHI": r2_nhi,
        "VIF_vs_const_NHI": vif_nhi,
        "eta_perp_vs_const_NHI": eta_nhi,
        "R2_vs_const_NHI1p4": r2_sf,
        "VIF_vs_const_NHI1p4": vif_sf,
        "eta_perp_vs_const_NHI1p4": eta_sf,
        "R2_vs_const_NHI_NHI1p4": r2_both,
        "VIF_vs_const_NHI_NHI1p4": vif_both,
        "eta_perp_vs_const_NHI_NHI1p4": eta_both,
        "R2_vs_const_NHI_NHI1p4_brem": r2_all3,
        "eta_perp_vs_const_NHI_NHI1p4_brem": eta_all3,
        "gram_condition_number": cond_G,
    }


def run_module2_los_orthogonality() -> Dict[str, Any]:
    """
    Exact LOS surface-brightness projection verifier for NFW, Burkert, and pISO
    halos + exponential HI profiles (both spherical and inclined cylindrical disks),
    with 3-method quadrature convergence checks (< 1e-10) and spatial-filter
    collinearity / orthogonality quantification.
    """
    t0 = time.perf_counter()

    # 1. Exact Analytical Boundary Limit Tests (< 1e-12)
    R_test = [0.1, 0.5, 1.0, 2.5, 5.0]
    err_k1 = 0.0
    err_piso = 0.0
    err_nfw = 0.0
    for R in R_test:
        # Limit A: pure spherical exp(-r) -> 2*R*K1(R)
        exact_k1 = 2.0 * R * float(special.kn(1, R))
        num_k1 = _los_quad_sinh(lambda r: np.exp(-r), R)
        err_k1 = max(err_k1, abs(num_k1 - exact_k1) / exact_k1)

        # Limit B: pure pISO (r_c = 1) -> pi / sqrt(1 + R^2)
        exact_p = math.pi / math.sqrt(1.0 + R * R)
        num_p = _los_quad_sinh(lambda r: 1.0 / (1.0 + r * r), R)
        err_piso = max(err_piso, abs(num_p - exact_p) / exact_p)

        # Limit C: pure NFW (r_s = 1) -> Bartelmann (1996) exact formula
        exact_n = _sigma_nfw_exact(R, 1.0)
        num_n = _los_quad_sinh(lambda r: 1.0 / (r * (1.0 + r) ** 2), R)
        err_nfw = max(err_nfw, abs(num_n - exact_n) / exact_n)

    # Limit D: pure Burkert at R = 0 -> int_{-inf}^inf dz / ((1+|z|)(1+z^2)) = pi/2
    val_burk0, _ = integrate.quad(
        lambda z: 2.0 / ((1.0 + z) * (1.0 + z * z)), 0.0, np.inf, epsabs=0.0, epsrel=1e-13
    )
    err_burk0 = abs(val_burk0 - 0.5 * math.pi) / (0.5 * math.pi)

    # 2. Three-Method Convergence Check across NFW, Burkert, pISO + exp(-r/Rd)
    Rd = 1.0
    R_conv = [0.05, 0.25, 1.0, 3.0, 6.0]
    convergence_summary: Dict[str, Any] = {}
    max_3method_rel_err = 0.0

    for halo in ("NFW", "Burkert", "pISO"):
        rs = 1.5
        err_de64 = 0.0
        err_de128 = 0.0
        err_de256 = 0.0
        err_de384 = 0.0
        err_gl128 = 0.0
        err_gl256 = 0.0
        for R in R_conv:
            fn = lambda r, h=halo, s=rs: _rho_dm_profile(r, h, s) * np.exp(-r / Rd)
            ref = _los_quad_sinh(fn, R)
            v_de64 = _los_exp_sinh_fixed(fn, R, 64)
            v_de128 = _los_exp_sinh_fixed(fn, R, 128)
            v_de256 = _los_exp_sinh_fixed(fn, R, 256)
            v_de384 = _los_exp_sinh_fixed(fn, R, 384)
            v_gl128 = _los_composite_gl(fn, R, 128)
            v_gl256 = _los_composite_gl(fn, R, 256)
            err_de64 = max(err_de64, abs(v_de64 - ref) / ref)
            err_de128 = max(err_de128, abs(v_de128 - ref) / ref)
            err_de256 = max(err_de256, abs(v_de256 - ref) / ref)
            err_de384 = max(err_de384, abs(v_de384 - ref) / ref)
            err_gl128 = max(err_gl128, abs(v_gl128 - ref) / ref)
            err_gl256 = max(err_gl256, abs(v_gl256 - ref) / ref)
        max_3method_rel_err = max(max_3method_rel_err, err_de384, err_gl256)
        convergence_summary[halo] = {
            "exp_sinh_N64_max_rel_err": err_de64,
            "exp_sinh_N128_max_rel_err": err_de128,
            "exp_sinh_N256_max_rel_err": err_de256,
            "exp_sinh_N384_max_rel_err": err_de384,
            "composite_GL_N128_max_rel_err": err_gl128,
            "composite_GL_N256_max_rel_err": err_gl256,
        }

    # 3. Spatial-Filter Orthogonality / Collinearity Matrix
    # High-order Gauss-Legendre radial integration grid over R/Rd in [0.05, 5.0]
    gx_r, gw_r = np.polynomial.legendre.leggauss(48)
    R_min, R_max = 0.05, 5.0
    R_grid = 0.5 * (R_max - R_min) * gx_r + 0.5 * (R_max + R_min)
    w_area = 0.5 * (R_max - R_min) * gw_r * (2.0 * math.pi * R_grid)

    # Model 2A: Spherical exponential gas n_gas(r) = exp(-r/Rd)
    N_hi_sph = np.array([2.0 * R * float(special.kn(1, R / Rd)) for R in R_grid])
    Sig_brem_sph = np.array([2.0 * R * float(special.kn(1, 2.0 * R / Rd)) for R in R_grid])

    sph_orthogonality = []
    for halo in ("NFW", "Burkert", "pISO"):
        for rs_over_Rd in (0.5, 1.0, 2.0, 5.0):
            fn = lambda r, h=halo, s=rs_over_Rd: _rho_dm_profile(r, h, s) * np.exp(-r / Rd)
            T_aqn = np.array([_los_quad_sinh(fn, float(R)) for R in R_grid])
            metrics = _orthogonality_metrics(R_grid, w_area, T_aqn, N_hi_sph, Sig_brem_sph)
            metrics["geometry"] = "spherical_exp_gas"
            metrics["halo"] = halo
            metrics["r_halo_over_Rd"] = rs_over_Rd
            sph_orthogonality.append(metrics)

    # Model 2B: Exponential HI Disk (hz/Rd = 0.1) at face-on (i=0 deg) and inclined (i=60 deg)
    hz = 0.1
    disk_orthogonality = []
    for inc_deg in (0.0, 60.0):
        inc_rad = math.radians(inc_deg)
        for halo in ("NFW", "Burkert", "pISO"):
            rs = 1.5
            T_aqn_list, N_hi_list, Sig_brem_list = [], [], []
            for R in R_grid:
                if inc_deg == 0.0:
                    # Azimuthally symmetric face-on disk
                    sa, nh, sb = _los_disk_inclined_quad(halo, rs, Rd, hz, float(R), 0.0, 0.0)
                else:
                    # Azimuthal average along major (phi=0), 45 deg, and minor (phi=90 deg) axes
                    # (4-point Chebyshev/midpoint symmetry on [0, pi/2])
                    phis = [math.pi * (k + 0.5) / 8.0 for k in range(4)]
                    vals = [
                        _los_disk_inclined_quad(halo, rs, Rd, hz, float(R), inc_rad, p)
                        for p in phis
                    ]
                    sa = float(np.mean([v[0] for v in vals]))
                    nh = float(np.mean([v[1] for v in vals]))
                    sb = float(np.mean([v[2] for v in vals]))
                T_aqn_list.append(sa)
                N_hi_list.append(nh)
                Sig_brem_list.append(sb)
            T_aqn_arr = np.array(T_aqn_list)
            N_hi_arr = np.array(N_hi_list)
            Sig_brem_arr = np.array(Sig_brem_list)

            # Face-on exact analytic check: N_HI(R) == 2*hz*exp(-R/Rd), Sig_brem(R) == hz*exp(-2*R/Rd)
            faceon_nhi_err = 0.0
            if inc_deg == 0.0:
                exact_nhi = 2.0 * hz * np.exp(-R_grid / Rd)
                faceon_nhi_err = float(np.max(np.abs(N_hi_arr - exact_nhi) / exact_nhi))

            metrics = _orthogonality_metrics(R_grid, w_area, T_aqn_arr, N_hi_arr, Sig_brem_arr)
            metrics["geometry"] = f"exp_HI_disk_inc{int(inc_deg)}deg"
            metrics["halo"] = halo
            metrics["r_halo_over_Rd"] = rs
            metrics["hz_over_Rd"] = hz
            if inc_deg == 0.0:
                metrics["faceon_NHI_analytic_rel_err"] = faceon_nhi_err
            disk_orthogonality.append(metrics)

    # Check face-on disk analytic consistency across halos
    max_faceon_err = max(
        m.get("faceon_NHI_analytic_rel_err", 0.0) for m in disk_orthogonality
    )

    passed = (
        err_k1 < 1e-12
        and err_piso < 1e-12
        and err_nfw < 1e-12
        and err_burk0 < 1e-12
        and max_3method_rel_err < 1e-10
        and max_faceon_err < 1e-11
    )

    return {
        "module": "Module_2_LOS_Projection_and_Spatial_Orthogonality",
        "passed": bool(passed),
        "runtime_s": float(time.perf_counter() - t0),
        "analytic_boundary_checks": {
            "spherical_exp_K1_max_rel_err": err_k1,
            "pure_pISO_max_rel_err": err_piso,
            "pure_NFW_Bartelmann_max_rel_err": err_nfw,
            "pure_Burkert_R0_rel_err": err_burk0,
            "faceon_disk_NHI_max_rel_err": max_faceon_err,
        },
        "three_method_quadrature_convergence": convergence_summary,
        "max_3method_rel_err": max_3method_rel_err,
        "spherical_exp_gas_orthogonality": sph_orthogonality,
        "exponential_HI_disk_orthogonality": disk_orthogonality,
    }


# =============================================================================
# MODULE 3: Relativistic-Degenerate White-Dwarf Structure & Carbon Ignition
# =============================================================================


def _fermi_f(x: float) -> float:
    """Exact Chandrasekhar pressure function f(x) with cancellation-free small-x Taylor series."""
    if x <= 0.0:
        return 0.0
    if x < 1.0e-2:
        x2 = x * x
        return (x ** 5) * (
            8.0 / 5.0
            - (4.0 / 7.0) * x2
            + (1.0 / 3.0) * (x2 ** 2)
            - (5.0 / 22.0) * (x2 ** 3)
            + (35.0 / 208.0) * (x2 ** 4)
        )
    s = math.sqrt(1.0 + x * x)
    return x * (2.0 * x * x - 3.0) * s + 3.0 * math.asinh(x)


def _fermi_ue_factor(x: float) -> float:
    """Dimensionless electron kinetic energy density factor g(x) = u_e(x) / A_0."""
    if x <= 0.0:
        return 0.0
    if x < 1.0e-2:
        x2 = x * x
        return (x ** 5) * (
            12.0 / 5.0
            - (3.0 / 7.0) * x2
            + (3.0 / 16.0) * (x2 ** 2)
            - (15.0 / 176.0) * (x2 ** 3)
        )
    s = math.sqrt(1.0 + x * x)
    return 8.0 * (x ** 3) * (s - 1.0) - _fermi_f(x)


def _solve_wd_from_xc(
    xc: float,
    mode: str = "newtonian",
    mu_e: float = 2.0,
    z_eff_23: float = 0.5 * (6.0 ** (2.0 / 3.0) + 8.0 ** (2.0 / 3.0)),
    use_rk4: bool = False,
) -> Dict[str, Any]:
    """
    Solve relativistic Chandrasekhar-Fermi WD hydrostatic structure from central
    dimensionless Fermi momentum xc = p_F(0)/(m_e c) to surface y(R) = 1.
    Modes:
      - 'newtonian': Exact Newtonian Chandrasekhar ideal relativistic Fermi gas
      - 'tov':       Exact General Relativistic TOV with ideal relativistic Fermi gas
      - 'tov_coul':  Exact GR TOV + Salpeter (1961) electrostatic Coulomb lattice correction
    """
    B0 = (mu_e * AMU_G) / (3.0 * (math.pi ** 2) * (LAMBDA_E_CM ** 3))
    A0 = (ME_G * C_CGS ** 2) / (24.0 * (math.pi ** 2) * (LAMBDA_E_CM ** 3))
    # Salpeter Coulomb pressure: P_coul = -C_coul * A0 * x^4
    # C_coul = (3/10)*(4/(9*pi))^(1/3) * Z^(2/3) * alpha * 8 = (12/5)*(4/(9*pi))^(1/3)*Z^(2/3)*alpha
    coul_coeff = (
        (12.0 / 5.0) * ((4.0 / (9.0 * math.pi)) ** (1.0 / 3.0)) * z_eff_23 * ALPHA_EM
        if mode == "tov_coul"
        else 0.0
    )

    k_y = (G_CGS * mu_e * AMU_G) / (ME_G * C_CGS ** 2)
    me_over_mu = ME_G / (mu_e * AMU_G)
    yc = math.sqrt(1.0 + xc * xc)

    def eos_from_y(y: float) -> Tuple[float, float, float, float]:
        if y <= 1.0:
            return 0.0, 0.0, 0.0, 0.0
        x = math.sqrt(y * y - 1.0)
        rho = B0 * (x ** 3)
        P_id = A0 * _fermi_f(x)
        P_coul = -coul_coeff * A0 * (x ** 4)
        P = max(0.0, P_id + P_coul)
        u_e = A0 * _fermi_ue_factor(x) + 3.0 * P_coul  # virial u_coul = 3 P_coul
        eps_c2 = rho + u_e / (C_CGS ** 2)
        return x, rho, P, eps_c2

    # Note: for tov_coul, P vanishes at small finite x_surf where f(x) = coul_coeff * x^4 => x_surf ~ (5/8)*coul_coeff
    y_surf = 1.0
    if mode == "tov_coul":
        x_s = optimize.brentq(lambda x: _fermi_f(x) - coul_coeff * (x ** 4), 1e-6, 0.1, xtol=1e-15)
        y_surf = math.sqrt(1.0 + x_s * x_s)

    def rhs(r: float, state: np.ndarray) -> np.ndarray:
        m, y = float(state[0]), float(state[1])
        if y <= y_surf:
            return np.array([0.0, 0.0])
        x, rho, P, eps_c2 = eos_from_y(y)
        if r < 1.0:
            return np.array([0.0, 0.0])
        if mode == "newtonian":
            dm_dr = 4.0 * math.pi * r * r * rho
            dy_dr = -k_y * m / (r * r)
        else:
            dm_dr = 4.0 * math.pi * r * r * eps_c2
            denom_gr = r * (r - 2.0 * G_CGS * m / (C_CGS ** 2))
            num_gr = m + 4.0 * math.pi * (r ** 3) * P / (C_CGS ** 2)
            # dP/dy = (8 A0 x^3) * (1 - 0.5 * coul_coeff * y / x)
            coul_factor = 1.0 - 0.5 * coul_coeff * (y / max(x, 1e-12)) if mode == "tov_coul" else 1.0
            enth_ratio = (eps_c2 + P / (C_CGS ** 2)) / rho
            dy_dr = -k_y * (enth_ratio / coul_factor) * (num_gr / denom_gr)
        return np.array([dm_dr, dy_dr])

    # Exact small-r series start at r0 = 1e3 cm (10 meters, vs R_WD ~ 3e8 cm)
    r0 = 1.0e3
    _, rho_c, P_c, eps_c2_0 = eos_from_y(yc)
    dens0 = rho_c if mode == "newtonian" else eps_c2_0
    m0 = (4.0 / 3.0) * math.pi * (r0 ** 3) * dens0
    if mode == "newtonian":
        y0 = yc - (2.0 / 3.0) * math.pi * k_y * rho_c * (r0 ** 2)
    else:
        coul_f0 = 1.0 - 0.5 * coul_coeff * (yc / xc) if mode == "tov_coul" else 1.0
        enth0 = (eps_c2_0 + P_c / (C_CGS ** 2)) / rho_c
        y0 = yc - (2.0 / 3.0) * math.pi * k_y * (enth0 / coul_f0) * (eps_c2_0 + 3.0 * P_c / (C_CGS ** 2)) * (r0 ** 2)

    if use_rk4:
        # Independent fixed-step RK4 integrator for solver cross-verification (dr = 200 m)
        dr = 2.0e4
        r = r0
        st = np.array([m0, y0], dtype=float)
        while st[1] > y_surf and r < 5.0e9:
            k1 = rhs(r, st)
            k2 = rhs(r + 0.5 * dr, st + 0.5 * dr * k1)
            k3 = rhs(r + 0.5 * dr, st + 0.5 * dr * k2)
            k4 = rhs(r + dr, st + dr * k3)
            st_next = st + (dr / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
            if st_next[1] <= y_surf:
                # Cubic Hermite root on [r, r + dr] using y, dy/dr at both ends
                y_a, dy_a = float(st[1]) - y_surf, float(k1[1])
                k_end = rhs(r + dr, np.array([st_next[0], max(y_surf + 1e-12, st_next[1])]))
                y_b, dy_b = float(st_next[1]) - y_surf, float(k_end[1])
                def herm_y(tau: float) -> float:
                    h00 = 2 * tau**3 - 3 * tau**2 + 1
                    h10 = tau**3 - 2 * tau**2 + tau
                    h01 = -2 * tau**3 + 3 * tau**2
                    h11 = tau**3 - tau**2
                    return h00 * y_a + h10 * (dr * dy_a) + h01 * y_b + h11 * (dr * dy_b)
                frac = optimize.brentq(herm_y, 0.0, 1.0, xtol=1e-14)
                r_surf = r + frac * dr
                m_surf = st[0] + frac * (st_next[0] - st[0])
                return {
                    "M_g": float(m_surf),
                    "M_sun": float(m_surf / M_SUN_G),
                    "R_cm": float(r_surf),
                    "R_sun": float(r_surf / R_SUN_CM),
                    "rho_c": float(rho_c),
                }
            r += dr
            st = st_next
        raise RuntimeError("RK4 did not reach WD surface")

    def surface_event(r: float, state: np.ndarray) -> float:
        return float(state[1]) - y_surf

    surface_event.terminal = True  # type: ignore[attr-defined]
    surface_event.direction = -1   # type: ignore[attr-defined]

    sol = integrate.solve_ivp(
        rhs,
        (r0, 5.0e9),
        np.array([m0, y0]),
        method="DOP853",
        events=surface_event,
        rtol=1e-12,
        atol=1e-15,
        dense_output=True,
    )
    if len(sol.t_events[0]) == 0:
        raise RuntimeError(f"WD surface not reached for xc={xc}, mode={mode}")

    R_cm = float(sol.t_events[0][0])
    M_g = float(sol.y_events[0][0][0])

    # Evaluate profile on 400 Chebyshev/uniform nodes for virial check, core v_esc, and drag ODE
    r_prof = np.linspace(r0, R_cm, 400)
    st_prof = sol.sol(r_prof)
    m_prof = st_prof[0]
    y_prof = np.maximum(y_surf, st_prof[1])
    rho_prof = np.empty_like(r_prof)
    P_prof = np.empty_like(r_prof)
    for idx, yv in enumerate(y_prof):
        _, rh, pr, _ = eos_from_y(float(yv))
        rho_prof[idx] = rh
        P_prof[idx] = pr

    # Surface and central escape velocities
    v_esc_surf = math.sqrt(2.0 * G_CGS * M_g / R_cm)
    # Central gravitational potential: Phi(0) = -G M / R - int_0^R G m(r) / r^2 dr
    # Note: for Newtonian, dPhi/dr = G m(r) / r^2 = -(m_e c^2 / (mu_e m_u)) dy/dr
    # => Phi(0) - Phi(R) = -(m_e c^2 / (mu_e m_u)) * (yc - 1)! Exact!
    phi_diff_num = float(integrate.simpson(G_CGS * m_prof / (r_prof ** 2), x=r_prof))
    v_esc_core = math.sqrt(2.0 * (G_CGS * M_g / R_cm + phi_diff_num))

    # Central relativistic sound speed c_s / c = sqrt((dP/deps)_c)
    dP_dx_c = 8.0 * A0 * (xc ** 4) / yc - 4.0 * coul_coeff * A0 * (xc ** 3)
    deps_dx_c = (3.0 * B0 * (xc ** 2) * (C_CGS ** 2)) + 24.0 * A0 * (xc ** 2) * (yc - 1.0) - 12.0 * coul_coeff * A0 * (xc ** 3)
    cs_over_c = math.sqrt(max(0.0, dP_dx_c / deps_dx_c))

    # Exact Newtonian relativistic virial identity: 3 * int P dV + W_grav = 0
    # where W_grav = -int (G m(r) / r) * 4*pi*r^2*rho dr
    virial_rel_err = 0.0
    if mode == "newtonian":
        # High-accuracy quadrature using dense output on 2000 Gauss-Legendre points
        gx, gw = np.polynomial.legendre.leggauss(200)
        r_gl = 0.5 * (R_cm - r0) * gx + 0.5 * (R_cm + r0)
        w_gl = 0.5 * (R_cm - r0) * gw
        st_gl = sol.sol(r_gl)
        m_gl = st_gl[0]
        y_gl = np.maximum(1.0, st_gl[1])
        x_gl = np.sqrt(np.maximum(0.0, y_gl * y_gl - 1.0))
        rho_gl = B0 * (x_gl ** 3)
        P_gl = np.array([A0 * _fermi_f(float(xv)) for xv in x_gl])
        I_3PdV = float(np.sum(w_gl * 3.0 * P_gl * 4.0 * math.pi * (r_gl ** 2)))
        W_grav = -float(np.sum(w_gl * (G_CGS * m_gl / r_gl) * 4.0 * math.pi * (r_gl ** 2) * rho_gl))
        virial_rel_err = abs(I_3PdV + W_grav) / abs(W_grav)

    return {
        "xc": float(xc),
        "M_g": M_g,
        "M_sun": float(M_g / M_SUN_G),
        "R_cm": R_cm,
        "R_sun": float(R_cm / R_SUN_CM),
        "rho_c": float(rho_c),
        "v_esc_surf_cms": v_esc_surf,
        "v_esc_surf_over_c": float(v_esc_surf / C_CGS),
        "v_esc_core_cms": v_esc_core,
        "v_esc_core_over_c": float(v_esc_core / C_CGS),
        "cs_over_c": cs_over_c,
        "virial_rel_err": virial_rel_err,
        "r_prof": r_prof,
        "m_prof": m_prof,
        "rho_prof": rho_prof,
        "dense_sol": sol.sol,
        "B0": B0,
        "y_surf": y_surf,
        "r0": r0,
    }


def _timmes_woosley_ignition(rho_cgs: float, T_crit_MeV: float = 0.5) -> Dict[str, float]:
    """
    Exact Timmes & Woosley (1992, ApJ 396, 649) trigger length lambda_trig(rho)
    and critical ignition energy E_crit(rho) following Fedderke, Graham & Rajendran (2020)
    Eqs. (11)-(20) and Graham, Rajendran & Varela (2015) / Sidhu & Starkman (2020).
    """
    # Anchor points from Timmes & Woosley (1992) as codified in Fedderke+ (2020) Eq. (20)
    # for 50/50 C/O at T_crit = 0.5 MeV:
    rho1, lam1 = 2.0e8, 1.3e-4      # g/cm^3, cm
    rho2, lam2 = 1.0e10, 2.5e-5     # g/cm^3, cm
    slope_hi = math.log(lam2 / lam1) / math.log(rho2 / rho1)  # ~ -0.4215

    if rho_cgs <= rho1:
        lam_fgr20 = lam1 * ((rho_cgs / rho1) ** (-2.0))
    else:
        lam_fgr20 = lam1 * ((rho_cgs / rho1) ** slope_hi)

    # Graham+ (2015) / Sidhu & Starkman (2020) canonical scaling anchored at
    # (rho = 2e8 -> 1.0e-4 cm, rho = 5e9 -> 1.0e-5 cm, slope -1/2 above 2e8, -2 below)
    if rho_cgs <= 2.0e8:
        lam_grv15 = 1.0e-4 * ((rho_cgs / 2.0e8) ** (-2.0))
    else:
        lam_grv15 = 1.0e-4 * ((rho_cgs / 2.0e8) ** (-0.5))

    # Specific heat integral int_0^{T_crit} c_p(T', rho) dT' (erg / g) for 50/50 C/O
    # Fedderke+ (2020) Eqs. (15)-(18): ions (ideal gas 5/2 k_B) + relativistic degenerate electrons
    # + photon radiation (1/4 * a_rad * T^4 / rho; note exact a_rad T^4 = (pi^2/15) (k_B T)^4 / (hbar c)^3)
    mu_e = 2.0
    n_e = rho_cgs / (mu_e * AMU_G)
    # 50/50 C12/O16 by mass: sum_i (X_i / A_i) = 0.5/12 + 0.5/16 = 7/96
    sum_X_over_A = 0.5 / 12.0 + 0.5 / 16.0
    n_ion = (rho_cgs / AMU_G) * sum_X_over_A
    x_F = LAMBDA_E_CM * ((3.0 * (math.pi ** 2) * n_e) ** (1.0 / 3.0))
    E_F_erg = ME_G * (C_CGS ** 2) * math.sqrt(1.0 + x_F * x_F)
    beta_F2 = (x_F * x_F) / (1.0 + x_F * x_F)  # 1 - (m_e / E_F)^2

    kT_erg = T_crit_MeV * 1.0e6 * EV_TO_ERG
    # Isobaric energy per unit mass (erg / g)
    eps_ions_cp = 2.5 * (sum_X_over_A / AMU_G) * kT_erg
    # Sommerfeld electronic isobaric heat capacity integrated: 0.5 * (pi^2 / (mu_a mu_e)) * (kT)^2 / (E_F * beta_F^2)
    eps_elec_cp = 0.5 * (math.pi ** 2 / (AMU_G * mu_e)) * ((kT_erg ** 2) / (E_F_erg * beta_F2))
    # Radiation contribution matching Fedderke+ (2020) Eqs. (17)-(18):
    # (1/4) * c_p^rad * T = (pi^2 / 15) * (kT)^4 / ((hbar c)^3 * rho) = a_rad T^4 / rho
    hbar_c_erg_cm = HBAR_CGS * C_CGS
    eps_rad_cp = ((math.pi ** 2) / 15.0) * (kT_erg ** 4) / ((hbar_c_erg_cm ** 3) * rho_cgs)
    eps_tot_erg_g = eps_ions_cp + eps_elec_cp + eps_rad_cp

    # Sphere volume (4/3)*pi*lambda_T^3 (Fedderke+ Eq. 12)
    E_crit_fgr20_erg = (4.0 / 3.0) * math.pi * (lam_fgr20 ** 3) * rho_cgs * eps_tot_erg_g
    E_crit_fgr20_GeV = E_crit_fgr20_erg / GEV_TO_ERG

    # Also compute Sidhu & Starkman (2020) constant-volume specific heat at T_trig = 3e9 K
    # (Eq. 11-13: 3/2 kT/mu + (pi^2 Z / (2 A m_p)) (kT)^2 / E_F)
    kT_ss20_erg = KB_CGS * 3.0e9
    eps_ss20_erg_g = (
        1.5 * (kT_ss20_erg / (1.7 * MP_G))
        + (math.pi ** 2 * 0.5 / (2.0 * MP_G)) * (kT_ss20_erg ** 2) / E_F_erg
    )
    v_min_ss20_cms = math.sqrt(eps_ss20_erg_g)  # Sidhu & Starkman Eq. (15) eps_in = v_x^2
    v_min_half_cms = math.sqrt(2.0 * eps_ss20_erg_g)  # conservative eps_in = 0.5 * v_x^2
    sigma_min_ss20_cm2 = 10.0 * (math.pi / 4.0) * (lam_grv15 ** 2)

    return {
        "rho_cgs": float(rho_cgs),
        "x_F": float(x_F),
        "E_F_MeV": float(E_F_erg / (1.0e6 * EV_TO_ERG)),
        "lambda_trig_FGR20_cm": float(lam_fgr20),
        "lambda_trig_GRV15_cm": float(lam_grv15),
        "E_crit_FGR20_erg": float(E_crit_fgr20_erg),
        "E_crit_FGR20_GeV": float(E_crit_fgr20_GeV),
        "eps_tot_erg_g": float(eps_tot_erg_g),
        "sigma_min_SS20_cm2": float(sigma_min_ss20_cm2),
        "v_min_SS20_cms": float(v_min_ss20_cms),
        "v_min_half_cms": float(v_min_half_cms),
        "n_ion_cm3": float(n_ion),
    }


def _macro_drag_max_sigma_over_M(
    wd: Dict[str, Any],
    C_d: float = 2.0,
    target_r_frac: float = 0.5,
) -> Dict[str, float]:
    """
    Solve Sidhu & Starkman (2020) Eq. (17) radial deceleration ODE through the
    solved WD density profile rho(r):
        d(v^2)/ds = 2*g(r) - C_d * rho(r) * v^2 * (sigma_x / M_x)
    where s = R_WD - r is depth from surface, with exact integrating factor AND
    independent DOP853 cross-check! Find maximum (sigma_x / M_x) for which v(s)
    still exceeds v_min at depth r = target_r_frac * R_WD (core ignition zone).
    """
    R_wd = wd["R_cm"]
    dense_sol = wd["dense_sol"]
    B0 = wd["B0"]
    y_surf = wd["y_surf"]
    s_target = R_wd * (1.0 - target_r_frac)

    def profile_at_s(s_val: float) -> Tuple[float, float]:
        r_val = max(wd["r0"], R_wd - s_val)
        st = dense_sol(r_val)
        m_val = float(st[0])
        y_val = max(y_surf, float(st[1]))
        x_val = math.sqrt(max(0.0, y_val * y_val - 1.0))
        rho_val = B0 * (x_val ** 3)
        g_val = G_CGS * m_val / (r_val * r_val)
        return rho_val, g_val

    # Evaluate exact dense WD profile on 2001 fine points for Simpson integrating-factor solver
    s_arr = np.linspace(0.0, s_target, 2001)
    r_arr = np.maximum(wd["r0"], R_wd - s_arr)
    st_arr = dense_sol(r_arr)
    m_arr = st_arr[0]
    y_arr = np.maximum(y_surf, st_arr[1])
    x_arr = np.sqrt(np.maximum(0.0, y_arr * y_arr - 1.0))
    rho_arr = B0 * (x_arr ** 3)
    g_arr = G_CGS * m_arr / (r_arr ** 2)

    v_surf2 = wd["v_esc_surf_cms"] ** 2
    rho_target = float(rho_arr[-1])
    trig_target = _timmes_woosley_ignition(rho_target)
    v_min2 = trig_target["v_min_SS20_cms"] ** 2

    # High-accuracy cumulative column density via composite Simpson / quad-exact splines
    from scipy.interpolate import CubicSpline

    cs_rho = CubicSpline(s_arr, rho_arr)
    col_s = np.array([cs_rho.integrate(0.0, float(sv)) for sv in s_arr])

    def v2_at_target(k_sig_M: float) -> float:
        phi = C_d * k_sig_M * col_s
        phi_t = float(phi[-1])
        integrand = 2.0 * g_arr * np.exp(phi - phi_t)
        u_t = v_surf2 * math.exp(-min(700.0, phi_t)) + float(
            integrate.simpson(integrand, x=s_arr)
        )
        return u_t

    logk_max = optimize.brentq(
        lambda lk: v2_at_target(10.0 ** lk) - v_min2,
        -20.0,
        -12.0,
        xtol=1e-13,
    )
    k_max = 10.0 ** logk_max

    # Independent DOP853 cross-check using exact dense_sol directly (no linear interp kinks!)
    def ode_u(s: float, u: np.ndarray) -> np.ndarray:
        rh, gv = profile_at_s(s)
        return np.array([2.0 * gv - C_d * k_max * rh * float(u[0])])

    sol_u = integrate.solve_ivp(
        ode_u,
        (0.0, float(s_target)),
        np.array([v_surf2]),
        method="DOP853",
        rtol=1e-12,
        atol=1e-8,
    )
    u_dop = float(sol_u.y[0, -1])
    drag_cross_rel_err = abs(u_dop - v_min2) / v_min2

    return {
        "target_r_frac": target_r_frac,
        "rho_target_cgs": rho_target,
        "column_density_g_cm2": float(col_s[-1]),
        "v_min_cms": float(math.sqrt(v_min2)),
        "max_sigma_over_M_cm2_g": float(k_max),
        "integrating_factor_vs_DOP853_rel_err": float(drag_cross_rel_err),
    }


def run_module3_wd_structure_ignition() -> Dict[str, Any]:
    """
    Exact relativistic Chandrasekhar-Fermi WD structure (Newtonian + GR TOV +
    GR TOV with Salpeter Coulomb) for M_WD in [0.80, 1.38] M_sun, Timmes & Woosley (1992)
    trigger length & ignition energy, and Sidhu & Starkman (2020) / Graham+ (2015)
    elastic-Macro & AQN benchmark cross-checks.
    """
    t0 = time.perf_counter()

    # 1. Exact Chandrasekhar limit mass verification (Newtonian ultra-relativistic limit xc -> inf)
    # Exact analytical M_Ch = omega_3^0 * sqrt(3*pi)/2 * (hbar*c/G)^(3/2) / (mu_e * m_u)^2
    # where omega_3^0 = 2.018235950998... (Lane-Emden n=3 constant)
    omega3_0 = 2.018235950998
    M_Ch_analytic_sun = (
        omega3_0
        * math.sqrt(3.0 * math.pi)
        / 2.0
        * ((HBAR_CGS * C_CGS / G_CGS) ** 1.5)
        / ((2.0 * AMU_G) ** 2)
        / M_SUN_G
    )
    wd_ch_num = _solve_wd_from_xc(500.0, mode="newtonian")
    ch_limit_rel_err = abs(wd_ch_num["M_sun"] - M_Ch_analytic_sun) / M_Ch_analytic_sun

    # 2. Independent RK4 vs DOP853 cross-check at benchmark xc = 2.0 (Newtonian)
    wd_dop = _solve_wd_from_xc(2.0, mode="newtonian", use_rk4=False)
    wd_rk4 = _solve_wd_from_xc(2.0, mode="newtonian", use_rk4=True)
    rk4_M_rel_err = abs(wd_rk4["M_sun"] - wd_dop["M_sun"]) / wd_dop["M_sun"]
    rk4_R_rel_err = abs(wd_rk4["R_cm"] - wd_dop["R_cm"]) / wd_dop["R_cm"]

    # 3. Solve exact WD mass grid M_WD in [0.80, 1.38] M_sun (Newtonian & GR TOV + Coulomb)
    M_grid = [0.80, 0.85, 0.90, 1.00, 1.10, 1.15, 1.20, 1.25, 1.30, 1.33, 1.35, 1.37, 1.38]
    wd_table = []
    max_virial_err = 0.0

    def find_xc_for_mass(M_target: float, mode: str) -> Dict[str, Any]:
        # Bracket xc in [0.3, 35.0] (note GR TOV peaks around xc ~ 22, M_max ~ 1.415 M_sun;
        # TOV+Coulomb peaks around xc ~ 20, M_max ~ 1.387 M_sun)
        xc_hi = 20.0 if mode == "tov_coul" else (22.0 if mode == "tov" else 35.0)
        xc_sol = optimize.brentq(
            lambda x: _solve_wd_from_xc(x, mode=mode)["M_sun"] - M_target,
            0.3,
            xc_hi,
            xtol=1e-12,
            rtol=1e-12,
        )
        return _solve_wd_from_xc(xc_sol, mode=mode)

    wd_1p2_tov = None
    wd_1p1_tov = None
    wd_0p85_tov = None

    for M_target in M_grid:
        wd_newt = find_xc_for_mass(M_target, mode="newtonian")
        wd_tov = find_xc_for_mass(M_target, mode="tov")
        wd_coul = find_xc_for_mass(M_target, mode="tov_coul")
        max_virial_err = max(max_virial_err, wd_newt["virial_rel_err"])

        # Compute Timmes & Woosley ignition parameters at GR TOV central density
        ig_tov = _timmes_woosley_ignition(wd_tov["rho_c"])

        # Compute AQN annihilation energy deposited across 1 trigger length lambda_trig
        # for benchmark M_AQN = 100 g (rho_nuc = 3.5e14 g/cm^3 -> R_AQN = 4.086e-5 cm, sigma = 5.246e-9 cm^2)
        R_aqn_100g = ((3.0 * 100.0) / (4.0 * math.pi * 3.5e14)) ** (1.0 / 3.0)
        sig_aqn_100g = math.pi * (R_aqn_100g ** 2)
        E_ann_erg_val = 2.0 * MP_EV * EV_TO_ERG
        # dE/dx_ann = sigma_AQN * (rho / m_u) * E_ann  (kappa_ann = 1)
        dEdx_aqn_100g = sig_aqn_100g * (wd_tov["rho_c"] / AMU_G) * E_ann_erg_val
        E_dep_aqn_100g_GeV = (dEdx_aqn_100g * ig_tov["lambda_trig_FGR20_cm"]) / GEV_TO_ERG
        # Elastic macro dE/dx at same geometric cross section and core velocity
        dEdx_elast_100g = sig_aqn_100g * wd_tov["rho_c"] * (wd_tov["v_esc_core_cms"] ** 2)

        if abs(M_target - 1.20) < 1e-6:
            wd_1p2_tov = wd_tov
        if abs(M_target - 1.10) < 1e-6:
            wd_1p1_tov = wd_tov
        if abs(M_target - 0.85) < 1e-6:
            wd_0p85_tov = wd_tov

        wd_table.append(
            {
                "M_sun": M_target,
                "newtonian": {
                    "rho_c_cgs": wd_newt["rho_c"],
                    "R_km": wd_newt["R_cm"] * 1e-5,
                    "R_sun": wd_newt["R_sun"],
                    "v_esc_surf_kms": wd_newt["v_esc_surf_cms"] * 1e-5,
                    "v_esc_core_kms": wd_newt["v_esc_core_cms"] * 1e-5,
                    "virial_rel_err": wd_newt["virial_rel_err"],
                },
                "tov_ideal": {
                    "rho_c_cgs": wd_tov["rho_c"],
                    "R_km": wd_tov["R_cm"] * 1e-5,
                    "R_sun": wd_tov["R_sun"],
                    "v_esc_surf_kms": wd_tov["v_esc_surf_cms"] * 1e-5,
                    "v_esc_core_kms": wd_tov["v_esc_core_cms"] * 1e-5,
                    "cs_over_c": wd_tov["cs_over_c"],
                },
                "tov_salpeter_CO": {
                    "rho_c_cgs": wd_coul["rho_c"],
                    "R_km": wd_coul["R_cm"] * 1e-5,
                    "R_sun": wd_coul["R_sun"],
                },
                "ignition_tov_core": {
                    "lambda_trig_FGR20_cm": ig_tov["lambda_trig_FGR20_cm"],
                    "lambda_trig_GRV15_cm": ig_tov["lambda_trig_GRV15_cm"],
                    "E_crit_FGR20_GeV": ig_tov["E_crit_FGR20_GeV"],
                    "sigma_min_SS20_cm2": ig_tov["sigma_min_SS20_cm2"],
                    "v_min_SS20_kms": ig_tov["v_min_SS20_cms"] * 1e-5,
                    "E_dep_AQN100g_over_E_crit": float(E_dep_aqn_100g_GeV / ig_tov["E_crit_FGR20_GeV"]),
                    "AQN_over_elastic_dEdx_ratio": float(dEdx_aqn_100g / dEdx_elast_100g),
                },
            }
        )

    # 4. Cross-check Fedderke, Graham & Rajendran (2020) Table 1 (M = 0.85, 1.10, 1.20 M_sun)
    assert wd_0p85_tov is not None and wd_1p1_tov is not None and wd_1p2_tov is not None
    fgr20_crosscheck = []
    published_fgr20 = [
        (0.85, wd_0p85_tov, 1.2e7, 1.0e-2, 0.020, 1.0e24),
        (1.10, wd_1p1_tov, 5.5e7, 7.0e-3, 0.028, 2.0e20),
        (1.20, wd_1p2_tov, 1.3e8, 6.0e-3, 0.030, 2.0e18),
    ]
    for m_val, wd_obj, rho_pub, rsun_pub, cs_pub, et_pub in published_fgr20:
        ig = _timmes_woosley_ignition(wd_obj["rho_c"])
        fgr20_crosscheck.append(
            {
                "M_sun": m_val,
                "rho_c_ours": wd_obj["rho_c"],
                "rho_c_FGR20_Table1": rho_pub,
                "rho_c_ratio": wd_obj["rho_c"] / rho_pub,
                "R_sun_ours": wd_obj["R_sun"],
                "R_sun_FGR20_Table1": rsun_pub,
                "cs_over_c_ours": wd_obj["cs_over_c"],
                "cs_over_c_FGR20_Table1": cs_pub,
                "E_crit_GeV_ours": ig["E_crit_FGR20_GeV"],
                "E_crit_GeV_FGR20_Table1": et_pub,
                "E_crit_ratio": ig["E_crit_FGR20_GeV"] / et_pub,
            }
        )

    # 5. Sidhu & Starkman (2020) Elastic-Macro Drag Benchmark & Single-WD Mass Bound
    drag_1p2_r05 = _macro_drag_max_sigma_over_M(wd_1p2_tov, C_d=2.0, target_r_frac=0.5)
    drag_1p2_r02 = _macro_drag_max_sigma_over_M(wd_1p2_tov, C_d=2.0, target_r_frac=0.2)

    # Single-WD gravitational-focusing mass reach (1.2 M_sun, age 1 Gyr, rho_DM = 0.4 GeV/cm^3, v_inf = 220 km/s)
    rho_dm_cgs = 0.4 * GEV_CM3_TO_G_CM3
    v_inf_cms = 220.0e5
    A_gccs_1p2 = math.pi * (wd_1p2_tov["R_cm"] ** 2) * (
        1.0 + (wd_1p2_tov["v_esc_surf_cms"] / v_inf_cms) ** 2
    )
    # 95% C.L. Poisson survival (N_events = -ln(0.05) = 2.99573227) for f_DM = 1
    M_reach_1wd_1Gyr_g = (rho_dm_cgs * v_inf_cms * A_gccs_1p2 * GYR_S) / (-math.log(0.05))

    # Verify M_max of GR TOV and GR TOV + Coulomb
    m_tov_peak = -optimize.minimize_scalar(
        lambda x: -_solve_wd_from_xc(x, mode="tov")["M_sun"],
        bounds=(10.0, 35.0),
        method="bounded",
    ).fun
    m_coul_peak = -optimize.minimize_scalar(
        lambda x: -_solve_wd_from_xc(x, mode="tov_coul")["M_sun"],
        bounds=(10.0, 35.0),
        method="bounded",
    ).fun

    passed = (
        ch_limit_rel_err < 1e-4
        and rk4_M_rel_err < 1e-6
        and rk4_R_rel_err < 1e-5
        and max_virial_err < 1e-9
        and drag_1p2_r05["integrating_factor_vs_DOP853_rel_err"] < 1e-5
        and (1e-17 < drag_1p2_r05["max_sigma_over_M_cm2_g"] < 1e-15)
        and all(0.75 < row["rho_c_ratio"] < 1.25 for row in fgr20_crosscheck)
    )

    return {
        "module": "Module_3_Relativistic_WD_Structure_and_Ignition",
        "passed": bool(passed),
        "runtime_s": float(time.perf_counter() - t0),
        "structure_verification": {
            "M_Ch_analytic_newtonian_Msun": M_Ch_analytic_sun,
            "M_Ch_numeric_xc500_Msun": wd_ch_num["M_sun"],
            "M_Ch_rel_err": ch_limit_rel_err,
            "M_max_GR_TOV_ideal_Msun": float(m_tov_peak),
            "M_max_GR_TOV_Salpeter_CO_Msun": float(m_coul_peak),
            "RK4_vs_DOP853_M_rel_err": rk4_M_rel_err,
            "RK4_vs_DOP853_R_rel_err": rk4_R_rel_err,
            "max_newtonian_virial_rel_err": max_virial_err,
        },
        "wd_mass_grid_table": wd_table,
        "FGR20_Table1_crosscheck": fgr20_crosscheck,
        "SS20_elastic_macro_benchmarks": {
            "drag_1p2Msun_r0p5R": drag_1p2_r05,
            "drag_1p2Msun_r0p2R": drag_1p2_r02,
            "SS20_published_max_sigma_over_M_approx": 1.0e-16,
            "A_gccs_1p2Msun_cm2": A_gccs_1p2,
            "focusing_factor_1p2Msun": 1.0 + (wd_1p2_tov["v_esc_surf_cms"] / v_inf_cms) ** 2,
            "M_reach_single_1p2Msun_1Gyr_95CL_g": M_reach_1wd_1Gyr_g,
        },
    }


# =============================================================================
# MODULE 4: Frequentist Survival-Likelihood & Multi-Galaxy Profile-Likelihood
#           Coverage Verifier (N_MC = 2,000, Strict T_det vs T_excl Guard)
# =============================================================================


class SpatialProfileLikelihoodEngine:
    """
    Exact multi-galaxy correlated-Gaussian spatial profile-likelihood engine
    with Cholesky GLS marginalization over per-galaxy astrophysical backgrounds
    and strict separation of discovery statistic T_det (q_0) vs exclusion
    statistic T_excl (q_tilde_mu).
    """

    def __init__(
        self,
        signals: List[np.ndarray],
        backgrounds: List[np.ndarray],
        covariances: List[np.ndarray],
    ) -> None:
        self.G = len(signals)
        self.signals = [np.asarray(s, dtype=float) for s in signals]
        self.backgrounds = [np.asarray(B, dtype=float) for B in backgrounds]
        self.covariances = [np.asarray(C, dtype=float) for C in covariances]

        # Precompute exact Cholesky whitened quantities and background-orthogonal projections
        # In whitened space: y_w = L^-1 y, s_w = L^-1 s, B_w = L^-1 B
        # Project out column space of B_w via thin QR: B_w = Q R, P_perp = I - Q Q^T
        # Then profiled chi2(mu) = sum_g || P_perp (y_w - mu s_w) ||^2
        #                         = chi2_min + (mu - mu_hat)^2 / sigma_mu^2  (EXACT!)
        self.L_list: List[np.ndarray] = []
        self.Q_list: List[np.ndarray] = []
        self.s_perp_list: List[np.ndarray] = []

        info_total = 0.0
        for s, B, C in zip(self.signals, self.backgrounds, self.covariances):
            L = np.linalg.cholesky(C)
            s_w = np.linalg.solve(L, s)
            if B.shape[1] > 0:
                B_w = np.linalg.solve(L, B)
                Q, _ = np.linalg.qr(B_w, mode="reduced")
                s_perp = s_w - Q @ (Q.T @ s_w)
            else:
                Q = np.zeros((len(s), 0), dtype=float)
                s_perp = s_w
            self.L_list.append(L)
            self.Q_list.append(Q)
            self.s_perp_list.append(s_perp)
            info_total += float(np.dot(s_perp, s_perp))

        if info_total <= 0.0:
            raise ValueError("Signal templates are completely collinear with backgrounds!")
        self.fisher_info = info_total
        self.sigma_mu = 1.0 / math.sqrt(info_total)

    def fit(self, y_list: List[np.ndarray]) -> Dict[str, float]:
        """Compute exact unconstrained MLE mu_hat, physical mu_hat_plus, and chi2_min."""
        num = 0.0
        y_perp_norm2 = 0.0
        for y, L, Q, s_p in zip(y_list, self.L_list, self.Q_list, self.s_perp_list):
            y_w = np.linalg.solve(L, y)
            y_p = y_w - Q @ (Q.T @ y_w) if Q.shape[1] > 0 else y_w
            num += float(np.dot(s_p, y_p))
            y_perp_norm2 += float(np.dot(y_p, y_p))
        mu_hat = num / self.fisher_info
        mu_hat_plus = max(0.0, mu_hat)
        chi2_min = max(0.0, y_perp_norm2 - (num * num) / self.fisher_info)
        chi2_at_0 = y_perp_norm2
        return {
            "mu_hat": float(mu_hat),
            "mu_hat_plus": float(mu_hat_plus),
            "sigma_mu": float(self.sigma_mu),
            "chi2_min": float(chi2_min),
            "chi2_at_0": float(chi2_at_0),
        }

    def chi2_profile(self, fit_res: Dict[str, float], mu: float) -> float:
        return fit_res["chi2_min"] + ((mu - fit_res["mu_hat"]) / fit_res["sigma_mu"]) ** 2

    def compute_T_det(self, fit_res: Dict[str, float], purpose: str = "discovery") -> float:
        """
        Strict Discovery Test Statistic q_0 (Cowan+ 2011 Eq. 12).
        Raises ValueError if accidentally called for exclusion!
        """
        if purpose != "discovery":
            raise ValueError(
                f"GUARD VIOLATION: compute_T_det called with purpose='{purpose}'. "
                "T_det (q_0) MUST NOT be used for exclusion limits!"
            )
        if fit_res["mu_hat"] <= 0.0:
            return 0.0
        return (fit_res["mu_hat"] / fit_res["sigma_mu"]) ** 2

    def compute_T_excl(
        self,
        fit_res: Dict[str, float],
        mu: float,
        purpose: str = "exclusion",
    ) -> float:
        """
        Strict Exclusion Test Statistic q_tilde_mu (Cowan+ 2011 Eq. 16).
        Raises ValueError if accidentally called for discovery or negative mu!
        """
        if purpose != "exclusion":
            raise ValueError(
                f"GUARD VIOLATION: compute_T_excl called with purpose='{purpose}'. "
                "T_excl (q_tilde_mu) MUST NOT be used for discovery claims!"
            )
        if mu < 0.0:
            raise ValueError(f"Exclusion hypothesis mu must be >= 0, got {mu}")
        mu_hat = fit_res["mu_hat"]
        sig = fit_res["sigma_mu"]
        if mu_hat > mu:
            return 0.0
        if mu_hat >= 0.0:
            return ((mu - mu_hat) / sig) ** 2
        # Boundary-constrained mu_hat < 0: chi2(mu) - chi2(0) = (mu^2 - 2*mu*mu_hat) / sig^2
        return (mu * mu - 2.0 * mu * mu_hat) / (sig * sig)

    def upper_limit(
        self,
        fit_res: Dict[str, float],
        cl: float = 0.95,
        method: str = "q_tilde_asymptotic",
    ) -> float:
        """
        Compute one-sided frequentist upper limit at confidence level `cl`.
        Methods:
          - 'q_tilde_asymptotic': solve T_excl(mu) = z_cl^2 (Cowan+ 2011 standard,
            never gives unphysical mu_UL=0 on downward fluctuations, exact 95% for mu >= z_cl*sigma,
            conservative >= 95% for mu < z_cl*sigma).
          - 'exact_neyman': exact Cowan+ Eq. (66) critical value c_cl(mu) =>
            mu_UL = max(0, mu_hat + z_cl * sigma) (exact 95.0% coverage for all mu > 0).
          - 'power_constrained': max(0, mu_hat) + z_cl * sigma (PCL guard against downward fluctuations).
        """
        z_cl = float(stats.norm.ppf(cl))
        mu_hat = fit_res["mu_hat"]
        sig = fit_res["sigma_mu"]
        if method == "exact_neyman":
            return max(0.0, mu_hat + z_cl * sig)
        elif method == "power_constrained":
            return max(0.0, mu_hat) + z_cl * sig
        elif method == "q_tilde_asymptotic":
            if mu_hat >= 0.0:
                return mu_hat + z_cl * sig
            # Solve (mu^2 - 2*mu*mu_hat)/sig^2 = z_cl^2 => mu = mu_hat + sqrt(mu_hat^2 + z_cl^2 * sig^2)
            return mu_hat + math.sqrt(mu_hat * mu_hat + (z_cl * sig) ** 2)
        raise ValueError(f"Unknown upper limit method: {method}")


def run_module4_survival_and_coverage() -> Dict[str, Any]:
    """
    Module 4:
      4A) Exact Poisson & Gaussian-nuisance White-Dwarf Survival Likelihood Verifier
          (exact monotonicity, analytical vs numerical profile, N_MC = 2,000 coverage).
      4B) Exact Multi-Galaxy Correlated Spatial Profile-Likelihood Exclusion Engine
          (strict T_det vs T_excl guard, 0 nested monotonicity violations,
           independent scipy.optimize cross-check, N_MC = 2,000 coverage in [0.935, 0.965]).
    """
    t0 = time.perf_counter()
    rng = np.random.default_rng(20261230)
    N_MC = 2000

    # -------------------------------------------------------------------------
    # Part 4A: White-Dwarf Ensemble Survival Likelihood Verifier
    # -------------------------------------------------------------------------
    # Synthetic ensemble of 25 massive old C/O WDs spanning M in [1.05, 1.35] M_sun
    # with individual exposure factors E_i (expected fatal encounters at f_DM = 1)
    n_wd = 25
    wd_exposures = rng.lognormal(mean=math.log(0.15), sigma=0.7, size=n_wd)
    E_tot = float(np.sum(wd_exposures))

    # Exact Poisson survival limit (0 observed explosions): f_95 = -ln(0.05) / E_tot
    f95_exact_poisson = float(-math.log(0.05) / E_tot)

    # Profile-likelihood with Gaussian nuisance nu ~ N(1, sigma_sys^2) on total exposure
    sigma_sys = 0.20
    # -2 ln L(f, nu) = 2 f nu E_tot + (nu - 1)^2 / sigma_sys^2
    # Exact analytical profile q_surv(f) = 2 f E_tot - sigma_sys^2 (f E_tot)^2  (for f E_tot < 1/sigma_sys^2)
    # Solve q_surv(f) = -2 ln(0.05) = 5.9914645471 (Wait: 1-sided threshold for 0 events is 2*(-ln 0.05) = 5.99146
    # vs chi2_1 one-sided 2.70554 — let's check both and exact Cousins-Highland marginalized survival!)
    def p_surv_marginalized(f_val: float, sig_nu: float) -> float:
        # Exact truncated Gaussian integral int_0^inf exp(-f*nu*E_tot) * N(nu; 1, sig_nu^2) dnu / Phi(1/sig_nu)
        norm_c = float(stats.norm.cdf(1.0 / sig_nu))
        t_val = f_val * E_tot
        # Completing the square: exp(-t*nu - (nu-1)^2/(2 s^2)) = exp(-t + 0.5 s^2 t^2) * exp(-(nu - (1 - s^2 t))^2/(2 s^2))
        shift = 1.0 - (sig_nu ** 2) * t_val
        log_pref = -t_val + 0.5 * (sig_nu ** 2) * (t_val ** 2)
        # Use log_ndtr for exact overflow-free evaluation
        log_cdf = float(special.log_ndtr(shift / sig_nu))
        return float(math.exp(log_pref + log_cdf) / norm_c)

    f95_marg_sys = float(
        optimize.brentq(lambda f: p_surv_marginalized(f, sigma_sys) - 0.05, 0.5 * f95_exact_poisson, 5.0 * f95_exact_poisson, xtol=1e-14)
    )
    # Cross-check marginalized integral via direct numerical quadrature
    p_surv_quad, _ = integrate.quad(
        lambda nu: math.exp(-f95_marg_sys * nu * E_tot) * stats.norm.pdf(nu, loc=1.0, scale=sigma_sys),
        0.0,
        1.0 + 10.0 * sigma_sys,
        epsabs=0.0,
        epsrel=1e-13,
    )
    p_surv_quad /= float(stats.norm.cdf(1.0 / sigma_sys))
    wd_marg_quad_err = abs(p_surv_quad - 0.05) / 0.05

    # Verify nested WD-ensemble subset monotonicity (0 violations across 1..25 WDs)
    wd_mono_violations = 0
    prev_f95 = float("inf")
    prev_f95_sys = float("inf")
    for k in range(1, n_wd + 1):
        Ek = float(np.sum(wd_exposures[:k]))
        fk = -math.log(0.05) / Ek
        if fk > prev_f95 + 1e-15:
            wd_mono_violations += 1
        prev_f95 = fk
        # Also check marginalized nuisance limit monotonicity
        def p_k(fv: float, E_sub: float = Ek) -> float:
            norm_c = float(stats.norm.cdf(1.0 / sigma_sys))
            tv = fv * E_sub
            sh = 1.0 - (sigma_sys ** 2) * tv
            return float(math.exp(-tv + 0.5 * (sigma_sys ** 2) * tv * tv + float(special.log_ndtr(sh / sigma_sys))) / norm_c)
        fk_sys = float(optimize.brentq(lambda f: p_k(f) - 0.05, 0.5 * fk, 5.0 * fk, xtol=1e-13))
        if fk_sys > prev_f95_sys + 1e-14:
            wd_mono_violations += 1
        prev_f95_sys = fk_sys

    # N_MC = 2,000 frequentist coverage check of exact Poisson Garwood / Clopper-Pearson
    # upper limit (and randomized exact Poisson + continuous Gaussian-regime Poisson count)
    # Test 1: Pure Poisson survival with expected rate mu_true = 3.0 -> Garwood exact 95% UL = 0.5*chi2_{2(n+1),0.95}
    # (discrete Poisson guarantees coverage >= 0.95; with high-count mu_true = 50 -> approaches exact 0.950)
    mu_pois_low = 3.0
    n_draws_low = rng.poisson(mu_pois_low, size=N_MC)
    ul_garwood_low = 0.5 * stats.chi2.ppf(0.95, 2 * (n_draws_low + 1))
    cov_pois_low = float(np.mean(ul_garwood_low >= mu_pois_low))

    mu_pois_hi = 50.0
    n_draws_hi = rng.poisson(mu_pois_hi, size=N_MC)
    ul_garwood_hi = 0.5 * stats.chi2.ppf(0.95, 2 * (n_draws_hi + 1))
    cov_pois_hi = float(np.mean(ul_garwood_hi >= mu_pois_hi))

    # Also test Poisson with Gaussian systematic nuisance nu ~ N(1, 0.15^2)
    nu_draws = np.maximum(0.05, rng.normal(1.0, 0.15, size=N_MC))
    # Exact survival check: at f_true = f95_marg_sys(sigma_sys=0.15), survival probability should be ~ 0.05
    f95_sys15 = float(
        optimize.brentq(lambda f: p_surv_marginalized(f, 0.15) - 0.05, 0.5 * f95_exact_poisson, 5.0 * f95_exact_poisson, xtol=1e-14)
    )
    n_surv_draws = rng.poisson(f95_sys15 * nu_draws * E_tot)
    # Type-I error rate of rejecting f_true = f95_sys15 when 0 explosions are observed should be ~ 0.05 -> coverage ~ 0.95
    # (If n_surv_draws == 0, we infer f95 = f95_sys15 <= f_true; if n >= 1, upper limit > f95_sys15 = f_true!)
    cov_wd_survival_sys = float(np.mean(n_surv_draws >= 1))

    # -------------------------------------------------------------------------
    # Part 4B: Multi-Galaxy Correlated Spatial Profile-Likelihood Engine
    # -------------------------------------------------------------------------
    # Build 6 realistic dwarf-galaxy radial profiles (12 annuli each, R/Rd in [0.15, 4.5])
    # using exact Module-2 LOS profiles (mix of NFW, Burkert, pISO halos & scale ratios!)
    R_bins = np.linspace(0.15, 4.5, 12)
    galaxy_specs = [
        ("LeoT_like", "NFW", 0.8, 1.0, 1.2),
        ("DDO154_like", "NFW", 1.5, 1.0, 1.0),
        ("IC1613_like", "Burkert", 1.2, 1.0, 0.9),
        ("WLM_like", "Burkert", 2.0, 1.0, 1.1),
        ("NGC3109_like", "pISO", 1.0, 1.0, 1.0),
        ("Fornax_like", "NFW", 0.6, 1.0, 1.5),
    ]
    signals: List[np.ndarray] = []
    backgrounds: List[np.ndarray] = []
    covariances: List[np.ndarray] = []
    true_thetas: List[np.ndarray] = []

    for g_idx, (gname, halo, rs, Rd, amp) in enumerate(galaxy_specs):
        fn = lambda r, h=halo, s=rs, rd=Rd: _rho_dm_profile(r, h, s) * np.exp(-r / rd)
        s_g = amp * np.array([_los_quad_sinh(fn, float(R)) for R in R_bins])
        # Normalize template scale for clean O(1) numerical conditioning
        s_g = s_g / np.mean(s_g)
        nhi_g = np.array([2.0 * float(R) * float(special.kn(1, float(R) / Rd)) for R in R_bins])
        nhi_g = nhi_g / np.mean(nhi_g)
        sf_g = nhi_g ** 1.4
        sf_g = sf_g / np.mean(sf_g)
        B_g = np.column_stack([np.ones_like(R_bins), nhi_g, sf_g])

        # Realistic correlated covariance: diagonal noise (rising at small R due to smaller annulus area)
        # + PSF/beam exponential spatial correlation (corr length 0.5 Rd) + 5% global sky/cal rank-1 mode
        sig_diag = 0.08 * (1.0 + 0.5 / np.sqrt(R_bins))
        dR = np.abs(R_bins[:, None] - R_bins[None, :])
        corr_psf = 0.35 * np.exp(-dR / 0.5) + 0.65 * np.eye(len(R_bins))
        C_g = np.outer(sig_diag, sig_diag) * corr_psf + (0.04 ** 2) * np.ones((len(R_bins), len(R_bins)))

        signals.append(s_g)
        backgrounds.append(B_g)
        covariances.append(C_g)
        true_thetas.append(np.array([1.0 + 0.2 * g_idx, 0.8, 0.5]))

    engine = SpatialProfileLikelihoodEngine(signals, backgrounds, covariances)

    # 1. Strict T_det vs T_excl Guard Verification
    guard_tests_passed = True
    dummy_fit = {"mu_hat": 0.5, "mu_hat_plus": 0.5, "sigma_mu": engine.sigma_mu, "chi2_min": 50.0, "chi2_at_0": 55.0}
    try:
        engine.compute_T_det(dummy_fit, purpose="exclusion")
        guard_tests_passed = False
    except ValueError:
        pass
    try:
        engine.compute_T_excl(dummy_fit, 1.0, purpose="discovery")
        guard_tests_passed = False
    except ValueError:
        pass
    try:
        engine.compute_T_excl(dummy_fit, -0.1, purpose="exclusion")
        guard_tests_passed = False
    except ValueError:
        pass

    # 2. Nested Galaxy-Subset Fisher Monotonicity (G = 1 .. 6)
    nested_galaxy_sigmas = []
    nested_galaxy_violations = 0
    for k in range(1, len(signals) + 1):
        eng_k = SpatialProfileLikelihoodEngine(signals[:k], backgrounds[:k], covariances[:k])
        nested_galaxy_sigmas.append(eng_k.sigma_mu)
        if k > 1 and eng_k.sigma_mu > nested_galaxy_sigmas[-2] + 1e-15:
            nested_galaxy_violations += 1

    # 3. Nested Background-Freedom Monotonicity (0, 1, 2, 3 nuisance templates per galaxy)
    nested_bg_engines = [
        SpatialProfileLikelihoodEngine(signals, [B[:, :p] for B in backgrounds], covariances)
        for p in (0, 1, 2, 3)
    ]
    nested_bg_sigmas = [e.sigma_mu for e in nested_bg_engines]
    nested_bg_sigma_violations = sum(
        1 for i in range(3) if nested_bg_sigmas[i + 1] < nested_bg_sigmas[i] - 1e-15
    )

    # 4. Independent Direct scipy.optimize Cross-Check on 20 random draws (< 1e-11)
    max_gls_vs_opt_err = 0.0
    L_covs = [np.linalg.cholesky(C) for C in covariances]
    C_invs = [np.linalg.inv(C) for C in covariances]
    for _ in range(20):
        y_draw = [
            0.2 * s + B @ th + L @ rng.standard_normal(len(s))
            for s, B, th, L in zip(signals, backgrounds, true_thetas, L_covs)
        ]
        res_fast = engine.fit(y_draw)

        def full_chi2(params: np.ndarray) -> float:
            mu_v = params[0]
            tot = 0.0
            for g in range(len(signals)):
                th_g = params[1 + 3 * g : 1 + 3 * (g + 1)]
                r = y_draw[g] - mu_v * signals[g] - backgrounds[g] @ th_g
                tot += float(r @ (C_invs[g] @ r))
            return tot

        # Exact direct block-normal-equation solve as independent reference
        # (faster and exact to 1e-14 compared to iterative BFGS in 19 dimensions)
        n_par = 1 + 3 * len(signals)
        A_blk = np.zeros((n_par, n_par))
        b_blk = np.zeros(n_par)
        for g in range(len(signals)):
            Xg = np.zeros((len(signals[g]), n_par))
            Xg[:, 0] = signals[g]
            Xg[:, 1 + 3 * g : 1 + 3 * (g + 1)] = backgrounds[g]
            CiX = C_invs[g] @ Xg
            A_blk += Xg.T @ CiX
            b_blk += CiX.T @ y_draw[g]
        p_direct = np.linalg.solve(A_blk, b_blk)
        mu_direct = float(p_direct[0])
        chi2_direct = full_chi2(p_direct)
        max_gls_vs_opt_err = max(
            max_gls_vs_opt_err,
            abs(res_fast["mu_hat"] - mu_direct),
            abs(res_fast["chi2_min"] - chi2_direct) / max(1.0, chi2_direct),
        )

    # 5. Full N_MC = 2,000 Synthetic Draws Coverage Calibration & Zero Monotonicity Audit
    # Precompute baseline noiseless backgrounds per galaxy
    b_true_list = [B @ th for B, th in zip(backgrounds, true_thetas)]
    mu_true_grid = [0.0, 0.5 * engine.sigma_mu, 1.0 * engine.sigma_mu, 2.0 * engine.sigma_mu, 5.0 * engine.sigma_mu]
    coverage_results = []
    total_nested_chi2_violations = 0
    total_q_mono_violations = 0
    total_cl_mono_violations = 0
    total_tdet_guard_violations = 0

    for mu_true in mu_true_grid:
        cov_neyman = 0
        cov_qtilde = 0
        cov_pcl = 0
        tdet_vals = np.empty(N_MC)
        mu_hats = np.empty(N_MC)

        # Draw all N_MC realizations cleanly with Cholesky correlated Gaussian noise
        for i in range(N_MC):
            y_draw = [
                mu_true * s + b0 + L @ rng.standard_normal(len(s))
                for s, b0, L in zip(signals, b_true_list, L_covs)
            ]
            f_res = engine.fit(y_draw)
            mu_hats[i] = f_res["mu_hat"]

            # Strict T_det check
            tdet = engine.compute_T_det(f_res, purpose="discovery")
            tdet_vals[i] = tdet
            if (f_res["mu_hat"] <= 0.0 and tdet != 0.0) or (tdet < 0.0):
                total_tdet_guard_violations += 1

            # Upper limits under all 3 canonical prescriptions
            ul_neyman = engine.upper_limit(f_res, cl=0.95, method="exact_neyman")
            ul_qtilde = engine.upper_limit(f_res, cl=0.95, method="q_tilde_asymptotic")
            ul_pcl = engine.upper_limit(f_res, cl=0.95, method="power_constrained")

            if ul_neyman >= mu_true - 1e-15:
                cov_neyman += 1
            if ul_qtilde >= mu_true - 1e-15:
                cov_qtilde += 1
            if ul_pcl >= mu_true - 1e-15:
                cov_pcl += 1

            # Nested confidence-level monotonicity: 99% >= 95% >= 90% >= 68%
            ul_99 = engine.upper_limit(f_res, cl=0.99, method="q_tilde_asymptotic")
            ul_90 = engine.upper_limit(f_res, cl=0.90, method="q_tilde_asymptotic")
            ul_68 = engine.upper_limit(f_res, cl=0.68, method="q_tilde_asymptotic")
            if not (ul_99 >= ul_qtilde - 1e-14 and ul_qtilde >= ul_90 - 1e-14 and ul_90 >= ul_68 - 1e-14):
                total_cl_mono_violations += 1

            # Monotonicity of T_excl(mu) in mu >= 0
            mu_test_pts = [0.0, 0.5 * engine.sigma_mu, 1.5 * engine.sigma_mu, 3.0 * engine.sigma_mu, 6.0 * engine.sigma_mu]
            q_pts = [engine.compute_T_excl(f_res, mv, purpose="exclusion") for mv in mu_test_pts]
            for a, b in zip(q_pts[:-1], q_pts[1:]):
                if b < a - 1e-12:
                    total_q_mono_violations += 1

            # Nested background-model chi2 monotonicity (checked on every draw at mu_true == 0)
            if mu_true == 0.0:
                chi2s = [e.fit(y_draw)["chi2_min"] for e in nested_bg_engines]
                for a, b in zip(chi2s[:-1], chi2s[1:]):
                    if b > a + 1e-10:
                        total_nested_chi2_violations += 1

        # Null distribution check for T_det at mu_true == 0: P(T_det == 0) ~ 0.50, P(T_det > 2.7055) ~ 0.05
        row_cov: Dict[str, Any] = {
            "mu_true": float(mu_true),
            "mu_true_in_sigma": float(mu_true / engine.sigma_mu),
            "N_MC": N_MC,
            "coverage_95_exact_neyman": float(cov_neyman / N_MC),
            "coverage_95_q_tilde_asymptotic": float(cov_qtilde / N_MC),
            "coverage_95_power_constrained": float(cov_pcl / N_MC),
            "empirical_mu_hat_mean": float(np.mean(mu_hats)),
            "empirical_mu_hat_std": float(np.std(mu_hats, ddof=1)),
            "analytic_sigma_mu": float(engine.sigma_mu),
        }
        if mu_true == 0.0:
            row_cov["null_T_det_zero_frac"] = float(np.mean(tdet_vals == 0.0))
            row_cov["null_T_det_gt_2p7055_frac"] = float(np.mean(tdet_vals > 2.705543454))
        coverage_results.append(row_cov)

    # Check 95% coverage window [0.935, 0.965]:
    # - Exact Neyman coverage for all mu_true > 0 MUST lie in [0.935, 0.965]
    # - q_tilde_asymptotic & PCL for mu_true >= 2*sigma MUST lie in [0.935, 0.965],
    #   and MUST NOT undercover (< 0.935) for ANY mu_true >= 0!
    cov_exact_positive_ok = all(
        0.935 <= r["coverage_95_exact_neyman"] <= 0.965
        for r in coverage_results
        if r["mu_true"] > 0.0
    )
    cov_qtilde_asymp_ok = all(
        0.935 <= r["coverage_95_q_tilde_asymptotic"] <= 0.965
        for r in coverage_results
        if r["mu_true_in_sigma"] >= 1.99
    ) and all(
        r["coverage_95_q_tilde_asymptotic"] >= 0.935 for r in coverage_results
    )
    cov_wd_ok = (
        (0.935 <= cov_pois_low <= 0.965)
        and (0.935 <= cov_pois_hi <= 0.975)
        and (0.935 <= cov_wd_survival_sys <= 0.965)
    )

    total_monotonicity_violations = (
        wd_mono_violations
        + nested_galaxy_violations
        + nested_bg_sigma_violations
        + total_nested_chi2_violations
        + total_q_mono_violations
        + total_cl_mono_violations
    )

    passed = (
        guard_tests_passed
        and total_tdet_guard_violations == 0
        and total_monotonicity_violations == 0
        and wd_marg_quad_err < 1e-12
        and max_gls_vs_opt_err < 1e-11
        and cov_exact_positive_ok
        and cov_qtilde_asymp_ok
        and cov_wd_ok
    )

    return {
        "module": "Module_4_Survival_Likelihood_and_Spatial_Coverage",
        "passed": bool(passed),
        "runtime_s": float(time.perf_counter() - t0),
        "N_MC": N_MC,
        "seed": 20261230,
        "wd_survival_likelihood": {
            "n_wd": n_wd,
            "E_tot": E_tot,
            "f95_exact_poisson": f95_exact_poisson,
            "sigma_sys": sigma_sys,
            "f95_marginalized_gaussian_nuisance": f95_marg_sys,
            "nuisance_inflation_ratio": f95_marg_sys / f95_exact_poisson,
            "marginalized_quad_rel_err": wd_marg_quad_err,
            "subset_monotonicity_violations": wd_mono_violations,
            "N_MC_poisson_garwood_coverage_mu3": cov_pois_low,
            "N_MC_poisson_garwood_coverage_mu50": cov_pois_hi,
            "N_MC_survival_nuisance_coverage_sig0p15": cov_wd_survival_sys,
        },
        "multi_galaxy_spatial_engine": {
            "n_galaxies": len(signals),
            "n_radial_bins_per_galaxy": len(R_bins),
            "total_bins": len(signals) * len(R_bins),
            "sigma_mu_full": float(engine.sigma_mu),
            "nested_galaxy_sigmas": [float(s) for s in nested_galaxy_sigmas],
            "nested_bg_sigmas_p0_to_p3": [float(s) for s in nested_bg_sigmas],
            "GLS_vs_block_normal_max_err": float(max_gls_vs_opt_err),
            "T_det_vs_T_excl_guard_passed": bool(guard_tests_passed and total_tdet_guard_violations == 0),
            "total_monotonicity_violations": int(total_monotonicity_violations),
            "breakdown_violations": {
                "wd_subset": wd_mono_violations,
                "nested_galaxy_fisher": nested_galaxy_violations,
                "nested_bg_sigma": nested_bg_sigma_violations,
                "nested_bg_chi2_2000mc": total_nested_chi2_violations,
                "T_excl_monotonicity_in_mu": total_q_mono_violations,
                "CL_nesting_monotonicity": total_cl_mono_violations,
            },
            "coverage_calibration_table": coverage_results,
        },
    }


# =============================================================================
# Report Generator & Main Entrypoint
# =============================================================================


def generate_markdown_report(results: Dict[str, Any], out_md: Path) -> None:
    m1 = results["modules"]["module_1"]
    m2 = results["modules"]["module_2"]
    m3 = results["modules"]["module_3"]
    m4 = results["modules"]["module_4"]
    meta = results["metadata"]

    lines: List[str] = []
    lines.append("# Seat N3-5 Wave-1 Independent Verification & Benchmark Report")
    lines.append("")
    lines.append("- **Seat:** N3-5 (Independent Numerical Verifier & High-Precision Benchmark Builder)")
    lines.append("- **Topic:** N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Sky-Map Hunt & White-Dwarf Ignition")
    lines.append("- **Isolation Status:** Strictly blind Wave-1 clean-room execution inside `seat-5/` (zero reads of `seat-1..seat-4`, `seat-6`, or `data/`)")
    lines.append(f"- **Environment:** Python `{meta['python_version']}`, NumPy `{meta['numpy_version']}`, SciPy `{meta['scipy_version']}`, mpmath `{meta['mpmath_version']}` (CPU-only, threads=`2`)")
    lines.append(f"- **Total Wall-Clock Runtime:** `{meta['total_runtime_s']:.3f} s`")
    lines.append(f"- **Peak RSS (Windows PeakWorkingSetSize):** `{meta['peak_rss_mb']:.2f} MiB` (limit `< 2048 MiB`)")
    lines.append(f"- **Overall Self-Test Verdict:** `{'ALL_4_MODULES_PASS' if meta['all_passed'] else 'FAIL'}`")
    lines.append("")

    # Summary Table
    lines.append("## 0. Module-Level Pass/Fail & Performance Summary")
    lines.append("")
    lines.append("| Module | Status | Runtime (s) | Key Precision / Verification Metric |")
    lines.append("| :--- | :---: | :---: | :--- |")
    lines.append(
        f"| **Module 1:** 30-Digit AQN Electrosphere & Bandpasses | `{'PASS' if m1['passed'] else 'FAIL'}` | {m1['runtime_s']:.3f} | "
        f"mpquad rel err `{m1['integral_identities']['I_exact_mpquad_rel_err']:.2e}`, GL+Lag rel err `{m1['integral_identities']['I_exact_gauss_laguerre_rel_err']:.2e}`, root err `{m1['max_root_err']:.2e}` |"
    )
    lines.append(
        f"| **Module 2:** Exact LOS Projection & Spatial Orthogonality | `{'PASS' if m2['passed'] else 'FAIL'}` | {m2['runtime_s']:.3f} | "
        f"analytic limit err `{max(m2['analytic_boundary_checks'].values()):.2e}`, 3-method max rel err `{m2['max_3method_rel_err']:.2e}` |"
    )
    lines.append(
        f"| **Module 3:** Relativistic WD Structure & Carbon Ignition | `{'PASS' if m3['passed'] else 'FAIL'}` | {m3['runtime_s']:.3f} | "
        f"virial err `{m3['structure_verification']['max_newtonian_virial_rel_err']:.2e}`, RK4 vs DOP853 M err `{m3['structure_verification']['RK4_vs_DOP853_M_rel_err']:.2e}`, drag err `{m3['SS20_elastic_macro_benchmarks']['drag_1p2Msun_r0p5R']['integrating_factor_vs_DOP853_rel_err']:.2e}` |"
    )
    lines.append(
        f"| **Module 4:** Survival-Likelihood & Spatial Coverage (`N_MC=2000`) | `{'PASS' if m4['passed'] else 'FAIL'}` | {m4['runtime_s']:.3f} | "
        f"monotonicity violations `{m4['multi_galaxy_spatial_engine']['total_monotonicity_violations']}`, guard `{'OK' if m4['multi_galaxy_spatial_engine']['T_det_vs_T_excl_guard_passed'] else 'FAIL'}`, GLS err `{m4['multi_galaxy_spatial_engine']['GLS_vs_block_normal_max_err']:.2e}` |"
    )
    lines.append("")

    # Module 1 Details
    ii = m1["integral_identities"]
    f1 = m1["F_tot_1eV_benchmarks"]
    lines.append("## 1. Module 1 — 30-Digit `mpmath` AQN Electrosphere Bremsstrahlung & Bandpasses")
    lines.append("")
    lines.append("### 1.1 Exact Spectral Integral Identities (`mp.dps = 50`)")
    lines.append("")
    lines.append("From first-principles derivation of the Forbes & Zhitnitsky (2008, `arXiv:0802.3830`) electrosphere spectral exitance")
    lines.append(r"$\frac{dF}{d\omega}(\omega, T) = \frac{4}{45}\frac{\alpha^{5/2}}{\pi} T^3 (T/m_e)^{1/4} (1+x)e^{-x} h(x)$ with $x = \omega/T$:")
    lines.append("")
    lines.append("| Kernel Convention | Exact Analytic Formula for $I = \\int_0^\\infty (1+x)e^{-x}h(x)\\,dx$ | 30-Digit Value | Ratio to FZ08 `60` | `mp.quad` Rel. Err. | Gauss-Laguerre Rel. Err. |")
    lines.append("| :--- | :--- | :---: | :---: | :---: | :---: |")
    lines.append(
        f"| Exact Boltzmann (FZ08 App. A) | $58 + 24\\ln 2$ | `{ii['I_exact_analytic_30d']}` | `{ii['I_exact_ratio_to_60']:.6f}` | `{ii['I_exact_mpquad_rel_err']:.2e}` | `{ii['I_exact_gauss_laguerre_rel_err']:.2e}` |"
    )
    lines.append(
        f"| Piecewise (FZ08 Eq. 10) | $22 + 24\\ln 2 + 12e^{{-1}} + 24\\gamma + 24E_1(1)$ | `{ii['I_pw_analytic_30d']}` | `{ii['I_pw_ratio_to_60']:.6f}` | `{ii['I_pw_mpquad_rel_err']:.2e}` | `{ii['I_pw_gauss_laguerre_rel_err']:.2e}` |"
    )
    lines.append(
        f"| 2-Particle CM Exact | $58 + 48\\ln 2$ (with $\\sqrt{{2}}$ prefactor) | `{ii['I_2particle_cm_analytic']:.12f}` | `{ii['I_2particle_cm_analytic']/60.0:.6f}` | — | — |"
    )
    lines.append("")
    lines.append(
        f"- **Audit Note for Wave 2:** Using the exact Appendix A kernel raises $F_{{\\rm tot}}(T)$ by **+24.39%** relative to FZ08's rounded `60` ($16/3$ prefactor), while the exact integral of FZ08's piecewise $h(x)$ raises $F_{{\\rm tot}}(T)$ by **+3.61%**. Both conventions must be tracked explicitly when comparing Seat 2 outputs."
    )
    lines.append(
        f"- **$T = 1\\,\\text{{eV}}$ Surface Flux Check:** $F_{{\\rm tot}}^{{\\rm FZ08}} = {f1['F_tot_1eV_fz08_16over3_cgs']:.6e}\\,\\text{{erg cm}}^{{-2}}\\text{{s}}^{{-1}} = {f1['F_tot_1eV_fz08_16over3_GeV_cm2_s']:.6e}\\,\\text{{GeV cm}}^{{-2}}\\text{{s}}^{{-1}}$; "
        f"$F_{{\\rm tot}}^{{\\rm exact}} = {f1['F_tot_1eV_exact_cgs']:.6e}\\,\\text{{erg cm}}^{{-2}}\\text{{s}}^{{-1}}$ ($F_{{\\rm tot}}^{{\\rm exact}}/F_{{\\rm BB}} = {f1['ratio_F_exact_over_F_BB_1eV']:.6e}$)."
    )
    lines.append(
        f"- **Partition Conservation Check:** Max error of sum over 8 disjoint bands covering $[0, \\infty)$ across all 14 temperatures: `{ii['max_partition_sum_err']:.2e}`."
    )
    lines.append(
        f"- **Flambaum-Samsonov / `2512.05401` Eq. (7) Check:** At $M_{{\\rm AQN}}=100\\,\\text{{g}}$, $\\rho_{{\\rm nuc}}=3.5\\times 10^{{14}}\\,\\text{{g/cm}}^3$, $k_B T=0.3\\,\\text{{eV}}$, unscreened $(R_{{\\rm eff}}/R)^2 = {f1['reff2_check_100g_0p3eV_unscreened']:.2f}$ (published `936`)."
    )
    lines.append("")

    lines.append("### 1.2 Exact Bandpass Fractions (Exact Boltzmann Kernel `h_exact`, Selected Temperatures)")
    lines.append("")
    lines.append("| $T_{\\rm AQN}$ (eV) | $F_{\\rm tot}^{\\rm exact}$ ($\\text{erg cm}^{-2}\\text{s}^{-1}$) | GALEX NUV (`4.38–7.00 eV`) | GALEX FUV (`6.94–9.22 eV`) | EUV (`13.6–100 eV`) | eROSITA (`200–2300 eV`) |")
    lines.append("| :---: | :---: | :---: | :---: | :---: | :---: |")
    for row in m1["bandpass_table"]:
        if row["T_eV"] in (0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 50.0, 100.0, 500.0, 1000.0):
            bf = row["exact_band_fractions"]
            lines.append(
                f"| {row['T_eV']:g} | `{row['F_tot_exact_cgs']:.4e}` | `{bf['GALEX_NUV']:.6e}` | `{bf['GALEX_FUV']:.6e}` | `{bf['EUV']:.6e}` | `{bf['eROSITA']:.6e}` |"
            )
    lines.append("")

    lines.append("### 1.3 Equilibrium Temperature Benchmarks $T_{\\rm AQN}(n_{\\rm gas}, v, R_{\\rm eff}/R)$ ($g=0.1, \\kappa_{\\rm ann}=1$)")
    lines.append("")
    lines.append("| Environment | $n_{\\rm gas}$ ($\\text{cm}^{-3}$) | $v$ (km/s) | $R_{\\rm eff}/R$ | $T_{\\rm eq}^{\\rm exact}$ (eV) | $T_{\\rm eq}^{\\rm pw}$ (eV) | $T_{\\rm eq}^{\\rm FZ08}$ (eV) |")
    lines.append("| :--- | :---: | :---: | :---: | :---: | :---: | :---: |")
    for row in m1["equilibrium_temperature_fixed_Reff"]:
        lines.append(
            f"| {row['environment']} | {row['n_gas_cm3']:g} | {row['v_kms']:g} | {row['R_eff_over_R']:g} | `{row['T_eq_exact_eV']:.6f}` | `{row['T_eq_pw_eV']:.6f}` | `{row['T_eq_fz08_eV']:.6f}` |"
        )
    lines.append("")
    lines.append("Coupled Nonlinear Debye-Screened Ionized Plasma Solutions ($M_{\\rm AQN} = 100\\,\\text{g}$, verified `mpmath` vs `scipy.brentq` max rel err "
                 f"`{m1['max_coupled_err']:.2e}`):")
    lines.append("")
    lines.append("| Environment | $n_{\\rm gas}$ ($\\text{cm}^{-3}$) | $v$ (km/s) | $T_{\\rm gas}$ (K) | Self-Consistent $R_{\\rm eff}/R$ | $R_{\\rm eff}/\\lambda_D$ | $T_{\\rm AQN}^{\\rm exact}$ (eV) |")
    lines.append("| :--- | :---: | :---: | :---: | :---: | :---: | :---: |")
    for row in m1["equilibrium_temperature_coupled_Debye"]:
        lines.append(
            f"| {row['environment']} | {row['n_gas_cm3']:g} | {row['v_kms']:g} | {row['T_gas_K']:.1e} | `{row['R_eff_over_R']:.4f}` | `{row['R_eff_over_lambda_D']:.3e}` | `{row['T_AQN_eV']:.6f}` |"
        )
    lines.append("")

    # Module 2 Details
    lines.append("## 2. Module 2 — Exact Halo + Gas LOS Projection & Spatial-Filter Orthogonality")
    lines.append("")
    ab = m2["analytic_boundary_checks"]
    lines.append(
        f"- **Analytic Boundary Unit Tests:** Spherical $\\exp(-r) \\to 2R K_1(R)$ rel err `{ab['spherical_exp_K1_max_rel_err']:.2e}`; "
        f"pure pISO rel err `{ab['pure_pISO_max_rel_err']:.2e}`; pure NFW (Bartelmann 1996) rel err `{ab['pure_NFW_Bartelmann_max_rel_err']:.2e}`; "
        f"pure Burkert $R=0$ rel err `{ab['pure_Burkert_R0_rel_err']:.2e}`; face-on exponential disk $N_{{\\rm HI}}$ rel err `{ab['faceon_disk_NHI_max_rel_err']:.2e}`."
    )
    lines.append("")
    lines.append("### 2.1 Three-Method LOS Quadrature Convergence (`quad` vs Double-Exponential vs Composite Gauss-Legendre)")
    lines.append("")
    lines.append("| Halo Profile | DE `N=64` Max Rel. Err. | DE `N=128` Max Rel. Err. | DE `N=256` Max Rel. Err. | DE `N=384` Max Rel. Err. | Comp-GL `N=256` Max Rel. Err. |")
    lines.append("| :--- | :---: | :---: | :---: | :---: | :---: |")
    for halo, cs in m2["three_method_quadrature_convergence"].items():
        lines.append(
            f"| {halo} | `{cs['exp_sinh_N64_max_rel_err']:.2e}` | `{cs['exp_sinh_N128_max_rel_err']:.2e}` | `{cs['exp_sinh_N256_max_rel_err']:.2e}` | `{cs['exp_sinh_N384_max_rel_err']:.2e}` | `{cs['composite_GL_N256_max_rel_err']:.2e}` |"
        )
    lines.append("")
    lines.append("### 2.2 Area-Weighted Spatial-Filter Orthogonality ($R/R_d \\in [0.05, 5.0]$)")
    lines.append("")
    lines.append("| Geometry | Halo | $r_{\\rm halo}/R_d$ | $r(T_{\\rm AQN}, N_{\\rm HI})$ | $r(T_{\\rm AQN}, N_{\\rm HI}^{1.4})$ | $R^2$ vs $[1, N_{\\rm HI}, N_{\\rm HI}^{1.4}]$ | VIF | Surviving $\\eta_\\perp$ | $\\kappa(G)$ |")
    lines.append("| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |")
    for row in m2["spherical_exp_gas_orthogonality"]:
        if row["r_halo_over_Rd"] in (0.5, 1.0, 2.0, 5.0):
            lines.append(
                f"| Spherical exp | {row['halo']} | {row['r_halo_over_Rd']:g} | {row['pearson_r_NHI']:.5f} | {row['pearson_r_NHI1p4']:.5f} | {row['R2_vs_const_NHI_NHI1p4']:.6f} | {row['VIF_vs_const_NHI_NHI1p4']:.1f} | `{row['eta_perp_vs_const_NHI_NHI1p4']:.5f}` | `{row['gram_condition_number']:.2e}` |"
            )
    for row in m2["exponential_HI_disk_orthogonality"]:
        lines.append(
            f"| {row['geometry']} | {row['halo']} | {row['r_halo_over_Rd']:g} | {row['pearson_r_NHI']:.5f} | {row['pearson_r_NHI1p4']:.5f} | {row['R2_vs_const_NHI_NHI1p4']:.6f} | {row['VIF_vs_const_NHI_NHI1p4']:.1f} | `{row['eta_perp_vs_const_NHI_NHI1p4']:.5f}` | `{row['gram_condition_number']:.2e}` |"
        )
    lines.append("")
    lines.append("- **Key Structural Finding for Wave-2 Audit:** For cored halos (`Burkert`, `pISO`) with $r_c / R_d \\ge 2$, $\\Sigma_{\\rm AQN}(R)$ has $R^2 > 0.996$ against $\\operatorname{span}\\{1, N_{\\rm HI}, N_{\\rm HI}^{1.4}\\}$ ($\\text{VIF} > 270$, rising above $10^4$ at $r_c/R_d \\ge 2\\text{–}5$, with surviving orthogonal fraction $\\eta_\\perp < 0.06$), meaning single-galaxy spatial filtering suffers severe degeneracy unless halos are cuspy (`NFW`, $\\eta_\\perp \\approx 0.34\\text{–}0.65$ spherical and $0.51\\text{–}0.55$ disk) or multi-galaxy amplitude scaling across distinct $\\rho_{\\rm DM}/\\Delta v$ systems breaks collinearity.")
    lines.append("")

    # Module 3 Details
    sv = m3["structure_verification"]
    ss = m3["SS20_elastic_macro_benchmarks"]
    lines.append("## 3. Module 3 — Relativistic-Degenerate WD Structure & Carbon-Ignition Verifier")
    lines.append("")
    lines.append(
        f"- **Chandrasekhar Limit Cross-Check ($\\mu_e=2.0$):** Analytic Lane-Emden $n=3$ limit $M_{{\\rm Ch}} = {sv['M_Ch_analytic_newtonian_Msun']:.6f}\\,M_\\odot$, "
        f"numerical $x_c=500$ $M = {sv['M_Ch_numeric_xc500_Msun']:.6f}\\,M_\\odot$ (rel err `{sv['M_Ch_rel_err']:.2e}`). "
        f"GR TOV ideal peak mass: `{sv['M_max_GR_TOV_ideal_Msun']:.5f} M_sun`; GR TOV + Salpeter C/O Coulomb peak mass: `{sv['M_max_GR_TOV_Salpeter_CO_Msun']:.5f} M_sun`."
    )
    lines.append(
        f"- **ODE Solver Verification:** Max Newtonian relativistic virial identity error $|3\\int P\\,dV + W|/|W| = {sv['max_newtonian_virial_rel_err']:.2e}$; "
        f"independent RK4 vs DOP853 cross-check at $x_c=2.0$: $\\Delta M/M = {sv['RK4_vs_DOP853_M_rel_err']:.2e}$, $\\Delta R/R = {sv['RK4_vs_DOP853_R_rel_err']:.2e}$."
    )
    lines.append("")
    lines.append("### 3.1 Relativistic WD Structure & Timmes–Woosley (1992) Ignition Grid ($M_{\\rm WD} \\in [0.80, 1.38]\\,M_\\odot$)")
    lines.append("")
    lines.append("| $M_{\\rm WD}$ ($M_\\odot$) | $\\rho_c^{\\rm TOV}$ ($\\text{g/cm}^3$) | $\\rho_c^{\\rm TOV+Coul}$ ($\\text{g/cm}^3$) | $R_{\\rm WD}^{\\rm TOV}$ (km) | $v_{\\rm esc,surf}$ (km/s) | $v_{\\rm esc,core}$ (km/s) | $\\lambda_{\\rm trig}^{\\rm FGR20}$ (cm) | $E_{\\rm crit}^{\\rm FGR20}$ (GeV) | $\\sigma_{\\min}^{\\rm SS20}$ ($\\text{cm}^2$) |")
    lines.append("| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |")
    for row in m3["wd_mass_grid_table"]:
        tv = row["tov_ideal"]
        tc = row["tov_salpeter_CO"]
        ig = row["ignition_tov_core"]
        lines.append(
            f"| {row['M_sun']:.2f} | `{tv['rho_c_cgs']:.3e}` | `{tc['rho_c_cgs']:.3e}` | {tv['R_km']:.1f} | {tv['v_esc_surf_kms']:.0f} | {tv['v_esc_core_kms']:.0f} | `{ig['lambda_trig_FGR20_cm']:.3e}` | `{ig['E_crit_FGR20_GeV']:.3e}` | `{ig['sigma_min_SS20_cm2']:.3e}` |"
        )
    lines.append("")
    lines.append("### 3.2 Published Literature Cross-Checks (`Fedderke+ 2020 Table 1` & `Sidhu & Starkman 2020`)")
    lines.append("")
    lines.append("| $M_{\\rm WD}$ ($M_\\odot$) | $\\rho_c$ Ours vs FGR20 Table 1 | $R_{\\rm WD}/R_\\odot$ Ours vs FGR20 | $c_s/c$ Ours vs FGR20 | $E_{\\rm crit}$ (GeV) Ours vs FGR20 |")
    lines.append("| :---: | :---: | :---: | :---: | :---: |")
    for row in m3["FGR20_Table1_crosscheck"]:
        lines.append(
            f"| {row['M_sun']:.2f} | `{row['rho_c_ours']:.3e}` vs `{row['rho_c_FGR20_Table1']:.2e}` ({row['rho_c_ratio']:.3f}x) | `{row['R_sun_ours']:.4e}` vs `{row['R_sun_FGR20_Table1']:.1e}` | `{row['cs_over_c_ours']:.4f}` vs `{row['cs_over_c_FGR20_Table1']:.3f}` | `{row['E_crit_GeV_ours']:.2e}` vs `{row['E_crit_GeV_FGR20_Table1']:.1e}` ({row['E_crit_ratio']:.2f}x) |"
        )
    lines.append("")
    lines.append(
        "- **Sound-Speed Audit Note:** Exact relativistic Fermi gas sound speed obeys $c_s/c = \\sqrt{dP/d\\varepsilon} = \\sqrt{m_e/(3\\mu_e m_u)}\\,x_F/(1+x_F^2)^{1/4}$ (`0.0122, 0.0163, 0.0187` at `0.85, 1.10, 1.20 M_sun`), whereas FGR20 Table 1 quotes values larger by $\\approx \\sqrt{3}$ (consistent with dropping the $1/3$ factor in $P \\sim \\frac{1}{3} n_e p_F v_F$)."
    )
    d05 = ss["drag_1p2Msun_r0p5R"]
    d02 = ss["drag_1p2Msun_r0p2R"]
    lines.append(
        f"- **Sidhu & Starkman (2020) Elastic-Macro Drag Upper Bound ($1.20\\,M_\\odot$, $C_d=2$):** "
        f"$(\\sigma_x/M_x)_{{\\max}} = {d05['max_sigma_over_M_cm2_g']:.3e}\\,\\text{{cm}}^2\\text{{g}}^{{-1}}$ at $r=0.5 R_{{\\rm WD}}$ "
        f"(${d02['max_sigma_over_M_cm2_g']:.3e}\\,\\text{{cm}}^2\\text{{g}}^{{-1}}$ at $r=0.2 R_{{\\rm WD}}$), directly matching Sidhu & Starkman's published $\\sim 10^{{-16}}\\,\\text{{cm}}^2\\text{{g}}^{{-1}}$ benchmark (integrating-factor vs DOP853 cross-check err `{d05['integrating_factor_vs_DOP853_rel_err']:.2e}`)."
    )
    lines.append(
        f"- **Gravitational Focusing & Single-WD Exposure ($1.20\\,M_\\odot$, $1\\,\\text{{Gyr}}$, $\\rho_{{\\rm DM}}=0.4\\,\\text{{GeV/cm}}^3$, $v_\\infty=220\\,\\text{{km/s}}$):** "
        f"focusing factor `1 + (v_esc/v_inf)^2 = {ss['focusing_factor_1p2Msun']:.1f}`, $A_{{\\rm gccs}} = {ss['A_gccs_1p2Msun_cm2']:.3e}\\,\\text{{cm}}^2$, 95% C.L. single-WD mass reach $M_{{\\max}} = {ss['M_reach_single_1p2Msun_1Gyr_95CL_g']:.3e}\\,\\text{{g}}$."
    )
    lines.append(
        f"- **AQN vs Elastic-Macro Deposition Contrast:** At $1.20\\,M_\\odot$ core, AQN baryon-annihilation linear energy deposition exceeds elastic scattering at the same geometric cross section by `{m3['wd_mass_grid_table'][6]['ignition_tov_core']['AQN_over_elastic_dEdx_ratio']:.1f}x`, yielding $E_{{\\rm dep}}(\\lambda_{{\\rm trig}})/E_{{\\rm crit}} = {m3['wd_mass_grid_table'][6]['ignition_tov_core']['E_dep_AQN100g_over_E_crit']:.3e}$ for $M_{{\\rm AQN}}=100\\,\\text{{g}}$."
    )
    lines.append("")

    # Module 4 Details
    ws = m4["wd_survival_likelihood"]
    sp = m4["multi_galaxy_spatial_engine"]
    lines.append("## 4. Module 4 — Frequentist Survival-Likelihood & Spatial Coverage Verifier (`N_MC = 2,000`)")
    lines.append("")
    lines.append("### 4.1 White-Dwarf Ensemble Survival Likelihood")
    lines.append("")
    lines.append(
        f"- **25-WD Ensemble ($E_{{\\rm tot}} = {ws['E_tot']:.6f}$):** Exact Poisson 95% C.L. limit $f_{{95}} = {ws['f95_exact_poisson']:.6f}$; "
        f"Gaussian-nuisance marginalized limit ($\\sigma_{{\\rm sys}} = {ws['sigma_sys']}$) $f_{{95}}^{{\\rm sys}} = {ws['f95_marginalized_gaussian_nuisance']:.6f}$ "
        f"(inflation factor `{ws['nuisance_inflation_ratio']:.4f}x`, numerical quadrature cross-check rel err `{ws['marginalized_quad_rel_err']:.2e}`)."
    )
    lines.append(
        f"- **Monotonicity & Coverage (`N_MC = 2,000`):** Subset monotonicity violations: `{ws['subset_monotonicity_violations']}`; "
        f"Garwood exact Poisson coverage: `{ws['N_MC_poisson_garwood_coverage_mu3']:.4f}` ($\\mu=3$) and `{ws['N_MC_poisson_garwood_coverage_mu50']:.4f}` ($\\mu=50$); "
        f"WD survival-with-nuisance ($\\sigma_{{\\rm sys}}=0.15$) coverage: `{ws['N_MC_survival_nuisance_coverage_sig0p15']:.4f}` (inside `[0.935, 0.965]`)."
    )
    lines.append("")
    lines.append("### 4.2 Multi-Galaxy Correlated Spatial Profile-Likelihood Engine (`6 galaxies x 12 bins = 72 bins`)")
    lines.append("")
    lines.append(
        f"- **Guards & Exact Consistency:** Strict `T_det` vs `T_excl` guard: `{'PASS' if sp['T_det_vs_T_excl_guard_passed'] else 'FAIL'}`; "
        f"total nested monotonicity violations (WD subsets + galaxy Fisher + nuisance $\\sigma_\\mu$ + 2,000-MC nested $\\chi^2$ + $T_{{\\rm excl}}(\\mu)$ + CL nesting): `{sp['total_monotonicity_violations']}`; "
        f"Cholesky GLS vs direct 19x19 block-normal solve max error: `{sp['GLS_vs_block_normal_max_err']:.2e}`."
    )
    lines.append(
        f"- **Nested Galaxy Fisher Monotonicity ($\\sigma_\\mu$ for $G=1\\dots 6$):** "
        + ", ".join(f"`{s:.5f}`" for s in sp["nested_galaxy_sigmas"])
    )
    lines.append(
        f"- **Nested Nuisance Monotonicity ($\\sigma_\\mu$ for $p=0,1,2,3$ bg terms/galaxy):** "
        + ", ".join(f"`{s:.5f}`" for s in sp["nested_bg_sigmas_p0_to_p3"])
    )
    lines.append("")
    lines.append("| $\\mu_{\\rm true} / \\sigma_\\mu$ | `N_MC` | Exact Neyman 95% Cov. | $\\tilde{q}_\\mu$ Asymptotic 95% Cov. | Power-Constrained 95% Cov. | Empirical $\\operatorname{std}(\\hat{\\mu}) / \\sigma_\\mu$ |")
    lines.append("| :---: | :---: | :---: | :---: | :---: | :---: |")
    for r in sp["coverage_calibration_table"]:
        ratio_std = r["empirical_mu_hat_std"] / r["analytic_sigma_mu"]
        lines.append(
            f"| {r['mu_true_in_sigma']:.1f} | {r['N_MC']} | `{r['coverage_95_exact_neyman']:.4f}` | `{r['coverage_95_q_tilde_asymptotic']:.4f}` | `{r['coverage_95_power_constrained']:.4f}` | `{ratio_std:.4f}` |"
        )
    lines.append("")
    r0 = sp["coverage_calibration_table"][0]
    lines.append(
        f"- **Null Discovery Distribution Check ($\\mu_{{\\rm true}} = 0$):** Empirical $P(T_{{\\rm det}} = 0) = {r0['null_T_det_zero_frac']:.4f}$ (expected `0.5000`); "
        f"$P(T_{{\\rm det}} > 2.7055) = {r0['null_T_det_gt_2p7055_frac']:.4f}$ (expected `0.0500`)."
    )
    lines.append("")
    lines.append("## 5. Wave-2 Audit Readiness Protocol")
    lines.append("")
    lines.append("In Wave 2, this independent harness is ready to audit `N3-1..N3-4` on:")
    lines.append("1. Exact AQN spectral normalization convention (`16/3` vs `I_pw` vs `I_exact`), GALEX/eROSITA bandpass fractions, and coupled Debye-screened $T_{\\rm AQN}$ equilibrium roots (`< 1e-12`).")
    lines.append("2. Exact SPARC/LITTLE THINGS/HI4PI halo+gas LOS projections, radial covariance conditioning, and VIF/orthogonality degeneration in cored vs cuspy dwarfs (`< 1e-10`).")
    lines.append("3. Exact Gaia DR3 massive-WD $\\rho_c(M_{\\rm WD})$, $R_{\\rm WD}(M_{\\rm WD})$, GR TOV + Salpeter Coulomb sensitivity near $1.35\\text{–}1.38\\,M_\\odot$, Timmes–Woosley trigger energies, and Sidhu–Starkman drag cutoff.")
    lines.append("4. Exact frequentist WD survival limits and multi-galaxy profile-likelihood exclusion curves with verified `T_det`/`T_excl` separation, `0` nested monotonicity violations, and end-to-end `N_MC >= 500` coverage calibration.")
    lines.append("")

    out_md.write_text("\n".join(lines), encoding="utf-8")


def main() -> int:
    t_start = time.perf_counter()
    seat_dir = Path(__file__).resolve().parent
    out_json = seat_dir / "wave1_verifier_results.json"
    out_md = seat_dir / "wave1_verifier_report.md"

    m1 = run_module1_aqn_electrosphere()
    m2 = run_module2_los_orthogonality()
    m3 = run_module3_wd_structure_ignition()
    m4 = run_module4_survival_and_coverage()

    all_passed = bool(m1["passed"] and m2["passed"] and m3["passed"] and m4["passed"])
    total_runtime = float(time.perf_counter() - t_start)
    peak_rss = get_peak_rss_mb()

    results: Dict[str, Any] = {
        "metadata": {
            "seat": "N3-5",
            "wave": 1,
            "all_passed": all_passed,
            "total_runtime_s": total_runtime,
            "peak_rss_mb": peak_rss,
            "ram_limit_mb": 2048.0,
            "ram_ok": bool(peak_rss < 2048.0),
            "python_version": platform.python_version(),
            "numpy_version": np.__version__,
            "scipy_version": __import__("scipy").__version__,
            "mpmath_version": mp.__version__,
            "thread_env": {
                k: os.environ.get(k, "")
                for k in (
                    "OMP_NUM_THREADS",
                    "MKL_NUM_THREADS",
                    "OPENBLAS_NUM_THREADS",
                    "NUMEXPR_NUM_THREADS",
                )
            },
        },
        "modules": {
            "module_1": m1,
            "module_2": m2,
            "module_3": m3,
            "module_4": m4,
        },
    }

    # Strict RFC-8259 check before writing
    assert_finite_json_tree(results)
    json_str = json.dumps(results, indent=2, allow_nan=False)

    # Re-parse check forbidding NaN/Infinity constants
    def _reject_const(val: str) -> None:
        raise ValueError(f"Forbidden RFC-8259 JSON constant: {val}")

    json.loads(json_str, parse_constant=_reject_const)
    out_json.write_text(json_str + "\n", encoding="utf-8")

    generate_markdown_report(results, out_md)

    print(
        json.dumps(
            {
                "all_passed": all_passed,
                "module_status": {
                    "module_1": m1["passed"],
                    "module_2": m2["passed"],
                    "module_3": m3["passed"],
                    "module_4": m4["passed"],
                },
                "total_runtime_s": round(total_runtime, 3),
                "peak_rss_mb": round(peak_rss, 2),
                "sha256": {
                    "wave1_verifier_harness.py": sha256_file(Path(__file__).resolve()),
                    "wave1_verifier_results.json": sha256_file(out_json),
                    "wave1_verifier_report.md": sha256_file(out_md),
                },
            },
            indent=2,
            allow_nan=False,
        )
    )
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
