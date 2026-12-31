#!/usr/bin/env python3
"""
Seat N3-4 (Red Team Adversary): Wave-3 Standalone Adversarial Attack Harness
============================================================================
Independently reproduces, verifies, and weaponizes every major Codex Round-1
counterexample (#2, #3, #4, #7, #12, #13, #14, #21, #24, #25, #31, #32, plus
GF21 Q-branch CMD exact fraction and Picker+ 2026 Table I sum) as a clean-room
benchmark suite ready to audit N3-2 and N3-3 Wave-3 rebuilds.

Strict Isolation & Safety:
  - Writes strictly inside seat-4/ (preserves wave1_* and wave2_* untouched).
  - Clean-room first-principles physics (ZERO imports from seat-2 or seat-3;
    imports only seat-1/aqn_data_loader.py to read real catalogs in data/).
  - NEVER reads seat-6/.
  - CPU-only (OMP=MKL=OPENBLAS=NUMEXPR_NUM_THREADS=2), RAM < 2 GB, ZERO GPU.
  - Strict RFC-8259 JSON output (allow_nan=False).
"""

import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import hashlib
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from scipy import integrate, interpolate, optimize, special, stats

BASE_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N3-aqn-skymaps")
SEAT1_DIR = BASE_DIR / "seat-1"
SEAT4_DIR = BASE_DIR / "seat-4"
sys.path.insert(0, str(SEAT1_DIR))
import aqn_data_loader as dl  # noqa: E402

# =============================================================================
# CODATA-2022 / IAU EXACT PHYSICAL CONSTANTS (CLEAN-ROOM)
# =============================================================================
C_CGS = 2.99792458e10
HBAR_CGS = 1.054571817e-27
H_PLANCK_CGS = 2.0 * math.pi * HBAR_CGS
EV_TO_ERG = 1.602176634e-12
GEV_TO_ERG = 1.602176634e-3
K_B_CGS = 1.380649e-16
EV_TO_K = EV_TO_ERG / K_B_CGS
HBAR_C_EV_CM = HBAR_CGS * C_CGS / EV_TO_ERG  # 1.973269804e-5 eV cm
ALPHA_EM = 1.0 / 137.035999084
M_E_G = 9.1093837015e-28
M_E_EV = M_E_G * (C_CGS ** 2) / EV_TO_ERG
M_P_G = 1.67262192369e-24
M_P_EV = M_P_G * (C_CGS ** 2) / EV_TO_ERG
M_U_G = 1.66053906660e-24
G_CGS = 6.67430e-8
M_SUN_G = 1.988409870698051e33
KPC_CM = 3.0856775814913673e21
GYR_S = 3.15576e16
RHO_NUC = 3.5e14
F_ANTI = 0.6

# Radiative & EOS constants
C1_FZ_EFF = 2.0 ** (1.0 / 3.0)
C1_BOLTZMANN = 1.0 / ((2.0 * math.pi) ** 1.5)
EV4_TO_CGS_FLUX = EV_TO_ERG * C_CGS / (HBAR_C_EV_CM ** 3)
F_TOT_FZ_1EV_CGS = (16.0 / (3.0 * math.pi)) * (ALPHA_EM ** 2.5) * ((1.0 / M_E_EV) ** 0.25) * EV4_TO_CGS_FLUX
PREF_BB_CGS = EV_TO_ERG * C_CGS / (4.0 * (math.pi ** 2) * (HBAR_C_EV_CM ** 3))
WP_FS22_EV = 2.0e6
GAM_FS22_EV = 475.0

MU_E_CO = 2.0
Z23_AVG_CO = 0.5 * (6.0 ** (2.0 / 3.0) + 8.0 ** (2.0 / 3.0))
LAMBDA_E_CM = HBAR_CGS / (M_E_G * C_CGS)
A0_CH = (M_E_G * (C_CGS ** 2)) / (24.0 * (math.pi ** 2) * (LAMBDA_E_CM ** 3))
B0_CH = (MU_E_CO * M_U_G) / (3.0 * (math.pi ** 2) * (LAMBDA_E_CM ** 3))

# SPARC/GALEX conversion constants
G_ASTRO = 4.300917270038e-6  # kpc (km/s)^2 / Msun
MSUN_KPC3_TO_G_CM3 = M_SUN_G / (KPC_CM ** 3)
MSUN_PC2_TO_G_CM2 = M_SUN_G / ((KPC_CM * 1e-3) ** 2)
E_FUV_ERG = H_PLANCK_CGS * C_CGS / (1528.0e-8)
CU_TO_FUV_INT_CGS = E_FUV_ERG * 268.0  # erg cm^-2 s^-1 sr^-1 per CU (GALEX FUV dlam=268 A)

BANDS_EV = {
    "GALEX_NUV": (4.428, 7.005),
    "GALEX_FUV": (7.005, 8.856),
    "EUV_HI_100": (13.60, 100.0),
    "EUV_HI_200": (13.60, 200.0),
    "eROSITA": (200.0, 2300.0),
}


def clopper_pearson_95(k: int, n: int) -> Dict[str, Any]:
    p_hat = k / float(n)
    lo = 0.0 if k == 0 else float(stats.beta.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(0.975, k + 1, n - k))
    return {"k": int(k), "n": int(n), "p_hat": p_hat, "ci95": [lo, hi]}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# =============================================================================
# CLEAN-ROOM ELECTROSPHERE & FULL COMPLEX-INDEX MIE ENGINE (SUITE 1)
# =============================================================================
_GX32, _GW32 = np.polynomial.legendre.leggauss(32)
_GX48, _GW48 = np.polynomial.legendre.leggauss(48)
_S1 = 0.5 * 2.0 * (_GX32 + 1.0)
_W1 = 0.5 * 2.0 * _GW32
_S2 = 0.5 * 6.0 * _GX32 + 5.0
_W2 = 0.5 * 6.0 * _GW32
_S_NODES = np.concatenate([_S1, _S2])
_S_WTS = np.concatenate([_W1, _W2])
_S2_NODES = _S_NODES ** 2
_EXP_MS2 = np.exp(-_S2_NODES)


def _g_fz_exp_scaled_vec(x: np.ndarray) -> np.ndarray:
    xa = np.atleast_1d(np.asarray(x, dtype=np.float64))
    u = xa[:, None] + _S2_NODES[None, :]
    y = xa[:, None] / u
    s = np.sqrt(np.maximum(0.0, 1.0 - y))
    d = 2.0 - y
    F = (17.0 - 3.0 * (y * y) / (d * d)) * s + (
        (12.0 * (d ** 4) - 7.0 * (y * y) * (d * d) - 3.0 * (y ** 4)) / (d ** 3)
    ) * np.log((1.0 + s) / np.sqrt(np.maximum(y, 1e-300)))
    return np.sum(2.0 * _S_NODES[None, :] * u * _EXP_MS2[None, :] * F * _S_WTS[None, :], axis=1)


def _g_fz_vec(x: np.ndarray) -> np.ndarray:
    xa = np.atleast_1d(np.asarray(x, dtype=np.float64))
    out = np.zeros_like(xa)
    m = (xa > 0.0) & (xa < 700.0)
    if np.any(m):
        out[m] = np.exp(-xa[m]) * _g_fz_exp_scaled_vec(xa[m])
    return out


# Exact normalization integral I_G = int_0^inf g(x) dx
_LAG_U, _LAG_W = np.polynomial.laguerre.laggauss(64)
I_G_EXACT = float(
    np.sum(_LAG_W * _g_fz_vec(np.exp(-_LAG_U)))
    + math.exp(-1.0) * np.sum(_LAG_W * _g_fz_exp_scaled_vec(1.0 + _LAG_U))
)


def S_plasma_vec(r: np.ndarray) -> np.ndarray:
    ra = np.atleast_1d(np.asarray(r, dtype=np.float64))
    out = np.zeros_like(ra)
    m1 = (ra > 0.0) & (ra <= 1.0)
    m2 = ra > 1.0
    out[m1] = (3.0 * math.pi / 16.0) * (ra[m1] ** 3)
    if np.any(m2):
        rm = ra[m2]
        v = 1.0 / rm
        mb = rm > 1e4
        res = np.empty_like(rm)
        if np.any(~mb):
            rr, vv = rm[~mb], v[~mb]
            res[~mb] = (3.0 / 8.0) * (rr ** 3) * (
                np.arcsin(vv) - vv * (1.0 - 2.0 * vv * vv) * np.sqrt(np.maximum(0.0, 1.0 - vv * vv))
            )
        if np.any(mb):
            vv = v[mb]
            res[mb] = 1.0 - 0.3 * vv * vv - (3.0 / 56.0) * (vv ** 4)
        out[m2] = res
    return out


def omega_p0_eV(T_eV: float, c1: float) -> float:
    return math.sqrt(4.0 * math.pi * ALPHA_EM * c1) * (M_E_EV ** 0.25) * (T_eV ** 0.75)


def fz08_supp_factor(T_eV: float, c1: float) -> float:
    wp0 = omega_p0_eV(T_eV, c1)
    xp = wp0 / T_eV
    pts = sorted(set([1e-7, 1.0, 10.0, 40.0, 120.0] + ([xp] if 1e-7 < xp < 120.0 else [])))
    tot = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        if b <= a * (1.0 + 1e-12):
            continue
        if abs(a - xp) <= 1e-12 * max(1.0, xp):
            umax = math.sqrt(b - xp)
            u = 0.5 * umax * (_GX48 + 1.0)
            wu = 0.5 * umax * _GW48
            xs = xp + u * u
            tot += float(np.sum(wu * 2.0 * u * (_g_fz_vec(xs) / I_G_EXACT) * S_plasma_vec(xs * T_eV / wp0)))
        else:
            la, lb = math.log(a), math.log(b)
            xs = np.exp(0.5 * (lb - la) * _GX48 + 0.5 * (la + lb))
            wx = 0.5 * (lb - la) * _GW48
            tot += float(np.sum(wx * xs * (_g_fz_vec(xs) / I_G_EXACT) * S_plasma_vec(xs * T_eV / wp0)))
    return tot


def fz08_F_tot_cgs(T_eV: float, c1: float = C1_FZ_EFF, use_spl: bool = False) -> float:
    F_u = F_TOT_FZ_1EV_CGS * ((c1 / C1_FZ_EFF) ** 1.5) * (T_eV ** 4.25)
    return F_u * fz08_supp_factor(T_eV, c1) if use_spl else F_u


def fz08_band_fraction(T_eV: float, w1: float, w2: float, c1: float = C1_FZ_EFF, use_spl: bool = False) -> float:
    x1, x2 = w1 / T_eV, w2 / T_eV
    if x1 >= 700.0:
        return 0.0
    wp0 = omega_p0_eV(T_eV, c1)
    xp = wp0 / T_eV
    supp_tot = fz08_supp_factor(T_eV, c1) if use_spl else 1.0
    if x1 < 1.0:
        x2_eff = min(x2, 120.0)
        edges = sorted(set([x1, x2_eff] + [m for m in (1e-4, 1e-2, 0.2, 2.0, 15.0, xp) if x1 < m < x2_eff]))
        val = 0.0
        for a, b in zip(edges[:-1], edges[1:]):
            if b <= a * (1.0 + 1e-14):
                continue
            if use_spl and abs(a - xp) <= 1e-12 * max(1.0, xp):
                umax = math.sqrt(b - xp)
                u = 0.5 * umax * (_GX48 + 1.0)
                wu = 0.5 * umax * _GW48
                xs = xp + u * u
                val += float(np.sum(wu * 2.0 * u * (_g_fz_vec(xs) / I_G_EXACT) * S_plasma_vec(xs * T_eV / wp0)))
            else:
                la, lb = math.log(a), math.log(b)
                xs = np.exp(0.5 * (lb - la) * _GX48 + 0.5 * (la + lb))
                wx = 0.5 * (lb - la) * _GW48
                kern = xs * (_g_fz_vec(xs) / I_G_EXACT)
                if use_spl:
                    kern = kern * S_plasma_vec(xs * T_eV / wp0)
                val += float(np.sum(wx * kern))
        return val / max(supp_tot, 1e-300)
    span = min(x2 - x1, 70.0)
    if span <= 0.0:
        return 0.0
    edges = sorted(set([0.0, span] + ([xp - x1] if use_spl and x1 < xp < x1 + span else []) + ([min(2.0, 0.5 * span)] if span > 2.0 else [])))
    scaled = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        if b <= a:
            continue
        dt = 0.5 * (b - a) * _GX48 + 0.5 * (a + b)
        wdt = 0.5 * (b - a) * _GW48
        xs = x1 + dt
        kern = np.exp(-dt) * (_g_fz_exp_scaled_vec(xs) / I_G_EXACT)
        if use_spl:
            kern = kern * S_plasma_vec(xs * T_eV / wp0)
        scaled += float(np.sum(wdt * kern))
    return math.exp(-x1) * scaled / max(supp_tot, 1e-300)


def compute_D_logderiv(lmax: int, y: complex) -> np.ndarray:
    """
    Exact logarithmic derivative D_l(y) = psi_l'(y)/psi_l(y) for l=0..lmax (Im(y) >= 0).
    Uses upward Hankel-2 branch ONLY when Im(y) > 25 AND lmax^2 * Im(y) < 2 * |y|^2
    (proved cumulative roundoff amplification <= exp(2) ~ 7 -> < 1e-14 accuracy everywhere);
    otherwise uses exact downward recurrence from nmx = max(lmax, ceil(|y|)) + 60 (< 1e-15).
    """
    D = np.empty(lmax + 1, dtype=np.complex128)
    if y.imag > 25.0 and (lmax * lmax * y.imag) < 2.0 * (abs(y) ** 2):
        D[0] = -1.0j
        for l in range(1, lmax + 1):
            ly = l / y
            D[l] = -ly + 1.0 / (ly - D[l - 1])
    else:
        nmx = max(lmax, int(math.ceil(abs(y)))) + 60
        d = 0.0 + 0.0j
        for n in range(nmx, 0, -1):
            ny = n / y
            d = ny - 1.0 / (d + ny)
            if n - 1 <= lmax:
                D[n - 1] = d
    return D


def qabs_mie_complex_exact(x: float, m: complex) -> float:
    """
    Exact Bohren-Huffman full complex-index Mie absorption efficiency Q_abs(x, m)
    using zero-cancellation Wronskian identities:
      Re(a_l) - |a_l|^2 = -Im(zeta * D_l(mx)) / |xi_l'(x) - zeta * D_l(mx) * xi_l(x)|^2
      Re(b_l) - |b_l|^2 = +Im(zeta * D_l^*(mx)) / |D_l(mx) * xi_l(x) - zeta * xi_l'(x)|^2
    where zeta = 1/m, Im(m) > 0, xi_l(x) = x*(j_l(x) + i*y_l(x)).
    """
    if x <= 0.0:
        return 0.0
    lmax = max(int(math.ceil(x + 4.05 * (x ** (1.0 / 3.0)) + 12)), 14)
    y = m * x
    zeta = 1.0 / m
    D = compute_D_logderiv(lmax, y)
    xi_prev = math.sin(x) - 1.0j * math.cos(x)
    xi_curr = (math.sin(x) / x - math.cos(x)) + 1.0j * (-math.cos(x) / x - math.sin(x))
    s = 0.0
    for l in range(1, lmax + 1):
        if l > 1:
            xi_next = ((2 * l - 1) / x) * xi_curr - xi_prev
            xi_prev, xi_curr = xi_curr, xi_next
        if abs(xi_curr) > 1e140:
            break
        xi_p = xi_prev - (l / x) * xi_curr
        Dl = D[l]
        den_a = xi_p - zeta * Dl * xi_curr
        den_b = Dl * xi_curr - zeta * xi_p
        t_a = -np.imag(zeta * Dl) / (abs(den_a) ** 2)
        t_b = +np.imag(zeta * np.conj(Dl)) / (abs(den_b) ** 2)
        s += (2 * l + 1) * (t_a + t_b)
    return (2.0 / (x * x)) * s


def qabs_mie_impedance(x: float, m: complex, wrong_sign_n32: bool = False) -> float:
    """
    Impedance-boundary (Leontovich D_l -> -i) Mie Q_abs:
      Corrected: den_b = xi_l - i * zeta * xi_l'
      N3-2 Wave-2D bug: den_b = xi_l + i * zeta * xi_l'
    """
    if x <= 0.0:
        return 0.0
    lmax = max(int(math.ceil(x + 4.05 * (x ** (1.0 / 3.0)) + 12)), 14)
    zeta = 1.0 / m
    xi_prev = math.sin(x) - 1.0j * math.cos(x)
    xi_curr = (math.sin(x) / x - math.cos(x)) + 1.0j * (-math.cos(x) / x - math.sin(x))
    s = 0.0
    for l in range(1, lmax + 1):
        if l > 1:
            xi_next = ((2 * l - 1) / x) * xi_curr - xi_prev
            xi_prev, xi_curr = xi_curr, xi_next
        if abs(xi_curr) > 1e140:
            break
        xi_p = xi_prev - (l / x) * xi_curr
        den_a = xi_p + 1.0j * zeta * xi_curr
        den_b = (xi_curr + 1.0j * zeta * xi_p) if wrong_sign_n32 else (xi_curr - 1.0j * zeta * xi_p)
        s += (2 * l + 1) * zeta.real * (1.0 / (abs(den_a) ** 2) + 1.0 / (abs(den_b) ** 2))
    return (2.0 / (x * x)) * s


_MU32 = 0.5 * (_GX32 + 1.0)
_WMU32 = 0.5 * _GW32


def qabs_fresnel_hemi(m: complex) -> float:
    """Exact hemispherical angle-averaged Fresnel emissivity (geometric-optics Mie limit)."""
    sq = np.sqrt(m * m - 1.0 + _MU32 * _MU32)
    rs = (_MU32 - sq) / (_MU32 + sq)
    rp = (m * m * _MU32 - sq) / (m * m * _MU32 + sq)
    return float(np.sum(_WMU32 * _MU32 * ((1.0 - np.abs(rs) ** 2) + (1.0 - np.abs(rp) ** 2))))


def drude_m_fs22(w_eV: float) -> complex:
    eps = 1.0 - (WP_FS22_EV ** 2) / (w_eV * w_eV + 1.0j * w_eV * GAM_FS22_EV)
    m = np.sqrt(eps)
    return -m if m.imag < 0.0 else m


def Q_fs22_full(w_eV: float, R_cm: float, x_switch: float = 400.0) -> float:
    x = w_eV * R_cm / HBAR_C_EV_CM
    m = drude_m_fs22(w_eV)
    if x <= x_switch:
        return qabs_mie_complex_exact(x, m)
    return qabs_fresnel_hemi(m)


def fs22_band_flux_cgs(T_eV: float, R_cm: float, w1: float, w2: float, x_switch: float = 400.0) -> float:
    """High-accuracy composite 32-pt Gauss-Legendre FS22 Kirchhoff flux over [w1, w2] eV.
    Splits at both thermal nodes and Mie diffraction-ripple nodes x_M in [0.3..400] so
    total and band-summed fluxes agree to < 1e-12 across all T in [0.2, 50] eV.
    """
    w_hi_cap = min(w2, T_eV * 600.0)
    if w_hi_cap <= w1:
        return 0.0
    mie_nodes = [xm * HBAR_C_EV_CM / R_cm for xm in (0.3, 1.0, 2.5, 6.0, 12.0, 22.0, 38.0, 65.0, 110.0, 180.0, 280.0, x_switch)]
    cands = [T_eV * f for f in (0.01, 0.1, 0.5, 1.0, 3.0, 8.0, 20.0, 50.0, 150.0)] + mie_nodes
    pts = sorted(set([w1, w_hi_cap] + [p for p in cands if w1 < p < w_hi_cap]))
    tot = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        if b <= a * (1.0 + 1e-14):
            continue
        la, lb = math.log(a), math.log(b)
        lw = 0.5 * (lb - la) * _GX48 + 0.5 * (la + lb)
        wt = 0.5 * (lb - la) * _GW48
        for u, wi in zip(lw, wt):
            w = math.exp(u)
            z = w / T_eV
            if z > 650.0:
                continue
            q = Q_fs22_full(w, R_cm, x_switch=x_switch)
            denom = math.expm1(z) if z < 50.0 else math.exp(z)
            tot += wi * PREF_BB_CGS * (w ** 4) / denom * q
    return tot


def solve_aqn_equilibrium_clean(
    n_gas: float,
    v_kms: float,
    f_ion: float,
    T_gas_eV: float,
    M_g: float,
    kappa: float,
    closure: str,
    rad_model: str,
    c1: float = C1_FZ_EFF,
    use_spl: bool = False,
) -> Dict[str, Any]:
    R_cm = (3.0 * M_g / (4.0 * math.pi * RHO_NUC)) ** (1.0 / 3.0)
    R_nat = R_cm / HBAR_C_EV_CM
    v_rel = v_kms * 1e5
    v_th = math.sqrt(3.0 * T_gas_eV * EV_TO_ERG / M_P_G) if T_gas_eV > 0.0 else 0.0
    v_eff = math.hypot(v_rel, v_th)
    E_kin_eV = 0.5 * M_P_EV * ((v_eff / C_CGS) ** 2)
    lam_D = math.sqrt(max(T_gas_eV, 0.05) / (4.0 * math.pi * f_ion * n_gas * ALPHA_EM * HBAR_C_EV_CM)) if (f_ion > 0.0 and n_gas > 0.0) else 1e30

    def _reff(T_eV: float) -> Tuple[float, float]:
        if f_ion <= 0.0:
            return 0.0, 1.0
        if closure in ("I_GLZ19", "II_Kepler_GLZ"):
            Q = math.sqrt(8.0 * math.pi * c1 / ALPHA_EM) * (R_nat ** 2) * (M_E_EV ** 0.75) * (T_eV ** 1.25)
            ephi = ALPHA_EM * Q / R_nat
            rr = max(1.0, ephi / E_kin_eV) if closure == "I_GLZ19" else math.sqrt(1.0 + ephi / E_kin_eV)
        elif closure == "III_OML_Rich":
            J_rich = (M_E_G * ((T_eV * EV_TO_ERG) ** 2)) / (2.0 * (math.pi ** 2) * (HBAR_CGS ** 3))
            n_p = f_ion * n_gas
            lam_sol = optimize.brentq(
                lambda lam: math.log(max(4.0 * J_rich, 1e-300)) - lam - math.log(max(n_p * v_eff * (1.0 + lam * T_eV / E_kin_eV), 1e-300)),
                1.0, 220.0, xtol=1e-13,
            )
            ephi = max(2.504 * T_gas_eV, lam_sol * T_eV)
            rr = math.sqrt(1.0 + ephi / E_kin_eV)
        else:
            raise ValueError(closure)
        return ephi, min(rr, lam_D / R_cm)

    def _F_ann(T_eV: float) -> Tuple[float, float, float]:
        ephi, rr = _reff(T_eV)
        area = (1.0 - f_ion) + f_ion * (rr ** 2)
        return 0.25 * kappa * (2.0 * M_P_EV * EV_TO_ERG) * n_gas * v_eff * area, rr, ephi

    def _F_rad(T_eV: float) -> float:
        if rad_model == "FZ08":
            return fz08_F_tot_cgs(T_eV, c1=c1, use_spl=use_spl)
        if rad_model == "FS22":
            return fs22_band_flux_cgs(T_eV, R_cm, T_eV * 1e-5, T_eV * 60.0, x_switch=400.0)
        raise ValueError(rad_model)

    T_eq = math.exp(
        optimize.brentq(
            lambda lT: math.log(_F_rad(math.exp(lT))) - math.log(_F_ann(math.exp(lT))[0]),
            math.log(1e-3), math.log(5e3), xtol=1e-11,
        )
    )
    F_eq, rr_eq, ephi_eq = _F_ann(T_eq)
    L_bol = 4.0 * math.pi * (R_cm ** 2) * F_eq
    if rad_model == "FS22":
        f_euv_100 = fs22_band_flux_cgs(T_eq, R_cm, *BANDS_EV["EUV_HI_100"]) / F_eq
        f_euv_200 = fs22_band_flux_cgs(T_eq, R_cm, *BANDS_EV["EUV_HI_200"]) / F_eq
        f_fuv = fs22_band_flux_cgs(T_eq, R_cm, *BANDS_EV["GALEX_FUV"]) / F_eq
    else:
        f_euv_100 = fz08_band_fraction(T_eq, *BANDS_EV["EUV_HI_100"], c1=c1, use_spl=use_spl)
        f_euv_200 = fz08_band_fraction(T_eq, *BANDS_EV["EUV_HI_200"], c1=c1, use_spl=use_spl)
        f_fuv = fz08_band_fraction(T_eq, *BANDS_EV["GALEX_FUV"], c1=c1, use_spl=use_spl)
    return {
        "T_eV": T_eq,
        "R_eff_over_R": rr_eq,
        "ePhi_R_eV": ephi_eq,
        "F_bol_cgs": F_eq,
        "L_bol_erg_s": L_bol,
        "f_EUV_13p6_100": f_euv_100,
        "f_EUV_13p6_200": f_euv_200,
        "f_FUV": f_fuv,
        "L_EUV_13p6_100_erg_s": L_bol * f_euv_100,
        "L_EUV_13p6_200_erg_s": L_bol * f_euv_200,
    }


def run_suite1_mie_and_fs22() -> Dict[str, Any]:
    print("[Suite 1 / #2,#3,#4] Full complex-index Mie (x_M -> 400), band conservation & FS22 Leo T suppression...", flush=True)
    R_16p7 = (3.0 * 16.7 / (4.0 * math.pi * RHO_NUC)) ** (1.0 / 3.0)
    R_200 = (3.0 * 200.0 / (4.0 * math.pi * RHO_NUC)) ** (1.0 / 3.0)

    # 1a. Verify compute_D_logderiv against independent downward reference across 3 complex regimes
    d_verif = []
    for y_t, lmax_t in [(500.0 + 500.0j, 60), (2000.0 + 2000.0j, 440), (50000.0 + 50000.0j, 440)]:
        D_safe = compute_D_logderiv(lmax_t, y_t)
        nmx = max(lmax_t, int(math.ceil(abs(y_t)))) + 100
        D_dn = np.empty(lmax_t + 1, dtype=np.complex128)
        d = 0.0 + 0.0j
        for n in range(nmx, 0, -1):
            d = n / y_t - 1.0 / (d + n / y_t)
            if n - 1 <= lmax_t:
                D_dn[n - 1] = d
        err = float(np.max(np.abs(D_safe - D_dn) / np.maximum(np.abs(D_dn), 1e-30)))
        d_verif.append({"y": f"{y_t.real}+{y_t.imag}j", "lmax": lmax_t, "max_rel_err": err})

    # 1b. Exact Mie benchmark sweep across x_M in [0.01 .. 400] at M = 16.7 g
    mie_sweep = []
    for x in [0.01, 0.1, 1.0, 10.0, 40.0, 100.0, 400.0]:
        w = x * HBAR_C_EV_CM / R_16p7
        m = drude_m_fs22(w)
        q_ex = qabs_mie_complex_exact(x, m)
        q_ok = qabs_mie_impedance(x, m, wrong_sign_n32=False)
        q_bad = qabs_mie_impedance(x, m, wrong_sign_n32=True)
        q_hm = qabs_fresnel_hemi(m)
        mie_sweep.append({
            "x_M": x,
            "omega_eV": w,
            "Q_abs_full_complex_Mie": q_ex,
            "Q_abs_impedance_corrected": q_ok,
            "Q_abs_impedance_N32_wrong_sign": q_bad,
            "Q_abs_fresnel_hemi": q_hm,
            "rel_err_N32_wrong_sign_vs_exact": (q_bad - q_ex) / q_ex,
            "rel_err_impedance_ok_vs_exact": (q_ok - q_ex) / q_ex,
            "rel_jump_hemi_vs_exact": (q_hm - q_ex) / q_ex,
        })

    # 1c. Band-sum energy conservation across T in {0.2, 1, 5, 10, 50} eV for R_16p7 and R_200
    band_edges_all = [4.428, 7.005, 8.856, 13.60, 100.0, 200.0, 2300.0]
    band_cons_rows = []
    max_band_err = 0.0
    for M_lbl, R_val in [("16p7g", R_16p7), ("200g", R_200)]:
        for T in [0.2, 1.0, 5.0, 10.0, 50.0]:
            w_lo, w_hi = T * 1e-5, T * 60.0
            f_tot = fs22_band_flux_cgs(T, R_val, w_lo, w_hi, x_switch=400.0)
            pts = [w_lo] + [e for e in band_edges_all if w_lo < e < w_hi] + [w_hi]
            f_sum = sum(fs22_band_flux_cgs(T, R_val, a, b, x_switch=400.0) for a, b in zip(pts[:-1], pts[1:]))
            rel_err = abs(f_sum / f_tot - 1.0)
            max_band_err = max(max_band_err, rel_err)
            band_cons_rows.append({
                "mass_label": M_lbl,
                "T_eV": T,
                "F_tot_FS22_cgs": f_tot,
                "F_band_sum_cgs": f_sum,
                "band_sum_rel_err": rel_err,
                "PASS_lt_1e8": bool(rel_err < 1e-8),
            })

    # 1d. Self-consistent FS22 vs FZ08 Leo T WNM (200g, f_ion=0.03, n=0.07, v=15 km/s, T_gas=6000K, kappa=0.9)
    T_wnm_eV = 6000.0 / EV_TO_K
    lt_fz_cl1 = solve_aqn_equilibrium_clean(0.07, 15.0, 0.03, T_wnm_eV, 200.0, 0.9, "I_GLZ19", "FZ08", C1_FZ_EFF, False)
    lt_fs_cl1 = solve_aqn_equilibrium_clean(0.07, 15.0, 0.03, T_wnm_eV, 200.0, 0.9, "I_GLZ19", "FS22", C1_FZ_EFF, False)
    lt_fz_cl2 = solve_aqn_equilibrium_clean(0.07, 15.0, 0.03, T_wnm_eV, 200.0, 0.9, "II_Kepler_GLZ", "FZ08", C1_BOLTZMANN, True)
    lt_fs_cl2 = solve_aqn_equilibrium_clean(0.07, 15.0, 0.03, T_wnm_eV, 200.0, 0.9, "II_Kepler_GLZ", "FS22", C1_BOLTZMANN, False)
    lt_fs_cl3 = solve_aqn_equilibrium_clean(0.07, 15.0, 0.03, T_wnm_eV, 200.0, 0.9, "III_OML_Rich", "FS22", C1_BOLTZMANN, False)

    # Fixed-Edot comparison (exposing N3-2's misleading 1.87x headline!)
    F_fixed = lt_fz_cl1["F_bol_cgs"]
    T_same_edot = math.exp(
        optimize.brentq(
            lambda lT: math.log(fs22_band_flux_cgs(math.exp(lT), R_200, math.exp(lT) * 1e-5, math.exp(lT) * 60.0)) - math.log(F_fixed),
            math.log(0.1), math.log(500.0), xtol=1e-11,
        )
    )
    f_euv_100_same = fs22_band_flux_cgs(T_same_edot, R_200, *BANDS_EV["EUV_HI_100"]) / F_fixed
    f_euv_200_same = fs22_band_flux_cgs(T_same_edot, R_200, *BANDS_EV["EUV_HI_200"]) / F_fixed

    ratio_100 = lt_fs_cl1["L_EUV_13p6_100_erg_s"] / lt_fz_cl1["L_EUV_13p6_100_erg_s"]
    ratio_200 = lt_fs_cl1["L_EUV_13p6_200_erg_s"] / lt_fz_cl1["L_EUV_13p6_200_erg_s"]

    return {
        "provenance": "[MODEL / EXACT COMPLEX-INDEX MIE]",
        "R_16p7g_cm": R_16p7,
        "R_200g_cm": R_200,
        "I_G_exact_norm": I_G_EXACT,
        "D_logderiv_upward_vs_downward_verification": d_verif,
        "x_M_0p01_codex_target_match": {
            "exact_full_Mie_16p7g": mie_sweep[0]["Q_abs_full_complex_Mie"],
            "codex_reference": 4.329067563e-6,
            "rel_diff_vs_codex": abs(mie_sweep[0]["Q_abs_full_complex_Mie"] / 4.329067563e-6 - 1.0),
            "N32_wrong_sign_b_l": mie_sweep[0]["Q_abs_impedance_N32_wrong_sign"],
            "N32_wrong_sign_rel_err": mie_sweep[0]["rel_err_N32_wrong_sign_vs_exact"],
        },
        "mie_sweep_16p7g": mie_sweep,
        "band_sum_conservation_max_rel_err": max_band_err,
        "band_sum_conservation_table": band_cons_rows,
        "leot_200g_self_consistent_FS22_vs_FZ08": {
            "FZ08_unsupp_Cl1": lt_fz_cl1,
            "FS22_self_consistent_Cl1": lt_fs_cl1,
            "FS22_fixed_Edot_misleading_N32_comparison": {
                "T_eV": T_same_edot,
                "f_EUV_13p6_100": f_euv_100_same,
                "f_EUV_13p6_200": f_euv_200_same,
                "fixed_Edot_fEUV100_ratio_vs_FZ08": f_euv_100_same / lt_fz_cl1["f_EUV_13p6_100"],
                "fixed_Edot_fEUV200_ratio_vs_FZ08": f_euv_200_same / lt_fz_cl1["f_EUV_13p6_200"],
            },
            "self_consistent_L_EUV_13p6_100_ratio_FS22_over_FZ08": ratio_100,
            "self_consistent_L_EUV_13p6_100_suppression_factor": 1.0 / ratio_100,
            "self_consistent_L_EUV_13p6_200_ratio_FS22_over_FZ08": ratio_200,
            "self_consistent_L_EUV_13p6_200_suppression_factor": 1.0 / ratio_200,
            "self_consistent_L_bol_ratio_FS22_over_FZ08": lt_fs_cl1["L_bol_erg_s"] / lt_fz_cl1["L_bol_erg_s"],
            "FZ08_ConsBoltSpl_Cl2": lt_fz_cl2,
            "FS22_self_consistent_Cl2": lt_fs_cl2,
            "FS22_self_consistent_Cl3_OML_Rich": lt_fs_cl3,
        },
    }


# =============================================================================
# SUITE 2 (#21): EXACT SOMMER NONTHERMAL INCOMPLETE GAMMA AUDIT
# =============================================================================
def run_suite2_sommer_nonthermal() -> Dict[str, Any]:
    print("[Suite 2 / #21] Exact Sommer nonthermal incomplete gamma audit...", flush=True)
    # Normalized spectrum: dP/dE = E^(1/3) exp(-E/E0) / (Gamma(4/3) E0^(4/3))
    # Integral_E1^E2 dP/dE dE = P(4/3, E2/E0) - P(4/3, E1/E0), where P = scipy.special.gammainc
    a = 4.0 / 3.0
    E0_ref = 30.0
    p_exact = float(special.gammainc(a, 2.3 / E0_ref) - special.gammainc(a, 0.2 / E0_ref))
    # Independent quadrature cross-check
    q_chk, _ = integrate.quad(lambda t: (t ** (1.0 / 3.0)) * math.exp(-t) / math.gamma(a), 0.2 / E0_ref, 2.3 / E0_ref, epsrel=1e-13)
    p_exp_n32 = math.exp(-0.2 / E0_ref) - math.exp(-2.3 / E0_ref)
    inflation = p_exp_n32 / p_exact

    # Sweep E0 in {15, 20, 30, 50} keV for both 0.2-2.3 keV and 0.5-2.0 keV
    sweep = []
    for E0 in [15.0, 20.0, 30.0, 50.0]:
        for blbl, e1, e2 in [("0p2_2p3_keV", 0.2, 2.3), ("0p5_2p0_keV", 0.5, 2.0)]:
            pe = float(special.gammainc(a, e2 / E0) - special.gammainc(a, e1 / E0))
            px = math.exp(-e1 / E0) - math.exp(-e2 / E0)
            sweep.append({
                "E0_keV": E0,
                "band": blbl,
                "exact_incomplete_gamma_frac": pe,
                "wrong_exp_proxy_frac": px,
                "overestimate_ratio_exp_over_exact": px / pe,
            })

    # Exact rescaling of N3-2 Wave-2D Fornax & Leo T nonthermal bounds (multiply f_DM_95 by 2.67155x!)
    # (N3-2 Wave-2D reported Fornax B=1e25 f_DM_95 = 0.0680 for g_nt=0.05 -> corrected = 0.1817)
    return {
        "provenance": "[MODEL / ANALYTIC EXACT]",
        "canonical_0p2_2p3_keV_E0_30keV": {
            "exact_P43_diff": p_exact,
            "quad_crosscheck": float(q_chk),
            "quad_rel_diff": abs(q_chk / p_exact - 1.0),
            "codex_reference": 0.02513782,
            "abs_diff_vs_codex": abs(p_exact - 0.02513782),
            "N32_wrong_exp_proxy": p_exp_n32,
            "exact_inflation_factor_exp_over_gamma": inflation,
            "codex_inflation_reference": 2.67155,
            "fornax_nonthermal_rescaling_note": "Any eROSITA 0.2-2.3 keV bound using exp(-0.2/30)-exp(-2.3/30) is artificially 2.67155x too tight and must be relaxed by 2.67155x.",
        },
        "E0_and_band_sweep": sweep,
    }


# =============================================================================
# SUITE 3 (#7): FIXED-NUISANCE LEO T FREQUENTIST COVERAGE TRAP
# =============================================================================
def leot_cooling_vec(T_K: float, n_H: float, Z_rel: np.ndarray, x_e: np.ndarray) -> np.ndarray:
    kB = K_B_CGS
    T_s = max(T_K, 10.0)
    f_C, f_O, f_Si, f_Fe = 2.00e-4 * Z_rel, 4.90e-4 * Z_rel, 2.50e-5 * Z_rel, 3.16e-5 * Z_rel
    q_CII = n_H * f_C * (7.6e-10 * ((T_s / 100.0) ** 0.14) + x_e * 8.63e-6 * 2.15 / (2.0 * math.sqrt(T_s))) * (91.21 * kB) * math.exp(-91.21 / T_s)
    q_OI = n_H * f_O * (9.2e-11 * ((T_s / 100.0) ** 0.67) + x_e * 1.4e-8 * ((T_s / 100.0) ** 0.39)) * (227.7 * kB) * math.exp(-227.7 / T_s)
    q_SiII = n_H * f_Si * (6.5e-10 + x_e * 8.63e-6 * 7.7 / (2.0 * math.sqrt(T_s))) * (413.3 * kB) * math.exp(-413.3 / T_s)
    q_FeII = n_H * f_Fe * (8.0e-10 + x_e * 1.8e-6 / math.sqrt(T_s / 100.0)) * (554.0 * kB) * math.exp(-554.0 / T_s)
    q_Lya = 7.5e-19 * math.exp(-118348.0 / max(T_K, 100.0)) / (1.0 + math.sqrt(max(T_K, 100.0) / 1e5)) * (x_e * n_H)
    return q_CII + q_OI + q_SiII + q_FeII + q_Lya


def run_suite3_leot_fixed_nuisance(rng: np.random.Generator, N_MC: int = 600) -> Dict[str, Any]:
    print(f"[Suite 3 / #7] Fixed-nuisance Leo T frequentist coverage stress test (N_MC={N_MC})...", flush=True)
    T_wnm_eV = 6000.0 / EV_TO_K
    v_tab = np.linspace(9.5, 29.0, 22)
    fi_tab = np.geomspace(2.0e-3, 4.0e-2, 22)
    Leuv_tab = np.zeros((len(v_tab), len(fi_tab)))
    Lnt_tab = np.zeros((len(v_tab), len(fi_tab)))
    for iv, vv in enumerate(v_tab):
        for jf, ff in enumerate(fi_tab):
            s = solve_aqn_equilibrium_clean(0.07, float(vv), float(ff), T_wnm_eV, 200.0, 0.9, "I_GLZ19", "FZ08", C1_FZ_EFF, False)
            Leuv_tab[iv, jf] = max(s["L_EUV_13p6_100_erg_s"], 1e-300)
            Lnt_tab[iv, jf] = max((s["L_bol_erg_s"] / 0.9) * 0.05, 1e-300)
    rgi_leuv = interpolate.RegularGridInterpolator((v_tab, np.log(fi_tab)), np.log(Leuv_tab), bounds_error=False, fill_value=None)
    rgi_lnt = interpolate.RegularGridInterpolator((v_tab, np.log(fi_tab)), np.log(Lnt_tab), bounds_error=False, fill_value=None)

    def ln_fmax_leot(feh: np.ndarray, rho_gev: np.ndarray, v_kms: np.ndarray, fi: np.ndarray, eta: np.ndarray, include_fanti: bool = False) -> np.ndarray:
        vc = np.clip(v_kms, 9.5, 29.0)
        fc = np.clip(fi, 2.0e-3, 4.0e-2)
        pts = np.column_stack([vc, np.log(fc)])
        Le = np.exp(rgi_leuv(pts))
        Ln = np.exp(rgi_lnt(pts))
        rho_g = rho_gev * GEV_TO_ERG / (C_CGS ** 2)
        f_scale = F_ANTI if include_fanti else 1.0
        q_h = (f_scale * rho_g / 200.0) * (Le * eta + Ln) / 0.07
        q_c = leot_cooling_vec(6000.0, 0.07, 10.0 ** feh, fc)
        return np.log(q_c / np.maximum(q_h, 1e-300))

    K_INNER = 250

    # 3a. Replicate N3-2 Wave-2D prior-averaged Bayesian SBC loop (LogUniform f_ion in BOTH outer and inner!)
    k_sbc = 0
    for _ in range(N_MC):
        feh_t = float(rng.normal(-1.70, 0.20))
        l10rho_t = float(rng.normal(math.log10(1.10), 0.20))
        v_t = float(np.clip(rng.normal(17.5, 2.5), 10.0, 28.0))
        fi_t = float(10.0 ** rng.uniform(math.log10(3e-3), math.log10(3e-2)))
        eta_t = float(np.clip(0.35 * (10.0 ** rng.normal(0.0, 0.15)), 0.10, 0.80))
        lf_true = float(ln_fmax_leot(np.array([feh_t]), np.array([10.0 ** l10rho_t]), np.array([v_t]), np.array([fi_t]), np.array([eta_t]))[0])
        feh_obs = feh_t + float(rng.normal(0.0, 0.20))
        l10rho_obs = l10rho_t + float(rng.normal(0.0, 0.20))
        v_obs = float(np.clip(v_t + float(rng.normal(0.0, 2.5)), 10.0, 28.0))
        lf_in = ln_fmax_leot(
            rng.normal(feh_obs, 0.20, K_INNER),
            10.0 ** rng.normal(l10rho_obs, 0.20, K_INNER),
            np.clip(rng.normal(v_obs, 2.5, K_INNER), 10.0, 28.0),
            10.0 ** rng.uniform(math.log10(3e-3), math.log10(3e-2), K_INNER),
            np.clip(0.35 * (10.0 ** rng.normal(0.0, 0.15, K_INNER)), 0.10, 0.80),
        )
        if float(np.quantile(lf_in, 0.95)) >= lf_true:
            k_sbc += 1

    # 3b. Fixed-nuisance adversarial frequentist stress test at FIXED (f_ion_true, eta_true = 0.35 and worst-case eta=0.15)
    # Compare N3-2 prior-averaged estimator vs True Frequentist Worst-Case Boundary Estimator (f_ion = 0.003)!
    fixed_rows = []
    for fi_fixed in [0.003, 0.004, 0.007, 0.010, 0.020, 0.030]:
        k_n32_est = 0
        k_freq_wc_fi = 0
        k_freq_wc_both = 0
        # Evaluate at fixed true Leo T mean parameters (-1.70, 1.10, 17.5) + fixed fi_fixed + fixed eta=0.35
        # (Standard frequentist fixed-parameter Neyman test: Nature fixes theta_true, observations fluctuate around theta_true!)
        feh_true_fix = -1.70
        l10rho_true_fix = math.log10(1.10)
        v_true_fix = 17.5
        eta_true_fix = 0.35
        lf_true_fix = float(ln_fmax_leot(
            np.array([feh_true_fix]), np.array([10.0 ** l10rho_true_fix]), np.array([v_true_fix]),
            np.array([fi_fixed]), np.array([eta_true_fix])
        )[0])
        for _ in range(N_MC):
            feh_obs = feh_true_fix + float(rng.normal(0.0, 0.20))
            l10rho_obs = l10rho_true_fix + float(rng.normal(0.0, 0.20))
            v_obs = float(np.clip(v_true_fix + float(rng.normal(0.0, 2.5)), 10.0, 28.0))
            # N3-2 Wave-2D estimator (prior-averages over f_ion in [3e-3, 3e-2] and eta)
            f_draw = rng.normal(feh_obs, 0.20, K_INNER)
            r_draw = 10.0 ** rng.normal(l10rho_obs, 0.20, K_INNER)
            v_draw = np.clip(rng.normal(v_obs, 2.5, K_INNER), 10.0, 28.0)
            fi_draw = 10.0 ** rng.uniform(math.log10(3e-3), math.log10(3e-2), K_INNER)
            eta_draw = np.clip(0.35 * (10.0 ** rng.normal(0.0, 0.15, K_INNER)), 0.10, 0.80)
            lf_n32 = float(np.quantile(ln_fmax_leot(f_draw, r_draw, v_draw, fi_draw, eta_draw), 0.95))
            # True frequentist fix 1: worst-case lower boundary f_ion = 0.003 (keeps observed-parameter & eta distribution)
            lf_wc_fi = float(np.quantile(ln_fmax_leot(f_draw, r_draw, v_draw, np.full(K_INNER, 0.003), eta_draw), 0.95))
            # True frequentist fix 2: worst-case over BOTH unobserved nuisances (f_ion=0.003, eta=0.15)
            lf_wc_both = float(np.quantile(ln_fmax_leot(f_draw, r_draw, v_draw, np.full(K_INNER, 0.003), np.full(K_INNER, 0.15)), 0.95))
            if lf_n32 >= lf_true_fix:
                k_n32_est += 1
            if lf_wc_fi >= lf_true_fix:
                k_freq_wc_fi += 1
            if lf_wc_both >= lf_true_fix:
                k_freq_wc_both += 1
        fixed_rows.append({
            "f_ion_true_fixed": fi_fixed,
            "f_max_true_at_nominal_obs": math.exp(lf_true_fix),
            "N32_prior_averaged_estimator_cov": clopper_pearson_95(k_n32_est, N_MC),
            "Freq_worstcase_fion0p003_cov": clopper_pearson_95(k_freq_wc_fi, N_MC),
            "Freq_worstcase_fion0p003_eta0p15_cov": clopper_pearson_95(k_freq_wc_both, N_MC),
        })

    # Compute observed data-point upper limits under all three estimators (K=6000) and check F_ANTI = 0.6 factor!
    K_BASE = 6000
    f0 = rng.normal(-1.70, 0.20, K_BASE)
    r0 = 1.10 * (10.0 ** rng.normal(0.0, 0.20, K_BASE))
    v0 = np.clip(rng.normal(17.5, 2.5, K_BASE), 10.0, 28.0)
    fi0 = 10.0 ** rng.uniform(math.log10(3e-3), math.log10(3e-2), K_BASE)
    et0 = np.clip(0.35 * (10.0 ** rng.normal(0.0, 0.15, K_BASE)), 0.10, 0.80)
    f95_n32_no_fanti = math.exp(float(np.quantile(ln_fmax_leot(f0, r0, v0, fi0, et0, False), 0.95)))
    f95_n32_with_fanti = math.exp(float(np.quantile(ln_fmax_leot(f0, r0, v0, fi0, et0, True), 0.95)))
    f95_wc_fi_with_fanti = math.exp(float(np.quantile(ln_fmax_leot(f0, r0, v0, np.full(K_BASE, 0.003), et0, True), 0.95)))
    f95_wc_both_with_fanti = math.exp(float(np.quantile(ln_fmax_leot(f0, r0, v0, np.full(K_BASE, 0.003), np.full(K_BASE, 0.15), True), 0.95)))

    return {
        "provenance": "[MODEL + SYNTHETIC FREQUENTIST STRESS TEST]",
        "N_MC": N_MC,
        "K_inner": K_INNER,
        "N32_Wave2D_prior_averaged_Bayesian_SBC_cov": clopper_pearson_95(k_sbc, N_MC),
        "fixed_nuisance_frequentist_stress_table": fixed_rows,
        "observed_LeoT_200g_fDM_95_limits": {
            "N32_prior_avg_without_F_ANTI": f95_n32_no_fanti,
            "N32_prior_avg_with_F_ANTI_0p6": f95_n32_with_fanti,
            "Freq_worstcase_fion_0p003_with_F_ANTI_0p6": f95_wc_fi_with_fanti,
            "Freq_worstcase_fion_0p003_eta_0p15_with_F_ANTI_0p6": f95_wc_both_with_fanti,
        },
        "secondary_redteam_catch_F_ANTI": "Seat-2 Wave-2D _actual_leot_ln_fmax omitted F_ANTI=0.6 (computing f_anti rather than total f_DM = f_anti/0.6, a 1.667x factor).",
    }


# =============================================================================
# SUITE 4 (#24, #25, #31, #32, Q-BRANCH, PICKER+ 2026): WD STRUCTURE & CHORD
# =============================================================================
def _fermi_f(x: float) -> float:
    if x < 1e-3:
        return (8.0 / 5.0) * (x ** 5) - (4.0 / 7.0) * (x ** 7) + (1.0 / 3.0) * (x ** 9)
    return x * (2.0 * x * x - 3.0) * math.sqrt(1.0 + x * x) + 3.0 * math.asinh(x)


def _fermi_ue(x: float) -> float:
    if x < 1e-3:
        return (12.0 / 5.0) * (x ** 5) - (3.0 / 7.0) * (x ** 7)
    s = math.sqrt(1.0 + x * x)
    return 8.0 * (x ** 3) * (s - 1.0) - _fermi_f(x)


def solve_tov_enthalpy_clean(rho_c: float, include_salpeter: bool = True) -> Dict[str, Any]:
    coul = (12.0 / 5.0) * ((4.0 / (9.0 * math.pi)) ** (1.0 / 3.0)) * Z23_AVG_CO * ALPHA_EM if include_salpeter else 0.0
    k_y = (G_CGS * MU_E_CO * M_U_G) / (M_E_G * (C_CGS ** 2))
    xc = (rho_c / B0_CH) ** (1.0 / 3.0)
    yc = math.sqrt(1.0 + xc * xc)
    y_surf = 1.0
    if include_salpeter:
        xs = optimize.brentq(lambda x: _fermi_f(x) - coul * (x ** 4), 1e-6, 0.1, xtol=1e-15)
        y_surf = math.sqrt(1.0 + xs * xs)

    def eos(y: float) -> Tuple[float, float, float, float]:
        if y <= y_surf:
            return 0.0, 0.0, 0.0, 0.0
        x = math.sqrt(y * y - 1.0)
        rho = B0_CH * (x ** 3)
        P_c = -coul * A0_CH * (x ** 4)
        P = max(0.0, A0_CH * _fermi_f(x) + P_c)
        u_e = A0_CH * _fermi_ue(x) + 3.0 * P_c
        return x, rho, P, rho + u_e / (C_CGS ** 2)

    r0 = 1.0e3
    _, rc0, Pc0, ec20 = eos(yc)
    m0 = (4.0 / 3.0) * math.pi * (r0 ** 3) * ec20
    cf0 = 1.0 - 0.5 * coul * (yc / xc) if include_salpeter else 1.0
    y0 = yc - (2.0 / 3.0) * math.pi * k_y * (((ec20 + Pc0 / (C_CGS ** 2)) / rc0) / cf0) * (ec20 + 3.0 * Pc0 / (C_CGS ** 2)) * (r0 ** 2)

    def rhs(r: float, st: np.ndarray) -> np.ndarray:
        m, y = float(st[0]), float(st[1])
        if y <= y_surf or r < 1.0:
            return np.array([0.0, 0.0])
        x, rho, P, ec2 = eos(y)
        dm = 4.0 * math.pi * r * r * ec2
        den = r * (r - 2.0 * G_CGS * m / (C_CGS ** 2))
        num = m + 4.0 * math.pi * (r ** 3) * P / (C_CGS ** 2)
        cf = 1.0 - 0.5 * coul * (y / max(x, 1e-12)) if include_salpeter else 1.0
        dy = -k_y * (((ec2 + P / (C_CGS ** 2)) / rho) / cf) * (num / den)
        return np.array([dm, dy])

    def ev_surf(r: float, st: np.ndarray) -> float:
        return float(st[1]) - y_surf
    ev_surf.terminal = True
    ev_surf.direction = -1

    sol = integrate.solve_ivp(rhs, (r0, 5.0e9), np.array([m0, y0]), method="DOP853", events=ev_surf, rtol=1e-11, atol=1e-14, dense_output=True)
    R_cm = float(sol.t_events[0][0])
    M_g = float(sol.y_events[0][0][0])
    gx, gw = np.polynomial.legendre.leggauss(128)
    r_gl = 0.5 * (R_cm - r0) * gx + 0.5 * (R_cm + r0)
    w_gl = 0.5 * (R_cm - r0) * gw
    y_gl = np.maximum(y_surf, sol.sol(r_gl)[1])
    rho_gl = B0_CH * (np.sqrt(np.maximum(0.0, y_gl * y_gl - 1.0)) ** 3)
    Sigma_c = float(rho_c * r0 + np.sum(w_gl * rho_gl))

    rs = np.linspace(0.0, R_cm, 256)
    ms = np.zeros_like(rs)
    rhos = np.zeros_like(rs)
    rhos[0] = rho_c
    vals = sol.sol(np.maximum(rs[1:], r0))
    ms[1:] = vals[0]
    ys_p = np.maximum(y_surf, vals[1])
    rhos[1:] = B0_CH * (np.sqrt(np.maximum(0.0, ys_p * ys_p - 1.0)) ** 3)
    g_r = np.zeros_like(rs)
    g_r[1:] = G_CGS * ms[1:] / np.maximum(rs[1:] ** 2, 1.0)
    vesc2 = 2.0 * G_CGS * M_g / R_cm + 2.0 * np.abs(integrate.cumulative_trapezoid(g_r[::-1], rs[::-1], initial=0.0))[::-1]
    return {
        "rho_c": float(rho_c),
        "M_msun": M_g / M_SUN_G,
        "R_cm": R_cm,
        "R_km": R_cm * 1e-5,
        "Sigma_c": Sigma_c,
        "rs": rs,
        "rhos": rhos,
        "g_r": g_r,
        "vesc2": vesc2,
    }


def dEdx_crit_CO_PDE(rho_cgs: float) -> float:
    log_r = np.array([7.0, 8.0, 9.0, 10.0])
    log_d = np.log10(np.array([3.86e22, 9.06e19, 5.91e18, 2.42e17]))
    lr = math.log10(max(rho_cgs, 1e6))
    if lr < 7.0:
        return 10.0 ** (log_d[0] - 2.6 * (lr - 7.0))
    return 10.0 ** float(np.interp(lr, log_r, log_d))


def u_ig_CO(rho_cgs: float) -> float:
    log_r = np.array([7.0, 8.0, 9.0, 10.0])
    log_u = np.log10(np.array([2.25e23, 1.54e24, 1.48e25, 1.47e26]))
    return 10.0 ** float(np.interp(math.log10(max(rho_cgs, 1e6)), log_r, log_u))


def run_suite4_wd_nogo_chord_antimacro() -> Dict[str, Any]:
    print("[Suite 4 / #24,#25,#31,#32] Mass-matched TOV, piecewise No-Go counterexample, 40-bin chord & 1800-step anti-Macro...", flush=True)

    # Build fast 50-pt spline rho_c(M) for Salpeter TOV so exact mass matching takes milliseconds
    rho_g = np.geomspace(1.0e7, 2.0e10, 50)
    tovs_s = [solve_tov_enthalpy_clean(float(rc), True) for rc in rho_g]
    Ms_s = np.array([d["M_msun"] for d in tovs_s])
    pk_s = int(np.argmax(Ms_s))
    sp_lrc_from_M = interpolate.CubicSpline(Ms_s[:pk_s + 1], np.log(rho_g[:pk_s + 1]))

    def solve_exact_mass(M_target: float) -> Dict[str, Any]:
        lrc0 = float(sp_lrc_from_M(M_target))
        lrc_ex = optimize.brentq(
            lambda lrc: solve_tov_enthalpy_clean(math.exp(lrc), True)["M_msun"] - M_target,
            lrc0 - 0.05, lrc0 + 0.05, xtol=1e-11,
        )
        return solve_tov_enthalpy_clean(math.exp(lrc_ex), True)

    # #24: Exact mass-matched TOV+Salpeter table vs N3-2's Newtonian rho_c = 3.87e7!
    p_n32_wrong = solve_tov_enthalpy_clean(3.87e7, True)
    mass_matched_table = []
    p105 = None
    for m_t in [0.95, 1.00, 1.05, 1.15, 1.25, 1.33]:
        pr = solve_exact_mass(m_t)
        if abs(m_t - 1.05) < 1e-9:
            p105 = pr
        dEdx_c = dEdx_crit_CO_PDE(pr["rho_c"])
        M_nogo = (dEdx_c * pr["Sigma_c"]) / (6.0 * 0.58 * (C_CGS ** 2) * pr["rho_c"])
        mass_matched_table.append({
            "M_target_Msun": m_t,
            "M_TOV_Salp_Msun": pr["M_msun"],
            "rho_c_g_cm3": pr["rho_c"],
            "R_km": pr["R_km"],
            "Sigma_c_g_cm2": pr["Sigma_c"],
            "dEdx_crit_CO_PDE_erg_cm": dEdx_c,
            "M_min_NoGo_const_fann_CO_g": M_nogo,
        })

    # #25: Explicit piecewise-coupling survival counterexample f_ann(rho) = f_crust (rho < rho_th) -> f_core=1.0 (rho >= rho_th)
    # Test on exact 1.05 M_sun TOV+Salpeter profile!
    rs105, rhos105, R105, g105, vesc2_105 = p105["rs"], p105["rhos"], p105["R_cm"], p105["g_r"], p105["vesc2"]
    rho_c105 = p105["rho_c"]
    Sig_c105 = p105["Sigma_c"]
    rho_th = 0.5 * rho_c105
    # Compute crust column density outside rho_th
    mask_crust = rhos105 < rho_th
    idx_th = int(np.argmax(mask_crust))
    r_th = float(rs105[idx_th])
    Sig_crust = float(integrate.trapezoid(rhos105[idx_th:], rs105[idx_th:]))
    Sig_core_in = Sig_c105 - Sig_crust
    f_dep = 0.58
    dEdx_crit_105 = dEdx_crit_CO_PDE(rho_c105)
    # Constant-f_ann theorem upper bound on (dE/dx)_dep at any M:
    # (dE/dx)_max_const(M) = 6 * f_dep * M * c^2 * rho_c / Sigma_c
    # Unablated core ignition mass (if nugget reaches rho_c with R ~ R0 and f_core = 1):
    # pi * R0^2 * rho_c * 2 * f_dep * c^2 = dEdx_crit => R0_min = sqrt(dEdx_crit / (2*pi*f_dep*c^2*rho_c))
    R0_unabl_min = math.sqrt(dEdx_crit_105 / (2.0 * math.pi * f_dep * (C_CGS ** 2) * rho_c105))
    M_unabl_min_g = (4.0 / 3.0) * math.pi * (R0_unabl_min ** 3) * RHO_NUC
    M_nogo_const_105 = (dEdx_crit_105 * Sig_c105) / (6.0 * f_dep * (C_CGS ** 2) * rho_c105)

    piecewise_rows = []
    # Test M_test in {1e4, 1e6, 1e7} g -- ALL STRICTLY BELOW M_min_NoGo_const = 3.316e7 g at 1.05 M_sun!
    # Integrate crust with 2,000 steps; once crossing rho >= rho_th, resolve annihilation stopping zone
    # adaptively (ds_core <= 0.02 * l_stop) so small nuggets are never stepped over!
    for M_test in [1.0e4, 1.0e6, 1.0e7]:
        R0 = (3.0 * M_test / (4.0 * math.pi * RHO_NUC)) ** (1.0 / 3.0)
        ceil_const = 6.0 * f_dep * M_test * (C_CGS ** 2) * rho_c105 / Sig_c105
        for f_crust in [1.0, 1e-3, 1e-6]:
            # Phase 1: Crust transit from r = R105 down to r = r_th (rho < rho_th)
            n_cr = 1500
            ds_cr = (R105 - r_th) / n_cr
            R_c = R0
            v2_drag = float(vesc2_105[-1])
            v2_nodrag = float(vesc2_105[-1])
            survived_to_th = True
            for i in range(n_cr):
                r_mid = R105 - (i + 0.5) * ds_cr
                rho_m = float(np.interp(r_mid, rs105, rhos105))
                g_m = float(np.interp(r_mid, rs105, g105))
                R_n = R_c - (f_crust * rho_m / (4.0 * RHO_NUC)) * ds_cr
                if R_n <= 0.0:
                    R_c = 0.0
                    survived_to_th = False
                    break
                Rm = 0.5 * (R_c + R_n)
                Mm = (4.0 / 3.0) * math.pi * (Rm ** 3) * RHO_NUC
                sigm = math.pi * (Rm ** 2)
                a_full = 2.0 * sigm * rho_m / Mm
                if a_full * ds_cr > 1e-6:
                    ef = math.exp(-a_full * ds_cr)
                    v2_drag = v2_drag * ef + (2.0 * g_m / a_full) * (1.0 - ef)
                else:
                    v2_drag = v2_drag * (1.0 - a_full * ds_cr) + 2.0 * g_m * ds_cr
                a_sup = f_crust * a_full
                if a_sup * ds_cr > 1e-6:
                    ef2 = math.exp(-a_sup * ds_cr)
                    v2_nodrag = v2_nodrag * ef2 + (2.0 * g_m / a_sup) * (1.0 - ef2)
                else:
                    v2_nodrag = v2_nodrag * (1.0 - a_sup * ds_cr) + 2.0 * g_m * ds_cr
                R_c = R_n

            # Phase 2: Core entry at r = r_th where f_ann switches to f_core = 1.0 (resolved at 0.02 * l_stop)
            R_entry = R_c
            max_dEdx = 0.0
            max_dEdx_with_vcut = 0.0
            l_stop_core_cm = 0.0
            if survived_to_th and R_entry > 0.0:
                l_stop_core_cm = 4.0 * RHO_NUC * R_entry / rho_th
                r_cur = r_th
                ds_core = min(r_th / 500.0, max(l_stop_core_cm / 200.0, 1.0))
                for _ in range(4000):
                    if r_cur <= 0.0 or R_c <= 0.0:
                        break
                    step = min(ds_core, r_cur)
                    r_mid = r_cur - 0.5 * step
                    rho_m = float(np.interp(r_mid, rs105, rhos105))
                    g_m = float(np.interp(r_mid, rs105, g105))
                    R_n = max(0.0, R_c - (1.0 * rho_m / (4.0 * RHO_NUC)) * step)
                    Rm = 0.5 * (R_c + R_n)
                    if Rm <= 0.0:
                        break
                    Mm = (4.0 / 3.0) * math.pi * (Rm ** 3) * RHO_NUC
                    sigm = math.pi * (Rm ** 2)
                    dEdx_loc = sigm * rho_m * (f_dep * 2.0 * (C_CGS ** 2))
                    if dEdx_loc > max_dEdx:
                        max_dEdx = dEdx_loc
                    if math.sqrt(max(v2_drag, 0.0)) >= 1e5 and dEdx_loc > max_dEdx_with_vcut:
                        max_dEdx_with_vcut = dEdx_loc
                    a_full = 2.0 * sigm * rho_m / Mm
                    if a_full * step > 1e-6:
                        ef = math.exp(-a_full * step)
                        v2_drag = v2_drag * ef + (2.0 * g_m / a_full) * (1.0 - ef)
                    else:
                        v2_drag = v2_drag * (1.0 - a_full * step) + 2.0 * g_m * step
                    R_c = R_n
                    r_cur -= step
            dEdx_crit_at_th = dEdx_crit_CO_PDE(rho_th)
            piecewise_rows.append({
                "M_test_g": M_test,
                "M_test_over_M_NoGo_const": M_test / M_nogo_const_105,
                "f_crust": f_crust,
                "f_core": 1.0,
                "survived_to_rho_th": survived_to_th,
                "R_entry_over_R0": R_entry / R0,
                "core_stopping_length_cm": l_stop_core_cm,
                "const_fann_ceiling_erg_cm": ceil_const,
                "achieved_max_dEdx_erg_cm": max_dEdx,
                "achieved_over_const_ceiling": max_dEdx / ceil_const,
                "achieved_over_dEdx_crit_at_rho_th": max_dEdx / dEdx_crit_at_th,
                "achieved_over_dEdx_crit_1p05_center": max_dEdx / dEdx_crit_105,
                "violates_const_fann_theorem": bool(max_dEdx > ceil_const * 1.05),
                "ignites_1p05_CO_at_rho_th": bool(max_dEdx >= dEdx_crit_at_th),
                "ignites_1p05_CO_under_full_geom_drag": bool(max_dEdx_with_vcut >= dEdx_crit_at_th),
                "v_entry_full_geom_drag_cms": math.sqrt(max(v2_drag, 0.0)),
                "v_entry_suppressed_drag_cms": math.sqrt(max(v2_nodrag, 0.0)),
            })

    # Real GF21 + OB24 age fit + exact Q-branch CMD fraction
    wd = dl.load_gf21_massive_wds()
    ob = dl.load_obrien2024_40pc_wds()
    in_q_mass = (wd["MassH"] >= 1.08) & (wd["MassH"] <= 1.23)
    in_q_cmd = (wd["GMAG"] >= 12.8) & (wd["GMAG"] <= 13.7) & (wd["BP-RP"] >= -0.2) & (wd["BP-RP"] <= 0.5)
    n_q_denom = int(in_q_mass.sum())
    n_q_num = int((in_q_mass & in_q_cmd).sum())
    q_frac_pct = 100.0 * n_q_num / n_q_denom

    ob_cal = ob.dropna(subset=["Mass_Msun", "Teff", "Agec_Gyr"])
    ob_cal = ob_cal[ob_cal["Mass_Msun"] >= 0.85]
    X_ob = np.column_stack([
        np.ones(len(ob_cal)),
        np.log10(ob_cal["Teff"].values / 1e4),
        ob_cal["Mass_Msun"].values - 1.0,
        (np.log10(ob_cal["Teff"].values / 1e4)) ** 2,
    ])
    y_ob = np.log10(np.maximum(ob_cal["Agec_Gyr"].values, 1e-3))
    beta_age, _, _, _ = np.linalg.lstsq(X_ob, y_ob, rcond=None)
    m_H = wd["MassH"].values.astype(float)
    t_H = wd["TeffH"].values.astype(float)
    lt = np.log10(np.maximum(t_H, 2500.0) / 1e4)
    age_gyr = np.clip(10.0 ** (beta_age[0] + beta_age[1] * lt + beta_age[2] * (m_H - 1.0) + beta_age[3] * (lt ** 2)), 0.01, 13.5)
    mask_s1 = (m_H >= 0.95) & (m_H < 1.05)
    m_s1, a_s1 = m_H[mask_s1], age_gyr[mask_s1]
    sum_age_s1 = float(np.sum(a_s1))

    # Exact mu_95 via 64-pt Gauss-Hermite
    sig_lnE = math.sqrt(0.20 ** 2 + 0.18 ** 2)
    gh_x, gh_w = np.polynomial.hermite.hermgauss(64)
    gh_z = math.sqrt(2.0) * gh_x
    gh_p = gh_w / math.sqrt(math.pi)
    nu_gh = np.exp(sig_lnE * gh_z)
    mu_95 = float(optimize.brentq(lambda mu: float(np.sum(gh_p * np.exp(-mu * nu_gh))) - 0.05, 2.5, 6.0, xtol=1e-13))
    rho_dm_g = 0.4 * GEV_TO_ERG / (C_CGS ** 2)

    def enc_rate(wdp: Dict[str, Any], r_ig: float, M_X: float, f_act: float = 1.0) -> float:
        if r_ig <= 0.0:
            return 0.0
        v_0 = 220e5
        vesc2_r = float(np.interp(r_ig, wdp["rs"], wdp["vesc2"]))
        return (f_act * rho_dm_g / M_X) * math.pi * (r_ig ** 2) * (math.sqrt(2.0 / math.pi) / v_0) * (vesc2_r + 2.0 * (v_0 ** 2))

    def max_r_ig_chord(wdp: Dict[str, Any], M_X: float, sig_X: float, n_st: int = 80) -> float:
        rs, R_wd, rhos, vesc2, g_r = wdp["rs"], wdp["R_cm"], wdp["rhos"], wdp["vesc2"], wdp["g_r"]
        if sig_X * rhos[0] * vesc2[0] < max(dEdx_crit_CO_PDE(float(rhos[0])), sig_X * u_ig_CO(float(rhos[0]))):
            return 0.0
        def _ign(r_p: float) -> bool:
            s_max = math.sqrt(max(R_wd * R_wd - r_p * r_p, 0.0))
            if s_max <= 0.0:
                return False
            ds = s_max / n_st
            v2 = float(vesc2[-1])
            dc = 2.0 * sig_X / M_X
            for i in range(n_st):
                s_mid = (i + 0.5) * ds
                r_mid = math.hypot(r_p, s_max - s_mid)
                rho_m = float(np.interp(r_mid, rs, rhos))
                g_m = float(np.interp(r_mid, rs, g_r)) * ((s_max - s_mid) / max(r_mid, 1.0))
                a = dc * rho_m
                if a * ds > 1e-6:
                    ef = math.exp(-a * ds)
                    v2 = v2 * ef + (2.0 * g_m / a) * (1.0 - ef)
                else:
                    v2 = v2 * (1.0 - a * ds) + 2.0 * g_m * ds
                if v2 <= 0.0:
                    return False
                if rho_m >= 5.0e6 and sig_X * rho_m * v2 >= max(dEdx_crit_CO_PDE(rho_m), sig_X * u_ig_CO(rho_m)):
                    return True
            return False
        if not _ign(0.0):
            return 0.0
        lo, hi = 0.0, R_wd
        for _ in range(18):
            mid = 0.5 * (lo + hi)
            if _ign(mid):
                lo = mid
            else:
                hi = mid
        return lo

    def max_r_ig_anti_fixed(wdp: Dict[str, Any], M_a: float, n_st: int, f_ann: float = 1.0, kappa_ann: float = 0.58) -> float:
        rs, R_wd, rhos, vesc2, g_r = wdp["rs"], wdp["R_cm"], wdp["rhos"], wdp["vesc2"], wdp["g_r"]
        R0 = (3.0 * M_a / (4.0 * math.pi * RHO_NUC)) ** (1.0 / 3.0)
        def _ign(r_p: float) -> bool:
            s_max = math.sqrt(max(R_wd * R_wd - r_p * r_p, 0.0))
            if s_max <= 0.0:
                return False
            ds = s_max / n_st
            R_c = R0
            v2 = float(vesc2[-1])
            for i in range(n_st):
                s_mid = (i + 0.5) * ds
                r_mid = math.hypot(r_p, s_max - s_mid)
                rho_m = float(np.interp(r_mid, rs, rhos))
                g_m = float(np.interp(r_mid, rs, g_r)) * ((s_max - s_mid) / max(r_mid, 1.0))
                R_n = R_c - (f_ann * rho_m / (4.0 * RHO_NUC)) * ds
                if R_n <= 0.0:
                    return False
                Rm = 0.5 * (R_c + R_n)
                Mm = (4.0 / 3.0) * math.pi * (Rm ** 3) * RHO_NUC
                sigm = math.pi * (Rm ** 2)
                a = 2.0 * sigm * rho_m / Mm
                if a * ds > 1e-6:
                    ef = math.exp(-a * ds)
                    v2 = v2 * ef + (2.0 * g_m / a) * (1.0 - ef)
                else:
                    v2 = v2 * (1.0 - a * ds) + 2.0 * g_m * ds
                R_c = R_n
                if rho_m >= 5.0e6:
                    dEdx = sigm * rho_m * (kappa_ann * f_ann * 2.0 * (C_CGS ** 2) + (1.0 - f_ann) * max(v2, 0.0))
                    if dEdx >= max(dEdx_crit_CO_PDE(rho_m), sigm * u_ig_CO(rho_m)) and math.sqrt(max(v2, 0.0)) >= 1e5:
                        return True
            return False
        if not _ign(0.0):
            return 0.0
        lo, hi = 0.0, R_wd
        for _ in range(18):
            mid = 0.5 * (lo + hi)
            if _ign(mid):
                lo = mid
            else:
                hi = mid
        return lo

    def max_r_ig_anti_adaptive(wdp: Dict[str, Any], M_a: float, f_ann: float = 1.0, kappa_ann: float = 0.58) -> float:
        """Adaptive RK45 ODE reference for exact (R(s), v^2(s)) along chord with ablation & ignition events."""
        rs, R_wd, rhos, vesc2, g_r = wdp["rs"], wdp["R_cm"], wdp["rhos"], wdp["vesc2"], wdp["g_r"]
        R0 = (3.0 * M_a / (4.0 * math.pi * RHO_NUC)) ** (1.0 / 3.0)

        def _ign(r_p: float) -> bool:
            s_max = math.sqrt(max(R_wd * R_wd - r_p * r_p, 0.0))
            if s_max <= 0.0:
                return False
            def rhs(s: float, y: np.ndarray) -> np.ndarray:
                Rc, v2 = float(y[0]), float(y[1])
                if Rc <= 1e-12:
                    return np.array([0.0, 0.0])
                r_cur = math.hypot(r_p, max(s_max - s, 0.0))
                rho_cur = float(np.interp(r_cur, rs, rhos))
                g_cur = float(np.interp(r_cur, rs, g_r)) * (max(s_max - s, 0.0) / max(r_cur, 1.0))
                dR = -(f_ann * rho_cur) / (4.0 * RHO_NUC)
                dv2 = 2.0 * g_cur - (3.0 * rho_cur / (2.0 * RHO_NUC * Rc)) * max(v2, 0.0)
                return np.array([dR, dv2])
            def ev_ablate(s: float, y: np.ndarray) -> float:
                return float(y[0]) - 1e-9
            ev_ablate.terminal = True
            ev_ablate.direction = -1
            def ev_ignite(s: float, y: np.ndarray) -> float:
                Rc, v2 = float(y[0]), float(y[1])
                if Rc <= 1e-9 or v2 < 1e10:
                    return -1.0
                r_cur = math.hypot(r_p, max(s_max - s, 0.0))
                rho_cur = float(np.interp(r_cur, rs, rhos))
                if rho_cur < 5.0e6:
                    return -1.0
                sig = math.pi * Rc * Rc
                dEdx = sig * rho_cur * (kappa_ann * f_ann * 2.0 * (C_CGS ** 2) + (1.0 - f_ann) * v2)
                thr = max(dEdx_crit_CO_PDE(rho_cur), sig * u_ig_CO(rho_cur))
                return (dEdx - thr) / thr
            ev_ignite.terminal = True
            ev_ignite.direction = 1
            sol = integrate.solve_ivp(rhs, (0.0, s_max), np.array([R0, float(vesc2[-1])]), method="RK45", events=[ev_ablate, ev_ignite], rtol=1e-7, atol=1e-10, max_step=s_max / 60.0)
            return len(sol.t_events[1]) > 0

        if not _ign(0.0):
            return 0.0
        lo, hi = 0.0, R_wd
        for _ in range(16):
            mid = 0.5 * (lo + hi)
            if _ign(mid):
                lo = mid
            else:
                hi = mid
        return lo

    # #31: 4-bin vs 10-bin vs 20-bin vs 40-bin vs 80-bin chord convergence across [0.95, 1.05) on real GF21 S1
    chord_conv_rows = []
    wds_40 = None
    A_40 = None
    for nbins in [4, 10, 20, 40, 80]:
        edges = np.linspace(0.95, 1.05, nbins + 1)
        mids = 0.5 * (edges[:-1] + edges[1:])
        wds_b = [solve_tov_enthalpy_clean(math.exp(float(sp_lrc_from_M(float(m)))), True) for m in mids]
        A_b = np.array([float(np.sum(a_s1[(m_s1 >= edges[k]) & (m_s1 < edges[k + 1])])) for k in range(nbins)])
        if nbins == 40:
            wds_40, A_40 = wds_b, A_b
        def _Nexp_c(sig_X: float) -> float:
            return sum(enc_rate(wds_b[k], max_r_ig_chord(wds_b[k], 1e18, sig_X), 1e18) * (A_b[k] * GYR_S) for k in range(nbins) if A_b[k] > 0)
        lo_ls, hi_ls = -10.0, -2.0
        for _ in range(36):
            mid = 0.5 * (lo_ls + hi_ls)
            if _Nexp_c(10.0 ** mid) >= mu_95:
                hi_ls = mid
            else:
                lo_ls = mid
        chord_conv_rows.append({
            "n_bins_0p95_1p05": nbins,
            "sigma_X_min_1e18g_cm2": 10.0 ** hi_ls,
            "N_exp_1e18g_1e-3cm2": _Nexp_c(1e-3),
        })

    # #32: Anti-Macro onset convergence (90-step vs 600-step vs 1800-step vs adaptive RK45) on 1.05 M_sun & 40-bin S1!
    anti_105_rows = []
    for Ma in [1.0e13, 1.5e13, 2.0e13, 3.0e13, 5.0e13, 1.0e14]:
        r90 = max_r_ig_anti_fixed(p105, Ma, n_st=90) * 1e-5
        r600 = max_r_ig_anti_fixed(p105, Ma, n_st=600) * 1e-5
        r1800 = max_r_ig_anti_fixed(p105, Ma, n_st=1800) * 1e-5
        radap = max_r_ig_anti_adaptive(p105, Ma) * 1e-5
        anti_105_rows.append({
            "M_anti_g": Ma,
            "r_ig_90st_km": r90,
            "r_ig_600st_km": r600,
            "r_ig_1800st_km": r1800,
            "r_ig_adaptive_RK45_km": radap,
            "rel_err_90st_vs_adaptive": (r90 / radap - 1.0) if radap > 0 else 0.0,
            "rel_err_1800st_vs_adaptive": (r1800 / radap - 1.0) if radap > 0 else 0.0,
        })

    anti_s1_3e13 = {}
    for nst in [90, 600, 1800, 3600]:
        N_tot = sum(
            enc_rate(wds_40[k], max_r_ig_anti_fixed(wds_40[k], 3.0e13, n_st=nst), 3.0e13, F_ANTI) * (A_40[k] * GYR_S)
            for k in range(40) if A_40[k] > 0
        )
        anti_s1_3e13[f"n_st_{nst}"] = {"N_exp_S1_40bin_3e13g": N_tot, "f_DM_95CL": mu_95 / N_tot if N_tot > 0 else None}

    # Exact Picker+ (2026, arXiv:2609.05626v1) Table I 9 MWDD WDs (directly verified from arXiv HTML)
    picker_2026_table1 = [
        {"name": "J0756-2001", "M_Msun": 1.000, "age_Gyr": 7.720},
        {"name": "J2340+6902", "M_Msun": 0.999, "age_Gyr": 6.651},
        {"name": "J0206-0057", "M_Msun": 1.026, "age_Gyr": 4.200},
        {"name": "SDSS J151924.44+595151.1", "M_Msun": 1.000, "age_Gyr": 3.860},
        {"name": "SDSS J124726.27+102908.6", "M_Msun": 0.999, "age_Gyr": 3.507},
        {"name": "SDSS J014758.94+270020.9", "M_Msun": 1.000, "age_Gyr": 3.396},
        {"name": "SDSS J102230.52+144646.8", "M_Msun": 0.965, "age_Gyr": 3.390},
        {"name": "SDSS J161057.68+190309.3", "M_Msun": 1.000, "age_Gyr": 3.360},
        {"name": "SDSS J101108.41+603026.8", "M_Msun": 1.000, "age_Gyr": 3.112},
    ]
    picker_sum_gyr = round(sum(r["age_Gyr"] for r in picker_2026_table1), 6)

    return {
        "provenance": "[REAL] GF21 + OB24 + Picker+26 Table I + [MODEL] Clean-Room DOP853 TOV/Chord",
        "check_24_mass_matched_TOV": {
            "exact_1p05_Msun_Salpeter": {
                "M_msun": p105["M_msun"],
                "rho_c_g_cm3": p105["rho_c"],
                "Sigma_c_g_cm2": p105["Sigma_c"],
                "codex_rho_c_ref": 4.85519e7,
                "codex_Sigma_c_ref": 8.31291e15,
                "rel_diff_rho_c_vs_codex": abs(p105["rho_c"] / 4.85519e7 - 1.0),
                "rel_diff_Sigma_c_vs_codex": abs(p105["Sigma_c"] / 8.31291e15 - 1.0),
            },
            "N32_Newtonian_3p87e7_actual_TOV_Salp_mass_Msun": p_n32_wrong["M_msun"],
            "mass_matched_table": mass_matched_table,
        },
        "check_25_piecewise_coupling_NoGo_counterexample": {
            "WD_model": "1.05 M_sun exact TOV+Salpeter",
            "rho_th_g_cm3": rho_th,
            "r_th_km": r_th * 1e-5,
            "Sigma_crust_g_cm2": Sig_crust,
            "Sigma_core_inner_g_cm2": Sig_core_in,
            "M_min_NoGo_constant_fann_g": M_nogo_const_105,
            "M_min_unablated_core_ignition_g": M_unabl_min_g,
            "counterexample_table": piecewise_rows,
            "required_theorem_hypothesis": "Mass-Conservation Survival No-Go Theorem strictly requires f_ann(rho) constant or non-increasing with rho (plus no crust-suppression turning on in core).",
        },
        "check_31_chord_40bin_convergence_real_GF21_S1": {
            "N_S1_real": int(len(m_s1)),
            "sum_age_S1_OB24_Gyr": sum_age_s1,
            "mu_95_exact": mu_95,
            "convergence_table": chord_conv_rows,
            "4bin_over_40bin_discretization_bias_ratio": chord_conv_rows[0]["sigma_X_min_1e18g_cm2"] / chord_conv_rows[3]["sigma_X_min_1e18g_cm2"],
        },
        "check_32_anti_macro_1800step_and_adaptive_onset": {
            "single_1p05_Msun_onset_table": anti_105_rows,
            "real_S1_40bin_3e13g_step_convergence": anti_s1_3e13,
            "N_exp_1800st_over_90st_at_3e13g": anti_s1_3e13["n_st_1800"]["N_exp_S1_40bin_3e13g"] / anti_s1_3e13["n_st_90"]["N_exp_S1_40bin_3e13g"],
        },
        "exact_GF21_Q_branch_CMD_audit": {
            "N_mass_1p08_1p23": n_q_denom,
            "N_in_Q_CMD_strip": n_q_num,
            "exact_fraction_pct": q_frac_pct,
            "dossier_stale_claim_pct": 45.25,
        },
        "exact_Picker_2026_TableI_audit": {
            "arxiv_id": "2609.05626v1",
            "n_MWDD_WDs": len(picker_2026_table1),
            "exact_sum_age_Gyr": picker_sum_gyr,
            "exact_GF21_S1_over_Picker26_ratio": sum_age_s1 / picker_sum_gyr,
            "dossier_misquoted_age_Gyr": 27.0,
            "dossier_misquoted_ratio": 402.16,
            "wds": picker_2026_table1,
        },
    }


# =============================================================================
# SUITE 5 (#12, #13, #14): REAL 34 SPARC x BOUQUIN WU JACKKNIFE STRESS TESTS
# =============================================================================
def cap_leverage_multipliers(den_g: np.ndarray, alpha_max: float = 0.10) -> np.ndarray:
    if float(np.max(den_g)) / max(float(np.sum(den_g)), 1e-300) <= alpha_max:
        return np.ones_like(den_g, dtype=float)
    def f(c: float) -> float:
        w = np.minimum(den_g, c)
        return float(np.max(w)) / max(float(np.sum(w)), 1e-300) - alpha_max
    c_star = optimize.brentq(f, float(np.min(den_g)) * 1e-6, float(np.max(den_g)), xtol=1e-13)
    return np.minimum(1.0, c_star / np.maximum(den_g, 1e-300))


def eval_wu_frozen_vs_refit(num_g: np.ndarray, den_g: np.ndarray, alpha_max: float = 0.10) -> Dict[str, Any]:
    G = len(den_g)
    mult = cap_leverage_multipliers(den_g, alpha_max=alpha_max)
    nc, dc = num_g * mult, den_g * mult
    tn, td = float(np.sum(nc)), float(np.sum(dc))
    th = tn / max(td, 1e-300)
    a = dc / max(td, 1e-300)
    geff = 1.0 / float(np.sum(a ** 2))

    # Frozen-cap LOO (N3-3 Wave-2D)
    loo_frozen = (tn - nc) / np.maximum(td - dc, 1e-300)
    sig_wu_frozen = math.sqrt(float(np.sum((1.0 - a) * ((loo_frozen - th) ** 2))))

    # True inside-LOO refit-cap jackknife (recomputes cap_leverage_multipliers on den[-g] for every fold g!)
    loo_refit = np.empty(G, dtype=float)
    idx_all = np.arange(G)
    for g in range(G):
        m_sub = idx_all != g
        d_sub = den_g[m_sub]
        n_sub = num_g[m_sub]
        mult_g = cap_leverage_multipliers(d_sub, alpha_max=alpha_max)
        loo_refit[g] = float(np.sum(n_sub * mult_g)) / max(float(np.sum(d_sub * mult_g)), 1e-300)
    # Wu weighted jackknife variance with refit LOO replicates & standard Efron delete-1 jackknife with refit replicates
    sig_wu_refit = math.sqrt(float(np.sum((1.0 - a) * ((loo_refit - th) ** 2))))
    sig_efron_refit = math.sqrt(((G - 1.0) / G) * float(np.sum((loo_refit - float(np.mean(loo_refit))) ** 2)))

    t1_33 = float(stats.t.ppf(0.950, df=G - 1))
    t1_geff = float(stats.t.ppf(0.950, df=max(geff - 1.0, 2.0)))
    return {
        "theta_hat": th,
        "G_eff": geff,
        "t1_33": t1_33,
        "t1_geff": t1_geff,
        "sigma_wu_frozen": sig_wu_frozen,
        "sigma_wu_refit": sig_wu_refit,
        "sigma_efron_refit": sig_efron_refit,
        "ul95_clamped_frozen_t33": max(0.0, th) + t1_33 * sig_wu_frozen,
        "ul95_unclamped_frozen_t33": th + t1_33 * sig_wu_frozen,
        "ul95_clamped_refit_t33": max(0.0, th) + t1_33 * sig_wu_refit,
        "ul95_unclamped_refit_t33": th + t1_33 * sig_wu_refit,
        "ul95_unclamped_refit_tGeff": th + t1_geff * sig_wu_refit,
        "ul95_unclamped_efron_refit_t33": th + t1_33 * sig_efron_refit,
    }


def _fit_sparc_halo_clean(r_kpc, vobs, evobs, vgas, vdisk, vbul):
    vdm2 = vobs ** 2 - np.sign(vgas) * (vgas ** 2) - 0.5 * (vdisk ** 2) - 0.7 * (vbul ** 2)
    sig_v2 = np.maximum(2.0 * np.maximum(vobs, 10.0) * np.maximum(evobs, 2.0), 50.0)
    def res_piso(p):
        rho0, rc = math.exp(p[0]), math.exp(p[1])
        x = r_kpc / rc
        return (4.0 * math.pi * G_ASTRO * rho0 * (rc ** 2) * (1.0 - np.arctan(x) / x) - vdm2) / sig_v2
    def res_nfw(p):
        rhos, rs = math.exp(p[0]), math.exp(p[1])
        x = r_kpc / rs
        return (4.0 * math.pi * G_ASTRO * rhos * (rs ** 3) / r_kpc * (np.log1p(x) - x / (1.0 + x)) - vdm2) / sig_v2
    rp = optimize.least_squares(res_piso, [math.log(2e7), math.log(2.0)], bounds=([math.log(1e4), math.log(0.1)], [math.log(1e11), math.log(50.0)]))
    rn = optimize.least_squares(res_nfw, [math.log(5e6), math.log(8.0)], bounds=([math.log(1e3), math.log(0.5)], [math.log(1e10), math.log(100.0)]))
    if rp.cost <= rn.cost:
        return "pISO", math.exp(rp.x[0]), math.exp(rp.x[1])
    return "NFW", math.exp(rn.x[0]), math.exp(rn.x[1])


def _sparc_hi_profile(r_kpc, MHI_Msun, RHI_kpc, Rdisk_kpc):
    if RHI_kpc > 0.1 and MHI_Msun > 1e5:
        C = MHI_Msun / (2.0 * math.pi * (RHI_kpc ** 2) * 1e6)
        if C > 1.85:
            u = 3.0
            for _ in range(30):
                u = max(2.01, u - (u * u * math.exp(-u) - 1.0 / C) / ((2 * u - u * u) * math.exp(-u)))
            Rg = RHI_kpc / u
        else:
            Rg = max(RHI_kpc / 2.0, Rdisk_kpc)
    else:
        Rg = max(2.0 * Rdisk_kpc, 1.0)
    Sig0 = (MHI_Msun / (2.0 * math.pi * (Rg ** 2))) / 1e6
    return Sig0 * np.exp(-r_kpc / Rg), Rg


def run_suite5_sparc_wu_stress(rng: np.random.Generator, N_MC: int = 600) -> Dict[str, Any]:
    print(f"[Suite 5 / #12,#13,#14] Real 34 SPARC x Bouquin Wu clamped/refit-cap/off-template SFR stress test (N_MC={N_MC})...", flush=True)
    sp1 = dl.load_sparc_table()
    sp2 = dl.load_sparc_mass_models()
    bq3 = dl.load_bouquin_sparc_radial_profiles()
    alias = {"UGC8024": "DDO154", "UGC8320": "DDO168", "UGC5272": "DDO64", "UGC3966": "DDO47", "WLM": "UGCA444"}
    bq3["sparc_key"] = bq3["norm_name"].map(lambda x: alias.get(x, x))
    matched = sorted(set(bq3["sparc_key"]).intersection(set(sp1["norm_name"])))

    # Fast 2D Closure-I FZ08 unsuppressed FUV luminosity table at B=1e25 (M=16.7 g), f_ion=0.05, kappa=0.5, T_gas=8000 K
    M_16p7 = float(dl.aqn_mass_from_B(1e25))
    R_16p7 = (3.0 * M_16p7 / (4.0 * math.pi * RHO_NUC)) ** (1.0 / 3.0)
    n_grid = np.geomspace(1e-5, 10.0, 20)
    v_grid = np.geomspace(12.0, 260.0, 18)
    Lfuv_grid = np.zeros((len(n_grid), len(v_grid)))
    for i, ng in enumerate(n_grid):
        for j, vk in enumerate(v_grid):
            s = solve_aqn_equilibrium_clean(float(ng), float(vk), 0.05, 8000.0 / EV_TO_K, M_16p7, 0.5, "I_GLZ19", "FZ08", C1_FZ_EFF, False)
            Lfuv_grid[i, j] = max(s["L_bol_erg_s"] * s["f_FUV"], 1e-300)
    rgi_lfuv = interpolate.RegularGridInterpolator((np.log(n_grid), np.log(v_grid)), np.log(Lfuv_grid), bounds_error=False, fill_value=None)

    dwarfs = []
    for key in matched:
        s1 = sp1[sp1["norm_name"] == key].iloc[0]
        s2 = sp2[sp2["norm_name"] == key].sort_values("Rad_kpc")
        b3 = bq3[bq3["sparc_key"] == key].sort_values("sma").copy()
        b3["r_kpc"] = b3["sma"] * (math.pi / (180.0 * 3600.0)) * float(s1["D_Mpc"]) * 1000.0
        m = (
            b3["muFUV"].notna() & b3["e_muFUV"].notna()
            & (b3["r_kpc"] >= 0.5 * float(s2["Rad_kpc"].min()))
            & (b3["r_kpc"] <= max(1.2 * float(s2["Rad_kpc"].max()), float(s1["RHI_kpc"])))
        )
        bs = b3[m].copy()
        if len(bs) < 8:
            continue
        is_dwarf = (float(s1["Vflat_kms"]) > 0 and float(s1["Vflat_kms"]) <= 110.0) or (int(s1["T"]) >= 7)
        if not is_dwarf:
            continue
        hmod, p0, p1 = _fit_sparc_halo_clean(
            s2["Rad_kpc"].values, s2["Vobs_kms"].values, s2["e_Vobs_kms"].values,
            s2["Vgas_kms"].values, s2["Vdisk_kms"].values, s2["Vbul_kms"].values,
        )
        r = bs["r_kpc"].values
        x_h = r / p1
        rho_dm = p0 / (1.0 + x_h ** 2) if hmod == "pISO" else p0 / (x_h * ((1.0 + x_h) ** 2))
        v_eff = np.sqrt(np.interp(r, s2["Rad_kpc"].values, s2["Vobs_kms"].values) ** 2 + 300.0)
        Sig_HI, Rg = _sparc_hi_profile(r, float(s1["MHI_Msun"]), float(s1["RHI_kpc"]), float(s1["Rdisk_kpc"]))
        Sig_star = np.interp(r, s2["Rad_kpc"].values, (s2["SBdisk_Lsun_pc2"] + s2["SBbul_Lsun_pc2"]).values)
        H_r = 0.25 * (1.0 + 0.3 * r / max(Rg, 0.5))
        I_fuv = bs["I_FUV_CU"].values
        sig_phot = np.maximum(I_fuv * (math.log(10.0) / 2.5) * np.maximum(bs["e_muFUV"].values, 0.01), 1.0)
        sig_w2 = np.maximum(0.05 * I_fuv, 30.0)
        dr = np.abs(r[:, None] - r[None, :])
        Lc = max(0.25 * float(s1["Rdisk_kpc"]), 0.2)
        C_w2 = np.diag(sig_phot ** 2) + 0.65 * np.diag(sig_w2 ** 2) + 0.35 * np.outer(sig_w2, sig_w2) * np.exp(-dr / Lc)
        B5 = np.column_stack([np.ones_like(r), Sig_star, Sig_HI, Sig_HI ** 1.4, (Sig_HI ** 2) / H_r])
        dof_bg = max(1, len(r) - 5)
        dof_full = max(1, len(r) - 6)
        Li_w2 = np.linalg.inv(np.linalg.cholesky(C_w2))
        Qb_w2, _ = np.linalg.qr(Li_w2 @ B5)
        y_w2 = Li_w2 @ I_fuv
        res_w2 = y_w2 - Qb_w2 @ (Qb_w2.T @ y_w2)
        s2_bg_real = max(1.0, float((res_w2 @ res_w2) / dof_bg))

        # Compute clean-room AQN FUV template (Closure I, FZ08 unsuppressed, B=1e25, f_ion=0.05)
        cos_i = max(math.cos(math.radians(min(float(s1["Inc_deg"]), 75.0))), 0.2588)
        rho_cgs = rho_dm * MSUN_KPC3_TO_G_CM3
        n_H = np.clip((Sig_HI * MSUN_PC2_TO_G_CM2) / (2.0 * H_r * KPC_CM * M_P_G), 1e-5, 10.0)
        v_c = np.clip(v_eff, 12.0, 260.0)
        L_fuv_arr = np.exp(rgi_lfuv(np.column_stack([np.log(n_H), np.log(v_c)])))
        tv = ((rho_cgs / M_16p7) * L_fuv_arr * (2.0 * H_r * KPC_CM / cos_i) / (4.0 * math.pi)) / CU_TO_FUV_INT_CGS
        tw0 = Li_w2 @ tv
        tp0 = tw0 - Qb_w2 @ (Qb_w2.T @ tw0)
        uhat = tp0 / max(float(np.linalg.norm(tp0)), 1e-300)
        r_perp = res_w2 - float(uhat @ res_w2) * uhat
        s2_full_real = max(1.0, float((r_perp @ r_perp) / dof_full))

        C_infl = s2_bg_real * C_w2
        L_infl = np.linalg.cholesky(C_infl)
        M_infl_orth = (Li_w2 @ L_infl) - Qb_w2 @ (Qb_w2.T @ (Li_w2 @ L_infl))

        # Physical astrophysical off-template FUV components STRICTLY outside span(B5), calibrated in real CU units!
        # 1. Blitz & Rosolowsky (2006) hydrostatic pressure SFR: I_FUV ~ Sig_HI * sqrt(rho_DM) (couples gas to DM!)
        # 2. Radially varying dust/metallicity FUV attenuation gradient: I_FUV(r) * exp(-r / R_disk)
        # 3. Nonlinear outer HI disk flare mismatch: Sig_HI^2 / (0.25*(1 + 0.8*(r/Rg)^2)) vs B5's linear flare
        med_I = float(np.median(I_fuv))
        Rd_eff = max(float(s1["Rdisk_kpc"]), 0.5)
        br_raw = Sig_HI * np.sqrt(np.maximum(rho_dm, 1.0))
        fl_raw = (Sig_HI ** 2) / (0.25 * (1.0 + 0.8 * ((r / max(Rg, 0.5)) ** 2)))
        off_raw = {
            "BlitzRosolowsky_hydrostatic": med_I * br_raw / max(float(np.median(br_raw)), 1e-12),
            "Dust_atten_grad": I_fuv * np.exp(-r / Rd_eff),
            "Nonlinear_HI_flare": med_I * fl_raw / max(float(np.median(fl_raw)), 1e-12),
        }
        off_orth = {}
        for oname, vec in off_raw.items():
            vw = Li_w2 @ vec
            off_orth[oname] = vw - Qb_w2 @ (Qb_w2.T @ vw)

        dwarfs.append({
            "Galaxy": str(s1["Galaxy"]),
            "n_bins": int(len(r)),
            "dof_full": dof_full,
            "tp0": tp0,
            "uhat": uhat,
            "res_w2": res_w2,
            "s2_full_real": s2_full_real,
            "M_infl_orth": M_infl_orth,
            "off_orth": off_orth,
        })

    G = len(dwarfs)
    num_real = np.array([float(g["tp0"] @ g["res_w2"]) / g["s2_full_real"] for g in dwarfs])
    den_real = np.array([float(g["tp0"] @ g["tp0"]) / g["s2_full_real"] for g in dwarfs])
    real_est = eval_wu_frozen_vs_refit(num_real, den_real, alpha_max=0.10)
    mult_real = cap_leverage_multipliers(den_real, alpha_max=0.10)
    alpha_real = (den_real * mult_real) / float(np.sum(den_real * mult_real))
    n_capped_real = int(np.sum(mult_real < 0.9999))
    # Exact threshold cliff diagnosis: c*(K_cap=9) vs c*(K_cap=8) when dropping a capped galaxy!
    c_star_full = float(np.max(den_real * mult_real))
    idx_top = int(np.argmax(den_real))
    den_drop = np.delete(den_real, idx_top)
    mult_drop = cap_leverage_multipliers(den_drop, alpha_max=0.10)
    c_star_drop = float(np.max(den_drop * mult_drop))
    sig_ref = real_est["sigma_wu_frozen"]

    # Pre-draw common N_MC=600 Gaussian noise realizations so comparisons across theta_true and off-template SFR have zero MC jitter!
    z_draws = [[rng.standard_normal(g["n_bins"]) for g in dwarfs] for _ in range(N_MC)]

    # #12 + #13: Clamped vs Unclamped & Frozen-cap vs Inside-LOO Refit-cap across theta_true / sig_ref in {0, 0.5, 1, 1.5, 3}
    theta_sweep = []
    for mult_sig in [0.0, 0.5, 1.0, 1.5, 3.0]:
        th_true = mult_sig * sig_ref
        k_cl_frz = 0
        k_un_frz = 0
        k_cl_ref = 0
        k_un_ref = 0
        k_un_ref_geff = 0
        k_un_efron_ref = 0
        sig_ratios = []
        for m in range(N_MC):
            num_m = np.empty(G)
            den_m = np.empty(G)
            for i, g in enumerate(dwarfs):
                y_orth = th_true * g["tp0"] + g["M_infl_orth"] @ z_draws[m][i]
                r_p = y_orth - float(g["uhat"] @ y_orth) * g["uhat"]
                s2_f = max(1.0, float((r_p @ r_p) / g["dof_full"]))
                num_m[i] = float(g["tp0"] @ y_orth) / s2_f
                den_m[i] = float(g["tp0"] @ g["tp0"]) / s2_f
            est = eval_wu_frozen_vs_refit(num_m, den_m, alpha_max=0.10)
            sig_ratios.append(est["sigma_wu_refit"] / max(est["sigma_wu_frozen"], 1e-300))
            if est["ul95_clamped_frozen_t33"] >= th_true:
                k_cl_frz += 1
            if est["ul95_unclamped_frozen_t33"] >= th_true:
                k_un_frz += 1
            if est["ul95_clamped_refit_t33"] >= th_true:
                k_cl_ref += 1
            if est["ul95_unclamped_refit_t33"] >= th_true:
                k_un_ref += 1
            if est["ul95_unclamped_refit_tGeff"] >= th_true:
                k_un_ref_geff += 1
            if est["ul95_unclamped_efron_refit_t33"] >= th_true:
                k_un_efron_ref += 1
        theta_sweep.append({
            "theta_true_in_sigma": mult_sig,
            "theta_true": th_true,
            "sigma_refit_over_frozen_quantiles_q50_mean_max": [
                float(np.median(sig_ratios)), float(np.mean(sig_ratios)), float(np.max(sig_ratios))
            ],
            "cov_clamped_frozen_t33_N33": clopper_pearson_95(k_cl_frz, N_MC),
            "cov_unclamped_frozen_t33": clopper_pearson_95(k_un_frz, N_MC),
            "cov_clamped_refit_t33": clopper_pearson_95(k_cl_ref, N_MC),
            "cov_unclamped_refit_t33": clopper_pearson_95(k_un_ref, N_MC),
            "cov_unclamped_refit_tGeff": clopper_pearson_95(k_un_ref_geff, N_MC),
            "cov_unclamped_efron_refit_t33": clopper_pearson_95(k_un_efron_ref, N_MC),
        })

    # #14: Adversarial Astrophysical Off-Template SFR Injection (outside span(B5))!
    off_template_rows = []
    for oname in ["BlitzRosolowsky_hydrostatic", "Dust_atten_grad", "Nonlinear_HI_flare"]:
        num_b = np.array([float(g["tp0"] @ g["off_orth"][oname]) / g["s2_full_real"] for g in dwarfs])
        eb = eval_wu_frozen_vs_refit(num_b, den_real, alpha_max=0.10)
        b1 = eb["theta_hat"]
        sgn_neg = -1.0 if b1 >= 0.0 else +1.0
        sgn_pos = -sgn_neg
        for frac in [0.10, 0.30, 0.60]:
            k_cov_frz = 0
            k_cov_ref = 0
            k_cov_cl_frz = 0
            k_fp_frz = 0
            k_fp_ref = 0
            th_true_sig = 1.0 * sig_ref
            for m in range(N_MC):
                num_s = np.empty(G)
                den_s = np.empty(G)
                num_n = np.empty(G)
                den_n = np.empty(G)
                for i, g in enumerate(dwarfs):
                    noise = g["M_infl_orth"] @ z_draws[m][i]
                    v_off = frac * g["off_orth"][oname]
                    ys = th_true_sig * g["tp0"] + noise + sgn_neg * v_off
                    rps = ys - float(g["uhat"] @ ys) * g["uhat"]
                    s2s = max(1.0, float((rps @ rps) / g["dof_full"]))
                    num_s[i] = float(g["tp0"] @ ys) / s2s
                    den_s[i] = float(g["tp0"] @ g["tp0"]) / s2s

                    yn = noise + sgn_pos * v_off
                    rpn = yn - float(g["uhat"] @ yn) * g["uhat"]
                    s2n = max(1.0, float((rpn @ rpn) / g["dof_full"]))
                    num_n[i] = float(g["tp0"] @ yn) / s2n
                    den_n[i] = float(g["tp0"] @ g["tp0"]) / s2n

                es = eval_wu_frozen_vs_refit(num_s, den_s, alpha_max=0.10)
                en = eval_wu_frozen_vs_refit(num_n, den_n, alpha_max=0.10)
                if es["ul95_unclamped_frozen_t33"] >= th_true_sig:
                    k_cov_frz += 1
                if es["ul95_clamped_frozen_t33"] >= th_true_sig:
                    k_cov_cl_frz += 1
                if es["ul95_unclamped_refit_t33"] >= th_true_sig:
                    k_cov_ref += 1
                if en["theta_hat"] / max(en["sigma_wu_frozen"], 1e-300) >= 2.0:
                    k_fp_frz += 1
                if en["theta_hat"] / max(en["sigma_wu_refit"], 1e-300) >= 2.0:
                    k_fp_ref += 1
            off_template_rows.append({
                "off_template_mode": oname,
                "frac_of_observed_FUV": frac,
                "capped_real_bias_in_sigma": abs(frac * b1) / sig_ref,
                "cov_unclamped_frozen_t33_at_1sig": clopper_pearson_95(k_cov_frz, N_MC),
                "cov_clamped_frozen_t33_at_1sig": clopper_pearson_95(k_cov_cl_frz, N_MC),
                "cov_unclamped_refit_t33_at_1sig": clopper_pearson_95(k_cov_ref, N_MC),
                "false_positive_z_ge_2_frozen_at_theta0": clopper_pearson_95(k_fp_frz, N_MC),
                "false_positive_z_ge_2_refit_at_theta0": clopper_pearson_95(k_fp_ref, N_MC),
            })

    return {
        "provenance": "[REAL] 34 SPARC x Bouquin+ 2018 Dwarfs + [SYNTHETIC ADVERSARIAL STRESS TEST]",
        "N_dwarfs_real": G,
        "N_MC": N_MC,
        "real_34dwarf_frozen_vs_refit_cap": {
            **real_est,
            "N_capped_galaxies_at_alpha0p10": n_capped_real,
            "top12_capped_alphas": [round(float(x), 5) for x in np.sort(alpha_real)[::-1][:12]],
            "c_star_full_34": c_star_full,
            "c_star_after_dropping_1_capped_galaxy": c_star_drop,
            "c_star_drop_cliff_ratio": c_star_drop / c_star_full,
            "sigma_wu_refit_over_frozen_ratio": real_est["sigma_wu_refit"] / real_est["sigma_wu_frozen"],
            "sigma_efron_refit_over_frozen_ratio": real_est["sigma_efron_refit"] / real_est["sigma_wu_frozen"],
            "ul95_unclamped_over_clamped_refit": real_est["ul95_unclamped_refit_t33"] / real_est["ul95_clamped_refit_t33"],
        },
        "check_12_13_clamped_vs_unclamped_and_refit_sweep": theta_sweep,
        "check_14_off_template_SFR_injection_stress": off_template_rows,
    }


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(2026123104)

    s1 = run_suite1_mie_and_fs22()
    s2 = run_suite2_sommer_nonthermal()
    s3 = run_suite3_leot_fixed_nuisance(rng, N_MC=600)
    s4 = run_suite4_wd_nogo_chord_antimacro()
    s5 = run_suite5_sparc_wu_stress(rng, N_MC=600)

    # Pre-armed binary Wave-3 pass/fail audit gates for N3-2 and N3-3 rebuilds
    wave3_gates = [
        {"gate": "N3-W3-RT-1", "target": "N3-2 (#2)", "criterion": "Full complex-index Mie Q_abs(x_M=0.01, 16.7g) matches 4.329067563e-6 within < 1e-7 relative error (correcting +i*zeta*xi_l' sign bug)."},
        {"gate": "N3-W3-RT-2", "target": "N3-2 (#3)", "criterion": "Mie transition extended to x_M >= 400 with FS22 band-sum conservation < 1e-8 across T in {0.2, 1, 5, 10, 50} eV."},
        {"gate": "N3-W3-RT-3", "target": "N3-2 (#4)", "criterion": "Self-consistent Closure-I FS22 vs FZ08 Leo T EUV luminosity ratio reported honestly as ~1.16e-3 (~860x suppression on 13.6-100 eV; 1.132e-3 / 883x on 13.6-200 eV), NOT fixed-Edot 1.87x."},
        {"gate": "N3-W3-RT-4", "target": "N3-2 (#21)", "criterion": "Sommer nonthermal eROSITA 0.2-2.3 keV fraction uses exact P(4/3, 2.3/30) - P(4/3, 0.2/30) = 0.02513782 (relaxing Wave-2D bounds by exact 2.67155x)."},
        {"gate": "N3-W3-RT-5", "target": "N3-2 (#7)", "criterion": "Leo T coverage audited at FIXED nuisance f_ion_true in {0.003, 0.004, 0.01, 0.03} (NOT prior-averaged Bayesian SBC); worst-case/profile frequentist estimator achieves >= 92% at ALL fixed f_ion AND includes F_ANTI=0.6."},
        {"gate": "N3-W3-RT-6", "target": "N3-2 (#24)", "criterion": "1.05 M_sun No-Go benchmark uses mass-matched GR TOV+Salpeter rho_c = 4.85519e7 g/cm^3, Sigma_c = 8.31291e15 g/cm^2 (NOT Newtonian 3.87e7 g/cm^3)."},
        {"gate": "N3-W3-RT-7", "target": "N3-2 (#25)", "criterion": "Mass-Conservation Survival No-Go Theorem explicitly states hypothesis f_ann(rho) constant or non-increasing with rho, acknowledging piecewise crust-suppressed counterexample."},
        {"gate": "N3-W3-RT-8", "target": "N3-2 (#31,#32)", "criterion": "Real GF21 S1 chord bound uses >= 40 bins across [0.95, 1.05) M_sun (sigma_X_min ~ 8.27-8.28e-6 cm^2) AND anti-Macro onset uses >= 1,800 steps or adaptive ODE (eliminating -44% error at 3e13 g)."},
        {"gate": "N3-W3-RT-9", "target": "N3-2 (Q-branch & Picker+26)", "criterion": "Exact GF21 Q-branch CMD fraction 1,076/2,455 = 43.8289% and exact Picker+ 2026 Table I sum 39.196 Gyr (ratio 277.02x, NOT 27 Gyr / 402.16x)."},
        {"gate": "N3-W3-RT-10", "target": "N3-3 (#12,#13,#14)", "criterion": "Wu LOO reports BOTH unclamped and clamped UL coverage across theta_true in {0, 0.5, 1, 1.5, 3} sigma, refits leverage caps INSIDE every LOO fold, and reports explicit off-template SFR residual sensitivity outside span(B5)."},
    ]

    out = {
        "metadata": {
            "seat": "N3-4 (Red Team Adversary)",
            "wave": "Wave 3 Pre-Armed Adversarial Attack Harness",
            "hardware": "CPU-only (OMP=MKL=OPENBLAS=NUMEXPR=2), ZERO GPU",
            "rng_seed": 2026123104,
            "runtime_seconds": round(time.time() - t0, 3),
        },
        "suite1_mie_and_fs22_leot": s1,
        "suite2_sommer_nonthermal": s2,
        "suite3_leot_fixed_nuisance": s3,
        "suite4_wd_tov_nogo_chord_antimacro": s4,
        "suite5_sparc_wu_clamped_refit_offtemplate": s5,
        "wave3_binary_adversarial_gates": wave3_gates,
    }

    out_path = SEAT4_DIR / "wave3_redteam_prearm.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, allow_nan=False)

    print(f"[DONE] Wrote {out_path} ({out_path.stat().st_size} bytes) in {out['metadata']['runtime_seconds']:.2f} s")
    print(f"       SHA-256 = {sha256_file(out_path)}")


if __name__ == "__main__":
    main()
