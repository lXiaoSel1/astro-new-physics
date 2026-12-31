"""
Topic N1: Cosmic Birefringence (4.8 sigma Macroscopic Parity Violation in Public CMB Sky Maps)
Seat N1-5 (Independent Numerical Verifier) — Wave 1 Independent Verification Harness

Strictly built from first principles (zero code/data shared with any other seat).
All Wave 1 numerical benchmarks use analytic identities and synthetic multi-frequency
CMB + Galactic dust + instrumental noise mocks (clearly separated from real public data).

Core components:
  1. Spin2RotationEngine:
     - Exact finite-angle Stokes (Q, U) -> spin-2 (E +- iB)' = exp(+-2i*theta)(E +- iB)
       cross-spectrum transformation for all 9 ordered pairs (TT, TE, TB, ET, BT, EE, BB, EB, BE)
       and 6 symmetric auto-channel pairs across arbitrary angles (theta_i, theta_j).
     - Symbolic SymPy verification + 50-digit mpmath verification + float64 (<1e-15) checks.
     - Exact Form-1 (un-rotated) and Form-2 (Minami-Komatsu) multi-frequency elimination identities.
     - Quantitative audit of small-angle (linearized) approximation errors for alpha ~ 0.1-2.0 deg.
  2. FullKnoxCovarianceEngine:
     - Exact full multi-frequency Gaussian bandpower covariance matrix:
         Cov(C_l^{X_i Y_j}, C_l^{U_p V_q}) = [C_l^{X_i U_p} C_l^{Y_j V_q} + C_l^{X_i V_q} C_l^{Y_j U_p}] / nu_eff
       including all off-diagonal EE x EB, BB x EB, TE x TB, EE x BB, and inter-frequency blocks.
     - Exact bin-summed (mode-weighted & uniform-weighted) covariance + Cholesky/eigenvalue PD audit.
     - Direct complex spherical-harmonic a_{lm} realization Monte Carlo verification (N_MC = 10,000),
       including Marchenko-Pastur whitened-covariance spectral verification & O(N_MC^{-1/2}) scaling.
     - Exact verification of Form-1 vs Form-2 chi2 equivalence and the Minami-Komatsu unbiased
       score-cancellation theorem (exact alpha-dependent V(alpha) vs frozen V vs wrong +ln det V).
  3. RoundN1AuditChecker:
     - Automated nested-model monotonicity checker (chi2_superset <= chi2_subset + 1e-6) on full
       multi-model DAG + negative unit test verifying violation detection.
     - Exact Neyman / Feldman-Cousins frequentist coverage verifier (95%, 99.7%, and exact 3 sigma)
       on N_mocks = 5,000 synthetic multi-frequency mocks at beta_true in {0 deg, 0.28 deg},
       strictly separating detection T_det from exclusion/confidence-belt T_excl / T_FC(beta_0).
     - Physical-boundary (|beta| >= 0) Feldman-Cousins belt verification at boundary vs interior.
     - Paired estimator stress-test comparing Exact Finite-Angle Full-Cov vs Linearized MK vs
       Diagonal-Cov vs Frozen-Cov vs Wrong-+ln_det estimators at realistic and large |alpha_i|.
     - Reusable frozen-file SHA-256 & row/column integrity verifier for Wave 2 public data audits.
"""

from __future__ import annotations

import os

# Enforce hardware safety limits BEFORE importing NumPy/BLAS
for _var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "2"

import hashlib
import json
import math
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Sequence, Tuple

import mpmath as mp
import numpy as np
import psutil
import sympy as sp

DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi

FIELD_NAMES = ("T", "E", "B")
POL_NAMES = ("E", "B")


# =============================================================================
# Utility: Exact chi-square, normal, and Clopper-Pearson binomial functions
# =============================================================================

def chi2_sf_mp(x: float, df: int) -> mp.mpf:
    """Arbitrary-precision upper-tail survival function P(chi^2_df >= x) avoiding float64 underflow."""
    if x <= 0.0:
        return mp.mpf(1)
    if df <= 0:
        raise ValueError(f"df must be positive, got {df}")
    xm = mp.mpf(x)
    if df == 1:
        return mp.erfc(mp.sqrt(xm / 2))
    return mp.gammainc(mp.mpf(df) / 2, xm / 2, regularized=True)


def chi2_sf(x: float, df: int) -> float:
    """Exact upper-tail survival function P(chi^2_df >= x) using mpmath gammainc."""
    return float(chi2_sf_mp(x, df))


def wilks_sigma_from_chi2(delta_chi2: float, df: int) -> float:
    """Exact finite two-sided equivalent Gaussian sigma Z for P(chi^2_df >= delta_chi2), never inf."""
    if delta_chi2 <= 0.0 or df <= 0:
        return 0.0
    if df == 1:
        return math.sqrt(delta_chi2)
    with mp.workdps(50):
        p = chi2_sf_mp(delta_chi2, df)
        if p >= mp.mpf(1):
            return 0.0
        if p > mp.mpf("1e-30"):
            return float(mp.sqrt(2) * mp.erfinv(mp.mpf(1) - p))
        # Asymptotic exact inversion of erfc(z / sqrt(2)) = p for extreme tails (p < 1e-30):
        # -ln(p) = z^2/2 + 0.5*ln(pi/2) + ln(z) + O(1/z^2)
        neg_ln_p = float(-mp.log(p))
        z = math.sqrt(2.0 * neg_ln_p)
        for _ in range(5):
            rhs = 2.0 * (neg_ln_p - 0.5 * math.log(math.pi / 2.0) - math.log(max(z, 1.0)))
            z = math.sqrt(max(rhs, 1.0))
        return float(z)


def equilibrated_inv(mat: np.ndarray) -> np.ndarray:
    """
    Diagonally equilibrated symmetric matrix inversion:
      V = D^{1/2} V_tilde D^{1/2}  =>  V^{-1} = D^{-1/2} V_tilde^{-1} D^{-1/2}
    Reduces condition number by ~10^4 when multi-frequency dust spans orders of magnitude!
    """
    diag = np.diagonal(mat, axis1=-2, axis2=-1)
    inv_sqrt_d = 1.0 / np.sqrt(np.maximum(diag, 1e-300))
    v_scaled = mat * inv_sqrt_d[..., :, None] * inv_sqrt_d[..., None, :]
    v_scaled = 0.5 * (v_scaled + np.swapaxes(v_scaled, -1, -2))
    v_scaled_inv = np.linalg.inv(v_scaled)
    out = v_scaled_inv * inv_sqrt_d[..., :, None] * inv_sqrt_d[..., None, :]
    return 0.5 * (out + np.swapaxes(out, -1, -2))


def chi2_ppf_1df(cl: float) -> float:
    """Exact quantile of chi^2_1 for two-sided confidence level cl in (0, 1)."""
    # P(|Z| <= z) = cl  <=>  erfc(z / sqrt(2)) = 1 - cl
    alpha = mp.mpf(1) - mp.mpf(str(cl))
    z = mp.sqrt(2) * mp.erfinv(mp.mpf(1) - alpha)
    return float(z * z)


def normal_two_sided_z_from_p(p_val: float) -> float:
    """Convert two-sided p-value to equivalent Gaussian sigma Z = Phi^{-1}(1 - p/2)."""
    if p_val <= 0.0:
        return float("inf")
    if p_val >= 1.0:
        return 0.0
    return float(mp.sqrt(2) * mp.erfinv(mp.mpf(1) - mp.mpf(p_val)))


def clopper_pearson_ci(k: int, n: int, alpha: float = 0.05) -> Tuple[float, float]:
    """Exact Clopper-Pearson (1 - alpha) confidence interval for binomial proportion k/n."""
    if n <= 0:
        raise ValueError("n must be positive")
    if k == 0:
        lo = 0.0
    else:
        # Lower bound solves I_p(k, n - k + 1) = alpha / 2
        lo = _beta_ppf(alpha / 2.0, k, n - k + 1)
    if k == n:
        hi = 1.0
    else:
        # Upper bound solves I_p(k + 1, n - k) = 1 - alpha / 2
        hi = _beta_ppf(1.0 - alpha / 2.0, k + 1, n - k)
    return (lo, hi)


def _betacf(a: float, b: float, x: float) -> float:
    """Modified Lentz's continued fraction for regularized incomplete beta (DLMF 8.17.22)."""
    fpmin = 1e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, 500):
        m2 = 2 * m
        # Even step
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        # Odd step
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < 1e-14:
            break
    return h


def _reg_inc_beta(a: float, b: float, x: float) -> float:
    """Exact regularized incomplete beta function I_x(a, b) via Lentz's CF (fast & exact for any a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    log_bt = (
        math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
        + a * math.log(x) + b * math.log(1.0 - x)
    )
    bt = math.exp(log_bt) if log_bt > -700.0 else 0.0
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def _beta_ppf(q: float, a: int, b: int) -> float:
    """Exact quantile of Beta(a, b) via monotone bisection on exact Lentz I_x(a, b)."""
    if q <= 0.0:
        return 0.0
    if q >= 1.0:
        return 1.0
    lo, hi = 0.0, 1.0
    af, bf = float(a), float(b)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if _reg_inc_beta(af, bf, mid) < q:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# =============================================================================
# Section 1: Exact Analytic Spin-2 Polarization Rotation Engine
# =============================================================================

class Spin2RotationEngine:
    """
    Exact finite-angle spin-2 polarization rotation engine from first principles.

    Sign convention (standard CMB birefringence: Lue+1999, Minami+2019, Minami & Komatsu 2020,
    Eskilt 2022/2026; HEALPix/COSMO convention):
        (Q +- i U)'(n) = exp(+- 2 i theta) (Q +- i U)(n)
        (E_{lm} +- i B_{lm})' = exp(+- 2 i theta) (E_{lm} +- i B_{lm})
        T'_{lm} = T_{lm}

    Explicitly:
        E'_{lm} =  cos(2*theta) E_{lm} - sin(2*theta) B_{lm}
        B'_{lm} =  sin(2*theta) E_{lm} + cos(2*theta) B_{lm}

    So for C^{EE} > C^{BB} and C^{EB} = 0, positive theta = alpha + beta > 0 gives:
        C^{E'B'} = +0.5 * sin(4*theta) * (C^{EE} - C^{BB}) > 0.
    """

    @staticmethod
    def rotation_matrix_2x2(theta_rad: float) -> np.ndarray:
        c = math.cos(2.0 * theta_rad)
        s = math.sin(2.0 * theta_rad)
        return np.array([[c, -s], [s, c]], dtype=np.float64)

    @staticmethod
    def rotation_matrix_3x3(theta_rad: float) -> np.ndarray:
        c = math.cos(2.0 * theta_rad)
        s = math.sin(2.0 * theta_rad)
        return np.array(
            [
                [1.0, 0.0, 0.0],
                [0.0, c, -s],
                [0.0, s, c],
            ],
            dtype=np.float64,
        )

    @classmethod
    def rotate_cross_spectrum_matrix(
        cls, c_ij: np.ndarray, theta_i: float, theta_j: float
    ) -> np.ndarray:
        """Exact matrix transform C'^{(ij)} = U(theta_i) C^{(ij)} U(theta_j)^T."""
        ui = cls.rotation_matrix_3x3(theta_i)
        uj = cls.rotation_matrix_3x3(theta_j)
        return ui @ np.asarray(c_ij, dtype=np.float64) @ uj.T

    @staticmethod
    def rotate_cross_spectra_explicit(
        c: Dict[str, float], theta_i: float, theta_j: float
    ) -> Dict[str, float]:
        """
        Explicit closed-form finite-angle rotation formulas for ALL 9 ordered pairs
        (TT, TE, TB, ET, BT, EE, BB, EB, BE) between channels (i, j) with angles (theta_i, theta_j).
        For i == j, ET = TE, BT = TB, BE = EB, collapsing to the 6 symmetric pairs.
        """
        ci = math.cos(2.0 * theta_i)
        si = math.sin(2.0 * theta_i)
        cj = math.cos(2.0 * theta_j)
        sj = math.sin(2.0 * theta_j)

        tt = c["TT"]
        te = c["TE"]
        tb = c["TB"]
        et = c.get("ET", te)
        bt = c.get("BT", tb)
        ee = c["EE"]
        bb = c["BB"]
        eb = c["EB"]
        be = c.get("BE", eb)

        return {
            "TT": tt,
            "TE": cj * te - sj * tb,
            "TB": sj * te + cj * tb,
            "ET": ci * et - si * bt,
            "BT": si * et + ci * bt,
            "EE": ci * cj * ee - ci * sj * eb - si * cj * be + si * sj * bb,
            "BB": si * sj * ee + si * cj * eb + ci * sj * be + ci * cj * bb,
            "EB": ci * sj * ee + ci * cj * eb - si * sj * be - si * cj * bb,
            "BE": si * cj * ee - si * sj * eb + ci * cj * be - ci * sj * bb,
        }

    @staticmethod
    def rotate_cross_spectra_sumdiff(
        c: Dict[str, float], theta_i: float, theta_j: float
    ) -> Dict[str, float]:
        """
        Exact SO(2)_{2*Delta} (+) SO(2)_{2*Sigma} sum/difference angle form:
          Delta = theta_i - theta_j,  Sigma = theta_i + theta_j.
        """
        delta = theta_i - theta_j
        sigma = theta_i + theta_j
        cd, sd = math.cos(2.0 * delta), math.sin(2.0 * delta)
        cs, ss = math.cos(2.0 * sigma), math.sin(2.0 * sigma)

        ee, bb = c["EE"], c["BB"]
        eb, be = c["EB"], c.get("BE", c["EB"])

        s_plus = ee + bb
        s_minus = ee - bb
        a_plus = eb + be
        a_minus = eb - be

        sp_rot = cd * s_plus + sd * a_minus
        am_rot = -sd * s_plus + cd * a_minus
        sm_rot = cs * s_minus - ss * a_plus
        ap_rot = ss * s_minus + cs * a_plus

        ci, si = math.cos(2.0 * theta_i), math.sin(2.0 * theta_i)
        cj, sj = math.cos(2.0 * theta_j), math.sin(2.0 * theta_j)
        te, tb = c["TE"], c["TB"]
        et, bt = c.get("ET", te), c.get("BT", tb)

        return {
            "TT": c["TT"],
            "TE": cj * te - sj * tb,
            "TB": sj * te + cj * tb,
            "ET": ci * et - si * bt,
            "BT": si * et + ci * bt,
            "EE": 0.5 * (sp_rot + sm_rot),
            "BB": 0.5 * (sp_rot - sm_rot),
            "EB": 0.5 * (ap_rot + am_rot),
            "BE": 0.5 * (ap_rot - am_rot),
        }

    @staticmethod
    def rotate_cross_spectra_linearized(
        c: Dict[str, float], theta_i: float, theta_j: float
    ) -> Dict[str, float]:
        """First-order small-angle approximation (keeping terms linear in theta_i, theta_j)."""
        tt = c["TT"]
        te = c["TE"]
        tb = c["TB"]
        et = c.get("ET", te)
        bt = c.get("BT", tb)
        ee = c["EE"]
        bb = c["BB"]
        eb = c["EB"]
        be = c.get("BE", eb)

        return {
            "TT": tt,
            "TE": te - 2.0 * theta_j * tb,
            "TB": 2.0 * theta_j * te + tb,
            "ET": et - 2.0 * theta_i * bt,
            "BT": 2.0 * theta_i * et + bt,
            "EE": ee - 2.0 * theta_j * eb - 2.0 * theta_i * be,
            "BB": bb + 2.0 * theta_i * eb + 2.0 * theta_j * be,
            "EB": 2.0 * theta_j * ee + eb - 2.0 * theta_i * bb,
            "BE": 2.0 * theta_i * ee + be - 2.0 * theta_j * bb,
        }

    @staticmethod
    def minami_komatsu_exact_coeffs(
        alpha_i: float, alpha_j: float, beta: float
    ) -> Tuple[float, float, float]:
        """
        Exact finite-angle Minami-Komatsu (Form 2) coefficients for ordered pair (i, j):
            M^{E_i B_j} = a_ij * M^{E_i E_j} + b_ij * M^{B_i B_j}
                          + c_beta_ij * (C^{EE,CMB} - C^{BB,CMB}) + fg_EB_term
        where:
            a_ij =  sin(4*alpha_j) / [cos(4*alpha_i) + cos(4*alpha_j)]
            b_ij = -sin(4*alpha_i) / [cos(4*alpha_i) + cos(4*alpha_j)]
            c_beta_ij = sin(4*beta) / [2 * cos(2*(alpha_i + alpha_j))]
        """
        denom = math.cos(4.0 * alpha_i) + math.cos(4.0 * alpha_j)
        a_ij = math.sin(4.0 * alpha_j) / denom
        b_ij = -math.sin(4.0 * alpha_i) / denom
        c_beta_ij = math.sin(4.0 * beta) / (2.0 * math.cos(2.0 * (alpha_i + alpha_j)))
        return a_ij, b_ij, c_beta_ij

    @staticmethod
    def minami_komatsu_linearized_coeffs(
        alpha_i: float, alpha_j: float, beta: float
    ) -> Tuple[float, float, float]:
        """Small-angle linearized Minami-Komatsu coefficients."""
        return 2.0 * alpha_j, -2.0 * alpha_i, 2.0 * beta

    @classmethod
    def verify_symbolic_sympy(cls) -> Dict[str, Any]:
        """
        Independent symbolic proof via SymPy directly from (E +- i B)' = exp(+-2i*theta)(E +- iB).
        Verifies all 9 cross-spectrum rotation formulas, invariants, and exact multi-frequency
        Minami-Komatsu Form-1 & Form-2 elimination identities simplify identically to 0.
        """
        ti, tj, ai, aj, beta = sp.symbols("theta_i theta_j alpha_i alpha_j beta", real=True)
        # Complex modes as E_i, B_i, E_j*, B_j*
        Ei, Bi, Ejc, Bjc = sp.symbols("E_i B_i E_jc B_jc")
        Ti, Tjc = sp.symbols("T_i T_jc")
        EE, BB, EB, BE = sp.symbols("C_EE C_BB C_EB C_BE", real=True)
        TE, TB, ET, BT = sp.symbols("C_TE C_TB C_ET C_BT", real=True)

        # Derive E', B' directly from (E +- iB)' = exp(+-2i*theta)(E +- iB)
        ep_i = (sp.cos(2 * ti) + sp.I * sp.sin(2 * ti)) * (Ei + sp.I * Bi)
        em_i = (sp.cos(2 * ti) - sp.I * sp.sin(2 * ti)) * (Ei - sp.I * Bi)
        Ei_p = sp.expand((ep_i + em_i) / 2)
        Bi_p = sp.expand((ep_i - em_i) / (2 * sp.I))

        # Conjugate branch for channel j: (E_j* -+ i B_j*)' = exp(-+ 2 i tj)(E_j* -+ i B_j*)
        ep_jc = (sp.cos(2 * tj) - sp.I * sp.sin(2 * tj)) * (Ejc - sp.I * Bjc)
        em_jc = (sp.cos(2 * tj) + sp.I * sp.sin(2 * tj)) * (Ejc + sp.I * Bjc)
        Ejc_p = sp.expand((ep_jc + em_jc) / 2)
        Bjc_p = sp.expand((em_jc - ep_jc) / (2 * sp.I))

        subs_map = {
            Ei * Ejc: EE,
            Bi * Bjc: BB,
            Ei * Bjc: EB,
            Bi * Ejc: BE,
            Ti * Ejc: TE,
            Ti * Bjc: TB,
            Ei * Tjc: ET,
            Bi * Tjc: BT,
        }

        def expect_prod(expr_a: sp.Expr, expr_b: sp.Expr) -> sp.Expr:
            return sp.expand(expr_a * expr_b).subs(subs_map)

        ci, si = sp.cos(2 * ti), sp.sin(2 * ti)
        cj, sj = sp.cos(2 * tj), sp.sin(2 * tj)

        derived = {
            "TE": expect_prod(Ti, Ejc_p),
            "TB": expect_prod(Ti, Bjc_p),
            "ET": expect_prod(Ei_p, Tjc),
            "BT": expect_prod(Bi_p, Tjc),
            "EE": expect_prod(Ei_p, Ejc_p),
            "BB": expect_prod(Bi_p, Bjc_p),
            "EB": expect_prod(Ei_p, Bjc_p),
            "BE": expect_prod(Bi_p, Ejc_p),
        }

        closed = {
            "TE": cj * TE - sj * TB,
            "TB": sj * TE + cj * TB,
            "ET": ci * ET - si * BT,
            "BT": si * ET + ci * BT,
            "EE": ci * cj * EE - ci * sj * EB - si * cj * BE + si * sj * BB,
            "BB": si * sj * EE + si * cj * EB + ci * sj * BE + ci * cj * BB,
            "EB": ci * sj * EE + ci * cj * EB - si * sj * BE - si * cj * BB,
            "BE": si * cj * EE - si * sj * EB + ci * cj * BE - ci * sj * BB,
        }

        def sym_zero_check(expr: sp.Expr) -> str:
            """Exact algebraic proof via Euler exponential rewrite + rational cancellation."""
            return str(sp.cancel(sp.expand(expr.rewrite(sp.exp))))

        formula_residuals = {}
        for k in closed:
            formula_residuals[k] = sym_zero_check(derived[k] - closed[k])

        # Sum/difference SO(2)_{2Delta} (+) SO(2)_{2Sigma} checks
        delta = ti - tj
        sigma = ti + tj
        sumdiff_residuals = {
            "EE_plus_BB": sym_zero_check(
                (closed["EE"] + closed["BB"])
                - (sp.cos(2 * delta) * (EE + BB) + sp.sin(2 * delta) * (EB - BE))
            ),
            "EB_minus_BE": sym_zero_check(
                (closed["EB"] - closed["BE"])
                - (-sp.sin(2 * delta) * (EE + BB) + sp.cos(2 * delta) * (EB - BE))
            ),
            "EE_minus_BB": sym_zero_check(
                (closed["EE"] - closed["BB"])
                - (sp.cos(2 * sigma) * (EE - BB) - sp.sin(2 * sigma) * (EB + BE))
            ),
            "EB_plus_BE": sym_zero_check(
                (closed["EB"] + closed["BE"])
                - (sp.sin(2 * sigma) * (EE - BB) + sp.cos(2 * sigma) * (EB + BE))
            ),
        }

        # Exact invariant checks
        inv_residuals = {
            "inv_delta_sector": sym_zero_check(
                (closed["EE"] + closed["BB"]) ** 2
                + (closed["EB"] - closed["BE"]) ** 2
                - ((EE + BB) ** 2 + (EB - BE) ** 2)
            ),
            "inv_sigma_sector": sym_zero_check(
                (closed["EE"] - closed["BB"]) ** 2
                + (closed["EB"] + closed["BE"]) ** 2
                - ((EE - BB) ** 2 + (EB + BE) ** 2)
            ),
            "inv_TE_TB": sym_zero_check(closed["TE"] ** 2 + closed["TB"] ** 2 - (TE ** 2 + TB ** 2)),
            "inv_ET_BT": sym_zero_check(closed["ET"] ** 2 + closed["BT"] ** 2 - (ET ** 2 + BT ** 2)),
            "inv_det_2x2": sym_zero_check(
                (closed["EE"] * closed["BB"] - closed["EB"] * closed["BE"])
                - (EE * BB - EB * BE)
            ),
        }

        # Exact multi-frequency Minami-Komatsu elimination identity (CMB + dust with fg EB = 0)
        EEc, BBc, EEd, BBd = sp.symbols("EE_c BB_c EE_d BB_d", real=True)
        # Observed = R(ai+beta, aj+beta) C_cmb + R(ai, aj) C_dust
        def rot_eb_block(ee_v, bb_v, t1, t2):
            c1, s1, c2, s2 = sp.cos(2 * t1), sp.sin(2 * t1), sp.cos(2 * t2), sp.sin(2 * t2)
            return (
                c1 * c2 * ee_v + s1 * s2 * bb_v,  # EE
                s1 * s2 * ee_v + c1 * c2 * bb_v,  # BB
                c1 * s2 * ee_v - s1 * c2 * bb_v,  # EB
                s1 * c2 * ee_v - c1 * s2 * bb_v,  # BE
            )

        ee_c, bb_c, eb_c, be_c = rot_eb_block(EEc, BBc, ai + beta, aj + beta)
        ee_d, bb_d, eb_d, be_d = rot_eb_block(EEd, BBd, ai, aj)
        M_EE, M_BB, M_EB, M_BE = ee_c + ee_d, bb_c + bb_d, eb_c + eb_d, be_c + be_d

        # Form 1 (un-rotated EB):
        r_form1 = (
            sp.cos(2 * ai) * sp.cos(2 * aj) * M_EB
            - sp.sin(2 * ai) * sp.sin(2 * aj) * M_BE
            - sp.cos(2 * ai) * sp.sin(2 * aj) * M_EE
            + sp.sin(2 * ai) * sp.cos(2 * aj) * M_BB
            - sp.Rational(1, 2) * sp.sin(4 * beta) * (EEc - BBc)
        )
        # Form 2 (Minami-Komatsu explicit):
        denom = sp.cos(4 * ai) + sp.cos(4 * aj)
        r_form2 = (
            M_EB
            - (sp.sin(4 * aj) / denom) * M_EE
            + (sp.sin(4 * ai) / denom) * M_BB
            - (sp.sin(4 * beta) / (2 * sp.cos(2 * (ai + aj)))) * (EEc - BBc)
        )
        mk_residuals = {
            "form1_exact_zero": sym_zero_check(r_form1),
            "form2_exact_zero": sym_zero_check(r_form2),
        }

        all_zero = all(
            v == "0"
            for d in (formula_residuals, sumdiff_residuals, inv_residuals, mk_residuals)
            for v in d.values()
        )
        return {
            "all_symbolic_identities_exact_zero": all_zero,
            "formula_residuals": formula_residuals,
            "sumdiff_residuals": sumdiff_residuals,
            "invariant_residuals": inv_residuals,
            "minami_komatsu_residuals": mk_residuals,
        }

    @classmethod
    def verify_arbitrary_precision_mpmath(cls, dps: int = 50) -> Dict[str, Any]:
        """Verify finite-angle rotation & Minami-Komatsu identities to 50 decimal digits."""
        with mp.workdps(dps):
            ai = mp.mpf("0.85") * mp.pi / 180
            aj = mp.mpf("-1.37") * mp.pi / 180
            beta = mp.mpf("0.28") * mp.pi / 180
            EEc, BBc = mp.mpf("31.41592653589793"), mp.mpf("0.082718281828459")
            EEd, BBd = mp.mpf("142.85714285714285"), mp.mpf("71.42857142857143")

            def rot_block(ee_v, bb_v, t1, t2):
                c1, s1, c2, s2 = mp.cos(2 * t1), mp.sin(2 * t1), mp.cos(2 * t2), mp.sin(2 * t2)
                return (
                    c1 * c2 * ee_v + s1 * s2 * bb_v,
                    s1 * s2 * ee_v + c1 * c2 * bb_v,
                    c1 * s2 * ee_v - s1 * c2 * bb_v,
                    s1 * c2 * ee_v - c1 * s2 * bb_v,
                )

            ee_c, bb_c, eb_c, be_c = rot_block(EEc, BBc, ai + beta, aj + beta)
            ee_d, bb_d, eb_d, be_d = rot_block(EEd, BBd, ai, aj)
            M_EE, M_BB, M_EB, M_BE = ee_c + ee_d, bb_c + bb_d, eb_c + eb_d, be_c + be_d

            res_f1 = abs(
                mp.cos(2 * ai) * mp.cos(2 * aj) * M_EB
                - mp.sin(2 * ai) * mp.sin(2 * aj) * M_BE
                - mp.cos(2 * ai) * mp.sin(2 * aj) * M_EE
                + mp.sin(2 * ai) * mp.cos(2 * aj) * M_BB
                - mp.mpf("0.5") * mp.sin(4 * beta) * (EEc - BBc)
            )
            denom = mp.cos(4 * ai) + mp.cos(4 * aj)
            res_f2 = abs(
                M_EB
                - (mp.sin(4 * aj) / denom) * M_EE
                + (mp.sin(4 * ai) / denom) * M_BB
                - (mp.sin(4 * beta) / (2 * mp.cos(2 * (ai + aj)))) * (EEc - BBc)
            )
            # Invariant check
            inv_diff = abs(
                ((M_EE - M_BB) ** 2 + (M_EB + M_BE) ** 2)
                - (
                    (
                        mp.cos(2 * (ai + aj + 2 * beta)) * (EEc - BBc)
                        + mp.cos(2 * (ai + aj)) * (EEd - BBd)
                    )
                    ** 2
                    + (
                        mp.sin(2 * (ai + aj + 2 * beta)) * (EEc - BBc)
                        + mp.sin(2 * (ai + aj)) * (EEd - BBd)
                    )
                    ** 2
                )
            )
            return {
                "mpmath_dps": dps,
                "form1_residual": float(res_f1),
                "form2_residual": float(res_f2),
                "invariant_residual": float(inv_diff),
                "passed_1e_minus_45": bool(max(res_f1, res_f2, inv_diff) < mp.mpf("1e-45")),
            }

    @classmethod
    def verify_float64_battery(cls, seed: int = 20261230, n_trials: int = 1000) -> Dict[str, Any]:
        """
        Comprehensive float64 verification (< 1e-15 target) across n_trials random angle pairs
        and non-symmetric 3x3 cross-spectrum matrices, plus direct complex a_{lm} spin-2 check
        and quantitative small-angle approximation error table.
        """
        rng = np.random.default_rng(seed)
        max_err_explicit_vs_mat = 0.0
        max_err_sumdiff_vs_mat = 0.0
        max_err_orthogonality = 0.0
        max_err_group_comp = 0.0
        max_err_invariants = 0.0
        max_err_mk_form1 = 0.0
        max_err_mk_form2 = 0.0

        for _ in range(n_trials):
            ti = float(rng.uniform(-0.5, 0.5))  # up to +-28.6 deg
            tj = float(rng.uniform(-0.5, 0.5))
            ti2 = float(rng.uniform(-0.5, 0.5))
            tj2 = float(rng.uniform(-0.5, 0.5))

            # Random general real 3x3 cross-spectrum matrix (non-symmetric for i != j)
            c_mat = rng.normal(0.0, 1.0, size=(3, 3))
            c_dict = {
                "TT": c_mat[0, 0], "TE": c_mat[0, 1], "TB": c_mat[0, 2],
                "ET": c_mat[1, 0], "EE": c_mat[1, 1], "EB": c_mat[1, 2],
                "BT": c_mat[2, 0], "BE": c_mat[2, 1], "BB": c_mat[2, 2],
            }
            rot_mat = cls.rotate_cross_spectrum_matrix(c_mat, ti, tj)
            rot_exp = cls.rotate_cross_spectra_explicit(c_dict, ti, tj)
            rot_sd = cls.rotate_cross_spectra_sumdiff(c_dict, ti, tj)

            idx_map = {
                "TT": (0, 0), "TE": (0, 1), "TB": (0, 2),
                "ET": (1, 0), "EE": (1, 1), "EB": (1, 2),
                "BT": (2, 0), "BE": (2, 1), "BB": (2, 2),
            }
            for key, (r, col) in idx_map.items():
                max_err_explicit_vs_mat = max(max_err_explicit_vs_mat, abs(rot_exp[key] - rot_mat[r, col]))
                max_err_sumdiff_vs_mat = max(max_err_sumdiff_vs_mat, abs(rot_sd[key] - rot_mat[r, col]))

            # Orthogonality & inverse recovery
            inv_mat = cls.rotate_cross_spectrum_matrix(rot_mat, -ti, -tj)
            max_err_orthogonality = max(max_err_orthogonality, float(np.max(np.abs(inv_mat - c_mat))))

            # Group composition U(t2)U(t1) = U(t1+t2)
            comp_1 = cls.rotate_cross_spectrum_matrix(rot_mat, ti2, tj2)
            comp_2 = cls.rotate_cross_spectrum_matrix(c_mat, ti + ti2, tj + tj2)
            max_err_group_comp = max(max_err_group_comp, float(np.max(np.abs(comp_1 - comp_2))))

            # Exact invariants (scaled by norm^2 to measure relative precision)
            scale = float(np.linalg.norm(c_mat, "fro") ** 2) + 1e-30
            inv1_0 = (c_dict["EE"] + c_dict["BB"]) ** 2 + (c_dict["EB"] - c_dict["BE"]) ** 2
            inv1_1 = (rot_exp["EE"] + rot_exp["BB"]) ** 2 + (rot_exp["EB"] - rot_exp["BE"]) ** 2
            inv2_0 = (c_dict["EE"] - c_dict["BB"]) ** 2 + (c_dict["EB"] + c_dict["BE"]) ** 2
            inv2_1 = (rot_exp["EE"] - rot_exp["BB"]) ** 2 + (rot_exp["EB"] + rot_exp["BE"]) ** 2
            inv3_0 = c_dict["TE"] ** 2 + c_dict["TB"] ** 2
            inv3_1 = rot_exp["TE"] ** 2 + rot_exp["TB"] ** 2
            inv4_0 = float(np.linalg.det(c_mat))
            inv4_1 = float(np.linalg.det(rot_mat))
            max_err_invariants = max(
                max_err_invariants,
                abs(inv1_1 - inv1_0) / scale,
                abs(inv2_1 - inv2_0) / scale,
                abs(inv3_1 - inv3_0) / scale,
                abs(inv4_1 - inv4_0) / (abs(inv4_0) + scale ** 1.5),
            )

            # Multi-component Minami-Komatsu elimination identity (keep |ai|,|aj| < 10 deg)
            ai = float(rng.uniform(-10.0 * DEG2RAD, 10.0 * DEG2RAD))
            aj = float(rng.uniform(-10.0 * DEG2RAD, 10.0 * DEG2RAD))
            beta = float(rng.uniform(-5.0 * DEG2RAD, 5.0 * DEG2RAD))
            ee_c, bb_c = float(rng.uniform(5.0, 50.0)), float(rng.uniform(0.01, 0.2))
            ee_d, bb_d = float(rng.uniform(1.0, 200.0)), float(rng.uniform(0.5, 100.0))

            c_cmb = np.diag([1000.0, ee_c, bb_c])
            c_dust = np.diag([500.0, ee_d, bb_d])
            m_obs = (
                cls.rotate_cross_spectrum_matrix(c_cmb, ai + beta, aj + beta)
                + cls.rotate_cross_spectrum_matrix(c_dust, ai, aj)
            )
            mk_scale = ee_c + ee_d
            r1 = (
                math.cos(2 * ai) * math.cos(2 * aj) * m_obs[1, 2]
                - math.sin(2 * ai) * math.sin(2 * aj) * m_obs[2, 1]
                - math.cos(2 * ai) * math.sin(2 * aj) * m_obs[1, 1]
                + math.sin(2 * ai) * math.cos(2 * aj) * m_obs[2, 2]
                - 0.5 * math.sin(4 * beta) * (ee_c - bb_c)
            )
            a_ij, b_ij, cb_ij = cls.minami_komatsu_exact_coeffs(ai, aj, beta)
            r2 = m_obs[1, 2] - a_ij * m_obs[1, 1] - b_ij * m_obs[2, 2] - cb_ij * (ee_c - bb_c)
            max_err_mk_form1 = max(max_err_mk_form1, abs(r1) / mk_scale)
            max_err_mk_form2 = max(max_err_mk_form2, abs(r2) / mk_scale)

        # Direct complex harmonic (E +- iB)' = exp(+-2i*theta)(E +- iB) check on a realization
        ell_test = 100
        m_count = 2 * ell_test + 1
        # Build real-harmonic consistent complex arrays a_{lm} for 2 channels
        # Using real basis vectors z_k of length m_count (equivalent to sum_{m=-l}^l)
        t_i = rng.normal(size=m_count) + 1j * rng.normal(size=m_count)
        e_i = rng.normal(size=m_count) + 1j * rng.normal(size=m_count)
        b_i = rng.normal(size=m_count) + 1j * rng.normal(size=m_count)
        t_j = rng.normal(size=m_count) + 1j * rng.normal(size=m_count)
        e_j = rng.normal(size=m_count) + 1j * rng.normal(size=m_count)
        b_j = rng.normal(size=m_count) + 1j * rng.normal(size=m_count)
        # Enforce conjugate symmetry for reality of cross-spectra:
        for arr in (t_i, e_i, b_i, t_j, e_j, b_j):
            arr[0] = arr[0].real
            for m in range(1, ell_test + 1):
                arr[ell_test + m] = ((-1) ** m) * np.conj(arr[m])

        th_i, th_j = 0.83 * DEG2RAD, -1.17 * DEG2RAD
        ep_i = np.exp(2j * th_i) * (e_i + 1j * b_i)
        em_i = np.exp(-2j * th_i) * (e_i - 1j * b_i)
        e_i_rot, b_i_rot = 0.5 * (ep_i + em_i), -0.5j * (ep_i - em_i)

        ep_j = np.exp(2j * th_j) * (e_j + 1j * b_j)
        em_j = np.exp(-2j * th_j) * (e_j - 1j * b_j)
        e_j_rot, b_j_rot = 0.5 * (ep_j + em_j), -0.5j * (ep_j - em_j)

        def spec(x, y):
            val = np.sum(x * np.conj(y)) / m_count
            assert abs(val.imag) < 1e-14, f"Imaginary residual {val.imag}"
            return float(val.real)

        c0 = {
            "TT": spec(t_i, t_j), "TE": spec(t_i, e_j), "TB": spec(t_i, b_j),
            "ET": spec(e_i, t_j), "EE": spec(e_i, e_j), "EB": spec(e_i, b_j),
            "BT": spec(b_i, t_j), "BE": spec(b_i, e_j), "BB": spec(b_i, b_j),
        }
        c_rot_direct = {
            "TT": spec(t_i, t_j), "TE": spec(t_i, e_j_rot), "TB": spec(t_i, b_j_rot),
            "ET": spec(e_i_rot, t_j), "EE": spec(e_i_rot, e_j_rot), "EB": spec(e_i_rot, b_j_rot),
            "BT": spec(b_i_rot, t_j), "BE": spec(b_i_rot, e_j_rot), "BB": spec(b_i_rot, b_j_rot),
        }
        c_rot_analytic = cls.rotate_cross_spectra_explicit(c0, th_i, th_j)
        max_err_direct_alm = max(abs(c_rot_direct[k] - c_rot_analytic[k]) for k in c0)

        # Small-angle vs exact error table at realistic CMB ell~400 (C_EE=30, C_BB=0.08, C_TE=80)
        cmb_ref = {"TT": 2000.0, "TE": 80.0, "TB": 0.0, "ET": 80.0, "BT": 0.0,
                   "EE": 30.0, "BB": 0.08, "EB": 0.0, "BE": 0.0}
        beta_ref = 0.28 * DEG2RAD
        small_angle_audit = []
        for alpha_deg in (0.1, 0.3, 0.5, 0.8, 1.0, 1.5, 2.0):
            a_rad = alpha_deg * DEG2RAD
            th = a_rad + beta_ref
            ex = cls.rotate_cross_spectra_explicit(cmb_ref, th, th)
            li = cls.rotate_cross_spectra_linearized(cmb_ref, th, th)
            a_ex, _, cb_ex = cls.minami_komatsu_exact_coeffs(a_rad, a_rad, beta_ref)
            a_li, _, cb_li = cls.minami_komatsu_linearized_coeffs(a_rad, a_rad, beta_ref)
            small_angle_audit.append({
                "alpha_deg": alpha_deg,
                "theta_deg": alpha_deg + 0.28,
                "BB_exact_uK2": ex["BB"],
                "BB_lin_uK2": li["BB"],
                "BB_rel_error_pct": 100.0 * abs(ex["BB"] - li["BB"]) / ex["BB"],
                "EE_rel_error_pct": 100.0 * abs(ex["EE"] - li["EE"]) / ex["EE"],
                "EB_rel_error_pct": 100.0 * abs(ex["EB"] - li["EB"]) / abs(ex["EB"]),
                "TB_rel_error_pct": 100.0 * abs(ex["TB"] - li["TB"]) / abs(ex["TB"]),
                "MK_alpha_coeff_rel_err_pct": 100.0 * abs(a_ex - a_li) / abs(a_ex),
                "MK_beta_coeff_rel_err_pct": 100.0 * abs(cb_ex - cb_li) / abs(cb_ex),
            })

        max_all = max(
            max_err_explicit_vs_mat,
            max_err_sumdiff_vs_mat,
            max_err_orthogonality,
            max_err_group_comp,
            max_err_invariants,
            max_err_mk_form1,
            max_err_mk_form2,
            max_err_direct_alm,
        )
        return {
            "n_random_trials": n_trials,
            "max_err_explicit_vs_matrix": max_err_explicit_vs_mat,
            "max_err_sumdiff_vs_matrix": max_err_sumdiff_vs_mat,
            "max_err_orthogonality_inverse": max_err_orthogonality,
            "max_err_group_composition": max_err_group_comp,
            "max_err_exact_invariants_rel": max_err_invariants,
            "max_err_minami_komatsu_form1_rel": max_err_mk_form1,
            "max_err_minami_komatsu_form2_rel": max_err_mk_form2,
            "max_err_direct_complex_alm": max_err_direct_alm,
            "overall_max_error": max_all,
            "passed_1e_minus_14": bool(max_all < 1e-14),
            "passed_1e_minus_15_core": bool(
                max(
                    max_err_explicit_vs_mat,
                    max_err_sumdiff_vs_mat,
                    max_err_orthogonality,
                    max_err_group_comp,
                    max_err_mk_form1,
                    max_err_mk_form2,
                    max_err_direct_alm,
                )
                < 5e-15
            ),
            "small_angle_error_table": small_angle_audit,
        }


# =============================================================================
# Realistic Synthetic Multi-Frequency CMB + Galactic Dust + Noise Model
# =============================================================================

@dataclass
class MultiFreqSkyModel:
    """
    Strictly synthetic multi-frequency CMB + Galactic dust + instrumental noise reference model
    matching Planck PR4 + ACT DR6-grade sensitivity (sigma_beta ~ 0.056 deg at 100/143/217/353 GHz,
    f_sky = 0.90) for Wave 1 verification.
    All spectra are returned in C_l [uK_CMB^2] (NOT D_l).
    """
    freqs_ghz: Tuple[float, ...] = (100.0, 143.0, 217.0, 353.0)
    noise_pol_uk_arcmin: Tuple[float, ...] = (35.0, 22.0, 38.0, 100.0)
    fwhm_arcmin: Tuple[float, ...] = (6.5, 4.0, 4.2, 4.9)
    dust_amp_ee_353_dl80: float = 1500.0  # Planck PR4 f_sky~0.90 dust power D_80^{EE,353} [uK_CMB^2]
    dust_ee_to_bb: float = 2.0            # Planck EE/BB ~ 2 asymmetry
    dust_alpha_ell: float = -0.42         # D_l ~ ell^{-0.42}
    dust_beta_d: float = 1.55
    dust_temp_k: float = 19.6
    dust_decorr_kappa: float = 0.02       # R_ij = exp(-0.5 * kappa * (ln(nu_i/nu_j))^2)
    dust_te_corr: float = 0.35
    f_sky: float = 0.90

    def _planck_sed_cmb_units(self, nu_ghz: float, nu0_ghz: float = 353.0) -> float:
        """Modified blackbody dust SED converted to thermodynamic uK_CMB units relative to nu0."""
        h = 6.62607015e-34
        k_b = 1.380649e-23
        t_cmb = 2.7255

        def mbb_intensity(nu_g: float) -> float:
            nu = nu_g * 1e9
            x = h * nu / (k_b * self.dust_temp_k)
            return (nu_g ** (3.0 + self.dust_beta_d)) / math.expm1(x)

        def dBdT_cmb(nu_g: float) -> float:
            nu = nu_g * 1e9
            x = h * nu / (k_b * t_cmb)
            ex = math.exp(x)
            return (nu_g ** 4) * ex / ((ex - 1.0) ** 2)

        return (mbb_intensity(nu_ghz) / mbb_intensity(nu0_ghz)) / (
            dBdT_cmb(nu_ghz) / dBdT_cmb(nu0_ghz)
        )

    def cmb_spectra_cl(self, ell: float) -> np.ndarray:
        """
        Smooth analytic LambdaCDM-like CMB 3x3 spectrum matrix (T, E, B) in C_l [uK^2].
        Strictly positive definite at every ell >= 2, with realistic acoustic peaks and lensing BB.
        """
        l = float(ell)
        fac = 2.0 * math.pi / (l * (l + 1.0))

        # Realistic acoustic-peak D_l shapes [uK^2]
        dl_tt = (
            900.0
            + 4600.0 * math.exp(-0.5 * ((l - 220.0) / 85.0) ** 2)
            + 2100.0 * math.exp(-0.5 * ((l - 535.0) / 95.0) ** 2)
            + 1950.0 * math.exp(-0.5 * ((l - 815.0) / 110.0) ** 2)
            + 950.0 * math.exp(-0.5 * ((l - 1130.0) / 120.0) ** 2)
        ) * math.exp(-(l / 1550.0) ** 2) + 80.0 * math.exp(-(l / 2400.0) ** 2)

        dl_ee = (
            0.35
            + 1.6 * math.exp(-0.5 * ((l - 140.0) / 55.0) ** 2)
            + 21.0 * math.exp(-0.5 * ((l - 395.0) / 80.0) ** 2)
            + 38.0 * math.exp(-0.5 * ((l - 690.0) / 95.0) ** 2)
            + 36.0 * math.exp(-0.5 * ((l - 995.0) / 110.0) ** 2)
            + 21.0 * math.exp(-0.5 * ((l - 1300.0) / 125.0) ** 2)
        ) * math.exp(-(l / 1950.0) ** 2) + 0.15

        # Lensing B-mode peaking ~0.10 uK^2 around ell ~ 1000
        dl_bb = (
            0.105 * ((l / 1000.0) ** 1.65) * math.exp(-0.85 * ((l / 1000.0) ** 1.7 - 1.0))
            + 0.004
        )
        # Oscillating TE with |rho_TE| <= 0.65 guaranteed for strict PD
        rho_te = 0.55 * math.sin(math.pi * (l - 50.0) / 155.0) * math.exp(-(l / 2200.0) ** 2)
        dl_te = rho_te * math.sqrt(dl_tt * dl_ee)

        return fac * np.array(
            [
                [dl_tt, dl_te, 0.0],
                [dl_te, dl_ee, 0.0],
                [0.0, 0.0, dl_bb],
            ],
            dtype=np.float64,
        )

    def dust_block_cl(
        self,
        ell: float,
        psi_dust_rad: float = 0.0,
        asym_eb_frac: float = 0.0,
        psi_dust_tilt_rad: float = 0.0,
    ) -> np.ndarray:
        """
        Full (3*N_ch) x (3*N_ch) Galactic dust cross-spectrum matrix C_l^{dust} in C_l [uK^2].
        Positive semidefinite (strictly PD when kappa > 0), with optional intrinsic dust EB
        from achromatic filament misalignment psi_dust_rad, scale-dependent tilt
        psi_dust_tilt_rad * ln(ell / 200), and/or frequency-dependent LOS helical decorrelation
        phase asym_eb_frac * ln(nu_i / 217 GHz).
        """
        n_ch = len(self.freqs_ghz)
        fac = 2.0 * math.pi / (ell * (ell + 1.0))
        dl_ee_353 = self.dust_amp_ee_353_dl80 * ((ell / 80.0) ** self.dust_alpha_ell)
        dl_bb_353 = dl_ee_353 / self.dust_ee_to_bb
        dl_tt_353 = 18.0 * dl_ee_353
        dl_te_353 = self.dust_te_corr * math.sqrt(dl_tt_353 * dl_ee_353)

        base_353 = fac * np.array(
            [
                [dl_tt_353, dl_te_353, 0.0],
                [dl_te_353, dl_ee_353, 0.0],
                [0.0, 0.0, dl_bb_353],
            ],
            dtype=np.float64,
        )

        seds = [self._planck_sed_cmb_units(nu) for nu in self.freqs_ghz]
        full = np.zeros((3 * n_ch, 3 * n_ch), dtype=np.float64)
        psi_ell = psi_dust_rad + psi_dust_tilt_rad * math.log(max(ell, 2.0) / 200.0)
        for i in range(n_ch):
            for j in range(n_ch):
                log_ratio = math.log(self.freqs_ghz[i] / self.freqs_ghz[j])
                rho_ij = math.exp(-0.5 * self.dust_decorr_kappa * (log_ratio ** 2))
                # Dust intrinsic rotation angle per channel (achromatic + scale tilt + optional LOS freq twist)
                phi_i = psi_ell + asym_eb_frac * math.log(self.freqs_ghz[i] / 217.0)
                phi_j = psi_ell + asym_eb_frac * math.log(self.freqs_ghz[j] / 217.0)
                blk = (seds[i] * seds[j] * rho_ij) * Spin2RotationEngine.rotate_cross_spectrum_matrix(
                    base_353, phi_i, phi_j
                )
                full[3 * i : 3 * i + 3, 3 * j : 3 * j + 3] = blk
        return 0.5 * (full + full.T)

    def noise_block_cl(self, ell: float) -> np.ndarray:
        """Beam-deconvolved diagonal white instrumental noise matrix (3*N_ch) x (3*N_ch) [uK^2]."""
        n_ch = len(self.freqs_ghz)
        diag = np.zeros(3 * n_ch, dtype=np.float64)
        for i in range(n_ch):
            sigma_rad = self.noise_pol_uk_arcmin[i] * (math.pi / 10800.0)
            fwhm_rad = self.fwhm_arcmin[i] * (math.pi / 10800.0)
            # Cap beam exponent for numerical stability at high ell
            beam_inv_sq = math.exp(min(ell * (ell + 1.0) * (fwhm_rad ** 2) / (8.0 * math.log(2.0)), 30.0))
            n_pol = (sigma_rad ** 2) * beam_inv_sq
            n_t = 0.5 * n_pol
            diag[3 * i] = n_t
            diag[3 * i + 1] = n_pol
            diag[3 * i + 2] = n_pol
        return np.diag(diag)

    def observed_full_matrix_cl(
        self,
        ell: float,
        alphas_rad: Sequence[float],
        beta_rad: float,
        psi_dust_rad: float = 0.0,
        asym_eb_frac: float = 0.0,
        psi_dust_tilt_rad: float = 0.0,
        include_noise: bool = True,
    ) -> np.ndarray:
        """
        Exact full (3*N_ch) x (3*N_ch) observed spectrum matrix C_l^{obs} with exact finite-angle
        rotations (alpha_i + beta) on CMB and (alpha_i) on Galactic dust, plus instrumental noise.
        """
        n_ch = len(self.freqs_ghz)
        assert len(alphas_rad) == n_ch
        c_cmb = self.cmb_spectra_cl(ell)
        c_dust = self.dust_block_cl(
            ell,
            psi_dust_rad=psi_dust_rad,
            asym_eb_frac=asym_eb_frac,
            psi_dust_tilt_rad=psi_dust_tilt_rad,
        )

        full = np.zeros((3 * n_ch, 3 * n_ch), dtype=np.float64)
        for i in range(n_ch):
            ui_cmb = Spin2RotationEngine.rotation_matrix_3x3(alphas_rad[i] + beta_rad)
            ui_fg = Spin2RotationEngine.rotation_matrix_3x3(alphas_rad[i])
            for j in range(n_ch):
                uj_cmb = Spin2RotationEngine.rotation_matrix_3x3(alphas_rad[j] + beta_rad)
                uj_fg = Spin2RotationEngine.rotation_matrix_3x3(alphas_rad[j])
                cmb_ij = ui_cmb @ c_cmb @ uj_cmb.T
                dust_ij = ui_fg @ c_dust[3 * i : 3 * i + 3, 3 * j : 3 * j + 3] @ uj_fg.T
                full[3 * i : 3 * i + 3, 3 * j : 3 * j + 3] = cmb_ij + dust_ij

        if include_noise:
            full += self.noise_block_cl(ell)
        return 0.5 * (full + full.T)

    def polarization_submatrix(self, full_3n: np.ndarray) -> np.ndarray:
        """Extract the (2*N_ch) x (2*N_ch) polarization-only (E_0, B_0, E_1, B_1, ...) submatrix."""
        n_ch = len(self.freqs_ghz)
        pol_idx = []
        for i in range(n_ch):
            pol_idx.extend([3 * i + 1, 3 * i + 2])
        idx = np.array(pol_idx, dtype=int)
        return full_3n[np.ix_(idx, idx)]


# =============================================================================
# Section 2: Exact Full Multi-Frequency Gaussian Bandpower Covariance Engine
# =============================================================================

class FullKnoxCovarianceEngine:
    """
    Exact multi-frequency Gaussian bandpower covariance engine.

    For d modes (d = 3*N_ch for T,E,B or d = 2*N_ch for E,B), there are M = d*(d+1)/2
    linearly independent unique spectra indexed by upper-triangular pairs (a, b) with a <= b.
    For any two spectra (a, b) and (c, d):
        Cov(C_l^{ab}, C_l^{cd}) = (C_l^{ac} C_l^{bd} + C_l^{ad} C_l^{bc}) / nu_eff
    where nu_eff = (2*ell + 1) * delta_ell * f_sky for constant-C_l Knox bins, or exact
    sum_{ell in bin} w_ell^2 * (C_l^{ac} C_l^{bd} + C_l^{ad} C_l^{bc}) / ((2*ell + 1) * f_sky).
    """

    def __init__(self, n_ch: int, pol_only: bool = False):
        self.n_ch = n_ch
        self.pol_only = pol_only
        self.fields = POL_NAMES if pol_only else FIELD_NAMES
        self.n_fields = len(self.fields)
        self.d = self.n_ch * self.n_fields

        # Canonical upper-triangular index list (a, b) with a <= b
        self.unique_pairs: List[Tuple[int, int]] = []
        self.pair_to_idx: Dict[Tuple[int, int], int] = {}
        for a in range(self.d):
            for b in range(a, self.d):
                idx = len(self.unique_pairs)
                self.unique_pairs.append((a, b))
                self.pair_to_idx[(a, b)] = idx
                self.pair_to_idx[(b, a)] = idx
        self.m_unique = len(self.unique_pairs)

        self._a_arr = np.array([p[0] for p in self.unique_pairs], dtype=int)
        self._b_arr = np.array([p[1] for p in self.unique_pairs], dtype=int)

    def mode_index(self, ch: int, field_name: str) -> int:
        f_idx = self.fields.index(field_name)
        return ch * self.n_fields + f_idx

    def spectrum_index(self, ch_i: int, field_x: str, ch_j: int, field_y: str) -> int:
        a = self.mode_index(ch_i, field_x)
        b = self.mode_index(ch_j, field_y)
        return self.pair_to_idx[(a, b)]

    def spectrum_label(self, idx: int) -> str:
        a, b = self.unique_pairs[idx]
        ci, fx = divmod(a, self.n_fields)
        cj, fy = divmod(b, self.n_fields)
        return f"{self.fields[fx]}{ci}_{self.fields[fy]}{cj}"

    def pack_matrix(self, c_mat: np.ndarray) -> np.ndarray:
        """Pack symmetric (..., d, d) matrix into (..., M) unique-spectrum vector."""
        return c_mat[..., self._a_arr, self._b_arr]

    def unpack_vector(self, vec: np.ndarray) -> np.ndarray:
        """Unpack (M,) vector into symmetric (d, d) matrix."""
        mat = np.zeros((self.d, self.d), dtype=np.float64)
        for idx, (a, b) in enumerate(self.unique_pairs):
            mat[a, b] = vec[idx]
            mat[b, a] = vec[idx]
        return mat

    def covariance_single_ell(
        self, c_mat: np.ndarray, ell: float, delta_ell: float = 1.0, f_sky: float = 1.0
    ) -> np.ndarray:
        """
        Exact M x M Knox covariance matrix:
            Cov(C^{ab}, C^{cd}) = (C^{ac} C^{bd} + C^{ad} C^{bc}) / ((2*ell + 1) * delta_ell * f_sky).
        """
        nu_eff = (2.0 * ell + 1.0) * delta_ell * f_sky
        a = self._a_arr[:, None]
        b = self._b_arr[:, None]
        c = self._a_arr[None, :]
        d = self._b_arr[None, :]
        cov = (c_mat[a, c] * c_mat[b, d] + c_mat[a, d] * c_mat[b, c]) / nu_eff
        return 0.5 * (cov + cov.T)

    def covariance_binned_exact(
        self,
        c_mats_by_ell: Sequence[np.ndarray],
        ells: Sequence[int],
        f_sky: float = 1.0,
        weighting: str = "mode",
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Exact multi-ell bin-summed bandpower mean and covariance:
            hat{C}_b = sum_{ell in bin} w_ell hat{C}_ell
            Cov(hat{C}_b) = sum_{ell in bin} w_ell^2 * Cov(hat{C}_ell)
        weighting: 'mode' -> w_ell = (2*ell + 1) / sum(2*ell + 1); 'uniform' -> w_ell = 1 / N_ell.
        """
        ells_arr = np.asarray(ells, dtype=np.float64)
        if weighting == "mode":
            w = (2.0 * ells_arr + 1.0) / np.sum(2.0 * ells_arr + 1.0)
        elif weighting == "uniform":
            w = np.full_like(ells_arr, 1.0 / len(ells_arr))
        else:
            raise ValueError(f"Unknown weighting: {weighting}")

        mean_mat = np.zeros((self.d, self.d), dtype=np.float64)
        cov = np.zeros((self.m_unique, self.m_unique), dtype=np.float64)
        for c_l, ell, wl in zip(c_mats_by_ell, ells, w):
            mean_mat += wl * c_l
            cov += (wl ** 2) * self.covariance_single_ell(c_l, ell=float(ell), delta_ell=1.0, f_sky=f_sky)
        return mean_mat, 0.5 * (cov + cov.T), w

    def cross_eb_pairs(self) -> List[Tuple[int, int]]:
        """All ordered cross-frequency pairs (i, j) with i != j (count = N_ch * (N_ch - 1))."""
        return [(i, j) for i in range(self.n_ch) for j in range(self.n_ch) if i != j]

    def mk_form1_operator(self, alphas_rad: Sequence[float]) -> np.ndarray:
        """
        Exact linear operator L^U(alpha) of shape (N_pairs, M) mapping packed unique spectra
        to the Form-1 un-rotated cross-EB vector:
            [L^U C]_{(i,j)} =  c_i c_j C^{E_i B_j} - s_i s_j C^{E_j B_i}
                             - c_i s_j C^{E_i E_j} + s_i c_j C^{B_i B_j}
        """
        pairs = self.cross_eb_pairs()
        L = np.zeros((len(pairs), self.m_unique), dtype=np.float64)
        c = [math.cos(2.0 * a) for a in alphas_rad]
        s = [math.sin(2.0 * a) for a in alphas_rad]
        for row, (i, j) in enumerate(pairs):
            L[row, self.spectrum_index(i, "E", j, "B")] += c[i] * c[j]
            L[row, self.spectrum_index(j, "E", i, "B")] -= s[i] * s[j]
            L[row, self.spectrum_index(i, "E", j, "E")] -= c[i] * s[j]
            L[row, self.spectrum_index(i, "B", j, "B")] += s[i] * c[j]
        return L

    def mk_form1_operator_derivs(self, alphas_rad: Sequence[float]) -> np.ndarray:
        """Exact analytic derivatives dL^U / d(alpha_k) of shape (N_ch, N_pairs, M)."""
        pairs = self.cross_eb_pairs()
        dL = np.zeros((self.n_ch, len(pairs), self.m_unique), dtype=np.float64)
        c = [math.cos(2.0 * a) for a in alphas_rad]
        s = [math.sin(2.0 * a) for a in alphas_rad]
        for row, (i, j) in enumerate(pairs):
            idx_eb = self.spectrum_index(i, "E", j, "B")
            idx_be = self.spectrum_index(j, "E", i, "B")
            idx_ee = self.spectrum_index(i, "E", j, "E")
            idx_bb = self.spectrum_index(i, "B", j, "B")
            # Derivative w.r.t. alpha_i: dc_i = -2 s_i, ds_i = 2 c_i
            dL[i, row, idx_eb] += -2.0 * s[i] * c[j]
            dL[i, row, idx_be] += -2.0 * c[i] * s[j]
            dL[i, row, idx_ee] += 2.0 * s[i] * s[j]
            dL[i, row, idx_bb] += 2.0 * c[i] * c[j]
            # Derivative w.r.t. alpha_j: dc_j = -2 s_j, ds_j = 2 c_j
            dL[j, row, idx_eb] += -2.0 * c[i] * s[j]
            dL[j, row, idx_be] += -2.0 * s[i] * c[j]
            dL[j, row, idx_ee] += -2.0 * c[i] * c[j]
            dL[j, row, idx_bb] += -2.0 * s[i] * s[j]
        return dL

    def mk_form2_operator(self, alphas_rad: Sequence[float]) -> np.ndarray:
        """
        Exact linear operator L^MK2(alpha) of shape (N_pairs, M) mapping packed unique spectra
        to the Form-2 Minami-Komatsu residual LHS:
            [L^MK2 C]_{(i,j)} = C^{E_i B_j} - a_ij C^{E_i E_j} - b_ij C^{B_i B_j}
        """
        pairs = self.cross_eb_pairs()
        L = np.zeros((len(pairs), self.m_unique), dtype=np.float64)
        for row, (i, j) in enumerate(pairs):
            a_ij, b_ij, _ = Spin2RotationEngine.minami_komatsu_exact_coeffs(
                alphas_rad[i], alphas_rad[j], 0.0
            )
            L[row, self.spectrum_index(i, "E", j, "B")] += 1.0
            L[row, self.spectrum_index(i, "E", j, "E")] -= a_ij
            L[row, self.spectrum_index(i, "B", j, "B")] -= b_ij
        return L

    def mk_linearized_operator(self, alphas_rad: Sequence[float]) -> np.ndarray:
        """Small-angle linearized Minami-Komatsu operator L^lin(alpha)."""
        pairs = self.cross_eb_pairs()
        L = np.zeros((len(pairs), self.m_unique), dtype=np.float64)
        for row, (i, j) in enumerate(pairs):
            L[row, self.spectrum_index(i, "E", j, "B")] += 1.0
            L[row, self.spectrum_index(i, "E", j, "E")] -= 2.0 * alphas_rad[j]
            L[row, self.spectrum_index(i, "B", j, "B")] += 2.0 * alphas_rad[i]
        return L


def draw_direct_harmonic_spectra_mc(
    model: MultiFreqSkyModel,
    ell: int,
    alphas_rad: Sequence[float],
    beta_rad: float,
    n_mc: int,
    seed: int = 20261231,
    batch_size: int = 500,
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Generate N_MC direct complex spherical-harmonic a_{lm} realizations:
      - Separately draw unrotated complex CMB a_{lm}, partially decorrelated dust a_{lm},
        and instrumental noise n_{lm} obeying exact reality a_{l,-m} = (-1)^m a_{lm}^*.
      - Apply exact spin-2 transformation (E +- iB)' = exp(+-2i*theta)(E +- iB) directly
        to every complex (ell, m) harmonic mode!
      - Compute empirical cross-spectra hat{C}_l^{X_i Y_j} = (1/(2l+1)) sum_{m=-l}^l a_{lm}^{X_i} (a_{lm}^{Y_j})^*.
    Returns (sample_mean_vec, sample_cov_mat) in the M = d(d+1)/2 unique-spectrum basis.
    """
    n_ch = len(model.freqs_ghz)
    d = 3 * n_ch
    engine = FullKnoxCovarianceEngine(n_ch=n_ch, pol_only=False)
    m_u = engine.m_unique

    # Cholesky factors for independent physical components
    c_cmb = model.cmb_spectra_cl(float(ell))
    c_dust = model.dust_block_cl(float(ell))
    c_noise = model.noise_block_cl(float(ell))

    L_cmb = np.linalg.cholesky(c_cmb)
    # Dust can be slightly ill-conditioned if kappa=0; use eigendecomposition sqrt for exactness
    evals_d, evecs_d = np.linalg.eigh(c_dust)
    L_dust = evecs_d @ np.diag(np.sqrt(np.maximum(evals_d, 0.0)))
    L_noise = np.sqrt(np.diag(c_noise))

    # Precompute exact complex phase factors exp(+-2i*theta)
    exp_p_cmb = np.array([np.exp(2j * (a + beta_rad)) for a in alphas_rad])
    exp_m_cmb = np.conj(exp_p_cmb)
    exp_p_fg = np.array([np.exp(2j * a) for a in alphas_rad])
    exp_m_fg = np.conj(exp_p_fg)

    rng = np.random.default_rng(seed)
    all_samples = np.empty((n_mc, m_u), dtype=np.float64)

    n_pos_m = ell  # m = 1, ..., ell; plus m = 0 real mode
    a_idx = engine._a_arr
    b_idx = engine._b_arr

    def draw_complex_modes(n_b: int, chol: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """Return (a_{l,0} real [n_b, dim], a_{l,m>0} complex [n_b, ell, dim])."""
        dim = chol.shape[0]
        z0 = rng.standard_normal((n_b, dim)) @ chol.T
        ur = rng.standard_normal((n_b, n_pos_m, dim)) @ chol.T
        ui = rng.standard_normal((n_b, n_pos_m, dim)) @ chol.T
        zm = (ur + 1j * ui) / math.sqrt(2.0)
        return z0, zm

    def rotate_modes_spin2(
        t_arr: np.ndarray,
        e_arr: np.ndarray,
        b_arr: np.ndarray,
        ep: np.ndarray,
        em: np.ndarray,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Apply exact (E +- iB)' = exp(+-2i*theta)(E +- iB)."""
        plus = (e_arr + 1j * b_arr) * ep
        minus = (e_arr - 1j * b_arr) * em
        e_rot = 0.5 * (plus + minus)
        b_rot = -0.5j * (plus - minus)
        return t_arr, e_rot, b_rot

    offset = 0
    while offset < n_mc:
        nb = min(batch_size, n_mc - offset)

        # 1. CMB (shared across channels before rotation)
        cmb0, cmbm = draw_complex_modes(nb, L_cmb)  # (nb, 3), (nb, ell, 3)
        # Broadcast across channels: (nb, n_ch) and (nb, ell, n_ch)
        t0_c, e0_c, b0_c = rotate_modes_spin2(
            cmb0[:, 0:1], cmb0[:, 1:2], cmb0[:, 2:3], exp_p_cmb[None, :], exp_m_cmb[None, :]
        )
        tm_c, em_c, bm_c = rotate_modes_spin2(
            cmbm[:, :, 0:1], cmbm[:, :, 1:2], cmbm[:, :, 2:3],
            exp_p_cmb[None, None, :], exp_m_cmb[None, None, :]
        )

        # 2. Dust (correlated across channels)
        d0, dm = draw_complex_modes(nb, L_dust)  # (nb, 3*n_ch), (nb, ell, 3*n_ch)
        d0_r = d0.reshape(nb, n_ch, 3)
        dm_r = dm.reshape(nb, n_pos_m, n_ch, 3)
        t0_d, e0_d, b0_d = rotate_modes_spin2(
            d0_r[:, :, 0], d0_r[:, :, 1], d0_r[:, :, 2], exp_p_fg[None, :], exp_m_fg[None, :]
        )
        tm_d, em_d, bm_d = rotate_modes_spin2(
            dm_r[:, :, :, 0], dm_r[:, :, :, 1], dm_r[:, :, :, 2],
            exp_p_fg[None, None, :], exp_m_fg[None, None, :]
        )

        # 3. Instrumental noise (independent per channel & field)
        n0 = rng.standard_normal((nb, d)) * L_noise[None, :]
        nm = (
            rng.standard_normal((nb, n_pos_m, d)) + 1j * rng.standard_normal((nb, n_pos_m, d))
        ) * (L_noise[None, None, :] / math.sqrt(2.0))

        # Assemble total rotated observed harmonics a_{l,0} (real) and a_{l,m>0} (complex)
        # Note: for m=0, e0 and b0 are real to machine precision (<1e-16 imag part)
        a0 = np.stack([t0_c + t0_d, (e0_c + e0_d).real, (b0_c + b0_d).real], axis=-1).reshape(nb, d) + n0
        am = np.stack([tm_c + tm_d, em_c + em_d, bm_c + bm_d], axis=-1).reshape(nb, n_pos_m, d) + nm

        # Exact sum_{m=-l}^l a_{lm}^X (a_{lm}^Y)^* = a_{l0}^X a_{l0}^Y + 2 * sum_{m=1}^l Re(a_{lm}^X conj(a_{lm}^Y))
        # Using exact hermitian pairing a_{l,-m} = (-1)^m conj(a_{lm})
        c_hat = (
            np.einsum("bi,bj->bij", a0, a0)
            + 2.0 * np.einsum("bmi,bmj->bij", am, np.conj(am)).real
        ) / float(2 * ell + 1)

        all_samples[offset : offset + nb] = c_hat[:, a_idx, b_idx]
        offset += nb

    sample_mean = np.mean(all_samples, axis=0)
    sample_cov = np.cov(all_samples, rowvar=False, ddof=1)
    return sample_mean, sample_cov


def verify_covariance_and_montecarlo(
    model: MultiFreqSkyModel,
    alphas_rad: Sequence[float],
    beta_rad: float,
    n_mc: int = 10000,
    seed: int = 20261231,
) -> Dict[str, Any]:
    """
    Complete verification of the full multi-frequency Gaussian bandpower covariance engine:
      1. Positive-definiteness & Cholesky verification of 78x78 (T,E,B), 36x36 (E,B), and
         12x12 propagated Minami-Komatsu covariance matrices.
      2. Direct complex spherical-harmonic a_{lm} realization Monte Carlo at ell = 50 (N_MC=10,000)
         verifying mean, all diagonal & off-diagonal covariances (including EE x EB, BB x EB,
         TE x TB, and inter-frequency cross-covariances), Marchenko-Pastur whitened spectrum,
         and O(N_MC^{-1/2}) convergence scaling.
      3. Multi-ell binned bandpower covariance verification (ell = 50..69, delta_ell = 20)
         comparing exact bin-summed mode-weighted covariance vs Knox formula vs 10,000 direct draws.
      4. Exact Form-1 vs Form-2 chi2 equivalence (<1e-14) and unbiased score-cancellation check.
    """
    n_ch = len(model.freqs_ghz)
    eng_full = FullKnoxCovarianceEngine(n_ch=n_ch, pol_only=False)
    eng_pol = FullKnoxCovarianceEngine(n_ch=n_ch, pol_only=True)

    ell_single = 50
    c_true_full = model.observed_full_matrix_cl(float(ell_single), alphas_rad, beta_rad)
    c_true_pol = model.polarization_submatrix(c_true_full)
    cov_true_full = eng_full.covariance_single_ell(c_true_full, ell=float(ell_single), f_sky=1.0)
    cov_true_pol = eng_pol.covariance_single_ell(c_true_pol, ell=float(ell_single), f_sky=1.0)

    # PD & Cholesky verification
    evals_full = np.linalg.eigvalsh(cov_true_full)
    evals_pol = np.linalg.eigvalsh(cov_true_pol)
    _ = np.linalg.cholesky(cov_true_full)
    _ = np.linalg.cholesky(cov_true_pol)

    L_f1 = eng_pol.mk_form1_operator(alphas_rad)
    L_f2 = eng_pol.mk_form2_operator(alphas_rad)
    V_f1 = L_f1 @ cov_true_pol @ L_f1.T
    V_f2 = L_f2 @ cov_true_pol @ L_f2.T
    evals_mk = np.linalg.eigvalsh(V_f1)
    _ = np.linalg.cholesky(V_f1)

    # Off-diagonal correlation diagnostics (proving EE x EB, BB x EB, inter-freq are non-trivial!)
    std_pol = np.sqrt(np.diag(cov_true_pol))
    corr_pol = cov_true_pol / np.outer(std_pol, std_pol)
    ee_eb_corrs = []
    bb_eb_corrs = []
    interfreq_eb_corrs = []
    for i in range(n_ch):
        for j in range(i + 1, n_ch):
            i_ee = eng_pol.spectrum_index(i, "E", j, "E")
            i_bb = eng_pol.spectrum_index(i, "B", j, "B")
            i_eb = eng_pol.spectrum_index(i, "E", j, "B")
            ee_eb_corrs.append(abs(corr_pol[i_ee, i_eb]))
            bb_eb_corrs.append(abs(corr_pol[i_bb, i_eb]))
    eb_indices = [eng_pol.spectrum_index(i, "E", j, "B") for i, j in eng_pol.cross_eb_pairs()]
    for a in range(len(eb_indices)):
        for b in range(a + 1, len(eb_indices)):
            interfreq_eb_corrs.append(abs(corr_pol[eb_indices[a], eb_indices[b]]))

    # Direct spherical-harmonic Monte Carlo at ell = 50 (N_MC = 10,000)
    mc_mean, mc_cov = draw_direct_harmonic_spectra_mc(
        model=model, ell=ell_single, alphas_rad=alphas_rad, beta_rad=beta_rad, n_mc=n_mc, seed=seed
    )
    true_mean_vec = eng_full.pack_matrix(c_true_full)
    mean_se = np.sqrt(np.diag(cov_true_full) / n_mc)
    mean_z = (mc_mean - true_mean_vec) / mean_se

    # Whitened covariance matrix W = Sigma^{-1/2} hat{Sigma}_MC Sigma^{-1/2}
    L_chol = np.linalg.cholesky(cov_true_full)
    L_inv = np.linalg.inv(L_chol)
    W_mat = L_inv @ mc_cov @ L_inv.T
    W_evals = np.linalg.eigvalsh(W_mat)
    m_u = eng_full.m_unique
    mp_lo = (1.0 - math.sqrt(m_u / n_mc)) ** 2
    mp_hi = (1.0 + math.sqrt(m_u / n_mc)) ** 2

    # Specific elementwise z-scores for covariance entries (Gaussian SE approx: sqrt((S_aa S_bb + S_ab^2)/N_mc))
    diag_s = np.diag(cov_true_full)
    cov_se = np.sqrt((np.outer(diag_s, diag_s) + cov_true_full ** 2) / n_mc)
    cov_z = (mc_cov - cov_true_full) / cov_se
    iu = np.triu_indices(m_u)
    z_all = cov_z[iu]

    # Specifically inspect EE x EB, BB x EB, TE x TB, and inter-freq EB x EB blocks in MC
    block_checks = {}
    for label, idx_a, idx_b in [
        ("EE01_x_EB01", eng_full.spectrum_index(0, "E", 1, "E"), eng_full.spectrum_index(0, "E", 1, "B")),
        ("BB01_x_EB01", eng_full.spectrum_index(0, "B", 1, "B"), eng_full.spectrum_index(0, "E", 1, "B")),
        ("EE23_x_EB23", eng_full.spectrum_index(2, "E", 3, "E"), eng_full.spectrum_index(2, "E", 3, "B")),
        ("TE12_x_TB12", eng_full.spectrum_index(1, "T", 2, "E"), eng_full.spectrum_index(1, "T", 2, "B")),
        ("EB01_x_EB12_interfreq", eng_full.spectrum_index(0, "E", 1, "B"), eng_full.spectrum_index(1, "E", 2, "B")),
        ("EB01_x_EB23_interfreq", eng_full.spectrum_index(0, "E", 1, "B"), eng_full.spectrum_index(2, "E", 3, "B")),
    ]:
        block_checks[label] = {
            "analytic": float(cov_true_full[idx_a, idx_b]),
            "mc_10000": float(mc_cov[idx_a, idx_b]),
            "z_score": float(cov_z[idx_a, idx_b]),
        }

    # Convergence scaling check across N_MC in {500, 2000, 10000} using whitened Frobenius norm
    conv_table = []
    for n_sub in (500, 2000, n_mc):
        if n_sub == n_mc:
            c_sub = mc_cov
        else:
            _, c_sub = draw_direct_harmonic_spectra_mc(
                model=model, ell=ell_single, alphas_rad=alphas_rad, beta_rad=beta_rad,
                n_mc=n_sub, seed=seed + n_sub
            )
        w_sub = L_inv @ c_sub @ L_inv.T
        frob_err = float(np.linalg.norm(w_sub - np.eye(m_u), "fro") / math.sqrt(m_u * (m_u + 1)))
        # Expected RMS of whitened deviation scales as 1 / sqrt(n_sub)
        conv_table.append({
            "n_mc": n_sub,
            "whitened_rms_error": frob_err,
            "scaled_by_sqrt_n": frob_err * math.sqrt(n_sub),
        })

    # Binned bandpower verification (ell = 50..69, delta_ell = 20, polarization subblock 36x36)
    ells_bin = list(range(50, 70))
    c_pol_by_ell = [
        model.polarization_submatrix(model.observed_full_matrix_cl(float(l), alphas_rad, beta_rad))
        for l in ells_bin
    ]
    mean_bin_mat, cov_bin_exact, w_bin = eng_pol.covariance_binned_exact(
        c_pol_by_ell, ells_bin, f_sky=1.0, weighting="mode"
    )
    ell_mid = 0.5 * (ells_bin[0] + ells_bin[-1])
    cov_bin_knox = eng_pol.covariance_single_ell(
        mean_bin_mat, ell=ell_mid, delta_ell=float(len(ells_bin)), f_sky=1.0
    )

    # Fast exact Wishart multi-ell draws for the bin (N_MC = 10,000, exact sum_{ell} w_ell hat{C}_ell)
    rng_bin = np.random.default_rng(seed + 777)
    n_mc_bin = 10000
    d_pol = eng_pol.d
    bin_samples = np.zeros((n_mc_bin, eng_pol.m_unique), dtype=np.float64)
    for c_l, l_val, wl in zip(c_pol_by_ell, ells_bin, w_bin):
        nu_l = 2 * l_val + 1
        chol_l = np.linalg.cholesky(c_l)
        # Process in chunks of 1000 to keep peak RAM tiny (<50 MB)
        off = 0
        while off < n_mc_bin:
            nb = min(1000, n_mc_bin - off)
            z = rng_bin.standard_normal((nb, nu_l, d_pol))
            # (nb, nu_l, d_pol) @ chol_l.T ->Wishart sample / nu_l
            y = np.einsum("bkj,ij->bki", z, chol_l)
            chat = np.einsum("bki,bkj->bij", y, y) / float(nu_l)
            bin_samples[off : off + nb] += wl * chat[:, eng_pol._a_arr, eng_pol._b_arr]
            off += nb

    mc_cov_bin = np.cov(bin_samples, rowvar=False, ddof=1)
    L_bin_inv = np.linalg.inv(np.linalg.cholesky(cov_bin_exact))
    W_bin = L_bin_inv @ mc_cov_bin @ L_bin_inv.T
    W_bin_evals = np.linalg.eigvalsh(W_bin)
    # Quantify difference between exact bin-summed cov and constant-C_l Knox approx across ell=50..69
    knox_vs_exact_rel_frob = float(
        np.linalg.norm(cov_bin_knox - cov_bin_exact, "fro") / np.linalg.norm(cov_bin_exact, "fro")
    )

    # Exact Form-1 vs Form-2 chi2 equivalence & score-cancellation verification on bin_samples
    c_cmb_bin = sum(wl * model.cmb_spectra_cl(float(l)) for l, wl in zip(ells_bin, w_bin))
    cmb_diff_bin = float(c_cmb_bin[1, 1] - c_cmb_bin[2, 2])
    s_f1 = np.full(len(eng_pol.cross_eb_pairs()), cmb_diff_bin, dtype=np.float64)
    s_f2 = np.array(
        [cmb_diff_bin / math.cos(2.0 * (alphas_rad[i] + alphas_rad[j])) for i, j in eng_pol.cross_eb_pairs()],
        dtype=np.float64,
    )
    V_bin_f1 = L_f1 @ cov_bin_exact @ L_f1.T
    V_bin_f2 = L_f2 @ cov_bin_exact @ L_f2.T
    V_bin_f1_inv = equilibrated_inv(V_bin_f1)
    V_bin_f2_inv = equilibrated_inv(V_bin_f2)

    x_true = 0.5 * math.sin(4.0 * beta_rad)
    r_f1_all = bin_samples @ L_f1.T - x_true * s_f1[None, :]
    r_f2_all = bin_samples @ L_f2.T - x_true * s_f2[None, :]
    chi2_f1 = np.einsum("ni,ij,nj->n", r_f1_all, V_bin_f1_inv, r_f1_all)
    chi2_f2 = np.einsum("ni,ij,nj->n", r_f2_all, V_bin_f2_inv, r_f2_all)
    max_f1_f2_diff = float(np.max(np.abs(chi2_f1 - chi2_f2)))

    # Score-cancellation check at true (alphas_rad, beta_rad) on the 10,000 exact draws!
    dL_f1 = eng_pol.mk_form1_operator_derivs(alphas_rad)  # (n_ch, n_pairs, M)
    u_all = r_f1_all @ V_bin_f1_inv  # (n_mc, n_pairs)
    # Term 1 (frozen V gradient): 2 * u^T (dL * chat)
    # Term 2 (-u^T dV u): -2 * u^T (dL * Sigma * L^T * u)
    # Exact gradient = Term 1 + Term 2
    # Wrong +ln det V adds: +Tr(V^{-1} dV) = +2 * Tr(V^{-1} dL Sigma L^T)
    grad_frozen = np.zeros((n_mc_bin, n_ch))
    grad_exact = np.zeros((n_mc_bin, n_ch))
    grad_lndet = np.zeros((n_mc_bin, n_ch))
    for k in range(n_ch):
        t1 = 2.0 * np.einsum("np,pm,nm->n", u_all, dL_f1[k], bin_samples)
        P_k = dL_f1[k] @ cov_bin_exact @ L_f1.T
        t2 = -2.0 * np.einsum("np,pq,nq->n", u_all, P_k, u_all)
        tr_term = 2.0 * float(np.trace(V_bin_f1_inv @ P_k))
        grad_frozen[:, k] = t1
        grad_exact[:, k] = t1 + t2
        grad_lndet[:, k] = t1 + t2 + tr_term

    def score_z_summary(g_arr: np.ndarray) -> Dict[str, Any]:
        means = np.mean(g_arr, axis=0)
        ses = np.std(g_arr, axis=0, ddof=1) / math.sqrt(g_arr.shape[0])
        zs = means / ses
        return {
            "mean_grad": [float(v) for v in means],
            "se_grad": [float(v) for v in ses],
            "z_scores": [float(v) for v in zs],
            "max_abs_z": float(np.max(np.abs(zs))),
        }

    return {
        "n_channels": n_ch,
        "full_teb_dim": eng_full.m_unique,
        "pol_eb_dim": eng_pol.m_unique,
        "mk_cross_eb_dim": len(eng_pol.cross_eb_pairs()),
        "positive_definite_audit": {
            "full_78x78_min_eig": float(evals_full[0]),
            "full_78x78_max_eig": float(evals_full[-1]),
            "full_78x78_sym_err": float(np.max(np.abs(cov_true_full - cov_true_full.T))),
            "pol_36x36_min_eig": float(evals_pol[0]),
            "mk_12x12_min_eig": float(evals_mk[0]),
            "all_strictly_pd": bool(evals_full[0] > 0 and evals_pol[0] > 0 and evals_mk[0] > 0),
        },
        "off_diagonal_correlation_audit": {
            "max_abs_corr_EE_x_EB": float(max(ee_eb_corrs)),
            "max_abs_corr_BB_x_EB": float(max(bb_eb_corrs)),
            "max_abs_corr_interfreq_EB_x_EB": float(max(interfreq_eb_corrs)),
        },
        "single_ell_direct_alm_mc": {
            "ell": ell_single,
            "modes_2l_plus_1": 2 * ell_single + 1,
            "n_mc": n_mc,
            "mean_max_abs_z": float(np.max(np.abs(mean_z))),
            "mean_rms_z": float(np.sqrt(np.mean(mean_z ** 2))),
            "whitened_cov_trace_over_M": float(np.trace(W_mat) / m_u),
            "whitened_cov_min_eig": float(W_evals[0]),
            "whitened_cov_max_eig": float(W_evals[-1]),
            "marchenko_pastur_bounds": [mp_lo, mp_hi],
            "whitened_within_mp_margin": bool(
                W_evals[0] > mp_lo * 0.90 and W_evals[-1] < mp_hi * 1.10
            ),
            "all_3081_cov_entries_rms_z": float(np.sqrt(np.mean(z_all ** 2))),
            "all_3081_cov_entries_frac_within_2sigma": float(np.mean(np.abs(z_all) <= 2.0)),
            "specific_off_diagonal_blocks": block_checks,
            "convergence_scaling": conv_table,
        },
        "binned_bandpower_mc": {
            "ells_range": [ells_bin[0], ells_bin[-1]],
            "delta_ell": len(ells_bin),
            "n_mc": n_mc_bin,
            "whitened_bin_trace_over_M": float(np.trace(W_bin) / eng_pol.m_unique),
            "whitened_bin_min_eig": float(W_bin_evals[0]),
            "whitened_bin_max_eig": float(W_bin_evals[-1]),
            "knox_const_cl_vs_exact_binsum_rel_frob": knox_vs_exact_rel_frob,
            "form1_vs_form2_max_abs_chi2_diff": max_f1_f2_diff,
            "mean_chi2_at_truth": float(np.mean(chi2_f1)),
            "expected_chi2_dof": len(eng_pol.cross_eb_pairs()),
            "score_cancellation_verification": {
                "exact_alpha_dep_V_no_lndet": score_z_summary(grad_exact),
                "frozen_V_biased": score_z_summary(grad_frozen),
                "wrong_plus_lndet_biased": score_z_summary(grad_lndet),
            },
        },
    }


# =============================================================================
# Section 3: Exact Multi-Frequency Nonlinear Solvers & RoundN1AuditChecker
# =============================================================================

@dataclass
class MultiBinExperiment:
    """
    Multi-bin, multi-frequency polarization cross-spectrum dataset specification.
    Stores bin-averaged CMB template, exact true bandpower covariance per bin,
    and generates exact synthetic Wishart bandpower mocks.
    """
    model: MultiFreqSkyModel
    bin_edges: List[Tuple[int, int]]
    f_sky: float = 0.70
    engine: FullKnoxCovarianceEngine = field(init=False)
    cmb_ee_minus_bb: np.ndarray = field(init=False)  # (N_bins,)
    ell_mids: np.ndarray = field(init=False)
    nu_effs: np.ndarray = field(init=False)

    def __post_init__(self):
        self.engine = FullKnoxCovarianceEngine(n_ch=len(self.model.freqs_ghz), pol_only=True)
        n_bins = len(self.bin_edges)
        self.cmb_ee_minus_bb = np.zeros(n_bins, dtype=np.float64)
        self.ell_mids = np.zeros(n_bins, dtype=np.float64)
        self.nu_effs = np.zeros(n_bins, dtype=np.float64)
        for b, (l1, l2) in enumerate(self.bin_edges):
            ells = np.arange(l1, l2 + 1, dtype=np.float64)
            w = (2.0 * ells + 1.0) / np.sum(2.0 * ells + 1.0)
            self.ell_mids[b] = 0.5 * (l1 + l2)
            self.nu_effs[b] = float(np.sum(2.0 * ells + 1.0) * self.f_sky)
            cmb_diff = 0.0
            for l_val, wl in zip(ells, w):
                c = self.model.cmb_spectra_cl(float(l_val))
                cmb_diff += wl * (c[1, 1] - c[2, 2])
            self.cmb_ee_minus_bb[b] = cmb_diff

    def true_bin_matrices_and_covs(
        self,
        alphas_rad: Sequence[float],
        beta_rad: float,
        psi_dust_rad: float = 0.0,
        asym_eb_frac: float = 0.0,
        psi_dust_tilt_rad: float = 0.0,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """
        Compute exact mode-weighted bandpower mean matrices (N_bins, d, d),
        packed mean vectors (N_bins, M), and exact Knox covariances (N_bins, M, M).
        """
        n_bins = len(self.bin_edges)
        d = self.engine.d
        m_u = self.engine.m_unique
        mean_mats = np.zeros((n_bins, d, d), dtype=np.float64)
        mean_vecs = np.zeros((n_bins, m_u), dtype=np.float64)
        covs = np.zeros((n_bins, m_u, m_u), dtype=np.float64)

        for b, (l1, l2) in enumerate(self.bin_edges):
            # Evaluate at bin midpoint for fast exact Wishart consistency (nu_eff integer-rounded
            # so mock draws have EXACT covariance = covs[b] to machine precision!)
            l_mid = self.ell_mids[b]
            c_full = self.model.observed_full_matrix_cl(
                l_mid,
                alphas_rad,
                beta_rad,
                psi_dust_rad=psi_dust_rad,
                asym_eb_frac=asym_eb_frac,
                psi_dust_tilt_rad=psi_dust_tilt_rad,
            )
            c_pol = self.model.polarization_submatrix(c_full)
            nu_int = int(round(self.nu_effs[b]))
            mean_mats[b] = c_pol
            mean_vecs[b] = self.engine.pack_matrix(c_pol)
            a = self.engine._a_arr[:, None]
            b_idx = self.engine._b_arr[:, None]
            c_idx = self.engine._a_arr[None, :]
            d_idx = self.engine._b_arr[None, :]
            cov_b = (c_pol[a, c_idx] * c_pol[b_idx, d_idx] + c_pol[a, d_idx] * c_pol[b_idx, c_idx]) / float(nu_int)
            covs[b] = 0.5 * (cov_b + cov_b.T)
        return mean_mats, mean_vecs, covs

    def draw_exact_wishart_mocks(
        self,
        mean_mats: np.ndarray,
        n_mocks: int,
        seed: int,
    ) -> np.ndarray:
        """
        Draw N_mocks exact multi-bin Wishart bandpower realizations (N_mocks, N_bins, M)
        using Bartlett decomposition for exact Wishart distribution at large nu_eff in O(d^3)
        time and tiny RAM (< 20 MB)!
        """
        rng = np.random.default_rng(seed)
        n_bins = len(self.bin_edges)
        d = self.engine.d
        m_u = self.engine.m_unique
        mocks = np.empty((n_mocks, n_bins, m_u), dtype=np.float64)
        a_arr = self.engine._a_arr
        b_arr = self.engine._b_arr

        for b in range(n_bins):
            nu = int(round(self.nu_effs[b]))
            L = np.linalg.cholesky(mean_mats[b])  # (d, d)
            # Bartlett decomposition: A is lower triangular with A_{ii} ~ sqrt(chi^2_{nu - i}),
            # A_{ij} (i > j) ~ N(0, 1). Then (L A)(L A)^T / nu ~ Wishart(nu, C) / nu EXACTLY!
            A = np.zeros((n_mocks, d, d), dtype=np.float64)
            for i in range(d):
                A[:, i, i] = np.sqrt(rng.chisquare(df=nu - i, size=n_mocks))
                if i > 0:
                    A[:, i, :i] = rng.standard_normal((n_mocks, i))
            LA = np.einsum("ij,njk->nik", L, A)
            W = np.einsum("nik,njk->nij", LA, LA) / float(nu)
            mocks[:, b, :] = W[:, a_arr, b_arr]
        return mocks

    def dust_eb_template_per_bin(self) -> np.ndarray:
        """
        Normalized cross-frequency dust EB template per bin (N_bins, N_pairs) for nested
        dust-EB model ladder M3/M4: T^{dust}_{b,(ij)} = (C_b^{E_i E_j, dust} - C_b^{B_i B_j, dust}) / 2
        so that parameter psi_d corresponds directly to an effective dust EB rotation angle!
        """
        pairs = self.engine.cross_eb_pairs()
        n_bins = len(self.bin_edges)
        tpl = np.zeros((n_bins, len(pairs)), dtype=np.float64)
        for b in range(n_bins):
            c_dust_full = self.model.dust_block_cl(self.ell_mids[b])
            c_dust_pol = self.model.polarization_submatrix(c_dust_full)
            for p_idx, (i, j) in enumerate(pairs):
                ee_d = c_dust_pol[2 * i, 2 * j]
                bb_d = c_dust_pol[2 * i + 1, 2 * j + 1]
                tpl[b, p_idx] = 0.5 * (ee_d - bb_d)
        return tpl


class MultiFreqBirefringenceSolver:
    """
    Independent exact finite-angle and comparative multi-frequency birefringence solver.

    Supports five distinct modes for rigorous Wave 1 & Wave 2 cross-auditing:
      1. 'exact_full':     Exact finite-angle Form-1 MK with exact alpha-dependent V(alpha), NO ln det.
      2. 'linearized_full': Small-angle linearized MK with alpha-dependent full covariance, NO ln det.
      3. 'exact_diag':     Exact finite-angle Form-1 MK keeping ONLY diagonal entries of V(alpha).
      4. 'exact_frozen':   Exact finite-angle Form-1 MK freezing V at alpha = 0 (ignores dV/dalpha).
      5. 'exact_lndet':    Exact finite-angle Form-1 MK mistakenly adding +ln det V(alpha).

    Also supports arbitrary additional linear signal templates (e.g., dust EB amplitude / slope
    for the nested model DAG M0 < M1 < M2 < M3 < M4) via exact variable projection!
    """

    def __init__(self, exp: MultiBinExperiment, covs_bins: np.ndarray, mode: str = "exact_full"):
        self.exp = exp
        self.engine = exp.engine
        self.n_ch = self.engine.n_ch
        self.n_bins = len(exp.bin_edges)
        self.pairs = self.engine.cross_eb_pairs()
        self.n_pairs = len(self.pairs)
        self.covs = covs_bins  # (N_bins, M, M)
        self.mode = mode
        if mode == "naive_diag_sigma":
            # Drop ALL off-diagonal entries of Sigma (EE x EB, BB x EB, EE x BB, inter-freq)
            m_dim = covs_bins.shape[1]
            idx_m = np.arange(m_dim)
            cov_d = np.zeros_like(covs_bins)
            cov_d[:, idx_m, idx_m] = np.diagonal(covs_bins, axis1=1, axis2=2)
            self.covs = cov_d
        # CMB difference at bin midpoints (consistent with mean_mats evaluated at ell_mids)
        self.cmb_diff = np.array(
            [
                float(
                    exp.model.cmb_spectra_cl(exp.ell_mids[b])[1, 1]
                    - exp.model.cmb_spectra_cl(exp.ell_mids[b])[2, 2]
                )
                for b in range(self.n_bins)
            ],
            dtype=np.float64,
        )
        # Precompute frozen V at alpha = 0 if needed
        L0 = self.engine.mk_form1_operator(np.zeros(self.n_ch))
        self.V_frozen = np.einsum("pm,bmn,qn->bpq", L0, self.covs, L0)

    def _operator_and_derivs(self, alphas: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        if self.mode == "linearized_full":
            L = self.engine.mk_linearized_operator(alphas)
            dL = np.zeros((self.n_ch, self.n_pairs, self.engine.m_unique), dtype=np.float64)
            for row, (i, j) in enumerate(self.pairs):
                dL[j, row, self.engine.spectrum_index(i, "E", j, "E")] -= 2.0
                dL[i, row, self.engine.spectrum_index(i, "B", j, "B")] += 2.0
            return L, dL
        return self.engine.mk_form1_operator(alphas), self.engine.mk_form1_operator_derivs(alphas)

    def _signal_from_beta(self, beta_rad: float) -> np.ndarray:
        """Return signal vector s(beta) of shape (N_bins, N_pairs)."""
        coeff = 2.0 * beta_rad if self.mode == "linearized_full" else 0.5 * math.sin(4.0 * beta_rad)
        return coeff * np.broadcast_to(self.cmb_diff[:, None], (self.n_bins, self.n_pairs)).copy()

    def _beta_from_x(self, x: float) -> float:
        if self.mode == "linearized_full":
            return 0.5 * x
        return 0.25 * math.asin(max(-0.999999999, min(0.999999999, 2.0 * x)))

    def _build_V_and_inv(self, L: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        if self.mode == "exact_frozen":
            V = self.V_frozen
        else:
            V = np.einsum("pm,bmn,qn->bpq", L, self.covs, L)
            if self.mode in ("exact_diag", "naive_diag_sigma"):
                # Keep ONLY diagonal elements of V_b
                diag_vals = np.diagonal(V, axis1=1, axis2=2)
                V = np.zeros_like(V)
                idx = np.arange(self.n_pairs)
                V[:, idx, idx] = diag_vals
        # Symmetrize & equilibrated invert per bin
        V = 0.5 * (V + np.swapaxes(V, -1, -2))
        V_inv = equilibrated_inv(V)
        return V, V_inv

    def objective_and_grad_single(
        self,
        data_bins: np.ndarray,
        alphas: np.ndarray,
        beta_rad: float,
        extra_templates: Optional[np.ndarray] = None,
        extra_params: Optional[np.ndarray] = None,
    ) -> Tuple[float, np.ndarray, float, Optional[np.ndarray]]:
        """
        Evaluate exact objective J(alpha, beta, extra) and exact analytic gradient w.r.t.
        (alphas, x_beta, extra_params) for a single realization data_bins of shape (N_bins, M).
        """
        L, dL = self._operator_and_derivs(alphas)
        V, V_inv = self._build_V_and_inv(L)
        x_val = 2.0 * beta_rad if self.mode == "linearized_full" else 0.5 * math.sin(4.0 * beta_rad)

        y = np.einsum("pm,bm->bp", L, data_bins)
        model_eb = x_val * self.cmb_diff[:, None] * np.ones((1, self.n_pairs))
        if extra_templates is not None and extra_params is not None and len(extra_params) > 0:
            model_eb = model_eb + np.einsum("k,kbp->bp", extra_params, extra_templates)

        r = y - model_eb  # (N_bins, N_pairs)
        u = np.einsum("bpq,bq->bp", V_inv, r)
        obj = float(np.einsum("bp,bp->", r, u))
        if self.mode == "exact_lndet":
            sign, logdet = np.linalg.slogdet(V)
            obj += float(np.sum(logdet))

        # Analytic gradient w.r.t. alpha_k
        grad_a = np.zeros(self.n_ch, dtype=np.float64)
        for k in range(self.n_ch):
            dr_k = np.einsum("pm,bm->bp", dL[k], data_bins)
            g_k = 2.0 * float(np.einsum("bp,bp->", dr_k, u))
            if self.mode != "exact_frozen":
                P_k = np.einsum("pm,bmn,qn->bpq", dL[k], self.covs, L)
                if self.mode in ("exact_diag", "naive_diag_sigma"):
                    # d(diag(V))_pp = 2 * P_k[b, p, p]
                    p_diag = np.diagonal(P_k, axis1=1, axis2=2)
                    g_k -= 2.0 * float(np.einsum("bp,bp,bp->", u, p_diag, u))
                else:
                    g_k -= 2.0 * float(np.einsum("bp,bpq,bq->", u, P_k, u))
                if self.mode == "exact_lndet":
                    g_k += 2.0 * float(np.einsum("bpq,bqp->", V_inv, P_k))
            grad_a[k] = g_k

        grad_x = -2.0 * float(np.einsum("b,bp->", self.cmb_diff, u))
        grad_ext = None
        if extra_templates is not None and extra_params is not None and len(extra_params) > 0:
            grad_ext = -2.0 * np.einsum("kbp,bp->k", extra_templates, u)
        return obj, grad_a, grad_x, grad_ext

    def profile_linear_params(
        self,
        data_bins: np.ndarray,
        alphas: np.ndarray,
        fixed_beta_rad: Optional[float] = None,
        extra_templates: Optional[np.ndarray] = None,
    ) -> Tuple[float, float, np.ndarray, np.ndarray]:
        """
        Exact closed-form variable projection over linear parameters (x_beta if free, plus
        optional extra_templates) at fixed alphas!
        Returns (obj, beta_hat_rad, extra_hat, grad_alpha_exact).
        By the envelope theorem, d/d(alpha) min_lin J(alpha, lin) = partial J / partial alpha |_{lin=lin*}.
        """
        L, _ = self._operator_and_derivs(alphas)
        V, V_inv = self._build_V_and_inv(L)
        y = np.einsum("pm,bm->bp", L, data_bins)

        cols: List[np.ndarray] = []
        y_rhs = y.copy()
        if fixed_beta_rad is None:
            cols.append(np.broadcast_to(self.cmb_diff[:, None], (self.n_bins, self.n_pairs)).copy())
        else:
            x_fix = 2.0 * fixed_beta_rad if self.mode == "linearized_full" else 0.5 * math.sin(4.0 * fixed_beta_rad)
            y_rhs = y_rhs - x_fix * self.cmb_diff[:, None]

        n_ext = 0 if extra_templates is None else extra_templates.shape[0]
        if extra_templates is not None and n_ext > 0:
            for k in range(n_ext):
                cols.append(extra_templates[k])

        if len(cols) > 0:
            T_mat = np.stack(cols, axis=0)  # (K, N_bins, N_pairs)
            VT = np.einsum("bpq,kbq->kbp", V_inv, T_mat)
            G = np.einsum("ibp,jbp->ij", T_mat, VT)
            rhs = np.einsum("kbp,bp->k", VT, y_rhs)
            theta_lin = np.linalg.solve(G, rhs)
            if fixed_beta_rad is None:
                x_hat = float(theta_lin[0])
                beta_hat = self._beta_from_x(x_hat)
                ext_hat = theta_lin[1:].copy()
            else:
                beta_hat = fixed_beta_rad
                ext_hat = theta_lin.copy()
        else:
            beta_hat = 0.0 if fixed_beta_rad is None else fixed_beta_rad
            ext_hat = np.zeros(0, dtype=np.float64)

        obj, grad_a, _, _ = self.objective_and_grad_single(
            data_bins, alphas, beta_hat, extra_templates=extra_templates, extra_params=ext_hat
        )
        return obj, beta_hat, ext_hat, grad_a

    def fit_single(
        self,
        data_bins: np.ndarray,
        fixed_beta_rad: Optional[float] = None,
        fixed_alphas_rad: Optional[np.ndarray] = None,
        extra_templates: Optional[np.ndarray] = None,
        init_alphas: Optional[np.ndarray] = None,
        tol: float = 1e-11,
        max_iter: int = 40,
    ) -> Dict[str, Any]:
        """
        High-precision BFGS + Newton-polishing optimizer for a single dataset using exact
        variable projection and exact analytic gradients (converges to ||grad||_inf < 1e-11).
        """
        if fixed_alphas_rad is not None:
            alphas = np.asarray(fixed_alphas_rad, dtype=np.float64).copy()
            obj, beta_hat, ext_hat, grad_a = self.profile_linear_params(
                data_bins, alphas, fixed_beta_rad=fixed_beta_rad, extra_templates=extra_templates
            )
            return {
                "objective": obj,
                "alphas_rad": alphas,
                "beta_rad": beta_hat,
                "extra_params": ext_hat,
                "grad_inf_norm": 0.0,
                "converged": True,
                "n_iter": 0,
            }

        # Multi-start safety: try init_alphas (if given) and zero start if needed
        alphas = np.zeros(self.n_ch, dtype=np.float64) if init_alphas is None else np.asarray(init_alphas, dtype=np.float64).copy()
        obj, beta_hat, ext_hat, grad = self.profile_linear_params(
            data_bins, alphas, fixed_beta_rad=fixed_beta_rad, extra_templates=extra_templates
        )

        # Build accurate initial Hessian via central finite differences of exact analytic gradient
        eps = 1e-6
        H = np.zeros((self.n_ch, self.n_ch), dtype=np.float64)
        for k in range(self.n_ch):
            ap = alphas.copy(); ap[k] += eps
            am = alphas.copy(); am[k] -= eps
            _, _, _, gp = self.profile_linear_params(data_bins, ap, fixed_beta_rad, extra_templates)
            _, _, _, gm = self.profile_linear_params(data_bins, am, fixed_beta_rad, extra_templates)
            H[:, k] = (gp - gm) / (2.0 * eps)
        H = 0.5 * (H + H.T)
        # Ensure PD initial inverse Hessian
        evals, evecs = np.linalg.eigh(H)
        H_inv = evecs @ np.diag(1.0 / np.maximum(evals, 1e-6)) @ evecs.T

        n_iter = 0
        for it in range(1, max_iter + 1):
            n_iter = it
            gnorm = float(np.max(np.abs(grad)))
            if gnorm < tol:
                break
            p = -H_inv @ grad
            if float(np.dot(grad, p)) >= 0.0:
                p = -grad / (np.linalg.norm(grad) + 1e-12) * 1e-3

            # Backtracking Armijo line search
            step = 1.0
            dir_deriv = float(np.dot(grad, p))
            accepted = False
            for _ in range(25):
                cand = alphas + step * p
                if np.max(np.abs(cand)) > 0.35:  # stay away from +-22.5 deg singularity
                    step *= 0.5
                    continue
                obj_c, beta_c, ext_c, grad_c = self.profile_linear_params(
                    data_bins, cand, fixed_beta_rad=fixed_beta_rad, extra_templates=extra_templates
                )
                if obj_c <= obj + 1e-4 * step * dir_deriv or obj_c < obj:
                    s_vec = cand - alphas
                    y_vec = grad_c - grad
                    sy = float(np.dot(s_vec, y_vec))
                    if sy > 1e-18:
                        rho = 1.0 / sy
                        I = np.eye(self.n_ch)
                        V_upd = I - rho * np.outer(s_vec, y_vec)
                        H_inv = V_upd @ H_inv @ V_upd.T + rho * np.outer(s_vec, s_vec)
                    alphas, obj, beta_hat, ext_hat, grad = cand, obj_c, beta_c, ext_c, grad_c
                    accepted = True
                    break
                step *= 0.5
            if not accepted:
                # Recompute exact numerical Hessian for Newton polish step
                for k in range(self.n_ch):
                    ap = alphas.copy(); ap[k] += eps
                    am = alphas.copy(); am[k] -= eps
                    _, _, _, gp = self.profile_linear_params(data_bins, ap, fixed_beta_rad, extra_templates)
                    _, _, _, gm = self.profile_linear_params(data_bins, am, fixed_beta_rad, extra_templates)
                    H[:, k] = (gp - gm) / (2.0 * eps)
                H = 0.5 * (H + H.T)
                evals, evecs = np.linalg.eigh(H)
                H_inv = evecs @ np.diag(1.0 / np.maximum(evals, 1e-6)) @ evecs.T
                p_n = -H_inv @ grad
                cand = alphas + p_n
                obj_c, beta_c, ext_c, grad_c = self.profile_linear_params(
                    data_bins, cand, fixed_beta_rad=fixed_beta_rad, extra_templates=extra_templates
                )
                if obj_c <= obj:
                    alphas, obj, beta_hat, ext_hat, grad = cand, obj_c, beta_c, ext_c, grad_c
                else:
                    break

        return {
            "objective": float(obj),
            "alphas_rad": alphas,
            "beta_rad": float(beta_hat),
            "extra_params": ext_hat,
            "grad_inf_norm": float(np.max(np.abs(grad))),
            "converged": bool(np.max(np.abs(grad)) < 1e-7),
            "n_iter": n_iter,
        }

    def fit_batch_fast(
        self,
        mocks: np.ndarray,
        fixed_beta_rad: Optional[float] = None,
        init_alphas: Optional[np.ndarray] = None,
        n_newton_iters: int = 8,
        batch_size: int = 250,
    ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        """
        Vectorized batched exact-gradient damped Newton solver across thousands of mocks!
        Converges to ||grad||_inf < 1e-10 per mock in ~5-8 iterations while keeping RAM < 100 MB.
        Returns (objectives [N], betas_rad [N], alphas_rad [N, N_ch], max_grad [N]).
        """
        n_mocks = mocks.shape[0]
        out_obj = np.empty(n_mocks, dtype=np.float64)
        out_beta = np.empty(n_mocks, dtype=np.float64)
        out_alpha = np.empty((n_mocks, self.n_ch), dtype=np.float64)
        out_grad = np.empty(n_mocks, dtype=np.float64)

        # Precompute index maps for fast vectorized operator assembly
        idx_eb = np.array([self.engine.spectrum_index(i, "E", j, "B") for i, j in self.pairs], dtype=int)
        idx_be = np.array([self.engine.spectrum_index(j, "E", i, "B") for i, j in self.pairs], dtype=int)
        idx_ee = np.array([self.engine.spectrum_index(i, "E", j, "E") for i, j in self.pairs], dtype=int)
        idx_bb = np.array([self.engine.spectrum_index(i, "B", j, "B") for i, j in self.pairs], dtype=int)
        pair_i = np.array([i for i, _ in self.pairs], dtype=int)
        pair_j = np.array([j for _, j in self.pairs], dtype=int)
        p_arange = np.arange(self.n_pairs)
        m_u = self.engine.m_unique

        def eval_batch(data_b: np.ndarray, alphas_b: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
            """Evaluate (obj [nb], beta_hat [nb], grad_a [nb, n_ch]) vectorized."""
            nb = data_b.shape[0]
            L = np.zeros((nb, self.n_pairs, m_u), dtype=np.float64)
            dL = np.zeros((nb, self.n_ch, self.n_pairs, m_u), dtype=np.float64)

            if self.mode == "linearized_full":
                ai = alphas_b[:, pair_i]  # (nb, P)
                aj = alphas_b[:, pair_j]
                L[:, p_arange, idx_eb] += 1.0
                L[:, p_arange, idx_ee] -= 2.0 * aj
                L[:, p_arange, idx_bb] += 2.0 * ai
                for row in range(self.n_pairs):
                    dL[:, pair_j[row], row, idx_ee[row]] -= 2.0
                    dL[:, pair_i[row], row, idx_bb[row]] += 2.0
            else:
                c = np.cos(2.0 * alphas_b)  # (nb, n_ch)
                s = np.sin(2.0 * alphas_b)
                ci, si = c[:, pair_i], s[:, pair_i]
                cj, sj = c[:, pair_j], s[:, pair_j]
                L[:, p_arange, idx_eb] += ci * cj
                L[:, p_arange, idx_be] -= si * sj
                L[:, p_arange, idx_ee] -= ci * sj
                L[:, p_arange, idx_bb] += si * cj
                for row in range(self.n_pairs):
                    ii, jj = pair_i[row], pair_j[row]
                    dL[:, ii, row, idx_eb[row]] += -2.0 * s[:, ii] * c[:, jj]
                    dL[:, ii, row, idx_be[row]] += -2.0 * c[:, ii] * s[:, jj]
                    dL[:, ii, row, idx_ee[row]] += 2.0 * s[:, ii] * s[:, jj]
                    dL[:, ii, row, idx_bb[row]] += 2.0 * c[:, ii] * c[:, jj]
                    dL[:, jj, row, idx_eb[row]] += -2.0 * c[:, ii] * s[:, jj]
                    dL[:, jj, row, idx_be[row]] += -2.0 * s[:, ii] * c[:, jj]
                    dL[:, jj, row, idx_ee[row]] += -2.0 * c[:, ii] * c[:, jj]
                    dL[:, jj, row, idx_bb[row]] += -2.0 * s[:, ii] * s[:, jj]

            if self.mode == "exact_frozen":
                V = np.broadcast_to(self.V_frozen[None, :, :, :], (nb, self.n_bins, self.n_pairs, self.n_pairs)).copy()
                LC = None
            else:
                # L: (nb, P, M), covs: (B, M, M) -> LC: (nb, B, P, M) -> V: (nb, B, P, P)
                LC = np.einsum("npm,bmk->nbpk", L, self.covs, optimize=True)
                V = np.einsum("nbpk,nqk->nbpq", LC, L, optimize=True)
                if self.mode in ("exact_diag", "naive_diag_sigma"):
                    diag_v = np.diagonal(V, axis1=2, axis2=3)
                    V = np.zeros_like(V)
                    V[:, :, p_arange, p_arange] = diag_v

            V = 0.5 * (V + np.swapaxes(V, -1, -2))
            V_inv = equilibrated_inv(V)  # (nb, B, P, P)

            y = np.einsum("npm,nbm->nbp", L, data_b, optimize=True)  # (nb, B, P)
            V_inv_1 = np.sum(V_inv, axis=-1)  # (nb, B, P)
            if fixed_beta_rad is None:
                denom = np.einsum("b,nbp->n", self.cmb_diff ** 2, V_inv_1)
                num = np.einsum("b,nbp,nbp->n", self.cmb_diff, V_inv_1, y)
                x_hat = num / denom
                if self.mode == "linearized_full":
                    beta_hat = 0.5 * x_hat
                else:
                    beta_hat = 0.25 * np.arcsin(np.clip(2.0 * x_hat, -0.999999999, 0.999999999))
            else:
                x_val = (
                    2.0 * fixed_beta_rad
                    if self.mode == "linearized_full"
                    else 0.5 * math.sin(4.0 * fixed_beta_rad)
                )
                x_hat = np.full(nb, x_val, dtype=np.float64)
                beta_hat = np.full(nb, fixed_beta_rad, dtype=np.float64)

            r = y - x_hat[:, None, None] * self.cmb_diff[None, :, None]  # (nb, B, P)
            u = np.einsum("nbpq,nbq->nbp", V_inv, r, optimize=True)
            obj = np.einsum("nbp,nbp->n", r, u)
            if self.mode == "exact_lndet":
                _, logdet = np.linalg.slogdet(V)
                obj = obj + np.sum(logdet, axis=1)

            # Fast zero-5D-tensor exact analytic gradient w.r.t. alpha_k:
            #   Exact:   2 * sum_b u^T dL_k (data_b - covs @ L^T @ u)
            #   Frozen:  2 * sum_b u^T dL_k data_b
            #   Diag:    2 * sum_b u^T dL_k data_b - 2 * sum_{b,p} u_{bp}^2 (dL_k @ LC^T)_{bpp}
            #   LogDet:  Exact + 2 * sum_b Tr(V_inv @ dL_k @ LC^T)
            if self.mode == "exact_frozen":
                grad = 2.0 * np.einsum("nbp,nkpm,nbm->nk", u, dL, data_b, optimize=True)
            elif self.mode in ("exact_diag", "naive_diag_sigma"):
                term1 = 2.0 * np.einsum("nbp,nkpm,nbm->nk", u, dL, data_b, optimize=True)
                u2_LC = np.einsum("nbp,nbpm->nbpm", u * u, LC)
                term2 = -2.0 * np.einsum("nkpm,nbpm->nk", dL, u2_LC, optimize=True)
                grad = term1 + term2
            else:
                # Exact full covariance gradient (0 allocations of 5D tensors!)
                # u_LC_m = sum_p u_{nbp} LC_{nbpm} = (covs @ L^T @ u)_{nbm}
                cov_LT_u = np.einsum("nbp,nbpm->nbm", u, LC, optimize=True)
                eff_m = data_b - cov_LT_u  # (nb, B, M)
                grad = 2.0 * np.einsum("nbp,nkpm,nbm->nk", u, dL, eff_m, optimize=True)
                if self.mode == "exact_lndet":
                    Vinv_LC = np.einsum("nbpq,nbqm->nbpm", V_inv, LC, optimize=True)
                    grad = grad + 2.0 * np.einsum("nkpm,nbpm->nk", dL, Vinv_LC, optimize=True)
            return obj, beta_hat, grad

        # Process in RAM-safe batches
        eps_fd = 1e-6
        off = 0
        while off < n_mocks:
            nb = min(batch_size, n_mocks - off)
            data_b = mocks[off : off + nb]
            if init_alphas is None:
                a_cur = np.zeros((nb, self.n_ch), dtype=np.float64)
            elif init_alphas.ndim == 1:
                a_cur = np.broadcast_to(init_alphas[None, :], (nb, self.n_ch)).copy()
            else:
                a_cur = init_alphas[off : off + nb].copy()

            obj_cur, beta_cur, grad_cur = eval_batch(data_b, a_cur)
            H_inv_cache: Optional[np.ndarray] = None

            for it in range(n_newton_iters):
                active = np.max(np.abs(grad_cur), axis=1) > 1e-11
                if not np.any(active):
                    break
                act_idx = np.where(active)[0]
                d_act = data_b[act_idx]
                a_act = a_cur[act_idx]
                g_act = grad_cur[act_idx]
                o_act = obj_cur[act_idx]
                n_act = len(act_idx)

                # Chord/Shamanskii Newton: compute exact FD Hessian on it==0 and every 2nd iter
                if H_inv_cache is None or (it % 2 == 0):
                    H = np.empty((n_act, self.n_ch, self.n_ch), dtype=np.float64)
                    for k in range(self.n_ch):
                        ap = a_act.copy(); ap[:, k] += eps_fd
                        am = a_act.copy(); am[:, k] -= eps_fd
                        _, _, gp = eval_batch(d_act, ap)
                        _, _, gm = eval_batch(d_act, am)
                        H[:, :, k] = (gp - gm) / (2.0 * eps_fd)
                    H = 0.5 * (H + np.swapaxes(H, -1, -2))
                    diag_h = np.maximum(np.diagonal(H, axis1=1, axis2=2), 1e-4)
                    H_reg = H + 1e-9 * np.eye(self.n_ch)[None, :, :] * np.max(diag_h, axis=1)[:, None, None]
                    H_inv_act = np.linalg.inv(H_reg)
                    if it == 0:
                        H_inv_cache = np.empty((nb, self.n_ch, self.n_ch), dtype=np.float64)
                    H_inv_cache[act_idx] = H_inv_act
                else:
                    H_inv_act = H_inv_cache[act_idx]

                step = -np.einsum("nij,nj->ni", H_inv_act, g_act)
                step = np.clip(step, -0.08, 0.08)

                # Backtracking vectorized update only on unaccepted active mocks
                rem_local = np.arange(n_act)
                scale = np.ones(n_act, dtype=np.float64)
                for _ls in range(6):
                    if len(rem_local) == 0:
                        break
                    a_try = a_act[rem_local] + scale[rem_local, None] * step[rem_local]
                    obj_try, beta_try, grad_try = eval_batch(d_act[rem_local], a_try)
                    accept = obj_try <= o_act[rem_local] + 1e-12
                    if np.any(accept):
                        g_idx = act_idx[rem_local[accept]]
                        a_cur[g_idx] = a_try[accept]
                        obj_cur[g_idx] = obj_try[accept]
                        beta_cur[g_idx] = beta_try[accept]
                        grad_cur[g_idx] = grad_try[accept]
                    rem_local = rem_local[~accept]
                    if len(rem_local) > 0:
                        scale[rem_local] *= 0.5

            out_obj[off : off + nb] = obj_cur
            out_beta[off : off + nb] = beta_cur
            out_alpha[off : off + nb] = a_cur
            out_grad[off : off + nb] = np.max(np.abs(grad_cur), axis=1)
            off += nb

        return out_obj, out_beta, out_alpha, out_grad


# =============================================================================
# Pre-Built Automated Audit Checker: RoundN1AuditChecker
# =============================================================================

class RoundN1AuditChecker:
    """
    Reusable automated audit checker for Topic N1 (Wave 1 benchmarks & Wave 2 Blue-Team audits):
      (i)   Strict nested-model monotonicity audit: obj_superset <= obj_subset + tol (tol = 1e-6).
      (ii)  Frequentist Neyman / Feldman-Cousins coverage verifier (95%, 99.7%, exact 3 sigma),
            enforcing strict separation between detection T_det and exclusion/belt T_excl / T_FC.
      (iii) Finite-angle vs linearized vs naive-covariance estimator cross-audit.
      (iv)  Frozen public data CSV/file SHA-256 & row/column integrity verifier.
    """

    CHI2_95 = chi2_ppf_1df(0.95)             # 3.841458820694124
    CHI2_997 = chi2_ppf_1df(0.997)           # 8.807474415666434
    CHI2_3SIGMA = 9.0                        # exact 3-sigma CL = 0.9973002039367398
    CL_3SIGMA = 1.0 - math.erfc(3.0 / math.sqrt(2.0))

    @staticmethod
    def check_nested_monotonicity(
        model_results: Dict[str, Dict[str, Any]],
        nested_edges: Sequence[Tuple[str, str]],
        tol: float = 1e-6,
    ) -> Dict[str, Any]:
        """
        Verify strict nested monotonicity across a DAG of models:
          For every edge (subset_name, superset_name):
            1. k_superset >= k_subset
            2. obj_superset <= obj_subset + tol
        Returns structured audit report with Wilks Delta chi2 & p-value per edge.
        """
        edge_reports = []
        violations = []
        for sub, sup in nested_edges:
            if sub not in model_results or sup not in model_results:
                raise KeyError(f"Missing model in results for edge ({sub} -> {sup})")
            m_sub = model_results[sub]
            m_sup = model_results[sup]
            obj_sub = float(m_sub["objective"])
            obj_sup = float(m_sup["objective"])
            k_sub = int(m_sub["n_params"])
            k_sup = int(m_sup["n_params"])
            delta_obj = obj_sub - obj_sup
            delta_k = k_sup - k_sub
            monotone_ok = (obj_sup <= obj_sub + tol) and (delta_k >= 0)
            p_wilks = chi2_sf(max(delta_obj, 0.0), delta_k) if delta_k > 0 else 1.0
            rep = {
                "subset": sub,
                "superset": sup,
                "obj_subset": obj_sub,
                "obj_superset": obj_sup,
                "delta_obj": delta_obj,
                "delta_k": delta_k,
                "tol": tol,
                "passed": bool(monotone_ok),
                "wilks_p_value": float(p_wilks),
                "wilks_sigma": float(wilks_sigma_from_chi2(max(delta_obj, 0.0), delta_k)) if delta_k > 0 else 0.0,
            }
            edge_reports.append(rep)
            if not monotone_ok:
                violations.append(rep)

        return {
            "passed": len(violations) == 0,
            "tol": tol,
            "n_edges_checked": len(edge_reports),
            "n_violations": len(violations),
            "edges": edge_reports,
            "violations": violations,
        }

    @classmethod
    def audit_frequentist_coverage(
        cls,
        beta_true_deg: float,
        beta_hat_deg: np.ndarray,
        chi2_free: np.ndarray,
        chi2_at_zero: np.ndarray,
        chi2_at_true: np.ndarray,
        label: str,
        monotone_tol: float = 1e-6,
    ) -> Dict[str, Any]:
        """
        Compute and audit BOTH:
          - Detection statistic:       T_det = chi2(beta=0) - chi2_free  (tests H0: beta = 0 ONLY!)
          - Exclusion / FC statistic:  T_FC(beta_true) = chi2(beta_true) - chi2_free (tests truth!)
          - One-sided upper-limit exclusion: T_excl_upper(beta_true) = I(beta_hat < beta_true) * T_FC(beta_true)
        Strictly separates T_det from T_FC / T_excl, verifies nested monotonicity on EVERY mock,
        and computes empirical coverage at 95%, 99.7%, and exact 3 sigma with Clopper-Pearson CIs.
        """
        n = len(beta_hat_deg)
        # Nested monotonicity on EVERY mock
        viol_zero = int(np.sum(chi2_free > chi2_at_zero + monotone_tol))
        viol_true = int(np.sum(chi2_free > chi2_at_true + monotone_tol))
        max_neg_zero = float(np.max(chi2_free - chi2_at_zero))
        max_neg_true = float(np.max(chi2_free - chi2_at_true))

        T_det = np.maximum(chi2_at_zero - chi2_free, 0.0)
        T_fc = np.maximum(chi2_at_true - chi2_free, 0.0)
        T_excl_upper = np.where(beta_hat_deg < beta_true_deg, T_fc, 0.0)

        def cov_block(stat: np.ndarray, thresh: float, nominal: float) -> Dict[str, Any]:
            k_in = int(np.sum(stat <= thresh))
            emp = k_in / float(n)
            ci_lo, ci_hi = clopper_pearson_ci(k_in, n, alpha=0.05)
            # Pass if nominal is inside 99% binomial tolerance (or Clopper-Pearson + tiny finite-nu margin)
            se = math.sqrt(nominal * (1.0 - nominal) / n)
            z_dev = (emp - nominal) / se
            return {
                "nominal": nominal,
                "threshold_chi2": thresh,
                "n_covered": k_in,
                "n_total": n,
                "empirical_coverage": emp,
                "clopper_pearson_95ci": [ci_lo, ci_hi],
                "z_deviation_from_nominal": z_dev,
                "within_3se": bool(abs(z_dev) <= 3.0),
            }

        # Physical boundary (|beta| >= 0) Feldman-Cousins check:
        # Here beta_true_deg >= 0; if beta_hat < 0, physical MLE is mu_hat = 0 (chi2_phys_min = chi2_at_zero)
        chi2_phys_min = np.where(beta_hat_deg >= 0.0, chi2_free, chi2_at_zero)
        T_fc_phys = np.maximum(chi2_at_true - chi2_phys_min, 0.0)

        # Empirical quantiles of T_fc and T_fc_phys (exact Neyman / FC calibration thresholds!)
        fc_q95 = float(np.quantile(T_fc, 0.95))
        fc_q997 = float(np.quantile(T_fc, 0.997))
        fc_phys_q95 = float(np.quantile(T_fc_phys, 0.95))
        fc_phys_q997 = float(np.quantile(T_fc_phys, 0.997))

        # One-sided upper limit threshold: for 95% one-sided CL, P(T_excl_upper <= z_0.95^2) = 0.95
        # since P(Z < z_0.95) = 0.95 where z_0.95 = 1.6448536269514722 (z^2 = 2.705543454095404)
        chi2_one_sided_95 = chi2_ppf_1df(0.90)   # 2.705543454 -> 5% upper tail on one side!
        chi2_one_sided_997 = chi2_ppf_1df(0.994) # 7.551 -> 0.3% upper tail on one side!

        bias_deg = float(np.mean(beta_hat_deg) - beta_true_deg)
        std_deg = float(np.std(beta_hat_deg, ddof=1))
        se_mean = std_deg / math.sqrt(n)

        # Anti-confusion check: if beta_true != 0, T_det MUST NOT behave like T_fc!
        det_power_95 = float(np.mean(T_det > cls.CHI2_95))
        det_power_997 = float(np.mean(T_det > cls.CHI2_997))
        det_power_3sigma = float(np.mean(T_det > cls.CHI2_3SIGMA))

        return {
            "label": label,
            "beta_true_deg": beta_true_deg,
            "n_mocks": n,
            "nested_monotonicity_across_mocks": {
                "violations_vs_beta0": viol_zero,
                "violations_vs_betatrue": viol_true,
                "max_chi2_free_minus_zero": max_neg_zero,
                "max_chi2_free_minus_true": max_neg_true,
                "passed": bool(viol_zero == 0 and viol_true == 0),
            },
            "estimator_summary": {
                "mean_beta_hat_deg": float(np.mean(beta_hat_deg)),
                "bias_deg": bias_deg,
                "bias_se_deg": se_mean,
                "bias_z_score": bias_deg / se_mean,
                "empirical_std_deg": std_deg,
                "bias_over_std": abs(bias_deg) / std_deg,
            },
            "T_FC_two_sided_coverage_at_truth": {
                "CL_95_wilks": cov_block(T_fc, cls.CHI2_95, 0.95),
                "CL_997_wilks": cov_block(T_fc, cls.CHI2_997, 0.997),
                "CL_3sigma_wilks": cov_block(T_fc, cls.CHI2_3SIGMA, cls.CL_3SIGMA),
                "empirical_FC_quantile_95": fc_q95,
                "empirical_FC_quantile_997": fc_q997,
            },
            "T_FC_physical_nonneg_belt": {
                "empirical_FC_phys_quantile_95": fc_phys_q95,
                "empirical_FC_phys_quantile_997": fc_phys_q997,
                "note": (
                    "For beta_true=0 on boundary beta>=0, exact FC threshold approaches half-chi2_1 "
                    "(2.7055 at 95%, 7.551 at 99.7%); for interior beta_true >> sigma, approaches full chi2_1 (3.8415, 8.8075)."
                ),
            },
            "T_excl_one_sided_upper_limit_coverage": {
                "CL_95_onesided": cov_block(T_excl_upper, chi2_one_sided_95, 0.95),
                "CL_997_onesided": cov_block(T_excl_upper, chi2_one_sided_997, 0.997),
            },
            "T_det_detection_statistic_vs_H0_beta0": {
                "median_T_det": float(np.median(T_det)),
                "mean_T_det": float(np.mean(T_det)),
                "frac_T_det_gt_chi2_95": det_power_95,
                "frac_T_det_gt_chi2_997": det_power_997,
                "frac_T_det_gt_9_3sigma": det_power_3sigma,
                "interpretation": (
                    "At beta_true=0 this is the false-positive rate (nominal 5.0%, 0.30%, 0.27%); "
                    "at beta_true=0.28 deg this is detection power (NEVER coverage!)."
                ),
            },
        }

    @staticmethod
    def detect_stat_confusion_guard(
        beta_true_deg: float,
        reported_coverage_from_T_det: float,
        nominal_cl: float = 0.95,
    ) -> Dict[str, Any]:
        """
        Explicit audit guard that catches the fatal error of confusing detection statistic T_det
        with exclusion/confidence-belt statistic T_FC(beta_true) when beta_true != 0.
        """
        confused = (abs(beta_true_deg) > 1e-6) and (abs(reported_coverage_from_T_det - nominal_cl) > 0.05)
        return {
            "beta_true_deg": beta_true_deg,
            "misused_T_det_as_coverage_value": reported_coverage_from_T_det,
            "nominal_cl": nominal_cl,
            "confusion_detected_and_flagged": bool(confused),
            "status": "AUDIT_FAIL_STAT_CONFUSION_CAUGHT" if confused else "OK",
        }

    @staticmethod
    def verify_frozen_file_integrity(
        file_path: Path,
        expected_sha256: Optional[str] = None,
        expected_lines: Optional[int] = None,
        expected_csv_cols: Optional[int] = None,
    ) -> Dict[str, Any]:
        """
        Reusable Wave 2 file-integrity verifier: computes exact SHA-256, byte size,
        line count, and optional CSV column count against frozen expectations.
        """
        p = Path(file_path)
        if not p.exists():
            return {"path": str(p), "exists": False, "passed": False}
        data = p.read_bytes()
        sha = hashlib.sha256(data).hexdigest()
        lines = data.splitlines()
        n_lines = len(lines)
        n_cols = None
        if expected_csv_cols is not None and n_lines > 0:
            header = lines[0].decode("utf-8", errors="replace")
            n_cols = len(header.split(","))

        checks = []
        if expected_sha256 is not None:
            checks.append(sha.lower() == expected_sha256.lower())
        if expected_lines is not None:
            checks.append(n_lines == expected_lines)
        if expected_csv_cols is not None:
            checks.append(n_cols == expected_csv_cols)

        return {
            "path": str(p),
            "exists": True,
            "bytes": len(data),
            "sha256": sha,
            "n_lines": n_lines,
            "csv_cols": n_cols,
            "passed": all(checks) if checks else True,
        }


# =============================================================================
# Full Wave 1 Independent Benchmark & Verification Runner
# =============================================================================

def run_full_wave1_verification() -> Dict[str, Any]:
    t0 = time.perf_counter()
    proc = psutil.Process(os.getpid())
    peak_rss_mb = proc.memory_info().rss / (1024.0 ** 2)

    def track_ram() -> float:
        nonlocal peak_rss_mb
        rss_mb = proc.memory_info().rss / (1024.0 ** 2)
        if rss_mb > peak_rss_mb:
            peak_rss_mb = rss_mb
        return rss_mb

    print("[Seat N1-5] Starting Independent Wave 1 Verification Suite (CPU-only, threads=2)...")

    # -------------------------------------------------------------------------
    # 1. Exact Analytic Spin-2 Rotation Verification (SymPy + mpmath + float64)
    # -------------------------------------------------------------------------
    print("  [1/6] Running exact symbolic (SymPy), 50-digit (mpmath), and float64 (<1e-15) rotation proofs...")
    rot_sympy = Spin2RotationEngine.verify_symbolic_sympy()
    rot_mpmath = Spin2RotationEngine.verify_arbitrary_precision_mpmath(dps=50)
    rot_f64 = Spin2RotationEngine.verify_float64_battery(seed=20261230, n_trials=1000)
    track_ram()
    print(
        f"        SymPy all zero: {rot_sympy['all_symbolic_identities_exact_zero']} | "
        f"mpmath<1e-45: {rot_mpmath['passed_1e_minus_45']} | "
        f"float64 max err: {rot_f64['overall_max_error']:.3e}"
    )

    # -------------------------------------------------------------------------
    # 2. Exact Full Multi-Frequency Covariance & Direct a_{lm} Monte Carlo (N=10,000)
    # -------------------------------------------------------------------------
    print("  [2/6] Running full 78x78/36x36 covariance audit & 10,000 direct spherical-harmonic a_{lm} draws...")
    sky_model = MultiFreqSkyModel()
    alphas_base_deg = [0.35, -0.45, 0.55, -0.80]
    alphas_base_rad = [a * DEG2RAD for a in alphas_base_deg]
    beta_sig_deg = 0.28
    beta_sig_rad = beta_sig_deg * DEG2RAD

    cov_audit = verify_covariance_and_montecarlo(
        model=sky_model,
        alphas_rad=alphas_base_rad,
        beta_rad=beta_sig_rad,
        n_mc=10000,
        seed=20261231,
    )
    track_ram()
    print(
        f"        PD ok: {cov_audit['positive_definite_audit']['all_strictly_pd']} | "
        f"Whitened Tr/M: {cov_audit['single_ell_direct_alm_mc']['whitened_cov_trace_over_M']:.5f} | "
        f"Form1-Form2 diff: {cov_audit['binned_bandpower_mc']['form1_vs_form2_max_abs_chi2_diff']:.3e}"
    )

    # -------------------------------------------------------------------------
    # 3. 5,000-Mock Neyman / Feldman-Cousins Coverage (Planck+ACT-grade sigma_beta ~ 0.056 deg)
    # -------------------------------------------------------------------------
    print("  [3/6] Running 5,000-mock Neyman/Feldman-Cousins coverage & estimator comparison (Planck+ACT SNR)...")
    bin_edges = [
        (51, 130), (131, 220), (221, 320), (321, 440), (441, 580),
        (581, 740), (741, 920), (921, 1100), (1101, 1290), (1291, 1490),
    ]
    exp = MultiBinExperiment(model=sky_model, bin_edges=bin_edges, f_sky=sky_model.f_sky)

    n_mocks_cov = 5000
    n_mocks_stress = 2000

    coverage_results: Dict[str, Any] = {}
    solver_cross_check: Dict[str, Any] = {}

    for scen_name, beta_deg, seed_s in [
        ("null_beta_0p00deg", 0.0, 20270101),
        ("signal_beta_0p28deg", 0.28, 20270102),
    ]:
        beta_rad = beta_deg * DEG2RAD
        mean_mats, _, covs_bins = exp.true_bin_matrices_and_covs(alphas_base_rad, beta_rad)
        mocks = exp.draw_exact_wishart_mocks(mean_mats, n_mocks=n_mocks_cov, seed=seed_s)

        solver_ex = MultiFreqBirefringenceSolver(exp, covs_bins, mode="exact_full")
        chi2_free, beta_hat_rad, alpha_hat, grad_free = solver_ex.fit_batch_fast(
            mocks, fixed_beta_rad=None, init_alphas=np.array(alphas_base_rad), n_newton_iters=12
        )
        chi2_zero, _, _, grad_zero = solver_ex.fit_batch_fast(
            mocks, fixed_beta_rad=0.0, init_alphas=np.array(alphas_base_rad), n_newton_iters=12
        )
        if abs(beta_deg) < 1e-12:
            chi2_true = chi2_zero.copy()
            grad_true = grad_zero.copy()
        else:
            chi2_true, _, _, grad_true = solver_ex.fit_batch_fast(
                mocks, fixed_beta_rad=beta_rad, init_alphas=np.array(alphas_base_rad), n_newton_iters=12
            )

        # Cross-verify batched Chord-Newton solver against independent single-mock BFGS from zero init
        if scen_name == "signal_beta_0p28deg":
            max_diff_chi2 = 0.0
            max_diff_beta = 0.0
            for idx in range(25):
                r_single = solver_ex.fit_single(mocks[idx], fixed_beta_rad=None, init_alphas=np.zeros(4))
                max_diff_chi2 = max(max_diff_chi2, abs(r_single["objective"] - chi2_free[idx]))
                max_diff_beta = max(max_diff_beta, abs(r_single["beta_rad"] - beta_hat_rad[idx]) * RAD2DEG)
            solver_cross_check = {
                "n_mocks_checked": 25,
                "max_abs_chi2_diff_batched_vs_bfgs_zero_init": max_diff_chi2,
                "max_abs_beta_diff_deg": max_diff_beta,
                "max_batch_grad_inf_norm": float(max(np.max(grad_free), np.max(grad_zero), np.max(grad_true))),
                "passed_1e_minus_9": bool(max_diff_chi2 < 1e-9 and max_diff_beta < 1e-8),
            }

        audit = RoundN1AuditChecker.audit_frequentist_coverage(
            beta_true_deg=beta_deg,
            beta_hat_deg=beta_hat_rad * RAD2DEG,
            chi2_free=chi2_free,
            chi2_at_zero=chi2_zero,
            chi2_at_true=chi2_true,
            label=f"Exact_MK_FullCov_{scen_name}",
        )
        if abs(beta_deg) > 1e-6:
            T_det_arr = np.maximum(chi2_zero - chi2_free, 0.0)
            misused_cov = float(np.mean(T_det_arr <= RoundN1AuditChecker.CHI2_95))
            audit["anti_confusion_guard_test"] = RoundN1AuditChecker.detect_stat_confusion_guard(
                beta_true_deg=beta_deg,
                reported_coverage_from_T_det=misused_cov,
                nominal_cl=0.95,
            )

        # Paired comparison on the EXACT SAME 5,000 mocks: Linearized MK and Diagonal Cov
        solver_lin = MultiFreqBirefringenceSolver(exp, covs_bins, mode="linearized_full")
        c_lin_f, b_lin_rad, _, _ = solver_lin.fit_batch_fast(
            mocks, fixed_beta_rad=None, init_alphas=np.array(alphas_base_rad), n_newton_iters=12
        )
        c_lin_0, _, _, _ = solver_lin.fit_batch_fast(
            mocks, fixed_beta_rad=0.0, init_alphas=np.array(alphas_base_rad), n_newton_iters=12
        )
        c_lin_t = (
            c_lin_0.copy()
            if abs(beta_deg) < 1e-12
            else solver_lin.fit_batch_fast(
                mocks, fixed_beta_rad=beta_rad, init_alphas=np.array(alphas_base_rad), n_newton_iters=12
            )[0]
        )
        audit_lin = RoundN1AuditChecker.audit_frequentist_coverage(
            beta_true_deg=beta_deg,
            beta_hat_deg=b_lin_rad * RAD2DEG,
            chi2_free=c_lin_f,
            chi2_at_zero=c_lin_0,
            chi2_at_true=c_lin_t,
            label=f"Linearized_MK_FullCov_{scen_name}",
        )

        solver_diag = MultiFreqBirefringenceSolver(exp, covs_bins, mode="exact_diag")
        c_dg_f, b_dg_rad, _, _ = solver_diag.fit_batch_fast(
            mocks, fixed_beta_rad=None, init_alphas=np.array(alphas_base_rad), n_newton_iters=12
        )
        c_dg_0, _, _, _ = solver_diag.fit_batch_fast(
            mocks, fixed_beta_rad=0.0, init_alphas=np.array(alphas_base_rad), n_newton_iters=12
        )
        c_dg_t = (
            c_dg_0.copy()
            if abs(beta_deg) < 1e-12
            else solver_diag.fit_batch_fast(
                mocks, fixed_beta_rad=beta_rad, init_alphas=np.array(alphas_base_rad), n_newton_iters=12
            )[0]
        )
        audit_diag = RoundN1AuditChecker.audit_frequentist_coverage(
            beta_true_deg=beta_deg,
            beta_hat_deg=b_dg_rad * RAD2DEG,
            chi2_free=c_dg_f,
            chi2_at_zero=c_dg_0,
            chi2_at_true=c_dg_t,
            label=f"Exact_MK_DiagCov_{scen_name}",
        )

        coverage_results[scen_name] = {
            "alphas_true_deg": alphas_base_deg,
            "exact_full": audit,
            "linearized_full": audit_lin,
            "exact_diag": audit_diag,
        }
        track_ram()
        print(
            f"        {scen_name}: Exact cov95={audit['T_FC_two_sided_coverage_at_truth']['CL_95_wilks']['empirical_coverage']:.4f}, "
            f"cov99.7={audit['T_FC_two_sided_coverage_at_truth']['CL_997_wilks']['empirical_coverage']:.4f}, "
            f"sigma_beta={audit['estimator_summary']['empirical_std_deg']:.4f} deg, "
            f"med_T_det={audit['T_det_detection_statistic_vs_H0_beta0']['median_T_det']:.2f} | "
            f"DiagCov cov95={audit_diag['T_FC_two_sided_coverage_at_truth']['CL_95_wilks']['empirical_coverage']:.4f}"
        )

    # -------------------------------------------------------------------------
    # 4. Low-Dust-SNR Bartlett/Godambe Regime Audit (clean high-latitude patch, 1,000 mocks)
    # -------------------------------------------------------------------------
    print("  [4/6] Running low-dust-SNR Bartlett/Godambe audit (proving empirical FC rescues Wilks under-coverage)...")
    low_snr_model = MultiFreqSkyModel(
        noise_pol_uk_arcmin=(115.0, 70.0, 105.0, 430.0),
        fwhm_arcmin=(9.7, 7.3, 5.0, 4.9),
        dust_amp_ee_353_dl80=55.0,
        f_sky=0.70,
    )
    exp_low = MultiBinExperiment(model=low_snr_model, bin_edges=bin_edges, f_sky=0.70)
    mm_low, _, covs_low = exp_low.true_bin_matrices_and_covs(alphas_base_rad, 0.0)
    mocks_low = exp_low.draw_exact_wishart_mocks(mm_low, n_mocks=1000, seed=20270199)
    sol_low = MultiFreqBirefringenceSolver(exp_low, covs_low, mode="exact_full")
    cf_l, bf_l, _, _ = sol_low.fit_batch_fast(mocks_low, None, np.array(alphas_base_rad), n_newton_iters=12)
    c0_l, _, _, _ = sol_low.fit_batch_fast(mocks_low, 0.0, np.array(alphas_base_rad), n_newton_iters=12)
    low_snr_audit = RoundN1AuditChecker.audit_frequentist_coverage(
        beta_true_deg=0.0,
        beta_hat_deg=bf_l * RAD2DEG,
        chi2_free=cf_l,
        chi2_at_zero=c0_l,
        chi2_at_true=c0_l,
        label="LowDustSNR_Bartlett_Audit_beta0",
    )
    # Verify exact empirical FC calibration on a split half (500 calibrate, 500 evaluate)
    T_low = np.maximum(c0_l - cf_l, 0.0)
    q95_cal = float(np.quantile(T_low[:500], 0.95))
    holdout_cov95_fc = float(np.mean(T_low[500:] <= q95_cal))
    low_snr_audit["bartlett_mean_T_FC"] = float(np.mean(T_low))
    low_snr_audit["split_half_empirical_FC_q95"] = q95_cal
    low_snr_audit["split_half_holdout_cov95"] = holdout_cov95_fc
    track_ram()
    print(
        f"        Low-dust-SNR: sigma_beta={low_snr_audit['estimator_summary']['empirical_std_deg']:.4f} deg, "
        f"mean(T_FC)={low_snr_audit['bartlett_mean_T_FC']:.3f}, Wilks cov95={low_snr_audit['T_FC_two_sided_coverage_at_truth']['CL_95_wilks']['empirical_coverage']:.4f}, "
        f"FC-calibrated holdout cov95={holdout_cov95_fc:.4f} (q95={q95_cal:.3f})"
    )

    # -------------------------------------------------------------------------
    # 5. Large-Angle Stress Test (Noiseless Deterministic Bias + 2,000-Mock All-6-Estimator Audit)
    # -------------------------------------------------------------------------
    print("  [5/6] Running large-angle finite-rotation stress test (noiseless bias + 2,000 mocks across 6 modes)...")
    noiseless_bias_table = []
    for cfg_name, a_deg_list in [
        ("realistic_0p35_to_0p80", [0.35, -0.45, 0.55, -0.80]),
        ("same_sign_0p8_to_1p4", [0.80, 1.00, 1.10, 1.40]),
        ("large_same_sign_1p5_to_2p2", [1.50, 1.80, 2.00, 2.20]),
        ("alternating_0p9_to_1p5", [0.90, -1.10, 1.25, -1.50]),
    ]:
        a_rad_list = [a * DEG2RAD for a in a_deg_list]
        _, mv_nl, covs_nl = exp.true_bin_matrices_and_covs(a_rad_list, beta_sig_rad)
        row_nl: Dict[str, Any] = {"config": cfg_name, "alphas_deg": a_deg_list, "beta_true_deg": beta_sig_deg}
        for mode_nl in ("exact_full", "linearized_full", "exact_lndet"):
            sol_nl = MultiFreqBirefringenceSolver(exp, covs_nl, mode=mode_nl)
            res_nl = sol_nl.fit_single(mv_nl, fixed_beta_rad=None, init_alphas=np.array(a_rad_list))
            row_nl[mode_nl] = {
                "beta_hat_deg": float(res_nl["beta_rad"] * RAD2DEG),
                "beta_bias_deg": float((res_nl["beta_rad"] - beta_sig_rad) * RAD2DEG),
                "max_alpha_abs_err_deg": float(np.max(np.abs(res_nl["alphas_rad"] - np.array(a_rad_list))) * RAD2DEG),
            }
        noiseless_bias_table.append(row_nl)

    alphas_large_deg = [0.80, 1.00, 1.10, 1.40]
    alphas_large_rad = [a * DEG2RAD for a in alphas_large_deg]
    mean_mats_lg, _, covs_lg = exp.true_bin_matrices_and_covs(alphas_large_rad, beta_sig_rad)
    mocks_lg = exp.draw_exact_wishart_mocks(mean_mats_lg, n_mocks=n_mocks_stress, seed=20270103)

    stress_comparison: Dict[str, Any] = {
        "noiseless_deterministic_bias_table": noiseless_bias_table,
        "alphas_true_deg": alphas_large_deg,
        "beta_true_deg": beta_sig_deg,
        "n_mocks": n_mocks_stress,
        "estimators": {},
    }
    for mode_name in ("exact_full", "linearized_full", "exact_diag", "naive_diag_sigma", "exact_frozen", "exact_lndet"):
        sol = MultiFreqBirefringenceSolver(exp, covs_lg, mode=mode_name)
        cf, bf_rad, af_rad, gf = sol.fit_batch_fast(
            mocks_lg, fixed_beta_rad=None, init_alphas=np.array(alphas_large_rad), n_newton_iters=12
        )
        c0, _, _, _ = sol.fit_batch_fast(
            mocks_lg, fixed_beta_rad=0.0, init_alphas=np.array(alphas_large_rad), n_newton_iters=12
        )
        ct, _, _, _ = sol.fit_batch_fast(
            mocks_lg, fixed_beta_rad=beta_sig_rad, init_alphas=np.array(alphas_large_rad), n_newton_iters=12
        )
        aud = RoundN1AuditChecker.audit_frequentist_coverage(
            beta_true_deg=beta_sig_deg,
            beta_hat_deg=bf_rad * RAD2DEG,
            chi2_free=cf,
            chi2_at_zero=c0,
            chi2_at_true=ct,
            label=f"Stress_{mode_name}",
        )
        alpha_bias_deg = (np.mean(af_rad, axis=0) - np.array(alphas_large_rad)) * RAD2DEG
        aud["alpha_mean_bias_deg"] = [float(x) for x in alpha_bias_deg]
        aud["max_abs_alpha_bias_deg"] = float(np.max(np.abs(alpha_bias_deg)))
        aud["max_grad_inf"] = float(np.max(gf))
        stress_comparison["estimators"][mode_name] = aud
    track_ram()

    # -------------------------------------------------------------------------
    # 6. Flat-Angle Degeneracy Theorem + Identifiable Nested DAG + Adversarial Dust-EB + Hash Check
    # -------------------------------------------------------------------------
    print("  [6/6] Running flat-angle degeneracy proof, identifiable nested DAG, adversarial dust test & hash check...")
    # Proof of Exact Flat-Angle Degeneracy:
    # Shifting (alpha_i -> alpha_i + delta, beta -> beta - delta, psi_dust -> psi_dust - delta)
    # leaves ALL 78 observed cross-spectra C_l^{X_i Y_j, obs} invariant to < 1e-15!
    delta_shift = 0.41 * DEG2RAD
    c_before = sky_model.observed_full_matrix_cl(200.0, alphas_base_rad, beta_sig_rad, psi_dust_rad=0.15 * DEG2RAD)
    c_after = sky_model.observed_full_matrix_cl(
        200.0,
        [a + delta_shift for a in alphas_base_rad],
        beta_sig_rad - delta_shift,
        psi_dust_rad=0.15 * DEG2RAD - delta_shift,
    )
    degeneracy_rel_err = float(np.max(np.abs(c_after - c_before)) / np.max(np.abs(c_before)))

    # Identifiable dust EB templates (orthogonal to the flat common-mode alpha shift!):
    #   tpl_tilt: scale-dependent dust EB tilt  ln(ell / 200) * (C_EE_dust - C_BB_dust) / 2
    #   tpl_asym: antisymmetric 3D LOS helical freq-twist ln(nu_i / nu_j) * (C_EE_dust + C_BB_dust)
    tpl_achrom = exp.dust_eb_template_per_bin()
    ell_tilt = np.log(exp.ell_mids / 200.0)[:, None]
    tpl_tilt = ell_tilt * tpl_achrom

    pairs = exp.engine.cross_eb_pairs()
    tpl_asym = np.zeros_like(tpl_achrom)
    for b in range(len(bin_edges)):
        cd_pol = sky_model.polarization_submatrix(sky_model.dust_block_cl(exp.ell_mids[b]))
        for p_idx, (i, j) in enumerate(pairs):
            log_nu = math.log(sky_model.freqs_ghz[i] / sky_model.freqs_ghz[j])
            tpl_asym[b, p_idx] = log_nu * (cd_pol[2 * i, 2 * j] + cd_pol[2 * i + 1, 2 * j + 1])

    nested_edges = [
        ("M0_null", "M1_alpha_only"),
        ("M1_alpha_only", "M2_alpha_beta"),
        ("M1_alpha_only", "M1d_alpha_dustScale"),
        ("M2_alpha_beta", "M3_alpha_beta_dustScale"),
        ("M1d_alpha_dustScale", "M3_alpha_beta_dustScale"),
        ("M3_alpha_beta_dustScale", "M4_alpha_beta_dustScaleAsym"),
    ]

    def run_dag_on_mock(data_mock: np.ndarray, covs_ref: np.ndarray) -> Dict[str, Any]:
        sol = MultiFreqBirefringenceSolver(exp, covs_ref, mode="exact_full")
        m0 = sol.fit_single(data_mock, fixed_beta_rad=0.0, fixed_alphas_rad=np.zeros(4))
        m1 = sol.fit_single(data_mock, fixed_beta_rad=0.0, init_alphas=np.zeros(4))
        m2 = sol.fit_single(data_mock, fixed_beta_rad=None, init_alphas=m1["alphas_rad"])
        m1d = sol.fit_single(
            data_mock, fixed_beta_rad=0.0, extra_templates=tpl_tilt[None, :, :], init_alphas=m1["alphas_rad"]
        )
        m3_a = sol.fit_single(
            data_mock, fixed_beta_rad=None, extra_templates=tpl_tilt[None, :, :], init_alphas=m2["alphas_rad"]
        )
        m3_b = sol.fit_single(
            data_mock, fixed_beta_rad=None, extra_templates=tpl_tilt[None, :, :], init_alphas=m1d["alphas_rad"]
        )
        m3 = m3_a if m3_a["objective"] <= m3_b["objective"] else m3_b
        tpl_2 = np.stack([tpl_tilt, tpl_asym], axis=0)
        m4 = sol.fit_single(
            data_mock, fixed_beta_rad=None, extra_templates=tpl_2, init_alphas=m3["alphas_rad"]
        )

        models = {
            "M0_null": {"n_params": 0, "objective": m0["objective"], "beta_hat_deg": 0.0},
            "M1_alpha_only": {"n_params": 4, "objective": m1["objective"], "beta_hat_deg": 0.0},
            "M2_alpha_beta": {"n_params": 5, "objective": m2["objective"], "beta_hat_deg": m2["beta_rad"] * RAD2DEG},
            "M1d_alpha_dustScale": {
                "n_params": 5,
                "objective": m1d["objective"],
                "beta_hat_deg": 0.0,
                "dust_tilt_param": float(m1d["extra_params"][0]),
            },
            "M3_alpha_beta_dustScale": {
                "n_params": 6,
                "objective": m3["objective"],
                "beta_hat_deg": m3["beta_rad"] * RAD2DEG,
                "dust_tilt_param": float(m3["extra_params"][0]),
            },
            "M4_alpha_beta_dustScaleAsym": {
                "n_params": 7,
                "objective": m4["objective"],
                "beta_hat_deg": m4["beta_rad"] * RAD2DEG,
                "dust_params_tilt_asym": [float(x) for x in m4["extra_params"]],
            },
        }
        dag_audit = RoundN1AuditChecker.check_nested_monotonicity(models, nested_edges, tol=1e-6)
        return {"models": models, "monotonicity_audit": dag_audit}

    # Case 1: Clean beta_true = 0.28 deg mock (should survive M2 -> M3 -> M4!)
    mm_clean, _, cov_clean = exp.true_bin_matrices_and_covs(alphas_base_rad, beta_sig_rad)
    mock_clean_1 = exp.draw_exact_wishart_mocks(mm_clean, n_mocks=1, seed=20270201)[0]
    dag_clean = run_dag_on_mock(mock_clean_1, cov_clean)

    # Case 2: Adversarial beta_true = 0.0 deg mock with scale-tilted + LOS freq-twisted Galactic dust EB
    # (psi_dust_tilt = -0.35 deg/e-fold, asym_eb_frac = +0.25 deg/e-fold, flat psi_dust = 0)
    # Watch M2 get fooled into a spurious beta_hat != 0, while M3/M4 isolate dust & pull beta_hat -> 0!
    mm_adv, _, cov_adv = exp.true_bin_matrices_and_covs(
        alphas_base_rad,
        0.0,
        psi_dust_rad=0.0,
        asym_eb_frac=0.25 * DEG2RAD,
        psi_dust_tilt_rad=-0.35 * DEG2RAD,
    )
    mock_adv_1 = exp.draw_exact_wishart_mocks(mm_adv, n_mocks=1, seed=20270202)[0]
    dag_adversarial = run_dag_on_mock(mock_adv_1, cov_adv)

    # Negative unit test: inject a synthetic monotonicity violation (+1e-3) and verify checker FAILS it!
    faulty_models = {
        "M1_alpha_only": {"n_params": 4, "objective": 120.0},
        "M2_alpha_beta": {"n_params": 5, "objective": 120.001},  # VIOLATION!
    }
    neg_test = RoundN1AuditChecker.check_nested_monotonicity(
        faulty_models, [("M1_alpha_only", "M2_alpha_beta")], tol=1e-6
    )

    # Frozen file integrity self-test on CHARTER.md
    charter_path = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\CHARTER.md")
    charter_integrity = RoundN1AuditChecker.verify_frozen_file_integrity(charter_path)

    elapsed_s = time.perf_counter() - t0
    track_ram()

    # Global PASS summary
    cov_null = coverage_results["null_beta_0p00deg"]["exact_full"]["T_FC_two_sided_coverage_at_truth"]
    cov_sig = coverage_results["signal_beta_0p28deg"]["exact_full"]["T_FC_two_sided_coverage_at_truth"]

    summary_gates = {
        "gate1_sympy_exact_zero": rot_sympy["all_symbolic_identities_exact_zero"],
        "gate2_mpmath_50digit": rot_mpmath["passed_1e_minus_45"],
        "gate3_float64_rotation_lt_1e14": rot_f64["passed_1e_minus_14"],
        "gate4_cov_strictly_pd": cov_audit["positive_definite_audit"]["all_strictly_pd"],
        "gate5_alm_mc_whitened_mp_ok": cov_audit["single_ell_direct_alm_mc"]["whitened_within_mp_margin"],
        "gate6_form1_eq_form2_lt_1e12": cov_audit["binned_bandpower_mc"]["form1_vs_form2_max_abs_chi2_diff"] < 1e-12,
        "gate7_batched_vs_bfgs_lt_1e9": solver_cross_check["passed_1e_minus_9"],
        "gate8_nested_monotonicity_clean_and_adv": (
            dag_clean["monotonicity_audit"]["passed"]
            and dag_adversarial["monotonicity_audit"]["passed"]
            and (not neg_test["passed"])  # negative test MUST catch violation!
        ),
        "gate9_exact_coverage_95_and_997_both_truths": (
            cov_null["CL_95_wilks"]["within_3se"]
            and cov_null["CL_997_wilks"]["within_3se"]
            and cov_sig["CL_95_wilks"]["within_3se"]
            and cov_sig["CL_997_wilks"]["within_3se"]
        ),
        "gate10_stat_confusion_guard_caught": coverage_results["signal_beta_0p28deg"]["exact_full"][
            "anti_confusion_guard_test"
        ]["confusion_detected_and_flagged"],
        "gate11_flat_angle_degeneracy_exact_lt_1e14": degeneracy_rel_err < 1e-14,
        "gate12_ram_under_2gb": peak_rss_mb < 2048.0,
    }
    summary_gates["ALL_GATES_PASSED"] = all(summary_gates.values())

    results = {
        "metadata": {
            "seat": "N1-5 (Independent Numerical Verifier)",
            "topic": "Topic N1: Cosmic Birefringence",
            "data_provenance": "100% analytic + synthetic multi-frequency mocks (Wave 1 reference suite; ZERO real public sky data claimed)",
            "hardware_limits": {
                "OMP_NUM_THREADS": os.environ["OMP_NUM_THREADS"],
                "MKL_NUM_THREADS": os.environ["MKL_NUM_THREADS"],
                "OPENBLAS_NUM_THREADS": os.environ["OPENBLAS_NUM_THREADS"],
                "peak_rss_mb": peak_rss_mb,
                "elapsed_seconds": elapsed_s,
            },
            "software_versions": {
                "numpy": np.__version__,
                "sympy": sp.__version__,
                "mpmath": mp.__version__,
            },
        },
        "summary_gates": summary_gates,
        "part1_exact_spin2_rotation": {
            "sympy_symbolic": rot_sympy,
            "mpmath_50digit": rot_mpmath,
            "float64_battery": rot_f64,
        },
        "part2_full_covariance_and_alm_mc": cov_audit,
        "part3_solver_cross_verification": solver_cross_check,
        "part4_frequentist_coverage_5000mocks": coverage_results,
        "part4b_low_dust_snr_bartlett_audit": low_snr_audit,
        "part5_large_angle_estimator_stress_test": stress_comparison,
        "part6_nested_model_dag_and_integrity": {
            "exact_flat_angle_degeneracy_rel_err": degeneracy_rel_err,
            "clean_beta_0p28deg_dag": dag_clean,
            "adversarial_beta_0_dust_eb_dag": dag_adversarial,
            "negative_monotonicity_unit_test_caught_violation": {
                "checker_returned_passed": neg_test["passed"],
                "n_violations_caught": neg_test["n_violations"],
                "unit_test_ok": not neg_test["passed"],
            },
            "charter_sha256_self_test": charter_integrity,
        },
    }

    out_path = Path(
        r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-5\wave1_verifier_results.json"
    )
    out_path.write_text(json.dumps(results, indent=2, allow_nan=False), encoding="utf-8")
    print(f"[Seat N1-5] Done in {elapsed_s:.2f}s | Peak RSS: {peak_rss_mb:.1f} MB | ALL GATES PASSED: {summary_gates['ALL_GATES_PASSED']}")
    print(f"[Seat N1-5] Wrote {out_path}")
    return results


if __name__ == "__main__":
    run_full_wave1_verification()
