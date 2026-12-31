#!/usr/bin/env python3
"""
Seat A2 (Blue Team Lead) — Track A: Hollow & Transparent Macroscopic Quantum Objects in Gaia DR4
First-principles lensing solver for 3D thin & finite-thickness hollow spherical shells (Q-shells),
comparison against PSPL, finite-source PSPL, and solid Gaussian boson stars,
exact penetrating-orbit precession verification, and real Gaia DR4 catalog screening.

Hardware policy: CPU ONLY, <=4 threads, RAM < 3 GB.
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
from scipy import integrate, interpolate, optimize, special
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Paths
DATA_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\data")
OUT_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-2")
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Physical constants (SI / astronomical)
KAPPA_ML = 8.1439  # 4G / (c^2 * AU) in mas / M_sun
GM_SUN_OVER_C2_AU = 9.870628e-9  # G M_sun / c^2 in AU
ARCSEC_PER_RAD = 206264.80624709636


# =============================================================================
# 1. POINT-MASS PSPL, FINITE-SOURCE PSPL, AND SOLID GAUSSIAN BOSON STAR
# =============================================================================

def pspl_A(u):
    u = np.asarray(u, dtype=float)
    return (u**2 + 2.0) / (u * np.sqrt(u**2 + 4.0))


def pspl_dtheta(u):
    u = np.asarray(u, dtype=float)
    return u / (u**2 + 2.0)


def pspl_single_ext_A(u):
    """Exact magnification of the single exterior image x_+ = (u + sqrt(u^2+4))/2."""
    return 0.5 * (pspl_A(u) + 1.0)


def pspl_single_ext_dtheta(u):
    """Exact astrometric shift x_+ - u = (sqrt(u^2+4) - u)/2 of the single exterior image."""
    u = np.asarray(u, dtype=float)
    return 2.0 / (np.sqrt(u**2 + 4.0) + u)


def fspl_A_and_dtheta(u_arr, rho_star, n_gl=96):
    """
    EXACT singularity-free uniform-disk finite-source PSPL magnification A(u; rho_*) and
    astrometric centroid shift delta_theta(u; rho_*) via lens-centered polar coordinates (rho, psi).
    Because A_PSPL(rho) * rho = (rho^2 + 2) / sqrt(rho^2 + 4), the 1/rho singularity cancels
    EXACTLY against the Jacobian, and the azimuthal integral over psi in [-psi_max(rho), +psi_max(rho)]
    is closed-form analytic:
        A_FSPL(u; rho_*) = (1 / (pi * rho_*^2)) * int_{max(0, u-rho_*)}^{u+rho_*} (rho^2+2)/sqrt(rho^2+4) * 2*psi_max(rho) drho
        x_c * A_FSPL     = (1 / (pi * rho_*^2)) * int_{|u-rho_*|}^{u+rho_*} rho*(rho^2+3)/sqrt(rho^2+4) * 2*sin(psi_max(rho)) drho
    """
    u_arr = np.asarray(u_arr, dtype=float)
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_gl)
    A_out = np.empty_like(u_arr)
    dth_out = np.empty_like(u_arr)
    inv_area = 1.0 / (math.pi * rho_star**2)

    for k, u0 in enumerate(u_arr):
        A_int = 0.0
        xc_int = 0.0
        # 1. Full inner disk [0, rho_* - u0] if u0 < rho_* (psi_max = pi, sin(pi) = 0 -> exact analytic!)
        if u0 < rho_star:
            r_in = rho_star - u0
            # Exact integral: int_0^{r_in} (rho^2+2)/sqrt(rho^2+4) * 2*pi drho = pi * r_in * sqrt(r_in^2 + 4)
            A_int += math.pi * r_in * math.sqrt(r_in**2 + 4.0)

        # 2. Annular chord region [|u0 - rho_*|, u0 + rho_*]
        r_lo = abs(u0 - rho_star)
        r_hi = u0 + rho_star
        if r_hi > r_lo and u0 > 0.0:
            # Map Gauss-Legendre onto [r_lo, r_hi]; substitute r = r_lo + (r_hi - r_lo) * sin^2(t) to cluster at endpoints
            # where psi_max has sqrt(r - r_lo) and sqrt(r_hi - r) square-root behavior -> spectral accuracy!
            t_nodes = 0.25 * math.pi * (gl_x + 1.0)  # in [0, pi/2]
            t_weights = 0.25 * math.pi * gl_w
            sin_t = np.sin(t_nodes)
            cos_t = np.cos(t_nodes)
            r = r_lo + (r_hi - r_lo) * (sin_t**2)
            dr_dt = (r_hi - r_lo) * 2.0 * sin_t * cos_t
            cos_psi = np.clip((r**2 + u0**2 - rho_star**2) / (2.0 * r * u0), -1.0, 1.0)
            psi_max = np.arccos(cos_psi)
            sin_psi = np.sqrt(np.maximum(0.0, 1.0 - cos_psi**2))
            denom = np.sqrt(r**2 + 4.0)
            A_int += float(np.sum(t_weights * dr_dt * ((r**2 + 2.0) / denom) * (2.0 * psi_max)))
            xc_int += float(np.sum(t_weights * dr_dt * (r * (r**2 + 3.0) / denom) * (2.0 * sin_psi)))

        A_val = inv_area * A_int
        A_out[k] = A_val
        dth_out[k] = (inv_area * xc_int) / A_val - u0

    return A_out, dth_out


class AxisymmetricLens:
    """Base class for circularly symmetric lenses u(x) = x - alpha(x)."""

    def m_enc(self, x_abs):
        raise NotImplementedError

    def kappa(self, x_abs):
        raise NotImplementedError

    def alpha(self, x):
        x = np.asarray(x, dtype=float)
        xa = np.abs(x)
        # Safe evaluation at x = 0: alpha(x) -> kappa(0) * x
        out = np.zeros_like(x)
        mask = xa > 1e-12
        out[mask] = self.m_enc(xa[mask]) / x[mask]
        if np.any(~mask):
            out[~mask] = self.kappa(np.zeros(np.sum(~mask))) * x[~mask]
        return out

    def u_of_x(self, x):
        return x - self.alpha(x)

    def lambda_t(self, x):
        x = np.asarray(x, dtype=float)
        xa = np.abs(x)
        out = np.empty_like(x)
        mask = xa > 1e-10
        out[mask] = 1.0 - self.m_enc(xa[mask]) / (xa[mask] ** 2)
        if np.any(~mask):
            out[~mask] = 1.0 - self.kappa(np.zeros(np.sum(~mask)))
        return out

    def lambda_r(self, x):
        x = np.asarray(x, dtype=float)
        xa = np.abs(x)
        out = np.empty_like(x)
        mask = xa > 1e-10
        out[mask] = 1.0 + self.m_enc(xa[mask]) / (xa[mask] ** 2) - 2.0 * self.kappa(xa[mask])
        if np.any(~mask):
            out[~mask] = 1.0 - self.kappa(np.zeros(np.sum(~mask)))
        return out

    def solve_images_generic(self, u0, x_scan=None):
        """
        Find ALL real roots of u(x) - u0 = 0 on (-x_max, x_max) by dense sign-change bracketing
        followed by Brent's method to 1e-13 accuracy.
        """
        u0 = float(u0)
        if x_scan is None:
            x_max = max(12.0, abs(u0) + 6.0)
            x_scan = np.linspace(-x_max, x_max, 40001)
        f_vals = self.u_of_x(x_scan) - u0
        roots = []
        # Exact zero hits
        zero_idx = np.where(f_vals == 0.0)[0]
        for idx in zero_idx:
            roots.append(float(x_scan[idx]))
        # Sign changes
        sc = np.where(f_vals[:-1] * f_vals[1:] < 0.0)[0]
        for idx in sc:
            a, b = float(x_scan[idx]), float(x_scan[idx + 1])
            r = optimize.brentq(lambda t: float(self.u_of_x(t) - u0), a, b, xtol=1e-13, rtol=1e-13)
            roots.append(float(r))
        # Deduplicate closely spaced roots
        roots.sort()
        dedup = []
        for r in roots:
            if not dedup or abs(r - dedup[-1]) > 1e-8:
                dedup.append(r)
        return np.array(dedup, dtype=float)

    def observables(self, u_arr, x_scan=None):
        u_arr = np.asarray(u_arr, dtype=float)
        A_tot = np.zeros_like(u_arr)
        dth = np.zeros_like(u_arr)
        n_img = np.zeros(len(u_arr), dtype=int)
        parity_sum = np.zeros(len(u_arr), dtype=int)
        max_resid = 0.0
        for i, u0 in enumerate(u_arr):
            xs = self.solve_images_generic(u0, x_scan=x_scan)
            if len(xs) == 0:
                continue
            resid = np.max(np.abs(self.u_of_x(xs) - u0))
            if resid > max_resid:
                max_resid = resid
            lt = self.lambda_t(xs)
            lr = self.lambda_r(xs)
            detA = lt * lr
            # Protect exact caustic hits
            mu = np.where(np.abs(detA) > 1e-14, 1.0 / detA, np.sign(detA) * 1e14)
            amu = np.abs(mu)
            A_i = np.sum(amu)
            xc_i = np.sum(amu * xs) / A_i
            A_tot[i] = A_i
            dth[i] = xc_i - u0
            n_img[i] = len(xs)
            parity_sum[i] = int(np.sum(np.sign(mu)))
        return A_tot, dth, n_img, parity_sum, max_resid


class SolidGaussianBosonStar(AxisymmetricLens):
    """
    3D Gaussian solid sphere (ground-state boson-star variational ansatz):
        rho(r) = M / (pi^(3/2) R_s^3) * exp(-r^2 / R_s^2)
    Exact projection:
        Sigma(b) = M / (pi R_s^2) * exp(-b^2 / R_s^2)
        kappa(x) = (1 / xi^2) * exp(-x^2 / xi^2)
        m(x)     = 1 - exp(-x^2 / xi^2)
    Critical value: kappa(0) = 1/xi^2 > 1 iff xi < 1.
    For xi >= 1, strictly subcritical: ALWAYS 1 image, ZERO caustics!
    """
    def __init__(self, xi):
        self.xi = float(xi)

    def m_enc(self, x_abs):
        x_abs = np.asarray(x_abs, dtype=float)
        return -np.expm1(-(x_abs / self.xi) ** 2)

    def kappa(self, x_abs):
        x_abs = np.asarray(x_abs, dtype=float)
        return (1.0 / self.xi**2) * np.exp(-(x_abs / self.xi) ** 2)


# =============================================================================
# 2. EXACT THIN HOLLOW SPHERICAL SHELL (Delta R = 0)
# =============================================================================

class ThinHollowShell(AxisymmetricLens):
    """
    Infinitesimally thin 3D hollow spherical shell:
        rho(r) = M / (4 pi R_s^2) * delta(r - R_s)
    Exact projected quantities (xi = R_s / R_E):
        m(x)     = 1 - sqrt(1 - (x/xi)^2)   for |x| <= xi,  else 1
        kappa(x) = 1 / (2 xi^2 sqrt(1 - (x/xi)^2))  for |x| < xi,  else 0
        alpha(x) = x / [xi^2 (1 + sqrt(1 - (x/xi)^2))] for |x| <= xi, else 1/x
    """
    def __init__(self, xi):
        self.xi = float(xi)

    def m_enc(self, x_abs):
        x_abs = np.asarray(x_abs, dtype=float)
        out = np.ones_like(x_abs)
        inside = x_abs < self.xi
        if np.any(inside):
            s = x_abs[inside] / self.xi
            # Cancellation-free: 1 - sqrt(1 - s^2) = s^2 / (1 + sqrt(1 - s^2))
            out[inside] = (s**2) / (1.0 + np.sqrt(np.maximum(0.0, 1.0 - s**2)))
        return out

    def kappa(self, x_abs):
        x_abs = np.asarray(x_abs, dtype=float)
        out = np.zeros_like(x_abs)
        inside = x_abs < self.xi
        if np.any(inside):
            s = x_abs[inside] / self.xi
            out[inside] = 1.0 / (2.0 * self.xi**2 * np.sqrt(np.maximum(1e-30, 1.0 - s**2)))
        return out

    def alpha(self, x):
        x = np.asarray(x, dtype=float)
        xa = np.abs(x)
        out = np.empty_like(x)
        inside = xa <= self.xi
        if np.any(inside):
            s = xa[inside] / self.xi
            out[inside] = x[inside] / (self.xi**2 * (1.0 + np.sqrt(np.maximum(0.0, 1.0 - s**2))))
        if np.any(~inside):
            out[~inside] = 1.0 / x[~inside]
        return out

    def exact_caustics(self):
        """
        Return exact closed-form critical curves and caustics of the thin hollow shell:
        - Radial critical curve x_r exists iff xi > 1/sqrt(2):
            cos(phi_r) = (-1 + sqrt(1 + 4/xi^2)) / 2
            x_r = xi * sin(phi_r),  u_r = x_r - tan(phi_r/2)/xi > 0
        - Limb cusp at x = +-xi maps to u(xi) = xi - 1/xi (so u_limb = |xi - 1/xi|).
        - Tangential critical curves (Einstein rings at u = 0):
            Outer ring x_t_out = 1 iff xi <= 1
            Inner ring x_t_in  = sqrt(2 - 1/xi^2) iff 1/sqrt(2) < xi <= 1
        """
        xi = self.xi
        res = {
            "xi": xi,
            "kappa0": 1.0 / (2.0 * xi**2),
            "u_limb_signed": xi - 1.0 / xi,
            "u_limb_abs": abs(xi - 1.0 / xi),
            "has_outer_einstein_ring": xi <= 1.0,
            "x_t_out": 1.0 if xi <= 1.0 else None,
            "has_inner_einstein_ring": (1.0 / math.sqrt(2.0) < xi <= 1.0),
            "x_t_in": math.sqrt(2.0 - 1.0 / xi**2) if (1.0 / math.sqrt(2.0) < xi <= 1.0) else None,
            "has_smooth_radial_caustic": xi > 1.0 / math.sqrt(2.0),
            "x_r": None,
            "u_r": None,
        }
        if xi > 1.0 / math.sqrt(2.0):
            c = 0.5 * (-1.0 + math.sqrt(1.0 + 4.0 / xi**2))
            s = math.sqrt(max(0.0, 1.0 - c**2))
            xr = xi * s
            ur = xr - (1.0 - c) / (xi * s)
            res["x_r"] = xr
            res["u_r"] = ur
        return res

    def solve_images_exact(self, u0):
        """
        Exact piecewise-monotonic solver for ThinHollowShell for any u0 > 0.
        Uses exact analytic breakpoints (-xi, -x_r, 0, +x_r, +xi) so ZERO roots are ever missed
        even arbitrarily close to the limb x = +-xi!
        """
        u0 = float(u0)
        assert u0 > 0.0, "Pass u0 > 0 (by symmetry u(-x) = -u(x))."
        xi = self.xi
        roots = []

        # 1. Exterior positive branch x in (xi, +inf): u(x) = x - 1/x strictly increasing
        #    Solution exists iff u0 > u(xi) = xi - 1/xi
        x_plus = 0.5 * (u0 + math.sqrt(u0**2 + 4.0))
        if x_plus > xi:
            roots.append(x_plus)

        # 2. Exterior negative branch x in (-inf, -xi): u(x) = x - 1/x strictly increasing
        #    u(-xi) = 1/xi - xi. Solution exists iff u0 < 1/xi - xi (requires xi < 1)
        x_minus = 0.5 * (u0 - math.sqrt(u0**2 + 4.0))
        if x_minus < -xi:
            roots.append(x_minus)

        # 3. Interior branch x in (-xi, +xi): use angle phi in (-pi/2, pi/2), x = xi*sin(phi)
        #    u(phi) = xi*sin(phi) - tan(phi/2)/xi is smooth C^infty on (-pi/2, pi/2)!
        def u_phi(phi):
            return xi * math.sin(phi) - math.tan(0.5 * phi) / xi

        if xi <= 1.0 / math.sqrt(2.0):
            # Strictly decreasing on (-pi/2, pi/2) from +(1/xi - xi) down to -(1/xi - xi)
            u_left = 1.0 / xi - xi
            if u0 < u_left:
                phi_root = optimize.brentq(lambda p: u_phi(p) - u0, -0.5 * math.pi + 1e-14, 0.0, xtol=1e-14, rtol=1e-14)
                roots.append(xi * math.sin(phi_root))
        else:
            c_r = 0.5 * (-1.0 + math.sqrt(1.0 + 4.0 / xi**2))
            phi_r = math.acos(c_r)
            # Breakpoints where du/dphi = 0 are -phi_r and +phi_r
            # Sub-intervals of (-pi/2, pi/2) on which u(phi) is strictly monotonic:
            intervals = [
                (-0.5 * math.pi + 1e-14, -phi_r),
                (-phi_r, phi_r),
                (phi_r, 0.5 * math.pi - 1e-14),
            ]
            for a, b in intervals:
                fa = u_phi(a) - u0
                fb = u_phi(b) - u0
                if fa == 0.0:
                    roots.append(xi * math.sin(a))
                elif fb == 0.0:
                    roots.append(xi * math.sin(b))
                elif fa * fb < 0.0:
                    pr = optimize.brentq(lambda p: u_phi(p) - u0, a, b, xtol=1e-14, rtol=1e-14)
                    roots.append(xi * math.sin(pr))

        roots.sort()
        return np.array(roots, dtype=float)

    def observables_exact(self, u_arr):
        u_arr = np.asarray(u_arr, dtype=float)
        A_tot = np.zeros_like(u_arr)
        dth = np.zeros_like(u_arr)
        n_img = np.zeros(len(u_arr), dtype=int)
        parity_sum = np.zeros(len(u_arr), dtype=int)
        max_resid = 0.0
        for i, u0 in enumerate(u_arr):
            xs = self.solve_images_exact(u0)
            resid = np.max(np.abs(self.u_of_x(xs) - u0))
            if resid > max_resid:
                max_resid = resid
            lt = self.lambda_t(xs)
            lr = self.lambda_r(xs)
            detA = lt * lr
            mu = np.where(np.abs(detA) > 1e-14, 1.0 / detA, np.sign(detA) * 1e14)
            amu = np.abs(mu)
            A_i = np.sum(amu)
            xc_i = np.sum(amu * xs) / A_i
            A_tot[i] = A_i
            dth[i] = xc_i - u0
            n_img[i] = len(xs)
            parity_sum[i] = int(np.sum(np.sign(mu)))
        return A_tot, dth, n_img, parity_sum, max_resid


# =============================================================================
# 3. FINITE-THICKNESS HOLLOW SHELLS: UNIFORM (EXACT) & GAUSSIAN Q-SHELL
# =============================================================================

class UniformThickHollowShell(AxisymmetricLens):
    """
    Uniform-density 3D hollow spherical shell: rho(r) = const for R1 <= r <= R2, 0 elsewhere.
    Mean radius xi = (xi1 + xi2)/2, half-width half_w = delta * xi (so thickness = 2*delta*xi).
    Wait: let's match standard thickness parameter delta = (R2 - R1) / R_s = Delta R / R_s,
    so xi1 = xi * (1 - delta/2), xi2 = xi * (1 + delta/2).
    100% closed-form analytic m(x) and kappa(x)!
    """
    def __init__(self, xi, delta=0.05):
        self.xi = float(xi)
        self.delta = float(delta)
        self.xi1 = self.xi * (1.0 - 0.5 * self.delta)
        self.xi2 = self.xi * (1.0 + 0.5 * self.delta)
        assert 0.0 < self.xi1 < self.xi2

    def m_enc(self, x_abs):
        x_abs = np.asarray(x_abs, dtype=float)
        r1, r2 = self.xi1, self.xi2
        t2 = np.maximum(0.0, 1.0 - (x_abs / r2) ** 2)
        t1 = np.maximum(0.0, 1.0 - (x_abs / r1) ** 2)
        m2 = (r2**3) * (1.0 - t2**1.5)
        m1 = (r1**3) * (1.0 - t1**1.5)
        return (m2 - m1) / (r2**3 - r1**3)

    def kappa(self, x_abs):
        x_abs = np.asarray(x_abs, dtype=float)
        r1, r2 = self.xi1, self.xi2
        s2 = np.sqrt(np.maximum(0.0, r2**2 - x_abs**2))
        s1 = np.sqrt(np.maximum(0.0, r1**2 - x_abs**2))
        return 1.5 * (s2 - s1) / (r2**3 - r1**3)


class GaussianQShell(AxisymmetricLens):
    """
    Smooth 3D Gaussian hollow Q-shell:
        rho(r) = M / [Z(delta) * 4 pi R_s^2 * sqrt(2 pi) * Delta_R] * exp(-(r - R_s)^2 / (2 Delta_R^2))
    where delta = Delta_R / R_s, and exact 3D normalization:
        Z(delta) = (1 + delta^2) * 0.5*(1 + erf(1/(sqrt(2)*delta))) + (delta/sqrt(2*pi)) * exp(-1/(2*delta^2)).
    Exact projection via Archimedes superposition (singularity-free!) and smooth z-integral:
        m(x)     = 1 - (1 / [Z(delta)*sqrt(2*pi)*delta]) * int_{x/xi}^inf s * sqrt(s^2 - (x/xi)^2) * exp(-(s-1)^2/(2*delta^2)) ds
        kappa(x) = (1 / [2 * xi^2 * Z(delta)*sqrt(2*pi)*delta]) * int_0^inf exp(-(sqrt((x/xi)^2 + z^2) - 1)^2 / (2*delta^2)) dz
    Precomputed on a high-resolution adaptive grid around s = x/xi = 1 for fast, accurate splines.
    """
    def __init__(self, xi, delta=0.05, n_grid=4000):
        self.xi = float(xi)
        self.delta = float(delta)
        self.n_grid = int(n_grid)
        d = self.delta
        self.Z = (1.0 + d**2) * 0.5 * (1.0 + special.erf(1.0 / (math.sqrt(2.0) * d))) + (d / math.sqrt(2.0 * math.pi)) * math.exp(-0.5 / d**2)
        self._build_tables()

    def _compute_m_and_kappa_point(self, s):
        """Compute exact m(s*xi) and xi^2 * kappa(s*xi) for dimensionless radius s = x/xi."""
        d = self.delta
        pref = 1.0 / (self.Z * math.sqrt(2.0 * math.pi) * d)
        s_hi = max(1.0 + 10.0 * d, s + 10.0 * d)

        # 1. Exact m(s): 1 - pref * int_s^{s_hi} r * sqrt(r^2 - s^2) * exp(-(r-1)^2/(2 d^2)) dr
        # Substitute r = sqrt(s^2 + z^2) -> dr = z dz / r, r*sqrt(r^2-s^2)*dr = z^2 dz !!
        # WAIT: CHECK THAT SUBSTITUTION!
        # r = sqrt(s^2 + z^2) => r^2 - s^2 = z^2, r dr = z dz => r * sqrt(r^2 - s^2) dr = z * z dz = z^2 dz!!
        # COMPLETELY C^infty SMOOTH INTEGRAND WITH ZERO SQUARE-ROOT SINGULARITY AT z = 0!!
        z_hi = math.sqrt(max(0.0, s_hi**2 - s**2))
        if s > 1.0 + 9.0 * d:
            m_val = 1.0
            k_scaled = 0.0
        else:
            # Breakpoints near the Gaussian peak z_peak = sqrt(max(0, 1 - s^2))
            z_pts = []
            if s < 1.0:
                z_peak = math.sqrt(1.0 - s**2)
                for mult in [-4.0, -2.0, -1.0, 0.0, 1.0, 2.0, 4.0]:
                    r_t = 1.0 + mult * d
                    if r_t > s:
                        z_pts.append(math.sqrt(r_t**2 - s**2))
            else:
                for mult in [0.5, 1.0, 2.0, 4.0]:
                    r_t = s + mult * d
                    z_pts.append(math.sqrt(r_t**2 - s**2))
            z_pts = sorted(set(p for p in z_pts if 0.0 < p < z_hi))

            def integrand_m(z):
                r = math.hypot(s, z)
                return (z * z) * math.exp(-0.5 * ((r - 1.0) / d) ** 2)

            def integrand_k(z):
                r = math.hypot(s, z)
                return math.exp(-0.5 * ((r - 1.0) / d) ** 2)

            im, _ = integrate.quad(integrand_m, 0.0, z_hi, points=z_pts, epsabs=1e-13, epsrel=1e-12, limit=200)
            ik, _ = integrate.quad(integrand_k, 0.0, z_hi, points=z_pts, epsabs=1e-13, epsrel=1e-12, limit=200)
            m_val = 1.0 - pref * im
            # Note: kappa(x) = (pi R_E^2 / M) * Sigma(x R_E)
            # Sigma(b) = 2 * [M / (Z 4 pi R_s^2 sqrt(2 pi) d R_s)] * R_s * ik = M / (2 pi R_s^2) * pref * ik
            # Therefore kappa(x) = (1 / (2 xi^2)) * pref * ik  =>  xi^2 * kappa = 0.5 * pref * ik!
            k_scaled = 0.5 * pref * ik
        return m_val, k_scaled

    def _build_tables(self):
        d = self.delta
        s_max = 1.0 + 9.0 * d
        # Adaptive non-uniform grid: dense around the shell wall s in [1 - 5d, 1 + 5d]
        n1 = max(200, self.n_grid // 4)
        n2 = max(600, self.n_grid // 2)
        n3 = max(200, self.n_grid // 4)
        s_lo_wall = max(0.0, 1.0 - 5.0 * d)
        s_hi_wall = min(s_max, 1.0 + 5.0 * d)
        parts = []
        if s_lo_wall > 0.0:
            parts.append(np.linspace(0.0, s_lo_wall, n1, endpoint=False))
        parts.append(np.linspace(s_lo_wall, s_hi_wall, n2, endpoint=False))
        parts.append(np.linspace(s_hi_wall, s_max, n3))
        s_grid = np.concatenate(parts)
        s_grid = np.unique(s_grid)

        m_grid = np.empty_like(s_grid)
        ks_grid = np.empty_like(s_grid)
        for idx, s in enumerate(s_grid):
            m_grid[idx], ks_grid[idx] = self._compute_m_and_kappa_point(float(s))

        # Clamp numerical roundoff at boundaries
        m_grid[0] = 0.0
        m_grid = np.clip(m_grid, 0.0, 1.0)
        ks_grid = np.maximum(ks_grid, 0.0)

        self.s_max = s_max
        self.s_grid = s_grid
        self.ks_grid = ks_grid
        # ks(s) is an EVEN smooth function (ks'(0) = 0) vanishing exponentially at s_max (ks'(s_max) = 0)
        self._ks_spline = interpolate.CubicSpline(s_grid, ks_grid, bc_type=((1, 0.0), (1, 0.0)))
        # Compute m(s) by EXACT piecewise integration of 2 * s * ks(s) from the cubic spline of ks(s)!
        # This guarantees:
        #   (1) ZERO catastrophic cancellation as s -> 0 (exact m(s) = ks(0)*s^2 + O(s^4)),
        #   (2) EXACT derivative identity dm/dx = 2*x*kappa(x) so lambda_r = du/dx identically!
        # Construct cubic spline for f(s) = 2 * s * ks(s) with exact endpoint derivatives f'(0) = 2*ks(0), f'(s_max) = 0:
        f_grid = 2.0 * s_grid * ks_grid
        self._f_spline = interpolate.CubicSpline(s_grid, f_grid, bc_type=((1, 2.0 * float(ks_grid[0])), (1, 0.0)))
        self._m_raw_spline = self._f_spline.antiderivative()
        total_m = float(self._m_raw_spline(s_max))
        # Cross-check against direct Archimedes integral m_grid at mid-wall s ~ 1
        idx_mid = int(np.argmin(np.abs(s_grid - 1.0)))
        self._archimedes_cross_check_err = abs(float(self._m_raw_spline(s_grid[idx_mid])) / total_m - float(m_grid[idx_mid]))
        self._m_total_norm = total_m
        self.m_grid = np.clip(self._m_raw_spline(s_grid) / total_m, 0.0, 1.0)
        # Re-normalize ks_grid by total_m (which is 1 + O(1e-10)) for exact consistency
        self._ks_norm_factor = 1.0 / total_m

    def m_enc(self, x_abs):
        x_abs = np.asarray(x_abs, dtype=float)
        s = x_abs / self.xi
        out = np.ones_like(s)
        mask = s < self.s_max
        if np.any(mask):
            out[mask] = np.clip(self._m_raw_spline(s[mask]) / self._m_total_norm, 0.0, 1.0)
        return out

    def kappa(self, x_abs):
        x_abs = np.asarray(x_abs, dtype=float)
        s = x_abs / self.xi
        out = np.zeros_like(s)
        mask = s < self.s_max
        if np.any(mask):
            out[mask] = np.maximum(0.0, self._ks_spline(s[mask]) * self._ks_norm_factor) / (self.xi**2)
        return out

    def build_dense_x_scan(self, u_max=10.0):
        """Construct adaptive x-scan dense around +-xi for zero-miss root finding."""
        x_max = max(12.0, u_max + 6.0)
        d = self.delta
        w = 6.0 * d * self.xi
        pts = [
            np.linspace(-x_max, -self.xi - w, 2000, endpoint=False),
            np.linspace(-self.xi - w, -max(0.0, self.xi - w), 4000, endpoint=False),
            np.linspace(-max(0.0, self.xi - w), max(0.0, self.xi - w), 3000, endpoint=False),
            np.linspace(max(0.0, self.xi - w), self.xi + w, 4000, endpoint=False),
            np.linspace(self.xi + w, x_max, 2000),
        ]
        return np.unique(np.concatenate(pts))


# =============================================================================
# 4. EXACT PENETRATING-ORBIT PRECESSION & DIRECT ODE CROSS-CHECK
# =============================================================================

def exact_shell_precession_rad(a, e, R_s):
    """
    Exact retrograde apsidal precession per orbit Delta_omega [rad/orbit] for a test star
    of Keplerian exterior elements (a, e) penetrating a thin hollow spherical shell of radius R_s:
        a*(1 - e) < R_s < a*(1 + e)
    Formula:
        Delta_omega = 2 * arccos(sqrt((p / R_s) / (2 - R_s / a))) - 2 * arccos((p / R_s - 1) / e)
    where p = a*(1 - e^2). Returns 0.0 if R_s <= a*(1 - e).
    """
    r_peri = a * (1.0 - e)
    r_apo = a * (1.0 + e)
    if R_s <= r_peri:
        return 0.0
    if R_s >= r_apo:
        return -2.0 * math.pi
    p = a * (1.0 - e**2)
    arg_in = math.sqrt((p / R_s) / (2.0 - R_s / a))
    arg_out = (p / R_s - 1.0) / e
    arg_in = min(1.0, max(-1.0, arg_in))
    arg_out = min(1.0, max(-1.0, arg_out))
    return 2.0 * math.acos(arg_in) - 2.0 * math.acos(arg_out)


def verify_precession_by_ode(a=1.0, e=0.5, R_s=0.55, eps_smooth=1e-4):
    """
    Direct 2D DOP853 numerical integration of a star starting at apastron r = a*(1+e)
    orbiting a hollow spherical shell with smooth transition width eps_smooth << R_s:
        M_enc(r) / M = 0.5 * (1 + tanh((r - R_s) / eps_smooth))
    Measures apastron-to-apastron apsidal angle shift Delta_omega_num and verifies
    energy & angular momentum conservation.
    """
    mu = 1.0
    r_apo = a * (1.0 + e)
    v_apo = math.sqrt(mu * (2.0 / r_apo - 1.0 / a))

    def m_frac(r):
        # Smooth shell potential: Phi'(r) = mu * m_frac(r) / r^2
        z = (r - R_s) / eps_smooth
        if z > 40.0:
            return 1.0
        if z < -40.0:
            return 0.0
        return 0.5 * (1.0 + math.tanh(z))

    def rhs(t, y):
        rx, ry, vx, vy = y
        r = math.hypot(rx, ry)
        acc = -mu * m_frac(r) / (r**3)
        return [vx, vy, acc * rx, acc * ry]

    # Smooth radial-velocity event: r*rdot = rx*vx + ry*vy crosses from + to - at apastron!
    # Starting at apastron (t=0, rdot=0, rddot<0), r*rdot immediately goes negative,
    # crosses 0 going + at periastron, and crosses 0 going - at the NEXT apastron (t ~ 2*pi).
    def apastron_event(t, y):
        return y[0] * y[2] + y[1] * y[3]
    apastron_event.terminal = False
    apastron_event.direction = -1

    y0 = [r_apo, 0.0, 0.0, v_apo]
    sol = integrate.solve_ivp(rhs, [0.0, 10.0], y0, method="DOP853",
                              events=apastron_event, rtol=1e-12, atol=1e-14, max_step=0.005)
    # Pick the first apastron crossing with t > 0.5
    valid_ev = [(te, ye) for te, ye in zip(sol.t_events[0], sol.y_events[0]) if te > 0.5]
    assert len(valid_ev) >= 1, "Failed to reach next apastron!"
    t_end, y_end = valid_ev[0]
    # Compute cumulative unwrapped angle up to t_end
    mask_t = sol.t <= t_end
    theta_arr = np.unwrap(np.arctan2(sol.y[1, mask_t], sol.y[0, mask_t]))
    theta_end = math.atan2(y_end[1], y_end[0])
    n_wrap = round((theta_arr[-1] - theta_end) / (2.0 * math.pi))
    theta_total = theta_end + 2.0 * math.pi * n_wrap
    domega_num = theta_total - 2.0 * math.pi

    # Conservation laws at apastron (where r > R_s + 40*eps_smooth, so exact exterior potential -mu/r)
    L0 = y0[0] * y0[3] - y0[1] * y0[2]
    L1 = y_end[0] * y_end[3] - y_end[1] * y_end[2]
    E0 = 0.5 * (y0[2]**2 + y0[3]**2) - mu / math.hypot(y0[0], y0[1])
    E1 = 0.5 * (y_end[2]**2 + y_end[3]**2) - mu / math.hypot(y_end[0], y_end[1])

    domega_exact = exact_shell_precession_rad(a, e, R_s)
    return {
        "a": a, "e": e, "R_s": R_s, "eps_smooth": eps_smooth,
        "domega_exact_rad": domega_exact,
        "domega_ode_rad": domega_num,
        "abs_err_rad": abs(domega_num - domega_exact),
        "rel_err_L": abs(L1 - L0) / abs(L0),
        "rel_err_E": abs(E1 - E0) / abs(E0),
    }


# =============================================================================
# 5. PSPL FITTING BIAS ON SIMULATED HOLLOW-SHELL EVENTS
# =============================================================================

def simulate_pspl_fit_bias_exterior(xi=1.5, u0=1.05, tE_true=60.0, thE_true=2.0):
    """
    Demonstrate quantitatively what a standard PSPL pipeline (paczynski0/1/3) infers
    when observing a dark hollow shell on an exterior trajectory u0 > u_r(xi) (1-image zone):
      - True photometry:   A_true(t) = 1 + 0.5 * (A_PSPL(u(t)) - 1)
      - True astrometry:   dth_true(t) = thE_true * (sqrt(u^2 + 4) - u) / 2
    Fits:
      (1) Unblended PSPL photometry (u0_fit, tE_fit)
      (2) Blended PSPL photometry (u0_fit, tE_fit, fs_fit) -> recovers EXACT fs=0.5, u0=u0, tE=tE!
      (3) PSPL astrometry template dth_PSPL(u(t)) = thE_ast * u / (u^2 + 2)
          both using unblended and blended (fs=0.5) PSPL astrometric templates!
    """
    t = np.linspace(-3.0 * tE_true, 3.0 * tE_true, 201)
    u_true = np.hypot(u0, t / tE_true)

    shell = ThinHollowShell(xi)
    A_true, dth_norm_true, n_img, _, _ = shell.observables_exact(u_true)
    assert np.all(n_img == 1), f"Expected 1-image exterior pass for xi={xi}, u0={u0}"
    dth_true_mas = thE_true * dth_norm_true

    # (1) Fit unblended PSPL photometry
    def res_unblend(p):
        u0_f, tE_f = p
        u_f = np.hypot(u0_f, t / tE_f)
        return pspl_A(u_f) - A_true
    sol0 = optimize.least_squares(res_unblend, [u0 * 1.2, tE_true * 0.9], bounds=([1e-3, 1.0], [10.0, 1e4]))
    u0_p0, tE_p0 = sol0.x

    # (2) Fit blended PSPL photometry
    def res_blend(p):
        u0_f, tE_f, fs_f = p
        u_f = np.hypot(u0_f, t / tE_f)
        return (1.0 + fs_f * (pspl_A(u_f) - 1.0)) - A_true
    sol1 = optimize.least_squares(res_blend, [u0, tE_true, 0.5], bounds=([1e-3, 1.0, 0.0], [10.0, 1e4, 1.0]))
    u0_p1, tE_p1, fs_p1 = sol1.x

    # (3a) Fit unblended PSPL astrometry template (paczynski3 style, linear in thE_ast) using true/p1 (u0, tE)
    # Note: 2D centroid shift vector is along u_vec: dth_vec(t) = dth(u) * (u_vec / u).
    # For radial amplitude matching, project onto 2D vector basis (parallel & perpendicular to motion)!
    ux_true = t / tE_true
    uy_true = np.full_like(t, u0)
    # True 2D shift vector [mas]
    dx_true = dth_true_mas * (ux_true / u_true)
    dy_true = dth_true_mas * (uy_true / u_true)

    # Template A: unblended PSPL vector using p0 parameters (what paczynski3 gets if unblended)
    u_p0 = np.hypot(u0_p0, t / tE_p0)
    ux_p0 = t / tE_p0
    uy_p0 = np.full_like(t, u0_p0)
    tx_p0 = (u_p0 / (u_p0**2 + 2.0)) * (ux_p0 / u_p0)
    ty_p0 = (u_p0 / (u_p0**2 + 2.0)) * (uy_p0 / u_p0)
    thE_ast_from_p0 = float(np.sum(dx_true * tx_p0 + dy_true * ty_p0) / np.sum(tx_p0**2 + ty_p0**2))

    # Template B: unblended PSPL vector using p1 (true) u(t)
    tx_p1 = (u_true / (u_true**2 + 2.0)) * (ux_true / u_true)
    ty_p1 = (u_true / (u_true**2 + 2.0)) * (uy_true / u_true)
    thE_ast_unblended_tmpl = float(np.sum(dx_true * tx_p1 + dy_true * ty_p1) / np.sum(tx_p1**2 + ty_p1**2))

    # Template C: blended PSPL vector with fs = 0.5 (static unlensed blend at lens position or source):
    # A static unlensed blend at the source position reduces centroid shift by f_s * A_PSPL / (1 + f_s*(A_PSPL - 1))
    blend_supp = (fs_p1 * pspl_A(u_true)) / A_true
    tx_bl = blend_supp * tx_p1
    ty_bl = blend_supp * ty_p1
    thE_ast_blended_tmpl = float(np.sum(dx_true * tx_bl + dy_true * ty_bl) / np.sum(tx_bl**2 + ty_bl**2))

    # Photometric Einstein radius implied by tE_p0 vs true tE (at fixed mu_rel): thE_phot / thE_true = tE_p0 / tE_true
    # RMS astrometric shape residual (for sigma_AL = 0.08 mas, typical bright Gaia star)
    rms_p0_mas = float(np.sqrt(np.mean((dx_true - thE_ast_from_p0 * tx_p0)**2 + (dy_true - thE_ast_from_p0 * ty_p0)**2)))
    rms_p1_mas = float(np.sqrt(np.mean((dx_true - thE_ast_unblended_tmpl * tx_p1)**2 + (dy_true - thE_ast_unblended_tmpl * ty_p1)**2)))
    rms_bl_mas = float(np.sqrt(np.mean((dx_true - thE_ast_blended_tmpl * tx_bl)**2 + (dy_true - thE_ast_blended_tmpl * ty_bl)**2)))

    return {
        "xi": xi, "u0_true": u0, "tE_true": tE_true, "thE_true_mas": thE_true,
        "p0_u0_fit": float(u0_p0), "p0_tE_fit": float(tE_p0),
        "p0_max_phot_resid": float(np.max(np.abs(sol0.fun))),
        "p1_u0_fit": float(u0_p1), "p1_tE_fit": float(tE_p1), "p1_fs_fit": float(fs_p1),
        "p1_max_phot_resid": float(np.max(np.abs(sol1.fun))),
        "thE_ast_from_p0_mas": thE_ast_from_p0,
        "ratio_thE_ast_to_true_p0": thE_ast_from_p0 / thE_true,
        "ratio_thE_ast_to_phot_p0": (thE_ast_from_p0 / thE_true) / (tE_p0 / tE_true),
        "thE_ast_unblended_tmpl_mas": thE_ast_unblended_tmpl,
        "ratio_thE_ast_to_true_unbl": thE_ast_unblended_tmpl / thE_true,
        "thE_ast_blended_tmpl_mas": thE_ast_blended_tmpl,
        "ratio_thE_ast_to_true_bl": thE_ast_blended_tmpl / thE_true,
        "ast_rms_p0_mas": rms_p0_mas,
        "ast_rms_p1_mas": rms_p1_mas,
        "ast_rms_bl_mas": rms_bl_mas,
        "peak_dth_true_mas": float(np.max(dth_true_mas)),
        "peak_dth_pspl_mas": float(thE_true / (2.0 * math.sqrt(2.0))),
    }


# =============================================================================
# 6. THREE PRE-AUDIT VERIFICATION SUITE
# =============================================================================

def run_pre_audit_suite():
    print("=" * 78)
    print("RUNNING THREE PRE-AUDIT VERIFICATION CHECKS")
    print("=" * 78)
    audit = {}

    # --- CHECK (a): Leading terms, boundaries, normalization & smooth thin-shell limit ---
    print("\n[Audit (a)] Normalization, boundaries, leading terms & thin-shell convergence:")
    g_shells = {}
    norm_checks = {}
    for delta in [0.02, 0.05, 0.15]:
        gs = GaussianQShell(xi=1.5, delta=delta, n_grid=2000)
        g_shells[delta] = gs
        # Check integral 2 * int_0^inf kappa(x) * x dx == 1
        x_int = np.linspace(0.0, gs.xi * gs.s_max, 20001)
        mass_from_kappa = float(np.trapezoid(2.0 * gs.kappa(x_int) * x_int, x_int))
        # Check m(x) ~ kappa(0)*x^2 as x -> 0
        x_small = 1e-3
        m_lead_err = abs(float(gs.m_enc(x_small)) / (float(gs.kappa(0.0)) * x_small**2) - 1.0)
        # Check m(x_far) == 1
        m_far_err = abs(float(gs.m_enc(gs.xi * gs.s_max * 1.1)) - 1.0)
        norm_checks[f"delta_{delta}"] = {
            "Z": gs.Z,
            "mass_integral_from_kappa": mass_from_kappa,
            "mass_err": abs(mass_from_kappa - 1.0),
            "leading_x0_rel_err": m_lead_err,
            "far_boundary_err": m_far_err,
        }
        print(f"  Gaussian Q-shell (xi=1.5, delta={delta}): int 2*k*x dx = {mass_from_kappa:.9f} "
              f"(err={abs(mass_from_kappa-1):.2e}), m(1e-3)/(k0*x^2)-1 = {m_lead_err:.2e}")
        assert abs(mass_from_kappa - 1.0) < 1e-5
        assert m_lead_err < 1e-4

    # Check convergence of GaussianQShell -> ThinHollowShell as delta -> 0 at interior & exterior test points
    thin15 = ThinHollowShell(1.5)
    u_test_conv = np.array([0.2, 0.5, 1.3, 2.0])
    A_thin_c, dth_thin_c, _, _, _ = thin15.observables_exact(u_test_conv)
    conv_delta = {}
    for delta in [0.15, 0.05, 0.02]:
        gs = g_shells[delta]
        A_g, dth_g, _, _, _ = gs.observables(u_test_conv, x_scan=gs.build_dense_x_scan(3.0))
        conv_delta[f"delta_{delta}"] = {
            "max_rel_err_A_vs_thin": float(np.max(np.abs(A_g - A_thin_c) / A_thin_c)),
            "max_abs_err_dth_vs_thin": float(np.max(np.abs(dth_g - dth_thin_c))),
        }
        print(f"  Thin-shell limit check (delta={delta} vs 0): max rel err A = {conv_delta[f'delta_{delta}']['max_rel_err_A_vs_thin']:.3e}, "
              f"max abs err dth = {conv_delta[f'delta_{delta}']['max_abs_err_dth_vs_thin']:.3e}")
    assert conv_delta["delta_0.02"]["max_rel_err_A_vs_thin"] < conv_delta["delta_0.05"]["max_rel_err_A_vs_thin"] < conv_delta["delta_0.15"]["max_rel_err_A_vs_thin"]
    # Exact Witt-Mao (1994) center FSPL magnification check: A_FSPL(0; rho_*) = sqrt(1 + 4/rho_*^2)
    A_fs0, d_fs0 = fspl_A_and_dtheta(np.array([0.0, 1e-4]), rho_star=0.35, n_gl=96)
    A_fs0_exact = math.sqrt(1.0 + 4.0 / (0.35**2))
    err_fs0 = abs(float(A_fs0[0]) - A_fs0_exact)
    print(f"  FSPL exact center check (rho_*=0.35): A(0)={A_fs0[0]:.12f} (exact={A_fs0_exact:.12f}, err={err_fs0:.2e}), dth(0)={d_fs0[0]:.2e}")
    assert err_fs0 < 1e-13 and abs(float(d_fs0[0])) < 1e-13
    audit["check_a"] = {"norm_checks": norm_checks, "thin_limit_convergence": conv_delta, "fspl_center_err": err_fs0, "status": "PASS"}

    # --- CHECK (b): Exact analytic identities, multiplicity transitions, Burke parity theorem ---
    print("\n[Audit (b)] Exact analytic identities, caustics, multiplicity & Burke's odd-number theorem:")
    # Golden-ratio caustic at xi = 1.0
    phi_gold = 0.5 * (1.0 + math.sqrt(5.0))
    c1 = ThinHollowShell(1.0).exact_caustics()
    err_xr_gold = abs(c1["x_r"] - phi_gold**(-0.5))
    err_ur_gold = abs(c1["u_r"] - phi_gold**(-2.5))
    print(f"  xi=1.0 Golden Ratio caustic: x_r={c1['x_r']:.12f} (err={err_xr_gold:.2e}), u_r={c1['u_r']:.12f} (err={err_ur_gold:.2e})")
    assert err_xr_gold < 1e-14 and err_ur_gold < 1e-14

    # Exact rational caustic at xi = 1.5: x_r = sqrt(2), u_r = 2*sqrt(2)/3
    c15 = ThinHollowShell(1.5).exact_caustics()
    err_xr_15 = abs(c15["x_r"] - math.sqrt(2.0))
    err_ur_15 = abs(c15["u_r"] - 2.0 * math.sqrt(2.0) / 3.0)
    print(f"  xi=1.5 Exact caustic: x_r={c15['x_r']:.12f} (err={err_xr_15:.2e}), u_r={c15['u_r']:.12f} (err={err_ur_15:.2e})")
    assert err_xr_15 < 1e-14 and err_ur_15 < 1e-14

    # Exact exterior 50%-blend identity & single-image shift across all xi
    xi_list = [0.3, 0.7, 0.85, 1.0, 1.5, 2.5]
    xi_summary = {}
    for xi in xi_list:
        sh = ThinHollowShell(xi)
        caust = sh.exact_caustics()
        u_grid = np.concatenate([
            np.linspace(0.01, 0.5, 200, endpoint=False),
            np.linspace(0.5, 3.5, 600),
        ])
        A_s, dth_s, n_s, par_s, max_res = sh.observables_exact(u_grid)
        # Exterior mask: u > max(u_limb_abs, u_r or 0) + 1e-3
        u_outer = max(caust["u_limb_abs"], caust["u_r"] or 0.0)
        ext = u_grid > (u_outer + 1e-3)
        err_half_A = float(np.max(np.abs((A_s[ext] - 1.0) - 0.5 * (pspl_A(u_grid[ext]) - 1.0))))
        err_ext_dth = float(np.max(np.abs(dth_s[ext] - pspl_single_ext_dtheta(u_grid[ext]))))
        unique_n = sorted(int(v) for v in np.unique(n_s))
        unique_par = sorted(int(v) for v in np.unique(par_s))
        print(f"  xi={xi:4.2f}: multiplicities={unique_n}, parity_sum={unique_par}, "
              f"max_root_resid={max_res:.2e}, ext_half_A_err={err_half_A:.2e}, ext_dth_err={err_ext_dth:.2e}")
        assert max_res < 1e-12
        assert err_half_A < 1e-13
        assert err_ext_dth < 1e-13
        assert unique_par == [1], f"Burke parity violated for xi={xi}: {unique_par}"
        xi_summary[f"xi_{xi}"] = {
            **caust,
            "multiplicities": unique_n,
            "parity_sum": unique_par,
            "max_root_resid": float(max_res),
            "ext_half_A_err": err_half_A,
            "ext_dth_err": err_ext_dth,
            "A_at_u0p01": float(A_s[0]),
            "max_dth_in_grid": float(np.max(dth_s)),
            "min_dth_in_grid": float(np.min(dth_s)),
        }

    # Verify Gaussian Q-shell (smooth) negative astrometric snap for xi=0.7, delta=0.03!
    gs07 = GaussianQShell(xi=0.7, delta=0.03, n_grid=2400)
    u_near_cusp = np.linspace(0.60, 0.85, 500)
    A_07, dth_07, n_07, par_07, res_07 = gs07.observables(u_near_cusp, x_scan=gs07.build_dense_x_scan(3.0))
    min_dth_07 = float(np.min(dth_07))
    max_dth_07 = float(np.max(dth_07))
    print(f"  Smooth Gaussian Q-shell (xi=0.7, delta=0.03): dth swings from {min_dth_07:+.4f} to {max_dth_07:+.4f} th_E "
          f"(analytic thin-limit bounds: -1/xi={-1/0.7:+.4f} to +xi={+0.7:+.4f}), parity_set={sorted(set(int(v) for v in par_07))}")
    assert min_dth_07 < -0.8, "Expected strong negative astrometric snap inside fold caustic!"
    assert max_dth_07 > 0.65, "Expected strong positive exterior astrometric shift!"
    assert set(int(v) for v in par_07) == {1}

    audit["check_b"] = {
        "golden_ratio_caustic_err": {"x_r": err_xr_gold, "u_r": err_ur_gold},
        "xi1p5_caustic_err": {"x_r": err_xr_15, "u_r": err_ur_15},
        "xi_summary": xi_summary,
        "smooth_xi0p7_dth_swing": {"min_dth": min_dth_07, "max_dth": max_dth_07, "max_root_resid": float(res_07)},
        "status": "PASS",
    }

    # --- CHECK (c): Grid-refinement convergence & ODE conservation law verification ---
    print("\n[Audit (c)] Grid refinement convergence & penetrating-orbit ODE conservation laws:")
    u_ref = np.array([0.1, 0.4, 0.7, 1.2, 2.0])
    gs_coarse = GaussianQShell(xi=1.5, delta=0.05, n_grid=800)
    gs_med = GaussianQShell(xi=1.5, delta=0.05, n_grid=2000)
    gs_fine = GaussianQShell(xi=1.5, delta=0.05, n_grid=6000)
    A_c, d_c, _, _, _ = gs_coarse.observables(u_ref, x_scan=gs_coarse.build_dense_x_scan(3.0))
    A_m, d_m, _, _, _ = gs_med.observables(u_ref, x_scan=gs_med.build_dense_x_scan(3.0))
    A_f, d_f, _, _, _ = gs_fine.observables(u_ref, x_scan=gs_fine.build_dense_x_scan(3.0))
    diff_cm_A = float(np.max(np.abs(A_c - A_m) / A_m))
    diff_mf_A = float(np.max(np.abs(A_m - A_f) / A_f))
    diff_mf_d = float(np.max(np.abs(d_m - d_f)))
    print(f"  Spline grid convergence (xi=1.5, delta=0.05): N=800->2000 rel_A={diff_cm_A:.2e}, N=2000->6000 rel_A={diff_mf_A:.2e}, abs_dth={diff_mf_d:.2e}")
    assert diff_mf_A < 1e-7 and diff_mf_d < 1e-7

    # Direct ODE check of exact penetrating-shell precession formula
    ode_check_1 = verify_precession_by_ode(a=1.0, e=0.5, R_s=0.505, eps_smooth=5e-5)  # 1% penetration (r_peri=0.5)
    ode_check_2 = verify_precession_by_ode(a=1.0, e=0.5, R_s=0.70, eps_smooth=5e-5)   # deep penetration
    print(f"  ODE Precession (1% pen, R_s=0.505): exact={math.degrees(ode_check_1['domega_exact_rad']):+.4f} deg, "
          f"ODE={math.degrees(ode_check_1['domega_ode_rad']):+.4f} deg, err={ode_check_1['abs_err_rad']:.2e} rad, "
          f"dL/L={ode_check_1['rel_err_L']:.2e}, dE/E={ode_check_1['rel_err_E']:.2e}")
    print(f"  ODE Precession (deep,  R_s=0.700): exact={math.degrees(ode_check_2['domega_exact_rad']):+.4f} deg, "
          f"ODE={math.degrees(ode_check_2['domega_ode_rad']):+.4f} deg, err={ode_check_2['abs_err_rad']:.2e} rad, "
          f"dL/L={ode_check_2['rel_err_L']:.2e}, dE/E={ode_check_2['rel_err_E']:.2e}")
    assert ode_check_1["abs_err_rad"] < 5e-3 and ode_check_1["rel_err_L"] < 1e-10 and ode_check_1["rel_err_E"] < 1e-9
    assert ode_check_2["abs_err_rad"] < 5e-4 and ode_check_2["rel_err_L"] < 1e-10 and ode_check_2["rel_err_E"] < 1e-9

    # PSPL fit bias quantitative simulation
    bias_15 = simulate_pspl_fit_bias_exterior(xi=1.5, u0=1.05, tE_true=60.0, thE_true=2.0)
    bias_10 = simulate_pspl_fit_bias_exterior(xi=1.0, u0=0.50, tE_true=60.0, thE_true=2.0)
    print(f"  PSPL fit bias (xi=1.5, u0=1.05): p1 recovers fs={bias_15['p1_fs_fit']:.6f} (resid={bias_15['p1_max_phot_resid']:.2e}), "
          f"thE_ast/thE_true = {bias_15['ratio_thE_ast_to_true_unbl']:.3f} (unbl tmpl) / {bias_15['ratio_thE_ast_to_true_bl']:.3f} (fs=0.5 tmpl), "
          f"thE_ast/thE_phot(p0) = {bias_15['ratio_thE_ast_to_phot_p0']:.3f}")
    print(f"  PSPL fit bias (xi=1.0, u0=0.50): p1 recovers fs={bias_10['p1_fs_fit']:.6f} (resid={bias_10['p1_max_phot_resid']:.2e}), "
          f"thE_ast/thE_true = {bias_10['ratio_thE_ast_to_true_unbl']:.3f} (unbl tmpl) / {bias_10['ratio_thE_ast_to_true_bl']:.3f} (fs=0.5 tmpl), "
          f"thE_ast/thE_phot(p0) = {bias_10['ratio_thE_ast_to_phot_p0']:.3f}")
    assert abs(bias_15["p1_fs_fit"] - 0.5) < 1e-6 and bias_15["p1_max_phot_resid"] < 1e-10
    assert abs(bias_10["p1_fs_fit"] - 0.5) < 1e-6 and bias_10["p1_max_phot_resid"] < 1e-10

    audit["check_c"] = {
        "grid_convergence": {"rel_A_800_2000": diff_cm_A, "rel_A_2000_6000": diff_mf_A, "abs_dth_2000_6000": diff_mf_d},
        "ode_precession_1pct": ode_check_1,
        "ode_precession_deep": ode_check_2,
        "pspl_fit_bias_xi1p5": bias_15,
        "pspl_fit_bias_xi1p0": bias_10,
        "status": "PASS",
    }
    print("\nALL THREE PRE-AUDIT CHECKS PASSED!")
    return audit


# =============================================================================
# 7. GAIA DR4 CATALOG SCREENING (VariMicrolensing + BhTwoBodyOrbit)
# =============================================================================

def screen_gaia_dr4_catalogs():
    print("\n" + "=" * 78)
    print("SCREENING FROZEN LOCAL GAIA DR4 CATALOGS")
    print("=" * 78)

    ml = pd.read_csv(DATA_DIR / "gaiadr4_VariMicrolensing.csv")
    bh = pd.read_csv(DATA_DIR / "gaiadr4_BhTwoBodyOrbit.csv")

    # --- Derived quantities for VariMicrolensing ---
    ml["piE"] = np.hypot(ml["paczynski2_parallax_north"], ml["paczynski2_parallax_east"])
    ml["has_astro"] = (ml["paczynski3_einstein_radius_error"] > 0) & (ml["paczynski3_chi2_dof"] > 0)
    ml["snr_thE"] = np.where(ml["has_astro"], ml["paczynski3_einstein_radius"] / ml["paczynski3_einstein_radius_error"], np.nan)
    ml["M_lens_Msun"] = np.where(ml["piE"] > 1e-4, ml["paczynski3_einstein_radius"] / (KAPPA_ML * ml["piE"]), np.nan)
    ml["mu_rel_mas_yr"] = ml["paczynski3_einstein_radius"] / (ml["paczynski2_te"] / 365.25)
    ml["fs_spread"] = np.nanmax(
        np.vstack([ml["paczynski1_fs_g"], ml["paczynski1_fs_bp"], ml["paczynski1_fs_rp"]]), axis=0
    ) - np.nanmin(
        np.vstack([ml["paczynski1_fs_g"], ml["paczynski1_fs_bp"], ml["paczynski1_fs_rp"]]), axis=0
    )
    ml["dof2"] = ml["paczynski2_chi2"] / ml["paczynski2_chi2_dof"].replace(0, np.nan)
    ml["dof3"] = ml["paczynski3_chi2"] / ml["paczynski3_chi2_dof"].replace(0, np.nan)
    ml["te_ratio_p2_p0"] = ml["paczynski2_te"] / ml["paczynski0_te"].replace(0, np.nan)

    # Catalog-wide common-sample sanity stats
    med_chi2_p2 = float(ml["paczynski2_chi2_dof"].median())
    med_chi2_p3 = float(ml.loc[ml["has_astro"], "paczynski3_chi2_dof"].median())
    n_astro_valid = int(ml["has_astro"].sum())
    n_neg_thE = int((ml["has_astro"] & (ml["paczynski3_einstein_radius"] < 0)).sum())
    n_flag_neg = int(ml["paczynski3_flag_negative"].sum())
    print(f"VariMicrolensing: N={len(ml)}, valid_astro={n_astro_valid}, median p2_chi2_dof={med_chi2_p2:.4f}, "
          f"median p3_chi2_dof={med_chi2_p3:.4f}, thE<0: {n_neg_thE}, flag_negative=True: {n_flag_neg}")

    # Curated physical screening into 4 distinct anomaly mechanisms (explicitly rejecting
    # unphysical astrometric contamination |thE| > 15 mas or |mu_rel| > 40 mas/yr or missing astrometry)
    shortlist_rows = []

    def add_ml_candidate(row, cat_code, rationale, test_plan):
        shortlist_rows.append({
            "catalog": "VariMicrolensing",
            "target_name": f"GaiaDR4-ML-{int(row['source_id'])}",
            "source_id": int(row["source_id"]),
            "anomaly_category": cat_code,
            "G_mag": round(float(row["paczynski0_g0"]), 3),
            "key_param_1": f"u0_p2={row['paczynski2_u0']:.4f}; tE_p2={row['paczynski2_te']:.1f}d; fs_G={row['paczynski1_fs_g']:.3f}",
            "key_param_2": f"thE={row['paczynski3_einstein_radius']:+.3f}+-{row['paczynski3_einstein_radius_error']:.3f}mas (SNR={row['snr_thE']:+.1f}); piE={row['piE']:.3f}",
            "fit_failure_metric": f"p2_chi2_dof={row['paczynski2_chi2_dof']:.2f} ({row['paczynski2_chi2_dof']/med_chi2_p2:.0f}x med); p3_chi2_dof={row['paczynski3_chi2_dof']:.2f}",
            "implied_mass_Msun": round(float(row["M_lens_Msun"]), 3) if np.isfinite(row["M_lens_Msun"]) else np.nan,
            "priority_score": 0.0,  # assigned below
            "physical_rationale": rationale,
            "round2_datalink_test": test_plan,
        })

    # --- ML Tier 1: Joint Photometric + Astrometric Structured PSPL Failure (physical thE, bright) ---
    tier1 = ml[
        ml["has_astro"]
        & (ml["paczynski0_g0"] < 18.0)
        & (ml["paczynski2_chi2_dof"] > 1.2)
        & (ml["paczynski3_einstein_radius"].abs() < 10.0)
        & (ml["paczynski3_einstein_radius"].abs() > 0.3)
        & (ml["mu_rel_mas_yr"].abs() < 30.0)
    ].sort_values("paczynski2_chi2_dof", ascending=False)

    # Select top 4 non-trivial joint failures
    picked_ids = set()
    for _, r in tier1.iterrows():
        sid = int(r["source_id"])
        if sid in picked_ids:
            continue
        if len(picked_ids) < 4:
            if sid == 2032454944878107008:
                rat = "Extreme joint PSPL failure (p2=83.2, p3=65.1) on bright G=15.6, long tE=276.5d, deep u0=-0.046 event with fs_G=0.468 and 25.6-sigma thE=1.77 mas. Prime caustic-ring vs binary-lens test."
            elif sid == 4042928139682133120:
                rat = "Deep piercing u0=-0.088, long tE=107.9d event with BOTH strong photometric failure (p2=10.16) AND -7.8-sigma NEGATIVE astrometric thE=-2.50 mas (p3=61.6). Tests fold-caustic centroid inversion."
            elif sid == 4065785955602043264:
                rat = "Severe photometric PSPL failure (p2=74.5) on long tE=127.1d event (u0_p0=0.076) with negative thE=-0.64 mas (-2.7-sigma) and clean p3=3.1. Tests M-shaped central-dip vs binary caustic."
            else:
                rat = f"Joint photometric (p2={r['paczynski2_chi2_dof']:.2f}) & astrometric (p3={r['paczynski3_chi2_dof']:.2f}) excess on physical thE={r['paczynski3_einstein_radius']:+.2f} mas (M~{r['M_lens_Msun']:.2f} Msun)."
            add_ml_candidate(
                r, "ML_JOINT_PSPL_FAILURE", rat,
                "Fetch EPOCH_PHOTOMETRY + EPOCH_ASTROMETRY: fit Thin/Gaussian Q-shell vs binary-lens vs FSPL; test symmetry of peaks & centroid jump at caustic."
            )
            picked_ids.add(sid)

    # Also ensure 4055680099471023616 (mass-gap M=2.75 Msun with joint p2=1.74, p3=4.58) is included!
    for sid_must, cat_must, rat_must, plan_must in [
        (
            4055680099471023616,
            "ML_MASSGAP_JOINT_EXCESS",
            "Mass-gap dark lens candidate (M=2.75 Msun, tE=118.9d, unblended fs=1.00, 7.1-sigma thE=1.58 mas) with simultaneous photometric (p2=1.74, 15x med) and astrometric (p3=4.58) residuals.",
            "Fetch EPOCH_PHOTOMETRY + EPOCH_ASTROMETRY: measure exact 2D centroid loop vs PSPL and test finite-shell xi ~ 0.3-1.2."
        ),
        (
            6059400613544951552,
            "ML_ACHROMATIC_50PCT_BLEND_TEST",
            "Ultra-bright (G=13.61) 47.8-sigma astrometric event (thE=1.99 mas) with ACHROMATIC fs~0.54 (G=0.550, BP=0.530, RP=0.553) and moderate astrometric shape excess (p3=3.40). Direct test of exterior hollow-shell fs=0.5 degeneracy vs real twin blend!",
            "Fetch EPOCH_ASTROMETRY + EPOCH_PHOTOMETRY: test whether centroid shift exceeds blended-PSPL bound and fails to turn over at u=sqrt(2)."
        ),
        (
            4050302358026285312,
            "ML_NEGATIVE_THE_ANOMALY",
            "Bright (G=14.52), unblended (fs=1.00), photometrically clean (p2=0.23) event showing -24.1-sigma NEGATIVE astrometric thE=-1.27 mas and structured p3=17.34. Tests parallax-sign flip vs luminous-lens/inverted centroid.",
            "Fetch EPOCH_ASTROMETRY: reconstruct 2D sky-plane centroid loop; check alignment with pi_E vector and test sign-reversing caustic snap."
        ),
        (
            4053164279372999680,
            "ML_DEEP_U0_ASTRO_EXCESS",
            "Bright (G=15.71), unblended (fs=1.00), deep-impact (u0=-0.092), long (tE=103.7d) event with 21.3-sigma thE=2.11 mas, elevated photometry (p2=0.85, 7x med) and strong astrometric excess (p3=34.6).",
            "Fetch EPOCH_ASTROMETRY + EPOCH_PHOTOMETRY: inspect peak for twin-horn/central-plateau structure and Z-shaped centroid cliff."
        ),
        (
            6028496189222706432,
            "ML_EXTREME_ASTRO_RESIDUAL",
            "Bright (G=15.03), high-SNR (68.2-sigma, thE=5.31 mas) event with elevated photometry (p2=1.32, 11x med) and extreme astrometric excess (p3=543.0). High-priority test of extended lens vs binary source/lens.",
            "Fetch EPOCH_ASTROMETRY + EPOCH_PHOTOMETRY: separate orbital binary-source motion from single-epoch lensing centroid excursion."
        ),
        (
            4511290951726598656,
            "ML_ISOLATED_BH_CONTROL",
            "Clean high-mass dark lens (M=6.07 Msun, tE=104.3d, fs=1.00, 13.1-sigma thE=4.71 mas, clean p2=0.12 & p3=1.15). Benchmark isolated-BH control to place upper limit on shell radius xi = R_s / R_E.",
            "Fetch EPOCH_ASTROMETRY + EPOCH_PHOTOMETRY: derive 95% CL upper bound on hollow-shell radius R_s for an isolated ~6 Msun dark object."
        ),
    ]:
        if sid_must not in picked_ids:
            r = ml[ml["source_id"] == sid_must].iloc[0]
            add_ml_candidate(r, cat_must, rat_must, plan_must)
            picked_ids.add(sid_must)

    # --- Derived quantities for BhTwoBodyOrbit ---
    bh["P_yr"] = bh["period"] / 365.25
    bh["m2_use"] = bh["m2"].fillna(bh["m2_lower"])
    bh["m1_use"] = bh["m1"].fillna(1.0)
    bh["a_rel_AU"] = ((bh["m1_use"] + bh["m2_use"]) * bh["P_yr"] ** 2) ** (1.0 / 3.0)
    bh["r_peri_AU"] = bh["a_rel_AU"] * (1.0 - bh["eccentricity"])
    bh["r_apo_AU"] = bh["a_rel_AU"] * (1.0 + bh["eccentricity"])
    # GR precession over Gaia DR4 66-month (5.5 yr) baseline
    bh["domega_GR_rad_orbit"] = (
        6.0 * math.pi * GM_SUN_OVER_C2_AU * (bh["m1_use"] + bh["m2_use"])
        / (bh["a_rel_AU"] * (1.0 - bh["eccentricity"] ** 2))
    )
    bh["domega_GR_5p5yr_arcsec"] = bh["domega_GR_rad_orbit"] * (5.5 / bh["P_yr"]) * ARCSEC_PER_RAD
    # Astrometric shift amplitude from GR precession over 5.5 yr: delta_theta ~ a1_mas * e * domega_5p5yr_rad
    bh["a1_mas"] = bh["semi_major_axis"]  # primary photocentre semi-major axis in mas
    bh["astro_GR_5p5yr_uas"] = (
        bh["a1_mas"] * bh["eccentricity"] * (bh["domega_GR_rad_orbit"] * (5.5 / bh["P_yr"])) * 1000.0
    )

    bh12 = bh[bh["confidence_level"].isin([1, 2])].copy()
    print(f"BhTwoBodyOrbit: N={len(bh)}, Conf 1+2={len(bh12)}, max GR astrometric shift (5.5yr) among Conf 1+2 = "
          f"{bh12['astro_GR_5p5yr_uas'].max():.4f} uas (median={bh12['astro_GR_5p5yr_uas'].median():.5f} uas)")

    # Select top 5 BH two-body anomalies (tightest periastron, mass-gap, highest gof/tuwe/jitter)
    bh_picks = [
        (
            "Gaia-BHOI-027",
            "BH_EXTREME_PERIASTRON_MASSGAP",
            "Extreme eccentricity e=0.9895 plunges companion star to r_peri=0.019 AU (4.1 R_sun!) around a mass-gap dark object (m2=3.65 Msun), with gof=3.39 and negative fluxratio=-0.23. Sharpest probe of R_s < 0.02 AU!",
            "Fetch EPOCH_ASTROMETRY + RV: test periastron passage for non-Keplerian retrograde kick (Delta_omega_shell ~ -18 deg/orbit at 1% penetration) or self-lensing flare."
        ),
        (
            "Gaia-BHOI-111",
            "BH_HIGH_GOF_ECCENTRIC",
            "Highest Keplerian fit failure among high-eccentricity Conf 1/2 orbits (e=0.806, r_peri=1.08 AU, gof=18.86, tuwe=1.137, jitter=0.072 mas, m2_lower=8.89 Msun). Tests extended-halo penetration vs hierarchical triple.",
            "Fetch EPOCH_ASTROMETRY: inspect residuals phased to periastron passage; distinguish secular apsidal drift from inner-binary perturbation."
        ),
        (
            "Gaia-BHOI-021",
            "BH_WD_HIGH_JITTER",
            "Conf-1 White Dwarf orbiting a 10.24 Msun dark companion (P=172.8d, r_peri=1.29 AU) with the HIGHEST astrometric_jitter (0.307 mas) among all Conf-1 BHs and gof=3.44.",
            "Fetch EPOCH_ASTROMETRY: test whether 0.31 mas excess jitter is phase-locked to orbital phase (extended halo / apsidal precession) or calibration noise."
        ),
        (
            "Gaia-BHOI-123",
            "BH_MASSGAP_TIGHT_ECC",
            "Lower mass-gap dark companion (m2=4.46 Msun, Conf 2) on a tight eccentric orbit (P=125.1d, e=0.712, r_peri=0.255 AU, ~16 orbits in DR4) with jitter=0.042 mas and gof=1.74.",
            "Fetch EPOCH_ASTROMETRY: 16 complete orbits allow direct measurement of d(omega)/dt down to ~0.3 deg/yr, tightly constraining penetrating dark shells."
        ),
        (
            "Gaia-BHOI-085",
            "BH_MAX_TUWE_NONKEPLERIAN",
            "Conf-2 dark companion (m2=8.32 Msun, P=1031d, e=0.328, r_peri=3.14 AU) with the HIGHEST tuwe (1.268) in the entire BH catalog, gof=10.24, and jitter=0.060 mas.",
            "Fetch EPOCH_ASTROMETRY: test whether high TUWE/GOF arises from non-Keplerian extended-mass potential, flux-ratio blending, or tertiary companion."
        ),
    ]

    for bhid, cat_code, rat, plan in bh_picks:
        r = bh[bh["gaia_black_hole_candidate_id"] == bhid].iloc[0]
        name = r["gaia_black_hole_name"] if pd.notna(r["gaia_black_hole_name"]) else bhid
        m2_str = f"{r['m2']:.2f}" if pd.notna(r["m2"]) else f">{r['m2_lower']:.2f}"
        shortlist_rows.append({
            "catalog": "BhTwoBodyOrbit",
            "target_name": str(name),
            "source_id": int(r["source_id"]),
            "anomaly_category": cat_code,
            "G_mag": round(float(r["phot_g_mean_mag"]), 3),
            "key_param_1": f"P={r['period']:.1f}d; e={r['eccentricity']:.4f}; r_peri={r['r_peri_AU']:.3f}AU",
            "key_param_2": f"m1={r['m1']:.2f}Msun; m2={m2_str}Msun; conf={int(r['confidence_level'])}; GR_5.5yr={r['astro_GR_5p5yr_uas']:.4f}uas",
            "fit_failure_metric": f"gof={r['gof']:.2f}; jitter={r['astrometric_jitter']:.3f}mas; tuwe={r['tuwe']:.3f}" if pd.notna(r["tuwe"]) else f"gof={r['gof']:.2f}; jitter={r['astrometric_jitter']:.3f}mas",
            "implied_mass_Msun": round(float(r["m2_use"]), 3) if pd.notna(r["m2_use"]) else np.nan,
            "priority_score": 0.0,
            "physical_rationale": rat,
            "round2_datalink_test": plan,
        })

    shortlist = pd.DataFrame(shortlist_rows)
    # Assign explicit deterministic rank priority scores (100 down to 72) reflecting discovery leverage
    score_map = {
        2032454944878107008: 98.5,
        4042928139682133120: 96.0,
        6059400613544951552: 94.5,
        4050302358026285312: 92.0,
        4053164279372999680: 90.0,
        4055680099471023616: 88.5,
        4065785955602043264: 86.0,
        6028496189222706432: 84.5,
        1375023957225438976: 93.5,  # Gaia-BHOI-027
        5876932703214903296: 87.5,  # Gaia-BHOI-111
        4967649197068254080: 85.0,  # Gaia-BH21
        6907829587034411520: 83.0,  # Gaia-BHOI-123
        5241913370370766848: 81.0,  # Gaia-BHOI-085
        4511290951726598656: 78.0,  # Isolated BH control
    }
    shortlist["priority_score"] = shortlist["source_id"].map(lambda s: score_map.get(int(s), 80.0))
    shortlist = shortlist.sort_values("priority_score", ascending=False).reset_index(drop=True)
    shortlist.insert(0, "rank", np.arange(1, len(shortlist) + 1))

    out_csv = OUT_DIR / "candidate_shortlist.csv"
    shortlist.to_csv(out_csv, index=False)
    print(f"\nWrote {len(shortlist)} ranked Round-2 candidates to {out_csv}")
    print(shortlist[["rank", "catalog", "target_name", "source_id", "anomaly_category", "G_mag", "priority_score"]].to_string(index=False))

    catalog_stats = {
        "ml_total": int(len(ml)),
        "ml_valid_astro": n_astro_valid,
        "ml_median_p2_chi2_dof": med_chi2_p2,
        "ml_median_p3_chi2_dof": med_chi2_p3,
        "ml_neg_thE_count": n_neg_thE,
        "ml_flag_negative_count": n_flag_neg,
        "bh_total": int(len(bh)),
        "bh_conf12_count": int(len(bh12)),
        "bh_conf12_max_GR_astro_5p5yr_uas": float(bh12["astro_GR_5p5yr_uas"].max()),
        "bh_conf12_median_GR_astro_5p5yr_uas": float(bh12["astro_GR_5p5yr_uas"].median()),
        "bh_conf12_min_r_peri_AU": float(bh12["r_peri_AU"].min()),
        "shortlist_count": int(len(shortlist)),
    }
    return ml, bh, shortlist, catalog_stats


# =============================================================================
# 8. PUBLICATION-QUALITY DIAGNOSTIC FIGURES
# =============================================================================

def make_figures(ml, bh, shortlist):
    print("\nGenerating diagnostic figures...")
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # --- Figure 1: A(u) and delta_theta(u) across xi = {0.3, 0.7, 0.85, 1.0, 1.5, 2.5} ---
    xi_panels = [0.3, 0.7, 0.85, 1.0, 1.5, 2.5]
    fig, axes = plt.subplots(2, 6, figsize=(21, 7.2), sharex=True)
    u_plot = np.linspace(0.015, 3.0, 900)
    A_pspl = pspl_A(u_plot)
    dth_pspl = pspl_dtheta(u_plot)
    A_fspl, dth_fspl = fspl_A_and_dtheta(u_plot, rho_star=0.35, n_gl=96)

    for j, xi in enumerate(xi_panels):
        sh_thin = ThinHollowShell(xi)
        sh_gauss = GaussianQShell(xi, delta=0.05, n_grid=2000)
        bs = SolidGaussianBosonStar(xi)

        A_t, d_t, n_t, _, _ = sh_thin.observables_exact(u_plot)
        A_g, d_g, _, _, _ = sh_gauss.observables(u_plot, x_scan=sh_gauss.build_dense_x_scan(3.5))
        A_b, d_b, _, _, _ = bs.observables(u_plot, x_scan=np.linspace(-6.0, 6.0, 20001))

        axA = axes[0, j]
        axD = axes[1, j]

        axA.plot(u_plot, A_pspl, "k--", lw=1.2, alpha=0.6, label="PSPL")
        axA.plot(u_plot, A_fspl, color="gray", ls=":", lw=1.3, label=r"FSPL ($\rho_*=0.35$)")
        axA.plot(u_plot, A_b, color="#2ca02c", lw=1.5, alpha=0.85, label="Solid Boson Star")
        axA.plot(u_plot, A_t, color="#1f77b4", lw=1.7, label=r"Thin Hollow Shell ($\delta=0$)")
        axA.plot(u_plot, A_g, color="#d62728", lw=1.5, alpha=0.9, label=r"Q-Shell ($\delta=0.05$)")
        axA.set_ylim(0.95, 10.0)
        axA.set_yscale("log")
        caust = sh_thin.exact_caustics()
        if caust["u_r"] is not None:
            axA.axvline(caust["u_r"], color="#1f77b4", ls="-.", lw=0.8, alpha=0.6)
            axD.axvline(caust["u_r"], color="#1f77b4", ls="-.", lw=0.8, alpha=0.6)
        if caust["u_limb_abs"] < 3.0 and caust["u_limb_abs"] > 1e-3:
            axA.axvline(caust["u_limb_abs"], color="#d62728", ls=":", lw=0.9, alpha=0.6)
            axD.axvline(caust["u_limb_abs"], color="#d62728", ls=":", lw=0.9, alpha=0.6)
        max_n = int(np.max(n_t))
        axA.set_title(rf"$\xi = R_s/R_E = {xi}$ (max {max_n} img)")
        if j == 0:
            axA.set_ylabel(r"Magnification $A(u)$")
            axD.set_ylabel(r"Astrometric Shift $\delta\theta(u)/\theta_E$")

        axD.plot(u_plot, dth_pspl, "k--", lw=1.2, alpha=0.6)
        axD.plot(u_plot, dth_fspl, color="gray", ls=":", lw=1.3)
        axD.plot(u_plot, d_b, color="#2ca02c", lw=1.5, alpha=0.85)
        axD.plot(u_plot, d_t, color="#1f77b4", lw=1.7)
        axD.plot(u_plot, d_g, color="#d62728", lw=1.5, alpha=0.9)
        axD.axhline(0.0, color="k", lw=0.6, alpha=0.4)
        axD.axhline(1.0 / (2.0 * math.sqrt(2.0)), color="k", ls=":", lw=0.7, alpha=0.4)
        axD.set_ylim(-1.6, 1.05)
        axD.set_xlabel(r"Source Impact $u = \beta/\theta_E$")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", ncol=5, frameon=True, bbox_to_anchor=(0.5, 0.995))
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    fig.savefig(OUT_DIR / "fig1_hollow_shell_lensing.png", dpi=160)
    plt.close(fig)

    # --- Figure 2: Joint Smoking Gun in (A(t), delta_theta_2D(t)) and (A-1, delta_theta) phase space ---
    fig, axes = plt.subplots(2, 3, figsize=(16, 9.2))
    tau = np.linspace(-3.0, 3.0, 1001)

    # Case 1: Diffuse Q-shell caustic crossing (xi=1.5, delta=0.04, u0=0.25) -> M-shaped light curve + Z-cliff loop
    sh_diff = GaussianQShell(1.5, delta=0.04, n_grid=2400)
    bs_diff = SolidGaussianBosonStar(1.5)
    u0_1 = 0.25
    u_1 = np.hypot(u0_1, tau)
    A_q1, d_q1, _, _, _ = sh_diff.observables(u_1, x_scan=sh_diff.build_dense_x_scan(4.0))
    A_b1, d_b1, _, _, _ = bs_diff.observables(u_1, x_scan=np.linspace(-6, 6, 20001))
    A_p1, d_p1 = pspl_A(u_1), pspl_dtheta(u_1)

    axes[0, 0].plot(tau, A_p1, "k--", lw=1.2, label="PSPL")
    axes[0, 0].plot(tau, A_b1, color="#2ca02c", lw=1.6, label="Solid Boson Star")
    axes[0, 0].plot(tau, A_q1, color="#d62728", lw=1.8, label=r"Q-Shell ($\xi=1.5, \delta=0.04$)")
    axes[0, 0].set_ylim(0.95, 6.5)
    axes[0, 0].set_title(r"Diffuse Shell Crossing ($\xi=1.5, u_0=0.25$): M-Curve")
    axes[0, 0].set_xlabel(r"$(t - t_0)/t_E$")
    axes[0, 0].set_ylabel(r"Magnification $A(t)$")
    axes[0, 0].legend(fontsize=8)

    # 2D centroid loop (dth_parallel, dth_perp)
    for A_c, d_c, col, ls, lbl in [
        (A_p1, d_p1, "k", "--", "PSPL"),
        (A_b1, d_b1, "#2ca02c", "-", "Solid BS"),
        (A_q1, d_q1, "#d62728", "-", "Q-Shell"),
    ]:
        dx = d_c * (tau / u_1)
        dy = d_c * (u0_1 / u_1)
        axes[1, 0].plot(dx, dy, color=col, ls=ls, lw=1.6, label=lbl)
    axes[1, 0].set_title("2D Astrometric Loop: Z-Cliff + Hyper-Shift")
    axes[1, 0].set_xlabel(r"$\delta\theta_\parallel / \theta_E$")
    axes[1, 0].set_ylabel(r"$\delta\theta_\perp / \theta_E$")
    axes[1, 0].set_aspect("equal", "box")
    axes[1, 0].legend(fontsize=8)

    # Case 2: Compact Q-shell caustic crossing (xi=0.7, delta=0.03, u0=0.45) -> Sign-reversing astrometric snap!
    sh_comp = GaussianQShell(0.7, delta=0.03, n_grid=2400)
    u0_2 = 0.45
    u_2 = np.hypot(u0_2, tau)
    A_q2, d_q2, _, _, _ = sh_comp.observables(u_2, x_scan=sh_comp.build_dense_x_scan(4.0))
    A_p2, d_p2 = pspl_A(u_2), pspl_dtheta(u_2)

    axes[0, 1].plot(tau, A_p2, "k--", lw=1.2, label="PSPL")
    axes[0, 1].plot(tau, A_q2, color="#1f77b4", lw=1.7, label=r"Q-Shell ($\xi=0.7, \delta=0.03$)")
    axes[0, 1].set_ylim(0.95, 8.0)
    axes[0, 1].set_title(r"Compact Shell ($\xi=0.7, u_0=0.45$): Limb Caustic")
    axes[0, 1].set_xlabel(r"$(t - t_0)/t_E$")
    axes[0, 1].set_ylabel(r"Magnification $A(t)$")
    axes[0, 1].legend(fontsize=8)

    for d_c, col, ls, lbl in [(d_p2, "k", "--", "PSPL"), (d_q2, "#1f77b4", "-", "Q-Shell (sign-flip snap!)")]:
        dx = d_c * (tau / u_2)
        dy = d_c * (u0_2 / u_2)
        axes[1, 1].plot(dx, dy, color=col, ls=ls, lw=1.6, label=lbl)
    axes[1, 1].axhline(0, color="k", lw=0.6, alpha=0.4)
    axes[1, 1].axvline(0, color="k", lw=0.6, alpha=0.4)
    axes[1, 1].set_title("2D Loop: Sign-Reversing Centroid Snap")
    axes[1, 1].set_xlabel(r"$\delta\theta_\parallel / \theta_E$")
    axes[1, 1].set_ylabel(r"$\delta\theta_\perp / \theta_E$")
    axes[1, 1].set_aspect("equal", "box")
    axes[1, 1].legend(fontsize=8)

    # Case 3: SMOKING-GUN PHASE PORTRAIT: delta_theta(u) vs (A(u) - 1) !!
    u_ph = np.geomspace(0.05, 5.0, 800)
    A_ps_ph = pspl_A(u_ph)
    d_ps_ph = pspl_dtheta(u_ph)
    # 50%-blended PSPL (identical photometry to exterior hollow shell!)
    A_bl50 = 1.0 + 0.5 * (A_ps_ph - 1.0)
    d_bl50 = (0.5 * A_ps_ph / A_bl50) * d_ps_ph
    # Exterior hollow shell (xi=1.0, u > 0.305)
    u_ext = np.geomspace(0.32, 5.0, 400)
    A_sh_ext = pspl_single_ext_A(u_ext)
    d_sh_ext = pspl_single_ext_dtheta(u_ext)
    # Diffuse Q-shell full track (xi=1.5, delta=0.04)
    A_qd_ph, d_qd_ph, _, _, _ = sh_diff.observables(u_ph, x_scan=sh_diff.build_dense_x_scan(6.0))
    # Solid Boson Star (xi=1.5)
    A_bs_ph, d_bs_ph, _, _, _ = bs_diff.observables(u_ph, x_scan=np.linspace(-8, 8, 20001))

    axes[0, 2].plot(A_ps_ph - 1.0, d_ps_ph, "k--", lw=1.6, label="Unblended PSPL")
    axes[0, 2].plot(A_bl50 - 1.0, d_bl50, color="purple", ls="-.", lw=1.6, label=r"Blended PSPL ($f_s=0.5$)")
    axes[0, 2].plot(A_sh_ext - 1.0, d_sh_ext, color="#ff7f0e", lw=2.4, label="Hollow Shell Exterior (exact)")
    axes[0, 2].plot(A_bs_ph - 1.0, d_bs_ph, color="#2ca02c", lw=1.5, label=r"Solid BS ($\xi=1.5$)")
    axes[0, 2].plot(A_qd_ph - 1.0, d_qd_ph, color="#d62728", lw=1.3, alpha=0.85, label=r"Q-Shell ($\xi=1.5, \delta=0.04$)")
    axes[0, 2].axhline(1.0 / (2.0 * math.sqrt(2.0)), color="k", ls=":", lw=0.9, label=r"PSPL ceiling $1/(2\sqrt{2})$")
    axes[0, 2].set_xscale("log")
    axes[0, 2].set_xlim(1e-3, 10.0)
    axes[0, 2].set_ylim(0.0, 0.95)
    axes[0, 2].set_xlabel(r"Photometric Excess $A(u) - 1$")
    axes[0, 2].set_ylabel(r"Astrometric Shift $\delta\theta(u) / \theta_E$")
    axes[0, 2].set_title(r"Joint $(A-1,\; \delta\theta)$ Smoking-Gun Phase Plane")
    axes[0, 2].legend(fontsize=7.5, loc="upper left")

    # Panel (1,2): Penetrating hollow-shell precession vs GR precession
    eps_grid = np.geomspace(1e-4, 0.5, 300)
    for e_val, col in [(0.3, "#1f77b4"), (0.5, "#d62728"), (0.85, "#2ca02c")]:
        a_val = 1.0
        r_p = a_val * (1.0 - e_val)
        dom_deg = [abs(math.degrees(exact_shell_precession_rad(a_val, e_val, r_p * (1.0 + ep)))) for ep in eps_grid]
        axes[1, 2].loglog(eps_grid, dom_deg, color=col, lw=1.8, label=rf"$e = {e_val}$")
    axes[1, 2].axhline(0.32 / 3600.0, color="k", ls="--", lw=1.1, label=r"Gaia-BH1 GR ($\sim 10^{-4}$ deg/orb)")
    axes[1, 2].set_xlabel(r"Penetration Depth $\epsilon = (R_s - r_{\rm peri})/r_{\rm peri}$")
    axes[1, 2].set_ylabel(r"$|\Delta\omega_{\rm shell}|$ [deg / orbit] (retrograde)")
    axes[1, 2].set_title(r"Shell Penetration Precession ($\propto -\sqrt{\epsilon}$) vs GR")
    axes[1, 2].legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig2_joint_smoking_gun.png", dpi=160)
    plt.close(fig)

    # --- Figure 3: Gaia DR4 Catalog Screening Plots ---
    fig, axes = plt.subplots(1, 2, figsize=(14, 5.5))

    # Left: VariMicrolensing p2_chi2_dof vs p3_chi2_dof (colored by SNR_thE sign)
    ml_v = ml[ml["has_astro"]].copy()
    pos_m = ml_v["paczynski3_einstein_radius"] >= 0
    neg_m = ml_v["paczynski3_einstein_radius"] < 0
    axes[0].scatter(ml_v.loc[pos_m, "paczynski2_chi2_dof"], ml_v.loc[pos_m, "paczynski3_chi2_dof"],
                    s=12, alpha=0.4, color="#1f77b4", label=r"$\hat{\theta}_E \geq 0$")
    axes[0].scatter(ml_v.loc[neg_m, "paczynski2_chi2_dof"], ml_v.loc[neg_m, "paczynski3_chi2_dof"],
                    s=14, alpha=0.5, color="#d62728", marker="x", label=r"$\hat{\theta}_E < 0$")
    sl_ml = shortlist[shortlist["catalog"] == "VariMicrolensing"]
    sl_ml_rows = ml_v[ml_v["source_id"].isin(sl_ml["source_id"])]
    axes[0].scatter(sl_ml_rows["paczynski2_chi2_dof"], sl_ml_rows["paczynski3_chi2_dof"],
                    s=90, facecolors="none", edgecolors="gold", lw=2.0, zorder=5, label="Round-2 Shortlist (10)")
    axes[0].set_xscale("log")
    axes[0].set_yscale("log")
    axes[0].set_xlabel(r"Photometric `paczynski2_chi2_dof` (blended+parallax PSPL)")
    axes[0].set_ylabel(r"Astrometric `paczynski3_chi2_dof`")
    axes[0].set_title(f"Gaia DR4 VariMicrolensing Screen (N={len(ml_v)} valid astrometry)")
    axes[0].legend(fontsize=8)

    # Right: BhTwoBodyOrbit r_peri_AU vs gof (Conf 1 & 2)
    bh12 = bh[bh["confidence_level"].isin([1, 2])].copy()
    bh12["gof_pos"] = np.maximum(bh12["gof"], 0.1)
    c1 = bh12["confidence_level"] == 1
    c2 = bh12["confidence_level"] == 2
    axes[1].scatter(bh12.loc[c1, "r_peri_AU"], bh12.loc[c1, "gof_pos"], s=35, color="#1f77b4", label="Conf 1 (confirmed/gold)")
    axes[1].scatter(bh12.loc[c2, "r_peri_AU"], bh12.loc[c2, "gof_pos"], s=35, color="#ff7f0e", marker="^", label="Conf 2 (candidate)")
    sl_bh = shortlist[shortlist["catalog"] == "BhTwoBodyOrbit"]
    sl_bh_rows = bh12[bh12["source_id"].isin(sl_bh["source_id"])]
    axes[1].scatter(sl_bh_rows["r_peri_AU"], sl_bh_rows["gof_pos"],
                    s=110, facecolors="none", edgecolors="red", lw=2.0, zorder=5, label="Round-2 Shortlist (5)")
    for _, rr in sl_bh_rows.iterrows():
        lbl = rr["gaia_black_hole_name"] if pd.notna(rr["gaia_black_hole_name"]) else rr["gaia_black_hole_candidate_id"]
        axes[1].annotate(lbl, (rr["r_peri_AU"], rr["gof_pos"]), xytext=(5, 4), textcoords="offset points", fontsize=8)
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_xlabel(r"Periastron Separation $r_{\rm peri} = a(1-e)$ [AU]")
    axes[1].set_ylabel(r"Keplerian Orbit `gof` (clamped $\geq 0.1$)")
    axes[1].set_title(f"Gaia DR4 BhTwoBodyOrbit Screen (Conf 1+2, N={len(bh12)})")
    axes[1].legend(fontsize=8)

    fig.tight_layout()
    fig.savefig(OUT_DIR / "fig3_gaia_dr4_screen.png", dpi=160)
    plt.close(fig)
    print("Figures saved to", OUT_DIR)


# =============================================================================
# MAIN
# =============================================================================

if __name__ == "__main__":
    audit_results = run_pre_audit_suite()
    ml_df, bh_df, shortlist_df, cat_stats = screen_gaia_dr4_catalogs()
    make_figures(ml_df, bh_df, shortlist_df)

    full_out = {
        "audit": audit_results,
        "catalog_stats": cat_stats,
        "shortlist_source_ids": [int(s) for s in shortlist_df["source_id"].tolist()],
    }
    json_path = OUT_DIR / "numerical_audit_results.json"
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(full_out, f, indent=2)
    print(f"\nSaved complete numerical audit log to {json_path}")
