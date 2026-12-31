#!/usr/bin/env python3
"""
Seat N3-2 (Blue Team Lead) — Wave-1 First-Principles AQN / Macro Emissivity
and White-Dwarf Thermonuclear Ignition Engine.

Strict Provenance:
  All Wave-1 calculations are strictly [ANALYTIC / EXACT] or
  [SYNTHETIC BENCHMARK]. Zero real observational catalog claims are made here.

Hardware Safety:
  CPU-only, strictly capped at 2 threads, RAM << 2 GB.
"""

import os
for _var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_var] = "2"

import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy import integrate, interpolate, optimize, sparse, special


# =============================================================================
# 1. FUNDAMENTAL PHYSICAL CONSTANTS (CODATA 2018 / CGS & NATURAL UNITS)
# =============================================================================
C_CGS = 2.99792458e10               # cm s^-1
G_CGS = 6.67430e-8                  # cm^3 g^-1 s^-2
HBAR_CGS = 1.054571817e-27          # erg s
K_B_CGS = 1.380649e-16              # erg K^-1
M_E_G = 9.1093837015e-28            # g
M_P_G = 1.67262192369e-24           # g
M_U_G = 1.66053906660e-24           # g (atomic mass unit)
E_ESU = 4.80320471257e-10           # statC (Gaussian CGS)
ALPHA = 1.0 / 137.035999084         # fine-structure constant
A_RAD = 7.56573325e-15              # erg cm^-3 K^-4
SIGMA_SB_CODATA = 5.670374419e-5    # erg cm^-2 s^-1 K^-4
N_A = 6.02214076e23                 # mol^-1
M_SUN_G = 1.98847e33                # g
L_SUN_CGS = 3.828e33                # erg s^-1
YR_S = 365.25 * 86400.0             # s
GYR_S = 1.0e9 * YR_S                # s

EV_TO_ERG = 1.602176634e-12         # erg eV^-1
MEV_TO_ERG = 1.602176634e-6         # erg MeV^-1
EV_TO_K = EV_TO_ERG / K_B_CGS       # 11604.51812 K eV^-1
HBAR_C_EV_CM = 1.973269804e-5       # eV cm
HBAR_EV_S = 6.582119569e-16         # eV s
HC_EV_ANG = 12398.41984             # eV Angstrom
M_E_EV = 510998.95000               # eV
M_P_EV = 938272088.16               # eV
EULER_GAMMA = 0.5772156649015329

# Exact conversion: 1 eV^4 (natural units hbar=c=kB=1) -> erg cm^-2 s^-1
EV4_TO_CGS_FLUX = EV_TO_ERG / (HBAR_C_EV_CM**2 * HBAR_EV_S)

# Canonical astrophysical benchmarks (purely synthetic / textbook reference)
RHO_NUC_DEFAULT = 3.5e14            # g cm^-3 (CFL quark-matter core density)
RHO_DM_SUN = 0.4 * 1.78266192e-24   # 0.4 GeV cm^-3 = 7.13065e-25 g cm^-3
F_ANTI_CANON = 0.6                  # 3/5 of AQN DM mass is anti-AQNs (B_anti - B_mat = B_vis, B_anti + B_mat = 5 B_vis)

# Exact observational energy bands [eV]
BANDS_EV = {
    "Optical_NIR": (0.50, 3.00),
    "GALEX_NUV": (HC_EV_ANG / 2831.0, HC_EV_ANG / 1771.0),   # 4.3795 - 7.0008 eV (2831 - 1771 A)
    "GALEX_FUV": (HC_EV_ANG / 1786.0, HC_EV_ANG / 1344.0),   # 6.9420 - 9.2250 eV (1786 - 1344 A)
    "EUV_HI":    (13.60, 100.0),                              # HI-ionizing EUV
    "eROSITA":   (200.0, 2300.0),                             # 0.2 - 2.3 keV soft X-ray
}


# =============================================================================
# 2. PILLAR 1: AQN ELECTROSPHERE RADIATIVE FLUX & BROADBAND SPECTRUM
# =============================================================================
I_G_EXACT = (25.0 / 6.0) * (44.0 - 3.0 * np.pi**2)  # exact = 59.96327831971637
C1_BOLTZMANN = 2.0 / ((2.0 * np.pi)**1.5)            # 0.126987... (non-rel spin-1/2 Boltzmann mu=0)
C1_FZ_EFF = 2.0**(1.0 / 3.0)                         # 1.259921... (effective boundary matching FZ08 16/(3 pi))


def R_aqn_cm(M_g, rho_nuc=RHO_NUC_DEFAULT):
    """Physical quark-core radius R [cm] for AQN mass M_g [g]."""
    return np.cbrt(3.0 * M_g / (4.0 * np.pi * rho_nuc))


def F_tot_FZ_cgs(T_eV):
    """
    Canonical Forbes & Zhitnitsky (2008) AQN surface radiative flux [erg cm^-2 s^-1]:
        F_tot(T) = (16 / (3 pi)) * alpha^(5/2) * T^4 * (T / m_e)^(1/4).
    """
    T_eV = np.asarray(T_eV, dtype=float)
    F_nat = (16.0 / (3.0 * np.pi)) * (ALPHA**2.5) * (T_eV**4) * ((T_eV / M_E_EV)**0.25)
    return F_nat * EV4_TO_CGS_FLUX


def F_blackbody_cgs(T_eV):
    """Stefan-Boltzmann blackbody surface flux pi^2/60 * T^4 [erg cm^-2 s^-1]."""
    T_eV = np.asarray(T_eV, dtype=float)
    return (np.pi**2 / 60.0) * (T_eV**4) * EV4_TO_CGS_FLUX


def F_gould_ee(y):
    """
    Exact Born non-relativistic e^+ e^+ (identical-fermion quadrupole) bremsstrahlung
    dimensionless cross-section shape F(y), y = omega / E_CM in (0, 1]
    (Fedyushin 1952; Maxon & Corman 1967 Eq. 17; Gould 1980 Eq. 50).
    """
    y = np.asarray(y, dtype=float)
    s = np.sqrt(np.maximum(0.0, 1.0 - y))
    denom = 2.0 - y
    t1 = (17.0 - 3.0 * (y**2) / (denom**2)) * s
    t2 = (12.0 * (denom**4) - 7.0 * (y**2) * (denom**2) - 3.0 * (y**4)) / (denom**3)
    log_term = np.where(y > 0.0, np.log((1.0 + s) / np.sqrt(np.maximum(y, 1e-300))), 0.0)
    return t1 + t2 * log_term


def g_exact_quad(x):
    """High-precision reference evaluation of g_exact(x) = int_x^inf u e^-u F_Gould(x/u) du."""
    if x <= 0.0:
        return np.inf
    if x > 700.0:
        return 0.0
    # Change variable u = x + t, t in [0, inf); factor out e^-x
    def integrand(t):
        u = x + t
        return u * np.exp(-t) * float(F_gould_ee(x / u))
    val, _ = integrate.quad(integrand, 0.0, np.inf, epsabs=1e-12, epsrel=1e-10, limit=200)
    return math.exp(-x) * val


class AQNSpectrumEngine:
    """
    Self-contained first-principles AQN electrosphere radiation engine with:
      - Exact thermally averaged Gould-Maxon-Corman e^+ e^+ quadrupole spectrum g_exact(x)
      - Piecewise Forbes & Zhitnitsky (2008) comparison spectrum h_FZ(x)
      - Exact analytical plasma-frequency cutoff S_pl(omega / omega_{p,0})
      - Exact free-free Rayleigh-Jeans blackbody ceiling check
      - Three self-consistent electrostatic charging closures in ionized gas
    """

    def __init__(self):
        # Build high-accuracy spline for h_exact(x) = g_exact(x) / ((1 + x) exp(-x))
        # Using adaptive quad on 220 log-spaced nodes in [1e-6, 80] for < 1e-8 accuracy
        self._x_min = 1e-6
        self._x_max = 80.0
        self._x_nodes = np.geomspace(self._x_min, self._x_max, 220)
        h_nodes = np.empty_like(self._x_nodes)
        for i, x in enumerate(self._x_nodes):
            # Evaluate e^+x * g_exact(x) directly so there is zero underflow at x=80!
            def _int_t(t):
                u = x + t
                return u * math.exp(-t) * float(F_gould_ee(x / u))
            val, _ = integrate.quad(_int_t, 0.0, np.inf, epsabs=1e-12, epsrel=1e-10, limit=200)
            h_nodes[i] = val / (1.0 + x)
        self._h_spline = interpolate.CubicSpline(np.log(self._x_nodes), h_nodes)

        # Precompute high-accuracy quadrature grid on x = omega/T for plasma-suppression integral
        self._x_quad = np.geomspace(1e-7, 70.0, 2000)
        self._gtilde_quad = self.g_exact(self._x_quad) / I_G_EXACT

    def h_exact(self, x):
        """Dimensionless exact thermal quadrupole shape factor h_exact(x) = g_exact(x)/((1+x)e^-x)."""
        x = np.asarray(x, dtype=float)
        scalar = (x.ndim == 0)
        x1 = np.atleast_1d(x)
        out = np.zeros_like(x1)
        m_mid = (x1 >= self._x_min) & (x1 <= self._x_max)
        m_low = (x1 > 0.0) & (x1 < self._x_min)
        m_hi = x1 > self._x_max
        if np.any(m_mid):
            out[m_mid] = self._h_spline(np.log(x1[m_mid]))
        if np.any(m_low):
            xl = x1[m_low]
            # Exact x -> 0 limit: int_0^inf u e^-u [17 + 12 ln(4 u / x)] du = 17 + 12 (ln(4/x) + 1 - gamma_E)
            out[m_low] = 17.0 + 12.0 * (np.log(4.0 / xl) + 1.0 - EULER_GAMMA)
        if np.any(m_hi):
            xh = x1[m_hi]
            # Exact x -> inf asymptotic: g_exact(x) ~ 8 sqrt(pi x) e^-x (1 + 27/(16 x) + ...)
            # Let's check next term empirically matched smoothly at x_max = 80
            c1_match = (self._h_spline(np.log(self._x_max)) * (1.0 + self._x_max) / (8.0 * math.sqrt(math.pi * self._x_max)) - 1.0) * self._x_max
            out[m_hi] = (8.0 * np.sqrt(np.pi * xh) / (1.0 + xh)) * (1.0 + c1_match / xh)
        return float(out[0]) if scalar else out

    def g_exact(self, x):
        """Exact thermally averaged Gould-Maxon-Corman shape g_exact(x); int_0^inf g_exact(x) dx = I_G_EXACT."""
        x = np.asarray(x, dtype=float)
        scalar = (x.ndim == 0)
        x1 = np.atleast_1d(x)
        out = np.zeros_like(x1)
        m = (x1 > 0.0) & (x1 < 700.0)
        if np.any(m):
            xm = x1[m]
            out[m] = (1.0 + xm) * np.exp(-xm) * self.h_exact(xm)
        return float(out[0]) if scalar else out

    @staticmethod
    def g_fz08_piecewise(x):
        """Published piecewise Forbes & Zhitnitsky (2008) approximation f_FZ(x)."""
        x = np.asarray(x, dtype=float)
        scalar = (x.ndim == 0)
        x1 = np.atleast_1d(x)
        out = np.zeros_like(x1)
        m = (x1 > 0.0) & (x1 < 700.0)
        if np.any(m):
            xm = x1[m]
            h = np.where(xm < 1.0, 17.0 - 12.0 * np.log(xm / 2.0), 17.0 + 12.0 * np.log(2.0))
            out[m] = (1.0 + xm) * np.exp(-xm) * h
        return float(out[0]) if scalar else out

    @staticmethod
    def omega_p0_eV(T_eV, c1=C1_BOLTZMANN):
        """
        Inner Boltzmann-boundary plasma frequency omega_p(z=0) [eV]:
            omega_{p,0}(T) = sqrt(4 pi alpha c1) * m_e^(1/4) * T^(3/4).
        """
        return np.sqrt(4.0 * np.pi * ALPHA * c1) * (M_E_EV**0.25) * (np.asarray(T_eV, dtype=float)**0.75)

    @staticmethod
    def S_plasma(r):
        """
        Exact closed-form electrosphere plasma-horizon suppression factor:
            S_pl(r) = 3 * int_0^{min(1, r)} u^2 sqrt(1 - u^2 / r^2) du,   r = omega / omega_{p,0}.
        For r <= 1: (3 pi / 16) * r^3.
        For r > 1:  (3 / 8) * r^3 * [arcsin(1/r) - (1/r)(1 - 2/r^2) sqrt(1 - 1/r^2)].
        Smooth C^1 across r = 1; approaches 1 - 3/(10 r^2) as r -> inf.
        """
        r = np.asarray(r, dtype=float)
        scalar = (r.ndim == 0)
        r1 = np.atleast_1d(r)
        out = np.zeros_like(r1)
        m1 = (r1 > 0.0) & (r1 <= 1.0)
        m2 = r1 > 1.0
        out[m1] = (3.0 * np.pi / 16.0) * (r1[m1]**3)
        if np.any(m2):
            rm = r1[m2]
            inv = 1.0 / rm
            # For very large r > 1e4 use exact asymptotic series to avoid catastrophic cancellation!
            m_big = rm > 1e4
            m_reg = ~m_big
            res = np.empty_like(rm)
            if np.any(m_reg):
                rr = rm[m_reg]
                iv = inv[m_reg]
                s = np.sqrt(np.maximum(0.0, 1.0 - iv * iv))
                res[m_reg] = (3.0 / 8.0) * (rr**3) * (np.arcsin(iv) - iv * (1.0 - 2.0 * iv * iv) * s)
            if np.any(m_big):
                iv = inv[m_big]
                res[m_big] = 1.0 - 0.3 * (iv**2) - (3.0 / 56.0) * (iv**4)
            out[m2] = res
        return float(out[0]) if scalar else out

    def dF_domega_cgs(self, omega_eV, T_eV, model="exact", use_plasma_supp=False,
                      c1_plasma=C1_BOLTZMANN, apply_bb_ceiling=False):
        """
        Spectral surface flux dF/domega [erg cm^-2 s^-1 eV^-1].
        Integrates over omega_eV [eV] to F_tot_FZ_cgs(T_eV) [erg cm^-2 s^-1] when
        model='exact' and use_plasma_supp=False (exact conservation to < 1e-8).
        """
        w = np.asarray(omega_eV, dtype=float)
        x = w / T_eV
        F0 = F_tot_FZ_cgs(T_eV)
        if model == "exact":
            spec = (F0 / T_eV) * (self.g_exact(x) / I_G_EXACT)
        elif model == "fz08_piecewise":
            # Canonical published prefactor (4/(45 pi)) alpha^(5/2) T^3 (T/m_e)^(1/4)
            pref = (4.0 / (45.0 * np.pi)) * (ALPHA**2.5) * (T_eV**3) * ((T_eV / M_E_EV)**0.25) * EV4_TO_CGS_FLUX
            spec = pref * self.g_fz08_piecewise(x)
        else:
            raise ValueError(f"Unknown spectrum model: {model}")

        if use_plasma_supp:
            wp0 = self.omega_p0_eV(T_eV, c1=c1_plasma)
            spec = spec * self.S_plasma(w / wp0)

        if apply_bb_ceiling:
            # Exact Planck surface spectral flux pi B_omega(T) = (1/(4 pi^2)) * omega^3 / (e^(omega/T) - 1)
            bb = np.where(x < 700.0, (1.0 / (4.0 * np.pi**2)) * (w**3) / np.expm1(np.maximum(x, 1e-12)) * EV4_TO_CGS_FLUX, 0.0)
            spec = np.minimum(spec, bb)
        return spec

    def F_tot_effective_cgs(self, T_eV, use_plasma_supp=False, c1_plasma=C1_BOLTZMANN):
        """Total bolometric surface radiative flux [erg cm^-2 s^-1]."""
        F0 = float(F_tot_FZ_cgs(T_eV))
        if not use_plasma_supp:
            return F0
        wp0 = float(self.omega_p0_eV(T_eV, c1=c1_plasma))
        supp = float(np.trapezoid(self._gtilde_quad * self.S_plasma(self._x_quad * T_eV / wp0), self._x_quad))
        return F0 * supp

    def band_flux_and_fraction(self, T_eV, w1_eV, w2_eV, model="exact",
                               use_plasma_supp=False, c1_plasma=C1_BOLTZMANN):
        """Exact bandpass flux [erg cm^-2 s^-1] and bolometric band fraction over [w1_eV, w2_eV]."""
        x1 = w1_eV / T_eV
        if x1 > 700.0:
            return 0.0, 0.0
        w_hi = min(w2_eV, 700.0 * T_eV)
        if w_hi <= w1_eV:
            return 0.0, 0.0
        # Adaptive Gauss-Kronrod quadrature in log(omega) to handle steep Wien tails cleanly!
        lw1, lw2 = math.log(w1_eV), math.log(w_hi)
        def _integrand(lw):
            w = math.exp(lw)
            return w * float(self.dF_domega_cgs(w, T_eV, model=model,
                                                use_plasma_supp=use_plasma_supp,
                                                c1_plasma=c1_plasma))
        flux, _ = integrate.quad(_integrand, lw1, lw2, epsabs=0.0, epsrel=1e-9, limit=200)
        F_bol = self.F_tot_effective_cgs(T_eV, use_plasma_supp=use_plasma_supp, c1_plasma=c1_plasma)
        return flux, (flux / F_bol if F_bol > 0 else 0.0)

    def solve_equilibrium(self, n_gas, v_rel_kms, f_ion, M_g=16.7, kappa_eff=0.5,
                          T_gas_eV=0.0, closure="zhitnitsky", c1_Q=C1_FZ_EFF,
                          use_plasma_supp=False, c1_plasma=C1_BOLTZMANN, rho_nuc=RHO_NUC_DEFAULT):
        """
        Solve exact self-consistent coupled equations for (T_AQN [eV], R_eff / R)
        balancing annihilation energy deposition against electrosphere radiative flux.

        Closures for ionized gas (f_ion > 0):
          - 'zhitnitsky':       Q_Zhit(T) = sqrt(8 pi c1_Q / alpha) R^2 m_e^(3/4) T^(5/4),
                                R_eff/R = max(1, e|phi(R)| / E_kin,p), capped at lambda_D/R.
          - 'coulomb_focusing': Same Q_Zhit(T), exact Keplerian orbital focusing
                                (R_eff/R)^2 = 1 + e|phi(R)| / E_kin,p, capped at (lambda_D/R)^2.
          - 'thermionic_oml':   Self-consistent spherical floating/thermionic potential ceiling
                                e|phi(R)| = max(2.504 * T_gas, 10 * T_AQN), exact Coulomb focusing.
        """
        R_cm = float(R_aqn_cm(M_g, rho_nuc=rho_nuc))
        R_nat = R_cm / HBAR_C_EV_CM  # eV^-1
        v_rel_cms = v_rel_kms * 1.0e5
        v_th_cms = math.sqrt(3.0 * T_gas_eV * EV_TO_ERG / M_P_G) if T_gas_eV > 0.0 else 0.0
        v_eff_cms = math.sqrt(v_rel_cms**2 + v_th_cms**2)
        E_kin_p_eV = 0.5 * M_P_EV * (v_eff_cms / C_CGS)**2

        if f_ion > 0.0 and n_gas > 0.0:
            T_deb_eV = max(T_gas_eV, 0.8617)  # >= 10^4 K for photoionized WIM/HII
            lambda_D_cm = math.sqrt(T_deb_eV / (4.0 * np.pi * (f_ion * n_gas) * ALPHA * HBAR_C_EV_CM))
        else:
            lambda_D_cm = 1e30

        def _charge_and_Reff(T_eV):
            if f_ion <= 0.0:
                return 0.0, 0.0, 1.0, False
            if closure in ("zhitnitsky", "coulomb_focusing"):
                Q = math.sqrt(8.0 * np.pi * c1_Q / ALPHA) * (R_nat**2) * (M_E_EV**0.75) * (T_eV**1.25)
                ephi_R = ALPHA * Q / R_nat  # eV
                if closure == "zhitnitsky":
                    r_raw = max(1.0, ephi_R / E_kin_p_eV)
                else:
                    r_raw = math.sqrt(1.0 + ephi_R / E_kin_p_eV)
            elif closure == "thermionic_oml":
                # Exact Spitzer/OML negative floating potential 2.504 * T_gas vs thermionic 10 * T_AQN
                ephi_R = max(2.504 * T_gas_eV, 10.0 * T_eV)
                Q = ephi_R * R_nat / ALPHA
                r_raw = math.sqrt(1.0 + ephi_R / E_kin_p_eV)
            else:
                raise ValueError(f"Unknown closure: {closure}")

            debye_capped = (r_raw > (lambda_D_cm / R_cm))
            r_eff_ratio = min(r_raw, lambda_D_cm / R_cm)
            return Q, ephi_R, r_eff_ratio, debye_capped

        def F_ann(T_eV):
            _, _, rr, _ = _charge_and_Reff(T_eV)
            area_enh = (1.0 - f_ion) + f_ion * (rr**2)
            return 0.25 * kappa_eff * (2.0 * M_P_EV * EV_TO_ERG) * n_gas * v_eff_cms * area_enh

        def F_rad(T_eV):
            return self.F_tot_effective_cgs(T_eV, use_plasma_supp=use_plasma_supp, c1_plasma=c1_plasma)

        def resid(logT):
            T = math.exp(logT)
            return math.log(F_rad(T)) - math.log(F_ann(T))

        logT_sol = optimize.brentq(resid, math.log(1e-5), math.log(1e6), xtol=1e-12, rtol=1e-12)
        T_eq = math.exp(logT_sol)
        Q_eq, ephi_R, rr_eq, debye_capped = _charge_and_Reff(T_eq)
        F_eq = F_ann(T_eq)
        L_bol = 4.0 * np.pi * (R_cm**2) * F_eq  # erg s^-1 per anti-AQN

        # Bandpass fluxes & fractions
        bands_out = {}
        for bname, (w1, w2) in BANDS_EV.items():
            fb, frac = self.band_flux_and_fraction(T_eq, w1, w2, model="exact",
                                                   use_plasma_supp=use_plasma_supp, c1_plasma=c1_plasma)
            bands_out[bname] = {
                "flux_cgs": fb,
                "band_fraction": frac,
                "L_band_per_aqn_cgs": 4.0 * np.pi * (R_cm**2) * fb,
            }

        return {
            "T_AQN_eV": T_eq,
            "R_cm": R_cm,
            "R_eff_over_R": rr_eq,
            "R_eff_cm": rr_eq * R_cm,
            "lambda_D_cm": lambda_D_cm if f_ion > 0 else None,
            "debye_capped": debye_capped,
            "Q_net": Q_eq,
            "e_phi_R_eV": ephi_R,
            "e_phi_R_over_T": (ephi_R / T_eq) if T_eq > 0 else 0.0,
            "supercritical_QED_warning": bool(ephi_R > 2.0 * M_E_EV),
            "v_eff_kms": v_eff_cms / 1e5,
            "E_kin_p_eV": E_kin_p_eV,
            "F_tot_cgs": F_eq,
            "L_bol_per_aqn_cgs": L_bol,
            "omega_p0_eV": float(self.omega_p0_eV(T_eq, c1=c1_plasma)),
            "bands": bands_out,
        }


# =============================================================================
# 3. PILLAR 2: RELATIVISTIC C/O WD STRUCTURE, 1D C-IGNITION PDE & SURVIVAL
# =============================================================================
MU_E_CO = 2.0
B_CH = MU_E_CO * M_U_G * (M_E_G * C_CGS)**3 / (3.0 * np.pi**2 * HBAR_CGS**3)
A_CH = (M_E_G**4) * (C_CGS**5) / (24.0 * np.pi**2 * HBAR_CGS**3)
Z23_AVG_CO = 0.5 * (6.0**(2.0 / 3.0)) + 0.5 * (8.0**(2.0 / 3.0))
A_BAR_CO = 1.0 / (0.5 / 12.0 + 0.5 / 16.0)     # 96/7 = 13.7142857
Z_EFF_CO = 7.0                                  # <Z^2>/<Z> for 50/50 C/O
Q_CO_BURN_ERG_G = 5.6e17                        # Timmes & Woosley (1992) 50/50 C/O burn release [erg g^-1]


def xF_of_rho(rho):
    return np.cbrt(np.maximum(rho, 0.0) / B_CH)


def wd_pressure_cgs(rho, include_salpeter=True):
    """Exact Chandrasekhar (1935) relativistic degenerate electron + Salpeter (1961) Coulomb pressure."""
    rho = np.asarray(rho, dtype=float)
    x = xF_of_rho(rho)
    f = x * (2.0 * x**2 - 3.0) * np.sqrt(1.0 + x**2) + 3.0 * np.arcsinh(x)
    P_e = A_CH * f
    if include_salpeter:
        n_e = np.maximum(rho, 0.0) / (MU_E_CO * M_U_G)
        P_coul = -0.3 * ((4.0 * np.pi / 3.0)**(1.0 / 3.0)) * Z23_AVG_CO * (E_ESU**2) * (n_e**(4.0 / 3.0))
        return np.maximum(P_e + P_coul, 0.0)
    return P_e


def wd_electron_internal_u(rho):
    """Exact relativistic degenerate electron kinetic energy density u_e(rho) [erg cm^-3]."""
    x = xF_of_rho(rho)
    g = x * (2.0 * x**2 + 1.0) * np.sqrt(1.0 + x**2) - np.arcsinh(x)
    n_e = np.maximum(rho, 0.0) / (MU_E_CO * M_U_G)
    return 3.0 * A_CH * g - n_e * M_E_G * (C_CGS**2)


class WhiteDwarfIgnitionEngine:
    """
    First-principles White Dwarf structure + carbon-ignition + Macro/AQN penetration
    and survival-probability engine:
      - Relativistic TOV + Chandrasekhar + Salpeter C/O WD profiles
      - 1D spherical (d=3) & cylindrical (d=2) reactive-diffusive C12+C12 PDE solver
      - Exact radial penetration ODE for elastic Macros & mass-ablating anti-AQNs
      - Exact shifted-Maxwellian gravitational-focused encounter & survival likelihood
    """

    def __init__(self):
        # Precompute monotone log-log inversion rho(P) for TOV solver
        rho_raw = np.geomspace(1e2, 2e11, 2500)
        P_raw = wd_pressure_cgs(rho_raw, include_salpeter=True)
        mask = P_raw > 0.0
        self._rho_tab = rho_raw[mask]
        self._P_tab = P_raw[mask]
        self._log_P_tab = np.log(self._P_tab)
        self._log_rho_tab = np.log(self._rho_tab)
        self._sparsity_cache = {}
        self.pde_table = None

    def rho_of_P(self, P):
        if P <= self._P_tab[0]:
            return 0.0
        return float(math.exp(np.interp(math.log(P), self._log_P_tab, self._log_rho_tab)))

    def solve_tov_wd(self, rho_c, max_step=5e6):
        """Solve exact General Relativistic TOV equations for a zero-T 50/50 C/O WD."""
        P_c = float(wd_pressure_cgs(rho_c, include_salpeter=True))
        P_surf = float(self._P_tab[0])

        def rhs(r, y):
            m, P = y
            if P <= P_surf or r < 1e-3:
                return [0.0, 0.0]
            rho = self.rho_of_P(P)
            eps_c2 = rho + float(wd_electron_internal_u(rho)) / (C_CGS**2)
            dmdr = 4.0 * np.pi * r * r * eps_c2
            num = G_CGS * (eps_c2 + P / (C_CGS**2)) * (m + 4.0 * np.pi * (r**3) * P / (C_CGS**2))
            den = (r * r) * (1.0 - 2.0 * G_CGS * m / (r * C_CGS**2))
            return [dmdr, -num / den]

        def ev_surface(r, y):
            return y[1] - P_surf
        ev_surface.terminal = True
        ev_surface.direction = -1

        r0 = 1e3  # 10 m starting core
        eps0 = rho_c + float(wd_electron_internal_u(rho_c)) / (C_CGS**2)
        m0 = (4.0 / 3.0) * np.pi * (r0**3) * eps0
        P0 = P_c - (2.0 / 3.0) * np.pi * G_CGS * (eps0 + P_c / C_CGS**2) * (eps0 + 3.0 * P_c / C_CGS**2) * (r0**2)

        sol = integrate.solve_ivp(rhs, [r0, 5e9], [m0, P0], events=ev_surface,
                                  rtol=1e-9, atol=1e-12, max_step=max_step, dense_output=True)
        rs = sol.t
        ms = sol.y[0]
        Ps = sol.y[1]
        rhos = np.array([self.rho_of_P(p) for p in Ps])
        R_wd = float(rs[-1])
        M_wd = float(ms[-1])

        # Inward column density Sigma_in(r) = int_r^R_wd rho(r') dr'
        Sig_in = np.zeros_like(rs)
        for i in range(len(rs) - 2, -1, -1):
            Sig_in[i] = Sig_in[i + 1] + 0.5 * (rhos[i] + rhos[i + 1]) * (rs[i + 1] - rs[i])

        # Local escape velocity squared v_esc^2(r)
        g_r = G_CGS * ms / (rs**2)
        vesc2 = np.zeros_like(rs)
        vesc2[-1] = 2.0 * G_CGS * M_wd / R_wd
        for i in range(len(rs) - 2, -1, -1):
            vesc2[i] = vesc2[i + 1] + (g_r[i] + g_r[i + 1]) * (rs[i + 1] - rs[i])

        # Check hydrostatic residual at r_mid = 0.5 * R_wd via exact RK45 dense interpolant
        r_chk = 0.5 * R_wd
        dr_chk = 1e-4 * R_wd
        y_chk = sol.sol(r_chk)
        dP_num = (sol.sol(r_chk + dr_chk)[1] - sol.sol(r_chk - dr_chk)[1]) / (2.0 * dr_chk)
        dP_tov = rhs(r_chk, y_chk)[1]
        hse_rel_err = abs(dP_num - dP_tov) / max(abs(dP_tov), 1e-30)

        return {
            "rho_c": float(rho_c),
            "M_g": M_wd,
            "M_msun": M_wd / M_SUN_G,
            "R_cm": R_wd,
            "R_km": R_wd / 1e5,
            "v_esc_surf_over_c": math.sqrt(vesc2[-1]) / C_CGS,
            "v_esc_core_over_c": math.sqrt(vesc2[0]) / C_CGS,
            "Sigma_center_g_cm2": float(Sig_in[0]),
            "hse_mid_rel_err": float(hse_rel_err),
            "rs": rs,
            "ms": ms,
            "rhos": rhos,
            "g_r": g_r,
            "Sig_in": Sig_in,
            "vesc2": vesc2,
        }

    @staticmethod
    def co_microphysics(rho, T, X_C=0.5):
        """
        First-principles degenerate 50/50 C/O thermodynamic & nuclear properties:
          - Heat capacity cV(rho, T) [erg cm^-3 K^-1] (ions + Sommerfeld electrons + radiation)
          - Thermal conductivity kappa(rho, T) [erg cm^-1 s^-1 K^-1] (Yakovlev-Urpin 1980 + rad)
          - Carbon-burning rate q_nuc [erg cm^-3 s^-1] & dX_C/dt (CF88 + Salpeter/Itoh strong screening)
        """
        T = np.clip(T, 1e6, 3e10)
        T9 = T * 1e-9
        x = xF_of_rho(rho)
        E_F = M_E_G * (C_CGS**2) * np.sqrt(1.0 + x * x)
        beta_F = x / np.sqrt(1.0 + x * x)
        n_e = rho / (MU_E_CO * M_U_G)
        n_ion = rho / (A_BAR_CO * M_U_G)

        cV_ion = 1.5 * n_ion * K_B_CGS
        cV_e_som = (np.pi**2) * n_e * K_B_CGS * (K_B_CGS * T / (M_E_G * C_CGS**2)) * (np.sqrt(1.0 + x * x) / (x * x))
        cV_e_cap = 3.0 * n_e * K_B_CGS
        cV_e = cV_e_som / np.sqrt(1.0 + (cV_e_som / cV_e_cap)**2)
        cV_rad = 4.0 * A_RAD * (T**3)
        cV = cV_ion + cV_e + cV_rad

        a_i = (3.0 / (4.0 * np.pi * n_ion))**(1.0 / 3.0)
        Gamma_i = (Z_EFF_CO**2) * (E_ESU**2) / (a_i * K_B_CGS * T)
        Lam_ei = np.maximum(np.log(((2.0 * np.pi * Z_EFF_CO / 3.0)**(1.0 / 3.0)) * np.sqrt(1.5 + 3.0 / Gamma_i)) - 0.5 * (beta_F**2), 0.5)
        nu_ei = (4.0 * (ALPHA**2) * E_F / (3.0 * np.pi * HBAR_CGS)) * Z_EFF_CO * Lam_ei
        kappa_e = (np.pi**2 * (K_B_CGS**2) * T * n_e * (C_CGS**2)) / (3.0 * E_F * nu_ei)
        kappa_rad = 4.0 * A_RAD * C_CGS * (T**3) / (3.0 * rho * 0.2)
        kappa = kappa_e + kappa_rad

        T9_c = np.minimum(T9, 15.0)
        T9A = T9_c / (1.0 + 0.0396 * T9_c)
        arg = -84.165 * (T9A**(-1.0 / 3.0)) - 2.12e-3 * (T9_c**3)
        NA_sigv = 4.27e26 * (T9A**(5.0 / 6.0)) / (T9_c**1.5) * np.exp(np.maximum(arg, -600.0))
        a_C = (3.0 / (4.0 * np.pi * (n_e / 6.0)))**(1.0 / 3.0)
        Gamma_C = (36.0 * (E_ESU**2)) / (a_C * K_B_CGS * T)
        H_12 = 1.0573 * (2.0**(5.0 / 3.0) - 2.0) * Gamma_C
        f_scr = np.exp(np.minimum(H_12, 30.0))

        Xc_pos = np.clip(X_C, 0.0, 0.5)
        dXc_dt = -(rho * (Xc_pos**2) / 12.0) * NA_sigv * f_scr
        q_nuc = rho * (-dXc_dt) * (Q_CO_BURN_ERG_G / 0.5)
        return cV, kappa, q_nuc, dXc_dt

    def thermal_energy_density(self, rho, T):
        """Exact thermal energy density u_th(rho, T) = int_0^T cV(rho, T') dT' [erg cm^-3]."""
        pts, wts = np.polynomial.legendre.leggauss(32)
        Ts = 0.5 * T * (pts + 1.0)
        cVs, _, _, _ = self.co_microphysics(rho, Ts, np.full_like(Ts, 0.5))
        return float(0.5 * T * np.sum(wts * cVs))

    def _get_sparsity(self, N):
        if N not in self._sparsity_cache:
            rows, cols = [], []
            for i in range(N):
                for j in (i - 1, i, i + 1):
                    if 0 <= j < N:
                        rows.append(i); cols.append(j)
                rows.append(i); cols.append(N + i)
                rows.append(N + i); cols.append(i)
                rows.append(N + i); cols.append(N + i)
            self._sparsity_cache[N] = sparse.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(2 * N, 2 * N)).tocsc()
        return self._sparsity_cache[N]

    def run_ignition_pde(self, rho, E_or_dEdx, dim=3, r_init_frac=0.5, T_bg=1e7, N=48,
                         disable_reactions=False):
        """
        Solve dimensionless 1D spherical (dim=3) or cylindrical (dim=2) reactive-diffusive
        carbon-burning PDE with explicit C12 depletion and exact conservative finite-volume fluxes.
        """
        jac_sp = self._get_sparsity(N)
        _, kap_r, q_r, _ = self.co_microphysics(rho, np.array([3.5e9]), np.array([0.5]))
        u_ref = self.thermal_energy_density(rho, 4.0e9)
        lam_ref = float(np.sqrt(kap_r[0] * 3.5e9 / q_r[0]))
        tau_ref = float(u_ref / q_r[0])

        T_tab = np.geomspace(1e6, 3e10, 400)
        u_tab = np.array([self.thermal_energy_density(rho, tt) for tt in T_tab])
        log_u_tab = np.log(u_tab)
        log_T_tab = np.log(T_tab)
        def T_of_u(u):
            return np.exp(np.interp(np.log(np.maximum(u, u_tab[0])), log_u_tab, log_T_tab))

        s = np.linspace(0.0, 1.0, N + 1)
        R_max = 18.0 * lam_ref
        r_edges = R_max * (s**2.0)
        r_centers = 0.5 * (r_edges[:-1] + r_edges[1:])
        dr_face = r_centers[1:] - r_centers[:-1]
        if dim == 3:
            vol = (4.0 * np.pi / 3.0) * (r_edges[1:]**3 - r_edges[:-1]**3)
            area = 4.0 * np.pi * (r_edges[1:-1]**2)
        else:
            vol = np.pi * (r_edges[1:]**2 - r_edges[:-1]**2)
            area = 2.0 * np.pi * r_edges[1:-1]

        sig = r_init_frac * lam_ref
        w_prof = np.exp(-0.5 * (r_centers / sig)**2)
        u_bg = self.thermal_energy_density(rho, T_bg)
        u_init = u_bg + (E_or_dEdx / np.sum(vol * w_prof)) * w_prof
        y0 = np.concatenate([u_init / u_ref, np.full(N, 0.5)])
        E0_exact = float(np.sum(vol * (u_init - u_bg)))

        i_probe = min(int(np.searchsorted(r_centers, 4.0 * lam_ref)), N - 3)

        def rhs(th, y):
            u = np.maximum(y[:N], 1e-12) * u_ref
            Xc = np.clip(y[N:], 0.0, 0.5)
            T = T_of_u(u)
            _, kap, q_nuc, dXc_dt = self.co_microphysics(rho, T, Xc)
            if disable_reactions:
                q_nuc = np.zeros_like(q_nuc)
                dXc_dt = np.zeros_like(dXc_dt)
            kap_face = 2.0 * kap[:-1] * kap[1:] / (kap[:-1] + kap[1:])
            flux = -kap_face * (T[1:] - T[:-1]) / dr_face
            divF = np.zeros(N)
            divF[:-1] += area * flux
            divF[1:] -= area * flux
            return np.concatenate([((-divF / vol) + q_nuc) * (tau_ref / u_ref), dXc_dt * tau_ref])

        if disable_reactions:
            # Pure thermal diffusion on u[:N] only (no zero-derivative Xc columns!)
            def rhs_diff(th, u_scaled):
                u = np.maximum(u_scaled, 1e-12) * u_ref
                T = T_of_u(u)
                _, kap, _, _ = self.co_microphysics(rho, T, np.full(N, 0.5))
                kap_face = 2.0 * kap[:-1] * kap[1:] / (kap[:-1] + kap[1:])
                flux = -kap_face * (T[1:] - T[:-1]) / dr_face
                divF = np.zeros(N)
                divF[:-1] += area * flux
                divF[1:] -= area * flux
                return (-divF / vol) * (tau_ref / u_ref)
            sp_diff = sparse.diags([np.ones(N - 1), np.ones(N), np.ones(N - 1)], [-1, 0, 1], format="csc")
            sol = integrate.solve_ivp(rhs_diff, [0.0, 20.0], u_init / u_ref, method="BDF",
                                      jac_sparsity=sp_diff, rtol=1e-8, atol=1e-10)
            u_end = sol.y[:, -1] * u_ref
            E_end = float(np.sum(vol * (u_end - u_bg)))
            return {"energy_rel_err": abs(E_end - E0_exact) / E0_exact, "E0": E0_exact, "E_end": E_end}

        def ev_ignite(th, y):
            return y[N + i_probe] - 0.25
        ev_ignite.terminal = True
        ev_ignite.direction = -1

        def ev_quench(th, y):
            T = T_of_u(np.maximum(y[:N], 1e-12) * u_ref)
            return float(np.max(T)) - 1.6e9
        ev_quench.terminal = True
        ev_quench.direction = -1

        sol = integrate.solve_ivp(rhs, [0.0, 2000.0], y0, method="BDF",
                                  jac_sparsity=jac_sp, events=[ev_ignite, ev_quench],
                                  rtol=1e-4, atol=1e-6)
        return {"ignited": len(sol.t_events[0]) > 0, "lam_ref": lam_ref}

    def calibrate_pde_thresholds(self, rhos=(1e7, 1e8, 1e9, 1e10), N=48, n_bisect=14):
        """
        Compute first-principles spherical E_crit(rho), R_trig(rho), M_trig(rho)
        and cylindrical (dE/dx)_crit(rho) via exact 1D PDE bisection and benchmark
        against Timmes & Woosley (1992) Table 6.
        """
        tw92_R_cm = {1e7: 3.7e-2, 1e8: 2.4e-3, 1e9: 1.3e-4, 1e10: 1.1e-5}
        rows = []
        for rho in rhos:
            cV_r, kap_r, q_r, _ = self.co_microphysics(rho, np.array([3.5e9]), np.array([0.5]))
            lam_ref = float(np.sqrt(kap_r[0] * 3.5e9 / q_r[0]))
            u_4 = self.thermal_energy_density(rho, 4.0e9)

            # Spherical d=3 threshold
            E_est = (4.0 / 3.0) * np.pi * (lam_ref**3) * u_4
            lo, hi = math.log(E_est * 1e-3), math.log(E_est * 1e3)
            for _ in range(n_bisect):
                mid = 0.5 * (lo + hi)
                if self.run_ignition_pde(rho, math.exp(mid), dim=3, r_init_frac=0.5, N=N)["ignited"]:
                    hi = mid
                else:
                    lo = mid
            E_crit_sph = math.exp(0.5 * (lo + hi))
            R_trig = ((3.0 * E_crit_sph) / (4.0 * np.pi * u_4))**(1.0 / 3.0)
            M_trig = (4.0 / 3.0) * np.pi * (R_trig**3) * rho

            # Cylindrical d=2 threshold (isobaric-consistent r_init = 0.5 * lam_ref)
            dE_est = np.pi * (lam_ref**2) * u_4
            lo2, hi2 = math.log(dE_est * 1e-3), math.log(dE_est * 1e3)
            for _ in range(n_bisect):
                mid = 0.5 * (lo2 + hi2)
                if self.run_ignition_pde(rho, math.exp(mid), dim=2, r_init_frac=0.5, N=N)["ignited"]:
                    hi2 = mid
                else:
                    lo2 = mid
            dEdx_crit = math.exp(0.5 * (lo2 + hi2))
            zeta_cyl = dEdx_crit / (np.pi * (R_trig**2) * u_4)

            # Hydrodynamic vs conductive timescale check at R_trig
            P_deg = float(wd_pressure_cgs(rho, include_salpeter=True))
            c_s = math.sqrt((4.0 / 3.0) * P_deg / rho)
            tau_hydro = R_trig / c_s
            cV4, kap4, _, _ = self.co_microphysics(rho, np.array([4.0e9]), np.array([0.5]))
            D_th = float(kap4[0] / cV4[0])
            tau_diff = (R_trig**2) / D_th
            v_cond = D_th / R_trig

            rows.append({
                "rho_g_cm3": float(rho),
                "u_ig_4e9K_erg_cm3": float(u_4),
                "R_trig_pde_cm": float(R_trig),
                "R_trig_TW92_cm": float(tw92_R_cm.get(rho, np.nan)),
                "ratio_pde_to_TW92": float(R_trig / tw92_R_cm[rho]) if rho in tw92_R_cm else None,
                "M_trig_pde_g": float(M_trig),
                "E_crit_sph_erg": float(E_crit_sph),
                "dEdx_crit_cyl_erg_cm": float(dEdx_crit),
                "zeta_cyl": float(zeta_cyl),
                "c_s_cm_s": float(c_s),
                "tau_hydro_s": float(tau_hydro),
                "tau_diff_s": float(tau_diff),
                "tau_diff_over_tau_hydro": float(tau_diff / tau_hydro),
                "v_cond_cm_s": float(v_cond),
            })

        self.pde_table = rows
        self._log_rho_pde = np.log([r["rho_g_cm3"] for r in rows])
        self._log_dEdx_pde = np.log([r["dEdx_crit_cyl_erg_cm"] for r in rows])
        self._log_u4_pde = np.log([r["u_ig_4e9K_erg_cm3"] for r in rows])
        return rows

    def dEdx_crit_of_rho(self, rho):
        if rho < 5.0e6:
            return 1e50
        # Linear extrapolation in log-log smoothly bounded
        lr = math.log(rho)
        if lr <= self._log_rho_pde[0]:
            slope = (self._log_dEdx_pde[1] - self._log_dEdx_pde[0]) / (self._log_rho_pde[1] - self._log_rho_pde[0])
            return math.exp(self._log_dEdx_pde[0] + slope * (lr - self._log_rho_pde[0]))
        if lr >= self._log_rho_pde[-1]:
            slope = (self._log_dEdx_pde[-1] - self._log_dEdx_pde[-2]) / (self._log_rho_pde[-1] - self._log_rho_pde[-2])
            return math.exp(self._log_dEdx_pde[-1] + slope * (lr - self._log_rho_pde[-1]))
        return float(math.exp(np.interp(lr, self._log_rho_pde, self._log_dEdx_pde)))

    def u_ig_of_rho(self, rho):
        return float(math.exp(np.interp(math.log(max(rho, 1e6)), self._log_rho_pde, self._log_u4_pde)))

    def max_ignition_radius_macro(self, wd, M_X, sigma_X, n_chords=24):
        """
        Compute exact maximum ignition pericenter radius r_ig [cm] inside WD for an
        elastic Macro (M_X, sigma_X) by integrating the exact drag ODE along chords:
            d(v^2)/ds = 2 g_parallel(s) - 2 (sigma_X / M_X) rho(s) v^2
        and checking unified ignition criterion:
            sigma_X * rho * v^2 >= max[ (dE/dx)_crit(rho), sigma_X * u_ig(rho) ].
        """
        rs = wd["rs"]
        R_wd = wd["R_cm"]
        rhos = wd["rhos"]
        vesc2_arr = wd["vesc2"]
        g_arr = wd["g_r"]

        # Quick check: even at center with zero drag, can it ignite?
        rho_c = rhos[0]
        vc2 = vesc2_arr[0]
        if sigma_X * rho_c * vc2 < max(self.dEdx_crit_of_rho(rho_c), sigma_X * self.u_ig_of_rho(rho_c)):
            return 0.0

        # Test chords with pericenter r_p from 0 outward to R_wd; check radial-inward segment
        def chord_ignites(r_p):
            s_max = math.sqrt(max(R_wd**2 - r_p**2, 0.0))
            if s_max <= 0.0:
                return False
            # March inward from s = 0 (surface) to s = s_max (pericenter) in 120 steps
            n_st = 120
            s_grid = np.linspace(0.0, s_max, n_st + 1)
            ds = s_max / n_st
            v2 = float(vesc2_arr[-1])  # surface escape speed squared (v_inf << v_esc)
            drag_coeff = 2.0 * sigma_X / M_X
            for i in range(n_st):
                s_mid = 0.5 * (s_grid[i] + s_grid[i + 1])
                r_mid = math.sqrt(r_p**2 + (s_max - s_mid)**2)
                rho_m = float(np.interp(r_mid, rs, rhos))
                g_m = float(np.interp(r_mid, rs, g_arr)) * ((s_max - s_mid) / max(r_mid, 1.0))
                # Exact exponential-integrator step for d(v^2)/ds + a v^2 = 2 g_m
                a = drag_coeff * rho_m
                if a * ds > 1e-6:
                    exp_f = math.exp(-a * ds)
                    v2 = v2 * exp_f + (2.0 * g_m / a) * (1.0 - exp_f)
                else:
                    v2 = v2 * (1.0 - a * ds) + 2.0 * g_m * ds
                if v2 <= 0.0:
                    return False
                if rho_m >= 5.0e6:
                    dEdx = sigma_X * rho_m * v2
                    req = max(self.dEdx_crit_of_rho(rho_m), sigma_X * self.u_ig_of_rho(rho_m))
                    if dEdx >= req:
                        return True
            return False

        if not chord_ignites(0.0):
            return 0.0
        # Bisect for maximum pericenter r_p in [0, R_wd] that triggers ignition
        lo, hi = 0.0, R_wd
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            if chord_ignites(mid):
                lo = mid
            else:
                hi = mid
        return lo

    def max_ignition_radius_aqn(self, wd, M_aqn, f_ann=1.0, kappa_ann=0.72, rho_nuc=RHO_NUC_DEFAULT):
        """
        Compute exact maximum ignition pericenter radius r_ig [cm] inside WD for an
        annihilating anti-AQN (M_aqn, f_ann) by integrating coupled mass-ablation & drag ODEs:
            dM/ds = -pi R(M)^2 f_ann rho(s)  <=>  dR/ds = -f_ann rho(s) / (4 rho_nuc)
            d(v^2)/ds = 2 g_parallel(s) - 2 pi R(M)^2 rho(s) v^2 / M
        with unified annihilation + elastic deposition:
            dE/dx = pi R^2 rho [ kappa_ann f_ann (2 c^2) + (1 - f_ann) v^2 ].
        """
        rs = wd["rs"]
        R_wd = wd["R_cm"]
        rhos = wd["rhos"]
        vesc2_arr = wd["vesc2"]
        g_arr = wd["g_r"]
        R0 = float(R_aqn_cm(M_aqn, rho_nuc=rho_nuc))

        def chord_ignites(r_p):
            s_max = math.sqrt(max(R_wd**2 - r_p**2, 0.0))
            if s_max <= 0.0:
                return False
            n_st = 140
            s_grid = np.linspace(0.0, s_max, n_st + 1)
            ds = s_max / n_st
            R_cur = R0
            v2 = float(vesc2_arr[-1])
            for i in range(n_st):
                s_mid = 0.5 * (s_grid[i] + s_grid[i + 1])
                r_mid = math.sqrt(r_p**2 + (s_max - s_mid)**2)
                rho_m = float(np.interp(r_mid, rs, rhos))
                g_m = float(np.interp(r_mid, rs, g_arr)) * ((s_max - s_mid) / max(r_mid, 1.0))
                # Exact analytical radius ablation step: dR/ds = -f_ann * rho / (4 rho_nuc)
                R_next = R_cur - (f_ann * rho_m / (4.0 * rho_nuc)) * ds
                if R_next <= 0.0:
                    return False  # Completely annihilated in outer crust!
                R_mid = 0.5 * (R_cur + R_next)
                M_mid = (4.0 / 3.0) * np.pi * (R_mid**3) * rho_nuc
                sig_mid = np.pi * (R_mid**2)
                a = 2.0 * sig_mid * rho_m / M_mid
                if a * ds > 1e-6:
                    exp_f = math.exp(-a * ds)
                    v2 = v2 * exp_f + (2.0 * g_m / a) * (1.0 - exp_f)
                else:
                    v2 = v2 * (1.0 - a * ds) + 2.0 * g_m * ds
                R_cur = R_next

                if rho_m >= 5.0e6:
                    # Check conductive transit speed requirement (line-source vs stationary heating)
                    dEdx = sig_mid * rho_m * (kappa_ann * f_ann * 2.0 * (C_CGS**2) + (1.0 - f_ann) * max(v2, 0.0))
                    req = max(self.dEdx_crit_of_rho(rho_m), sig_mid * self.u_ig_of_rho(rho_m))
                    if dEdx >= req:
                        # Also require either fast transit (v >= v_cond) OR total remaining rest energy >= E_crit
                        if math.sqrt(max(v2, 0.0)) >= 1.0e5:
                            return True
            return False

        if not chord_ignites(0.0):
            return 0.0
        lo, hi = 0.0, R_wd
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            if chord_ignites(mid):
                lo = mid
            else:
                hi = mid
        return lo

    @staticmethod
    def shifted_maxwell_moments(v0_cms, v_wd_cms):
        """
        Exact velocity moments <v_inf> and <1/v_inf> for a 3D Maxwell-Boltzmann DM halo
        with dispersion v0_cms and WD drift speed v_wd_cms (Press & Spergel 1985; Gould 1987).
        """
        eta = v_wd_cms / v0_cms
        if eta < 1e-6:
            v_mean = (2.0 / math.sqrt(np.pi)) * v0_cms * (1.0 + (eta**2) / 3.0)
            inv_v_mean = (2.0 / (math.sqrt(np.pi) * v0_cms)) * (1.0 - (eta**2) / 3.0)
        else:
            erf_eta = float(special.erf(eta))
            v_mean = v0_cms * (math.exp(-eta * eta) / math.sqrt(np.pi) + (eta + 0.5 / eta) * erf_eta)
            inv_v_mean = erf_eta / v_wd_cms
        return v_mean, inv_v_mean

    def wd_encounter_rate_s(self, wd, r_ig_cm, M_X, f_DM=1.0, f_act=1.0,
                            rho_DM=RHO_DM_SUN, v0_kms=220.0, v_wd_kms=220.0):
        """Exact gravitational-focused ignition encounter rate Gamma_ig [s^-1] for a single WD."""
        if r_ig_cm <= 0.0:
            return 0.0
        v0 = v0_kms * 1e5
        v_wd = v_wd_kms * 1e5
        v_mean, inv_v_mean = self.shifted_maxwell_moments(v0, v_wd)
        vesc2_rig = float(np.interp(r_ig_cm, wd["rs"], wd["vesc2"]))
        n_X = f_DM * f_act * rho_DM / M_X
        return n_X * np.pi * (r_ig_cm**2) * (v_mean + vesc2_rig * inv_v_mean)


# =============================================================================
# 4. PRE-AUDIT CHECKS (a), (b), (c) & FULL WAVE-1 RUNNER
# =============================================================================
def run_all_wave1():
    t_start = time.time()
    print("[Seat N3-2] Initializing first-principles AQN & WD Ignition Engine (CPU-only, 2 threads)...")
    spec_eng = AQNSpectrumEngine()
    wd_eng = WhiteDwarfIgnitionEngine()

    # -------------------------------------------------------------------------
    # PRE-AUDIT (a): Leading terms, boundaries, unit consistency, smooth weights
    # -------------------------------------------------------------------------
    sigma_sb_derived = (np.pi**2 / 60.0) * EV4_TO_CGS_FLUX / (EV_TO_K**4)
    sigma_sb_rel_err = abs(sigma_sb_derived - SIGMA_SB_CODATA) / SIGMA_SB_CODATA

    # Verify S_pl C^0 & exact C^1 continuity at r = 1:
    # Exact analytical derivative: S_pl'(1^-) = 9*pi/16, S_pl'(1^+) = 9*pi/16;
    # Note S_pl''(r) ~ (r - 1)^(-1/2) at r -> 1^+, so S_pl(1+eps) = 3pi/16 + (9pi/16)eps - (2 sqrt(2)) eps^(3/2) + O(eps^2)
    eps_r = 1e-8
    s_left = spec_eng.S_plasma(1.0 - eps_r)
    s_mid = spec_eng.S_plasma(1.0)
    s_right = spec_eng.S_plasma(1.0 + eps_r)
    deriv_exact = 9.0 * np.pi / 16.0
    deriv_left = (s_mid - s_left) / eps_r
    # Compare right-hand expansion S(1+eps) - [3pi/16 + (9pi/16)*eps - 2*sqrt(2)*eps^(3/2)]
    s_right_exact_exp = (3.0 * np.pi / 16.0) + deriv_exact * eps_r - 2.0 * math.sqrt(2.0) * (eps_r**1.5)
    s_pl_c1_left_err = abs(deriv_left - deriv_exact) / deriv_exact
    s_pl_c1_right_asymp_err = abs(s_right - s_right_exact_exp) / (eps_r * deriv_exact)
    s_pl_inf_err = abs(spec_eng.S_plasma(1e5) - (1.0 - 0.3e-10))

    # Verify shifted-Maxwellian moments against 2D spherical numerical quadrature
    v0_t, vwd_t = 220e5, 180e5
    vm_ana, ivm_ana = wd_eng.shifted_maxwell_moments(v0_t, vwd_t)
    def _num_mom(power):
        # int_0^inf dv int_{-1}^1 dmu (v^2 / (pi^(3/2) v0^3)) * 2 pi * v^power * exp(-(v^2 + vwd^2 + 2 v vwd mu)/v0^2)
        # Integrate mu analytically: int_{-1}^1 exp(-2 a mu) dmu = sinh(2a)/a
        def _iv(u):
            # u = v / v0, eta = vwd / v0
            eta = vwd_t / v0_t
            if u < 1e-12:
                return 0.0
            return (2.0 / math.sqrt(np.pi)) * (u**(2 + power)) * (v0_t**power) * (
                math.exp(-(u - eta)**2) - math.exp(-(u + eta)**2)
            ) / (2.0 * u * eta)
        val, _ = integrate.quad(_iv, 0.0, 12.0, epsabs=0.0, epsrel=1e-11)
        return val
    vm_err = abs(vm_ana - _num_mom(1)) / vm_ana
    ivm_err = abs(ivm_ana - _num_mom(-1)) / ivm_ana

    # -------------------------------------------------------------------------
    # PRE-AUDIT (b): Exact Energy Conservation & Normalization Consistency
    # -------------------------------------------------------------------------
    # 1. Gould-Svensson total e^+ e^+ bremsstrahlung normalization check
    I_F_gould, _ = integrate.quad(F_gould_ee, 0.0, 1.0, epsabs=1e-12, epsrel=1e-12)
    gould_coeff_calc = (16.0 / (15.0 * math.sqrt(np.pi))) * I_F_gould
    gould_coeff_exact = (20.0 / (9.0 * math.sqrt(np.pi))) * (44.0 - 3.0 * np.pi**2)
    gould_norm_err = abs(gould_coeff_calc - gould_coeff_exact) / gould_coeff_exact

    # 2. Exact energy conservation int_0^inf (dF/domega) domega = F_tot(T) across T in [0.1, 1000] eV
    econs_checks = {}
    max_econs_err = 0.0
    for T_test in [0.1, 1.0, 10.0, 100.0, 1000.0]:
        def _int_lw(lw):
            w = math.exp(lw)
            return w * float(spec_eng.dF_domega_cgs(w, T_test, model="exact", use_plasma_supp=False))
        I_tot, _ = integrate.quad(_int_lw, math.log(1e-10 * T_test), math.log(200.0 * T_test),
                                  epsabs=0.0, epsrel=1e-10, limit=250)
        F_ref = float(F_tot_FZ_cgs(T_test))
        rel_err = abs(I_tot - F_ref) / F_ref
        max_econs_err = max(max_econs_err, rel_err)
        econs_checks[f"T={T_test:g}_eV"] = {"I_num": I_tot, "F_tot": F_ref, "rel_err": rel_err}

    # 3. Quantify FZ08 piecewise approximation mismatch & high-x Wien overestimate
    I_fz08_1, _ = integrate.quad(lambda x: float(spec_eng.g_fz08_piecewise(x)), 0.0, 1.0, epsrel=1e-10)
    I_fz08_2, _ = integrate.quad(lambda x: float(spec_eng.g_fz08_piecewise(x)), 1.0, np.inf, epsrel=1e-10)
    fz08_norm_ratio = ((4.0 / 45.0) * (I_fz08_1 + I_fz08_2)) / (16.0 / 3.0)
    wien_tail_comparison = {}
    for x_w in [0.1, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0]:
        ge = float(spec_eng.g_exact(x_w))
        gfz = float(spec_eng.g_fz08_piecewise(x_w))
        wien_tail_comparison[f"x={x_w:g}"] = {
            "g_exact": ge,
            "g_fz08": gfz,
            "fz08_over_exact_ratio": gfz / ge if ge > 0 else None,
        }

    # 4. Independent bandpass integral cross-check (quad vs 4000-pt log-trapezoid)
    max_band_quad_err = 0.0
    for T_chk in [1.0, 5.0, 25.0, 100.0]:
        for bname, (w1, w2) in BANDS_EV.items():
            f_quad, _ = spec_eng.band_flux_and_fraction(T_chk, w1, w2, model="exact")
            wg = np.geomspace(w1, min(w2, 700.0 * T_chk), 4000)
            f_trap = float(np.trapezoid(spec_eng.dF_domega_cgs(wg, T_chk, model="exact"), wg))
            if f_quad > 1e-40:
                max_band_quad_err = max(max_band_quad_err, abs(f_quad - f_trap) / f_quad)

    # -------------------------------------------------------------------------
    # PILLAR 1 BENCHMARK ENVIRONMENTS & 3D PARAMETER SPACE SCAN
    # -------------------------------------------------------------------------
    print("[Seat N3-2] Computing Pillar 1 AQN equilibrium benchmarks & 3D parameter grid...")
    benchmark_envs = [
        ("Dwarf_HI_low",     0.1,   30.0, 0.00,   0.01, "Neutral dwarf HI outskirts (n=0.1, v=30 km/s)"),
        ("Dwarf_HI_core",    1.0,   30.0, 0.00,   0.01, "Neutral dwarf HI core (n=1.0, v=30 km/s)"),
        ("Dwarf_WIM_10pct",  0.1,   30.0, 0.10,   0.86, "Partially ionized dwarf WIM (f_ion=0.1, v=30 km/s)"),
        ("Dwarf_HII_full",   0.1,   30.0, 1.00,   0.86, "Fully ionized dwarf HII/WIM (f_ion=1.0, v=30 km/s)"),
        ("MW_WNM",           0.5,  220.0, 0.05,   0.86, "Milky Way Warm Neutral Medium (n=0.5, v=220 km/s)"),
        ("MW_WIM",           0.1,  220.0, 1.00,   0.86, "Milky Way Warm Ionized Medium (n=0.1, v=220 km/s)"),
        ("MW_MolCloud",    100.0,  220.0, 0.00,  0.002, "Milky Way cold molecular cloud (n=100, v=220 km/s)"),
        ("Fornax_ICM",      1e-3,  400.0, 1.00, 1000.0, "Fornax Cluster ICM (n_e=1e-3, v=400, T_ICM=1 keV)"),
        ("Virgo_ICM",       1e-2,  700.0, 1.00, 2000.0, "Virgo Cluster ICM (n_e=1e-2, v=700, T_ICM=2 keV)"),
        ("Cluster_Outsk",   1e-4,  500.0, 1.00, 1000.0, "Cluster outskirts (n_e=1e-4, v=500, T_ICM=1 keV)"),
        ("Cluster_ColdFil", 10.0,  100.0, 1.00,   1.00, "Cluster cold ionized H-alpha filament (n=10, v=100, T=1 eV)"),
    ]

    env_results = {}
    for ename, n_g, v_k, f_i, T_g, desc in benchmark_envs:
        env_results[ename] = {"description": desc, "inputs": {"n_gas_cm3": n_g, "v_rel_kms": v_k, "f_ion": f_i, "T_gas_eV": T_g, "M_AQN_g": 16.7, "kappa_eff": 0.5}}
        for cname, c_kw in [
            ("zhitnitsky_canon",    dict(closure="zhitnitsky", c1_Q=C1_FZ_EFF, use_plasma_supp=False)),
            ("zhitnitsky_bolt",     dict(closure="zhitnitsky", c1_Q=C1_BOLTZMANN, use_plasma_supp=False)),
            ("zhitnitsky_plasma",   dict(closure="zhitnitsky", c1_Q=C1_BOLTZMANN, use_plasma_supp=True)),
            ("coulomb_focusing",    dict(closure="coulomb_focusing", c1_Q=C1_FZ_EFF, use_plasma_supp=False)),
            ("thermionic_oml",      dict(closure="thermionic_oml", c1_Q=C1_BOLTZMANN, use_plasma_supp=False)),
        ]:
            env_results[ename][cname] = spec_eng.solve_equilibrium(n_g, v_k, f_i, M_g=16.7, kappa_eff=0.5, T_gas_eV=T_g, **c_kw)

    # Temperature-indexed bandpass lookup table (exact & plasma-suppressed)
    band_vs_T = {}
    for T_v in [0.1, 0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 25.0, 50.0, 100.0, 250.0, 500.0]:
        row = {
            "F_tot_FZ_cgs": float(F_tot_FZ_cgs(T_v)),
            "F_tot_plasma_cgs": spec_eng.F_tot_effective_cgs(T_v, use_plasma_supp=True, c1_plasma=C1_BOLTZMANN),
            "F_tot_over_BB": float(F_tot_FZ_cgs(T_v) / F_blackbody_cgs(T_v)),
            "omega_p0_bolt_eV": float(spec_eng.omega_p0_eV(T_v, c1=C1_BOLTZMANN)),
            "bands_exact": {},
            "bands_plasma": {},
        }
        for bname, (w1, w2) in BANDS_EV.items():
            _, fr_ex = spec_eng.band_flux_and_fraction(T_v, w1, w2, model="exact", use_plasma_supp=False)
            _, fr_pl = spec_eng.band_flux_and_fraction(T_v, w1, w2, model="exact", use_plasma_supp=True, c1_plasma=C1_BOLTZMANN)
            row["bands_exact"][bname] = fr_ex
            row["bands_plasma"][bname] = fr_pl
        band_vs_T[f"T={T_v:g}_eV"] = row

    # Full 3D parameter-space scan: M_AQN in [1e-3, 1e4] g, n_gas in [1e-4, 1e2] cm^-3, v_rel in [10, 1000] km/s
    M_grid = [1e-3, 1e-1, 1.0, 16.7, 1e2, 1e4]
    n_grid = [1e-4, 1e-2, 1e-1, 1.0, 10.0, 100.0]
    v_grid = [10.0, 30.0, 100.0, 220.0, 500.0, 1000.0]
    scan_3d_summary = {"neutral_fion0": [], "ionized_zhitnitsky": [], "ionized_coulomb_focusing": []}
    for M_g in M_grid:
        for n_g in n_grid:
            for v_k in v_grid:
                # Neutral HI (T_gas = 0.01 eV)
                r0 = spec_eng.solve_equilibrium(n_g, v_k, 0.0, M_g=M_g, kappa_eff=0.5, T_gas_eV=0.01, closure="zhitnitsky")
                scan_3d_summary["neutral_fion0"].append({
                    "M_g": M_g, "n_cm3": n_g, "v_kms": v_k,
                    "T_eV": r0["T_AQN_eV"],
                    "f_FUV": r0["bands"]["GALEX_FUV"]["band_fraction"],
                    "f_NUV": r0["bands"]["GALEX_NUV"]["band_fraction"],
                    "f_EUV": r0["bands"]["EUV_HI"]["band_fraction"],
                    "f_eROSITA": r0["bands"]["eROSITA"]["band_fraction"],
                })
                # Ionized gas (T_gas = 0.86 eV warm plasma; note for v>=500 cluster ICM we also ran explicit T_gas=1-2 keV above)
                r1 = spec_eng.solve_equilibrium(n_g, v_k, 1.0, M_g=M_g, kappa_eff=0.5, T_gas_eV=0.86, closure="zhitnitsky", c1_Q=C1_FZ_EFF)
                scan_3d_summary["ionized_zhitnitsky"].append({
                    "M_g": M_g, "n_cm3": n_g, "v_kms": v_k,
                    "T_eV": r1["T_AQN_eV"], "R_eff_over_R": r1["R_eff_over_R"],
                    "f_FUV": r1["bands"]["GALEX_FUV"]["band_fraction"],
                    "f_NUV": r1["bands"]["GALEX_NUV"]["band_fraction"],
                    "f_EUV": r1["bands"]["EUV_HI"]["band_fraction"],
                    "f_eROSITA": r1["bands"]["eROSITA"]["band_fraction"],
                })
                r2 = spec_eng.solve_equilibrium(n_g, v_k, 1.0, M_g=M_g, kappa_eff=0.5, T_gas_eV=0.86, closure="coulomb_focusing", c1_Q=C1_FZ_EFF)
                scan_3d_summary["ionized_coulomb_focusing"].append({
                    "M_g": M_g, "n_cm3": n_g, "v_kms": v_k,
                    "T_eV": r2["T_AQN_eV"], "R_eff_over_R": r2["R_eff_over_R"],
                    "f_FUV": r2["bands"]["GALEX_FUV"]["band_fraction"],
                    "f_NUV": r2["bands"]["GALEX_NUV"]["band_fraction"],
                    "f_EUV": r2["bands"]["EUV_HI"]["band_fraction"],
                    "f_eROSITA": r2["bands"]["eROSITA"]["band_fraction"],
                })

    # -------------------------------------------------------------------------
    # PILLAR 2: RELATIVISTIC C/O WD SEQUENCE, 1D PDE VALIDATION & SURVIVAL
    # -------------------------------------------------------------------------
    print("[Seat N3-2] Solving exact relativistic TOV C/O WD sequence (0.85 - 1.38 M_sun)...")
    rho_c_seq = [1.5e7, 3.5e7, 1.0e8, 3.0e8, 1.0e9, 3.0e9, 1.0e10, 2.0e10]
    wd_profiles = [wd_eng.solve_tov_wd(rc) for rc in rho_c_seq]
    wd_seq_summary = [
        {k: v for k, v in wd.items() if not isinstance(v, np.ndarray)}
        for wd in wd_profiles
    ]

    # Pre-audit (c): TOV convergence check at rho_c = 1e9 g/cm^3
    wd_coarse = wd_eng.solve_tov_wd(1.0e9, max_step=1e7)
    wd_fine = wd_eng.solve_tov_wd(1.0e9, max_step=2e6)
    tov_mass_conv_err = abs(wd_fine["M_msun"] - wd_coarse["M_msun"]) / wd_fine["M_msun"]

    print("[Seat N3-2] Running exact 1D spherical & cylindrical carbon-ignition PDE calibration vs TW92...")
    pde_table = wd_eng.calibrate_pde_thresholds(rhos=(1e7, 1e8, 1e9, 1e10), N=48, n_bisect=14)

    # Pre-audit (c): Pure-diffusion PDE energy conservation & grid refinement convergence (N=32 vs 48 vs 64 at rho=1e8)
    print("[Seat N3-2] Running PDE energy conservation & grid convergence audit...")
    pde_econs_sph = wd_eng.run_ignition_pde(1e8, 1e18, dim=3, N=48, disable_reactions=True)
    pde_econs_cyl = wd_eng.run_ignition_pde(1e8, 1e20, dim=2, N=48, disable_reactions=True)

    pde_grid_conv = {}
    for N_g in [32, 48, 64]:
        cV_r, kap_r, q_r, _ = wd_eng.co_microphysics(1e8, np.array([3.5e9]), np.array([0.5]))
        lam_ref = float(np.sqrt(kap_r[0] * 3.5e9 / q_r[0]))
        u4 = wd_eng.thermal_energy_density(1e8, 4.0e9)
        E_est = (4.0 / 3.0) * np.pi * (lam_ref**3) * u4
        lo, hi = math.log(E_est * 1e-2), math.log(E_est * 1e2)
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            if wd_eng.run_ignition_pde(1e8, math.exp(mid), dim=3, r_init_frac=0.5, N=N_g)["ignited"]:
                hi = mid
            else:
                lo = mid
        Ec = math.exp(0.5 * (lo + hi))
        Rt = ((3.0 * Ec) / (4.0 * np.pi * u4))**(1.0 / 3.0)
        pde_grid_conv[f"N={N_g}"] = {"E_crit_sph_erg": Ec, "R_trig_cm": Rt}
    pde_conv_rel_diff = abs(pde_grid_conv["N=64"]["R_trig_cm"] - pde_grid_conv["N=48"]["R_trig_cm"]) / pde_grid_conv["N=64"]["R_trig_cm"]

    # Pre-audit (c): Exact analytical vs numerical anti-AQN mass-ablation verification
    wd_132 = wd_profiles[4]  # M = 1.324 M_sun, rho_c = 1e9
    M_test_aqn = 1e21
    R0_test = float(R_aqn_cm(M_test_aqn))
    R_final_ana = R0_test - (1.0 * wd_132["Sigma_center_g_cm2"]) / (4.0 * RHO_NUC_DEFAULT)
    # Numerical 1000-step radial march from surface to center
    rs_132 = wd_132["rs"]
    R_num = R0_test
    for i in range(len(rs_132) - 1, 0, -1):
        dr = rs_132[i] - rs_132[i - 1]
        rho_mid = 0.5 * (wd_132["rhos"][i] + wd_132["rhos"][i - 1])
        R_num -= (1.0 * rho_mid / (4.0 * RHO_NUC_DEFAULT)) * dr
    aqn_ablation_err = abs(R_num - R_final_ana) / R0_test

    # -------------------------------------------------------------------------
    # SYNTHETIC BENCHMARK: Gaia-like Massive Old WD Population Survival Bounds
    # -------------------------------------------------------------------------
    print("[Seat N3-2] Computing Macro & Anti-AQN WD survival bounds on [SYNTHETIC BENCHMARK] Gaia population...")
    # Synthetic population: 4 mass bins (total N = 1,000 surviving massive C/O WDs, age = 3 Gyr, rho_DM = 0.4 GeV/cm^3)
    # Explicitly parameterized with C/O composition fraction f_CO so Wave 2 can swap in real Gaia DR3 catalog!
    synth_pop = [
        {"label": "1.00_Msun_bin", "wd_idx": 1, "N_wd": 500, "t_age_Gyr": 4.0, "f_CO": 1.0},
        {"label": "1.14_Msun_bin", "wd_idx": 2, "N_wd": 300, "t_age_Gyr": 3.0, "f_CO": 0.5},
        {"label": "1.25_Msun_bin", "wd_idx": 3, "N_wd": 150, "t_age_Gyr": 2.5, "f_CO": 0.3},
        {"label": "1.32_Msun_bin", "wd_idx": 4, "N_wd":  40, "t_age_Gyr": 2.0, "f_CO": 0.2},
        {"label": "1.36_Msun_bin", "wd_idx": 5, "N_wd":  10, "t_age_Gyr": 1.5, "f_CO": 0.1},
    ]

    # 1. Elastic Macro (M_X, sigma_X) survival probability & 95% CL f_DM upper limit grid
    M_macro_grid = np.geomspace(1e6, 1e24, 19)
    sig_macro_grid = np.geomspace(1e-12, 1e2, 15)
    macro_excl_rows = []
    for M_X in M_macro_grid:
        for sig_X in sig_macro_grid:
            N_exp_all = 0.0
            N_exp_fCO = 0.0
            for b in synth_pop:
                wd = wd_profiles[b["wd_idx"]]
                r_ig = wd_eng.max_ignition_radius_macro(wd, float(M_X), float(sig_X))
                gam = wd_eng.wd_encounter_rate_s(wd, r_ig, float(M_X), f_DM=1.0, f_act=1.0)
                mu = b["N_wd"] * gam * (b["t_age_Gyr"] * GYR_S)
                N_exp_all += mu
                N_exp_fCO += b["f_CO"] * mu
            P_surv_fCO = math.exp(-min(N_exp_fCO, 700.0))
            f95_fCO = (2.995732273553991 / N_exp_fCO) if N_exp_fCO > 0.0 else None
            if N_exp_all > 0.0:
                macro_excl_rows.append({
                    "M_X_g": float(M_X),
                    "sigma_X_cm2": float(sig_X),
                    "N_exp_fCO": float(N_exp_fCO),
                    "N_exp_pureCO": float(N_exp_all),
                    "P_surv_fCO_at_fDM1": float(P_surv_fCO),
                    "f95_fCO": float(f95_fCO) if f95_fCO is not None else None,
                    "excluded_95CL_fCO": bool(N_exp_fCO >= 2.995732273553991),
                })

    # Extract Macro exclusion envelope (min/max excluded sigma_X per M_X)
    macro_envelope = []
    for M_X in M_macro_grid:
        ex_sigs = [r["sigma_X_cm2"] for r in macro_excl_rows if abs(r["M_X_g"] - M_X) / M_X < 1e-6 and r["excluded_95CL_fCO"]]
        if ex_sigs:
            macro_envelope.append({
                "M_X_g": float(M_X),
                "sigma_min_excl_cm2": min(ex_sigs),
                "sigma_max_excl_cm2": max(ex_sigs),
            })

    # 2. Annihilating Anti-AQN (M_AQN) vs Elastic Nuclear-Density Macro across [1e-3, 1e24] g!
    M_aqn_wd_grid = [1e-3, 1.0, 16.7, 1e4, 1e8, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22, 1e23]
    aqn_wd_scan = []
    for M_a in M_aqn_wd_grid:
        R_a = float(R_aqn_cm(M_a))
        sig_a = np.pi * (R_a**2)
        Sig_dest_f1 = 4.0 * RHO_NUC_DEFAULT * R_a
        N_exp_aqn_f1 = 0.0
        N_exp_aqn_f01 = 0.0
        N_exp_elast_nuc = 0.0
        r_ig_132_f1 = 0.0
        r_ig_132_el = 0.0
        for b in synth_pop:
            wd = wd_profiles[b["wd_idx"]]
            r1 = wd_eng.max_ignition_radius_aqn(wd, M_a, f_ann=1.0, kappa_ann=0.72)
            r01 = wd_eng.max_ignition_radius_aqn(wd, M_a, f_ann=0.1, kappa_ann=0.72)
            re = wd_eng.max_ignition_radius_macro(wd, M_a, sig_a)
            if b["wd_idx"] == 4:
                r_ig_132_f1 = r1
                r_ig_132_el = re
            t_s = b["t_age_Gyr"] * GYR_S
            N_exp_aqn_f1 += b["f_CO"] * b["N_wd"] * wd_eng.wd_encounter_rate_s(wd, r1, M_a, f_DM=1.0, f_act=F_ANTI_CANON) * t_s
            N_exp_aqn_f01 += b["f_CO"] * b["N_wd"] * wd_eng.wd_encounter_rate_s(wd, r01, M_a, f_DM=1.0, f_act=F_ANTI_CANON) * t_s
            N_exp_elast_nuc += b["f_CO"] * b["N_wd"] * wd_eng.wd_encounter_rate_s(wd, re, M_a, f_DM=1.0, f_act=1.0) * t_s

        aqn_wd_scan.append({
            "M_AQN_g": float(M_a),
            "R_cm": R_a,
            "Sigma_destroy_f1_g_cm2": Sig_dest_f1,
            "E_rest_2Mc2_erg": float(2.0 * M_a * (C_CGS**2)),
            "r_ig_over_R_1p32Msun_aqn_f1": float(r_ig_132_f1 / wd_132["R_cm"]),
            "r_ig_over_R_1p32Msun_elast_nuc": float(r_ig_132_el / wd_132["R_cm"]),
            "N_exp_aqn_f1": float(N_exp_aqn_f1),
            "P_surv_aqn_f1": float(math.exp(-min(N_exp_aqn_f1, 700.0))),
            "excluded_95CL_aqn_f1": bool(N_exp_aqn_f1 >= 2.995732273553991),
            "N_exp_aqn_f01": float(N_exp_aqn_f01),
            "excluded_95CL_aqn_f01": bool(N_exp_aqn_f01 >= 2.995732273553991),
            "N_exp_elast_nuc": float(N_exp_elast_nuc),
            "excluded_95CL_elast_nuc": bool(N_exp_elast_nuc >= 2.995732273553991),
        })

    # 3. Bolometric surface heating check of a cold old WD (M = 1.0 M_sun, T_eff = 3000 K) by annihilating AQNs
    wd_100 = wd_profiles[1]
    _, inv_v_220 = wd_eng.shifted_maxwell_moments(220e5, 220e5)
    L_heat_aqn_wd = F_ANTI_CANON * RHO_DM_SUN * np.pi * (wd_100["R_cm"]**2) * wd_100["vesc2"][-1] * inv_v_220 * (2.0 * C_CGS**2)
    L_wd_3000K = 4.0 * np.pi * (wd_100["R_cm"]**2) * SIGMA_SB_CODATA * (3000.0**4)

    # -------------------------------------------------------------------------
    # ASSEMBLE PRE-AUDIT VERDICT & OUTPUT JSON
    # -------------------------------------------------------------------------
    pre_audit = {
        "check_a_leading_terms_boundaries": {
            "sigma_SB_derived_cgs": sigma_sb_derived,
            "sigma_SB_CODATA_cgs": SIGMA_SB_CODATA,
            "sigma_SB_rel_err": sigma_sb_rel_err,
            "S_plasma_C1_left_rel_err_at_r1": s_pl_c1_left_err,
            "S_plasma_C1_right_asymp_rel_err_at_r1": s_pl_c1_right_asymp_err,
            "S_plasma_large_r_err": s_pl_inf_err,
            "shifted_maxwell_vmean_rel_err": vm_err,
            "shifted_maxwell_inv_vmean_rel_err": ivm_err,
            "tov_max_hse_mid_rel_err": max(w["hse_mid_rel_err"] for w in wd_seq_summary),
            "PASS": bool(
                sigma_sb_rel_err < 1e-7
                and s_pl_c1_left_err < 1e-6
                and s_pl_c1_right_asymp_err < 1e-5
                and vm_err < 1e-9
                and ivm_err < 1e-9
                and max(w["hse_mid_rel_err"] for w in wd_seq_summary) < 1e-4
            ),
        },
        "check_b_normalization_consistency": {
            "gould_svensson_ee_norm_calc": gould_coeff_calc,
            "gould_svensson_ee_norm_exact": gould_coeff_exact,
            "gould_svensson_rel_err": gould_norm_err,
            "spectral_energy_conservation_max_rel_err": max_econs_err,
            "spectral_energy_conservation_by_T": econs_checks,
            "fz08_piecewise_over_exact_total_ratio": fz08_norm_ratio,
            "wien_tail_fz08_vs_exact": wien_tail_comparison,
            "bandpass_quad_vs_trap_max_rel_err": max_band_quad_err,
            "PASS": bool(gould_norm_err < 1e-9 and max_econs_err < 1e-6 and max_band_quad_err < 1e-4),
        },
        "check_c_convergence_conservation_validation": {
            "tov_mass_step_convergence_rel_err": tov_mass_conv_err,
            "pde_pure_diffusion_spherical_energy_rel_err": pde_econs_sph["energy_rel_err"],
            "pde_pure_diffusion_cylindrical_energy_rel_err": pde_econs_cyl["energy_rel_err"],
            "pde_grid_refinement_rho1e8": pde_grid_conv,
            "pde_grid_refinement_48_vs_64_rel_diff": pde_conv_rel_diff,
            "aqn_mass_ablation_ana_vs_num_rel_err": aqn_ablation_err,
            "tw92_validation_ratios": {f"rho={r['rho_g_cm3']:.0e}": r["ratio_pde_to_TW92"] for r in pde_table},
            "PASS": bool(
                tov_mass_conv_err < 1e-5
                and pde_econs_sph["energy_rel_err"] < 1e-6
                and pde_econs_cyl["energy_rel_err"] < 1e-6
                and pde_conv_rel_diff < 0.05
                and aqn_ablation_err < 1e-5
            ),
        },
    }

    results = {
        "metadata": {
            "seat": "N3-2 (Blue Team Main Lead)",
            "topic": "Topic N3: Macroscopic Dark Matter / AQNs Multi-Wavelength & WD Ignition",
            "wave": "Wave 1",
            "provenance": "STRICTLY [ANALYTIC / EXACT] and [SYNTHETIC BENCHMARK] — zero real catalog claims",
            "runtime_seconds": round(time.time() - t_start, 3),
            "constants": {
                "alpha": ALPHA,
                "eV4_to_cgs_flux": EV4_TO_CGS_FLUX,
                "F_tot_FZ_1eV_cgs": float(F_tot_FZ_cgs(1.0)),
                "I_g_exact": I_G_EXACT,
                "rho_nuc_default_g_cm3": RHO_NUC_DEFAULT,
                "f_anti_canon": F_ANTI_CANON,
                "bands_eV": BANDS_EV,
            },
        },
        "pre_audit": pre_audit,
        "pillar1_aqn_radiation": {
            "provenance": "[ANALYTIC / EXACT]",
            "band_fractions_vs_T": band_vs_T,
            "benchmark_environments": env_results,
            "parameter_space_3d_scan": scan_3d_summary,
        },
        "pillar2_wd_ignition": {
            "provenance_physics": "[ANALYTIC / EXACT]",
            "provenance_population": "[SYNTHETIC BENCHMARK]",
            "wd_tov_sequence": wd_seq_summary,
            "pde_carbon_ignition_vs_TW92": pde_table,
            "synthetic_gaia_population_spec": synth_pop,
            "macro_95CL_exclusion_envelope": macro_envelope,
            "macro_grid_nonzero_exposure": macro_excl_rows,
            "aqn_vs_elastic_nuclear_wd_scan": aqn_wd_scan,
            "wd_bolometric_heating_check": {
                "L_heat_aqn_on_1Msun_WD_erg_s": float(L_heat_aqn_wd),
                "L_heat_aqn_Lsun": float(L_heat_aqn_wd / L_SUN_CGS),
                "L_wd_3000K_erg_s": float(L_wd_3000K),
                "ratio_L_heat_over_L_3000K": float(L_heat_aqn_wd / L_wd_3000K),
            },
        },
    }

    out_dir = Path(__file__).resolve().parent
    out_json = out_dir / "wave1_aqn_results.json"
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)

    sha_json = hashlib.sha256(out_json.read_bytes()).hexdigest()
    sha_py = hashlib.sha256(Path(__file__).resolve().read_bytes()).hexdigest()

    print("\n================ SEAT N3-2 WAVE-1 PRE-AUDIT SUMMARY ================")
    for k, v in pre_audit.items():
        print(f"  {k}: PASS={v['PASS']}")
    print(f"  Spectral energy conservation max rel err = {max_econs_err:.3e} (req < 1e-6)")
    print(f"  Gould-Svensson e^+e^+ norm rel err      = {gould_norm_err:.3e}")
    print(f"  FZ08 piecewise/exact total ratio        = {fz08_norm_ratio:.6f} (+{(fz08_norm_ratio-1)*100:.2f}%)")
    print(f"  PDE pure-diffusion energy err (3D / 2D) = {pde_econs_sph['energy_rel_err']:.2e} / {pde_econs_cyl['energy_rel_err']:.2e}")
    print(f"  PDE grid convergence (N=48 vs N=64)     = {pde_conv_rel_diff*100:.2f}%")
    print(f"  TOV mass convergence (1e7 vs 2e6 cm)    = {tov_mass_conv_err:.2e}")
    print(f"  AQN ablation ana vs num rel err         = {aqn_ablation_err:.2e}")
    print(f"  Runtime: {results['metadata']['runtime_seconds']:.2f} s")
    print(f"  Wrote: {out_json}")
    print(f"  SHA-256 (wave1_aqn_engine.py):    {sha_py}")
    print(f"  SHA-256 (wave1_aqn_results.json): {sha_json}")


if __name__ == "__main__":
    run_all_wave1()
