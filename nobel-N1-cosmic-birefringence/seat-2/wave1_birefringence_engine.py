"""
Wave 1 First-Principles Multi-Frequency Cosmic Birefringence & 3D Dust-EB Engine
================================================================================
Seat N1-2 (Blue Team Main Lead) — Topic N1: Cosmic Birefringence
Workspace: d:\\AIForMath\\projects\\astro-new-physics\\nobel-N1-cosmic-birefringence\\seat-2\\

STRICT PROVENANCE NOTICE:
- All sky spectra and noise curves generated inside this Wave 1 verification
  script are SYNTHETIC fiducial/benchmark realizations calibrated to published
  Planck 2018 / ACT DR6 / WMAP nominal parameters. Zero real sky-map data are
  claimed in Wave 1; the MultiFreqDataset container natively supports per-bin
  channel masks (different l_min/l_max across WMAP, Planck PR4, ACT DR6) so it
  can directly ingest Seat N1-1's real public cross-spectra and covariances in Wave 2.

Physical Conventions (Explicit):
- Polarization angle convention: Standard CMB / COSMO / HEALPix convention,
    (Q +/- i U)_obs = (Q +/- i U)_true * exp(+/- 2 i theta),
  equivalently
    E^o = E cos(2 theta) - B sin(2 theta),
    B^o = E sin(2 theta) + B cos(2 theta),
  so a positive rotation theta > 0 yields positive C_l^{EB,o} = +0.5 sin(4 theta) (C_l^{EE} - C_l^{BB}).
  (In IAU convention, U_IAU = -U_COSMO, which flips the sign of theta and C_l^{EB}.)
- Units:
  - Power spectra C_l and bandpowers D_l = l(l+1) C_l / (2 pi): uK_CMB^2.
  - Angles (alpha_i, beta_i, psi_l): internal radians; reported in degrees.
  - Frequencies nu_i: GHz.
"""

from __future__ import annotations

import os

# Hardware safety: enforce 2-thread CPU cap before NumPy/SciPy BLAS init
for _var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "2")

import json
import math
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import integrate, linalg, optimize

# =============================================================================
# 1. Exact Physical Constants & SED Conversions (uK_CMB Thermodynamic Units)
# =============================================================================

H_PLANCK = 6.62607015e-34       # J s (exact SI)
K_BOLTZ = 1.380649e-23          # J K^-1 (exact SI)
C_LIGHT = 2.99792458e8          # m s^-1 (exact SI)
T_CMB = 2.7255                  # K (Fixsen 2009)
ALPHA_EM = 1.0 / 137.035999084  # fine-structure constant
RAD2DEG = 180.0 / math.pi
DEG2RAD = math.pi / 180.0


def _x_planck(nu_ghz: np.ndarray, T: float) -> np.ndarray:
    nu_hz = np.asarray(nu_ghz, dtype=np.float64) * 1e9
    return (H_PLANCK * nu_hz) / (K_BOLTZ * T)


def planck_B_nu(nu_ghz: np.ndarray, T: float) -> np.ndarray:
    """Exact Planck specific intensity B_nu(T) [W m^-2 Hz^-1 sr^-1]."""
    nu_hz = np.asarray(nu_ghz, dtype=np.float64) * 1e9
    x = _x_planck(nu_ghz, T)
    return (2.0 * H_PLANCK * nu_hz**3 / C_LIGHT**2) / np.expm1(x)


def planck_dBdT_cmb(nu_ghz: np.ndarray, T: float = T_CMB) -> np.ndarray:
    """Exact dB_nu/dT evaluated at T_CMB [W m^-2 Hz^-1 sr^-1 K^-1]."""
    nu_hz = np.asarray(nu_ghz, dtype=np.float64) * 1e9
    x = _x_planck(nu_ghz, T)
    ex = np.exp(x)
    return (2.0 * K_BOLTZ * nu_hz**2 / C_LIGHT**2) * (x**2 * ex) / (np.expm1(x) ** 2)


def rj_to_cmb_factor(nu_ghz: np.ndarray, T: float = T_CMB) -> np.ndarray:
    """Exact conversion dT_CMB / dT_RJ = (e^x - 1)^2 / (x^2 e^x). Limit -> 1 as nu -> 0."""
    x = _x_planck(nu_ghz, T)
    return (np.expm1(x) ** 2) / (x**2 * np.exp(x))


def mbb_sed_cmb(
    nu_ghz: np.ndarray,
    beta_d: float = 1.54,
    T_d: float = 19.6,
    nu0_ghz: float = 353.0,
) -> np.ndarray:
    """Modified blackbody dust SED in uK_CMB units, normalized to 1 at nu0_ghz."""
    nu = np.asarray(nu_ghz, dtype=np.float64)
    I_ratio = (nu / nu0_ghz) ** beta_d * (planck_B_nu(nu, T_d) / planck_B_nu(np.array([nu0_ghz]), T_d)[0])
    g_ratio = planck_dBdT_cmb(np.array([nu0_ghz]))[0] / planck_dBdT_cmb(nu)
    return I_ratio * g_ratio


def mbb_d_beta_sed_cmb(
    nu_ghz: np.ndarray,
    beta_d: float = 1.54,
    T_d: float = 19.6,
    nu0_ghz: float = 353.0,
) -> np.ndarray:
    """First-order spectral-index moment SED: df_d / d(beta_d) = f_d(nu) * ln(nu / nu0)."""
    nu = np.asarray(nu_ghz, dtype=np.float64)
    return mbb_sed_cmb(nu, beta_d=beta_d, T_d=T_d, nu0_ghz=nu0_ghz) * np.log(nu / nu0_ghz)


def synchrotron_sed_cmb(
    nu_ghz: np.ndarray,
    beta_s: float = -3.1,
    nu0_ghz: float = 30.0,
) -> np.ndarray:
    """Power-law synchrotron SED in uK_CMB units, normalized to 1 at nu0_ghz."""
    nu = np.asarray(nu_ghz, dtype=np.float64)
    t_rj = (nu / nu0_ghz) ** beta_s
    conv = rj_to_cmb_factor(nu) / rj_to_cmb_factor(np.array([nu0_ghz]))[0]
    return t_rj * conv


# =============================================================================
# 2. Exact Fiducial CMB Spectra & Axion Dark Energy Multipole Tomography
# =============================================================================

def fiducial_cmb_spectra_template(ell: np.ndarray) -> Dict[str, np.ndarray]:
    """
    SYNTHETIC fiducial LCDM-like CMB polarization power spectra C_l [uK_CMB^2],
    calibrated to Planck 2018 (tau=0.054, A_s=2.1e-9, lensing B-mode peak ~5 uK-arcmin).
    Decomposes C_l^{EE,tot} = C_l^{EE,rec} + C_l^{EE,reio} with w_rec(l) + w_reio(l) == 1.
    """
    el = np.asarray(ell, dtype=np.float64)
    pref = 2.0 * np.pi / (el * (el + 1.0))

    # Reionization bump in D_l^{EE,reio} [uK^2]: peaks near l ~ 4-6 at ~0.042 uK^2 for tau=0.054
    Dl_reio = 0.042 * (el / 5.0) ** 2.2 * np.exp(-((el / 7.5) ** 1.6))

    # Recombination acoustic peaks in D_l^{EE,rec} [uK^2]:
    env = 42.0 * (el / 1000.0) ** 1.15 * np.exp(-((el / 1380.0) ** 1.35))
    osc = 0.52 + 0.48 * np.sin(np.pi * (el - 45.0) / 302.0) ** 2
    low_l_cut = (el / 90.0) ** 3.2 / (1.0 + (el / 90.0) ** 3.2)
    Dl_rec = env * osc * low_l_cut + 0.002 * (el / 20.0) ** 2 * np.exp(-el / 80.0)

    # Lensing B-mode D_l^{BB,lens} [uK^2]: peaks near l ~ 1000 at ~0.048 uK^2
    Dl_bb_lens = 0.048 * (el / 1000.0) ** 2.0 / (1.0 + 0.55 * (el / 1000.0) ** 2.7) ** 1.35

    Cl_ee_rec = Dl_rec * pref
    Cl_ee_reio = Dl_reio * pref
    Cl_ee_tot = Cl_ee_rec + Cl_ee_reio
    Cl_bb = Dl_bb_lens * pref

    w_rec = Cl_ee_rec / Cl_ee_tot
    w_reio = Cl_ee_reio / Cl_ee_tot
    assert np.allclose(w_rec + w_reio, 1.0, atol=1e-15), "Visibility weights must sum to 1!"

    return {
        "ell": el,
        "Cl_EE": Cl_ee_tot,
        "Cl_EE_rec": Cl_ee_rec,
        "Cl_EE_reio": Cl_ee_reio,
        "Cl_BB": Cl_bb,
        "w_rec": w_rec,
        "w_reio": w_reio,
    }


def solve_axion_tomography(
    Omega_m0: float = 0.315,
    Omega_r0: float = 9.2e-5,
    z_rec: float = 1090.0,
    z_reio: float = 7.7,
) -> Dict[str, object]:
    """
    First-principles cosmological background ODE & kinetic integral for:
      1) Canonical non-phantom thawing CPL dark energy w(z) = max(-1, w0 + wa * z/(1+z))
         connecting DESI-like evolving w(z) to Delta_phi(z)/M_Pl and R_tomo = beta_reio / beta_rec.
      2) Ultralight axion scalar field phi'' + 3 H phi' + m^2 phi = 0 across m/H0 in [0.5, 1000],
         computing exact R_tomo(m_phi) = [phi(0) - phi(z_reio)] / [phi(0) - phi(z_rec)].
    """
    Omega_de0 = 1.0 - Omega_m0 - Omega_r0

    def cpl_excursion(w0: float, wa: float, z_max: float) -> float:
        zs = np.concatenate(([0.0], np.geomspace(1e-4, z_max, 2500)))
        ws = np.maximum(-1.0, w0 + wa * zs / (1.0 + zs))
        integrand_f = 3.0 * (1.0 + ws) / (1.0 + zs)
        log_f = integrate.cumulative_trapezoid(integrand_f, zs, initial=0.0)
        f_de = np.exp(log_f)
        E2 = Omega_r0 * (1.0 + zs) ** 4 + Omega_m0 * (1.0 + zs) ** 3 + Omega_de0 * f_de
        Omega_de_z = Omega_de0 * f_de / E2
        dphi_dz = np.sqrt(np.maximum(0.0, 3.0 * Omega_de_z * (1.0 + ws))) / (1.0 + zs)
        return float(integrate.trapezoid(dphi_dz, zs))

    cpl_models = {}
    for label, (w0, wa) in {
        "thawing_mild_w0=-0.90_wa=-0.10": (-0.90, -0.10),
        "thawing_DESI_like_w0=-0.82_wa=-0.50_nonphantom": (-0.82, -0.50),
        "constant_w=-0.85": (-0.85, 0.0),
        "tracker_w=-0.70_wa=+0.20": (-0.70, 0.20),
    }.items():
        dphi_reio = cpl_excursion(w0, wa, z_reio)
        dphi_rec = cpl_excursion(w0, wa, z_rec)
        R_tomo = dphi_reio / dphi_rec if dphi_rec > 0 else float("nan")
        g_Mpl_for_028deg = (2.0 * 0.28 * DEG2RAD) / dphi_rec if dphi_rec > 0 else float("nan")
        cpl_models[label] = {
            "w0": w0,
            "wa": wa,
            "delta_phi_reio_Mpl": dphi_reio,
            "delta_phi_rec_Mpl": dphi_rec,
            "R_tomo_reio_over_rec": R_tomo,
            "g_phigamma_Mpl_for_beta_0p28deg": g_Mpl_for_028deg,
        }

    def E_sq(N: float) -> float:
        return Omega_r0 * math.exp(-4.0 * N) + Omega_m0 * math.exp(-3.0 * N) + Omega_de0

    def dlnH_dN(N: float) -> float:
        e2 = E_sq(N)
        de2 = -4.0 * Omega_r0 * math.exp(-4.0 * N) - 3.0 * Omega_m0 * math.exp(-3.0 * N)
        return 0.5 * de2 / e2

    N_ini = -math.log(1.0 + 3000.0)
    N_rec = -math.log(1.0 + z_rec)
    N_reio = -math.log(1.0 + z_reio)
    N_0 = 0.0
    H0_eV = 1.438e-33  # H0 = 67.4 km/s/Mpc

    axion_scan = []
    for m_over_H0 in [0.5, 1.5, 3.0, 10.0, 30.0, 100.0, 300.0, 1000.0]:
        def rhs(N: float, y: np.ndarray) -> np.ndarray:
            phi, dphi = y
            e2 = E_sq(N)
            ddphi = -(3.0 + dlnH_dN(N)) * dphi - (m_over_H0**2 / e2) * phi
            return np.array([dphi, ddphi])

        sol = integrate.solve_ivp(
            rhs, (N_ini, N_0), np.array([1.0, 0.0]),
            t_eval=[N_rec, N_reio, N_0], method="DOP853", rtol=1e-10, atol=1e-12,
        )
        assert sol.success
        phi_rec, phi_reio, phi_0 = sol.y[0]
        dphi_rec = phi_0 - phi_rec
        dphi_reio = phi_0 - phi_reio
        R_tomo = float(dphi_reio / dphi_rec) if abs(dphi_rec) > 1e-12 else float("nan")
        axion_scan.append({
            "m_over_H0": m_over_H0,
            "m_phi_eV": m_over_H0 * H0_eV,
            "phi_rec": float(phi_rec),
            "phi_reio": float(phi_reio),
            "phi_0": float(phi_0),
            "R_tomo_reio_over_rec": R_tomo,
        })

    return {
        "prefactor_deg_per_c_dphi_over_fa": (ALPHA_EM / (4.0 * math.pi)) * RAD2DEG,
        "cpl_thawing_models": cpl_models,
        "ultralight_axion_ode_scan": axion_scan,
    }


# =============================================================================
# 3. Exact Multi-Frequency Rotation Algebra, Per-Bin Beam Masking & Wishart Cov
# =============================================================================

def rot2(theta: float) -> np.ndarray:
    """Exact 2x2 SO(2) polarization rotation matrix R(theta) for (E, B)^T."""
    c, s = math.cos(theta), math.sin(theta)
    return np.array([[c, -s], [s, c]], dtype=np.float64)


def exact_observed_pol_matrix(
    C_cmb_ee: float,
    C_cmb_bb: float,
    C_fg_mat: np.ndarray,
    alpha_i: float,
    alpha_j: float,
    beta_i: float,
    beta_j: float,
) -> np.ndarray:
    """
    Exact finite-angle observed 2x2 cross-spectrum matrix between channel i and j:
      C^{ij,o} = R(2(alpha_i+beta_i)) C^CMB R(-2(alpha_j+beta_j))
                 + R(2 alpha_i) C^{ij,fg} R(-2 alpha_j).
    """
    C_cmb = np.array([[C_cmb_ee, 0.0], [0.0, C_cmb_bb]], dtype=np.float64)
    return (
        rot2(2.0 * (alpha_i + beta_i)) @ C_cmb @ rot2(-2.0 * (alpha_j + beta_j))
        + rot2(2.0 * alpha_i) @ C_fg_mat @ rot2(-2.0 * alpha_j)
    )


def sym_pinv(F: np.ndarray, rtol: float = 1e-12) -> np.ndarray:
    """Exact symmetric spectral Moore-Penrose pseudoinverse (SciPy-version independent)."""
    evals, evecs = linalg.eigh(F)
    max_ev = float(np.max(evals)) if len(evals) > 0 else 1.0
    thresh = rtol * max(max_ev, 1.0)
    inv_evals = np.where(evals > thresh, 1.0 / np.where(evals > thresh, evals, 1.0), 0.0)
    cov = (evecs * inv_evals) @ evecs.T
    return 0.5 * (cov + cov.T)


@dataclass
class BinData:
    """Per-multipole-bin active-pair cross-spectrum container (supports mismatched l-ranges across experiments!)."""
    ell: float
    delta_ell: float
    pairs: List[Tuple[int, int]]
    obs_vec: np.ndarray              # shape (D_b,)
    cov_obs: np.ndarray              # shape (D_b, D_b)
    obs_slices: List[slice] = field(init=False)
    res_slices: List[slice] = field(init=False)
    n_obs: int = field(init=False)
    n_res: int = field(init=False)

    def __post_init__(self) -> None:
        self.obs_slices = []
        self.res_slices = []
        o_ptr, r_ptr = 0, 0
        for i, j in self.pairs:
            if i == j:
                self.obs_slices.append(slice(o_ptr, o_ptr + 3))
                self.res_slices.append(slice(r_ptr, r_ptr + 1))
                o_ptr += 3
                r_ptr += 1
            else:
                self.obs_slices.append(slice(o_ptr, o_ptr + 4))
                self.res_slices.append(slice(r_ptr, r_ptr + 2))
                o_ptr += 4
                r_ptr += 2
        self.n_obs = o_ptr
        self.n_res = r_ptr
        assert self.obs_vec.shape == (self.n_obs,)
        assert self.cov_obs.shape == (self.n_obs, self.n_obs)


@dataclass
class MultiFreqDataset:
    """
    Wave-2-ready multi-frequency CMB polarization cross-spectrum dataset.
    Supports heterogeneous multipole coverage per channel (e.g. WMAP l<=300, Planck l<=1500, ACT l<=2500).
    """
    name: str
    provenance: str
    channel_names: List[str]
    freqs_ghz: np.ndarray
    ell: np.ndarray
    delta_ell: np.ndarray
    f_sky: float
    include_auto: bool
    Cl_EE_cmb: np.ndarray
    Cl_BB_cmb: np.ndarray
    w_rec: np.ndarray
    w_reio: np.ndarray
    bins: List[BinData]
    sed_dust_1: np.ndarray
    sed_dust_2: np.ndarray
    dust_ell_template: np.ndarray
    alpha_prior_mean: Optional[np.ndarray] = None
    alpha_prior_sigma: Optional[np.ndarray] = None

    @property
    def n_nu(self) -> int:
        return len(self.freqs_ghz)

    @property
    def n_bins(self) -> int:
        return len(self.bins)

    @property
    def total_res_dim(self) -> int:
        return sum(b.n_res for b in self.bins)


def build_bin_orthogonal_annihilator(bdata: BinData, alphas: np.ndarray) -> np.ndarray:
    """Exact unimodular orthogonal symmetric/antisymmetric annihilator A_rot(alpha) for one bin."""
    A = np.zeros((bdata.n_res, bdata.n_obs), dtype=np.float64)
    for (i, j), osl, rsl in zip(bdata.pairs, bdata.obs_slices, bdata.res_slices):
        ai, aj = alphas[i], alphas[j]
        if i == j:
            c4, s4 = math.cos(4.0 * ai), math.sin(4.0 * ai)
            A[rsl.start, osl.start + 0] = -0.5 * s4
            A[rsl.start, osl.start + 1] = +0.5 * s4
            A[rsl.start, osl.start + 2] = c4
        else:
            cp, sp = math.cos(2.0 * (ai + aj)), math.sin(2.0 * (ai + aj))
            cm, sm = math.cos(2.0 * (aj - ai)), math.sin(2.0 * (aj - ai))
            A[rsl.start + 0, osl.start + 0] = -0.5 * sp
            A[rsl.start + 0, osl.start + 1] = +0.5 * sp
            A[rsl.start + 0, osl.start + 2] = +0.5 * cp
            A[rsl.start + 0, osl.start + 3] = +0.5 * cp
            A[rsl.start + 1, osl.start + 0] = -0.5 * sm
            A[rsl.start + 1, osl.start + 1] = -0.5 * sm
            A[rsl.start + 1, osl.start + 2] = +0.5 * cm
            A[rsl.start + 1, osl.start + 3] = -0.5 * cm
    return A


def build_bin_dA_dalpha(bdata: BinData, alphas: np.ndarray, n_nu: int) -> Dict[int, np.ndarray]:
    """Sparse dict mapping active channel index k -> exact analytic dA_rot / d(alpha_k) for one bin."""
    active_ch = sorted({ch for pair in bdata.pairs for ch in pair})
    dA_map = {k: np.zeros((bdata.n_res, bdata.n_obs), dtype=np.float64) for k in active_ch}
    for (i, j), osl, rsl in zip(bdata.pairs, bdata.obs_slices, bdata.res_slices):
        ai, aj = alphas[i], alphas[j]
        if i == j:
            c4, s4 = math.cos(4.0 * ai), math.sin(4.0 * ai)
            dA_map[i][rsl.start, osl.start + 0] = -2.0 * c4
            dA_map[i][rsl.start, osl.start + 1] = +2.0 * c4
            dA_map[i][rsl.start, osl.start + 2] = -4.0 * s4
        else:
            cp, sp = math.cos(2.0 * (ai + aj)), math.sin(2.0 * (ai + aj))
            cm, sm = math.cos(2.0 * (aj - ai)), math.sin(2.0 * (aj - ai))
            for k in (i, j):
                dA_map[k][rsl.start + 0, osl.start + 0] = -cp
                dA_map[k][rsl.start + 0, osl.start + 1] = +cp
                dA_map[k][rsl.start + 0, osl.start + 2] = -sp
                dA_map[k][rsl.start + 0, osl.start + 3] = -sp
            dA_map[j][rsl.start + 1, osl.start + 0] = -cm
            dA_map[j][rsl.start + 1, osl.start + 1] = -cm
            dA_map[j][rsl.start + 1, osl.start + 2] = -sm
            dA_map[j][rsl.start + 1, osl.start + 3] = +sm
            dA_map[i][rsl.start + 1, osl.start + 0] = +cm
            dA_map[i][rsl.start + 1, osl.start + 1] = +cm
            dA_map[i][rsl.start + 1, osl.start + 2] = +sm
            dA_map[i][rsl.start + 1, osl.start + 3] = -sm
    return dA_map


def build_bin_fg_design(bdata: BinData, alphas: np.ndarray) -> np.ndarray:
    """Exact foreground (EE_fg, BB_fg) nuisance design matrix U_b(alpha) satisfying A_rot @ U == 0."""
    U = np.zeros((bdata.n_obs, 2 * len(bdata.pairs)), dtype=np.float64)
    for k, ((i, j), osl) in enumerate(zip(bdata.pairs, bdata.obs_slices)):
        ai, aj = alphas[i], alphas[j]
        ci, si = math.cos(2.0 * ai), math.sin(2.0 * ai)
        cj, sj = math.cos(2.0 * aj), math.sin(2.0 * aj)
        if i == j:
            U[osl.start + 0, 2 * k + 0] = ci * cj
            U[osl.start + 1, 2 * k + 0] = si * sj
            U[osl.start + 2, 2 * k + 0] = ci * sj
            U[osl.start + 0, 2 * k + 1] = si * sj
            U[osl.start + 1, 2 * k + 1] = ci * cj
            U[osl.start + 2, 2 * k + 1] = -si * cj
        else:
            U[osl.start + 0, 2 * k + 0] = ci * cj
            U[osl.start + 1, 2 * k + 0] = si * sj
            U[osl.start + 2, 2 * k + 0] = ci * sj
            U[osl.start + 3, 2 * k + 0] = si * cj
            U[osl.start + 0, 2 * k + 1] = si * sj
            U[osl.start + 1, 2 * k + 1] = ci * cj
            U[osl.start + 2, 2 * k + 1] = -si * cj
            U[osl.start + 3, 2 * k + 1] = -ci * sj
    return U


def build_bin_minami_komatsu_J(bdata: BinData, alphas: np.ndarray) -> np.ndarray:
    """Invertible transformation J_MK(alpha) mapping (r_S, r_A) -> Minami-Komatsu (r_EB^MK, r_BE^MK)."""
    J = np.zeros((bdata.n_res, bdata.n_res), dtype=np.float64)
    for (i, j), rsl in zip(bdata.pairs, bdata.res_slices):
        ai, aj = alphas[i], alphas[j]
        if i == j:
            J[rsl.start, rsl.start] = 1.0 / math.cos(4.0 * ai)
        else:
            inv_cp = 1.0 / math.cos(2.0 * (ai + aj))
            inv_cm = 1.0 / math.cos(2.0 * (aj - ai))
            J[rsl.start + 0, rsl.start + 0] = inv_cp
            J[rsl.start + 0, rsl.start + 1] = inv_cm
            J[rsl.start + 1, rsl.start + 0] = inv_cp
            J[rsl.start + 1, rsl.start + 1] = -inv_cm
    return J


def exact_wishart_covariance_bin(
    C_tot_ee: np.ndarray,
    C_tot_bb: np.ndarray,
    C_tot_eb: np.ndarray,
    N_ee: np.ndarray,
    N_bb: np.ndarray,
    nu_modes: float,
    pairs: List[Tuple[int, int]],
    include_auto_split: bool = True,
) -> np.ndarray:
    """
    Exact Gaussian Wishart/Wick covariance for active channels in a single multipole bin.
    Uses exact 4*N_active split-map Wick contraction (i==j via split A x split B, i!=j via full-map cross),
    guaranteeing zero noise bias and exact positive-definiteness.
    """
    active = sorted({c for pair in pairs for c in pair})
    idx_map = {orig: loc for loc, orig in enumerate(active)}
    n_a = len(active)

    S = np.zeros((2 * n_a, 2 * n_a), dtype=np.float64)
    sub_ee = C_tot_ee[np.ix_(active, active)]
    sub_bb = C_tot_bb[np.ix_(active, active)]
    sub_eb = C_tot_eb[np.ix_(active, active)]
    S[:n_a, :n_a] = sub_ee
    S[n_a:, n_a:] = sub_bb
    S[:n_a, n_a:] = sub_eb
    S[n_a:, :n_a] = sub_eb.T
    N_full = np.diag(np.concatenate([N_ee[active], N_bb[active]]))

    obs_modes: List[Tuple[int, int]] = []
    for i, j in pairs:
        li, lj = idx_map[i], idx_map[j]
        if li == lj:
            obs_modes.extend([(li, li), (n_a + li, n_a + li), (li, n_a + li)])
        else:
            obs_modes.extend([(li, lj), (n_a + li, n_a + lj), (li, n_a + lj), (n_a + li, lj)])

    D = len(obs_modes)
    if include_auto_split:
        M4 = np.block([[S + 2.0 * N_full, S], [S, S + 2.0 * N_full]])
        MW = np.empty((D, 4 * n_a, 4 * n_a), dtype=np.float64)
        for a, (m1, m2) in enumerate(obs_modes):
            c1, c2 = m1 % n_a, m2 % n_a
            W = np.zeros((4 * n_a, 4 * n_a), dtype=np.float64)
            if c1 == c2:
                for a_s, b_s in ((0, 1), (1, 0)):
                    p1, p2 = a_s * 2 * n_a + m1, b_s * 2 * n_a + m2
                    W[p1, p2] += 0.25
                    W[p2, p1] += 0.25
            else:
                for a_s in (0, 1):
                    for b_s in (0, 1):
                        p1, p2 = a_s * 2 * n_a + m1, b_s * 2 * n_a + m2
                        W[p1, p2] += 0.125
                        W[p2, p1] += 0.125
            MW[a] = M4 @ W
        cov = (2.0 / nu_modes) * (MW.reshape(D, -1) @ np.swapaxes(MW, 1, 2).reshape(D, -1).T)
    else:
        M2 = S + N_full
        cov = np.zeros((D, D), dtype=np.float64)
        for a, (m1, m2) in enumerate(obs_modes):
            for b in range(a, D):
                n1, n2 = obs_modes[b]
                val = (M2[m1, n1] * M2[m2, n2] + M2[m1, n2] * M2[m2, n1]) / nu_modes
                cov[a, b] = cov[b, a] = val

    return 0.5 * (cov + cov.T)


# =============================================================================
# 4. Exact Model Parameterizations, Profile Likelihood & EIV-Debiased Fisher
# =============================================================================

def smooth_dust_ell_basis(ell: np.ndarray, n_modes: int = 1, ell_piv: float = 200.0) -> np.ndarray:
    x = np.log(np.asarray(ell, dtype=np.float64) / ell_piv)
    return np.vstack([x**k for k in range(n_modes)])


@dataclass
class ModelSpec:
    name: str
    beta_mode: str         # "zero", "isotropic", "tomographic", "powerlaw", "per_channel"
    dust_mode: str         # "none", "single_sed", "two_comp"
    n_dust_ell_modes: int = 1
    nu_ref_ghz: float = 150.0

    def param_names(self, dataset: MultiFreqDataset) -> List[str]:
        names = [f"alpha_{ch}" for ch in dataset.channel_names]
        if self.beta_mode == "zero":
            pass
        elif self.beta_mode == "isotropic":
            names.append("beta")
        elif self.beta_mode == "tomographic":
            names.extend(["beta_rec", "beta_reio"])
        elif self.beta_mode == "powerlaw":
            names.extend(["beta_0", "p_freq"])
        elif self.beta_mode == "per_channel":
            names.extend([f"beta_{ch}" for ch in dataset.channel_names])
        else:
            raise ValueError(f"Unknown beta_mode: {self.beta_mode}")

        if self.dust_mode == "single_sed":
            for k in range(self.n_dust_ell_modes):
                names.append(f"d_S11_k{k}")
        elif self.dust_mode == "two_comp":
            for comp in ("S11", "S22", "S12", "A12"):
                for k in range(self.n_dust_ell_modes):
                    names.append(f"d_{comp}_k{k}")
        return names

    def n_params(self, dataset: MultiFreqDataset) -> int:
        return len(self.param_names(dataset))


def unpack_params(
    theta: np.ndarray,
    spec: ModelSpec,
    dataset: MultiFreqDataset,
) -> Tuple[np.ndarray, np.ndarray, Dict[str, np.ndarray]]:
    n_nu, n_b = dataset.n_nu, dataset.n_bins
    ptr = 0
    alphas = theta[ptr : ptr + n_nu].copy()
    ptr += n_nu

    if spec.beta_mode == "zero":
        betas_bl = np.zeros((n_b, n_nu), dtype=np.float64)
    elif spec.beta_mode == "isotropic":
        betas_bl = np.full((n_b, n_nu), theta[ptr], dtype=np.float64)
        ptr += 1
    elif spec.beta_mode == "tomographic":
        b_l = dataset.w_rec * theta[ptr] + dataset.w_reio * theta[ptr + 1]
        betas_bl = np.repeat(b_l[:, None], n_nu, axis=1)
        ptr += 2
    elif spec.beta_mode == "powerlaw":
        b_nu = theta[ptr] * (dataset.freqs_ghz / spec.nu_ref_ghz) ** theta[ptr + 1]
        betas_bl = np.repeat(b_nu[None, :], n_b, axis=0)
        ptr += 2
    elif spec.beta_mode == "per_channel":
        betas_bl = np.repeat(theta[ptr : ptr + n_nu][None, :], n_b, axis=0)
        ptr += n_nu
    else:
        raise ValueError(spec.beta_mode)

    K = spec.n_dust_ell_modes
    dust_coeffs: Dict[str, np.ndarray] = {}
    if spec.dust_mode == "single_sed":
        dust_coeffs["S11"] = theta[ptr : ptr + K].copy()
        ptr += K
    elif spec.dust_mode == "two_comp":
        for comp in ("S11", "S22", "S12", "A12"):
            dust_coeffs[comp] = theta[ptr : ptr + K].copy()
            ptr += K
    assert ptr == len(theta)
    return alphas, betas_bl, dust_coeffs


def _bin_rhs_and_jac(
    b: int,
    theta: np.ndarray,
    alphas: np.ndarray,
    betas_bl: np.ndarray,
    dust_coeffs: Dict[str, np.ndarray],
    phi_l: Optional[np.ndarray],
    spec: ModelSpec,
    dataset: MultiFreqDataset,
    need_jac: bool,
) -> Tuple[np.ndarray, Optional[np.ndarray]]:
    bdata = dataset.bins[b]
    n_nu = dataset.n_nu
    n_p = spec.n_params(dataset)
    rhs = np.zeros(bdata.n_res, dtype=np.float64)
    J = np.zeros((bdata.n_res, n_p), dtype=np.float64) if need_jac else None

    d_minus = dataset.Cl_EE_cmb[b] - dataset.Cl_BB_cmb[b]
    d_plus = dataset.Cl_EE_cmb[b] + dataset.Cl_BB_cmb[b]
    f1, f2 = dataset.sed_dust_1, dataset.sed_dust_2
    tmpl = dataset.dust_ell_template[b]
    has_dust = len(dust_coeffs) > 0
    if has_dust:
        assert phi_l is not None
        S11 = float(dust_coeffs["S11"] @ phi_l[:, b]) * tmpl
        if spec.dust_mode == "two_comp":
            S22 = float(dust_coeffs["S22"] @ phi_l[:, b]) * tmpl
            S12 = float(dust_coeffs["S12"] @ phi_l[:, b]) * tmpl
            A12 = float(dust_coeffs["A12"] @ phi_l[:, b]) * tmpl
        else:
            S22 = S12 = A12 = 0.0
    else:
        S11 = S22 = S12 = A12 = 0.0

    # Precompute power-law beta derivatives if needed
    if need_jac and spec.beta_mode == "powerlaw":
        b0, p_exp = theta[n_nu], theta[n_nu + 1]
        ratio = dataset.freqs_ghz / spec.nu_ref_ghz
        db_db0 = ratio**p_exp
        db_dp = b0 * (ratio**p_exp) * np.log(ratio)
    else:
        db_db0 = db_dp = None

    K = spec.n_dust_ell_modes
    # Dust starting parameter index
    beta_count = {"zero": 0, "isotropic": 1, "tomographic": 2, "powerlaw": 2, "per_channel": n_nu}[spec.beta_mode]
    dust_ptr = n_nu + beta_count

    for (i, j), osl, rsl in zip(bdata.pairs, bdata.obs_slices, bdata.res_slices):
        bi, bj = betas_bl[b, i], betas_bl[b, j]
        if i == j:
            val_S = 0.5 * math.sin(4.0 * bi) * d_minus
            if has_dust:
                val_S += (f1[i] * f1[i]) * S11
                if spec.dust_mode == "two_comp":
                    val_S += (f2[i] * f2[i]) * S22 + (2.0 * f1[i] * f2[i]) * S12
            rhs[rsl.start] = val_S
        else:
            val_S = 0.5 * math.sin(2.0 * (bi + bj)) * d_minus
            val_A = 0.5 * math.sin(2.0 * (bj - bi)) * d_plus
            if has_dust:
                val_S += (f1[i] * f1[j]) * S11
                if spec.dust_mode == "two_comp":
                    val_S += (f2[i] * f2[j]) * S22 + (f1[i] * f2[j] + f2[i] * f1[j]) * S12
                    val_A += (f1[i] * f2[j] - f2[i] * f1[j]) * A12
            rhs[rsl.start + 0] = val_S
            rhs[rsl.start + 1] = val_A

        if need_jac:
            assert J is not None
            x = bdata.obs_vec[osl]
            ai, aj = alphas[i], alphas[j]
            if i == j:
                c4, s4 = math.cos(4.0 * ai), math.sin(4.0 * ai)
                J[rsl.start, i] = -2.0 * c4 * x[0] + 2.0 * c4 * x[1] - 4.0 * s4 * x[2]
            else:
                cp, sp = math.cos(2.0 * (ai + aj)), math.sin(2.0 * (ai + aj))
                cm, sm = math.cos(2.0 * (aj - ai)), math.sin(2.0 * (aj - ai))
                dS = -cp * (x[0] - x[1]) - sp * (x[2] + x[3])
                J[rsl.start + 0, i] = dS
                J[rsl.start + 0, j] = dS
                dA_dj = -cm * (x[0] + x[1]) - sm * (x[2] - x[3])
                J[rsl.start + 1, j] = dA_dj
                J[rsl.start + 1, i] = -dA_dj

            if spec.beta_mode == "isotropic":
                J[rsl.start + 0, n_nu] = -2.0 * math.cos(4.0 * bi) * d_minus
            elif spec.beta_mode == "tomographic":
                c4b = math.cos(4.0 * bi)
                J[rsl.start + 0, n_nu + 0] = -2.0 * c4b * d_minus * dataset.w_rec[b]
                J[rsl.start + 0, n_nu + 1] = -2.0 * c4b * d_minus * dataset.w_reio[b]
            elif spec.beta_mode == "powerlaw":
                assert db_db0 is not None and db_dp is not None
                if i == j:
                    c4b = math.cos(4.0 * bi)
                    J[rsl.start, n_nu + 0] = -2.0 * c4b * d_minus * db_db0[i]
                    J[rsl.start, n_nu + 1] = -2.0 * c4b * d_minus * db_dp[i]
                else:
                    cpb, cmb = math.cos(2.0 * (bi + bj)), math.cos(2.0 * (bj - bi))
                    J[rsl.start + 0, n_nu + 0] = -cpb * (db_db0[i] + db_db0[j]) * d_minus
                    J[rsl.start + 0, n_nu + 1] = -cpb * (db_dp[i] + db_dp[j]) * d_minus
                    J[rsl.start + 1, n_nu + 0] = -cmb * (db_db0[j] - db_db0[i]) * d_plus
                    J[rsl.start + 1, n_nu + 1] = -cmb * (db_dp[j] - db_dp[i]) * d_plus
            elif spec.beta_mode == "per_channel":
                if i == j:
                    J[rsl.start, n_nu + i] = -2.0 * math.cos(4.0 * bi) * d_minus
                else:
                    cpb, cmb = math.cos(2.0 * (bi + bj)), math.cos(2.0 * (bj - bi))
                    J[rsl.start + 0, n_nu + i] = -cpb * d_minus
                    J[rsl.start + 0, n_nu + j] = -cpb * d_minus
                    J[rsl.start + 1, n_nu + i] = +cmb * d_plus
                    J[rsl.start + 1, n_nu + j] = -cmb * d_plus

            if has_dust:
                assert phi_l is not None
                if spec.dust_mode == "single_sed":
                    for k in range(K):
                        J[rsl.start + 0, dust_ptr + k] = -(f1[i] * f1[j]) * phi_l[k, b] * tmpl
                elif spec.dust_mode == "two_comp":
                    for k in range(K):
                        J[rsl.start + 0, dust_ptr + 0 * K + k] = -(f1[i] * f1[j]) * phi_l[k, b] * tmpl
                        J[rsl.start + 0, dust_ptr + 1 * K + k] = -(f2[i] * f2[j]) * phi_l[k, b] * tmpl
                        J[rsl.start + 0, dust_ptr + 2 * K + k] = -(f1[i] * f2[j] + f2[i] * f1[j]) * phi_l[k, b] * tmpl
                        if i != j:
                            J[rsl.start + 1, dust_ptr + 3 * K + k] = -(f1[i] * f2[j] - f2[i] * f1[j]) * phi_l[k, b] * tmpl

    return rhs, J


def profile_chi2_grad_and_fisher(
    theta: np.ndarray,
    spec: ModelSpec,
    dataset: MultiFreqDataset,
    include_logdet_marg: bool = False,
    compute_fisher: bool = True,
    debias_eiv_fisher: bool = False,
) -> Tuple[float, np.ndarray, Optional[np.ndarray]]:
    """
    Single-pass exact evaluation of:
      - exact profile-likelihood chi^2 = sum_b v_b^T M_b(alpha)^-1 v_b (+ prior + optional ln det M_b),
      - exact analytic gradient d(chi^2)/dtheta (including -u^T (dM/dalpha) u),
      - exact GLS Fisher matrix F = sum_b J_b^T M_b^-1 J_b + F_prior, optionally minus the exact
        Errors-in-Variables noise-squared bias matrix (B_EIV)_{kl} = sum_b Tr[M_b^-1 (dA_k) Sigma_b (dA_l)^T]!
    """
    alphas, betas_bl, dust_coeffs = unpack_params(theta, spec, dataset)
    phi_l = smooth_dust_ell_basis(dataset.ell, n_modes=spec.n_dust_ell_modes) if len(dust_coeffs) > 0 else None

    n_p = spec.n_params(dataset)
    n_nu = dataset.n_nu
    total = 0.0
    grad = np.zeros(n_p, dtype=np.float64)
    F = np.zeros((n_p, n_p), dtype=np.float64) if compute_fisher else None

    for b, bdata in enumerate(dataset.bins):
        A = build_bin_orthogonal_annihilator(bdata, alphas)
        dA_map = build_bin_dA_dalpha(bdata, alphas, n_nu)
        rhs, J = _bin_rhs_and_jac(b, theta, alphas, betas_bl, dust_coeffs, phi_l, spec, dataset, need_jac=True)
        assert J is not None

        v = A @ bdata.obs_vec - rhs
        A_Sig = A @ bdata.cov_obs
        M = A_Sig @ A.T
        M = 0.5 * (M + M.T)

        c_fac, lower = linalg.cho_factor(M, lower=True, check_finite=False)
        u = linalg.cho_solve((c_fac, lower), v, check_finite=False)
        total += float(v @ u)
        grad += 2.0 * (J.T @ u)

        if compute_fisher:
            assert F is not None
            Minv_J = linalg.cho_solve((c_fac, lower), J, check_finite=False)
            F += J.T @ Minv_J
            if debias_eiv_fisher:
                # Exact EIV noise-squared bias subtraction: (B_EIV)_{kl} = Tr[M^-1 (dA_k Sigma dA_l^T)]
                # Precompute Minv_dA_k = M^-1 dA_k and dA_k_Sig = dA_k Sigma for active channels
                act = list(dA_map.keys())
                Minv_dA = {k: linalg.cho_solve((c_fac, lower), dA_map[k], check_finite=False) for k in act}
                dA_Sig = {k: dA_map[k] @ bdata.cov_obs for k in act}
                for idx_a, k in enumerate(act):
                    for l in act[idx_a:]:
                        eiv_kl = float(np.sum(Minv_dA[k] * dA_Sig[l]))
                        F[k, l] -= eiv_kl
                        if k != l:
                            F[l, k] -= eiv_kl

        Sig_AT_u = A_Sig.T @ u
        for k, dAk in dA_map.items():
            grad[k] -= 2.0 * float(Sig_AT_u @ (dAk.T @ u))

        if include_logdet_marg:
            total += 2.0 * float(np.sum(np.log(np.diag(c_fac))))
            Minv_A_Sig = linalg.cho_solve((c_fac, lower), A_Sig, check_finite=False)
            for k, dAk in dA_map.items():
                grad[k] += 2.0 * float(np.sum(Minv_A_Sig * dAk))

    if dataset.alpha_prior_sigma is not None:
        mean = np.zeros(n_nu) if dataset.alpha_prior_mean is None else dataset.alpha_prior_mean
        mask = np.isfinite(dataset.alpha_prior_sigma) & (dataset.alpha_prior_sigma > 0)
        if np.any(mask):
            diff = alphas[mask] - mean[mask]
            inv_var = 1.0 / (dataset.alpha_prior_sigma[mask] ** 2)
            total += float(np.sum((diff**2) * inv_var))
            grad[:n_nu][mask] += 2.0 * diff * inv_var
            if compute_fisher:
                assert F is not None
                for i in range(n_nu):
                    if mask[i]:
                        F[i, i] += 1.0 / (dataset.alpha_prior_sigma[i] ** 2)

    if compute_fisher:
        assert F is not None
        F = 0.5 * (F + F.T)
    return total, grad, F


def profile_chi2(
    theta: np.ndarray,
    spec: ModelSpec,
    dataset: MultiFreqDataset,
    include_logdet_marg: bool = False,
) -> float:
    alphas, betas_bl, dust_coeffs = unpack_params(theta, spec, dataset)
    phi_l = smooth_dust_ell_basis(dataset.ell, n_modes=spec.n_dust_ell_modes) if len(dust_coeffs) > 0 else None
    total = 0.0
    for b, bdata in enumerate(dataset.bins):
        A = build_bin_orthogonal_annihilator(bdata, alphas)
        rhs, _ = _bin_rhs_and_jac(b, theta, alphas, betas_bl, dust_coeffs, phi_l, spec, dataset, need_jac=False)
        v = A @ bdata.obs_vec - rhs
        M = A @ bdata.cov_obs @ A.T
        M = 0.5 * (M + M.T)
        c_fac, lower = linalg.cho_factor(M, lower=True, check_finite=False)
        u = linalg.cho_solve((c_fac, lower), v, check_finite=False)
        total += float(v @ u)
        if include_logdet_marg:
            total += 2.0 * float(np.sum(np.log(np.diag(c_fac))))
    if dataset.alpha_prior_sigma is not None:
        mean = np.zeros(dataset.n_nu) if dataset.alpha_prior_mean is None else dataset.alpha_prior_mean
        mask = np.isfinite(dataset.alpha_prior_sigma) & (dataset.alpha_prior_sigma > 0)
        if np.any(mask):
            total += float(np.sum(((alphas[mask] - mean[mask]) / dataset.alpha_prior_sigma[mask]) ** 2))
    return total


def embed_nested_init(
    parent_theta: np.ndarray,
    parent_spec: ModelSpec,
    child_spec: ModelSpec,
    dataset: MultiFreqDataset,
) -> np.ndarray:
    child_theta = np.zeros(child_spec.n_params(dataset), dtype=np.float64)
    p_names = parent_spec.param_names(dataset)
    c_names = child_spec.param_names(dataset)
    p_map = dict(zip(p_names, parent_theta))
    for idx, name in enumerate(c_names):
        if name in p_map:
            child_theta[idx] = p_map[name]
    if parent_spec.beta_mode == "isotropic":
        b_val = p_map["beta"]
        if child_spec.beta_mode == "tomographic":
            child_theta[c_names.index("beta_rec")] = b_val
            child_theta[c_names.index("beta_reio")] = b_val
        elif child_spec.beta_mode == "powerlaw":
            child_theta[c_names.index("beta_0")] = b_val
            child_theta[c_names.index("p_freq")] = 0.0
        elif child_spec.beta_mode == "per_channel":
            for ch in dataset.channel_names:
                child_theta[c_names.index(f"beta_{ch}")] = b_val
    elif parent_spec.beta_mode == "powerlaw" and child_spec.beta_mode == "per_channel":
        b_nu = p_map["beta_0"] * (dataset.freqs_ghz / parent_spec.nu_ref_ghz) ** p_map["p_freq"]
        for k, ch in enumerate(dataset.channel_names):
            child_theta[c_names.index(f"beta_{ch}")] = b_nu[k]
    return child_theta


def compute_godambe_eiv_score_cov(
    theta: np.ndarray,
    spec: ModelSpec,
    dataset: MultiFreqDataset,
) -> np.ndarray:
    """
    Exact quadratic-in-noise Errors-in-Variables (EIV) score covariance matrix V_EIV
    for the exact profile-likelihood estimating equation g_prof(theta) = 0!
    By Wick's theorem on zero-mean Gaussian spectrum noise eps_b ~ N(0, Sigma_b):
      (V_EIV)_{kl} = 2 * sum_b Tr(P_{b,k} Sigma_b P_{b,l} Sigma_b)  for k, l < N_nu,
    where P_{b,k} = 0.5*(dA_k^T M^-1 A + A^T M^-1 dA_k) - 0.5*A^T M^-1 (dM_k) M^-1 A.
    The exact coverage-calibrated Godambe sandwich covariance is:
      Cov_Godambe = F_deb^-1 (F_deb + V_EIV) F_deb^-1.
    """
    n_p = spec.n_params(dataset)
    n_nu = dataset.n_nu
    alphas = theta[:n_nu]
    V_eiv = np.zeros((n_p, n_p), dtype=np.float64)

    for bdata in dataset.bins:
        A = build_bin_orthogonal_annihilator(bdata, alphas)
        dA_map = build_bin_dA_dalpha(bdata, alphas, n_nu)
        Sig = bdata.cov_obs
        A_Sig = A @ Sig
        M = 0.5 * ((A_Sig @ A.T) + (A_Sig @ A.T).T)
        c_fac, lower = linalg.cho_factor(M, lower=True, check_finite=False)
        Minv_A = linalg.cho_solve((c_fac, lower), A, check_finite=False)
        Minv_A_Sig = linalg.cho_solve((c_fac, lower), A_Sig, check_finite=False)

        act = list(dA_map.keys())
        PS: Dict[int, np.ndarray] = {}
        for k in act:
            dAk = dA_map[k]
            # P_k = 0.5*(dA_k^T M^-1 A + A^T M^-1 dA_k) - 0.5*A^T M^-1 (dA_k Sig A^T + A Sig dA_k^T) M^-1 A
            # Compute P_k @ Sig efficiently:
            # term1 = 0.5 * dA_k^T (M^-1 A Sig)
            # term2 = 0.5 * (M^-1 A)^T (dA_k Sig)
            # term3 = -0.5 * (M^-1 A)^T (dA_k Sig A^T + A Sig dA_k^T) (M^-1 A Sig)
            dAk_Sig = dAk @ Sig
            dMk = dAk_Sig @ A.T
            dMk = dMk + dMk.T
            PS[k] = (
                0.5 * (dAk.T @ Minv_A_Sig)
                + 0.5 * (Minv_A.T @ dAk_Sig)
                - 0.5 * (Minv_A.T @ (dMk @ Minv_A_Sig))
            )
        for ia, k in enumerate(act):
            PS_k = PS[k]
            for l in act[ia:]:
                val = 2.0 * float(np.sum(PS_k * PS[l].T))
                V_eiv[k, l] += val
                if k != l:
                    V_eiv[l, k] += val

    return 0.5 * (V_eiv + V_eiv.T)


def fit_model(
    spec: ModelSpec,
    dataset: MultiFreqDataset,
    theta_init: Optional[np.ndarray] = None,
    include_logdet_marg: bool = False,
    debias_eiv_fisher: bool = True,
) -> Dict[str, object]:
    """
    Exact profile-likelihood optimization using exact-gradient Levenberg-Marquardt
    followed by Fisher-preconditioned L-BFGS-B polish.
    Reports BOTH naive/EIV-debiased Fisher covariance F_deb^-1 AND the exact
    coverage-calibrated Godambe sandwich covariance F_deb^-1 (F_deb + V_EIV) F_deb^-1!
    """
    n_p = spec.n_params(dataset)
    theta = np.zeros(n_p, dtype=np.float64) if theta_init is None else theta_init.copy()

    best_val, best_grad, best_F = profile_chi2_grad_and_fisher(
        theta, spec, dataset, include_logdet_marg=include_logdet_marg, compute_fisher=True, debias_eiv_fisher=False
    )
    assert best_F is not None
    best_theta = theta.copy()

    lam = 1e-10
    for _ in range(15):
        diag_scale = np.maximum(np.diag(best_F), 1e-12)
        scaled_gnorm = float(np.max(np.abs(best_grad) / np.sqrt(2.0 * diag_scale)))
        if scaled_gnorm < 1e-9:
            break
        H_reg = 2.0 * best_F + lam * np.diag(2.0 * diag_scale)
        step = -sym_pinv(H_reg, rtol=1e-13) @ best_grad
        step_norm = float(np.linalg.norm(step))
        if step_norm > 0.25:
            step *= 0.25 / step_norm
        cand = best_theta + step
        val, grad, F_cand = profile_chi2_grad_and_fisher(
            cand, spec, dataset, include_logdet_marg=include_logdet_marg, compute_fisher=True, debias_eiv_fisher=False
        )
        assert F_cand is not None
        if val < best_val:
            best_theta, best_val, best_grad, best_F = cand, val, grad, F_cand
            lam = max(lam * 0.2, 1e-14)
            if step_norm < 1e-11:
                break
        else:
            lam = min(lam * 10.0, 1e8)
            if lam >= 1e8:
                break

    # Stage 2: Fisher-preconditioned L-BFGS-B polish if needed
    diag_scale = np.maximum(np.diag(best_F), 1e-10)
    scales = 1.0 / np.sqrt(2.0 * diag_scale)
    if float(np.max(np.abs(best_grad * scales))) > 1e-8:
        th_ref = best_theta.copy()

        def obj_scaled(z: np.ndarray) -> Tuple[float, np.ndarray]:
            val_z, grad_z, _ = profile_chi2_grad_and_fisher(
                th_ref + scales * z, spec, dataset,
                include_logdet_marg=include_logdet_marg, compute_fisher=False,
            )
            return val_z, grad_z * scales

        res = optimize.minimize(
            obj_scaled, np.zeros(n_p), method="L-BFGS-B", jac=True,
            options={"ftol": 1e-14, "gtol": 1e-9, "maxiter": 40},
        )
        if res.fun < best_val:
            best_theta = th_ref + scales * res.x
            best_val = float(res.fun)

    # Evaluate final exact Fisher (with exact EIV debiasing if requested) + exact Godambe sandwich covariance!
    _, best_grad, F_hat = profile_chi2_grad_and_fisher(
        best_theta, spec, dataset, include_logdet_marg=include_logdet_marg,
        compute_fisher=True, debias_eiv_fisher=debias_eiv_fisher,
    )
    assert F_hat is not None
    evals, _ = linalg.eigh(F_hat)
    max_ev = float(np.max(evals)) if len(evals) > 0 else 1.0
    rank = int(np.sum(evals > 1e-10 * max(max_ev, 1.0)))
    nullity = n_p - rank
    cond = float(max_ev / evals[0]) if evals[0] > 1e-15 * max_ev else float("inf")

    cov_fisher = sym_pinv(F_hat, rtol=1e-12)
    V_eiv = compute_godambe_eiv_score_cov(best_theta, spec, dataset)
    cov_godambe = cov_fisher @ (F_hat + V_eiv) @ cov_fisher
    cov_godambe = 0.5 * (cov_godambe + cov_godambe.T)

    sigmas_fisher = np.sqrt(np.maximum(np.diag(cov_fisher), 0.0))
    sigmas_godambe = np.sqrt(np.maximum(np.diag(cov_godambe), 0.0))

    return {
        "model": spec.name,
        "chi2": best_val,
        "n_params": n_p,
        "fisher_rank": rank,
        "fisher_nullity": nullity,
        "dof": dataset.total_res_dim - rank,
        "cond_fisher": cond,
        "min_fisher_eig": float(evals[0]),
        "max_fisher_eig": max_ev,
        "param_names": spec.param_names(dataset),
        "theta_rad_or_dimless": best_theta,
        "sigma_rad_or_dimless": sigmas_fisher,
        "sigma_godambe_rad_or_dimless": sigmas_godambe,
        "fisher": F_hat,
        "cov_param": cov_fisher,
        "cov_godambe": cov_godambe,
        "grad_norm_exact": float(np.linalg.norm(best_grad)),
    }


def run_nested_hierarchy(
    dataset: MultiFreqDataset,
    n_dust_ell_modes: int = 1,
    include_logdet_marg: bool = False,
    debias_eiv_fisher: bool = True,
) -> Dict[str, Dict[str, object]]:
    """Fit full nested-model hierarchy enforcing STRICT chi^2 monotonicity via assertions."""
    specs = {
        "H0": ModelSpec("H0", "zero", "none"),
        "H1": ModelSpec("H1", "isotropic", "none"),
        "H2": ModelSpec("H2", "isotropic", "single_sed", n_dust_ell_modes),
        "H3": ModelSpec("H3", "isotropic", "two_comp", n_dust_ell_modes),
        "H4_D0": ModelSpec("H4_D0", "tomographic", "none"),
        "H4_D1": ModelSpec("H4_D1", "tomographic", "single_sed", n_dust_ell_modes),
        "H4_D2": ModelSpec("H4_D2", "tomographic", "two_comp", n_dust_ell_modes),
        "H5_pl": ModelSpec("H5_pl", "powerlaw", "none"),
        "H5_free": ModelSpec("H5_free", "per_channel", "none"),
    }
    parents = {
        "H0": [], "H1": ["H0"], "H2": ["H1"], "H3": ["H2"],
        "H4_D0": ["H1"], "H4_D1": ["H2", "H4_D0"], "H4_D2": ["H3", "H4_D1"],
        "H5_pl": ["H1"], "H5_free": ["H5_pl"],
    }
    order = ["H0", "H1", "H2", "H3", "H4_D0", "H4_D1", "H4_D2", "H5_pl", "H5_free"]
    results: Dict[str, Dict[str, object]] = {}

    for key in order:
        spec = specs[key]
        best_res: Optional[Dict[str, object]] = None
        if not parents[key]:
            best_res = fit_model(spec, dataset, None, include_logdet_marg, debias_eiv_fisher)
        else:
            for p_key in parents[key]:
                init_vec = embed_nested_init(results[p_key]["theta_rad_or_dimless"], specs[p_key], spec, dataset)
                chi2_embed = profile_chi2(init_vec, spec, dataset, include_logdet_marg)
                chi2_parent = results[p_key]["chi2"]
                assert abs(chi2_embed - chi2_parent) <= 1e-8 * max(1.0, abs(chi2_parent)), (
                    f"Embedding failure {p_key}->{key}: {chi2_embed} vs {chi2_parent}"
                )
                cand = fit_model(spec, dataset, init_vec, include_logdet_marg, debias_eiv_fisher)
                if best_res is None or cand["chi2"] < best_res["chi2"]:
                    best_res = cand
            if key == "H5_pl":
                for p_guess in (-2.0, 2.0):
                    init_alt = embed_nested_init(results["H1"]["theta_rad_or_dimless"], specs["H1"], spec, dataset)
                    init_alt[spec.param_names(dataset).index("p_freq")] = p_guess
                    cand = fit_model(spec, dataset, init_alt, include_logdet_marg, debias_eiv_fisher)
                    if cand["chi2"] < best_res["chi2"]:
                        best_res = cand

        assert best_res is not None
        for p_key in parents[key]:
            chi2_p = results[p_key]["chi2"]
            chi2_c = best_res["chi2"]
            assert chi2_c <= chi2_p + 1e-8 * max(1.0, abs(chi2_p)), (
                f"STRICT NESTING VIOLATED: {p_key} ({chi2_p:.10f}) < {key} ({chi2_c:.10f})"
            )
        results[key] = best_res
    return results


# =============================================================================
# 5. Synthetic Multi-Frequency Sky Generator (Realistic Beam-Cut & Dust Levels)
# =============================================================================

@dataclass
class ExperimentConfig:
    name: str
    channel_names: List[str]
    freqs_ghz: np.ndarray
    pol_noise_uk_arcmin: np.ndarray
    fwhm_arcmin: np.ndarray
    alpha_prior_deg: np.ndarray


def get_standard_experiments() -> Dict[str, ExperimentConfig]:
    """Nominal Planck HFI, ACT DR6, and WMAP specifications (for synthetic benchmarks)."""
    act = ExperimentConfig(
        name="ACT_DR6_3ch",
        channel_names=["ACT90", "ACT150", "ACT220"],
        freqs_ghz=np.array([98.0, 150.0, 224.0]),
        pol_noise_uk_arcmin=np.array([15.0, 14.0, 45.0]),
        fwhm_arcmin=np.array([2.1, 1.4, 1.0]),
        alpha_prior_deg=np.array([0.10, 0.10, 0.15]),
    )
    hfi = ExperimentConfig(
        name="Planck_HFI_4ch",
        channel_names=["P100", "P143", "P217", "P353"],
        freqs_ghz=np.array([100.0, 143.0, 217.0, 353.0]),
        pol_noise_uk_arcmin=np.array([118.0, 70.0, 105.0, 439.0]),
        fwhm_arcmin=np.array([9.66, 7.22, 4.90, 4.92]),
        alpha_prior_deg=np.array([0.28, 0.28, 0.28, 0.28]),
    )
    hfi_act = ExperimentConfig(
        name="PlanckHFI_ACT_7ch",
        channel_names=["ACT90", "P100", "P143", "ACT150", "P217", "ACT220", "P353"],
        freqs_ghz=np.array([98.0, 100.0, 143.0, 150.0, 217.0, 224.0, 353.0]),
        pol_noise_uk_arcmin=np.array([15.0, 118.0, 70.0, 14.0, 105.0, 45.0, 439.0]),
        fwhm_arcmin=np.array([2.1, 9.66, 7.22, 1.4, 4.90, 1.0, 4.92]),
        alpha_prior_deg=np.array([0.10, 0.28, 0.28, 0.10, 0.28, 0.15, 0.28]),
    )
    full_12 = ExperimentConfig(
        name="PlanckHFI_ACT_WMAP_12ch",
        channel_names=[
            "WK23", "WKa33", "WQ41", "WV61", "WW94",
            "ACT90", "P100", "P143", "ACT150", "P217", "ACT220", "P353",
        ],
        freqs_ghz=np.array([22.8, 33.0, 40.7, 60.8, 93.5, 98.0, 100.0, 143.0, 150.0, 217.0, 224.0, 353.0]),
        pol_noise_uk_arcmin=np.array([
            490.0, 620.0, 630.0, 810.0, 1050.0,
            15.0, 118.0, 70.0, 14.0, 105.0, 45.0, 439.0,
        ]),
        fwhm_arcmin=np.array([
            52.8, 39.6, 30.6, 21.0, 13.2,
            2.1, 9.66, 7.22, 1.4, 4.90, 1.0, 4.92,
        ]),
        alpha_prior_deg=np.array([
            1.5, 1.5, 1.5, 1.5, 1.5,
            0.10, 0.28, 0.28, 0.10, 0.28, 0.15, 0.28,
        ]),
    )
    return {e.name: e for e in (act, hfi, hfi_act, full_12)}


def generate_synthetic_dataset(
    exp: ExperimentConfig,
    ell_centers: np.ndarray,
    delta_ell: np.ndarray,
    f_sky: float = 0.70,
    include_auto: bool = True,
    alpha_true_deg: Optional[np.ndarray] = None,
    beta_true_bl_deg: Optional[np.ndarray] = None,
    include_synchrotron: bool = True,
    # Planck 2018 XI full-sky (f_sky ~ 0.70) polarized dust & synchrotron levels:
    # D_l^{EE,dust}(353 GHz, l=80) ~ 350 uK_CMB^2; D_l^{EE,sync}(30 GHz, l=80) ~ 6.0 uK_CMB^2
    dust_A_ee_353_l80: float = 350.0,
    sync_A_ee_30_l80: float = 6.0,
    dust_frac_2: float = 0.30,
    dust_rho_12: float = 0.85,
    dust_psi1_deg: float = 0.0,
    dust_psi2_deg: float = 0.0,
    dust_twist_A12_deg: float = 0.0,
    dust_slope_gamma: float = -2.42,
    beam_cut_b2_min: float = 0.05,  # Enforce physical beam cutoff: include channel i in bin b iff b_i(l)^2 >= 0.05!
    use_alpha_prior: bool = False,
    add_noise_realization: bool = False,
    rng: Optional[np.random.Generator] = None,
    label_suffix: str = "",
) -> Tuple[MultiFreqDataset, Dict[str, object]]:
    n_nu, n_b = len(exp.freqs_ghz), len(ell_centers)
    cmb = fiducial_cmb_spectra_template(ell_centers)
    Cl_EE_cmb, Cl_BB_cmb = cmb["Cl_EE"], cmb["Cl_BB"]

    f1 = mbb_sed_cmb(exp.freqs_ghz, beta_d=1.45, T_d=16.0, nu0_ghz=353.0)
    f2 = mbb_sed_cmb(exp.freqs_ghz, beta_d=1.70, T_d=24.0, nu0_ghz=353.0)
    fs = synchrotron_sed_cmb(exp.freqs_ghz, beta_s=-3.10, nu0_ghz=30.0)

    Dl_dust_353 = dust_A_ee_353_l80 * (ell_centers / 80.0) ** (dust_slope_gamma + 2.0)
    Cl_dust_ee_353 = Dl_dust_353 * (2.0 * np.pi / (ell_centers * (ell_centers + 1.0)))

    Dl_sync_30 = (sync_A_ee_30_l80 * (ell_centers / 80.0) ** (-0.6)) if include_synchrotron else np.zeros(n_b)
    Cl_sync_ee_30 = Dl_sync_30 * (2.0 * np.pi / (ell_centers * (ell_centers + 1.0)))

    arcmin2rad = math.pi / (180.0 * 60.0)
    sigma_b = exp.fwhm_arcmin * arcmin2rad / math.sqrt(8.0 * math.log(2.0))
    beam2 = np.zeros((n_b, n_nu), dtype=np.float64)
    N_pol = np.zeros((n_b, n_nu), dtype=np.float64)
    for i in range(n_nu):
        w_inv = (exp.pol_noise_uk_arcmin[i] * arcmin2rad) ** 2
        beam2[:, i] = np.exp(-ell_centers * (ell_centers + 1.0) * sigma_b[i] ** 2)
        N_pol[:, i] = w_inv / np.maximum(beam2[:, i], 1e-30)

    alphas_true = np.zeros(n_nu) if alpha_true_deg is None else np.asarray(alpha_true_deg, dtype=np.float64) * DEG2RAD
    if beta_true_bl_deg is None:
        betas_true = np.zeros((n_b, n_nu), dtype=np.float64)
    else:
        arr = np.asarray(beta_true_bl_deg, dtype=np.float64) * DEG2RAD
        if arr.ndim == 0:
            betas_true = np.full((n_b, n_nu), float(arr))
        elif arr.shape == (n_b,):
            betas_true = np.repeat(arr[:, None], n_nu, axis=1)
        elif arr.shape == (n_nu,):
            betas_true = np.repeat(arr[None, :], n_b, axis=0)
        else:
            betas_true = arr.copy()

    r2 = dust_frac_2
    a1_raw, a2_raw = math.sqrt(1.0 - r2), math.sqrt(r2)
    norm_12 = math.sqrt(a1_raw**2 + a2_raw**2 + 2.0 * dust_rho_12 * a1_raw * a2_raw)
    w1, w2 = a1_raw / norm_12, a2_raw / norm_12
    psi1, psi2, twist = dust_psi1_deg * DEG2RAD, dust_psi2_deg * DEG2RAD, dust_twist_A12_deg * DEG2RAD
    r_be_dust, r_be_sync = 0.52, 0.35

    g1, g2 = psi1 - 0.5 * twist, psi2 + 0.5 * twist
    E11_f, E22_f, E12_f = w1**2, w2**2, dust_rho_12 * w1 * w2
    M11 = rot2(2.0 * psi1) @ np.diag([E11_f, r_be_dust * E11_f]) @ rot2(-2.0 * psi1)
    M22 = rot2(2.0 * psi2) @ np.diag([E22_f, r_be_dust * E22_f]) @ rot2(-2.0 * psi2)
    M12 = rot2(2.0 * g1) @ np.diag([E12_f, r_be_dust * E12_f]) @ rot2(-2.0 * g2)
    M21 = M12.T

    true_dust_coeffs = {
        "S11": float(M11[0, 1]),
        "S22": float(M22[0, 1]),
        "S12": float(0.5 * (M12[0, 1] + M12[1, 0])),
        "A12": float(0.5 * (M12[0, 1] - M12[1, 0])),
    }

    bins_list: List[BinData] = []
    for b in range(n_b):
        # Active channels in this bin (physical beam cutoff b_i(l)^2 >= beam_cut_b2_min)
        act_ch = [i for i in range(n_nu) if beam2[b, i] >= beam_cut_b2_min]
        pairs_b: List[Tuple[int, int]] = []
        for idx_i, i in enumerate(act_ch):
            for j in act_ch[idx_i if include_auto else idx_i + 1 :]:
                pairs_b.append((i, j))

        C_obs_ee = np.zeros((n_nu, n_nu), dtype=np.float64)
        C_obs_bb = np.zeros((n_nu, n_nu), dtype=np.float64)
        C_obs_eb = np.zeros((n_nu, n_nu), dtype=np.float64)
        for i in act_ch:
            for j in act_ch:
                C_fg = (
                    Cl_dust_ee_353[b]
                    * (
                        (f1[i] * f1[j]) * M11
                        + (f2[i] * f2[j]) * M22
                        + (f1[i] * f2[j]) * M12
                        + (f2[i] * f1[j]) * M21
                    )
                    + Cl_sync_ee_30[b] * (fs[i] * fs[j]) * np.diag([1.0, r_be_sync])
                )
                C_ij = exact_observed_pol_matrix(
                    Cl_EE_cmb[b], Cl_BB_cmb[b], C_fg,
                    alphas_true[i], alphas_true[j], betas_true[b, i], betas_true[b, j],
                )
                C_obs_ee[i, j] = C_ij[0, 0]
                C_obs_bb[i, j] = C_ij[1, 1]
                C_obs_eb[i, j] = C_ij[0, 1]

        C_obs_ee = 0.5 * (C_obs_ee + C_obs_ee.T)
        C_obs_bb = 0.5 * (C_obs_bb + C_obs_bb.T)

        obs_b_list: List[float] = []
        for i, j in pairs_b:
            if i == j:
                obs_b_list.extend([C_obs_ee[i, i], C_obs_bb[i, i], C_obs_eb[i, i]])
            else:
                obs_b_list.extend([C_obs_ee[i, j], C_obs_bb[i, j], C_obs_eb[i, j], C_obs_eb[j, i]])
        obs_b = np.array(obs_b_list, dtype=np.float64)

        nu_modes = f_sky * (2.0 * ell_centers[b] + 1.0) * delta_ell[b]
        cov_b = exact_wishart_covariance_bin(
            C_obs_ee, C_obs_bb, C_obs_eb, N_pol[b], N_pol[b], nu_modes, pairs_b, include_auto_split=include_auto
        )
        if add_noise_realization:
            assert rng is not None
            L = linalg.cholesky(cov_b, lower=True)
            obs_b = obs_b + L @ rng.standard_normal(len(obs_b))

        bins_list.append(BinData(ell=float(ell_centers[b]), delta_ell=float(delta_ell[b]),
                                 pairs=pairs_b, obs_vec=obs_b, cov_obs=cov_b))

    ds = MultiFreqDataset(
        name=f"{exp.name}{label_suffix}",
        provenance="SYNTHETIC_BENCHMARK_WAVE1",
        channel_names=list(exp.channel_names),
        freqs_ghz=exp.freqs_ghz.copy(),
        ell=ell_centers.copy(),
        delta_ell=delta_ell.copy(),
        f_sky=f_sky,
        include_auto=include_auto,
        Cl_EE_cmb=Cl_EE_cmb,
        Cl_BB_cmb=Cl_BB_cmb,
        w_rec=cmb["w_rec"],
        w_reio=cmb["w_reio"],
        bins=bins_list,
        sed_dust_1=f1,
        sed_dust_2=f2,
        dust_ell_template=Cl_dust_ee_353,
        alpha_prior_mean=np.zeros(n_nu) if use_alpha_prior else None,
        alpha_prior_sigma=(exp.alpha_prior_deg * DEG2RAD) if use_alpha_prior else None,
    )
    truth = {
        "alphas_true_deg": (alphas_true * RAD2DEG).tolist(),
        "betas_true_deg_mean": float(np.mean(betas_true) * RAD2DEG),
        "dust_true_coeffs": true_dust_coeffs,
        "dust_EB_353_over_EE_353": float(
            true_dust_coeffs["S11"] + true_dust_coeffs["S22"] + 2.0 * true_dust_coeffs["S12"]
        ),
        "active_channels_per_bin": [len({c for p in bd.pairs for c in p}) for bd in bins_list],
    }
    return ds, truth


# =============================================================================
# 6. Exact Identifiability, Degeneracy Rank & Principal-Angle Theorem Audit
# =============================================================================

def sed_principal_angle_analysis(freqs_ghz: np.ndarray) -> Dict[str, float]:
    ones = np.ones(len(freqs_ghz), dtype=np.float64)
    ones_norm = np.linalg.norm(ones)

    def _sin_theta(F: np.ndarray) -> float:
        Q, _ = linalg.qr(F, mode="economic")
        return float(np.linalg.norm(ones - Q @ (Q.T @ ones)) / ones_norm)

    f1_c = mbb_sed_cmb(freqs_ghz, beta_d=1.45, T_d=16.0)
    f2_w = mbb_sed_cmb(freqs_ghz, beta_d=1.70, T_d=24.0)
    f1_m = mbb_sed_cmb(freqs_ghz, beta_d=1.54, T_d=19.6)
    f2_m = mbb_d_beta_sed_cmb(freqs_ghz, beta_d=1.54, T_d=19.6)
    fs = synchrotron_sed_cmb(freqs_ghz, beta_s=-3.10)

    return {
        "N_nu": int(len(freqs_ghz)),
        "sin_theta_1comp_dust": _sin_theta(f1_c[:, None]),
        "sin_theta_2comp_phys_dust": _sin_theta(np.column_stack([f1_c, f2_w])),
        "sin_theta_2comp_moment_dust": _sin_theta(np.column_stack([f1_m, f2_m])),
        "sin_theta_2dust_plus_sync": _sin_theta(np.column_stack([f1_c, f2_w, fs])),
    }


def run_identifiability_rank_audit() -> Dict[str, object]:
    """
    Verify Exact Identifiability & Degeneracy Rank Theorem across ACT (3ch),
    Planck HFI (4ch), HFI+ACT (7ch), and HFI+ACT+WMAP (12ch) with physical beam cutoffs!
    Note: includes BOTH l_low (reionization bump l=5..30) AND l_hi (recombination l=50..1550)
    so beta_reio is physically constrained in H4_D2!
    """
    exps = get_standard_experiments()
    ell = np.concatenate([np.array([6.0, 14.0, 28.0]), np.linspace(80.0, 1480.0, 15)])
    dell = np.concatenate([np.array([6.0, 10.0, 16.0]), np.full(15, 100.0)])
    out = {}

    for exp_name, exp in exps.items():
        sed_info = sed_principal_angle_analysis(exp.freqs_ghz)
        cases = {}
        for case_label, inc_sync, use_prior in [
            ("dust_only_no_prior", False, False),
            ("dust_plus_sync_no_prior", True, False),
            ("dust_plus_sync_with_cal_prior", True, True),
        ]:
            ds, _ = generate_synthetic_dataset(
                exp, ell, dell, include_synchrotron=inc_sync, use_alpha_prior=use_prior,
                dust_frac_2=0.30, dust_rho_12=0.85,
            )
            model_ranks = {}
            for m_key, spec in [
                ("H0", ModelSpec("H0", "zero", "none")),
                ("H1", ModelSpec("H1", "isotropic", "none")),
                ("H2_const", ModelSpec("H2_const", "isotropic", "single_sed", 1)),
                ("H3_const", ModelSpec("H3_const", "isotropic", "two_comp", 1)),
                ("H4_D2", ModelSpec("H4_D2", "tomographic", "two_comp", 1)),
                ("H5_free", ModelSpec("H5_free", "per_channel", "none")),
            ]:
                theta0 = np.zeros(spec.n_params(ds))
                _, _, F = profile_chi2_grad_and_fisher(theta0, spec, ds, compute_fisher=True, debias_eiv_fisher=False)
                assert F is not None
                evals, evecs = linalg.eigh(F)
                max_ev = float(np.max(evals))
                rank = int(np.sum(evals > 1e-10 * max(max_ev, 1.0)))
                nullity = spec.n_params(ds) - rank
                p_names = spec.param_names(ds)
                sigma_beta_deg = None
                if "beta" in p_names:
                    b_idx = p_names.index("beta")
                    if nullity == 0:
                        sigma_beta_deg = float(math.sqrt(linalg.inv(F)[b_idx, b_idx]) * RAD2DEG)
                    else:
                        proj_null = float(np.linalg.norm(evecs[b_idx, :nullity]))
                        sigma_beta_deg = float("inf") if proj_null > 1e-6 else float(
                            math.sqrt(sym_pinv(F, rtol=1e-12)[b_idx, b_idx]) * RAD2DEG
                        )
                null_summary = []
                for k in range(nullity):
                    nv = evecs[:, k]
                    a_norm = np.max(np.abs(nv[: ds.n_nu]))
                    if a_norm > 1e-6:
                        nv = nv / (-nv[0] if abs(nv[0]) > 1e-6 else a_norm)
                    null_summary.append({p_names[m]: round(float(nv[m]), 4) for m in range(len(p_names)) if abs(nv[m]) > 1e-3})

                model_ranks[m_key] = {
                    "n_params": spec.n_params(ds),
                    "rank": rank,
                    "nullity": nullity,
                    "min_eig": float(evals[0]),
                    "max_eig": max_ev,
                    "sigma_beta_deg": sigma_beta_deg,
                    "null_vectors": null_summary,
                }
            cases[case_label] = model_ranks
        out[exp_name] = {"sed_principal_angles": sed_info, "rank_audit": cases}
    return out


# =============================================================================
# 7. Pre-Audit Unit Tests (Exact Equivalences, Conservation Laws & Convergence)
# =============================================================================

def run_pre_audit_unit_tests() -> Dict[str, object]:
    exps = get_standard_experiments()
    exp = exps["Planck_HFI_4ch"]
    ell = np.linspace(100.0, 1300.0, 8)
    dell = np.full_like(ell, 150.0)

    alphas_test_deg = np.array([4.5, -7.2, 11.3, -3.8])
    ds, _ = generate_synthetic_dataset(
        exp, ell, dell, alpha_true_deg=alphas_test_deg, beta_true_bl_deg=2.7,
        dust_psi1_deg=1.5, dust_psi2_deg=-2.1, dust_twist_A12_deg=3.0,
        add_noise_realization=True, rng=np.random.default_rng(42),
    )

    spec = ModelSpec("H3", "isotropic", "two_comp", 1)
    theta_eval = np.zeros(spec.n_params(ds))
    theta_eval[:4] = np.array([6.0, -5.0, 9.0, -2.0]) * DEG2RAD
    theta_eval[4] = 1.5 * DEG2RAD
    theta_eval[5:] = np.array([0.02, -0.01, 0.005, 0.015])

    alphas, betas_bl, dust_coeffs = unpack_params(theta_eval, spec, ds)
    chi2_rot = profile_chi2(theta_eval, spec, ds)
    chi2_mk = 0.0
    chi2_full_prof = 0.0
    max_au_err = 0.0
    max_det_err = 0.0
    phi_l = smooth_dust_ell_basis(ds.ell, n_modes=1)
    f1, f2, tmpl = ds.sed_dust_1, ds.sed_dust_2, ds.dust_ell_template

    for b, bdata in enumerate(ds.bins):
        A_rot = build_bin_orthogonal_annihilator(bdata, alphas)
        U_fg = build_bin_fg_design(bdata, alphas)
        J_mk = build_bin_minami_komatsu_J(bdata, alphas)
        max_au_err = max(max_au_err, float(np.max(np.abs(A_rot @ U_fg))))

        rhs, _ = _bin_rhs_and_jac(b, theta_eval, alphas, betas_bl, dust_coeffs, phi_l, spec, ds, need_jac=False)
        v_rot = A_rot @ bdata.obs_vec - rhs
        M_rot = 0.5 * ((A_rot @ bdata.cov_obs @ A_rot.T) + (A_rot @ bdata.cov_obs @ A_rot.T).T)
        v_mk = J_mk @ v_rot
        M_mk = J_mk @ M_rot @ J_mk.T
        chi2_mk += float(v_mk @ linalg.solve(M_mk, v_mk, assume_a="pos"))

        # Exact full-data profile likelihood over unconstrained (EE_fg, BB_fg)
        m_full = np.zeros(bdata.n_obs)
        for (i, j), osl in zip(bdata.pairs, bdata.obs_slices):
            S_d = (
                (f1[i] * f1[j]) * dust_coeffs["S11"][0]
                + (f2[i] * f2[j]) * dust_coeffs["S22"][0]
                + (f1[i] * f2[j] + f2[i] * f1[j]) * dust_coeffs["S12"][0]
            ) * tmpl[b]
            A_d = (f1[i] * f2[j] - f2[i] * f1[j]) * dust_coeffs["A12"][0] * tmpl[b] if i != j else 0.0
            C_m = exact_observed_pol_matrix(
                ds.Cl_EE_cmb[b], ds.Cl_BB_cmb[b], np.array([[0.0, S_d + A_d], [S_d - A_d, 0.0]]),
                alphas[i], alphas[j], betas_bl[b, i], betas_bl[b, j],
            )
            m_full[osl] = [C_m[0, 0], C_m[1, 1], C_m[0, 1]] if i == j else [C_m[0, 0], C_m[1, 1], C_m[0, 1], C_m[1, 0]]
        y = bdata.obs_vec - m_full
        Sig_inv = linalg.inv(bdata.cov_obs)
        theta_fg_hat = linalg.solve(U_fg.T @ Sig_inv @ U_fg, U_fg.T @ Sig_inv @ y, assume_a="pos")
        r_full = y - U_fg @ theta_fg_hat
        chi2_full_prof += float(r_full @ Sig_inv @ r_full)

        # Exact Frobenius determinant identity
        d_obs_f = np.ones(bdata.n_obs)
        d_res_f = np.full(bdata.n_res, math.sqrt(2.0))
        for (i, j), osl in zip(bdata.pairs, bdata.obs_slices):
            if i == j:
                d_obs_f[osl.start + 2] = math.sqrt(2.0)
        A_f = np.diag(d_res_f) @ A_rot @ np.diag(1.0 / d_obs_f)
        U_f = np.diag(d_obs_f) @ U_fg
        assert float(np.max(np.abs(A_f @ A_f.T - np.eye(bdata.n_res)))) < 1e-14
        assert float(np.max(np.abs(U_f.T @ U_f - np.eye(U_f.shape[1])))) < 1e-14
        S_f = np.diag(d_obs_f) @ bdata.cov_obs @ np.diag(d_obs_f)
        _, ld_lhs = np.linalg.slogdet(A_f @ S_f @ A_f.T)
        _, ld_S = np.linalg.slogdet(S_f)
        _, ld_U = np.linalg.slogdet(U_f.T @ linalg.inv(S_f) @ U_f)
        max_det_err = max(max_det_err, abs(ld_lhs - (ld_S + ld_U)))

    assert max_au_err < 1e-14
    rel_rot_vs_full = abs(chi2_rot - chi2_full_prof) / max(abs(chi2_full_prof), 1.0)
    rel_rot_vs_mk = abs(chi2_rot - chi2_mk) / max(abs(chi2_rot), 1.0)
    assert rel_rot_vs_full < 1e-11
    assert rel_rot_vs_mk < 1e-11
    assert max_det_err < 1e-10

    # Analytic vs Central Finite-Difference chi^2 gradient check (both logdet=False and True)
    max_grad_err = 0.0
    for m_spec in [
        ModelSpec("H3", "isotropic", "two_comp", 2),
        ModelSpec("H4_D2", "tomographic", "two_comp", 1),
        ModelSpec("H5_pl", "powerlaw", "none"),
        ModelSpec("H5_free", "per_channel", "none"),
    ]:
        th = np.linspace(0.01, 0.05, m_spec.n_params(ds))
        if m_spec.beta_mode == "powerlaw":
            th[ds.n_nu + 1] = -1.3
        for inc_ld in (False, True):
            _, g_ana, _ = profile_chi2_grad_and_fisher(th, m_spec, ds, include_logdet_marg=inc_ld, compute_fisher=False)
            g_fd = np.zeros_like(g_ana)
            h = 1e-7
            for p in range(len(th)):
                tp, tm = th.copy(), th.copy()
                tp[p] += h
                tm[p] -= h
                g_fd[p] = (profile_chi2(tp, m_spec, ds, inc_ld) - profile_chi2(tm, m_spec, ds, inc_ld)) / (2.0 * h)
            err = float(np.max(np.abs(g_ana - g_fd)) / max(float(np.max(np.abs(g_ana))), 1e-12))
            max_grad_err = max(max_grad_err, err)
            assert err < 1e-7, f"Grad mismatch in {m_spec.name} (logdet={inc_ld}): {err}"

    # EIV-debiased Fisher consistency check: average over 25 noisy draws == noiseless Fisher!
    ds_clean, _ = generate_synthetic_dataset(exp, ell, dell, alpha_true_deg=np.zeros(4), beta_true_bl_deg=0.28)
    spec_h1 = ModelSpec("H1", "isotropic", "none")
    th_c = np.array([0.0, 0.0, 0.0, 0.0, 0.28 * DEG2RAD])
    _, _, F_true = profile_chi2_grad_and_fisher(th_c, spec_h1, ds_clean, compute_fisher=True, debias_eiv_fisher=False)
    assert F_true is not None
    rng_eiv = np.random.default_rng(777)
    F_raw_sum = np.zeros_like(F_true)
    F_deb_sum = np.zeros_like(F_true)
    n_eiv = 40
    chols = [linalg.cholesky(bd.cov_obs, lower=True) for bd in ds_clean.bins]
    for _ in range(n_eiv):
        bins_n = [
            BinData(bd.ell, bd.delta_ell, bd.pairs, bd.obs_vec + chols[b] @ rng_eiv.standard_normal(bd.n_obs), bd.cov_obs)
            for b, bd in enumerate(ds_clean.bins)
        ]
        ds_n = MultiFreqDataset(
            ds_clean.name, ds_clean.provenance, ds_clean.channel_names, ds_clean.freqs_ghz,
            ds_clean.ell, ds_clean.delta_ell, ds_clean.f_sky, ds_clean.include_auto,
            ds_clean.Cl_EE_cmb, ds_clean.Cl_BB_cmb, ds_clean.w_rec, ds_clean.w_reio,
            bins_n, ds_clean.sed_dust_1, ds_clean.sed_dust_2, ds_clean.dust_ell_template,
        )
        _, _, F_r = profile_chi2_grad_and_fisher(th_c, spec_h1, ds_n, compute_fisher=True, debias_eiv_fisher=False)
        _, _, F_d = profile_chi2_grad_and_fisher(th_c, spec_h1, ds_n, compute_fisher=True, debias_eiv_fisher=True)
        F_raw_sum += F_r
        F_deb_sum += F_d
    eiv_raw_bias_rel = float(np.linalg.norm(F_raw_sum / n_eiv - F_true) / np.linalg.norm(F_true))
    eiv_deb_bias_rel = float(np.linalg.norm(F_deb_sum / n_eiv - F_true) / np.linalg.norm(F_true))

    rj_lim = float(rj_to_cmb_factor(np.array([1e-3]))[0])
    assert abs(rj_lim - 1.0) < 1e-9
    min_cov_eig = float(min(np.min(linalg.eigvalsh(bd.cov_obs)) for bd in ds.bins))
    assert min_cov_eig > 0.0

    # Bin-refinement convergence check
    conv_sigma = {}
    for n_bins in (15, 30, 60):
        edges = np.linspace(50.0, 1550.0, n_bins + 1)
        ds_c, _ = generate_synthetic_dataset(
            exps["PlanckHFI_ACT_WMAP_12ch"], 0.5 * (edges[:-1] + edges[1:]), edges[1:] - edges[:-1]
        )
        sp1 = ModelSpec("H1", "isotropic", "none")
        _, _, F_c = profile_chi2_grad_and_fisher(np.zeros(sp1.n_params(ds_c)), sp1, ds_c, compute_fisher=True)
        assert F_c is not None
        bi = sp1.param_names(ds_c).index("beta")
        conv_sigma[f"Nb={n_bins}"] = float(math.sqrt(linalg.inv(F_c)[bi, bi]) * RAD2DEG)

    return {
        "status": "ALL_UNIT_TESTS_PASSED",
        "annihilator_AU_max_err": max_au_err,
        "chi2_rot_at_large_finite_angles": chi2_rot,
        "chi2_full_profile_at_large_finite_angles": chi2_full_prof,
        "chi2_mk_at_large_finite_angles": chi2_mk,
        "rel_err_rot_vs_full_profile": rel_rot_vs_full,
        "rel_err_rot_vs_minami_komatsu": rel_rot_vs_mk,
        "max_frob_determinant_identity_err": max_det_err,
        "max_analytic_vs_fd_chi2_grad_rel_err": max_grad_err,
        "eiv_fisher_raw_rel_bias_40mc": eiv_raw_bias_rel,
        "eiv_fisher_debiased_rel_bias_40mc": eiv_deb_bias_rel,
        "rj_low_freq_limit_at_1MHz": rj_lim,
        "wishart_cov_min_eig": min_cov_eig,
        "bin_refinement_sigma_beta_deg_H1_12ch": conv_sigma,
    }


# =============================================================================
# 8. Synthetic Multi-Frequency Benchmarks (B1-B4)
# =============================================================================

def run_all_benchmarks() -> Dict[str, object]:
    exps = get_standard_experiments()
    exp12 = exps["PlanckHFI_ACT_WMAP_12ch"]
    exp7 = exps["PlanckHFI_ACT_7ch"]

    ell_low = np.array([5.0, 10.0, 18.0, 30.0])
    dell_low = np.array([4.0, 6.0, 10.0, 14.0])
    edges_hi = np.linspace(50.0, 1550.0, 16)
    ell_hi = 0.5 * (edges_hi[:-1] + edges_hi[1:])
    dell_hi = edges_hi[1:] - edges_hi[:-1]
    ell_all = np.concatenate([ell_low, ell_hi])
    dell_all = np.concatenate([dell_low, dell_hi])

    # -------------------------------------------------------------------------
    # B1: Exact Asimov Recovery, Strict Nested Hierarchy & Coverage-Calibrated MC Pulls
    # -------------------------------------------------------------------------
    alphas_b1 = np.array([0.45, -0.35, 0.20, -0.50, 0.30, -0.18, 0.25, -0.12, 0.15, -0.28, 0.08, 0.32])
    ds_b1_asimov, truth_b1 = generate_synthetic_dataset(
        exp12, ell_all, dell_all,
        alpha_true_deg=alphas_b1, beta_true_bl_deg=0.28,
        include_synchrotron=True,
        dust_psi1_deg=0.60, dust_psi2_deg=-0.40, dust_twist_A12_deg=0.50,
        use_alpha_prior=False, add_noise_realization=False, label_suffix="_B1_asimov",
    )
    hier_b1 = run_nested_hierarchy(ds_b1_asimov, n_dust_ell_modes=1, debias_eiv_fisher=False)
    h3_b1 = hier_b1["H3"]
    b_idx_h3 = h3_b1["param_names"].index("beta")
    beta_hat_h3 = float(h3_b1["theta_rad_or_dimless"][b_idx_h3] * RAD2DEG)
    assert abs(beta_hat_h3 - 0.28) < 1e-8
    assert h3_b1["chi2"] < 1e-16

    # Monte Carlo coverage & pull calibration test (40 independent realizations!) on BOTH H1 (clean sky)
    # and H3 (2-component dust sky), validating exact Godambe EIV sandwich covariance vs naive Fisher!
    rng_mc = np.random.default_rng(20260801)
    n_mc = 40
    spec_h3 = ModelSpec("H3", "isotropic", "two_comp", 1)
    init_h3 = h3_b1["theta_rad_or_dimless"]
    chol_b1 = [linalg.cholesky(bd.cov_obs, lower=True) for bd in ds_b1_asimov.bins]
    mc_betas_h3, mc_pulls_naive, mc_pulls_godambe, mc_chi2_h3 = [], [], [], []
    asym_sig_h3 = float(h3_b1["sigma_rad_or_dimless"][b_idx_h3] * RAD2DEG)
    godambe_sig_h3 = float(h3_b1["sigma_godambe_rad_or_dimless"][b_idx_h3] * RAD2DEG)

    for _ in range(n_mc):
        bins_mc = [
            BinData(bd.ell, bd.delta_ell, bd.pairs, bd.obs_vec + chol_b1[b] @ rng_mc.standard_normal(bd.n_obs), bd.cov_obs)
            for b, bd in enumerate(ds_b1_asimov.bins)
        ]
        ds_mc = MultiFreqDataset(
            ds_b1_asimov.name + "_mc", ds_b1_asimov.provenance, ds_b1_asimov.channel_names,
            ds_b1_asimov.freqs_ghz, ds_b1_asimov.ell, ds_b1_asimov.delta_ell, ds_b1_asimov.f_sky,
            ds_b1_asimov.include_auto, ds_b1_asimov.Cl_EE_cmb, ds_b1_asimov.Cl_BB_cmb,
            ds_b1_asimov.w_rec, ds_b1_asimov.w_reio, bins_mc, ds_b1_asimov.sed_dust_1,
            ds_b1_asimov.sed_dust_2, ds_b1_asimov.dust_ell_template,
        )
        r_mc = fit_model(spec_h3, ds_mc, theta_init=init_h3, debias_eiv_fisher=True)
        b_est = float(r_mc["theta_rad_or_dimless"][b_idx_h3] * RAD2DEG)
        b_sig_f = float(r_mc["sigma_rad_or_dimless"][b_idx_h3] * RAD2DEG)
        b_sig_g = float(r_mc["sigma_godambe_rad_or_dimless"][b_idx_h3] * RAD2DEG)
        mc_betas_h3.append(b_est)
        mc_pulls_naive.append((b_est - 0.28) / b_sig_f)
        mc_pulls_godambe.append((b_est - 0.28) / b_sig_g)
        mc_chi2_h3.append(r_mc["chi2"])

    b1_summary = {
        "true_beta_deg": 0.28,
        "true_dust_coeffs": truth_b1["dust_true_coeffs"],
        "active_channels_per_bin": truth_b1["active_channels_per_bin"],
        "nested_chi2_table": {
            k: {
                "chi2": float(v["chi2"]),
                "rank": int(v["fisher_rank"]),
                "dof": int(v["dof"]),
                "beta_hat_deg": (
                    float(v["theta_rad_or_dimless"][v["param_names"].index("beta")] * RAD2DEG)
                    if "beta" in v["param_names"] else None
                ),
                "sigma_beta_naive_fisher_deg": (
                    float(v["sigma_rad_or_dimless"][v["param_names"].index("beta")] * RAD2DEG)
                    if "beta" in v["param_names"] else None
                ),
                "sigma_beta_godambe_eiv_deg": (
                    float(v["sigma_godambe_rad_or_dimless"][v["param_names"].index("beta")] * RAD2DEG)
                    if "beta" in v["param_names"] else None
                ),
            }
            for k, v in hier_b1.items()
        },
        "asimov_H3_abs_err_deg": abs(beta_hat_h3 - 0.28),
        "mc_40_runs_H3": {
            "mean_beta_deg": float(np.mean(mc_betas_h3)),
            "std_beta_deg": float(np.std(mc_betas_h3, ddof=1)),
            "asimov_naive_fisher_sigma_deg": asym_sig_h3,
            "asimov_godambe_eiv_sigma_deg": godambe_sig_h3,
            "pull_mean_naive_fisher": float(np.mean(mc_pulls_naive)),
            "pull_std_naive_fisher": float(np.std(mc_pulls_naive, ddof=1)),
            "pull_mean_godambe_eiv": float(np.mean(mc_pulls_godambe)),
            "pull_std_godambe_eiv": float(np.std(mc_pulls_godambe, ddof=1)),
            "mean_chi2": float(np.mean(mc_chi2_h3)),
            "expected_dof": int(h3_b1["dof"]),
        },
    }

    # -------------------------------------------------------------------------
    # B2: Adversarial 2-Component 3D LOS-Twisted Dust Counterexample (beta_true === 0!)
    # 353-GHz-NULLING dust sky (C_l^{E_353 B_353, dust} ~ 0) with strong opposite-sign
    # cloud misalignments (psi1=+2.2 deg, psi2=-4.25 deg) + LOS magnetic twist (5.0 deg)!
    # Also test a classic UNIFORM-misalignment + LOS-twist case (psi1=+0.5, psi2=-0.2, twist=3.0)!
    # -------------------------------------------------------------------------
    b2_cases = {}
    for case_name, exp_use, inc_sync, use_prior in [
        ("PlanckHFI_ACT_7ch_no_prior", exp7, False, False),
        ("PlanckHFI_ACT_7ch_with_cal_prior", exp7, False, True),
        ("PlanckHFI_ACT_WMAP_12ch_with_sync_no_prior", exp12, True, False),
    ]:
        ds_b2, truth_b2 = generate_synthetic_dataset(
            exp_use, ell_hi, dell_hi,
            alpha_true_deg=np.zeros(len(exp_use.freqs_ghz)),
            beta_true_bl_deg=0.0,
            include_synchrotron=inc_sync,
            dust_frac_2=0.30, dust_rho_12=0.65,
            dust_psi1_deg=2.2, dust_psi2_deg=-4.25, dust_twist_A12_deg=5.0,
            use_alpha_prior=use_prior, add_noise_realization=False,
            label_suffix=f"_B2_{case_name}",
        )
        hier_b2 = run_nested_hierarchy(ds_b2, n_dust_ell_modes=1, debias_eiv_fisher=False)

        def _extract(rd: Dict[str, object]) -> Dict[str, float]:
            bi = rd["param_names"].index("beta")
            b_hat = float(rd["theta_rad_or_dimless"][bi] * RAD2DEG)
            b_sig = float(rd["sigma_rad_or_dimless"][bi] * RAD2DEG)
            snr = b_hat / b_sig if (b_sig > 0 and rd["fisher_nullity"] == 0) else float("nan")
            return {
                "chi2": float(rd["chi2"]),
                "beta_hat_deg": b_hat,
                "sigma_beta_deg": b_sig,
                "spurious_sigma_significance": snr,
                "fisher_nullity": int(rd["fisher_nullity"]),
            }

        b2_cases[case_name] = {
            "true_beta_deg": 0.0,
            "dust_EB_353_over_EE_353": truth_b2["dust_EB_353_over_EE_353"],
            "dust_true_coeffs": truth_b2["dust_true_coeffs"],
            "H0_chi2": float(hier_b2["H0"]["chi2"]),
            "H1_zero_dustEB": _extract(hier_b2["H1"]),
            "H2_single_SED_dustEB": _extract(hier_b2["H2"]),
            "H3_2comp_decorr_dustEB": _extract(hier_b2["H3"]),
            "delta_chi2_H1_to_H3": float(hier_b2["H1"]["chi2"] - hier_b2["H3"]["chi2"]),
            "delta_chi2_H2_to_H3": float(hier_b2["H2"]["chi2"] - hier_b2["H3"]["chi2"]),
        }

    # -------------------------------------------------------------------------
    # B3: Multipole Tomography beta(l) & Exact Gauge-Invariance of Delta_beta_tomo
    # -------------------------------------------------------------------------
    cmb_all = fiducial_cmb_spectra_template(ell_all)
    beta_tomo_true_l = cmb_all["w_rec"] * 0.28 + cmb_all["w_reio"] * 0.00
    ds_b3_axion, _ = generate_synthetic_dataset(
        exp12, ell_all, dell_all,
        alpha_true_deg=alphas_b1, beta_true_bl_deg=beta_tomo_true_l,
        include_synchrotron=True,
        dust_psi1_deg=0.40, dust_psi2_deg=-0.30, dust_twist_A12_deg=0.40,
        add_noise_realization=False, label_suffix="_B3_axion_tomo",
    )
    hier_b3_axion = run_nested_hierarchy(ds_b3_axion, n_dust_ell_modes=1, debias_eiv_fisher=False)
    h4_d2 = hier_b3_axion["H4_D2"]
    idx_rec = h4_d2["param_names"].index("beta_rec")
    idx_reio = h4_d2["param_names"].index("beta_reio")
    cov_h4 = h4_d2["cov_param"]
    diff_val = float((h4_d2["theta_rad_or_dimless"][idx_rec] - h4_d2["theta_rad_or_dimless"][idx_reio]) * RAD2DEG)
    var_diff = cov_h4[idx_rec, idx_rec] + cov_h4[idx_reio, idx_reio] - 2.0 * cov_h4[idx_rec, idx_reio]
    sig_diff = float(math.sqrt(max(var_diff, 0.0)) * RAD2DEG)

    # Exact gauge-invariance check on dust-only no-prior 7ch (where nullity == 1!)
    ds_b3_gauge, _ = generate_synthetic_dataset(
        exp7, ell_all, dell_all,
        alpha_true_deg=np.zeros(7), beta_true_bl_deg=beta_tomo_true_l,
        include_synchrotron=False, dust_psi1_deg=1.0, dust_psi2_deg=1.0,
        use_alpha_prior=False, add_noise_realization=False, label_suffix="_B3_gauge_test",
    )
    spec_h4_d2 = ModelSpec("H4_D2", "tomographic", "two_comp", 1)
    res_gauge = fit_model(spec_h4_d2, ds_b3_gauge, debias_eiv_fisher=False)
    ig_rec = res_gauge["param_names"].index("beta_rec")
    ig_reio = res_gauge["param_names"].index("beta_reio")
    evals_g, evecs_g = linalg.eigh(res_gauge["fisher"])
    c_diff = np.zeros(spec_h4_d2.n_params(ds_b3_gauge))
    c_diff[ig_rec], c_diff[ig_reio] = 1.0, -1.0
    null_orth_err = abs(float(c_diff @ evecs_g[:, 0]))
    null_eig_ratio = float(evals_g[0] / max(evals_g[-1], 1.0))
    assert null_orth_err < 1e-6
    diff_gauge_deg = float((res_gauge["theta_rad_or_dimless"][ig_rec] - res_gauge["theta_rad_or_dimless"][ig_reio]) * RAD2DEG)
    assert abs(diff_gauge_deg - 0.28) < 1e-5
    sig_diff_gauge_deg = float(math.sqrt(float(c_diff @ res_gauge["cov_param"] @ c_diff)) * RAD2DEG)

    # Unmodeled dust-induced beta_eff(l) profile (1 deg unmodeled misalignment at 143 GHz, f_sky=0.70)
    f1_143 = float(mbb_sed_cmb(np.array([143.0]), beta_d=1.54, T_d=19.6)[0])
    Cl_dust_353_all = (350.0 * (ell_all / 80.0) ** (-0.42)) * (2.0 * np.pi / (ell_all * (ell_all + 1.0)))
    Cl_eb_dust_143 = 0.5 * math.sin(4.0 * 1.0 * DEG2RAD) * 0.48 * (f1_143**2) * Cl_dust_353_all
    beta_eff_dust_l_deg = (Cl_eb_dust_143 / (2.0 * (cmb_all["Cl_EE"] - cmb_all["Cl_BB"]))) * RAD2DEG

    b3_summary = {
        "axion_tomography_12ch": {
            "true_beta_rec_deg": 0.28,
            "true_beta_reio_deg": 0.00,
            "H3_const_chi2": float(hier_b3_axion["H3"]["chi2"]),
            "H4_D2_tomo_chi2": float(h4_d2["chi2"]),
            "delta_chi2_tomo_vs_const": float(hier_b3_axion["H3"]["chi2"] - h4_d2["chi2"]),
            "beta_rec_hat_deg": float(h4_d2["theta_rad_or_dimless"][idx_rec] * RAD2DEG),
            "sigma_beta_rec_deg": float(h4_d2["sigma_rad_or_dimless"][idx_rec] * RAD2DEG),
            "beta_reio_hat_deg": float(h4_d2["theta_rad_or_dimless"][idx_reio] * RAD2DEG),
            "sigma_beta_reio_deg": float(h4_d2["sigma_rad_or_dimless"][idx_reio] * RAD2DEG),
            "Delta_beta_tomo_hat_deg": diff_val,
            "sigma_Delta_beta_tomo_deg": sig_diff,
        },
        "gauge_invariance_test_dust_only_7ch_no_prior": {
            "fisher_nullity": int(res_gauge["fisher_nullity"]),
            "null_eig_over_max_eig": null_eig_ratio,
            "null_orthogonality_err_of_Delta_beta": null_orth_err,
            "beta_rec_hat_shifted_deg": float(res_gauge["theta_rad_or_dimless"][ig_rec] * RAD2DEG),
            "beta_reio_hat_shifted_deg": float(res_gauge["theta_rad_or_dimless"][ig_reio] * RAD2DEG),
            "Delta_beta_tomo_recovered_deg": diff_gauge_deg,
            "sigma_Delta_beta_tomo_deg": sig_diff_gauge_deg,
        },
        "unmodeled_dust_beta_eff_l_profile_deg": {
            f"ell={int(e)}": round(float(val), 5) for e, val in zip(ell_all, beta_eff_dust_l_deg)
        },
    }

    # -------------------------------------------------------------------------
    # B4: Achromaticity Test H1 vs H5_pl vs H5_free (True Achromatic vs Faraday nu^-2)
    # -------------------------------------------------------------------------
    beta_faraday_nu = 0.28 * (exp12.freqs_ghz / 150.0) ** (-2.0)
    ds_b4_faraday, _ = generate_synthetic_dataset(
        exp12, ell_hi, dell_hi, alpha_true_deg=alphas_b1, beta_true_bl_deg=beta_faraday_nu,
        include_synchrotron=True, add_noise_realization=False, label_suffix="_B4_faraday",
    )
    hier_b4_faraday = run_nested_hierarchy(ds_b4_faraday, n_dust_ell_modes=1, debias_eiv_fisher=False)
    h5_pl = hier_b4_faraday["H5_pl"]
    i_b0, i_p = h5_pl["param_names"].index("beta_0"), h5_pl["param_names"].index("p_freq")

    ds_b4_achrom, _ = generate_synthetic_dataset(
        exp12, ell_hi, dell_hi, alpha_true_deg=alphas_b1, beta_true_bl_deg=0.28,
        include_synchrotron=True, add_noise_realization=False, label_suffix="_B4_achromatic",
    )
    hier_b4_achrom = run_nested_hierarchy(ds_b4_achrom, n_dust_ell_modes=1, debias_eiv_fisher=False)
    h5_pl_a = hier_b4_achrom["H5_pl"]

    b4_summary = {
        "faraday_nu_minus2_injected": {
            "H0_chi2": float(hier_b4_faraday["H0"]["chi2"]),
            "H1_achromatic_chi2": float(hier_b4_faraday["H1"]["chi2"]),
            "H5_powerlaw_chi2": float(h5_pl["chi2"]),
            "H5_free_chi2": float(hier_b4_faraday["H5_free"]["chi2"]),
            "delta_chi2_H1_vs_H5pl": float(hier_b4_faraday["H1"]["chi2"] - h5_pl["chi2"]),
            "beta_0_150GHz_hat_deg": float(h5_pl["theta_rad_or_dimless"][i_b0] * RAD2DEG),
            "p_freq_hat": float(h5_pl["theta_rad_or_dimless"][i_p]),
            "sigma_p_freq": float(h5_pl["sigma_rad_or_dimless"][i_p]),
        },
        "achromatic_p0_injected": {
            "H0_chi2": float(hier_b4_achrom["H0"]["chi2"]),
            "H1_achromatic_chi2": float(hier_b4_achrom["H1"]["chi2"]),
            "H5_powerlaw_chi2": float(h5_pl_a["chi2"]),
            "p_freq_hat": float(h5_pl_a["theta_rad_or_dimless"][i_p]),
            "sigma_p_freq": float(h5_pl_a["sigma_rad_or_dimless"][i_p]),
        },
    }

    return {
        "B1_exact_recovery_and_mc_coverage": b1_summary,
        "B2_adversarial_2comp_dust_counterexample": b2_cases,
        "B3_multipole_tomography_and_gauge_invariance": b3_summary,
        "B4_achromaticity_vs_faraday": b4_summary,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Wave 1 Blue Team Cosmic Birefringence Engine (Seat N1-2) ===", flush=True)
    print("1. Running Pre-Audit Unit Tests...", flush=True)
    unit_tests = run_pre_audit_unit_tests()
    print(f"   -> {unit_tests['status']} | rel_err(rot vs full prof)={unit_tests['rel_err_rot_vs_full_profile']:.2e} "
          f"| rel_err(rot vs MK)={unit_tests['rel_err_rot_vs_minami_komatsu']:.2e} "
          f"| EIV raw->deb bias: {unit_tests['eiv_fisher_raw_rel_bias_40mc']:.3e} -> {unit_tests['eiv_fisher_debiased_rel_bias_40mc']:.3e}", flush=True)

    print("2. Solving First-Principles Axion Dark Energy & Ultralight Axion Multipole Tomography...", flush=True)
    tomo_physics = solve_axion_tomography()

    print("3. Running Exact Identifiability & Degeneracy Rank Audit (ACT 3ch, HFI 4ch, 7ch, 12ch)...", flush=True)
    rank_audit = run_identifiability_rank_audit()
    for ename, info in rank_audit.items():
        s = info["sed_principal_angles"]
        h1_nop = info["rank_audit"]["dust_plus_sync_no_prior"]["H1"]["sigma_beta_deg"]
        h3_nop = info["rank_audit"]["dust_plus_sync_no_prior"]["H3_const"]["sigma_beta_deg"]
        h3_cal = info["rank_audit"]["dust_plus_sync_with_cal_prior"]["H3_const"]["sigma_beta_deg"]
        print(f"   -> {ename}: sin(th_2d)={s['sin_theta_2comp_phys_dust']:.4f} | "
              f"sig_beta(H1,no_pr)={h1_nop:.3f} deg | sig_beta(H3,no_pr)={h3_nop:.3f} deg | sig_beta(H3,cal_pr)={h3_cal:.3f} deg", flush=True)

    print("4. Running Synthetic Multi-Frequency Benchmarks B1-B4...", flush=True)
    benchmarks = run_all_benchmarks()
    b1 = benchmarks["B1_exact_recovery_and_mc_coverage"]
    mc = b1["mc_40_runs_H3"]
    print(f"   -> B1 Asimov H3 err={b1['asimov_H3_abs_err_deg']:.2e} deg | "
          f"MC(40) beta={mc['mean_beta_deg']:+.4f} +/- {mc['std_beta_deg']:.4f} "
          f"(naive={mc['asimov_naive_fisher_sigma_deg']:.4f}, Godambe={mc['asimov_godambe_eiv_sigma_deg']:.4f}) | "
          f"pull_godambe={mc['pull_mean_godambe_eiv']:+.3f} +/- {mc['pull_std_godambe_eiv']:.3f} | "
          f"chi2={mc['mean_chi2']:.1f}/{mc['expected_dof']}", flush=True)
    for cname, cv in benchmarks["B2_adversarial_2comp_dust_counterexample"].items():
        print(f"   -> B2 [{cname}] (true=0, 353GHz EB/EE={cv['dust_EB_353_over_EE_353']:+.4f}): "
              f"H1={cv['H1_zero_dustEB']['beta_hat_deg']:+.4f} deg ({cv['H1_zero_dustEB']['spurious_sigma_significance']:+.2f} sig), "
              f"H2={cv['H2_single_SED_dustEB']['beta_hat_deg']:+.4f} deg ({cv['H2_single_SED_dustEB']['spurious_sigma_significance']:+.2f} sig), "
              f"H3={cv['H3_2comp_decorr_dustEB']['beta_hat_deg']:+.4f} deg (dChi2_H1->H3={cv['delta_chi2_H1_to_H3']:.1f}, H2->H3={cv['delta_chi2_H2_to_H3']:.1f})", flush=True)
    b3 = benchmarks["B3_multipole_tomography_and_gauge_invariance"]
    print(f"   -> B3 Axion tomo (12ch): dChi2={b3['axion_tomography_12ch']['delta_chi2_tomo_vs_const']:.2f}, "
          f"Delta_beta={b3['axion_tomography_12ch']['Delta_beta_tomo_hat_deg']:.4f} +/- {b3['axion_tomography_12ch']['sigma_Delta_beta_tomo_deg']:.4f} deg | "
          f"Gauge-inv (7ch no-prior): Delta_beta={b3['gauge_invariance_test_dust_only_7ch_no_prior']['Delta_beta_tomo_recovered_deg']:.6f} +/- {b3['gauge_invariance_test_dust_only_7ch_no_prior']['sigma_Delta_beta_tomo_deg']:.4f} deg", flush=True)
    b4 = benchmarks["B4_achromaticity_vs_faraday"]["faraday_nu_minus2_injected"]
    print(f"   -> B4 Faraday nu^-2: dChi2(H1 vs H5_pl)={b4['delta_chi2_H1_vs_H5pl']:.1f}, "
          f"p_freq={b4['p_freq_hat']:.4f} +/- {b4['sigma_p_freq']:.4f}", flush=True)

    elapsed = time.perf_counter() - t0
    results = {
        "metadata": {
            "seat": "N1-2 (Blue Team Main Lead)",
            "topic": "Topic N1: Cosmic Birefringence",
            "wave": 1,
            "provenance": "ALL_NUMERICAL_BENCHMARKS_SYNTHETIC_NO_REAL_DATA_YET",
            "elapsed_seconds": round(elapsed, 3),
            "polarization_convention": "COSMO_HEALPIX: E^o=E cos2th - B sin2th, B^o=E sin2th + B cos2th",
            "beam_cutoff_b2_min": 0.05,
        },
        "pre_audit_unit_tests": unit_tests,
        "axion_tomography_physics": tomo_physics,
        "identifiability_and_degeneracy_rank_audit": rank_audit,
        "synthetic_benchmarks": benchmarks,
    }

    out_path = Path(__file__).resolve().parent / "wave1_blue_results.json"
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(f"=== Completed in {elapsed:.2f}s. Saved results to {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
