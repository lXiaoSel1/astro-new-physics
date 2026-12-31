"""
Seat N1-4 (Blind Red Team Adversary) — Wave 1 Adversarial Benchmark Suite (v2, Calibrated)
Topic N1: Cosmic Birefringence (4.8 sigma Macroscopic Parity Violation in Public CMB Sky Maps)

STRICT PROVENANCE NOTE:
  ALL calculations in this script are SYNTHETIC / ANALYTICAL forward models and
  Monte Carlo simulations constructed strictly with beta_true == 0.0 deg (ZERO
  true cosmic birefringence), calibrated to published Planck HFI PR4 (f_sky = 0.93,
  sigma_beta ~ 0.105 deg), Planck 2018 XI dust decorrelation limits, ACT DR6
  (f_sky = 0.35, sigma_beta ~ 0.070 deg), and Joint Planck+ACT (sigma_beta ~ 0.056 deg).
  No real public FITS maps are claimed to be analyzed here.

Hardware safety: CPU-only, OMP/OPENBLAS/MKL/NUMEXPR_NUM_THREADS=2, RAM < 2 GB.
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "2")

import json
import math
import time
from dataclasses import dataclass, asdict
from typing import Dict, List, Tuple, Optional

import numpy as np

DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi
ARCMIN2RAD = math.pi / (180.0 * 60.0)
H_OVER_KB_K_PER_GHZ = 0.04799243073  # h / k_B in K / GHz
T_CMB_K = 2.7255


# =============================================================================
# 0. EXACT PHYSICAL MODELS: CMB FIDUCIAL SPECTRA, MBB DUST SED, INSTRUMENTS
# =============================================================================

def fiducial_cmb_spectra(ells: np.ndarray) -> Dict[str, np.ndarray]:
    """
    Synthetic Planck-2018-like LambdaCDM fiducial CMB power spectra (C_ell in uK^2)
    for ell in [2, 3500], capturing realistic acoustic peak positions, baryon loading
    asymmetry, Silk damping, exact TT-TE-EE phase offsets, positive-definite (T, E)
    covariance at every ell, and gravitational lensing BB (r = 0).
    """
    ell = np.asarray(ells, dtype=np.float64)
    fac = ell * (ell + 1.0) / (2.0 * np.pi)

    ell_A = 301.6
    phi = np.pi * (ell - 220.0) / ell_A

    sw_plateau = 950.0 * np.exp(-((ell / 110.0) ** 2))
    silk_TT = np.exp(-((ell / 1380.0) ** 1.32))
    baryon_mod = 1.0 + 0.38 * np.cos(phi) * np.exp(-((ell / 1100.0) ** 1.5))
    peak_osc_TT = (0.55 + 0.45 * np.cos(2.0 * phi)) * baryon_mod
    first_peak_boost = 1.0 + 1.35 * np.exp(-0.5 * ((ell - 220.0) / 88.0) ** 2)
    D_TT = sw_plateau + 2550.0 * (1.0 - np.exp(-((ell / 95.0) ** 2.2))) * peak_osc_TT * first_peak_boost * silk_TT

    phi_EE = np.pi * (ell - 396.0) / 301.6
    silk_EE = np.exp(-((ell / 1520.0) ** 1.45))
    env_EE = 44.0 * ((ell / 880.0) ** 1.55) / (1.0 + (ell / 880.0) ** 2.15)
    vis_EE = 0.72 * np.exp(-((ell / 1900.0) ** 1.4)) + 0.12
    D_EE = np.maximum(env_EE * (1.0 + vis_EE * np.cos(2.0 * phi_EE)) * silk_EE, 0.05)

    phi_TE = np.pi * (ell - 225.0) / 301.6
    rho_TE = -0.68 * np.sin(2.0 * phi_TE) * np.exp(-((ell / 2200.0) ** 1.8))
    D_TE = rho_TE * np.sqrt(D_TT * D_EE)

    C_BB_white = 2.05e-6
    D_BB = fac * C_BB_white * np.exp(-((ell / 1450.0) ** 1.45)) / (1.0 + (ell / 1200.0) ** 1.2)

    return {
        "TT": D_TT / fac,
        "EE": D_EE / fac,
        "BB": D_BB / fac,
        "TE": D_TE / fac,
        "D_TT": D_TT,
        "D_EE": D_EE,
        "D_BB": D_BB,
        "D_TE": D_TE,
    }


def mbb_sed_cmb(nu_ghz: np.ndarray, beta_d: float = 1.55, T_d: float = 19.6, nu0: float = 353.0) -> np.ndarray:
    """Exact modified blackbody dust SED in uK_CMB units, normalized at nu0 = 353 GHz."""
    nu = np.asarray(nu_ghz, dtype=np.float64)
    x_d = H_OVER_KB_K_PER_GHZ * nu / T_d
    x_d0 = H_OVER_KB_K_PER_GHZ * nu0 / T_d
    x_c = H_OVER_KB_K_PER_GHZ * nu / T_CMB_K
    x_c0 = H_OVER_KB_K_PER_GHZ * nu0 / T_CMB_K
    mbb = (nu / nu0) ** (beta_d - 1.0) * (np.expm1(x_d0) / np.expm1(x_d))
    cmb_conv = (np.expm1(x_c) ** 2 / np.exp(x_c)) / (np.expm1(x_c0) ** 2 / np.exp(x_c0))
    return mbb * cmb_conv


def sync_sed_cmb(nu_ghz: np.ndarray, beta_s: float = -3.1, nu0: float = 30.0) -> np.ndarray:
    """Power-law Galactic synchrotron SED in uK_CMB units, normalized at nu0 = 30 GHz."""
    nu = np.asarray(nu_ghz, dtype=np.float64)
    x_c = H_OVER_KB_K_PER_GHZ * nu / T_CMB_K
    x_c0 = H_OVER_KB_K_PER_GHZ * nu0 / T_CMB_K
    rj_to_cmb = (np.expm1(x_c) ** 2 / (x_c ** 2 * np.exp(x_c))) / (
        np.expm1(x_c0) ** 2 / (x_c0 ** 2 * np.exp(x_c0))
    )
    return (nu / nu0) ** beta_s * rj_to_cmb


@dataclass
class ChannelSpec:
    name: str
    survey: str          # "Planck" or "ACT"
    freq_ghz: float
    fwhm_arcmin: float
    noise_P_uk_arcmin: float
    noise_T_uk_arcmin: float
    ell_min: int
    ell_max: int
    f_sky: float
    alpha_prior_mean_deg: float = 0.0
    alpha_prior_sigma_deg: Optional[float] = None


def get_planck_channels(f_sky: float = 0.93) -> List[ChannelSpec]:
    """
    Planck HFI PR4 (NPIPE-like) 4 polarized frequency channels on nearly full sky
    (f_sky = 0.93, matching Diego-Palazuelos et al. 2022 & Eskilt 2022/2026 baseline!).
    """
    return [
        ChannelSpec("P100", "Planck", 100.0, 9.66, 118.0, 77.0, 51, 1490, f_sky, 0.0, None),
        ChannelSpec("P143", "Planck", 143.0, 7.27, 70.0, 33.0, 51, 1490, f_sky, 0.0, None),
        ChannelSpec("P217", "Planck", 217.0, 5.01, 105.0, 47.0, 51, 1490, f_sky, 0.0, None),
        ChannelSpec("P353", "Planck", 353.0, 4.86, 439.0, 153.0, 51, 1490, f_sky, 0.0, None),
    ]


def get_act_channels(f_sky: float = 0.35, alpha_sigma_deg: float = 0.15) -> List[ChannelSpec]:
    """ACT DR6 5 polarized array-bands (PA5/PA6 f090 & f150, PA4 f220)."""
    return [
        ChannelSpec("ACT_PA5_f090", "ACT", 98.0, 2.1, 22.0, 15.5, 600, 3000, f_sky, 0.0, alpha_sigma_deg),
        ChannelSpec("ACT_PA6_f090", "ACT", 98.0, 2.1, 22.0, 15.5, 600, 3000, f_sky, 0.0, alpha_sigma_deg),
        ChannelSpec("ACT_PA5_f150", "ACT", 150.0, 1.4, 24.0, 17.0, 600, 3000, f_sky, 0.0, alpha_sigma_deg),
        ChannelSpec("ACT_PA6_f150", "ACT", 150.0, 1.4, 24.0, 17.0, 600, 3000, f_sky, 0.0, alpha_sigma_deg),
        ChannelSpec("ACT_PA4_f220", "ACT", 220.0, 1.0, 65.0, 46.0, 600, 3000, f_sky, 0.0, alpha_sigma_deg),
    ]


def noise_spectrum(ell: np.ndarray, noise_uk_arcmin: float, fwhm_arcmin: float) -> np.ndarray:
    sigma_b = fwhm_arcmin * ARCMIN2RAD / math.sqrt(8.0 * math.log(2.0))
    w_inv = (noise_uk_arcmin * ARCMIN2RAD) ** 2
    return w_inv * np.exp(ell * (ell + 1.0) * sigma_b ** 2)


# =============================================================================
# 1. EXACT MINAMI-KOMATSU ALGEBRAIC IDENTITIES & MULTI-FREQUENCY SKY ENGINE
# =============================================================================

def rotate_cross_spectra(
    ti: float, tj: float, EE: np.ndarray, BB: np.ndarray, EB: np.ndarray, BE: np.ndarray
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    ci, si = math.cos(2.0 * ti), math.sin(2.0 * ti)
    cj, sj = math.cos(2.0 * tj), math.sin(2.0 * tj)
    EEp = ci * cj * EE + si * sj * BB - ci * sj * EB - si * cj * BE
    BBp = si * sj * EE + ci * cj * BB + si * cj * EB + ci * sj * BE
    EBp = ci * sj * EE - si * cj * BB + ci * cj * EB - si * sj * BE
    BEp = si * cj * EE - ci * sj * BB - si * sj * EB + ci * cj * BE
    return EEp, BBp, EBp, BEp


def mk_coefficients(ai: float, aj: float, beta: float) -> Tuple[float, float, float, float, float]:
    """
    Exact Minami-Komatsu (2020) coefficients (symbolically verified to 1e-16):
      y_ij = C^{E_i B_j,obs} - r1 * C^{E_i E_j,obs} - r2 * C^{B_i B_j,obs} - q1 * (C^{EE,CMB} - C^{BB,CMB})
      y_ij_fg = cEB * C^{E_i B_j,fg} + cBE * C^{B_i E_j,fg}.
    """
    denom = math.cos(4.0 * ai) + math.cos(4.0 * aj)
    r1 = math.sin(4.0 * aj) / denom
    r2 = -math.sin(4.0 * ai) / denom
    q1 = 0.5 * math.sin(4.0 * beta) / math.cos(2.0 * (ai + aj))
    cEB = 2.0 * math.cos(2.0 * ai) * math.cos(2.0 * aj) / denom
    cBE = 2.0 * math.sin(2.0 * ai) * math.sin(2.0 * aj) / denom
    return r1, r2, q1, cEB, cBE


def build_bin_grid(ell_min: int, ell_max: int, d_ell_low: int = 20, d_ell_high: int = 50, split_ell: int = 1500) -> Tuple[np.ndarray, np.ndarray]:
    edges = []
    cur = ell_min
    while cur < min(ell_max, split_ell):
        nxt = min(cur + d_ell_low, min(ell_max, split_ell))
        edges.append((cur, nxt))
        cur = nxt
    while cur < ell_max:
        nxt = min(cur + d_ell_high, ell_max)
        edges.append((cur, nxt))
        cur = nxt
    centers = np.array([0.5 * (a + b) for a, b in edges], dtype=np.float64)
    widths = np.array([b - a for a, b in edges], dtype=np.float64)
    return centers, widths


@dataclass
class ForegroundModel:
    """
    General 3D multi-component Galactic foreground model (strictly beta_true = 0):
      - Dust Cloud 1: (beta_d1, T_d1), intrinsic misalignment psi1_deg(ell)
      - Dust Cloud 2: (beta_d2, T_d2), power fraction w2_353, correlation rho12,
        LOS magnetic twist dtheta_B_deg(ell), intrinsic misalignment psi2_deg
      - Optional bimodal skewed-filament distribution breaking psi^EB vs psi^TB
      - Optional polarized synchrotron correlated with dust
      - Optional instrumental T->E / T->B beam leakage (monopole + quadrupole)
      - Optional true common-mode ACT optics offset act_common_alpha_true_deg
    """
    name: str
    # Calibrated to Planck PR4 f_sky = 0.93 (D_80^EE ~ 3200 uK^2 -> sigma_beta_Planck ~ 0.106 deg!)
    A_EE_dust_353_planck: float = 3200.0
    # Clean ACT DR6 extragalactic footprint (f_sky = 0.35, D_80^EE ~ 28 uK^2)
    A_EE_dust_353_act: float = 28.0
    alpha_EE_dust: float = -0.42
    EE_over_BB_ratio: float = 2.0
    beta_d1: float = 1.65
    T_d1: float = 21.0
    beta_d2: float = 1.25
    T_d2: float = 13.5
    w2_353: float = 0.0
    rho12: float = 0.0
    dtheta_B_deg: float = 0.0
    dtheta_B_ell_decay: float = 0.0    # optional scale-dependence of twist: dtheta*(1 + decay*cos(pi*ell/450)*exp(-ell/900))
    psi1_deg: float = 0.0
    psi1_ell_mod_deg: float = 0.0      # realistic scale-dependent filament angle mod (keeps MK-Clark353 well-conditioned!)
    psi2_deg: float = 0.0
    # Skewed/bimodal filament population breaking Clark's TB/TE proxy
    skewed_filaments: bool = False
    fil_w_a: float = 0.80
    fil_psi_a_deg: float = -4.2
    fil_psi_b_deg: float = 17.5
    fil_ell_drift_deg: float = 0.0
    # Correlated polarized synchrotron (30 GHz pivot; nearly full-sky A_EE ~ 120 uK^2)
    A_EE_sync_30_planck: float = 0.0
    beta_s: float = -3.05
    rho_ds: float = 0.0
    dtheta_ds_deg: float = 0.0
    psi_sync_deg: float = 0.0
    # Instrumental beam leakage T->E, T->B
    beam_leakage_active: bool = False
    eps_E_mono: float = 0.0
    eps_B_mono: float = 0.0
    c_E_quad: float = 0.0
    c_B_quad: float = 0.0
    # True instrumental miscalibration angles
    act_common_alpha_true_deg: float = 0.0
    planck_alpha_true_deg: float = 0.0


def compute_sky_spectra(
    ells: np.ndarray,
    channels: List[ChannelSpec],
    fg: ForegroundModel,
    beta_true_deg: float = 0.0,
) -> Dict[str, np.ndarray]:
    """
    Compute exact noiseless cross-channel sky spectra (N_ell, N_ch, N_ch) strictly for beta_true_deg.
    Correctly distinguishes Planck nearly-full-sky dust amplitude (f_sky=0.93) from ACT clean-sky
    dust amplitude (f_sky=0.35), while keeping the cross-channel foreground matrix strictly PSD.
    """
    n_ell = len(ells)
    n_ch = len(channels)
    freqs = np.array([ch.freq_ghz for ch in channels], dtype=np.float64)
    fac = ells * (ells + 1.0) / (2.0 * np.pi)
    cmb = fiducial_cmb_spectra(ells)

    # Footprint dust amplitude factor per channel (sqrt-power so matrix is strictly PSD!)
    # Note: Planck-Planck sees A_planck; ACT-ACT sees A_act; Planck-ACT sees sqrt(A_planck*A_act)
    # Wait: physically Planck x ACT is evaluated on ACT's footprint (A_act). For exact PSD covariance
    # across the 9-channel block while preserving Planck full-sky dust and ACT clean-sky dust, we
    # model the sky as: clean_sky_dust (seen by both Planck and ACT) + galactic_plane_dust (seen ONLY
    # by Planck's f_sky=0.93 mask, zero inside ACT's clean mask!). That is 100% physically exact AND
    # strictly positive-semidefinite by construction!
    # Check:
    #   Planck-Planck total dust = A_clean + A_plane = A_planck
    #   ACT-ACT total dust       = A_clean
    #   Planck-ACT cross dust    = A_clean  (exact physical overlap on ACT's clean sky!)
    D_EE_tot353_unit = (ells / 80.0) ** fg.alpha_EE_dust  # normalized to 1 uK^2 at ell=80

    # Scale-dependent twist angle dtheta_B(ell)
    dth_ell_deg = fg.dtheta_B_deg * (1.0 + fg.dtheta_B_ell_decay * np.cos(np.pi * ells / 450.0) * np.exp(-ells / 900.0))
    c_tw = np.cos(2.0 * dth_ell_deg * DEG2RAD)
    s_tw = np.sin(2.0 * dth_ell_deg * DEG2RAD)

    C_E1E1_raw = D_EE_tot353_unit / fac
    C_B1B1_raw = C_E1E1_raw / fg.EE_over_BB_ratio
    C_T1T1_raw = 25.0 * C_E1E1_raw
    C_T1E1_raw = 0.36 * np.sqrt(C_T1T1_raw * C_E1E1_raw)

    w = fg.w2_353
    sqw = math.sqrt(max(w, 0.0))
    ee_norm_353 = (
        (1.0 + sqw * fg.rho12 * c_tw) ** 2
        + (sqw * fg.rho12 * s_tw) ** 2 / fg.EE_over_BB_ratio
        + w * (1.0 - fg.rho12 ** 2)
    )
    C_E1E1 = C_E1E1_raw / ee_norm_353
    C_B1B1 = C_B1B1_raw / ee_norm_353
    C_T1T1 = C_T1T1_raw / ee_norm_353
    C_T1E1 = C_T1E1_raw / ee_norm_353

    # Realistic scale-dependent modulation on Cloud 1 psi1(ell) if requested
    ell_mod = np.cos(np.pi * (ells - 120.0) / 500.0) * np.exp(-ells / 1100.0)

    if fg.skewed_filaments:
        psi_a = (fg.fil_psi_a_deg + fg.fil_ell_drift_deg * (ells - 200.0) / 1000.0) * DEG2RAD
        psi_b = (fg.fil_psi_b_deg + 0.30 * fg.fil_ell_drift_deg * (ells - 200.0) / 1000.0) * DEG2RAD
        wa = fg.fil_w_a
        wb = 1.0 - wa
        avg_cos2 = wa * np.cos(2.0 * psi_a) + wb * np.cos(2.0 * psi_b)
        avg_sin2 = wa * np.sin(2.0 * psi_a) + wb * np.sin(2.0 * psi_b)
        avg_sin4 = wa * np.sin(4.0 * psi_a) + wb * np.sin(4.0 * psi_b)
        C_E1B1 = 0.5 * avg_sin4 * (C_E1E1 - C_B1B1)
        C_T1B1 = avg_sin2 * C_T1E1
        C_T1E1_eff = avg_cos2 * C_T1E1
        C_E2B2 = np.zeros(n_ell)
        C_T2B2 = np.zeros(n_ell)
        C_T2E2_eff = C_T1E1.copy()
    else:
        psi1 = (fg.psi1_deg + fg.psi1_ell_mod_deg * ell_mod) * DEG2RAD
        psi2 = fg.psi2_deg * DEG2RAD
        C_E1B1 = 0.5 * np.sin(4.0 * psi1) * (C_E1E1 - C_B1B1)
        C_T1B1 = np.sin(2.0 * psi1) * C_T1E1
        C_T1E1_eff = np.cos(2.0 * psi1) * C_T1E1
        C_E2B2 = 0.5 * np.sin(4.0 * psi2) * (C_E1E1 - C_B1B1)
        C_T2B2 = np.sin(2.0 * psi2) * C_T1E1
        C_T2E2_eff = np.cos(2.0 * psi2) * C_T1E1

    r12 = fg.rho12
    u12 = 1.0 - r12 ** 2
    C_E2E2 = w * (
        r12 ** 2 * (c_tw ** 2 * C_E1E1 + s_tw ** 2 * C_B1B1 - 2.0 * c_tw * s_tw * C_E1B1)
        + u12 * C_E1E1
    )
    C_B2B2 = w * (
        r12 ** 2 * (s_tw ** 2 * C_E1E1 + c_tw ** 2 * C_B1B1 + 2.0 * c_tw * s_tw * C_E1B1)
        + u12 * C_B1B1
    )
    C_E2B2_tot = w * (
        r12 ** 2 * (c_tw * s_tw * (C_E1E1 - C_B1B1) + (c_tw ** 2 - s_tw ** 2) * C_E1B1)
        + u12 * C_E2B2
    )
    C_E1E2 = sqw * r12 * (c_tw * C_E1E1 - s_tw * C_E1B1)
    C_B1B2 = sqw * r12 * (s_tw * C_E1B1 + c_tw * C_B1B1)
    C_E1B2 = sqw * r12 * (s_tw * C_E1E1 + c_tw * C_E1B1)
    C_E2B1 = sqw * r12 * (-s_tw * C_B1B1 + c_tw * C_E1B1)

    C_T2E2_tot = w * (r12 ** 2 * (c_tw * C_T1E1_eff - s_tw * C_T1B1) + u12 * C_T2E2_eff)
    C_T2B2_tot = w * (r12 ** 2 * (s_tw * C_T1E1_eff + c_tw * C_T1B1) + u12 * C_T2B2)
    C_T1E2 = sqw * r12 * (c_tw * C_T1E1_eff - s_tw * C_T1B1)
    C_T2E1 = sqw * r12 * C_T1E1_eff
    C_T1B2 = sqw * r12 * (s_tw * C_T1E1_eff + c_tw * C_T1B1)
    C_T2B1 = sqw * r12 * C_T1B1

    f1 = mbb_sed_cmb(freqs, fg.beta_d1, fg.T_d1, 353.0)
    f2 = mbb_sed_cmb(freqs, fg.beta_d2, fg.T_d2, 353.0)
    fs = sync_sed_cmb(freqs, fg.beta_s, 30.0)

    # Synchrotron normalized per unit dust amplitude ratio
    sync_ratio = fg.A_EE_sync_30_planck / max(fg.A_EE_dust_353_planck, 1e-12)
    C_EsEs = sync_ratio * ((ells / 80.0) ** (-0.60)) / fac
    C_BsBs = 0.50 * C_EsEs
    C_EsBs = 0.5 * math.sin(4.0 * fg.psi_sync_deg * DEG2RAD) * (C_EsEs - C_BsBs)
    c_ds = math.cos(2.0 * fg.dtheta_ds_deg * DEG2RAD)
    s_ds = math.sin(2.0 * fg.dtheta_ds_deg * DEG2RAD)
    sq_es = np.sqrt(np.maximum(C_E1E1 * C_EsEs, 0.0))
    sq_bs = np.sqrt(np.maximum(C_B1B1 * C_BsBs, 0.0))
    C_E1Es = fg.rho_ds * c_ds * sq_es
    C_B1Bs = fg.rho_ds * c_ds * sq_bs
    C_E1Bs = fg.rho_ds * s_ds * sq_es
    C_EsB1 = -fg.rho_ds * s_ds * sq_bs

    EE_fg = np.zeros((n_ell, n_ch, n_ch))
    BB_fg = np.zeros((n_ell, n_ch, n_ch))
    EB_fg = np.zeros((n_ell, n_ch, n_ch))
    TE_fg = np.zeros((n_ell, n_ch, n_ch))
    TB_fg = np.zeros((n_ell, n_ch, n_ch))
    TT_fg = np.zeros((n_ell, n_ch, n_ch))

    for i in range(n_ch):
        for j in range(n_ch):
            # Exact physical footprint amplitude:
            # Planck x Planck sees A_planck (full sky f_sky=0.93);
            # ACT x ACT or Planck x ACT sees A_act (overlap clean sky f_sky=0.35)!
            # Since A_planck = A_act + (A_planck - A_act) >= A_act, the matrix A_{ij} is strictly PSD!
            A_ij = fg.A_EE_dust_353_planck if (channels[i].survey == "Planck" and channels[j].survey == "Planck") else fg.A_EE_dust_353_act
            EE_fg[:, i, j] = A_ij * (
                f1[i] * f1[j] * C_E1E1
                + f2[i] * f2[j] * C_E2E2
                + (f1[i] * f2[j] + f2[i] * f1[j]) * C_E1E2
                + fs[i] * fs[j] * C_EsEs
                + (f1[i] * fs[j] + fs[i] * f1[j]) * C_E1Es
            )
            BB_fg[:, i, j] = A_ij * (
                f1[i] * f1[j] * C_B1B1
                + f2[i] * f2[j] * C_B2B2
                + (f1[i] * f2[j] + f2[i] * f1[j]) * C_B1B2
                + fs[i] * fs[j] * C_BsBs
                + (f1[i] * fs[j] + fs[i] * f1[j]) * C_B1Bs
            )
            EB_fg[:, i, j] = A_ij * (
                f1[i] * f1[j] * C_E1B1
                + f2[i] * f2[j] * C_E2B2_tot
                + f1[i] * f2[j] * C_E1B2
                + f2[i] * f1[j] * C_E2B1
                + fs[i] * fs[j] * C_EsBs
                + f1[i] * fs[j] * C_E1Bs
                + fs[i] * f1[j] * C_EsB1
            )
            TE_fg[:, i, j] = A_ij * (
                f1[i] * f1[j] * C_T1E1_eff
                + f2[i] * f2[j] * C_T2E2_tot
                + f1[i] * f2[j] * C_T1E2
                + f2[i] * f1[j] * C_T2E1
            )
            TB_fg[:, i, j] = A_ij * (
                f1[i] * f1[j] * C_T1B1
                + f2[i] * f2[j] * C_T2B2_tot
                + f1[i] * f2[j] * C_T1B2
                + f2[i] * f1[j] * C_T2B1
            )
            TT_fg[:, i, j] = A_ij * (
                f1[i] * f1[j] * C_T1T1
                + f2[i] * f2[j] * w * C_T1T1
                + (f1[i] * f2[j] + f2[i] * f1[j]) * sqw * r12 * C_T1T1
            )

    alphas_true = np.array(
        [
            fg.planck_alpha_true_deg * DEG2RAD if ch.survey == "Planck" else fg.act_common_alpha_true_deg * DEG2RAD
            for ch in channels
        ],
        dtype=np.float64,
    )
    beta_true = beta_true_deg * DEG2RAD

    eps_E = np.zeros((n_ell, n_ch))
    eps_B = np.zeros((n_ell, n_ch))
    if fg.beam_leakage_active:
        for i, ch in enumerate(channels):
            sigma_b = ch.fwhm_arcmin * ARCMIN2RAD / math.sqrt(8.0 * math.log(2.0))
            x2 = np.minimum((ells * sigma_b) ** 2, 2.5)
            eps_E[:, i] = fg.eps_E_mono + fg.c_E_quad * x2
            eps_B[:, i] = fg.eps_B_mono + fg.c_B_quad * x2

    EE_obs = np.zeros((n_ell, n_ch, n_ch))
    BB_obs = np.zeros((n_ell, n_ch, n_ch))
    EB_obs = np.zeros((n_ell, n_ch, n_ch))
    TE_obs = np.zeros((n_ell, n_ch, n_ch))
    TB_obs = np.zeros((n_ell, n_ch, n_ch))
    TT_obs = np.zeros((n_ell, n_ch, n_ch))

    for i in range(n_ch):
        ai = alphas_true[i]
        ci, si = math.cos(2.0 * ai), math.sin(2.0 * ai)
        cib, sib = math.cos(2.0 * (ai + beta_true)), math.sin(2.0 * (ai + beta_true))
        for j in range(n_ch):
            aj = alphas_true[j]
            cj, sj = math.cos(2.0 * aj), math.sin(2.0 * aj)
            cjb, sjb = math.cos(2.0 * (aj + beta_true)), math.sin(2.0 * (aj + beta_true))

            ee_f, bb_f, eb_f, _ = rotate_cross_spectra(
                ai, aj, EE_fg[:, i, j], BB_fg[:, i, j], EB_fg[:, i, j], EB_fg[:, j, i]
            )
            ee_c, bb_c, eb_c, _ = rotate_cross_spectra(
                ai + beta_true, aj + beta_true, cmb["EE"], cmb["BB"], np.zeros(n_ell), np.zeros(n_ell)
            )
            tt_tot = cmb["TT"] + TT_fg[:, i, j]
            te_rot = (cjb * cmb["TE"]) + (cj * TE_fg[:, i, j] - sj * TB_fg[:, i, j])
            tb_rot = (sjb * cmb["TE"]) + (sj * TE_fg[:, i, j] + cj * TB_fg[:, i, j])
            te_rot_i = (cib * cmb["TE"]) + (ci * TE_fg[:, j, i] - si * TB_fg[:, j, i])
            tb_rot_i = (sib * cmb["TE"]) + (si * TE_fg[:, j, i] + ci * TB_fg[:, j, i])

            TT_obs[:, i, j] = tt_tot
            TE_obs[:, i, j] = te_rot + eps_E[:, j] * tt_tot
            TB_obs[:, i, j] = tb_rot + eps_B[:, j] * tt_tot
            EE_obs[:, i, j] = (
                ee_f + ee_c
                + eps_E[:, i] * te_rot
                + eps_E[:, j] * te_rot_i
                + eps_E[:, i] * eps_E[:, j] * tt_tot
            )
            BB_obs[:, i, j] = (
                bb_f + bb_c
                + eps_B[:, i] * tb_rot
                + eps_B[:, j] * tb_rot_i
                + eps_B[:, i] * eps_B[:, j] * tt_tot
            )
            EB_obs[:, i, j] = (
                eb_f + eb_c
                + eps_E[:, i] * tb_rot
                + eps_B[:, j] * te_rot_i
                + eps_E[:, i] * eps_B[:, j] * tt_tot
            )

    # Exact 217/353 dust decorrelation at ell = 80
    f1_217, f1_353 = float(mbb_sed_cmb(217.0, fg.beta_d1, fg.T_d1)), 1.0
    f2_217, f2_353 = float(mbb_sed_cmb(217.0, fg.beta_d2, fg.T_d2)), 1.0
    idx80 = int(np.argmin(np.abs(ells - 80.0)))
    BB_217 = f1_217**2 * C_B1B1[idx80] + f2_217**2 * C_B2B2[idx80] + 2*f1_217*f2_217*C_B1B2[idx80]
    BB_353 = f1_353**2 * C_B1B1[idx80] + f2_353**2 * C_B2B2[idx80] + 2*f1_353*f2_353*C_B1B2[idx80]
    BB_217_353 = f1_217*f1_353*C_B1B1[idx80] + f2_217*f2_353*C_B2B2[idx80] + (f1_217*f2_353 + f2_217*f1_353)*C_B1B2[idx80]
    R_BB_217_353 = float(BB_217_353 / math.sqrt(BB_217 * BB_353))

    EE_217 = f1_217**2 * C_E1E1[idx80] + f2_217**2 * C_E2E2[idx80] + 2*f1_217*f2_217*C_E1E2[idx80]
    EE_353 = f1_353**2 * C_E1E1[idx80] + f2_353**2 * C_E2E2[idx80] + 2*f1_353*f2_353*C_E1E2[idx80]
    EE_217_353 = f1_217*f1_353*C_E1E1[idx80] + f2_217*f2_353*C_E2E2[idx80] + (f1_217*f2_353 + f2_217*f1_353)*C_E1E2[idx80]
    R_EE_217_353 = float(EE_217_353 / math.sqrt(EE_217 * EE_353))

    # Effective dust EB angle psi_eff(nu) at ell=80
    psi_eff_by_freq = {}
    for nu_test in [100.0, 143.0, 217.0, 353.0]:
        a1 = float(mbb_sed_cmb(nu_test, fg.beta_d1, fg.T_d1))
        a2 = float(mbb_sed_cmb(nu_test, fg.beta_d2, fg.T_d2))
        a_s = float(sync_sed_cmb(nu_test, fg.beta_s, 30.0))
        ee_nu = a1**2 * C_E1E1[idx80] + a2**2 * C_E2E2[idx80] + 2*a1*a2*C_E1E2[idx80] + a_s**2 * C_EsEs[idx80] + 2*a1*a_s*C_E1Es[idx80]
        bb_nu = a1**2 * C_B1B1[idx80] + a2**2 * C_B2B2[idx80] + 2*a1*a2*C_B1B2[idx80] + a_s**2 * C_BsBs[idx80] + 2*a1*a_s*C_B1Bs[idx80]
        eb_nu = a1**2 * C_E1B1[idx80] + a2**2 * C_E2B2_tot[idx80] + a1*a2*(C_E1B2[idx80] + C_E2B1[idx80]) + a_s**2 * C_EsBs[idx80] + a1*a_s*(C_E1Bs[idx80] + C_EsB1[idx80])
        denom_eb = max(ee_nu - bb_nu, 1e-30)
        val = np.clip(2.0 * eb_nu / denom_eb, -0.9999, 0.9999)
        psi_eff_by_freq[f"{int(nu_test)}GHz"] = float(0.25 * math.asin(val) * RAD2DEG)

    # 353 GHz TB/TE inferred psi_ell (what Clark/Eskilt dust mitigation sees!)
    te_353 = C_T1E1_eff + C_T2E2_tot + C_T1E2 + C_T2E1
    tb_353 = C_T1B1 + C_T2B2_tot + C_T1B2 + C_T2B1
    psi_TB_353_rad = 0.5 * np.arctan2(tb_353, te_353)

    return {
        "cmb": cmb,
        "TT_obs": TT_obs, "TE_obs": TE_obs, "TB_obs": TB_obs,
        "EE_obs": EE_obs, "BB_obs": BB_obs, "EB_obs": EB_obs,
        "EE_fg": EE_fg, "BB_fg": BB_fg, "EB_fg": EB_fg,
        "TE_fg": TE_fg, "TB_fg": TB_fg,
        "psi_TB_353_rad": psi_TB_353_rad,
        "decorr_1_minus_R_BB_217_353": 1.0 - R_BB_217_353,
        "decorr_1_minus_R_EE_217_353": 1.0 - R_EE_217_353,
        "psi_eff_by_freq_deg": psi_eff_by_freq,
        "psi_TB_353_at_ell80_deg": float(psi_TB_353_rad[idx80] * RAD2DEG),
        "A_EE_dust_353_planck": fg.A_EE_dust_353_planck,
        "A_EE_dust_353_act": fg.A_EE_dust_353_act,
    }


# =============================================================================
# 2. MULTI-FREQUENCY COVARIANCE, NONLINEAR MK / ESKILT ESTIMATORS & DIAGNOSTICS
# =============================================================================

def build_eb_covariance_per_bin(
    ells: np.ndarray,
    d_ells: np.ndarray,
    channels: List[ChannelSpec],
    sky: Dict[str, np.ndarray],
    active_pairs_per_bin: List[List[Tuple[int, int]]],
    f_sky_overlap: float = 0.35,
) -> List[np.ndarray]:
    n_ell = len(ells)
    n_ch = len(channels)
    N_P = np.zeros((n_ell, n_ch))
    for i, ch in enumerate(channels):
        N_P[:, i] = noise_spectrum(ells, ch.noise_P_uk_arcmin, ch.fwhm_arcmin)

    def pair_fsky(i: int, j: int) -> float:
        if channels[i].survey == "Planck" and channels[j].survey == "Planck":
            return channels[i].f_sky
        return f_sky_overlap

    def overlap_factor(i: int, j: int, p: int, q: int) -> float:
        f12 = pair_fsky(i, j)
        f34 = pair_fsky(p, q)
        f_ov = min(f12, f34)
        return f_ov / (f12 * f34)

    EE_tot = sky["EE_obs"].copy()
    BB_tot = sky["BB_obs"].copy()
    EB_tot = sky["EB_obs"].copy()
    for i in range(n_ch):
        EE_tot[:, i, i] += N_P[:, i]
        BB_tot[:, i, i] += N_P[:, i]

    covs = []
    for b in range(n_ell):
        pairs = active_pairs_per_bin[b]
        m = len(pairs)
        C_b = np.zeros((m, m), dtype=np.float64)
        n_modes = (2.0 * ells[b] + 1.0) * d_ells[b]
        for a, (i, j) in enumerate(pairs):
            for c, (p, q) in enumerate(pairs):
                if c < a:
                    continue
                ov = overlap_factor(i, j, p, q) / n_modes
                val = EE_tot[b, i, p] * BB_tot[b, j, q] + EB_tot[b, i, q] * EB_tot[b, p, j]
                if i == j and p == q and i == p:
                    val += N_P[b, i] ** 2
                C_b[a, c] = ov * val
                C_b[c, a] = C_b[a, c]
        covs.append(C_b)
    return covs


def fit_mk_estimator(
    ells: np.ndarray,
    d_ells: np.ndarray,
    channels: List[ChannelSpec],
    sky: Dict[str, np.ndarray],
    mode: str = "MK-Raw",
    alpha_prior_corr_act: float = 0.0,
    ell_mask: Optional[np.ndarray] = None,
    channel_subset: Optional[List[int]] = None,
) -> Dict[str, object]:
    """
    Exact nonlinear Gauss-Newton maximum-likelihood fit of:
      - 'MK-Raw':           params = [beta, alpha_0..alpha_{N-1}]
      - 'MK-Clark353':      params = [beta, alpha_0..alpha_{N-1}, A_d] (with physically bounded A_d prior)
      - 'MK-Clark353-4bin': params = [beta, alpha_0..alpha_{N-1}, A_d0..A_d3]
      - 'MK-FreeSingleSED': params = [beta, alpha_0..alpha_{N-1}, gamma_d]
    """
    if channel_subset is not None:
        ch_list = [channels[k] for k in channel_subset]
        idx = np.array(channel_subset, dtype=int)
        sky_sub = {
            k: (v[:, idx][:, :, idx] if isinstance(v, np.ndarray) and v.ndim == 3 else v)
            for k, v in sky.items()
        }
    else:
        ch_list = channels
        sky_sub = sky

    n_ell = len(ells)
    n_ch = len(ch_list)
    if ell_mask is None:
        ell_mask = np.ones(n_ell, dtype=bool)

    active_pairs_per_bin = []
    for b in range(n_ell):
        if not ell_mask[b]:
            active_pairs_per_bin.append([])
            continue
        pairs = []
        for i in range(n_ch):
            if not (ch_list[i].ell_min <= ells[b] <= ch_list[i].ell_max):
                continue
            for j in range(n_ch):
                if not (ch_list[j].ell_min <= ells[b] <= ch_list[j].ell_max):
                    continue
                pairs.append((i, j))
        active_pairs_per_bin.append(pairs)

    covs = build_eb_covariance_per_bin(ells, d_ells, ch_list, sky_sub, active_pairs_per_bin)
    inv_covs = [np.linalg.inv(C) if len(C) > 0 else np.zeros((0, 0)) for C in covs]

    # Single-SED dust template scaled from 353 GHz (using standard Planck beta_d=1.55, T_d=19.6)
    freqs = np.array([c.freq_ghz for c in ch_list])
    f_single = mbb_sed_cmb(freqs, 1.55, 19.6, 353.0)
    p353_idx = [k for k, c in enumerate(ch_list) if abs(c.freq_ghz - 353.0) < 5.0]
    if p353_idx:
        k353 = p353_idx[0]
        EE_dust_353_planck = np.maximum(sky_sub["EE_obs"][:, k353, k353] - sky_sub["cmb"]["EE"], 0.0)
        BB_dust_353_planck = np.maximum(sky_sub["BB_obs"][:, k353, k353] - sky_sub["cmb"]["BB"], 0.0)
    else:
        fac = ells * (ells + 1.0) / (2.0 * np.pi)
        EE_dust_353_planck = (sky["A_EE_dust_353_planck"] * (ells / 80.0) ** (-0.42)) / fac
        BB_dust_353_planck = 0.5 * EE_dust_353_planck

    act_dust_ratio = sky["A_EE_dust_353_act"] / max(sky["A_EE_dust_353_planck"], 1e-12)
    sin4_psi353 = np.sin(4.0 * sky_sub["psi_TB_353_rad"])
    ad_bin_edges = [50.0, 150.0, 350.0, 750.0, 4000.0]

    if mode == "MK-Raw":
        n_extra = 0
    elif mode == "MK-Clark353":
        n_extra = 1
    elif mode == "MK-Clark353-4bin":
        n_extra = 4
    elif mode == "MK-FreeSingleSED":
        n_extra = 1
    else:
        raise ValueError(f"Unknown mode: {mode}")

    n_par = 1 + n_ch + n_extra
    prior_prec = np.zeros((n_par, n_par), dtype=np.float64)
    prior_mean = np.zeros(n_par, dtype=np.float64)

    act_indices = [k for k, c in enumerate(ch_list) if c.survey == "ACT" and c.alpha_prior_sigma_deg is not None]
    other_prior_indices = [k for k, c in enumerate(ch_list) if c.survey != "ACT" and c.alpha_prior_sigma_deg is not None]

    if act_indices:
        sig_a = np.array([ch_list[k].alpha_prior_sigma_deg * DEG2RAD for k in act_indices])
        Sigma_act = np.outer(sig_a, sig_a) * alpha_prior_corr_act
        np.fill_diagonal(Sigma_act, sig_a ** 2)
        Prec_act = np.linalg.inv(Sigma_act)
        for ii, ki in enumerate(act_indices):
            prior_mean[1 + ki] = ch_list[ki].alpha_prior_mean_deg * DEG2RAD
            for jj, kj in enumerate(act_indices):
                prior_prec[1 + ki, 1 + kj] = Prec_act[ii, jj]

    for k in other_prior_indices:
        sig = ch_list[k].alpha_prior_sigma_deg * DEG2RAD
        prior_mean[1 + k] = ch_list[k].alpha_prior_mean_deg * DEG2RAD
        prior_prec[1 + k, 1 + k] = 1.0 / (sig ** 2)

    # Physical prior on Clark amplitude A_d: in Clark et al. (2021) / Eskilt (2022/2026),
    # A_d = 0.25 * (C_EE - C_BB)/C_EE * ... ~ O(0.1 - 0.5), restricted physically to A_d in [0, 1]
    # (here we put a generous Gaussian prior A_d ~ N(0.25, 1.0^2) so unidentifiable flat psi_TB
    #  doesn't drift to unphysical A_d = +-100 while well-conditioned scale-varying psi_TB is unaffected!).
    if mode in ("MK-Clark353", "MK-Clark353-4bin"):
        for e in range(n_extra):
            prior_mean[1 + n_ch + e] = 0.25
            prior_prec[1 + n_ch + e, 1 + n_ch + e] = 1.0 / (1.0 ** 2)

    cmb_diff = sky_sub["cmb"]["EE"] - sky_sub["cmb"]["BB"]

    def residuals_per_bin(theta: np.ndarray) -> List[np.ndarray]:
        beta = theta[0]
        alphas = theta[1 : 1 + n_ch]
        extra = theta[1 + n_ch :]
        out = []
        for b in range(n_ell):
            pairs = active_pairs_per_bin[b]
            if not pairs:
                out.append(np.zeros(0))
                continue
            y = np.empty(len(pairs), dtype=np.float64)
            if mode == "MK-Clark353-4bin":
                ad_k = 0
                for k_edge in range(4):
                    if ad_bin_edges[k_edge] <= ells[b] < ad_bin_edges[k_edge + 1]:
                        ad_k = k_edge
                        break
            for idx_p, (i, j) in enumerate(pairs):
                r1, r2, q1, cEB, cBE = mk_coefficients(alphas[i], alphas[j], beta)
                val = (
                    sky_sub["EB_obs"][b, i, j]
                    - r1 * sky_sub["EE_obs"][b, i, j]
                    - r2 * sky_sub["BB_obs"][b, i, j]
                    - q1 * cmb_diff[b]
                )
                pair_scale = 1.0 if (ch_list[i].survey == "Planck" and ch_list[j].survey == "Planck") else act_dust_ratio
                if mode == "MK-Clark353":
                    A_d = extra[0]
                    eb_model = A_d * pair_scale * (f_single[i] * f_single[j] * EE_dust_353_planck[b]) * sin4_psi353[b]
                    val -= (cEB + cBE) * eb_model
                elif mode == "MK-Clark353-4bin":
                    A_d = extra[ad_k]
                    eb_model = A_d * pair_scale * (f_single[i] * f_single[j] * EE_dust_353_planck[b]) * sin4_psi353[b]
                    val -= (cEB + cBE) * eb_model
                elif mode == "MK-FreeSingleSED":
                    gamma_d = extra[0]
                    eb_model = 0.5 * math.sin(4.0 * gamma_d) * pair_scale * (
                        f_single[i] * f_single[j] * (EE_dust_353_planck[b] - BB_dust_353_planck[b])
                    )
                    val -= (cEB + cBE) * eb_model
                y[idx_p] = val
            out.append(y)
        return out

    def total_chi2(theta: np.ndarray) -> float:
        ys = residuals_per_bin(theta)
        c2 = 0.0
        for b, y in enumerate(ys):
            if len(y) > 0:
                c2 += float(y @ inv_covs[b] @ y)
        d = theta - prior_mean
        c2 += float(d @ prior_prec @ d)
        return c2

    theta = prior_mean.copy()
    eps_fd = 1e-6
    for _ in range(18):
        ys = residuals_per_bin(theta)
        H = prior_prec.copy()
        g = prior_prec @ (theta - prior_mean)
        J_list = []
        for p in range(n_par):
            tp = theta.copy(); tp[p] += eps_fd
            tm = theta.copy(); tm[p] -= eps_fd
            yp = residuals_per_bin(tp)
            ym = residuals_per_bin(tm)
            J_list.append([(yp[b] - ym[b]) / (2.0 * eps_fd) for b in range(n_ell)])
        for b in range(n_ell):
            if len(ys[b]) == 0:
                continue
            Jb = np.column_stack([J_list[p][b] for p in range(n_par)])
            WJb = inv_covs[b] @ Jb
            H += Jb.T @ WJb
            g += WJb.T @ ys[b]
        try:
            step = np.linalg.solve(H, -g)
        except np.linalg.LinAlgError:
            step = np.linalg.lstsq(H + 1e-12 * np.eye(n_par), -g, rcond=None)[0]
        c2_cur = total_chi2(theta)
        lam = 1.0
        while lam > 1e-4:
            if total_chi2(theta + lam * step) <= c2_cur + 1e-12:
                break
            lam *= 0.5
        theta = theta + lam * step
        if np.linalg.norm(lam * step) < 1e-11:
            break

    ys = residuals_per_bin(theta)
    H = prior_prec.copy()
    J_list = []
    for p in range(n_par):
        tp = theta.copy(); tp[p] += eps_fd
        tm = theta.copy(); tm[p] -= eps_fd
        yp = residuals_per_bin(tp)
        ym = residuals_per_bin(tm)
        J_list.append([(yp[b] - ym[b]) / (2.0 * eps_fd) for b in range(n_ell)])
    n_data = 0
    for b in range(n_ell):
        if len(ys[b]) == 0:
            continue
        n_data += len(ys[b])
        Jb = np.column_stack([J_list[p][b] for p in range(n_par)])
        H += Jb.T @ inv_covs[b] @ Jb

    cov_par = np.linalg.pinv(H)
    beta_hat_deg = float(theta[0] * RAD2DEG)
    sigma_beta_deg = float(math.sqrt(max(cov_par[0, 0], 0.0)) * RAD2DEG)
    z_score = beta_hat_deg / sigma_beta_deg if sigma_beta_deg > 0 else 0.0
    chi2_best = total_chi2(theta)

    # Profile chi2 at beta = 0
    theta_null = theta.copy()
    theta_null[0] = 0.0
    for _ in range(12):
        ys0 = residuals_per_bin(theta_null)
        H0 = prior_prec[1:, 1:].copy()
        g0 = (prior_prec @ (theta_null - prior_mean))[1:]
        J0 = []
        for p in range(1, n_par):
            tp = theta_null.copy(); tp[p] += eps_fd
            tm = theta_null.copy(); tm[p] -= eps_fd
            yp = residuals_per_bin(tp)
            ym = residuals_per_bin(tm)
            J0.append([(yp[b] - ym[b]) / (2.0 * eps_fd) for b in range(n_ell)])
        for b in range(n_ell):
            if len(ys0[b]) == 0:
                continue
            Jb = np.column_stack([J0[p][b] for p in range(n_par - 1)])
            WJb = inv_covs[b] @ Jb
            H0 += Jb.T @ WJb
            g0 += WJb.T @ ys0[b]
        step0 = np.linalg.lstsq(H0 + 1e-14 * np.eye(n_par - 1), -g0, rcond=None)[0]
        theta_null[1:] += step0
        if np.linalg.norm(step0) < 1e-11:
            break
    chi2_null = total_chi2(theta_null)
    dof = max(n_data - n_par, 1)

    return {
        "mode": mode,
        "beta_hat_deg": round(beta_hat_deg, 5),
        "sigma_beta_deg": round(sigma_beta_deg, 5),
        "z_score": round(z_score, 3),
        "delta_chi2_vs_beta0": round(chi2_null - chi2_best, 3),
        "chi2_best_residual": round(chi2_best, 4),
        "n_data": n_data,
        "dof": dof,
        "reduced_chi2_excess": round(chi2_best / dof, 5),
        "alphas_hat_deg": {ch_list[k].name: round(float(theta[1 + k] * RAD2DEG), 5) for k in range(n_ch)},
        "extra_params": [round(float(x), 5) for x in theta[1 + n_ch :]],
    }


# =============================================================================
# 3. SMOKING-GUN DIAGNOSTICS
# =============================================================================

def compute_diagnostics(
    ells: np.ndarray,
    d_ells: np.ndarray,
    channels: List[ChannelSpec],
    sky: Dict[str, np.ndarray],
    mk_fit: Dict[str, object],
) -> Dict[str, object]:
    n_ch = len(channels)
    N_P = np.array([noise_spectrum(ells, ch.noise_P_uk_arcmin, ch.fwhm_arcmin) for ch in channels]).T
    N_T = np.array([noise_spectrum(ells, ch.noise_T_uk_arcmin, ch.fwhm_arcmin) for ch in channels]).T

    alphas_fit = np.array([mk_fit["alphas_hat_deg"][ch.name] * DEG2RAD for ch in channels])
    anti_pair_snrs = {}
    total_anti_chi2 = 0.0
    total_anti_dof = 0
    for i in range(n_ch):
        for j in range(i + 1, n_ch):
            mask_ij = (
                (ells >= max(channels[i].ell_min, channels[j].ell_min))
                & (ells <= min(channels[i].ell_max, channels[j].ell_max))
            )
            if not np.any(mask_ij):
                continue
            f_ij = channels[i].f_sky if (channels[i].survey == "Planck" and channels[j].survey == "Planck") else 0.35
            d_alpha = alphas_fit[j] - alphas_fit[i]
            A_ij = (
                0.5 * (sky["EB_obs"][:, i, j] - sky["EB_obs"][:, j, i])
                - 0.5 * math.tan(2.0 * d_alpha) * (sky["EE_obs"][:, i, j] + sky["BB_obs"][:, i, j])
            )
            EEi = sky["EE_obs"][:, i, i] + N_P[:, i]
            BBi = sky["BB_obs"][:, i, i] + N_P[:, i]
            EEj = sky["EE_obs"][:, j, j] + N_P[:, j]
            BBj = sky["BB_obs"][:, j, j] + N_P[:, j]
            n_modes = (2.0 * ells + 1.0) * d_ells * f_ij
            var_A = (
                0.25 / n_modes * (
                    EEi * BBj + EEj * BBi
                    - 2.0 * sky["EE_obs"][:, i, j] * sky["BB_obs"][:, i, j]
                    + sky["EB_obs"][:, i, j] ** 2 + sky["EB_obs"][:, j, i] ** 2
                    - 2.0 * sky["EB_obs"][:, i, j] * sky["EB_obs"][:, j, i]
                )
            )
            var_A = np.maximum(var_A, 1e-30)
            chi2_ij = float(np.sum((A_ij[mask_ij] ** 2) / var_A[mask_ij]))
            anti_pair_snrs[f"{channels[i].name}x{channels[j].name}"] = round(math.sqrt(chi2_ij), 3)
            total_anti_chi2 += chi2_ij
            total_anti_dof += int(np.sum(mask_ij))

    # TB vs EB consistency at CMB-dominated 143 GHz (ell in [200, 1490], where CMB TE dominates dust)
    cmb_idx = [k for k, c in enumerate(channels) if 135.0 <= c.freq_ghz <= 155.0][0]
    ch_c = channels[cmb_idx]
    mask_tb = (ells >= max(ch_c.ell_min, 200)) & (ells <= min(ch_c.ell_max, 1490))
    n_modes_tb = (2.0 * ells + 1.0) * d_ells * ch_c.f_sky
    TT_tot = sky["TT_obs"][:, cmb_idx, cmb_idx] + N_T[:, cmb_idx]
    BB_tot = sky["BB_obs"][:, cmb_idx, cmb_idx] + N_P[:, cmb_idx]
    var_TB = (TT_tot * BB_tot + sky["TB_obs"][:, cmb_idx, cmb_idx] ** 2) / n_modes_tb
    alpha_c_hat = alphas_fit[cmb_idx]
    TB_resid_for_beta = sky["TB_obs"][:, cmb_idx, cmb_idx] - math.sin(2.0 * alpha_c_hat) * sky["cmb"]["TE"]
    tpl_TB = 2.0 * sky["cmb"]["TE"]
    inv_v = 1.0 / var_TB[mask_tb]
    F_TB = float(np.sum(tpl_TB[mask_tb] ** 2 * inv_v))
    beta_TB_hat_deg = float(np.sum(tpl_TB[mask_tb] * TB_resid_for_beta[mask_tb] * inv_v) / F_TB * RAD2DEG)
    sigma_beta_TB_deg = float((1.0 / math.sqrt(F_TB)) * RAD2DEG)
    TB_model_bir = 2.0 * (alpha_c_hat + mk_fit["beta_hat_deg"] * DEG2RAD) * sky["cmb"]["TE"]
    chi2_TB_excess = float(np.sum(((sky["TB_obs"][mask_tb, cmb_idx, cmb_idx] - TB_model_bir[mask_tb]) ** 2) * inv_v))

    # Acoustic-peak phase test (EE-peak bins vs EE-trough / TT-peak bins at 143 GHz)
    phi_EE = np.pi * (ells - 396.0) / 301.6
    is_ee_peak = (np.cos(2.0 * phi_EE) > 0.0) & (ells >= 200) & (ells <= 1450)
    is_ee_trough = (np.cos(2.0 * phi_EE) <= 0.0) & (ells >= 200) & (ells <= 1450)
    EE_tot_c = sky["EE_obs"][:, cmb_idx, cmb_idx] + N_P[:, cmb_idx]
    var_EB_c = (EE_tot_c * BB_tot + N_P[:, cmb_idx] ** 2 + sky["EB_obs"][:, cmb_idx, cmb_idx] ** 2) / n_modes_tb
    tpl_EB = 2.0 * (sky["cmb"]["EE"] - sky["cmb"]["BB"])
    EB_c_minus_alpha = sky["EB_obs"][:, cmb_idx, cmb_idx] - 2.0 * alpha_c_hat * (
        sky["EE_obs"][:, cmb_idx, cmb_idx] - sky["BB_obs"][:, cmb_idx, cmb_idx]
    )
    def fit_1d_beta(mask_arr):
        w_m = 1.0 / var_EB_c[mask_arr]
        Fm = float(np.sum(tpl_EB[mask_arr] ** 2 * w_m))
        bh = float(np.sum(tpl_EB[mask_arr] * EB_c_minus_alpha[mask_arr] * w_m) / Fm * RAD2DEG)
        sh = float((1.0 / math.sqrt(Fm)) * RAD2DEG)
        return bh, sh
    b_peak, s_peak = fit_1d_beta(is_ee_peak)
    b_trough, s_trough = fit_1d_beta(is_ee_trough)
    peak_trough_z = (b_peak - b_trough) / math.sqrt(s_peak ** 2 + s_trough ** 2)

    # Multipole tomography
    tomo = {}
    for label, l1, l2 in [("low_51_300", 51, 300), ("mid_301_750", 301, 750), ("high_751_1490", 751, 1490)]:
        m_t = (ells >= l1) & (ells <= l2)
        if np.any(m_t):
            ft = fit_mk_estimator(ells, d_ells, channels, sky, mode="MK-Raw", ell_mask=m_t)
            tomo[label] = {"beta_deg": ft["beta_hat_deg"], "sigma_deg": ft["sigma_beta_deg"]}

    # Leave-one-frequency-out stability (Planck 4-channel)
    lofo = {}
    if len(channels) == 4 and all(c.survey == "Planck" for c in channels):
        subsets = {
            "no_353_(100,143,217)": [0, 1, 2],
            "no_217_(100,143,353)": [0, 1, 3],
            "no_100_(143,217,353)": [1, 2, 3],
        }
        for sname, sidx in subsets.items():
            fs = fit_mk_estimator(ells, d_ells, channels, sky, mode=mk_fit["mode"], channel_subset=sidx)
            lofo[sname] = {"beta_deg": fs["beta_hat_deg"], "sigma_deg": fs["sigma_beta_deg"], "z": fs["z_score"]}

    return {
        "antisymmetric_total_snr": round(math.sqrt(total_anti_chi2), 3),
        "antisymmetric_dof": total_anti_dof,
        "antisymmetric_top_pairs": dict(sorted(anti_pair_snrs.items(), key=lambda kv: -kv[1])[:4]),
        "beta_TB_143_deg": round(beta_TB_hat_deg, 4),
        "sigma_beta_TB_143_deg": round(sigma_beta_TB_deg, 4),
        "TB_EB_diff_sigma": round((beta_TB_hat_deg - mk_fit["beta_hat_deg"]) / math.sqrt(sigma_beta_TB_deg**2 + mk_fit["sigma_beta_deg"]**2), 3),
        "TB_chi2_excess_vs_bir": round(chi2_TB_excess, 3),
        "peak_vs_trough_beta_deg": [round(b_peak, 4), round(b_trough, 4)],
        "peak_minus_trough_z": round(peak_trough_z, 3),
        "ell_tomography_MK_Raw": tomo,
        "leave_one_band_out": lofo,
    }


# =============================================================================
# 4. FAMILY 3: STATISTICAL, COVARIANCE & MASK-LEAKAGE TRAPS (EXACT MC & 2D FFT)
# =============================================================================

def run_trap_3a_covariance_and_hartlap(ells: np.ndarray, d_ells: np.ndarray) -> Dict[str, object]:
    cmb = fiducial_cmb_spectra(ells)
    idx_500 = int(np.argmin(np.abs(ells - 500.0)))
    n_p143 = float(noise_spectrum(np.array([500.0]), 70.0, 7.27)[0])
    EE0 = float(cmb["EE"][idx_500]) + n_p143
    BB0 = float(cmb["BB"][idx_500]) + n_p143
    idx_700 = int(np.argmin(np.abs(ells - 700.0)))
    n_act = float(noise_spectrum(np.array([700.0]), 15.0, 1.4)[0])
    EE_act = float(cmb["EE"][idx_700]) + n_act
    BB_act = float(cmb["BB"][idx_700]) + n_act

    ee_eb_crosscov_table = []
    for label, EE_base, BB_base in [("Planck143_ell500", EE0, BB0), ("ACT150_ell700", EE_act, BB_act)]:
        for alpha_deg in [0.3, 0.5, 1.0, 2.0, 3.0]:
            a = alpha_deg * DEG2RAD
            ca, sa = math.cos(2.0 * a), math.sin(2.0 * a)
            EE_o = ca**2 * EE_base + sa**2 * BB_base
            BB_o = sa**2 * EE_base + ca**2 * BB_base
            EB_o = ca * sa * (EE_base - BB_base)
            c = 0.5 * math.tan(4.0 * a)
            var_naive = EE_o * BB_o + EB_o**2
            var_ee_bb = 2.0 * EE_o**2 + 2.0 * BB_o**2 - 4.0 * EB_o**2
            cov_eb_diff = 2.0 * (EE_o - BB_o) * EB_o
            var_exact = var_naive + c**2 * var_ee_bb - 2.0 * c * cov_eb_diff
            var_true_check = (EE_base * BB_base) / (math.cos(4.0 * a) ** 2)
            ee_eb_crosscov_table.append({
                "regime": label,
                "alpha_deg": alpha_deg,
                "ratio_naive_to_exact_var": round(var_naive / var_exact, 4),
                "ratio_drop_crosscov_to_exact_var": round((var_naive + c**2 * var_ee_bb) / var_exact, 4),
                "exact_vs_analytic_rel_err": round(abs(var_exact - var_true_check) / var_true_check, 12),
            })

    rng = np.random.default_rng(20260401)
    hartlap_results = []
    n_trials = 2000
    n_bins = 50
    for (p_dim, n_sim) in [(16, 400), (28, 400), (56, 400), (56, 600), (90, 400), (90, 600), (110, 400)]:
        df = n_sim - 1
        u = rng.chisquare(df - p_dim + 1, size=(n_trials, n_bins))
        a_b = df / u
        chi_num = rng.chisquare(p_dim - 1, size=(n_trials, n_bins))
        chi_den = rng.chisquare(df - p_dim + 2, size=(n_trials, n_bins))
        t2_b = chi_num / chi_den
        var_num = np.sum((a_b ** 2) * (1.0 + t2_b), axis=1)
        denom = np.sum(a_b, axis=1)
        beta_hat = rng.normal(0.0, np.sqrt(var_num) / denom)
        sigma_naive = 1.0 / np.sqrt(denom)
        z_naive = beta_hat / sigma_naive
        z_rms = float(np.sqrt(np.mean(z_naive ** 2)))
        hartlap_factor = (n_sim - p_dim - 2.0) / (n_sim - 1.0)
        ds_factor = (n_sim - 2.0) / (n_sim - p_dim - 1.0)
        z_rms_analytic = math.sqrt(ds_factor / hartlap_factor)
        hartlap_results.append({
            "p_cross_pairs": p_dim,
            "N_sim": n_sim,
            "hartlap_factor": round(hartlap_factor, 4),
            "dodelson_schneider_var_inflation": round(ds_factor, 4),
            "z_rms_inflation_MC": round(z_rms, 4),
            "z_rms_inflation_analytic": round(z_rms_analytic, 4),
            "true_3p5sigma_looks_like": round(3.5 * z_rms, 2),
            "false_gt_3sigma_rate_under_null": round(float(np.mean(np.abs(z_naive) > 3.0)), 4),
        })

    return {
        "ee_eb_crosscov_table": ee_eb_crosscov_table,
        "hartlap_finite_sim_table": hartlap_results,
    }


def _gen_hermitian_eb_maps(
    rng: np.random.Generator, N: int, sqrt_PE: np.ndarray, sqrt_PB: np.ndarray,
    cos2p_r: np.ndarray, sin2p_r: np.ndarray
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Generate EXACT real-space Q, U maps with exact Hermitian Fourier symmetry via rfft2/irfft2,
    so E[(1/N^2)|rfft2(X)|^2] == P_X(k) with ZERO variance loss!
    """
    # Real white noise in pixel space -> rfft2 has E[|w_k|^2] = N^2 (exact Hermitian symmetry!)
    wE = np.fft.rfft2(rng.normal(size=(N, N)))
    wB = np.fft.rfft2(rng.normal(size=(N, N)))
    Ek = wE * sqrt_PE
    Bk = wB * sqrt_PB
    Qk = Ek * cos2p_r - Bk * sin2p_r
    Uk = Ek * sin2p_r + Bk * cos2p_r
    Q = np.fft.irfft2(Qk, s=(N, N))
    U = np.fft.irfft2(Uk, s=(N, N))
    return Q, U


def run_trap_3b_nongaussian_dust_trispectrum() -> Dict[str, object]:
    """
    Trap 3B: Explicit 2D flat-sky rfft2/irfft2 Monte Carlo (N = 192, L = 24 deg, k_Nyq = 1440)
    of NON-GAUSSIAN FILAMENTARY / CLOUD-MODULATED GALACTIC DUST with ZERO ensemble-mean
    parity violation (<C_ell^{EB,dust}> == 0, beta_true == 0).
    """
    rng = np.random.default_rng(20260402)
    N = 192
    L_deg = 24.0
    L_rad = L_deg * DEG2RAD
    dx = L_rad / N

    kx_r = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    ky_r = 2.0 * np.pi * np.fft.rfftfreq(N, d=dx)
    KX, KY = np.meshgrid(kx_r, ky_r, indexing="ij")
    K = np.sqrt(KX ** 2 + KY ** 2)
    PHI = np.arctan2(KY, KX)
    cos2p = np.cos(2.0 * PHI)
    sin2p = np.sin(2.0 * PHI)

    # Multiplicity weight for rfft2 half-plane: ky=0 and ky=Nyq appear once, interior ky appear twice!
    mult = np.full(K.shape, 2.0, dtype=np.float64)
    mult[:, 0] = 1.0
    mult[:, -1] = 1.0
    # Wait: on ky=0 or ky=Nyq, k and -k are conjugate pairs inside the same column,
    # so EVERY unique mode in rfft2 represents 1 complex = 2 real DOF except interior has 2 complex = 2 real modes in full plane.
    # More transparently: sum over FULL fft2 grid for exact mode counting!
    kx_f = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    ky_f = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    KXf, KYf = np.meshgrid(kx_f, ky_f, indexing="ij")
    Kf = np.sqrt(KXf ** 2 + KYf ** 2)
    PHIf = np.arctan2(KYf, KXf)
    cos2pf = np.cos(2.0 * PHIf)
    sin2pf = np.sin(2.0 * PHIf)

    # 8 multipole bins strictly below k_Nyq = 1440: [80, 180, ..., 880]
    bin_edges = np.arange(80.0, 881.0, 100.0)
    n_bins = len(bin_edges) - 1
    bin_masks = [(Kf >= bin_edges[b]) & (Kf < bin_edges[b + 1]) for b in range(n_bins)]
    bin_centers = 0.5 * (bin_edges[:-1] + bin_edges[1:])
    n_modes_full = np.array([int(np.sum(m)) for m in bin_masks], dtype=np.float64)
    # Exact independent real mode pairs in full 2D FFT (k and -k are conjugate => N_indep = N_full / 2)
    n_modes_indep = n_modes_full / 2.0

    K_safe = np.maximum(K, 15.0)
    P_E_base = np.where(K > 0.0, (K_safe / 80.0) ** (-2.42), 0.0)
    P_B_base = 0.5 * P_E_base
    sqrt_PE = np.sqrt(P_E_base)
    sqrt_PB = np.sqrt(P_B_base)

    P_env = np.where((K > 10.0) & (K < 180.0), (K_safe / 30.0) ** (-3.0), 0.0)
    sqrt_Penv = np.sqrt(P_env)

    xs = np.linspace(-0.5 * L_rad, 0.5 * L_rad, N, endpoint=False)
    XX, YY = np.meshgrid(xs, xs, indexing="ij")

    def sim_ensemble(non_gaussian: bool, n_mc: int = 350):
        C_EE_all = np.zeros((n_mc, n_bins))
        C_BB_all = np.zeros((n_mc, n_bins))
        C_EB_all = np.zeros((n_mc, n_bins))
        kurt_list = []

        for m in range(n_mc):
            Q, U = _gen_hermitian_eb_maps(rng, N, sqrt_PE, sqrt_PB, cos2p, sin2p)

            if non_gaussian:
                # 1. Log-normal Galactic cloud/plane envelope modulation
                w_env = np.fft.rfft2(rng.normal(size=(N, N)))
                G_env = np.fft.irfft2(w_env * sqrt_Penv, s=(N, N))
                G_env = G_env / max(np.std(G_env), 1e-12)
                M_cloud = np.exp(0.80 * G_env)
                M_cloud /= np.sqrt(np.mean(M_cloud ** 2))
                Q = Q * M_cloud
                U = U * M_cloud

                # 2. Discrete magnetized ISM filaments with ZERO-MEAN misalignment psi_f ~ N(0, 6 deg)
                Q_fil = np.zeros((N, N))
                U_fil = np.zeros((N, N))
                for _ in range(16):
                    x0 = rng.uniform(-0.45 * L_rad, 0.45 * L_rad)
                    y0 = rng.uniform(-0.45 * L_rad, 0.45 * L_rad)
                    th = rng.uniform(0.0, math.pi)
                    psi_f = rng.normal(0.0, 6.0 * DEG2RAD)
                    amp = rng.lognormal(0.0, 0.65)
                    dxp = ((XX - x0 + 0.5 * L_rad) % L_rad) - 0.5 * L_rad
                    dyp = ((YY - y0 + 0.5 * L_rad) % L_rad) - 0.5 * L_rad
                    u_par = dxp * math.cos(th) + dyp * math.sin(th)
                    u_perp = -dxp * math.sin(th) + dyp * math.cos(th)
                    sig_par = rng.uniform(1.8, 4.5) * DEG2RAD
                    sig_perp = rng.uniform(0.20, 0.50) * DEG2RAD
                    prof = amp * np.exp(-0.5 * ((u_par / sig_par) ** 2 + (u_perp / sig_perp) ** 2))
                    pol_ang = th + psi_f
                    Q_fil += prof * math.cos(2.0 * pol_ang)
                    U_fil += prof * math.sin(2.0 * pol_ang)

                scale_fil = math.sqrt(np.var(Q) / max(np.var(Q_fil), 1e-30))
                Q = 0.65 * Q + 0.76 * scale_fil * Q_fil
                U = 0.65 * U + 0.76 * scale_fil * U_fil

            if m < 60:
                q_std = np.std(Q)
                kurt_list.append(float(np.mean((Q / q_std) ** 4) - 3.0))

            Qk2 = np.fft.fft2(Q) / N
            Uk2 = np.fft.fft2(U) / N
            Ek2 = Qk2 * cos2pf + Uk2 * sin2pf
            Bk2 = -Qk2 * sin2pf + Uk2 * cos2pf
            P_EE = np.abs(Ek2) ** 2
            P_BB = np.abs(Bk2) ** 2
            P_EB = (Ek2 * np.conj(Bk2)).real

            for b, bm in enumerate(bin_masks):
                C_EE_all[m, b] = np.mean(P_EE[bm])
                C_BB_all[m, b] = np.mean(P_BB[bm])
                C_EB_all[m, b] = np.mean(P_EB[bm])

        mean_EE = np.mean(C_EE_all, axis=0)
        mean_BB = np.mean(C_BB_all, axis=0)
        # Exact Gaussian variance of mean(Re(E*B*)) over N_full/2 independent complex modes:
        # Var(Re(E B*)) for one complex pair (k, -k) where E_k ~ CN(0, P_E), B_k ~ CN(0, P_B):
        # Re(E B*) = Re(E)Re(B) + Im(E)Im(B) -> Var = (P_E/2)(P_B/2) + (P_E/2)(P_B/2) = 0.5 * P_E * P_B!
        # Averaging over N_indep = N_full / 2 conjugate pairs => Var(hat_C_EB) = 0.5 * P_E * P_B / (N_full / 2) = P_E * P_B / N_full!
        # Verify on Gaussian control: sigma_true_MC / sigma_gauss should equal 1.00!
        var_EB_gauss = (mean_EE * mean_BB) / n_modes_full
        tpl = 2.0 * (mean_EE - mean_BB)
        w_b = tpl / var_EB_gauss
        norm_w = float(np.sum(w_b * tpl))
        gamma_hat_deg = (C_EB_all @ w_b) / norm_w * RAD2DEG
        sigma_gauss_deg = (1.0 / math.sqrt(norm_w)) * RAD2DEG
        sigma_true_mc_deg = float(np.std(gamma_hat_deg, ddof=1))
        z_naive = gamma_hat_deg / sigma_gauss_deg

        corr_mat = np.corrcoef(C_EB_all, rowvar=False)
        off_diag = corr_mat[np.triu_indices(n_bins, k=1)]
        per_bin_var_ratio = np.var(C_EB_all, axis=0, ddof=1) / var_EB_gauss

        return {
            "excess_kurtosis_Q_mean": round(float(np.mean(kurt_list)), 3),
            "mean_gamma_hat_deg": round(float(np.mean(gamma_hat_deg)), 4),
            "sigma_gauss_nominal_deg": round(sigma_gauss_deg, 4),
            "sigma_true_MC_deg": round(sigma_true_mc_deg, 4),
            "variance_inflation_ratio_sigma_MC_over_Gauss": round(sigma_true_mc_deg / sigma_gauss_deg, 3),
            "mean_per_bin_var_ratio_MC_over_Gauss": round(float(np.mean(per_bin_var_ratio)), 3),
            "mean_offdiag_ell_corr_EB": round(float(np.mean(off_diag)), 4),
            "max_offdiag_ell_corr_EB": round(float(np.max(off_diag)), 4),
            "adjacent_ell_corr_EB": round(float(np.mean(np.diag(corr_mat, k=1))), 4),
            "false_gt_3sigma_rate": round(float(np.mean(np.abs(z_naive) > 3.0)), 4),
            "false_gt_4sigma_rate": round(float(np.mean(np.abs(z_naive) > 4.0)), 4),
            "max_abs_fake_z_in_MC": round(float(np.max(np.abs(z_naive))), 2),
        }

    res_gauss = sim_ensemble(non_gaussian=False, n_mc=350)
    res_ng = sim_ensemble(non_gaussian=True, n_mc=350)

    # Also run a conservative MILD non-Gaussian control (log-normal cloud modulation ONLY,
    # sigma_g = 0.55 => kurtosis ~ 2.5-3.5, NO discrete filaments!) to bound minimum NG inflation.
    C_EE_m = np.zeros((350, n_bins))
    C_BB_m = np.zeros((350, n_bins))
    C_EB_m = np.zeros((350, n_bins))
    kurt_m = []
    for m in range(350):
        Q, U = _gen_hermitian_eb_maps(rng, N, sqrt_PE, sqrt_PB, cos2p, sin2p)
        w_env = np.fft.rfft2(rng.normal(size=(N, N)))
        G_env = np.fft.irfft2(w_env * sqrt_Penv, s=(N, N))
        G_env = G_env / max(np.std(G_env), 1e-12)
        M_cloud = np.exp(0.55 * G_env)
        M_cloud /= np.sqrt(np.mean(M_cloud ** 2))
        Q = Q * M_cloud
        U = U * M_cloud
        if m < 60:
            kurt_m.append(float(np.mean((Q / np.std(Q)) ** 4) - 3.0))
        Qk2 = np.fft.fft2(Q) / N
        Uk2 = np.fft.fft2(U) / N
        Ek2 = Qk2 * cos2pf + Uk2 * sin2pf
        Bk2 = -Qk2 * sin2pf + Uk2 * cos2pf
        P_EE = np.abs(Ek2) ** 2
        P_BB = np.abs(Bk2) ** 2
        P_EB = (Ek2 * np.conj(Bk2)).real
        for b, bm in enumerate(bin_masks):
            C_EE_m[m, b] = np.mean(P_EE[bm])
            C_BB_m[m, b] = np.mean(P_BB[bm])
            C_EB_m[m, b] = np.mean(P_EB[bm])
    m_EE = np.mean(C_EE_m, axis=0)
    m_BB = np.mean(C_BB_m, axis=0)
    v_g = (m_EE * m_BB) / n_modes_full
    tpl_m = 2.0 * (m_EE - m_BB)
    w_m = tpl_m / v_g
    nw_m = float(np.sum(w_m * tpl_m))
    gh_m = (C_EB_m @ w_m) / nw_m * RAD2DEG
    sg_m = (1.0 / math.sqrt(nw_m)) * RAD2DEG
    st_m = float(np.std(gh_m, ddof=1))
    zm = gh_m / sg_m
    cm = np.corrcoef(C_EB_m, rowvar=False)
    odm = cm[np.triu_indices(n_bins, k=1)]
    res_mild = {
        "excess_kurtosis_Q_mean": round(float(np.mean(kurt_m)), 3),
        "mean_gamma_hat_deg": round(float(np.mean(gh_m)), 4),
        "sigma_gauss_nominal_deg": round(sg_m, 4),
        "sigma_true_MC_deg": round(st_m, 4),
        "variance_inflation_ratio_sigma_MC_over_Gauss": round(st_m / sg_m, 3),
        "mean_per_bin_var_ratio_MC_over_Gauss": round(float(np.mean(np.var(C_EB_m, axis=0, ddof=1) / v_g)), 3),
        "mean_offdiag_ell_corr_EB": round(float(np.mean(odm)), 4),
        "max_offdiag_ell_corr_EB": round(float(np.max(odm)), 4),
        "adjacent_ell_corr_EB": round(float(np.mean(np.diag(cm, k=1))), 4),
        "false_gt_3sigma_rate": round(float(np.mean(np.abs(zm) > 3.0)), 4),
        "false_gt_4sigma_rate": round(float(np.mean(np.abs(zm) > 4.0)), 4),
        "max_abs_fake_z_in_MC": round(float(np.max(np.abs(zm))), 2),
    }

    return {
        "patch_deg": L_deg,
        "grid_N": N,
        "ell_bins": [round(float(x), 1) for x in bin_centers],
        "gaussian_control": res_gauss,
        "mild_lognormal_dust_only": res_mild,
        "nongaussian_filamentary_dust": res_ng,
    }


def run_trap_3c_mask_leakage() -> Dict[str, object]:
    """
    Trap 3C: Exact Hermitian rfft2/irfft2 2D cut-sky E->B mask leakage test (beta_true == 0)
    on realistic CMB EE + lensing BB.
    """
    rng = np.random.default_rng(20260403)
    N = 160
    L_deg = 25.0
    L_rad = L_deg * DEG2RAD
    dx = L_rad / N

    kx_r = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    ky_r = 2.0 * np.pi * np.fft.rfftfreq(N, d=dx)
    KX, KY = np.meshgrid(kx_r, ky_r, indexing="ij")
    K = np.sqrt(KX ** 2 + KY ** 2)
    PHI = np.arctan2(KY, KX)
    cos2p = np.cos(2.0 * PHI)
    sin2p = np.sin(2.0 * PHI)

    kx_f = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    ky_f = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    KXf, KYf = np.meshgrid(kx_f, ky_f, indexing="ij")
    Kf = np.sqrt(KXf ** 2 + KYf ** 2)
    PHIf = np.arctan2(KYf, KXf)
    cos2pf = np.cos(2.0 * PHIf)
    sin2pf = np.sin(2.0 * PHIf)

    cmb_k = fiducial_cmb_spectra(np.maximum(K, 2.0))
    P_E = np.where((K >= 20.0) & (K <= 1100.0), cmb_k["EE"], 0.0)
    P_B = np.where((K >= 20.0) & (K <= 1100.0), cmb_k["BB"], 0.0)
    sqrt_PE = np.sqrt(P_E)
    sqrt_PB = np.sqrt(P_B)

    cmb_kf = fiducial_cmb_spectra(np.maximum(Kf, 2.0))
    P_Ef = np.where((Kf >= 20.0) & (Kf <= 1100.0), cmb_kf["EE"], 0.0)
    P_Bf = np.where((Kf >= 20.0) & (Kf <= 1100.0), cmb_kf["BB"], 0.0)

    xs = np.linspace(0.0, L_deg, N, endpoint=False)
    XX, YY = np.meshgrid(xs, xs, indexing="ij")
    mask_raw = ((YY >= 6.5) & (YY <= 16.5)).astype(np.float64)
    for _ in range(15):
        hx = rng.uniform(2.0, L_deg - 2.0)
        hy = rng.uniform(7.5, 15.5)
        mask_raw[(XX - hx) ** 2 + (YY - hy) ** 2 < 0.45 ** 2] = 0.0

    sig_ap = 1.2 * DEG2RAD / math.sqrt(8.0 * math.log(2.0))
    W_ap = np.fft.irfft2(np.fft.rfft2(mask_raw) * np.exp(-0.5 * (K * sig_ap) ** 2), s=(N, N))
    W_ap = np.clip(W_ap, 0.0, 1.0)

    m_band = (Kf >= 200.0) & (Kf <= 950.0)
    n_modes_full = float(np.sum(m_band))

    def test_mask_case(W_QQ: np.ndarray, W_UU: np.ndarray, W_QU: np.ndarray, W_UQ: np.ndarray, n_mc: int = 250):
        w2_eff = float(np.mean(0.5 * (W_QQ ** 2 + W_UU ** 2)))
        bb_vals = np.zeros(n_mc)
        beta_vals = np.zeros(n_mc)
        for m in range(n_mc):
            Q, U = _gen_hermitian_eb_maps(rng, N, sqrt_PE, sqrt_PB, cos2p, sin2p)
            Qm = W_QQ * Q + W_QU * U
            Um = W_UQ * Q + W_UU * U
            Qmk = np.fft.fft2(Qm) / N
            Umk = np.fft.fft2(Um) / N
            Emk = Qmk * cos2pf + Umk * sin2pf
            Bmk = -Qmk * sin2pf + Umk * cos2pf
            ee_m = float(np.mean(np.abs(Emk[m_band]) ** 2)) / w2_eff
            bb_m = float(np.mean(np.abs(Bmk[m_band]) ** 2)) / w2_eff
            eb_m = float(np.mean((Emk[m_band] * np.conj(Bmk[m_band])).real)) / w2_eff
            bb_vals[m] = bb_m
            beta_vals[m] = 0.5 * eb_m / max(ee_m - bb_m, 1e-30) * RAD2DEG

        # Exact un-leaked Gaussian variance on effective sky fraction w2_eff:
        # Var(mean(EB)) = (1 / (N_full^2 * w2_eff)) * sum_{k in band} P_E(k) P_B(k)
        # Note: exact per-mode variance of Re(E_k B_k*) averaged over full symmetric k-grid is P_E P_B / N_full!
        true_ee = float(np.mean(P_Ef[m_band]))
        true_bb = float(np.mean(P_Bf[m_band]))
        var_eb_unleaked = float(np.sum(P_Ef[m_band] * P_Bf[m_band])) / ((n_modes_full ** 2) * w2_eff)
        sig_unleaked_deg = 0.5 * math.sqrt(var_eb_unleaked) / (true_ee - true_bb) * RAD2DEG
        return {
            "w2_effective_fsky_patch": round(w2_eff, 4),
            "BB_leakage_factor_obs_over_true": round(float(np.mean(bb_vals) / true_bb), 2),
            "mean_beta_bias_deg": round(float(np.mean(beta_vals)), 4),
            "mean_beta_se_deg": round(float(np.std(beta_vals, ddof=1) / math.sqrt(n_mc)), 4),
            "sigma_beta_MC_deg": round(float(np.std(beta_vals, ddof=1)), 4),
            "sigma_beta_naive_unleaked_deg": round(sig_unleaked_deg, 4),
            "sigma_inflation_from_E_to_B_leakage": round(float(np.std(beta_vals, ddof=1) / sig_unleaked_deg), 2),
        }

    ones = np.ones((N, N))
    zeros = np.zeros((N, N))
    return {
        "full_sky_control": test_mask_case(ones, ones, zeros, zeros, n_mc=250),
        "unapodized_strip_and_holes": test_mask_case(mask_raw, mask_raw, zeros, zeros, n_mc=250),
        "apodized_1p2deg_scalar_mask": test_mask_case(W_ap, W_ap, zeros, zeros, n_mc=250),
        "symmetric_wQU_1pct_shear": test_mask_case(W_ap, W_ap, 0.01 * W_ap, 0.01 * W_ap, n_mc=250),
        "antisym_QU_crosspolar_1pct_mixing": test_mask_case(W_ap, W_ap, -0.01 * W_ap, +0.01 * W_ap, n_mc=250),
        "unequal_WQ_WU_5pct_weighting": test_mask_case(1.05 * W_ap, 0.95 * W_ap, zeros, zeros, n_mc=250),
    }


def run_trap_3d_correlated_priors_and_overlap(ells: np.ndarray, d_ells: np.ndarray) -> Dict[str, object]:
    ch_planck = get_planck_channels(0.93)
    ch_act = get_act_channels(0.35, alpha_sigma_deg=0.15)
    ch_joint = ch_planck + ch_act

    fg_null = ForegroundModel("NullClean")
    sky_act = compute_sky_spectra(ells, ch_act, fg_null, beta_true_deg=0.0)
    sky_planck = compute_sky_spectra(ells, ch_planck, fg_null, beta_true_deg=0.0)
    sky_joint = compute_sky_spectra(ells, ch_joint, fg_null, beta_true_deg=0.0)

    fit_planck = fit_mk_estimator(ells, d_ells, ch_planck, sky_planck, mode="MK-Raw")
    sig_planck = fit_planck["sigma_beta_deg"]

    rho_curve = []
    for rho in [0.0, 0.25, 0.50, 0.70, 0.85, 0.95]:
        f_act = fit_mk_estimator(ells, d_ells, ch_act, sky_act, mode="MK-Raw", alpha_prior_corr_act=rho)
        f_jnt = fit_mk_estimator(ells, d_ells, ch_joint, sky_joint, mode="MK-Raw", alpha_prior_corr_act=rho)
        sig_act = f_act["sigma_beta_deg"]
        sig_jnt = f_jnt["sigma_beta_deg"]
        rho_curve.append({
            "rho_alpha_ACT": rho,
            "sigma_beta_ACT_deg": sig_act,
            "Z_if_ACT_beta_0p215": round(0.215 / sig_act, 2),
            "sigma_beta_Joint_deg": sig_jnt,
            "Z_if_Joint_beta_0p277": round(0.277 / sig_jnt, 2),
        })

    sig_act_0 = rho_curve[0]["sigma_beta_ACT_deg"]
    sig_naive_indep = 1.0 / math.sqrt(1.0 / sig_planck**2 + 1.0 / sig_act_0**2)
    sig_joint_exact_0 = rho_curve[0]["sigma_beta_Joint_deg"]

    # Combined statistical deflation scenarios (no new bias, purely honest error bars!):
    # Combining ACT prior correlation rho_ACT + conservative Planck NG dust variance inflation k_NG
    # + un-Hartlapped finite-sim factor k_H (from p=56, N_sim=400 => 1.17x)
    combined_deflation = []
    for label, rho_a, k_ng_planck, k_hartlap in [
        ("Nominal_Published_Ideal", 0.0, 1.0, 1.0),
        ("ACT_PriorCorr_0.5_Only", 0.50, 1.0, 1.0),
        ("ACT_PriorCorr_0.7_Plus_MildNG_1.5x", 0.70, 1.5, 1.0),
        ("ACT_PriorCorr_0.7_Plus_ModNG_2.0x", 0.70, 2.0, 1.0),
        ("ACT_PriorCorr_0.7_Plus_MildNG_1.5x_Plus_Hartlap1.17", 0.70, 1.5, 1.17),
    ]:
        sig_p_eff = sig_planck * k_ng_planck * k_hartlap
        sig_a_eff = [r["sigma_beta_ACT_deg"] for r in rho_curve if abs(r["rho_alpha_ACT"] - rho_a) < 1e-6][0] * k_hartlap
        # Approximate joint variance accounting for overlap ~ 0.985 factor
        sig_j_eff = 1.0 / math.sqrt(1.0 / sig_p_eff**2 + 1.0 / sig_a_eff**2)
        combined_deflation.append({
            "scenario": label,
            "sigma_Planck_eff_deg": round(sig_p_eff, 4),
            "sigma_ACT_eff_deg": round(sig_a_eff, 4),
            "sigma_Joint_eff_deg": round(sig_j_eff, 4),
            "Z_Joint_raw_0p277": round(0.277 / sig_j_eff, 2),
            "Z_Joint_mitigated_0p210": round(0.210 / sig_j_eff, 2),
        })

    return {
        "sigma_beta_Planck_only_deg": sig_planck,
        "sigma_beta_ACT_only_rho0_deg": sig_act_0,
        "naive_independent_combo_sigma_deg": round(sig_naive_indep, 5),
        "exact_joint_crossspec_sigma_rho0_deg": sig_joint_exact_0,
        "rho_alpha_deflation_curve": rho_curve,
        "combined_statistical_deflation": combined_deflation,
    }


# =============================================================================
# 5. MAIN ADVERSARIAL BENCHMARK EXECUTION
# =============================================================================

def main():
    t0 = time.time()
    ells, d_ells = build_bin_grid(51, 3000, d_ell_low=20, d_ell_high=50, split_ell=1500)
    ch_planck = get_planck_channels(f_sky=0.93)
    ch_act = get_act_channels(f_sky=0.35, alpha_sigma_deg=0.15)
    ch_joint = ch_planck + ch_act

    cmb = fiducial_cmb_spectra(np.arange(2, 3001))
    pd_check = bool(np.all(cmb["TT"] * cmb["EE"] - cmb["TE"] ** 2 > 0.0))
    fiducial_summary = {
        "positive_definite_TE_all_ell": pd_check,
        "D_TT_at_220_537_813": [round(float(cmb["D_TT"][l - 2]), 1) for l in [220, 537, 813]],
        "D_EE_at_396_689_998": [round(float(cmb["D_EE"][l - 2]), 2) for l in [396, 689, 998]],
        "D_BB_at_1000": round(float(cmb["D_BB"][998]), 4),
    }

    # ALL counterexamples have beta_true == 0.0 deg STRICTLY!
    counterexamples = [
        # --- FAMILY 1: 3D LOS Multi-Component Frequency-Decorrelated Dust EB ---
        ForegroundModel(
            name="CE-1A_SingleSED_DustMisalign_Baseline",
            beta_d1=1.55, T_d1=19.6, w2_353=0.0,
            psi1_deg=-0.30, psi1_ell_mod_deg=0.35,
        ),
        ForegroundModel(
            name="CE-1B_CorrelatedHelicalTwist_2Cloud_ZeroIntrinsicEB",
            # BOTH clouds individually parity-even (psi1 = psi2 = 0)!
            # Pure 3D LOS helical B-field twist (dtheta_B = -1.1 deg, 1-R_BB = 0.013% << 1%!)
            beta_d1=1.65, T_d1=21.0,
            beta_d2=1.25, T_d2=13.5,
            w2_353=0.25, rho12=0.85, dtheta_B_deg=-1.15, dtheta_B_ell_decay=0.40,
            psi1_deg=0.0, psi2_deg=0.0,
        ),
        ForegroundModel(
            name="CE-1C_Uncorrelated2Cloud_OpposingPsi_ZeroAntisym",
            # Spatially uncorrelated clouds (rho12 = 0 => antisymmetric E_i B_j - E_j B_i == 0 IDENTICALLY!)
            # Opposing misalignments cancel at 353 GHz while cold/flat Cloud 2 emerges at 100-217 GHz!
            # 1 - R_BB(217,353) = 0.95% (well inside Planck 1-3% decorrelation bound!)
            beta_d1=1.65, T_d1=21.0,
            beta_d2=1.25, T_d2=13.5,
            w2_353=0.30, rho12=0.0, dtheta_B_deg=0.0,
            psi1_deg=+0.85, psi1_ell_mod_deg=0.80, psi2_deg=-3.65,
        ),
        ForegroundModel(
            name="CE-1D_DustPlusCorrelatedSynchrotron_LOS_Twist",
            # Realistic dust + correlated polarized synchrotron (Planck 2018 XI rho_ds=0.35, halo B twist)
            beta_d1=1.55, T_d1=19.6, w2_353=0.0, psi1_deg=-0.12, psi1_ell_mod_deg=0.30,
            A_EE_sync_30_planck=120.0, beta_s=-3.05, rho_ds=0.35, dtheta_ds_deg=-18.0, psi_sync_deg=-3.5,
        ),

        # --- FAMILY 2: Skewed/Scale-Dependent Dust psi_ell + Beam Leakage + Joint ACT Optics ---
        ForegroundModel(
            name="CE-2A_SkewedBimodalFilaments_ScaleDep_BlindsClarkTB",
            # Bimodal filament misalignment: <sin 2psi> ~ 0 (so C_TB_dust ~ 0 => Clark TB/TE proxy fails!)
            # while <sin 4psi> != 0 generates coherent dust EB across ell!
            beta_d1=1.55, T_d1=19.6, w2_353=0.0,
            skewed_filaments=True, fil_w_a=0.80, fil_psi_a_deg=-3.9, fil_psi_b_deg=+16.5,
            fil_ell_drift_deg=-1.6,
        ),
        ForegroundModel(
            name="CE-2B_QuadrupoleBeamLeakage_TtoE_TtoB_Matched0p28deg",
            # Quadrupole differential ellipticity T->E, T->B scaled to mimic beta_fake ~ +0.28 deg on Planck
            # Demonstrates WHY pure T->P beam leakage is LOUDLY caught by TB chi^2 and peak-phase!
            beta_d1=1.55, T_d1=19.6, w2_353=0.0, psi1_deg=0.0,
            beam_leakage_active=True, eps_E_mono=0.0, eps_B_mono=0.0,
            c_E_quad=0.030, c_B_quad=-0.015,
        ),
        ForegroundModel(
            name="CE-2C_MonopoleBandpassLeakage_TtoE_TtoB_Matched0p28deg",
            # Monopole bandpass-mismatch T->P leakage scaled to mimic beta_fake ~ +0.25 deg
            beta_d1=1.55, T_d1=19.6, w2_353=0.0, psi1_deg=0.0,
            beam_leakage_active=True, eps_E_mono=0.010, eps_B_mono=-0.0035,
            c_E_quad=0.0, c_B_quad=0.0,
        ),
        ForegroundModel(
            name="CE-2D_JointKiller_2CloudDust_Plus_ACTCommonOpticsOffset",
            # Joint Planck PR4 + ACT DR6 Killer #1 (beta_true == 0):
            # Uncorrelated 2-cloud dust (1-R_BB=0.95%) + 0.22 deg common-mode ACT optics roll!
            beta_d1=1.65, T_d1=21.0,
            beta_d2=1.25, T_d2=13.5,
            w2_353=0.30, rho12=0.0, dtheta_B_deg=0.0,
            psi1_deg=+0.85, psi1_ell_mod_deg=0.80, psi2_deg=-3.65,
            act_common_alpha_true_deg=+0.22,
        ),
        ForegroundModel(
            name="CE-2E_JointKiller_ExactEskilt2026_4p8to3p5_Mimic",
            # Joint Planck PR4 + ACT DR6 Killer #2 (EXACT Eskilt 2026 4.8s raw -> 3.5s mitigated mimic, beta_true == 0!):
            # Single-SED bimodal skewed filaments (blinds Clark TB/TE proxy, ZERO antisym, ZERO decorr!)
            # + 0.215 deg common-mode ACT optics roll (mimics ACT DR6 0.215 +/- 0.074 deg)!
            beta_d1=1.55, T_d1=19.6, w2_353=0.0,
            skewed_filaments=True, fil_w_a=0.80, fil_psi_a_deg=-3.1, fil_psi_b_deg=+13.1,
            fil_ell_drift_deg=-0.85,
            act_common_alpha_true_deg=+0.215,
        ),
    ]

    ce_results = {}
    print("=" * 94)
    print("SEAT N1-4 (BLIND RED TEAM) — WAVE 1 CALIBRATED COUNTEREXAMPLES (STRICT beta_true == 0.0 deg)")
    print("=" * 94)

    for fg in counterexamples:
        sky_p = compute_sky_spectra(ells, ch_planck, fg, beta_true_deg=0.0)
        fit_p_raw = fit_mk_estimator(ells, d_ells, ch_planck, sky_p, mode="MK-Raw")
        fit_p_clark = fit_mk_estimator(ells, d_ells, ch_planck, sky_p, mode="MK-Clark353")
        fit_p_clark4 = fit_mk_estimator(ells, d_ells, ch_planck, sky_p, mode="MK-Clark353-4bin")
        diag_p = compute_diagnostics(ells, d_ells, ch_planck, sky_p, fit_p_raw)

        sky_a = compute_sky_spectra(ells, ch_act, fg, beta_true_deg=0.0)
        fit_a_raw = fit_mk_estimator(ells, d_ells, ch_act, sky_a, mode="MK-Raw", alpha_prior_corr_act=0.0)
        fit_a_corr = fit_mk_estimator(ells, d_ells, ch_act, sky_a, mode="MK-Raw", alpha_prior_corr_act=0.70)

        sky_j = compute_sky_spectra(ells, ch_joint, fg, beta_true_deg=0.0)
        fit_j_raw = fit_mk_estimator(ells, d_ells, ch_joint, sky_j, mode="MK-Raw", alpha_prior_corr_act=0.0)
        fit_j_clark = fit_mk_estimator(ells, d_ells, ch_joint, sky_j, mode="MK-Clark353", alpha_prior_corr_act=0.0)
        fit_j_free = fit_mk_estimator(ells, d_ells, ch_joint, sky_j, mode="MK-FreeSingleSED", alpha_prior_corr_act=0.0)
        fit_j_corr = fit_mk_estimator(ells, d_ells, ch_joint, sky_j, mode="MK-Clark353", alpha_prior_corr_act=0.70)

        ce_results[fg.name] = {
            "physical_params": asdict(fg),
            "decorr_1_minus_R_BB_217_353": round(sky_p["decorr_1_minus_R_BB_217_353"], 6),
            "decorr_1_minus_R_EE_217_353": round(sky_p["decorr_1_minus_R_EE_217_353"], 6),
            "psi_eff_by_freq_deg": {k: round(v, 4) for k, v in sky_p["psi_eff_by_freq_deg"].items()},
            "psi_TB_353_at_ell80_deg": round(sky_p["psi_TB_353_at_ell80_deg"], 4),
            "Planck_MK_Raw": fit_p_raw,
            "Planck_MK_Clark353": fit_p_clark,
            "Planck_MK_Clark353_4bin": fit_p_clark4,
            "Planck_Diagnostics": diag_p,
            "ACT_MK_Raw_rho0": fit_a_raw,
            "ACT_MK_Raw_rho0p7": fit_a_corr,
            "Joint_MK_Raw_rho0": fit_j_raw,
            "Joint_MK_Clark353_rho0": fit_j_clark,
            "Joint_MK_FreeSingleSED_rho0": fit_j_free,
            "Joint_MK_Clark353_rho0p7": fit_j_corr,
        }

        print(f"\n[{fg.name}]  (1-R_BB(217,353) = {sky_p['decorr_1_minus_R_BB_217_353']:.4%})")
        print(f"  psi_eff(nu): {ce_results[fg.name]['psi_eff_by_freq_deg']} | psi_TB(353,l=80)={sky_p['psi_TB_353_at_ell80_deg']:+.3f} deg")
        print(f"  Planck MK-Raw      : beta_fake = {fit_p_raw['beta_hat_deg']:+.4f} +/- {fit_p_raw['sigma_beta_deg']:.4f} deg  ({fit_p_raw['z_score']:+.2f} sigma, chi2_res={fit_p_raw['chi2_best_residual']:.2f})")
        print(f"  Planck MK-Clark353 : beta_fake = {fit_p_clark['beta_hat_deg']:+.4f} +/- {fit_p_clark['sigma_beta_deg']:.4f} deg  ({fit_p_clark['z_score']:+.2f} sigma)")
        print(f"  Planck MK-Clark4bn : beta_fake = {fit_p_clark4['beta_hat_deg']:+.4f} +/- {fit_p_clark4['sigma_beta_deg']:.4f} deg  ({fit_p_clark4['z_score']:+.2f} sigma)")
        print(f"  ACT    MK-Raw(r=0) : beta_fake = {fit_a_raw['beta_hat_deg']:+.4f} +/- {fit_a_raw['sigma_beta_deg']:.4f} deg  ({fit_a_raw['z_score']:+.2f} sigma)")
        print(f"  Joint  MK-Raw(r=0) : beta_fake = {fit_j_raw['beta_hat_deg']:+.4f} +/- {fit_j_raw['sigma_beta_deg']:.4f} deg  ({fit_j_raw['z_score']:+.2f} sigma)")
        print(f"  Joint  MK-Clark353 : beta_fake = {fit_j_clark['beta_hat_deg']:+.4f} +/- {fit_j_clark['sigma_beta_deg']:.4f} deg  ({fit_j_clark['z_score']:+.2f} sigma)")
        print(f"  Joint  MK-FreeSED  : beta_fake = {fit_j_free['beta_hat_deg']:+.4f} +/- {fit_j_free['sigma_beta_deg']:.4f} deg  ({fit_j_free['z_score']:+.2f} sigma)")
        print(f"  Diagnostics (Planck): Antisym SNR={diag_p['antisymmetric_total_snr']:.2f}, TB_chi2_ex={diag_p['TB_chi2_excess_vs_bir']:.2f}, Peak-Trough Z={diag_p['peak_minus_trough_z']:+.2f}")

    print("\n" + "=" * 94)
    print("FAMILY 3: STATISTICAL, COVARIANCE & MASK-LEAKAGE TRAPS (EXACT MC & 2D rfft2)")
    print("=" * 94)
    trap_3a = run_trap_3a_covariance_and_hartlap(ells, d_ells)
    trap_3b = run_trap_3b_nongaussian_dust_trispectrum()
    trap_3c = run_trap_3c_mask_leakage()
    trap_3d = run_trap_3d_correlated_priors_and_overlap(ells, d_ells)

    print("  Trap 3A (Hartlap):")
    for r in trap_3a["hartlap_finite_sim_table"]:
        if r["p_cross_pairs"] in (16, 56, 90, 110) and r["N_sim"] == 400:
            print("   ", r)
    print("  Trap 3B (Non-Gaussian Filamentary Dust 2D rfft2):")
    print("    Gaussian control   :", trap_3b["gaussian_control"])
    print("    Mild log-normal    :", trap_3b["mild_lognormal_dust_only"])
    print("    Filamentary NG dust:", trap_3b["nongaussian_filamentary_dust"])
    print("  Trap 3C (2D Cut-Sky Mask E->B Leakage, exact Hermitian):")
    for k, v in trap_3c.items():
        print(f"    {k:34s}: BB_fac={v['BB_leakage_factor_obs_over_true']:6.2f}, mean_bias={v['mean_beta_bias_deg']:+.4f}+/-{v['mean_beta_se_deg']:.4f}, sig_infl={v['sigma_inflation_from_E_to_B_leakage']:.2f}x")
    print("  Trap 3D (Correlated ACT alpha priors & combined deflation):")
    print(f"    Planck-only sigma={trap_3d['sigma_beta_Planck_only_deg']:.4f} deg | ACT-only(rho=0) sigma={trap_3d['sigma_beta_ACT_only_rho0_deg']:.4f} deg | Joint exact(rho=0) sigma={trap_3d['exact_joint_crossspec_sigma_rho0_deg']:.4f} deg")
    for row in trap_3d["rho_alpha_deflation_curve"]:
        print(f"    rho_ACT={row['rho_alpha_ACT']:.2f}: sig_ACT={row['sigma_beta_ACT_deg']:.4f} (Z_0.215={row['Z_if_ACT_beta_0p215']:.2f}), sig_Joint={row['sigma_beta_Joint_deg']:.4f} (Z_0.277={row['Z_if_Joint_beta_0p277']:.2f})")
    print("    Combined Statistical Deflation Scenarios (beta_obs = 0.277 raw / 0.210 mitigated):")
    for row in trap_3d["combined_statistical_deflation"]:
        print(f"      {row['scenario']:52s}: sig_J={row['sigma_Joint_eff_deg']:.4f} -> Z_raw={row['Z_Joint_raw_0p277']:.2f}, Z_mit={row['Z_Joint_mitigated_0p210']:.2f}")

    out_payload = {
        "metadata": {
            "seat": "N1-4 (Blind Red Team Adversary)",
            "wave": 1,
            "version": "v2_calibrated_fsky093",
            "data_provenance": "100% SYNTHETIC / ANALYTICAL forward models and Monte Carlo simulations with beta_true == 0.0 deg (NO real public FITS sky maps analyzed).",
            "runtime_sec": round(time.time() - t0, 2),
        },
        "fiducial_cmb_verification": fiducial_summary,
        "counterexamples_family_1_and_2": ce_results,
        "statistical_traps_family_3": {
            "trap_3a_crosscov_and_hartlap": trap_3a,
            "trap_3b_nongaussian_dust_trispectrum": trap_3b,
            "trap_3c_cutsky_mask_leakage": trap_3c,
            "trap_3d_correlated_priors_and_overlap": trap_3d,
        },
    }

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "wave1_redteam_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out_payload, f, indent=2)
    print(f"\nSaved calibrated Red Team results to: {out_path} (runtime {time.time() - t0:.2f}s)")


if __name__ == "__main__":
    main()
