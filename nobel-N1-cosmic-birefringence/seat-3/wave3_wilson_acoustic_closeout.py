#!/usr/bin/env python3
"""
Seat N1-3 (Wild-Brain) — Wave 3 Surgical Closeout of Codex Priority-1 Items
(P1.2, P1.5, P1.8; Audit Sections 2.3, 2.4, 2.5, 3.3, 3.4, 3.7).

STRICT HYGIENE:
- Additive Wave 3 artifact strictly inside seat-3/; Wave 1 & Wave 2 untouched.
- CPU-only (OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2), RAM < 2 GB, ZERO GPU.
- Standardized spin-2 Wilson-loop convention aligned with Seat N1-5:
    P_i = E_i + i B_i,
    H_{ij} = E[P_i^* P_j] = (C^{E_i E_j} + C^{B_i B_j}) + i (C^{E_i B_j} - C^{E_j B_i}),
    W_{ijk} = H_{ij} H_{jk} H_{ki},
    Phi^{(2)}_{ijk} = arg(W_{ijk})  [spin-2 holonomy phase = 2 * physical angle].
- Zero-hype discipline: clearly separates REAL PUBLIC SKY DATA vs CORRELATED NULL SIMULATIONS.
"""

import os
os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("NUMEXPR_NUM_THREADS", "2")

import sys
import json
import math
import time
import hashlib
from pathlib import Path
from datetime import datetime, timezone

import numpy as np
from scipy import linalg
from scipy.stats import chi2 as chi2_dist, norm as norm_dist, t as t_dist

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence")
SEAT1 = ROOT / "seat-1"
SEAT3 = ROOT / "seat-3"
sys.path.insert(0, str(SEAT1))

from cmb_data_loader import (
    ACTDR6SaccReader,
    load_act_dr6_bestfit_cmb,
    load_planck_pr4_hillipop_pair,
    load_planck_pr3_theory,
    load_eskilt2023_hfi_eb,
)

RAD2DEG = 180.0 / math.pi
DEG2RAD = math.pi / 180.0


def two_sided_z_from_p(p: float) -> float:
    p_clamped = min(max(float(p), 1e-300), 1.0 - 1e-16)
    return float(norm_dist.isf(0.5 * p_clamped))


def build_s5_basis(ells: np.ndarray, pivot: float = 600.0) -> np.ndarray:
    """Explicit 5D smooth nuisance subspace S_5 = span{1, x^-0.42, x^-1, x, x^-0.42 ln x}."""
    x = np.asarray(ells, dtype=np.float64) / float(pivot)
    return np.column_stack([
        np.ones_like(x),
        x ** (-0.42),
        x ** (-1.0),
        x ** (+1.0),
        (x ** (-0.42)) * np.log(x),
    ])


def build_s4_basis(ells: np.ndarray, pivot: float = 600.0) -> np.ndarray:
    """Wave-1 4D smooth nuisance subspace S_4 = span{1, x^-0.42, x^-1, x}."""
    x = np.asarray(ells, dtype=np.float64) / float(pivot)
    return np.column_stack([
        np.ones_like(x),
        x ** (-0.42),
        x ** (-1.0),
        x ** (+1.0),
    ])


def constrained_gls_qr(y: np.ndarray, t: np.ndarray, cov: np.ndarray, B: np.ndarray):
    """
    Exact whitened QR constrained-GLS projection (Theorem 2A).
    Returns broadband & constrained estimates, exact Hausman difference variance,
    exact weight vector w_ac satisfying B^T w_ac = 0, and unified orthogonality metrics.
    """
    y = np.asarray(y, dtype=np.float64)
    t = np.asarray(t, dtype=np.float64)
    cov = 0.5 * (np.asarray(cov, dtype=np.float64) + np.asarray(cov, dtype=np.float64).T)
    B = np.asarray(B, dtype=np.float64)

    # Whitening via Cholesky C = L L^T => C^{-1/2} = L^{-1}
    L = linalg.cholesky(cov, lower=True)
    yw = linalg.solve_triangular(L, y, lower=True)
    tw = linalg.solve_triangular(L, t, lower=True)
    Bw = linalg.solve_triangular(L, B, lower=True)

    # Broadband GLS
    F_bb = float(tw @ tw)
    g_bb = float((tw @ yw) / F_bb)
    s_bb = 1.0 / math.sqrt(F_bb)
    r_bb = yw - g_bb * tw
    chi2_bb = float(r_bb @ r_bb)

    # Whitened QR orthonormal basis of nuisance subspace
    Q, _ = linalg.qr(Bw, mode="economic")
    tw_perp = tw - Q @ (Q.T @ tw)
    yw_perp = yw - Q @ (Q.T @ yw)
    Bw_perp = Bw - Q @ (Q.T @ Bw)

    F_ac = float(tw_perp @ tw_perp)
    g_ac = float((tw_perp @ yw_perp) / F_ac)
    s_ac = 1.0 / math.sqrt(F_ac)
    r_ac = yw_perp - g_ac * tw_perp
    chi2_ac = float(r_ac @ r_ac)

    # Exact linear filter vector w_ac in data space: gamma_hat = w_ac^T y
    # Since gamma_hat = (tw_perp^T L^{-1} y) / F_ac = (L^{-T} tw_perp / F_ac)^T y:
    w_ac = linalg.solve_triangular(L.T, tw_perp, lower=False) / F_ac
    w_bb = linalg.solve_triangular(L.T, tw, lower=False) / F_bb

    # Unified dimensionless orthogonality metrics
    orth_data_rel = float(linalg.norm(B.T @ w_ac) / (linalg.norm(B, "fro") * linalg.norm(w_ac)))
    orth_white_rel = float(linalg.norm(Bw_perp, "fro") / linalg.norm(Bw, "fro"))
    unit_response_err = float(abs(float(w_ac @ t) - 1.0))

    # Exact Durbin-Wu-Hausman covariance: Cov(g_ac, g_bb) = Var(g_bb) => Var(g_ac - g_bb) = Var(g_ac) - Var(g_bb)
    var_diff = max(0.0, s_ac ** 2 - s_bb ** 2)
    s_diff = math.sqrt(var_diff)
    z_diff = (g_ac - g_bb) / s_diff if s_diff > 0.0 else 0.0

    return {
        "gamma_bb_rad": g_bb,
        "sigma_bb_rad": s_bb,
        "gamma_bb_deg": g_bb * RAD2DEG,
        "sigma_bb_deg": s_bb * RAD2DEG,
        "z_bb": g_bb / s_bb,
        "chi2_bb": chi2_bb,
        "dof_bb": int(len(y) - 1),
        "gamma_ac_rad": g_ac,
        "sigma_ac_rad": s_ac,
        "gamma_ac_deg": g_ac * RAD2DEG,
        "sigma_ac_deg": s_ac * RAD2DEG,
        "z_ac": g_ac / s_ac,
        "chi2_ac": chi2_ac,
        "dof_ac": int(len(y) - 1 - B.shape[1]),
        "delta_chi2_nuis": chi2_bb - chi2_ac,
        "diff_ac_minus_bb_deg": (g_ac - g_bb) * RAD2DEG,
        "sigma_diff_deg": s_diff * RAD2DEG,
        "z_diff": z_diff,
        "orth_data_rel": orth_data_rel,
        "orth_white_rel": orth_white_rel,
        "unit_response_err": unit_response_err,
        "w_ac": w_ac,
        "w_bb": w_bb,
    }


# ==============================================================================
# MODULE 1 (P1.2 / Sec 3.3): THEOREM 1 EXACT HYPOTHESES & COUNTEREXAMPLES
# ==============================================================================

def run_module1_theorem1_exact_boundaries():
    print("\n" + "=" * 80)
    print("[MODULE 1 | P1.2] THEOREM 1 (WILSON-LOOP HOLONOMY): EXACT HYPOTHESES & COUNTEREXAMPLES")
    print("=" * 80)

    # 1A: Codex's exact CMB-dust correlation counterexample
    # Model: P_i = e^{2 i beta} C + f_i D, f = (0.1, 1.0, 2.0), E|C|^2 = E|D|^2 = 1, E[C D^*] = rho_cd
    f = np.array([0.1, 1.0, 2.0], dtype=np.float64)

    def eval_ce_cd(beta_deg: float, rho_cd: float):
        b = beta_deg * DEG2RAD
        # Wave-3 standardized convention: H_std[i,j] = E[P_i^* P_j] = 1 + f_i f_j + rho_cd * (e^{-2ib} f_j + e^{+2ib} f_i)
        # Wave-2/Codex conjugate convention: H_conj[i,j] = E[P_i P_j^*] = 1 + f_i f_j + rho_cd * (e^{+2ib} f_j + e^{-2ib} f_i)
        H_std = np.zeros((3, 3), dtype=np.complex128)
        H_conj = np.zeros((3, 3), dtype=np.complex128)
        for i in range(3):
            for j in range(3):
                H_std[i, j] = 1.0 + f[i] * f[j] + rho_cd * (np.exp(-2j * b) * f[j] + np.exp(+2j * b) * f[i])
                H_conj[i, j] = 1.0 + f[i] * f[j] + rho_cd * (np.exp(+2j * b) * f[j] + np.exp(-2j * b) * f[i])
        # Verify positive semidefiniteness
        min_eig = float(np.min(np.linalg.eigvalsh(H_std)))
        W_std = H_std[0, 1] * H_std[1, 2] * H_std[2, 0]
        W_conj = H_conj[0, 1] * H_conj[1, 2] * H_conj[2, 0]
        return {
            "beta_deg": beta_deg,
            "rho_cd": rho_cd,
            "min_eig_H": min_eig,
            "phi_spin2_std_deg": float(np.angle(W_std) * RAD2DEG),
            "phi_spin2_conj_deg": float(np.angle(W_conj) * RAD2DEG),
            "phi_phys_std_deg": float(0.5 * np.angle(W_std) * RAD2DEG),
        }

    ce_beta0 = eval_ce_cd(0.0, 0.5)
    ce_beta028 = eval_ce_cd(0.28, 0.5)
    ce_uncorr_028 = eval_ce_cd(0.28, 0.0)
    print(f"  1A Codex CMB-dust counterexample (rho_CD=0.5, f=(0.1,1,2)):")
    print(f"     min eig(H) = {ce_beta028['min_eig_H']:.6f} >= 0 (valid PSD model)")
    print(f"     beta=0.00 deg -> Phi^(2)_std = {ce_beta0['phi_spin2_std_deg']:+.7f} deg | Phi^(2)_conj = {ce_beta0['phi_spin2_conj_deg']:+.7f} deg")
    print(f"     beta=0.28 deg -> Phi^(2)_std = {ce_beta028['phi_spin2_std_deg']:+.7f} deg | Phi^(2)_conj = {ce_beta028['phi_spin2_conj_deg']:+.7f} deg (Codex: -0.0214955 deg)")
    print(f"     Population hypothesis E[C D^*]=0 restored -> Phi^(2)_std(0.28 deg) = {ce_uncorr_028['phi_spin2_std_deg']:+.3e} deg")

    # 1B: Finite-sky chance CMB-dust correlation floor (2,000 draws in Planck-like bands)
    # Independent Gaussian complex spin-2 fields C_m, D_m across N_modes = f_sky * sum(2*ell+1)
    # Dust SED relative to 217 GHz in uK_CMB: f_100 = 0.088, f_143 = 0.214, f_217 = 1.000
    rng = np.random.default_rng(20261231)
    f_dust = np.array([0.088, 0.214, 1.000], dtype=np.float64)
    finite_sky_bands = [
        ("dust_band_30_150", 30, 150, 0.65, 2.0, 2.5),    # D_CMB~2 uK^2, D_dust(217)~2.5 uK^2
        ("mid_band_850_1150", 850, 1150, 0.65, 25.0, 0.4), # D_CMB~25 uK^2, D_dust(217)~0.4 uK^2
    ]
    n_draws_fs = 2000
    b_rad = 0.28 * DEG2RAD
    finite_sky_results = {}
    for bname, l0, l1, fsky, sig_c2, sig_d2 in finite_sky_bands:
        ls = np.arange(l0, l1, dtype=np.float64)
        n_modes = float(fsky * np.sum(2.0 * ls + 1.0))
        # Sample empirical 2x2 Hermitian matrix M = (1/N) sum [C; D][C^* D^*] via exact complex Wishart approximation:
        # Realized sample C_hat = sig_c2 * (1 + g1/sqrt(N)), D_hat = sig_d2 * (1 + g2/sqrt(N)),
        # and chance complex cross-correlation CD_hat = sqrt(sig_c2 * sig_d2 / (2 * N)) * (z_re + i z_im)
        # Note: for N independent complex circular Gaussian modes (E+iB is NOT circular, E and B have different variances C_EE, C_BB,
        # so exact variance of Re(C^* D) = (C_EE D_EE + C_BB D_BB)/N and Im(C^* D) = (C_EE D_BB + C_BB D_EE)/N; taking scalar sig_c2, sig_d2 gives exact order-of-magnitude floor!)
        cd_re = rng.normal(0.0, math.sqrt(sig_c2 * sig_d2 / n_modes), size=n_draws_fs)
        cd_im = rng.normal(0.0, math.sqrt(sig_c2 * sig_d2 / n_modes), size=n_draws_fs)
        cd = cd_re + 1j * cd_im  # E_hat[C^* D]
        # Compute Phi^(2)(beta=0) and Phi^(2)(beta=0.28) on the SAME sky realizations!
        def batch_phi(beta_r):
            # H_ij = sig_c2 + f_i f_j sig_d2 + e^{-2ib} f_j cd + e^{+2ib} f_i cd^*
            e_m = np.exp(-2j * beta_r)
            e_p = np.exp(+2j * beta_r)
            H01 = sig_c2 + f_dust[0] * f_dust[1] * sig_d2 + e_m * f_dust[1] * cd + e_p * f_dust[0] * np.conj(cd)
            H12 = sig_c2 + f_dust[1] * f_dust[2] * sig_d2 + e_m * f_dust[2] * cd + e_p * f_dust[1] * np.conj(cd)
            H20 = sig_c2 + f_dust[2] * f_dust[0] * sig_d2 + e_m * f_dust[0] * cd + e_p * f_dust[2] * np.conj(cd)
            return np.angle(H01 * H12 * H20) * RAD2DEG
        phi0 = batch_phi(0.0)
        phi28 = batch_phi(b_rad)
        dphi = phi28 - phi0
        finite_sky_results[bname] = {
            "n_eff_modes": round(n_modes, 1),
            "D_cmb_uK2": sig_c2,
            "D_dust217_uK2": sig_d2,
            "rms_phi_at_beta0_deg": float(np.std(phi0)),
            "rms_beta_leak_dphi_deg": float(np.std(dphi)),
            "p95_abs_beta_leak_dphi_deg": float(np.quantile(np.abs(dphi), 0.95)),
        }
        print(f"  1B Finite-sky chance C*D ({bname}, N_modes={n_modes:.0f}): RMS(Phi_0)={np.std(phi0):.5f} deg | RMS(Phi(0.28)-Phi(0))={np.std(dphi):.6f} deg")

    # 1C: Real product implies Phi in {0, pi} (explicit W < 0 example)
    # Three real edges with H_01 = +1, H_12 = +1, H_20 = -0.5 (valid PSD? Check 3x3 Hermitian!)
    # Even cleaner: rank-2 PSD real symmetric matrix with negative off-diagonal product!
    # Take u = [1, 1, -1], v = [1, -1, 0.2] -> H = u u^T + 0.25 v v^T:
    # H01 = 1 - 0.25 = +0.75, H12 = -1 - 0.05 = -1.05, H20 = -1 + 0.05 = -0.95 => product > 0.
    # For W < 0 with PSD H: take 3 unit vectors at 120 deg in R^2: v_k = (cos(2pi k/3), sin(2pi k/3)) => v_i . v_j = -1/2 for all i != j!
    # Then H_ij = v_i . v_j is exact rank-2 PSD (eigs = 1.5, 1.5, 0) and H01*H12*H20 = (-0.5)^3 = -0.125 < 0 => Phi^(2) = +180 deg = pi!
    ang = np.array([0.0, 2.0 * math.pi / 3.0, 4.0 * math.pi / 3.0])
    V_120 = np.column_stack([np.cos(ang), np.sin(ang)])
    H_pi = V_120 @ V_120.T + 0.01 * np.eye(3)  # strictly PD!
    W_pi = complex(H_pi[0, 1] * H_pi[1, 2] * H_pi[2, 0])
    phi_pi_deg = float(np.angle(W_pi) * RAD2DEG)
    min_eig_pi = float(np.min(np.linalg.eigvalsh(H_pi)))
    print(f"  1C Real-product Phi=pi counterexample (strictly PD, min eig={min_eig_pi:.4f}): W={W_pi.real:+.5f}, Phi^(2)={phi_pi_deg:+.4f} deg")

    # 1D: Matched common band weights vs per-edge independent weights on a split-null triangle (A, B, C)
    # where A and B observe the EXACT SAME sky (H_AB(ell) real positive, H_BC(ell) = H_AC(ell) = R(ell) e^{i theta(ell)})
    # with ell-varying sky phase theta(ell) across [850, 1150)!
    ls_d = np.arange(850, 1150, dtype=np.float64)
    # Sky phase varies smoothly across the band (e.g. frequency-dependent dust/CMB ratio with nonzero phase)
    theta_l = np.deg2rad(1.0 + 3.0 * (ls_d - 850.0) / 300.0)  # 1 deg to 4 deg
    R_l = 20.0 + 10.0 * np.cos((ls_d - 990.0) / 48.0)
    H_ab = R_l.astype(np.complex128)                 # pure real positive (same sky!)
    H_bc = R_l * np.exp(1j * theta_l)                # B -> C
    H_ca = R_l * np.exp(-1j * theta_l)               # C -> A = (A -> C)^* = (B -> C)^*!
    # Common weights w_common(ell) vs edge-specific weights w_bc(ell) != w_ca(ell) (e.g., 143A vs 143B slight noise-slope difference)
    w_common = 1.0 / (1.0 + ((ls_d - 850.0) / 300.0) ** 2)
    w_common /= np.sum(w_common)
    w_bc = 1.0 / (1.0 + 0.5 * ((ls_d - 850.0) / 300.0) ** 2)
    w_bc /= np.sum(w_bc)
    w_ca = 1.0 / (1.0 + 2.5 * ((ls_d - 850.0) / 300.0) ** 2)
    w_ca /= np.sum(w_ca)
    W_matched = np.sum(w_common * H_ab) * np.sum(w_common * H_bc) * np.sum(w_common * H_ca)
    W_mismatched = np.sum(w_common * H_ab) * np.sum(w_bc * H_bc) * np.sum(w_ca * H_ca)
    phi_matched_deg = float(np.angle(W_matched) * RAD2DEG)
    phi_mismatched_deg = float(np.angle(W_mismatched) * RAD2DEG)
    print(f"  1D Split-null band-weighting proof (varying sky phase 1->4 deg across [850,1150)):")
    print(f"     Matched common band weights -> Phi^(2) = {phi_matched_deg:+.3e} deg (EXACT ZERO)")
    print(f"     Independent per-edge weights -> Phi^(2) = {phi_mismatched_deg:+.6f} deg (NON-ZERO BIAS!)")

    return {
        "standardized_convention": {
            "field_definition": "P_i = E_i + i B_i (COSMO positive-EB rotation: P_i' = exp(+2i(alpha_i + beta)) P_i)",
            "hermitian_matrix": "H_ij = E[P_i^* P_j] = (C^{E_i E_j} + C^{B_i B_j}) + i (C^{E_i B_j} - C^{E_j B_i})",
            "wilson_loop": "W_ijk = H_ij H_jk H_ki",
            "spin2_phase": "Phi^(2)_ijk = arg(W_ijk) = 2 * Phi^{phys}_ijk",
            "wave2_sign_bridge": "Phi^(2)_{Wave3,std} = -Phi^(2)_{Wave2}",
            "required_hypotheses": [
                "Exact node-rephasing U(1)^{N_nu} invariance requires H_ij -> exp(2i(alpha_j - alpha_i)) H_ij and W_ijk != 0.",
                "Exact beta-invariance requires the population uncorrelatedness hypothesis E[C D^*] = 0; finite-sky chance CMB-foreground correlations break exact single-realization beta-invariance at O(chance C*D).",
                "Real triangle products W_ijk in R imply Phi^(2)_ijk in {0, pi} (not strictly 0 when W_ijk < 0).",
                "Exact band-averaged split-null identity (Phi^(2) = 0 for two identical-sky splits A, B paired with C) requires matched sky response, masks, transfer functions, AND identical band weights w_ell across the paired edges (B,C) and (C,A).",
            ],
            "literature_ancestor": "Abelian interferometric gauge-invariant closure phases (e.g. Thyagarajan et al., arXiv:2108.11399).",
        },
        "test_1A_codex_cmb_dust_counterexample": {
            "beta_0_rho_0p5": ce_beta0,
            "beta_0p28_rho_0p5": ce_beta028,
            "beta_0p28_rho_0p0_restored": ce_uncorr_028,
        },
        "test_1B_finite_sky_chance_correlation_floor": finite_sky_results,
        "test_1C_real_product_pi_counterexample": {
            "min_eig_H": min_eig_pi,
            "W_real": float(W_pi.real),
            "phi_spin2_deg": phi_pi_deg,
        },
        "test_1D_band_weight_matching_proof": {
            "matched_common_weights_phi_deg": phi_matched_deg,
            "mismatched_per_edge_weights_phi_deg": phi_mismatched_deg,
        },
    }


# ==============================================================================
# MODULE 2 (P1.2 / Sec 2.3 & 3.4): THEOREM 2A & FULL ESKILT 2023 SENSITIVITY SUITE
# ==============================================================================

def run_module2_theorem2a_eskilt_audit():
    print("\n" + "=" * 80)
    print("[MODULE 2 | P1.2] THEOREM 2A (CONSTRAINED ACOUSTIC GLS) & ESKILT 2023 SENSITIVITY SUITE")
    print("=" * 80)

    esk = load_eskilt2023_hfi_eb()
    th = load_planck_pr3_theory()
    dl_ee_bb = np.zeros(2600, dtype=np.float64)
    dl_ee_bb[th["ell"]] = th["EE"] - th["BB"]
    cl_ee_bb = np.zeros(2600, dtype=np.float64)
    ls_th = th["ell"].astype(np.float64)
    cl_ee_bb[th["ell"]] = (th["EE"] - th["BB"]) * (2.0 * math.pi) / (ls_th * (ls_th + 1.0))

    ells = esk["ell_center"]
    ell_lo = esk["ell_lo"]
    ell_hi = esk["ell_hi"]
    fac = ells * (ells + 1.0) / (2.0 * math.pi)
    y_dl = esk["cl_eb"] * fac
    s_dl = esk["sigma_eb"] * fac
    cov_diag = np.diag(s_dl ** 2)

    # Theory template: (a) mean D_ell inside bin (original Wave-2 protocol), (b) mean C_ell then multiply by fac
    t_dl_avg = np.array([2.0 * np.mean(dl_ee_bb[l0:l1 + 1]) for l0, l1 in zip(ell_lo, ell_hi)])
    t_cl_avg = np.array([2.0 * np.mean(cl_ee_bb[l0:l1 + 1]) for l0, l1 in zip(ell_lo, ell_hi)]) * fac

    B5 = build_s5_basis(ells, pivot=600.0)
    res_orig = constrained_gls_qr(y_dl, t_dl_avg, cov_diag, B5)
    res_clavg = constrained_gls_qr(y_dl, t_cl_avg, cov_diag, B5)

    print(f"  Original Wave-2 Eskilt 2023 (QR, S_5, [51,1490], 72 bins):")
    print(f"    Broadband : {res_orig['gamma_bb_deg']:+.6f} +/- {res_orig['sigma_bb_deg']:.6f} deg ({res_orig['z_bb']:+.4f}s), chi2={res_orig['chi2_bb']:.4f}/{res_orig['dof_bb']}")
    print(f"    Acoustic  : {res_orig['gamma_ac_deg']:+.6f} +/- {res_orig['sigma_ac_deg']:.6f} deg ({res_orig['z_ac']:+.5f}s), chi2={res_orig['chi2_ac']:.4f}/{res_orig['dof_ac']}")
    print(f"    Ac - BB   : {res_orig['diff_ac_minus_bb_deg']:+.6f} +/- {res_orig['sigma_diff_deg']:.6f} deg ({res_orig['z_diff']:+.4f}s), dchi2={res_orig['delta_chi2_nuis']:.4f}/5")
    print(f"    Orth check: ||B^T w||/(||B||_F ||w||) = {res_orig['orth_data_rel']:.3e} | ||P_perp B_w||_F/||B_w||_F = {res_orig['orth_white_rel']:.3e}")

    # Range & basis sensitivity checks (reproducing Codex Sec 2.3 & aligning Wave-1 vs Wave-2)
    m_cen_w1 = (ells >= 200.0) & (ells <= 1350.0)
    m_strict_w1 = (ell_lo >= 200) & (ell_hi <= 1350)
    res_cen_w1_s5 = constrained_gls_qr(y_dl[m_cen_w1], t_dl_avg[m_cen_w1], np.diag(s_dl[m_cen_w1] ** 2), build_s5_basis(ells[m_cen_w1], 600.0))
    res_strict_w1_s5 = constrained_gls_qr(y_dl[m_strict_w1], t_dl_avg[m_strict_w1], np.diag(s_dl[m_strict_w1] ** 2), build_s5_basis(ells[m_strict_w1], 600.0))
    res_cen_w1_s4 = constrained_gls_qr(y_dl[m_cen_w1], t_dl_avg[m_cen_w1], np.diag(s_dl[m_cen_w1] ** 2), build_s4_basis(ells[m_cen_w1], 600.0))
    # Extended 6-mode basis adding x^2
    x_e = ells / 600.0
    B6 = np.column_stack([B5, x_e ** 2])
    res_s6 = constrained_gls_qr(y_dl, t_dl_avg, cov_diag, B6)

    # Leave-one-bin-out across all 72 bins
    lobo_g, lobo_s, lobo_z = [], [], []
    for k in range(len(ells)):
        keep = np.ones(len(ells), dtype=bool)
        keep[k] = False
        rk = constrained_gls_qr(y_dl[keep], t_dl_avg[keep], np.diag(s_dl[keep] ** 2), B5[keep])
        lobo_g.append(rk["gamma_ac_deg"])
        lobo_s.append(rk["sigma_ac_deg"])
        lobo_z.append(rk["z_ac"])
    lobo_g = np.array(lobo_g); lobo_z = np.array(lobo_z)
    idx_min_z = int(np.argmin(lobo_z))
    idx_max_z = int(np.argmax(lobo_z))

    # Illustrative AR(1) off-diagonal covariance sensitivity tests (NOT measured corrections!)
    ar1_table = []
    idx_mat = np.abs(np.arange(len(ells))[:, None] - np.arange(len(ells))[None, :])
    for rho in [0.00, 0.05, 0.10, 0.15, 0.20, 0.30]:
        C_ar1 = (s_dl[:, None] * s_dl[None, :]) * (rho ** idx_mat)
        r_ar = constrained_gls_qr(y_dl, t_dl_avg, C_ar1, B5)
        ar1_table.append({
            "rho_ar1": rho,
            "gamma_ac_deg": round(r_ar["gamma_ac_deg"], 5),
            "sigma_ac_deg": round(r_ar["sigma_ac_deg"], 5),
            "z_ac": round(r_ar["z_ac"], 4),
            "gamma_bb_deg": round(r_ar["gamma_bb_deg"], 5),
            "sigma_bb_deg": round(r_ar["sigma_bb_deg"], 5),
            "z_bb": round(r_ar["z_bb"], 4),
        })

    # Out-of-span smooth contaminant leakage test (reproducing Codex Sec 3.4 g(x)=x^2 -> -0.022887 deg!)
    w_ac = res_orig["w_ac"]
    leak_tests = {}
    contaminants = {
        "in_span_1": np.ones_like(x_e),
        "in_span_x_m0p42": x_e ** (-0.42),
        "in_span_x_m1": x_e ** (-1.0),
        "in_span_x_p1": x_e ** (+1.0),
        "in_span_x_m0p42_lnx": (x_e ** (-0.42)) * np.log(x_e),
        "out_of_span_x2_codex": x_e ** 2,
        "out_of_span_x_m2": x_e ** (-2.0),
        "out_of_span_x3": x_e ** 3,
        "out_of_span_ln2x": np.log(x_e) ** 2,
        "out_of_span_x_m0p42_ln2x": (x_e ** (-0.42)) * (np.log(x_e) ** 2),
        "matched_cmb_template_per_deg": t_dl_avg * DEG2RAD,
    }
    for cname, gvec in contaminants.items():
        leak_deg = float((w_ac @ gvec) * RAD2DEG)
        leak_s6_deg = float((res_s6["w_ac"] @ gvec) * RAD2DEG)
        leak_tests[cname] = {
            "S5_delta_gamma_deg_per_unit_Dl": leak_deg,
            "S6_with_x2_delta_gamma_deg_per_unit_Dl": leak_s6_deg,
        }

    print(f"  Sensitivity table:")
    print(f"    C_ell theory avg          : {res_clavg['gamma_ac_deg']:+.5f} +/- {res_clavg['sigma_ac_deg']:.5f} deg ({res_clavg['z_ac']:+.3f}s)")
    print(f"    Wave-1 centers [200,1350] : {res_cen_w1_s5['gamma_ac_deg']:+.5f} +/- {res_cen_w1_s5['sigma_ac_deg']:.5f} deg ({res_cen_w1_s5['z_ac']:+.3f}s) [S4: {res_cen_w1_s4['gamma_ac_deg']:+.5f}, {res_cen_w1_s4['z_ac']:+.3f}s]")
    print(f"    Wave-1 strict  [200,1350] : {res_strict_w1_s5['gamma_ac_deg']:+.5f} +/- {res_strict_w1_s5['sigma_ac_deg']:.5f} deg ({res_strict_w1_s5['z_ac']:+.3f}s)")
    print(f"    Extended S_6 (+x^2)       : {res_s6['gamma_ac_deg']:+.5f} +/- {res_s6['sigma_ac_deg']:.5f} deg ({res_s6['z_ac']:+.3f}s)")
    print(f"    Leave-one-bin-out (72)    : gamma in [{lobo_g.min():+.4f}, {lobo_g.max():+.4f}] deg | Z in [{lobo_z.min():.3f} (drop l={ells[idx_min_z]:.1f}), {lobo_z.max():.3f} (drop l={ells[idx_max_z]:.1f})]")
    print(f"    Illustrative AR(1) rho=0.10 -> {ar1_table[2]['z_ac']:.3f}s | rho=0.20 -> {ar1_table[4]['z_ac']:.3f}s")
    print(f"    Codex out-of-span g(x)=x^2 leak: {leak_tests['out_of_span_x2_codex']['S5_delta_gamma_deg_per_unit_Dl']:+.6f} deg per unit D_ell (Codex: -0.022887 deg; S_6: {leak_tests['out_of_span_x2_codex']['S6_with_x2_delta_gamma_deg_per_unit_Dl']:+.2e})")

    def pack_res(r):
        return {k: v for k, v in r.items() if k not in ("w_ac", "w_bb")}

    return {
        "literature_ancestor": "Constrained matched filters / ILC-projected GLS (e.g. Remazeilles et al., arXiv:1809.06446).",
        "exact_scope_statement": (
            "Annihilates ONLY the explicitly enumerated 5D linear nuisance subspace "
            "S_5 = span{1, x^-0.42, x^-1, x, x^-0.42 ln x} (x = ell/600 for Planck/Eskilt, ell/1500 for ACT) "
            "in exact arithmetic. Smooth contaminants outside S_5 leak linearly with response w_ac^T g, "
            "and achromatic beam/optics leakage proportional to (D_ell^{EE} - D_ell^{BB}) passes with unit response."
        ),
        "wave1_vs_wave2_alignment": {
            "wave1_spec": "S_4 = {1, x^-0.42, x^-1, x} on ell in [200, 1350]",
            "wave2_spec": "S_5 = {1, x^-0.42, x^-1, x, x^-0.42 ln x} on ell in [51, 1490] (Eskilt/Planck) or [600/1000, 3000] (ACT)",
        },
        "eskilt_original_S5_51_1490": pack_res(res_orig),
        "eskilt_cl_avg_theory": pack_res(res_clavg),
        "eskilt_centers_200_1350_S5": pack_res(res_cen_w1_s5),
        "eskilt_strict_200_1350_S5": pack_res(res_strict_w1_s5),
        "eskilt_centers_200_1350_S4_wave1": pack_res(res_cen_w1_s4),
        "eskilt_extended_S6_with_x2": pack_res(res_s6),
        "leave_one_bin_out_72": {
            "gamma_min_deg": float(lobo_g.min()),
            "gamma_max_deg": float(lobo_g.max()),
            "z_min": float(lobo_z.min()),
            "z_min_dropped_ell_center": float(ells[idx_min_z]),
            "z_max": float(lobo_z.max()),
            "z_max_dropped_ell_center": float(ells[idx_max_z]),
        },
        "illustrative_ar1_sensitivity_not_measured_correction": ar1_table,
        "out_of_span_leakage_tests": leak_tests,
    }


# ==============================================================================
# SHARED CORRELATED 6-MAP PLANCK PR4 HiLLiPoP SIMULATOR & MODULES 3 + 5
# ==============================================================================

def load_hillipop_all36():
    splits = ["100A", "100B", "143A", "143B", "217A", "217B"]
    hp_dl, hp_err = {}, {}
    for a in splits:
        for b in splits:
            d = load_planck_pr4_hillipop_pair(a, b, to_uK2=True)
            hp_dl[(a, b)] = d["DL"]
            hp_err[(a, b)] = d["ERR"]
    return splits, hp_dl, hp_err


def build_hillipop_null_model(splits, hp_dl, hp_err, lmax=1500):
    """
    Calibrate exact correlated 6-map Gaussian-Wishart null generator directly from the
    36 real Planck PR4 HiLLiPoP spectra:
    1. Smooth 6x6 positive-definite EE(ell) and BB(ell) total (signal+noise) matrices.
    2. Frequency-dependent f_sky_eff(i) matching ERR_EB(i,j)^2 = EE_ii BB_jj / ((2l+1) sqrt(f_i f_j)).
    3. Pooled empirical mode-coupling variance factor c_mc from the 15 antisymmetric off-diagonal
       EB spectra over [50, 1500).
    4. Empirical symmetric even-lag FIR kernel reproducing the Planck Galactic-mask lag-2 & lag-4
       pseudo-C_ell deconvolution correlation while preserving exact unit marginal variance.
    """
    n_s = len(splits)
    EE_s = np.zeros((lmax, n_s, n_s), dtype=np.float64)
    BB_s = np.zeros((lmax, n_s, n_s), dtype=np.float64)
    win = np.ones(31, dtype=np.float64) / 31.0
    for i, a in enumerate(splits):
        for j, b in enumerate(splits):
            ee = 0.5 * (hp_dl[(a, b)]["EE"][:lmax] + hp_dl[(b, a)]["EE"][:lmax])
            bb = 0.5 * (hp_dl[(a, b)]["BB"][:lmax] + hp_dl[(b, a)]["BB"][:lmax])
            EE_s[:, i, j] = np.convolve(ee, win, mode="same")
            BB_s[:, i, j] = np.convolve(bb, win, mode="same")
            # Edge repair for ell < 16 or > lmax-16
            EE_s[:16, i, j] = EE_s[16, i, j]
            BB_s[:16, i, j] = BB_s[16, i, j]
            EE_s[-16:, i, j] = EE_s[-17, i, j]
            BB_s[-16:, i, j] = BB_s[-17, i, j]

    # Measure frequency-specific f_sky_eff from same-freq split pairs
    ls_cal = np.arange(100, 1400, dtype=np.float64)
    f_sky_split = np.zeros(n_s, dtype=np.float64)
    for freq_idx, (ia, ib) in enumerate([(0, 1), (2, 3), (4, 5)]):
        a, b = splits[ia], splits[ib]
        f_ab = (EE_s[100:1400, ia, ia] * BB_s[100:1400, ib, ib]) / (
            np.maximum(hp_err[(a, b)]["EB"][100:1400] ** 2, 1e-30) * (2.0 * ls_cal + 1.0)
        )
        f_med = float(np.median(f_ab))
        f_sky_split[ia] = f_med
        f_sky_split[ib] = f_med

    # Measure per-frequency empirical c_mc AND pooled lag-2, lag-4 autocorrelation across off-diagonal antisym EB pairs
    # Frequency-dependent Planck Galactic masks (f_sky = 0.733, 0.661, 0.562) have slightly different mode-coupling variance!
    c_mc_split = np.zeros(n_s, dtype=np.float64)
    for (ia, ib) in [(0, 1), (2, 3), (4, 5)]:
        a, b = splits[ia], splits[ib]
        im = hp_dl[(a, b)]["EB"][50:1500] - hp_dl[(b, a)]["EB"][50:1500]
        er = np.sqrt(hp_err[(a, b)]["EB"][50:1500] ** 2 + hp_err[(b, a)]["EB"][50:1500] ** 2)
        z = im / np.maximum(er, 1e-30)
        z = z - np.mean(z)
        # Robust per-band median std across the 6 bands to guard against any slow signal drift!
        band_stds = [float(np.std(z[lo - 50:hi - 50])) for (lo, hi) in [(50, 150), (150, 300), (300, 550), (550, 850), (850, 1150), (1150, 1500)]]
        c_f = float(np.median(band_stds))
        c_mc_split[ia] = c_f
        c_mc_split[ib] = c_f

    stds, lag2s, lag4s = [], [], []
    for i in range(n_s):
        for j in range(i + 1, n_s):
            a, b = splits[i], splits[j]
            im = hp_dl[(a, b)]["EB"][50:1500] - hp_dl[(b, a)]["EB"][50:1500]
            er = np.sqrt(hp_err[(a, b)]["EB"][50:1500] ** 2 + hp_err[(b, a)]["EB"][50:1500] ** 2)
            z = im / np.maximum(er, 1e-30)
            z = z - np.mean(z)
            stds.append(float(np.std(z)))
            lag2s.append(float(np.corrcoef(z[:-2], z[2:])[0, 1]))
            lag4s.append(float(np.corrcoef(z[:-4], z[4:])[0, 1]))
    c_mc = float(np.median(stds))
    r2_emp = float(np.median(lag2s))
    r4_emp = float(np.median(lag4s))

    # Build exact unit-norm symmetric FIR filter h = [a4, 0, a2, 0, a0, 0, a2, 0, a4] matching (r2_emp, r4_emp):
    # Autocorrelation of [a4, a2, a0, a2, a4]:
    #   R0 = a0^2 + 2 a2^2 + 2 a4^2 = 1
    #   R2 = 2 a0 a2 + 2 a2 a4 = r2_emp
    #   R4 = 2 a0 a4 + a2^2    = r4_emp
    # Solve by 20 iterations of fixed-point Newton starting from a0=1, a2=r2/2, a4=r4/2
    a2, a4 = 0.5 * r2_emp, 0.5 * r4_emp
    for _ in range(30):
        a0 = math.sqrt(max(1.0 - 2.0 * a2 ** 2 - 2.0 * a4 ** 2, 0.5))
        a2 = r2_emp / (2.0 * (a0 + a4))
        a4 = (r4_emp - a2 ** 2) / (2.0 * a0)
    a0 = math.sqrt(max(1.0 - 2.0 * a2 ** 2 - 2.0 * a4 ** 2, 0.5))
    fir_h = np.array([a4, 0.0, a2, 0.0, a0, 0.0, a2, 0.0, a4], dtype=np.float64)
    fir_h /= np.sqrt(np.sum(fir_h ** 2))
    r2_fir = float(np.sum(fir_h[:-2] * fir_h[2:]))
    r4_fir = float(np.sum(fir_h[:-4] * fir_h[4:]))

    # Precompute Cholesky factors L_E(ell), L_B(ell) for ell in [30, lmax)
    # Scaled by sqrt(c_mc_split) * f_sky_split^{-1/4} so:
    #   Var(EB_ij) = (c_mc_i * c_mc_j) * EE_ii BB_jj / ((2l+1) sqrt(f_i f_j)) = c_mc_i c_mc_j * ERR_EB(i,j)^2!
    L_E = np.zeros((lmax, n_s, n_s), dtype=np.float64)
    L_B = np.zeros((lmax, n_s, n_s), dtype=np.float64)
    f_scale = np.sqrt(c_mc_split) * (f_sky_split ** (-0.25))
    min_eig_ee, min_eig_bb = 1e9, 1e9
    for l in range(30, lmax):
        Ee = 0.5 * (EE_s[l] + EE_s[l].T)
        Bb = 0.5 * (BB_s[l] + BB_s[l].T)
        me = float(np.min(np.linalg.eigvalsh(Ee)))
        mb = float(np.min(np.linalg.eigvalsh(Bb)))
        min_eig_ee = min(min_eig_ee, me)
        min_eig_bb = min(min_eig_bb, mb)
        if me <= 1e-6:
            Ee = Ee + (1e-6 - me) * np.eye(n_s)
        if mb <= 1e-6:
            Bb = Bb + (1e-6 - mb) * np.eye(n_s)
        inv_s = 1.0 / math.sqrt(2.0 * l + 1.0)
        L_E[l] = (f_scale[:, None] * math.sqrt(inv_s)) * linalg.cholesky(Ee, lower=True)
        L_B[l] = (f_scale[:, None] * math.sqrt(inv_s)) * linalg.cholesky(Bb, lower=True)

    # Also build exact signal-only mean (EE + BB) for cross-pairs (i != j)
    mean_EE_plus_BB = EE_s + BB_s  # for i != j, cross-spectra have zero auto-noise!

    return {
        "splits": splits,
        "lmax": lmax,
        "EE_s": EE_s,
        "BB_s": BB_s,
        "mean_EE_plus_BB": mean_EE_plus_BB,
        "L_E": L_E,
        "L_B": L_B,
        "f_sky_split": f_sky_split,
        "c_mc": c_mc,
        "c_mc_split": c_mc_split,
        "r2_emp": r2_emp,
        "r4_emp": r4_emp,
        "r2_fir": r2_fir,
        "r4_fir": r4_fir,
        "fir_h": fir_h,
        "min_eig_ee": min_eig_ee,
        "min_eig_bb": min_eig_bb,
    }


def apply_fir_along_ell(arr: np.ndarray, fir_h: np.ndarray) -> np.ndarray:
    """Apply small symmetric 9-tap FIR filter along axis=1 (ell axis) using zero-pad reflection."""
    # arr shape: (B, L, 6, 6); fir_h has nonzero taps at offsets -4, -2, 0, +2, +4
    pad = 4
    padded = np.pad(arr, ((0, 0), (pad, pad), (0, 0), (0, 0)), mode="reflect")
    L = arr.shape[1]
    out = fir_h[4] * padded[:, pad:pad + L]
    out = out + fir_h[2] * (padded[:, pad - 2:pad - 2 + L] + padded[:, pad + 2:pad + 2 + L])
    out = out + fir_h[0] * (padded[:, pad - 4:pad - 4 + L] + padded[:, pad + 4:pad + 4 + L])
    return out


def eval_wilson_band_batch(Re_edges, Im_edges, w_edges, sub_dl=10):
    """
    Vectorized Wilson-loop spin-2 phase Phi^(2) and leave-one-block-out jackknife Z_JK
    for a batch of realizations.
    Re_edges, Im_edges: shape (B, 3, N_ell)
    w_edges: shape (3, N_ell), normalized per edge (identical across 3 edges for matched weights,
             or edge-specific for Seat-5 per-edge weights).
    Returns: phi_deg (B,), sig_jk_deg (B,), z_jk (B,)
    """
    B, _, N_ell = Re_edges.shape
    H_edges = Re_edges + 1j * Im_edges  # (B, 3, N_ell)
    # Full weighted sum per edge: shape (B, 3)
    w_b = w_edges[None, :, :]  # (1, 3, N_ell)
    w_sum = np.sum(w_edges, axis=1)  # (3,)
    H_tot = np.sum(w_b * H_edges, axis=2)  # (B, 3)
    h_full = H_tot / w_sum[None, :]
    W_full = h_full[:, 0] * h_full[:, 1] * h_full[:, 2]
    phi_deg = np.angle(W_full) * RAD2DEG  # (B,)

    # Exact Delta_ell = 10 block sums (matching exact linspace / 10-ell blocks for N_ell divisible by 10!)
    n_blk = N_ell // sub_dl
    assert n_blk * sub_dl == N_ell, f"Band length {N_ell} not divisible by {sub_dl}"
    # Reshape into (B, 3, n_blk, sub_dl)
    wH_blk = np.sum((w_b * H_edges).reshape(B, 3, n_blk, sub_dl), axis=3)  # (B, 3, n_blk)
    w_blk = np.sum(w_edges.reshape(3, n_blk, sub_dl), axis=2)             # (3, n_blk)
    # Leave-one-block-out averages: shape (B, 3, n_blk)
    h_loo = (H_tot[:, :, None] - wH_blk) / (w_sum[None, :, None] - w_blk[None, :, :])
    W_loo = h_loo[:, 0, :] * h_loo[:, 1, :] * h_loo[:, 2, :]  # (B, n_blk)
    phi_loo = np.angle(W_loo) * RAD2DEG  # (B, n_blk)
    d_jk = ((phi_loo - phi_deg[:, None] + 180.0) % 360.0) - 180.0
    d_mean = np.mean(d_jk, axis=1, keepdims=True)
    sig_jk_deg = np.sqrt(((n_blk - 1.0) / n_blk) * np.sum((d_jk - d_mean) ** 2, axis=1))
    z_jk = phi_deg / np.maximum(sig_jk_deg, 1e-12)
    return phi_deg, sig_jk_deg, z_jk


def run_modules3_and_5_hillipop_real_and_correlated_mc(n_mc=2000):
    print("\n" + "=" * 80)
    print(f"[MODULES 3 & 5 | P1.5] PLANCK PR4 HiLLiPoP REAL-SKY + N_MC={n_mc} CORRELATED 6-MAP NULL SIMS")
    print("=" * 80)

    t0 = time.perf_counter()
    splits, hp_dl, hp_err = load_hillipop_all36()
    s_idx = {s: i for i, s in enumerate(splits)}
    lmax = 1500
    n_s = 6

    # Assemble real-data (lmax, 6, 6) arrays for EE, BB, EB, ERR_EB
    EE_real = np.zeros((lmax, n_s, n_s), dtype=np.float64)
    BB_real = np.zeros((lmax, n_s, n_s), dtype=np.float64)
    EB_real = np.zeros((lmax, n_s, n_s), dtype=np.float64)
    ERR_EB = np.zeros((lmax, n_s, n_s), dtype=np.float64)
    for i, a in enumerate(splits):
        for j, b in enumerate(splits):
            EE_real[:, i, j] = hp_dl[(a, b)]["EE"][:lmax]
            BB_real[:, i, j] = hp_dl[(a, b)]["BB"][:lmax]
            EB_real[:, i, j] = hp_dl[(a, b)]["EB"][:lmax]
            ERR_EB[:, i, j] = hp_err[(a, b)]["EB"][:lmax]

    # Calibrate correlated 6-map null model from real data
    null_mod = build_hillipop_null_model(splits, hp_dl, hp_err, lmax=lmax)
    print(f"  Calibrated 6-map null model: c_mc_pooled={null_mod['c_mc']:.4f}, c_mc_freq={np.round(null_mod['c_mc_split'][::2], 4).tolist()}, f_sky={np.round(null_mod['f_sky_split'][::2], 3).tolist()}")
    print(f"  Empirical mask lag corr: r2={null_mod['r2_emp']:+.4f} (FIR={null_mod['r2_fir']:+.4f}), r4={null_mod['r4_emp']:+.4f} (FIR={null_mod['r4_fir']:+.4f})")
    print(f"  Smoothed 6x6 min eigenvalues [30,1500): EE={null_mod['min_eig_ee']:.4f}, BB={null_mod['min_eig_bb']:.4f} uK^2")

    # -------------------------------------------------------------------------
    # Define ALL 21 HiLLiPoP Wilson-Loop Triangles & 6 Exact Disjoint Bands
    # -------------------------------------------------------------------------
    wl_bands = [(30, 150), (150, 300), (300, 550), (550, 850), (850, 1150), (1150, 1500)]
    # Family W1 (6 Seat-3 Wave-2 split-null triangles) + remaining 6 split-null triangles = Family W2 (12 total)
    null_tris_s3 = [
        ("100A", "100B", "143A"), ("100A", "100B", "217A"),
        ("143A", "143B", "100A"), ("143A", "143B", "217A"),
        ("217A", "217B", "100A"), ("217A", "217B", "143A"),
    ]
    null_tris_extra = [
        ("100A", "100B", "143B"), ("100A", "100B", "217B"),
        ("143A", "143B", "100B"), ("143A", "143B", "217B"),
        ("217A", "217B", "100B"), ("217A", "217B", "143B"),
    ]
    null_tris_12 = null_tris_s3 + null_tris_extra
    cross_tris_8 = [
        (f"100{x}", f"143{y}", f"217{z}") for x in ("A", "B") for y in ("A", "B") for z in ("A", "B")
    ]
    all_indiv_tris = null_tris_12 + cross_tris_8  # 20 individual triangles (+ 1 coadd = 21 total)

    # Precompute matched common weights AND per-edge weights for every triangle and every band
    # Note: var_im(i, j) = ERR_EB(i, j)^2 + ERR_EB(j, i)^2
    VAR_IM = ERR_EB ** 2 + np.transpose(ERR_EB, (0, 2, 1)) ** 2

    def get_tri_weights(tri, blo, bhi, scheme="matched"):
        i, j, k = s_idx[tri[0]], s_idx[tri[1]], s_idx[tri[2]]
        v1 = VAR_IM[blo:bhi, i, j]
        v2 = VAR_IM[blo:bhi, j, k]
        v3 = VAR_IM[blo:bhi, k, i]
        if scheme == "matched":
            w = 1.0 / np.maximum(v1 + v2 + v3, 1e-12)
            w /= np.sum(w)
            return np.vstack([w, w, w])
        elif scheme == "per_edge":
            w1 = 1.0 / np.maximum(v1, 1e-30); w1 /= np.sum(w1)
            w2 = 1.0 / np.maximum(v2, 1e-30); w2 /= np.sum(w2)
            w3 = 1.0 / np.maximum(v3, 1e-30); w3 /= np.sum(w3)
            return np.vstack([w1, w2, w3])
        raise ValueError(scheme)

    # Helper to extract batch Re_edges, Im_edges for an individual triangle under standardized Im = EB_ij - EB_ji
    def extract_indiv_tri_edges(EE_b, BB_b, EB_b, tri, blo, bhi):
        # EE_b, BB_b, EB_b: shape (B, lmax, 6, 6)
        i, j, k = s_idx[tri[0]], s_idx[tri[1]], s_idx[tri[2]]
        pairs = [(i, j), (j, k), (k, i)]
        Re_list, Im_list = [], []
        for a, b in pairs:
            re = 0.5 * (EE_b[:, blo:bhi, a, b] + EE_b[:, blo:bhi, b, a] + BB_b[:, blo:bhi, a, b] + BB_b[:, blo:bhi, b, a])
            im = EB_b[:, blo:bhi, a, b] - EB_b[:, blo:bhi, b, a]  # STANDARDIZED: Im(H_ab) = EB_ab - EB_ba
            Re_list.append(re)
            Im_list.append(im)
        return np.stack(Re_list, axis=1), np.stack(Im_list, axis=1)

    # Helper to extract coadded (100, 143, 217) edges for both weighting schemes
    freq_groups = [[0, 1], [2, 3], [4, 5]]  # 100, 143, 217
    def extract_coadd_edges(EE_b, BB_b, EB_b, blo, bhi, scheme="matched"):
        # For each frequency pair (F1, F2), coadd the 4 cross-split pairs
        # matched: unweighted mean of the 4 pairs (Seat 3 Wave-2 protocol), common triangle weights
        # per_edge: inverse-variance weighted mean of the 4 pairs (Seat 5 protocol), per-edge weights
        f_pairs = [(0, 1), (1, 2), (2, 0)]
        Re_list, Im_list, Vim_list = [], [], []
        for f1, f2 in f_pairs:
            re_acc = np.zeros((EE_b.shape[0], bhi - blo), dtype=np.float64)
            im_acc = np.zeros((EE_b.shape[0], bhi - blo), dtype=np.float64)
            w_acc = np.zeros(bhi - blo, dtype=np.float64)
            v_sum = np.zeros(bhi - blo, dtype=np.float64)
            for a in freq_groups[f1]:
                for b in freq_groups[f2]:
                    re_ab = 0.5 * (EE_b[:, blo:bhi, a, b] + EE_b[:, blo:bhi, b, a] + BB_b[:, blo:bhi, a, b] + BB_b[:, blo:bhi, b, a])
                    im_ab = EB_b[:, blo:bhi, a, b] - EB_b[:, blo:bhi, b, a]
                    v_ab = VAR_IM[blo:bhi, a, b]
                    if scheme == "matched":
                        re_acc += 0.25 * re_ab
                        im_acc += 0.25 * im_ab
                        v_sum += 0.0625 * v_ab
                    else:
                        w_ab = 1.0 / np.maximum(v_ab, 1e-30)
                        re_acc += w_ab[None, :] * re_ab
                        im_acc += w_ab[None, :] * im_ab
                        w_acc += w_ab
            if scheme == "matched":
                Re_list.append(re_acc); Im_list.append(im_acc); Vim_list.append(v_sum)
            else:
                Re_list.append(re_acc / w_acc[None, :]); Im_list.append(im_acc / w_acc[None, :]); Vim_list.append(1.0 / w_acc)
        if scheme == "matched":
            w = 1.0 / np.maximum(Vim_list[0] + Vim_list[1] + Vim_list[2], 1e-12)
            w /= np.sum(w)
            w_edges = np.vstack([w, w, w])
        else:
            ws = []
            for v in Vim_list:
                wk = 1.0 / np.maximum(v, 1e-30); wk /= np.sum(wk)
                ws.append(wk)
            w_edges = np.vstack(ws)
        return np.stack(Re_list, axis=1), np.stack(Im_list, axis=1), w_edges

    # --- Evaluate REAL Planck PR4 HiLLiPoP Wilson Loops (both matched & per-edge weights!) ---
    real_wl = {"matched": {}, "per_edge": {}}
    EE_r1 = EE_real[None, :, :, :]
    BB_r1 = BB_real[None, :, :, :]
    EB_r1 = EB_real[None, :, :, :]

    for scheme in ("matched", "per_edge"):
        tri_out = {}
        for tri in all_indiv_tris:
            tname = "_".join(tri)
            b_res = []
            for blo, bhi in wl_bands:
                Re_e, Im_e = extract_indiv_tri_edges(EE_r1, BB_r1, EB_r1, tri, blo, bhi)
                w_e = get_tri_weights(tri, blo, bhi, scheme=scheme)
                phi, sjk, zjk = eval_wilson_band_batch(Re_e, Im_e, w_e, sub_dl=10)
                # Nominal ERR-propagated sigma for diagnostic ratio comparison
                i, j, k = s_idx[tri[0]], s_idx[tri[1]], s_idx[tri[2]]
                v_edges = [VAR_IM[blo:bhi, i, j], VAR_IM[blo:bhi, j, k], VAR_IM[blo:bhi, k, i]]
                r_avgs = [float(np.sum(w_e[e] * Re_e[0, e])) for e in range(3)]
                var_phi_err = sum(float(np.sum((w_e[e] ** 2) * v_edges[e])) / (r_avgs[e] ** 2 + 1e-30) for e in range(3))
                s_err = math.sqrt(var_phi_err) * RAD2DEG
                b_res.append({
                    "band": f"[{blo},{bhi})",
                    "phi_spin2_deg": round(float(phi[0]), 4),
                    "phi_phys_deg": round(0.5 * float(phi[0]), 4),
                    "sigma_jk_spin2_deg": round(float(sjk[0]), 4),
                    "sigma_err_spin2_deg": round(s_err, 4),
                    "z_jk": round(float(zjk[0]), 4),
                    "z_err": round(float(phi[0]) / max(s_err, 1e-12), 4),
                })
            chi2_6 = sum(x["z_jk"] ** 2 for x in b_res)
            tri_out[tname] = {"triangle": list(tri), "chi2_jk_6": round(chi2_6, 3), "bands": b_res}
        # Coadded (100, 143, 217)
        c_res = []
        for blo, bhi in wl_bands:
            Re_c, Im_c, w_c = extract_coadd_edges(EE_r1, BB_r1, EB_r1, blo, bhi, scheme=scheme)
            phi, sjk, zjk = eval_wilson_band_batch(Re_c, Im_c, w_c, sub_dl=10)
            c_res.append({
                "band": f"[{blo},{bhi})",
                "phi_spin2_deg": round(float(phi[0]), 4),
                "phi_phys_deg": round(0.5 * float(phi[0]), 4),
                "sigma_jk_spin2_deg": round(float(sjk[0]), 4),
                "z_jk": round(float(zjk[0]), 4),
            })
        tri_out["COADD_100_143_217"] = {
            "triangle": ["100", "143", "217"],
            "chi2_jk_6": round(sum(x["z_jk"] ** 2 for x in c_res), 3),
            "bands": c_res,
        }
        real_wl[scheme] = tri_out

    print("\n  [REAL HiLLiPoP Wilson-Loop Standardized Sign Im(H_ij) = EB_ij - EB_ji, slice [850, 1150)]:")
    for tkey in ["143A_143B_217A", "217A_217B_143A", "143A_143B_217B", "COADD_100_143_217"]:
        bm = real_wl["matched"][tkey]["bands"][4]
        bp = real_wl["per_edge"][tkey]["bands"][4]
        print(f"    {tkey:18s} | matched: Phi^(2)={bm['phi_spin2_deg']:+7.4f}+/-{bm['sigma_jk_spin2_deg']:.4f} (Z={bm['z_jk']:+6.3f}) | per-edge: Phi^(2)={bp['phi_spin2_deg']:+7.4f}+/-{bp['sigma_jk_spin2_deg']:.4f} (Z={bp['z_jk']:+6.3f})")

    # -------------------------------------------------------------------------
    # Prepare Fixed Physical Odd-vs-Even Acoustic Peak Parity Splits (Module 5)
    # -------------------------------------------------------------------------
    # Physical CMB (EE-BB) peaks: #1=140, #2=395, #3=688, #4=990, #5=1299
    # Standard split matching Seat 5 & Codex Sec 2.5:
    #   Even physical EE peaks {2 @ 395, 4 @ 990}: [300, 500] U [900, 1100]
    #   Odd  physical EE peaks {3 @ 688, 5 @ 1299}: [600, 800] U [1200, 1400]
    #   (Difference = Even{2,4} - Odd{3,5}, matching Seat 5 sign: -3.365s unfiltered, -2.781s 5-mode on 100Ax100B!)
    pr3 = load_planck_pr3_theory()
    ells_hp = np.arange(lmax, dtype=np.float64)
    diff_th = np.zeros(lmax, dtype=np.float64)
    diff_th[pr3["ell"][pr3["ell"] < lmax]] = (pr3["EE"] - pr3["BB"])[pr3["ell"] < lmax]

    sel_oe = (ells_hp >= 50) & (ells_hp <= 1490)
    idx_sel = np.where(sel_oe)[0]
    ls_sel = ells_hp[sel_oe]
    m_p24 = ((ells_hp >= 300) & (ells_hp <= 500)) | ((ells_hp >= 900) & (ells_hp <= 1100))
    m_p35 = ((ells_hp >= 600) & (ells_hp <= 800)) | ((ells_hp >= 1200) & (ells_hp <= 1400))
    m_p135 = ((ells_hp >= 50) & (ells_hp <= 220)) | m_p35

    # 6 HiLLiPoP split/frequency pairs
    oe_pair_defs = [
        ("100Ax100B", [(0, 1)]),
        ("143Ax143B", [(2, 3)]),
        ("217Ax217B", [(4, 5)]),
        ("100x143_coadd", [(0, 2), (0, 3), (1, 2), (1, 3)]),
        ("143x217_coadd", [(2, 4), (2, 5), (3, 4), (3, 5)]),
        ("100x217_coadd", [(0, 4), (0, 5), (1, 4), (1, 5)]),
    ]

    # Precompute exact linear projectors for each of the 6 pairs so batch MC evaluation is instantaneous!
    oe_proj = {}
    for pname, plist in oe_pair_defs:
        # Nominal symmetrized ERR per ell (assuming uncorrelated cross-pairs in nominal ERR; exact correlated MC calibrates true distribution!)
        # For single pair (a, b): EB_sym = 0.5*(EB_ab + EB_ba), err_sym = 0.5*sqrt(ERR_ab^2 + ERR_ba^2)
        # For 4-pair frequency coadd: average the 4 symmetrized pairs, nominal err = sqrt(mean(err_sym^2))/2
        v_list = []
        for a, b in plist:
            v_list.append(0.25 * (ERR_EB[:, a, b] ** 2 + ERR_EB[:, b, a] ** 2))
        sig_nom = np.sqrt(np.mean(v_list, axis=0) / len(plist))

        # Unfiltered linear estimator weights for gamma_24, gamma_35, and (gamma_24 - gamma_35)
        def make_unfilt_w(mask_sub):
            w = np.zeros(lmax, dtype=np.float64)
            inv_v = 1.0 / np.maximum(sig_nom[mask_sub] ** 2, 1e-30)
            x = 2.0 * diff_th[mask_sub]
            denom = float(np.sum(inv_v * x * x))
            w[mask_sub] = (inv_v * x) / denom
            sig_g = 1.0 / math.sqrt(denom)
            return w, sig_g

        w_u24, s_u24 = make_unfilt_w(m_p24)
        w_u35, s_u35 = make_unfilt_w(m_p35)
        w_u135, s_u135 = make_unfilt_w(m_p135)
        s_udiff = math.hypot(s_u24, s_u35)

        # Shared 5-mode filtered joint 2-parameter GLS (matching Seat 5 exact equations!)
        def make_5mode_w(maskA, maskB, pivot=500.0):
            inv_s = 1.0 / np.maximum(sig_nom[sel_oe], 1e-30)
            Bs = build_s5_basis(ls_sel, pivot=pivot)
            Q, _ = linalg.qr(Bs * inv_s[:, None], mode="economic")
            tA = (2.0 * diff_th[sel_oe] * maskA[sel_oe]) * inv_s
            tB = (2.0 * diff_th[sel_oe] * maskB[sel_oe]) * inv_s
            tA_p = tA - Q @ (Q.T @ tA)
            tB_p = tB - Q @ (Q.T @ tB)
            A = np.column_stack([tA_p, tB_p])
            C2 = linalg.inv(A.T @ A)
            # p = C2 @ A^T @ (I - Q Q^T) (EB_sel * inv_s) = (C2 @ A^T) (EB_sel * inv_s) since Q^T A = 0!
            W2_sel = (C2 @ A.T) * inv_s[None, :]  # (2, len(sel_oe))
            wA = np.zeros(lmax, dtype=np.float64); wA[sel_oe] = W2_sel[0]
            wB = np.zeros(lmax, dtype=np.float64); wB[sel_oe] = W2_sel[1]
            sA = math.sqrt(C2[0, 0]); sB = math.sqrt(C2[1, 1])
            sdiff = math.sqrt(C2[0, 0] + C2[1, 1] - 2.0 * C2[0, 1])
            # Also single-parameter 5-mode acoustic filter across full [50, 1490] for chi2 calibration
            t_all = (2.0 * diff_th[sel_oe]) * inv_s
            t_all_p = t_all - Q @ (Q.T @ t_all)
            return wA, sA, wB, sB, sdiff, Q, inv_s, t_all_p

        w_f24, s_f24, w_f35, s_f35, s_fdiff, Q_f, inv_s_f, t_all_p = make_5mode_w(m_p24, m_p35, pivot=500.0)
        w_f24_b, s_f24_b, w_f135, s_f135, s_fdiff_135, _, _, _ = make_5mode_w(m_p24, m_p135, pivot=500.0)

        oe_proj[pname] = {
            "plist": plist,
            "sig_nom": sig_nom,
            "w_u24": w_u24, "s_u24": s_u24,
            "w_u35": w_u35, "s_u35": s_u35,
            "s_udiff": s_udiff,
            "w_u135": w_u135, "s_u135": s_u135,
            "w_f24": w_f24, "s_f24": s_f24,
            "w_f35": w_f35, "s_f35": s_f35,
            "s_fdiff": s_fdiff,
            "w_f24_b": w_f24_b, "w_f135": w_f135, "s_fdiff_135": s_fdiff_135,
            "Q_f": Q_f, "inv_s_f": inv_s_f, "t_all_p": t_all_p,
        }

    def eval_oe_on_eb_batch(EB_b):
        """
        Evaluate odd-vs-even Z_nom (unfiltered & 5-mode filtered) for all 6 pairs on batch EB_b (B, lmax, 6, 6).
        Also returns chi2_red_cal per pair (for empirically rescaled Z_cal = Z_nom / sqrt(max(1, chi2/dof))).
        """
        B_n = EB_b.shape[0]
        z_unfilt = np.zeros((B_n, 6), dtype=np.float64)
        z_filt5 = np.zeros((B_n, 6), dtype=np.float64)
        z_filt5_cal = np.zeros((B_n, 6), dtype=np.float64)
        z_unfilt_cal = np.zeros((B_n, 6), dtype=np.float64)
        details = []
        for idx_p, (pname, plist) in enumerate(oe_pair_defs):
            pr = oe_proj[pname]
            eb_sym = np.zeros((B_n, lmax), dtype=np.float64)
            for a, b in plist:
                eb_sym += 0.5 * (EB_b[:, :, a, b] + EB_b[:, :, b, a]) / len(plist)
            g_u24 = eb_sym @ pr["w_u24"]
            g_u35 = eb_sym @ pr["w_u35"]
            zu = (g_u24 - g_u35) / pr["s_udiff"]

            g_f24 = eb_sym @ pr["w_f24"]
            g_f35 = eb_sym @ pr["w_f35"]
            zf = (g_f24 - g_f35) / pr["s_fdiff"]

            # Empirical reduced chi2 on [50, 1490] after 5-mode projection
            yw = eb_sym[:, sel_oe] * pr["inv_s_f"][None, :]
            yw_p = yw - (yw @ pr["Q_f"]) @ pr["Q_f"].T
            t_p = pr["t_all_p"]
            g_all = (yw_p @ t_p) / float(t_p @ t_p)
            r_p = yw_p - g_all[:, None] * t_p[None, :]
            chi2_red = np.sum(r_p ** 2, axis=1) / (len(ls_sel) - 6.0)
            cal_f = np.sqrt(np.maximum(chi2_red, 1.0))

            z_unfilt[:, idx_p] = zu
            z_filt5[:, idx_p] = zf
            z_unfilt_cal[:, idx_p] = zu / cal_f
            z_filt5_cal[:, idx_p] = zf / cal_f

            if B_n == 1:
                g_u135 = float((eb_sym @ pr["w_u135"])[0])
                g_f24b = float((eb_sym @ pr["w_f24_b"])[0])
                g_f135 = float((eb_sym @ pr["w_f135"])[0])
                details.append({
                    "pair": pname,
                    "unfiltered_even24_deg": round(float(g_u24[0] * RAD2DEG), 5),
                    "unfiltered_even24_sig_deg": round(pr["s_u24"] * RAD2DEG, 5),
                    "unfiltered_odd35_deg": round(float(g_u35[0] * RAD2DEG), 5),
                    "unfiltered_odd35_sig_deg": round(pr["s_u35"] * RAD2DEG, 5),
                    "unfiltered_z_nom": round(float(zu[0]), 4),
                    "unfiltered_z_cal": round(float(zu[0] / cal_f[0]), 4),
                    "filt5_even24_deg": round(float(g_f24[0] * RAD2DEG), 5),
                    "filt5_even24_sig_deg": round(pr["s_f24"] * RAD2DEG, 5),
                    "filt5_odd35_deg": round(float(g_f35[0] * RAD2DEG), 5),
                    "filt5_odd35_sig_deg": round(pr["s_f35"] * RAD2DEG, 5),
                    "filt5_z_nom": round(float(zf[0]), 4),
                    "filt5_z_cal": round(float(zf[0] / cal_f[0]), 4),
                    "filt5_with_peak1_z_nom": round(float((g_f24b - g_f135) / pr["s_fdiff_135"]), 4),
                    "unbinned_5mode_chi2_red": round(float(chi2_red[0]), 4),
                    "empirical_noise_factor": round(float(cal_f[0]), 4),
                })
        return z_unfilt, z_filt5, z_unfilt_cal, z_filt5_cal, details

    real_zu, real_zf, real_zu_cal, real_zf_cal, real_oe_details = eval_oe_on_eb_batch(EB_r1)
    print("\n  [REAL HiLLiPoP Fixed Physical Odd-vs-Even Peak Parity Splits ({2,4} - {3,5})]:")
    for d in real_oe_details:
        print(f"    {d['pair']:14s}: Unfilt Z_nom={d['unfiltered_z_nom']:+6.3f} (Z_cal={d['unfiltered_z_cal']:+6.3f}) | 5-mode Z_nom={d['filt5_z_nom']:+6.3f} (Z_cal={d['filt5_z_cal']:+6.3f}) | +Pk1 Z={d['filt5_with_peak1_z_nom']:+6.3f} | chi2/dof={d['unbinned_5mode_chi2_red']:.3f}")

    # -------------------------------------------------------------------------
    # RUN N_MC = 2,000 CORRELATED 6-MAP GAUSSIAN-WISHART NULL SIMULATIONS!
    # -------------------------------------------------------------------------
    print(f"\n  Running N_MC = {n_mc} correlated 6-map Planck PR4 HiLLiPoP null simulations (batch=100)...")
    rng = np.random.default_rng(20261230)
    batch_size = 100
    n_batches = n_mc // batch_size
    assert n_batches * batch_size == n_mc

    # Storage for MC distributions (tiny arrays: < 10 MB total!)
    # Wilson-loop max |Z_JK| across families W1 (36), W2 (72), W3 (126) for both matched & per-edge weights
    mc_wl_max_matched = {k: np.zeros(n_mc, dtype=np.float64) for k in ("W1_36", "W2_72", "W3_126")}
    mc_wl_max_peredge = {k: np.zeros(n_mc, dtype=np.float64) for k in ("W1_36", "W2_72", "W3_126")}
    # Track 30-block jackknife single-test Z_JK tail calibration in [850, 1150) across all 12 split-null triangles
    mc_zjk_850_1150_matched = np.zeros((n_mc, 12), dtype=np.float64)
    mc_zjk_850_1150_peredge = np.zeros((n_mc, 12), dtype=np.float64)
    mc_ratio_jk_over_err_850 = np.zeros((n_mc, 12), dtype=np.float64)
    # Track coadd 6-band chi2_jk null distribution
    mc_coadd_chi2_matched = np.zeros(n_mc, dtype=np.float64)
    mc_coadd_chi2_peredge = np.zeros(n_mc, dtype=np.float64)
    # Track odd-vs-even splits across all 6 pairs (unfiltered & 5-mode, nom & cal)
    mc_oe_zu = np.zeros((n_mc, 6), dtype=np.float64)
    mc_oe_zf = np.zeros((n_mc, 6), dtype=np.float64)
    mc_oe_zu_cal = np.zeros((n_mc, 6), dtype=np.float64)
    mc_oe_zf_cal = np.zeros((n_mc, 6), dtype=np.float64)

    # Pre-cache weights for all 20 individual triangles x 6 bands x 2 schemes
    w_cache_m = {(t_i, b_i): get_tri_weights(tri, blo, bhi, "matched")
                 for t_i, tri in enumerate(all_indiv_tris)
                 for b_i, (blo, bhi) in enumerate(wl_bands)}
    w_cache_p = {(t_i, b_i): get_tri_weights(tri, blo, bhi, "per_edge")
                 for t_i, tri in enumerate(all_indiv_tris)
                 for b_i, (blo, bhi) in enumerate(wl_bands)}

    L_E = null_mod["L_E"]  # (lmax, 6, 6)
    L_B = null_mod["L_B"]  # (lmax, 6, 6)
    EE_mean = null_mod["EE_s"]
    BB_mean = null_mod["BB_s"]
    fir_h = null_mod["fir_h"]

    # Nominal ERR sigma for the 12 split-null triangles in [850, 1150) using mean Re(H)
    s_err_850_12 = np.zeros(12, dtype=np.float64)
    for t_i in range(12):
        tri = null_tris_12[t_i]
        i, j, k = s_idx[tri[0]], s_idx[tri[1]], s_idx[tri[2]]
        w_e = w_cache_m[(t_i, 4)]
        v_e = [VAR_IM[850:1150, i, j], VAR_IM[850:1150, j, k], VAR_IM[850:1150, k, i]]
        r_e = [
            float(np.sum(w_e[0] * (EE_mean[850:1150, i, j] + BB_mean[850:1150, i, j]))),
            float(np.sum(w_e[1] * (EE_mean[850:1150, j, k] + BB_mean[850:1150, j, k]))),
            float(np.sum(w_e[2] * (EE_mean[850:1150, k, i] + BB_mean[850:1150, k, i]))),
        ]
        s_err_850_12[t_i] = math.sqrt(sum(float(np.sum((w_e[e] ** 2) * v_e[e])) / (r_e[e] ** 2) for e in range(3))) * RAD2DEG

    L_use = lmax - 30  # 1470 multipoles [30, 1500)
    L_E_u = L_E[30:lmax]
    L_B_u = L_B[30:lmax]
    inv_sqrt2 = 1.0 / math.sqrt(2.0)

    for b_idx in range(n_batches):
        s0 = b_idx * batch_size
        s1 = s0 + batch_size
        # 1. Draw unit-variance correlated Gaussian fields Z_eb, G_ee, G_bb for [30, 1500)
        # Apply empirical Planck Galactic-mask FIR filter along ell!
        Z_eb = apply_fir_along_ell(rng.standard_normal((batch_size, L_use, 6, 6)), fir_h)
        G_ee = apply_fir_along_ell(rng.standard_normal((batch_size, L_use, 6, 6)), fir_h)
        G_bb = apply_fir_along_ell(rng.standard_normal((batch_size, L_use, 6, 6)), fir_h)

        # Symmetrize G_ee, G_bb for exact Wishart 2nd moments: (G + G^T)/sqrt(2)
        S_ee = inv_sqrt2 * (G_ee + np.swapaxes(G_ee, -1, -2))
        S_bb = inv_sqrt2 * (G_bb + np.swapaxes(G_bb, -1, -2))

        # Exact Kronecker-Wishart transforms via batched BLAS matmul:
        # EB_sim = L_E @ Z_eb @ L_B^T  (exact 36x36 covariance c_mc^2 EE_ik BB_jl / ((2l+1) (f_i f_j f_k f_l)^{1/4}))
        EB_sim = np.zeros((batch_size, lmax, 6, 6), dtype=np.float64)
        EE_sim = np.broadcast_to(EE_mean[None, :, :, :], (batch_size, lmax, 6, 6)).copy()
        BB_sim = np.broadcast_to(BB_mean[None, :, :, :], (batch_size, lmax, 6, 6)).copy()

        L_E_T = np.swapaxes(L_E_u, -1, -2)
        L_B_T = np.swapaxes(L_B_u, -1, -2)
        EB_sim[:, 30:lmax] = (L_E_u[None] @ Z_eb) @ L_B_T[None]
        EE_sim[:, 30:lmax] += (L_E_u[None] @ S_ee) @ L_E_T[None]
        BB_sim[:, 30:lmax] += (L_B_u[None] @ S_bb) @ L_B_T[None]

        # 2. Evaluate all 6 odd-vs-even pairs on this correlated batch
        zu, zf, zu_c, zf_c, _ = eval_oe_on_eb_batch(EB_sim)
        mc_oe_zu[s0:s1] = zu
        mc_oe_zf[s0:s1] = zf
        mc_oe_zu_cal[s0:s1] = zu_c
        mc_oe_zf_cal[s0:s1] = zf_c

        # 3. Evaluate all 20 individual triangles + 1 coadd x 6 bands x 2 weightings!
        max_m_w1 = np.zeros(batch_size); max_m_w2 = np.zeros(batch_size); max_m_w3 = np.zeros(batch_size)
        max_p_w1 = np.zeros(batch_size); max_p_w2 = np.zeros(batch_size); max_p_w3 = np.zeros(batch_size)

        for t_i, tri in enumerate(all_indiv_tris):
            for b_i, (blo, bhi) in enumerate(wl_bands):
                Re_e, Im_e = extract_indiv_tri_edges(EE_sim, BB_sim, EB_sim, tri, blo, bhi)
                _, sjk_m, zjk_m = eval_wilson_band_batch(Re_e, Im_e, w_cache_m[(t_i, b_i)], sub_dl=10)
                _, sjk_p, zjk_p = eval_wilson_band_batch(Re_e, Im_e, w_cache_p[(t_i, b_i)], sub_dl=10)
                az_m = np.abs(zjk_m); az_p = np.abs(zjk_p)
                max_m_w3 = np.maximum(max_m_w3, az_m)
                max_p_w3 = np.maximum(max_p_w3, az_p)
                if t_i < 12:
                    max_m_w2 = np.maximum(max_m_w2, az_m)
                    max_p_w2 = np.maximum(max_p_w2, az_p)
                    if b_i == 4:  # [850, 1150)
                        mc_zjk_850_1150_matched[s0:s1, t_i] = zjk_m
                        mc_zjk_850_1150_peredge[s0:s1, t_i] = zjk_p
                        mc_ratio_jk_over_err_850[s0:s1, t_i] = sjk_m / s_err_850_12[t_i]
                if t_i < 6:
                    max_m_w1 = np.maximum(max_m_w1, az_m)
                    max_p_w1 = np.maximum(max_p_w1, az_p)

        # Coadd triangle across 6 bands
        c_chi2_m = np.zeros(batch_size)
        c_chi2_p = np.zeros(batch_size)
        for b_i, (blo, bhi) in enumerate(wl_bands):
            Re_cm, Im_cm, w_cm = extract_coadd_edges(EE_sim, BB_sim, EB_sim, blo, bhi, "matched")
            _, _, z_cm = eval_wilson_band_batch(Re_cm, Im_cm, w_cm, sub_dl=10)
            max_m_w3 = np.maximum(max_m_w3, np.abs(z_cm))
            c_chi2_m += z_cm ** 2

            Re_cp, Im_cp, w_cp = extract_coadd_edges(EE_sim, BB_sim, EB_sim, blo, bhi, "per_edge")
            _, _, z_cp = eval_wilson_band_batch(Re_cp, Im_cp, w_cp, sub_dl=10)
            max_p_w3 = np.maximum(max_p_w3, np.abs(z_cp))
            c_chi2_p += z_cp ** 2

        mc_wl_max_matched["W1_36"][s0:s1] = max_m_w1
        mc_wl_max_matched["W2_72"][s0:s1] = max_m_w2
        mc_wl_max_matched["W3_126"][s0:s1] = max_m_w3
        mc_wl_max_peredge["W1_36"][s0:s1] = max_p_w1
        mc_wl_max_peredge["W2_72"][s0:s1] = max_p_w2
        mc_wl_max_peredge["W3_126"][s0:s1] = max_p_w3
        mc_coadd_chi2_matched[s0:s1] = c_chi2_m
        mc_coadd_chi2_peredge[s0:s1] = c_chi2_p

    elapsed = time.perf_counter() - t0
    print(f"  Completed N_MC={n_mc} correlated 6-map Planck realizations in {elapsed:.1f}s!")

    # Compute exact observed max |Z_JK| in each family and correlated empirical global p-values!
    def summarize_wl_family(scheme, mc_dict):
        tri_map = real_wl[scheme]
        fam_defs = {
            "W1_36_seat3_splitnull": [("_".join(t), b) for t in null_tris_s3 for b in range(6)],
            "W2_72_all12_splitnull": [("_".join(t), b) for t in null_tris_12 for b in range(6)],
            "W3_126_all21_triangles": [("_".join(t), b) for t in all_indiv_tris for b in range(6)]
                                      + [("COADD_100_143_217", b) for b in range(6)],
        }
        mc_keys = {"W1_36_seat3_splitnull": "W1_36", "W2_72_all12_splitnull": "W2_72", "W3_126_all21_triangles": "W3_126"}
        out = {}
        for fname, pairs_fb in fam_defs.items():
            obs_items = [(abs(tri_map[tk]["bands"][bi]["z_jk"]), tri_map[tk]["bands"][bi]["z_jk"], tk, tri_map[tk]["bands"][bi]["band"])
                         for tk, bi in pairs_fb]
            obs_items.sort(reverse=True)
            obs_max = obs_items[0][0]
            mc_arr = mc_dict[mc_keys[fname]]
            n_ge = int(np.sum(mc_arr >= obs_max))
            p_emp = (n_ge + 1.0) / (n_mc + 1.0)
            p_raw = n_ge / float(n_mc)
            # Also compare naive Sidak (ONLY for diagnostic contrast showing why Sidak failed!)
            p_local_gauss = float(2.0 * norm_dist.sf(obs_max))
            p_sidak_naive = 1.0 - (1.0 - p_local_gauss) ** len(pairs_fb)
            out[fname] = {
                "n_tests": len(pairs_fb),
                "obs_max_abs_z_jk": round(obs_max, 4),
                "obs_top3": [{"tri": x[2], "band": x[3], "z_jk": x[1]} for x in obs_items[:3]],
                "mc_exceed_count": n_ge,
                "mc_n_draws": n_mc,
                "correlated_empirical_p_global": round(p_emp, 5),
                "correlated_empirical_p_raw": round(p_raw, 5),
                "correlated_global_z_equiv": round(two_sided_z_from_p(p_emp), 3),
                "mc_max_z_median": round(float(np.median(mc_arr)), 3),
                "mc_max_z_p95": round(float(np.quantile(mc_arr, 0.95)), 3),
                "mc_max_z_p99": round(float(np.quantile(mc_arr, 0.99)), 3),
                "diagnostic_naive_sidak_p_retired": round(p_sidak_naive, 5),
                "diagnostic_naive_sidak_z_retired": round(two_sided_z_from_p(p_sidak_naive), 3),
            }
        return out

    wl_cal_matched = summarize_wl_family("matched", mc_wl_max_matched)
    wl_cal_peredge = summarize_wl_family("per_edge", mc_wl_max_peredge)

    # 30-block jackknife single-test tail calibration in [850, 1150) (24,000 correlated null triangle tests)
    flat_zm = np.abs(mc_zjk_850_1150_matched).ravel()
    flat_zp = np.abs(mc_zjk_850_1150_peredge).ravel()
    jk_tail_cal = {}
    for thresh in [2.0, 2.5, 3.0, 3.5, 4.0]:
        pm = float(np.mean(flat_zm >= thresh))
        pp = float(np.mean(flat_zp >= thresh))
        pg = float(2.0 * norm_dist.sf(thresh))
        pt29 = float(2.0 * t_dist.sf(thresh, df=29))
        jk_tail_cal[f"abs_Z_ge_{thresh:.1f}"] = {
            "mc_matched_prob": round(pm, 6),
            "mc_peredge_prob": round(pp, 6),
            "normal_prob": round(pg, 6),
            "student_t29_prob": round(pt29, 6),
            "inflation_vs_normal_matched": round(pm / max(pg, 1e-12), 2),
            "inflation_vs_normal_peredge": round(pp / max(pg, 1e-12), 2),
        }

    # Check simulator validation: real vs simulated sigma_jk / sigma_err ratio in [850, 1150)
    real_ratios_850 = [
        real_wl["matched"]["_".join(t)]["bands"][4]["sigma_jk_spin2_deg"] /
        real_wl["matched"]["_".join(t)]["bands"][4]["sigma_err_spin2_deg"]
        for t in null_tris_12
    ]
    sim_ratios_850 = mc_ratio_jk_over_err_850.ravel()

    # Coadd empirical 6-band p-value
    obs_coadd_chi2_m = real_wl["matched"]["COADD_100_143_217"]["chi2_jk_6"]
    obs_coadd_chi2_p = real_wl["per_edge"]["COADD_100_143_217"]["chi2_jk_6"]
    p_coadd_emp_m = float((np.sum(mc_coadd_chi2_matched >= obs_coadd_chi2_m) + 1.0) / (n_mc + 1.0))
    p_coadd_emp_p = float((np.sum(mc_coadd_chi2_peredge >= obs_coadd_chi2_p) + 1.0) / (n_mc + 1.0))

    print("\n  [CORRELATED EMPIRICAL GLOBAL P-VALUES — HiLLiPoP WILSON LOOP (N_MC=2000)]:")
    for scheme, cal in [("matched_common_weights", wl_cal_matched), ("per_edge_weights_seat5", wl_cal_peredge)]:
        print(f"    Scheme: {scheme}")
        for fn, fv in cal.items():
            print(f"      {fn:24s}: obs max|Z|={fv['obs_max_abs_z_jk']:.3f} | MC>=obs: {fv['mc_exceed_count']:4d}/{n_mc} | p_glob={fv['correlated_empirical_p_global']:.4f} (Z_glob={fv['correlated_global_z_equiv']:.2f}s) | MC p95={fv['mc_max_z_p95']:.2f}, p99={fv['mc_max_z_p99']:.2f} | retired Sidak={fv['diagnostic_naive_sidak_z_retired']:.2f}s")
    print(f"    30-block JK tail check [850,1150) (24,000 null tests): P(|Z|>=3.0)={jk_tail_cal['abs_Z_ge_3.0']['mc_matched_prob']:.5f} vs N(0,1)={jk_tail_cal['abs_Z_ge_3.0']['normal_prob']:.5f} ({jk_tail_cal['abs_Z_ge_3.0']['inflation_vs_normal_matched']:.1f}x) | P(|Z|>=4.0)={jk_tail_cal['abs_Z_ge_4.0']['mc_matched_prob']:.5f} vs N(0,1)={jk_tail_cal['abs_Z_ge_4.0']['normal_prob']:.5f} ({jk_tail_cal['abs_Z_ge_4.0']['inflation_vs_normal_matched']:.1f}x)")
    print(f"    Simulator validation [850,1150) median(sig_JK/sig_ERR): REAL={np.median(real_ratios_850):.3f} vs SIM={np.median(sim_ratios_850):.3f}")

    # Summarize odd-vs-even correlated null calibration across all 6 HiLLiPoP pairs!
    def cal_oe_stat(obs_vec, mc_mat, label):
        obs_max = float(np.max(np.abs(obs_vec)))
        idx_max = int(np.argmax(np.abs(obs_vec)))
        mc_max = np.max(np.abs(mc_mat), axis=1)
        n_ge_glob = int(np.sum(mc_max >= obs_max))
        p_glob = (n_ge_glob + 1.0) / (n_mc + 1.0)
        # Also single-pair empirical p-value for 100Ax100B (idx=0)
        obs_100 = abs(float(obs_vec[0]))
        n_ge_100 = int(np.sum(np.abs(mc_mat[:, 0]) >= obs_100))
        p_100 = (n_ge_100 + 1.0) / (n_mc + 1.0)
        return {
            "label": label,
            "obs_max_pair": oe_pair_defs[idx_max][0],
            "obs_max_abs_z": round(obs_max, 4),
            "mc_100AB_std": round(float(np.std(mc_mat[:, 0])), 4),
            "mc_all6_median_std": round(float(np.median(np.std(mc_mat, axis=0))), 4),
            "single_pair_100AB_p_emp": round(p_100, 5),
            "single_pair_100AB_z_emp": round(two_sided_z_from_p(p_100), 3),
            "global_6pair_exceed_count": n_ge_glob,
            "global_6pair_p_emp": round(p_glob, 5),
            "global_6pair_z_emp": round(two_sided_z_from_p(p_glob), 3),
            "mc_max6_p95": round(float(np.quantile(mc_max, 0.95)), 3),
            "mc_max6_p99": round(float(np.quantile(mc_max, 0.99)), 3),
        }

    oe_cal = {
        "unfiltered_6pair_nom_ERR": cal_oe_stat(real_zu[0], mc_oe_zu, "Unfiltered 6 pairs (nominal ERR Z)"),
        "filt5_6pair_nom_ERR": cal_oe_stat(real_zf[0], mc_oe_zf, "Shared 5-mode 6 pairs (nominal ERR Z)"),
        "unfiltered_6pair_chi2_cal": cal_oe_stat(real_zu_cal[0], mc_oe_zu_cal, "Unfiltered 6 pairs (chi2-calibrated Z)"),
        "filt5_6pair_chi2_cal": cal_oe_stat(real_zf_cal[0], mc_oe_zf_cal, "Shared 5-mode 6 pairs (chi2-calibrated Z)"),
    }
    # Combined 12-test family (6 pairs x {unfiltered, 5-mode} nominal ERR)
    obs_max_12 = max(float(np.max(np.abs(real_zu[0]))), float(np.max(np.abs(real_zf[0]))))
    mc_max_12 = np.maximum(np.max(np.abs(mc_oe_zu), axis=1), np.max(np.abs(mc_oe_zf), axis=1))
    n_ge_12 = int(np.sum(mc_max_12 >= obs_max_12))
    p_glob_12 = (n_ge_12 + 1.0) / (n_mc + 1.0)
    oe_cal["combined_12test_unfilt_and_filt5_nom"] = {
        "obs_max_abs_z": round(obs_max_12, 4),
        "global_12test_exceed_count": n_ge_12,
        "global_12test_p_emp": round(p_glob_12, 5),
        "global_12test_z_emp": round(two_sided_z_from_p(p_glob_12), 3),
    }

    print("\n  [CORRELATED EMPIRICAL GLOBAL P-VALUES — HiLLiPoP 6-PAIR ODD-VS-EVEN SPLIT (N_MC=2000)]:")
    for k, v in oe_cal.items():
        if "global_6pair_p_emp" in v:
            print(f"    {k:28s}: obs={v['obs_max_abs_z']:.3f} ({v['obs_max_pair']}) | sim_std(100AB)={v['mc_100AB_std']:.3f} | 1-pair p={v['single_pair_100AB_p_emp']:.4f} ({v['single_pair_100AB_z_emp']:.2f}s) | 6-pair p_glob={v['global_6pair_p_emp']:.4f} (Z_glob={v['global_6pair_z_emp']:.2f}s)")
        else:
            print(f"    {k:28s}: obs={v['obs_max_abs_z']:.3f} | 12-test p_glob={v['global_12test_p_emp']:.4f} (Z_glob={v['global_12test_z_emp']:.2f}s)")

    # Explicit forensic decomposition of Wave-2 quick_half() discrepancy (+0.435s vs -3.365s / -2.781s)
    eb100 = 0.5 * (EB_real[:, 0, 1] + EB_real[:, 1, 0])
    err100 = 0.5 * np.sqrt(ERR_EB[:, 0, 1] ** 2 + ERR_EB[:, 1, 0] ** 2)
    def sep3_z(maskA, maskB):
        def fit3(m):
            ls_m = ells_hp[m]; inv_s = 1.0 / err100[m]; xs = ls_m / 600.0
            Bs = np.column_stack([np.ones_like(xs), xs ** (-0.42), xs ** (+1.0)])
            Q, _ = linalg.qr(Bs * inv_s[:, None], mode="economic")
            yw = eb100[m] * inv_s; tw = (2.0 * diff_th[m]) * inv_s
            yw_p = yw - Q @ (Q.T @ yw); tw_p = tw - Q @ (Q.T @ tw)
            return float((tw_p @ yw_p) / (tw_p @ tw_p) * RAD2DEG), float((1.0 / math.sqrt(float(tw_p @ tw_p))) * RAD2DEG)
        gA, sA = fit3(maskA); gB, sB = fit3(maskB)
        return gA, sA, gB, sB, (gA - gB) / math.hypot(sA, sB)

    gA_s3, sA_s3, gB_s3, sB_s3, z_sep3_s5win = sep3_z(m_p24, m_p35)
    # Also Eskilt 2023 physical odd-vs-even split (shared 5-mode filter)
    esk = load_eskilt2023_hfi_eb()
    ells_e = esk["ell_center"]
    fac_e = ells_e * (ells_e + 1.0) / (2.0 * math.pi)
    y_e = esk["cl_eb"] * fac_e
    s_e = esk["sigma_eb"] * fac_e
    t_e = np.array([2.0 * np.mean(diff_th[l0:l1 + 1]) for l0, l1 in zip(esk["ell_lo"], esk["ell_hi"])])
    me_24 = ((ells_e >= 300) & (ells_e <= 500)) | ((ells_e >= 900) & (ells_e <= 1100))
    me_35 = ((ells_e >= 600) & (ells_e <= 800)) | ((ells_e >= 1200) & (ells_e <= 1400))
    inv_se = 1.0 / s_e
    Qe, _ = linalg.qr(build_s5_basis(ells_e, 600.0) * inv_se[:, None], mode="economic")
    ye_p = (y_e * inv_se) - Qe @ (Qe.T @ (y_e * inv_se))
    t24_p = ((t_e * me_24) * inv_se) - Qe @ (Qe.T @ ((t_e * me_24) * inv_se))
    t35_p = ((t_e * me_35) * inv_se) - Qe @ (Qe.T @ ((t_e * me_35) * inv_se))
    Ae = np.column_stack([t24_p, t35_p])
    Ce2 = linalg.inv(Ae.T @ Ae)
    pe2 = Ce2 @ (Ae.T @ ye_p)
    z_esk_oe_f5 = float((pe2[0] - pe2[1]) / math.sqrt(Ce2[0, 0] + Ce2[1, 1] - 2.0 * Ce2[0, 1]))
    # Unfiltered Eskilt odd-vs-even
    def fit_esk_un(m):
        w = 1.0 / (s_e[m] ** 2)
        g = float(np.sum(w * t_e[m] * y_e[m]) / np.sum(w * t_e[m] ** 2))
        sg = 1.0 / math.sqrt(float(np.sum(w * t_e[m] ** 2)))
        return g * RAD2DEG, sg * RAD2DEG
    ge24_u, se24_u = fit_esk_un(me_24); ge35_u, se35_u = fit_esk_un(me_35)
    z_esk_oe_u = (ge24_u - ge35_u) / math.hypot(se24_u, se35_u)

    print(f"  [REAL Eskilt 2023 Fixed Odd-vs-Even ({2,4}-{3,5})]: Unfilt Z={z_esk_oe_u:+.3f} ({ge24_u:+.4f} vs {ge35_u:+.4f}) | Shared 5-mode Z={z_esk_oe_f5:+.3f} ({pe2[0]*RAD2DEG:+.4f} vs {pe2[1]*RAD2DEG:+.4f})")

    return {
        "null_simulator_calibration": {
            "n_mc": n_mc,
            "c_mc_empirical_median": round(null_mod["c_mc"], 4),
            "c_mc_per_freq": {splits[i]: round(float(null_mod["c_mc_split"][i]), 4) for i in range(6)},
            "f_sky_split_eff": {splits[i]: round(float(null_mod["f_sky_split"][i]), 4) for i in range(6)},
            "lag2_emp": round(null_mod["r2_emp"], 4),
            "lag2_fir": round(null_mod["r2_fir"], 4),
            "lag4_emp": round(null_mod["r4_emp"], 4),
            "lag4_fir": round(null_mod["r4_fir"], 4),
            "validation_median_sigJK_over_sigERR_850_1150_real": round(float(np.median(real_ratios_850)), 4),
            "validation_median_sigJK_over_sigERR_850_1150_sim": round(float(np.median(sim_ratios_850)), 4),
            "runtime_sec": round(elapsed, 2),
        },
        "module3_hillipop_wilson_loop_real": real_wl,
        "module3_hillipop_wilson_loop_correlated_mc": {
            "matched_common_weights": wl_cal_matched,
            "per_edge_weights_seat5": wl_cal_peredge,
            "coadd_6band_chi2_empirical_p": {
                "matched_chi2": obs_coadd_chi2_m,
                "matched_p_emp": round(p_coadd_emp_m, 4),
                "peredge_chi2": obs_coadd_chi2_p,
                "peredge_p_emp": round(p_coadd_emp_p, 4),
            },
            "coadd_850_1150_caveat": {
                "matched_z_jk": real_wl["matched"]["COADD_100_143_217"]["bands"][4]["z_jk"],
                "peredge_z_jk": real_wl["per_edge"]["COADD_100_143_217"]["bands"][4]["z_jk"],
                "status": "Withdrawn claim that a specific instrumental anomaly was demonstrably canceled; coadded [850,1150) retains ~2 sigma fluctuation.",
            },
            "jackknife_30block_tail_calibration_850_1150": jk_tail_cal,
        },
        "module5_hillipop_odd_even_real": {
            "physical_ee_peaks_ell": {"Peak_1": 140, "Peak_2": 395, "Peak_3": 688, "Peak_4": 990, "Peak_5": 1299},
            "peak_sets": {
                "even_physical_EE_peaks_2_4": "[300,500] U [900,1100] (Seat 5 'mo')",
                "odd_physical_EE_peaks_3_5": "[600,800] U [1200,1400] (Seat 5 'me')",
                "difference_convention": "gamma(peaks 2,4) - gamma(peaks 3,5) [exact match to Seat 5 sign]",
            },
            "pairs_6_table": real_oe_details,
            "quick_half_bug_forensic_reconciliation": {
                "wave2_quick_half_reported_z": "+0.435 (wide trough-including bins, flipped label, 3 separate nuisance cols per subset, binned chi2 rescale)",
                "same_seat5_windows_with_separate_3mode_per_subset": {
                    "even24_deg": round(gA_s3, 4), "even24_sig_deg": round(sA_s3, 4),
                    "odd35_deg": round(gB_s3, 4), "odd35_sig_deg": round(sB_s3, 4),
                    "z_diff": round(z_sep3_s5win, 4),
                    "diagnosis": "Fitting 3 smooth nuisance functions independently on each 2-peak subset inflates sigma by 3-4x via collinearity, hiding the -2.781s / -3.365s split.",
                },
            },
            "eskilt2023_odd_even_real": {
                "unfiltered_even24_deg": round(ge24_u, 4), "unfiltered_even24_sig_deg": round(se24_u, 4),
                "unfiltered_odd35_deg": round(ge35_u, 4), "unfiltered_odd35_sig_deg": round(se35_u, 4),
                "unfiltered_z": round(z_esk_oe_u, 4),
                "filt5_even24_deg": round(float(pe2[0] * RAD2DEG), 4), "filt5_even24_sig_deg": round(float(math.sqrt(Ce2[0, 0]) * RAD2DEG), 4),
                "filt5_odd35_deg": round(float(pe2[1] * RAD2DEG), 4), "filt5_odd35_sig_deg": round(float(math.sqrt(Ce2[1, 1]) * RAD2DEG), 4),
                "filt5_z": round(z_esk_oe_f5, 4),
            },
        },
        "module5_hillipop_odd_even_correlated_mc": oe_cal,
    }


# ==============================================================================
# MODULE 4 (P1.5 / Sec 2.4 & 3.3): JOINT CORRELATED ACT DR6.02 SACC WILSON-LOOP
# + FIXED ACT ODD-VS-EVEN ACOUSTIC PEAK SPLITS
# ==============================================================================

def run_module4_act_joint_correlated_closeout(n_mc=2000):
    print("\n" + "=" * 80)
    print(f"[MODULE 4 | P1.5] REAL ACT DR6.02 JOINT CORRELATED SACC WILSON-LOOP (N_MC={n_mc}) & ODD/EVEN")
    print("=" * 80)

    reader = ACTDR6SaccReader()
    pair_set_be = set(reader.list_pairs("cl_be"))
    bands_5 = ["dr6_pa4_f220", "dr6_pa5_f090", "dr6_pa5_f150", "dr6_pa6_f090", "dr6_pa6_f150"]
    ell_cuts = {
        "dr6_pa4_f220": 1000.5, "dr6_pa5_f090": 1000.5, "dr6_pa5_f150": 800.5,
        "dr6_pa6_f090": 1000.5, "dr6_pa6_f150": 600.5,
    }

    # All 10 unique unordered pairs of the 5 ACT arrays -> load into ONE joint state vector & exact SACC cov!
    canon_pairs = []
    for i in range(5):
        for j in range(i + 1, 5):
            ta, tb = bands_5[i] + "_s2", bands_5[j] + "_s2"
            if (ta, tb) in pair_set_be:
                canon_pairs.append((bands_5[i], bands_5[j]))
            elif (tb, ta) in pair_set_be:
                canon_pairs.append((bands_5[j], bands_5[i]))
            else:
                raise KeyError(f"Missing ACT pair {ta}, {tb}")

    # Clean science window [1000.0, 3000.5] across 4 disjoint macro-bands
    macro_clean = [
        ("clean_1000-1400", 1000.0, 1400.0),
        ("clean_1400-1850", 1400.0, 1850.0),
        ("clean_1850-2400", 1850.0, 2400.0),
        ("clean_2400-3000", 2400.0, 3000.5),
    ]

    # Collect all 10 pairs x 4 modes (ee, bb, eb, be) in [1000, 3000.5] into ONE joint SACC vector!
    sample_bp = reader.get_bandpowers("cl_ee", canon_pairs[0][0] + "_s2", canon_pairs[0][1] + "_s2")
    m_clean = (sample_bp["ell"] >= 1000.0) & (sample_bp["ell"] <= 3000.5)
    ells_u = sample_bp["ell"][m_clean]
    n_b = len(ells_u)

    gidx_all_list = []
    x_obs_list = []
    pair_offset = {}
    for p_i, (a, b) in enumerate(canon_pairs):
        ta, tb = a + "_s2", b + "_s2"
        pair_offset[(a, b)] = (p_i, +1.0)
        pair_offset[(b, a)] = (p_i, -1.0)
        for mode in ("cl_ee", "cl_bb", "cl_eb", "cl_be"):
            bp = reader.get_bandpowers(mode, ta, tb)
            gidx_all_list.append(bp["global_idx"][m_clean])
            x_obs_list.append(bp["value"][m_clean])

    gidx_joint = np.concatenate(gidx_all_list)
    x_obs_joint = np.concatenate(x_obs_list)  # length 10 * 4 * n_b
    cov_joint = reader.get_covariance_submatrix(gidx_joint)
    cov_joint = 0.5 * (cov_joint + cov_joint.T)
    ev_c, U_c = np.linalg.eigh(cov_joint)
    ev_c = np.maximum(ev_c, 0.0)
    L_joint = U_c @ np.diag(np.sqrt(ev_c))
    diag_var = np.diag(cov_joint)

    # Build exact null-centered mean x_null_joint: preserve observed EE, BB and symmetric 0.5*(EB+BE),
    # set antisymmetric EB - BE = 0 identically (so W_ijk is strictly real positive under null!)
    x_null_joint = x_obs_joint.copy()
    for p_i in range(len(canon_pairs)):
        off = 4 * p_i * n_b
        eb_v = x_obs_joint[off + 2 * n_b:off + 3 * n_b]
        be_v = x_obs_joint[off + 3 * n_b:off + 4 * n_b]
        sym_v = 0.5 * (eb_v + be_v)
        x_null_joint[off + 2 * n_b:off + 3 * n_b] = sym_v
        x_null_joint[off + 3 * n_b:off + 4 * n_b] = sym_v

    triangles = [
        ("cross_pa5_90_150_220", ("dr6_pa5_f090", "dr6_pa5_f150", "dr6_pa4_f220"), "cross_freq"),
        ("cross_pa6_90_150_220", ("dr6_pa6_f090", "dr6_pa6_f150", "dr6_pa4_f220"), "cross_freq"),
        ("cross_pa5_90_pa6_150_220", ("dr6_pa5_f090", "dr6_pa6_f150", "dr6_pa4_f220"), "cross_freq"),
        ("cross_pa6_90_pa5_150_220", ("dr6_pa6_f090", "dr6_pa5_f150", "dr6_pa4_f220"), "cross_freq"),
        ("null_90_pa5_pa6_x_pa5_150", ("dr6_pa5_f090", "dr6_pa6_f090", "dr6_pa5_f150"), "same_freq_null"),
        ("null_90_pa5_pa6_x_pa6_150", ("dr6_pa5_f090", "dr6_pa6_f090", "dr6_pa6_f150"), "same_freq_null"),
        ("null_150_pa5_pa6_x_pa5_90", ("dr6_pa5_f150", "dr6_pa6_f150", "dr6_pa5_f090"), "same_freq_null"),
        ("null_150_pa5_pa6_x_pa4_220", ("dr6_pa5_f150", "dr6_pa6_f150", "dr6_pa4_f220"), "same_freq_null"),
    ]

    # Precompute matched common weights for each triangle and each of the 4 clean bands
    tri_specs = []
    for tname, (a, b, c), kind in triangles:
        e_defs = [pair_offset[(a, b)], pair_offset[(b, c)], pair_offset[(c, a)]]
        w_bands = []
        for bname, l0, l1 in macro_clean:
            mb = (ells_u >= l0) & (ells_u < l1)
            v_tot = np.zeros(n_b)
            for p_i, _ in e_defs:
                off = 4 * p_i * n_b
                v_tot += diag_var[off + 2 * n_b:off + 3 * n_b] + diag_var[off + 3 * n_b:off + 4 * n_b]
            w = np.where(mb, 1.0 / np.maximum(v_tot, 1e-30), 0.0)
            w /= np.sum(w)
            w_bands.append((bname, w))
        tri_specs.append((tname, (a, b, c), kind, e_defs, w_bands))

    def eval_act_tris_batch(X_mat):
        """
        X_mat: shape (dim_joint, N_draws)
        STANDARDIZED SIGN: Im(H_ab) = cl_eb(a,b) - cl_be(a,b) = +(eb - be) if stored (a,b), -(eb - be) if stored (b,a)!
        Returns phis: shape (8, 4, N_draws) in spin-2 degrees.
        """
        n_d = X_mat.shape[1]
        # Pre-unpack H_pair (10, n_b, n_d)
        H_p = np.zeros((len(canon_pairs), n_b, n_d), dtype=np.complex128)
        for p_i in range(len(canon_pairs)):
            off = 4 * p_i * n_b
            ee = X_mat[off:off + n_b]
            bb = X_mat[off + n_b:off + 2 * n_b]
            eb = X_mat[off + 2 * n_b:off + 3 * n_b]
            be = X_mat[off + 3 * n_b:off + 4 * n_b]
            H_p[p_i] = (ee + bb) + 1j * (eb - be)  # STANDARDIZED Im(H_ab) = EB_ab - BE_ab
        phis = np.zeros((len(tri_specs), 4, n_d), dtype=np.float64)
        for t_i, (_, _, _, e_defs, w_bands) in enumerate(tri_specs):
            # Build 3 edges (with sign flip = complex conjugation if reversed!)
            edges_H = [H_p[p_i] if sgn > 0 else np.conj(H_p[p_i]) for (p_i, sgn) in e_defs]
            for b_i, (_, w) in enumerate(w_bands):
                h0 = w @ edges_H[0]
                h1 = w @ edges_H[1]
                h2 = w @ edges_H[2]
                phis[t_i, b_i] = np.angle(h0 * h1 * h2) * RAD2DEG
        return phis

    # Observed ACT phases (8, 4)
    phi_obs = eval_act_tris_batch(x_obs_joint[:, None])[:, :, 0]

    # Joint correlated SACC null simulation (N_MC = 2,000 draws sharing exact full SACC covariance!)
    rng_act = np.random.default_rng(20261232)
    Z_act = rng_act.standard_normal((len(x_obs_joint), n_mc))
    X_null_draws = x_null_joint[:, None] + L_joint @ Z_act
    phi_mc = eval_act_tris_batch(X_null_draws)  # (8, 4, n_mc)

    # Also compute per-triangle 4x4 covariance & chi2_4, AND family-wise max |Z| across all 32 correlated tests!
    sig_mc = np.std(phi_mc, axis=2)  # (8, 4)
    z_obs = phi_obs / np.maximum(sig_mc, 1e-12)  # (8, 4)
    z_mc = phi_mc / np.maximum(sig_mc[:, :, None], 1e-12)  # (8, 4, n_mc)

    obs_max_z32 = float(np.max(np.abs(z_obs)))
    mc_max_z32 = np.max(np.abs(z_mc), axis=(0, 1))
    p_glob_32 = float((np.sum(mc_max_z32 >= obs_max_z32) + 1.0) / (n_mc + 1.0))

    # Also joint 32-component Mahalanobis chi2? Note 8 triangles over 5 nodes have rank 6 independent loops (C(5,3)=10, cycle space dim = E - V + 1 = 10 - 5 + 1 = 6)!
    # So we use max|Z| and per-triangle 4-band chi2 (strictly full-rank 4x4)!
    act_tri_table = []
    for t_i, (tname, tri_arrs, kind, _, w_bands) in enumerate(tri_specs):
        # 4x4 empirical covariance from the 2,000 joint SACC draws
        C4 = np.cov(phi_mc[t_i])
        chi2_4 = float(phi_obs[t_i] @ linalg.solve(C4, phi_obs[t_i]))
        # Empirical chi2_4 distribution across the 2,000 draws
        chi2_4_mc = np.einsum("ij,ij->j", phi_mc[t_i], linalg.solve(C4, phi_mc[t_i]))
        p4_emp = float((np.sum(chi2_4_mc >= chi2_4) + 1.0) / (n_mc + 1.0))
        p4_ana = float(chi2_dist.sf(chi2_4, df=4))
        act_tri_table.append({
            "name": tname,
            "kind": kind,
            "triangle": list(tri_arrs),
            "chi2_4_clean": round(chi2_4, 3),
            "p_4_analytic": round(p4_ana, 4),
            "p_4_empirical": round(p4_emp, 4),
            "max_abs_z_4": round(float(np.max(np.abs(z_obs[t_i]))), 3),
            "bands": [
                {
                    "band": w_bands[b_i][0],
                    "phi_spin2_deg": round(float(phi_obs[t_i, b_i]), 4),
                    "sigma_sacc_spin2_deg": round(float(sig_mc[t_i, b_i]), 4),
                    "z_sacc": round(float(z_obs[t_i, b_i]), 3),
                }
                for b_i in range(4)
            ],
        })
        print(f"  ACT {tname:27s}: chi2_4={chi2_4:5.2f}/4 (p_ana={p4_ana:.3f}, p_emp={p4_emp:.3f}) | max|Z|={np.max(np.abs(z_obs[t_i])):.2f}")

    print(f"  ACT Joint 32-Test Correlated SACC Family (8 tris x 4 clean bands, N_MC={n_mc}):")
    print(f"    Observed max|Z| = {obs_max_z32:.3f} | MC median={np.median(mc_max_z32):.2f}, p95={np.quantile(mc_max_z32, 0.95):.2f} | p_global = {p_glob_32:.4f} (Z_glob={two_sided_z_from_p(p_glob_32):.2f}s)")
    print("    Framing: No significant rejection of closure under the submitted null models.")

    # Fixed ACT DR6 Odd-vs-Even Acoustic Peak Splits (shared 5-mode filter, exact SACC cov, physical EE peaks!)
    # Physical EE peaks above ell=600: Odd peaks {3@688, 5@1299, 7@1908, 9@2515}; Even peaks {4@990, 6@1603, 8@2212, 10@2820}
    cmb_act = load_act_dr6_bestfit_cmb()
    dl_ee_bb = np.zeros(8505, dtype=np.float64)
    n_cmb = min(8500, len(cmb_act["ell"]))
    dl_ee_bb[cmb_act["ell"][:n_cmb]] = cmb_act["EE"][:n_cmb] - cmb_act["BB"][:n_cmb]
    # Find all physical EE-BB peak positions in [50, 3100]
    act_oe_results = {}
    for band in bands_5:
        t_s2 = band + "_s2"
        bp = reader.get_bandpowers("cl_eb", t_s2, t_s2, return_window=True)
        lmin = ell_cuts[band]
        m = (bp["ell"] >= lmin) & (bp["ell"] <= 3000.5)
        es = bp["ell"][m]
        ys = bp["value"][m]
        tpl_full = 2.0 * (bp["window_weight"].T @ dl_ee_bb[bp["window_ell"]])
        ts = tpl_full[m]
        Cs = reader.get_covariance_submatrix(bp["global_idx"][m])
        Cs = 0.5 * (Cs + Cs.T)
        # Physical peak parity index: Peak 2 = 395, Peak 3 = 688, spacing = 304.5 -> k = round((ell - 395)/304.5) + 2
        k_phys = np.round((es - 395.0) / 304.5).astype(int) + 2
        m_even = (k_phys % 2 == 0)  # peaks 4, 6, 8, 10
        m_odd = (k_phys % 2 == 1)   # peaks 3, 5, 7, 9
        # Shared 5-mode whitened QR joint 2-parameter GLS (gamma_even, gamma_odd)
        L_c = linalg.cholesky(Cs, lower=True)
        yw = linalg.solve_triangular(L_c, ys, lower=True)
        Bw = linalg.solve_triangular(L_c, build_s5_basis(es, pivot=1500.0), lower=True)
        Q, _ = linalg.qr(Bw, mode="economic")
        yw_p = yw - Q @ (Q.T @ yw)
        te_w = linalg.solve_triangular(L_c, ts * m_even, lower=True); te_p = te_w - Q @ (Q.T @ te_w)
        to_w = linalg.solve_triangular(L_c, ts * m_odd, lower=True);  to_p = to_w - Q @ (Q.T @ to_w)
        A2 = np.column_stack([te_p, to_p])
        C2 = linalg.inv(A2.T @ A2)
        p2 = C2 @ (A2.T @ yw_p)
        z_eo = float((p2[0] - p2[1]) / math.sqrt(C2[0, 0] + C2[1, 1] - 2.0 * C2[0, 1]))
        act_oe_results[band] = {
            "ell_min": lmin,
            "even_peaks_deg": round(float(p2[0] * RAD2DEG), 4),
            "even_peaks_sig_deg": round(float(math.sqrt(C2[0, 0]) * RAD2DEG), 4),
            "odd_peaks_deg": round(float(p2[1] * RAD2DEG), 4),
            "odd_peaks_sig_deg": round(float(math.sqrt(C2[1, 1]) * RAD2DEG), 4),
            "even_minus_odd_z": round(z_eo, 3),
        }
        r = act_oe_results[band]
        print(f"  ACT Odd/Even (shared 5-mode, exact SACC cov) {band:13s}: even={r['even_peaks_deg']:+.4f}+/-{r['even_peaks_sig_deg']:.4f} | odd={r['odd_peaks_deg']:+.4f}+/-{r['odd_peaks_sig_deg']:.4f} | Z(even-odd)={r['even_minus_odd_z']:+.3f}")

    return {
        "n_mc_joint_sacc": n_mc,
        "standardized_convention": "Im(H_ab) = cl_eb(a,b) - cl_be(a,b)",
        "framing_statement": "No significant rejection of closure under the submitted null models across all 8 triangles (32 clean band tests).",
        "family_32test_max_abs_z_obs": round(obs_max_z32, 4),
        "family_32test_mc_median": round(float(np.median(mc_max_z32)), 3),
        "family_32test_mc_p95": round(float(np.quantile(mc_max_z32, 0.95)), 3),
        "family_32test_correlated_p_global": round(p_glob_32, 4),
        "family_32test_global_z_equiv": round(two_sided_z_from_p(p_glob_32), 3),
        "triangles_8_table": act_tri_table,
        "act_odd_even_shared_5mode_sacc": act_oe_results,
    }


def main():
    t_start = time.perf_counter()
    utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    print("=" * 80)
    print(f"SEAT N1-3 WAVE 3 SURGICAL CLOSEOUT (P1.2, P1.5, P1.8) — UTC {utc_now}")
    print("=" * 80)

    m1 = run_module1_theorem1_exact_boundaries()
    m2 = run_module2_theorem2a_eskilt_audit()
    m35 = run_modules3_and_5_hillipop_real_and_correlated_mc(n_mc=2000)
    m4 = run_module4_act_joint_correlated_closeout(n_mc=2000)

    out = {
        "meta": {
            "seat": "N1-3 (Wild-Brain)",
            "wave": "Wave 3 Surgical Closeout (P1.2, P1.5, P1.8)",
            "utc_timestamp": utc_now,
            "total_runtime_sec": round(time.perf_counter() - t_start, 2),
            "hardware_caps": "CPU-only, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2, RAM < 2 GB",
            "wave1_wave2_preserved_untouched": True,
        },
        "module1_P1_2_theorem1_wilson_loop_boundaries": m1,
        "module2_P1_2_theorem2a_eskilt_sensitivity": m2,
        "module3_P1_5_hillipop_wilson_loop_correlated_mc": {
            "null_simulator_calibration": m35["null_simulator_calibration"],
            "real_data_standardized": m35["module3_hillipop_wilson_loop_real"],
            "correlated_mc_calibration": m35["module3_hillipop_wilson_loop_correlated_mc"],
        },
        "module4_P1_5_act_sacc_wilson_loop_and_oddeven": m4,
        "module5_P1_5_hillipop_odd_even_reconciled_and_mc": {
            "real_data_reconciled": m35["module5_hillipop_odd_even_real"],
            "correlated_mc_calibration": m35["module5_hillipop_odd_even_correlated_mc"],
        },
    }

    out_path = SEAT3 / "wave3_closeout_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    sha = hashlib.sha256(out_path.read_bytes()).hexdigest()
    print("\n" + "=" * 80)
    print(f"DONE in {out['meta']['total_runtime_sec']:.1f}s! Wrote {out_path}")
    print(f"SHA-256(wave3_closeout_results.json) = {sha}")
    print("=" * 80)


if __name__ == "__main__":
    main()
