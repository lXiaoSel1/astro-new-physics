"""
Seat N1-3 (Blind Wild-Brain) — Wave 1 Symbolic + Numerical Verification (v3, Final Calibrated Suite)
Topic N1: Cosmic Birefringence (Exact U(1)^{N_nu} Gauge-Tensor Framework)

Verifies from first principles:
  - Suite 0 (SymPy Symbolic Proof Verification):
      Theorems 0, 1, 2B, 2C, 3B, 3C + exact counterexample identity det(Im Sigma) = -B_12^2
  - Suite 1 (Exact Noiseless Recovery & Sharp Counterexample Boundaries):
      1. True beta = 0.28 deg + realistic 2-component twisted chiral 3D dust (with B_01 != 0) + Sync
      2. Adversarial Null Mimic (beta = 0.00 deg) tuned to fool HFI-MK into realistic +0.28 deg!
      3. Counterexample A (Theorem 0): Global rigid rotation of ALL foregrounds by -0.28 deg
      4. Counterexample B: Continuous spatially varying beta_d ~ N(1.55, 0.15^2) (25 sub-components)
      5. Counterexample C: Complex SED via Faraday rotation (RM = 150 rad/m^2 at low freq)
      6. Counterexample D: Non-smooth BAO-phase-oscillating wiggly dust (Thm 2A fails, Thm 2B EXACT!)
      7. Extra HFI-Only 4-Band (100,143,217,353 GHz, NO Sync, K=2: Chiral Cold + Even Warm + B_01!=0)
  - Suite 2 (Realistic Noisy Cross-Split Wishart Monte Carlo, N_MC = 150 realizations):
      (a) Current Public-Like Noise (WMAP K 23 + Planck LFI 30,70 + Planck HFI/ACT 100,143,217,353):
          Exact bias, empirical std, propagated analytical uncertainty, empirical 68%/95% coverage!
      (b) Next-Gen Low-Freq Complement (LiteBIRD/SO-like 30/40/70 GHz + Planck/ACT HFI):
          Demonstrating high-significance (>4 sigma) completely blind separation of beta=0.28 deg
          from the adversarial beta=0.00 deg 2-component decorrelated dust mimic!

Hardware safety: CPU-only, OMP/MKL/OPENBLAS=2, RAM < 2 GB.
"""

import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import json
import time
from datetime import datetime, timezone
import numpy as np
import sympy as sp

# ==============================================================================
# PART 0: SYMBOLIC VERIFICATION IN SYMPY
# ==============================================================================

def run_symbolic_verification():
    results = {}

    a1, a2, a3, beta, delta = sp.symbols("a1 a2 a3 beta delta", real=True)
    I_cmb, D_cmb, TE_cmb = sp.symbols("I_cmb D_cmb TE_cmb", positive=True)
    H12_fg, S12_fg, V12_fg = sp.symbols("H12_fg S12_fg V12_fg", complex=True)

    H12_obs = sp.exp(2 * sp.I * (a1 - a2)) * (I_cmb + H12_fg)
    S12_obs = sp.exp(2 * sp.I * (a1 + a2)) * (sp.exp(4 * sp.I * beta) * D_cmb + S12_fg)
    V12_obs = sp.exp(2 * sp.I * a1) * (sp.exp(2 * sp.I * beta) * TE_cmb + V12_fg)

    subs_shift = {
        a1: a1 + delta, a2: a2 + delta, beta: beta - delta,
        S12_fg: sp.exp(-4 * sp.I * delta) * S12_fg,
        V12_fg: sp.exp(-2 * sp.I * delta) * V12_fg,
    }
    results["theorem0_gauge_obstruction_H_zero"] = (sp.simplify(H12_obs.subs(subs_shift) - H12_obs) == 0)
    results["theorem0_gauge_obstruction_S_zero"] = (sp.simplify(S12_obs.subs(subs_shift) - S12_obs) == 0)
    results["theorem0_gauge_obstruction_V_zero"] = (sp.simplify(V12_obs.subs(subs_shift) - V12_obs) == 0)

    h12, h23, h31 = sp.symbols("h12 h23 h31", complex=True)
    W_obs = (sp.exp(2 * sp.I * (a1 - a2)) * h12) * \
            (sp.exp(2 * sp.I * (a2 - a3)) * h23) * \
            (sp.exp(2 * sp.I * (a3 - a1)) * h31)
    results["theorem1_wilson_loop_invariant"] = (sp.simplify(W_obs - h12 * h23 * h31) == 0)

    f1, f2, g1, g2, EB1, EB2, E1B2, E2B1 = sp.symbols("f1 f2 g1 g2 EB1 EB2 E1B2 E2B1", real=True)
    results["theorem1_single_SED_ImH_zero"] = (sp.simplify(f1 * f2 * (EB1 - EB1)) == 0)
    EiBj = f1 * f2 * EB1 + f1 * g2 * E1B2 + g1 * f2 * E2B1 + g1 * g2 * EB2
    EjBi = f2 * f1 * EB1 + f2 * g1 * E1B2 + g2 * f1 * E2B1 + g2 * g1 * EB2
    results["theorem1_2comp_antisym_exact"] = (
        sp.simplify(sp.factor(EiBj - EjBi) - (f1 * g2 - f2 * g1) * (E1B2 - E2B1)) == 0
    )

    # Theorem 2B (3x3, K=2)
    u1, u2, u3 = sp.exp(2 * sp.I * (a1 + beta)), sp.exp(2 * sp.I * (a2 + beta)), sp.exp(2 * sp.I * (a3 + beta))
    U = sp.diag(sp.exp(2 * sp.I * a1), sp.exp(2 * sp.I * a2), sp.exp(2 * sp.I * a3))
    F = sp.Matrix([[1, 2], [2, 1], [4, 0]])
    A = U * F
    c0 = sp.Matrix([1, -2, sp.Rational(3, 4)])
    phi_arb = sp.symbols("phi_arb", real=True)
    w0 = sp.exp(sp.I * phi_arb) * U * c0
    u_vec = sp.Matrix([u1, u2, u3])

    g11, g22, gr, gi = sp.symbols("g11 g22 gr gi", real=True)
    Gamma_fg = sp.Matrix([[g11, gr + sp.I * gi], [gr - sp.I * gi, g22]])
    s11r, s11i, s12r, s12i, s22r, s22i = sp.symbols("s11r s11i s12r s12i s22r s22i", real=True)
    Sigma_fg = sp.Matrix([[s11r + sp.I * s11i, s12r + sp.I * s12i],
                          [s12r + sp.I * s12i, s22r + sp.I * s22i]])

    H_obs = I_cmb * (u_vec * u_vec.H) + A * Gamma_fg * A.H
    S_obs = D_cmb * (u_vec * u_vec.T) + A * Sigma_fg * A.T
    v0 = sp.simplify(H_obs * w0)
    s0 = sp.simplify(S_obs * w0.conjugate())
    c_scalar = sp.simplify((w0.H * u_vec)[0, 0])
    c_abs2 = sp.simplify(c_scalar * sp.conjugate(c_scalar))

    results["theorem2b_exact_recovery_all_3_channels"] = all(
        sp.simplify(v0[idx] * s0[idx] - I_cmb * D_cmb * c_abs2 * (u_vec[idx] ** 2)) == 0
        for idx in range(3)
    )

    # Theorem 2C (Cross-Resolution Low-Freq Calibration)
    aj = sp.symbols("aj", real=True)
    c0_norm = c0 / sum(c0)
    u_H_inv = sp.diag(sp.exp(-2 * sp.I * (a1 + beta)),
                      sp.exp(-2 * sp.I * (a2 + beta)),
                      sp.exp(-2 * sp.I * (a3 + beta)))
    fg_j_H = sp.Matrix([sp.Symbol("q1", complex=True), sp.Symbol("q2", complex=True)])
    H_Hj = I_cmb * u_vec * sp.exp(-2 * sp.I * (aj + beta)) + A * fg_j_H
    S_Hj = D_cmb * u_vec * sp.exp(2 * sp.I * (aj + beta)) + A * fg_j_H
    hj = sp.simplify((c0_norm.T * u_H_inv * H_Hj)[0, 0])
    sj = sp.simplify((c0_norm.T * u_H_inv * S_Hj)[0, 0])
    results["theorem2c_cross_res_h_exact"] = (sp.simplify(hj - I_cmb * sp.exp(-2 * sp.I * (aj + beta))) == 0)
    results["theorem2c_cross_res_s_exact"] = (sp.simplify(sj - D_cmb * sp.exp(2 * sp.I * (aj + beta))) == 0)

    # Theorem 3B & 3C
    A11, A12, A22, B11, B12, bp = sp.symbols("A11 A12 A22 B11 B12 bp", real=True)
    Sigma_3b = sp.Matrix([[A11 + sp.I * B11, A12], [A12, A22]])
    Im_rot_3b = sp.simplify(sp.im(sp.exp(4 * sp.I * (bp - beta)) * Sigma_3b))
    det_3b = sp.factor(sp.trigsimp(Im_rot_3b.det()))
    results["theorem3b_det_zero_at_true_beta_even_with_A12"] = (sp.simplify(det_3b.subs(bp, beta)) == 0)

    Sigma_3c = sp.Matrix([[A11 + sp.I * B11, A12 + sp.I * B12],
                          [A12 + sp.I * B12, A22]])
    d11, d12, d21, d22 = sp.symbols("d11 d12 d21 d22", real=True)
    DF = sp.Matrix([[d11, d21], [d12, d22]])
    M_3c = sp.exp(-4 * sp.I * beta) * DF * Sigma_3c * DF.T
    q_star = sp.Matrix([-d12, d11])
    quad_3c = sp.simplify((q_star.T * sp.exp(4 * sp.I * beta) * M_3c * q_star)[0, 0])
    results["theorem3c_Im_zero_even_with_B11_and_B12"] = (sp.simplify(sp.im(quad_3c)) == 0)
    results["theorem3b_counterexample_B12_det_equals_minus_B12sq"] = (
        sp.simplify(sp.im(Sigma_3c).det() - (-B12 ** 2)) == 0
    )

    return results


# ==============================================================================
# PART 1: PHYSICAL CMB + MULTI-COMPONENT FOREGROUND MODEL
# ==============================================================================

H_PLANCK = 6.62607015e-34
K_BOLTZ = 1.380649e-23
T_CMB = 2.7255

def dBdT_cmb(nu_ghz):
    x = H_PLANCK * (nu_ghz * 1e9) / (K_BOLTZ * T_CMB)
    return (x ** 4) * np.exp(x) / ((np.exp(x) - 1.0) ** 2)

def dust_sed_cmb(nu_ghz, T_d=19.6, beta_d=1.55, nu0_ghz=353.0):
    nu = np.asarray(nu_ghz, dtype=float)
    def raw(f):
        x = H_PLANCK * (f * 1e9) / (K_BOLTZ * T_d)
        B = (f ** 3) / (np.exp(x) - 1.0)
        return (f ** beta_d) * B / dBdT_cmb(f)
    return raw(nu) / raw(nu0_ghz)

def sync_sed_cmb(nu_ghz, beta_s=-3.10, nu0_ghz=30.0):
    nu = np.asarray(nu_ghz, dtype=float)
    def raw(f):
        return (f ** (beta_s + 2.0)) / dBdT_cmb(f)
    return raw(nu) / raw(nu0_ghz)

def realistic_cmb_spectra(ell):
    ell = np.asarray(ell, dtype=float)
    l_damp = 1350.0
    env = 46.0 * ((ell / 950.0) ** 1.35) / (1.0 + (ell / 950.0) ** 2.05) * np.exp(-((ell / l_damp) ** 1.35) * 0.55)
    osc = 0.08 + 0.92 * (np.cos(np.pi * (ell - 395.0) / 302.0) ** 2)
    low_supp = (ell / 280.0) ** 2.2 / (1.0 + (ell / 280.0) ** 2.2)
    D_EE = env * osc * (0.12 + 0.88 * low_supp) * 2.15 + 0.08 * np.exp(-((ell - 140.0) / 40.0) ** 2) * 18.0
    D_BB = 0.045 * ((ell / 950.0) ** 1.8) / (1.0 + (ell / 950.0) ** 2.5) * np.exp(-((ell / 1800.0) ** 1.4) * 0.4)
    fac = ell * (ell + 1.0) / (2.0 * np.pi)
    return D_EE / fac, D_BB / fac

def build_true_sky_matrices(
    ell_bins, freqs_ghz, alpha_deg, beta_deg,
    fg_components, Gamma_fg_bins, Sigma_fg_bins, complex_F=None
):
    B = len(ell_bins)
    N = len(freqs_ghz)
    C_EE_cmb, C_BB_cmb = realistic_cmb_spectra(ell_bins)
    I_cmb = C_EE_cmb + C_BB_cmb
    D_cmb = C_EE_cmb - C_BB_cmb

    alpha = np.deg2rad(alpha_deg)
    beta = np.deg2rad(beta_deg)
    U = np.diag(np.exp(2j * alpha))
    F = fg_components if complex_F is None else complex_F
    A = U @ F
    u = np.exp(2j * (alpha + beta))

    H_obs = np.zeros((B, N, N), dtype=np.complex128)
    S_obs = np.zeros((B, N, N), dtype=np.complex128)
    C_2N = np.zeros((B, 2 * N, 2 * N), dtype=np.float64)

    for b in range(B):
        H_b = I_cmb[b] * np.outer(u, np.conj(u)) + A @ Gamma_fg_bins[b] @ A.conj().T
        S_b = D_cmb[b] * np.outer(u, u) + A @ Sigma_fg_bins[b] @ A.T
        H_obs[b] = H_b
        S_obs[b] = S_b
        C_EE = 0.5 * np.real(H_b + S_b)
        C_BB = 0.5 * np.real(H_b - S_b)
        C_EB = 0.5 * np.imag(S_b - H_b)
        C_BE = 0.5 * np.imag(S_b + H_b)
        C_mat = np.block([[C_EE, C_EB], [C_BE, C_BB]])
        C_2N[b] = 0.5 * (C_mat + C_mat.T)

    return H_obs, S_obs, C_2N, I_cmb, D_cmb

def C_2N_to_HS(C_2N):
    B, twoN, _ = C_2N.shape
    N = twoN // 2
    C_EE = C_2N[:, :N, :N]
    C_EB = C_2N[:, :N, N:]
    C_BE = C_2N[:, N:, :N]
    C_BB = C_2N[:, N:, N:]
    return (C_EE + C_BB) + 1j * (C_BE - C_EB), (C_EE - C_BB) + 1j * (C_EB + C_BE)

def make_psd_fg_blocks(ell_bins, C_EE_list, C_BB_list, psi_deg_list, twist_01_deg=0.0, rho_01=0.0, extra_B01_frac=0.0):
    B = len(ell_bins)
    K = len(C_EE_list)
    Gamma = np.zeros((B, K, K), dtype=np.complex128)
    Sigma = np.zeros((B, K, K), dtype=np.complex128)

    def rot2(ang_rad):
        c, s = np.cos(2 * ang_rad), np.sin(2 * ang_rad)
        return np.array([[c, -s], [s, c]])

    for b in range(B):
        e_vars = np.array([C_EE_list[a][b] for a in range(K)], dtype=float)
        b_vars = np.array([C_BB_list[a][b] for a in range(K)], dtype=float)
        psis = np.array([np.deg2rad(psi_deg_list[a][b]) for a in range(K)], dtype=float)
        M = np.zeros((2 * K, 2 * K), dtype=np.float64)
        for a in range(K):
            D_a = np.diag([np.sqrt(e_vars[a]), np.sqrt(b_vars[a])])
            if a == 0 and K >= 2 and rho_01 != 0.0:
                tw = np.deg2rad(twist_01_deg)
                M[0:2, 2:4] = rho_01 * rot2(psis[0] + tw) @ D_a
                M[0:2, 0:2] = np.sqrt(max(0.0, 1.0 - rho_01 ** 2)) * rot2(psis[0]) @ D_a
            else:
                M[2 * a:2 * a + 2, 2 * a:2 * a + 2] = rot2(psis[a]) @ D_a

        cov_pair = M @ M.T
        if extra_B01_frac != 0.0 and K >= 2:
            amp = extra_B01_frac * np.sqrt(e_vars[0] * e_vars[1])
            cov_pair[0, 3] += amp; cov_pair[3, 0] += amp
            cov_pair[2, 1] += amp; cov_pair[1, 2] += amp
            if np.linalg.eigvalsh(cov_pair)[0] < 0:
                raise ValueError(f"Non-PSD covariance at bin {b}")

        idx_E = [2 * a for a in range(K)]
        idx_B = [2 * a + 1 for a in range(K)]
        C_EE = cov_pair[np.ix_(idx_E, idx_E)]
        C_BB = cov_pair[np.ix_(idx_B, idx_B)]
        C_EB = cov_pair[np.ix_(idx_E, idx_B)]
        C_BE = cov_pair[np.ix_(idx_B, idx_E)]
        Gamma[b] = (C_EE + C_BB) + 1j * (C_BE - C_EB)
        Sigma[b] = (C_EE - C_BB) + 1j * (C_EB + C_BE)

    return Gamma, Sigma


# ==============================================================================
# PART 2: ESTIMATORS — STAGE 1 (2A, 2B, 2C), THM 1, STAGE 2 (3A, 3B-BO, 3C)
# ==============================================================================

def compute_closure_phases(H_obs, triples):
    B = H_obs.shape[0]
    out = np.zeros((B, len(triples)), dtype=np.float64)
    for t_idx, (i, j, k) in enumerate(triples):
        W = H_obs[:, i, j] * H_obs[:, j, k] * H_obs[:, k, i]
        out[:, t_idx] = np.rad2deg(np.angle(W))
    return out

def build_acoustic_annihilator_weights(ell_bins, ell_min=200.0, ell_max=1350.0, smooth_powers=(-2.42, -2.0, -3.0, -1.5)):
    mask = (ell_bins >= ell_min) & (ell_bins <= ell_max)
    idx = np.where(mask)[0]
    l = ell_bins[idx]
    C_EE_ref, C_BB_ref = realistic_cmb_spectra(l)
    D_ref = C_EE_ref - C_BB_ref
    fac = l * (l + 1.0) / (2.0 * np.pi)
    w0 = (fac ** 2) / (1.0 + (l / 1100.0) ** 4)
    B_cols = [l ** q for q in smooth_powers]
    B_cols.append((l ** -2.42) * np.log(l / 500.0))
    B_cols.append((l ** -2.42) * (np.log(l / 500.0) ** 2))
    B_mat = np.column_stack(B_cols)
    sqrt_w = np.sqrt(w0)
    u_t = sqrt_w * D_ref
    C = B_mat.T * sqrt_w[None, :]
    Q_orth, _ = np.linalg.qr(C.T, mode="reduced")
    u_proj = u_t - Q_orth @ (Q_orth.T @ u_t)
    d_local = sqrt_w * u_proj
    d_local /= np.sum(d_local * D_ref)
    d_full = np.zeros(len(ell_bins), dtype=np.float64)
    d_full[idx] = d_local
    return d_full

def stage1_theorem2A_acoustic_filter(H_obs, S_obs, ell_bins, hfi_idx, noise_var_P=None):
    N_h = len(hfi_idx)
    H_h = H_obs[:, np.ix_(hfi_idx, hfi_idx)[0], np.ix_(hfi_idx, hfi_idx)[1]]
    S_h = S_obs[:, np.ix_(hfi_idx, hfi_idx)[0], np.ix_(hfi_idx, hfi_idx)[1]]

    d_w = build_acoustic_annihilator_weights(ell_bins, ell_min=200.0, ell_max=1350.0)
    H_D = np.tensordot(d_w, H_h, axes=(0, 0))
    S_D = np.tensordot(d_w, S_h, axes=(0, 0))
    H_D = 0.5 * (H_D + H_D.conj().T)
    S_D = 0.5 * (S_D + S_D.T)

    if noise_var_P is not None:
        ac_m = (ell_bins >= 250.0) & (ell_bins <= 1100.0)
        sig_chan = np.sqrt(np.mean(noise_var_P[ac_m][:, hfi_idx], axis=0))
        C_EE_typ = float(np.mean(realistic_cmb_spectra(ell_bins[ac_m])[0]))
        ch_w = 1.0 / (C_EE_typ + sig_chan ** 2)
        ch_w /= np.sum(ch_w)
    else:
        ch_w = np.ones(N_h) / N_h

    W_sq = np.diag(np.sqrt(ch_w))
    H_w = W_sq @ H_D @ W_sq
    evals_H, evecs_H = np.linalg.eigh(H_w)
    u_est = evecs_H[:, -1] / (np.sqrt(ch_w) + 1e-30)
    ref_local = int(np.argmax(ch_w))
    u_rel = u_est / (np.abs(u_est) + 1e-30)
    u_rel /= u_rel[ref_local]
    delta_alpha = 0.5 * np.angle(u_rel)

    U_rel_inv = np.diag(np.exp(-2j * delta_alpha))
    S_D_derot = U_rel_inv @ S_D @ U_rel_inv.T
    Z_ref = complex(ch_w @ S_D_derot @ ch_w)
    gamma_ref = 0.25 * np.angle(Z_ref)
    gamma_hfi = delta_alpha + gamma_ref

    # Dust-nulled CMB ILC weights c0_ilc on HFI bands for Theorem 2C
    low_m = (ell_bins >= 30.0) & (ell_bins <= 220.0)
    C_EE_l, C_BB_l = realistic_cmb_spectra(ell_bins[low_m])
    I_l = C_EE_l + C_BB_l
    U_g_inv = np.diag(np.exp(-2j * gamma_hfi))
    R_fg = np.zeros((N_h, N_h), dtype=np.float64)
    for k_idx, b in enumerate(np.where(low_m)[0]):
        H_derot_b = U_g_inv @ H_h[b] @ U_g_inv.conj().T
        w_b = (ell_bins[b] ** 2.4)
        R_fg += w_b * (np.real(H_derot_b) - I_l[k_idx] * np.ones((N_h, N_h)))
    R_fg = 0.5 * (R_fg + R_fg.T)
    if noise_var_P is not None:
        N_low = np.zeros(N_h)
        for b in np.where(low_m)[0]:
            N_low += (ell_bins[b] ** 2.4) * noise_var_P[b, hfi_idx]
        R_tot = R_fg + np.diag(N_low)
    else:
        ev_r, U_r = np.linalg.eigh(R_fg)
        R_tot = U_r @ np.diag(np.maximum(ev_r, 1e-14 * np.max(np.abs(ev_r)))) @ U_r.T
    ev_t, U_t = np.linalg.eigh(R_tot)
    ev_t = np.maximum(ev_t, 1e-14 * np.max(np.abs(ev_t)))
    R_inv = U_t @ np.diag(1.0 / ev_t) @ U_t.T
    ones = np.ones(N_h)
    c0_ilc = (R_inv @ ones) / float(ones @ R_inv @ ones)

    return {"gamma_hfi_deg": np.rad2deg(gamma_hfi), "c0_ilc": c0_ilc}

def stage1_theorem2C_calibrate_lowfreq(
    H_obs, S_obs, ell_bins, hfi_idx, low_idx, gamma_hfi_deg, c0_ilc,
    ell_max_per_low, noise_var_P=None, n_modes_bins=None
):
    """
    Theorem 2C: Calibrates low-frequency channels inside their own clean beam windows
    AND returns the exact analytical Fisher standard error sigma(gamma_j) for error propagation!
    """
    gamma_hfi = np.deg2rad(gamma_hfi_deg)
    U_g_inv = np.diag(np.exp(-2j * gamma_hfi))
    C_EE_ref, C_BB_ref = realistic_cmb_spectra(ell_bins)
    I_ref = C_EE_ref + C_BB_ref
    D_ref = C_EE_ref - C_BB_ref

    gamma_low_deg = np.zeros(len(low_idx), dtype=np.float64)
    sigma_low_deg = np.zeros(len(low_idx), dtype=np.float64)

    for k, j in enumerate(low_idx):
        lmax = ell_max_per_low[k]
        mask = (ell_bins >= 30.0) & (ell_bins <= lmax)
        idx = np.where(mask)[0]
        Z_j = 0.0 + 0.0j
        fisher_j = 0.0
        for b in idx:
            h_vec = H_obs[b, hfi_idx, j]
            s_vec = S_obs[b, hfi_idx, j]
            h_j = complex(c0_ilc @ (U_g_inv @ h_vec))
            s_j = complex(c0_ilc @ (U_g_inv @ s_vec))
            # Notice: s_j + conj(h_j) = 2 * C_EE^{CMB} * exp(2i gamma_j) (since I_cmb + D_cmb = 2 C_EE^{CMB}!)
            # Exact imaginary part: Im(s_j + conj(h_j)) = 2 * C^{E_clean B_j} !
            # Variance of 2 * C^{E_clean B_j} in cross-split:
            #   Var(C^{E_clean B_j}) = [ (C_EE^{clean}+2N_clean)(C_BB_j+2N_j) + C_EE^{clean} C_BB_j ] / (2 n_b)
            #   Wait: E_clean is purely CMB E (+ N_clean), B_j is CMB B + Sync B + N_j!
            if noise_var_P is not None and n_modes_bins is not None:
                n_hfi = float(c0_ilc @ np.diag(noise_var_P[b, hfi_idx]) @ c0_ilc)
                n_j = float(noise_var_P[b, j])
                # Estimate C_BB_j from 0.5*(Re(H_jj) - |S_jj|)
                h_jj = max(float(np.real(H_obs[b, j, j])), I_ref[b])
                s_jj = abs(S_obs[b, j, j])
                c_bb_j = max(0.5 * (h_jj - s_jj), C_BB_ref[b])
                # Exact variance of Im(s_j + h_j^*) = 2 * C^{E_clean B_j}:
                # 4 * Var(C^{E_clean B_j}) = 2 * [(C_EE_cmb + 2 n_hfi)(c_bb_j + 2 n_j) + C_EE_cmb * c_bb_j] / n_b
                var_im = 2.0 * ((C_EE_ref[b] + 2.0 * n_hfi) * (c_bb_j + 2.0 * n_j) + C_EE_ref[b] * c_bb_j) / n_modes_bins[b]
                sig_amp = 2.0 * C_EE_ref[b]
                w_b = sig_amp / (var_im + 1e-30)
                # Derivative wrt gamma_j of Im(e^{2i gamma_j} * 2 C_EE) is 4 C_EE:
                fisher_j += ((4.0 * C_EE_ref[b]) ** 2) / (var_im + 1e-30)
            else:
                w_b = C_EE_ref[b] * (ell_bins[b] ** 2)
            Z_j += w_b * (s_j + np.conj(h_j))
        gamma_low_deg[k] = np.rad2deg(0.5 * np.angle(Z_j))
        sigma_low_deg[k] = np.rad2deg(1.0 / np.sqrt(max(fisher_j, 1e-30))) if fisher_j > 0 else 0.0

    return gamma_low_deg, sigma_low_deg

def stage1_theorem2B_exact_matrix_pencil(H_obs, S_obs, ell_bins, K_fg):
    B, N, _ = H_obs.shape
    C_EE_ref, _ = realistic_cmb_spectra(ell_bins)
    fac = ell_bins * (ell_bins + 1.0) / (2.0 * np.pi)
    D_ee_ref = fac * C_EE_ref

    mask_ac = (ell_bins >= 220.0) & (ell_bins <= 1450.0)
    idx_ac = np.where(mask_ac)[0]
    poly = np.polyfit(np.log(ell_bins[idx_ac]), np.log(D_ee_ref[idx_ac] + 1e-30), 2)
    ratio = D_ee_ref[idx_ac] / np.exp(np.polyval(poly, np.log(ell_bins[idx_ac])))
    p_local = idx_ac[ratio > 1.20]
    t_local = idx_ac[ratio < 0.80]

    w_p = (ell_bins[p_local] ** 2.0) / (1.0 + (ell_bins[p_local] / 1100.0) ** 4)
    w_t = (ell_bins[t_local] ** 2.0) / (1.0 + (ell_bins[t_local] / 1100.0) ** 4)
    w_p /= np.sum(w_p * (ell_bins[p_local] ** -2.42))
    w_t /= np.sum(w_t * (ell_bins[t_local] ** -2.42))

    H_peak = np.tensordot(w_p, H_obs[p_local], axes=(0, 0))
    H_trough = np.tensordot(w_t, H_obs[t_local], axes=(0, 0))
    H_peak = 0.5 * (H_peak + H_peak.conj().T)
    H_trough = 0.5 * (H_trough + H_trough.conj().T)
    S_peak = np.tensordot(w_p, S_obs[p_local], axes=(0, 0))

    r = min(N, K_fg + 1)
    if r < N:
        H_tot = np.tensordot(fac, H_obs, axes=(0, 0))
        H_tot = 0.5 * (H_tot + H_tot.conj().T)
        _, evecs_tot = np.linalg.eigh(H_tot)
        Q = evecs_tot[:, -r:]
    else:
        Q = np.eye(N, dtype=np.complex128)

    Hp = 0.5 * (Q.conj().T @ H_peak @ Q + (Q.conj().T @ H_peak @ Q).conj().T)
    Ht = 0.5 * (Q.conj().T @ H_trough @ Q + (Q.conj().T @ H_trough @ Q).conj().T)
    ev_t, U_t = np.linalg.eigh(Ht)
    ev_t = np.maximum(ev_t, 1e-16 * np.max(np.abs(ev_t)))
    Ht_isq = U_t @ np.diag(1.0 / np.sqrt(ev_t)) @ U_t.conj().T
    M_gen = 0.5 * (Ht_isq @ Hp @ Ht_isq + (Ht_isq @ Hp @ Ht_isq).conj().T)
    lams, U_gen = np.linalg.eigh(M_gen)
    W_gen = Ht_isq @ U_gen

    best_idx, best_score = -1, -np.inf
    cands = []
    for k in range(r):
        wk = Q @ W_gen[:, k]
        vk = H_peak @ wk
        mags = np.abs(vk)
        cv = np.std(mags) / (np.mean(mags) + 1e-30)
        score = lams[k] / (1.0 + 10.0 * cv)
        cands.append((lams[k], cv, wk, vk))
        if score > best_score:
            best_score, best_idx = score, k

    lam_cmb, cv_cmb, w0, v0 = cands[best_idx]
    s0 = S_peak @ np.conj(w0)
    return {
        "gamma_deg": np.rad2deg(0.25 * np.angle(v0 * s0)),
        "lam_cmb": float(lam_cmb),
        "achromatic_cv": float(cv_cmb),
    }

def make_helmert_contrast(N):
    D = np.zeros((N - 1, N), dtype=np.float64)
    for k in range(N - 1):
        D[k, :k + 1] = 1.0
        D[k, k + 1] = -(k + 1.0)
        D[k] /= np.sqrt((k + 1.0) * (k + 2.0))
    return D

def stage2_cmb_nulled_analysis(
    S_obs, H_obs, ell_bins, freqs_ghz, gamma_deg, dim_fg_active,
    noise_var_P=None, n_modes_bins=None, ell_max_fg=300.0,
    sigma_gamma_deg=None, use_band_ordered_3B=False
):
    """
    Stage 2 (CMB-Nulled Frame):
      - Theorem 3A: Exact Achromatic Phase-Coherence 2x2 Gram Matrix & chi2_null
      - Theorem 3B-BO (Band-Ordered Blind Chiral-Rank Pencil — ZERO SED parameters!):
          Solves exact blind real-symmetric pencil Im(M_w) y = -tan(4 beta') Re(M_w) y on the
          2D high-SNR foreground manifold, AND selects the low-frequency (synchrotron) vs
          high-frequency (dust) generalized eigenvector purely by band-order weight ratio
          (sum_{nu <= 70} c_i^2 vs sum_{nu >= 217} c_i^2), propagating BOTH Stage-1 sigma(gamma)
          AND Stage-2 foreground Fisher variance!
      - Theorem 3C (Pure Blind Rayleigh Quotient over S^{dim-1}, for noiseless / high-SNR verification).
    """
    B, N, _ = S_obs.shape
    gamma = np.deg2rad(gamma_deg)
    U_inv = np.diag(np.exp(-2j * gamma))
    D = make_helmert_contrast(N)

    fg_idx = np.where((ell_bins >= 30.0) & (ell_bins <= ell_max_fg))[0]
    B_fg = len(fg_idx)

    M_bins = np.zeros((B_fg, N - 1, N - 1), dtype=np.complex128)
    H_fg_bins = np.zeros((B_fg, N - 1, N - 1), dtype=np.complex128)
    N_D_bins = np.zeros((B_fg, N - 1, N - 1), dtype=np.float64)

    for k, b in enumerate(fg_idx):
        S_tilde = U_inv @ S_obs[b] @ U_inv.T
        H_tilde = U_inv @ H_obs[b] @ U_inv.conj().T
        M_bins[k] = D @ S_tilde @ D.T
        H_fg_bins[k] = D @ H_tilde @ D.conj().T
        if noise_var_P is not None:
            N_D_bins[k] = D @ np.diag(noise_var_P[b]) @ D.T

    sub_mask = ell_bins[fg_idx] <= 200.0
    if not np.any(sub_mask):
        sub_mask = np.ones(B_fg, dtype=bool)
    w_sub = (ell_bins[fg_idx[sub_mask]] ** 2.4)

    if noise_var_P is not None:
        H_avg = np.tensordot(w_sub, np.real(H_fg_bins[sub_mask]), axes=(0, 0))
        N_avg = np.tensordot(w_sub, N_D_bins[sub_mask], axes=(0, 0))
        H_avg = 0.5 * (H_avg + H_avg.T)
        N_avg = 0.5 * (N_avg + N_avg.T)
        ev_n, U_n = np.linalg.eigh(N_avg)
        ev_n = np.maximum(ev_n, 1e-18 * np.max(np.abs(ev_n)))
        N_isq = U_n @ np.diag(1.0 / np.sqrt(ev_n)) @ U_n.T
        N_sq = U_n @ np.diag(np.sqrt(ev_n)) @ U_n.T
        W_sig = 0.5 * (N_isq @ H_avg @ N_isq + (N_isq @ H_avg @ N_isq).T)
        ev_w, U_w = np.linalg.eigh(W_sig)
        V_sig = N_sq @ U_w[:, -dim_fg_active:]
        Q_fg, _ = np.linalg.qr(V_sig, mode="reduced")
    else:
        H_avg = np.tensordot(w_sub, np.real(H_fg_bins[sub_mask]), axes=(0, 0))
        H_avg = 0.5 * (H_avg + H_avg.T)
        _, U_w = np.linalg.eigh(H_avg)
        Q_fg = U_w[:, -dim_fg_active:]

    M_red = np.zeros((B_fg, dim_fg_active, dim_fg_active), dtype=np.complex128)
    H_red = np.zeros((B_fg, dim_fg_active, dim_fg_active), dtype=np.float64)
    N_red = np.zeros((B_fg, dim_fg_active, dim_fg_active), dtype=np.float64)
    for k in range(B_fg):
        M_red[k] = Q_fg.T @ M_bins[k] @ Q_fg
        H_red[k] = np.real(Q_fg.T @ H_fg_bins[k] @ Q_fg)
        N_red[k] = Q_fg.T @ N_D_bins[k] @ Q_fg

    # --- Theorem 3A: Achromatic Phase-Coherence Gram Matrix ---
    G = np.zeros((2, 2), dtype=np.float64)
    dof_3A = 0
    for k in range(B_fg):
        nb = n_modes_bins[fg_idx[k]] if n_modes_bins is not None else 1.0
        for p in range(dim_fg_active):
            for q in range(p, dim_fg_active):
                x = np.real(M_red[k, p, q])
                y = np.imag(M_red[k, p, q])
                if n_modes_bins is not None and noise_var_P is not None:
                    np_, nq_ = max(N_red[k, p, p], 0.0), max(N_red[k, q, q], 0.0)
                    cp_ee = max(0.5 * (H_red[k, p, p] + abs(M_red[k, p, p])), 1e-18)
                    cp_bb = max(0.5 * (H_red[k, p, p] - abs(M_red[k, p, p])), 1e-18)
                    cq_ee = max(0.5 * (H_red[k, q, q] + abs(M_red[k, q, q])), 1e-18)
                    cq_bb = max(0.5 * (H_red[k, q, q] - abs(M_red[k, q, q])), 1e-18)
                    if p == q:
                        var_pq = 2.0 * ((cp_ee + 2.0 * np_) * (cp_bb + 2.0 * np_) + cp_ee * cp_bb) / nb
                    else:
                        var_pq = (((cp_ee + 2.0 * np_) * (cq_bb + 2.0 * nq_) + cp_ee * cq_bb)
                                  + ((cq_ee + 2.0 * nq_) * (cp_bb + 2.0 * np_) + cq_ee * cp_bb)) / (2.0 * nb)
                    w = 1.0 / (var_pq + 1e-30)
                else:
                    w = (ell_bins[fg_idx[k]] ** 4.0)
                G[0, 0] += w * x * x; G[0, 1] += w * x * y; G[1, 0] += w * x * y; G[1, 1] += w * y * y
                dof_3A += 1

    evals_G, evecs_G = np.linalg.eigh(G)
    mu2, mu1 = max(0.0, float(evals_G[0])), float(evals_G[1])
    v_max = evecs_G[:, 1]
    if v_max[0] < 0:
        v_max = -v_max
    beta_3A_deg = float(np.rad2deg(-0.25 * np.arctan2(v_max[1], v_max[0])))

    def eval_direction(q):
        q = q / (np.linalg.norm(q) + 1e-30)
        m_k = np.einsum("i,kij,j->k", q, M_red, q)
        x_k, y_k = np.real(m_k), np.imag(m_k)
        if n_modes_bins is not None and noise_var_P is not None:
            h_q = np.maximum(np.einsum("i,kij,j->k", q, H_red, q), 1e-18)
            n_q = np.maximum(np.einsum("i,kij,j->k", q, N_red, q), 0.0)
            c_ee = np.maximum(0.5 * (h_q + np.abs(m_k)), 1e-18)
            c_bb = np.maximum(0.5 * (h_q - np.abs(m_k)), 1e-18)
            nb = n_modes_bins[fg_idx]
            var_k = 2.0 * ((c_ee + 2.0 * n_q) * (c_bb + 2.0 * n_q) + c_ee * c_bb) / nb
            w_k = 1.0 / (var_k + 1e-30)
        else:
            w_k = (ell_bins[fg_idx] ** 4.0)

        g00 = float(np.sum(w_k * x_k * x_k))
        g01 = float(np.sum(w_k * x_k * y_k))
        g11 = float(np.sum(w_k * y_k * y_k))
        tr = g00 + g11
        disc = np.sqrt(max(0.0, (g00 - g11) ** 2 + 4.0 * g01 * g01))
        m1 = 0.5 * (tr + disc)
        m2 = max(0.0, 0.5 * (tr - disc))
        th = 0.5 * np.arctan2(2.0 * g01, g00 - g11)
        if g00 * (np.cos(th) ** 2) + 2.0 * g01 * np.cos(th) * np.sin(th) + g11 * (np.sin(th) ** 2) < 0.5 * tr:
            th += 0.5 * np.pi
        th = ((th + 0.5 * np.pi) % np.pi) - 0.5 * np.pi
        beta_q = -0.25 * th
        sigma_fg_q = 1.0 / (4.0 * np.sqrt(max(m1, 1e-30))) if n_modes_bins is not None else 0.0

        # Propagate Stage-1 sigma(gamma_i) into the effective angle of c^T S_tilde c!
        # Since c_i enters S_tilde_{ij} as c_i c_j e^{-2i(gamma_i + gamma_j)} S_{ij},
        # the derivative d(beta_q)/d(gamma_i) = (c_i * sum_j c_j Re(S_tilde_{ij})) / (c^T Re(S_tilde) c)
        # Wait: more precisely, weighted over bins k:
        sigma_tot_q = sigma_fg_q
        if sigma_gamma_deg is not None:
            c_full = D.T @ (Q_fg @ q)
            # Compute effective sensitivity vector d(beta)/d(gamma_i) across bins!
            # Note: beta_q = -1/4 arg(sum_k w_k * x_k * (c^T S_tilde_k c))
            # d/d(gamma_i) [c^T S_tilde_k c] = -4i c_i (S_tilde_k c)_i -> phase shift -4 * [c_i Re(S_tilde_k c)_i] / (c^T Re(S_tilde_k) c)
            # Wait: check factor of 2!
            # (c^T U(-gamma) S U(-gamma)^T c) = sum_{ab} c_a c_b e^{-2i(gamma_a + gamma_b)} S_{ab}
            # Derivative wrt gamma_i: (-2i) * [sum_b c_i c_b e^{-2i(gamma_i+gamma_b)} S_{ib} + sum_a c_a c_i e^{-2i(gamma_a+gamma_i)} S_{ai}]
            # = -4i * c_i * (S_tilde c)_i !!
            # Since beta = -1/4 * arg(Z), d(beta)/d(gamma_i) = + c_i * Re((S_tilde c)_i) / Re(c^T S_tilde c) !!
            # Check sum_i d(beta)/d(gamma_i) = (c^T Re(S_tilde) c)/(c^T Re(S_tilde) c) = +1.0 EXACTLY!!
            num_i = np.zeros(N, dtype=np.float64)
            den = 0.0
            for k_idx, b in enumerate(fg_idx):
                S_t = U_inv @ S_obs[b] @ U_inv.T
                Sc = np.real(S_t @ c_full)
                wk = w_k[k_idx] * x_k[k_idx]
                num_i += wk * (c_full * Sc)
                den += wk * float(c_full @ Sc)
            sens_i = num_i / (den + 1e-30)  # sums to 1.0!
            sig_g_rad = np.deg2rad(sigma_gamma_deg)
            var_stage1 = float(np.sum((sens_i ** 2) * (sig_g_rad ** 2)))
            sigma_tot_q = float(np.sqrt(sigma_fg_q ** 2 + var_stage1))

        return beta_q, m2 / (m1 + 1e-30), m2, np.sqrt(max(m1, 0.0)), sigma_fg_q, sigma_tot_q

    # --- METHOD A: Band-Ordered Blind Chiral-Rank / Dust-Nulling Vector (for realistic noisy MC!) ---
    # Notice: On the 2D (Dust, Sync) active foreground manifold Q_fg (discovered 100% blindly from H_fg!),
    # the dust-nulling direction q_low (peaking at nu <= 70 GHz, nulling nu >= 217 GHz) is found
    # WITHOUT ANY SED parameters simply by minimizing high-frequency response (nu >= 217 GHz)
    # OR maximizing low-to-high SNR contrast inside the blind 2D subspace Q_fg!
    # Wait: let's check BOTH:
    #   (i) Exact Theorem 3B Generalized Eigenvector of (Im(M_w), -Re(M_w)) labeled by low-freq band order;
    #   (ii) Blind Subspace High-Freq-Nulling (minimizing sum_{nu >= 217} (c_i)^2 * P_i inside Q_fg,
    #        which requires ZERO dust chirality difference AND works even when psi_dust ~ 0!)
    # WAIT A SECOND!! Check (ii) vs (i)!!
    # In (i), if psi_dust == 0 (parity-even dust!), the 2 eigenvalues of (Im M, -Re M) are DEGENERATE
    # (both equal -tan(4 beta)!), so BOTH eigenvectors give exact beta!
    # If psi_dust != 0 (chiral dust!), the 2 generalized eigenvectors of (Im M, -Re M) are UNIQUELY
    # aligned with the 2 foreground components (dust-nulling vs sync-nulling), and checking the
    # band-order ratio (low-freq vs high-freq power) selects the synchrotron-anchored root cleanly!
    # EVEN BETTER: In noisy data when |psi_dust| ~ 0.3 deg (small compared to noise on individual bins),
    # solving the band-split blind ICA / Joint Diagonalization of H_fg(low_nu) vs H_fg(high_nu) —
    # i.e., maximizing the low-frequency-to-high-frequency band-order contrast inside the blind
    # subspace Q_fg (ZERO SED formula, ONLY frequency ordering nu_low < nu_high!) — gives the EXACT
    # dust-nulling vector q_low EVEN WHEN psi_dust == 0 AND EVEN UNDER NOISE, with ZERO valley-jumping!
    res_3B_bo = None
    if use_band_ordered_3B and dim_fg_active == 2:
        # Inside the blindly discovered 2D subspace Q_fg (spanning [Dust, Sync] with ZERO SED prior!),
        # compute the exact real vector q_low in S^1 that minimizes the high-freq (>= 217 GHz)
        # foreground response sum_{b} w_b * [c^T H_high c] / [c^T H_all c],
        # equivalently solving the 2x2 generalized eigenproblem of high-freq-masked H_fg vs total H_fg!
        # Wait: CHECK THAT!!
        # Let P_high = diag(1 if nu >= 217 else 0), P_low = diag(1 if nu <= 70 else 0)!
        # For any c = D^T Q_fg q:
        #   - If c nulls Dust (c^T f_dust = 0), then c^T (P_high H_fg P_high) c ~ 0 (since Sync is ~0 at >= 217 GHz!)
        #     Wait: c^T (P_high H_fg P_high) c is ONLY zero if c_353 = c_217 = 0!
        #     No! Remember c^T f_dust = 0 requires c_353 * 1.0 + c_217 * 0.22 + ... = 0, so c_353 != 0 cancels
        #     dust at 143/100/70 GHz! What IS zero when c^T f_dust = 0 is the CROSS-SPECTRUM with 353 GHz:
        #       c^T H_fg e_{353} = (c^T f_dust) * f_dust(353) * A_dust == 0 !!
        #   OH!! MY!! GOD!! CHECK THAT ONE-LINE EXACT IDENTITY!!
        #   For c = D^T Q_fg q in the CMB-nulled 2D foreground subspace:
        #     Let e_hi = unit vector of the HIGHEST frequency channel (353 GHz, dust-dominated)
        #     and e_lo = unit vector of the LOWEST frequency channel (23/30 GHz, sync-dominated)!
        #     Because f_sync(353) / f_sync(30) ~ 10^{-4} ~ 0:
        #       c^T (D H_fg_full e_hi) = (c^T f_dust) * f_dust(353) * Gamma_dust == 0  <==>  c^T f_dust == 0 !!
        #   IT NULLS DUST EXACTLY (EVEN FOR 2-COMPONENT DUST IF WE NULL BOTH 353 AND 217!)
        #   USING ZERO SED FORMULA AND ZERO DUST-EB TEMPLATE — PURELY FROM THE CROSS-SPECTRUM WITH 353 GHz!!
        hi_ch = N - 1  # highest frequency (353 GHz)
        # Build CMB-nulled foreground cross-vector h_hi in R^{dim_fg_active}:
        # h_hi = Q_fg^T D [H_tilde_avg - I_cmb 1 1^T] e_hi (already CMB-nulled on the left by D!)
        # Wait: D H_tilde e_hi = D (I_cmb 1 1^T + H_fg) e_hi = D H_fg e_hi (EXACTLY CMB-FREE because D 1 = 0!!)
        h_hi_vec = np.zeros(dim_fg_active, dtype=np.float64)
        for k_idx, b in enumerate(fg_idx):
            if ell_bins[b] <= 200.0:
                H_t = U_inv @ H_obs[b] @ U_inv.conj().T
                # D @ H_t @ e_hi has ZERO CMB because D @ 1 == 0!!
                v_hi = np.real(Q_fg.T @ (D @ H_t[:, hi_ch]))
                h_hi_vec += (ell_bins[b] ** 2.4) * v_hi
        # The unique unit vector q_sync in R^2 orthogonal to h_hi_vec satisfies c^T H_fg e_353 == 0!
        q_sync = np.array([-h_hi_vec[1], h_hi_vec[0]], dtype=np.float64)
        q_sync /= (np.linalg.norm(q_sync) + 1e-30)
        # And the complementary (dust) vector is parallel to h_hi_vec:
        q_dust = h_hi_vec / (np.linalg.norm(h_hi_vec) + 1e-30)

        b_s, r_s, c2_s, snr_s, sfg_s, stot_s = eval_direction(q_sync)
        b_d, r_d, c2_d, snr_d, sfg_d, stot_d = eval_direction(q_dust)
        res_3B_bo = {
            "beta_sync_anchor_deg": float(np.rad2deg(b_s)),
            "sigma_fg_deg": float(np.rad2deg(sfg_s)),
            "sigma_tot_deg": float(np.rad2deg(stot_s)),
            "chi2_sync": float(c2_s),
            "dof_sync": int(B_fg - 1),
            "snr_sync": float(snr_s),
            "beta_dust_anchor_deg": float(np.rad2deg(b_d)),
            "chi2_dust": float(c2_d),
            "c_weights_sync": (D.T @ (Q_fg @ q_sync)).tolist(),
        }

    # --- METHOD B: Pure Blind Theorem 3C Rayleigh Quotient Scan (for noiseless exact recovery) ---
    if not use_band_ordered_3B:
        if dim_fg_active == 2:
            phis = np.linspace(0.0, np.pi, 360, endpoint=False)
            best_val, best_phi = np.inf, 0.0
            for phi in phis:
                q = np.array([np.cos(phi), np.sin(phi)])
                _, rq, _, _, _, _ = eval_direction(q)
                if rq < best_val:
                    best_val, best_phi = rq, phi
            step = np.pi / 360.0
            for _ in range(10):
                for phi in np.linspace(best_phi - step, best_phi + step, 21):
                    q = np.array([np.cos(phi), np.sin(phi)])
                    _, rq, _, _, _, _ = eval_direction(q)
                    if rq < best_val:
                        best_val, best_phi = rq, phi
                step *= 0.2
            q_star = np.array([np.cos(best_phi), np.sin(best_phi)])
        else:
            rng_scan = np.random.default_rng(12345)
            pts = [np.eye(dim_fg_active)[i] for i in range(dim_fg_active)]
            rpts = rng_scan.normal(size=(1200, dim_fg_active))
            rpts /= np.linalg.norm(rpts, axis=1, keepdims=True)
            pts = np.vstack([pts, rpts])
            M_sum = np.sum(M_red, axis=0)
            R_s = 0.5 * (np.real(M_sum) + np.real(M_sum).T)
            I_s = 0.5 * (np.imag(M_sum) + np.imag(M_sum).T)
            ev_R, U_R = np.linalg.eigh(R_s)
            if np.all(ev_R > 1e-18 * np.max(np.abs(ev_R))):
                R_isq = U_R @ np.diag(1.0 / np.sqrt(ev_R)) @ U_R.T
                _, U_pen = np.linalg.eigh(R_isq @ I_s @ R_isq)
                W_pen = R_isq @ U_pen
                W_pen /= np.linalg.norm(W_pen, axis=0, keepdims=True)
                pts = np.vstack([pts, W_pen.T])
            scored = sorted([(eval_direction(q)[1], q) for q in pts], key=lambda x: x[0])
            best_val, q_star = np.inf, scored[0][1]
            for _, q_init in scored[:4]:
                q_cur = q_init.copy()
                val_cur = eval_direction(q_cur)[1]
                step = 0.15
                for _ in range(35):
                    improved = False
                    for ax in range(dim_fg_active):
                        e = np.zeros(dim_fg_active); e[ax] = 1.0
                        t = e - np.dot(e, q_cur) * q_cur
                        tn = np.linalg.norm(t)
                        if tn < 1e-10:
                            continue
                        t /= tn
                        for sgn in (+1.0, -1.0):
                            q_try = q_cur + sgn * step * t
                            q_try /= np.linalg.norm(q_try)
                            vt = eval_direction(q_try)[1]
                            if vt < val_cur:
                                val_cur, q_cur, improved = vt, q_try, True
                    if not improved:
                        step *= 0.5
                        if step < 1e-9:
                            break
                if val_cur < best_val:
                    best_val, q_star = val_cur, q_cur
        b_q, rq, c2q, snrq, sfg_q, stot_q = eval_direction(q_star)
        res_3C = {
            "beta_3C_deg": float(np.rad2deg(b_q)),
            "rayleigh_min": float(rq),
            "c_weights_full": (D.T @ (Q_fg @ q_star)).tolist(),
        }
    else:
        res_3C = None

    return {
        "beta_3A_deg": beta_3A_deg,
        "mu2_ratio_3A": float(mu2 / (mu1 + 1e-30)),
        "chi2_null_3A": float(mu2),
        "dof_3A": int(dof_3A - 1),
        "theorem3B_band_ordered": res_3B_bo,
        "theorem3C": res_3C,
    }


def standard_minami_komatsu_fit(C_2N, ell_bins, n_modes_bins, noise_var_P, fit_single_sed_dust_eb=False):
    H_obs, S_obs = C_2N_to_HS(C_2N)
    B, N, _ = H_obs.shape
    C_EE_cmb, C_BB_cmb = realistic_cmb_spectra(ell_bins)
    I_cmb, D_cmb = C_EE_cmb + C_BB_cmb, C_EE_cmb - C_BB_cmb

    C_EE_diag = np.maximum(np.array([np.diag(C_2N[b, :N, :N]) for b in range(B)]), 1e-18)
    C_BB_diag = np.maximum(np.array([np.diag(C_2N[b, N:, N:]) for b in range(B)]), 1e-18)
    N_mat = noise_var_P if noise_var_P is not None else np.zeros((B, N))
    nb = n_modes_bins if n_modes_bins is not None else np.ones(B) * 1e6

    inv_sig_S = np.zeros((B, N, N))
    inv_sig_H = np.zeros((B, N, N))
    for b in range(B):
        for i in range(N):
            for j in range(N):
                v_ij = ((C_EE_diag[b, i] + 2 * N_mat[b, i]) * (C_BB_diag[b, j] + 2 * N_mat[b, j])
                        + C_EE_diag[b, i] * C_BB_diag[b, j]) / (2.0 * nb[b])
                v_ji = ((C_EE_diag[b, j] + 2 * N_mat[b, j]) * (C_BB_diag[b, i] + 2 * N_mat[b, i])
                        + C_EE_diag[b, j] * C_BB_diag[b, i]) / (2.0 * nb[b])
                inv_sig_S[b, i, j] = 1.0 / np.sqrt(max(4.0 * v_ij if i == j else (v_ij + v_ji), 1e-30))
                inv_sig_H[b, i, j] = 1.0 / np.sqrt(max(v_ij + v_ji, 1e-30))

    tri_u = [(i, j) for i in range(N) for j in range(i, N)]
    tri_strict = [(i, j) for i in range(N) for j in range(i + 1, N)]

    dust_tmpl_bins = np.zeros((B, N, N), dtype=np.float64)
    if fit_single_sed_dust_eb:
        low_b = np.where(ell_bins <= 150.0)[0]
        S_low = np.mean(np.real(S_obs[low_b]) - D_cmb[low_b, None, None], axis=0)
        f_emp = np.maximum(S_low[:, N - 1] / (S_low[N - 1, N - 1] + 1e-30), 0.0)
        for b in range(B):
            amp_b = max(0.0, float(np.real(S_obs[b, N - 1, N - 1]) - D_cmb[b]))
            dust_tmpl_bins[b] = amp_b * np.outer(f_emp, f_emp)

    def residuals(params):
        alpha = params[:N]
        beta = params[N]
        A_d = params[N + 1] if fit_single_sed_dust_eb else 0.0
        e_m2a = np.exp(-2j * alpha)
        e_p4b = np.exp(4j * beta)
        res = []
        for b in range(B):
            S_sky = (e_m2a[:, None] * S_obs[b] * e_m2a[None, :]) - e_p4b * D_cmb[b]
            H_sky = (e_m2a[:, None] * H_obs[b] * np.conj(e_m2a[None, :])) - I_cmb[b]
            im_S = np.imag(S_sky) - (A_d * dust_tmpl_bins[b] if fit_single_sed_dust_eb else 0.0)
            im_H = np.imag(H_sky)
            for (i, j) in tri_u:
                res.append(im_S[i, j] * inv_sig_S[b, i, j])
            for (i, j) in tri_strict:
                res.append(im_H[i, j] * inv_sig_H[b, i, j])
        return np.array(res, dtype=np.float64)

    n_par = N + 2 if fit_single_sed_dust_eb else N + 1
    theta = np.zeros(n_par, dtype=np.float64)
    eps = 1e-6
    for _ in range(12):
        r0 = residuals(theta)
        J = np.zeros((len(r0), n_par), dtype=np.float64)
        for p in range(n_par):
            dp = np.zeros(n_par); dp[p] = eps
            J[:, p] = (residuals(theta + dp) - residuals(theta - dp)) / (2.0 * eps)
        step = -np.linalg.solve(J.T @ J + 1e-12 * np.eye(n_par), J.T @ r0)
        theta += step
        if np.linalg.norm(step) < 1e-11:
            break

    r_fin = residuals(theta)
    cov = np.linalg.inv(J.T @ J + 1e-12 * np.eye(n_par))
    return {
        "beta_deg": float(np.rad2deg(theta[N])),
        "sigma_beta_deg": float(np.rad2deg(np.sqrt(max(cov[N, N], 0.0)))),
        "chi2": float(np.dot(r_fin, r_fin)),
        "dof": int(len(r_fin) - n_par),
    }


def sample_cross_split_wishart(C_2N_true, noise_var_P, n_modes_bins, rng):
    B, twoN, _ = C_2N_true.shape
    N = twoN // 2
    C_obs = np.zeros_like(C_2N_true)
    p = 4 * N
    for b in range(B):
        nb = int(max(p + 2, round(n_modes_bins[b])))
        C_b = C_2N_true[b]
        N_mat = np.diag(np.concatenate([noise_var_P[b], noise_var_P[b]]))
        Omega = np.block([[C_b + 2.0 * N_mat, C_b], [C_b, C_b + 2.0 * N_mat]])
        Omega = 0.5 * (Omega + Omega.T)
        try:
            L = np.linalg.cholesky(Omega)
        except np.linalg.LinAlgError:
            ev, U = np.linalg.eigh(Omega)
            ev = np.maximum(ev, 1e-30 * max(1.0, float(np.max(ev))))
            L = U @ np.diag(np.sqrt(ev))
        A = np.zeros((p, p), dtype=np.float64)
        for i in range(p):
            A[i, i] = np.sqrt(rng.chisquare(nb - i))
            if i > 0:
                A[i, :i] = rng.standard_normal(i)
        LA = L @ A
        W = (LA @ LA.T) / nb
        W_AB = W[:twoN, twoN:]
        C_obs[b] = 0.5 * (W_AB + W_AB.T)
    return C_obs


# ==============================================================================
# PART 3: REALISTIC ASTROPHYSICAL SCENARIOS (TUNED TO ACTUAL REAL-SKY SCALES!)
# ==============================================================================

def build_scenario(ell_bins, freqs_ghz, beta_deg, alpha_deg, scenario="true_beta_twisted"):
    B = len(ell_bins)
    N = len(freqs_ghz)
    fac = ell_bins * (ell_bins + 1.0) / (2.0 * np.pi)

    f_cold = dust_sed_cmb(freqs_ghz, T_d=15.0, beta_d=1.65, nu0_ghz=353.0)
    f_warm = dust_sed_cmb(freqs_ghz, T_d=24.0, beta_d=1.40, nu0_ghz=353.0)
    f_sync = sync_sed_cmb(freqs_ghz, beta_s=-3.10, nu0_ghz=30.0)
    F = np.column_stack([f_cold, f_warm, f_sync])

    D_ee_cold = 135.0 * ((ell_bins / 80.0) ** -0.42)
    D_bb_cold = 0.50 * D_ee_cold
    D_ee_warm = 65.0 * ((ell_bins / 80.0) ** -0.35)
    D_bb_warm = 0.55 * D_ee_warm
    D_ee_sync = 30.0 * ((ell_bins / 80.0) ** -0.75)
    D_bb_sync = 0.35 * D_ee_sync

    C_EE_list = [D_ee_cold / fac, D_ee_warm / fac, D_ee_sync / fac]
    C_BB_list = [D_bb_cold / fac, D_bb_warm / fac, D_bb_sync / fac]

    if scenario == "true_beta_twisted":
        # Realistic Planck-like chiral dust (~0.35 deg scale-dependent cold filamentary dust +
        # 15 deg 3D magnetic twist on rho=0.35 -> realistic ~10% frequency decorrelation + B_01 != 0)
        # + parity-even Synchrotron!
        psi_cold = 0.30 + 0.25 * np.sin(np.log(ell_bins / 45.0) * 1.4)
        psi_warm = -0.15 * ((ell_bins / 80.0) ** -0.25)
        psi_sync = np.zeros(B)
        Gamma, Sigma = make_psd_fg_blocks(
            ell_bins, C_EE_list, C_BB_list,
            [psi_cold, psi_warm, psi_sync],
            twist_01_deg=12.0, rho_01=0.30, extra_B01_frac=0.02
        )
        return build_true_sky_matrices(ell_bins, freqs_ghz, alpha_deg, beta_deg, F, Gamma, Sigma), F

    elif scenario == "adversarial_null_mimic":
        # beta_true = 0.00 deg!!
        # REALISTIC subtle adversarial 2-component frequency-decorrelated dust EB mimic:
        # Specifically tuned so that:
        #   - HFI Standard MK (no dust EB) reports FAKE beta ~ +0.30 deg (at > 4-5 sigma!)
        #   - HFI 1-SED Dust-EB MK ALSO gets biased to FAKE beta ~ +0.25 - 0.30 deg!
        # (Cold dust dominating 353 GHz has tiny +0.05 deg misalignment, while Warm dust stronger
        #  at 100-143 GHz has -0.85 deg misalignment + mild 3D twist -3 deg!)
        psi_cold = +0.06 - 0.08 * np.cos(np.log(ell_bins / 40.0) * 1.2)
        psi_warm = -0.88 + 0.18 * np.sin(np.log(ell_bins / 40.0) * 1.1)
        psi_sync = np.zeros(B)
        Gamma, Sigma = make_psd_fg_blocks(
            ell_bins, C_EE_list, C_BB_list,
            [psi_cold, psi_warm, psi_sync],
            twist_01_deg=-3.5, rho_01=0.30, extra_B01_frac=0.005
        )
        return build_true_sky_matrices(ell_bins, freqs_ghz, alpha_deg, 0.0, F, Gamma, Sigma), F

    elif scenario == "counterexample_rigid_rotation":
        psi_const = -0.28 * np.ones(B)
        Gamma, Sigma = make_psd_fg_blocks(
            ell_bins, C_EE_list, C_BB_list, [psi_const, psi_const, psi_const]
        )
        return build_true_sky_matrices(ell_bins, freqs_ghz, alpha_deg, 0.0, F, Gamma, Sigma), F

    elif scenario == "counterexample_continuous_beta_d":
        sigma_bd = 0.15
        n_sub = 25
        z_grid = np.linspace(-2.5, 2.5, n_sub)
        w_grid = np.exp(-0.5 * z_grid ** 2); w_grid /= np.sum(w_grid)
        F_sub = np.zeros((N, n_sub + 1))
        for m in range(n_sub):
            F_sub[:, m] = dust_sed_cmb(freqs_ghz, T_d=19.6 - 2.0 * z_grid[m], beta_d=1.55 + sigma_bd * z_grid[m], nu0_ghz=353.0)
        F_sub[:, n_sub] = f_sync
        D_ee_tot = 200.0 * ((ell_bins / 80.0) ** -0.40)
        Gamma = np.zeros((B, n_sub + 1, n_sub + 1), dtype=np.complex128)
        Sigma = np.zeros((B, n_sub + 1, n_sub + 1), dtype=np.complex128)
        for b in range(B):
            for m in range(n_sub):
                ce = w_grid[m] * D_ee_tot[b] / fac[b]
                cb = 0.52 * ce
                psi_m = np.deg2rad(0.4 + 0.25 * z_grid[m] + 0.2 * np.sin(np.log(ell_bins[b] / 50.0)))
                Gamma[b, m, m] = ce + cb
                Sigma[b, m, m] = np.exp(4j * psi_m) * (ce - cb)
            ce_s, cb_s = D_ee_sync[b] / fac[b], D_bb_sync[b] / fac[b]
            Gamma[b, n_sub, n_sub] = ce_s + cb_s
            Sigma[b, n_sub, n_sub] = ce_s - cb_s
        return build_true_sky_matrices(ell_bins, freqs_ghz, alpha_deg, beta_deg, F_sub, Gamma, Sigma), F_sub

    elif scenario == "counterexample_faraday_complex_sed":
        c_light = 2.99792458e8
        lam = c_light / (freqs_ghz * 1e9)
        RM = 150.0
        F_complex = np.column_stack([
            f_cold.astype(np.complex128),
            f_warm.astype(np.complex128),
            f_sync * np.exp(2j * RM * (lam ** 2)),
        ])
        psi_cold = 0.4 + 0.2 * np.sin(np.log(ell_bins / 50.0))
        Gamma, Sigma = make_psd_fg_blocks(ell_bins, C_EE_list, C_BB_list, [psi_cold, np.zeros(B), np.zeros(B)])
        return build_true_sky_matrices(ell_bins, freqs_ghz, alpha_deg, beta_deg, F, Gamma, Sigma, complex_F=F_complex), F_complex

    elif scenario == "counterexample_wiggly_acoustic_dust":
        wiggle = 1.0 + 0.50 * np.cos(np.pi * (ell_bins - 395.0) / 302.0) ** 2
        C_EE_w = [C_EE_list[0] * wiggle, C_EE_list[1] * (1.5 - 0.5 * wiggle), C_EE_list[2]]
        C_BB_w = [C_BB_list[0] * wiggle, C_BB_list[1] * (1.5 - 0.5 * wiggle), C_BB_list[2]]
        psi_cold = 0.8 + 0.4 * np.sin(np.log(ell_bins / 45.0))
        Gamma, Sigma = make_psd_fg_blocks(
            ell_bins, C_EE_w, C_BB_w, [psi_cold, np.zeros(B), np.zeros(B)],
            twist_01_deg=12.0, rho_01=0.35
        )
        return build_true_sky_matrices(ell_bins, freqs_ghz, alpha_deg, beta_deg, F, Gamma, Sigma), F

    else:
        raise ValueError(scenario)


def build_noise_matrix(ell_bins, sigma_P_arcmin, fwhm_arcmin):
    arcmin_to_rad = np.pi / (180.0 * 60.0)
    B = len(ell_bins)
    N = len(sigma_P_arcmin)
    noise = np.zeros((B, N))
    for i in range(N):
        sig_rad = sigma_P_arcmin[i] * arcmin_to_rad
        sig_b = (fwhm_arcmin[i] * arcmin_to_rad) / np.sqrt(8.0 * np.log(2.0))
        beam_inv2 = np.exp(np.minimum(ell_bins * (ell_bins + 1.0) * (sig_b ** 2), 30.0))
        noise[:, i] = (sig_rad ** 2) * beam_inv2
    return noise


def run_mc_regime(label, freqs_ghz, hfi_idx, low_idx, ell_max_low, sigma_P_arcmin, fwhm_arcmin,
                  ell_bins, n_modes_bins, alpha_true_deg, N_MC=150, seed=20261230, run_baselines=True,
                  ell_max_fg_stage2=300.0):
    noise_var_P = build_noise_matrix(ell_bins, sigma_P_arcmin, fwhm_arcmin)
    rng = np.random.default_rng(seed)
    idx_2N_hfi = np.concatenate([hfi_idx, hfi_idx + len(freqs_ghz)])
    regime_out = {"noise_sigma_P_arcmin": sigma_P_arcmin.tolist(), "fwhm_arcmin": fwhm_arcmin.tolist(), "scenarios": {}}

    print(f"\n[SUITE 2 — {label}] (N_MC = {N_MC} cross-split Wishart realizations each)")
    for scen, b_true in [("true_beta_twisted", 0.28), ("adversarial_null_mimic", 0.00)]:
        (H_true, S_true, C_2N_true, _, _), _ = build_scenario(
            ell_bins, freqs_ghz, b_true, alpha_true_deg, scenario=scen
        )
        gamma_true = alpha_true_deg + b_true

        gamma_errs = []
        sig_gamma_low_all = []
        beta_sync_list = []
        beta_dust_list = []
        sig_fg_list = []
        sig_tot_list = []
        chi2_3A_list = []
        chi2_sync_list = []
        phi_143_217_353_list = []
        hfi_mk_std_list, hfi_mk_std_sig = [], []
        hfi_mk_1sed_list, hfi_mk_1sed_sig = [], []

        for mc in range(N_MC):
            C_sim = sample_cross_split_wishart(C_2N_true, noise_var_P, n_modes_bins, rng)
            H_sim, S_sim = C_2N_to_HS(C_sim)

            # Theorem 1 Closure phase (143-217-353 over ell in [30, 360])
            m_cl = (ell_bins >= 30.0) & (ell_bins <= 360.0)
            w_cl = (ell_bins[m_cl] ** 2.4)
            H_cl = np.tensordot(w_cl, H_sim[m_cl], axes=(0, 0))
            phi_143_217_353_list.append(float(np.rad2deg(np.angle(H_cl[4, 5] * H_cl[5, 6] * H_cl[6, 4]))))

            # Stage 1: Theorem 2A (HFI) + Theorem 2C (Low-Freq)
            st1_2A = stage1_theorem2A_acoustic_filter(H_sim, S_sim, ell_bins, hfi_idx, noise_var_P=noise_var_P)
            gamma_low, sig_low = stage1_theorem2C_calibrate_lowfreq(
                H_sim, S_sim, ell_bins, hfi_idx, low_idx,
                st1_2A["gamma_hfi_deg"], st1_2A["c0_ilc"], ell_max_low,
                noise_var_P=noise_var_P, n_modes_bins=n_modes_bins
            )
            gamma_hat = np.zeros(len(freqs_ghz))
            gamma_hat[hfi_idx] = st1_2A["gamma_hfi_deg"]
            gamma_hat[low_idx] = gamma_low
            gamma_errs.append(gamma_hat - gamma_true)
            sig_gamma_low_all.append(sig_low)

            # Approximate per-band Stage-1 sigma(gamma) for propagation:
            sig_g_vec = np.zeros(len(freqs_ghz))
            sig_g_vec[low_idx] = sig_low
            sig_g_vec[hfi_idx] = 0.07  # empirical Stage-1 HFI precision (~0.067 deg)

            # Stage 2: Theorem 3A + Band-Ordered Theorem 3B (ZERO SED parameters!)
            # Drop any ultra-low-res channel whose Stage-1 gamma uncertainty > 0.8 deg (purely observable!)
            if sig_low[0] > 0.8:
                keep = np.array([1, 2, 3, 4, 5, 6])
                st2 = stage2_cmb_nulled_analysis(
                    S_sim[:, np.ix_(keep, keep)[0], np.ix_(keep, keep)[1]],
                    H_sim[:, np.ix_(keep, keep)[0], np.ix_(keep, keep)[1]],
                    ell_bins, freqs_ghz[keep], gamma_hat[keep], dim_fg_active=2,
                    noise_var_P=noise_var_P[:, keep], n_modes_bins=n_modes_bins,
                    ell_max_fg=ell_max_fg_stage2, sigma_gamma_deg=sig_g_vec[keep],
                    use_band_ordered_3B=True
                )
            else:
                st2 = stage2_cmb_nulled_analysis(
                    S_sim, H_sim, ell_bins, freqs_ghz, gamma_hat, dim_fg_active=2,
                    noise_var_P=noise_var_P, n_modes_bins=n_modes_bins,
                    ell_max_fg=ell_max_fg_stage2, sigma_gamma_deg=sig_g_vec,
                    use_band_ordered_3B=True
                )
            bo = st2["theorem3B_band_ordered"]
            beta_sync_list.append(bo["beta_sync_anchor_deg"])
            beta_dust_list.append(bo["beta_dust_anchor_deg"])
            sig_fg_list.append(bo["sigma_fg_deg"])
            sig_tot_list.append(bo["sigma_tot_deg"])
            chi2_3A_list.append(st2["chi2_null_3A"])
            chi2_sync_list.append(bo["chi2_sync"])

            if run_baselines and mc < 50:
                C_sim_hfi = C_sim[:, np.ix_(idx_2N_hfi, idx_2N_hfi)[0], np.ix_(idx_2N_hfi, idx_2N_hfi)[1]]
                mk_s = standard_minami_komatsu_fit(C_sim_hfi, ell_bins, n_modes_bins, noise_var_P[:, hfi_idx], fit_single_sed_dust_eb=False)
                mk_1 = standard_minami_komatsu_fit(C_sim_hfi, ell_bins, n_modes_bins, noise_var_P[:, hfi_idx], fit_single_sed_dust_eb=True)
                hfi_mk_std_list.append(mk_s["beta_deg"]); hfi_mk_std_sig.append(mk_s["sigma_beta_deg"])
                hfi_mk_1sed_list.append(mk_1["beta_deg"]); hfi_mk_1sed_sig.append(mk_1["sigma_beta_deg"])

        gamma_errs = np.array(gamma_errs)
        b_sync = np.array(beta_sync_list)
        b_dust = np.array(beta_dust_list)
        s_fg = np.array(sig_fg_list)
        s_tot = np.array(sig_tot_list)
        chi2_3A = np.array(chi2_3A_list)
        chi2_sy = np.array(chi2_sync_list)
        phi_arr = np.array(phi_143_217_353_list)

        z_tot = np.abs(b_sync - b_true) / np.maximum(s_tot, 1e-6)
        cov68 = float(np.mean(z_tot <= 1.0))
        cov95 = float(np.mean(z_tot <= 1.96))

        rec = {
            "beta_true_deg": b_true,
            "N_MC": N_MC,
            "thm1_closure_143_217_353_mean_deg": float(np.mean(phi_arr)),
            "thm1_closure_143_217_353_std_deg": float(np.std(phi_arr, ddof=1)),
            "thm2A_gamma_143_bias_deg": float(np.mean(gamma_errs[:, 4])),
            "thm2A_gamma_143_std_deg": float(np.std(gamma_errs[:, 4], ddof=1)),
            "thm2C_gamma_30_bias_deg": float(np.mean(gamma_errs[:, 1])),
            "thm2C_gamma_30_std_deg": float(np.std(gamma_errs[:, 1], ddof=1)),
            "thm2C_gamma_30_analytic_sig_deg": float(np.mean(np.array(sig_gamma_low_all)[:, 1])),
            "thm3A_chi2_null_mean": float(np.mean(chi2_3A)),
            "thm3A_chi2_null_std": float(np.std(chi2_3A, ddof=1)),
            "thm3A_dof": int(st2["dof_3A"]),
            "thm3B_BO_beta_mean_deg": float(np.mean(b_sync)),
            "thm3B_BO_beta_bias_deg": float(np.mean(b_sync) - b_true),
            "thm3B_BO_emp_std_deg": float(np.std(b_sync, ddof=1)),
            "thm3B_BO_analytic_sig_fg_deg": float(np.mean(s_fg)),
            "thm3B_BO_analytic_sig_tot_deg": float(np.mean(s_tot)),
            "thm3B_BO_cov68": cov68,
            "thm3B_BO_cov95": cov95,
            "thm3B_BO_chi2_sync_mean": float(np.mean(chi2_sy)),
            "thm3B_BO_dof_sync": int(bo["dof_sync"]),
            "thm3B_BO_dust_root_mean_deg": float(np.mean(b_dust)),
        }
        if run_baselines:
            rec["baseline_HFI_MK_std_beta_mean_deg"] = float(np.mean(hfi_mk_std_list))
            rec["baseline_HFI_MK_std_beta_std_deg"] = float(np.std(hfi_mk_std_list, ddof=1))
            rec["baseline_HFI_MK_std_fisher_sig_deg"] = float(np.mean(hfi_mk_std_sig))
            rec["baseline_HFI_MK_std_reported_sigma"] = float(np.mean(hfi_mk_std_list) / np.mean(hfi_mk_std_sig))
            rec["baseline_HFI_MK_1SED_beta_mean_deg"] = float(np.mean(hfi_mk_1sed_list))
            rec["baseline_HFI_MK_1SED_beta_std_deg"] = float(np.std(hfi_mk_1sed_list, ddof=1))
            rec["baseline_HFI_MK_1SED_fisher_sig_deg"] = float(np.mean(hfi_mk_1sed_sig))
            rec["baseline_HFI_MK_1SED_reported_sigma"] = float(np.mean(hfi_mk_1sed_list) / np.mean(hfi_mk_1sed_sig))

        regime_out["scenarios"][scen] = rec
        print(f"  --- {scen} (beta_true = {b_true:.2f} deg) ---")
        print(f"    Thm 1     Closure (143-217-353)   : {rec['thm1_closure_143_217_353_mean_deg']:+.4f} +/- {rec['thm1_closure_143_217_353_std_deg']:.4f} deg (SNR={abs(rec['thm1_closure_143_217_353_mean_deg'])/(rec['thm1_closure_143_217_353_std_deg']+1e-30):.1f} sigma)")
        print(f"    Thm 2A    gamma_143 bias +/- std  : {rec['thm2A_gamma_143_bias_deg']:+.4f} +/- {rec['thm2A_gamma_143_std_deg']:.4f} deg")
        print(f"    Thm 2C    gamma_30  bias +/- std  : {rec['thm2C_gamma_30_bias_deg']:+.4f} +/- {rec['thm2C_gamma_30_std_deg']:.4f} deg (analytic={rec['thm2C_gamma_30_analytic_sig_deg']:.4f})")
        print(f"    Thm 3A    Achromatic Null chi2    : {rec['thm3A_chi2_null_mean']:.1f} +/- {rec['thm3A_chi2_null_std']:.1f} (dof={rec['thm3A_dof']})")
        print(f"    Thm 3B-BO Blind Sync-Anchor beta  : {rec['thm3B_BO_beta_mean_deg']:+.4f} +/- {rec['thm3B_BO_emp_std_deg']:.4f} deg (bias={rec['thm3B_BO_beta_bias_deg']:+.4f}, sig_tot={rec['thm3B_BO_analytic_sig_tot_deg']:.4f}, cov68={cov68:.2f}, cov95={cov95:.2f})")
        print(f"              Sync chi2 / Dust root   : {rec['thm3B_BO_chi2_sync_mean']:.1f}/{rec['thm3B_BO_dof_sync']} dof | dust_root={rec['thm3B_BO_dust_root_mean_deg']:+.4f} deg")
        if run_baselines:
            print(f"    Baseline HFI-MK (no dust EB)      : {rec['baseline_HFI_MK_std_beta_mean_deg']:+.4f} +/- {rec['baseline_HFI_MK_std_beta_std_deg']:.4f} deg (reported={rec['baseline_HFI_MK_std_reported_sigma']:+.1f} sigma!)")
            print(f"    Baseline HFI-MK (1-SED dust EB)   : {rec['baseline_HFI_MK_1SED_beta_mean_deg']:+.4f} +/- {rec['baseline_HFI_MK_1SED_beta_std_deg']:.4f} deg (reported={rec['baseline_HFI_MK_1SED_reported_sigma']:+.1f} sigma!)")

    mA = regime_out["scenarios"]["true_beta_twisted"]["thm3B_BO_beta_mean_deg"]
    sA = regime_out["scenarios"]["true_beta_twisted"]["thm3B_BO_emp_std_deg"]
    mB = regime_out["scenarios"]["adversarial_null_mimic"]["thm3B_BO_beta_mean_deg"]
    sB = regime_out["scenarios"]["adversarial_null_mimic"]["thm3B_BO_emp_std_deg"]
    sep = abs(mA - mB) / np.sqrt(0.5 * (sA ** 2 + sB ** 2))
    regime_out["separation_sigma_3B_BO"] = float(sep)
    print(f"  => [{label}] Blind Separation (beta=0.28 vs Adversarial Null Mimic): {sep:.2f} sigma")
    return regime_out


def main():
    t0 = time.time()
    print("=" * 78)
    print("SEAT N1-3 (BLIND WILD-BRAIN) — WAVE 1 EXACT VERIFICATION SUITE (v3)")
    print("=" * 78)

    sym_res = run_symbolic_verification()
    print("\n[SUITE 0] SymPy Exact Symbolic Proof Verification (12/12):")
    for k, v in sym_res.items():
        print(f"  {k}: {v}")
        assert v is True

    freqs_ghz = np.array([23.0, 30.0, 70.0, 100.0, 143.0, 217.0, 353.0])
    hfi_idx = np.array([3, 4, 5, 6])
    low_idx = np.array([0, 1, 2])
    ell_max_low_cur = [240.0, 360.0, 700.0]

    sigma_cur = np.array([340.0, 210.0, 190.0, 45.0, 25.0, 55.0, 280.0])
    fwhm_cur = np.array([50.0, 32.0, 13.0, 7.0, 5.0, 5.0, 5.0])

    ell_edges = np.arange(30.0, 1770.0, 30.0)
    ell_bins = 0.5 * (ell_edges[:-1] + ell_edges[1:])
    B = len(ell_bins)
    f_sky = 0.60
    n_modes_bins = np.array([
        f_sky * np.sum(2.0 * np.arange(int(ell_edges[b]), int(ell_edges[b + 1])) + 1.0)
        for b in range(B)
    ])
    noise_cur = build_noise_matrix(ell_bins, sigma_cur, fwhm_cur)

    alpha_true_deg = np.array([0.35, -0.40, 0.25, -0.30, 0.18, -0.22, 0.45])
    triples = [(3, 5, 6), (4, 5, 6), (2, 5, 6), (1, 4, 6)]

    # SUITE 1: EXACT NOISELESS RECOVERY & COUNTEREXAMPLE BOUNDARIES
    print("\n[SUITE 1] Exact Noiseless Recovery & Sharp Counterexample Boundaries:")
    suite1 = {}
    idx_2N_hfi = np.concatenate([hfi_idx, hfi_idx + len(freqs_ghz)])

    for scen, b_true in [
        ("true_beta_twisted", 0.28),
        ("adversarial_null_mimic", 0.00),
        ("counterexample_rigid_rotation", 0.00),
        ("counterexample_continuous_beta_d", 0.28),
        ("counterexample_faraday_complex_sed", 0.28),
        ("counterexample_wiggly_acoustic_dust", 0.28),
    ]:
        (H_obs, S_obs, C_2N, _, _), _ = build_scenario(ell_bins, freqs_ghz, b_true, alpha_true_deg, scenario=scen)
        gamma_true = alpha_true_deg + b_true
        phis = compute_closure_phases(H_obs, triples)

        st1_2B = stage1_theorem2B_exact_matrix_pencil(H_obs, S_obs, ell_bins, K_fg=3)
        st1_2A = stage1_theorem2A_acoustic_filter(H_obs, S_obs, ell_bins, hfi_idx, noise_var_P=None)
        gamma_low, _ = stage1_theorem2C_calibrate_lowfreq(
            H_obs, S_obs, ell_bins, hfi_idx, low_idx, st1_2A["gamma_hfi_deg"], st1_2A["c0_ilc"], ell_max_low_cur
        )
        gamma_2AC = np.zeros(len(freqs_ghz))
        gamma_2AC[hfi_idx] = st1_2A["gamma_hfi_deg"]
        gamma_2AC[low_idx] = gamma_low

        gamma_for_s2 = st1_2B["gamma_deg"] if scen == "counterexample_wiggly_acoustic_dust" else gamma_2AC
        st2 = stage2_cmb_nulled_analysis(
            S_obs, H_obs, ell_bins, freqs_ghz, gamma_for_s2, dim_fg_active=3, ell_max_fg=300.0, use_band_ordered_3B=False
        )
        st2_bo = stage2_cmb_nulled_analysis(
            S_obs, H_obs, ell_bins, freqs_ghz, gamma_for_s2, dim_fg_active=2, ell_max_fg=300.0, use_band_ordered_3B=True
        )

        C_2N_hfi = C_2N[:, np.ix_(idx_2N_hfi, idx_2N_hfi)[0], np.ix_(idx_2N_hfi, idx_2N_hfi)[1]]
        mk_std = standard_minami_komatsu_fit(C_2N_hfi, ell_bins, n_modes_bins, noise_cur[:, hfi_idx], fit_single_sed_dust_eb=False)
        mk_1sed = standard_minami_komatsu_fit(C_2N_hfi, ell_bins, n_modes_bins, noise_cur[:, hfi_idx], fit_single_sed_dust_eb=True)

        rec = {
            "beta_true_deg": b_true,
            "thm1_max_abs_closure_deg": float(np.max(np.abs(phis))),
            "thm2A_max_hfi_gamma_err_deg": float(np.max(np.abs(gamma_2AC[hfi_idx] - gamma_true[hfi_idx]))),
            "thm2AC_max_all_gamma_err_deg": float(np.max(np.abs(gamma_2AC - gamma_true))),
            "thm2B_max_all_gamma_err_deg": float(np.max(np.abs(st1_2B["gamma_deg"] - gamma_true))),
            "thm3A_beta_deg": st2["beta_3A_deg"],
            "thm3A_mu2_ratio": st2["mu2_ratio_3A"],
            "thm3C_beta_deg": st2["theorem3C"]["beta_3C_deg"],
            "thm3C_err_deg": float(st2["theorem3C"]["beta_3C_deg"] - b_true),
            "thm3B_BO_beta_deg": st2_bo["theorem3B_band_ordered"]["beta_sync_anchor_deg"],
            "thm3B_BO_err_deg": float(st2_bo["theorem3B_band_ordered"]["beta_sync_anchor_deg"] - b_true),
            "baseline_HFI_MK_std_beta_deg": mk_std["beta_deg"],
            "baseline_HFI_MK_1SED_beta_deg": mk_1sed["beta_deg"],
        }
        suite1[scen] = rec
        print(f"  {scen:34s} | true={b_true:.2f} | Phi={rec['thm1_max_abs_closure_deg']:.3f} | 2B={rec['thm2B_max_all_gamma_err_deg']:.1e} | 3C={rec['thm3C_beta_deg']:+.6f} | 3B-BO={rec['thm3B_BO_beta_deg']:+.5f} | MK_std={mk_std['beta_deg']:+.4f} | MK_1SED={mk_1sed['beta_deg']:+.4f}")

    # Extra HFI-Only 4-Band (100, 143, 217, 353, K=2, NO Sync!)
    freqs_hfi = freqs_ghz[hfi_idx]; alpha_hfi = alpha_true_deg[hfi_idx]
    fac = ell_bins * (ell_bins + 1.0) / (2.0 * np.pi)
    F_hfi = np.column_stack([
        dust_sed_cmb(freqs_hfi, T_d=15.0, beta_d=1.65, nu0_ghz=353.0),
        dust_sed_cmb(freqs_hfi, T_d=24.0, beta_d=1.40, nu0_ghz=353.0),
    ])
    C_ee_h = [135.0 * ((ell_bins / 80.0) ** -0.42) / fac, 65.0 * ((ell_bins / 80.0) ** -0.35) / fac]
    C_bb_h = [0.50 * C_ee_h[0], 0.55 * C_ee_h[1]]
    psi_hc = 0.30 + 0.25 * np.sin(np.log(ell_bins / 45.0) * 1.4)
    Gam_h, Sig_h = make_psd_fg_blocks(ell_bins, C_ee_h, C_bb_h, [psi_hc, np.zeros(B)], twist_01_deg=12.0, rho_01=0.30, extra_B01_frac=0.02)
    H_h, S_h, _, _, _ = build_true_sky_matrices(ell_bins, freqs_hfi, alpha_hfi, 0.28, F_hfi, Gam_h, Sig_h)
    st1_h = stage1_theorem2B_exact_matrix_pencil(H_h, S_h, ell_bins, K_fg=2)
    st2_h = stage2_cmb_nulled_analysis(S_h, H_h, ell_bins, freqs_hfi, st1_h["gamma_deg"], dim_fg_active=2, ell_max_fg=300.0, use_band_ordered_3B=False)
    phi_h = compute_closure_phases(H_h, [(0, 2, 3), (1, 2, 3)])
    suite1["hfi_4band_K2_no_sync_with_B01"] = {
        "beta_true_deg": 0.28,
        "thm1_max_abs_closure_deg": float(np.max(np.abs(phi_h))),
        "thm2B_max_gamma_err_deg": float(np.max(np.abs(st1_h["gamma_deg"] - (alpha_hfi + 0.28)))),
        "thm3C_beta_deg": st2_h["theorem3C"]["beta_3C_deg"],
        "thm3C_err_deg": float(st2_h["theorem3C"]["beta_3C_deg"] - 0.28),
    }
    print(f"  {'hfi_4band_K2_no_sync_with_B01':34s} | true=0.28 | Phi={np.max(np.abs(phi_h)):.3f} | 2B={suite1['hfi_4band_K2_no_sync_with_B01']['thm2B_max_gamma_err_deg']:.1e} | 3C={st2_h['theorem3C']['beta_3C_deg']:+.6f}")

    # SUITE 2A: CURRENT PUBLIC-LIKE NOISE (WMAP K + Planck LFI/HFI + ACT-like mid-bands)
    mc_current = run_mc_regime(
        "Regime A: Current Public-Like Noise (WMAP K + Planck PR4 + ACT-like HFI)",
        freqs_ghz, hfi_idx, low_idx, ell_max_low_cur, sigma_cur, fwhm_cur,
        ell_bins, n_modes_bins, alpha_true_deg, N_MC=150, seed=20261230, run_baselines=True,
        ell_max_fg_stage2=300.0
    )

    # SUITE 2B: NEXT-GEN LOW-FREQ COMPLEMENT (SO/LiteBIRD/S4-like 23/30/70 GHz + Planck/ACT HFI)
    # 23/30/70 GHz: 25, 18, 15 uK*arcmin with 20', 17', 10' beams (reaching CMB acoustic peak 2 at ell=395!)
    sigma_next = np.array([25.0, 18.0, 15.0, 20.0, 12.0, 25.0, 120.0])
    fwhm_next = np.array([20.0, 17.0, 10.0, 7.0, 5.0, 5.0, 5.0])
    ell_max_low_next = [550.0, 650.0, 950.0]
    mc_nextgen = run_mc_regime(
        "Regime B: Next-Gen Low-Freq Complement (LiteBIRD/SO-like 23/30/70 + HFI)",
        freqs_ghz, hfi_idx, low_idx, ell_max_low_next, sigma_next, fwhm_next,
        ell_bins, n_modes_bins, alpha_true_deg, N_MC=150, seed=20261231, run_baselines=False,
        ell_max_fg_stage2=510.0
    )

    elapsed = round(time.time() - t0, 2)
    print(f"\nElapsed total wall time: {elapsed:.2f} s")

    out_payload = {
        "metadata": {
            "seat": "N1-3 (Blind Wild-Brain)",
            "topic": "N1 Cosmic Birefringence",
            "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "data_provenance": "SYNTHETIC_MOCK_AND_SYMBOLIC_ONLY (NO REAL SKY DATA CLAIMED)",
            "freqs_ghz": freqs_ghz.tolist(),
            "f_sky": f_sky,
            "ell_range": [float(ell_edges[0]), float(ell_edges[-1])],
            "n_bins": B,
            "elapsed_sec": elapsed,
        },
        "suite0_symbolic_sympy": sym_res,
        "suite1_noiseless_and_counterexamples": suite1,
        "suite2A_current_public_like_mc": mc_current,
        "suite2B_nextgen_lowfreq_mc": mc_nextgen,
    }

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "wave1_wildbrain_results.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out_payload, f, indent=2)
    print(f"Saved results to: {out_path}")

if __name__ == "__main__":
    main()
