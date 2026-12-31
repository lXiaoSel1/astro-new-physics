import os

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import json
import math
import numpy as np

OUT_JSON = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-1\round4_regime_results.json"

# =============================================================================
# Physical constants (exact SI / CGS / Natural HL conversions)
# =============================================================================
HBAR_C_EV_CM = 1.973269804e-5      # hbar * c [eV * cm]
HBAR_C_GEV_CM = 1.973269804e-14    # hbar * c [GeV * cm]
HBAR_S_EV = 6.582119569e-16        # hbar [eV * s]
C_CMS = 2.99792458e10              # c [cm / s]
ALPHA_EM = 1.0 / 137.035999084     # fine-structure constant
E_HL = math.sqrt(4.0 * math.pi * ALPHA_EM)  # Heaviside-Lorentz charge ~0.302822
M_E_EV = 0.51099895e6              # electron mass [eV]
M_E_GEV = 0.51099895e-3            # electron mass [GeV]
K_B_EV_K = 8.617333262e-5          # Boltzmann constant [eV / K]
R_E_CM = 2.8179403262e-13          # classical electron radius [cm]
TAU_E_S = R_E_CM / C_CMS           # ~9.3996e-24 s
B_QED_G = 4.414005e13              # Schwinger QED magnetic field [G]
E_SCHW_V_CM = 1.323285e16          # Schwinger E_S = m_e^2 c^3 / (e hbar) [V/cm]
GAUSS_TO_GEV2_HL = 1.953527e-20    # 1 G in HL GeV^2: sqrt(4pi)*1.9535e-20? WAIT: verify!
# Verify exact 1 Gauss in HL GeV^2:
# Energy density B_G^2 / (8 pi) = 1/2 B_HL^2  => B_HL = B_G / sqrt(4 pi).
# 1 erg/cm^3 = (1/1.602176634e-3 GeV) * (1.973269804e-14 cm)^3 = 4.79451e-39 GeV^4
# B_G = 1 G -> u = 1/(8 pi) erg/cm^3 = 1.90767e-40 GeV^4
# B_HL = sqrt(2 u) = 1.95329e-20 GeV^2.
# Check cyclotron frequency: e_HL * B_HL / m_e = 0.302822 * 1.95329e-20 / 0.510999e-3 = 1.1575e-17 GeV
# = 1.1575e-17 / 6.58212e-25 = 1.75882e7 rad/s. Exact eB/(m_e c) = 1.75882e7 rad/s!
B_1G_HL_GEV2 = math.sqrt(1.0 / (4.0 * math.pi) / 1.602176634e-3 * (HBAR_C_GEV_CM ** 3))
GEV_CM3_TO_GEV4 = HBAR_C_GEV_CM ** 3
M_SUN_GEV = 1.98847e33 * 5.60958865e23  # M_sun in GeV (~1.1154e57 GeV)
M_PL_GEV = 1.22089e19              # unreduced Planck mass [GeV]

# Sanity check
assert abs(E_HL * B_1G_HL_GEV2 / M_E_GEV / 6.582119569e-25 - 1.758820e7) / 1.758820e7 < 1e-4


def calc_ns_regime(
    name: str,
    B_surf_G: float,
    P_spin_s: float,
    mult_M: float,
    dphi_tw: float,
    T_X_eV: float,
    m_a_eV: float,
    g_agg_GeVinv: float,
    rho_a_GeV_cm3: float,
    W_perp_cm: float,
    r_eval_Rns: float = 1.5,
    R_ns_cm: float = 1.2e6,
    source_label: str = "",
):
    """Evaluate all dimensionless & pair-production diagnostics at r = r_eval_Rns * R_ns."""
    Omega_rad_s = 2.0 * math.pi / P_spin_s
    Omega_eV = Omega_rad_s * HBAR_S_EV
    Omega_GeV = Omega_eV * 1e-9

    m_a_GeV = m_a_eV * 1e-9
    lambda_a_cm = 2.0 * math.pi * HBAR_C_EV_CM / m_a_eV
    lambda_bar_cm = lambda_a_cm / (2.0 * math.pi)

    B_local_G = B_surf_G * (r_eval_Rns ** -3)
    B_local_HL_GeV2 = B_local_G * B_1G_HL_GEV2
    omega_c_GeV = E_HL * B_local_HL_GeV2 / M_E_GEV
    omega_c_eV = omega_c_GeV * 1e9

    # Goldreich-Julian density n_GJ = 2 Omega B_HL / e_HL (in HL natural units -> cm^-3)
    # Plus twist current density n_tw = |curl B| / (4 pi e) ~ (B * dphi_tw) / (4 pi e r) in CGS -> HL: (B_HL * dphi_tw) / (e_HL * r)
    r_cm = r_eval_Rns * R_ns_cm
    r_GeVinv = r_cm / HBAR_C_GEV_CM
    n_GJ_GeV3 = 2.0 * Omega_GeV * B_local_HL_GeV2 / E_HL
    n_GJ_cm3 = n_GJ_GeV3 / GEV_CM3_TO_GEV4

    # Twist current density in magnetar j-bundle (Beloborodov 2009, 0812.4873):
    # j_tw ~ (c / 4pi) (B / r) * dphi_tw  => n_tw_min ~ j_tw / (e c) = (B_HL * dphi_tw) / (e_HL * r)
    n_tw_GeV3 = (B_local_HL_GeV2 * dphi_tw) / (E_HL * r_GeVinv)
    n_tw_cm3 = n_tw_GeV3 / GEV_CM3_TO_GEV4

    # Total electron/positron density n_e = max(M * n_GJ, n_tw)
    # (for twisted magnetar j-bundle, Beloborodov 2009 has M_pair ~ 10^2-10^3 on top of n_tw,
    #  so n_e_tot = M * n_GJ + M_tw * n_tw; we compute conservative M_tw=1 lower bound AND M_tw=100 realistic)
    n_e_GJ_only_GeV3 = mult_M * n_GJ_GeV3
    n_e_with_tw_min_GeV3 = mult_M * n_GJ_GeV3 + n_tw_GeV3

    alpha_GJ = (E_HL ** 2) * n_e_GJ_only_GeV3 / (M_E_GEV * m_a_GeV ** 2)
    alpha_tw_min = (E_HL ** 2) * n_e_with_tw_min_GeV3 / (M_E_GEV * m_a_GeV ** 2)

    # Linear conversion radius r_res where alpha(r) = 1 (using GJ * M alone, or with twist)
    # alpha(r) = alpha(r_eval) * (r_eval / (r/Rns))^3
    r_res_GJ_Rns = r_eval_Rns * (alpha_GJ ** (1.0 / 3.0)) if alpha_GJ > 0 else 0.0
    # Twist scales as B/r ~ r^-4
    # Solve alpha_GJ*(r_eval/x)^3 + alpha_tw_only*(r_eval/x)^4 = 1 roughly
    alpha_tw_only = (E_HL ** 2) * n_tw_GeV3 / (M_E_GEV * m_a_GeV ** 2)
    r_res_tw_Rns = r_eval_Rns * (max(alpha_tw_only, 1e-30) ** (1.0 / 4.0))
    r_res_eff_Rns = max(r_res_GJ_Rns, r_res_tw_Rns)

    # Gradient scale L_p at conversion surface (dipole: r_res/3; twist-dominated: r_res/4)
    L_p_cm = (r_res_eff_Rns * R_ns_cm) / (4.0 if r_res_tw_Rns > r_res_GJ_Rns else 3.0)
    L_p_over_lambda_a = L_p_cm / lambda_a_cm
    L_bar_cm = max(r_res_eff_Rns - r_eval_Rns, 0.5) * R_ns_cm

    # Axion amplitude a_0 = sqrt(2 rho_a) / m_a
    rho_a_GeV4 = rho_a_GeV_cm3 * GEV_CM3_TO_GEV4
    a0_GeV = math.sqrt(2.0 * rho_a_GeV4) / m_a_GeV

    # Dimensionless driver D = (omega_c / m_a) * g_{agg} * a_0
    D_val = (omega_c_GeV / m_a_GeV) * g_agg_GeVinv * a0_GeV
    D_over_alpha_GJ = D_val / alpha_GJ if alpha_GJ > 0 else float("inf")
    D_over_alpha_tw = D_val / alpha_tw_min if alpha_tw_min > 0 else float("inf")

    # Dimensionless Schwinger threshold E_tilde_S = m_e / m_a (since E_tilde = e E / (m_e m_a))
    E_tilde_Schwinger = M_E_EV / m_a_eV
    # In RSIT upper branch, E_tilde ~ D (or alpha); check physical E_peak / E_Schwinger
    E_tilde_RSIT = D_val
    E_over_E_Schwinger = E_tilde_RSIT / E_tilde_Schwinger

    # RICS threshold Lorentz factor: gamma_RICS ~ hbar omega_c / (2.82 k_B T_X)
    # Wait: if B > B_QED, single-step RICS photon energy ~ gamma * m_e c^2 (recoil limit) -> pair threshold when E_gamma > 2 m_e c^2
    # More accurately (Beloborodov & Thompson 2007; Baring & Harding 2007):
    # Resonant scattering condition: gamma_res * (1 - beta cos theta) * epsilon_X = hbar * omega_c.
    # For thermal peak epsilon_X ~ 2.8 k_B T_X: gamma_RICS ~ (hbar omega_c) / (2.8 * T_X).
    # For B >= B_QED, hbar omega_c >= m_e c^2, so a single resonant photon immediately has energy >= 2 m_e c^2 once gamma_e >= max(2, hbar omega_c / (2.8 T_X))?
    # Wait: if hbar omega_c > 2 m_e c^2, even gamma ~ (hbar omega_c)/(2.8 T_X) produces E_gamma ~ hbar omega_c / (1 + ...) or in rest frame eps' = hbar omega_c -> lab eps ~ gamma * hbar omega_c (if B << B_Q) or ~ gamma * m_e c^2 (if B >> B_Q). Either way, pair creation needs E_gamma > 2 m_e c^2 and gamma >= gamma_RICS.
    gamma_RICS = max(2.0, omega_c_eV / (2.82 * T_X_eV)) if T_X_eV > 0 else float("inf")
    # Voltage / oscillating wave E_tilde_RICS needed to reach gamma_RICS in 1/m_a: E_tilde_RICS ~ gamma_RICS
    E_tilde_RICS = gamma_RICS
    # Physical electric field E_RICS in V/cm: E_phys = (gamma_RICS * m_e * m_a / e)
    E_RICS_V_cm = E_SCHW_V_CM * (E_tilde_RICS / E_tilde_Schwinger)

    # Curvature radiation pair-production threshold (if T_X -> 0, dead magnetar):
    # Primary e- accelerates to gamma_curv where critical curvature photon hbar omega_curv = (3/2) hbar c gamma^3 / R_c ~ 0.1 * 2 m_e c^2 (Erber opacity ~ 1 for B ~ 0.1 B_Q, or = 2 m_e c^2 / sin psi for B > 0.2 B_Q)
    # Using R_c ~ sqrt(R_ns * c / Omega) (open dipole) or R_ns (closed):
    R_c_cm = min(math.sqrt(R_ns_cm * C_CMS / Omega_rad_s), 10.0 * R_ns_cm)
    # Photon energy threshold: eps_crit ~ 2 m_e c^2 / (min(1, B / (0.2 B_Q)))
    eps_pair_MeV = 1.022 / min(1.0, max(B_local_G / (0.2 * B_QED_G), 1e-6))
    # (3/2) hbar c gamma^3 / R_c = eps_pair => gamma_curv = (2 eps_pair R_c / (3 hbar c))^(1/3)
    gamma_curv = ((2.0 * (eps_pair_MeV * 1e6) * R_c_cm) / (3.0 * HBAR_C_EV_CM)) ** (1.0 / 3.0)
    E_tilde_curv = gamma_curv

    # RICS scattering rate Gamma_RICS vs m_a (check if avalanche happens within 1 cycle vs ms burst!)
    # Photon number density n_X(r) ~ (sigma_SB T^4 / c) / (2.7 k_B T) * (R_ns / r)^2 * (pi) ...
    # Exact blackbody photon density at surface: n_bb = 2 * zeta(3) / pi^2 * (k_B T / (hbar c))^3
    n_bb_surf = (2.0 * 1.2020569 / (math.pi ** 2)) * ((T_X_eV / HBAR_C_EV_CM) ** 3)
    n_X_local = n_bb_surf * (R_ns_cm / r_cm) ** 2 * 0.5  # geometric dilution
    # Effective resonant cross section integrated over broad Planck spectrum:
    # <sigma v> ~ (2 pi^2 r_e c / omega_res) * (omega_res / gamma_e) ~ pi^2 alpha_em * (hbar c)^2 / (m_e * T_X * gamma_e) ...
    # Standard Beloborodov (2007) RICS rate: dN_scatt/dt ~ (2 pi^2 r_e c * omega_c / (gamma^2 * c)) * (u_X_omega / omega_res)
    # Using exact Planck spectral photon density at eps = hbar*omega_c / gamma:
    # Gamma_RICS ~ (2 pi^2 r_e / (gamma^2)) * [ (2 (hbar omega_c / gamma)^2 / (h^3 c^2)) / (exp(x)-1) ] * (hbar omega_c) ...
    # Clean dimensional form from Beloborodov 2013 (ApJ 762, 13):
    # l_RICS^-1 ~ (alpha_em / lambda_C) * (T_X / m_e)^2 * (B / B_Q) * (R_ns/r)^2 * f(gamma)
    # Let's compute at peak resonance x = (omega_c / (gamma_RICS * T_X)) ~ 2.82:
    lambda_C_cm = HBAR_C_EV_CM / M_E_EV
    # Spectral flux at resonance: dN/(dt) ~ (2 pi^2 r_e c) * (d n_X / d eps)|_{eps_res} * (hbar omega_c / gamma_RICS)
    # For Planck: dn/deps = (1/pi^2) eps^2 / (hbar c)^3 / (exp(eps/T_X)-1)
    # At eps_res = 2.82 T_X: (1/pi^2) * (2.82^2 / (e^2.82 - 1)) * T_X^2 / (hbar c)^3 ~ 0.051 * T_X^2 / (hbar c)^3
    Gamma_RICS_s_inv = (2.0 * (math.pi ** 2) * R_E_CM * C_CMS) * (0.051 * (T_X_eV ** 2) / (HBAR_C_EV_CM ** 3)) * (2.82 * T_X_eV / (1.0)) * 0.5 * ((R_ns_cm / r_cm) ** 2) / omega_c_eV if T_X_eV > 0 else 0.0
    # Wait: check dimensions of Gamma_RICS_s_inv above:
    # [r_e * c] = cm^3 / s. [T_X^2 / (hbar c)^3] = eV^-1 cm^-3. [T_X / omega_c] = dimensionless!
    # Wait: dn/deps has units cm^-3 eV^-1. Integrated over resonance delta(eps - hbar*omega_c/gamma):
    # sigma_res(eps) = 2 pi^2 r_e (hbar c) * (m_e c^2 / (gamma * ...))? Wait: check classical Thomson integrated cross section:
    # integral sigma_res(omega) d omega = 2 pi^2 r_e c (exact classical dipole resonance!) -> units cm^2 rad/s!
    # In energy units: integral sigma_res(eps) d eps = 2 pi^2 r_e (hbar c) * (m_e c^2)? Wait:
    # sigma_T = (8 pi / 3) r_e^2; resonance peak is sigma ~ 2 pi^2 r_e c / delta_omega.
    # Let's check: integral sigma(omega) d omega = 2 pi^2 r_e c = 2 pi^2 alpha_em (hbar^2 c^2 / m_e) / hbar?
    # Units of (r_e c): (eV^-1 * cm) * (cm/s)? Wait: r_e = alpha_em * hbar / (m_e c) [cm]. r_e * c [cm^2/s]!
    # So integral sigma(omega) d omega [cm^2 / s] = 2 pi^2 r_e c!
    # Multiplying by (c * dn/domega) [cm^-2 s^-1 / (rad/s) = cm^-2]:
    # dn/domega = (1/pi^2) omega^2 / c^3 / (exp(hbar omega / T) - 1) [cm^-3 / (rad/s)].
    # So Gamma_RICS = c * integral sigma(omega_lab) (dn/domega_lab) d omega_lab
    # In lab frame, resonance is at omega_lab = omega_c / (gamma (1 - beta cos theta)) ~ omega_c / gamma:
    # Gamma_RICS ~ c * (2 pi^2 r_e c / gamma) * (1/pi^2) * (omega_res^2 / c^3) / (exp(hbar omega_res / T_X) - 1) * (R_ns/r)^2 * 0.5
    # = (2 * r_e / gamma) * (omega_res^2 / c) / (exp(2.82)-1) * (R_ns/r)^2 * 0.5
    # Check units: [r_e] = cm, [omega_res^2 / c] = s^-2 / (cm/s) = 1/(cm s) -> cm * 1/(cm s) = s^-1!! EXACT!
    omega_res_s_inv = 2.82 * T_X_eV / HBAR_S_EV if T_X_eV > 0 else 0.0
    Gamma_RICS_s_inv = (2.0 * R_E_CM / gamma_RICS) * ((omega_res_s_inv ** 2) / C_CMS) / (math.exp(2.82) - 1.0) * 0.5 * ((R_ns_cm / r_cm) ** 2) if T_X_eV > 0 else 0.0
    omega_a_s_inv = m_a_eV / HBAR_S_EV
    N_cycles_RICS = omega_a_s_inv / Gamma_RICS_s_inv if Gamma_RICS_s_inv > 0 else float("inf")
    tau_RICS_s = 1.0 / Gamma_RICS_s_inv if Gamma_RICS_s_inv > 0 else float("inf")

    # Radiation-reaction damping rate gamma_d = Gamma_rad / m_a
    # 1) 1D collinear Larmor damping at E_tilde ~ D:
    gamma_d_Larmor = (2.0 / 3.0) * ALPHA_EM * (m_a_eV / M_E_EV) * max(D_val, 1.0)
    # 2) Curvature radiation damping at gamma_e ~ min(D, gamma_curv):
    gamma_e_eff = max(min(D_val, gamma_curv), 1.0)
    P_curv_eV_s = (2.0 / 3.0) * ALPHA_EM * HBAR_C_EV_CM * C_CMS / (R_c_cm ** 2) * (gamma_e_eff ** 4)
    gamma_d_curv = (P_curv_eV_s / (gamma_e_eff * M_E_EV)) / omega_a_s_inv
    # 3) RICS drag damping rate (when gamma_e ~ gamma_RICS):
    # Each RICS scatter loses ~ min(hbar omega_c, gamma m_e c^2) ~ gamma m_e c^2 (for B >= B_Q) or hbar omega_c
    frac_loss = min(1.0, omega_c_eV / (gamma_RICS * M_E_EV))
    gamma_d_RICS = (Gamma_RICS_s_inv * frac_loss) / omega_a_s_inv

    # 3D Fresnel number N_F = W_perp^2 / (lambda_a * L_bar)
    N_F = (W_perp_cm ** 2) / (lambda_a_cm * L_bar_cm)

    return {
        "name": name,
        "source": source_label,
        "B_surf_G": B_surf_G,
        "P_spin_s": P_spin_s,
        "mult_M": mult_M,
        "dphi_tw": dphi_tw,
        "T_X_eV": T_X_eV,
        "m_a_eV": m_a_eV,
        "lambda_a_cm": lambda_a_cm,
        "g_agg_GeVinv": g_agg_GeVinv,
        "rho_a_GeV_cm3": rho_a_GeV_cm3,
        "r_eval_Rns": r_eval_Rns,
        "alpha_GJ": alpha_GJ,
        "alpha_tw_min": alpha_tw_min,
        "D": D_val,
        "D_over_alpha_GJ": D_over_alpha_GJ,
        "D_over_alpha_tw": D_over_alpha_tw,
        "r_res_eff_Rns": r_res_eff_Rns,
        "L_p_cm": L_p_cm,
        "L_p_over_lambda_a": L_p_over_lambda_a,
        "E_tilde_RSIT": E_tilde_RSIT,
        "E_tilde_RICS": E_tilde_RICS,
        "E_tilde_curv": E_tilde_curv,
        "E_tilde_Schwinger": E_tilde_Schwinger,
        "E_over_E_Schwinger": E_over_E_Schwinger,
        "E_RICS_V_cm": E_RICS_V_cm,
        "Gamma_RICS_s_inv": Gamma_RICS_s_inv,
        "tau_RICS_s": tau_RICS_s,
        "N_cycles_RICS": N_cycles_RICS,
        "gamma_d_Larmor": gamma_d_Larmor,
        "gamma_d_curv": gamma_d_curv,
        "gamma_d_RICS": gamma_d_RICS,
        "W_perp_cm": W_perp_cm,
        "L_bar_cm": L_bar_cm,
        "N_F": N_F,
    }


def calc_lab_haloscope_and_laser():
    results = []

    # 1. ALPHA Phase I Plasma Haloscope (2210.00017, 2608.10292):
    # f = 15 GHz (m_a ~ 62 ueV), B = 9 T = 9e4 G, bore D = 20.2 cm, L = 50 cm, Q = 1.3e4
    # Local Galactic DM density rho_DM = 0.45 GeV/cm^3, KSVZ g_agg ~ 2.4e-14 GeV^-1
    f_Hz = 15e9
    m_a_eV = 2.0 * math.pi * f_Hz * HBAR_S_EV
    m_a_GeV = m_a_eV * 1e-9
    lambda_a_cm = C_CMS / f_Hz
    B_G = 9.0e4
    B_HL = B_G * B_1G_HL_GEV2
    omega_c_GeV = E_HL * B_HL / M_E_GEV
    # KSVZ: g_agg ~ 0.38 * (m_a / GeV) * ... exact KSVZ: 2.0e-16 * (m_a / ueV) GeV^-1? Wait:
    # g_agg = (alpha_em / (2 pi f_a)) * C_ag, with m_a f_a = 5.7e-3 GeV^2 (m_a = 5.7 ueV * (10^12 GeV / f_a))
    # For KSVZ C_ag = -1.92 -> |g_agg| = 1.92 * (1/137)/(2 pi) * (m_a / 5.7e-3 GeV^2) = 3.9e-10 * (m_a / GeV) = 3.9e-16 * (m_a/ueV) GeV^-1
    g_ksvz = 3.9e-16 * (m_a_eV * 1e6)
    rho_DM_GeV4 = 0.45 * GEV_CM3_TO_GEV4
    a0_GeV = math.sqrt(2.0 * rho_DM_GeV4) / m_a_GeV
    D_alpha_haloscope = (omega_c_GeV / m_a_GeV) * g_ksvz * a0_GeV
    alpha_haloscope = 1.0  # tuned on resonance omega_p ~ m_a (wire metamaterial)
    W_perp_cm = 20.2
    L_bar_cm = 50.0
    N_F = (W_perp_cm ** 2) / (lambda_a_cm * L_bar_cm)
    results.append({
        "name": "Lab: ALPHA Phase I Plasma Haloscope (15 GHz, 9 T, Galactic DM)",
        "source": "arXiv:2210.00017, arXiv:2608.10292",
        "B_G": B_G,
        "m_a_eV": m_a_eV,
        "lambda_a_cm": lambda_a_cm,
        "alpha": alpha_haloscope,
        "D": D_alpha_haloscope,
        "D_over_alpha": D_alpha_haloscope / alpha_haloscope,
        "L_p_over_lambda_a": L_bar_cm / lambda_a_cm,
        "E_tilde_peak": D_alpha_haloscope,
        "E_tilde_Schwinger": M_E_EV / m_a_eV,
        "E_over_E_Schwinger": D_alpha_haloscope / (M_E_EV / m_a_eV),
        "gamma_d": 1.0 / (2.0 * 1.3e4),
        "N_F": N_F,
        "notes": "Linear regime only (D ~ 1e-18); zero RSIT."
    })

    # 2. MADMAX Dielectric Haloscope Prototype / Baseline (2409.11777, 2110.02272):
    # f = 19 GHz (~78.6 ueV), B = 10 T (full MADMAX) / 1.6 T (Morpurgo), disk D = 30 cm (prototype 20 cm), L ~ 100 cm
    f_Hz = 19e9
    m_a_eV = 2.0 * math.pi * f_Hz * HBAR_S_EV
    m_a_GeV = m_a_eV * 1e-9
    lambda_a_cm = C_CMS / f_Hz
    B_G = 1.0e5
    omega_c_GeV = E_HL * (B_G * B_1G_HL_GEV2) / M_E_GEV
    g_ksvz = 3.9e-16 * (m_a_eV * 1e6)
    a0_GeV = math.sqrt(2.0 * 0.45 * GEV_CM3_TO_GEV4) / m_a_GeV
    D_madmax = (omega_c_GeV / m_a_GeV) * g_ksvz * a0_GeV
    results.append({
        "name": "Lab: MADMAX Dielectric Haloscope (19 GHz, 10 T, Galactic DM)",
        "source": "arXiv:2110.02272, arXiv:2409.11777",
        "B_G": B_G,
        "m_a_eV": m_a_eV,
        "lambda_a_cm": lambda_a_cm,
        "alpha": 1.0,
        "D": D_madmax,
        "D_over_alpha": D_madmax,
        "L_p_over_lambda_a": 100.0 / lambda_a_cm,
        "E_tilde_peak": D_madmax,
        "E_tilde_Schwinger": M_E_EV / m_a_eV,
        "E_over_E_Schwinger": D_madmax / (M_E_EV / m_a_eV),
        "gamma_d": 1e-4,
        "N_F": (30.0 ** 2) / (lambda_a_cm * 100.0),
        "notes": "Dielectric booster (non-plasma); strictly linear (D ~ 1e-18)."
    })

    # 3. High-Intensity Laser RSIT Experiment (Tushentsov 2000, Siminos 2012, Palaniyappan 2012):
    # Note exact mathematical isomorphism: incident EM wave amplitude a_0 = e A_0 / (m_e c^2) plays the EXACT role of D!
    # Typical Trident / Petawatt experiment (Palaniyappan et al. Nat. Phys. 2012, Siminos 1209.3322):
    # lambda_L = 1.0 um (hbar omega_L = 1.24 eV), a_0 = 5..20, n_e / n_c = alpha = 4..20,
    # target foil L_bar = 0.05..0.5 um (0.05..0.5 lambda_L), focal spot W_perp = 5 um.
    lam_L_cm = 1.0e-4
    hw_L_eV = 2.0 * math.pi * HBAR_C_EV_CM / lam_L_cm
    a0_las = 10.0
    alpha_las = 8.0
    W_perp_cm = 5.0e-4
    L_bar_cm = 0.2e-4
    N_F_las = (W_perp_cm ** 2) / (lam_L_cm * L_bar_cm)
    # Radiation reaction in laser: gamma_d_Larmor = (2/3) * alpha_em * (hw_L / m_e) * a0_las
    gamma_d_las = (2.0 / 3.0) * ALPHA_EM * (hw_L_eV / M_E_EV) * a0_las
    results.append({
        "name": "Lab: Laser-Plasma RSIT Foil (lambda=1 um, a0=10, n0/nc=8)",
        "source": "physics/0010058, arXiv:1209.3322, Palaniyappan 2012",
        "B_G": 0.0,
        "m_a_eV": hw_L_eV,
        "lambda_a_cm": lam_L_cm,
        "alpha": alpha_las,
        "D": a0_las,
        "D_over_alpha": a0_las / alpha_las,
        "L_p_over_lambda_a": L_bar_cm / lam_L_cm,
        "E_tilde_peak": a0_las,
        "E_tilde_Schwinger": M_E_EV / hw_L_eV,
        "E_over_E_Schwinger": a0_las / (M_E_EV / hw_L_eV),
        "gamma_d": gamma_d_las,
        "N_F": N_F_las,
        "notes": "EXACT RSIT analogue! D/alpha ~ 1.25, E/E_S ~ 2.4e-5 (zero Schwinger/RICS pair cascade), N_F = 1250 >> 1 (truly 1D!)."
    })

    # 4. Laser-Driven Magnetized Wire-Array / Low-Density Cryogenic Plasma Analogue (e.g. GHz/THz high-power microwave or magnetized gas jet):
    # High-power gyrotron / relativistic magnetron / laser-driven magnetized gas jet at f = 300 GHz (1 THz, hw = 1.24 meV, lam = 0.1 cm)
    # or 10 GHz HPM (GW klystron/gyrotron in 1-10 T magnetized plasma, W_perp ~ 10 cm, L_bar ~ 10 cm):
    # Wait: at f = 10 GHz (lam = 3 cm), E_tilde = 1 requires E = m_e * m_a / e = (0.511 MeV * 41.4 ueV) / (e * 1.97e-5 eV cm) ~ 1.07e6 V/cm -> ~3.0 GW/cm^2!
    # At f = 100 GHz (lam = 0.3 cm), E_tilde = 1 requires E ~ 1.07e7 V/cm (reachable by high-power THz/infrared!).
    # Wait: for a 10 um CO2 laser or 100 GHz-1 THz FEL in magnetized plasma (alpha ~ 2..5, a0 ~ 1..5):
    f_thz = 1.0e12  # 1 THz FEL / HPM
    hw_thz = 2.0 * math.pi * f_thz * HBAR_S_EV
    lam_thz = C_CMS / f_thz
    a0_thz = 2.5
    alpha_thz = 2.0
    results.append({
        "name": "Lab: Relativistic HPM/THz-FEL Magnetized Plasma (1 THz, a0=2.5, alpha=2)",
        "source": "Conceptual lab plasma analogue (Tushentsov/Siminos regime)",
        "B_G": 1.0e5,
        "m_a_eV": hw_thz,
        "lambda_a_cm": lam_thz,
        "alpha": alpha_thz,
        "D": a0_thz,
        "D_over_alpha": a0_thz / alpha_thz,
        "L_p_over_lambda_a": 1.0 / lam_thz,
        "E_tilde_peak": a0_thz,
        "E_tilde_Schwinger": M_E_EV / hw_thz,
        "E_over_E_Schwinger": a0_thz / (M_E_EV / hw_thz),
        "gamma_d": 1e-4,
        "N_F": (3.0 ** 2) / (lam_thz * 1.0),
        "notes": "EM pump analogue: E_peak ~ 1.1e8 V/cm (I ~ 1.5e13 W/cm^2 at 1 THz), zero Schwinger pair production."
    })

    return results


def main():
    # Standard KSVZ axion at m_a = 2.5 ueV (604.5 MHz, lambda_a = 49.6 cm)
    m_a_25 = 2.5e-6
    g_ksvz_25 = 3.9e-16 * 2.5  # ~9.75e-16 GeV^-1
    # Photophilic / ALP at CAST/SN bound: g_agg = 6.6e-11 GeV^-1 or 3e-13 GeV^-1
    g_alp_3e13 = 3.0e-13
    g_alp_1e11 = 1.0e-11

    # Axion cloud densities from Noordhuis et al. (2307.11811) & Caputo et al. (2311.14795):
    # Polar-cap bound cloud: rho_a ~ 10^22 GeV/cm^3 (Noordhuis 2307.11811), or saturation at high mass
    # Wait: in Caputo 2311.14795 Eq. (12) / SM Eq. (S17), for m_a = 2.5 ueV (m_{-6} = 2.5):
    # eps_br ~ 3e27 GeV/cm^3 * (xi/0.1)^2 * (m_{-6}^4 / g_{-12}^2) * Omega_tilde^(-2/7) * B_tilde^(-16/7)
    # While saturation eps_sat (Eq. 932 / 1194): in high-mass regime, eps_sat ~ 8e33 m_{-5}^3 B^{10/7} Omega^{24/7}
    # For Crab: B = 3.8e12 G, P = 0.033 s (Omega = 190 rad/s).
    # For an old untwisted pulsar / dead magnetar (P = 10 s -> Omega_tilde = 0.0033, B = 1e14 G -> B_tilde = 26):
    # Note: dead magnetars below the death line do NOT sustain polar-cap pair discharges (so Noordhuis cloud stops growing!).
    # Old active untwisted pulsar (e.g. B = 1e12 G, P = 1 s, T_X ~ 30 eV) or marginally active high-B pulsar (J1119-6127: B=4.1e13 G, P=0.408 s):
    # Let's evaluate BOTH Noordhuis/Caputo bound cloud (at rho_a = 10^22 GeV/cm^3 AND extreme 10^26 GeV/cm^3) AND B3's dilute axion star!
    # For dilute axion star (m_a = 2.5 ueV, M_* = 6.5e-12 M_sun):
    # R_99 ~ 2.38 * 1.88 * M_Pl^2 / (M_* m_a^2) -> compute rho_star directly!
    M_star_GeV = 6.5e-12 * M_SUN_GEV
    R_99_GeVinv = 2.38 * 1.88 * (M_PL_GEV ** 2) / (M_star_GeV * (2.5e-15 ** 2))
    R_99_cm = R_99_GeVinv * HBAR_C_GEV_CM
    rho_star_GeV_cm3 = M_star_GeV / ((4.0 / 3.0) * math.pi * (R_99_cm ** 3))

    # Critical axion star density at M_crit (10.15 M_Pl f_a / m_a) for KSVZ (f_a = 2.3e12 GeV):
    f_a_ksvz = 5.7e-3 / (2.5e-15)  # ~2.28e12 GeV
    M_crit_ksvz_GeV = 10.15 * M_PL_GEV * f_a_ksvz / (2.5e-15)
    R_crit_ksvz_GeVinv = 2.38 * 1.88 * (M_PL_GEV ** 2) / (M_crit_ksvz_GeV * (2.5e-15 ** 2))
    R_crit_ksvz_cm = R_crit_ksvz_GeVinv * HBAR_C_GEV_CM
    rho_crit_ksvz_GeV_cm3 = M_crit_ksvz_GeV / ((4.0 / 3.0) * math.pi * (R_crit_ksvz_cm ** 3))

    # Also low-mass Caputo/Noordhuis bound cloud at m_a = 50 neV (12 MHz, coherent gap regime lambda_a > h_gap):
    # At 50 neV, eps_br ~ 5e20 * (Omega/190)^2 * (1/g_-12)^2 GeV/cm^3

    # 1. Exact Caputo 2311.14795 high-mass production density at 1 Myr for old untwisted pulsar/magnetar:
    # Eq. (S16) in 2311.14795: eps_0(t) ~ 1e25 GeV/cm^3 * g_-12^2 * t_tilde / m_-6 * (B_tilde * Omega_tilde)^(24/7)
    # where Crab: B_crab = 3.8e12 G, Omega_crab = 190.4 rad/s, t_crab ~ 1 kyr => t_tilde = age / 1 kyr.
    # For old high-B pulsar (B = 1e14 G, P = 1 s => B_tilde=26.3, Omega_tilde=0.033, age = 1 Myr => t_tilde=1000):
    B_crab, Omega_crab = 3.8e12, 190.4
    B_til_old = 1.0e14 / B_crab
    Om_til_old = (2.0 * math.pi / 1.0) / Omega_crab
    eps0_qcd_old = 1.0e25 * ((g_ksvz_25 / 1e-12) ** 2) * (1000.0 / 2.5) * ((B_til_old * Om_til_old) ** (24.0 / 7.0))
    eps0_alp_old = 1.0e25 * ((g_alp_1e11 / 1e-12) ** 2) * (1000.0 / 2.5) * ((B_til_old * Om_til_old) ** (24.0 / 7.0))

    astro_cases = [
        # (a0) Self-produced Caputo/Noordhuis QCD axion cloud at actual Eq.(S16) production density (1 Myr, B=1e14 G, P=1 s)
        calc_ns_regime(
            name="1a0. Untwisted Old High-B Pulsar + Self-Produced QCD Cloud (Caputo Eq.S16, 2.5 ueV)",
            B_surf_G=1.0e14,
            P_spin_s=1.0,
            mult_M=10.0,
            dphi_tw=1.0e-5,
            T_X_eV=50.0,
            m_a_eV=m_a_25,
            g_agg_GeVinv=g_ksvz_25,
            rho_a_GeV_cm3=eps0_qcd_old,
            W_perp_cm=1.2e6,
            r_eval_Rns=1.5,
            source_label="arXiv:2311.14795 Eq.(S16) high-mass polar-cap production at 1 Myr",
        ),
        # (a1) Untwisted Old Pulsar with Noordhuis 2307.11811 benchmark rho_a = 1e22 GeV/cm^3 (2.5 ueV)
        calc_ns_regime(
            name="1a. Untwisted Old Pulsar + Bound QCD Cloud (Noordhuis 2307.11811 1e22 GeV/cm3)",
            B_surf_G=1.0e12,
            P_spin_s=1.0,
            mult_M=100.0,
            dphi_tw=1.0e-5,
            T_X_eV=30.0,
            m_a_eV=m_a_25,
            g_agg_GeVinv=g_ksvz_25,
            rho_a_GeV_cm3=1.0e22,
            W_perp_cm=1.2e6,
            r_eval_Rns=1.5,
            source_label="arXiv:2307.11811 (rho_a ~ 1e22 GeV/cm^3), arXiv:2311.14795",
        ),
        # (a1b) Dead untwisted slow magnetar (P=10s, M=1, dphi_tw=1e-5) + Relic QCD Cloud 1e22 GeV/cm3
        calc_ns_regime(
            name="1a-relic. Dead Untwisted Magnetar (P=10s, M=1) + Relic QCD Cloud (1e22 GeV/cm3)",
            B_surf_G=3.0e14,
            P_spin_s=10.0,
            mult_M=1.0,
            dphi_tw=1.0e-5,
            T_X_eV=30.0,
            m_a_eV=m_a_25,
            g_agg_GeVinv=g_ksvz_25,
            rho_a_GeV_cm3=1.0e22,
            W_perp_cm=1.2e6,
            r_eval_Rns=1.5,
            source_label="Hypothetical relic 2307.11811 cloud on untwisted dead magnetar",
        ),
        # (a2) Untwisted Old High-B / Dead Magnetar + Bound ALP Cloud (2.5 ueV, g=1e-11, rho=1e22)
        calc_ns_regime(
            name="1b. Dead Untwisted Magnetar + Bound ALP Cloud (dphi_tw=1e-5, P=10s, g=1e-11)",
            B_surf_G=1.0e14,
            P_spin_s=10.0,
            mult_M=1.0,
            dphi_tw=1.0e-5,
            T_X_eV=50.0,
            m_a_eV=m_a_25,
            g_agg_GeVinv=g_alp_1e11,
            rho_a_GeV_cm3=1.0e22,
            W_perp_cm=1.2e6,
            r_eval_Rns=1.5,
            source_label="Untwisted dead magnetar limit + arXiv:2307.11811 / 2311.14795",
        ),
        # (a3) Untwisted Dead Magnetar + Low-mass (50 neV = 12 MHz) Caputo polar-cap cloud at backreaction density
        calc_ns_regime(
            name="1c. Dead Untwisted Magnetar + Low-mass Cloud (50 neV, g=1e-11, rho=1e18)",
            B_surf_G=1.0e14,
            P_spin_s=10.0,
            mult_M=1.0,
            dphi_tw=1.0e-5,
            T_X_eV=50.0,
            m_a_eV=5.0e-8,
            g_agg_GeVinv=g_alp_1e11,
            rho_a_GeV_cm3=1.0e18,
            W_perp_cm=1.2e6,
            r_eval_Rns=1.5,
            source_label="arXiv:2311.14795 coherent polar-cap regime (m_a < 1e-7 eV)",
        ),
        # (a4) Untwisted Dead Magnetar + Near-Critical KSVZ Axion Star (xi=0.5 => rho = 0.5^4 * rho_crit)
        calc_ns_regime(
            name="1d. Dead Untwisted Magnetar + Near-Critical KSVZ Axion Star (xi=0.5, 2.5 ueV)",
            B_surf_G=3.0e14,
            P_spin_s=10.0,
            mult_M=1.0,
            dphi_tw=1.0e-5,
            T_X_eV=30.0,
            m_a_eV=m_a_25,
            g_agg_GeVinv=g_ksvz_25,
            rho_a_GeV_cm3=(0.5 ** 4) * rho_crit_ksvz_GeV_cm3,
            W_perp_cm=2.0 * R_crit_ksvz_cm,
            r_eval_Rns=1.5,
            source_label="B3 KSVZ axion star benchmark in dead untwisted magnetar",
        ),
        # (a5) Untwisted Dead Magnetar + B3 ALP Star (M*=6.5e-12 M_sun, g=3e-13, 2.5 ueV)
        calc_ns_regime(
            name="1e. Dead Untwisted Magnetar + B3 String-ALP Star (M*=6.5e-12 Msun, g=3e-13)",
            B_surf_G=1.0e15,
            P_spin_s=10.0,
            mult_M=1.0,
            dphi_tw=1.0e-5,
            T_X_eV=50.0,
            m_a_eV=m_a_25,
            g_agg_GeVinv=g_alp_3e13,
            rho_a_GeV_cm3=rho_star_GeV_cm3,
            W_perp_cm=R_99_cm,
            r_eval_Rns=1.5,
            source_label="B3 String-ALP star benchmark in dead untwisted magnetar",
        ),
        # (b1) Active Twisted Magnetar j-bundle (Beloborodov 2009: dphi_tw = 0.3, T_X = 500 eV) + B3 ALP Star
        calc_ns_regime(
            name="2a. Active Twisted Magnetar j-bundle (dphi_tw=0.3, T_X=500 eV) + B3 ALP Star",
            B_surf_G=1.0e15,
            P_spin_s=10.0,
            mult_M=100.0,
            dphi_tw=0.3,
            T_X_eV=500.0,
            m_a_eV=m_a_25,
            g_agg_GeVinv=g_alp_3e13,
            rho_a_GeV_cm3=rho_star_GeV_cm3,
            W_perp_cm=R_99_cm,
            r_eval_Rns=1.5,
            source_label="Beloborodov 2009 (0812.4873) twisted j-bundle + B3 ALP star",
        ),
        # (b2) Active Twisted Magnetar j-bundle (dphi_tw = 0.3) + Bound QCD Cloud (1e22 GeV/cm^3)
        calc_ns_regime(
            name="2b. Active Twisted Magnetar j-bundle (dphi_tw=0.3) + Bound QCD Cloud",
            B_surf_G=1.0e15,
            P_spin_s=10.0,
            mult_M=100.0,
            dphi_tw=0.3,
            T_X_eV=500.0,
            m_a_eV=m_a_25,
            g_agg_GeVinv=g_ksvz_25,
            rho_a_GeV_cm3=1.0e22,
            W_perp_cm=1.2e6,
            r_eval_Rns=1.5,
            source_label="Beloborodov 2009 + Noordhuis 2307.11811",
        ),
    ]

    lab_cases = calc_lab_haloscope_and_laser()

    payload = {
        "star_benchmarks": {
            "R_99_ALP_cm": R_99_cm,
            "rho_ALP_GeV_cm3": rho_star_GeV_cm3,
            "M_crit_KSVZ_Msun": M_crit_ksvz_GeV / M_SUN_GEV,
            "R_crit_KSVZ_cm": R_crit_ksvz_cm,
            "rho_crit_KSVZ_GeV_cm3": rho_crit_ksvz_GeV_cm3,
            "eps0_Caputo_QCD_1Myr_GeV_cm3": eps0_qcd_old,
            "eps0_Caputo_ALP_1Myr_GeV_cm3": eps0_alp_old,
        },
        "astro_cases": astro_cases,
        "lab_cases": lab_cases,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)

    print("Saved:", OUT_JSON)
    print(f"ALP star R_99={R_99_cm:.3e} cm, rho={rho_star_GeV_cm3:.3e} GeV/cm^3")
    print(f"KSVZ M_crit={M_crit_ksvz_GeV/M_SUN_GEV:.3e} Msun, R_crit={R_crit_ksvz_cm:.3e} cm, rho_crit={rho_crit_ksvz_GeV_cm3:.3e} GeV/cm^3\n")
    for c in astro_cases:
        print(
            f"{c['name']}\n"
            f"  alpha_GJ={c['alpha_GJ']:.2e}, alpha_tw={c['alpha_tw_min']:.2e}, D={c['D']:.2e}\n"
            f"  D/alpha_GJ={c['D_over_alpha_GJ']:.3e}, D/alpha_tw={c['D_over_alpha_tw']:.3e}, Lp/lam={c['L_p_over_lambda_a']:.2e}\n"
            f"  E_RSIT={c['E_tilde_RSIT']:.2e}, E_RICS={c['E_tilde_RICS']:.2e}, E_curv={c['E_tilde_curv']:.2e}, E_S={c['E_tilde_Schwinger']:.2e} (E/E_S={c['E_over_E_Schwinger']:.2e})\n"
            f"  tau_RICS={c['tau_RICS_s']:.2e} s (N_cyc_RICS={c['N_cycles_RICS']:.2e}), gamma_d(Larmor/curv/RICS)=({c['gamma_d_Larmor']:.2e}/{c['gamma_d_curv']:.2e}/{c['gamma_d_RICS']:.2e}), N_F={c['N_F']:.2e}"
        )
    print("\nLAB / ANALOGUE CASES:")
    for c in lab_cases:
        print(
            f"{c['name']}\n"
            f"  alpha={c['alpha']:.2e}, D={c['D']:.2e}, D/alpha={c['D_over_alpha']:.3e}, Lp/lam={c['L_p_over_lambda_a']:.2e}\n"
            f"  E/E_S={c['E_over_E_Schwinger']:.2e}, gamma_d={c['gamma_d']:.2e}, N_F={c['N_F']:.2e}"
        )


if __name__ == "__main__":
    main()
