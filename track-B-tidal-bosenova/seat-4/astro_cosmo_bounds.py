"""
Seat B4 (Blind Red Team Adversary) - Track B
Script 2: Astrophysical, Cosmological, Timescale, Lasing, Tidal-Capture, and Rate Killers.

Strict hardware caps: CPU only, max 4 threads, RAM < 2 GB.
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import numpy as np
import json

# Physical constants (CGS & natural GeV units)
HBAR_C_GEV_CM = 1.973269804e-14      # GeV * cm
HBAR_EV_S     = 6.582119569e-16      # eV * s
C_CGS         = 2.99792458e10        # cm / s
G_CGS         = 6.67430e-8           # cm^3 g^-1 s^-2
M_PL_GEV      = 1.220890e19          # GeV (unreduced 1/sqrt(G))
GEV_TO_G      = 1.78266192e-24       # g / GeV
GEV_TO_ERG    = 1.602176634e-3       # erg / GeV
M_SUN_G       = 1.98847e33           # g
ALPHA_EM      = 1.0 / 137.035999
KPC_CM        = 3.08567758e21        # cm
MPC_CM        = 3.08567758e24        # cm
GPC_CM        = 3.08567758e27        # cm
YR_S          = 3.15576e7            # s

# QCD axion relation: m_a * f_a = (75.5 MeV)^2 = 5.70e-3 GeV^2 (Gorghetto & Villadoro 2019)
QCD_MA_FA_GEV2 = (0.0755)**2

def axion_star_props(m_a_eV, f_a_GeV, M_c_Msun=1.4):
    """
    Exact critical-mass (M = M_crit) dilute axion star properties (Levkov et al. 2017; Chavanis 2011):
      M_crit = 10.12 * f_a * M_Pl / m_a
      R_99   = 0.55  * M_Pl / (m_a * f_a)
      R_star (Gaussian core scale) = sqrt(3/(32*pi)) * M_Pl / (m_a * f_a) = 0.17275 * M_Pl / (m_a * f_a)
    """
    m_GeV = m_a_eV * 1e-9
    M_crit_GeV = 10.12 * f_a_GeV * M_PL_GEV / m_GeV
    M_crit_g = M_crit_GeV * GEV_TO_G
    M_crit_Msun = M_crit_g / M_SUN_G
    E_rest_erg = M_crit_g * C_CGS**2

    R_star_cm = 0.17275 * (M_PL_GEV / (m_GeV * f_a_GeV)) * HBAR_C_GEV_CM
    R_99_cm = 0.55 * (M_PL_GEV / (m_GeV * f_a_GeV)) * HBAR_C_GEV_CM
    R_star_km = R_star_cm / 1e5
    R_99_km = R_99_cm / 1e5

    # Core mean density rho_bar = M_crit / (pi^{3/2} R_star^3) (central Gaussian density!)
    rho_center_cgs = M_crit_g / ((np.pi**1.5) * (R_star_cm**3))
    rho_99_cgs = M_crit_g / ((4.0/3.0) * np.pi * (R_99_cm**3))

    # Dynamical / free-fall timescale and quantum timescale
    tau_ff_s = 1.0 / np.sqrt(G_CGS * rho_center_cgs)
    # Exact Gaussian t_* = (2*pi)^{1/4} * sqrt(R_*^3 / (G M_crit))
    t_star_s = (2.0 * np.pi)**0.25 * np.sqrt(R_star_cm**3 / (G_CGS * M_crit_g))
    # Quantum time m R_*^2 / hbar
    tau_q_s = (m_a_eV / HBAR_EV_S) * (R_star_cm / C_CGS)**2

    # Escape velocity & binding energy
    v_esc_kms = np.sqrt(2.0 * G_CGS * M_crit_g / R_star_cm) / 1e5
    E_bind_erg = G_CGS * M_crit_g**2 / (np.sqrt(2.0 * np.pi) * R_star_cm)

    # Roche radius around compact object M_c:
    # From exact 2D Gaussian pure tidal threshold at mu ~ 0.90: roche_param = sqrt(2*pi)*Omega^2*R_+^3/(G M) ~ 0.15
    # Using classical conservative Roche radius R_Roche = R_99 * (2 M_c / M_crit)^{1/3}
    # and core Roche radius R_Roche_core = R_* * (2 M_c / (0.15/sqrt(2*pi) * M_crit))^{1/3}
    M_c_g = M_c_Msun * M_SUN_G
    R_roche_core_cm = R_star_cm * (2.0 * M_c_g / (0.06 * M_crit_g))**(1.0/3.0)
    R_roche_99_cm = R_99_cm * (2.0 * M_c_g / M_crit_g)**(1.0/3.0)
    P_orb_roche_s = 2.0 * np.pi * np.sqrt(R_roche_99_cm**3 / (G_CGS * M_c_g))

    # Radio emission frequencies
    nu_conv_MHz = (m_a_eV / (2.0 * np.pi * HBAR_EV_S)) / 1e6     # a -> gamma
    nu_decay_MHz = 0.5 * nu_conv_MHz                             # a -> gamma gamma

    # Standard QCD coupling g_agg_QCD ~ (alpha / (2*pi*f_a)) * 1.92
    g_agg_QCD = (ALPHA_EM / (2.0 * np.pi * f_a_GeV)) * 1.92
    # Parametric lasing optical depth tau_PR ~ (1/4) * g_agg * f_a * (m_a * R_core ~ 4) ~ g_agg * f_a
    # Exact Levkov et al. (2020) threshold for parametric decay in collapsing axion star: g_agg * f_a >= 0.5 - 2.0
    tau_PR_QCD = g_agg_QCD * f_a_GeV

    # Misalignment relic density (T-independent ALP mass):
    # Omega_a h^2 ~ 0.12 * (m_a / 1e-22 eV)^{1/2} * (f_a * theta_i / 1e17 GeV)^2  (for T_osc > QCD, roughly; more accurately g_*(T_osc)~100)
    # Using exact Marsh (2016) Eq. (20): Omega_a h^2 = 0.12 * (m_a / 4.7e-19 eV)^{1/2} * (f_a / 1e16 GeV)^2 * theta_i^2
    # Wait: verify at m_a = 1e-22 eV, f_a = 1e17 GeV -> (1e-22/4.7e-19)^0.5 * 100 = 0.0146 * 100 = 1.46 -> Marsh gives ~0.12 at f_a=3e16!
    # Standard formula (Arias et al. 2012, JCAP 06, 013 Eq. 2.13):
    # Omega_a h^2 = 0.16 * (m_a / 1e-6 eV)^{1/2} * (f_a / 1e11 GeV)^2 * theta_i^2 * (g_*/100)^{-1/4}?
    # Let's check Arias et al. 2012 exact Eq (2.13):
    # Omega_ALP h^2 = 0.12 * (m_a / 1e-6 eV)^{1/2} * (f_a * theta_i / 3.8e11 GeV)^2  (Wait! Let's derive from scratch!)
    # Derivation from scratch:
    # 3 H(T_osc) = m_a, H(T) = 1.66 * sqrt(g_*) * T^2 / M_Pl
    # => T_osc = sqrt( m_a * M_Pl / (5 * sqrt(g_*)) )
    # Entropy s(T) = (2*pi^2/45) g_{*S} T^3, s_0 = 2891 cm^-3, rho_crit/h^2 = 1.0537e-5 GeV cm^-3
    # rho_a(T_osc) = 0.5 * m_a^2 * f_a^2 * theta_i^2
    # rho_a,0 = rho_a(T_osc) * (s_0 / s(T_osc))
    g_star = 80.0 if m_a_eV > 1e-9 else 10.75
    T_osc_GeV = np.sqrt(m_GeV * M_PL_GEV / (5.0 * np.sqrt(g_star)))
    s_osc_GeV3 = (2.0 * np.pi**2 / 45.0) * g_star * (T_osc_GeV**3)
    s_0_GeV3 = 2891.2 * (HBAR_C_GEV_CM**3)
    rho_crit_h2_GeV4 = 1.0537e-5 * (HBAR_C_GEV_CM**3)
    rho_a0_GeV4 = 0.5 * (m_GeV**2) * (f_a_GeV**2) * (s_0_GeV3 / s_osc_GeV3)
    Omega_ALP_h2_theta1 = rho_a0_GeV4 / rho_crit_h2_GeV4

    # Encounter rates in a Milky-Way-like galaxy (rho_DM = 0.4 GeV/cm^3, v_rel = 220 km/s, f_AS = 1.0 optimistic!)
    # N_NS = 1e9 (all NSs), N_mag = 1e3 (active magnetars), n_gal = 1e7 Gpc^-3
    rho_DM_g_cm3 = 0.4 * GEV_TO_G
    n_AS_cm3 = rho_DM_g_cm3 / M_crit_g   # assuming f_AS = 1.0 (100% DM in M_crit stars!)
    v_rel_cms = 220e5
    # Gravitationally focused cross-section sigma = pi * r_p^2 * (1 + 2 G M_c / (r_p v^2))
    r_mag_cm = 100e5  # 100 km magnetosphere conversion zone
    sigma_mag = np.pi * r_mag_cm**2 * (1.0 + 2.0 * G_CGS * M_c_g / (r_mag_cm * v_rel_cms**2))
    sigma_roche = np.pi * R_roche_99_cm**2 * (1.0 + 2.0 * G_CGS * M_c_g / (R_roche_99_cm * v_rel_cms**2))

    # Volumetric encounter rate [Gpc^-3 yr^-1] for N_NS = 1e9/gal and N_mag = 1e3/gal (n_gal = 1e7 Gpc^-3)
    n_gal_Gpc3 = 1e7
    rate_NS_roche_Gpc3_yr = n_gal_Gpc3 * 1e9 * (n_AS_cm3 * sigma_roche * v_rel_cms * YR_S)
    rate_mag_roche_Gpc3_yr = n_gal_Gpc3 * 1e3 * (n_AS_cm3 * sigma_roche * v_rel_cms * YR_S)
    rate_mag_magzone_Gpc3_yr = n_gal_Gpc3 * 1e3 * (n_AS_cm3 * sigma_mag * v_rel_cms * YR_S)
    rate_NS_magzone_Gpc3_yr = n_gal_Gpc3 * 1e9 * (n_AS_cm3 * sigma_mag * v_rel_cms * YR_S)

    return {
        "m_a_eV": m_a_eV,
        "f_a_GeV": f_a_GeV,
        "nu_conv_MHz": nu_conv_MHz,
        "nu_decay_MHz": nu_decay_MHz,
        "M_crit_Msun": M_crit_Msun,
        "M_crit_g": M_crit_g,
        "E_rest_erg": E_rest_erg,
        "E_bind_erg": E_bind_erg,
        "R_star_km": R_star_km,
        "R_99_km": R_99_km,
        "rho_center_cgs": rho_center_cgs,
        "tau_ff_s": tau_ff_s,
        "t_star_s": t_star_s,
        "tau_q_s": tau_q_s,
        "v_esc_kms": v_esc_kms,
        "capture_ratio_vrel2_vesc2": (220.0 / v_esc_kms)**2,
        "R_roche_99_km": R_roche_99_cm / 1e5,
        "P_orb_roche_s": P_orb_roche_s,
        "tau_PR_QCD": tau_PR_QCD,
        "Omega_ALP_h2_theta1": Omega_ALP_h2_theta1,
        "rate_NS_roche_Gpc3_yr_fAS1": rate_NS_roche_Gpc3_yr,
        "rate_mag_roche_Gpc3_yr_fAS1": rate_mag_roche_Gpc3_yr,
        "rate_NS_magzone_Gpc3_yr_fAS1": rate_NS_magzone_Gpc3_yr,
        "rate_mag_magzone_Gpc3_yr_fAS1": rate_mag_magzone_Gpc3_yr,
    }

def main():
    benchmarks = [
        ("QCD_axion_decay_600MHz", 5.0e-6, QCD_MA_FA_GEV2 / 5.0e-15),
        ("QCD_axion_conv_600MHz",  2.5e-6, QCD_MA_FA_GEV2 / 2.5e-15),
        ("QCD_axion_20ueV",        2.0e-5, QCD_MA_FA_GEV2 / 2.0e-14),
        ("ALP_600MHz_fa1e10_CAST", 5.0e-6, 1.5e10),
        ("ALP_600MHz_fa1e11",      5.0e-6, 1.0e11),
        ("ALP_600MHz_fa1e13_t5s",  5.0e-6, 1.0e13),
        ("ALP_600MHz_fa1e15_capt", 5.0e-6, 1.3e15),
        ("ULDM_1e-12eV_fa1e15",    1.0e-12, 1.0e15),
        ("ULDM_1e-10eV_fa1e14",    1.0e-10, 1.0e14),
        ("FuzzyDM_1e-22eV_fa1e17", 1.0e-22, 1.0e17),
    ]

    results = {}
    print("=== ASTROPHYSICAL & COSMOLOGICAL KILLER TABLE ===")
    hdr = f"{'Model':24s} | {'m_a(eV)':9s} | {'f_a(GeV)':9s} | {'M_c/Msun':9s} | {'E_rest':8s} | {'R99(km)':9s} | {'tau_ff(s)':9s} | {'v_esc':7s} | {'P_Roch(s)':9s} | {'Om_h2':8s} | {'R_NS_Roch':9s} | {'R_mag_mz':9s}"
    print(hdr)
    print("-" * len(hdr))
    for name, ma, fa in benchmarks:
        p = axion_star_props(ma, fa)
        results[name] = p
        print(
            f"{name:24s} | {ma:9.2e} | {fa:9.2e} | {p['M_crit_Msun']:9.2e} | {p['E_rest_erg']:8.1e} | "
            f"{p['R_99_km']:9.2e} | {p['tau_ff_s']:9.2e} | {p['v_esc_kms']:7.2e} | {p['P_orb_roche_s']:9.2e} | "
            f"{p['Omega_ALP_h2_theta1']:8.1e} | {p['rate_NS_roche_Gpc3_yr_fAS1']:9.2e} | {p['rate_mag_magzone_Gpc3_yr_fAS1']:9.2e}"
        )

    # Also check: FRB 20210601A required energy & ADMX + CAST + Misalignment triple-squeeze for ALPs at m_a = 2-6 ueV!
    print("\n=== TRIPLE SQUEEZE AT CHIME RADIO BAND (m_a = 3.3 - 6.6 ueV, z ~ 0.3) ===")
    # Required for parametric lasing: g_agg * f_a >= 1.0 (Levkov et al. 2020: >= 0.5-2.0)
    # Bounds:
    #   (1) CAST / HB star cooling: g_agg < 6.6e-11 GeV^-1 (independent of DM fraction!)
    #   (2) ADMX (m_a in [2.6, 4.2] ueV, DFSZ): g_agg < 3e-15 * (rho_local / rho_DM)^{-1/2} GeV^-1
    #   (3) Misalignment overclosure (T-indep ALP, theta_i=1): Omega_a h^2 <= 0.12 => f_a <= f_a_max(m_a)
    for ma in [2.5e-6, 3.5e-6, 5.0e-6, 6.5e-6]:
        p_ref = axion_star_props(ma, 1e12)
        fa_max_overclosure = 1e12 * np.sqrt(0.12 / p_ref["Omega_ALP_h2_theta1"])
        g_needed_at_famax = 1.0 / fa_max_overclosure
        # Check CAST bound vs g_needed
        cast_ok = g_needed_at_famax < 6.6e-11
        # Check ADMX bound (3e-15 GeV^-1 for f_DM=1)
        admx_factor_violated = g_needed_at_famax / 3.0e-15
        # Check tau_ff and P_Roche at fa_max
        p_max = axion_star_props(ma, fa_max_overclosure)
        print(
            f"  m_a={ma:.1e} eV: f_a_max(Om=0.12,th=1)={fa_max_overclosure:.2e} GeV | "
            f"g_agg_min(lasing)={g_needed_at_famax:.2e} GeV^-1 (CAST_ok={cast_ok}, ADMX_viol={admx_factor_violated:.1e}x) | "
            f"E_rest={p_max['E_rest_erg']:.2e} erg | tau_ff={p_max['tau_ff_s']:.1e} s | P_Roche={p_max['P_orb_roche_s']:.1e} s"
        )

    # Check GW inspiral time for a bound eccentric/circular orbit with P_orb = 12 s (FRB 20210601A spacing!)
    print("\n=== ORBITAL CONSTRAINTS IF P_orb = 12 s AROUND 1.4 Msun NS ===")
    P_orb = 12.0
    M_ns = 1.4 * M_SUN_G
    a_cm = (G_CGS * M_ns * (P_orb / (2*np.pi))**2)**(1.0/3.0)
    v_orb_c = (2*np.pi * a_cm / P_orb) / C_CGS
    # Minimum mean density of orbiting star to survive Roche tide at separation a_cm:
    # rho_min = 3 M_ns / (2 pi a^3) * (2.44^3 / 3) ~ 2 * M_ns / (4/3 pi a^3) -> Roche condition:
    rho_roche_min = (2.0 * M_ns) / ((4.0/3.0) * np.pi * a_cm**3) * 10.0  # factor ~10 for Gaussian core vs R_99
    print(f"  a_orb = {a_cm/1e5:.1f} km, v_orb/c = {v_orb_c:.4f} (Doppler max dnu/nu = {2*v_orb_c:.3f}, vs observed 0.55!)")
    print(f"  Min axion star density to survive Roche at P=12s: rho_star > {rho_roche_min:.2e} g/cm^3")
    print(f"  Compare 5 ueV QCD axion star core density: {results['QCD_axion_decay_600MHz']['rho_center_cgs']:.2e} g/cm^3 -> SHREDDED by factor {rho_roche_min / results['QCD_axion_decay_600MHz']['rho_center_cgs']:.1e}!")

    out_path = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-4\astro_cosmo_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved astrophysical/cosmological bounds to {out_path}")

if __name__ == "__main__":
    main()
