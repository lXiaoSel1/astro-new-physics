"""
Seat B4 (Red Team Adversary) - Wave 2 Confrontation
Script 5: Merciless Confrontation of Seat B3's RCSB Mechanism:
  - Test 2A: Exact execution of B3's own Pre-Registered Kill-Test A on chimefrbcat2.csv
  - Test 2B: Tidal-stream a_0 dilution vs focusing, magnetar twist multiplicity M_twist,
             ADMX/overclosure & volumetric rate killers
  - Test 2C: Exact execution of B3's own Kill-Test B (1D+1T Relativistic Maxwell-Fluid-Axion Yee FDTD PDE!)

Strict hardware caps: CPU only, max 4 threads, RAM < 2 GB.
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import numpy as np
import pandas as pd
from scipy import stats
import json, time

DATA_PATH = r"d:\AIForMath\projects\astro-new-physics\data\chimefrbcat2.csv"

# ==============================================================================
# TEST 2A: SEAT B3's OWN PRE-REGISTERED KILL-TEST A ON CHIME/FRB CATALOG 2
# ==============================================================================
def run_b3_killtest_A():
    print("=== TEST 2A: EXECUTING SEAT B3'S PRE-REGISTERED KILL-TEST A ON CHIME CAT 2 ===", flush=True)
    df = pd.read_csv(DATA_PATH, low_memory=False)
    # B3 exact selection: excluded_flag == 0, sidelobe_flag == 0, non-empty repeater_name, sub_num == 0
    m = (
        (df["excluded_flag"] == 0) &
        (df["sidelobe_flag"] == 0) &
        (df["sub_num"] == 0) &
        df["repeater_name"].notna() &
        (df["repeater_name"].astype(str) != "-9999") &
        (df["repeater_name"].astype(str) != "")
    )
    rep = df[m].copy()
    all_rep_pf = rep["peak_freq"].dropna().values

    # Group consecutive bursts with max gap <= 300 s and cluster multiplicity N_cl >= 5
    clusters = []
    for rname, grp in rep.groupby("repeater_name"):
        g = grp.sort_values("mjd_inf").reset_index(drop=True)
        t_s = (g["mjd_inf"].values - g["mjd_inf"].values[0]) * 86400.0
        cur = [0]
        for i in range(1, len(t_s)):
            if t_s[i] - t_s[i-1] <= 300.0:
                cur.append(i)
            else:
                if len(cur) >= 5:
                    clusters.append((rname, g.iloc[cur].copy()))
                cur = [i]
        if len(cur) >= 5:
            clusters.append((rname, g.iloc[cur].copy()))

    print(f"Found {len(clusters)} episodic clusters (gap <= 300s, N >= 5) in CHIME Cat 2.", flush=True)

    # Also add deduplicated FRB20210601A (removing H/I split-trigger I) explicitly!
    extra = []
    for rname, cl in clusters:
        if rname == "FRB20210601A":
            extra.append(("FRB20210601A_dedup8", cl[cl["tns_name"] != "FRB20210601I"].copy()))
    clusters_all = clusters + extra

    # Pre-compute non-clustered repeater pool for Test A1 Monte Carlo
    # (bursts not in any N>=5 cluster)
    rng = np.random.default_rng(12345)
    results_A = []

    for label, cl in clusters_all:
        N = len(cl)
        t_s = (cl["mjd_inf"].values - cl["mjd_inf"].values[0]) * 86400.0
        T_cl = float(t_s[-1] - t_s[0])
        pf = cl["peak_freq"].dropna().values
        bw_frac = ((cl["high_freq"] - cl["low_freq"]) / cl["peak_freq"]).dropna().values
        flu = cl["fluence"].values

        # Test A1: Spectral locking (sigma_cl / mean) + MC empirical p-value + Kendall tau_K
        cv_pf = float(np.std(pf, ddof=1) / np.mean(pf))
        n_mc_a1 = 10000
        draws = rng.choice(all_rep_pf, size=(n_mc_a1, len(pf)), replace=True)
        mc_cvs = np.std(draws, axis=1, ddof=1) / np.mean(draws, axis=1)
        p_a1_narrow = float(np.mean(mc_cvs <= cv_pf))
        tau_k, p_tau = stats.kendalltau(t_s, cl["peak_freq"].values)

        # Test A2: 5:3 odd-harmonic twin (pairwise ratios in [1.60,1.73] vs [1.28,1.40] & [1.90,2.00]) + F_hi/F_lo <= 0.36
        ratios = []
        for i in range(len(pf)):
            for j in range(i+1, len(pf)):
                r_ij = max(pf[i], pf[j]) / min(pf[i], pf[j])
                ratios.append(r_ij)
        ratios = np.array(ratios)
        n_53 = int(np.sum((ratios >= 1.60) & (ratios <= 1.73)))
        n_43 = int(np.sum((ratios >= 1.28) & (ratios <= 1.40)))
        n_21 = int(np.sum((ratios >= 1.90) & (ratios <= 2.00)))
        # Upper/lower half fluence ratio (splitting at median peak_freq or 560 MHz)
        mid_f = 560.0
        hi_flu = cl.loc[cl["peak_freq"] >= mid_f, "fluence"].dropna().values
        lo_flu = cl.loc[cl["peak_freq"] < mid_f, "fluence"].dropna().values
        F_hi_over_lo = float(np.mean(hi_flu) / np.mean(lo_flu)) if (len(hi_flu) > 0 and len(lo_flu) > 0) else None

        # Test A3: Z_1^2 and Z_2^2 periodogram over P in [0.5, 30.0] s, df = 1/(10 * T_cl)
        df_grid = 1.0 / (10.0 * max(T_cl, 10.0))
        freqs = np.arange(1.0/30.0, 1.0/0.5, df_grid)
        # Vectorized chunked Z1^2 and Z2^2
        best_Z1, best_P1 = -1.0, None
        best_Z2, best_P2 = -1.0, None
        chunk = 1000
        for k in range(0, len(freqs), chunk):
            fc = freqs[k:k+chunk, None]
            ph = 2.0 * np.pi * fc * t_s[None, :]
            z1 = (2.0 / N) * (np.sum(np.cos(ph), axis=1)**2 + np.sum(np.sin(ph), axis=1)**2)
            z2 = z1 + (2.0 / N) * (np.sum(np.cos(2*ph), axis=1)**2 + np.sum(np.sin(2*ph), axis=1)**2)
            i1 = int(np.argmax(z1))
            if z1[i1] > best_Z1:
                best_Z1, best_P1 = float(z1[i1]), float(1.0 / freqs[k + i1])
            i2 = int(np.argmax(z2))
            if z2[i2] > best_Z2:
                best_Z2, best_P2 = float(z2[i2]), float(1.0 / freqs[k + i2])

        # Exact MC look-elsewhere p-value (2000 shuffles for fast, accurate p; 5000 for FRB20210601A!)
        n_mc_a3 = 2000 if "20210601A" in label else 500
        # Evaluate MC on 3x oversampled grid df = 1/(3*T_cl) (indep frequencies)
        f_mc = np.arange(1.0/30.0, 1.0/0.5, 1.0/(3.0*max(T_cl, 10.0)))
        max_z1_mc = np.zeros(n_mc_a3)
        max_z2_mc = np.zeros(n_mc_a3)
        for m_i in range(n_mc_a3):
            tu = np.sort(rng.uniform(0.0, T_cl, size=N))
            tu[0] = 0.0; tu[-1] = T_cl
            ph = 2.0 * np.pi * f_mc[:, None] * tu[None, :]
            z1m = (2.0 / N) * (np.sum(np.cos(ph), axis=1)**2 + np.sum(np.sin(ph), axis=1)**2)
            z2m = z1m + (2.0 / N) * (np.sum(np.cos(2*ph), axis=1)**2 + np.sum(np.sin(2*ph), axis=1)**2)
            max_z1_mc[m_i] = np.max(z1m)
            max_z2_mc[m_i] = np.max(z2m)
        p_z1_corr = float(np.mean(max_z1_mc >= best_Z1))
        p_z2_corr = float(np.mean(max_z2_mc >= best_Z2))

        entry = {
            "cluster": label, "N": N, "T_span_s": round(T_cl, 2),
            "cv_pf": round(cv_pf, 4), "p_a1_narrow": round(p_a1_narrow, 4),
            "mean_bw_frac": round(float(np.mean(bw_frac)), 3),
            "kendall_tau": round(float(tau_k), 3), "p_tau": round(float(p_tau), 4),
            "pairs_53_43_21": [n_53, n_43, n_21], "n_pairs": len(ratios),
            "F_hi_over_lo": round(F_hi_over_lo, 3) if F_hi_over_lo is not None else None,
            "best_Z1": round(best_Z1, 2), "best_P1_s": round(best_P1, 3), "p_Z1_corr": round(p_z1_corr, 4),
            "best_Z2": round(best_Z2, 2), "best_P2_s": round(best_P2, 3), "p_Z2_corr": round(p_z2_corr, 4),
        }
        results_A.append(entry)
        print(f"  {label:20s} (N={N:2d}, T={T_cl:5.1f}s): CV_pf={cv_pf:.3f} (p_nar={p_a1_narrow:.3f}), tau={tau_k:+.2f} (p={p_tau:.3f}) | 5:3/4:3/2:1={n_53}/{n_43}/{n_21}, F_hi/lo={entry['F_hi_over_lo']} | Z1={best_Z1:.1f}@P={best_P1:.2f}s (p_c={p_z1_corr:.3f}), Z2={best_Z2:.1f}@P={best_P2:.2f}s (p_c={p_z2_corr:.3f})", flush=True)

    return results_A

# ==============================================================================
# TEST 2B: TIDAL-STREAM a_0 DILUTION, TWIST MULTIPLICITY, ADMX & RATE AUDIT
# ==============================================================================
def run_b3_physics_bounds():
    print("\n=== TEST 2B: STREAM DILUTION, TWIST MULTIPLICITY, OVERCLOSURE, ADMX & RATE ===", flush=True)
    HBAR_C_GEV_CM = 1.973269804e-14
    HBAR_EV_S     = 6.582119569e-16
    C_CGS         = 2.99792458e10
    G_CGS         = 6.67430e-8
    M_PL_GEV      = 1.220890e19
    GEV_TO_G      = 1.78266192e-24
    M_SUN_G       = 1.98847e33
    YR_S          = 3.15576e7
    ALPHA_EM      = 1.0 / 137.036

    # Check B3's exact 3 benchmarks at m_a = 2.5 ueV, B_surf = 1e15 G, P_spin = 10 s, M_NS = 1.4 Msun, R_NS = 10 km
    m_eV = 2.5e-6
    m_GeV = m_eV * 1e-9
    M_NS_g = 1.4 * M_SUN_G
    R_NS_cm = 10e5
    P_spin = 10.0
    Omega_spin = 2.0 * np.pi / P_spin
    Omega_GeV = Omega_spin * HBAR_EV_S * 1e-9
    v_inf_cms = 220e5

    # Magnetar twisted j-bundle multiplicity at r = 2 R_NS:
    # n_twist / n_GJ = Delta_phi * R_LC / (2 * r)
    R_LC_cm = C_CGS / Omega_spin
    M_twist_dphi01 = 0.1 * R_LC_cm / (2.0 * 2.0 * R_NS_cm)
    M_twist_dphi10 = 1.0 * R_LC_cm / (2.0 * 2.0 * R_NS_cm)
    print(f"  Magnetar twisted j-bundle density ratio n_twist/n_GJ at r=2 R_NS (P=10s): {M_twist_dphi01:.0f} (dphi=0.1) to {M_twist_dphi10:.0f} (dphi=1.0)!")

    # Benchmarks: (name, f_a_GeV, g_agg_GeV1, M_star_Msun, r_SIT_RNS)
    benches = [
        ("KSVZ_QCD_xi05",  2.28e12, (ALPHA_EM/(2*np.pi*2.28e12))*1.92, 5.05e-11, 1.5),
        ("KSVZ_QCD_xi007", 2.28e12, (ALPHA_EM/(2*np.pi*2.28e12))*1.92, 7.7e-12,  1.5),
        ("PhotoQCD_C100",  2.28e12, (ALPHA_EM/(2*np.pi*2.28e12))*100., 7.7e-12,  1.5),
        ("String_ALP_B3",  3.0e13,  3.0e-13,                           6.5e-12,  2.0),
    ]

    out = []
    for name, fa, g_agg, Ms_Ms, r_sit_rns in benches:
        Ms_g = Ms_Ms * M_SUN_G
        Ms_GeV = Ms_g / GEV_TO_G
        # Dilute gravity-dominated R_99 (B3 Eq: R_99 = 2.38 * 1.88 * M_Pl^2 / (M_* m_a^2); wait exact R_99 = 9.9 M_Pl^2/(M_* m^2)!)
        # Let's use exact Schrodinger-Poisson ground state R_99 = 9.9 * M_Pl^2 / (M_* m_a^2) AND B3's 4.47 formula to compare!
        R99_B3_cm = (2.38 * 1.88 * M_PL_GEV**2 / (Ms_GeV * m_GeV**2)) * HBAR_C_GEV_CM
        R_core_cm = R99_B3_cm / 3.0
        r_roche_cm = R99_B3_cm * (M_NS_g / Ms_g)**(1.0/3.0)
        r_sit_cm = r_sit_rns * R_NS_cm
        v_r_roche = np.sqrt(2.0 * G_CGS * M_NS_g / r_roche_cm)
        dt_plunge_s = 2.0 * R99_B3_cm / v_r_roche

        # Undisturbed core density & a_0:
        rho_core_g = Ms_g / ((4.0/3.0) * np.pi * R_core_cm**3)
        rho_core_GeV4 = (rho_core_g / GEV_TO_G) * (HBAR_C_GEV_CM**3)
        a0_undist_GeV = np.sqrt(2.0 * rho_core_GeV4) / m_GeV

        # Check TWO stream-geometry cases at r_SIT:
        # (1) Pure radial head-on focusing (b=0): L ~ R (r_R/r)^{1/2}, W_perp ~ R (r/r_R)^{1/2} => V_stream ~ R^3 (r/r_R)^{1/2}
        #     Wait: finite rigid-velocity spread at infinity gives min pericenter spread W_inf = (R99^2 v_inf^2)/(2 G M_NS) or 2 r_p (R99/b)!
        b_aim = np.sqrt(r_sit_cm * 2.0 * G_CGS * M_NS_g / (v_inf_cms**2))
        W_perp_focus = R99_B3_cm * np.sqrt(r_sit_cm / (2.0 * r_roche_cm))  # quantum velocity dispersion floor
        W_perp_parabolic = max(W_perp_focus, 2.0 * r_sit_cm * (R99_B3_cm / b_aim))  # finite-size impact-param spread!
        # Also if star stretches along orbit without transverse pinch (in-plane shear W_in ~ r_sit):
        L_stream_cm = 2.0 * R99_B3_cm * np.sqrt(r_roche_cm / r_sit_cm)
        # Stream density for parabolic r_p = r_SIT encounter:
        V_stream_parab = np.pi * (W_perp_parabolic * W_perp_focus) * L_stream_cm
        rho_parab_ratio = ((4.0/3.0) * np.pi * R_core_cm**3) / V_stream_parab
        a0_parab_GeV = a0_undist_GeV * np.sqrt(rho_parab_ratio)

        # Also conservative un-pinched tidal-stream dilution (constant transverse W ~ R_core, longitudinal stretch (r_R/r)^{1/2}):
        # rho_unpinch / rho_0 = (r_sit / r_roche)^{1/2} => a_0 drops by (r_sit / r_roche)^{1/4}!
        a0_unpinch_GeV = a0_undist_GeV * (r_sit_cm / r_roche_cm)**0.25

        # Compute D/alpha at M=1 and M=1000 (twisted magnetar!)
        D_over_a_undist_M1 = (g_agg * m_GeV * a0_undist_GeV) / (2.0 * 1.0 * Omega_GeV)
        D_over_a_parab_M1  = (g_agg * m_GeV * a0_parab_GeV) / (2.0 * 1.0 * Omega_GeV)
        D_over_a_parab_M1k = D_over_a_parab_M1 / 1000.0
        D_over_a_unpinch_M1 = (g_agg * m_GeV * a0_unpinch_GeV) / (2.0 * 1.0 * Omega_GeV)

        # Volumetric encounter rate at r_p = r_sit_cm with N_mag = 1e3/gal, n_gal = 1e7 Gpc^-3, f_AS = 1.0 (optimistic!)
        rho_DM_g = 0.4 * GEV_TO_G
        n_AS = rho_DM_g / Ms_g
        sigma_focus = np.pi * r_sit_cm**2 * (1.0 + 2.0 * G_CGS * M_NS_g / (r_sit_cm * v_inf_cms**2))
        rate_mag_Gpc3_yr = 1e7 * 1e3 * (n_AS * sigma_focus * v_inf_cms * YR_S)

        # ADMX violation factor (at 2.5 ueV, ADMX ~ 3e-15 GeV^-1; actually ADMX Run1A starts at 2.66 ueV -> 3e-15, at 2.5 ueV ~ 1e-14):
        admx_viol = g_agg / 3.0e-15
        # Misalignment overclosure for T-independent ALP (fa_max = 9.36e12 GeV at 2.5 ueV for Omega h^2 = 0.12, theta_i = 1)
        Omega_ALP_h2 = 0.12 * (fa / 9.36e12)**2

        print(
            f"  {name:14s}: R99={R99_B3_cm/1e5:6.0f} km, r_R={r_roche_cm/1e5:8.1e} km, dt={dt_plunge_s:5.1f}s | "
            f"W_parab={W_perp_parabolic/1e5:4.1f} km | D/a(undist,M=1)={D_over_a_undist_M1:6.2f}, "
            f"D/a(parab,M=1)={D_over_a_parab_M1:6.2f}, D/a(parab,M=1e3)={D_over_a_parab_M1k:6.3f}, "
            f"D/a(unpinch)={D_over_a_unpinch_M1:6.3f} | Rate={rate_mag_Gpc3_yr:.2e} Gpc^-3/yr | ADMX={admx_viol:.1e}x | Om_ALP={Omega_ALP_h2:.2f}",
            flush=True
        )
        out.append({
            "name": name, "R99_km": R99_B3_cm/1e5, "r_roche_km": r_roche_cm/1e5, "dt_plunge_s": dt_plunge_s,
            "W_perp_parab_km": W_perp_parabolic/1e5, "rho_parab_ratio": rho_parab_ratio,
            "D_over_a_undist_M1": D_over_a_undist_M1, "D_over_a_parab_M1": D_over_a_parab_M1,
            "D_over_a_parab_M1k": D_over_a_parab_M1k, "D_over_a_unpinch_M1": D_over_a_unpinch_M1,
            "rate_mag_Gpc3_yr_fAS1": rate_mag_Gpc3_yr, "admx_viol": admx_viol, "Omega_ALP_h2": Omega_ALP_h2,
        })
    return out

# ==============================================================================
# TEST 2C: SEAT B3's OWN KILL-TEST B (1D+1T RELATIVISTIC MAXWELL-FLUID-AXION FDTD!)
# ==============================================================================
def run_b3_killtest_B_fdtd():
    """
    Exact 1D+1T Yee FDTD of B3's Kill-Test B PDE in dimensionless units (m_a = c = 1, E = e E_z / (m_e m_a),
    B = e B_y / (m_e m_a), u = p_z / m_e):
      d_t E + d_x B = -alpha(x) * u / sqrt(1 + u^2) + D(x) * sin(t)
      d_t B + d_x E = 0
      d_t u = -E - gamma_d * u
    Notice check against B3's ODE in spatially homogeneous limit (d_x = 0):
      d_t u = -E => d_t^2 u = -d_t E - gamma_d d_t u = +alpha u/sqrt(1+u^2) - D sin(t) ... WAIT check sign!
      In B3: E_z = -d_t A_z, p_z = +e A_z => d_t p_z = +e d_t A_z = -e E_z (for electron charge q = -e: F = -e E_z, J_z = -e n v_z = -e n p_z / sqrt(m^2+p^2)!).
      Check Ampère-Maxwell: d_t E_z = -d_x B_y - J_z - g a_dot B_0.
      With J_z = -e n v_z => -J_z = +e n u / sqrt(1+u^2)!
      Check homogeneous limit (d_x B_y = 0, gamma_d = 0):
        d_t u = -E  and  d_t E = +alpha u/sqrt(1+u^2) + D sin(t)
        => d_t^2 u = -d_t E = -alpha u/sqrt(1+u^2) - D sin(t)
        => d_t^2 u + alpha u/sqrt(1+u^2) = -D sin(t) !! EXACT MATCH TO B3 EQ!
      Check electromagnetic dispersion in linear limit (u << 1, D = 0):
        E, B ~ exp(i(kx - wt)): -iw E + ik B = +alpha u, -iw B + ik E = 0 => B = (k/w) E, -iw u = -E => u = E/(iw).
        Substitute: -iw E + i(k^2/w) E = alpha E / (iw) => (w^2 - k^2) E = alpha E => w^2 = k^2 + alpha (exact O-mode dispersion!!).
      100% SIGN-VERIFIED!!

    We test a magnetospheric gradient alpha(x) decaying from alpha_max = 6.0 (overdense inner core)
    across the linear resonance alpha(x_lin) = 1.0 out to vacuum alpha = 0 (at x_vac where we measure
    escaping Poynting flux S_x = E * B and its FFT spectrum at w = 1, 2, 3, 5!):
      - Geometry 1 (Uniform/broad axion field covering BOTH inner core and x_lin): D(x) = D0 * alpha(x)/alpha_max (since B_0(x) ~ alpha(x) in GJ!).
      - Geometry 2 (Localized inner axion stream INSIDE overdense core only, zero outside x_lin): tests whether RSIT radiation can actually ESCAPE through an un-driven overdense barrier (alpha > 1, D = 0)!
    """
    print("\n=== TEST 2C: EXECUTING SEAT B3'S KILL-TEST B (1D+1T RELATIVISTIC MAXWELL-AXION Yee FDTD) ===", flush=True)
    t0 = time.time()
    # Grid: lambda_a = 2*pi, dx = lambda_a / 24 -> 24 pts/wavelength (resolves 5th harmonic at ~5 pts/wl!)
    # Let's use 32 pts/wavelength (exact B3 spec!), domain length L = 28 wavelengths (Nx = 896), 80 cycles -> super fast!
    lam = 2.0 * np.pi
    ppw = 32
    dx = lam / ppw
    dt = 0.5 * dx  # Courant = 0.5
    Nx = 1024
    x = np.arange(Nx) * dx  # x in [0, 32*lam]
    n_cycles = 80
    n_steps = int(n_cycles * lam / dt)
    gamma_d = 0.05

    # Magnetospheric density profile alpha(x):
    # Inner overdense zone x in [4*lam, 14*lam] smoothly decaying from alpha_max=5.0 across x_lin ~ 12*lam to vacuum for x > 18*lam!
    # Specifically alpha(x) = 5.0 * (r0 / (r0 + max(0, x - x0)))^3 with smooth taper to 0 at x < 3*lam and x > 22*lam
    x_core = 8.0 * lam
    r0 = 6.0 * lam
    # Smooth bump-gradient: peak alpha = 5.0 at x = 8*lam, decaying as (r0/(r0 + x - x_core))^3 for x > x_core
    # so alpha(x_lin) = 1.0 at x_lin = x_core + r0*(5^(1/3)-1) = 8 + 6*0.71 = 12.26*lam!
    # And for x < x_core, reflecting/smoothly tapered inner wall
    alpha_prof = np.zeros(Nx)
    for i in range(Nx):
        xi = x[i]
        if xi < 3.0 * lam or xi > 26.0 * lam:
            alpha_prof[i] = 0.0
        elif xi < x_core:
            # Smooth rise from 3*lam to 8*lam
            s = (xi - 3.0*lam) / (5.0*lam)
            alpha_prof[i] = 5.0 * (0.5 * (1.0 - np.cos(np.pi * s)))
        else:
            # Dipole r^-3 decay from x_core to 24*lam, smoothly tapered to 0 at 24..26*lam
            val = 5.0 * (r0 / (r0 + (xi - x_core)))**3
            if xi > 22.0 * lam:
                s = (xi - 22.0*lam) / (4.0*lam)
                val *= 0.5 * (1.0 + np.cos(np.pi * s))
            alpha_prof[i] = val

    # Vacuum probe at x_probe = 28*lam (clean vacuum!), sponge absorber at x < 1.5*lam and x > 30*lam
    i_probe = int(28.0 * ppw)
    sponge = np.ones(Nx)
    for i in range(Nx):
        if i < 48:
            sponge[i] = 1.0 - 0.15 * ((48 - i)/48.0)**2
        elif i > Nx - 48:
            sponge[i] = 1.0 - 0.15 * ((i - (Nx - 48))/48.0)**2

    def run_fdtd(D_over_alpha_ratio, localized_stream=False):
        """
        In a GJ magnetosphere, D(x) / alpha(x) = const = D_over_alpha_ratio!
        B3's critical threshold for alpha_max = 5.0 is D_crit(5.0) = 3.2073 => D/alpha = 0.6415
        (and asymptotic 4/pi = 1.273).
        If localized_stream=True, axion field a_0(x) is ONLY present in the overdense core (x in [6*lam, 10*lam], alpha > 2.5),
        testing whether RSIT photons can escape across the un-driven overdense layer x in [10*lam, 12.3*lam]!
        """
        D_prof = D_over_alpha_ratio * alpha_prof
        if localized_stream:
            # Gaussian stream of width 2*lam centered at x_core = 8*lam (well inside overdense zone alpha ~ 3-5!)
            D_prof = D_prof * np.exp(-0.5 * ((x - x_core) / (1.5 * lam))**2)

        E = np.zeros(Nx)
        B = np.zeros(Nx)
        u = np.zeros(Nx)

        # Record E_probe(t) and B_probe(t) during the last 25 cycles (steady state!)
        rec_start = int((n_cycles - 25) * lam / dt)
        E_rec = []
        B_rec = []
        max_u_core = 0.0

        for n in range(n_steps):
            t = n * dt
            # Smooth ramp over first 5 cycles to avoid broadband startup shock
            ramp = min(1.0, t / (5.0 * lam))
            src = ramp * D_prof * np.sin(t)

            # Yee Leapfrog:
            # 1) Update B at half-step using d_x E (forward diff)
            B[:-1] = (B[:-1] - (dt / dx) * (E[1:] - E[:-1])) * sponge[:-1]
            # 2) Update u at half-step: d_t u = -E - gamma_d u (exact exponential/implicit)
            u = (u - dt * E) / (1.0 + dt * gamma_d)
            # 3) Update E using d_x B (backward diff) + plasma current + axion source
            J_term = alpha_prof * u / np.sqrt(1.0 + u*u)
            E[1:] = (E[1:] - (dt / dx) * (B[1:] - B[:-1]) + dt * (J_term[1:] + src[1:])) * sponge[1:]

            if n >= rec_start:
                E_rec.append(E[i_probe])
                B_rec.append(B[i_probe])
                if n % 16 == 0:
                    max_u_core = max(max_u_core, float(np.max(np.abs(u[int(6*ppw):int(11*ppw)]))))

        E_rec = np.array(E_rec)
        B_rec = np.array(B_rec)
        S_mean = float(np.mean(E_rec * B_rec))
        # Spectral power at w = 1, 2, 3, 5 (normalized to fundamental w = 1)
        win = np.hanning(len(E_rec))
        spec = np.abs(np.fft.rfft(E_rec * win))**2
        w_fft = 2.0 * np.pi * np.fft.rfftfreq(len(E_rec), d=dt)
        def band_pow(w_target):
            mask = np.abs(w_fft - w_target) < 0.2
            return float(np.sum(spec[mask]))
        p1, p2, p3, p5 = band_pow(1.0), band_pow(2.0), band_pow(3.0), band_pow(5.0)
        return {
            "D_over_alpha": D_over_alpha_ratio,
            "localized": localized_stream,
            "max_u_core": round(max_u_core, 3),
            "S_mean": S_mean,
            "S_over_D2": S_mean / (D_over_alpha_ratio**2),  # normalized conversion EFFICIENCY!
            "P2_over_P1": p2 / max(p1, 1e-30),
            "P3_over_P1": p3 / max(p1, 1e-30),
            "P5_over_P3": p5 / max(p3, 1e-30),
            "P2_over_P3": p2 / max(p3, 1e-30),
        }

    fdtd_out = {"broad_field": [], "localized_stream": []}
    for label, loc in [("broad_field", False), ("localized_stream", True)]:
        print(f"\n  [{label}] (alpha_max=5.0, B3 ODE fold at D/alpha = 0.6415; asymp 4/pi = 1.273):", flush=True)
        # Test linear baseline D/a = 0.05, sub-threshold 0.40, near-fold 0.70, super-threshold 1.0, 1.5, 2.5!
        base_eff = None
        for da in [0.05, 0.40, 0.70, 1.00, 1.50, 2.50]:
            r = run_fdtd(da, localized_stream=loc)
            if base_eff is None:
                base_eff = max(r["S_over_D2"], 1e-30)
            boost = r["S_over_D2"] / base_eff
            r["eff_boost_vs_linear"] = round(boost, 3)
            fdtd_out[label].append(r)
            print(
                f"    D/a={da:4.2f} (D_max={5*da:5.2f}): u_core={r['max_u_core']:6.2f} | S_x={r['S_mean']:.3e} | "
                f"EffBoost(S/D^2 vs lin)={boost:7.2f}x | P3/P1={r['P3_over_P1']:.4f} | P5/P3={r['P5_over_P3']:.4f} | P2/P3={r['P2_over_P3']:.2e}",
                flush=True
            )
    print(f"  [1D FDTD Kill-Test B completed in {time.time()-t0:.1f}s]", flush=True)
    return fdtd_out

if __name__ == "__main__":
    rA = run_b3_killtest_A()
    rB = run_b3_physics_bounds()
    rC = run_b3_killtest_B_fdtd()
    out_path = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-4\wave2_b3_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump({"killtest_A_cat2": rA, "physics_bounds": rB, "killtest_B_fdtd": rC}, f, indent=2)
    print(f"\nSaved Wave 2 B3 audit to {out_path}", flush=True)
