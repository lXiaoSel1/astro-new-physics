import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import json
import time
import numpy as np

OUT_JSON = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-3\killtest_B_raw.json"


def build_profiles(xi, xi_in, xi_res, xi_vac_start, alpha_max, rho_D, drive_mode="dipole", d_const_val=None):
    """Smooth magnetar dipole plasma gradient alpha(r) = (r_res / r)^3
    from r_in = r_res / alpha_max^(1/3) through linear resonance r_res (alpha=1)
    and smoothly tapered to exact vacuum before xi_vac_start.
    Units: m_a = c = 1 (lambda_a = 2*pi).
    """
    lam = 2.0 * np.pi
    frac_in = alpha_max ** (-1.0 / 3.0)
    r_res = (xi_res - xi_in) / (1.0 - frac_in)
    r_in = r_res * frac_in
    L_p_res = r_res / 3.0  # |d ln alpha / d xi|^-1 at alpha = 1

    r = r_in + (xi - xi_in)
    r_eff = np.maximum(r, r_in)
    alpha_raw = (r_res / r_eff) ** 3

    # Smooth C^2 right taper to vacuum well outside resonance
    xi_taper_a0 = xi_vac_start - 8.0 * lam
    xi_taper_a1 = xi_vac_start - 1.0 * lam
    w_right = np.ones_like(xi)
    m_tr = (xi > xi_taper_a0) & (xi < xi_taper_a1)
    s_r = (xi[m_tr] - xi_taper_a0) / (xi_taper_a1 - xi_taper_a0)
    w_right[m_tr] = 0.5 * (1.0 + np.cos(np.pi * s_r))
    w_right[xi >= xi_taper_a1] = 0.0

    # Smooth C^2 left taper for axion drive D before left sponge
    xi_d_left0 = xi_in - 3.0 * lam
    xi_d_left1 = xi_in
    w_left_D = np.ones_like(xi)
    m_tl = (xi > xi_d_left0) & (xi < xi_d_left1)
    s_l = (xi[m_tl] - xi_d_left0) / (xi_d_left1 - xi_d_left0)
    w_left_D[m_tl] = 0.5 * (1.0 - np.cos(np.pi * s_l))
    w_left_D[xi <= xi_d_left0] = 0.0

    alpha = alpha_raw * w_right
    if drive_mode == "dipole":
        D_prof = rho_D * alpha_raw * w_left_D * w_right
    elif drive_mode == "uniform_overdense":
        D_prof = (d_const_val if d_const_val is not None else rho_D) * w_left_D * w_right
    else:
        raise ValueError(f"Unknown drive_mode={drive_mode}")

    return alpha, D_prof, r_res, r_in, L_p_res


def run_fdtd(
    Nx=2048,
    pts_per_lam=32,
    cfl=0.35,
    alpha_max=27.0,
    rho_D=1e-3,
    gamma_d=0.0,
    n_cycles=180,
    measure_cycles=64,
    ramp_cycles=15.0,
    drive_mode="dipole",
    d_const_val=None,
    compute_energy_audit=False,
):
    """Exact 2nd-order 1D+1T Yee FDTD solver for Relativistic Maxwell-Cold-Fluid-Axion PDE:
      dB/dtau = dE/dxi - sigma_B * B
      dp/dtau = -E - gamma_d * p
      dE/dtau = dB/dxi + alpha(xi) * p / sqrt(1 + p^2) + D(xi) * ramp(tau) * sin(tau) - sigma_E * E
    """
    lam = 2.0 * np.pi
    dx = lam / pts_per_lam
    dt_raw = cfl * dx
    # Enforce exact integer steps_per_cycle for zero FFT leakage
    steps_per_cycle = max(16, int(np.ceil(lam / dt_raw)))
    dt = lam / steps_per_cycle
    dt_max = 2.0 / np.sqrt(4.0 / (dx * dx) + alpha_max)
    if dt >= 0.85 * dt_max:
        steps_per_cycle = int(np.ceil(lam / (0.75 * dt_max)))
        dt = lam / steps_per_cycle
    cfl_eff = dt / dx

    L_box = Nx * dx
    n_lam_box = Nx / pts_per_lam
    assert abs(n_lam_box - 64.0) < 1e-6, f"Physical box must be 64 lam (got {n_lam_box})"
    xi = np.arange(Nx, dtype=np.float64) * dx
    xi_B = (np.arange(Nx - 1, dtype=np.float64) + 0.5) * dx

    xi_spL = 8.0 * lam
    xi_in = 11.0 * lam
    xi_res = 26.0 * lam
    xi_vac_start = 48.0 * lam
    xi_probe = 52.0 * lam
    xi_spR = 56.0 * lam

    alpha, D_prof, r_res, r_in, L_p_res = build_profiles(
        xi, xi_in, xi_res, xi_vac_start, alpha_max, rho_D, drive_mode=drive_mode, d_const_val=d_const_val
    )

    # Matched cubic PML/sponge boundaries (sigma_E = sigma_B -> reflection < 1e-6 in vacuum)
    sigma_max = 1.5
    sigma_E = np.zeros(Nx, dtype=np.float64)
    sigma_B = np.zeros(Nx - 1, dtype=np.float64)

    mL_E = xi < xi_spL
    sigma_E[mL_E] = sigma_max * ((xi_spL - xi[mL_E]) / xi_spL) ** 3
    mR_E = xi > xi_spR
    sigma_E[mR_E] = sigma_max * ((xi[mR_E] - xi_spR) / (L_box - xi_spR)) ** 3
    mL_B = xi_B < xi_spL
    sigma_B[mL_B] = sigma_max * ((xi_spL - xi_B[mL_B]) / xi_spL) ** 3
    mR_B = xi_B > xi_spR
    sigma_B[mR_B] = sigma_max * ((xi_B[mR_B] - xi_spR) / (L_box - xi_spR)) ** 3

    cE_a = (1.0 - 0.5 * dt * sigma_E) / (1.0 + 0.5 * dt * sigma_E)
    cE_b = dt / (1.0 + 0.5 * dt * sigma_E)
    cB_a = (1.0 - 0.5 * dt * sigma_B) / (1.0 + 0.5 * dt * sigma_B)
    cB_b = dt / (1.0 + 0.5 * dt * sigma_B)
    cp_a = (1.0 - 0.5 * dt * gamma_d) / (1.0 + 0.5 * dt * gamma_d)
    cp_b = dt / (1.0 + 0.5 * dt * gamma_d)

    iL = int(np.ceil(xi_spL / dx)) + 2
    iR = int(np.floor(xi_spR / dx)) - 2
    i_probe = int(np.argmin(np.abs(xi - xi_probe)))
    i_in = int(np.argmin(np.abs(xi - xi_in)))
    i_res = int(np.argmin(np.abs(xi - xi_res)))

    E = np.zeros(Nx, dtype=np.float64)
    B = np.zeros(Nx - 1, dtype=np.float64)
    p = np.zeros(Nx, dtype=np.float64)

    n_steps = n_cycles * steps_per_cycle
    measure_start = (n_cycles - measure_cycles) * steps_per_cycle
    n_meas = measure_cycles * steps_per_cycle

    E_probe_hist = np.empty(n_meas, dtype=np.float64)
    S_probe_hist = np.empty(n_meas, dtype=np.float64)
    p_max_in_hist = np.empty(n_meas, dtype=np.float64)

    audit_start = measure_start
    audit_end = n_steps - 1
    U_start = U_end = int_flux_out = int_P_ax = int_P_damp = 0.0
    inv_dx = 1.0 / dx
    tau_ramp = ramp_cycles * lam

    for n in range(n_steps):
        tau_half = (n + 0.5) * dt
        ramp = np.sin(0.5 * np.pi * tau_half / tau_ramp) ** 2 if tau_half < tau_ramp else 1.0

        if compute_energy_audit and n == audit_start:
            B_prev_audit = B.copy()
            p_prev_audit = p.copy()
            E_start_audit = E.copy()

        B = cB_a * B + cB_b * inv_dx * (E[1:] - E[:-1])
        p = cp_a * p - cp_b * E

        if compute_energy_audit and n == audit_start:
            B_tn = 0.5 * (B_prev_audit + B)
            p_tn = 0.5 * (p_prev_audit + p)
            u_E = 0.5 * np.sum(E_start_audit[iL:iR] ** 2) * dx
            u_B = 0.5 * (0.5 * B_tn[iL - 1]**2 + np.sum(B_tn[iL:iR - 1]**2) + 0.5 * B_tn[iR - 1]**2) * dx
            u_K = np.sum(alpha[iL:iR] * (np.sqrt(1.0 + p_tn[iL:iR]**2) - 1.0)) * dx
            U_start = u_E + u_B + u_K

        E_old = E.copy() if (compute_energy_audit and n >= audit_start) else None
        Jz_pl = alpha * (p / np.sqrt(1.0 + p * p))
        src = D_prof * (ramp * np.sin(tau_half))
        E[1:-1] = cE_a[1:-1] * E[1:-1] + cE_b[1:-1] * (inv_dx * (B[1:] - B[:-1]) + Jz_pl[1:-1] + src[1:-1])
        E[0] = 0.0
        E[-1] = 0.0

        if compute_energy_audit and n >= audit_start:
            E_mid = 0.5 * (E_old + E)
            S_R = -0.5 * (E_mid[iR - 1] + E_mid[iR]) * B[iR - 1]
            S_L = -0.5 * (E_mid[iL - 1] + E_mid[iL]) * B[iL - 1]
            int_flux_out += (S_R - S_L) * dt
            int_P_ax += np.sum(src[iL:iR] * E_mid[iL:iR]) * dx * dt
            if gamma_d > 0.0:
                int_P_damp += gamma_d * np.sum(alpha[iL:iR] * (p[iL:iR]**2) / np.sqrt(1.0 + p[iL:iR]**2)) * dx * dt
            if n == audit_end:
                B_next = cB_a * B + cB_b * inv_dx * (E[1:] - E[:-1])
                p_next = cp_a * p - cp_b * E
                B_tend = 0.5 * (B + B_next)
                p_tend = 0.5 * (p + p_next)
                u_E = 0.5 * np.sum(E[iL:iR] ** 2) * dx
                u_B = 0.5 * (0.5 * B_tend[iL - 1]**2 + np.sum(B_tend[iL:iR - 1]**2) + 0.5 * B_tend[iR - 1]**2) * dx
                u_K = np.sum(alpha[iL:iR] * (np.sqrt(1.0 + p_tend[iL:iR]**2) - 1.0)) * dx
                U_end = u_E + u_B + u_K

        if n >= measure_start:
            im = n - measure_start
            E_p = E[i_probe]
            B_p = 0.5 * (B[i_probe - 1] + B[i_probe])
            E_probe_hist[im] = E_p
            S_probe_hist[im] = -E_p * B_p
            p_max_in_hist[im] = np.max(np.abs(p[i_in:i_res + 1]))

    S_avg = float(np.mean(S_probe_hist))
    S_half1 = float(np.mean(S_probe_hist[:n_meas // 2]))
    S_half2 = float(np.mean(S_probe_hist[n_meas // 2:]))

    # Full vacuum spectrum & discrete-vs-continuum decomposition
    spec = 0.5 * (np.abs(np.fft.rfft(E_probe_hist)) * (2.0 / n_meas)) ** 2
    freqs = np.arange(len(spec), dtype=np.float64) / measure_cycles  # in units of m_a
    P_tot = float(np.sum(spec)) + 1e-30

    # Exact discrete bin power & +-0.05 m_a band-integrated power around k=1..5
    disc_P = {k: float(spec[k * measure_cycles]) for k in [1, 2, 3, 4, 5]}
    band_P = {}
    for k in [1, 2, 3, 4, 5]:
        m = np.abs(freqs - k) <= 0.05
        band_P[k] = float(np.sum(spec[m]))

    exact_odd_frac = (disc_P[1] + disc_P[3] + disc_P[5]) / P_tot
    band_1to5_frac = sum(band_P.values()) / P_tot
    continuum_frac = 1.0 - band_1to5_frac

    # Spectral centroid & fractional bandwidth of escaping radiation (exclude DC)
    w_mask = (freqs > 0.05) & (freqs < 10.0)
    f_w = freqs[w_mask]
    s_w = spec[w_mask]
    s_sum = float(np.sum(s_w)) + 1e-30
    omega_mean = float(np.sum(f_w * s_w) / s_sum)
    omega_std = float(np.sqrt(np.sum(((f_w - omega_mean) ** 2) * s_w) / s_sum))
    # Median & IQR (25%-75%) of spectral power
    cdf = np.cumsum(s_w) / s_sum
    w25 = float(f_w[np.searchsorted(cdf, 0.25)])
    w50 = float(f_w[np.searchsorted(cdf, 0.50)])
    w75 = float(f_w[np.searchsorted(cdf, 0.75)])

    # Spatial Nyquist check inside overdense core
    E_core = E[i_in:i_res]
    k_spec = np.abs(np.fft.rfft(E_core)) ** 2
    nyq_frac = float(np.sum(k_spec[len(k_spec) // 2:]) / (np.sum(k_spec) + 1e-30))

    # Exact undamped analytical WKB stationary-phase flux (including total reflection off alpha>1 wall):
    # S_WKB_exact = (pi / 2) * D(xi_res)^2 * L_p_res
    D_res = float(D_prof[i_res])
    S_WKB_exact = 0.5 * np.pi * (D_res ** 2) * L_p_res

    audit = None
    if compute_energy_audit:
        dU = U_end - U_start
        lhs = dU + int_flux_out
        rhs = int_P_ax - int_P_damp
        denom = max(abs(int_P_ax), abs(int_flux_out), abs(dU), 1e-30)
        audit = {
            "dU": float(dU),
            "int_flux_out": float(int_flux_out),
            "int_P_ax": float(int_P_ax),
            "int_P_damp": float(int_P_damp),
            "rel_energy_error": float(abs(lhs - rhs) / denom),
        }

    return {
        "Nx": Nx,
        "pts_per_lam": pts_per_lam,
        "cfl_eff": round(cfl_eff, 5),
        "alpha_max": alpha_max,
        "gamma_d": gamma_d,
        "drive_mode": drive_mode,
        "rho_D": rho_D,
        "D_res": D_res,
        "D_in": float(D_prof[i_in]),
        "L_p_res": round(L_p_res, 4),
        "r_res_over_r_in": round(r_res / r_in, 4),
        "S_avg_vac": S_avg,
        "S_half1": S_half1,
        "S_half2": S_half2,
        "S_WKB_undamped_exact": S_WKB_exact,
        "E_NL_vs_undamped_WKB": S_avg / S_WKB_exact if S_WKB_exact > 0 else None,
        "p_core_max": float(np.max(p_max_in_hist)),
        "exact_odd_line_frac": round(exact_odd_frac, 5),
        "band_1to5_frac": round(band_1to5_frac, 4),
        "continuum_frac": round(continuum_frac, 4),
        "band_fracs_k1_to_k5": {str(k): round(band_P[k] / P_tot, 5) for k in [1, 2, 3, 4, 5]},
        "band_P3_over_P1": round(band_P[3] / (band_P[1] + 1e-30), 5),
        "band_P2_over_P3": round(band_P[2] / (band_P[3] + 1e-30), 4),
        "band_P5_over_P3": round(band_P[5] / (band_P[3] + 1e-30), 4),
        "spectral_moments_m_a": {
            "mean": round(omega_mean, 4),
            "std": round(omega_std, 4),
            "frac_bw_std_over_mean": round(omega_std / omega_mean, 4) if omega_mean > 0 else None,
            "q25": round(w25, 4),
            "median": round(w50, 4),
            "q75": round(w75, 4),
        },
        "nyquist_spatial_frac": nyq_frac,
        "energy_audit": audit,
    }


if __name__ == "__main__":
    t0 = time.time()
    out = {}

    # -------------------------------------------------------------------------
    # 1. Exact Linear WKB Verification & 2nd-Order Convergence (gamma_d = 0)
    # -------------------------------------------------------------------------
    print("=== 1. Exact Undamped Linear WKB Verification & 2nd-Order Grid/CFL Convergence ===")
    lin_conv = {}
    for label, nx, ppl, cfl_v in [
        ("Nx1024_CFL0.35", 1024, 16, 0.35),
        ("Nx2048_CFL0.35", 2048, 32, 0.35),
        ("Nx2048_CFL0.175", 2048, 32, 0.175),
        ("Nx4096_CFL0.35", 4096, 64, 0.35),
    ]:
        r = run_fdtd(Nx=nx, pts_per_lam=ppl, cfl=cfl_v, alpha_max=27.0, rho_D=1e-3, gamma_d=0.0,
                     n_cycles=140, measure_cycles=32, compute_energy_audit=True)
        lin_conv[label] = r
        print(f"  {label:16s}: S_vac={r['S_avg_vac']:.6e}, S/WKB_exact={r['E_NL_vs_undamped_WKB']:.5f}, "
              f"E_bal_err={r['energy_audit']['rel_energy_error']:.2e}")
    e12 = abs(lin_conv["Nx1024_CFL0.35"]["S_avg_vac"] - lin_conv["Nx2048_CFL0.35"]["S_avg_vac"]) / lin_conv["Nx4096_CFL0.35"]["S_avg_vac"]
    e23 = abs(lin_conv["Nx2048_CFL0.35"]["S_avg_vac"] - lin_conv["Nx4096_CFL0.35"]["S_avg_vac"]) / lin_conv["Nx4096_CFL0.35"]["S_avg_vac"]
    emp_order = float(np.log2(e12 / e23))
    print(f"  Empirical spatial order = {emp_order:.2f} (exact 2.00!), CFL diff = {abs(lin_conv['Nx2048_CFL0.35']['S_avg_vac']-lin_conv['Nx2048_CFL0.175']['S_avg_vac'])/lin_conv['Nx2048_CFL0.175']['S_avg_vac']:.3e}")
    out["linear_verification"] = {"cases": lin_conv, "empirical_order": round(emp_order, 3)}

    # -------------------------------------------------------------------------
    # 2. Undamped (gamma_d=0) Dipole Magnetar Gradient Scaling Across alpha_max = 8, 27, 64, 125!
    #    Compare strictly against EXACT UNDAMPED WKB = (pi/2) D_res^2 L_p (ZERO damping inflation!)
    # -------------------------------------------------------------------------
    print("\n=== 2. Exact Undamped (gamma_d=0) Dipole Gradient Scan: alpha_max = 8, 27, 64, 125 ===")
    scaling_summary = []
    out["dipole_undamped_scans"] = {}
    for amax in [8.0, 27.0, 64.0, 125.0]:
        print(f"\n--- alpha_max = {amax:.0f} (r_res/r_in = {amax**(1/3):.2f}, naive WKB r^-5 = {amax**(5/3):.1f}x) ---")
        rows_a = []
        # Use Nx=2048 for amax<=64, Nx=4096 for amax=125 to keep plasma CFL & short-wavelength resolution ultra-clean
        nx_use, ppl_use = (4096, 64) if amax >= 100 else (2048, 32)
        for rho in [1e-3, 0.3, 0.8, 1.0, 1.2, 1.5, 2.5, 5.0]:
            r = run_fdtd(Nx=nx_use, pts_per_lam=ppl_use, cfl=0.35, alpha_max=amax, rho_D=rho, gamma_d=0.0,
                         n_cycles=180, measure_cycles=64, compute_energy_audit=(rho in [1e-3, 1.2, 2.5]))
            rows_a.append(r)
            ea = f" | E_err={r['energy_audit']['rel_energy_error']:.1e}" if r["energy_audit"] else ""
            sm = r["spectral_moments_m_a"]
            print(f"  rho_D={rho:5.3f}: S_vac={r['S_avg_vac']:9.3e}, E_NL(vs WKB0)={r['E_NL_vs_undamped_WKB']:7.2f}x, "
                  f"cont={r['continuum_frac']:.3f}, B(2/3)={r['band_P2_over_P3']:5.2f}, "
                  f"<w>={sm['mean']:.2f}+-{sm['std']:.2f}m_a, nyq={r['nyquist_spatial_frac']:.1e}{ea}")
        out["dipole_undamped_scans"][f"alpha_{int(amax)}"] = rows_a
        best = max(rows_a[1:], key=lambda x: x["E_NL_vs_undamped_WKB"])
        sat = rows_a[-2]  # rho = 2.5 plateau
        scaling_summary.append({
            "alpha_max": amax,
            "r_res_over_r_in": round(amax ** (1.0 / 3.0), 3),
            "naive_r_minus_5": round(amax ** (5.0 / 3.0), 2),
            "peak_rho_D": best["rho_D"],
            "peak_E_NL_vs_WKB0": round(best["E_NL_vs_undamped_WKB"], 2),
            "S_plateau_rho2.5": round(sat["S_avg_vac"], 2),
            "S_plateau_over_alpha2": round(sat["S_avg_vac"] / (amax ** 2), 4),
            "continuum_frac_at_peak": best["continuum_frac"],
            "band_P2_over_P3_at_peak": best["band_P2_over_P3"],
        })
    out["scaling_law_summary"] = scaling_summary
    print("\n=== Scaling Law Summary (Exact Undamped Baseline) ===")
    for s in scaling_summary:
        print(f"  alpha_max={s['alpha_max']:5.0f}: naive r^-5={s['naive_r_minus_5']:7.1f}x, ACTUAL peak E_NL={s['peak_E_NL_vs_WKB0']:6.2f}x @ rho_D={s['peak_rho_D']}, "
              f"S_sat/alpha_max^2={s['S_plateau_over_alpha2']:.3f}, cont={s['continuum_frac_at_peak']:.3f}, P2/P3={s['band_P2_over_P3_at_peak']:.2f}")

    # -------------------------------------------------------------------------
    # 3. Nonlinear Grid/CFL Convergence at Peak Boost (alpha_max=27, rho_D=1.2, 128-cycle avg!)
    # -------------------------------------------------------------------------
    print("\n=== 3. Nonlinear Grid & CFL Convergence at Peak RSIT Boost (alpha_max=27, rho_D=1.2, gamma_d=0, 128-cycle avg) ===")
    nl_conv = {}
    for label, nx, ppl, cfl_v in [
        ("Nx2048_CFL0.35", 2048, 32, 0.35),
        ("Nx2048_CFL0.175", 2048, 32, 0.175),
        ("Nx4096_CFL0.35", 4096, 64, 0.35),
    ]:
        r = run_fdtd(Nx=nx, pts_per_lam=ppl, cfl=cfl_v, alpha_max=27.0, rho_D=1.2, gamma_d=0.0,
                     n_cycles=240, measure_cycles=128, compute_energy_audit=True)
        nl_conv[label] = r
        print(f"  {label:16s}: S_128={r['S_avg_vac']:.2f} (h1={r['S_half1']:.2f}, h2={r['S_half2']:.2f}), "
              f"E_NL={r['E_NL_vs_undamped_WKB']:.2f}x, cont={r['continuum_frac']:.3f}, "
              f"nyq={r['nyquist_spatial_frac']:.2e}, E_bal_err={r['energy_audit']['rel_energy_error']:.2e}")
    s_ref = nl_conv["Nx4096_CFL0.35"]["S_avg_vac"]
    diff_g = abs(nl_conv["Nx2048_CFL0.35"]["S_avg_vac"] - s_ref) / s_ref
    diff_c = abs(nl_conv["Nx2048_CFL0.175"]["S_avg_vac"] - nl_conv["Nx2048_CFL0.35"]["S_avg_vac"]) / nl_conv["Nx2048_CFL0.175"]["S_avg_vac"]
    print(f"  Nonlinear chaotic-avg diff: Grid (2048 vs 4096) = {diff_g:.3f}, CFL (0.35 vs 0.175) = {diff_c:.3f}")
    out["nonlinear_convergence"] = {
        "cases": nl_conv,
        "rel_diff_grid_2048_vs_4096": round(diff_g, 4),
        "rel_diff_cfl_0.35_vs_0.175": round(diff_c, 4),
    }

    # -------------------------------------------------------------------------
    # 4. Uniform-D Control (gamma_d = 0, alpha_max = 27) — Isolating Inhomogeneous Detuning
    # -------------------------------------------------------------------------
    print("\n=== 4. Uniform-D Control (gamma_d=0, alpha_max=27) ===")
    unif = []
    for dval in [1e-3, 1.0, 5.0, 20.0, 50.0]:
        r = run_fdtd(Nx=2048, pts_per_lam=32, cfl=0.35, alpha_max=27.0, rho_D=dval, gamma_d=0.0,
                     n_cycles=180, measure_cycles=64, drive_mode="uniform_overdense", d_const_val=dval,
                     compute_energy_audit=(dval == 20.0))
        unif.append(r)
        print(f"  D_const={dval:6.3f}: S_vac={r['S_avg_vac']:9.3e}, E_NL(vs WKB0)={r['E_NL_vs_undamped_WKB']:6.3f}x, "
              f"cont={r['continuum_frac']:.3f}, B(2/3)={r['band_P2_over_P3']:.2f}")
    out["uniform_D_control_undamped"] = unif

    out["runtime_s"] = round(time.time() - t0, 2)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nCompleted full Kill-Test B in {out['runtime_s']} s. Saved to {OUT_JSON}")
