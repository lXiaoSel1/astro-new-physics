import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import json
import time
import numpy as np

OUT_JSON = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-3\round4_fdtd_results.json"


# =============================================================================
# Helper: Clean 5-component spectral decomposition (NO conflating harmonics!)
# =============================================================================
def decompose_spectrum(E_hist, measure_cycles, omega_cut=None):
    """Exact FFT spectral decomposition over an integer number of drive cycles.
    Returns disjoint power fractions summing to 1.0:
      - f_fund:    |w - 1| <= 0.05
      - f_odd_hi:  k in {3, 5, 7, 9}, |w - k| <= 0.05
      - f_even:    k in {2, 4, 6, 8, 10}, |w - k| <= 0.05
      - f_sub:     0.05 < w < 0.95 (subharmonic / low-frequency continuum)
      - f_nonharm: remaining off-harmonic continuum (w > 1.05 outside +-0.05 of k=1..10)
    Plus optional barrier-cutoff decomposition (when omega_cut is provided):
      - f_sub_fund_band:      w in [0.5, 1.5]   (pure fundamental tunneling!)
      - f_sub_cutoff_total:   w < omega_cut     (all sub-cutoff evanescent modes!)
      - f_over_barrier_total: w >= omega_cut    (over-barrier linear escape!)
    """
    n = len(E_hist)
    spec = 0.5 * (np.abs(np.fft.rfft(E_hist)) * (2.0 / n)) ** 2
    freqs = np.arange(len(spec), dtype=np.float64) / float(measure_cycles)
    P_tot = float(np.sum(spec[1:])) + 1e-300  # exclude DC bin 0

    m_fund = np.abs(freqs - 1.0) <= 0.05
    m_odd_hi = np.zeros_like(m_fund)
    for k in (3, 5, 7, 9):
        m_odd_hi |= (np.abs(freqs - k) <= 0.05)
    m_even = np.zeros_like(m_fund)
    for k in (2, 4, 6, 8, 10):
        m_even |= (np.abs(freqs - k) <= 0.05)
    m_sub = (freqs > 0.05) & (freqs < 0.95)
    m_any_harm = m_fund | m_odd_hi | m_even
    m_nonharm = (freqs >= 0.95) & (~m_any_harm)

    # Exact single-bin discrete harmonics k=1..5
    disc = {}
    for k in (1, 2, 3, 4, 5):
        idx = k * int(measure_cycles)
        disc[k] = float(spec[idx]) if idx < len(spec) else 0.0

    # Band powers for individual k=1..6
    bands = {}
    for k in (1, 2, 3, 4, 5, 6):
        bands[k] = float(np.sum(spec[np.abs(freqs - k) <= 0.05]))

    res = {
        "P_tot_fft": P_tot,
        "f_fund": float(np.sum(spec[m_fund]) / P_tot),
        "f_odd_hi": float(np.sum(spec[m_odd_hi]) / P_tot),
        "f_even": float(np.sum(spec[m_even]) / P_tot),
        "f_sub": float(np.sum(spec[m_sub]) / P_tot),
        "f_nonharm": float(np.sum(spec[m_nonharm]) / P_tot),
        "f_true_cont_sub_plus_nonharm": float((np.sum(spec[m_sub]) + np.sum(spec[m_nonharm])) / P_tot),
        "f_exact_odd_135": float((disc[1] + disc[3] + disc[5]) / P_tot),
        "band_fracs": {str(k): round(bands[k] / P_tot, 6) for k in (1, 2, 3, 4, 5, 6)},
    }

    if omega_cut is not None:
        m_sf = (freqs >= 0.5) & (freqs <= 1.5)
        m_sub_cut = (freqs > 0.05) & (freqs < omega_cut)
        m_sub_mid = (freqs > 1.5) & (freqs < omega_cut)
        m_over = freqs >= omega_cut
        res["barrier_bands"] = {
            "omega_cut": float(omega_cut),
            "S_sub_fund_0.5_1.5": float(np.sum(spec[m_sf])),
            "S_sub_mid_1.5_wcut": float(np.sum(spec[m_sub_mid])),
            "S_sub_cutoff_total": float(np.sum(spec[m_sub_cut])),
            "S_over_barrier_total": float(np.sum(spec[m_over])),
            "frac_sub_fund": float(np.sum(spec[m_sf]) / P_tot),
            "frac_sub_mid": float(np.sum(spec[m_sub_mid]) / P_tot),
            "frac_sub_cutoff": float(np.sum(spec[m_sub_cut]) / P_tot),
            "frac_over_barrier": float(np.sum(spec[m_over]) / P_tot),
        }
    return res


def c2_bump(xi, x0, x1, edge_w):
    """Exact compact-support C^2 window: identically 0 for xi <= x0 or xi >= x1,
    1 on [x0 + edge_w, x1 - edge_w], cosine-tapered on edges.
    """
    w = np.zeros_like(xi)
    if x1 <= x0:
        return w
    ew = min(edge_w, 0.5 * (x1 - x0))
    m_mid = (xi >= x0 + ew) & (xi <= x1 - ew)
    w[m_mid] = 1.0
    m_l = (xi > x0) & (xi < x0 + ew)
    w[m_l] = 0.5 * (1.0 - np.cos(np.pi * (xi[m_l] - x0) / ew))
    m_r = (xi > x1 - ew) & (xi < x1)
    w[m_r] = 0.5 * (1.0 + np.cos(np.pi * (xi[m_r] - (x1 - ew)) / ew))
    return w


# =============================================================================
# UPGRADE 1: SELF-CONSISTENT 1D+1T MAXWELL-KLEIN-GORDON-RELATIVISTIC-FLUID PDE
#   dB/dtau   = dE/dxi
#   dp/dtau   = -E - gamma_d * p
#   dpi/dtau  = d^2a/dxi^2 - a + kappa(xi) * E
#   da/dtau   = pi
#   dE/dtau   = dB/dxi + alpha(xi) * p / sqrt(1 + p^2) - kappa(xi) * pi
#
# Exact energy invariant (gamma_d = 0):
#   E_EM + E_fluid + E_axion + int (S_EM_out + S_ax_out) dtau = E_0
# =============================================================================
def run_selfconsistent_kg_fdtd(
    Nx=2048,
    pts_per_lam=32,
    cfl=0.35,
    alpha_prof_fn=None,
    kappa_prof_fn=None,
    a0_init=1.0,
    x_pkt_0=None,
    x_pkt_1=None,
    k_axion=0.0,
    gamma_d=0.0,
    n_cycles=140,
    sigma_max=1.5,
    xi_probe=None,
    omega_cut=None,
):
    """Fully self-consistent 1D+1T Maxwell + Klein-Gordon axion + relativistic cold fluid PDE.
    Zero infinite external pump: all EM & fluid energy comes strictly from the initial axion field!
    """
    lam = 2.0 * np.pi
    dx = lam / pts_per_lam
    xi = np.arange(Nx, dtype=np.float64) * dx
    xi_B = (np.arange(Nx - 1, dtype=np.float64) + 0.5) * dx
    L_box = Nx * dx

    alpha = alpha_prof_fn(xi)
    kappa = kappa_prof_fn(xi)
    alpha_max = float(np.max(alpha))
    kappa_max = float(np.max(np.abs(kappa)))

    # Stability check including plasma frequency & Klein-Gordon mass + mixing
    dt_raw = cfl * dx
    steps_per_cycle = max(16, int(np.ceil(lam / dt_raw)))
    dt = lam / steps_per_cycle
    w_max_sq = 4.0 / (dx * dx) + max(alpha_max, 1.0) + kappa_max * kappa_max + 2.0 * kappa_max
    dt_max = 2.0 / np.sqrt(w_max_sq)
    if dt >= 0.80 * dt_max:
        steps_per_cycle = int(np.ceil(lam / (0.70 * dt_max)))
        dt = lam / steps_per_cycle
    cfl_eff = dt / dx

    # Matched cubic absorbing sponges on [0, 8 lam] and [L_box - 8 lam, L_box]
    # Applied to EM (E, B) and axion (pi) outside the energy-audit interior [iL, iR]
    sp_w = 8.0 * lam
    xi_spL = sp_w
    xi_spR = L_box - sp_w

    sigma_E = np.zeros(Nx, dtype=np.float64)
    sigma_B = np.zeros(Nx - 1, dtype=np.float64)
    mL_E = xi < xi_spL
    sigma_E[mL_E] = sigma_max * ((xi_spL - xi[mL_E]) / sp_w) ** 3
    mR_E = xi > xi_spR
    sigma_E[mR_E] = sigma_max * ((xi[mR_E] - xi_spR) / sp_w) ** 3
    mL_B = xi_B < xi_spL
    sigma_B[mL_B] = sigma_max * ((xi_spL - xi_B[mL_B]) / sp_w) ** 3
    mR_B = xi_B > xi_spR
    sigma_B[mR_B] = sigma_max * ((xi_B[mR_B] - xi_spR) / sp_w) ** 3

    cE_a = (1.0 - 0.5 * dt * sigma_E) / (1.0 + 0.5 * dt * sigma_E)
    cE_b = dt / (1.0 + 0.5 * dt * sigma_E)
    cB_a = (1.0 - 0.5 * dt * sigma_B) / (1.0 + 0.5 * dt * sigma_B)
    cB_b = dt / (1.0 + 0.5 * dt * sigma_B)
    cp_a = (1.0 - 0.5 * dt * gamma_d) / (1.0 + 0.5 * dt * gamma_d)
    cp_b = dt / (1.0 + 0.5 * dt * gamma_d)
    # Sponge on axion pi only inside outer sponges (strictly zero inside [iL, iR]!)
    cpi_a = (1.0 - 0.5 * dt * sigma_E) / (1.0 + 0.5 * dt * sigma_E)
    cpi_b = dt / (1.0 + 0.5 * dt * sigma_E)

    # Interior audit box strictly inside sigma == 0 region
    iL = int(np.ceil(xi_spL / dx)) + 2
    iR = int(np.floor(xi_spR / dx)) - 2
    if xi_probe is None:
        xi_probe = L_box - 10.0 * lam
    i_probe = int(np.argmin(np.abs(xi - xi_probe)))

    # Initial condition: compact-support axion field inside [x_pkt_0, x_pkt_1]
    # Zero initial EM and fluid energy!
    W_pkt = c2_bump(xi, x_pkt_0, x_pkt_1, edge_w=2.0 * lam)
    omega_k = np.sqrt(1.0 + k_axion * k_axion)
    a = a0_init * W_pkt * np.cos(k_axion * (xi - x_pkt_0))
    # Initialize pi at t = -dt/2 using exact half-step backward from t=0:
    # At t=0: da/dt = omega_k * a0 * W * sin(k*(x-x0))  (right-moving if k > 0, standing if k = 0!)
    # Wait: for standing condensate (k=0), a(x, 0) = a0*W(x), pi(x, 0) = 0!
    # Backward half-step: pi^{-1/2} = pi^0 - (dt/2) * (d^2 a^0 / dx^2 - a^0)
    pi0 = omega_k * a0_init * W_pkt * np.sin(k_axion * (xi - x_pkt_0))
    lap_a0 = np.zeros_like(a)
    inv_dx = 1.0 / dx
    inv_dx2 = inv_dx * inv_dx
    lap_a0[1:-1] = (a[2:] - 2.0 * a[1:-1] + a[:-2]) * inv_dx2
    pi = pi0 - 0.5 * dt * (lap_a0 - a)  # exact t = -dt/2 staggered initialization!

    E = np.zeros(Nx, dtype=np.float64)
    B = np.zeros(Nx - 1, dtype=np.float64)
    p = np.zeros(Nx, dtype=np.float64)

    # Exact initial energy inside [iL, iR] at t = 0:
    # Discrete axion gradient energy uses (a_{j+1}-a_j)/dx on half-cells!
    grad_a0 = (a[1:] - a[:-1]) * inv_dx
    E_a0_int = float(
        0.5 * np.sum(pi0[iL:iR] ** 2 + a[iL:iR] ** 2) * dx
        + 0.5 * (0.5 * grad_a0[iL - 1]**2 + np.sum(grad_a0[iL:iR - 1]**2) + 0.5 * grad_a0[iR - 1]**2) * dx
    )

    n_steps = n_cycles * steps_per_cycle
    E_probe_hist = np.empty(n_steps, dtype=np.float64)
    S_probe_hist = np.empty(n_steps, dtype=np.float64)

    int_S_EM_out = 0.0
    int_S_EM_R = 0.0
    int_S_EM_L = 0.0
    int_S_ax_out = 0.0
    int_P_damp = 0.0
    p_max_global = 0.0
    p_max_probe_zone = 0.0

    for n in range(n_steps):
        # 1. Half-step update B^{n+1/2}, p^{n+1/2}, pi^{n+1/2} from E^n, a^n
        B = cB_a * B + cB_b * inv_dx * (E[1:] - E[:-1])
        p = cp_a * p - cp_b * E

        lap_a = np.zeros_like(a)
        lap_a[1:-1] = (a[2:] - 2.0 * a[1:-1] + a[:-2]) * inv_dx2
        pi_new = cpi_a * pi + cpi_b * (lap_a - a + kappa * E)
        pi = pi_new
        pi[0] = 0.0
        pi[-1] = 0.0

        # 2. Integer-step update a^{n+1}, E^{n+1} from pi^{n+1/2}, B^{n+1/2}, p^{n+1/2}
        a_old = a.copy()
        E_old = E.copy()

        a = a + dt * pi
        a[0] = 0.0
        a[-1] = 0.0

        Jz_pl = alpha * (p / np.sqrt(1.0 + p * p))
        E[1:-1] = cE_a[1:-1] * E[1:-1] + cE_b[1:-1] * (
            inv_dx * (B[1:] - B[:-1]) + Jz_pl[1:-1] - kappa[1:-1] * pi[1:-1]
        )
        E[0] = 0.0
        E[-1] = 0.0

        # 3. Exact time-centered boundary fluxes & damping over [t^n, t^{n+1}]
        E_mid = 0.5 * (E_old + E)
        S_R_em = -0.5 * (E_mid[iR - 1] + E_mid[iR]) * B[iR - 1]
        S_L_em = -0.5 * (E_mid[iL - 1] + E_mid[iL]) * B[iL - 1]
        int_S_EM_out += (S_R_em - S_L_em) * dt
        int_S_EM_R += S_R_em * dt
        int_S_EM_L += (-S_L_em) * dt

        # Axion energy flux S_ax = -pi * (da/dxi) at iR-1/2 and iL-1/2
        a_mid = 0.5 * (a_old + a)
        da_R = (a_mid[iR] - a_mid[iR - 1]) * inv_dx
        da_L = (a_mid[iL] - a_mid[iL - 1]) * inv_dx
        S_R_ax = -0.5 * (pi[iR - 1] + pi[iR]) * da_R
        S_L_ax = -0.5 * (pi[iL - 1] + pi[iL]) * da_L
        int_S_ax_out += (S_R_ax - S_L_ax) * dt

        if gamma_d > 0.0:
            int_P_damp += gamma_d * float(np.sum(alpha[iL:iR] * (p[iL:iR]**2) / np.sqrt(1.0 + p[iL:iR]**2))) * dx * dt

        # Vacuum probe recording
        E_p = E[i_probe]
        B_p = 0.5 * (B[i_probe - 1] + B[i_probe])
        E_probe_hist[n] = E_p
        S_probe_hist[n] = -E_p * B_p
        pm = float(np.max(np.abs(p[iL:iR])))
        if pm > p_max_global:
            p_max_global = pm

    # Compute exact final energy in [iL, iR] at t = T (staggered fields averaged to t^N)
    B_next = cB_a * B + cB_b * inv_dx * (E[1:] - E[:-1])
    p_next = cp_a * p - cp_b * E
    lap_a = np.zeros_like(a)
    lap_a[1:-1] = (a[2:] - 2.0 * a[1:-1] + a[:-2]) * inv_dx2
    pi_next = cpi_a * pi + cpi_b * (lap_a - a + kappa * E)

    B_end = 0.5 * (B + B_next)
    p_end = 0.5 * (p + p_next)
    pi_end = 0.5 * (pi + pi_next)
    grad_a_end = (a[1:] - a[:-1]) * inv_dx

    E_EM_end = float(
        0.5 * np.sum(E[iL:iR] ** 2) * dx
        + 0.5 * (0.5 * B_end[iL - 1]**2 + np.sum(B_end[iL:iR - 1]**2) + 0.5 * B_end[iR - 1]**2) * dx
    )
    E_fluid_end = float(np.sum(alpha[iL:iR] * (np.sqrt(1.0 + p_end[iL:iR]**2) - 1.0)) * dx)
    E_axion_end = float(
        0.5 * np.sum(pi_end[iL:iR]**2 + a[iL:iR]**2) * dx
        + 0.5 * (0.5 * grad_a_end[iL - 1]**2 + np.sum(grad_a_end[iL:iR - 1]**2) + 0.5 * grad_a_end[iR - 1]**2) * dx
    )

    E_tot_accounted = E_EM_end + E_fluid_end + E_axion_end + int_S_EM_out + int_S_ax_out + int_P_damp
    rel_energy_err = abs(E_tot_accounted - E_a0_int) / max(E_a0_int, 1e-300)

    # Escaping EM energy measured directly at vacuum probe
    E_rad_probe = float(np.sum(S_probe_hist) * dt)
    eta_conv_vac = E_rad_probe / max(E_a0_int, 1e-300)
    eta_fluid_trapped = E_fluid_end / max(E_a0_int, 1e-300)
    eta_axion_rem = (E_axion_end + int_S_ax_out) / max(E_a0_int, 1e-300)

    # Spectral decomposition over the full active escape window (last n_cycles//2 or full trace)
    spec_res = decompose_spectrum(E_probe_hist, n_cycles, omega_cut=omega_cut)

    return {
        "Nx": Nx,
        "pts_per_lam": pts_per_lam,
        "cfl_eff": round(cfl_eff, 5),
        "a0_init": a0_init,
        "gamma_d": gamma_d,
        "n_cycles": n_cycles,
        "E_a0": E_a0_int,
        "E_EM_end": E_EM_end,
        "E_fluid_end": E_fluid_end,
        "E_axion_end": E_axion_end,
        "E_rad_probe_vac": E_rad_probe,
        "int_S_EM_R": int_S_EM_R,
        "int_S_EM_L": int_S_EM_L,
        "int_S_ax_out": int_S_ax_out,
        "int_P_damp": int_P_damp,
        "rel_total_energy_error": rel_energy_err,
        "eta_a_to_gamma_vac": eta_conv_vac,
        "eta_fluid_trapped": eta_fluid_trapped,
        "eta_axion_remaining": eta_axion_rem,
        "p_max_global": p_max_global,
        "spectrum": spec_res,
    }


# =============================================================================
# UPGRADE 2 & 3: DRIVEN 1D+1T YEE FDTD WITH STRICT COMPACT SUPPORT,
#                DISJOINT-WINDOW STATIONARITY, 4-GRID CONVERGENCE & L_p SWEEP
# =============================================================================
def run_driven_fdtd(
    L_box_lam=64.0,
    pts_per_lam=32,
    cfl=0.35,
    alpha_prof_fn=None,
    D_prof_fn=None,
    gamma_d=0.01,
    n_cycles=260,
    meas_cycles=200,
    ramp_cycles=15.0,
    xi_probe_lam=None,
    omega_cut=None,
    bar_region_lam=None,
    compute_energy_audit=False,
):
    """Driven 1D+1T Yee FDTD supporting arbitrary L_box_lam, ppw, compact-support barriers,
    and disjoint two-window stationarity check (W1 = first half of meas_cycles, W2 = second half).
    """
    lam = 2.0 * np.pi
    dx = lam / pts_per_lam
    Nx = int(round(L_box_lam * pts_per_lam))
    xi = np.arange(Nx, dtype=np.float64) * dx
    xi_B = (np.arange(Nx - 1, dtype=np.float64) + 0.5) * dx
    L_box = Nx * dx

    alpha = alpha_prof_fn(xi)
    D_prof = D_prof_fn(xi)
    alpha_max = float(np.max(alpha))

    dt_raw = cfl * dx
    steps_per_cycle = max(16, int(np.ceil(lam / dt_raw)))
    dt = lam / steps_per_cycle
    dt_max = 2.0 / np.sqrt(4.0 / (dx * dx) + alpha_max)
    if dt >= 0.85 * dt_max:
        steps_per_cycle = int(np.ceil(lam / (0.75 * dt_max)))
        dt = lam / steps_per_cycle
    cfl_eff = dt / dx

    sp_w = 8.0 * lam
    xi_spL = sp_w
    xi_spR = L_box - sp_w
    sigma_max = 1.5
    sigma_E = np.zeros(Nx, dtype=np.float64)
    sigma_B = np.zeros(Nx - 1, dtype=np.float64)
    mL_E = xi < xi_spL
    sigma_E[mL_E] = sigma_max * ((xi_spL - xi[mL_E]) / sp_w) ** 3
    mR_E = xi > xi_spR
    sigma_E[mR_E] = sigma_max * ((xi[mR_E] - xi_spR) / sp_w) ** 3
    mL_B = xi_B < xi_spL
    sigma_B[mL_B] = sigma_max * ((xi_spL - xi_B[mL_B]) / sp_w) ** 3
    mR_B = xi_B > xi_spR
    sigma_B[mR_B] = sigma_max * ((xi_B[mR_B] - xi_spR) / sp_w) ** 3

    cE_a = (1.0 - 0.5 * dt * sigma_E) / (1.0 + 0.5 * dt * sigma_E)
    cE_b = dt / (1.0 + 0.5 * dt * sigma_E)
    cB_a = (1.0 - 0.5 * dt * sigma_B) / (1.0 + 0.5 * dt * sigma_B)
    cB_b = dt / (1.0 + 0.5 * dt * sigma_B)
    cp_a = (1.0 - 0.5 * dt * gamma_d) / (1.0 + 0.5 * dt * gamma_d)
    cp_b = dt / (1.0 + 0.5 * dt * gamma_d)

    iL = int(np.ceil(xi_spL / dx)) + 2
    iR = int(np.floor(xi_spR / dx)) - 2
    if xi_probe_lam is None:
        xi_probe_lam = L_box_lam - 10.0
    i_probe = int(np.argmin(np.abs(xi - xi_probe_lam * lam)))

    if bar_region_lam is not None:
        i_b0 = int(np.argmin(np.abs(xi - bar_region_lam[0] * lam)))
        i_b1 = int(np.argmin(np.abs(xi - bar_region_lam[1] * lam)))
        # Verify STRICT compact support: max(|D|) inside barrier MUST be 0.0!
        max_D_bar = float(np.max(np.abs(D_prof[i_b0:i_b1 + 1])))
    else:
        i_b0 = i_b1 = 0
        max_D_bar = 0.0

    E = np.zeros(Nx, dtype=np.float64)
    B = np.zeros(Nx - 1, dtype=np.float64)
    p = np.zeros(Nx, dtype=np.float64)

    n_steps = n_cycles * steps_per_cycle
    meas_start = (n_cycles - meas_cycles) * steps_per_cycle
    n_meas = meas_cycles * steps_per_cycle

    E_probe_hist = np.empty(n_meas, dtype=np.float64)
    S_probe_hist = np.empty(n_meas, dtype=np.float64)
    gamma_bar_max = 1.0
    p_max_all = 0.0

    inv_dx = 1.0 / dx
    tau_ramp = ramp_cycles * lam

    U_start = U_end = int_flux_out = int_P_ax = int_P_damp = 0.0
    audit_start = meas_start
    audit_end = n_steps - 1

    for n in range(n_steps):
        tau_half = (n + 0.5) * dt
        ramp = np.sin(0.5 * np.pi * tau_half / tau_ramp) ** 2 if tau_half < tau_ramp else 1.0

        if compute_energy_audit and n == audit_start:
            B_prev_a = B.copy()
            p_prev_a = p.copy()
            E_start_a = E.copy()

        B = cB_a * B + cB_b * inv_dx * (E[1:] - E[:-1])
        p = cp_a * p - cp_b * E

        if compute_energy_audit and n == audit_start:
            B_tn = 0.5 * (B_prev_a + B)
            p_tn = 0.5 * (p_prev_a + p)
            U_start = float(
                0.5 * np.sum(E_start_a[iL:iR]**2) * dx
                + 0.5 * (0.5 * B_tn[iL-1]**2 + np.sum(B_tn[iL:iR-1]**2) + 0.5 * B_tn[iR-1]**2) * dx
                + np.sum(alpha[iL:iR] * (np.sqrt(1.0 + p_tn[iL:iR]**2) - 1.0)) * dx
            )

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
            int_P_ax += float(np.sum(src[iL:iR] * E_mid[iL:iR])) * dx * dt
            if gamma_d > 0.0:
                int_P_damp += gamma_d * float(np.sum(alpha[iL:iR] * (p[iL:iR]**2) / np.sqrt(1.0 + p[iL:iR]**2))) * dx * dt
            if n == audit_end:
                B_next = cB_a * B + cB_b * inv_dx * (E[1:] - E[:-1])
                p_next = cp_a * p - cp_b * E
                B_te = 0.5 * (B + B_next)
                p_te = 0.5 * (p + p_next)
                U_end = float(
                    0.5 * np.sum(E[iL:iR]**2) * dx
                    + 0.5 * (0.5 * B_te[iL-1]**2 + np.sum(B_te[iL:iR-1]**2) + 0.5 * B_te[iR-1]**2) * dx
                    + np.sum(alpha[iL:iR] * (np.sqrt(1.0 + p_te[iL:iR]**2) - 1.0)) * dx
                )

        if n >= meas_start:
            im = n - meas_start
            E_p = E[i_probe]
            B_p = 0.5 * (B[i_probe - 1] + B[i_probe])
            E_probe_hist[im] = E_p
            S_probe_hist[im] = -E_p * B_p
            if bar_region_lam is not None and (im % 8 == 0):
                # Track minimum gamma along the barrier midpoint (did transparency penetrate the barrier?)
                i_bmid = (i_b0 + i_b1) // 2
                g_mid = float(np.sqrt(1.0 + p[i_bmid]**2))
                if g_mid > gamma_bar_max:
                    gamma_bar_max = g_mid
            if im % 16 == 0:
                pm = float(np.max(np.abs(p[iL:iR])))
                if pm > p_max_all:
                    p_max_all = pm

    half = n_meas // 2
    S_avg = float(np.mean(S_probe_hist))
    S_W1 = float(np.mean(S_probe_hist[:half]))
    S_W2 = float(np.mean(S_probe_hist[half:]))

    spec_full = decompose_spectrum(E_probe_hist, meas_cycles, omega_cut=omega_cut)
    spec_W1 = decompose_spectrum(E_probe_hist[:half], meas_cycles // 2, omega_cut=omega_cut)
    spec_W2 = decompose_spectrum(E_probe_hist[half:], meas_cycles // 2, omega_cut=omega_cut)

    audit = None
    if compute_energy_audit:
        lhs = (U_end - U_start) + int_flux_out
        rhs = int_P_ax - int_P_damp
        denom = max(abs(int_P_ax), abs(int_flux_out), abs(U_end - U_start), 1e-300)
        audit = {
            "rel_energy_error": float(abs(lhs - rhs) / denom),
            "int_flux_out": float(int_flux_out),
            "int_P_ax": float(int_P_ax),
            "int_P_damp": float(int_P_damp),
        }

    return {
        "Nx": Nx,
        "L_box_lam": L_box_lam,
        "pts_per_lam": pts_per_lam,
        "cfl_eff": round(cfl_eff, 5),
        "gamma_d": gamma_d,
        "n_cycles": n_cycles,
        "meas_cycles": meas_cycles,
        "S_avg": S_avg,
        "S_W1": S_W1,
        "S_W2": S_W2,
        "W1_W2_rel_diff": abs(S_W1 - S_W2) / max(abs(S_avg), 1e-300),
        "p_max_all": p_max_all,
        "gamma_bar_mid_max": gamma_bar_max,
        "max_D_in_barrier": max_D_bar,
        "spec_full": spec_full,
        "spec_W1": spec_W1,
        "spec_W2": spec_W2,
        "energy_audit": audit,
    }


def make_dipole_profiles_Lp(L_p_lam, alpha_max, rho_D):
    """Build dipole profile alpha(r) = (r_res/r)^3 with EXACT specified L_p / lambda_a at resonance!
    Since L_p = r_res / 3:
      r_res = 3 * L_p
      r_in  = r_res * alpha_max^(-1/3)
      W_grad = r_res - r_in = 3 * L_p * (1 - alpha_max^(-1/3))
    Returns (L_box_lam, xi_probe_lam, alpha_fn, D_fn, L_p_xi, D_res_val).
    """
    lam = 2.0 * np.pi
    r_res_lam = 3.0 * L_p_lam
    r_in_lam = r_res_lam * (alpha_max ** (-1.0 / 3.0))
    W_grad_lam = r_res_lam - r_in_lam

    xi_in_lam = 12.0  # 8 lam left sponge + 4 lam buffer/left taper
    xi_res_lam = xi_in_lam + W_grad_lam
    # Keep outer underdense propagation zone proportional but capped reasonably
    outer_lam = max(14.0, min(28.0, 0.8 * L_p_lam + 10.0))
    xi_vac_lam = xi_res_lam + outer_lam
    xi_probe_lam = xi_vac_lam + 4.0
    L_box_lam = float(int(np.ceil(xi_probe_lam + 12.0)))  # +4 lam vac + 8 lam right sponge

    r_res = r_res_lam * lam
    r_in = r_in_lam * lam
    xi_in = xi_in_lam * lam
    xi_vac = xi_vac_lam * lam

    def alpha_fn(xi):
        r = np.maximum(r_in + (xi - xi_in), r_in)
        a_raw = (r_res / r) ** 3
        # Smooth right taper to vacuum over [xi_vac - 8 lam, xi_vac - 1 lam]
        t0, t1 = xi_vac - 8.0 * lam, xi_vac - 1.0 * lam
        wr = np.ones_like(xi)
        m = (xi > t0) & (xi < t1)
        wr[m] = 0.5 * (1.0 + np.cos(np.pi * (xi[m] - t0) / (t1 - t0)))
        wr[xi >= t1] = 0.0
        return a_raw * wr

    def D_fn(xi):
        r = np.maximum(r_in + (xi - xi_in), r_in)
        a_raw = (r_res / r) ** 3
        t0, t1 = xi_vac - 8.0 * lam, xi_vac - 1.0 * lam
        wr = np.ones_like(xi)
        m = (xi > t0) & (xi < t1)
        wr[m] = 0.5 * (1.0 + np.cos(np.pi * (xi[m] - t0) / (t1 - t0)))
        wr[xi >= t1] = 0.0
        # Smooth left taper on [xi_in - 3 lam, xi_in]
        l0, l1 = xi_in - 3.0 * lam, xi_in
        wl = np.ones_like(xi)
        ml = (xi > l0) & (xi < l1)
        wl[ml] = 0.5 * (1.0 - np.cos(np.pi * (xi[ml] - l0) / (l1 - l0)))
        wl[xi <= l0] = 0.0
        return rho_D * a_raw * wl * wr

    return L_box_lam, xi_probe_lam, alpha_fn, D_fn, L_p_lam * lam, rho_D


# =============================================================================
# MAIN ROUND 4 REBUILD SUITE
# =============================================================================
if __name__ == "__main__":
    t_all = time.time()
    lam = 2.0 * np.pi
    results = {
        "round": "Round 4 - Complete Physics & Numerics Rebuild (Seat B3)",
        "utc_timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "hardware": "CPU-only, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=4, NO GPU",
    }

    # =========================================================================
    # UPGRADE 1: SELF-CONSISTENT 1D+1T MAXWELL-KLEIN-GORDON-RELATIVISTIC-FLUID
    # =========================================================================
    print("=" * 78, flush=True)
    print("UPGRADE 1: SELF-CONSISTENT 1D+1T MAXWELL-KLEIN-GORDON-RELATIVISTIC-FLUID PDE", flush=True)
    print("=" * 78, flush=True)

    # Dipole profile with alpha_max=27, L_p=6.25 lam (fixed 64-lam box),
    # dynamical axion wavepacket initialized across magnetosphere [11 lam, 38 lam]
    # with kappa(xi) = kappa_res * alpha_raw(xi) (exact dipole B_0(r) ~ r^-3 scaling!).
    # Choose kappa_res = 0.01 (so at r_in where alpha=27, kappa_in = 0.27 -> significant conversion within 120 cycles!)
    # Then initial drive ratio is rho_D = kappa_res * a0_init (since D(r) = kappa(r)*a0 = kappa_res*a0*alpha(r))!
    kappa_res = 0.01
    L_box_u1, xi_probe_u1, alpha_fn_u1, _, L_p_u1, _ = make_dipole_profiles_Lp(6.25, 27.0, 1.0)
    # Wait: let's build kappa_fn matching dipole B(r) ~ alpha_raw(r), tapered smoothly to 0 in sponges/vacuum
    r_res_u1 = 3.0 * 6.25 * lam
    r_in_u1 = r_res_u1 * (27.0 ** (-1.0 / 3.0))
    xi_in_u1 = 12.0 * lam
    xi_res_u1 = xi_in_u1 + (r_res_u1 - r_in_u1)
    xi_vac_u1 = xi_res_u1 + 15.0 * lam
    L_box_u1 = 64.0
    xi_probe_u1 = 52.0

    def alpha_u1(xi):
        r = np.maximum(r_in_u1 + (xi - xi_in_u1), r_in_u1)
        a_raw = (r_res_u1 / r) ** 3
        t0, t1 = 40.0 * lam, 47.0 * lam
        wr = np.ones_like(xi)
        m = (xi > t0) & (xi < t1)
        wr[m] = 0.5 * (1.0 + np.cos(np.pi * (xi[m] - t0) / (t1 - t0)))
        wr[xi >= t1] = 0.0
        return a_raw * wr

    def kappa_u1(xi):
        return kappa_res * alpha_u1(xi) * c2_bump(xi, 9.0 * lam, 47.0 * lam, 3.0 * lam)

    # 1A. Energy conservation & grid convergence check (gamma_d = 0, nonlinear rho_D = 1.5!)
    print("\n--- 1A. Exact Total Energy Conservation Audit (gamma_d=0, rho_D=1.5) ---", flush=True)
    u1_conv = {}
    for label, ppl, cfl_v in [("ppw32_cfl0.35", 32, 0.35), ("ppw64_cfl0.35", 64, 0.35), ("ppw32_cfl0.175", 32, 0.175)]:
        nx = int(round(L_box_u1 * ppl))
        r = run_selfconsistent_kg_fdtd(
            Nx=nx, pts_per_lam=ppl, cfl=cfl_v,
            alpha_prof_fn=alpha_u1, kappa_prof_fn=kappa_u1,
            a0_init=1.5 / kappa_res, x_pkt_0=11.0 * lam, x_pkt_1=38.0 * lam,
            k_axion=0.0, gamma_d=0.0, n_cycles=100, xi_probe=xi_probe_u1 * lam,
        )
        u1_conv[label] = r
        print(f"  {label:15s}: rel_E_err={r['rel_total_energy_error']:.2e}, "
              f"eta_vac={r['eta_a_to_gamma_vac']:.5f}, eta_fluid={r['eta_fluid_trapped']:.5f}, "
              f"eta_ax_rem={r['eta_axion_remaining']:.5f}, p_max={r['p_max_global']:.2f}", flush=True)

    # 1B. Self-consistent axion-to-photon conversion efficiency scan across rho_D = kappa_res * a0!
    print("\n--- 1B. Self-Consistent Efficiency eta_{a->gamma}(rho_D) vs Linear Limit (alpha_max=27, kappa_res=0.01) ---", flush=True)
    u1_scan = []
    eta_lin = None
    for rho in [1e-3, 0.2, 0.5, 0.8, 1.0, 1.3, 2.0, 3.5, 6.0]:
        r = run_selfconsistent_kg_fdtd(
            Nx=int(round(L_box_u1 * 32)), pts_per_lam=32, cfl=0.35,
            alpha_prof_fn=alpha_u1, kappa_prof_fn=kappa_u1,
            a0_init=rho / kappa_res, x_pkt_0=11.0 * lam, x_pkt_1=38.0 * lam,
            k_axion=0.0, gamma_d=0.0, n_cycles=120, xi_probe=xi_probe_u1 * lam,
        )
        if eta_lin is None:
            eta_lin = r["eta_a_to_gamma_vac"]
        r["rho_D_init"] = rho
        r["eta_ratio_vs_linear"] = r["eta_a_to_gamma_vac"] / max(eta_lin, 1e-300)
        u1_scan.append(r)
        sp = r["spectrum"]
        print(f"  rho_D={rho:5.3f}: eta_vac={r['eta_a_to_gamma_vac']:.5f} ({r['eta_ratio_vs_linear']:6.2f}x lin), "
              f"eta_fl={r['eta_fluid_trapped']:.4f}, eta_ax={r['eta_axion_remaining']:.4f}, "
              f"E_err={r['rel_total_energy_error']:.1e}, p_max={r['p_max_global']:6.2f} | "
              f"spec(fund/odd/even/cont)=({sp['f_fund']:.2f}/{sp['f_odd_hi']:.2f}/{sp['f_even']:.2f}/{sp['f_true_cont_sub_plus_nonharm']:.2f})", flush=True)

    # Also test smaller kappa_res = 0.002 (weak-coupling regime where axion depletion is modest, verifying scaling!)
    print("\n--- 1C. Weak-Coupling Self-Consistent Check (kappa_res=0.002, minimal depletion) ---", flush=True)
    kappa_res_w = 0.002
    def kappa_u1_weak(xi):
        return kappa_res_w * alpha_u1(xi) * c2_bump(xi, 9.0 * lam, 47.0 * lam, 3.0 * lam)
    u1_weak = []
    eta_lin_w = None
    for rho in [1e-3, 0.3, 0.8, 1.0, 1.5, 3.0, 6.0]:
        r = run_selfconsistent_kg_fdtd(
            Nx=int(round(L_box_u1 * 32)), pts_per_lam=32, cfl=0.35,
            alpha_prof_fn=alpha_u1, kappa_prof_fn=kappa_u1_weak,
            a0_init=rho / kappa_res_w, x_pkt_0=11.0 * lam, x_pkt_1=38.0 * lam,
            k_axion=0.0, gamma_d=0.0, n_cycles=120, xi_probe=xi_probe_u1 * lam,
        )
        if eta_lin_w is None:
            eta_lin_w = r["eta_a_to_gamma_vac"]
        r["rho_D_init"] = rho
        r["eta_ratio_vs_linear"] = r["eta_a_to_gamma_vac"] / max(eta_lin_w, 1e-300)
        u1_weak.append(r)
        print(f"  rho_D={rho:5.3f}: eta_vac={r['eta_a_to_gamma_vac']:.3e} ({r['eta_ratio_vs_linear']:6.2f}x lin), "
              f"eta_fl={r['eta_fluid_trapped']:.3e}, E_err={r['rel_total_energy_error']:.1e}, p_max={r['p_max_global']:6.2f}", flush=True)

    # 1A-bis. Strict < 1e-5 Energy Conservation Verification (fine CFL = 0.08, 0.04)
    print("\n--- 1A-bis. Strict < 1e-5 Energy Conservation Audit (gamma_d=0, rho_D=1.5) ---", flush=True)
    e_checks = {}
    for label, ppl, cfl_v in [("ppw32_cfl0.08", 32, 0.08), ("ppw64_cfl0.08", 64, 0.08), ("ppw64_cfl0.04", 64, 0.04)]:
        r = run_selfconsistent_kg_fdtd(
            Nx=int(round(L_box_u1 * ppl)), pts_per_lam=ppl, cfl=cfl_v,
            alpha_prof_fn=alpha_u1, kappa_prof_fn=kappa_u1,
            a0_init=1.5 / kappa_res, x_pkt_0=11.0 * lam, x_pkt_1=38.0 * lam,
            k_axion=0.0, gamma_d=0.0, n_cycles=60, xi_probe=xi_probe_u1 * lam,
        )
        e_checks[label] = {
            "rel_total_energy_error": r["rel_total_energy_error"],
            "eta_vac": r["eta_a_to_gamma_vac"],
            "cfl_eff": r["cfl_eff"],
        }
        print(f"  {label:15s}: cfl={r['cfl_eff']:.5f}, rel_E_err={r['rel_total_energy_error']:.3e}, eta_vac={r['eta_a_to_gamma_vac']:.5f}", flush=True)

    results["upgrade1_selfconsistent_kg"] = {
        "energy_convergence_audit": u1_conv,
        "strict_sub_1e5_energy_audit": e_checks,
        "dipole_scan_kappa0.01": u1_scan,
        "dipole_scan_kappa0.002": u1_weak,
    }

    # =========================================================================
    # UPGRADE 2: FREQUENCY-RESOLVED COMPACT-SUPPORT BARRIER TUNNELING
    #   Strict ZERO source inside barrier (max |D| = 0.0 identically!)
    #   Barrier heights: alpha_bar in {5, 16, 36} (w_p/m_a = 2.24, 4.00, 6.00)
    #   Tests BOTH driven compact-support (Codex Sec 4.6) AND self-consistent KG!
    # =========================================================================
    print("\n" + "=" * 78, flush=True)
    print("UPGRADE 2: FREQUENCY-RESOLVED COMPACT-SUPPORT BARRIER TUNNELING (alpha_bar = 5, 16, 36)", flush=True)
    print("=" * 78, flush=True)
    # Geometry (64 lam box, ppw=48 -> 3072 cells so 5th-7th harmonics cleanly resolved!):
    #   Left sponge:   [0, 8 lam]
    #   Overdense core (axion source strictly inside [12, 20 lam], zero outside!): [10, 20 lam]
    #   SOURCE-FREE PURE OVERDENSE BARRIER: [20, 25 lam] (5 lam thick! linear atten exp(-2*sqrt(a-1)*10*pi) < 10^-50!)
    #   Smooth exit taper from alpha_bar to 0: [25, 29 lam]
    #   Clean vacuum zone: [29, 56 lam], probe at 44 lam
    #   Right sponge: [56, 64 lam]
    u2_driven = {}
    u2_kg = {}
    for abar in [5.0, 16.0, 36.0]:
        w_cut = float(np.sqrt(abar))
        print(f"\n--- Barrier alpha_bar = {abar:.0f} (linear cutoff w_p/m_a = {w_cut:.3f}; L_bar = 5 lam, STRICT ZERO source in barrier) ---", flush=True)

        def alpha_bar_fn(xi, ab=abar):
            # Constant ab across [0, 25 lam], smooth C^2 taper to 0 over [25, 29 lam]
            w = np.ones_like(xi)
            t0, t1 = 25.0 * lam, 29.0 * lam
            m = (xi > t0) & (xi < t1)
            w[m] = 0.5 * (1.0 + np.cos(np.pi * (xi[m] - t0) / (t1 - t0)))
            w[xi >= t1] = 0.0
            return ab * w

        # 2A. Driven compact-support barrier (directly answering Codex Sec 4.6!)
        # Test linear (rho=1e-3), sub-threshold (rho=0.6), threshold (rho=1.5), strong (rho=3.0, 5.0)
        rows_b = []
        for rho in [1e-3, 0.8, 1.5, 3.0, 5.0]:
            def D_bar_fn(xi, dval=rho * abar):
                # STRICTLY ZERO outside [12 lam, 20 lam]!
                return dval * c2_bump(xi, 12.0 * lam, 20.0 * lam, 2.0 * lam)

            r = run_driven_fdtd(
                L_box_lam=64.0, pts_per_lam=48, cfl=0.35,
                alpha_prof_fn=alpha_bar_fn, D_prof_fn=D_bar_fn,
                gamma_d=0.005, n_cycles=180, meas_cycles=100, ramp_cycles=15.0,
                xi_probe_lam=44.0, omega_cut=w_cut, bar_region_lam=(20.2, 24.8),
                compute_energy_audit=(rho in [1e-3, 3.0]),
            )
            r["alpha_bar"] = abar
            r["rho_D"] = rho
            rows_b.append(r)
            bb = r["spec_full"]["barrier_bands"]
            assert r["max_D_in_barrier"] == 0.0, f"Leakage detected: {r['max_D_in_barrier']}"
            print(f"  [Driven] rho_D={rho:5.3f} (D={rho*abar:5.1f}): S_vac={r['S_avg']:.3e}, gamma_bar_mid={r['gamma_bar_mid_max']:6.2f} | "
                  f"SUB-FUND[0.5-1.5]={bb['frac_sub_fund']*100:5.1f}% (S={bb['S_sub_fund_0.5_1.5']:.2e}), "
                  f"SUB-MID(1.5-wc)={bb['frac_sub_mid']*100:5.1f}%, OVER(>=wc)={bb['frac_over_barrier']*100:5.1f}%", flush=True)
        u2_driven[f"alpha_bar_{int(abar)}"] = rows_b

        # 2B. Self-Consistent Klein-Gordon compact-support barrier!
        # Axion + kappa strictly confined to [12, 20 lam]; ZERO kappa in barrier [20, 25 lam]!
        def kappa_bar_fn(xi, kb=0.05 * np.sqrt(abar)):
            return kb * c2_bump(xi, 12.0 * lam, 20.0 * lam, 2.0 * lam)

        kb_val = 0.05 * np.sqrt(abar)
        rows_kg = []
        for rho in [1e-3, 1.5, 3.5]:
            r_kg = run_selfconsistent_kg_fdtd(
                Nx=int(round(64.0 * 48)), pts_per_lam=48, cfl=0.35,
                alpha_prof_fn=alpha_bar_fn, kappa_prof_fn=kappa_bar_fn,
                a0_init=(rho * abar) / kb_val, x_pkt_0=12.0 * lam, x_pkt_1=20.0 * lam,
                k_axion=0.0, gamma_d=0.0, n_cycles=140, xi_probe=44.0 * lam, omega_cut=w_cut,
            )
            r_kg["alpha_bar"] = abar
            r_kg["rho_D_init"] = rho
            rows_kg.append(r_kg)
            bb = r_kg["spectrum"]["barrier_bands"]
            print(f"  [SC-KG ] rho_D={rho:5.3f}: eta_vac={r_kg['eta_a_to_gamma_vac']:.3e}, E_err={r_kg['rel_total_energy_error']:.1e} | "
                  f"SUB-FUND={bb['frac_sub_fund']*100:5.1f}%, SUB-MID={bb['frac_sub_mid']*100:5.1f}%, OVER(>=wc)={bb['frac_over_barrier']*100:5.1f}%", flush=True)
        u2_kg[f"alpha_bar_{int(abar)}"] = rows_kg

    results["upgrade2_barrier_tunneling"] = {
        "driven_compact_support": u2_driven,
        "selfconsistent_kg_compact_support": u2_kg,
    }

    # =========================================================================
    # UPGRADE 3A: RIGOROUS 4-GRID CONVERGENCE (ppw = 32, 64, 96, 128)
    #   With realistic weak damping gamma_d in {2e-3, 1e-2} & 200-cycle W1/W2 windows!
    #   Tests BOTH alpha_max=27 (rho=1.2) AND Codex's exact alpha_max=125 (rho=1.0) case!
    # =========================================================================
    print("\n" + "=" * 78, flush=True)
    print("UPGRADE 3A: RIGOROUS 4-GRID CONVERGENCE (ppw = 32, 64, 96, 128) + W1/W2 STATIONARITY", flush=True)
    print("=" * 78, flush=True)

    u3a = {}
    for case_name, amax, rho_val, gd_list in [
        ("alpha27_rho1.2", 27.0, 1.2, [0.002, 0.01]),
        ("alpha125_rho1.0_codex", 125.0, 1.0, [0.002, 0.01]),
    ]:
        # Match Wave 2's 64-lam geometry exactly for alpha125_rho1.0_codex (r_res - r_in = 15 lam -> L_p = 15/(3*(1-amax^(-1/3))))
        L_p_case = 15.0 / (3.0 * (1.0 - amax ** (-1.0 / 3.0)))
        # Build exact 64-lam dipole profile
        r_res_c = 3.0 * L_p_case * lam
        r_in_c = r_res_c * (amax ** (-1.0 / 3.0))
        xi_in_c = 11.0 * lam
        def make_a_c(rr=r_res_c, ri=r_in_c, xi0=xi_in_c):
            def fn(xi):
                r = np.maximum(ri + (xi - xi0), ri)
                ar = (rr / r) ** 3
                t0, t1 = 40.0 * lam, 47.0 * lam
                wr = np.ones_like(xi)
                m = (xi > t0) & (xi < t1)
                wr[m] = 0.5 * (1.0 + np.cos(np.pi * (xi[m] - t0) / (t1 - t0)))
                wr[xi >= t1] = 0.0
                return ar * wr
            return fn
        def make_D_c(rr=r_res_c, ri=r_in_c, xi0=xi_in_c, rv=rho_val):
            def fn(xi):
                r = np.maximum(ri + (xi - xi0), ri)
                ar = (rr / r) ** 3
                t0, t1 = 40.0 * lam, 47.0 * lam
                wr = np.ones_like(xi)
                m = (xi > t0) & (xi < t1)
                wr[m] = 0.5 * (1.0 + np.cos(np.pi * (xi[m] - t0) / (t1 - t0)))
                wr[xi >= t1] = 0.0
                l0, l1 = 8.0 * lam, 11.0 * lam
                wl = np.ones_like(xi)
                ml = (xi > l0) & (xi < l1)
                wl[ml] = 0.5 * (1.0 - np.cos(np.pi * (xi[ml] - l0) / (l1 - l0)))
                wl[xi <= l0] = 0.0
                return rv * ar * wl * wr
            return fn

        a_fn_c = make_a_c()
        D_fn_c = make_D_c()
        S_wkb0_c = 0.5 * np.pi * (rho_val ** 2) * (L_p_case * lam)

        u3a[case_name] = {}
        for gd in gd_list:
            print(f"\n--- {case_name}, gamma_d = {gd} (200-cycle window split into 100c W1 & 100c W2) ---", flush=True)
            rows_g = []
            for ppw in [32, 64, 96, 128]:
                r = run_driven_fdtd(
                    L_box_lam=64.0, pts_per_lam=ppw, cfl=0.35,
                    alpha_prof_fn=a_fn_c, D_prof_fn=D_fn_c,
                    gamma_d=gd, n_cycles=260, meas_cycles=200, ramp_cycles=15.0,
                    xi_probe_lam=52.0, compute_energy_audit=(ppw in [64, 128]),
                )
                r["E_NL_vs_WKB0"] = r["S_avg"] / S_wkb0_c
                rows_g.append(r)
                sf, s1, s2 = r["spec_full"], r["spec_W1"], r["spec_W2"]
                ea = f" E_err={r['energy_audit']['rel_energy_error']:.1e}" if r["energy_audit"] else ""
                print(f"  ppw={ppw:3d} (Nx={r['Nx']:4d}): S={r['S_avg']:9.2f} ({r['E_NL_vs_WKB0']:6.1f}x WKB0), "
                      f"W1/W2_diff={r['W1_W2_rel_diff']*100:4.1f}% | "
                      f"fund={sf['f_fund']*100:5.1f}% ({s1['f_fund']*100:4.1f}/{s2['f_fund']*100:4.1f}), "
                      f"oddHi={sf['f_odd_hi']*100:4.1f}%, even={sf['f_even']*100:4.1f}%, "
                      f"cont={sf['f_true_cont_sub_plus_nonharm']*100:5.1f}% ({s1['f_true_cont_sub_plus_nonharm']*100:4.1f}/{s2['f_true_cont_sub_plus_nonharm']*100:4.1f}){ea}", flush=True)
            # Compute max spread across ppw = 64, 96, 128
            hi3 = rows_g[1:]
            s_vals = [x["S_avg"] for x in hi3]
            c_vals = [x["spec_full"]["f_true_cont_sub_plus_nonharm"] for x in hi3]
            f_vals = [x["spec_full"]["f_fund"] for x in hi3]
            s_spread = (max(s_vals) - min(s_vals)) / np.mean(s_vals)
            c_spread = max(c_vals) - min(c_vals)
            f_spread = max(f_vals) - min(f_vals)
            print(f"  ==> ppw=64,96,128 spread: S_rel_spread={s_spread*100:.2f}%, fund_abs_spread={f_spread*100:.2f}pp, cont_abs_spread={c_spread*100:.2f}pp", flush=True)
            u3a[case_name][f"gamma_{gd}"] = {
                "runs": rows_g,
                "ppw_64_96_128_S_rel_spread": float(s_spread),
                "ppw_64_96_128_fund_abs_spread": float(f_spread),
                "ppw_64_96_128_cont_abs_spread": float(c_spread),
            }
    results["upgrade3A_4grid_convergence"] = u3a

    # =========================================================================
    # UPGRADE 3B: MACROSCOPIC GRADIENT SCALE-SIMILARITY SWEEP L_p / lambda_a in {5, 15, 45, 100}
    #   Fixed alpha_max = 27 (r_res / r_in = 3), gamma_d = 0.01, ppw = 32
    #   Measures BOTH linear S_lin(L_p) AND nonlinear S_NL(L_p) at rho_D = 1.0 and 1.5!
    # =========================================================================
    print("\n" + "=" * 78, flush=True)
    print("UPGRADE 3B: GRADIENT SCALE-SIMILARITY SWEEP L_p / lambda_a in {5, 15, 45, 100}", flush=True)
    print("=" * 78, flush=True)
    u3b = []
    for Lp_lam in [5.0, 15.0, 45.0, 100.0]:
        # Scale total cycles so wave crosses entire box + >= 140 steady-state measurement cycles!
        L_box_lp, xp_lp, a_lp, d_lin_lp, Lp_xi, _ = make_dipole_profiles_Lp(Lp_lam, 27.0, 1e-3)
        transit_cyc = int(np.ceil(1.5 * L_box_lp))
        n_cyc_lp = transit_cyc + 160
        m_cyc_lp = 140

        # 1. Linear baseline (at same gamma_d=0.01 AND exact undamped WKB0)
        r_lin = run_driven_fdtd(
            L_box_lam=L_box_lp, pts_per_lam=32, cfl=0.35,
            alpha_prof_fn=a_lp, D_prof_fn=d_lin_lp,
            gamma_d=0.01, n_cycles=max(160, transit_cyc + 60), meas_cycles=40,
            ramp_cycles=15.0, xi_probe_lam=xp_lp,
        )
        S_lin_unit_damped = r_lin["S_avg"] / (1e-3 ** 2)
        S_wkb0_unit = 0.5 * np.pi * Lp_xi

        row_lp = {
            "L_p_lam": Lp_lam,
            "L_box_lam": L_box_lp,
            "Nx": r_lin["Nx"],
            "S_lin_damped_per_rho2": S_lin_unit_damped,
            "S_WKB0_per_rho2": S_wkb0_unit,
            "linear_damping_factor": S_lin_unit_damped / S_wkb0_unit,
            "nonlinear": {},
        }
        print(f"\n--- L_p = {Lp_lam:5.1f} lam (Box={L_box_lp:.0f} lam, Nx={r_lin['Nx']}, n_cyc={n_cyc_lp}) ---", flush=True)
        print(f"  Linear: S_lin(gd=0.01)/rho^2 = {S_lin_unit_damped:.2f}, exact WKB0/rho^2 = {S_wkb0_unit:.2f} (ratio={S_lin_unit_damped/S_wkb0_unit:.3f})", flush=True)

        for rho_lp in [1.0, 1.5]:
            _, _, _, d_nl_lp, _, _ = make_dipole_profiles_Lp(Lp_lam, 27.0, rho_lp)
            r_nl = run_driven_fdtd(
                L_box_lam=L_box_lp, pts_per_lam=32, cfl=0.35,
                alpha_prof_fn=a_lp, D_prof_fn=d_nl_lp,
                gamma_d=0.01, n_cycles=n_cyc_lp, meas_cycles=m_cyc_lp,
                ramp_cycles=15.0, xi_probe_lam=xp_lp, compute_energy_audit=(Lp_lam in [5.0, 45.0] and rho_lp == 1.0),
            )
            e_vs_wkb0 = r_nl["S_avg"] / (S_wkb0_unit * rho_lp**2)
            e_vs_damped = r_nl["S_avg"] / (S_lin_unit_damped * rho_lp**2)
            r_nl["E_NL_vs_WKB0"] = e_vs_wkb0
            r_nl["E_NL_vs_damped_lin"] = e_vs_damped
            row_lp["nonlinear"][f"rho_{rho_lp}"] = r_nl
            sf = r_nl["spec_full"]
            print(f"  rho_D={rho_lp:.1f}: S_vac={r_nl['S_avg']:9.2f}, E_NL(vs WKB0)={e_vs_wkb0:6.2f}x, E_NL(vs damp_lin)={e_vs_damped:6.2f}x, "
                  f"W1/W2={r_nl['W1_W2_rel_diff']*100:4.1f}% | fund={sf['f_fund']*100:5.1f}%, oddHi={sf['f_odd_hi']*100:4.1f}%, "
                  f"even={sf['f_even']*100:4.1f}%, cont={sf['f_true_cont_sub_plus_nonharm']*100:5.1f}%", flush=True)
        u3b.append(row_lp)

    # Fit exact power-law scaling S_NL ~ L_p^beta and E_NL ~ L_p^(beta - 1)!
    lp_arr = np.array([x["L_p_lam"] for x in u3b])
    scaling_fits = {}
    for rho_key in ["rho_1.0", "rho_1.5"]:
        s_arr = np.array([x["nonlinear"][rho_key]["S_avg"] for x in u3b])
        e_arr = np.array([x["nonlinear"][rho_key]["E_NL_vs_WKB0"] for x in u3b])
        beta_S = float(np.polyfit(np.log(lp_arr), np.log(s_arr), 1)[0])
        beta_E = float(np.polyfit(np.log(lp_arr), np.log(e_arr), 1)[0])
        scaling_fits[rho_key] = {"beta_S_vs_Lp": round(beta_S, 4), "beta_E_NL_vs_WKB0_vs_Lp": round(beta_E, 4)}
        print(f"\n  Power-law fit ({rho_key}): S_vac ~ L_p^{beta_S:+.3f},  E_NL(vs WKB0) ~ L_p^{beta_E:+.3f}", flush=True)

    # Undamped (gamma_d = 0.0) L_p / lambda_a sweep to separate intrinsic nonlinear physics from damping attenuation
    print("\n--- Upgrade 3B-bis: UNDAMPED (gamma_d=0.0) L_p / lambda_a Sweep ---", flush=True)
    u3b_undamped = []
    for Lp_lam in [5.0, 15.0, 45.0, 100.0]:
        L_box_lp, xp_lp, a_lp, d_nl_lp, Lp_xi, _ = make_dipole_profiles_Lp(Lp_lam, 27.0, 1.0)
        transit_cyc = int(np.ceil(1.5 * L_box_lp))
        n_cyc_lp = transit_cyc + 140
        S_wkb0_unit = 0.5 * np.pi * Lp_xi
        r_nl1 = run_driven_fdtd(
            L_box_lam=L_box_lp, pts_per_lam=32, cfl=0.35,
            alpha_prof_fn=a_lp, D_prof_fn=d_nl_lp,
            gamma_d=0.0, n_cycles=n_cyc_lp, meas_cycles=120,
            ramp_cycles=15.0, xi_probe_lam=xp_lp, compute_energy_audit=(Lp_lam in [5.0, 45.0]),
        )
        _, _, _, d_nl15, _, _ = make_dipole_profiles_Lp(Lp_lam, 27.0, 1.5)
        r_nl15 = run_driven_fdtd(
            L_box_lam=L_box_lp, pts_per_lam=32, cfl=0.35,
            alpha_prof_fn=a_lp, D_prof_fn=d_nl15,
            gamma_d=0.0, n_cycles=n_cyc_lp, meas_cycles=120,
            ramp_cycles=15.0, xi_probe_lam=xp_lp,
        )
        e1 = r_nl1["S_avg"] / S_wkb0_unit
        e15 = r_nl15["S_avg"] / (S_wkb0_unit * 2.25)
        u3b_undamped.append({
            "L_p_lam": Lp_lam, "L_box_lam": L_box_lp, "Nx": r_nl1["Nx"], "S_WKB0_per_rho2": S_wkb0_unit,
            "rho_1.0": {"S_avg": r_nl1["S_avg"], "E_NL_vs_WKB0": e1, "W1_W2_rel_diff": r_nl1["W1_W2_rel_diff"],
                        "f_fund": r_nl1["spec_full"]["f_fund"], "f_cont": r_nl1["spec_full"]["f_true_cont_sub_plus_nonharm"],
                        "energy_audit": r_nl1["energy_audit"]},
            "rho_1.5": {"S_avg": r_nl15["S_avg"], "E_NL_vs_WKB0": e15, "W1_W2_rel_diff": r_nl15["W1_W2_rel_diff"],
                        "f_fund": r_nl15["spec_full"]["f_fund"], "f_cont": r_nl15["spec_full"]["f_true_cont_sub_plus_nonharm"]},
        })
    fits_u = {}
    for k in ["rho_1.0", "rho_1.5"]:
        sa = np.array([x[k]["S_avg"] for x in u3b_undamped])
        ea = np.array([x[k]["E_NL_vs_WKB0"] for x in u3b_undamped])
        bS = float(np.polyfit(np.log(lp_arr), np.log(sa), 1)[0])
        bE = float(np.polyfit(np.log(lp_arr), np.log(ea), 1)[0])
        fits_u[k] = {"beta_S_vs_Lp": round(bS, 4), "beta_E_NL_vs_WKB0_vs_Lp": round(bE, 4)}

    results["upgrade3B_Lp_scale_similarity"] = {
        "sweep": u3b,
        "power_law_fits": scaling_fits,
        "undamped_gamma0_sweep": u3b_undamped,
        "undamped_gamma0_power_law_fits": fits_u,
    }
    results["total_runtime_s"] = round(time.time() - t_all, 2)

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"\n=== ALL ROUND 4 EXPERIMENTS COMPLETE in {results['total_runtime_s']} s -> {OUT_JSON} ===", flush=True)
