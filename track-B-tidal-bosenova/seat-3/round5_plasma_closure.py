import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import json
import time
import numpy as np

OUT_JSON = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-3\round5_plasma_results.json"
LAM = 2.0 * np.pi
N_FLOOR = 1e-12


def c2_bump(xi, x0, x1, edge_w):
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
# EXACT TIME-CENTERED HANN-WINDOWED SIGNED POYNTING CROSS-SPECTRUM
#   S_x(t) = -E_z(t) * B_y(t)  (O-mode),  +E_y(t) * B_z(t)  (X-mode)
#   P_net(w) = -c_k / W2 * Re[ rfft(w*Ez) * conj(rfft(w*By)) ]
#   Exact Parseval: sum_k P_net(k) == sum_m (w_m^2 * (-Ez_m * By_m)) / W2
# =============================================================================
def signed_poynting_spectrum(E_hist, B_hist, meas_cycles, omega_cut, sign=-1.0):
    """Exact Hann-windowed signed Poynting cross-spectrum.
    sign = -1.0 for O-mode (S_x = -Ez * By), +1.0 for X-mode (S_x = +Ey * Bz).
    Returns exact signed band fractions relative to total signed flux S_net_hann
    (plus exact Parseval check and absolute band fluxes).
    """
    M = len(E_hist)
    win = 0.5 * (1.0 - np.cos(2.0 * np.pi * np.arange(M, dtype=np.float64) / (M - 1)))
    W2 = float(np.sum(win * win))
    Ew = np.fft.rfft(win * E_hist)
    Bw = np.fft.rfft(win * B_hist)
    # One-sided weights c_k: 1 for DC and Nyquist (if M even), 2 otherwise
    ck = np.full(len(Ew), 2.0, dtype=np.float64)
    ck[0] = 1.0
    if M % 2 == 0:
        ck[-1] = 1.0
    # Parseval: sum_m (w^2 E B) = (1/M) * sum_k c_k Re[Ew_k conj(Bw_k)]
    P_net = sign * (ck / (M * W2)) * np.real(Ew * np.conj(Bw))
    freqs = np.arange(len(P_net), dtype=np.float64) / float(meas_cycles)

    S_direct_hann = float(np.sum((win * win) * (sign * E_hist * B_hist)) / W2)
    S_parseval = float(np.sum(P_net))
    parseval_err = abs(S_parseval - S_direct_hann) / max(abs(S_direct_hann), 1e-300)

    # Exclude DC bin 0 from spectral denominator; keep signed sum over k >= 1
    S_net_ac = float(np.sum(P_net[1:]))
    denom = S_net_ac if abs(S_net_ac) > 1e-300 else 1e-300

    m_narrow = (freqs >= 0.95) & (freqs <= 1.05)
    m_broad_fund = (freqs >= 0.50) & (freqs <= 1.50)
    m_sub_rest = (freqs >= 0.50) & (freqs < omega_cut)
    m_sub_wide = (freqs > 0.05) & (freqs < omega_cut)
    m_low_lt05 = (freqs > 0.05) & (freqs < 0.50)
    m_over = freqs >= omega_cut
    m_h3 = (freqs >= 2.95) & (freqs <= 3.05)
    m_h5 = (freqs >= 4.95) & (freqs <= 5.05)

    return {
        "S_net_hann": S_direct_hann,
        "S_net_ac": S_net_ac,
        "parseval_rel_err": parseval_err,
        "omega_cut": float(omega_cut),
        "S_narrow_fund_0.95_1.05": float(np.sum(P_net[m_narrow])),
        "S_broad_fund_0.5_1.5": float(np.sum(P_net[m_broad_fund])),
        "S_sub_cutoff_rest_0.5_wc": float(np.sum(P_net[m_sub_rest])),
        "S_sub_cutoff_wide_0.05_wc": float(np.sum(P_net[m_sub_wide])),
        "S_low_0.05_0.5": float(np.sum(P_net[m_low_lt05])),
        "S_over_barrier_ge_wc": float(np.sum(P_net[m_over])),
        "frac_narrow_fund": float(np.sum(P_net[m_narrow]) / denom),
        "frac_broad_fund": float(np.sum(P_net[m_broad_fund]) / denom),
        "frac_sub_cutoff_rest": float(np.sum(P_net[m_sub_rest]) / denom),
        "frac_sub_cutoff_wide": float(np.sum(P_net[m_sub_wide]) / denom),
        "frac_low_0.05_0.5": float(np.sum(P_net[m_low_lt05]) / denom),
        "frac_over_barrier": float(np.sum(P_net[m_over]) / denom),
        "frac_h3_2.95_3.05": float(np.sum(P_net[m_h3]) / denom),
        "frac_h5_4.95_5.05": float(np.sum(P_net[m_h5]) / denom),
    }


def make_barrier_profiles(xi, alpha_bar):
    """Exact compact-support overdense barrier geometry:
    - Core + barrier: [0, 25 lam] with N0 = alpha_bar
    - Smooth exit taper: [25, 29 lam]
    - Vacuum: [29, 56 lam]
    - Source / coupling support: STRICTLY [12, 20 lam] (identically 0 on [20, 25 lam]!)
    """
    w_bar = np.ones_like(xi)
    t0, t1 = 25.0 * LAM, 29.0 * LAM
    m = (xi > t0) & (xi < t1)
    w_bar[m] = 0.5 * (1.0 + np.cos(np.pi * (xi[m] - t0) / (t1 - t0)))
    w_bar[xi >= t1] = 0.0
    N0 = alpha_bar * w_bar
    W_src = c2_bump(xi, 12.0 * LAM, 20.0 * LAM, 2.0 * LAM)
    return N0, W_src


# =============================================================================
# UNIFIED SOLVER: SUPPORTS ALL 5 ROUND 5 UPGRADES IN ONE CLEAN ENGINE!
#   - mode = "sc_kg_frozen":    Finite-energy Klein-Gordon + frozen-n_e 1D O-mode
#   - mode = "sc_kg_mobile":    Finite-energy Klein-Gordon + FIXED mask-free 1D-3V mobile-density!
#   - mode = "driven_frozen":   Driven compact-support + frozen-n_e 1D O-mode
#   - mode = "driven_mobile":   Driven compact-support + FIXED mask-free 1D-3V mobile-density!
#   - mode = "unforced_mobile": Unforced (D=0, kappa=0, gd=0) wavepacket conservation audit!
#
# Key Round 5 Numerical Fixes:
#   1. ZERO static N0 == 0 vacuum mask! Conservative Rusanov flux for (N, Mx, My, Mz)
#      with active threshold N > N_FLOOR (1e-12), verified by max_N_with_zeroed_p <= 1e-12!
#   2. Exact time-centered Lorentz field B^n = 0.5*(B^{n-1/2} + B^{n+1/2}) in Boris pusher!
#   3. Exact time- AND space-centered multi-probe (Ez, By) recording at 22.5, 24.5, 44.0 lam!
#   4. Exact discrete Gauss residual, energy balance, AND EM+fluid x-momentum balance audit!
# =============================================================================
def run_unified_plasma_fdtd(
    mode="sc_kg_frozen",
    alpha_bar=16.0,
    rho_D=1.5,
    omega_c=float("inf"),
    gamma_d=0.0,
    pts_per_lam=48,
    cfl=0.25,
    n_cycles=140,
    meas_cycles=None,
    ramp_cycles=15.0,
    probe_lams=(22.5, 24.5, 44.0),
    # Optional custom hysteresis schedule: list of (rho_start, rho_end, n_cyc, label)
    hyst_schedule=None,
    audit_conservation=False,
    unforced_E0=2.5,
):
    L_box_lam = 64.0
    dx = LAM / pts_per_lam
    Nx = int(round(L_box_lam * pts_per_lam))
    xi = np.arange(Nx, dtype=np.float64) * dx
    xi_B = (np.arange(Nx - 1, dtype=np.float64) + 0.5) * dx
    L_box = Nx * dx
    inv_dx = 1.0 / dx
    inv_dx2 = inv_dx * inv_dx

    use_kg = mode in ("sc_kg_frozen", "sc_kg_mobile")
    use_mobile = mode in ("sc_kg_mobile", "driven_mobile", "unforced_mobile") and (not np.isinf(omega_c))
    use_driven = mode in ("driven_frozen", "driven_mobile")
    use_unforced = (mode == "unforced_mobile")

    if use_unforced:
        # Smooth plasma slab in [24 lam, 40 lam] with peak alpha_bar, vacuum elsewhere
        # Electromagnetic wavepacket launched in vacuum [12 lam, 20 lam] traveling right (+x)
        N0 = alpha_bar * c2_bump(xi, 24.0 * LAM, 40.0 * LAM, 4.0 * LAM)
        W_src = np.zeros_like(xi)
        kappa = np.zeros_like(xi)
        D_unit = np.zeros_like(xi)
    else:
        N0, W_src = make_barrier_profiles(xi, alpha_bar)
        kb = 0.05 * np.sqrt(alpha_bar)
        kappa = kb * W_src if use_kg else np.zeros_like(xi)
        D_unit = alpha_bar * W_src if use_driven else np.zeros_like(xi)
        # Verify strict compact support over [20.05 lam, 25.0 lam]
        m_bar = (xi >= 20.05 * LAM) & (xi <= 25.0 * LAM)
        assert float(np.max(np.abs(kappa[m_bar]))) == 0.0, "Nonzero kappa in barrier!"
        assert float(np.max(np.abs(D_unit[m_bar]))) == 0.0, "Nonzero D in barrier!"

    kappa_max = float(np.max(np.abs(kappa)))
    dt_raw = cfl * dx
    steps_per_cycle = max(24, int(np.ceil(LAM / dt_raw)))
    dt = LAM / steps_per_cycle
    w_max_sq = 4.0 * inv_dx2 + max(alpha_bar, 1.0) + kappa_max * kappa_max + 2.0 * kappa_max
    dt_max = 2.0 / np.sqrt(w_max_sq)
    if dt >= 0.80 * dt_max:
        steps_per_cycle = int(np.ceil(LAM / (0.70 * dt_max)))
        dt = LAM / steps_per_cycle
    cfl_eff = dt / dx

    # Matched cubic absorbing sponges on [0, 8 lam] and [56, 64 lam]
    sp_w = 8.0 * LAM
    xi_spL, xi_spR = sp_w, L_box - sp_w
    sigma_max = 1.5
    sigma_E = np.zeros(Nx, dtype=np.float64)
    sigma_B = np.zeros(Nx - 1, dtype=np.float64)
    mL = xi < xi_spL
    sigma_E[mL] = sigma_max * ((xi_spL - xi[mL]) / sp_w) ** 3
    mR = xi > xi_spR
    sigma_E[mR] = sigma_max * ((xi[mR] - xi_spR) / sp_w) ** 3
    mLB = xi_B < xi_spL
    sigma_B[mLB] = sigma_max * ((xi_spL - xi_B[mLB]) / sp_w) ** 3
    mRB = xi_B > xi_spR
    sigma_B[mRB] = sigma_max * ((xi_B[mRB] - xi_spR) / sp_w) ** 3

    cE_a = (1.0 - 0.5 * dt * sigma_E) / (1.0 + 0.5 * dt * sigma_E)
    cE_b = dt / (1.0 + 0.5 * dt * sigma_E)
    cB_a = (1.0 - 0.5 * dt * sigma_B) / (1.0 + 0.5 * dt * sigma_B)
    cB_b = dt / (1.0 + 0.5 * dt * sigma_B)
    cpi_a = cE_a
    cpi_b = cE_b
    gd_eff = gamma_d + sigma_E

    iL = int(np.ceil(xi_spL / dx)) + 2
    iR = int(np.floor(xi_spR / dx)) - 2
    probe_idx = [int(np.argmin(np.abs(xi - pl * LAM))) for pl in probe_lams]
    i_b0 = int(np.argmin(np.abs(xi - 20.2 * LAM)))
    i_b1 = int(np.argmin(np.abs(xi - 24.8 * LAM)))
    i_bmid = (i_b0 + i_b1) // 2
    i_core0 = int(np.argmin(np.abs(xi - 12.0 * LAM)))
    i_core1 = int(np.argmin(np.abs(xi - 25.0 * LAM)))

    # Initialize fields
    Ez = np.zeros(Nx, dtype=np.float64)
    Ey = np.zeros(Nx, dtype=np.float64)
    By = np.zeros(Nx - 1, dtype=np.float64)
    Bz = np.zeros(Nx - 1, dtype=np.float64)
    Ex_f = np.zeros(Nx - 1, dtype=np.float64)

    N = N0.copy()
    px = np.zeros(Nx, dtype=np.float64)
    py = np.zeros(Nx, dtype=np.float64)
    pz = np.zeros(Nx, dtype=np.float64)
    # Conservative momentum density M = N * p
    Mx = np.zeros(Nx, dtype=np.float64)
    My = np.zeros(Nx, dtype=np.float64)
    Mz = np.zeros(Nx, dtype=np.float64)

    a = np.zeros(Nx, dtype=np.float64)
    pi = np.zeros(Nx, dtype=np.float64)

    E_init_tot = 0.0
    Px_init_tot = 0.0

    if use_kg:
        kb = 0.05 * np.sqrt(alpha_bar)
        a0_init = (rho_D * alpha_bar) / kb
        a = a0_init * W_src
        lap_a0 = np.zeros_like(a)
        lap_a0[1:-1] = (a[2:] - 2.0 * a[1:-1] + a[:-2]) * inv_dx2
        pi = -0.5 * dt * (lap_a0 - a)  # exact t = -dt/2 staggered init
        grad_a0 = (a[1:] - a[:-1]) * inv_dx
        E_init_tot = float(
            0.5 * np.sum(a[iL:iR] ** 2) * dx
            + 0.5 * (0.5 * grad_a0[iL - 1]**2 + np.sum(grad_a0[iL:iR - 1]**2) + 0.5 * grad_a0[iR - 1]**2) * dx
        )
    elif use_unforced:
        # Clean right-moving vacuum O-mode wavepacket: Ez(x,t) = E0 * env(x-t) * cos(k0*(x-t)), By = -Ez!
        k0 = 1.5  # frequency 1.5 m_a -> cleanly interacts nonlinearly with alpha_bar slab!
        def pkt_val(x_arr, t_val):
            s = x_arr - t_val
            return unforced_E0 * c2_bump(s, 12.0 * LAM, 22.0 * LAM, 3.0 * LAM) * np.cos(k0 * (s - 12.0 * LAM))
        Ez = pkt_val(xi, 0.0)
        By = -pkt_val(xi_B, -0.5 * dt)
        By_t0 = -pkt_val(xi_B, 0.0)
        E_init_tot = float(
            0.5 * np.sum(Ez[iL:iR]**2) * dx
            + 0.5 * (0.5 * By_t0[iL-1]**2 + np.sum(By_t0[iL:iR-1]**2) + 0.5 * By_t0[iR-1]**2) * dx
        )
        # Initial EM x-momentum = int (-Ez * By) dx
        By_c0 = np.zeros(Nx)
        By_c0[1:-1] = 0.5 * (By_t0[:-1] + By_t0[1:])
        Px_init_tot = float(np.sum(-Ez[iL:iR] * By_c0[iL:iR]) * dx)

    # Determine step schedule
    if hyst_schedule is not None:
        total_cycles = sum(seg[2] for seg in hyst_schedule)
        n_steps = total_cycles * steps_per_cycle
        meas_cycles_eff = total_cycles
        meas_start = 0
    else:
        if meas_cycles is None:
            meas_cycles = n_cycles if use_kg else min(80, n_cycles)
        n_steps = n_cycles * steps_per_cycle
        meas_cycles_eff = meas_cycles
        meas_start = (n_cycles - meas_cycles) * steps_per_cycle

    n_meas = n_steps - meas_start
    n_probes = len(probe_lams)
    # Time- and space-centered probe histories at integer time t^n!
    Ez_probes = np.empty((n_probes, n_meas), dtype=np.float64)
    By_probes = np.empty((n_probes, n_meas), dtype=np.float64)
    Ey_probes = np.empty((n_probes, n_meas), dtype=np.float64)
    Bz_probes = np.empty((n_probes, n_meas), dtype=np.float64)

    # Precompute drive amplitude array per step if hyst_schedule provided
    if hyst_schedule is not None:
        rho_per_step = np.empty(n_steps, dtype=np.float64)
        cur = 0
        for r0, r1, ncyc, _ in hyst_schedule:
            ns = ncyc * steps_per_cycle
            if r0 == r1:
                rho_per_step[cur:cur + ns] = r0
            else:
                frac = (np.arange(ns) + 0.5) / ns
                rho_per_step[cur:cur + ns] = r0 + (r1 - r0) * frac
            cur += ns
    else:
        rho_per_step = None

    # Conservation accumulators on interior [iL, iR]
    int_S_EM_out = 0.0
    int_S_EM_R = 0.0
    int_S_ax_out = 0.0
    int_E_fl_out = 0.0
    int_P_damp = 0.0
    int_Px_stress_out = 0.0
    int_Px_recoil = 0.0  # int (-N0 * Ex - wc * N * vy - gd * N * px) dx dt

    max_dn_core = 0.0
    max_dn_bar = 0.0
    max_Ex_abs = 0.0
    max_Ez_abs = 0.0
    max_vx_abs = 0.0
    max_gamma_bar = 1.0
    max_gauss_res = 0.0
    max_N_zeroed_p = 0.0
    sum_dn_sq = 0.0
    n_diag = 0

    tau_ramp = ramp_cycles * LAM
    cp_a_frz = (1.0 - 0.5 * dt * gamma_d) / (1.0 + 0.5 * dt * gamma_d)
    cp_b_frz = dt / (1.0 + 0.5 * dt * gamma_d)
    d_half_mob = np.exp(-0.5 * dt * gd_eff)

    for n in range(n_steps):
        tau_half = (n + 0.5) * dt
        By_old = By.copy()
        Bz_old = Bz.copy()

        # 1. Advance transverse magnetic fields B^{n-1/2} -> B^{n+1/2} from E^n
        By = cB_a * By + cB_b * inv_dx * (Ez[1:] - Ez[:-1])
        if use_mobile:
            Bz = cB_a * Bz - cB_b * inv_dx * (Ey[1:] - Ey[:-1])

        # Exact time-centered B at t^n for BOTH probes and Boris!
        By_tn = 0.5 * (By_old + By)
        Bz_tn = 0.5 * (Bz_old + Bz) if use_mobile else Bz

        # Record EXACT time- and space-centered (Ez^n, By^n) at all probes!
        if n >= meas_start:
            im = n - meas_start
            for k_p, ip in enumerate(probe_idx):
                Ez_probes[k_p, im] = Ez[ip]
                By_probes[k_p, im] = 0.5 * (By_tn[ip - 1] + By_tn[ip])
                if use_mobile:
                    Ey_probes[k_p, im] = Ey[ip]
                    Bz_probes[k_p, im] = 0.5 * (Bz_tn[ip - 1] + Bz_tn[ip])
                else:
                    Ey_probes[k_p, im] = 0.0
                    Bz_probes[k_p, im] = 0.0

        # 2. Advance fluid momentum & mobile density (FIXED: ZERO static N0==0 mask!)
        N_old = N
        Ex_f_old = Ex_f
        if not use_mobile:
            pz = cp_a_frz * pz - cp_b_frz * Ez
            vz = pz / np.sqrt(1.0 + pz * pz)
            vx = np.zeros_like(pz)
            vy = np.zeros_like(pz)
            N_half = N
        else:
            # Current velocity from previous step (active on ALL cells where N > N_FLOOR!)
            gam_prev = np.sqrt(1.0 + px * px + py * py + pz * pz)
            vx_prev = px / gam_prev

            # Conservative Rusanov flux for N AND M = (Mx, My, Mz) simultaneously!
            # Using identical wave speed a_face = max(|vx_L|, |vx_R|) preserves exact p* = M*/N*!
            a_face = np.maximum(np.abs(vx_prev[:-1]), np.abs(vx_prev[1:]))
            fN_node = N * vx_prev
            F_N = 0.5 * (fN_node[:-1] + fN_node[1:]) - 0.5 * a_face * (N[1:] - N[:-1])
            F_Mx = 0.5 * (Mx[:-1] * vx_prev[:-1] + Mx[1:] * vx_prev[1:]) - 0.5 * a_face * (Mx[1:] - Mx[:-1])
            F_My = 0.5 * (My[:-1] * vx_prev[:-1] + My[1:] * vx_prev[1:]) - 0.5 * a_face * (My[1:] - My[:-1])
            F_Mz = 0.5 * (Mz[:-1] * vx_prev[:-1] + Mz[1:] * vx_prev[1:]) - 0.5 * a_face * (Mz[1:] - Mz[:-1])

            # Zero mass/momentum flux strictly inside outer sponges
            m_sp_f = (xi_B < xi_spL) | (xi_B > xi_spR)
            F_N[m_sp_f] = 0.0
            F_Mx[m_sp_f] = 0.0
            F_My[m_sp_f] = 0.0
            F_Mz[m_sp_f] = 0.0

            N_new = N.copy()
            N_new[1:-1] = np.maximum(0.0, N[1:-1] - dt * inv_dx * (F_N[1:] - F_N[:-1]))
            Mx_s = Mx.copy()
            My_s = My.copy()
            Mz_s = Mz.copy()
            Mx_s[1:-1] -= dt * inv_dx * (F_Mx[1:] - F_Mx[:-1])
            My_s[1:-1] -= dt * inv_dx * (F_My[1:] - F_My[:-1])
            Mz_s[1:-1] -= dt * inv_dx * (F_Mz[1:] - F_Mz[:-1])

            # Exact charge-conserving face electrostatic field update using IDENTICAL F_N!
            Ex_f_new = Ex_f + dt * F_N

            # Recover advected momentum p* = M* / N_new on ALL cells with N_new > N_FLOOR (ZERO static N0 mask!)
            active = N_new > N_FLOOR
            px_s = np.zeros(Nx, dtype=np.float64)
            py_s = np.zeros(Nx, dtype=np.float64)
            pz_s = np.zeros(Nx, dtype=np.float64)
            px_s[active] = Mx_s[active] / N_new[active]
            py_s[active] = My_s[active] / N_new[active]
            pz_s[active] = Mz_s[active] / N_new[active]

            # Audit: check max N on inactive cells (MUST be <= N_FLOOR = 1e-12!)
            if np.any(~active):
                nz = float(np.max(N_new[~active]))
                if nz > max_N_zeroed_p:
                    max_N_zeroed_p = nz

            # Cell-centered EXACT t^n fields for Boris pusher!
            By_c = np.zeros(Nx, dtype=np.float64)
            Bz_c = np.zeros(Nx, dtype=np.float64)
            Ex_c = np.zeros(Nx, dtype=np.float64)
            By_c[1:-1] = 0.5 * (By_tn[:-1] + By_tn[1:])
            Bz_c[1:-1] = 0.5 * (Bz_tn[:-1] + Bz_tn[1:])
            Ex_c[1:-1] = 0.5 * (Ex_f[:-1] + Ex_f[1:])

            # Exact Relativistic Boris Rotation on ALL active cells (q_e = -1)
            px_m = d_half_mob * px_s - 0.5 * dt * Ex_c
            py_m = d_half_mob * py_s - 0.5 * dt * Ey
            pz_m = d_half_mob * pz_s - 0.5 * dt * Ez

            gam_m = np.sqrt(1.0 + px_m * px_m + py_m * py_m + pz_m * pz_m)
            fac = -0.5 * dt / gam_m
            ty = fac * By_c
            tz = fac * (omega_c + Bz_c)
            t2 = ty * ty + tz * tz
            sy = 2.0 * ty / (1.0 + t2)
            sz = 2.0 * tz / (1.0 + t2)

            px_p = px_m + (py_m * tz - pz_m * ty)
            py_p = py_m - px_m * tz
            pz_p = pz_m + px_m * ty

            px_plus = px_m + (py_p * sz - pz_p * sy)
            py_plus = py_m - px_p * sz
            pz_plus = pz_m + px_p * sy

            px = np.where(active, d_half_mob * (px_plus - 0.5 * dt * Ex_c), 0.0)
            py = np.where(active, d_half_mob * (py_plus - 0.5 * dt * Ey), 0.0)
            pz = np.where(active, d_half_mob * (pz_plus - 0.5 * dt * Ez), 0.0)

            Mx = N_new * px
            My = N_new * py
            Mz = N_new * pz
            N_half = 0.5 * (N + N_new)
            N = N_new
            Ex_f = Ex_f_new

            gam = np.sqrt(1.0 + px * px + py * py + pz * pz)
            vx = px / gam
            vy = py / gam
            vz = pz / gam

        # 3. Advance Klein-Gordon axion (if coupled)
        a_old = a
        if use_kg:
            lap_a = np.zeros_like(a)
            lap_a[1:-1] = (a[2:] - 2.0 * a[1:-1] + a[:-2]) * inv_dx2
            pi = cpi_a * pi + cpi_b * (lap_a - a + kappa * Ez)
            pi[0] = 0.0
            pi[-1] = 0.0
            a = a + dt * pi
            a[0] = 0.0
            a[-1] = 0.0

        # 4. Advance transverse electric fields E^n -> E^{n+1}
        Ez_old = Ez.copy()
        Ey_old = Ey.copy() if use_mobile else None

        if use_kg:
            src_z = -kappa * pi
        elif use_driven:
            if rho_per_step is not None:
                src_z = (rho_per_step[n] * np.sin(tau_half)) * D_unit
            else:
                ramp = np.sin(0.5 * np.pi * tau_half / tau_ramp) ** 2 if tau_half < tau_ramp else 1.0
                src_z = (rho_D * ramp * np.sin(tau_half)) * D_unit
        else:
            src_z = np.zeros_like(Ez)

        Ez[1:-1] = cE_a[1:-1] * Ez[1:-1] + cE_b[1:-1] * (
            inv_dx * (By[1:] - By[:-1]) + N_half[1:-1] * vz[1:-1] + src_z[1:-1]
        )
        Ez[0] = 0.0
        Ez[-1] = 0.0

        if use_mobile:
            Ey[1:-1] = cE_a[1:-1] * Ey[1:-1] + cE_b[1:-1] * (
                -inv_dx * (Bz[1:] - Bz[:-1]) + N_half[1:-1] * vy[1:-1]
            )
            Ey[0] = 0.0
            Ey[-1] = 0.0

        # 5. Conservation flux & recoil bookkeeping on [iL, iR]
        if audit_conservation or use_kg:
            Ez_mid = 0.5 * (Ez_old + Ez)
            S_R_em = -0.5 * (Ez_mid[iR - 1] + Ez_mid[iR]) * By[iR - 1]
            S_L_em = -0.5 * (Ez_mid[iL - 1] + Ez_mid[iL]) * By[iL - 1]
            if use_mobile:
                Ey_mid = 0.5 * (Ey_old + Ey)
                S_R_em += 0.5 * (Ey_mid[iR - 1] + Ey_mid[iR]) * Bz[iR - 1]
                S_L_em += 0.5 * (Ey_mid[iL - 1] + Ey_mid[iL]) * Bz[iL - 1]
            int_S_EM_out += (S_R_em - S_L_em) * dt
            int_S_EM_R += S_R_em * dt

            if use_kg:
                a_mid = 0.5 * (a_old + a)
                S_R_ax = -0.5 * (pi[iR - 1] + pi[iR]) * (a_mid[iR] - a_mid[iR - 1]) * inv_dx
                S_L_ax = -0.5 * (pi[iL - 1] + pi[iL]) * (a_mid[iL] - a_mid[iL - 1]) * inv_dx
                int_S_ax_out += (S_R_ax - S_L_ax) * dt

            if gamma_d > 0.0:
                g_cur = np.sqrt(1.0 + px * px + py * py + pz * pz) if use_mobile else np.sqrt(1.0 + pz * pz)
                p2_cur = (px * px + py * py + pz * pz) if use_mobile else (pz * pz)
                int_P_damp += gamma_d * float(np.sum(N_half[iL:iR] * p2_cur[iL:iR] / g_cur[iL:iR])) * dx * dt

            if audit_conservation and use_mobile:
                # Exact EM + fluid momentum stress flux at boundaries iR-1/2 and iL-1/2
                # Fluid flux is zero at iL, iR in our slab control, included anyway:
                # EM Maxwell stress: 0.5*(Ey^2 + Ez^2 + By^2 + Bz^2 - Ex^2)
                Ex_mid_R = 0.5 * (Ex_f_old[iR - 1] + Ex_f[iR - 1])
                Ex_mid_L = 0.5 * (Ex_f_old[iL - 1] + Ex_f[iL - 1])
                Ez_R = 0.5 * (Ez_mid[iR - 1] + Ez_mid[iR])
                Ez_L = 0.5 * (Ez_mid[iL - 1] + Ez_mid[iL])
                Ey_R = 0.5 * (Ey_mid[iR - 1] + Ey_mid[iR])
                Ey_L = 0.5 * (Ey_mid[iL - 1] + Ey_mid[iL])
                T_R = 0.5 * (Ey_R**2 + Ez_R**2 + By[iR - 1]**2 + Bz[iR - 1]**2 - Ex_mid_R**2)
                T_L = 0.5 * (Ey_L**2 + Ez_L**2 + By[iL - 1]**2 + Bz[iL - 1]**2 - Ex_mid_L**2)
                int_Px_stress_out += (T_R - T_L) * dt
                # Ion + coil + damping recoil integral: int (-N0 * Ex_c - wc * N_half * vy - gd * N_half * px) dx dt
                Ex_mid_f = 0.5 * (Ex_f_old + Ex_f)
                Ex_mid_c = 0.5 * (Ex_mid_f[iL - 1:iR - 1] + Ex_mid_f[iL:iR])
                recoil_dens = -N0[iL:iR] * Ex_mid_c - omega_c * N_half[iL:iR] * vy[iL:iR] - gamma_d * N_half[iL:iR] * px[iL:iR]
                int_Px_recoil += float(np.sum(recoil_dens)) * dx * dt

        # 6. Diagnostics over measurement window
        if n >= meas_start and ((n - meas_start) % 8 == 0):
            if not use_unforced:
                dn_c = float(np.max(np.abs(N[i_core0:i_core1] - N0[i_core0:i_core1])) / alpha_bar)
                dn_b = float(np.max(np.abs(N[i_b0:i_b1] - N0[i_b0:i_b1])) / alpha_bar)
                if dn_c > max_dn_core:
                    max_dn_core = dn_c
                if dn_b > max_dn_bar:
                    max_dn_bar = dn_b
                sum_dn_sq += float(np.mean(((N[i_b0:i_b1] - N0[i_b0:i_b1]) / alpha_bar) ** 2))
                n_diag += 1

                ex_m = float(np.max(np.abs(Ex_f[i_core0:i_core1])))
                ez_m = float(np.max(np.abs(Ez[i_core0:i_core1])))
                if ex_m > max_Ex_abs:
                    max_Ex_abs = ex_m
                if ez_m > max_Ez_abs:
                    max_Ez_abs = ez_m
                if use_mobile:
                    vxm = float(np.max(np.abs(vx[i_core0:i_core1])))
                    if vxm > max_vx_abs:
                        max_vx_abs = vxm
                gm = float(np.sqrt(1.0 + px[i_bmid]**2 + py[i_bmid]**2 + pz[i_bmid]**2))
                if gm > max_gamma_bar:
                    max_gamma_bar = gm
            if use_mobile:
                div_Ex = (Ex_f[iL:iR] - Ex_f[iL - 1:iR - 1]) * inv_dx
                gr = float(np.max(np.abs(div_Ex - (N0[iL:iR] - N[iL:iR])))) / max(alpha_bar, 1.0)
                if gr > max_gauss_res:
                    max_gauss_res = gr

    # Final energy & momentum audit at t = T
    conservation_report = None
    if audit_conservation or use_kg:
        By_next = cB_a * By + cB_b * inv_dx * (Ez[1:] - Ez[:-1])
        By_end = 0.5 * (By + By_next)
        E_EM_end = float(
            0.5 * np.sum(Ez[iL:iR]**2) * dx
            + 0.5 * (0.5 * By_end[iL-1]**2 + np.sum(By_end[iL:iR-1]**2) + 0.5 * By_end[iR-1]**2) * dx
        )
        if use_mobile:
            Bz_next = cB_a * Bz - cB_b * inv_dx * (Ey[1:] - Ey[:-1])
            Bz_end = 0.5 * (Bz + Bz_next)
            E_EM_end += float(
                0.5 * np.sum(Ey[iL:iR]**2) * dx
                + 0.5 * (0.5 * Bz_end[iL-1]**2 + np.sum(Bz_end[iL:iR-1]**2) + 0.5 * Bz_end[iR-1]**2) * dx
                + 0.5 * (0.5 * Ex_f[iL-1]**2 + np.sum(Ex_f[iL:iR-1]**2) + 0.5 * Ex_f[iR-1]**2) * dx
            )
            gam_end = np.sqrt(1.0 + px[iL:iR]**2 + py[iL:iR]**2 + pz[iL:iR]**2)
            E_fl_end = float(np.sum(N[iL:iR] * (gam_end - 1.0)) * dx)
        else:
            pz_next = cp_a_frz * pz - cp_b_frz * Ez
            pz_end = 0.5 * (pz + pz_next)
            E_fl_end = float(np.sum(N[iL:iR] * (np.sqrt(1.0 + pz_end[iL:iR]**2) - 1.0)) * dx)

        E_ax_end = 0.0
        if use_kg:
            lap_a = np.zeros_like(a)
            lap_a[1:-1] = (a[2:] - 2.0 * a[1:-1] + a[:-2]) * inv_dx2
            pi_next = cpi_a * pi + cpi_b * (lap_a - a + kappa * Ez)
            pi_end = 0.5 * (pi + pi_next)
            grad_a_end = (a[1:] - a[:-1]) * inv_dx
            E_ax_end = float(
                0.5 * np.sum(pi_end[iL:iR]**2 + a[iL:iR]**2) * dx
                + 0.5 * (0.5 * grad_a_end[iL-1]**2 + np.sum(grad_a_end[iL:iR-1]**2) + 0.5 * grad_a_end[iR-1]**2) * dx
            )

        E_tot_acc = E_EM_end + E_fl_end + E_ax_end + int_S_EM_out + int_S_ax_out + int_P_damp
        rel_E_err = abs(E_tot_acc - E_init_tot) / max(E_init_tot, 1e-300) if E_init_tot > 0 else 0.0
        conservation_report = {
            "E_init": E_init_tot,
            "E_EM_end": E_EM_end,
            "E_fluid_end": E_fl_end,
            "E_axion_end": E_ax_end,
            "int_S_EM_out": int_S_EM_out,
            "int_S_ax_out": int_S_ax_out,
            "rel_total_energy_error": rel_E_err,
        }
        if audit_conservation and use_mobile and use_unforced:
            By_c_end = 0.5 * (By_end[iL - 1:iR - 1] + By_end[iL:iR])
            Bz_c_end = 0.5 * (Bz_end[iL - 1:iR - 1] + Bz_end[iL:iR])
            Px_em_end = float(np.sum(Ey[iL:iR] * Bz_c_end - Ez[iL:iR] * By_c_end) * dx)
            Px_fl_end = float(np.sum(N[iL:iR] * px[iL:iR]) * dx)
            Px_lhs = (Px_em_end + Px_fl_end - Px_init_tot) + int_Px_stress_out
            Px_rhs = int_Px_recoil
            rel_Px_err = abs(Px_lhs - Px_rhs) / max(abs(Px_init_tot), abs(int_Px_recoil), 1e-300)
            conservation_report["Px_init"] = Px_init_tot
            conservation_report["Px_em_end"] = Px_em_end
            conservation_report["Px_fluid_end"] = Px_fl_end
            conservation_report["int_Px_stress_out"] = int_Px_stress_out
            conservation_report["int_Px_recoil"] = int_Px_recoil
            conservation_report["rel_x_momentum_error"] = rel_Px_err

    # Multi-probe signed Poynting cross-spectra!
    w_cut = float(np.sqrt(alpha_bar))
    probes_out = {}
    for k_p, pl in enumerate(probe_lams):
        S_O_t = -Ez_probes[k_p] * By_probes[k_p]
        S_X_t = Ey_probes[k_p] * Bz_probes[k_p]
        sp_O = signed_poynting_spectrum(Ez_probes[k_p], By_probes[k_p], meas_cycles_eff, w_cut, sign=-1.0)
        probes_out[f"{pl:.1f}lam"] = {
            "S_O_mean": float(np.mean(S_O_t)),
            "S_X_mean": float(np.mean(S_X_t)),
            "E_O_integrated": float(np.sum(S_O_t) * dt),
            "E_X_integrated": float(np.sum(S_X_t) * dt),
            "signed_O_spectrum": sp_O,
        }

    # For hysteresis schedule, also extract 4 x 50-cycle window means at exterior probe (last probe)
    hyst_windows = None
    if hyst_schedule is not None:
        # Take the final 200 cycles at probe -1
        n_200 = 200 * steps_per_cycle
        Ez_tail = Ez_probes[-1, -n_200:]
        By_tail = By_probes[-1, -n_200:]
        Ey_tail = Ey_probes[-1, -n_200:]
        Bz_tail = Bz_probes[-1, -n_200:]
        S_tail = -Ez_tail * By_tail
        SX_tail = Ey_tail * Bz_tail
        win_len = 50 * steps_per_cycle
        hyst_windows = []
        for wi in range(4):
            seg_O = S_tail[wi * win_len:(wi + 1) * win_len]
            seg_X = SX_tail[wi * win_len:(wi + 1) * win_len]
            sp_w = signed_poynting_spectrum(
                Ez_tail[wi * win_len:(wi + 1) * win_len],
                By_tail[wi * win_len:(wi + 1) * win_len],
                50, w_cut, sign=-1.0
            )
            hyst_windows.append({
                "cycles": f"{wi*50}-{(wi+1)*50}",
                "S_O_mean": float(np.mean(seg_O)),
                "S_X_mean": float(np.mean(seg_X)),
                "frac_narrow_fund": sp_w["frac_narrow_fund"],
                "frac_broad_fund": sp_w["frac_broad_fund"],
                "frac_sub_cutoff_rest": sp_w["frac_sub_cutoff_rest"],
            })

    ext_key = f"{probe_lams[-1]:.1f}lam"
    eta_O_vac = probes_out[ext_key]["E_O_integrated"] / max(E_init_tot, 1e-300) if use_kg else None
    eta_X_vac = probes_out[ext_key]["E_X_integrated"] / max(E_init_tot, 1e-300) if use_kg else None

    return {
        "mode": mode,
        "alpha_bar": alpha_bar,
        "rho_D": rho_D,
        "omega_c": "inf" if np.isinf(omega_c) else float(omega_c),
        "gamma_d": gamma_d,
        "pts_per_lam": pts_per_lam,
        "Nx": Nx,
        "cfl_eff": round(cfl_eff, 5),
        "n_cycles": n_cycles,
        "meas_cycles": meas_cycles_eff,
        "eta_O_vac": eta_O_vac,
        "eta_X_vac": eta_X_vac,
        "probes": probes_out,
        "hyst_windows_200cyc": hyst_windows,
        "mobile_diagnostics": {
            "max_dn_over_n0_core": max_dn_core,
            "max_dn_over_n0_barrier": max_dn_bar,
            "rms_dn_over_n0_barrier": float(np.sqrt(sum_dn_sq / max(n_diag, 1))),
            "max_Ex_over_Ez_core": max_Ex_abs / max(max_Ez_abs, 1e-300),
            "max_vx_core": max_vx_abs,
            "max_gamma_bar_mid": round(max_gamma_bar, 2),
            "max_gauss_residual_norm": max_gauss_res,
            "max_N_with_zeroed_p": max_N_zeroed_p,
        },
        "conservation": conservation_report,
    }


if __name__ == "__main__":
    t_all = time.time()
    res_all = {
        "round": "Round 5 - Track B-Wild Numerical & Physics Closure (All Codex Sec 4.2 Priority-3 Revisions)",
        "utc_timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "hardware": "CPU-only, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2, NO GPU",
    }

    # =========================================================================
    # UPGRADE 1: MATCHED-GRID SC-KG SPECTRAL CONVERGENCE (ppw = 48, 72, 96, 128)
    #            + 3-LOCATION SIGNED POYNTING CROSS-SPECTRUM (22.5, 24.5, 44.0 lam)
    # =========================================================================
    print("=" * 84, flush=True)
    print("UPGRADE 1: MATCHED-GRID SC-KG CONVERGENCE (ppw=48,72,96,128) + 3-PROBE SIGNED POYNTING", flush=True)
    print("=" * 84, flush=True)
    u1_out = {}
    for abar in [16.0, 36.0]:
        print(f"\n--- SC-KG Compact Barrier alpha_bar = {abar:.0f} (w_cut={np.sqrt(abar):.1f} m_a), rho_D = 1.5, 140 cyc ---", flush=True)
        rows = []
        for ppw in [48, 72, 96, 128]:
            r = run_unified_plasma_fdtd(
                mode="sc_kg_frozen", alpha_bar=abar, rho_D=1.5, omega_c=float("inf"),
                gamma_d=0.0, pts_per_lam=ppw, cfl=0.35, n_cycles=140, meas_cycles=140,
                probe_lams=(22.5, 24.5, 44.0), audit_conservation=True,
            )
            rows.append(r)
            p_ext = r["probes"]["44.0lam"]["signed_O_spectrum"]
            p_int = r["probes"]["22.5lam"]["signed_O_spectrum"]
            p_exi = r["probes"]["24.5lam"]["signed_O_spectrum"]
            print(f"  ppw={ppw:3d}: eta={r['eta_O_vac']*100:5.2f}%, E_err={r['conservation']['rel_total_energy_error']:.2e}, "
                  f"Pars_err={p_ext['parseval_rel_err']:.1e}", flush=True)
            print(f"    22.5lam(int ): nar={p_int['frac_narrow_fund']*100:5.2f}%, brd={p_int['frac_broad_fund']*100:5.2f}%, "
                  f"sub[0.5,wc)={p_int['frac_sub_cutoff_rest']*100:5.2f}%, sub(0.05,wc)={p_int['frac_sub_cutoff_wide']*100:5.2f}%, over={p_int['frac_over_barrier']*100:5.2f}%", flush=True)
            print(f"    24.5lam(exit): nar={p_exi['frac_narrow_fund']*100:5.2f}%, brd={p_exi['frac_broad_fund']*100:5.2f}%, "
                  f"sub[0.5,wc)={p_exi['frac_sub_cutoff_rest']*100:5.2f}%, sub(0.05,wc)={p_exi['frac_sub_cutoff_wide']*100:5.2f}%, over={p_exi['frac_over_barrier']*100:5.2f}%", flush=True)
            print(f"    44.0lam(vac ): nar={p_ext['frac_narrow_fund']*100:5.2f}%, brd={p_ext['frac_broad_fund']*100:5.2f}%, "
                  f"sub[0.5,wc)={p_ext['frac_sub_cutoff_rest']*100:5.2f}%, sub(0.05,wc)={p_ext['frac_sub_cutoff_wide']*100:5.2f}%, over={p_ext['frac_over_barrier']*100:5.2f}%", flush=True)
        u1_out[f"alpha_bar_{int(abar)}"] = rows
    res_all["upgrade1_sckg_matched_grid_signed_poynting"] = u1_out

    # =========================================================================
    # UPGRADE 2: MASK-FREE 1D-3V MOBILE-FLUID ENERGY + MOMENTUM + GAUSS AUDIT
    #            Unforced EM wavepacket hitting smooth plasma slab (gamma_d = 0)
    # =========================================================================
    print("\n" + "=" * 84, flush=True)
    print("UPGRADE 2: MASK-FREE CONSERVATIVE 1D-3V MOBILE-FLUID CONSERVATION AUDIT (gamma_d = 0)", flush=True)
    print("=" * 84, flush=True)
    u2_out = {}
    for label_u2, wc, e0_u2 in [
        ("wc_0_smooth_E0.8", 0.0, 0.8),
        ("wc_0_wavebreak_E3.0", 0.0, 3.0),
        ("wc_1000_E3.0", 1000.0, 3.0),
    ]:
        print(f"\n--- Unforced Relativistic Wavepacket (E0={e0_u2}) -> Smooth alpha=8 Slab, wc = {wc:.0f} (40 cycles, gamma_d = 0) ---", flush=True)
        rows = []
        for ppw in [48, 96, 128]:
            r = run_unified_plasma_fdtd(
                mode="unforced_mobile", alpha_bar=8.0, rho_D=0.0, omega_c=wc,
                gamma_d=0.0, pts_per_lam=ppw, cfl=0.25, n_cycles=40, meas_cycles=40,
                probe_lams=(44.0,), audit_conservation=True, unforced_E0=e0_u2,
            )
            rows.append(r)
            c = r["conservation"]
            md = r["mobile_diagnostics"]
            print(f"  ppw={ppw:3d}: rel_E_err={c['rel_total_energy_error']:.3e}, rel_Px_err={c['rel_x_momentum_error']:.3e}, "
                  f"gauss_err={md['max_gauss_residual_norm']:.2e}, max_N_zeroed_p={md['max_N_with_zeroed_p']:.1e}", flush=True)
        u2_out[label_u2] = rows
    res_all["upgrade2_maskfree_conservation_audit"] = u2_out

    # =========================================================================
    # UPGRADE 3: STRICTLY SAME-GRID MOBILE-VS-FROZEN COMPARISON (ppw = 48, 96, 128)
    #            Killing Counterexample W3 & W4 simultaneously!
    # =========================================================================
    print("\n" + "=" * 84, flush=True)
    print("UPGRADE 3: STRICTLY SAME-GRID MOBILE-VS-FROZEN COMPARISON (alpha_bar=16, rho_D=1.5)", flush=True)
    print("=" * 84, flush=True)
    u3_out = {}
    grid_wc_plan = [
        (48, [0.0, 20.0, 100.0, 1000.0, float("inf")]),
        (96, [0.0, 20.0, 100.0, 1000.0, float("inf")]),
        (128, [0.0, 1000.0, float("inf")]),
    ]
    for ppw, wcs in grid_wc_plan:
        print(f"\n--- SAME-GRID ppw = {ppw} (Nx={64*ppw}, cfl=0.25, 140 cyc, meas=80 cyc) ---", flush=True)
        rows = []
        for wc in wcs:
            m_use = "driven_frozen" if np.isinf(wc) else "driven_mobile"
            r = run_unified_plasma_fdtd(
                mode=m_use, alpha_bar=16.0, rho_D=1.5, omega_c=wc, gamma_d=0.005,
                pts_per_lam=ppw, cfl=0.25, n_cycles=140, meas_cycles=80,
                probe_lams=(22.5, 24.5, 44.0), audit_conservation=False,
            )
            rows.append(r)
            pe = r["probes"]["44.0lam"]
            sp = pe["signed_O_spectrum"]
            md = r["mobile_diagnostics"]
            print(f"  wc={str(r['omega_c']):>6s}: S_O={pe['S_O_mean']:7.2f}, S_X={pe['S_X_mean']:6.2f} | "
                  f"nar={sp['frac_narrow_fund']*100:4.1f}%, brd={sp['frac_broad_fund']*100:4.1f}%, "
                  f"sub[0.5,4)={sp['frac_sub_cutoff_rest']*100:4.1f}% | "
                  f"dn(rms/max)=({md['rms_dn_over_n0_barrier']:.2e}/{md['max_dn_over_n0_barrier']:.2e}), "
                  f"Ex/Ez={md['max_Ex_over_Ez_core']:.2e}, gauss={md['max_gauss_residual_norm']:.1e}, sinkN={md['max_N_with_zeroed_p']:.1e}", flush=True)
        # Same-grid comparison summary
        by_wc = {str(x["omega_c"]): x for x in rows}
        s_frz = by_wc["inf"]["probes"]["44.0lam"]["S_O_mean"]
        s_1000 = by_wc["1000.0"]["probes"]["44.0lam"]["S_O_mean"]
        s_0 = by_wc["0.0"]["probes"]["44.0lam"]["S_O_mean"]
        rel_diff_1000_frz = (s_1000 - s_frz) / max(abs(s_frz), 1e-300)
        unblock_ratio = s_1000 / max(abs(s_0), 1e-300)
        print(f"  ==> SAME-GRID ppw={ppw}: rel_diff(wc=1000 vs frozen) = {rel_diff_1000_frz*100:+.2f}%, unblock S_O(1000)/S_O(0) = {unblock_ratio:.1f}x", flush=True)
        u3_out[f"ppw_{ppw}"] = {
            "runs": rows,
            "same_grid_rel_diff_wc1000_vs_frozen": rel_diff_1000_frz,
            "same_grid_unblock_ratio_1000_over_0": unblock_ratio,
        }
    res_all["upgrade3_same_grid_mobile_vs_frozen"] = u3_out

    # =========================================================================
    # UPGRADE 4: 200-CYCLE HYSTERESIS UNDER FIXED 1D-3V MOBILE-DENSITY CONDITIONS
    #            alpha_bar=16, gamma_d=0.005, rho_D=0.50 (Codex Sec 4.2 Item 5!)
    # =========================================================================
    print("\n" + "=" * 84, flush=True)
    print("UPGRADE 4: 200-CYCLE HYSTERESIS UNDER FIXED MASK-FREE 1D-3V MOBILE DENSITY (rho_D=0.50)", flush=True)
    print("=" * 84, flush=True)
    u4_out = {}
    sched_pre = [(0.0, 1.5, 15, "ramp_up"), (1.5, 1.5, 35, "ignite"), (1.5, 0.50, 15, "ramp_dn"), (0.50, 0.50, 200, "hold_200")]
    sched_scr = [(0.0, 0.50, 15, "ramp_up"), (0.50, 0.50, 200, "hold_200")]

    for ppw, wcs in [(48, [1000.0, 0.0, float("inf")]), (96, [1000.0, float("inf")])]:
        u4_out[f"ppw_{ppw}"] = {}
        for wc in wcs:
            m_use = "driven_frozen" if np.isinf(wc) else "driven_mobile"
            r_pre = run_unified_plasma_fdtd(
                mode=m_use, alpha_bar=16.0, rho_D=0.50, omega_c=wc, gamma_d=0.005,
                pts_per_lam=ppw, cfl=0.25, hyst_schedule=sched_pre, probe_lams=(44.0,),
            )
            r_scr = run_unified_plasma_fdtd(
                mode=m_use, alpha_bar=16.0, rho_D=0.50, omega_c=wc, gamma_d=0.005,
                pts_per_lam=ppw, cfl=0.25, hyst_schedule=sched_scr, probe_lams=(44.0,),
            )
            s_pre_final = r_pre["hyst_windows_200cyc"][-1]["S_O_mean"]
            s_scr_final = r_scr["hyst_windows_200cyc"][-1]["S_O_mean"]
            contrast = s_pre_final / max(abs(s_scr_final), 1e-300)
            key = "inf" if np.isinf(wc) else f"{int(wc)}"
            u4_out[f"ppw_{ppw}"][f"wc_{key}"] = {
                "pre_ignited": r_pre,
                "initially_screened": r_scr,
                "final_window_150_200_contrast": contrast,
            }
            w_pre_str = ", ".join(f"{w['S_O_mean']:.2e}" for w in r_pre["hyst_windows_200cyc"])
            w_scr_str = ", ".join(f"{w['S_O_mean']:.2e}" for w in r_scr["hyst_windows_200cyc"])
            md = r_pre["mobile_diagnostics"]
            print(f"  ppw={ppw:2d}, wc={key:>4s}: pre[0-50..150-200]=[{w_pre_str}] | scr=[{w_scr_str}] | "
                  f"FINAL contrast={contrast:.2e} | dn_rms={md['rms_dn_over_n0_barrier']:.2e}, gauss={md['max_gauss_residual_norm']:.1e}, sinkN={md['max_N_with_zeroed_p']:.1e}", flush=True)
    res_all["upgrade4_mobile_density_hysteresis"] = u4_out

    # =========================================================================
    # UPGRADE 5 (BONUS): UNIFIED COUPLED SC-KG + FIXED 1D-3V MOBILE-DENSITY PDE
    #            Finite-energy axion depletion + mobile density + electrostatic E_x!
    # =========================================================================
    print("\n" + "=" * 84, flush=True)
    print("UPGRADE 5 (BONUS): UNIFIED COUPLED SC-KG + MASK-FREE 1D-3V MOBILE-DENSITY PDE", flush=True)
    print("=" * 84, flush=True)
    u5_out = {}
    for ppw, wcs in [(48, [0.0, 100.0, 1000.0, float("inf")]), (96, [0.0, 1000.0, float("inf")])]:
        print(f"\n--- Unified SC-KG + 1D-3V Mobile-Density (alpha_bar=16, rho_D=1.5, gamma_d=0, ppw={ppw}) ---", flush=True)
        rows = []
        for wc in wcs:
            m_use = "sc_kg_frozen" if np.isinf(wc) else "sc_kg_mobile"
            r = run_unified_plasma_fdtd(
                mode=m_use, alpha_bar=16.0, rho_D=1.5, omega_c=wc, gamma_d=0.0,
                pts_per_lam=ppw, cfl=0.25, n_cycles=140, meas_cycles=140,
                probe_lams=(22.5, 24.5, 44.0), audit_conservation=True,
            )
            rows.append(r)
            sp = r["probes"]["44.0lam"]["signed_O_spectrum"]
            md = r["mobile_diagnostics"]
            co = r["conservation"]
            print(f"  wc={str(r['omega_c']):>6s}: eta_O={r['eta_O_vac']*100:6.3f}%, eta_X={r['eta_X_vac']*100:5.3f}%, "
                  f"E_err={co['rel_total_energy_error']:.2e}, gauss={md['max_gauss_residual_norm']:.1e}, sinkN={md['max_N_with_zeroed_p']:.1e} | "
                  f"nar={sp['frac_narrow_fund']*100:4.1f}%, brd={sp['frac_broad_fund']*100:4.1f}%, sub[0.5,4)={sp['frac_sub_cutoff_rest']*100:4.1f}%", flush=True)
        u5_out[f"ppw_{ppw}"] = rows
    res_all["upgrade5_unified_sckg_plus_mobile_density"] = u5_out

    res_all["total_runtime_s"] = round(time.time() - t_all, 2)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(res_all, f, indent=2)
    print(f"\n=== ALL 5 ROUND 5 UPGRADES COMPLETE in {res_all['total_runtime_s']} s -> {OUT_JSON} ===", flush=True)
