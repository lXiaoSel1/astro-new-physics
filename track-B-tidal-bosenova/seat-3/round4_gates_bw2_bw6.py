import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import json
import time
import numpy as np

OUT_JSON = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-3\round4_gates_bw2_bw6.json"
LAM = 2.0 * np.pi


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


def barrier_spectrum(E_hist, meas_cycles, omega_cut):
    n = len(E_hist)
    spec = 0.5 * (np.abs(np.fft.rfft(E_hist)) * (2.0 / n)) ** 2
    freqs = np.arange(len(spec), dtype=np.float64) / float(meas_cycles)
    P_tot = float(np.sum(spec[1:])) + 1e-300
    m_sf = (freqs >= 0.5) & (freqs <= 1.5)
    m_sub_mid = (freqs > 1.5) & (freqs < omega_cut)
    m_sub_all = (freqs > 0.05) & (freqs < omega_cut)
    m_over = freqs >= omega_cut
    return {
        "P_tot_fft": P_tot,
        "S_sub_fund": float(np.sum(spec[m_sf])),
        "S_sub_cutoff": float(np.sum(spec[m_sub_all])),
        "S_over_barrier": float(np.sum(spec[m_over])),
        "frac_sub_fund": float(np.sum(spec[m_sf]) / P_tot),
        "frac_sub_mid": float(np.sum(spec[m_sub_mid]) / P_tot),
        "frac_sub_cutoff": float(np.sum(spec[m_sub_all]) / P_tot),
        "frac_over_barrier": float(np.sum(spec[m_over]) / P_tot),
    }


# =============================================================================
# GATE BW-G2: ADIABATIC UPWARD + DOWNWARD HYSTERESIS SWEEP (32 POINTS in [0.1, 3.0])
#   Tests whether 1D inhomogeneous PDE exhibits sharp fold-bifurcation hysteresis
#   near 4/pi = 1.2732 OR a smooth/steep sub-(4/pi) nonlinear crossover!
# =============================================================================
def run_hysteresis_sweep(
    geometry="dipole",
    alpha_val=27.0,
    gamma_d=0.01,
    pts_per_lam=32,
    cfl=0.35,
    rho_grid=None,
    ramp_cyc=10,
    settle_cyc=30,
    meas_cyc=50,
):
    L_box_lam = 64.0
    dx = LAM / pts_per_lam
    Nx = int(round(L_box_lam * pts_per_lam))
    xi = np.arange(Nx, dtype=np.float64) * dx
    xi_B = (np.arange(Nx - 1, dtype=np.float64) + 0.5) * dx
    L_box = Nx * dx

    # Build alpha(xi) and unit-rho drive profile D_unit(xi)
    if geometry == "dipole":
        # alpha_max = 27, r_res - r_in = 15 lam -> L_p = 15 / (3*(1 - 27^(-1/3))) = 7.5 lam
        L_p_lam = 15.0 / (3.0 * (1.0 - alpha_val ** (-1.0 / 3.0)))
        r_res = 3.0 * L_p_lam * LAM
        r_in = r_res * (alpha_val ** (-1.0 / 3.0))
        xi_in = 11.0 * LAM
        r = np.maximum(r_in + (xi - xi_in), r_in)
        a_raw = (r_res / r) ** 3
        t0, t1 = 40.0 * LAM, 47.0 * LAM
        wr = np.ones_like(xi)
        m = (xi > t0) & (xi < t1)
        wr[m] = 0.5 * (1.0 + np.cos(np.pi * (xi[m] - t0) / (t1 - t0)))
        wr[xi >= t1] = 0.0
        l0, l1 = 8.0 * LAM, 11.0 * LAM
        wl = np.ones_like(xi)
        ml = (xi > l0) & (xi < l1)
        wl[ml] = 0.5 * (1.0 - np.cos(np.pi * (xi[ml] - l0) / (l1 - l0)))
        wl[xi <= l0] = 0.0
        alpha = a_raw * wr
        D_unit = a_raw * wl * wr
        xi_probe = 52.0 * LAM
        omega_cut = None
        S_wkb0_unit = 0.5 * np.pi * (L_p_lam * LAM)
        i_mon_0 = int(np.argmin(np.abs(xi - xi_in)))
        i_mon_1 = int(np.argmin(np.abs(xi - 26.0 * LAM)))
    elif geometry == "barrier":
        # Compact-support overdense barrier alpha_bar = 16, strict zero source in [20, 25 lam]!
        w_bar = np.ones_like(xi)
        t0, t1 = 25.0 * LAM, 29.0 * LAM
        m = (xi > t0) & (xi < t1)
        w_bar[m] = 0.5 * (1.0 + np.cos(np.pi * (xi[m] - t0) / (t1 - t0)))
        w_bar[xi >= t1] = 0.0
        alpha = alpha_val * w_bar
        D_unit = alpha_val * c2_bump(xi, 12.0 * LAM, 20.0 * LAM, 2.0 * LAM)
        xi_probe = 44.0 * LAM
        omega_cut = float(np.sqrt(alpha_val))
        S_wkb0_unit = None
        i_mon_0 = int(np.argmin(np.abs(xi - 20.5 * LAM)))
        i_mon_1 = int(np.argmin(np.abs(xi - 24.5 * LAM)))
        assert float(np.max(np.abs(D_unit[i_mon_0:i_mon_1 + 1]))) == 0.0
    else:
        raise ValueError(geometry)

    dt_raw = cfl * dx
    steps_per_cycle = max(16, int(np.ceil(LAM / dt_raw)))
    dt = LAM / steps_per_cycle
    dt_max = 2.0 / np.sqrt(4.0 / (dx * dx) + float(np.max(alpha)))
    if dt >= 0.85 * dt_max:
        steps_per_cycle = int(np.ceil(LAM / (0.75 * dt_max)))
        dt = LAM / steps_per_cycle
    inv_dx = 1.0 / dx

    # Matched cubic absorbing sponges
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
    cp_a = (1.0 - 0.5 * dt * gamma_d) / (1.0 + 0.5 * dt * gamma_d)
    cp_b = dt / (1.0 + 0.5 * dt * gamma_d)

    i_probe = int(np.argmin(np.abs(xi - xi_probe)))
    i_bmid = (i_mon_0 + i_mon_1) // 2

    E = np.zeros(Nx, dtype=np.float64)
    B = np.zeros(Nx - 1, dtype=np.float64)
    p = np.zeros(Nx, dtype=np.float64)
    step_global = 0

    def advance_segment(rho_start, rho_end, n_cyc, record=False):
        nonlocal E, B, p, step_global
        n_st = n_cyc * steps_per_cycle
        E_h = np.empty(n_st, dtype=np.float64) if record else None
        S_h = np.empty(n_st, dtype=np.float64) if record else None
        g_mid_max = 1.0
        p_core_max = 0.0
        for s in range(n_st):
            frac = (s + 0.5) / n_st
            rho_t = rho_start + (rho_end - rho_start) * frac
            tau_half = (step_global + 0.5) * dt
            B = cB_a * B + cB_b * inv_dx * (E[1:] - E[:-1])
            p = cp_a * p - cp_b * E
            Jz = alpha * (p / np.sqrt(1.0 + p * p))
            E[1:-1] = cE_a[1:-1] * E[1:-1] + cE_b[1:-1] * (
                inv_dx * (B[1:] - B[:-1]) + Jz[1:-1] + (rho_t * np.sin(tau_half)) * D_unit[1:-1]
            )
            E[0] = 0.0
            E[-1] = 0.0
            step_global += 1
            if record:
                E_p = E[i_probe]
                B_p = 0.5 * (B[i_probe - 1] + B[i_probe])
                E_h[s] = E_p
                S_h[s] = -E_p * B_p
                if s % 8 == 0:
                    gm = float(np.sqrt(1.0 + p[i_bmid] ** 2))
                    if gm > g_mid_max:
                        g_mid_max = gm
                    pm = float(np.max(np.abs(p[i_mon_0:i_mon_1 + 1])))
                    if pm > p_core_max:
                        p_core_max = pm
        if not record:
            return None
        S_avg = float(np.mean(S_h))
        out_pt = {
            "S_avg": S_avg,
            "gamma_mid_max": g_mid_max,
            "p_mon_max": p_core_max,
        }
        if S_wkb0_unit is not None:
            out_pt["E_NL_vs_WKB0"] = S_avg / (S_wkb0_unit * (rho_end ** 2))
        if omega_cut is not None:
            bs = barrier_spectrum(E_h, n_cyc, omega_cut)
            out_pt["S_sub_fund"] = bs["S_sub_fund"]
            out_pt["frac_sub_fund"] = bs["frac_sub_fund"]
            out_pt["frac_sub_cutoff"] = bs["frac_sub_cutoff"]
            out_pt["frac_over_barrier"] = bs["frac_over_barrier"]
        return out_pt

    # Initial smooth ramp from 0 -> rho_grid[0]
    advance_segment(0.0, rho_grid[0], 20, record=False)
    advance_segment(rho_grid[0], rho_grid[0], 40, record=False)

    up_pts = []
    rho_prev = rho_grid[0]
    for idx, rho in enumerate(rho_grid):
        if idx > 0:
            advance_segment(rho_prev, rho, ramp_cyc, record=False)
            advance_segment(rho, rho, settle_cyc, record=False)
        pt = advance_segment(rho, rho, meas_cyc, record=True)
        pt["rho_D"] = float(rho)
        up_pts.append(pt)
        rho_prev = rho

    # Downward adiabatic sweep from rho_grid[-1] back to rho_grid[0]
    down_pts_rev = []
    for idx in range(len(rho_grid) - 1, -1, -1):
        rho = rho_grid[idx]
        if idx < len(rho_grid) - 1:
            advance_segment(rho_prev, rho, ramp_cyc, record=False)
            advance_segment(rho, rho, settle_cyc, record=False)
        pt = advance_segment(rho, rho, meas_cyc, record=True)
        pt["rho_D"] = float(rho)
        down_pts_rev.append(pt)
        rho_prev = rho
    down_pts = list(reversed(down_pts_rev))

    # Compute local log-slopes & upward/downward hysteresis ratio at every point
    summary_rows = []
    for i, rho in enumerate(rho_grid):
        su = up_pts[i]["S_avg"]
        sd = down_pts[i]["S_avg"]
        hyst_ratio = sd / max(su, 1e-300)
        if i > 0 and su > 1e-30 and up_pts[i - 1]["S_avg"] > 1e-30:
            dlnS_dlnR = float(np.log(su / up_pts[i - 1]["S_avg"]) / np.log(rho / rho_grid[i - 1]))
        else:
            dlnS_dlnR = 0.0
        row = {
            "rho_D": round(float(rho), 5),
            "S_up": su,
            "S_down": sd,
            "hyst_S_down_over_up": hyst_ratio,
            "dlnS_dlnRho_up": round(dlnS_dlnR, 3),
            "gamma_mid_up": round(up_pts[i]["gamma_mid_max"], 3),
            "gamma_mid_down": round(down_pts[i]["gamma_mid_max"], 3),
        }
        if "E_NL_vs_WKB0" in up_pts[i]:
            row["E_NL_up"] = round(up_pts[i]["E_NL_vs_WKB0"], 3)
            row["E_NL_down"] = round(down_pts[i]["E_NL_vs_WKB0"], 3)
        if "frac_sub_fund" in up_pts[i]:
            row["frac_sub_fund_up"] = round(up_pts[i]["frac_sub_fund"], 4)
            row["frac_sub_fund_down"] = round(down_pts[i]["frac_sub_fund"], 4)
            row["S_sub_fund_up"] = up_pts[i]["S_sub_fund"]
            row["S_sub_fund_down"] = down_pts[i]["S_sub_fund"]
        summary_rows.append(row)

    return {
        "geometry": geometry,
        "alpha_val": alpha_val,
        "gamma_d": gamma_d,
        "pts_per_lam": pts_per_lam,
        "n_rho_points": len(rho_grid),
        "rows": summary_rows,
    }


# =============================================================================
# GATE BW-G6: FULL 1D-3V MOBILE-DENSITY RELATIVISTIC MAGNETIZED COLD-FLUID
#             + LONGITUDINAL ELECTROSTATIC E_x + BOTH O-MODE & X-MODE MAXWELL!
#
# Exact continuum equations (m_a = c = 1, N = e^2 n_e / (m_e m_a^2), N_0 = alpha_0(xi)):
#   Continuity:      d_tau N + d_xi (N v_x) = 0
#   Electrostatic:   d_tau E_x = + N v_x     (preserves Gauss d_xi E_x = N_0 - N to 1e-15!)
#   O-mode Maxwell:  d_tau B_y = +d_xi E_z,   d_tau E_z = +d_xi B_y + N v_z + D(xi) sin(tau)
#   X-mode Maxwell:  d_tau B_z = -d_xi E_y,   d_tau E_y = -d_xi B_z + N v_y
#   3V Rel Fluid:    (d_tau + v_x d_xi) p_x = -E_x + v_z B_y - (wc + B_z) v_y - gamma_d p_x
#                    (d_tau + v_x d_xi) p_y = -E_y + (wc + B_z) v_x            - gamma_d p_y
#                    (d_tau + v_x d_xi) p_z = -E_z - v_x B_y                   - gamma_d p_z
#   with exact relativistic Boris rotation (unconditionally stable for wc -> infinity!)
#   and exact face-flux charge conservation (discrete Gauss residual ~ 1e-15!).
# =============================================================================
def run_mobile_density_1d3v_barrier(
    alpha_bar=16.0,
    rho_D=1.5,
    omega_c=0.0,         # np.inf => exact frozen-n_e limit!
    gamma_d=0.005,
    pts_per_lam=48,
    cfl=0.25,
    n_cycles=140,
    meas_cycles=80,
    ramp_cycles=15.0,
    include_xmode=True,
):
    L_box_lam = 64.0
    dx = LAM / pts_per_lam
    Nx = int(round(L_box_lam * pts_per_lam))
    xi = np.arange(Nx, dtype=np.float64) * dx
    xi_B = (np.arange(Nx - 1, dtype=np.float64) + 0.5) * dx
    L_box = Nx * dx

    # Exact compact-support barrier geometry identical to Round 4 Upgrade 2:
    # Overdense core+barrier [0, 25 lam], smooth exit taper [25, 29 lam], vacuum [29, 56 lam], probe at 44 lam
    # Source strictly in [12, 20 lam]; ZERO source in barrier [20, 25 lam]!
    w_bar = np.ones_like(xi)
    t0, t1 = 25.0 * LAM, 29.0 * LAM
    m = (xi > t0) & (xi < t1)
    w_bar[m] = 0.5 * (1.0 + np.cos(np.pi * (xi[m] - t0) / (t1 - t0)))
    w_bar[xi >= t1] = 0.0
    N0 = alpha_bar * w_bar
    D_prof = (rho_D * alpha_bar) * c2_bump(xi, 12.0 * LAM, 20.0 * LAM, 2.0 * LAM)

    i_b0 = int(np.argmin(np.abs(xi - 20.2 * LAM)))
    i_b1 = int(np.argmin(np.abs(xi - 24.8 * LAM)))
    i_bmid = (i_b0 + i_b1) // 2
    i_core0 = int(np.argmin(np.abs(xi - 12.0 * LAM)))
    i_core1 = int(np.argmin(np.abs(xi - 25.0 * LAM)))
    i_probe = int(np.argmin(np.abs(xi - 44.0 * LAM)))
    assert float(np.max(np.abs(D_prof[i_b0:i_b1 + 1]))) == 0.0

    dt_raw = cfl * dx
    steps_per_cycle = max(24, int(np.ceil(LAM / dt_raw)))
    dt = LAM / steps_per_cycle
    dt_max = 2.0 / np.sqrt(4.0 / (dx * dx) + alpha_bar)
    if dt >= 0.80 * dt_max:
        steps_per_cycle = int(np.ceil(LAM / (0.70 * dt_max)))
        dt = LAM / steps_per_cycle
    inv_dx = 1.0 / dx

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

    # Fields:
    # Cell-centered: Ez, Ey, N, px, py, pz
    # Face-centered (Nx-1): By, Bz, Ex_face (so (Ex[j]-Ex[j-1])/dx == N0[j] - N[j] to 1e-15!)
    Ez = np.zeros(Nx, dtype=np.float64)
    Ey = np.zeros(Nx, dtype=np.float64)
    By = np.zeros(Nx - 1, dtype=np.float64)
    Bz = np.zeros(Nx - 1, dtype=np.float64)
    Ex_f = np.zeros(Nx - 1, dtype=np.float64)

    N = N0.copy()
    px = np.zeros(Nx, dtype=np.float64)
    py = np.zeros(Nx, dtype=np.float64)
    pz = np.zeros(Nx, dtype=np.float64)

    frozen = np.isinf(omega_c)
    # Mask where plasma exists (N0 > 0) for clean momentum advection without vacuum artifacts
    has_plasma = N0 > 1e-12
    # Also gently damp transverse motion inside left sponge only
    gd_eff = gamma_d + sigma_E

    n_steps = n_cycles * steps_per_cycle
    meas_start = (n_cycles - meas_cycles) * steps_per_cycle
    n_meas = meas_cycles * steps_per_cycle
    tau_ramp = ramp_cycles * LAM

    Ez_hist = np.empty(n_meas, dtype=np.float64)
    Ey_hist = np.empty(n_meas, dtype=np.float64)
    S_O_hist = np.empty(n_meas, dtype=np.float64)
    S_X_hist = np.empty(n_meas, dtype=np.float64)

    max_dn_over_n0_core = 0.0
    max_dn_over_n0_bar = 0.0
    max_Ex_over_Ez = 0.0
    max_Ex_abs = 0.0
    max_Ez_abs = 0.0
    max_vx_abs = 0.0
    max_gamma_bar = 1.0
    max_gauss_res = 0.0
    # Time-averaged RMS diagnostics over measurement window
    sum_dn_sq = 0.0
    sum_Ex_sq = 0.0
    sum_Ez_sq = 0.0
    n_diag = 0

    for n in range(n_steps):
        tau_half = (n + 0.5) * dt
        ramp = np.sin(0.5 * np.pi * tau_half / tau_ramp) ** 2 if tau_half < tau_ramp else 1.0

        # 1. Advance transverse magnetic fields B^{n+1/2} from E^n (Yee leapfrog)
        By = cB_a * By + cB_b * inv_dx * (Ez[1:] - Ez[:-1])
        if include_xmode and not frozen:
            Bz = cB_a * Bz - cB_b * inv_dx * (Ey[1:] - Ey[:-1])

        # 2. Advance relativistic 3V electron momentum p^{n-1/2} -> p^{n+1/2}
        if frozen:
            # Exact frozen-n_e 1D limit (omega_c = infinity -> px=py=Ex=Ey=Bz=0, N=N0 identically!)
            cp_a = (1.0 - 0.5 * dt * gamma_d) / (1.0 + 0.5 * dt * gamma_d)
            cp_b = dt / (1.0 + 0.5 * dt * gamma_d)
            pz = cp_a * pz - cp_b * Ez
            vz = pz / np.sqrt(1.0 + pz * pz)
            vx = np.zeros_like(pz)
            vy = np.zeros_like(pz)
        else:
            # Interpolate face fields By, Bz, Ex_f to cell centers j = 1..Nx-2
            By_c = np.zeros(Nx, dtype=np.float64)
            Bz_c = np.zeros(Nx, dtype=np.float64)
            Ex_c = np.zeros(Nx, dtype=np.float64)
            By_c[1:-1] = 0.5 * (By[:-1] + By[1:])
            Bz_c[1:-1] = 0.5 * (Bz[:-1] + Bz[1:])
            Ex_c[1:-1] = 0.5 * (Ex_f[:-1] + Ex_f[1:])

            # First: upwind advection step p* = p - dt * v_x * d_xi p (operator split, first-order upwind stable!)
            gam_old = np.sqrt(1.0 + px * px + py * py + pz * pz)
            vx_old = px / gam_old
            # Upwind derivative at interior nodes j = 1..Nx-2
            vp = np.maximum(vx_old[1:-1], 0.0)
            vm = np.minimum(vx_old[1:-1], 0.0)
            px_adv = px.copy()
            py_adv = py.copy()
            pz_adv = pz.copy()
            px_adv[1:-1] -= dt * inv_dx * (vp * (px[1:-1] - px[:-2]) + vm * (px[2:] - px[1:-1]))
            py_adv[1:-1] -= dt * inv_dx * (vp * (py[1:-1] - py[:-2]) + vm * (py[2:] - py[1:-1]))
            pz_adv[1:-1] -= dt * inv_dx * (vp * (pz[1:-1] - pz[:-2]) + vm * (pz[2:] - pz[1:-1]))

            # Exact Relativistic Boris Pusher for q = -1: dp/dtau = -E - v x B_tot - gd * p
            # B_tot = (0, By_c, omega_c + Bz_c)
            # Half damping + half electric kick: p^- = d_half * p_adv - (dt/2) * E
            d_half = np.exp(-0.5 * dt * gd_eff)
            px_m = d_half * px_adv - 0.5 * dt * Ex_c
            py_m = d_half * py_adv - 0.5 * dt * Ey
            pz_m = d_half * pz_adv - 0.5 * dt * Ez

            gam_m = np.sqrt(1.0 + px_m * px_m + py_m * py_m + pz_m * pz_m)
            # Rotation vector t = -(dt / (2 * gam_m)) * B_tot  (minus sign because q_e = -1!)
            # Check sign: dp/dt = -v x B = +B x v => rotation around +B? Wait!
            # Let's check: dp_x/dt = -v_y B_z + v_z B_y, dp_y/dt = +v_x B_z, dp_z/dt = -v_x B_y!
            # Cross product p x t with t = (0, t_y, t_z):
            #   (p x t)_x = p_y t_z - p_z t_y
            #   (p x t)_y = -p_x t_z
            #   (p x t)_z = p_x t_y
            # To match dp/dt = (-v_y B_z + v_z B_y, +v_x B_z, -v_x B_y), we MUST set:
            #   t_y = -(dt / (2 * gam_m)) * By_c,   t_z = -(dt / (2 * gam_m)) * (omega_c + Bz_c)!!
            # VERIFY:
            #   (p x t)_x = -(dt/2g) (p_y (wc+Bz) - p_z By) = (dt/2) (-v_y (wc+Bz) + v_z By)  EXACT!
            #   (p x t)_y = +(dt/2g) p_x (wc+Bz)            = (dt/2) (+v_x (wc+Bz))           EXACT!
            #   (p x t)_z = -(dt/2g) p_x By                 = (dt/2) (-v_x By)                EXACT!
            fac = -0.5 * dt / gam_m
            ty = fac * By_c
            tz = fac * (omega_c + Bz_c)
            t2 = ty * ty + tz * tz
            sy = 2.0 * ty / (1.0 + t2)
            sz = 2.0 * tz / (1.0 + t2)

            # p' = p^- + p^- x t
            px_p = px_m + (py_m * tz - pz_m * ty)
            py_p = py_m + (-px_m * tz)
            pz_p = pz_m + (px_m * ty)

            # p^+ = p^- + p' x s
            px_plus = px_m + (py_p * sz - pz_p * sy)
            py_plus = py_m + (-px_p * sz)
            pz_plus = pz_m + (px_p * sy)

            # Second half electric kick + half damping
            px = d_half * (px_plus - 0.5 * dt * Ex_c)
            py = d_half * (py_plus - 0.5 * dt * Ey)
            pz = d_half * (pz_plus - 0.5 * dt * Ez)

            # Zero momentum strictly where no plasma exists (vacuum)
            px[~has_plasma] = 0.0
            py[~has_plasma] = 0.0
            pz[~has_plasma] = 0.0

            gam = np.sqrt(1.0 + px * px + py * py + pz * pz)
            vx = px / gam
            vy = py / gam
            vz = pz / gam

            # 3. Exact Charge-Conserving Continuity + Longitudinal Ampere Update on Faces!
            # Rusanov (local Lax-Friedrichs) numerical flux F_{j+1/2} = (N v_x)_{j+1/2}
            # Strictly positivity-preserving (N >= 0) AND guarantees discrete Gauss d_xi Ex = N0 - N to 1e-15!
            f_node = N * vx
            a_face = np.maximum(np.abs(vx[:-1]), np.abs(vx[1:]))
            F_face = 0.5 * (f_node[:-1] + f_node[1:]) - 0.5 * a_face * (N[1:] - N[:-1])
            # Zero flux inside outer sponges so boundary density stays strictly fixed
            F_face[xi_B < xi_spL] = 0.0
            F_face[xi_B > xi_spR] = 0.0

            N[1:-1] = np.maximum(0.0, N[1:-1] - dt * inv_dx * (F_face[1:] - F_face[:-1]))
            Ex_f = Ex_f + dt * F_face

        # 4. Advance transverse electric fields E^{n+1} from B^{n+1/2} and J_e = -N v
        src = D_prof * (ramp * np.sin(tau_half))
        Ez[1:-1] = cE_a[1:-1] * Ez[1:-1] + cE_b[1:-1] * (
            inv_dx * (By[1:] - By[:-1]) + N[1:-1] * vz[1:-1] + src[1:-1]
        )
        Ez[0] = 0.0
        Ez[-1] = 0.0

        if include_xmode and not frozen:
            Ey[1:-1] = cE_a[1:-1] * Ey[1:-1] + cE_b[1:-1] * (
                -inv_dx * (Bz[1:] - Bz[:-1]) + N[1:-1] * vy[1:-1]
            )
            Ey[0] = 0.0
            Ey[-1] = 0.0

        # 5. Record vacuum probe & mobile-density diagnostics over measurement window
        if n >= meas_start:
            im = n - meas_start
            ez_p = Ez[i_probe]
            by_p = 0.5 * (By[i_probe - 1] + By[i_probe])
            ey_p = Ey[i_probe]
            bz_p = 0.5 * (Bz[i_probe - 1] + Bz[i_probe])
            Ez_hist[im] = ez_p
            Ey_hist[im] = ey_p
            S_O_hist[im] = -ez_p * by_p
            S_X_hist[im] = ey_p * bz_p

            if im % 8 == 0:
                dn_core = float(np.max(np.abs(N[i_core0:i_core1] - N0[i_core0:i_core1])) / alpha_bar)
                dn_bar = float(np.max(np.abs(N[i_b0:i_b1] - N0[i_b0:i_b1])) / alpha_bar)
                if dn_core > max_dn_over_n0_core:
                    max_dn_over_n0_core = dn_core
                if dn_bar > max_dn_over_n0_bar:
                    max_dn_over_n0_bar = dn_bar

                ex_bar_max = float(np.max(np.abs(Ex_f[i_core0:i_core1])))
                ez_bar_max = float(np.max(np.abs(Ez[i_core0:i_core1])))
                if ex_bar_max > max_Ex_abs:
                    max_Ex_abs = ex_bar_max
                if ez_bar_max > max_Ez_abs:
                    max_Ez_abs = ez_bar_max
                if not frozen:
                    vx_m = float(np.max(np.abs(vx[i_core0:i_core1])))
                    if vx_m > max_vx_abs:
                        max_vx_abs = vx_m
                    # Check discrete Gauss law residual in interior plasma!
                    div_Ex = (Ex_f[i_core0:i_core1] - Ex_f[i_core0 - 1:i_core1 - 1]) * inv_dx
                    g_res = float(np.max(np.abs(div_Ex - (N0[i_core0:i_core1] - N[i_core0:i_core1])))) / alpha_bar
                    if g_res > max_gauss_res:
                        max_gauss_res = g_res
                g_mid = float(np.sqrt(1.0 + px[i_bmid]**2 + py[i_bmid]**2 + pz[i_bmid]**2))
                if g_mid > max_gamma_bar:
                    max_gamma_bar = g_mid

                sum_dn_sq += float(np.mean(((N[i_b0:i_b1] - N0[i_b0:i_b1]) / alpha_bar) ** 2))
                sum_Ex_sq += float(np.mean(Ex_f[i_b0:i_b1] ** 2))
                sum_Ez_sq += float(np.mean(Ez[i_b0:i_b1] ** 2))
                n_diag += 1

    S_O_avg = float(np.mean(S_O_hist))
    S_X_avg = float(np.mean(S_X_hist))
    S_tot_avg = S_O_avg + S_X_avg
    w_cut = float(np.sqrt(alpha_bar))
    bs_O = barrier_spectrum(Ez_hist, meas_cycles, w_cut)
    rms_dn = float(np.sqrt(sum_dn_sq / max(n_diag, 1)))
    rms_Ex_over_Ez = float(np.sqrt(sum_Ex_sq / max(sum_Ez_sq, 1e-300)))
    max_Ex_over_Ez = max_Ex_abs / max(max_Ez_abs, 1e-300)

    return {
        "alpha_bar": alpha_bar,
        "rho_D": rho_D,
        "omega_c": "inf" if frozen else float(omega_c),
        "pts_per_lam": pts_per_lam,
        "cfl_eff": round(dt / dx, 5),
        "S_O_avg": S_O_avg,
        "S_X_avg": S_X_avg,
        "S_tot_avg": S_tot_avg,
        "S_sub_fund_O": bs_O["S_sub_fund"],
        "frac_sub_fund_O": round(bs_O["frac_sub_fund"], 4),
        "frac_sub_cutoff_O": round(bs_O["frac_sub_cutoff"], 4),
        "frac_over_barrier_O": round(bs_O["frac_over_barrier"], 4),
        "max_dn_over_n0_core": max_dn_over_n0_core,
        "max_dn_over_n0_barrier": max_dn_over_n0_bar,
        "rms_dn_over_n0_barrier": rms_dn,
        "max_Ex_over_Ez_core": max_Ex_over_Ez,
        "rms_Ex_over_Ez_barrier": rms_Ex_over_Ez,
        "max_vx_core": max_vx_abs,
        "max_gamma_bar_mid": round(max_gamma_bar, 2),
        "max_gauss_residual_norm": max_gauss_res,
    }


if __name__ == "__main__":
    t_start = time.time()
    out = {
        "title": "Round 4 Surgical Gate Closure: BW-G2 (4/pi Hysteresis) & BW-G6 (1D-3V Mobile-Density Backreaction)",
        "utc_timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "hardware": "CPU-only, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2, NO GPU",
    }

    # =========================================================================
    # GATE BW-G2: 32-POINT UPWARD + DOWNWARD ADIABATIC HYSTERESIS SWEEPS
    # =========================================================================
    print("=" * 80, flush=True)
    print("GATE BW-G2: FINE 32-POINT UPWARD/DOWNWARD HYSTERESIS SWEEP (rho_D in [0.1, 3.0])", flush=True)
    print("=" * 80, flush=True)
    # 32 points concentrated around [0.1, 1.8] including exact 4/pi = 1.27324!
    rho_32 = np.array([
        0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45,
        0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85,
        0.90, 0.95, 1.00, 1.05, 1.10, 1.15, 1.20, 4.0 / np.pi,
        1.35, 1.45, 1.60, 1.80, 2.00, 2.30, 2.60, 3.00,
    ], dtype=np.float64)

    print("\n--- BW-G2(a): Dipole Profile (alpha_max=27, gamma_d=0.01, ppw=32, 32 pts up+down) ---", flush=True)
    hyst_dip = run_hysteresis_sweep(geometry="dipole", alpha_val=27.0, gamma_d=0.01, pts_per_lam=32, rho_grid=rho_32)
    for r in hyst_dip["rows"]:
        print(f"  rho={r['rho_D']:6.4f}: S_up={r['S_up']:9.3e} (E={r['E_NL_up']:6.2f}x), "
              f"S_dn={r['S_down']:9.3e} (E={r['E_NL_down']:6.2f}x), "
              f"dn/up={r['hyst_S_down_over_up']:6.3f}, dlnS/dlnR={r['dlnS_dlnRho_up']:+6.2f}, g_up={r['gamma_mid_up']:6.1f}", flush=True)

    print("\n--- BW-G2(b): Compact-Support Overdense Barrier (alpha_bar=16, gamma_d=0.005, ppw=32, 32 pts up+down) ---", flush=True)
    hyst_bar = run_hysteresis_sweep(geometry="barrier", alpha_val=16.0, gamma_d=0.005, pts_per_lam=32, rho_grid=rho_32)
    for r in hyst_bar["rows"]:
        print(f"  rho={r['rho_D']:6.4f}: S_up={r['S_up']:9.3e} (f1={r['frac_sub_fund_up']*100:4.1f}%), "
              f"S_dn={r['S_down']:9.3e} (f1={r['frac_sub_fund_down']*100:4.1f}%), "
              f"dn/up={r['hyst_S_down_over_up']:7.2f}, dlnS/dlnR={r['dlnS_dlnRho_up']:+6.2f}, "
              f"g_mid(up/dn)=({r['gamma_mid_up']:5.1f}/{r['gamma_mid_down']:5.1f})", flush=True)

    out["gate_BW_G2_hysteresis"] = {
        "dipole_alpha27": hyst_dip,
        "barrier_alpha16": hyst_bar,
    }

    # =========================================================================
    # GATE BW-G6: FULL 1D-3V MOBILE-DENSITY + ELECTROSTATIC E_x BACKREACTION
    #   alpha_bar = 16 compact-support barrier, omega_c in {0, 5, 20, 100, 1000, inf}
    #   at rho_D = 1.5 (and verification check at rho_D = 3.0 + CFL convergence at wc=100!)
    # =========================================================================
    print("\n" + "=" * 80, flush=True)
    print("GATE BW-G6: 1D-3V MOBILE-DENSITY + ELECTROSTATIC BACKREACTION (Tushentsov/Siminos Test)", flush=True)
    print("=" * 80, flush=True)

    wc_list = [0.0, 5.0, 20.0, 100.0, 1000.0, float("inf")]
    g6_rho15 = []
    print("\n--- BW-G6(a): alpha_bar = 16, rho_D = 1.5 (gamma_d=0.005, ppw=48, cfl=0.25) ---", flush=True)
    for wc in wc_list:
        r = run_mobile_density_1d3v_barrier(alpha_bar=16.0, rho_D=1.5, omega_c=wc, gamma_d=0.005, pts_per_lam=48, cfl=0.25, n_cycles=140, meas_cycles=80)
        g6_rho15.append(r)
        print(f"  wc={str(r['omega_c']):>6s}: S_O={r['S_O_avg']:8.2f}, S_X={r['S_X_avg']:6.2f}, "
              f"S_fund={r['S_sub_fund_O']:7.2f} ({r['frac_sub_fund_O']*100:4.1f}%), subCut={r['frac_sub_cutoff_O']*100:4.1f}% | "
              f"max|dn/n0|(core/bar)=({r['max_dn_over_n0_core']:.2e}/{r['max_dn_over_n0_barrier']:.2e}), "
              f"rms_dn={r['rms_dn_over_n0_barrier']:.2e}, max|Ex/Ez|={r['max_Ex_over_Ez_core']:.2e}, "
              f"vx_max={r['max_vx_core']:.2e}, g_bar={r['max_gamma_bar_mid']:5.1f}, gauss_err={r['max_gauss_residual_norm']:.1e}", flush=True)

    # Also test rho_D = 3.0 across key wc values {0, 20, 100, 1000, inf}
    g6_rho30 = []
    print("\n--- BW-G6(b): alpha_bar = 16, rho_D = 3.0 (stronger drive, gamma_d=0.005, ppw=48, cfl=0.25) ---", flush=True)
    for wc in [0.0, 20.0, 100.0, 1000.0, float("inf")]:
        r = run_mobile_density_1d3v_barrier(alpha_bar=16.0, rho_D=3.0, omega_c=wc, gamma_d=0.005, pts_per_lam=48, cfl=0.25, n_cycles=140, meas_cycles=80)
        g6_rho30.append(r)
        print(f"  wc={str(r['omega_c']):>6s}: S_O={r['S_O_avg']:8.2f}, S_X={r['S_X_avg']:6.2f}, "
              f"S_fund={r['S_sub_fund_O']:7.2f} ({r['frac_sub_fund_O']*100:4.1f}%), subCut={r['frac_sub_cutoff_O']*100:4.1f}% | "
              f"max|dn/n0|(core/bar)=({r['max_dn_over_n0_core']:.2e}/{r['max_dn_over_n0_barrier']:.2e}), "
              f"max|Ex/Ez|={r['max_Ex_over_Ez_core']:.2e}, g_bar={r['max_gamma_bar_mid']:5.1f}, gauss_err={r['max_gauss_residual_norm']:.1e}", flush=True)

    # CFL verification at wc=100, rho=1.5 (confirm Boris pusher accuracy when wc*dt > 1!)
    print("\n--- BW-G6(c): Boris Time-Step Convergence Check at wc=100, rho_D=1.5 (cfl=0.25 vs 0.10) ---", flush=True)
    r_cfl010 = run_mobile_density_1d3v_barrier(alpha_bar=16.0, rho_D=1.5, omega_c=100.0, gamma_d=0.005, pts_per_lam=48, cfl=0.10, n_cycles=140, meas_cycles=80)
    print(f"  wc=100, cfl=0.10: S_O={r_cfl010['S_O_avg']:8.2f}, S_fund={r_cfl010['S_sub_fund_O']:7.2f} ({r_cfl010['frac_sub_fund_O']*100:4.1f}%), "
          f"max|dn/n0|_bar={r_cfl010['max_dn_over_n0_barrier']:.2e}, max|Ex/Ez|={r_cfl010['max_Ex_over_Ez_core']:.2e}, gauss_err={r_cfl010['max_gauss_residual_norm']:.1e}", flush=True)

    # Compute physical benchmarks for magnetar vs 10 T lab THz-FEL vs 10 T GHz microwave plasma
    m_e_eV = 5.1099895e5
    B_QED_G = 4.414005e13
    benchmarks = {
        "magnetar_inner_1e15G_604MHz": {
            "B0_G": 1e15, "nu_Hz": 6.04e8, "omega_c_over_ma": (m_e_eV * (1e15 / B_QED_G)) / 2.5e-6,
            "regime": "Deep frozen-n_e guiding-center limit (omega_c/gamma ~ 10^9 >> 1; |dn/n0| < 10^-16)",
        },
        "magnetar_outer_1e12G_604MHz": {
            "B0_G": 1e12, "nu_Hz": 6.04e8, "omega_c_over_ma": (m_e_eV * (1e12 / B_QED_G)) / 2.5e-6,
            "regime": "Deep frozen-n_e guiding-center limit (omega_c/gamma ~ 10^6 >> 1; |dn/n0| < 10^-10)",
        },
        "lab_10T_1THz_FEL": {
            "B0_G": 1e5, "nu_Hz": 1e12, "omega_c_over_ma": (m_e_eV * (1e5 / B_QED_G)) / 4.1357e-3,
            "regime": "UNMAGNETIZED mobile-density Tushentsov/Siminos regime (omega_c/ma = 0.28 << gamma; |dn/n0| ~ O(1))",
        },
        "lab_10T_1GHz_microwave": {
            "B0_G": 1e5, "nu_Hz": 1e9, "omega_c_over_ma": (m_e_eV * (1e5 / B_QED_G)) / 4.1357e-6,
            "regime": "Magnetized frozen-n_e analogue (omega_c/ma = 280; strongly suppresses |dn/n0| when gamma << 280)",
        },
    }

    out["gate_BW_G6_mobile_density"] = {
        "alpha16_rho1.5_wc_scan": g6_rho15,
        "alpha16_rho3.0_wc_scan": g6_rho30,
        "boris_cfl0.10_wc100_check": r_cfl010,
        "physical_benchmarks": benchmarks,
    }
    out["total_runtime_s"] = round(time.time() - t_start, 2)

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\n=== GATES BW-G2 & BW-G6 COMPLETE in {out['total_runtime_s']} s -> {OUT_JSON} ===", flush=True)
