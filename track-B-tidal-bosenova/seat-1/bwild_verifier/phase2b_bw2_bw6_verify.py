"""
Phase 2B Independent Verification of Seat B3's Gate BW-G2 (Bistable Hysteresis)
and Gate BW-G6 (1D-3V Mobile-Density + Electrostatic Magnetic Unblocking).

Independent numerical implementation (Seat A1):
  - Standard positive Maxwell Yee convention: dB/dt = -curl(E), dE/dt = +curl(B) - J
  - Independent conservative Rusanov flux for BOTH density N and momentum density (N*p),
    guaranteeing exact discrete Gauss's law AND genuine discrete momentum conservation.
  - CPU-only, max 2 threads (OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2), RAM < 2 GB.
"""

import os

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import json
import math
import time
from pathlib import Path
import numpy as np

TWO_PI = 2.0 * math.pi
OUT_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-1\bwild_verifier")


def c2_bump(x: np.ndarray, x0: float, x1: float, ew: float) -> np.ndarray:
    w = np.zeros_like(x)
    if x1 <= x0:
        return w
    ew = min(ew, 0.5 * (x1 - x0))
    m_mid = (x >= x0 + ew) & (x <= x1 - ew)
    w[m_mid] = 1.0
    m_l = (x > x0) & (x < x0 + ew)
    w[m_l] = 0.5 * (1.0 - np.cos(math.pi * (x[m_l] - x0) / ew))
    m_r = (x > x1 - ew) & (x < x1)
    w[m_r] = 0.5 * (1.0 + np.cos(math.pi * (x[m_r] - (x1 - ew)) / ew))
    return w


def barrier_spectrum(E_hist: np.ndarray, meas_cycles: float, omega_cut: float, hann: bool = False) -> dict:
    n = len(E_hist)
    sig = (E_hist - np.mean(E_hist)) * np.hanning(n) if hann else E_hist
    spec = np.abs(np.fft.rfft(sig)) ** 2
    freqs = np.arange(len(spec), dtype=np.float64) / float(meas_cycles)
    p_tot = float(np.sum(spec[1:])) + 1e-300
    m_sf = (freqs >= 0.5) & (freqs <= 1.5)
    m_sc = (freqs > 0.05) & (freqs < omega_cut)
    m_ov = freqs >= omega_cut
    return {
        "frac_sub_fund": float(np.sum(spec[m_sf]) / p_tot),
        "frac_sub_cutoff": float(np.sum(spec[m_sc]) / p_tot),
        "frac_over_barrier": float(np.sum(spec[m_ov]) / p_tot),
    }


# =============================================================================
# TEST 1: BW-G2 Long-Time Steady-State Attractor Verification at rho_D = 0.50
# =============================================================================
def run_bw2_bistability_hold(
    rho_hold: float = 0.50,
    alpha_bar: float = 16.0,
    gamma_d: float = 0.005,
    ppw: int = 32,
    cfl: float = 0.35,
    hold_cycles: int = 200,
) -> dict:
    """
    Independently tests whether BOTH branches at rho_D = 0.50 on the alpha_bar = 16
    compact-support barrier are true long-lived steady-state attractors over >= 200 cycles:
      - Lower branch: ramp 0 -> 0.50 (20 cyc), hold at 0.50 for `hold_cycles`.
      - Upper branch: ramp 0 -> 1.50 (20 cyc), hold at 1.50 (50 cyc), ramp 1.50 -> 0.50 (40 cyc),
        then hold at constant rho_D = 0.50 for `hold_cycles` (four 50-cycle windows!).
    """
    L_box_lam = 64.0
    dx = TWO_PI / ppw
    nx = int(round(L_box_lam * ppw))
    x = np.arange(nx, dtype=np.float64) * dx
    x_B = (np.arange(nx - 1, dtype=np.float64) + 0.5) * dx
    L_box = nx * dx

    w_bar = np.ones_like(x)
    t0, t1 = 25.0 * TWO_PI, 29.0 * TWO_PI
    m = (x > t0) & (x < t1)
    w_bar[m] = 0.5 * (1.0 + np.cos(math.pi * (x[m] - t0) / (t1 - t0)))
    w_bar[x >= t1] = 0.0
    alpha = alpha_bar * w_bar
    D_unit = alpha_bar * c2_bump(x, 12.0 * TWO_PI, 20.0 * TWO_PI, 2.0 * TWO_PI)

    i_b0 = int(np.argmin(np.abs(x - 20.2 * TWO_PI)))
    i_b1 = int(np.argmin(np.abs(x - 24.8 * TWO_PI)))
    i_bmid = (i_b0 + i_b1) // 2
    i_probe = int(np.argmin(np.abs(x - 44.0 * TWO_PI)))
    assert float(np.max(np.abs(D_unit[i_b0:i_b1 + 1]))) == 0.0

    spc = max(16, int(math.ceil(TWO_PI / (cfl * dx))))
    dt = TWO_PI / spc
    dt_max = 2.0 / math.sqrt(4.0 / (dx * dx) + alpha_bar)
    if dt >= 0.85 * dt_max:
        spc = int(math.ceil(TWO_PI / (0.75 * dt_max)))
        dt = TWO_PI / spc
    inv_dx = 1.0 / dx

    sp_w = 8.0 * TWO_PI
    sig_E = np.zeros(nx)
    sig_B = np.zeros(nx - 1)
    sig_E[x < sp_w] = 1.5 * ((sp_w - x[x < sp_w]) / sp_w) ** 3
    sig_E[x > L_box - sp_w] = 1.5 * ((x[x > L_box - sp_w] - (L_box - sp_w)) / sp_w) ** 3
    sig_B[x_B < sp_w] = 1.5 * ((sp_w - x_B[x_B < sp_w]) / sp_w) ** 3
    sig_B[x_B > L_box - sp_w] = 1.5 * ((x_B[x_B > L_box - sp_w] - (L_box - sp_w)) / sp_w) ** 3

    cEa = (1.0 - 0.5 * dt * sig_E) / (1.0 + 0.5 * dt * sig_E)
    cEb = dt / (1.0 + 0.5 * dt * sig_E)
    cBa = (1.0 - 0.5 * dt * sig_B) / (1.0 + 0.5 * dt * sig_B)
    cBb = dt / (1.0 + 0.5 * dt * sig_B)
    cpa = (1.0 - 0.5 * dt * gamma_d) / (1.0 + 0.5 * dt * gamma_d)
    cpb = dt / (1.0 + 0.5 * dt * gamma_d)

    def run_branch(schedule):
        E = np.zeros(nx, dtype=np.float64)
        B = np.zeros(nx - 1, dtype=np.float64)
        p = np.zeros(nx, dtype=np.float64)
        step_g = 0
        hold_E, hold_S, hold_gmid = [], [], []
        for r0, r1, n_cyc, is_hold in schedule:
            n_st = n_cyc * spc
            for s in range(n_st):
                rho_t = r0 + (r1 - r0) * ((s + 0.5) / n_st)
                tau_h = (step_g + 0.5) * dt
                B = cBa * B - cBb * inv_dx * (E[1:] - E[:-1])
                p = cpa * p + cpb * E
                jz = alpha * (p / np.sqrt(1.0 + p * p))
                E[1:-1] = cEa[1:-1] * E[1:-1] - cEb[1:-1] * (
                    inv_dx * (B[1:] - B[:-1]) + jz[1:-1] + (rho_t * math.sin(tau_h)) * D_unit[1:-1]
                )
                E[0] = 0.0
                E[-1] = 0.0
                step_g += 1
                if is_hold:
                    ep = E[i_probe]
                    bp = 0.5 * (B[i_probe - 1] + B[i_probe])
                    hold_E.append(float(ep))
                    hold_S.append(float(ep * bp))
                    if s % 8 == 0:
                        hold_gmid.append(float(math.sqrt(1.0 + p[i_bmid] ** 2)))
        hold_E = np.array(hold_E)
        hold_S = np.array(hold_S)
        # Partition hold into 50-cycle windows
        win_len = 50 * spc
        n_wins = hold_cycles // 50
        windows = []
        w_cut = math.sqrt(alpha_bar)
        for k in range(n_wins):
            sl = slice(k * win_len, (k + 1) * win_len)
            sp_r = barrier_spectrum(hold_E[sl], 50.0, w_cut, hann=False)
            sp_h = barrier_spectrum(hold_E[sl], 50.0, w_cut, hann=True)
            g_sl = hold_gmid[(k * win_len) // 8:((k + 1) * win_len) // 8]
            windows.append({
                "cycles": f"{k*50}-{(k+1)*50}",
                "S_avg": float(np.mean(hold_S[sl])),
                "gamma_mid_max": float(max(g_sl)) if g_sl else 1.0,
                "frac_sub_fund_rect": sp_r["frac_sub_fund"],
                "frac_sub_fund_hann": sp_h["frac_sub_fund"],
                "frac_sub_cutoff_rect": sp_r["frac_sub_cutoff"],
            })
        return windows

    lower_wins = run_branch([(0.0, rho_hold, 20, False), (rho_hold, rho_hold, hold_cycles, True)])
    upper_wins = run_branch([
        (0.0, 1.50, 20, False),
        (1.50, 1.50, 50, False),
        (1.50, rho_hold, 40, False),
        (rho_hold, rho_hold, hold_cycles, True),
    ])
    return {
        "rho_hold": rho_hold,
        "alpha_bar": alpha_bar,
        "gamma_d": gamma_d,
        "ppw": ppw,
        "hold_cycles": hold_cycles,
        "lower_branch_windows": lower_wins,
        "upper_branch_windows": upper_wins,
    }


# =============================================================================
# TEST 2: Independent 1D-3V Mobile-Density + Electrostatic Solver (Conservative Flux)
#   Standard Yee Maxwell: dB/dt = -curl(E), dE/dt = +curl(B) - J
#   Electron charge q = -1 => J = -N * v
#   Continuity: dN/dt + d_x(N v_x) = 0
#   Ampere Ex:  dEx/dt = -J_x = +N v_x   (Gauss: d_x Ex = N0 - N)
#   O-mode:     dBy/dt = +d_x Ez,   dEz/dt = +d_x By + N v_z - J_drive
#   X-mode:     dBz/dt = -d_x Ey,   dEy/dt = -d_x Bz + N v_y
#   Lorentz:    dp/dt + v_x d_x p = -(E + v x B_tot) - gamma_d * p, B_tot = (0, By, wc + Bz)
#
# Independent numerical upgrade over B3:
#   Uses CONSERVATIVE Rusanov flux for BOTH N and momentum density (N * p)
#   with a floor N_safe = max(N, 1e-14) for velocity recovery, AND explicitly
#   audits discrete total energy conservation (EM + fluid) when gamma_d = 0!
# =============================================================================
def run_1d3v_independent(
    alpha_bar: float = 16.0,
    rho_D: float = 1.5,
    omega_c: float = 0.0,
    gamma_d: float = 0.005,
    ppw: int = 48,
    cfl: float = 0.25,
    n_cycles: int = 140,
    meas_cycles: int = 80,
    energy_audit_mode: bool = False,
) -> dict:
    L_box_lam = 64.0 if not energy_audit_mode else 32.0
    dx = TWO_PI / ppw
    nx = int(round(L_box_lam * ppw))
    x = np.arange(nx, dtype=np.float64) * dx
    x_B = (np.arange(nx - 1, dtype=np.float64) + 0.5) * dx
    L_box = nx * dx
    inv_dx = 1.0 / dx

    if energy_audit_mode:
        # Smooth unforced relativistic wavepacket inside mobile-density plasma slab (gamma_d = 0)
        N0 = alpha_bar * c2_bump(x, 8.0 * TWO_PI, 24.0 * TWO_PI, 2.0 * TWO_PI)
        D_prof = np.zeros_like(x)
    else:
        w_bar = np.ones_like(x)
        t0, t1 = 25.0 * TWO_PI, 29.0 * TWO_PI
        m = (x > t0) & (x < t1)
        w_bar[m] = 0.5 * (1.0 + np.cos(math.pi * (x[m] - t0) / (t1 - t0)))
        w_bar[x >= t1] = 0.0
        N0 = alpha_bar * w_bar
        D_prof = (rho_D * alpha_bar) * c2_bump(x, 12.0 * TWO_PI, 20.0 * TWO_PI, 2.0 * TWO_PI)

    spc = max(24, int(math.ceil(TWO_PI / (cfl * dx))))
    dt = TWO_PI / spc
    dt_max = 2.0 / math.sqrt(4.0 / (dx * dx) + alpha_bar)
    if dt >= 0.80 * dt_max:
        spc = int(math.ceil(TWO_PI / (0.70 * dt_max)))
        dt = TWO_PI / spc

    sp_w = 8.0 * TWO_PI
    sig_E = np.zeros(nx)
    sig_B = np.zeros(nx - 1)
    if not energy_audit_mode:
        sig_E[x < sp_w] = 1.5 * ((sp_w - x[x < sp_w]) / sp_w) ** 3
        sig_E[x > L_box - sp_w] = 1.5 * ((x[x > L_box - sp_w] - (L_box - sp_w)) / sp_w) ** 3
        sig_B[x_B < sp_w] = 1.5 * ((sp_w - x_B[x_B < sp_w]) / sp_w) ** 3
        sig_B[x_B > L_box - sp_w] = 1.5 * ((x_B[x_B > L_box - sp_w] - (L_box - sp_w)) / sp_w) ** 3

    cEa = (1.0 - 0.5 * dt * sig_E) / (1.0 + 0.5 * dt * sig_E)
    cEb = dt / (1.0 + 0.5 * dt * sig_E)
    cBa = (1.0 - 0.5 * dt * sig_B) / (1.0 + 0.5 * dt * sig_B)
    cBb = dt / (1.0 + 0.5 * dt * sig_B)

    Ez = np.zeros(nx, dtype=np.float64)
    Ey = np.zeros(nx, dtype=np.float64)
    By = np.zeros(nx - 1, dtype=np.float64)
    Bz = np.zeros(nx - 1, dtype=np.float64)
    Ex_f = np.zeros(nx - 1, dtype=np.float64)

    N = N0.copy()
    px = np.zeros(nx, dtype=np.float64)
    py = np.zeros(nx, dtype=np.float64)
    pz = np.zeros(nx, dtype=np.float64)

    if energy_audit_mode:
        # Initial O+X EM packet inside plasma [10, 22]*2pi
        pkt = np.exp(-((x - 16.0 * TWO_PI) / (2.0 * TWO_PI)) ** 2)
        Ez = 4.0 * pkt * np.cos(1.5 * x)
        Ey = 2.0 * pkt * np.sin(1.5 * x)
        # Half-step stagger B^{-1/2}
        By = By - 0.5 * dt * inv_dx * (Ez[1:] - Ez[:-1])
        Bz = Bz + 0.5 * dt * inv_dx * (Ey[1:] - Ey[:-1])

    frozen = math.isinf(omega_c)
    has_plasma = N0 > 1e-12
    gd_eff = gamma_d + sig_E

    n_steps = n_cycles * spc
    meas_start = (n_cycles - meas_cycles) * spc
    n_meas = meas_cycles * spc
    tau_ramp = 15.0 * TWO_PI

    i_b0 = int(np.argmin(np.abs(x - 20.2 * TWO_PI)))
    i_b1 = int(np.argmin(np.abs(x - 24.8 * TWO_PI)))
    i_bmid = (i_b0 + i_b1) // 2
    i_core0 = int(np.argmin(np.abs(x - 12.0 * TWO_PI)))
    i_core1 = int(np.argmin(np.abs(x - 25.0 * TWO_PI)))
    i_probe = int(np.argmin(np.abs(x - 44.0 * TWO_PI)))

    Ez_hist = np.empty(n_meas, dtype=np.float64)
    S_O_hist = np.empty(n_meas, dtype=np.float64)
    S_X_hist = np.empty(n_meas, dtype=np.float64)

    max_dn_core = 0.0
    max_dn_bar = 0.0
    max_Ex_abs = 0.0
    max_Ez_abs = 0.0
    max_gauss_res = 0.0
    max_gamma_bar = 1.0
    sum_dn_sq = 0.0
    sum_Ex_sq = 0.0
    sum_Ez_sq = 0.0
    n_diag = 0

    E0_tot = None
    max_rel_E_err = 0.0

    if energy_audit_mode:
        # Initial total energy at t=0
        E0_tot = float(0.5 * np.sum(Ez ** 2 + Ey ** 2) * dx)

    for n in range(n_steps):
        tau_h = (n + 0.5) * dt
        ramp = math.sin(0.5 * math.pi * tau_h / tau_ramp) ** 2 if (not energy_audit_mode and tau_h < tau_ramp) else 1.0

        # 1. Advance transverse B^{n+1/2} (Standard Yee: dBy/dt = +dEz/dx, dBz/dt = -dEy/dx)
        By = cBa * By + cBb * inv_dx * (Ez[1:] - Ez[:-1])
        if not frozen:
            Bz = cBa * Bz - cBb * inv_dx * (Ey[1:] - Ey[:-1])

        # 2. Advance 3V momentum + conservative density & momentum transport
        if frozen:
            cpa = (1.0 - 0.5 * dt * gamma_d) / (1.0 + 0.5 * dt * gamma_d)
            cpb = dt / (1.0 + 0.5 * dt * gamma_d)
            pz = cpa * pz - cpb * Ez
            vz = pz / np.sqrt(1.0 + pz * pz)
            vy = np.zeros_like(pz)
        else:
            By_c = np.zeros(nx)
            Bz_c = np.zeros(nx)
            Ex_c = np.zeros(nx)
            By_c[1:-1] = 0.5 * (By[:-1] + By[1:])
            Bz_c[1:-1] = 0.5 * (Bz[:-1] + Bz[1:])
            Ex_c[1:-1] = 0.5 * (Ex_f[:-1] + Ex_f[1:])

            # Conservative Rusanov advection of (N, N*px, N*py, N*pz) BEFORE Boris Lorentz kick
            gam_old = np.sqrt(1.0 + px * px + py * py + pz * pz)
            vx_old = px / gam_old
            a_face = np.maximum(np.abs(vx_old[:-1]), np.abs(vx_old[1:]))

            def rusanov_advect(q_arr):
                fl = q_arr * vx_old
                ff = 0.5 * (fl[:-1] + fl[1:]) - 0.5 * a_face * (q_arr[1:] - q_arr[:-1])
                if not energy_audit_mode:
                    ff[x_B < sp_w] = 0.0
                    ff[x_B > L_box - sp_w] = 0.0
                return ff

            F_N = rusanov_advect(N)
            F_Px = rusanov_advect(N * px)
            F_Py = rusanov_advect(N * py)
            F_Pz = rusanov_advect(N * pz)

            N_new = N.copy()
            N_new[1:-1] = np.maximum(0.0, N[1:-1] - dt * inv_dx * (F_N[1:] - F_N[:-1]))
            Ex_f = Ex_f + dt * F_N  # exact charge conservation: dEx/dt = +N v_x

            # Recover advected specific momentum p_adv = (N*p)_new / N_new inside plasma
            Px_new = N * px
            Py_new = N * py
            Pz_new = N * pz
            Px_new[1:-1] -= dt * inv_dx * (F_Px[1:] - F_Px[:-1])
            Py_new[1:-1] -= dt * inv_dx * (F_Py[1:] - F_Py[:-1])
            Pz_new[1:-1] -= dt * inv_dx * (F_Pz[1:] - F_Pz[:-1])

            N = N_new
            m_pl = has_plasma & (N > 1e-12)
            px_adv = np.zeros_like(px)
            py_adv = np.zeros_like(py)
            pz_adv = np.zeros_like(pz)
            px_adv[m_pl] = Px_new[m_pl] / N[m_pl]
            py_adv[m_pl] = Py_new[m_pl] / N[m_pl]
            pz_adv[m_pl] = Pz_new[m_pl] / N[m_pl]

            # Exact Relativistic Boris rotation (q_e = -1)
            dh = np.exp(-0.5 * dt * gd_eff) if gamma_d > 0 or not energy_audit_mode else np.ones(nx)
            px_m = dh * px_adv - 0.5 * dt * Ex_c
            py_m = dh * py_adv - 0.5 * dt * Ey
            pz_m = dh * pz_adv - 0.5 * dt * Ez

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

            px_pl = px_m + (py_p * sz - pz_p * sy)
            py_pl = py_m - px_p * sz
            pz_pl = pz_m + px_p * sy

            px = dh * (px_pl - 0.5 * dt * Ex_c)
            py = dh * (py_pl - 0.5 * dt * Ey)
            pz = dh * (pz_pl - 0.5 * dt * Ez)
            px[~m_pl] = 0.0
            py[~m_pl] = 0.0
            pz[~m_pl] = 0.0

            gam = np.sqrt(1.0 + px * px + py * py + pz * pz)
            vy = py / gam
            vz = pz / gam

        # 3. Advance transverse E^{n+1} (dEz/dt = +dBy/dx + N*vz + src, dEy/dt = -dBz/dx + N*vy)
        src = D_prof * (ramp * math.sin(tau_h))
        Ez[1:-1] = cEa[1:-1] * Ez[1:-1] + cEb[1:-1] * (inv_dx * (By[1:] - By[:-1]) + N[1:-1] * vz[1:-1] + src[1:-1])
        Ez[0] = 0.0
        Ez[-1] = 0.0
        if not frozen:
            Ey[1:-1] = cEa[1:-1] * Ey[1:-1] + cEb[1:-1] * (-inv_dx * (Bz[1:] - Bz[:-1]) + N[1:-1] * vy[1:-1])
            Ey[0] = 0.0
            Ey[-1] = 0.0

        if energy_audit_mode and not frozen:
            # Check Gauss residual and total energy (EM + kinetic)
            div_Ex = (Ex_f[1:] - Ex_f[:-1]) * inv_dx
            gres = float(np.max(np.abs(div_Ex - (N0[1:-1] - N[1:-1])))) / alpha_bar
            if gres > max_gauss_res:
                max_gauss_res = gres
            e_em = 0.5 * (np.sum(Ez ** 2 + Ey ** 2) + np.sum(By ** 2 + Bz ** 2 + Ex_f ** 2)) * dx
            gam_now = np.sqrt(1.0 + px * px + py * py + pz * pz)
            e_fl = float(np.sum(N * (gam_now - 1.0)) * dx)
            rel_e = abs((e_em + e_fl) - E0_tot) / E0_tot
            if rel_e > max_rel_E_err:
                max_rel_E_err = rel_e

        if not energy_audit_mode and n >= meas_start:
            im = n - meas_start
            ez_p = Ez[i_probe]
            by_p = 0.5 * (By[i_probe - 1] + By[i_probe])
            ey_p = Ey[i_probe]
            bz_p = 0.5 * (Bz[i_probe - 1] + Bz[i_probe])
            Ez_hist[im] = ez_p
            S_O_hist[im] = -ez_p * by_p
            S_X_hist[im] = ey_p * bz_p
            if im % 8 == 0:
                dn_c = float(np.max(np.abs(N[i_core0:i_core1] - N0[i_core0:i_core1])) / alpha_bar)
                dn_b = float(np.max(np.abs(N[i_b0:i_b1] - N0[i_b0:i_b1])) / alpha_bar)
                max_dn_core = max(max_dn_core, dn_c)
                max_dn_bar = max(max_dn_bar, dn_b)
                max_Ex_abs = max(max_Ex_abs, float(np.max(np.abs(Ex_f[i_core0:i_core1]))))
                max_Ez_abs = max(max_Ez_abs, float(np.max(np.abs(Ez[i_core0:i_core1]))))
                if not frozen:
                    div_Ex = (Ex_f[i_core0:i_core1] - Ex_f[i_core0 - 1:i_core1 - 1]) * inv_dx
                    gres = float(np.max(np.abs(div_Ex - (N0[i_core0:i_core1] - N[i_core0:i_core1])))) / alpha_bar
                    max_gauss_res = max(max_gauss_res, gres)
                g_mid = float(math.sqrt(1.0 + px[i_bmid] ** 2 + py[i_bmid] ** 2 + pz[i_bmid] ** 2))
                max_gamma_bar = max(max_gamma_bar, g_mid)
                sum_dn_sq += float(np.mean(((N[i_b0:i_b1] - N0[i_b0:i_b1]) / alpha_bar) ** 2))
                sum_Ex_sq += float(np.mean(Ex_f[i_b0:i_b1] ** 2))
                sum_Ez_sq += float(np.mean(Ez[i_b0:i_b1] ** 2))
                n_diag += 1

    if energy_audit_mode:
        return {
            "ppw": ppw,
            "cfl": cfl,
            "omega_c": omega_c,
            "max_gauss_residual": max_gauss_res,
            "max_rel_energy_error": max_rel_E_err,
        }

    w_cut = math.sqrt(alpha_bar)
    sp_r = barrier_spectrum(Ez_hist, meas_cycles, w_cut, hann=False)
    sp_h = barrier_spectrum(Ez_hist, meas_cycles, w_cut, hann=True)
    return {
        "alpha_bar": alpha_bar,
        "rho_D": rho_D,
        "omega_c": "inf" if frozen else omega_c,
        "ppw": ppw,
        "cfl": cfl,
        "S_O_avg": float(np.mean(S_O_hist)),
        "S_X_avg": float(np.mean(S_X_hist)),
        "frac_sub_fund_rect": sp_r["frac_sub_fund"],
        "frac_sub_fund_hann": sp_h["frac_sub_fund"],
        "frac_sub_cutoff_rect": sp_r["frac_sub_cutoff"],
        "max_dn_core": max_dn_core,
        "max_dn_bar": max_dn_bar,
        "rms_dn_bar": float(math.sqrt(sum_dn_sq / max(n_diag, 1))),
        "max_Ex_over_Ez": max_Ex_abs / max(max_Ez_abs, 1e-300),
        "rms_Ex_over_Ez_bar": float(math.sqrt(sum_Ex_sq / max(sum_Ez_sq, 1e-300))),
        "max_gamma_bar_mid": max_gamma_bar,
        "max_gauss_residual": max_gauss_res,
    }


def main():
    t0 = time.time()
    out = {"utc_timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    print("=== 1. BW-G2 Long-Time Attractor Stability Test at rho_D = 0.50 (alpha_bar=16, gamma_d=0.005) ===")
    bw2_32 = run_bw2_bistability_hold(rho_hold=0.50, ppw=32, hold_cycles=200)
    print("  [ppw=32] Lower branch 50c windows:")
    for w in bw2_32["lower_branch_windows"]:
        print(f"    cyc {w['cycles']:>7s}: S={w['S_avg']:.3e}, g_mid={w['gamma_mid_max']:.2f}, f1={w['frac_sub_fund_rect']*100:.1f}%")
    print("  [ppw=32] Upper latched branch 50c windows (after 1.50 -> 0.50 ramp):")
    for w in bw2_32["upper_branch_windows"]:
        print(f"    cyc {w['cycles']:>7s}: S={w['S_avg']:.3e}, g_mid={w['gamma_mid_max']:.2f}, f1(rect/hann)={w['frac_sub_fund_rect']*100:.1f}%/{w['frac_sub_fund_hann']*100:.1f}%")

    bw2_48 = run_bw2_bistability_hold(rho_hold=0.50, ppw=48, hold_cycles=200)
    print("  [ppw=48] Upper latched branch 50c windows:")
    for w in bw2_48["upper_branch_windows"]:
        print(f"    cyc {w['cycles']:>7s}: S={w['S_avg']:.3e}, g_mid={w['gamma_mid_max']:.2f}, f1(rect/hann)={w['frac_sub_fund_rect']*100:.1f}%/{w['frac_sub_fund_hann']*100:.1f}%")
    out["bw_g2_long_hold"] = {"ppw32": bw2_32, "ppw48": bw2_48}

    print("\n=== 2A. BW-G6 Independent 1D-3V Energy + Gauss Conservation Audit (gamma_d=0, wc=20) ===")
    ea_48 = run_1d3v_independent(alpha_bar=4.0, omega_c=20.0, gamma_d=0.0, ppw=48, cfl=0.20, n_cycles=8, meas_cycles=4, energy_audit_mode=True)
    ea_96 = run_1d3v_independent(alpha_bar=4.0, omega_c=20.0, gamma_d=0.0, ppw=96, cfl=0.10, n_cycles=8, meas_cycles=4, energy_audit_mode=True)
    print(f"  ppw=48, cfl=0.20: gauss_res={ea_48['max_gauss_residual']:.2e}, rel_E_err={ea_48['max_rel_energy_error']:.2e}")
    print(f"  ppw=96, cfl=0.10: gauss_res={ea_96['max_gauss_residual']:.2e}, rel_E_err={ea_96['max_rel_energy_error']:.2e}")
    out["bw_g6_energy_audit"] = {"ppw48_cfl0.20": ea_48, "ppw96_cfl0.10": ea_96}

    print("\n=== 2B. BW-G6 1D-3V Barrier Spot-Check + 2x Resolution Convergence (alpha_bar=16, rho_D=1.5) ===")
    g6_checks = []
    for wc, ppw, cfl in [
        (0.0, 48, 0.25),
        (0.0, 96, 0.20),
        (100.0, 48, 0.25),
        (1000.0, 48, 0.25),
        (1000.0, 96, 0.20),
        (float("inf"), 48, 0.25),
    ]:
        r = run_1d3v_independent(alpha_bar=16.0, rho_D=1.5, omega_c=wc, gamma_d=0.005, ppw=ppw, cfl=cfl, n_cycles=140, meas_cycles=80)
        g6_checks.append(r)
        print(
            f"  wc={str(r['omega_c']):>6s}, ppw={ppw:2d}, cfl={cfl:.2f}: "
            f"S_O={r['S_O_avg']:6.2f}, S_X={r['S_X_avg']:5.2f}, "
            f"f1(rect/hann)={r['frac_sub_fund_rect']*100:4.1f}%/{r['frac_sub_fund_hann']*100:4.1f}%, "
            f"subCut={r['frac_sub_cutoff_rect']*100:4.1f}%, "
            f"max|dn/n0|_bar={r['max_dn_bar']:.2e}, rms_dn={r['rms_dn_bar']:.2e}, "
            f"|Ex/Ez|={r['max_Ex_over_Ez']:.2e}, g_bar={r['max_gamma_bar_mid']:5.1f}, gauss={r['max_gauss_residual']:.1e}"
        )
    out["bw_g6_spot_checks"] = g6_checks
    out["runtime_s"] = round(time.time() - t0, 2)

    (OUT_DIR / "phase2b_bw2_bw6_results.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved phase2b_bw2_bw6_results.json in {out['runtime_s']}s")


if __name__ == "__main__":
    main()
