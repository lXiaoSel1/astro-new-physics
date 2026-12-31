"""
Independent 1D+1T Yee FDTD Solver for Coupled Maxwell + Klein-Gordon Axion + Relativistic Cold Fluid.

First-principles equations in natural units (c = 1, m_a = 1, omega_a = 1, lambda_a = 2*pi):
    dB/dt    = -dE/dx
    dE/dt    = -dB/dx - alpha(x) * p / sqrt(1 + p^2) - g_eff * pi_a - J_ext(x, t)
    dp/dt    =  E - gamma_d * p
    da/dt    =  pi_a
    dpi_a/dt =  d^2 a / dx^2 - m_a^2 * a + g_eff * E

Exact continuum energy balance (when J_ext = 0):
    u_EM    = 0.5 * (E^2 + B^2)
    u_fluid = alpha(x) * (sqrt(1 + p^2) - 1)
    u_axion = 0.5 * (pi_a^2 + (da/dx)^2 + m_a^2 * a^2)
    S_EM    = E * B
    S_axion = -pi_a * (da/dx)
    d/dt (u_EM + u_fluid + u_axion) + d/dx (S_EM + S_axion) = -gamma_d * alpha(x) * p^2 / sqrt(1 + p^2)

CPU-only, max 4 threads.
"""

import os

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"

import json
import math
import time
from pathlib import Path
import numpy as np


TWO_PI = 2.0 * math.pi


def make_pml_sponge(x: np.ndarray, x_left: float, x_right: float,
                    sponge_width: float, sigma_max: float = 1.5) -> np.ndarray:
    """Smooth cubic absorbing conductivity profile sigma(x) inside boundary sponge zones."""
    sigma = np.zeros_like(x)
    xl_end = x_left + sponge_width
    mask_l = x < xl_end
    if np.any(mask_l):
        s = np.clip((xl_end - x[mask_l]) / sponge_width, 0.0, 1.0)
        sigma[mask_l] = sigma_max * (s ** 3)
    xr_start = x_right - sponge_width
    mask_r = x > xr_start
    if np.any(mask_r):
        s = np.clip((x[mask_r] - xr_start) / sponge_width, 0.0, 1.0)
        sigma[mask_r] = np.maximum(sigma[mask_r], sigma_max * (s ** 3))
    return sigma


def run_energy_conservation_test(
    nx: int = 4096,
    length: float = 32.0 * TWO_PI,
    cfl: float = 0.15,
    n_cycles: float = 10.0,
    g_eff: float = 0.2,
    amp_e: float = 1.2,
    amp_a: float = 1.5,
    alpha0: float = 2.5,
) -> dict:
    """
    Verify exact total energy conservation (E_EM + E_fluid + E_axion + E_radiated)
    in the undamped (gamma_d = 0), unforced (J_ext = 0) coupled MKG + relativistic fluid system.
    """
    dx = length / nx
    dt = cfl * dx
    x = np.linspace(0.0, length, nx, endpoint=False)
    x_mid = 0.5 * length
    m_a = 1.0

    alpha = alpha0 * np.exp(-((x - x_mid) / (4.0 * TWO_PI)) ** 2)

    w_pkt = 2.0 * TWO_PI
    E = amp_e * np.exp(-((x - (x_mid - 3.0 * TWO_PI)) / w_pkt) ** 2) * np.cos(1.5 * x)
    B = np.zeros(nx, dtype=np.float64)
    a = amp_a * np.exp(-((x - (x_mid + 3.0 * TWO_PI)) / w_pkt) ** 2) * np.cos(1.2 * x)
    p = np.zeros(nx, dtype=np.float64)
    pi_a = 1.2 * amp_a * np.exp(-((x - (x_mid + 3.0 * TWO_PI)) / w_pkt) ** 2) * np.sin(1.2 * x)

    dE_dx_0 = (np.roll(E, -1) - E) / dx
    B_half = B + 0.5 * dt * dE_dx_0
    p_half = p - 0.5 * dt * E
    lap_a_0 = (np.roll(a, -1) - 2.0 * a + np.roll(a, 1)) / (dx * dx)
    pi_half = pi_a - 0.5 * dt * (lap_a_0 - (m_a ** 2) * a + g_eff * E)

    i_L = int(0.25 * nx)
    i_R = int(0.75 * nx)

    def domain_energy(E_arr, B_prev, B_next, p_prev, p_next, a_arr, pi_prev, pi_next):
        sl = slice(i_L, i_R)
        e_em = float((0.5 * np.sum(E_arr[sl] ** 2) + 0.5 * np.sum(B_prev[sl] * B_next[sl])) * dx)
        u_fl_prev = alpha[sl] * (np.sqrt(1.0 + p_prev[sl] ** 2) - 1.0)
        u_fl_next = alpha[sl] * (np.sqrt(1.0 + p_next[sl] ** 2) - 1.0)
        e_fl = float(0.5 * np.sum(u_fl_prev + u_fl_next) * dx)
        da_edge = (np.roll(a_arr, -1)[sl] - a_arr[sl]) / dx
        e_ax = float((0.5 * np.sum(pi_prev[sl] * pi_next[sl]) + 0.5 * np.sum(da_edge ** 2) + 0.5 * (m_a ** 2) * np.sum(a_arr[sl] ** 2)) * dx)
        return e_em, e_fl, e_ax

    def flux_out_right(E_prev, E_next, B_curr, a_prev, a_next, pi_curr, idx):
        E_mid = 0.5 * (E_prev[idx] + E_next[idx])
        s_em = E_mid * B_curr[idx - 1]
        a_mid_r = 0.5 * (a_prev[idx] + a_next[idx])
        a_mid_l = 0.5 * (a_prev[idx - 1] + a_next[idx - 1])
        s_ax = -pi_curr[idx] * (a_mid_r - a_mid_l) / dx
        return float(s_em + s_ax)

    B_next = B_half - dt * (np.roll(E, -1) - E) / dx
    p_next = p_half + dt * E
    lap_a = (np.roll(a, -1) - 2.0 * a + np.roll(a, 1)) / (dx * dx)
    pi_next = pi_half + dt * (lap_a - (m_a ** 2) * a + g_eff * E)

    e0_em, e0_fl, e0_ax = domain_energy(E, B_half, B_next, p_half, p_next, a, pi_half, pi_next)
    E0_tot = e0_em + e0_fl + e0_ax

    B_curr, p_curr, pi_curr = B_next, p_next, pi_next
    n_steps = int(round(n_cycles * TWO_PI / dt))
    e_rad_cum = 0.0
    max_rel_err = 0.0

    for _ in range(n_steps):
        E_prev = E.copy()
        a_prev = a.copy()

        dB_dx = (B_curr - np.roll(B_curr, 1)) / dx
        j_pl = alpha * p_curr / np.sqrt(1.0 + p_curr ** 2)
        E = E - dt * (dB_dx + j_pl + g_eff * pi_curr)
        a = a + dt * pi_curr

        f_R = flux_out_right(E_prev, E, B_curr, a_prev, a, pi_curr, i_R)
        f_L = flux_out_right(E_prev, E, B_curr, a_prev, a, pi_curr, i_L)
        e_rad_cum += dt * (f_R - f_L)

        B_next = B_curr - dt * (np.roll(E, -1) - E) / dx
        p_next = p_curr + dt * E
        lap_a = (np.roll(a, -1) - 2.0 * a + np.roll(a, 1)) / (dx * dx)
        pi_next = pi_curr + dt * (lap_a - (m_a ** 2) * a + g_eff * E)

        e_em, e_fl, e_ax = domain_energy(E, B_curr, B_next, p_curr, p_next, a, pi_curr, pi_next)
        e_tot = e_em + e_fl + e_ax + e_rad_cum
        rel_err = abs(e_tot - E0_tot) / E0_tot
        if rel_err > max_rel_err:
            max_rel_err = rel_err

        B_curr, p_curr, pi_curr = B_next, p_next, pi_next

    return {
        "E0_tot": float(E0_tot),
        "E_final_EM": float(e_em),
        "E_final_fluid": float(e_fl),
        "E_final_axion": float(e_ax),
        "E_final_radiated": float(e_rad_cum),
        "E_final_tot": float(e_tot),
        "max_rel_energy_error": float(max_rel_err),
        "cfl": cfl,
        "nx": nx,
        "dx": dx,
        "dt": dt,
    }


def run_wkb_conversion_test(
    ppw: int = 48,
    omega_a: float = 2.0,
    g_eff: float = 0.002,
    alpha_max: float = 2.5,
    l_ramp: float = 14.0 * TWO_PI,
    n_cycles: float = 200.0,
) -> dict:
    """
    Verify dynamical Klein-Gordon axion -> EM photon linear WKB conversion efficiency:
        eta_WKB = pi * g_eff^2 * omega_a^2 * L_eff / (m_a^2 * k_a)
    Uses alpha_max < omega_a^2 (no upstream EM turning point) with adiabatic g_eff turn-on
    and separate axion/EM absorbing sponges so no boundary/turning-point interference occurs.
    """
    m_a = 1.0
    k_a = math.sqrt(omega_a ** 2 - m_a ** 2)
    v_g = k_a / omega_a

    length = 150.0 * TWO_PI
    nx = int(round(150 * ppw))
    dx = length / nx
    cfl = 0.45
    dt = cfl * dx
    x = np.linspace(0.0, length, nx, endpoint=False)

    sigma_ax = make_pml_sponge(x, 0.0, length, 18.0 * TWO_PI, sigma_max=0.4)
    sigma_em = make_pml_sponge(x, 0.0, length, 16.0 * TWO_PI, sigma_max=1.5)

    x_res = 72.0 * TWO_PI
    alpha = alpha_max / (1.0 + (alpha_max - 1.0) * np.exp((x - x_res) / l_ramp))
    taper = np.ones_like(x)
    x_tap0, x_tap1 = 115.0 * TWO_PI, 126.0 * TWO_PI
    mt = (x >= x_tap0) & (x <= x_tap1)
    taper[mt] = 0.5 * (1.0 + np.cos(math.pi * (x[mt] - x_tap0) / (x_tap1 - x_tap0)))
    taper[x > x_tap1] = 0.0
    alpha *= taper
    L_eff = (alpha_max / (alpha_max - 1.0)) * l_ramp

    g_prof = g_eff * 0.5 * (1.0 + np.tanh((x - 32.0 * TWO_PI) / (4.0 * TWO_PI))) * taper

    eta_wkb = math.pi * (g_eff ** 2) * (omega_a ** 2) * L_eff / ((m_a ** 2) * k_a)

    x_ant = 22.0 * TWO_PI
    w_ant = 0.25 * TWO_PI
    src_ax = np.exp(-((x - x_ant) / w_ant) ** 2)
    src_ax /= np.sum(src_ax) * dx

    E = np.zeros(nx, dtype=np.float64)
    B = np.zeros(nx, dtype=np.float64)
    p = np.zeros(nx, dtype=np.float64)
    a = np.zeros(nx, dtype=np.float64)
    pi_a = np.zeros(nx, dtype=np.float64)

    i_p1 = int(round(27.0 * TWO_PI / dx))
    i_p2 = int(round(129.0 * TWO_PI / dx))

    n_steps = int(round(n_cycles * TWO_PI / dt))
    t_avg_start = (n_cycles - 25.0) * TWO_PI
    s_ax_sum = 0.0
    s_em_sum = 0.0
    n_avg = 0

    sig_B = np.roll(sigma_em, -1)
    ce1 = (1.0 - 0.5 * dt * sigma_em) / (1.0 + 0.5 * dt * sigma_em)
    ce2 = dt / (1.0 + 0.5 * dt * sigma_em)
    cb1 = (1.0 - 0.5 * dt * sig_B) / (1.0 + 0.5 * dt * sig_B)
    cb2 = dt / (1.0 + 0.5 * dt * sig_B)
    ca1 = (1.0 - 0.5 * dt * sigma_ax) / (1.0 + 0.5 * dt * sigma_ax)
    ca2 = dt / (1.0 + 0.5 * dt * sigma_ax)

    for step in range(n_steps):
        t_mid = (step + 0.5) * dt
        ramp = 1.0 - math.exp(-((t_mid / (5.0 * TWO_PI)) ** 2))
        drive_ax = ramp * math.sin(omega_a * t_mid)

        dE_dx = (np.roll(E, -1) - E) / dx
        B = cb1 * B - cb2 * dE_dx
        p = p + dt * E
        lap_a = (np.roll(a, -1) - 2.0 * a + np.roll(a, 1)) / (dx * dx)
        pi_a = ca1 * pi_a + ca2 * (lap_a - (m_a ** 2) * a + g_prof * E + src_ax * drive_ax)

        dB_dx = (B - np.roll(B, 1)) / dx
        j_pl = alpha * p / np.sqrt(1.0 + p ** 2)
        E = ce1 * E - ce2 * (dB_dx + j_pl + g_prof * pi_a)
        a = a + dt * pi_a

        if step * dt >= t_avg_start:
            da_dx_p1 = (a[i_p1 + 1] - a[i_p1 - 1]) / (2.0 * dx)
            s_ax_sum += float(-pi_a[i_p1] * da_dx_p1)
            s_em_sum += float(E[i_p2] * 0.5 * (B[i_p2] + B[i_p2 - 1]))
            n_avg += 1

    s_ax_in = s_ax_sum / max(1, n_avg)
    s_em_out = s_em_sum / max(1, n_avg)
    eta_fdtd = s_em_out / s_ax_in if s_ax_in != 0 else float("nan")
    rel_diff = abs(eta_fdtd - eta_wkb) / eta_wkb

    return {
        "omega_a": omega_a,
        "k_a": k_a,
        "v_g": v_g,
        "g_eff": g_eff,
        "L_eff": L_eff,
        "S_axion_in": float(s_ax_in),
        "S_EM_out": float(s_em_out),
        "eta_FDTD": float(eta_fdtd),
        "eta_WKB": float(eta_wkb),
        "rel_error": float(rel_diff),
        "ppw": ppw,
    }


def spectral_breakdown(signal: np.ndarray, dt: float, omega_a: float = 1.0, band_half_width: float = 0.05) -> dict:
    """Hann-windowed power spectrum breakdown matching Codex Section 4.4."""
    n = len(signal)
    win = np.hanning(n)
    sig_w = (signal - np.mean(signal)) * win
    spec = np.fft.rfft(sig_w)
    pwr = np.abs(spec) ** 2
    freqs = 2.0 * math.pi * np.fft.rfftfreq(n, d=dt)

    p_tot = float(np.sum(pwr))
    if p_tot <= 0.0:
        return {"p_total": 0.0, "harm_fracs_005": {}, "f_odd_135": 0.0, "f_harm_1to5": 0.0, "f_cont": 0.0, "bands_wide": {}}

    harm_fracs = {}
    for k in range(1, 6):
        mask = np.abs(freqs - k * omega_a) <= band_half_width
        harm_fracs[k] = float(np.sum(pwr[mask]) / p_tot)

    f_odd_135 = harm_fracs[1] + harm_fracs[3] + harm_fracs[5]
    f_harm_1to5 = sum(harm_fracs.values())
    f_cont = 1.0 - f_harm_1to5

    bands_wide = {
        "sub_0.5": float(np.sum(pwr[freqs < 0.5]) / p_tot),
        "1ma": float(np.sum(pwr[(freqs >= 0.5) & (freqs < 1.5)]) / p_tot),
        "2ma": float(np.sum(pwr[(freqs >= 1.5) & (freqs < 2.5)]) / p_tot),
        "3ma": float(np.sum(pwr[(freqs >= 2.5) & (freqs < 3.5)]) / p_tot),
        "4ma": float(np.sum(pwr[(freqs >= 3.5) & (freqs < 4.5)]) / p_tot),
        "5ma_plus": float(np.sum(pwr[freqs >= 4.5]) / p_tot),
    }

    return {
        "p_total": p_tot,
        "harm_fracs_005": harm_fracs,
        "f_odd_135": f_odd_135,
        "f_harm_1to5": f_harm_1to5,
        "f_cont": f_cont,
        "bands_wide": bands_wide,
    }


def run_dipole_convergence_case(
    ppw: int,
    gamma_d: float = 0.0,
    n_cycles: float = 80.0,
    avg_cycles: float = 20.0,
    alpha_max: float = 125.0,
    d_over_alpha: float = 1.0,
    inner_bc: str = "reflecting",
) -> dict:
    """
    Independent reproduction of the 1D dipole magnetosphere benchmark:
      - alpha(r) = alpha_max * (r_in / r)^3 for r >= r_in, with r_in = 3.75*lambda_a, r_res = 18.75*lambda_a
      - Fixed drive J_drive(r, t) = D(r) * sin(t), D(r) = d_over_alpha * alpha(r)
      - Physical box L_box = 64 * lambda_a (nx = 64 * ppw -> 2048, 4096, 6144, 8192 for ppw = 32, 64, 96, 128)
      - Supports inner_bc="reflecting" (E[0]=0, conducting crust at r_in) or "open" (left vacuum absorber).
    """
    r_res_minus_in = 15.0 * TWO_PI
    ratio = alpha_max ** (1.0 / 3.0)
    r_in = r_res_minus_in / (ratio - 1.0)
    r_res = ratio * r_in
    L_p = r_res / 3.0

    length = 64.0 * TWO_PI
    nx = int(64 * ppw)
    dx = length / nx
    cfl = 0.5
    dt = cfl * dx
    x = np.linspace(0.0, length, nx, endpoint=False)

    sigma = np.zeros_like(x)
    w_right = 8.0 * TWO_PI
    m_r = x > (length - w_right)
    sigma[m_r] = 1.5 * ((x[m_r] - (length - w_right)) / w_right) ** 3

    if inner_bc == "reflecting":
        # r = r_in + x directly, E[0] = 0 conducting stellar crust!
        r = r_in + x
        alpha_raw = alpha_max * (r_in / r) ** 3
        win_l = np.ones_like(x)
    else:
        x_in = 6.0 * TWO_PI
        w_left = 5.0 * TWO_PI
        m_l = x < w_left
        sigma[m_l] = np.maximum(sigma[m_l], 1.5 * ((w_left - x[m_l]) / w_left) ** 3)
        r_eff = np.maximum(r_in, r_in + (x - x_in))
        alpha_raw = alpha_max * (r_in / r_eff) ** 3
        win_l = np.ones_like(x)
        m_wl = (x >= 5.2 * TWO_PI) & (x < x_in)
        win_l[m_wl] = 0.5 * (1.0 - np.cos(math.pi * (x[m_wl] - 5.2 * TWO_PI) / (0.8 * TWO_PI)))
        win_l[x < 5.2 * TWO_PI] = 0.0

    win_r = np.ones_like(x)
    x_tap0, x_tap1 = 50.0 * TWO_PI, 55.0 * TWO_PI
    m_wr = (x >= x_tap0) & (x <= x_tap1)
    win_r[m_wr] = 0.5 * (1.0 + np.cos(math.pi * (x[m_wr] - x_tap0) / (x_tap1 - x_tap0)))
    win_r[x > x_tap1] = 0.0

    alpha_prof = alpha_raw * win_l * win_r
    D_prof = d_over_alpha * alpha_prof

    s_wkb = 0.5 * math.pi * L_p * ((d_over_alpha * 1.0) ** 2)

    E = np.zeros(nx, dtype=np.float64)
    B = np.zeros(nx, dtype=np.float64)
    p = np.zeros(nx, dtype=np.float64)

    i_probe = int(round(48.0 * TWO_PI / dx))
    n_steps = int(round(n_cycles * TWO_PI / dt))
    t_avg_start = (n_cycles - avg_cycles) * TWO_PI

    e_probe_ts = []
    s_sum = 0.0
    n_avg = 0

    c_p1 = (1.0 - 0.5 * dt * gamma_d) / (1.0 + 0.5 * dt * gamma_d)
    c_p2 = dt / (1.0 + 0.5 * dt * gamma_d)
    sig_B = np.roll(sigma, -1)
    c_b1 = (1.0 - 0.5 * dt * sig_B) / (1.0 + 0.5 * dt * sig_B)
    c_b2 = dt / (1.0 + 0.5 * dt * sig_B)
    c_e1 = (1.0 - 0.5 * dt * sigma) / (1.0 + 0.5 * dt * sigma)
    c_e2 = dt / (1.0 + 0.5 * dt * sigma)

    for step in range(n_steps):
        t_mid = (step + 0.5) * dt
        ramp = 1.0 - math.exp(-((t_mid / (3.0 * TWO_PI)) ** 2))
        j_drive = ramp * D_prof * math.sin(t_mid)

        dE_dx = (np.roll(E, -1) - E) / dx
        B = c_b1 * B - c_b2 * dE_dx
        p = c_p1 * p + c_p2 * E

        dB_dx = (B - np.roll(B, 1)) / dx
        j_pl = alpha_prof * p / np.sqrt(1.0 + p ** 2)
        E = c_e1 * E - c_e2 * (dB_dx + j_pl + j_drive)
        if inner_bc == "reflecting":
            E[0] = 0.0

        if step * dt >= t_avg_start:
            s_inst = E[i_probe] * 0.5 * (B[i_probe] + B[i_probe - 1])
            s_sum += float(s_inst)
            e_probe_ts.append(float(E[i_probe]))
            n_avg += 1

    s_vac = s_sum / max(1, n_avg)
    spec = spectral_breakdown(np.array(e_probe_ts), dt, omega_a=1.0, band_half_width=0.05)

    return {
        "inner_bc": inner_bc,
        "ppw": ppw,
        "nx": nx,
        "gamma_d": gamma_d,
        "n_cycles": n_cycles,
        "avg_cycles": avg_cycles,
        "S_vac": float(s_vac),
        "S_WKB": float(s_wkb),
        "enhancement": float(s_vac / s_wkb),
        "f_cont": float(spec["f_cont"]),
        "f_odd_135": float(spec["f_odd_135"]),
        "f_harm_1to5": float(spec["f_harm_1to5"]),
        "harm_fracs_005": spec["harm_fracs_005"],
    }


def run_barrier_tunneling_case(
    e_inc: float,
    alpha_bar: float = 16.0,
    w_bar_lambda: float = 4.0,
    ppw: int = 64,
    n_cycles: float = 70.0,
    avg_cycles: float = 20.0,
    gamma_d: float = 0.0,
) -> dict:
    """Compact-support barrier tunneling test at alpha_bar = 16 (omega_p,bar = 4 m_a)."""
    length = 42.0 * TWO_PI
    nx = int(round(42 * ppw))
    dx = length / nx
    cfl = 0.45
    dt = cfl * dx
    x = np.linspace(0.0, length, nx, endpoint=False)

    sigma = make_pml_sponge(x, 0.0, length, 8.0 * TWO_PI, sigma_max=1.5)

    x_b0 = 18.0 * TWO_PI
    x_b1 = (18.0 + w_bar_lambda) * TWO_PI
    ramp_w = 1.0 * TWO_PI
    alpha = np.zeros_like(x)
    m_mid = (x >= x_b0 + ramp_w) & (x <= x_b1 - ramp_w)
    alpha[m_mid] = alpha_bar
    m_up = (x > x_b0) & (x < x_b0 + ramp_w)
    alpha[m_up] = alpha_bar * (np.sin(0.5 * math.pi * (x[m_up] - x_b0) / ramp_w) ** 2)
    m_dn = (x > x_b1 - ramp_w) & (x < x_b1)
    alpha[m_dn] = alpha_bar * (np.cos(0.5 * math.pi * (x[m_dn] - (x_b1 - ramp_w)) / ramp_w) ** 2)

    x_s0, x_s1 = 11.0 * TWO_PI, 11.5 * TWO_PI
    src = np.zeros_like(x)
    m_s = (x > x_s0) & (x < x_s1)
    src[m_s] = np.sin(math.pi * (x[m_s] - x_s0) / (x_s1 - x_s0)) ** 2
    form_factor = abs(np.sum(src[m_s] * np.exp(1j * x[m_s])) * dx)
    src *= (-2.0 * e_inc) / form_factor

    assert np.all(src[x >= 12.0 * TWO_PI] == 0.0), "Drive must have compact support strictly left of barrier!"

    E = np.zeros(nx, dtype=np.float64)
    B = np.zeros(nx, dtype=np.float64)
    p = np.zeros(nx, dtype=np.float64)

    i_trans = int(round(28.0 * TWO_PI / dx))
    n_steps = int(round(n_cycles * TWO_PI / dt))
    t_avg_start = (n_cycles - avg_cycles) * TWO_PI

    c_p1 = (1.0 - 0.5 * dt * gamma_d) / (1.0 + 0.5 * dt * gamma_d)
    c_p2 = dt / (1.0 + 0.5 * dt * gamma_d)
    sig_B = np.roll(sigma, -1)
    c_b1 = (1.0 - 0.5 * dt * sig_B) / (1.0 + 0.5 * dt * sig_B)
    c_b2 = dt / (1.0 + 0.5 * dt * sig_B)
    c_e1 = (1.0 - 0.5 * dt * sigma) / (1.0 + 0.5 * dt * sigma)
    c_e2 = dt / (1.0 + 0.5 * dt * sigma)

    e_trans_ts = []
    s_trans_sum = 0.0
    n_avg = 0
    max_gamma_bar = 1.0

    for step in range(n_steps):
        t_mid = (step + 0.5) * dt
        ramp = 1.0 - math.exp(-((t_mid / (3.0 * TWO_PI)) ** 2))
        j_drive = ramp * src * math.sin(t_mid)

        dE_dx = (np.roll(E, -1) - E) / dx
        B = c_b1 * B - c_b2 * dE_dx
        p = c_p1 * p + c_p2 * E

        dB_dx = (B - np.roll(B, 1)) / dx
        j_pl = alpha * p / np.sqrt(1.0 + p ** 2)
        E = c_e1 * E - c_e2 * (dB_dx + j_pl + j_drive)

        if step * dt >= t_avg_start:
            s_inst = E[i_trans] * 0.5 * (B[i_trans] + B[i_trans - 1])
            s_trans_sum += float(s_inst)
            e_trans_ts.append(float(E[i_trans]))
            n_avg += 1
            if np.any(m_mid):
                g_now = float(np.max(np.sqrt(1.0 + p[m_mid] ** 2)))
                if g_now > max_gamma_bar:
                    max_gamma_bar = g_now

    s_trans = s_trans_sum / max(1, n_avg)
    s_inc_theory = 0.5 * (e_inc ** 2)
    trans_eff = s_trans / s_inc_theory if s_inc_theory > 0 else 0.0
    spec = spectral_breakdown(np.array(e_trans_ts), dt, omega_a=1.0, band_half_width=0.05)

    bw = spec["bands_wide"]
    flux_resolved = {k: float(s_trans * v) for k, v in bw.items()}

    return {
        "E_inc": float(e_inc),
        "alpha_bar": float(alpha_bar),
        "omega_p_bar": float(math.sqrt(alpha_bar)),
        "w_bar_lambda": float(w_bar_lambda),
        "S_inc_theory": float(s_inc_theory),
        "S_trans": float(s_trans),
        "transmission_coeff": float(trans_eff),
        "max_gamma_barrier": float(max_gamma_bar),
        "bands_wide_frac": bw,
        "flux_resolved": flux_resolved,
    }


def main():
    t0 = time.time()
    out_dir = Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-1\bwild_verifier")
    out_dir.mkdir(parents=True, exist_ok=True)

    print("1. Running energy conservation test (undamped coupled MKG + relativistic fluid)...")
    res_energy = run_energy_conservation_test()
    print(f"   max_rel_energy_error = {res_energy['max_rel_energy_error']:.3e}")

    print("2. Running dynamical KG axion linear WKB verification...")
    res_wkb_list = [
        run_wkb_conversion_test(ppw=48, omega_a=1.8, g_eff=0.002, alpha_max=2.2, l_ramp=14.0 * TWO_PI, n_cycles=200.0),
        run_wkb_conversion_test(ppw=48, omega_a=2.0, g_eff=0.002, alpha_max=2.5, l_ramp=14.0 * TWO_PI, n_cycles=200.0),
    ]
    for rw in res_wkb_list:
        print(f"   omega_a={rw['omega_a']}: eta_FDTD={rw['eta_FDTD']:.6e}, eta_WKB={rw['eta_WKB']:.6e}, rel_err={rw['rel_error']*100:.3f}%")

    print("3. Running linear Airy-WKB dipole calibration (D/alpha = 1e-3, gamma_d = 0, open inner)...")
    res_dipole_lin = run_dipole_convergence_case(ppw=64, gamma_d=0.0, n_cycles=70.0, avg_cycles=20.0, alpha_max=125.0, d_over_alpha=1e-3, inner_bc="open")
    print(f"   S_vac={res_dipole_lin['S_vac']:.6e}, S_WKB={res_dipole_lin['S_WKB']:.6e}, ratio={res_dipole_lin['enhancement']:.4f}")

    print("4. Running nonlinear dipole convergence suite (alpha_max=125, D/alpha=1, ppw=32,64,96,128)...")
    conv_results = []
    for bc in ["reflecting", "open"]:
        print(f"   --- inner_bc = {bc} ---")
        for ppw in [32, 64, 96, 128]:
            r = run_dipole_convergence_case(ppw=ppw, gamma_d=0.0, n_cycles=80.0, avg_cycles=20.0, inner_bc=bc)
            conv_results.append(r)
            print(f"   [gamma=0, 60-80 cyc] ppw={ppw:3d}: enh={r['enhancement']:7.2f}x, f_cont={r['f_cont']*100:6.2f}%, f_odd135={r['f_odd_135']*100:6.2f}%")
        r96_shift = run_dipole_convergence_case(ppw=96, gamma_d=0.0, n_cycles=100.0, avg_cycles=20.0, inner_bc=bc)
        conv_results.append(r96_shift)
        print(f"   [gamma=0, 80-100 cyc] ppw= 96: enh={r96_shift['enhancement']:7.2f}x, f_cont={r96_shift['f_cont']*100:6.2f}%, f_odd135={r96_shift['f_odd_135']*100:6.2f}%")
        for gd in [2e-3, 1e-2]:
            for ppw in [32, 64, 96, 128]:
                r = run_dipole_convergence_case(ppw=ppw, gamma_d=gd, n_cycles=120.0, avg_cycles=60.0, inner_bc=bc)
                conv_results.append(r)
                print(f"   [gamma={gd:.0e}, 60-120 cyc] ppw={ppw:3d}: enh={r['enhancement']:7.2f}x, f_cont={r['f_cont']*100:6.2f}%, f_odd135={r['f_odd_135']*100:6.2f}%")

    print("5. Running compact-support barrier tunneling at alpha_bar=16 (omega_p=4 m_a)...")
    barrier_results = []
    cal = run_barrier_tunneling_case(e_inc=1.0, alpha_bar=0.0, w_bar_lambda=4.0, ppw=64, n_cycles=50.0, avg_cycles=15.0)
    print(f"   Vacuum calibration (alpha_bar=0, E_inc=1.0): T = {cal['transmission_coeff']:.5f}")
    for e_inc in [0.5, 2.0, 5.0, 10.0, 14.0, 16.0, 22.0, 30.0]:
        rb = run_barrier_tunneling_case(e_inc=e_inc, alpha_bar=16.0, w_bar_lambda=4.0, ppw=64, n_cycles=70.0, avg_cycles=20.0)
        barrier_results.append(rb)
        fr = rb["flux_resolved"]
        print(
            f"   E_inc={e_inc:4.1f}, max_gamma={rb['max_gamma_barrier']:6.2f}: "
            f"T={rb['transmission_coeff']:.3e}, S_tr={rb['S_trans']:.3e} | "
            f"1ma={fr['1ma']:.2e}, 2ma={fr['2ma']:.2e}, 3ma={fr['3ma']:.2e}, 5ma+={fr['5ma_plus']:.2e}"
        )

    all_results = {
        "energy_conservation": res_energy,
        "linear_wkb_kg": res_wkb_list,
        "linear_dipole_airy_wkb": res_dipole_lin,
        "dipole_convergence_suite": conv_results,
        "barrier_vacuum_calibration": cal,
        "barrier_alpha16_suite": barrier_results,
        "runtime_sec": float(time.time() - t0),
    }
    (out_dir / "independent_mkg_results.json").write_text(json.dumps(all_results, indent=2), encoding="utf-8")
    print(f"Saved JSON in {all_results['runtime_sec']:.1f}s")


if __name__ == "__main__":
    main()
