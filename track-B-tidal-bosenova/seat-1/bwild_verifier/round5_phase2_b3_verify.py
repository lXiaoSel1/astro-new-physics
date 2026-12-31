"""Round 5 Phase 2: Independent verification of Seat B3 (round5_plasma_closure.py).

Strict independent implementation using Seat A1's mask-free conservative-(N*p)
Rusanov + Yee Maxwell + dynamical Klein-Gordon solver (CPU-only, <= 2 threads).
Verifies B3's Upgrades 1, 3, 4, 5 and audits B3's code/JSON/report consistency.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "2"

import json
import math
import re
import time
import numpy as np

LAM = 2.0 * math.pi
N_FLOOR = 1.0e-12

B3_PY = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-3\round5_plasma_closure.py"
B3_JSON = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-3\round5_plasma_results.json"
B3_MD = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-3\round5_plasma_report.md"
OUT_JSON = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-1\bwild_verifier\round5_phase2_b3_results.json"


def c2_bump(x: np.ndarray, a: float, b: float, w: float) -> np.ndarray:
    out = np.zeros_like(x, dtype=np.float64)
    m_up = (x > a) & (x < a + w)
    out[m_up] = 0.5 * (1.0 - np.cos(math.pi * (x[m_up] - a) / w))
    out[(x >= a + w) & (x <= b - w)] = 1.0
    m_dn = (x > b - w) & (x < b)
    out[m_dn] = 0.5 * (1.0 + np.cos(math.pi * (x[m_dn] - (b - w)) / w))
    return out


def make_compact_barrier(xi: np.ndarray, alpha_bar: float):
    w_bar = np.ones_like(xi, dtype=np.float64)
    t0, t1 = 25.0 * LAM, 29.0 * LAM
    m = (xi > t0) & (xi < t1)
    w_bar[m] = 0.5 * (1.0 + np.cos(math.pi * (xi[m] - t0) / (t1 - t0)))
    w_bar[xi >= t1] = 0.0
    n0 = alpha_bar * w_bar
    w_src = c2_bump(xi, 12.0 * LAM, 20.0 * LAM, 2.0 * LAM)
    return n0, w_src


def signed_poynting_spectrum(E_hist: np.ndarray, B_hist: np.ndarray, meas_cycles: float, omega_cut: float, sign: float = -1.0):
    M = len(E_hist)
    win = 0.5 * (1.0 - np.cos(2.0 * math.pi * np.arange(M) / (M - 1)))
    W2 = float(np.sum(win * win))
    Ew = np.fft.rfft(E_hist * win)
    Bw = np.fft.rfft(B_hist * win)
    ck = np.full(len(Ew), 2.0, dtype=np.float64)
    ck[0] = 1.0
    if M % 2 == 0:
        ck[-1] = 1.0
    P_net = sign * (ck / (M * W2)) * np.real(Ew * np.conj(Bw))
    freqs = np.arange(len(P_net), dtype=np.float64) / float(meas_cycles)

    S_direct_hann = float(sign * np.sum(E_hist * B_hist * win * win) / W2)
    P_tot = float(np.sum(P_net))
    parseval_rel = abs(P_tot - S_direct_hann) / max(abs(S_direct_hann), 1.0e-300)
    denom = P_tot if abs(P_tot) > 1.0e-300 else 1.0e-300

    return {
        "S_direct_mean": float(sign * np.mean(E_hist * B_hist)),
        "S_direct_hann": S_direct_hann,
        "P_net_total": P_tot,
        "parseval_rel_err": parseval_rel,
        "frac_narrow_0.95_1.05": float(np.sum(P_net[(freqs >= 0.95) & (freqs <= 1.05)]) / denom),
        "frac_broad_0.50_1.50": float(np.sum(P_net[(freqs >= 0.50) & (freqs <= 1.50)]) / denom),
        "frac_sub_0.50_wcut": float(np.sum(P_net[(freqs >= 0.50) & (freqs < omega_cut)]) / denom),
        "frac_sub_0.05_wcut": float(np.sum(P_net[(freqs > 0.05) & (freqs < omega_cut)]) / denom),
        "frac_over_wcut": float(np.sum(P_net[freqs >= omega_cut]) / denom),
    }


def run_independent_solver(
    mode: str,
    alpha_bar: float,
    rho_D: float,
    omega_c: float,
    gamma_d: float,
    ppw: int,
    cfl: float = 0.25,
    n_cycles: int = 140,
    meas_cycles: int = None,
    ramp_cycles: float = 15.0,
    probe_lams=(22.5, 24.5, 44.0),
    hyst_schedule=None,
    audit_energy: bool = False,
):
    t0_wall = time.time()
    L_box_lam = 64.0
    dx = LAM / ppw
    Nx = int(round(L_box_lam * ppw))
    xi = np.arange(Nx, dtype=np.float64) * dx
    xi_B = (np.arange(Nx - 1, dtype=np.float64) + 0.5) * dx
    inv_dx = 1.0 / dx
    inv_dx2 = inv_dx * inv_dx

    use_kg = mode in ("sc_kg_frozen", "sc_kg_mobile")
    use_mobile = mode in ("sc_kg_mobile", "driven_mobile") and (not math.isinf(omega_c))
    use_driven = mode in ("driven_frozen", "driven_mobile")

    N0, W_src = make_compact_barrier(xi, alpha_bar)
    kb = 0.05 * math.sqrt(alpha_bar)
    kappa = kb * W_src if use_kg else np.zeros_like(xi)
    D_unit = alpha_bar * W_src if use_driven else np.zeros_like(xi)

    m_bar = (xi >= 20.05 * LAM) & (xi <= 25.0 * LAM)
    assert float(np.max(np.abs(kappa[m_bar]))) == 0.0
    assert float(np.max(np.abs(D_unit[m_bar]))) == 0.0

    kappa_max = float(np.max(np.abs(kappa)))
    steps_per_cycle = max(24, int(math.ceil(LAM / (cfl * dx))))
    dt = LAM / steps_per_cycle
    w_max_sq = 4.0 * inv_dx2 + max(alpha_bar, 1.0) + kappa_max * kappa_max + 2.0 * kappa_max
    dt_max = 2.0 / math.sqrt(w_max_sq)
    if dt >= 0.80 * dt_max:
        steps_per_cycle = int(math.ceil(LAM / (0.70 * dt_max)))
        dt = LAM / steps_per_cycle

    # Cubic absorbing sponges on [0, 8 lam] and [56, 64 lam]
    sp_w = 8.0 * LAM
    L_box = Nx * dx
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
    gd_eff = gamma_d + sigma_E
    d_half_mob = np.exp(-0.5 * dt * gd_eff)
    cp_a_frz = (1.0 - 0.5 * dt * gamma_d) / (1.0 + 0.5 * dt * gamma_d)
    cp_b_frz = dt / (1.0 + 0.5 * dt * gamma_d)

    iL = int(math.ceil(xi_spL / dx)) + 2
    iR = int(math.floor(xi_spR / dx)) - 2
    probe_idx = [int(np.argmin(np.abs(xi - pl * LAM))) for pl in probe_lams]
    i_b0 = int(np.argmin(np.abs(xi - 20.2 * LAM)))
    i_b1 = int(np.argmin(np.abs(xi - 24.8 * LAM)))
    i_core0 = int(np.argmin(np.abs(xi - 12.0 * LAM)))
    i_core1 = int(np.argmin(np.abs(xi - 25.0 * LAM)))

    Ez = np.zeros(Nx, dtype=np.float64)
    Ey = np.zeros(Nx, dtype=np.float64)
    By = np.zeros(Nx - 1, dtype=np.float64)
    Bz = np.zeros(Nx - 1, dtype=np.float64)
    Ex_f = np.zeros(Nx - 1, dtype=np.float64)

    N = N0.copy()
    px = np.zeros(Nx, dtype=np.float64)
    py = np.zeros(Nx, dtype=np.float64)
    pz = np.zeros(Nx, dtype=np.float64)
    Mx = np.zeros(Nx, dtype=np.float64)
    My = np.zeros(Nx, dtype=np.float64)
    Mz = np.zeros(Nx, dtype=np.float64)

    a = np.zeros(Nx, dtype=np.float64)
    pi = np.zeros(Nx, dtype=np.float64)
    E_init = 0.0
    if use_kg:
        a0_init = (rho_D * alpha_bar) / kb
        a = a0_init * W_src
        lap_a0 = np.zeros(Nx, dtype=np.float64)
        lap_a0[1:-1] = (a[2:] - 2.0 * a[1:-1] + a[:-2]) * inv_dx2
        pi = -0.5 * dt * (lap_a0 - a)
        grad_a0 = (a[1:] - a[:-1]) * inv_dx
        E_init = float(
            0.5 * np.sum(a[iL:iR] ** 2) * dx
            + 0.5 * (0.5 * grad_a0[iL - 1] ** 2 + np.sum(grad_a0[iL:iR - 1] ** 2) + 0.5 * grad_a0[iR - 1] ** 2) * dx
        )

    if hyst_schedule is not None:
        total_cycles = sum(seg[2] for seg in hyst_schedule)
        n_steps = total_cycles * steps_per_cycle
        meas_cycles_eff = total_cycles
        meas_start = 0
        rho_per_step = np.empty(n_steps, dtype=np.float64)
        cur = 0
        for r0, r1, ncyc, _ in hyst_schedule:
            ns = ncyc * steps_per_cycle
            if r0 == r1:
                rho_per_step[cur:cur + ns] = r0
            else:
                rho_per_step[cur:cur + ns] = r0 + (r1 - r0) * ((np.arange(ns) + 0.5) / ns)
            cur += ns
    else:
        if meas_cycles is None:
            meas_cycles = n_cycles if use_kg else min(80, n_cycles)
        n_steps = n_cycles * steps_per_cycle
        meas_cycles_eff = meas_cycles
        meas_start = (n_cycles - meas_cycles) * steps_per_cycle
        rho_per_step = None

    n_meas = n_steps - meas_start
    n_probes = len(probe_lams)
    Ez_p = np.empty((n_probes, n_meas), dtype=np.float64)
    By_p = np.empty((n_probes, n_meas), dtype=np.float64)
    Ey_p = np.empty((n_probes, n_meas), dtype=np.float64)
    Bz_p = np.empty((n_probes, n_meas), dtype=np.float64)

    # Scratch arrays for mobile advection & Boris
    if use_mobile:
        vx_prev = np.zeros(Nx, dtype=np.float64)
        N_new = np.empty(Nx, dtype=np.float64)
        F_N = np.zeros(Nx - 1, dtype=np.float64)
        F_Mx = np.zeros(Nx - 1, dtype=np.float64)
        F_My = np.zeros(Nx - 1, dtype=np.float64)
        F_Mz = np.zeros(Nx - 1, dtype=np.float64)
        Ex_c = np.zeros(Nx, dtype=np.float64)
        By_c = np.zeros(Nx, dtype=np.float64)
        Bz_c = np.zeros(Nx, dtype=np.float64)
        By_tn = np.empty(Nx - 1, dtype=np.float64)
        Bz_tn = np.empty(Nx - 1, dtype=np.float64)
    else:
        By_tn = np.empty(Nx - 1, dtype=np.float64)

    By_old = np.empty(Nx - 1, dtype=np.float64)
    Bz_old = np.empty(Nx - 1, dtype=np.float64) if use_mobile else None
    Ez_old = np.empty(Nx, dtype=np.float64)
    Ey_old = np.empty(Nx, dtype=np.float64) if use_mobile else None
    lap_a = np.zeros(Nx, dtype=np.float64)

    tau_ramp = ramp_cycles * LAM
    int_S_EM_out = 0.0
    int_S_EM_R = 0.0
    int_S_ax_out = 0.0
    max_dn_bar = 0.0
    max_gauss_res = 0.0
    max_N_zeroed_p = 0.0

    for n in range(n_steps):
        tau_half = (n + 0.5) * dt
        np.copyto(By_old, By)
        By[:] = cB_a * By + cB_b * inv_dx * (Ez[1:] - Ez[:-1])
        np.add(By_old, By, out=By_tn)
        By_tn *= 0.5

        if use_mobile:
            np.copyto(Bz_old, Bz)
            Bz[:] = cB_a * Bz - cB_b * inv_dx * (Ey[1:] - Ey[:-1])
            np.add(Bz_old, Bz, out=Bz_tn)
            Bz_tn *= 0.5

        if n >= meas_start:
            im = n - meas_start
            for kp, ip in enumerate(probe_idx):
                Ez_p[kp, im] = Ez[ip]
                By_p[kp, im] = 0.5 * (By_tn[ip - 1] + By_tn[ip])
                if use_mobile:
                    Ey_p[kp, im] = Ey[ip]
                    Bz_p[kp, im] = 0.5 * (Bz_tn[ip - 1] + Bz_tn[ip])

        if use_mobile:
            # Conservative mask-free Rusanov advection on (N, Mx, My, Mz)
            inv_gam_prev = 1.0 / np.sqrt(1.0 + px * px + py * py + pz * pz)
            vx_prev[:] = px * inv_gam_prev
            s_max = np.maximum(np.abs(vx_prev[:-1]), np.abs(vx_prev[1:]))

            F_N[:] = 0.5 * (N[:-1] * vx_prev[:-1] + N[1:] * vx_prev[1:]) - 0.5 * s_max * (N[1:] - N[:-1])
            F_Mx[:] = 0.5 * (Mx[:-1] * vx_prev[:-1] + Mx[1:] * vx_prev[1:]) - 0.5 * s_max * (Mx[1:] - Mx[:-1])
            F_My[:] = 0.5 * (My[:-1] * vx_prev[:-1] + My[1:] * vx_prev[1:]) - 0.5 * s_max * (My[1:] - My[:-1])
            F_Mz[:] = 0.5 * (Mz[:-1] * vx_prev[:-1] + Mz[1:] * vx_prev[1:]) - 0.5 * s_max * (Mz[1:] - Mz[:-1])
            m_sp_f = (xi_B < xi_spL) | (xi_B > xi_spR)
            F_N[m_sp_f] = 0.0
            F_Mx[m_sp_f] = 0.0
            F_My[m_sp_f] = 0.0
            F_Mz[m_sp_f] = 0.0

            N_new[:] = N
            N_new[1:-1] -= dt * inv_dx * (F_N[1:] - F_N[:-1])
            N_new[0] = N0[0]
            N_new[-1] = N0[-1]
            np.maximum(N_new, 0.0, out=N_new)

            Ex_f_new = Ex_f + dt * F_N
            Ex_f_new[0] = 0.0
            Ex_f_new[-1] = 0.0

            Mx_adv = Mx.copy()
            My_adv = My.copy()
            Mz_adv = Mz.copy()
            Mx_adv[1:-1] -= dt * inv_dx * (F_Mx[1:] - F_Mx[:-1])
            My_adv[1:-1] -= dt * inv_dx * (F_My[1:] - F_My[:-1])
            Mz_adv[1:-1] -= dt * inv_dx * (F_Mz[1:] - F_Mz[:-1])

            active = N_new > N_FLOOR
            inact = ~active
            if np.any(inact):
                max_N_zeroed_p = max(max_N_zeroed_p, float(np.max(N_new[inact])))

            px_s = np.zeros(Nx, dtype=np.float64)
            py_s = np.zeros(Nx, dtype=np.float64)
            pz_s = np.zeros(Nx, dtype=np.float64)
            px_s[active] = Mx_adv[active] / N_new[active]
            py_s[active] = My_adv[active] / N_new[active]
            pz_s[active] = Mz_adv[active] / N_new[active]

            # Exact time-centered fields for Boris pusher (q = -1, m = 1)
            Ex_c[1:-1] = 0.5 * (Ex_f[:-1] + Ex_f[1:])
            By_c[1:-1] = 0.5 * (By_tn[:-1] + By_tn[1:])
            Bz_c[1:-1] = 0.5 * (Bz_tn[:-1] + Bz_tn[1:])

            px_s *= d_half_mob
            py_s *= d_half_mob
            pz_s *= d_half_mob

            px_m = px_s - 0.5 * dt * Ex_c
            py_m = py_s - 0.5 * dt * Ey
            pz_m = pz_s - 0.5 * dt * Ez

            # Voigt / O-mode guide field B_0 = omega_c z_hat (parallel to Ez)
            inv_gam_m = 1.0 / np.sqrt(1.0 + px_m * px_m + py_m * py_m + pz_m * pz_m)
            ty = -0.5 * dt * By_c * inv_gam_m
            tz = -0.5 * dt * (omega_c + Bz_c) * inv_gam_m
            t2 = ty * ty + tz * tz
            sy = 2.0 * ty / (1.0 + t2)
            sz = 2.0 * tz / (1.0 + t2)

            px_p = px_m + (py_m * tz - pz_m * ty)
            py_p = py_m - px_m * tz
            pz_p = pz_m + px_m * ty

            px_pl = px_m + (py_p * sz - pz_p * sy)
            py_pl = py_m - px_p * sz
            pz_pl = pz_m + px_p * sy

            px = d_half_mob * (px_pl - 0.5 * dt * Ex_c)
            py = d_half_mob * (py_pl - 0.5 * dt * Ey)
            pz = d_half_mob * (pz_pl - 0.5 * dt * Ez)
            px[inact] = 0.0
            py[inact] = 0.0
            pz[inact] = 0.0

            inv_gam_n = 1.0 / np.sqrt(1.0 + px * px + py * py + pz * pz)
            vy = py * inv_gam_n
            vz = pz * inv_gam_n

            Mx = N_new * px
            My = N_new * py
            Mz = N_new * pz
            N_half = 0.5 * (N + N_new)
            N[:] = N_new
            Ex_f[:] = Ex_f_new

            if n % 20 == 0 or n == n_steps - 1:
                g_res = (Ex_f[1:] - Ex_f[:-1]) * inv_dx + (N[1:-1] - N0[1:-1])
                g_rms = float(np.sqrt(np.mean(g_res[iL:iR] ** 2))) / max(alpha_bar, 1.0)
                max_gauss_res = max(max_gauss_res, g_rms)
                max_dn_bar = max(max_dn_bar, float(np.max(np.abs(N[i_b0:i_b1] - N0[i_b0:i_b1]))) / alpha_bar)
        else:
            pz_n = cp_a_frz * pz - cp_b_frz * Ez
            vz = pz_n / np.sqrt(1.0 + pz_n * pz_n)
            pz[:] = pz_n
            N_half = N0

        # Klein-Gordon step
        a_old = a.copy() if (audit_energy and use_kg) else a
        if use_kg:
            lap_a[1:-1] = (a[2:] - 2.0 * a[1:-1] + a[:-2]) * inv_dx2
            pi = cE_a * pi + cE_b * (lap_a - a + kappa * Ez)
            pi[0] = 0.0
            pi[-1] = 0.0
            a = a + dt * pi
            a[0] = 0.0
            a[-1] = 0.0

        np.copyto(Ez_old, Ez)
        if use_mobile:
            np.copyto(Ey_old, Ey)

        if use_kg:
            src_z = -kappa * pi
        elif use_driven:
            if rho_per_step is not None:
                src_z = (rho_per_step[n] * math.sin(tau_half)) * D_unit
            else:
                ramp = math.sin(0.5 * math.pi * tau_half / tau_ramp) ** 2 if tau_half < tau_ramp else 1.0
                src_z = (rho_D * ramp * math.sin(tau_half)) * D_unit
        else:
            src_z = 0.0

        Ez[1:-1] = cE_a[1:-1] * Ez[1:-1] + cE_b[1:-1] * (
            inv_dx * (By[1:] - By[:-1]) + N_half[1:-1] * vz[1:-1] + (src_z[1:-1] if isinstance(src_z, np.ndarray) else 0.0)
        )
        Ez[0] = 0.0
        Ez[-1] = 0.0

        if use_mobile:
            Ey[1:-1] = cE_a[1:-1] * Ey[1:-1] + cE_b[1:-1] * (
                -inv_dx * (Bz[1:] - Bz[:-1]) + N_half[1:-1] * vy[1:-1]
            )
            Ey[0] = 0.0
            Ey[-1] = 0.0

        if audit_energy:
            Ez_h = 0.5 * (Ez_old + Ez)
            S_R = -Ez_h[iR] * By[iR - 1]
            S_L = -Ez_h[iL] * By[iL - 1]
            if use_mobile:
                Ey_h = 0.5 * (Ey_old + Ey)
                S_R += Ey_h[iR] * Bz[iR - 1]
                S_L += Ey_h[iL] * Bz[iL - 1]
            int_S_EM_R += S_R * dt
            int_S_EM_out += (S_R - S_L) * dt
            if use_kg:
                da_R = 0.5 * ((a[iR] - a[iR - 1]) + (a_old[iR] - a_old[iR - 1])) * inv_dx
                da_L = 0.5 * ((a[iL] - a[iL - 1]) + (a_old[iL] - a_old[iL - 1])) * inv_dx
                int_S_ax_out += (-pi[iR] * da_R + pi[iL] * da_L) * dt

    # Post-processing
    if not use_mobile:
        Ey_p.fill(0.0)
        Bz_p.fill(0.0)

    probes_out = {}
    for kp, pl in enumerate(probe_lams):
        ezh = Ez_p[kp]
        byh = By_p[kp]
        so_mean = float(-np.mean(ezh * byh))
        if use_mobile:
            sx_mean = float(np.mean(Ey_p[kp] * Bz_p[kp]))
        else:
            sx_mean = 0.0
        sp_O = signed_poynting_spectrum(ezh, byh, meas_cycles_eff, math.sqrt(alpha_bar), sign=-1.0)
        probes_out[f"{pl:.1f}lam"] = {
            "S_O_mean": so_mean,
            "S_X_mean": sx_mean,
            "signed_O_spectrum": sp_O,
        }

    hyst_wins = None
    if hyst_schedule is not None:
        hyst_wins = []
        tail_len = 200 * steps_per_cycle
        ez_t = Ez_p[0, -tail_len:]
        by_t = By_p[0, -tail_len:]
        for iw in range(4):
            s0 = iw * 50 * steps_per_cycle
            s1 = (iw + 1) * 50 * steps_per_cycle
            hyst_wins.append({
                "window": f"{iw*50}-{(iw+1)*50}cyc",
                "S_O_mean": float(-np.mean(ez_t[s0:s1] * by_t[s0:s1])),
            })

    cons = None
    if audit_energy:
        # Advance B one half-step for integer-time comparison (or use half-step staggered end energy)
        By_end = By + 0.5 * dt * inv_dx * (Ez[1:] - Ez[:-1])
        E_EM_end = float(
            0.5 * np.sum(Ez[iL:iR] ** 2) * dx
            + 0.5 * (0.5 * By_end[iL - 1] ** 2 + np.sum(By_end[iL:iR - 1] ** 2) + 0.5 * By_end[iR - 1] ** 2) * dx
        )
        if use_mobile:
            Bz_end = Bz - 0.5 * dt * inv_dx * (Ey[1:] - Ey[:-1])
            E_EM_end += float(
                0.5 * np.sum(Ey[iL:iR] ** 2) * dx
                + 0.5 * (0.5 * Bz_end[iL - 1] ** 2 + np.sum(Bz_end[iL:iR - 1] ** 2) + 0.5 * Bz_end[iR - 1] ** 2) * dx
                + 0.5 * (0.5 * Ex_f[iL - 1] ** 2 + np.sum(Ex_f[iL:iR - 1] ** 2) + 0.5 * Ex_f[iR - 1] ** 2) * dx
            )
            gam_end = np.sqrt(1.0 + px * px + py * py + pz * pz)
            E_fl_end = float(np.sum(N[iL:iR] * (gam_end[iL:iR] - 1.0)) * dx)
        else:
            gam_end = np.sqrt(1.0 + pz * pz)
            E_fl_end = float(np.sum(N0[iL:iR] * (gam_end[iL:iR] - 1.0)) * dx)

        E_KG_end = 0.0
        if use_kg:
            pi_end = pi + 0.5 * dt * (
                np.concatenate(([0.0], (a[2:] - 2.0 * a[1:-1] + a[:-2]) * inv_dx2, [0.0])) - a + kappa * Ez
            )
            grad_a_end = (a[1:] - a[:-1]) * inv_dx
            E_KG_end = float(
                0.5 * np.sum(a[iL:iR] ** 2 + pi_end[iL:iR] ** 2) * dx
                + 0.5 * (0.5 * grad_a_end[iL - 1] ** 2 + np.sum(grad_a_end[iL:iR - 1] ** 2) + 0.5 * grad_a_end[iR - 1] ** 2) * dx
            )

        signed_balance = (E_EM_end + E_fl_end + E_KG_end + int_S_EM_out + int_S_ax_out) - E_init
        cons = {
            "E_init": E_init,
            "E_EM_end": E_EM_end,
            "E_fl_end": E_fl_end,
            "E_KG_end": E_KG_end,
            "int_S_EM_out": int_S_EM_out,
            "int_S_EM_R": int_S_EM_R,
            "int_S_ax_out": int_S_ax_out,
            "signed_rel_energy_err": signed_balance / max(E_init, 1.0e-300),
            "abs_rel_energy_err": abs(signed_balance) / max(E_init, 1.0e-300),
        }

    if audit_energy and E_init > 0.0:
        eta_O = probes_out["44.0lam"]["S_O_mean"] * (n_cycles * LAM) / E_init
        eta_X = probes_out["44.0lam"]["S_X_mean"] * (n_cycles * LAM) / E_init if use_mobile else 0.0
        eta_O_iR = int_S_EM_R / E_init
    else:
        eta_O = None
        eta_X = None
        eta_O_iR = None

    return {
        "mode": mode,
        "alpha_bar": alpha_bar,
        "rho_D": rho_D,
        "omega_c": "inf" if math.isinf(omega_c) else omega_c,
        "gamma_d": gamma_d,
        "ppw": ppw,
        "cfl": cfl,
        "n_cycles": n_cycles if hyst_schedule is None else sum(s[2] for s in hyst_schedule),
        "probes": probes_out,
        "hyst_windows_200cyc": hyst_wins,
        "conservation": cons,
        "eta_O_pct": eta_O * 100.0 if eta_O is not None else None,
        "eta_O_iR_pct": eta_O_iR * 100.0 if eta_O_iR is not None else None,
        "eta_X_pct": eta_X * 100.0 if eta_X is not None else None,
        "max_dn_over_n0_bar": max_dn_bar,
        "max_gauss_res_norm": max_gauss_res,
        "max_N_with_zeroed_p": max_N_zeroed_p,
        "wall_s": round(time.time() - t0_wall, 2),
    }


def audit_b3_artifacts():
    with open(B3_PY, "r", encoding="utf-8") as f:
        py_src = f.read()
    with open(B3_JSON, "r", encoding="utf-8") as f:
        b3_data = json.load(f)
    with open(B3_MD, "r", encoding="utf-8") as f:
        b3_md = f.read()

    # Check static vacuum mask in non-comment source lines
    code_lines = [ln.split("#", 1)[0] for ln in py_src.splitlines()]
    has_static_n0_mask = bool(re.search(r"\bN0\s*==\s*0\b|\bn0\s*==\s*0\b", "\n".join(code_lines)))

    # Walk max_N_with_zeroed_p across all entries in JSON
    zeroed_vals = []
    def walk(obj, p=""):
        if isinstance(obj, dict):
            if "max_N_with_zeroed_p" in obj:
                zeroed_vals.append((p, obj["max_N_with_zeroed_p"]))
            for k, v in obj.items():
                walk(v, f"{p}.{k}" if p else k)
        elif isinstance(obj, list):
            for i, v in enumerate(obj):
                walk(v, f"{p}[{i}]")
    walk(b3_data)
    max_sink = max(v for _, v in zeroed_vals)

    # Check UP3 same-grid numbers
    up3_checks = {}
    for ppwk, blk in b3_data["upgrade3_same_grid_mobile_vs_frozen"].items():
        by_wc = {str(r["omega_c"]): r["probes"]["44.0lam"]["S_O_mean"] for r in blk["runs"]}
        recomp_rel = (by_wc["1000.0"] - by_wc["inf"]) / by_wc["inf"]
        recomp_unblock = by_wc["1000.0"] / by_wc["0.0"]
        up3_checks[ppwk] = {
            "S_0": by_wc["0.0"],
            "S_1000": by_wc["1000.0"],
            "S_inf": by_wc["inf"],
            "rel_diff_pct": recomp_rel * 100.0,
            "unblock_ratio": recomp_unblock,
            "matches_json": abs(recomp_rel - blk["same_grid_rel_diff_wc1000_vs_frozen"]) < 1e-12,
        }

    # Check UP5 exact unrounded ratio at ppw=96
    up5_96 = {str(r["omega_c"]): r["eta_O_vac"] for r in b3_data["upgrade5_unified_sckg_plus_mobile_density"]["ppw_96"]}
    exact_unblock_96 = up5_96["1000.0"] / up5_96["0.0"]

    return {
        "static_N0_eq_0_in_code": has_static_n0_mask,
        "num_json_runs_checked": len(zeroed_vals),
        "max_N_with_zeroed_p_across_all_runs": max_sink,
        "all_sink_le_1e12": max_sink <= 1.0e-12,
        "up3_same_grid_recheck": up3_checks,
        "up5_ppw96_exact_unblock_ratio": exact_unblock_96,
        "report_quotes_3100x_from_rounded_pct": "3,100" in b3_md or "3100" in b3_md,
    }


def main():
    t_start = time.time()
    print("=== ROUND 5 PHASE 2: SEAT A1 INDEPENDENT VERIFICATION OF B3 ===", flush=True)

    audit = audit_b3_artifacts()
    print(f"[CHECK 1] Code static N0==0: {audit['static_N0_eq_0_in_code']}, "
          f"JSON runs={audit['num_json_runs_checked']}, max_N_zeroed={audit['max_N_with_zeroed_p_across_all_runs']:.3e}", flush=True)

    # Check 2: SC-KG alpha_bar=36, rho_D=1.5, ppw=96, 140 cyc (3-probe signed Poynting)
    print("\n[CHECK 2] SC-KG alpha_bar=36, rho_D=1.5, ppw=96, cfl=0.35, 140 cyc...", flush=True)
    chk2 = run_independent_solver(
        mode="sc_kg_frozen", alpha_bar=36.0, rho_D=1.5, omega_c=float("inf"),
        gamma_d=0.0, ppw=96, cfl=0.35, n_cycles=140, meas_cycles=140,
        probe_lams=(22.5, 24.5, 44.0), audit_energy=True,
    )
    for pk, pv in chk2["probes"].items():
        sp = pv["signed_O_spectrum"]
        print(f"  {pk}: S_O={pv['S_O_mean']:.2f} | nar={sp['frac_narrow_0.95_1.05']*100:.2f}%, "
              f"brd={sp['frac_broad_0.50_1.50']*100:.2f}%, sub[0.5,6)={sp['frac_sub_0.50_wcut']*100:.2f}%, "
              f"parseval={sp['parseval_rel_err']:.2e}", flush=True)

    # Check 3: 200-cycle mobile-density hysteresis (alpha_bar=16, rho_D=0.50, gamma_d=0.005, cfl=0.25)
    print("\n[CHECK 3] 200-cycle mobile-density hysteresis (alpha_bar=16, rho_D=0.50, gamma_d=0.005)...", flush=True)
    sched_pre = [(0.0, 1.5, 15, "up"), (1.5, 1.5, 35, "ign"), (1.5, 0.50, 15, "dn"), (0.50, 0.50, 200, "hold")]
    sched_scr = [(0.0, 0.50, 15, "up"), (0.50, 0.50, 200, "hold")]
    chk3 = {}
    for ppw, cases in [(48, [1000.0, 0.0, float("inf")]), (96, [1000.0, 0.0, float("inf")])]:
        chk3[f"ppw_{ppw}"] = {}
        for wc in cases:
            m_use = "driven_frozen" if math.isinf(wc) else "driven_mobile"
            key = "inf" if math.isinf(wc) else f"{int(wc)}"
            r_pre = run_independent_solver(
                mode=m_use, alpha_bar=16.0, rho_D=0.50, omega_c=wc, gamma_d=0.005,
                ppw=ppw, cfl=0.25, hyst_schedule=sched_pre, probe_lams=(44.0,),
            )
            # At ppw=96, wc=0 we only need pre_ignited to confirm collapse vs ppw=48 (or both for completeness? Let's run both so contrast is exact!)
            r_scr = run_independent_solver(
                mode=m_use, alpha_bar=16.0, rho_D=0.50, omega_c=wc, gamma_d=0.005,
                ppw=ppw, cfl=0.25, hyst_schedule=sched_scr, probe_lams=(44.0,),
            )
            u_end = r_pre["hyst_windows_200cyc"][-1]["S_O_mean"]
            l_end = r_scr["hyst_windows_200cyc"][-1]["S_O_mean"]
            contrast = u_end / max(abs(l_end), 1.0e-300)
            chk3[f"ppw_{ppw}"][f"wc_{key}"] = {
                "pre_ignited": r_pre,
                "initially_screened": r_scr,
                "contrast_150_200": contrast,
            }
            print(f"  ppw={ppw:2d}, wc={key:>4s}: pre_150_200={u_end:.3e}, scr_150_200={l_end:.3e}, "
                  f"contrast={contrast:.3e}, sinkN={r_pre['max_N_with_zeroed_p']:.1e} ({r_pre['wall_s']}s+{r_scr['wall_s']}s)", flush=True)

    # Check 4: Unified SC-KG + 1D-3V Mobile Density (alpha_bar=16, rho_D=1.5, gamma_d=0, 140 cyc)
    print("\n[CHECK 4] Unified SC-KG + mask-free 1D-3V (alpha_bar=16, rho_D=1.5, gamma_d=0, 140 cyc)...", flush=True)
    chk4 = {}
    for ppw, wcs in [(48, [0.0, 100.0, 1000.0, float("inf")]), (96, [0.0, 1000.0, float("inf")])]:
        rows = []
        for wc in wcs:
            m_use = "sc_kg_frozen" if math.isinf(wc) else "sc_kg_mobile"
            r = run_independent_solver(
                mode=m_use, alpha_bar=16.0, rho_D=1.5, omega_c=wc, gamma_d=0.0,
                ppw=ppw, cfl=0.25, n_cycles=140, meas_cycles=140,
                probe_lams=(22.5, 24.5, 44.0), audit_energy=True,
            )
            rows.append(r)
            co = r["conservation"]
            sp = r["probes"]["44.0lam"]["signed_O_spectrum"]
            print(f"  ppw={ppw:2d}, wc={str(r['omega_c']):>6s}: eta_O={r['eta_O_pct']:6.3f}%, eta_X={r['eta_X_pct']:5.3f}%, "
                  f"signed_E_err={co['signed_rel_energy_err']:+.3e}, E_fl={co['E_fl_end']:.2e}, dn={r['max_dn_over_n0_bar']:.2e}, "
                  f"gauss={r['max_gauss_res_norm']:.1e}, brd={sp['frac_broad_0.50_1.50']*100:4.1f}%, sub={sp['frac_sub_0.50_wcut']*100:4.1f}%", flush=True)
        chk4[f"ppw_{ppw}"] = rows

    out = {
        "check1_b3_artifact_audit": audit,
        "check2_sckg_alpha36_ppw96": chk2,
        "check3_hysteresis_200cyc": chk3,
        "check4_unified_sckg_mobile": chk4,
        "total_wall_s": round(time.time() - t_start, 2),
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\n=== ALL PHASE 2 VERIFICATION CHECKS COMPLETE in {out['total_wall_s']} s -> {OUT_JSON} ===", flush=True)


if __name__ == "__main__":
    main()
