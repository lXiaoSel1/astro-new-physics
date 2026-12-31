"""
Phase 2 Independent Cross-Check of Seat B3 Round-4 Track B-Wild Results.
Uses Seat A1's independent 2nd-order Yee FDTD solver (CPU-only, max 4 threads).
Preserves all Phase 1 files untouched.
"""

import os

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import json
import math
import time
from pathlib import Path
import numpy as np

TWO_PI = 2.0 * math.pi
B3_JSON = Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-3\round4_fdtd_results.json")
OUT_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-1\bwild_verifier")


def c2_window(x: np.ndarray, x0: float, x1: float, edge_w: float) -> np.ndarray:
    w = np.zeros_like(x)
    if x1 <= x0:
        return w
    ew = min(edge_w, 0.5 * (x1 - x0))
    m_mid = (x >= x0 + ew) & (x <= x1 - ew)
    w[m_mid] = 1.0
    m_l = (x > x0) & (x < x0 + ew)
    w[m_l] = 0.5 * (1.0 - np.cos(math.pi * (x[m_l] - x0) / ew))
    m_r = (x > x1 - ew) & (x < x1)
    w[m_r] = 0.5 * (1.0 + np.cos(math.pi * (x[m_r] - (x1 - ew)) / ew))
    return w


def make_sponge(x: np.ndarray, L_box: float, sp_w: float = 8.0 * TWO_PI, sigma_max: float = 1.5) -> np.ndarray:
    sig = np.zeros_like(x)
    m_l = x < sp_w
    sig[m_l] = sigma_max * ((sp_w - x[m_l]) / sp_w) ** 3
    m_r = x > (L_box - sp_w)
    sig[m_r] = np.maximum(sig[m_r], sigma_max * ((x[m_r] - (L_box - sp_w)) / sp_w) ** 3)
    return sig


def analyze_spectrum(E_hist: np.ndarray, meas_cycles: float, omega_cut: float = None, hann: bool = False) -> dict:
    """Compute both unwindowed (matching B3) and Hann-windowed spectral partitions."""
    n = len(E_hist)
    sig = E_hist - np.mean(E_hist) if hann else E_hist
    if hann:
        win = np.hanning(n)
        # Normalize coherent gain so total power stays comparable
        sig = sig * win
    spec = np.abs(np.fft.rfft(sig)) ** 2
    freqs = np.arange(len(spec), dtype=np.float64) / float(meas_cycles)
    p_tot = float(np.sum(spec[1:])) + 1e-300

    m_fund = np.abs(freqs - 1.0) <= 0.05
    m_odd_hi = np.zeros_like(m_fund)
    for k in (3, 5, 7, 9):
        m_odd_hi |= (np.abs(freqs - k) <= 0.05)
    m_even = np.zeros_like(m_fund)
    for k in (2, 4, 6, 8, 10):
        m_even |= (np.abs(freqs - k) <= 0.05)
    m_sub = (freqs > 0.05) & (freqs < 0.95)
    m_any = m_fund | m_odd_hi | m_even
    m_nonharm = (freqs >= 0.95) & (~m_any)

    out = {
        "f_fund": float(np.sum(spec[m_fund]) / p_tot),
        "f_odd_hi": float(np.sum(spec[m_odd_hi]) / p_tot),
        "f_even": float(np.sum(spec[m_even]) / p_tot),
        "f_cont": float((np.sum(spec[m_sub]) + np.sum(spec[m_nonharm])) / p_tot),
    }
    if omega_cut is not None:
        m_sf = (freqs >= 0.5) & (freqs <= 1.5)
        m_smid = (freqs > 1.5) & (freqs < omega_cut)
        m_scut = (freqs > 0.05) & (freqs < omega_cut)
        m_over = freqs >= omega_cut
        out["barrier_bands"] = {
            "frac_sub_fund": float(np.sum(spec[m_sf]) / p_tot),
            "frac_sub_mid": float(np.sum(spec[m_smid]) / p_tot),
            "frac_sub_cutoff": float(np.sum(spec[m_scut]) / p_tot),
            "frac_over_barrier": float(np.sum(spec[m_over]) / p_tot),
        }
    return out


def solve_mkg_fluid(
    L_box_lam: float,
    ppw: int,
    cfl: float,
    alpha_fn,
    kappa_fn,
    a0_init: float,
    x_pkt_0_lam: float,
    x_pkt_1_lam: float,
    n_cycles: int,
    xi_probe_lam: float,
    gamma_d: float = 0.0,
    omega_cut: float = None,
    bar_region_lam=None,
) -> dict:
    """Seat A1 independent 2nd-order Yee FDTD solver for self-consistent MKG + relativistic fluid."""
    dx = TWO_PI / ppw
    nx = int(round(L_box_lam * ppw))
    L_box = nx * dx
    x = np.arange(nx, dtype=np.float64) * dx
    x_B = (np.arange(nx - 1, dtype=np.float64) + 0.5) * dx

    alpha = alpha_fn(x)
    kappa = kappa_fn(x)
    amax = float(np.max(alpha))
    kmax = float(np.max(np.abs(kappa)))

    dt_raw = cfl * dx
    spc = max(16, int(math.ceil(TWO_PI / dt_raw)))
    dt = TWO_PI / spc
    wmax2 = 4.0 / (dx * dx) + max(amax, 1.0) + kmax * kmax + 2.0 * kmax
    dt_max = 2.0 / math.sqrt(wmax2)
    if dt >= 0.80 * dt_max:
        spc = int(math.ceil(TWO_PI / (0.70 * dt_max)))
        dt = TWO_PI / spc

    sp_w = 8.0 * TWO_PI
    sig_E = make_sponge(x, L_box, sp_w, 1.5)
    sig_B = make_sponge(x_B, L_box, sp_w, 1.5)

    cEa = (1.0 - 0.5 * dt * sig_E) / (1.0 + 0.5 * dt * sig_E)
    cEb = dt / (1.0 + 0.5 * dt * sig_E)
    cBa = (1.0 - 0.5 * dt * sig_B) / (1.0 + 0.5 * dt * sig_B)
    cBb = dt / (1.0 + 0.5 * dt * sig_B)
    cpa = (1.0 - 0.5 * dt * gamma_d) / (1.0 + 0.5 * dt * gamma_d)
    cpb = dt / (1.0 + 0.5 * dt * gamma_d)

    iL = int(math.ceil(sp_w / dx)) + 2
    iR = int(math.floor((L_box - sp_w) / dx)) - 2
    i_probe = int(np.argmin(np.abs(x - xi_probe_lam * TWO_PI)))

    W_pkt = c2_window(x, x_pkt_0_lam * TWO_PI, x_pkt_1_lam * TWO_PI, 2.0 * TWO_PI)
    a = a0_init * W_pkt
    inv_dx = 1.0 / dx
    inv_dx2 = inv_dx * inv_dx
    lap0 = np.zeros_like(a)
    lap0[1:-1] = (a[2:] - 2.0 * a[1:-1] + a[:-2]) * inv_dx2
    pi = -0.5 * dt * (lap0 - a)  # t = -dt/2 for standing condensate (pi_0 = 0)

    E = np.zeros(nx, dtype=np.float64)
    B = np.zeros(nx - 1, dtype=np.float64)
    p = np.zeros(nx, dtype=np.float64)

    grad0 = (a[1:] - a[:-1]) * inv_dx
    E_a0 = float(
        0.5 * np.sum(a[iL:iR] ** 2) * dx
        + 0.5 * (0.5 * grad0[iL - 1] ** 2 + np.sum(grad0[iL:iR - 1] ** 2) + 0.5 * grad0[iR - 1] ** 2) * dx
    )

    n_steps = n_cycles * spc
    E_hist = np.empty(n_steps, dtype=np.float64)
    S_hist = np.empty(n_steps, dtype=np.float64)
    int_S_EM = 0.0
    int_S_ax = 0.0
    max_gamma_bar = 1.0
    max_k_bar = float(np.max(np.abs(kappa[int(bar_region_lam[0] * ppw):int(bar_region_lam[1] * ppw) + 1]))) if bar_region_lam else 0.0

    for n in range(n_steps):
        B = cBa * B - cBb * inv_dx * (E[1:] - E[:-1])  # dB/dt = -dE/dx
        p = cpa * p + cpb * E                            # dp/dt = +E - gamma_d p
        lap = np.zeros_like(a)
        lap[1:-1] = (a[2:] - 2.0 * a[1:-1] + a[:-2]) * inv_dx2
        pi = cEa * pi + cEb * (lap - a + kappa * E)
        pi[0] = 0.0
        pi[-1] = 0.0

        a_old = a.copy()
        E_old = E.copy()
        a = a + dt * pi
        a[0] = 0.0
        a[-1] = 0.0

        j_pl = alpha * (p / np.sqrt(1.0 + p * p))
        E[1:-1] = cEa[1:-1] * E[1:-1] - cEb[1:-1] * (
            inv_dx * (B[1:] - B[:-1]) + j_pl[1:-1] + kappa[1:-1] * pi[1:-1]
        )
        E[0] = 0.0
        E[-1] = 0.0

        E_mid = 0.5 * (E_old + E)
        S_R_em = 0.5 * (E_mid[iR - 1] + E_mid[iR]) * B[iR - 1]
        S_L_em = 0.5 * (E_mid[iL - 1] + E_mid[iL]) * B[iL - 1]
        int_S_EM += (S_R_em - S_L_em) * dt

        a_mid = 0.5 * (a_old + a)
        S_R_ax = -0.5 * (pi[iR - 1] + pi[iR]) * (a_mid[iR] - a_mid[iR - 1]) * inv_dx
        S_L_ax = -0.5 * (pi[iL - 1] + pi[iL]) * (a_mid[iL] - a_mid[iL - 1]) * inv_dx
        int_S_ax += (S_R_ax - S_L_ax) * dt

        Ep = E[i_probe]
        Bp = 0.5 * (B[i_probe - 1] + B[i_probe])
        E_hist[n] = Ep
        S_hist[n] = Ep * Bp

        if bar_region_lam is not None and (n % 8 == 0):
            i_b0 = int(round(bar_region_lam[0] * ppw))
            i_b1 = int(round(bar_region_lam[1] * ppw))
            g_min_spatial = float(np.min(np.sqrt(1.0 + p[i_b0:i_b1 + 1] ** 2)))
            g_mid = float(np.sqrt(1.0 + p[(i_b0 + i_b1) // 2] ** 2))
            if g_mid > max_gamma_bar:
                max_gamma_bar = g_mid

    # Final energies at t = T
    B_next = cBa * B - cBb * inv_dx * (E[1:] - E[:-1])
    p_next = cpa * p + cpb * E
    lap = np.zeros_like(a)
    lap[1:-1] = (a[2:] - 2.0 * a[1:-1] + a[:-2]) * inv_dx2
    pi_next = cEa * pi + cEb * (lap - a + kappa * E)

    B_end = 0.5 * (B + B_next)
    p_end = 0.5 * (p + p_next)
    pi_end = 0.5 * (pi + pi_next)
    grad_end = (a[1:] - a[:-1]) * inv_dx

    E_EM_end = float(
        0.5 * np.sum(E[iL:iR] ** 2) * dx
        + 0.5 * (0.5 * B_end[iL - 1] ** 2 + np.sum(B_end[iL:iR - 1] ** 2) + 0.5 * B_end[iR - 1] ** 2) * dx
    )
    E_fl_end = float(np.sum(alpha[iL:iR] * (np.sqrt(1.0 + p_end[iL:iR] ** 2) - 1.0)) * dx)
    E_ax_end = float(
        0.5 * np.sum(pi_end[iL:iR] ** 2 + a[iL:iR] ** 2) * dx
        + 0.5 * (0.5 * grad_end[iL - 1] ** 2 + np.sum(grad_end[iL:iR - 1] ** 2) + 0.5 * grad_end[iR - 1] ** 2) * dx
    )
    E_tot = E_EM_end + E_fl_end + E_ax_end + int_S_EM + int_S_ax
    rel_err = abs(E_tot - E_a0) / max(E_a0, 1e-300)
    eta_vac = float(np.sum(S_hist) * dt) / max(E_a0, 1e-300)

    spec_rect = analyze_spectrum(E_hist, n_cycles, omega_cut=omega_cut, hann=False)
    spec_hann = analyze_spectrum(E_hist, n_cycles, omega_cut=omega_cut, hann=True)

    return {
        "rel_total_energy_error": float(rel_err),
        "eta_a_to_gamma_vac": float(eta_vac),
        "max_gamma_bar_mid": float(max_gamma_bar),
        "max_kappa_in_barrier": float(max_k_bar),
        "spec_rect": spec_rect,
        "spec_hann": spec_hann,
    }


def solve_driven_fdtd(
    L_box_lam: float,
    ppw: int,
    cfl: float,
    alpha_fn,
    D_fn,
    gamma_d: float,
    n_cycles: int,
    meas_cycles: int,
    ramp_cycles: float,
    xi_probe_lam: float,
    omega_cut: float = None,
    bar_region_lam=None,
    inner_bc: str = "open",
) -> dict:
    """Seat A1 independent driven 1D+1T Yee FDTD solver (supports open sponge or reflecting E[0]=0 inner BC)."""
    dx = TWO_PI / ppw
    nx = int(round(L_box_lam * ppw))
    L_box = nx * dx
    x = np.arange(nx, dtype=np.float64) * dx
    x_B = (np.arange(nx - 1, dtype=np.float64) + 0.5) * dx

    alpha = alpha_fn(x)
    D_prof = D_fn(x)
    amax = float(np.max(alpha))

    dt_raw = cfl * dx
    spc = max(16, int(math.ceil(TWO_PI / dt_raw)))
    dt = TWO_PI / spc
    dt_max = 2.0 / math.sqrt(4.0 / (dx * dx) + amax)
    if dt >= 0.85 * dt_max:
        spc = int(math.ceil(TWO_PI / (0.75 * dt_max)))
        dt = TWO_PI / spc

    sp_w = 8.0 * TWO_PI
    if inner_bc == "open":
        sig_E = make_sponge(x, L_box, sp_w, 1.5)
        sig_B = make_sponge(x_B, L_box, sp_w, 1.5)
    else:
        # Reflecting inner wall at x=0: only right sponge
        sig_E = np.zeros_like(x)
        m_r = x > (L_box - sp_w)
        sig_E[m_r] = 1.5 * ((x[m_r] - (L_box - sp_w)) / sp_w) ** 3
        sig_B = np.zeros_like(x_B)
        mb_r = x_B > (L_box - sp_w)
        sig_B[mb_r] = 1.5 * ((x_B[mb_r] - (L_box - sp_w)) / sp_w) ** 3

    cEa = (1.0 - 0.5 * dt * sig_E) / (1.0 + 0.5 * dt * sig_E)
    cEb = dt / (1.0 + 0.5 * dt * sig_E)
    cBa = (1.0 - 0.5 * dt * sig_B) / (1.0 + 0.5 * dt * sig_B)
    cBb = dt / (1.0 + 0.5 * dt * sig_B)
    cpa = (1.0 - 0.5 * dt * gamma_d) / (1.0 + 0.5 * dt * gamma_d)
    cpb = dt / (1.0 + 0.5 * dt * gamma_d)

    i_probe = int(np.argmin(np.abs(x - xi_probe_lam * TWO_PI)))
    max_D_bar = 0.0
    i_b0 = i_b1 = 0
    if bar_region_lam is not None:
        i_b0 = int(np.argmin(np.abs(x - bar_region_lam[0] * TWO_PI)))
        i_b1 = int(np.argmin(np.abs(x - bar_region_lam[1] * TWO_PI)))
        max_D_bar = float(np.max(np.abs(D_prof[i_b0:i_b1 + 1])))

    E = np.zeros(nx, dtype=np.float64)
    B = np.zeros(nx - 1, dtype=np.float64)
    p = np.zeros(nx, dtype=np.float64)

    n_steps = n_cycles * spc
    meas_start = (n_cycles - meas_cycles) * spc
    n_meas = meas_cycles * spc
    E_hist = np.empty(n_meas, dtype=np.float64)
    S_hist = np.empty(n_meas, dtype=np.float64)

    inv_dx = 1.0 / dx
    tau_ramp = ramp_cycles * TWO_PI
    gamma_bar_mid_max = 1.0
    gamma_bar_min_peak = 1.0

    for n in range(n_steps):
        tau_half = (n + 0.5) * dt
        ramp = math.sin(0.5 * math.pi * tau_half / tau_ramp) ** 2 if tau_half < tau_ramp else 1.0

        B = cBa * B - cBb * inv_dx * (E[1:] - E[:-1])
        p = cpa * p + cpb * E

        j_pl = alpha * (p / np.sqrt(1.0 + p * p))
        src = D_prof * (ramp * math.sin(tau_half))
        E[1:-1] = cEa[1:-1] * E[1:-1] - cEb[1:-1] * (inv_dx * (B[1:] - B[:-1]) + j_pl[1:-1] + src[1:-1])
        E[0] = 0.0
        E[-1] = 0.0

        if n >= meas_start:
            im = n - meas_start
            Ep = E[i_probe]
            Bp = 0.5 * (B[i_probe - 1] + B[i_probe])
            E_hist[im] = Ep
            S_hist[im] = Ep * Bp
            if bar_region_lam is not None and (im % 8 == 0):
                g_mid = float(np.sqrt(1.0 + p[(i_b0 + i_b1) // 2] ** 2))
                if g_mid > gamma_bar_mid_max:
                    gamma_bar_mid_max = g_mid

    half = n_meas // 2
    third = n_meas // 3
    S_avg = float(np.mean(S_hist))
    S_W1 = float(np.mean(S_hist[:half]))
    S_W2 = float(np.mean(S_hist[half:]))

    spec_full = analyze_spectrum(E_hist, meas_cycles, omega_cut=omega_cut, hann=False)
    spec_hann = analyze_spectrum(E_hist, meas_cycles, omega_cut=omega_cut, hann=True)
    spec_W1 = analyze_spectrum(E_hist[:half], meas_cycles / 2.0, omega_cut=omega_cut, hann=False)
    spec_W2 = analyze_spectrum(E_hist[half:], meas_cycles / 2.0, omega_cut=omega_cut, hann=False)

    # 3 disjoint late-time windows (per BW-G4!)
    w3_cycles = meas_cycles / 3.0
    spec_3w = [
        analyze_spectrum(E_hist[k * third:(k + 1) * third], w3_cycles, omega_cut=omega_cut, hann=False)
        for k in range(3)
    ]
    S_3w = [float(np.mean(S_hist[k * third:(k + 1) * third])) for k in range(3)]

    return {
        "S_avg": S_avg,
        "S_W1": S_W1,
        "S_W2": S_W2,
        "W1_W2_rel_diff": abs(S_W1 - S_W2) / max(abs(S_avg), 1e-300),
        "S_3w": S_3w,
        "max_D_in_barrier": max_D_bar,
        "gamma_bar_mid_max": gamma_bar_mid_max,
        "spec_rect": spec_full,
        "spec_hann": spec_hann,
        "spec_W1": spec_W1,
        "spec_W2": spec_W2,
        "spec_3w": spec_3w,
    }


def make_dipole_Lp(L_p_lam: float, alpha_max: float, rho_D: float, xi_in_lam: float = 12.0, outer_lam: float = None):
    r_res_lam = 3.0 * L_p_lam
    r_in_lam = r_res_lam * (alpha_max ** (-1.0 / 3.0))
    W_grad_lam = r_res_lam - r_in_lam
    xi_res_lam = xi_in_lam + W_grad_lam
    if outer_lam is None:
        outer_lam = max(14.0, min(28.0, 0.8 * L_p_lam + 10.0))
    xi_vac_lam = xi_res_lam + outer_lam
    xi_probe_lam = xi_vac_lam + 4.0
    L_box_lam = float(int(math.ceil(xi_probe_lam + 12.0)))

    r_res = r_res_lam * TWO_PI
    r_in = r_in_lam * TWO_PI
    xi_in = xi_in_lam * TWO_PI
    xi_vac = xi_vac_lam * TWO_PI

    def alpha_fn(x):
        r = np.maximum(r_in + (x - xi_in), r_in)
        ar = (r_res / r) ** 3
        t0, t1 = xi_vac - 8.0 * TWO_PI, xi_vac - 1.0 * TWO_PI
        wr = np.ones_like(x)
        m = (x > t0) & (x < t1)
        wr[m] = 0.5 * (1.0 + np.cos(math.pi * (x[m] - t0) / (t1 - t0)))
        wr[x >= t1] = 0.0
        return ar * wr

    def D_fn(x, left_taper_w=3.0):
        r = np.maximum(r_in + (x - xi_in), r_in)
        ar = (r_res / r) ** 3
        t0, t1 = xi_vac - 8.0 * TWO_PI, xi_vac - 1.0 * TWO_PI
        wr = np.ones_like(x)
        m = (x > t0) & (x < t1)
        wr[m] = 0.5 * (1.0 + np.cos(math.pi * (x[m] - t0) / (t1 - t0)))
        wr[x >= t1] = 0.0
        l0, l1 = xi_in - left_taper_w * TWO_PI, xi_in
        wl = np.ones_like(x)
        ml = (x > l0) & (x < l1)
        wl[ml] = 0.5 * (1.0 - np.cos(math.pi * (x[ml] - l0) / (l1 - l0)))
        wl[x <= l0] = 0.0
        return rho_D * ar * wl * wr

    return L_box_lam, xi_probe_lam, alpha_fn, D_fn, L_p_lam * TWO_PI


def main():
    t0 = time.time()
    b3 = json.loads(B3_JSON.read_text(encoding="utf-8"))
    out = {"utc_timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    # -------------------------------------------------------------------------
    # CHECK (a): Self-consistent energy conservation (7.56e-7) & eta_{a->gamma}
    # -------------------------------------------------------------------------
    print("=== CHECK (a): Self-consistent energy conservation & eta_{a->gamma} (alpha_max=27) ===")
    r_res_u1 = 3.0 * 6.25 * TWO_PI
    r_in_u1 = r_res_u1 * (27.0 ** (-1.0 / 3.0))
    xi_in_u1 = 12.0 * TWO_PI
    kappa_res = 0.01

    def alpha_u1(x):
        r = np.maximum(r_in_u1 + (x - xi_in_u1), r_in_u1)
        ar = (r_res_u1 / r) ** 3
        t0_x, t1_x = 40.0 * TWO_PI, 47.0 * TWO_PI
        wr = np.ones_like(x)
        m = (x > t0_x) & (x < t1_x)
        wr[m] = 0.5 * (1.0 + np.cos(math.pi * (x[m] - t0_x) / (t1_x - t0_x)))
        wr[x >= t1_x] = 0.0
        return ar * wr

    def kappa_u1(x):
        return kappa_res * alpha_u1(x) * c2_window(x, 9.0 * TWO_PI, 47.0 * TWO_PI, 3.0 * TWO_PI)

    r_e = solve_mkg_fluid(
        L_box_lam=64.0, ppw=64, cfl=0.04,
        alpha_fn=alpha_u1, kappa_fn=kappa_u1,
        a0_init=1.5 / kappa_res, x_pkt_0_lam=11.0, x_pkt_1_lam=38.0,
        n_cycles=60, xi_probe_lam=52.0, gamma_d=0.0,
    )
    b3_e = b3["upgrade1_selfconsistent_kg"]["strict_sub_1e5_energy_audit"]["ppw64_cfl0.04"]
    print(f"  Energy check (ppw=64,cfl=0.04): A1 rel_err={r_e['rel_total_energy_error']:.3e} (B3={b3_e['rel_total_energy_error']:.3e}), "
          f"A1 eta={r_e['eta_a_to_gamma_vac']:.5f} (B3={b3_e['eta_vac']:.5f})")

    u1_compare = []
    b3_scan = {x["rho_D_init"]: x for x in b3["upgrade1_selfconsistent_kg"]["dipole_scan_kappa0.01"]}
    for rho in [0.001, 0.2, 0.8, 1.3, 3.5, 6.0]:
        r_s = solve_mkg_fluid(
            L_box_lam=64.0, ppw=32, cfl=0.35,
            alpha_fn=alpha_u1, kappa_fn=kappa_u1,
            a0_init=rho / kappa_res, x_pkt_0_lam=11.0, x_pkt_1_lam=38.0,
            n_cycles=120, xi_probe_lam=52.0, gamma_d=0.0,
        )
        b3_row = b3_scan[rho]
        u1_compare.append({
            "rho_D": rho,
            "A1_eta_vac": r_s["eta_a_to_gamma_vac"],
            "B3_eta_vac": b3_row["eta_a_to_gamma_vac"],
            "rel_diff": abs(r_s["eta_a_to_gamma_vac"] - b3_row["eta_a_to_gamma_vac"]) / b3_row["eta_a_to_gamma_vac"],
            "A1_rel_E_err": r_s["rel_total_energy_error"],
            "B3_rel_E_err": b3_row["rel_total_energy_error"],
        })
        print(f"  rho={rho:5.3f}: A1 eta={r_s['eta_a_to_gamma_vac']:.5f} vs B3={b3_row['eta_a_to_gamma_vac']:.5f} "
              f"(diff={u1_compare[-1]['rel_diff']*100:.3f}%)")
    out["check_a"] = {"strict_energy": {"A1": r_e, "B3": b3_e}, "eta_scan": u1_compare}

    # -------------------------------------------------------------------------
    # CHECK (b): Compact-support barrier tunneling at alpha_bar=16 and 36
    # -------------------------------------------------------------------------
    print("\n=== CHECK (b): Compact-support barrier tunneling (alpha_bar=16, 36; ZERO drive in barrier) ===")
    u2_compare = {}
    for abar in [16.0, 36.0]:
        w_cut = math.sqrt(abar)

        def a_bar_fn(x, ab=abar):
            w = np.ones_like(x)
            t0_x, t1_x = 25.0 * TWO_PI, 29.0 * TWO_PI
            m = (x > t0_x) & (x < t1_x)
            w[m] = 0.5 * (1.0 + np.cos(math.pi * (x[m] - t0_x) / (t1_x - t0_x)))
            w[x >= t1_x] = 0.0
            return ab * w

        b3_dr = {x["rho_D"]: x for x in b3["upgrade2_barrier_tunneling"]["driven_compact_support"][f"alpha_bar_{int(abar)}"]}
        b3_kg = {x["rho_D_init"]: x for x in b3["upgrade2_barrier_tunneling"]["selfconsistent_kg_compact_support"][f"alpha_bar_{int(abar)}"]}

        dr_rows = []
        for rho in [0.001, 1.5, 3.0]:
            def d_bar_fn(x, dv=rho * abar):
                return dv * c2_window(x, 12.0 * TWO_PI, 20.0 * TWO_PI, 2.0 * TWO_PI)

            r_d = solve_driven_fdtd(
                L_box_lam=64.0, ppw=48, cfl=0.35, alpha_fn=a_bar_fn, D_fn=d_bar_fn,
                gamma_d=0.005, n_cycles=180, meas_cycles=100, ramp_cycles=15.0,
                xi_probe_lam=44.0, omega_cut=w_cut, bar_region_lam=(20.0, 25.0), inner_bc="open",
            )
            assert r_d["max_D_in_barrier"] == 0.0
            b3r = b3_dr[rho]
            bb_rect = r_d["spec_rect"]["barrier_bands"]
            bb_hann = r_d["spec_hann"]["barrier_bands"]
            b3_bb = b3r["spec_full"]["barrier_bands"]
            dr_rows.append({
                "rho_D": rho,
                "max_D_in_barrier": r_d["max_D_in_barrier"],
                "A1_S": r_d["S_avg"], "B3_S": b3r["S_avg"],
                "A1_gamma_bar_mid": r_d["gamma_bar_mid_max"], "B3_gamma_bar_mid": b3r["gamma_bar_mid_max"],
                "A1_rect_sub_fund": bb_rect["frac_sub_fund"], "A1_hann_sub_fund": bb_hann["frac_sub_fund"], "B3_sub_fund": b3_bb["frac_sub_fund"],
                "A1_rect_sub_cut": bb_rect["frac_sub_cutoff"], "A1_hann_sub_cut": bb_hann["frac_sub_cutoff"], "B3_sub_cut": b3_bb["frac_sub_cutoff"],
                "A1_rect_over": bb_rect["frac_over_barrier"], "B3_over": b3_bb["frac_over_barrier"],
            })
            print(f"  [Driven ab={abar:.0f}, rho={rho}] max|D|_bar={r_d['max_D_in_barrier']:.1e} | "
                  f"S: A1={r_d['S_avg']:.3e} vs B3={b3r['S_avg']:.3e} | "
                  f"sub-fund: A1(rect/hann)={bb_rect['frac_sub_fund']*100:.1f}%/{bb_hann['frac_sub_fund']*100:.1f}% vs B3={b3_bb['frac_sub_fund']*100:.1f}% | "
                  f"sub-cut: A1={bb_rect['frac_sub_cutoff']*100:.1f}% vs B3={b3_bb['frac_sub_cutoff']*100:.1f}%")

        kb = 0.05 * math.sqrt(abar)
        def k_bar_fn(x, kbv=kb):
            return kbv * c2_window(x, 12.0 * TWO_PI, 20.0 * TWO_PI, 2.0 * TWO_PI)

        kg_rows = []
        for rho in [0.001, 1.5, 3.5]:
            r_k = solve_mkg_fluid(
                L_box_lam=64.0, ppw=48, cfl=0.35, alpha_fn=a_bar_fn, kappa_fn=k_bar_fn,
                a0_init=(rho * abar) / kb, x_pkt_0_lam=12.0, x_pkt_1_lam=20.0,
                n_cycles=140, xi_probe_lam=44.0, gamma_d=0.0, omega_cut=w_cut, bar_region_lam=(20.0, 25.0),
            )
            assert r_k["max_kappa_in_barrier"] == 0.0
            b3k = b3_kg[rho]
            bb_rect = r_k["spec_rect"]["barrier_bands"]
            bb_hann = r_k["spec_hann"]["barrier_bands"]
            b3_bb = b3k["spectrum"]["barrier_bands"]
            kg_rows.append({
                "rho_D": rho,
                "max_kappa_in_barrier": r_k["max_kappa_in_barrier"],
                "A1_eta": r_k["eta_a_to_gamma_vac"], "B3_eta": b3k["eta_a_to_gamma_vac"],
                "A1_gamma_bar_mid": r_k["max_gamma_bar_mid"],
                "A1_rect_sub_fund": bb_rect["frac_sub_fund"], "A1_hann_sub_fund": bb_hann["frac_sub_fund"], "B3_sub_fund": b3_bb["frac_sub_fund"],
                "A1_rect_sub_cut": bb_rect["frac_sub_cutoff"], "A1_hann_sub_cut": bb_hann["frac_sub_cutoff"], "B3_sub_cut": b3_bb["frac_sub_cutoff"],
            })
            print(f"  [SC-KG  ab={abar:.0f}, rho={rho}] max|k|_bar={r_k['max_kappa_in_barrier']:.1e} | "
                  f"eta: A1={r_k['eta_a_to_gamma_vac']:.3e} vs B3={b3k['eta_a_to_gamma_vac']:.3e} | "
                  f"gamma_bar={r_k['max_gamma_bar_mid']:.2f} | "
                  f"sub-fund: A1(rect/hann)={bb_rect['frac_sub_fund']*100:.1f}%/{bb_hann['frac_sub_fund']*100:.1f}% vs B3={b3_bb['frac_sub_fund']*100:.1f}%")
        u2_compare[f"alpha_bar_{int(abar)}"] = {"driven": dr_rows, "sc_kg": kg_rows}
    out["check_b"] = u2_compare

    # -------------------------------------------------------------------------
    # CHECK (c): 4-grid convergence (ppw=32,64,96,128, gamma_d=0.01, 200 cyc)
    #            Compare B3's OPEN inner BC vs REFLECTING inner BC (E[0]=0)!
    # -------------------------------------------------------------------------
    print("\n=== CHECK (c): 4-grid convergence (gamma_d=0.01, 200 cyc, open vs reflecting inner BC) ===")
    u3a_compare = {}
    for case_name, amax, rho_val in [("alpha27_rho1.2", 27.0, 1.2), ("alpha125_rho1.0_codex", 125.0, 1.0)]:
        L_p_c = 15.0 / (3.0 * (1.0 - amax ** (-1.0 / 3.0)))
        r_res_c = 3.0 * L_p_c * TWO_PI
        r_in_c = r_res_c * (amax ** (-1.0 / 3.0))
        xi_in_c = 11.0 * TWO_PI

        def a_fn_c(x, rr=r_res_c, ri=r_in_c, xi0=xi_in_c):
            r = np.maximum(ri + (x - xi0), ri)
            ar = (rr / r) ** 3
            t0_x, t1_x = 40.0 * TWO_PI, 47.0 * TWO_PI
            wr = np.ones_like(x)
            m = (x > t0_x) & (x < t1_x)
            wr[m] = 0.5 * (1.0 + np.cos(math.pi * (x[m] - t0_x) / (t1_x - t0_x)))
            wr[x >= t1_x] = 0.0
            return ar * wr

        def d_fn_open(x, rr=r_res_c, ri=r_in_c, xi0=xi_in_c, rv=rho_val):
            ar = a_fn_c(x, rr, ri, xi0)
            l0, l1 = 8.0 * TWO_PI, 11.0 * TWO_PI
            wl = np.ones_like(x)
            ml = (x > l0) & (x < l1)
            wl[ml] = 0.5 * (1.0 - np.cos(math.pi * (x[ml] - l0) / (l1 - l0)))
            wl[x <= l0] = 0.0
            return rv * ar * wl

        # Check B3's open BC across ppw=32,64,96,128
        b3_runs = {x["pts_per_lam"]: x for x in b3["upgrade3A_4grid_convergence"][case_name]["gamma_0.01"]["runs"]}
        rows_open = []
        for ppw in [32, 64, 96, 128]:
            r_o = solve_driven_fdtd(
                L_box_lam=64.0, ppw=ppw, cfl=0.35, alpha_fn=a_fn_c, D_fn=d_fn_open,
                gamma_d=0.01, n_cycles=260, meas_cycles=200, ramp_cycles=15.0,
                xi_probe_lam=52.0, inner_bc="open",
            )
            b3r = b3_runs[ppw]
            sf = r_o["spec_rect"]
            s3 = [w["f_fund"] for w in r_o["spec_3w"]]
            c3 = [w["f_cont"] for w in r_o["spec_3w"]]
            rows_open.append({
                "ppw": ppw,
                "A1_S": r_o["S_avg"], "B3_S": b3r["S_avg"],
                "A1_W1W2_diff": r_o["W1_W2_rel_diff"],
                "A1_fund": sf["f_fund"], "B3_fund": b3r["spec_full"]["f_fund"],
                "A1_cont": sf["f_cont"], "B3_cont": b3r["spec_full"]["f_true_cont_sub_plus_nonharm"],
                "A1_hann_cont": r_o["spec_hann"]["f_cont"],
                "A1_3w_fund": s3, "A1_3w_cont": c3, "A1_3w_S": r_o["S_3w"],
            })
            print(f"  [OPEN {case_name}] ppw={ppw:3d}: S A1={r_o['S_avg']:.1f} vs B3={b3r['S_avg']:.1f} | "
                  f"fund={sf['f_fund']*100:.2f}% (3w={[round(z*100,1) for z in s3]}) | "
                  f"cont={sf['f_cont']*100:.2f}% (B3={b3r['spec_full']['f_true_cont_sub_plus_nonharm']*100:.2f}%)")
        hi3 = rows_open[1:]
        s_sp = (max(x["A1_S"] for x in hi3) - min(x["A1_S"] for x in hi3)) / np.mean([x["A1_S"] for x in hi3])
        f_sp = max(x["A1_fund"] for x in hi3) - min(x["A1_fund"] for x in hi3)
        c_sp = max(x["A1_cont"] for x in hi3) - min(x["A1_cont"] for x in hi3)
        print(f"  ==> A1 OPEN ppw=64,96,128 spread: S={s_sp*100:.2f}%, fund={f_sp*100:.2f}pp, cont={c_sp*100:.2f}pp")

        # Also check reflecting inner wall E[0]=0 for alpha125_rho1.0_codex (Wave 2 geometry: r_in at x=0!)
        rows_refl = []
        if case_name == "alpha125_rho1.0_codex":
            def a_refl(x, rr=r_res_c, ri=r_in_c):
                r = ri + x
                ar = (rr / r) ** 3
                t0_x, t1_x = 40.0 * TWO_PI, 47.0 * TWO_PI
                wr = np.ones_like(x)
                m = (x > t0_x) & (x < t1_x)
                wr[m] = 0.5 * (1.0 + np.cos(math.pi * (x[m] - t0_x) / (t1_x - t0_x)))
                wr[x >= t1_x] = 0.0
                return ar * wr
            def d_refl(x, rv=rho_val):
                return rv * a_refl(x)
            for ppw in [32, 64, 96, 128]:
                rr_res = solve_driven_fdtd(
                    L_box_lam=64.0, ppw=ppw, cfl=0.35, alpha_fn=a_refl, D_fn=d_refl,
                    gamma_d=0.01, n_cycles=260, meas_cycles=200, ramp_cycles=15.0,
                    xi_probe_lam=52.0, inner_bc="reflecting",
                )
                rows_refl.append({
                    "ppw": ppw,
                    "S_avg": rr_res["S_avg"],
                    "fund": rr_res["spec_rect"]["f_fund"],
                    "cont": rr_res["spec_rect"]["f_cont"],
                })
                print(f"  [REFL {case_name}] ppw={ppw:3d}: S={rr_res['S_avg']:.1f}, fund={rr_res['spec_rect']['f_fund']*100:.2f}%, cont={rr_res['spec_rect']['f_cont']*100:.2f}%")

        u3a_compare[case_name] = {
            "open_runs": rows_open,
            "open_64_96_128_spread": {"S_rel": float(s_sp), "fund_pp": float(f_sp * 100), "cont_pp": float(c_sp * 100)},
            "reflecting_runs": rows_refl,
        }
    out["check_c"] = u3a_compare

    # -------------------------------------------------------------------------
    # CHECK (d): Gradient scale-similarity decay E_NL ~ L_p^-0.805 (L_p=5,15,45)
    # -------------------------------------------------------------------------
    print("\n=== CHECK (d): Gradient scale-similarity L_p / lambda_a in {5, 15, 45} (alpha_max=27, rho_D=1.0) ===")
    lp_vals = [5.0, 15.0, 45.0]
    u3b_compare = {}
    for gd, b3_key in [(0.0, "undamped_gamma0_sweep"), (0.01, "sweep")]:
        b3_lp_map = {x["L_p_lam"]: x for x in b3["upgrade3B_Lp_scale_similarity"][b3_key]}
        a1_rows = []
        for Lp_lam in lp_vals:
            L_box_lp, xp_lp, a_lp, d_lp, Lp_xi = make_dipole_Lp(Lp_lam, 27.0, 1.0)
            transit_cyc = int(math.ceil(1.5 * L_box_lp))
            n_cyc_lp = transit_cyc + (140 if gd == 0.0 else 160)
            m_cyc_lp = 120 if gd == 0.0 else 140
            S_wkb0 = 0.5 * math.pi * Lp_xi
            r_lp = solve_driven_fdtd(
                L_box_lam=L_box_lp, ppw=32, cfl=0.35, alpha_fn=a_lp, D_fn=d_lp,
                gamma_d=gd, n_cycles=n_cyc_lp, meas_cycles=m_cyc_lp, ramp_cycles=15.0,
                xi_probe_lam=xp_lp, inner_bc="open",
            )
            e_nl = r_lp["S_avg"] / S_wkb0
            b3_item = b3_lp_map[Lp_lam]["rho_1.0"] if gd == 0.0 else b3_lp_map[Lp_lam]["nonlinear"]["rho_1.0"]
            a1_rows.append({
                "L_p_lam": Lp_lam,
                "A1_S": r_lp["S_avg"], "B3_S": b3_item["S_avg"],
                "A1_E_NL": e_nl, "B3_E_NL": b3_item["E_NL_vs_WKB0"],
                "rel_diff": abs(r_lp["S_avg"] - b3_item["S_avg"]) / b3_item["S_avg"],
            })
            print(f"  [gd={gd:.2f}, Lp={Lp_lam:4.1f}] A1 S={r_lp['S_avg']:8.2f} (E_NL={e_nl:5.2f}x) vs "
                  f"B3 S={b3_item['S_avg']:8.2f} (E_NL={b3_item['E_NL_vs_WKB0']:5.2f}x) | diff={a1_rows[-1]['rel_diff']*100:.3f}%")
        lp_arr = np.array(lp_vals)
        s_arr = np.array([x["A1_S"] for x in a1_rows])
        e_arr = np.array([x["A1_E_NL"] for x in a1_rows])
        bS = float(np.polyfit(np.log(lp_arr), np.log(s_arr), 1)[0])
        bE = float(np.polyfit(np.log(lp_arr), np.log(e_arr), 1)[0])
        # Compute B3's 3-point fit on {5,15,45} for direct apples-to-apples comparison
        b3_e_arr = np.array([x["B3_E_NL"] for x in a1_rows])
        b3_bE_3pt = float(np.polyfit(np.log(lp_arr), np.log(b3_e_arr), 1)[0])
        print(f"  ==> 3-pt Power-law fit (gd={gd}): A1 S~Lp^{bS:+.3f}, E_NL~Lp^{bE:+.3f} (B3 3-pt E_NL~Lp^{b3_bE_3pt:+.3f})")
        u3b_compare[f"gamma_{gd}"] = {"rows": a1_rows, "A1_beta_S": bS, "A1_beta_E": bE, "B3_3pt_beta_E": b3_bE_3pt}
    out["check_d"] = u3b_compare

    out["runtime_s"] = round(time.time() - t0, 2)
    (OUT_DIR / "phase2_crosscheck.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved phase2_crosscheck.json in {out['runtime_s']}s")


if __name__ == "__main__":
    main()
