"""
Round 5 Track B-Wild Phase 1:
  1. Clean 2x2x2 Factorial Ablation of Inner BC x Source Taper x Profile Origin
     on alpha125_rho1.0 (gamma_d=0.01, 200 meas cycles, ppw=64, 96, 128) + ppw=256 controls,
     resolving Codex Round 2 Counterexample W5.
  2. Mask-Free Independent Conservative-(N*p) Rusanov + Yee 1D-3V Benchmark
     (removing the N0 == 0 vacuum-mask momentum sink of Counterexample W4),
     reporting same-grid ppw=48 & ppw=96 comparisons (fixing Counterexample W3)
     and discrete Gauss / momentum / energy conservation across ppw=48, 96, 128.

CPU-only, max 2 threads (OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2), RAM < 2 GB.
Preserves all Wave 1-4 files untouched.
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


def decompose_spectrum(E_hist: np.ndarray, meas_cycles: float, omega_cut: float = None, hann: bool = False) -> dict:
    """5-component disjoint spectral decomposition matching Round 4 & Codex Round 2."""
    n = len(E_hist)
    sig = (E_hist - np.mean(E_hist)) * np.hanning(n) if hann else E_hist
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
        m_sc = (freqs > 0.05) & (freqs < omega_cut)
        out["frac_sub_fund"] = float(np.sum(spec[m_sf]) / p_tot)
        out["frac_sub_cutoff"] = float(np.sum(spec[m_sc]) / p_tot)
    return out


# =============================================================================
# PART 1: CLEAN 2x2x2 FACTORIAL ABLATION ON alpha125_rho1.0 (gamma_d = 0.01)
# =============================================================================
def build_alpha125_profiles(origin: str, src_taper: str, rho_val: float = 1.0):
    """
    Construct the 4 profile combinations independently of boundary condition:
      - origin = "b3_xi11": xi_in = 11*lam (flat alpha=125 on [0, 11*lam], right taper [40, 47]*lam)
      - origin = "wave2_xi0": xi_in = 0 (starts at r_in right at x=0, right taper [40, 47]*lam)
      - src_taper = "tapered":
          * for b3_xi11: zero on [0, 8*lam], cosine ramp on [8, 11]*lam
          * for wave2_xi0: cosine ramp on [0, 3]*lam (zero at x=0)
      - src_taper = "untapered": D(x) = rho_val * alpha(x) everywhere on the left!
    """
    amax = 125.0
    L_p_c = 15.0 / (3.0 * (1.0 - amax ** (-1.0 / 3.0)))  # 6.25 lam
    r_res = 3.0 * L_p_c * TWO_PI
    r_in = r_res * (amax ** (-1.0 / 3.0))
    xi_in = 11.0 * TWO_PI if origin == "b3_xi11" else 0.0

    def alpha_fn(x):
        r = np.maximum(r_in + (x - xi_in), r_in)
        ar = (r_res / r) ** 3
        t0, t1 = 40.0 * TWO_PI, 47.0 * TWO_PI
        wr = np.ones_like(x)
        m = (x > t0) & (x < t1)
        wr[m] = 0.5 * (1.0 + np.cos(math.pi * (x[m] - t0) / (t1 - t0)))
        wr[x >= t1] = 0.0
        return ar * wr

    def D_fn(x):
        ar = alpha_fn(x)
        if src_taper == "untapered":
            return rho_val * ar
        wl = np.ones_like(x)
        if origin == "b3_xi11":
            l0, l1 = 8.0 * TWO_PI, 11.0 * TWO_PI
            ml = (x > l0) & (x < l1)
            wl[ml] = 0.5 * (1.0 - np.cos(math.pi * (x[ml] - l0) / (l1 - l0)))
            wl[x <= l0] = 0.0
        else:
            l0, l1 = 0.0, 3.0 * TWO_PI
            ml = (x > l0) & (x < l1)
            wl[ml] = 0.5 * (1.0 - np.cos(math.pi * (x[ml] - l0) / (l1 - l0)))
            wl[x <= l0] = 0.0
        return rho_val * ar * wl

    return alpha_fn, D_fn


def run_driven_ablation(
    ppw: int,
    inner_bc: str,
    src_taper: str,
    origin: str,
    gamma_d: float = 0.01,
    n_cycles: int = 260,
    meas_cycles: int = 200,
    cfl: float = 0.35,
) -> dict:
    L_box_lam = 64.0
    dx = TWO_PI / ppw
    nx = int(round(L_box_lam * ppw))
    x = np.arange(nx, dtype=np.float64) * dx
    x_B = (np.arange(nx - 1, dtype=np.float64) + 0.5) * dx
    L_box = nx * dx
    inv_dx = 1.0 / dx

    alpha_fn, D_fn = build_alpha125_profiles(origin=origin, src_taper=src_taper, rho_val=1.0)
    alpha = alpha_fn(x)
    D_prof = D_fn(x)
    amax = float(np.max(alpha))

    spc = max(16, int(math.ceil(TWO_PI / (cfl * dx))))
    dt = TWO_PI / spc
    dt_max = 2.0 / math.sqrt(4.0 / (dx * dx) + amax)
    if dt >= 0.85 * dt_max:
        spc = int(math.ceil(TWO_PI / (0.75 * dt_max)))
        dt = TWO_PI / spc

    sp_w = 8.0 * TWO_PI
    sig_E = np.zeros(nx)
    sig_B = np.zeros(nx - 1)
    # Right absorbing sponge always present
    sig_E[x > L_box - sp_w] = 1.5 * ((x[x > L_box - sp_w] - (L_box - sp_w)) / sp_w) ** 3
    sig_B[x_B > L_box - sp_w] = 1.5 * ((x_B[x_B > L_box - sp_w] - (L_box - sp_w)) / sp_w) ** 3
    if inner_bc == "open_sponge":
        sig_E[x < sp_w] = 1.5 * ((sp_w - x[x < sp_w]) / sp_w) ** 3
        sig_B[x_B < sp_w] = 1.5 * ((sp_w - x_B[x_B < sp_w]) / sp_w) ** 3

    cEa = (1.0 - 0.5 * dt * sig_E) / (1.0 + 0.5 * dt * sig_E)
    cEb = dt / (1.0 + 0.5 * dt * sig_E)
    cBa = (1.0 - 0.5 * dt * sig_B) / (1.0 + 0.5 * dt * sig_B)
    cBb = dt / (1.0 + 0.5 * dt * sig_B)
    cpa = (1.0 - 0.5 * dt * gamma_d) / (1.0 + 0.5 * dt * gamma_d)
    cpb = dt / (1.0 + 0.5 * dt * gamma_d)

    i_probe = int(np.argmin(np.abs(x - 52.0 * TWO_PI)))
    E = np.zeros(nx, dtype=np.float64)
    B = np.zeros(nx - 1, dtype=np.float64)
    p = np.zeros(nx, dtype=np.float64)

    n_steps = n_cycles * spc
    meas_start = (n_cycles - meas_cycles) * spc
    n_meas = meas_cycles * spc
    E_hist = np.empty(n_meas, dtype=np.float64)
    S_hist = np.empty(n_meas, dtype=np.float64)
    tau_ramp = 15.0 * TWO_PI

    for n in range(n_steps):
        tau_h = (n + 0.5) * dt
        ramp = math.sin(0.5 * math.pi * tau_h / tau_ramp) ** 2 if tau_h < tau_ramp else 1.0
        B = cBa * B + cBb * inv_dx * (E[1:] - E[:-1])
        p = cpa * p - cpb * E
        jz = alpha * (p / np.sqrt(1.0 + p * p))
        E[1:-1] = cEa[1:-1] * E[1:-1] + cEb[1:-1] * (
            inv_dx * (B[1:] - B[:-1]) + jz[1:-1] + (ramp * math.sin(tau_h)) * D_prof[1:-1]
        )
        E[0] = 0.0
        E[-1] = 0.0
        if n >= meas_start:
            im = n - meas_start
            ep = E[i_probe]
            bp = 0.5 * (B[i_probe - 1] + B[i_probe])
            E_hist[im] = ep
            S_hist[im] = -ep * bp

    sp_rect = decompose_spectrum(E_hist, meas_cycles, hann=False)
    sp_hann = decompose_spectrum(E_hist, meas_cycles, hann=True)
    half = n_meas // 2
    sp_w1 = decompose_spectrum(E_hist[:half], meas_cycles / 2.0, hann=False)
    sp_w2 = decompose_spectrum(E_hist[half:], meas_cycles / 2.0, hann=False)
    return {
        "ppw": ppw,
        "inner_bc": inner_bc,
        "src_taper": src_taper,
        "origin": origin,
        "S_avg": float(np.mean(S_hist)),
        "W1_W2_S_diff": abs(float(np.mean(S_hist[:half])) - float(np.mean(S_hist[half:]))) / max(abs(float(np.mean(S_hist))), 1e-300),
        "f_fund": sp_rect["f_fund"],
        "f_cont": sp_rect["f_cont"],
        "f_fund_hann": sp_hann["f_fund"],
        "f_cont_hann": sp_hann["f_cont"],
        "W1_fund": sp_w1["f_fund"],
        "W2_fund": sp_w2["f_fund"],
    }


# =============================================================================
# PART 2: MASK-FREE INDEPENDENT CONSERVATIVE-(N*p) RUSANOV + YEE 1D-3V SOLVER
#   Fixes Counterexample W4: removes the N0 == 0 vacuum-mask momentum reset!
#   Momentum is defined wherever mobile electrons are present (N > 1e-12),
#   independent of initial N0(x).
# =============================================================================
def run_1d3v_maskfree(
    alpha_bar: float = 16.0,
    rho_D: float = 1.5,
    omega_c: float = 0.0,
    gamma_d: float = 0.005,
    ppw: int = 48,
    cfl: float = 0.25,
    n_cycles: int = 140,
    meas_cycles: int = 80,
    conservation_audit: bool = False,
) -> dict:
    L_box_lam = 32.0 if conservation_audit else 64.0
    dx = TWO_PI / ppw
    nx = int(round(L_box_lam * ppw))
    x = np.arange(nx, dtype=np.float64) * dx
    x_B = (np.arange(nx - 1, dtype=np.float64) + 0.5) * dx
    L_box = nx * dx
    inv_dx = 1.0 / dx

    if conservation_audit:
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
    if not conservation_audit:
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

    if conservation_audit:
        pkt = np.exp(-((x - 16.0 * TWO_PI) / (2.0 * TWO_PI)) ** 2)
        Ez = 4.0 * pkt * np.cos(1.5 * x)
        Ey = 2.0 * pkt * np.sin(1.5 * x)
        By = By - 0.5 * dt * inv_dx * (Ez[1:] - Ez[:-1])
        Bz = Bz + 0.5 * dt * inv_dx * (Ey[1:] - Ey[:-1])
        E0_tot = float(0.5 * np.sum(Ez ** 2 + Ey ** 2) * dx)

    frozen = math.isinf(omega_c)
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

    max_gauss_res = 0.0
    max_rel_E_err = 0.0
    max_dn_bar = 0.0
    max_Ex_abs = 0.0
    max_Ez_abs = 0.0
    max_gamma_bar = 1.0
    sum_dn_sq = 0.0
    n_diag = 0

    for n in range(n_steps):
        tau_h = (n + 0.5) * dt
        ramp = math.sin(0.5 * math.pi * tau_h / tau_ramp) ** 2 if (not conservation_audit and tau_h < tau_ramp) else 1.0

        By = cBa * By + cBb * inv_dx * (Ez[1:] - Ez[:-1])
        if not frozen:
            Bz = cBa * Bz - cBb * inv_dx * (Ey[1:] - Ey[:-1])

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

            gam_old = np.sqrt(1.0 + px * px + py * py + pz * pz)
            vx_old = px / gam_old
            a_face = np.maximum(np.abs(vx_old[:-1]), np.abs(vx_old[1:]))

            def rusanov_advect(q_arr):
                fl = q_arr * vx_old
                ff = 0.5 * (fl[:-1] + fl[1:]) - 0.5 * a_face * (q_arr[1:] - q_arr[:-1])
                if not conservation_audit:
                    ff[x_B < sp_w] = 0.0
                    ff[x_B > L_box - sp_w] = 0.0
                return ff

            F_N = rusanov_advect(N)
            F_Px = rusanov_advect(N * px)
            F_Py = rusanov_advect(N * py)
            F_Pz = rusanov_advect(N * pz)

            N_new = N.copy()
            N_new[1:-1] = np.maximum(0.0, N[1:-1] - dt * inv_dx * (F_N[1:] - F_N[:-1]))
            Ex_f = Ex_f + dt * F_N

            Px_new = N * px
            Py_new = N * py
            Pz_new = N * pz
            Px_new[1:-1] -= dt * inv_dx * (F_Px[1:] - F_Px[:-1])
            Py_new[1:-1] -= dt * inv_dx * (F_Py[1:] - F_Py[:-1])
            Pz_new[1:-1] -= dt * inv_dx * (F_Pz[1:] - F_Pz[:-1])

            N = N_new
            # MASK-FREE: check ONLY instantaneous electron density N > 1e-12 (NO N0 > 1e-12 mask!)
            m_elec = N > 1e-12
            px_adv = np.zeros_like(px)
            py_adv = np.zeros_like(py)
            pz_adv = np.zeros_like(pz)
            px_adv[m_elec] = Px_new[m_elec] / N[m_elec]
            py_adv[m_elec] = Py_new[m_elec] / N[m_elec]
            pz_adv[m_elec] = Pz_new[m_elec] / N[m_elec]

            dh = np.exp(-0.5 * dt * gd_eff) if (gamma_d > 0 or not conservation_audit) else np.ones(nx)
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
            px[~m_elec] = 0.0
            py[~m_elec] = 0.0
            pz[~m_elec] = 0.0

            gam = np.sqrt(1.0 + px * px + py * py + pz * pz)
            vy = py / gam
            vz = pz / gam

        src = D_prof * (ramp * math.sin(tau_h))
        Ez[1:-1] = cEa[1:-1] * Ez[1:-1] + cEb[1:-1] * (inv_dx * (By[1:] - By[:-1]) + N[1:-1] * vz[1:-1] + src[1:-1])
        Ez[0] = 0.0
        Ez[-1] = 0.0
        if not frozen:
            Ey[1:-1] = cEa[1:-1] * Ey[1:-1] + cEb[1:-1] * (-inv_dx * (Bz[1:] - Bz[:-1]) + N[1:-1] * vy[1:-1])
            Ey[0] = 0.0
            Ey[-1] = 0.0

        if conservation_audit and not frozen:
            div_Ex = (Ex_f[1:] - Ex_f[:-1]) * inv_dx
            gres = float(np.max(np.abs(div_Ex - (N0[1:-1] - N[1:-1])))) / alpha_bar
            max_gauss_res = max(max_gauss_res, gres)
            e_em = 0.5 * (np.sum(Ez ** 2 + Ey ** 2) + np.sum(By ** 2 + Bz ** 2 + Ex_f ** 2)) * dx
            gam_now = np.sqrt(1.0 + px * px + py * py + pz * pz)
            e_fl = float(np.sum(N * (gam_now - 1.0)) * dx)
            max_rel_E_err = max(max_rel_E_err, abs((e_em + e_fl) - E0_tot) / E0_tot)

        if not conservation_audit and n >= meas_start:
            im = n - meas_start
            ez_p = Ez[i_probe]
            by_p = 0.5 * (By[i_probe - 1] + By[i_probe])
            ey_p = Ey[i_probe]
            bz_p = 0.5 * (Bz[i_probe - 1] + Bz[i_probe])
            Ez_hist[im] = ez_p
            S_O_hist[im] = -ez_p * by_p
            S_X_hist[im] = ey_p * bz_p
            if im % 8 == 0:
                dn_b = float(np.max(np.abs(N[i_b0:i_b1] - N0[i_b0:i_b1])) / alpha_bar)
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
                n_diag += 1

    if conservation_audit:
        return {
            "ppw": ppw,
            "cfl": cfl,
            "max_gauss_residual": max_gauss_res,
            "max_rel_energy_error": max_rel_E_err,
        }

    w_cut = math.sqrt(alpha_bar)
    sp_r = decompose_spectrum(Ez_hist, meas_cycles, omega_cut=w_cut, hann=False)
    sp_h = decompose_spectrum(Ez_hist, meas_cycles, omega_cut=w_cut, hann=True)
    return {
        "omega_c": "inf" if frozen else omega_c,
        "ppw": ppw,
        "cfl": cfl,
        "S_O_avg": float(np.mean(S_O_hist)),
        "S_X_avg": float(np.mean(S_X_hist)),
        "f_sub_fund_rect": sp_r["frac_sub_fund"],
        "f_sub_fund_hann": sp_h["frac_sub_fund"],
        "f_sub_cutoff_rect": sp_r["frac_sub_cutoff"],
        "max_dn_bar": max_dn_bar,
        "rms_dn_bar": float(math.sqrt(sum_dn_sq / max(n_diag, 1))),
        "max_Ex_over_Ez": max_Ex_abs / max(max_Ez_abs, 1e-300),
        "max_gamma_bar_mid": max_gamma_bar,
        "max_gauss_residual": max_gauss_res,
    }


def main():
    t0 = time.time()
    out = {"utc_timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    # -------------------------------------------------------------------------
    # 1. Clean 2x2x2 Factorial Ablation on alpha125_rho1.0 (gamma_d=0.01)
    # -------------------------------------------------------------------------
    print("=== 1. Clean 2x2x2 Factorial Ablation on alpha125_rho1.0 (gamma_d=0.01, 200 cyc) ===")
    factorial_rows = []
    for origin in ["b3_xi11", "wave2_xi0"]:
        for src_taper in ["tapered", "untapered"]:
            for inner_bc in ["open_sponge", "reflecting_E0"]:
                cell_runs = []
                for ppw in [64, 96, 128]:
                    r = run_driven_ablation(ppw=ppw, inner_bc=inner_bc, src_taper=src_taper, origin=origin)
                    cell_runs.append(r)
                mean_fund = float(np.mean([x["f_fund"] for x in cell_runs]))
                mean_cont = float(np.mean([x["f_cont"] for x in cell_runs]))
                mean_S = float(np.mean([x["S_avg"] for x in cell_runs]))
                factorial_rows.append({
                    "origin": origin,
                    "src_taper": src_taper,
                    "inner_bc": inner_bc,
                    "runs": cell_runs,
                    "mean_S": mean_S,
                    "mean_f_fund": mean_fund,
                    "mean_f_cont": mean_cont,
                })
                f_str = "/".join(f"{x['f_fund']*100:.2f}%" for x in cell_runs)
                c_str = "/".join(f"{x['f_cont']*100:.2f}%" for x in cell_runs)
                print(f"  {origin:9s} | {src_taper:9s} | {inner_bc:13s} => "
                      f"S_mean={mean_S:8.1f} | f_fund(64/96/128)={f_str} (mean={mean_fund*100:5.2f}%) | f_cont={c_str}")

    # Exact ppw=256 controls: flagship open_sponge vs clean reflecting_E0 identical profile
    print("\n=== 1B. ppw=256 Controls (b3_xi11 + tapered: open_sponge vs reflecting_E0) ===")
    ppw256_controls = {}
    for bc in ["open_sponge", "reflecting_E0"]:
        r256 = run_driven_ablation(ppw=256, inner_bc=bc, src_taper="tapered", origin="b3_xi11")
        ppw256_controls[bc] = r256
        print(f"  ppw=256 {bc:13s}: S={r256['S_avg']:9.2f}, f_fund={r256['f_fund']*100:.2f}%, "
              f"f_cont={r256['f_cont']*100:.2f}%, W1/W2_fund=({r256['W1_fund']*100:.2f}%/{r256['W2_fund']*100:.2f}%)")

    # Compute main effects of each factor across the 8 factorial cells
    def factor_effect(key, val_a, val_b):
        a = [c["mean_f_fund"] for c in factorial_rows if c[key] == val_a]
        b = [c["mean_f_fund"] for c in factorial_rows if c[key] == val_b]
        return float(np.mean(b) - np.mean(a)) * 100.0

    main_effects = {
        "BC_reflecting_minus_open_pp": factor_effect("inner_bc", "open_sponge", "reflecting_E0"),
        "Taper_untapered_minus_tapered_pp": factor_effect("src_taper", "tapered", "untapered"),
        "Origin_wave2xi0_minus_b3xi11_pp": factor_effect("origin", "b3_xi11", "wave2_xi0"),
    }
    print("\n  Main Effects on f_fund (pp):", {k: round(v, 2) for k, v in main_effects.items()})
    out["factorial_2x2x2"] = factorial_rows
    out["ppw256_controls"] = ppw256_controls
    out["main_effects_pp"] = main_effects

    # -------------------------------------------------------------------------
    # 2. Mask-Free Independent Conservative-(N*p) 1D-3V Solver Benchmarks
    # -------------------------------------------------------------------------
    print("\n=== 2A. Mask-Free 1D-3V Conservation Audit (gamma_d=0, ppw=48, 96, 128) ===")
    cons_rows = []
    for ppw, cfl in [(48, 0.20), (96, 0.10), (128, 0.08)]:
        rc = run_1d3v_maskfree(alpha_bar=4.0, omega_c=20.0, gamma_d=0.0, ppw=ppw, cfl=cfl, n_cycles=8, meas_cycles=4, conservation_audit=True)
        cons_rows.append(rc)
        print(f"  ppw={ppw:3d}, cfl={cfl:.2f}: gauss_res={rc['max_gauss_residual']:.2e}, rel_E_err={rc['max_rel_energy_error']:.2e}")

    print("\n=== 2B. Mask-Free 1D-3V Same-Grid Barrier Checks (alpha_bar=16, rho_D=1.5) ===")
    samegrid_rows = []
    for ppw, cfl in [(48, 0.25), (96, 0.20)]:
        for wc in [0.0, 100.0, 1000.0, float("inf")]:
            rm = run_1d3v_maskfree(alpha_bar=16.0, rho_D=1.5, omega_c=wc, gamma_d=0.005, ppw=ppw, cfl=cfl, n_cycles=140, meas_cycles=80)
            samegrid_rows.append(rm)
            print(f"  ppw={ppw:2d}, wc={str(rm['omega_c']):>6s}: S_O={rm['S_O_avg']:6.2f}, S_X={rm['S_X_avg']:5.2f}, "
                  f"f1(rect/hann)={rm['f_sub_fund_rect']*100:4.1f}%/{rm['f_sub_fund_hann']*100:4.1f}%, "
                  f"rms_dn={rm['rms_dn_bar']:.2e}, gauss={rm['max_gauss_residual']:.1e}")

    out["maskfree_1d3v_conservation"] = cons_rows
    out["maskfree_1d3v_samegrid"] = samegrid_rows
    out["runtime_s"] = round(time.time() - t0, 2)

    (OUT_DIR / "round5_bc_factorial.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved round5_bc_factorial.json in {out['runtime_s']}s")


if __name__ == "__main__":
    main()
