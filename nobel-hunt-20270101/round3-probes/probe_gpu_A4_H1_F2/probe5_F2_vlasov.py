import gc
import json
import math
import os
import time
from datetime import datetime, timezone

import numpy as np
import torch

OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe_gpu_A4_H1_F2"
os.makedirs(OUT_DIR, exist_ok=True)


def make_1d2v_grid(nx=64, nv=128, k0=0.5, vmax=6.5, device="cuda"):
    L = 2.0 * math.pi / k0
    dx = L / nx
    x = torch.arange(nx, device=device, dtype=torch.float64) * dx

    dv = 2.0 * vmax / nv
    v = -vmax + torch.arange(nv, device=device, dtype=torch.float64) * dv

    kx = 2.0 * math.pi * torch.fft.rfftfreq(nx, d=dx, device=device, dtype=torch.float64)
    kv = 2.0 * math.pi * torch.fft.rfftfreq(nv, d=dv, device=device, dtype=torch.float64)
    return {
        "nx": nx, "nv": nv, "k0": k0, "L": L, "dx": dx, "vmax": vmax, "dv": dv,
        "x": x, "v": v, "kx": kx, "kv": kv,
    }


def step_x_advect(f, dt, g):
    # f: (nx, nv1, nv2) -> advect x by v1 * dt
    # phase: exp(-i * kx[:, None, None] * v1[None, :, None] * dt)
    fk = torch.fft.rfft(f, dim=0)
    phase = torch.exp(-1j * g["kx"][:, None, None] * g["v"][None, :, None] * dt)
    return torch.fft.irfft(fk * phase, n=g["nx"], dim=0)


def step_v1_accel(f, a_x, dt, g):
    # f: (nx, nv1, nv2), a_x: (nx,) -> advect v1 by a_x * dt
    fk = torch.fft.rfft(f, dim=1)
    phase = torch.exp(-1j * a_x[:, None, None] * g["kv"][None, :, None] * dt)
    return torch.fft.irfft(fk * phase, n=g["nv"], dim=1)


def step_larmor_rot(f, theta, g):
    # Exact 3-shear spectral rotation by angle theta = B * dt:
    # df/dt + B (v2 df/dv1 - v1 df/dv2) = 0
    # Characteristics: v1' = v1 cos + v2 sin, v2' = -v1 sin + v2 cos
    # Three-shear decomposition:
    #   S1: v1 -> v1 + tan(theta/2) * v2   (advect v1 by +tan(theta/2)*v2)
    #   S2: v2 -> v2 - sin(theta) * v1     (advect v2 by -sin(theta)*v1)
    #   S3: v1 -> v1 + tan(theta/2) * v2
    if abs(theta) < 1e-15:
        return f
    t_half = math.tan(0.5 * theta)
    s_th = math.sin(theta)

    # Shear 1 along v1 (dim=1)
    fk = torch.fft.rfft(f, dim=1)
    p1 = torch.exp(-1j * (t_half * g["v"][None, None, :]) * g["kv"][None, :, None])
    f = torch.fft.irfft(fk * p1, n=g["nv"], dim=1)

    # Shear 2 along v2 (dim=2)
    fk = torch.fft.rfft(f, dim=2)
    p2 = torch.exp(+1j * (s_th * g["v"][None, :, None]) * g["kv"][None, None, :])
    f = torch.fft.irfft(fk * p2, n=g["nv"], dim=2)

    # Shear 3 along v1 (dim=1)
    fk = torch.fft.rfft(f, dim=1)
    f = torch.fft.irfft(fk * p1, n=g["nv"], dim=1)
    return f


def compute_electric_field(f, g):
    # rho(x) = sum_{v1,v2} f * dv^2
    # d_x a = rho - 1  => i kx a_hat = rho_hat => a_hat = -i rho_hat / kx (kx > 0)
    rho = f.sum(dim=(1, 2)) * (g["dv"] ** 2)
    rho_k = torch.fft.rfft(rho)
    a_k = torch.zeros_like(rho_k)
    a_k[1:] = -1j * rho_k[1:] / g["kx"][1:]
    a_x = torch.fft.irfft(a_k, n=g["nx"])
    return a_x, a_k, rho_k


def diagnostics(f, a_x, a_k, g):
    v1 = g["v"][None, :, None]
    v2 = g["v"][None, None, :]
    dxdv2 = g["dx"] * (g["dv"] ** 2)
    mass = (f.sum() * dxdv2).item()
    kin = (0.5 * (f * (v1 * v1 + v2 * v2)).sum() * dxdv2).item()
    pot = (0.5 * (a_x * a_x).sum() * g["dx"]).item()
    l2 = math.sqrt((f * f).sum().item() * dxdv2)
    # Fourier amplitude of mode k0 (index 1), 2k0 (index 2), 3k0 (index 3)
    # Normalized as physical cosine/sine mode amplitude = 2*|a_k|/nx
    ek1 = (2.0 * torch.abs(a_k[1]) / g["nx"]).item()
    ek2 = (2.0 * torch.abs(a_k[2]) / g["nx"]).item()
    ek3 = (2.0 * torch.abs(a_k[3]) / g["nx"]).item()
    # High-k velocity filamentation energy fraction (top 25% of kv1 modes)
    fv_k = torch.fft.rfft(f, dim=1)
    pwr = (fv_k.real ** 2 + fv_k.imag ** 2).sum(dim=(0, 2))
    hi_cut = int(0.75 * pwr.shape[0])
    hi_frac = (pwr[hi_cut:].sum() / (pwr.sum() + 1e-30)).item()
    return {
        "mass": mass, "kin": kin, "pot": pot, "etot": kin + pot, "l2": l2,
        "ek1": ek1, "ek2": ek2, "ek3": ek3, "v_hi_frac": hi_frac,
    }


def bernstein_dispersion_roots(k, B, n_modes=5):
    # Solve exact linear 1D2V magnetized VP dispersion relation:
    # D(w) = 1 + (1/k^2) * [1 - sum_{n=-inf}^{inf} (w / (w - n*B)) * exp(-lam) * I_n(lam)] = 0
    # where lam = k^2 / B^2 (since thermal speed v_th = 1).
    from scipy.special import ive  # exp(-lam) * I_n(lam) without overflow!
    from scipy.optimize import brentq

    lam = (k / B) ** 2
    n_max = max(60, int(lam + 40))
    ns = np.arange(-n_max, n_max + 1)
    weights = ive(ns, lam)  # = exp(-lam) * I_n(lam)

    def D(w):
        return 1.0 + (1.0 / (k * k)) * (1.0 - np.sum(weights * w / (w - ns * B)))

    roots = []
    for m in range(1, n_modes + 1):
        # Between m*B and (m+1)*B, D(w) goes from -inf (at m*B+) to +inf (at (m+1)*B-)
        lo = m * B + 1e-7 * B
        hi = (m + 1) * B - 1e-7 * B
        try:
            r = brentq(D, lo, hi, xtol=1e-12)
            roots.append(float(r))
        except Exception:
            pass
    return roots


YOSHIDA_W1 = 1.0 / (2.0 - 2.0 ** (1.0 / 3.0))
YOSHIDA_W0 = 1.0 - 2.0 * YOSHIDA_W1


def strang_step(f, B, dt, g, free_streaming=False):
    f = step_x_advect(f, 0.5 * dt, g)
    f = step_larmor_rot(f, 0.5 * B * dt, g)
    if not free_streaming:
        a_x, _, _ = compute_electric_field(f, g)
        f = step_v1_accel(f, a_x, dt, g)
    f = step_larmor_rot(f, 0.5 * B * dt, g)
    f = step_x_advect(f, 0.5 * dt, g)
    return f


def yoshida4_step(f, B, dt, g, free_streaming=False):
    f = strang_step(f, B, YOSHIDA_W1 * dt, g, free_streaming=free_streaming)
    f = strang_step(f, B, YOSHIDA_W0 * dt, g, free_streaming=free_streaming)
    f = strang_step(f, B, YOSHIDA_W1 * dt, g, free_streaming=free_streaming)
    return f


def run_vlasov_case(B, eps, n_periods=15, steps_per_period=64, free_streaming=False, g=None):
    # Initial condition: f(0, x, v1, v2) = (1 + eps * cos(k0 * x)) * (1/(2*pi)) * exp(-(v1^2+v2^2)/2)
    v1 = g["v"][None, :, None]
    v2 = g["v"][None, None, :]
    mu = (1.0 / (2.0 * math.pi)) * torch.exp(-0.5 * (v1 * v1 + v2 * v2))
    # Normalize discrete Maxwellian so sum(mu)*dv^2 == 1 to machine precision
    mu = mu / (mu.sum() * (g["dv"] ** 2))
    f = (1.0 + eps * torch.cos(g["k0"] * g["x"])[:, None, None]) * mu

    Tc = 2.0 * math.pi / B
    dt = Tc / steps_per_period
    n_steps = n_periods * steps_per_period

    a_x, a_k, rho_k = compute_electric_field(f, g)
    d0 = diagnostics(f, a_x, a_k, g)

    # Record time series of ek1, ek2, ek3, rho1
    ts = [0.0]
    ek1_hist = [d0["ek1"]]
    ek2_hist = [d0["ek2"]]
    ek3_hist = [d0["ek3"]]
    rho1_hist = [(2.0 * torch.abs(rho_k[1]) / g["nx"]).item()]

    torch.cuda.synchronize()
    t0 = time.perf_counter()

    max_rel_dE = 0.0
    max_rel_dL2 = 0.0
    max_v_hi = d0["v_hi_frac"]
    e_pert0 = max(d0["pot"], 1e-30)

    for step in range(1, n_steps + 1):
        # 4th-order symplectic Yoshida composition of symmetric Strang steps
        f = yoshida4_step(f, B, dt, g, free_streaming=free_streaming)

        # Sample diagnostics at every step (cheap)
        a_x, a_k, rho_k = compute_electric_field(f, g)
        ts.append(step * dt)
        ek1_hist.append((2.0 * torch.abs(a_k[1]) / g["nx"]).item())
        ek2_hist.append((2.0 * torch.abs(a_k[2]) / g["nx"]).item())
        ek3_hist.append((2.0 * torch.abs(a_k[3]) / g["nx"]).item())
        rho1_hist.append((2.0 * torch.abs(rho_k[1]) / g["nx"]).item())

        if step % steps_per_period == 0 or step == n_steps:
            di = diagnostics(f, a_x, a_k, g)
            rel_dE = abs(di["etot"] - d0["etot"]) / e_pert0
            rel_dL2 = abs(di["l2"] - d0["l2"]) / d0["l2"]
            max_rel_dE = max(max_rel_dE, rel_dE)
            max_rel_dL2 = max(max_rel_dL2, rel_dL2)
            max_v_hi = max(max_v_hi, di["v_hi_frac"])

    torch.cuda.synchronize()
    wall_s = time.perf_counter() - t0
    dfin = diagnostics(f, a_x, a_k, g)

    # Extract exact period-by-period values at t_n = n * Tc AND local peak near t_n
    ek1_arr = np.array(ek1_hist)
    ts_arr = np.array(ts)
    ek0 = ek1_arr[0]
    exact_tn_ratios = []
    window_peak_ratios = []
    for n in range(1, n_periods + 1):
        idx = n * steps_per_period
        exact_tn_ratios.append(float(ek1_arr[idx] / ek0))
        w_lo = max(0, idx - steps_per_period // 2)
        w_hi = min(len(ek1_arr), idx + steps_per_period // 2 + 1)
        window_peak_ratios.append(float(ek1_arr[w_lo:w_hi].max() / ek0))

    # Dominant spectral frequencies of Re(a_k[1]) would need signed a_k; we use ek1 envelope & FFT
    # Also compute FFT of ek1_arr - mean for frequency check
    del f, a_x, a_k, rho_k
    return {
        "B": B, "eps": eps, "n_periods": n_periods, "steps_per_period": steps_per_period,
        "dt": dt, "n_steps": n_steps, "free_streaming": free_streaming,
        "wall_s": round(wall_s, 3),
        "ms_per_step": round(1000.0 * wall_s / n_steps, 3),
        "ek1_t0": ek0,
        "exact_tn_ratios": [round(x, 6) for x in exact_tn_ratios],
        "window_peak_ratios": [round(x, 6) for x in window_peak_ratios],
        "max_ek2_over_ek1_0": round(float(max(ek2_hist) / ek0), 6),
        "max_ek3_over_ek1_0": round(float(max(ek3_hist) / ek0), 6),
        "max_rel_dE_over_Epot0": float(f"{max_rel_dE:.3e}"),
        "max_rel_dL2": float(f"{max_rel_dL2:.3e}"),
        "rel_dmass": float(f"{abs(dfin['mass'] - d0['mass']) / d0['mass']:.3e}"),
        "final_v_hi_frac": float(f"{dfin['v_hi_frac']:.3e}"),
        "max_v_hi_frac": float(f"{max_v_hi:.3e}"),
        "ek1_series": ek1_arr.tolist(),
    }


def measure_linear_bernstein_spectrum(B, g, n_periods=20, steps_per_period=64):
    # Track signed real part Re(a_k[1]) at eps = 1e-7 to compare FFT peaks against exact Bernstein roots!
    v1 = g["v"][None, :, None]
    v2 = g["v"][None, None, :]
    mu = (1.0 / (2.0 * math.pi)) * torch.exp(-0.5 * (v1 * v1 + v2 * v2))
    mu = mu / (mu.sum() * (g["dv"] ** 2))
    eps = 1e-7
    f = (1.0 + eps * torch.cos(g["k0"] * g["x"])[:, None, None]) * mu

    Tc = 2.0 * math.pi / B
    dt = Tc / steps_per_period
    n_steps = n_periods * steps_per_period
    sig = np.zeros(n_steps + 1, dtype=np.float64)
    _, a_k, _ = compute_electric_field(f, g)
    sig[0] = (2.0 * a_k[1].imag / g["nx"]).item()  # sin(k0 x) mode is pure imag in rfft!

    for s in range(1, n_steps + 1):
        f = yoshida4_step(f, B, dt, g, free_streaming=False)
        _, a_k, _ = compute_electric_field(f, g)
        sig[s] = (2.0 * a_k[1].imag / g["nx"]).item()

    # Zero-padded windowed FFT to extract Bernstein frequencies with high resolution
    win = np.hanning(len(sig))
    n_pad = 16 * len(sig)
    spec = np.abs(np.fft.rfft(sig * win, n=n_pad))
    freqs = 2.0 * math.pi * np.fft.rfftfreq(n_pad, d=dt)

    # Local maxima above 3% of max
    thresh = 0.03 * spec.max()
    peaks = []
    for i in range(1, len(spec) - 1):
        if spec[i] > thresh and spec[i] > spec[i - 1] and spec[i] > spec[i + 1]:
            peaks.append((float(freqs[i]), float(spec[i] / spec.max())))

    analytic = bernstein_dispersion_roots(g["k0"], B, n_modes=6)
    matched = []
    for r in analytic:
        if not peaks:
            continue
        best = min(peaks, key=lambda p: abs(p[0] - r))
        if abs(best[0] - r) < 0.15 * B:
            matched.append({
                "analytic_omega": round(r, 6),
                "measured_omega": round(best[0], 6),
                "abs_err": round(abs(best[0] - r), 6),
                "rel_err": float(f"{abs(best[0] - r) / r:.3e}"),
                "rel_amp": round(best[1], 4),
            })
    del f
    return {"B": B, "analytic_roots": [round(x, 6) for x in analytic], "matched_peaks": matched, "all_peaks": peaks[:8]}


def main():
    gc.collect()
    torch.cuda.empty_cache()
    torch.cuda.reset_peak_memory_stats()

    g = make_1d2v_grid(nx=64, nv=128, k0=0.5, vmax=6.5, device="cuda")

    print("=== PROBE 5 (F2): 1D2V Magnetized Vlasov-Poisson FP64 on RTX 5080 ===", flush=True)
    # 1. Exact free-streaming cyclotron recurrence check (machine-precision 3-shear rotation validation)
    fs_check_05 = run_vlasov_case(B=0.5, eps=1e-6, n_periods=5, steps_per_period=64, free_streaming=True, g=g)
    fs_err = max(abs(r - 1.0) for r in fs_check_05["exact_tn_ratios"])
    print(f"  [Free-streaming recurrence B=0.5] max|E(t_n)/E(0) - 1| = {fs_err:.3e}, dL2={fs_check_05['max_rel_dL2']}", flush=True)

    # 2. Linear Bernstein dispersion verification for B=0.5 and B=0.25
    spec_05 = measure_linear_bernstein_spectrum(B=0.5, g=g, n_periods=20, steps_per_period=64)
    spec_025 = measure_linear_bernstein_spectrum(B=0.25, g=g, n_periods=16, steps_per_period=128)
    print(f"  [Linear Bernstein B=0.5] matched={spec_05['matched_peaks']}", flush=True)
    print(f"  [Linear Bernstein B=0.25] matched={spec_025['matched_peaks']}", flush=True)

    # 3. Linear (eps=1e-6) vs Nonlinear (eps=1e-3, 1e-2, 5e-2) over 15 cyclotron periods!
    runs = {}
    for B, spp in [(0.5, 64), (0.25, 128)]:
        lin = run_vlasov_case(B=B, eps=1e-6, n_periods=15, steps_per_period=spp, free_streaming=False, g=g)
        lin_arr = np.array(lin["ek1_series"]) / lin["ek1_t0"]
        runs[f"B{B}_eps1e-6"] = {k: v for k, v in lin.items() if k != "ek1_series"}
        print(f"  [B={B} eps=1e-6] peaks(1,5,10,15)={[lin['window_peak_ratios'][i] for i in (0,4,9,14)]} wall={lin['wall_s']}s dE={lin['max_rel_dE_over_Epot0']} v_hi={lin['final_v_hi_frac']}", flush=True)

        for eps in [1e-3, 1e-2, 5e-2]:
            nl = run_vlasov_case(B=B, eps=eps, n_periods=15, steps_per_period=spp, free_streaming=False, g=g)
            nl_arr = np.array(nl["ek1_series"]) / nl["ek1_t0"]
            # Normalized L_inf and L2 deviation from exact linear evolution
            max_dev = float(np.max(np.abs(nl_arr - lin_arr)))
            rms_dev_last5 = float(np.sqrt(np.mean((nl_arr[-5*spp:] - lin_arr[-5*spp:]) ** 2)))
            mean_peak_ratio_last5 = float(np.mean(nl["window_peak_ratios"][-5:]) / np.mean(lin["window_peak_ratios"][-5:]))
            rec = {k: v for k, v in nl.items() if k != "ek1_series"}
            rec["max_dev_from_linear"] = round(max_dev, 6)
            rec["rms_dev_last5_periods"] = round(rms_dev_last5, 6)
            rec["nl_over_lin_peak_last5"] = round(mean_peak_ratio_last5, 6)
            runs[f"B{B}_eps{eps}"] = rec
            print(
                f"  [B={B} eps={eps}] peaks(1,5,10,15)={[nl['window_peak_ratios'][i] for i in (0,4,9,14)]} "
                f"nl/lin(last5)={mean_peak_ratio_last5:.4f} max_dev={max_dev:.4f} "
                f"ek2/ek1={nl['max_ek2_over_ek1_0']:.4f} dE={nl['max_rel_dE_over_Epot0']:.2e} "
                f"dL2={nl['max_rel_dL2']:.2e} v_hi={nl['final_v_hi_frac']:.2e} wall={nl['wall_s']}s",
                flush=True,
            )

    peak_alloc_mb = round(torch.cuda.max_memory_allocated() / 1e6, 2)
    peak_res_mb = round(torch.cuda.max_memory_reserved() / 1e6, 2)
    print(f"=== PROBE 5 PEAK VRAM: alloc={peak_alloc_mb} MB, reserved={peak_res_mb} MB ===", flush=True)

    receipt = {
        "probe": "Probe5_F2_Nonlinear_Bernstein_Landau",
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "grid": {"nx": 64, "nv1": 128, "nv2": 128, "k0": 0.5, "vmax": 6.5, "dtype": "float64"},
        "peak_vram_alloc_mb": peak_alloc_mb,
        "peak_vram_reserved_mb": peak_res_mb,
        "free_streaming_recurrence_max_err": float(f"{fs_err:.3e}"),
        "linear_bernstein_B0.5": spec_05,
        "linear_bernstein_B0.25": spec_025,
        "runs": runs,
    }
    out_p = os.path.join(OUT_DIR, "probe5_F2_receipt.json")
    with open(out_p, "w", encoding="utf-8") as fp:
        json.dump(receipt, fp, indent=2)
    print("Saved:", out_p, flush=True)


if __name__ == "__main__":
    main()
