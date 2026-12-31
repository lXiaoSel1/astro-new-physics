"""
Quick RTX 5080 test of QUINTIC-STABILIZED (kappa6 > 0) PERIODIC COLLAPSE-BOUNCE BURST TRAINS
for a sub-critical axion star (M/M_crit = 0.98) driven ABOVE its resonant/static compressive
disk-crossing collapse threshold (Om/Os = 1.0 resonant and 1.4 static, where kappa6=0 collapses!).
Also checks N=96^3 convergence of the burst train!
"""

import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import json
import math
import time
import numpy as np
import torch

torch.set_num_threads(4)

import sys
sys.path.insert(0, r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-2")
from gpp_3d_gpu import GPP3DSolver, M_CRIT_EXACT_1D, measure_exact_3d_modes, PI


def run_quintic_bursts():
    t0 = time.time()
    out = []
    frac = 0.98
    L_box = 10.5
    M_val = frac * M_CRIT_EXACT_1D

    # First measure baseline wB & Om_strip at kappa6=0 (already known: wB=1.075, Om_strip=0.728)
    wB_ref = 1.075
    Om_strip_ref = 0.728
    T_B = 2.0 * PI / wB_ref

    configs = [
        # (N, kappa6, mode, om_ratio, t_end_TB, dt_base)
        (64, 0.0010, "disk_static",   1.4, 3.0, 0.004),
        (64, 0.0020, "disk_static",   1.5, 3.0, 0.004),
        (64, 0.0010, "disk_resonant", 1.1, 5.0, 0.004),
        (64, 0.0020, "disk_resonant", 1.2, 5.0, 0.004),
        (96, 0.0010, "disk_static",   1.4, 2.5, 0.003),
    ]

    for N, k6, mode, om_ratio, n_TB, dt_base in configs:
        solver = GPP3DSolver(N=N, L=L_box, kappa6=k6, use_sponge=True, sponge_strength=1.5, poisson_fp32=True)
        # Warm-start from 1D kappa6=0 profile then relax with kappa6!
        psi0, d0 = solver.find_ground_state(M_val, dtau=0.0005, max_steps=120, tol=1e-9, warm_start_1d=True)
        rho0 = d0["rho_max"]
        r_core = min(3.2 * d0["R_rms"], 0.36 * L_box)
        Om2 = (om_ratio * Om_strip_ref) ** 2
        if mode == "disk_static":
            tr = 0.5 * (2.0 * PI / 2.737)
            V_fn = lambda t, _Om2=Om2, _tr=tr: (_Om2 * 0.5 * (1.0 - math.cos(PI * min(t / _tr, 1.0)))) * solver.Q_disk_z
        else:
            wd = 0.95 * wB_ref
            V_fn = lambda t, _Om2=Om2, _wd=wd: (_Om2 * 0.5 * (1.0 - math.cos(_wd * t))) * solver.Q_disk_z

        _, s, h = solver.evolve(psi0, n_TB * T_B, dt_base=dt_base, V_ext_fn=V_fn,
                                record_every=8, rho_blowup_factor=1e9, r_core_cut=r_core)
        ts = np.array(h["t"])
        rhos = np.array(h["rho_max"]) / rho0
        # Detect distinct burst peaks above 10x rho0
        peaks = []
        for i in range(1, len(rhos) - 1):
            if rhos[i] >= 10.0 and rhos[i] >= rhos[i - 1] and rhos[i] >= rhos[i + 1]:
                if not peaks or (ts[i] - peaks[-1][0]) > 0.20:
                    peaks.append([round(float(ts[i]), 3), round(float(rhos[i]), 2)])
        dt_peaks = [round(peaks[i + 1][0] - peaks[i][0], 3) for i in range(len(peaks) - 1)]
        vram = torch.cuda.max_memory_allocated() / 1e6 if torch.cuda.is_available() else 0.0
        print(
            f"  [N={N} k6={k6:.4f} {mode:13s} Om/Os={om_ratio:.1f}] "
            f"max_rho={s['max_rho_ratio']:.1f}x, Mcore={s['final_M_core_frac']:.2f}, Mbox={s['final_M_box_frac']:.2f}, "
            f"n_bursts(>=10x)={len(peaks)}, peaks={peaks[:10]}, dt={dt_peaks[:8]}, VRAM={vram:.0f}MB",
            flush=True,
        )
        out.append({
            "N": N, "frac": frac, "kappa6": k6, "mode": mode, "om_ratio": om_ratio,
            "rho0": rho0, "summary": s, "peaks": peaks, "dt_peaks": dt_peaks, "history": h,
        })
        del solver, psi0
        torch.cuda.empty_cache()

    out_path = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-2\quintic_burst_summary.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump({"runtime_sec": round(time.time() - t0, 2), "runs": out}, f, indent=2)
    print(f"Done in {time.time() - t0:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    run_quintic_bursts()
