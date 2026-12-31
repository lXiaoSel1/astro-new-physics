"""
Dedicated 96^3 / 128^3 FULL-FP64 + dt/3 + Larger-Box (L=13) + Tide-Off Irreversibility
Kill-Test of the nu = 2.2*omega_Q, Om/Os = 3.2 AC Traceless Vacuum Collapse Hit!
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import json
import math
import sys
import time
import torch

torch.set_num_threads(4)
SEAT2_DIR = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-2"
sys.path.insert(0, SEAT2_DIR)
from round4_gpu_closure import GPP3DClosureSolver, MODE_TABLE, M_CRIT_EXACT_1D, PI


def main():
    tests = [
        ("f098_N64_L10.5_dt006",   0.98,  64, 10.5, 0.006, 2.2, 3.2, False),
        ("f098_N64_L10.5_dt0015",  0.98,  64, 10.5, 0.0015, 2.2, 3.2, False),
        ("f098_N96_L10.5_dt0025",  0.98,  96, 10.5, 0.0025, 2.2, 3.2, False),
        ("f098_N96_L13.0_dt0025",  0.98,  96, 13.0, 0.0025, 2.2, 3.2, False),
        ("f099_N96_L10.0_dt0025",  0.99,  96, 10.0, 0.0025, 2.2, 3.2, False),
        ("f099_N128_L10.0_dt002",  0.99, 128, 10.0, 0.0020, 2.2, 3.2, True),
        ("f098_N96_nu2.2_Om2.8",   0.98,  96, 10.5, 0.0025, 2.2, 2.8, False),
        ("f099_N96_nu2.2_Om2.8",   0.99,  96, 10.0, 0.0025, 2.2, 2.8, False),
    ]
    results = []
    for lbl, frac, N, L, dt_b, nr, om_r, fp32 in tests:
        cfg = MODE_TABLE[frac]
        M_val = frac * M_CRIT_EXACT_1D
        wB, wQ, Os = cfg["wB"], cfg["wQ"], cfg["Om_strip"]
        T_B, T_Q = 2.0 * PI / wB, 2.0 * PI / wQ
        nu = nr * wQ
        dt_use = min(dt_b, (2.0 * PI / nu) / 60.0)
        t_ramp = 0.5 * T_Q
        Om0_2 = (om_r * Os) ** 2

        s = GPP3DClosureSolver(N=N, L=L, use_sponge=True, sponge_strength=1.5, poisson_fp32=fp32)
        psi0, d0 = s.find_ground_state(M_val, dtau=0.0005, max_steps=100)
        r_core = min(3.2 * d0["R_rms"], 0.36 * L)

        def V_ac(t, _Om2=Om0_2, _nu=nu, _tr=t_ramp):
            ramp = 0.5 * (1.0 - math.cos(PI * min(t / _tr, 1.0)))
            return (ramp * _Om2 * math.cos(_nu * t)) * s.Q_prolate_z

        t0 = time.time()
        _, res, psi10 = s.evolve_with_closure(
            psi0, min(4.5 * T_B, 26.0), dt_base=dt_use, V_ext_fn=V_ac, record_every=15,
            rho_focus_stop=20.0, focus_targets=(5.0, 10.0, 15.0, 20.0), r_core_cut=r_core,
        )
        irr = None
        if psi10 is not None and lbl in ("f098_N96_L10.5_dt0025", "f099_N96_L10.0_dt0025"):
            _, ri, _ = s.evolve_with_closure(
                psi10, 2.5, dt_base=0.002, V_ext_fn=None, record_every=5,
                rho_focus_stop=3.0, focus_targets=(1.5, 2.0), r_core_cut=r_core,
            )
            irr = {
                "outcome_isolated": ri["outcome"],
                "max_rho_over_rho0": round(ri["rho0"] * ri["max_rho_ratio_drive"] / d0["rho_max"], 2),
                "dt": ri["t_drive_final"],
                "Mmov": ri["M_core_mov_end_drive_frac"],
            }
        c15 = res["crossings"].get("15x", {})
        c10 = res["crossings"].get("10x", {})
        vram = round(torch.cuda.max_memory_allocated() / 1e6, 1) if torch.cuda.is_available() else 0.0
        print(
            f"{lbl:24s} ({time.time()-t0:5.1f}s, {vram:5.0f}MB): {res['outcome']:18s} "
            f"max_rho={res['max_rho_ratio_drive']:6.2f}x Mbox={res['M_box_end_drive_frac']:.3f} "
            f"Mmov={res['M_core_mov_end_drive_frac']:.3f} t10={c10.get('t_cross')} "
            f"t15={c15.get('t_cross')} eta15={c15.get('eta_cell_pct')}% fwhm15={c15.get('fwhm_min_dx')} irr={irr}",
            flush=True,
        )
        results.append({
            "label": lbl, "N": N, "L": L, "dt": dt_use, "fp64_poisson": not fp32,
            "frac": frac, "nr": nr, "om_r": om_r, "vram_mb": vram, "res": res, "irr": irr,
        })
        del s, psi0
        torch.cuda.empty_cache()

    out_path = os.path.join(SEAT2_DIR, "kapitza_killtest.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    main()
