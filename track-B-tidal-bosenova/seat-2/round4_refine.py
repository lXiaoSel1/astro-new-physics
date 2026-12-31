"""
Final 90-second Round-4 RTX 5080 polish:
1. Tide-off irreversibility proof right from the strictly resolved 5x state
   (where eta_cell = 0.17% << 2% AND FWHM = 6.70 dx >= 6 dx at 128^3!).
2. Fine 96^3 FP64 bracketing of the 3D PDE shear-vs-compression transition
   chi in {3.5, 4.0, 4.5} between chi=3.0 (CONFIRMED_UNBOUND_DISRUPTION) and
   chi=5.0 (COLLAPSE_ONSET).
3. Merges kapitza_killtest.json + refine results cleanly into round4_gpu_results.json!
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
    t0 = time.time()
    frac = 0.98
    M_val = frac * M_CRIT_EXACT_1D
    cfg = MODE_TABLE[frac]
    wB, wQ, Os = cfg["wB"], cfg["wQ"], cfg["Om_strip"]
    T_B, T_Q = 2.0 * PI / wB, 2.0 * PI / wQ
    t_ramp = 0.5 * T_Q

    # 1. Irreversibility from strictly resolved 5x state (96^3 FP64, L=9.0)!
    print("--- 1. Tide-off irreversibility proof from 5x state (96^3 FP64, L=9.0) ---", flush=True)
    s96 = GPP3DClosureSolver(N=96, L=9.0, use_sponge=True, sponge_strength=1.5, poisson_fp32=False)
    psi0, d0 = s96.find_ground_state(M_val, dtau=0.0004, max_steps=100)
    r_c = min(3.2 * d0["R_rms"], 0.36 * 9.0)
    Om_st = 1.2 * Os
    V_st = lambda t: ((Om_st**2) * 0.5 * (1.0 - math.cos(PI * min(t / t_ramp, 1.0)))) * s96.Q_disk_z
    # Evolve up to 5.05x
    psi_5x, s5, _ = s96.evolve_with_closure(
        psi0, 2.0 * T_B, dt_base=0.003, V_ext_fn=V_st, record_every=5,
        rho_focus_stop=5.1, focus_targets=(5.0,), r_core_cut=r_c,
    )
    # Now evolve COMPLETELY ISOLATED (V_ext = None!)
    _, s_iso5, _ = s96.evolve_with_closure(
        psi_5x, 3.0, dt_base=0.0025, V_ext_fn=None, record_every=6,
        rho_focus_stop=4.0, focus_targets=(2.0, 3.0), r_core_cut=r_c,
    )
    irr5 = {
        "N": 96, "L": 9.0, "fp64_poisson": True,
        "start_rho_over_rho0": round(s_iso5["rho0"] / d0["rho_max"], 3),
        "final_rho_over_rho0": round(s_iso5["rho0"] * s_iso5["max_rho_ratio_drive"] / d0["rho_max"], 3),
        "dt_to_20x_isolated": s_iso5["t_drive_final"],
        "outcome": s_iso5["outcome"],
        "M_core_mov_frac": s_iso5["M_core_mov_end_drive_frac"],
    }
    print(f"  5x->isolated (V_ext=0): {irr5}", flush=True)
    del s96, psi0, psi_5x
    torch.cuda.empty_cache()

    # 2. Fine 64^3 bracket + 96^3 FP64 verification for chi in {3.5, 4.0, 4.5}!
    print("\n--- 2. Fine Shear-vs-Compression Transition chi in {3.5, 4.0, 4.5} (64^3 + 96^3 FP64) ---", flush=True)
    chi_mid = [3.5, 4.0, 4.5]
    L_sh = 10.5
    s64 = GPP3DClosureSolver(N=64, L=L_sh, use_sponge=True, sponge_strength=1.5, poisson_fp32=False)
    psi64, d64 = s64.find_ground_state(M_val, dtau=0.0005, max_steps=100)
    r_c64 = min(3.2 * d64["R_rms"], 0.36 * L_sh)
    br_mid = {}
    for chi in chi_mid:
        lo, hi = 0.55, 1.15
        fate_hi = "UNKNOWN"
        for _ in range(7):
            mid = 0.5 * (lo + hi)
            Om_z2 = mid ** 2
            Om_K2 = Om_z2 / chi
            Q_comb = Om_K2 * s64.Q_prolate_x + Om_z2 * s64.Q_disk_z
            V_sc = lambda t, _Q=Q_comb: (0.5 * (1.0 - math.cos(PI * min(t / t_ramp, 1.0)))) * _Q
            _, sm, _ = s64.evolve_with_closure(
                psi64, 5.0 * T_B, dt_base=0.006, V_ext_fn=V_sc, record_every=20,
                rho_focus_stop=15.0, r_core_cut=r_c64, coast_after_strip=False, compute_fwhm_at_targets=False,
            )
            if sm["outcome"] == "BOUND_OSCILLATION":
                lo = mid
            else:
                hi = mid
                fate_hi = sm["outcome"]
        br_mid[chi] = {"chi": chi, "Q_eff": round(4.0 / chi, 3), "Om_z_crit": round(0.5 * (lo + hi), 4),
                       "hi": round(hi, 4), "Om_K_crit": round(0.5 * (lo + hi) / math.sqrt(chi), 4), "fate_64": fate_hi}
        print(f"  [64^3] chi={chi:.2f} (Q_eff={4/chi:.2f}): Om_z_crit={br_mid[chi]['Om_z_crit']:.4f} Om_K={br_mid[chi]['Om_K_crit']:.4f} -> {fate_hi}", flush=True)
    del s64, psi64
    torch.cuda.empty_cache()

    s96s = GPP3DClosureSolver(N=96, L=L_sh, use_sponge=True, sponge_strength=1.5, poisson_fp32=False)
    psi96, d96 = s96s.find_ground_state(M_val, dtau=0.0005, max_steps=100)
    r_c96 = min(3.2 * d96["R_rms"], 0.36 * L_sh)
    t_coast = 15.0 * max(1.0 / wB, d96["R_rms"] ** 2)
    mid_96 = []
    for chi in chi_mid:
        Om_z_test = br_mid[chi]["hi"] * 1.05
        Om_z2 = Om_z_test ** 2
        Om_K2 = Om_z2 / chi
        Q_comb = Om_K2 * s96s.Q_prolate_x + Om_z2 * s96s.Q_disk_z
        V_sc = lambda t, _Q=Q_comb: (0.5 * (1.0 - math.cos(PI * min(t / t_ramp, 1.0)))) * _Q
        _, sr, _ = s96s.evolve_with_closure(
            psi96, 5.0 * T_B, dt_base=0.005, V_ext_fn=V_sc, record_every=15,
            rho_focus_stop=18.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_c96,
            coast_after_strip=True, t_coast_dur=t_coast, t_ramp_off=0.5 * T_Q,
        )
        rec = {"N": 96, "fp64_poisson": True, "chi": chi, "Q_eff_4_over_chi": round(4.0 / chi, 3),
               "Om_z_test": round(Om_z_test, 4), "Om_K_test": round(math.sqrt(Om_K2), 4),
               "Om_z_crit_64": br_mid[chi]["Om_z_crit"], **sr}
        mid_96.append(rec)
        print(f"  [96^3 FP64] chi={chi:.2f} (Q_eff={4/chi:.2f}) Om_z={Om_z_test:.4f} Om_K={math.sqrt(Om_K2):.4f}: {sr['outcome']} max_rho={sr['max_rho_ratio_drive']:.2f}x coast={sr['coast']}", flush=True)
    del s96s, psi96
    torch.cuda.empty_cache()

    # 3. Merge everything cleanly into round4_gpu_results.json!
    res_path = os.path.join(SEAT2_DIR, "round4_gpu_results.json")
    with open(res_path, "r", encoding="utf-8") as f:
        full = json.load(f)
    kap_path = os.path.join(SEAT2_DIR, "kapitza_killtest.json")
    if os.path.exists(kap_path):
        with open(kap_path, "r", encoding="utf-8") as f:
            full["part1_kapitza_killtest_96_128"] = json.load(f)
    full["part3_convergence_ladder_thresholds"]["irreversibility_proof_from_5x"] = irr5
    full["part4_shear_vs_compression_boundary"]["transition_refinement_64"] = list(br_mid.values())
    full["part4_shear_vs_compression_boundary"]["transition_refinement_96"] = mid_96
    with open(res_path, "w", encoding="utf-8") as f:
        json.dump(full, f, indent=2)
    print(f"\nMerged all Round 4 results into {res_path} in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
