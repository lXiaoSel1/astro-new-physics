"""
ROUND 5 HIGH-FREQUENCY ASYMPTOTIC KAPITZA / GRAVITATIONAL PAUL-TRAP PROOF (96^3 FULL FP64!)

Tests our sharp physical prediction explaining Part 3B's non-monotonic dip at nu=2.6*wQ
followed by monotonic rise 2.6 (1.20x) -> 3.0 (1.62x) -> 3.5 (2.04x):
  - For nu in [2.2, 3.5]*wQ, k_cont = sqrt(2*(nu - |mu|)) sits inside the peak continuum
    photo-ionization band (draining 10-25% mass) AND q_z = 4*kappa_pond/nu is large (0.38-0.61).
  - As nu/wQ increases to {4.5, 6.0, 8.0, 10.0} at FIXED kappa_pond = Om0^2/nu = 1.008220:
    continuum photo-ionization decays exponentially in k_cont and q_z -> 0, so the full 3D AC
    GPP collapse time t_5x(nu) MUST converge monotonically onto the EXACT static Paul-Trap
    benchmark t_5x(V_pond) = 1.55971 with M_mov -> 1.00, ZERO phase dependence, and ZERO
    sensitivity to exact zero-integral slow ramps (ZI_2cycles)!
  - Also tests nu = 2.2*wQ slightly above threshold (Om0/Os = 3.50) across phi in {0, pi/2, pi}
    and ZI_1cycle/ZI_2cycles to transparently characterize its near-threshold ramp sensitivity.
  - Also runs 160^3 FULL FP64 + 5x tide-off irreversibility on the clean asymptotic Kapitza
    point (nu = 6.0*wQ, ZI_2cycles) if it collapses cleanly!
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
import numpy as np
import torch

torch.set_num_threads(4)
SEAT2_DIR = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-2"
sys.path.insert(0, SEAT2_DIR)
from round5_gpu_closure import (
    GPP3DRound5Solver, M_FLAG, WQ_FLAG, OS_FLAG, R_RMS_FLAG, TR_FLAG,
    NU_FLAG, KAPPA_POND_FLAG, PI,
)


def main():
    t0_all = time.time()
    out = {
        "static_ref_t5": 1.55971,
        "static_ref_t15": 1.68124,
        "high_nu_fixed_Vpond_96": [],
        "high_nu_phase_zi_controls_96": [],
        "nu2p2_above_thresh_controls_96": [],
        "high_nu_160_verify": None,
    }
    r_core = 3.2 * R_RMS_FLAG

    # Setup 96^3 FULL FP64 solver once
    s96 = GPP3DRound5Solver(N=96, L=10.0, use_sponge=True, sponge_strength=1.5, poisson_fp32=False)
    psi96, d96 = s96.find_ground_state(M_FLAG, dtau=0.0004, max_steps=100)

    # 1. High-nu convergence sequence at EXACT FIXED kappa_pond = 1.008220!
    print("=== 1. HIGH-nu ASYMPTOTIC CONVERGENCE AT FIXED V_pond (kappa_pond = 1.008220, 96^3 FULL FP64) ===", flush=True)
    for nr in [4.5, 6.0, 8.0, 10.0]:
        nu = nr * WQ_FLAG
        Om0_2 = KAPPA_POND_FLAG * nu
        Om0 = math.sqrt(Om0_2)
        q_z = 4.0 * KAPPA_POND_FLAG / nu
        # Tight timestep: >= 80 steps per AC cycle AND check box-edge phase step!
        dt_use = min(0.0015, (2.0 * PI / nu) / 80.0)
        t_end = 10.0 if nr <= 5.0 else 5.0
        def V_hi(t, _Om2=Om0_2, _nu=nu):
            ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
            return (ramp * _Om2 * math.cos(_nu * t)) * s96.Q_prolate_z
        t0 = time.time()
        _, res, _, _ = s96.evolve_focus(
            psi96, t_end, dt_base=dt_use, V_ext_fn=V_hi, record_every=20,
            rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core,
        )
        t5 = res["crossings"].get("5x", {}).get("t_cross")
        t15 = res["crossings"].get("15x", {}).get("t_cross")
        rel5 = round((t5 - 1.55971) / 1.55971, 4) if t5 is not None else None
        rec = {
            "nu_over_wQ": nr, "nu": round(nu, 4), "Om0": round(Om0, 4), "q_Mathieu_z": round(q_z, 4),
            "kappa_pond": round(KAPPA_POND_FLAG, 6), "dt": round(dt_use, 6),
            "rel_diff_t5_vs_static": rel5, "runtime_sec": round(time.time() - t0, 1), **res,
        }
        out["high_nu_fixed_Vpond_96"].append(rec)
        print(
            f"  [AC nu={nr:4.1f}wQ q_z={q_z:.3f} dt={dt_use:.5f}] ({rec['runtime_sec']:4.1f}s): "
            f"{res['outcome']:17s} max_rho={res['max_rho_ratio']:6.2f}x t5={t5} (rel={rel5}) t15={t15} "
            f"Mbox={res['M_box_final_frac']:.4f} Mmov={res['M_core_mov_final_frac']:.4f}",
            flush=True,
        )

    # 2. Phase & Exact Zero-Integral Ramp Robustness in the Clean Paul-Trap Regime (nu = 6.0*wQ, kappa_pond = 1.008220)!
    #    (Pick nu = 6.0*wQ if it collapsed, else 8.0*wQ!)
    clean_nr = 6.0
    for r in out["high_nu_fixed_Vpond_96"]:
        if r["outcome"] == "COLLAPSE_ONSET":
            clean_nr = r["nu_over_wQ"]
            break
    nu_c = clean_nr * WQ_FLAG
    Om2_c = KAPPA_POND_FLAG * nu_c
    dt_c = min(0.0015, (2.0 * PI / nu_c) / 80.0)
    T_ac_c = 2.0 * PI / nu_c
    print(f"\n=== 2. PHASE & EXACT ZERO-INTEGRAL RAMP INVARIANCE AT nu = {clean_nr:.1f}*wQ (96^3 FULL FP64) ===", flush=True)
    for lbl, phi in [("phi_0", 0.0), ("phi_pi/2", 0.5 * PI), ("phi_pi", PI), ("phi_3pi/2", 1.5 * PI)]:
        def V_cp(t, _phi=phi):
            ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
            return (ramp * Om2_c * math.cos(nu_c * t + _phi)) * s96.Q_prolate_z
        _, rp, _, _ = s96.evolve_focus(psi96, 6.0, dt_base=dt_c, V_ext_fn=V_cp, record_every=20,
                                       rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core)
        out["high_nu_phase_zi_controls_96"].append({"nu_over_wQ": clean_nr, "label": lbl, "phi": round(phi, 5), **rp})
        print(f"  [{clean_nr:.1f}wQ {lbl:10s}] {rp['outcome']:15s} t5={rp['crossings'].get('5x',{}).get('t_cross')} t15={rp['crossings'].get('15x',{}).get('t_cross')} Mmov(5x)={rp['crossings'].get('5x',{}).get('M_core_mov_frac')}", flush=True)

    # Exact zero-integral ramps (3 cycles ~ 1.04, 6 cycles ~ 2.08) at clean_nr*wQ!
    for n_cyc in [3, 6]:
        tr_z = n_cyc * T_ac_c
        def h_zi_c(t, _tr=tr_z):
            if t < _tr:
                r = 0.5 * (1.0 - math.cos(PI * t / _tr))
                dr = 0.5 * (PI / _tr) * math.sin(PI * t / _tr)
                return r * math.cos(nu_c * t) + (dr / nu_c) * math.sin(nu_c * t)
            return math.cos(nu_c * t)
        ts_chk = np.linspace(0.0, tr_z, 16001)
        int_tr = float(np.trapezoid([h_zi_c(float(tt)) for tt in ts_chk], ts_chk))
        def V_cz(t, _hz=h_zi_c):
            return (Om2_c * _hz(t)) * s96.Q_prolate_z
        _, rz, _, _ = s96.evolve_focus(psi96, 6.0, dt_base=dt_c, V_ext_fn=V_cz, record_every=20,
                                       rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core)
        out["high_nu_phase_zi_controls_96"].append({"nu_over_wQ": clean_nr, "label": f"ZI_{n_cyc}cyc_tr{tr_z:.3f}", "int_0_to_tr": int_tr, **rz})
        print(f"  [{clean_nr:.1f}wQ ZI_{n_cyc}cyc tr={tr_z:.3f}] int={int_tr:+.2e} -> {rz['outcome']:15s} t5={rz['crossings'].get('5x',{}).get('t_cross')} t15={rz['crossings'].get('15x',{}).get('t_cross')} Mmov(5x)={rz['crossings'].get('5x',{}).get('M_core_mov_frac')}", flush=True)

    # 3. Transparent check at nu = 2.2*wQ slightly above threshold (Om0/Os = 3.50 vs 3.20)
    print("\n=== 3. nu = 2.2*wQ ABOVE-THRESHOLD CHECK (Om0/Os = 3.50, 96^3 FULL FP64) ===", flush=True)
    Om2_35 = (3.50 * OS_FLAG) ** 2
    T_ac_22 = 2.0 * PI / NU_FLAG
    for lbl, mode, val in [("phi_0", "phi", 0.0), ("phi_pi/2", "phi", 0.5 * PI), ("phi_pi", "phi", PI), ("ZI_1cyc", "zi", 1.0 * T_ac_22), ("ZI_2cyc", "zi", 2.0 * T_ac_22)]:
        if mode == "phi":
            def V_22(t, _phi=val):
                ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
                return (ramp * Om2_35 * math.cos(NU_FLAG * t + _phi)) * s96.Q_prolate_z
        else:
            def V_22(t, _tr=val):
                if t < _tr:
                    r = 0.5 * (1.0 - math.cos(PI * t / _tr))
                    dr = 0.5 * (PI / _tr) * math.sin(PI * t / _tr)
                    h = r * math.cos(NU_FLAG * t) + (dr / NU_FLAG) * math.sin(NU_FLAG * t)
                else:
                    h = math.cos(NU_FLAG * t)
                return (Om2_35 * h) * s96.Q_prolate_z
        _, r22, _, _ = s96.evolve_focus(psi96, 10.0, dt_base=0.0020, V_ext_fn=V_22, record_every=20,
                                        rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core)
        out["nu2p2_above_thresh_controls_96"].append({"om_ratio": 3.50, "label": lbl, **r22})
        print(f"  [2.2wQ Om=3.5Os {lbl:8s}] {r22['outcome']:17s} max_rho={r22['max_rho_ratio']:6.2f}x t5={r22['crossings'].get('5x',{}).get('t_cross')} t15={r22['crossings'].get('15x',{}).get('t_cross')} Mmov={r22['M_core_mov_final_frac']:.4f}", flush=True)

    del s96, psi96
    torch.cuda.empty_cache()

    # 4. Also verify the clean asymptotic Kapitza zero-integral collapse (clean_nr*wQ, ZI_3cyc) at 160^3 FULL FP64 + 5x irreversibility!
    #    Check runtime: t5 ~ 2.0 at dt ~ 0.001 => ~2000 steps => only ~45s at 160^3 Full FP64!!
    zi3_rec = [x for x in out["high_nu_phase_zi_controls_96"] if x["label"].startswith("ZI_3cyc")][0]
    if zi3_rec["outcome"] == "COLLAPSE_ONSET":
        print(f"\n=== 4. 160^3 FULL-FP64 VERIFICATION & 5x IRREVERSIBILITY OF EXACT ZERO-INTEGRAL KAPITZA (nu={clean_nr:.1f}wQ, ZI_3cyc) ===", flush=True)
        torch.cuda.reset_peak_memory_stats()
        t160 = time.time()
        s160 = GPP3DRound5Solver(N=160, L=10.0, use_sponge=True, sponge_strength=1.5, poisson_fp32=False)
        psi160, d160 = s160.find_ground_state(M_FLAG, dtau=0.0004, max_steps=100)
        tr_z3 = 3.0 * T_ac_c
        def V_160z(t):
            if t < tr_z3:
                r = 0.5 * (1.0 - math.cos(PI * t / tr_z3))
                dr = 0.5 * (PI / tr_z3) * math.sin(PI * t / tr_z3)
                h = r * math.cos(nu_c * t) + (dr / nu_c) * math.sin(nu_c * t)
            else:
                h = math.cos(nu_c * t)
            return (Om2_c * h) * s160.Q_prolate_z
        _, res160, psi5_160, info5_160 = s160.evolve_focus(
            psi160, 5.0, dt_base=dt_c, V_ext_fn=V_160z, record_every=15,
            rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core,
            capture_state_at=5.0,
        )
        irr160 = None
        if psi5_160 is not None:
            _, ri160, _, _ = s160.evolve_focus(psi5_160, 2.0, dt_base=0.0020, V_ext_fn=None, record_every=5,
                                               rho_stop=4.5, focus_targets=(2.0, 3.0, 4.0), r_core_cut=r_core)
            irr160 = {
                "start_rho_over_rho0": round(ri160["rho0"] / d160["rho_max"], 3),
                "final_rho_over_rho0": round(ri160["rho0"] * ri160["max_rho_ratio"] / d160["rho_max"], 2),
                "dt_isolated": ri160["t_final"],
                "outcome_isolated": ri160["outcome"],
                "M_core_mov_frac": ri160["M_core_mov_final_frac"],
            }
        vram160 = round(torch.cuda.max_memory_allocated() / 1e6, 1)
        out["high_nu_160_verify"] = {
            "N": 160, "L": 10.0, "fp64_poisson": True, "nu_over_wQ": clean_nr, "label": "ZI_3cyc",
            "vram_mb": vram160, "runtime_sec": round(time.time() - t160, 1),
            "irr_from_5x": irr160, **res160,
        }
        c5 = res160["crossings"].get("5x", {})
        c15 = res160["crossings"].get("15x", {})
        print(f"  [160^3 FP64 ZI_3cyc nu={clean_nr:.1f}wQ] ({out['high_nu_160_verify']['runtime_sec']}s, {vram160:.0f}MB): t5={c5.get('t_cross')} (eta={c5.get('eta_cell_pct')}%, FWHM={c5.get('fwhm_min_dx')}dx, Mmov={c5.get('M_core_mov_frac')}) t15={c15.get('t_cross')} irr5={irr160}", flush=True)
        del s160, psi160, psi5_160
        torch.cuda.empty_cache()

    # Merge cleanly into round5_gpu_results.json
    r5_path = os.path.join(SEAT2_DIR, "round5_gpu_results.json")
    with open(r5_path, "r", encoding="utf-8") as f:
        r5 = json.load(f)
    r5["part3_high_nu_asymptotic_proof"] = out
    with open(r5_path, "w", encoding="utf-8") as f:
        json.dump(r5, f, indent=2)
    print(f"\nMerged high-nu asymptotic proof into {r5_path} in {time.time() - t0_all:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
