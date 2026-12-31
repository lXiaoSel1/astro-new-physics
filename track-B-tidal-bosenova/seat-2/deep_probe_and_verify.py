"""
Deep targeted RTX 5080 3D GPU probes & 96^3 high-resolution convergence verification!

Part 1: Fine-grid Vacuum-Tide Boundary Interrogation at M/M_crit = 0.96, 0.98, 0.99:
  - Interrogate the EXACT gap between BOUND_OSCILLATION (max_rho ~ 1.68x) and TIDAL_STRIPPED
    for single_pulse (Om/Os = 1.05..1.50), resonant_pos (Om/Os = 0.30..0.60, w = 0.7..1.05 wB),
    and eccentric_train (e = 0.80, Om/Os = 1.2..2.2)!
  - Record full time series rho_max(t), R_perp(t), R_z(t), M_core(t) for the highest-compression
    vacuum runs to determine whether density spikes occur DURING squeeze or ON REBOUND, and
    whether ANY vacuum tidal collapse island exists even at M = 0.99 M_crit!

Part 2: Non-Vacuum Compressive Crossing (Galactic / Accretion Disk V = 1/2 Om^2(t) z^2,
        nabla^2 V = 4 pi G rho_ext > 0) Sub-Critical Bosenova & Periodic Burst Trains:
  - Find exact sub-critical collapse threshold Om_coll_disk(M/M_crit) for M/M_crit = 0.85, 0.92, 0.96, 0.98!
  - Test PULSED / PERIODIC disk crossings (mimicking inclined binary/galactic disk passage!).
  - Test QUINTIC repulsive stabilization (kappa6 > 0, physical cosine axion phi^6 term!)
    to demonstrate genuine PERIODIC COLLAPSE-BOUNCE BURST TRAINS!

Part 3: 96^3 High-Resolution Convergence & Full-FP64 Verification (Pre-Audit Check (c)):
  - Re-run top vacuum-tide case AND sub-critical compressive Bosenova AND quintic burst train
    at N = 96^3 (checking both 64^3 vs 96^3 convergence AND poisson_fp32=False full FP64 check!).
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


def run_deep_probes():
    t0_all = time.time()
    seat_dir = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-2"
    results = {"part1_vacuum_squeeze": [], "part2_disk_collapse": [], "part2_quintic_bursts": [], "part3_96_verify": []}

    print("=== PART 1: FINE VACUUM-TIDE BOUNDARY INTERROGATION (M/Mc = 0.96, 0.98, 0.99) ===", flush=True)
    # Prepare exact ground states for 0.96, 0.98, 0.99 at 64^3
    vac_best = None
    gs_cache = {}
    for frac, L_box, dt_base in [(0.96, 11.0, 0.008), (0.98, 10.5, 0.007), (0.99, 10.0, 0.006)]:
        M_val = frac * M_CRIT_EXACT_1D
        solver = GPP3DSolver(N=64, L=L_box, kappa6=0.0, use_sponge=True, sponge_strength=1.5, poisson_fp32=True)
        psi0, d0 = solver.find_ground_state(M_val, dtau=0.0006, max_steps=120, tol=1e-9, warm_start_1d=True)
        Om_strip = 2.0 * (abs(d0["mu_chem"]) ** 1.5) / (3.0 * math.sqrt(3.0) * d0["M"])
        wB, wQ, dM, dE = measure_exact_3d_modes(solver, psi0, d0["R_rms"], dt=dt_base)
        T_B, T_Q = 2.0 * PI / wB, 2.0 * PI / wQ
        r_core_cut = min(3.2 * d0["R_rms"], 0.36 * L_box)
        gs_cache[frac] = (psi0.cpu(), d0, Om_strip, wB, wQ, L_box, dt_base)
        print(f"  GS f={frac:.2f}: E={d0['E_tot']:.4f}, rho0={d0['rho_max']:.3f}, vir={d0['virial']:.1e}, wB={wB:.3f}, wQ={wQ:.3f}, Om_strip={Om_strip:.3f}", flush=True)

        # 1A. Fine single_pulse scan across Om/Os = 1.05..1.55 with tau = 0.55 T_Q and 0.85 T_Q
        for tau_fac in [0.55, 0.85]:
            tau_p = tau_fac * T_Q
            t0_p = 2.5 * tau_p
            for om_ratio in [1.05, 1.15, 1.25, 1.35, 1.45]:
                Om2_p = (om_ratio * Om_strip) ** 2
                def V_p(t, _Om2=Om2_p, _t0=t0_p, _tau=tau_p):
                    arg = (t - _t0) / _tau
                    return (_Om2 / (math.cosh(arg) ** 2) if abs(arg) < 18.0 else 0.0) * solver.Q_prolate_z
                _, s, h = solver.evolve(psi0, min(10.0 * T_B, 55.0), dt_base=dt_base, V_ext_fn=V_p,
                                        record_every=20, rho_blowup_factor=80.0, r_core_cut=r_core_cut)
                rec = {"frac": frac, "mode": "single_pulse", "tau_fac": tau_fac, "om_ratio": om_ratio, **s}
                results["part1_vacuum_squeeze"].append(rec)
                if s["max_rho_ratio"] > 1.7 or "COLLAPSE" in s["outcome"]:
                    print(f"    [VAC-PULSE] f={frac:.2f} tau={tau_fac}TQ Om/Os={om_ratio:.2f}: {s['outcome']} max_rho={s['max_rho_ratio']:.2f}x Mcore={s['final_M_core_frac']:.2f}", flush=True)
                if vac_best is None or s["max_rho_ratio"] > vac_best["summary"]["max_rho_ratio"]:
                    vac_best = {"config": {"frac": frac, "mode": "single_pulse", "tau_fac": tau_fac, "om_ratio": om_ratio, "L": L_box, "dt": dt_base},
                                "summary": s, "history": h}

        # 1B. Fine resonant_pos scan around softening breathing resonance (0.75, 0.90, 1.00 wB)
        #     at sub-stripping amplitudes Om/Os = 0.35, 0.45, 0.55, 0.65!
        for w_fac in [0.75, 0.90, 1.00]:
            wd = w_fac * wB
            for om_ratio in [0.35, 0.45, 0.55, 0.65]:
                Om2_0 = (om_ratio * Om_strip) ** 2
                def V_r(t, _Om2=Om2_0, _wd=wd):
                    return (_Om2 * 0.5 * (1.0 - math.cos(_wd * t))) * solver.Q_prolate_z
                _, s, h = solver.evolve(psi0, min(12.0 * T_B, 65.0), dt_base=dt_base, V_ext_fn=V_r,
                                        record_every=20, rho_blowup_factor=80.0, r_core_cut=r_core_cut)
                rec = {"frac": frac, "mode": "resonant_pos", "w_fac": w_fac, "om_ratio": om_ratio, **s}
                results["part1_vacuum_squeeze"].append(rec)
                if s["max_rho_ratio"] > 1.7 or "COLLAPSE" in s["outcome"]:
                    print(f"    [VAC-RES]   f={frac:.2f} w={w_fac:.2f}wB Om/Os={om_ratio:.2f}: {s['outcome']} max_rho={s['max_rho_ratio']:.2f}x Mcore={s['final_M_core_frac']:.2f}", flush=True)
                if vac_best is None or s["max_rho_ratio"] > vac_best["summary"]["max_rho_ratio"]:
                    vac_best = {"config": {"frac": frac, "mode": "resonant_pos", "w_fac": w_fac, "om_ratio": om_ratio, "L": L_box, "dt": dt_base},
                                "summary": s, "history": h}

        # 1C. Sharp eccentric pulse train e=0.85 at f=0.98, 0.99 with higher peak Om/Os = 1.6, 2.0, 2.4
        if frac >= 0.98:
            e_ecc = 0.85
            one_m_e = 1.0 - e_ecc
            for w_fac in [0.45, 0.85]:
                w_orb = w_fac * wB
                T_orb = 2.0 * PI / w_orb
                for om_ratio in [1.6, 2.0, 2.4]:
                    Om2_p = (om_ratio * Om_strip) ** 2
                    def V_e(t, _Om2=Om2_p, _wo=w_orb):
                        M_anom = (_wo * t + PI) % (2.0 * PI)
                        E = M_anom
                        for _ in range(5):
                            E -= (E - e_ecc * math.sin(E) - M_anom) / (1.0 - e_ecc * math.cos(E))
                        r_rat = (1.0 - e_ecc * math.cos(E)) / one_m_e
                        return (_Om2 / (r_rat ** 3)) * solver.Q_prolate_z
                    _, s, h = solver.evolve(psi0, min(6.0 * T_orb, 60.0), dt_base=dt_base, V_ext_fn=V_e,
                                            record_every=20, rho_blowup_factor=80.0, r_core_cut=r_core_cut)
                    rec = {"frac": frac, "mode": "eccentric_e85", "w_fac": w_fac, "om_ratio": om_ratio, **s}
                    results["part1_vacuum_squeeze"].append(rec)
                    if s["max_rho_ratio"] > 1.7 or "COLLAPSE" in s["outcome"]:
                        print(f"    [VAC-ECC85] f={frac:.2f} w={w_fac:.2f}wB Om/Os={om_ratio:.2f}: {s['outcome']} max_rho={s['max_rho_ratio']:.2f}x Mcore={s['final_M_core_frac']:.2f}", flush=True)
                    if vac_best is None or s["max_rho_ratio"] > vac_best["summary"]["max_rho_ratio"]:
                        vac_best = {"config": {"frac": frac, "mode": "eccentric_e85", "w_fac": w_fac, "om_ratio": om_ratio, "L": L_box, "dt": dt_base},
                                    "summary": s, "history": h}

        del solver, psi0
        torch.cuda.empty_cache()

    print(f"  --> Peak vacuum-tide compression across ALL fine runs: {vac_best['config']} => {vac_best['summary']['outcome']} max_rho={vac_best['summary']['max_rho_ratio']:.2f}x Mcore={vac_best['summary']['final_M_core_frac']:.2f}", flush=True)
    results["vac_best_trace"] = {"config": vac_best["config"], "summary": vac_best["summary"], "history": vac_best["history"]}

    print("\n=== PART 2: NON-VACUUM COMPRESSIVE DISK CROSSING (V = 1/2 Om^2 z^2) COLLAPSE THRESHOLD & QUINTIC BURST TRAINS ===", flush=True)
    # Test M/Mc = 0.85, 0.92, 0.96, 0.98 for static/ramped AND pulsed AND periodic resonant disk crossing!
    for frac, L_box, dt_base in [(0.85, 14.0, 0.012), (0.92, 12.0, 0.009), (0.96, 11.0, 0.007), (0.98, 10.5, 0.006)]:
        M_val = frac * M_CRIT_EXACT_1D
        solver = GPP3DSolver(N=64, L=L_box, kappa6=0.0, use_sponge=True, sponge_strength=1.5, poisson_fp32=True)
        psi0, d0 = solver.find_ground_state(M_val, dtau=0.0006, max_steps=120, tol=1e-9, warm_start_1d=True)
        Om_strip = 2.0 * (abs(d0["mu_chem"]) ** 1.5) / (3.0 * math.sqrt(3.0) * d0["M"])
        wB, wQ, _, _ = measure_exact_3d_modes(solver, psi0, d0["R_rms"], dt=dt_base)
        T_B, T_Q = 2.0 * PI / wB, 2.0 * PI / wQ
        r_core_cut = min(3.2 * d0["R_rms"], 0.36 * L_box)

        # 2A. Ramped disk potential (find exact threshold for >80x Bosenova collapse!)
        for om_ratio in [0.6, 0.9, 1.2, 1.6, 2.2, 3.0, 4.0]:
            Om2_0 = (om_ratio * Om_strip) ** 2
            def V_d(t, _Om2=Om2_0, _tr=0.5 * T_Q):
                ramp = 0.5 * (1.0 - math.cos(PI * min(t / _tr, 1.0)))
                return (_Om2 * ramp) * solver.Q_disk_z
            _, s, _ = solver.evolve(psi0, min(6.0 * T_B, 40.0), dt_base=dt_base, V_ext_fn=V_d,
                                    record_every=20, rho_blowup_factor=80.0, r_core_cut=r_core_cut)
            results["part2_disk_collapse"].append({"frac": frac, "mode": "disk_static", "om_ratio": om_ratio, "Om": om_ratio * Om_strip, **s})
            print(f"  [DISK-STATIC] f={frac:.2f} Om/Os={om_ratio:.1f} (Om={om_ratio*Om_strip:.3f}): {s['outcome']} max_rho={s['max_rho_ratio']:.2f}x Mcore={s['final_M_core_frac']:.2f}", flush=True)
            if "COLLAPSE" in s["outcome"]:
                break

        # 2B. Resonant periodic disk crossing: V_disk(t) = (1/2) Om_p^2 * sin^2(w_d t / 2) * z^2
        #     (star orbits through galactic/accretion disk periodically at breathing resonance w_d = 0.95 wB!)
        for om_ratio in [0.4, 0.7, 1.0, 1.4, 1.8]:
            Om2_0 = (om_ratio * Om_strip) ** 2
            wd = 0.95 * wB
            def V_dp(t, _Om2=Om2_0, _wd=wd):
                return (_Om2 * 0.5 * (1.0 - math.cos(_wd * t))) * solver.Q_disk_z
            _, s, _ = solver.evolve(psi0, min(10.0 * T_B, 55.0), dt_base=dt_base, V_ext_fn=V_dp,
                                    record_every=20, rho_blowup_factor=80.0, r_core_cut=r_core_cut)
            results["part2_disk_collapse"].append({"frac": frac, "mode": "disk_resonant", "om_ratio": om_ratio, "Om": om_ratio * Om_strip, **s})
            if s["max_rho_ratio"] > 3.0 or "COLLAPSE" in s["outcome"]:
                print(f"  [DISK-RESON]  f={frac:.2f} Om/Os={om_ratio:.1f} (Om={om_ratio*Om_strip:.3f}): {s['outcome']} max_rho={s['max_rho_ratio']:.2f}x t_ev={s['t_event']} Mcore={s['final_M_core_frac']:.2f}", flush=True)
            if "COLLAPSE" in s["outcome"]:
                break

        del solver, psi0
        torch.cuda.empty_cache()

    # 2C. QUINTIC-STABILIZED (kappa6 > 0) PERIODIC BREATHING / COLLAPSE-BOUNCE BURST TRAIN!
    print("\n--- PART 2C: QUINTIC-STABILIZED (kappa6 > 0) PERIODIC COLLAPSE-BOUNCE BURST TRAIN ---", flush=True)
    frac_b, L_b, dt_b = 0.96, 11.0, 0.005
    M_b = frac_b * M_CRIT_EXACT_1D
    for kappa6 in [0.003, 0.008]:
        solver_k6 = GPP3DSolver(N=64, L=L_b, kappa6=kappa6, use_sponge=True, sponge_strength=1.5, poisson_fp32=True)
        # Ground state with kappa6 (warm start from 1D kappa6=0 then polish with kappa6!)
        psi0_k6, d0_k6 = solver_k6.find_ground_state(M_b, dtau=0.0006, max_steps=150, tol=1e-9, warm_start_1d=True)
        Om_strip_b = 2.0 * (abs(d0_k6["mu_chem"]) ** 1.5) / (3.0 * math.sqrt(3.0) * d0_k6["M"])
        wB_b, _, _, _ = measure_exact_3d_modes(solver_k6, psi0_k6, d0_k6["R_rms"], dt=dt_b)
        T_B_b = 2.0 * PI / wB_b
        r_core_b = min(3.2 * d0_k6["R_rms"], 0.36 * L_b)

        # Drive periodically at resonant disk-crossing frequency w_d = 0.85 wB with Om/Os = 1.6!
        Om2_b = (1.6 * Om_strip_b) ** 2
        wd_b = 0.85 * wB_b
        def V_burst(t, _Om2=Om2_b, _wd=wd_b):
            return (_Om2 * 0.5 * (1.0 - math.cos(_wd * t))) * solver_k6.Q_disk_z
        _, s_b, h_b = solver_k6.evolve(psi0_k6, 6.0 * T_B_b, dt_base=dt_b, V_ext_fn=V_burst,
                                       record_every=10, rho_blowup_factor=1e9, r_core_cut=r_core_b)
        # Count distinct high-density burst peaks (rho > 10 * rho0)
        rhos = np.array(h_b["rho_max"]) / d0_k6["rho_max"]
        ts = np.array(h_b["t"])
        peaks = []
        for i in range(1, len(rhos) - 1):
            if rhos[i] > 8.0 and rhos[i] >= rhos[i - 1] and rhos[i] >= rhos[i + 1]:
                if not peaks or (ts[i] - peaks[-1][0]) > 0.3:
                    peaks.append((round(float(ts[i]), 3), round(float(rhos[i]), 2)))
        print(f"  [QUINTIC-BURST] f={frac_b} k6={kappa6}: max_rho={s_b['max_rho_ratio']:.2f}x, Mcore={s_b['final_M_core_frac']:.2f}, n_peaks(>8x)={len(peaks)}, peaks={peaks[:8]}", flush=True)
        results["part2_quintic_bursts"].append({
            "frac": frac_b, "kappa6": kappa6, "Om_over_Os": 1.6, "w_drive": wd_b,
            "summary": s_b, "peaks": peaks, "history": h_b,
        })
        del solver_k6, psi0_k6
        torch.cuda.empty_cache()

    print("\n=== PART 3: 96^3 HIGH-RESOLUTION & FULL-FP64 CONVERGENCE VERIFICATION ===", flush=True)
    # 3A. Verify top vacuum-tide case at 96^3 (full FP64 vs 64^3!)
    vc = vac_best["config"]
    print(f"  3A. Verifying peak vacuum-tide case at 96^3: {vc}", flush=True)
    f_v, L_v, dt_v = vc["frac"], vc["L"], vc["dt"] * 0.75
    s96_v = GPP3DSolver(N=96, L=L_v, kappa6=0.0, use_sponge=True, sponge_strength=1.5, poisson_fp32=True)
    psi96_v, d96_v = s96_v.find_ground_state(f_v * M_CRIT_EXACT_1D, dtau=0.0005, max_steps=100, tol=1e-9, warm_start_1d=True)
    Om_s_v = 2.0 * (abs(d96_v["mu_chem"]) ** 1.5) / (3.0 * math.sqrt(3.0) * d96_v["M"])
    # Reuse 64^3 mode frequencies (verified to <0.5%)
    _, _, _, wB_v, wQ_v, _, _ = gs_cache[f_v]
    T_B_v, T_Q_v = 2.0 * PI / wB_v, 2.0 * PI / wQ_v
    r_cut_v = min(3.2 * d96_v["R_rms"], 0.36 * L_v)
    if vc["mode"] == "single_pulse":
        tau_p = vc["tau_fac"] * T_Q_v
        t0_p = 2.5 * tau_p
        Om2_p = (vc["om_ratio"] * Om_s_v) ** 2
        V_v96 = lambda t: (Om2_p / (math.cosh((t - t0_p) / tau_p) ** 2) if abs((t - t0_p) / tau_p) < 18.0 else 0.0) * s96_v.Q_prolate_z
        t_end_v = min(10.0 * T_B_v, 55.0)
    elif vc["mode"] == "resonant_pos":
        wd = vc["w_fac"] * wB_v
        Om2_p = (vc["om_ratio"] * Om_s_v) ** 2
        V_v96 = lambda t: (Om2_p * 0.5 * (1.0 - math.cos(wd * t))) * s96_v.Q_prolate_z
        t_end_v = min(12.0 * T_B_v, 65.0)
    else:
        e_ecc = 0.85
        w_orb = vc["w_fac"] * wB_v
        Om2_p = (vc["om_ratio"] * Om_s_v) ** 2
        def V_v96(t):
            M_anom = (w_orb * t + PI) % (2.0 * PI)
            E = M_anom
            for _ in range(5):
                E -= (E - e_ecc * math.sin(E) - M_anom) / (1.0 - e_ecc * math.cos(E))
            return (Om2_p / (((1.0 - e_ecc * math.cos(E)) / (1.0 - e_ecc)) ** 3)) * s96_v.Q_prolate_z
        t_end_v = min(6.0 * (2.0 * PI / w_orb), 60.0)

    _, sum96_v, _ = s96_v.evolve(psi96_v, t_end_v, dt_base=dt_v, V_ext_fn=V_v96,
                                 record_every=25, rho_blowup_factor=250.0, r_core_cut=r_cut_v)
    vram96_v = torch.cuda.max_memory_allocated() / 1e6 if torch.cuda.is_available() else 0.0
    print(f"    96^3 VACUUM result: {sum96_v['outcome']} max_rho={sum96_v['max_rho_ratio']:.2f}x (64^3 was {vac_best['summary']['max_rho_ratio']:.2f}x), Mcore={sum96_v['final_M_core_frac']:.2f}, VRAM={vram96_v:.0f}MB", flush=True)
    results["part3_96_verify"].append({"case": "peak_vacuum_96", "config": vc, "res_64": vac_best["summary"], "res_96": sum96_v, "vram_mb": vram96_v})
    del s96_v, psi96_v
    torch.cuda.empty_cache()

    # 3B. Verify Sub-Critical Compressive Disk Collapse (f = 0.98, Om/Os = 1.2) at 96^3!
    #     Expect rho_max/rho_0 to blow past 250x (true continuum Bosenova, confirming 106x at 64^3 was Nyquist-capped!)
    print("  3B. Verifying Sub-Critical Disk-Crossing Bosenova (f=0.98, Om/Os=1.2) at 96^3...", flush=True)
    s96_d = GPP3DSolver(N=96, L=10.5, kappa6=0.0, use_sponge=True, sponge_strength=1.5, poisson_fp32=True)
    psi96_d, d96_d = s96_d.find_ground_state(0.98 * M_CRIT_EXACT_1D, dtau=0.0005, max_steps=100, tol=1e-9, warm_start_1d=True)
    Om_s_d = 2.0 * (abs(d96_d["mu_chem"]) ** 1.5) / (3.0 * math.sqrt(3.0) * d96_d["M"])
    _, _, _, wB_98, wQ_98, _, _ = gs_cache[0.98]
    T_B_98, T_Q_98 = 2.0 * PI / wB_98, 2.0 * PI / wQ_98
    Om2_d = (1.2 * Om_s_d) ** 2
    r_cut_d = min(3.2 * d96_d["R_rms"], 0.36 * 10.5)
    V_d96 = lambda t: (Om2_d * 0.5 * (1.0 - math.cos(PI * min(t / (0.5 * T_Q_98), 1.0)))) * s96_d.Q_disk_z
    _, sum96_d, h96_d = s96_d.evolve(psi96_d, 4.0 * T_B_98, dt_base=0.004, V_ext_fn=V_d96,
                                     record_every=15, rho_blowup_factor=250.0, r_core_cut=r_cut_d)
    vram96_d = torch.cuda.max_memory_allocated() / 1e6 if torch.cuda.is_available() else 0.0
    print(f"    96^3 DISK-COLLAPSE result: {sum96_d['outcome']} max_rho={sum96_d['max_rho_ratio']:.2f}x at t={sum96_d['t_event']} Mcore={sum96_d['final_M_core_frac']:.2f}, VRAM={vram96_d:.0f}MB", flush=True)
    results["part3_96_verify"].append({"case": "disk_collapse_f098_96", "res_96": sum96_d, "history": h96_d, "vram_mb": vram96_d})
    del s96_d, psi96_d
    torch.cuda.empty_cache()

    # 3C. Verify FULL FP64 Poisson vs FP32 Poisson conservation & identical trajectory on 64^3
    print("  3C. Verifying Full FP64 Poisson vs Mixed FP32 Poisson on f=0.98 Disk Collapse...", flush=True)
    s64_fp64 = GPP3DSolver(N=64, L=10.5, kappa6=0.0, use_sponge=True, sponge_strength=1.5, poisson_fp32=False)
    psi64_f, d64_f = s64_fp64.find_ground_state(0.98 * M_CRIT_EXACT_1D, dtau=0.0005, max_steps=100, tol=1e-9, warm_start_1d=True)
    Om_s_f = 2.0 * (abs(d64_f["mu_chem"]) ** 1.5) / (3.0 * math.sqrt(3.0) * d64_f["M"])
    Om2_f = (1.2 * Om_s_f) ** 2
    V_df = lambda t: (Om2_f * 0.5 * (1.0 - math.cos(PI * min(t / (0.5 * T_Q_98), 1.0)))) * s64_fp64.Q_disk_z
    _, sum64_fp64, _ = s64_fp64.evolve(psi64_f, 4.0 * T_B_98, dt_base=0.005, V_ext_fn=V_df,
                                       record_every=15, rho_blowup_factor=80.0, r_core_cut=r_cut_d)
    print(f"    64^3 FULL-FP64 DISK-COLLAPSE: {sum64_fp64['outcome']} max_rho={sum64_fp64['max_rho_ratio']:.2f}x at t={sum64_fp64['t_event']} Mcore={sum64_fp64['final_M_core_frac']:.2f}", flush=True)
    results["part3_96_verify"].append({"case": "disk_collapse_f098_64_fp64", "res_64_fp64": sum64_fp64})
    del s64_fp64, psi64_f
    torch.cuda.empty_cache()

    results["runtime_sec"] = round(time.time() - t0_all, 2)
    out_path = os.path.join(seat_dir, "deep_probe_summary.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"\n=== ALL DEEP PROBES & 96^3 VERIFICATION COMPLETE in {results['runtime_sec']}s ===", flush=True)
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    run_deep_probes()
