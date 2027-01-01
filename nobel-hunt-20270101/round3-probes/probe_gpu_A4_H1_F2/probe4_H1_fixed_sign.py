import gc
import json
import math
import os
import sys
import time
from datetime import datetime, timezone

import numpy as np
import torch

OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe_gpu_A4_H1_F2"
sys.path.insert(0, OUT_DIR)
import probe4_H1_axion_ngkr as p4


def main():
    gc.collect()
    torch.cuda.empty_cache()
    torch.cuda.reset_peak_memory_stats()

    g = p4.make_kr_grid(N=128, L=1.0, device="cuda")
    dx, L, fa = g["dx"], g["L"], 1.0

    def canonical_rhs_exact(X, eps, p, P, Q, mu_bare, r_star):
        V = p / eps[:, None].clamp(min=1e-9)
        forces_kr, J_C_sm = p4.compute_string_kr_force_and_jc([X], [V], P, Q, r_star, g, fa=fa)
        f_kr = forces_kr[0]

        # EXACT energy-conserving bulk wave RHS:
        #   dE_str/dt  = +sum V . F_KR = +2*pi*fa * sum (V x dX) . P = +int J_C . P
        #   dE_bulk/dt = int P . dP + Q . dQ = int P . (-J_C) = -int J_C . P
        #   => d(E_str + E_bulk)/dt = 0 IDENTICALLY!
        # Also check Bianchi constraint: d/dt(curl P + J_A) = curl(-J_C) + dJ_A/dt = 0!
        Qk = torch.fft.rfftn(Q)
        gradQ = torch.stack([
            torch.fft.irfftn(1j * g["kx"] * Qk, s=(g["N"], g["N"], g["N"])),
            torch.fft.irfftn(1j * g["ky"] * Qk, s=(g["N"], g["N"], g["N"])),
            torch.fft.irfftn(1j * g["kz"] * Qk, s=(g["N"], g["N"], g["N"])),
        ], dim=0)
        Pk = torch.fft.rfftn(P, dim=(-3, -2, -1))
        divP = torch.fft.irfftn(1j * (g["kx"] * Pk[0] + g["ky"] * Pk[1] + g["kz"] * Pk[2]), s=(g["N"], g["N"], g["N"]))
        dP = gradQ - J_C_sm
        dQ = divP

        _, dXf, dXb = p4.compute_loop_geometry(X, V, L)
        eps_f = 0.5 * (eps + torch.roll(eps, -1, dims=0)).clamp(min=1e-9)
        eps_b = 0.5 * (eps + torch.roll(eps, +1, dims=0)).clamp(min=1e-9)
        f_ng_over_mu = dXf / eps_f[:, None] - dXb / eps_b[:, None]

        dX = V
        dp = f_ng_over_mu + f_kr / mu_bare
        deps = (V * f_kr).sum(dim=-1) / mu_bare
        return dX, deps, dp, dP, dQ

    def run_canonical_exact(X_init, r_star, T_log_ref, r_star_ref, n_steps=160, dt=None, is_circle=True):
        mu_bare = math.pi * (fa ** 2) * (T_log_ref + math.log(r_star / r_star_ref))
        X = X_init.clone()
        V0 = torch.zeros_like(X)
        _, dXf0, dXb0 = p4.compute_loop_geometry(X, V0, L)
        eps = 0.5 * (torch.linalg.norm(dXf0, dim=-1) + torch.linalg.norm(dXb0, dim=-1))
        p = torch.zeros_like(X)
        P, Q, _ = p4.init_static_kr_field([X], r_star, g, fa=fa)
        if dt is None:
            dt = 0.30 * dx

        dV = dx ** 3
        def tot_E(eps_c, P_c, Q_c):
            es = float((mu_bare * eps_c).sum().item())
            eb = float(0.5 * ((P_c * P_c).sum() + (Q_c * Q_c).sum()).item() * dV)
            return es, eb, es + eb

        def turn_angle(Xc):
            _, dxf, dxb = p4.compute_loop_geometry(Xc, p, L)
            tf = dxf / torch.linalg.norm(dxf, dim=-1, keepdim=True).clamp(min=1e-12)
            tb = dxb / torch.linalg.norm(dxb, dim=-1, keepdim=True).clamp(min=1e-12)
            return float(torch.linalg.norm(tf - tb, dim=-1).sum().item())

        es0, eb0, et0 = tot_E(eps, P, Q)
        ctr = torch.tensor([0.5 * L, 0.5 * L, 0.5 * L], device=X.device)
        R0 = float(torch.linalg.norm(X - ctr[None, :], dim=-1).mean().item())
        R_hist, t_hist = [R0], [0.0]
        turn0 = turn_angle(X)
        max_turn, max_rel_dE, max_v = turn0, 0.0, 0.0
        has_nan = False

        torch.cuda.synchronize()
        t0 = time.perf_counter()
        for step in range(1, n_steps + 1):
            dX1, de1, dp1, dP1, dQ1 = canonical_rhs_exact(X, eps, p, P, Q, mu_bare, r_star)
            dX2, de2, dp2, dP2, dQ2 = canonical_rhs_exact((X + 0.5*dt*dX1)%L, eps + 0.5*dt*de1, p + 0.5*dt*dp1, P + 0.5*dt*dP1, Q + 0.5*dt*dQ1, mu_bare, r_star)
            dX3, de3, dp3, dP3, dQ3 = canonical_rhs_exact((X + 0.5*dt*dX2)%L, eps + 0.5*dt*de2, p + 0.5*dt*dp2, P + 0.5*dt*dP2, Q + 0.5*dt*dQ2, mu_bare, r_star)
            dX4, de4, dp4, dP4, dQ4 = canonical_rhs_exact((X + dt*dX3)%L, eps + dt*de3, p + dt*dp3, P + dt*dP3, Q + dt*dQ3, mu_bare, r_star)

            X = (X + (dt / 6.0) * (dX1 + 2*dX2 + 2*dX3 + dX4)) % L
            eps = eps + (dt / 6.0) * (de1 + 2*de2 + 2*de3 + de4)
            p = p + (dt / 6.0) * (dp1 + 2*dp2 + 2*dp3 + dp4)
            P = P + (dt / 6.0) * (dP1 + 2*dP2 + 2*dP3 + dP4)
            Q = Q + (dt / 6.0) * (dQ1 + 2*dQ2 + 2*dQ3 + dQ4)

            vm = float(torch.linalg.norm(p / eps[:, None].clamp(min=1e-9), dim=-1).max().item())
            if not math.isfinite(vm) or float(eps.min().item()) <= 0.0:
                has_nan = True
                break
            max_v = max(max_v, vm)
            r_now = float(torch.linalg.norm(X - ctr[None, :], dim=-1).mean().item())
            R_hist.append(r_now)
            t_hist.append(step * dt)
            if step % 10 == 0 or step == n_steps:
                _, _, et = tot_E(eps, P, Q)
                max_rel_dE = max(max_rel_dE, abs(et - et0) / (et0 + 1e-30))
                max_turn = max(max_turn, turn_angle(X))
            if is_circle and r_now < 0.04:
                break

        torch.cuda.synchronize()
        wall_s = time.perf_counter() - t0
        steps_done = len(R_hist) - 1
        R_arr, t_arr = np.array(R_hist), np.array(t_hist)
        t_half = None
        if is_circle:
            for i in range(1, len(R_arr)):
                if R_arr[i] <= 0.5 * R0:
                    frac = (R_arr[i-1] - 0.5*R0) / (R_arr[i-1] - R_arr[i] + 1e-30)
                    t_half = float(t_arr[i-1] + frac * (t_arr[i] - t_arr[i-1]))
                    break
        idx_lo, idx_hi = int(np.searchsorted(t_arr, 0.10)), int(np.searchsorted(t_arr, 0.20))
        a_dyn = float(np.mean((R_arr[idx_lo+1:idx_hi+1] - 2*R_arr[idx_lo:idx_hi] + R_arr[idx_lo-1:idx_hi-1]) / (dt*dt))) if (idx_hi > idx_lo + 4 and idx_hi < len(R_arr)-1) else float("nan")
        es_f, eb_f, et_f = tot_E(eps, P, Q)
        # Measure final circular jitter / segment uniformity
        _, dxf_f, _ = p4.compute_loop_geometry(X, p, L)
        ds_f = torch.linalg.norm(dxf_f, dim=-1)
        ds_ratio_f = float((ds_f.max() / ds_f.min().clamp(min=1e-12)).item())
        return {
            "steps_done": steps_done, "ms_per_step": round(1000*wall_s/max(steps_done,1), 3),
            "has_nan": has_nan, "max_v_over_c": round(max_v, 5),
            "R_final": round(float(R_arr[-1]), 5),
            "t_half": round(t_half, 6) if t_half else None,
            "t_half_NG_analytic": round(R0 * math.pi / 3.0, 6),
            "a_dyn_0.10_0.20": round(a_dyn, 5) if math.isfinite(a_dyn) else None,
            "turn_init_max_fin": [round(turn0, 3), round(max_turn, 3), round(turn_angle(X), 3) if not has_nan else None],
            "seg_len_ratio_final": round(ds_ratio_f, 3),
            "max_rel_dE": float(f"{max_rel_dE:.3e}"),
            "final_rel_dE": float(f"{abs(et_f-et0)/(et0+1e-30):.3e}") if not has_nan else None,
            "E_str_0_f": [round(es0, 4), round(es_f, 4)],
            "E_bulk_0_f": [round(eb0, 4), round(eb_f, 4)],
        }

    print("=== PROBE 4 (H1) EXACT ENERGY-CONSERVING CANONICAL NGKR (dP = gradQ - J_C) ===", flush=True)
    r1, r2 = 2.5 * dx, 5.0 * dx
    X_circ, _ = p4.make_circular_loop(R0=0.25, Ns=256, L=L, device="cuda")

    static_res = {}
    dyn_res = {}
    for T_log in [10.0, 50.0]:
        s1 = p4.measure_static_force_invariance(0.25, r1, T_log, r1, g)
        s2 = p4.measure_static_force_invariance(0.25, r2, T_log, r1, g)
        f_err = abs(s2["f_tot_inward"] - s1["f_tot_inward"]) / abs(s1["f_tot_inward"])
        e_err = abs(s2["E_tot0"] - s1["E_tot0"]) / abs(s1["E_tot0"])
        static_res[f"T{int(T_log)}"] = {"r_star": s1, "2r_star": s2, "rel_force_err": f_err, "rel_E_err": e_err}

        c1 = run_canonical_exact(X_circ, r1, T_log, r1, n_steps=180, is_circle=True)
        c2 = run_canonical_exact(X_circ, r2, T_log, r1, n_steps=180, is_circle=True)
        a_err = abs(c2["a_dyn_0.10_0.20"] - c1["a_dyn_0.10_0.20"]) / abs(c1["a_dyn_0.10_0.20"]) if (c1["a_dyn_0.10_0.20"] and c2["a_dyn_0.10_0.20"]) else None
        th_err = abs(c2["t_half"] - c1["t_half"]) / c1["t_half"] if (c1["t_half"] and c2["t_half"]) else None
        dyn_res[f"T{int(T_log)}"] = {"r_star": c1, "2r_star": c2, "rel_a_err": a_err, "rel_thalf_err": th_err}
        print(
            f"  [Exact Circle T={int(T_log)}] static_f_err={100*f_err:.3f}% | "
            f"a_dyn={c1['a_dyn_0.10_0.20']} vs {c2['a_dyn_0.10_0.20']} (err={100*a_err if a_err else -1:.2f}%) | "
            f"t_1/2={c1['t_half']} vs {c2['t_half']} (err={100*th_err if th_err else -1:.2f}%, NG={c1['t_half_NG_analytic']}) | "
            f"max_dE={c1['max_rel_dE']}/{c2['max_rel_dE']} | max_v={c1['max_v_over_c']} | ms/step={c1['ms_per_step']}",
            flush=True,
        )

    # Sharp 4x90-degree reconnection kink stress test (200 steps, ZERO artificial string damping!)
    q = 64
    side = 0.40 * L
    lo, hi = 0.5*L - 0.5*side, 0.5*L + 0.5*side
    t = torch.linspace(0.0, side, q + 1, device="cuda", dtype=torch.float32)[:-1]
    c05 = torch.full_like(t, 0.5 * L)
    X_sq = torch.cat([
        torch.stack([lo + t, torch.full_like(t, lo), c05], dim=-1),
        torch.stack([torch.full_like(t, hi), lo + t, c05], dim=-1),
        torch.stack([hi - t, torch.full_like(t, hi), c05], dim=-1),
        torch.stack([torch.full_like(t, lo), hi - t, c05], dim=-1),
    ], dim=0)
    kink_25 = run_canonical_exact(X_sq, r1, 20.0, r1, n_steps=200, is_circle=False)
    kink_40 = run_canonical_exact(X_sq, 4.0*dx, 20.0, 4.0*dx, n_steps=200, is_circle=False)
    print(f"  [Exact Kink r*=2.5dx] {kink_25}", flush=True)
    print(f"  [Exact Kink r*=4.0dx] {kink_40}", flush=True)

    peak_alloc_gb = round(torch.cuda.max_memory_allocated() / 1e9, 3)
    peak_res_gb = round(torch.cuda.max_memory_reserved() / 1e9, 3)
    print(f"=== PROBE 4 EXACT PEAK VRAM: alloc={peak_alloc_gb} GB, reserved={peak_res_gb} GB ===", flush=True)

    receipt = {
        "probe": "Probe4_H1_Exact_EnergyConserving_Canonical_NGKR",
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "grid": {"N": 128, "L": 1.0, "dx": dx, "Ns": 256, "dtype": "float32"},
        "peak_vram_alloc_gb": peak_alloc_gb,
        "peak_vram_reserved_gb": peak_res_gb,
        "static_invariance": static_res,
        "dynamic_collapse": dyn_res,
        "reconnection_kink_stress": {"r_star_2.5dx": kink_25, "r_star_4.0dx": kink_40},
    }
    out_p = os.path.join(OUT_DIR, "probe4_H1_exact_receipt.json")
    with open(out_p, "w", encoding="utf-8") as f:
        json.dump(receipt, f, indent=2)
    print("Saved:", out_p, flush=True)


if __name__ == "__main__":
    main()
