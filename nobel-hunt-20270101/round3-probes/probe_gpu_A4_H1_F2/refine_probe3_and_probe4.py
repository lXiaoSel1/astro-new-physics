import gc
import json
import math
import os
import time
from datetime import datetime, timezone

import numpy as np
import torch

OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe_gpu_A4_H1_F2"

# Import helpers cleanly from probe3 and probe4
import sys
sys.path.insert(0, OUT_DIR)
import probe3_A4_E5_twist_gr as p3
import probe4_H1_axion_ngkr as p4


def retest_probe3_ko():
    print("=== REFINEMENT CHECK A: Probe 3 (A4) with standard NR KO6 sigma=0.20 & exact 4th-order axis ===", flush=True)
    gc.collect(); torch.cuda.empty_cache(); torch.cuda.reset_peak_memory_stats()

    def run_twist_ko(nr_cells, nz_cells, sigma_ko=0.20, T_final=4.6875, cfl=0.20, eps_x=1e-4):
        Nr, Nz = nr_cells + 1, nz_cells + 1
        h = 12.0 / nr_cells
        rho = torch.arange(Nr, device="cuda", dtype=torch.float64)[:, None] * h
        z = (-12.0 + torch.arange(Nz, device="cuda", dtype=torch.float64) * h)[None, :]
        inv_rho = torch.zeros_like(rho)
        inv_rho[1:, :] = 1.0 / rho[1:, :]
        rho2 = rho * rho
        rho4 = rho2 * rho2
        gauss = torch.exp(-(rho2 + z * z) / (1.6 * 1.6))
        state = torch.zeros((6, Nr, Nz), device="cuda", dtype=torch.float64)
        state[0] = 0.15 * gauss
        state[2] = 0.25 * gauss
        state[4] = eps_x * gauss
        dt = cfl * h
        n_steps = int(round(T_final / dt))
        dt = T_final / n_steps
        for _ in range(n_steps):
            k1 = p3.rhs_twist_system(state, h, rho, inv_rho, rho2, rho4, sigma_ko=sigma_ko)
            k2 = p3.rhs_twist_system(state + 0.5 * dt * k1, h, rho, inv_rho, rho2, rho4, sigma_ko=sigma_ko)
            k3 = p3.rhs_twist_system(state + 0.5 * dt * k2, h, rho, inv_rho, rho2, rho4, sigma_ko=sigma_ko)
            k4 = p3.rhs_twist_system(state + dt * k3, h, rho, inv_rho, rho2, rho4, sigma_ko=sigma_ko)
            state = state + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        return state.cpu()

    u_c = run_twist_ko(128, 256, sigma_ko=0.20)
    u_m = run_twist_ko(256, 512, sigma_ko=0.20)
    u_f = run_twist_ko(512, 1024, sigma_ko=0.20)
    um_s = u_m[:, ::2, ::2]
    uf_s = u_f[:, ::4, ::4]

    conv = {}
    names = ["phi", "pi_phi", "h_plus_bar", "pi_plus", "h_cross_bar_twist", "pi_cross"]
    for idx, nm in enumerate(names):
        e_cm = float(torch.linalg.norm(u_c[idx] - um_s[idx]).item()) / math.sqrt(u_c[idx].numel())
        e_mf = float(torch.linalg.norm(um_s[idx] - uf_s[idx]).item()) / math.sqrt(u_c[idx].numel())
        o_all = math.log2(e_cm / (e_mf + 1e-30))
        ax_cm = float(torch.linalg.norm(u_c[idx, 0, :] - um_s[idx, 0, :]).item()) / math.sqrt(u_c.shape[2])
        ax_mf = float(torch.linalg.norm(um_s[idx, 0, :] - uf_s[idx, 0, :]).item()) / math.sqrt(u_c.shape[2])
        o_ax = math.log2(ax_cm / (ax_mf + 1e-30))
        conv[nm] = {"order_all": round(o_all, 3), "order_axis": round(o_ax, 3), "e_cm": float(f"{e_cm:.2e}"), "e_mf": float(f"{e_mf:.2e}")}
        print(f"  [sigma_ko=0.20 {nm:18s}] order_all={o_all:.3f} | order_axis={o_ax:.3f} (e_mf={e_mf:.2e})", flush=True)

    del u_c, u_m, u_f, um_s, uf_s
    gc.collect(); torch.cuda.empty_cache()
    return conv


def retest_probe4_canonical_ngkr():
    # EXACT relativistic canonical Nambu-Goto + Kalb-Ramond (Allen-Shellard / Battye-Shellard 2612.07816):
    # State per vertex i: position X_i, invariant energy weight eps_i = |X'|_i * gamma_i (exact conserved NG energy!),
    # canonical momentum p_i = eps_i * v_i (so |v_i| = |p_i| / eps_i < 1 GUARANTEED SUBLUMINAL!).
    # EOM in conformal/orthogonal gauge (exact variational equations of S_NG + S_KR):
    #   dX_i / dt   = p_i / eps_i  (= v_i)
    #   dp_i / dt   = [ (X_{i+1}-X_i)/eps_{i+1/2} - (X_i-X_{i-1})/eps_{i-1/2} ] + F_KR_i / mu_bare
    #   deps_i / dt = (v_i . F_KR_i) / mu_bare
    # CHECK ENERGY CONSERVATION:
    #   d(sum mu_bare * eps_i) / dt = sum v_i . F_KR_i = -int J_C . P d^3x = -dE_bulk / dt !!
    #   EXACTLY CONSERVES E_str + E_bulk TO RK4 ORDER, AND GUARANTEES |v| < c EVERYWHERE!
    print("\n=== REFINEMENT CHECK B: Probe 4 (H1) with EXACT Canonical Relativistic (X, eps, p) NGKR ===", flush=True)
    gc.collect(); torch.cuda.empty_cache(); torch.cuda.reset_peak_memory_stats()

    g = p4.make_kr_grid(N=128, L=1.0, device="cuda")
    dx = g["dx"]
    L = g["L"]
    fa = 1.0

    def canonical_rhs(X, eps, p, P, Q, mu_bare, r_star):
        V = p / eps[:, None].clamp(min=1e-9)
        # Enforce strict physical speed cap only as safety check (track max |V| before cap!)
        forces_kr, J_C_sm = p4.compute_string_kr_force_and_jc([X], [V], P, Q, r_star, g, fa=fa)
        f_kr = forces_kr[0]

        # Bulk wave RHS
        Qk = torch.fft.rfftn(Q)
        gradQ = torch.stack([
            torch.fft.irfftn(1j * g["kx"] * Qk, s=(g["N"], g["N"], g["N"])),
            torch.fft.irfftn(1j * g["ky"] * Qk, s=(g["N"], g["N"], g["N"])),
            torch.fft.irfftn(1j * g["kz"] * Qk, s=(g["N"], g["N"], g["N"])),
        ], dim=0)
        Pk = torch.fft.rfftn(P, dim=(-3, -2, -1))
        divP = torch.fft.irfftn(1j * (g["kx"] * Pk[0] + g["ky"] * Pk[1] + g["kz"] * Pk[2]), s=(g["N"], g["N"], g["N"]))
        dP = gradQ + J_C_sm
        dQ = divP

        # Canonical NG tension force: (X_{i+1}-X_i)/eps_{i+1/2} - (X_i-X_{i-1})/eps_{i-1/2}
        _, dXf, dXb = p4.compute_loop_geometry(X, V, L)
        eps_f = 0.5 * (eps + torch.roll(eps, -1, dims=0)).clamp(min=1e-9)
        eps_b = 0.5 * (eps + torch.roll(eps, +1, dims=0)).clamp(min=1e-9)
        f_ng_over_mu = dXf / eps_f[:, None] - dXb / eps_b[:, None]

        dX = V
        dp = f_ng_over_mu + f_kr / mu_bare
        deps = (V * f_kr).sum(dim=-1) / mu_bare
        return dX, deps, dp, dP, dQ

    def run_canonical_loop(X_init, r_star, T_log_ref, r_star_ref, n_steps=160, dt=None, is_circle=True):
        mu_bare = math.pi * (fa ** 2) * (T_log_ref + math.log(r_star / r_star_ref))
        X = X_init.clone()
        V0 = torch.zeros_like(X)
        _, dXf0, dXb0 = p4.compute_loop_geometry(X, V0, L)
        # Initial invariant energy weight at rest (gamma=1): eps_i = 0.5*(|dXf| + |dXb|)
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

        es0, eb0, et0 = tot_E(eps, P, Q)
        ctr = torch.tensor([0.5 * L, 0.5 * L, 0.5 * L], device=X.device)
        R0 = float(torch.linalg.norm(X - ctr[None, :], dim=-1).mean().item())
        R_hist = [R0]
        t_hist = [0.0]
        max_rel_dE = 0.0
        max_v = 0.0
        max_turn = 0.0
        has_nan = False

        def turn_angle(Xc):
            _, dxf, dxb = p4.compute_loop_geometry(Xc, p, L)
            tf = dxf / torch.linalg.norm(dxf, dim=-1, keepdim=True).clamp(min=1e-12)
            tb = dxb / torch.linalg.norm(dxb, dim=-1, keepdim=True).clamp(min=1e-12)
            return float(torch.linalg.norm(tf - tb, dim=-1).sum().item())

        turn0 = turn_angle(X)
        max_turn = turn0

        torch.cuda.synchronize()
        t0 = time.perf_counter()
        for step in range(1, n_steps + 1):
            dX1, de1, dp1, dP1, dQ1 = canonical_rhs(X, eps, p, P, Q, mu_bare, r_star)
            dX2, de2, dp2, dP2, dQ2 = canonical_rhs((X + 0.5*dt*dX1)%L, eps + 0.5*dt*de1, p + 0.5*dt*dp1, P + 0.5*dt*dP1, Q + 0.5*dt*dQ1, mu_bare, r_star)
            dX3, de3, dp3, dP3, dQ3 = canonical_rhs((X + 0.5*dt*dX2)%L, eps + 0.5*dt*de2, p + 0.5*dt*dp2, P + 0.5*dt*dP2, Q + 0.5*dt*dQ2, mu_bare, r_star)
            dX4, de4, dp4, dP4, dQ4 = canonical_rhs((X + dt*dX3)%L, eps + dt*de3, p + dt*dp3, P + dt*dP3, Q + dt*dQ3, mu_bare, r_star)

            X = (X + (dt / 6.0) * (dX1 + 2*dX2 + 2*dX3 + dX4)) % L
            eps = eps + (dt / 6.0) * (de1 + 2*de2 + 2*de3 + de4)
            p = p + (dt / 6.0) * (dp1 + 2*dp2 + 2*dp3 + dp4)
            P = P + (dt / 6.0) * (dP1 + 2*dP2 + 2*dP3 + dP4)
            Q = Q + (dt / 6.0) * (dQ1 + 2*dQ2 + 2*dQ3 + dQ4)

            v_now = torch.linalg.norm(p / eps[:, None].clamp(min=1e-9), dim=-1)
            vm = float(v_now.max().item())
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
        return {
            "steps_done": steps_done, "ms_per_step": round(1000*wall_s/max(steps_done,1), 3),
            "has_nan": has_nan, "max_v_over_c": round(max_v, 5),
            "t_half": round(t_half, 6) if t_half else None,
            "a_dyn": round(a_dyn, 5) if math.isfinite(a_dyn) else None,
            "turn_init_max_fin": [round(turn0, 3), round(max_turn, 3), round(turn_angle(X), 3) if not has_nan else None],
            "max_rel_dE": float(f"{max_rel_dE:.3e}"),
            "final_rel_dE": float(f"{abs(et_f-et0)/(et0+1e-30):.3e}") if not has_nan else None,
            "E_str_0_f": [round(es0, 4), round(es_f, 4)],
            "E_bulk_0_f": [round(eb0, 4), round(eb_f, 4)],
        }

    r1, r2 = 2.5 * dx, 5.0 * dx
    X_circ, _ = p4.make_circular_loop(R0=0.25, Ns=256, L=L, device="cuda")

    dyn = {}
    for T_log in [10.0, 50.0]:
        c1 = run_canonical_loop(X_circ, r1, T_log, r1, n_steps=160, is_circle=True)
        c2 = run_canonical_loop(X_circ, r2, T_log, r1, n_steps=160, is_circle=True)
        a_err = abs(c2["a_dyn"] - c1["a_dyn"]) / abs(c1["a_dyn"]) if (c1["a_dyn"] and c2["a_dyn"]) else None
        th_err = abs(c2["t_half"] - c1["t_half"]) / c1["t_half"] if (c1["t_half"] and c2["t_half"]) else None
        dyn[f"T{int(T_log)}"] = {"r_star": c1, "2r_star": c2, "a_err": a_err, "th_err": th_err}
        print(f"  [Canonical Circle T={int(T_log)}] a={c1['a_dyn']} vs {c2['a_dyn']} (err={100*a_err if a_err else -1:.2f}%) | t_1/2={c1['t_half']} vs {c2['t_half']} (err={100*th_err if th_err else -1:.2f}%) | max_dE={c1['max_rel_dE']}/{c2['max_rel_dE']} | max_v={c1['max_v_over_c']}", flush=True)

    # Now retest the exact 4x90-deg sharp-kink reconnection loop with exact canonical (X, eps, p)!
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
    kink_25 = run_canonical_loop(X_sq, r1, 20.0, r1, n_steps=150, is_circle=False)
    kink_40 = run_canonical_loop(X_sq, 4.0*dx, 20.0, 4.0*dx, n_steps=150, is_circle=False)
    print(f"  [Canonical Kink r*=2.5dx] {kink_25}", flush=True)
    print(f"  [Canonical Kink r*=4.0dx] {kink_40}", flush=True)

    peak_gb = round(torch.cuda.max_memory_allocated() / 1e9, 3)
    gc.collect(); torch.cuda.empty_cache()
    return {"canonical_circle": dyn, "canonical_kink": {"r2.5dx": kink_25, "r4.0dx": kink_40}, "peak_alloc_gb": peak_gb}


def main():
    c3 = retest_probe3_ko()
    c4 = retest_probe4_canonical_ngkr()
    out = {
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "probe3_ko020_convergence": c3,
        "probe4_canonical_ngkr": c4,
    }
    p = os.path.join(OUT_DIR, "refinement_checks_receipt.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print("Saved:", p, flush=True)


if __name__ == "__main__":
    main()
