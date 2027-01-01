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


def pad_rho_even(u, ng=3):
    # u: (..., Nr, Nz), vertex-centered rho_i = i * h, i = 0..Nr-1
    # Even parity across rho=0: u[-k] = u[+k] for k=1..ng.
    # Outer boundary rho=L_rho: zero-gradient/clamped smooth extrapolation (wave stays interior).
    left = torch.flip(u[..., 1:ng + 1, :], dims=[-2])
    right = u[..., -1:, :].expand(*u.shape[:-2], ng, u.shape[-1])
    return torch.cat([left, u, right], dim=-2)


def pad_z_even(u, ng=3):
    # Outer z boundaries: clamped (wave packet stays interior during T=4.0)
    lo = u[..., :1].expand(*u.shape[:-1], ng)
    hi = u[..., -1:].expand(*u.shape[:-1], ng)
    return torch.cat([lo, u, hi], dim=-1)


def derivs_2d_4th(u, h, rho, ng=3):
    # Returns d_rho, d_z, d2_rho, d2_z, ko6 (6th-order Kreiss-Oliger)
    # Uses exact even-parity ghost cells at rho=0.
    ur = pad_rho_even(u, ng=ng)
    # Central indices in ur are ng .. ng+Nr-1
    i0 = ng
    i1 = ur.shape[-2] - ng

    um3 = ur[..., i0 - 3:i1 - 3, :]
    um2 = ur[..., i0 - 2:i1 - 2, :]
    um1 = ur[..., i0 - 1:i1 - 1, :]
    u0  = ur[..., i0:i1, :]
    up1 = ur[..., i0 + 1:i1 + 1, :]
    up2 = ur[..., i0 + 2:i1 + 2, :]
    up3 = ur[..., i0 + 3:i1 + 3, :]

    inv12h = 1.0 / (12.0 * h)
    inv12h2 = 1.0 / (12.0 * h * h)

    d_rho = (-up2 + 8.0 * up1 - 8.0 * um1 + um2) * inv12h
    d2_rho = (-up2 + 16.0 * up1 - 30.0 * u0 + 16.0 * um1 - um2) * inv12h2
    # 6th-order KO dissipation: +(sigma / (64*h)) * (up3 - 6 up2 + 15 up1 - 20 u0 + 15 um1 - 6 um2 + um3)
    # Note sign: for u_k = (-1)^j, D6 u = -64 u_k, so +sigma/(64*h) * D6 gives -sigma/h damping!
    ko_rho = (up3 - 6.0 * up2 + 15.0 * up1 - 20.0 * u0 + 15.0 * um1 - 6.0 * um2 + um3) / (64.0 * h)

    uz = pad_z_even(u, ng=ng)
    j0 = ng
    j1 = uz.shape[-1] - ng
    zm3 = uz[..., j0 - 3:j1 - 3]
    zm2 = uz[..., j0 - 2:j1 - 2]
    zm1 = uz[..., j0 - 1:j1 - 1]
    z0  = uz[..., j0:j1]
    zp1 = uz[..., j0 + 1:j1 + 1]
    zp2 = uz[..., j0 + 2:j1 + 2]
    zp3 = uz[..., j0 + 3:j1 + 3]

    d_z = (-zp2 + 8.0 * zp1 - 8.0 * zm1 + zm2) * inv12h
    d2_z = (-zp2 + 16.0 * zp1 - 30.0 * z0 + 16.0 * zm1 - zm2) * inv12h2
    ko_z = (zp3 - 6.0 * zp2 + 15.0 * zp1 - 20.0 * z0 + 15.0 * zm1 - 6.0 * zm2 + zm3) / (64.0 * h)

    return d_rho, d_z, d2_rho, d2_z, ko_rho + ko_z


def cyl_laplacian(d_rho, d2_rho, d2_z, inv_rho, c_axis):
    # Computes d2_rho + (c_axis / rho) * d_rho + d2_z with EXACT l'Hopital at i=0:
    # lim_{rho->0} (c_axis / rho) * d_rho = c_axis * d2_rho|_{rho=0}
    out = d2_rho + c_axis * inv_rho * d_rho + d2_z
    out[..., 0, :] = (1.0 + c_axis) * d2_rho[..., 0, :] + d2_z[..., 0, :]
    return out


def rhs_twist_system(state, h, rho, inv_rho, rho2, rho4, sigma_ko=0.05):
    # state: (6, Nr, Nz) = [phi, pi_phi, hp, pi_p, hx, pi_x]
    phi, pi_phi, hp, pi_p, hx, pi_x = state[0], state[1], state[2], state[3], state[4], state[5]

    # Compute 4th-order derivatives + 6th-order KO for all 6 fields in one batched call!
    dr, dz, d2r, d2z, ko = derivs_2d_4th(state, h, rho)

    dr_phi, dz_phi, d2r_phi, d2z_phi = dr[0], dz[0], d2r[0], d2z[0]
    dr_hp,  dz_hp,  d2r_hp,  d2z_hp  = dr[2], dz[2], d2r[2], d2z[2]
    dr_hx,  dz_hx,  d2r_hx,  d2z_hx  = dr[4], dz[4], d2r[4], d2z[4]

    lap_phi = cyl_laplacian(dr_phi, d2r_phi, d2z_phi, inv_rho, 1.0)
    lap_hp  = cyl_laplacian(dr_hp,  d2r_hp,  d2z_hp,  inv_rho, 5.0)
    lap_hx  = cyl_laplacian(dr_hx,  d2r_hx,  d2z_hx,  inv_rho, 5.0)

    e2p = torch.exp(2.0 * phi)
    em2p = torch.exp(-2.0 * phi)

    grad_hp2 = dr_hp * dr_hp + dz_hp * dz_hp - pi_p * pi_p
    grad_hx2 = dr_hx * dr_hx + dz_hx * dz_hx - pi_x * pi_x
    dot_phi_hp = dr_phi * dr_hp + dz_phi * dz_hp - pi_phi * pi_p
    dot_phi_hx = dr_phi * dr_hx + dz_phi * dz_hx - pi_phi * pi_x
    dot_hp_hx  = dr_hp * dr_hx + dz_hp * dz_hx - pi_p * pi_x

    rhs = torch.empty_like(state)
    rhs[0] = pi_phi + sigma_ko * ko[0]
    rhs[1] = lap_phi + 0.5 * rho4 * e2p * (grad_hp2 + grad_hx2) + sigma_ko * ko[1]
    rhs[2] = pi_p + sigma_ko * ko[2]
    rhs[3] = lap_hp + 2.0 * dot_phi_hp + rho2 * em2p * grad_hx2 + sigma_ko * ko[3]
    rhs[4] = pi_x + sigma_ko * ko[4]
    rhs[5] = lap_hx - 2.0 * dot_phi_hx + 2.0 * rho2 * dot_hp_hx + sigma_ko * ko[5]

    # Zero outer boundary RHS (compactly supported initial pulse stays far from outer boundary)
    rhs[:, -2:, :] = 0.0
    rhs[:, :, :2] = 0.0
    rhs[:, :, -2:] = 0.0
    return rhs


def run_twist_grid(nr_cells, nz_cells, L_rho=12.0, L_z=12.0, T_final=4.0, cfl=0.20, eps_x=1e-4):
    # Vertex-centered grid: Nr = nr_cells + 1, Nz = nz_cells + 1 so grids nest EXACTLY!
    Nr = nr_cells + 1
    Nz = nz_cells + 1
    h = L_rho / nr_cells
    assert abs((2.0 * L_z / nz_cells) - h) < 1e-12

    rho = torch.arange(Nr, device="cuda", dtype=torch.float64)[:, None] * h
    z = (-L_z + torch.arange(Nz, device="cuda", dtype=torch.float64) * h)[None, :]
    inv_rho = torch.zeros_like(rho)
    inv_rho[1:, :] = 1.0 / rho[1:, :]
    rho2 = rho * rho
    rho4 = rho2 * rho2

    # Smooth Brill-like axisymmetric initial data + twist perturbation
    r2 = rho2 + z * z
    sigma2 = 1.6 * 1.6
    gauss = torch.exp(-r2 / sigma2)

    state = torch.zeros((6, Nr, Nz), device="cuda", dtype=torch.float64)
    state[0] = 0.15 * gauss           # phi
    state[2] = 0.25 * gauss           # h_+ / rho^2
    state[4] = eps_x * gauss          # h_x / rho^2 (twist perturbation)

    # Exact integer number of steps so all 3 resolutions hit the EXACT same T_final!
    dt = cfl * h
    n_steps = int(round(T_final / dt))
    dt = T_final / n_steps

    # Warmup 2 steps excluded from timing? No, do clean separate timing
    torch.cuda.synchronize()
    t0 = time.perf_counter()

    max_axis_abs = 0.0
    hx_init_norm = float(torch.linalg.norm(state[4]).item())
    has_nan = False

    for step in range(n_steps):
        k1 = rhs_twist_system(state, h, rho, inv_rho, rho2, rho4)
        k2 = rhs_twist_system(state + 0.5 * dt * k1, h, rho, inv_rho, rho2, rho4)
        k3 = rhs_twist_system(state + 0.5 * dt * k2, h, rho, inv_rho, rho2, rho4)
        k4 = rhs_twist_system(state + dt * k3, h, rho, inv_rho, rho2, rho4)
        state = state + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

        if (step + 1) % 50 == 0 or step == n_steps - 1:
            ax_val = float(torch.max(torch.abs(state[:, 0, :])).item())
            if not math.isfinite(ax_val):
                has_nan = True
                break
            max_axis_abs = max(max_axis_abs, ax_val)

    torch.cuda.synchronize()
    wall_s = time.perf_counter() - t0

    hx_final_norm = float(torch.linalg.norm(state[4]).item())
    # Measure axis smoothness diagnostic: max |d_rho u| at i=0 (should be 0 by parity) & max |d2_rho|
    dr_fin, _, d2r_fin, _, _ = derivs_2d_4th(state, h, rho)
    axis_grad_err = float(torch.max(torch.abs(dr_fin[:, 0, :])).item())
    axis_d2_max = float(torch.max(torch.abs(d2r_fin[:, 0, :])).item())

    return state.cpu(), {
        "grid": f"{Nr}x{Nz}",
        "h": h,
        "dt": dt,
        "n_steps": n_steps,
        "T_final": T_final,
        "wall_s": round(wall_s, 3),
        "ms_per_step": round(1000.0 * wall_s / n_steps, 3),
        "has_nan": has_nan,
        "max_axis_abs": round(max_axis_abs, 6),
        "axis_parity_grad_err": float(f"{axis_grad_err:.3e}"),
        "axis_d2_max": round(axis_d2_max, 5),
        "hx_norm_ratio_final_over_init": round(hx_final_norm / (hx_init_norm + 1e-30), 6),
    }


def bench_full_35field_ghg_fp64(Nr, Nz, n_steps=100):
    # Realistic full 2+1 axisymmetric GHG (35 FP64 fields + RK4 + 4th-order d_r, d_z + 6th-order KO
    # + realistic nonlinear algebraic metric-inverse / Christoffel / Ricci FLOP load!)
    # Full 2+1 GHG has ~35 evolved variables (g_ab, pi_ab, phi_r_ab, phi_z_ab, gauge) and ~300-400 FP64
    # fused ops per field per grid point per RK stage (~12,000 FP64 FLOPs/point/stage = 48,000/RK4 step).
    gc.collect()
    torch.cuda.empty_cache()
    torch.cuda.reset_peak_memory_stats()

    h = 12.0 / Nr
    u = torch.randn((35, Nr, Nz), device="cuda", dtype=torch.float64) * 0.01
    # Coupling matrix simulating Christoffel/metric contractions across 35 fields (35x35 GEMM per grid point)
    # 35x35 matmul per point = 2 * 35 * 35 = 2,450 FLOPs; 5 quadratic contractions = ~12,250 FLOPs/point/stage!
    C1 = torch.randn((35, 35), device="cuda", dtype=torch.float64) * 0.01
    C2 = torch.randn((35, 35), device="cuda", dtype=torch.float64) * 0.01
    rho = (torch.arange(Nr, device="cuda", dtype=torch.float64) + 0.5)[:, None] * h
    inv_rho = 1.0 / rho

    def ghg_rhs(state):
        # 4th-order finite diffs in rho & z + 6th-order KO on all 35 fields
        dr, dz, d2r, d2z, ko = derivs_2d_4th(state, h, rho)
        # Quadratic nonlinear Christoffel/Ricci surrogate (~12,000 FP64 FLOPs/pt)
        flat = state.view(35, -1)
        flat_dr = dr.view(35, -1)
        flat_dz = dz.view(35, -1)
        nl1 = torch.matmul(C1, flat) * torch.matmul(C2, flat_dr)
        nl2 = torch.matmul(C2, flat) * torch.matmul(C1, flat_dz)
        nl3 = torch.matmul(C1, flat_dr) * torch.matmul(C2, flat_dz)
        nl = (nl1 + nl2 + nl3).view(35, Nr, Nz)
        return d2r + inv_rho * dr + d2z + nl + 0.05 * ko

    # Warmup 3 steps
    dt = 0.002
    for _ in range(3):
        k1 = ghg_rhs(u)
        k2 = ghg_rhs(u + 0.5 * dt * k1)
        k3 = ghg_rhs(u + 0.5 * dt * k2)
        k4 = ghg_rhs(u + dt * k3)
        u = u + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    torch.cuda.synchronize()
    torch.cuda.reset_peak_memory_stats()

    t0 = time.perf_counter()
    for _ in range(n_steps):
        k1 = ghg_rhs(u)
        k2 = ghg_rhs(u + 0.5 * dt * k1)
        k3 = ghg_rhs(u + 0.5 * dt * k2)
        k4 = ghg_rhs(u + dt * k3)
        u = u + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
    torch.cuda.synchronize()
    wall_s = time.perf_counter() - t0
    ms_step = 1000.0 * wall_s / n_steps
    peak_alloc_gb = torch.cuda.max_memory_allocated() / 1e9
    peak_res_gb = torch.cuda.max_memory_reserved() / 1e9

    del u, C1, C2, rho, inv_rho, k1, k2, k3, k4
    gc.collect()
    torch.cuda.empty_cache()

    # Estimate Pretorius 15-digit bisection walltime:
    # 50 bisection runs x 10,000 RK4 steps/run (typical stretched/6-level AMR equivalent)
    est_1run_min = (10_000 * ms_step / 1000.0) / 60.0
    est_50run_hrs = 50.0 * est_1run_min / 60.0

    return {
        "grid": f"35 x {Nr}x{Nz} FP64 (full RK4 + 4th-FD + KO6 + quadratic Christoffel contractions)",
        "n_steps": n_steps,
        "ms_per_rk4_step": round(ms_step, 3),
        "peak_alloc_gb": round(peak_alloc_gb, 3),
        "peak_reserved_gb": round(peak_res_gb, 3),
        "est_10k_steps_single_run_min": round(est_1run_min, 2),
        "est_50run_bisection_hours": round(est_50run_hrs, 2),
    }


def main():
    gc.collect()
    torch.cuda.empty_cache()
    torch.cuda.reset_peak_memory_stats()

    print("=== PROBE 3 (A4 & E5 Engine): 2+1 Axisymmetric Vacuum Twist-Wave FP64 ===", flush=True)
    # 3 nested grids: 129x257, 257x513, 513x1025 at exact T_final = 4.0 (214, 427 -> use T_final=4.6875 for exact 2x step doubling!)
    # h_c = 12/128 = 0.09375; cfl=0.20 => dt_c = 0.01875; 250 steps => T_final = 4.6875!
    # h_m = 12/256 = 0.046875; 500 steps => T_final = 4.6875!
    # h_f = 12/512 = 0.0234375; 1000 steps => T_final = 4.6875!
    T_final = 4.6875
    u_c, info_c = run_twist_grid(128, 256, T_final=T_final, cfl=0.20)
    print(f"  [Coarse 129x257, 250 steps] {info_c}", flush=True)
    u_m, info_m = run_twist_grid(256, 512, T_final=T_final, cfl=0.20)
    print(f"  [Medium 257x513, 500 steps] {info_m}", flush=True)
    u_f, info_f = run_twist_grid(512, 1024, T_final=T_final, cfl=0.20)
    print(f"  [Fine   513x1025, 1000 steps] {info_f}", flush=True)

    twist_peak_alloc_gb = round(torch.cuda.max_memory_allocated() / 1e9, 3)
    twist_peak_res_gb = round(torch.cuda.max_memory_reserved() / 1e9, 3)

    # Exact 3-grid Richardson convergence on coinciding grid nodes!
    um_sub = u_m[:, ::2, ::2]
    uf_sub = u_f[:, ::4, ::4]
    uf_med = u_f[:, ::2, ::2]

    conv = {}
    names = ["phi", "pi_phi", "h_plus_bar", "pi_plus", "h_cross_bar_twist", "pi_cross"]
    for idx, nm in enumerate(names):
        e_cm = float(torch.linalg.norm(u_c[idx] - um_sub[idx]).item()) / math.sqrt(u_c[idx].numel())
        e_mf = float(torch.linalg.norm(um_sub[idx] - uf_sub[idx]).item()) / math.sqrt(u_c[idx].numel())
        order_all = math.log2(e_cm / (e_mf + 1e-30)) if e_mf > 0 else float("nan")
        # Specifically ON the symmetry axis rho=0!
        ax_cm = float(torch.linalg.norm(u_c[idx, 0, :] - um_sub[idx, 0, :]).item()) / math.sqrt(u_c.shape[2])
        ax_mf = float(torch.linalg.norm(um_sub[idx, 0, :] - uf_sub[idx, 0, :]).item()) / math.sqrt(u_c.shape[2])
        order_ax = math.log2(ax_cm / (ax_mf + 1e-30)) if ax_mf > 0 else float("nan")
        conv[nm] = {
            "L2_coarse_med": float(f"{e_cm:.3e}"),
            "L2_med_fine": float(f"{e_mf:.3e}"),
            "order_interior": round(order_all, 3),
            "axis_L2_coarse_med": float(f"{ax_cm:.3e}"),
            "axis_L2_med_fine": float(f"{ax_mf:.3e}"),
            "order_axis_rho0": round(order_ax, 3),
        }
        print(f"  [Conv {nm:18s}] order_all={order_all:.3f} (e_cm={e_cm:.2e}, e_mf={e_mf:.2e}) | order_axis={order_ax:.3f}", flush=True)

    del u_c, u_m, u_f, um_sub, uf_sub, uf_med
    gc.collect()
    torch.cuda.empty_cache()

    # Part B: Realistic Full 35-field GHG FP64 RK4 Throughput Benchmark!
    print("  Running realistic 35-field 2+1 GHG FP64 RK4 throughput benchmarks...", flush=True)
    ghg_256 = bench_full_35field_ghg_fp64(256, 512, n_steps=60)
    print(f"  [35-field GHG 256x512] {ghg_256}", flush=True)
    ghg_512 = bench_full_35field_ghg_fp64(512, 1024, n_steps=30)
    print(f"  [35-field GHG 512x1024] {ghg_512}", flush=True)

    receipt = {
        "probe": "Probe3_A4_E5_2plus1_Axisymmetric_Twist_GR",
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "twist_runs": {"coarse_129x257": info_c, "medium_257x513": info_m, "fine_513x1025": info_f},
        "twist_peak_vram_alloc_gb": twist_peak_alloc_gb,
        "twist_peak_vram_reserved_gb": twist_peak_res_gb,
        "richardson_convergence": conv,
        "full_35field_ghg_benchmarks": {"256x512": ghg_256, "512x1024": ghg_512},
    }
    out_p = os.path.join(OUT_DIR, "probe3_A4_receipt.json")
    with open(out_p, "w", encoding="utf-8") as fp:
        json.dump(receipt, fp, indent=2)
    print("Saved:", out_p, flush=True)


if __name__ == "__main__":
    main()
