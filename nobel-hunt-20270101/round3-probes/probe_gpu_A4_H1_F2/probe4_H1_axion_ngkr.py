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


def make_kr_grid(N=128, L=1.0, device="cuda"):
    dx = L / N
    k1 = 2.0 * math.pi * torch.fft.fftfreq(N, d=dx, device=device, dtype=torch.float32)
    kr = 2.0 * math.pi * torch.fft.rfftfreq(N, d=dx, device=device, dtype=torch.float32)
    kx, ky, kz = torch.meshgrid(k1, k1, kr, indexing="ij")
    k2 = kx * kx + ky * ky + kz * kz
    inv_k2 = torch.where(k2 > 0, 1.0 / torch.clamp(k2, min=1e-30), torch.zeros_like(k2))
    return {
        "N": N, "L": L, "dx": dx,
        "kx": kx, "ky": ky, "kz": kz, "k2": k2, "inv_k2": inv_k2,
    }


def cic_deposit_vector(pos, vec, N, L):
    # Deposit 3-vector `vec` (Ns, 3) located at `pos` (Ns, 3) onto periodic N^3 grid using trilinear CIC.
    # Returns density J of shape (3, N, N, N) such that sum(J) * dx^3 == sum(vec).
    dx = L / N
    inv_dV = 1.0 / (dx ** 3)
    u = (pos / dx) % N
    i0 = torch.floor(u).to(torch.int64) % N
    f = u - torch.floor(u)
    i1 = (i0 + 1) % N

    wx0, wy0, wz0 = 1.0 - f[:, 0], 1.0 - f[:, 1], 1.0 - f[:, 2]
    wx1, wy1, wz1 = f[:, 0], f[:, 1], f[:, 2]

    grid = torch.zeros((3, N * N * N), device=pos.device, dtype=torch.float32)
    N2 = N * N
    for ix, wx in ((i0[:, 0], wx0), (i1[:, 0], wx1)):
        for iy, wy in ((i0[:, 1], wy0), (i1[:, 1], wy1)):
            for iz, wz in ((i0[:, 2], wz0), (i1[:, 2], wz1)):
                w = (wx * wy * wz) * inv_dV
                flat_idx = ix * N2 + iy * N + iz
                for c in range(3):
                    grid[c].index_add_(0, flat_idx, vec[:, c] * w)
    return grid.view(3, N, N, N)


def cic_sample_4fields(pos, P, Q, N, L):
    # Adjoint trilinear CIC sampling of P (3, N, N, N) and Q (N, N, N) at pos (Ns, 3).
    dx = L / N
    u = (pos / dx) % N
    i0 = torch.floor(u).to(torch.int64) % N
    f = u - torch.floor(u)
    i1 = (i0 + 1) % N

    wx0, wy0, wz0 = 1.0 - f[:, 0], 1.0 - f[:, 1], 1.0 - f[:, 2]
    wx1, wy1, wz1 = f[:, 0], f[:, 1], f[:, 2]

    P_out = torch.zeros((pos.shape[0], 3), device=pos.device, dtype=torch.float32)
    Q_out = torch.zeros((pos.shape[0],), device=pos.device, dtype=torch.float32)
    for ix, wx in ((i0[:, 0], wx0), (i1[:, 0], wx1)):
        for iy, wy in ((i0[:, 1], wy0), (i1[:, 1], wy1)):
            for iz, wz in ((i0[:, 2], wz0), (i1[:, 2], wz1)):
                w = wx * wy * wz
                for c in range(3):
                    P_out[:, c] += P[c, ix, iy, iz] * w
                Q_out += Q[ix, iy, iz] * w
    return P_out, Q_out


def smooth_gaussian_3d(field, r_star, g):
    # Apply isotropic Gaussian filter exp(-0.5 * k^2 * r_star^2) in Fourier space
    # Note: applying once on deposit and once on sampling yields total kernel exp(-k^2 * r_star^2),
    # which is exact adjoint (preserves energy!) and gives exact 2D Green's shift:
    # G(r_star) - G(2*r_star) = ln(2)/(2*pi) => Delta_mu = pi * f_a^2 * ln(2)!
    filt = torch.exp(-0.5 * g["k2"] * (r_star * r_star))
    fk = torch.fft.rfftn(field, dim=(-3, -2, -1))
    return torch.fft.irfftn(fk * filt, s=(g["N"], g["N"], g["N"]), dim=(-3, -2, -1))


def init_static_kr_field(loops_X, r_star, g, fa=1.0):
    # Solve exact static Kalb-Ramond constraint curl(P) = -J_A, div(P) = 0:
    # J_A = 2*pi*fa * sum_seg dX * delta(x - X_mid), smoothed by exp(-0.5 * k^2 * r_star^2)
    # In Fourier space: i k x P_k = -J_A_k  =>  P_k = (i k x J_A_k) / k^2 ?
    # CHECK SIGN CAREFULLY!
    #   i k x (i k x J) = -k x (k x J) = -(k (k.J) - k^2 J) = +k^2 J (for div J = 0)!
    #   We need i k x P_k = -J_A_k  =>  P_k = -(i k x J_A_k) / k^2 !!
    #   Check: i k x (-(i k x J)/k^2) = -(i k x (i k x J))/k^2 = -(+k^2 J)/k^2 = -J! EXACT!
    J_raw = torch.zeros((3, g["N"], g["N"], g["N"]), device=g["kx"].device, dtype=torch.float32)
    for X in loops_X:
        X_next = torch.roll(X, -1, dims=0)
        dX = X_next - X
        # Periodic minimum-image wrap of dX
        dX = dX - g["L"] * torch.round(dX / g["L"])
        X_mid = (X + 0.5 * dX) % g["L"]
        J_raw = J_raw + cic_deposit_vector(X_mid, (2.0 * math.pi * fa) * dX, g["N"], g["L"])

    filt = torch.exp(-0.5 * g["k2"] * (r_star * r_star))
    Jk = torch.fft.rfftn(J_raw, dim=(-3, -2, -1)) * filt
    kx, ky, kz, inv_k2 = g["kx"], g["ky"], g["kz"], g["inv_k2"]

    # k x Jk
    cx = ky * Jk[2] - kz * Jk[1]
    cy = kz * Jk[0] - kx * Jk[2]
    cz = kx * Jk[1] - ky * Jk[0]
    Pk = torch.stack([-1j * cx * inv_k2, -1j * cy * inv_k2, -1j * cz * inv_k2], dim=0)
    P0 = torch.fft.irfftn(Pk, s=(g["N"], g["N"], g["N"]), dim=(-3, -2, -1))
    Q0 = torch.zeros((g["N"], g["N"], g["N"]), device=g["kx"].device, dtype=torch.float32)
    return P0, Q0, J_raw


def compute_loop_geometry(X, V, L):
    # Central difference tangent dX_ds per vertex, using periodic loop wrap
    Xp = torch.roll(X, -1, dims=0)
    Xm = torch.roll(X, +1, dims=0)
    # Segment vectors forward & backward
    dX_f = Xp - X
    dX_f = dX_f - L * torch.round(dX_f / L)
    dX_b = X - Xm
    dX_b = dX_b - L * torch.round(dX_b / L)
    # Vertex tangent element (represents X' d_sigma)
    dX = 0.5 * (dX_f + dX_b)
    return dX, dX_f, dX_b


def compute_energies(loops_X, loops_V, P, Q, mu_bare, g):
    # Bulk KR energy: 0.5 * sum(|P|^2 + Q^2) * dx^3
    dV = g["dx"] ** 3
    e_bulk = float(0.5 * ((P * P).sum() + (Q * Q).sum()).item() * dV)
    # Relativistic Nambu-Goto string energy: sum_seg mu_bare * |dX_seg| / sqrt(1 - v_perp^2)
    e_str = 0.0
    for X, V in zip(loops_X, loops_V):
        X_next = torch.roll(X, -1, dims=0)
        dX = X_next - X
        dX = dX - g["L"] * torch.round(dX / g["L"])
        V_mid = 0.5 * (V + torch.roll(V, -1, dims=0))
        ds = torch.linalg.norm(dX, dim=-1).clamp(min=1e-12)
        t_hat = dX / ds[:, None]
        v_par = (V_mid * t_hat).sum(dim=-1, keepdim=True) * t_hat
        v_perp2 = ((V_mid - v_par) ** 2).sum(dim=-1).clamp(max=0.9999)
        gamma = 1.0 / torch.sqrt(1.0 - v_perp2)
        e_str += float((mu_bare * ds * gamma).sum().item())
    return e_str, e_bulk, e_str + e_bulk


def compute_string_kr_force_and_jc(loops_X, loops_V, P, Q, r_star, g, fa=1.0):
    # Adjoint-filtered P_reg, Q_reg for force on string, and J_C for bulk evolution
    P_sm = smooth_gaussian_3d(P, r_star, g)
    Q_sm = smooth_gaussian_3d(Q, r_star, g)

    J_C_raw = torch.zeros((3, g["N"], g["N"], g["N"]), device=P.device, dtype=torch.float32)
    forces = []
    for X, V in zip(loops_X, loops_V):
        dX, _, _ = compute_loop_geometry(X, V, g["L"])
        P_loc, Q_loc = cic_sample_4fields(X, P_sm, Q_sm, g["N"], g["L"])
        # Exact Kalb-Ramond force per vertex (integrated over d_sigma):
        # F_KR = 2*pi*fa * [ dX x P_loc - Q_loc * (V x dX) ]
        vx_dx = torch.cross(V, dX, dim=-1)
        f_kr = (2.0 * math.pi * fa) * (torch.cross(dX, P_loc, dim=-1) - Q_loc[:, None] * vx_dx)
        forces.append(f_kr)
        J_C_raw = J_C_raw + cic_deposit_vector(X, (2.0 * math.pi * fa) * vx_dx, g["N"], g["L"])

    J_C_sm = smooth_gaussian_3d(J_C_raw, r_star, g)
    return forces, J_C_sm


def compute_ng_rhs(loops_X, loops_V, P, Q, mu_bare, r_star, g, fa=1.0, seg_damp=0.0):
    # Coupled relativistic string + gauge-invariant 3D Kalb-Ramond bulk RHS
    # Using canonical momentum per vertex: p_i = mu_bare * ds_i * gamma_i * v_i  (approximated cleanly via
    # vertex mass m_i = mu_bare * eps_i where eps_i = ds_i * gamma_i; exact in orthogonal gauge!)
    forces_kr, J_C_sm = compute_string_kr_force_and_jc(loops_X, loops_V, P, Q, r_star, g, fa=fa)

    # Bulk spectral RHS: dP/dt = grad(Q) + J_C_sm, dQ/dt = div(P)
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

    dX_list = []
    dV_list = []
    for X, V, f_kr in zip(loops_X, loops_V, forces_kr):
        _, dX_f, dX_b = compute_loop_geometry(X, V, g["L"])
        ds_f = torch.linalg.norm(dX_f, dim=-1).clamp(min=1e-12)
        ds_b = torch.linalg.norm(dX_b, dim=-1).clamp(min=1e-12)
        ds_v = 0.5 * (ds_f + ds_b)

        # Relativistic Nambu-Goto tension force on vertex i:
        # F_NG = mu_bare * [ (dX_f / (ds_f * gamma_f)) - (dX_b / (ds_b * gamma_b)) ]
        # where gamma_seg = 1 / sqrt(1 - v_perp^2)
        Vf = 0.5 * (V + torch.roll(V, -1, dims=0))
        Vb = 0.5 * (V + torch.roll(V, +1, dims=0))
        tf = dX_f / ds_f[:, None]
        tb = dX_b / ds_b[:, None]
        vpf2 = ((Vf - (Vf * tf).sum(-1, keepdim=True) * tf) ** 2).sum(-1).clamp(max=0.995)
        vpb2 = ((Vb - (Vb * tb).sum(-1, keepdim=True) * tb) ** 2).sum(-1).clamp(max=0.995)
        gf = 1.0 / torch.sqrt(1.0 - vpf2)
        gb = 1.0 / torch.sqrt(1.0 - vpb2)

        f_ng = mu_bare * (tf / gf[:, None] - tb / gb[:, None])

        # Vertex transverse velocity & gamma
        t_v = 0.5 * (tf + tb)
        t_v = t_v / torch.linalg.norm(t_v, dim=-1, keepdim=True).clamp(min=1e-12)
        v_par = (V * t_v).sum(-1, keepdim=True) * t_v
        v_perp = V - v_par
        v2 = (v_perp ** 2).sum(-1).clamp(max=0.995)
        gamma_v = 1.0 / torch.sqrt(1.0 - v2)

        # Relativistic transverse acceleration: d/dt(m gamma v) = F_tot
        # => m gamma * [ a + gamma^2 (v.a) v ] = F_tot
        # => a = (1 / (m gamma)) * [ F_tot - (v . F_tot) v ]   (exact relativistic identity!)
        f_tot = f_ng + f_kr
        # Project force perpendicular to string tangent (reparametrization invariance)
        f_tot_perp = f_tot - (f_tot * t_v).sum(-1, keepdim=True) * t_v
        m_v = mu_bare * ds_v
        v_dot_f = (v_perp * f_tot_perp).sum(-1, keepdim=True)
        a_v = (f_tot_perp - v_dot_f * v_perp) / (m_v * gamma_v)[:, None]

        if seg_damp > 0.0:
            # Optional light tangential relaxation to measure kink stability cleanly
            a_v = a_v + seg_damp * (dX_f - dX_b)

        dX_list.append(v_perp)
        dV_list.append(a_v)

    return dX_list, dV_list, dP, dQ


def make_circular_loop(R0=0.25, Ns=256, L=1.0, device="cuda"):
    ang = torch.linspace(0.0, 2.0 * math.pi, Ns + 1, device=device, dtype=torch.float32)[:-1]
    X = torch.zeros((Ns, 3), device=device, dtype=torch.float32)
    X[:, 0] = 0.5 * L + R0 * torch.cos(ang)
    X[:, 1] = 0.5 * L + R0 * torch.sin(ang)
    X[:, 2] = 0.5 * L
    V = torch.zeros_like(X)
    return X, V


def measure_static_force_invariance(R0, r_star, T_log_ref, r_star_ref, g, fa=1.0):
    # Kim-Lee (2612.31357): mu(r_star) = pi * fa^2 * (T_log_ref + ln(r_star / r_star_ref))
    mu_bare = math.pi * (fa ** 2) * (T_log_ref + math.log(r_star / r_star_ref))
    X, V = make_circular_loop(R0=R0, Ns=256, L=g["L"], device=g["kx"].device)
    P0, Q0, _ = init_static_kr_field([X], r_star, g, fa=fa)
    forces_kr, _ = compute_string_kr_force_and_jc([X], [V], P0, Q0, r_star, g, fa=fa)

    # Radial projection (inward positive)
    ctr = torch.tensor([0.5 * g["L"], 0.5 * g["L"], 0.5 * g["L"]], device=X.device)
    r_vec = X - ctr[None, :]
    r_hat = r_vec / torch.linalg.norm(r_vec, dim=-1, keepdim=True)
    _, dX_f, dX_b = compute_loop_geometry(X, V, g["L"])
    ds_v = 0.5 * (torch.linalg.norm(dX_f, dim=-1) + torch.linalg.norm(dX_b, dim=-1))

    # Force per unit arc length (inward = -r_hat)
    f_kr_inward = float((-(forces_kr[0] * r_hat).sum(-1) / ds_v).mean().item())
    f_ng_inward = mu_bare / R0
    f_tot_inward = f_ng_inward + f_kr_inward
    e_str, e_bulk, e_tot = compute_energies([X], [V], P0, Q0, mu_bare, g)
    return {
        "r_star_dx": round(r_star / g["dx"], 3),
        "mu_bare": round(mu_bare, 6),
        "f_ng_inward": round(f_ng_inward, 6),
        "f_kr_inward": round(f_kr_inward, 6),
        "f_tot_inward": round(f_tot_inward, 6),
        "E_str0": round(e_str, 6),
        "E_bulk0": round(e_bulk, 6),
        "E_tot0": round(e_tot, 6),
    }


def run_circular_collapse(R0, r_star, T_log_ref, r_star_ref, g, n_steps=160, dt=None, fa=1.0):
    mu_bare = math.pi * (fa ** 2) * (T_log_ref + math.log(r_star / r_star_ref))
    X, V = make_circular_loop(R0=R0, Ns=256, L=g["L"], device=g["kx"].device)
    P, Q, _ = init_static_kr_field([X], r_star, g, fa=fa)
    if dt is None:
        dt = 0.35 * g["dx"]

    loops_X = [X]
    loops_V = [V]
    e_str0, e_bulk0, e_tot0 = compute_energies(loops_X, loops_V, P, Q, mu_bare, g)

    ctr = torch.tensor([0.5 * g["L"], 0.5 * g["L"], 0.5 * g["L"]], device=X.device)
    R_hist = [R0]
    t_hist = [0.0]
    E_hist = [e_tot0]
    has_nan = False

    torch.cuda.synchronize()
    t0 = time.perf_counter()

    for step in range(1, n_steps + 1):
        # RK4 coupled integration
        dX1, dV1, dP1, dQ1 = compute_ng_rhs(loops_X, loops_V, P, Q, mu_bare, r_star, g, fa=fa)
        X2 = [(x + 0.5 * dt * dx) % g["L"] for x, dx in zip(loops_X, dX1)]
        V2 = [v + 0.5 * dt * dv for v, dv in zip(loops_V, dV1)]
        dX2, dV2, dP2, dQ2 = compute_ng_rhs(X2, V2, P + 0.5 * dt * dP1, Q + 0.5 * dt * dQ1, mu_bare, r_star, g, fa=fa)

        X3 = [(x + 0.5 * dt * dx) % g["L"] for x, dx in zip(loops_X, dX2)]
        V3 = [v + 0.5 * dt * dv for v, dv in zip(loops_V, dV2)]
        dX3, dV3, dP3, dQ3 = compute_ng_rhs(X3, V3, P + 0.5 * dt * dP2, Q + 0.5 * dt * dQ2, mu_bare, r_star, g, fa=fa)

        X4 = [(x + dt * dx) % g["L"] for x, dx in zip(loops_X, dX3)]
        V4 = [v + dt * dv for v, dv in zip(loops_V, dV3)]
        dX4, dV4, dP4, dQ4 = compute_ng_rhs(X4, V4, P + dt * dP3, Q + dt * dQ3, mu_bare, r_star, g, fa=fa)

        loops_X = [(x + (dt / 6.0) * (a + 2 * b + 2 * c + d)) % g["L"] for x, a, b, c, d in zip(loops_X, dX1, dX2, dX3, dX4)]
        loops_V = [v + (dt / 6.0) * (a + 2 * b + 2 * c + d) for v, a, b, c, d in zip(loops_V, dV1, dV2, dV3, dV4)]
        P = P + (dt / 6.0) * (dP1 + 2 * dP2 + 2 * dP3 + dP4)
        Q = Q + (dt / 6.0) * (dQ1 + 2 * dQ2 + 2 * dQ3 + dQ4)

        r_now = float(torch.linalg.norm(loops_X[0] - ctr[None, :], dim=-1).mean().item())
        if not math.isfinite(r_now):
            has_nan = True
            break
        R_hist.append(r_now)
        t_hist.append(step * dt)
        if step % 10 == 0 or step == n_steps:
            es, eb, et = compute_energies(loops_X, loops_V, P, Q, mu_bare, g)
            E_hist.append(et)
        if r_now < 0.04:
            break

    torch.cuda.synchronize()
    wall_s = time.perf_counter() - t0
    steps_done = len(R_hist) - 1

    # Interpolate halving time t_1/2 (where R(t) = 0.5 * R0) and dynamic acceleration at t = 0.12 (well past 2*r_star)
    R_arr = np.array(R_hist)
    t_arr = np.array(t_hist)
    t_half = None
    for i in range(1, len(R_arr)):
        if R_arr[i] <= 0.5 * R0:
            frac = (R_arr[i - 1] - 0.5 * R0) / (R_arr[i - 1] - R_arr[i] + 1e-30)
            t_half = float(t_arr[i - 1] + frac * (t_arr[i] - t_arr[i - 1]))
            break

    # Dynamic radial acceleration a(t) = d2R/dt2 averaged over window t in [0.10, 0.20] (after self-field relaxation!)
    idx_lo = int(np.searchsorted(t_arr, 0.10))
    idx_hi = int(np.searchsorted(t_arr, 0.20))
    if idx_hi > idx_lo + 4 and idx_hi < len(R_arr) - 1:
        d2R = (R_arr[idx_lo + 1:idx_hi + 1] - 2.0 * R_arr[idx_lo:idx_hi] + R_arr[idx_lo - 1:idx_hi - 1]) / (dt * dt)
        a_dyn = float(np.mean(d2R))
    else:
        a_dyn = float("nan")

    # High-frequency segment oscillation diagnostic (max deviation from circularity)
    radii = torch.linalg.norm(loops_X[0] - ctr[None, :], dim=-1)
    circ_jitter = float((radii.std() / (radii.mean() + 1e-12)).item())

    es_f, eb_f, et_f = compute_energies(loops_X, loops_V, P, Q, mu_bare, g)
    rel_dE = abs(et_f - e_tot0) / (e_tot0 + 1e-30)
    max_rel_dE = max(abs(e - e_tot0) / (e_tot0 + 1e-30) for e in E_hist)

    return {
        "r_star_dx": round(r_star / g["dx"], 3),
        "T_log_ref": T_log_ref,
        "steps_done": steps_done,
        "wall_s": round(wall_s, 3),
        "ms_per_step": round(1000.0 * wall_s / max(steps_done, 1), 3),
        "has_nan": has_nan,
        "R_final": round(float(R_arr[-1]), 5),
        "t_half": round(t_half, 6) if t_half is not None else None,
        "t_half_NG_analytic": round(0.5 * math.pi * R0 * (math.acos(0.5) / (0.5 * math.pi)), 6),  # R(t)=R0 cos(t/R0) => t_1/2 = R0 * pi/3!
        "a_dyn_window_0.10_0.20": round(a_dyn, 5),
        "circ_jitter": float(f"{circ_jitter:.3e}"),
        "E_str_init_final": [round(e_str0, 5), round(es_f, 5)],
        "E_bulk_init_final": [round(e_bulk0, 5), round(eb_f, 5)],
        "max_rel_dE": float(f"{max_rel_dE:.3e}"),
        "final_rel_dE": float(f"{rel_dE:.3e}"),
    }


def run_reconnection_kink_stress_test(r_star, T_log=20.0, g=None, n_steps=150, fa=1.0):
    # Two-string 90-degree crossing intercommutation stress test!
    # Start with two straight periodic strings along x (at y=0.5, z=0.5) and y (at x=0.5, z=0.5)
    # that JUST intercommuted (re-spliced into ONE single periodic loop with TWO sharp 90-degree kinks
    # — or equivalently two kinked strands wrapping around the periodic box!).
    # Construct two continuous periodic strands that turn 90 deg at (0.5, 0.5, 0.5):
    # Strand A: comes along +x from x=0..0.5 at y=0.5, turns onto +y from y=0.5..1.0 at x=0.5 (90-deg kink at corner!)
    # Strand B: comes along +y from y=0..0.5 at x=0.5, turns onto +x from x=0.5..1.0 at y=0.5 (90-deg kink at corner!)
    # Together they form a closed periodic topology with ZERO net winding boundary mismatch (winding (1,1,0) each, wait:
    # A ends at (0.5, 1.0) == (0.5, 0.0) which is the start of B, and B ends at (1.0, 0.5) == (0.0, 0.5) which is start of A!
    # So A + B is ONE SINGLE CLOSED PERIODIC LOOP of 256 segments with TWO sharp 90-degree reconnection kinks!).
    L = g["L"]
    Ns = 256
    q = Ns // 4  # 64 segments per leg
    s = torch.linspace(0.0, 0.5 * L, q + 1, device=g["kx"].device, dtype=torch.float32)[:-1]
    c05 = torch.full_like(s, 0.5 * L)

    # Leg 1: x in [0, 0.5], y = 0.5 -> sharp 90-deg kink at (0.5, 0.5)
    p1 = torch.stack([s, c05, c05], dim=-1)
    # Leg 2: x = 0.5, y in [0.5, 1.0] -> wraps cleanly to (0.5, 0.0)
    p2 = torch.stack([c05, 0.5 * L + s, c05], dim=-1)
    # Leg 3: x = 0.5, y in [0, 0.5] -> sharp 90-deg kink at (0.5, 0.5) (slight z-offset 1.5*dx to separate the two post-reconnection kinks!)
    z_off = 1.5 * g["dx"]
    p3 = torch.stack([c05, s, c05 + z_off], dim=-1)
    # Leg 4: x in [0.5, 1.0], y = 0.5 -> wraps to (0.0, 0.5)
    p4 = torch.stack([0.5 * L + s, c05, c05 + z_off], dim=-1)

    # Smoothly connect z_off across periodic wrap via tiny cosine ramp so ONLY the two 90-deg kinks are sharp!
    X = torch.cat([p1, p2, p3, p4], dim=0)
    # Actually keep both strands in z=0.5 plane? If separated by z_off, they would jump at wrap (0.5, 1.0)->(0.5, 0.0).
    # Better: make a single closed kinked square loop (side 0.4, 4 sharp 90-deg reconnection kinks!) inside the box,
    # which is 100% periodic-wrap-free AND tests 4 simultaneous 90-degree reconnection kinks with full KR self-force!
    side = 0.40 * L
    lo, hi = 0.5 * L - 0.5 * side, 0.5 * L + 0.5 * side
    t = torch.linspace(0.0, side, q + 1, device=g["kx"].device, dtype=torch.float32)[:-1]
    e1 = torch.stack([lo + t, torch.full_like(t, lo), c05], dim=-1)
    e2 = torch.stack([torch.full_like(t, hi), lo + t, c05], dim=-1)
    e3 = torch.stack([hi - t, torch.full_like(t, hi), c05], dim=-1)
    e4 = torch.stack([torch.full_like(t, lo), hi - t, c05], dim=-1)
    X = torch.cat([e1, e2, e3, e4], dim=0)
    V = torch.zeros_like(X)

    mu_bare = math.pi * (fa ** 2) * T_log
    P, Q, _ = init_static_kr_field([X], r_star, g, fa=fa)
    dt = 0.30 * g["dx"]

    loops_X = [X]
    loops_V = [V]
    es0, eb0, et0 = compute_energies(loops_X, loops_V, P, Q, mu_bare, g)

    # Measure initial segment-length uniformity and curvature/UV roughness
    def uv_roughness(X_cur):
        _, dXf, dXb = compute_loop_geometry(X_cur, V, L)
        tf = dXf / torch.linalg.norm(dXf, dim=-1, keepdim=True).clamp(min=1e-12)
        tb = dXb / torch.linalg.norm(dXb, dim=-1, keepdim=True).clamp(min=1e-12)
        # Sum of bending angles |t_f - t_b| (total turning angle; smooth convex loop = 2*pi ~ 6.283!)
        # If sawtooth UV oscillation develops on segments, total turning angle explodes >> 2*pi!
        turn = float(torch.linalg.norm(tf - tb, dim=-1).sum().item())
        ds = torch.linalg.norm(dXf, dim=-1)
        ds_ratio = float((ds.max() / ds.min().clamp(min=1e-12)).item())
        return turn, ds_ratio

    turn0, dsr0 = uv_roughness(X)
    has_nan = False
    max_rel_dE = 0.0
    max_turn = turn0
    max_v = 0.0
    blowup_step = None

    torch.cuda.synchronize()
    t0 = time.perf_counter()

    for step in range(1, n_steps + 1):
        dX1, dV1, dP1, dQ1 = compute_ng_rhs(loops_X, loops_V, P, Q, mu_bare, r_star, g, fa=fa)
        X2 = [(x + 0.5 * dt * dx) % L for x, dx in zip(loops_X, dX1)]
        V2 = [v + 0.5 * dt * dv for v, dv in zip(loops_V, dV1)]
        dX2, dV2, dP2, dQ2 = compute_ng_rhs(X2, V2, P + 0.5 * dt * dP1, Q + 0.5 * dt * dQ1, mu_bare, r_star, g, fa=fa)

        X3 = [(x + 0.5 * dt * dx) % L for x, dx in zip(loops_X, dX2)]
        V3 = [v + 0.5 * dt * dv for v, dv in zip(loops_V, dV2)]
        dX3, dV3, dP3, dQ3 = compute_ng_rhs(X3, V3, P + 0.5 * dt * dP2, Q + 0.5 * dt * dQ2, mu_bare, r_star, g, fa=fa)

        X4 = [(x + dt * dx) % L for x, dx in zip(loops_X, dX3)]
        V4 = [v + dt * dv for v, dv in zip(loops_V, dV3)]
        dX4, dV4, dP4, dQ4 = compute_ng_rhs(X4, V4, P + dt * dP3, Q + dt * dQ3, mu_bare, r_star, g, fa=fa)

        loops_X = [(x + (dt / 6.0) * (a + 2 * b + 2 * c + d)) % L for x, a, b, c, d in zip(loops_X, dX1, dX2, dX3, dX4)]
        loops_V = [v + (dt / 6.0) * (a + 2 * b + 2 * c + d) for v, a, b, c, d in zip(loops_V, dV1, dV2, dV3, dV4)]
        P = P + (dt / 6.0) * (dP1 + 2 * dP2 + 2 * dP3 + dP4)
        Q = Q + (dt / 6.0) * (dQ1 + 2 * dQ2 + 2 * dQ3 + dQ4)

        vmax_now = float(torch.linalg.norm(loops_V[0], dim=-1).max().item())
        if not math.isfinite(vmax_now):
            has_nan = True
            blowup_step = step
            break
        max_v = max(max_v, vmax_now)
        if step % 15 == 0 or step == n_steps:
            _, _, et = compute_energies(loops_X, loops_V, P, Q, mu_bare, g)
            max_rel_dE = max(max_rel_dE, abs(et - et0) / (et0 + 1e-30))
            turn_now, dsr_now = uv_roughness(loops_X[0])
            max_turn = max(max_turn, turn_now)
            if turn_now > 50.0 and blowup_step is None:
                blowup_step = step

    torch.cuda.synchronize()
    wall_s = time.perf_counter() - t0
    turn_f, dsr_f = uv_roughness(loops_X[0]) if not has_nan else (float("nan"), float("nan"))
    es_f, eb_f, et_f = compute_energies(loops_X, loops_V, P, Q, mu_bare, g) if not has_nan else (float("nan"), float("nan"), float("nan"))

    return {
        "setup": "256-seg closed 4x90-deg sharp-kink reconnection loop + 128^3 KR bulk (ZERO artificial string damping)",
        "r_star_dx": round(r_star / g["dx"], 3),
        "T_log": T_log,
        "steps_attempted": n_steps,
        "wall_s": round(wall_s, 3),
        "has_nan": has_nan,
        "blowup_or_uv_ringing_step": blowup_step,
        "max_v_over_c": round(max_v, 5),
        "total_turning_angle_init_max_final": [round(turn0, 3), round(max_turn, 3), round(turn_f, 3) if math.isfinite(turn_f) else None],
        "seg_length_max_over_min_init_final": [round(dsr0, 3), round(dsr_f, 3) if math.isfinite(dsr_f) else None],
        "max_rel_dE": float(f"{max_rel_dE:.3e}"),
        "final_rel_dE": float(f"{abs(et_f - et0)/(et0+1e-30):.3e}") if math.isfinite(et_f) else None,
        "E_bulk_init_final": [round(eb0, 5), round(eb_f, 5) if math.isfinite(eb_f) else None],
    }


def main():
    gc.collect()
    torch.cuda.empty_cache()
    torch.cuda.reset_peak_memory_stats()

    g = make_kr_grid(N=128, L=1.0, device="cuda")
    dx = g["dx"]
    R0 = 0.25  # 32 * dx
    r_star_1 = 2.5 * dx
    r_star_2 = 5.0 * dx  # exact 2 * r_star

    print("=== PROBE 4 (H1): 128^3 GPU Kalb-Ramond + Kim-Lee (2612.31357) Axion String EFT ===", flush=True)

    # 1. Exact static force & energy r_star -> 2*r_star invariance test at T_log = 10 and T_log = 50
    static_tests = {}
    for T_log in [10.0, 50.0]:
        s1 = measure_static_force_invariance(R0, r_star_1, T_log, r_star_1, g)
        s2 = measure_static_force_invariance(R0, r_star_2, T_log, r_star_1, g)
        f_err = abs(s2["f_tot_inward"] - s1["f_tot_inward"]) / abs(s1["f_tot_inward"])
        e_err = abs(s2["E_tot0"] - s1["E_tot0"]) / abs(s1["E_tot0"])
        static_tests[f"T{int(T_log)}"] = {
            "r_star": s1, "2r_star": s2,
            "rel_force_invariance_err": float(f"{f_err:.4e}"),
            "rel_total_energy_invariance_err": float(f"{e_err:.4e}"),
        }
        print(f"  [Static Kim-Lee T={int(T_log)}] f(r*)={s1['f_tot_inward']} vs f(2r*)={s2['f_tot_inward']} => err={100*f_err:.3f}% | E_tot err={100*e_err:.3f}%", flush=True)

    # 2. Dynamic circular collapse invariance test: r_star vs 2*r_star at T_log = 10 and T_log = 50
    dyn_tests = {}
    for T_log in [10.0, 50.0]:
        c1 = run_circular_collapse(R0, r_star_1, T_log, r_star_1, g, n_steps=160)
        c2 = run_circular_collapse(R0, r_star_2, T_log, r_star_1, g, n_steps=160)
        a_err = abs(c2["a_dyn_window_0.10_0.20"] - c1["a_dyn_window_0.10_0.20"]) / (abs(c1["a_dyn_window_0.10_0.20"]) + 1e-30)
        th_err = (abs(c2["t_half"] - c1["t_half"]) / c1["t_half"]) if (c1["t_half"] and c2["t_half"]) else None
        dyn_tests[f"T{int(T_log)}"] = {
            "r_star": c1, "2r_star": c2,
            "rel_accel_invariance_err": float(f"{a_err:.4e}"),
            "rel_thalf_invariance_err": float(f"{th_err:.4e}") if th_err is not None else None,
        }
        print(
            f"  [Dynamic Collapse T={int(T_log)}] a(r*)={c1['a_dyn_window_0.10_0.20']} vs a(2r*)={c2['a_dyn_window_0.10_0.20']} (err={100*a_err:.2f}%) | "
            f"t_1/2: {c1['t_half']} vs {c2['t_half']} (err={100*th_err if th_err else -1:.2f}%) | "
            f"dE={c1['max_rel_dE']} / {c2['max_rel_dE']} | ms/step={c1['ms_per_step']}",
            flush=True,
        )

    # 3. Sharp 90-degree reconnection kink stress test (r_star = 2.5*dx and 4.0*dx)
    kink_25 = run_reconnection_kink_stress_test(r_star_1, T_log=20.0, g=g, n_steps=150)
    kink_40 = run_reconnection_kink_stress_test(4.0 * dx, T_log=20.0, g=g, n_steps=150)
    print(f"  [Reconnection Kink Stress r*=2.5dx] {kink_25}", flush=True)
    print(f"  [Reconnection Kink Stress r*=4.0dx] {kink_40}", flush=True)

    peak_alloc_gb = round(torch.cuda.max_memory_allocated() / 1e9, 3)
    peak_res_gb = round(torch.cuda.max_memory_reserved() / 1e9, 3)
    print(f"=== PROBE 4 PEAK VRAM: alloc={peak_alloc_gb} GB, reserved={peak_res_gb} GB ===", flush=True)

    receipt = {
        "probe": "Probe4_H1_Axion_String_Worldsheet_EFT_2612_31357",
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "grid": {"N": 128, "L": 1.0, "dx": dx, "Ns": 256, "dtype": "float32"},
        "peak_vram_alloc_gb": peak_alloc_gb,
        "peak_vram_reserved_gb": peak_res_gb,
        "static_rstar_invariance": static_tests,
        "dynamic_collapse_invariance": dyn_tests,
        "reconnection_kink_stress": {"r_star_2.5dx": kink_25, "r_star_4.0dx": kink_40},
    }
    out_p = os.path.join(OUT_DIR, "probe4_H1_receipt.json")
    with open(out_p, "w", encoding="utf-8") as fp:
        json.dump(receipt, fp, indent=2)
    print("Saved:", out_p, flush=True)


if __name__ == "__main__":
    main()
