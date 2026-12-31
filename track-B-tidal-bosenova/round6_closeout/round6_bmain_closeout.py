"""
TRACK B-MAIN ROUND-6 SURGICAL CLOSEOUT (Closing Codex Round 3 Blockers B6-B11)

Exclusive RTX 5080 GPU lock (VRAM < 5 GB, Full FP64); CPU host threads capped at 2.
All outputs saved strictly inside track-B-tidal-bosenova/round6_closeout/.
Preserves ALL Wave 1-5 files in seat-1..seat-6 100% untouched.

Closes all 5 Codex Round 3 blockers:
  1. B6  : Constrained radial Hessian proof (L_{+,0} d_mu psi_0 = psi_0 != 0 vs P L_{+,0} P).
  2. B7  : 160^3 Full-FP64 resolution of ALL 5 runs in the matched standard-ramp convergence
           ladder (nu/w_ref in {4.5, 6.0, 8.0, 10.0} + static V_pond) + 160^3 5x irreversibility.
  3. B8  : Separate exact a=0 Mathieu Floquet asymptotics from empirical nonlinear GPP timing;
           matched 96^3 FP64 onset brackets (AC 6.0*w_ref vs static V_pond); exact phase/ZI/norm audit.
  4. B9-10: Exact q_m-dependent Hill obstruction & 3-subgroup Keplerian separation disclosure.
  5. B11 : Exact untruncated 2x-padded Hockney-Eastwood free-space Poisson kernel (-1/r up to
           sqrt(3)*L, cube self-integral 3*ln(2+sqrt(3))-pi/2), opposite-corner test, and 160^3 A/B test.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "2"

import json
import math
import sys
import time
import warnings
import numpy as np
from scipy.linalg import solve, eig, eigh, LinAlgWarning
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
import torch

torch.set_num_threads(2)

SEAT2_DIR = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-2"
OUT_DIR = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\round6_closeout"
OUT_JSON = os.path.join(OUT_DIR, "round6_bmain_results.json")

sys.path.insert(0, SEAT2_DIR)
from gpp_3d_gpu import compute_1d_radial_profile, M_CRIT_EXACT_1D

PI = math.pi
I_CUBE_SELF = 3.0 * math.log(2.0 + math.sqrt(3.0)) - 0.5 * math.pi  # 2.38007736397955

# Flagship parameters (exact GPU convention from round5_gpu_closure.py)
FRAC_FLAG = 0.99
M_FLAG = FRAC_FLAG * M_CRIT_EXACT_1D
WQ_REF = 3.014
OS_FLAG = 0.808
R_RMS_B2 = 0.775
TR_FLAG = PI / WQ_REF  # 0.5 * T_Q_ref = 1.042333
NU_FLAG = 2.2 * WQ_REF
OM0_FLAG = 3.2 * OS_FLAG
KAPPA_POND_FLAG = (OM0_FLAG ** 2) / NU_FLAG  # 1.0082230198...


# ==============================================================================
# PART 1: BLOCKER B6 — CONSTRAINED RADIAL HESSIAN & BORDERED TURNING-POINT PROOF
# ==============================================================================
def rational_cheb(M=80, L=2.5):
    N = 2 * M - 1
    k = np.arange(N + 1)
    x = np.cos(PI * k / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[-1] = 2.0
    c *= (-1.0) ** k
    X = np.tile(x, (N + 1, 1)).T
    D = np.outer(c, 1.0 / c) / (X - X.T + np.eye(N + 1))
    D -= np.diag(np.sum(D, axis=1))
    th = PI * k / N
    w = np.zeros(N + 1)
    ii = np.arange(1, N)
    v = np.ones(N - 1)
    for j in range(1, (N - 1) // 2 + 1):
        v -= 2.0 * np.cos(2.0 * j * th[ii]) / (4.0 * j * j - 1.0)
    w[0] = 1.0 / (N * N)
    w[N] = w[0]
    w[ii] = 2.0 * v / N

    D_ev = D[:M, :M] + D[:M, N:M - 1:-1]
    D_od = D[:M, :M] - D[:M, N:M - 1:-1]
    D2_ev = D_od @ D_ev

    xi = x[1:M]
    wi = w[1:M]
    Dx = D_ev[1:M, 1:M]
    D2x = D2_ev[1:M, 1:M]
    omx2 = 1.0 - xi * xi
    r = L * xi / omx2
    dr_dx = L * (1.0 + xi * xi) / (omx2 ** 2)
    d2r_dx2 = 2.0 * L * xi * (3.0 + xi * xi) / (omx2 ** 3)
    dx_dr = 1.0 / dr_dx
    d2x_dr2 = -d2r_dx2 / (dr_dx ** 3)
    Dr = dx_dr[:, None] * Dx
    D2r = (dx_dr ** 2)[:, None] * D2x + d2x_dr2[:, None] * Dx
    Lap0 = D2r + (2.0 / r[:, None]) * Dr
    wr = wi * dr_dx
    return r[::-1], Dr[::-1, ::-1], D2r[::-1, ::-1], Lap0[::-1, ::-1], wr[::-1]


def solve_spherical(mu_val, M_pts=80, L_map=2.5, psi_init=None):
    r, Dr, D2r, Lap0, wr = rational_cheb(M_pts, L_map)
    n = len(r)
    psi = 2.5 * np.exp(-r * r / 0.45) if psi_init is None else psi_init.copy()
    Phi = solve(Lap0, 4.0 * PI * (psi ** 2))
    res = np.ones(2 * n)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", LinAlgWarning)
        for _ in range(50):
            F1 = -0.5 * (Lap0 @ psi) + (Phi - psi ** 2 - mu_val) * psi
            F2 = Lap0 @ Phi - 4.0 * PI * (psi ** 2)
            res = np.concatenate([F1, F2])
            if np.max(np.abs(res)) < 1e-13:
                break
            J = np.block([
                [-0.5 * Lap0 + np.diag(Phi - 3.0 * psi ** 2 - mu_val), np.diag(psi)],
                [np.diag(-8.0 * PI * psi), Lap0],
            ])
            dy = solve(J, -res)
            psi += dy[:n]
            Phi += dy[n:]
        J = np.block([
            [-0.5 * Lap0 + np.diag(Phi - 3.0 * psi ** 2 - mu_val), np.diag(psi)],
            [np.diag(-8.0 * PI * psi), Lap0],
        ])
        dz = solve(J, np.concatenate([psi, np.zeros(n)]))
    zeta0 = dz[:n]
    w_vol = 4.0 * PI * (r ** 2) * wr
    M = float(np.sum(w_vol * psi ** 2))
    dM_dmu = float(np.sum(w_vol * 2.0 * psi * zeta0))
    R_rms = float(np.sqrt(np.sum(w_vol * (r ** 2) * psi ** 2) / M))
    return {
        "r": r, "wr": wr, "w_vol": w_vol, "Lap0": Lap0,
        "psi": psi, "Phi": Phi, "zeta0": zeta0, "mu": float(mu_val),
        "M": M, "dM_dmu": dM_dmu, "R_rms": R_rms, "err_eq": float(np.max(np.abs(res))),
    }


def make_Lplus(sol, ell=0):
    r, Lap0, psi, Phi, mu = sol["r"], sol["Lap0"], sol["psi"], sol["Phi"], sol["mu"]
    Lap_l = Lap0 - np.diag(ell * (ell + 1.0) / (r ** 2))
    Lap_l_inv = solve(Lap_l, np.eye(len(r)))
    L_plus = -0.5 * Lap_l + np.diag(Phi - 3.0 * psi ** 2 - mu) + 8.0 * PI * (psi[:, None] * Lap_l_inv * psi[None, :])
    L_minus = -0.5 * Lap_l + np.diag(Phi - psi ** 2 - mu)
    return L_plus, L_minus


def part1_blocker_b6():
    print("\n" + "=" * 84, flush=True)
    print("PART 1 (BLOCKER B6): CONSTRAINED RADIAL HESSIAN & BORDERED TURNING-POINT PROOF", flush=True)
    print("=" * 84, flush=True)
    t0 = time.time()
    M_pts, L_map = 80, 2.5
    mu_c = float(brentq(lambda mv: solve_spherical(mv, M_pts, L_map)["dM_dmu"], -4.60, -4.45, xtol=1e-13, rtol=1e-13))
    sol_c = solve_spherical(mu_c, M_pts, L_map)
    r, w_vol, psi0, zeta_lin = sol_c["r"], sol_c["w_vol"], sol_c["psi"], sol_c["zeta0"]
    sw = np.sqrt(w_vol)

    # 4th-order finite difference from separately converged equilibria
    h = 2.0e-3
    s_p1 = solve_spherical(mu_c + h, M_pts, L_map, psi_init=psi0)
    s_m1 = solve_spherical(mu_c - h, M_pts, L_map, psi_init=psi0)
    s_p2 = solve_spherical(mu_c + 2.0 * h, M_pts, L_map, psi_init=psi0)
    s_m2 = solve_spherical(mu_c - 2.0 * h, M_pts, L_map, psi_init=psi0)
    M_pp_c = float((-s_p2["dM_dmu"] + 8.0 * s_p1["dM_dmu"] - 8.0 * s_m1["dM_dmu"] + s_m2["dM_dmu"]) / (12.0 * h))
    zeta_fd = (-s_p2["psi"] + 8.0 * s_p1["psi"] - 8.0 * s_m1["psi"] + s_m2["psi"]) / (12.0 * h)

    L_plus0, L_minus0 = make_Lplus(sol_c, ell=0)
    # 1. Unconstrained L_{+,0} spectrum in L^2(4*pi*r^2 dr)
    Lp0_sym = 0.5 * ((sw[:, None] * L_plus0) / sw[None, :] + ((sw[:, None] * L_plus0) / sw[None, :]).T)
    evals_unc = np.sort(eigh(Lp0_sym, eigvals_only=True))
    min_abs_unc = float(np.min(np.abs(evals_unc)))

    # 2. Verify L_{+,0} (d_mu psi0) = psi0 != 0 (NOT in kernel of unconstrained L_{+,0})
    norm_psi = float(np.sqrt(np.sum(w_vol * psi0 ** 2)))
    norm_zeta_lin = float(np.sqrt(np.sum(w_vol * zeta_lin ** 2)))
    res_lin = L_plus0 @ zeta_lin - psi0
    res_fd = L_plus0 @ zeta_fd - psi0
    rel_err_lin = float(np.sqrt(np.sum(w_vol * res_lin ** 2)) / norm_psi)
    rel_err_fd = float(np.sqrt(np.sum(w_vol * res_fd ** 2)) / norm_psi)

    # 3. Turning point identity M'(mu_c) = 2 <psi0, d_mu psi0> = 0
    ip_psi_zeta_lin = float(2.0 * np.sum(w_vol * psi0 * zeta_lin))
    ip_psi_zeta_fd = float(2.0 * np.sum(w_vol * psi0 * zeta_fd))

    # 4. Mass-constrained projected Hessian P L_{+,0} P on {psi0}^perp
    u0 = (sw * psi0) / norm_psi  # unit vector in weighted inner product
    P_sym = np.eye(len(r)) - np.outer(u0, u0)
    Lp0_proj = P_sym @ Lp0_sym @ P_sym
    Lp0_proj = 0.5 * (Lp0_proj + Lp0_proj.T)
    evals_proj_all, evecs_proj = eigh(Lp0_proj)
    # Remove the trivial u0 mode (whose overlap with u0 is ~1) to isolate {psi0}^perp eigenvalues
    ov_u0 = np.abs(evecs_proj.T @ u0)
    idx_perp = np.argsort(ov_u0)[:-1]  # all n-1 modes orthogonal to psi0
    evals_perp = np.sort(evals_proj_all[idx_perp])

    # Unsymmetrized exact collocation projection P_raw = I - psi0 <psi0, .>/<psi0,psi0>
    P_raw = np.eye(len(r)) - np.outer(psi0, w_vol * psi0) / (norm_psi ** 2)
    res_proj = P_raw @ (L_plus0 @ (P_raw @ zeta_lin))
    proj_action_norm = float(np.sqrt(np.sum(w_vol * res_proj ** 2)) / norm_zeta_lin)

    # 5. Bordered turning-point matrix [[L_{+,0}, -psi0], [2*psi0^T W, 0]] * [zeta0, 1] = [0, 0]
    n = len(r)
    B_mat = np.zeros((n + 1, n + 1))
    B_mat[:n, :n] = L_plus0
    B_mat[:n, n] = -psi0
    B_mat[n, :n] = 2.0 * (w_vol * psi0)
    # Also check L^2-weighted SVD singular values for conditioning
    B_symw = np.zeros((n + 1, n + 1))
    B_symw[:n, :n] = (sw[:, None] * L_plus0) / sw[None, :]
    B_symw[:n, n] = -sw * psi0
    B_symw[n, :n] = 2.0 * (sw * psi0)
    svals_B = np.linalg.svd(B_symw, compute_uv=False)
    null_vec_B = np.concatenate([zeta_lin, [1.0]])
    rel_B_null = float(np.linalg.norm(B_mat @ null_vec_B) / np.linalg.norm(null_vec_B))

    # 6. Also re-verify l=2 quadrupole response and 0.99 Mc BdG frequency
    L_plus2, _ = make_Lplus(sol_c, ell=2)
    Lp2_sym = 0.5 * ((sw[:, None] * L_plus2) / sw[None, :] + ((sw[:, None] * L_plus2) / sw[None, :]).T)
    lam_min_L2 = float(np.sort(eigh(Lp2_sym, eigvals_only=True))[0])

    def quad_I(mv):
        s = solve_spherical(mv, M_pts, L_map, psi_init=psi0)
        Lp2, _ = make_Lplus(s, ell=2)
        f = solve(Lp2, (s["r"] ** 2) * s["psi"])
        return float(0.2 * np.sum(s["w_vol"] * (s["r"] ** 2) * s["psi"] * f))

    I_vals = [quad_I(mu_c + k * h) for k in (-2, -1, 1, 2)]
    M2 = float((-I_vals[3] + 8.0 * I_vals[2] - 8.0 * I_vals[1] + I_vals[0]) / (12.0 * h))
    C_B2 = M2 / sol_c["M"]
    c_exact_rms = C_B2 / ((4.0 * PI / 27.0) * (sol_c["R_rms"] ** 6) / (sol_c["M"] ** 2))

    # Dilute 0.99 M_c BdG quadrupole mode
    target_99 = 0.99 * sol_c["M"]
    psi_prev = psi0.copy()
    branch = [(mu_c, sol_c["M"], psi_prev.copy())]
    for mv in np.linspace(mu_c + 0.05, -3.0, 25):
        st = solve_spherical(float(mv), M_pts, L_map, psi_init=psi_prev)
        psi_prev = st["psi"].copy()
        branch.append((float(mv), st["M"], psi_prev.copy()))
    mu_99 = None
    for i in range(len(branch) - 1):
        if (branch[i][1] - target_99) * (branch[i + 1][1] - target_99) <= 0:
            seed = branch[i][2]
            mu_99 = float(brentq(lambda mv: solve_spherical(mv, M_pts, L_map, psi_init=seed)["M"] - target_99,
                                 branch[i][0], branch[i + 1][0], xtol=1e-12))
            sol_99 = solve_spherical(mu_99, M_pts, L_map, psi_init=seed)
            break
    Lp2_99, Lm2_99 = make_Lplus(sol_99, ell=2)
    ew2 = eig(Lm2_99 @ Lp2_99, right=False)
    wQ_99 = float(np.sqrt(np.min(ew2[(np.abs(ew2.imag) < 1e-6) & (ew2.real > 1e-8)].real)))

    res = {
        "mu_c": sol_c["mu"],
        "M_c": sol_c["M"],
        "R_rms_c": sol_c["R_rms"],
        "M_pp_c": M_pp_c,
        "unconstrained_Lplus0_lowest3": [float(x) for x in evals_unc[:3]],
        "min_abs_lambda_Lplus0": min_abs_unc,
        "rel_err_Lplus0_zeta_lin_eq_psi0": rel_err_lin,
        "rel_err_Lplus0_zeta_fd_eq_psi0": rel_err_fd,
        "turning_pt_Mprime_lin": ip_psi_zeta_lin,
        "turning_pt_Mprime_fd": ip_psi_zeta_fd,
        "constrained_Lplus0_perp_lowest3": [float(x) for x in evals_perp[:3]],
        "rel_norm_P_Lplus0_P_zeta": proj_action_norm,
        "bordered_min_sval": float(np.min(svals_B)),
        "bordered_second_min_sval": float(np.sort(svals_B)[1]),
        "bordered_rel_null_err": rel_B_null,
        "lam_min_Lplus2": lam_min_L2,
        "M2": M2,
        "C_B2": C_B2,
        "c_exact_rms": c_exact_rms,
        "sol_0p99Mc": {"mu": sol_99["mu"], "M": sol_99["M"], "R_rms": sol_99["R_rms"], "omega_Q_exact": wQ_99},
        "runtime_sec": round(time.time() - t0, 3),
    }
    print(f"  mu_c={res['mu_c']:.10f}, M_c={res['M_c']:.10f}, M''(mu_c)={M_pp_c:.6f}", flush=True)
    print(f"  Unconstrained L_{{+,0}} lowest 3: {[round(x,6) for x in res['unconstrained_Lplus0_lowest3']]} -> min|lam|={min_abs_unc:.6f}", flush=True)
    print(f"  ||L_{{+,0}} d_mu(psi0) - psi0||/||psi0||: lin={rel_err_lin:.2e}, 4th-order FD={rel_err_fd:.2e}", flush=True)
    print(f"  M'(mu_c) = 2<psi0, d_mu psi0> = {ip_psi_zeta_fd:+.3e}", flush=True)
    print(f"  Projected P L_{{+,0}} P on {{psi0}}^perp lowest 3: {[f'{x:.3e}' for x in evals_perp[:3]]} | ||P L0 P zeta||/||zeta||={proj_action_norm:.3e}", flush=True)
    print(f"  Bordered matrix smallest 2 singular values: {svals_B[-1]:.3e}, {svals_B[-2]:.4f} | null err={rel_B_null:.3e}", flush=True)
    print(f"  lam_min(L+2)={lam_min_L2:.7f}, C_B2={C_B2:.8f}, c_exact_rms={c_exact_rms:.7f}, wQ(0.99Mc)={wQ_99:.6f}", flush=True)
    return res


# ==============================================================================
# 3D FULL-FP64 SOLVER WITH EXACT UNTRUNCATED HOCKNEY-EASTWOOD POISSON KERNEL
# ==============================================================================
class GPP3DRound6Solver:
    def __init__(self, N=96, L=10.0, use_sponge=True, sponge_strength=1.5,
                 poisson_mode="hockney_eastwood", device="cuda"):
        self.N = int(N)
        self.L = float(L)
        self.dx = self.L / self.N
        self.dV = self.dx ** 3
        self.poisson_mode = poisson_mode
        self.device = torch.device(device if torch.cuda.is_available() else "cpu")

        coords = (torch.arange(self.N, dtype=torch.float64, device=self.device) - self.N // 2) * self.dx
        self.coords_1d = coords
        self.X, self.Y, self.Z = torch.meshgrid(coords, coords, coords, indexing="ij")
        self.R2 = self.X ** 2 + self.Y ** 2 + self.Z ** 2
        self.R = torch.sqrt(self.R2)
        self.R_inf = torch.maximum(torch.maximum(torch.abs(self.X), torch.abs(self.Y)), torch.abs(self.Z))

        k1d = 2.0 * PI * torch.fft.fftfreq(self.N, d=self.dx, dtype=torch.float64, device=self.device)
        KX, KY, KZ = torch.meshgrid(k1d, k1d, k1d, indexing="ij")
        self.K2 = KX ** 2 + KY ** 2 + KZ ** 2
        del KX, KY, KZ

        N2 = 2 * self.N
        self.N2 = N2
        if poisson_mode == "hockney_eastwood":
            # Exact untruncated 2x zero-padded Hockney-Eastwood free-space kernel G(r) = -1/r up to sqrt(3)*L
            idx = torch.arange(N2, dtype=torch.float64, device=self.device)
            idx = torch.where(idx > self.N, idx - N2, idx) * self.dx
            r_pad = torch.sqrt(idx[:, None, None] ** 2 + idx[None, :, None] ** 2 + idx[None, None, :] ** 2)
            G_real = torch.where(
                r_pad > 0.0,
                -1.0 / torch.clamp(r_pad, min=1e-30),
                torch.tensor(-I_CUBE_SELF / self.dx, dtype=torch.float64, device=self.device),
            )
            del idx, r_pad
            self.G_k = torch.fft.rfftn(G_real).real * self.dV
            del G_real
        elif poisson_mode == "vgf_truncated":
            k1_pad = 2.0 * PI * torch.fft.fftfreq(N2, d=self.dx, dtype=torch.float64, device=self.device)
            kr_pad = 2.0 * PI * torch.fft.rfftfreq(N2, d=self.dx, dtype=torch.float64, device=self.device)
            KP2 = k1_pad[:, None, None] ** 2 + k1_pad[None, :, None] ** 2 + kr_pad[None, None, :] ** 2
            KP = torch.sqrt(KP2)
            R_trunc = self.L
            self.G_k = torch.where(
                KP > 0.0,
                -4.0 * PI * (1.0 - torch.cos(KP * R_trunc)) / torch.clamp(KP2, min=1e-30),
                torch.tensor(-2.0 * PI * (R_trunc ** 2), dtype=torch.float64, device=self.device),
            )
            del k1_pad, kr_pad, KP2, KP
        else:
            raise ValueError(f"Unknown poisson_mode={poisson_mode}")

        self._rho_pad = torch.zeros((N2, N2, N2), dtype=torch.float64, device=self.device)

        r_box = 0.5 * self.L
        self.use_sponge = bool(use_sponge)
        r_cap_start, r_face_start = 0.78 * r_box, 0.82 * r_box
        r_cap_end_rad, r_face_end = 0.98 * r_box, 1.00 * r_box
        s_cap = torch.clamp((self.R - r_cap_start) / (r_cap_end_rad - r_cap_start), 0.0, 1.0)
        s_face = torch.clamp((self.R_inf - r_face_start) / (r_face_end - r_face_start), 0.0, 1.0)
        s_eff = torch.maximum(s_cap, s_face)
        smooth_s = s_eff ** 3 * (10.0 + s_eff * (-15.0 + 6.0 * s_eff))
        self.W_abs = (sponge_strength * smooth_s) if self.use_sponge else torch.zeros_like(self.R)

        self.r_taper_start = 0.84 * r_box
        self.r_taper_end = 0.99 * r_box
        s_tid = torch.clamp((self.R_inf - self.r_taper_start) / (self.r_taper_end - self.r_taper_start), 0.0, 1.0)
        self.tid_window = 1.0 - s_tid ** 3 * (10.0 + s_tid * (-15.0 + 6.0 * s_tid))
        self.Q_prolate_z = 0.5 * (self.X ** 2 + self.Y ** 2 - 2.0 * self.Z ** 2) * self.tid_window
        self.S_pond = 0.25 * (self.X ** 2 + self.Y ** 2 + 4.0 * self.Z ** 2) * self.tid_window

    def compute_phi(self, rho):
        self._rho_pad.zero_()
        self._rho_pad[:self.N, :self.N, :self.N] = rho
        phi_pad = torch.fft.irfftn(torch.fft.rfftn(self._rho_pad) * self.G_k, s=(self.N2, self.N2, self.N2))
        return phi_pad[:self.N, :self.N, :self.N]

    @staticmethod
    def _fwhm_1d(prof):
        peak = float(np.max(prof))
        if peak <= 0.0:
            return 0.0
        half = 0.5 * peak
        ip = int(np.argmax(prof))
        left = float(ip)
        for i in range(ip, 0, -1):
            if prof[i - 1] <= half:
                denom = max(prof[i] - prof[i - 1], 1e-30)
                left = (i - 1) + (half - prof[i - 1]) / denom
                break
        right = float(ip)
        for i in range(ip, len(prof) - 1):
            if prof[i + 1] <= half:
                denom = max(prof[i] - prof[i + 1], 1e-30)
                right = i + (prof[i] - half) / denom
                break
        return max(right - left, 0.0)

    def diagnostics(self, psi, r_core_cut=None, M0_ref=None, full_fwhm=False, compute_energy=False):
        rho = psi.real ** 2 + psi.imag ** 2
        M_tot = float(torch.sum(rho).item() * self.dV)
        M_ref = M0_ref if M0_ref is not None else max(M_tot, 1e-30)
        flat_idx = int(torch.argmax(rho).item())
        ix = flat_idx // (self.N * self.N)
        iy = (flat_idx // self.N) % self.N
        iz = flat_idx % self.N
        rho_max = float(rho[ix, iy, iz].item())
        xp = float(self.coords_1d[ix].item())
        yp = float(self.coords_1d[iy].item())
        zp = float(self.coords_1d[iz].item())
        if r_core_cut is not None:
            dR2 = (self.X - xp) ** 2 + (self.Y - yp) ** 2 + (self.Z - zp) ** 2
            M_core_mov = float(torch.sum(rho * (dR2 <= r_core_cut ** 2)).item() * self.dV)
        else:
            M_core_mov = M_tot
        mass_taper = float(torch.sum(rho * (self.R_inf > self.r_taper_start)).item() * self.dV / M_ref)
        out = {
            "M_box": M_tot, "M_core_mov": M_core_mov, "rho_max": rho_max,
            "eta_cell": rho_max * self.dV / M_ref, "mass_in_taper_frac": mass_taper,
            "r_peak": [xp, yp, zp],
        }
        if full_fwhm:
            fx = self._fwhm_1d(rho[:, iy, iz].detach().cpu().numpy())
            fy = self._fwhm_1d(rho[ix, :, iz].detach().cpu().numpy())
            fz = self._fwhm_1d(rho[ix, iy, :].detach().cpu().numpy())
            out["fwhm_dx"] = [round(fx, 3), round(fy, 3), round(fz, 3)]
            out["fwhm_min_dx"] = round(min(fx, fy, fz), 3)
        if compute_energy:
            psi_k = torch.fft.fftn(psi)
            E_kin = float(0.5 * torch.sum(self.K2 * (psi_k.real ** 2 + psi_k.imag ** 2)).item() * self.dV / (self.N ** 3))
            Phi = self.compute_phi(rho)
            E_grav = float(0.5 * torch.sum(Phi * rho).item() * self.dV)
            E_int = float(-0.5 * torch.sum(rho * rho).item() * self.dV)
            out["E_iso"] = E_kin + E_grav + E_int
            out["virial"] = (2.0 * E_kin + E_grav + 3.0 * E_int) / max(E_kin, 1e-12)
        return out

    def find_ground_state(self, M_target, dtau=0.0004, max_steps=100, tol=1e-9):
        r1d, p1d = compute_1d_radial_profile(M_target)
        R_np = self.R.detach().cpu().numpy()
        psi_np = np.interp(R_np, r1d, p1d, left=p1d[0], right=0.0)
        psi = torch.from_numpy(psi_np).to(device=self.device, dtype=torch.complex128)
        norm = torch.sqrt(torch.sum(psi.real ** 2 + psi.imag ** 2) * self.dV)
        psi = psi * (math.sqrt(M_target) / norm)
        kin_half = torch.exp(-0.25 * self.K2 * dtau)
        prev_E = self.diagnostics(psi, compute_energy=True)["E_iso"]
        for step in range(1, max_steps + 1):
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_half)
            norm_mid = torch.sqrt(torch.sum(psi.real ** 2 + psi.imag ** 2) * self.dV)
            psi = psi * (math.sqrt(M_target) / norm_mid)
            rho = psi.real ** 2 + psi.imag ** 2
            V = self.compute_phi(rho) - rho
            psi = psi * torch.exp(-(V - torch.min(V)) * dtau)
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_half)
            norm = torch.sqrt(torch.sum(psi.real ** 2 + psi.imag ** 2) * self.dV)
            psi = psi * (math.sqrt(M_target) / norm)
            if step % 30 == 0:
                d = self.diagnostics(psi, full_fwhm=True, compute_energy=True)
                if abs(d["E_iso"] - prev_E) < tol * max(1.0, abs(d["E_iso"])) and abs(d["virial"]) < 1e-3:
                    d["steps"] = step
                    return psi, d
                prev_E = d["E_iso"]
        d = self.diagnostics(psi, full_fwhm=True, compute_energy=True)
        d["steps"] = max_steps
        return psi, d

    def _run_chunk(self, psi, t0, n_steps, dt, V_ext_fn):
        kin_half = torch.exp((-0.25j * dt) * self.K2)
        kin_full = torch.exp((-0.5j * dt) * self.K2)
        damp = torch.exp(-dt * self.W_abs) if self.use_sponge else None
        psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_half)
        for s in range(n_steps):
            t_mid = t0 + (s + 0.5) * dt
            rho = psi.real ** 2 + psi.imag ** 2
            V_real = self.compute_phi(rho) - rho
            if V_ext_fn is not None:
                V_real = V_real + V_ext_fn(t_mid)
            psi = psi * torch.exp((-1.0j * dt) * V_real)
            if damp is not None:
                psi = psi * damp
            if s < n_steps - 1:
                psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_full)
        psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_half)
        return psi

    def evolve_focus(self, psi0, t_end, dt_base=0.0015, V_ext_fn=None, record_every=20,
                     rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=2.48, capture_state_at=None):
        psi = psi0.clone()
        d0 = self.diagnostics(psi, r_core_cut=r_core_cut, full_fwhm=True)
        rho0, M0 = d0["rho_max"], d0["M_box"]
        crossings, captured_psi, captured_info = {}, None, None
        rho_prev, t_prev, t, rho_cur, max_rho_ratio = 1.0, 0.0, 0.0, rho0, 1.0
        outcome = "BOUND_OSCILLATION"
        while t < t_end - 1e-12:
            rho_rat_cur = rho_cur / rho0
            if rho_cur * dt_base > 0.14:
                n_sub = min(32, max(2, int(math.ceil(rho_cur * dt_base / 0.10))))
                dt_use = dt_base / n_sub
                chunk_time = min(t_end - t, dt_base * 4)
            elif rho_rat_cur > 3.0:
                dt_use = dt_base
                chunk_time = min(t_end - t, dt_base * 4)
            else:
                dt_use = dt_base
                chunk_time = min(t_end - t, dt_base * record_every)
            n_steps = max(1, int(round(chunk_time / dt_use)))
            dt_actual = chunk_time / n_steps
            psi = self._run_chunk(psi, t, n_steps, dt_actual, V_ext_fn)
            t += chunk_time
            d = self.diagnostics(psi, r_core_cut=r_core_cut, M0_ref=M0, full_fwhm=False)
            rho_cur = d["rho_max"]
            rho_ratio = rho_cur / rho0
            max_rho_ratio = max(max_rho_ratio, rho_ratio)
            for tgt in focus_targets:
                key = f"{tgt:.0f}x"
                if key not in crossings and rho_ratio >= tgt:
                    frac_step = (tgt - rho_prev) / max(rho_ratio - rho_prev, 1e-12)
                    t_cross = t_prev + max(0.0, min(1.0, frac_step)) * (t - t_prev)
                    df = self.diagnostics(psi, r_core_cut=r_core_cut, M0_ref=M0, full_fwhm=True)
                    crossings[key] = {
                        "t_cross": round(float(t_cross), 5),
                        "t_step": round(float(t), 5),
                        "rho_ratio_at_step": round(float(rho_ratio), 3),
                        "eta_cell_pct": round(100.0 * df["eta_cell"], 4),
                        "fwhm_dx": df["fwhm_dx"],
                        "fwhm_min_dx": df["fwhm_min_dx"],
                        "M_core_mov_frac": round(df["M_core_mov"] / M0, 4),
                        "M_box_frac": round(df["M_box"] / M0, 4),
                        "mass_in_taper_frac": round(df["mass_in_taper_frac"], 6),
                    }
                    if capture_state_at is not None and abs(tgt - capture_state_at) < 1e-6 and captured_psi is None:
                        captured_psi = psi.clone()
                        captured_info = dict(crossings[key])
            rho_prev, t_prev = rho_ratio, t
            if rho_ratio >= rho_stop:
                outcome = "COLLAPSE_ONSET"
                break
            if d["M_core_mov"] / M0 < 0.25 or d["M_box"] / M0 < 0.40:
                outcome = "TIDAL_STRIPPED"
                break
        d_end = self.diagnostics(psi, r_core_cut=r_core_cut, M0_ref=M0, full_fwhm=True, compute_energy=True)
        return psi, {
            "outcome": outcome, "t_final": round(float(t), 5), "rho0": round(float(rho0), 5),
            "max_rho_ratio": round(float(max_rho_ratio), 4),
            "M_box_final_frac": round(d_end["M_box"] / M0, 4),
            "M_core_mov_final_frac": round(d_end["M_core_mov"] / M0, 4),
            "mass_in_taper_t0": round(d0["mass_in_taper_frac"], 6),
            "mass_in_taper_final": round(d_end["mass_in_taper_frac"], 6),
            "E_iso_final": round(d_end["E_iso"], 5),
            "crossings": crossings,
        }, captured_psi, captured_info


# ==============================================================================
# PART 2: BLOCKER B11 — EXACT UNTRUNCATED HOCKNEY-EASTWOOD VS TRUNCATED VGF
# ==============================================================================
def part2_blocker_b11():
    print("\n" + "=" * 84, flush=True)
    print("PART 2 (BLOCKER B11): UNTRUNCATED 2x-PADDED HOCKNEY-EASTWOOD POISSON VERIFICATION", flush=True)
    print("=" * 84, flush=True)
    N, L = 64, 10.0
    dx = L / N
    s_he = GPP3DRound6Solver(N=N, L=L, poisson_mode="hockney_eastwood")
    s_vgf = GPP3DRound6Solver(N=N, L=L, poisson_mode="vgf_truncated")

    # Test 1: Codex exact opposite-corner Gaussian test (-3.4375)^3 -> (+3.4375)^3
    xc = -3.4375
    sig = 0.25
    rho_opp = torch.exp(-((s_he.X - xc) ** 2 + (s_he.Y - xc) ** 2 + (s_he.Z - xc) ** 2) / (2.0 * sig ** 2))
    rho_opp = rho_opp / (torch.sum(rho_opp) * s_he.dV)
    phi_opp_he = s_he.compute_phi(rho_opp)
    phi_opp_vgf = s_vgf.compute_phi(rho_opp)
    i_opp = int(round((3.4375 / dx) + N // 2))
    r_opp = math.sqrt(3.0) * (3.4375 - (-3.4375))
    expected_opp = -1.0 / r_opp
    val_he_opp = float(phi_opp_he[i_opp, i_opp, i_opp].item())
    val_vgf_opp = float(phi_opp_vgf[i_opp, i_opp, i_opp].item())

    # Test 2: Central Gaussian (0,0,0) evaluated at (+3.4375)^3 (r = 5.95392 < L)
    rho_ctr = torch.exp(-(s_he.R2) / (2.0 * sig ** 2))
    rho_ctr = rho_ctr / (torch.sum(rho_ctr) * s_he.dV)
    r_ctr = math.sqrt(3.0) * 3.4375
    expected_ctr = -1.0 / r_ctr
    val_he_ctr = float(s_he.compute_phi(rho_ctr)[i_opp, i_opp, i_opp].item())
    val_vgf_ctr = float(s_vgf.compute_phi(rho_ctr)[i_opp, i_opp, i_opp].item())

    del s_he, s_vgf, rho_opp, rho_ctr, phi_opp_he, phi_opp_vgf
    torch.cuda.empty_cache()

    print(f"  Opposite-corner (-3.4375)^3 -> (+3.4375)^3 (sep={r_opp:.6f} > L=10):", flush=True)
    print(f"    Expected -1/r = {expected_opp:.7f} | HE = {val_he_opp:.7f} (err={abs(val_he_opp-expected_opp):.2e}) | VGF = {val_vgf_opp:.7e}", flush=True)
    print(f"  Central (0,0,0) -> (+3.4375)^3 (sep={r_ctr:.6f} < L=10):", flush=True)
    print(f"    Expected -1/r = {expected_ctr:.7f} | HE = {val_he_ctr:.7f} (err={abs(val_he_ctr-expected_ctr):.2e}) | VGF = {val_vgf_ctr:.7f} (err={abs(val_vgf_ctr-expected_ctr):.2e})", flush=True)

    return {
        "cube_self_integral_const": I_CUBE_SELF,
        "opposite_corner_test_64": {
            "source_pt": [-3.4375, -3.4375, -3.4375], "eval_pt": [3.4375, 3.4375, 3.4375],
            "separation": round(r_opp, 6), "expected_isolated": expected_opp,
            "untruncated_HE": val_he_opp, "abs_err_HE": abs(val_he_opp - expected_opp),
            "truncated_VGF_RL": val_vgf_opp, "abs_err_VGF": abs(val_vgf_opp - expected_opp),
        },
        "central_corner_test_64": {
            "source_pt": [0.0, 0.0, 0.0], "eval_pt": [3.4375, 3.4375, 3.4375],
            "separation": round(r_ctr, 6), "expected_isolated": expected_ctr,
            "untruncated_HE": val_he_ctr, "abs_err_HE": abs(val_he_ctr - expected_ctr),
            "truncated_VGF_RL": val_vgf_ctr, "abs_err_VGF": abs(val_vgf_ctr - expected_ctr),
        },
    }


# ==============================================================================
# PART 3: BLOCKERS B7 & B8 — 160^3 FULL-FP64 5-RUN LADDER + 96^3 ONSET BRACKETS
# ==============================================================================
def part3_blockers_b7_b8():
    print("\n" + "=" * 84, flush=True)
    print("PART 3 (BLOCKERS B7 & B8): 160^3 FULL-FP64 5-RUN CONVERGENCE LADDER + ONSET BRACKETS", flush=True)
    print("=" * 84, flush=True)
    r_core = 3.2 * R_RMS_B2
    kp2 = KAPPA_POND_FLAG ** 2
    dt_160 = 0.0015  # >= 139 steps/AC cycle even at 10*w_ref!

    # 3A: Setup 160^3 FULL FP64 exact Hockney-Eastwood solver ONCE and reuse psi0!
    print("\n--- 3A: 160^3 Full-FP64 Hockney-Eastwood Matched Standard-Ramp 5-Run Ladder ---", flush=True)
    torch.cuda.reset_peak_memory_stats()
    s160 = GPP3DRound6Solver(N=160, L=10.0, use_sponge=True, sponge_strength=1.5, poisson_mode="hockney_eastwood")
    psi160, d0_160 = s160.find_ground_state(M_FLAG, dtau=0.0004, max_steps=100)
    vram_setup = round(torch.cuda.max_memory_allocated() / 1e6, 1)
    print(f"  160^3 HE ground state ready: rho0={d0_160['rho_max']:.5f}, E={d0_160['E_iso']:.6f}, virial={d0_160['virial']:.2e}, setup_VRAM={vram_setup:.1f} MB", flush=True)

    # Static reference at 160^3 Full FP64 HE
    t0 = time.time()
    def V_stat(t):
        ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
        return (kp2 * (ramp ** 2)) * s160.S_pond
    _, res_stat_160, _, _ = s160.evolve_focus(psi160, 4.0, dt_base=dt_160, V_ext_fn=V_stat, record_every=20,
                                              rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core)
    vram_peak = round(torch.cuda.max_memory_allocated() / 1e6, 1)
    t5_stat_160 = res_stat_160["crossings"]["5x"]["t_cross"]
    t15_stat_160 = res_stat_160["crossings"]["15x"]["t_cross"]
    stat_rec = {"label": "static_Vpond_160_HE", "N": 160, "L": 10.0, "dx": 0.0625, "dt": dt_160,
                "poisson": "hockney_eastwood", "vram_mb": vram_peak, "runtime_sec": round(time.time() - t0, 1), **res_stat_160}
    c5s = stat_rec["crossings"]["5x"]
    print(f"  [160^3 STATIC V_pond] ({stat_rec['runtime_sec']}s, {vram_peak:.0f}MB): t5={c5s['t_cross']} "
          f"(FWHM={c5s['fwhm_min_dx']}dx, eta={c5s['eta_cell_pct']}%, Mmov={c5s['M_core_mov_frac']}) t15={t15_stat_160}", flush=True)

    # All 4 AC standard-ramp runs at 160^3 Full FP64 HE (with 5x irreversibility on nu=6.0*w_ref!)
    ac_160_ladder = []
    irr_160_nu6 = None
    for nr in [4.5, 6.0, 8.0, 10.0]:
        nu = nr * WQ_REF
        Om0_2 = KAPPA_POND_FLAG * nu
        q_z = 4.0 * KAPPA_POND_FLAG / nu
        cap = 5.0 if nr == 6.0 else None
        t0 = time.time()
        def V_ac(t, _Om2=Om0_2, _nu=nu):
            ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
            return (ramp * _Om2 * math.cos(_nu * t)) * s160.Q_prolate_z
        _, res_ac, psi5, info5 = s160.evolve_focus(
            psi160, 4.0, dt_base=dt_160, V_ext_fn=V_ac, record_every=20,
            rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core, capture_state_at=cap,
        )
        t5 = res_ac["crossings"]["5x"]["t_cross"]
        t15 = res_ac["crossings"]["15x"]["t_cross"]
        exc = (t5 - t5_stat_160) / t5_stat_160
        C_nu = (nr ** 2) * exc
        c5 = res_ac["crossings"]["5x"]
        rec = {
            "nu_over_wref": nr, "nu": round(nu, 4), "Om0": round(math.sqrt(Om0_2), 4),
            "q_z": round(q_z, 4), "N": 160, "L": 10.0, "dx": 0.0625, "dt": dt_160,
            "poisson": "hockney_eastwood", "excess_over_static": round(exc, 6), "C_nu": round(C_nu, 4),
            "vram_mb": round(torch.cuda.max_memory_allocated() / 1e6, 1),
            "runtime_sec": round(time.time() - t0, 1), **res_ac,
        }
        ac_160_ladder.append(rec)
        print(f"  [160^3 nu={nr:4.1f}w_ref HE] ({rec['runtime_sec']}s): t5={t5} (+{exc*100:.2f}%, C={C_nu:.4f}) "
              f"(FWHM={c5['fwhm_min_dx']}dx, eta={c5['eta_cell_pct']}%, Mmov={c5['M_core_mov_frac']}, Mbox={c5['M_box_frac']}) t15={t15}", flush=True)

        if nr == 6.0 and psi5 is not None:
            ti0 = time.time()
            _, r_iso, _, _ = s160.evolve_focus(psi5, 2.0, dt_base=0.0020, V_ext_fn=None, record_every=5,
                                               rho_stop=4.5, focus_targets=(2.0, 3.0, 4.0), r_core_cut=r_core)
            irr_160_nu6 = {
                "nu_over_wref": 6.0, "start_rho_over_rho0": round(r_iso["rho0"] / d0_160["rho_max"], 3),
                "final_rho_over_rho0": round(r_iso["rho0"] * r_iso["max_rho_ratio"] / d0_160["rho_max"], 2),
                "dt_isolated": r_iso["t_final"], "outcome": r_iso["outcome"],
                "M_core_mov_frac": r_iso["M_core_mov_final_frac"], "runtime_sec": round(time.time() - ti0, 1),
            }
            print(f"    -> 160^3 5x tide-off irreversibility (V_ext=0): {irr_160_nu6}", flush=True)
            del psi5

    # Local effective power-law exponents in 160^3 t5 excess
    exps_160 = {}
    for i in range(len(ac_160_ladder) - 1):
        a, b = ac_160_ladder[i], ac_160_ladder[i + 1]
        p_loc = math.log(a["excess_over_static"] / b["excess_over_static"]) / math.log(b["nu_over_wref"] / a["nu_over_wref"])
        exps_160[f"{a['nu_over_wref']}->{b['nu_over_wref']}"] = round(p_loc, 4)
    p_full = math.log(ac_160_ladder[0]["excess_over_static"] / ac_160_ladder[-1]["excess_over_static"]) / math.log(10.0 / 4.5)
    exps_160["4.5->10.0"] = round(p_full, 4)

    # Direct 160^3 A/B comparison: truncated VGF (R=L) vs exact HE on nu = 4.5 * w_ref
    del s160, psi160
    torch.cuda.empty_cache()
    t0 = time.time()
    s160_vgf = GPP3DRound6Solver(N=160, L=10.0, use_sponge=True, sponge_strength=1.5, poisson_mode="vgf_truncated")
    psi160_v, _ = s160_vgf.find_ground_state(M_FLAG, dtau=0.0004, max_steps=100)
    nu45 = 4.5 * WQ_REF
    Om45_2 = KAPPA_POND_FLAG * nu45
    def V_45v(t):
        ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
        return (ramp * Om45_2 * math.cos(nu45 * t)) * s160_vgf.Q_prolate_z
    _, res_45_vgf, _, _ = s160_vgf.evolve_focus(psi160_v, 4.0, dt_base=dt_160, V_ext_fn=V_45v, record_every=20,
                                                 rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core)
    t5_vgf = res_45_vgf["crossings"]["5x"]["t_cross"]
    t5_he = ac_160_ladder[0]["crossings"]["5x"]["t_cross"]
    t15_vgf = res_45_vgf["crossings"]["15x"]["t_cross"]
    t15_he = ac_160_ladder[0]["crossings"]["15x"]["t_cross"]
    ab_160 = {
        "nu_over_wref": 4.5, "t5_HE": t5_he, "t5_VGF": t5_vgf, "abs_diff_t5": round(abs(t5_he - t5_vgf), 6),
        "t15_HE": t15_he, "t15_VGF": t15_vgf, "abs_diff_t15": round(abs(t15_he - t15_vgf), 6),
        "fwhm5_HE": ac_160_ladder[0]["crossings"]["5x"]["fwhm_min_dx"],
        "fwhm5_VGF": res_45_vgf["crossings"]["5x"]["fwhm_min_dx"],
        "runtime_sec": round(time.time() - t0, 1),
    }
    print(f"  [160^3 A/B HE vs VGF @ 4.5 w_ref]: t5 HE={t5_he} vs VGF={t5_vgf} (|dt5|={ab_160['abs_diff_t5']:.2e}), |dt15|={ab_160['abs_diff_t15']:.2e}", flush=True)
    del s160_vgf, psi160_v
    torch.cuda.empty_cache()

    # 3B: Exact test-particle a=0 Mathieu Floquet ladder (DOP853) + Matched 96^3 HE onset brackets
    print("\n--- 3B: Exact Mathieu vs GPP Separation + Matched 96^3 HE Onset Brackets (t_win=18.0) ---", flush=True)
    def mathieu_shift(q_val):
        def rhs(tau, y):
            return [y[1], 2.0 * q_val * math.cos(2.0 * tau) * y[0]]
        sol1 = solve_ivp(rhs, [0.0, PI], [1.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-14)
        sol2 = solve_ivp(rhs, [0.0, PI], [0.0, 1.0], method="DOP853", rtol=1e-12, atol=1e-14)
        tr = sol1.y[0, -1] + sol2.y[1, -1]
        beta = math.acos(max(-1.0, min(1.0, 0.5 * tr))) / PI
        w_fl = beta * 0.5 * (4.0 * KAPPA_POND_FLAG / q_val)  # since nu = 4*kappa/q_z and omega_Fl = beta*nu/2
        w_kap = math.sqrt(2.0) * KAPPA_POND_FLAG
        return w_fl, w_kap, (w_fl - w_kap) / w_kap

    mathieu_rows = []
    for nr in [4.5, 6.0, 8.0, 10.0]:
        nu = nr * WQ_REF
        qz = 4.0 * KAPPA_POND_FLAG / nu
        wfl, wkap, drel = mathieu_shift(qz)
        mathieu_rows.append({"nu_over_wref": nr, "q_z": round(qz, 6), "delta_wFl_over_wKap": round(drel, 8), "c2_est": round(drel / (qz ** 2), 6)})
    # Small-q asymptotic coefficient check
    _, _, drel_tiny = mathieu_shift(0.01)
    c2_mathieu_extrap = drel_tiny / (0.01 ** 2)
    print(f"  Mathieu a=0 small-q c2(q=0.01) = {c2_mathieu_extrap:.9f} (exact 25/128 = {25/128:.9f})", flush=True)

    # Matched 96^3 Full FP64 HE onset bisection for BOTH static V_pond and AC 6.0*w_ref (t_win=18.0)!
    s96 = GPP3DRound6Solver(N=96, L=10.0, use_sponge=True, sponge_strength=1.5, poisson_mode="hockney_eastwood")
    psi96, _ = s96.find_ground_state(M_FLAG, dtau=0.0004, max_steps=100)
    t_win = 18.0

    # Static 96^3 HE bisection from verified [0.325, 0.340]
    st_lo, st_hi = 0.325, 0.340
    st_evals = []
    def _run_stat96(kp_val):
        def V_sb(t, _kp2=kp_val ** 2):
            ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
            return (_kp2 * (ramp ** 2)) * s96.S_pond
        _, r_sb, _, _ = s96.evolve_focus(psi96, t_win, dt_base=0.0030, V_ext_fn=V_sb, record_every=25, rho_stop=15.0, focus_targets=(5.0,), r_core_cut=r_core)
        return {"kappa_pond": round(kp_val, 5), "outcome": r_sb["outcome"], "max_rho": r_sb["max_rho_ratio"], "t5": r_sb["crossings"].get("5x", {}).get("t_cross")}

    e_lo = _run_stat96(st_lo); st_evals.append(e_lo)
    e_hi = _run_stat96(st_hi); st_evals.append(e_hi)
    assert e_lo["outcome"] != "COLLAPSE_ONSET" and e_hi["outcome"] == "COLLAPSE_ONSET", f"Static endpoints failed: {e_lo}, {e_hi}"
    for _ in range(4):
        mid = 0.5 * (st_lo + st_hi)
        em = _run_stat96(mid); st_evals.append(em)
        if em["outcome"] == "COLLAPSE_ONSET":
            st_hi = mid
        else:
            st_lo = mid

    # AC 6.0*w_ref 96^3 HE bisection from verified [0.370, 0.390]
    ac_lo, ac_hi = 0.370, 0.390
    nu6 = 6.0 * WQ_REF
    dt_6 = min(0.0022, (2.0 * PI / nu6) / 60.0)
    ac_evals = []
    def _run_ac96(kp_val):
        Om2_m = kp_val * nu6
        def V_ab(t, _Om2=Om2_m):
            ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
            return (ramp * _Om2 * math.cos(nu6 * t)) * s96.Q_prolate_z
        _, r_ab, _, _ = s96.evolve_focus(psi96, t_win, dt_base=dt_6, V_ext_fn=V_ab, record_every=25, rho_stop=15.0, focus_targets=(5.0,), r_core_cut=r_core)
        return {"kappa_pond": round(kp_val, 5), "outcome": r_ab["outcome"], "max_rho": r_ab["max_rho_ratio"], "t5": r_ab["crossings"].get("5x", {}).get("t_cross")}

    e_ac_lo = _run_ac96(ac_lo); ac_evals.append(e_ac_lo)
    e_ac_hi = _run_ac96(ac_hi); ac_evals.append(e_ac_hi)
    assert e_ac_lo["outcome"] != "COLLAPSE_ONSET" and e_ac_hi["outcome"] == "COLLAPSE_ONSET", f"AC endpoints failed: {e_ac_lo}, {e_ac_hi}"
    for _ in range(4):
        mid = 0.5 * (ac_lo + ac_hi)
        em = _run_ac96(mid); ac_evals.append(em)
        if em["outcome"] == "COLLAPSE_ONSET":
            ac_hi = mid
        else:
            ac_lo = mid

    del s96, psi96
    torch.cuda.empty_cache()

    st_mid = 0.5 * (st_lo + st_hi)
    ac_mid = 0.5 * (ac_lo + ac_hi)
    thresh_ratio = ac_mid / st_mid
    print(f"  Matched 96^3 HE Static Bracket: [{st_lo:.5f}, {st_hi:.5f}] (mid={st_mid:.5f})", flush=True)
    print(f"  Matched 96^3 HE AC 6.0*w_ref Bracket: [{ac_lo:.5f}, {ac_hi:.5f}] (mid={ac_mid:.5f}, ratio={thresh_ratio:.4f}x)", flush=True)

    # Audit R5 precision wordings from seat-2/round5_gpu_results.json
    with open(os.path.join(SEAT2_DIR, "round5_gpu_results.json"), "r", encoding="utf-8") as f:
        r5 = json.load(f)
    ph_t5 = [x["crossings"]["5x"]["t_cross"] for x in r5["part3_high_nu_asymptotic_proof"]["high_nu_phase_zi_controls_96"] if x["label"].startswith("phi_")]
    ph_full_spread_pct = (max(ph_t5) - min(ph_t5)) / (0.5 * (max(ph_t5) + min(ph_t5))) * 100.0
    zi_map = {x["label"]: x["crossings"]["5x"]["t_cross"] for x in r5["part3_high_nu_asymptotic_proof"]["high_nu_phase_zi_controls_96"] if x["label"].startswith("ZI_")}

    return {
        "static_ref_160_HE": stat_rec,
        "ac_ladder_160_HE": ac_160_ladder,
        "local_t5_exponents_160": exps_160,
        "irreversibility_160_nu6": irr_160_nu6,
        "poisson_160_AB_4p5": ab_160,
        "mathieu_a0_exact": {"rows": mathieu_rows, "c2_extrap_q0p01": c2_mathieu_extrap, "c2_exact_25_128": 25.0 / 128.0},
        "matched_96_HE_brackets": {
            "t_window": t_win,
            "static_bracket": [round(st_lo, 5), round(st_hi, 5)], "static_mid": round(st_mid, 5), "static_evals": st_evals,
            "ac_6p0_bracket": [round(ac_lo, 5), round(ac_hi, 5)], "ac_6p0_mid": round(ac_mid, 5), "ac_evals": ac_evals,
            "ratio_ac_over_static": round(thresh_ratio, 4),
        },
        "b8_wording_audit": {
            "nu6_4phase_t5": ph_t5,
            "nu6_4phase_full_spread_pct": round(ph_full_spread_pct, 4),
            "nu6_4phase_half_range_pct": round(0.5 * ph_full_spread_pct, 4),
            "nu6_zi_t5": zi_map,
            "omega_ref_gpu": WQ_REF,
            "four_point_five_wref_in_exact_wQ_0p99": round((4.5 * WQ_REF) / 3.08466, 4),
        },
    }


# ==============================================================================
# PART 4: BLOCKERS B9 & B10 — MASS-RATIO HILL BOUND & KEPLERIAN SUBGROUPS
# ==============================================================================
def part4_blockers_b9_b10(R_rms_exact):
    print("\n" + "=" * 84, flush=True)
    print("PART 4 (BLOCKERS B9 & B10): EXACT HILL BOUND & KEPLERIAN SUBGROUP RECOUNT", flush=True)
    print("=" * 84, flush=True)
    # 1. Codex counterexample B9 check
    qm_ce = 0.99
    a_over_R_ce = (24.0 * qm_ce / (1.0 - qm_ce)) ** (1.0 / 3.0)  # R_H = 2 R
    # n from a^3 = M / ((1 - q_m) n^2) => n = sqrt(M / ((1-qm) * a^3))
    a_ce = a_over_R_ce * R_RMS_B2
    n_ce = math.sqrt(M_FLAG / ((1.0 - qm_ce) * (a_ce ** 3)))
    two_n_over_wref_ce = (2.0 * n_ce) / WQ_REF

    # 2. Exact obstruction at 2n = 2.2 * w_ref enforcing a >= 5 R_rms
    n_kap = 0.5 * (2.2 * WQ_REF)
    qm_min_5R = 1.0 - M_FLAG / ((5.0 * R_RMS_B2) ** 3 * (n_kap ** 2))
    RH_over_R_max_B2 = (M_FLAG / (3.0 * qm_min_5R * (n_kap ** 2))) ** (1.0 / 3.0) / R_RMS_B2
    qm_min_5R_exact = 1.0 - M_FLAG / ((5.0 * R_rms_exact) ** 3 * (n_kap ** 2))
    RH_over_R_max_exact = (M_FLAG / (3.0 * qm_min_5R_exact * (n_kap ** 2))) ** (1.0 / 3.0) / R_rms_exact

    # 3. Complete Keplerian 3-subgroup recount from round4_gpu_results.json
    with open(os.path.join(SEAT2_DIR, "round4_gpu_results.json"), "r", encoding="utf-8") as f:
        r4 = json.load(f)
    p2 = r4["part2_physical_keplerian_unbinding"]
    R_rms_map = {0.92: 1.003, 0.98: 0.820, 0.99: 0.775}
    subgroups = {}
    totals = {"total": 0, "collapse": 0, "disrupted": 0, "bound": 0, "E_rem_neg": 0, "E_rem_pos_bound": 0}
    for name, key in [("tuned", "kepler_kapitza_test_96"), ("circular", "circular_96"), ("eccentric", "eccentric_96")]:
        a_ratios = []
        gc = {"count": len(p2[key]), "collapse": 0, "disrupted": 0, "bound": 0, "E_rem_neg": 0, "bound_E_rem_pos": []}
        for r in p2[key]:
            qm = r.get("q_m", r.get("q_m_Om2_over_n2"))
            a_sep = (r["frac"] * M_CRIT_EXACT_1D / ((1.0 - qm) * (r["n_orb"] ** 2))) ** (1.0 / 3.0)
            a_ratios.append(a_sep / R_rms_map[r["frac"]])
            outc = r["outcome"]
            erem = r["coast"]["E_rem_final"]
            if "COLLAPSE" in outc:
                gc["collapse"] += 1
            elif "DISRUPT" in outc or "STRIP" in outc:
                gc["disrupted"] += 1
            else:
                gc["bound"] += 1
                if erem > 0.0:
                    gc["bound_E_rem_pos"].append(round(erem, 5))
            if erem < 0.0:
                gc["E_rem_neg"] += 1
        gc["a_over_R_min"] = round(min(a_ratios), 3)
        gc["a_over_R_max"] = round(max(a_ratios), 3)
        subgroups[name] = gc
        totals["total"] += gc["count"]
        totals["collapse"] += gc["collapse"]
        totals["disrupted"] += gc["disrupted"]
        totals["bound"] += gc["bound"]
        totals["E_rem_neg"] += gc["E_rem_neg"]
        totals["E_rem_pos_bound"] += len(gc["bound_E_rem_pos"])

    print(f"  Codex B9 Counterexample (q_m=0.99, R_H=2R): a/R={a_over_R_ce:.5f}, 2n/w_ref={two_n_over_wref_ce:.6f} > 0.3743", flush=True)
    print(f"  Exact a>=5R at 2n=2.2*w_ref: q_m >= {qm_min_5R:.5f}, R_H/R <= {RH_over_R_max_B2:.5f} (B2 R=0.775) / {RH_over_R_max_exact:.5f} (exact R)", flush=True)
    print(f"  Keplerian totals (27): {totals} | subgroups: {subgroups}", flush=True)
    return {
        "codex_b9_counterexample": {"q_m": qm_ce, "a_over_R": round(a_over_R_ce, 5), "two_n_over_wref": round(two_n_over_wref_ce, 6)},
        "exact_a_ge_5R_at_2p2_wref": {
            "q_m_min_R0p775": round(qm_min_5R, 5), "RH_over_R_max_R0p775": round(RH_over_R_max_B2, 5),
            "q_m_min_Rexact": round(qm_min_5R_exact, 5), "RH_over_R_max_Rexact": round(RH_over_R_max_exact, 5),
        },
        "keplerian_27_recount": {"totals": totals, "subgroups": subgroups},
    }


def main():
    t_all = time.time()
    print("=== TRACK B-MAIN ROUND-6 SURGICAL CLOSEOUT (RTX 5080 EXCLUSIVE GPU LOCK) ===", flush=True)
    res1 = part1_blocker_b6()
    res2 = part2_blocker_b11()
    res3 = part3_blockers_b7_b8()
    res4 = part4_blockers_b9_b10(res1["sol_0p99Mc"]["R_rms"])

    out = {
        "round": 6,
        "gpu": torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU",
        "part1_blocker_b6_hessian": res1,
        "part2_blocker_b11_hockney_eastwood": res2,
        "part3_blockers_b7_b8_160_ladder": res3,
        "part4_blockers_b9_b10_hill_kepler": res4,
        "total_runtime_sec": round(time.time() - t_all, 2),
    }
    os.makedirs(OUT_DIR, exist_ok=True)
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    torch.cuda.empty_cache()
    print(f"\n=== ROUND 6 CLOSEOUT COMPLETE in {out['total_runtime_sec']} s -> {OUT_JSON} ===", flush=True)


if __name__ == "__main__":
    main()
