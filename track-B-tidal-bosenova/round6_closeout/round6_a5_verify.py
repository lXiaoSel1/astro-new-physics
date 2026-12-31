"""Seat A5 Independent Verification of Track B-Main Round 6 Closeout.

Uses brief exclusive RTX 5080 GPU lock (< 4 GB VRAM, Full FP64, host CPU <= 2 threads).
Releases GPU cleanly at completion. Preserves ALL Wave 1-5 files untouched.
"""

import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "2"

import hashlib
import json
import math
import re
import sys
import time
from pathlib import Path

import numpy as np
import torch
from scipy import integrate, interpolate, linalg, optimize

torch.set_num_threads(2)

CLOSEOUT_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\round6_closeout")
SEAT2_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-2")
PI = math.pi
I_CUBE_EXACT = 3.0 * math.log(2.0 + math.sqrt(3.0)) - 0.5 * PI

# Independent constants from problem statement
M_CRIT_TARGET_FRAC = 0.99
W_REF = 3.014
T_RAMP = PI / W_REF
NU_REF_AC = 2.2 * W_REF
OM0_REF = 3.2 * 0.808
KAPPA_POND = (OM0_REF ** 2) / NU_REF_AC


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# =============================================================================
# 1. INDEPENDENT CPU CHECK OF B6 (Different Cheb Discretization: M=90, L=2.6)
# =============================================================================

def indep_cheb_radial(M=90, L=2.6):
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
    w[0] = w[N] = 1.0 / (N * N)
    w[ii] = 2.0 * v / N

    D_ev = D[:M, :M] + D[:M, N:M - 1:-1]
    D_od = D[:M, :M] - D[:M, N:M - 1:-1]
    D2_ev = D_od @ D_ev

    xi, wi = x[1:M], w[1:M]
    Dx, D2x = D_ev[1:M, 1:M], D2_ev[1:M, 1:M]
    omx2 = 1.0 - xi * xi
    r = L * xi / omx2
    dr = L * (1.0 + xi * xi) / (omx2 ** 2)
    d2r = 2.0 * L * xi * (3.0 + xi * xi) / (omx2 ** 3)
    Dr = (1.0 / dr)[:, None] * Dx
    D2r = ((1.0 / dr) ** 2)[:, None] * D2x + (-d2r / (dr ** 3))[:, None] * Dx
    Lap0 = D2r + (2.0 / r[:, None]) * Dr
    wr = wi * dr
    return r[::-1], Dr[::-1, ::-1], D2r[::-1, ::-1], Lap0[::-1, ::-1], wr[::-1]


def indep_solve_gs(mu_val, M=90, L=2.6, psi_init=None):
    r, _, _, Lap0, wr = indep_cheb_radial(M, L)
    n = len(r)
    psi = 2.5 * np.exp(-r * r / 0.45) if psi_init is None else psi_init.copy()
    Phi = linalg.solve(Lap0, 4.0 * PI * (psi ** 2))
    for _ in range(60):
        F1 = -0.5 * (Lap0 @ psi) + (Phi - psi ** 2 - mu_val) * psi
        F2 = Lap0 @ Phi - 4.0 * PI * (psi ** 2)
        res = np.concatenate([F1, F2])
        if np.max(np.abs(res)) < 1e-13:
            break
        J = np.block([
            [-0.5 * Lap0 + np.diag(Phi - 3.0 * psi ** 2 - mu_val), np.diag(psi)],
            [np.diag(-8.0 * PI * psi), Lap0],
        ])
        dy = linalg.solve(J, -res)
        psi += dy[:n]
        Phi += dy[n:]
    J = np.block([
        [-0.5 * Lap0 + np.diag(Phi - 3.0 * psi ** 2 - mu_val), np.diag(psi)],
        [np.diag(-8.0 * PI * psi), Lap0],
    ])
    dz = linalg.solve(J, np.concatenate([psi, np.zeros(n)]))
    zeta = dz[:n]
    w_vol = 4.0 * PI * (r ** 2) * wr
    mass = float(np.sum(w_vol * (psi ** 2)))
    dM = float(np.sum(w_vol * 2.0 * psi * zeta))
    r_rms = float(np.sqrt(np.sum(w_vol * (r ** 2) * (psi ** 2)) / mass))
    return {"r": r, "Lap0": Lap0, "wr": wr, "w_vol": w_vol, "psi": psi, "Phi": Phi,
            "zeta": zeta, "mu": float(mu_val), "M": mass, "dM": dM, "R_rms": r_rms}


def audit_b6_b8_b9_b10(r6):
    # B6: Independent M=90, L=2.6 discretization
    mu_c = float(optimize.brentq(lambda m: indep_solve_gs(m)["dM"], -4.60, -4.45, xtol=1e-13, rtol=1e-13))
    sc = indep_solve_gs(mu_c)
    r, w_vol, psi0, zeta = sc["r"], sc["w_vol"], sc["psi"], sc["zeta"]
    sw = np.sqrt(w_vol)
    Lap0 = sc["Lap0"]
    Lap0_inv = linalg.solve(Lap0, np.eye(len(r)))
    Lp0 = -0.5 * Lap0 + np.diag(sc["Phi"] - 3.0 * (psi0 ** 2) - mu_c) + 8.0 * PI * (psi0[:, None] * Lap0_inv * psi0[None, :])
    Lp0_sym = 0.5 * ((sw[:, None] * Lp0) / sw[None, :] + ((sw[:, None] * Lp0) / sw[None, :]).T)
    evals_unc = np.sort(linalg.eigh(Lp0_sym, eigvals_only=True))
    min_abs_lam = float(np.min(np.abs(evals_unc)))

    norm_psi = float(np.sqrt(np.sum(w_vol * (psi0 ** 2))))
    rel_inhom = float(np.sqrt(np.sum(w_vol * ((Lp0 @ zeta - psi0) ** 2))) / norm_psi)

    # Projected Hessian
    u0 = (sw * psi0) / norm_psi
    P = np.eye(len(r)) - np.outer(u0, u0)
    Lp_proj = 0.5 * (P @ Lp0_sym @ P + (P @ Lp0_sym @ P).T)
    ew_p, ev_p = linalg.eigh(Lp_proj)
    idx_perp = np.argsort(np.abs(ev_p.T @ u0))[:-1]
    evals_perp = np.sort(ew_p[idx_perp])

    # Bordered matrix
    n = len(r)
    B_sym = np.zeros((n + 1, n + 1))
    B_sym[:n, :n] = (sw[:, None] * Lp0) / sw[None, :]
    B_sym[:n, n] = -sw * psi0
    B_sym[n, :n] = 2.0 * (sw * psi0)
    svals_B = np.linalg.svd(B_sym, compute_uv=False)

    # 0.99 Mc solution & omega_Q
    M_99 = 0.99 * sc["M"]
    psi_prev = psi0.copy()
    branch = [(mu_c, sc["M"], psi_prev.copy())]
    for mv in np.linspace(mu_c + 0.05, -3.0, 25):
        st = indep_solve_gs(float(mv), psi_init=psi_prev)
        psi_prev = st["psi"].copy()
        branch.append((float(mv), st["M"], psi_prev.copy()))
    sol99 = None
    for idx in range(len(branch) - 1):
        if (branch[idx][1] - M_99) * (branch[idx + 1][1] - M_99) <= 0:
            sd = branch[idx][2]
            mu_99 = float(optimize.brentq(lambda m: indep_solve_gs(m, psi_init=sd)["M"] - M_99, branch[idx][0], branch[idx + 1][0], xtol=1e-12))
            sol99 = indep_solve_gs(mu_99, psi_init=sd)
            break
    Lap2_99 = sol99["Lap0"] - np.diag(6.0 / (sol99["r"] ** 2))
    Lap2_inv = linalg.solve(Lap2_99, np.eye(len(r)))
    Lp2 = -0.5 * Lap2_99 + np.diag(sol99["Phi"] - 3.0 * (sol99["psi"] ** 2) - sol99["mu"]) + 8.0 * PI * (sol99["psi"][:, None] * Lap2_inv * sol99["psi"][None, :])
    Lm2 = -0.5 * Lap2_99 + np.diag(sol99["Phi"] - sol99["psi"] ** 2 - sol99["mu"])
    ew2 = linalg.eig(Lm2 @ Lp2, right=False)
    wQ_99 = float(np.sqrt(np.min(ew2[(np.abs(ew2.imag) < 1e-6) & (ew2.real > 1e-8)].real)))

    # B8: Mathieu c2 & 4-phase spread from seat-2/round5_gpu_results.json
    def mathieu_c2(qv):
        s1 = integrate.solve_ivp(lambda t, y: [y[1], 2.0 * qv * math.cos(2.0 * t) * y[0]], [0, PI], [1.0, 0.0], method="DOP853", rtol=1e-12, atol=1e-14)
        s2 = integrate.solve_ivp(lambda t, y: [y[1], 2.0 * qv * math.cos(2.0 * t) * y[0]], [0, PI], [0.0, 1.0], method="DOP853", rtol=1e-12, atol=1e-14)
        beta = math.acos(max(-1.0, min(1.0, 0.5 * (s1.y[0, -1] + s2.y[1, -1])))) / PI
        w_fl = beta * 0.5 * (4.0 * KAPPA_POND / qv)
        w_kap = math.sqrt(2.0) * KAPPA_POND
        return (w_fl - w_kap) / (w_kap * qv * qv)

    c2_001 = mathieu_c2(0.01)
    r5_gpu = json.loads((SEAT2_DIR / "round5_gpu_results.json").read_text(encoding="utf-8"))
    ph_t5 = [x["crossings"]["5x"]["t_cross"] for x in r5_gpu["part3_high_nu_asymptotic_proof"]["high_nu_phase_zi_controls_96"] if x["label"].startswith("phi_")]
    ph_spread = (max(ph_t5) - min(ph_t5)) / (0.5 * (max(ph_t5) + min(ph_t5))) * 100.0

    # B9: Mass-ratio-dependent Hill bound
    M_flag = 0.99 * sc["M"]
    qm_ce = 0.99
    a_R_ce = (24.0 * qm_ce / (1.0 - qm_ce)) ** (1.0 / 3.0)
    n_ce = math.sqrt(M_flag / ((1.0 - qm_ce) * ((a_R_ce * 0.775) ** 3)))
    two_n_wref_ce = (2.0 * n_ce) / W_REF

    n_22 = 0.5 * (2.2 * W_REF)
    qm_5R_ex = 1.0 - M_flag / (((5.0 * sol99["R_rms"]) ** 3) * (n_22 ** 2))
    RH_R_ex = (M_flag / (3.0 * qm_5R_ex * (n_22 ** 2))) ** (1.0 / 3.0) / sol99["R_rms"]

    # B10: 27 Keplerian subgroup recount
    r4_gpu = json.loads((SEAT2_DIR / "round4_gpu_results.json").read_text(encoding="utf-8"))
    p2 = r4_gpu["part2_physical_keplerian_unbinding"]
    rmap = {0.92: 1.003, 0.98: 0.820, 0.99: 0.775}
    kepler_check = {}
    for nm, key in (("tuned", "kepler_kapitza_test_96"), ("circular", "circular_96"), ("eccentric", "eccentric_96")):
        ars = []
        dis = bnd = eneg = epos_b = 0
        for rec in p2[key]:
            qm = rec.get("q_m", rec.get("q_m_Om2_over_n2"))
            a_sep = (rec["frac"] * sc["M"] / ((1.0 - qm) * (rec["n_orb"] ** 2))) ** (1.0 / 3.0)
            ars.append(a_sep / rmap[rec["frac"]])
            if "DISRUPT" in rec["outcome"] or "STRIP" in rec["outcome"]:
                dis += 1
            elif "COLLAPSE" not in rec["outcome"]:
                bnd += 1
                if rec["coast"]["E_rem_final"] > 0.0:
                    epos_b += 1
            if rec["coast"]["E_rem_final"] < 0.0:
                eneg += 1
        kepler_check[nm] = {"count": len(p2[key]), "a_over_R_min": round(min(ars), 3), "a_over_R_max": round(max(ars), 3),
                            "disrupted": dis, "bound": bnd, "E_rem_neg": eneg, "E_rem_pos_bound": epos_b}

    return {
        "b6": {
            "mu_c_indep": mu_c, "mu_c_diff": abs(mu_c - r6["part1_blocker_b6_hessian"]["mu_c"]),
            "M_c_indep": sc["M"], "M_c_diff": abs(sc["M"] - r6["part1_blocker_b6_hessian"]["M_c"]),
            "min_abs_lam_indep": min_abs_lam, "min_abs_lam_diff": abs(min_abs_lam - r6["part1_blocker_b6_hessian"]["min_abs_lambda_Lplus0"]),
            "rel_inhom": rel_inhom,
            "perp_lowest2": [float(evals_perp[0]), float(evals_perp[1])],
            "bordered_svals2": [float(svals_B[-1]), float(svals_B[-2])],
            "wQ_99_indep": wQ_99, "wQ_99_diff": abs(wQ_99 - r6["part1_blocker_b6_hessian"]["sol_0p99Mc"]["omega_Q_exact"]),
        },
        "b8": {"c2_mathieu_q001": c2_001, "c2_diff": abs(c2_001 - 25.0 / 128.0), "phase_spread_pct": round(ph_spread, 4)},
        "b9": {"ce_a_over_R": round(a_R_ce, 5), "ce_2n_wref": round(two_n_wref_ce, 6), "qm_min_5R": round(qm_5R_ex, 5), "RH_over_R_max": round(RH_R_ex, 5)},
        "b10": kepler_check,
        "sol99_radial": sol99,
    }


# =============================================================================
# 2. INDEPENDENT FULL-FP64 GPU SOLVER & B11 O(dx^2) CONVERGENCE DIAGNOSTIC
# =============================================================================

class IndepGPU3DGPP:
    """Completely independent 3D Full-FP64 split-step FFT + 2x-padded Poisson GPU solver."""

    def __init__(self, N, L=10.0, poisson="he", sponge_strength=1.5):
        self.N = int(N)
        self.L = float(L)
        self.dx = self.L / self.N
        self.dV = self.dx ** 3
        self.device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

        c = (torch.arange(self.N, dtype=torch.float64, device=self.device) - self.N // 2) * self.dx
        self.c1d = c
        X, Y, Z = torch.meshgrid(c, c, c, indexing="ij")
        self.X, self.Y, self.Z = X, Y, Z
        self.R2 = X * X + Y * Y + Z * Z
        self.R = torch.sqrt(self.R2)
        self.R_inf = torch.maximum(torch.maximum(torch.abs(X), torch.abs(Y)), torch.abs(Z))

        k1d = 2.0 * PI * torch.fft.fftfreq(self.N, d=self.dx, dtype=torch.float64, device=self.device)
        KX, KY, KZ = torch.meshgrid(k1d, k1d, k1d, indexing="ij")
        self.K2 = KX * KX + KY * KY + KZ * KZ
        del KX, KY, KZ

        N2 = 2 * self.N
        self.N2 = N2
        if poisson == "he":
            idx = torch.arange(N2, dtype=torch.float64, device=self.device)
            idx = torch.where(idx > self.N, idx - N2, idx) * self.dx
            rp = torch.sqrt(idx[:, None, None] ** 2 + idx[None, :, None] ** 2 + idx[None, None, :] ** 2)
            G_real = torch.where(rp > 0.0, -1.0 / torch.clamp(rp, min=1e-30),
                                 torch.tensor(-I_CUBE_EXACT / self.dx, dtype=torch.float64, device=self.device))
            self.G_k = torch.fft.rfftn(G_real).real * self.dV
            del idx, rp, G_real
        elif poisson == "vgf":
            k2d = 2.0 * PI * torch.fft.fftfreq(N2, d=self.dx, dtype=torch.float64, device=self.device)
            kr2d = 2.0 * PI * torch.fft.rfftfreq(N2, d=self.dx, dtype=torch.float64, device=self.device)
            KP2 = k2d[:, None, None] ** 2 + k2d[None, :, None] ** 2 + kr2d[None, None, :] ** 2
            KP = torch.sqrt(KP2)
            Rt = self.L
            self.G_k = torch.where(KP > 0.0, -4.0 * PI * (1.0 - torch.cos(KP * Rt)) / torch.clamp(KP2, min=1e-30),
                                   torch.tensor(-2.0 * PI * Rt * Rt, dtype=torch.float64, device=self.device))
            del k2d, kr2d, KP2, KP
        else:
            raise ValueError(poisson)

        self._pad = torch.zeros((N2, N2, N2), dtype=torch.float64, device=self.device)

        rb = 0.5 * self.L
        sc = torch.clamp((self.R - 0.78 * rb) / (0.20 * rb), 0.0, 1.0)
        sf = torch.clamp((self.R_inf - 0.82 * rb) / (0.18 * rb), 0.0, 1.0)
        se = torch.maximum(sc, sf)
        self.W_abs = sponge_strength * (se ** 3) * (10.0 + se * (-15.0 + 6.0 * se))

        self.r_tap0 = 0.84 * rb
        st = torch.clamp((self.R_inf - self.r_tap0) / (0.15 * rb), 0.0, 1.0)
        win = 1.0 - (st ** 3) * (10.0 + st * (-15.0 + 6.0 * st))
        self.Q_z = 0.5 * (X * X + Y * Y - 2.0 * Z * Z) * win
        self.S_p = 0.25 * (X * X + Y * Y + 4.0 * Z * Z) * win

    def phi(self, rho):
        self._pad.zero_()
        self._pad[:self.N, :self.N, :self.N] = rho
        return torch.fft.irfftn(torch.fft.rfftn(self._pad) * self.G_k, s=(self.N2, self.N2, self.N2))[:self.N, :self.N, :self.N]

    def init_from_radial(self, r1d, p1d, M_target, dtau=0.0004, max_steps=100):
        R_np = self.R.detach().cpu().numpy()
        psi_np = np.interp(R_np, r1d, p1d, left=p1d[0], right=0.0)
        psi = torch.from_numpy(psi_np).to(device=self.device, dtype=torch.complex128)
        norm = torch.sqrt(torch.sum(psi.real ** 2 + psi.imag ** 2) * self.dV)
        psi = psi * (math.sqrt(M_target) / norm)
        kh = torch.exp(-0.25 * self.K2 * dtau)
        for _ in range(max_steps):
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kh)
            psi = psi * (math.sqrt(M_target) / torch.sqrt(torch.sum(psi.real ** 2 + psi.imag ** 2) * self.dV))
            rho = psi.real ** 2 + psi.imag ** 2
            V = self.phi(rho) - rho
            psi = psi * torch.exp(-(V - torch.min(V)) * dtau)
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kh)
            psi = psi * (math.sqrt(M_target) / torch.sqrt(torch.sum(psi.real ** 2 + psi.imag ** 2) * self.dV))
        return psi

    @staticmethod
    def _fwhm_1d(arr):
        pk = float(np.max(arr))
        half = 0.5 * pk
        ip = int(np.argmax(arr))
        l = float(ip)
        for i in range(ip, 0, -1):
            if arr[i - 1] <= half:
                l = (i - 1) + (half - arr[i - 1]) / max(arr[i] - arr[i - 1], 1e-30)
                break
        r = float(ip)
        for i in range(ip, len(arr) - 1):
            if arr[i + 1] <= half:
                r = i + (arr[i] - half) / max(arr[i] - arr[i + 1], 1e-30)
                break
        return max(r - l, 0.0)

    def diag(self, psi, M0_ref, full_fwhm=False):
        rho = psi.real ** 2 + psi.imag ** 2
        idx = int(torch.argmax(rho).item())
        ix, iy, iz = idx // (self.N * self.N), (idx // self.N) % self.N, idx % self.N
        rmax = float(rho[ix, iy, iz].item())
        out = {"rho_max": rmax, "eta_pct": 100.0 * rmax * self.dV / M0_ref}
        if full_fwhm:
            fx = self._fwhm_1d(rho[:, iy, iz].detach().cpu().numpy())
            fy = self._fwhm_1d(rho[ix, :, iz].detach().cpu().numpy())
            fz = self._fwhm_1d(rho[ix, iy, :].detach().cpu().numpy())
            out["fwhm_min_dx"] = round(min(fx, fy, fz), 3)
        return out

    def run_to_collapse(self, psi0, V_fn, dt_base=0.0015, t_end=2.5, rho_stop=20.0):
        psi = psi0.clone()
        rho0 = float(torch.max(psi.real ** 2 + psi.imag ** 2).item())
        M0 = float(torch.sum(psi.real ** 2 + psi.imag ** 2).item() * self.dV)
        t, t_prev, rp_prev = 0.0, 0.0, 1.0
        cross = {}
        while t < t_end - 1e-12:
            rcur = float(torch.max(psi.real ** 2 + psi.imag ** 2).item())
            rr = rcur / rho0
            if rcur * dt_base > 0.14:
                ns = min(32, max(2, int(math.ceil(rcur * dt_base / 0.10))))
                dt_u = dt_base / ns
                ch = min(t_end - t, dt_base * 4)
            elif rr > 3.0:
                dt_u = dt_base
                ch = min(t_end - t, dt_base * 4)
            else:
                dt_u = dt_base
                ch = min(t_end - t, dt_base * 20)
            n_st = max(1, int(round(ch / dt_u)))
            dt_a = ch / n_st
            kh = torch.exp((-0.25j * dt_a) * self.K2)
            kf = torch.exp((-0.5j * dt_a) * self.K2)
            dp = torch.exp(-dt_a * self.W_abs)
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kh)
            for s in range(n_st):
                tm = t + (s + 0.5) * dt_a
                rho = psi.real ** 2 + psi.imag ** 2
                V = self.phi(rho) - rho + V_fn(tm)
                psi = psi * torch.exp((-1.0j * dt_a) * V) * dp
                if s < n_st - 1:
                    psi = torch.fft.ifftn(torch.fft.fftn(psi) * kf)
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kh)
            t += ch
            d = self.diag(psi, M0, full_fwhm=False)
            rr_new = d["rho_max"] / rho0
            for tgt in (5.0, 15.0):
                k = f"{tgt:.0f}x"
                if k not in cross and rr_new >= tgt:
                    frac = (tgt - rp_prev) / max(rr_new - rp_prev, 1e-12)
                    tc = t_prev + max(0.0, min(1.0, frac)) * (t - t_prev)
                    df = self.diag(psi, M0, full_fwhm=True)
                    cross[k] = {"t_cross": round(float(tc), 5), "fwhm_min_dx": df["fwhm_min_dx"], "eta_pct": round(df["eta_pct"], 4)}
            rp_prev, t_prev = rr_new, t
            if rr_new >= rho_stop:
                break
        return {"rho0": round(rho0, 5), "crossings": cross}


def gpu_forensics_and_flagships(sol99):
    r1d = sol99["r"]
    p1d = sol99["psi"]
    Phi1d = sol99["Phi"]
    M_99 = sol99["M"]
    w_vol = sol99["w_vol"]
    E_grav_exact = float(0.5 * np.sum(w_vol * (p1d ** 2) * Phi1d))

    # 1. Opposite-corner 64^3 Gaussian test + exact O(dx^2) HE convergence on spherical boson star (64, 96, 128, 160)
    s64 = IndepGPU3DGPP(N=64, L=10.0, poisson="he")
    xc, sig = -3.4375, 0.25
    rho_g = torch.exp(-((s64.X - xc) ** 2 + (s64.Y - xc) ** 2 + (s64.Z - xc) ** 2) / (2.0 * sig ** 2))
    rho_g = rho_g / (torch.sum(rho_g) * s64.dV)
    i_opp = int(round((3.4375 / s64.dx) + 32))
    val_opp = float(s64.phi(rho_g)[i_opp, i_opp, i_opp].item())
    exp_opp = -1.0 / (math.sqrt(3.0) * 6.875)
    opp_err = abs(val_opp - exp_opp)
    del s64, rho_g
    torch.cuda.empty_cache()

    r1d_ext = np.concatenate([[0.0], r1d])
    p1d_ext = np.concatenate([[p1d[0]], p1d])  # note: even function around r=0 -> clamp slope=0 at r=0!
    Phi_ext = np.concatenate([[Phi1d[0]], Phi1d])
    cs_psi = interpolate.CubicSpline(r1d_ext, p1d_ext, bc_type=((1, 0.0), "natural"))
    cs_phi = interpolate.CubicSpline(r1d_ext, Phi_ext, bc_type=((1, 0.0), "natural"))

    conv_rows = []
    for N in (64, 96, 128, 160):
        row = {"N": N, "dx": 10.0 / N}
        for mode in ("he", "vgf"):
            slv = IndepGPU3DGPP(N=N, L=10.0, poisson=mode)
            R_np = slv.R.detach().cpu().numpy()
            psi_np = cs_psi(np.minimum(R_np, r1d_ext[-1]))
            psi_np[R_np > r1d_ext[-1]] = 0.0
            rho_t = torch.from_numpy(psi_np ** 2).to(device=slv.device, dtype=torch.float64)
            rho_t = rho_t * (M_99 / (torch.sum(rho_t) * slv.dV))
            phi_num = slv.phi(rho_t)
            phi_ex_np = cs_phi(np.minimum(R_np, r1d_ext[-1]))
            r_tail = R_np > r1d_ext[-1]
            if np.any(r_tail):
                phi_ex_np[r_tail] = -M_99 / R_np[r_tail]
            phi_ex = torch.from_numpy(phi_ex_np).to(device=slv.device)
            max_err = float(torch.max(torch.abs(phi_num - phi_ex)).item())
            e_grav_num = float(0.5 * torch.sum(phi_num * rho_t).item() * slv.dV)
            dE_grav = abs(e_grav_num - E_grav_exact)
            dPhi0 = abs(float((phi_num[N // 2, N // 2, N // 2] - Phi1d[0]).item()))
            # Also get 3D ground-state rho0 after imaginary-time relaxation!
            psi_gs = slv.init_from_radial(r1d, p1d, M_99, dtau=0.0004, max_steps=100)
            rho0_gs = float(torch.max(psi_gs.real ** 2 + psi_gs.imag ** 2).item())
            row[mode] = {
                "max_dPhi": max_err,
                "dPhi0": dPhi0,
                "E_grav": e_grav_num,
                "abs_dE_grav": dE_grav,
                "rho0_gs": round(rho0_gs, 6),
            }
            del slv, rho_t, phi_num, phi_ex, psi_gs
            torch.cuda.empty_cache()
        conv_rows.append(row)

    # 2. Independent GPU reproduction of 2 flagship 160^3 Full-FP64 HE runs: Static V_pond & 10.0 w_ref
    torch.cuda.reset_peak_memory_stats()
    s160 = IndepGPU3DGPP(N=160, L=10.0, poisson="he")
    psi160 = s160.init_from_radial(r1d, p1d, M_99, dtau=0.0004, max_steps=100)
    kp2 = KAPPA_POND ** 2

    def V_stat(t):
        ramp = 0.5 * (1.0 - math.cos(PI * min(t / T_RAMP, 1.0)))
        return (kp2 * (ramp ** 2)) * s160.S_p

    nu10 = 10.0 * W_REF
    Om10_2 = KAPPA_POND * nu10

    def V_10(t):
        ramp = 0.5 * (1.0 - math.cos(PI * min(t / T_RAMP, 1.0)))
        return (ramp * Om10_2 * math.cos(nu10 * t)) * s160.Q_z

    res_stat = s160.run_to_collapse(psi160, V_stat, dt_base=0.0015, t_end=2.5, rho_stop=20.0)
    res_10 = s160.run_to_collapse(psi160, V_10, dt_base=0.0015, t_end=2.5, rho_stop=20.0)
    vram_mb = round(torch.cuda.max_memory_allocated() / 1e6, 1)

    del s160, psi160
    torch.cuda.empty_cache()

    return {
        "opposite_corner_64": {"val": val_opp, "expected": exp_opp, "abs_err": opp_err},
        "E_grav_exact": E_grav_exact,
        "rho0_exact_radial": round(float(p1d[0] ** 2), 6),
        "he_vgf_convergence": conv_rows,
        "flagship_160_static": res_stat,
        "flagship_160_10wref": res_10,
        "peak_vram_mb": vram_mb,
    }


# =============================================================================
# 3. TRANSCRIPTION & HYPE SCAN
# =============================================================================

def audit_report_vs_json(r6):
    md_text = (CLOSEOUT_DIR / "round6_bmain_closeout_report.md").read_text(encoding="utf-8")
    mismatches = []
    n_chk = 0

    def _c(lbl, val, exp, tol=1e-4):
        nonlocal n_chk
        n_chk += 1
        got = float(str(val).replace(",", ""))
        if abs(got - float(exp)) > tol:
            mismatches.append((lbl, val, exp, abs(got - float(exp))))

    # Check 160^3 ladder table (Section 3, 5 rows)
    lines = md_text.splitlines()
    in_lad = False
    lad_rows = []
    for ln in lines:
        if ln.startswith("| Run (`160^3` Full FP64 HE)"):
            in_lad = True
            continue
        if in_lad:
            if not ln.startswith("|"):
                break
            if ln.startswith("|---"):
                continue
            lad_rows.append([c.strip() for c in ln.split("|")[1:-1]])
    assert len(lad_rows) == 5
    for idx, cols in enumerate(lad_rows):
        rec = r6["part3_blockers_b7_b8_160_ladder"]["ac_ladder_160_HE"][idx] if idx < 4 else r6["part3_blockers_b7_b8_160_ladder"]["static_ref_160_HE"]
        _c(f"Lad/{idx}/t5", cols[1].strip("` *"), rec["crossings"]["5x"]["t_cross"], 1e-5)
        if idx < 4:
            _c(f"Lad/{idx}/exc", re.findall(r"[0-9.]+", cols[2])[0], round(rec["excess_over_static"] * 100.0, 2), 0.011)
            _c(f"Lad/{idx}/Cnu", cols[3].strip("` "), rec["C_nu"], 1e-4)
        _c(f"Lad/{idx}/t15", cols[4].strip("` "), rec["crossings"]["15x"]["t_cross"], 1e-5)
        _c(f"Lad/{idx}/fwhm", cols[5].strip("` *"), rec["crossings"]["5x"]["fwhm_min_dx"], 1e-3)
        _c(f"Lad/{idx}/eta", re.findall(r"[0-9.]+", cols[6])[0], rec["crossings"]["5x"]["eta_cell_pct"], 1e-4)
        m_pair = re.findall(r"[0-9.]+", cols[7])
        _c(f"Lad/{idx}/Mbox", m_pair[0], rec["crossings"]["5x"]["M_box_frac"], 1e-4)
        _c(f"Lad/{idx}/Mmov", m_pair[1], rec["crossings"]["5x"]["M_core_mov_frac"], 1e-4)

    # Check Keplerian table (Section 5, 4 rows)
    in_kep = False
    kep_rows = []
    for ln in lines:
        if ln.startswith("| Subgroup | Runs |"):
            in_kep = True
            continue
        if in_kep:
            if not ln.startswith("|"):
                break
            if ln.startswith("|---"):
                continue
            kep_rows.append([c.strip() for c in ln.split("|")[1:-1]])
    assert len(kep_rows) == 4
    kr = r6["part4_blockers_b9_b10_hill_kepler"]["keplerian_27_recount"]
    for cols, sg_key in zip(kep_rows[:3], ("tuned", "circular", "eccentric")):
        sg = kr["subgroups"][sg_key]
        _c(f"Kep/{sg_key}/cnt", cols[1].strip("` "), sg["count"], 0.1)
        rng = re.findall(r"[0-9.]+", cols[2])
        _c(f"Kep/{sg_key}/amin", rng[0], sg["a_over_R_min"], 1e-3)
        _c(f"Kep/{sg_key}/amax", rng[1], sg["a_over_R_max"], 1e-3)
        _c(f"Kep/{sg_key}/col", cols[3].strip("` "), sg["collapse"], 0.1)
        _c(f"Kep/{sg_key}/dis", cols[4].strip("` "), sg["disrupted"], 0.1)
        _c(f"Kep/{sg_key}/bnd", cols[5].strip("` "), sg["bound"], 0.1)
        _c(f"Kep/{sg_key}/eneg", cols[6].strip("` "), sg["E_rem_neg"], 0.1)

    banned = [
        r"\bkills?\b", r"\bforever\b", r"\bbulletproof\b", r"\bironclad\b",
        r"\birrefutable\b", r"\bgame[- ]over\b", r"\bcheckmate\b", r"\bproven beyond doubt\b",
        r"\bslam dunk\b", r"\b5[- ]sigma\b", r"5\\sigma",
    ]
    hits = []
    for pat in banned:
        for m in re.finditer(pat, md_text, flags=re.IGNORECASE):
            hits.append(m.group(0))

    return {"n_checked": n_chk, "mismatches": mismatches, "banned_hits": hits}


def main():
    t0 = time.time()
    shas = {
        n: sha256_file(CLOSEOUT_DIR / n)
        for n in ("round6_bmain_closeout_report.md", "round6_bmain_results.json", "round6_bmain_closeout.py")
    }
    r6 = json.loads((CLOSEOUT_DIR / "round6_bmain_results.json").read_text(encoding="utf-8"))

    res_cpu = audit_b6_b8_b9_b10(r6)
    res_gpu = gpu_forensics_and_flagships(res_cpu.pop("sol99_radial"))
    res_tr = audit_report_vs_json(r6)

    out = {
        "sha256": shas,
        "cpu_b6_b8_b9_b10": res_cpu,
        "gpu_b11_and_160_flagships": res_gpu,
        "transcription_and_hygiene": res_tr,
        "wall_sec": round(time.time() - t0, 2),
    }
    (CLOSEOUT_DIR / "round6_a5_verification.json").write_text(json.dumps(out, indent=2), encoding="utf-8")

    print("=" * 84)
    print("SEAT A5 TRACK B-MAIN ROUND 6 INDEPENDENT VERIFICATION")
    print("=" * 84)
    print("SHA256:", {k: v[:10] for k, v in shas.items()})
    print(f"B6 (M=90, L=2.6): mu_c diff={res_cpu['b6']['mu_c_diff']:.2e}, min|lam|={res_cpu['b6']['min_abs_lam_indep']:.6f} (diff={res_cpu['b6']['min_abs_lam_diff']:.2e}), rel_inhom={res_cpu['b6']['rel_inhom']:.2e}, wQ99 diff={res_cpu['b6']['wQ_99_diff']:.2e}")
    print(f"B8: c2={res_cpu['b8']['c2_mathieu_q001']:.8f} (diff={res_cpu['b8']['c2_diff']:.2e}), 4-phase spread={res_cpu['b8']['phase_spread_pct']}%")
    print(f"B9: ce 2n/wref={res_cpu['b9']['ce_2n_wref']}, qm_min_5R={res_cpu['b9']['qm_min_5R']}, RH/R_max={res_cpu['b9']['RH_over_R_max']}")
    print(f"B10 Keplerian subgroups: {res_cpu['b10']}")
    print(f"B11 64^3 opp-corner err: {res_gpu['opposite_corner_64']['abs_err']:.2e}")
    print(f"B11 Spherical ground-state Phi & E_grav convergence (exact rho0={res_gpu['rho0_exact_radial']}, E_grav={res_gpu['E_grav_exact']:.6f}):")
    for rw in res_gpu["he_vgf_convergence"]:
        print(f"   N={rw['N']:3d} dx={rw['dx']:.5f} | HE: max|dPhi|={rw['he']['max_dPhi']:.3e}, |dE_g|={rw['he']['abs_dE_grav']:.3e}, rho0_gs={rw['he']['rho0_gs']} | VGF: max|dPhi|={rw['vgf']['max_dPhi']:.3e}, |dE_g|={rw['vgf']['abs_dE_grav']:.3e}, rho0_gs={rw['vgf']['rho0_gs']}")
    print(f"160^3 Static HE: {res_gpu['flagship_160_static']} (A1 t5=1.56899, FWHM=7.018)")
    print(f"160^3 10w_ref HE: {res_gpu['flagship_160_10wref']} (A1 t5=1.58438, FWHM=6.910)")
    print(f"Peak VRAM: {res_gpu['peak_vram_mb']} MB | Transcription: {res_tr['n_checked']} checked, {len(res_tr['mismatches'])} mismatches | Banned hits: {len(res_tr['banned_hits'])} {res_tr['banned_hits']}")
    print(f"Wall time: {out['wall_sec']} s")


if __name__ == "__main__":
    main()
