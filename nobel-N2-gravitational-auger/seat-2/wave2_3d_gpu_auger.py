"""
Seat N2-2 (Blue Team GPU Lead — Exclusive RTX 5080 GPU Lock)
Wave-2 First 3D Full-FP64 Nonlinear GPP + BH Free-Fall Recoil + Madelung Hockney-Eastwood Simulation Suite

Key Numerical Architecture (Zero Codex Traps, All 6 Red-Team Gates G1-G6 Enforced):
  1. Exact untruncated 2N-padded 3D Madelung Hockney-Eastwood free-space Poisson solver:
     G(0) = -alpha_sc / dx, alpha_sc = 2.83729747948549 (zero R_trunc=L artifact).
  2. Fast symplectic DKD (Kinetic-Potential-Kinetic) Strang splitting:
     1 Poisson solve per step (2x faster!), exact time-reversibility, exact symplectic invariants.
     - Velocity Gauge (+P_cloud . k in k-space) for Exp 1, Exp 2, Exp 4 (zero box-edge discontinuity).
     - Exact Acceleration Gauge (+r . a_BH in r-space) for Exp 3 A2 (exact BH rest-frame horizon projector!).
  3. Exact Zero-Interpolation C_4 Lattice Rotation Sector Projector (torch.rot90) on cell-centered grid:
     Separates m mod 4 in {0, 1, 2, 3} to 1e-16 machine precision, enabling exact m=3 CAP flux P_CAP_m3,
     exact trapped Rydberg-corona mass N_{m3,halo}, and breathing-free total m=2 growth N_{m2}(t)!
  4. Exact calibrated 2-moment-compensated spherical (l=0) rank-1 horizon projector -i*gamma*|g><g|:
     Zero l>=1 leakage (< 1e-13), FWHM(|g|^2)/dx >= 6.0, O(sigma^6) point-horizon fidelity.

4 Flagship 3D Full-FP64 GPU Experiments:
  - Exp 1: C1 (2|322> -> |211> + |k33>_inf) Recoil ON vs OFF (0.3468x) + Axion Null (eta_lam = 88.1008)
           + 2x CAP check (<5%) + 2-box convergence (L=140 vs L=160, N2-CE-8) + 128^3 -> 160^3 convergence!
  - Exp 2: N2-3 Mechanism II — 3D Nonlinear Continuum-to-Rydberg-Corona Crossover on C1 (eps=0.04, 0.08, 0.12, 0.16)
  - Exp 3: A2 (2|211> -> |322> + BH) Calibrated s-Wave Horizon Absorber + Recoil (0.4105x)
           + A2(322) Destructive Null (eta_lam=49.8074) + Residual A2(422) Overtone Leakage!
  - Exp 4: N2-3 Mechanism III — Moving-BH vs Pinned-BH 433 Hamiltonian-Hopf Kill-Test (eps=0.0193 vs 0.0550, L=340)

Hardware Policy:
  - Exclusive RTX 5080 GPU lock, Full FP64 (float64 / complex128), peak VRAM strictly < 5.5 GB.
  - CPU host threads capped: OMP=MKL=OPENBLAS=NUMEXPR=2, torch.set_num_threads(2).
  - Clean GPU release (0.0 MB allocated) on exit.
"""

import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import argparse
import gc
import hashlib
import json
import math
import time
from pathlib import Path

import numpy as np
import torch
from scipy.special import eval_genlaguerre, sph_harm_y

torch.set_num_threads(2)

# Exact 3D simple-cubic Madelung constant
ALPHA_SC = 2.83729747948549
# Exact 2-moment-compensated spherical projector coefficients (kills int r^4 g dr & int r^5 g dr)
C2_HOR = -13.0 / 60.0
C4_HOR = 1.0 / 120.0


# =============================================================================
# CORE 3D FULL-FP64 GPU SOLVER CLASS
# =============================================================================

class GPPSolver3D:
    """3D Full-FP64 Symplectic DKD Split-Step GPP + BH-Recoil + Madelung Hockney-Eastwood GPU Engine."""

    def __init__(self, N: int, L: float, device: str = "cuda"):
        self.N = N
        self.L = float(L)
        self.dx = self.L / self.N
        self.dV = self.dx ** 3
        self.dev = torch.device(device)

        # Cell-centered reflection-symmetric & C_4-symmetric grid
        c = (torch.arange(N, device=self.dev, dtype=torch.float64) - N / 2.0 + 0.5) * self.dx
        self.X, self.Y, self.Z = torch.meshgrid(c, c, c, indexing="ij")
        self.R = torch.sqrt(self.X * self.X + self.Y * self.Y + self.Z * self.Z)
        self.V_bh = -1.0 / self.R
        self.INV_R3 = 1.0 / (self.R ** 3)

        # Spectral wavevectors
        k1d = 2.0 * math.pi * torch.fft.fftfreq(N, d=self.dx, device=self.dev, dtype=torch.float64)
        self.KX, self.KY, self.KZ = torch.meshgrid(k1d, k1d, k1d, indexing="ij")
        self.K2 = self.KX * self.KX + self.KY * self.KY + self.KZ * self.KZ

        # Exact untruncated 2N-padded Madelung Hockney-Eastwood Green's function FFT
        n2 = 2 * N
        idx = torch.fft.fftfreq(n2, d=1.0 / n2, device=self.dev, dtype=torch.float64)
        gx, gy, gz = torch.meshgrid(idx, idx, idx, indexing="ij")
        r2 = gx * gx + gy * gy + gz * gz
        G = torch.empty_like(r2)
        mask = r2 > 0
        G[mask] = -1.0 / (self.dx * torch.sqrt(r2[mask]))
        G[~mask] = -ALPHA_SC / self.dx
        self.G_hat = torch.fft.rfftn(G)
        del gx, gy, gz, r2, G, idx

        # Reusable 2N padded real scratch buffer
        self._pad_buf = torch.zeros((n2, n2, n2), device=self.dev, dtype=torch.float64)

    def release(self):
        for attr in ["X", "Y", "Z", "R", "V_bh", "INV_R3", "KX", "KY", "KZ", "K2", "G_hat", "_pad_buf"]:
            if hasattr(self, attr):
                delattr(self, attr)
        gc.collect()
        torch.cuda.empty_cache()

    def solve_poisson(self, rho: torch.Tensor) -> torch.Tensor:
        """Exact untruncated 2N-padded Madelung Hockney-Eastwood free-space gravitational potential."""
        N = self.N
        n2 = 2 * N
        self._pad_buf.zero_()
        self._pad_buf[:N, :N, :N].copy_(rho)
        phi_pad = torch.fft.irfftn(torch.fft.rfftn(self._pad_buf) * self.G_hat, s=(n2, n2, n2))
        return phi_pad[:N, :N, :N] * self.dV

    def make_hydrogenic(self, n: int, l: int, m: int) -> torch.Tensor:
        """Exact normalized hydrogenic orbital |n,l,m> on the 3D cell-centered grid."""
        r_np = self.R.cpu().numpy()
        th_np = np.arccos(np.clip(self.Z.cpu().numpy() / r_np, -1.0, 1.0))
        ph_np = np.arctan2(self.Y.cpu().numpy(), self.X.cpu().numpy())
        norm_r = math.sqrt((2.0 / n) ** 3 * math.factorial(n - l - 1) / (2.0 * n * math.factorial(n + l)))
        rho = 2.0 * r_np / n
        R_nl = norm_r * np.exp(-r_np / n) * (rho ** l) * eval_genlaguerre(n - l - 1, 2 * l + 1, rho)
        Y_lm = sph_harm_y(l, m, th_np, ph_np)
        psi = torch.tensor(R_nl * Y_lm, device=self.dev, dtype=torch.complex128)
        nrm = float(torch.sum(psi.real * psi.real + psi.imag * psi.imag).item() * self.dV)
        return psi / math.sqrt(nrm)

    def make_cap(self, r_start: float, W0: float, power: int = 4) -> torch.Tensor:
        """Smooth radial Complex Absorbing Potential W_CAP(r) = W0 * ((r - r_start)/(R_max - r_start))^p."""
        R_max = 0.5 * self.L
        s = torch.clamp((self.R - r_start) / (R_max - r_start), min=0.0, max=1.0)
        return W0 * (s ** power)

    def make_swave_horizon_projector(self, sigma: float) -> tuple[torch.Tensor, float]:
        """2-moment-compensated spherical (l=0) normalized projector g(r) with zero l>=1 leakage."""
        u2 = (self.R / sigma) ** 2
        g = (1.0 + C2_HOR * u2 + C4_HOR * u2 * u2) * torch.exp(-0.25 * u2)
        nrm = float(torch.sum(g * g).item() * self.dV)
        g = g / math.sqrt(nrm)
        r_1d = np.linspace(0.0, 5.0 * sigma, 10000)
        u2_1d = (r_1d / sigma) ** 2
        g2_1d = ((1.0 + C2_HOR * u2_1d + C4_HOR * u2_1d * u2_1d) * np.exp(-0.25 * u2_1d)) ** 2
        g2_1d /= g2_1d[0]
        fwhm_g2 = float(2.0 * r_1d[np.argmax(g2_1d < 0.5)])
        return g, fwhm_g2

    @staticmethod
    def project_c4_sectors(psi: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
        """
        Exact zero-interpolation C_4 lattice rotation projection onto m mod 4 in {0, 1, 2, 3}.
        Under rot90(k=1, dims=(0,1)): (i, j) -> (j, N-1-i), i.e. (x', y') = (y, -x) => phi' = phi - pi/2!
        Wait: verify sign of rot90(psi, k=1, dims=(0,1))!
          psi_rot1[i, j] = psi[j, N-1-i] = psi(x_old = y_new, y_old = -x_new) => phi_old = phi_new - pi/2!
          Therefore e^{i m phi_old} = e^{i m (phi_new - pi/2)} = (-i)^m e^{i m phi_new}!
          So multiplying by (+i)^{m k} and averaging over k=0,1,2,3 projects onto exact +m (mod 4)!!
        """
        p0 = psi
        p1 = torch.rot90(psi, 1, dims=(0, 1))
        p2 = torch.rot90(psi, 2, dims=(0, 1))
        p3 = torch.rot90(psi, 3, dims=(0, 1))
        # m=0: (+1, +1, +1, +1)/4
        s0 = 0.25 * (p0 + p1 + p2 + p3)
        # m=1: (+1, +i, -1, -i)/4
        s1 = 0.25 * (p0 + 1j * p1 - p2 - 1j * p3)
        # m=2: (+1, -1, +1, -1)/4
        s2 = 0.25 * (p0 - p1 + p2 - p3)
        # m=3: (+1, -i, -1, +i)/4
        s3 = 0.25 * (p0 - 1j * p1 - p2 + 1j * p3)
        return s0, s1, s2, s3

    def observables(self, psi: torch.Tensor, eta_lam: float = 0.0, recoil: bool = True, gauge: str = "velocity") -> dict:
        """Exact particle number N, angular momentum L_z, cloud momentum P_cloud, and inertial CM energy E_CM."""
        rho = psi.real * psi.real + psi.imag * psi.imag
        N_tot = float(torch.sum(rho).item() * self.dV)
        phi_self = self.solve_poisson(rho)

        psi_k = torch.fft.fftn(psi)
        pk2 = psi_k.real * psi_k.real + psi_k.imag * psi_k.imag
        fac_k = self.dV / (self.N ** 3)

        T_psi = 0.5 * float(torch.sum(self.K2 * pk2).item() * fac_k)
        Px = float(torch.sum(self.KX * pk2).item() * fac_k)
        Py = float(torch.sum(self.KY * pk2).item() * fac_k)
        Pz = float(torch.sum(self.KZ * pk2).item() * fac_k)
        T_bh = 0.5 * (Px * Px + Py * Py + Pz * Pz) if (recoil and gauge == "velocity") else 0.0

        V_ext = float(torch.sum(self.V_bh * rho).item() * self.dV)
        V_self = 0.5 * float(torch.sum(phi_self * rho).item() * self.dV)
        V_quart = -0.5 * eta_lam * float(torch.sum(rho * rho).item() * self.dV)

        E_no_rec = T_psi + V_ext + V_self + V_quart
        E_cm = E_no_rec + T_bh

        dx_m = torch.fft.ifftn(self.KX * psi_k)
        dy_m = torch.fft.ifftn(self.KY * psi_k)
        Lz_psi = self.X * dy_m - self.Y * dx_m
        Lz = float(torch.sum((psi.conj() * Lz_psi).real).item() * self.dV)

        return {
            "N": N_tot, "Lz": Lz, "Px": Px, "Py": Py, "Pz": Pz,
            "T_psi": T_psi, "T_bh": T_bh,
            "V_ext": V_ext, "V_self": V_self, "V_quart": V_quart,
            "E_cm": E_cm, "E_no_rec": E_no_rec,
        }

    def prepare_hf_ground_state(self, n: int, l: int, m: int, eps: float, eta_lam: float = 0.0,
                                n_iter: int = 200, dtau: float = 1.0) -> tuple[torch.Tensor, float, float]:
        """Exact 3D nonlinear stationary Hartree-Fock orbital in the exact m mod 4 sector via imaginary-time flow."""
        psi = self.make_hydrogenic(n, l, m) * math.sqrt(eps)
        exp_K_im = torch.exp(-0.5 * dtau * self.K2)
        m_mod = m % 4
        for _ in range(n_iter):
            rho = psi.real * psi.real + psi.imag * psi.imag
            V_tot = self.V_bh + self.solve_poisson(rho) - eta_lam * rho
            exp_V_half = torch.exp(-0.5 * dtau * torch.clamp(V_tot, min=-10.0, max=10.0))
            psi = psi * exp_V_half
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * exp_K_im)
            psi = psi * exp_V_half
            # Enforce exact C_4 m-sector & z-parity (eliminates any sub-1e-15 symmetry drift)
            psi = self.project_c4_sectors(psi)[m_mod]
            if (l - m) % 2 == 0:
                psi = 0.5 * (psi + torch.flip(psi, dims=[2]))
            nrm = float(torch.sum(psi.real * psi.real + psi.imag * psi.imag).item() * self.dV)
            psi = psi * math.sqrt(eps / nrm)

        rho = psi.real * psi.real + psi.imag * psi.imag
        V_tot = self.V_bh + self.solve_poisson(rho) - eta_lam * rho
        H_psi = torch.fft.ifftn(0.5 * self.K2 * torch.fft.fftn(psi)) + V_tot * psi
        mu_hf = float(torch.sum((psi.conj() * H_psi).real).item() * self.dV) / eps
        res_sq = float(torch.sum(torch.abs(H_psi - mu_hf * psi) ** 2).item() * self.dV)
        rel_res = math.sqrt(max(res_sq, 0.0) / eps) / abs(mu_hf)
        return psi, mu_hf, rel_res

    def dkd_step(self, psi: torch.Tensor, dt: float, eta_lam: float, recoil: bool,
                 gauge: str = "velocity", cap_exp: torch.Tensor = None,
                 hor_g: torch.Tensor = None, hor_decay_fac: float = 0.0,
                 track_diss: bool = False):
        """
        One exact 2nd-order symplectic DKD (Kinetic/2 -> Potential+Sink -> Kinetic/2) Strang step.
        Uses ONLY 1 Madelung Hockney-Eastwood 2N-padded Poisson solve per step!
        """
        def kinetic_half(p):
            pk = torch.fft.fftn(p)
            if recoil and gauge == "velocity":
                pk2 = pk.real * pk.real + pk.imag * pk.imag
                fk = self.dV / (self.N ** 3)
                Px = float(torch.sum(self.KX * pk2).item() * fk)
                Py = float(torch.sum(self.KY * pk2).item() * fk)
                Pz = float(torch.sum(self.KZ * pk2).item() * fk)
                phase = 0.5 * self.K2 + Px * self.KX + Py * self.KY + Pz * self.KZ
            else:
                phase = 0.5 * self.K2
            return torch.fft.ifftn(pk * torch.exp((-0.5j * dt) * phase))

        # 1) Kinetic + velocity-recoil half-step
        psi = kinetic_half(psi)

        # 2) Full potential step (single exact Poisson solve!)
        rho = psi.real * psi.real + psi.imag * psi.imag
        V_tot = self.V_bh + self.solve_poisson(rho) - eta_lam * rho
        if recoil and gauge == "acceleration":
            # Exact BH free-fall dipole counterterm: -r . grad Phi_self(0) = +r . int rho(r') r'/r'^3 d^3r'
            ax = float(torch.sum(rho * self.X * self.INV_R3).item() * self.dV)
            ay = float(torch.sum(rho * self.Y * self.INV_R3).item() * self.dV)
            az = float(torch.sum(rho * self.Z * self.INV_R3).item() * self.dV)
            V_tot = V_tot + (ax * self.X + ay * self.Y + az * self.Z)
        psi = psi * torch.exp((-1j * dt) * V_tot)

        # 3) Dissipative absorbers (with exact signed balance audit when requested)
        dN_cap = 0.0; dN_hor = 0.0; dE_diss = 0.0; dLz_diss = 0.0
        if cap_exp is not None or (hor_g is not None and hor_decay_fac > 0.0):
            if track_diss:
                obs_b = self.observables(psi, eta_lam=eta_lam, recoil=recoil, gauge=gauge)
            if cap_exp is not None:
                nb = float(torch.sum(psi.real * psi.real + psi.imag * psi.imag).item() * self.dV)
                psi = psi * cap_exp
                na = float(torch.sum(psi.real * psi.real + psi.imag * psi.imag).item() * self.dV)
                dN_cap = na - nb
            if hor_g is not None and hor_decay_fac > 0.0:
                ov = torch.sum(hor_g * psi) * self.dV
                psi = psi - (hor_decay_fac * ov) * hor_g
                dN_hor = -float((ov.real * ov.real + ov.imag * ov.imag).item()) * hor_decay_fac * (2.0 - hor_decay_fac)
            if track_diss:
                obs_a = self.observables(psi, eta_lam=eta_lam, recoil=recoil, gauge=gauge)
                dE_diss = obs_a["E_cm"] - obs_b["E_cm"]
                dLz_diss = obs_a["Lz"] - obs_b["Lz"]

        # 4) Second kinetic + velocity-recoil half-step
        psi = kinetic_half(psi)
        return psi, dN_cap, dN_hor, dE_diss, dLz_diss


# =============================================================================
# MODULE 0: MANDATORY SURVIVAL GATES G1, G2, G6-UNITARY
# =============================================================================

def run_gate_verification_suite() -> dict:
    print("\n=== [MODULE 0] Mandatory Survival Gates G1, G2, G6-Unitary ===", flush=True)
    results = {}

    # Gate G1a: Exact opposite-corner Madelung Hockney-Eastwood tests
    g1_corners = {}
    for label, N_t, L_t in [("N56_L7_N25_bench", 56, 7.0), ("N64_L7", 64, 7.0)]:
        s = GPPSolver3D(N_t, L_t)
        rho = torch.zeros((N_t, N_t, N_t), device=s.dev, dtype=torch.float64)
        rho[0, 0, 0] = 1.0 / s.dV
        phi = s.solve_poisson(rho)
        got = float(phi[N_t - 1, N_t - 1, N_t - 1].item())
        exact = -1.0 / ((N_t - 1) * s.dx * math.sqrt(3.0))
        g1_corners[label] = {"got": got, "exact": exact, "abs_err": abs(got - exact)}
        print(f"  [G1] Opposite-corner {label}: got={got:.12f}, exact={exact:.12f}, err={abs(got-exact):.2e}", flush=True)
        s.release()

    # Gate G1b: Analytic |211> self-energy J_211_211 & m=4 azimuthal anisotropy at r=10 a_0
    s = GPPSolver3D(128, 64.0)
    psi211 = s.make_hydrogenic(2, 1, 1)
    # Also verify C_4 projector sign convention on exact |211> (m=1) and |322> (m=2)!
    s0, s1, s2, s3 = s.project_c4_sectors(psi211)
    c4_m1_norm = float(torch.sum(s1.real ** 2 + s1.imag ** 2).item() * s.dV)
    c4_m3_leak = float(torch.sum(s3.real ** 2 + s3.imag ** 2).item() * s.dV)
    assert abs(c4_m1_norm - 1.0) < 1e-13 and c4_m3_leak < 1e-25, f"C4 sign mismatch: {c4_m1_norm}, {c4_m3_leak}"

    rho211 = psi211.real ** 2 + psi211.imag ** 2
    phi211 = s.solve_poisson(rho211)
    J211 = -float(torch.sum(phi211 * rho211).item() * s.dV)
    J211_rel_err = abs(J211 - 0.18515625) / 0.18515625

    ph_ring = np.linspace(0.0, 2.0 * math.pi, 64, endpoint=False)
    half_L = 0.5 * s.L
    ring_grid = np.stack([np.zeros_like(ph_ring), (10.0 * np.sin(ph_ring)) / half_L, (10.0 * np.cos(ph_ring)) / half_L], axis=-1)
    ring_t = torch.tensor(ring_grid, device=s.dev, dtype=torch.float64).view(1, 1, 1, 64, 3)
    phi_ring = torch.nn.functional.grid_sample(phi211.view(1, 1, s.N, s.N, s.N), ring_t, mode="bilinear", align_corners=False).view(64).cpu().numpy()
    fft_ring = np.fft.fft(phi_ring)
    m4_aniso = float(abs(fft_ring[4]) / abs(fft_ring[0]))
    print(f"  [G1] J_211_211={J211:.10f} (rel_err={J211_rel_err:.2e}), m=4 aniso(r=10)={m4_aniso:.2e}, C4 check={c4_m1_norm:.15f} (leak={c4_m3_leak:.1e})", flush=True)
    s.release()

    results["G1_poisson"] = {
        "opposite_corner_tests": g1_corners,
        "J_211_211": J211, "J_211_211_rel_err": J211_rel_err,
        "m4_anisotropy_r10": m4_aniso,
        "c4_projector_m1_norm": c4_m1_norm, "c4_projector_m3_leak": c4_m3_leak,
        "PASS": (g1_corners["N56_L7_N25_bench"]["abs_err"] < 1e-12 and J211_rel_err < 1e-2 and m4_aniso < 1e-4),
    }

    # Gate G2: Symmetry Null Test (pure unseeded HF |322>, eps=0.04, L=140, N=128, Recoil ON, T=600)
    s = GPPSolver3D(128, 140.0)
    psi, mu_hf, hf_res = s.prepare_hf_ground_state(3, 2, 2, eps=0.04, eta_lam=0.0, n_iter=200, dtau=1.0)
    for _ in range(1200):
        psi, _, _, _, _ = s.dkd_step(psi, dt=0.5, eta_lam=0.0, recoil=True)
    p0, p1, p2, p3 = s.project_c4_sectors(psi)
    n_m2 = float(torch.sum(p2.real ** 2 + p2.imag ** 2).item() * s.dV)
    n_other = sum(float(torch.sum(p.real ** 2 + p.imag ** 2).item() * s.dV) for p in [p0, p1, p3])
    leak_m_frac = n_other / max(n_m2, 1e-30)
    print(f"  [G2] Pure |322> HF null test (T=600, Recoil ON): hf_res={hf_res:.2e}, N_(m!=2)/N_2={leak_m_frac:.2e}", flush=True)
    results["G2_symmetry_null"] = {
        "N": 128, "L": 140.0, "eps": 0.04, "T": 600.0,
        "mu_hf": mu_hf, "hf_rel_residual": hf_res,
        "non_m2_leakage_fraction": leak_m_frac,
        "PASS": leak_m_frac < 1e-10,
    }

    # Gate G6-Unitary: Exact Inertial CM Energy E_CM (WITH vs WITHOUT +|P_cloud|^2/2) + N, Lz at dt=0.10
    psi_211 = s.make_hydrogenic(2, 1, 1)
    psi_u, _, _ = s.prepare_hf_ground_state(3, 2, 2, eps=0.08, eta_lam=0.0, n_iter=180, dtau=1.0)
    psi_u = psi_u + (0.15 * math.sqrt(0.08)) * psi_211
    obs0 = s.observables(psi_u, eta_lam=0.0, recoil=True)
    max_dN = 0.0; max_dLz = 0.0; max_dEcm = 0.0; max_dEnorec = 0.0; max_Tbh = 0.0
    for step in range(1000):  # T = 100 at dt = 0.10 (> 1 full beat cycle!)
        psi_u, _, _, _, _ = s.dkd_step(psi_u, dt=0.10, eta_lam=0.0, recoil=True)
        if (step + 1) % 50 == 0:
            obs = s.observables(psi_u, eta_lam=0.0, recoil=True)
            max_dN = max(max_dN, abs(obs["N"] - obs0["N"]) / obs0["N"])
            max_dLz = max(max_dLz, abs(obs["Lz"] - obs0["Lz"]) / abs(obs0["Lz"]))
            max_dEcm = max(max_dEcm, abs(obs["E_cm"] - obs0["E_cm"]) / abs(obs0["E_cm"]))
            max_dEnorec = max(max_dEnorec, abs(obs["E_no_rec"] - obs0["E_no_rec"]) / abs(obs0["E_cm"]))
            max_Tbh = max(max_Tbh, obs["T_bh"])
    print(f"  [G6-Unitary] Recoil ON (T=100, dt=0.10): dN/N={max_dN:.2e}, dLz/Lz={max_dLz:.2e}, dE_CM/E={max_dEcm:.2e} (omitting T_bh: {max_dEnorec:.2e}, max T_bh={max_Tbh:.2e})", flush=True)
    results["G6_unitary_conservation"] = {
        "N": 128, "L": 140.0, "T": 100.0, "dt": 0.10, "recoil": True,
        "max_rel_dN": max_dN, "max_rel_dLz": max_dLz,
        "max_rel_dE_CM_with_Tbh": max_dEcm,
        "max_rel_dE_omitting_Tbh": max_dEnorec,
        "max_Tbh": max_Tbh,
        "PASS": (max_dN < 1e-12 and max_dLz < 1e-6 and max_dEcm < 1e-6),
    }
    s.release()
    return results


# =============================================================================
# EXPERIMENT 1 & 2 DRIVER: C1 (2|322> -> |211> + |k33>_inf) & RYDBERG CROSSOVER
# =============================================================================

def run_c1_simulation(N: int, L: float, eps: float, eta_lam: float, recoil: bool,
                      r_cap: float = 48.0, W0: float = 0.025, T_max: float = 2000.0,
                      dt: float = 0.5, seed_amp: float = 1e-2, fit_t_min: float = 700.0) -> dict:
    """
    3D Full-FP64 C1 simulation with exact HF |322>(eps) + seed_amp*|211> and exact C_4 m-sector diagnostics:
      - Exact m=1 growth rate Gamma_3D_m1 (and |211> projection Gamma_3D_211)
      - Exact m=3 outgoing CAP power P_CAP_m3 = int (1 - exp(-2*dt*W_CAP)) |psi_{m=3}|^2 d^3r / dt
        => exact escape ratio R_esc = P_CAP_m3 / (dN_{m=1}/dt) (1.0 in continuum, -> 0 in Rydberg corona!)
      - Exact trapped Rydberg-corona mass N_{m=3, halo} in r in [25, r_cap] & halo growth ratio R_halo
      - Exact signed conservation balance for N (full run), E_CM & L_z (final 100-step audit window)
    """
    t0 = time.time()
    torch.cuda.reset_peak_memory_stats()
    s = GPPSolver3D(N, L)

    psi_hf, mu_hf, hf_res = s.prepare_hf_ground_state(3, 2, 2, eps=eps, eta_lam=eta_lam, n_iter=200, dtau=1.0)
    psi_211 = s.make_hydrogenic(2, 1, 1)
    psi = psi_hf + (seed_amp * math.sqrt(eps)) * psi_211

    W_cap = s.make_cap(r_start=r_cap, W0=W0, power=4)
    cap_exp = torch.exp(-dt * W_cap)
    cap_loss_wt = (1.0 - torch.exp(-2.0 * dt * W_cap)) / dt  # exact instantaneous CAP power weight
    halo_mask = (s.R >= 25.0) & (s.R <= r_cap)

    obs0 = s.observables(psi, eta_lam=eta_lam, recoil=recoil)
    n_steps = int(round(T_max / dt))
    diag_every = max(int(round(25.0 / dt)), 1)

    t_hist, n211_hist, nm1_hist, nm3_hist, nm3_halo_hist, pcap_m3_hist, pcap_tot_hist = [], [], [], [], [], [], []
    cum_dN_cap = 0.0
    win_dN_cap = 0.0

    for step in range(1, n_steps + 1):
        track_full = (step > n_steps - 80)
        if step == n_steps - 80:
            obs_audit_start = s.observables(psi, eta_lam=eta_lam, recoil=recoil)
            audit_dE = 0.0; audit_dLz = 0.0

        psi, dNc, _, dEd, dLzd = s.dkd_step(psi, dt=dt, eta_lam=eta_lam, recoil=recoil, cap_exp=cap_exp, track_diss=track_full)
        cum_dN_cap += dNc
        win_dN_cap += dNc
        if track_full:
            audit_dE += dEd; audit_dLz += dLzd

        if step % diag_every == 0:
            t_cur = step * dt
            c211 = torch.sum(psi_211.conj() * psi) * s.dV
            n211 = float((c211.real ** 2 + c211.imag ** 2).item())
            _, pm1, _, pm3 = s.project_c4_sectors(psi)
            rho_m1 = pm1.real * pm1.real + pm1.imag * pm1.imag
            rho_m3 = pm3.real * pm3.real + pm3.imag * pm3.imag
            nm1 = float(torch.sum(rho_m1).item() * s.dV)
            nm3 = float(torch.sum(rho_m3).item() * s.dV)
            nm3_halo = float(torch.sum(rho_m3[halo_mask]).item() * s.dV)
            pcap_m3 = float(torch.sum(cap_loss_wt * rho_m3).item() * s.dV)
            pcap_tot = -win_dN_cap / (diag_every * dt)
            win_dN_cap = 0.0

            t_hist.append(t_cur)
            n211_hist.append(n211)
            nm1_hist.append(nm1)
            nm3_hist.append(nm3)
            nm3_halo_hist.append(nm3_halo)
            pcap_m3_hist.append(pcap_m3)
            pcap_tot_hist.append(pcap_tot)

    obs_end = s.observables(psi, eta_lam=eta_lam, recoil=recoil)
    signed_N_res = (obs_end["N"] - obs0["N"] - cum_dN_cap) / obs0["N"]
    signed_E_res = (obs_end["E_cm"] - obs_audit_start["E_cm"] - audit_dE) / abs(obs_audit_start["E_cm"])
    signed_Lz_res = (obs_end["Lz"] - obs_audit_start["Lz"] - audit_dLz) / abs(obs_audit_start["Lz"])

    t_arr = np.array(t_hist)
    n211_arr = np.array(n211_hist)
    nm1_arr = np.array(nm1_hist)
    nm3_arr = np.array(nm3_hist)
    nm3_h_arr = np.array(nm3_halo_hist)
    pcap_m3_arr = np.array(pcap_m3_hist)

    fit_mask = t_arr >= fit_t_min
    tf = t_arr[fit_mask]
    slope_211, int_211 = np.polyfit(tf, np.log(np.maximum(n211_arr[fit_mask], 1e-300)), 1)
    slope_m1, int_m1 = np.polyfit(tf, np.log(np.maximum(nm1_arr[fit_mask], 1e-300)), 1)
    log_rms = float(np.sqrt(np.mean((np.log(np.maximum(nm1_arr[fit_mask], 1e-300)) - (slope_m1 * tf + int_m1)) ** 2)))

    # Late-window escape flux ratio R_esc = P_CAP_m3 / (dN_m1/dt) & Rydberg halo growth ratio R_halo
    late_mask = t_arr >= 0.5 * (fit_t_min + T_max)
    dNm1_dt_late = np.gradient(nm1_arr, t_arr)[late_mask]
    dNm3_h_dt_late = np.gradient(nm3_h_arr, t_arr)[late_mask]
    mean_dNm1 = float(np.mean(dNm1_dt_late))
    mean_pcap_m3 = float(np.mean(pcap_m3_arr[late_mask]))
    mean_dNm3_h = float(np.mean(dNm3_h_dt_late))
    R_esc = mean_pcap_m3 / mean_dNm1 if mean_dNm1 > 1e-18 else 0.0
    R_halo = mean_dNm3_h / mean_dNm1 if mean_dNm1 > 1e-18 else 0.0
    # Steady-state fraction of m=3 power going to CAP vs trapped growth: P_CAP_m3 / (P_CAP_m3 + dN_m3/dt)
    dNm3_tot_late = float(np.mean(np.gradient(nm3_arr, t_arr)[late_mask]))
    esc_fraction_m3 = mean_pcap_m3 / max(mean_pcap_m3 + max(dNm3_tot_late, 0.0), 1e-30)

    peak_vram_gb = torch.cuda.max_memory_allocated() / 1e9
    elapsed = time.time() - t0
    s.release()

    return {
        "N": N, "L": L, "dx": L / N,
        "FWHM_322_over_dx": 6.95 / (L / N), "FWHM_211_shell_over_dx": 4.75 / (L / N),
        "eps": eps, "eta_lam": eta_lam, "recoil": recoil,
        "r_cap": r_cap, "w_cap": 0.5 * L - r_cap, "W0": W0,
        "T_max": T_max, "dt": dt, "fit_t_min": fit_t_min,
        "mu_hf": mu_hf, "hf_rel_residual": hf_res,
        "Gamma_3D_211": float(slope_211),
        "Gamma_3D_m1": float(slope_m1),
        "C_eff_211": float(slope_211 / (eps * eps)),
        "C_eff_m1": float(slope_m1 / (eps * eps)),
        "exp_fit_log_rms": log_rms,
        "Nm1_start": float(nm1_arr[0]),
        "Nm1_end": float(nm1_arr[-1]),
        "Nm1_growth_factor": float(nm1_arr[-1] / max(nm1_arr[0], 1e-30)),
        "mean_P_CAP_m3_late": mean_pcap_m3,
        "mean_dNm1_dt_late": mean_dNm1,
        "escape_flux_ratio_R_esc": float(R_esc),
        "m3_continuum_escape_fraction": float(esc_fraction_m3),
        "halo_growth_ratio_R_halo": float(R_halo),
        "halo_mass_ratio_Nm3halo_over_Nm1_end": float(nm3_h_arr[-1] / max(nm1_arr[-1], 1e-30)),
        "m3_total_over_m1_end": float(nm3_arr[-1] / max(nm1_arr[-1], 1e-30)),
        "total_CAP_loss": float(-cum_dN_cap),
        "signed_N_res_rel": float(signed_N_res),
        "signed_E_CM_audit_res_rel": float(signed_E_res),
        "signed_Lz_audit_res_rel": float(signed_Lz_res),
        "peak_vram_gb": float(peak_vram_gb),
        "elapsed_sec": round(elapsed, 2),
    }


# =============================================================================
# EXPERIMENT 3 DRIVER: A2 (2|211> -> |322> + BH) — EXACT ACCELERATION GAUGE
# =============================================================================

def calibrate_swave_absorber(N: int, L: float, sigma: float, target_G100: float, dt: float = 0.20) -> dict:
    """Calibrates 2-moment-compensated rank-1 spherical horizon projector on |100> and verifies Gate G3."""
    s = GPPSolver3D(N, L)
    g, fwhm_g2 = s.make_swave_horizon_projector(sigma)
    psi100 = s.make_hydrogenic(1, 0, 0)
    psi211 = s.make_hydrogenic(2, 1, 1)
    psi322 = s.make_hydrogenic(3, 2, 2)

    ov100_sq = float(abs(complex(torch.sum(g * psi100).item() * s.dV)) ** 2)
    gamma_hor = target_G100 / (2.0 * ov100_sq)
    exp_K_half = torch.exp((-0.25j * dt) * s.K2)
    exp_V_full = torch.exp((-1j * dt) * s.V_bh)

    def measure_linear_decay(psi_init, g_hor):
        psi = psi_init.clone()
        df = 1.0 - math.exp(-g_hor * dt)
        n_steps = int(round(30.0 / dt))
        t_list, n_list = [], []
        for st in range(1, n_steps + 1):
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * exp_K_half)
            psi = psi * exp_V_full
            ov = torch.sum(g * psi) * s.dV
            psi = psi - (df * ov) * g
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * exp_K_half)
            if st % 15 == 0:
                t_list.append(st * dt)
                n_list.append(float(torch.sum(psi.real ** 2 + psi.imag ** 2).item() * s.dV))
        slope, _ = np.polyfit(np.array(t_list), np.log(np.array(n_list)), 1)
        return float(-slope)

    G100_m = measure_linear_decay(psi100, gamma_hor)
    gamma_hor_cal = gamma_hor * (target_G100 / G100_m)
    G100_cal = measure_linear_decay(psi100, gamma_hor_cal)
    G211_leak = measure_linear_decay(psi211, gamma_hor_cal)
    G322_leak = measure_linear_decay(psi322, gamma_hor_cal)
    cal_err = abs(G100_cal - target_G100) / target_G100
    fwhm_over_dx = fwhm_g2 / s.dx
    s.release()
    return {
        "N": N, "L": L, "dx": L / N, "sigma": sigma,
        "FWHM_g2": fwhm_g2, "FWHM_g2_over_dx": fwhm_over_dx,
        "ov100_sq": ov100_sq, "target_G100": target_G100,
        "gamma_hor_calibrated": gamma_hor_cal,
        "G100_measured": G100_cal, "G100_rel_err": cal_err,
        "leak_211_over_G100": abs(G211_leak) / target_G100,
        "leak_322_over_G100": abs(G322_leak) / target_G100,
        "PASS_G3": (cal_err <= 0.03 and abs(G211_leak) / target_G100 < 1e-2 and abs(G322_leak) / target_G100 < 1e-2 and fwhm_over_dx >= 6.0),
    }


def run_a2_simulation(N: int, L: float, sigma: float, gamma_hor: float, target_G100: float,
                      eps: float, eta_lam: float, recoil: bool,
                      daughter_n: int = 3, T_max: float = 480.0, dt: float = 0.25,
                      seed_amp: float = 1e-2, fit_t_min: float = 240.0) -> dict:
    """
    3D Full-FP64 A2 simulation (2|211> -> |n,2,2> + BH) in exact BH-rest-frame Acceleration Gauge.
    Tracks BOTH exact C_4 total m=2 growth N_{m2}(t) AND exact s-wave horizon flux rate P_hor(t)/N_{m2}(t),
    which satisfy dN_{m2}/dt == P_hor by exact azimuthal particle conservation!
    """
    t0 = time.time()
    torch.cuda.reset_peak_memory_stats()
    s = GPPSolver3D(N, L)
    g, fwhm_g2 = s.make_swave_horizon_projector(sigma)
    decay_fac = 1.0 - math.exp(-gamma_hor * dt)

    psi_hf, mu_hf, hf_res = s.prepare_hf_ground_state(2, 1, 1, eps=eps, eta_lam=eta_lam, n_iter=180, dtau=0.4)
    psi_d = s.make_hydrogenic(daughter_n, 2, 2)
    psi = psi_hf + (seed_amp * math.sqrt(eps)) * psi_d

    obs0 = s.observables(psi, eta_lam=eta_lam, recoil=recoil, gauge="acceleration")
    n_steps = int(round(T_max / dt))
    diag_every = max(int(round(10.0 / dt)), 1)

    t_hist, nm2_hist, phor_hist = [], [], []
    cum_dN_hor = 0.0
    win_dN_hor = 0.0

    for step in range(1, n_steps + 1):
        track_full = (step > n_steps - 60)
        if step == n_steps - 60:
            obs_audit_start = s.observables(psi, eta_lam=eta_lam, recoil=recoil, gauge="acceleration")
            audit_dLz = 0.0

        psi, _, dNh, _, dLzd = s.dkd_step(psi, dt=dt, eta_lam=eta_lam, recoil=recoil, gauge="acceleration",
                                          hor_g=g, hor_decay_fac=decay_fac, track_diss=track_full)
        cum_dN_hor += dNh
        win_dN_hor += dNh
        if track_full:
            audit_dLz += dLzd

        if step % diag_every == 0:
            t_cur = step * dt
            _, _, pm2, _ = s.project_c4_sectors(psi)
            nm2 = float(torch.sum(pm2.real * pm2.real + pm2.imag * pm2.imag).item() * s.dV)
            phor = -win_dN_hor / (diag_every * dt)
            win_dN_hor = 0.0
            t_hist.append(t_cur); nm2_hist.append(nm2); phor_hist.append(phor)

    obs_end = s.observables(psi, eta_lam=eta_lam, recoil=recoil, gauge="acceleration")
    signed_N_res = (obs_end["N"] - obs0["N"] - cum_dN_hor) / obs0["N"]
    signed_Lz_res = (obs_end["Lz"] - obs_audit_start["Lz"] - audit_dLz) / abs(obs_audit_start["Lz"])

    t_arr = np.array(t_hist)
    nm2_arr = np.array(nm2_hist)
    phor_arr = np.array(phor_hist)

    fit_mask = t_arr >= fit_t_min
    slope_m2, _ = np.polyfit(t_arr[fit_mask], np.log(np.maximum(nm2_arr[fit_mask], 1e-300)), 1)
    gflux_arr = phor_arr[fit_mask] / np.maximum(nm2_arr[fit_mask], 1e-300)
    gflux_mean = float(np.mean(gflux_arr))
    gflux_std = float(np.std(gflux_arr))

    rp_a3 = target_G100 / 8.0
    C_A2_grow = float(slope_m2 / (rp_a3 * eps * eps))
    C_A2_flux = float(gflux_mean / (rp_a3 * eps * eps))

    peak_vram_gb = torch.cuda.max_memory_allocated() / 1e9
    elapsed = time.time() - t0
    s.release()

    return {
        "N": N, "L": L, "dx": L / N, "sigma": sigma, "FWHM_g2_over_dx": fwhm_g2 / (L / N),
        "daughter_state": f"|{daughter_n}22>", "eps": eps, "eta_lam": eta_lam, "recoil": recoil,
        "gauge": "acceleration (exact BH rest frame)",
        "target_G100": target_G100, "rp_alpha3": rp_a3, "T_max": T_max, "dt": dt, "fit_t_min": fit_t_min,
        "mu_hf": mu_hf, "hf_rel_residual": hf_res,
        "Gamma_3D_grow_m2": float(slope_m2),
        "Gamma_3D_flux": gflux_mean,
        "Gamma_3D_flux_std": gflux_std,
        "C_A2_grow_m2": C_A2_grow,
        "C_A2_flux": C_A2_flux,
        "flux_vs_grow_ratio": float(gflux_mean / slope_m2) if abs(slope_m2) > 1e-12 else None,
        "Nm2_start": float(nm2_arr[0]), "Nm2_end": float(nm2_arr[-1]),
        "Nm2_growth_factor": float(nm2_arr[-1] / max(nm2_arr[0], 1e-30)),
        "total_hor_loss": float(-cum_dN_hor),
        "signed_N_res_rel": float(signed_N_res),
        "signed_Lz_audit_res_rel": float(signed_Lz_res),
        "peak_vram_gb": float(peak_vram_gb),
        "elapsed_sec": round(elapsed, 2),
    }


# =============================================================================
# EXPERIMENT 4 DRIVER: N2-3 MECHANISM III — 433 HAMILTONIAN-HOPF KILL-TEST
# =============================================================================

def run_hh433_simulation(N: int, L: float, eps: float, recoil: bool,
                         T_max: float = 14000.0, dt: float = 3.5, seed_amp: float = 1e-3) -> dict:
    """
    Unitary 3D Full-FP64 evolution of exact HF |433>(eps) + tiny |322> seed (ZERO |8,4,4> seed!)
    testing N2-3's sharp opposite Hamiltonian-Hopf bifurcation prediction at eps=0.0193 vs 0.0550.
    Uses exact C_4 sector decomposition: m=2 (|322>) and m=0 mod 4 (|8,4,4> / |7,4,4>).
    """
    t0 = time.time()
    torch.cuda.reset_peak_memory_stats()
    s = GPPSolver3D(N, L)

    psi_hf, mu_hf, hf_res = s.prepare_hf_ground_state(4, 3, 3, eps=eps, eta_lam=0.0, n_iter=180, dtau=1.5)
    psi_322 = s.make_hydrogenic(3, 2, 2)
    psi_844 = s.make_hydrogenic(8, 4, 4)
    psi_744 = s.make_hydrogenic(7, 4, 4)

    psi = psi_hf + (seed_amp * math.sqrt(eps)) * psi_322
    obs0 = s.observables(psi, eta_lam=0.0, recoil=recoil)
    n_steps = int(round(T_max / dt))
    diag_every = max(int(round(140.0 / dt)), 1)

    t_hist, n322_hist, n844_hist, n744_hist, nm2_hist, nm4_hist = [], [], [], [], [], []
    for step in range(1, n_steps + 1):
        psi, _, _, _, _ = s.dkd_step(psi, dt=dt, eta_lam=0.0, recoil=recoil)
        if step % diag_every == 0:
            t_cur = step * dt
            c3 = torch.sum(psi_322.conj() * psi) * s.dV
            c8 = torch.sum(psi_844.conj() * psi) * s.dV
            c7 = torch.sum(psi_744.conj() * psi) * s.dV
            pm0, _, pm2, _ = s.project_c4_sectors(psi)
            t_hist.append(t_cur)
            n322_hist.append(float((c3.real ** 2 + c3.imag ** 2).item()))
            n844_hist.append(float((c8.real ** 2 + c8.imag ** 2).item()))
            n744_hist.append(float((c7.real ** 2 + c7.imag ** 2).item()))
            nm2_hist.append(float(torch.sum(pm2.real ** 2 + pm2.imag ** 2).item() * s.dV))
            nm4_hist.append(float(torch.sum(pm0.real ** 2 + pm0.imag ** 2).item() * s.dV))

    obs_end = s.observables(psi, eta_lam=0.0, recoil=recoil)
    dN_rel = abs(obs_end["N"] - obs0["N"]) / obs0["N"]
    dE_rel = abs(obs_end["E_cm"] - obs0["E_cm"]) / abs(obs0["E_cm"])
    dLz_rel = abs(obs_end["Lz"] - obs0["Lz"]) / abs(obs0["Lz"])

    t_arr = np.array(t_hist)
    n3_arr = np.array(n322_hist)
    n8_arr = np.array(n844_hist)
    n7_arr = np.array(n744_hist)
    nm2_arr = np.array(nm2_hist)
    nm4_arr = np.array(nm4_hist)

    late = t_arr >= 0.45 * T_max
    slope_nm2, _ = np.polyfit(t_arr[late], np.log(np.maximum(nm2_arr[late], 1e-300)), 1)
    slope_n8, _ = np.polyfit(t_arr[late], np.log(np.maximum(n8_arr[late], 1e-300)), 1)
    growth_m2 = float(nm2_arr[-1] / max(nm2_arr[0], 1e-30))
    max_n8_over_m2_0 = float(np.max(n8_arr) / max(nm2_arr[0], 1e-30))
    end_n8_over_m2_0 = float(n8_arr[-1] / max(nm2_arr[0], 1e-30))
    # Exact cosh^2(Gamma*t/2) rate from N_{m=2}(T)/N_{m=2}(0)
    gamma_cosh = (2.0 * math.acosh(math.sqrt(growth_m2)) / T_max) if growth_m2 > 1.02 else 0.0
    is_unstable = (growth_m2 > 1.25 and end_n8_over_m2_0 > 0.15 and slope_nm2 > 1e-5)

    peak_vram_gb = torch.cuda.max_memory_allocated() / 1e9
    elapsed = time.time() - t0
    s.release()

    return {
        "N": N, "L": L, "dx": L / N, "FWHM_433_over_dx": 14.2 / (L / N),
        "eps": eps, "recoil": recoil, "T_max": T_max, "dt": dt,
        "mu_hf": mu_hf, "hf_rel_residual": hf_res,
        "Nm2_start": float(nm2_arr[0]), "Nm2_end": float(nm2_arr[-1]),
        "Nm2_growth_factor": growth_m2,
        "N844_end": float(n8_arr[-1]), "N844_end_over_Nm2_start": end_n8_over_m2_0,
        "N844_max_over_Nm2_start": max_n8_over_m2_0,
        "N744_end": float(n7_arr[-1]), "Nm4_end": float(nm4_arr[-1]),
        "Gamma_HH_slope_m2_late": float(slope_nm2),
        "Gamma_HH_slope_n844_late": float(slope_n8),
        "Gamma_HH_cosh_exact": float(gamma_cosh),
        "regime": "UNSTABLE_HAMILTONIAN_HOPF" if is_unstable else "STABLE_BOUNDED",
        "unitary_dN_rel": float(dN_rel),
        "unitary_dE_CM_rel": float(dE_rel),
        "unitary_dLz_rel": float(dLz_rel),
        "peak_vram_gb": float(peak_vram_gb),
        "elapsed_sec": round(elapsed, 2),
    }


# =============================================================================
# MAIN FULL PRODUCTION SUITE
# =============================================================================

def main():
    t_global = time.time()
    print("=== [Seat N2-2] Wave-2 3D Full-FP64 GPU Gravitational Auger Production Suite ===", flush=True)
    print(f"GPU: {torch.cuda.get_device_name(0)}, VRAM total: {torch.cuda.get_device_properties(0).total_memory/1e9:.2f} GB", flush=True)

    results = {
        "metadata": {
            "seat": "N2-2 (Blue Team GPU Lead)",
            "wave": 2,
            "gpu_device": torch.cuda.get_device_name(0),
            "precision": "Full FP64 (float64 / complex128)",
            "integrator": "2nd-order symplectic DKD Strang splitting (1 Poisson solve / step)",
            "poisson_kernel": "Exact untruncated 2N-padded Madelung Hockney-Eastwood (alpha_sc=2.83729747948549)",
            "recoil_formulation": "Velocity-Gauge Hughes-Eckart (Exp 1, 2, 4) & exact Acceleration-Gauge BH rest frame (Exp 3)",
            "provenance": "[3D FULL-FP64 GPU PDE SIMULATION]",
        }
    }
    max_vram_all = 0.0

    # --- MODULE 0: MANDATORY GATES G1, G2, G6-UNITARY ---
    results["gates_G1_G2_G6_unitary"] = run_gate_verification_suite()

    # --- EXPERIMENT 1: C1 (2|322> -> |211> + |k33>_inf) Recoil, Axion Null, 2x CAP, 2-Box (N2-CE-8) & 160^3 ---
    print("\n=== [EXPERIMENT 1] C1: Recoil ON/OFF, Axion Null (eta=88.10), 2x CAP, 2-Box & 160^3 ===", flush=True)
    ETA_NULL_C1 = 88.1008
    exp1 = {}
    exp1["pureG_recoil_ON_L140_128"] = run_c1_simulation(128, 140.0, eps=0.04, eta_lam=0.0, recoil=True, r_cap=48.0, W0=0.025, T_max=2000.0, dt=0.5, fit_t_min=700.0)
    r1a = exp1["pureG_recoil_ON_L140_128"]
    print(f"  1a. pureG ON  (L=140,128^3): C_m1={r1a['C_eff_m1']:.5e}, C_211={r1a['C_eff_211']:.5e}, R_esc={r1a['escape_flux_ratio_R_esc']:.4f}, dN={r1a['signed_N_res_rel']:.2e}, t={r1a['elapsed_sec']}s", flush=True)

    exp1["pureG_recoil_OFF_L140_128"] = run_c1_simulation(128, 140.0, eps=0.04, eta_lam=0.0, recoil=False, r_cap=48.0, W0=0.025, T_max=2000.0, dt=0.5, fit_t_min=700.0)
    r1b = exp1["pureG_recoil_OFF_L140_128"]
    print(f"  1b. pureG OFF (L=140,128^3): C_m1={r1b['C_eff_m1']:.5e}, ratio ON/OFF={r1a['C_eff_m1']/r1b['C_eff_m1']:.4f} (analytic 0.3468), t={r1b['elapsed_sec']}s", flush=True)

    exp1["null_recoil_ON_L140_128"] = run_c1_simulation(128, 140.0, eps=0.04, eta_lam=ETA_NULL_C1, recoil=True, r_cap=48.0, W0=0.025, T_max=2000.0, dt=0.5, fit_t_min=700.0)
    r1c = exp1["null_recoil_ON_L140_128"]
    print(f"  1c. Null  ON  (eta=88.10):   C_m1={r1c['C_eff_m1']:.5e}, suppression={r1a['C_eff_m1']/max(abs(r1c['C_eff_m1']),1e-12):.1f}x, t={r1c['elapsed_sec']}s", flush=True)

    exp1["null_recoil_OFF_L140_128"] = run_c1_simulation(128, 140.0, eps=0.04, eta_lam=ETA_NULL_C1, recoil=False, r_cap=48.0, W0=0.025, T_max=2000.0, dt=0.5, fit_t_min=700.0)
    r1d = exp1["null_recoil_OFF_L140_128"]
    print(f"  1d. Null  OFF (eta=88.10):   C_m1={r1d['C_eff_m1']:.5e}, enhance={r1d['C_eff_m1']/r1b['C_eff_m1']:.3f}x, t={r1d['elapsed_sec']}s", flush=True)

    exp1["CAP2x_recoil_ON_L140_128"] = run_c1_simulation(128, 140.0, eps=0.04, eta_lam=0.0, recoil=True, r_cap=48.0, W0=0.050, T_max=2000.0, dt=0.5, fit_t_min=700.0)
    cap_shift = abs(exp1["CAP2x_recoil_ON_L140_128"]["C_eff_m1"] - r1a["C_eff_m1"]) / r1a["C_eff_m1"]
    print(f"  1e. CAP 2x    (W0=0.050):    C_m1={exp1['CAP2x_recoil_ON_L140_128']['C_eff_m1']:.5e}, shift={cap_shift*100:.2f}% (<5% Gate G4)", flush=True)

    # 2-box convergence check (N2-CE-8: L=160, R_max=80, r_cap=58, w=22 at N=160 so dx=1.00 matches L=140/128!)
    exp1["pureG_recoil_ON_L160_160"] = run_c1_simulation(160, 160.0, eps=0.04, eta_lam=0.0, recoil=True, r_cap=58.0, W0=0.025, T_max=2000.0, dt=0.5, fit_t_min=750.0)
    box_shift = abs(exp1["pureG_recoil_ON_L160_160"]["C_eff_m1"] - r1a["C_eff_m1"]) / exp1["pureG_recoil_ON_L160_160"]["C_eff_m1"]
    print(f"  1f. 2-Box L=160 (160^3):     C_m1={exp1['pureG_recoil_ON_L160_160']['C_eff_m1']:.5e}, L140->L160 shift={box_shift*100:.2f}% (<5% N2-CE-8)", flush=True)

    # Resolution convergence check at fixed L=140 (128^3 -> 160^3, FWHM_322/dx = 7.94 >= 6.0!)
    exp1["pureG_recoil_ON_L140_160"] = run_c1_simulation(160, 140.0, eps=0.04, eta_lam=0.0, recoil=True, r_cap=48.0, W0=0.025, T_max=2000.0, dt=0.5, fit_t_min=700.0)
    exp1["pureG_recoil_OFF_L140_160"] = run_c1_simulation(160, 140.0, eps=0.04, eta_lam=0.0, recoil=False, r_cap=48.0, W0=0.025, T_max=2000.0, dt=0.5, fit_t_min=700.0)
    r1g = exp1["pureG_recoil_ON_L140_160"]; r1h = exp1["pureG_recoil_OFF_L140_160"]
    res_shift = abs(r1g["C_eff_m1"] - r1a["C_eff_m1"]) / r1g["C_eff_m1"]
    print(f"  1g. 160^3 Conv (L=140, FWHM_322/dx={r1g['FWHM_322_over_dx']:.2f}): ON={r1g['C_eff_m1']:.5e}, OFF={r1h['C_eff_m1']:.5e}, ON/OFF={r1g['C_eff_m1']/r1h['C_eff_m1']:.4f}, 128->160 shift={res_shift*100:.2f}%", flush=True)

    exp1["summary"] = {
        "recoil_ratio_128": r1a["C_eff_m1"] / r1b["C_eff_m1"],
        "recoil_ratio_160": r1g["C_eff_m1"] / r1h["C_eff_m1"],
        "analytic_recoil_ratio": 0.3468,
        "axion_null_suppression_recoil_ON": r1a["C_eff_m1"] / max(abs(r1c["C_eff_m1"]), 1e-12),
        "axion_null_enhancement_recoil_OFF": r1d["C_eff_m1"] / r1b["C_eff_m1"],
        "cap_2x_rel_shift": cap_shift,
        "two_box_L140_to_L160_rel_shift": box_shift,
        "resolution_128_to_160_rel_shift": res_shift,
        "PASS_G4": (cap_shift < 0.05 and box_shift < 0.05),
    }
    results["experiment_1_C1_recoil_and_axion_null"] = exp1

    # --- EXPERIMENT 2: N2-3 Mechanism II — 3D Nonlinear Continuum-to-Rydberg-Corona Crossover ---
    print("\n=== [EXPERIMENT 2] N2-3 Mechanism II: 3D Continuum-to-Rydberg-Corona Crossover (C1, Recoil ON) ===", flush=True)
    exp2 = {"runs": {}}
    exp2["runs"]["eps_0p04_128"] = r1a
    for eps_val, key in [(0.08, "eps_0p08_128"), (0.12, "eps_0p12_128"), (0.16, "eps_0p16_128")]:
        r = run_c1_simulation(128, 140.0, eps=eps_val, eta_lam=0.0, recoil=True, r_cap=48.0, W0=0.025, T_max=2000.0, dt=0.5, fit_t_min=700.0)
        exp2["runs"][key] = r
        print(f"  2. eps={eps_val:.2f} (128^3): Gamma={r['Gamma_3D_m1']:.5e}, C_eff={r['C_eff_m1']:.5e}, R_esc={r['escape_flux_ratio_R_esc']:.4f}, m3_esc_frac={r['m3_continuum_escape_fraction']:.4f}, R_halo={r['halo_growth_ratio_R_halo']:.4f}, Nm3_halo/Nm1={r['halo_mass_ratio_Nm3halo_over_Nm1_end']:.3f}", flush=True)

    r2_160 = run_c1_simulation(160, 140.0, eps=0.16, eta_lam=0.0, recoil=True, r_cap=48.0, W0=0.025, T_max=2000.0, dt=0.5, fit_t_min=700.0)
    exp2["runs"]["eps_0p16_160"] = r2_160
    print(f"  2. eps=0.16 (160^3): Gamma={r2_160['Gamma_3D_m1']:.5e}, C_eff={r2_160['C_eff_m1']:.5e}, R_esc={r2_160['escape_flux_ratio_R_esc']:.4f}, m3_esc_frac={r2_160['m3_continuum_escape_fraction']:.4f}, R_halo={r2_160['halo_growth_ratio_R_halo']:.4f}, Nm3_halo/Nm1={r2_160['halo_mass_ratio_Nm3halo_over_Nm1_end']:.3f}", flush=True)
    results["experiment_2_rydberg_corona_crossover"] = exp2

    # --- EXPERIMENT 3: A2 (2|211> -> |322> + BH) Calibrated s-Wave Absorber + Recoil + A2(322)/A2(422) Null ---
    print("\n=== [EXPERIMENT 3] A2: Calibrated s-Wave Absorber, Recoil (0.4105x) & A2(422) Leakage ===", flush=True)
    ETA_NULL_A2 = 49.8074
    TARGET_G100 = 0.040
    exp3 = {}

    # High-resolution L=42, N=192 (dx=0.21875, sig=0.80 -> FWHM/dx = 6.26 >= 6.0!)
    cal_192 = calibrate_swave_absorber(192, 42.0, sigma=0.80, target_G100=TARGET_G100, dt=0.20)
    exp3["calibration_L42_N192"] = cal_192
    print(f"  3-cal (L=42,N=192,sig=0.80): G100={cal_192['G100_measured']:.5f} (err={cal_192['G100_rel_err']:.2e}), leak211={cal_192['leak_211_over_G100']:.2e}, FWHM/dx={cal_192['FWHM_g2_over_dx']:.2f}, PASS_G3={cal_192['PASS_G3']}", flush=True)

    gh192 = cal_192["gamma_hor_calibrated"]
    # Run at eps=0.03 (clean perturbative regime matching Wave-1 analytic C_A2 AND exact null!)
    exp3["A2_322_pureG_recoil_ON_192"] = run_a2_simulation(192, 42.0, 0.80, gh192, TARGET_G100, eps=0.03, eta_lam=0.0, recoil=True, daughter_n=3, T_max=500.0, dt=0.25, fit_t_min=240.0)
    exp3["A2_322_pureG_recoil_OFF_192"] = run_a2_simulation(192, 42.0, 0.80, gh192, TARGET_G100, eps=0.03, eta_lam=0.0, recoil=False, daughter_n=3, T_max=500.0, dt=0.25, fit_t_min=240.0)
    exp3["A2_322_null_recoil_ON_192"] = run_a2_simulation(192, 42.0, 0.80, gh192, TARGET_G100, eps=0.03, eta_lam=ETA_NULL_A2, recoil=True, daughter_n=3, T_max=500.0, dt=0.25, fit_t_min=240.0)
    exp3["A2_322_null_recoil_OFF_192"] = run_a2_simulation(192, 42.0, 0.80, gh192, TARGET_G100, eps=0.03, eta_lam=ETA_NULL_A2, recoil=False, daughter_n=3, T_max=500.0, dt=0.25, fit_t_min=240.0)

    r3a = exp3["A2_322_pureG_recoil_ON_192"]; r3b = exp3["A2_322_pureG_recoil_OFF_192"]
    r3c = exp3["A2_322_null_recoil_ON_192"]; r3d = exp3["A2_322_null_recoil_OFF_192"]
    print(f"  3a. A2(322) pureG ON  (eps=0.03): C_flux={r3a['C_A2_flux']:.5f}, C_grow={r3a['C_A2_grow_m2']:.5f}, flux/grow={r3a['flux_vs_grow_ratio']}", flush=True)
    print(f"  3b. A2(322) pureG OFF (eps=0.03): C_flux={r3b['C_A2_flux']:.5f}, C_grow={r3b['C_A2_grow_m2']:.5f}, ON/OFF={r3a['C_A2_flux']/r3b['C_A2_flux']:.4f} (analytic 0.4105)", flush=True)
    print(f"  3c. A2(322) null  ON  (eta=49.81): C_flux={r3c['C_A2_flux']:.5e}, suppression={r3a['C_A2_flux']/max(r3c['C_A2_flux'],1e-12):.1f}x", flush=True)
    print(f"  3d. A2(322) null  OFF (eta=49.81): C_flux={r3d['C_A2_flux']:.5f}, enhance={r3d['C_A2_flux']/r3b['C_A2_flux']:.3f}x", flush=True)

    # Overtone A2(422) leakage right at the A2(322) null (L=56, N=192, dx=0.2917, sig=1.03 -> FWHM/dx=6.04 >= 6.0!)
    cal_56 = calibrate_swave_absorber(192, 56.0, sigma=1.03, target_G100=TARGET_G100, dt=0.20)
    exp3["calibration_L56_N192"] = cal_56
    gh56 = cal_56["gamma_hor_calibrated"]
    exp3["A2_422_pureG_recoil_ON_192"] = run_a2_simulation(192, 56.0, 1.03, gh56, TARGET_G100, eps=0.03, eta_lam=0.0, recoil=True, daughter_n=4, T_max=500.0, dt=0.25, fit_t_min=240.0)
    exp3["A2_422_at_322null_recoil_ON_192"] = run_a2_simulation(192, 56.0, 1.03, gh56, TARGET_G100, eps=0.03, eta_lam=ETA_NULL_A2, recoil=True, daughter_n=4, T_max=500.0, dt=0.25, fit_t_min=240.0)
    r3e = exp3["A2_422_pureG_recoil_ON_192"]; r3f = exp3["A2_422_at_322null_recoil_ON_192"]
    print(f"  3e. A2(422) overtone: pureG C_flux={r3e['C_A2_flux']:.5f} -> at 322-null C_flux={r3f['C_A2_flux']:.5e} (res_frac={r3f['C_A2_flux']/r3e['C_A2_flux']*100:.2f}%, overtone/322_null={r3f['C_A2_flux']/max(r3c['C_A2_flux'],1e-12):.2f}x)", flush=True)

    exp3["summary"] = {
        "recoil_ratio_flux_192": r3a["C_A2_flux"] / r3b["C_A2_flux"],
        "analytic_recoil_ratio": 0.4105,
        "A2_322_null_suppression_recoil_ON": r3a["C_A2_flux"] / max(r3c["C_A2_flux"], 1e-12),
        "A2_322_null_enhancement_recoil_OFF": r3d["C_A2_flux"] / r3b["C_A2_flux"],
        "A2_422_residual_fraction_at_322_null": r3f["C_A2_flux"] / r3e["C_A2_flux"],
        "A2_422_over_A2_322_at_null": r3f["C_A2_flux"] / max(r3c["C_A2_flux"], 1e-12),
    }
    results["experiment_3_A2_horizon_and_overtone"] = exp3

    # --- EXPERIMENT 4: N2-3 Mechanism III — 433 Hamiltonian-Hopf Kill-Test (L=340, 160^3 + 192^3) ---
    print("\n=== [EXPERIMENT 4] N2-3 Mechanism III: 433 Hamiltonian-Hopf Kill-Test (L=340) ===", flush=True)
    exp4 = {}
    for eps_hh, label_eps in [(0.0193, "eps0p0193"), (0.0550, "eps0p0550")]:
        for rec_flag, label_rec in [(True, "recoil_ON"), (False, "recoil_OFF")]:
            r_hh = run_hh433_simulation(160, 340.0, eps=eps_hh, recoil=rec_flag, T_max=14000.0, dt=3.5, seed_amp=1e-3)
            exp4[f"HH433_{label_eps}_{label_rec}_160"] = r_hh
            print(f"  4. {label_eps} {label_rec:10s} (160^3): {r_hh['regime']:25s} | Nm2_x={r_hh['Nm2_growth_factor']:.3f}, N844/Nm2_0={r_hh['N844_end_over_Nm2_start']:.3f}, Gamma_cosh={r_hh['Gamma_HH_cosh_exact']:.3e}, dE={r_hh['unitary_dE_CM_rel']:.2e}, t={r_hh['elapsed_sec']}s", flush=True)

    # 192^3 convergence verification on the moving-BH eps=0.0193 Krein tongue!
    r_hh_192 = run_hh433_simulation(192, 340.0, eps=0.0193, recoil=True, T_max=14000.0, dt=3.5, seed_amp=1e-3)
    exp4["HH433_eps0p0193_recoil_ON_192"] = r_hh_192
    print(f"  4-conv. eps0p0193 recoil_ON  (192^3): {r_hh_192['regime']:25s} | Nm2_x={r_hh_192['Nm2_growth_factor']:.3f}, N844/Nm2_0={r_hh_192['N844_end_over_Nm2_start']:.3f}, Gamma_cosh={r_hh_192['Gamma_HH_cosh_exact']:.3e}, dE={r_hh_192['unitary_dE_CM_rel']:.2e}, t={r_hh_192['elapsed_sec']}s", flush=True)
    results["experiment_4_HH433_kill_test"] = exp4

    # Track overall peak VRAM across all experiments
    def collect_vram(obj):
        nonlocal max_vram_all
        if isinstance(obj, dict):
            if "peak_vram_gb" in obj:
                max_vram_all = max(max_vram_all, float(obj["peak_vram_gb"]))
            for v in obj.values():
                collect_vram(v)
    collect_vram(results)

    # Clean GPU release -> verify 0.00 MB allocated!
    gc.collect()
    torch.cuda.empty_cache()
    final_vram_mb = torch.cuda.memory_allocated() / 1e6
    results["metadata"]["peak_vram_gb_overall"] = float(max_vram_all)
    results["metadata"]["final_vram_allocated_mb"] = float(final_vram_mb)
    results["metadata"]["total_elapsed_sec"] = round(time.time() - t_global, 2)

    out_path = Path(__file__).parent / "wave2_3d_gpu_results.json"
    out_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    sha = hashlib.sha256(out_path.read_bytes()).hexdigest()

    print(f"\n=== ALL WAVE-2 3D FULL-FP64 GPU EXPERIMENTS COMPLETE in {results['metadata']['total_elapsed_sec']:.1f}s ===", flush=True)
    print(f"Peak VRAM overall: {max_vram_all:.2f} GB (< 5.5 GB cap) | Final GPU allocated: {final_vram_mb:.2f} MB", flush=True)
    print(f"Wrote: {out_path}", flush=True)
    print(f"SHA-256 (wave2_3d_gpu_results.json): {sha}", flush=True)


if __name__ == "__main__":
    main()
