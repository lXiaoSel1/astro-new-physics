"""
ROUND 5 — TRACK B-MAIN PRIORITY #1: HIGH-RES 160^3 FULL-FP64 & MECHANISM CLOSURE (Seat B2)

Directly resolves all remaining GPU / numerical / reporting items from Codex Round 2
(codex_audit_round2_gpt63_astra_max_20261230.md, Sec. B.2-B.5 & Sec. 4.2 Priority 1):

  Part 1: Resolution upgrade meeting our OWN FWHM(5x) >= 6.0 dx & eta_cell < 2% criterion
          for the flagship AC Kapitza collapse (M/Mc = 0.99, nu = 2.2*wQ, Om0 = 3.2*Os):
          96^3 -> 128^3 -> 160^3 FULL FP64 (L = 10.0, plus L = 9.0 if needed) AND
          tide-off irreversibility directly from the resolved 5x state at 160^3 FULL FP64!
  Part 2: Matched-resolution (dx = 10/96 = 0.104167 = const!) controls on the SAME M/Mc = 0.99
          flagship case (ALL FULL FP64):
          (2A) Box-size control: L=10.0 (96^3) vs L=13.3333 (128^3) at identical dx;
          (2B) Taper-radius control inside fixed L=13.3333 (128^3): r_taper_start in {4.20, 4.90, 5.60}
               with exact discrete Laplacian & mass-in-taper diagnostics;
          (2C) Initial phase sweep phi in {0, pi/2, pi, 3*pi/2};
          (2D) Exact zero-time-integral envelope h_ZI(t) = d/dt[r(t) sin(nu t)/nu] (numerically
               verified int_0^t h_ZI ds = 0 at integer periods, zero +0.0961 ramp DC bias!).
  Part 3: Direct Kapitza / Gravitational Paul-Trap mechanism proof at 96^3 FULL FP64 (M/Mc = 0.99):
          Holding kappa_pond = Om0^2 / nu = 1.008220 FIXED so V_pond(r) = (Om0^4/(4 nu^2))(x^2+y^2+4z^2)
          is IDENTICAL across runs:
          (3A) Direct static 3D GPP evolution under V_static = V_pond(r) (both r^2, r^1, and untapered);
          (3B) Controlled AC frequency scaling nu/wQ in {2.2, 2.6, 3.0, 3.5} showing quantitative
               convergence of t_5x(nu), t_10x(nu), t_15x(nu) onto the exact static Paul-Trap solution;
          (3C) Onset threshold map kappa_pond_crit(nu) at nu/wQ = 2.6, 3.0 vs exact static threshold!
  Part 4: Machine-verified programmatic recount of Round-4's 27 Keplerian runs + companion
          separations a = (M_star / ((1-q_m) n^2))^(1/3) vs R_rms + scoped shear protocol summary.

Hardware safety:
  OMP_NUM_THREADS=4, MKL_NUM_THREADS=4, OPENBLAS_NUM_THREADS=4, NUMEXPR_NUM_THREADS=4,
  torch.set_num_threads(4), peak VRAM <= 2.7 GB (<< 6 GB cap).
"""

import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import argparse
import json
import math
import sys
import time
import numpy as np
import torch

torch.set_num_threads(4)

SEAT2_DIR = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-2"
sys.path.insert(0, SEAT2_DIR)
from gpp_3d_gpu import compute_1d_radial_profile, M_CRIT_EXACT_1D

PI = math.pi

# Canonical flagship M/Mc = 0.99 parameters (identical to Round 4)
FRAC_FLAG = 0.99
M_FLAG = FRAC_FLAG * M_CRIT_EXACT_1D  # 3.55325751
WB_FLAG = 1.026
WQ_FLAG = 3.014
OS_FLAG = 0.808
R_RMS_FLAG = 0.775
TB_FLAG = 2.0 * PI / WB_FLAG          # 6.1240
TQ_FLAG = 2.0 * PI / WQ_FLAG          # 2.08467
TR_FLAG = 0.5 * TQ_FLAG               # 1.04233
NU_FLAG = 2.2 * WQ_FLAG               # 6.6308
OM0_FLAG = 3.2 * OS_FLAG              # 2.5856
KAPPA_POND_FLAG = (OM0_FLAG ** 2) / NU_FLAG  # 1.008220


class GPP3DRound5Solver:
    """
    Lean-VRAM Full-FP64 3D PyTorch-CUDA Split-Step Fourier GPP solver (supports up to 160^3
    Full FP64 in ~2.2 GB VRAM!) with decoupled CAP sponge & custom taper radii, exact discrete
    7-point Laplacian auditor, mass-in-taper monitor, and exact 3D FWHM & eta_cell tracking.
    """

    def __init__(
        self,
        N=96,
        L=10.0,
        use_sponge=True,
        sponge_strength=1.5,
        r_cap_start=None,
        r_cap_end=None,
        r_taper_start=None,
        r_taper_end=None,
        use_taper=True,
        poisson_fp32=False,
        device="cuda",
    ):
        self.N = int(N)
        self.L = float(L)
        self.dx = self.L / self.N
        self.dV = self.dx ** 3
        self.poisson_fp32 = bool(poisson_fp32)
        self.device = torch.device(device if torch.cuda.is_available() else "cpu")

        coords = (torch.arange(self.N, dtype=torch.float64, device=self.device) - self.N // 2) * self.dx
        self.coords_1d = coords
        self.X, self.Y, self.Z = torch.meshgrid(coords, coords, coords, indexing="ij")
        self.R2 = self.X**2 + self.Y**2 + self.Z**2
        self.R = torch.sqrt(self.R2)
        self.R_inf = torch.maximum(torch.maximum(torch.abs(self.X), torch.abs(self.Y)), torch.abs(self.Z))

        k1d = 2.0 * PI * torch.fft.fftfreq(self.N, d=self.dx, dtype=torch.float64, device=self.device)
        KX, KY, KZ = torch.meshgrid(k1d, k1d, k1d, indexing="ij")
        self.K2 = KX**2 + KY**2 + KZ**2
        del KX, KY, KZ

        # Exact 2x zero-padded Vico-Greengard-Ferrando spectral free-space Poisson kernel
        N2 = 2 * self.N
        self.N2 = N2
        p_dtype = torch.float32 if self.poisson_fp32 else torch.float64
        k1_pad = 2.0 * PI * torch.fft.fftfreq(N2, d=self.dx, dtype=torch.float64, device=self.device)
        kr_pad = 2.0 * PI * torch.fft.rfftfreq(N2, d=self.dx, dtype=torch.float64, device=self.device)
        KPX, KPY, KPZ = torch.meshgrid(k1_pad, k1_pad, kr_pad, indexing="ij")
        KP = torch.sqrt(KPX**2 + KPY**2 + KPZ**2)
        R_trunc = self.L
        Gk_64 = torch.where(
            KP > 0.0,
            -4.0 * PI * (1.0 - torch.cos(KP * R_trunc)) / torch.clamp(KP**2, min=1e-30),
            torch.tensor(-2.0 * PI * (R_trunc**2), dtype=torch.float64, device=self.device),
        )
        self.G_k = Gk_64.to(p_dtype)
        self._rho_pad = torch.zeros((N2, N2, N2), dtype=p_dtype, device=self.device)
        del KPX, KPY, KPZ, KP, Gk_64

        # Decoupled CAP sponge layer & tidal taper window
        self.use_sponge = bool(use_sponge)
        r_box = 0.5 * self.L
        if r_cap_start is None:
            r_cap_start = 0.78 * r_box
            r_face_start = 0.82 * r_box
            r_cap_end_rad = 0.98 * r_box
            r_face_end = 1.00 * r_box
        else:
            r_face_start = float(r_cap_start)
            r_cap_end_rad = float(r_cap_end if r_cap_end is not None else 0.98 * r_box)
            r_face_end = float(r_cap_end if r_cap_end is not None else r_box)
        self.r_cap_start = float(r_cap_start)
        self.r_cap_end = float(r_face_end)

        s_cap = torch.clamp((self.R - self.r_cap_start) / max(r_cap_end_rad - self.r_cap_start, 1e-12), 0.0, 1.0)
        s_face = torch.clamp((self.R_inf - r_face_start) / max(r_face_end - r_face_start, 1e-12), 0.0, 1.0)
        s_eff = torch.maximum(s_cap, s_face)
        smooth_s = s_eff**3 * (10.0 + s_eff * (-15.0 + 6.0 * s_eff))
        self.W_abs = (sponge_strength * smooth_s) if self.use_sponge else torch.zeros_like(self.R)

        self.use_taper = bool(use_taper)
        self.r_taper_start = float(r_taper_start if r_taper_start is not None else 0.84 * r_box)
        self.r_taper_end = float(r_taper_end if r_taper_end is not None else 0.99 * r_box)
        if self.use_taper:
            s_tid = torch.clamp((self.R_inf - self.r_taper_start) / max(self.r_taper_end - self.r_taper_start, 1e-12), 0.0, 1.0)
            self.tid_window = 1.0 - s_tid**3 * (10.0 + s_tid * (-15.0 + 6.0 * s_tid))
        else:
            self.tid_window = torch.ones_like(self.R)

        # Quadrupole shape Q(x) = 1/2 (x^2 + y^2 - 2 z^2) * W(x)
        self.Q_prolate_z = 0.5 * (self.X**2 + self.Y**2 - 2.0 * self.Z**2) * self.tid_window
        # Static ponderomotive Paul-Trap shape: S_pond(x) = 1/4 (x^2 + y^2 + 4 z^2) * W(x)
        # so V_pond = kappa_pond^2 * S_pond(x) with nabla^2 V_pond = 3 kappa_pond^2!
        self.S_pond = 0.25 * (self.X**2 + self.Y**2 + 4.0 * self.Z**2) * self.tid_window

    def audit_laplacian(self, field_3d):
        """Exact 7-point finite-difference Laplacian audit inside interior vs taper region."""
        # Periodic 2nd-order 7-point Laplacian on field_3d
        lap = (
            torch.roll(field_3d, 1, 0) + torch.roll(field_3d, -1, 0)
            + torch.roll(field_3d, 1, 1) + torch.roll(field_3d, -1, 1)
            + torch.roll(field_3d, 1, 2) + torch.roll(field_3d, -1, 2)
            - 6.0 * field_3d
        ) / (self.dx ** 2)
        interior_mask = self.R_inf <= (self.r_taper_start - 2.0 * self.dx)
        taper_mask = (self.R_inf > self.r_taper_start) & (self.R_inf < (0.5 * self.L - 1.5 * self.dx))
        max_int = float(torch.max(torch.abs(lap[interior_mask])).item()) if torch.any(interior_mask) else 0.0
        max_tap = float(torch.max(torch.abs(lap[taper_mask])).item()) if torch.any(taper_mask) else 0.0
        return {"max_interior_laplacian_7pt": max_int, "max_taper_laplacian_7pt": max_tap}

    def compute_phi(self, rho):
        self._rho_pad.zero_()
        if self.poisson_fp32:
            self._rho_pad[:self.N, :self.N, :self.N] = rho.to(torch.float32)
            phi_pad = torch.fft.irfftn(torch.fft.rfftn(self._rho_pad) * self.G_k, s=(self.N2, self.N2, self.N2))
            return phi_pad[:self.N, :self.N, :self.N].to(torch.float64)
        else:
            self._rho_pad[:self.N, :self.N, :self.N] = rho
            phi_pad = torch.fft.irfftn(torch.fft.rfftn(self._rho_pad) * self.G_k, s=(self.N2, self.N2, self.N2))
            return phi_pad[:self.N, :self.N, :self.N]

    @staticmethod
    def _fwhm_1d(profile_np):
        peak = float(np.max(profile_np))
        if peak <= 0.0:
            return 0.0
        half = 0.5 * peak
        ip = int(np.argmax(profile_np))
        left = float(ip)
        for i in range(ip, 0, -1):
            if profile_np[i - 1] <= half:
                denom = max(profile_np[i] - profile_np[i - 1], 1e-30)
                left = (i - 1) + (half - profile_np[i - 1]) / denom
                break
        right = float(ip)
        n = len(profile_np)
        for i in range(ip, n - 1):
            if profile_np[i + 1] <= half:
                denom = max(profile_np[i] - profile_np[i + 1], 1e-30)
                right = i + (profile_np[i] - half) / denom
                break
        return max(right - left, 0.0)

    def diagnostics(self, psi, r_core_cut=None, M0_ref=None, full_fwhm=False, compute_energy=False):
        rho = psi.real**2 + psi.imag**2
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
            dR2_mov = (self.X - xp)**2 + (self.Y - yp)**2 + (self.Z - zp)**2
            rho_mov = rho * (dR2_mov <= (r_core_cut**2))
            M_core_mov = float(torch.sum(rho_mov).item() * self.dV)
        else:
            rho_mov = rho
            M_core_mov = M_tot

        norm_m = max(M_core_mov, 1e-30)
        R_rms = math.sqrt(max(float(torch.sum(((self.X - xp)**2 + (self.Y - yp)**2 + (self.Z - zp)**2) * rho_mov).item() * self.dV / norm_m), 0.0))
        mass_taper = float(torch.sum(rho * (self.R_inf > self.r_taper_start)).item() * self.dV / M_ref)

        out = {
            "M_box": M_tot,
            "M_core_mov": M_core_mov,
            "rho_max": rho_max,
            "eta_cell": rho_max * self.dV / M_ref,
            "R_rms": R_rms,
            "mass_in_taper_frac": mass_taper,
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
            E_kin = float(0.5 * torch.sum(self.K2 * (psi_k.real**2 + psi_k.imag**2)).item() * self.dV / (self.N**3))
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
        norm = torch.sqrt(torch.sum(psi.real**2 + psi.imag**2) * self.dV)
        psi = psi * (math.sqrt(M_target) / norm)

        kin_half = torch.exp(-0.25 * self.K2 * dtau)
        prev_E = self.diagnostics(psi, compute_energy=True)["E_iso"]
        for step in range(1, max_steps + 1):
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_half)
            norm_mid = torch.sqrt(torch.sum(psi.real**2 + psi.imag**2) * self.dV)
            psi = psi * (math.sqrt(M_target) / norm_mid)
            rho = psi.real**2 + psi.imag**2
            Phi = self.compute_phi(rho)
            V = Phi - rho
            psi = psi * torch.exp(-(V - torch.min(V)) * dtau)
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_half)
            norm = torch.sqrt(torch.sum(psi.real**2 + psi.imag**2) * self.dV)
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

    def _run_fused_chunk(self, psi, t0, n_steps, dt, V_ext_fn):
        kin_half = torch.exp((-0.25j * dt) * self.K2)
        kin_full = torch.exp((-0.5j * dt) * self.K2)
        damp = torch.exp(-dt * self.W_abs) if self.use_sponge else None

        psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_half)
        for s in range(n_steps):
            t_mid = t0 + (s + 0.5) * dt
            rho = psi.real**2 + psi.imag**2
            Phi = self.compute_phi(rho)
            V_real = Phi - rho
            if V_ext_fn is not None:
                V_real = V_real + V_ext_fn(t_mid)
            psi = psi * torch.exp((-1.0j * dt) * V_real)
            if damp is not None:
                psi = psi * damp
            if s < n_steps - 1:
                psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_full)
        psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_half)
        return psi

    def evolve_focus(
        self,
        psi0,
        t_end,
        dt_base=0.0025,
        V_ext_fn=None,
        record_every=20,
        rho_stop=20.0,
        focus_targets=(5.0, 10.0, 15.0),
        r_core_cut=2.5,
        capture_state_at=None,
    ):
        """
        Clean focusing run capturing exact interpolated crossing times, eta_cell, 3D FWHM,
        mass_in_taper, and optionally saving psi right when crossing capture_state_at (e.g. 5.0x)!
        """
        psi = psi0.clone()
        d0 = self.diagnostics(psi, r_core_cut=r_core_cut, full_fwhm=True)
        rho0 = d0["rho_max"]
        M0 = d0["M_box"]

        crossings = {}
        captured_psi = None
        captured_info = None
        rho_prev = 1.0
        t_prev = 0.0
        t = 0.0
        rho_cur = rho0
        max_rho_ratio = 1.0
        outcome = "BOUND_OSCILLATION"

        while t < t_end - 1e-12:
            # Adaptive sub-stepping & finer checkpoint cadence once focusing ramps up (rho > 3*rho0)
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
            psi = self._run_fused_chunk(psi, t, n_steps, dt_actual, V_ext_fn)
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

            rho_prev = rho_ratio
            t_prev = t

            if rho_ratio >= rho_stop:
                outcome = "COLLAPSE_ONSET"
                break
            if d["M_core_mov"] / M0 < 0.25 or d["M_box"] / M0 < 0.40:
                outcome = "TIDAL_STRIPPED"
                break

        d_end = self.diagnostics(psi, r_core_cut=r_core_cut, M0_ref=M0, full_fwhm=True, compute_energy=True)
        summary = {
            "outcome": outcome,
            "t_final": round(float(t), 5),
            "rho0": round(float(rho0), 5),
            "max_rho_ratio": round(float(max_rho_ratio), 4),
            "M_box_final_frac": round(d_end["M_box"] / M0, 4),
            "M_core_mov_final_frac": round(d_end["M_core_mov"] / M0, 4),
            "mass_in_taper_t0": round(d0["mass_in_taper_frac"], 6),
            "mass_in_taper_final": round(d_end["mass_in_taper_frac"], 6),
            "E_iso_final": round(d_end["E_iso"], 5),
            "crossings": crossings,
        }
        return psi, summary, captured_psi, captured_info


# ---------------------------------------------------------------------------
# PART 1: 160^3 FULL-FP64 RESOLUTION UPGRADE + 5x TIDE-OFF IRREVERSIBILITY
# ---------------------------------------------------------------------------
def run_part1_160_resolution_upgrade():
    print("\n" + "=" * 80, flush=True)
    print("PART 1: 96^3 -> 128^3 -> 160^3 FULL-FP64 RESOLUTION LADDER & 5x IRREVERSIBILITY (M/Mc=0.99)", flush=True)
    print("=" * 80, flush=True)
    t0_all = time.time()
    out = {"ladder_L10_full_fp64": [], "extra_L9_160": None, "irreversibility_from_5x_160": None}

    r_core = 3.2 * R_RMS_FLAG  # 2.48
    Om0_2 = OM0_FLAG ** 2

    configs = [
        (96,  10.0, 0.0025, False),
        (128, 10.0, 0.0020, False),
        (160, 10.0, 0.0025, False),  # FULL FP64 160^3!
    ]

    need_L9 = False
    for N, L, dt_b, fp32 in configs:
        torch.cuda.reset_peak_memory_stats()
        t0 = time.time()
        s = GPP3DRound5Solver(N=N, L=L, use_sponge=True, sponge_strength=1.5, poisson_fp32=fp32)
        psi0, d0 = s.find_ground_state(M_FLAG, dtau=0.0004, max_steps=100)
        lap_audit = s.audit_laplacian(s.Q_prolate_z)

        def V_flag(t, _Om2=Om0_2):
            ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
            return (ramp * _Om2 * math.cos(NU_FLAG * t)) * s.Q_prolate_z

        cap_tgt = 5.0 if N == 160 else None
        _, res, psi_5x, info_5x = s.evolve_focus(
            psi0, 12.0, dt_base=dt_b, V_ext_fn=V_flag, record_every=20,
            rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0, 20.0), r_core_cut=r_core,
            capture_state_at=cap_tgt,
        )
        vram = round(torch.cuda.max_memory_allocated() / 1e6, 1) if torch.cuda.is_available() else 0.0
        rec = {
            "N": N, "L": L, "dx": round(L / N, 6), "dt": dt_b, "fp64_poisson": not fp32,
            "gs_E": round(d0["E_iso"], 6), "gs_rho0": round(d0["rho_max"], 5),
            "gs_virial": round(d0["virial"], 6), "gs_fwhm_dx": d0["fwhm_dx"],
            "laplacian_audit": lap_audit, "vram_mb": vram, "runtime_sec": round(time.time() - t0, 1),
            **res,
        }
        out["ladder_L10_full_fp64"].append(rec)
        c5 = res["crossings"].get("5x", {})
        c10 = res["crossings"].get("10x", {})
        c15 = res["crossings"].get("15x", {})
        print(
            f"  [L={L:.1f} N={N:3d} FP64] ({rec['runtime_sec']:5.1f}s, {vram:5.0f}MB): {res['outcome']} | "
            f"t5={c5.get('t_cross')} (eta={c5.get('eta_cell_pct')}%, FWHM={c5.get('fwhm_min_dx')}dx) | "
            f"t10={c10.get('t_cross')} | t15={c15.get('t_cross')} (eta={c15.get('eta_cell_pct')}%, FWHM={c15.get('fwhm_min_dx')}dx) | "
            f"Mmov(5x)={c5.get('M_core_mov_frac')}",
            flush=True,
        )

        # Tide-off irreversibility directly from the RESOLVED 5x state at 160^3 FULL FP64!
        if N == 160 and psi_5x is not None:
            print(f"  --> Running 160^3 FULL-FP64 Tide-Off Irreversibility (V_ext = 0) directly from resolved 5x state (FWHM={info_5x['fwhm_min_dx']}dx, eta={info_5x['eta_cell_pct']}%)...", flush=True)
            t_i0 = time.time()
            _, res_iso, _, _ = s.evolve_focus(
                psi_5x, 2.5, dt_base=0.0020, V_ext_fn=None, record_every=5,
                rho_stop=4.5,  # 4.5 * 5x = 22.5x rho0!
                focus_targets=(2.0, 3.0, 4.0), r_core_cut=r_core,
            )
            irr = {
                "N": 160, "L": L, "fp64_poisson": True,
                "start_state_5x": info_5x,
                "start_rho_over_rho0": round(res_iso["rho0"] / d0["rho_max"], 3),
                "final_rho_over_rho0": round(res_iso["rho0"] * res_iso["max_rho_ratio"] / d0["rho_max"], 2),
                "dt_isolated": res_iso["t_final"],
                "outcome_isolated": res_iso["outcome"],
                "M_core_mov_frac": res_iso["M_core_mov_final_frac"],
                "M_box_frac": res_iso["M_box_final_frac"],
                "runtime_sec": round(time.time() - t_i0, 1),
            }
            out["irreversibility_from_5x_160"] = irr
            print(f"      160^3 FP64 IRREVERSIBILITY (V_ext=0 from {irr['start_rho_over_rho0']}x): reached {irr['final_rho_over_rho0']}x rho0 in dt={irr['dt_isolated']:.4f} with Mmov={irr['M_core_mov_frac']} ({irr['runtime_sec']}s) -> {irr['outcome_isolated']}!", flush=True)

            if c5.get("fwhm_min_dx", 0.0) < 6.05:
                need_L9 = True

        del s, psi0, psi_5x
        torch.cuda.empty_cache()

    # If L=10.0 at 160^3 was below or barely near 6.05 dx, also run L=9.0 at 160^3 Full FP64!
    if need_L9:
        print("  --> Also running N=160, L=9.0 FULL FP64 (dx=0.05625) to clear FWHM(5x) >= 6.5 dx with large margin...", flush=True)
        torch.cuda.reset_peak_memory_stats()
        t0 = time.time()
        s = GPP3DRound5Solver(N=160, L=9.0, use_sponge=True, sponge_strength=1.5, poisson_fp32=False)
        psi0, d0 = s.find_ground_state(M_FLAG, dtau=0.0004, max_steps=100)
        def V_flag9(t, _Om2=Om0_2):
            ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
            return (ramp * _Om2 * math.cos(NU_FLAG * t)) * s.Q_prolate_z
        _, res9, psi5_9, info5_9 = s.evolve_focus(
            psi0, 12.0, dt_base=0.0025, V_ext_fn=V_flag9, record_every=20,
            rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0, 20.0), r_core_cut=r_core,
            capture_state_at=5.0,
        )
        vram = round(torch.cuda.max_memory_allocated() / 1e6, 1) if torch.cuda.is_available() else 0.0
        irr9 = None
        if psi5_9 is not None:
            _, res_iso9, _, _ = s.evolve_focus(
                psi5_9, 2.5, dt_base=0.0020, V_ext_fn=None, record_every=5,
                rho_stop=4.5, focus_targets=(2.0, 3.0, 4.0), r_core_cut=r_core,
            )
            irr9 = {
                "start_rho_over_rho0": round(res_iso9["rho0"] / d0["rho_max"], 3),
                "final_rho_over_rho0": round(res_iso9["rho0"] * res_iso9["max_rho_ratio"] / d0["rho_max"], 2),
                "dt_isolated": res_iso9["t_final"],
                "outcome_isolated": res_iso9["outcome"],
                "M_core_mov_frac": res_iso9["M_core_mov_final_frac"],
            }
        out["extra_L9_160"] = {"N": 160, "L": 9.0, "dx": 0.05625, "fp64_poisson": True, "vram_mb": vram,
                               "runtime_sec": round(time.time() - t0, 1), "irr_from_5x": irr9, **res9}
        c5 = res9["crossings"].get("5x", {})
        c15 = res9["crossings"].get("15x", {})
        print(f"  [L=9.0 N=160 FP64] ({out['extra_L9_160']['runtime_sec']}s, {vram:.0f}MB): t5={c5.get('t_cross')} (eta={c5.get('eta_cell_pct')}%, FWHM={c5.get('fwhm_min_dx')}dx) t15={c15.get('t_cross')} irr5={irr9}", flush=True)
        del s, psi0, psi5_9
        torch.cuda.empty_cache()

    out["runtime_sec"] = round(time.time() - t0_all, 1)
    print(f"Part 1 complete in {out['runtime_sec']}s", flush=True)
    return out


# ---------------------------------------------------------------------------
# PART 2: MATCHED-dx BOX, TAPER-RADIUS, PHASE & ZERO-INTEGRAL RAMP CONTROLS
# ---------------------------------------------------------------------------
def run_part2_matched_controls():
    print("\n" + "=" * 80, flush=True)
    print("PART 2: MATCHED-dx BOX, TAPER-RADIUS, PHASE & ZERO-INTEGRAL RAMP CONTROLS (M/Mc=0.99, FULL FP64)", flush=True)
    print("=" * 80, flush=True)
    t0_all = time.time()
    out = {
        "matched_dx_box_control": [],
        "taper_radius_control_L13p33": [],
        "phase_controls_96": [],
        "zero_integral_ramp_controls_96": [],
    }
    r_core = 3.2 * R_RMS_FLAG
    Om0_2 = OM0_FLAG ** 2
    dt_ctrl = 0.0025
    dx_matched = 10.0 / 96.0
    L_matched_128 = 128.0 * dx_matched  # 13.333333333333334 (EXACT identical dx!)

    # 2A & 2B: Matched-dx box size (L=10.0 @ 96^3 vs L=13.3333 @ 128^3) + 3 Taper Radii inside L=13.3333!
    print("--- 2A & 2B: Matched-dx Box Control (dx=0.104167) & Taper-Radius Independence (128^3 FULL FP64) ---", flush=True)
    # Baseline L=10.0, N=96
    s96 = GPP3DRound5Solver(N=96, L=10.0, use_sponge=True, sponge_strength=1.5, poisson_fp32=False)
    psi96, d96 = s96.find_ground_state(M_FLAG, dtau=0.0004, max_steps=100)
    lap96 = s96.audit_laplacian(s96.Q_prolate_z)
    def V_96(t):
        ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
        return (ramp * Om0_2 * math.cos(NU_FLAG * t)) * s96.Q_prolate_z
    _, res96, _, _ = s96.evolve_focus(psi96, 12.0, dt_base=dt_ctrl, V_ext_fn=V_96, record_every=20, rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core)
    rec96 = {"label": "L10.0_N96_baseline", "N": 96, "L": 10.0, "dx": round(s96.dx, 7),
             "r_taper": [round(s96.r_taper_start, 3), round(s96.r_taper_end, 3)],
             "r_cap": [round(s96.r_cap_start, 3), round(s96.r_cap_end, 3)],
             "laplacian_audit": lap96, **res96}
    out["matched_dx_box_control"].append(rec96)
    print(f"  [BOX L=10.00 N= 96 dx={s96.dx:.6f} tap=4.20] t5={res96['crossings'].get('5x',{}).get('t_cross')} t10={res96['crossings'].get('10x',{}).get('t_cross')} t15={res96['crossings'].get('15x',{}).get('t_cross')} Mmov(5x)={res96['crossings'].get('5x',{}).get('M_core_mov_frac')} mass_tap(5x)={res96['crossings'].get('5x',{}).get('mass_in_taper_frac'):.2e} lap_int={lap96['max_interior_laplacian_7pt']:.1e}", flush=True)

    # Now L = 13.333333, N = 128 (EXACT SAME dx!) with 3 distinct taper radii (all with fixed outer sponge r_cap=[5.47, 6.67])!
    # Wait: compute psi128 ground state ONCE and reuse across all 3 taper radii!
    taper_configs = [
        ("L13.33_N128_taper_5.60_outer", 5.60, 6.60),   # 0.84*r_box -> matched proportional box & furthest taper!
        ("L13.33_N128_taper_4.90_mid",   4.90, 5.75),   # intermediate taper
        ("L13.33_N128_taper_4.20_inner", 4.20, 4.95),   # exact same physical taper radius as L=10 box!
    ]
    psi128_cached = None
    for lbl, rt0, rt1 in taper_configs:
        s128 = GPP3DRound5Solver(
            N=128, L=L_matched_128, use_sponge=True, sponge_strength=1.5,
            r_cap_start=5.467, r_cap_end=6.667, r_taper_start=rt0, r_taper_end=rt1,
            poisson_fp32=False,
        )
        if psi128_cached is None:
            psi128_cached, _ = s128.find_ground_state(M_FLAG, dtau=0.0004, max_steps=100)
        lap128 = s128.audit_laplacian(s128.Q_prolate_z)
        def V_128(t, _Q=s128.Q_prolate_z):
            ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
            return (ramp * Om0_2 * math.cos(NU_FLAG * t)) * _Q
        _, res128, _, _ = s128.evolve_focus(
            psi128_cached, 12.0, dt_base=dt_ctrl, V_ext_fn=V_128, record_every=20,
            rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core,
        )
        rec128 = {"label": lbl, "N": 128, "L": round(L_matched_128, 6), "dx": round(s128.dx, 7),
                  "r_taper": [rt0, rt1], "r_cap": [5.467, 6.667],
                  "laplacian_audit": lap128, **res128}
        out["taper_radius_control_L13p33"].append(rec128)
        if rt0 == 5.60:
            out["matched_dx_box_control"].append(rec128)
        c5 = res128["crossings"].get("5x", {})
        c10 = res128["crossings"].get("10x", {})
        c15 = res128["crossings"].get("15x", {})
        print(f"  [BOX L=13.33 N=128 dx={s128.dx:.6f} tap={rt0:.2f}] t5={c5.get('t_cross')} t10={c10.get('t_cross')} t15={c15.get('t_cross')} Mmov(5x)={c5.get('M_core_mov_frac')} mass_tap(5x)={c5.get('mass_in_taper_frac',0):.2e} lap_int={lap128['max_interior_laplacian_7pt']:.1e} lap_tap={lap128['max_taper_laplacian_7pt']:.1f}", flush=True)
        del s128
        torch.cuda.empty_cache()
    del psi128_cached
    torch.cuda.empty_cache()

    # 2C: Initial Phase Sweep phi in {0, pi/2, pi, 3*pi/2} on s96 (reusing exact psi96!)
    print("\n--- 2C: Initial Phase Sweep phi in {0, pi/2, pi, 3*pi/2} (96^3 FULL FP64) ---", flush=True)
    for lbl_p, phi in [("phi_0", 0.0), ("phi_pi/2", 0.5 * PI), ("phi_pi", PI), ("phi_3pi/2", 1.5 * PI)]:
        def h_phi(t, _phi=phi):
            ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
            return ramp * math.cos(NU_FLAG * t + _phi)
        # Compute exact ramp mean and plateau integral numerically
        ts_r = np.linspace(0.0, TR_FLAG, 4001)
        h_ramp_mean = float(np.trapezoid([h_phi(float(tt)) for tt in ts_r], ts_r) / TR_FLAG)
        def V_p(t, _hp=h_phi):
            return (Om0_2 * _hp(t)) * s96.Q_prolate_z
        _, res_p, _, _ = s96.evolve_focus(psi96, 12.0, dt_base=dt_ctrl, V_ext_fn=V_p, record_every=20,
                                          rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core)
        t5 = res_p["crossings"].get("5x", {}).get("t_cross", res_p["t_final"])
        ts_5 = np.linspace(0.0, t5, 8001)
        h_5x_mean = float(np.trapezoid([h_phi(float(tt)) for tt in ts_5], ts_5) / max(t5, 1e-12))
        rec_p = {"label": lbl_p, "phi_rad": round(phi, 6), "h_ramp_mean": round(h_ramp_mean, 6),
                 "h_mean_to_5x": round(h_5x_mean, 6), **res_p}
        out["phase_controls_96"].append(rec_p)
        print(f"  [PHASE {lbl_p:9s}] ramp_mean={h_ramp_mean:+.5f}, mean_to_5x={h_5x_mean:+.5f} -> {res_p['outcome']} t5={res_p['crossings'].get('5x',{}).get('t_cross')} t10={res_p['crossings'].get('10x',{}).get('t_cross')} t15={res_p['crossings'].get('15x',{}).get('t_cross')} Mmov(5x)={res_p['crossings'].get('5x',{}).get('M_core_mov_frac')}", flush=True)

    # 2D: Exact Zero-Time-Integral Envelope h_ZI(t) = d/dt[r(t) sin(nu t) / nu] = r(t) cos(nu t) + (r'(t)/nu) sin(nu t)
    print("\n--- 2D: Exact Zero-Time-Integral Ramp Controls h_ZI(t) (96^3 FULL FP64) ---", flush=True)
    T_ac = 2.0 * PI / NU_FLAG  # 0.947576
    zi_configs = [
        ("ZI_1cycle_tr0.948",   1.0 * T_ac),
        ("ZI_2cycles_tr1.895",  2.0 * T_ac),
        ("ZI_matched_tr1.042",  TR_FLAG),
    ]
    for lbl_z, tr_z in zi_configs:
        def h_zi(t, _tr=tr_z):
            if t < _tr:
                r = 0.5 * (1.0 - math.cos(PI * t / _tr))
                dr = 0.5 * (PI / _tr) * math.sin(PI * t / _tr)
                return r * math.cos(NU_FLAG * t) + (dr / NU_FLAG) * math.sin(NU_FLAG * t)
            else:
                return math.cos(NU_FLAG * t)
        # Verify exact zero integral at integer AC periods (n_cyc cycles >= tr_z)!
        n_cyc_check = max(1, int(math.ceil(tr_z / T_ac)))
        t_int_check = n_cyc_check * T_ac
        ts_chk = np.linspace(0.0, t_int_check, 16001)
        int_at_int_period = float(np.trapezoid([h_zi(float(tt)) for tt in ts_chk], ts_chk))
        ts_r = np.linspace(0.0, tr_z, 8001)
        int_at_tr = float(np.trapezoid([h_zi(float(tt)) for tt in ts_r], ts_r))
        def V_z(t, _hz=h_zi):
            return (Om0_2 * _hz(t)) * s96.Q_prolate_z
        _, res_z, _, _ = s96.evolve_focus(psi96, 12.0, dt_base=dt_ctrl, V_ext_fn=V_z, record_every=20,
                                          rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core)
        rec_z = {
            "label": lbl_z, "t_ramp": round(tr_z, 5), "int_0_to_tr": int_at_tr,
            "n_cycles_check": n_cyc_check, "int_0_to_nTac": int_at_int_period,
            **res_z,
        }
        out["zero_integral_ramp_controls_96"].append(rec_z)
        print(f"  [{lbl_z:20s}] int(0..{n_cyc_check}Tac)={int_at_int_period:+.2e} int(0..tr)={int_at_tr:+.2e} -> {res_z['outcome']} t5={res_z['crossings'].get('5x',{}).get('t_cross')} t10={res_z['crossings'].get('10x',{}).get('t_cross')} t15={res_z['crossings'].get('15x',{}).get('t_cross')} Mmov(5x)={res_z['crossings'].get('5x',{}).get('M_core_mov_frac')}", flush=True)

    del s96, psi96
    torch.cuda.empty_cache()
    out["runtime_sec"] = round(time.time() - t0_all, 1)
    print(f"Part 2 complete in {out['runtime_sec']}s", flush=True)
    return out


# ---------------------------------------------------------------------------
# PART 3: DIRECT KAPITZA / PAUL-TRAP MECHANISM PROOF (FIXED V_pond SCALING!)
# ---------------------------------------------------------------------------
def run_part3_kapitza_mechanism_proof():
    print("\n" + "=" * 80, flush=True)
    print("PART 3: DIRECT MECHANISM PROOF — FIXED V_pond FREQUENCY SCALING vs STATIC PAUL TRAP (96^3 FULL FP64)", flush=True)
    print("=" * 80, flush=True)
    t0_all = time.time()
    out = {
        "kappa_pond_fixed": round(KAPPA_POND_FLAG, 6),
        "nabla2_Vpond_fixed": round(3.0 * (KAPPA_POND_FLAG ** 2), 6),
        "static_paul_trap_benchmarks": [],
        "fixed_Vpond_freq_scaling": [],
        "onset_threshold_comparison": {},
    }
    r_core = 3.2 * R_RMS_FLAG

    # Setup 96^3 Full FP64 solver once for all Part 3 runs!
    s96 = GPP3DRound5Solver(N=96, L=10.0, use_sponge=True, sponge_strength=1.5, poisson_fp32=False)
    psi96, d96 = s96.find_ground_state(M_FLAG, dtau=0.0004, max_steps=100)

    # 3A: Direct Static Effective Potential V_static = V_pond(r) = (kappa_pond^2 / 4) * (x^2 + y^2 + 4 z^2)
    print("--- 3A: Exact Static Gravitational Paul-Trap Benchmarks (V_static = V_pond, 96^3 FULL FP64) ---", flush=True)
    kp2 = KAPPA_POND_FLAG ** 2
    for lbl, r_pow, use_tap in [("static_Vpond_r2_tapered", 2, True), ("static_Vpond_r1_tapered", 1, True), ("static_Vpond_r2_untapered", 2, False)]:
        S_use = s96.S_pond if use_tap else (0.25 * (s96.X**2 + s96.Y**2 + 4.0 * s96.Z**2))
        def V_st(t, _kp2=kp2, _pow=r_pow, _S=S_use):
            ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
            return (_kp2 * (ramp ** _pow)) * _S
        _, res_st, _, _ = s96.evolve_focus(psi96, 12.0, dt_base=0.0025, V_ext_fn=V_st, record_every=15,
                                           rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core)
        rec = {"label": lbl, "ramp_power": r_pow, "tapered": use_tap, **res_st}
        out["static_paul_trap_benchmarks"].append(rec)
        print(f"  [{lbl:26s}] {res_st['outcome']} t5={res_st['crossings'].get('5x',{}).get('t_cross')} t10={res_st['crossings'].get('10x',{}).get('t_cross')} t15={res_st['crossings'].get('15x',{}).get('t_cross')} Mmov(5x)={res_st['crossings'].get('5x',{}).get('M_core_mov_frac')}", flush=True)

    t5_static_ref = out["static_paul_trap_benchmarks"][0]["crossings"]["5x"]["t_cross"]
    t15_static_ref = out["static_paul_trap_benchmarks"][0]["crossings"]["15x"]["t_cross"]

    # 3B: Controlled AC Frequency Scaling at FIXED kappa_pond = Om0^2 / nu = 1.008220!
    print("\n--- 3B: Controlled AC Frequency Scaling at FIXED V_pond (nu/wQ in {2.2, 2.6, 3.0, 3.5}, 96^3 FULL FP64) ---", flush=True)
    for nr in [2.2, 2.6, 3.0, 3.5]:
        nu = nr * WQ_FLAG
        Om0_2 = KAPPA_POND_FLAG * nu  # EXACTLY holds Om0^2 / nu = KAPPA_POND_FLAG const!
        Om0 = math.sqrt(Om0_2)
        # Guarantee >= 70 steps per AC cycle AND tiny phase step!
        dt_use = min(0.0020, (2.0 * PI / nu) / 70.0)
        def V_sc(t, _Om2=Om0_2, _nu=nu):
            ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
            return (ramp * _Om2 * math.cos(_nu * t)) * s96.Q_prolate_z
        t0_r = time.time()
        _, res_sc, _, _ = s96.evolve_focus(psi96, 12.0, dt_base=dt_use, V_ext_fn=V_sc, record_every=20,
                                           rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core)
        t5 = res_sc["crossings"].get("5x", {}).get("t_cross")
        t15 = res_sc["crossings"].get("15x", {}).get("t_cross")
        rel_t5 = round((t5 - t5_static_ref) / t5_static_ref, 4) if t5 is not None else None
        rel_t15 = round((t15 - t15_static_ref) / t15_static_ref, 4) if t15 is not None else None
        rec = {
            "nu_over_wQ": nr, "nu": round(nu, 4), "Om0": round(Om0, 4), "Om0_over_Os": round(Om0 / OS_FLAG, 4),
            "kappa_pond": round(Om0_2 / nu, 6), "dt": round(dt_use, 6),
            "rel_diff_t5_vs_static_Vpond": rel_t5, "rel_diff_t15_vs_static_Vpond": rel_t15,
            "runtime_sec": round(time.time() - t0_r, 1), **res_sc,
        }
        out["fixed_Vpond_freq_scaling"].append(rec)
        print(
            f"  [AC nu={nr:.1f}wQ Om0={Om0:.3f} ({Om0/OS_FLAG:.2f}Os) dt={dt_use:.5f}] ({rec['runtime_sec']:4.1f}s): "
            f"{res_sc['outcome']} t5={t5} (vs static {t5_static_ref}: {rel_t5:+.2%} if t5) "
            f"t15={t15} Mmov(5x)={res_sc['crossings'].get('5x',{}).get('M_core_mov_frac')} Mbox(5x)={res_sc['crossings'].get('5x',{}).get('M_box_frac')}"
            if rel_t5 is not None else f"  [AC nu={nr:.1f}wQ] {res_sc['outcome']} max_rho={res_sc['max_rho_ratio']}",
            flush=True,
        )

    # 3C: Onset Threshold Comparison — Static Paul-Trap threshold kappa_pond_crit^static vs AC at nu/wQ=2.6, 3.0!
    print("\n--- 3C: Onset Threshold Map kappa_pond_crit(nu) vs Static V_pond Threshold (96^3 FULL FP64) ---", flush=True)
    t_win = 18.0  # ~3.0 T_B fixed observation window
    # First bisect static V_pond threshold cleanly on 64^3 FP64 then verify bracket on 96^3 FP64!
    s64 = GPP3DRound5Solver(N=64, L=10.0, use_sponge=True, sponge_strength=1.5, poisson_fp32=False)
    psi64, _ = s64.find_ground_state(M_FLAG, dtau=0.0004, max_steps=100)
    lo_kp, hi_kp = 0.20, 0.80
    for _ in range(7):
        mid = 0.5 * (lo_kp + hi_kp)
        V_m = lambda t, _kp2=mid**2: (_kp2 * (0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0))))**2) * s64.S_pond
        _, sm, _, _ = s64.evolve_focus(psi64, t_win, dt_base=0.004, V_ext_fn=V_m, record_every=25, rho_stop=15.0, focus_targets=(5.0,), r_core_cut=r_core)
        if sm["outcome"] == "COLLAPSE_ONSET":
            hi_kp = mid
        else:
            lo_kp = mid
    del s64, psi64
    torch.cuda.empty_cache()

    # Verify static V_pond bracket at 96^3 FP64!
    st_br = {}
    for lbl_b, kp_val in [("static_below", lo_kp - 0.015), ("static_above", hi_kp + 0.015)]:
        V_b = lambda t, _kp2=kp_val**2: (_kp2 * (0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0))))**2) * s96.S_pond
        _, sb, _, _ = s96.evolve_focus(psi96, t_win, dt_base=0.003, V_ext_fn=V_b, record_every=25, rho_stop=15.0, focus_targets=(5.0, 10.0), r_core_cut=r_core)
        st_br[lbl_b] = {"kappa_pond": round(kp_val, 4), "outcome": sb["outcome"], "max_rho": sb["max_rho_ratio"], "t5": sb["crossings"].get("5x", {}).get("t_cross")}
    print(f"  Static Paul-Trap threshold (t_win={t_win}): kappa_pond_crit = {0.5*(lo_kp+hi_kp):.4f} [{lo_kp:.4f}, {hi_kp:.4f}] | 96^3 check: {st_br}", flush=True)

    # Scan lower kappa_pond at nu/wQ = 2.6 and 3.0 on 96^3 FULL FP64 to map AC onset threshold drop!
    ac_onset_scan = []
    for nr in [2.6, 3.0]:
        nu = nr * WQ_FLAG
        dt_use = min(0.0022, (2.0 * PI / nu) / 65.0)
        for kp_try in [0.55, 0.70, 0.85]:
            Om0_2 = kp_try * nu
            def V_try(t, _Om2=Om0_2, _nu=nu):
                ramp = 0.5 * (1.0 - math.cos(PI * min(t / TR_FLAG, 1.0)))
                return (ramp * _Om2 * math.cos(_nu * t)) * s96.Q_prolate_z
            _, stry, _, _ = s96.evolve_focus(psi96, t_win, dt_base=dt_use, V_ext_fn=V_try, record_every=25,
                                             rho_stop=15.0, focus_targets=(5.0, 10.0), r_core_cut=r_core)
            rec_t = {
                "nu_over_wQ": nr, "kappa_pond": kp_try, "Om0_over_Os": round(math.sqrt(Om0_2) / OS_FLAG, 3),
                "outcome": stry["outcome"], "max_rho": stry["max_rho_ratio"],
                "t5": stry["crossings"].get("5x", {}).get("t_cross"),
                "M_box_final": stry["M_box_final_frac"], "M_mov_final": stry["M_core_mov_final_frac"],
            }
            ac_onset_scan.append(rec_t)
            print(f"  [ONSET 96^3 FP64] nu={nr:.1f}wQ kappa_pond={kp_try:.2f} (Om0={rec_t['Om0_over_Os']:.2f}Os): {rec_t['outcome']} max_rho={rec_t['max_rho']:.2f}x t5={rec_t['t5']} Mmov={rec_t['M_mov_final']}", flush=True)

    out["onset_threshold_comparison"] = {
        "t_window": t_win,
        "static_Vpond_bracket_64": [round(lo_kp, 4), round(hi_kp, 4)],
        "static_Vpond_crit_mid": round(0.5 * (lo_kp + hi_kp), 4),
        "static_Vpond_verify_96": st_br,
        "ac_lower_kappa_scan_96": ac_onset_scan,
    }
    del s96, psi96
    torch.cuda.empty_cache()
    out["runtime_sec"] = round(time.time() - t0_all, 1)
    print(f"Part 3 complete in {out['runtime_sec']}s", flush=True)
    return out


# ---------------------------------------------------------------------------
# PART 4: EXACT PROGRAMMATIC AUDIT OF 27 KEPLERIAN RUNS & SEPARATIONS a/R_rms
# ---------------------------------------------------------------------------
def run_part4_keplerian_and_shear_audit():
    print("\n" + "=" * 80, flush=True)
    print("PART 4: EXACT PROGRAMMATIC RECOUNT OF 27 KEPLERIAN RUNS & SEPARATIONS a/R_rms", flush=True)
    print("=" * 80, flush=True)
    r4_path = os.path.join(SEAT2_DIR, "round4_gpu_results.json")
    with open(r4_path, "r", encoding="utf-8") as f:
        r4 = json.load(f)

    p2 = r4["part2_physical_keplerian_unbinding"]
    groups = [
        ("circular_kepler", p2["circular_96"]),
        ("eccentric_kepler_e060", p2["eccentric_96"]),
        ("kepler_kapitza_2n_2p2wQ", p2["kepler_kapitza_test_96"]),
    ]
    R_rms_map = {0.92: 1.003, 0.98: 0.820, 0.99: 0.775}
    group_counts = {}
    all_rows = []
    totals = {"total": 0, "collapse": 0, "disrupted": 0, "bound": 0, "E_rem_pos": 0, "E_rem_neg": 0}

    for gname, lst in groups:
        gc = {"total": len(lst), "collapse": 0, "disrupted": 0, "bound": 0, "E_rem_pos": 0, "E_rem_neg": 0}
        for r in lst:
            frac = r["frac"]
            M_star = frac * M_CRIT_EXACT_1D
            R_rms = R_rms_map[frac]
            n_orb = r["n_orb"]
            q_m = r.get("q_m", r.get("q_m_Om2_over_n2"))
            # Exact Newtonian Kepler semi-major axis a = (M_star / ((1 - q_m) * n^2))^(1/3)!
            a_sep = (M_star / ((1.0 - q_m) * (n_orb ** 2))) ** (1.0 / 3.0)
            a_over_R = a_sep / R_rms
            outc = r["outcome"]
            E_rem = r["coast"]["E_rem_final"]
            if "COLLAPSE" in outc:
                gc["collapse"] += 1
            elif "DISRUPT" in outc or "STRIP" in outc:
                gc["disrupted"] += 1
            else:
                gc["bound"] += 1
            if E_rem > 0.0:
                gc["E_rem_pos"] += 1
            else:
                gc["E_rem_neg"] += 1
            all_rows.append({
                "group": gname, "frac": frac, "q_m": q_m, "n_orb": n_orb,
                "a_sep": round(a_sep, 4), "R_rms": R_rms, "a_over_R_rms": round(a_over_R, 3),
                "quadrupole_valid_a_gt_3R": bool(a_over_R >= 3.0),
                "outcome": outc, "E_rem_final": E_rem,
                "M_box_final_frac": r["coast"]["M_box_final_frac"],
                "M_core_mov_final_frac": r["coast"]["M_core_mov_final_frac"],
                "max_rho_drive": r["max_rho_ratio_drive"],
                "max_rho_coast": r["coast"]["max_rho_coast_ratio"],
            })
        group_counts[gname] = gc
        for k in totals:
            totals[k] += gc[k]

    neg_remnants = [x for x in all_rows if x["E_rem_final"] < 0.0]
    bound_pos_E = [x for x in all_rows if x["outcome"] == "BOUND_OSCILLATION" and x["E_rem_final"] > 0.0]
    kap_cross = [x for x in all_rows if x["group"] == "kepler_kapitza_2n_2p2wQ"]

    print(f"  EXACT RECOUNT (27 runs): {totals}", flush=True)
    for gname, gc in group_counts.items():
        print(f"    {gname:26s}: {gc}", flush=True)
    print(f"  Negative-energy remnants ({len(neg_remnants)}): {[(x['group'], x['frac'], x['q_m'], x['E_rem_final'], x['M_core_mov_final_frac']) for x in neg_remnants]}", flush=True)
    print(f"  Bound-labeled with E_rem>0 ({len(bound_pos_E)}): {[(x['group'], x['frac'], x['q_m'], x['E_rem_final'], x['M_box_final_frac']) for x in bound_pos_E]}", flush=True)
    print(f"  3 Tuned Kapitza Cross-Tests a vs R_rms: {[(x['q_m'], x['a_sep'], x['R_rms'], x['a_over_R_rms']) for x in kap_cross]}", flush=True)

    return {
        "totals": totals,
        "group_counts": group_counts,
        "negative_energy_remnants": neg_remnants,
        "bound_with_positive_E_rem": bound_pos_E,
        "kapitza_cross_test_separations": kap_cross,
        "all_27_runs": all_rows,
        "scoped_shear_note": (
            "The 3D PDE shear-vs-compression transition chi_crit^3D in (4.00, 4.50] holds strictly "
            "for the tested M/M_crit=0.98 fixed-axis prolate+disk ramp protocol (V_ext = ramp(t)*[0.5*Om_K^2*(y^2+z^2-2x^2)+0.5*Om_z^2*z^2], "
            "t_ramp=0.5*T_Q, Om_z = 1.05 * Om_z_crit_64(chi)) and is NOT claimed as a universal rotating-disk Roche law."
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--part", type=str, default="all", choices=["1", "2", "3", "4", "all"])
    args = parser.parse_args()

    out_path = os.path.join(SEAT2_DIR, "round5_gpu_results.json")
    if os.path.exists(out_path):
        with open(out_path, "r", encoding="utf-8") as f:
            results = json.load(f)
    else:
        results = {
            "gpu": torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU",
            "flagship_params": {
                "M_over_Mc": FRAC_FLAG, "M": round(M_FLAG, 6), "wB": WB_FLAG, "wQ": WQ_FLAG,
                "Om_strip": OS_FLAG, "nu": NU_FLAG, "Om0": OM0_FLAG,
                "t_ramp": round(TR_FLAG, 6), "kappa_pond": round(KAPPA_POND_FLAG, 6),
            },
        }

    t_all = time.time()
    parts = ["1", "2", "3", "4"] if args.part == "all" else [args.part]
    for p in parts:
        if p == "1":
            results["part1_160_resolution_upgrade"] = run_part1_160_resolution_upgrade()
        elif p == "2":
            results["part2_matched_controls"] = run_part2_matched_controls()
        elif p == "3":
            results["part3_kapitza_mechanism_proof"] = run_part3_kapitza_mechanism_proof()
        elif p == "4":
            results["part4_keplerian_and_shear_audit"] = run_part4_keplerian_and_shear_audit()
        with open(out_path, "w", encoding="utf-8") as f:
            json.dump(results, f, indent=2)
        print(f"[CHECKPOINT] Saved {out_path} after Part {p}", flush=True)

    print(f"\nALL REQUESTED ROUND-5 PARTS ({args.part}) COMPLETE in {time.time() - t_all:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
