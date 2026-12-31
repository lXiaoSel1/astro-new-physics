"""
ROUND 4 PHASE 2 — INDEPENDENT 3D FULL-FP64 GPU VERIFICATION (Seat B5, Track B-Main)

Strictly independent PyTorch-CUDA 3D split-step Fourier GPP + 2x zero-padded VGF free-space
Poisson solver in Full FP64 (does NOT import Seat B2 modules).
Verifies:
  1. B2's AC Kapitza vacuum collapse (M/Mc=0.99, nu=2.2*wQ, Om0/Os=3.2) at 96^3 & 128^3 FP64
     + tide-off irreversibility from 10x + photo-evaporation controls (nu=2.0*wQ, Om0/Os=2.4, 3.0)
     + exact numerical Laplacian check of V_AC (nabla^2 V_AC == 0).
  2. B2's Keplerian-Kapitza cross-test (M/Mc=0.99, 2n=2.2*wQ, q_m=0.608 <= 1) at 96^3 FP64
     + >= 15 t_dyn tide-off coasting.
  3. B2's 3D shear-vs-compression boundary (chi=4.00 vs chi=4.50 at M/Mc=0.98) at 96^3 FP64
     + 15 t_dyn tide-off coasting.
  4. 96^3 -> 128^3 Full-FP64 static collapse convergence (Om_z=0.8736, L=9.0, eta_cell, FWHM)
     + 4 bracket endpoints straddling static (0.7503/0.7683) and resonant (0.3167/0.3349)
     thresholds confirming 5.43x density reduction.

Hardware safety:
  OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=4, torch.set_num_threads(4), VRAM < 6 GB, RAM < 4 GB.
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
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
import torch

torch.set_num_threads(4)

SEAT5_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SEAT5_DIR))
import variational_benchmark as vb

PI = math.pi


# =============================================================================
# Independent Full-FP64 3D Spectral GPP + VGF Poisson Solver
# =============================================================================

class IndependentVGF3DGPP:
    """Independent 3D Full-FP64 Strang split-step GPP solver with 2x VGF free-space Poisson."""

    def __init__(self, N=96, L=10.0, use_sponge=True, sponge_strength=1.5, device="cuda"):
        self.N = int(N)
        self.L = float(L)
        self.dx = self.L / self.N
        self.dV = self.dx ** 3
        self.device = torch.device(device)

        coords = (torch.arange(self.N, dtype=torch.float64, device=self.device) - self.N // 2) * self.dx
        self.coords_1d = coords
        self.X, self.Y, self.Z = torch.meshgrid(coords, coords, coords, indexing="ij")
        self.R2 = self.X**2 + self.Y**2 + self.Z**2
        self.R = torch.sqrt(self.R2)
        self.R_perp2 = self.X**2 + self.Y**2

        k1d = 2.0 * PI * torch.fft.fftfreq(self.N, d=self.dx, dtype=torch.float64, device=self.device)
        KX, KY, KZ = torch.meshgrid(k1d, k1d, k1d, indexing="ij")
        self.KX, self.KY, self.KZ = KX, KY, KZ
        self.K2 = KX**2 + KY**2 + KZ**2

        # 2x zero-padded Vico-Greengard-Ferrando (2016) spectral Poisson kernel in FULL FP64
        N2 = 2 * self.N
        self.N2 = N2
        k2_1d = 2.0 * PI * torch.fft.fftfreq(N2, d=self.dx, dtype=torch.float64, device=self.device)
        kr_1d = 2.0 * PI * torch.fft.rfftfreq(N2, d=self.dx, dtype=torch.float64, device=self.device)
        PX, PY, PZ = torch.meshgrid(k2_1d, k2_1d, kr_1d, indexing="ij")
        KP = torch.sqrt(PX**2 + PY**2 + PZ**2)
        R_trunc = self.L
        self.G_k = torch.where(
            KP > 0.0,
            -4.0 * PI * (1.0 - torch.cos(KP * R_trunc)) / torch.clamp(KP**2, min=1e-30),
            torch.tensor(-2.0 * PI * (R_trunc**2), dtype=torch.float64, device=self.device),
        )
        del PX, PY, PZ, KP
        self._rho_pad = torch.zeros((N2, N2, N2), dtype=torch.float64, device=self.device)

        # C^2 quintic absorbing sponge + outer potential window
        r_half = 0.5 * self.L
        r_inf = torch.maximum(torch.maximum(torch.abs(self.X), torch.abs(self.Y)), torch.abs(self.Z))
        if use_sponge:
            s_r = torch.clamp((self.R - 0.78 * r_half) / (0.20 * r_half), 0.0, 1.0)
            s_f = torch.clamp((r_inf - 0.82 * r_half) / (0.18 * r_half), 0.0, 1.0)
            se = torch.maximum(s_r, s_f)
            self.W_abs = sponge_strength * (se**3 * (10.0 + se * (-15.0 + 6.0 * se)))
        else:
            self.W_abs = torch.zeros_like(self.R)

        s_t = torch.clamp((r_inf - 0.84 * r_half) / (0.15 * r_half), 0.0, 1.0)
        self.win = 1.0 - (s_t**3 * (10.0 + s_t * (-15.0 + 6.0 * s_t)))

        # External potential spatial templates (exact inside r_inf <= 0.84 * L/2)
        self.Q_vac_z = 0.5 * (self.R_perp2 - 2.0 * self.Z**2) * self.win
        self.Q_vac_x = 0.5 * (self.Y**2 + self.Z**2 - 2.0 * self.X**2) * self.win
        self.Q_orb_dc = 0.5 * (self.Z**2 - 0.5 * self.R_perp2) * self.win
        self.Q_orb_c2 = -0.75 * (self.X**2 - self.Y**2) * self.win
        self.Q_orb_s2 = -1.5 * (self.X * self.Y) * self.win
        self.Q_disk_z = 0.5 * (self.Z**2) * self.win

    def phi_grav(self, rho):
        self._rho_pad.zero_()
        self._rho_pad[:self.N, :self.N, :self.N] = rho
        phi_pad = torch.fft.irfftn(
            torch.fft.rfftn(self._rho_pad) * self.G_k,
            s=(self.N2, self.N2, self.N2),
        )
        return phi_pad[:self.N, :self.N, :self.N]

    def verify_poisson_and_laplacian(self):
        rho_test = torch.exp(-self.R2)
        Phi_num = self.phi_grav(rho_test)
        E_num = 0.5 * float(torch.sum(Phi_num * rho_test).item() * self.dV)
        E_ana = -(PI ** 2.5) / math.sqrt(2.0)
        poisson_err = abs(E_num - E_ana) / abs(E_ana)

        # Check discrete central-difference Laplacian of Q_vac_z inside interior r_inf <= 0.75 * L/2
        q = self.Q_vac_z
        lap_q = (
            (q[2:, 1:-1, 1:-1] - 2.0 * q[1:-1, 1:-1, 1:-1] + q[:-2, 1:-1, 1:-1])
            + (q[1:-1, 2:, 1:-1] - 2.0 * q[1:-1, 1:-1, 1:-1] + q[1:-1, :-2, 1:-1])
            + (q[1:-1, 1:-1, 2:] - 2.0 * q[1:-1, 1:-1, 1:-1] + q[1:-1, 1:-1, :-2])
        ) / (self.dx ** 2)
        r_inf_in = torch.maximum(
            torch.maximum(torch.abs(self.X[1:-1, 1:-1, 1:-1]), torch.abs(self.Y[1:-1, 1:-1, 1:-1])),
            torch.abs(self.Z[1:-1, 1:-1, 1:-1]),
        )
        mask_in = r_inf_in <= 0.80 * (0.5 * self.L)
        max_lap_vac = float(torch.max(torch.abs(lap_q[mask_in])).item())
        return poisson_err, max_lap_vac

    @staticmethod
    def _fwhm_1d(arr):
        pk = float(np.max(arr))
        if pk <= 0.0:
            return 0.0
        half = 0.5 * pk
        ip = int(np.argmax(arr))
        left, right = float(ip), float(ip)
        for i in range(ip, 0, -1):
            if arr[i - 1] <= half:
                left = (i - 1) + (half - arr[i - 1]) / max(arr[i] - arr[i - 1], 1e-30)
                break
        for i in range(ip, len(arr) - 1):
            if arr[i + 1] <= half:
                right = i + (arr[i] - half) / max(arr[i] - arr[i + 1], 1e-30)
                break
        return max(right - left, 0.0)

    def measure(self, psi, V_ext=None, r_core_cut=None, M0_ref=None, do_fwhm=False):
        rho = psi.real**2 + psi.imag**2
        M_box = float(torch.sum(rho).item() * self.dV)
        M_ref = M0_ref if M0_ref is not None else max(M_box, 1e-30)

        flat_idx = int(torch.argmax(rho).item())
        ix = flat_idx // (self.N * self.N)
        iy = (flat_idx // self.N) % self.N
        iz = flat_idx % self.N
        rho_max = float(rho[ix, iy, iz].item())
        xp = float(self.coords_1d[ix].item())
        yp = float(self.coords_1d[iy].item())
        zp = float(self.coords_1d[iz].item())

        norm_b = max(M_box, 1e-30)
        x_cm = float(torch.sum(self.X * rho).item() * self.dV / norm_b)
        y_cm = float(torch.sum(self.Y * rho).item() * self.dV / norm_b)
        z_cm = float(torch.sum(self.Z * rho).item() * self.dV / norm_b)
        r_cm = math.sqrt(x_cm**2 + y_cm**2 + z_cm**2)

        psi_k = torch.fft.fftn(psi)
        E_kin = 0.5 * float(torch.sum(self.K2 * (psi_k.real**2 + psi_k.imag**2)).item() * self.dV / (self.N**3))
        Phi = self.phi_grav(rho)
        E_grav = 0.5 * float(torch.sum(Phi * rho).item() * self.dV)
        E_int = -0.5 * float(torch.sum(rho * rho).item() * self.dV)
        E_iso = E_kin + E_grav + E_int

        gx = torch.fft.ifftn(1j * self.KX * psi_k)
        gy = torch.fft.ifftn(1j * self.KY * psi_k)
        gz = torch.fft.ifftn(1j * self.KZ * psi_k)
        grad2 = (gx.real**2 + gx.imag**2) + (gy.real**2 + gy.imag**2) + (gz.real**2 + gz.imag**2)
        e_dens = 0.5 * grad2 + 0.5 * Phi * rho - 0.5 * rho * rho
        M_bnd_loc = float(torch.sum(torch.where(e_dens < 0.0, rho, torch.zeros_like(rho))).item() * self.dV)

        if r_core_cut is not None:
            dR2 = (self.X - xp)**2 + (self.Y - yp)**2 + (self.Z - zp)**2
            rho_mov = rho * (dR2 <= r_core_cut**2)
            M_mov = float(torch.sum(rho_mov).item() * self.dV)
        else:
            rho_mov = rho
            M_mov = M_box

        nm = max(M_mov, 1e-30)
        x2 = float(torch.sum(((self.X - xp)**2) * rho_mov).item() * self.dV / nm)
        y2 = float(torch.sum(((self.Y - yp)**2) * rho_mov).item() * self.dV / nm)
        z2 = float(torch.sum(((self.Z - zp)**2) * rho_mov).item() * self.dV / nm)
        R_rms = math.sqrt(max(x2 + y2 + z2, 0.0))

        virial = (2.0 * E_kin + E_grav + 3.0 * E_int) / max(E_kin, 1e-12)
        eta_cell = rho_max * self.dV / M_ref

        out = {
            "M_box": M_box, "M_core_mov": M_mov, "M_bnd_loc": M_bnd_loc,
            "rho_max": rho_max, "eta_cell_pct": 100.0 * eta_cell,
            "r_cm": r_cm, "E_iso": E_iso, "R_rms": R_rms, "virial": virial,
        }
        if do_fwhm:
            fx = self._fwhm_1d(rho[:, iy, iz].detach().cpu().numpy())
            fy = self._fwhm_1d(rho[ix, :, iz].detach().cpu().numpy())
            fz = self._fwhm_1d(rho[ix, iy, :].detach().cpu().numpy())
            out["fwhm_min_dx"] = min(fx, fy, fz)
            out["fwhm_xyz_dx"] = [fx, fy, fz]
        return out

    def prepare_ground_state(self, M_target, dtau=0.0005, max_steps=160, tol=1e-9):
        """Warm-start from B5's independent 1D shooting profile and polish in 3D imaginary time."""
        phi0_crit = 2.55292561
        p_match = brentq(lambda p: vb.shoot_radial_state(p)["M"] - M_target, 0.1, phi0_crit, xtol=1e-8)
        st_1d = vb.shoot_radial_state(p_match)
        r_np = self.R.detach().cpu().numpy()
        psi_np = np.interp(r_np, st_1d["r_grid"], st_1d["phi_grid"], left=st_1d["phi_grid"][0], right=0.0)
        psi = torch.from_numpy(psi_np).to(device=self.device, dtype=torch.complex128)
        psi = psi * (math.sqrt(M_target) / torch.sqrt(torch.sum(psi.real**2 + psi.imag**2) * self.dV))

        kin_half = torch.exp(-0.25 * self.K2 * dtau)
        prev_E = self.measure(psi)["E_iso"]
        diag = None
        for step in range(1, max_steps + 1):
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_half)
            psi = psi * (math.sqrt(M_target) / torch.sqrt(torch.sum(psi.real**2 + psi.imag**2) * self.dV))
            rho = psi.real**2 + psi.imag**2
            Phi = self.phi_grav(rho)
            V = Phi - rho
            psi = psi * torch.exp(-(V - torch.min(V)) * dtau)
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_half)
            psi = psi * (math.sqrt(M_target) / torch.sqrt(torch.sum(psi.real**2 + psi.imag**2) * self.dV))
            if step % 20 == 0 or step == max_steps:
                diag = self.measure(psi)
                if abs(diag["E_iso"] - prev_E) < tol * max(1.0, abs(diag["E_iso"])) and abs(diag["virial"]) < 2e-4:
                    break
                prev_E = diag["E_iso"]
        return psi, diag

    def evolve(self, psi0, t_max, dt_base, V_ext_fn=None, record_every=15,
               rho_focus_stop=20.0, focus_targets=(5.0, 10.0, 15.0, 20.0),
               r_core_cut=None, coast_after_strip=False, t_coast_dur=20.0, t_ramp_off=1.0,
               save_at_factor=None):
        psi = psi0.clone()
        d0 = self.measure(psi, r_core_cut=r_core_cut)
        M0, rho0, E0 = d0["M_box"], d0["rho_max"], d0["E_iso"]

        kin_base = torch.exp(-0.25j * self.K2 * dt_base)
        t = 0.0
        step = 0
        max_rho_ratio = 1.0
        crossings = {}
        next_targets = sorted(list(focus_targets))
        saved_psi = None
        outcome = "BOUND_OSCILLATION"
        t_event = None
        coast_info = None

        while t < t_max - 1e-12:
            rho_cur = psi.real**2 + psi.imag**2
            rmax_cur = float(torch.max(rho_cur).item())
            dt = min(dt_base, 0.35 / max(rmax_cur, 1.0), t_max - t)
            dt = max(dt, 1e-5)
            kh = kin_base if abs(dt - dt_base) < 1e-14 else torch.exp(-0.25j * self.K2 * dt)

            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kh)
            rho = psi.real**2 + psi.imag**2
            Phi = self.phi_grav(rho)
            V = Phi - rho
            if V_ext_fn is not None:
                V = V + V_ext_fn(t + 0.5 * dt)
            psi = psi * torch.exp(-1j * V * dt - self.W_abs * dt)
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kh)
            t += dt
            step += 1

            rho_now = psi.real**2 + psi.imag**2
            rmax_now = float(torch.max(rho_now).item())
            ratio_now = rmax_now / rho0
            if ratio_now > max_rho_ratio:
                max_rho_ratio = ratio_now

            if save_at_factor is not None and saved_psi is None and ratio_now >= save_at_factor:
                saved_psi = psi.clone()

            while next_targets and ratio_now >= next_targets[0]:
                targ = next_targets.pop(0)
                dt_m = self.measure(psi, r_core_cut=r_core_cut, M0_ref=M0, do_fwhm=True)
                crossings[f"{int(targ)}x"] = {
                    "t_cross": round(t, 5),
                    "eta_cell_pct": round(dt_m["eta_cell_pct"], 4),
                    "fwhm_min_dx": round(dt_m["fwhm_min_dx"], 3),
                    "M_mov_frac": round(dt_m["M_core_mov"] / M0, 4),
                }

            if ratio_now >= rho_focus_stop:
                t_event = t
                outcome = "COLLAPSE_ONSET"
                break

            if step % record_every == 0 or t >= t_max - 1e-12:
                dm = self.measure(psi, r_core_cut=r_core_cut, M0_ref=M0)
                if dm["M_core_mov"] / M0 < 0.25:
                    t_event = t
                    outcome = "TIDAL_STRIPPED_FAST"
                    break

        d_end = self.measure(psi, r_core_cut=r_core_cut, M0_ref=M0)

        # Tide-off isolated free-space coasting diagnostic (>= 15 dynamical times)
        if coast_after_strip and outcome != "COLLAPSE_ONSET":
            t_off0 = t
            if V_ext_fn is not None and t_ramp_off > 0:
                V_freeze = V_ext_fn(t_off0)
                dt_c = dt_base
                n_ramp = max(1, int(math.ceil(t_ramp_off / dt_c)))
                dt_c = t_ramp_off / n_ramp
                kh_c = torch.exp(-0.25j * self.K2 * dt_c)
                for k in range(n_ramp):
                    fac = 0.5 * (1.0 + math.cos(PI * (k + 0.5) / n_ramp))
                    psi = torch.fft.ifftn(torch.fft.fftn(psi) * kh_c)
                    rho = psi.real**2 + psi.imag**2
                    V = self.phi_grav(rho) - rho + fac * V_freeze
                    psi = psi * torch.exp(-1j * V * dt_c - self.W_abs * dt_c)
                    psi = torch.fft.ifftn(torch.fft.fftn(psi) * kh_c)

            d_off = self.measure(psi, r_core_cut=r_core_cut, M0_ref=M0)
            tc = 0.0
            max_rho_coast = d_off["rho_max"] / rho0
            dt_c = max(dt_base, 0.005)
            kh_c = torch.exp(-0.25j * self.K2 * dt_c)
            n_c = int(math.ceil(t_coast_dur / dt_c))
            for k in range(n_c):
                psi = torch.fft.ifftn(torch.fft.fftn(psi) * kh_c)
                rho = psi.real**2 + psi.imag**2
                V = self.phi_grav(rho) - rho
                psi = psi * torch.exp(-1j * V * dt_c - self.W_abs * dt_c)
                psi = torch.fft.ifftn(torch.fft.fftn(psi) * kh_c)
                tc += dt_c
                if (k + 1) % 30 == 0 or k == n_c - 1:
                    rmc = float(torch.max(psi.real**2 + psi.imag**2).item()) / rho0
                    if rmc > max_rho_coast:
                        max_rho_coast = rmc

            d_cfin = self.measure(psi, r_core_cut=r_core_cut, M0_ref=M0)
            if d_cfin["E_iso"] > 0 and d_cfin["M_bnd_loc"] / M0 < 0.05 and max_rho_coast < 1.0:
                outcome = "CONFIRMED_UNBOUND_DISRUPTION"
            coast_info = {
                "t_coast_dur": round(tc, 4),
                "E_rem_at_off": round(d_off["E_iso"], 5),
                "E_rem_final": round(d_cfin["E_iso"], 5),
                "M_box_final_frac": round(d_cfin["M_box"] / M0, 4),
                "M_escaped_frac": round(1.0 - d_cfin["M_box"] / M0, 4),
                "M_core_mov_final_frac": round(d_cfin["M_core_mov"] / M0, 4),
                "M_bnd_loc_final_frac": round(d_cfin["M_bnd_loc"] / M0, 4),
                "max_rho_coast_ratio": round(max_rho_coast, 4),
                "final_r_cm": round(d_cfin["r_cm"], 4),
            }

        summary = {
            "N": self.N, "L": self.L, "outcome": outcome,
            "t_final": round(t, 5), "t_event": round(t_event, 5) if t_event else None,
            "rho0": round(rho0, 5), "max_rho_ratio": round(max_rho_ratio, 4),
            "M_box_end_frac": round(d_end["M_box"] / M0, 4),
            "M_mov_end_frac": round(d_end["M_core_mov"] / M0, 4),
            "r_cm_end": round(d_end["r_cm"], 4),
            "E_iso_end": round(d_end["E_iso"], 5),
            "crossings": crossings,
            "coast": coast_info,
        }
        return summary, saved_psi


# =============================================================================
# Independent Mode & Reference Calibration from B5 Wave 2
# =============================================================================

def get_b5_modes():
    with open(SEAT5_DIR / "wave2_verification.json", "r", encoding="utf-8") as f:
        w2 = json.load(f)
    m_crit = w2["part1_b2_1d_and_analytical"]["M_crit_B5"]
    tb = {round(x["frac"], 2): x for x in w2["part1_b2_1d_and_analytical"]["table_checks"]}
    return m_crit, tb


def main():
    t0_all = time.time()
    torch.cuda.reset_peak_memory_stats()
    m_crit, tb = get_b5_modes()
    results = {}

    print("=== Seat B5 Round 4 Phase 2: Independent 3D Full-FP64 GPU Verification ===", flush=True)

    # -------------------------------------------------------------------------
    # TEST 1: AC Kapitza Vacuum Collapse (96^3 & 128^3 FP64 + Irrev + Controls)
    # -------------------------------------------------------------------------
    print("\n--- TEST 1: AC Kapitza Vacuum Collapse (M/Mc=0.99, nu=2.2*wQ, Om0/Os=3.2) ---", flush=True)
    c99 = tb[0.99]
    M99 = 0.99 * m_crit
    wB99, wQ99, Os99 = c99["wB_BdG"], c99["wQ_BdG"], c99["Om_strip"]
    T_B99, T_Q99 = 2.0 * PI / wB99, 2.0 * PI / wQ99
    nu_kap = 2.2 * wQ99
    t_ramp99 = 0.5 * T_Q99
    t_coast99 = 15.0 * max(1.0 / wB99, c99["R_rms_dilute"] ** 2)

    test1_out = {}
    for N_g, dt_g in [(96, 0.0025), (128, 0.0020)]:
        s = IndependentVGF3DGPP(N=N_g, L=10.0, use_sponge=True, sponge_strength=1.5)
        perr, lap_err = s.verify_poisson_and_laplacian()
        psi0, d0 = s.prepare_ground_state(M99, dtau=0.0005, max_steps=150)
        rc = min(3.2 * d0["R_rms"], 0.36 * 10.0)
        dt_use = min(dt_g, (2.0 * PI / nu_kap) / 60.0)
        Om2_kap = (3.2 * Os99) ** 2
        V_ac = lambda t, _Om2=Om2_kap, _nu=nu_kap, _tr=t_ramp99, _Q=s.Q_vac_z: (
            0.5 * (1.0 - math.cos(PI * min(t / _tr, 1.0))) * _Om2 * math.cos(_nu * t)
        ) * _Q

        t_run = time.time()
        res, psi10 = s.evolve(
            psi0, min(4.5 * T_B99, 26.0), dt_base=dt_use, V_ext_fn=V_ac, record_every=15,
            rho_focus_stop=20.0, focus_targets=(5.0, 10.0, 15.0, 20.0), r_core_cut=rc,
            save_at_factor=(10.0 if N_g == 96 else None),
        )
        res["poisson_rel_err"] = perr
        res["max_interior_laplacian_V_AC"] = lap_err
        res["gs_virial"] = d0["virial"]
        res["wall_sec"] = round(time.time() - t_run, 1)
        test1_out[f"kapitza_N{N_g}_fp64"] = res
        print(f"  [Kapitza N={N_g}^3 FP64] {res['outcome']} t10={res['crossings'].get('10x',{}).get('t_cross')} "
              f"t15={res['crossings'].get('15x',{}).get('t_cross')} eta15={res['crossings'].get('15x',{}).get('eta_cell_pct')}% "
              f"Mmov={res['M_mov_end_frac']} lap_Vac={lap_err:.2e} ({res['wall_sec']}s)", flush=True)

        # Tide-off irreversibility from 10x at 96^3 FP64
        if N_g == 96 and psi10 is not None:
            r_irr, _ = s.evolve(
                psi10, 2.5, dt_base=0.002, V_ext_fn=None, record_every=5,
                rho_focus_stop=3.0, focus_targets=(1.5, 2.0), r_core_cut=rc,
            )
            r_irr["final_rho_over_rho0_gs"] = round(r_irr["rho0"] * r_irr["max_rho_ratio"] / d0["rho_max"], 2)
            test1_out["tide_off_irreversibility_96"] = r_irr
            print(f"  [Tide-Off Irreversibility from 10x, 96^3 FP64] {r_irr['outcome']} -> {r_irr['final_rho_over_rho0_gs']}x in dt={r_irr['t_final']} (Mmov={r_irr['M_mov_end_frac']})", flush=True)

            # Photo-evaporation controls at nu = 2.0*wQ, Om0/Os in {2.4, 3.0}
            nu_ev = 2.0 * wQ99
            dt_ev = min(0.005, (2.0 * PI / nu_ev) / 55.0)
            for om_ev in [2.4, 3.0]:
                Om2_ev = (om_ev * Os99) ** 2
                V_ev = lambda t, _Om2=Om2_ev, _nu=nu_ev, _tr=t_ramp99, _Q=s.Q_vac_z: (
                    0.5 * (1.0 - math.cos(PI * min(t / _tr, 1.0))) * _Om2 * math.cos(_nu * t)
                ) * _Q
                r_ev, _ = s.evolve(
                    psi0, min(3.5 * T_B99, 21.0), dt_base=dt_ev, V_ext_fn=V_ev, record_every=25,
                    rho_focus_stop=20.0, focus_targets=(5.0, 10.0), r_core_cut=rc,
                    coast_after_strip=True, t_coast_dur=t_coast99, t_ramp_off=0.5 * T_Q99,
                )
                test1_out[f"photo_evap_nu20_om{om_ev}_96"] = r_ev
                print(f"  [Photo-Evap Control nu=2.0wQ Om/Os={om_ev:.1f} 96^3 FP64] {r_ev['outcome']} "
                      f"max_rho={r_ev['max_rho_ratio']}x coast={r_ev['coast']}", flush=True)

        del s, psi0
        if psi10 is not None:
            del psi10
        torch.cuda.empty_cache()
    results["test1_ac_kapitza"] = test1_out

    # -------------------------------------------------------------------------
    # TEST 2: Keplerian-Kapitza Cross-Test (2n = 2.2*wQ, q_m = 0.608 <= 1)
    # -------------------------------------------------------------------------
    print("\n--- TEST 2: Keplerian-Kapitza Cross-Test (M/Mc=0.99, 2n=2.2*wQ, Om/Os=3.2, q_m=0.608) ---", flush=True)
    s2 = IndependentVGF3DGPP(N=96, L=10.0, use_sponge=True, sponge_strength=1.5)
    psi99, d99 = s2.prepare_ground_state(M99, dtau=0.0005, max_steps=150)
    rc99 = min(3.2 * d99["R_rms"], 0.36 * 10.0)
    n_kap = 1.1 * wQ99
    Om_tid_k = 3.2 * Os99
    q_m_k = (Om_tid_k ** 2) / (n_kap ** 2)
    dt_kk = min(0.003, (2.0 * PI / (2.0 * n_kap)) / 55.0)
    V_kk = lambda t: (
        0.5 * (1.0 - math.cos(PI * min(t / t_ramp99, 1.0))) * (Om_tid_k ** 2)
    ) * (s2.Q_orb_dc + math.cos(2.0 * n_kap * t) * s2.Q_orb_c2 + math.sin(2.0 * n_kap * t) * s2.Q_orb_s2)
    res_kk, _ = s2.evolve(
        psi99, min(3.5 * T_B99, 20.0), dt_base=dt_kk, V_ext_fn=V_kk, record_every=20,
        rho_focus_stop=20.0, focus_targets=(5.0, 10.0), r_core_cut=rc99,
        coast_after_strip=True, t_coast_dur=t_coast99, t_ramp_off=0.5 * T_Q99,
    )
    res_kk["q_m_actual"] = round(q_m_k, 4)
    results["test2_keplerian_kapitza"] = res_kk
    print(f"  [Kepler-Kapitza 96^3 FP64 q_m={q_m_k:.4f}] {res_kk['outcome']} max_rho={res_kk['max_rho_ratio']}x "
          f"coast={res_kk['coast']}", flush=True)
    del s2, psi99
    torch.cuda.empty_cache()

    # -------------------------------------------------------------------------
    # TEST 3: 3D Shear-vs-Compression Boundary (chi = 4.00 vs 4.50 at M/Mc=0.98)
    # -------------------------------------------------------------------------
    print("\n--- TEST 3: 3D Shear-vs-Compression Boundary (chi=4.00 vs 4.50, M/Mc=0.98, 96^3 FP64) ---", flush=True)
    c98 = tb[0.98]
    M98 = 0.98 * m_crit
    wB98, wQ98, Os98 = c98["wB_BdG"], c98["wQ_BdG"], c98["Om_strip"]
    T_B98, T_Q98 = 2.0 * PI / wB98, 2.0 * PI / wQ98
    t_ramp98 = 0.5 * T_Q98
    t_coast98 = 15.0 * max(1.0 / wB98, c98["R_rms_dilute"] ** 2)

    s3 = IndependentVGF3DGPP(N=96, L=10.5, use_sponge=True, sponge_strength=1.5)
    psi98, d98 = s3.prepare_ground_state(M98, dtau=0.0005, max_steps=150)
    rc98 = min(3.2 * d98["R_rms"], 0.36 * 10.5)
    test3_out = {}
    for chi, om_z_t, om_k_t in [(4.00, 0.848, 0.424), (4.50, 0.883, 0.416)]:
        Q_comb = (om_k_t ** 2) * s3.Q_vac_x + (om_z_t ** 2) * s3.Q_disk_z
        V_sc = lambda t, _Q=Q_comb: (0.5 * (1.0 - math.cos(PI * min(t / t_ramp98, 1.0)))) * _Q
        r_sc, _ = s3.evolve(
            psi98, 5.0 * T_B98, dt_base=0.005, V_ext_fn=V_sc, record_every=15,
            rho_focus_stop=18.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=rc98,
            coast_after_strip=True, t_coast_dur=t_coast98, t_ramp_off=0.5 * T_Q98,
        )
        r_sc["chi"] = chi
        r_sc["Om_z"] = om_z_t
        r_sc["Om_K"] = om_k_t
        test3_out[f"chi_{chi:.2f}"] = r_sc
        print(f"  [Shear-vs-Comp chi={chi:.2f} Om_z={om_z_t} Om_K={om_k_t}] {r_sc['outcome']} "
              f"max_rho={r_sc['max_rho_ratio']}x Mmov={r_sc['M_mov_end_frac']} coast={r_sc['coast']}", flush=True)
    del s3, psi98
    torch.cuda.empty_cache()
    results["test3_shear_vs_compression"] = test3_out

    # -------------------------------------------------------------------------
    # TEST 4: 96^3 -> 128^3 Static Convergence & 5.43x Resonant Reduction Brackets
    # -------------------------------------------------------------------------
    print("\n--- TEST 4: 96^3 -> 128^3 Static Convergence & 4 Resonant/Static Threshold Brackets ---", flush=True)
    test4_out = {"static_convergence": {}, "brackets_96": {}}
    Om_static = 0.8736
    for N_g, dt_g in [(96, 0.003), (128, 0.0025)]:
        s4 = IndependentVGF3DGPP(N=N_g, L=9.0, use_sponge=True, sponge_strength=1.5)
        psi4, d4 = s4.prepare_ground_state(M98, dtau=0.0004, max_steps=150)
        rc4 = min(3.2 * d4["R_rms"], 0.36 * 9.0)
        V_st = lambda t, _Om2=Om_static**2, _Q=s4.Q_disk_z: (
            0.5 * (1.0 - math.cos(PI * min(t / t_ramp98, 1.0))) * _Om2
        ) * _Q
        r_st, _ = s4.evolve(
            psi4, 2.5 * T_B98, dt_base=dt_g, V_ext_fn=V_st, record_every=8,
            rho_focus_stop=22.0, focus_targets=(5.0, 10.0, 15.0, 20.0), r_core_cut=rc4,
        )
        test4_out["static_convergence"][f"N{N_g}_fp64"] = r_st
        c5, c15 = r_st["crossings"].get("5x", {}), r_st["crossings"].get("15x", {})
        print(f"  [Static N={N_g}^3 FP64 L=9.0] t5={c5.get('t_cross')} (eta={c5.get('eta_cell_pct')}%, FWHM={c5.get('fwhm_min_dx')}dx) "
              f"t15={c15.get('t_cross')} (eta={c15.get('eta_cell_pct')}%, FWHM={c15.get('fwhm_min_dx')}dx)", flush=True)
        del s4, psi4
        torch.cuda.empty_cache()

    # 4 bracket endpoints straddling B2's static (0.7503 / 0.7683) and resonant (0.3167 / 0.3349) thresholds
    s4b = IndependentVGF3DGPP(N=96, L=10.5, use_sponge=True, sponge_strength=1.5)
    psi4b, d4b = s4b.prepare_ground_state(M98, dtau=0.0005, max_steps=150)
    rc4b = min(3.2 * d4b["R_rms"], 0.36 * 10.5)
    wd_res = 0.95 * wB98
    for lbl, mode, om_z_val, tend in [
        ("static_below", "static", 0.7503, 6.0 * T_B98),
        ("static_above", "static", 0.7683, 6.0 * T_B98),
        ("reson_below",  "reson",  0.3167, 8.0 * T_B98),
        ("reson_above",  "reson",  0.3349, 8.0 * T_B98),
    ]:
        if mode == "static":
            Vm = lambda t, _Om2=om_z_val**2: (0.5 * (1.0 - math.cos(PI * min(t / t_ramp98, 1.0))) * _Om2) * s4b.Q_disk_z
        else:
            Vm = lambda t, _Om2=om_z_val**2: (0.5 * (1.0 - math.cos(wd_res * t)) * _Om2) * s4b.Q_disk_z
        rb, _ = s4b.evolve(
            psi4b, tend, dt_base=0.006, V_ext_fn=Vm, record_every=20,
            rho_focus_stop=15.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=rc4b,
        )
        rb["Om_z"] = om_z_val
        test4_out["brackets_96"][lbl] = rb
        print(f"  [Bracket {lbl:12s} Om_z={om_z_val:.4f}] {rb['outcome']} max_rho={rb['max_rho_ratio']}x", flush=True)
    del s4b, psi4b
    torch.cuda.empty_cache()
    results["test4_convergence_and_thresholds"] = test4_out

    peak_vram_mb = torch.cuda.max_memory_allocated() / 1e6
    results["peak_vram_mb"] = round(peak_vram_mb, 1)
    results["total_elapsed_sec"] = round(time.time() - t0_all, 1)

    out_path = SEAT5_DIR / "round4_phase2_gpu_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(results, f, indent=2)
    print(f"\n=== ALL PHASE 2 GPU VERIFICATION COMPLETE in {results['total_elapsed_sec']}s | Peak VRAM={peak_vram_mb:.1f} MB -> {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
