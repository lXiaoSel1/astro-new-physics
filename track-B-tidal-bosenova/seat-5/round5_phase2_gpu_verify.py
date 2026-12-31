"""
Seat B5 (Independent Re-Computation & Verification) — Round 5 Phase 2 GPU Verification
====================================================================================
EXCLUSIVELY holds the RTX 5080 GPU lock for Round 5 Phase 2.
Hardware Rules:
  - Full FP64 (complex128 wavefunction + float64 2x zero-padded VGF free-space Poisson).
  - Peak VRAM strictly < 6 GB (explicit del + torch.cuda.empty_cache between grids).
  - CPU threads capped: OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=4, torch.set_num_threads(4).
  - Preserves ALL Wave 1-4 and Round 5 Phase 1 Seat-5 files 100% untouched.
  - ZERO imports from seat-2! Built 100% independently from Seat B5's 1D shooting & VGF solver.

Verification Suite:
  1. Independent 160^3 Full-FP64 Resolution (FWHM >= 6.0 dx) & Direct 5x Tide-Off Irreversibility:
     - Clean asymptotic exact-zero-integral Paul-Trap point:
       nu = 4.5*wQ, kappa_pond = 1.008220, ZI_3cyc exact zero-integral ramp, M/Mc = 0.99, L = 10.0.
     - Flagship nu = 2.2*wQ, Om0 = 3.2*Os, M/Mc = 0.99, L = 10.0 at 160^3 Full FP64 + 5x tide-off.
     - Honest phase-sensitivity spot-check (96^3 Full FP64):
       nu = 2.2*wQ (phi=0 vs phi=pi) AND nu = 4.5*wQ (phi in {0, pi/2, pi}).
  2. Independent Matched-dx (dx = 10/96 = 0.1041667 identical) Box-Size & Taper-Radius Control:
     - nu = 4.5*wQ ZI_3cyc: L = 10.0 (96^3, taper [4.20, 4.95]) vs L = 13.333333 (128^3, taper [5.60, 6.60]).
     - Verify t5 invariance (< 0.05%), max_interior_laplacian <= 1e-11, mass_in_taper < 1e-4.
  3. Independent Direct Mechanism Proof — O(1/nu^2) Convergence to Exact Static V_pond(r):
     - Fixed kappa_pond = 1.008220 (96^3 Full FP64, M/Mc = 0.99): static V_pond (tapered & untapered)
       vs full 3D AC at nu/wQ in {4.5, 6.0, 8.0, 10.0}.
     - Independent nu = 6.0*wQ onset bracket (kappa_pond = 0.32 BOUND vs 0.36 COLLAPSE_ONSET)
       vs static Paul-Trap threshold bracket (0.2787 BOUND vs 0.3134 COLLAPSE_ONSET, mid ~0.296).
  4. Independent Spot-Check of Exact 27-Run Keplerian Recount & Unrounded chi = 4.500000:
     - Programmatic recount of seat-2/round4_gpu_results.json (0/27 collapse, 22 disrupted, 5 bound,
       4 negative E_rem, 1 positive E_rem = +0.05999, separations a/R_rms).
     - Direct 96^3 Full-FP64 run at exact unrounded chi = 4.500000000000000 (M/Mc=0.98,
       Om_z=0.883, Om_K=0.883/sqrt(4.5)=0.4162501918584810).
"""

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "4"

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import torch
from scipy.integrate import quad
from scipy.optimize import brentq

torch.set_num_threads(4)

SEAT5_DIR = Path(__file__).resolve().parent
TRACK_B_DIR = SEAT5_DIR.parent
SEAT2_DIR = TRACK_B_DIR / "seat-2"
if str(SEAT5_DIR) not in sys.path:
    sys.path.insert(0, str(SEAT5_DIR))

import variational_benchmark as vb

PI = math.pi

# Canonical Round-4/5 reference parameters for apples-to-apples physics verification
M_CRIT_REF_B5 = 3.5892055427
FRAC_FLAG = 0.99
M_FLAG = FRAC_FLAG * M_CRIT_REF_B5
WQ_REF = 3.014
OS_REF = 0.808
R_RMS_REF = 0.775
TQ_REF = 2.0 * PI / WQ_REF
TR_REF = 0.5 * TQ_REF
NU_2P2 = 2.2 * WQ_REF
OM0_2P2 = 3.2 * OS_REF
KAPPA_POND_REF = (OM0_2P2 ** 2) / NU_2P2  # 1.008220146...


# =============================================================================
# Independent Lean-VRAM Full-FP64 3D Split-Step GPP + 2x-VGF Poisson Solver
# =============================================================================

class IndependentVGF3DGPP_R5:
    """Independent lean-VRAM 3D Full-FP64 Strang split-step GPP solver with 2x-VGF Poisson."""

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
        device="cuda",
    ):
        self.N = int(N)
        self.L = float(L)  # Full box width [-L/2, L/2)^3
        self.dx = self.L / self.N
        self.dV = self.dx ** 3
        self.device = torch.device(device)

        coords = (torch.arange(self.N, dtype=torch.float64, device=self.device) - self.N // 2) * self.dx
        self.coords_1d = coords
        self.X, self.Y, self.Z = torch.meshgrid(coords, coords, coords, indexing="ij")
        self.R = torch.sqrt(self.X**2 + self.Y**2 + self.Z**2)
        self.R_inf = torch.maximum(torch.maximum(torch.abs(self.X), torch.abs(self.Y)), torch.abs(self.Z))

        k1d = 2.0 * PI * torch.fft.fftfreq(self.N, d=self.dx, dtype=torch.float64, device=self.device)
        KX, KY, KZ = torch.meshgrid(k1d, k1d, k1d, indexing="ij")
        self.K2 = KX**2 + KY**2 + KZ**2
        del KX, KY, KZ

        # Exact 2x zero-padded Vico-Greengard-Ferrando spectral free-space Poisson kernel (Full FP64)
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

        # Decoupled C^2 quintic CAP sponge and outer potential taper
        r_half = 0.5 * self.L
        if r_cap_start is None:
            r_cap_start = 0.78 * r_half
            r_face_start = 0.82 * r_half
            r_cap_end_rad = 0.98 * r_half
            r_face_end = 1.00 * r_half
        else:
            r_face_start = float(r_cap_start)
            r_cap_end_rad = float(r_cap_end if r_cap_end is not None else 0.98 * r_half)
            r_face_end = float(r_cap_end if r_cap_end is not None else 1.00 * r_half)

        if use_sponge:
            s_r = torch.clamp((self.R - float(r_cap_start)) / max(r_cap_end_rad - float(r_cap_start), 1e-12), 0.0, 1.0)
            s_f = torch.clamp((self.R_inf - r_face_start) / max(r_face_end - r_face_start, 1e-12), 0.0, 1.0)
            se = torch.maximum(s_r, s_f)
            self.W_abs = sponge_strength * (se**3 * (10.0 + se * (-15.0 + 6.0 * se)))
        else:
            self.W_abs = torch.zeros_like(self.R)

        self.use_taper = bool(use_taper)
        self.r_taper_start = float(r_taper_start if r_taper_start is not None else 0.84 * r_half)
        self.r_taper_end = float(r_taper_end if r_taper_end is not None else 0.99 * r_half)
        if self.use_taper:
            s_t = torch.clamp((self.R_inf - self.r_taper_start) / max(self.r_taper_end - self.r_taper_start, 1e-12), 0.0, 1.0)
            self.win = 1.0 - (s_t**3 * (10.0 + s_t * (-15.0 + 6.0 * s_t)))
        else:
            self.win = torch.ones_like(self.R)

        # Traceless prolate-z quadrupole template Q_vac_z = 0.5*(x^2 + y^2 - 2z^2)*W
        self.Q_vac_z = 0.5 * (self.X**2 + self.Y**2 - 2.0 * self.Z**2) * self.win
        # Static Paul-Trap ponderomotive template S_pond = 0.25*(x^2 + y^2 + 4z^2)*W
        self.S_pond = 0.25 * (self.X**2 + self.Y**2 + 4.0 * self.Z**2) * self.win

    def phi_grav(self, rho):
        self._rho_pad.zero_()
        self._rho_pad[:self.N, :self.N, :self.N] = rho
        phi_pad = torch.fft.irfftn(
            torch.fft.rfftn(self._rho_pad) * self.G_k,
            s=(self.N2, self.N2, self.N2),
        )
        return phi_pad[:self.N, :self.N, :self.N]

    def verify_poisson_and_laplacian(self):
        rho_test = torch.exp(-(self.R**2))
        Phi_num = self.phi_grav(rho_test)
        E_num = 0.5 * float(torch.sum(Phi_num * rho_test).item() * self.dV)
        E_ana = -(PI ** 2.5) / math.sqrt(2.0)
        poisson_err = abs(E_num - E_ana) / abs(E_ana)

        # Exact 7-point central-difference Laplacian on interior (excluding 2*dx buffer near taper onset)
        q = self.Q_vac_z
        lap_q = (
            torch.roll(q, 1, 0) + torch.roll(q, -1, 0)
            + torch.roll(q, 1, 1) + torch.roll(q, -1, 1)
            + torch.roll(q, 1, 2) + torch.roll(q, -1, 2)
            - 6.0 * q
        ) / (self.dx ** 2)
        interior_mask = self.R_inf <= (self.r_taper_start - 2.0 * self.dx)
        max_lap_int = float(torch.max(torch.abs(lap_q[interior_mask])).item()) if torch.any(interior_mask) else 0.0
        return {"poisson_rel_err": poisson_err, "max_interior_laplacian_7pt": max_lap_int}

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

    def measure(self, psi, r_core_cut=None, M0_ref=None, do_fwhm=False, do_energy=False):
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

        if r_core_cut is not None:
            dR2 = (self.X - xp)**2 + (self.Y - yp)**2 + (self.Z - zp)**2
            M_mov = float(torch.sum(rho * (dR2 <= r_core_cut**2)).item() * self.dV)
        else:
            M_mov = M_box

        mass_in_taper = float(torch.sum(rho * (self.R_inf > self.r_taper_start)).item() * self.dV / M_ref)
        eta_cell = rho_max * self.dV / M_ref

        out = {
            "M_box": M_box,
            "M_core_mov": M_mov,
            "rho_max": rho_max,
            "eta_cell_pct": 100.0 * eta_cell,
            "mass_in_taper_frac": mass_in_taper,
            "r_peak": [xp, yp, zp],
        }
        if do_fwhm:
            fx = self._fwhm_1d(rho[:, iy, iz].detach().cpu().numpy())
            fy = self._fwhm_1d(rho[ix, :, iz].detach().cpu().numpy())
            fz = self._fwhm_1d(rho[ix, iy, :].detach().cpu().numpy())
            out["fwhm_min_dx"] = min(fx, fy, fz)
            out["fwhm_xyz_dx"] = [fx, fy, fz]
        if do_energy:
            psi_k = torch.fft.fftn(psi)
            E_kin = 0.5 * float(torch.sum(self.K2 * (psi_k.real**2 + psi_k.imag**2)).item() * self.dV / (self.N**3))
            Phi = self.phi_grav(rho)
            E_grav = 0.5 * float(torch.sum(Phi * rho).item() * self.dV)
            E_int = -0.5 * float(torch.sum(rho * rho).item() * self.dV)
            out["E_iso"] = E_kin + E_grav + E_int
            out["virial"] = (2.0 * E_kin + E_grav + 3.0 * E_int) / max(E_kin, 1e-12)
        return out

    def prepare_ground_state(self, M_target, dtau=0.0004, max_steps=140, tol=1e-9):
        """Warm-start from Seat B5's independent 1D radial shooting solver, then polish in 3D FP64."""
        phi0_crit = 2.55292561
        p_match = brentq(lambda p: vb.shoot_radial_state(p, r_max=20.0)["M"] - M_target, 0.1, phi0_crit, xtol=1e-9)
        st_1d = vb.shoot_radial_state(p_match, r_max=20.0)
        r_np = self.R.detach().cpu().numpy()
        psi_np = np.interp(r_np, st_1d["r_grid"], st_1d["phi_grid"], left=st_1d["phi_grid"][0], right=0.0)
        psi = torch.from_numpy(psi_np).to(device=self.device, dtype=torch.complex128)
        psi = psi * (math.sqrt(M_target) / torch.sqrt(torch.sum(psi.real**2 + psi.imag**2) * self.dV))

        kin_half = torch.exp(-0.25 * self.K2 * dtau)
        prev_E = self.measure(psi, do_energy=True)["E_iso"]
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
            if step % 30 == 0:
                diag = self.measure(psi, do_fwhm=True, do_energy=True)
                if abs(diag["E_iso"] - prev_E) < tol * max(1.0, abs(diag["E_iso"])) and abs(diag["virial"]) < 1e-3:
                    diag["steps"] = step
                    return psi, diag
                prev_E = diag["E_iso"]
        diag = self.measure(psi, do_fwhm=True, do_energy=True)
        diag["steps"] = max_steps
        return psi, diag

    def _step_block(self, psi, t0, n_steps, dt, V_ext_fn):
        # Single-use kernels (no unbounded caching!)
        kin_half = torch.exp((-0.25j * dt) * self.K2)
        kin_full = torch.exp((-0.5j * dt) * self.K2)
        damp = torch.exp(-dt * self.W_abs) if torch.any(self.W_abs > 0) else None

        psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_half)
        for s in range(n_steps):
            t_mid = t0 + (s + 0.5) * dt
            rho = psi.real**2 + psi.imag**2
            Phi = self.phi_grav(rho)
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
        dt_base=0.0020,
        V_ext_fn=None,
        record_every=20,
        rho_stop=20.0,
        focus_targets=(5.0, 10.0, 15.0),
        r_core_cut=2.48,
        capture_at=None,
    ):
        psi = psi0.clone()
        d0 = self.measure(psi, r_core_cut=r_core_cut, do_fwhm=True)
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
            psi = self._step_block(psi, t, n_steps, dt_actual, V_ext_fn)
            t += chunk_time

            d = self.measure(psi, r_core_cut=r_core_cut, M0_ref=M0, do_fwhm=False)
            rho_cur = d["rho_max"]
            rho_ratio = rho_cur / rho0
            max_rho_ratio = max(max_rho_ratio, rho_ratio)

            for tgt in focus_targets:
                key = f"{tgt:.0f}x"
                if key not in crossings and rho_ratio >= tgt:
                    frac_step = (tgt - rho_prev) / max(rho_ratio - rho_prev, 1e-12)
                    t_cross = t_prev + max(0.0, min(1.0, frac_step)) * (t - t_prev)
                    df = self.measure(psi, r_core_cut=r_core_cut, M0_ref=M0, do_fwhm=True)
                    crossings[key] = {
                        "t_cross": round(float(t_cross), 5),
                        "t_step": round(float(t), 5),
                        "rho_ratio_at_step": round(float(rho_ratio), 4),
                        "eta_cell_pct": round(df["eta_cell_pct"], 4),
                        "fwhm_min_dx": round(df["fwhm_min_dx"], 3),
                        "fwhm_xyz_dx": [round(x, 3) for x in df["fwhm_xyz_dx"]],
                        "M_core_mov_frac": round(df["M_core_mov"] / M0, 4),
                        "M_box_frac": round(df["M_box"] / M0, 4),
                        "mass_in_taper_frac": round(df["mass_in_taper_frac"], 6),
                    }
                    if capture_at is not None and abs(tgt - capture_at) < 1e-6 and captured_psi is None:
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

        d_end = self.measure(psi, r_core_cut=r_core_cut, M0_ref=M0, do_fwhm=True, do_energy=True)
        return psi, {
            "outcome": outcome,
            "t_final": round(float(t), 5),
            "rho0": round(float(rho0), 5),
            "max_rho_ratio": round(float(max_rho_ratio), 4),
            "M_box_final_frac": round(d_end["M_box"] / M0, 4),
            "M_core_mov_final_frac": round(d_end["M_core_mov"] / M0, 4),
            "mass_in_taper_final": round(d_end["mass_in_taper_frac"], 6),
            "E_iso_final": round(d_end["E_iso"], 5),
            "crossings": crossings,
        }, captured_psi, captured_info


def h_zero_integral_deriv(t, tr, nu):
    """Exact zero-integral ramp h_ZI(t) = d/dt[r(t) sin(nu t)/nu] for t < tr, cos(nu t) for t >= tr."""
    if t < tr:
        r = 0.5 * (1.0 - math.cos(PI * t / tr))
        dr = 0.5 * (PI / tr) * math.sin(PI * t / tr)
        return r * math.cos(nu * t) + (dr / nu) * math.sin(nu * t)
    return math.cos(nu * t)


# =============================================================================
# TEST 1: 160^3 Full-FP64 Resolution & Tide-Off + Phase Sensitivity
# =============================================================================

def verify_test1_160_and_phase():
    print("\n" + "=" * 80)
    print("TEST 1: 160^3 FULL-FP64 RESOLUTION (FWHM>=6dx) + 5x TIDE-OFF + PHASE CONTROLS")
    print("=" * 80, flush=True)
    r_core = 3.2 * R_RMS_REF
    out = {}

    # Independent quadrature verification of ZI_3cyc at nu = 4.5*wQ
    nu_45 = 4.5 * WQ_REF
    Om2_45 = KAPPA_POND_REF * nu_45
    T_45 = 2.0 * PI / nu_45
    tr_z3 = 3.0 * T_45
    int_zi3, _ = quad(lambda tt: h_zero_integral_deriv(tt, tr_z3, nu_45), 0.0, tr_z3, epsabs=1e-14, epsrel=1e-13, limit=200)
    out["zi3_integral_0_to_tr"] = float(int_zi3)
    print(f"  [Quadrature Check ZI_3cyc nu=4.5*wQ]: int_0^{{t_r}} h_ZI dt = {int_zi3:+.3e}", flush=True)

    # 1A. 160^3 Full FP64 on nu=4.5*wQ ZI_3cyc + direct 160^3 5x tide-off
    torch.cuda.reset_peak_memory_stats()
    t0 = time.time()
    s160 = IndependentVGF3DGPP_R5(N=160, L=10.0, use_sponge=True, sponge_strength=1.5)
    audit160 = s160.verify_poisson_and_laplacian()
    psi160, d0_160 = s160.prepare_ground_state(M_FLAG, dtau=0.0004, max_steps=140)
    dt_45 = 0.00105  # Independent timestep (B2 used ~0.001158)
    _, res_45_160, psi5_45, info5_45 = s160.evolve_focus(
        psi160, 4.0, dt_base=dt_45,
        V_ext_fn=lambda t: (Om2_45 * h_zero_integral_deriv(t, tr_z3, nu_45)) * s160.Q_vac_z,
        record_every=15, rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0),
        r_core_cut=r_core, capture_at=5.0,
    )
    irr_45 = None
    if psi5_45 is not None:
        _, ri45, _, _ = s160.evolve_focus(
            psi5_45, 2.0, dt_base=0.0018, V_ext_fn=None,
            record_every=5, rho_stop=4.5, focus_targets=(2.0, 3.0, 4.0), r_core_cut=r_core,
        )
        irr_45 = {
            "start_rho_over_rho0": round(ri45["rho0"] / d0_160["rho_max"], 3),
            "final_rho_over_rho0": round(ri45["rho0"] * ri45["max_rho_ratio"] / d0_160["rho_max"], 2),
            "dt_isolated": ri45["t_final"],
            "outcome_isolated": ri45["outcome"],
            "M_core_mov_frac": ri45["M_core_mov_final_frac"],
        }
    vram_45_mb = round(torch.cuda.max_memory_allocated() / 1e6, 1)
    out["nu4p5_ZI3cyc_160_fp64"] = {
        "N": 160, "L": 10.0, "dx": s160.dx, "dt_base": dt_45,
        "audit": audit160, "gs_virial": round(d0_160["virial"], 6),
        "vram_mb": vram_45_mb, "runtime_sec": round(time.time() - t0, 1),
        "irr_from_5x": irr_45, **res_45_160,
    }
    c5 = res_45_160["crossings"].get("5x", {})
    c15 = res_45_160["crossings"].get("15x", {})
    print(
        f"  [160^3 FP64 nu=4.5*wQ ZI_3cyc] ({out['nu4p5_ZI3cyc_160_fp64']['runtime_sec']}s, {vram_45_mb:.0f}MB): "
        f"{res_45_160['outcome']} t5={c5.get('t_cross')} (B2:1.96139) eta={c5.get('eta_cell_pct')}% "
        f"FWHM={c5.get('fwhm_min_dx')}dx Mmov(5x)={c5.get('M_core_mov_frac')} t15={c15.get('t_cross')} | irr={irr_45}",
        flush=True,
    )
    del psi5_45

    # 1B. 160^3 Full FP64 on flagship nu = 2.2*wQ, Om0 = 3.2*Os + 5x tide-off
    torch.cuda.reset_peak_memory_stats()
    t1 = time.time()
    Om2_22 = OM0_2P2 ** 2
    dt_22 = 0.0020  # Independent timestep (B2 used 0.0025)
    _, res_22_160, psi5_22, info5_22 = s160.evolve_focus(
        psi160, 10.0, dt_base=dt_22,
        V_ext_fn=lambda t: (0.5 * (1.0 - math.cos(PI * min(t / TR_REF, 1.0))) * Om2_22 * math.cos(NU_2P2 * t)) * s160.Q_vac_z,
        record_every=20, rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0),
        r_core_cut=r_core, capture_at=5.0,
    )
    irr_22 = None
    if psi5_22 is not None:
        _, ri22, _, _ = s160.evolve_focus(
            psi5_22, 2.0, dt_base=0.0018, V_ext_fn=None,
            record_every=5, rho_stop=4.5, focus_targets=(2.0, 3.0, 4.0), r_core_cut=r_core,
        )
        irr_22 = {
            "start_rho_over_rho0": round(ri22["rho0"] / d0_160["rho_max"], 3),
            "final_rho_over_rho0": round(ri22["rho0"] * ri22["max_rho_ratio"] / d0_160["rho_max"], 2),
            "dt_isolated": ri22["t_final"],
            "outcome_isolated": ri22["outcome"],
            "M_core_mov_frac": ri22["M_core_mov_final_frac"],
        }
    vram_22_mb = round(torch.cuda.max_memory_allocated() / 1e6, 1)
    out["nu2p2_flagship_160_fp64"] = {
        "N": 160, "L": 10.0, "dx": s160.dx, "dt_base": dt_22,
        "vram_mb": vram_22_mb, "runtime_sec": round(time.time() - t1, 1),
        "irr_from_5x": irr_22, **res_22_160,
    }
    c5b = res_22_160["crossings"].get("5x", {})
    c15b = res_22_160["crossings"].get("15x", {})
    print(
        f"  [160^3 FP64 nu=2.2*wQ phi=0] ({out['nu2p2_flagship_160_fp64']['runtime_sec']}s, {vram_22_mb:.0f}MB): "
        f"{res_22_160['outcome']} t5={c5b.get('t_cross')} (B2:7.36526) eta={c5b.get('eta_cell_pct')}% "
        f"FWHM={c5b.get('fwhm_min_dx')}dx Mmov(5x)={c5b.get('M_core_mov_frac')} t15={c15b.get('t_cross')} | irr={irr_22}",
        flush=True,
    )
    del s160, psi160, psi5_22
    torch.cuda.empty_cache()

    # 1C. Phase-sensitivity spot-check at 96^3 Full FP64
    s96 = IndependentVGF3DGPP_R5(N=96, L=10.0, use_sponge=True, sponge_strength=1.5)
    psi96, _ = s96.prepare_ground_state(M_FLAG, dtau=0.0004, max_steps=140)
    phase_spot = {}
    for lbl, nr, phi, dt_u, te in [
        ("nu2p2_phi_0",   2.2, 0.0,      0.0020, 10.0),
        ("nu2p2_phi_pi",  2.2, PI,       0.0020, 10.0),
        ("nu4p5_phi_0",   4.5, 0.0,      0.00105, 5.0),
        ("nu4p5_phi_pi2", 4.5, 0.5 * PI, 0.00105, 5.0),
        ("nu4p5_phi_pi",  4.5, PI,       0.00105, 5.0),
    ]:
        nu_v = nr * WQ_REF
        om2_v = KAPPA_POND_REF * nu_v
        _, rp, _, _ = s96.evolve_focus(
            psi96, te, dt_base=dt_u,
            V_ext_fn=lambda t, _om2=om2_v, _nu=nu_v, _ph=phi: (
                0.5 * (1.0 - math.cos(PI * min(t / TR_REF, 1.0))) * _om2 * math.cos(_nu * t + _ph)
            ) * s96.Q_vac_z,
            record_every=20, rho_stop=20.0, focus_targets=(5.0, 15.0), r_core_cut=r_core,
        )
        phase_spot[lbl] = rp
        print(
            f"  [Phase Spot 96^3 {lbl:14s}]: {rp['outcome']:17s} max_rho={rp['max_rho_ratio']:6.2f}x "
            f"t5={rp['crossings'].get('5x',{}).get('t_cross')} Mmov={rp['M_core_mov_final_frac']}",
            flush=True,
        )
    out["phase_spot_checks_96"] = phase_spot
    del s96, psi96
    torch.cuda.empty_cache()
    return out


# =============================================================================
# TEST 2: Matched-dx Box-Size & Taper-Radius Control (nu = 4.5*wQ ZI_3cyc)
# =============================================================================

def verify_test2_matched_dx():
    print("\n" + "=" * 80)
    print("TEST 2: MATCHED-dx (dx = 10/96 = 0.104167 IDENTICAL!) BOX & TAPER CONTROL")
    print("=" * 80, flush=True)
    r_core = 3.2 * R_RMS_REF
    nu_45 = 4.5 * WQ_REF
    Om2_45 = KAPPA_POND_REF * nu_45
    tr_z3 = 3.0 * (2.0 * PI / nu_45)
    dt_45 = 0.00105

    configs = [
        ("L10_96_baseline",     96,  10.0,               4.20, 4.95, None,  None),
        ("L13p33_128_outertap", 128, 10.0 * 128.0 / 96.0, 5.60, 6.60, 5.467, 6.667),
    ]
    runs = {}
    for lbl, N, L, rt0, rt1, rc0, rc1 in configs:
        torch.cuda.reset_peak_memory_stats()
        t0 = time.time()
        s = IndependentVGF3DGPP_R5(
            N=N, L=L, use_sponge=True, sponge_strength=1.5,
            r_cap_start=rc0, r_cap_end=rc1, r_taper_start=rt0, r_taper_end=rt1,
        )
        audit = s.verify_poisson_and_laplacian()
        psi0, _ = s.prepare_ground_state(M_FLAG, dtau=0.0004, max_steps=140)
        _, res, _, _ = s.evolve_focus(
            psi0, 4.0, dt_base=dt_45,
            V_ext_fn=lambda t: (Om2_45 * h_zero_integral_deriv(t, tr_z3, nu_45)) * s.Q_vac_z,
            record_every=15, rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core,
        )
        vram_mb = round(torch.cuda.max_memory_allocated() / 1e6, 1)
        runs[lbl] = {
            "N": N, "L": round(L, 6), "dx": round(s.dx, 7), "r_taper": [rt0, rt1],
            "audit": audit, "vram_mb": vram_mb, "runtime_sec": round(time.time() - t0, 1), **res,
        }
        c5 = res["crossings"].get("5x", {})
        print(
            f"  [{lbl:20s} dx={s.dx:.7f}] ({runs[lbl]['runtime_sec']}s, {vram_mb:.0f}MB): "
            f"lap_int={audit['max_interior_laplacian_7pt']:.2e}, t5={c5.get('t_cross')}, "
            f"t15={res['crossings'].get('15x',{}).get('t_cross')}, M_taper(5x)={c5.get('mass_in_taper_frac'):.2e}",
            flush=True,
        )
        del s, psi0
        torch.cuda.empty_cache()

    t5_a = runs["L10_96_baseline"]["crossings"]["5x"]["t_cross"]
    t5_b = runs["L13p33_128_outertap"]["crossings"]["5x"]["t_cross"]
    rel_diff_pct = 100.0 * abs(t5_b - t5_a) / t5_a
    print(f"  -> Matched-dx t(5x) relative difference: {rel_diff_pct:.5f}% (criterion < 0.05%)", flush=True)
    runs["t5_rel_diff_pct"] = rel_diff_pct
    return runs


# =============================================================================
# TEST 3: Direct Mechanism Proof — O(1/nu^2) Convergence to Static V_pond(r)
# =============================================================================

def verify_test3_vpond_convergence():
    print("\n" + "=" * 80)
    print("TEST 3: O(1/nu^2) CONVERGENCE TO STATIC V_pond(r) & nu=6*wQ ONSET BRACKET (96^3 FP64)")
    print("=" * 80, flush=True)
    r_core = 3.2 * R_RMS_REF
    s96 = IndependentVGF3DGPP_R5(N=96, L=10.0, use_sponge=True, sponge_strength=1.5)
    psi96, _ = s96.prepare_ground_state(M_FLAG, dtau=0.0004, max_steps=140)

    # 3A. Exact static V_pond(r) = (kappa_pond^2 / 4) * (x^2 + y^2 + 4*z^2) (tapered & untapered)
    kp2 = KAPPA_POND_REF ** 2
    S_untap = 0.25 * (s96.X**2 + s96.Y**2 + 4.0 * s96.Z**2)
    static_runs = {}
    for lbl, S_fld in [("static_Vpond_tapered", s96.S_pond), ("static_Vpond_untapered", S_untap)]:
        _, rs, _, _ = s96.evolve_focus(
            psi96, 5.0, dt_base=0.0015,
            V_ext_fn=lambda t, _S=S_fld: (kp2 * (0.5 * (1.0 - math.cos(PI * min(t / TR_REF, 1.0))))**2) * _S,
            record_every=20, rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core,
        )
        static_runs[lbl] = rs
        print(
            f"  [{lbl:23s}] {rs['outcome']}: t5={rs['crossings']['5x']['t_cross']} "
            f"t15={rs['crossings']['15x']['t_cross']} Mmov={rs['M_core_mov_final_frac']}",
            flush=True,
        )
    del S_untap
    t5_static = static_runs["static_Vpond_tapered"]["crossings"]["5x"]["t_cross"]

    # 3B. Full 3D AC at nu/wQ in {4.5, 6.0, 8.0, 10.0} holding kappa_pond = 1.008220 fixed
    freq_seq = []
    for nr in [4.5, 6.0, 8.0, 10.0]:
        nu = nr * WQ_REF
        Om0_2 = KAPPA_POND_REF * nu
        dt_u = min(0.0014, (2.0 * PI / nu) / 84.0)  # independent dt >= 84 steps/cycle
        _, rac, _, _ = s96.evolve_focus(
            psi96, 6.0, dt_base=dt_u,
            V_ext_fn=lambda t, _Om2=Om0_2, _nu=nu: (
                0.5 * (1.0 - math.cos(PI * min(t / TR_REF, 1.0))) * _Om2 * math.cos(_nu * t)
            ) * s96.Q_vac_z,
            record_every=20, rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=r_core,
        )
        t5 = rac["crossings"].get("5x", {}).get("t_cross")
        rel = (t5 - t5_static) / t5_static if t5 is not None else None
        freq_seq.append({
            "nu_over_wQ": nr, "nu": round(nu, 5), "Om0": round(math.sqrt(Om0_2), 5),
            "q_z": round(4.0 * KAPPA_POND_REF / nu, 4), "dt_base": round(dt_u, 6),
            "rel_diff_t5_vs_static": round(rel, 5) if rel is not None else None, **rac,
        })
        print(
            f"  [AC nu={nr:4.1f}*wQ dt={dt_u:.5f}]: {rac['outcome']} t5={t5} "
            f"(rel={rel:+.2%}) t15={rac['crossings'].get('15x',{}).get('t_cross')} "
            f"Mmov={rac['M_core_mov_final_frac']}",
            flush=True,
        )

    # 3C. Onset threshold brackets (t_win = 18.0, rho_stop = 15.0)
    t_win = 18.0
    onset_static = []
    for kp_s in [0.2787, 0.3134]:
        _, rst, _, _ = s96.evolve_focus(
            psi96, t_win, dt_base=0.0025,
            V_ext_fn=lambda t, _kp2=kp_s**2: (_kp2 * (0.5 * (1.0 - math.cos(PI * min(t / TR_REF, 1.0))))**2) * s96.S_pond,
            record_every=25, rho_stop=15.0, focus_targets=(5.0, 10.0), r_core_cut=r_core,
        )
        onset_static.append({"kappa_pond": kp_s, **rst})
        print(f"  [Static Onset kp={kp_s:.4f}]: {rst['outcome']} max_rho={rst['max_rho_ratio']:.3f}x t5={rst['crossings'].get('5x',{}).get('t_cross')}", flush=True)

    onset_ac6 = []
    nu_6 = 6.0 * WQ_REF
    dt_6 = min(0.0014, (2.0 * PI / nu_6) / 80.0)
    for kp_a in [0.32, 0.36]:
        om2_a = kp_a * nu_6
        _, ra6, _, _ = s96.evolve_focus(
            psi96, t_win, dt_base=dt_6,
            V_ext_fn=lambda t, _om2=om2_a, _nu=nu_6: (
                0.5 * (1.0 - math.cos(PI * min(t / TR_REF, 1.0))) * _om2 * math.cos(_nu * t)
            ) * s96.Q_vac_z,
            record_every=25, rho_stop=15.0, focus_targets=(5.0, 10.0), r_core_cut=r_core,
        )
        onset_ac6.append({"kappa_pond": kp_a, **ra6})
        print(f"  [nu=6*wQ Onset kp={kp_a:.2f}]: {ra6['outcome']} max_rho={ra6['max_rho_ratio']:.3f}x t5={ra6['crossings'].get('5x',{}).get('t_cross')} Mmov={ra6['M_core_mov_final_frac']}", flush=True)

    del s96, psi96
    torch.cuda.empty_cache()
    return {
        "static_Vpond_runs": static_runs,
        "freq_scaling_96": freq_seq,
        "onset_static_bracket_96": onset_static,
        "onset_nu6wQ_bracket_96": onset_ac6,
    }


# =============================================================================
# TEST 4: Independent 27-Run Keplerian Recount + Unrounded chi = 4.500000 Check
# =============================================================================

def verify_test4_kepler_recount_and_chi():
    print("\n" + "=" * 80)
    print("TEST 4: 27-RUN KEPLERIAN RECOUNT & UNROUNDED chi = 4.500000 GPU CHECK")
    print("=" * 80, flush=True)

    r4_path = SEAT2_DIR / "round4_gpu_results.json"
    r4 = json.loads(r4_path.read_text(encoding="utf-8"))
    p2 = r4["part2_physical_keplerian_unbinding"]

    groups = [
        ("circular_96", p2["circular_96"]),
        ("eccentric_96", p2["eccentric_96"]),
        ("kepler_kapitza_test_96", p2["kepler_kapitza_test_96"]),
    ]
    R_rms_map = {0.92: 1.003, 0.98: 0.820, 0.99: 0.775}
    totals = {"total": 0, "collapse": 0, "disrupted": 0, "bound": 0, "E_rem_pos": 0, "E_rem_neg": 0}
    by_group = {}
    neg_remnants = []
    bound_pos_E = []
    kap_seps = []

    for gname, rows in groups:
        gc = {"total": len(rows), "collapse": 0, "disrupted": 0, "bound": 0, "E_rem_pos": 0, "E_rem_neg": 0}
        for r in rows:
            outc = r["outcome"]
            E_rem = float(r["coast"]["E_rem_final"])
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

            frac = r["frac"]
            M_star = frac * M_CRIT_REF_B5
            R_rms = R_rms_map[frac]
            n_orb = float(r["n_orb"])
            q_m = float(r.get("q_m", r.get("q_m_Om2_over_n2")))
            a_sep = (M_star / ((1.0 - q_m) * (n_orb ** 2))) ** (1.0 / 3.0)

            rec_short = {
                "group": gname, "frac": frac, "q_m": q_m, "n_orb": n_orb,
                "outcome": outc, "E_rem_final": E_rem,
                "M_box_final_frac": r["coast"]["M_box_final_frac"],
                "M_core_mov_final_frac": r["coast"]["M_core_mov_final_frac"],
                "a_sep": round(a_sep, 4), "a_over_R_rms": round(a_sep / R_rms, 3),
            }
            if E_rem < 0.0:
                neg_remnants.append(rec_short)
            elif outc == "BOUND_OSCILLATION":
                bound_pos_E.append(rec_short)
            if gname == "kepler_kapitza_test_96":
                kap_seps.append(rec_short)

        by_group[gname] = gc
        for k in totals:
            totals[k] += gc[k]

    print(f"  [27-Run Programmatic Recount]: totals = {totals}", flush=True)
    for k, v in by_group.items():
        print(f"    {k:24s}: {v}", flush=True)
    print(f"  [Negative E_rem runs ({len(neg_remnants)})]: {[(x['frac'], x['q_m'], x['E_rem_final'], x['M_core_mov_final_frac']) for x in neg_remnants]}", flush=True)
    print(f"  [Bound E_rem > 0 ({len(bound_pos_E)})]: {[(x['frac'], x['q_m'], x['E_rem_final'], x['M_box_final_frac']) for x in bound_pos_E]}", flush=True)
    print(f"  [Kapitza cross-test separations]: {[(x['q_m'], x['a_sep'], x['a_over_R_rms']) for x in kap_seps]}", flush=True)

    # Exact unrounded chi = 4.500000000000000 GPU sanity check at M/Mc=0.98, 96^3 Full FP64
    M_98 = 0.98 * M_CRIT_REF_B5
    om_z_45 = 0.883
    om_K_45 = om_z_45 / math.sqrt(4.5)  # 0.4162501918584810 (unrounded FP64)
    chi_exact = (om_z_45 / om_K_45) ** 2
    s96 = IndependentVGF3DGPP_R5(N=96, L=10.5, use_sponge=True, sponge_strength=1.5)
    psi98, _ = s96.prepare_ground_state(M_98, dtau=0.0004, max_steps=140)
    Q_prolate_x = 0.5 * (s96.Y**2 + s96.Z**2 - 2.0 * s96.X**2) * s96.win
    V_disk_z = 0.5 * (s96.Z**2) * s96.win
    t_r98 = 0.5 * (2.0 * PI / 2.818481)
    _, res_chi45, _, _ = s96.evolve_focus(
        psi98, 12.0, dt_base=0.0025,
        V_ext_fn=lambda t: (0.5 * (1.0 - math.cos(PI * min(t / t_r98, 1.0)))) * ((om_K_45**2) * Q_prolate_x + (om_z_45**2) * V_disk_z),
        record_every=20, rho_stop=20.0, focus_targets=(5.0, 10.0, 15.0), r_core_cut=3.2 * 0.8196,
    )
    print(
        f"  [Unrounded chi={chi_exact:.15f} (Om_z={om_z_45}, Om_K={om_K_45:.16f}) 96^3 FP64]: "
        f"{res_chi45['outcome']} max_rho={res_chi45['max_rho_ratio']} t5={res_chi45['crossings'].get('5x',{}).get('t_cross')} "
        f"Mmov={res_chi45['M_core_mov_final_frac']}",
        flush=True,
    )
    del s96, psi98, Q_prolate_x, V_disk_z
    torch.cuda.empty_cache()

    return {
        "recount_totals": totals,
        "recount_by_group": by_group,
        "negative_E_rem_runs": neg_remnants,
        "bound_positive_E_rem_runs": bound_pos_E,
        "kapitza_cross_test_separations": kap_seps,
        "unrounded_chi_4p5_gpu_check": {
            "Om_z": om_z_45, "Om_K": om_K_45, "chi_exact": chi_exact, **res_chi45,
        },
    }


def main():
    t0_all = time.time()
    out = {
        "meta": {
            "seat": "B5 (Independent Verifier)",
            "phase": "Round 5 Phase 2 (Exclusive RTX 5080 GPU Verification)",
            "gpu": torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU",
            "threads": 4,
            "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S"),
        },
        "test1_160_and_phase": verify_test1_160_and_phase(),
        "test2_matched_dx": verify_test2_matched_dx(),
        "test3_vpond_convergence": verify_test3_vpond_convergence(),
        "test4_kepler_and_chi": verify_test4_kepler_recount_and_chi(),
    }
    out["meta"]["total_elapsed_sec"] = round(time.time() - t0_all, 1)

    res_path = SEAT5_DIR / "round5_phase2_gpu_results.json"
    res_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nALL ROUND 5 PHASE 2 VERIFICATION TESTS COMPLETE in {out['meta']['total_elapsed_sec']}s! Saved {res_path}", flush=True)


if __name__ == "__main__":
    main()
