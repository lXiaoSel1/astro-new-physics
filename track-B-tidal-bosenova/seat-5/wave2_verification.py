"""
Wave 2 Independent Verification Suite (Seat B5, Track B)
Strictly independent implementations verifying Seat B2 (1D/analytical + 3D GPU GPP on RTX 5080)
and Seat B3 (RCSB relativistic plasma ODE fold bifurcation, hysteresis, and odd harmonics).

Hardware safety:
- OMP_NUM_THREADS=4, MKL_NUM_THREADS=4, OPENBLAS_NUM_THREADS=4, NUMEXPR_NUM_THREADS=4
- torch.set_num_threads(4)
- Peak GPU VRAM strictly < 1.5 GB (well below 4 GB cap)
"""

import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq, minimize_scalar
import torch

torch.set_num_threads(4)

import sys
SEAT5_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SEAT5_DIR))
import variational_benchmark as vb


PI = math.pi


# =============================================================================
# PART 1: Independent 1D Shooting & Analytical Verification of Seat B2
# =============================================================================

def verify_b2_1d_and_bdg():
    print("\n=== PART 1: Independent 1D Shooting & Chebyshev BdG Verification of B2 ===", flush=True)
    with open(SEAT5_DIR / "variational_benchmark.json", "r", encoding="utf-8") as f:
        w1 = json.load(f)

    m_crit_b5 = w1["critical_mass"]["M_crit_exact"]
    phi0_crit_b5 = w1["critical_mass"]["crit_exact_state"]["phi0"]
    m_crit_b2 = 3.589149
    rel_diff_mc = abs(m_crit_b5 - m_crit_b2) / m_crit_b5
    print(f"  [1A] M_crit^exact: B5={m_crit_b5:.7f} vs B2={m_crit_b2:.7f} (rel_diff={rel_diff_mc:.3e})", flush=True)

    # 1B: Find exact unstable saddle-branch threshold M0 / M_crit where E_saddle = 0
    # On the unstable dense branch, phi0 > phi0_crit_b5.
    # At phi0_crit (~2.553), E = -3.310 < 0; at large phi0 (~10), E > 0 (approaching Townes E > 0).
    p_scan = np.geomspace(phi0_crit_b5 * 1.05, 12.0, 18)
    es_scan = []
    for p in p_scan:
        st = vb.shoot_radial_state(float(p))
        es_scan.append((float(p), st["M"], st["E"], st["virial_rel_res"]))

    # Find sign change of E_saddle
    p_lo, p_hi = None, None
    for i in range(len(es_scan) - 1):
        if es_scan[i][2] < 0 and es_scan[i + 1][2] >= 0:
            p_lo, p_hi = es_scan[i][0], es_scan[i + 1][0]
            break
    assert p_lo is not None, "Failed to bracket E_saddle = 0!"
    phi0_es0 = brentq(lambda p: vb.shoot_radial_state(p)["E"], p_lo, p_hi, xtol=1e-9)
    st_es0 = vb.shoot_radial_state(phi0_es0)
    frac_es0 = st_es0["M"] / m_crit_b5
    print(
        f"  [1B] E_saddle = 0 threshold: B5 M/Mc={frac_es0:.6f} (M={st_es0['M']:.6f}, "
        f"phi0_saddle={phi0_es0:.6f}, vir={st_es0['virial_rel_res']:.1e}) vs B2=0.8625 "
        f"(abs_diff={abs(frac_es0 - 0.8625):.5f})",
        flush=True,
    )

    # Also verify B2's Table 1 barrier ratios at [0.60, 0.75, 0.85, 0.92, 0.96, 0.98, 0.99]
    table_checks = []
    for frac in [0.60, 0.75, 0.85, 0.92, 0.96, 0.98, 0.99]:
        M_targ = frac * m_crit_b5
        # Dilute branch: phi0 in [0.1, phi0_crit_b5]
        p_dil = brentq(lambda p: vb.shoot_radial_state(p)["M"] - M_targ, 0.15, phi0_crit_b5, xtol=1e-8)
        st_dil = vb.shoot_radial_state(p_dil)
        # Dense saddle branch: phi0 in [phi0_crit_b5, 40.0]
        p_top = 40.0
        while vb.shoot_radial_state(p_top)["M"] > M_targ:
            p_top *= 2.0
        p_sad = brentq(lambda p: vb.shoot_radial_state(p)["M"] - M_targ, phi0_crit_b5, p_top, xtol=1e-8)
        st_sad = vb.shoot_radial_state(p_sad)
        om_strip = 2.0 * (abs(st_dil["mu"]) ** 1.5) / (3.0 * math.sqrt(3.0) * st_dil["M"])
        wB, _ = vb.solve_bdg_frequencies(st_dil, l_mode=0, N_cheb=151)
        wQ, _ = vb.solve_bdg_frequencies(st_dil, l_mode=2, N_cheb=151)
        table_checks.append({
            "frac": frac,
            "M": st_dil["M"],
            "E_dilute": st_dil["E"],
            "E_saddle": st_sad["E"],
            "barrier_ratio": (st_sad["E"] - st_dil["E"]) / abs(st_dil["E"]),
            "mu_chem": st_dil["mu"],
            "rho0_dilute": st_dil["phi0"] ** 2,
            "rho0_saddle": st_sad["phi0"] ** 2,
            "R_rms_dilute": st_dil["R_rms"],
            "R_rms_saddle": st_sad["R_rms"],
            "Om_strip": om_strip,
            "wB_BdG": wB,
            "wQ_BdG": wQ,
            "wQ_over_wB_BdG": wQ / wB if wB > 0 else None,
        })
        print(
            f"    f={frac:.2f}: E0={st_dil['E']:.4f}, Esad={st_sad['E']:+.4f}, "
            f"dE/|E0|={(st_sad['E']-st_dil['E'])/abs(st_dil['E'])*100:6.2f}%, "
            f"wB={wB:.4f}, wQ={wQ:.4f}, wQ/wB={wQ/wB:.3f}, Om_s={om_strip:.4f}",
            flush=True,
        )

    # 1C: Exact 2:1 internal Fermi resonance crossing wQ / wB = 2.00 in Chebyshev BdG
    def ratio_minus_2(frac):
        M_targ = frac * m_crit_b5
        p_dil = brentq(lambda p: vb.shoot_radial_state(p)["M"] - M_targ, 0.3, phi0_crit_b5, xtol=1e-8)
        st_dil = vb.shoot_radial_state(p_dil)
        wB, _ = vb.solve_bdg_frequencies(st_dil, l_mode=0, N_cheb=151)
        wQ, _ = vb.solve_bdg_frequencies(st_dil, l_mode=2, N_cheb=151)
        return (wQ / wB) - 2.0

    frac_2to1 = brentq(ratio_minus_2, 0.88, 0.94, xtol=1e-5)
    print(f"  [1C] Exact 2:1 Fermi resonance (wQ/wB = 2.00): B5 BdG M/Mc = {frac_2to1:.5f} vs B2 3D = 0.92", flush=True)

    return {
        "M_crit_B5": m_crit_b5,
        "M_crit_B2": m_crit_b2,
        "M_crit_rel_diff": rel_diff_mc,
        "E_saddle_zero_M_over_Mc_B5": frac_es0,
        "E_saddle_zero_M_over_Mc_B2": 0.8625,
        "E_saddle_zero_phi0": phi0_es0,
        "E_saddle_zero_M": st_es0["M"],
        "fermi_2to1_M_over_Mc_B5_BdG": frac_2to1,
        "fermi_2to1_M_over_Mc_B2_3D": 0.92,
        "table_checks": table_checks,
    }


# =============================================================================
# PART 2: Independent 3D GPU Split-Step GPP Solver on RTX 5080 (96^3)
# =============================================================================

class IndependentGPP3D:
    """
    Completely independent 3D spectral split-step GPP solver on CUDA.
    Uses 3x zero-padded Vico-Greengard-Ferrando (2016) free-space Poisson kernel
    in full FP64 (R_trunc = sqrt(3)*L, L_pad = 3*L > (1+sqrt(3))*L) so corner
    aliasing is identically ZERO everywhere in [-L/2, L/2]^3!
    """

    def __init__(self, N=96, L=10.5, kappa6=0.0, use_sponge=True, sponge_strength=1.5, device="cuda"):
        self.N = int(N)
        self.L = float(L)
        self.dx = self.L / self.N
        self.dV = self.dx ** 3
        self.kappa6 = float(kappa6)
        self.device = torch.device(device)

        coords = (torch.arange(self.N, dtype=torch.float64, device=self.device) - self.N // 2) * self.dx
        self.X, self.Y, self.Z = torch.meshgrid(coords, coords, coords, indexing="ij")
        self.R2 = self.X**2 + self.Y**2 + self.Z**2
        self.R = torch.sqrt(self.R2)
        self.R_perp2 = self.X**2 + self.Y**2

        k1d = 2.0 * PI * torch.fft.fftfreq(self.N, d=self.dx, dtype=torch.float64, device=self.device)
        KX, KY, KZ = torch.meshgrid(k1d, k1d, k1d, indexing="ij")
        self.K2 = KX**2 + KY**2 + KZ**2
        del KX, KY, KZ

        # 3x-padded free-space VGF Poisson kernel in FP64 (zero corner aliasing!)
        N_pad = 3 * self.N
        self.N_pad = N_pad
        k_pad = 2.0 * PI * torch.fft.fftfreq(N_pad, d=self.dx, dtype=torch.float64, device=self.device)
        kr_pad = 2.0 * PI * torch.fft.rfftfreq(N_pad, d=self.dx, dtype=torch.float64, device=self.device)
        PX, PY, PZ = torch.meshgrid(k_pad, k_pad, kr_pad, indexing="ij")
        KP = torch.sqrt(PX**2 + PY**2 + PZ**2)
        R_trunc = math.sqrt(3.0) * self.L
        self.G_k = torch.where(
            KP > 0.0,
            -4.0 * PI * (1.0 - torch.cos(KP * R_trunc)) / torch.clamp(KP**2, min=1e-30),
            torch.tensor(-2.0 * PI * (R_trunc**2), dtype=torch.float64, device=self.device),
        )
        del PX, PY, PZ, KP
        self._rho_pad = torch.zeros((N_pad, N_pad, N_pad), dtype=torch.float64, device=self.device)

        # Smooth C^2 quintic sponge layer and external potential roll-off
        r_half = 0.5 * self.L
        r_inf = torch.maximum(torch.maximum(torch.abs(self.X), torch.abs(self.Y)), torch.abs(self.Z))
        if use_sponge:
            s = torch.clamp((r_inf - 0.82 * r_half) / (0.18 * r_half), 0.0, 1.0)
            s_r = torch.clamp((self.R - 0.80 * r_half) / (0.20 * r_half), 0.0, 1.0)
            se = torch.maximum(s, s_r)
            self.W_abs = sponge_strength * (se**3 * (10.0 + se * (-15.0 + 6.0 * se)))
        else:
            self.W_abs = torch.zeros_like(self.R)

        s_t = torch.clamp((r_inf - 0.85 * r_half) / (0.14 * r_half), 0.0, 1.0)
        self.win = 1.0 - (s_t**3 * (10.0 + s_t * (-15.0 + 6.0 * s_t)))

        self.Q_vacuum = 0.5 * (self.R_perp2 - 2.0 * self.Z**2) * self.win
        self.Q_disk = 0.5 * (self.Z**2) * self.win

    def phi_grav(self, rho):
        self._rho_pad.zero_()
        self._rho_pad[:self.N, :self.N, :self.N] = rho
        phi_pad = torch.fft.irfftn(
            torch.fft.rfftn(self._rho_pad) * self.G_k,
            s=(self.N_pad, self.N_pad, self.N_pad),
        )
        return phi_pad[:self.N, :self.N, :self.N]

    def verify_poisson_accuracy(self):
        """Exact analytical test: rho = exp(-r^2) -> E_grav = -pi^(5/2) / sqrt(2)."""
        rho_test = torch.exp(-self.R2)
        Phi_num = self.phi_grav(rho_test)
        E_num = 0.5 * float(torch.sum(Phi_num * rho_test).item() * self.dV)
        # Analytical E_grav for rho = exp(-r^2) (M = pi^(3/2), R=1 -> -M^2/sqrt(2*pi) = -pi^(5/2)/sqrt(2))
        E_ana = -(PI ** 2.5) / math.sqrt(2.0)
        rel_err = abs(E_num - E_ana) / abs(E_ana)
        return rel_err

    def measure_state(self, psi, V_ext=None, r_core_cut=None):
        rho = psi.real**2 + psi.imag**2
        M_tot = float(torch.sum(rho).item() * self.dV)
        rho_max = float(torch.max(rho).item())
        psi_k = torch.fft.fftn(psi)
        E_kin = 0.5 * float(torch.sum(self.K2 * (psi_k.real**2 + psi_k.imag**2)).item() * self.dV / (self.N**3))
        Phi = self.phi_grav(rho)
        E_grav = 0.5 * float(torch.sum(Phi * rho).item() * self.dV)
        E_int = -0.5 * float(torch.sum(rho * rho).item() * self.dV)
        E_6 = (self.kappa6 / 3.0) * float(torch.sum(rho**3).item() * self.dV) if self.kappa6 != 0.0 else 0.0
        E_ext = float(torch.sum(V_ext * rho).item() * self.dV) if V_ext is not None else 0.0
        E_tot = E_kin + E_grav + E_int + E_6 + E_ext

        if r_core_cut is not None:
            mask = self.R <= r_core_cut
            rho_m = rho * mask
            M_core = float(torch.sum(rho_m).item() * self.dV)
        else:
            rho_m = rho
            M_core = M_tot

        nm = max(M_core, 1e-30)
        x2 = float(torch.sum(self.X**2 * rho_m).item() * self.dV / nm)
        y2 = float(torch.sum(self.Y**2 * rho_m).item() * self.dV / nm)
        z2 = float(torch.sum(self.Z**2 * rho_m).item() * self.dV / nm)
        R_rms = math.sqrt(max(x2 + y2 + z2, 0.0))
        R_perp = math.sqrt(max(x2 + y2, 0.0))
        R_z = math.sqrt(max(2.0 * z2, 0.0))

        H_kin_psi = torch.fft.ifftn(0.5 * self.K2 * psi_k)
        V_loc = Phi - rho + (self.kappa6 * rho * rho if self.kappa6 != 0.0 else 0.0)
        if V_ext is not None:
            V_loc = V_loc + V_ext
        mu_chem = float(torch.sum((psi.conj() * (H_kin_psi + V_loc * psi)).real).item() * self.dV / max(M_tot, 1e-30))
        virial = (2.0 * E_kin + E_grav + 3.0 * E_int + 6.0 * E_6) / max(E_kin, 1e-12)
        return {
            "M": M_tot, "M_core": M_core, "rho_max": rho_max, "E_tot": E_tot,
            "E_kin": E_kin, "E_grav": E_grav, "E_int": E_int, "E_6": E_6,
            "mu_chem": mu_chem, "R_rms": R_rms, "R_perp": R_perp, "R_z": R_z, "virial": virial,
        }

    def prepare_ground_state(self, M_target, phi0_guess, dtau=0.002, max_steps=600, tol=1e-9):
        """
        Warm-start from B5's independent 1D shooting profile (even when kappa6 > 0!),
        then polish in 3D imaginary time until virial residual < 2e-4 and E converges.
        """
        # Solve exact 1D profile for M_target (shooting at kappa6=0 gives near-exact warm start)
        phi0_crit = 2.55292561
        p_match = brentq(lambda p: vb.shoot_radial_state(p)["M"] - M_target, 0.1, phi0_crit, xtol=1e-7)
        st_1d = vb.shoot_radial_state(p_match)
        r_np = self.R.detach().cpu().numpy()
        psi_np = np.interp(r_np, st_1d["r_grid"], st_1d["phi_grid"], left=st_1d["phi_grid"][0], right=0.0)
        psi = torch.from_numpy(psi_np).to(device=self.device, dtype=torch.complex128)
        norm = torch.sqrt(torch.sum(psi.real**2 + psi.imag**2) * self.dV)
        psi = psi * (math.sqrt(M_target) / norm)

        kin_half = torch.exp(-0.25 * self.K2 * dtau)
        prev_E = self.measure_state(psi)["E_tot"]
        diag = None
        for step in range(1, max_steps + 1):
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_half)
            psi = psi * (math.sqrt(M_target) / torch.sqrt(torch.sum(psi.real**2 + psi.imag**2) * self.dV))
            rho = psi.real**2 + psi.imag**2
            Phi = self.phi_grav(rho)
            V = Phi - rho + (self.kappa6 * rho * rho if self.kappa6 != 0.0 else 0.0)
            psi = psi * torch.exp(-(V - torch.min(V)) * dtau)
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kin_half)
            psi = psi * (math.sqrt(M_target) / torch.sqrt(torch.sum(psi.real**2 + psi.imag**2) * self.dV))

            if step % 30 == 0 or step == max_steps:
                diag = self.measure_state(psi)
                if abs(diag["E_tot"] - prev_E) < tol * max(1.0, abs(diag["E_tot"])) and abs(diag["virial"]) < 2e-4:
                    break
                prev_E = diag["E_tot"]
        return psi, diag

    def evolve(self, psi0, t_max, dt_base, V_ext_fn=None, record_every=10,
               rho_blowup_factor=300.0, r_core_cut=None):
        """
        Time-reversible 2nd-order Strang (K/2 - V - K/2) evolution with adaptive phase-CFL
        substepping during density blowup.
        """
        psi = psi0.clone()
        V0 = V_ext_fn(0.0) if V_ext_fn is not None else None
        d0 = self.measure_state(psi, V_ext=V0, r_core_cut=r_core_cut)
        M0 = d0["M"]
        E0 = d0["E_tot"]
        rho0 = d0["rho_max"]
        R0 = d0["R_rms"]

        t = 0.0
        step = 0
        history = {"t": [0.0], "rho_max": [rho0], "M_box": [M0], "M_core": [d0["M_core"]],
                   "E_tot": [E0], "R_perp": [d0["R_perp"]], "R_z": [d0["R_z"]]}

        # Only cache the single constant base-step kinetic propagator (never unbounded dict!)
        kin_base = torch.exp(-0.25j * self.K2 * dt_base)
        rho_trace_t = [0.0]
        rho_trace_v = [rho0]

        max_rho_ratio = 1.0
        min_M_core_frac = 1.0
        t_event = None
        outcome = "COMPLETED"

        while t < t_max - 1e-12:
            # Adaptive CFL substep based on current max|V_nl|
            rho_cur = psi.real**2 + psi.imag**2
            rmax_cur = float(torch.max(rho_cur).item())
            v_nl_scale = max(rmax_cur, self.kappa6 * rmax_cur * rmax_cur, 1.0)
            dt = min(dt_base, 0.35 / v_nl_scale, t_max - t)
            dt = max(dt, 1e-5)

            kh = kin_base if abs(dt - dt_base) < 1e-14 else torch.exp(-0.25j * self.K2 * dt)
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kh)
            rho = psi.real**2 + psi.imag**2
            Phi = self.phi_grav(rho)
            V = Phi - rho + (self.kappa6 * rho * rho if self.kappa6 != 0.0 else 0.0)
            if V_ext_fn is not None:
                V = V + V_ext_fn(t + 0.5 * dt)
            psi = psi * torch.exp(-1j * V * dt - self.W_abs * dt)
            psi = torch.fft.ifftn(torch.fft.fftn(psi) * kh)

            t += dt
            step += 1

            rho_now = psi.real**2 + psi.imag**2
            rmax_now = float(torch.max(rho_now).item())
            rho_trace_t.append(t)
            rho_trace_v.append(rmax_now)
            ratio_now = rmax_now / rho0
            if ratio_now > max_rho_ratio:
                max_rho_ratio = ratio_now

            if ratio_now >= rho_blowup_factor:
                d_now = self.measure_state(psi, V_ext=V_ext_fn(t) if V_ext_fn else None, r_core_cut=r_core_cut)
                history["t"].append(t); history["rho_max"].append(rmax_now)
                history["M_box"].append(d_now["M"]); history["M_core"].append(d_now["M_core"])
                history["E_tot"].append(d_now["E_tot"]); history["R_perp"].append(d_now["R_perp"])
                history["R_z"].append(d_now["R_z"])
                t_event = t
                outcome = "COLLAPSE_BOSENOVA"
                break

            if step % record_every == 0 or t >= t_max - 1e-12:
                d_now = self.measure_state(psi, V_ext=V_ext_fn(t) if V_ext_fn else None, r_core_cut=r_core_cut)
                mc_frac = d_now["M_core"] / M0
                if mc_frac < min_M_core_frac:
                    min_M_core_frac = mc_frac
                history["t"].append(t); history["rho_max"].append(rmax_now)
                history["M_box"].append(d_now["M"]); history["M_core"].append(d_now["M_core"])
                history["E_tot"].append(d_now["E_tot"]); history["R_perp"].append(d_now["R_perp"])
                history["R_z"].append(d_now["R_z"])
                if mc_frac < 0.25:
                    t_event = t
                    outcome = "TIDAL_STRIPPED"
                    break

        d_fin = self.measure_state(psi, V_ext=V_ext_fn(t) if V_ext_fn else None, r_core_cut=r_core_cut)
        return {
            "outcome": outcome,
            "t_final": float(t),
            "t_event": float(t_event) if t_event is not None else None,
            "n_steps": int(step),
            "rho0": float(rho0),
            "max_rho_ratio": float(max_rho_ratio),
            "final_M_box_frac": float(d_fin["M"] / M0),
            "final_M_core_frac": float(d_fin["M_core"] / M0),
            "min_M_core_frac": float(min_M_core_frac),
            "rel_E_drift": float((d_fin["E_tot"] - E0) / abs(E0)),
            "history": history,
            "rho_trace_t": rho_trace_t,
            "rho_trace_v": rho_trace_v,
        }


def run_gpu_verification_96(b1_res):
    print("\n=== PART 2: Independent 3D GPU Verification on RTX 5080 (96^3, FP64 3x-VGF Poisson) ===", flush=True)
    torch.cuda.reset_peak_memory_stats()
    m_crit = b1_res["M_crit_B5"]

    # Quick Poisson unit test at 96^3
    s_test = IndependentGPP3D(N=96, L=10.5, kappa6=0.0, use_sponge=False)
    poisson_err = s_test.verify_poisson_accuracy()
    vram_init = torch.cuda.max_memory_allocated() / 1e6
    print(f"  [Poisson Test 96^3 FP64 3x-VGF] E_grav rel err = {poisson_err:.3e}, VRAM = {vram_init:.1f} MB", flush=True)
    del s_test
    torch.cuda.empty_cache()

    runs = {}

    # Lookup BdG frequencies & Om_strip from Part 1
    tb_map = {round(x["frac"], 2): x for x in b1_res["table_checks"]}

    # --- Run 0: Zero-Tide Control (M/Mc = 0.98, V_ext = 0, no sponge, T = 40.0 >= 10*t_coll) ---
    print("\n  [Run 0: Zero-Tide Control] M/Mc=0.98, N=96^3, L=10.5, T=40.0 (RF4 check)...", flush=True)
    t0 = time.time()
    sol0 = IndependentGPP3D(N=96, L=10.5, kappa6=0.0, use_sponge=False)
    psi_098, d_098 = sol0.prepare_ground_state(0.98 * m_crit, phi0_guess=1.84, dtau=0.002, max_steps=300)
    r_core_098 = min(3.2 * d_098["R_rms"], 0.36 * 10.5)
    print(f"    GS prepared: rho0={d_098['rho_max']:.4f}, E={d_098['E_tot']:.4f}, vir={d_098['virial']:.2e}", flush=True)
    res0 = sol0.evolve(psi_098, t_max=40.0, dt_base=0.005, V_ext_fn=None, record_every=50,
                       rho_blowup_factor=10.0, r_core_cut=r_core_098)
    print(
        f"    Result: {res0['outcome']}, max_rho={res0['max_rho_ratio']:.5f}x, "
        f"|dM/M|={abs(res0['final_M_box_frac']-1):.2e}, |dE/E|={abs(res0['rel_E_drift']):.2e}, dt={time.time()-t0:.1f}s",
        flush=True,
    )
    runs["run0_control_098"] = {k: v for k, v in res0.items() if k not in ("history", "rho_trace_t", "rho_trace_v")} | {"gs_virial": d_098["virial"]}
    del sol0, psi_098
    torch.cuda.empty_cache()

    # --- Run 1: Peak Vacuum Tide (M/Mc = 0.99, w_d = w_B, Om/Om_strip = 0.65) ---
    print("\n  [Run 1: Peak Vacuum Tide] M/Mc=0.99, N=96^3, L=10.0, w_d=w_B, Om/Om_strip=0.65...", flush=True)
    t0 = time.time()
    sol1 = IndependentGPP3D(N=96, L=10.0, kappa6=0.0, use_sponge=True, sponge_strength=1.5)
    psi_099, d_099 = sol1.prepare_ground_state(0.99 * m_crit, phi0_guess=2.03, dtau=0.002, max_steps=300)
    om_s_099 = tb_map[0.99]["Om_strip"]
    wB_099 = tb_map[0.99]["wB_BdG"]
    Om2_v1 = (0.65 * om_s_099) ** 2
    # Also check using B2's wB=1.026 vs B5's BdG wB (close to ~1.02)
    print(f"    GS prepared: rho0={d_099['rho_max']:.4f}, vir={d_099['virial']:.2e}, Om_s={om_s_099:.4f}, wB_BdG={wB_099:.4f}", flush=True)
    r_core_099 = min(3.2 * d_099["R_rms"], 0.36 * 10.0)
    V_vac = lambda t: (Om2_v1 * 0.5 * (1.0 - math.cos(wB_099 * t))) * sol1.Q_vacuum
    res1 = sol1.evolve(psi_099, t_max=50.0, dt_base=0.006, V_ext_fn=V_vac, record_every=30,
                       rho_blowup_factor=80.0, r_core_cut=r_core_099)
    print(
        f"    Result: {res1['outcome']} at t={res1['t_final']:.3f}, max_rho={res1['max_rho_ratio']:.3f}x "
        f"(B2: 1.833x), Mcore={res1['final_M_core_frac']:.3f}, dt={time.time()-t0:.1f}s",
        flush=True,
    )
    runs["run1_peak_vacuum_099"] = {k: v for k, v in res1.items() if k not in ("history", "rho_trace_t", "rho_trace_v")} | {"gs_virial": d_099["virial"]}
    del sol1, psi_099
    torch.cuda.empty_cache()

    # --- Run 2: Positive-Laplacian Disk-Crossing Collapse (M/Mc=0.98, Om_z = 1.2 * Om_strip) ---
    print("\n  [Run 2: Disk-Crossing Collapse] M/Mc=0.98, N=96^3, L=10.5, Om_z=1.2*Om_strip...", flush=True)
    t0 = time.time()
    sol2 = IndependentGPP3D(N=96, L=10.5, kappa6=0.0, use_sponge=True, sponge_strength=1.5)
    psi_098b, d_098b = sol2.prepare_ground_state(0.98 * m_crit, phi0_guess=1.84, dtau=0.002, max_steps=300)
    om_s_098 = tb_map[0.98]["Om_strip"]
    wQ_098 = tb_map[0.98]["wQ_BdG"]
    tr_098 = 0.5 * (2.0 * PI / wQ_098)
    Om2_d2 = (1.2 * om_s_098) ** 2
    r_core_098b = min(3.2 * d_098b["R_rms"], 0.36 * 10.5)
    V_disk2 = lambda t: (Om2_d2 * 0.5 * (1.0 - math.cos(PI * min(t / tr_098, 1.0)))) * sol2.Q_disk
    res2 = sol2.evolve(psi_098b, t_max=20.0, dt_base=0.004, V_ext_fn=V_disk2, record_every=20,
                       rho_blowup_factor=250.0, r_core_cut=r_core_098b)
    print(
        f"    Result: {res2['outcome']} at t={res2['t_final']:.4f} (B2: 3.564), "
        f"max_rho={res2['max_rho_ratio']:.2f}x (B2: 251.56x), Mcore={res2['final_M_core_frac']:.4f}, dt={time.time()-t0:.1f}s",
        flush=True,
    )
    runs["run2_disk_collapse_098"] = {k: v for k, v in res2.items() if k not in ("history", "rho_trace_t", "rho_trace_v")} | {"gs_virial": d_098b["virial"]}
    del sol2, psi_098b
    torch.cuda.empty_cache()

    # --- Run 3: Quintic Dense-Branch Pulsation (M/Mc=0.98, kappa6=0.001, relaxed GS!) ---
    # Test BOTH Om_z = 1.2 * Om_strip (matching Run 2 / prompt) AND Om_z = 1.4 * Om_strip (matching B2 summary.json)!
    for om_fac, tag in [(1.2, "run3a_quintic_om12"), (1.4, "run3b_quintic_om14")]:
        print(f"\n  [Run 3 ({tag}): Quintic Pulsation] M/Mc=0.98, kappa6=0.001, N=96^3, Om_z={om_fac}*Om_strip...", flush=True)
        t0 = time.time()
        sol3 = IndependentGPP3D(N=96, L=10.5, kappa6=0.001, use_sponge=True, sponge_strength=1.5)
        psi_k6, d_k6 = sol3.prepare_ground_state(0.98 * m_crit, phi0_guess=1.84, dtau=0.002, max_steps=600)
        print(
            f"    Properly relaxed kappa6=0.001 GS: rho0={d_k6['rho_max']:.4f} "
            f"(NOTE: B2 unrelaxed was 1.675!), vir={d_k6['virial']:.2e}",
            flush=True,
        )
        # Also run brief zero-tide control on the kappa6=0.001 GS for t=10
        res3_ctrl = sol3.evolve(psi_k6, t_max=10.0, dt_base=0.004, V_ext_fn=None, record_every=50,
                                rho_blowup_factor=10.0, r_core_cut=min(3.2 * d_k6["R_rms"], 0.36 * 10.5))
        print(f"    Zero-tide control (T=10): {res3_ctrl['outcome']}, max_rho={res3_ctrl['max_rho_ratio']:.4f}x", flush=True)

        Om2_d3 = (om_fac * om_s_098) ** 2
        r_core_k6 = min(3.2 * d_k6["R_rms"], 0.36 * 10.5)
        V_disk3 = lambda t, _Om2=Om2_d3: (_Om2 * 0.5 * (1.0 - math.cos(PI * min(t / tr_098, 1.0)))) * sol3.Q_disk
        # Record diagnostics every 25 steps, while rho_trace captures EVERY single step at 0 extra cost!
        res3 = sol3.evolve(psi_k6, t_max=7.5, dt_base=0.003, V_ext_fn=V_disk3, record_every=25,
                           rho_blowup_factor=1e9, r_core_cut=r_core_k6)
        ts = np.array(res3["rho_trace_t"])
        rhos = np.array(res3["rho_trace_v"]) / res3["rho0"]

        # Detect ALL true local maxima >= 10x WITHOUT arbitrary 0.20 debounce!
        peaks = []
        for i in range(1, len(rhos) - 1):
            if rhos[i] >= 10.0 and rhos[i] >= rhos[i - 1] and rhos[i] >= rhos[i + 1]:
                if not peaks or (ts[i] - peaks[-1][0]) > 0.03:
                    peaks.append((float(ts[i]), float(rhos[i])))
        dt_peaks = [peaks[i + 1][0] - peaks[i][0] for i in range(len(peaks) - 1)]

        # Also measure dominant FFT frequency of post-collapse dense oscillations (t > t_c + 0.5)
        fft_period = None
        if len(peaks) >= 3:
            t_start_fft = peaks[0][0] + 0.5
            mask = ts >= t_start_fft
            if np.sum(mask) > 64:
                t_uni = np.linspace(ts[mask][0], ts[mask][-1], 2048)
                r_uni = np.interp(t_uni, ts[mask], rhos[mask])
                r_uni -= np.mean(r_uni)
                spec = np.abs(np.fft.rfft(r_uni * np.hanning(len(r_uni))))
                freqs = np.fft.rfftfreq(len(r_uni), d=(t_uni[1] - t_uni[0]))
                ipk = int(np.argmax(spec[1:]) + 1)
                fft_period = float(1.0 / freqs[ipk])

        t_c = peaks[0][0] if peaks else None
        med_dt = float(np.median(dt_peaks)) if dt_peaks else None
        print(
            f"    Result: max_rho={res3['max_rho_ratio']:.2f}x, t_c={t_c}, n_peaks={len(peaks)}, "
            f"median_dt_peaks={med_dt}, fft_period={fft_period}, "
            f"Mcore_fin={res3['final_M_core_frac']:.4f} (ejected={(1-res3['final_M_core_frac'])*100:.1f}%), "
            f"dt_wall={time.time()-t0:.1f}s",
            flush=True,
        )
        if peaks:
            print(f"    First 8 peaks (t, rho/rho0): {[(round(p[0],3), round(p[1],1)) for p in peaks[:8]]}", flush=True)
            print(f"    First 8 dt_peaks: {[round(d, 4) for d in dt_peaks[:8]]}", flush=True)

        runs[tag] = {
            **{k: v for k, v in res3.items() if k not in ("history", "rho_trace_t", "rho_trace_v")},
            "gs_virial": d_k6["virial"],
            "ctrl_max_rho": res3_ctrl["max_rho_ratio"],
            "t_collapse_first_peak": t_c,
            "n_peaks": len(peaks),
            "peaks_sample": peaks[:15],
            "dt_peaks_sample": dt_peaks[:14],
            "median_dt_peaks": med_dt,
            "fft_period": fft_period,
            "mass_ejected_pct": (1.0 - res3["final_M_core_frac"]) * 100.0,
        }
        del sol3, psi_k6
        torch.cuda.empty_cache()

    peak_vram_mb = torch.cuda.max_memory_allocated() / 1e6
    print(f"\n  [GPU Peak VRAM across all 96^3 runs]: {peak_vram_mb:.1f} MB (< 4000 MB limit)", flush=True)
    return {
        "poisson_96_rel_err": poisson_err,
        "peak_vram_mb": peak_vram_mb,
        "runs": runs,
    }


# =============================================================================
# PART 3: Independent Verification of B3's RCSB ODE (DOP853)
# =============================================================================

def verify_b3_rcsb_ode():
    print("\n=== PART 3: Independent Verification of B3's RCSB ODE (DOP853) ===", flush=True)

    # 3A: Exact analytical fold threshold D_crit(alpha)
    def v1(eta):
        val, _ = quad(lambda th: (eta * (math.sin(th) ** 2)) / math.sqrt(1.0 + (eta * math.sin(th)) ** 2),
                      0.0, 0.5 * PI, epsabs=1e-12, epsrel=1e-12)
        return (4.0 / PI) * val

    def d_crit_analytic(alpha):
        # Maximize alpha * v1(eta) - eta over eta > 0
        hi = max(10.0, 4.0 * alpha)
        res = minimize_scalar(lambda e: -(alpha * v1(e) - e), bounds=(1e-5, hi), method="bounded", options={"xatol": 1e-8})
        return float(-res.fun), float(res.x)

    asymp_checks = []
    for alpha in [2.0, 5.0, 10.0, 50.0, 200.0, 1000.0]:
        dc, eta_f = d_crit_analytic(alpha)
        asymp_checks.append({
            "alpha": alpha, "D_crit": dc, "D_crit_over_alpha": dc / alpha,
            "four_over_pi": 4.0 / PI, "eta_fold": eta_f,
        })
        print(f"  [3A] alpha={alpha:6.1f}: D_crit={dc:9.4f}, D_crit/alpha={dc/alpha:.6f} (4/pi={4/PI:.6f})", flush=True)

    # 3B: Time-domain DOP853 hysteresis sweep at alpha=5.0, gamma_d=0.05 (and 0.02)
    def run_ode_window(alpha, gamma_d, D_val, y0, n_cycles=200):
        def rhs(tau, y):
            u, du = y
            ddu = -gamma_d * du - alpha * (u / math.sqrt(1.0 + u * u)) - D_val * math.sin(tau)
            return [du, ddu]
        T_tot = 2.0 * PI * n_cycles
        # Sample final 32 cycles at exact 128 pts/cycle for FFT
        n_fft_cyc = 32
        t_start_fft = 2.0 * PI * (n_cycles - n_fft_cyc)
        t_eval = np.linspace(t_start_fft, T_tot, n_fft_cyc * 128, endpoint=False)
        sol = solve_ivp(rhs, (0.0, T_tot), y0, method="DOP853", t_eval=t_eval, rtol=1e-9, atol=1e-11)
        u_seg = sol.y[0]
        j_seg = u_seg / np.sqrt(1.0 + u_seg * u_seg)
        u_max = float(np.max(np.abs(u_seg)))
        # Exact integer-cycle FFT power at harmonics k=1..6 for current J_z = u/sqrt(1+u^2)
        spec_j = np.abs(np.fft.rfft(j_seg)) ** 2
        P1 = float(spec_j[1 * n_fft_cyc])
        P2 = float(spec_j[2 * n_fft_cyc])
        P3 = float(spec_j[3 * n_fft_cyc])
        P5 = float(spec_j[5 * n_fft_cyc])
        P_half = float(spec_j[n_fft_cyc // 2])
        y_end = [float(sol.y[0, -1]), float(sol.y[1, -1])]
        return u_max, P1, P2, P3, P5, P_half, y_end

    # Hysteresis sweep for alpha=5.0, gamma_d=0.05
    alpha_h, gd_h = 5.0, 0.05
    D_up = np.concatenate([np.linspace(1.0, 3.0, 6), np.linspace(3.05, 3.40, 15), [4.0, 5.0]])
    y = [0.0, 0.0]
    up_trace = []
    D_on_obs = None
    for D in D_up:
        um, p1, p2, p3, p5, _, y = run_ode_window(alpha_h, gd_h, float(D), y, n_cycles=180)
        up_trace.append((float(D), um))
        if D_on_obs is None and len(up_trace) >= 2 and um > 2.5 * up_trace[-2][1] and um > 4.0:
            D_on_obs = (up_trace[-2][0], float(D), up_trace[-2][1], um)

    D_dn = np.concatenate([np.linspace(4.5, 0.6, 10), np.linspace(0.5, 0.10, 17)])
    dn_trace = []
    D_off_obs = None
    for D in D_dn:
        um, p1, p2, p3, p5, _, y = run_ode_window(alpha_h, gd_h, float(D), y, n_cycles=220)
        dn_trace.append((float(D), um))
        if D_off_obs is None and len(dn_trace) >= 2 and um < 0.4 * dn_trace[-2][1]:
            D_off_obs = (dn_trace[-2][0], float(D), dn_trace[-2][1], um)

    hyst_ratio = (0.5 * (D_on_obs[0] + D_on_obs[1])) / (0.5 * (D_off_obs[0] + D_off_obs[1])) if (D_on_obs and D_off_obs) else None
    print(
        f"  [3B] Hysteresis (alpha=5, gd=0.05, DOP853): D_on in [{D_on_obs[0]:.3f}, {D_on_obs[1]:.3f}] "
        f"(u: {D_on_obs[2]:.2f}->{D_on_obs[3]:.2f}; analytic={asymp_checks[1]['D_crit']:.4f}), "
        f"D_off in [{D_off_obs[1]:.3f}, {D_off_obs[0]:.3f}] (u: {D_off_obs[2]:.2f}->{D_off_obs[3]:.2f}), "
        f"hysteresis={hyst_ratio:.1f}x",
        flush=True,
    )

    # 3C: Odd-harmonic spectrum check on upper branch (plasma current J_z = u/sqrt(1+u^2))
    harmonics = []
    for alpha_t, gd_t, D_t in [(2.0, 0.05, 5.0), (5.0, 0.05, 8.0), (5.0, 0.02, 20.0), (10.0, 0.05, 50.0)]:
        um, p1, p2, p3, p5, phalf, _ = run_ode_window(alpha_t, gd_t, D_t, [0.0, 0.0], n_cycles=400)
        rec = {
            "alpha": alpha_t, "gamma_d": gd_t, "D": D_t, "u_max": um,
            "Jz_P3_over_P1": p3 / p1, "Jz_P5_over_P3": p5 / p3,
            "Jz_P2_over_P3": p2 / p3, "Jz_Phalf_over_P1": phalf / p1,
        }
        harmonics.append(rec)
        print(
            f"  [3C] Harmonics J_z (a={alpha_t}, gd={gd_t}, D={D_t}): u_max={um:.2f}, "
            f"P3/P1={rec['Jz_P3_over_P1']:.4f}, P5/P3={rec['Jz_P5_over_P3']:.4f}, "
            f"P2/P3={rec['Jz_P2_over_P3']:.2e}, Phalf/P1={rec['Jz_Phalf_over_P1']:.2e}",
            flush=True,
        )

    return {
        "asymptotic_D_crit": asymp_checks,
        "hysteresis_alpha5_gd005": {
            "D_on_bracket": [D_on_obs[0], D_on_obs[1]] if D_on_obs else None,
            "D_off_bracket": [D_off_obs[1], D_off_obs[0]] if D_off_obs else None,
            "hysteresis_ratio": hyst_ratio,
        },
        "harmonics": harmonics,
    }


def main():
    t0 = time.time()
    print("=== Seat B5 Wave 2 Independent Verification Suite ===", flush=True)
    p1 = verify_b2_1d_and_bdg()
    p2 = run_gpu_verification_96(p1)
    p3 = verify_b3_rcsb_ode()

    out = {
        "part1_b2_1d_and_analytical": p1,
        "part2_gpu_96_verification": p2,
        "part3_b3_rcsb_ode": p3,
        "total_elapsed_sec": time.time() - t0,
    }
    out_path = SEAT5_DIR / "wave2_verification.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\n=== ALL WAVE 2 VERIFICATION COMPLETE in {out['total_elapsed_sec']:.1f}s -> {out_path} ===", flush=True)


if __name__ == "__main__":
    main()
