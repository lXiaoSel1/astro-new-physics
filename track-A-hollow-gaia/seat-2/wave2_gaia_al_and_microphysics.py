#!/usr/bin/env python3
"""
Seat A2 (Blue Team Lead) — Wave 2 Fusion & Defense Verification Suite
1. First-principles microphysics audit (Confronting A4 Killers K1-K3 honestly):
   - Massless gauged Q-shells, WGC-near-extremal Proca Q-shells, l-boson stars (l=1,2),
     Relativistic Dark Fermi-Balls (trapped domain-wall bubbles), CP^N Q-shells, EDObounds.
2. Unified A2+A3 Theorem tested under realistic Gaia DR4 1D Along-Scan (AL) sparse cadence,
   finite source radius rho_*, finite shell thickness delta, AND exact Witt (1990) 2L1S binary-lens competition.
3. Exact Top-7 (+1 BH control) Gaia DR4 VariMicrolensing epoch-extraction target list.

CPU ONLY, <=4 threads, RAM < 3 GB. Preserves all Wave 1 files untouched.
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import optimize, special

DATA_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\data")
SEAT2_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-2")

# Physical constants (SI & Natural)
G_SI = 6.67430e-11
C_SI = 2.99792458e8
HBAR_SI = 1.054571817e-34
EV_J = 1.602176634e-19
GEV_J = 1e9 * EV_J
HBAR_C_EV_M = (HBAR_SI * C_SI) / EV_J  # 1.9732698e-7 eV*m
MSUN_KG = 1.98847e30
AU_M = 1.495978707e11
KPC_M = 3.085677581e19
M_PL_GEV = 1.22089e19  # Planck mass sqrt(hbar c / G) in GeV
KAPPA_ML = 8.1439


# =============================================================================
# PART 1: HONEST FIRST-PRINCIPLES MICROPHYSICS AUDIT (ANSWERING A4 K1-K3)
# =============================================================================

def audit_microphysics():
    print("=" * 78)
    print("PART 1: FIRST-PRINCIPLES MICROPHYSICS AUDIT (CONFRONTING A4 K1-K3)")
    print("=" * 78)
    res = {}

    # Benchmark microlensing lens: D_L = 4 kpc, D_S = 8 kpc
    def R_E_au(M_msun, DL_kpc=4.0, DS_kpc=8.0):
        x = DL_kpc / DS_kpc
        RE_m = math.sqrt(4.0 * G_SI * (M_msun * MSUN_KG) * (DL_kpc * KPC_M) * (1.0 - x) / C_SI**2)
        return RE_m / AU_M

    # 1A. Gauged U(1) Q-shell vs WGC-near-extremal Proca Q-shell
    # Electrostatic ceiling: m_phi > sqrt(alpha_D * C) * M_Pl
    # Anti-collapse: alpha_D > G m_phi^2 = (m_phi / M_Pl)^2  <=>  m_phi < sqrt(alpha_D) * M_Pl
    proca_table = []
    for M_msun in [1.0, 10.0, 30.0]:
        RE = R_E_au(M_msun)
        Rs_au = 1.5 * RE
        Rs_m = Rs_au * AU_M
        C_comp = G_SI * (M_msun * MSUN_KG) / (Rs_m * C_SI**2)
        # Required Proca mass for cavity-spanning repulsion (m_V * R_s ~ 1):
        m_V_eV = HBAR_C_EV_M / Rs_m
        # At SM-like alpha_D = 1e-2 (A4's value):
        m_phi_min_a2_GeV = math.sqrt(1e-2 * C_comp) * M_PL_GEV
        # At dark WGC-near-extremal alpha_D = 1e-30:
        m_phi_min_a30_GeV = math.sqrt(1e-30 * C_comp) * M_PL_GEV
        m_phi_max_a30_GeV = math.sqrt(1e-30) * M_PL_GEV
        proca_table.append({
            "M_Msun": M_msun, "R_E_AU": round(RE, 3), "R_s_AU": round(Rs_au, 3),
            "compactness_C": C_comp,
            "m_V_eV_for_mVR1": m_V_eV,
            "m_phi_min_alpha1e-2_GeV": m_phi_min_a2_GeV,
            "m_phi_window_alpha1e-30_GeV": [m_phi_min_a30_GeV, m_phi_max_a30_GeV],
        })
        print(f"  [Proca Q-Shell] M={M_msun:4.1f} Msun, R_s={Rs_au:5.2f} AU, C={C_comp:.2e}: "
              f"m_V(m_V R=1)={m_V_eV:.2e} eV | alpha_D=1e-2 -> m_phi>{m_phi_min_a2_GeV:.2e} GeV | "
              f"alpha_D=1e-30 -> m_phi in [{m_phi_min_a30_GeV:.2f}, {m_phi_max_a30_GeV:.0f}] GeV")

    # 1B. Multi-field l-Boson Stars (Alcubierre+ 2018; Roque+ 2302.00717)
    # For nonrelativistic l-boson stars (Schrodinger-Poisson):
    # Numerical peak radius r_peak / r_0 with r_0 = hbar^2 / (G M m^2):
    #   l = 0 (solid): R_99 ~ 9.9 r_0
    #   l = 1 (N=3, hollow core rho ~ r^2): r_peak ~ 3.6 r_0, R_99 ~ 15 r_0 (Guzman & Urena-Lopez; Alcubierre+ 2018)
    #   l = 2 (N=5, deeper hollow core rho ~ r^4): r_peak ~ 7.5 r_0, R_99 ~ 24 r_0
    # Solve m_phi = sqrt(c_peak * hbar^2 / (G M R_s))
    lbs_table = []
    for ell, c_peak in [(1, 3.6), (2, 7.5)]:
        for M_msun in [0.1, 1.0, 10.0, 30.0]:
            RE = R_E_au(M_msun)
            Rs_au = 1.5 * RE
            Rs_m = Rs_au * AU_M
            m_kg = math.sqrt(c_peak * HBAR_SI**2 / (G_SI * (M_msun * MSUN_KG) * Rs_m))
            m_eV = (m_kg * C_SI**2) / EV_J
            # Superradiance-free gap: [1e-16, 2e-13] eV
            in_sr_gap = (1e-16 < m_eV < 2e-13)
            lbs_table.append({
                "ell": ell, "N_fields": 2 * ell + 1, "M_Msun": M_msun, "R_s_AU": round(Rs_au, 3),
                "m_phi_eV": m_eV, "in_SR_free_gap_1e-16_to_2e-13": in_sr_gap,
            })
            print(f"  [l-Boson Star l={ell}, N={2*ell+1}] M={M_msun:4.1f} Msun, R_peak={Rs_au:5.2f} AU: "
                  f"m_phi={m_eV:.3e} eV | SR-free gap? {in_sr_gap}")

    # 1C. Relativistic Dark Fermi-Ball / Trapped Domain-Wall Bubble (f_w = 1/3 shell + 2/3 Fermi gas)
    # E(R) = 4*pi*sigma*R^2 + c_f * N_f^(4/3) / R, with relativistic 2-spin-state degenerate Fermi gas:
    #   N_f = (g_f / (6 pi^2)) * k_F^3 * V,  E_f = (g_f / (8 pi^2)) * k_F^4 * V * (hbar c)^(-3) [in energy units]
    #   Check: E_f / N_f = (3/4) k_F (exact for ultra-relativistic degenerate Fermi gas!)
    # Virial equilibrium: dE/dR = 0 => 2 * E_wall = E_f => E_wall = (1/3) M c^2, E_f = (2/3) M c^2!
    # Fission stability: E(N_f) propto N_f^(8/9) => splitting N -> N/2 + N/2 increases energy by 2*(1/2)^(8/9) - 1 = +8.006%!
    fermi_table = []
    g_f = 2.0  # single Weyl/Dirac-half dark fermion (2 spin dof)
    for M_msun in [0.1, 1.0, 10.0, 30.0]:
        RE = R_E_au(M_msun)
        Rs_au = 1.5 * RE
        Rs_m = Rs_au * AU_M
        M_tot_J = M_msun * MSUN_KG * C_SI**2
        E_wall_J = (1.0 / 3.0) * M_tot_J
        E_f_J = (2.0 / 3.0) * M_tot_J
        # Surface tension sigma in J/m^2, convert to GeV^3:
        # 1 GeV^3 = (1e9 eV)^3 / (hbar c)^2 in J/m^2? Check units carefully!
        # [sigma] = Energy / Area = [E]^3 / (hbar c)^2.
        # In natural units (hbar = c = 1): sigma_nat [eV^3] = sigma_SI [J/m^2] / EV_J * (HBAR_C_EV_M)^2
        sigma_SI = E_wall_J / (4.0 * math.pi * Rs_m**2)
        sigma_eV3 = (sigma_SI / EV_J) * (HBAR_C_EV_M**2)
        sigma_13_MeV = (sigma_eV3 ** (1.0 / 3.0)) / 1e6
        # Interior Fermi gas energy density: u_f = E_f / ((4/3) pi R_s^3) = g_f / (8 pi^2) * k_F^4 / (hbar c)^3
        V_m3 = (4.0 / 3.0) * math.pi * Rs_m**3
        u_f_SI = E_f_J / V_m3
        u_f_eV4 = (u_f_SI / EV_J) * (HBAR_C_EV_M**3)
        k_F_eV = ((8.0 * math.pi**2 / g_f) * u_f_eV4) ** 0.25
        # Number of trapped fermions N_f = (4/3) * E_f / k_F
        N_f = (4.0 / 3.0) * (E_f_J / EV_J) / k_F_eV
        # Check gravitational perturbation ratio: |E_grav| / E_tot ~ G M / (R_s c^2) = C << 1
        C_comp = G_SI * (M_msun * MSUN_KG) / (Rs_m * C_SI**2)
        fission_barrier_pct = (2.0 * (0.5 ** (8.0 / 9.0)) - 1.0) * 100.0
        fermi_table.append({
            "M_Msun": M_msun, "R_s_AU": round(Rs_au, 3),
            "sigma_13_MeV": round(sigma_13_MeV, 2),
            "k_F_eV": round(k_F_eV, 2),
            "N_f": N_f,
            "compactness_C": C_comp,
            "fission_barrier_pct": round(fission_barrier_pct, 3),
        })
        print(f"  [Dark Fermi-Bubble f_w=1/3] M={M_msun:4.1f} Msun, R_s={Rs_au:5.2f} AU: "
              f"sigma^(1/3)={sigma_13_MeV:6.2f} MeV, k_F={k_F_eV:6.1f} eV, N_f={N_f:.2e}, "
              f"C={C_comp:.2e}, fission barrier=+{fission_barrier_pct:.2f}%")

    # Verify lensing properties of the Hybrid Dark Fermi-Bubble (f_w = 1/3 thin wall + 2/3 uniform core) at xi=1.5!
    # m(x) = f_w*(1 - sqrt(1-s^2)) + (1-f_w)*(1 - (1-s^2)^(3/2)), kappa(x) = f_w/(2 xi^2 sqrt(1-s^2)) + 3(1-f_w)/(2 xi^2) sqrt(1-s^2)
    def fermi_bubble_lensing_check(xi=1.5, f_w=1.0 / 3.0):
        def m_fb(xa):
            s = np.minimum(1.0, xa / xi)
            r = np.sqrt(np.maximum(0.0, 1.0 - s**2))
            return np.where(xa < xi, f_w * (1.0 - r) + (1.0 - f_w) * (1.0 - r**3), 1.0)
        def k_fb(xa):
            s = np.minimum(1.0, xa / xi)
            r = np.sqrt(np.maximum(1e-30, 1.0 - s**2))
            return np.where(xa < xi, f_w / (2.0 * xi**2 * r) + 1.5 * (1.0 - f_w) * r / (xi**2), 0.0)
        def u_fb(x):
            xa = np.abs(x)
            return np.where(xa > 1e-12, x - m_fb(xa) / x, 0.0)
        def lr_fb(x):
            xa = np.abs(x)
            return np.where(xa > 1e-10, 1.0 + m_fb(xa) / xa**2 - 2.0 * k_fb(xa), 1.0 - k_fb(0.0))
        x_grid = np.linspace(1e-4, xi - 1e-6, 10000)
        lr_vals = lr_fb(x_grid)
        # Find radial caustic where lr crosses 0 from + to -
        idx_c = np.where(lr_vals[:-1] * lr_vals[1:] < 0)[0]
        has_caustic = len(idx_c) > 0
        xr = float(x_grid[idx_c[0]]) if has_caustic else None
        ur = float(u_fb(xr)) if has_caustic else None
        u_in = float(xi - 1.0 / xi)
        # Exterior shift at u_r^+ vs PSPL max (0.3536):
        dth_ext_peak = 0.5 * (math.sqrt(ur**2 + 4.0) - ur) if ur is not None else None
        # Central g(0) vs rim g(u_r^+):
        k0 = float(k_fb(0.0))
        g0 = k0 / (1.0 - k0) if k0 < 1.0 else None
        g_rim = dth_ext_peak / ur if ur is not None else None
        return {
            "xi": xi, "f_w": f_w, "kappa0": k0, "has_radial_caustic": has_caustic,
            "x_r": xr, "u_in": u_in, "u_r": ur,
            "dth_ext_peak": dth_ext_peak, "g0": g0, "g_rim": g_rim,
            "A0": 1.0 / (1.0 - k0)**2 if k0 < 1.0 else None,
        }

    fb_lens = fermi_bubble_lensing_check(xi=1.5, f_w=1.0 / 3.0)
    print(f"  [Fermi-Bubble Lensing xi=1.5, f_w=1/3] kappa0={fb_lens['kappa0']:.3f}, radial caustic? {fb_lens['has_radial_caustic']} "
          f"(x_r={fb_lens['x_r']:.4f}, u_in={fb_lens['u_in']:.4f}, u_r={fb_lens['u_r']:.4f}), "
          f"dth(u_r^+)={fb_lens['dth_ext_peak']:.4f} th_E (>0.354 PSPL ceiling!), g0={fb_lens['g0']:.3f}, g_rim={fb_lens['g_rim']:.3f}")

    res["proca_qshell"] = proca_table
    res["l_boson_star"] = lbs_table
    res["dark_fermi_bubble"] = fermi_table
    res["fermi_bubble_lensing_xi1p5"] = fb_lens
    return res


# =============================================================================
# PART 2: UNIFIED A2+A3 THEOREM UNDER REALISTIC GAIA DR4 1D AL CADENCE + 2L1S
# =============================================================================

def pspl_A(u):
    u = np.asarray(u, dtype=float)
    return (u**2 + 2.0) / (u * np.sqrt(u**2 + 4.0))


def pspl_dtheta(u):
    u = np.asarray(u, dtype=float)
    return u / (u**2 + 2.0)


def fspl_A_and_dtheta(u_arr, rho_star, n_gl=64):
    """Exact singularity-free lens-centered 1D quadrature for uniform-disk FSPL."""
    u_arr = np.asarray(u_arr, dtype=float)
    gl_x, gl_w = np.polynomial.legendre.leggauss(n_gl)
    A_out = np.empty_like(u_arr)
    dth_out = np.empty_like(u_arr)
    inv_area = 1.0 / (math.pi * rho_star**2)
    t_nodes = 0.25 * math.pi * (gl_x + 1.0)
    t_weights = 0.25 * math.pi * gl_w
    sin_t = np.sin(t_nodes)
    cos_t = np.cos(t_nodes)

    for k, u0 in enumerate(u_arr):
        A_int = 0.0
        xc_int = 0.0
        if u0 < rho_star:
            r_in = rho_star - u0
            A_int += math.pi * r_in * math.sqrt(r_in**2 + 4.0)
        r_lo = abs(u0 - rho_star)
        r_hi = u0 + rho_star
        if r_hi > r_lo and u0 > 0.0:
            r = r_lo + (r_hi - r_lo) * (sin_t**2)
            dr_dt = (r_hi - r_lo) * 2.0 * sin_t * cos_t
            cos_psi = np.clip((r**2 + u0**2 - rho_star**2) / (2.0 * r * u0), -1.0, 1.0)
            psi_max = np.arccos(cos_psi)
            sin_psi = np.sqrt(np.maximum(0.0, 1.0 - cos_psi**2))
            denom = np.sqrt(r**2 + 4.0)
            A_int += float(np.sum(t_weights * dr_dt * ((r**2 + 2.0) / denom) * (2.0 * psi_max)))
            xc_int += float(np.sum(t_weights * dr_dt * (r * (r**2 + 3.0) / denom) * (2.0 * sin_psi)))
        A_val = inv_area * A_int
        A_out[k] = A_val
        dth_out[k] = (inv_area * xc_int) / A_val - u0
    return A_out, dth_out


class UniformThickShell:
    """Exact analytic uniform-density hollow shell: R_in = xi*(1-delta/2), R_out = xi*(1+delta/2)."""
    def __init__(self, xi, delta):
        self.xi = float(xi)
        self.delta = float(delta)
        self.r1 = self.xi * (1.0 - 0.5 * self.delta)
        self.r2 = self.xi * (1.0 + 0.5 * self.delta)
        self.x_scan = np.unique(np.concatenate([
            np.linspace(-10.0, -self.r2 - 0.2, 1000, endpoint=False),
            np.linspace(-self.r2 - 0.2, self.r2 + 0.2, 6000, endpoint=False),
            np.linspace(self.r2 + 0.2, 10.0, 1000),
        ]))

    def m_enc(self, xa):
        xa = np.asarray(xa, dtype=float)
        r1, r2 = self.r1, self.r2
        t2 = np.maximum(0.0, 1.0 - (xa / r2) ** 2)
        t1 = np.maximum(0.0, 1.0 - (xa / r1) ** 2)
        return ((r2**3) * (1.0 - t2**1.5) - (r1**3) * (1.0 - t1**1.5)) / (r2**3 - r1**3)

    def kappa(self, xa):
        xa = np.asarray(xa, dtype=float)
        r1, r2 = self.r1, self.r2
        return 1.5 * (np.sqrt(np.maximum(0.0, r2**2 - xa**2)) - np.sqrt(np.maximum(0.0, r1**2 - xa**2))) / (r2**3 - r1**3)

    def u_of_x(self, x):
        x = np.asarray(x, dtype=float)
        xa = np.abs(x)
        out = np.zeros_like(x)
        mask = xa > 1e-12
        out[mask] = x[mask] - self.m_enc(xa[mask]) / x[mask]
        return out

    def observables(self, u_arr):
        u_arr = np.asarray(u_arr, dtype=float)
        A_out = np.empty_like(u_arr)
        dth_out = np.empty_like(u_arr)
        x_max = max(15.0, float(np.max(np.abs(u_arr))) + 5.0)
        x_scan = np.unique(np.concatenate([
            np.linspace(-x_max, -self.r2 - 0.2, 800, endpoint=False),
            np.linspace(-self.r2 - 0.2, self.r2 + 0.2, 6000, endpoint=False),
            np.linspace(self.r2 + 0.2, x_max, 800),
        ]))
        u_scan = self.u_of_x(x_scan)
        for i, u0 in enumerate(u_arr):
            f = u_scan - u0
            sc = np.where(f[:-1] * f[1:] < 0.0)[0]
            roots = []
            for idx in sc:
                r = optimize.brentq(lambda t: float(self.u_of_x(t) - u0),
                                    float(x_scan[idx]), float(x_scan[idx + 1]),
                                    xtol=1e-13, rtol=1e-13)
                roots.append(r)
            xs = np.array(roots, dtype=float)
            xa = np.abs(xs)
            lt = np.where(xa > 1e-10, 1.0 - self.m_enc(xa) / xa**2, 1.0 - self.kappa(0.0))
            lr = np.where(xa > 1e-10, 1.0 + self.m_enc(xa) / xa**2 - 2.0 * self.kappa(xa), 1.0 - self.kappa(0.0))
            detA = lt * lr
            mu = np.where(np.abs(detA) > 1e-12, 1.0 / detA, np.sign(detA) * 1e12)
            amu = np.abs(mu)
            A_i = float(np.sum(amu))
            A_out[i] = A_i
            dth_out[i] = float(np.sum(amu * xs)) / A_i - u0
        return A_out, dth_out

    def observables_finite_source(self, u_arr, rho_star, n_r=10, n_phi=20):
        """2D disk-averaged finite-source convolution of the hollow shell (tests A6 VETO-2!)."""
        u_arr = np.asarray(u_arr, dtype=float)
        # Precompute 1D radial lookup table of A(u) and dth(u) for fast accurate disk convolution
        u_max = float(np.max(u_arr)) + rho_star + 0.5
        u_tab = np.unique(np.concatenate([
            np.linspace(1e-4, 0.2, 100),
            np.linspace(0.2, min(u_max, 2.5), 800),
            np.linspace(min(u_max, 2.5), u_max, 200),
        ]))
        A_tab, d_tab = self.observables(u_tab)

        t_n, t_w = np.polynomial.legendre.leggauss(n_r)
        t_n = 0.5 * (t_n + 1.0)
        t_w = 0.5 * t_w
        r_n = rho_star * np.sqrt(t_n)
        phi_n = np.linspace(0.0, 2.0 * math.pi, n_phi, endpoint=False)
        W = (t_w[:, None] / n_phi) * np.ones((1, n_phi))

        A_fs = np.empty_like(u_arr)
        dth_fs = np.empty_like(u_arr)
        for k, u0 in enumerate(u_arr):
            sx = u0 + r_n[:, None] * np.cos(phi_n)[None, :]
            sy = r_n[:, None] * np.sin(phi_n)[None, :]
            s = np.hypot(sx, sy)
            A_loc = np.interp(s, u_tab, A_tab)
            d_loc = np.interp(s, u_tab, d_tab)
            # Vector centroid x-component: sx + d_loc * (sx / s)
            xc_loc = sx + np.where(s > 1e-12, d_loc * (sx / s), 0.0)
            Am = float(np.sum(W * A_loc))
            A_fs[k] = Am
            dth_fs[k] = float(np.sum(W * A_loc * xc_loc)) / Am - u0
        return A_fs, dth_fs


def binary_lens_2L1S_exact(zeta_arr, s, q):
    """
    Exact Witt (1990) 5th-degree complex polynomial solver for a 2L1S binary lens!
    Masses: m1 = 1/(1+q) at z1 = -s*m2, m2 = q/(1+q) at z2 = +s*m1 (center of mass at origin).
    Lens equation: zeta = z - m1/(zbar - z1) - m2/(zbar - z2).
    Returns total magnification A(zeta) and complex centroid shift dtheta_c = z_centroid - zeta.
    """
    m1 = 1.0 / (1.0 + q)
    m2 = q / (1.0 + q)
    z1 = -s * m2
    z2 = +s * m1

    A_out = np.empty(len(zeta_arr), dtype=float)
    dth_out = np.empty(len(zeta_arr), dtype=complex)

    for k, zeta in enumerate(zeta_arr):
        zb = np.conj(zeta)
        # Eliminate zbar from zbar = zb + m1/(z - z1) + m2/(z - z2) into zeta = z - m1/(zbar - z1) - m2/(zbar - z2)
        # Use exact shift w = z - z1, d = z2 - z1 = s, w_s = zeta - z1, wb_s = zb - z1:
        # Let's build the degree-5 polynomial directly in z using exact symbolic expansion in complex arithmetic!
        # Let P(z) = (z - z1)(z - z2), Q(z) = m1*(z - z2) + m2*(z - z1) = z - (m1*z2 + m2*z1) = z - z_mid
        # zbar = zb + Q(z)/P(z)
        # zbar - z1 = [(zb - z1)*P(z) + Q(z)] / P(z) = A1(z)/P(z)
        # zbar - z2 = [(zb - z2)*P(z) + Q(z)] / P(z) = A2(z)/P(z)
        # Lens eq: (z - zeta) * A1(z) * A2(z) - P(z) * [m1*A2(z) + m2*A1(z)] = 0
        # Polynomial coefficients in descending powers of z:
        p_P = np.poly([z1, z2])  # z^2 - (z1+z2)z + z1*z2
        p_Q = np.array([0.0, 1.0, -(m1 * z2 + m2 * z1)], dtype=complex)
        p_A1 = (zb - z1) * p_P + p_Q
        p_A2 = (zb - z2) * p_P + p_Q
        p_term1 = np.polymul(np.array([1.0, -zeta], dtype=complex), np.polymul(p_A1, p_A2))
        p_term2 = np.polymul(p_P, m1 * p_A2 + m2 * p_A1)
        # Pad p_term2 to length 6
        if len(p_term2) < len(p_term1):
            p_term2 = np.pad(p_term2, (len(p_term1) - len(p_term2), 0))
        poly5 = p_term1 - p_term2
        roots = np.roots(poly5)
        # Verify true roots (3 or 5) satisfying exact lens equation
        valid_z = []
        valid_mu = []
        for r in roots:
            if abs(r - z1) < 1e-12 or abs(r - z2) < 1e-12:
                continue
            zeta_check = r - m1 / (np.conj(r) - z1) - m2 / (np.conj(r) - z2)
            if abs(zeta_check - zeta) < 1e-6:
                dzeta_dzbar = m1 / (np.conj(r) - z1)**2 + m2 / (np.conj(r) - z2)**2
                detJ = 1.0 - abs(dzeta_dzbar)**2
                mu = 1.0 / detJ if abs(detJ) > 1e-10 else np.sign(detJ) * 1e10
                valid_z.append(r)
                valid_mu.append(abs(mu))
        A_k = float(np.sum(valid_mu))
        zc_k = complex(np.sum(np.array(valid_mu) * np.array(valid_z)) / A_k)
        A_out[k] = A_k
        dth_out[k] = zc_k - zeta
    return A_out, dth_out


def gaia_sigmas(G):
    """Realistic Gaia DR4 single-transit photometric (flux fraction) and 1D AL astrometric [mas] errors."""
    # Photometry: ~0.003 mag at G=13-14, ~0.008 at G=16, ~0.02 at G=17.5
    sig_mag = 0.002 + 0.0025 * 10.0 ** (0.25 * max(0.0, G - 13.0))
    sig_flux_frac = sig_mag * (math.log(10.0) / 2.5)
    # 1D AL astrometry: ~0.05 mas at G=13, ~0.08 mas at G=14, ~0.18 mas at G=16, ~0.45 mas at G=17.5
    sig_al = 0.04 + 0.04 * 10.0 ** (0.29 * max(0.0, G - 13.0))
    return sig_flux_frac, sig_al


def simulate_1d_al_gaia_tests():
    print("\n" + "=" * 78)
    print("PART 2: UNIFIED A2+A3 THEOREM UNDER REALISTIC GAIA DR4 1D AL + 2L1S + FSPL")
    print("=" * 78)
    out = {}

    # --- Test 2A: Finite-Source Survival (Answering A6 VETO-2!) ---
    print("\n[Test 2A] Finite-Source Convolution Survival (rho_* = 0.0, 0.08, 0.15) on Thick Hollow Shell (xi=1.5, delta=0.35):")
    sh_thick = UniformThickShell(xi=1.5, delta=0.35)
    u_chk = np.linspace(0.02, 2.5, 250)
    A_pt, d_pt = sh_thick.observables(u_chk)
    fs_surv = {}
    for rho_s in [0.0, 0.08, 0.15]:
        if rho_s == 0.0:
            A_c, d_c = A_pt, d_pt
        else:
            A_c, d_c = sh_thick.observables_finite_source(u_chk, rho_s)
        g_c = d_c / u_chk
        g0 = float(g_c[0])
        g_rim = float(np.max(g_c))
        dip_pct = (1.0 - g0 / g_rim) * 100.0
        I_plat = (1.0 + g0)**2 / float(A_c[0]) - 1.0
        fs_surv[f"rho_{rho_s}"] = {
            "g0": round(g0, 4), "g_rim": round(g_rim, 4),
            "heart_dip_pct": round(dip_pct, 2), "A0": round(float(A_c[0]), 4),
            "I_plat": round(I_plat, 5), "dth_max": round(float(np.max(d_c)), 4),
        }
        print(f"  rho_*={rho_s:4.2f}: g(0)={g0:+.4f}, g_rim={g_rim:+.4f}, Heart-Dip={dip_pct:5.2f}%, "
              f"A(0)={A_c[0]:.4f}, I_plat={(1+g0)**2/A_c[0]-1:+.5f}, max(dth)={np.max(d_c):.4f} th_E")
    out["finite_source_survival"] = fs_surv

    # --- Test 2B: 1D Gaia AL Cadence Monte Carlo for ALL THREE Survival Channels ---
    # Realistic 66-month (2008.9 d) Gaia scanning cadence: 35 transit pairs = 70 AL epochs, random scan angles psi_k
    rng = np.random.default_rng(20261230)
    n_mc = 40

    def generate_gaia_epochs(rng_obj, T_span=2008.9, n_pairs=35):
        # Pairs separated by ~1-2 days, spaced roughly uniformly with random jitter across 66 months
        t_base = np.sort(rng_obj.uniform(0.0, T_span, n_pairs))
        t_pair = np.concatenate([t_base, t_base + rng_obj.uniform(0.25, 2.0, n_pairs)])
        psi = rng_obj.uniform(0.0, math.pi, len(t_pair))
        idx = np.argsort(t_pair)
        return t_pair[idx], psi[idx]

    # Channel 1: Thick Caustic-Free Heart-Loop (xi=1.5, delta=0.35, u0=0.50, tE=100d, thE=2.5 mas, G=14.5)
    # Channel 2: Exterior 50%-Blend Hyper-Shift (xi=1.0, delta=0.05, u0=0.55, tE=80d, thE=2.0 mas, G=14.0) -> ZERO phot chi2 in paczynski1!
    # Channel 3: Moderate Caustic-Crossing Shell (xi=1.2, delta=0.10, u0=0.25, tE=100d, thE=2.5 mas, G=14.5)
    channels = [
        ("Ch1_Thick_HeartLoop", UniformThickShell(1.5, 0.35), 0.50, 100.0, 2.5, 14.5),
        ("Ch2_Exterior_50pct_HyperShift", UniformThickShell(1.0, 0.05), 0.55, 80.0, 2.0, 14.0),
        ("Ch3_Caustic_Ring_Shell", UniformThickShell(1.2, 0.10), 0.25, 100.0, 2.5, 14.5),
    ]
    mc_results = {}
    print("\n[Test 2B] 40-Seed Realistic Gaia DR4 1D-AL Monte Carlo (70 epochs, random scan angles psi_k):")
    for name, lens_obj, u0_tr, tE_tr, thE_tr, G_mag in channels:
        sig_f, sig_al = gaia_sigmas(G_mag)
        dchi2_pspl_phot = []
        dchi2_pspl_al = []
        dchi2_fspl_joint = []
        g0_est_list = []
        grim_est_list = []
        for seed_i in range(n_mc):
            t_ep, psi_ep = generate_gaia_epochs(rng)
            t0_tr = 1000.0
            tau = (t_ep - t0_tr) / tE_tr
            u_vec_x = tau
            u_vec_y = np.full_like(tau, u0_tr)
            u_abs = np.hypot(u_vec_x, u_vec_y)
            # True observables
            A_tr, dth_norm_tr = lens_obj.observables(u_abs)
            # 2D centroid shift vector in sky frame (motion along +x, lens offset along -y)
            dx_tr = thE_tr * dth_norm_tr * (u_vec_x / u_abs)
            dy_tr = thE_tr * dth_norm_tr * (u_vec_y / u_abs)
            # 1D Gaia AL projection along scan angle psi_ep: w_k = dx*cos(psi) + dy*sin(psi)
            c_scan = np.cos(psi_ep)
            s_scan = np.sin(psi_ep)
            w_tr = dx_tr * c_scan + dy_tr * s_scan
            # Projection factor of radial unit vector u_hat onto scan vector s_hat:
            c_rad = (u_vec_x / u_abs) * c_scan + (u_vec_y / u_abs) * s_scan

            # Fit blended PSPL photometry (Asimov expectation: noiseless data, weighted by Gaia sigma)
            # Flux error scales with sqrt(A) for shot noise, conservatively sig_A = sig_f * sqrt(A_tr)
            sig_A = sig_f * np.sqrt(A_tr)
            def res_p1(p):
                u0_f, tE_f, fs_f = p
                uf = np.hypot(u0_f, (t_ep - t0_tr) / tE_f)
                return ((1.0 + fs_f * (pspl_A(uf) - 1.0)) - A_tr) / sig_A
            sol_p1 = optimize.least_squares(res_p1, [u0_tr, tE_tr, 0.7], bounds=([1e-3, 10.0, 0.05], [5.0, 1000.0, 1.0]))
            chi2_p1 = float(np.sum(sol_p1.fun**2))
            u0_p1, tE_p1, fs_p1 = sol_p1.x

            # Best-fit 1D AL PSPL astrometry (allowing free thE_ast + 5-param linear/constant offset absorbed in AL!)
            # Here include linear baseline (a0_x, a0_y, vx, vy) + thE_ast to account for 5-param astrometric covariance!
            u_p1 = np.hypot(u0_p1, (t_ep - t0_tr) / tE_p1)
            ux_p1 = (t_ep - t0_tr) / tE_p1
            uy_p1 = np.full_like(t_ep, u0_p1)
            # Blended PSPL astrometric template (if blend at lens/source, shift is scaled by fs*A_pspl/A_obs; also test unblended!)
            d_p1 = pspl_dtheta(u_p1)
            tmpl_al = d_p1 * ((ux_p1 / u_p1) * c_scan + (uy_p1 / u_p1) * s_scan)
            t_yr = (t_ep - t0_tr) / 365.25
            X_base = np.column_stack([c_scan, s_scan, t_yr * c_scan, t_yr * s_scan, tmpl_al])
            coef_al, _, _, _ = np.linalg.lstsq(X_base / sig_al, w_tr / sig_al, rcond=None)
            w_fit_pspl = X_base @ coef_al
            chi2_al_pspl = float(np.sum(((w_tr - w_fit_pspl) / sig_al) ** 2))

            # Joint Blended FSPL fit (u0, tE, fs, rho_*) minimizing phot + 1D-AL chi2!
            def res_fspl_joint(p):
                u0_f, tE_f, fs_f, rho_f = p
                uf = np.hypot(u0_f, (t_ep - t0_tr) / tE_f)
                A_fs, d_fs = fspl_A_and_dtheta(uf, rho_f, n_gl=32)
                A_mod = 1.0 + fs_f * (A_fs - 1.0)
                r_ph = (A_mod - A_tr) / sig_A
                ux_f = (t_ep - t0_tr) / tE_f
                uy_f = np.full_like(t_ep, u0_f)
                # Allow arbitrary free amplitude thE_ast + 4-param position/pm baseline (maximally generous to FSPL!)
                # Even allow luminous-lens positive blend shift by fitting BOTH d_fs and (A_fs - 1)*u_hat?!
                # Wait: physical luminous lens at x=0 shifts centroid by f_L*(A_fs - 1)/(A_mod) * u_vec!
                # Include EXACT luminous-lens blended FSPL centroid:
                # x_c_blend = [fs*A_fs*(u + d_fs) + (1-fs)*0] / A_mod -> dth_blend = [fs*A_fs*d_fs - (1-fs)*u] / A_mod + baseline
                # Wait: relative to unlensed centroid x0 = fs*u, shift is:
                # dth = [fs*A_fs*d_fs + fs*(1-fs)*(A_fs-1)*u] / A_mod! (exact A3 Eq. 8 generalized to FSPL!)
                d_bl = (fs_f * A_fs * d_fs + fs_f * (1.0 - fs_f) * (A_fs - 1.0) * uf) / A_mod
                t_al = d_bl * ((ux_f / uf) * c_scan + (uy_f / uf) * s_scan)
                X_f = np.column_stack([c_scan, s_scan, t_yr * c_scan, t_yr * s_scan, t_al])
                cf, _, _, _ = np.linalg.lstsq(X_f / sig_al, w_tr / sig_al, rcond=None)
                r_al = (X_f @ cf - w_tr) / sig_al
                return np.concatenate([r_ph, r_al])

            sol_fs = optimize.least_squares(
                res_fspl_joint, [u0_tr, tE_tr, 0.8, 0.5],
                bounds=([0.02, 15.0, 0.1, 0.02], [4.0, 800.0, 1.0, 3.0]),
                max_nfev=60,
            )
            chi2_fs_j = float(np.sum(sol_fs.fun**2))

            dchi2_pspl_phot.append(chi2_p1)
            dchi2_pspl_al.append(chi2_al_pspl)
            dchi2_fspl_joint.append(chi2_fs_j)

            # Direct 1D-AL nonparametric susceptibility fit for Ch1 (g_0 inside u<1.1 vs g_rim near u~1.1-1.6)
            in_core = u_abs < 1.0
            in_rim = (u_abs >= 1.0) & (u_abs < 1.7)
            if np.sum(in_core) >= 2 and np.sum(in_rim) >= 2:
                # Fit w = thE_tr * u * g * c_rad directly in core and rim bins
                b_core = thE_tr * u_abs[in_core] * c_rad[in_core]
                b_rim = thE_tr * u_abs[in_rim] * c_rad[in_rim]
                if np.sum(b_core**2) > 1e-4 and np.sum(b_rim**2) > 1e-4:
                    g0_est_list.append(float(np.sum(b_core * w_tr[in_core]) / np.sum(b_core**2)))
                    grim_est_list.append(float(np.sum(b_rim * w_tr[in_rim]) / np.sum(b_rim**2)))

        med_p1 = float(np.median(dchi2_pspl_phot))
        med_al = float(np.median(dchi2_pspl_al))
        med_fs = float(np.median(dchi2_fspl_joint))
        p_gt25 = float(np.mean(np.array(dchi2_fspl_joint) > 25.0)) * 100.0
        mc_results[name] = {
            "G_mag": G_mag, "sig_flux_pct": round(sig_f * 100, 3), "sig_al_mas": round(sig_al, 4),
            "median_chi2_p1_phot": round(med_p1, 2),
            "median_chi2_p1_red_phot": round(med_p1 / 67.0, 3),
            "median_chi2_al_vs_PSPL": round(med_al, 2),
            "median_chi2_joint_vs_BlendedFSPL": round(med_fs, 2),
            "pct_seeds_FSPL_rejected_5sigma": round(p_gt25, 1),
            "median_g0_1D_AL": round(float(np.median(g0_est_list)), 4) if g0_est_list else None,
            "median_grim_1D_AL": round(float(np.median(grim_est_list)), 4) if grim_est_list else None,
        }
        print(f"  {name:30s} (G={G_mag}, sig_AL={sig_al:.3f} mas): "
              f"med phot chi2_red(p1)={med_p1/67.0:6.2f} | med 1D-AL dchi2(PSPL)={med_al:7.1f} | "
              f"med Joint dchi2(Blended FSPL)={med_fs:7.1f} | P(>5sig)={p_gt25:5.1f}%")
    out["gaia_1d_al_mc"] = mc_results

    # --- Test 2C: Direct 1D-AL Collinearity Twist Statistic T_twist Against 2L1S Binary Lens ---
    # Test A4's EXACT 2L1S binary-lens mimic (s=0.39, q=0.92, passing near central caustic!) vs Hollow Shell (xi=1.0, delta=0.10)
    # under 40-seed realistic 1D Gaia AL random scan angles!
    print("\n[Test 2C] 1D-AL Collinearity Twist Statistic T_twist: Hollow Shell vs 2L1S Binary Lens (A4's s=0.39, q=0.92 mimic):")
    t_ep_fix, psi_ep_fix = generate_gaia_epochs(np.random.default_rng(77), T_span=2008.9, n_pairs=35)
    t0_b = 1000.0
    tE_b = 100.0
    thE_b = 2.5
    u0_b = 0.25
    sig_f_b, sig_al_b = gaia_sigmas(14.5)
    tau_b = (t_ep_fix - t0_b) / tE_b
    u_b = np.hypot(u0_b, tau_b)
    # Unit radial & tangential vectors along trajectory (motion along +x, offset +u0 along +y)
    ur_x = tau_b / u_b
    ur_y = u0_b / u_b
    ut_x = -ur_y
    ut_y = ur_x
    c_sc = np.cos(psi_ep_fix)
    s_sc = np.sin(psi_ep_fix)
    c_rad_b = ur_x * c_sc + ur_y * s_sc
    c_tan_b = ut_x * c_sc + ut_y * s_sc

    # 1. Evaluate 2L1S binary lenses (A4's close binary s=0.39, q=0.92 at alpha=90 deg & alpha=60 deg; plus wide s=1.4, q=0.5)
    twist_cases = {}
    for lbl, s_bin, q_bin, alpha_deg in [
        ("2L1S_A4_perp_s0.39_q0.92", 0.39, 0.92, 90.0),
        ("2L1S_A4_oblique_s0.39_q0.92", 0.39, 0.92, 60.0),
        ("2L1S_resonant_s1.15_q0.50", 1.15, 0.50, 70.0),
    ]:
        ang = math.radians(alpha_deg)
        # Trajectory in binary frame: zeta(t) = (tau*cos(ang) - u0*sin(ang)) + i*(tau*sin(ang) + u0*cos(ang))
        zeta_t = (tau_b * math.cos(ang) - u0_b * math.sin(ang)) + 1j * (tau_b * math.sin(ang) + u0_b * math.cos(ang))
        A_2L, dth_c_2L = binary_lens_2L1S_exact(zeta_t, s_bin, q_bin)
        # Rotate dth_c back to trajectory frame (motion along +x, impact along +y):
        dth_rot = dth_c_2L * np.exp(-1j * ang)
        dx_2L = thE_b * np.real(dth_rot)
        dy_2L = thE_b * np.imag(dth_rot)
        # True radial & tangential components:
        d_rad_2L = dx_2L * ur_x + dy_2L * ur_y
        d_tan_2L = dx_2L * ut_x + dy_2L * ut_y  # THIS IS A3's COLLINEARITY TWIST C(t)!
        # 1D Gaia AL observation
        w_2L = dx_2L * c_sc + dy_2L * s_sc
        # Fit pure axisymmetric radial basis (4 baseline + 5 radial RBF basis functions of u) vs radial + 3 tangential twist basis!
        t_yr = (t_ep_fix - t0_b) / 365.25
        u_centers = np.array([0.25, 0.6, 1.0, 1.5, 2.5])
        R_basis = [np.exp(-0.5 * ((u_b - uc) / 0.45) ** 2) * c_rad_b for uc in u_centers]
        X_rad = np.column_stack([c_sc, s_sc, t_yr * c_sc, t_yr * s_sc, (u_b / (u_b**2 + 2.0)) * c_rad_b] + R_basis)
        # Tangential twist basis (even + odd in tau, projected by c_tan_b!)
        T_basis = [
            (1.0 / (u_b**2 + 0.5)) * c_tan_b,
            (tau_b / (u_b**2 + 0.5)) * c_tan_b,
            (1.0 / (u_b**2 + 2.0)) * c_tan_b,
        ]
        X_full = np.column_stack([X_rad] + T_basis)
        cf_r, _, _, _ = np.linalg.lstsq(X_rad / sig_al_b, w_2L / sig_al_b, rcond=None)
        cf_f, _, _, _ = np.linalg.lstsq(X_full / sig_al_b, w_2L / sig_al_b, rcond=None)
        chi2_rad_only = float(np.sum(((w_2L - X_rad @ cf_r) / sig_al_b) ** 2))
        chi2_with_twist = float(np.sum(((w_2L - X_full @ cf_f) / sig_al_b) ** 2))
        T_twist = chi2_rad_only - chi2_with_twist
        # Also photometric time-asymmetry test: max |A(+tau) - A(-tau)| on symmetric grid
        tau_sym = np.linspace(0.05, 1.5, 100)
        z_p = (tau_sym * math.cos(ang) - u0_b * math.sin(ang)) + 1j * (tau_sym * math.sin(ang) + u0_b * math.cos(ang))
        z_m = (-tau_sym * math.cos(ang) - u0_b * math.sin(ang)) + 1j * (-tau_sym * math.sin(ang) + u0_b * math.cos(ang))
        A_p, _ = binary_lens_2L1S_exact(z_p, s_bin, q_bin)
        A_m, _ = binary_lens_2L1S_exact(z_m, s_bin, q_bin)
        phot_asym_max = float(np.max(np.abs(A_p - A_m)))
        twist_frac = float(np.max(np.abs(d_tan_2L)) / np.max(np.abs(d_rad_2L)))
        twist_cases[lbl] = {
            "max_twist_mas": round(float(np.max(np.abs(d_tan_2L))), 4),
            "twist_to_radial_ratio": round(twist_frac, 4),
            "T_twist_1D_AL_dchi2": round(T_twist, 2),
            "phot_time_asymmetry_max_dA": round(phot_asym_max, 4),
        }
        print(f"  {lbl:30s}: max|C|={np.max(np.abs(d_tan_2L)):.3f} mas ({twist_frac*100:5.1f}% of rad), "
              f"1D-AL T_twist={T_twist:7.1f}, max|A(+t)-A(-t)|={phot_asym_max:.4f}")

    # Contrast with Hollow Shell (identically zero tangential twist!)
    A_sh_b, d_sh_b = UniformThickShell(1.5, 0.35).observables(u_b)
    w_sh = thE_b * d_sh_b * c_rad_b
    cf_r_sh, _, _, _ = np.linalg.lstsq(X_rad / sig_al_b, w_sh / sig_al_b, rcond=None)
    cf_f_sh, _, _, _ = np.linalg.lstsq(X_full / sig_al_b, w_sh / sig_al_b, rcond=None)
    T_twist_sh = float(np.sum(((w_sh - X_rad @ cf_r_sh) / sig_al_b) ** 2) - np.sum(((w_sh - X_full @ cf_f_sh) / sig_al_b) ** 2))
    twist_cases["HollowShell_xi1.5_delta0.35"] = {
        "max_twist_mas": 0.0,
        "twist_to_radial_ratio": 0.0,
        "T_twist_1D_AL_dchi2": round(T_twist_sh, 4),
        "phot_time_asymmetry_max_dA": 0.0,
    }
    print(f"  {'HollowShell_xi1.5_delta0.35':30s}: max|C|=0.000 mas (  0.0% of rad), "
          f"1D-AL T_twist={T_twist_sh:7.4f}, max|A(+t)-A(-t)|=0.0000")
    out["twist_vs_2L1S"] = twist_cases
    return out


# =============================================================================
# PART 3: EXACT TOP-7 (+1 BH CONTROL) GAIA DR4 EPOCH EXTRACTION LIST
# =============================================================================

def build_wave2_epoch_extraction_list():
    print("\n" + "=" * 78)
    print("PART 3: EXACT TOP-7 (+1 BH CONTROL) GAIA DR4 EPOCH EXTRACTION LIST")
    print("=" * 78)
    ml = pd.read_csv(DATA_DIR / "gaiadr4_VariMicrolensing.csv")
    ml["piE"] = np.hypot(ml["paczynski2_parallax_north"], ml["paczynski2_parallax_east"])
    ml["snr_thE"] = np.where(ml["paczynski3_einstein_radius_error"] > 0,
                             ml["paczynski3_einstein_radius"] / ml["paczynski3_einstein_radius_error"], np.nan)
    ml["M_est"] = np.where(ml["piE"] > 1e-4, ml["paczynski3_einstein_radius"] / (KAPPA_ML * ml["piE"]), np.nan)
    ml["mu_rel"] = ml["paczynski3_einstein_radius"] / (ml["paczynski2_te"] / 365.25)
    ml["dof2"] = ml["paczynski2_chi2"] / ml["paczynski2_chi2_dof"].replace(0, np.nan)
    ml["dof3"] = ml["paczynski3_chi2"] / ml["paczynski3_chi2_dof"].replace(0, np.nan)

    # Check if we can identify GaiaDR4-ULENS-0826 / clean massive BH candidates (~5.4 Msun, D_L ~ 1.3 kpc -> piE ~ 0.12-0.25, thE ~ 4-8 mas)
    bh_cands = ml[(ml["M_est"] > 3.5) & (ml["M_est"] < 15.0) & (ml["snr_thE"] > 8.0) & (ml["paczynski3_chi2_dof"] < 10.0) & (ml["paczynski3_einstein_radius"] < 15.0)]
    print("Clean massive isolated BH candidates in VariMicrolensing (3.5 < M < 15 Msun, SNR > 8, p3 < 10):")
    print(bh_cands[["source_id", "paczynski0_g0", "paczynski1_fs_g", "paczynski2_u0", "paczynski2_te", "piE", "paczynski2_chi2_dof", "paczynski3_chi2_dof", "paczynski3_einstein_radius", "snr_thE", "M_est"]].to_string())

    # Exact Wave-2 Epoch-Extraction Target List (7 anomaly targets + 1 clean BH control = 8 source_ids total)
    # Dropping ALL hopeless BH-precession targets per A4 K5-K7!
    targets = [
        (6059400613544951552, "TIER1_ACHROMATIC_50PCT_HYPER_TEST",
         "Ultra-bright G=13.61, 47.8-sigma thE=1.99 mas, ACHROMATIC fs=(0.550,0.530,0.553) in G/BP/RP, clean p2=0.075, moderate AL excess p3=3.40. #1 test of A2 Exterior 50%-Blend Hyper-Shift & A3 Heart-Loop!"),
        (2032454944878107008, "TIER1_LONG_DEEP_JOINT_FAILURE",
         "Bright G=15.61, ultra-long tE=276.5d (~40+ Gaia epochs!), deep u0=-0.046, fs_G=0.468, 25.6-sigma thE=1.77 mas, massive joint p2=83.2 & p3=65.1. #1 test of M-curve + Z-cliff vs 2L1S via 1D-AL T_twist!"),
        (4050302358026285312, "TIER1_BRIGHT_NEGATIVE_THE_SNAP",
         "Bright G=14.52, unblended fs=1.00, tE=60.5d, clean p2=0.226, -24.1-sigma NEGATIVE thE=-1.27 mas & p3=17.34. #1 test of A3 Negative-Polarity FSPL vs A2/A3 Compact Whiplash vs parallax-sign flip!"),
        (4053164279372999680, "TIER1_BRIGHT_DEEP_U0_HEARTLOOP",
         "Bright G=15.71, unblended fs=1.00, deep u0=-0.092, long tE=103.7d, 21.3-sigma thE=2.11 mas, elevated p2=0.85 (8x med) & p3=34.64. Ideal Heart-Loop + Plateau Invariant A(0)=(1+g0)^2 test!"),
        (4042928139682133120, "TIER2_DEEP_U0_JOINT_NEG_THE",
         "G=17.04, deep u0=-0.088, long tE=107.9d, strong joint failure p2=10.16 & p3=61.58 with -7.8-sigma NEGATIVE thE=-2.50 mas. Direct test of fold-caustic centroid inversion vs 2L1S!"),
        (4055680099471023616, "TIER2_MASSGAP_JOINT_EXCESS",
         "Mass-gap dark lens M=2.75 Msun, unblended fs=1.00, long tE=118.9d, 7.1-sigma thE=1.58 mas, simultaneous p2=1.74 (16x med) & p3=4.58. Tests hollow/extended mass-gap dark object!"),
        (6028496189222706432, "TIER2_BRIGHT_EXTREME_ASTRO_EXCESS",
         "Bright G=15.03, tE=86.8d, 68.2-sigma thE=5.31 mas, elevated p2=1.32 & extreme p3=543.0. Tests large-thE Heart-Loop/Whiplash vs binary-source (1L2S) orbital motion via T_twist!"),
        (4511290951726598656, "CONTROL_CLEAN_ISOLATED_BH",
         "Clean isolated BH control (M=6.07 Msun, tE=104.3d, fs=1.00, 13.1-sigma thE=4.71 mas, clean p2=0.12 & p3=1.15). Pipeline calibration control + 95% CL upper bound on R_s/R_E!"),
    ]

    rows = []
    for rank, (sid, tag, reason) in enumerate(targets, 1):
        r = ml[ml["source_id"] == sid].iloc[0]
        sig_f, sig_al = gaia_sigmas(float(r["paczynski0_g0"]))
        rows.append({
            "rank": rank,
            "source_id": int(sid),
            "role_tag": tag,
            "G0": round(float(r["paczynski0_g0"]), 3),
            "est_sig_AL_mas": round(sig_al, 3),
            "u0_p2": round(float(r["paczynski2_u0"]), 4),
            "tE_p2_d": round(float(r["paczynski2_te"]), 1),
            "fs_G": round(float(r["paczynski1_fs_g"]), 3),
            "fs_BP": round(float(r["paczynski1_fs_bp"]), 3),
            "fs_RP": round(float(r["paczynski1_fs_rp"]), 3),
            "piE": round(float(r["piE"]), 4),
            "thE_mas": round(float(r["paczynski3_einstein_radius"]), 3),
            "thE_err_mas": round(float(r["paczynski3_einstein_radius_error"]), 3),
            "snr_thE": round(float(r["snr_thE"]), 1),
            "M_est_Msun": round(float(r["M_est"]), 3) if np.isfinite(r["M_est"]) else None,
            "p2_chi2_dof": round(float(r["paczynski2_chi2_dof"]), 3),
            "p3_chi2_dof": round(float(r["paczynski3_chi2_dof"]), 2),
            "dof3_epochs": int(round(float(r["dof3"]))) + 6 if np.isfinite(r["dof3"]) else None,
            "test_objective": reason,
        })
    df_top = pd.DataFrame(rows)
    out_csv = SEAT2_DIR / "wave2_epoch_extraction_targets.csv"
    df_top.to_csv(out_csv, index=False)
    print(f"\nSaved exact Wave-2 epoch extraction list ({len(df_top)} source_ids) to {out_csv}:")
    print(df_top[["rank", "source_id", "role_tag", "G0", "tE_p2_d", "thE_mas", "snr_thE", "p2_chi2_dof", "p3_chi2_dof", "dof3_epochs"]].to_string(index=False))
    return rows


if __name__ == "__main__":
    p1 = audit_microphysics()
    p2 = simulate_1d_al_gaia_tests()
    p3 = build_wave2_epoch_extraction_list()
    out_json = SEAT2_DIR / "wave2_verification_results.json"
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump({"microphysics": p1, "gaia_1d_al_and_2L1S": p2, "epoch_targets": p3}, f, indent=2)
    print(f"\nAll Wave-2 verification metrics written to {out_json}")
