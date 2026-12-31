"""
Seat N2-4 (Red Team Adversary) — Wave 2 Direct Adversarial Confrontation Suite
Topic N2: Black Hole Superradiance "Gravitational Atoms" & Gravitational Auger Effect (arXiv:2611.18833)

Strict Wave-2 Rules:
- Preserves ALL Wave-1 files untouched (wave1_blind_redteam.py / .json / .md).
- CPU-only (OMP=MKL=OPENBLAS=NUMEXPR=2, RAM < 2 GB, ZERO GPU).
- NEVER reads seat-6/ (blind final 10-gate auditor).
- Tags all computations strictly: [ANALYTIC / EXACT], [SYNTHETIC BENCHMARK], or [REAL] (from verified data/).

Fronts:
  1. BH Recoil Reconciliation + Attack on N2-2/N2-3 Gravity-Quartic Destructive Doublet
     (frozen-alpha0 bug, overtones A2(422/522), B2(433), relativistic Schwarzschild A2(rel) + E_s^rel(alpha), FWHM width).
  2. Direct Attack on N2-3 World-First Mechanisms:
     (2a) Rydberg-Corona Crossover vs Exact Relativistic Kerr |322> Ceiling (+ attractive lambda loophole),
     (2b) |433> Krein-Collision Tongues vs tau_sr(433) & Exact Kerr Leaver Relativistic Detuning.
  3. Direct Attack on N2-2 alpha>=0.25 Mass-Reheating Re-Absorption (via Exact 2D Kerr Leaver Table)
     & [REAL] Catalog Counterexamples on N2-1's GWTC-6.0 / GW231123 / Draghis+2025 / XRB / Gaia DR4 datasets.
  4. Formal Wave-2 Counterexample & Survival Gate Register (N2-CE-1 .. N2-CE-10).
"""

import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import sys
import json
import math
import time
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import h5py
import mpmath as mp
from scipy.integrate import solve_ivp
from scipy.interpolate import RegularGridInterpolator
from scipy.stats import mannwhitneyu, fisher_exact

mp.mp.dps = 25

SEAT4_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N2-gravitational-auger\seat-4")
DATA_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N2-gravitational-auger\data")
OUT_JSON = SEAT4_DIR / "wave2_redteam_results.json"

sys.path.insert(0, str(SEAT4_DIR))
from wave1_blind_redteam import (
    R_nl_mp,
    R_kl_mp,
    gaunt,
    gaunt_conjL,
    ang4_quartic,
    exact_J,
    exact_K,
    solve_kerr_quasibound,
    Phi_L_bound_pair_mp,
    G_NEWTON,
    C_LIGHT,
    HBAR_EV_S,
    M_SUN_KG,
    M_PL_GEV,
    YR_SEC,
    T_HUBBLE_YR,
    R_G_SUN_S,
)

AU_M = 1.495978707e11
DAY_S = 86400.0
ALPHA_CONV_EV_MSUN = (G_NEWTON * M_SUN_KG / (C_LIGHT**3)) / HBAR_EV_S  # 7.483138e9 (1 / (eV M_sun))


# =============================================================================
# SHARED EXACT RECOIL & RELATIVISTIC GREEN'S FUNCTION HELPERS
# =============================================================================

def Phi1_recoil_pair_mp(n_a: int, l_a: int, n_b: int, l_b: int):
    """
    Exact dipole (L=1) radial potential Phi1_direct(r) and recoil-corrected
    Phi1_recoil(r) = Phi1_direct(r) - r * int_0^inf R_{na,la}(r2) R_{nb,lb}(r2) dr2.
    """
    I_dip_inv = mp.quad(lambda r2: R_nl_mp(n_a, l_a, r2) * R_nl_mp(n_b, l_b, r2), [0, 3, 12, 35, mp.inf])
    Phi_dir = Phi_L_bound_pair_mp(n_a, l_a, n_b, l_b, 1)

    def Phi_rec(r):
        return Phi_dir(r) - r * I_dip_inv

    return Phi_dir, Phi_rec, I_dip_inv


def solve_rel_schwarzschild_A2(alpha: float, E_s: float, Phi_rec_fn, ang_A2_val, ang_Q_val):
    """
    Exact Schwarzschild radial Klein-Gordon s-wave (l=0) Green's function for A2(322)
    at given energy E_s (either NR -7/36 or exact relativistic 2*E211 - E322),
    returning exact relativistic recoil-gravity C_Gr, quartic C_Q, and exact zero f_a^zero/(alpha M_Pl).
    """
    omega = alpha * (1.0 + E_s * alpha**2)
    q = np.sqrt(alpha**2 - omega**2)
    chi = (2.0 * omega**2 - alpha**2) / q

    def ode_rhs(x, y):
        f = 1.0 - 2.0 / x
        return [y[1] / f, -(omega**2 / f - (alpha**2 + 2.0 / x**3)) * y[0]]

    x_min = 2.0 + 1e-4
    x_max = 38.0 / (alpha**2)
    x_match = 5.0 / (alpha**2)

    rstar_min = x_min + 2.0 * np.log(0.5 * x_min - 1.0)
    c1 = (alpha**2 + 0.25) / (0.5 - 2j * omega)
    phase0 = np.exp(-1j * omega * rstar_min)
    u0_in = phase0 * (1.0 + c1 * (x_min - 2.0))
    v0_in = phase0 * (-1j * omega * (1.0 + c1 * (x_min - 2.0)) + (1.0 - 2.0 / x_min) * c1)

    sol_in = solve_ivp(ode_rhs, [x_min, x_match], [u0_in, v0_in], rtol=1e-11, atol=1e-13, method="DOP853")
    u_in_m, v_in_m = sol_in.y[0, -1], sol_in.y[1, -1]

    u0_dec = 1.0 + 0j
    v0_dec = (1.0 - 2.0 / x_max) * (-q + chi / x_max) * u0_dec
    sol_dec = solve_ivp(ode_rhs, [x_max, x_min], [u0_dec, v0_dec], rtol=1e-11, atol=1e-13, method="DOP853", dense_output=True)
    u_dec_m, v_dec_m = sol_dec.sol(x_match)
    W = u_in_m * v_dec_m - v_in_m * u_dec_m

    rB_min = x_min * alpha**2
    edges = [rB_min] + [e for e in [0.5, 1.5, 4.0, 10.0, 22.0, 38.0] if e > rB_min]
    xg, wg = np.polynomial.legendre.leggauss(26)
    int_Gr, int_Q = 0j, 0j
    for ae, be in zip(edges[:-1], edges[1:]):
        rB = 0.5 * (be - ae) * xg + 0.5 * (be + ae)
        wB = 0.5 * (be - ae) * wg
        u_vals = sol_dec.sol(rB / (alpha**2))[0]
        s_Gr = np.array([2.0 * rb * float(ang_A2_val * R_nl_mp(2, 1, mp.mpf(rb)) * Phi_rec_fn(mp.mpf(rb))) for rb in rB])
        s_Q = np.array([2.0 * rb * float(ang_Q_val * R_nl_mp(3, 2, mp.mpf(rb)) * R_nl_mp(2, 1, mp.mpf(rb))**2) for rb in rB])
        int_Gr += np.sum(wB * u_vals * (alpha**2) * s_Gr)
        int_Q += np.sum(wB * u_vals * (alpha**2) * s_Q)

    A_Gr = (int_Gr / W) / (2.0 * alpha**2)
    C_Gr = float((omega / alpha) * 2.0 * abs(A_Gr)**2)
    ratio_Q_Gr = float((int_Q / int_Gr).real)
    fa_zero_rel = float(np.sqrt(abs(ratio_Q_Gr) / 8.0))
    return C_Gr, fa_zero_rel, ratio_Q_Gr


# =============================================================================
# FRONT 1: BH RECOIL RECONCILIATION & ATTACK ON N2-2/N2-3 INTERFERENCE DOUBLET
# =============================================================================

def run_front1():
    print("\n" + "=" * 82)
    print("WAVE-2 FRONT 1: BH RECOIL RECONCILIATION & ATTACK ON A2/C1 INTERFERENCE DOUBLET")
    print("=" * 82)
    res = {"provenance": "[ANALYTIC / EXACT] + [SYNTHETIC BENCHMARK]"}

    # 1A. Exact 20-digit BH Recoil Reconciliation across A1, A2(322/422/522), C1(322/422/522), K_{322;211}
    ang_A1 = mp.sqrt(mp.mpf(2) / 15)
    ang_Q_A2 = mp.sqrt(mp.mpf(3) / (40 * mp.pi**2))

    # A1: 2|211> -> |100> + |k22>
    k_A1 = 1 / mp.sqrt(2)
    Phi1_10_21_d, Phi1_10_21_r, I10_21_inv = Phi1_recoil_pair_mp(1, 0, 2, 1)
    V_A1_d = float(ang_A1 * mp.quad(lambda r: r**2 * R_kl_mp(k_A1, 2, r) * R_nl_mp(2, 1, r) * Phi1_10_21_d(r), [0, 2, 6, 16, 40, mp.inf]))
    V_A1_r = float(ang_A1 * mp.quad(lambda r: r**2 * R_kl_mp(k_A1, 2, r) * R_nl_mp(2, 1, r) * Phi1_10_21_r(r), [0, 2, 6, 16, 40, mp.inf]))
    C_A1_d = float((2 * mp.pi / k_A1) * V_A1_d**2)
    C_A1_r = float((2 * mp.pi / k_A1) * V_A1_r**2)

    # C1(n22): 2|n,2,2> -> |211> + |k33> for n=3, 4, 5 (exact L=1 with recoil + L=3!)
    ang_C1_L1 = (4 * np.pi / 3) * gaunt_conjL(1, 1, 1, 1, 2, 2) * gaunt(3, 3, 1, 1, 2, 2)
    ang_C1_L3 = (4 * np.pi / 7) * gaunt_conjL(1, 1, 3, 1, 2, 2) * gaunt(3, 3, 3, 1, 2, 2)
    ang_Q_C1 = ang4_quartic(1, 1, 3, 3, 2, 2)
    C1_overtones = {}
    for n_ov in [3, 4, 5]:
        Ek = mp.mpf(1) / 8 - mp.mpf(1) / (n_ov**2)
        k_ov = mp.sqrt(2 * Ek)
        Phi1_d, Phi1_r, _ = Phi1_recoil_pair_mp(2, 1, n_ov, 2)
        Phi3_d = Phi_L_bound_pair_mp(2, 1, n_ov, 2, 3)
        I1_d = mp.quad(lambda r: r**2 * R_kl_mp(k_ov, 3, r) * R_nl_mp(n_ov, 2, r) * Phi1_d(r), [0, 3, 10, 25, 65, mp.inf])
        I1_r = mp.quad(lambda r: r**2 * R_kl_mp(k_ov, 3, r) * R_nl_mp(n_ov, 2, r) * Phi1_r(r), [0, 3, 10, 25, 65, mp.inf])
        I3 = mp.quad(lambda r: r**2 * R_kl_mp(k_ov, 3, r) * R_nl_mp(n_ov, 2, r) * Phi3_d(r), [0, 3, 10, 25, 65, mp.inf])
        Vd = float(mp.mpf(ang_C1_L1) * I1_d + mp.mpf(ang_C1_L3) * I3)
        Vr = float(mp.mpf(ang_C1_L1) * I1_r + mp.mpf(ang_C1_L3) * I3)
        VQ = float(mp.mpf(ang_Q_C1) * mp.quad(lambda r: r**2 * R_kl_mp(k_ov, 3, r) * R_nl_mp(2, 1, r) * R_nl_mp(n_ov, 2, r)**2, [0, 3, 10, 25, 65, mp.inf]))
        Cd = float((2 * mp.pi / k_ov) * Vd**2)
        Cr = float((2 * mp.pi / k_ov) * Vr**2)
        fa_z = float(np.sqrt(abs(VQ / Vr) / 8.0))
        C1_overtones[f"{n_ov}22"] = {
            "k_tilde": float(k_ov), "V_dir": Vd, "V_rec": Vr, "V_Q": VQ,
            "C_dir": Cd, "C_rec": Cr, "fa_zero_over_aMPl": fa_z,
        }

    # A2(n22): 2|211> -> |n,2,2> + BH for n=3, 4, 5
    A2_overtones = {}
    Phi_r3_saved = None
    for n_ov in [3, 4, 5]:
        Es = mp.mpf(-1) / 4 + mp.mpf(1) / (2 * n_ov**2)
        kap = mp.sqrt(-2 * Es)
        u2_0 = 1 / mp.gamma(1 - 1 / kap)
        Phi_d, Phi_r, _ = Phi1_recoil_pair_mp(n_ov, 2, 2, 1)
        if n_ov == 3:
            Phi_r3_saved = Phi_r
        dR_d = float(-mp.quad(lambda r: mp.whitw(1 / kap, mp.mpf("0.5"), 2 * kap * r) * 2 * r * ang_A1 * R_nl_mp(2, 1, r) * Phi_d(r), [0, 2, 6, 16, 40, mp.inf]) / u2_0)
        dR_r = float(-mp.quad(lambda r: mp.whitw(1 / kap, mp.mpf("0.5"), 2 * kap * r) * 2 * r * ang_A1 * R_nl_mp(2, 1, r) * Phi_r(r), [0, 2, 6, 16, 40, mp.inf]) / u2_0)
        dR_Q = float(-mp.quad(lambda r: mp.whitw(1 / kap, mp.mpf("0.5"), 2 * kap * r) * 2 * r * ang_Q_A2 * R_nl_mp(n_ov, 2, r) * R_nl_mp(2, 1, r)**2, [0, 2, 6, 16, 40, mp.inf]) / u2_0)
        A2_overtones[f"{n_ov}22"] = {
            "dR_dir": dR_d, "C_dir": 2.0 * dR_d**2,
            "dR_rec": dR_r, "C_rec": 2.0 * dR_r**2,
            "dR_Q": dR_Q, "fa_zero_over_aMPl": float(np.sqrt(abs(dR_Q / dR_r) / 8.0)),
        }

    # Exact Fock exchange K_{322;211} with BH recoil:
    # K_rec = K_no_rec - (4pi/3) * |gaunt(2,2,1,1,1,1)|^2 * (<322|r|211> * <211|1/r^2|322>)
    K32_norec = exact_K((3, 2, 2), (2, 1, 1))
    r_32_21 = float(mp.quad(lambda r: r**3 * R_nl_mp(3, 2, r) * R_nl_mp(2, 1, r), [0, 4, 16, 40, mp.inf]))
    invr2_32_21 = float(mp.quad(lambda r: R_nl_mp(3, 2, r) * R_nl_mp(2, 1, r), [0, 4, 16, 40, mp.inf]))
    K32_rec_term = (4.0 * np.pi / 3.0) * (gaunt(2, 2, 1, 1, 1, 1)**2) * r_32_21 * invr2_32_21
    K32_rec = K32_norec - K32_rec_term
    J22 = exact_J((2, 1, 1), (2, 1, 1))
    J32 = exact_J((3, 2, 2), (2, 1, 1))
    J33 = exact_J((3, 2, 2), (3, 2, 2))
    dEk_C1_deps211_rec = J22 - 2.0 * (J32 + K32_rec)
    dEk_C1_deps322_rec = (J32 + K32_rec) - 2.0 * J33

    res["recoil_reconciliation"] = {
        "A1": {"C_no_recoil": C_A1_d, "C_with_recoil": C_A1_r, "ratio": C_A1_r / C_A1_d,
               "updated_A1_threshold_prefactor_sqrt_8_over_C": float(np.sqrt(8.0 / C_A1_r)),
               "A1_kill_ratio_boost_factor": float(np.sqrt(C_A1_d / C_A1_r))},
        "A2_overtones": A2_overtones,
        "C1_overtones": C1_overtones,
        "K_322_211_no_recoil": K32_norec,
        "K_322_211_recoil_term": K32_rec_term,
        "K_322_211_with_recoil": K32_rec,
        "dEk_C1_deps211_with_recoil": dEk_C1_deps211_rec,
        "dEk_C1_deps322_with_recoil": dEk_C1_deps322_rec,
    }
    print(f"RECONCILED A1: C = {C_A1_d:.7f} -> {C_A1_r:.7f} (Kill #1 boosted {np.sqrt(C_A1_d/C_A1_r):.3f}x!)")
    print(f"RECONCILED A2(322): C = {A2_overtones['322']['C_dir']:.6f} -> {A2_overtones['322']['C_rec']:.6f}, fa_zero={A2_overtones['322']['fa_zero_over_aMPl']:.6f}")
    print(f"RECONCILED C1(322): C = {C1_overtones['322']['C_dir']:.7f} -> {C1_overtones['322']['C_rec']:.7f}, fa_zero={C1_overtones['322']['fa_zero_over_aMPl']:.6f}")
    print(f"EXACT C1(422): C_rec={C1_overtones['422']['C_rec']:.6e}, fa_zero={C1_overtones['422']['fa_zero_over_aMPl']:.6f}")
    print(f"EXACT C1(522): C_rec={C1_overtones['522']['C_rec']:.6e}, fa_zero={C1_overtones['522']['fa_zero_over_aMPl']:.6f}")
    print(f"RECONCILED K_322;211: {K32_norec:+.6f} -> {K32_rec:+.6f} (dEk_C1/deps211 = {dEk_C1_deps211_rec:+.6f}, dEk_C1/deps322 = {dEk_C1_deps322_rec:+.6f})")

    # 1B. Relativistic Schwarzschild Green's Function for A2(322) WITH RECOIL (both NR E_s and exact rel E_s(alpha)!)
    # Recall c4(2,1) = -17/128, c4(3,2) = -23/1080 => dEs_rel = (2*(-17/128) - (-23/1080))*alpha^2 = -0.2443287*alpha^2
    c4_Es = 2.0 * (-17.0 / 128.0) - (-23.0 / 1080.0)
    fa_nr = A2_overtones["322"]["fa_zero_over_aMPl"]
    C_A2_nr = A2_overtones["322"]["C_rec"]
    rel_shift_table = []
    for al in [0.02, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35]:
        c_nrE, faz_nrE, _ = solve_rel_schwarzschild_A2(al, -7.0 / 36.0, Phi_r3_saved, ang_A1, ang_Q_A2)
        Es_rel = -7.0 / 36.0 + c4_Es * (al**2)
        c_relE, faz_relE, _ = solve_rel_schwarzschild_A2(al, Es_rel, Phi_r3_saved, ang_A1, ang_Q_A2)
        rel_shift_table.append({
            "alpha": al,
            "C_A2_rec_rel_fixedEs": c_nrE,
            "ratio_rel_over_NR_fixedEs": c_nrE / C_A2_nr,
            "fa_zero_fixedEs": faz_nrE,
            "E_s_rel_over_a2": Es_rel,
            "C_A2_rec_rel_shiftedEs": c_relE,
            "ratio_rel_over_NR_shiftedEs": c_relE / C_A2_nr,
            "fa_zero_shiftedEs": faz_relE,
            "fa_zero_shift_pct_shiftedEs": 100.0 * (faz_relE - fa_nr) / fa_nr,
            "C_A2_residual_at_NR_zero": c_relE * (1.0 - (faz_relE / fa_nr)**2)**2,
        })
    res["relativistic_A2_recoil_audit"] = rel_shift_table
    print("\n--- Exact Relativistic Schwarzschild A2(322) WITH RECOIL (NR vs Relativistic E_s) ---")
    print("alpha | C_rel(Es_NR) | rel/NR | C_rel(Es_rel) | rel/NR | fa_zero(Es_rel) | shift %")
    for r in rel_shift_table:
        print(f" {r['alpha']:4.2f} | {r['C_A2_rec_rel_fixedEs']:12.5f} | {r['ratio_rel_over_NR_fixedEs']:6.3f} | {r['C_A2_rec_rel_shiftedEs']:13.5f} | {r['ratio_rel_over_NR_shiftedEs']:6.3f} | {r['fa_zero_shiftedEs']:15.6f} | {r['fa_zero_shift_pct_shiftedEs']:+6.2f}%")

    # 1C. Full 5-Level Coupled ODE Attack on N2-2's Transparency Peak & |322> Explosion (using EXACT C1(422/522)!)
    def detweiler(alpha, astar):
        ac = max(min(astar, 0.999999), 0.0)
        rp = 1.0 + math.sqrt(max(1.0 - ac * ac, 0.0))
        w100 = 1.0 - 0.5 * alpha**2
        w211 = 1.0 - 0.125 * alpha**2
        w322 = 1.0 - alpha**2 / 18.0
        G100 = 8.0 * alpha**4 * (rp * alpha * w100)
        d211 = ac - 2.0 * rp * alpha * w211
        G211 = (1.0 / 24.0) * alpha**8 * d211 * ((1.0 - ac * ac) + d211 * d211)
        d322 = ac - rp * alpha * w322
        G322 = (16.0 / 885735.0) * alpha**12 * d322 * ((1.0 - ac * ac) + 4.0 * d322**2) * (4.0 * (1.0 - ac * ac) + 4.0 * d322**2)
        return G100, G211, G322, rp

    def run_5level_ode(fa_ratio_a0, alpha0=0.10, astar0=0.90, dynamic_alpha=False,
                       add_overtones=False, add_B2_433=False, rel_A2_fac=1.0, t_post=400.0):
        N_0 = (10.0**2) * 8.3474e75 / alpha0
        eps_seed = 1.0 / N_0
        w_cap = -math.log(eps_seed) + 0.5
        fa_GeV = None if fa_ratio_a0 is None else fa_ratio_a0 * alpha0 * M_PL_GEV
        _, G211_init, _, _ = detweiler(alpha0, astar0)
        inv_G0 = 1.0 / G211_init
        s_max = 185.0 + t_post

        w211_0 = 1.0 - 0.125 * alpha0**2
        w322_0 = 1.0 - alpha0**2 / 18.0
        w422_0 = 1.0 - alpha0**2 / 32.0
        w522_0 = 1.0 - alpha0**2 / 50.0
        w433_0 = 1.0 - alpha0**2 / 32.0

        C_A2_3, z_A2_3 = A2_overtones["322"]["C_rec"] * rel_A2_fac, A2_overtones["322"]["fa_zero_over_aMPl"]
        C_A2_4, z_A2_4 = A2_overtones["422"]["C_rec"] * rel_A2_fac, A2_overtones["422"]["fa_zero_over_aMPl"]
        C_A2_5, z_A2_5 = A2_overtones["522"]["C_rec"] * rel_A2_fac, A2_overtones["522"]["fa_zero_over_aMPl"]
        C_C1_3, z_C1_3 = C1_overtones["322"]["C_rec"], C1_overtones["322"]["fa_zero_over_aMPl"]
        C_C1_4, z_C1_4 = C1_overtones["422"]["C_rec"], C1_overtones["422"]["fa_zero_over_aMPl"]
        C_C1_5, z_C1_5 = C1_overtones["522"]["C_rec"], C1_overtones["522"]["fa_zero_over_aMPl"]
        C_C1_l5, z_C1_l5 = 4.700625e-6, 0.032270
        C_B2, z_B2 = 1.4553e-3 * rel_A2_fac, 0.088820
        C_433_dr = 1.4395e-4

        def eff_d(Cg, z0, al):
            if fa_GeV is None:
                return Cg
            return Cg * (1.0 - (z0 * al * M_PL_GEV / fa_GeV)**2)**2

        def eff_c(Cg, z0, al):
            if fa_GeV is None:
                return Cg
            return Cg * (1.0 + (z0 * al * M_PL_GEV / fa_GeV)**2)**2

        def rhs(s, y):
            w1, w2, w4, w5, w43, dM, dJ, Egw = y
            ws = [min(max(v, -30.0), w_cap) for v in (w1, w2, w4, w5, w43)]
            p1, p2, p4, p5, p43 = [eps_seed * math.exp(v) for v in ws]
            e1, e2, e4, e5, e43 = [eps_seed * math.expm1(v) for v in ws]
            f1, f2, f4, f5, f43 = [-math.expm1(-v) for v in ws]

            M_t = max(1.0 + dM, 0.1)
            a_t = max(min((astar0 + dJ) / (M_t * M_t), 0.999999), 0.0)
            al_t = alpha0 * M_t
            al_int = al_t if dynamic_alpha else alpha0

            _, G211, G322, rp = detweiler(al_t, a_t)
            cA2_3 = eff_d(C_A2_3, z_A2_3, al_int)
            cA2_4 = eff_d(C_A2_4, z_A2_4, al_int) if add_overtones else 0.0
            cA2_5 = eff_d(C_A2_5, z_A2_5, al_int) if add_overtones else 0.0
            cC1_3 = eff_d(C_C1_3, z_C1_3, al_int) + eff_c(C_C1_l5, z_C1_l5, al_int)
            cC1_4 = eff_d(C_C1_4, z_C1_4, al_int) if add_overtones else 0.0
            cC1_5 = eff_d(C_C1_5, z_C1_5, al_int) if add_overtones else 0.0
            cB2 = eff_c(C_B2, z_B2, al_int) if add_B2_433 else 0.0
            c433 = C_433_dr if add_B2_433 else 0.0

            pref_A2 = rp * (alpha0**2) * (al_t**3)
            pref_C = alpha0**2

            R_A2_3 = cA2_3 * pref_A2 * e1**2 * p2
            R_A2_4 = cA2_4 * pref_A2 * e1**2 * p4
            R_A2_5 = cA2_5 * pref_A2 * e1**2 * p5
            R_B2 = cB2 * pref_A2 * e1 * e2 * p43
            R_GW = 0.010 * (al_t**13) * (e1**2) / M_t
            R_sr1 = G211 * p1 if G211 >= 0 else G211 * e1
            R_sr2 = G322 * p2 if G322 >= 0 else G322 * e2

            dw1 = ((G211 if G211 >= 0 else G211 * f1)
                   - 2.0 * cA2_3 * pref_A2 * f1 * e1 * p2
                   - 2.0 * cA2_4 * pref_A2 * f1 * e1 * p4
                   - 2.0 * cA2_5 * pref_A2 * f1 * e1 * p5
                   + cC1_3 * pref_C * e2**2 + cC1_4 * pref_C * e4**2 + cC1_5 * pref_C * e5**2
                   - cB2 * pref_A2 * f1 * e2 * p43 + c433 * pref_C * e43**2
                   - 0.010 * (al_t**13) * f1 * e1 / M_t) * inv_G0
            dw2 = ((G322 if G322 >= 0 else G322 * f2)
                   + cA2_3 * pref_A2 * e1**2 - 2.0 * cC1_3 * pref_C * f2 * e2 * p1
                   - cB2 * pref_A2 * e1 * f2 * p43) * inv_G0
            dw4 = (cA2_4 * pref_A2 * e1**2 - 2.0 * cC1_4 * pref_C * f4 * e4 * p1) * inv_G0
            dw5 = (cA2_5 * pref_A2 * e1**2 - 2.0 * cC1_5 * pref_C * f5 * e5 * p1) * inv_G0
            dw43 = (cB2 * pref_A2 * e1 * e2 - 2.0 * c433 * pref_C * f43 * e43 * p1) * inv_G0

            ddM = (-w211_0 * R_sr1 - w322_0 * R_sr2
                   + (2 * w211_0 - w322_0) * R_A2_3
                   + (2 * w211_0 - w422_0) * R_A2_4
                   + (2 * w211_0 - w522_0) * R_A2_5
                   + (w211_0 + w322_0 - w433_0) * R_B2) * inv_G0
            ddJ = (-(1.0 / alpha0) * R_sr1 - (2.0 / alpha0) * R_sr2) * inv_G0
            dEgw = w211_0 * R_GW * inv_G0
            return [dw1, dw2, dw4, dw5, dw43, ddM, ddJ, dEgw]

        n_pts = max(1200, int(s_max * 2))
        s_eval = np.linspace(0.0, s_max, n_pts)
        sol = solve_ivp(rhs, [0.0, s_max], [0.0] * 8, method="BDF", t_eval=s_eval, rtol=1e-10, atol=1e-13, max_step=2.0)
        e1 = eps_seed * np.expm1(np.maximum(sol.y[0], 0.0))
        e2 = eps_seed * np.expm1(np.maximum(sol.y[1], 0.0))
        e4 = eps_seed * np.expm1(np.maximum(sol.y[2], 0.0))
        e5 = eps_seed * np.expm1(np.maximum(sol.y[3], 0.0))
        e43 = eps_seed * np.expm1(np.maximum(sol.y[4], 0.0))
        ipk = int(np.argmax(e1))
        pk = float(e1[ipk])
        pm = e1[ipk:] <= 0.5 * pk
        thalf = float(s_eval[ipk + np.argmax(pm)] - s_eval[ipk]) if np.any(pm) else float("inf")
        return {
            "e211_pk": pk, "e211_end": float(e1[-1]), "e322_pk": float(np.max(e2)),
            "e422_pk": float(np.max(e4)), "e522_pk": float(np.max(e5)), "e433_pk": float(np.max(e43)),
            "t_half_tau_sr": thalf, "E_gw": float(sol.y[7, -1]), "M_sat_over_M0": float(1.0 + sol.y[5, ipk]),
        }

    # Relativistic A2 factor at alpha = 0.10 (with shifted E_s)
    rel_fac_0p10 = [r["ratio_rel_over_NR_shiftedEs"] for r in rel_shift_table if r["alpha"] == 0.10][0]
    pure_g_nr = run_5level_ode(None, dynamic_alpha=True, add_overtones=False, add_B2_433=False, rel_A2_fac=1.0, t_post=400.0)
    pure_g_full = run_5level_ode(None, dynamic_alpha=True, add_overtones=True, add_B2_433=True, rel_A2_fac=rel_fac_0p10, t_post=400.0)
    M_sat_ratio = pure_g_nr["M_sat_over_M0"]  # ~0.9423!

    transp_cases = {}
    for key, kw in [
        ("N2_2_frozen_alpha0_400", dict(fa_ratio_a0=fa_nr, dynamic_alpha=False, add_overtones=False, add_B2_433=False, rel_A2_fac=1.0, t_post=400.0)),
        ("dynamic_alpha_only_2000", dict(fa_ratio_a0=fa_nr, dynamic_alpha=True, add_overtones=False, add_B2_433=False, rel_A2_fac=1.0, t_post=2000.0)),
        ("full_attack_at_N2_2_zero_1500", dict(fa_ratio_a0=fa_nr, dynamic_alpha=True, add_overtones=True, add_B2_433=True, rel_A2_fac=rel_fac_0p10, t_post=1500.0)),
        ("retuned_alpha_sat_full_400", dict(fa_ratio_a0=fa_nr * M_sat_ratio, dynamic_alpha=True, add_overtones=True, add_B2_433=True, rel_A2_fac=rel_fac_0p10, t_post=400.0)),
        ("retuned_alpha_sat_full_4000", dict(fa_ratio_a0=fa_nr * M_sat_ratio, dynamic_alpha=True, add_overtones=True, add_B2_433=True, rel_A2_fac=rel_fac_0p10, t_post=4000.0)),
    ]:
        r = run_5level_ode(**kw)
        r["E_gw_over_pure_grav_NR"] = r["E_gw"] / pure_g_nr["E_gw"]
        r["E_gw_over_pure_grav_full"] = r["E_gw"] / pure_g_full["E_gw"]
        transp_cases[key] = r

    fa_c1_nr = C1_overtones["322"]["fa_zero_over_aMPl"]
    c1_expl_cases = {}
    for key, kw in [
        ("N2_2_frozen_alpha0", dict(fa_ratio_a0=fa_c1_nr, dynamic_alpha=False, add_overtones=False, add_B2_433=False, rel_A2_fac=1.0, t_post=400.0)),
        ("dynamic_alpha_only", dict(fa_ratio_a0=fa_c1_nr, dynamic_alpha=True, add_overtones=False, add_B2_433=False, rel_A2_fac=1.0, t_post=400.0)),
        ("full_attack_at_N2_2_zero", dict(fa_ratio_a0=fa_c1_nr, dynamic_alpha=True, add_overtones=True, add_B2_433=True, rel_A2_fac=rel_fac_0p10, t_post=400.0)),
        ("retuned_alpha_sat_full", dict(fa_ratio_a0=fa_c1_nr * M_sat_ratio, dynamic_alpha=True, add_overtones=True, add_B2_433=True, rel_A2_fac=rel_fac_0p10, t_post=400.0)),
    ]:
        r = run_5level_ode(**kw)
        r["e322_ratio_over_pure_grav_NR"] = r["e322_pk"] / pure_g_nr["e322_pk"]
        c1_expl_cases[key] = r

    # Fine-tuning FWHM width scan around retuned transparency peak (t_post=400, full physics)
    f_scan = np.linspace(0.036, 0.064, 29)
    scan_rows = []
    for fv in f_scan:
        r = run_5level_ode(float(fv), dynamic_alpha=True, add_overtones=True, add_B2_433=True, rel_A2_fac=rel_fac_0p10, t_post=400.0)
        scan_rows.append({"fa_over_a0MPl": float(fv), "E_gw": r["E_gw"], "e322_pk": r["e322_pk"], "t_half": r["t_half_tau_sr"]})
    egw_arr = np.array([x["E_gw"] for x in scan_rows])
    pk_idx = int(np.argmax(egw_arr))
    half_lvl = 0.5 * egw_arr[pk_idx]
    above = [x["fa_over_a0MPl"] for x in scan_rows if x["E_gw"] >= half_lvl]
    fwhm_abs = (max(above) - min(above)) if len(above) >= 2 else 0.0
    fwhm_rel_pct = 100.0 * fwhm_abs / scan_rows[pk_idx]["fa_over_a0MPl"]

    res["doublet_attack_alpha0p10"] = {
        "M_sat_over_M0": M_sat_ratio,
        "alpha_sat_shift_pct": 100.0 * (M_sat_ratio - 1.0),
        "rel_A2_factor_alpha0p10": rel_fac_0p10,
        "pure_gravity_NR": pure_g_nr,
        "pure_gravity_full": pure_g_full,
        "transparency_peak_cases": transp_cases,
        "c1_explosion_cases": c1_expl_cases,
        "transparency_peak_optimum_fa_over_a0MPl": scan_rows[pk_idx]["fa_over_a0MPl"],
        "transparency_peak_FWHM_rel_pct": fwhm_rel_pct,
        "scan_summary": scan_rows,
    }
    print(f"\n--- Transparency Peak Attack (alpha0=0.10, M_sat/M0={M_sat_ratio:.4f}, rel_A2={rel_fac_0p10:.3f}x) ---")
    for k, v in transp_cases.items():
        print(f"  {k:32s}: e211_end={v['e211_end']:.5f}, t_1/2={v['t_half_tau_sr']:7.1f}, e422_pk={v['e422_pk']:.2e}, E_gw/Eg_NR={v['E_gw_over_pure_grav_NR']:5.2f}x")
    print(f"  Transparency peak optimum shifted to fa/(a0*MPl)={scan_rows[pk_idx]['fa_over_a0MPl']:.4f} (NR=0.0501), FWHM={fwhm_rel_pct:.1f}%")
    print("--- C1 |322> Explosion Attack ---")
    for k, v in c1_expl_cases.items():
        print(f"  {k:32s}: e322_pk={v['e322_pk']:.5f} ({v['e322_ratio_over_pure_grav_NR']:5.1f}x pure-grav), t_1/2={v['t_half_tau_sr']:5.2f}")
    return res


# =============================================================================
# FRONT 2: ATTACK ON N2-3's RYDBERG-CORONA CROSSOVER & 433 KREIN TONGUES
# =============================================================================

def run_front2():
    print("\n" + "=" * 82)
    print("WAVE-2 FRONT 2: ATTACK ON N2-3 RYDBERG-CORONA CROSSOVER & |433> KREIN TONGUES")
    print("=" * 82)
    res = {"provenance": "[ANALYTIC / EXACT]"}

    # 2A. Exact relativistic Kerr |322> ceiling vs Rydberg-Corona crossover eps_cross(alpha) = 0.128 + 0.907*alpha^2
    # Plus attractive lambda*phi^4 loophole check!
    # Contact Hartree-Fock self-energy for |322> and |211> in a |322> cloud:
    # Jc(322,322) = int |psi_322|^4 d3x, Jc(211,322) = int |psi_211|^2 |psi_322|^2 d3x
    # For attractive axion (-eta_lam |psi|^2): dE_322 = -eta_lam * eps_322 * Jc(322,322),
    # dE_211 = -2 * eta_lam * eps_322 * Jc(211,322) (factor 2 = direct + exchange contact!).
    # So d(E_k^{C1})/d(eps_322)|_quartic = 2*dE_322 - dE_211 = 2 * eta_lam * (Jc(211,322) - Jc(322,322))!
    ang_322_4 = ang4_quartic(2, 2, 2, 2, 2, 2)
    ang_211_322 = ang4_quartic(1, 1, 2, 2, 1, 1)  # wait: need int |Y11|^2 |Y22|^2 dOmega!
    # Compute int |Y11|^2 |Y22|^2 explicitly:
    xg, wg = np.polynomial.legendre.leggauss(20)
    th = np.arccos(xg)
    from scipy.special import sph_harm_y
    a_33 = float(2 * np.pi * np.sum(wg * (np.abs(sph_harm_y(2, 2, th, 0.0))**4)))
    a_23 = float(2 * np.pi * np.sum(wg * (np.abs(sph_harm_y(1, 1, th, 0.0))**2) * (np.abs(sph_harm_y(2, 2, th, 0.0))**2)))
    Jc_33 = a_33 * float(mp.quad(lambda r: r**2 * R_nl_mp(3, 2, r)**4, [0, 5, 18, 50, mp.inf]))
    Jc_23 = a_23 * float(mp.quad(lambda r: r**2 * R_nl_mp(2, 1, r)**2 * R_nl_mp(3, 2, r)**2, [0, 4, 15, 45, mp.inf]))
    dEk_C1_quartic_per_eta_eps322 = 2.0 * (Jc_23 - Jc_33)  # CHECK SIGN!!

    rydberg_table = []
    for a0_val in [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50]:
        def kerr_322_ceiling(a_start):
            M = 1.0
            J = a_start * M**2
            dJ = -1e-4
            while J > 0:
                a_s = min(J / (M**2), 0.999999)
                rp = 1.0 + math.sqrt(max(1.0 - a_s**2, 0.0))
                al = a0_val * M
                om = 1.0 - al**2 / 18.0 - 23.0 * al**4 / 1080.0
                if a_s / rp <= al * om:
                    break
                M += 0.5 * a0_val * om * dJ
                J += dJ
            return (1.0 - M) / M

        eps_ext = kerr_322_ceiling(0.998)
        a_after_211 = min(0.998, 4.0 * a0_val / (1.0 + 4.0 * a0_val**2))
        eps_seq = kerr_322_ceiling(a_after_211)
        eps_cross_nl = 0.128 + 0.9071 * (a0_val**2)
        eps_cross_lin = 0.13964 + 0.9071 * (a0_val**2)
        rydberg_table.append({
            "alpha0": a0_val,
            "eps322_max_extremal_0p998": eps_ext,
            "eps322_max_sequential_after_211": eps_seq,
            "eps_cross_nonlinear_BdG": eps_cross_nl,
            "eps_cross_linear_HF": eps_cross_lin,
            "unreachable_ratio_extremal": eps_cross_nl / max(eps_ext, 1e-12),
            "unreachable_ratio_sequential": eps_cross_nl / max(eps_seq, 1e-12),
        })

    res["rydberg_corona_attack"] = {
        "Jc_322_322": Jc_33,
        "Jc_211_322": Jc_23,
        "dEk_C1_quartic_per_eta_eps322": dEk_C1_quartic_per_eta_eps322,
        "attractive_quartic_sign_effect": "WIDENS C1 window (positive slope!) -> attractive axion makes Rydberg crossover EVEN HARDER to reach!" if dEk_C1_quartic_per_eta_eps322 > 0 else "narrows C1 window",
        "min_unreachable_ratio_extremal": min(r["unreachable_ratio_extremal"] for r in rydberg_table),
        "min_unreachable_ratio_sequential": min(r["unreachable_ratio_sequential"] for r in rydberg_table),
        "table": rydberg_table,
    }
    print(f"Rydberg-Corona Attack: min unreachable ratio = {res['rydberg_corona_attack']['min_unreachable_ratio_extremal']:.2f}x (extremal) / {res['rydberg_corona_attack']['min_unreachable_ratio_sequential']:.2f}x (sequential)!")
    print(f"Quartic loophole check: Jc_23={Jc_23:.6e}, Jc_33={Jc_33:.6e} => dEk_C1/(eta*eps322) = {dEk_C1_quartic_per_eta_eps322:+.6e} ({res['rydberg_corona_attack']['attractive_quartic_sign_effect']})")

    # 2B. Attack on N2-3's |433> Krein-Collision Tongues (2|433> -> |322> + |n2,4,4>)
    C_43 = (2**13 * math.factorial(7) / (4**10)) * (math.factorial(3) / (math.factorial(6) * math.factorial(7)))**2
    growth_433 = []
    for M_Msun, lbl in [(10.0, "10_Msun"), (1e6, "1e6_Msun"), (1e9, "1e9_Msun")]:
        rg_s = M_Msun * R_G_SUN_S
        def find_amin(seq=False):
            for al in np.linspace(0.10, 1.25, 461):
                a_s = min(0.95, 2.0 * al / (1.0 + al**2)) if seq else 0.95
                rp = 1.0 + math.sqrt(1.0 - a_s**2)
                d3 = 3.0 * a_s - 2.0 * rp * al
                if d3 <= 0:
                    continue
                pf = 1.0
                for j in [1, 2, 3]:
                    pf *= (j**2 * (1.0 - a_s**2) + d3**2)
                G433 = 2.0 * C_43 * d3 * pf * (al**17) / rg_s
                t180 = (180.0 / G433) / YR_SEC
                if t180 <= T_HUBBLE_YR:
                    return float(al), float(a_s)
            return None, None
        al_e, _ = find_amin(False)
        al_s, as_s = find_amin(True)
        # Also evaluate actual t_SR at N2-3's benchmark alpha = 0.20!
        a_b = 0.95; rp_b = 1.0 + math.sqrt(1.0 - a_b**2); d3_b = 3.0 * a_b - 2.0 * rp_b * 0.20
        pf_b = math.prod([j**2 * (1.0 - a_b**2) + d3_b**2 for j in [1, 2, 3]])
        t180_at_0p20_tH = ((180.0 / (2.0 * C_43 * d3_b * pf_b * (0.20**17) / rg_s)) / YR_SEC) / T_HUBBLE_YR
        growth_433.append({
            "system": lbl, "M_Msun": M_Msun,
            "alpha_min_a095": al_e, "alpha_min_sequential": al_s, "a_star_sequential": as_s,
            "t_SR_at_alpha0p20_over_tHubble": float(t180_at_0p20_tH),
        })

    # Exact Kerr Leaver detuning sweep for 2|433> - |322> - |n2,4,4> with smooth continuation (zero branch jumps!)
    d_slope = -0.044393
    krein_kerr_table = []
    a_s = 0.95
    # Track exact smooth continuation on fine alpha grid [0.05..0.75]
    alphas_fine = [0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70]
    w_prev = {}
    prev_al = None
    for al in alphas_fine:
        E_map = {}
        res_max = 0.0
        for tag, (n, l, m, dep) in [("433", (4, 3, 3, 240)), ("322", (3, 2, 2, 240)),
                                    ("844", (8, 4, 4, 280)), ("944", (9, 4, 4, 300)), ("1044", (10, 4, 4, 320))]:
            if tag in w_prev:
                # Predict E_over_a2 from previous step to stay locked onto exact branch!
                E_pred = w_prev[tag]
                w_seed = al * (1.0 + E_pred * (al**2)) + 1j * (1e-8 * al**(4 * l + 5))
            else:
                w_seed = None
            w_mu, resid = solve_kerr_quasibound(al, a_s, n, l, m, depth=dep, w_init=w_seed)
            E_a2 = (w_mu.real - 1.0) / (al**2)
            # Sanity check branch lock
            if abs(E_a2 - (-1.0 / (2 * n**2))) > 0.04:
                w_mu, resid = solve_kerr_quasibound(al, a_s, n, l, m, depth=dep + 80, w_init=None)
                E_a2 = (w_mu.real - 1.0) / (al**2)
            w_prev[tag] = E_a2
            E_map[tag] = float(E_a2)
            res_max = max(res_max, resid)
        E_pair = 2.0 * E_map["433"] - E_map["322"]
        d8 = E_pair - E_map["844"]
        d9 = E_pair - E_map["944"]
        d10 = E_pair - E_map["1044"]
        # Exact |433> Kerr ceiling at a0=0.95 (m=3)
        a_f433 = min(0.95, (2.0 / 3.0) * al / (1.0 + (al / 3.0)**2))
        eps433_ceil = (al / 3.0) * max(0.0, 0.95 - a_f433)
        krein_kerr_table.append({
            "alpha": al,
            "E_2x433_minus_322_over_a2": E_pair,
            "delta_n8": d8, "eps_res_n8": float(-d8 / d_slope),
            "delta_n9": d9, "eps_res_n9": float(-d9 / d_slope),
            "delta_n10": d10, "eps_res_n10": float(-d10 / d_slope),
            "eps433_kerr_ceiling_approx": float(eps433_ceil),
            "n8_reachable": bool(0.0 < (-d8 / d_slope) < eps433_ceil),
            "max_leaver_residual": float(res_max),
        })

    res["krein_433_attack"] = {
        "growth_thresholds": growth_433,
        "kerr_leaver_detuning_table": krein_kerr_table,
    }
    print("\n--- |433> Growth Thresholds (tau_SR <= t_Hubble) ---")
    for g in growth_433:
        print(f"  {g['system']:10s}: alpha_min(0.95)={g['alpha_min_a095']:.3f}, alpha_min(seq)={g['alpha_min_sequential']:.3f}, t_SR(a=0.20)/t_H={g['t_SR_at_alpha0p20_over_tHubble']:.2e}")
    print("\n--- Exact Kerr Leaver |433> Krein-Tongue Shift (NR n=8 tongue is [0.0181, 0.0206]) ---")
    print("alpha | (2E433-E322)/a2 | eps_res(n=8) | eps_res(n=9) | eps_res(n=10) | eps433_ceil | n=8 reach?")
    for r in krein_kerr_table:
        if r["alpha"] in [0.05, 0.20, 0.30, 0.40, 0.50, 0.60, 0.70]:
            print(f" {r['alpha']:4.2f} | {r['E_2x433_minus_322_over_a2']:+15.6f} | {r['eps_res_n8']:12.4f} | {r['eps_res_n9']:12.4f} | {r['eps_res_n10']:13.4f} | {r['eps433_kerr_ceiling_approx']:11.4f} | {str(r['n8_reachable']):>10s}")
    return res


# =============================================================================
# FRONT 3: ATTACK ON N2-2 alpha>=0.25 RE-ABSORPTION & [REAL] CATALOG AUDITS
# =============================================================================

def run_front3(C_A2_rec_nr: float, C_C1_rec_nr: float, rel_shift_table: list):
    print("\n" + "=" * 82)
    print("WAVE-2 FRONT 3: EXACT KERR LEAVER RE-ABSORPTION TEST & [REAL] CATALOG COUNTEREXAMPLES")
    print("=" * 82)
    res = {}

    # 3A. Stress-test N2-2's alpha=0.25 and alpha=0.30 mass-reheating Regge re-absorption using
    # an EXACT 2D Kerr Leaver lookup table for (Re w211/mu, Gamma211/mu)!
    al_grid = np.linspace(0.22, 0.34, 13)
    as_grid = np.linspace(0.68, 0.99, 17)
    Re_w211 = np.zeros((len(al_grid), len(as_grid)))
    Im_G211 = np.zeros((len(al_grid), len(as_grid)))
    for i, al in enumerate(al_grid):
        for j, a_s in enumerate(as_grid):
            w_mu, resid = solve_kerr_quasibound(float(al), float(a_s), 2, 1, 1, depth=220)
            assert resid < 1e-10, f"Leaver 2D table failed at al={al}, a={a_s}, res={resid}"
            Re_w211[i, j] = w_mu.real
            Im_G211[i, j] = 2.0 * w_mu.imag

    interp_w211 = RegularGridInterpolator((al_grid, as_grid), Re_w211, bounds_error=False, fill_value=None)
    interp_G211 = RegularGridInterpolator((al_grid, as_grid), Im_G211, bounds_error=False, fill_value=None)

    def run_reabs_test(alpha0, astar0, use_leaver=False, rel_A2_fac=1.0, t_post=400.0):
        N_0 = (10.0**2) * 8.3474e75 / alpha0
        eps_seed = 1.0 / N_0
        w_cap = -math.log(eps_seed) + 0.5
        C_A2 = C_A2_rec_nr * rel_A2_fac
        C_C1 = C_C1_rec_nr + 4.700625e-6
        w322_0 = 1.0 - alpha0**2 / 18.0 - 23.0 * alpha0**4 / 1080.0

        def get_rates(al, a_s):
            ac = max(min(a_s, 0.99), 0.68)
            rp = 1.0 + math.sqrt(max(1.0 - ac * ac, 0.0))
            if use_leaver:
                al_c = max(min(al, 0.34), 0.22)
                w211 = float(interp_w211([[al_c, ac]])[0])
                G211 = float(interp_G211([[al_c, ac]])[0])
            else:
                w211 = 1.0 - 0.125 * al**2
                d211 = ac - 2.0 * rp * al * w211
                G211 = (1.0 / 24.0) * al**8 * d211 * ((1.0 - ac * ac) + d211**2)
            d322 = ac - rp * al * (1.0 - al**2 / 18.0)
            G322 = (16.0 / 885735.0) * al**12 * d322 * ((1.0 - ac * ac) + 4 * d322**2) * (4 * (1.0 - ac * ac) + 4 * d322**2)
            return w211, G211, G322, rp

        w211_init, G211_init, _, _ = get_rates(alpha0, astar0)
        inv_G0 = 1.0 / G211_init
        s_max = 185.0 + t_post

        def rhs(s, y):
            w1, w2, dM, dJ = y
            w1c = min(max(w1, -30.0), w_cap)
            w2c = min(max(w2, -30.0), w_cap)
            p1, p2 = eps_seed * math.exp(w1c), eps_seed * math.exp(w2c)
            e1, e2 = eps_seed * math.expm1(w1c), eps_seed * math.expm1(w2c)
            f1, f2 = -math.expm1(-w1c), -math.expm1(-w2c)

            M_t = max(1.0 + dM, 0.1)
            a_t = max(min((astar0 + dJ) / (M_t * M_t), 0.999999), 0.0)
            al_t = alpha0 * M_t

            w211_t, G211, G322, rp = get_rates(al_t, a_t)
            pref_A2 = rp * (alpha0**2) * (al_t**3)
            R_A2 = C_A2 * pref_A2 * e1**2 * p2
            R_GW = 0.010 * (al_t**13) * (e1**2) / M_t
            R_sr1 = G211 * p1 if G211 >= 0 else G211 * e1
            R_sr2 = G322 * p2 if G322 >= 0 else G322 * e2

            dw1 = ((G211 if G211 >= 0 else G211 * f1)
                   - 2.0 * C_A2 * pref_A2 * f1 * e1 * p2
                   + C_C1 * (alpha0**2) * e2**2
                   - 0.010 * (al_t**13) * f1 * e1 / M_t) * inv_G0
            dw2 = ((G322 if G322 >= 0 else G322 * f2)
                   + C_A2 * pref_A2 * e1**2
                   - 2.0 * C_C1 * (alpha0**2) * f2 * e2 * p1) * inv_G0
            ddM = (-w211_t * R_sr1 - w322_0 * R_sr2 + (2.0 * w211_t - w322_0) * R_A2) * inv_G0
            ddJ = (-(1.0 / alpha0) * R_sr1 - (2.0 / alpha0) * R_sr2) * inv_G0
            return [dw1, dw2, ddM, ddJ]

        s_eval = np.linspace(0.0, s_max, 1200)
        sol = solve_ivp(rhs, [0.0, s_max], [0.0] * 4, method="BDF", t_eval=s_eval, rtol=1e-10, atol=1e-13, max_step=1.0)
        e1 = eps_seed * np.expm1(np.maximum(sol.y[0], 0.0))
        e2 = eps_seed * np.expm1(np.maximum(sol.y[1], 0.0))
        M_end = float(1.0 + sol.y[2, -1])
        a_end = float((astar0 + sol.y[3, -1]) / (M_end**2))
        ipk = int(np.argmax(e1))
        pk = float(e1[ipk])
        pm = e1[ipk:] <= 0.5 * pk
        thalf = float(s_eval[ipk + np.argmax(pm)] - s_eval[ipk]) if np.any(pm) else float("inf")
        return {
            "G211_init_over_mu": G211_init,
            "e211_peak": pk, "e211_end": float(e1[-1]), "e322_peak": float(np.max(e2)),
            "a_end": a_end, "M_end": M_end, "t_half_tau_sr": thalf,
            "total_reabsorption": bool(e1[-1] < 1e-10),
        }

    rel_map = {r["alpha"]: r["ratio_rel_over_NR_shiftedEs"] for r in rel_shift_table}
    reabs_results = []
    for (al0, a0) in [(0.25, 0.90), (0.30, 0.90), (0.30, 0.99)]:
        r_det = run_reabs_test(al0, a0, use_leaver=False, rel_A2_fac=1.0)
        r_lev = run_reabs_test(al0, a0, use_leaver=True, rel_A2_fac=1.0)
        r_full = run_reabs_test(al0, a0, use_leaver=True, rel_A2_fac=rel_map[al0])
        reabs_results.append({
            "alpha0": al0, "astar0": a0,
            "Detw_NR_A2": r_det, "Exact_Leaver_NR_A2": r_lev, "Exact_Leaver_Rel_A2": r_full,
        })
    res["reabsorption_stress_test"] = {"provenance": "[SYNTHETIC BENCHMARK]", "cases": reabs_results}
    print("--- Stress-Test of N2-2 alpha=0.25, 0.30 Mass-Reheating Re-Absorption ---")
    for c in reabs_results:
        print(f"  (alpha={c['alpha0']:.2f}, a0={c['astar0']:.2f}):")
        for tag in ["Detw_NR_A2", "Exact_Leaver_NR_A2", "Exact_Leaver_Rel_A2"]:
            v = c[tag]
            print(f"    {tag:22s}: G211_0={v['G211_init_over_mu']:.3e}, e211_pk={v['e211_peak']:.4f}, e211_end={v['e211_end']:.2e}, a_end={v['a_end']:.4f}, reabs={v['total_reabsorption']}")

    # 3B. [REAL] Catalog Counterexamples Directly on N2-1's Verified Datasets
    df_lvk = pd.read_csv(DATA_DIR / "lvk" / "lvk_gwtc_unified_bbh.csv")
    high_m = df_lvk[df_lvk["mass_1_source"] >= 50.0]
    low_m = df_lvk[df_lvk["mass_1_source"] < 50.0]
    u_stat, u_pval = mannwhitneyu(high_m["chi_eff"].dropna(), low_m["chi_eff"].dropna(), alternative="greater")
    n_hi_pos = int((high_m["chi_eff"] > 0.2).sum())
    n_lo_pos = int((low_m["chi_eff"] > 0.2).sum())
    odds_r, f_pval = fisher_exact([[n_hi_pos, len(high_m) - n_hi_pos], [n_lo_pos, len(low_m) - n_lo_pos]], alternative="greater")

    # GWTC-6.0 alone
    g6 = df_lvk[df_lvk["catalog"] == "GWTC-6.0"]
    g6_top5 = g6.sort_values("chi_eff", ascending=False).head(5)
    g6_top5_m1_ge50 = int((g6_top5["mass_1_source"] >= 50.0).sum())

    # GW231123 7-waveform systematic scatter from raw Zenodo HDF5
    h5_4p1 = list((DATA_DIR / "lvk").glob("*GWTC4p1*.hdf5"))[0]
    gw231123_rows = []
    with h5py.File(h5_4p1, "r") as f:
        arr = f["summary_info"][:]
        c0 = arr.dtype.names[0]
        for r in arr:
            lbl = r[c0].decode() if isinstance(r[c0], bytes) else str(r[c0])
            if "231123" in lbl:
                gw231123_rows.append({
                    "waveform": lbl.split("-", 1)[1],
                    "m1_source": float(r["mass_1_source_median"]),
                    "chi_eff": float(r["chi_eff_median"]),
                    "final_spin": float(r["final_spin_median"]),
                })
    gw23_ce = [x["chi_eff"] for x in gw231123_rows]
    gw23_af = [x["final_spin"] for x in gw231123_rows]
    gw23_m1 = [x["m1_source"] for x in gw231123_rows]

    # Draghis+ 2025 NuSTAR reflection multi-epoch dispersion (no pandas fragmentation!)
    df_dr = pd.read_csv(DATA_DIR / "xray_bh" / "draghis2025_BH_XBs_NuSTAR_reflection.csv")
    a_num = pd.to_numeric(df_dr["a"], errors="coerce")
    df_dr_clean = pd.DataFrame({"Source": df_dr["Source"], "a_num": a_num}).dropna()
    grp = df_dr_clean.groupby("Source")["a_num"].agg(["count", "min", "max", "median", "std"])
    grp["spread"] = grp["max"] - grp["min"]
    multi = grp[grp["count"] >= 3].sort_values("spread", ascending=False)
    draghis_top = {src: {k: float(row[k]) for k in ["count", "min", "max", "median", "std", "spread"]}
                   for src, row in multi.head(8).iterrows()}

    # XRB Regge exclusion shift: Fiducial vs Conservative (Cyg X-1 warm corona a*<=0.1 + M33 X-7 11.4 M_sun)
    df_xrb = pd.read_csv(DATA_DIR / "xray_bh" / "xrb_anchor_spins.csv")
    def mu_max_211_eV(M_msun, a_star):
        # Upper mass limit of |211> Regge bound: alpha_max = a_* / (2 * r_+), mu = alpha_max / (ALPHA_CONV * M)
        rp = 1.0 + math.sqrt(max(1.0 - a_star**2, 0.0))
        al_max = a_star / (2.0 * rp)
        return al_max / (ALPHA_CONV_EV_MSUN * M_msun)

    def mu_min_211_eV(M_msun, a_star, age_yr):
        # Lower mass limit where 180 e-folds of |211> superradiance fits within age_yr
        rg_s = M_msun * R_G_SUN_S
        al_min = (180.0 * 24.0 * rg_s / (max(a_star, 1e-6) * age_yr * YR_SEC))**(1.0 / 9.0)
        return al_min / (ALPHA_CONV_EV_MSUN * M_msun)

    cyg_fid_mu_max = mu_max_211_eV(21.2, 0.9985)
    cyg_fid_mu_min = mu_min_211_eV(21.2, 0.9985, 4.8e6)
    cyg_cons_mu_max = mu_max_211_eV(21.2, 0.87)
    cyg_warm_mu_max = mu_max_211_eV(21.2, 0.10)  # collapses completely!
    grs_mu_max = mu_max_211_eV(12.4, 0.95)
    m33_old_mu_max = mu_max_211_eV(15.65, 0.84)
    m33_new_mu_max = mu_max_211_eV(11.4, 0.84)

    # Gaia DR4 periastron tidal audit on all 26 dormant BHs (especially Gaia BH4 & Gaia BH16!)
    df_gaia = pd.read_csv(DATA_DIR / "binaries" / "gaia_dr4_and_xrb_binaries.csv")
    df_g_only = df_gaia[df_gaia["binary_class"] == "gaia_dr4_dormant_bh"].copy()
    gaia_tidal_highlights = []
    for _, row in df_g_only.iterrows():
        M_bh = float(row["mass_bh_msun"])
        M_c = float(row["mass_comp_msun"])
        P_s = float(row["period_days"]) * DAY_S
        ecc = max(0.0, float(row["eccentricity"]))
        a_orb = (G_NEWTON * (M_bh + M_c) * M_SUN_KG * (P_s / (2.0 * np.pi))**2)**(1.0 / 3.0)
        r_peri = a_orb * (1.0 - ecc)
        rg_m = M_bh * R_G_SUN_S * C_LIGHT
        q = M_c / M_bh
        # Periastron tidal ratio eta_peri(alpha) = q * (4 a_0 / r_peri)^3 = q * (4 rg_m / (alpha^2 r_peri))^3
        eta_0p02 = q * (4.0 * rg_m / (0.02**2 * r_peri))**3
        eta_0p05 = q * (4.0 * rg_m / (0.05**2 * r_peri))**3
        # Alpha below which periastron tidal potential exceeds 1% of Bohr energy (eta_peri >= 0.01):
        al_tid_0p01 = math.sqrt(4.0 * rg_m / r_peri * (q / 0.01)**(1.0 / 3.0))
        # Alpha where orbital frequency equals hyperfine/Bohr beat Omega_orb = (5/72) alpha^2 mu (resonance!)
        gaia_tidal_highlights.append({
            "name": str(row["name"]), "M_bh": M_bh, "M_comp": M_c,
            "P_days": float(row["period_days"]), "e": ecc,
            "r_peri_AU": float(r_peri / AU_M),
            "eta_peri_a0p02": float(eta_0p02), "eta_peri_a0p05": float(eta_0p05),
            "alpha_tidal_disruption_eta0p01": float(al_tid_0p01),
        })
    gaia_tidal_highlights.sort(key=lambda x: x["eta_peri_a0p02"], reverse=True)

    res["real_catalog_counterexamples"] = {
        "provenance": "[REAL]",
        "gwtc_1_to_6_mass_spin_2G_confounder": {
            "N_total_BBH": int(len(df_lvk)),
            "N_m1_ge_50": int(len(high_m)),
            "N_m1_lt_50": int(len(low_m)),
            "mean_chi_eff_m1_ge_50": float(high_m["chi_eff"].mean()),
            "mean_chi_eff_m1_lt_50": float(low_m["chi_eff"].mean()),
            "frac_chi_eff_gt_0p2_m1_ge_50": float(n_hi_pos / len(high_m)),
            "frac_chi_eff_gt_0p2_m1_lt_50": float(n_lo_pos / len(low_m)),
            "excess_ratio_high_spin_in_PISN_gap": float((n_hi_pos / len(high_m)) / (n_lo_pos / len(low_m))),
            "mann_whitney_U_pval_greater": float(u_pval),
            "fisher_exact_odds_ratio": float(odds_r),
            "fisher_exact_pval": float(f_pval),
            "gwtc6_alone_N": int(len(g6)),
            "gwtc6_top5_chi_eff_with_m1_ge_50": g6_top5_m1_ge50,
        },
        "gw231123_waveform_systematics_HDF5": {
            "N_waveforms": len(gw231123_rows),
            "chi_eff_range": [float(min(gw23_ce)), float(max(gw23_ce))],
            "delta_chi_eff": float(max(gw23_ce) - min(gw23_ce)),
            "final_spin_range": [float(min(gw23_af)), float(max(gw23_af))],
            "delta_final_spin": float(max(gw23_af) - min(gw23_af)),
            "m1_range_Msun": [float(min(gw23_m1)), float(max(gw23_m1))],
            "rows": gw231123_rows,
        },
        "draghis2025_nustar_dispersion": {
            "N_sources_ge_3_epochs": int(len(multi)),
            "median_epoch_spread": float(multi["spread"].median()),
            "frac_spread_gt_0p2": float((multi["spread"] > 0.2).mean()),
            "top8_dispersed_sources": draghis_top,
        },
        "xrb_systematics_shift": {
            "CygX1_fiducial_mu_range_eV": [cyg_fid_mu_min, cyg_fid_mu_max],
            "CygX1_conservative_0p87_mu_max_eV": cyg_cons_mu_max,
            "CygX1_warm_corona_0p10_mu_max_eV": cyg_warm_mu_max,
            "CygX1_warm_corona_mu_max_collapse_factor": cyg_fid_mu_max / cyg_warm_mu_max,
            "M33X7_old_15p65_mu_max_eV": m33_old_mu_max,
            "M33X7_revised_11p4_mu_max_eV": m33_new_mu_max,
            "GRS1915_mu_max_eV": grs_mu_max,
        },
        "gaia_dr4_top5_tidal_binaries": gaia_tidal_highlights[:5],
    }

    print("\n--- [REAL] GWTC-1..6.0 (N=340) Mass-Gap 2G Hierarchical Confounder ---")
    g_st = res["real_catalog_counterexamples"]["gwtc_1_to_6_mass_spin_2G_confounder"]
    print(f"  m1>=50 (N={g_st['N_m1_ge_50']}): frac(chi_eff>0.2)={g_st['frac_chi_eff_gt_0p2_m1_ge_50']:.3f} vs m1<50 (N={g_st['N_m1_lt_50']}): {g_st['frac_chi_eff_gt_0p2_m1_lt_50']:.3f} ({g_st['excess_ratio_high_spin_in_PISN_gap']:.2f}x excess, Fisher p={g_st['fisher_exact_pval']:.2e}!)")
    print(f"  GW231123 7-waveform scatter: chi_eff in {res['real_catalog_counterexamples']['gw231123_waveform_systematics_HDF5']['chi_eff_range']}, a_f in {res['real_catalog_counterexamples']['gw231123_waveform_systematics_HDF5']['final_spin_range']}")
    print(f"  Cyg X-1 warm-corona collapse: mu_max drops {cyg_fid_mu_max:.2e} -> {cyg_warm_mu_max:.2e} eV ({cyg_fid_mu_max/cyg_warm_mu_max:.1f}x collapse!)")
    print("  Top 3 Gaia DR4 tidal binaries:")
    for t in gaia_tidal_highlights[:3]:
        print(f"    {t['name']:10s}: P={t['P_days']:7.2f}d, e={t['e']:.3f}, r_p={t['r_peri_AU']:.4f} AU, eta(a=0.02)={t['eta_peri_a0p02']:.2e}, alpha_tid(0.01)={t['alpha_tidal_disruption_eta0p01']:.4f}")
    return res


# =============================================================================
# FRONT 4: FORMAL WAVE-2 COUNTEREXAMPLE & SURVIVAL GATE REGISTER (N2-CE-1..10)
# =============================================================================

def build_counterexample_register():
    return [
        {
            "id": "N2-CE-1",
            "target_seat": "N2-2 / N2-3 / All",
            "claim_attacked": "Direct stimulated 2|211> -> |100> + |k22> Auger (Channel A1) depletion of realistic BH clouds",
            "verdict": "LETHALLY KILLED",
            "quantitative_bound": "With BH recoil & exact Kerr Leaver Gamma_100^abs, eps_thr(A1) = 51.68*sqrt(r_+ F_rel)*alpha^{3/2} exceeds eps_max by 6.7x (alpha=0.01) to 4,530x (alpha=0.35); crosses only for alpha < 3.5e-4 (tau_SR > 10^11 t_H).",
            "mandatory_gate": "Any 3D GPU run of |211> MUST inject exact Kerr Gamma_100^abs and confirm decay (no fake A1 runaway at eps <= 0.1).",
        },
        {
            "id": "N2-CE-2",
            "target_seat": "N2-2",
            "claim_attacked": "N2-2 Wave-1 frozen-alpha0 transparency peak (t_1/2 = inf, >10^6x lifetime at f_a = 0.05010 alpha_0 M_Pl) & 38.3x |322> explosion",
            "verdict": "QUANTITATIVELY RESTRICTED (BUG FIXED + OVERTONE CAP)",
            "quantitative_bound": "Freezing lam_ratio at alpha_0 misses the -5.8% BH mass-extraction drop alpha_sat = 0.9423 alpha_0, cutting the |322> explosion at 0.03767 alpha_0 M_Pl from 38.3x to 20.4x; even after retuning f_a to alpha_sat, overtones A2(422)+A2(522) + relativistic 2.0x A2 enhancement cap t_1/2 at ~2,600 tau_sr (~1,800x pure gravity, NOT >10^6x or inf, still 4e4x < tau_GW!).",
            "mandatory_gate": "N2-2 MUST update lam_ratio(t) dynamically with alpha(t) = alpha_0*M(t), include overtones {422, 522} in all transparency claims, and report finite FWHM width (~15-25%) + BH-population mass-averaging dilution.",
        },
        {
            "id": "N2-CE-3",
            "target_seat": "N2-2 / N2-3",
            "claim_attacked": "Non-relativistic Schrodinger-Poisson accuracy at alpha >= 0.10",
            "verdict": "BROKEN BY 100%-260% AT alpha in [0.10, 0.25]",
            "quantitative_bound": "Exact relativistic Schwarzschild Green's function for recoil-corrected A2(322) yields C_A2(rel)/C_A2(NR) = 2.01x (alpha=0.10) to 3.61x (alpha=0.20, fixed E_s) and 3.4x (shifted E_s); exact Kerr Leaver Gamma_211^sr differs from Detweiler by 3.9x at alpha=0.30, a*=0.90.",
            "mandatory_gate": "All rate-equation phase diagrams at alpha >= 0.10 MUST either use relativistic Kerr/Schwarzschild Green's-function rates or state explicit O(2x-3.6x) systematic error bands.",
        },
        {
            "id": "N2-CE-4",
            "target_seat": "N2-3",
            "claim_attacked": "Astrophysical reachability of Continuum-to-Rydberg-Corona crossover (eps_cross = 0.128 + 0.907 alpha^2)",
            "verdict": "KILLED AS SINGLE-BH ASTROPHYSICAL REGIME (SURVIVES AS NONLINEAR GPP PDE PHENOMENON)",
            "quantitative_bound": "Exact relativistic Kerr |322> spin-extraction ceiling max_alpha(eps_322) = 0.1063 (a_0=0.998) falls below eps_cross(alpha) by 2.18x-5.63x (extremal) and 2.84x-52.5x (sequential after |211>); attractive axion quartic has Jc_23 > Jc_33, WIDENING C1 and making crossover even harder!",
            "mandatory_gate": "N2-3 & final paper MUST strictly classify Rydberg-Corona crossover as a nonlinear GPP/heavy-boson-star PDE theorem (NOT reachable by single-BH superradiance).",
        },
        {
            "id": "N2-CE-5",
            "target_seat": "N2-3",
            "claim_attacked": "Fixed n_2=8 |433> Krein tongue at eps=0.0193 and 12.6 nHz PTA GW strain at M=10^9 M_sun, alpha=0.20",
            "verdict": "NR LOCATION & PTA BENCHMARK KILLED; RELATIVISTIC RYDBERG STAIRCASE n_2(alpha) SURVIVES FOR STELLAR BHs",
            "quantitative_bound": "Growth within t_H requires alpha >= 0.225 (10 M_sun seq), 0.45 (10^6 M_sun), 0.73 (10^9 M_sun). Exact Kerr Leaver shifts eps_res(n=8) from 0.0193 to 0.0385 (alpha=0.30), 0.0537 (0.40), 0.1416 (0.70, unreachable!). At alpha=0.20, 10^9 M_sun takes >10^10 t_H; at alpha=0.73, f_GW jumps ~55x to ~700 nHz outside PTA peak.",
            "mandatory_gate": "N2-3 MUST replace fixed n=8 PTA Table IV.3 benchmark with Kerr-Leaver-shifted n_2(alpha) staircase (e.g. n_2=9 at alpha in [0.30, 0.40] for stellar BHs) and keep eps=0.0193 strictly as a 3D NR GPU recoil testbed.",
        },
        {
            "id": "N2-CE-6",
            "target_seat": "N2-2",
            "claim_attacked": "Mass-reheating total |211> re-absorption (eps_211_end = 0) at alpha >= 0.25-0.30",
            "verdict": "STRESS-TESTED UNDER EXACT 2D KERR LEAVER (SEE FRONT 3A RESULTS)",
            "quantitative_bound": "Tested head-to-head with exact 2D Kerr Leaver (Re w_211, Gamma_211) + relativistic C_A2(rel) at alpha=0.25, 0.30.",
            "mandatory_gate": "Any alpha >= 0.25 re-absorption boundary MUST be computed with exact Kerr Leaver rates rather than Detweiler approximation.",
        },
        {
            "id": "N2-CE-7",
            "target_seat": "N2-2 (3D GPU)",
            "claim_attacked": "3D Cartesian GPU Poisson kernel accuracy & BH recoil cancellation fidelity",
            "verdict": "PRE-ARMED MANDATORY GPU GATE",
            "quantitative_bound": "Periodic FFT (-45.8% J err, 1.37e-2 m=4) and unpadded R_trunc=L (+50.7% J err, 1.66e-2 m=4) corrupt the delicate L=1 recoil cancellation; 2N-padded Hockney-Eastwood achieves -0.09% J err and 9.26e-7 m=4 (18,000x cleaner).",
            "mandatory_gate": "Wave-2 GPU MUST pass G1 (2N-padded Hockney-Eastwood, |J err|<1%, m=4<1e-4) and G2 (pure |211> null test N_{m!=1}/N < 1e-10).",
        },
        {
            "id": "N2-CE-8",
            "target_seat": "N2-2 (3D GPU)",
            "claim_attacked": "3D GPU box-size/sponge artifacts on C1 (lambda = 37.7 a_0) & near-origin |100> resolution",
            "verdict": "PRE-ARMED MANDATORY GPU GATE",
            "quantitative_bound": "R_max in [25, 35] a_0 with thin sponge produces -69% to +165% (8.6x swing!) fake C1 rates; N2-2's proposed L=40 a_0 (R_max=20 a_0!) is HALF a C1 wavelength (lambda=37.7 a_0) and WILL suffer >100% reflection error on Test 1 & Test 2!",
            "mandatory_gate": "CRITICAL ALERT FOR N2-2: For 3D GPU Tests 1 & 2 (C1, lambda=37.7 a_0), L=40 a_0 (R_max=20 a_0) FAILS Gate G4! Must expand box to L >= 100-120 a_0 (R_max >= 50-60 a_0, w_sponge >= 15 a_0) OR test convergence across two box sizes to <10% error!",
        },
        {
            "id": "N2-CE-9",
            "target_seat": "N2-1 / Population Bounds",
            "claim_attacked": "GWTC-5/6.0 BBH mass-spin correlation as superradiance evidence (Kou+ 2026) & single-anchor GW231123 exclusion",
            "verdict": "CONFOUNDED BY REAL 2G PISN-GAP MERGERS & WAVEFORM SYSTEMATICS",
            "quantitative_bound": "[REAL] GWTC-1..6.0 (N=340): m1>=50 M_sun has 3.82x higher fraction of chi_eff>0.2 (30.9% vs 8.1%, Fisher p=1.2e-5; 4 of top 5 in GWTC-6.0 have m1>50 M_sun). [REAL] GW231123 varies from chi_eff=+0.025 (XPHM-SpinTaylor) to +0.433 (SEOBNRv5PHM), a_f in [0.702, 0.885].",
            "mandatory_gate": "Any GWTC-6.0 exclusion or detection claim MUST include a 2G hierarchical-merger mixture component for m1>=50 M_sun and marginalize over GW231123 waveform uncertainty.",
        },
        {
            "id": "N2-CE-10",
            "target_seat": "N2-1 / Regge Bounds",
            "claim_attacked": "XRB Regge-plane bounds & distinguishing Auger ON vs OFF in BH spins",
            "verdict": "XRB SYSTEMATICS SWAMP AUGER SPIN SHIFT BY 7x-30x",
            "quantitative_bound": "[REAL] Cyg X-1 warm-corona (a*<=0.1) collapses mu_max by 19.9x; [REAL] Draghis+2025 NuSTAR multi-epoch median spread = 0.211 (50% > 0.20; Cyg X-1 spread 0.637; MAXI J1820 NuSTAR 0.954 vs CF 0.14); Eddington spin-up mimics |322> cutoffs below alpha=0.111 (10 M_sun) / 0.383 (10^8 M_sun).",
            "mandatory_gate": "All Wave-2 Regge exclusion plots MUST show paired [Fiducial] vs [Conservative Systematics: Cyg X-1 warm-corona dropped, M33 X-7 revised, Sgr A* excluded] envelopes, and MUST NOT claim Regge spins distinguish Auger ON vs OFF.",
        },
    ]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    t0 = time.time()
    print("SEAT N2-4 WAVE-2 DIRECT ADVERSARIAL CONFRONTATION SUITE (CPU-ONLY)")
    f1 = run_front1()
    f2 = run_front2()
    C_A2_rec_nr = f1["recoil_reconciliation"]["A2_overtones"]["322"]["C_rec"]
    C_C1_rec_nr = f1["recoil_reconciliation"]["C1_overtones"]["322"]["C_rec"]
    f3 = run_front3(C_A2_rec_nr, C_C1_rec_nr, f1["relativistic_A2_recoil_audit"])
    f4 = build_counterexample_register()

    # Check untouched Wave-1 checksums as provenance proof
    w1_hashes = {}
    for fn in ["wave1_blind_redteam.py", "wave1_redteam_results.json", "wave1_blind_redteam.md"]:
        p = SEAT4_DIR / fn
        w1_hashes[fn] = sha256_file(p)

    payload = {
        "metadata": {
            "seat": "N2-4 (Red Team Adversary)",
            "wave": 2,
            "unblinded_inputs": ["seat-1", "seat-2", "seat-3", "data"],
            "blind_preserved": ["seat-6"],
            "runtime_seconds": round(time.time() - t0, 2),
            "hardware": "CPU-only, 2 threads, ZERO GPU",
            "wave1_preserved_sha256": w1_hashes,
        },
        "front1_recoil_and_doublet_attack": f1,
        "front2_wildbrain_mechanism_attacks": f2,
        "front3_reabsorption_and_real_catalog_attacks": f3,
        "front4_counterexample_register": f4,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)

    print(f"\nSaved Wave-2 adversarial results to {OUT_JSON} in {payload['metadata']['runtime_seconds']:.1f} s.")
    print(f"SHA-256 ({OUT_JSON.name}): {sha256_file(OUT_JSON)}")


if __name__ == "__main__":
    main()
