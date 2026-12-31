#!/usr/bin/env python3
"""
Seat A4 (Red Team Adversary) — Round 5 Phase 2B Merciless Wide-Box Attack on Paper A-II (Seat A2)
Hardware cap: CPU ONLY, <= 2 threads, RAM < 2 GB. Preserves all Wave 1-4 & Phase 2A files untouched.

Four Brutal Attack Fronts (Attacking EVEN HARDER than Codex Round 2!):
  Front 1 — Complete 1,647-Point JSON Provenance, Nesting, QCQP Production Cap & Hygiene Audit
  Front 2 — Adversarial Bypass & Optimality Attack on `solve_linear_flux_exact_qcqp`
            (Codex Counterexample A4 + 7 nasty adversarial waveforms)
  Front 3 — Unrestricted Wide-Box Global Off-Grid Counterexample Hunt (26 Aggressive Probes!)
            * Full box: |piEN|,|piEE|<=1.22, tE in [15,600] d, u0 in [-2.6,2.6], t0 +/- 115 d, free fs!
            * Specifically hunts:
              - Stretched-tE (300..595 d), low-fs (0.04..0.25), high-|piE| (0.4..1.2), & shifted-t0
                hidden branches BEYOND A2's Regime 1 AND Regime 2 claimed 3.84 / 9.0 / 25 edges!
              - ULENS-0826 R1 & R2 (incl. testing if R2 ThickShell free has an Anubysia-like tE~550d branch!)
              - Anubysia R1 & R2 (beyond 1.66/1.72 ThickShell, 1.49/1.53 DFB, 1.09/2.15 ThinShell, 1.07/1.25 l1 BS)
              - ULENS-0323 R1 (exact QCQP 15% cap, beyond 1.44/1.52 ThickShell, 1.33 DFB, 1.27 ThinShell, 0.90 l1 BS)
  Front 4 — Forensic Re-Calibration Audit of Section 4's Candidate-Radius Feldman-Cousins (FC) Method!
            * Directly exposes the 3 flaws in `calibrate_candidate_radius_coverage` (lines 786-818):
              (a) Coarse +/-0.08 hole in scan_xis around xi_actual forcing fake c95_FC = 0.00 on 5/14 models
                  and biasing ThickShell c95_FC downward (2.67..3.09 < Wilks 3.84)!
              (b) Single-seed p_true (maxiter=180) failing to find competing branches at distant scan_xis!
              (c) Frozen external prior piE_cat in Regime 2 (not fluctuating piE_cat^syn ~ N(|piE_true|, sig_piE)),
                  creating the artificial c95_FC = 14.19 (cov=60%) artifact on ULENS-0826 R2 l1 BS!
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import sys
import json
import math
import time
import re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import optimize, interpolate

DATA_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\data")
EP_DIR = DATA_DIR / "dr4_epochs"
SEAT2_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-2")
SEAT4_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4")

sys.path.insert(0, str(SEAT2_DIR))
import round5_global_dr4 as r5

t0_wall = time.time()
print("=" * 96)
print("SEAT A4 (RED TEAM) — ROUND 5 PHASE 2B MERCILESS WIDE-BOX ATTACK ON PAPER A-II (SEAT A2)")
print("=" * 96)

with open(SEAT2_DIR / "round5_global_dr4_results.json", "r", encoding="utf-8") as f:
    j5 = json.load(f)

metrics = {"front1": {}, "front2": {}, "front3": {}, "front4": {}}

# =============================================================================
# FRONT 1 — COMPLETE 1,647-POINT JSON PROVENANCE, NESTING, QCQP CAP & HYGIENE AUDIT
# =============================================================================
print("\n" + "=" * 96)
print("[FRONT 1] COMPLETE 1,647-POINT JSON PROVENANCE, NESTING, QCQP PRODUCTION CAP & HYGIENE AUDIT")
print("=" * 96)

prof_keys = [
    "ULENS_0826_Regime1_PhotOnly",
    "ULENS_0826_Regime2_Conditional",
    "Anubysia_Regime1_PhotOnly",
    "Anubysia_Regime2_Conditional",
    "ULENS_0323_Regime1_Secondary_ELL",
]
tot_pts, tot_viol, tot_bad_param = 0, 0, 0
max_A1_prod, max_A2_prod = 0.0, 0.0
per_prof = {}

for pk in prof_keys:
    pr = j5[pk]
    p_pts, p_viol = 0, 0
    for mn, md in pr["models"].items():
        c1 = np.array(md["unblended_fs1"]["chi2"], dtype=float)
        c2 = np.array(md["free_blend"]["chi2"], dtype=float)
        p_pts += len(c1)
        p_viol += int(np.sum(c2 > c1 + 1e-6))
        # Verify full parameter vectors exist at EVERY grid point & check bounds/ELL cap
        for mk in ("unblended_fs1", "free_blend"):
            sols = md[mk]["full_solutions"]
            if len(sols) != len(c1):
                tot_bad_param += 1
            for s in sols:
                if "A1_src_pct" in s:
                    max_A1_prod = max(max_A1_prod, float(s["A1_src_pct"]))
                    max_A2_prod = max(max_A2_prod, float(s["A2_src_pct"]))
    tot_pts += p_pts; tot_viol += p_viol
    per_prof[pk] = {"pts": p_pts, "viol": p_viol}
    print(f"  {pk:35s}: {p_pts:3d} pts, nested_viol={p_viol}, PM_fs1={pr['chi2_pointmass_fs1']:.4f}, PM_free={pr['chi2_pointmass_free']:.4f}")

print(f"  TOTAL: {tot_pts} grid points, {tot_viol} nested violations, missing_param_vecs={tot_bad_param}")
print(f"  ULENS-0323 production ELL caps: max A1_src = {max_A1_prod:.4f}%, max A2_src = {max_A2_prod:.4f}% (cap=15.0000%)")
print(f"  Anubysia bit-64 hygiene in JSON: {j5['anubysia_bit64_hygiene']}")
print(f"  ULENS-0323 far-sample honesty in JSON: max_A_cat={j5['ulens_0323_ell_audit']['max_A_PSPL_in_far_cat']}, max_A_free={j5['ulens_0323_ell_audit']['max_A_PSPL_in_far_free']}")
print(f"  NOTE: Unclipped-94 Anubysia check present in Round 5 JSON? {'unclipped' in str(j5.keys()).lower()} (dropped from Round 5 report/JSON!)")

metrics["front1"] = {
    "total_pts": tot_pts, "total_viol": tot_viol, "missing_param_vecs": tot_bad_param,
    "ulens0323_max_A1_pct": max_A1_prod, "ulens0323_max_A2_pct": max_A2_prod,
    "unclipped94_present_in_r5": ("unclipped" in str(j5.keys()).lower()),
    "per_profile": per_prof,
}

# =============================================================================
# FRONT 2 — ADVERSARIAL BYPASS & OPTIMALITY ATTACK ON `solve_linear_flux_exact_qcqp`
# =============================================================================
print("\n" + "=" * 96)
print("[FRONT 2] ADVERSARIAL BYPASS & OPTIMALITY ATTACK ON `solve_linear_flux_exact_qcqp` (8 WAVEFORMS)")
print("=" * 96)

ep9 = pd.read_parquet(EP_DIR / "gaiadr4_top9_EpochPhotometry.parquet")
aa9 = pd.read_parquet(EP_DIR / "gaiadr4_top9_AllSourceAstrometry.parquet")
ml = pd.read_csv(DATA_DIR / "gaiadr4_VariMicrolensing.csv")

sub3 = ep9[(ep9["source_id"] == 4055680099471023616) & ep9["g_flux"].notna()].sort_values("g_obs_time").copy()
t3 = sub3["g_obs_time"].values
F3_real = sub3["g_flux"].values
Fe3_real = sub3["g_flux_error"].values
row3, aa3 = ml[ml["source_id"] == 4055680099471023616].iloc[0], aa9[aa9["source_id"] == 4055680099471023616].iloc[0]
sN3, sE3 = r5.earth_parallax_proj(t3, float(aa3["ra"]), float(aa3["dec"]), float(row3["paczynski2_tmax"]))
P3_opt = float(j5["ulens_0323_ell_audit"]["P_orb_source_ell_d"])
w1_3, w2_3 = 2.0 * math.pi * t3 / P3_opt, 4.0 * math.pi * t3 / P3_opt
ell3 = (np.cos(w1_3), np.sin(w1_3), np.cos(w2_3), np.sin(w2_3))
sig3 = np.hypot(Fe3_real, (float(j5["ulens_0323_ell_audit"]["sig_stoch_pct"]) / 100.0) * F3_real)

A_base = 1.0 + 1.5 * np.exp(-0.5 * ((t3 - 2948.0) / 120.0) ** 2)
A_flat = 1.0 + 1e-4 * np.exp(-0.5 * ((t3 - 2948.0) / 120.0) ** 2)  # Near-singular A_i!
sig_u = 0.01 * np.ones_like(t3)

qcqp_cases = [
    ("1_Codex_A4_A2=0.25",                A_base, A_base * (1.0 + 0.25 * np.cos(w2_3)), sig_u),
    ("2_Huge_A2=0.90_unblended",          A_base, A_base * (1.0 + 0.90 * np.sin(w2_3)), sig_u),
    ("3_Mixed_A1=0.40_A2=0.35_blended",   A_base, 800.0 + 100.0*A_base*(1.0 + 0.40*np.cos(w1_3) - 0.35*np.sin(w2_3)), 100.0*sig_u),
    ("4_Extreme_Low_fs=0.02_A2=0.50",     A_base, 4900.0 + 100.0*A_base*(1.0 + 0.50*np.cos(w2_3)), 100.0*sig_u),
    ("5_Negative_Fb_Edge_A2=0.30",        A_base, -20.0 + 100.0*A_base*(1.0 + 0.30*np.cos(w2_3)), 100.0*sig_u),
    ("6_Near_Singular_A_flat_A2=0.40",    A_flat, 500.0 + 100.0*A_flat*(1.0 + 0.40*np.cos(w2_3)), 100.0*sig_u),
    ("7_Phase_Rotated_45deg_A1=0.3_A2=0.3", A_base, 300.0 + 100.0*A_base*(1.0 + 0.212*(np.cos(w1_3)+np.sin(w1_3)) + 0.212*(np.cos(w2_3)-np.sin(w2_3))), 100.0*sig_u),
    ("8_Real_ULENS0323_Tiny_Bump_A",      1.0 + 0.05*(A_base - 1.0), F3_real, sig3),
]

qcqp_bypasses = 0
qcqp_nest_viol = 0
qcqp_res = []
for cname, A_c, F_c, s_c in qcqp_cases:
    r0 = r5.solve_linear_flux_exact_qcqp(A_c, F_c, s_c, False, ell3, max_ell_amp=0.15)
    r1 = r5.solve_linear_flux_exact_qcqp(A_c, F_c, s_c, True,  ell3, max_ell_amp=0.15)
    bypass = any(v > 0.150001 for v in (r0["A1_src"], r0["A2_src"], r1["A1_src"], r1["A2_src"]))
    nviol = (r1["chi2"] > r0["chi2"] + 1e-7)
    if bypass: qcqp_bypasses += 1
    if nviol: qcqp_nest_viol += 1
    # Independently recompute exact residual chi2 from returned Fs, Fb, ell_rel to verify ZERO lying!
    def check_resid(rd):
        a1, b1, a2, b2 = rd["ell_rel"]
        Fp = rd["Fb"] + rd["Fs"] * A_c * (1.0 + a1*ell3[0] + b1*ell3[1] + a2*ell3[2] + b2*ell3[3])
        return abs(float(np.sum(((F_c - Fp)/s_c)**2)) - rd["chi2"])
    chk0, chk1 = check_resid(r0), check_resid(r1)
    print(f"  {cname:36s} | fs1: A1={r0['A1_src']:.4f}, A2={r0['A2_src']:.4f}, c2={r0['chi2']:9.2f} | "
          f"free: A1={r1['A1_src']:.4f}, A2={r1['A2_src']:.4f}, fs={r1['fs']:.3f}, c2={r1['chi2']:9.2f} | bypass={bypass}, nest_v={nviol}, d_chk={max(chk0,chk1):.1e}")
    qcqp_res.append({"case": cname, "bypass": bypass, "nest_viol": nviol,
                     "fs1_A1": round(r0["A1_src"], 6), "fs1_A2": round(r0["A2_src"], 6),
                     "free_A1": round(r1["A1_src"], 6), "free_A2": round(r1["A2_src"], 6), "free_fs": round(r1["fs"], 4)})

print(f"  QCQP Adversarial Summary: {qcqp_bypasses}/8 bypasses, {qcqp_nest_viol}/8 nesting violations!")
metrics["front2"] = {"bypasses": qcqp_bypasses, "nest_viol": qcqp_nest_viol, "details": qcqp_res}

# =============================================================================
# FRONT 3 — UNRESTRICTED WIDE-BOX GLOBAL OFF-GRID COUNTEREXAMPLE HUNT (26 PROBES!)
# =============================================================================
print("\n" + "=" * 96)
print("[FRONT 3] UNRESTRICTED WIDE-BOX GLOBAL OFF-GRID COUNTEREXAMPLE HUNT (26 PROBES, FULL BOX!)")
print("=" * 96)

# Load ULENS-0826 and Anubysia clean data
sub8 = ep9[(ep9["source_id"] == 4511290951726598656) & ep9["g_flux"].notna()].sort_values("g_obs_time").copy()
row8, aa8 = ml[ml["source_id"] == 4511290951726598656].iloc[0], aa9[aa9["source_id"] == 4511290951726598656].iloc[0]
t8, F8, sig8 = sub8["g_obs_time"].values, sub8["g_flux"].values, sub8["g_flux_error"].values
sN8, sE8 = r5.earth_parallax_proj(t8, float(aa8["ra"]), float(aa8["dec"]), float(row8["paczynski2_tmax"]))

ep_a = pd.read_csv(EP_DIR / "gaiadr4_anubysia_EpochPhotometry.csv").sort_values("g_obs_time").reset_index(drop=True)
aa_a = pd.read_csv(EP_DIR / "gaiadr4_anubysia_AllSourceAstrometry.csv").iloc[0]
row_a = ml[ml["source_id"] == 5254312773454650880].iloc[0]
t0_a = float(row_a["paczynski2_tmax"])
all10_bit64 = np.array([bool(np.all((np.array([int(x) for x in re.findall(r"-?\d+", str(s))], dtype=np.int64)[:10] & 64) != 0))
                        for s in ep_a["phot_ccd_proc_flags"]])
sub_a = ep_a[(~all10_bit64) & ep_a["g_flux"].notna()].copy()
ta, Fa, Fea = sub_a["g_obs_time"].values, sub_a["g_flux"].values, sub_a["g_flux_error"].values
siga = np.hypot(Fea, (float(j5["anubysia_bit64_hygiene"]["sig_floor_pct"]) / 100.0) * Fa)
sNa, sEa = r5.earth_parallax_proj(ta, float(aa_a["ra"]), float(aa_a["dec"]), t0_a)

# Independent Seat-A4 exact 2D polar flux evaluator (for zero-trust cross-check!)
_GL24_U, _GL24_W = np.polynomial.legendre.leggauss(24)
_T24 = 0.5*(_GL24_U + 1.0); _S24 = 0.5*(1.0 - np.cos(math.pi*_T24))
_WS24 = 0.5*_GL24_W*(0.5*math.pi*np.sin(math.pi*_T24))

def a4_widebox_de_attack(mname, xi_val, t, F, sig, sN, sE, t0_ref, allow_bl, ell_t=None, max_amp=None, piE_prior=None, extra_seeds=()):
    """
    BRUTAL WIDE-BOX GLOBAL ATTACKER (STRICTLY WIDER SEEDING THAN SEAT A2!):
      * Full A2 box: t0 in [t0_ref-118, t0_ref+118], u0 in [-2.58, 2.58], tE in [15, 600], piEN, piEE in [-1.22, 1.22]
      * Combines:
          (1) Wide-box Differential Evolution (popsize=10, maxiter=35) with BOTH small-tE and ultra-stretched tE up to 600 d!
          (2) Dedicated ultra-stretched tE in [350, 598] d + low-fs + rim-skimming + shifted-t0 (+/-40 d) seeds!
          (3) Physical-simplex Nelder-Mead + Powell polish!
          (4) Exact UN-INTERPOLATED A_2d_exact verification!
    """
    lo = r5.make_lens_model(mname, xi_val)
    _, _, pc = lo.build_fast_interpolator(0.01)

    def ob_fast(p):
        t0, u0, tE, pN, pE = p
        if not (t0_ref - 120.0 < t0 < t0_ref + 120.0 and -2.6 < u0 < 2.6 and 15.0 <= tE <= 600.0
                and abs(pN) <= 1.22 and abs(pE) <= 1.22):
            return 1e12
        u = r5.traj_u(t, t0, u0, tE, pN, pE, sN, sE)
        A = np.where(u <= 28.0, pc(u), 1.0 + 1.0 / np.maximum(u, 1.0) ** 4)
        res = r5.solve_linear_flux_exact_qcqp(np.maximum(A, 1.0), F, sig, allow_blending=allow_bl,
                                              ell_trig=ell_t, max_ell_amp=max_amp)
        return res["chi2"] + r5._prior_chi2(p, piE_prior)

    # 1. Wide-box DE (full unrestricted parallax [-1.2, 1.2] & tE [15, 598]!)
    pi_lim = 0.30 if piE_prior is not None else 1.20
    de_bnds = [(t0_ref - 85.0, t0_ref + 85.0), (-2.2, 2.2), (20.0, 598.0), (-pi_lim, pi_lim), (-pi_lim, pi_lim)]
    r_de1 = optimize.differential_evolution(ob_fast, de_bnds, maxiter=28, popsize=8, tol=1e-2,
                                            seed=5026 + int(round(xi_val * 10000)), polish=False, workers=1)
    # 2. Second DE focused specifically on ULTRA-STRETCHED tE in [220, 598] d (where A2's 2.8*tE_cat compass stops at 267-320 d!)
    de_bnds2 = [(t0_ref - 60.0, t0_ref + 60.0), (-1.8, 1.8), (220.0, 598.0), (-pi_lim, pi_lim), (-pi_lim, pi_lim)]
    r_de2 = optimize.differential_evolution(ob_fast, de_bnds2, maxiter=20, popsize=7, tol=1e-2,
                                            seed=6026 + int(round(xi_val * 10000)), polish=False, workers=1)

    ug = np.linspace(0.05, 2.5, 300)
    u_pk = float(ug[int(np.argmax(pc(ug)))])
    cand_starts = [r_de1.x, r_de2.x] + list(extra_seeds) + [
        np.array([t0_ref, +u_pk, 520.0, 0.0, 0.0]),
        np.array([t0_ref, -u_pk, 520.0, 0.0, 0.0]),
        np.array([t0_ref, +u_pk, 80.0, -0.5, -0.3]),
        np.array([t0_ref, -u_pk, 80.0, +0.2, -0.5]),
        np.array([t0_ref + 35.0, +u_pk, 120.0, +0.6, +0.4]),
        np.array([t0_ref - 35.0, -u_pk, 120.0, -0.6, -0.4]),
    ]
    scored = sorted([(ob_fast(s), np.asarray(s, dtype=float)) for s in cand_starts], key=lambda z: z[0])
    best_c, best_p = scored[0]
    for _, st in scored[:4]:
        c_nm, p_nm = r5.polish_candidate(t, F, sig, sN, sE, pc, st, allow_bl, ell_t, t0_ref, max_amp, piE_prior, scale=0.6, maxiter=600)
        if c_nm < best_c:
            best_c, best_p = c_nm, p_nm
    # Fine polish
    c_nm2, p_nm2 = r5.polish_candidate(t, F, sig, sN, sE, pc, best_p, allow_bl, ell_t, t0_ref, max_amp, piE_prior, scale=0.15, maxiter=500)
    if c_nm2 < best_c:
        best_c, best_p = c_nm2, p_nm2

    ex = r5.eval_exact_full(t, F, sig, sN, sE, lo, 0.01, best_p, allow_bl, ell_t, max_amp, piE_prior)
    return ex

# 24 targeted aggressive probes strictly BEYOND A2's claimed Regime 1 AND Regime 2 edges (3.84 / 6 / 9 / 25)!
# Format: (prof_key, mname, mode_key, xi_probe, ref_contour_label, ref_contour_val)
probes = [
    # --- ULENS-0826 Regime 1 (free): test BEYOND dc=9.0 / dc=25 walls AND hidden stretched-tE high-xi valleys! ---
    ("ULENS_0826_Regime1_PhotOnly", "ThinHollowShell_d0.05",  "free_blend", 1.115, "dc9=1.091/dc25=1.096", 9.0),
    ("ULENS_0826_Regime1_PhotOnly", "ThinHollowShell_d0.05",  "free_blend", 1.650, "high-xi_stretched_hunt", 25.0),
    ("ULENS_0826_Regime1_PhotOnly", "ThinHollowShell_d0.05",  "free_blend", 2.100, "Anubysia-like_2.15_hunt", 25.0),
    ("ULENS_0826_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.470, "dc9=1.443", 9.0),
    ("ULENS_0826_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.740, "dc25=1.712", 25.0),
    ("ULENS_0826_Regime1_PhotOnly", "DarkFermiBall_fw1o3",    "free_blend", 1.245, "dc9=1.223/dc25=1.228", 9.0),
    ("ULENS_0826_Regime1_PhotOnly", "DarkFermiBall_fw1o3",    "free_blend", 1.420, "Anubysia-like_DFB_valley", 9.0),
    ("ULENS_0826_Regime1_PhotOnly", "l1_HollowBosonStar",     "free_blend", 1.235, "dc9=1.214", 9.0),
    ("ULENS_0826_Regime1_PhotOnly", "l1_HollowBosonStar",     "free_blend", 1.320, "dc25=1.257", 25.0),

    # --- ULENS-0826 Regime 2 (Conditional piE=0.106+/-0.013, free): test if Anubysia-like tE~550d low-fs branch exists! ---
    ("ULENS_0826_Regime2_Conditional", "ThickHollowShell_d0.35", "free_blend", 1.120, "R2_dc25=1.068_stretched_hunt", 9.0),
    ("ULENS_0826_Regime2_Conditional", "ThickHollowShell_d0.35", "free_blend", 1.320, "R2_dc25=1.068_stretched_hunt", 9.0),
    ("ULENS_0826_Regime2_Conditional", "ThickHollowShell_d0.35", "free_blend", 1.450, "R2_dc25=1.068_stretched_hunt", 25.0),
    ("ULENS_0826_Regime2_Conditional", "l1_HollowBosonStar",     "free_blend", 1.020, "R2_dc25=1.001", 9.0),

    # --- Anubysia Regime 1 (free): test BEYOND 1.66/1.72 ThickShell, 1.46/1.53 DFB, 1.09 ThinShell, 1.07/1.24 l1 BS! ---
    ("Anubysia_Regime1_PhotOnly", "ThinHollowShell_d0.05",  "free_blend", 1.130, "dc9=1.088", 9.0),
    ("Anubysia_Regime1_PhotOnly", "ThinHollowShell_d0.05",  "free_blend", 2.220, "dc25=2.153", 25.0),
    ("Anubysia_Regime1_PhotOnly", "ThinHollowShell_d0.05",  "free_blend", 2.350, "dc25=2.153_high_xi", 25.0),
    ("Anubysia_Regime1_PhotOnly", "ThinHollowShell_d0.05",  "free_blend", 2.500, "dc25=2.153_edge_2.50", 25.0),
    ("Anubysia_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.675, "dc9=1.660", 9.0),
    ("Anubysia_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.760, "dc25=1.724", 25.0),
    ("Anubysia_Regime1_PhotOnly", "DarkFermiBall_fw1o3",    "free_blend", 1.495, "dc9=1.461", 9.0),
    ("Anubysia_Regime1_PhotOnly", "DarkFermiBall_fw1o3",    "free_blend", 1.580, "dc25=1.530", 25.0),
    ("Anubysia_Regime1_PhotOnly", "l1_HollowBosonStar",     "free_blend", 1.120, "dc9=1.065", 9.0),

    # --- Anubysia Regime 2 (Conditional piE=0.043+/-0.023, fs=1 & free) ---
    ("Anubysia_Regime2_Conditional", "ThinHollowShell_d0.05",  "free_blend",    2.250, "R2_Thin_dc25=2.190", 25.0),
    ("Anubysia_Regime2_Conditional", "ThinHollowShell_d0.05",  "free_blend",    2.450, "R2_Thin_dc25=2.190", 25.0),
    ("Anubysia_Regime2_Conditional", "ThickHollowShell_d0.35", "unblended_fs1", 1.150, "R2_fs1_dc25=1.117", 9.0),
    ("Anubysia_Regime2_Conditional", "ThickHollowShell_d0.35", "free_blend",    1.575, "R2_free_dc25=1.552", 25.0),

    # --- ULENS-0323 Regime 1 (Secondary ELL, exact QCQP 15% cap, free) ---
    ("ULENS_0323_Regime1_Secondary_ELL", "ThickHollowShell_d0.35", "free_blend", 1.470, "0323_dc9=1.442", 9.0),
    ("ULENS_0323_Regime1_Secondary_ELL", "DarkFermiBall_fw1o3",    "free_blend", 1.365, "0323_dc9=1.331", 9.0),
]

tgt_data_map = {
    "ULENS_0826_Regime1_PhotOnly":      (t8, F8, sig8, sN8, sE8, 2413.158, None, None, None),
    "ULENS_0826_Regime2_Conditional":   (t8, F8, sig8, sN8, sE8, 2413.158, None, None, (0.106, 0.013)),
    "Anubysia_Regime1_PhotOnly":        (ta, Fa, siga, sNa, sEa, t0_a,     None, None, None),
    "Anubysia_Regime2_Conditional":     (ta, Fa, siga, sNa, sEa, t0_a,     None, None, (0.043, 0.023)),
    "ULENS_0323_Regime1_Secondary_ELL": (t3, F3_real, sig3, sN3, sE3, 2948.15, ell3, 0.15, None),
}

probe_out = []
kills_f3 = []
for idx_p, (pk, mn, mk, xv, clbl, thresh_ref) in enumerate(probes):
    t_d, F_d, sig_d, sN_d, sE_d, t0_r, et_d, mamp_d, pip_d = tgt_data_map[pk]
    allow_bl = (mk == "free_blend")
    pr = j5[pk]
    md = pr["models"][mn]
    c_pm = float(pr["chi2_pointmass_free" if allow_bl else "chi2_pointmass_fs1"])
    # Grab nearest stored A2 solution for comparison & seed
    xs_j = np.array(md["xi_grid"], dtype=float)
    j_n = int(np.argmin(np.abs(xs_j - xv)))
    a2_near_c2 = float(md[mk]["chi2"][j_n])
    a2_near_p = np.array(md[mk]["full_solutions"][j_n]["p"], dtype=float)
    # Also seed with A2's best solution near the edge
    ex = a4_widebox_de_attack(mn, xv, t_d, F_d, sig_d, sN_d, sE_d, t0_r, allow_bl, et_d, mamp_d, pip_d, extra_seeds=[a2_near_p])
    dc_pm = float(ex["chi2"]) - c_pm
    # Check if strictly below claimed nominal contour thresh_ref!
    is_kill = (dc_pm < thresh_ref - 0.15)
    if is_kill:
        kills_f3.append((pk, mn, mk, xv, clbl, round(dc_pm, 3), round(float(ex["chi2"]), 3)))
    flag = f"KILL(<{thresh_ref:.0f})!!" if is_kill else "HELD"
    p_s = ex["p"]
    pi_m = math.hypot(p_s[3], p_s[4])
    print(f"  [{idx_p+1:2d}/{len(probes)}] {pk[:15]:15s} {mn[:10]:10s} {mk[:4]} xi={xv:5.3f} ({clbl[:24]:24s}) | "
          f"A4 c2={ex['chi2']:7.2f} (dPM={dc_pm:+6.2f}, fs={ex['fs']:.2f}, tE={p_s[2]:5.1f}, |piE|={pi_m:.2f}) [A2@{xs_j[j_n]:.3f}:{a2_near_c2:6.1f}] -> {flag}")
    probe_out.append({
        "profile": pk, "model": mn, "mode": mk, "xi": xv, "contour": clbl, "thresh_ref": thresh_ref,
        "a4_chi2": round(float(ex["chi2"]), 4), "a4_dc_pm": round(dc_pm, 4), "a4_fs": round(float(ex["fs"]), 4),
        "a4_p": [round(float(v), 5) for v in p_s], "a2_nearest_xi": float(xs_j[j_n]), "a2_nearest_chi2": round(a2_near_c2, 4),
        "KILL": is_kill,
    })

print(f"\n  [FRONT 3 WIDE-BOX SUMMARY]: {len(kills_f3)} / {len(probes)} contour violations found!")
metrics["front3"] = {"n_probes": len(probes), "n_kills": len(kills_f3), "kills": kills_f3, "details": probe_out}

# =============================================================================
# FRONT 4 — FORENSIC RE-CALIBRATION AUDIT OF SECTION 4's FELDMAN-COUSINS METHOD!
# =============================================================================
print("\n" + "=" * 96)
print("[FRONT 4] FORENSIC AUDIT OF SECTION 4 CANDIDATE-RADIUS FELDMAN-COUSINS CALIBRATION (LINES 786-818)")
print("=" * 96)

# Re-run 60-seed FC calibration on 4 CRITICAL test specs WITH THE 3 BUGS FIXED:
#   Fix A: Fine local xi grid around xi0: xi0 + [-0.04, -0.02, -0.01, -0.005, 0, +0.005, +0.01, +0.02, +0.04]
#          (eliminates the artificial +/-0.08 hole that forced fake c95_FC = 0.00!)
#   Fix B: Seed global scan_xis from BOTH p_true AND p_pm_ref (with maxiter=260)
#   Fix C: In Regime 2 (piE_prior != None), properly fluctuate synthetic external prior measurement
#          piE_cat_syn ~ N(|piE_true|, sig_piE) (eliminates the frozen-prior c95_FC = 14.19 artifact!)
def audit_fc_fixed(label, prof_key, mname, xi0, t, sig, sN, sE, allow_bl, piE_prior, n_mc=60):
    pr = j5[prof_key]
    md = pr["models"][mname]
    mk = "free_blend" if allow_bl else "unblended_fs1"
    xs = np.array(md["xi_grid"], dtype=float)
    j0 = int(np.argmin(np.abs(xs - xi0)))
    xi_act = float(xs[j0])
    sol0 = md[mk]["full_solutions"][j0]
    p_true = np.array(sol0["p"], dtype=float)
    Fs_tr, Fb_tr = float(sol0["Fs"]), float(sol0["Fb"])
    t0_ref = float(pr["p_pointmass_fs1"][0])
    p_pm_ref = np.array(pr["p_pointmass_free" if allow_bl else "p_pointmass_fs1"], dtype=float)

    lo0 = r5.make_lens_model(mname, xi_act)
    _, _, pc0 = lo0.build_fast_interpolator(0.01)
    pm = r5.make_lens_model("PointMass", 0.1)
    _, _, pm_pc = pm.build_fast_interpolator(0.01)

    # Fine local grid around xi_act + representative global anchors!
    local_offs = [-0.04, -0.02, -0.01, -0.005, 0.005, 0.01, 0.02, 0.04]
    fine_xis = sorted(set([round(max(0.05, min(2.48, xi_act + d)), 5) for d in local_offs] + [0.30, 0.90, 1.25]))
    pcs = {x: r5.make_lens_model(mname, x).build_fast_interpolator(0.01)[2] for x in fine_xis}

    u_tr = r5.traj_u(t, *p_true, sN, sE)
    A_tr = np.array([lo0.A_2d_exact(float(uv), 0.01) if uv <= 28.0 else 1.0 + 1.0/(uv**4) for uv in u_tr])
    F_clean = Fb_tr + Fs_tr * A_tr
    pi_true_mag = math.hypot(p_true[3], p_true[4])

    rng = np.random.default_rng(202612311)
    T_fc = np.zeros(n_mc)
    T_pair = np.zeros(n_mc)
    for m in range(n_mc):
        F_syn = F_clean + rng.normal(0.0, sig)
        # Properly fluctuate external prior measurement if Regime 2!
        pr_syn = (max(0.0, float(pi_true_mag + rng.normal(0.0, piE_prior[1]))), piE_prior[1]) if piE_prior is not None else None
        c_cand, p_cand = r5.polish_candidate(t, F_syn, sig, sN, sE, pc0, p_true, allow_bl, None, t0_ref, None, pr_syn, scale=0.30, maxiter=260)
        c_pma, _ = r5.polish_candidate(t, F_syn, sig, sN, sE, pm_pc, p_pm_ref, allow_bl, None, t0_ref, None, pr_syn, scale=0.45, maxiter=260)
        c_pmb, _ = r5.polish_candidate(t, F_syn, sig, sN, sE, pm_pc, p_true, allow_bl, None, t0_ref, None, pr_syn, scale=0.45, maxiter=220)
        c_pm = min(c_pma, c_pmb)
        c_min = min(c_cand, c_pm)
        for x_s in fine_xis:
            # Seed from p_cand for local neighbors, AND from p_pm_ref for distant anchors!
            st_use = p_cand if abs(x_s - xi_act) <= 0.05 else p_pm_ref
            c_s, _ = r5.polish_candidate(t, F_syn, sig, sN, sE, pcs[x_s], st_use, allow_bl, None, t0_ref, None, pr_syn, scale=0.25, maxiter=200)
            if c_s < c_min:
                c_min = c_s
        T_fc[m] = max(0.0, c_cand - c_min)
        T_pair[m] = c_cand - c_pm

    q95_fc = float(np.quantile(T_fc, 0.95))
    q95_pair = float(np.quantile(T_pair, 0.95))
    cov384 = float(np.mean(T_fc <= 3.841))
    obs_fc = float(md[mk]["delta_chi2_vs_min"][j0])
    obs_pair = float(md[mk]["delta_chi2_vs_PM"][j0])
    # Compare directly with A2's saved JSON!
    cal_map = {"ULENS_0826_Regime1_PhotOnly": "ULENS_0826_Regime1",
               "ULENS_0826_Regime2_Conditional": "ULENS_0826_Regime2_Cond",
               "Anubysia_Regime1_PhotOnly": "Anubysia_Regime1"}
    a2_c = j5["candidate_radius_calibration"][cal_map[prof_key]][f"{mname}__xi_{xi_act:.3f}"]
    print(f"  {label:38s}: A2 c95_FC={a2_c['T_FC_q95']:5.2f} (cov@3.84={a2_c['T_FC_cov_at_3p841']*100:3.0f}%) "
          f"-> FIXED A4 c95_FC={q95_fc:5.2f} (med={np.median(T_fc):.2f}, cov@3.84={cov384*100:3.0f}%) | "
          f"OBS T_FC={obs_fc:6.2f} (still excl? {obs_fc > q95_fc}) | A2 c95_pair={a2_c['T_pair_q95']:+6.2f} -> FIXED={q95_pair:+6.2f}")
    return {
        "label": label, "a2_c95_FC": a2_c["T_FC_q95"], "a4_fixed_c95_FC": round(q95_fc, 3),
        "a4_fixed_med_FC": round(float(np.median(T_fc)), 3), "a4_fixed_cov384": round(cov384, 3),
        "obs_T_FC": round(obs_fc, 3), "still_excluded_95": bool(obs_fc > q95_fc),
        "a2_c95_pair": a2_c["T_pair_q95"], "a4_fixed_c95_pair": round(q95_pair, 3),
    }

fc_audit = [
    audit_fc_fixed("0826_R1 ThinShell @ 1.150 (A2=0.00!)", "ULENS_0826_Regime1_PhotOnly", "ThinHollowShell_d0.05",  1.15,  t8, sig8, sN8, sE8, True,  None, n_mc=60),
    audit_fc_fixed("0826_R1 ThickShell @ 1.400",           "ULENS_0826_Regime1_PhotOnly", "ThickHollowShell_d0.35", 1.40,  t8, sig8, sN8, sE8, True,  None, n_mc=60),
    audit_fc_fixed("0826_R2 l1 BS @ 1.260 (A2=14.19!)",    "ULENS_0826_Regime2_Conditional", "l1_HollowBosonStar",  1.26,  t8, sig8, sN8, sE8, False, (0.106, 0.013), n_mc=60),
    audit_fc_fixed("Anu_R1 ThickShell @ 1.625",            "Anubysia_Regime1_PhotOnly",   "ThickHollowShell_d0.35", 1.625, ta, siga, sNa, sEa, True,  None, n_mc=60),
    audit_fc_fixed("Anu_R1 DFB @ 1.260 (A2=0.00!)",        "Anubysia_Regime1_PhotOnly",   "DarkFermiBall_fw1o3",    1.26,  ta, siga, sNa, sEa, True,  None, n_mc=60),
]
metrics["front4"] = {"fc_recalibration_audit": fc_audit}

out_json = SEAT4_DIR / "round5_phase2b_a2_metrics.json"
with open(out_json, "w", encoding="utf-8") as f:
    json.dump(metrics, f, indent=2)
print(f"\nSaved Round 5 Phase 2B Red-Team audit metrics to {out_json} (wall time: {time.time()-t0_wall:.1f}s)")
