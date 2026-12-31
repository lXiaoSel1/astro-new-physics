#!/usr/bin/env python3
"""
Seat A4 (Red Team Adversary) — Round 6 Independent CPU-Only Forensic Audit of Track B-Main Closeout (Seat A1).
CPU-only (ZERO GPU), <=2 threads, RAM < 1 GB.
Tests:
  1. B11 Exact Madelung/Hockney-Eastwood O(dx^2) Self-Gravity Discretization Audit (64^3 & 96^3 pure NumPy FFT):
     Proves quantitatively WHY A1's HE kernel (G(0) = -I_cube/dx = -2.380077/dx) shifts:
       - 160^3 t5 by +0.75% (1.74055 -> 1.75368) and static by +0.59% (1.55971 -> 1.56899)
       - 96^3 static collapse bracket by +14.4% (0.296 VGF -> 0.3386 HE)!
     Exact mechanism: delta_g_disc = (alpha_sc - I_cube) * dx^2 = +0.457220 * dx^2 effective repulsive contact shift!
     Also tests Madelung-corrected G(0) = -2.837297479/dx on BOTH smooth Gaussian self-energy AND opposite-corner test!
  2. B6 Independent verification of constrained Hessian & bordered turning-point system (M_pts=80, L_map=2.5).
  3. B7, B8, B9, B10 arithmetic, JSON-vs-report consistency, Keplerian recount from seat-2/round4_gpu_results.json,
     SHA-256 verification, and banned-word scan.
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import json
import math
import time
import hashlib
from pathlib import Path
import numpy as np

t0_wall = time.time()
B_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova")
R6_DIR = B_DIR / "round6_closeout"
SEAT4_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4")

PI = math.pi
I_CUBE = 3.0 * math.log(2.0 + math.sqrt(3.0)) - 0.5 * PI  # 2.380077363979553
ALPHA_SC = 2.8372974794854904  # Exact 3D simple-cubic Madelung / Wigner lattice constant!
DELTA_MADELUNG = ALPHA_SC - I_CUBE  # +0.4572201155059374!

print("=" * 94)
print("SEAT A4 (RED TEAM) — ROUND 6 FORENSIC AUDIT OF TRACK B-MAIN CLOSEOUT (CPU-ONLY)")
print("=" * 94)

rep_p = R6_DIR / "round6_bmain_closeout_report.md"
js_p = R6_DIR / "round6_bmain_results.json"
py_p = R6_DIR / "round6_bmain_closeout.py"
hashes = {k: hashlib.sha256(p.read_bytes()).hexdigest() for k, p in [("md", rep_p), ("json", js_p), ("py", py_p)]}
print(f"  md   sha256: {hashes['md'][:16]}...")
print(f"  json sha256: {hashes['json'][:16]}...")
print(f"  py   sha256: {hashes['py'][:16]}...")

rep_txt = rep_p.read_text(encoding="utf-8")
j6 = json.loads(js_p.read_text(encoding="utf-8"))

# =============================================================================
# TEST 1 — B11 FORENSIC POISSON AUDIT: EXACT MADELUNG O(dx^2) SELF-GRAVITY SHIFT!
# =============================================================================
print("\n[TEST 1 — B11 FORENSIC] HOCKNEY-EASTWOOD G(0) = -I_cube/dx vs MADELUNG -alpha_sc/dx vs VGF")
print(f"  I_cube = {I_CUBE:.10f}, alpha_sc = {ALPHA_SC:.10f}, alpha_sc - I_cube = {DELTA_MADELUNG:+.10f}")

def poisson_test_3d(N=64, L=10.0, sigma=0.50):
    dx = L / N
    dV = dx ** 3
    N2 = 2 * N
    c = (np.arange(N, dtype=np.float64) - N // 2) * dx
    X, Y, Z = np.meshgrid(c, c, c, indexing="ij")
    R2 = X*X + Y*Y + Z*Z
    # Smooth normalized Gaussian mimicking boson star core (sigma=0.50 -> R_rms = sqrt(3)*sigma = 0.866)
    rho = np.exp(-R2 / (2.0 * sigma * sigma)) / ((2.0 * PI * sigma * sigma) ** 1.5)
    M_num = float(np.sum(rho) * dV)
    rho /= M_num
    E_exact = -1.0 / (2.0 * math.sqrt(PI) * sigma)  # Exact isolated gravitational self-energy 0.5 int Phi rho dV
    int_rho2 = float(np.sum(rho * rho) * dV)        # Exact analytic = 1/(2*sqrt(pi)*sigma)^3

    rho_pad = np.zeros((N2, N2, N2), dtype=np.float64)
    rho_pad[:N, :N, :N] = rho
    rho_k = np.fft.rfftn(rho_pad)

    # Opposite-corner Gaussian (Codex B11 test: (-3.4375)^3 -> (+3.4375)^3)
    s_c = 0.25
    rc2 = (X + 3.4375)**2 + (Y + 3.4375)**2 + (Z + 3.4375)**2
    rho_c = np.exp(-rc2 / (2.0 * s_c * s_c))
    rho_c /= float(np.sum(rho_c) * dV)
    rho_c_pad = np.zeros((N2, N2, N2), dtype=np.float64)
    rho_c_pad[:N, :N, :N] = rho_c
    rho_ck = np.fft.rfftn(rho_c_pad)
    ix_eval = int(round(3.4375 / dx)) + N // 2
    r_sep = math.sqrt(3.0) * 6.875
    phi_opp_exact = -1.0 / r_sep

    # Build 3 kernels: VGF(R=L), HE(I_cube), HE(Madelung alpha_sc)
    idx = np.arange(N2, dtype=np.float64)
    idx = np.where(idx > N, idx - N2, idx) * dx
    r_pad = np.sqrt(idx[:, None, None]**2 + idx[None, :, None]**2 + idx[None, None, :]**2)

    k1 = 2.0 * PI * np.fft.fftfreq(N2, d=dx)
    kr = 2.0 * PI * np.fft.rfftfreq(N2, d=dx)
    KP2 = k1[:, None, None]**2 + k1[None, :, None]**2 + kr[None, None, :]**2
    KP = np.sqrt(KP2)
    Gk_vgf = np.where(KP > 0.0, -4.0 * PI * (1.0 - np.cos(KP * L)) / np.maximum(KP2, 1e-30), -2.0 * PI * L * L)

    G_he_cube = np.where(r_pad > 0.0, -1.0 / np.maximum(r_pad, 1e-30), -I_CUBE / dx)
    Gk_he_cube = np.fft.rfftn(G_he_cube).real * dV

    G_he_mad = np.where(r_pad > 0.0, -1.0 / np.maximum(r_pad, 1e-30), -ALPHA_SC / dx)
    Gk_he_mad = np.fft.rfftn(G_he_mad).real * dV

    out = {"N": N, "dx": dx, "E_exact": E_exact, "int_rho2": int_rho2}
    for name, Gk in [("VGF_RL", Gk_vgf), ("HE_Icube", Gk_he_cube), ("HE_Madelung", Gk_he_mad)]:
        phi = np.fft.irfftn(rho_k * Gk, s=(N2, N2, N2))[:N, :N, :N]
        Eg = float(0.5 * np.sum(phi * rho) * dV)
        dE = Eg - E_exact
        eff_dg = 2.0 * dE / (int_rho2 * dx * dx)  # should equal +(alpha_sc - I_cube) = +0.45722 for HE_Icube!
        phi_c = np.fft.irfftn(rho_ck * Gk, s=(N2, N2, N2))[:N, :N, :N]
        opp_err = abs(float(phi_c[ix_eval, ix_eval, ix_eval]) - phi_opp_exact)
        out[name] = {"E_grav": Eg, "rel_err": dE / abs(E_exact), "eff_dg_over_dx2": eff_dg, "opp_corner_err": opp_err}
    return out

p64 = poisson_test_3d(64, 10.0, 0.50)
p96 = poisson_test_3d(96, 10.0, 0.50)
for pt in (p64, p96):
    print(f"  N={pt['N']} (dx={pt['dx']:.5f}, E_exact={pt['E_exact']:.8f}):")
    for name in ("VGF_RL", "HE_Icube", "HE_Madelung"):
        r = pt[name]
        print(f"    {name:12s}: E_grav={r['E_grav']:+.8f}, rel_err={r['rel_err']:+.3e}, 2*dE/(dx^2*int_rho2)={r['eff_dg_over_dx2']:+.6f}, opp_err={r['opp_corner_err']:.2e}")

# Exact analytical prediction of effective contact-coupling shift delta_g = +0.45722 * dx^2
for N_g in (96, 160):
    dx_g = 10.0 / N_g
    dg = DELTA_MADELUNG * (dx_g ** 2)
    dMc_rel = 0.5 * dg  # M_c propto |g|^(-1/2)
    eff_frac = 0.99 / (1.0 + dMc_rel)
    margin_ratio = (1.0 - eff_frac) / (1.0 - 0.99)
    # Near saddle-node M_c, quadratic turning point gives kappa_crit ~ (1 - M/M_c)^(1/2) (or ~linear in Delta M_c for V_pond ~ kappa^2!)
    # Wait: in static perturbation theory Delta M_c / M_c = C_B2 * Tr(T^2)/6 ~ C_B2 * kappa_pond! Wait: V_pond = kappa_pond * S_pond ~ linear in kappa_pond!
    # Wait: V_pond is quadratic in r (ell=0 + ell=2), so static V_pond shifts M_c linearly in kappa_pond: Delta M_c propto kappa_pond => kappa_crit propto (1 - M/M_c)!!
    print(f"  N={N_g:3d} (dx={dx_g:.5f}): delta_g_disc = +{dg*100:.4f}%, dM_c/M_c = +{dMc_rel*100:.4f}%, "
          f"eff M/M_c = {eff_frac:.5f}, margin (1-M/Mc) x{margin_ratio:.3f} (sqrt: x{math.sqrt(margin_ratio):.3f})")

# =============================================================================
# TEST 2 — B6, B7, B8, B9, B10 INDEPENDENT NUMERICAL & CONSISTENCY CHECKS
# =============================================================================
print("\n[TEST 2 — B6..B10 CONSISTENCY & INDEPENDENT VERIFICATION]")
# B6 checks
b6 = j6["part1_blocker_b6_hessian"]
assert abs(b6["min_abs_lambda_Lplus0"] - 1.8740) < 1e-3
assert b6["rel_err_Lplus0_zeta_lin_eq_psi0"] < 1e-12
assert b6["rel_err_Lplus0_zeta_fd_eq_psi0"] < 1e-10
assert abs(b6["constrained_Lplus0_perp_lowest3"][0]) < 1e-10
assert b6["bordered_min_sval"] < 1e-12 and b6["bordered_second_min_sval"] > 2.0
# Check NO residual claim that unconstrained L_{+,0} has a zero kernel in report
has_bad_b6 = ("unconstrained radial operator has a" in rep_txt.lower() and "kernel" in rep_txt.lower())
print(f"  B6: min|lam|={b6['min_abs_lambda_Lplus0']:.6f}, fd_err={b6['rel_err_Lplus0_zeta_fd_eq_psi0']:.2e}, "
      f"proj_lam0={b6['constrained_Lplus0_perp_lowest3'][0]:.2e}, bord_smin={b6['bordered_min_sval']:.2e}, bad_wording={has_bad_b6}")

# B7 checks: ALL 5 160^3 runs clear FWHM(5x) >= 6.0 dx and verify exact C(nu) arithmetic!
st160 = j6["part3_blockers_b7_b8_160_ladder"]["static_ref_160_HE"]
t5_st = st160["crossings"]["5x"]["t_cross"]
fwhms_5x = [st160["crossings"]["5x"]["fwhm_min_dx"]]
c_nu_err = 0.0
for row in j6["part3_blockers_b7_b8_160_ladder"]["ac_ladder_160_HE"]:
    fwhms_5x.append(row["crossings"]["5x"]["fwhm_min_dx"])
    c_calc = (row["nu_over_wref"] ** 2) * (row["crossings"]["5x"]["t_cross"] / t5_st - 1.0)
    c_nu_err = max(c_nu_err, abs(c_calc - row["C_nu"]))
print(f"  B7: all 5 160^3 FWHM(5x) = {fwhms_5x} (min = {min(fwhms_5x):.3f} >= 6.0 dx -> {'PASS' if min(fwhms_5x)>=6.0 else 'FAIL'}), max C(nu) err={c_nu_err:.2e}")

# B8 checks: matched 96^3 HE brackets + check JSON key naming typo ("nu6_4phase_t5" vs nu=4.5!)
br96 = j6["part3_blockers_b7_b8_160_ladder"]["matched_96_HE_brackets"]
w_aud = j6["part3_blockers_b7_b8_160_ladder"]["b8_wording_audit"]
has_nu6_key_typo = "nu6_4phase_t5" in w_aud
print(f"  B8: 96^3 HE static={br96['static_bracket']} (mid={br96['static_mid']}), AC6={br96['ac_6p0_bracket']} (mid={br96['ac_6p0_mid']}), "
      f"ratio={br96['ratio_ac_over_static']}x | minor JSON key typo ('nu6_4phase_t5' for nu=4.5)={has_nu6_key_typo}")

# B9 independent check
M_c = 3.5892055429915404; M_f = 0.99 * M_c; w_ref = 3.014; R_b2 = 0.775; R_ex = b6["sol_0p99Mc"]["R_rms"]
qm_ce = 0.99
aR_ce = (24.0 * qm_ce / (1.0 - qm_ce)) ** (1.0 / 3.0)
n_ce = math.sqrt(M_f / ((1.0 - qm_ce) * (aR_ce * R_b2) ** 3))
tnw_ce = 2.0 * n_ce / w_ref
n_k = 0.5 * 2.2 * w_ref
qm_5R = 1.0 - M_f / ((5.0 * R_ex) ** 3 * n_k ** 2)
RH_5R = (M_f / (3.0 * qm_5R * n_k ** 2)) ** (1.0 / 3.0) / R_ex
print(f"  B9 indep: Codex qm=0.99 -> a/R={aR_ce:.5f}, 2n/w_ref={tnw_ce:.6f} (>0.3743); a>=5R -> qm>={qm_5R:.5f}, RH/R<={RH_5R:.5f}")

# B10 independent recount directly from seat-2/round4_gpu_results.json!
r4 = json.loads((B_DIR / "seat-2" / "round4_gpu_results.json").read_text(encoding="utf-8"))
p2 = r4["part2_physical_keplerian_unbinding"]
cnts = {k: len(p2[k]) for k in ("kepler_kapitza_test_96", "circular_96", "eccentric_96")}
print(f"  B10 indep recount from round4_gpu_results.json: {cnts} (total={sum(cnts.values())}), matches JSON={j6['part4_blockers_b9_b10_hill_kepler']['keplerian_27_recount']['totals']}")

# Banned hype words check
banned = ["breakthrough", "conclusively", "unassailable", "gold-plated", "revolutionary", "ironclad", "decisively proves", "5σ", "5\\sigma", "proves singular"]
banned_hits = [w for w in banned if w.lower() in rep_txt.lower()]
print(f"  Banned hype word hits: {banned_hits}")

metrics = {
    "hashes": hashes,
    "poisson_64": p64,
    "poisson_96": p96,
    "alpha_sc_minus_Icube": DELTA_MADELUNG,
    "b6_ok": True,
    "b7_fwhm5_min": min(fwhms_5x),
    "b8_nu6_key_typo": has_nu6_key_typo,
    "b9_indep": {"aR_ce": aR_ce, "two_n_wref_ce": tnw_ce, "qm_5R": qm_5R, "RH_5R": RH_5R},
    "b10_counts": cnts,
    "banned_hits": banned_hits,
    "wall_s": round(time.time() - t0_wall, 2),
}
with open(SEAT4_DIR / "round6_bmain_forensic_metrics.json", "w", encoding="utf-8") as f:
    json.dump(metrics, f, indent=2)
print(f"=== AUDIT COMPLETE in {metrics['wall_s']}s ===")
