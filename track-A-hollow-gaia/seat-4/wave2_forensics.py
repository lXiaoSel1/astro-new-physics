"""
Seat A4 — Wave 2 Forensics Companion:
  1. Exact column-by-column dump of ALL 15 Seat A2 shortlisted targets from frozen Gaia DR4 CSVs
  2. Exact count of golden Heart-Loop events and negative-theta_E forensics across all 1,360 ML events
  3. Exact 2L1S binary-lens collinearity twist C(t) test along symmetry axes & close/wide regimes
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import csv
import math
import numpy as np

DATA = r"d:\AIForMath\projects\astro-new-physics\data"
S2 = r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-2"

ml = {r["source_id"]: r for r in csv.DictReader(open(os.path.join(DATA, "gaiadr4_VariMicrolensing.csv"), encoding="utf-8"))}
bh = {r["source_id"]: r for r in csv.DictReader(open(os.path.join(DATA, "gaiadr4_BhTwoBodyOrbit.csv"), encoding="utf-8"))}
sl = list(csv.DictReader(open(os.path.join(S2, "candidate_shortlist.csv"), encoding="utf-8")))

def f(r, k):
    v = r.get(k, "")
    return float(v) if v not in ("", "null", "NaN", None) else float("nan")

print("=" * 85)
print("[A] REAL GAIA DR4 GOLDEN-WINDOW & NEGATIVE-THETA_E FORENSICS")
print("=" * 85)
gold_list = []
n_val, n_neg, n_neg_cln, n_neg_pi, n_neg_hi3 = 0, 0, 0, 0, 0
for sid, r in ml.items():
    g0 = f(r, "paczynski0_g0")
    tE = f(r, "paczynski2_te")
    thE = f(r, "paczynski3_einstein_radius")
    thEe = f(r, "paczynski3_einstein_radius_error")
    p2c = f(r, "paczynski2_chi2_dof")
    p3c = f(r, "paczynski3_chi2_dof")
    piN, piEe = f(r, "paczynski2_parallax_north"), f(r, "paczynski2_parallax_east")
    piE = math.hypot(piN, piEe) if (not math.isnan(piN) and not math.isnan(piEe)) else float("nan")
    if not math.isnan(thE) and not math.isnan(thEe) and thEe > 0:
        n_val += 1
        if thE < 0:
            n_neg += 1
            if not math.isnan(p2c) and p2c < 0.5:
                n_neg_cln += 1
            if not math.isnan(piE) and piE > 0.2:
                n_neg_pi += 1
            if not math.isnan(p3c) and p3c > 5.0:
                n_neg_hi3 += 1
        if (not math.isnan(g0) and g0 <= 15.0 and not math.isnan(tE) and tE >= 80.0
                and 2.0 <= abs(thE) < 15.0):
            gold_list.append((sid, g0, tE, thE, thEe, p2c, p3c, piE, f(r, "paczynski1_fs_g")))

print(f"GOLDEN WINDOW (G<=15, tE>=80d, 2<=|thE|<15 mas): ONLY {len(gold_list)} / 1,360 ({len(gold_list)/1360*100:.2f}%)!")
for g in gold_list:
    print(f"  {g[0]} | G={g[1]:.2f} | tE={g[2]:.1f}d | thE={g[3]:+.2f}+-{g[4]:.2f} | p2={g[5]:.2f} | p3={g[6]:.2f} | piE={g[7]:.2f} | fsG={g[8]:.3f}")
print(f"\nNEGATIVE thE STATS (out of {n_val} valid astrom events):")
print(f"  Total neg thE: {n_neg} ({n_neg/n_val*100:.1f}%)")
print(f"  Clean PSPL phot (p2_chi2_dof < 0.5): {n_neg_cln} ({n_neg_cln/n_neg*100:.1f}%)")
print(f"  Large parallax (piE > 0.2): {n_neg_pi} ({n_neg_pi/n_neg*100:.1f}%)")
print(f"  Elevated astrometry (p3_chi2_dof > 5): {n_neg_hi3} ({n_neg_hi3/n_neg*100:.1f}%)")

print("\n" + "=" * 85)
print("[B] FULL FORENSIC TABLE OF ALL 10 VariMicrolensing SHORTLIST TARGETS")
print("=" * 85)
for s in sl:
    if s["catalog"] != "VariMicrolensing":
        continue
    sid = s["source_id"]
    r = ml[sid]
    piN, piEe = f(r, "paczynski2_parallax_north"), f(r, "paczynski2_parallax_east")
    piE = math.hypot(piN, piEe) if not math.isnan(piN) else float("nan")
    fsG, fsGe = f(r, "paczynski1_fs_g"), f(r, "paczynski1_fs_g_error")
    fsBP, fsRP = f(r, "paczynski1_fs_bp"), f(r, "paczynski1_fs_rp")
    # Compute sigma distance of fs_G from exact 0.500 (SG1 test!)
    sig_from_05 = abs(fsG - 0.5) / fsGe if (not math.isnan(fsGe) and fsGe > 0) else float("nan")
    print(f"Rank #{s['rank']:>2} | {sid} | G={f(r,'paczynski0_g0'):.2f} | flag_neg={r['paczynski3_flag_negative']}")
    print(f"  u0(p0/p1/p2) = {f(r,'paczynski0_u0'):.3f} / {f(r,'paczynski1_u0'):.3f} / {f(r,'paczynski2_u0'):.3f} | tE(p0/p1/p2) = {f(r,'paczynski0_te'):.1f} / {f(r,'paczynski1_te'):.1f} / {f(r,'paczynski2_te'):.1f} d")
    print(f"  chi2_dof(p0/p1/p2/p3) = {f(r,'paczynski0_chi2_dof'):.2f} / {f(r,'paczynski1_chi2_dof'):.2f} / {f(r,'paczynski2_chi2_dof'):.2f} / {f(r,'paczynski3_chi2_dof'):.2f}")
    print(f"  fs(G/BP/RP) = {fsG:.3f}+-{fsGe:.3f} ({sig_from_05:.1f}sig from 0.5) | BP={fsBP:.3f} | RP={fsRP:.3f}")
    print(f"  thE = {f(r,'paczynski3_einstein_radius'):+.3f} +- {f(r,'paczynski3_einstein_radius_error'):.3f} mas | piE = {piE:.3f} ({piN:+.3f},{piEe:+.3f}) | plx_s = {f(r,'paczynski3_varpi_source'):.3f} mas")

print("\n" + "=" * 85)
print("[C] FULL FORENSIC TABLE OF ALL 5 BhTwoBodyOrbit SHORTLIST TARGETS")
print("=" * 85)
for s in sl:
    if s["catalog"] != "BhTwoBodyOrbit":
        continue
    r = bh[s["source_id"]]
    print(f"Rank #{s['rank']:>2} | {s['target_name']} ({s['source_id']}) | conf={r['confidence_level']} | sol={r['solution_type']} | rv_used={r['rv_used']}/{r['rv_used_in_astrometry']}")
    print(f"  G={f(r,'phot_g_mean_mag'):.2f} | P={f(r,'period'):.2f}d | e={f(r,'eccentricity'):.4f}+-{f(r,'eccentricity_error'):.4f} | m1={f(r,'m1'):.2f}, m2={f(r,'m2'):.2f} (low={f(r,'m2_lower'):.2f})")
    print(f"  gof={f(r,'gof'):.2f} | tuwe={f(r,'tuwe'):.3f} | jitter={f(r,'astrometric_jitter'):.3f} mas | fluxratio={f(r,'fluxratio'):.3f} [{f(r,'fluxratio_lower'):.3f},{f(r,'fluxratio_upper'):.3f}] | plx={f(r,'parallax'):.3f} mas")

print("\n" + "=" * 85)
print("[D] 2L1S BINARY-LENS COLLINEARITY TWIST C(t) COUNTEREXAMPLES (CONFRONTING A3's 58-377% CLAIM)")
print("=" * 85)
def solve_2l1s(zeta_arr, s, q):
    m1, m2 = 1.0 / (1.0 + q), q / (1.0 + q)
    z1, z2 = -m2 * s, m1 * s
    d, z_mid, dm = 0.5 * s, 0.5 * (z1 + z2), m1 - m2
    d2 = d * d
    P = np.polynomial.Polynomial
    W = P([0.0, 1.0])
    D2 = P([-d2, 0.0, 1.0])
    D2_sq = D2 * D2
    A_out = np.zeros(len(zeta_arr))
    dc_out = np.zeros(len(zeta_arr), dtype=complex)
    for idx, zeta in enumerate(zeta_arr):
        xi = zeta - z_mid
        xib = np.conj(xi)
        N_wb = P([-xib * d2 - d * dm, 1.0, xib])
        P5 = (W - P([xi])) * (N_wb * N_wb - d2 * D2_sq) - D2 * (N_wb - (d * dm) * D2)
        A_sum, zA_sum = 0.0, 0.0j
        for w in P5.roots():
            z = w + z_mid
            zb = np.conj(z)
            if abs(zb - z1) < 1e-12 or abs(zb - z2) < 1e-12:
                continue
            if abs(z - m1 / (zb - z1) - m2 / (zb - z2) - zeta) < 1e-4:
                dz = m1 / (zb - z1)**2 + m2 / (zb - z2)**2
                mu = 1.0 / max(abs(1.0 - abs(dz)**2), 1e-4)
                A_sum += mu
                zA_sum += mu * z
        A_out[idx] = max(A_sum, 1.0)
        dc_out[idx] = zA_sum / max(A_sum, 1.0) - zeta
    return A_out, dc_out

tau = np.linspace(-2.5, 2.5, 101)
for label, s_val, q_val, u0_val, alpha_deg in [
    ("Equal-mass ALONG binary axis (u0=0.00)", 1.2, 1.0, 0.0, 0.0),
    ("Close binary (s=0.4, q=1, u0=0.5, a=0)", 0.4, 1.0, 0.5, 0.0),
    ("Close binary (s=0.5, q=0.5, u0=0.5, a=45)", 0.5, 0.5, 0.5, 45.0),
    ("Planetary/low-q (s=1.2, q=0.05, u0=0.5, a=30)", 1.2, 0.05, 0.5, 30.0),
    ("A3 perpendicular benchmark (s=1.5, q=1, u0=0.55, a=90)", 1.5, 1.0, 0.55, 90.0),
]:
    al = math.radians(alpha_deg)
    rot = np.exp(1j * al)
    zeta_sky = tau + 1j * u0_val
    A_b, dc_loc = solve_2l1s(zeta_sky * rot, s_val, q_val)
    dc_sky = dc_loc * np.conj(rot)
    u_mag = np.maximum(np.hypot(tau, u0_val), 1e-12)
    C_t = (np.real(dc_sky) * u0_val - np.imag(dc_sky) * tau) / u_mag
    max_perp = np.max(np.abs(np.imag(dc_sky)))
    ratio = np.max(np.abs(C_t)) / max_perp if max_perp > 1e-9 else 0.0
    print(f"  {label}: max|C|={np.max(np.abs(C_t)):.4f}, max|dth_perp|={max_perp:.4f}, ratio={ratio*100:.1f}%")
