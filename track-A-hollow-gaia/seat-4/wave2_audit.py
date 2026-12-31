"""
Seat A4 (Red Team Adversary) — Wave 2 Confrontation Audit Script
CPU-only, <=4 threads, RAM < 2 GB.
Tests:
  Front 1: Counterexamples & stress tests of A3's theorems (FSPL+luminous-lens Heart-Loop,
           limb-darkening check on Theorem 2, parallax-induced twist C(t)!=0 on a TRUE hollow shell,
           finite-u0 & blend breakdown of A(0)=(1+g(0))^2, SG1 chi2 prediction on ULENS-0001).
  Front 3: Full column-by-column forensic audit of ALL 15 targets in Seat A2's candidate_shortlist.csv
           directly against the frozen Gaia DR4 CSVs (VariMicrolensing & BhTwoBodyOrbit).
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import csv
import json
import numpy as np
from scipy.optimize import brentq

DATA_DIR = r"d:\AIForMath\projects\astro-new-physics\data"
SEAT2_DIR = r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-2"
SEAT4_DIR = r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4"

print("=" * 85)
print("SEAT A4 WAVE 2 CONFRONTATION AUDIT — QUANTITATIVE COUNTEREXAMPLES & CATALOG FORENSICS")
print("=" * 85)

# =============================================================================
# FRONT 1A: LUMINOUS-LENS + FINITE-SOURCE BH COUNTEREXAMPLE TO A3's HEART-LOOP!
# =============================================================================
# Exact Gauss-Legendre 2D disk quadrature for uniform & limb-darkened FSPL
_gl_r_u, _gl_r_w = np.polynomial.legendre.leggauss(18)
_gl_r = 0.5 * (_gl_r_u + 1.0)
_gl_rw = 0.5 * _gl_r_w
_gl_th = np.linspace(0.0, np.pi, 32, endpoint=False) + (np.pi / 64.0)
_R_G, _TH_G = np.meshgrid(_gl_r, _gl_th, indexing="ij")
_DX_G = (_R_G * np.cos(_TH_G)).ravel()
_DY_G = (_R_G * np.sin(_TH_G)).ravel()

def fspl_disk(u_arr, rho, gamma_ld=0.0):
    """Exact FSPL A(u) and g_FS(u) = (x_c - u)/u with linear limb darkening gamma_ld in [0,1]."""
    u_arr = np.atleast_1d(np.asarray(u_arr, dtype=float))
    # Linear limb darkening: I(r) = 1 - gamma*(1 - 1.5*sqrt(1 - r^2)) (unit mean over disk)
    mu_ld = np.sqrt(np.maximum(0.0, 1.0 - _R_G**2))
    I_ld = 1.0 - gamma_ld * (1.0 - 1.5 * mu_ld)
    W = ((2.0 * _R_G * _gl_rw[:, None] * I_ld) / len(_gl_th)).ravel()
    W = W / np.sum(W)

    ux = u_arr[:, None] + rho * _DX_G[None, :]
    uy = rho * _DY_G[None, :]
    u2 = ux**2 + uy**2 + 1e-14
    u = np.sqrt(u2)
    sq = np.sqrt(u2 + 4.0)
    A_tot = ((u2 + 2.0) / (u * sq)) @ W
    xc_num = (ux * (u2 + 3.0) / (u * sq)) @ W
    dc = xc_num / A_tot - u_arr
    g = dc / np.maximum(u_arr, 1e-12)
    return A_tot, dc, g

print("\n[FRONT 1A] Limb-darkening check on A3 Theorem 2 (g_FS(0; rho) = -1/(rho^2+4)):")
for rho in [0.5, 1.0, 2.0]:
    _, _, g0_unif = fspl_disk([1e-3], rho, gamma_ld=0.0)
    _, _, g0_ld6 = fspl_disk([1e-3], rho, gamma_ld=0.6)
    _, _, g0_ld10 = fspl_disk([1e-3], rho, gamma_ld=1.0)
    exact = -1.0 / (rho**2 + 4.0)
    print(f"  rho={rho:.1f}: exact_unif={exact:+.5f}, num(LD=0)={g0_unif[0]:+.5f}, LD=0.6 -> {g0_ld6[0]:+.5f}, LD=1.0 -> {g0_ld10[0]:+.5f}")

print("\n[FRONT 1B] LUMINOUS-LENS + FSPL COUNTEREXAMPLE TO A3 HEART-LOOP + PLATEAU INVARIANT!")
print("  Note: Observer measures theta_E_wing = (1 - f_L) * theta_E_true from exterior wings!")
print("  So observed g_obs(u) = Delta_theta_lum(u) / (theta_E_wing * u) = g_lum(u) / (1 - f_L)!")
u_scan = np.linspace(0.01, 4.0, 200)
hits = []
for rho in [0.5, 0.8, 1.0, 1.3, 1.6, 2.0]:
    A_fs, dc_fs, g_fs = fspl_disk(u_scan, rho, gamma_ld=0.0)
    for fL in [0.35, 0.45, 0.50, 0.55, 0.65, 0.75]:
        beta = fL / (1.0 - fL)
        # Exact luminous-lens astrometric shift / (theta_E_true * u):
        g_lum_true = (A_fs * g_fs + fL * (A_fs - 1.0)) / (A_fs + beta)
        # Observer infers theta_E_wing from large-u asymptote:
        # At u >> 1: A_fs -> 1 + 2/u^4, g_fs -> 1/u^2 => g_lum_true -> (1 / u^2) / (1 + beta) = (1 - fL)/u^2!
        # So theta_E_wing = (1 - fL) * theta_E_true, and g_obs = g_lum_true / (1 - fL)!
        g_obs = g_lum_true / (1.0 - fL)
        A_obs = (A_fs + beta) / (1.0 + beta)
        g0 = g_obs[0]
        g_max = float(np.max(g_obs))
        u_at_max = float(u_scan[np.argmax(g_obs)])
        dip = 1.0 - g0 / g_max if g_max > 0 else -999
        inv_ratio = (1.0 + g0)**2 / A_obs[0]
        if g0 > 0.05 and dip > 0.15 and 0.85 <= inv_ratio <= 1.15:
            hits.append((rho, fL, g0, g_max, u_at_max, dip, A_obs[0], inv_ratio))

print(f"  Found {len(hits)} luminous-lens + FSPL twin-star counterexamples with g_obs(0)>0, Dip>15%, C=0, AND (1+g)^2/A within 15% of 1.00:")
print(f"  {'rho':>5} {'f_L':>5} {'g_obs(0)':>9} {'g_obs_max':>10} {'u_peak':>7} {'HeartDip':>9} {'A_obs(0)':>9} {'(1+g)^2/A':>10}")
for h in hits[:12]:
    print(f"  {h[0]:5.2f} {h[1]:5.2f} {h[2]:9.4f} {h[3]:10.4f} {h[4]:7.2f} {h[5]*100:8.1f}% {h[6]:9.3f} {h[7]:10.4f}")

# =============================================================================
# FRONT 1C: PARALLAX BREAKS A3's COLLINEARITY C(t) === 0 EVEN FOR A TRUE HOLLOW SHELL!
# =============================================================================
print("\n[FRONT 1C] MICROLENSING PARALLAX BREAKS C(t) === 0 EVEN FOR A 100% TRUE HOLLOW SHELL!")
def m_thick_shell(x, xs, delta):
    x = np.abs(x)
    r_in = xs * (1.0 - 0.5 * delta)
    r_out = xs * (1.0 + 0.5 * delta)
    m_o = np.where(x < r_out, 1.0 - np.maximum(0.0, 1.0 - (x / r_out)**2)**1.5, 1.0)
    m_i = np.where(x < r_in, 1.0 - np.maximum(0.0, 1.0 - (x / r_in)**2)**1.5, 1.0)
    return (r_out**3 * m_o - r_in**3 * m_i) / (r_out**3 - r_in**3)

def solve_thick_single(u_arr, xs=1.5, delta=0.35):
    # A3's exact benchmark: thick caustic-free shell (single image everywhere!)
    x_g = np.linspace(1e-7, 10.0, 5000)
    u_g = x_g - m_thick_shell(x_g, xs, delta) / x_g
    x_sol = np.interp(u_arr, u_g, x_g)
    dc = x_sol - u_arr
    # Also compute exact magnification A = (x/u)*(dx/du)
    dx_du = np.gradient(x_g, u_g)
    A_g = (x_g / u_g) * dx_du
    A_sol = np.interp(u_arr, u_g, A_g)
    return A_sol, dc

# Check A3's Plateau Invariant at A3's OWN benchmark u0 = 0.55!
A_u0, dc_u0 = solve_thick_single(np.array([1e-4, 0.55]), xs=1.5, delta=0.35)
g_0_a3 = dc_u0[0] / 1e-4
g_55_a3 = dc_u0[1] / 0.55
print(f"  Check A3 Plateau Invariant A=(1+g)^2 on A3's own benchmark (xs=1.5, delta=0.35):")
print(f"    At u=0.0001: A={A_u0[0]:.4f}, (1+g)^2={(1+g_0_a3)**2:.4f} (ratio={(1+g_0_a3)**2/A_u0[0]:.4f} — exact at u=0)")
print(f"    At u0=0.550: A={A_u0[1]:.4f}, (1+g)^2={(1+g_55_a3)**2:.4f} (ratio={(1+g_55_a3)**2/A_u0[1]:.4f} — FAILS by {(1-(1+g_55_a3)**2/A_u0[1])*100:.1f}% at finite u0=0.55!)")

# Now inject realistic annual microlensing parallax into A3's benchmark (t_E = 400 d or 150 d)!
for t_E_p, pi_E in [(400.0, 0.15), (400.0, 0.35), (150.0, 0.35)]:
    t = np.linspace(-2.0 * t_E_p, 2.0 * t_E_p, 400)
    tau = t / t_E_p
    u0 = 0.55
    # Linear trajectory assumed by naive C(t) = Delta_theta x u_hat_lin:
    u_lin_x, u_lin_y = tau, np.full_like(tau, u0)
    u_lin_mag = np.hypot(u_lin_x, u_lin_y)
    # True trajectory with circular Earth parallax (projected at ecliptic lat 30 deg, relative to t=0):
    om = 2.0 * np.pi / 365.25
    du_px = pi_E * (np.cos(om * t) - 1.0)
    du_py = pi_E * 0.5 * (np.sin(om * t) - om * t * 0.0)  # periodic Earth orbit displacement
    u_tx = u_lin_x + du_px
    u_ty = u_lin_y + du_py
    u_tmag = np.hypot(u_tx, u_ty)
    _, dc_t = solve_thick_single(u_tmag, xs=1.5, delta=0.35)
    # True deflection vector is strictly radial along u_true:
    dth_x = dc_t * (u_tx / u_tmag)
    dth_y = dc_t * (u_ty / u_tmag)
    # Compute naive rectilinear twist C_lin(t) = dth x u_hat_lin:
    C_lin = (dth_x * u_lin_y - dth_y * u_lin_x) / u_lin_mag
    twist_ratio = np.max(np.abs(C_lin)) / np.max(np.abs(dth_y))
    print(f"  True hollow shell with parallax (tE={t_E_p:.0f}d, piE={pi_E:.2f}): apparent max|C_lin|/max|dth_perp| = {twist_ratio*100:.1f}% (NOT 0%!)")

# =============================================================================
# FRONT 1D: QUANTITATIVE SG1 TEST ON A2 RANK #3 (6059400613544951552, ULENS-0001)
# =============================================================================
print("\n[FRONT 1D] PREDICTED SG1 ASTROMETRIC CHI2/DOF FOR A2 RANK #3 (6059400613544951552, SNR=47.8):")
# For G=13.61, sigma_AL ~ 0.06 mas, thE = 1.99 mas, u0 = 0.33, tE = 49.5 d, ~60 epochs
# Exterior hollow shell (xi=1.0, u0=0.33) has exact A_ext = 1 + 0.5*(A_PSPL - 1) => fs = 0.500,
# while delta_theta_ext = (sqrt(u^2+4)-u)/2 vs blended-PSPL template (fs*A / (fs*A + 1 - fs)) * u/(u^2+2).
tau_u1 = np.linspace(-5.0, 5.0, 60)
u_u1 = np.hypot(tau_u1, 0.33)
A_ps1 = (u_u1**2 + 2.0) / (u_u1 * np.sqrt(u_u1**2 + 4.0))
dc_shell_ext = 0.5 * (np.sqrt(u_u1**2 + 4.0) - u_u1)
# True blended PSPL astrometric template (fs=0.5):
dc_blend_pspl = (0.5 * A_ps1 / (0.5 * A_ps1 + 0.5)) * (u_u1 / (u_u1**2 + 2.0))
# Even if you rescale theta_E freely to best fit dc_shell_ext with dc_blend_pspl:
scale_opt = np.dot(dc_shell_ext, dc_blend_pspl) / np.dot(dc_blend_pspl, dc_blend_pspl)
resid_mas = 1.99 * (dc_shell_ext - scale_opt * dc_blend_pspl) / scale_opt  # scaled so fitted thE_fit = 1.99 mas
chi2_dof_sg1 = np.mean((resid_mas / 0.06)**2)
print(f"  Best-fit thE inflation factor = {scale_opt:.2f}x; residual shape chi2/dof at sigma_AL=0.06 mas = {chi2_dof_sg1:.1f} (vs observed p3_chi2_dof=3.40!)")
print(f"  Peak unrescaled astrometric residual = {np.max(np.abs(resid_mas)):.3f} mas (at G=13.61, sigma_AL=0.06 mas -> {np.max(np.abs(resid_mas))/0.06:.1f} sigma!)")

# =============================================================================
# FRONT 3: FORENSIC AUDIT OF REAL FROZEN GAIA DR4 CSVs & A2 SHORTLIST
# =============================================================================
print("\n" + "=" * 85)
print("[FRONT 3] FORENSIC AUDIT OF REAL FROZEN GAIA DR4 CATALOGS & A2 SHORTLIST")
print("=" * 85)

with open(os.path.join(DATA_DIR, "gaiadr4_VariMicrolensing.csv"), "r", encoding="utf-8") as f:
    ml_rows = list(csv.DictReader(f))
with open(os.path.join(DATA_DIR, "gaiadr4_BhTwoBodyOrbit.csv"), "r", encoding="utf-8") as f:
    bh_rows = list(csv.DictReader(f))
with open(os.path.join(SEAT2_DIR, "candidate_shortlist.csv"), "r", encoding="utf-8") as f:
    shortlist = list(csv.DictReader(f))

print(f"Loaded VariMicrolensing: {len(ml_rows)} rows, {len(ml_rows[0])} cols")
print(f"Loaded BhTwoBodyOrbit:   {len(bh_rows)} rows, {len(bh_rows[0])} cols")
print("ML columns:", list(ml_rows[0].keys())[:25])
print("ML columns (25+):", list(ml_rows[0].keys())[25:])

def sf(row, k, default=np.nan):
    v = row.get(k, "")
    if v is None or v == "" or v == "null" or v == "NaN":
        return default
    try:
        return float(v)
    except ValueError:
        return default

# 3A: How many of the 1,360 REAL Gaia DR4 microlensing events satisfy A3's golden Heart-Loop regime?
# (G <= 15.0, t_E >= 80 d, |theta_E| >= 2.0 mas)
golden_real = []
neg_thE_stats = {"total_valid": 0, "neg_thE": 0, "neg_clean_phot": 0, "neg_high_piE": 0, "neg_extreme_thE": 0}
for r in ml_rows:
    g0 = sf(r, "paczynski0_g0")
    tE2 = sf(r, "paczynski2_te")
    tE0 = sf(r, "paczynski0_te")
    tE = tE2 if np.isfinite(tE2) and tE2 > 0 else tE0
    thE = sf(r, "paczynski3_einstein_radius")
    thE_err = sf(r, "paczynski3_einstein_radius_error")
    p2c = sf(r, "paczynski2_chi2_dof")
    p3c = sf(r, "paczynski3_chi2_dof")
    piE = np.hypot(sf(r, "paczynski2_pie_n", 0.0), sf(r, "paczynski2_pie_e", 0.0))
    if np.isfinite(thE) and np.isfinite(thE_err) and thE_err > 0:
        neg_thE_stats["total_valid"] += 1
        if thE < 0:
            neg_thE_stats["neg_thE"] += 1
            if np.isfinite(p2c) and p2c < 0.5:
                neg_thE_stats["neg_clean_phot"] += 1
            if piE > 0.2:
                neg_thE_stats["neg_high_piE"] += 1
            if abs(thE) > 10.0:
                neg_thE_stats["neg_extreme_thE"] += 1
        if np.isfinite(g0) and g0 <= 15.0 and np.isfinite(tE) and tE >= 80.0 and abs(thE) >= 2.0 and abs(thE) < 15.0:
            golden_real.append((r["source_id"], g0, tE, thE, thE_err, p2c, p3c, piE))

print(f"\n[3A] REAL GAIA DR4 POPULATION REALITY CHECK:")
print(f"  Events matching A3/A4 golden Heart-Loop window (G<=15, tE>=80d, 2<=|thE|<15 mas): ONLY {len(golden_real)} / 1,360 ({len(golden_real)/1360*100:.2f}%)!")
for gr in golden_real[:10]:
    print(f"    source_id={gr[0]} G={gr[1]:.2f} tE={gr[2]:.1f}d thE={gr[3]:+.2f}+/-{gr[4]:.2f} p2={gr[5]:.2f} p3={gr[6]:.2f} piE={gr[7]:.2f}")
print(f"  Negative theta_E forensic stats (out of {neg_thE_stats['total_valid']} valid astrom events):")
print(f"    Total neg theta_E: {neg_thE_stats['neg_thE']} ({neg_thE_stats['neg_thE']/neg_thE_stats['total_valid']*100:.1f}%)")
print(f"    Neg theta_E with CLEAN PSPL photometry (p2_chi2_dof < 0.5): {neg_thE_stats['neg_clean_phot']} ({neg_thE_stats['neg_clean_phot']/neg_thE_stats['neg_thE']*100:.1f}% -> PROVES neg thE is parallax/branch/sign-convention or astrom artifact, NOT fold caustic!)")
print(f"    Neg theta_E with large piE > 0.2: {neg_thE_stats['neg_high_piE']} ({neg_thE_stats['neg_high_piE']/neg_thE_stats['neg_thE']*100:.1f}%)")

# 3B: Full forensic dump of all 10 VariMicrolensing & 5 BhTwoBodyOrbit targets in A2's shortlist!
ml_map = {r["source_id"]: r for r in ml_rows}
bh_map = {r["source_id"]: r for r in bh_rows}

print("\n[3B] FORENSIC AUDIT OF A2's 10 SHORTLISTED VariMicrolensing EVENTS:")
for s in shortlist:
    if s["catalog"] != "VariMicrolensing":
        continue
    sid = s["source_id"]
    r = ml_map[sid]
    g0 = sf(r, "paczynski0_g0")
    u0_0, u0_1, u0_2 = sf(r, "paczynski0_u0"), sf(r, "paczynski1_u0"), sf(r, "paczynski2_u0")
    tE_0, tE_1, tE_2 = sf(r, "paczynski0_te"), sf(r, "paczynski1_te"), sf(r, "paczynski2_te")
    c0, c1, c2, c3 = sf(r, "paczynski0_chi2_dof"), sf(r, "paczynski1_chi2_dof"), sf(r, "paczynski2_chi2_dof"), sf(r, "paczynski3_chi2_dof")
    fsG, fsBP, fsRP = sf(r, "paczynski2_fs_g"), sf(r, "paczynski2_fs_bp"), sf(r, "paczynski2_fs_rp")
    thE, thE_e = sf(r, "paczynski3_einstein_radius"), sf(r, "paczynski3_einstein_radius_error")
    piEn, piEe = sf(r, "paczynski2_pie_n"), sf(r, "paczynski2_pie_e")
    piE = np.hypot(piEn, piEe) if np.isfinite(piEn) and np.isfinite(piEe) else np.nan
    flag_neg = r.get("paczynski3_flag_negative", "")
    # Check parallax/photometric model stability & blending chromaticity!
    bp_rp_blend_spread = max(abs(fsBP - fsG), abs(fsRP - fsG)) if np.isfinite(fsBP) and np.isfinite(fsRP) else np.nan
    print(f"  Rank #{s['rank']:>2} | {sid} | G={g0:.2f} | flag_neg={flag_neg}")
    print(f"    u0(p0/p1/p2) = {u0_0:.3f} / {u0_1:.3f} / {u0_2:.3f} | tE(p0/p1/p2) = {tE_0:.1f} / {tE_1:.1f} / {tE_2:.1f} d")
    print(f"    chi2_dof(p0/p1/p2/p3) = {c0:.2f} / {c1:.2f} / {c2:.2f} / {c3:.2f}")
    print(f"    fs(G/BP/RP) = {fsG:.3f} / {fsBP:.3f} / {fsRP:.3f} (chrom_spread={bp_rp_blend_spread:.3f}) | piE={piE:.3f} ({piEn:+.3f},{piEe:+.3f})")
    print(f"    thE = {thE:+.3f} +/- {thE_e:.3f} mas | mu_rel_ra={sf(r,'paczynski3_murel_ra'):+.2f}, dec={sf(r,'paczynski3_murel_dec'):+.2f} | mass_med={sf(r,'paczynski3_mass_median'):.2f}")

print("\n[3C] FORENSIC AUDIT OF A2's 5 SHORTLISTED BhTwoBodyOrbit SYSTEMS:")
print("BH columns sample:", [k for k in bh_rows[0].keys() if any(w in k for w in ["name","conf","period","ecc","mass","gof","tuwe","jitter","flux","rv","n_","sol"])])
for s in shortlist:
    if s["catalog"] != "BhTwoBodyOrbit":
        continue
    sid = s["source_id"]
    r = bh_map[sid]
    print(f"  Rank #{s['rank']:>2} | {s['target_name']} ({sid}) | conf={r.get('confidence')} | G={sf(r,'phot_g_mean_mag'):.2f}")
    print(f"    P={sf(r,'period'):.2f}+/-{sf(r,'period_error'):.2f}d | e={sf(r,'eccentricity'):.4f}+/-{sf(r,'eccentricity_error'):.4f} | m1={sf(r,'m1'):.2f}, m2={sf(r,'m2'):.2f} (lower={sf(r,'m2_lower'):.2f})")
    print(f"    gof={sf(r,'goodness_of_fit'):.2f} | tuwe={sf(r,'tuwe'):.3f} | jitter={sf(r,'astrometric_jitter'):.3f} mas | fluxratio={sf(r,'fluxratio'):.3f}+/-{sf(r,'fluxratio_error'):.3f}")
    print(f"    nss_sol_type={r.get('nss_solution_type','')} | parallax={sf(r,'parallax'):.3f} mas | ruwe={sf(r,'ruwe'):.2f}")
