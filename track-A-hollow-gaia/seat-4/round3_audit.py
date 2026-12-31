"""
Seat A4 (Red Team Adversary) — Round 3 Audit Script
CPU-only, <=4 threads, RAM < 2 GB.
Mission 1: First-principles quantitative kill-test of Seat A2's Relativistic Dark Fermi-Ball
           (f_w=1/3 wall + 2/3 Fermi gas, sigma^(1/3)=1.12 GeV) and l=1 boson star.
Mission 2: Independent real-data forensics on Gaia DR4 EpochPhotometry (749 transits)
           and AllSourceAstrometry (96 cols) for the downloaded top-9 microlensing targets.
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import csv
import math
import json
import numpy as np
from scipy.optimize import brentq, minimize

EPOCHS_DIR = r"d:\AIForMath\projects\astro-new-physics\data\dr4_epochs"
DATA_DIR = r"d:\AIForMath\projects\astro-new-physics\data"
SEAT4_DIR = r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4"

# Physical constants
G_SI = 6.67430e-11
C_SI = 2.99792458e8
HBAR_SI = 1.054571817e-34
MSUN = 1.98847e30
AU = 1.495978707e11
YEAR = 365.25 * 86400.0
EV_TO_J = 1.602176634e-19
GEV_TO_KG = 1e9 * EV_TO_J / C_SI**2
GEV_INV_TO_M = HBAR_SI * C_SI / (1e9 * EV_TO_J)
MPL_GEV = 1.22089e19

print("=" * 90)
print("SEAT A4 ROUND 3 RED-TEAM AUDIT — MISSION 1: DARK FERMI-BALL & l=1 BOSON STAR")
print("=" * 90)

# =============================================================================
# MISSION 1A: EXACT LENSING OF A2's f_w=1/3 WALL + 2/3 UNIFORM FERMI-BALL!
# =============================================================================
def m_fermiball(x, xi, fw=1.0 / 3.0, delta=0.0):
    """
    Exact projected enclosed mass m(x) for Dark Fermi-Ball:
      fraction fw in spherical wall at radius xi (thin if delta=0, uniform shell [xi*(1-delta), xi] if delta>0),
      fraction (1-fw) in uniform interior Fermi gas sphere of radius xi.
    """
    x = np.abs(x)
    m_sph = np.where(x < xi, 1.0 - np.maximum(0.0, 1.0 - (x / xi)**2)**1.5, 1.0)
    if delta <= 1e-9:
        m_wall = np.where(x < xi, 1.0 - np.sqrt(np.maximum(0.0, 1.0 - (x / xi)**2)), 1.0)
    else:
        r_in = xi * (1.0 - delta)
        m_in = np.where(x < r_in, 1.0 - np.maximum(0.0, 1.0 - (x / r_in)**2)**1.5, 1.0)
        m_wall = (m_sph - (1.0 - delta)**3 * m_in) / (1.0 - (1.0 - delta)**3)
    return fw * m_wall + (1.0 - fw) * m_sph

def kappa_fermiball(x, xi, fw=1.0 / 3.0, delta=0.0):
    x = np.abs(x)
    k_sph = np.where(x < xi, 1.5 / xi**2 * np.sqrt(np.maximum(0.0, 1.0 - (x / xi)**2)), 0.0)
    if delta <= 1e-9:
        k_wall = np.where(x < xi, 0.5 / (xi**2 * np.sqrt(np.maximum(1e-14, 1.0 - (x / xi)**2))), 0.0)
    else:
        r_in = xi * (1.0 - delta)
        k_in = np.where(x < r_in, 1.5 / r_in**2 * np.sqrt(np.maximum(0.0, 1.0 - (x / r_in)**2)), 0.0)
        k_wall = (k_sph - (1.0 - delta)**3 * k_in) / (1.0 - (1.0 - delta)**3)
    return fw * k_wall + (1.0 - fw) * k_sph

def solve_fb_lens(u_arr, xi=1.5, fw=1.0 / 3.0, delta=0.0):
    u_arr = np.atleast_1d(np.asarray(u_arr, dtype=float))
    x_max = max(float(np.max(u_arr)) + 3.0, xi + 3.0)
    x_grid = np.unique(np.concatenate([
        np.linspace(1e-8, xi * 0.99999, 2500),
        np.linspace(xi * 0.95, xi * 1.05, 1000),
        np.linspace(xi, x_max, 1000),
    ]))
    # Include negative side just in case
    x_all = np.unique(np.concatenate([-x_grid[::-1], x_grid]))
    m_all = m_fermiball(x_all, xi, fw, delta)
    u_all = x_all - np.sign(x_all) * m_all / np.abs(x_all)

    def f_u(x):
        return x - np.sign(x) * float(m_fermiball(abs(x), xi, fw, delta)) / abs(x)

    A_out, dc_out, g_out, nimg_out = np.zeros_like(u_arr), np.zeros_like(u_arr), np.zeros_like(u_arr), np.zeros(len(u_arr), dtype=int)
    for i, u0 in enumerate(u_arr):
        diff = u_all - u0
        scs = np.where(diff[:-1] * diff[1:] <= 0.0)[0]
        roots = []
        for sc in scs:
            a, b = x_all[sc], x_all[sc + 1]
            r = a if diff[sc] == 0.0 else (b if diff[sc + 1] == 0.0 else brentq(lambda xx: f_u(xx) - u0, a, b, xtol=1e-11))
            if not any(abs(r - r0) < 1e-6 for r0 in roots):
                roots.append(r)
        As, xAs = 0.0, 0.0
        for r in roots:
            xa = abs(r)
            mr = float(m_fermiball(xa, xi, fw, delta))
            kr = float(kappa_fermiball(xa, xi, fw, delta))
            dudx = 1.0 + mr / xa**2 - 2.0 * kr
            mu = 1.0 / max(abs((u0 / r) * dudx), 1e-4)
            As += mu
            xAs += mu * r
        A_out[i] = As
        dc_out[i] = xAs / As - u0
        g_out[i] = dc_out[i] / max(u0, 1e-12)
        nimg_out[i] = len(roots)
    return A_out, dc_out, g_out, nimg_out

print("\n[1A] EXACT SURFACE DENSITY & HEART-LOOP TEST FOR A2's DARK FERMI-BALL (f_w=1/3, xi=1.5):")
b_frac = np.array([0.0, 0.3, 0.6, 0.8, 0.9129, 0.95, 0.99])
k_fb = kappa_fermiball(b_frac * 1.5, 1.5, fw=1.0 / 3.0, delta=0.0)
print("  Thin-wall kappa(b/R_s) at xi=1.5:", " | ".join([f"b/R={bf:.2f}:{kv:.3f}" for bf, kv in zip(b_frac, k_fb)]))
print("  -> MONOTONICALLY DECREASING from b=0 (kappa=0.519) down to b=0.913 R_s (kappa=0.363, 83.3% of disk area!)")

for delta_w in [0.0, 0.01, 0.03, 0.05]:
    u_probe = np.array([1e-3, 0.20, 0.40, 0.60, 0.75, 0.82, 0.84, 0.85, 1.00, 1.50])
    A_fb, dc_fb, g_fb, n_fb = solve_fb_lens(u_probe, xi=1.5, fw=1.0 / 3.0, delta=delta_w)
    # Check caustic existence via min(du/dx) on [0, xi]
    xs_chk = np.linspace(1e-4, 1.5 * 0.9999, 4000)
    ms_chk = m_fermiball(xs_chk, 1.5, fw=1.0 / 3.0, delta=delta_w)
    ks_chk = kappa_fermiball(xs_chk, 1.5, fw=1.0 / 3.0, delta=delta_w)
    min_dudx = float(np.min(1.0 + ms_chk / xs_chk**2 - 2.0 * ks_chk))
    has_caust = min_dudx < 0.0
    print(f"\n  Fermi-Ball (f_w=1/3, xi=1.5, wall delta={delta_w:.2f}): caustic={has_caust} (min du/dx={min_dudx:+.3f})")
    print(f"    g(0)={g_fb[0]:+.4f} vs g(0.60)={g_fb[3]:+.4f} vs g(0.85)={g_fb[7]:+.4f} -> HEART-LOOP? {'NO (CENTRALLY PEAKED g(0) > g_rim!)' if g_fb[0] > np.max(g_fb[1:]) else 'YES'}")
    print(f"    A(0)={A_fb[0]:.3f}, A(0.60)={A_fb[3]:.3f}, A(0.84)={A_fb[6]:.3f}, max(dc)={np.max(dc_fb):.3f} thE, max(N_img)={np.max(n_fb)}")

# =============================================================================
# MISSION 1B: COSMOLOGICAL HORIZON MASS, VACUUM FINE-TUNING & MERGER RATE KILLERS!
# =============================================================================
print("\n[1B] COSMOLOGICAL & EFT KILLERS FOR A2's sigma^(1/3) = 1.12 GeV DARK FERMI-BALL:")
sigma_13_GeV = 1.12
sigma_GeV3 = sigma_13_GeV**3
# 1. Vacuum energy fine-tuning at R_s = 1.5 * R_E(1 Msun, 4/8 kpc) = 6.054 AU
R_s_1msun_m = 1.5 * 4.036 * AU
R_s_GeVinv = R_s_1msun_m / GEV_INV_TO_M
vol_over_wall_ratio = (sigma_13_GeV**4 * R_s_GeVinv) / (3.0 * sigma_GeV3)  # = sigma^(1/3) * R_s / 3
print(f"  1) Vacuum-degeneracy fine-tuning at R_s=6.05 AU (1 Msun): E_vol/E_wall = DeltaV*R_s/(3*sigma) ~ {vol_over_wall_ratio:.2e}!")
print(f"     => Requires DeltaV / sigma^(4/3) < {1.0/vol_over_wall_ratio:.2e} (28 orders of magnitude vacuum degeneracy fine-tuning!)")

# 2. Causal Hubble horizon mass at T_PT = 1.12 GeV (g_* = 75)
T_PT = 1.12  # GeV
g_star = 75.0
rho_rad_GeV4 = (np.pi**2 / 30.0) * g_star * T_PT**4
H_GeV = np.sqrt((8.0 * np.pi / 3.0) * rho_rad_GeV4 / MPL_GEV**2)
M_H_GeV = (4.0 * np.pi / 3.0) * rho_rad_GeV4 / H_GeV**3
M_H_Msun = (M_H_GeV * GEV_TO_KG) / MSUN
# Dark matter mass inside causal horizon at T_PT: rho_DM/rho_rad ~ (T_eq / T_PT) * (g_*s(T_eq)/g_*s(T_PT))^(1/3)...
# More accurately: s = (2 pi^2 / 45) g_*s T^3, rho_DM / s = 0.44 eV = 4.4e-10 GeV!
s_GeV3 = (2.0 * np.pi**2 / 45.0) * g_star * T_PT**3
rho_DM_GeV4 = 4.4e-10 * s_GeV3
M_DM_hor_Msun = M_H_Msun * (rho_DM_GeV4 / rho_rad_GeV4)
print(f"  2) Causality / Horizon-Mass Killer at T_PT = {T_PT:.2f} GeV (g_*={g_star:.0f}):")
print(f"     Total radiation mass in Hubble horizon: M_H = {M_H_Msun:.4f} Msun (cannot even reach 1..100 Msun!)")
print(f"     TOTAL DARK MATTER mass in Hubble horizon: M_DM,hor = {M_DM_hor_Msun:.2e} Msun!")
print(f"     => Assembling a 1..100 Msun Fermi-Ball requires {1.0/M_DM_hor_Msun:.1e} to {100.0/M_DM_hor_Msun:.1e} CAUSALLY DISCONNECTED Hubble volumes!!")
# What T_PT is required for M_DM_hor = 1 Msun? M_DM_hor scales as T^(-3)!!
# Check: M_H ~ T^(-2), rho_DM/rho_rad ~ T^(-1) => M_DM_hor ~ T^(-3)!
T_req_1msun_MeV = T_PT * 1e3 * (M_DM_hor_Msun / 1.0)**(1.0 / 3.0)
print(f"     To causally enclose 1 Msun of DM requires T_PT <= {T_req_1msun_MeV:.3f} MeV (POST-BBN! Ruled out by BBN/CMB!)")

# 3. Post-formation halo merger rate of 10^(-11) Msun Fermi-balls (f_DM=1, rho_DM=0.4 GeV/cm^3, v=220 km/s)
M_small = M_DM_hor_Msun * MSUN
R_small = 6.054 * AU * np.sqrt(M_DM_hor_Msun)  # since R_s ~ M^(1/2)
rho_dm_si = 0.4e6 * GEV_TO_KG  # kg/m^3
n_small = rho_dm_si / M_small
sigma_geom = np.pi * (2.0 * R_small)**2
v_halo = 220e3
Gamma_merge_yr = n_small * sigma_geom * v_halo * YEAR
N_mergers_Hubble = Gamma_merge_yr * 1.38e10
print(f"  3) Halo Merger Rate of M_DM,hor={M_DM_hor_Msun:.1e} Msun Fermi-balls (R={R_small/AU:.2e} AU):")
print(f"     Geometric collisions per Hubble time (13.8 Gyr) = {N_mergers_Hubble:.2e} (ZERO mergers! Cannot grow to 1 Msun!)")

# 4. Check self-gravity perturbation & BBN Delta N_eff
# For 1 Dirac dark fermion + 1 real scalar in thermal equilibrium at T_D/T_SM:
# Delta N_eff = (7/8 * 4 + 1) / (7/4) * (T_D/T_SM)^4 * (g_*s(nu)/g_*s(T_PT))^(4/3)...
# At T_D = T_SM decoupling at 1 GeV (g_*s = 75 -> 10.75 at BBN):
dNeff_Td_eq_T = (4.5 / 1.75) * (10.75 / 75.0)**(4.0 / 3.0)
print(f"  4) Dark-sector BBN/CMB Delta N_eff (1 Dirac + 1 scalar, decoupled at 1 GeV, T_D=T_SM): {dNeff_Td_eq_T:.3f} (survives if T_D <= T_SM & decoupled >1 GeV; hits bound if decoupled <200 MeV)")

# =============================================================================
# MISSION 1C: REALISTIC GAIA DR4 SNR FOR l=1 BOSON STAR (THE ONLY NON-RADIALLY STABLE l>0!)
# =============================================================================
print("\n[1C] REALISTIC GAIA DR4 1D-AL SNR FOR l=1 BOSON STAR (m(x)=1-(1+2/3*s)*exp(-s), xi=1.5):")
# At real Gaia DR4 shortlist bright targets: G=15.7 (sig_AL=0.28 mas, thE=2.1 mas) and G=17.26 (sig_AL=0.73 mas, thE=1.58 mas)
r0 = 1.5
xs_l1 = np.linspace(1e-7, 12.0, 6000)
s_l1 = (xs_l1 / r0)**2
m_l1 = 1.0 - (1.0 + (2.0 / 3.0) * s_l1) * np.exp(-s_l1)
u_l1 = xs_l1 - m_l1 / xs_l1
dxdu_l1 = np.gradient(xs_l1, u_l1)
A_l1_tab = (xs_l1 / u_l1) * dxdu_l1
dc_l1_tab = xs_l1 - u_l1
g_l1_tab = dc_l1_tab / u_l1
print(f"  l=1 boson star (r0=1.5): g(0)={g_l1_tab[1]:.4f}, max(g)={np.max(g_l1_tab):.4f}, Heart-Dip={(1-g_l1_tab[1]/np.max(g_l1_tab))*100:.1f}%, A(0)={A_l1_tab[1]:.3f}, max(dc)={np.max(dc_l1_tab):.3f} thE")
# Compare astrometric difference vs best-rescaled PSPL over 60 Gaia AL epochs at G=15.7 (thE=2.1, sig_AL=0.28) and G=17.3 (thE=1.58, sig_AL=0.73)
rng = np.random.default_rng(42)
t_ep = np.sort(rng.uniform(-1000, 1000, 60))
psi_ep = rng.uniform(0, np.pi, 60)
for lbl, tE_v, u0_v, thE_v, sig_AL_v in [
    ("Rank #6-like (G=15.7, tE=104d, thE=2.1 mas, sigAL=0.28)", 104.0, 0.40, 2.1, 0.28),
    ("Rank #7-like (G=17.3, tE=119d, thE=1.58 mas, sigAL=0.73)", 119.0, 0.44, 1.58, 0.73),
]:
    tau = t_ep / tE_v
    um = np.hypot(tau, u0_v)
    dc_true = np.interp(um, u_l1, dc_l1_tab)
    dc_pspl = um / (um**2 + 2.0)
    proj = (tau / um) * np.cos(psi_ep) + (u0_v / um) * np.sin(psi_ep)
    al_true = thE_v * dc_true * proj
    al_pspl = thE_v * dc_pspl * proj
    # Best-fit rescaled thE PSPL astrometry only
    sc = np.dot(al_true, al_pspl) / np.dot(al_pspl, al_pspl)
    dchi2_ast = float(np.sum(((al_true - sc * al_pspl) / sig_AL_v)**2))
    print(f"  {lbl}: 1D-AL astrom-only Delta_chi2(l=1 BS vs PSPL) = {dchi2_ast:.2f} (completely invisible if < 9!)")

# =============================================================================
# MISSION 2: REAL GAIA DR4 EPOCH PHOTOMETRY & ALL-SOURCE ASTROMETRY FORENSICS!
# =============================================================================
print("\n" + "=" * 90)
print("SEAT A4 ROUND 3 AUDIT — MISSION 2: REAL GAIA DR4 EPOCH PHOTOMETRY & 96-COL ASTROMETRY")
print("=" * 90)

with open(os.path.join(EPOCHS_DIR, "gaiadr4_top9_AllSourceAstrometry.csv"), "r", encoding="utf-8") as f:
    ast_rows = list(csv.DictReader(f))
with open(os.path.join(EPOCHS_DIR, "gaiadr4_top9_EpochPhotometry.csv"), "r", encoding="utf-8") as f:
    ep_rows = list(csv.DictReader(f))
with open(os.path.join(DATA_DIR, "gaiadr4_VariMicrolensing.csv"), "r", encoding="utf-8") as f:
    ml_map = {r["source_id"]: r for r in csv.DictReader(f)}

print(f"Loaded AllSourceAstrometry: {len(ast_rows)} sources, {len(ast_rows[0])} cols")
print(f"Loaded EpochPhotometry:     {len(ep_rows)} rows, cols = {list(ep_rows[0].keys())}")

def sf(r, k):
    v = r.get(k, "")
    return float(v) if v not in ("", "null", "NaN", "None", None) else float("nan")

# Print key diagnostic columns of AllSourceAstrometry!
ast_cols = list(ast_rows[0].keys())
print("Key AllSourceAstrometry diagnostic columns available:", [c for c in ast_cols if any(w in c for w in ["ruwe","ipd","excess","bp_rp","non_single","dup","gof","sigma","n_obs","trans","vis","class","var","mag","parallax"])])

print("\n[2A] 96-COLUMN AllSourceAstrometry BLEND / BINARY / INSTRUMENTAL ARTIFACT FORENSICS:")
for r in ast_rows:
    sid = r["source_id"]
    print(f"  source_id={sid} | raw_G={sf(r,'raw_g_mean_mag'):.2f} | plx={sf(r,'parallax'):+.3f}+-{sf(r,'parallax_error'):.3f} | spurious={r.get('spurious_class','')}")
    print(f"    RUWE={sf(r,'ruwe'):.3f} | ast_ex_noise={sf(r,'astrometric_excess_noise'):.3f} mas | ast_gof_al={sf(r,'astrometric_gof_al'):.2f} | n_al={r.get('astrometric_n_obs_al','')}")
    print(f"    ipd_multi={sf(r,'ipd_frac_multi_peak'):.1f}% (n_mp={r.get('matched_multi_peak_transits','')}) | ipd_harm={sf(r,'ipd_gof_harmonic_amplitude'):.4f} | ipd_odd={sf(r,'ipd_frac_odd_win'):.1f}% | ipd_higof={sf(r,'ipd_frac_high_gof'):.1f}% | blended_tr={r.get('blended_transits','')}/{r.get('matched_transits','')} | dup={r.get('duplicated_source','')} | sharing={r.get('source_ids_sharing_transits','')}")

# Group epoch photometry by source_id
ep_by_src = {}
for r in ep_rows:
    ep_by_src.setdefault(r["source_id"], []).append(r)

print("\n[2B] REAL EPOCH PHOTOMETRY FORENSICS (ASYMMETRY, CHROMATICITY BP-RP, MULTI-PEAK MORPHOLOGY):")
target_order = [
    "2032454944878107008",
    "6059400613544951552",
    "4050302358026285312",
    "4055680099471023616",
    "6028496189222706432",
    "4511290951726598656",
]
# Add any extra sources present in EpochPhotometry
for sid in ep_by_src:
    if sid not in target_order:
        target_order.append(sid)

# Detect exact column names in EpochPhotometry
ep_keys = list(ep_rows[0].keys())
print("  Exact EpochPhotometry schema:", ep_keys)

for sid in target_order:
    if sid not in ep_by_src:
        print(f"\n  *** {sid}: NOT IN EpochPhotometry! ***")
        continue
    rows = ep_by_src[sid]
    ml = ml_map.get(sid, {})
    tmax_cat = sf(ml, "paczynski2_tmax") if not math.isnan(sf(ml, "paczynski2_tmax")) else sf(ml, "paczynski0_tmax")
    tE_cat = sf(ml, "paczynski2_te") if not math.isnan(sf(ml, "paczynski2_te")) else sf(ml, "paczynski0_te")
    u0_cat = sf(ml, "paczynski2_u0")
    g0_cat = sf(ml, "paczynski0_g0")

    # Extract G, BP, RP time series (check whether long-format 'band' or wide-format columns!)
    if "band" in ep_keys:
        g_t, g_m, g_f, g_fe = [], [], [], []
        bp_t, bp_m, bp_fe = [], [], []
        rp_t, rp_m, rp_fe = [], [], []
        for r in rows:
            b = r["band"].strip().upper()
            t = sf(r, "time")
            m = sf(r, "mag")
            fl = sf(r, "flux")
            fle = sf(r, "flux_error")
            if math.isnan(t) or math.isnan(m):
                continue
            if b == "G":
                g_t.append(t); g_m.append(m); g_f.append(fl); g_fe.append(fle)
            elif b == "BP":
                bp_t.append(t); bp_m.append(m); bp_fe.append(fle / fl * 1.0857 if fl > 0 else 0.05)
            elif b == "RP":
                rp_t.append(t); rp_m.append(m); rp_fe.append(fle / fl * 1.0857 if fl > 0 else 0.05)
    else:
        # Wide format: g_obs_time, g_mag, g_flux, g_flux_error, bp_obs_time, bp_mag, rp_obs_time, rp_mag
        g_t, g_m, g_f, g_fe, bp_t, bp_m, bp_fe, rp_t, rp_m, rp_fe = [], [], [], [], [], [], [], [], [], []
        for r in rows:
            tg, mg, fg, fge = sf(r, "g_obs_time"), sf(r, "g_mag"), sf(r, "g_flux"), sf(r, "g_flux_error")
            if not math.isnan(tg) and not math.isnan(mg) and not math.isnan(fg):
                g_t.append(tg); g_m.append(mg); g_f.append(fg); g_fe.append(fge)
            tb, mb, fb, fbe = sf(r, "bp_obs_time"), sf(r, "bp_mag"), sf(r, "bp_flux"), sf(r, "bp_flux_error")
            if not math.isnan(tb) and not math.isnan(mb) and fb > 0:
                bp_t.append(tb); bp_m.append(mb); bp_fe.append(fbe / fb * 1.0857)
            tr, mr, fr, fre = sf(r, "rp_obs_time"), sf(r, "rp_mag"), sf(r, "rp_flux"), sf(r, "rp_flux_error")
            if not math.isnan(tr) and not math.isnan(mr) and fr > 0:
                rp_t.append(tr); rp_m.append(mr); rp_fe.append(fre / fr * 1.0857)

    g_t, g_m, g_f, g_fe = map(np.array, (g_t, g_m, g_f, g_fe))
    ord_g = np.argsort(g_t)
    g_t, g_m, g_f, g_fe = g_t[ord_g], g_m[ord_g], g_f[ord_g], g_fe[ord_g]

    bp_t, bp_m, bp_fe = map(np.array, (bp_t, bp_m, bp_fe))
    rp_t, rp_m, rp_fe = map(np.array, (rp_t, rp_m, rp_fe))

    # Align tmax_cat if BJD offset differs (Gaia epoch time is BJD - 2455197.5)
    t_med = np.median(g_t)
    if abs(tmax_cat - t_med) > 2000:
        # Check if tmax_cat has 2455197.5 offset or JD offset
        tmax_use = g_t[np.argmin(g_m)]
    else:
        tmax_use = tmax_cat

    # Baseline (|t - tmax| > max(3*tE, 150))
    base_mask = np.abs(g_t - tmax_use) > max(2.5 * tE_cat, 150.0)
    if np.sum(base_mask) < 5:
        # Use faintest 40% as baseline
        base_mask = g_m >= np.percentile(g_m, 60)
    g_base = float(np.median(g_m[base_mask]))
    g_base_rms = float(np.std(g_m[base_mask]))
    f_base = float(np.median(g_f[base_mask]))
    A_obs = g_f / f_base
    A_err = g_fe / f_base
    dG = g_base - g_m  # positive = brightening!

    # Peak & core counts
    idx_pk = int(np.argmax(dG))
    t_pk = float(g_t[idx_pk])
    dG_max = float(dG[idx_pk])
    A_max = float(A_obs[idx_pk])
    n_in_1tE = int(np.sum(np.abs(g_t - tmax_use) < tE_cat))
    n_bright = int(np.sum(dG > 0.15))

    # 1. TIME-ASYMMETRY TEST around tmax_use (and around t_pk):
    # Match pre-event and post-event points in symmetric |dt| bins or mirror interpolation!
    pre_m = (g_t < tmax_use) & (g_t > tmax_use - 2.5 * tE_cat)
    post_m = (g_t > tmax_use) & (g_t < tmax_use + 2.5 * tE_cat)
    # Mirror-interpolated asymmetry: evaluate post-event curve at t_mirror = 2*tmax - t_pre
    asym_vals = []
    if np.sum(pre_m) >= 2 and np.sum(post_m) >= 2:
        dt_pre = tmax_use - g_t[pre_m]
        dt_post = g_t[post_m] - tmax_use
        ord_post = np.argsort(dt_post)
        for dt_v, A_pre_v, e_pre_v in zip(dt_pre, A_obs[pre_m], A_err[pre_m]):
            if dt_post[ord_post[0]] <= dt_v <= dt_post[ord_post[-1]]:
                A_post_interp = float(np.interp(dt_v, dt_post[ord_post], A_obs[post_m][ord_post]))
                asym_vals.append((dt_v, A_pre_v, A_post_interp, (A_pre_v - A_post_interp) / max(A_pre_v, A_post_interp)))
    max_rel_asym = max([abs(v[3]) for v in asym_vals]) if asym_vals else float("nan")
    # Also test optimal t0 symmetry (minimize sum |A_pre - A_post| by shifting t0 +/- 0.5 tE!)
    best_sym_asym = max_rel_asym
    best_t0_sym = tmax_use
    for t0_try in np.linspace(tmax_use - 0.5 * tE_cat, tmax_use + 0.5 * tE_cat, 41):
        pr = (g_t < t0_try) & (g_t > t0_try - 2.0 * tE_cat)
        po = (g_t > t0_try) & (g_t < t0_try + 2.0 * tE_cat)
        if np.sum(pr) >= 3 and np.sum(po) >= 3:
            dt1, dt2 = t0_try - g_t[pr], g_t[po] - t0_try
            op = np.argsort(dt2)
            av = []
            for d1, a1 in zip(dt1, A_obs[pr]):
                if dt2[op[0]] <= d1 <= dt2[op[-1]]:
                    a2 = float(np.interp(d1, dt2[op], A_obs[po][op]))
                    av.append(abs(a1 - a2) / max(a1, a2))
            if len(av) >= 3 and max(av) < best_sym_asym:
                best_sym_asym = max(av)
                best_t0_sym = t0_try

    # 2. CHROMATICITY TEST: Match BP and RP epochs within 0.05 d of G epochs!
    col_dG, col_bprp, col_err = [], [], []
    for tg, dg_v in zip(g_t, dG):
        ib = np.where(np.abs(bp_t - tg) < 0.05)[0]
        ir = np.where(np.abs(rp_t - tg) < 0.05)[0]
        if len(ib) > 0 and len(ir) > 0:
            c_val = bp_m[ib[0]] - rp_m[ir[0]]
            c_e = math.hypot(bp_fe[ib[0]], rp_fe[ir[0]])
            col_dG.append(dg_v); col_bprp.append(c_val); col_err.append(max(c_e, 0.005))
    col_dG, col_bprp, col_err = map(np.array, (col_dG, col_bprp, col_err))
    if len(col_dG) >= 6:
        # Weighted linear regression: (BP-RP) = c0 + slope * dG  (chromaticity = slope != 0!)
        w = 1.0 / col_err**2
        X = np.vstack([np.ones_like(col_dG), col_dG]).T
        cov_c = np.linalg.pinv((X.T * w) @ X)
        beta_c = cov_c @ ((X.T * w) @ col_bprp)
        slope_c = float(beta_c[1])
        slope_err = float(np.sqrt(max(cov_c[1, 1], 1e-12)))
        chrom_sig = slope_c / slope_err
        # Also baseline vs bright mean color shift
        cb_mask = col_dG < 0.08
        ce_mask = col_dG > max(0.20, 0.3 * dG_max)
        if np.sum(cb_mask) >= 3 and np.sum(ce_mask) >= 2:
            dcol_ev = float(np.median(col_bprp[ce_mask]) - np.median(col_bprp[cb_mask]))
        else:
            dcol_ev = float("nan")
    else:
        slope_c, slope_err, chrom_sig, dcol_ev = float("nan"), float("nan"), float("nan"), float("nan")

    # 3. Direct Blended-PSPL Fit to REAL G-band flux curve!
    def pspl_g_chi2(p):
        t0, lu0, ltE, lfs = p
        u0m, tEm = math.exp(lu0), math.exp(ltE)
        if u0m > 5.0 or tEm < 3.0 or tEm > 1500.0:
            return 1e12
        fsm = 1.0 / (1.0 + math.exp(-max(-20, min(20, lfs))))
        u = np.hypot((g_t - t0) / tEm, u0m)
        A_m = (u**2 + 2.0) / (u * np.sqrt(u**2 + 4.0))
        F_m = fsm * A_m + (1.0 - fsm)
        return float(np.sum(((A_obs - F_m) / A_err)**2))

    res_p = minimize(pspl_g_chi2, [t_pk, math.log(max(abs(u0_cat), 0.15)), math.log(max(tE_cat, 20.0)), 1.0],
                     method="Nelder-Mead", options={"maxiter": 2500})
    p_chi2_dof = res_p.fun / max(len(g_t) - 4, 1)

    print(f"\n  === TARGET {sid} (G_base={g_base:.3f} +- rms {g_base_rms:.3f}, N_G={len(g_t)}, N_in_1tE={n_in_1tE}, N_bright={n_bright}) ===")
    print(f"    Catalog: tmax={tmax_cat:.1f}, tE={tE_cat:.1f}d, u0_p2={u0_cat:.3f}, p2_chi2={sf(ml,'paczynski2_chi2_dof'):.2f}, p3_chi2={sf(ml,'paczynski3_chi2_dof'):.2f}, thE={sf(ml,'paczynski3_einstein_radius'):+.2f}")
    print(f"    Real Peak: t_pk={t_pk:.2f} (dt from tmax_cat = {t_pk - tmax_use:+.1f}d), dG_max={dG_max:.3f} mag (A_max={A_max:.2f})")
    print(f"    Symmetry test: max rel asym around tmax_cat = {max_rel_asym*100:.1f}%, best shifted-t0 (t0={best_t0_sym:.1f}) max rel asym = {best_sym_asym*100:.1f}%")
    print(f"    Chromaticity d(BP-RP)/d(dG) = {slope_c:+.4f} +- {slope_err:.4f} ({chrom_sig:+.1f} sigma!), median d(BP-RP)_event = {dcol_ev:+.3f} mag (N_col={len(col_dG)})")
    print(f"    Direct Blended-PSPL fit to raw G-flux: chi2/dof = {p_chi2_dof:.2f} (u0={math.exp(res_p.x[1]):.3f}, tE={math.exp(res_p.x[2]):.1f}d, fs={1/(1+math.exp(-res_p.x[3])):.3f})")

    # Print time-ordered in-event light curve epochs for detailed morphological inspection!
    ev_mask = np.abs(g_t - t_pk) < max(1.8 * tE_cat, 100.0)
    ev_idx = np.where(ev_mask)[0]
    if len(ev_idx) > 0:
        print(f"    In-event epochs ({len(ev_idx)} transits within +-1.8 tE of peak) [dt_pk(d), G, dG(mag), A_obs, BP-RP]:")
        # Print up to 35 epochs, showing full structure (especially for 2032454944878107008!)
        step = 1 if len(ev_idx) <= 45 else 2
        for k in ev_idx[::step]:
            ib = np.where(np.abs(bp_t - g_t[k]) < 0.05)[0]
            ir = np.where(np.abs(rp_t - g_t[k]) < 0.05)[0]
            c_str = f"{bp_m[ib[0]] - rp_m[ir[0]]:+.3f}" if (len(ib) > 0 and len(ir) > 0) else "  nan "
            print(f"      dt={g_t[k]-t_pk:+7.2f}d | G={g_m[k]:6.3f} | dG={dG[k]:+6.3f} | A={A_obs[k]:6.2f}+-{A_err[k]:.3f} | BP-RP={c_str}")
