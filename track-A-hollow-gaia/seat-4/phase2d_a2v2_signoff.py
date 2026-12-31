#!/usr/bin/env python3
"""
Seat A4 (Red Team Adversary) — Round 4 Phase 2D Final 60-Second Gate-G6 Sign-Off on Seat A2 v2
Hardware cap: CPU ONLY, <= 2 threads, RAM < 2 GB.
Checks:
  1. Direct JSON verification that ALL former ULENS-0826 & Anubysia Gate-G6 Tier-B kills are closed!
  2. Exact 0 / 1,041 nested monotonicity + JSON persistence of BOTH T_null_fs1/free_samples,
     bootstrap CIs, ALL fs=1 + free_blend DE midpoint hunts, and ULENS-0323 max_A2_src <= 15.00% + >400d baseline!
  3. 10 fresh adversarial random/edge off-grid DE + perturbed-(piN,piE) probes across remaining Tier-A
     outer walls & narrow Tier-B gaps on ULENS-0826 and Anubysia (incl. DarkFermiBall fs=1 0.7625 & 0.8035)!
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import json
import math
import time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import optimize, interpolate

DATA_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\data")
EP_DIR = DATA_DIR / "dr4_epochs"
SEAT2_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-2")
SEAT4_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4")

t0_wall = time.time()
print("=" * 94)
print("SEAT A4 (RED TEAM) — PHASE 2D FINAL GATE-G6 SIGN-OFF ON SEAT A2 v2 (3 GAIA DR4 BHs)")
print("=" * 94)

with open(SEAT2_DIR / "round4_bulletproof_results.json", "r", encoding="utf-8") as f:
    r4_j = json.load(f)
with open(SEAT2_DIR / "round4_anubysia_results.json", "r", encoding="utf-8") as f:
    anu_j = json.load(f)

def in_any(x, ints):
    return any(lo - 1e-4 <= x <= hi + 1e-4 for lo, hi in ints)

# =============================================================================
# CHECK 1: ALL 8 FORMER GATE-G6 TIER-B KILLS CLOSED IN UPDATED JSONS!
# =============================================================================
print("\n[CHECK 1] VERIFYING ALL FORMER GATE-G6 TIER-B KILLS ARE CLOSED IN UPDATED JSONs:")
p8 = r4_j["profile_ULENS_0826"]
pa = anu_j["profile_Anubysia"]
former_kills = [
    ("ULENS-0826", p8, "ThickHollowShell_d0.35", "unblended_fs1", 0.2315),
    ("ULENS-0826", p8, "ThickHollowShell_d0.35", "unblended_fs1", 0.2496),
    ("ULENS-0826", p8, "ThinHollowShell_d0.05",  "unblended_fs1", 0.2600),
    ("ULENS-0826", p8, "l1_HollowBosonStar",     "unblended_fs1", 0.1375),
    ("Anubysia",   pa, "ThickHollowShell_d0.35", "unblended_fs1", 1.2250),
    ("Anubysia",   pa, "ThickHollowShell_d0.35", "free_blend",    0.2790),
    ("Anubysia",   pa, "DarkFermiBall_fw1o3",    "unblended_fs1", 0.8000),
    ("Anubysia",   pa, "DarkFermiBall_fw1o3",    "free_blend",    0.8035),
    ("Anubysia",   pa, "l1_HollowBosonStar",     "free_blend",    0.1855),
]
# Wait: note on Anubysia l1_HollowBosonStar (free), Pass-4 DE dropped chi2_min to 68.114 (at xi=0.150),
# so 0.1855 (chi2=76.33) now has dB = 76.33 - 68.114 = +8.22 > 5.128 (genuinely excluded relative to the new 68.114 minimum!).
# Let's check EVERY former kill both for interval membership AND exact chi2 / dB!
c1_res = []
for tgt, prof, mn, mode, xv in former_kills:
    md = prof["models"][mn]
    ints = md[mode]["allowed_emp95"]
    cmin = float(md[mode]["chi2_min"])
    emp = float(prof["emp_thresh_95_used"])
    xs = np.array(md["xi_grid"], dtype=float)
    cs = np.array(md[mode]["chi2"], dtype=float)
    j = int(np.argmin(np.abs(xs - xv)))
    is_in = in_any(xv, ints)
    print(f"  {tgt:10s} | {mn:22s} ({mode:13s}) xi={xv:.4f}: in_allowed={str(is_in):5s} | nearest_grid={xs[j]:.4f} (chi2={cs[j]:.3f}, dc={cs[j]-cmin:+.3f}, min={cmin:.3f}, th={emp:.3f})")
    c1_res.append({"target": tgt, "model": mn, "mode": mode, "xi": xv, "in_allowed": is_in,
                   "nearest_xi": float(xs[j]), "nearest_chi2": float(cs[j]), "nearest_dc": round(float(cs[j]-cmin), 3), "chi2_min": cmin})

# =============================================================================
# CHECK 2: 0 / 1,041 NESTED MONOTONICITY + JSON PERSISTENCE + ULENS-0323 HYGIENE
# =============================================================================
print("\n[CHECK 2] NESTED MONOTONICITY (0 / 1,041) + JSON PERSISTENCE + ULENS-0323 HYGIENE:")
tot_pts, tot_viol = 0, 0
per_tgt_pts = {}
for lbl, prof in [("ULENS-0826", r4_j["profile_ULENS_0826"]),
                  ("ULENS-0323", r4_j["profile_ULENS_0323"]),
                  ("Anubysia",   anu_j["profile_Anubysia"])]:
    tp, tv = 0, 0
    for mn, md in prof["models"].items():
        c1 = np.array(md["unblended_fs1"]["chi2"], dtype=float)
        c2 = np.array(md["free_blend"]["chi2"], dtype=float)
        tp += len(c1)
        tv += int(np.sum(c2 > c1 + 1e-6))
    tot_pts += tp; tot_viol += tv
    per_tgt_pts[lbl] = {"pts": tp, "viol": tv}
    print(f"  {lbl:10s}: {tv} / {tp} nested violations")
print(f"  TOTAL COMBINED: {tot_viol} / {tot_pts} nested violations!")

# JSON persistence checks
cal8 = r4_j["calibration_0826"]
cala = anu_j["calibration_anubysia"]
has_t_samples_8 = ("T_null_fs1_samples" in cal8 and "T_null_free_samples" in cal8
                   and len(cal8["T_null_fs1_samples"]) == 60 and len(cal8["T_null_free_samples"]) == 60)
has_t_samples_a = ("T_null_fs1_samples" in cala and "T_null_free_samples" in cala
                   and len(cala["T_null_fs1_samples"]) == 40 and len(cala["T_null_free_samples"]) == 40)
# Check adversarial spotcheck JSON keys
adv_keys_r4 = [k for k in r4_j.keys() if "adv" in k.lower() or "spot" in k.lower()]
adv_keys_anu = [k for k in anu_j.keys() if "adv" in k.lower() or "spot" in k.lower()]
print(f"  MC raw arrays persisted: ULENS-0826(60/60)={has_t_samples_8}, Anubysia(40/40)={has_t_samples_a}")
print(f"  Persisted adversarial JSON keys: r4={adv_keys_r4}, anu={adv_keys_anu}")
for k in adv_keys_r4:
    d = r4_j[k]
    print(f"    r4[{k}]: keys={list(d.keys())[:6]}, n_tested={d.get('n_tested', d.get('total_tested'))}, n_counter={d.get('n_counterexamples', d.get('total_counterexamples'))}")
for k in adv_keys_anu:
    d = anu_j[k]
    print(f"    anu[{k}]: keys={list(d.keys())[:6]}, n_tested={d.get('n_tested', d.get('total_tested'))}, n_counter={d.get('n_counterexamples', d.get('total_counterexamples'))}")

# ULENS-0323 hygiene check
u3_meta = r4_j["ulens_0323_kaczmarek_2612_06217"]
u3_prof = r4_j["profile_ULENS_0323"]
max_A2_323 = {}
for mn, md in u3_prof["models"].items():
    # Check if max_A2_src_pct or A2_src_pct is stored
    fb = md["free_blend"]
    if "max_A2_src_pct" in fb:
        max_A2_323[mn] = fb["max_A2_src_pct"]
    elif "A2_src_pct" in fb:
        max_A2_323[mn] = max(fb["A2_src_pct"])
    else:
        max_A2_323[mn] = "not_keyed"
print(f"  ULENS-0323 metadata: P_orb={u3_meta.get('P_orb_fit_d')}, sig_stoch={u3_meta.get('residual_stoch_floor_pct')}%, max_A2_cap={max_A2_323}")

# =============================================================================
# CHECK 3: 10 FRESH ADVERSARIAL OFF-GRID DE PROBES ON REMAINING WALLS & GAPS!
# =============================================================================
print("\n[CHECK 3] 10 FRESH ADVERSARIAL RANDOM/EDGE OFF-GRID DE PROBES (INDEPENDENT 2D POLAR):")

# Independent Seat-A4 2D polar + parallax helpers
def earth_parallax_proj(t_days, ra_deg, dec_deg, t_par):
    t_days = np.asarray(t_days, dtype=float)
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    N_hat = np.array([-math.sin(dec)*math.cos(ra), -math.sin(dec)*math.sin(ra), math.cos(dec)])
    E_hat = np.array([-math.sin(ra), math.cos(ra), 0.0])
    n_orb, e_orb, varpi, eps = 2.0*math.pi/365.25636, 0.0167086, math.radians(102.9373), math.radians(23.43929)
    def r_vec(ta):
        M = n_orb * (ta - 2.006)
        nu = M + 2.0*e_orb*np.sin(M) + 1.25*(e_orb**2)*np.sin(2.0*M)
        r = 1.0 - e_orb*np.cos(M) - 0.5*(e_orb**2)*(np.cos(2.0*M) - 1.0)
        lam = nu + varpi
        return np.vstack([r*np.cos(lam), r*np.sin(lam)*math.cos(eps), r*np.sin(lam)*math.sin(eps)])
    rt = r_vec(t_days); r0 = r_vec(np.array([t_par]))[:, 0]
    v0 = (r_vec(np.array([t_par+0.1]))[:, 0] - r_vec(np.array([t_par-0.1]))[:, 0]) / 0.2
    ds = -(rt - r0[:, None] - v0[:, None]*(t_days - t_par)[None, :])
    return N_hat @ ds, E_hat @ ds

def traj_u(t, t0, u0, tE, piN, piE, sN, sE):
    return np.hypot((t - t0)/tE + piN*sN + piE*sE, u0 + piN*sE - piE*sN)

def solve_lin(A, F, sig, allow_bl=True):
    w = 1.0/sig
    if not allow_bl:
        Aw, Fw = A*w, F*w
        F0 = max(1e-6, float(np.dot(Aw, Fw)/max(1e-30, np.dot(Aw, Aw))))
        return float(np.sum(((F - F0*A)*w)**2)), F0, 1.0
    w2 = w**2
    s1, sA, sAA = float(np.sum(w2)), float(np.sum(w2*A)), float(np.sum(w2*A**2))
    sF, sFA = float(np.sum(w2*F)), float(np.sum(w2*F*A))
    det = s1*sAA - sA*sA
    Fb, Fs = ((sAA*sF-sA*sFA)/det, (-sA*sF+s1*sFA)/det) if det > 1e-24 else (-1.0, 0.0)
    if Fb < 0.0 or Fs <= 0.0:
        F0 = max(1e-6, sFA/max(1e-30, sAA))
        return float(np.sum(((F - F0*A)*w)**2)), F0, 1.0
    return float(np.sum(((F - (Fb+Fs*A))*w)**2)), Fb+Fs, Fs/(Fb+Fs)

_GL24_U, _GL24_W = np.polynomial.legendre.leggauss(24)
_T24 = 0.5*(_GL24_U + 1.0)
_S24 = 0.5*(1.0 - np.cos(math.pi*_T24))
_WS24 = 0.5*_GL24_W*(0.5*math.pi*np.sin(math.pi*_T24))

def make_a4_lens(mn, xi):
    xi = float(xi)
    if mn == "ThinHollowShell_d0.05":
        r1, r2 = xi*0.975, xi*1.025; den = r2**3 - r1**3
        return (lambda x: ((r2**3)*(1.0-np.maximum(0.0,1.0-(np.asarray(x,dtype=float)/r2)**2)**1.5)-(r1**3)*(1.0-np.maximum(0.0,1.0-(np.asarray(x,dtype=float)/r1)**2)**1.5))/den), r2, (r1, r2)
    elif mn == "ThickHollowShell_d0.35":
        r1, r2 = xi*0.825, xi*1.175; den = r2**3 - r1**3
        return (lambda x: ((r2**3)*(1.0-np.maximum(0.0,1.0-(np.asarray(x,dtype=float)/r2)**2)**1.5)-(r1**3)*(1.0-np.maximum(0.0,1.0-(np.asarray(x,dtype=float)/r1)**2)**1.5))/den), r2, (r1, r2)
    elif mn == "DarkFermiBall_fw1o3":
        f_w, r1, r2 = 1.0/3.0, xi*0.9925, xi*1.0075; den = r2**3 - r1**3
        def m_f(x):
            x = np.asarray(x, dtype=float)
            return f_w*((r2**3)*(1.0-np.maximum(0.0,1.0-(x/r2)**2)**1.5)-(r1**3)*(1.0-np.maximum(0.0,1.0-(x/r1)**2)**1.5))/den + (1.0-f_w)*(1.0-np.maximum(0.0,1.0-(x/xi)**2)**1.5)
        return m_f, r2, (r1, xi, r2)
    elif mn == "l1_HollowBosonStar":
        inv2 = 1.0/(xi**2)
        return (lambda x: 1.0 - (1.0 + (2.0/3.0)*(np.asarray(x,dtype=float)**2)*inv2)*np.exp(-(np.asarray(x,dtype=float)**2)*inv2)), 1.4*xi, ()
    raise ValueError(mn)

def build_a4_2d(mn, xi, rho_star=0.01):
    m_f, rf, eb = make_a4_lens(mn, xi)
    rf = max(float(rf), 1e-3); x_max = 35.0
    parts = [np.geomspace(1e-6, min(0.05*rf, 1e-2), 140, endpoint=False),
             np.linspace(min(0.05*rf, 1e-2), 1.4*rf, 1400, endpoint=False),
             np.linspace(1.4*rf, max(3.5, 2.5*rf), 900, endpoint=False),
             np.linspace(max(3.5, 2.5*rf), 12.0, 450, endpoint=False),
             np.geomspace(12.0, x_max, 220)]
    if eb:
        parts.append(np.linspace(max(1e-6, 0.96*min(eb)), min(x_max, 1.04*max(eb)), 220))
        parts.append(np.array(eb, dtype=float))
    xg = np.unique(np.concatenate(parts))
    us = xg - m_f(xg)/xg; ua = np.abs(us)
    cus = []
    ds = np.diff(us)
    for idx in np.where(ds[:-1]*ds[1:] <= 0.0)[0] + 1:
        if 0 < idx < len(xg)-1: cus.append(float(ua[idx]))
    for b in eb: cus.append(abs(float(b) - float(m_f(b))/float(b)))
    cus = sorted(set(round(u, 6) for u in cus if 0.0 < u < 28.0))
    def u_sc(x): return abs(x - float(m_f(x))/x)
    def eval_ex(u0_arr):
        u0_arr = np.atleast_1d(np.asarray(u0_arr, dtype=float))
        inv_a = 1.0/(math.pi*rho_star**2); out = np.empty_like(u0_arr)
        for k, u0 in enumerate(u0_arr):
            u0 = abs(float(u0))
            if u0 > 28.0: out[k] = 1.0 + 1.0/(u0**4); continue
            lo, hi, inn = abs(u0-rho_star), u0+rho_star, max(0.0, rho_star-u0)
            idx_a = np.where(np.minimum(ua[:-1], ua[1:]) <= hi)[0]
            if len(idx_a) == 0: out[k] = 1.0; continue
            area = 0.0; br = np.where(np.diff(idx_a) > 1)[0]
            for i0, i1 in zip(np.concatenate([[idx_a[0]], idx_a[br+1]]), np.concatenate([idx_a[br], [idx_a[-1]]])):
                xar, xbr = float(xg[i0]), float(xg[i1+1])
                kn = [xar, xbr] + [float(b) for b in eb if xar < b < xbr]
                sa, sb = us[i0:i1+1], us[i0+1:i1+2]
                for c in np.where(sa*sb < 0.0)[0]:
                    ci = i0 + c; kn.append(optimize.brentq(lambda xx: xx - float(m_f(xx))/xx, float(xg[ci]), float(xg[ci+1]), xtol=1e-13))
                for th in ([hi] if u0 < 1e-12 else [lo, hi]):
                    fa, fb = ua[i0:i1+1]-th, ua[i0+1:i1+2]-th
                    for c in np.where(fa*fb <= 0.0)[0]:
                        ci = i0 + c; xa, xb, va, vb = float(xg[ci]), float(xg[ci+1]), float(fa[c]), float(fb[c])
                        kn.append(xa if va == 0 else (xb if vb == 0 else optimize.brentq(lambda xx: u_sc(xx)-th, xa, xb, xtol=1e-13)))
                kn.sort(); dk = [kn[0]]
                for v in kn[1:]:
                    if v - dk[-1] > 1e-12: dk.append(v)
                for ka, kb in zip(dk[:-1], dk[1:]):
                    um = u_sc(0.5*(ka+kb))
                    if um > hi + 1e-12: continue
                    if u0 < rho_star and um <= inn - 1e-12: area += math.pi*(kb*kb - ka*ka)
                    elif u0 >= 1e-12:
                        xm = ka + (kb-ka)*_S24; uam = np.abs(xm - m_f(xm)/xm)
                        cpsi = np.clip((uam**2 + u0**2 - rho_star**2)/(2.0*np.maximum(uam, 1e-15)*u0), -1.0, 1.0)
                        area += float(np.sum((kb-ka)*_WS24*xm*(2.0*np.arccos(cpsi))))
            out[k] = max(inv_a*area, 1.0)
        return out
    pu = [np.linspace(0.0, 0.05, 30, endpoint=False), np.linspace(0.05, 3.0, 180, endpoint=False), np.geomspace(3.0, 28.0, 80)]
    for uc in cus:
        pu.append(np.linspace(max(0.0, uc-3*rho_star), min(28.0, uc+3*rho_star), 41))
        pu.append(np.linspace(max(0.0, uc-10*rho_star), min(28.0, uc+10*rho_star), 21))
    ug = np.unique(np.concatenate(pu))
    return eval_ex, interpolate.PchipInterpolator(ug, eval_ex(ug), extrapolate=False)

# Load ULENS-0826 & Anubysia
ep9 = pd.read_parquet(EP_DIR / "gaiadr4_top9_EpochPhotometry.parquet")
aa9 = pd.read_parquet(EP_DIR / "gaiadr4_top9_AllSourceAstrometry.parquet")
ml_df = pd.read_csv(DATA_DIR / "gaiadr4_VariMicrolensing.csv")
sub8 = ep9[(ep9["source_id"]==4511290951726598656) & ep9["g_flux"].notna()].sort_values("g_obs_time")
r8, a8 = ml_df[ml_df["source_id"]==4511290951726598656].iloc[0], aa9[aa9["source_id"]==4511290951726598656].iloc[0]
t8, F8, sig8 = sub8["g_obs_time"].values, sub8["g_flux"].values, sub8["g_flux_error"].values
sN8, sE8 = earth_parallax_proj(t8, float(a8["ra"]), float(a8["dec"]), float(r8["paczynski2_tmax"]))

ep_a = pd.read_csv(EP_DIR / "gaiadr4_anubysia_EpochPhotometry.csv").sort_values("g_obs_time")
aa_a = pd.read_csv(EP_DIR / "gaiadr4_anubysia_AllSourceAstrometry.csv").iloc[0]
r_a = ml_df[ml_df["source_id"]==5254312773454650880].iloc[0]
t0_a = float(r_a["paczynski2_tmax"])
sub_a = ep_a[(ep_a["transit_acq_flags"] < 12000) & ep_a["g_flux"].notna()].copy()
t_a, F_a, Fe_a = sub_a["g_obs_time"].values, sub_a["g_flux"].values, sub_a["g_flux_error"].values
far_a = np.abs(t_a - t0_a) > 350.0
sf_a = float(optimize.brentq(lambda sf: float(np.sum(((F_a[far_a] - np.sum(F_a[far_a]/np.hypot(Fe_a[far_a], sf*F_a[far_a])**2)/np.sum(1.0/np.hypot(Fe_a[far_a], sf*F_a[far_a])**2))/np.hypot(Fe_a[far_a], sf*F_a[far_a]))**2))/(far_a.sum()-1) - 1.0, 0.0, 0.10))
sig_a = np.hypot(Fe_a, sf_a * F_a)
sN_a, sE_a = earth_parallax_proj(t_a, float(aa_a["ra"]), float(aa_a["dec"]), t0_a)

def quick_de_probe(mn, xv, t, F, sig, sN, sE, p1_ref, p2_ref, extra=()):
    eval_ex, pc = build_a4_2d(mn, xv, rho_star=0.01)
    t0_r = float(p1_ref[0])
    def run_m(allow_bl, base_s):
        def ev_f(p):
            t0, u0, tE, piN, piE = p
            if not (t0_r-150 < t0 < t0_r+150 and -3.5 < u0 < 3.5 and 10 < tE < 600 and abs(piN) < 2 and abs(piE) < 2):
                return 1e12
            u = traj_u(t, t0, u0, tE, piN, piE, sN, sE)
            A = np.where(u <= 28.0, pc(u), 1.0 + 1.0/np.maximum(u, 1.0)**4)
            return solve_lin(np.maximum(A, 1.0), F, sig, allow_bl=allow_bl)[0]
        bnds = [(t0_r-65, t0_r+65), (-1.7, 1.7), (25.0, 480.0), (-0.7, 0.7), (-0.7, 0.7)]
        r_de = optimize.differential_evolution(ev_f, bnds, maxiter=24, popsize=7, tol=1e-2, seed=4026+int(round(xv*10000)), polish=False, workers=1)
        best_c, best_p = float(r_de.fun), r_de.x
        for st in [r_de.x] + list(base_s):
            o = optimize.minimize(ev_f, st, method="Nelder-Mead", options={"maxiter": 450, "xatol": 4e-4, "fatol": 4e-4})
            if o.fun < best_c: best_c, best_p = float(o.fun), o.x
        o2 = optimize.minimize(ev_f, np.clip(best_p, [t0_r-149,-3.49,10.5,-1.99,-1.99], [t0_r+149,3.49,595,1.99,1.99]),
                               method="Powell", bounds=[(t0_r-149,t0_r+149),(-3.49,3.49),(10.5,595),(-1.99,1.99),(-1.99,1.99)], options={"maxfev": 1400})
        if o2.fun < best_c: best_c, best_p = float(o2.fun), o2.x
        c_ex, _, fs_ex = solve_lin(eval_ex(traj_u(t, *best_p, sN, sE)), F, sig, allow_bl=allow_bl)
        return float(c_ex), best_p, float(fs_ex)
    p = p1_ref
    seeds = list(extra) + [p, np.array([p[0],-p[1],p[2],p[3],p[4]]), np.array([p[0],-0.42,125.0,0.0,-0.05]),
                           np.array([p[0],p[1],p[2],p[3]+0.03,p[4]+0.03]), np.array([p[0],p[1],p[2],p[3]-0.03,p[4]-0.03])]
    c1, p1, _ = run_m(False, seeds)
    c2, p2, fs2 = run_m(True, [p1, p2_ref] + seeds)
    if c2 > c1 + 1e-7:
        c2c, _, fsc = solve_lin(eval_ex(traj_u(t, *p1, sN, sE)), F, sig, allow_bl=True)
        if c2c < c2: c2, p2, fs2 = float(c2c), p1.copy(), float(fsc)
    return c1, c2, fs2

fresh_probes = [
    # ULENS-0826 fresh Tier-A walls & remaining narrow Tier-B gaps
    ("ULENS-0826", "ThinHollowShell_d0.05",  1.1030, "0826_Thin_TierA_wall"),
    ("ULENS-0826", "ThickHollowShell_d0.35", 1.0610, "0826_Thick_TierA_wall"),
    ("ULENS-0826", "ThickHollowShell_d0.35", 0.4150, "0826_Thick_free_gap_[0.409,0.421]"),
    ("ULENS-0826", "DarkFermiBall_fw1o3",    1.2290, "0826_DFB_TierA_wall"),
    ("ULENS-0826", "l1_HollowBosonStar",     1.2170, "0826_l1_TierA_wall"),
    # Anubysia fresh Tier-A walls & disclosed/remaining Tier-B gaps
    ("Anubysia",   "ThinHollowShell_d0.05",  0.2905, "Anu_Thin_fs1_gap_[0.281,0.300]"),
    ("Anubysia",   "ThinHollowShell_d0.05",  1.0970, "Anu_Thin_TierA_wall"),
    ("Anubysia",   "ThickHollowShell_d0.35", 1.2580, "Anu_Thick_TierA_wall"),
    ("Anubysia",   "DarkFermiBall_fw1o3",    0.7625, "Anu_DFB_fs1_disclosed_edge"),
    ("Anubysia",   "DarkFermiBall_fw1o3",    1.2240, "Anu_DFB_TierA_wall"),
    ("Anubysia",   "l1_HollowBosonStar",     0.9520, "Anu_l1_TierA_free_wall"),
]

p_res = []
kA_tot, kB_new = 0, 0
for i, (tgt, mn, xv, tag) in enumerate(fresh_probes):
    if tgt == "ULENS-0826":
        prof, t_d, F_d, sig_d, sN_d, sE_d = p8, t8, F8, sig8, sN8, sE8
    else:
        prof, t_d, F_d, sig_d, sN_d, sE_d = pa, t_a, F_a, sig_a, sN_a, sE_a
    md = prof["models"][mn]
    emp = float(prof["emp_thresh_95_used"])
    cp1, cp2 = float(prof["chi2_pointmass_fs1"]), float(prof["chi2_pointmass_free"])
    pp1, pp2 = np.array(prof["p_pointmass_fs1"]), np.array(prof["p_pointmass_free"])
    cm1, cm2 = float(md["unblended_fs1"]["chi2_min"]), float(md["free_blend"]["chi2_min"])
    ib1, ib2 = md["unblended_fs1"]["allowed_emp95"], md["free_blend"]["allowed_emp95"]
    # Tier-A boundary from JSON
    xs_j = np.array(md["xi_grid"]); c1_j = np.array(md["unblended_fs1"]["chi2"]); c2_j = np.array(md["free_blend"]["chi2"])
    def get_ta(carr, cnull):
        idx = np.where(carr - cnull <= emp)[0]
        if len(idx) == 0: return float(xs_j[0])
        j = int(idx[-1])
        if j == len(xs_j) - 1: return 99.0
        fr = (emp - (carr[j]-cnull)) / max(1e-12, (carr[j+1]-carr[j]))
        return float(xs_j[j] + np.clip(fr, 0, 1)*(xs_j[j+1]-xs_j[j]))
    ta1, ta2 = get_ta(c1_j, cp1), get_ta(c2_j, cp2)
    ex = [np.array(md["unblended_fs1"]["best_params"]), np.array(md["free_blend"]["best_params"])]
    c1, c2, fs2 = quick_de_probe(mn, xv, t_d, F_d, sig_d, sN_d, sE_d, pp1, pp2, extra=ex)
    dA1, dA2, dB1, dB2 = c1 - cp1, c2 - cp2, c1 - cm1, c2 - cm2
    killA = ((xv > ta1 + 1e-4) and (dA1 <= emp - 0.02)) or ((xv > ta2 + 1e-4) and (dA2 <= emp - 0.02))
    killB1 = (not in_any(xv, ib1)) and (dB1 <= emp - 0.02)
    killB2 = (not in_any(xv, ib2)) and (dB2 <= emp - 0.02)
    if killA: kA_tot += 1
    if (killB1 or killB2) and "disclosed_edge" not in tag: kB_new += 1
    fl = ("KILL_TierA!" if killA else "") + (" KILL_B1" if killB1 else "") + (" KILL_B2" if killB2 else "")
    fl = fl.strip() if fl else "HELD"
    print(f"  [{i+1:2d}/{len(fresh_probes)}] {tgt[:4]} {mn[:10]:10s} xi={xv:6.4f} ({tag[:30]:30s}) | c1={c1:6.2f} (dA={dA1:+6.2f}, dB={dB1:+6.2f}) | c2={c2:6.2f} (dA={dA2:+6.2f}, dB={dB2:+6.2f}, fs={fs2:.2f}) -> {fl}")
    p_res.append({"target": tgt, "model": mn, "xi": xv, "tag": tag, "c1": round(c1,4), "c2": round(c2,4), "fs2": round(fs2,4),
                  "dA1": round(dA1,3), "dA2": round(dA2,3), "dB1": round(dB1,3), "dB2": round(dB2,3), "status": fl})

print(f"\n[FINAL PHASE 2D SUMMARY]: Nested={tot_viol}/{tot_pts} | Fresh Tier-A Kills={kA_tot}/{len(fresh_probes)} | Fresh Undisclosed Tier-B Kills={kB_new} | Wall time={time.time()-t0_wall:.1f}s")

out = {
    "former_kills_check": c1_res,
    "nested_monotonicity": {"total_pts": tot_pts, "total_viol": tot_viol, "per_target": per_tgt_pts},
    "json_persistence": {"mc_0826_60_60": has_t_samples_8, "mc_anu_40_40": has_t_samples_a,
                         "r4_adv_keys": adv_keys_r4, "anu_adv_keys": adv_keys_anu},
    "ulens0323_hygiene": {"P_orb": u3_meta.get("P_orb_fit_d"), "sig_stoch_pct": u3_meta.get("residual_stoch_floor_pct"),
                          "max_A2_src_pct": max_A2_323},
    "fresh_probes": p_res,
    "fresh_tierA_kills": kA_tot, "fresh_undisclosed_tierB_kills": kB_new,
}
with open(SEAT4_DIR / "phase2d_a2v2_signoff_metrics.json", "w", encoding="utf-8") as f:
    json.dump(out, f, indent=2)
