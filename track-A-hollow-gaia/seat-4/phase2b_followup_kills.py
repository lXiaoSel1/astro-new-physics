#!/usr/bin/env python3
"""
Seat A4 (Red Team) — Surgical Follow-Up Probe on Phase 2B Anomalies (Self-contained, CPU-only, <=2 threads)
Checks:
  1. Exact anatomy of the 3 confirmed Tier-B Gate-G6 kills + A2's adjacent ON-GRID points
     (ThickHollowShell xi=0.230, 0.2325, 0.2495, 0.250; ThinHollowShell xi=0.260;
      l1_HollowBosonStar xi=0.09375, 0.135, 0.140) -> proves local-minimum trapping on A2's own grid!
  2. Deep wide-box probe of the suspicious ULENS-0826 ThickHollowShell free_blend shelf at xi in [1.26..1.35]
     (where A2 dropped to chi2_free = 116.71, fs = 0.054 at xi = 1.30!) + checking if any ultra-low-fs
     (fs ~ 0.01..0.15, tE up to 595 d, |u0| down to 0.005) basin breaks Tier A on ANY of the 4 models!
  3. Exact intrinsic ELL amplitude check at ULENS-0323 minimum-fs grid point (DarkFermiBall xi=0.84, fs~0.05).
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

SEAT2_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-2")
SEAT4_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4")
DATA_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\data")
EP_DIR = DATA_DIR / "dr4_epochs"

t0_wall = time.time()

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
    rt = r_vec(t_days)
    r0 = r_vec(np.array([t_par]))[:, 0]
    v0 = (r_vec(np.array([t_par+0.1]))[:, 0] - r_vec(np.array([t_par-0.1]))[:, 0]) / 0.2
    ds = -(rt - r0[:, None] - v0[:, None]*(t_days - t_par)[None, :])
    return N_hat @ ds, E_hat @ ds

def traj_u(t, t0, u0, tE, piN, piE, sN, sE):
    return np.hypot((t - t0)/tE + piN*sN + piE*sE, u0 + piN*sE - piE*sN)

def make_a4_lens_funcs(model_name, xi):
    xi = float(xi)
    if model_name == "ThinHollowShell_d0.05":
        r1, r2 = xi*0.975, xi*1.025
        den = r2**3 - r1**3
        m_f = lambda x: ((r2**3)*(1.0 - np.maximum(0.0, 1.0-(np.asarray(x,dtype=float)/r2)**2)**1.5)
                         - (r1**3)*(1.0 - np.maximum(0.0, 1.0-(np.asarray(x,dtype=float)/r1)**2)**1.5)) / den
        return m_f, r2, (r1, r2)
    elif model_name == "ThickHollowShell_d0.35":
        r1, r2 = xi*0.825, xi*1.175
        den = r2**3 - r1**3
        m_f = lambda x: ((r2**3)*(1.0 - np.maximum(0.0, 1.0-(np.asarray(x,dtype=float)/r2)**2)**1.5)
                         - (r1**3)*(1.0 - np.maximum(0.0, 1.0-(np.asarray(x,dtype=float)/r1)**2)**1.5)) / den
        return m_f, r2, (r1, r2)
    elif model_name == "DarkFermiBall_fw1o3":
        f_w, r1, r2 = 1.0/3.0, xi*0.9925, xi*1.0075
        den = r2**3 - r1**3
        def m_f(x):
            x = np.asarray(x, dtype=float)
            mw = ((r2**3)*(1.0 - np.maximum(0.0, 1.0-(x/r2)**2)**1.5) - (r1**3)*(1.0 - np.maximum(0.0, 1.0-(x/r1)**2)**1.5))/den
            mc = 1.0 - np.maximum(0.0, 1.0-(x/xi)**2)**1.5
            return f_w*mw + (1.0-f_w)*mc
        return m_f, r2, (r1, xi, r2)
    elif model_name == "l1_HollowBosonStar":
        inv2 = 1.0/(xi**2)
        m_f = lambda x: 1.0 - (1.0 + (2.0/3.0)*(np.asarray(x,dtype=float)**2)*inv2)*np.exp(-(np.asarray(x,dtype=float)**2)*inv2)
        return m_f, 1.4*xi, ()
    raise ValueError(model_name)

_GL24_U, _GL24_W = np.polynomial.legendre.leggauss(24)
_T24 = 0.5*(_GL24_U + 1.0)
_S24 = 0.5*(1.0 - np.cos(math.pi*_T24))
_WS24 = 0.5*_GL24_W*(0.5*math.pi*np.sin(math.pi*_T24))

def build_a4_exact_2d(model_name, xi, rho_star=0.01):
    m_f, rf, extra_breaks = make_a4_lens_funcs(model_name, xi)
    rf = max(float(rf), 1e-3)
    x_max = 35.0
    parts = [
        np.geomspace(1e-6, min(0.05*rf, 1e-2), 160, endpoint=False),
        np.linspace(min(0.05*rf, 1e-2), 1.4*rf, 1600, endpoint=False),
        np.linspace(1.4*rf, max(3.5, 2.5*rf), 1000, endpoint=False),
        np.linspace(max(3.5, 2.5*rf), 12.0, 500, endpoint=False),
        np.geomspace(12.0, x_max, 250),
    ]
    if extra_breaks:
        b_lo, b_hi = min(extra_breaks), max(extra_breaks)
        parts.append(np.linspace(max(1e-6, 0.96*b_lo), min(x_max, 1.04*b_hi), 250))
        parts.append(np.array(extra_breaks, dtype=float))
    x_grid = np.unique(np.concatenate(parts))
    u_signed = x_grid - m_f(x_grid)/x_grid
    u_abs = np.abs(u_signed)
    caustic_us = []
    ds = np.diff(u_signed)
    for idx in np.where(ds[:-1]*ds[1:] <= 0.0)[0] + 1:
        if 0 < idx < len(x_grid)-1:
            caustic_us.append(float(u_abs[idx]))
    for b in extra_breaks:
        caustic_us.append(abs(float(b) - float(m_f(b))/float(b)))
    caustic_us = sorted(set(round(u, 6) for u in caustic_us if 0.0 < u < 28.0))

    def u_sc(x):
        return abs(x - float(m_f(x))/x)

    def eval_ex(u0_arr):
        u0_arr = np.atleast_1d(np.asarray(u0_arr, dtype=float))
        inv_a = 1.0/(math.pi*rho_star**2)
        out = np.empty_like(u0_arr)
        for k, u0 in enumerate(u0_arr):
            u0 = abs(float(u0))
            if u0 > 28.0:
                out[k] = 1.0 + 1.0/(u0**4); continue
            lo, hi, inn = abs(u0-rho_star), u0+rho_star, max(0.0, rho_star-u0)
            idx_act = np.where(np.minimum(u_abs[:-1], u_abs[1:]) <= hi)[0]
            if len(idx_act) == 0:
                out[k] = 1.0; continue
            area = 0.0
            br = np.where(np.diff(idx_act) > 1)[0]
            for i0, i1 in zip(np.concatenate([[idx_act[0]], idx_act[br+1]]), np.concatenate([idx_act[br], [idx_act[-1]]])):
                xa_r, xb_r = float(x_grid[i0]), float(x_grid[i1+1])
                knots = [xa_r, xb_r] + [float(eb) for eb in extra_breaks if xa_r < eb < xb_r]
                sa, sb = u_signed[i0:i1+1], u_signed[i0+1:i1+2]
                for c in np.where(sa*sb < 0.0)[0]:
                    ci = i0 + c
                    knots.append(optimize.brentq(lambda xx: xx - float(m_f(xx))/xx, float(x_grid[ci]), float(x_grid[ci+1]), xtol=1e-13))
                for th in ([hi] if u0 < 1e-12 else [lo, hi]):
                    fa, fb = u_abs[i0:i1+1]-th, u_abs[i0+1:i1+2]-th
                    for c in np.where(fa*fb <= 0.0)[0]:
                        ci = i0 + c
                        xa, xb, va, vb = float(x_grid[ci]), float(x_grid[ci+1]), float(fa[c]), float(fb[c])
                        knots.append(xa if va == 0 else (xb if vb == 0 else optimize.brentq(lambda xx: u_sc(xx)-th, xa, xb, xtol=1e-13)))
                knots.sort()
                dk = [knots[0]]
                for kn in knots[1:]:
                    if kn - dk[-1] > 1e-12:
                        dk.append(kn)
                for ka, kb in zip(dk[:-1], dk[1:]):
                    umid = u_sc(0.5*(ka+kb))
                    if umid > hi + 1e-12: continue
                    if u0 < rho_star and umid <= inn - 1e-12:
                        area += math.pi*(kb*kb - ka*ka)
                    elif u0 >= 1e-12:
                        xm = ka + (kb-ka)*_S24
                        ua = np.abs(xm - m_f(xm)/xm)
                        cpsi = np.clip((ua**2 + u0**2 - rho_star**2)/(2.0*np.maximum(ua, 1e-15)*u0), -1.0, 1.0)
                        area += float(np.sum((kb-ka)*_WS24*xm*(2.0*np.arccos(cpsi))))
            out[k] = max(inv_a*area, 1.0)
        return out

    parts_u = [np.linspace(0.0, 0.05, 30, endpoint=False), np.linspace(0.05, 3.0, 180, endpoint=False), np.geomspace(3.0, 28.0, 80)]
    for uc in caustic_us:
        parts_u.append(np.linspace(max(0.0, uc-3*rho_star), min(28.0, uc+3*rho_star), 41))
        parts_u.append(np.linspace(max(0.0, uc-10*rho_star), min(28.0, uc+10*rho_star), 21))
    ug = np.unique(np.concatenate(parts_u))
    pc = interpolate.PchipInterpolator(ug, eval_ex(ug), extrapolate=False)
    return eval_ex, pc

def solve_lin(A, F, sig, allow_bl=True, ell_trig=None, ret_cf=False):
    w = 1.0/sig
    if ell_trig is None:
        if not allow_bl:
            Aw, Fw = A*w, F*w
            F0 = max(1e-6, float(np.dot(Aw, Fw)/max(1e-30, np.dot(Aw, Aw))))
            return (float(np.sum(((F-F0*A)*w)**2)), F0, 1.0, None) if ret_cf else (float(np.sum(((F-F0*A)*w)**2)), F0, 1.0)
        w2 = w**2
        s1, sA, sAA = float(np.sum(w2)), float(np.sum(w2*A)), float(np.sum(w2*A**2))
        sF, sFA = float(np.sum(w2*F)), float(np.sum(w2*F*A))
        det = s1*sAA - sA*sA
        Fb, Fs = ((sAA*sF-sA*sFA)/det, (-sA*sF+s1*sFA)/det) if det > 1e-24 else (-1.0, 0.0)
        if Fb < 0.0 or Fs <= 0.0:
            F0 = max(1e-6, sFA/max(1e-30, sAA))
            return (float(np.sum(((F-F0*A)*w)**2)), F0, 1.0, None) if ret_cf else (float(np.sum(((F-F0*A)*w)**2)), F0, 1.0)
        return (float(np.sum(((F-(Fb+Fs*A))*w)**2)), Fb+Fs, Fs/(Fb+Fs), None) if ret_cf else (float(np.sum(((F-(Fb+Fs*A))*w)**2)), Fb+Fs, Fs/(Fb+Fs))
    else:
        c1, s1, c2, s2 = ell_trig
        Xs = np.column_stack([A, A*c1, A*s1, A*c2, A*s2])
        Xws, Fw = Xs*w[:, None], F*w
        cf0 = np.linalg.lstsq(Xws, Fw, rcond=None)[0]
        if cf0[0] <= 0.0: cf0[0] = 1e-6
        c2_0 = float(np.sum((Fw - Xws@cf0)**2))
        if not allow_bl:
            return (c2_0, float(cf0[0]), 1.0, cf0) if ret_cf else (c2_0, float(cf0[0]), 1.0)
        Xf = np.column_stack([np.ones_like(A), Xs])
        Xwf = Xf*w[:, None]
        cf1 = np.linalg.lstsq(Xwf, Fw, rcond=None)[0]
        if cf1[0] >= 0.0 and cf1[1] > 0.0:
            c2_1 = float(np.sum((Fw - Xwf@cf1)**2))
            if c2_1 <= c2_0:
                return (c2_1, float(cf1[0]+cf1[1]), float(cf1[1]/(cf1[0]+cf1[1])), cf1) if ret_cf else (c2_1, float(cf1[0]+cf1[1]), float(cf1[1]/(cf1[0]+cf1[1])))
        return (c2_0, float(cf0[0]), 1.0, np.concatenate([[0.0], cf0])) if ret_cf else (c2_0, float(cf0[0]), 1.0)

with open(SEAT2_DIR / "round4_bulletproof_results.json", "r", encoding="utf-8") as f:
    a2_res = json.load(f)

ep = pd.read_parquet(EP_DIR / "gaiadr4_top9_EpochPhotometry.parquet")
aa = pd.read_parquet(EP_DIR / "gaiadr4_top9_AllSourceAstrometry.parquet")
ml = pd.read_csv(DATA_DIR / "gaiadr4_VariMicrolensing.csv")

sid8 = 4511290951726598656
sub8 = ep[(ep["source_id"]==sid8) & ep["g_flux"].notna()].sort_values("g_obs_time")
row8, aa8 = ml[ml["source_id"]==sid8].iloc[0], aa[aa["source_id"]==sid8].iloc[0]
t8, F8, sig8 = sub8["g_obs_time"].values, sub8["g_flux"].values, sub8["g_flux_error"].values
sN8, sE8 = earth_parallax_proj(t8, float(aa8["ra"]), float(aa8["dec"]), float(row8["paczynski2_tmax"]))

sid3 = 4055680099471023616
sub3 = ep[(ep["source_id"]==sid3) & ep["g_flux"].notna()].sort_values("g_obs_time")
row3, aa3 = ml[ml["source_id"]==sid3].iloc[0], aa[aa["source_id"]==sid3].iloc[0]
t3, F3, Fe3 = sub3["g_obs_time"].values, sub3["g_flux"].values, sub3["g_flux_error"].values
sN3, sE3 = earth_parallax_proj(t3, float(aa3["ra"]), float(aa3["dec"]), float(row3["paczynski2_tmax"]))
P_ell_a2 = float(a2_res["ulens_0323_kaczmarek_2612_06217"]["P_orb_fit_d"])
w1_3, w2_3 = 2.0*math.pi*t3/P_ell_a2, 4.0*math.pi*t3/P_ell_a2
ell3 = (np.cos(w1_3), np.sin(w1_3), np.cos(w2_3), np.sin(w2_3))
far3 = np.abs(t3 - 2948.0) > 250.0
Xf3 = np.column_stack([np.ones(far3.sum()), np.cos(w1_3[far3]), np.sin(w1_3[far3]), np.cos(w2_3[far3]), np.sin(w2_3[far3])])
rf3 = F3[far3] - Xf3 @ np.linalg.lstsq(Xf3/Fe3[far3, None], F3[far3]/Fe3[far3], rcond=None)[0]
sig_st = float(optimize.brentq(lambda sf: float(np.sum((rf3/np.hypot(Fe3[far3], sf*F3[far3]))**2))/(far3.sum()-5) - 1.0, 0.0, 0.15))
sig3 = np.hypot(Fe3, sig_st*F3)

p_pm8_1 = np.array(a2_res["profile_ULENS_0826"]["p_pointmass_fs1"], dtype=float)
p_pm8_2 = np.array(a2_res["profile_ULENS_0826"]["p_pointmass_free"], dtype=float)
c_pm8 = float(a2_res["profile_ULENS_0826"]["chi2_pointmass_fs1"])
emp95 = float(a2_res["calibration_0826"]["calibrated_95_threshold"])

print("=" * 94)
print("SEAT A4 SURGICAL FOLLOW-UP: ON-GRID TRAP ANATOMY + DEEP FREE-BLEND SHELF + ELL BLOWUP")
print("=" * 94)

def print_a2_window(mname, xlo, xhi):
    md = a2_res["profile_ULENS_0826"]["models"][mname]
    xs, c1, dc1 = np.array(md["xi_grid"]), np.array(md["unblended_fs1"]["chi2"]), np.array(md["unblended_fs1"]["delta_chi2"])
    c2, dc2 = np.array(md["free_blend"]["chi2"]), np.array(md["free_blend"]["delta_chi2"])
    print(f"  A2 JSON window for {mname} in [{xlo}, {xhi}] (chi2_min_fs1={md['unblended_fs1']['chi2_min']:.4f}):")
    for x_, a_, da_, b_, db_ in zip(xs, c1, dc1, c2, dc2):
        if xlo <= x_ <= xhi:
            print(f"    xi={x_:7.5f}: A2_c1={a_:7.3f} (dc1={da_:+6.3f}), A2_c2={b_:7.3f} (dc2={db_:+6.3f})")

print("\n[PART 1] INSPECTING A2's OWN ON-GRID POINTS AROUND SLIVER KILLS (ULENS-0826):")
print_a2_window("ThickHollowShell_d0.35", 0.215, 0.270)
print_a2_window("ThinHollowShell_d0.05", 0.245, 0.275)
print_a2_window("l1_HollowBosonStar", 0.080, 0.165)

def opt_global(mname, xv, t, F, sig, sN, sE, p_ref, allow_bl, ell_t=None, wide=False):
    eval_ex, pc = build_a4_exact_2d(mname, xv, rho_star=0.01)
    t0_r = float(p_ref[0])
    def ev_f(p):
        t0, u0, tE, piN, piE = p
        if not (t0_r-150 < t0 < t0_r+150 and -3.5 < u0 < 3.5 and 10 < tE < 600 and abs(piN) < 2.0 and abs(piE) < 2.0):
            return 1e12
        u = traj_u(t, t0, u0, tE, piN, piE, sN, sE)
        A = np.where(u <= 28.0, pc(u), 1.0 + 1.0/np.maximum(u, 1.0)**4)
        return solve_lin(np.maximum(A, 1.0), F, sig, allow_bl=allow_bl, ell_trig=ell_t)[0]
    bnds_de = [(t0_r-80, t0_r+80), (-2.0, 2.0), (20.0, 580.0), (-1.2, 1.2), (-1.2, 1.2)] if wide else [(t0_r-50, t0_r+50), (-1.5, 1.5), (35.0, 300.0), (-0.5, 0.5), (-0.5, 0.5)]
    r_de = optimize.differential_evolution(ev_f, bnds_de, maxiter=28 if wide else 22, popsize=8, tol=1e-2, seed=777+int(round(xv*1000)), polish=False, workers=1)
    seeds = [
        r_de.x, p_ref,
        np.array([p_ref[0], -p_ref[1], p_ref[2], p_ref[3], p_ref[4]]),
        np.array([p_ref[0], -0.4235, 127.3, 0.01, -0.071]),
        np.array([p_ref[0], -0.05, 480.0, 0.0, -0.03]),
        np.array([p_ref[0], +0.05, 480.0, 0.0, -0.03]),
        np.array([p_ref[0], -0.12, 350.0, 0.0, -0.05]),
        np.array([p_ref[0], -0.68, 91.0, 0.013, -0.114]),
    ]
    best_c, best_p = float(r_de.fun), r_de.x
    for st in seeds:
        o = optimize.minimize(ev_f, st, method="Nelder-Mead", options={"maxiter": 600, "xatol": 3e-4, "fatol": 3e-4})
        if o.fun < best_c:
            best_c, best_p = float(o.fun), o.x
    bnds_pw = [(t0_r-149, t0_r+149), (-3.49, 3.49), (10.5, 595.0), (-1.99, 1.99), (-1.99, 1.99)]
    bp_clip = np.clip(best_p, [b[0]+1e-4 for b in bnds_pw], [b[1]-1e-4 for b in bnds_pw])
    o_pw = optimize.minimize(ev_f, bp_clip, method="Powell", bounds=bnds_pw, options={"maxfev": 1500})
    if o_pw.fun < best_c:
        best_c, best_p = float(o_pw.fun), o_pw.x
    o_nm = optimize.minimize(ev_f, best_p, method="Nelder-Mead", options={"maxiter": 400})
    if o_nm.fun < best_c:
        best_c, best_p = float(o_nm.fun), o_nm.x
    u_ex = traj_u(t, *best_p, sN, sE)
    c_ex, _, fs_ex, cf_ex = solve_lin(eval_ex(u_ex), F, sig, allow_bl=allow_bl, ell_trig=ell_t, ret_cf=True)
    return float(c_ex), best_p, float(fs_ex), cf_ex

print("\n  Re-optimizing directly at A2's ON-GRID spike points (ULENS-0826, fs=1 & free):")
on_grid_checks = []
for mname, xv in [
    ("ThickHollowShell_d0.35", 0.2300),
    ("ThickHollowShell_d0.35", 0.2350),
    ("ThickHollowShell_d0.35", 0.2500),
    ("ThinHollowShell_d0.05",  0.2600),
    ("l1_HollowBosonStar",     0.09375),
    ("l1_HollowBosonStar",     0.1350),
    ("l1_HollowBosonStar",     0.1400),
]:
    md = a2_res["profile_ULENS_0826"]["models"][mname]
    xs = np.array(md["xi_grid"])
    c1_min = float(md["unblended_fs1"]["chi2_min"])
    j_n = int(np.argmin(np.abs(xs - xv)))
    a2_c1 = float(md["unblended_fs1"]["chi2"][j_n]) if abs(xs[j_n] - xv) < 5e-4 else None
    c1_a4, p1_a4, _, _ = opt_global(mname, xv, t8, F8, sig8, sN8, sE8, p_pm8_1, allow_bl=False, wide=False)
    a2_str = f"A2_grid={a2_c1:7.3f} (dc1={a2_c1-c1_min:+6.3f})" if a2_c1 is not None else "off-grid"
    beat = (a2_c1 - c1_a4) if a2_c1 is not None else 0.0
    print(f"    {mname[:12]:12s} xi={xv:7.5f} | {a2_str:28s} -> A4_c1={c1_a4:7.3f} (dc1={c1_a4-c1_min:+6.3f}, beat={beat:+6.2f}) | p={np.round(p1_a4,4)}")
    on_grid_checks.append({"model": mname, "xi": xv, "a2_c1": a2_c1, "a4_c1": round(c1_a4, 4),
                           "a4_dc1": round(c1_a4-c1_min, 4), "beat_a2": round(beat, 4), "p1_a4": [round(float(v), 5) for v in p1_a4]})

print("\n[PART 2] DEEP WIDE-BOX FREE-BLEND SHELF ATTACK BEYOND TIER-A WALLS (ULENS-0826, tE<=580 d, |u0| down to 0.005):")
shelf_results = []
for mname, xv in [
    ("ThickHollowShell_d0.35", 1.27),
    ("ThickHollowShell_d0.35", 1.29),
    ("ThickHollowShell_d0.35", 1.30),
    ("ThickHollowShell_d0.35", 1.31),
    ("ThickHollowShell_d0.35", 1.33),
    ("ThinHollowShell_d0.05",  1.15),
    ("ThinHollowShell_d0.05",  1.30),
    ("DarkFermiBall_fw1o3",    1.26),
    ("DarkFermiBall_fw1o3",    1.32),
    ("l1_HollowBosonStar",     1.26),
]:
    c2, p2, fs2, _ = opt_global(mname, xv, t8, F8, sig8, sN8, sE8, p_pm8_2, allow_bl=True, wide=True)
    d_null = c2 - c_pm8
    st = "TIER-A_KILL!!" if d_null <= emp95 else ("BELOW_5SIG" if d_null < 25.0 else "HELD_>5SIG")
    print(f"  {mname[:16]:16s} xi={xv:5.3f}: exact chi2_free={c2:7.2f} (d_null={d_null:+7.2f}, fs={fs2:.3f}, u0={p2[1]:+.3f}, tE={p2[2]:.1f}d) -> {st}")
    shelf_results.append({"model": mname, "xi": xv, "chi2_free_ex": round(c2, 4), "d_null": round(d_null, 3),
                          "fs": round(fs2, 4), "params": [round(float(v), 4) for v in p2], "status": st})

print("\n[PART 3] EXTREME INTRINSIC ELL AMPLITUDE AT ULENS-0323 MINIMUM-fs POINT (DarkFermiBall xi=0.84):")
p_pm3_2 = np.array(a2_res["profile_ULENS_0323"]["p_pointmass_free"], dtype=float)
c2_84, p2_84, fs84, cf84 = opt_global("DarkFermiBall_fw1o3", 0.84, t3, F3, sig3, sN3, sE3, p_pm3_2, allow_bl=True, ell_t=ell3, wide=True)
a1_84 = math.hypot(cf84[2], cf84[3])/cf84[1]
a2_84 = math.hypot(cf84[4], cf84[5])/cf84[1]
min_fac84 = float(np.min(1.0 + (cf84[2]*ell3[0] + cf84[3]*ell3[1] + cf84[4]*ell3[2] + cf84[5]*ell3[3])/cf84[1]))
print(f"  DarkFermiBall ULENS-0323 @ xi=0.84: chi2_free={c2_84:.3f}, fs={fs84:.4f} -> A1_src={a1_84*100:.2f}%, A2_src={a2_84*100:.2f}% (peak-to-peak ~ {2*a2_84*100:.1f}%!!), min(1+ELL)={min_fac84:.3f}")

with open(SEAT4_DIR / "phase2b_a2_attack_metrics.json", "r", encoding="utf-8") as f:
    full_m = json.load(f)
full_m["followup"] = {
    "on_grid_spike_reopt": on_grid_checks,
    "deep_free_blend_shelf": shelf_results,
    "dfb_0323_xi084_ell_blowup": {
        "chi2_free": round(c2_84, 4), "fs": round(fs84, 4),
        "A1_src_pct": round(a1_84*100, 2), "A2_src_pct": round(a2_84*100, 2),
        "min_1_plus_ELL": round(min_fac84, 4),
    },
}
with open(SEAT4_DIR / "phase2b_a2_attack_metrics.json", "w", encoding="utf-8") as f:
    json.dump(full_m, f, indent=2)
print(f"\nSaved surgical follow-up metrics (wall time: {time.time()-t0_wall:.1f}s).")
