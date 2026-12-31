#!/usr/bin/env python3
"""
Seat A4 — Follow-up trace of the newly discovered Anubysia ThinHollowShell_d0.05 (free_blend)
ultra-stretched branch across xi in [2.15, 2.50] in BOTH Regime 1 and Regime 2,
PLUS independent Seat-A4 brute-force 2D source-disk quadrature verification at xi=2.400!
CPU ONLY, <= 2 threads. Updates "anubysia_thin_trace" in round5_phase2b_a2_metrics.json.
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import sys
import re
import json
import math
from pathlib import Path
import numpy as np
import pandas as pd

DATA_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\data")
EP_DIR = DATA_DIR / "dr4_epochs"
SEAT2_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-2")
SEAT4_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4")

sys.path.insert(0, str(SEAT2_DIR))
import round5_global_dr4 as r5

with open(SEAT2_DIR / "round5_global_dr4_results.json", "r", encoding="utf-8") as f:
    j5 = json.load(f)
with open(SEAT4_DIR / "round5_phase2b_a2_metrics.json", "r", encoding="utf-8") as f:
    m4 = json.load(f)

ml = pd.read_csv(DATA_DIR / "gaiadr4_VariMicrolensing.csv")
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

c_pm_r1 = float(j5["Anubysia_Regime1_PhotOnly"]["chi2_pointmass_free"])
c_pm_r2 = float(j5["Anubysia_Regime2_Conditional"]["chi2_pointmass_free"])
pi_prior_r2 = (0.043, 0.023)

seed_235 = np.array([2637.24422, 1.95237, 600.0, 0.00394, -0.01081], dtype=float)
xis = [2.15, 2.20, 2.25, 2.30, 2.33, 2.35, 2.37, 2.40, 2.43, 2.45, 2.48, 2.50]

def trace_regime(label, pi_prior, c_pm):
    rows = []
    order_hi = [x for x in xis if x >= 2.35]
    order_lo = [x for x in reversed(xis) if x < 2.35]
    cache = {}

    def solve_one(xv, p_init):
        lo = r5.make_lens_model("ThinHollowShell_d0.05", xv)
        _, _, pc = lo.build_fast_interpolator(0.01)
        starts = [
            p_init.copy(),
            np.array([p_init[0], -p_init[1], p_init[2], p_init[3], p_init[4]]),
            np.array([2637.0, xv - 0.391, 595.0, 0.004, -0.014]),
            np.array([2637.0, -(xv - 0.391), 595.0, 0.004, -0.014]),
        ]
        best_c, best_p = 1e30, p_init.copy()
        for st in starts:
            c1, p1 = r5.polish_candidate(ta, Fa, siga, sNa, sEa, pc, st, True, None, t0_a, None, pi_prior, scale=0.35, maxiter=700)
            if c1 < best_c:
                best_c, best_p = c1, p1
        c2, p2 = r5.polish_candidate(ta, Fa, siga, sNa, sEa, pc, best_p, True, None, t0_a, None, pi_prior, scale=0.1, maxiter=600)
        if c2 < best_c:
            best_c, best_p = c2, p2
        ex = r5.eval_exact_full(ta, Fa, siga, sNa, sEa, lo, 0.01, best_p, True, None, None, pi_prior)
        return ex

    p_cur = seed_235.copy()
    for xv in order_hi:
        ex = solve_one(xv, p_cur)
        cache[xv] = ex
        p_cur = np.array(ex["p"], dtype=float)
    p_cur = np.array(cache[2.35]["p"], dtype=float)
    for xv in order_lo:
        ex = solve_one(xv, p_cur)
        cache[xv] = ex
        p_cur = np.array(ex["p"], dtype=float)

    print(f"\n--- {label} (PM_free = {c_pm:.4f}) ---")
    print(f"{'xi':>6s} | {'chi2_exact':>10s} | {'dPM':>8s} | {'fs':>6s} | {'tE(d)':>7s} | {'u0':>7s} | {'|piE|':>6s} | {'kills'}")
    for xv in xis:
        ex = cache[xv]
        c2 = float(ex["chi2"])
        dpm = c2 - c_pm
        p = ex["p"]
        pim = math.hypot(p[3], p[4])
        kills = []
        if dpm < 3.84:
            kills.append("<3.84")
        if dpm < 6.0:
            kills.append("<6.0")
        if dpm < 9.0:
            kills.append("<9.0")
        if dpm < 25.0:
            kills.append("<25.0")
        kstr = ",".join(kills) if kills else "above_25"
        print(f"{xv:6.3f} | {c2:10.4f} | {dpm:+8.4f} | {ex['fs']:6.4f} | {p[2]:7.2f} | {p[1]:+7.4f} | {pim:6.4f} | {kstr}")
        rows.append({
            "xi": xv,
            "chi2_exact": round(c2, 4),
            "dPM": round(dpm, 4),
            "fs": round(float(ex["fs"]), 4),
            "p": [round(float(v), 5) for v in p],
            "abs_piE": round(pim, 5),
            "kills": kills,
        })
    return rows, cache

r1_rows, c1_map = trace_regime("Anubysia Regime 1 (PhotOnly, free_blend)", None, c_pm_r1)
r2_rows, c2_map = trace_regime("Anubysia Regime 2 (piE=0.043+/-0.023, free_blend)", pi_prior_r2, c_pm_r2)

# Independent brute-force 2D polar source-disk quadrature verification at xi=2.400 (R1)!
# At each epoch u_i, integrate A_point(u_vec) over the source disk of radius rho_s=0.01 using 2D Gauss-Legendre!
ex240 = c1_map[2.40]
p240 = ex240["p"]
u240 = r5.traj_u(ta, p240[0], p240[1], p240[2], p240[3], p240[4], sNa, sEa)
lo240 = r5.make_lens_model("ThinHollowShell_d0.05", 2.40)

# Independent point-source magnification solver directly from m(x) roots (zero shared code with Liouville integrator!)
xi_v = 2.40
R_in, R_out = xi_v * 0.975, xi_v * 1.025  # exact total fractional thickness delta = (R_out - R_in)/xi = 0.05
def m_thin_indep(x):
    # Exact analytical enclosed projected mass for uniform spherical shell [R_in, R_out]
    x = np.asarray(x, dtype=float)
    def vol_cyl(R):
        # 1 - (1 - (x/R)^2)^{3/2} for x < R, else 1
        t = np.clip(x / R, 0.0, 1.0)
        return np.where(x < R, 1.0 - (1.0 - t * t) ** 1.5, 1.0)
    return (R_out ** 3 * vol_cyl(R_out) - R_in ** 3 * vol_cyl(R_in)) / (R_out ** 3 - R_in ** 3)

def y_of_x(x):
    return x - m_thin_indep(x) / x

# Verify thin shell caustic location and build ultra-fine root finder for A_point(u)
xs_grid = np.concatenate([
    np.linspace(1e-5, R_in * 0.999999, 600),
    np.linspace(R_in, R_out, 2000),
    np.linspace(R_out * 1.000001, 35.0, 1200),
])
ys_grid = y_of_x(xs_grid)
dy_dx = np.gradient(ys_grid, xs_grid)
# Exact analytic m'(x)
def dm_thin_indep(x):
    def dvol(R):
        t = np.clip(x / R, 0.0, 1.0)
        return np.where(x < R, 3.0 * (x / (R * R)) * np.sqrt(np.maximum(0.0, 1.0 - t * t)), 0.0)
    return (R_out ** 3 * dvol(R_out) - R_in ** 3 * dvol(R_in)) / (R_out ** 3 - R_in ** 3)

def A_point_indep(u_val):
    # Find all roots of y(x) = +u_val AND y(x) = -u_val for x > 0
    tot = 0.0
    for target in (+u_val, -u_val):
        diff = ys_grid - target
        idx = np.where(diff[:-1] * diff[1:] <= 0.0)[0]
        for k in idx:
            a, b = xs_grid[k], xs_grid[k + 1]
            fa, fb = diff[k], diff[k + 1]
            if fa == 0.0:
                xr = a
            elif fb == 0.0:
                xr = b
            else:
                # 50-step bisection for 1e-15 precision
                lo_x, hi_x, flo = a, b, fa
                for _ in range(52):
                    mid = 0.5 * (lo_x + hi_x)
                    fm = (mid - float(m_thin_indep(mid)) / mid) - target
                    if flo * fm <= 0.0:
                        hi_x = mid
                    else:
                        lo_x, flo = mid, fm
                xr = 0.5 * (lo_x + hi_x)
            # Compute |mu| = | (x / y) * (dx / dy) |
            mx = float(m_thin_indep(xr))
            dmx = float(dm_thin_indep(xr))
            dydx = 1.0 + mx / (xr * xr) - dmx / xr
            yabs = max(abs(target), 1e-15)
            tot += (xr / yabs) / max(abs(dydx), 1e-15)
    return tot

# Integrate over source disk rho_s = 0.01 using 20x32 polar Gauss-Legendre at all 92 epochs!
gl_r, wr = np.polynomial.legendre.leggauss(20)
r_s = 0.01 * np.sqrt(0.5 * (gl_r + 1.0))  # uniform in r^2
w_r = 0.5 * wr
gl_th, wth = np.polynomial.legendre.leggauss(32)
th_s = math.pi * 0.5 * (gl_th + 1.0)      # [0, pi] by symmetry
w_th = 0.5 * wth

A_a2 = np.array([lo240.A_2d_exact(float(ui), 0.01) for ui in u240])
A_indep = np.zeros_like(A_a2)
for i, ui in enumerate(u240):
    if ui > 2.8:
        A_indep[i] = A_point_indep(float(ui))
    else:
        acc = 0.0
        for rr, wr_i in zip(r_s, w_r):
            for tt, wt_i in zip(th_s, w_th):
                u_pt = math.hypot(ui + rr * math.cos(tt), rr * math.sin(tt))
                acc += wr_i * wt_i * A_point_indep(u_pt)
        A_indep[i] = acc

max_rel_diff = float(np.max(np.abs(A_a2 - A_indep) / np.maximum(A_indep, 1.0)))
# Compute independent weighted least-squares chi2 with F_s >= 0, F_b >= 0
res_ind = r5.solve_linear_flux_exact_qcqp(A_indep, Fa, siga, allow_blending=True)
c2_indep = float(res_ind["chi2"])
dpm_indep = c2_indep - c_pm_r1

print("\n--- INDEPENDENT SEAT-A4 2D POLAR VERIFICATION AT Anubysia R1 ThinHollowShell xi=2.400 ---")
print(f"  max |A_A2 - A_indep| / A_indep across all 92 epochs = {max_rel_diff:.3e}")
print(f"  A2 A_2d_exact chi2  = {ex240['chi2']:.6f} (dPM = {ex240['chi2'] - c_pm_r1:+.6f})")
print(f"  A4 indep 2D   chi2  = {c2_indep:.6f} (dPM = {dpm_indep:+.6f}, fs = {res_ind['fs']:.6f})")
print(f"  p = {ex240['p']}")

m4["anubysia_thin_trace"] = {
    "pm_free_R1": round(c_pm_r1, 4),
    "pm_free_R2": round(c_pm_r2, 4),
    "Regime1_free": r1_rows,
    "Regime2_free": r2_rows,
    "indep_2d_verify_R1_xi240": {
        "max_rel_A_diff": max_rel_diff,
        "a2_chi2": round(float(ex240["chi2"]), 6),
        "a4_indep_chi2": round(c2_indep, 6),
        "a4_indep_dPM": round(dpm_indep, 6),
        "a4_indep_fs": round(float(res_ind["fs"]), 6),
        "p": [round(float(v), 5) for v in p240],
    },
}
with open(SEAT4_DIR / "round5_phase2b_a2_metrics.json", "w", encoding="utf-8") as f:
    json.dump(m4, f, indent=2)
print("Updated anubysia_thin_trace in round5_phase2b_a2_metrics.json.")
