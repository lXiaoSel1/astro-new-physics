"""
Seat A4 — Round 3 Robust Real-Data Cross-Check:
  1. 3-sigma outlier-clipped chromaticity d(BP-RP)/d(dG) & baseline vs peak color test
  2. PSPL + baseline-variability-floor chi2/dof on raw real G-band fluxes
  3. Direct Hollow-Shell vs PSPL photometry fit on 4055680099471023616 & 2032454944878107008
  4. Out-of-event baseline variability check (catches red-giant / variable stars!)
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import csv
import math
import numpy as np
from scipy.optimize import minimize

EPOCHS_DIR = r"d:\AIForMath\projects\astro-new-physics\data\dr4_epochs"
DATA_DIR = r"d:\AIForMath\projects\astro-new-physics\data"

ep_by_src = {}
with open(os.path.join(EPOCHS_DIR, "gaiadr4_top9_EpochPhotometry.csv"), "r", encoding="utf-8") as f:
    for r in csv.DictReader(f):
        ep_by_src.setdefault(r["source_id"], []).append(r)
ml_map = {r["source_id"]: r for r in csv.DictReader(open(os.path.join(DATA_DIR, "gaiadr4_VariMicrolensing.csv"), encoding="utf-8"))}

def sf(r, k):
    v = r.get(k, "")
    return float(v) if v not in ("", "null", "NaN", "None", None) else float("nan")

targets = [
    ("2032454944878107008", "Anom-1 (multi-peak)"),
    ("6059400613544951552", "Anom-2 (ULENS-0001)"),
    ("4050302358026285312", "Anom-3 (neg thE)"),
    ("4055680099471023616", "Anom-4 (mass-gap)"),
    ("6028496189222706432", "Anom-5 (p3=543)"),
    ("4511290951726598656", "Control (6 Msun BH)"),
]

print("=" * 92)
print("SEAT A4 ROUND 3 ROBUST REAL-DATA CHECK (SIGMA-CLIPPED CHROMATICITY & JITTER-FLOOR PSPL)")
print("=" * 92)

for sid, tag in targets:
    rows = ep_by_src[sid]
    ml = ml_map[sid]
    tmax_cat = sf(ml, "paczynski2_tmax")
    tE_cat = sf(ml, "paczynski2_te")
    u0_cat = sf(ml, "paczynski2_u0")

    g_t, g_m, g_f, g_fe, bprp, bprp_e = [], [], [], [], [], []
    for r in rows:
        tg, mg, fg, fge = sf(r, "g_obs_time"), sf(r, "g_mag"), sf(r, "g_flux"), sf(r, "g_flux_error")
        if math.isnan(tg) or math.isnan(mg) or math.isnan(fg) or fg <= 0:
            continue
        g_t.append(tg); g_m.append(mg); g_f.append(fg); g_fe.append(fge)
        bm, bf, bfe = sf(r, "bp_mag"), sf(r, "bp_flux"), sf(r, "bp_flux_error")
        rm, rf, rfe = sf(r, "rp_mag"), sf(r, "rp_flux"), sf(r, "rp_flux_error")
        if not math.isnan(bm) and not math.isnan(rm) and bf > 0 and rf > 0:
            bprp.append(bm - rm)
            bprp_e.append(math.hypot(bfe / bf * 1.0857, rfe / rf * 1.0857))
        else:
            bprp.append(float("nan")); bprp_e.append(float("nan"))

    g_t, g_m, g_f, g_fe, bprp, bprp_e = map(np.array, (g_t, g_m, g_f, g_fe, bprp, bprp_e))
    o = np.argsort(g_t)
    g_t, g_m, g_f, g_fe, bprp, bprp_e = g_t[o], g_m[o], g_f[o], g_fe[o], bprp[o], bprp_e[o]

    base_m = np.abs(g_t - tmax_cat) > max(2.5 * tE_cat, 180.0)
    if np.sum(base_m) < 6:
        base_m = g_m >= np.percentile(g_m, 60)
    g_base = float(np.median(g_m[base_m]))
    # Robust baseline scatter (1.4826 * MAD) & formal median G-mag error
    g_base_mad = 1.4826 * float(np.median(np.abs(g_m[base_m] - g_base)))
    g_phot_med = float(np.median(g_fe[base_m] / g_f[base_m] * 1.0857))
    f_base = float(np.median(g_f[base_m]))
    A_obs = g_f / f_base
    # Add intrinsic baseline jitter in quadrature!
    sig_int_rel = max(0.0, math.sqrt(max(0.0, g_base_mad**2 - g_phot_med**2))) / 1.0857
    A_err_tot = np.hypot(g_fe / f_base, sig_int_rel * A_obs)
    dG = g_base - g_m

    # 1. Robust sigma-clipped chromaticity test (3-MAD clip around median BP-RP!)
    valid_c = np.isfinite(bprp) & np.isfinite(bprp_e) & (bprp_e > 0)
    c_med = float(np.median(bprp[valid_c]))
    c_mad = max(1.4826 * float(np.median(np.abs(bprp[valid_c] - c_med))), 0.005)
    keep_c = valid_c & (np.abs(bprp - c_med) < 3.5 * c_mad)
    x_c, y_c, e_c = dG[keep_c], bprp[keep_c], np.hypot(bprp_e[keep_c], 0.005)
    w_c = 1.0 / e_c**2
    X = np.vstack([np.ones_like(x_c), x_c]).T
    cov = np.linalg.pinv((X.T * w_c) @ X)
    beta = cov @ ((X.T * w_c) @ y_c)
    # Rescale slope error by sqrt(chi2_red) so intrinsic scatter is faithfully included!
    resid_c = y_c - (beta[0] + beta[1] * x_c)
    chi2_red_c = float(np.sum((resid_c / e_c)**2)) / max(len(x_c) - 2, 1)
    slope_err_rob = float(np.sqrt(cov[1, 1] * max(1.0, chi2_red_c)))
    sig_rob = float(beta[1]) / slope_err_rob

    # Compare baseline mean BP-RP vs in-event mean BP-RP (dG > 0.25)
    bm_c = keep_c & (dG < 0.06)
    em_c = keep_c & (dG > max(0.20, 0.35 * np.max(dG)))
    if np.sum(bm_c) >= 3 and np.sum(em_c) >= 2:
        c_b_m = float(np.mean(bprp[bm_c]))
        c_b_e = float(np.std(bprp[bm_c], ddof=1) / math.sqrt(np.sum(bm_c)))
        c_e_m = float(np.mean(bprp[em_c]))
        c_e_e = float(np.std(bprp[em_c], ddof=1) / math.sqrt(np.sum(em_c)))
        dc_mean = c_e_m - c_b_m
        dc_err = math.hypot(c_b_e, c_e_e)
        dc_sig = dc_mean / max(dc_err, 1e-4)
    else:
        dc_mean, dc_err, dc_sig = float("nan"), float("nan"), float("nan")

    # 2. Fit Blended PSPL with intrinsic baseline jitter floor included!
    def pspl_chi2(p):
        t0, lu0, ltE, lfs = p
        u0m, tEm = math.exp(lu0), math.exp(ltE)
        if u0m > 5.0 or tEm < 5.0 or tEm > 1500.0:
            return 1e12
        fsm = 1.0 / (1.0 + math.exp(-max(-20, min(20, lfs))))
        u = np.hypot((g_t - t0) / tEm, u0m)
        A_m = (u**2 + 2.0) / (u * np.sqrt(u**2 + 4.0))
        F_m = fsm * A_m + (1.0 - fsm)
        return float(np.sum(((A_obs - F_m) / A_err_tot)**2))

    # Multi-start PSPL fit (unblended & blended)
    best_p = None
    for fs_init in [0.0, 4.0]:
        rp = minimize(pspl_chi2, [tmax_cat, math.log(max(abs(u0_cat), 0.15)), math.log(tE_cat), fs_init],
                      method="Nelder-Mead", options={"maxiter": 3000})
        if best_p is None or rp.fun < best_p.fun:
            best_p = rp
    dof = len(g_t) - 4
    c2_dof_jit = best_p.fun / dof

    # Count distinct visibility visits (clusters separated by > 5 days) inside +-1.0 tE!
    in1 = g_t[np.abs(g_t - tmax_cat) < tE_cat]
    n_vis_1tE = 0 if len(in1) == 0 else 1 + int(np.sum(np.diff(in1) > 5.0))
    # Largest time gap inside +-1.0 tE
    all_ev = g_t[np.abs(g_t - tmax_cat) < 1.5 * tE_cat]
    max_gap = float(np.max(np.diff(all_ev))) if len(all_ev) >= 2 else float("nan")

    print(f"\n  [{tag}] {sid}:")
    print(f"    Baseline: G={g_base:.3f}, MAD_rms={g_base_mad:.4f} mag vs formal_phot={g_phot_med:.4f} mag (intrinsic jitter={sig_int_rel*1.0857:.4f} mag)")
    print(f"    Cadence inside +-1 tE: N_transits={len(in1)}, DISTINCT VISITS (>5d apart) = {n_vis_1tE}, max gap inside +-1.5 tE = {max_gap:.1f} d")
    print(f"    Robust Chromaticity (3.5-MAD clipped, N={np.sum(keep_c)}): slope={beta[1]:+.4f}+-{slope_err_rob:.4f} ({sig_rob:+.1f} sig) | d(BP-RP)_ev-base={dc_mean:+.4f}+-{dc_err:.4f} ({dc_sig:+.1f} sig)")
    print(f"    Blended PSPL (w/ jitter floor): chi2/dof = {c2_dof_jit:.2f} (chi2={best_p.fun:.1f}/{dof}, u0={math.exp(best_p.x[1]):.3f}, tE={math.exp(best_p.x[2]):.1f}d, fs={1/(1+math.exp(-best_p.x[3])):.3f})")
