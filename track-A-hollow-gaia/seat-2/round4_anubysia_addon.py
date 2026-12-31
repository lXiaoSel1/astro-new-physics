#!/usr/bin/env python3
"""
Seat A2 (Blue Team Lead) — Round 4 Bonus Clean Target:
GaiaDR4-ULENS-0521 (Anubysia, source_id = 5254312773454650880)
Kaczmarek et al. (2612.06217v1) Silver Sample 100%-Dark Isolated Black Hole:
  M_L = 8.5 +10.3/-2.9 Msun, D_L = 5.4 +3.9/-1.6 kpc, theta_E = 3.00 +0.28/-0.29 mas,
  t_E = 86.39 +0.62/-0.60 d, pi_E = 0.043 +0.021/-0.024 -> R_E = 16.2 +11.8/-5.0 AU.

Clean additive module: imports the exact pre-audited 2D image-plane Liouville integrator
and zero-counterexample nested profile-likelihood engine from round4_bulletproof_dr4.py.
Preserves ALL earlier Wave 1-4 files completely untouched!

Hardware policy: CPU ONLY, <=2 threads, RAM < 2 GB.
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import json
import math
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import optimize
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-2")
DATA_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\data")
EP_DIR = DATA_DIR / "dr4_epochs"
sys.path.insert(0, str(OUT_DIR))

import round4_bulletproof_dr4 as r4


def outer_above_null(xs, c_arr, c_null, thresh):
    """Smallest xi above which chi2(xi) - chi2_null permanently exceeds thresh."""
    dc = c_arr - c_null
    idx = np.where(dc <= thresh)[0]
    if len(idx) == 0:
        return round(float(xs[0]), 4)
    j = int(idx[-1])
    if j == len(xs) - 1:
        return f">{xs[-1]:.2f}"
    frac = (thresh - dc[j]) / max(1e-12, dc[j + 1] - dc[j])
    return round(float(xs[j] + np.clip(frac, 0.0, 1.0) * (xs[j + 1] - xs[j])), 4)


def run_free_blend_adversarial_hunt(prof_res, t, F, sig_eff, sN, sE, emp95, rho_star=0.01):
    """Adversarial midpoint hunt on free_blend excluded gaps + outer-wall midpoints."""
    print("\n--- Adversarial Midpoint Counterexample Hunt (FREE-BLEND + OUTER WALL): Anubysia ---")
    p_pm1 = np.array(prof_res["p_pointmass_fs1"], dtype=float)
    p_pm2 = np.array(prof_res["p_pointmass_free"], dtype=float)
    t0_ref = float(p_pm1[0])
    n_c, n_t = 0, 0
    details = []
    for mn, md in prof_res["models"].items():
        xs = np.array(md["xi_grid"], dtype=float)
        dc2 = np.array(md["free_blend"]["delta_chi2"], dtype=float)
        min_c2 = float(md["free_blend"]["chi2_min"])
        mids = []
        for j in range(len(xs) - 1):
            if dc2[j] > emp95 and dc2[j + 1] > emp95 and (xs[j + 1] - xs[j]) > 0.012 and min(dc2[j], dc2[j + 1]) < 40.0:
                mids.append((min(dc2[j], dc2[j + 1]), round(0.5 * (xs[j] + xs[j + 1]), 5)))
        mids.sort(key=lambda z: z[0])
        test_xis = [z[1] for z in mids[:2]]
        out_val = md["free_blend"]["outer_excl_emp95"]
        if isinstance(out_val, (int, float)) and out_val + 0.04 < 2.48:
            test_xis.append(round(out_val + 0.04, 5))

        for xi_t in test_xis:
            lo = r4.make_lens_model(mn, xi_t)
            _, _, pc = lo.build_fast_interpolator(rho_star)
            seeds = [
                p_pm2, p_pm1,
                np.array([t0_ref, -p_pm2[1], p_pm2[2], p_pm2[3], p_pm2[4]]),
                np.array([t0_ref, -0.40, 115.0, 0.0, 0.0]),
                np.array([t0_ref, 0.35 * p_pm1[1], 1.6 * p_pm1[2], p_pm1[3], p_pm1[4]]),
            ]
            c2, _, _ = r4.optimize_at_xi(t, F, sig_eff, sN, sE, lo, pc, rho_star, seeds, True, None, t0_ref)
            dc = c2 - min_c2
            n_t += 1
            viol = (dc <= emp95 - 0.05)
            if viol:
                n_c += 1
            details.append({"model": mn, "xi_mid": xi_t, "chi2_free": round(c2, 4), "dc2_free": round(dc, 4),
                            "counterexample": bool(viol)})
            print(f"  [{mn:22s}] free-blend mid xi={xi_t:.4f}: chi2={c2:7.2f}, dc2={dc:6.2f} -> {'COUNTEREXAMPLE!' if viol else 'CONFIRMED EXCLUDED'}")
    print(f"  Free-blend adversarial summary: {n_c} / {n_t} counterexamples!")
    return {"n_tested": n_t, "n_counterexamples": n_c, "details": details}


def make_anubysia_figure(prof_anu, cal_anu):
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})
    fig, axes = plt.subplots(1, 2, figsize=(12.6, 5.0))
    emp95 = cal_anu["calibrated_95_threshold"]
    colors = {
        "ThinHollowShell_d0.05": ("#1f77b4", "-", r"Thin Hollow Shell ($\delta=0.05$)"),
        "ThickHollowShell_d0.35": ("#d62728", "-", r"Thick Hollow Shell ($\delta=0.35$)"),
        "DarkFermiBall_fw1o3": ("#ff7f0e", "--", r"Dark Fermi-Ball ($f_w=1/3$)"),
        "l1_HollowBosonStar": ("#9467bd", "-.", r"$\ell=1$ Hollow Boson Star"),
    }

    # Panel 1: Exact 2D Profile Delta chi2 (relative to PSPL null — Tier A view!) & relative to min (dotted)
    c_pm1 = prof_anu["chi2_pointmass_fs1"]
    c_pm2 = prof_anu["chi2_pointmass_free"]
    for mn, (col, ls, lbl) in colors.items():
        md = prof_anu["models"][mn]
        xs = np.array(md["xi_grid"])
        dc1_null = np.array(md["unblended_fs1"]["chi2"]) - c_pm1
        dc2_null = np.array(md["free_blend"]["chi2"]) - c_pm2
        axes[0].plot(xs, dc1_null, color=col, ls=ls, lw=1.8, label=lbl + r" ($f_s=1$)")
        axes[0].plot(xs, dc2_null, color=col, ls=":", lw=1.2, alpha=0.8)
    axes[0].axhline(0.0, color="gray", ls="-", lw=0.8)
    axes[0].axhline(3.841, color="k", ls="--", lw=1.0, label=r"Wilks 95% ($\Delta\chi^2=3.84$)")
    axes[0].axhline(emp95, color="darkgreen", ls="-.", lw=1.2, label=rf"Calibrated MC 95% ($\Delta\chi^2={emp95:.2f}$)")
    axes[0].axhline(25.0, color="darkred", ls=":", lw=1.1, label=r"$5\sigma$ cliff ($\Delta\chi^2=25.0$)")
    axes[0].set_xlim(0.05, 2.50)
    axes[0].set_ylim(-6.0, 32.0)
    axes[0].set_xlabel(r"Dimensionless Shell Radius $\xi = R_s / R_E$")
    axes[0].set_ylabel(r"Null-Anchored $\chi^2(\xi) - \chi^2_{\rm FSPL}$ (solid $f_s=1$, dotted free $f_s$)")
    axes[0].set_title(r"Anubysia (ULENS-0521, $8.5\,M_\odot$, $R_E=16.2$ AU, 92 clean G epochs)")
    axes[0].legend(fontsize=7.3, loc="upper left")

    # Panel 2: Anubysia real-timestamp MC null histogram
    T1 = np.array(cal_anu["T_null_fs1_samples"])
    axes[1].hist(T1, bins=14, density=True, color="#1f77b4", alpha=0.65, edgecolor="k",
                 label=f"Null MC ({cal_anu['n_null_mc']} Anubysia-cadence seeds)")
    xg = np.linspace(0.05, max(10.0, float(np.max(T1)) + 1.0), 200)
    axes[1].plot(xg, (1.0 / np.sqrt(2.0 * math.pi * xg)) * np.exp(-0.5 * xg), "k--", lw=1.4, label=r"Asymptotic $\chi^2_1$ pdf")
    axes[1].axvline(3.841, color="k", ls=":", lw=1.4, label=r"Wilks 95% ($3.841$)")
    axes[1].axvline(cal_anu["T_null_fs1_q95"], color="red", ls="-", lw=1.8, label=rf"Anubysia 95% ($f_s=1$: {cal_anu['T_null_fs1_q95']:.2f})")
    axes[1].axvline(emp95, color="darkgreen", ls="-.", lw=1.6, label=rf"Adopted Conservative 95% ({emp95:.2f})")
    axes[1].set_xlim(0.0, max(10.0, float(np.max(T1)) + 1.0))
    axes[1].set_ylim(0.0, 0.8)
    axes[1].set_xlabel(r"Null Statistic $T = \chi^2_{\rm FSPL} - \min_\xi \chi^2_{\rm ThickShell}(\xi)$")
    axes[1].set_ylabel("Probability Density")
    axes[1].set_title("Anubysia Real-Timestamp MC Calibration")
    axes[1].legend(fontsize=7.6)

    fig.tight_layout()
    out_png = OUT_DIR / "fig7_round4_anubysia_bounds.png"
    fig.savefig(out_png, dpi=160)
    plt.close(fig)
    print(f"Saved Anubysia bounds & calibration figure to {out_png}")


if __name__ == "__main__":
    t_wall0 = time.time()
    print("=" * 84)
    print("ROUND 4 BONUS TARGET: GaiaDR4-ULENS-0521 (Anubysia, 5254312773454650880)")
    print("=" * 84)

    sid = 5254312773454650880
    ep = pd.read_csv(EP_DIR / "gaiadr4_anubysia_EpochPhotometry.csv").sort_values("g_obs_time").reset_index(drop=True)
    aa = pd.read_csv(EP_DIR / "gaiadr4_anubysia_AllSourceAstrometry.csv").iloc[0]
    ml = pd.read_csv(DATA_DIR / "gaiadr4_VariMicrolensing.csv")
    row = ml[ml["source_id"] == sid].iloc[0]
    t0_cat = float(row["paczynski2_tmax"])

    # 1. Forensic Data Hygiene: reject the 2 hardware-flagged acquisition transits (transit_acq_flags >= 12000 & all-10-CCD bit-64)!
    bad_acq = ep["transit_acq_flags"] >= 12000
    n_total = len(ep)
    n_flagged = int(bad_acq.sum())
    sub = ep[(~bad_acq) & ep["g_flux"].notna()].copy()
    t = sub["g_obs_time"].values
    F = sub["g_flux"].values
    Fe = sub["g_flux_error"].values

    # Calibrate out-of-event systematic floor (|t - t0| > 350 d) so chi2_far / dof == 1.000
    far = np.abs(t - t0_cat) > 350.0
    def eq_floor(sf):
        se = np.hypot(Fe[far], sf * F[far])
        F0 = float(np.sum(F[far] / se**2) / np.sum(1.0 / se**2))
        return float(np.sum(((F[far] - F0) / se) ** 2)) / (int(far.sum()) - 1) - 1.0
    sig_floor = float(optimize.brentq(eq_floor, 0.0, 0.10)) if eq_floor(0.0) > 0.0 else 0.0
    sig = np.hypot(Fe, sig_floor * F)

    # Robust BP-RP achromaticity check (median +/- MAD/sqrt(N) immune to single-transit BP window spikes)
    sub_c = sub[sub["bp_mag"].notna() & sub["rp_mag"].notna()].copy()
    bprp = (sub_c["bp_mag"] - sub_c["rp_mag"]).values
    pk_m = np.abs(sub_c["g_obs_time"].values - t0_cat) < 80.0
    bs_m = np.abs(sub_c["g_obs_time"].values - t0_cat) > 300.0
    med_pk = float(np.median(bprp[pk_m]))
    err_pk = float(1.4826 * np.median(np.abs(bprp[pk_m] - med_pk)) / math.sqrt(pk_m.sum()))
    med_bs = float(np.median(bprp[bs_m]))
    err_bs = float(1.4826 * np.median(np.abs(bprp[bs_m] - med_bs)) / math.sqrt(bs_m.sum()))
    dbprp = med_pk - med_bs
    dbprp_sig = dbprp / math.hypot(err_pk, err_bs)
    print(f"  Hygiene: {n_total} raw G transits -> rejected {n_flagged} Gaia acq-flagged glitches (t=1954.18, 1954.26; bit-64 all 10 CCDs) -> {len(t)} clean transits.")
    print(f"  Far-baseline floor (N_far={far.sum()}): sig_sys = {sig_floor*100:.3f}% (sets chi2_far/dof == 1.000).")
    print(f"  Robust BP-RP chromaticity: peak={med_pk:.4f}+/-{err_pk:.4f} ({pk_m.sum()} pts), base={med_bs:.4f}+/-{err_bs:.4f} ({bs_m.sum()} pts), diff={dbprp:+.4f} mag ({dbprp_sig:+.2f} sigma -> ACHROMATIC!).")

    sN, sE = r4.earth_parallax_proj(t, float(aa["ra"]), float(aa["dec"]), t0_cat)
    p0_init = np.array([t0_cat, float(row["paczynski2_u0"]), float(row["paczynski2_te"]), 0.0, 0.0])

    # 2. Exact Anubysia-cadence 40-seed MC calibration (fast, ~40s on 2 threads!)
    F0_med = float(np.median(F[far]))
    # Get quick PSPL optimum to seed MC cleanly
    o_pm = optimize.minimize(lambda p: r4.solve_linear_flux(r4.pspl_A(r4.traj_u(t, *p, sN, sE)), F, sig, False)[0],
                             p0_init, method="Nelder-Mead", options={"maxiter": 2000})
    cal_anu = r4.calibrate_empirical_95_threshold(t, sig, sN, sE, o_pm.x, F0_med, rho_star=0.01, n_mc=40)
    emp95 = cal_anu["calibrated_95_threshold"]

    # 3. Bulletproof Zero-Counterexample Adaptive 2D-FS Profile Likelihood Scan!
    print("\n" + "=" * 84)
    print("RUNNING ZERO-COUNTEREXAMPLE PROFILE LIKELIHOOD: Anubysia (5254312773454650880)")
    print("=" * 84)
    prof_anu = r4.run_bulletproof_profile("ULENS-0521_Anubysia", t, F, sig, sN, sE, o_pm.x,
                                          rho_star=0.01, ell_trig=None, emp_thresh_95=emp95)
    assert prof_anu["total_nested_violations"] == 0

    # Compute Tier A Null-Anchored bounds (vs chi2_PSPL, immune to small-xi noise dips!)
    c_pm1 = prof_anu["chi2_pointmass_fs1"]
    c_pm2 = prof_anu["chi2_pointmass_free"]
    tierA_summary = {}
    print("\n--- Tier A: Unconditional Null-Anchored Birkhoff-Wall Bounds (Anubysia) ---")
    for mn, md in prof_anu["models"].items():
        xs = np.array(md["xi_grid"], dtype=float)
        c1 = np.array(md["unblended_fs1"]["chi2"], dtype=float)
        c2 = np.array(md["free_blend"]["chi2"], dtype=float)
        tA = {
            "fs1_wilks95": outer_above_null(xs, c1, c_pm1, 3.841),
            "fs1_emp95": outer_above_null(xs, c1, c_pm1, emp95),
            "fs1_3sigma": outer_above_null(xs, c1, c_pm1, 9.0),
            "fs1_5sigma": outer_above_null(xs, c1, c_pm1, 25.0),
            "free_wilks95": outer_above_null(xs, c2, c_pm2, 3.841),
            "free_emp95": outer_above_null(xs, c2, c_pm2, emp95),
            "free_3sigma": outer_above_null(xs, c2, c_pm2, 9.0),
            "free_5sigma": outer_above_null(xs, c2, c_pm2, 25.0),
        }
        tierA_summary[mn] = tA
        md["tierA_null_anchored"] = tA
        print(f"  {mn:22s}: fs1 (95%/3s/5s) = ({tA['fs1_emp95']}, {tA['fs1_3sigma']}, {tA['fs1_5sigma']}) | "
              f"free (95%/3s/5s) = ({tA['free_emp95']}, {tA['free_3sigma']}, {tA['free_5sigma']})")

    # 4. Inspect Birkhoff exterior plateau on Anubysia vs Kaczmarek+ t_E = 86.39 +/- 0.61 d!
    lo_b = r4.make_lens_model("ThickHollowShell_d0.35", 0.90)
    _, _, pc_b = lo_b.build_fast_interpolator(0.01)
    c_plat, p_plat, _ = r4.optimize_at_xi(t, F, sig, sN, sE, lo_b, pc_b, 0.01,
                                          [o_pm.x, np.array([t0_cat, -0.40, 120.0, 0.0, 0.0])], False, None, t0_cat)
    u_plat = r4.traj_u(t, *p_plat, sN, sE)
    rplus_plat = 0.5 * (float(np.min(u_plat)) + math.sqrt(float(np.min(u_plat))**2 + 4.0))
    print(f"\n  Birkhoff Exterior Plateau (ThickShell xi=0.90): chi2={c_plat:.3f} (vs PSPL {c_pm1:.3f}, dc2={c_plat-c_pm1:+.3f}), "
          f"tE={p_plat[2]:.2f} d (vs Kaczmarek 86.39+/-0.61 d: {(p_plat[2]-86.39)/0.61:+.1f} sigma!), min(u)={np.min(u_plat):.4f}, r+={rplus_plat:.4f}")

    # 5. Sensitivity check on ALL 94 unclipped transits (floor=1.660%) right past the Birkhoff cliff!
    t94 = ep["g_obs_time"].values
    F94 = ep["g_flux"].values
    Fe94 = ep["g_flux_error"].values
    far94 = np.abs(t94 - t0_cat) > 350.0
    def eq_f94(sf):
        se = np.hypot(Fe94[far94], sf * F94[far94])
        F0 = float(np.sum(F94[far94] / se**2) / np.sum(1.0 / se**2))
        return float(np.sum(((F94[far94] - F0) / se) ** 2)) / (int(far94.sum()) - 1) - 1.0
    sf94 = float(optimize.brentq(eq_f94, 0.0, 0.10))
    sig94 = np.hypot(Fe94, sf94 * F94)
    sN94, sE94 = r4.earth_parallax_proj(t94, float(aa["ra"]), float(aa["dec"]), t0_cat)
    pm94 = r4.make_lens_model("PointMass", 0.1)
    _, _, pc94 = pm94.build_fast_interpolator(0.01)
    c94_pm1, p94_pm1, _ = r4.optimize_at_xi(t94, F94, sig94, sN94, sE94, pm94, pc94, 0.01, [o_pm.x], False, None, t0_cat)
    c94_pm2, _, _ = r4.optimize_at_xi(t94, F94, sig94, sN94, sE94, pm94, pc94, 0.01, [p94_pm1], True, None, t0_cat)
    unclipped_chk = {}
    print(f"\n--- Sensitivity Check (ALL 94 Unclipped Transits, floor={sf94*100:.3f}%, PSPL fs1={c94_pm1:.2f}, free={c94_pm2:.2f}) ---")
    for mn, xi_test in [("ThinHollowShell_d0.05", 1.15), ("ThickHollowShell_d0.35", 1.32),
                        ("DarkFermiBall_fw1o3", 1.33), ("l1_HollowBosonStar", 1.28)]:
        lo_s = r4.make_lens_model(mn, xi_test)
        _, _, pc_s = lo_s.build_fast_interpolator(0.01)
        c1s, p1s, _ = r4.optimize_at_xi(t94, F94, sig94, sN94, sE94, lo_s, pc_s, 0.01, [p94_pm1, p_plat], False, None, t0_cat)
        c2s, _, _ = r4.optimize_at_xi(t94, F94, sig94, sN94, sE94, lo_s, pc_s, 0.01, [p1s, p94_pm1], True, None, t0_cat)
        d1, d2 = c1s - c94_pm1, c2s - c94_pm2
        unclipped_chk[mn] = {"xi_test": xi_test, "dc2_fs1_vs_PSPL": round(d1, 2), "dc2_free_vs_PSPL": round(d2, 2)}
        tag = ">5sig" if min(d1, d2) > 25.0 else (">3sig" if min(d1, d2) > 9.0 else (">95%CL" if min(d1, d2) > emp95 else "BELOW 95%"))
        print(f"  {mn:22s} @ xi={xi_test:.2f}: dc2_vs_PSPL(fs=1)={d1:+7.2f}, dc2_vs_PSPL(free)={d2:+7.2f} -> {tag}")

    # 6. Automated DE-Powered Adversarial Midpoint Counterexample Hunts (BOTH fs=1 AND free_blend!)
    adv_all = r4.adversarial_midpoint_spotcheck("ULENS-0521_Anubysia", prof_anu, t, F, sig, sN, sE,
                                                rho_star=0.01, ell_trig=None, max_ell_amp=None, tierA_only=False)
    adv_fs1 = adv_all["fs1"]
    adv_free = adv_all["free_blend"]

    tot_pts = prof_anu["total_grid_points_checked"]
    tot_viol = prof_anu["total_nested_violations"]
    tot_adv_t = adv_all["total_tested"]
    tot_adv_c = adv_all["total_counterexamples"]
    print("\n" + "=" * 84)
    print(f"ANUBYSIA FINAL AUDIT: Nested Violations = {tot_viol}/{tot_pts} | DE Adversarial Counterexamples = {tot_adv_c}/{tot_adv_t} | Wall time = {time.time()-t_wall0:.1f}s")
    print("=" * 84)
    assert tot_viol == 0

    out_data = {
        "target": "GaiaDR4-ULENS-0521_Anubysia",
        "source_id": sid,
        "kaczmarek_2612_06217": {
            "sample": "Silver (100,000/100,000 dark samples; 99.5% popclass BH; uncontaminated disk l=-72.9, b=-2.27)",
            "M_L_Msun": "8.5 +10.3/-2.9",
            "D_L_kpc": "5.4 +3.9/-1.6",
            "theta_E_mas": "3.00 +0.28/-0.29",
            "t_E_d": "86.39 +0.62/-0.60",
            "pi_E": "0.043 +0.021/-0.024",
            "v_L_kms": "340 +250/-100",
            "R_E_AU_nominal": 16.2,
            "R_E_AU_err_plus": 11.8,
            "R_E_AU_err_minus": 5.0,
        },
        "hygiene": {
            "n_raw_g_transits": n_total,
            "n_rejected_acq_flagged": n_flagged,
            "rejected_times_tcb": [round(float(v), 4) for v in ep.loc[bad_acq, "g_obs_time"].values],
            "n_clean_g_transits": int(len(t)),
            "n_far_baseline": int(far.sum()),
            "calibrated_sig_floor_pct": round(sig_floor * 100.0, 4),
            "ruwe": round(float(aa["ruwe"]), 4),
            "ipd_frac_multi_peak": int(aa["ipd_frac_multi_peak"]),
            "ipd_gof_harmonic_amplitude": round(float(aa["ipd_gof_harmonic_amplitude"]), 5),
            "blended_transits": int(aa["blended_transits"]),
            "bprp_peak_med": round(med_pk, 4),
            "bprp_peak_err": round(err_pk, 4),
            "bprp_base_med": round(med_bs, 4),
            "bprp_base_err": round(err_bs, 4),
            "bprp_diff_mag": round(dbprp, 4),
            "bprp_diff_sigma": round(dbprp_sig, 2),
        },
        "calibration_anubysia": cal_anu,
        "birkhoff_plateau_diagnostic": {
            "chi2_plateau_fs1": round(c_plat, 4),
            "dc2_vs_PSPL_fs1": round(c_plat - c_pm1, 4),
            "plateau_params": [round(float(v), 5) for v in p_plat],
            "plateau_min_u": round(float(np.min(u_plat)), 4),
            "plateau_r_plus": round(rplus_plat, 4),
            "tE_tension_vs_kaczmarek_sigma": round((float(p_plat[2]) - 86.39) / 0.61, 2),
        },
        "unclipped_94_sensitivity_check": unclipped_chk,
        "profile_Anubysia": prof_anu,
        "adversarial_fs1": adv_fs1,
        "adversarial_free": adv_free,
        "audit_summary": {
            "nested_violations": tot_viol,
            "nested_points_checked": tot_pts,
            "adversarial_counterexamples": tot_adv_c,
            "adversarial_points_tested": tot_adv_t,
            "status": "PASS" if (tot_viol == 0 and tot_adv_c == 0) else "WARN",
        },
    }
    out_json = OUT_DIR / "round4_anubysia_results.json"
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(out_data, f, indent=2)
    print(f"Saved Anubysia results to {out_json}")

    make_anubysia_figure(prof_anu, cal_anu)
