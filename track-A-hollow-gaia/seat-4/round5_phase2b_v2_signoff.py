#!/usr/bin/env python3
"""
Seat A4 (Red Team) — Fast 2-Minute v2 Sign-Off Verification on Paper A-II (Seat A2 Round 5 v2).
CPU-only, <=2 threads, RAM < 2 GB. Preserves all prior Wave 1-5 files untouched!
Checks:
  1. SHA256 provenance, 0/1,693 nested monotonicity, 10-decimal exact A_2d_exact re-eval,
     ULENS-0323 max A2_src <= 15.0000%, unclipped-94 JSON+report check, Lake & Zheng (2017), banned-word scan.
  2. FC v2 Audit (Bug 4A prior resampling & retirement of 14.19; Bug 4B 0/14 zero c95_FC,
     pointwise secondary-valley flags, exact OBS T_FC consistency with v2 profiles).
  3. Adversarial wide-box DE + ultra-stretched probes on ThinHollowShell [2.15..2.50] across
     ULENS-0826 R1/R2, ULENS-0323 R1, and Anubysia R1/R2 right past A2's claimed v2 contours!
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
import time
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import optimize

DATA_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\data")
EP_DIR = DATA_DIR / "dr4_epochs"
SEAT2_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-2")
SEAT4_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4")

sys.path.insert(0, str(SEAT2_DIR))
import round5_global_dr4 as r5

t_start = time.time()
print("=" * 94)
print("SEAT A4 (RED TEAM) — FAST ROUND 5 v2 SIGN-OFF AUDIT ON PAPER A-II (SEAT A2)")
print("=" * 94)

rep_path = SEAT2_DIR / "round5_global_dr4_report.md"
json_path = SEAT2_DIR / "round5_global_dr4_results.json"
rep_sha = hashlib.sha256(rep_path.read_bytes()).hexdigest()
json_sha = hashlib.sha256(json_path.read_bytes()).hexdigest()
print(f"  report.md sha256 : {rep_sha[:16]}...")
print(f"  results   sha256 : {json_sha[:16]}...")

with open(json_path, "r", encoding="utf-8") as f:
    j5 = json.load(f)
rep_text = rep_path.read_text(encoding="utf-8")

# =============================================================================
# CHECK 1 — PROVENANCE, NESTING (0/1,693), QCQP CAP, HYGIENE & BANNED WORDS
# =============================================================================
print("\n[CHECK 1] 1,693-POINT NESTING, QCQP CAP, UNCLIPPED-94, CITATION & BANNED-WORD AUDIT")
prof_keys = [
    "ULENS_0826_Regime1_PhotOnly",
    "ULENS_0826_Regime2_Conditional",
    "Anubysia_Regime1_PhotOnly",
    "Anubysia_Regime2_Conditional",
    "ULENS_0323_Regime1_Secondary_ELL",
]
tot_pts, tot_viol, tot_missing = 0, 0, 0
max_A1, max_A2 = 0.0, 0.0
for pk in prof_keys:
    pr = j5[pk]
    p_pts, p_viol = 0, 0
    for mn, md in pr["models"].items():
        c1 = np.array(md["unblended_fs1"]["chi2"], dtype=float)
        c2 = np.array(md["free_blend"]["chi2"], dtype=float)
        p_pts += len(c1)
        p_viol += int(np.sum(c2 > c1 + 1e-6))
        for mk in ("unblended_fs1", "free_blend"):
            sols = md[mk]["full_solutions"]
            if len(sols) != len(c1):
                tot_missing += 1
            for s in sols:
                if "A1_src_pct" in s:
                    max_A1 = max(max_A1, float(s["A1_src_pct"]))
                    max_A2 = max(max_A2, float(s["A2_src_pct"]))
    tot_pts += p_pts; tot_viol += p_viol
    print(f"  {pk:34s}: {p_pts:3d} pts, nested_viol={p_viol}")

has_unclipped = any("unclipped" in k.lower() for k in j5.keys())
has_lake_2017 = ("Lake & Zheng (2017)" in rep_text) and ("Lake & Zheng (2016)" not in rep_text)
# Scan for banned hype / uncalibrated phrases (excluding explicit retractions/negations!)
banned_terms = ["breakthrough", "conclusively", "unassailable", "gold-plated", "revolutionary", "ironclad", "decisively proves"]
banned_hits = [w for w in banned_terms if w.lower() in rep_text.lower()]
# Check every occurrence of 5\sigma or 5σ in report to confirm strictly negated!
sig5_lines = [f"L{i+1}: {ln.strip()}" for i, ln in enumerate(rep_text.splitlines()) if ("5\\sigma" in ln or "5σ" in ln)]

print(f"  TOTAL grid points = {tot_pts} (expected 1693), nested_viol = {tot_viol}, missing_vecs = {tot_missing}")
print(f"  ULENS-0323 max A1_src = {max_A1:.4f}%, max A2_src = {max_A2:.4f}% (cap 15.0000%)")
print(f"  unclipped-94 in JSON = {has_unclipped} (keys matching: {[k for k in j5.keys() if 'unclip' in k.lower()]})")
print(f"  Lake & Zheng (2017) fixed (zero 2016) = {has_lake_2017}")
print(f"  Banned hype word hits = {banned_hits}")
print(f"  5-sigma mentions (verify strictly negated): {len(sig5_lines)}")
for sl in sig5_lines:
    print(f"    {sl[:130]}")

# =============================================================================
# CHECK 2 — FC v2 CALIBRATION AUDIT (BUG 4A, BUG 4B, OBS T_FC CONSISTENCY)
# =============================================================================
print("\n[CHECK 2] SECTION 4 CANDIDATE-RADIUS FC v2 AUDIT (14 ROWS)")
cal_all = j5["candidate_radius_calibration"]
n_rows, n_zero, n_r2_resamp, n_r2_tot = 0, 0, 0, 0
fc_issues = []
cal_to_prof = {
    "ULENS_0826_Regime1": ("ULENS_0826_Regime1_PhotOnly", "free_blend"),
    "ULENS_0826_Regime2_Cond": ("ULENS_0826_Regime2_Conditional", "unblended_fs1"),
    "Anubysia_Regime1": ("Anubysia_Regime1_PhotOnly", "free_blend"),
}
for ck, rows in cal_all.items():
    pk, mk = cal_to_prof[ck]
    pr = j5[pk]
    c_pm = float(pr["chi2_pointmass_free" if mk == "free_blend" else "chi2_pointmass_fs1"])
    for rkey, rec in rows.items():
        n_rows += 1
        c95 = float(rec["T_FC_q95"])
        if c95 <= 1e-6:
            n_zero += 1
            fc_issues.append(f"ZERO c95_FC: {ck}/{rkey}")
        if "Regime2" in ck:
            n_r2_tot += 1
            if rec.get("prior_resampled_per_mc", False):
                n_r2_resamp += 1
            else:
                fc_issues.append(f"R2 NOT RESAMPLED: {ck}/{rkey}")
        # Verify OBS T_FC matches v2 profile!
        mname = rec["model"]
        xi_act = float(rec["xi0"])
        md = pr["models"][mname]
        xs = np.array(md["xi_grid"], dtype=float)
        c_arr = np.array(md[mk]["chi2"], dtype=float)
        j0 = int(np.argmin(np.abs(xs - xi_act)))
        t_fc_expected = float(c_arr[j0] - min(c_pm, float(np.min(c_arr))))
        t_fc_json = float(rec["real_data_T_FC"])
        dt = abs(t_fc_expected - t_fc_json)
        if dt > 1e-2:
            fc_issues.append(f"OBS T_FC MISMATCH {ck}/{rkey}: json={t_fc_json:.4f} vs prof={t_fc_expected:.4f}")
        ex_type = rec.get("exclusion_type", None)
        print(f"  {ck:23s} {rkey:30s}: c95={c95:5.2f}, cov384={rec['T_FC_cov_at_3p841']:.2f}, z0={rec.get('T_FC_zero_frac', -1):.2f}, "
              f"obs_T_FC={t_fc_json:6.2f} (dt={dt:.4f}), excl={rec['excluded_at_95pct_FC']}, type={ex_type}")

l1_r2 = cal_all["ULENS_0826_Regime2_Cond"]["l1_HollowBosonStar__xi_1.260"]
print(f"  SUMMARY: {n_rows} rows, {n_zero} zero-c95 rows, R2 resampled={n_r2_resamp}/{n_r2_tot}, issues={fc_issues}")
print(f"  ULENS-0826 R2 l1 BS @ 1.260: c95_FC={l1_r2['T_FC_q95']}, cov384={l1_r2['T_FC_cov_at_3p841']}, prior_resampled={l1_r2.get('prior_resampled_per_mc')}")

# =============================================================================
# CHECK 3 — 10-DECIMAL EXACT RE-EVAL + ADVERSARIAL HIGH-XI THINSHELL PROBES!
# =============================================================================
print("\n[CHECK 3] 10-DECIMAL EXACTNESS SPOT-CHECK + ADVERSARIAL HIGH-XI THINSHELL PROBES")
ep9 = pd.read_parquet(EP_DIR / "gaiadr4_top9_EpochPhotometry.parquet")
aa9 = pd.read_parquet(EP_DIR / "gaiadr4_top9_AllSourceAstrometry.parquet")
ml = pd.read_csv(DATA_DIR / "gaiadr4_VariMicrolensing.csv")

# Load ULENS-0826
sub8 = ep9[(ep9["source_id"] == 4511290951726598656) & ep9["g_flux"].notna()].sort_values("g_obs_time").copy()
row8, aa8 = ml[ml["source_id"] == 4511290951726598656].iloc[0], aa9[aa9["source_id"] == 4511290951726598656].iloc[0]
t8, F8, sig8 = sub8["g_obs_time"].values, sub8["g_flux"].values, sub8["g_flux_error"].values
t0_8 = float(row8["paczynski2_tmax"])
sN8, sE8 = r5.earth_parallax_proj(t8, float(aa8["ra"]), float(aa8["dec"]), t0_8)

# Load Anubysia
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

# Load ULENS-0323
sub3 = ep9[(ep9["source_id"] == 4055680099471023616) & ep9["g_flux"].notna()].sort_values("g_obs_time").copy()
t3, F3, Fe3 = sub3["g_obs_time"].values, sub3["g_flux"].values, sub3["g_flux_error"].values
row3, aa3 = ml[ml["source_id"] == 4055680099471023616].iloc[0], aa9[aa9["source_id"] == 4055680099471023616].iloc[0]
t0_3 = float(row3["paczynski2_tmax"])
sN3, sE3 = r5.earth_parallax_proj(t3, float(aa3["ra"]), float(aa3["dec"]), t0_3)
P3_opt = float(j5["ulens_0323_ell_audit"]["P_orb_source_ell_d"])
w1_3, w2_3 = 2.0 * math.pi * t3 / P3_opt, 4.0 * math.pi * t3 / P3_opt
ell3 = (np.cos(w1_3), np.sin(w1_3), np.cos(w2_3), np.sin(w2_3))
sig3 = np.hypot(Fe3, (float(j5["ulens_0323_ell_audit"]["sig_stoch_pct"]) / 100.0) * F3)

tgt_map = {
    "ULENS_0826_Regime1_PhotOnly":      (t8, F8, sig8, sN8, sE8, t0_8, None, None, None),
    "ULENS_0826_Regime2_Conditional":   (t8, F8, sig8, sN8, sE8, t0_8, None, None, (0.106, 0.013)),
    "Anubysia_Regime1_PhotOnly":        (ta, Fa, siga, sNa, sEa, t0_a, None, None, None),
    "Anubysia_Regime2_Conditional":     (ta, Fa, siga, sNa, sEa, t0_a, None, None, (0.043, 0.023)),
    "ULENS_0323_Regime1_Secondary_ELL": (t3, F3, sig3, sN3, sE3, t0_3, ell3, 0.15, None),
}

# 3A: Spot-check 10 caustic/steep saved 10-decimal JSON solutions via exact un-interpolated A_2d_exact
spot_checks = [
    ("ULENS_0826_Regime1_PhotOnly", "ThinHollowShell_d0.05", "free_blend", 2.40),
    ("ULENS_0826_Regime1_PhotOnly", "DarkFermiBall_fw1o3", "unblended_fs1", 1.22),
    ("Anubysia_Regime1_PhotOnly", "ThinHollowShell_d0.05", "free_blend", 2.40),
    ("Anubysia_Regime2_Conditional", "ThinHollowShell_d0.05", "free_blend", 2.40),
    ("Anubysia_Regime1_PhotOnly", "DarkFermiBall_fw1o3", "unblended_fs1", 1.215),
    ("ULENS_0323_Regime1_Secondary_ELL", "ThinHollowShell_d0.05", "free_blend", 2.15),
    ("ULENS_0323_Regime1_Secondary_ELL", "ThickHollowShell_d0.35", "free_blend", 1.38),
]
max_reeval_err = 0.0
for pk, mn, mk, xv in spot_checks:
    t_d, F_d, sig_d, sN_d, sE_d, t0_r, et_d, mamp_d, pip_d = tgt_map[pk]
    md = j5[pk]["models"][mn]
    xs = np.array(md["xi_grid"], dtype=float)
    j = int(np.argmin(np.abs(xs - xv)))
    sol = md[mk]["full_solutions"][j]
    lo = r5.make_lens_model(mn, float(xs[j]))
    ex = r5.eval_exact_full(t_d, F_d, sig_d, sN_d, sE_d, lo, 0.01, np.array(sol["p"], dtype=float),
                            mk == "free_blend", et_d, mamp_d, pip_d)
    err = abs(float(ex["chi2"]) - float(md[mk]["chi2"][j]))
    max_reeval_err = max(max_reeval_err, err)
print(f"  10-decimal exact A_2d_exact re-eval across {len(spot_checks)} sharp caustic points: max |dchi2| = {max_reeval_err:.3e}")

# 3B: Adversarial High-xi ThinHollowShell probes!
def probe_high_xi(pk, xv, thresh_ref, label):
    t_d, F_d, sig_d, sN_d, sE_d, t0_r, et_d, mamp_d, pip_d = tgt_map[pk]
    pr = j5[pk]
    md = pr["models"]["ThinHollowShell_d0.05"]
    c_pm = float(pr["chi2_pointmass_free"])
    xs = np.array(md["xi_grid"], dtype=float)
    j_n = int(np.argmin(np.abs(xs - xv)))
    a2_c2 = float(md["free_blend"]["chi2"][j_n])
    a2_p = np.array(md["free_blend"]["full_solutions"][j_n]["p"], dtype=float)
    # Also grab 2.40 stored seed if available
    j240 = int(np.argmin(np.abs(xs - 2.40)))
    p240 = np.array(md["free_blend"]["full_solutions"][j240]["p"], dtype=float)

    lo = r5.make_lens_model("ThinHollowShell_d0.05", xv)
    ug, Ag, pc = lo.build_fast_interpolator(0.01)
    upk = float(ug[int(np.argmax(Ag))])

    def ob(p):
        t0, u0, tE, pN, pE = p
        if not (t0_r - 120.0 < t0 < t0_r + 120.0 and -2.6 < u0 < 2.6 and 15.0 <= tE <= 600.0
                and abs(pN) <= 1.22 and abs(pE) <= 1.22):
            return 1e12
        u = r5.traj_u(t_d, t0, u0, tE, pN, pE, sN_d, sE_d)
        A = np.where(u <= 28.0, pc(u), 1.0 + 1.0 / np.maximum(u, 1.0) ** 4)
        res = r5.solve_linear_flux_exact_qcqp(np.maximum(A, 1.0), F_d, sig_d, allow_blending=True,
                                              ell_trig=et_d, max_ell_amp=mamp_d)
        return res["chi2"] + r5._prior_chi2(p, pip_d)

    pi_lim = 0.25 if pip_d is not None else 1.20
    # Dedicated ultra-stretched DE focused right on the caustic ridge u0 ~ +/- upk, tE in [250, 600]
    bnds = [(t0_r - 70.0, t0_r + 70.0), (upk - 0.12, upk + 0.12), (250.0, 600.0), (-pi_lim, pi_lim), (-pi_lim, pi_lim)]
    r_de = optimize.differential_evolution(ob, bnds, maxiter=22, popsize=7, tol=1e-2, seed=9100 + int(xv * 1000), polish=False, workers=1)
    # Shift p240 by du_pk to xv
    p240_sh = p240.copy()
    p240_sh[1] = math.copysign(upk, p240[1]) if abs(p240[1]) > 0.1 else upk
    starts = [
        r_de.x,
        np.array([r_de.x[0], -r_de.x[1], r_de.x[2], r_de.x[3], r_de.x[4]]),
        a2_p,
        p240_sh,
        np.array([t0_r, +upk, 590.0, 0.005, -0.012]),
        np.array([t0_r, -upk, 590.0, 0.005, -0.012]),
    ]
    scored = sorted([(ob(s), np.asarray(s, dtype=float)) for s in starts], key=lambda z: z[0])
    best_c, best_p = scored[0]
    for _, st in scored[:3]:
        c1, p1 = r5.polish_candidate(t_d, F_d, sig_d, sN_d, sE_d, pc, st, True, et_d, t0_r, mamp_d, pip_d, scale=0.35, maxiter=500)
        if c1 < best_c:
            best_c, best_p = c1, p1
    c2, p2 = r5.polish_candidate(t_d, F_d, sig_d, sN_d, sE_d, pc, best_p, True, et_d, t0_r, mamp_d, pip_d, scale=0.08, maxiter=400)
    if c2 < best_c:
        best_c, best_p = c2, p2
    ex = r5.eval_exact_full(t_d, F_d, sig_d, sN_d, sE_d, lo, 0.01, best_p, True, et_d, mamp_d, pip_d)
    dpm = float(ex["chi2"]) - c_pm
    kill = (dpm < thresh_ref - 0.15)
    p = ex["p"]
    print(f"  {pk[:15]:15s} xi={xv:5.3f} ({label:22s}) | A4 c2={ex['chi2']:7.3f} (dPM={dpm:+6.2f}, fs={ex['fs']:.2f}, tE={p[2]:5.1f}, |piE|={math.hypot(p[3],p[4]):.3f}) "
          f"[A2@{xs[j_n]:.3f}:{a2_c2:7.3f}] -> {'KILL!!' if kill else 'HELD'}")
    return {
        "profile": pk, "xi": xv, "label": label, "thresh_ref": thresh_ref,
        "a4_chi2": round(float(ex["chi2"]), 4), "a4_dPM": round(dpm, 4),
        "a4_fs": round(float(ex["fs"]), 4), "a4_p": [round(float(v), 5) for v in p],
        "a2_nearest_xi": float(xs[j_n]), "a2_nearest_chi2": round(a2_c2, 4),
        "kill": kill,
    }

probes_v2 = [
    ("ULENS_0826_Regime1_PhotOnly",      2.400,  9.0, "0826_R1_dip_vs_dc9"),
    ("ULENS_0826_Regime1_PhotOnly",      2.445, 25.0, "0826_R1_past_dc25=2.430"),
    ("ULENS_0826_Regime1_PhotOnly",      2.500, 25.0, "0826_R1_edge_2.50"),
    ("ULENS_0826_Regime2_Conditional",   2.400, 25.0, "0826_R2_prior_kills"),
    ("ULENS_0323_Regime1_Secondary_ELL", 2.250, 25.0, "0323_R1_past_dc25=2.224"),
    ("ULENS_0323_Regime1_Secondary_ELL", 2.400, 25.0, "0323_R1_2.40_dip_hunt"),
    ("Anubysia_Regime1_PhotOnly",        2.420,  6.0, "Anu_R1_past_dc6=2.408"),
    ("Anubysia_Regime1_PhotOnly",        2.465,  9.0, "Anu_R1_past_dc9=2.450"),
    ("Anubysia_Regime2_Conditional",     2.465,  9.0, "Anu_R2_past_dc9=2.454"),
]
probe_results = [probe_high_xi(*pr) for pr in probes_v2]
n_kills = sum(1 for r in probe_results if r["kill"])

out_signoff = {
    "report_sha256": rep_sha,
    "json_sha256": json_sha,
    "tot_pts": tot_pts,
    "tot_nested_viol": tot_viol,
    "tot_missing_vecs": tot_missing,
    "ulens0323_max_A1_pct": max_A1,
    "ulens0323_max_A2_pct": max_A2,
    "has_unclipped94": has_unclipped,
    "lake_2017_fixed": has_lake_2017,
    "banned_hits": banned_hits,
    "fc_rows": n_rows,
    "fc_zero_rows": n_zero,
    "fc_r2_resampled": f"{n_r2_resamp}/{n_r2_tot}",
    "fc_issues": fc_issues,
    "max_10dec_reeval_err": max_reeval_err,
    "n_high_xi_probes": len(probe_results),
    "n_high_xi_kills": n_kills,
    "probes": probe_results,
    "wall_s": round(time.time() - t_start, 2),
}
with open(SEAT4_DIR / "round5_phase2b_v2_signoff_metrics.json", "w", encoding="utf-8") as f:
    json.dump(out_signoff, f, indent=2)

print("=" * 94)
print(f"FINAL v2 SIGN-OFF METRICS: pts={tot_pts}, viol={tot_viol}, fc_zero={n_zero}/14, fc_issues={len(fc_issues)}, "
      f"reeval_err={max_reeval_err:.2e}, high_xi_kills={n_kills}/{len(probe_results)} | wall={out_signoff['wall_s']}s")
print("=" * 94)
