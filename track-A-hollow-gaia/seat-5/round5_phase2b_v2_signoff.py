"""Round 5 Phase 2B v2 Sign-Off — Fast Independent Verification of Seat A2 Paper A-II v2.

CPU-only, OMP/MKL/OPENBLAS/NUMEXPR=2, RAM < 2 GB.
Preserves all earlier Seat-5 files untouched.
"""

import os

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import hashlib
import json
import math
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize

from lens_benchmark import PointMassLens
from round4_2d_fs_benchmark import AxisymmetricImageMeasure, fs_green_theorem
from round5_phase2b_a2_verify import (
    indep_earth_parallax_proj,
    indep_extract_intervals,
    indep_make_lens,
    indep_solve_qcqp_flux,
    indep_traj_u,
)

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics")
DATA_DIR = ROOT / "data"
EP_DIR = DATA_DIR / "dr4_epochs"
SEAT2_DIR = ROOT / "track-A-hollow-gaia" / "seat-2"
OUT_DIR = Path(__file__).resolve().parent


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    t0 = time.time()
    rep_path = SEAT2_DIR / "round5_global_dr4_report.md"
    json_path = SEAT2_DIR / "round5_global_dr4_results.json"

    sha_rep = sha256_file(rep_path)
    sha_json = sha256_file(json_path)

    md_text = rep_path.read_text(encoding="utf-8")
    r5 = json.loads(json_path.read_text(encoding="utf-8"))

    # 1. Raw-array audit (1,693 grid points / 3,386 vectors)
    regs = [
        "ULENS_0826_Regime1_PhotOnly",
        "ULENS_0826_Regime2_Conditional",
        "Anubysia_Regime1_PhotOnly",
        "Anubysia_Regime2_Conditional",
        "ULENS_0323_Regime1_Secondary_ELL",
    ]
    tot_pts = 0
    tot_sols = 0
    nested_viol = 0
    schema_errs = []
    max_a1_0323 = 0.0
    max_a2_0323 = 0.0
    outer_mismatches = []

    for rname in regs:
        prof = r5[rname]
        assert float(prof["chi2_pointmass_free"]) <= float(prof["chi2_pointmass_fs1"]) + 1e-6
        for mname, md in prof["models"].items():
            xs = np.array(md["xi_grid"], dtype=float)
            c1 = np.array(md["unblended_fs1"]["chi2"], dtype=float)
            c2 = np.array(md["free_blend"]["chi2"], dtype=float)
            tot_pts += len(xs)
            nested_viol += int(np.sum(c2 > c1 + 1e-6))

            for mk, c_arr in (("unblended_fs1", c1), ("free_blend", c2)):
                for j, s in enumerate(md[mk]["full_solutions"]):
                    tot_sols += 1
                    for k in ("chi2", "chi2_phot", "p", "Fs", "Fb", "fs"):
                        if k not in s:
                            schema_errs.append(f"missing {k} in {rname}/{mname}/{mk}[{j}]")
                    if len(s["p"]) != 5:
                        schema_errs.append(f"len(p)!=5 in {rname}/{mname}/{mk}[{j}]")
                    if rname == "ULENS_0323_Regime1_Secondary_ELL":
                        max_a1_0323 = max(max_a1_0323, float(s["A1_src_pct"]))
                        max_a2_0323 = max(max_a2_0323, float(s["A2_src_pct"]))
                        if float(s["A2_src_pct"]) > 15.0 + 1e-4:
                            schema_errs.append(f"A2 cap viol {s['A2_src_pct']}")

            # Verify outer_vs_PM_nominal against raw arrays
            ov = md["outer_vs_PM_nominal"]
            for mk, pref in (("unblended_fs1", "fs1"), ("free_blend", "free")):
                dc_pm = np.array(md[mk]["delta_chi2_vs_PM"], dtype=float)
                for lbl, th in (("dc3p84", 3.841), ("dc6p0", 6.0), ("dc9p0", 9.0), ("dc25_nominal", 25.0)):
                    _, out_in = indep_extract_intervals(xs, dc_pm, th)
                    rep_v = ov[f"{pref}_{lbl}"]
                    if out_in != rep_v:
                        if isinstance(out_in, float) and isinstance(rep_v, float) and abs(out_in - rep_v) <= 2e-5:
                            continue
                        outer_mismatches.append((rname, mname, f"{pref}_{lbl}", rep_v, out_in))

    # 2. Load real Gaia DR4 data independently and run Green's-theorem re-evaluations
    ep9 = pd.read_parquet(EP_DIR / "gaiadr4_top9_EpochPhotometry.parquet")
    aa9 = pd.read_parquet(EP_DIR / "gaiadr4_top9_AllSourceAstrometry.parquet")
    ml = pd.read_csv(DATA_DIR / "gaiadr4_VariMicrolensing.csv")

    sid8 = 4511290951726598656
    sub8 = ep9[(ep9["source_id"] == sid8) & ep9["g_flux"].notna()].sort_values("g_obs_time")
    t8, F8, sig8 = sub8["g_obs_time"].to_numpy(float), sub8["g_flux"].to_numpy(float), sub8["g_flux_error"].to_numpy(float)
    aa8 = aa9[aa9["source_id"] == sid8].iloc[0]
    row8 = ml[ml["source_id"] == sid8].iloc[0]
    sN8, sE8 = indep_earth_parallax_proj(t8, float(aa8["ra"]), float(aa8["dec"]), float(row8["paczynski2_tmax"]))

    ep_a = pd.read_csv(EP_DIR / "gaiadr4_anubysia_EpochPhotometry.csv").sort_values("g_obs_time").reset_index(drop=True)
    aa_a = pd.read_csv(EP_DIR / "gaiadr4_anubysia_AllSourceAstrometry.csv").iloc[0]
    row_a = ml[ml["source_id"] == 5254312773454650880].iloc[0]
    t0_a = float(row_a["paczynski2_tmax"])
    b64 = np.array([
        bool(np.all((np.array([int(x) for x in re.findall(r"-?\d+", str(s))], dtype=np.int64)[:10] & 64) != 0))
        for s in ep_a["phot_ccd_proc_flags"]
    ])
    # Clean-92 Anubysia
    sub_a = ep_a[(~b64) & ep_a["g_flux"].notna()].copy()
    ta, Fa, Fea = sub_a["g_obs_time"].to_numpy(float), sub_a["g_flux"].to_numpy(float), sub_a["g_flux_error"].to_numpy(float)
    far_a = np.abs(ta - t0_a) > 350.0
    sf_a = float(optimize.brentq(
        lambda sf: float(np.sum(((Fa[far_a] - float(np.sum(Fa[far_a] / np.hypot(Fea[far_a], sf * Fa[far_a]) ** 2) / np.sum(1.0 / np.hypot(Fea[far_a], sf * Fa[far_a]) ** 2))) / np.hypot(Fea[far_a], sf * Fa[far_a])) ** 2)) / (int(far_a.sum()) - 1) - 1.0,
        0.0, 0.15
    ))
    siga = np.hypot(Fea, sf_a * Fa)
    sNa, sEa = indep_earth_parallax_proj(ta, float(aa_a["ra"]), float(aa_a["dec"]), t0_a)

    # Unclipped-94 Anubysia
    t94, F94, Fe94 = ep_a["g_obs_time"].to_numpy(float), ep_a["g_flux"].to_numpy(float), ep_a["g_flux_error"].to_numpy(float)
    far94 = np.abs(t94 - t0_a) > 350.0
    sf94 = float(optimize.brentq(
        lambda sf: float(np.sum(((F94[far94] - float(np.sum(F94[far94] / np.hypot(Fe94[far94], sf * F94[far94]) ** 2) / np.sum(1.0 / np.hypot(Fe94[far94], sf * F94[far94]) ** 2))) / np.hypot(Fe94[far94], sf * F94[far94])) ** 2)) / (int(far94.sum()) - 1) - 1.0,
        0.0, 0.15
    ))
    sig94 = np.hypot(Fe94, sf94 * F94)
    sN94, sE94 = indep_earth_parallax_proj(t94, float(aa_a["ra"]), float(aa_a["dec"]), t0_a)

    # ULENS-0323
    sid3 = 4055680099471023616
    sub3 = ep9[(ep9["source_id"] == sid3) & ep9["g_flux"].notna()].sort_values("g_obs_time")
    t3, F3, Fe3 = sub3["g_obs_time"].to_numpy(float), sub3["g_flux"].to_numpy(float), sub3["g_flux_error"].to_numpy(float)
    aa3 = aa9[aa9["source_id"] == sid3].iloc[0]
    row3 = ml[ml["source_id"] == sid3].iloc[0]
    sN3, sE3 = indep_earth_parallax_proj(t3, float(aa3["ra"]), float(aa3["dec"]), float(row3["paczynski2_tmax"]))
    P_0323 = float(r5["ulens_0323_ell_audit"]["P_orb_source_ell_d"])
    w1_3, w2_3 = 2.0 * math.pi * t3 / P_0323, 4.0 * math.pi * t3 / P_0323
    ell3 = (np.cos(w1_3), np.sin(w1_3), np.cos(w2_3), np.sin(w2_3))
    far3 = np.abs(t3 - 2948.0) > 400.0
    X_f3 = np.column_stack([np.ones(int(far3.sum())), np.cos(w1_3[far3]), np.sin(w1_3[far3]), np.cos(w2_3[far3]), np.sin(w2_3[far3])])
    cf_f3, _, _, _ = np.linalg.lstsq(X_f3 / Fe3[far3, None], F3[far3] / Fe3[far3], rcond=None)
    res_f3 = F3[far3] - X_f3 @ cf_f3
    sf3 = float(optimize.brentq(lambda s: float(np.sum((res_f3 / np.hypot(Fe3[far3], s * F3[far3])) ** 2)) / (int(far3.sum()) - 5) - 1.0, 0.0, 0.15))
    sig3 = np.hypot(Fe3, sf3 * F3)

    data_map = {
        "ULENS_0826": (t8, F8, sig8, sN8, sE8, None, None),
        "Anubysia": (ta, Fa, siga, sNa, sEa, None, None),
        "ULENS_0323": (t3, F3, sig3, sN3, sE3, ell3, 0.15),
    }

    green_targets = [
        # Newly added ThinHollowShell [2.15, 2.50] solutions across all 5 regimes
        ("ULENS_0826_Regime1_PhotOnly", "ThinHollowShell_d0.05", "free_blend", 2.40),
        ("ULENS_0826_Regime1_PhotOnly", "ThinHollowShell_d0.05", "free_blend", 2.50),
        ("ULENS_0826_Regime2_Conditional", "ThinHollowShell_d0.05", "free_blend", 2.40),
        ("Anubysia_Regime1_PhotOnly", "ThinHollowShell_d0.05", "free_blend", 2.40),
        ("Anubysia_Regime1_PhotOnly", "ThinHollowShell_d0.05", "free_blend", 2.50),
        ("Anubysia_Regime2_Conditional", "ThinHollowShell_d0.05", "free_blend", 2.40),
        ("Anubysia_Regime2_Conditional", "ThinHollowShell_d0.05", "free_blend", 2.50),
        ("ULENS_0323_Regime1_Secondary_ELL", "ThinHollowShell_d0.05", "free_blend", 2.15),
        ("ULENS_0323_Regime1_Secondary_ELL", "ThinHollowShell_d0.05", "free_blend", 2.40),
        # Previously 6-decimal-sensitive DarkFermiBall caustic points (now 10-dec!)
        ("ULENS_0826_Regime1_PhotOnly", "DarkFermiBall_fw1o3", "unblended_fs1", 1.22),
        ("Anubysia_Regime1_PhotOnly", "DarkFermiBall_fw1o3", "unblended_fs1", 1.215),
    ]

    green_results = []
    max_dchi2_green = 0.0
    for rname, mname, mk, xi_t in green_targets:
        prof = r5[rname]
        t_key = "ULENS_0826" if rname.startswith("ULENS_0826") else ("Anubysia" if rname.startswith("Anubysia") else "ULENS_0323")
        t_arr, F_arr, s_arr, sN_arr, sE_arr, ell_t, cap_t = data_map[t_key]
        rho_star = float(prof["rho_star"])
        pi_prior = prof["piE_prior"]
        allow_bl = (mk == "free_blend")
        md = prof["models"][mname]
        xs = np.array(md["xi_grid"], dtype=float)
        j = int(np.argmin(np.abs(xs - xi_t)))
        xi_actual = float(xs[j])
        sol = md[mk]["full_solutions"][j]
        p_vec = np.array(sol["p"], dtype=float)
        c_a2 = float(sol["chi2"])

        lens_a5 = indep_make_lens(mname, xi_actual)
        n_sc = 80000 if mname == "DarkFermiBall_fw1o3" else 8000
        meas = AxisymmetricImageMeasure(lens_a5, n_scan=n_sc)
        u_arr = indep_traj_u(t_arr, *p_vec, sN_arr, sE_arr)
        A_gr = np.array([fs_green_theorem(meas, float(uv), rho_star, n_gl=96) if uv <= 28.0 else 1.0 + 1.0 / (uv ** 4) for uv in u_arr])
        fr = indep_solve_qcqp_flux(A_gr, F_arr, s_arr, allow_blending=allow_bl, ell_trig=ell_t, max_ell_amp=cap_t)
        pr = 0.0 if pi_prior is None else ((math.hypot(float(p_vec[3]), float(p_vec[4])) - float(pi_prior[0])) / float(pi_prior[1])) ** 2
        c_gr = float(fr["chi2"] + pr)
        dc = abs(c_gr - c_a2)
        max_dchi2_green = max(max_dchi2_green, dc)
        green_results.append((rname, mname, mk, xi_actual, c_a2, round(c_gr, 6), round(dc, 7)))

    # Also verify unclipped-94 Anubysia checks (2 vectors with Green's theorem + floor check)
    u94_blk = r5["anubysia_unclipped94_sensitivity"]
    assert abs(round(sf94 * 100.0, 4) - u94_blk["sig_floor_pct"]) <= 1e-4
    u94_green_diffs = []
    for chk in (u94_blk["checks"][0], u94_blk["checks"][3]):
        mname, xi_t = chk["model"], float(chk["xi_test"])
        meas = AxisymmetricImageMeasure(indep_make_lens(mname, xi_t), n_scan=(80000 if mname == "DarkFermiBall_fw1o3" else 8000))
        for mk_p, mk_c, bl in (("p_fs1", "chi2_fs1", False), ("p_free", "chi2_free", True)):
            p_v = np.array(chk[mk_p], dtype=float)
            u_arr = indep_traj_u(t94, *p_v, sN94, sE94)
            A_gr = np.array([fs_green_theorem(meas, float(uv), 0.01, n_gl=96) if uv <= 28.0 else 1.0 + 1.0 / (uv ** 4) for uv in u_arr])
            c_gr = indep_solve_qcqp_flux(A_gr, F94, sig94, allow_blending=bl)["chi2"]
            u94_green_diffs.append(abs(c_gr - float(chk[mk_c])))

    # 3. Verify all 14 x 100 FC calibration arrays in JSON
    cal = r5["candidate_radius_calibration"]
    n_fc_sets = 0
    n_zero_c95 = 0
    max_fc_q95_diff = 0.0
    max_fc_cov_diff = 0.0
    fc_rows = []
    for rk, items in cal.items():
        for ik, ev in items.items():
            n_fc_sets += 1
            tfc = np.array(ev["T_FC_samples"], dtype=float)
            tpair = np.array(ev["T_pair_samples"], dtype=float)
            assert len(tfc) == 100 and len(tpair) == 100
            q95 = float(np.quantile(tfc, 0.95))
            cov = float(np.mean(tfc <= 3.841))
            if float(ev["T_FC_q95"]) <= 0.0:
                n_zero_c95 += 1
            max_fc_q95_diff = max(max_fc_q95_diff, abs(q95 - float(ev["T_FC_q95"])))
            max_fc_cov_diff = max(max_fc_cov_diff, abs(cov - float(ev["T_FC_cov_at_3p841"])))
            z0_lo = float(np.mean(tfc < 1e-3))
            z0_hi = float(np.mean(tfc <= 1e-3))
            if rk == "ULENS_0826_Regime2_Cond":
                assert ev["prior_resampled_per_mc"] is True
            assert z0_lo - 1e-9 <= float(ev["T_FC_zero_frac"]) <= z0_hi + 1e-9
            fc_rows.append((rk, ik, ev["T_FC_q95"], ev["T_FC_cov_at_3p841"], ev["T_FC_zero_frac"]))

    r2_bs = cal["ULENS_0826_Regime2_Cond"]["l1_HollowBosonStar__xi_1.260"]

    # 4. Report-to-JSON transcription check across all v2 tables
    lines = md_text.splitlines()
    mismatches = []
    n_checked = 0

    def _chk(label, val_str, expected, tol=1e-4):
        nonlocal n_checked
        n_checked += 1
        got = float(str(val_str).replace(",", ""))
        if abs(got - float(expected)) > tol:
            mismatches.append((label, val_str, expected, abs(got - float(expected))))

    # Section 2 regression table (10 rows)
    in_reg = False
    reg_rows = []
    for ln in lines:
        if ln.startswith("| Target | Model & Mode | Reference"):
            in_reg = True
            continue
        if in_reg:
            if not ln.startswith("|"):
                break
            if ln.startswith("|---"):
                continue
            reg_rows.append([c.strip() for c in ln.split("|")[1:-1]])
    assert len(reg_rows) == 10
    for cols, rj in zip(reg_rows, r5["codex_round2_and_a4_regression_check"]):
        r5_s = re.search(r"\*\*`([0-9.]+)`\*\*", cols[3]).group(1)
        rf_s = re.search(r"`([0-9.]+)`", cols[4]).group(1)
        df_s = re.search(r"`([+-]?[0-9.]+)`", cols[5]).group(1)
        _chk(f"Reg_{rj['target']}_{rj['xi_target']}_r5", r5_s, round(rj["round5_chi2"], 3), tol=1.1e-3)
        _chk(f"Reg_{rj['target']}_{rj['xi_target']}_ref", rf_s, round(rj["ref_chi2"], 3), tol=1.1e-3)
        _chk(f"Reg_{rj['target']}_{rj['xi_target']}_diff", df_s, round(rj["diff"], 3), tol=1.1e-3)

    # Section 3.2 & 3.3 tables
    def _chk_reg_tbl(hdr, rkeys):
        nonlocal n_checked
        rows = []
        act = False
        for ln in lines:
            if ln.startswith(hdr):
                act = True
                continue
            if act:
                if not ln.startswith("|"):
                    break
                if ln.startswith("|---"):
                    continue
                rows.append([c.strip() for c in ln.split("|")[1:-1]])
        assert len(rows) == 4 * len(rkeys)
        for idx, cols in enumerate(rows):
            rk = rkeys[idx // 4]
            prof = r5[rk]
            mname = cols[1].strip("`")
            mdj = prof["models"][mname]
            _chk(f"{rk}/{mname}/n", cols[2], mdj["n_grid_points"], tol=0.1)
            cm = re.findall(r"[0-9]+\.[0-9]+", cols[4])
            _chk(f"{rk}/{mname}/cmin1", cm[0], round(mdj["unblended_fs1"]["chi2_min"], 2), tol=0.011)
            _chk(f"{rk}/{mname}/cmin2", cm[1], round(mdj["free_blend"]["chi2_min"], 2), tol=0.011)
            ov = mdj["outer_vs_PM_nominal"]
            for ci, tag in ((5, "dc3p84"), (6, "dc6p0"), (7, "dc9p0"), (8, "dc25_nominal")):
                # handle >2.50 strings vs numbers
                parts = [p.strip() for p in cols[ci].split("/")]
                for s_part, key_p in ((parts[0], f"fs1_{tag}"), (parts[1], f"free_{tag}")):
                    if ">" in s_part:
                        assert str(ov[key_p]).startswith(">"), (rk, mname, key_p, s_part, ov[key_p])
                        n_checked += 1
                    else:
                        v = re.findall(r"[0-9]+\.[0-9]+", s_part)[0]
                        _chk(f"{rk}/{mname}/{key_p}", v, round(ov[key_p], 3), tol=1.1e-3)

    _chk_reg_tbl("| Target (Regime 1", ["ULENS_0826_Regime1_PhotOnly", "Anubysia_Regime1_PhotOnly", "ULENS_0323_Regime1_Secondary_ELL"])
    _chk_reg_tbl("| Target (Regime 2", ["ULENS_0826_Regime2_Conditional", "Anubysia_Regime2_Conditional"])

    # Section 4 FC table (14 rows)
    cal_rows = []
    in_c = False
    for ln in lines:
        if ln.startswith("| Calibration Set"):
            in_c = True
            continue
        if in_c:
            if not ln.startswith("|"):
                break
            if ln.startswith("|---"):
                continue
            cal_rows.append([c.strip() for c in ln.split("|")[1:-1]])
    assert len(cal_rows) == 14
    cal_order = [
        ("ULENS_0826_Regime1", "ThinHollowShell_d0.05__xi_1.150"),
        ("ULENS_0826_Regime1", "ThickHollowShell_d0.35__xi_1.400"),
        ("ULENS_0826_Regime1", "ThickHollowShell_d0.35__xi_1.800"),
        ("ULENS_0826_Regime1", "DarkFermiBall_fw1o3__xi_1.260"),
        ("ULENS_0826_Regime1", "l1_HollowBosonStar__xi_1.260"),
        ("ULENS_0826_Regime2_Cond", "ThinHollowShell_d0.05__xi_1.150"),
        ("ULENS_0826_Regime2_Cond", "ThickHollowShell_d0.35__xi_1.150"),
        ("ULENS_0826_Regime2_Cond", "DarkFermiBall_fw1o3__xi_1.260"),
        ("ULENS_0826_Regime2_Cond", "l1_HollowBosonStar__xi_1.260"),
        ("Anubysia_Regime1", "ThinHollowShell_d0.05__xi_1.150"),
        ("Anubysia_Regime1", "ThickHollowShell_d0.35__xi_1.625"),
        ("Anubysia_Regime1", "ThickHollowShell_d0.35__xi_1.800"),
        ("Anubysia_Regime1", "DarkFermiBall_fw1o3__xi_1.260"),
        ("Anubysia_Regime1", "l1_HollowBosonStar__xi_1.260"),
    ]
    for cols, (rk, ik) in zip(cal_rows, cal_order):
        ev = cal[rk][ik]
        _chk(f"FC/{rk}/{ik}/z0", re.findall(r"[0-9]+", cols[2])[0], round(ev["T_FC_zero_frac"] * 100.0), tol=0.51)
        _chk(f"FC/{rk}/{ik}/med", re.findall(r"[0-9]+\.[0-9]+", cols[3])[0], round(ev["T_FC_median"], 2), tol=0.011)
        n_c = re.findall(r"-?[0-9]+\.[0-9]+", cols[4])
        _chk(f"FC/{rk}/{ik}/c95", n_c[0], round(ev["T_FC_q95"], 2), tol=0.011)
        _chk(f"FC/{rk}/{ik}/ci_lo", n_c[1], round(ev["T_FC_q95_boot95CI"][0], 2), tol=0.011)
        _chk(f"FC/{rk}/{ik}/ci_hi", n_c[2], round(ev["T_FC_q95_boot95CI"][1], 2), tol=0.011)
        _chk(f"FC/{rk}/{ik}/cov", re.findall(r"[0-9]+", cols[5])[0], round(ev["T_FC_cov_at_3p841"] * 100.0), tol=0.51)
        n_p = re.findall(r"[+-]?[0-9]+\.[0-9]+", cols[6])
        _chk(f"FC/{rk}/{ik}/c95_p", n_p[0], round(ev["T_pair_q95"], 2), tol=0.011)
        _chk(f"FC/{rk}/{ik}/med_p", n_p[1], round(ev["T_pair_median"], 1), tol=0.11)
        n_o = re.findall(r"[+-]?[0-9]+\.[0-9]+", cols[7])
        _chk(f"FC/{rk}/{ik}/obs_FC", n_o[0], round(ev["real_data_T_FC"], 2), tol=0.011)
        _chk(f"FC/{rk}/{ik}/obs_p", n_o[1], round(ev["real_data_T_pair"], 2), tol=0.011)

    # Section 5.1 unclipped-94 table (6 rows)
    u94_rows = []
    in_94 = False
    for ln in lines:
        if ln.startswith("| Model | Fixed Test"):
            in_94 = True
            continue
        if in_94:
            if not ln.startswith("|"):
                break
            if ln.startswith("|---"):
                continue
            u94_rows.append([c.strip() for c in ln.split("|")[1:-1]])
    assert len(u94_rows) == 6
    for cols, cj in zip(u94_rows, u94_blk["checks"]):
        _chk(f"u94/{cj['model']}/xi", cols[1].strip("`"), cj["xi_test"], tol=1e-4)
        _chk(f"u94/{cj['model']}/dc1", re.findall(r"[+-]?[0-9]+\.[0-9]+", cols[2])[0], round(cj["dc2_fs1_vs_PM"], 2), tol=0.011)
        _chk(f"u94/{cj['model']}/dc2", re.findall(r"[+-]?[0-9]+\.[0-9]+", cols[3])[0], round(cj["dc2_free_vs_PM"], 2), tol=0.011)
        _chk(f"u94/{cj['model']}/fs", cols[4].strip("`"), round(cj["fs_free"], 3), tol=1.1e-3)

    # 5. Hygiene / Attribution / Hype scan
    has_lake_2017 = ("Lake & Zheng (2017)" in md_text) and ("MNRAS" in md_text) and ("465" in md_text)
    hype_patterns = [
        r"\bkills?\b", r"\bforever\b", r"\bbulletproof\b", r"\bironclad\b",
        r"\birrefutable\b", r"\bgame[- ]over\b", r"\bcheckmate\b", r"\bproven beyond doubt\b",
        r"\bdefinitively ruled out\b", r"\bslam dunk\b",
    ]
    hype_hits = []
    for pat in hype_patterns:
        for m in re.finditer(pat, md_text, flags=re.IGNORECASE):
            hype_hits.append(m.group(0))

    print("=" * 80)
    print("SEAT A5 ROUND 5 PHASE 2B v2 FAST SIGN-OFF")
    print("=" * 80)
    print(f"SHA256 report.md : {sha_rep} (prefix={sha_rep[:8]})")
    print(f"SHA256 results.json: {sha_json} (prefix={sha_json[:8]})")
    print(f"Grid points: {tot_pts} (expected 1693) | Sols: {tot_sols} (expected 3386) | Nested viol: {nested_viol} | Schema errs: {len(schema_errs)}")
    print(f"ULENS-0323 max A1={max_a1_0323}%, max A2={max_a2_0323}% | Outer table mismatches: {len(outer_mismatches)}")
    print(f"Green's theorem re-eval (11 pts: 9 ThinShell[2.15,2.50] + 2 DarkFermiBall caustics): max|dchi2|={max_dchi2_green:.3e}")
    for r in green_results:
        print(f"   {r[0]:32s} {r[1]:22s} xi={r[3]:<6.4g} a2={r[4]:9.5f} green={r[5]:10.6f} |d|={r[6]:.2e}")
    print(f"Unclipped-94 Anubysia: floor={sf94*100:.4f}% (rep {u94_blk['sig_floor_pct']}%), max Green dchi2={max(u94_green_diffs):.3e}")
    print(f"FC Calibration ({n_fc_sets}x100): zero_c95_cases={n_zero_c95}/14 | max|dq95|={max_fc_q95_diff:.4e} | max|dcov|={max_fc_cov_diff:.4e}")
    print(f"   ULENS-0826 R2 l1_HollowBosonStar@1.260: c95_FC={r2_bs['T_FC_q95']}, cov@3.84={r2_bs['T_FC_cov_at_3p841']*100:.0f}%")
    print(f"MD vs JSON transcription: checked={n_checked} | mismatches={len(mismatches)}")
    if mismatches:
        print("   MISMATCHES:", mismatches)
    print(f"Lake & Zheng (2017): {has_lake_2017} | Hype hits: {len(hype_hits)} {hype_hits}")
    print(f"Wall time: {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
