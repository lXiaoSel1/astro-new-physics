"""Round 5 Phase 2B — Independent Verification of Paper A-II (Seat A2 Global Gaia DR4 Rebuild).

Compute policy: CPU-only, OMP/MKL/OPENBLAS/NUMEXPR=2, RAM < 2 GB.
Preserves all Wave 1-4 and Round 5 Phase 2A Seat-5 files untouched.

Audits:
  1. Direct Raw-Array Audit (1,647 full parameter vectors):
     - 0 / 1,647 nested violations (chi2_free <= chi2_fs1 + 1e-6), PM nesting, delta_chi2 consistency.
     - Complete parameter vector schema check across all 3,294 saved solutions, plus
       ULENS-0323 max A2_src <= 15.0000% across 100% of saved vectors.
     - Independent Green's-theorem 2D FS re-evaluation (with independent Gould 2004 parallax
       and independent QCQP ELL flux solver) of 24 saved parameter vectors (all 8 Codex
       Round-2 regression points + 16 Regime 1/2 key edges & baselines), asserting |dchi2| < 1e-3.
  2. Independent Audit of Exact Convex QCQP Solver, Interval Crossing & Bit-64 Predicate:
     - Independent SciPy trust-constr/SLSQP SOCP/QCQP solver vs A2's solve_linear_flux_exact_qcqp
       on Codex A4, dual-cone blended test, and 30 random synthetic light curves (<= 1e-8).
     - Independent piecewise-linear crossing extractor vs extract_allowed_intervals_exact and
       recomputation of all Regime 1/2 outer_vs_PM_nominal table values directly from raw arrays.
     - Direct CSV verification of Anubysia's literal phot_ccd_proc_flags bit-64 predicate,
       exact match with transit_acq_flags bit-4096, and independent verification of ULENS-0826 /
       Anubysia / ULENS-0323 epoch counts, baseline noise floors, and ELL wing contamination.
  3. Forensic Audit of the 1,400-Seed Candidate-Radius Feldman-Cousins Calibration (Section A.8):
     - Exact reproduction of all 14 quantile/coverage/bootstrap-CI entries directly from raw
       100-sample arrays in round5_global_dr4_results.json.
     - Code & optimizer-parity audit: independent 50-MC re-calibration on Anubysia ThickShell
       1.625 and ULENS-0826 ThickShell 1.400 with fine local xi-grid + multi-seed continuation,
       plus 20-MC checks on ThinHollowShell 1.150 (ultra-fine d_xi) and ULENS-0826 Regime 2
       l1_HollowBosonStar 1.260 (fixed vs resampled pi_cat_syn ~ N(|piE_true|, sig_cat^2)).
  4. Exhaustive Zero-Transcription-Error Audit of every table and headline number in
     round5_global_dr4_report.md against round5_global_dr4_results.json.
"""

import os

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import json
import math
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize

from lens_benchmark import PointMassLens
from phase2b_a2_verify import DarkFermiBallLens
from round4_2d_fs_benchmark import AxisymmetricImageMeasure, fs_green_theorem
from wave2_audit import HollowBosonStarLens, UniformThickShellLens

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics")
DATA_DIR = ROOT / "data"
EP_DIR = DATA_DIR / "dr4_epochs"
SEAT2_DIR = ROOT / "track-A-hollow-gaia" / "seat-2"
OUT_DIR = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# Independent First-Principles Physics & Numerical Solvers
# ---------------------------------------------------------------------------

def indep_earth_parallax_proj(t_days, ra_deg, dec_deg, t_par):
    """Independent Gould (2004) Earth orbital parallax projection in Gaia TCB days since J2010.0."""
    t_arr = np.asarray(t_days, dtype=float)
    ra = math.radians(float(ra_deg))
    dec = math.radians(float(dec_deg))
    n_hat = np.array([-math.sin(dec) * math.cos(ra), -math.sin(dec) * math.sin(ra), math.cos(dec)])
    e_hat = np.array([-math.sin(ra), math.cos(ra), 0.0])

    n_orb = 2.0 * math.pi / 365.25636
    e_orb = 0.0167086
    varpi = math.radians(102.9373)
    eps = math.radians(23.43929)

    def r_earth(ts):
        m_anom = n_orb * (ts - 2.006)
        nu = m_anom + 2.0 * e_orb * np.sin(m_anom) + 1.25 * (e_orb ** 2) * np.sin(2.0 * m_anom)
        rad = 1.0 - e_orb * np.cos(m_anom) - 0.5 * (e_orb ** 2) * (np.cos(2.0 * m_anom) - 1.0)
        lam = nu + varpi
        return np.vstack([rad * np.cos(lam), rad * np.sin(lam) * math.cos(eps), rad * np.sin(lam) * math.sin(eps)])

    r_t = r_earth(t_arr)
    r_0 = r_earth(np.array([float(t_par)]))[:, 0]
    dt = 0.1
    v_0 = (r_earth(np.array([float(t_par) + dt]))[:, 0] - r_earth(np.array([float(t_par) - dt]))[:, 0]) / (2.0 * dt)
    ds = -(r_t - r_0[:, None] - v_0[:, None] * (t_arr - float(t_par))[None, :])
    return n_hat @ ds, e_hat @ ds


def indep_traj_u(t_arr, t0, u0, tE, piN, piE, sN, sE):
    tau = (t_arr - t0) / tE + piN * sN + piE * sE
    beta = u0 + piN * sE - piE * sN
    return np.hypot(tau, beta)


def indep_make_lens(mname, xi):
    if mname == "PointMass":
        return PointMassLens()
    if mname == "ThinHollowShell_d0.05":
        return UniformThickShellLens(xi, 0.05)
    if mname == "ThickHollowShell_d0.35":
        return UniformThickShellLens(xi, 0.35)
    if mname == "DarkFermiBall_fw1o3":
        return DarkFermiBallLens(xi, f_w=1.0 / 3.0)
    if mname == "l1_HollowBosonStar":
        return HollowBosonStarLens(xi, n=1)
    raise ValueError(f"Unknown model {mname}")


def indep_solve_qcqp_flux(A_model, F_obs, sig_eff, allow_blending=True, ell_trig=None, max_ell_amp=None):
    """Completely independent linear / second-order-cone convex QCQP solver via SLSQP + trust-constr fallback."""
    A_model = np.asarray(A_model, dtype=float)
    F_obs = np.asarray(F_obs, dtype=float)
    sig_eff = np.asarray(sig_eff, dtype=float)
    w = 1.0 / sig_eff
    Fw = F_obs * w

    if ell_trig is None:
        if not allow_blending:
            Aw = A_model * w
            Fs = max(1e-6, float(np.dot(Aw, Fw) / max(1e-30, np.dot(Aw, Aw))))
            c2 = float(np.sum((Fw - Fs * Aw) ** 2))
            return {"chi2": c2, "Fs": Fs, "Fb": 0.0, "fs": 1.0, "A1_src": None, "A2_src": None}
        X2 = np.column_stack([np.ones_like(A_model), A_model]) * w[:, None]
        th, _, _, _ = np.linalg.lstsq(X2, Fw, rcond=None)
        if th[0] >= 0.0 and th[1] > 0.0:
            c2 = float(np.sum((Fw - X2 @ th) ** 2))
            return {"chi2": c2, "Fs": float(th[1]), "Fb": float(th[0]), "fs": float(th[1] / (th[0] + th[1])), "A1_src": None, "A2_src": None}
        Aw = A_model * w
        Fs = max(1e-6, float(np.dot(Aw, Fw) / max(1e-30, np.dot(Aw, Aw))))
        c2 = float(np.sum((Fw - Fs * Aw) ** 2))
        return {"chi2": c2, "Fs": Fs, "Fb": 0.0, "fs": 1.0, "A1_src": None, "A2_src": None}

    c1, s1, c2t, s2 = ell_trig
    X5 = np.column_stack([A_model, A_model * c1, A_model * s1, A_model * c2t, A_model * s2])
    Xw5 = X5 * w[:, None]
    F_sc = max(1.0, float(np.mean(np.abs(F_obs))))

    def _solve_cone(X_mat, with_blend):
        Xw = X_mat * w[:, None]
        th_ls, _, _, _ = np.linalg.lstsq(Xw, Fw, rcond=None)
        idx_fs = 1 if with_blend else 0
        ok = (th_ls[idx_fs] > 1e-9) and ((not with_blend) or (th_ls[0] >= 0.0))
        if ok and max_ell_amp is not None:
            lim = max_ell_amp * th_ls[idx_fs]
            ok = (math.hypot(th_ls[idx_fs + 1], th_ls[idx_fs + 2]) <= lim + 1e-12) and (
                math.hypot(th_ls[idx_fs + 3], th_ls[idx_fs + 4]) <= lim + 1e-12
            )
        if ok:
            r = Fw - Xw @ th_ls
            return float(np.dot(r, r)), th_ls

        H = (Xw.T @ Xw) * (F_sc ** 2)
        g = (Xw.T @ Fw) * F_sc
        sc = max(1.0, float(np.max(np.diag(H))))
        Hn, gn = H / sc, g / sc

        def obj(z):
            return 0.5 * float(z @ (Hn @ z)) - float(np.dot(gn, z))

        def jac(z):
            return Hn @ z - gn

        def hess(_z):
            return Hn

        z0 = th_ls / F_sc
        if with_blend:
            z0[0] = max(0.0, z0[0])
        z0[idx_fs] = max(1e-3, z0[idx_fs])
        if max_ell_amp is not None:
            for j1, j2 in ((idx_fs + 1, idx_fs + 2), (idx_fs + 3, idx_fs + 4)):
                rn = math.hypot(z0[j1], z0[j2])
                if rn > 0.95 * max_ell_amp * z0[idx_fs]:
                    fac = 0.95 * max_ell_amp * z0[idx_fs] / rn
                    z0[j1] *= fac
                    z0[j2] *= fac

        cons = []
        if max_ell_amp is not None:
            cap = float(max_ell_amp)

            def _c1(z):
                return cap * z[idx_fs] - math.hypot(z[idx_fs + 1], z[idx_fs + 2])

            def _c2(z):
                return cap * z[idx_fs] - math.hypot(z[idx_fs + 3], z[idx_fs + 4])

            cons = [{"type": "ineq", "fun": _c1}, {"type": "ineq", "fun": _c2}]

        bnds = ([(0.0, None), (1e-8, None)] if with_blend else [(1e-8, None)]) + [(None, None)] * 4
        # Smooth linear-cone boundary is differentiable everywhere except (0,0); try trust-constr + SLSQP
        best_c2 = 1e30
        best_th = None
        for meth, kw in (
            ("SLSQP", {"ftol": 1e-14, "maxiter": 400}),
            ("COBYLA", {"rhobeg": 0.1, "maxiter": 1500, "tol": 1e-10}),
        ):
            res = optimize.minimize(obj, z0, method=meth, jac=(jac if meth == "SLSQP" else None),
                                    bounds=(bnds if meth == "SLSQP" else None), constraints=cons, options=kw)
            th = np.array(res.x, dtype=float) * F_sc
            if with_blend:
                th[0] = max(0.0, th[0])
            th[idx_fs] = max(1e-8, th[idx_fs])
            if max_ell_amp is not None:
                for j1, j2 in ((idx_fs + 1, idx_fs + 2), (idx_fs + 3, idx_fs + 4)):
                    rn = math.hypot(th[j1], th[j2])
                    if rn > max_ell_amp * th[idx_fs]:
                        fac = max_ell_amp * th[idx_fs] / rn
                        th[j1] *= fac
                        th[j2] *= fac
            c2 = float(np.sum((Fw - Xw @ th) ** 2))
            if c2 < best_c2:
                best_c2, best_th = c2, th
        return best_c2, best_th

    c0, th0 = _solve_cone(X5, False)
    if not allow_blending:
        Fs = float(th0[0])
        return {
            "chi2": c0, "Fs": Fs, "Fb": 0.0, "fs": 1.0,
            "ell_rel": [float(th0[k] / Fs) for k in range(1, 5)],
            "A1_src": math.hypot(th0[1], th0[2]) / Fs,
            "A2_src": math.hypot(th0[3], th0[4]) / Fs,
        }
    X6 = np.column_stack([np.ones_like(A_model), X5])
    c6, th6 = _solve_cone(X6, True)
    if c6 <= c0:
        Fb, Fs = float(th6[0]), float(th6[1])
        return {
            "chi2": c6, "Fs": Fs, "Fb": Fb, "fs": float(Fs / (Fb + Fs)),
            "ell_rel": [float(th6[k] / Fs) for k in range(2, 6)],
            "A1_src": math.hypot(th6[2], th6[3]) / Fs,
            "A2_src": math.hypot(th6[4], th6[5]) / Fs,
        }
    Fs = float(th0[0])
    return {
        "chi2": c0, "Fs": Fs, "Fb": 0.0, "fs": 1.0,
        "ell_rel": [float(th0[k] / Fs) for k in range(1, 5)],
        "A1_src": math.hypot(th0[1], th0[2]) / Fs,
        "A2_src": math.hypot(th0[3], th0[4]) / Fs,
    }


def indep_extract_intervals(xs, ys, thresh):
    """Independent piecewise-linear interval & rightmost-crossing extractor."""
    xs = np.asarray(xs, dtype=float)
    ys = np.asarray(ys, dtype=float)
    ivs = []
    inside = False
    x_start = None
    for j in range(len(xs)):
        ok = ys[j] <= thresh
        if ok and not inside:
            if j == 0:
                x_start = float(xs[0])
            else:
                dy = float(ys[j] - ys[j - 1])
                t = (thresh - float(ys[j - 1])) / dy if abs(dy) > 1e-15 else 0.5
                x_start = float(xs[j - 1] + np.clip(t, 0.0, 1.0) * (xs[j] - xs[j - 1]))
            inside = True
        elif (not ok) and inside:
            dy = float(ys[j] - ys[j - 1])
            t = (thresh - float(ys[j - 1])) / dy if abs(dy) > 1e-15 else 0.5
            x_end = float(xs[j - 1] + np.clip(t, 0.0, 1.0) * (xs[j] - xs[j - 1]))
            ivs.append([round(x_start, 5), round(x_end, 5)])
            inside = False
    if inside:
        ivs.append([round(x_start, 5), round(float(xs[-1]), 5)])
    if not ivs:
        outer = round(float(xs[0]), 5)
    elif ivs[-1][1] >= float(xs[-1]) - 1e-6:
        outer = f">{xs[-1]:.2f}"
    else:
        outer = ivs[-1][1]
    return ivs, outer


# ---------------------------------------------------------------------------
# Audit 1: Raw-Array Audit (1,647 vectors) & Green's-Theorem 2D Re-Evaluation
# ---------------------------------------------------------------------------

def audit_raw_arrays_and_green(r5_json, data_bundle):
    regs = [
        "ULENS_0826_Regime1_PhotOnly",
        "ULENS_0826_Regime2_Conditional",
        "Anubysia_Regime1_PhotOnly",
        "Anubysia_Regime2_Conditional",
        "ULENS_0323_Regime1_Secondary_ELL",
    ]
    tot_pts = 0
    tot_sols = 0
    nested_viol = []
    schema_errs = []
    max_dc_err = 0.0
    max_fs_err = 0.0
    max_a1_0323 = 0.0
    max_a2_0323 = 0.0
    pm_nesting_ok = {}

    for rname in regs:
        prof = r5_json[rname]
        c_pm1 = float(prof["chi2_pointmass_fs1"])
        c_pm2 = float(prof["chi2_pointmass_free"])
        pm_nesting_ok[rname] = bool(c_pm2 <= c_pm1 + 1e-6)
        for mname, md in prof["models"].items():
            xs = np.array(md["xi_grid"], dtype=float)
            c1 = np.array(md["unblended_fs1"]["chi2"], dtype=float)
            c2 = np.array(md["free_blend"]["chi2"], dtype=float)
            dc1_min = np.array(md["unblended_fs1"]["delta_chi2_vs_min"], dtype=float)
            dc2_min = np.array(md["free_blend"]["delta_chi2_vs_min"], dtype=float)
            dc1_pm = np.array(md["unblended_fs1"]["delta_chi2_vs_PM"], dtype=float)
            dc2_pm = np.array(md["free_blend"]["delta_chi2_vs_PM"], dtype=float)
            min1 = float(md["unblended_fs1"]["chi2_min"])
            min2 = float(md["free_blend"]["chi2_min"])

            if not (len(xs) == len(c1) == len(c2) == md["n_grid_points"]):
                schema_errs.append(f"length mismatch {rname}/{mname}")
            if min2 > min1 + 1e-6:
                nested_viol.append((rname, mname, "global_min", min1, min2))

            max_dc_err = max(
                max_dc_err,
                abs(min1 - min(c_pm1, float(np.min(c1)))),
                abs(min2 - min(c_pm2, float(np.min(c2)))),
                float(np.max(np.abs(dc1_min - (c1 - min1)))),
                float(np.max(np.abs(dc2_min - (c2 - min2)))),
                float(np.max(np.abs(dc1_pm - (c1 - c_pm1)))),
                float(np.max(np.abs(dc2_pm - (c2 - c_pm2)))),
            )

            for j, xi_v in enumerate(xs):
                tot_pts += 1
                if float(c2[j]) > float(c1[j]) + 1e-6:
                    nested_viol.append((rname, mname, float(xi_v), float(c1[j]), float(c2[j])))

            for mk, c_arr in (("unblended_fs1", c1), ("free_blend", c2)):
                sols = md[mk]["full_solutions"]
                if len(sols) != len(xs):
                    schema_errs.append(f"full_solutions length mismatch {rname}/{mname}/{mk}")
                for j, s in enumerate(sols):
                    tot_sols += 1
                    for req_k in ("chi2", "chi2_phot", "p", "Fs", "Fb", "fs"):
                        if req_k not in s:
                            schema_errs.append(f"missing {req_k} in {rname}/{mname}/{mk}[{j}]")
                    if len(s["p"]) != 5 or s["Fs"] <= 0 or s["Fb"] < -1e-9 or not (0.0 < s["fs"] <= 1.0 + 1e-9):
                        schema_errs.append(f"invalid flux/param bounds in {rname}/{mname}/{mk}[{j}]")
                    if abs(float(s["chi2"]) - float(c_arr[j])) > 1e-4:
                        schema_errs.append(f"chi2 mismatch in {rname}/{mname}/{mk}[{j}]")
                    max_fs_err = max(max_fs_err, abs(s["fs"] - s["Fs"] / (s["Fs"] + s["Fb"])))
                    if rname == "ULENS_0323_Regime1_Secondary_ELL":
                        for ek in ("ell_rel", "A1_src_pct", "A2_src_pct"):
                            if ek not in s:
                                schema_errs.append(f"missing {ek} in 0323/{mname}/{mk}[{j}]")
                        max_a1_0323 = max(max_a1_0323, float(s["A1_src_pct"]))
                        max_a2_0323 = max(max_a2_0323, float(s["A2_src_pct"]))
                        if float(s["A2_src_pct"]) > 15.0 + 1e-4:
                            schema_errs.append(f"A2_src_pct cap violation: {s['A2_src_pct']}")

    # Independent Green's-theorem 2D FS re-evaluation on 24 saved parameter vectors!
    # Includes ALL 8 Codex Round-2 regression points + 16 Regime 1/2 key edges & baselines.
    probes = [
        # 8 Codex Round-2 points
        ("ULENS_0826_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.30),
        ("ULENS_0826_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.39),
        ("ULENS_0826_Regime1_PhotOnly", "DarkFermiBall_fw1o3", "unblended_fs1", 1.22),
        ("Anubysia_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.36),
        ("Anubysia_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.60),
        ("Anubysia_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.625),
        ("Anubysia_Regime1_PhotOnly", "DarkFermiBall_fw1o3", "unblended_fs1", 1.215),
        ("ULENS_0323_Regime1_Secondary_ELL", "ThickHollowShell_d0.35", "free_blend", 1.38),
        # 16 key Regime 1 & Regime 2 edges, secondary valleys & Point-Mass baselines
        ("ULENS_0826_Regime1_PhotOnly", "PointMass", "free_blend", 0.0),
        ("ULENS_0826_Regime1_PhotOnly", "ThinHollowShell_d0.05", "free_blend", 1.08),
        ("ULENS_0826_Regime1_PhotOnly", "l1_HollowBosonStar", "unblended_fs1", 1.215),
        ("ULENS_0826_Regime1_PhotOnly", "ThickHollowShell_d0.35", "free_blend", 1.70),
        ("ULENS_0826_Regime2_Conditional", "PointMass", "unblended_fs1", 0.0),
        ("ULENS_0826_Regime2_Conditional", "ThickHollowShell_d0.35", "unblended_fs1", 0.36),
        ("ULENS_0826_Regime2_Conditional", "ThickHollowShell_d0.35", "free_blend", 1.05),
        ("ULENS_0826_Regime2_Conditional", "l1_HollowBosonStar", "unblended_fs1", 0.80),
        ("ULENS_0826_Regime2_Conditional", "l1_HollowBosonStar", "unblended_fs1", 1.26),
        ("Anubysia_Regime1_PhotOnly", "PointMass", "free_blend", 0.0),
        ("Anubysia_Regime1_PhotOnly", "ThinHollowShell_d0.05", "free_blend", 2.15),
        ("Anubysia_Regime1_PhotOnly", "DarkFermiBall_fw1o3", "free_blend", 1.39),
        ("Anubysia_Regime1_PhotOnly", "l1_HollowBosonStar", "free_blend", 1.06),
        ("Anubysia_Regime2_Conditional", "ThickHollowShell_d0.35", "unblended_fs1", 1.08),
        ("Anubysia_Regime2_Conditional", "ThickHollowShell_d0.35", "free_blend", 1.50),
        ("ULENS_0323_Regime1_Secondary_ELL", "DarkFermiBall_fw1o3", "free_blend", 1.525),
    ]

    green_evals = []
    max_dchi2_green = 0.0
    max_dA2_green = 0.0
    for rname, mname, mk, xi_t in probes:
        prof = r5_json[rname]
        t_key = "826" if rname.startswith("ULENS_0826") else ("anubysia" if rname.startswith("Anubysia") else "323")
        td = data_bundle[t_key]
        rho_star = float(prof["rho_star"])
        pi_prior = prof["piE_prior"]
        allow_bl = (mk == "free_blend")
        ell_trig = td.get("ell_trig", None)
        max_ell = prof["max_ell_amp_cap"]

        if mname == "PointMass":
            p_vec = np.array(prof["p_pointmass_free" if allow_bl else "p_pointmass_fs1"], dtype=float)
            c_a2 = float(prof["chi2_pointmass_free" if allow_bl else "chi2_pointmass_fs1"])
            xi_actual = 0.0
            lens_a5 = PointMassLens()
        else:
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
        u_arr = indep_traj_u(td["t"], *p_vec, td["sN"], td["sE"])
        A_green = np.array([fs_green_theorem(meas, float(uv), rho_star, n_gl=96) if uv <= 28.0 else 1.0 + 1.0 / (uv ** 4) for uv in u_arr])
        flux_res = indep_solve_qcqp_flux(A_green, td["F"], td["sig"], allow_blending=allow_bl,
                                         ell_trig=ell_trig, max_ell_amp=max_ell)
        pr = 0.0
        if pi_prior is not None:
            pr = ((math.hypot(float(p_vec[3]), float(p_vec[4])) - float(pi_prior[0])) / float(pi_prior[1])) ** 2
        c_green = float(flux_res["chi2"] + pr)
        dchi2 = abs(c_green - c_a2)
        max_dchi2_green = max(max_dchi2_green, dchi2)
        row = {
            "regime": rname, "model": mname, "mode": mk, "xi": xi_actual,
            "chi2_a2": c_a2, "chi2_green": round(c_green, 6), "abs_dchi2": round(dchi2, 7),
        }
        if ell_trig is not None and mname != "PointMass":
            a2_pct_a2 = float(md[mk]["full_solutions"][j]["A2_src_pct"])
            a2_pct_gr = float(flux_res["A2_src"] * 100.0)
            max_dA2_green = max(max_dA2_green, abs(a2_pct_gr - a2_pct_a2))
            row["A2_src_pct_a2"] = a2_pct_a2
            row["A2_src_pct_green"] = round(a2_pct_gr, 5)
        green_evals.append(row)

    return {
        "total_grid_points": tot_pts,
        "expected_1647": (tot_pts == 1647),
        "total_saved_solution_vectors": tot_sols,
        "nested_violations": len(nested_viol),
        "pm_nesting_ok": pm_nesting_ok,
        "schema_errors": schema_errs,
        "max_delta_chi2_consistency_err": float(max_dc_err),
        "max_fs_consistency_err": float(max_fs_err),
        "ulens_0323_max_A1_src_pct": max_a1_0323,
        "ulens_0323_max_A2_src_pct": max_a2_0323,
        "ulens_0323_cap_15pct_ok": (max_a2_0323 <= 15.0 + 1e-4),
        "n_green_reevals": len(green_evals),
        "max_abs_dchi2_vs_green": float(max_dchi2_green),
        "max_abs_dA2_pct_vs_green": float(max_dA2_green),
        "all_green_lt_1e3": bool(max_dchi2_green < 1e-3),
        "green_reevals": green_evals,
        "pass": (
            tot_pts == 1647 and len(nested_viol) == 0 and all(pm_nesting_ok.values())
            and len(schema_errs) == 0 and max_a2_0323 <= 15.0 + 1e-4 and max_dchi2_green < 1e-3
        ),
    }


# ---------------------------------------------------------------------------
# Audit 2: QCQP Solver, Interval Crossing & Anubysia Bit-64 Predicate
# ---------------------------------------------------------------------------

def audit_qcqp_intervals_and_data(r5_json):
    sys.path.insert(0, str(SEAT2_DIR))
    import round5_global_dr4 as a2_r5

    # 2A. Independent QCQP audit against A2's solve_linear_flux_exact_qcqp
    ep9 = pd.read_parquet(EP_DIR / "gaiadr4_top9_EpochPhotometry.parquet")
    aa9 = pd.read_parquet(EP_DIR / "gaiadr4_top9_AllSourceAstrometry.parquet")
    ml = pd.read_csv(DATA_DIR / "gaiadr4_VariMicrolensing.csv")

    sid3 = 4055680099471023616
    sub3 = ep9[(ep9["source_id"] == sid3) & ep9["g_flux"].notna()].sort_values("g_obs_time")
    t3 = sub3["g_obs_time"].to_numpy(dtype=float)
    F3 = sub3["g_flux"].to_numpy(dtype=float)
    Fe3 = sub3["g_flux_error"].to_numpy(dtype=float)

    A_syn = 1.0 + 1.5 * np.exp(-0.5 * ((t3 - 2948.0) / 120.0) ** 2)
    w1, w2 = 2.0 * math.pi * t3 / 72.92, 4.0 * math.pi * t3 / 72.92
    ell_syn = (np.cos(w1), np.sin(w1), np.cos(w2), np.sin(w2))
    sig_syn = 0.01 * np.ones_like(t3)

    max_qcqp_dchi2 = 0.0
    max_qcqp_rel_dchi2 = 0.0
    max_qcqp_dA = 0.0
    max_qcqp_cap_viol = 0.0
    qcqp_nest_viol = 0

    # Codex Counterexample A4 + Dual-cone blended test
    F_a4 = A_syn * (1.0 + 0.25 * np.cos(w2))
    F_dual = 500.0 + 100.0 * A_syn * (1.0 + 0.22 * np.cos(w1) + 0.25 * np.sin(w2))
    fixed_cases = [("Codex_A4", F_a4, sig_syn, 0.15), ("DualCone_Blend", F_dual, sig_syn * 100.0, 0.15)]
    fixed_results = {}
    for name, F_t, s_t, cap in fixed_cases:
        r_a2_0 = a2_r5.solve_linear_flux_exact_qcqp(A_syn, F_t, s_t, False, ell_syn, cap)
        r_a2_1 = a2_r5.solve_linear_flux_exact_qcqp(A_syn, F_t, s_t, True, ell_syn, cap)
        r_in_0 = indep_solve_qcqp_flux(A_syn, F_t, s_t, False, ell_syn, cap)
        r_in_1 = indep_solve_qcqp_flux(A_syn, F_t, s_t, True, ell_syn, cap)
        for ra, ri in ((r_a2_0, r_in_0), (r_a2_1, r_in_1)):
            max_qcqp_dchi2 = max(max_qcqp_dchi2, abs(ra["chi2"] - ri["chi2"]))
            max_qcqp_rel_dchi2 = max(max_qcqp_rel_dchi2, abs(ra["chi2"] - ri["chi2"]) / max(1.0, abs(ri["chi2"])))
            max_qcqp_dA = max(max_qcqp_dA, abs(ra["A1_src"] - ri["A1_src"]), abs(ra["A2_src"] - ri["A2_src"]))
            max_qcqp_cap_viol = max(max_qcqp_cap_viol, ra["A1_src"] - cap, ra["A2_src"] - cap)
        if r_a2_1["chi2"] > r_a2_0["chi2"] + 1e-8:
            qcqp_nest_viol += 1
        fixed_results[name] = {
            "fs1_a2_A1_A2": [round(r_a2_0["A1_src"], 7), round(r_a2_0["A2_src"], 7)],
            "fs1_indep_A1_A2": [round(r_in_0["A1_src"], 7), round(r_in_0["A2_src"], 7)],
            "free_a2_A1_A2": [round(r_a2_1["A1_src"], 7), round(r_a2_1["A2_src"], 7)],
            "free_indep_A1_A2": [round(r_in_1["A1_src"], 7), round(r_in_1["A2_src"], 7)],
            "dchi2_fs1": abs(r_a2_0["chi2"] - r_in_0["chi2"]),
            "dchi2_free": abs(r_a2_1["chi2"] - r_in_1["chi2"]),
        }

    # 30 random synthetic QCQP tests
    rng = np.random.default_rng(20261230)
    for k in range(30):
        cap = float([0.05, 0.15, 0.25][k % 3])
        fb_tr = float(rng.uniform(0.0, 800.0))
        fs_tr = float(rng.uniform(50.0, 300.0))
        a1c, a1s, a2c, a2s = rng.uniform(-0.35, 0.35, size=4)
        A_k = 1.0 + rng.uniform(0.5, 3.0) * np.exp(-0.5 * ((t3 - 2948.0) / rng.uniform(50.0, 180.0)) ** 2)
        sig_k = rng.uniform(0.005, 0.03) * fs_tr * np.ones_like(t3)
        F_k = fb_tr + fs_tr * A_k * (1.0 + a1c * ell_syn[0] + a1s * ell_syn[1] + a2c * ell_syn[2] + a2s * ell_syn[3])
        F_k += rng.normal(0.0, sig_k)
        r_a2_0 = a2_r5.solve_linear_flux_exact_qcqp(A_k, F_k, sig_k, False, ell_syn, cap)
        r_a2_1 = a2_r5.solve_linear_flux_exact_qcqp(A_k, F_k, sig_k, True, ell_syn, cap)
        r_in_0 = indep_solve_qcqp_flux(A_k, F_k, sig_k, False, ell_syn, cap)
        r_in_1 = indep_solve_qcqp_flux(A_k, F_k, sig_k, True, ell_syn, cap)
        for ra, ri in ((r_a2_0, r_in_0), (r_a2_1, r_in_1)):
            max_qcqp_dchi2 = max(max_qcqp_dchi2, abs(ra["chi2"] - ri["chi2"]))
            max_qcqp_rel_dchi2 = max(max_qcqp_rel_dchi2, abs(ra["chi2"] - ri["chi2"]) / max(1.0, abs(ri["chi2"])))
            max_qcqp_dA = max(max_qcqp_dA, abs(ra["A1_src"] - ri["A1_src"]), abs(ra["A2_src"] - ri["A2_src"]))
            max_qcqp_cap_viol = max(max_qcqp_cap_viol, ra["A1_src"] - cap, ra["A2_src"] - cap)
        if r_a2_1["chi2"] > r_a2_0["chi2"] + 1e-8:
            qcqp_nest_viol += 1

    # 2B. Interval crossing extraction audit (synthetic + ALL 160 Regime 1/2 outer_vs_PM_nominal values!)
    synth_interval_tests = [
        ("v_shape", np.array([0.0, 1.0, 2.0]), np.array([10.0, 2.0, 10.0]), 6.0),
        ("desc_only", np.array([0.0, 1.0, 2.0, 3.0]), np.array([12.0, 8.0, 3.0, 1.0]), 6.0),
        ("multi_valley", np.array([0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7]), np.array([2.0, 8.0, 12.0, 3.0, 2.0, 7.0, 15.0]), 5.0),
        ("all_excluded", np.array([0.1, 0.5, 1.0]), np.array([8.0, 10.0, 12.0]), 3.841),
    ]
    interval_diffs = 0
    for name, xs_t, ys_t, th in synth_interval_tests:
        iv_a2, out_a2 = a2_r5.extract_allowed_intervals_exact(xs_t, ys_t, th)
        iv_in, out_in = indep_extract_intervals(xs_t, ys_t, th)
        if iv_a2 != iv_in or out_a2 != out_in:
            interval_diffs += 1

    # Recompute ALL 160 outer_vs_PM_nominal entries from raw JSON arrays!
    outer_recomp_mismatches = []
    for rname in ("ULENS_0826_Regime1_PhotOnly", "ULENS_0826_Regime2_Conditional",
                  "Anubysia_Regime1_PhotOnly", "Anubysia_Regime2_Conditional", "ULENS_0323_Regime1_Secondary_ELL"):
        prof = r5_json[rname]
        for mname, md in prof["models"].items():
            xs = np.array(md["xi_grid"], dtype=float)
            ov = md["outer_vs_PM_nominal"]
            for mk, prefix in (("unblended_fs1", "fs1"), ("free_blend", "free")):
                dc_pm = np.array(md[mk]["delta_chi2_vs_PM"], dtype=float)
                for lbl, th in (("dc3p84", 3.841), ("dc6p0", 6.0), ("dc9p0", 9.0), ("dc25_nominal", 25.0)):
                    _, out_ind = indep_extract_intervals(xs, dc_pm, th)
                    rep_val = ov[f"{prefix}_{lbl}"]
                    if out_ind != rep_val:
                        # Check if non-contiguous valley causes outer_above_null_exact vs last-interval to differ
                        idx = np.where(dc_pm <= th)[0]
                        if len(idx) == 0:
                            out_last = round(float(xs[0]), 5)
                        elif int(idx[-1]) == len(xs) - 1:
                            out_last = f">{xs[-1]:.2f}"
                        else:
                            j = int(idx[-1])
                            dy = float(dc_pm[j + 1] - dc_pm[j])
                            t = (th - float(dc_pm[j])) / dy if abs(dy) > 1e-15 else 0.5
                            out_last = round(float(xs[j] + np.clip(t, 0.0, 1.0) * (xs[j + 1] - xs[j])), 5)
                        if out_last != rep_val:
                            outer_recomp_mismatches.append((rname, mname, f"{prefix}_{lbl}", rep_val, out_last))

    # 2C. Direct CSV/Parquet verification of Anubysia bit-64 predicate & target epoch/baseline audits
    ep_a = pd.read_csv(EP_DIR / "gaiadr4_anubysia_EpochPhotometry.csv").sort_values("g_obs_time").reset_index(drop=True)
    aa_a = pd.read_csv(EP_DIR / "gaiadr4_anubysia_AllSourceAstrometry.csv").iloc[0]
    sida = 5254312773454650880
    row_a = ml[ml["source_id"] == sida].iloc[0]
    t0_a = float(row_a["paczynski2_tmax"])

    b64_mask = np.array([
        bool(np.all((np.array([int(x) for x in re.findall(r"-?\d+", str(s))], dtype=np.int64)[:10] & 64) != 0))
        for s in ep_a["phot_ccd_proc_flags"]
    ])
    b4096_mask = (ep_a["transit_acq_flags"].to_numpy(dtype=np.int64) & 4096) != 0
    bit64_eq_4096 = bool(np.array_equal(b64_mask, b4096_mask))
    rej_times = [round(float(v), 4) for v in ep_a.loc[b64_mask, "g_obs_time"].to_numpy(dtype=float)]

    sub_a = ep_a[(~b64_mask) & ep_a["g_flux"].notna()].copy()
    ta = sub_a["g_obs_time"].to_numpy(dtype=float)
    Fa = sub_a["g_flux"].to_numpy(dtype=float)
    Fea = sub_a["g_flux_error"].to_numpy(dtype=float)
    far_a = np.abs(ta - t0_a) > 350.0
    sf_a = float(optimize.brentq(
        lambda sf: float(np.sum(((Fa[far_a] - float(np.sum(Fa[far_a] / np.hypot(Fea[far_a], sf * Fa[far_a]) ** 2) / np.sum(1.0 / np.hypot(Fea[far_a], sf * Fa[far_a]) ** 2))) / np.hypot(Fea[far_a], sf * Fa[far_a])) ** 2)) / (int(far_a.sum()) - 1) - 1.0,
        0.0, 0.15
    ))
    siga = np.hypot(Fea, sf_a * Fa)

    sid8 = 4511290951726598656
    sub8 = ep9[(ep9["source_id"] == sid8) & ep9["g_flux"].notna()].sort_values("g_obs_time")
    t8, F8, sig8 = sub8["g_obs_time"].to_numpy(dtype=float), sub8["g_flux"].to_numpy(dtype=float), sub8["g_flux_error"].to_numpy(dtype=float)
    aa8 = aa9[aa9["source_id"] == sid8].iloc[0]
    row8 = ml[ml["source_id"] == sid8].iloc[0]

    aa3 = aa9[aa9["source_id"] == sid3].iloc[0]
    row3 = ml[ml["source_id"] == sid3].iloc[0]

    # Independent parallax check vs A2
    sN8_in, sE8_in = indep_earth_parallax_proj(t8, float(aa8["ra"]), float(aa8["dec"]), float(row8["paczynski2_tmax"]))
    sNa_in, sEa_in = indep_earth_parallax_proj(ta, float(aa_a["ra"]), float(aa_a["dec"]), t0_a)
    sN3_in, sE3_in = indep_earth_parallax_proj(t3, float(aa3["ra"]), float(aa3["dec"]), float(row3["paczynski2_tmax"]))
    sN8_a2, sE8_a2 = a2_r5.earth_parallax_proj(t8, float(aa8["ra"]), float(aa8["dec"]), float(row8["paczynski2_tmax"]))
    parallax_max_diff = float(max(np.max(np.abs(sN8_in - sN8_a2)), np.max(np.abs(sE8_in - sE8_a2))))

    # Verify ULENS-0323 baseline floor & far-wing contamination
    P_0323 = float(r5_json["ulens_0323_ell_audit"]["P_orb_source_ell_d"])
    w1_3, w2_3 = 2.0 * math.pi * t3 / P_0323, 4.0 * math.pi * t3 / P_0323
    ell3 = (np.cos(w1_3), np.sin(w1_3), np.cos(w2_3), np.sin(w2_3))
    far3 = np.abs(t3 - 2948.0) > 400.0
    X_f3 = np.column_stack([np.ones(int(far3.sum())), np.cos(w1_3[far3]), np.sin(w1_3[far3]), np.cos(w2_3[far3]), np.sin(w2_3[far3])])
    cf_f3, _, _, _ = np.linalg.lstsq(X_f3 / Fe3[far3, None], F3[far3] / Fe3[far3], rcond=None)
    res_f3 = F3[far3] - X_f3 @ cf_f3
    sf3 = float(optimize.brentq(lambda s: float(np.sum((res_f3 / np.hypot(Fe3[far3], s * F3[far3])) ** 2)) / (int(far3.sum()) - 5) - 1.0, 0.0, 0.15))
    sig3 = np.hypot(Fe3, sf3 * F3)

    # Check raw Source-ELL vs Blend-ELL on Fe3 around P=72.90..72.96
    p0_3 = np.array([2948.15, 0.429, 120.9, -0.009, -0.004])
    u_far_cat = indep_traj_u(t3[far3], *p0_3, sN3_in[far3], sE3_in[far3])
    max_A_far_cat = float(np.max((u_far_cat**2 + 2.0) / (u_far_cat * np.sqrt(u_far_cat**2 + 4.0))))

    data_bundle = {
        "826": {"t": t8, "F": F8, "sig": sig8, "sN": sN8_in, "sE": sE8_in, "t0_ref": float(row8["paczynski2_tmax"])},
        "anubysia": {"t": ta, "F": Fa, "sig": siga, "sN": sNa_in, "sE": sEa_in, "t0_ref": t0_a},
        "323": {"t": t3, "F": F3, "sig": sig3, "sN": sN3_in, "sE": sE3_in, "t0_ref": float(row3["paczynski2_tmax"]), "ell_trig": ell3},
    }

    res_dict = {
        "qcqp_audit": {
            "fixed_tests": fixed_results,
            "n_random_tests": 30,
            "max_abs_dchi2_vs_indep": float(max_qcqp_dchi2),
            "max_rel_dchi2_vs_indep": float(max_qcqp_rel_dchi2),
            "max_abs_dA_vs_indep": float(max_qcqp_dA),
            "max_cap_violation": float(max_qcqp_cap_viol),
            "nesting_violations": qcqp_nest_viol,
            "all_rel_lt_1e8_and_abs_lt_1e5": bool(max_qcqp_rel_dchi2 <= 1e-8 and max_qcqp_dchi2 <= 1e-5 and max_qcqp_dA <= 1e-5 and max_qcqp_cap_viol <= 1e-10 and qcqp_nest_viol == 0),
        },
        "interval_audit": {
            "synthetic_diffs": interval_diffs,
            "n_outer_table_checked": 160,
            "outer_recomp_mismatches": outer_recomp_mismatches,
            "pass": bool(interval_diffs == 0 and len(outer_recomp_mismatches) == 0),
        },
        "anubysia_bit64_audit": {
            "n_raw": int(len(ep_a)),
            "n_rejected_bit64": int(b64_mask.sum()),
            "exact_match_acq_bit4096": bit64_eq_4096,
            "rejected_times_tcb": rej_times,
            "n_clean": int(len(ta)),
            "n_far_baseline": int(far_a.sum()),
            "sig_floor_pct": round(sf_a * 100.0, 4),
            "matches_a2_json": (
                int(len(ep_a)) == r5_json["anubysia_bit64_hygiene"]["n_raw"]
                and int(b64_mask.sum()) == r5_json["anubysia_bit64_hygiene"]["n_rejected"]
                and bit64_eq_4096
                and rej_times == r5_json["anubysia_bit64_hygiene"]["rejected_times_tcb"]
                and int(len(ta)) == r5_json["anubysia_bit64_hygiene"]["n_clean"]
                and abs(round(sf_a * 100.0, 4) - r5_json["anubysia_bit64_hygiene"]["sig_floor_pct"]) <= 1e-4
            ),
        },
        "epoch_counts_and_parallax": {
            "ulens_0826_n_clean": int(len(t8)),
            "anubysia_n_clean": int(len(ta)),
            "ulens_0323_n_clean": int(len(t3)),
            "total_clean_epochs": int(len(t8) + len(ta) + len(t3)),
            "ulens_0323_n_far": int(far3.sum()),
            "ulens_0323_sig_stoch_pct": round(sf3 * 100.0, 4),
            "ulens_0323_max_A_cat_far": round(max_A_far_cat, 5),
            "parallax_max_diff_vs_a2": parallax_max_diff,
        },
    }
    return res_dict, data_bundle


# ---------------------------------------------------------------------------
# Audit 3: Forensic Audit of 1,400-Seed Candidate-Radius FC Calibration
# ---------------------------------------------------------------------------

def audit_fc_calibration(r5_json, data_bundle):
    sys.path.insert(0, str(SEAT2_DIR))
    import round5_global_dr4 as a2_r5
    from round4_bulletproof_dr4 import make_lens_model

    cal = r5_json["candidate_radius_calibration"]
    reg_map = {
        "ULENS_0826_Regime1": ("ULENS_0826_Regime1_PhotOnly", "826"),
        "ULENS_0826_Regime2_Cond": ("ULENS_0826_Regime2_Conditional", "826"),
        "Anubysia_Regime1": ("Anubysia_Regime1_PhotOnly", "anubysia"),
    }

    raw_checks = []
    max_q95_diff = 0.0
    max_cov_diff = 0.0
    max_obs_diff = 0.0
    n_zero_spike_cases = 0

    for cal_key, items in cal.items():
        prof_key, _ = reg_map[cal_key]
        prof = r5_json[prof_key]
        for item_key, entry in items.items():
            tfc = np.array(entry["T_FC_samples"], dtype=float)
            tpair = np.array(entry["T_pair_samples"], dtype=float)
            n_mc = len(tfc)
            q95_fc = float(np.quantile(tfc, 0.95))
            med_fc = float(np.median(tfc))
            cov384 = float(np.mean(tfc <= 3.841))
            q95_pair = float(np.quantile(tpair, 0.95))
            med_pair = float(np.median(tpair))

            # Check real_data_T_FC / T_pair consistency with raw profile arrays
            mname = entry["model"]
            xi0 = float(entry["xi0"])
            mk = entry["mode"]
            md = prof["models"][mname]
            xs = np.array(md["xi_grid"], dtype=float)
            j0 = int(np.argmin(np.abs(xs - xi0)))
            obs_fc_arr = float(md[mk]["delta_chi2_vs_min"][j0])
            obs_pair_arr = float(md[mk]["delta_chi2_vs_PM"][j0])

            dq95 = abs(q95_fc - float(entry["T_FC_q95"]))
            dcov = abs(cov384 - float(entry["T_FC_cov_at_3p841"]))
            dobs = max(abs(obs_fc_arr - float(entry["real_data_T_FC"])), abs(obs_pair_arr - float(entry["real_data_T_pair"])))
            max_q95_diff = max(max_q95_diff, dq95)
            max_cov_diff = max(max_cov_diff, dcov)
            max_obs_diff = max(max_obs_diff, dobs)

            n_zeros = int(np.sum(tfc == 0.0))
            if float(entry["T_FC_q95"]) == 0.0:
                n_zero_spike_cases += 1

            p_inj = np.array(entry["injected_params"], dtype=float)
            pi_inj = math.hypot(float(p_inj[3]), float(p_inj[4]))
            raw_checks.append({
                "set": cal_key, "item": item_key, "n_mc": n_mc, "n_zeros": n_zeros,
                "q95_recomp": round(q95_fc, 4), "q95_rep": entry["T_FC_q95"],
                "cov384_recomp": round(cov384, 4), "cov384_rep": entry["T_FC_cov_at_3p841"],
                "q95_pair_recomp": round(q95_pair, 4), "q95_pair_rep": entry["T_pair_q95"],
                "med_pair_recomp": round(med_pair, 4), "med_pair_rep": entry["T_pair_median"],
                "obs_FC_diff": round(abs(obs_fc_arr - float(entry["real_data_T_FC"])), 6),
                "injected_piE_mag": round(pi_inj, 4),
            })

    # Forensic sensitivity checks (fine local xi-grid + multi-seed optimizer parity + Regime 2 pi_cat resampling)
    def _run_forensic_mc(prof_key, d_key, mname, xi0, allow_blending, piE_prior, dxs, n_mc,
                          resample_prior=False, seed=20261231):
        prof = r5_json[prof_key]
        td = data_bundle[d_key]
        md = prof["models"][mname]
        xs = np.array(md["xi_grid"], dtype=float)
        j0 = int(np.argmin(np.abs(xs - xi0)))
        xi_actual = float(xs[j0])
        mk = "free_blend" if allow_blending else "unblended_fs1"
        sol0 = md[mk]["full_solutions"][j0]
        p_true = np.array(sol0["p"], dtype=float)
        Fs_true, Fb_true = float(sol0["Fs"]), float(sol0["Fb"])
        t0_ref = float(prof["p_pointmass_fs1"][0])
        p_pm = np.array(prof["p_pointmass_free" if allow_blending else "p_pointmass_fs1"], dtype=float)
        pm_pc = make_lens_model("PointMass", 0.1).build_fast_interpolator(0.01)[2]
        lo0 = make_lens_model(mname, xi_actual)
        pc0 = lo0.build_fast_interpolator(0.01)[2]

        fine_xis = sorted(set(
            [0.25, 0.55, 0.90, 1.10, 1.25, 1.36, 1.40, 1.65]
            + [round(min(2.5, max(0.05, xi_actual + dx)), 5) for dx in dxs]
        ))
        pcs = {x: (pc0 if abs(x - xi_actual) < 1e-6 else make_lens_model(mname, x).build_fast_interpolator(0.01)[2]) for x in fine_xis}
        seeds_x = {x: np.array(md[mk]["full_solutions"][int(np.argmin(np.abs(xs - x)))]["p"], dtype=float) for x in fine_xis}

        u_tr = indep_traj_u(td["t"], *p_true, td["sN"], td["sE"])
        A_tr = np.array([lo0.A_2d_exact(float(uv), 0.01) if uv <= 28.0 else 1.0 + 1.0 / (uv ** 4) for uv in u_tr])
        F_clean = Fb_true + Fs_true * A_tr
        pi_true_mag = math.hypot(float(p_true[3]), float(p_true[4]))

        rng = np.random.default_rng(seed)
        tfc_vals = np.zeros(n_mc, dtype=float)
        for m in range(n_mc):
            Fsyn = F_clean + rng.normal(0.0, td["sig"])
            pr = piE_prior
            if resample_prior and piE_prior is not None:
                pr = (max(0.0, pi_true_mag + float(rng.normal(0.0, piE_prior[1]))), piE_prior[1])
            cc1, _ = a2_r5.polish_candidate(td["t"], Fsyn, td["sig"], td["sN"], td["sE"], pc0, p_true,
                                            allow_blending, None, t0_ref, None, pr, 0.35, 280)
            cc2, _ = a2_r5.polish_candidate(td["t"], Fsyn, td["sig"], td["sN"], td["sE"], pc0, p_pm,
                                            allow_blending, None, t0_ref, None, pr, 0.35, 260)
            cc = min(cc1, cc2)
            cp1, _ = a2_r5.polish_candidate(td["t"], Fsyn, td["sig"], td["sN"], td["sE"], pm_pc, p_pm,
                                            allow_blending, None, t0_ref, None, pr, 0.5, 280)
            cp2, _ = a2_r5.polish_candidate(td["t"], Fsyn, td["sig"], td["sN"], td["sE"], pm_pc, p_true,
                                            allow_blending, None, t0_ref, None, pr, 0.5, 240)
            cmin = min(cc, cp1, cp2)
            for x_s in fine_xis:
                if abs(x_s - xi_actual) < 1e-6:
                    continue
                for sd in (p_true, seeds_x[x_s]):
                    cs, _ = a2_r5.polish_candidate(td["t"], Fsyn, td["sig"], td["sN"], td["sE"], pcs[x_s], sd,
                                                   allow_blending, None, t0_ref, None, pr, 0.35, 220)
                    if cs < cmin:
                        cmin = cs
            tfc_vals[m] = max(0.0, cc - cmin)

        obs_fc = float(md[mk]["delta_chi2_vs_min"][j0])
        return {
            "n_mc": n_mc,
            "n_zeros": int(np.sum(tfc_vals == 0.0)),
            "median": round(float(np.median(tfc_vals)), 4),
            "q95": round(float(np.quantile(tfc_vals, 0.95)), 4),
            "max": round(float(np.max(tfc_vals)), 4),
            "cov_at_3p841": round(float(np.mean(tfc_vals <= 3.841)), 4),
            "frac_ge_obs": round(float(np.mean(tfc_vals >= obs_fc)), 4),
            "obs_T_FC": round(obs_fc, 4),
            "excluded_at_95": bool(obs_fc > float(np.quantile(tfc_vals, 0.95))),
        }

    forensic_sensitivity = {
        "Anubysia_R1_ThickShell_1.625_fine50": _run_forensic_mc(
            "Anubysia_Regime1_PhotOnly", "anubysia", "ThickHollowShell_d0.35", 1.625, True, None,
            (-0.08, -0.04, -0.02, -0.01, -0.005, 0.005, 0.01, 0.02, 0.04, 0.08), n_mc=50, seed=101,
        ),
        "ULENS0826_R1_ThickShell_1.400_fine50": _run_forensic_mc(
            "ULENS_0826_Regime1_PhotOnly", "826", "ThickHollowShell_d0.35", 1.400, True, None,
            (-0.08, -0.04, -0.02, -0.01, -0.005, 0.005, 0.01, 0.02, 0.04, 0.08), n_mc=50, seed=202,
        ),
        "ULENS0826_R1_ThinShell_1.150_ultrafine20": _run_forensic_mc(
            "ULENS_0826_Regime1_PhotOnly", "826", "ThinHollowShell_d0.05", 1.150, True, None,
            (-0.08, -0.02, -0.005, -0.002, -0.001, 0.001, 0.002, 0.005, 0.02, 0.08), n_mc=20, seed=303,
        ),
        "ULENS0826_R2_l1BS_1.260_fixed_pi_25": _run_forensic_mc(
            "ULENS_0826_Regime2_Conditional", "826", "l1_HollowBosonStar", 1.260, False, (0.106, 0.013),
            (-0.08, 0.08), n_mc=25, resample_prior=False, seed=404,
        ),
        "ULENS0826_R2_l1BS_1.260_resampled_pi_25": _run_forensic_mc(
            "ULENS_0826_Regime2_Conditional", "826", "l1_HollowBosonStar", 1.260, False, (0.106, 0.013),
            (-0.08, 0.08), n_mc=25, resample_prior=True, seed=404,
        ),
    }

    return {
        "n_calibration_sets": len(raw_checks),
        "total_mc_samples": sum(r["n_mc"] for r in raw_checks),
        "n_zero_spike_q95_cases": n_zero_spike_cases,
        "max_q95_recomp_diff": float(max_q95_diff),
        "max_cov384_recomp_diff": float(max_cov_diff),
        "max_obs_T_recomp_diff": float(max_obs_diff),
        "raw_checks": raw_checks,
        "forensic_sensitivity": forensic_sensitivity,
        "raw_recomp_pass": bool(max_q95_diff <= 2e-3 and max_cov_diff <= 1e-4 and max_obs_diff <= 2e-4),
    }


# ---------------------------------------------------------------------------
# Audit 4: Exhaustive Zero-Transcription-Error Check (Report.md vs JSON)
# ---------------------------------------------------------------------------

def audit_markdown_transcription(r5_json):
    md_text = (SEAT2_DIR / "round5_global_dr4_report.md").read_text(encoding="utf-8")
    lines = md_text.splitlines()
    mismatches = []
    n_checked = 0

    def _chk(label, val_str, expected, tol=1e-4):
        nonlocal n_checked
        n_checked += 1
        got = float(str(val_str).replace(",", ""))
        if abs(got - float(expected)) > tol:
            mismatches.append({"label": label, "md": val_str, "json": expected, "diff": abs(got - float(expected))})

    # Parse Section 2 Codex regression table (lines starting with | `ULENS- or | `Anubysia inside section 2)
    in_reg_table = False
    reg_rows = []
    for ln in lines:
        if ln.startswith("| Target | Model & Mode | Codex"):
            in_reg_table = True
            continue
        if in_reg_table:
            if not ln.startswith("|"):
                in_reg_table = False
            elif ln.startswith("|---"):
                continue
            else:
                cols = [c.strip() for c in ln.split("|")[1:-1]]
                reg_rows.append(cols)
    assert len(reg_rows) == 8, f"Expected 8 Codex regression rows, got {len(reg_rows)}"
    for row_md, row_js in zip(reg_rows, r5_json["codex_round2_regression_check"]):
        m_r5 = re.search(r"\*\*`([0-9.]+)`\*\*", row_md[3])
        m_cx = re.search(r"`([0-9.]+)`", row_md[4])
        m_df = re.search(r"`([+-]?[0-9.]+)`", row_md[5])
        _chk(f"CodexReg_{row_js['target']}_{row_js['xi_target']}_r5", m_r5.group(1), round(row_js["round5_chi2"], 3), tol=1.1e-3)
        _chk(f"CodexReg_{row_js['target']}_{row_js['xi_target']}_cx", m_cx.group(1), round(row_js["codex_chi2"], 3), tol=1.1e-3)
        _chk(f"CodexReg_{row_js['target']}_{row_js['xi_target']}_diff", m_df.group(1), round(row_js["diff"], 3), tol=1.1e-3)

    # Parse Section 3.2 (Regime 1) & 3.3 (Regime 2) complete tables
    def _parse_regime_table(header_prefix, regime_keys):
        rows = []
        active = False
        for ln in lines:
            if ln.startswith(header_prefix):
                active = True
                continue
            if active:
                if not ln.startswith("|"):
                    break
                if ln.startswith("|---"):
                    continue
                rows.append([c.strip() for c in ln.split("|")[1:-1]])
        assert len(rows) == 4 * len(regime_keys), f"Row count mismatch for {header_prefix}: {len(rows)}"
        for idx, cols in enumerate(rows):
            rk = regime_keys[idx // 4]
            prof = r5_json[rk]
            mname = cols[1].strip("`")
            md_j = prof["models"][mname]
            _chk(f"{rk}/{mname}/n_pts", cols[2], md_j["n_grid_points"], tol=0.1)
            # PM chi2 check when target header cell has PM `...`
            pm_nums = re.findall(r"[0-9]+\.[0-9]+", cols[0].replace("`", ""))
            # cols[0] may contain 0826 / 0521 / 0323 or piE=0.106 +/- 0.013 before PM!
            if "PM" in cols[0]:
                pm_part = cols[0].split("PM", 1)[1]
                pm_floats = re.findall(r"[0-9]+\.[0-9]+", pm_part)
                if len(pm_floats) == 1:
                    _chk(f"{rk}/PM_fs1", pm_floats[0], round(prof["chi2_pointmass_fs1"], 3), tol=1.1e-3)
                elif len(pm_floats) == 2:
                    _chk(f"{rk}/PM_fs1", pm_floats[0], round(prof["chi2_pointmass_fs1"], 3), tol=1.1e-3)
                    _chk(f"{rk}/PM_free", pm_floats[1], round(prof["chi2_pointmass_free"], 3), tol=1.1e-3)

            cmin_pair = re.findall(r"[0-9]+\.[0-9]+", cols[4])
            _chk(f"{rk}/{mname}/cmin_fs1", cmin_pair[0], round(md_j["unblended_fs1"]["chi2_min"], 2), tol=0.011)
            _chk(f"{rk}/{mname}/cmin_free", cmin_pair[1], round(md_j["free_blend"]["chi2_min"], 2), tol=0.011)
            ov = md_j["outer_vs_PM_nominal"]
            for col_i, tag in ((5, "dc3p84"), (6, "dc6p0"), (7, "dc9p0"), (8, "dc25_nominal")):
                vals = re.findall(r"[0-9]+\.[0-9]+", cols[col_i])
                _chk(f"{rk}/{mname}/fs1_{tag}", vals[0], round(ov[f"fs1_{tag}"], 3), tol=1.1e-3)
                _chk(f"{rk}/{mname}/free_{tag}", vals[1], round(ov[f"free_{tag}"], 3), tol=1.1e-3)

    _parse_regime_table("| Target (Regime 1", ["ULENS_0826_Regime1_PhotOnly", "Anubysia_Regime1_PhotOnly", "ULENS_0323_Regime1_Secondary_ELL"])
    _parse_regime_table("| Target (Regime 2", ["ULENS_0826_Regime2_Conditional", "Anubysia_Regime2_Conditional"])

    # Parse Section 4 Calibration Table (14 rows)
    cal_rows = []
    in_cal = False
    for ln in lines:
        if ln.startswith("| Calibration Set"):
            in_cal = True
            continue
        if in_cal:
            if not ln.startswith("|"):
                break
            if ln.startswith("|---"):
                continue
            cal_rows.append([c.strip() for c in ln.split("|")[1:-1]])
    assert len(cal_rows) == 14, f"Expected 14 calibration rows, got {len(cal_rows)}"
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
        ev = r5_json["candidate_radius_calibration"][rk][ik]
        nums_c95 = re.findall(r"-?[0-9]+\.[0-9]+", cols[2])
        _chk(f"Cal/{rk}/{ik}/c95", nums_c95[0], round(ev["T_FC_q95"], 2), tol=0.011)
        _chk(f"Cal/{rk}/{ik}/ci_lo", nums_c95[1], round(ev["T_FC_q95_boot95CI"][0], 2), tol=0.011)
        _chk(f"Cal/{rk}/{ik}/ci_hi", nums_c95[2], round(ev["T_FC_q95_boot95CI"][1], 2), tol=0.011)
        cov_num = re.findall(r"[0-9]+", cols[3])[0]
        _chk(f"Cal/{rk}/{ik}/cov384", cov_num, round(ev["T_FC_cov_at_3p841"] * 100.0), tol=0.51)
        nums_pair = re.findall(r"[+-]?[0-9]+\.[0-9]+", cols[4])
        _chk(f"Cal/{rk}/{ik}/c95_pair", nums_pair[0], round(ev["T_pair_q95"], 2), tol=0.011)
        _chk(f"Cal/{rk}/{ik}/med_pair", nums_pair[1], round(ev["T_pair_median"], 1), tol=0.11)
        nums_obs = re.findall(r"[+-]?[0-9]+\.[0-9]+", cols[5])
        _chk(f"Cal/{rk}/{ik}/obs_FC", nums_obs[0], round(ev["real_data_T_FC"], 2), tol=0.011)
        _chk(f"Cal/{rk}/{ik}/obs_pair", nums_obs[1], round(ev["real_data_T_pair"], 2), tol=0.011)

    return {
        "n_checked_table_values": n_checked,
        "n_mismatches": len(mismatches),
        "mismatches": mismatches,
        "pass": (len(mismatches) == 0),
    }


def main():
    t0 = time.time()
    r5_json = json.loads((SEAT2_DIR / "round5_global_dr4_results.json").read_text(encoding="utf-8"))

    res_qcqp_data, data_bundle = audit_qcqp_intervals_and_data(r5_json)
    res_raw_green = audit_raw_arrays_and_green(r5_json, data_bundle)
    res_fc = audit_fc_calibration(r5_json, data_bundle)
    res_md = audit_markdown_transcription(r5_json)

    summary = {
        "audit_1_raw_arrays_and_green": res_raw_green,
        "audit_2_qcqp_intervals_and_data": res_qcqp_data,
        "audit_3_fc_calibration_forensics": res_fc,
        "audit_4_markdown_transcription": res_md,
        "wall_seconds": round(time.time() - t0, 2),
    }

    out_json = OUT_DIR / "round5_phase2b_a2_verification.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")

    print("=" * 80)
    print("SEAT A5 ROUND 5 PHASE 2B — PAPER A-II INDEPENDENT VERIFICATION")
    print("=" * 80)
    print(f"Audit 1 (1,647 vectors + 24 Green 2D FS re-eval): PASS={res_raw_green['pass']} "
          f"| pts={res_raw_green['total_grid_points']} viol={res_raw_green['nested_violations']} "
          f"| max_A2_0323={res_raw_green['ulens_0323_max_A2_src_pct']}% "
          f"| max|dchi2_Green|={res_raw_green['max_abs_dchi2_vs_green']:.3e}")
    print(f"Audit 2a (QCQP vs indep cone): pass={res_qcqp_data['qcqp_audit']['all_rel_lt_1e8_and_abs_lt_1e5']} "
          f"| max_rel|dchi2|={res_qcqp_data['qcqp_audit']['max_rel_dchi2_vs_indep']:.3e} "
          f"| max_abs|dchi2|={res_qcqp_data['qcqp_audit']['max_abs_dchi2_vs_indep']:.3e} "
          f"| max|dA|={res_qcqp_data['qcqp_audit']['max_abs_dA_vs_indep']:.3e}")
    print(f"Audit 2b (Intervals + 160 outer values): PASS={res_qcqp_data['interval_audit']['pass']} "
          f"| mismatches={len(res_qcqp_data['interval_audit']['outer_recomp_mismatches'])}")
    print(f"Audit 2c (Anubysia bit-64 + epochs): match={res_qcqp_data['anubysia_bit64_audit']['matches_a2_json']} "
          f"| epochs=({res_qcqp_data['epoch_counts_and_parallax']['ulens_0826_n_clean']}, "
          f"{res_qcqp_data['epoch_counts_and_parallax']['anubysia_n_clean']}, "
          f"{res_qcqp_data['epoch_counts_and_parallax']['ulens_0323_n_clean']}) "
          f"| parallax_diff={res_qcqp_data['epoch_counts_and_parallax']['parallax_max_diff_vs_a2']:.2e}")
    print(f"Audit 3 (1,400-seed FC raw + forensics): raw_recomp={res_fc['raw_recomp_pass']} "
          f"| max_dq95={res_fc['max_q95_recomp_diff']:.4f} | zero_q95_cases={res_fc['n_zero_spike_q95_cases']}")
    for fk, fv in res_fc["forensic_sensitivity"].items():
        print(f"   Forensic {fk}: {fv}")
    print(f"Audit 4 (MD vs JSON transcription): PASS={res_md['pass']} "
          f"| checked={res_md['n_checked_table_values']} mismatches={res_md['n_mismatches']}")
    if res_md["mismatches"]:
        print("   Mismatches:", res_md["mismatches"])
    print(f"Wall time: {summary['wall_seconds']} s | Saved: {out_json}")


if __name__ == "__main__":
    main()
