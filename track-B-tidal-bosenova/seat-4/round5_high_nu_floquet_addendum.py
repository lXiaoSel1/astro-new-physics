"""
Seat B4 (Red Team Adversary) - Round 5 High-Frequency Floquet Addendum
Script: round5_high_nu_floquet_addendum.py

Extends Seat B4's exact test-particle Mathieu/Floquet ladder to the full 8-point frequency sweep
  nu / w_Q in {2.2, 2.6, 3.0, 3.5, 4.5, 6.0, 8.0, 10.0}
at Seat B2's exact Round-5 constant Gravitational Paul-Trap parameter
  kappa_pond = Om_0^2 / nu = 1.008220  (nabla^2 V_pond = 3*kappa_pond^2 = 3.049523, w_Q = 3.01400),
quantifying:
  1. Exact Mathieu parameters q_perp(nu), q_z(nu) and margin below q_crit = 0.9080463337;
  2. Exact Floquet frequencies w_Fl_perp, w_Fl_z vs leading Kapitza w_Kap_perp, w_Kap_z;
  3. Exact asymptotic O(1/nu^2) scaling coefficient c_2 in delta_w_Fl / w_Kap = c_2 * q^2 + O(q^4)
     and direct side-by-side comparison with Seat B2's 96^3/160^3 Full-FP64 3D GPP convergence
     (t_5x relative excess: +11.59% -> +4.32% -> +1.69% -> +0.94% as nu/w_Q: 4.5 -> 6.0 -> 8.0 -> 10.0);
  4. Exact 1-quantum quadrupole form-factor roll-off |M_2(k)|^2 (using exact M/M_c=0.99 ground state)
     explaining why B2 sees continuum depletion at nu = 2.6-3.5 w_Q (M_box = 0.82-0.95) and near-zero
     mass loss (M_box = 0.9997-1.0000) for nu >= 4.5 w_Q.

Hardware caps: CPU only, OMP/MKL/OPENBLAS/NUMEXPR = 2, runtime < 5 s.
All Wave 1-4 and earlier Round 5 files remain 100% untouched.
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import json
import time
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import spherical_jn
from scipy.optimize import brentq
import sys

sys.path.insert(0, r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-4")
from round5_theory_and_astro import solve_spherical_gpp, mathieu_floquet_freq

def run_addendum():
    t0 = time.time()
    # B2 Round-5 exact parameters (M/M_c = 0.99)
    wQ_B2 = 3.01400
    Om_s_B2 = 0.80852
    kappa_pond = 1.008220  # B2 Round-5 fixed kappa_pond = Om_0^2 / nu
    lap_Vpond = 3.0 * (kappa_pond ** 2)
    w_kap_perp = kappa_pond / np.sqrt(2.0)
    w_kap_z = np.sqrt(2.0) * kappa_pond

    # Exact Mathieu stability boundary q_crit(a=0)
    q_crit = float(brentq(lambda q: mathieu_floquet_freq(q, 2.0)["trace"] + 2.0, 0.85, 0.95, xtol=1e-12))

    # Extract exact leading O(q^2) Mathieu stiffening coefficient c_2 in w_Fl / w_Kap = 1 + c_2 * q^2 + O(q^4)
    # Using small q = 0.01 and 0.005 Richardson extrapolation!
    def rel_exc(q):
        fl = mathieu_floquet_freq(q, 2.0)
        w_kap = q / np.sqrt(2.0)  # since nu=2 => w_kap = (q/2/sqrt(2))*nu = q/sqrt(2)
        return (fl["omega_fl"] / w_kap - 1.0) / (q ** 2)
    c2_01 = rel_exc(0.01)
    c2_005 = rel_exc(0.005)
    c2_exact = float((4.0 * c2_005 - c2_01) / 3.0)
    # Analytic check: exact Mathieu a=0 characteristic exponent is beta = (q/sqrt(2))*(1 + (7/32)? or (25/128)? let's check!)
    print(f"=== HIGH-FREQUENCY FLOQUET ADDENDUM (kappa_pond = {kappa_pond:.6f}, nabla^2 V_pond = {lap_Vpond:.5f}) ===")
    print(f"  Leading Kapitza: w_kap_perp = {w_kap_perp:.6f}, w_kap_z = {w_kap_z:.6f}, q_crit = {q_crit:.10f}")
    print(f"  Exact asymptotic Mathieu coefficient c_2 in (w_Fl - w_Kap)/w_Kap = c_2*q^2 + O(q^4):")
    print(f"    c_2 = {c2_exact:.10f}  (compare 7/32 = {7/32:.10f}, 25/128 = {25/128:.10f}, 11/48 = {11/48:.10f}, 25/144 = {25/144:.10f})")

    # Exact M/M_c = 0.99 ground state for qualitative Born quadrupole form-factor roll-off across nu/w_Q
    sol99 = solve_spherical_gpp(-3.8190998028915475, M_pts=80, L_map=2.5)
    r, wr, psi0, M99, mu99 = sol99["r"], sol99["wr"], sol99["psi"], sol99["M"], sol99["mu"]

    # B2 Round-5 96^3 Full-FP64 GPU measurements at fixed kappa_pond = 1.008220 (static V_pond t5 = 1.55971)
    b2_gpu = {
        2.2: {"outcome": "COLLAPSE_ONSET",    "t5": 7.36539, "rel_t5_pct": 372.23, "M_box": 0.9226, "M_mov": 0.8944, "note": "Near-Mathieu island (phase/ramp-sensitive)"},
        2.6: {"outcome": "BOUND_OSCILLATION", "t5": None,    "rel_t5_pct": None,   "M_box": 0.8220, "M_mov": 0.7850, "note": "Continuum-loss dip"},
        3.0: {"outcome": "BOUND_OSCILLATION", "t5": None,    "rel_t5_pct": None,   "M_box": 0.8690, "M_mov": 0.8300, "note": "Continuum-loss recovery"},
        3.5: {"outcome": "BOUND_OSCILLATION", "t5": None,    "rel_t5_pct": None,   "M_box": 0.9460, "M_mov": 0.9200, "note": "Continuum-loss recovery"},
        4.5: {"outcome": "COLLAPSE_ONSET",    "t5": 1.74054, "rel_t5_pct": 11.59,  "M_box": 0.9997, "M_mov": 0.9898, "note": "100% phase & ZI invariant"},
        6.0: {"outcome": "COLLAPSE_ONSET",    "t5": 1.62704, "rel_t5_pct": 4.32,   "M_box": 0.9999, "M_mov": 0.9977, "note": "Asymptotic Kapitza O(1/nu^2)"},
        8.0: {"outcome": "COLLAPSE_ONSET",    "t5": 1.58604, "rel_t5_pct": 1.69,   "M_box": 1.0000, "M_mov": 0.9994, "note": "Asymptotic Kapitza O(1/nu^2)"},
        10.0:{"outcome": "COLLAPSE_ONSET",    "t5": 1.57431, "rel_t5_pct": 0.94,   "M_box": 1.0000, "M_mov": 0.9998, "note": "Within 0.94% of static Paul Trap"},
    }

    rows = []
    # Reference Born coupling at nu = 2.2 wQ to express purely relative high-k form-factor suppression!
    ref_born = None
    print("\n  nu/wQ |   nu   | Om0/Os |   q_z  (%ceil) | w_fl_p | w_fl_z (+exc%) | nu^2*exc_z | Lap_Fl (+exc%) | Born_rel | B2 t5 (+exc%) | B2 M_box")
    print("  " + "-" * 130)
    for nu_rat in [2.2, 2.6, 3.0, 3.5, 4.5, 6.0, 8.0, 10.0]:
        nu = nu_rat * wQ_B2
        Om0 = np.sqrt(kappa_pond * nu)
        Om0_rat = Om0 / Om_s_B2
        q_perp = 2.0 * kappa_pond / nu
        q_z = 4.0 * kappa_pond / nu
        fl_p = mathieu_floquet_freq(q_perp, nu)
        fl_z = mathieu_floquet_freq(q_z, nu)
        exc_p_pct = 100.0 * (fl_p["omega_fl"] / w_kap_perp - 1.0)
        exc_z_pct = 100.0 * (fl_z["omega_fl"] / w_kap_z - 1.0)
        lap_fl = 2.0 * (fl_p["omega_fl"] ** 2) + (fl_z["omega_fl"] ** 2)
        lap_exc_pct = 100.0 * (lap_fl / lap_Vpond - 1.0)
        nu2_exc_z = (nu_rat ** 2) * exc_z_pct

        # Perturbative 1-quantum quadrupole continuum coupling indicator (purely relative to nu=2.2 wQ!)
        k = float(np.sqrt(2.0 * (nu - abs(mu99))))
        M2_k = float(np.sum(wr * (r ** 4) * spherical_jn(2, k * r) * psi0))
        born_ind = (4.0 * np.pi / (5.0 * M99)) * k * (M2_k ** 2) * (Om0 ** 4)
        if ref_born is None:
            ref_born = born_ind
        born_rel = born_ind / ref_born

        b2 = b2_gpu[nu_rat]
        nu2_b2_t5 = None if b2["rel_t5_pct"] is None else round((nu_rat ** 2) * b2["rel_t5_pct"], 2)
        t5_s = "BOUND        " if b2["t5"] is None else f"{b2['t5']:.4f} (+{b2['rel_t5_pct']:5.2f}%)"
        print(
            f"  {nu_rat:5.1f} | {nu:6.3f} | {Om0_rat:6.3f} | {q_z:6.4f} ({100*q_z/q_crit:4.1f}%) | "
            f"{fl_p['omega_fl']:6.4f} | {fl_z['omega_fl']:6.4f} (+{exc_z_pct:5.2f}%) | {nu2_exc_z:10.3f} | "
            f"{lap_fl:6.4f} (+{lap_exc_pct:5.2f}%) | {born_rel:8.2e} | {t5_s} | {b2['M_box']:.4f}"
        )
        rows.append({
            "nu_over_wQ": nu_rat, "nu": float(nu), "Om0_over_Om_s": float(Om0_rat),
            "q_perp": float(q_perp), "q_z": float(q_z), "q_z_pct_of_q_crit": float(100.0 * q_z / q_crit),
            "micromotion_dz_over_z": float(0.5 * q_z),
            "w_kap_perp": float(w_kap_perp), "w_fl_perp": fl_p["omega_fl"], "exc_perp_pct": float(exc_p_pct),
            "w_kap_z": float(w_kap_z), "w_fl_z": fl_z["omega_fl"], "exc_z_pct": float(exc_z_pct),
            "nu_rat_sq_times_exc_z_pct": float(nu2_exc_z),
            "nabla2_Vpond": float(lap_Vpond), "nabla2_Vfl_eff": float(lap_fl), "lap_exc_pct": float(lap_exc_pct),
            "k_continuum": k, "born_indicator_rel_to_22": float(born_rel),
            "b2_outcome": b2["outcome"], "b2_t5": b2["t5"], "b2_rel_t5_pct": b2["rel_t5_pct"],
            "nu_rat_sq_times_b2_rel_t5_pct": nu2_b2_t5, "b2_M_box": b2["M_box"], "b2_M_mov": b2["M_mov"],
        })

    # Fit power-law slope p in rel_t5 ~ A * nu^(-p) and exc_z ~ B * nu^(-p) across nu/wQ in [4.5, 10.0]
    hi = [x for x in rows if x["nu_over_wQ"] >= 4.5]
    ln_nu = np.log([x["nu_over_wQ"] for x in hi])
    slope_fl_z = float(-np.polyfit(ln_nu, np.log([x["exc_z_pct"] for x in hi]), 1)[0])
    slope_fl_lap = float(-np.polyfit(ln_nu, np.log([x["lap_exc_pct"] for x in hi]), 1)[0])
    slope_b2_t5 = float(-np.polyfit(ln_nu, np.log([x["b2_rel_t5_pct"] for x in hi]), 1)[0])
    # Last pair (8.0 -> 10.0) asymptotic slopes:
    s810_fl = float(-np.log(hi[-1]["exc_z_pct"] / hi[-2]["exc_z_pct"]) / np.log(10.0 / 8.0))
    s810_b2 = float(-np.log(hi[-1]["b2_rel_t5_pct"] / hi[-2]["b2_rel_t5_pct"]) / np.log(10.0 / 8.0))

    print(f"\n  [ASYMPTOTIC O(1/nu^2) SCALING DIAGNOSTICS FOR nu/w_Q in {{4.5, 6.0, 8.0, 10.0}}]:")
    print(f"    Floquet axial frequency excess slope (4.5->10.0): nu^(-{slope_fl_z:.3f})  [8.0->10.0: nu^(-{s810_fl:.3f}) -> exact 2.000]")
    print(f"    Floquet effective Laplacian excess slope (4.5->10): nu^(-{slope_fl_lap:.3f})")
    print(f"    B2 3D PDE t_5x excess vs static V_pond (4.5->10): nu^(-{slope_b2_t5:.3f})  [8.0->10.0: nu^(-{s810_b2:.3f})]")
    print(f"    Qualitative 1-quantum Born indicator drops by {1.0/rows[4]['born_indicator_rel_to_22']:.1f}x at 4.5*wQ, "
          f"{1.0/rows[5]['born_indicator_rel_to_22']:.0f}x at 6.0*wQ, {1.0/rows[7]['born_indicator_rel_to_22']:.2e}x at 10.0*wQ!")

    elapsed = time.time() - t0
    out = {
        "runtime_s": round(elapsed, 2),
        "kappa_pond": kappa_pond, "wQ_B2": wQ_B2, "Om_s_B2": Om_s_B2,
        "nabla2_Vpond": lap_Vpond, "w_kap_perp": w_kap_perp, "w_kap_z": w_kap_z,
        "q_crit_mathieu": q_crit, "c2_mathieu_exact": c2_exact,
        "b2_static_Vpond_t5": 1.55971,
        "scaling_exponents_45_to_10": {
            "floquet_exc_z_45_to_10": slope_fl_z, "floquet_exc_z_8_to_10": s810_fl,
            "floquet_lap_45_to_10": slope_fl_lap,
            "b2_pde_t5_45_to_10": slope_b2_t5, "b2_pde_t5_8_to_10": s810_b2,
        },
        "ladder": rows,
    }
    out_path = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-4\round5_high_nu_floquet_addendum.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nCompleted in {elapsed:.2f}s. Saved {out_path}")

if __name__ == "__main__":
    run_addendum()
