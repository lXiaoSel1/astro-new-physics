"""
Step 3: Quantitative CAP-Tractability Audit, Exact gamma_crit Pinning, High-l Check (l=4,5,6),
and Row-Equilibrated Newton-Kantorovich / Wronskian Conditioning Test for F1.
"""
import json
from datetime import datetime, timezone
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.linalg import eig, norm, svdvals

from step1_lp_background import solve_lp_exact
from step2b_clean_twodomain import assemble_twodomain_pencil, solve_clean

OUT_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe2_F1_larson_penston")


def scaled_newton_kantorovich_diag(A, B, lam, vr):
    """
    Test true Newton-Kantorovich CAP conditioning for the augmented nonlinear system
      F(x, lam) = [ (A - lam*B) x ; e_k^T x - 1 ] = 0
    after exact diagonal row equilibration (so every row has L2 norm 1).
    """
    n = A.shape[0]
    M = A - lam * B
    row_scales = np.linalg.norm(M, axis=1) + 1e-300
    Ms = M / row_scales[:, None]
    Bs = B / row_scales[:, None]

    # Normalize eigenvector so max|x| = 1, pick normalization index k_max
    x = np.real(vr).copy()
    k_max = int(np.argmax(np.abs(x)))
    x = x / x[k_max]

    # Residual of equilibrated system
    res_vec = Ms @ x
    res_inf = float(np.max(np.abs(res_vec)))
    res_2 = float(np.linalg.norm(res_vec))

    # Augmented Jacobian J = [[Ms, -Bs @ x], [e_k^T, 0]]
    J = np.zeros((n + 1, n + 1), dtype=np.float64)
    J[:n, :n] = Ms
    J[:n, n] = -(Bs @ x)
    J[n, k_max] = 1.0

    sv = svdvals(J)
    sigma_max = float(sv[0])
    sigma_min = float(sv[-1])
    cond_J = sigma_max / (sigma_min + 1e-300)
    J_inv_norm = 1.0 / (sigma_min + 1e-300)
    # 1-step Newton polish!
    rhs = np.zeros(n + 1)
    rhs[:n] = -res_vec
    rhs[n] = 1.0 - x[k_max]
    delta = np.linalg.solve(J, rhs)
    x_new = x + delta[:n]
    lam_new = float(np.real(lam) + delta[n])
    res_after = float(np.linalg.norm((A - lam_new * B) @ x_new / row_scales))
    # Radii-polynomial NK product Y * Z2 (where Z2 = ||J^{-1}|| * 2 * ||Bs||_2 roughly, and Y = ||J^{-1} F||)
    Y_bound = float(np.linalg.norm(delta))
    Bs_norm = float(norm(Bs, 2))
    # Exact quadratic term in F(x+dx, lam+dlam) is -dlam * Bs @ dx, so ||D^2 F|| <= 2 * ||Bs||_2
    nk_product = 2.0 * (J_inv_norm * Bs_norm) * Y_bound
    return {
        "lam_before": float(np.real(lam)),
        "lam_after_1_newton": lam_new,
        "res_2_before": res_2,
        "res_2_after_1_newton": res_after,
        "sigma_min_J": sigma_min,
        "cond_J_equilibrated": cond_J,
        "J_inv_2norm": J_inv_norm,
        "Bs_2norm": Bs_norm,
        "Y_newton_step": Y_bound,
        "NK_contraction_4YZ2_approx": 2.0 * nk_product,
    }


def main():
    bg_data = json.loads((OUT_DIR / "lp_backgrounds_exact.json").read_text(encoding="utf-8"))
    profiles = bg_data["profiles"]
    out = {"computed_utc": datetime.now(timezone.utc).isoformat()}

    # 1. Exact R_max convergence check for l=1 translation gauge mode & l=2 bar mode at gamma=1.00
    prof1 = profiles["1.00"]
    print("=== 1. R_max CONVERGENCE AT gamma=1.00 (N1=N2=48) ===")
    rmax_l1, rmax_l2 = {}, {}
    for Rm in [80.0, 200.0, 500.0, 1000.0]:
        A1, B1, *_ = assemble_twodomain_pencil(prof1, ell=1, N1=48, N2=48, R_max=Rm)
        v1, _, _ = solve_clean(A1, B1)
        lt = v1[int(np.argmin(np.abs(v1 - 1.0)))]
        rmax_l1[f"R{int(Rm)}"] = {"val": float(np.real(lt)), "err": float(abs(lt - 1.0))}

        A2, B2, *_ = assemble_twodomain_pencil(prof1, ell=2, N1=48, N2=48, R_max=Rm)
        v2, _, _ = solve_clean(A2, B2)
        c2 = sorted([z for z in v2 if abs(np.imag(z)) < 3.0], key=lambda z: -np.real(z))
        rmax_l2[f"R{int(Rm)}"] = float(np.real(c2[0]))
        print(f"  R_max={Rm:6.1f} | l=1 trans err={abs(lt - 1.0):.2e} | l=2 bar={np.real(c2[0]):+.12f}")
    out["rmax_conv_gamma1"] = {"l1_trans": rmax_l1, "l2_bar": rmax_l2}

    # 2. High-ell check (ell = 3, 4, 5, 6) at gamma = 1.00 and gamma = 1.10
    print("\n=== 2. HIGH-ELL MODE STABILITY CHECK (ell = 3, 4, 5, 6; N1=N2=48, R_max=200) ===")
    high_l = {}
    for gkey in ["1.00", "1.10"]:
        prof = profiles[gkey]
        high_l[gkey] = {}
        for ell in [3, 4, 5, 6]:
            A, B, *_ = assemble_twodomain_pencil(prof, ell=ell, N1=48, N2=48, R_max=200.0)
            v, _, _ = solve_clean(A, B)
            cands = sorted([z for z in v if abs(np.imag(z)) < 5.0], key=lambda z: -np.real(z))
            n_rhp = int(sum(1 for z in v if np.real(z) > 1e-6))
            high_l[gkey][f"l{ell}"] = {
                "num_rhp_pos": n_rhp,
                "top3": [[float(np.real(z)), float(np.imag(z))] for z in cands[:3]],
            }
            print(f"  gamma={gkey} ell={ell} | #RHP(>0)={n_rhp} | top={np.real(cands[0]):+.6f}{np.imag(cands[0]):+.4f}i")
    out["high_ell_check"] = high_l

    # 3. Pin exact gamma_crit to 5+ digits using exact LP backgrounds at gamma=1.0860 & 1.0862!
    print("\n=== 3. PINNING EXACT CROSSING gamma_crit ===")
    mp.mp.dps = 45
    g_pts = [1.0858, 1.0860, 1.0862, 1.0864]
    pin = []
    yg, R0g = float(profiles["1.08"]["y_star"]), float(profiles["1.08"]["R0"])
    for gv in g_pts:
        pr = solve_lp_exact(gv, yg, R0g)
        yg, R0g = float(pr["y_star"]), float(pr["R0"])
        A, B, *_ = assemble_twodomain_pencil(pr, ell=2, N1=48, N2=48, R_max=250.0)
        v, _, _ = solve_clean(A, B)
        cands = sorted([z for z in v if abs(np.imag(z)) < 3.0], key=lambda z: -np.real(z))
        l2_v = float(np.real(cands[0]))
        pin.append({"gamma": gv, "lambda_2": l2_v, "y_star": pr["y_star"][:20], "R0": pr["R0"][:20]})
        print(f"  gamma={gv:.4f} | lambda_2={l2_v:+.10f}")
    # Interpolate exact zero
    g_crit_exact = None
    for i in range(len(pin) - 1):
        if pin[i]["lambda_2"] > 0 >= pin[i + 1]["lambda_2"]:
            g0, v0 = pin[i]["gamma"], pin[i]["lambda_2"]
            g1, v1 = pin[i + 1]["gamma"], pin[i + 1]["lambda_2"]
            g_crit_exact = g0 + (g1 - g0) * v0 / (v0 - v1)
            print(f"  >>> PINNED gamma_crit = {g_crit_exact:.6f} <<<")
    out["gamma_crit_pinned"] = {"points": pin, "gamma_crit_exact": g_crit_exact}

    # 4. Equilibrated Newton-Kantorovich CAP Conditioning Check at gamma=1.00 (N=32, 48, 64)!
    print("\n=== 4. EQUILIBRATED NEWTON-KANTOROVICH CAP FEASIBILITY AT gamma=1.00, ell=2 ===")
    nk_res = {}
    for N in [32, 48, 64]:
        A, B, *_ = assemble_twodomain_pencil(prof1, ell=2, N1=N, N2=N, R_max=200.0)
        v, vl, vr = solve_clean(A, B)
        cands_idx = sorted(
            [i for i in range(len(v)) if abs(np.imag(v[i])) < 3.0],
            key=lambda i: -np.real(v[i]),
        )
        i0 = cands_idx[0]
        nk = scaled_newton_kantorovich_diag(A, B, v[i0], vr[:, i0])
        nk_res[f"N{N}"] = nk
        print(
            f"  N={N:2d} | lam={nk['lam_after_1_newton']:+.12f} | res={nk['res_2_after_1_newton']:.2e} | "
            f"cond_J={nk['cond_J_equilibrated']:.2e} | ||J^-1||={nk['J_inv_2norm']:.2e} | "
            f"||Bs||={nk['Bs_2norm']:.2e} | 4*Y*Z2={nk['NK_contraction_4YZ2_approx']:.2e}"
        )
    out["nk_cap_diag_gamma1"] = nk_res

    (OUT_DIR / "step3_cap_check.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("\nSaved step3_cap_check.json")


if __name__ == "__main__":
    main()
