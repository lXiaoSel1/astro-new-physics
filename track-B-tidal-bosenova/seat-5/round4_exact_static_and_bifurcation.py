"""
Round 4 Phase 1 — Independent Full-GPP Perturbation, Exact 3x3 Hessian Fold-Bifurcation,
and AC Drive Counterexample Verification (Seat B5, Track B).

CPU ONLY, <= 4 threads, < 3 GB RAM. Preserves Wave 1 & Wave 2 files untouched.
"""

import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import json
import math
import time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, root

SEAT5_DIR = Path(__file__).resolve().parent
import sys
sys.path.insert(0, str(SEAT5_DIR))
import variational_benchmark as vb

PI = math.pi


# =============================================================================
# 1. Exact Full-GPP Spherical Static 2nd-Order Tidal Perturbation
# =============================================================================

def solve_static_tidal_perturbation(state, N_cheb=151, R_box=None, kappa_g=4.0 * PI, gamma=1.0):
    """
    Solve the exact coupled radial ODEs (no Gaussian ansatz) around a spherical ground state
    under V_tid = 0.5 * eps * (x^2 + y^2 - 2 z^2) = -eps * r^2 * P2(cos theta), eps = Omega^2:
      1) O(eps^1) l=2 linear quadrupole response (psi_2(r), Phi_2(r))
      2) O(eps^2) l=0 monopole backreaction (psi_0^(2)(r), Phi_0^(2)(r)) at fixed mu_0 (mu_2=0)
    Returns M_2 = int 4*pi*r^2 (2*psi_0*psi_0^(2) + 0.2*psi_2^2) dr AND
    Omega_2 = -0.2 * int 4*pi*r^4 * psi_0 * psi_2 dr (for Method B Hellmann-Feynman check!).
    """
    if N_cheb % 2 == 0:
        N_cheb += 1
    if R_box is None:
        R_box = max(8.0 * state["R99"], 12.0)

    x, D1 = vb.cheb_diff_matrix(N_cheb)
    D2 = D1 @ D1
    r_full = R_box * x
    D1_r = D1 / R_box
    D2_r = D2 / (R_box**2)

    m = (N_cheb - 1) // 2
    idx_pos = np.arange(1, m + 1)
    idx_neg = N_cheb - idx_pos
    r_pos = r_full[idx_pos]

    # Even-parity restriction on interior nodes r_pos (exact for l=0 and l=2 at r=0!)
    D1_even = D1_r[np.ix_(idx_pos, idx_pos)] + D1_r[np.ix_(idx_pos, idx_neg)]
    D2_even = D2_r[np.ix_(idx_pos, idx_pos)] + D2_r[np.ix_(idx_pos, idx_neg)]

    # Background fields via CubicSpline inside r_end; clean asymptotic tail outside r_end
    r_end = state["r_end"]
    psi0 = np.zeros_like(r_pos)
    V0 = np.zeros_like(r_pos)
    mask_in = r_pos <= r_end
    cs_psi = CubicSpline(state["r_grid"], state["phi_grid"])
    cs_v = CubicSpline(state["r_grid"], state["V_grid"])
    psi0[mask_in] = np.maximum(cs_psi(r_pos[mask_in]), 0.0)
    V0[mask_in] = cs_v(r_pos[mask_in])
    if np.any(~mask_in):
        # Outside r_end: psi0 ~ 0 (exponentially < 1e-10), V0(r) = -mu - M/r
        V0[~mask_in] = -state["mu"] - state["M"] / r_pos[~mask_in]

    # Helper to build Poisson operator with boundary node r_b[0] = R_box (Robin BC: Phi' + (l+1)/R Phi = 0)
    idx_b = np.arange(0, m + 1)
    idx_b_neg = N_cheb - idx_b
    D1_b = D1_r[np.ix_(idx_b, idx_b)] + D1_r[np.ix_(idx_b, idx_b_neg)]
    D2_b = D2_r[np.ix_(idx_b, idx_b)] + D2_r[np.ix_(idx_b, idx_b_neg)]

    def build_poisson_green(l_mode):
        Lap_b = np.zeros((m + 1, m + 1))
        Lap_b[1:, :] = D2_b[1:, :] + np.diag(2.0 / r_pos) @ D1_b[1:, :]
        Lap_b[1:, 1:] -= np.diag(l_mode * (l_mode + 1) / (r_pos**2))
        Lap_b[0, :] = D1_b[0, :]
        Lap_b[0, 0] += (l_mode + 1.0) / R_box
        return np.linalg.inv(Lap_b)[:, 1:]  # maps rhs on r_pos -> Phi on [R_box, r_pos]

    G2_full = build_poisson_green(2)
    G2 = G2_full[1:, :]  # interior values Phi_2 on r_pos
    G0_full = build_poisson_green(0)
    G0 = G0_full[1:, :]  # interior values Phi_0^(2) on r_pos

    # --- Step 1: O(eps^1) l=2 Quadrupole Response ---
    # L_{+,2} psi_2 = r^2 psi_0, where
    # L_{+,2} = -0.5*(D2_even + 2/r D1_even - 6/r^2) + V0 - 3*gamma*psi0^2 + 2*kappa_g*psi0 * G2[psi0 * .]
    Lap2 = D2_even + np.diag(2.0 / r_pos) @ D1_even - np.diag(6.0 / (r_pos**2))
    L_p2 = -0.5 * Lap2 + np.diag(V0 - 3.0 * gamma * psi0**2) + 2.0 * kappa_g * np.diag(psi0) @ G2 @ np.diag(psi0)
    psi2 = np.linalg.solve(L_p2, (r_pos**2) * psi0)
    Phi2 = G2 @ (2.0 * kappa_g * psi0 * psi2)

    # Clenshaw-Curtis quadrature weights on [-R_box, R_box] -> restricted to positive half [0, R_box]
    # Exact Clenshaw-Curtis weights on x in [-1, 1]:
    n_cc = N_cheb
    theta = PI * np.arange(n_cc + 1) / n_cc
    w_cc = np.zeros(n_cc + 1)
    for k in range(0, n_cc // 2 + 1):
        coeff = 1.0 if (k == 0 or 2 * k == n_cc) else 2.0
        w_cc += coeff * np.cos(2.0 * k * theta) / (1.0 - 4.0 * k * k)
    w_cc *= (2.0 / n_cc) * R_box
    w_cc[0] *= 0.5
    w_cc[-1] *= 0.5
    # Wait: for even integrand g(r) on [-R_box, R_box], int_0^R g(r) dr = 0.5 * int_{-R}^R g(r) dr = sum_{j in idx_pos} w_cc[j] * g(r_pos[j]) (boundary j=0 has g~0)
    w_r = w_cc[idx_pos]

    # Verify quadrature accuracy on M_0
    M0_quad = float(np.sum(w_r * 4.0 * PI * (r_pos**2) * (psi0**2)))

    # Hellmann-Feynman O(eps^2) grand-canonical potential shift Omega_2 = -0.2 * int 4*pi*r^4 psi0 psi2 dr
    Omega_2 = -0.2 * float(np.sum(w_r * 4.0 * PI * (r_pos**4) * psi0 * psi2))

    # --- Step 2: O(eps^2) l=0 Monopole Backreaction (with mu_2 = 0) ---
    # L_{+,0} psi_0^(2) = 0.2 * (r^2 psi2 - Phi2 psi2 + 3*gamma*psi0*psi2^2) - psi0 * G0[0.2 * kappa_g * psi2^2]
    Lap0 = D2_even + np.diag(2.0 / r_pos) @ D1_even
    L_p0 = -0.5 * Lap0 + np.diag(V0 - 3.0 * gamma * psi0**2) + 2.0 * kappa_g * np.diag(psi0) @ G0 @ np.diag(psi0)
    Phi0_2_inhom = G0 @ ((kappa_g / 5.0) * (psi2**2))
    rhs_02 = 0.2 * ((r_pos**2) * psi2 - Phi2 * psi2 + 3.0 * gamma * psi0 * (psi2**2)) - psi0 * Phi0_2_inhom
    psi0_2 = np.linalg.solve(L_p0, rhs_02)

    M_2_direct = float(np.sum(w_r * 4.0 * PI * (r_pos**2) * (2.0 * psi0 * psi0_2 + 0.2 * (psi2**2))))

    return {
        "M0_shoot": state["M"],
        "M0_quad": M0_quad,
        "mu": state["mu"],
        "R_rms": state["R_rms"],
        "Omega_2": Omega_2,
        "M_2_direct": M_2_direct,
        "psi2_max": float(np.max(np.abs(psi2))),
        "psi0_2_max": float(np.max(np.abs(psi0_2))),
    }


def verify_exact_static_shift():
    print("\n=== PART 1: Exact Full-GPP Spherical Static 2nd-Order Tidal Perturbation ===", flush=True)
    with open(SEAT5_DIR / "variational_benchmark.json", "r", encoding="utf-8") as f:
        w1 = json.load(f)
    m_crit = w1["critical_mass"]["M_crit_exact"]
    phi0_crit = w1["critical_mass"]["crit_exact_state"]["phi0"]
    st_crit = vb.shoot_radial_state(phi0_crit)

    # Check exact Gaussian normalization factor:
    # tilde_Omega_rms^2 = (2*sqrt(pi)/(3*sqrt(3))) * Omega^2 * R_rms^3 / M
    norm_factor = (2.0 * math.sqrt(PI) / (3.0 * math.sqrt(3.0))) * ((st_crit["R_rms"] ** 3) / st_crit["M"])
    print(f"  Critical state: M_crit={st_crit['M']:.8f}, R_rms={st_crit['R_rms']:.8f}, mu={st_crit['mu']:.8f}", flush=True)
    print(f"  R_rms-based norm factor tilde_Om^2 / Om^2 = {norm_factor:.10f}", flush=True)

    # 1A: Grid & Box convergence study of Method A (direct l=0 solve) at phi0_crit
    conv_table = []
    for N_c in [101, 151, 201, 251]:
        for R_b in [6.0, 10.0, 14.0]:
            res = solve_static_tidal_perturbation(st_crit, N_cheb=N_c, R_box=R_b)
            c_exact = (res["M_2_direct"] / st_crit["M"]) / (norm_factor ** 2)
            conv_table.append({
                "N_cheb": N_c, "R_box": R_b,
                "M_2_direct": res["M_2_direct"], "Omega_2": res["Omega_2"],
                "c_exact": c_exact, "M0_rel_err": abs(res["M0_quad"] - st_crit["M"]) / st_crit["M"],
            })
            print(f"  Grid N={N_c:3d}, R_box={R_b:4.1f}: M_2={res['M_2_direct']:.8f}, "
                  f"c_exact={c_exact:.7f}, M0_err={abs(res['M0_quad']-st_crit['M'])/st_crit['M']:.2e}", flush=True)

    # 1B: Independent Method B cross-check: M_2^HF = -d(Omega_2)/d(mu) around mu_crit!
    # Step phi0 slightly below and above phi0_crit -> mu varies smoothly across mu_crit!
    d_phi = 0.04
    pts_hf = []
    for p in [phi0_crit - 2 * d_phi, phi0_crit - d_phi, phi0_crit, phi0_crit + d_phi, phi0_crit + 2 * d_phi]:
        stp = vb.shoot_radial_state(p)
        rp = solve_static_tidal_perturbation(stp, N_cheb=201, R_box=10.0)
        pts_hf.append((stp["mu"], rp["Omega_2"], stp["M"], rp["M_2_direct"]))

    # Fit quadratic to Omega_2(mu) around mu_crit and evaluate -d(Omega_2)/dmu at mu_crit
    mus = np.array([x[0] for x in pts_hf])
    om2s = np.array([x[1] for x in pts_hf])
    poly = np.polyfit(mus - st_crit["mu"], om2s, 3)
    M_2_HF = float(-poly[2])  # linear coefficient * -1
    c_HF = (M_2_HF / st_crit["M"]) / (norm_factor ** 2)

    # Reference converged Method A (N=251, R_box=14.0)
    ref_A = [x for x in conv_table if x["N_cheb"] == 251 and abs(x["R_box"] - 14.0) < 0.5][0]
    rel_AB = abs(ref_A["M_2_direct"] - M_2_HF) / abs(M_2_HF)

    print(
        f"\n  [Method A vs Method B (Hellmann-Feynman)] M_2_A={ref_A['M_2_direct']:.8f} vs "
        f"M_2_HF={M_2_HF:.8f} (rel_diff={rel_AB:.2e})",
        flush=True,
    )
    print(
        f"  ==> EXACT FULL-GPP c_exact = {ref_A['c_exact']:.6f} (Method B: {c_HF:.6f}) "
        f"vs Codex = 5.4772 (diff={abs(ref_A['c_exact']-5.4772):.5f}) "
        f"vs Gaussian = 5.46875 (+{(ref_A['c_exact']/5.46875 - 1)*100:.3f}%)",
        flush=True,
    )

    return {
        "M_crit": st_crit["M"],
        "R_rms_crit": st_crit["R_rms"],
        "mu_crit": st_crit["mu"],
        "norm_factor_tildeOm2_over_Om2": norm_factor,
        "c_gauss": 5.46875,
        "c_codex": 5.4772,
        "c_exact_method_A": ref_A["c_exact"],
        "c_exact_method_B_HF": c_HF,
        "M_2_method_A": ref_A["M_2_direct"],
        "M_2_method_B_HF": M_2_HF,
        "method_A_vs_B_rel_diff": rel_AB,
        "convergence_table": conv_table,
    }


# =============================================================================
# 2. Exact 3x3 Hessian Fold-Eigenvector Bifurcation Curve
# =============================================================================

def verify_exact_3x3_hessian_bifurcation(mu=0.98):
    print(f"\n=== PART 2: Exact 3x3 Triaxial Hessian Fold-Eigenvector Bifurcation (mu={mu}) ===", flush=True)
    # 64-point Gauss-Legendre quadrature for F_3d(rx, ry, rz) = 0.5 int_0^inf ds / sqrt((s+rx^2)(s+ry^2)(s+rz^2))
    # Substitute s = tan^2(theta), theta in [0, pi/2], ds = 2 tan(theta)/cos^2(theta) dtheta
    xi_gl, wi_gl = np.polynomial.legendre.leggauss(64)
    th = 0.25 * PI * (xi_gl + 1.0)
    w_th = 0.25 * PI * wi_gl
    s_q = np.tan(th) ** 2
    w_q = w_th * np.tan(th) / (np.cos(th) ** 2)  # includes the 0.5 factor!

    M_cG = math.sqrt(1.5) * PI
    M = mu * M_cG
    R_cG = math.sqrt(3.0) / (2.0 * math.sqrt(PI))
    Rp = (R_cG / mu) * (1.0 + math.sqrt(1.0 - mu * mu))

    cg = (M ** 2) / math.sqrt(2.0 * PI)
    ci = (M ** 2) / (4.0 * math.sqrt(2.0) * (PI ** 1.5))

    def grad_and_hess(r, Om_K2, Om_z2):
        rx, ry, rz = r
        sx, sy, sz = s_q + rx * rx, s_q + ry * ry, s_q + rz * rz
        inv_D = 1.0 / np.sqrt(sx * sy * sz)

        # Self-gravity W = -cg * sum(w_q * inv_D)
        dW = np.array([
            cg * np.sum(w_q * rx * inv_D / sx),
            cg * np.sum(w_q * ry * inv_D / sy),
            cg * np.sum(w_q * rz * inv_D / sz),
        ])
        # Exact analytical Hessian of W:
        d2W = np.zeros((3, 3))
        rr = [rx, ry, rz]
        ss = [sx, sy, sz]
        for i in range(3):
            d2W[i, i] = cg * np.sum(w_q * (1.0 / ss[i] - 3.0 * (rr[i] ** 2) / (ss[i] ** 2)) * inv_D)
            for j in range(i + 1, 3):
                val = -cg * np.sum(w_q * rr[i] * rr[j] * inv_D / (ss[i] * ss[j]))
                d2W[i, j] = d2W[j, i] = val

        # E_qp = (M/4)*(1/rx^2 + 1/ry^2 + 1/rz^2)
        dE_qp = -0.5 * M / (r ** 3)
        d2E_qp = np.diag(1.5 * M / (r ** 4))

        # E_int = -ci / (rx * ry * rz)
        dE_int = np.array([ci / (rx * rx * ry * rz), ci / (rx * ry * ry * rz), ci / (rx * ry * rz * rz)])
        d2E_int = np.array([
            [-2.0 * ci / (rx**3 * ry * rz), -ci / (rx**2 * ry**2 * rz), -ci / (rx**2 * ry * rz**2)],
            [-ci / (rx**2 * ry**2 * rz), -2.0 * ci / (rx * ry**3 * rz), -ci / (rx * ry**2 * rz**2)],
            [-ci / (rx**2 * ry * rz**2), -ci / (rx * ry**2 * rz**2), -2.0 * ci / (rx * ry * rz**3)],
        ])

        # E_ext = (M/4)*(Om_K2*(ry^2 + rz^2 - 2*rx^2) + Om_z2*rz^2)
        dE_ext = 0.5 * M * np.array([-2.0 * Om_K2 * rx, Om_K2 * ry, (Om_K2 + Om_z2) * rz])
        d2E_ext = 0.5 * M * np.diag([-2.0 * Om_K2, Om_K2, Om_K2 + Om_z2])

        grad = dE_qp + dW + dE_int + dE_ext
        hess = d2E_qp + d2W + d2E_int + d2E_ext
        return grad, hess

    # Test analytical Hessian vs finite differences at a skewed point
    g_t, H_t = grad_and_hess(np.array([0.85, 0.72, 0.64]), 0.15, 0.45)
    H_fd = np.zeros((3, 3))
    eps_fd = 1e-6
    for i in range(3):
        ei = np.zeros(3); ei[i] = eps_fd
        H_fd[:, i] = (grad_and_hess(np.array([0.85, 0.72, 0.64]) + ei, 0.15, 0.45)[0]
                      - grad_and_hess(np.array([0.85, 0.72, 0.64]) - ei, 0.15, 0.45)[0]) / (2 * eps_fd)
    hess_check_err = float(np.max(np.abs(H_t - H_fd)))
    print(f"  [Analytical 3x3 Hessian vs FD check] max_err = {hess_check_err:.3e}", flush=True)

    def solve_exact_fold(eta):
        """
        Solve 4-equation exact fold system for (log rx, log ry, log rz, log Om_K2)
        given eta = Om_z^2 / Om_K^2 (note for eta = inf, solve in Om_z^2 directly).
        """
        # Use continuation from Om_K2=0 along the branch to get an accurate starting guess near fold,
        # then polish with exact 4D root(grad=0, det(H)=0)!
        if math.isinf(eta):
            # Pure disk: Om_K2 = 0, vary Om_z2
            u = np.array([math.log(Rp)] * 3)
            om_z2 = 0.0
            step = 0.05
            last_u = u.copy()
            last_om = 0.0
            for _ in range(300):
                om_try = om_z2 + step
                sol = root(lambda ul: grad_and_hess(np.exp(ul), 0.0, om_try)[0], u, tol=1e-12)
                if sol.success:
                    rt = np.exp(sol.x)
                    _, H = grad_and_hess(rt, 0.0, om_try)
                    ev = np.linalg.eigvalsh(H)
                    if ev[0] > 0:
                        u = sol.x; om_z2 = om_try; last_u = u.copy(); last_om = om_try
                        continue
                step *= 0.5
                if step < 1e-6:
                    break
            # Exact 4D fold polish
            x0 = np.append(last_u, last_om)
            def sys_pure(X):
                r = np.exp(X[:3])
                g, H = grad_and_hess(r, 0.0, X[3])
                ev = np.linalg.eigvalsh(H)
                return np.append(g, ev[0])
            sol_f = root(sys_pure, x0, tol=1e-12)
            r_f = np.exp(sol_f.x[:3])
            om_z2_f = float(sol_f.x[3])
            om_K2_f = 0.0
        else:
            u = np.array([math.log(Rp)] * 3)
            om_k2 = 0.0
            # Adaptive step scaling with eta
            step = 0.02 / max(1.0, eta * 0.25)
            last_u = u.copy()
            last_omk = 0.0
            for _ in range(500):
                omk_try = om_k2 + step
                sol = root(lambda ul: grad_and_hess(np.exp(ul), omk_try, eta * omk_try)[0], u, tol=1e-12)
                if sol.success:
                    rt = np.exp(sol.x)
                    if np.all(rt > 0.05) and np.all(rt < 20.0):
                        _, H = grad_and_hess(rt, omk_try, eta * omk_try)
                        ev = np.linalg.eigvalsh(H)
                        if ev[0] > 0:
                            u = sol.x; om_k2 = omk_try; last_u = u.copy(); last_omk = omk_try
                            continue
                step *= 0.5
                if step < 1e-7:
                    break
            x0 = np.append(last_u, last_omk)
            def sys_eta(X):
                r = np.exp(X[:3])
                g, H = grad_and_hess(r, X[3], eta * X[3])
                ev = np.linalg.eigvalsh(H)
                return np.append(g, ev[0])
            sol_f = root(sys_eta, x0, tol=1e-12)
            r_f = np.exp(sol_f.x[:3])
            om_K2_f = float(sol_f.x[3])
            om_z2_f = float(eta * om_K2_f)

        g_f, H_f = grad_and_hess(r_f, om_K2_f, om_z2_f)
        evals, evecs = np.linalg.eigh(H_f)
        v0 = evecs[:, 0]

        # Orient v0 unambiguously along the physical post-fold runaway direction!
        # Increasing drive (Om_z2 + delta, Om_K2 + delta/eta) shifts grad by d_grad_d_drive.
        # Downhill direction satisfies v0^T * d_grad_d_drive < 0.
        if math.isinf(eta):
            d_grad = 0.5 * M * np.array([0.0, 0.0, r_f[2]])
        else:
            d_grad = 0.5 * M * np.array([-2.0 * r_f[0], r_f[1], (1.0 + eta) * r_f[2]])
        if float(np.dot(v0, d_grad)) > 0:
            v0 = -v0

        dlnV = float(v0[0] / r_f[0] + v0[1] / r_f[1] + v0[2] / r_f[2])
        rho_rel = float((Rp ** 3) / (r_f[0] * r_f[1] * r_f[2]))

        # Also verify dynamically by integrating the 3-DOF triaxial ODE at 1.005 * fold drive!
        # L = (M/4)*(drx^2 + dry^2 + drz^2) - E -> ddri = -(2/M) * dE/dri
        omk_dyn = om_K2_f * 1.005
        omz_dyn = om_z2_f * 1.005
        def rhs_3d(t, y):
            r = y[:3]; v = y[3:]
            g, _ = grad_and_hess(r, omk_dyn, omz_dyn)
            return np.concatenate([v, -(2.0 / M) * g])
        def ev_col(t, y): return np.min(y[:3]) - 0.1 * Rp
        ev_col.terminal = True; ev_col.direction = -1
        def ev_dis(t, y): return 6.0 * Rp - np.max(y[:3])
        ev_dis.terminal = True; ev_dis.direction = -1
        s_dyn = solve_ivp(rhs_3d, (0.0, 60.0), np.concatenate([r_f, np.zeros(3)]),
                          method="DOP853", events=[ev_col, ev_dis], rtol=1e-9, atol=1e-11)
        dyn_outcome = "COLLAPSE" if len(s_dyn.t_events[0]) > 0 else ("DISRUPTION" if len(s_dyn.t_events[1]) > 0 else "BOUND")

        return {
            "eta": None if math.isinf(eta) else float(eta),
            "Q": 0.0 if math.isinf(eta) else (None if eta == 0 else float(4.0 / eta)),
            "Om_K_crit": math.sqrt(om_K2_f),
            "Om_z_crit": math.sqrt(om_z2_f),
            "r_fold": r_f.tolist(),
            "rho_c_over_rho0": rho_rel,
            "grad_norm": float(np.linalg.norm(g_f)),
            "lambda_min": float(evals[0]),
            "lambda_2": float(evals[1]),
            "v0_oriented": v0.tolist(),
            "dlnV_ds": dlnV,
            "dyn_postfold_outcome": dyn_outcome,
        }

    etas = [0.0, 0.5, 1.0, 1.5, 1.6, 1.65, 1.7, 1.8, 1.9, 2.0, 2.5, 4.0, 8.0, float("inf")]
    curve = []
    for eta in etas:
        rec = solve_exact_fold(eta)
        curve.append(rec)
        q_str = "inf" if rec["Q"] is None else f"{rec['Q']:6.3f}"
        eta_str = "inf" if rec["eta"] is None else f"{rec['eta']:5.2f}"
        print(
            f"  eta={eta_str} (Q={q_str}): Om_z={rec['Om_z_crit']:.4f} Om_K={rec['Om_K_crit']:.4f} | "
            f"v0={np.round(rec['v0_oriented'], 3)} | dlnV={rec['dlnV_ds']:+.4f} | "
            f"rho/rho0={rec['rho_c_over_rho0']:.4f} | dyn={rec['dyn_postfold_outcome']} | |lam0|={abs(rec['lambda_min']):.1e}",
            flush=True,
        )

    # Find exact volume-sign crossover eta_crit where dlnV_ds == 0
    eta_vals = [c["eta"] for c in curve if c["eta"] is not None]
    dlnVs = [c["dlnV_ds"] for c in curve if c["eta"] is not None]
    eta_lo, eta_hi = None, None
    for i in range(len(eta_vals) - 1):
        if dlnVs[i] > 0 and dlnVs[i + 1] <= 0:
            eta_lo, eta_hi = eta_vals[i], eta_vals[i + 1]
            break
    eta_crit_vol = brentq(lambda e: solve_exact_fold(e)["dlnV_ds"], eta_lo, eta_hi, xtol=1e-5)
    Q_crit_vol = 4.0 / eta_crit_vol
    fold_at_crit = solve_exact_fold(eta_crit_vol)
    print(
        f"\n  [Exact Fold-Eigenvector Volume Crossover (dlnV/ds = 0)]: "
        f"eta_crit = {eta_crit_vol:.5f} (Q_crit = {Q_crit_vol:.5f}), "
        f"rho_c/rho0 = {fold_at_crit['rho_c_over_rho0']:.4f}, dyn = {fold_at_crit['dyn_postfold_outcome']}",
        flush=True,
    )

    return {
        "mu": mu,
        "hessian_fd_check_err": hess_check_err,
        "eta_crit_volume_crossover": eta_crit_vol,
        "Q_crit_volume_crossover": Q_crit_vol,
        "fold_at_eta_crit": fold_at_crit,
        "curve": curve,
    }


# =============================================================================
# 3. Independent Verification of Codex's nu = 2*omega_Q AC Inward-Force Counterexample
# =============================================================================

def verify_codex_ac_inward_force():
    print("\n=== PART 3: Verification of Codex's nu = 2*omega_Q AC Inward-Force Formula (2-DOF ODE) ===", flush=True)
    m_crit, _ = vb.gaussian_critical_mass()
    results = []

    for mr in [0.95, 0.98, 0.99]:
        M = mr * m_crit
        w_br, w_qd, R0 = vb.gaussian_linear_frequencies(M)

        # Evaluate analytical bracket F_{B,QQ} + 3 M R0^2 (wQ^2 - nu^2)
        # Note E_grav0 = -M^2 / (sqrt(2*pi) * R0)
        F_BQQ = 10.5 * M / (R0**2) + 4.4 * (M**2) / (math.sqrt(2.0 * PI) * R0)
        nu_cross = w_qd * math.sqrt(1.0 + F_BQQ / (3.0 * M * (R0**2) * (w_qd**2)))

        # Test weak AC drive with smooth ramp to measure exact steady-state <qB> cleanly without transient blowup!
        weak_a = 0.005 * (w_qd ** 2)
        freq_checks = []
        for nu_rat in [0.5, 1.5, 2.0, 2.5]:
            nu = nu_rat * w_qd
            # Predicted <F_B> sign
            bracket = F_BQQ + 3.0 * M * (R0**2) * (w_qd**2 - nu**2)
            pred_qB = (weak_a**2 / (2.0 * (w_qd**2 - nu**2)**2)) * bracket / (1.5 * M * (R0**2) * (w_br**2))

            T_ramp = 5.0 * (2.0 * PI / w_br)
            def rhs(t, y, _a=weak_a, _nu=nu, _tr=T_ramp):
                ramp = 0.5 * (1.0 - math.cos(PI * min(t / _tr, 1.0)))
                om2 = _a * ramp * math.cos(_nu * t)
                a1, a2 = vb.gaussian_forces(y[0], y[1], M, om2)
                return [y[2], y[3], a1, a2]

            T_run = max(120.0, 35.0 * (2.0 * PI / w_br))
            t_eval = np.linspace(0.4 * T_run, T_run, 4096)
            sol = solve_ivp(rhs, (0.0, T_run), [R0, R0, 0.0, 0.0], method="DOP853", t_eval=t_eval, rtol=1e-11, atol=1e-13)
            qB_t = ((2.0 * sol.y[0] + sol.y[1]) / (3.0 * R0)) - 1.0
            mean_qB = float(np.mean(qB_t))
            mean_V_rel = float(np.mean((sol.y[0]**2 * sol.y[1]) / (R0**3) - 1.0))

            # Strong drive scan: sweep a / w_Q^2 from 0.2 to 2.5 to see if nu = 2*w_Q triggers collapse!
            strong_outcome = "BOUND"
            strong_a_coll = None
            for a_fac in [0.25, 0.40, 0.60, 0.80, 1.00, 1.30, 1.70, 2.20]:
                a_s = a_fac * (w_qd ** 2)
                def rhs_s(t, y, _a=a_s, _nu=nu):
                    om2 = _a * math.cos(_nu * t)
                    a1, a2 = vb.gaussian_forces(y[0], y[1], M, om2)
                    return [y[2], y[3], a1, a2]
                def ev_c(t, y): return min(y[0], y[1]) - 0.1 * R0
                ev_c.terminal = True; ev_c.direction = -1
                def ev_d(t, y): return 6.0 * R0 - max(y[0], y[1])
                ev_d.terminal = True; ev_d.direction = -1
                s_s = solve_ivp(rhs_s, (0.0, min(150.0, 25.0 * 2 * PI / w_br)), [R0, R0, 0.0, 0.0],
                                method="DOP853", events=[ev_c, ev_d], rtol=1e-8, atol=1e-10)
                if len(s_s.t_events[0]) > 0:
                    strong_outcome = "COLLAPSE"
                    strong_a_coll = a_fac
                    break
                if len(s_s.t_events[1]) > 0:
                    strong_outcome = "DISRUPTION"
                    strong_a_coll = a_fac
                    break

            freq_checks.append({
                "nu_over_wQ": nu_rat,
                "pred_mean_qB": float(pred_qB),
                "obs_mean_qB": mean_qB,
                "obs_mean_dV_over_V": mean_V_rel,
                "sign_matches_codex": (pred_qB < 0) == (mean_qB < 0),
                "strong_drive_outcome": strong_outcome,
                "strong_trigger_a_over_wQ2": strong_a_coll,
            })
            print(
                f"  M/Mc={mr:.2f} nu/wQ={nu_rat:.1f} (nu_cross={nu_cross/w_qd:.3f}wQ): "
                f"<qB>_pred={pred_qB:+.5f}, <qB>_ODE={mean_qB:+.5f}, <dV/V>={mean_V_rel:+.5f}, "
                f"strong={strong_outcome} (@ a/wQ^2={strong_a_coll})",
                flush=True,
            )

        results.append({
            "M_over_Mc_var": mr, "R0": R0, "wB": w_br, "wQ": w_qd,
            "F_BQQ": F_BQQ, "nu_cross_over_wQ": nu_cross / w_qd, "freq_checks": freq_checks,
        })

    return results


def main():
    t0 = time.time()
    print("=== Seat B5 Round 4 Phase 1 (CPU Only) ===", flush=True)
    p1 = verify_exact_static_shift()
    p2 = verify_exact_3x3_hessian_bifurcation(mu=0.98)
    p3 = verify_codex_ac_inward_force()

    out = {
        "part1_exact_static_2nd_order": p1,
        "part2_exact_3x3_hessian_bifurcation": p2,
        "part3_codex_ac_inward_force": p3,
        "elapsed_sec": time.time() - t0,
    }
    out_path = SEAT5_DIR / "round4_phase1_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved Phase 1 results in {out['elapsed_sec']:.1f}s -> {out_path}", flush=True)


if __name__ == "__main__":
    main()
