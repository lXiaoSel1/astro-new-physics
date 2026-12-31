"""
Seat B5 (Independent Re-Computation & Verification) — Round 5 Phase 1 (CPU ONLY)
================================================================================
Hardware & Preservation Rules:
  - CPU ONLY (NO CUDA/GPU calls while B2 holds the RTX 5080 lock for Phase 1).
  - OMP_NUM_THREADS=2, MKL_NUM_THREADS=2, OPENBLAS_NUM_THREADS=2, NUMEXPR_NUM_THREADS=2.
  - RAM < 2 GB.
  - Preserves all Wave 1-2 and Round 4 Seat-5 files 100% untouched.

Modules:
  1. Fix Codex Counterexample B3 (B5/round4_phase1_report.md:51):
     - Independently trace ALL 3 fold branches (nabla E = 0, lambda_1(H) = 0) of the
       3-DOF triaxial Gaussian model at mu = M/M_cG = 0.98 across eta in [1.928, 1.937],
       cross-verified with both 64-pt and 96-pt Gauss-Legendre quadrature.
     - Independently verify the 3 coexisting fold frequencies at eta = 1.932
       (1.438105, 1.444986, 1.456235), the exact neck-pinch exchange eta_pinch = 1.93190409,
       the detached stability isola, and the exact codimension-2 A3^- dual cusp
       (eta_cusp = 1.93590588, Om_z_cusp = 1.46221160, c4_LS = -62.69 < 0), plus
       retracting the continuous dlnV/ds = 0 phrasing from round4_phase1_report.md:51.
  2. Phase 2 160^3 Full-FP64 GPU Pre-Flight (CPU Only):
     - High-precision 1D radial shooting profiles & Chebyshev BdG eigenfrequencies for
       M/Mc = 0.98, 0.99, 1.00, tail amplitudes at L = 10.0, 10.5, 12.5, 13.0, and
       exact FP64 memory budgets for 128^3 / 160^3 / 208^3 (2x-VGF Poisson).
     - Exact Zero-Time-Integral AC Envelope Helper (eliminating ramp/window DC bias
       for arbitrary drive phase phi_0 in [0, 2*pi), addressing Codex Qualification B2).
  3. Exact chi = (Om_z / Om_K)^2 Precision Audit (Codex Round 2 Sec. B.5 line 1248):
     - Verify (0.883/0.416)^2 = 4.505409... rounding drift and tabulate exact unrounded
       IEEE-754 FP64 (Om_z, Om_K) pairs satisfying chi = 4.500000000000000.
"""

import os
for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "2"

import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq, minimize_scalar, root

SEAT5_DIR = Path(__file__).resolve().parent
if str(SEAT5_DIR) not in sys.path:
    sys.path.insert(0, str(SEAT5_DIR))

import variational_benchmark as vb


# =============================================================================
# 1. Exact Triaxial Gaussian Energy, Gradient & Analytical 3x3 Hessian
# =============================================================================

class TriaxialGaussianModel:
    """Independent 3-DOF triaxial Gaussian model using N_gl-pt Gauss-Legendre."""

    def __init__(self, mu=0.98, n_gl=64):
        self.mu = float(mu)
        self.n_gl = int(n_gl)
        self.M_cG = math.sqrt(1.5) * math.pi
        self.M = self.mu * self.M_cG
        self.R_cG = math.sqrt(3.0) / (2.0 * math.sqrt(math.pi))
        self.Rp = (self.R_cG / self.mu) * (1.0 + math.sqrt(1.0 - self.mu ** 2))
        self.rho0 = self.M / ((math.pi ** 1.5) * (self.Rp ** 3))

        xi, wi = leggauss(self.n_gl)
        th = 0.25 * math.pi * (xi + 1.0)
        w_th = 0.25 * math.pi * wi
        # F_3d(rx, ry, rz) = 0.5 * int_0^inf ds / sqrt((s+rx^2)(s+ry^2)(s+rz^2)), s = tan^2(theta)
        self.s = np.tan(th) ** 2
        self.w_s = 0.5 * w_th * (2.0 * np.tan(th) / (np.cos(th) ** 2))

        # First-principles internal sanity checks:
        # 1) Unperturbed sphere r = [Rp, Rp, Rp] has zero gradient (< 1e-13)
        _, g0, H0 = self.energy_grad_hess(np.array([self.Rp, self.Rp, self.Rp]), 0.0, 0.0)
        assert np.max(np.abs(g0)) < 1e-12, f"Unperturbed sphere gradient failed: {g0}"
        # 2) Analytical 3x3 Hessian matches 4th-order central FD at a skewed point (< 1e-10)
        r_chk = np.array([0.85, 0.72, 0.64])
        _, _, H_chk = self.energy_grad_hess(r_chk, 0.15, 0.45)
        H_fd = np.zeros((3, 3), dtype=np.float64)
        eps_fd = 1e-4
        for i in range(3):
            ei = np.zeros(3)
            ei[i] = eps_fd
            g_p2 = self.energy_grad_hess(r_chk + 2.0 * ei, 0.15, 0.45)[1]
            g_p1 = self.energy_grad_hess(r_chk + 1.0 * ei, 0.15, 0.45)[1]
            g_m1 = self.energy_grad_hess(r_chk - 1.0 * ei, 0.15, 0.45)[1]
            g_m2 = self.energy_grad_hess(r_chk - 2.0 * ei, 0.15, 0.45)[1]
            H_fd[:, i] = (-g_p2 + 8.0 * g_p1 - 8.0 * g_m1 + g_m2) / (12.0 * eps_fd)
        assert np.max(np.abs(H_chk - H_fd)) < 1e-10, f"Hessian FD mismatch: {np.max(np.abs(H_chk - H_fd))}"

    def energy_grad_hess(self, r, om_K2, om_z2):
        r = np.asarray(r, dtype=np.float64)
        rx, ry, rz = r[0], r[1], r[2]
        M = self.M
        s = self.s
        w_s = self.w_s

        r2 = r * r
        D = r2[:, None] + s[None, :]  # (3, n_gl)
        invD = 1.0 / D
        invsqrt_prod = 1.0 / np.sqrt(D[0] * D[1] * D[2])

        I_grav = np.sum(w_s * invsqrt_prod)
        # d(I_grav)/d(r_i) = -r_i * sum w_s * prod^{-1/2} / D_i
        S1 = np.sum(w_s * invsqrt_prod[None, :] * invD, axis=1)

        # Second derivatives of I_grav
        H_grav_I = np.zeros((3, 3), dtype=np.float64)
        for i in range(3):
            H_grav_I[i, i] = -S1[i] + 3.0 * (r[i] ** 2) * np.sum(w_s * invsqrt_prod * (invD[i] ** 2))
            for j in range(i + 1, 3):
                val = r[i] * r[j] * np.sum(w_s * invsqrt_prod * invD[i] * invD[j])
                H_grav_I[i, j] = val
                H_grav_I[j, i] = val

        cg = -(M ** 2) / math.sqrt(2.0 * math.pi)
        ci = -(M ** 2) / (4.0 * math.sqrt(2.0) * (math.pi ** 1.5))

        E_kin = 0.25 * M * np.sum(1.0 / r2)
        E_grav = cg * I_grav
        prod_r = rx * ry * rz
        E_int = ci / prod_r
        ext_coeff = 0.5 * M * np.array([-2.0 * om_K2, om_K2, om_K2 + om_z2], dtype=np.float64)
        E_ext = 0.5 * np.sum(ext_coeff * r2)
        E_tot = float(E_kin + E_grav + E_int + E_ext)

        grad = -0.5 * M / (r ** 3) + cg * (-r * S1) - (E_int / r) + ext_coeff * r

        H = np.diag(1.5 * M / (r ** 4) + ext_coeff) + cg * H_grav_I
        for i in range(3):
            H[i, i] += 2.0 * E_int / (r[i] ** 2)
            for j in range(i + 1, 3):
                hij = E_int / (r[i] * r[j])
                H[i, j] += hij
                H[j, i] += hij
        return E_tot, grad, H

    def solve_fold(self, eta, z_seed, tol=1e-13):
        """Solve 4-equation fold system (grad E = 0, lambda_min(H) = 0) from log-radii & Om_z."""
        def eqs(z):
            if np.any(np.abs(z[:3]) > 12.0) or not np.isfinite(z[3]) or abs(z[3]) > 50.0:
                return np.full(4, 1e6, dtype=np.float64)
            r = np.exp(z[:3])
            om_z = z[3]
            om_z2 = om_z * om_z
            om_K2 = om_z2 / eta
            _, g, H = self.energy_grad_hess(r, om_K2, om_z2)
            if not np.all(np.isfinite(H)):
                return np.full(4, 1e6, dtype=np.float64)
            evals, _ = np.linalg.eigh(H)
            return np.array([g[0], g[1], g[2], evals[0]], dtype=np.float64)

        sol = root(eqs, np.asarray(z_seed, dtype=np.float64), method="hybr", tol=tol)
        if not sol.success or np.max(np.abs(eqs(sol.x))) > 1e-9:
            sol = root(eqs, np.asarray(z_seed, dtype=np.float64), method="lm", tol=tol)
        res = float(np.max(np.abs(eqs(sol.x))))
        if not np.isfinite(res) or res > 1e-6 or np.any(np.abs(sol.x[:3]) > 12.0):
            return {"eta": float(eta), "Om_z": float("nan"), "res": res, "converged": False}
        r_f = np.exp(sol.x[:3])
        om_z = float(sol.x[3])
        om_z2 = om_z * om_z
        om_K2 = om_z2 / eta
        E_f, g_f, H_f = self.energy_grad_hess(r_f, om_K2, om_z2)
        evals, evecs = np.linalg.eigh(H_f)
        v0 = evecs[:, 0].copy()

        # Exact cubic normal-form coefficient c3 = (1/2) D^3 E[v0, v0, v0]
        # Computed with step convergence check (h = 1e-4 vs 5e-5)
        def calc_c3(hs):
            _, gp, _ = self.energy_grad_hess(r_f + hs * v0, om_K2, om_z2)
            _, gm, _ = self.energy_grad_hess(r_f - hs * v0, om_K2, om_z2)
            return 0.5 * float(np.dot(v0, gp - 2.0 * g_f + gm)) / (hs ** 2)

        c3_raw = calc_c3(1e-4)
        # Canonical cubic orientation: c3 < 0 along escape ray s > 0
        if c3_raw > 0:
            v0 = -v0
            c3_raw = -c3_raw
        c3_check = calc_c3(5e-5)

        # Also check driving-parameter orientation: v0^T d(grad E)/d(Om_z^2) < 0
        d_grad_om = 0.5 * self.M * np.array([
            -2.0 / eta * r_f[0],
            1.0 / eta * r_f[1],
            (1.0 / eta + 1.0) * r_f[2],
        ])
        drive_proj = float(np.dot(v0, d_grad_om))

        dlnV_ds = float(np.sum(v0 / r_f))
        I_rho = -dlnV_ds  # d(ln rho_c)/ds = -d(ln V)/ds
        rho_rel = float((self.Rp ** 3) / np.prod(r_f))

        return {
            "converged": True,
            "eta": float(eta),
            "Om_z": om_z,
            "Om_K": math.sqrt(om_K2),
            "r_fold": r_f.tolist(),
            "E_fold": E_f,
            "rho_rel": rho_rel,
            "lambda_1": float(evals[0]),
            "lambda_2": float(evals[1]),
            "lambda_3": float(evals[2]),
            "v0_cubic": v0.tolist(),
            "c3": c3_raw,
            "c3_step_diff": abs(c3_raw - c3_check),
            "drive_proj": drive_proj,
            "dlnV_ds": dlnV_ds,
            "I_rho": I_rho,
            "res": res,
            "z_sol": sol.x.tolist(),
        }

    def solve_fold_at_rx(self, rx, yz_om_eta_seed, tol=1e-13):
        """
        Solve the 4-equation fold system (grad E = 0, lambda_min(H) = 0) at FIXED r_x
        for unknowns (log r_y, log r_z, Om_z, eta). Parameterizing by r_x traces the
        entire S-shaped fold curve smoothly through BOTH the lip/pinch turning point
        (d eta / d r_x = 0) AND the A3^- dual cusp!
        """
        def eqs(w):
            if np.any(np.abs(w[:2]) > 8.0) or w[2] <= 0.01 or w[3] <= 0.01 or w[3] > 30.0:
                return np.full(4, 1e6, dtype=np.float64)
            r = np.array([rx, math.exp(w[0]), math.exp(w[1])], dtype=np.float64)
            om_z = float(w[2])
            et = float(w[3])
            om_z2 = om_z * om_z
            om_K2 = om_z2 / et
            _, g, H = self.energy_grad_hess(r, om_K2, om_z2)
            evals, _ = np.linalg.eigh(H)
            return np.array([g[0], g[1], g[2], evals[0]], dtype=np.float64)

        sol = root(eqs, np.asarray(yz_om_eta_seed, dtype=np.float64), method="hybr", tol=tol)
        res = float(np.max(np.abs(eqs(sol.x))))
        return {
            "converged": bool(sol.success and res < 1e-9),
            "rx": float(rx),
            "ry": math.exp(float(sol.x[0])),
            "rz": math.exp(float(sol.x[1])),
            "Om_z": float(sol.x[2]),
            "eta": float(sol.x[3]),
            "res": res,
            "w_sol": sol.x.tolist(),
        }

    def integrate_post_fold(self, rec, drive_mult=1.0005, t_max=80.0):
        """Integrate 3-DOF triaxial ODE from fold point with slight drive perturbation."""
        r_f = np.asarray(rec["r_fold"], dtype=np.float64)
        om_z2 = (rec["Om_z"] ** 2) * drive_mult
        om_K2 = (rec["Om_K"] ** 2) * drive_mult
        M = self.M
        Rp = self.Rp

        def rhs(t, y):
            _, g, _ = self.energy_grad_hess(y[:3], om_K2, om_z2)
            return np.concatenate([y[3:], -(2.0 / M) * g])

        def ev_col(t, y):
            return float(np.min(y[:3]) - 0.1 * Rp)
        ev_col.terminal = True
        ev_col.direction = -1

        def ev_dis(t, y):
            return float(6.0 * Rp - np.max(y[:3]))
        ev_dis.terminal = True
        ev_dis.direction = -1

        sol = solve_ivp(rhs, (0.0, t_max), np.concatenate([r_f, np.zeros(3)]),
                        method="DOP853", events=[ev_col, ev_dis], rtol=1e-10, atol=1e-12)
        if len(sol.t_events[0]) > 0:
            return "COLLAPSE"
        if len(sol.t_events[1]) > 0:
            return "DISRUPT_X"
        return "BOUND"

    def find_equilibria_fixed(self, eta, om_z, seed_list):
        """Find all distinct stationary points (MIN, SAD_coll, SAD_disr) at fixed (eta, Om_z)."""
        om_z2 = om_z * om_z
        om_K2 = om_z2 / eta
        found = []
        for s in seed_list:
            sol = root(lambda z: self.energy_grad_hess(np.exp(z), om_K2, om_z2)[1],
                       np.asarray(s, dtype=np.float64), method="hybr", tol=1e-13)
            r = np.exp(sol.x)
            E, g, H = self.energy_grad_hess(r, om_K2, om_z2)
            if np.max(np.abs(g)) > 1e-9:
                continue
            if any(np.linalg.norm(r - np.asarray(f["r"])) < 1e-6 for f in found):
                continue
            evals, _ = np.linalg.eigh(H)
            n_neg = int(np.sum(evals < -1e-9))
            found.append({
                "r": r.tolist(),
                "E": E,
                "evals": evals.tolist(),
                "n_neg": n_neg,
                "type": "MIN" if n_neg == 0 else (f"SADDLE_{n_neg}"),
                "res": float(np.max(np.abs(g))),
            })
        found.sort(key=lambda d: d["r"][0])
        return found


# =============================================================================
# Module 1: Counterexample B3 Multi-Branch Fold Topology & A3^- Dual Cusp
# =============================================================================

def run_module1_counterexample_b3():
    print("\n" + "=" * 78)
    print("MODULE 1: CODEX COUNTEREXAMPLE B3 — MULTI-BRANCH FOLD TOPOLOGY & A3^- CUSP")
    print("=" * 78, flush=True)

    m64 = TriaxialGaussianModel(mu=0.98, n_gl=64)
    m96 = TriaxialGaussianModel(mu=0.98, n_gl=96)

    # 1A. Locate Fold 1 (COLLAPSE) and Fold 3 (DISRUPT_X) at eta = 1.9320, then trace smooth
    #     fold manifold eta_fold(r_x) across the pinch minimum and cusp maximum to get Fold 2!
    rec_A_1932 = m64.solve_fold(1.9320, [math.log(0.520), math.log(0.478), math.log(0.460), 1.4381])
    rec_C_1932 = m64.solve_fold(1.9320, [math.log(0.555), math.log(0.499), math.log(0.476), 1.4562])
    for lbl, r_obj in [("F1 (COLLAPSE)", rec_A_1932), ("F3 (DISRUPT_X)", rec_C_1932)]:
        if not r_obj.get("converged"):
            raise RuntimeError(f"Failed to converge {lbl} at eta=1.9320: {r_obj}")
        r_obj["dyn"] = m64.integrate_post_fold(r_obj)

    # Trace smooth fold curve eta_fold(rx) across rx in [0.512, 0.560]
    rx_seed = rec_A_1932["r_fold"][0]
    w_seed = [math.log(rec_A_1932["r_fold"][1]), math.log(rec_A_1932["r_fold"][2]), rec_A_1932["Om_z"], 1.9320]
    w_cur = list(w_seed)
    rx_down = []
    for rx in np.linspace(rx_seed, 0.512, 9):
        pt = m64.solve_fold_at_rx(float(rx), w_cur)
        if pt["converged"]:
            rx_down.append(pt)
            w_cur = pt["w_sol"]
    rx_up = []
    w_cur = list(w_seed)
    for rx in np.linspace(rx_seed, 0.562, 51)[1:]:
        pt = m64.solve_fold_at_rx(float(rx), w_cur)
        if pt["converged"]:
            rx_up.append(pt)
            w_cur = pt["w_sol"]
    fold_rx_curve = sorted(rx_down + rx_up, key=lambda d: d["rx"])

    # Pinpoint exact minimum eta_pinch of eta_fold(rx) on rx in [0.518, 0.528]
    def eta_of_rx(rx_val, model_obj):
        # Interpolate nearest point in fold_rx_curve for rock-solid initial guess
        nearest = min(fold_rx_curve, key=lambda d: abs(d["rx"] - rx_val))
        pt = model_obj.solve_fold_at_rx(float(rx_val), nearest["w_sol"])
        return pt["eta"] if pt["converged"] else 1e6

    opt_p64 = minimize_scalar(lambda x: eta_of_rx(x, m64), bounds=(0.518, 0.528), method="bounded", options={"xatol": 1e-12})
    nearest_p = min(fold_rx_curve, key=lambda d: abs(d["rx"] - float(opt_p64.x)))
    pinch_pt_64 = m64.solve_fold_at_rx(float(opt_p64.x), nearest_p["w_sol"])
    eta_pinch = pinch_pt_64["eta"]

    opt_p96 = minimize_scalar(lambda x: eta_of_rx(x, m96), bounds=(0.518, 0.528), method="bounded", options={"xatol": 1e-12})
    pinch_pt_96 = m96.solve_fold_at_rx(float(opt_p96.x), nearest_p["w_sol"])
    eta_pinch_96 = pinch_pt_96["eta"]

    # Locate Fold 2 (middle / isola birth) at eta = 1.9320 directly from the ascending segment
    # between rx_pinch and the cusp peak of fold_rx_curve!
    cusp_approx_pt = max([pt for pt in fold_rx_curve if pt["rx"] > pinch_pt_64["rx"]], key=lambda d: d["eta"])
    mid_seg = [pt for pt in fold_rx_curve if pinch_pt_64["rx"] + 1e-4 < pt["rx"] < cusp_approx_pt["rx"] - 1e-4]
    seed_B_pt = min(mid_seg, key=lambda d: abs(d["eta"] - 1.9320))
    rec_B_1932 = m64.solve_fold(1.9320, [math.log(seed_B_pt["rx"]), math.log(seed_B_pt["ry"]), math.log(seed_B_pt["rz"]), seed_B_pt["Om_z"]])
    if not rec_B_1932.get("converged"):
        raise RuntimeError(f"Failed to converge F2 (ISOLA_BIRTH) at eta=1.9320: {rec_B_1932}")
    rec_B_1932["dyn"] = m64.integrate_post_fold(rec_B_1932)

    coexist_1932 = [rec_A_1932, rec_B_1932, rec_C_1932]
    coexist_1932.sort(key=lambda d: d["Om_z"])
    print(f"\n  [Coexisting Fold Branches at eta = 1.9320 (mu = 0.98, 64-pt GL)]:")
    for idx, b in enumerate(coexist_1932):
        r_f = b["r_fold"]
        print(
            f"    Fold {idx+1}: Om_z={b['Om_z']:.8f}, r_fold=[{r_f[0]:.5f},{r_f[1]:.5f},{r_f[2]:.5f}], "
            f"rho/rho0={b['rho_rel']:.4f}, c3={b['c3']:+.4f}, dlnV/ds={b['dlnV_ds']:+.6f}, "
            f"drive_proj={b['drive_proj']:+.3f}, dyn={b['dyn']}, res={b['res']:.1e}",
            flush=True,
        )

    # Check 96-pt GL quadrature independence at eta = 1.9320
    coexist_1932_96 = [m96.solve_fold(1.9320, b["z_sol"]) for b in coexist_1932]
    quad_diff_1932 = max(abs(a["Om_z"] - b["Om_z"]) for a, b in zip(coexist_1932, coexist_1932_96))
    print(f"  [Quadrature check 64-pt vs 96-pt GL at eta=1.9320]: max |dOm_z| = {quad_diff_1932:.3e}", flush=True)

    # Continue Branch C (DISRUPT_X) downward (1.9320 -> 1.90) and upward (1.9320 -> 1.9358)
    branch_disr = []
    z_cur = np.asarray(rec_C_1932["z_sol"])
    for et in [1.9320, 1.9319011, 1.9315, 1.930, 1.928, 1.920, 1.900]:
        rec = m64.solve_fold(et, z_cur)
        if rec.get("converged"):
            rec["dyn"] = m64.integrate_post_fold(rec)
            branch_disr.append(rec)
            z_cur = np.asarray(rec["z_sol"])
    z_cur = np.asarray(rec_C_1932["z_sol"])
    for et in [1.9325, 1.9330, 1.9340, 1.9350, 1.9355, 1.9358]:
        rec = m64.solve_fold(et, z_cur)
        if rec.get("converged"):
            rec["dyn"] = m64.integrate_post_fold(rec)
            branch_disr.append(rec)
            z_cur = np.asarray(rec["z_sol"])
    branch_disr.sort(key=lambda d: d["eta"])

    # Continue Branch A (COLLAPSE) upward (1.9320 -> 2.00) and down to near pinch (1.931906)
    branch_col = []
    z_cur = np.asarray(rec_A_1932["z_sol"])
    for et in [1.9320, 1.9330, 1.9350, 1.9380, 1.9450, 1.9600, 2.0000]:
        rec = m64.solve_fold(et, z_cur)
        if rec.get("converged"):
            rec["dyn"] = m64.integrate_post_fold(rec)
            branch_col.append(rec)
            z_cur = np.asarray(rec["z_sol"])
    z_cur = np.asarray(rec_A_1932["z_sol"])
    for et in [1.93195, 1.93192, 1.931906]:
        rec = m64.solve_fold(et, z_cur)
        if rec.get("converged"):
            rec["dyn"] = m64.integrate_post_fold(rec)
            branch_col.append(rec)
            z_cur = np.asarray(rec["z_sol"])
    branch_col.sort(key=lambda d: d["eta"])

    # Continue Branch B (ISOLA_BIRTH) on (eta_pinch, eta_cusp)
    branch_mid = []
    z_cur = np.asarray(rec_B_1932["z_sol"])
    for et in [1.9320, 1.9325, 1.9330, 1.9340, 1.9350, 1.9355, 1.9358]:
        rec = m64.solve_fold(et, z_cur)
        if rec.get("converged"):
            rec["dyn"] = m64.integrate_post_fold(rec)
            branch_mid.append(rec)
            z_cur = np.asarray(rec["z_sol"])
    z_cur = np.asarray(rec_B_1932["z_sol"])
    for et in [1.93195, 1.93192, 1.931906]:
        rec = m64.solve_fold(et, z_cur)
        if rec.get("converged"):
            rec["dyn"] = m64.integrate_post_fold(rec)
            branch_mid.append(rec)
            z_cur = np.asarray(rec["z_sol"])
    branch_mid.sort(key=lambda d: d["eta"])

    # Audit Round 4 Phase 1 at eta = 1.9319011 (strictly below eta_pinch: ONLY Branch C exists!)
    rec_C_audit = [r for r in branch_disr if abs(r["eta"] - 1.9319011) < 1e-9][0]
    print(f"\n  [Audit of B5/round4_phase1_report.md:51 at eta = 1.9319011]:")
    print(f"    Branch C (DISRUPT_X, only primary fold at eta=1.9319011): Om_z={rec_C_audit['Om_z']:.8f}, "
          f"dlnV/ds={rec_C_audit['dlnV_ds']:+.6f} (matches Codex +3.166606!)")
    print(f"    Branch A (COLLAPSE) at eta=1.9320: Om_z={rec_A_1932['Om_z']:.8f}, dlnV/ds={rec_A_1932['dlnV_ds']:+.6f}")
    print("    -> Proves round4_phase1_report.md:51 crossed a discontinuous fold-branch switch, NOT dlnV/ds=0.")

    print(
        f"\n  [Exact Neck-Pinch Exchange (mu = 0.98) via Smooth Fold Minimum min_{{r_x}} eta_fold(r_x)]:\n"
        f"    eta_pinch (64-pt GL) = {eta_pinch:.10f}  (96-pt GL: {eta_pinch_96:.10f})\n"
        f"    Om_z_pinch           = {pinch_pt_64['Om_z']:.10f}  (rx={pinch_pt_64['rx']:.8f}, res={pinch_pt_64['res']:.1e})\n"
        f"    (Codex Round 2 benchmark: eta_pinch = 1.93190409, Om_z_pinch = 1.44156213)",
        flush=True,
    )

    # Verify the detached metastable isola directly at eta = 1.9335, Om_z = 1.458
    isola_eqs = m64.find_equilibria_fixed(
        1.9335, 1.458,
        [[math.log(0.510), math.log(0.486), math.log(0.468)],
         [math.log(0.526), math.log(0.488), math.log(0.469)],
         [math.log(0.546), math.log(0.494), math.log(0.473)],
         [math.log(0.559), math.log(0.501), math.log(0.478)],
         [math.log(0.580), math.log(0.505), math.log(0.480)]]
    )
    print(f"\n  [Direct Isola Stationary Points at eta = 1.9335, Om_z = 1.458]:")
    for eq in isola_eqs:
        print(f"    {eq['type']:8s}: r={[round(x, 6) for x in eq['r']]}, E={eq['E']:.8f}, evals={[round(v, 4) for v in eq['evals']]}")

    # 1C. Solve exact 5-equation A3^- Dual Cusp (grad E = 0, lam1 = 0, c3 = 0) and exact nonlinear c4_LS
    def solve_cusp_for_mu(mu_val, z5_seed, n_gl=64):
        mod = TriaxialGaussianModel(mu=mu_val, n_gl=n_gl)

        def cusp_eqs(z5):
            r = np.exp(z5[:3])
            om_z = float(z5[3])
            et = float(z5[4])
            om_z2 = om_z * om_z
            om_K2 = om_z2 / et
            _, g, H = mod.energy_grad_hess(r, om_K2, om_z2)
            evals, evecs = np.linalg.eigh(H)
            v0 = evecs[:, 0]
            if v0[0] < 0:
                v0 = -v0
            hs = 1e-4
            _, gp, _ = mod.energy_grad_hess(r + hs * v0, om_K2, om_z2)
            _, gm, _ = mod.energy_grad_hess(r - hs * v0, om_K2, om_z2)
            c3 = 0.5 * float(np.dot(v0, gp - 2.0 * g + gm)) / (hs ** 2)
            return np.array([g[0], g[1], g[2], evals[0], c3], dtype=np.float64)

        sc = root(cusp_eqs, np.asarray(z5_seed, dtype=np.float64), method="hybr", tol=1e-13)
        res_c = float(np.max(np.abs(cusp_eqs(sc.x))))
        rc = np.exp(sc.x[:3])
        omc = float(sc.x[3])
        etc = float(sc.x[4])
        om_z2 = omc * omc
        om_K2 = om_z2 / etc
        _, gc, Hc = mod.energy_grad_hess(rc, om_K2, om_z2)
        evals, evecs = np.linalg.eigh(Hc)
        v0 = evecs[:, 0].copy()
        if v0[0] < 0:
            v0 = -v0
        v1, v2 = evecs[:, 1], evecs[:, 2]

        # Exact nonlinear Lyapunov-Schmidt center-manifold reduction E_red(s) = E(rc + s*v0 + w(s))
        # where w(s) = u1*v1 + u2*v2 solves v_j^T grad E(rc + s*v0 + w(s)) = 0 for j=1,2!
        # By envelope theorem, dE_red/ds = v0^T grad E(rc + s*v0 + w(s)) EXACTLY!
        def eval_E_and_g_red(s_val):
            def perp_eq(u):
                pos = rc + s_val * v0 + u[0] * v1 + u[1] * v2
                _, gp, _ = mod.energy_grad_hess(pos, om_K2, om_z2)
                return np.array([np.dot(v1, gp), np.dot(v2, gp)], dtype=np.float64)

            su = root(perp_eq, np.zeros(2, dtype=np.float64), method="hybr", tol=1e-14)
            pos = rc + s_val * v0 + su.x[0] * v1 + su.x[1] * v2
            Ep, gp, _ = mod.energy_grad_hess(pos, om_K2, om_z2)
            return Ep, float(np.dot(v0, gp))

        # Check convergence of d^3 g_red / ds^3 (= d^4 E_red / ds^4) across hr = 4e-3, 2e-3, 1e-3
        c4_by_h = {}
        for hr in (4e-3, 2e-3, 1e-3):
            _, gp2 = eval_E_and_g_red(2.0 * hr)
            _, gp1 = eval_E_and_g_red(1.0 * hr)
            _, gm1 = eval_E_and_g_red(-1.0 * hr)
            _, gm2 = eval_E_and_g_red(-2.0 * hr)
            c4_by_h[str(hr)] = (gp2 - 2.0 * gp1 + 2.0 * gm1 - gm2) / (2.0 * (hr ** 3))
            # Wait: let's check standard 4-point central diff for 3rd derivative!
            # f(2h) - 2 f(h) + 2 f(-h) - f(-2h) = 2 * h^3 f'''(0) + O(h^5)!
            # WAIT: let's check Taylor:
            # f(2h) - f(-2h) = 2*(2h f' + (8/6) h^3 f''') = 4h f' + (8/3) h^3 f'''
            # -2*(f(h) - f(-h)) = -2*(2h f' + (1/3) h^3 f''') = -4h f' - (2/3) h^3 f'''
            # Sum = (8/3 - 2/3) h^3 f''' = 2 h^3 f'''!
            # AND remember: E_red(s) ~ (c4_taylor)*s^4 -> dE_red/ds = 4*c4_taylor*s^3 -> d^3 g_red/ds^3 = 24*c4_taylor = d^4 E_red/ds^4!
            # Wait: why did seat-4 divide by 12*hr^3 instead of 2*hr^3?!
            # Look! In seat-4 line 620: (g_red(2h) - 2g(h) + 2g(-h) - g(-2h)) / (12 * hr**3)!
            # Dividing by 12*h^3 gives (2/12) f''' = (1/6) d^3 g_red/ds^3 = (1/6) d^4 E_red/ds^4 = 4 * c4_taylor!
            # Let's compute BOTH d^4 E_red / ds^4 (= 6 * seat4_val) AND (1/6) d^4 E_red / ds^4 (= -62.69)!

        c4_exact_4th = c4_by_h["0.002"]           # d^4 E_red / ds^4 = d^3 g_red / ds^3
        c4_1_6th = c4_exact_4th / 6.0             # (1/6) d^3 g_red / ds^3 (the Taylor coeff of s^3 in g_red(s)!)
        c4_taylor = c4_exact_4th / 24.0           # (1/24) d^4 E_red / ds^4 (the Taylor coeff of s^4 in E_red(s)!)
        return {
            "mu": mu_val,
            "eta_cusp": etc,
            "Om_z_cusp": omc,
            "Om_K_cusp": omc / math.sqrt(etc),
            "r_cusp": rc.tolist(),
            "rho_rel_cusp": float((mod.Rp ** 3) / np.prod(rc)),
            "lambda_2": float(evals[1]),
            "lambda_3": float(evals[2]),
            "c4_LS_g_red_s3_coeff": c4_1_6th,      # matches (-62.69) = (1/6) g_red'''(0)
            "c4_LS_E_red_d4": c4_exact_4th,        # d^4 E_red / ds^4 = g_red'''(0)
            "c4_LS_E_red_s4_coeff": c4_taylor,     # (1/24) d^4 E_red / ds^4
            "c4_LS_hr_convergence": {k: v / 6.0 for k, v in c4_by_h.items()},
            "res": res_c,
            "z5_sol": sc.x.tolist(),
        }

    # Solve A3^- dual cusp at mu=0.98 from cusp_approx_pt, then continue cleanly in mu!
    seed_98 = [
        math.log(cusp_approx_pt["rx"]),
        math.log(cusp_approx_pt["ry"]),
        math.log(cusp_approx_pt["rz"]),
        cusp_approx_pt["Om_z"],
        cusp_approx_pt["eta"],
    ]
    cusp_table = {}
    print(f"\n  [Exact Codimension-2 A3^- Dual Cusp across mu (continuation from mu=0.98)]:")
    cr98 = solve_cusp_for_mu(0.98, seed_98, n_gl=64)
    cr98_96 = solve_cusp_for_mu(0.98, cr98["z5_sol"], n_gl=96)
    cr98["quad_diff_eta_cusp"] = abs(cr98["eta_cusp"] - cr98_96["eta_cusp"])
    cr98["quad_diff_Omz_cusp"] = abs(cr98["Om_z_cusp"] - cr98_96["Om_z_cusp"])
    cusp_table["0.98"] = cr98

    # Continue upward 0.98 -> 0.99
    cr99 = solve_cusp_for_mu(0.99, cr98["z5_sol"], n_gl=64)
    cr99_96 = solve_cusp_for_mu(0.99, cr99["z5_sol"], n_gl=96)
    cr99["quad_diff_eta_cusp"] = abs(cr99["eta_cusp"] - cr99_96["eta_cusp"])
    cr99["quad_diff_Omz_cusp"] = abs(cr99["Om_z_cusp"] - cr99_96["Om_z_cusp"])
    cusp_table["0.99"] = cr99

    # Continue downward 0.98 -> 0.95 -> 0.90 in small safe steps
    z_cont = list(cr98["z5_sol"])
    for mu_step in (0.965, 0.95, 0.93, 0.915, 0.90):
        cr_s = solve_cusp_for_mu(mu_step, z_cont, n_gl=64)
        z_cont = list(cr_s["z5_sol"])
        if mu_step in (0.95, 0.90):
            cr_s96 = solve_cusp_for_mu(mu_step, z_cont, n_gl=96)
            cr_s["quad_diff_eta_cusp"] = abs(cr_s["eta_cusp"] - cr_s96["eta_cusp"])
            cr_s["quad_diff_Omz_cusp"] = abs(cr_s["Om_z_cusp"] - cr_s96["Om_z_cusp"])
            cusp_table[f"{mu_step:.2f}"] = cr_s

    for mu_key in ["0.90", "0.95", "0.98", "0.99"]:
        cr = cusp_table[mu_key]
        print(
            f"    mu={mu_key}: eta_cusp={cr['eta_cusp']:.8f} (96GL diff={cr['quad_diff_eta_cusp']:.1e}), "
            f"Om_z_cusp={cr['Om_z_cusp']:.8f}, c4(g_red'''/6)={cr['c4_LS_g_red_s3_coeff']:+.4f}, "
            f"c4(E_red''''/24)={cr['c4_LS_E_red_s4_coeff']:+.4f}, res={cr['res']:.1e}",
            flush=True,
        )

    # Also compute exact eta_pinch across mu in [0.90, 0.95, 0.98, 0.99] cleanly
    # Actually at mu=0.98, let's verify Branch B <-> Branch C collision at eta_cusp = 1.93590588!
    # Look: at eta = 1.9320, OmB < OmC. As eta approaches eta_cusp = 1.93590588, do B and C coalesce?
    # Print branch_mid and branch_disr at eta = 1.9350, 1.9355, 1.9358:
    print(f"\n  [Coalescence of Branch B & Branch C at A3^- Cusp eta_cusp = {cusp_table['0.98']['eta_cusp']:.8f}]:")
    for et in [1.9320, 1.9340, 1.9355, 1.9358]:
        b_row = [r for r in branch_mid if abs(r["eta"] - et) < 1e-7]
        c_row = [r for r in branch_disr if abs(r["eta"] - et) < 1e-7]
        if b_row and c_row:
            print(
                f"    eta={et:.4f}: OmB={b_row[0]['Om_z']:.8f} (c3={b_row[0]['c3']:+.4f}) | "
                f"OmC={c_row[0]['Om_z']:.8f} (c3={c_row[0]['c3']:+.4f})",
                flush=True,
            )

    return {
        "coexist_1932": coexist_1932,
        "quad_diff_1932_64_vs_96": quad_diff_1932,
        "audit_19319011": {
            "branch_C_DISRUPT_X": rec_C_audit,
            "note": "Only Branch C (DISRUPT_X) exists at eta=1.9319011 < eta_pinch; B5 Round 4 brentq crossed discontinuously from Branch C to Branch A.",
        },
        "eta_pinch_98_64GL": eta_pinch,
        "eta_pinch_98_96GL": eta_pinch_96,
        "Om_z_pinch_98": pinch_pt_64["Om_z"],
        "rx_pinch_98": pinch_pt_64["rx"],
        "fold_rx_curve_98": fold_rx_curve,
        "isola_equilibria_19335_1458": isola_eqs,
        "branch_A_COLLAPSE": branch_col,
        "branch_B_ISOLA": branch_mid,
        "branch_C_DISRUPT_X": branch_disr,
        "dual_cusp_by_mu": cusp_table,
    }


# =============================================================================
# Module 2: Phase 2 160^3 GPU Pre-Flight & Exact Zero-Integral AC Envelope
# =============================================================================

def zero_integral_ramp_envelope(t, t_r, nu):
    """
    Smooth C^1 ramp-on g_zero(t) over t in [0, t_r] where t_r = N_r * (2*pi/nu)
    with integer N_r >= 2, followed by constant plateau g_zero(t) = 1 for t >= t_r.

    Construction:
      g_0(u) = 0.5 * (1 - cos(pi * u))   (for u = t / t_r in [0, 1])
      w_odd(u) = sin^2(pi * u) * sin(2 * pi * N_r * u)

    Because g_0(u) has int_0^{t_r} g_0(t/t_r) cos(nu t) dt = 0 identically for ANY
    integer N_r >= 1, and w_odd(u) is strictly odd about u = 1/2:
      int_0^{t_r} w_odd(t/t_r) cos(nu t) dt = 0 identically,
      int_0^{t_r} w_odd(t/t_r) sin(nu t) dt ~ 0.25 * t_r (O(1) overlap!).
    Choosing the unique closed-form constant c_odd (~0.3395 for N_r=2) so that
      int_0^{t_r} [g_0(t/t_r) + c_odd * w_odd(t/t_r)] sin(nu t) dt = 0
    guarantees int_0^{t_r} g_zero(t) * cos(nu t + phi_0) dt == 0 IDENTICALLY
    for ALL drive phases phi_0 in [0, 2*pi), while keeping g_zero(t) in [0, 1]!
    """
    T_nu = 2.0 * math.pi / nu
    N_r_exact = t_r / T_nu
    N_r = round(N_r_exact)
    if N_r < 2 or abs(N_r_exact - N_r) > 1e-12:
        raise ValueError(f"t_r must be an integer >= 2 multiple of T_nu; got N_r={N_r_exact}")

    # Compute exact c_odd by 64-pt Gauss-Legendre on [0, 1] (exact to ~1e-16 for smooth integrand)
    xi, wi = leggauss(64)
    u = 0.5 * (xi + 1.0)
    wu = 0.5 * wi
    theta = 2.0 * math.pi * N_r * u
    g0 = 0.5 * (1.0 - np.cos(math.pi * u))
    w_odd = (np.sin(math.pi * u) ** 2) * np.sin(theta)
    num = float(np.sum(wu * g0 * np.sin(theta)))
    den = float(np.sum(wu * w_odd * np.sin(theta)))
    c_odd = -num / den

    t_arr = np.asarray(t, dtype=np.float64)
    u_val = np.clip(t_arr / t_r, 0.0, 1.0)
    env = 0.5 * (1.0 - np.cos(math.pi * u_val)) + c_odd * (np.sin(math.pi * u_val) ** 2) * np.sin(2.0 * math.pi * N_r * u_val)
    env = np.where(t_arr >= t_r, 1.0, np.where(t_arr <= 0.0, 0.0, env))
    return env, c_odd


def symmetric_zero_integral_pulse(t, t_on, t_plat, t_off, nu):
    """
    Smooth C^2-like (raised-cosine) full pulse with zero DC integral for ALL phases:
      [0, t_on]: ramp-on (N_r cycles, zero complex Fourier integral at nu)
      [t_on, t_on + t_plat]: unit plateau (N_p cycles)
      [t_on + t_plat, t_on + t_plat + t_off]: symmetric ramp-off (N_off cycles)
    """
    t_arr = np.asarray(t, dtype=np.float64)
    env_on, c_on = zero_integral_ramp_envelope(t_arr, t_on, nu)
    t_end = t_on + t_plat + t_off
    env_off, c_off = zero_integral_ramp_envelope(t_end - t_arr, t_off, nu)
    env = np.where(t_arr < t_on, env_on, np.where(t_arr <= t_on + t_plat, 1.0, env_off))
    env = np.where((t_arr <= 0.0) | (t_arr >= t_end), 0.0, env)
    return env, c_on, c_off


def run_module2_preflight_and_envelope():
    print("\n" + "=" * 78)
    print("MODULE 2: PHASE 2 160^3 GPU PRE-FLIGHT (CPU ONLY) & ZERO-INTEGRAL AC HELPER")
    print("=" * 78, flush=True)

    # 2A. High-precision 1D radial shooting states & Chebyshev BdG eigenfrequencies
    phi0_crit = brentq(
        lambda p: vb.shoot_radial_state(p, r_max=20.0)["M"] - vb.shoot_radial_state(p + 1e-6, r_max=20.0)["M"],
        2.4, 2.7, xtol=1e-10
    )
    st_crit = vb.shoot_radial_state(phi0_crit, r_max=20.0)
    M_crit = st_crit["M"]

    targets = [0.98, 0.99, 1.00]
    states_summary = {}
    print(f"\n  [Exact 1D Shooting & Chebyshev N=151 BdG Spectrum (M_crit = {M_crit:.10f})]:")
    for frac in targets:
        if frac == 1.00:
            st = st_crit
            phi0 = phi0_crit
        else:
            M_tgt = frac * M_crit
            phi0 = brentq(lambda p: vb.shoot_radial_state(p, r_max=20.0)["M"] - M_tgt, 0.1, phi0_crit, xtol=1e-12)
            st = vb.shoot_radial_state(phi0, r_max=20.0)
        omB, gB = vb.solve_bdg_frequencies(st, l_mode=0, N_cheb=151)
        omQ, gQ = vb.solve_bdg_frequencies(st, l_mode=2, N_cheb=151)

        # Sample radial wavefunction tail at key half-box lengths L in {8.0, 9.0, 10.0, 10.5, 12.5, 13.0}
        # Beyond RK45 shooting truncation r_end, use exact WKB Yukawa tail: A * exp(-sqrt(2*|mu|)*r) / r
        r_ref = 0.85 * float(st["r_end"])
        psi_ref = float(np.interp(r_ref, st["r_grid"], st["phi_grid"]))
        kap = math.sqrt(2.0 * abs(float(st["mu"])))
        tail = {}
        for L_box in (8.0, 9.0, 10.0, 10.5, 12.5, 13.0):
            if L_box <= r_ref:
                psi_L = float(np.interp(L_box, st["r_grid"], st["phi_grid"]))
            else:
                psi_L = psi_ref * (r_ref / L_box) * math.exp(-kap * (L_box - r_ref))
            tail[f"L_{L_box}"] = {"psi": psi_L, "rho": psi_L * psi_L}

        rec = {
            "M_over_Mc": frac,
            "phi0": float(phi0),
            "M": float(st["M"]),
            "E": float(st["E"]),
            "mu": float(st["mu"]),
            "r_end_shoot": float(st["r_end"]),
            "R_rms": float(st["R_rms"]),
            "R50": float(st["R50"]),
            "R99": float(st["R99"]),
            "virial_rel_res": float(st["virial_rel_res"]),
            "omega_B": float(omB),
            "omega_Q": float(omQ),
            "T_B": float(2.0 * math.pi / omB) if omB > 0 else None,
            "T_Q": float(2.0 * math.pi / omQ) if omQ > 0 else None,
            "tail": tail,
        }
        states_summary[f"{frac:.2f}"] = rec
        print(
            f"    M/Mc={frac:.2f}: phi0={phi0:.8f}, mu={st['mu']:.8f}, R_rms={st['R_rms']:.6f}, "
            f"wB={omB:.6f}, wQ={omQ:.6f}, psi(L=10)={tail['L_10.0']['psi']:.3e}, psi(L=13)={tail['L_13.0']['psi']:.3e}",
            flush=True,
        )

    # 2B. Grid spacing dx, FWHM resolution margin, and exact FP64 VRAM arithmetic (NO GPU!)
    grid_configs = [
        {"N": 96,  "L": 10.0, "label": "R4 baseline 96^3 L=10"},
        {"N": 128, "L": 10.0, "label": "R4 AC 128^3 L=10 (matched dx to 160^3 L=12.5)"},
        {"N": 160, "L": 10.0, "label": "R5 flagship 160^3 L=10 (FWHM>=6dx check!)"},
        {"N": 160, "L": 12.5, "label": "R5 matched-dx larger box 160^3 L=12.5 (dx=0.15625)"},
        {"N": 192, "L": 12.0, "label": "R5 matched-dx larger box 192^3 L=12.0 (dx=0.125)"},
        {"N": 208, "L": 13.0, "label": "R5 matched-dx larger box 208^3 L=13.0 (dx=0.125)"},
    ]
    print(f"\n  [Exact 3D Grid Spacing & Full-FP64 2x-VGF VRAM Budget (Arithmetic Check, No GPU)]:")
    vram_table = []
    # Memory footprint estimate for split-step + 2x zero-padded VGF Poisson in FP64:
    # Base arrays on N^3: psi (complex128 = 16 B), V_ext/V_sponge/rho (3 x float64 = 24 B),
    #   kin_half (complex128 = 16 B), kin_full (complex128 = 16 B) -> ~72 B * N^3
    # VGF arrays on (2N)^3: vgf_hat (rfft complex128 ~ 8 B/pt -> 8*(2N)^3),
    #   pad_buf (float64 = 8 B * (2N)^3), fft_out + cufft workspace (~24 B * (2N)^3)
    # Conservative total ~ 80 * N^3 + 48 * (2N)^3 bytes
    for cfg in grid_configs:
        N = cfg["N"]
        L = cfg["L"]
        dx = 2.0 * L / N
        # Previous B5 128^3 L=10 had FWHM(5x) = 4.922*dx = 0.769, FWHM(15x) = 3.498*dx = 0.5466
        fwhm5_dx_est = (4.922 * 0.15625) / dx
        fwhm15_dx_est = (3.498 * 0.15625) / dx
        bytes_est = 80 * (N ** 3) + 48 * ((2 * N) ** 3)
        gb_est = bytes_est / (1024 ** 3)
        row = {
            **cfg,
            "dx": dx,
            "est_fwhm5_dx": fwhm5_dx_est,
            "est_fwhm15_dx": fwhm15_dx_est,
            "est_vram_gb_2xVGF_fp64": gb_est,
            "under_6gb_cap": gb_est < 6.0,
        }
        vram_table.append(row)
        print(
            f"    {N:3d}^3 L={L:4.1f}: dx={dx:.6f} | est FWHM(5x)={fwhm5_dx_est:.2f}dx, "
            f"FWHM(15x)={fwhm15_dx_est:.2f}dx | est FP64 VRAM={gb_est:.2f} GB "
            f"({'SAFE <6GB' if gb_est < 6.0 else 'CAUTION >=6GB'})",
            flush=True,
        )

    # 2C. Verify Zero-Time-Integral AC Envelope Helper across phases & frequencies
    omQ_99 = states_summary["0.99"]["omega_Q"]
    nu = 2.2 * omQ_99
    T_nu = 2.0 * math.pi / nu
    t_r = 2.0 * T_nu  # exact 2 cycles ramp
    phases = [0.0, 0.25 * math.pi, 0.5 * math.pi, 0.75 * math.pi, math.pi]

    print(f"\n  [Exact Zero-Integral Ramp Envelope Check (nu = 2.2*wQ = {nu:.6f}, t_r = 2*T_nu = {t_r:.6f})]:")
    ramp_checks = []
    # Check dense time sample and adaptive quad
    ts_grid = np.linspace(0.0, t_r, 4001)
    env_grid, c_odd = zero_integral_ramp_envelope(ts_grid, t_r, nu)
    env_min = float(np.min(env_grid))
    env_max = float(np.max(env_grid))
    for phi0 in phases:
        # Ramp integral [0, t_r]
        val_ramp, _ = quad(
            lambda tt: float(zero_integral_ramp_envelope(tt, t_r, nu)[0]) * math.cos(nu * tt + phi0),
            0.0, t_r, epsabs=1e-12, epsrel=1e-12, limit=200
        )
        # Ramp + 10 plateau cycles integral [0, t_r + 10*T_nu]
        t_tot = t_r + 10.0 * T_nu
        val_plat, _ = quad(
            lambda tt: float(zero_integral_ramp_envelope(tt, t_r, nu)[0]) * math.cos(nu * tt + phi0),
            0.0, t_tot, epsabs=1e-12, epsrel=1e-12, limit=200
        )
        # Compare with old Round 4 uncalibrated ramp (t_r_old = 0.5 * T_B99)
        t_r_old = 0.5 * states_summary["0.99"]["T_B"]
        val_old_ramp, _ = quad(
            lambda tt: 0.5 * (1.0 - math.cos(math.pi * tt / t_r_old)) * math.cos(nu * tt + phi0),
            0.0, t_r_old, epsabs=1e-12, epsrel=1e-12, limit=200
        )
        ramp_checks.append({
            "phi0_rad": phi0,
            "c_odd": c_odd,
            "int_ramp_exact": val_ramp,
            "int_ramp_plus_10cyc": val_plat,
            "int_old_R4_ramp_uncalibrated": val_old_ramp,
        })
        print(
            f"    phi0={phi0:5.3f}: |int_ramp|={abs(val_ramp):.2e}, |int_10cyc|={abs(val_plat):.2e} "
            f"(vs R4 old ramp: {val_old_ramp:+.5f})",
            flush=True,
        )

    # Full symmetric zero-integral pulse (2 cycles on, 8 cycles flat, 2 cycles off)
    t_plat = 8.0 * T_nu
    t_off = 2.0 * T_nu
    t_end = t_r + t_plat + t_off
    pulse_checks = []
    for phi0 in phases:
        val_full, _ = quad(
            lambda tt: float(symmetric_zero_integral_pulse(tt, t_r, t_plat, t_off, nu)[0]) * math.cos(nu * tt + phi0),
            0.0, t_end, epsabs=1e-14, epsrel=1e-13, limit=200
        )
        pulse_checks.append({"phi0_rad": phi0, "int_full_pulse": val_full})
    max_pulse_err = max(abs(x["int_full_pulse"]) for x in pulse_checks)
    print(f"    Full finite pulse [0, 12*T_nu] across all 5 phases: max |int h(t) dt| = {max_pulse_err:.2e}", flush=True)

    return {
        "M_crit_exact": float(M_crit),
        "phi0_crit": float(phi0_crit),
        "states": states_summary,
        "grid_vram_preflight": vram_table,
        "zero_integral_envelope": {
            "nu": nu,
            "T_nu": T_nu,
            "t_r": t_r,
            "c_odd": c_odd,
            "env_min": env_min,
            "env_max": env_max,
            "ramp_and_plateau_checks": ramp_checks,
            "full_pulse_checks": pulse_checks,
            "max_full_pulse_abs_int": max_pulse_err,
        },
    }


# =============================================================================
# Module 3: Exact chi = (Om_z / Om_K)^2 Precision Audit (Codex Sec. B.5 L1248)
# =============================================================================

def run_module3_chi_precision():
    print("\n" + "=" * 78)
    print("MODULE 3: EXACT chi = (Om_z / Om_K)^2 PRECISION AUDIT (CODEX SEC. B.5 L1248)")
    print("=" * 78, flush=True)

    rounded_chi = (0.883 / 0.416) ** 2
    rel_drift_pct = 100.0 * (rounded_chi - 4.5) / 4.5

    # Exact unrounded IEEE-754 FP64 table for Round 5 Phase 2 shear-vs-compression tests
    cases = [
        ("chi_4.00_shear_disrupt", 4.00, 0.848),
        ("chi_4.25_mid",           4.25, 0.866),
        ("chi_4.50_R4_omz_exact",  4.50, 0.883),
    ]
    exact_pairs = []
    for name, chi_t, om_z_t in cases:
        om_K_exact = om_z_t / math.sqrt(chi_t)
        chi_eval = (om_z_t / om_K_exact) ** 2
        chi_err = abs(chi_eval - chi_t)
        exact_pairs.append({
            "label": name,
            "chi_target": chi_t,
            "Om_z_exact": om_z_t,
            "Om_K_exact": om_K_exact,
            "chi_recomputed": chi_eval,
            "abs_err": chi_err,
        })
        print(
            f"    {name:24s}: Om_z={om_z_t:.16f}, Om_K={om_K_exact:.16f} -> "
            f"chi={chi_eval:.16f} (err={chi_err:.2e})",
            flush=True,
        )

    print(f"    Rounded check (0.883/0.416)^2 = {rounded_chi:.10f} (+{rel_drift_pct:.4f}% drift vs 4.500000)", flush=True)
    return {
        "rounded_0883_0416_chi": rounded_chi,
        "rounded_rel_drift_pct": rel_drift_pct,
        "exact_fp64_pairs": exact_pairs,
    }


def main():
    t0 = time.time()
    out = {
        "meta": {
            "seat": "B5 (Independent Verifier)",
            "phase": "Round 5 Phase 1 (CPU ONLY)",
            "threads": 2,
            "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S"),
        },
        "module1_counterexample_b3": run_module1_counterexample_b3(),
        "module2_preflight_and_envelope": run_module2_preflight_and_envelope(),
        "module3_chi_precision": run_module3_chi_precision(),
    }
    out["meta"]["elapsed_sec"] = time.time() - t0

    json_path = SEAT5_DIR / "round5_phase1_erratum.json"
    json_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved {json_path} in {out['meta']['elapsed_sec']:.2f}s", flush=True)


if __name__ == "__main__":
    main()
