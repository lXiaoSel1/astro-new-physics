"""
Step 2: Non-Radial 3D Larson-Penston Linearized Spectral Pencil & CAP-Tractability Kill-Gate.

Convention (EXACT, verified analytically):
  Self-similar time: s = -ln(-t), radius: r = |x| / (-t)^(2-gamma)
  Perturbation ansatz: delta f(r, theta, phi, s) = exp(lambda * s) * f(r) * Y_{l,m}(theta, phi)
  Exact analytical gauge eigenvalues for l = 1 (dipole, irrotational):
    - Space-translation gauge mode: lambda_1^trans(gamma) = 2 - gamma  (= 1.00 at gamma=1.00)
    - Galilean-boost gauge mode:    lambda_1^boost(gamma) = 1 - gamma  (= 0.00 at gamma=1.00)
  Exact analytical decoupled vorticity spectra (proven block-triangular):
    - Axial (odd-parity) smooth modes:  lambda_ax(l, j)  = 1 - ((4 - 3*gamma)/3)*(l + 1 + 2*j), j >= 0
    - Polar (even-parity) smooth modes: lambda_pol(l, j) = 3 - 2*gamma - ((4 - 3*gamma)/3)*(l + 2 + 2*j), j >= 0

Tests:
  Check 1: Exact recovery & exponential N-convergence (N=32, 48, 64) of lambda_1^trans = 2 - gamma.
  Check 2: Reproduction of Lai (2000) / Hanawa-Matsumoto (2000) l=2 quadrupole bar mode lambda_2(gamma),
           exact crossing gamma_crit (~1.09), N=32,48,64 & R_max convergence, plus l=3 check.
  Check 3: Full right-half-plane spectrum audit (essential spectrum, sonic-point modes, rotational block),
           Chebyshev coefficient exponential decay across y_*, and Bauer-Fike / eigenvector condition
           number for Newton-Kantorovich / Rouche CAP feasibility.
"""
import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eig

OUT_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe2_F1_larson_penston")


def cheb_diff(N):
    """Chebyshev Gauss-Lobatto nodes xi in [-1, 1] (descending: +1 to -1) and differentiation matrix D."""
    j = np.arange(N + 1)
    xi = np.cos(np.pi * j / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[N] = 2.0
    c = c * ((-1.0) ** j)
    X = np.tile(xi, (N + 1, 1))
    dX = X.T - X
    D = (np.outer(c, 1.0 / c)) / (dX + np.eye(N + 1))
    D = D - np.diag(np.sum(D, axis=1))
    return xi, D


def poly_eval_f64(coeffs, x):
    s = np.zeros_like(x, dtype=np.float64)
    for v in reversed(coeffs):
        s = s * x + v
    return s


def poly_deriv_f64(coeffs, x):
    s = np.zeros_like(x, dtype=np.float64)
    for k in range(len(coeffs) - 1, 0, -1):
        s = s * x + k * coeffs[k]
    return s


def rhs_f64(r, y, gamma):
    w, R = y
    c2 = R ** (gamma - 1.0) if gamma != 1.0 else 1.0
    D = c2 - w * w
    a43 = 4.0 - 3.0 * gamma
    N_R = 2.0 * w * w / r + (gamma - 1.0) * w + (gamma - 1.0) * (2.0 - gamma) * r - R * w / a43
    N_w = c2 * (a43 - 2.0 * w / r) - w * ((3.0 - 2.0 * gamma) * w + (gamma - 1.0) * (2.0 - gamma) * r - R * w / a43)
    return [N_w / D, R * N_R / D]


def build_background_on_grid(prof, r_grid):
    """
    Evaluate (w, R, w', R'/R, c^2, w/r, (R'/R)/r) on arbitrary r_grid >= 0
    to float64 machine precision (< 1e-13 ODE residual) using DOP853 + order-20 Taylor patches.
    """
    gamma = prof["gamma"]
    y_star = float(prof["y_star"])
    w_oc = [float(x) for x in prof["w_origin_taylor"]]
    R_oc = [float(x) for x in prof["R_origin_taylor"]]
    w_sc = [float(x) for x in prof["w_sonic_taylor"]]
    R_sc = [float(x) for x in prof["R_sonic_taylor"]]

    eps0 = 0.02
    epss = 0.02
    r_max = float(np.max(r_grid))

    # Solve subsonic [eps0, y_* - epss] with dense DOP853
    y0_sub = [float(poly_eval_f64(w_oc, np.array(eps0))), float(poly_eval_f64(R_oc, np.array(eps0)))]
    sol_sub = solve_ivp(
        lambda r, y: rhs_f64(r, y, gamma),
        (eps0, y_star - epss),
        y0_sub,
        method="DOP853",
        rtol=1e-13,
        atol=1e-15,
        dense_output=True,
    )
    # Verify DOP853 matches exact sonic Taylor at y_* - epss!
    w_tay_m = float(poly_eval_f64(w_sc, np.array(-epss)))
    R_tay_m = float(poly_eval_f64(R_sc, np.array(-epss)))
    dop_sonic_err = max(abs(sol_sub.y[0, -1] - w_tay_m), abs(sol_sub.y[1, -1] - R_tay_m))

    # Solve supersonic [y_* + epss, max(r_max + 1.0, y_* + 1.0)]
    y0_sup = [float(poly_eval_f64(w_sc, np.array(epss))), float(poly_eval_f64(R_sc, np.array(epss)))]
    sol_sup = solve_ivp(
        lambda r, y: rhs_f64(r, y, gamma),
        (y_star + epss, max(r_max + 1.0, y_star + 1.0)),
        y0_sup,
        method="DOP853",
        rtol=1e-13,
        atol=1e-15,
        dense_output=True,
    )

    n = len(r_grid)
    w = np.zeros(n)
    R = np.zeros(n)
    wp = np.zeros(n)
    Rp = np.zeros(n)
    w_over_r = np.zeros(n)
    q_over_r = np.zeros(n)  # (R'/R)/r

    a43 = 4.0 - 3.0 * gamma
    for i, r in enumerate(r_grid):
        if r <= eps0:
            w[i] = poly_eval_f64(w_oc, r)
            R[i] = poly_eval_f64(R_oc, r)
            wp[i] = poly_deriv_f64(w_oc, r)
            Rp[i] = poly_deriv_f64(R_oc, r)
            # Smooth analytic w/r and (R'/R)/r at r=0!
            w_over_r[i] = poly_eval_f64(w_oc[1:], r)
            # Rp(r) = 2*R2*r + 4*R4*r^3 + ... => Rp/r = 2*R2 + 4*R4*r^2 + ...
            Rp_over_r = poly_eval_f64([k * R_oc[k] for k in range(1, len(R_oc))], r)
            # Note R_oc[1] == 0 so shift by 1: Rp(r)/r = sum_{k>=2} k*R_oc[k]*r^{k-2}
            Rp_over_r = sum(k * R_oc[k] * (r ** (k - 2)) for k in range(2, len(R_oc)))
            q_over_r[i] = Rp_over_r / R[i]
        elif abs(r - y_star) <= epss:
            h = r - y_star
            w[i] = poly_eval_f64(w_sc, h)
            R[i] = poly_eval_f64(R_sc, h)
            wp[i] = poly_deriv_f64(w_sc, h)
            Rp[i] = poly_deriv_f64(R_sc, h)
            w_over_r[i] = w[i] / r
            q_over_r[i] = (Rp[i] / R[i]) / r
        elif r < y_star - epss:
            wv, Rv = sol_sub.sol(r)
            w[i], R[i] = wv, Rv
            wp[i], Rp[i] = rhs_f64(r, (wv, Rv), gamma)
            w_over_r[i] = wv / r
            q_over_r[i] = (Rp[i] / Rv) / r
        else:
            wv, Rv = sol_sup.sol(r)
            w[i], R[i] = wv, Rv
            wp[i], Rp[i] = rhs_f64(r, (wv, Rv), gamma)
            w_over_r[i] = wv / r
            q_over_r[i] = (Rp[i] / Rv) / r

    c2 = R ** (gamma - 1.0) if gamma != 1.0 else np.ones_like(R)
    q = Rp / R
    # Check exact background ODE residual on ALL interior points (r > 0)
    mask = r_grid > 0
    res_cont = np.max(np.abs(w[mask] * q[mask] + wp[mask] + 2.0 * w_over_r[mask] + (3.0 * gamma - 4.0)))
    res_mom = np.max(
        np.abs(
            w[mask] * wp[mask]
            + (2.0 * gamma - 3.0) * w[mask]
            - (gamma - 1.0) * (2.0 - gamma) * r_grid[mask]
            + R[mask] * w[mask] / a43
            + c2[mask] * q[mask]
        )
    )
    return {
        "w": w, "R": R, "wp": wp, "Rp": Rp, "q": q, "c2": c2,
        "w_over_r": w_over_r, "q_over_r": q_over_r,
        "dop_sonic_err": dop_sonic_err,
        "bg_res_cont": float(res_cont),
        "bg_res_mom": float(res_mom),
    }


def build_single_domain_map(N, L=3.0, R_max=150.0):
    """
    Smooth rational map xi in [-1, 1] -> r in [0, R_max]:
      s = (1 + xi)/2 in [0, 1]  (note xi descending +1..-1 => j=0 is R_max, j=N is r=0)
      r = L * s / (1 + eps - s),  eps = L / R_max
    Returns (r, Dr, D2r, xi)
    """
    xi, Dxi = cheb_diff(N)
    # Reverse so j=0 is r=0 (xi=-1) and j=N is r=R_max (xi=+1)
    xi = xi[::-1]
    Dxi = Dxi[::-1, ::-1]
    s = 0.5 * (1.0 + xi)
    eps = L / R_max
    denom = 1.0 + eps - s
    r = L * s / denom
    # dr/dxi = (dr/ds)*(ds/dxi) = 0.5 * L * (1 + eps) / denom^2
    dr_dxi = 0.5 * L * (1.0 + eps) / (denom ** 2)
    # d^2 r / dxi^2 = 0.5 * L * (1 + eps) / denom^3
    dxi_dr = 1.0 / dr_dxi
    Dr = np.diag(dxi_dr) @ Dxi
    D2r = Dr @ Dr
    return r, Dr, D2r, xi


def assemble_irrotational_pencil(prof, ell, N, L=3.0, R_max=150.0):
    """
    Assemble generalized eigenvalue problem A x = lambda B x for the 3-field
    irrotational non-radial perturbation system (sigma_tilde, chi_tilde, phi_tilde)
    with even-parity smooth factor g(r) = (r / sqrt(1 + r^2))^ell.
    State vector x = [sigma_tilde (N+1), chi_tilde (N+1), phi_tilde (N+1)], size 3*(N+1).
    """
    gamma = prof["gamma"]
    r, Dr, D2r, xi = build_single_domain_map(N, L=L, R_max=R_max)
    bg = build_background_on_grid(prof, r)
    n = N + 1
    I = np.eye(n)
    Z = np.zeros((n, n))

    w = bg["w"]
    R = bg["R"]
    q = bg["q"]
    c2 = bg["c2"]
    w_over_r = bg["w_over_r"]
    q_over_r = bg["q_over_r"]

    # Smooth factored coefficients:
    # g'/g = ell / (r * (1 + r^2))
    # w*(g'/g) = w_over_r * ell / (1 + r^2)
    # q*(g'/g) = q_over_r * ell / (1 + r^2)
    inv1r2 = 1.0 / (1.0 + r * r)
    w_ag = w_over_r * ell * inv1r2
    q_ag = q_over_r * ell * inv1r2

    # Radial ell-Laplacian operator on tilde variables:
    # Lap_t[f] = f'' + (2*ell + 2 + 2*r^2)/(r*(1+r^2)) * f' - ell*(2*ell + 3 + (ell+1)*r^2)/(1+r^2)^2 * f
    # At r = 0 (j = 0), since f'(0) = 0 (even), f'/r -> f''(0), so Lap_t[f](0) = (2*ell + 3)*f''(0) - ell*(2*ell + 3)*f(0)
    Lap_t = np.zeros((n, n))
    coeff0 = -ell * (2.0 * ell + 3.0 + (ell + 1.0) * r * r) * (inv1r2 ** 2)
    # Row 0 (r=0):
    Lap_t[0, :] = (2.0 * ell + 3.0) * D2r[0, :] + coeff0[0] * I[0, :]
    # Rows 1..N (r>0):
    c1 = (2.0 * ell + 2.0 + 2.0 * r[1:] * r[1:]) / (r[1:] * (1.0 + r[1:] * r[1:]))
    Lap_t[1:, :] = D2r[1:, :] + np.diag(c1) @ Dr[1:, :] + np.diag(coeff0)[1:, :]

    # Equation (1): Continuity -> -lambda * sigma_t = w*sigma_t' + w_ag*sigma_t + Lap_t*chi_t + q*chi_t' + q_ag*chi_t
    # Put A x = lambda B x  <=>  L_op x = -lambda * M_op x  =>  A = -L_op, B = M_op (or A = L_op, B = -M_op)
    # Let's define:
    #   Row block 0 (Continuity):
    #     L_11 = diag(w)@Dr + diag(w_ag)
    #     L_12 = Lap_t + diag(q)@Dr + diag(q_ag)
    #     L_13 = 0
    #     Eq: L_11*sigma + L_12*chi + lambda*sigma = 0  =>  (-L_11)*sigma + (-L_12)*chi = lambda * sigma
    L11 = np.diag(w) @ Dr + np.diag(w_ag)
    L12 = Lap_t + np.diag(q) @ Dr + np.diag(q_ag)
    L13 = Z.copy()
    B11 = I.copy()
    B12 = Z.copy()
    B13 = Z.copy()

    # Row block 1 (Momentum):
    #   (2*gamma - 3 + w_ag)*chi + w*chi' + c^2*sigma + phi + lambda*chi = 0
    L21 = np.diag(c2)
    L22 = np.diag(2.0 * gamma - 3.0 + w_ag) + np.diag(w) @ Dr
    L23 = I.copy()
    B21 = Z.copy()
    B22 = I.copy()
    B23 = Z.copy()

    # Row block 2 (Poisson):
    #   Lap_t*phi - R*sigma = 0
    L31 = -np.diag(R)
    L32 = Z.copy()
    L33 = Lap_t.copy()
    B31 = Z.copy()
    B32 = Z.copy()
    B33 = Z.copy()

    # Assemble A = -L, B = B_mat so A x = lambda B x
    A = np.block([[-L11, -L12, -L13], [-L21, -L22, -L23], [-L31, -L32, -L33]])
    B = np.block([[B11, B12, B13], [B21, B22, B23], [B31, B32, B33]])

    # Boundary conditions!
    # 1. At r = 0 (index 0):
    #    Smooth even parity: chi_t'(0) = 0 (replace Continuity row 0!) and phi_t'(0) = 0 (replace Poisson row 0!).
    #    Keep Momentum row 0 intact (gives algebraic relation between sigma_t(0), chi_t(0), phi_t(0), lambda!).
    #    WAIT: does Continuity row 0 hold automatically when chi_t'(0) = 0? Yes, because Continuity at r=0 is even
    #    and involves sigma_t(0), chi_t''(0), chi_t(0), while chi_t'(0)=0 enforces evenness of the 2nd-order chi!
    row_c0 = 0
    A[row_c0, :] = 0.0
    B[row_c0, :] = 0.0
    A[row_c0, n:2 * n] = Dr[0, :]  # chi_t'(0) = 0

    row_p0 = 2 * n
    A[row_p0, :] = 0.0
    B[row_p0, :] = 0.0
    A[row_p0, 2 * n:3 * n] = Dr[0, :]  # phi_t'(0) = 0

    # 2. At r = R_max (index N = n-1):
    #    Fluid equations (Continuity row n-1 and Momentum row 2n-1) are OUTGOING supersonic -> keep PDE intact!
    #    Poisson row 3n-1 gets exact linear-in-lambda asymptotic multipole Robin BC:
    #    [(2-gamma)*(ell-2) + 2 + lambda] * (R_max * phi_t'(R_max) + (R_max*ag + ell + 1)*phi_t(R_max))
    #      + (2-gamma) * R_max^2 * R(R_max) * sigma_t(R_max) = 0
    #    Rearranged as A_row x = lambda * B_row x:
    #    -[((2-gamma)*(ell-2)+2)*(R_max*phi_t' + c_robin*phi_t) + (2-gamma)*R_max^2*R_end*sigma_t]
    #       = lambda * (R_max*phi_t' + c_robin*phi_t)
    row_pN = 3 * n - 1
    A[row_pN, :] = 0.0
    B[row_pN, :] = 0.0
    r_end = r[-1]
    ag_end = ell / (r_end * (1.0 + r_end * r_end))
    c_rob = r_end * ag_end + ell + 1.0
    rob_vec = r_end * Dr[-1, :]
    rob_vec[-1] += c_rob
    alpha_bc = (2.0 - gamma) * (ell - 2.0) + 2.0
    A[row_pN, 2 * n:3 * n] = -alpha_bc * rob_vec
    A[row_pN, n - 1] = -(2.0 - gamma) * (r_end ** 2) * R[-1]
    B[row_pN, 2 * n:3 * n] = rob_vec

    return A, B, r, Dr, xi, bg


def solve_pencil(A, B):
    """Solve generalized eigenvalue problem A x = lambda B x cleanly."""
    vals, vl, vr = eig(A, B, left=True, right=True)
    # Filter finite eigenvalues
    finite = np.isfinite(vals) & (np.abs(vals) < 1e4)
    vals = vals[finite]
    vl = vl[:, finite]
    vr = vr[:, finite]
    return vals, vl, vr


def cheb_tail_ratio(vec, N):
    """Compute Chebyshev expansion coefficients via DCT-I and return max(|c_{N-4..N}|)/max(|c|)."""
    # vec is on ascending xi = -cos(pi*j/N); reverse to standard cos(pi*j/N)
    v = vec[::-1]
    # Discrete cosine transform via FFT of symmetric extension of length 2N
    ext = np.concatenate([v, v[-2:0:-1]])
    coeffs = np.real(np.fft.fft(ext)[:N + 1]) / N
    coeffs[0] *= 0.5
    coeffs[N] *= 0.5
    absc = np.abs(coeffs)
    peak = np.max(absc) + 1e-300
    tail = np.max(absc[max(0, N - 5):])
    return float(tail / peak), [float(x) for x in absc]


def eigen_condition_number(vl_j, vr_j, A, B, lam):
    """Standard generalized eigenvalue condition number kappa(lam) = ||vl||*||vr|| / |vl^H B vr| (normalized)."""
    nrm_l = np.linalg.norm(vl_j)
    nrm_r = np.linalg.norm(vr_j)
    denom = abs(np.vdot(vl_j, B @ vr_j))
    res = np.linalg.norm(A @ vr_j - lam * (B @ vr_j)) / (np.linalg.norm(A, 2) * nrm_r + 1e-300)
    kappa = (nrm_l * nrm_r) / (denom + 1e-300)
    return float(kappa), float(res)


def test_rotational_polar_block(prof, ell, N, L=3.0, R_max=150.0):
    """
    Directly discretize the decoupled polar vorticity equation:
      lambda * Omega + w * Omega' + (w' + 2*gamma - 3) * Omega = 0
    factored as Omega(r) = g_{ell+1}(r) * Omega_t(r) where g_{ell+1}(r) = (r/sqrt(1+r^2))^{ell+1}
    to verify our exact closed-form vorticity eigenvalues lambda_pol(ell, j) numerically!
    """
    gamma = prof["gamma"]
    r, Dr, _, _ = build_single_domain_map(N, L=L, R_max=R_max)
    bg = build_background_on_grid(prof, r)
    p = ell + 1
    w = bg["w"]
    wp = bg["wp"]
    w_over_r = bg["w_over_r"]
    inv1r2 = 1.0 / (1.0 + r * r)
    w_ag = w_over_r * p * inv1r2
    # L*Omega_t = -(w*Omega_t' + (w_ag + wp + 2*gamma - 3)*Omega_t) = lambda * Omega_t
    M = -(np.diag(w) @ Dr + np.diag(w_ag + wp + 2.0 * gamma - 3.0))
    # Enforce even parity Omega_t'(0) = 0? Actually M is 1st order with w(0)=0, so r=0 is a singular point
    # and polynomial Chebyshev discretization automatically picks the smooth analytic eigenfunctions!
    vals = np.linalg.eigvals(M)
    vals = vals[np.isfinite(vals)]
    vals = vals[np.argsort(-np.real(vals))]
    return [complex(v) for v in vals[:8]]


def main():
    bg_data = json.loads((OUT_DIR / "lp_backgrounds_exact.json").read_text(encoding="utf-8"))
    profiles = bg_data["profiles"]

    report = {
        "computed_utc": datetime.now(timezone.utc).isoformat(),
        "convention": "s = -ln(-t), r = |x|/(-t)^(2-gamma), delta f ~ exp(lambda*s)*Y_{lm}",
        "check1_gauge_l1": {},
        "check2_barmode_l2_and_l3": {},
        "check3_spectrum_and_cap": {},
    }

    print("=" * 96)
    print("CHECK 1: EXACT l=1 GAUGE MODES (lambda_1^trans = 2 - gamma, lambda_1^boost = 1 - gamma)")
    print("=" * 96)
    for gkey in ["1.00", "1.05", "1.09", "1.15"]:
        prof = profiles[gkey]
        g = prof["gamma"]
        exact_trans = 2.0 - g
        exact_boost = 1.0 - g
        report["check1_gauge_l1"][gkey] = {}
        for N in [32, 48, 64]:
            A, B, r, Dr, xi, bg = assemble_irrotational_pencil(prof, ell=1, N=N, L=3.0, R_max=150.0)
            vals, vl, vr = solve_pencil(A, B)
            # Find closest to exact_trans and exact_boost
            idx_t = int(np.argmin(np.abs(vals - exact_trans)))
            lam_t = vals[idx_t]
            err_t = abs(lam_t - exact_trans)
            idx_b = int(np.argmin(np.abs(vals - exact_boost)))
            lam_b = vals[idx_b]
            err_b = abs(lam_b - exact_boost)
            # Check all modes with Re(lam) > 0.05
            rhp = sorted([v for v in vals if np.real(v) > 0.05], key=lambda z: -np.real(z))
            report["check1_gauge_l1"][gkey][f"N{N}"] = {
                "bg_res_cont": bg["bg_res_cont"],
                "bg_res_mom": bg["bg_res_mom"],
                "dop_sonic_err": bg["dop_sonic_err"],
                "lam_trans": [float(np.real(lam_t)), float(np.imag(lam_t))],
                "err_trans": float(err_t),
                "lam_boost": [float(np.real(lam_b)), float(np.imag(lam_b))],
                "err_boost": float(err_b),
                "rhp_gt_0.05": [[float(np.real(v)), float(np.imag(v))] for v in rhp[:6]],
            }
            print(
                f"gamma={gkey} N={N:2d} | bg_res=({bg['bg_res_cont']:.1e},{bg['bg_res_mom']:.1e}) | "
                f"trans={np.real(lam_t):+.12f} (err={err_t:.2e}) | "
                f"boost={np.real(lam_b):+.8f} (err={err_b:.2e}) | #RHP(>0.05)={len(rhp)}"
            )

    print("\n" + "=" * 96)
    print("CHECK 2: l=2 QUADRUPOLE BAR-MODE INSTABILITY & CROSSING gamma_crit (plus l=3 check)")
    print("=" * 96)
    l2_curve = []
    for gkey in sorted(profiles.keys(), key=float):
        prof = profiles[gkey]
        g = prof["gamma"]
        entry = {"gamma": g, "l2_by_N": {}, "l3_by_N": {}}
        for N in [32, 48, 64]:
            A, B, r, Dr, xi, bg = assemble_irrotational_pencil(prof, ell=2, N=N, L=3.0, R_max=150.0)
            vals, vl, vr = solve_pencil(A, B)
            # Sort by Re(lam) descending, take top 5 with |Im| < 3
            cands = sorted([v for v in vals if abs(np.imag(v)) < 3.0], key=lambda z: -np.real(z))
            top = cands[0]
            # Extract CAP diagnostics at N=64
            cap_diag = {}
            if N == 64:
                idx0 = int(np.argmin(np.abs(vals - top)))
                kappa, eres = eigen_condition_number(vl[:, idx0], vr[:, idx0], A, B, top)
                n = N + 1
                tail_s, _ = cheb_tail_ratio(np.real(vr[:n, idx0]), N)
                tail_c, _ = cheb_tail_ratio(np.real(vr[n:2 * n, idx0]), N)
                tail_p, _ = cheb_tail_ratio(np.real(vr[2 * n:, idx0]), N)
                cap_diag = {
                    "kappa_eig": kappa,
                    "eig_rel_res": eres,
                    "cheb_tail_sigma": tail_s,
                    "cheb_tail_chi": tail_c,
                    "cheb_tail_phi": tail_p,
                }
            entry["l2_by_N"][f"N{N}"] = {
                "top5": [[float(np.real(v)), float(np.imag(v))] for v in cands[:5]],
                **cap_diag,
            }
        # Also check R_max sensitivity at N=64 (R_max=80 vs 150 vs 300) for key gammas
        if gkey in {"1.00", "1.05", "1.09", "1.15"}:
            rmax_check = {}
            for Rm in [80.0, 150.0, 300.0]:
                A, B, *_ = assemble_irrotational_pencil(prof, ell=2, N=64, L=3.0, R_max=Rm)
                vals, _, _ = solve_pencil(A, B)
                cands = sorted([v for v in vals if abs(np.imag(v)) < 3.0], key=lambda z: -np.real(z))
                rmax_check[f"R{int(Rm)}"] = [float(np.real(cands[0])), float(np.imag(cands[0]))]
            entry["l2_Rmax_N64"] = rmax_check

            # Also check l=3 at N=48, 64
            for N in [48, 64]:
                A3, B3, *_ = assemble_irrotational_pencil(prof, ell=3, N=N, L=3.0, R_max=150.0)
                v3, _, _ = solve_pencil(A3, B3)
                c3 = sorted([v for v in v3 if abs(np.imag(v)) < 3.0], key=lambda z: -np.real(z))
                entry["l3_by_N"][f"N{N}"] = [[float(np.real(v)), float(np.imag(v))] for v in c3[:5]]

        l2_32 = entry["l2_by_N"]["N32"]["top5"][0][0]
        l2_48 = entry["l2_by_N"]["N48"]["top5"][0][0]
        l2_64 = entry["l2_by_N"]["N64"]["top5"][0][0]
        l2_64_im = entry["l2_by_N"]["N64"]["top5"][0][1]
        l2_2nd = entry["l2_by_N"]["N64"]["top5"][1]
        diff_48_64 = abs(l2_64 - l2_48)
        diff_32_64 = abs(l2_64 - l2_32)
        l2_curve.append((g, l2_64))
        tail_max = max(
            entry["l2_by_N"]["N64"]["cheb_tail_sigma"],
            entry["l2_by_N"]["N64"]["cheb_tail_chi"],
            entry["l2_by_N"]["N64"]["cheb_tail_phi"],
        )
        print(
            f"gamma={gkey} | l=2 top={l2_64:+.10f}{l2_64_im:+.2e}i | "
            f"|N48-N64|={diff_48_64:.2e} | |N32-N64|={diff_32_64:.2e} | "
            f"2nd=({l2_2nd[0]:+.4f},{l2_2nd[1]:+.4f}i) | tail={tail_max:.2e} | kappa={entry['l2_by_N']['N64']['kappa_eig']:.2e}"
        )
        if "l3_by_N" in entry and entry["l3_by_N"]:
            l3_48 = entry["l3_by_N"]["N48"][0][0]
            l3_64 = entry["l3_by_N"]["N64"][0][0]
            print(f"    -> l=3 top: N48={l3_48:+.8f}, N64={l3_64:+.8f} (|diff|={abs(l3_64-l3_48):.2e}) | R_max check={entry['l2_Rmax_N64']}")
        report["check2_barmode_l2_and_l3"][gkey] = entry

    # Estimate exact crossing gamma_crit via linear/cubic interpolation
    gamma_crit_est = None
    for i in range(len(l2_curve) - 1):
        g0, v0 = l2_curve[i]
        g1, v1 = l2_curve[i + 1]
        if v0 > 0 and v1 <= 0:
            gamma_crit_est = g0 + (g1 - g0) * v0 / (v0 - v1)
            print(f"\n>>> LINEAR INTERPOLATION CROSSING: gamma_crit ~= {gamma_crit_est:.6f} (bracket [{g0:.2f}, {g1:.2f}]) <<<")
            break
    report["gamma_crit_linear_est"] = gamma_crit_est

    print("\n" + "=" * 96)
    print("CHECK 3: FULL RIGHT-HALF-PLANE AUDIT, SONIC FROBENIUS, & ROTATIONAL VORTICITY BLOCK")
    print("=" * 96)
    for gkey in ["1.00", "1.05", "1.09", "1.15"]:
        prof = profiles[gkey]
        g = prof["gamma"]
        # Check rotational polar vorticity eigenvalues numerically vs exact formula!
        rot_l1 = test_rotational_polar_block(prof, ell=1, N=48)
        rot_l2 = test_rotational_polar_block(prof, ell=2, N=48)
        exact_pol_l1 = [3.0 - 2.0 * g - ((4.0 - 3.0 * g) / 3.0) * (3 + 2 * j) for j in range(3)]
        exact_pol_l2 = [3.0 - 2.0 * g - ((4.0 - 3.0 * g) / 3.0) * (4 + 2 * j) for j in range(3)]
        exact_ax_l1 = [1.0 - ((4.0 - 3.0 * g) / 3.0) * (2 + 2 * j) for j in range(3)]
        exact_ax_l2 = [1.0 - ((4.0 - 3.0 * g) / 3.0) * (3 + 2 * j) for j in range(3)]

        # Also check ALL irrotational l=2 modes with Re(lam) > -0.5 across N=48 vs N=64
        A48, B48, *_ = assemble_irrotational_pencil(prof, ell=2, N=48, L=3.0, R_max=150.0)
        A64, B64, *_ = assemble_irrotational_pencil(prof, ell=2, N=64, L=3.0, R_max=150.0)
        v48, _, _ = solve_pencil(A48, B48)
        v64, _, _ = solve_pencil(A64, B64)
        rhp48 = sorted([v for v in v48 if np.real(v) > -0.5 and abs(np.imag(v)) < 5.0], key=lambda z: -np.real(z))
        rhp64 = sorted([v for v in v64 if np.real(v) > -0.5 and abs(np.imag(v)) < 5.0], key=lambda z: -np.real(z))
        # Match modes that converge (<1e-3 shift between N=48 and N=64) vs spurious/drifting modes!
        converged = []
        drifting = []
        for z in rhp64:
            d = float(np.min(np.abs(v48 - z)))
            rec = {"re": float(np.real(z)), "im": float(np.imag(z)), "shift_48_64": d}
            if d < 1e-3:
                converged.append(rec)
            else:
                drifting.append(rec)

        report["check3_spectrum_and_cap"][gkey] = {
            "sonic_ess_H1": prof["lam_ess_H1"],
            "sonic_ess_H2": prof["lam_ess_H2"],
            "sonic_ess_H3": prof["lam_ess_H3"],
            "sonic_ess_H4": prof["lam_ess_H4"],
            "exact_ax_vort_l1": exact_ax_l1,
            "exact_ax_vort_l2": exact_ax_l2,
            "exact_pol_vort_l1": exact_pol_l1,
            "num_pol_vort_l1_top3": [float(np.real(z)) for z in rot_l1[:3]],
            "exact_pol_vort_l2": exact_pol_l2,
            "num_pol_vort_l2_top3": [float(np.real(z)) for z in rot_l2[:3]],
            "irrot_l2_converged_gt_m0.5": converged,
            "irrot_l2_drifting_gt_m0.5": drifting[:10],
        }
        print(f"\ngamma={gkey}:")
        print(f"  Sonic essential-spectrum edge: H1={prof['lam_ess_H1']:+.3f}, H2={prof['lam_ess_H2']:+.3f}, H3={prof['lam_ess_H3']:+.3f}, H4={prof['lam_ess_H4']:+.3f}")
        print(f"  Exact axial vort l=1: {[round(x,4) for x in exact_ax_l1]} | l=2: {[round(x,4) for x in exact_ax_l2]}")
        print(f"  Polar vort l=1: exact={[round(x,4) for x in exact_pol_l1]} vs num={[round(float(np.real(z)),4) for z in rot_l1[:3]]}")
        print(f"  Polar vort l=2: exact={[round(x,4) for x in exact_pol_l2]} vs num={[round(float(np.real(z)),4) for z in rot_l2[:3]]}")
        conv_fmt = [(round(x["re"], 6), round(x["im"], 6), f"{x['shift_48_64']:.1e}") for x in converged]
        print(f"  Irrot l=2 CONVERGED (Re>-0.5, shift<1e-3): {conv_fmt}")
        print(f"  Irrot l=2 DRIFTING/SPURIOUS (Re>-0.5): {len(drifting)} modes; max Re={max([x['re'] for x in drifting], default=-999):+.4f}")

    (OUT_DIR / "step2_spectral_results.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print("\nSaved step2_spectral_results.json")


if __name__ == "__main__":
    main()
