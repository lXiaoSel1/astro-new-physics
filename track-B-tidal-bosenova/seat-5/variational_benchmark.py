"""
Independent First-Principles Reference Benchmark for 3D Gross-Pitaevskii-Poisson (GPP)
Soliton with Attractive Quartic Self-Interaction and External Tidal Potential.

Seat B5 (Independent Re-Computation & Verification), Track B.
Strictly CPU-only, <= 4 threads, < 3 GB RAM.

Canonical Dimensionless Equations (hbar = m = G = 1, kappa_G = 4*pi, gamma = 1):
    i * d_t psi = [ -0.5 * nabla^2 + Phi - gamma * |psi|^2 + V_tid(r, t) ] psi
    nabla^2 Phi = kappa_G * |psi|^2
    M = int |psi|^2 d^3x
    V_tid(x, y, z, t) = 0.5 * Omega(t)^2 * (x^2 + y^2 - 2 z^2)

Energy functional (for Omega = 0):
    E = E_K + E_G + E_I
    E_K = 0.5 * int |nabla psi|^2 d^3x
    E_G = 0.5 * int Phi |psi|^2 d^3x = -(kappa_G / 8*pi) * int |M_enc(r)|^2 / r^2 dr (spherical)
    E_I = -(gamma / 2) * int |psi|^4 d^3x

Conversion to other common normalizations (tilde variables):
    If nabla^2 Phi_tilde = tilde_kappa * |psi_tilde|^2 and quartic term = -tilde_gamma * |psi_tilde|^2 psi_tilde:
        M_canonical = sqrt(kappa_G * gamma / (tilde_kappa * tilde_gamma)) * M_tilde
    Specifically:
      - (kappa_G=4*pi, gamma=1)   -> M_crit^var = pi * sqrt(3/2) ~ 3.847649
      - (kappa_G=4*pi, gamma=4*pi) [Chavanis 2011: a_s = -1] -> M_tilde = M_canonical / sqrt(4*pi)
      - (kappa_G=1, gamma=1)      -> M_tilde = sqrt(4*pi) * M_canonical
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
from scipy.optimize import brentq, minimize_scalar
from scipy.linalg import eig, eigvals


KAPPA_G = 4.0 * np.pi
GAMMA = 1.0
OUT_DIR = Path(__file__).resolve().parent


# =============================================================================
# 1. Exact Spherical Radial Shooting Solver (1D BVP)
# =============================================================================

def shoot_radial_state(phi0, kappa_g=KAPPA_G, gamma=GAMMA, r_min=1e-5, r_max=None,
                       tol_v=1e-11, max_iter=65):
    """
    Find the unique zero-node ground state for central amplitude phi0 > 0 by shooting
    on V0 = Phi(0) - mu.

    State vector y = [phi, dphi/dr, V, dV/dr, M_enc, E_K_int, E_I_int].
    """
    if r_max is None:
        # Adaptive outer radius: scale with characteristic size ~ 1/sqrt(phi0) + 1/phi0^(1/2)
        # In SN limit phi0 ~ M^2, size R ~ 1/M ~ phi0^(-1/2); in Townes limit R ~ phi0^(-1).
        r_max = max(40.0, 35.0 / max(phi0**0.5, 1e-3), 35.0 / max(phi0, 1e-3))
        r_max = min(r_max, 500.0)

    def taylor_ic(r0, v0):
        c2 = (1.0 / 3.0) * (v0 - gamma * phi0**2) * phi0
        d2 = (kappa_g / 6.0) * phi0**2
        c4 = ((v0 - 3.0 * gamma * phi0**2) * c2 + d2 * phi0) / 10.0
        d4 = (kappa_g / 10.0) * phi0 * c2
        r2 = r0 * r0
        r4 = r2 * r2
        phi = phi0 + c2 * r2 + c4 * r4
        dphi = 2.0 * c2 * r0 + 4.0 * c4 * r0 * r2
        v = v0 + d2 * r2 + d4 * r4
        dv = 2.0 * d2 * r0 + 4.0 * d4 * r0 * r2
        m0 = (4.0 * np.pi / 3.0) * phi0**2 * r0**3
        ek0 = (8.0 * np.pi / 5.0) * c2**2 * r0**5
        ei0 = -(2.0 * np.pi / 3.0) * gamma * phi0**4 * r0**3
        eg0 = -(kappa_g / (8.0 * np.pi)) * ((4.0 * np.pi / 3.0) * phi0**2)**2 * (r0**5) / 5.0
        return np.array([phi, dphi, v, dv, m0, ek0, ei0, eg0], dtype=np.float64)

    def rhs(r, y):
        phi, dphi, v, dv, m_enc, _, _, _ = y
        ddphi = -2.0 * dphi / r + 2.0 * (v - gamma * phi * phi) * phi
        ddv = -2.0 * dv / r + kappa_g * phi * phi
        dm = 4.0 * np.pi * r * r * phi * phi
        dek = 2.0 * np.pi * r * r * dphi * dphi
        dei = -2.0 * np.pi * r * r * gamma * (phi**4)
        deg = -(kappa_g / (8.0 * np.pi)) * (m_enc * m_enc) / (r * r)
        return [dphi, ddphi, dv, ddv, dm, dek, dei, deg]

    def ev_zero(r, y):
        return y[0]
    ev_zero.terminal = True
    ev_zero.direction = -1

    def ev_turn(r, y):
        return y[1]
    ev_turn.terminal = True
    ev_turn.direction = 1

    def ev_blowup(r, y):
        return 2.0 * phi0 - y[0]
    ev_blowup.terminal = True
    ev_blowup.direction = -1

    def integrate_trial(v0, dense=False):
        y0 = taylor_ic(r_min, v0)
        if not dense and y0[1] >= 0.0:
            return +1, None
        sol = solve_ivp(
            rhs, (r_min, r_max), y0, method="DOP853",
            events=[ev_zero, ev_turn, ev_blowup], rtol=1e-12, atol=1e-14,
            dense_output=dense, max_step=r_max / 50.0
        )
        if len(sol.t_events[0]) > 0:
            return -1, sol  # crossed zero -> V0 too negative
        if len(sol.t_events[1]) > 0 or len(sol.t_events[2]) > 0:
            return +1, sol  # turned up / blew up -> V0 too high
        # Reached r_max monotonically positive
        return (1 if sol.y[1, -1] > 0 else -1), sol

    # Bracket V0: at v_hi = gamma * phi0^2, c2=0 and c4>0 so solution diverges upward (+1)
    v_hi = gamma * phi0**2

    # Step downward to find v_lo where phi crosses zero
    step = max(0.5, gamma * phi0**2, phi0)
    v_lo = v_hi - step
    for _ in range(40):
        s_lo, _ = integrate_trial(v_lo)
        if s_lo < 0:
            break
        v_hi = v_lo
        v_lo -= step
        step *= 2.0
    else:
        raise RuntimeError(f"Failed to bracket v_lo for phi0={phi0}")

    # Bisection
    best_sol = None
    for _ in range(max_iter):
        v_mid = 0.5 * (v_lo + v_hi)
        if v_hi - v_lo <= tol_v * (1.0 + abs(v_mid)):
            break
        sgn, sol = integrate_trial(v_mid)
        best_sol = sol
        if sgn < 0:
            v_lo = v_mid
        else:
            v_hi = v_mid

    v0_opt = 0.5 * (v_lo + v_hi)
    _, sol = integrate_trial(v0_opt, dense=True)

    # Extract solution up to the clean decay end (minimum of |phi'| or phi before terminal blowup)
    r_arr = sol.t
    phi_arr = sol.y[0]
    if len(sol.t_events[0]) > 0 or len(sol.t_events[1]) > 0:
        # Take index of minimum |phi| (or minimum |dphi|) in the tail
        idx_end = int(np.argmin(np.abs(phi_arr)))
        idx_end = max(idx_end, len(r_arr) - 1)
        # Actually, for turning point event, phi at the turning point is the minimum positive phi!
        # For zero crossing, just before zero crossing is minimum positive phi.
        idx_end = len(r_arr) - 1
    else:
        idx_end = len(r_arr) - 1

    r_end = r_arr[idx_end]
    # Re-evaluate on clean grid for E_G quadrature and diagnostics
    r_grid = np.geomspace(r_min, r_end, 2000)
    y_grid = sol.sol(r_grid)
    phi_g = np.maximum(y_grid[0], 0.0)
    v_g = y_grid[2]
    dv_g = y_grid[3]
    m_enc = y_grid[4]

    M_tot = float(m_enc[-1])
    E_K = float(y_grid[5, -1])
    E_I = float(y_grid[6, -1])
    E_G_inner_ode = float(y_grid[7, -1])

    # Asymptotic chemical potential: V(r) -> -mu - (kappa_g / 4pi) M / r
    mu = float(-(v_g[-1] + r_end * dv_g[-1]))

    # E_G via exact ODE integral + exact outer 1/r^2 tail
    if kappa_g > 0:
        E_G_tail = -(kappa_g / (8.0 * np.pi)) * (M_tot**2 / r_end)
        E_G = E_G_inner_ode + E_G_tail
    else:
        E_G = 0.0

    E_tot = E_K + E_G + E_I

    # Virial & chemical potential consistency checks
    virial_res = abs(2.0 * E_K + E_G + 3.0 * E_I) / max(E_K, 1e-30)
    mu_res = abs(E_K + 2.0 * E_G + 2.0 * E_I - mu * M_tot) / max(E_K, 1e-30)

    # Half-mass and 99%-mass radii
    frac_m = m_enc / M_tot
    R50 = float(np.interp(0.50, frac_m, r_grid))
    R99 = float(np.interp(0.99, frac_m, r_grid))
    R_rms = float(np.sqrt(np.trapezoid(4.0 * np.pi * (r_grid**4) * (phi_g**2), r_grid) / M_tot))

    return {
        "phi0": float(phi0),
        "V0": float(v0_opt),
        "r_end": float(r_end),
        "phi_tail_ratio": float(phi_g[-1] / phi0),
        "M": M_tot,
        "E": E_tot,
        "E_K": E_K,
        "E_G": E_G,
        "E_I": E_I,
        "mu": mu,
        "R50": R50,
        "R99": R99,
        "R_rms": R_rms,
        "virial_rel_res": float(virial_res),
        "mu_rel_res": float(mu_res),
        "r_grid": r_grid,
        "phi_grid": phi_g,
        "V_grid": v_g,
    }


def find_exact_critical_mass():
    """Maximize M(phi0) along the spherical ground-state branch."""
    # Scan log-spaced phi0 from 1e-3 to 1e2
    phi0_scan = np.geomspace(0.01, 50.0, 25)
    branch = []
    for p0 in phi0_scan:
        st = shoot_radial_state(float(p0))
        branch.append({k: v for k, v in st.items() if k not in ("r_grid", "phi_grid", "V_grid")})

    # Find bracket around max M
    ms = [b["M"] for b in branch]
    imax = int(np.argmax(ms))
    lo = phi0_scan[max(0, imax - 2)]
    hi = phi0_scan[min(len(phi0_scan) - 1, imax + 2)]

    res = minimize_scalar(
        lambda logp: -shoot_radial_state(math.exp(logp))["M"],
        bounds=(math.log(lo), math.log(hi)),
        method="bounded",
        options={"xatol": 1e-8}
    )
    crit_state = shoot_radial_state(math.exp(res.x))
    return crit_state, branch


# =============================================================================
# 2. Exact Linearized PDE (BdG) Frequencies via Chebyshev Collocation
# =============================================================================

def cheb_diff_matrix(N):
    """Chebyshev-Gauss-Lobatto nodes x in [-1, 1] and differentiation matrix D."""
    j = np.arange(N + 1)
    x = np.cos(np.pi * j / N)
    c = np.ones(N + 1)
    c[0] = 2.0
    c[-1] = 2.0
    c = c * ((-1.0) ** j)
    X = np.tile(x, (N + 1, 1))
    dX = X.T - X
    D = np.outer(c, 1.0 / c) / (dX + np.eye(N + 1))
    D = D - np.diag(np.sum(D, axis=1))
    return x, D


def solve_bdg_frequencies(state, l_mode, N_cheb=151, kappa_g=KAPPA_G, gamma=GAMMA):
    """
    Compute exact linearized Bogoliubov-de Gennes frequencies for angular momentum l_mode
    around a spherical ground state using Chebyshev spectral collocation on r in [0, R_box].

    Uses even parity on [-R_box, R_box] with odd N_cheb so r=0 is avoided without
    coordinate singularity.
    """
    R_box = min(state["r_end"], max(7.0 * state["R99"], 10.0))
    # Use odd N_cheb so r=0 is avoided; nodes in (-R_box, R_box)
    if N_cheb % 2 == 0:
        N_cheb += 1
    x, D1 = cheb_diff_matrix(N_cheb)
    D2 = D1 @ D1

    # Map x in [-1, 1] -> r in [-R_box, R_box] (note x[0]=1 -> r=+R_box, x[-1]=-1 -> r=-R_box)
    r_full = R_box * x
    D1_r = D1 / R_box
    D2_r = D2 / (R_box**2)

    # Interior positive nodes: x > 0, excluding outer boundary x[0] = 1 (Dirichlet BC f(R_box)=0)
    # x indices 1 .. (N_cheb-1)//2 have r > 0; symmetric negative nodes are N_cheb - idx
    m = (N_cheb - 1) // 2
    idx_pos = np.arange(1, m + 1)
    idx_neg = N_cheb - idx_pos
    r_pos = r_full[idx_pos]

    # Even-parity restriction of D1_r and D2_r to positive interior nodes (exact at r=0!)
    D1_even = D1_r[np.ix_(idx_pos, idx_pos)] + D1_r[np.ix_(idx_pos, idx_neg)]
    D2_even = D2_r[np.ix_(idx_pos, idx_pos)] + D2_r[np.ix_(idx_pos, idx_neg)]

    Lap_l = D2_even + np.diag(2.0 / r_pos) @ D1_even - np.diag(l_mode * (l_mode + 1) / (r_pos**2))

    # Interpolate background phi(r) and V(r) = Phi(r) - mu onto r_pos via CubicSpline
    phi_pos = np.maximum(CubicSpline(state["r_grid"], state["phi_grid"])(r_pos), 0.0)
    V_pos = CubicSpline(state["r_grid"], state["V_grid"])(r_pos)

    # Poisson Green's operator for l_mode: (Lap_l) chi = kappa_g * phi * f_+
    # Note at r = R_box, chi(R_box) ~ 0 (for l=0, multipole potential falls as 1/r, wait:
    # for norm-preserving l=0 perturbation int r^2 phi f_+ dr = 0, monopole outside vanishes -> chi(R_box)=0!
    # For l=2, chi(R_box) ~ 1/R_box^3 ~ 0, or exact Robin BC chi' + (l+1)/R_box * chi = 0).
    # Let's impose exact Robin BC at r=R_box for chi? Actually with R_box >= 8*R99, phi_pos=0 near R_box,
    # and we can just solve with Dirichlet or exact multipole correction; let's check both or include Robin BC!
    # Wait: for Dirichlet on [-R, R], Lap_l^{-1} is immediate:
    if kappa_g > 0:
        G_l = np.linalg.solve(Lap_l, np.diag(kappa_g * phi_pos))
        # For l=0, Dirichlet at R_box shifts chi by a constant C; notice C = -(kappa_g / R_box) * int r^2 phi f_+ dr?
        # No, since int r^2 phi f_+ dr = 0 for all omega != 0 physical modes, the exterior monopole vanishes!
        # Still, adding the exact Robin-to-Dirichlet boundary correction for any nonzero monopole:
        # At r=R_box, if true BC is chi(R_box) = -Q_l / ((2l+1) R_box^{l+1})... wait:
        # Better yet, use exact integral kernel for Poisson radial multipole!
        # chi(r) = -(kappa_g / (2l+1)) * [ r^{-l-1} int_0^r s^{l+2} phi f_+ ds + r^l int_r^infty s^{1-l} phi f_+ ds ]
        # Wait: let's check! On our Chebyshev grid, Lap_l with Robin BC at R_box is ALSO exact if we include boundary node 0!
        pass

    # Let's build exact radial Poisson matrix using Chebyshev WITH boundary node x[0]=R_box included for Poisson!
    # On nodes idx_b = [0, 1, ..., m], even parity at 0:
    idx_b = np.arange(0, m + 1)
    idx_b_neg = N_cheb - idx_b
    D1_b = D1_r[np.ix_(idx_b, idx_b)] + D1_r[np.ix_(idx_b, idx_b_neg)]
    D2_b = D2_r[np.ix_(idx_b, idx_b)] + D2_r[np.ix_(idx_b, idx_b_neg)]
    r_b = r_full[idx_b]  # r_b[0] = R_box, r_b[1:] = r_pos
    Lap_b = np.zeros((m + 1, m + 1))
    Lap_b[1:, :] = D2_b[1:, :] + np.diag(2.0 / r_pos) @ D1_b[1:, :]
    Lap_b[1:, 1:] -= np.diag(l_mode * (l_mode + 1) / (r_pos**2))
    # Exact exterior decay BC at r = R_box: chi'(R_box) + ((l_mode + 1) / R_box) * chi(R_box) = 0
    Lap_b[0, :] = D1_b[0, :]
    Lap_b[0, 0] += (l_mode + 1.0) / R_box

    rhs_p = np.zeros((m + 1, m))
    rhs_p[1:, :] = np.diag(kappa_g * phi_pos)
    chi_full = np.linalg.solve(Lap_b, rhs_p)
    G_l = chi_full[1:, :]  # maps f_+ on r_pos -> chi on r_pos with EXACT asymptotic Robin BC!

    H_l = -0.5 * Lap_l + np.diag(V_pos)
    L_minus = H_l - np.diag(gamma * phi_pos**2)
    L_plus = H_l - np.diag(3.0 * gamma * phi_pos**2) + 2.0 * np.diag(phi_pos) @ G_l

    evals, evecs = eig(L_minus @ L_plus)
    # Filter nearly-real eigenvalues
    mask_real = np.abs(np.imag(evals)) < 1e-6 * (1.0 + np.abs(evals))
    real_idx = np.where(mask_real)[0]
    order = real_idx[np.argsort(np.real(evals[real_idx]))]

    if l_mode == 0:
        # Exclude the U(1)/mass-shift zero mode (lam ~ 1e-9..1e-6 at N_cheb=151, or ov > 0.05)
        w_quad = np.sqrt(np.maximum(1.0 - x[idx_pos] ** 2, 0.0))
        norm_phi = float(np.sum(w_quad * (r_pos**2) * (phi_pos**2)))
        physical_pos = []
        for idx_k in order:
            lam = float(np.real(evals[idx_k]))
            v = np.real(evecs[:, idx_k])
            v /= np.linalg.norm(v) + 1e-30
            ov = abs(float(np.sum(w_quad * (r_pos**2) * phi_pos * v))) / (
                math.sqrt(norm_phi * float(np.sum(w_quad * (r_pos**2) * (v**2)))) + 1e-30
            )
            if abs(lam) < 1e-4 or (abs(lam) < 1e-3 and ov > 0.05):
                continue
            if lam < -1e-4:
                return 0.0, float(math.sqrt(-lam))
            if lam > 1e-4:
                physical_pos.append(lam)
        if not physical_pos:
            return 0.0, 0.0
        return float(math.sqrt(physical_pos[0])), 0.0

    pos_evals = np.real(evals[order])
    pos_evals = pos_evals[pos_evals > 1e-7]
    if len(pos_evals) == 0:
        return 0.0, 0.0
    return float(np.sqrt(pos_evals[0])), 0.0


# =============================================================================
# 3. Anisotropic Gaussian Variational Model (R_perp(t), R_z(t))
# =============================================================================

def eg_f_and_df(xi):
    """
    Gravitational shape factor f(xi) and f'(xi) for xi = R_perp / R_z > 0:
        E_G(R_perp, R_z) = -(kappa_g / 4*pi) * M^2 / (sqrt(2*pi) * R_z) * f(xi)
    where f(xi) = g(x), x = xi^2 - 1, g(x) = int_0^1 du / (1 + x u^2).
    """
    x = xi * xi - 1.0
    if abs(x) <= 1e-5:
        # High-precision Taylor series around x = 0 (error < 1e-26)
        g = 1.0 - x / 3.0 + (x**2) / 5.0 - (x**3) / 7.0 + (x**4) / 9.0 - (x**5) / 11.0
        dg = -1.0 / 3.0 + (2.0 / 5.0) * x - (3.0 / 7.0) * x**2 + (4.0 / 9.0) * x**3 - (5.0 / 11.0) * x**4
    elif x > 0.0:
        sx = math.sqrt(x)
        g = math.atan(sx) / sx
        dg = (1.0 / (1.0 + x) - g) / (2.0 * x)
    else:
        sx = math.sqrt(-x)
        g = math.atanh(sx) / sx
        dg = (1.0 / (1.0 + x) - g) / (2.0 * x)
    return g, 2.0 * xi * dg


def gaussian_critical_mass(kappa_g=KAPPA_G, gamma=GAMMA):
    m_crit = math.pi * math.sqrt(6.0 * math.pi / (kappa_g * gamma))
    r_crit = 3.0 * math.sqrt(2.0 * math.pi) / (4.0 * (kappa_g / (4.0 * math.pi)) * m_crit)
    return m_crit, r_crit


def gaussian_equilibrium_radius(M, kappa_g=KAPPA_G, gamma=GAMMA):
    """Stable equilibrium radius R0 for M < M_crit^var."""
    a = (kappa_g / (4.0 * math.pi)) * M / math.sqrt(2.0 * math.pi)
    b = -1.5
    c = 1.5 * gamma * M / ((2.0 * math.pi) ** 1.5)
    disc = b * b - 4.0 * a * c
    if disc < 0:
        raise ValueError(f"M={M} exceeds Gaussian critical mass!")
    # Larger root is the stable minimum; smaller root is the unstable barrier
    r_stable = (-b + math.sqrt(disc)) / (2.0 * a)
    r_unstable = (-b - math.sqrt(disc)) / (2.0 * a)
    return r_stable, r_unstable


def gaussian_energy(Rp, Rz, vRp, vRz, M, omega_tid_sq=0.0, kappa_g=KAPPA_G, gamma=GAMMA):
    T_eff = M * (0.5 * vRp**2 + 0.25 * vRz**2)
    E_K = M * (0.5 / (Rp**2) + 0.25 / (Rz**2))
    f, _ = eg_f_and_df(Rp / Rz)
    E_G = -(kappa_g / (4.0 * math.pi)) * (M**2) / (math.sqrt(2.0 * math.pi) * Rz) * f
    E_I = -0.5 * gamma * (M**2) / (((2.0 * math.pi) ** 1.5) * (Rp**2) * Rz)
    E_tid = 0.5 * M * omega_tid_sq * (Rp**2 - Rz**2)
    return T_eff + E_K + E_G + E_I + E_tid


def gaussian_forces(Rp, Rz, M, omega_tid_sq=0.0, kappa_g=KAPPA_G, gamma=GAMMA):
    """Return (-dU/dRp, -dU/dRz) and effective accelerations (ddRp, ddRz)."""
    xi = Rp / Rz
    f, df = eg_f_and_df(xi)
    g_pref = (kappa_g / (4.0 * math.pi)) * (M**2) / math.sqrt(2.0 * math.pi)
    i_pref = gamma * (M**2) / ((2.0 * math.pi) ** 1.5)

    dU_dRp = (
        -M / (Rp**3)
        - g_pref * df / (Rz**2)
        + i_pref / ((Rp**3) * Rz)
        + M * omega_tid_sq * Rp
    )
    dU_dRz = (
        -0.5 * M / (Rz**3)
        + g_pref * (f + xi * df) / (Rz**2)
        + 0.5 * i_pref / ((Rp**2) * (Rz**2))
        - M * omega_tid_sq * Rz
    )
    # Since L_eff = 0.5 * M * dRp^2 + 0.25 * M * dRz^2 - U:
    # M * ddRp = -dU/dRp;  0.5 * M * ddRz = -dU/dRz
    ddRp = -dU_dRp / M
    ddRz = -2.0 * dU_dRz / M
    return ddRp, ddRz


def gaussian_linear_frequencies(M, kappa_g=KAPPA_G, gamma=GAMMA):
    """Analytical linear breathing and quadrupole frequencies at equilibrium R0(M)."""
    R0, _ = gaussian_equilibrium_radius(M, kappa_g, gamma)
    gk = kappa_g / (4.0 * math.pi)
    w_br_sq = (1.0 / (R0**4)) * ((4.0 * gk * M * R0) / (3.0 * math.sqrt(2.0 * math.pi)) - 1.0)
    w_qd_sq = (2.0 / (R0**4)) + (8.0 * gk * M) / (15.0 * math.sqrt(2.0 * math.pi) * (R0**3))
    return math.sqrt(max(w_br_sq, 0.0)), math.sqrt(max(w_qd_sq, 0.0)), R0


def verify_static_conservation(M_ratio=0.80):
    """Verify energy conservation < 1e-10 and Hessian/FFT frequency match for Omega = 0."""
    m_crit, _ = gaussian_critical_mass()
    M = M_ratio * m_crit
    w_br_ana, w_qd_ana, R0 = gaussian_linear_frequencies(M)

    # 1. Verify analytical forces against finite differences of U_eff
    eps = 1e-6
    Rp_t, Rz_t = 1.05 * R0, 0.93 * R0
    dU_Rp_fd = (gaussian_energy(Rp_t + eps, Rz_t, 0, 0, M) - gaussian_energy(Rp_t - eps, Rz_t, 0, 0, M)) / (2 * eps)
    dU_Rz_fd = (gaussian_energy(Rp_t, Rz_t + eps, 0, 0, M) - gaussian_energy(Rp_t, Rz_t - eps, 0, 0, M)) / (2 * eps)
    ddRp, ddRz = gaussian_forces(Rp_t, Rz_t, M)
    force_err = max(abs(-M * ddRp - dU_Rp_fd), abs(-0.5 * M * ddRz - dU_Rz_fd))

    # 2. Integrate large-amplitude breathing + quadrupole perturbation for t in [0, 500]
    y0 = [1.05 * R0, 0.92 * R0, 0.0, 0.0]
    def rhs(t, y):
        a1, a2 = gaussian_forces(y[0], y[1], M, 0.0)
        return [y[2], y[3], a1, a2]

    t_eval = np.linspace(0.0, 500.0, 5001)
    sol = solve_ivp(rhs, (0.0, 500.0), y0, method="DOP853", t_eval=t_eval, rtol=1e-13, atol=1e-14)
    E_series = np.array([
        gaussian_energy(sol.y[0, i], sol.y[1, i], sol.y[2, i], sol.y[3, i], M, 0.0)
        for i in range(len(sol.t))
    ])
    E0 = E_series[0]
    max_rel_E_drift = float(np.max(np.abs((E_series - E0) / E0)))

    # 3. Verify linear frequencies by small-amplitude ODE + FFT
    # Pure breathing IC: dRp = dRz = 1e-4 * R0
    def measure_fft_freq(dRp0, dRz0, T_tot=400.0):
        n_pts = 16384
        t_grid = np.linspace(0.0, T_tot, n_pts, endpoint=False)
        s = solve_ivp(rhs, (0.0, T_tot), [R0 + dRp0, R0 + dRz0, 0.0, 0.0],
                      method="DOP853", t_eval=t_grid, rtol=1e-13, atol=1e-14)
        sig = (s.y[0] - R0) if abs(dRp0 - dRz0) < 1e-12 else (s.y[1] - s.y[0])
        sig = sig - np.mean(sig)
        win = np.hanning(len(sig))
        spec = np.abs(np.fft.rfft(sig * win))
        freqs = 2.0 * np.pi * np.fft.rfftfreq(len(sig), d=T_tot / n_pts)
        ipk = int(np.argmax(spec[1:]) + 1)
        # Parabolic interpolation on log-spectrum around peak
        if 1 < ipk < len(spec) - 1:
            alpha = math.log(max(spec[ipk - 1], 1e-30))
            beta = math.log(max(spec[ipk], 1e-30))
            gamma_p = math.log(max(spec[ipk + 1], 1e-30))
            delta = 0.5 * (alpha - gamma_p) / (alpha - 2 * beta + gamma_p)
            f_peak = freqs[ipk] + delta * (freqs[1] - freqs[0])
        else:
            f_peak = freqs[ipk]
        return float(f_peak)

    w_br_ode = measure_fft_freq(1e-4 * R0, 1e-4 * R0)
    w_qd_ode = measure_fft_freq(-0.5e-4 * R0, 1e-4 * R0)

    return {
        "M_ratio": M_ratio,
        "R0": R0,
        "E0": float(E0),
        "force_gradient_error": float(force_err),
        "max_rel_energy_drift_T500": max_rel_E_drift,
        "w_breathe_analytic": w_br_ana,
        "w_breathe_ODE_FFT": w_br_ode,
        "w_breathe_rel_diff": abs(w_br_ana - w_br_ode) / w_br_ana,
        "w_quad_analytic": w_qd_ana,
        "w_quad_ODE_FFT": w_qd_ode,
        "w_quad_rel_diff": abs(w_qd_ana - w_qd_ode) / w_qd_ana,
    }


def static_roche_limit(M_ratio, kappa_g=KAPPA_G, gamma=GAMMA):
    """
    Find the maximum static tidal strength Omega_static^2 where an equilibrium (Rp, Rz) exists.
    For Omega > 0, tidal potential stretches z and compresses perp, eventually causing
    saddle-node loss of equilibrium (collapse or tidal disruption).
    """
    m_crit, _ = gaussian_critical_mass(kappa_g, gamma)
    M = M_ratio * m_crit
    _, _, R0 = gaussian_linear_frequencies(M, kappa_g, gamma)

    # Adiabatically ramp Omega^2 very slowly or use continuation / root finding
    # Quick diagnostic via slow adiabatic ramp of Omega^2(t)
    def find_critical_static_omega():
        # Bisection: integrate fixed static Omega^2 starting from (R0, R0) with tiny damping
        # to settle to deformed equilibrium; if it collapses (min R < 0.05 R0) or disrupts (max R > 15 R0), unstable!
        def test_omega(om):
            om2 = om * om
            def rhs_damp(t, y):
                a1, a2 = gaussian_forces(y[0], y[1], M, om2, kappa_g, gamma)
                return [y[2], y[3], a1 - 0.5 * y[2], a2 - 0.5 * y[3]]
            def ev_col(t, y):
                return min(y[0], y[1]) - 0.05 * R0
            ev_col.terminal = True
            ev_col.direction = -1
            def ev_dis(t, y):
                return 10.0 * R0 - max(y[0], y[1])
            ev_dis.terminal = True
            ev_dis.direction = -1
            sol = solve_ivp(rhs_damp, (0.0, 100.0), [R0, R0, 0.0, 0.0],
                            method="RK45", events=[ev_col, ev_dis], rtol=1e-6, atol=1e-8)
            if len(sol.t_events[0]) > 0:
                return "collapse"
            if len(sol.t_events[1]) > 0:
                return "disrupt"
            return "bound"

        lo, hi = 0.0, 2.0 / (R0**2)
        while test_omega(hi) == "bound":
            hi *= 2.0
            if hi > 100.0 / (R0**2):
                break
        outcome_hi = test_omega(hi)
        for _ in range(22):
            mid = 0.5 * (lo + hi)
            res = test_omega(mid)
            if res == "bound":
                lo = mid
            else:
                hi = mid
                outcome_hi = res
        return float(0.5 * (lo + hi)), outcome_hi

    om_c, outcome = find_critical_static_omega()
    return om_c, om_c * (R0**2), outcome


def scan_parametric_resonance(M_ratios=(0.75, 0.85, 0.90, 0.95)):
    """
    Scan periodic tidal forcing Omega^2(t) = Omega_0^2 * 0.5 * (1 - cos(w_d * t))
    (strictly non-negative, zero at t=0 so starts cleanly at equilibrium)
    across drive frequency w_d / w_breathe and tidal amplitude Omega_0 / (1/R0^2).
    """
    m_crit, _ = gaussian_critical_mass()
    summary = []
    for mr in M_ratios:
        M = mr * m_crit
        w_br, w_qd, R0 = gaussian_linear_frequencies(M)
        om_unit = 1.0 / (R0 * R0)
        om_roche, _, roche_mode = static_roche_limit(mr)

        # Scan drive frequencies around 2*w_br, w_br, w_qd, 2*w_qd, and subharmonics
        w_ratios = np.linspace(0.4, 3.6, 25)  # w_d / w_br
        amp_fracs = [0.15, 0.30, 0.50, 0.70, 0.90]  # Omega_0 / om_roche

        collapse_windows = []
        disrupt_windows = []
        max_compression_overall = 1.0
        best_collapse = None

        for af in amp_fracs:
            om0 = af * om_roche
            for wr in w_ratios:
                w_d = wr * w_br
                T_max = min(max(150.0, 15.0 * (2.0 * np.pi / max(w_br, 1e-3))), 350.0)

                def rhs(t, y):
                    om2 = (om0 * om0) * 0.5 * (1.0 - math.cos(w_d * t))
                    a1, a2 = gaussian_forces(y[0], y[1], M, om2)
                    return [y[2], y[3], a1, a2]

                def ev_col(t, y):
                    return min(y[0], y[1]) - 0.10 * R0
                ev_col.terminal = True
                ev_col.direction = -1

                def ev_dis(t, y):
                    return 6.0 * R0 - max(y[0], y[1])
                ev_dis.terminal = True
                ev_dis.direction = -1

                sol = solve_ivp(rhs, (0.0, T_max), [R0, R0, 0.0, 0.0],
                                method="RK45", events=[ev_col, ev_dis],
                                rtol=1e-6, atol=1e-8, max_step=0.5 * (2.0 * np.pi / max(w_d, w_qd)))

                rmin = float(min(np.min(sol.y[0]), np.min(sol.y[1])) / R0)
                rmax = float(max(np.max(sol.y[0]), np.max(sol.y[1])) / R0)
                if rmin < max_compression_overall:
                    max_compression_overall = rmin

                if len(sol.t_events[0]) > 0:
                    entry = {
                        "amp_frac_roche": float(af),
                        "omega0": float(om0),
                        "w_d_over_w_br": float(wr),
                        "w_d_over_w_qd": float(w_d / w_qd),
                        "t_collapse": float(sol.t_events[0][0]),
                    }
                    collapse_windows.append(entry)
                    if best_collapse is None or af < best_collapse["amp_frac_roche"]:
                        best_collapse = entry
                elif len(sol.t_events[1]) > 0:
                    disrupt_windows.append({
                        "amp_frac_roche": float(af),
                        "w_d_over_w_br": float(wr),
                        "w_d_over_w_qd": float(w_d / w_qd),
                        "t_disrupt": float(sol.t_events[1][0]),
                    })

        summary.append({
            "M_ratio": mr,
            "M": M,
            "R0": R0,
            "w_breathe": w_br,
            "w_quad": w_qd,
            "w_quad_over_w_breathe": w_qd / w_br,
            "static_roche_omega": om_roche,
            "static_roche_dimless": om_roche / om_unit,
            "static_roche_mode": roche_mode,
            "n_collapse_hits": len(collapse_windows),
            "n_disrupt_hits": len(disrupt_windows),
            "min_R_over_R0": max_compression_overall,
            "lowest_amp_collapse": best_collapse,
            "collapse_sample": collapse_windows[:8],
            "disrupt_sample": disrupt_windows[:5],
        })
    return summary


# =============================================================================
# 4. Main Benchmark Execution
# =============================================================================

def main():
    t0 = time.time()
    print("=== Seat B5: Independent First-Principles GPP Variational & Shooting Benchmark ===")

    # A. Boundary Test 1: Pure Schrodinger-Newton Limit (gamma = 0)
    print("\n[1/5] Boundary Test: Pure Schrodinger-Newton Limit (gamma=0)...")
    sn_st = shoot_radial_state(phi0=0.1, kappa_g=KAPPA_G, gamma=0.0)
    # Classic universal SN invariants in (hbar=m=G=1, kappa=4pi):
    # E / M^3 = -0.05425..., mu / M^2 = -0.16276... (since E = mu*M/3 in SN!), 2*E_K + E_G = 0
    sn_E_M3 = sn_st["E"] / (sn_st["M"] ** 3)
    sn_mu_M2 = sn_st["mu"] / (sn_st["M"] ** 2)
    print(f"  SN M={sn_st['M']:.8f}, E/M^3={sn_E_M3:.10f}, mu/M^2={sn_mu_M2:.10f}, "
          f"virial_res={sn_st['virial_rel_res']:.2e}, mu_res={sn_st['mu_rel_res']:.2e}")

    # B. Boundary Test 2: Pure Quartic Townes Limit (kappa_G = 0)
    print("\n[2/5] Boundary Test: Pure Attractive Quartic Limit (kappa_G=0)...")
    tw_st = shoot_radial_state(phi0=1.0, kappa_g=0.0, gamma=1.0)
    print(f"  Townes M={tw_st['M']:.8f}, E={tw_st['E']:.8f} (>0), mu={tw_st['mu']:.8f}, "
          f"virial_res={tw_st['virial_rel_res']:.2e}, mu_res={tw_st['mu_rel_res']:.2e}")

    # C. Exact Critical Mass via 1D Radial Shooting vs Gaussian Variational
    print("\n[3/5] Computing Exact Shooting Ground State M_crit^exact & Branch...")
    m_crit_var, r_crit_var = gaussian_critical_mass()
    e_crit_var = gaussian_energy(r_crit_var, r_crit_var, 0, 0, m_crit_var)
    crit_exact, branch = find_exact_critical_mass()
    m_crit_exact = crit_exact["M"]
    print(f"  Gaussian Variational: M_crit^var   = {m_crit_var:.10f}, R_crit^var = {r_crit_var:.10f}, E_crit^var = {e_crit_var:.10f}")
    print(f"  1D Radial Shooting:   M_crit^exact = {m_crit_exact:.10f} (at phi0={crit_exact['phi0']:.8f}), "
          f"R99={crit_exact['R99']:.8f}, E={crit_exact['E']:.10f}, mu={crit_exact['mu']:.10f}")
    print(f"  Ratio M_crit^exact / M_crit^var = {m_crit_exact / m_crit_var:.10f}")
    print(f"  Shooting Virial residual = {crit_exact['virial_rel_res']:.2e}, mu residual = {crit_exact['mu_rel_res']:.2e}")
    # Chavanis conversion check: in (kappa=4pi, gamma=4pi) M_chavanis = M / sqrt(4*pi)
    print(f"  Chavanis (a_s=-1, gamma=4*pi) units: M_crit^var = {m_crit_var/math.sqrt(4*math.pi):.8f}, "
          f"M_crit^exact = {m_crit_exact/math.sqrt(4*math.pi):.8f}")

    # D. Linear Breathing & Quadrupole Frequencies (Both Variational AND Exact BdG PDE)
    print("\n[4/5] Computing Linear Breathing & Quadrupole Frequencies (Variational + Exact BdG)...")
    freq_table = []
    ratios_target = [0.20, 0.40, 0.50, 0.60, 0.70, 0.80, 0.85, 0.90, 0.95, 0.98, 0.995]
    # Build interpolator on stable shooting branch (phi0 <= crit_exact['phi0'])
    stable_phi0s = np.geomspace(5e-3, crit_exact["phi0"] * 0.9995, 22)
    stable_states = [shoot_radial_state(float(p0)) for p0 in stable_phi0s]
    stable_Ms = np.array([s["M"] for s in stable_states])

    for mr in ratios_target:
        # Variational
        M_v = mr * m_crit_var
        w_br_v, w_qd_v, R0_v = gaussian_linear_frequencies(M_v)
        # Exact shooting state matching M_exact = mr * m_crit_exact
        M_e_target = mr * m_crit_exact
        # Brentq on phi0 in [1e-3, crit_phi0]
        idx_hi = int(np.searchsorted(stable_Ms, M_e_target))
        p_lo = stable_phi0s[max(0, idx_hi - 1)]
        p_hi = stable_phi0s[min(len(stable_phi0s) - 1, idx_hi)]
        p0_match = brentq(lambda p: shoot_radial_state(p)["M"] - M_e_target, p_lo, p_hi, xtol=1e-7)
        st_e = shoot_radial_state(p0_match)
        w_br_pde, growth_pde = solve_bdg_frequencies(st_e, l_mode=0, N_cheb=151)
        w_qd_pde, _ = solve_bdg_frequencies(st_e, l_mode=2, N_cheb=151)

        row = {
            "M_over_M_crit": mr,
            "var_M": M_v,
            "var_R0": R0_v,
            "var_w_breathe": w_br_v,
            "var_w_quad": w_qd_v,
            "var_ratio_quad_breathe": w_qd_v / w_br_v if w_br_v > 0 else None,
            "exact_M": st_e["M"],
            "exact_phi0": st_e["phi0"],
            "exact_E": st_e["E"],
            "exact_mu": st_e["mu"],
            "exact_R50": st_e["R50"],
            "exact_R99": st_e["R99"],
            "exact_R_rms": st_e["R_rms"],
            "exact_w_breathe_BdG": w_br_pde,
            "exact_w_quad_BdG": w_qd_pde,
            "exact_ratio_quad_breathe": w_qd_pde / w_br_pde if w_br_pde > 0 else None,
            "virial_res": st_e["virial_rel_res"],
        }
        freq_table.append(row)
        print(f"  M/Mc={mr:5.3f} | Var: w_br={w_br_v:7.4f}, w_qd={w_qd_v:7.4f} | "
              f"Exact BdG: w_br={w_br_pde:7.4f}, w_qd={w_qd_pde:7.4f}, R99={st_e['R99']:6.3f}, vir={st_e['virial_rel_res']:.1e}")

    # E. Energy Conservation & Parametric Resonance Windows
    print("\n[5/5] Verifying Energy Conservation (<1e-10) & Parametric Resonance Windows...")
    cons_check = verify_static_conservation(M_ratio=0.80)
    print(f"  Energy drift (T=500, Omega=0): {cons_check['max_rel_energy_drift_T500']:.3e}")
    print(f"  Force grad error:              {cons_check['force_gradient_error']:.3e}")
    print(f"  w_br analytic vs ODE FFT rel:  {cons_check['w_breathe_rel_diff']:.3e}")
    print(f"  w_qd analytic vs ODE FFT rel:  {cons_check['w_quad_rel_diff']:.3e}")

    res_scan = scan_parametric_resonance(M_ratios=(0.70, 0.80, 0.90, 0.95, 0.98))
    for item in res_scan:
        print(f"  Resonance M/Mc={item['M_ratio']:.2f}: Roche Om={item['static_roche_omega']:.4f} ({item['static_roche_mode']}), "
              f"collapse_hits={item['n_collapse_hits']}, disrupt_hits={item['n_disrupt_hits']}, "
              f"min(R/R0)={item['min_R_over_R0']:.3f}, lowest_amp_collapse={item['lowest_amp_collapse']}")

    out = {
        "conventions": {
            "PDE": "i d_t psi = (-0.5 nabla^2 + Phi - gamma |psi|^2 + V_tid) psi",
            "Poisson": "nabla^2 Phi = kappa_G |psi|^2",
            "kappa_G": KAPPA_G,
            "gamma": GAMMA,
            "V_tid": "0.5 * Omega(t)^2 * (x^2 + y^2 - 2 z^2)",
        },
        "boundary_tests": {
            "schrodinger_newton_limit": {k: v for k, v in sn_st.items() if k not in ("r_grid", "phi_grid", "V_grid")} | {
                "E_over_M3": sn_E_M3, "mu_over_M2": sn_mu_M2
            },
            "townes_quartic_limit": {k: v for k, v in tw_st.items() if k not in ("r_grid", "phi_grid", "V_grid")},
        },
        "critical_mass": {
            "M_crit_var": m_crit_var,
            "R_crit_var": r_crit_var,
            "E_crit_var": e_crit_var,
            "M_crit_exact": m_crit_exact,
            "M_crit_exact_over_var": m_crit_exact / m_crit_var,
            "crit_exact_state": {k: v for k, v in crit_exact.items() if k not in ("r_grid", "phi_grid", "V_grid")},
            "chavanis_gamma4pi_M_crit_var": m_crit_var / math.sqrt(4.0 * math.pi),
            "chavanis_gamma4pi_M_crit_exact": m_crit_exact / math.sqrt(4.0 * math.pi),
        },
        "frequency_table": freq_table,
        "conservation_and_ode_check": cons_check,
        "parametric_resonance_scan": res_scan,
        "shooting_branch_scan": branch,
        "elapsed_seconds": time.time() - t0,
    }

    out_path = OUT_DIR / "variational_benchmark.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved benchmark JSON to {out_path} in {out['elapsed_seconds']:.2f}s.")


if __name__ == "__main__":
    main()
