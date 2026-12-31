import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import numpy as np

# Quadrature for exact relativistic plasma integrals
_GL_X, _GL_W = np.polynomial.legendre.leggauss(96)
_TH = 0.25 * np.pi * (_GL_X + 1.0)
_WT = 0.25 * np.pi * _GL_W
_SIN2 = np.sin(_TH) ** 2

def K_avg(eta):
    eta = np.asarray(eta, dtype=float)
    s = np.sqrt(1.0 + (eta[..., None] ** 2) * _SIN2)
    return (2.0 / np.pi) * np.sum(s * _WT, axis=-1)

def v1_func(eta):
    eta = np.asarray(eta, dtype=float)
    return (4.0 / np.pi) * np.sum((eta[..., None] * _SIN2) / np.sqrt(1.0 + (eta[..., None] ** 2) * _SIN2) * _WT, axis=-1)

def v_harm(eta, n):
    """Exact n-th odd Fourier harmonic amplitude of v_z(th) = eta sin(th) / sqrt(1 + eta^2 sin^2 th)."""
    eta = np.asarray(eta, dtype=float)
    num = eta[..., None] * np.sin(_TH) * np.sin(n * _TH)
    den = np.sqrt(1.0 + (eta[..., None] ** 2) * _SIN2)
    return (4.0 / np.pi) * np.sum((num / den) * _WT, axis=-1)

def dv1_deta(eta):
    eta = np.asarray(eta, dtype=float)
    return (4.0 / np.pi) * np.sum((_SIN2 / (1.0 + (eta[..., None] ** 2) * _SIN2) ** 1.5) * _WT, axis=-1)

def bisect(f, a, b, tol=1e-11, maxiter=80):
    fa, fb = f(a), f(b)
    for _ in range(maxiter):
        m = 0.5 * (a + b)
        fm = f(m)
        if abs(fm) < tol or 0.5 * (b - a) < tol:
            return m
        if fa * fm <= 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return 0.5 * (a + b)

def solve_L_tilde_eff(D_arr, alpha, branch="auto"):
    """Compute exact L_tilde_eff(D; alpha) = (1/4) eta^2 - alpha*(K(eta)-1) - (1/2) D*eta
    at stationary point eta - alpha*v1(eta) = D.
    """
    D_arr = np.atleast_1d(np.asarray(D_arr, dtype=float))
    out = np.zeros_like(D_arr)
    etas = np.zeros_like(D_arr)
    if alpha > 1.0:
        hi = 1.0
        while 1.0 - alpha * dv1_deta(hi) < 0.0:
            hi *= 2.0
        eta_f = bisect(lambda x: 1.0 - alpha * dv1_deta(x), 0.0, hi)
        D_c = alpha * v1_func(eta_f) - eta_f
    else:
        eta_f, D_c = 0.0, 0.0

    for i, D in enumerate(D_arr):
        if D == 0.0:
            eta = 0.0
        elif alpha < 1.0:
            eta = bisect(lambda x: x - alpha * v1_func(x) - D, 0.0, D + 2.0 * alpha + 1.0)
        else:
            if (branch == "screened" or branch == "auto") and D < D_c:
                eta = bisect(lambda x: x - alpha * v1_func(x) - D, -eta_f, 0.0)
            else:
                eta = bisect(lambda x: x - alpha * v1_func(x) - D, 0.0, D + 2.0 * alpha + 1.0)
        etas[i] = eta
        out[i] = 0.25 * eta**2 - alpha * (K_avg(eta) - 1.0) - 0.5 * D * eta
    return out, etas, D_c

# =============================================================================
# CHECK 1: Exact Non-Perturbative Variational Energy Landscape E(R) for
#          Magneto-Plasmonic Feshbach Collapse of a Sub-Critical Axion Star!
# =============================================================================
print("=== CHECK 1: Exact Non-Perturbative E(R) for Sub-Critical Axion Star in Magnetized Plasma ===")
# Let's work in clean natural units normalized to the vacuum critical star!
# Recall Gaussian ansatz: a(r) = a_0(R) * exp(-r^2 / (2 R^2)), where
#   M = (1/2) m_a^2 a_0^2 * pi^(3/2) R^3  =>  a_0(R) = sqrt(2 M / (pi^(3/2) m_a^2 R^3))
# Vacuum energy (divided by E_unit = M_crit * (f_a / M_Pl)^2 ... let's just keep exact GeV units!):
M_Pl = 1.22089e19
m_e = 0.51099895e-3
alpha_em = 1.0 / 137.035999
e_HL = np.sqrt(4.0 * np.pi * alpha_em)
G_to_GeV2 = (m_e ** 2 / e_HL) / 4.414005e13
GeV_inv_to_m = 1.9732698e-16
GeV_inv_to_s = 6.5821196e-25
GeV_to_erg = 1.6021766e-3

A_coeff = 0.75
B_coeff = 1.0 / np.sqrt(2.0 * np.pi)
C_coeff = 1.0 / (16.0 * (2.0 * np.pi) ** 1.5)
M_crit_pref = A_coeff / np.sqrt(3.0 * B_coeff * C_coeff)
R_crit_pref = np.sqrt(3.0 * C_coeff / B_coeff)

# Radial quadrature grid for integrating H_pl(a(r)) over Gaussian star:
# int_0^inf 4*pi*r^2 dr H_pl(a_0 exp(-r^2/(2R^2))) = 4*pi*R^3 int_0^inf u^2 du H_pl(a_0 exp(-u^2/2))
u_grid = np.linspace(0.0, 5.0, 200)
du = u_grid[1] - u_grid[0]
w_rad = 4.0 * np.pi * (u_grid ** 2) * du
gauss_env = np.exp(-0.5 * u_grid ** 2)

def compute_E_of_R(R_ratio_arr, m_a_ueV, f_a_GeV, C_agamma, xi, B_G, alpha, subtract_mass_shift=True):
    """Compute E_vac(R) and E_tot(R) = E_vac(R) + E_pl_nonlin(R) as function of R / R_crit."""
    m_a = m_a_ueV * 1e-15
    g_ag = (alpha_em / (2.0 * np.pi * f_a_GeV)) * C_agamma
    B0 = B_G * G_to_GeV2
    M_crit = M_crit_pref * M_Pl * f_a_GeV / m_a
    R_crit = R_crit_pref * M_Pl / (m_a * f_a_GeV)
    M_star = xi * M_crit

    # Scale of E_pl: H_pl(r) = - (m_a^2 m_e^2 / e_HL^2) * L_tilde_eff(D(r); alpha)
    # Note: the LINEAR term in L_tilde_eff is -D^2 / (4*(1-alpha)), which is proportional to a(r)^2
    # -> integrates to a CONSTANT rest-mass shift (independent of R for uniform B_0, alpha)!
    # We subtract that constant so E_pl_nonlin(R) -> 0 as R -> infinity!
    pref_u = (m_a**2 * m_e**2) / (e_HL**2)

    E_vac = np.zeros_like(R_ratio_arr)
    E_pl = np.zeros_like(R_ratio_arr)
    D_cent = np.zeros_like(R_ratio_arr)

    for idx, rr in enumerate(R_ratio_arr):
        R = rr * R_crit
        # Vacuum E(R)
        E_k = A_coeff * M_star / (m_a**2 * R**2)
        E_g = -B_coeff * M_star**2 / (M_Pl**2 * R)
        E_s = -C_coeff * M_star**2 / (m_a**2 * f_a_GeV**2 * R**3)
        E_vac[idx] = E_k + E_g + E_s

        # Central a_0(R) and D_0(R)
        a0 = np.sqrt(2.0 * M_star / (np.pi**1.5 * m_a**2 * R**3))
        D0 = (e_HL * B0 / (m_e * m_a)) * (g_ag * a0)
        D_cent[idx] = D0

        D_r = D0 * gauss_env
        L_eff, _, _ = solve_L_tilde_eff(D_r, alpha, branch="auto")
        if subtract_mass_shift:
            L_lin = -(D_r**2) / (4.0 * (1.0 - alpha))
            H_nonlin = -pref_u * (L_eff - L_lin)
        else:
            H_nonlin = -pref_u * L_eff
        E_pl[idx] = (R**3) * np.sum(w_rad * H_nonlin)

    return E_vac, E_pl, D_cent, R_crit

# Test a sub-critical standard KSVZ QCD axion star (xi = 0.25) near resonance (alpha = 0.95 and alpha = 1.05)!
R_grid = np.geomspace(0.05, 20.0, 60)
for alpha_val, B_val, xi_val in [
    (0.90, 5e11, 0.20),
    (0.95, 5e11, 0.20),
    (0.98, 5e11, 0.20),
    (1.05, 5e11, 0.20),
    (1.20, 2e12, 0.30),
]:
    Ev, Ep, Dc, Rc = compute_E_of_R(R_grid, 2.5, 2.3e12, 1.92, xi_val, B_val, alpha_val)
    Et = Ev + Ep
    # Normalize energies to |min(E_vac on dilute branch)|
    mask_dil = R_grid > 1.5
    E_scale = abs(np.min(Ev[mask_dil]))
    # Check if Et has a local minimum on dilute branch (R > 1.5) or collapses!
    i_min_vac = np.argmin(Ev[mask_dil])
    R_min_vac = R_grid[mask_dil][i_min_vac]
    # Check local minima in Et over entire grid
    minima = []
    for k in range(1, len(Et) - 1):
        if Et[k] < Et[k-1] and Et[k] < Et[k+1]:
            minima.append((R_grid[k], Et[k]/E_scale, Dc[k]))
    maxima = []
    for k in range(1, len(Et) - 1):
        if Et[k] > Et[k-1] and Et[k] > Et[k+1]:
            maxima.append((R_grid[k], Et[k]/E_scale, Dc[k]))
    print(f"\nQCD KSVZ xi={xi_val}, B={B_val:.1e} G, alpha={alpha_val:.2f}:")
    print(f"  Vacuum dilute min at R/R_crit = {R_min_vac:.2f} (D_cent={Dc[mask_dil][i_min_vac]:.3e}), E_scale={E_scale*GeV_to_erg:.2e} erg")
    print(f"  Total E(R) local MINIMA  (R/Rc, E/E_sc, D_0): {[(round(a,2), round(b,2), round(c,3)) for a,b,c in minima]}")
    print(f"  Total E(R) local MAXIMA  (R/Rc, E/E_sc, D_0): {[(round(a,2), round(b,2), round(c,3)) for a,b,c in maxima]}")
    print(f"  E_pl / E_scale at R=1.0*Rc: {Ep[np.argmin(np.abs(R_grid-1.0))]/E_scale:.3e}, at R=0.3*Rc: {Ep[np.argmin(np.abs(R_grid-0.3))]/E_scale:.3e}")

# =============================================================================
# CHECK 2: Odd-Harmonic Spectral Ratios I_n(eta) = (n * v_n(eta))^2
#          (Coherent dipole/current radiation power scales as (dJ/dt)^2 ~ (n*omega * v_n)^2!)
# =============================================================================
print("\n=== CHECK 2: Exact Relativistic Odd-Harmonic Radiation Ratios ===")
for eta in [0.3, 1.0, 2.0, 5.0, 10.0, 50.0]:
    v1 = v_harm(eta, 1)
    v3 = v_harm(eta, 3)
    v5 = v_harm(eta, 5)
    # Coherent radiated power in n-th harmonic ~ (n * v_n)^2 (from |dJ_n/dt|^2) or v_n^2 (from Poynting flux of current sheet)!
    # Wait: for a 1D planar/volumetric current sheet J_z(t) = -e n_e v_z(t), the radiated E-field is proportional to J_z (NOT dJ_z/dt!),
    # whereas for a compact dipole (R << lambda), E_rad ~ dJ/dt ~ n * v_n!
    # For an axion star with R >> lambda (R ~ km, lambda ~ 0.5 m), it's a planar/phase-matched surface or volumetric current,
    # while for local relativistic bunching/curvature, check both |v_n/v_1|^2 and |n*v_n/v_1|^2!
    print(f"eta={eta:5.1f}: v1={v1:.4f}, v3={v3:.4f}, v5={v5:.4f} | (v3/v1)^2={(v3/v1)**2:.4f}, (v5/v1)^2={(v5/v1)**2:.4f}, (v5/v3)^2={(v5/v3)**2:.4f}")
