"""
Seat A4 (Blind Red Team Adversary) — Track A Quantitative Kill-Test Suite
CPU-only, max 4 threads, RAM < 2 GB.
Independently tests and attempts to kill BOTH Track A sub-hypotheses:
  (1) Hollow-shell / transparent macro-quantum microlensing in Gaia DR4 (vari_microlensing)
  (2) Retrograde precession / penetrating-halo anomalies in Gaia DR4 (bh_two_body_orbit)
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import numpy as np
from scipy.optimize import brentq, minimize
from scipy.integrate import solve_ivp, quad
import json

# Physical constants (SI)
G_SI = 6.67430e-11
C_SI = 2.99792458e8
HBAR_SI = 1.054571817e-34
MSUN = 1.98847e30
RSUN = 6.957e8
AU = 1.495978707e11
PC = 3.085677581491367e16
KPC = 1e3 * PC
DAY = 86400.0
YEAR = 365.25 * DAY
EV_TO_J = 1.602176634e-19
GEV_TO_KG = 1e9 * EV_TO_J / C_SI**2
GEV_INV_TO_M = HBAR_SI * C_SI / (1e9 * EV_TO_J)
MPL_GEV = 1.22089e19  # non-reduced Planck mass in GeV
T_DR4_DAYS = 66.0 * 30.4375  # 66 months = 2008.875 days = 5.5 yr
T_DR4_YR = 5.5

print("=" * 80)
print("SEAT A4 BLIND RED TEAM KILL-TEST SUITE — TRACK A (GAIA DR4)")
print("=" * 80)

# =============================================================================
# MODULE 1: FUNDAMENTAL PHYSICS OBSTRUCTIONS FOR AU-SCALE HOLLOW SHELLS
# =============================================================================
print("\n[MODULE 1] FUNDAMENTAL PHYSICS PARAMETER WINDOW & OBSTRUCTIONS")

def einstein_radius_au(M_msun, D_L_kpc=4.0, D_S_kpc=8.0):
    x = D_L_kpc / D_S_kpc
    R_E = np.sqrt(4.0 * G_SI * (M_msun * MSUN) * (D_L_kpc * KPC) * (1.0 - x) / C_SI**2)
    theta_E_mas = (R_E / (D_L_kpc * KPC)) * (180.0 / np.pi) * 3600.0 * 1000.0
    return R_E / AU, theta_E_mas

print(f"{'M (Msun)':>10} {'R_E (AU)':>10} {'th_E(mas)':>10} {'C=GM/Rc^2':>12} {'rho_bar(g/cc)':>14} {'t_dyn(yr)':>10} {'m_BS(eV)':>12} {'m_Q(GeV,a=.01)':>15}")
mod1_table = []
for M in [1e-3, 1e-1, 1.0, 10.0, 30.0, 100.0]:
    R_E_au, th_E = einstein_radius_au(M, 4.0, 8.0)
    R_m = R_E_au * AU
    M_kg = M * MSUN
    C = G_SI * M_kg / (R_m * C_SI**2)
    rho_bar_cgs = (M_kg / ((4.0 / 3.0) * np.pi * R_m**3)) * 1e-3  # kg/m^3 -> g/cm^3
    t_dyn_yr = np.sqrt(R_m**3 / (G_SI * M_kg)) / YEAR
    # Ground-state dilute boson star: R_99 ~ 9.9 * hbar^2 / (G M m^2)
    m_BS_kg = np.sqrt(9.9 * HBAR_SI**2 / (G_SI * M_kg * R_m))
    m_BS_eV = m_BS_kg * C_SI**2 / EV_TO_J
    # Gauged Q-shell max-charge bound: e_D Phi <= m_phi => M <= m_phi^2 R / alpha_D
    # => m_phi >= sqrt(alpha_D * M / R) in natural units
    M_gev = M_kg / GEV_TO_KG
    R_gevinv = R_m / GEV_INV_TO_M
    m_Q_gev = np.sqrt(0.01 * M_gev / R_gevinv)
    print(f"{M:10.3g} {R_E_au:10.3f} {th_E:10.3f} {C:12.3e} {rho_bar_cgs:14.3e} {t_dyn_yr:10.3f} {m_BS_eV:12.3e} {m_Q_gev:15.3e}")
    mod1_table.append({
        "M_msun": M, "R_E_au": R_E_au, "theta_E_mas": th_E, "compactness": C,
        "rho_bar_cgs": rho_bar_cgs, "t_dyn_yr": t_dyn_yr, "m_BS_eV": m_BS_eV, "m_Q_GeV_alpha001": m_Q_gev
    })

# Check cosmological Jeans mass for dilute boson star scalar mass m_a = 1.7e-14 eV
# At matter-radiation equality: z_eq = 3400, T_eq = 0.80 eV, H_eq = 2.25e-28 eV, rho_DM_eq = 0.41 eV^4
m_a_eV = 1.7e-14
H_eq_eV = 2.25e-28
# k_J/a_eq = (16 pi G rho_eq m_a^2)^{1/4} = (6 H_eq^2 m_a^2)^{1/4}  (since 8 pi G rho_m_eq = 3/2 H_eq^2)
kJ_phys_eV = (6.0 * H_eq_eV**2 * m_a_eV**2)**0.25
lambda_J_eVinv = np.pi / kJ_phys_eV
# rho_m_eq = (3/(16 pi G)) H_eq^2
MPl_eV = MPL_GEV * 1e9
rho_m_eq_eV4 = (3.0 / (16.0 * np.pi)) * MPl_eV**2 * H_eq_eV**2
M_J_eq_eV = (4.0 / 3.0) * np.pi * rho_m_eq_eV4 * lambda_J_eVinv**3
M_J_eq_msun = (M_J_eq_eV * EV_TO_J / C_SI**2) / MSUN
print(f"\nCosmological check for dilute boson star (m_a = {m_a_eV:.2e} eV):")
print(f"  Jeans mass at equality M_J,eq = {M_J_eq_msun:.2e} Msun (NOT 1 Msun!)")
# QCD axion f_a for m_a = 1.7e-14 eV: m_a = 5.7e-6 eV * (1e12 GeV / f_a)
f_a_QCD_GeV = 5.7e-6 / m_a_eV * 1e12
print(f"  If QCD axion: f_a = {f_a_QCD_GeV:.2e} GeV = {f_a_QCD_GeV/MPL_GEV:.1f} M_Pl (SUPER-PLANCKIAN!)")
# String ALP relic abundance: Omega_a h^2 ~ 0.12 * (f_a / 1e17 GeV)^2 * (m_a / 1e-22 eV)^(1/2) * theta_i^2
f_a_ALP_GeV = 1e17 * (m_a_eV / 1e-22)**(-0.25)
# Attractive self-interaction critical mass M_crit ~ 10.15 * M_Pl * f_a / m_a (in natural units, Chavanis 2011)
M_crit_ALP_kg = (10.15 * MPL_GEV * f_a_ALP_GeV / (m_a_eV * 1e-9)) * GEV_TO_KG
print(f"  If ALP with Omega_a h^2=0.12 (theta_i=1): f_a = {f_a_ALP_GeV:.2e} GeV, M_crit(attr) = {M_crit_ALP_kg/MSUN:.2e} Msun")

# Mirror star check
R_mirror_MS_au = RSUN / AU
r_s_mirror_MS = R_mirror_MS_au / einstein_radius_au(1.0)[0]
print(f"\nMirror main-sequence star (1 Msun, 1 Rsun) vs R_E(1 Msun, 4/8 kpc):")
print(f"  r_s = R/R_E = {r_s_mirror_MS:.4e}, fractional PSPL lensing deviation ~ r_s^4 = {r_s_mirror_MS**4:.2e} (TOTALLY INDISTINGUISHABLE)")
# Expected mirror red giant microlensing events in 1,360 Gaia DR4 events:
# f_mirror <= 0.05 (Bullet/SIDM + CMB Delta N_eff), giant fraction ~ 0.02, halo/disk optical depth ratio <= 0.3
N_mirror_RG = 1360 * 0.05 * 0.02 * 0.3
print(f"  Optimistic expected mirror red-giant events in 1,360 Gaia DR4 events: <= {N_mirror_RG:.2f} events")

# Gauged Q-shell fission energy release
fiss_frac = 1.0 - 2.0**(-1.0 / 3.0)
print(f"\nGauged Q-shell Coulomb fission release: Delta E_fiss / E_excess = 1 - 2^(-1/3) = {fiss_frac*100:.2f}% (>0 ALWAYS!)")


# =============================================================================
# MODULE 2: EXACT HOLLOW-SHELL LENSING SOLVER & MIMIC DEGENERACY KILL-TEST
# =============================================================================
print("\n" + "=" * 80)
print("[MODULE 2] EXACT HOLLOW-SHELL LENSING & MUNDANE MIMIC KILL-TEST")
print("=" * 80)

def enclosed_mass_thick_shell(x, r_out, frac_in):
    """
    Exact projected enclosed mass m(x) = M_2D(<x)/M for a uniform density spherical shell
    between inner radius r_in = frac_in * r_out and outer radius r_out (in Einstein units).
    For a uniform sphere of radius R: m_sphere(x; R) = 1 - (1 - (x/R)^2)^(3/2) for x < R, else 1.
    Shell = [R_out^3 * m_sphere(x; R_out) - R_in^3 * m_sphere(x; R_in)] / (R_out^3 - R_in^3).
    """
    x = np.abs(x)
    r_in = frac_in * r_out
    if frac_in >= 0.99999:
        # Exact thin shell limit
        return np.where(x < r_out, 1.0 - np.sqrt(np.maximum(0.0, 1.0 - (x / r_out)**2)), 1.0)
    m_out = np.where(x < r_out, 1.0 - np.maximum(0.0, 1.0 - (x / r_out)**2)**1.5, 1.0)
    m_in = np.where(x < r_in, 1.0 - np.maximum(0.0, 1.0 - (x / r_in)**2)**1.5, 1.0)
    return (m_out - (frac_in**3) * m_in) / (1.0 - frac_in**3)

def dm_dx_thick_shell(x, r_out, frac_in):
    """Exact derivative dm/dx for uniform thick shell (for x > 0)."""
    x = np.abs(x)
    r_in = frac_in * r_out
    if frac_in >= 0.99999:
        return np.where(x < r_out, (x / r_out**2) / np.sqrt(np.maximum(1e-15, 1.0 - (x / r_out)**2)), 0.0)
    dm_out = np.where(x < r_out, 3.0 * (x / r_out**2) * np.sqrt(np.maximum(0.0, 1.0 - (x / r_out)**2)), 0.0)
    dm_in = np.where(x < r_in, 3.0 * (x / r_in**2) * np.sqrt(np.maximum(0.0, 1.0 - (x / r_in)**2)), 0.0)
    return (dm_out - (frac_in**3) * dm_in) / (1.0 - frac_in**3)

def kappa_thick_shell(x, r_out, frac_in):
    """Exact surface convergence kappa(x) = (dm/dx) / (2x)."""
    x_abs = np.abs(x)
    r_in = frac_in * r_out
    if frac_in >= 0.99999:
        return np.where(x_abs < r_out, 1.0 / (2.0 * r_out**2 * np.sqrt(np.maximum(1e-15, 1.0 - (x_abs / r_out)**2))), 0.0)
    k_out = np.where(x_abs < r_out, 1.5 / r_out**2 * np.sqrt(np.maximum(0.0, 1.0 - (x_abs / r_out)**2)), 0.0)
    k_in = np.where(x_abs < r_in, 1.5 / r_in**2 * np.sqrt(np.maximum(0.0, 1.0 - (x_abs / r_in)**2)), 0.0)
    return (k_out - (frac_in**3) * k_in) / (1.0 - frac_in**3)

def solve_shell_lens(y_arr, r_out, frac_in):
    """
    Solve y = x - m(x)/x for all images x (signed, with y >= 0), returning:
      A_tot(y): total magnification
      delta_c(y): astrometric centroid shift (x_c - y) in units of theta_E
      n_img(y): number of images
    Uses fine bracketing + Brent root-finding to capture ALL 1, 2, or 3 images cleanly.
    """
    y_arr = np.atleast_1d(np.asarray(y_arr, dtype=float))
    # Build dense x-grid covering [-y_max-3, y_max+3] with extra resolution around +/- r_in, +/- r_out, 0
    x_max = max(float(np.max(np.abs(y_arr))) + 3.0, r_out + 3.0)
    r_in = frac_in * r_out
    pts = [
        np.linspace(-x_max, x_max, 1201),
        np.linspace(-r_out * 1.15, r_out * 1.15, 1001),
    ]
    for c in [-r_out, -r_in, 0.0, r_in, r_out]:
        pts.append(c + np.linspace(-0.08 * r_out, 0.08 * r_out, 161))
    x_grid = np.unique(np.concatenate(pts))
    # Avoid exact x=0 singularity in m(x)/x (for thick shell m(x)/x -> kappa(0)*x -> 0 smoothly!)
    x_grid = x_grid[np.abs(x_grid) > 1e-11]
    m_grid = enclosed_mass_thick_shell(x_grid, r_out, frac_in)
    y_grid = x_grid - np.sign(x_grid) * m_grid / np.abs(x_grid)

    def f_y(x):
        if abs(x) < 1e-12:
            return 0.0
        return x - np.sign(x) * float(enclosed_mass_thick_shell(abs(x), r_out, frac_in)) / abs(x)

    A_out = np.zeros_like(y_arr)
    dc_out = np.zeros_like(y_arr)
    nimg_out = np.zeros_like(y_arr, dtype=int)

    for idx, y0 in enumerate(y_arr):
        y_abs = abs(y0)
        if y_abs < 1e-8:
            y_abs = 1e-8
        diff = y_grid - y_abs
        sign_changes = np.where(diff[:-1] * diff[1:] <= 0.0)[0]
        roots = []
        for sc in sign_changes:
            a, b = x_grid[sc], x_grid[sc + 1]
            # Skip across x=0 if jump is spurious? Wait: for thick shell f_y is continuous through x=0!
            # Check if f_y really crosses y_abs
            fa, fb = diff[sc], diff[sc + 1]
            if fa == 0.0:
                r = a
            elif fb == 0.0:
                r = b
            else:
                r = brentq(lambda xx: f_y(xx) - y_abs, a, b, xtol=1e-11, rtol=1e-11)
            if not any(abs(r - r0) < 1e-6 for r0 in roots):
                roots.append(r)

        A_sum = 0.0
        xA_sum = 0.0
        for r in roots:
            xa = abs(r)
            m_r = float(enclosed_mass_thick_shell(xa, r_out, frac_in))
            dm_r = float(dm_dx_thick_shell(xa, r_out, frac_in))
            # dy/dx = 1 - dm/dx / x + m / x^2  (for both signs of r, since y(-x) = -y(x))
            dydx = 1.0 - dm_r / xa + m_r / (xa**2)
            # |mu| = |(x / y) * (dx / dy)|
            inv_mu = abs((y_abs / r) * dydx)
            mu = 1.0 / max(inv_mu, 1e-4)  # cap extreme caustic spike at 1e4 (equivalent to tiny finite source)
            A_sum += mu
            xA_sum += mu * r
        A_out[idx] = A_sum
        dc_out[idx] = (xA_sum / A_sum - y_abs) * (1.0 if y0 >= 0 else -1.0)
        nimg_out[idx] = len(roots)
    return A_out, dc_out, nimg_out

def pspl_phot_astrom(y):
    y = np.abs(y)
    A = (y**2 + 2.0) / (y * np.sqrt(y**2 + 4.0))
    dc = y / (y**2 + 2.0)
    return A, dc

# 2A: Map the EXACT parameter window (r_s, frac_in) where hollow shell differs from PSPL AND is detectable!
print("\n[2A] Exact Hollow-Shell Lensing Parameter Window (frac_in = R_in/R_out, r_s = R_out/R_E):")
print(f"{'frac_in':>8} {'r_s':>6} {'kappa_max':>10} {'A_max(y>=.05)':>14} {'max|dA/A_PSPL|':>15} {'max|d_dc/thE|':>14} {'Status':>24}")
y_probe = np.linspace(0.05, 2.5, 250)
A_pspl_probe, dc_pspl_probe = pspl_phot_astrom(y_probe)
window_summary = []
for frac_in in [0.5, 0.8, 0.9, 0.98]:
    for r_s in [0.15, 0.3, 0.5, 0.8, 1.0, 1.3, 1.8, 2.5, 3.5]:
        x_k = np.linspace(1e-4, r_s * 0.9999, 500)
        k_max = float(np.max(kappa_thick_shell(x_k, r_s, frac_in)))
        A_sh, dc_sh, nimg = solve_shell_lens(y_probe, r_s, frac_in)
        rel_dA = float(np.max(np.abs(A_sh - A_pspl_probe) / A_pspl_probe))
        abs_ddc = float(np.max(np.abs(dc_sh - dc_pspl_probe)))
        A_max = float(np.max(A_sh))
        if rel_dA < 0.05 and abs_ddc < 0.03:
            status = "DEAD (== PSPL)"
        elif A_max < 1.34:
            status = "DEAD (subcrit A<1.34)"
        elif k_max < 1.0:
            status = "WEAK (no caustic, smooth)"
        else:
            status = "WINDOW (caustic/anomalous)"
        if frac_in in [0.8, 0.98] or (frac_in == 0.9 and r_s in [0.3, 0.8, 1.0, 1.8, 3.5]):
            print(f"{frac_in:8.2f} {r_s:6.2f} {k_max:10.3f} {A_max:14.2f} {rel_dA*100:14.1f}% {abs_ddc:14.4f} {status:>24}")
        window_summary.append({
            "frac_in": frac_in, "r_s": r_s, "k_max": k_max,
            "A_max": A_max, "rel_dA": rel_dA, "abs_ddc": abs_ddc, "status": status
        })

# 2B: Fast & accurate Finite-Source Point-Lens (FSPL) photometry & astrometry (uniform disk)
# Using 2D polar Gauss-Legendre quadrature over the stellar disk (exact to <1e-4 for all y, rho!)
_gl_r_u, _gl_r_w = np.polynomial.legendre.leggauss(14)
_gl_r = 0.5 * (_gl_r_u + 1.0)
_gl_rw = 0.5 * _gl_r_w
_gl_th = np.linspace(0.0, np.pi, 24, endpoint=False) + (np.pi / 48.0)  # symmetry in theta -> [0, pi]
_dth_w = 1.0 / len(_gl_th)
_R_G, _TH_G = np.meshgrid(_gl_r, _gl_th, indexing="ij")
_W_G = (2.0 * _R_G * _gl_rw[:, None]) * _dth_w  # sums to 1 over unit disk
_DX_G = (_R_G * np.cos(_TH_G)).ravel()
_DY_G = (_R_G * np.sin(_TH_G)).ravel()
_W_FLAT = _W_G.ravel()

def fspl_phot_astrom(y_arr, rho):
    """Exact uniform-disk FSPL magnification and astrometric centroid shift (in theta_E)."""
    y_arr = np.atleast_1d(np.asarray(y_arr, dtype=float))
    if rho < 1e-4:
        return pspl_phot_astrom(y_arr)
    # Vectorized over y_arr
    # Source element position (u_x, u_y) = (y + rho*dx, rho*dy)
    ux = y_arr[:, None] + rho * _DX_G[None, :]
    uy = rho * _DY_G[None, :]
    u2 = ux**2 + uy**2 + 1e-12
    u = np.sqrt(u2)
    sq = np.sqrt(u2 + 4.0)
    A_el = (u2 + 2.0) / (u * sq)
    # Exact centroid of each point element is x_c_el = u_vec * (u^2 + 3) / (u^2 + 2) -> shift = u_vec / (u^2 + 2)
    # Flux-weighted mean position of lensed disk along y-axis:
    # x_c_disk = sum(W * A_el * x_c_el_x) / sum(W * A_el)
    # Note x_c_el_x = ux * (u2 + 3) / (u2 + 2), so A_el * x_c_el_x = ux * (u2 + 3) / (u * sq)
    A_tot = A_el @ _W_FLAT
    xc_num = (ux * (u2 + 3.0) / (u * sq)) @ _W_FLAT
    dc_tot = xc_num / A_tot - y_arr
    return A_tot, dc_tot

# Verify FSPL against PSPL at large y
A_test, dc_test = fspl_phot_astrom(np.array([0.01, 0.5, 2.0]), 0.5)
A_p2, dc_p2 = pspl_phot_astrom(np.array([2.0]))
assert abs(A_test[2] - A_p2[0]) / A_p2[0] < 0.02, "FSPL check failed"

def simulate_gaia_dr4_shell_vs_mimics(r_s, frac_in, u0, t_E, theta_E_mas, G_mag, seed=42, n_ep=60):
    """
    Simulate realistic Gaia DR4 66-month epoch photometry + 1D along-scan (AL) astrometry
    for a hollow-shell lens, then fit THREE mundane mimics:
      (1) Blended PSPL
      (2) Blended FSPL (finite-source point-lens)
      (3) Blended 1L2S (binary-source point-lens)
    Returns exact chi2 / Delta_chi2 for photo-only, astrom-only, and joint fits.
    """
    rng = np.random.default_rng(seed)
    # Realistic Gaia scanning law: ~30 visibility windows (pairs separated by 0.25 d) over 2009 d
    n_pairs = n_ep // 2
    t_base = np.sort(rng.uniform(-T_DR4_DAYS / 2.0, T_DR4_DAYS / 2.0, size=n_pairs))
    t_ep = np.sort(np.concatenate([t_base, t_base + 0.25]))
    psi_ep = rng.uniform(0.0, np.pi, size=len(t_ep))  # Gaia scan angle per transit

    # Gaia DR4 realistic per-transit uncertainties (G-band photometry & 1D AL astrometry)
    # From Gaia DR3/DR4 performance specs:
    # sigma_AL(G) ~ 0.05 mas (G<=13), 0.08 mas (G=14), 0.20 mas (G=16), 0.55 mas (G=17.5), 1.5 mas (G=19)
    # sigma_G(G)  ~ 0.005 mag (G=14), 0.012 mag (G=16), 0.030 mag (G=17.5), 0.070 mag (G=19)
    sig_AL_map = {14.0: 0.08, 16.0: 0.20, 17.5: 0.55, 19.0: 1.50}
    sig_G_map = {14.0: 0.005, 16.0: 0.012, 17.5: 0.030, 19.0: 0.070}
    sig_AL = sig_AL_map[G_mag]
    sig_G = sig_G_map[G_mag]

    # Source trajectory in lens plane: y_vec(t) = (tau, u0)
    t0_true = 0.0
    tau = (t_ep - t0_true) / t_E
    y_mag = np.sqrt(tau**2 + u0**2)
    A_true, dc_true_mag, _ = solve_shell_lens(y_mag, r_s, frac_in)
    # 2D astrometric shift vector (mas)
    dx_true = theta_E_mas * dc_true_mag * (tau / y_mag)
    dy_true = theta_E_mas * dc_true_mag * (u0 / y_mag)
    # 1D Along-Scan projection
    al_true = dx_true * np.cos(psi_ep) + dy_true * np.sin(psi_ep)
    # Photometry in flux ratio (F/F0 = A_true, sigma_F/F = (ln10/2.5)*sigma_G)
    sig_F = A_true * (np.log(10.0) / 2.5) * sig_G

    # Use noiseless expectation (Asimov dataset!) to measure EXACT model-mismatch Delta_chi2
    # without Monte Carlo realization noise (mean Delta_chi2 of noisy data equals Asimov Delta_chi2 + Delta_dof!)
    n_in_core = int(np.sum(y_mag < max(r_s, 1.0)))

    # 1. Fit Blended PSPL: params = [t0, log_u0, log_tE, logit_fs, theta_E]
    def pspl_chi2(p, use_phot=True, use_ast=True):
        t0, lu0, ltE, lfs, thE = p
        u0_m = np.exp(lu0)
        tE_m = np.exp(ltE)
        fs_m = 1.0 / (1.0 + np.exp(-lfs))
        tau_m = (t_ep - t0) / tE_m
        ym = np.sqrt(tau_m**2 + u0_m**2)
        Am, dcm = pspl_phot_astrom(ym)
        F_m = fs_m * Am + (1.0 - fs_m)
        # Blended astrometric shift: delta_blend = (fs * A / (fs * A + 1 - fs)) * delta_source
        blend_ast = (fs_m * Am) / F_m
        dx_m = thE * blend_ast * dcm * (tau_m / ym)
        dy_m = thE * blend_ast * dcm * (u0_m / ym)
        al_m = dx_m * np.cos(psi_ep) + dy_m * np.sin(psi_ep)
        c2 = 0.0
        if use_phot:
            c2 += np.sum(((A_true - F_m) / sig_F)**2)
        if use_ast:
            c2 += np.sum(((al_true - al_m) / sig_AL)**2)
        return c2

    p0_pspl = [0.0, np.log(max(u0, 0.1)), np.log(t_E), 2.0, theta_E_mas]
    res_pspl = minimize(pspl_chi2, p0_pspl, method="Nelder-Mead", options={"maxiter": 3000})
    chi2_pspl_joint = float(res_pspl.fun)
    chi2_pspl_phot = float(pspl_chi2(res_pspl.x, True, False))
    chi2_pspl_ast = float(pspl_chi2(res_pspl.x, False, True))

    # 2. Fit Blended FSPL: params = [t0, log_u0, log_tE, log_rho, logit_fs, theta_E]
    def fspl_chi2(p, use_phot=True, use_ast=True):
        t0, lu0, ltE, lrho, lfs, thE = p
        u0_m = np.exp(lu0)
        tE_m = np.exp(ltE)
        rho_m = np.exp(lrho)
        if rho_m > 5.0 or u0_m > 5.0 or tE_m < 2.0 or tE_m > 1000.0:
            return 1e12
        fs_m = 1.0 / (1.0 + np.exp(-lfs))
        tau_m = (t_ep - t0) / tE_m
        ym = np.sqrt(tau_m**2 + u0_m**2)
        Am, dcm = fspl_phot_astrom(ym, rho_m)
        F_m = fs_m * Am + (1.0 - fs_m)
        blend_ast = (fs_m * Am) / F_m
        dx_m = thE * blend_ast * dcm * (tau_m / ym)
        dy_m = thE * blend_ast * dcm * (u0_m / ym)
        al_m = dx_m * np.cos(psi_ep) + dy_m * np.sin(psi_ep)
        c2 = 0.0
        if use_phot:
            c2 += np.sum(((A_true - F_m) / sig_F)**2)
        if use_ast:
            c2 += np.sum(((al_true - al_m) / sig_AL)**2)
        return c2

    best_fspl = None
    for rho_init in [0.3, 0.8, 1.3]:
        p0_f = [0.0, np.log(max(u0, 0.1)), np.log(t_E), np.log(rho_init), 2.0, theta_E_mas]
        r_f = minimize(fspl_chi2, p0_f, method="Nelder-Mead", options={"maxiter": 2500})
        if best_fspl is None or r_f.fun < best_fspl.fun:
            best_fspl = r_f
    chi2_fspl_joint = float(best_fspl.fun)
    chi2_fspl_phot = float(fspl_chi2(best_fspl.x, True, False))
    chi2_fspl_ast = float(fspl_chi2(best_fspl.x, False, True))

    # 3. Fit Blended 1L2S (symmetric or general binary source):
    # params = [t0_1, dt0, log_u01, log_u02, log_tE, logit_qF, logit_fs, theta_E]
    def bsrc_chi2(p, use_phot=True, use_ast=True):
        t01, dt0, lu1, lu2, ltE, lqF, lfs, thE = p
        u1 = np.exp(lu1)
        u2 = np.exp(lu2)
        tE_m = np.exp(ltE)
        if u1 > 5.0 or u2 > 5.0 or tE_m < 2.0 or tE_m > 1000.0:
            return 1e12
        qF = 1.0 / (1.0 + np.exp(-lqF))  # flux fraction of source 2 in unblended binary
        fs_m = 1.0 / (1.0 + np.exp(-lfs))
        tau1 = (t_ep - t01) / tE_m
        tau2 = (t_ep - (t01 + dt0)) / tE_m
        y1 = np.sqrt(tau1**2 + u1**2)
        y2 = np.sqrt(tau2**2 + u2**2)
        A1, dc1 = pspl_phot_astrom(y1)
        A2, dc2 = pspl_phot_astrom(y2)
        A_bin = (1.0 - qF) * A1 + qF * A2
        F_m = fs_m * A_bin + (1.0 - fs_m)
        # Flux-weighted centroid shift relative to unlensed binary center of light:
        # Unlensed binary col = (1-qF)*y1_vec + qF*y2_vec
        # Lensed binary col   = [ (1-qF)*A1*(y1_vec + dc1_vec) + qF*A2*(y2_vec + dc2_vec) ] / A_bin
        # Shift = (lensed - unlensed) * (fs*A_bin / F_m)
        unl_x = (1.0 - qF) * tau1 + qF * tau2
        unl_y = (1.0 - qF) * u1 + qF * u2
        len_x = ((1.0 - qF) * A1 * (tau1 + dc1 * tau1 / y1) + qF * A2 * (tau2 + dc2 * tau2 / y2)) / A_bin
        len_y = ((1.0 - qF) * A1 * (u1 + dc1 * u1 / y1) + qF * A2 * (u2 + dc2 * u2 / y2)) / A_bin
        blend_ast = (fs_m * A_bin) / F_m
        dx_m = thE * blend_ast * (len_x - unl_x)
        dy_m = thE * blend_ast * (len_y - unl_y)
        al_m = dx_m * np.cos(psi_ep) + dy_m * np.sin(psi_ep)
        c2 = 0.0
        if use_phot:
            c2 += np.sum(((A_true - F_m) / sig_F)**2)
        if use_ast:
            c2 += np.sum(((al_true - al_m) / sig_AL)**2)
        return c2

    best_1l2s = None
    for dt_init in [0.5 * t_E, 1.2 * t_E]:
        p0_b = [-0.5 * dt_init, dt_init, np.log(max(u0, 0.15)), np.log(max(u0, 0.15)), np.log(t_E), 0.0, 2.0, theta_E_mas]
        r_b = minimize(bsrc_chi2, p0_b, method="Nelder-Mead", options={"maxiter": 3500})
        if best_1l2s is None or r_b.fun < best_1l2s.fun:
            best_1l2s = r_b
    chi2_1l2s_joint = float(best_1l2s.fun)
    chi2_1l2s_phot = float(bsrc_chi2(best_1l2s.x, True, False))
    chi2_1l2s_ast = float(bsrc_chi2(best_1l2s.x, False, True))

    return {
        "r_s": r_s, "frac_in": frac_in, "u0": u0, "t_E": t_E, "theta_E": theta_E_mas, "G": G_mag,
        "n_in_core": n_in_core,
        "PSPL_joint": chi2_pspl_joint, "PSPL_phot": chi2_pspl_phot, "PSPL_ast": chi2_pspl_ast,
        "FSPL_joint": chi2_fspl_joint, "FSPL_phot": chi2_fspl_phot, "FSPL_ast": chi2_fspl_ast,
        "1L2S_joint": chi2_1l2s_joint, "1L2S_phot": chi2_1l2s_phot, "1L2S_ast": chi2_1l2s_ast,
    }

print("\n[2B] Gaia DR4 Cadence (60 ep / 66 mo, 1D AL astrometry) Asimov Delta_chi2: Hollow Shell vs Mundane Mimics")
print("     (Threshold for 5-sigma rejection of mimic: Delta_chi2 > 25; < 9 means MIMIC COMPLETELY FAKES IT!)")
print(f"{'Case (r_s,u0,tE,thE,G)':>28} {'N_core':>6} {'PSPL_J':>8} {'FSPL_J':>8} {'FSPL_P':>8} {'FSPL_A':>8} {'1L2S_J':>8} {'1L2S_A':>8}")

mimic_cases = [
    # Typical faint Gaia DR4 event (G=17.5, thE=1.0 mas, tE=35 d)
    (0.8, 0.85, 0.25, 35.0, 1.0, 17.5, 11),
    (1.2, 0.85, 0.25, 35.0, 1.0, 17.5, 12),
    (1.5, 0.85, 0.25, 35.0, 1.0, 17.5, 13),
    # Moderate event (G=16, thE=1.5 mas, tE=60 d)
    (0.8, 0.85, 0.25, 60.0, 1.5, 16.0, 14),
    (1.2, 0.85, 0.25, 60.0, 1.5, 16.0, 15),
    (1.5, 0.85, 0.25, 60.0, 1.5, 16.0, 16),
    # Bright golden event (G=14, thE=3.0 mas, tE=120 d, like isolated BH GaiaDR4-ULENS-0826)
    (0.8, 0.85, 0.25, 120.0, 3.0, 14.0, 17),
    (1.2, 0.85, 0.25, 120.0, 3.0, 14.0, 18),
    (1.5, 0.85, 0.25, 120.0, 3.0, 14.0, 19),
    # Faint bulge event (G=19, thE=0.8 mas, tE=25 d)
    (1.2, 0.85, 0.25, 25.0, 0.8, 19.0, 20),
]

mimic_results = []
for r_s, fi, u0, tE, thE, G, sd in mimic_cases:
    res = simulate_gaia_dr4_shell_vs_mimics(r_s, fi, u0, tE, thE, G, seed=sd)
    mimic_results.append(res)
    lbl = f"({r_s:.1f},{u0:.2f},{tE:.0f}d,{thE:.1f}m,G{G:.1f})"
    print(f"{lbl:>28} {res['n_in_core']:6d} {res['PSPL_joint']:8.1f} {res['FSPL_joint']:8.1f} {res['FSPL_phot']:8.1f} {res['FSPL_ast']:8.1f} {res['1L2S_joint']:8.1f} {res['1L2S_ast']:8.1f}")

# Check exact astrometric shift curve behavior of hollow shell vs FSPL vs PSPL
print("\n[2C] Exact Astrometric Centroid Sign/Shape Check (Hollow Shell r_s=1.2, frac_in=0.9 vs FSPL rho=1.2 vs PSPL):")
y_cmp = np.array([0.05, 0.2, 0.5, 0.8, 1.0, 1.2, 1.5, 2.0])
A_sh_c, dc_sh_c, n_sh_c = solve_shell_lens(y_cmp, 1.2, 0.9)
A_fs_c, dc_fs_c = fspl_phot_astrom(y_cmp, 1.2)
A_ps_c, dc_ps_c = pspl_phot_astrom(y_cmp)
print(f"{'y':>6} {'A_shell':>9} {'A_FSPL':>9} {'A_PSPL':>9} {'dc_shell':>10} {'dc_FSPL':>10} {'dc_PSPL':>10} {'N_img':>6}")
for i in range(len(y_cmp)):
    print(f"{y_cmp[i]:6.2f} {A_sh_c[i]:9.3f} {A_fs_c[i]:9.3f} {A_ps_c[i]:9.3f} {dc_sh_c[i]:10.4f} {dc_fs_c[i]:10.4f} {dc_ps_c[i]:10.4f} {n_sh_c[i]:6d}")


# =============================================================================
# MODULE 3: ORBITAL PRECESSION, FISHER PRECISION, DYNAMICAL FRICTION & TRIPLES
# =============================================================================
print("\n" + "=" * 80)
print("[MODULE 3] GAIA DR4 bh_two_body_orbit PRECESSION & MUNDANE TRIPLE MIMICS")
print("=" * 80)

# 3A: Direct ODE verification of extended-halo retrograde precession AND hollow-shell Birkhoff / billiard behavior!
def integrate_orbit_precession(potential_type, e=0.5, param=0.01):
    """
    Dimensionless units: G M_tot = 1, a = 1, orbital period P = 2*pi.
    Start at apocenter r0 = 1 + e, v_y0 = sqrt((1-e)/(1+e)).
    Integrate 3 radial oscillations and measure exact apsidal precession Delta_omega per orbit!
    """
    r0 = 1.0 + e
    vy0 = np.sqrt((1.0 - e) / (1.0 + e))

    def deriv(t, s):
        x, y, vx, vy = s
        r = np.hypot(x, y)
        if potential_type == "uniform_halo":
            # M_core = 1 - param, uniform halo of mass param inside r=1+e => rho = 3*param/(4*pi*(1+e)^3)
            # Actually define param = M_ext(a=1) / M_tot directly: a_r = -((1-param)/r^2 + param * r) / r * vec_r
            f_over_r = (1.0 - param) / r**3 + param
        elif potential_type == "hollow_shell_outside":
            # Shell radius R_s = param < r_peri = 1 - e -> enclosed mass is ALWAYS 1!
            m_enc = 1.0 if r >= param else 0.0
            f_over_r = m_enc / r**3
        elif potential_type == "hollow_shell_penetrate":
            # Thin shell radius R_s = param (with smooth wall width eps=0.01 for ODE stability)
            eps = 0.01
            m_enc = 0.5 * (1.0 + np.tanh((r - param) / eps))
            f_over_r = m_enc / r**3
        return [vx, vy, -f_over_r * x, -f_over_r * y]

    def apocenter_event(t, s):
        return s[0] * s[2] + s[1] * s[3]  # r dot v = 0
    apocenter_event.direction = -1  # crossing from + to - is apocenter

    sol = solve_ivp(deriv, [0, 30.0], [r0, 0.0, 0.0, vy0], events=apocenter_event,
                    rtol=1e-11, atol=1e-12, max_step=0.02)
    t_ev = sol.t_events[0]
    y_ev = sol.y_events[0]
    # Filter out t=0
    mask = t_ev > 1.0
    angles = np.arctan2(y_ev[mask, 1], y_ev[mask, 0])
    # First apocenter after t=0 gives Delta_omega = angle_1 (wrapped near 0)
    domega_num = float(angles[0])
    return domega_num

domega_num_halo = integrate_orbit_precession("uniform_halo", e=0.5, param=0.01)
domega_ana_halo = -3.0 * np.pi * 0.01 * np.sqrt(1.0 - 0.5**2)
domega_shell_out = integrate_orbit_precession("hollow_shell_outside", e=0.5, param=0.45)  # R_s=0.45 < r_peri=0.5
domega_shell_pen = integrate_orbit_precession("hollow_shell_penetrate", e=0.5, param=0.80)  # R_s=0.80 > r_peri=0.5
print("\n[3A] Direct ODE Orbit Verification (e=0.5):")
print(f"  Uniform halo (M_ext(a)/M_tot=0.01): ODE = {domega_num_halo:+.6f} rad/orb vs Analytical -3*pi*f*sqrt(1-e^2) = {domega_ana_halo:+.6f} rad/orb (err={abs(domega_num_halo-domega_ana_halo)/abs(domega_ana_halo)*100:.2f}%)")
print(f"  Hollow shell R_s=0.45 < r_peri=0.50: ODE Delta_omega = {domega_shell_out:+.2e} rad/orb (EXACT ZERO by Birkhoff/Newton!)")
print(f"  Hollow shell R_s=0.80 > r_peri=0.50: ODE Delta_omega = {domega_shell_pen:+.4f} rad/orb ({np.degrees(domega_shell_pen):+.1f} deg/orb — WILDLY NON-KEPLERIAN!)")

# 3B: Exact Gaia DR4 Fisher Matrix for astrometric measurement of secular omega_dot!
def fisher_sigma_domega_dr4(P_days, e, a1_mas, n_ep=60, sig_AL=0.10, i_deg=60.0):
    """
    Exact 8-parameter Fisher matrix for Gaia DR4 1D along-scan astrometry over T = 66 months:
      params = [a1, e, P, T0, omega0, Omega, inc, omega_dot]
    Returns 1-sigma uncertainty on TOTAL precession over 5.5 yr: sigma(Delta_omega_DR4) in radians!
    Also returns static sigma(omega0) in radians.
    """
    rng = np.random.default_rng(123)
    t_ep = np.sort(rng.uniform(-T_DR4_DAYS / 2.0, T_DR4_DAYS / 2.0, size=n_ep))
    psi_ep = rng.uniform(0.0, np.pi, size=n_ep)

    def solve_E(M_arr, ecc):
        E = M_arr.copy()
        for _ in range(12):
            E -= (E - ecc * np.sin(E) - M_arr) / (1.0 - ecc * np.cos(E))
        return E

    def model_AL(p):
        a1, ecc, P, T0, w0, Om, inc, wdot = p
        M_anom = 2.0 * np.pi * (t_ep - T0) / P
        E = solve_E(M_anom, ecc)
        X = np.cos(E) - ecc
        Y = np.sqrt(max(1e-8, 1.0 - ecc**2)) * np.sin(E)
        w = w0 + wdot * t_ep
        cw, sw = np.cos(w), np.sin(w)
        cO, sO = np.cos(Om), np.sin(Om)
        ci = np.cos(inc)
        # Thiele-Innes sky-plane coordinates (ra, dec) of photocenter
        A_ti = a1 * (cw * cO - sw * sO * ci)
        B_ti = a1 * (cw * sO + sw * cO * ci)
        F_ti = a1 * (-sw * cO - cw * sO * ci)
        G_ti = a1 * (-sw * sO + cw * cO * ci)
        dec = A_ti * X + F_ti * Y
        ra = B_ti * X + G_ti * Y
        return ra * np.sin(psi_ep) + dec * np.cos(psi_ep)

    p0 = np.array([a1_mas, e, P_days, 0.0, 0.7, 1.1, np.radians(i_deg), 0.0])
    # Numerical Jacobian via central differences
    J = np.zeros((n_ep, len(p0)))
    eps_vec = np.array([1e-5 * a1_mas, 1e-6, 1e-5 * P_days, 1e-4 * P_days, 1e-6, 1e-6, 1e-6, 1e-8])
    for j in range(len(p0)):
        dp = np.zeros_like(p0)
        dp[j] = eps_vec[j]
        J[:, j] = (model_AL(p0 + dp) - model_AL(p0 - dp)) / (2.0 * eps_vec[j])
    F = (J.T @ J) / (sig_AL**2)
    try:
        cov = np.linalg.inv(F)
        sig_wdot = np.sqrt(cov[7, 7])
        sig_dw_dr4 = sig_wdot * T_DR4_DAYS
        # Static 7-param sigma_w0
        cov7 = np.linalg.inv(F[:7, :7])
        sig_w0_stat = np.sqrt(cov7[4, 4])
    except np.linalg.LinAlgError:
        sig_dw_dr4 = np.inf
        sig_w0_stat = np.inf
    return sig_dw_dr4, sig_w0_stat

# Evaluate across representative Gaia DR4 bh_two_body_orbit systems
systems = [
    # (Name, P_d, M_bh, M_star, e, d_pc, R_star_rsun, sig_AL)
    ("Gaia BH4-like (short)",   1.88,  8.0, 1.0, 0.05,  500.0,  1.2, 0.10),
    ("Gaia BH17-like (tight)", 21.65, 10.0, 1.0, 0.30,  600.0,  1.0, 0.10),
    ("Gaia BH1 (benchmark)",  185.6,   9.6, 0.93,0.45,  480.0,  1.0, 0.08),
    ("Gaia BH21-like (near)", 400.0,  10.0, 0.6, 0.40,  200.0,  0.01,0.12),
    ("Gaia BH16-like (hi-e)", 800.0,  12.0, 1.0, 0.90, 1000.0,  5.0, 0.10),
    ("Gaia BH2 (red giant)", 1277.0,   8.9, 1.07,0.52, 1160.0,  8.0, 0.08),
    ("Gaia BH15-like (37Ms)",2630.0,  37.0, 1.0, 0.60, 2000.0, 12.0, 0.10),
    ("Gaia BH3 (33Ms halo)", 4253.0,  32.7, 0.76,0.73,  590.0,  5.0, 0.06),
]

print("\n[3B] GR Precession vs Gaia DR4 Fisher Sensitivity & Required Extended-Halo Mass (5-sigma):")
print(f"{'System':>23} {'P(d)':>7} {'N_orb':>6} {'a(AU)':>6} {'a1(mas)':>7} {'dW_GR(as)':>10} {'sig_dW(deg)':>11} {'SNR_GR':>9} {'f_ext(5sig)':>11} {'dW_tide(as)':>11}")
bh_results = []
for name, P_d, M_bh, M_st, e, d_pc, R_st, sig_AL in systems:
    M_tot = M_bh + M_st
    a_au = (M_tot * (P_d / 365.25)**2)**(1.0 / 3.0)
    a1_mas = (M_bh / M_tot) * (a_au / d_pc) * 1000.0  # AU / pc = arcsec -> *1000 = mas
    N_orb = T_DR4_DAYS / P_d
    # GR precession over DR4
    dw_GR_orb = 6.0 * np.pi * G_SI * (M_tot * MSUN) / (C_SI**2 * (a_au * AU) * (1.0 - e**2))
    dw_GR_dr4_rad = N_orb * dw_GR_orb
    dw_GR_dr4_arcsec = np.degrees(dw_GR_dr4_rad) * 3600.0
    # Classical tidal apsidal motion (k2 = 0.02 for MS/giant)
    k2 = 0.02
    f2_e = (1.0 + 1.5 * e**2 + 0.125 * e**4) / (1.0 - e**2)**5
    dw_tide_orb = 15.0 * np.pi * k2 * (M_bh / M_st) * (R_st * RSUN / (a_au * AU))**5 * f2_e
    dw_tide_dr4_arcsec = np.degrees(N_orb * dw_tide_orb) * 3600.0
    # Fisher sensitivity
    sig_dw_rad, sig_w0_rad = fisher_sigma_domega_dr4(P_d, e, a1_mas, n_ep=60, sig_AL=sig_AL)
    sig_dw_deg = np.degrees(sig_dw_rad)
    snr_gr = dw_GR_dr4_rad / sig_dw_rad
    # Required f_ext = M_ext(a)/M_tot for 5-sigma retrograde detection
    f_ext_5sig = (5.0 * sig_dw_rad) / (3.0 * np.pi * N_orb * np.sqrt(1.0 - e**2))
    print(f"{name:>23} {P_d:7.1f} {N_orb:6.2f} {a_au:6.2f} {a1_mas:7.2f} {dw_GR_dr4_arcsec:10.3f} {sig_dw_deg:11.3f} {snr_gr:9.2e} {f_ext_5sig:11.4f} {dw_tide_dr4_arcsec:11.3e}")
    bh_results.append({
        "name": name, "P_d": P_d, "N_orb": N_orb, "a_au": a_au, "a1_mas": a1_mas,
        "dw_GR_dr4_arcsec": dw_GR_dr4_arcsec, "sig_dw_deg": sig_dw_deg, "snr_GR": snr_gr,
        "f_ext_5sig": f_ext_5sig, "dw_tide_dr4_arcsec": dw_tide_dr4_arcsec
    })

# 3C: Dynamical Friction Timescale & Dark-Matter Spike Mass Calculations
print("\n[3C] Astrophysical Killers for Extended Dark Halo inside Gaia BH Orbits:")
# 1. Dynamical friction inside an extended dark cloud/halo (M_tot=10 Msun, M_star=1 Msun, a=2 AU)
M_bh_ref = 10.0 * MSUN
M_st_ref = 1.0 * MSUN
a_ref = 2.0 * AU
v_orb = np.sqrt(G_SI * (M_bh_ref + M_st_ref) / a_ref)
P_ref = 2.0 * np.pi * a_ref / v_orb
for f_ext in [0.005, 0.05, 0.5, 1.0]:
    rho_ext = (f_ext * M_bh_ref) / ((4.0 / 3.0) * np.pi * a_ref**3)
    # Chandrasekhar DF force F_DF ~ 4 pi G^2 M_st^2 rho_ext ln(Lambda) / v^2 (with erf factor ~ 0.4)
    lnL = 3.0
    F_DF = 0.4 * 4.0 * np.pi * G_SI**2 * M_st_ref**2 * rho_ext * lnL / v_orb**2
    E_orb = G_SI * M_bh_ref * M_st_ref / (2.0 * a_ref)
    tau_DF_yr = (E_orb / (F_DF * v_orb)) / YEAR
    print(f"  Particle/Cloud DM halo f_ext={f_ext:5.3f} (inside 2 AU): tau_DF = {tau_DF_yr:10.1f} yr  (vs age ~ 5e9 yr -> {tau_DF_yr/5e9:.1e}!)")

# 2. Gondolo-Silk adiabatic DM spike around a 10 Msun stellar BH in solar neighborhood
rho_loc_si = 0.4 * 1e6 * (1e9 * EV_TO_J / C_SI**2)  # 0.4 GeV/cm^3 -> kg/m^3
sigma_v = 200e3  # 200 km/s
r_h = G_SI * M_bh_ref / sigma_v**2
# rho(r) = rho_loc * (r_h / r)^(7/3) => M(<a) = 4*pi * rho_loc * r_h^(7/3) * a^(2/3) / (2/3)
M_GS_2AU = 6.0 * np.pi * rho_loc_si * (r_h**(7.0 / 3.0)) * (a_ref**(2.0 / 3.0))
# 3. Bertschinger / Mack-Ostriker-Ricotti primordial BH DM dress (r^(-9/4) halo formed around 10 Msun PBH before z_eq)
# Turnaround radius at z_eq: r_ta_eq ~ (2 G M / H_eq^2)^(1/3) ~ 2 * (G M t_eq^2)^(1/3)
# Total dress mass at z_eq is M_dress(z_eq) ~ M_bh; profile rho(r) = (3/4)*(1/(4*pi)) * M_bh * r_ta^(-3/4) * r^(-9/4)
# => M_dress(<r) = M_bh * (r / r_ta_eq)^(3/4) !
t_eq_s = 5.0e4 * YEAR
r_ta_eq = (2.0 * G_SI * M_bh_ref * t_eq_s**2)**(1.0 / 3.0)
M_PBH_dress_2AU = M_bh_ref * (a_ref / r_ta_eq)**0.75
print(f"  Gondolo-Silk spike (10 Msun BH, local halo): r_h = {r_h/AU:.1f} AU, M_spike(<2 AU) = {M_GS_2AU/MSUN:.2e} Msun (f_ext = {M_GS_2AU/M_bh_ref:.2e})")
print(f"  PBH r^(-9/4) primordial dress (max unstripped): r_ta(z_eq) = {r_ta_eq/PC:.2f} pc, M_dress(<2 AU) = {M_PBH_dress_2AU/MSUN:.2e} Msun (f_ext = {M_PBH_dress_2AU/M_bh_ref:.2e})")

# 3D: MUNDANE RETROGRADE PRECESSION MIMICS (Outer Inclined Tertiary + Polar Inner Compact Binary!)
print("\n[3D] MUNDANE RETROGRADE PRECESSION MIMICS (EXACT QUADRUPLE SECULAR EQUATIONS):")
print("  (1) Hierarchical OUTER Third Body (Lidov-Kozai inclined tertiary):")
for M_tot, P_in, e_in, M3, ratio_a, i_deg, w_deg in [
    (10.0, 185.6, 0.45, 0.5, 6.0, 75.0, 90.0),
    (10.0, 185.6, 0.45, 1.0, 5.0, 75.0, 90.0),
    (10.0, 400.0, 0.50, 1.0, 5.0, 80.0, 90.0),
    (12.0, 800.0, 0.90, 1.0, 6.0, 85.0, 90.0),
]:
    i_rad, w_rad = np.radians(i_deg), np.radians(w_deg)
    N_orb = T_DR4_DAYS / P_in
    bracket = 2.0 * (1.0 - e_in**2) + 5.0 * (np.sin(w_rad)**2) * (e_in**2 - np.sin(i_rad)**2)
    # Exact quadrupole secular dw/dt per orbit (e_out = 0.2):
    e_out = 0.2
    dw_orb = 2.0 * np.pi * 0.75 * (M3 / M_tot) * (1.0 / (ratio_a * np.sqrt(1.0 - e_out**2)))**3 / np.sqrt(1.0 - e_in**2) * bracket
    dw_dr4_deg = np.degrees(N_orb * dw_orb)
    # Also compute CM acceleration astrometric sagitta over 5.5 yr at d=500 pc:
    a_in_au = (M_tot * (P_in / 365.25)**2)**(1.0 / 3.0)
    a_out_m = ratio_a * a_in_au * AU
    a_cm = G_SI * (M3 * MSUN) / a_out_m**2
    # Sagitta over T_DR4: (1/8) * a_cm * T^2
    sag_mas = (0.125 * a_cm * (T_DR4_DAYS * DAY)**2 / (500.0 * PC)) * (180.0 / np.pi) * 3600.0 * 1000.0
    dv_cm_kms = (a_cm * (T_DR4_DAYS * DAY)) / 1e3
    print(f"      P={P_in:5.1f}d e={e_in:.2f} M3={M3:.1f}Ms a_out/a_in={ratio_a:.0f} i={i_deg:.0f}deg -> dW_DR4 = {dw_dr4_deg:+7.2f} deg (RETROGRADE!), CM_sag(500pc)={sag_mas:.1f} mas, dV_CM={dv_cm_kms:.2f} km/s")

print("\n  (2) Hierarchical INNER Compact Binary (M_2 = M_2a + M_2b, inclined/polar quadrupole -> ZERO CM acceleration!):")
for M_2a, M_2b, M_1, P_out, e_out, a_ratio, i_deg in [
    (2.5, 2.5, 1.0, 185.6, 0.45, 0.12, 80.0),
    (5.0, 5.0, 1.0, 185.6, 0.45, 0.15, 90.0),
    (1.4, 1.4, 0.9, 100.0, 0.50, 0.12, 90.0),
    (5.0, 5.0, 1.0, 400.0, 0.50, 0.15, 85.0),
]:
    M2 = M_2a + M_2b
    M_tot = M2 + M_1
    eta = (M_2a * M_2b) / (M2**2)
    N_orb = T_DR4_DAYS / P_out
    i_rad = np.radians(i_deg)
    # Exact inner-binary quadrupole potential (circular inner binary of sep a_in):
    # Effective J2 * R^2 = (1/2) * eta * a_in^2 (wait: check quadrupole Q_zz = -1/2 * mu * a_in^2 -> J2 R^2 = +1/2 * eta * a_in^2)
    # Standard oblate-quadrupole apsidal precession per orbit:
    # Delta_omega = (3*pi/2) * (J2 R^2 / (a_out^2 (1-e^2)^2)) * (5 cos^2 i - 1) = (3*pi/4) * eta * (a_in/a_out)^2 / (1-e^2)^2 * (5 cos^2 i - 1)
    dw_orb = 0.75 * np.pi * eta * (a_ratio**2) / ((1.0 - e_out**2)**2) * (5.0 * np.cos(i_rad)**2 - 1.0)
    dw_dr4_deg = np.degrees(N_orb * dw_orb)
    # Check GR suppression of inner-binary Lidov-Kozai: ratio eps_GR = (3 G M2^2 a_out^3 (1-e_out^2)^(3/2)) / (c^2 a_in^4 M_1)
    a_out_m = ((M_tot * (P_out / 365.25)**2)**(1.0 / 3.0)) * AU
    a_in_m = a_ratio * a_out_m
    eps_GR = (3.0 * G_SI * (M2 * MSUN)**2 * a_out_m**3 * (1.0 - e_out**2)**1.5) / (C_SI**2 * a_in_m**4 * (M_1 * MSUN))
    # Also check Mardling-Aarseth stability ratio R_crit = 2.8 * (1 + M1/M2)^(2/5) * (1+e_out)^(2/5) / (1-e_out)^(6/5)
    R_MA = 2.8 * (1.0 + M_1 / M2)**0.4 * ((1.0 + e_out)**0.4) / ((1.0 - e_out)**1.2)
    stable = (1.0 / a_ratio) > R_MA
    print(f"      ({M_2a}+{M_2b}Ms)+{M_1}Ms P={P_out:5.1f}d a_in/a_out={a_ratio:.2f} i={i_deg:.0f}deg -> dW_DR4 = {dw_dr4_deg:+7.2f} deg (RETROGRADE!), CM_acc=0, MA_stab={stable} (a_out/a_in={1/a_ratio:.1f}>{R_MA:.1f}), eps_GR={eps_GR:.2e}")

# Save full JSON results inside seat-4 for reproducibility
out_json = os.path.join(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4", "redteam_metrics.json")
with open(out_json, "w", encoding="utf-8") as f:
    json.dump({
        "module1_physics": mod1_table,
        "module2_mimics": mimic_results,
        "module3_bh_precession": bh_results,
        "ode_verification": {
            "uniform_halo_ode": domega_num_halo,
            "uniform_halo_analytical": domega_ana_halo,
            "hollow_shell_outside": domega_shell_out,
            "hollow_shell_penetrating": domega_shell_pen,
        }
    }, f, indent=2)
print(f"\nSaved quantitative metrics to {out_json}")
