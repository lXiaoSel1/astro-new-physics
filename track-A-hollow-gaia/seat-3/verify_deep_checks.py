"""
Seat A3 (Blind Internal Wild-Brain) - Deep Adversarial & Mock Gaia DR4 Checks
CPU-only, <=4 threads, RAM < 2 GB.
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, least_squares

# ----------------------------------------------------------------------------
# 1. Exact Singularity-Free Finite-Source BH + Luminous-Lens Blending Check
# ----------------------------------------------------------------------------
def finite_source_bh_exact(u0, rho):
    """
    Exact 2D integration over disk |u - u0 e_x| < rho using polar coords centered AT THE LENS (r, theta)
    so the 1/r singularity at r=0 is analytically cancelled by the Jacobian r dr dtheta!
    """
    # For a given r >= 0, what angles theta lie inside the disk (r cos th - u0)^2 + (r sin th)^2 <= rho^2?
    # r^2 - 2 r u0 cos th + u0^2 <= rho^2 => cos th >= (r^2 + u0^2 - rho^2) / (2 r u0)
    r_min = max(0.0, u0 - rho)
    r_max = u0 + rho
    def integrand_A(r):
        if r == 0.0:
            return 0.0
        c = (r*r + u0*u0 - rho*rho) / (2.0 * r * u0)
        if c <= -1.0:
            th_max = np.pi
        elif c >= 1.0:
            return 0.0
        else:
            th_max = np.arccos(c)
        # Integrand: r * A_pt(r) * 2 * th_max, where r * A_pt(r) = (r^2 + 2) / sqrt(r^2 + 4) (FINITE at r=0!)
        return (r*r + 2.0) / np.sqrt(r*r + 4.0) * (2.0 * th_max)

    def integrand_Ax(r):
        if r == 0.0:
            return 0.0
        c = (r*r + u0*u0 - rho*rho) / (2.0 * r * u0)
        if c <= -1.0:
            # int_{-pi}^{pi} cos(th) dth = 0!
            return 0.0
        elif c >= 1.0:
            return 0.0
        else:
            th_max = np.arccos(c)
        # int_{-th_max}^{th_max} cos(th) dth = 2 sin(th_max)
        # r * (Ax_pt / cos th) = r * (r^2+3)/(r*sqrt(r^2+4)) * r ... WAIT!
        # Check: Ax_pt = (r^2+3)/(r*sqrt(r^2+4)) * (r cos th) = (r^2+3)/sqrt(r^2+4) * cos th!
        # Multiply by Jacobian r: r * (r^2+3)/sqrt(r^2+4) * cos th!
        return r * (r*r + 3.0) / np.sqrt(r*r + 4.0) * (2.0 * np.sin(th_max))

    pts = [abs(rho - u0)] if r_min < abs(rho - u0) < r_max else None
    den, _ = quad(integrand_A, r_min, r_max, points=pts, epsabs=1e-11, epsrel=1e-11, limit=200)
    num, _ = quad(integrand_Ax, r_min, r_max, points=pts, epsabs=1e-11, epsrel=1e-11, limit=200)
    area = np.pi * rho * rho
    A_fs = den / area
    xbar = num / den
    g_fs = (xbar - u0) / u0
    return A_fs, g_fs

print("=== CHECK 1: SINGULARITY-FREE FINITE-SOURCE BH + BLENDING INVARIANT TEST ===")
for rho in [0.1, 0.5, 1.0, 2.0, 5.0]:
    A0, g0 = finite_source_bh_exact(1e-3, rho)
    # Check blended with fL = 0.0, 0.3, 0.6, 0.8
    # Note: observed wing theta_E_app = (1 - fL) * theta_E!
    # So the observer normalizing delta_theta by the WING-inferred theta_E_app measures:
    # g_obs(u) = g_blend(u) / (1 - fL)!
    out = []
    for fL in [0.0, 0.4, 0.7]:
        beta = fL / (1.0 - fL)
        A_obs = (A0 + beta) / (1.0 + beta)
        g_blend = (A0 * g0 + (beta / (1.0 + beta)) * (A0 - 1.0)) / (A0 + beta)
        g_obs_wingnorm = g_blend / (1.0 - fL)  # normalized by apparent wing theta_E!
        inv_ratio = (1.0 + g_obs_wingnorm) ** 2 / A_obs
        out.append(f"fL={fL:.1f}: A_obs={A_obs:.2f}, g_norm={g_obs_wingnorm:+.3f}, (1+g)^2/A={inv_ratio:.3f}")
    print(f"  rho={rho:.1f} (A_FS={A0:.3f}, g_FS={g0:+.4f}): " + " | ".join(out))

# ----------------------------------------------------------------------------
# 2. Smooth C^infty Hollow Boson Star (ell=1: rho ~ r^2 exp(-r^2/r0^2))
# ----------------------------------------------------------------------------
print("\n=== CHECK 2: SMOOTH C^INFTY HOLLOW BOSON STAR (rho ~ r^(2n) exp(-r^2/r0^2)) ===")
# For rho(r) = C * (r/r0)^2 * exp(-r^2/r0^2):
# Total mass M = 4 pi C int_0^inf r^4/r0^2 exp(-r^2/r0^2) dr = 4 pi C r0^3 * (3 sqrt(pi)/8) = (3/2) pi^(3/2) C r0^3
# Surface density Sigma(x) = C r0 sqrt(pi) (x^2/r0^2 + 1/2) exp(-x^2/r0^2)
# Projected mass m(x) = (1/M) int_0^x 2 pi x' Sigma(x') dx'
# Let s = x^2/r0^2:
# int_0^s (t + 1/2) e^{-t} dt = [-t e^{-t} - (3/2) e^{-t}]_0^s = 3/2 - (s + 3/2) e^{-s}
# Divide by 3/2: m(x) = 1 - (1 + (2/3) x^2/r0^2) exp(-x^2/r0^2)!
# Check: as s->0, m(x) ~ 1 - (1 + 2s/3)(1 - s + s^2/2) = s/3 + s^2/6 + ...
# => kappa(0) = lim m(x)/x^2 = 1/(3 r0^2)!
# And for n=2 (rho ~ r^4 exp(-r^2/r0^2)):
# Total mass M = 4 pi C r0^3 * (15 sqrt(pi)/16) = (15/4) pi^(3/2) C r0^3
# Sigma(x) = C r0 sqrt(pi) (s^2 + s + 3/4) e^{-s}
# int_0^s (t^2 + t + 3/4) e^{-t} dt = 15/4 - (s^2 + 3s + 15/4) e^{-s}
# m(x) = 1 - (1 + (4/5) s + (4/15) s^2) e^{-s}!
# Check s->0: m(x) ~ s/5 + (2/15) s^2 => kappa(0) = 1/(5 r0^2)!

def m_boson_n1(x, r0):
    s = (x / r0) ** 2
    return 1.0 - (1.0 + (2.0 / 3.0) * s) * np.exp(-s)

def m_boson_n2(x, r0):
    s = (x / r0) ** 2
    return 1.0 - (1.0 + 0.8 * s + (4.0 / 15.0) * s * s) * np.exp(-s)

for name, mfunc, r0 in [("Boson n=1 (r^2 e^-r^2), r0=1.2", m_boson_n1, 1.2),
                        ("Boson n=1 (r^2 e^-r^2), r0=1.5", m_boson_n1, 1.5),
                        ("Boson n=2 (r^4 e^-r^2), r0=1.2", m_boson_n2, 1.2),
                        ("Boson n=2 (r^4 e^-r^2), r0=1.5", m_boson_n2, 1.5)]:
    x_grid = np.linspace(1e-4, 6.0, 20000)
    u_grid = x_grid - mfunc(x_grid, r0) / x_grid
    # Check if single-valued (sub-critical)
    mono_u = np.all(np.diff(u_grid) > 0)
    g_grid = (x_grid - u_grid) / u_grid
    # Magnification A = 1 / ((u/x) * du/dx)
    du_dx = np.gradient(u_grid, x_grid)
    A0 = 1.0 / (du_dx[0] ** 2)
    g0 = g_grid[0]
    gmax = np.max(g_grid)
    umax = u_grid[np.argmax(g_grid)]
    dip = 1.0 - g0 / gmax
    print(f"  {name}: single-image={mono_u}, A(0)={A0:.4f}, (1+g0)^2={(1+g0)**2:.4f}, g(0)={g0:.4f}, g_max={gmax:.4f}@u={umax:.2f}, HeartDip={dip*100:.1f}%")

# ----------------------------------------------------------------------------
# 3. Binary-Lens Mimic Test: Collinearity Violation C(t) = (Delta_theta x u_hat)
# ----------------------------------------------------------------------------
print("\n=== CHECK 3: EQUAL-MASS BINARY LENS MIMIC (COLLINEARITY VIOLATION TEST) ===")
# Equal-mass binary (q=1, m1=m2=0.5) at z1 = +i*s/2, z2 = -i*s/2 (on y-axis).
# Complex lens equation: zeta = z - 0.5/(z_bar - (-i s/2)) - 0.5/(z_bar - (+i s/2))
#                             = z - z_bar / (z_bar^2 + s^2/4)
# Wait: check! 1/(z_bar - i s/2) + 1/(z_bar + i s/2) = 2 z_bar / (z_bar^2 + s^2/4).
# With masses 0.5 each: zeta = z - z_bar / (z_bar^2 + s^2/4).
# Let's solve for ALL roots z for a given complex source position zeta = tau + i*u0
# using the standard Witt (1990) 5th-degree polynomial!
def solve_equal_binary(zeta, s):
    """Exact 5th-degree polynomial solver for equal-mass binary at +-i*s/2."""
    # zeta = z - z_bar / (z_bar^2 + a), a = s^2/4
    # z_bar = zeta_bar + z / (z^2 + a)
    # Substitute z_bar into zeta equation:
    # zeta = z - (zeta_bar + z/(z^2+a)) / ((zeta_bar + z/(z^2+a))^2 + a)
    # Multiply through by D = (zeta_bar (z^2+a) + z)^2 + a (z^2+a)^2:
    # (z - zeta) * [ (zeta_bar (z^2+a) + z)^2 + a (z^2+a)^2 ] - (z^2+a) * (zeta_bar (z^2+a) + z) = 0
    a = 0.25 * s * s
    zb = np.conj(zeta)
    # Build polynomials in z using numpy.poly1d (highest power first)
    p_z = np.poly1d([1.0, 0.0])
    p_z2a = np.poly1d([1.0, 0.0, a])
    p_num = np.poly1d([zb]) * p_z2a + p_z
    p_den = p_num * p_num + a * p_z2a * p_z2a
    poly = (p_z - np.poly1d([zeta])) * p_den - p_z2a * p_num
    cand = np.roots(poly)
    roots = []
    mags = []
    for z in cand:
        z_bar = np.conj(z)
        res = z - z_bar / (z_bar * z_bar + a) - zeta
        if abs(res) < 1e-7:
            # Avoid duplicates
            if any(abs(z - r0) < 1e-6 for r0 in roots):
                continue
            # Jacobian: det J = 1 - |d zeta / d z_bar|^2
            # d/dz_bar [ - z_bar / (z_bar^2 + a) ] = - (a - z_bar^2) / (z_bar^2 + a)^2
            dzeta_dzbar = (z_bar * z_bar - a) / ((z_bar * z_bar + a) ** 2)
            detJ = abs(1.0 - abs(dzeta_dzbar) ** 2)
            mu = 1.0 / max(detJ, 1e-12)
            roots.append(z)
            mags.append(mu)
    roots = np.array(roots)
    mags = np.array(mags)
    A = np.sum(mags)
    z_cent = np.sum(mags * roots) / A
    dtheta = z_cent - zeta
    return A, dtheta, len(roots)

for s in [1.5, 2.5]:
    for u0 in [0.3, 0.6]:
        taus = np.linspace(-4.0, 4.0, 161)
        dth_par = []
        dth_perp = []
        C_twist = []
        A_list = []
        for tau in taus:
            zeta = tau + 1j * u0
            A, dt, nimg = solve_equal_binary(zeta, s)
            dth_par.append(dt.real)
            dth_perp.append(dt.imag)
            # Collinearity violation: (dtheta x u_hat) = (dth_par * u0 - dth_perp * tau) / |u|
            u_mag = np.hypot(tau, u0)
            C_twist.append((dt.real * u0 - dt.imag * tau) / u_mag)
            A_list.append(A)
        dth_perp = np.array(dth_perp)
        C_twist = np.array(C_twist)
        max_perp = np.max(np.abs(dth_perp))
        max_C = np.max(np.abs(C_twist))
        # Check if dth_perp dips at tau=0
        mid = len(taus) // 2
        print(f"  Binary s={s:.1f}, u0={u0:.1f}: dth_perp(0)={dth_perp[mid]:+.4f}, max(dth_perp)={np.max(dth_perp):+.4f}, "
              f"max|Twist C|={max_C:.4f} (Twist/Perp ratio = {max_C/max_perp*100:.1f}%!! Hollow shell = 0.0%!)")

# ----------------------------------------------------------------------------
# 4. Mock Gaia DR4 66-Month Observation & Delta-Chi^2 (Microlensing Heart-Loop)
# ----------------------------------------------------------------------------
print("\n=== CHECK 4: MOCK GAIA DR4 66-MONTH MICROLENSING HEART-LOOP DELTA-CHI^2 ===")
rng = np.random.default_rng(42)
# Scenario: M = 10 Msun, DL = 2 kpc, DS = 8 kpc => theta_E = 5.53 mas, t_E = 400 d
# Hollow shell: xs = 1.35, delta = 0.15 (thick enough to have NO narrow caustic spikes if we want pure Heart-Loop, wait: check!)
# Trajectory: u0 = 0.55, 80 Gaia epochs over 66 months = 2008 days, sigma_AL = 0.10 mas (typical G~14-15 Gaia epoch!)
theta_E_true = 5.53  # mas
t_E_true = 400.0     # days
t0_true = 1000.0
u0_true = 0.55
xs_true = 1.50
delta_true = 0.35    # R_in/R_out = 0.702 (thick smooth shell, 1 image everywhere! NO lucky caustic needed!)

def m_thick_shell_scalar(x, xs, delta):
    Rin = xs * (1.0 - 0.5 * delta)
    Rout = xs * (1.0 + 0.5 * delta)
    ax = np.abs(x)
    def ms(R):
        return np.where(ax < R, 1.0 - (np.maximum(0.0, 1.0 - (ax / R) ** 2)) ** 1.5, 1.0)
    return (Rout**3 * ms(Rout) - Rin**3 * ms(Rin)) / (Rout**3 - Rin**3)

# Build exact lookup table for xs=1.35, delta=0.25
xg_lk = np.linspace(1e-6, 12.0, 30000)
ug_lk = xg_lk - m_thick_shell_scalar(xg_lk, xs_true, delta_true) / xg_lk
assert np.all(np.diff(ug_lk) > 0), "Expected single-image thick shell!"
dudx_lk = np.gradient(ug_lk, xg_lk)
A_lk = 1.0 / ((ug_lk / xg_lk) * dudx_lk)
dth_lk = xg_lk - ug_lk

# 80 Gaia epochs spanning [0, 2008] days
t_ep = np.sort(rng.uniform(0.0, 2008.0, 80))
tau_ep = (t_ep - t0_true) / t_E_true
u_ep = np.hypot(tau_ep, u0_true)

A_true_ep = np.interp(u_ep, ug_lk, A_lk)
dth_mag_ep = theta_E_true * np.interp(u_ep, ug_lk, dth_lk)
dth_par_true = dth_mag_ep * (tau_ep / u_ep)
dth_perp_true = dth_mag_ep * (u0_true / u_ep)

# Simulate noisy Gaia astrometry (sigma_AL = 0.10 mas, 2D effective per-epoch or 1D AL scan angles)
# Use random scan angles psi_i and 1D along-scan (AL) astrometry + photometry (sigma_mag = 0.01 mag)!
psi_ep = rng.uniform(0.0, np.pi, len(t_ep))
sigma_AL = 0.10  # mas
sigma_A = 0.01 * A_true_ep  # ~1% photometry
y_AL_true = dth_par_true * np.cos(psi_ep) + dth_perp_true * np.sin(psi_ep)
# Evaluate noiseless (Asimov expected Delta chi^2) for fitting a Point-Mass BH (free theta_E, u0, t0, t_E, f_bl)!
def bh_resid_joint(params):
    thE, u0, t0, tE, fS = params
    tau = (t_ep - t0) / tE
    u = np.hypot(tau, u0)
    # Blended photometry A_obs = fS * A_BH + (1 - fS)
    A_bh = (u*u + 2.0) / (u * np.sqrt(u*u + 4.0))
    A_mod = fS * A_bh + (1.0 - fS)
    # Luminous-lens blended astrometry (beta = (1-fS)/fS)
    beta = (1.0 - fS) / max(fS, 1e-6)
    g_bh = 1.0 / (u*u + 2.0)
    g_mod = (A_bh * g_bh + (beta / (1.0 + beta)) * (A_bh - 1.0)) / (A_bh + beta)
    dth_par_m = thE * g_mod * tau
    dth_perp_m = thE * g_mod * u0
    y_AL_m = dth_par_m * np.cos(psi_ep) + dth_perp_m * np.sin(psi_ep)
    res_AL = (y_AL_m - y_AL_true) / sigma_AL
    res_A = (A_mod - A_true_ep) / sigma_A
    return np.concatenate([res_AL, res_A])

def bh_resid_astro_only(params):
    thE, u0, t0, tE, fS = params
    tau = (t_ep - t0) / tE
    u = np.hypot(tau, u0)
    A_bh = (u*u + 2.0) / (u * np.sqrt(u*u + 4.0))
    beta = (1.0 - fS) / max(fS, 1e-6)
    g_bh = 1.0 / (u*u + 2.0)
    g_mod = (A_bh * g_bh + (beta / (1.0 + beta)) * (A_bh - 1.0)) / (A_bh + beta)
    y_AL_m = thE * g_mod * (tau * np.cos(psi_ep) + u0 * np.sin(psi_ep))
    return (y_AL_m - y_AL_true) / sigma_AL

fit_astro = least_squares(bh_resid_astro_only, [5.5, 0.6, 1000.0, 400.0, 0.9], bounds=([0.1, 0.01, 500, 50, 0.05], [50, 5.0, 1500, 2000, 1.0]))
fit_joint = least_squares(bh_resid_joint, [5.5, 0.6, 1000.0, 400.0, 0.9], bounds=([0.1, 0.01, 500, 50, 0.05], [50, 5.0, 1500, 2000, 1.0]))

print(f"  True thick hollow shell (xs={xs_true:.2f}, delta={delta_true:.2f}, theta_E={theta_E_true:.2f} mas, u0={u0_true:.2f}): A(u0)={np.interp(u0_true, ug_lk, A_lk):.3f}, max(dth_perp)={np.max(dth_perp_true):.2f} mas, dth_perp(t0)={np.min(dth_perp_true[np.abs(tau_ep)<0.2]):.2f} mas")
print(f"  Asimov Delta-chi^2 vs Best-Fit Blended BH (ASTROMETRY ONLY, 80 AL epochs @ 0.1 mas): {np.sum(fit_astro.fun**2):.1f}")
print(f"  Asimov Delta-chi^2 vs Best-Fit Blended BH (JOINT ASTROM + PHOTOM):                   {np.sum(fit_joint.fun**2):.1f}")

# ----------------------------------------------------------------------------
# 5. Mock Gaia DR4 66-Month Binary Residual (Chord-Kepler vs Static Kepler Fit)
# ----------------------------------------------------------------------------
print("\n=== CHECK 5: MOCK GAIA DR4 66-MONTH CHORD-KEPLER BINARY DELTA-CHI^2 ===")
# Gaia BH2-like binary: M_dark=9.0 Msun, m_star=1.0 Msun, a_out=4.5 AU, e_out=0.5, d=1000 pc => P=3.02 yr (1.82 orbits in 66 mo!)
# Hollow shell with TINY 0.5% penetration (eta=0.005, Rs = 1.005 * r_peri) AND 2% penetration (eta=0.02)!
# Integrate exact 2D orbit (using smooth 0.5% shell thickness for ODE) over 66 months = 5.5 yr!
Mtot = 10.0
a_out = 4.5  # AU
e_out = 0.50
dist_pc = 1000.0
P_yr = np.sqrt(a_out**3 / Mtot)  # yr
GM_AU_yr = 4.0 * np.pi**2 * Mtot  # AU^3 / yr^2
r_peri = a_out * (1.0 - e_out)
r_apo = a_out * (1.0 + e_out)
a_star_mas = (a_out * (9.0 / 10.0) / dist_pc) * 1000.0  # 4.05 mas

t_obs_yr = np.linspace(0.0, 5.5, 80)  # 66 months, 80 Gaia epochs
psi_b = rng.uniform(0.0, np.pi, len(t_obs_yr))

for eta in [0.002, 0.005, 0.02]:
    Rs = r_peri * (1.0 + eta)
    # Start near apastron at t=0
    v_apo = np.sqrt(GM_AU_yr / a_out * (1.0 - e_out) / (1.0 + e_out))
    def m3d_sh(r):
        Rin = Rs * 0.995
        if r >= Rs: return 1.0
        if r <= Rin: return 0.0
        return (r**3 - Rin**3) / (Rs**3 - Rin**3)
    def rhs(t, y):
        rx, ry, vx, vy = y
        r = np.hypot(rx, ry)
        fac = -GM_AU_yr * m3d_sh(r) / (r**3)
        return [vx, vy, fac * rx, fac * ry]
    sol = solve_ivp(rhs, [0.0, 5.5], [r_apo, 0.0, 0.0, v_apo], t_eval=t_obs_yr, rtol=1e-11, atol=1e-13, max_step=0.002)
    # Star position in mas (face-on for clean benchmark): x_star = -(M_dark/Mtot) * r / dist_pc * 1000
    scale = (9.0 / 10.0) / dist_pc * 1000.0
    xs_true = -sol.y[0] * scale
    ys_true = -sol.y[1] * scale
    y_AL_b = xs_true * np.cos(psi_b) + ys_true * np.sin(psi_b)

    # Fit a STATIC Keplerian ellipse + linear proper motion & offset (8 free params: a_s, e, P, T0, omega, x0, y0, mux, muy)!
    def kepler_resid(p):
        a_s, e, P, T0, om, x0, y0, mux, muy = p
        M_anom = 2.0 * np.pi * (t_obs_yr - T0) / P
        # Solve Kepler's equation E - e sin E = M
        E = M_anom.copy()
        for _ in range(8):
            E = E - (E - e * np.sin(E) - M_anom) / (1.0 - e * np.cos(E))
        X = a_s * (np.cos(E) - e)
        Y = a_s * np.sqrt(1.0 - e*e) * np.sin(E)
        co, so = np.cos(om), np.sin(om)
        xm = x0 + mux * t_obs_yr + (co * X - so * Y)
        ym = y0 + muy * t_obs_yr + (so * X + co * Y)
        ym_AL = xm * np.cos(psi_b) + ym * np.sin(psi_b)
        return (ym_AL - y_AL_b) / 0.10  # sigma_AL = 0.10 mas

    p0 = [a_star_mas, e_out, P_yr, 0.5 * P_yr, np.pi, 0.0, 0.0, 0.0, 0.0]
    res_k = least_squares(kepler_resid, p0, bounds=([0.5, 0.01, 0.5, -5.0, -2*np.pi, -50, -50, -20, -20],
                                                    [50.0, 0.95, 20.0, 5.0, 2*np.pi, 50, 50, 20, 20]))
    chi2 = np.sum(res_k.fun**2)
    rms_mas = np.sqrt(np.mean((res_k.fun * 0.10)**2))
    print(f"  BH2-like (a={a_out}AU, e={e_out}, P={P_yr:.2f}yr, a_star={a_star_mas:.2f}mas) eta={eta*100:.1f}%: "
          f"Static-Kepler fit Delta-chi^2 = {chi2:8.1f}, RMS residual = {rms_mas:.3f} mas (fitted P={res_k.x[2]:.3f}yr, e={res_k.x[1]:.3f})")
