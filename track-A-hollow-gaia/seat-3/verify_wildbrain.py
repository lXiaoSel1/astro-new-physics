"""
Seat A3 (Blind Internal Wild-Brain) - First-Principles Numerical Verification
Track A: Hollow & Transparent Macroscopic Quantum Objects in Gaia DR4
CPU-only, <=4 threads, RAM < 2 GB.
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, minimize_scalar

# ============================================================================
# PART A: EXACT LENSING & ASTROMETRIC TOPOLOGY OF HOLLOW SHELLS VS MIMICS
# ============================================================================

def m_thin_shell(x, xs):
    """Exact projected cylindrical mass fraction m(x) for an infinitely thin spherical shell of radius xs."""
    ax = np.abs(x)
    out = np.ones_like(ax, dtype=float)
    mask = ax < xs
    out[mask] = 1.0 - np.sqrt(np.maximum(0.0, 1.0 - (ax[mask] / xs) ** 2))
    return out

def m_thick_shell(x, xs, delta):
    """
    Exact projected cylindrical mass fraction for a uniform-density hollow spherical shell
    with inner radius R_in = xs*(1 - delta/2) and outer radius R_out = xs*(1 + delta/2).
    For a uniform solid sphere of radius R:
        m_sphere(x; R) = 1 - (1 - (x/R)^2)^(3/2) for x < R, else 1.
    Volume-weighted difference gives exact hollow shell of thickness delta!
    """
    if delta <= 1e-12:
        return m_thin_shell(x, xs)
    Rin = xs * (1.0 - 0.5 * delta)
    Rout = xs * (1.0 + 0.5 * delta)
    ax = np.abs(x)
    def m_solid(R):
        res = np.ones_like(ax, dtype=float)
        mask = ax < R
        res[mask] = 1.0 - (np.maximum(0.0, 1.0 - (ax[mask] / R) ** 2)) ** 1.5
        return res
    vol_out = Rout ** 3
    vol_in = Rin ** 3
    return (vol_out * m_solid(Rout) - vol_in * m_solid(Rin)) / (vol_out - vol_in)

def m_plummer(x, xc):
    """Plummer sphere: rho(r) propto (1 + r^2/xc^2)^(-5/2) => m(x) = x^2 / (x^2 + xc^2)."""
    return (x ** 2) / (x ** 2 + xc ** 2)

def m_solid_sphere(x, xs):
    """Uniform solid sphere of radius xs."""
    return m_thick_shell(x, 0.5 * xs, 2.0)  # Rin=0, Rout=xs

def u_of_x(x, m_func):
    """Lens equation u(x) = x - m(x)/x (odd function of x)."""
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    nz = np.abs(x) > 1e-14
    # sign-preserving: m(|x|)/x
    out[nz] = x[nz] - m_func(np.abs(x[nz])) / x[nz]
    return out

def solve_all_images(u_val, m_func, x_max=20.0, n_grid=20001):
    """Find all roots x of u(x) = u_val along the 1D axis, plus their magnifications."""
    # Use dense non-uniform grid concentrated near 0 and lens scales
    x_pos = np.concatenate([
        np.linspace(0.0, 3.0, n_grid // 2),
        np.linspace(3.0, x_max, n_grid // 4)[1:]
    ])
    xg = np.concatenate([-x_pos[::-1][:-1], x_pos])
    ug = u_of_x(xg, m_func) - u_val
    # Find sign changes
    roots = []
    idx = np.where(ug[:-1] * ug[1:] <= 0.0)[0]
    for i in idx:
        a, b = xg[i], xg[i + 1]
        fa, fb = ug[i], ug[i + 1]
        if abs(fa) < 1e-14:
            r = a
        elif abs(fb) < 1e-14:
            r = b
        else:
            try:
                r = brentq(lambda t: float(u_of_x(np.array([t]), m_func)[0]) - u_val, a, b, xtol=1e-12)
            except Exception:
                continue
        if not any(abs(r - r0) < 1e-7 for r0 in roots):
            roots.append(r)

    # Compute exact magnification mu = 1 / | (u/x) * (du/dx) |
    mags = []
    valid_roots = []
    eps = 1e-7
    for r in roots:
        if abs(r) < 1e-9:
            # Central image at u=0
            du = (float(u_of_x(np.array([eps]), m_func)[0]) - float(u_of_x(np.array([-eps]), m_func)[0])) / (2 * eps)
            lam_t = du
            lam_r = du
        else:
            du = (float(u_of_x(np.array([r + eps]), m_func)[0]) - float(u_of_x(np.array([r - eps]), m_func)[0])) / (2 * eps)
            lam_t = u_val / r
            lam_r = du
        det = abs(lam_t * lam_r)
        if det < 1e-10:
            mu = 1e10
        else:
            mu = 1.0 / det
        valid_roots.append(r)
        mags.append(mu)
    return np.array(valid_roots), np.array(mags)

def lens_observables(u_arr, m_func, x_max=25.0):
    """Compute total magnification A(u), centroid shift delta(u), g(u)=delta(u)/u, n_img(u)."""
    A_arr = np.zeros_like(u_arr)
    delta_arr = np.zeros_like(u_arr)
    g_arr = np.zeros_like(u_arr)
    n_arr = np.zeros_like(u_arr, dtype=int)
    for i, uv in enumerate(u_arr):
        roots, mags = solve_all_images(uv, m_func, x_max=max(x_max, uv + 5.0))
        A = np.sum(mags)
        xbar = np.sum(mags * roots) / A if A > 0 else uv
        A_arr[i] = A
        delta_arr[i] = xbar - uv
        g_arr[i] = delta_arr[i] / uv if uv > 1e-12 else np.nan
        n_arr[i] = len(roots)
    return A_arr, delta_arr, g_arr, n_arr

def finite_source_bh_g(u_vals, rho, n_r=60, n_phi=120):
    """
    Exact 2D integration of flux-weighted astrometric centroid for a uniform disk source
    of dimensionless radius rho lensed by a Schwarzschild point-mass BH.
    """
    # Polar grid over the source disk centered at (u, 0)
    r_edges = np.linspace(0.0, rho, n_r + 1)
    r_mid = 0.5 * (r_edges[:-1] + r_edges[1:])
    dr = r_edges[1:] - r_edges[:-1]
    phi = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    dphi = 2.0 * np.pi / n_phi
    RR, PP = np.meshgrid(r_mid, phi, indexing='ij')
    W = RR * dr[:, None] * dphi

    g_out = np.zeros_like(u_vals)
    A_out = np.zeros_like(u_vals)
    area = np.pi * rho ** 2
    for idx, u0 in enumerate(u_vals):
        ux = u0 + RR * np.cos(PP)
        uy = RR * np.sin(PP)
        u2 = ux ** 2 + uy ** 2
        u = np.sqrt(np.maximum(u2, 1e-24))
        sq = np.sqrt(u2 + 4.0)
        # Point-mass A(u) and flux-weighted x-centroid contribution:
        # mu_+ x_+ + mu_- x_- = A(u) * (u + delta_BH(u)) * (ux/u)
        # Wait: A(u) = (u^2+2)/(u*sq), and x_cent_vec = vec(u) * (u^2+3)/(u^2+2)
        # Therefore A(u) * x_cent_x = (u^2+3)/(u*sq) * ux !
        # Check: at u->infty, (u^2+3)/(u*sq) -> 1, so A*x_cent_x -> ux.
        # At u->0: A = 2/(u*2) = 1/u, x_cent = 3/2 * u, A*x_cent = 3/2 (finite!).
        A_pt = (u2 + 2.0) / (u * sq)
        Ax_pt = (u2 + 3.0) / (u * sq) * ux
        num = np.sum(W * Ax_pt)
        den = np.sum(W * A_pt)
        A_out[idx] = den / area
        xbar = num / den
        g_out[idx] = (xbar - u0) / u0
    return A_out, g_out

print("=== PART A1: VERIFYING CONVEXITY / MONOTONICITY THEOREM FOR ALL MIMICS ===")
u_test = np.linspace(0.02, 5.0, 250)

# 1. Point-mass BH
g_bh = 1.0 / (u_test ** 2 + 2.0)
print(f"BH: max dg/du = {np.max(np.diff(g_bh)/np.diff(u_test)):+.6e} (strictly < 0 everywhere? {np.all(np.diff(g_bh) < 0)})")

# 2. Luminous-lens blended BH (f_L = 0.1, 0.5, 0.9)
A_bh = (u_test ** 2 + 2.0) / (u_test * np.sqrt(u_test ** 2 + 4.0))
for fL in [0.1, 0.5, 0.9]:
    beta = fL / (1.0 - fL)
    g_bl = (A_bh * g_bh + (beta / (1.0 + beta)) * (A_bh - 1.0)) / (A_bh + beta)
    print(f"Blended BH (f_L={fL}): strictly decreasing g(u)? {np.all(np.diff(g_bl) < 0)}, g(0.02)={g_bl[0]:.4f}, max dg/du={np.max(np.diff(g_bl)/np.diff(u_test)):+.4e}")

# 3. Finite-source BH (rho = 0.1, 0.5, 1.0, 2.0, 5.0)
u_fs = np.linspace(0.05, 5.0, 100)
for rho in [0.1, 0.5, 1.0, 2.0, 5.0]:
    A_fs, g_fs = finite_source_bh_g(u_fs, rho)
    is_mono = np.all(np.diff(g_fs) <= 1e-6)
    dip = 1.0 - g_fs[0] / np.max(g_fs)
    print(f"Finite-Source BH (rho={rho:.1f}): monotone decreasing? {is_mono}, g(0.05)={g_fs[0]:.4f}, max(g)={np.max(g_fs):.4f} at u={u_fs[np.argmax(g_fs)]:.2f}, dip={dip:.4f}, A(0.05)={A_fs[0]:.3f}")

# 4. Solid cores (Uniform sphere and Plummer sphere)
for xs in [0.5, 0.85, 1.2, 1.5, 2.0]:
    _, _, g_sol, n_sol = lens_observables(u_test, lambda x, xs=xs: m_solid_sphere(x, xs))
    mono = np.all(np.diff(g_sol) <= 1e-5)
    dip = 1.0 - g_sol[0] / np.max(g_sol)
    print(f"Uniform Solid Sphere (xs={xs:.2f}): max_imgs={np.max(n_sol)}, min_g={np.min(g_sol):.4f}, g(0.02)={g_sol[0]:.4f}, max_g={np.max(g_sol):.4f} at u={u_test[np.argmax(g_sol)]:.2f}, dip={dip:.4f}, mono={mono}")

for xc in [0.5, 0.85, 1.2, 1.5]:
    _, _, g_pl, n_pl = lens_observables(u_test, lambda x, xc=xc: m_plummer(x, xc))
    mono = np.all(np.diff(g_pl) <= 1e-5)
    dip = 1.0 - g_pl[0] / np.max(g_pl)
    print(f"Plummer Solid Core (xc={xc:.2f}): max_imgs={np.max(n_pl)}, min_g={np.min(g_pl):.4f}, g(0.02)={g_pl[0]:.4f}, max_g={np.max(g_pl):.4f} at u={u_test[np.argmax(g_pl)]:.2f}, dip={dip:.4f}, mono={mono}")

print("\n=== PART A2: HOLLOW SHELL TOPOLOGICAL PHASES (PHASE I, II, III) ===")
u_fine = np.linspace(0.01, 4.0, 400)
for xs in [0.5, 0.82, 0.90, 1.05, 1.25, 1.50, 2.00]:
    for delta in [0.005, 0.05, 0.20, 0.50]:
        A_s, del_s, g_s, n_s = lens_observables(u_fine, lambda x, xs=xs, d=delta: m_thick_shell(x, xs, d))
        g_min = np.min(g_s)
        g_max = np.max(g_s)
        u_at_gmax = u_fine[np.argmax(g_s)]
        u_at_gmin = u_fine[np.argmin(g_s)]
        dip = 1.0 - g_s[0] / g_max if g_max > 0 else np.nan
        print(f"Hollow Shell (xs={xs:.2f}, d={delta:.3f}): max_n={np.max(n_s)}, A_max={np.max(A_s):.2f}, "
              f"g(0.01)={g_s[0]:+.4f}, g_max={g_max:+.4f}@u={u_at_gmax:.2f}, g_min={g_min:+.4f}@u={u_at_gmin:.2f}, "
              f"HeartDip={dip*100:+.1f}%, AntiDefl(g<0)?={g_min < 0}")

# Check exact critical thickness delta_crit_dip where the Heart-Loop dip disappears for xs=1.5!
print("\n=== PART A3: CRITICAL SHELL THICKNESS FOR HEART-LOOP CONCAVITY (xs=1.5) ===")
for delta in [0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 1.1, 1.3, 1.5, 1.8, 2.0]:
    # Check analytically kappa(x) vs bar_kappa(x):
    # At x=0: kappa(0) = lim m(x)/x^2.
    # For thick shell: m(x) ~ (3/2) x^2 (Rout - Rin) / (Rout^3 - Rin^3) * ... wait:
    # Let's just evaluate g(u) at u=0.01 vs max g(u)
    A_s, del_s, g_s, n_s = lens_observables(u_fine, lambda x, d=delta: m_thick_shell(x, 1.5, d))
    dip = 1.0 - g_s[0] / np.max(g_s)
    print(f"  xs=1.5, delta={delta:.2f} (Rin/Rout={(1-delta/2)/(1+delta/2):.3f}): max_n={np.max(n_s)}, HeartDip={dip*100:+.2f}%, g(0)={g_s[0]:.4f}, g_max={np.max(g_s):.4f}@u={u_fine[np.argmax(g_s)]:.2f}")

# ============================================================================
# PART B: GRAVITATIONAL BILLIARD / FREE-DRIFT CHORD BINARY DYNAMICS
# ============================================================================
print("\n=== PART B: CHORD-KEPLER BINARY DYNAMICS (GAIA DR4 126 DARK COMPANIONS) ===")

def exact_chord_kepler(a_out, e_out, Rs, GM=1.0):
    """
    Exact analytical orbital parameters for a star with exterior Keplerian (a_out, e_out)
    penetrating a thin hollow spherical shell of radius Rs (r_peri_kep < Rs < r_apo_kep).
    """
    r_peri_kep = a_out * (1.0 - e_out)
    r_apo_kep = a_out * (1.0 + e_out)
    assert r_peri_kep < Rs < r_apo_kep, "Rs must lie between r_peri and r_apo"
    E = -GM / (2.0 * a_out)
    p_out = a_out * (1.0 - e_out ** 2)
    L = np.sqrt(GM * p_out)
    P_kep = 2.0 * np.pi * np.sqrt(a_out ** 3 / GM)

    # Exterior intersection true anomaly nu_s in (0, pi)
    cos_nus = (p_out / Rs - 1.0) / e_out
    nu_s = np.arccos(np.clip(cos_nus, -1.0, 1.0))

    # Eccentric anomaly E_s at Rs
    cos_Es = (1.0 - Rs / a_out) / e_out
    E_s = np.arccos(np.clip(cos_Es, -1.0, 1.0))

    # Exterior time spent outside Rs (from E_s to 2*pi - E_s):
    # t(E) = sqrt(a^3/GM) * (E - e sin E)
    t_to_Es = np.sqrt(a_out ** 3 / GM) * (E_s - e_out * np.sin(E_s))
    dt_out = P_kep - 2.0 * t_to_Es

    # Interior straight-line chord:
    v_in = np.sqrt(2.0 * (E + GM / Rs))
    r_peri_in = L / v_in  # actual closest approach > r_peri_kep!
    dphi_in = 2.0 * np.arccos(np.clip(r_peri_in / Rs, -1.0, 1.0))
    dt_in = 2.0 * np.sqrt(max(0.0, Rs ** 2 - r_peri_in ** 2)) / v_in

    # Total radial period & exact apsidal precession
    P_shell = dt_out + dt_in
    d_omega = dphi_in - 2.0 * nu_s  # strictly negative (retrograde!)

    # Peak velocity (clipped at v_in vs Keplerian v_peri_kep)
    v_peri_kep = np.sqrt(GM / a_out * (1.0 + e_out) / (1.0 - e_out))
    v_clip_frac = 1.0 - v_in / v_peri_kep

    return {
        "eta": (Rs - r_peri_kep) / r_peri_kep,
        "d_omega_rad": d_omega,
        "d_omega_deg": np.degrees(d_omega),
        "d_omega_asymp_deg": np.degrees(-2.0 * np.sqrt(2.0 * ((Rs - r_peri_kep) / r_peri_kep) / (e_out * (1.0 + e_out)))),
        "dt_in_frac": dt_in / P_shell,
        "P_ratio": P_shell / P_kep,
        "r_peri_in_ratio": r_peri_in / r_peri_kep,
        "v_clip_frac": v_clip_frac,
        "v_in": v_in,
        "v_peri_kep": v_peri_kep,
    }

print("Analytical Chord-Kepler results (a_out=1, e_out=0.5, r_peri_kep=0.5, r_apo=1.5):")
for eta in [1e-4, 1e-3, 1e-2, 0.05, 0.1, 0.25, 0.5, 1.0]:
    Rs = 0.5 * (1.0 + eta)
    res = exact_chord_kepler(1.0, 0.5, Rs)
    print(f"  eta={eta:7.4f} (Rs={Rs:.4f}): d_omega={res['d_omega_deg']:+7.2f} deg (asymp {res['d_omega_asymp_deg']:+7.2f} deg), "
          f"dt_in/P={res['dt_in_frac']*100:5.2f}%, P_sh/P_kep={res['P_ratio']:.5f}, v_clip={res['v_clip_frac']*100:5.2f}%")

# Compare hollow shell vs uniform solid sphere precession at shallow penetration!
def radial_precession_ode(a_out, e_out, Rs, m3d_func, GM=1.0):
    """Exact numerical orbit integration from apastron to apastron for any 3D M(r)/M."""
    r0 = a_out * (1.0 + e_out)
    v0 = np.sqrt(GM / a_out * (1.0 - e_out) / (1.0 + e_out))
    def rhs(t, y):
        rx, ry, vx, vy = y
        r = np.hypot(rx, ry)
        m_enc = m3d_func(r)
        ax = -GM * m_enc * rx / (r ** 3)
        ay = -GM * m_enc * ry / (r ** 3)
        return [vx, vy, ax, ay]
    def apo_event(t, y):
        # r dot v = 0 going from + to - (returning to apastron)
        return y[0] * y[2] + y[1] * y[3]
    apo_event.direction = -1
    apo_event.terminal = False
    P_kep = 2.0 * np.pi * np.sqrt(a_out ** 3 / GM)
    sol = solve_ivp(rhs, [0, 1.5 * P_kep], [r0, 0.0, 0.0, v0],
                    events=apo_event, rtol=1e-11, atol=1e-13, max_step=P_kep / 2000.0)
    # Find first apastron event after t > 0.1 * P_kep
    for te, ye in zip(sol.t_events[0], sol.y_events[0]):
        if te > 0.2 * P_kep:
            phi = np.arctan2(ye[1], ye[0])
            # Total angle is near 2*pi + phi (wait: unwrap!)
            # Compute unwrapped angle from trajectory up to te
            mask = sol.t <= te
            ang = np.unwrap(np.arctan2(sol.y[1, mask], sol.y[0, mask]))
            d_omega = (ang[-1] - ang[0]) - 2.0 * np.pi
            # Refine with ye
            phi_end = np.arctan2(ye[1], ye[0])
            # Match branch to ang[-1]
            k = np.round((ang[-1] - phi_end) / (2.0 * np.pi))
            d_omega = (phi_end + 2.0 * np.pi * k) - 2.0 * np.pi
            return te, d_omega
    return np.nan, np.nan

print("\nNumerical ODE Check: Hollow Thin/Thick Shell vs Uniform Solid Sphere (e=0.5, a=1, r_peri=0.5):")
for eta in [0.005, 0.02, 0.05, 0.15]:
    Rs = 0.5 * (1.0 + eta)
    # Exact analytical thin shell
    ana = exact_chord_kepler(1.0, 0.5, Rs)
    # Thick hollow shell (delta = 0.05 around Rs, wait: outer radius = Rs for fair grazing comparison!)
    # Let's define outer radius R_out = Rs, inner radius R_in = Rs*(1 - frac_thick)
    def m3d_hollow(r, Rout=Rs, fth=0.05):
        Rin = Rout * (1.0 - fth)
        if r >= Rout: return 1.0
        if r <= Rin: return 0.0
        return (r**3 - Rin**3) / (Rout**3 - Rin**3)
    def m3d_solid(r, Rout=Rs):
        if r >= Rout: return 1.0
        return (r / Rout) ** 3
    P_h, dw_h = radial_precession_ode(1.0, 0.5, Rs, m3d_hollow)
    P_s, dw_s = radial_precession_ode(1.0, 0.5, Rs, m3d_solid)
    print(f"  eta={eta:.3f}: ThinAna={ana['d_omega_deg']:+7.3f} deg | Hollow(5% thick)={np.degrees(dw_h):+7.3f} deg | SolidSphere={np.degrees(dw_s):+7.3f} deg | Ratio(Hollow/Solid)={dw_h/dw_s:.2f}")

# Check Gaia DR4 realistic numbers!
print("\n=== PART C: GAIA DR4 REALISTIC SIGNAL AMPLITUDE CHECK ===")
# Microlensing: M = 10 M_sun, D_L = 2 kpc, D_S = 8 kpc
G = 6.6743e-11
Msun = 1.9885e30
c = 2.99792458e8
pc = 3.08567758e16
AU = 1.495978707e11
mas_per_rad = 180.0 / np.pi * 3600.0 * 1000.0

for M_msun, DL_kpc, DS_kpc in [(3.0, 2.0, 8.0), (10.0, 2.0, 8.0), (30.0, 3.0, 8.0)]:
    DL = DL_kpc * 1e3 * pc
    DS = DS_kpc * 1e3 * pc
    thetaE_rad = np.sqrt(4.0 * G * M_msun * Msun / c**2 * (1.0/DL - 1.0/DS))
    thetaE_mas = thetaE_rad * mas_per_rad
    RE_AU = thetaE_rad * DL / AU
    # Typical relative proper motion mu_rel = 5 mas/yr => t_E
    mu_rel = 5.0 # mas/yr
    tE_days = (thetaE_mas / mu_rel) * 365.25
    # Heart-loop peak-to-valley perpendicular astrometric amplitude for xs = 1.3, u0 = 0.5:
    # Delta_theta_perp(rim) - Delta_theta_perp(0) ~ u0 * (g_max - g_0) * thetaE
    # For xs=1.3, g_max ~ 0.65, g_0 ~ 0.42 -> delta_g ~ 0.23; for u0=0.7 -> 0.16 * thetaE
    heart_amp_mas = 0.18 * thetaE_mas
    # Anti-deflection jump for xs = 0.85: (xs + 1/xs) * thetaE ~ 2.03 * thetaE
    whiplash_mas = 2.03 * thetaE_mas
    print(f"Microlens M={M_msun:4.1f} Msun, DL={DL_kpc:.0f}kpc, DS={DS_kpc:.0f}kpc: "
          f"theta_E={thetaE_mas:.2f} mas, R_E={RE_AU:.2f} AU, t_E={tE_days:.0f} d, "
          f"HeartDip_amp~{heart_amp_mas:.2f} mas, Whiplash_jump~{whiplash_mas:.2f} mas (Gaia sigma_AL~0.1 mas!)")

# Dark-companion binary (Gaia BH1-like & BH3-like)
for name, M_dark, m_star, a_AU, e, dist_pc in [
    ("Gaia-BH1-like", 9.6, 0.93, 1.4, 0.45, 480.0),
    ("Gaia-BH2-like", 8.9, 1.07, 4.96, 0.52, 1160.0),
    ("Gaia-BH3-like", 32.7, 0.76, 16.5, 0.73, 590.0),
]:
    Mtot = M_dark + m_star
    P_yr = np.sqrt(a_AU**3 / Mtot)
    a_star_AU = a_AU * (M_dark / Mtot)
    a_star_mas = (a_star_AU / dist_pc) * 1000.0
    r_peri_AU = a_AU * (1.0 - e)
    # Suppose hollow shell with shallow penetration eta = 0.02 (Rs = 1.02 * r_peri)
    res = exact_chord_kepler(a_AU, e, r_peri_AU * 1.02)
    # Sky displacement from 1-orbit apsidal shift d_omega ~ a_star_mas * e * |d_omega|
    astro_shift_mas = a_star_mas * e * abs(res["d_omega_rad"])
    # Velocity clipping in km/s:
    v_scale_kms = np.sqrt(G * Mtot * Msun / (a_AU * AU)) / 1000.0
    dv_clip_kms = (res["v_peri_kep"] - res["v_in"]) * np.sqrt(G * Mtot * Msun / AU) / 1000.0 * (M_dark / Mtot)
    # Wait: res["v_peri_kep"] used a_out = a_AU and GM=1, so unit of v is sqrt(GM_tot / AU)!
    # Check: v_in = sqrt(2(E + 1/Rs)) with E=-1/(2 a_AU), so unit is sqrt(GM/AU). Correct!
    dt_chord_days = res["dt_in_frac"] * P_yr * 365.25
    print(f"{name}: P={P_yr:.2f}yr, a_star={a_star_mas:.2f}mas, r_peri={r_peri_AU:.2f}AU | "
          f"eta=2% => d_omega={res['d_omega_deg']:+.1f}deg/orb, chord={dt_chord_days:.1f}d, "
          f"1-orb astrom shift={astro_shift_mas:.2f}mas, RV clip={dv_clip_kms:.2f}km/s!")
