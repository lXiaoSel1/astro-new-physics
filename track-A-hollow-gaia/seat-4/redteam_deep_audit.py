"""
Seat A4 (Blind Red Team Adversary) — Standalone Deep Audit Module:
  1. 30-seed Gaia DR4 scanning-law Monte Carlo for Hollow Shell vs PSPL/FSPL
  2. Exact 2L1S (Binary Lens, 5th-degree Witt polynomial) photometry + astrometry mimic fit
  3. Solid Dilute Boson Star (Schive soliton core) lensing vs FSPL degeneracy test
  4. Full 13-parameter Gaia DR4 astrometric Fisher matrix (5 astrom + 8 precessing orbit params)
  5. Long-lived Mardling-Aarseth-stable polar inner BH-BH binary retrograde mimic scan
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import numpy as np
from scipy.optimize import brentq, minimize
from scipy.integrate import quad
import json

G_SI = 6.67430e-11
C_SI = 2.99792458e8
MSUN = 1.98847e30
AU = 1.495978707e11
PC = 3.085677581491367e16
DAY = 86400.0
YEAR = 365.25 * DAY
T_DR4_DAYS = 66.0 * 30.4375  # 2008.875 days

print("=" * 80)
print("SEAT A4 DEEP AUDIT: 2L1S, 30-SEED GAIA MC, SOLID BOSON STAR, & 13-PARAM FISHER")
print("=" * 80)

# --- Standalone Lens Helpers ---
def enclosed_mass_thick_shell(x, r_out, frac_in):
    x = np.abs(x)
    r_in = frac_in * r_out
    m_out = np.where(x < r_out, 1.0 - np.maximum(0.0, 1.0 - (x / r_out)**2)**1.5, 1.0)
    m_in = np.where(x < r_in, 1.0 - np.maximum(0.0, 1.0 - (x / r_in)**2)**1.5, 1.0)
    return (m_out - (frac_in**3) * m_in) / (1.0 - frac_in**3)

def dm_dx_thick_shell(x, r_out, frac_in):
    x = np.abs(x)
    r_in = frac_in * r_out
    dm_out = np.where(x < r_out, 3.0 * (x / r_out**2) * np.sqrt(np.maximum(0.0, 1.0 - (x / r_out)**2)), 0.0)
    dm_in = np.where(x < r_in, 3.0 * (x / r_in**2) * np.sqrt(np.maximum(0.0, 1.0 - (x / r_in)**2)), 0.0)
    return (dm_out - (frac_in**3) * dm_in) / (1.0 - frac_in**3)

def solve_circular_lens(y_arr, m_func, dm_func, r_scale):
    y_arr = np.atleast_1d(np.asarray(y_arr, dtype=float))
    x_max = max(float(np.max(np.abs(y_arr))) + 3.0, r_scale + 3.0)
    pts = [
        np.linspace(-x_max, x_max, 1201),
        np.linspace(-r_scale * 1.25, r_scale * 1.25, 1201),
    ]
    x_grid = np.unique(np.concatenate(pts))
    x_grid = x_grid[np.abs(x_grid) > 1e-10]
    m_grid = m_func(x_grid)
    y_grid = x_grid - np.sign(x_grid) * m_grid / np.abs(x_grid)

    def f_y(x):
        if abs(x) < 1e-12:
            return 0.0
        return x - np.sign(x) * float(m_func(abs(x))) / abs(x)

    A_out = np.zeros_like(y_arr)
    dc_out = np.zeros_like(y_arr)
    for idx, y0 in enumerate(y_arr):
        y_abs = max(abs(y0), 1e-8)
        diff = y_grid - y_abs
        scs = np.where(diff[:-1] * diff[1:] <= 0.0)[0]
        roots = []
        for sc in scs:
            a, b = x_grid[sc], x_grid[sc + 1]
            r = a if diff[sc] == 0.0 else (b if diff[sc + 1] == 0.0 else brentq(lambda xx: f_y(xx) - y_abs, a, b, xtol=1e-11))
            if not any(abs(r - r0) < 1e-6 for r0 in roots):
                roots.append(r)
        A_sum, xA_sum = 0.0, 0.0
        for r in roots:
            xa = abs(r)
            mr = float(m_func(xa))
            dmr = float(dm_func(xa))
            dydx = 1.0 - dmr / xa + mr / (xa**2)
            mu = 1.0 / max(abs((y_abs / r) * dydx), 1e-4)
            A_sum += mu
            xA_sum += mu * r
        A_out[idx] = A_sum
        dc_out[idx] = (xA_sum / A_sum - y_abs) * (1.0 if y0 >= 0 else -1.0)
    return A_out, dc_out

def solve_shell_lens(y_arr, r_out, frac_in):
    return solve_circular_lens(
        y_arr,
        lambda x: enclosed_mass_thick_shell(x, r_out, frac_in),
        lambda x: dm_dx_thick_shell(x, r_out, frac_in),
        r_out,
    )

def pspl_phot_astrom(y):
    y = np.abs(y)
    return (y**2 + 2.0) / (y * np.sqrt(y**2 + 4.0)), y / (y**2 + 2.0)

_gl_r_u, _gl_r_w = np.polynomial.legendre.leggauss(14)
_gl_r = 0.5 * (_gl_r_u + 1.0)
_gl_rw = 0.5 * _gl_r_w
_gl_th = np.linspace(0.0, np.pi, 24, endpoint=False) + (np.pi / 48.0)
_R_G, _TH_G = np.meshgrid(_gl_r, _gl_th, indexing="ij")
_W_FLAT = ((2.0 * _R_G * _gl_rw[:, None]) / len(_gl_th)).ravel()
_DX_G = (_R_G * np.cos(_TH_G)).ravel()
_DY_G = (_R_G * np.sin(_TH_G)).ravel()

def fspl_phot_astrom(y_arr, rho):
    y_arr = np.atleast_1d(np.asarray(y_arr, dtype=float))
    if rho < 1e-4:
        return pspl_phot_astrom(y_arr)
    ux = y_arr[:, None] + rho * _DX_G[None, :]
    uy = rho * _DY_G[None, :]
    u2 = ux**2 + uy**2 + 1e-12
    u = np.sqrt(u2)
    sq = np.sqrt(u2 + 4.0)
    A_tot = ((u2 + 2.0) / (u * sq)) @ _W_FLAT
    xc_num = (ux * (u2 + 3.0) / (u * sq)) @ _W_FLAT
    return A_tot, xc_num / A_tot - y_arr

# =============================================================================
# PART 1: EXACT 2L1S BINARY LENS SOLVER (WITT 1990 DEGREE-5 POLYNOMIAL)
# =============================================================================
def solve_2l1s_point(zeta_arr, s, q):
    m1 = 1.0 / (1.0 + q)
    m2 = q / (1.0 + q)
    z1 = -m2 * s
    z2 = +m1 * s
    d = 0.5 * s
    z_mid = 0.5 * (z1 + z2)
    dm = m1 - m2
    d2 = d * d

    # Polynomial helpers using numpy.polynomial.polynomial (ascending degree!)
    P = np.polynomial.Polynomial
    W = P([0.0, 1.0])
    D2 = P([-d2, 0.0, 1.0])      # w^2 - d^2
    D2_sq = D2 * D2

    A_out = np.zeros(len(zeta_arr))
    dc_out = np.zeros(len(zeta_arr), dtype=complex)
    for idx, zeta in enumerate(zeta_arr):
        xi = zeta - z_mid
        xib = np.conj(xi)
        N_wb = P([-xib * d2 - d * dm, 1.0, xib])
        P5 = (W - P([xi])) * (N_wb * N_wb - d2 * D2_sq) - D2 * (N_wb - (d * dm) * D2)
        roots_w = P5.roots()
        A_sum = 0.0
        zA_sum = 0.0 + 0.0j
        for w in roots_w:
            z = w + z_mid
            zb = np.conj(z)
            if abs(zb - z1) < 1e-12 or abs(zb - z2) < 1e-12:
                continue
            zeta_chk = z - m1 / (zb - z1) - m2 / (zb - z2)
            if abs(zeta_chk - zeta) < 1e-4:
                dz_dzb = m1 / (zb - z1)**2 + m2 / (zb - z2)**2
                mu = 1.0 / max(abs(1.0 - abs(dz_dzb)**2), 1e-4)
                A_sum += mu
                zA_sum += mu * z
        A_out[idx] = max(A_sum, 1.0)
        dc_out[idx] = (zA_sum / max(A_sum, 1.0)) - zeta
    return A_out, dc_out

A_chk, dc_chk = solve_2l1s_point(np.array([1.0 + 0.0j, 0.5 + 0.5j]), s=1.0, q=1e-7)
A_p_chk, dc_p_chk = pspl_phot_astrom(np.array([1.0, np.hypot(0.5, 0.5)]))
assert abs(A_chk[0] - A_p_chk[0]) < 1e-4 and abs(abs(dc_chk[0]) - dc_p_chk[0]) < 1e-4
print("2L1S exact 5th-degree Witt solver verified against PSPL limit (err < 1e-4).")

# =============================================================================
# PART 2: 30-SEED GAIA DR4 CADENCE MONTE CARLO (HOLLOW SHELL VS PSPL & FSPL)
# =============================================================================
print("\n[PART 2] 30-SEED GAIA DR4 CADENCE MONTE CARLO (60 ep / 66 mo, 1D AL astrometry)")
def mc_gaia_shell_detectability(r_s, frac_in, u0, t_E, theta_E_mas, G_mag, n_seeds=30):
    sig_AL_map = {14.0: 0.08, 16.0: 0.20, 17.5: 0.55, 19.0: 1.50}
    sig_G_map = {14.0: 0.005, 16.0: 0.012, 17.5: 0.030, 19.0: 0.070}
    sig_AL = sig_AL_map[G_mag]
    sig_G = sig_G_map[G_mag]
    y_tab = np.concatenate([np.linspace(1e-4, 2.5, 1500), np.linspace(2.51, 40.0, 500)])
    A_tab, dc_tab = solve_shell_lens(y_tab, r_s, frac_in)

    n_cores, c2_pspl, c2_fspl = [], [], []
    for sd in range(n_seeds):
        rng = np.random.default_rng(1000 + sd)
        t_base = np.sort(rng.uniform(-T_DR4_DAYS / 2.0, T_DR4_DAYS / 2.0, size=30))
        t_ep = np.sort(np.concatenate([t_base, t_base + 0.25]))
        psi_ep = rng.uniform(0.0, np.pi, size=60)
        tau = t_ep / t_E
        ym = np.sqrt(tau**2 + u0**2)
        A_tr = np.interp(ym, y_tab, A_tab)
        dc_tr = np.interp(ym, y_tab, dc_tab)
        al_tr = theta_E_mas * dc_tr * ((tau / ym) * np.cos(psi_ep) + (u0 / ym) * np.sin(psi_ep))
        sig_F = A_tr * (np.log(10.0) / 2.5) * sig_G
        n_cores.append(int(np.sum(ym < max(r_s, 1.0))))

        def pspl_c2(p):
            t0, lu0, ltE, lfs, thE = p
            u0m, tEm = np.exp(lu0), np.exp(ltE)
            if u0m > 5.0 or tEm < 2.0 or tEm > 1000.0:
                return 1e12
            fsm = 1.0 / (1.0 + np.exp(-lfs))
            tm = (t_ep - t0) / tEm
            ymm = np.sqrt(tm**2 + u0m**2)
            Am, dcm = pspl_phot_astrom(ymm)
            Fm = fsm * Am + (1.0 - fsm)
            ba = (fsm * Am) / Fm
            alm = thE * ba * dcm * ((tm / ymm) * np.cos(psi_ep) + (u0m / ymm) * np.sin(psi_ep))
            return np.sum(((A_tr - Fm) / sig_F)**2) + np.sum(((al_tr - alm) / sig_AL)**2)

        r_p = minimize(pspl_c2, [0.0, np.log(u0), np.log(t_E), 2.0, theta_E_mas],
                       method="Nelder-Mead", options={"maxiter": 1200})
        c2_pspl.append(float(r_p.fun))

        def fspl_c2(p):
            t0, lu0, ltE, lrho, lfs, thE = p
            u0m, tEm, rhom = np.exp(lu0), np.exp(ltE), np.exp(lrho)
            if u0m > 5.0 or tEm < 2.0 or tEm > 1000.0 or rhom > 4.0:
                return 1e12
            fsm = 1.0 / (1.0 + np.exp(-lfs))
            tm = (t_ep - t0) / tEm
            ymm = np.sqrt(tm**2 + u0m**2)
            Am, dcm = fspl_phot_astrom(ymm, rhom)
            Fm = fsm * Am + (1.0 - fsm)
            ba = (fsm * Am) / Fm
            alm = thE * ba * dcm * ((tm / ymm) * np.cos(psi_ep) + (u0m / ymm) * np.sin(psi_ep))
            return np.sum(((A_tr - Fm) / sig_F)**2) + np.sum(((al_tr - alm) / sig_AL)**2)

        r_f = minimize(fspl_c2, [0.0, np.log(u0), np.log(t_E), np.log(0.9), 2.0, theta_E_mas],
                       method="Nelder-Mead", options={"maxiter": 1200})
        c2_fspl.append(min(float(r_p.fun), float(r_f.fun)))

    return {
        "frac_core_ge4": float(np.mean(np.array(n_cores) >= 4)),
        "med_N_core": float(np.median(n_cores)),
        "med_PSPL": float(np.median(c2_pspl)),
        "p90_PSPL": float(np.percentile(c2_pspl, 90)),
        "med_FSPL": float(np.median(c2_fspl)),
        "p90_FSPL": float(np.percentile(c2_fspl, 90)),
        "frac_FSPL_gt25": float(np.mean(np.array(c2_fspl) > 25.0)),
    }

print(f"{'Regime (r_s,tE,thE,G)':>26} {'MedNc':>6} {'P(Nc>=4)':>9} {'Med_PSPL':>9} {'Med_FSPL':>9} {'P90_FSPL':>9} {'P(dX2>25)':>10}")
mc_summary = {}
for r_s, tE, thE, G in [
    (1.2, 30.0, 0.8, 17.5),
    (1.2, 50.0, 1.2, 16.0),
    (1.2, 100.0, 2.5, 14.0),
    (0.8, 50.0, 1.2, 16.0),
    (1.5, 50.0, 1.2, 16.0),
]:
    res = mc_gaia_shell_detectability(r_s, 0.85, 0.25, tE, thE, G, n_seeds=30)
    lbl = f"({r_s:.1f},{tE:.0f}d,{thE:.1f}m,G{G:.1f})"
    mc_summary[lbl] = res
    print(f"{lbl:>26} {res['med_N_core']:6.1f} {res['frac_core_ge4']*100:8.1f}% {res['med_PSPL']:9.1f} {res['med_FSPL']:9.1f} {res['p90_FSPL']:9.1f} {res['frac_FSPL_gt25']*100:9.1f}%")

# =============================================================================
# PART 3: 2L1S BINARY LENS MIMIC ON BRIGHT GOLDEN HOLLOW-SHELL EVENT
# =============================================================================
print("\n[PART 3] EXACT 2L1S (BINARY LENS) MIMIC TEST ON BRIGHT GOLDEN EVENT (G=14, tE=120d, thE=3mas)")
t_dense = np.linspace(-300.0, 300.0, 41)
t_ep_g = np.concatenate([np.linspace(-1000, -350, 10), t_dense, np.linspace(350, 1000, 10)])
rng_g = np.random.default_rng(77)
psi_g = rng_g.uniform(0.0, np.pi, size=len(t_ep_g))
tE_g, u0_g, thE_g = 120.0, 0.25, 3.0
sig_AL_g, sig_G_g = 0.08, 0.005

mimic_2l1s_summary = {}
for r_s_test in [1.0, 1.3]:
    tau_g = t_ep_g / tE_g
    ym_g = np.sqrt(tau_g**2 + u0_g**2)
    A_sh_g, dc_sh_g = solve_shell_lens(ym_g, r_s_test, 0.85)
    al_sh_g = thE_g * dc_sh_g * ((tau_g / ym_g) * np.cos(psi_g) + (u0_g / ym_g) * np.sin(psi_g))
    sig_F_g = A_sh_g * (np.log(10.0) / 2.5) * sig_G_g

    def c2_2l1s(p, use_phot=True, use_ast=True):
        t0, u0m, ltE, ls, lq, alpha, lfs, thEm = p
        tEm, sm, qm = np.exp(ltE), np.exp(ls), np.exp(lq)
        if sm < 0.1 or sm > 5.0 or qm < 1e-3 or qm > 1.0 or tEm < 10.0 or tEm > 500.0:
            return 1e12
        fsm = 1.0 / (1.0 + np.exp(-lfs))
        tm = (t_ep_g - t0) / tEm
        rot = np.exp(1j * alpha)
        zeta_loc = (tm + 1j * u0m) * rot
        Am, dcm_loc = solve_2l1s_point(zeta_loc, sm, qm)
        dcm_sky = dcm_loc * np.conj(rot)
        Fm = fsm * Am + (1.0 - fsm)
        ba = (fsm * Am) / Fm
        alm = thEm * ba * (np.real(dcm_sky) * np.cos(psi_g) + np.imag(dcm_sky) * np.sin(psi_g))
        c2 = 0.0
        if use_phot:
            c2 += np.sum(((A_sh_g - Fm) / sig_F_g)**2)
        if use_ast:
            c2 += np.sum(((al_sh_g - alm) / sig_AL_g)**2)
        return c2

    A_p_g, dc_p_g = pspl_phot_astrom(ym_g)
    al_p_g = thE_g * dc_p_g * ((tau_g / ym_g) * np.cos(psi_g) + (u0_g / ym_g) * np.sin(psi_g))
    c2_pspl_p = float(np.sum(((A_sh_g - A_p_g) / sig_F_g)**2))
    c2_pspl_a = float(np.sum(((al_sh_g - al_p_g) / sig_AL_g)**2))

    best_p, best_j = None, None
    for s0, q0, al0 in [(0.7, 0.5, 0.0), (1.3, 0.8, 0.5), (1.0, 0.3, 1.57), (0.6, 0.9, 1.2)]:
        p_init = [0.0, u0_g, np.log(tE_g), np.log(s0), np.log(q0), al0, 2.5, thE_g]
        rp = minimize(lambda p: c2_2l1s(p, True, False), p_init, method="Nelder-Mead", options={"maxiter": 400})
        if best_p is None or rp.fun < best_p.fun:
            best_p = rp
        rj = minimize(lambda p: c2_2l1s(p, True, True), p_init, method="Nelder-Mead", options={"maxiter": 400})
        if best_j is None or rj.fun < best_j.fun:
            best_j = rj

    c2_jp = float(c2_2l1s(best_j.x, True, False))
    c2_ja = float(c2_2l1s(best_j.x, False, True))
    print(f"  Golden Shell r_s={r_s_test:.1f} (G=14, 15d cadence, 61 ep):")
    print(f"    PSPL: phot chi2={c2_pspl_p:9.1f} (chi2_red={c2_pspl_p/56:.1f} -> KILLED BY PSPL SELECTION!), ast chi2={c2_pspl_a:7.1f}")
    print(f"    2L1S phot-only: chi2_phot={best_p.fun:9.1f} (s={np.exp(best_p.x[3]):.2f}, q={np.exp(best_p.x[4]):.2f})")
    print(f"    2L1S joint:     chi2_tot ={best_j.fun:9.1f} (phot={c2_jp:8.1f}, ast={c2_ja:7.1f})")
    mimic_2l1s_summary[f"r_s={r_s_test}"] = {
        "pspl_phot": c2_pspl_p, "pspl_ast": c2_pspl_a,
        "2l1s_phot": float(best_p.fun), "2l1s_joint": float(best_j.fun),
        "2l1s_joint_phot": c2_jp, "2l1s_joint_ast": c2_ja
    }

# =============================================================================
# PART 3B: SOLID DILUTE BOSON STAR (SCHIVE SOLITON) VS FSPL DEGENERACY CHECK
# =============================================================================
print("\n[PART 3B] SOLID DILUTE BOSON STAR (NON-HOLLOW SOLITON) VS FSPL/PSPL:")
# Gaussian approximation to ground-state boson star: rho(r) ~ exp(-r^2 / (2 sigma^2))
# Exact projected 2D enclosed mass: m_gauss(x) = 1 - exp(-x^2 / (2 s_b^2)), dm/dx = (x/s_b^2)*exp(-x^2/(2 s_b^2))
for s_b in [0.5, 0.8, 1.0, 1.3]:
    A_bs, dc_bs = solve_circular_lens(
        np.linspace(0.05, 2.5, 60),
        lambda x, sb=s_b: 1.0 - np.exp(-np.asarray(x)**2 / (2.0 * sb**2)),
        lambda x, sb=s_b: (np.abs(x) / sb**2) * np.exp(-np.asarray(x)**2 / (2.0 * sb**2)),
        s_b * 2.5,
    )
    y_bs = np.linspace(0.05, 2.5, 60)
    # Fit FSPL + blending to photometry only at 2% error (typical ground/Gaia G=16.5)
    sig_bs = 0.02 * A_bs
    def fspl_bs(p):
        rho, fs, sc = np.exp(p[0]), 1.0 / (1.0 + np.exp(-p[1])), np.exp(p[2])
        if rho > 5.0 or sc < 0.2 or sc > 5.0:
            return 1e12
        Am, _ = fspl_phot_astrom(y_bs * sc, rho)
        return np.sum(((A_bs - (fs * Am + 1.0 - fs)) / sig_bs)**2)
    rf_bs = minimize(fspl_bs, [np.log(0.8), 2.0, 0.0], method="Nelder-Mead", options={"maxiter": 1500})
    print(f"  Solid Boson Star sigma_BS/R_E={s_b:.1f}: A_max={np.max(A_bs):.2f}, max(dc)={np.max(dc_bs):.3f}, FSPL phot-only chi2(60pt, 2%) = {rf_bs.fun:.1f} (chi2/dof={rf_bs.fun/57:.2f})")

# =============================================================================
# PART 4: FULL 13-PARAMETER GAIA DR4 ASTROMETRIC FISHER MATRIX
# =============================================================================
print("\n" + "=" * 80)
print("[PART 4] FULL 13-PARAMETER GAIA DR4 ASTROMETRIC FISHER MATRIX (5 ASTROM + 8 ORBIT)")
print("=" * 80)

def fisher_13param_dr4(P_days, e, a1_mas, d_pc, n_ep=60, sig_AL=0.10, i_deg=60.0):
    rng = np.random.default_rng(123)
    t_ep = np.sort(rng.uniform(-T_DR4_DAYS / 2.0, T_DR4_DAYS / 2.0, size=n_ep))
    t_yr = t_ep / 365.25
    psi_ep = rng.uniform(0.0, np.pi, size=n_ep)
    phi_earth = 2.0 * np.pi * t_yr
    f_plx_ra = np.cos(phi_earth)
    f_plx_dec = 0.5 * np.sin(phi_earth)

    def solve_E(M_arr, ecc):
        E = M_arr.copy()
        for _ in range(12):
            E -= (E - ecc * np.sin(E) - M_arr) / (1.0 - ecc * np.cos(E))
        return E

    def model_AL(p):
        da0, dd0, plx, pmr, pmd, a1, ecc, P, T0, w0, Om, inc, wdot = p
        M_anom = 2.0 * np.pi * (t_ep - T0) / P
        E = solve_E(M_anom, ecc)
        X = np.cos(E) - ecc
        Y = np.sqrt(max(1e-8, 1.0 - ecc**2)) * np.sin(E)
        w = w0 + wdot * t_ep
        cw, sw = np.cos(w), np.sin(w)
        cO, sO = np.cos(Om), np.sin(Om)
        ci = np.cos(inc)
        A_ti = a1 * (cw * cO - sw * sO * ci)
        B_ti = a1 * (cw * sO + sw * cO * ci)
        F_ti = a1 * (-sw * cO - cw * sO * ci)
        G_ti = a1 * (-sw * sO + cw * cO * ci)
        dec = dd0 + pmd * t_yr + plx * f_plx_dec + A_ti * X + F_ti * Y
        ra = da0 + pmr * t_yr + plx * f_plx_ra + B_ti * X + G_ti * Y
        return ra * np.sin(psi_ep) + dec * np.cos(psi_ep)

    plx0 = 1000.0 / d_pc
    p0 = np.array([0.0, 0.0, plx0, 5.0, -3.0, a1_mas, e, P_days, 0.0, 0.7, 1.1, np.radians(i_deg), 0.0])
    J = np.zeros((n_ep, len(p0)))
    eps_vec = np.array([1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 1e-5 * a1_mas, 1e-6, 1e-5 * P_days, 1e-4 * P_days, 1e-6, 1e-6, 1e-6, 1e-8])
    for j in range(len(p0)):
        dp = np.zeros_like(p0)
        dp[j] = eps_vec[j]
        J[:, j] = (model_AL(p0 + dp) - model_AL(p0 - dp)) / (2.0 * eps_vec[j])
    F = (J.T @ J) / (sig_AL**2)
    cov = np.linalg.pinv(F)
    return np.sqrt(max(cov[12, 12], 0.0)) * T_DR4_DAYS

systems = [
    ("Gaia BH4-like (short)",   1.88,  8.0, 1.0, 0.05,  500.0, 0.10),
    ("Gaia BH17-like (tight)", 21.65, 10.0, 1.0, 0.30,  600.0, 0.10),
    ("Gaia BH1 (benchmark)",  185.6,   9.6, 0.93,0.45,  480.0, 0.08),
    ("Gaia BH21-like (near)", 400.0,  10.0, 0.6, 0.40,  200.0, 0.12),
    ("Gaia BH16-like (hi-e)", 800.0,  12.0, 1.0, 0.90, 1000.0, 0.10),
    ("Gaia BH2 (red giant)", 1277.0,   8.9, 1.07,0.52, 1160.0, 0.08),
    ("Gaia BH15-like (37Ms)",2630.0,  37.0, 1.0, 0.60, 2000.0, 0.10),
    ("Gaia BH3 (33Ms halo)", 4253.0,  32.7, 0.76,0.73,  590.0, 0.06),
]

print(f"{'System':>23} {'P(d)':>7} {'N_orb':>6} {'sig_dW_13p(deg)':>16} {'dW_GR(deg)':>12} {'SNR_GR_13p':>11} {'f_ext(5sig)':>12}")
f13_summary = []
for name, P_d, M_bh, M_st, e, d_pc, sig_AL in systems:
    M_tot = M_bh + M_st
    a_au = (M_tot * (P_d / 365.25)**2)**(1.0 / 3.0)
    a1_mas = (M_bh / M_tot) * (a_au / d_pc) * 1000.0
    N_orb = T_DR4_DAYS / P_d
    dw_GR_dr4_rad = N_orb * 6.0 * np.pi * G_SI * (M_tot * MSUN) / (C_SI**2 * (a_au * AU) * (1.0 - e**2))
    sig_dw_rad = fisher_13param_dr4(P_d, e, a1_mas, d_pc, n_ep=60, sig_AL=sig_AL)
    f_ext_5sig = (5.0 * sig_dw_rad) / (3.0 * np.pi * N_orb * np.sqrt(1.0 - e**2))
    print(f"{name:>23} {P_d:7.1f} {N_orb:6.2f} {np.degrees(sig_dw_rad):16.3f} {np.degrees(dw_GR_dr4_rad):12.3e} {dw_GR_dr4_rad/sig_dw_rad:11.2e} {f_ext_5sig:12.4f}")
    f13_summary.append({
        "name": name, "P_d": P_d, "N_orb": N_orb,
        "sig_dW_13p_deg": float(np.degrees(sig_dw_rad)),
        "dw_GR_deg": float(np.degrees(dw_GR_dr4_rad)),
        "SNR_GR_13p": float(dw_GR_dr4_rad / sig_dw_rad),
        "f_ext_5sig_13p": float(f_ext_5sig)
    })

# =============================================================================
# PART 5: LONG-LIVED STABLE POLAR INNER BH-BH BINARY RETROGRADE MIMIC SCAN
# =============================================================================
print("\n[PART 5] STABLE, LONG-LIVED POLAR INNER BH-BH BINARY RETROGRADE MIMICS (ZERO CM ACCEL):")
for M2a, M2b, M1, P_out, e_out, a_ratio, i_deg in [
    (5.0, 5.0, 1.0, 100.0, 0.35, 0.10, 80.0),
    (5.0, 5.0, 1.0, 185.6, 0.40, 0.10, 85.0),
    (15.0, 15.0, 1.0, 185.6, 0.45, 0.08, 85.0),
    (3.0, 3.0, 1.0, 50.0, 0.35, 0.10, 85.0),
    (5.0, 5.0, 1.0, 185.6, 0.40, 0.03, 85.0),
]:
    M2 = M2a + M2b
    M_tot = M2 + M1
    eta = (M2a * M2b) / (M2**2)
    N_orb = T_DR4_DAYS / P_out
    dw_orb = 0.75 * np.pi * eta * (a_ratio**2) / ((1.0 - e_out**2)**2) * (5.0 * np.cos(np.radians(i_deg))**2 - 1.0)
    dw_dr4_deg = np.degrees(N_orb * dw_orb)
    a_out_m = ((M_tot * (P_out / 365.25)**2)**(1.0 / 3.0)) * AU
    a_in_m = a_ratio * a_out_m
    R_MA = 2.8 * (1.0 + M1 / M2)**0.4 * ((1.0 + e_out)**0.4) / ((1.0 - e_out)**1.2)
    t_GW_Gyr = (5.0 / 256.0) * C_SI**5 * a_in_m**4 / (G_SI**3 * (M2a * MSUN) * (M2b * MSUN) * (M2 * MSUN)) / (1e9 * YEAR)
    eps_GR = (3.0 * G_SI * (M2 * MSUN)**2 * a_out_m**3 * (1.0 - e_out**2)**1.5) / (C_SI**2 * a_in_m**4 * (M1 * MSUN))
    print(f"  ({M2a:.0f}+{M2b:.0f}Ms)+{M1:.0f}Ms P={P_out:5.1f}d e={e_out:.2f} a_in/a_out={a_ratio:.2f} i={i_deg:.0f}deg:")
    print(f"    dW_DR4={dw_dr4_deg:+6.2f} deg (RETROGRADE!), MA_stab={1/a_ratio > R_MA} ({1/a_ratio:.1f}>{R_MA:.1f}), t_GW={t_GW_Gyr:.1e} Gyr, eps_GR={eps_GR:.3f}")

out_deep = os.path.join(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4", "redteam_deep_metrics.json")
with open(out_deep, "w", encoding="utf-8") as f:
    json.dump({"mc_gaia_cadence": mc_summary, "mimic_2l1s": mimic_2l1s_summary, "fisher_13param": f13_summary}, f, indent=2)
print(f"\nSaved deep audit metrics to {out_deep}")
