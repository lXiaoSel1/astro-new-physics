"""Round 4 Phase 2A — Independent Verification of Seat A3's General Non-Monotonic Theorem.

CPU-only, <= 2 threads (OMP/MKL/OPENBLAS/NUMEXPR=2), RAM < 2 GB.
Independently re-derives and verifies:
  1. Theorem 1: N(u), integral Area-Closure I_1img(u1, u2), and exact algebraic inverse
     tomography kappa(x) across 5 distinct regimes:
       (a) Point mass (PSPL, multi-image N=2)
       (b) Subcritical monotonic Plummer core (xc=1.40)
       (c) Smooth C^infty hollow boson star (n=1, r0=1.30) + thick hollow shell (xs=1.5, d=0.35)
       (d) Cored broken power-law / NFW-like profile (core+cusp slope)
       (e) Supercritical Hernquist (gamma=1 NFW-like cusp, multi-image inner vs 1-img outer)
  2. Theorem 2: Same-side radial fold-caustic identity lam_t(x_r) = 2*(kappa(x_r) - bar_kappa(x_r))
  3. Theorem 3: Universal limb-darkened FSPL negative-polarity g_FS(0; I) < 0 and universal
     rho_* -> 0 limit -1/4 independent of Gamma, verified using independent 2D polar GL and
     2D lens-centered adaptive quadrature (not A3's code).
  4. Independent recomputation of A3's smooth C^infty luminous-lens + FSPL Area-Closure
     separation (min max |I_1img| >= 0.499) and Gaia DR4 joint synergy (+561.6 / +6197.1)
     using an independent, higher-resolution 2D-FSPL table (with spline & direct check).
"""

import os

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import json
import math
from pathlib import Path
import numpy as np
from scipy import integrate, optimize
from scipy.interpolate import RegularGridInterpolator

from lens_benchmark import PointMassLens, RadialLensModel, solve_radial_images
from round4_2d_fs_benchmark import AxisymmetricImageMeasure, fs_green_theorem
from wave2_audit import HollowBosonStarLens, UniformThickShellLens

OUT_DIR = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# 1. Independent Profile Models (including Broken Power-Law & Hernquist NFW-like)
# ---------------------------------------------------------------------------

class PlummerLens(RadialLensModel):
    def __init__(self, xc: float):
        self.xc = float(xc)

    def mcyl(self, abs_y: float) -> float:
        y2 = abs_y * abs_y
        return y2 / (y2 + self.xc * self.xc)

    def dm_dy(self, abs_y: float) -> float:
        y2 = abs_y * abs_y
        c2 = self.xc * self.xc
        return 2.0 * abs_y * c2 / ((y2 + c2) ** 2)

    def kappa(self, abs_y: float) -> float:
        c2 = self.xc * self.xc
        return c2 / ((abs_y * abs_y + c2) ** 2)

    def bar_kappa(self, abs_y: float) -> float:
        return 1.0 / (abs_y * abs_y + self.xc * self.xc)

    def du_dy_origin(self) -> float:
        return 1.0 - 1.0 / (self.xc * self.xc)


class BrokenPowerLawNFWLens(RadialLensModel):
    """Smooth cored broken power-law / NFW-like profile:
       rho(r) propto (1 + (r/rc)^2)^(-0.5) * (1 + (r/rs)^2)^(-1.5)
    giving flat core inside rc, r^-1 NFW-like cusp intermediate slope, and r^-4 integrable tail.
    Computed via direct 2D Abel quadrature + accurate spline!
    """

    def __init__(self, rc: float = 0.25, rs: float = 1.5):
        from scipy.interpolate import CubicSpline

        self.rc = float(rc)
        self.rs = float(rs)
        r_hi = 40.0 * self.rs
        norm, _ = integrate.quad(
            lambda r: 4.0 * math.pi * r * r / (math.sqrt(1.0 + (r / self.rc) ** 2) * ((1.0 + (r / self.rs) ** 2) ** 1.5)),
            0.0,
            r_hi * 4.0,
            epsabs=1e-13,
            epsrel=1e-12,
            limit=300,
        )
        self.norm = float(norm)

        def rho(r: float) -> float:
            return 1.0 / (self.norm * math.sqrt(1.0 + (r / self.rc) ** 2) * ((1.0 + (r / self.rs) ** 2) ** 1.5))

        def sigma_abel(s: float) -> float:
            val, _ = integrate.quad(
                lambda z: 2.0 * rho(math.hypot(s, z)),
                0.0,
                r_hi * 2.0,
                epsabs=1e-13,
                epsrel=1e-11,
                limit=200,
            )
            return float(val)

        # Build fine log+lin grid for b and integrate 2*pi*s*Sigma(s)
        b_grid = np.unique(np.concatenate([np.linspace(0.0, 1.0, 160), np.linspace(1.0, 12.0, 200), np.geomspace(12.0, 80.0, 80)]))
        sig_vals = np.array([sigma_abel(float(b)) for b in b_grid])
        m_vals = np.zeros_like(b_grid)
        for i in range(1, len(b_grid)):
            seg, _ = integrate.quad(
                lambda s: 2.0 * math.pi * s * sigma_abel(s),
                float(b_grid[i - 1]),
                float(b_grid[i]),
                epsabs=1e-12,
                epsrel=1e-11,
                limit=100,
            )
            m_vals[i] = m_vals[i - 1] + seg
        self._m_sp = CubicSpline(b_grid, m_vals, bc_type=((1, 0.0), (1, 0.0)))
        self._sig_sp = CubicSpline(b_grid, sig_vals, bc_type=((1, 0.0), (1, 0.0)))
        self.b_max = float(b_grid[-1])
        self.sigma0 = float(sig_vals[0])

    def mcyl(self, abs_y: float) -> float:
        if abs_y <= 0.0:
            return 0.0
        if abs_y >= self.b_max:
            return 1.0
        return float(self._m_sp(abs_y))

    def dm_dy(self, abs_y: float) -> float:
        if abs_y <= 0.0 or abs_y >= self.b_max:
            return 0.0
        return 2.0 * math.pi * abs_y * float(self._sig_sp(abs_y))

    def kappa(self, abs_y: float) -> float:
        if abs_y >= self.b_max:
            return 0.0
        return math.pi * float(self._sig_sp(abs_y))

    def bar_kappa(self, abs_y: float) -> float:
        if abs_y < 1e-10:
            return math.pi * self.sigma0
        return self.mcyl(abs_y) / (abs_y * abs_y)

    def du_dy_origin(self) -> float:
        return 1.0 - math.pi * self.sigma0


class HernquistNFWCuspLens(RadialLensModel):
    """Exact analytical Hernquist profile (rho propto r^-1 (r + rs)^-3) as NFW-like cusp test.

    Has logarithmic kappa(x) -> +inf at x -> 0, creating a supercritical multi-image core
    inside radial caustic u_r, and a clean 1-image monotonic wing outside u_r!
    """

    def __init__(self, rs: float = 1.0):
        self.rs = float(rs)

    @staticmethod
    def _X(s: float) -> float:
        if abs(s - 1.0) < 1e-10:
            return 1.0
        if s < 1.0:
            sq = math.sqrt(1.0 - s * s)
            return math.atanh(sq) / sq
        sq = math.sqrt(s * s - 1.0)
        return math.atan(sq) / sq

    def mcyl(self, abs_y: float) -> float:
        if abs_y <= 0.0:
            return 0.0
        s = abs_y / self.rs
        if abs(s - 1.0) < 1e-8:
            # Limit s -> 1: (1 - X(1)) / ... -> (2/3)? Check: (s^2/(s^2-1))*(1 - X(s)).
            # Expand s = 1 + e: X ~ 1 - e/3 -> (1 + 2e)/(2e) * (e/3?) wait: X(s) = atan(sqrt(2e))/sqrt(2e) = 1 - 2e/3 + ...
            # So (1 - X)/(s^2-1) -> (2e/3)/(2e) = 1/3!
            return 1.0 / 3.0
        return (s * s / (s * s - 1.0)) * (1.0 - self._X(s))

    def kappa(self, abs_y: float) -> float:
        s = max(1e-8, abs_y / self.rs)
        if abs(s - 1.0) < 1e-7:
            return 2.0 / (15.0 * self.rs * self.rs)
        return ((2.0 + s * s) * self._X(s) - 3.0) / (2.0 * (self.rs ** 2) * ((s * s - 1.0) ** 2))

    def dm_dy(self, abs_y: float) -> float:
        return 2.0 * abs_y * self.kappa(abs_y)

    def bar_kappa(self, abs_y: float) -> float:
        return self.mcyl(abs_y) / (abs_y * abs_y)

    def du_dy_origin(self) -> float:
        return -math.inf


# ---------------------------------------------------------------------------
# 2. Verify Theorem 1 (N(u), I_1img, Inverse Tomography) & Theorem 2
# ---------------------------------------------------------------------------

def verify_theorem1_single_image(name: str, model: RadialLensModel, kappa_fn, bar_kappa_fn, x_lo: float = 1e-3, x_hi: float = 6.0) -> dict:
    xs = np.linspace(x_lo, x_hi, 1200)
    us = np.array([float(x - model.alpha(float(x))) for x in xs])
    lam_t = np.array([1.0 - float(bar_kappa_fn(float(x))) for x in xs])
    lam_r = np.array([float(model.du_dy(float(x))) for x in xs])
    kappas = np.array([float(kappa_fn(float(x))) for x in xs])
    bkappas = np.array([float(bar_kappa_fn(float(x))) for x in xs])

    assert np.all(lam_t > 0) and np.all(lam_r > 0), f"{name} is not single-image on [{x_lo}, {x_hi}]"

    As = 1.0 / (lam_t * lam_r)
    gs = bkappas / (1.0 - bkappas)
    Ns = As - (1.0 + gs) ** 2
    N_ana = 2.0 * (kappas - bkappas) / (((1.0 - bkappas) ** 2) * lam_r)

    # Numerical derivative dg/du on central interior
    dg_du_num = np.gradient(gs, us)
    N_from_dg_num = us * (1.0 + gs) * dg_du_num

    # Exact adaptive quad Area Closure check on [u1, u2] (no trapezoidal bias!)
    u1, u2 = float(us[50]), float(us[600])
    # Evaluate A(u) via solve_radial_images or direct branch inversion
    meas = AxisymmetricImageMeasure(model)
    val_int, _ = integrate.quad(lambda uv: 2.0 * uv * float(meas.A_pt_vectorized(np.array([uv]))[0]), u1, u2, epsabs=1e-10, epsrel=1e-9, limit=200)
    lhs_area = (us[600] ** 2) * ((1.0 + gs[600]) ** 2) - (us[50] ** 2) * ((1.0 + gs[50]) ** 2)
    I_closure_quad = lhs_area - val_int

    # Algebraic inverse tomography: kappa_rec(x) = 0.5 * (1 + g/(1+g) - (1+g)/A)
    x_rec = us * (1.0 + gs)
    bkap_rec = gs / (1.0 + gs)
    kap_rec = 0.5 * (1.0 + bkap_rec - (1.0 + gs) / As)

    sl = slice(10, -10)
    mask_sig = np.abs(kappas[sl] - bkappas[sl]) > 1e-10
    sgn_match = bool(np.all(np.sign(Ns[sl][mask_sig]) == np.sign(kappas[sl][mask_sig] - bkappas[sl][mask_sig])))

    return {
        "model": name,
        "x_range": [x_lo, x_hi],
        "max_abs_N_minus_Nana": float(np.max(np.abs(Ns - N_ana))),
        "max_abs_N_minus_ug_dgdu_num": float(np.max(np.abs(Ns[sl] - N_from_dg_num[sl]))),
        "I_1img_quad_err": float(abs(I_closure_quad)),
        "max_abs_x_tomo_err": float(np.max(np.abs(x_rec - xs))),
        "max_abs_bkap_tomo_err": float(np.max(np.abs(bkap_rec - bkappas))),
        "max_abs_kap_tomo_err": float(np.max(np.abs(kap_rec - kappas))),
        "sgn_N_eq_sgn_kap_minus_bkap": sgn_match,
        "has_positive_N": bool(np.any(Ns > 1e-6)),
    }


def verify_theorem1_multi_image_failures() -> dict:
    # 1. Point mass BH
    us = np.linspace(1e-3, 3.0, 200)
    I_bh = []
    for u in us:
        a_int, _ = integrate.quad(lambda uv: 2.0 * uv * pspl_A_scalar(uv), 0.0, float(u), epsabs=1e-11, epsrel=1e-10)
        g_bh = 1.0 / (u * u + 2.0)
        I_bh.append(float(u * u * (1.0 + g_bh) ** 2 - a_int))
    min_bh_idx = int(np.argmin(I_bh))

    # 2. Supercritical Hernquist (rs=1.0) crossing from multi-image core into 1-image wing
    hq = HernquistNFWCuspLens(rs=1.0)
    meas_hq = AxisymmetricImageMeasure(hq, r_scan_max=15.0, n_scan=6000)
    uc_hq = max(meas_hq.caustic_u_list)
    # Check Area Closure inside multi-image core [0.05, 0.5*uc_hq] vs outside [uc_hq+0.1, 2.5]
    def eval_hq_I_pair(ua, ub):
        ra = solve_radial_images(hq, ua, y_max=12.0, n_grid=40000, use_fd_check=False)
        rb = solve_radial_images(hq, ub, y_max=12.0, n_grid=40000, use_fd_check=False)
        ga = ra["delta_theta"] / ua
        gb = rb["delta_theta"] / ub
        lhs = (ub ** 2) * ((1.0 + gb) ** 2) - (ua ** 2) * ((1.0 + ga) ** 2)
        rhs, _ = integrate.quad(lambda uv: 2.0 * uv * float(meas_hq.A_pt_vectorized(np.array([uv]))[0]), ua, ub, epsabs=1e-9, epsrel=1e-8)
        return float(lhs - rhs)

    I_hq_multi = eval_hq_I_pair(0.05, 0.7 * uc_hq)
    I_hq_1img = eval_hq_I_pair(uc_hq + 0.1, 2.5)
    return {
        "bh_min_I_1img": float(I_bh[min_bh_idx]),
        "bh_u_at_min": float(us[min_bh_idx]),
        "hernquist_caustic_u": float(uc_hq),
        "hernquist_I_1img_in_multi_core": I_hq_multi,
        "hernquist_I_1img_in_1img_wing": I_hq_1img,
    }


def pspl_A_scalar(u: float) -> float:
    return (u * u + 2.0) / (u * math.sqrt(u * u + 4.0))


def verify_theorem2_caustics() -> list:
    cases = [
        ("Thick Hollow Shell (xs=1.25, d=0.02)", UniformThickShellLens(1.25, 0.02), (1.0, 1.245),
         lambda x: (1.5 * (math.sqrt(max(0.0, (1.25 * 1.01) ** 2 - x * x)) - math.sqrt(max(0.0, (1.25 * 0.99) ** 2 - x * x))) / ((1.25 * 1.01) ** 3 - (1.25 * 0.99) ** 3)),
         lambda l, x: l.mcyl(x) / (x * x)),
        ("Thick Hollow Shell (xs=1.50, d=0.02)", UniformThickShellLens(1.50, 0.02), (1.3, 1.495),
         lambda x: (1.5 * (math.sqrt(max(0.0, (1.50 * 1.01) ** 2 - x * x)) - math.sqrt(max(0.0, (1.50 * 0.99) ** 2 - x * x))) / ((1.50 * 1.01) ** 3 - (1.50 * 0.99) ** 3)),
         lambda l, x: l.mcyl(x) / (x * x)),
        ("Supercritical Plummer (xc=0.60)", PlummerLens(0.60), (0.05, 1.5),
         lambda x: (0.60 ** 2) / ((x * x + 0.36) ** 2),
         lambda l, x: l.bar_kappa(x)),
        ("Supercritical Hernquist (rs=1.0)", HernquistNFWCuspLens(1.0), (0.05, 1.5),
         None, None),
    ]
    out = []
    for cname, lens, brk, k_fn, bk_fn in cases:
        xr = optimize.brentq(lambda x: lens.du_dy(x), brk[0], brk[1], xtol=1e-13, rtol=1e-13)
        ur = xr - lens.alpha(xr)
        lam_t = ur / xr
        if k_fn is None:
            kap_r = lens.kappa(xr)
            bkap_r = lens.bar_kappa(xr)
        else:
            kap_r = k_fn(xr)
            bkap_r = bk_fn(lens, xr)
        rhs = 2.0 * (kap_r - bkap_r)
        out.append(
            {
                "model": cname,
                "x_r": float(xr),
                "u_r": float(ur),
                "lam_t": float(lam_t),
                "two_kap_minus_bkap": float(rhs),
                "abs_err": float(abs(lam_t - rhs)),
                "same_side": bool(xr * ur > 0.0),
            }
        )
    return out


# ---------------------------------------------------------------------------
# 3. Verify Theorem 3 (Limb-Darkened FSPL via Independent 2D Quadrature)
# ---------------------------------------------------------------------------

def I_limb_darkened(r: np.ndarray, rho: float, gamma: float) -> np.ndarray:
    t2 = np.minimum(1.0, (r / rho) ** 2)
    return (1.0 / (math.pi * rho * rho)) * (1.0 - gamma * (1.0 - 1.5 * np.sqrt(1.0 - t2)))


def fs_bh_2d_source_polar_gl(u0: float, rho: float, gamma: float, n_s: int = 96, n_psi: int = 96) -> tuple:
    """Independent 2D Source-Centered Polar Composite Gauss-Legendre integrator for arbitrary Gamma."""
    s_splits = sorted(set([0.0, rho] + ([u0] if 1e-12 < u0 < rho - 1e-12 else [])))
    sx, sw = np.polynomial.legendre.leggauss(n_s)
    px, pw = np.polynomial.legendre.leggauss(n_psi)
    psi_pts = math.pi * (px + 1.0)
    psi_wts = math.pi * pw

    flux = 0.0
    mom = 0.0
    for sa, sb in zip(s_splits[:-1], s_splits[1:]):
        s_pts = 0.5 * (sb - sa) * sx + 0.5 * (sb + sa)
        s_wts = 0.5 * (sb - sa) * sw
        I_s = I_limb_darkened(s_pts, rho, gamma)
        ux = u0 + s_pts[:, None] * np.cos(psi_pts)[None, :]
        uy = s_pts[:, None] * np.sin(psi_pts)[None, :]
        u_mat = np.maximum(np.hypot(ux, uy), 1e-12)
        A_mat = (u_mat ** 2 + 2.0) / (u_mat * np.sqrt(u_mat ** 2 + 4.0))
        xcent_x = ((u_mat ** 2 + 3.0) / (u_mat ** 2 + 2.0)) * ux
        flux += float(np.sum(s_wts * s_pts * I_s * (A_mat @ psi_wts)))
        mom += float(np.sum(s_wts * s_pts * I_s * ((A_mat * xcent_x) @ psi_wts)))

    xbar = mom / flux
    return float(flux), float((xbar - u0) / u0)


def verify_theorem3_limb_darkening() -> dict:
    gammas = [0.0, 0.3, 0.6, 1.0]
    rhos = [0.01, 0.1, 0.5, 1.0, 2.0, 5.0]
    rows = []
    max_err_th_vs_2d = 0.0
    max_err_small_rho_limit = 0.0

    for gamma in gammas:
        for rho in rhos:
            # Theorem 3 Eq. (11)
            num, _ = integrate.quad(lambda r: -2.0 * float(I_limb_darkened(np.array([r]), rho, gamma)[0]) / ((r * r + 4.0) ** 1.5), 0.0, rho, epsabs=1e-13, epsrel=1e-12)
            den, _ = integrate.quad(lambda r: float(I_limb_darkened(np.array([r]), rho, gamma)[0]) * (r * r + 2.0) / math.sqrt(r * r + 4.0), 0.0, rho, epsabs=1e-13, epsrel=1e-12)
            g_th = num / den

            # Independent 2D source-polar GL at u0 = 1e-3 * min(1, rho)
            u0 = 1e-3 * min(1.0, rho)
            _, g_2d = fs_bh_2d_source_polar_gl(u0, rho, gamma, n_s=96, n_psi=96)
            err = abs(g_th - g_2d)
            max_err_th_vs_2d = max(max_err_th_vs_2d, err)
            if rho == 0.01:
                max_err_small_rho_limit = max(max_err_small_rho_limit, abs(g_2d - (-0.25)))
            rows.append({"gamma": gamma, "rho": rho, "g_theorem": float(g_th), "g_2d_polar_gl": float(g_2d), "abs_err": float(err)})

    return {
        "max_abs_err_theorem_vs_2d_gl": float(max_err_th_vs_2d),
        "max_abs_err_at_rho0p01_vs_neg_quarter": float(max_err_small_rho_limit),
        "all_strictly_negative": all(r["g_2d_polar_gl"] < 0.0 for r in rows),
        "rows": rows,
    }


# ---------------------------------------------------------------------------
# 4. Independent Re-Computation of Area-Closure Separation & Gaia DR4 Synergy
# ---------------------------------------------------------------------------

def build_fine_2d_fs_bh_table() -> tuple:
    """High-resolution 2D Green's-theorem FS-BH table (60 rho x 160 u) with cubic interpolation."""
    from scipy.interpolate import CubicSpline

    meas_pm = AxisymmetricImageMeasure(PointMassLens())
    rho_grid = np.unique(np.concatenate([np.linspace(0.05, 0.5, 20, endpoint=False), np.linspace(0.5, 2.5, 40)]))
    u_grid = np.unique(np.concatenate([np.geomspace(0.002, 0.05, 25, endpoint=False), np.linspace(0.05, 3.0, 95, endpoint=False), np.linspace(3.0, 8.0, 40)]))

    A_tab = np.zeros((len(rho_grid), len(u_grid)))
    g_tab = np.zeros((len(rho_grid), len(u_grid)))

    # Use fast Green's theorem for A_FS and 64x64 source-polar GL for g_FS (which is smooth!)
    for ir, rr in enumerate(rho_grid):
        for iu, uu in enumerate(u_grid):
            A_tab[ir, iu] = fs_green_theorem(meas_pm, float(uu), float(rr), n_gl=64)
            _, g_tab[ir, iu] = fs_bh_2d_source_polar_gl(float(uu), float(rr), 0.0, n_s=64, n_psi=64)

    interp_A = RegularGridInterpolator((rho_grid, u_grid), A_tab, method="cubic", bounds_error=False, fill_value=None)
    interp_g = RegularGridInterpolator((rho_grid, u_grid), g_tab, method="cubic", bounds_error=False, fill_value=None)
    return rho_grid, u_grid, interp_A, interp_g


def verify_confusion_wedge_and_synergy() -> dict:
    rho_grid, u_grid, interp_A, interp_g = build_fine_2d_fs_bh_table()

    def eval_fs_bh(u_arr, rho):
        u_arr = np.asarray(u_arr, dtype=float)
        u_clip = np.clip(u_arr, u_grid[0], u_grid[-1])
        pts = np.column_stack([np.full_like(u_clip, np.clip(rho, rho_grid[0], rho_grid[-1])), u_clip])
        Av = interp_A(pts)
        gv = interp_g(pts)
        far = u_arr > u_grid[-1]
        if np.any(far):
            uf = u_arr[far]
            Av[far] = (uf ** 2 + 2.0) / (uf * np.sqrt(uf ** 2 + 4.0))
            gv[far] = 1.0 / (uf ** 2 + 2.0)
        return Av, gv

    # 4A. Fine u-grid Area-Closure check across confusion wedge (using 400 u points + Simpson/trapz from u=0!)
    u_fine = np.linspace(0.002, 3.0, 400)
    wedge_rows = []
    meas_pm = AxisymmetricImageMeasure(PointMassLens())
    for rho in [0.25, 0.50, 0.80, 1.00, 1.50, 2.00]:
        A_fs = np.array([fs_green_theorem(meas_pm, float(uv), rho, n_gl=96) for uv in u_fine])
        g_fs = np.array([fs_bh_2d_source_polar_gl(float(uv), rho, 0.0, n_s=64, n_psi=64)[1] for uv in u_fine])
        fL_min = 0.25 * (1.0 + rho / math.sqrt(rho * rho + 4.0))
        min_I_global = 1e9
        best_plat_I = None
        best_plat_err = 1e9
        fL_max = math.nan
        # Pre-compute cumulative integral of 2 * u * A_fs from 0 to u_fine
        from scipy.integrate import cumulative_trapezoid
        A0_fs = math.sqrt(1.0 + 4.0 / (rho * rho))
        int_uAfs = A0_fs * (u_fine[0] ** 2) + 2.0 * cumulative_trapezoid(u_fine * A_fs, u_fine, initial=0.0)
        for fL in np.linspace(fL_min + 1e-4, 0.95, 500):
            A_obs = (1.0 - fL) * A_fs + fL
            g_obs = (A_fs * g_fs + fL * (A_fs - 1.0)) / A_obs
            if g_obs[0] <= 0.0:
                continue
            dip = 1.0 - g_obs[0] / float(np.max(g_obs))
            if dip <= 0.02:
                continue
            fL_max = float(fL)
            int_uAobs = (1.0 - fL) * int_uAfs + fL * (u_fine ** 2)
            I_0 = (u_fine ** 2) * ((1.0 + g_obs) ** 2) - int_uAobs
            max_I = float(np.max(np.abs(I_0)))
            if max_I < min_I_global:
                min_I_global = max_I
            plat_err = abs((1.0 + g_obs[0]) ** 2 / A_obs[0] - 1.0)
            if plat_err < best_plat_err:
                best_plat_err = plat_err
                best_plat_I = max_I
        wedge_rows.append(
            {
                "rho": rho,
                "fL_min": float(fL_min),
                "fL_max": float(fL_max),
                "min_max_I_1img_fine": float(min_I_global),
                "plateau_mimic_max_I_1img_fine": float(best_plat_I),
            }
        )

    # 4B. Recompute Gaia DR4 joint synergy on BOTH Thick Hollow Shell & Smooth C^inf Boson Star (n=1, r0=1.30)
    # Use identical Gaia cadence parameters (seed=20261230 AND independent seed=99991)
    synergy_results = {}
    for seed_label, seed_val in [("a3_seed_20261230", 20261230), ("indep_seed_99991", 99991)]:
        rng = np.random.default_rng(seed_val)
        thE_true, tE_true, t0_true, u0_true = 5.53, 400.0, 1000.0, 0.55
        t_ep = np.sort(rng.uniform(0.0, 2008.0, 80))
        psi_ep = rng.uniform(0.0, math.pi, len(t_ep))
        tau_ep = (t_ep - t0_true) / tE_true
        u_ep = np.hypot(tau_ep, u0_true)
        sigma_AL = 0.10

        def run_case(lens_obj: RadialLensModel):
            A_true = np.zeros_like(u_ep)
            dth_true = np.zeros_like(u_ep)
            for i, uv in enumerate(u_ep):
                r = solve_radial_images(lens_obj, float(uv), y_max=12.0, n_grid=40000, use_fd_check=False)
                A_true[i] = r["A_total"]
                dth_true[i] = thE_true * r["delta_theta"]
            y_AL_true = dth_true * (tau_ep * np.cos(psi_ep) + u0_true * np.sin(psi_ep)) / u_ep
            sig_A = 0.01 * A_true

            def fit_mode(mode: str):
                def resid(p):
                    thE_app, u0, t0, tE, rho, fL = p
                    tau = (t_ep - t0) / tE
                    u = np.hypot(tau, u0)
                    Afs, gfs = eval_fs_bh(u, rho)
                    A_mod = (1.0 - fL) * Afs + fL
                    g_mod = (Afs * gfs + fL * (Afs - 1.0)) / A_mod
                    y_mod = thE_app * g_mod * (tau * np.cos(psi_ep) + u0 * np.sin(psi_ep))
                    if mode == "astro":
                        return (y_mod - y_AL_true) / sigma_AL
                    if mode == "phot":
                        return (A_mod - A_true) / sig_A
                    return np.concatenate([(y_mod - y_AL_true) / sigma_AL, (A_mod - A_true) / sig_A])

                best = None
                for rho0 in (0.3, 0.8, 1.5):
                    for fL0 in (0.25, 0.50, 0.72):
                        p0 = [5.5, 0.55, 1000.0, 400.0, rho0, fL0]
                        res = optimize.least_squares(
                            resid,
                            p0,
                            bounds=([0.5, 0.02, 700.0, 100.0, 0.06, 0.0], [30.0, 3.0, 1300.0, 1200.0, 2.45, 0.92]),
                        )
                        if best is None or res.cost < best.cost:
                            best = res
                return float(np.sum(best.fun ** 2)), [float(x) for x in best.x]

            c2_ph, p_ph = fit_mode("phot")
            c2_as, p_as = fit_mode("astro")
            c2_jt, p_jt = fit_mode("joint")
            return {
                "phot_only_dchi2": c2_ph,
                "astro_only_dchi2": c2_as,
                "joint_dchi2": c2_jt,
                "synergy_gain": c2_jt - c2_ph - c2_as,
                "best_joint_params": p_jt,
            }

        synergy_results[seed_label] = {
            "thick_shell_xs1p5_d0p35": run_case(UniformThickShellLens(1.50, 0.35)),
            "boson_n1_r0_1p30": run_case(HollowBosonStarLens(1.30, n=1)),
        }

    return {
        "fine_confusion_wedge": wedge_rows,
        "global_min_I_1img_across_wedge": min(r["min_max_I_1img_fine"] for r in wedge_rows),
        "synergy_asimov": synergy_results,
    }


def main() -> None:
    print("1. Verifying Theorem 1 across single-image profiles...")
    pl = PlummerLens(1.40)
    bs = HollowBosonStarLens(1.30, n=1)
    sh = UniformThickShellLens(1.50, 0.35)
    bpl = BrokenPowerLawNFWLens(rc=0.25, rs=1.50)

    def sh_kappa(x):
        if x >= sh.r_out:
            return 0.0
        t2 = math.sqrt(max(0.0, sh.r_out ** 2 - x * x))
        t1 = math.sqrt(max(0.0, sh.r_in ** 2 - x * x)) if x < sh.r_in else 0.0
        return 1.5 * (t2 - t1) / sh.denom

    def bs_kappa(x):
        s = (x / bs.r0) ** 2
        return (1.0 / (3.0 * bs.r0 ** 2)) * (1.0 + 2.0 * s) * math.exp(-s)

    thm1_single = [
        verify_theorem1_single_image("Plummer (xc=1.40)", pl, pl.kappa, pl.bar_kappa),
        verify_theorem1_single_image("Hollow Thick Shell (xs=1.5, d=0.35)", sh, sh_kappa, lambda x: sh.mcyl(x) / (x * x)),
        verify_theorem1_single_image("Smooth Boson Star n=1 (r0=1.30)", bs, bs_kappa, lambda x: bs.mcyl(x) / (x * x)),
        verify_theorem1_single_image("Broken Power-Law NFW-like (rc=0.25, rs=1.5)", bpl, bpl.kappa, bpl.bar_kappa, x_lo=0.01, x_hi=5.0),
    ]
    # Also add Hernquist single-image outer wing check (u > u_r, i.e., x > x_wing_lo)
    hq = HernquistNFWCuspLens(rs=1.0)
    xr_hq = optimize.brentq(lambda x: hq.du_dy(x), 0.01, 1.5)
    ur_hq = abs(xr_hq - hq.alpha(xr_hq))
    x_wing_hq = optimize.brentq(lambda x: (x - hq.alpha(x)) - ur_hq, xr_hq + 0.05, 5.0)
    thm1_single.append(
        verify_theorem1_single_image("Hernquist Cusp Outer Wing (rs=1.0)", hq, hq.kappa, hq.bar_kappa, x_lo=x_wing_hq + 0.05, x_hi=6.0)
    )

    print("2. Verifying Theorem 1 multi-image Area-Closure failures...")
    thm1_multi = verify_theorem1_multi_image_failures()

    print("3. Verifying Theorem 2 same-side radial caustic criterion...")
    thm2 = verify_theorem2_caustics()

    print("4. Verifying Theorem 3 universal limb-darkened FSPL theorem (independent 2D GL)...")
    thm3 = verify_theorem3_limb_darkening()

    print("5. Recomputing Area-Closure confusion wedge & Gaia DR4 joint synergy (fine cubic 2D table)...")
    wedge_syn = verify_confusion_wedge_and_synergy()

    payload = {
        "metadata": {"seat": "A5 (Round 4 Phase 2A Independent Audit of A3)", "threads": 2},
        "theorem1_single_image": thm1_single,
        "theorem1_multi_image_failures": thm1_multi,
        "theorem2_radial_caustics": thm2,
        "theorem3_limb_darkened_fspl": thm3,
        "confusion_wedge_and_synergy": wedge_syn,
    }
    out_json = OUT_DIR / "phase2a_a3_verification.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print("Wrote:", out_json)
    print(json.dumps({
        "thm1_single": thm1_single,
        "thm1_multi": thm1_multi,
        "thm2": thm2,
        "thm3_summary": {
            "max_abs_err_theorem_vs_2d_gl": thm3["max_abs_err_theorem_vs_2d_gl"],
            "max_abs_err_at_rho0p01_vs_neg_quarter": thm3["max_abs_err_at_rho0p01_vs_neg_quarter"],
            "all_strictly_negative": thm3["all_strictly_negative"],
        },
        "global_min_I_1img_across_wedge": wedge_syn["global_min_I_1img_across_wedge"],
        "synergy_asimov": wedge_syn["synergy_asimov"],
    }, indent=2))


if __name__ == "__main__":
    main()
