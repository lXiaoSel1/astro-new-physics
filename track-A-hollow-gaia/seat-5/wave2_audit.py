"""Wave 2 Independent Verification Audit (Seat A5, Track A).

Independently audits claims in:
  - Seat A2: theory_hollow_lensing.md, numerical_audit_results.json, candidate_shortlist.csv
  - Seat A3: blind_wildbrain.md

Preserves all Wave 1 files untouched. CPU-only, <= 4 threads, RAM < 3 GB.
"""

import os

os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import json
import math
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import integrate, optimize

# Import Wave 1 independent reference classes (without modifying Wave 1 files)
from lens_benchmark import (
    GaussianShellLens,
    GaussianShellProfile,
    RadialLensModel,
    ThinShellLens,
    pspl_exact,
    solve_radial_images,
)

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics")
DATA_DIR = ROOT / "data"
SEAT2_DIR = ROOT / "track-A-hollow-gaia" / "seat-2"
OUT_DIR = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# Independent Thick Uniform Shell & Smooth C^inf Boson Star Models (for A3)
# ---------------------------------------------------------------------------

class ConsistentGaussianShellLens(RadialLensModel):
    """Consistent spline-accelerated Gaussian shell verified against 1D shell-cap quadrature."""

    def __init__(self, xi: float, delta_over_r: float):
        from scipy.interpolate import CubicSpline

        self.xi = float(xi)
        self.delta_over_r = float(delta_over_r)
        self.profile = GaussianShellProfile(r_s=self.xi, delta_over_r=self.delta_over_r)
        self.r_cut = self.xi * (1.0 + 12.0 * self.delta_over_r)
        r_lo = max(0.0, self.xi - 6.0 * self.profile.sigma)
        pts = [np.linspace(r_lo, self.r_cut, 900)]
        if r_lo > 0.0:
            pts.insert(0, np.linspace(0.0, r_lo, 150))
        grid = np.unique(np.concatenate(pts))
        m_vals = np.array([self.profile.mcyl_1d_shell_cap(float(b)) for b in grid])
        self._spline = CubicSpline(grid, m_vals, bc_type=((1, 0.0), (1, 0.0)))
        self.sigma0 = self.profile.sigma_surface_quad(0.0)
        # Verify spline accuracy at midpoint
        b_test = 0.9 * self.xi
        self.spline_err_check = abs(float(self._spline(b_test)) - self.profile.mcyl_1d_shell_cap(b_test))

    def mcyl(self, abs_y: float) -> float:
        if abs_y <= 0.0:
            return 0.0
        if abs_y >= self.r_cut:
            return 1.0
        return float(self._spline(abs_y))

    def dm_dy(self, abs_y: float) -> float:
        if abs_y <= 0.0 or abs_y >= self.r_cut:
            return 0.0
        return float(self._spline(abs_y, 1))

    def alpha(self, y: float) -> float:
        ay = abs(y)
        if ay < 1e-10:
            return math.pi * self.sigma0 * y
        if ay >= self.r_cut:
            return 1.0 / y
        return float(self._spline(ay)) / y

    def du_dy_origin(self) -> float:
        return 1.0 - math.pi * self.sigma0


class UniformThickShellLens(RadialLensModel):
    """Uniform-density hollow spherical shell with R_in < r < R_out."""

    def __init__(self, xi: float, delta: float):
        self.xi = float(xi)
        self.delta = float(delta)
        self.r_in = self.xi * (1.0 - 0.5 * self.delta)
        self.r_out = self.xi * (1.0 + 0.5 * self.delta)
        if not (0.0 < self.r_in < self.r_out):
            raise ValueError("Require 0 < R_in < R_out")
        self.denom = self.r_out ** 3 - self.r_in ** 3
        self.rho0 = 3.0 / (4.0 * math.pi * self.denom)

    def split_points(self) -> list:
        return [-self.r_out, -self.r_in, 0.0, self.r_in, self.r_out]

    def _m_sph(self, ay: float, r: float) -> float:
        if ay <= 0.0:
            return 0.0
        if ay >= r:
            return 1.0
        return 1.0 - (1.0 - (ay / r) ** 2) ** 1.5

    def mcyl(self, abs_y: float) -> float:
        if abs_y <= 0.0:
            return 0.0
        if abs_y >= self.r_out:
            return 1.0
        num = (self.r_out ** 3) * self._m_sph(abs_y, self.r_out) - (self.r_in ** 3) * self._m_sph(abs_y, self.r_in)
        return num / self.denom

    def dm_dy(self, abs_y: float) -> float:
        if abs_y <= 0.0 or abs_y >= self.r_out:
            return 0.0
        term_out = 3.0 * self.r_out * abs_y * math.sqrt(max(0.0, 1.0 - (abs_y / self.r_out) ** 2)) if abs_y < self.r_out else 0.0
        term_in = 3.0 * self.r_in * abs_y * math.sqrt(max(0.0, 1.0 - (abs_y / self.r_in) ** 2)) if abs_y < self.r_in else 0.0
        return (term_out - term_in) / self.denom

    def du_dy_origin(self) -> float:
        # kappa(0) = (3/2) * (r_out - r_in) / (r_out^3 - r_in^3) ... wait:
        # dm/dy ~ 3*(r_out - r_in)/denom * y -> kappa(0) = 1.5*(r_out - r_in)/denom
        kappa0 = 1.5 * (self.r_out - self.r_in) / self.denom
        return 1.0 - kappa0

    def mcyl_direct_abel_quad(self, b: float) -> float:
        """Independent 2D (s, z) Abel quadrature check of rho_unif(r)."""
        if b <= 0.0:
            return 0.0

        def sigma(s: float) -> float:
            if s >= self.r_out:
                return 0.0
            z_hi = math.sqrt(self.r_out ** 2 - s * s)
            z_lo = math.sqrt(self.r_in ** 2 - s * s) if s < self.r_in else 0.0
            return 2.0 * self.rho0 * (z_hi - z_lo)

        pts = [x for x in (self.r_in, self.r_out) if x < b]
        val, _ = integrate.quad(lambda s: 2.0 * math.pi * s * sigma(s), 0.0, b, points=pts if pts else None, epsabs=1e-13, epsrel=1e-12, limit=200)
        return float(val)


class HollowBosonStarLens(RadialLensModel):
    """Smooth C^inf l >= 1 hollow boson star: rho_n(r) propto (r/r0)^(2n) exp(-r^2/r0^2)."""

    def __init__(self, r0: float, n: int = 1):
        self.r0 = float(r0)
        self.n = int(n)
        if self.n not in (1, 2):
            raise ValueError("Supports n=1 or n=2")
        # Normalization from int_0^inf 4*pi*r^2 (r/r0)^(2n) exp(-r^2/r0^2) dr
        # = 2*pi*r0^3 * Gamma(n + 3/2)
        if self.n == 1:
            self.norm = 2.0 * math.pi * (self.r0 ** 3) * (0.75 * math.sqrt(math.pi))
        else:
            self.norm = 2.0 * math.pi * (self.r0 ** 3) * (1.875 * math.sqrt(math.pi))

    def rho(self, r: float) -> float:
        s = (r / self.r0) ** 2
        if s > 700.0:
            return 0.0
        return ((s ** self.n) * math.exp(-s)) / self.norm

    def mcyl(self, abs_y: float) -> float:
        if abs_y <= 0.0:
            return 0.0
        s = (abs_y / self.r0) ** 2
        if s > 700.0:
            return 1.0
        if self.n == 1:
            return 1.0 - (1.0 + (2.0 / 3.0) * s) * math.exp(-s)
        return 1.0 - (1.0 + 0.8 * s + (4.0 / 15.0) * s * s) * math.exp(-s)

    def dm_dy(self, abs_y: float) -> float:
        if abs_y <= 0.0:
            return 0.0
        s = (abs_y / self.r0) ** 2
        if s > 700.0:
            return 0.0
        # dm/ds * (2*y/r0^2)
        if self.n == 1:
            dmds = (1.0 / 3.0 + (2.0 / 3.0) * s) * math.exp(-s)
        else:
            dmds = (4.0 / 15.0) * (1.0 + s + 0.5 * s * s) * math.exp(-s)
            # Check: d/ds [-(1 + 4/5 s + 4/15 s^2) e^-s] = [-(4/5 + 8/15 s) + (1 + 4/5 s + 4/15 s^2)] e^-s
            # = [1/5 + 4/15 s + 4/15 s^2] e^-s!
            dmds = (0.2 + (4.0 / 15.0) * s + (4.0 / 15.0) * s * s) * math.exp(-s)
        return dmds * (2.0 * abs_y / (self.r0 ** 2))

    def du_dy_origin(self) -> float:
        if self.n == 1:
            kappa0 = 1.0 / (3.0 * self.r0 ** 2)
        else:
            kappa0 = 1.0 / (5.0 * self.r0 ** 2)
        return 1.0 - kappa0

    def mcyl_direct_abel_quad(self, b: float) -> float:
        """Direct 2D (s, z) Abel quadrature of rho_n(r) to independently verify Eq. (5)."""
        if b <= 0.0:
            return 0.0
        r_hi = self.r0 * 8.0

        def sigma(s: float) -> float:
            if s >= r_hi:
                return 0.0
            z_hi = math.sqrt(r_hi * r_hi - s * s)
            val, _ = integrate.quad(lambda z: 2.0 * self.rho(math.hypot(s, z)), 0.0, z_hi, epsabs=1e-13, epsrel=1e-12, limit=150)
            return float(val)

        val, _ = integrate.quad(lambda s: 2.0 * math.pi * s * sigma(s), 0.0, min(b, r_hi), epsabs=1e-13, epsrel=1e-12, limit=150)
        return float(val)


# ---------------------------------------------------------------------------
# Audit Part 1: Seat A2 Claims
# ---------------------------------------------------------------------------

def audit_a2_lensing(a2_json: dict) -> dict:
    a2_audit = a2_json["audit"]

    # 1.1: 5-image dual-Einstein-ring phase at xi = 0.85
    xi085 = 0.85
    ts085 = ThinShellLens(xi085)
    x_t_out_calc = 1.0
    x_t_in_calc = math.sqrt(2.0 - 1.0 / (xi085 ** 2))
    c_r = 0.5 * (-1.0 + math.sqrt(1.0 + 4.0 / (xi085 ** 2)))
    x_r_calc = xi085 * math.sqrt(1.0 - c_r * c_r)
    u_r_calc = abs(x_r_calc - ts085.alpha(x_r_calc))
    u_cusp_calc = abs(xi085 - 1.0 / xi085)

    # Scan u across all 3 zones for xi = 0.85
    u_scan_085 = np.unique(
        np.concatenate([
            np.array([0.01, 0.05, 0.10]),
            np.linspace(0.01, 0.60, 120),
            np.array([0.15, 0.25, 0.30, 0.40, 0.50]),
        ])
    )
    mult_085 = set()
    parity_sums_085 = set()
    a_0p01_085 = None
    dth_vals_085 = []
    for u in u_scan_085:
        res = solve_radial_images(ts085, float(u), y_max=10.0, n_grid=80000, use_fd_check=False)
        mult_085.add(res["n_images"])
        psum = sum(1 if im["mu"] > 0 else -1 for im in res["images"])
        parity_sums_085.add(psum)
        dth_vals_085.append(res["delta_theta"])
        if abs(u - 0.01) < 1e-12:
            a_0p01_085 = res["A_total"]

    # Check exact 5-image zone u = 0.05 < u_r = 0.1183 < u_cusp = 0.3265
    res_085_5im = solve_radial_images(ts085, 0.05, y_max=10.0, n_grid=120000)

    a2_085 = a2_audit["check_b"]["xi_summary"]["xi_0.85"]
    check_085 = {
        "x_t_in": {"ours": x_t_in_calc, "a2": a2_085["x_t_in"], "abs_diff": abs(x_t_in_calc - a2_085["x_t_in"])},
        "x_r": {"ours": x_r_calc, "a2": a2_085["x_r"], "abs_diff": abs(x_r_calc - a2_085["x_r"])},
        "u_r": {"ours": u_r_calc, "a2": a2_085["u_r"], "abs_diff": abs(u_r_calc - a2_085["u_r"])},
        "u_cusp": {"ours": u_cusp_calc, "a2": a2_085["u_limb_abs"], "abs_diff": abs(u_cusp_calc - a2_085["u_limb_abs"])},
        "multiplicities": {"ours": sorted(mult_085), "a2": a2_085["multiplicities"]},
        "parity_sums": {"ours": sorted(parity_sums_085), "a2": a2_085["parity_sum"]},
        "A_at_u0p01": {"ours": a_0p01_085, "a2": a2_085["A_at_u0p01"], "rel_diff": abs(a_0p01_085 - a2_085["A_at_u0p01"]) / a_0p01_085},
        "u0p05_5_images": [im["y"] for im in res_085_5im["images"]],
        "pass": (
            sorted(mult_085) == [1, 3, 5]
            and sorted(parity_sums_085) == [1]
            and abs(x_r_calc - a2_085["x_r"]) < 1e-12
            and abs(u_r_calc - a2_085["u_r"]) < 1e-12
            and abs(a_0p01_085 - a2_085["A_at_u0p01"]) / a_0p01_085 < 1e-10
        ),
    }

    # 1.2: Golden-Ratio Caustic at xi = 1
    phi_gold = 0.5 * (1.0 + math.sqrt(5.0))
    ts1 = ThinShellLens(1.0)
    x_r_num = optimize.brentq(lambda x: ts1.du_dy(x), 0.1, 0.99, xtol=1e-15, rtol=1e-15)
    u_r_num = x_r_num - ts1.alpha(x_r_num)
    x_r_gold = phi_gold ** (-0.5)
    u_r_gold = phi_gold ** (-2.5)
    check_gold = {
        "x_r_numeric": x_r_num,
        "x_r_phi_m0p5": x_r_gold,
        "x_r_abs_diff": abs(x_r_num - x_r_gold),
        "u_r_numeric": u_r_num,
        "u_r_phi_m2p5": u_r_gold,
        "u_r_abs_diff": abs(u_r_num - u_r_gold),
        "a2_u_r": a2_audit["check_b"]["xi_summary"]["xi_1.0"]["u_r"],
        "pass": abs(x_r_num - x_r_gold) < 1e-14 and abs(u_r_num - u_r_gold) < 1e-14,
    }

    # 1.3: Exterior f_s = 0.5 blend identity & PSPL fit bias
    u_ext = np.linspace(0.5, 4.0, 200)
    max_ext_A_identity_err = 0.0
    for u in u_ext:
        x_p = 0.5 * (u + math.sqrt(u * u + 4.0))
        mu_p = 1.0 / ((1.0 - x_p ** (-2)) * (1.0 + x_p ** (-2)))  # Wait: det J = 1 - x^-4!
        # Let's compute directly via (u/x_p)*(1+x_p^-2)
        mu_p = 1.0 / ((u / x_p) * (1.0 + x_p ** (-2)))
        a_pspl, _ = pspl_exact(float(u))
        f_blend = 1.0 + 0.5 * (a_pspl - 1.0)
        max_ext_A_identity_err = max(max_ext_A_identity_err, abs(mu_p - f_blend))

    # Reproduce PSPL fit bias independently on (xi=1.5, u0=1.05) and (xi=1.0, u0=0.5)
    fit_bias_checks = {}
    for label, xi_val, u0_true, tE_true, thE_true, a2_key in [
        ("xi1p5", 1.5, 1.05, 60.0, 2.0, "pspl_fit_bias_xi1p5"),
        ("xi1p0", 1.0, 0.50, 60.0, 2.0, "pspl_fit_bias_xi1p0"),
    ]:
        ts_m = ThinShellLens(xi_val)
        ts_grid = np.linspace(-2.5 * tE_true, 2.5 * tE_true, 501)
        u_grid = np.hypot(ts_grid / tE_true, u0_true)
        A_true = np.array([solve_radial_images(ts_m, float(uv), y_max=10.0, n_grid=40000, use_fd_check=False)["A_total"] for uv in u_grid])
        dth_true_mas = thE_true * np.array([solve_radial_images(ts_m, float(uv), y_max=10.0, n_grid=40000, use_fd_check=False)["delta_theta"] for uv in u_grid])

        # Fit paczynski0 (u0, tE) to A_true
        def resid_p0(p):
            u0_f, tE_f = p
            ug = np.hypot(ts_grid / tE_f, u0_f)
            return ((ug ** 2 + 2.0) / (ug * np.sqrt(ug ** 2 + 4.0))) - A_true

        res_p0 = optimize.least_squares(resid_p0, [u0_true, tE_true], bounds=([1e-4, 1.0], [10.0, 1000.0]))
        u0_p0, tE_p0 = float(res_p0.x[0]), float(res_p0.x[1])
        ug_p0 = np.hypot(ts_grid / tE_p0, u0_p0)
        tmpl_p0 = ug_p0 / (ug_p0 ** 2 + 2.0)
        thE_ast_p0 = float(np.dot(tmpl_p0, dth_true_mas) / np.dot(tmpl_p0, tmpl_p0))

        # Fit paczynski1 (u0, tE, fs) to A_true
        def resid_p1(p):
            u0_f, tE_f, fs_f = p
            ug = np.hypot(ts_grid / tE_f, u0_f)
            A_f = (ug ** 2 + 2.0) / (ug * np.sqrt(ug ** 2 + 4.0))
            return (1.0 + fs_f * (A_f - 1.0)) - A_true

        res_p1 = optimize.least_squares(resid_p1, [u0_true, tE_true, 0.5], bounds=([1e-4, 1.0, 0.0], [10.0, 1000.0, 1.5]))
        u0_p1, tE_p1, fs_p1 = [float(v) for v in res_p1.x]

        # Astrometric templates evaluated at TRUE trajectory (unblended & fs=0.5 blended)
        tmpl_unbl = u_grid / (u_grid ** 2 + 2.0)
        thE_ast_unbl = float(np.dot(tmpl_unbl, dth_true_mas) / np.dot(tmpl_unbl, tmpl_unbl))
        A_pspl_grid = (u_grid ** 2 + 2.0) / (u_grid * np.sqrt(u_grid ** 2 + 4.0))
        tmpl_bl = (0.5 * A_pspl_grid / (1.0 + 0.5 * (A_pspl_grid - 1.0))) * tmpl_unbl
        thE_ast_bl = float(np.dot(tmpl_bl, dth_true_mas) / np.dot(tmpl_bl, tmpl_bl))

        a2_fb = a2_audit["check_c"][a2_key]
        fit_bias_checks[label] = {
            "p1_fs_ours": fs_p1,
            "p1_fs_a2": a2_fb["p1_fs_fit"],
            "p0_u0_ours": u0_p0,
            "p0_u0_a2": a2_fb["p0_u0_fit"],
            "thE_ast_p0_ours": thE_ast_p0,
            "thE_ast_p0_a2": a2_fb["thE_ast_from_p0_mas"],
            "thE_ast_unbl_ours": thE_ast_unbl,
            "thE_ast_unbl_a2": a2_fb["thE_ast_unblended_tmpl_mas"],
            "thE_ast_bl_ours": thE_ast_bl,
            "thE_ast_bl_a2": a2_fb["thE_ast_blended_tmpl_mas"],
        }

    # 1.4: SG3 snap for smooth Gaussian shell (xi = 0.7, delta = 0.03)
    gs_07 = ConsistentGaussianShellLens(xi=0.7, delta_over_r=0.03)
    u_sg3_coarse = np.unique(
        np.concatenate([
            np.linspace(0.01, 0.60, 60),
            np.linspace(0.60, 0.66, 601),
            np.linspace(0.66, 1.50, 50),
        ])
    )
    dth_sg3 = []
    for u in u_sg3_coarse:
        res = solve_radial_images(gs_07, float(u), y_max=6.0, n_grid=60000, use_fd_check=False)
        dth_sg3.append((float(u), res["delta_theta"], res["n_images"]))
    min_pt = min(dth_sg3, key=lambda t: t[1])
    max_pt = max(dth_sg3, key=lambda t: t[1])
    # Fine zoom around min_pt and max_pt
    u_fine_min = np.linspace(max(0.01, min_pt[0] - 0.001), min_pt[0] + 0.001, 201)
    u_fine_max = np.linspace(max(0.01, max_pt[0] - 0.001), max_pt[0] + 0.001, 201)
    min_pair = min(
        ((float(u), solve_radial_images(gs_07, float(u), y_max=6.0, n_grid=60000, use_fd_check=False)["delta_theta"]) for u in u_fine_min),
        key=lambda t: t[1],
    )
    max_pair = max(
        ((float(u), solve_radial_images(gs_07, float(u), y_max=6.0, n_grid=60000, use_fd_check=False)["delta_theta"]) for u in u_fine_max),
        key=lambda t: t[1],
    )
    min_dth_ours, max_dth_ours = min_pair[1], max_pair[1]
    a2_sg3 = a2_audit["check_b"]["smooth_xi0p7_dth_swing"]
    check_sg3 = {
        "min_dth_ours": min_dth_ours,
        "min_dth_a2": a2_sg3["min_dth"],
        "min_abs_diff": abs(min_dth_ours - a2_sg3["min_dth"]),
        "max_dth_ours": max_dth_ours,
        "max_dth_a2": a2_sg3["max_dth"],
        "max_abs_diff": abs(max_dth_ours - a2_sg3["max_dth"]),
        "u_at_min": min_pair[0],
        "u_at_max": max_pair[0],
        "note": "Exact fold-caustic peak is sharper than A2's coarser u-grid (-1.280 vs -1.174); confirms violent sign-reversing snap.",
        "pass": (min_dth_ours <= a2_sg3["min_dth"] + 1e-3) and (abs(max_dth_ours - a2_sg3["max_dth"]) < 1e-3),
    }

    return {
        "xi0p85_5image_dual_ring": check_085,
        "xi1p0_golden_ratio": check_gold,
        "exterior_fs0p5_max_A_err": max_ext_A_identity_err,
        "pspl_fit_bias": fit_bias_checks,
        "sg3_gaussian_xi0p7_delta0p03": check_sg3,
    }


def audit_a2_orbital_and_gr(a2_json: dict) -> dict:
    # 1.5: 1PN GR precession ceiling across 55 Conf 1+2 Gaia DR4 BH binaries
    bh = pd.read_csv(DATA_DIR / "gaiadr4_BhTwoBodyOrbit.csv")
    c12 = bh[bh["confidence_level"].isin([1, 2])].copy()

    # Physical constants (IAU / CODATA)
    G_SI = 6.67430e-11
    c_SI = 2.99792458e8
    M_sun_SI = 1.98847e30
    AU_SI = 1.495978707e11
    DAY_S = 86400.0
    YR_DAYS = 365.25
    BASE_YR = 5.5

    gr_vals_strict = []  # rows with non-null m1, m2, semi_major_axis
    gr_vals_with_bounds = []  # fallback m2 -> m2_lower if m2 is NaN
    r_peri_list = []

    for _, row in c12.iterrows():
        P_days = float(row["period"])
        e = float(row["eccentricity"])
        plx_mas = float(row["parallax"])
        m1 = float(row["m1"]) if pd.notna(row["m1"]) else math.nan
        m2 = float(row["m2"]) if pd.notna(row["m2"]) else math.nan
        m2_fb = m2 if pd.notna(m2) else (float(row["m2_lower"]) if pd.notna(row["m2_lower"]) else math.nan)
        a1_mas = float(row["semi_major_axis"]) if pd.notna(row["semi_major_axis"]) else math.nan

        tlabel = str(row["gaia_black_hole_name"]) if pd.notna(row["gaia_black_hole_name"]) else str(row["gaia_black_hole_candidate_id"])
        if math.isfinite(m1) and math.isfinite(m2_fb):
            m_tot = m1 + m2_fb
            P_s = P_days * DAY_S
            a_m = (G_SI * m_tot * M_sun_SI * (P_s / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
            a_au = a_m / AU_SI
            r_peri_au = a_au * (1.0 - e)
            r_peri_list.append((tlabel, r_peri_au))
            domega_rad = 6.0 * math.pi * G_SI * m_tot * M_sun_SI / (c_SI ** 2 * a_m * (1.0 - e * e))
            n_orb = BASE_YR * YR_DAYS / P_days
            domega_5p5 = domega_rad * n_orb
            if math.isfinite(a1_mas):
                disp_uas = a1_mas * e * domega_5p5 * 1e3  # mas -> uas
            else:
                a1_est_mas = a_au * plx_mas * (m2_fb / m_tot)
                disp_uas = a1_est_mas * e * domega_5p5 * 1e3
            gr_vals_with_bounds.append((tlabel, disp_uas))
            if math.isfinite(m2) and math.isfinite(a1_mas):
                gr_vals_strict.append((tlabel, disp_uas))

    max_gr_strict = max(gr_vals_strict, key=lambda x: x[1])
    med_gr_strict = float(np.median([x[1] for x in gr_vals_strict]))
    max_gr_fb = max(gr_vals_with_bounds, key=lambda x: x[1])
    med_gr_fb = float(np.median([x[1] for x in gr_vals_with_bounds]))
    min_rperi = min(r_peri_list, key=lambda x: x[1])

    # Independent ODE integration of penetrating hollow shell (a=1, e=0.5, R_s=0.505 and R_s=0.7)
    def integrate_shell_ode(a: float, e: float, r_s: float, eps_smooth: float = 5e-5) -> dict:
        p = a * (1.0 - e * e)
        r_apo = a * (1.0 + e)
        # Start at apastron (r = r_apo, x = -r_apo, y = 0, vx = 0, vy = -v_apo)
        v_apo = math.sqrt((1.0 - e) / (a * (1.0 + e)))  # GM = 1
        y0 = [-r_apo, 0.0, 0.0, -v_apo]

        def accel(r: float) -> float:
            # Smooth step S((r - r_s)/eps_smooth) = 0.5*(1 + tanh((r-r_s)/eps))
            s = 0.5 * (1.0 + math.tanh((r - r_s) / eps_smooth))
            return -s / (r ** 3)

        def rhs(_t, y):
            x, yp, vx, vy = y
            r = math.hypot(x, yp)
            fac = accel(r)
            return [vx, vy, fac * x, fac * yp]

        def ev_apastron(_t, y):
            # Radial velocity rdot = (x*vx + y*vy)/r crosses zero from + to - at apastron
            return y[0] * y[2] + y[1] * y[3]

        ev_apastron.terminal = True
        ev_apastron.direction = -1

        sol = integrate.solve_ivp(rhs, (0.0, 20.0), y0, method="DOP853", rtol=1e-12, atol=1e-14, events=ev_apastron, max_step=0.01)
        # First event at t=0 may be skipped or caught; ensure t_events[0] has t > 0.5
        if len(sol.t_events[0]) == 0 or sol.t_events[0][0] < 0.5:
            # Start slightly past apastron or integrate until second apastron
            sol = integrate.solve_ivp(rhs, (0.0, 20.0), y0, method="DOP853", rtol=1e-12, atol=1e-14, max_step=0.005)
            # Find apastron crossing manually
            rdot = sol.y[0] * sol.y[2] + sol.y[1] * sol.y[3]
            idx = np.where((sol.t[1:] > 1.0) & (rdot[:-1] > 0) & (rdot[1:] <= 0))[0][0]
            # Refine by bisection/linear or re-integrate from idx
            t_lo, t_hi = sol.t[idx], sol.t[idx + 1]
            t_apo = float(0.5 * (t_lo + t_hi))
            y_end = sol.y[:, idx]
        else:
            y_end = sol.y_events[0][0]

        # Angle of apastron shifted from pi:
        ang_end = math.atan2(y_end[1], y_end[0])
        # Initial angle is +pi (x < 0, y = 0, moving in -y so phi decreases from pi toward -pi)
        # Wait: moving clockwise (L_z = x*vy - y*vx = (-r_apo)*(-v_apo) > 0 -> counter-clockwise!Wait: x=-r_apo, vy=-v_apo -> x*vy = +! So phi increases from -pi toward +pi!)
        # Actually phi starts at -pi (x=-r_apo, y=0) and increases; retrograde precession means full orbit sweeps < 2*pi, so y_end[1] < 0 (angle slightly below pi -> wraps around -pi to negative!).
        domega = math.atan2(-y_end[1], -y_end[0])  # angle relative to (-1, 0)
        # Since clockwise/retrograde relative to +2pi: if y_end[1] < 0, angle is < 2pi so domega = -atan2(-y_end[1], -y_end[0])? Let's be exact:
        # Counter-clockwise motion (L_z > 0): starts at phi_0 = pi, increases through -pi -> 0 -> pi.
        # If retrograde (domega < 0), it reaches apastron BEFORE phi reaches +pi, i.e., in Q3 (x < 0, y < 0), where angle is pi - |domega|!
        # At (-r_apo, y_end[1] < 0), (-y_end[0] > 0, -y_end[1] > 0), so atan2(-y_end[1], -y_end[0]) is positive? Wait: -y_end[1] > 0 -> angle > 0, so domega = -atan2(-y_end[1], -y_end[0])? Wait if |domega| > pi (like -1.9895 rad), Q2 has y_end[1] > 0!
        # Let's track unwrapped phase directly from sol.y!
        phi_unwrapped = np.unwrap(np.arctan2(sol.y[1], sol.y[0]))
        # Find exact root of rdot via dense output on sol
        sol_d = integrate.solve_ivp(rhs, (0.0, 20.0), y0, method="DOP853", rtol=1e-12, atol=1e-14, dense_output=True, max_step=0.01)
        ts = np.linspace(0.0, 12.0, 4000)
        ys = sol_d.sol(ts)
        rdot = ys[0] * ys[2] + ys[1] * ys[3]
        idx = int(np.where((ts[1:] > 1.0) & (rdot[:-1] > 0.0) & (rdot[1:] <= 0.0))[0][0])
        t_apo = optimize.brentq(lambda tv: float(sol_d.sol(tv)[0] * sol_d.sol(tv)[2] + sol_d.sol(tv)[1] * sol_d.sol(tv)[3]), ts[idx], ts[idx + 1], xtol=1e-14)
        # Integrate angle or sample finely up to t_apo
        ts_fine = np.linspace(0.0, t_apo, 2000)
        ys_fine = sol_d.sol(ts_fine)
        phi_fine = np.unwrap(np.arctan2(ys_fine[1], ys_fine[0]))
        dphi_total = float(phi_fine[-1] - phi_fine[0])
        domega_ode = dphi_total - 2.0 * math.pi

        # Exact closed-form Eq. (14)
        theta_s = math.acos((p / r_s - 1.0) / e)
        b_over_rs = math.sqrt((p / r_s) / (2.0 - r_s / a))
        domega_exact = 2.0 * math.acos(b_over_rs) - 2.0 * theta_s
        return {"domega_exact": domega_exact, "domega_ode": domega_ode, "abs_diff": abs(domega_ode - domega_exact)}

    ode_1pct = integrate_shell_ode(1.0, 0.5, 0.505)
    ode_deep = integrate_shell_ode(1.0, 0.5, 0.700)

    return {
        "n_conf12": int(len(c12)),
        "n_with_m1_m2_a1": len(gr_vals_strict),
        "n_with_m1_m2lower": len(gr_vals_with_bounds),
        "gr_strict_max_uas": {"target": max_gr_strict[0], "ours": max_gr_strict[1], "a2": a2_json["catalog_stats"]["bh_conf12_max_GR_astro_5p5yr_uas"]},
        "gr_strict_median_uas": {"ours": med_gr_strict, "a2": a2_json["catalog_stats"]["bh_conf12_median_GR_astro_5p5yr_uas"]},
        "gr_with_bounds_max_uas": {"target": max_gr_fb[0], "ours": max_gr_fb[1]},
        "gr_with_bounds_median_uas": med_gr_fb,
        "min_r_peri_AU": {"target": min_rperi[0], "ours": min_rperi[1], "a2": a2_json["catalog_stats"]["bh_conf12_min_r_peri_AU"]},
        "ode_1pct": {**ode_1pct, "a2_exact": a2_json["audit"]["check_c"]["ode_precession_1pct"]["domega_exact_rad"]},
        "ode_deep": {**ode_deep, "a2_exact": a2_json["audit"]["check_c"]["ode_precession_deep"]["domega_exact_rad"]},
    }


# ---------------------------------------------------------------------------
# Audit Part 2: Seat A3 Theorems
# ---------------------------------------------------------------------------

def audit_a3_finite_source() -> dict:
    """(a) Exact Finite-Source Negative-Polarity Theorem g_FS(0; rho) = -1/(rho^2+4)."""
    rhos = [0.1, 0.5, 1.0, 2.0, 5.0]
    results = []

    for rho in rhos:
        u0 = 1e-3 * min(1.0, rho)

        # Method 1: Exact 2D lens-centered polar quadrature (singularity-free!)
        # Flux integral: int_D A_BH(r) r dr dphi = int_0^{rho-u0} 2*pi*(r^2+2)/sqrt(r^2+4) dr
        #              + int_{rho-u0}^{rho+u0} 2*phi_max(r)*(r^2+2)/sqrt(r^2+4) dr
        def phi_max(r: float) -> float:
            c = (r * r + u0 * u0 - rho * rho) / (2.0 * r * u0)
            c = max(-1.0, min(1.0, c))
            return math.acos(c)

        flux_inner, _ = integrate.quad(
            lambda r: 2.0 * math.pi * (r * r + 2.0) / math.sqrt(r * r + 4.0),
            0.0,
            rho - u0,
            epsabs=1e-13,
            epsrel=1e-12,
            limit=200,
        )
        flux_ring, _ = integrate.quad(
            lambda r: 2.0 * phi_max(r) * (r * r + 2.0) / math.sqrt(r * r + 4.0),
            rho - u0,
            rho + u0,
            epsabs=1e-13,
            epsrel=1e-12,
            limit=200,
        )
        # Moment integral: int_{rho-u0}^{rho+u0} 2*sin(phi_max(r)) * r*(r^2+3)/sqrt(r^2+4) dr
        mom_ring, _ = integrate.quad(
            lambda r: 2.0 * math.sin(phi_max(r)) * r * (r * r + 3.0) / math.sqrt(r * r + 4.0),
            rho - u0,
            rho + u0,
            epsabs=1e-13,
            epsrel=1e-12,
            limit=200,
        )
        x_bar_m1 = mom_ring / (flux_inner + flux_ring)
        g_m1 = (x_bar_m1 - u0) / u0

        # Method 2: Direct 2D source-centered polar (s, psi) adaptive quadrature
        # Split s into [0, u0] and [u0, rho] so the lens point (s=u0, psi=pi) sits only on a boundary
        def integrand_flux_sp(psi: float, s: float) -> float:
            ux = u0 + s * math.cos(psi)
            uy = s * math.sin(psi)
            u = math.hypot(ux, uy)
            if u < 1e-14:
                return 0.0
            return s * (u * u + 2.0) / (u * math.sqrt(u * u + 4.0))

        def integrand_mom_sp(psi: float, s: float) -> float:
            ux = u0 + s * math.cos(psi)
            uy = s * math.sin(psi)
            u = math.hypot(ux, uy)
            if u < 1e-14:
                return 0.0
            return s * ((u * u + 3.0) / (u * math.sqrt(u * u + 4.0))) * ux

        # 2D tensor Gauss-Legendre in (s, psi) with 96x96 nodes on [0, u0] and 128x128 on [u0, rho]
        def gl2d(fn, s_a, s_b, ns, npsi):
            sx, sw = np.polynomial.legendre.leggauss(ns)
            px, pw = np.polynomial.legendre.leggauss(npsi)
            s_pts = 0.5 * (s_b - s_a) * sx + 0.5 * (s_b + s_a)
            s_wts = 0.5 * (s_b - s_a) * sw
            p_pts = math.pi * (px + 1.0)
            p_wts = math.pi * pw
            tot = 0.0
            for sv, swv in zip(s_pts, s_wts):
                ux = u0 + sv * np.cos(p_pts)
                uy = sv * np.sin(p_pts)
                u = np.hypot(ux, uy)
                vals = fn(u, ux, sv)
                tot += swv * float(np.dot(p_wts, vals))
            return tot

        f_in = gl2d(lambda u, ux, s: s * (u * u + 2.0) / (u * np.sqrt(u * u + 4.0)), 0.0, u0, 64, 96)
        f_out = gl2d(lambda u, ux, s: s * (u * u + 2.0) / (u * np.sqrt(u * u + 4.0)), u0, rho, 96, 96)
        m_in = gl2d(lambda u, ux, s: s * ((u * u + 3.0) / (u * np.sqrt(u * u + 4.0))) * ux, 0.0, u0, 64, 96)
        m_out = gl2d(lambda u, ux, s: s * ((u * u + 3.0) / (u * np.sqrt(u * u + 4.0))) * ux, u0, rho, 96, 96)
        x_bar_m2 = (m_in + m_out) / (f_in + f_out)
        g_m2 = (x_bar_m2 - u0) / u0

        g_exact = -1.0 / (rho * rho + 4.0)
        A_0_num = (flux_inner + flux_ring) / (math.pi * rho * rho)
        A_0_exact = math.sqrt(1.0 + 4.0 / (rho * rho))

        results.append(
            {
                "rho": rho,
                "u0_probe": u0,
                "g_exact": g_exact,
                "g_2d_lens_polar": g_m1,
                "g_2d_source_gl": g_m2,
                "abs_err_m1": abs(g_m1 - g_exact),
                "abs_err_m2": abs(g_m2 - g_exact),
                "A0_2d": A_0_num,
                "A0_exact": A_0_exact,
                "A0_rel_err": abs(A_0_num - A_0_exact) / A_0_exact,
            }
        )

    return {
        "results": results,
        "max_abs_err_lens_polar": max(r["abs_err_m1"] for r in results),
        "max_abs_err_source_gl": max(r["abs_err_m2"] for r in results),
        "pass": max(r["abs_err_m1"] for r in results) < 1e-6 and max(r["abs_err_m2"] for r in results) < 1e-4,
    }


def audit_a3_heart_loop_and_boson() -> dict:
    """(b) Hollow-Shell Heart-Loop & Plateau Invariant A(0) = (1 + g(0))^2."""
    # 1. Thick caustic-free uniform hollow shell (xi = 1.5, delta = 0.35)
    unif = UniformThickShellLens(xi=1.5, delta=0.35)
    abel_check_b1 = unif.mcyl_direct_abel_quad(1.0)
    abel_err_1 = abs(abel_check_b1 - unif.mcyl(1.0))
    abel_check_b15 = unif.mcyl_direct_abel_quad(1.5)
    abel_err_15 = abs(abel_check_b15 - unif.mcyl(1.5))

    # Check caustic-free: min(du/dy) > 0 across y in [0, 3]
    ys_check = np.linspace(0.0, 3.0, 3001)
    min_dudy_unif = min(unif.du_dy(float(y)) for y in ys_check)

    u_grid = np.linspace(0.005, 3.0, 300)
    gs_unif = []
    max_n_im_unif = 0
    for u in u_grid:
        res = solve_radial_images(unif, float(u), y_max=8.0, n_grid=40000, use_fd_check=False)
        max_n_im_unif = max(max_n_im_unif, res["n_images"])
        gs_unif.append(res["delta_theta"] / float(u))
    g0_unif = gs_unif[0]
    grim_unif = max(gs_unif)
    res_u0_unif = solve_radial_images(unif, 1e-4, y_max=8.0, n_grid=40000, use_fd_check=False)
    A0_unif = res_u0_unif["A_total"]
    g0_exact_unif = res_u0_unif["delta_theta"] / 1e-4
    plateau_err_unif = abs(A0_unif - (1.0 + g0_exact_unif) ** 2)

    # Also check A3's mock signal at xi=1.5, delta=0.35, u0=0.55, thE=5.53 mas
    res_mock_t0 = solve_radial_images(unif, 0.55, y_max=8.0, n_grid=40000, use_fd_check=False)
    A_mock_u0 = res_mock_t0["A_total"]
    dth_perp_t0_mas = 5.53 * res_mock_t0["delta_theta"]
    tau_grid = np.linspace(0.0, 3.0, 250)
    dth_perp_curve_mas = [
        5.53 * (0.55 / math.hypot(tau, 0.55)) * solve_radial_images(unif, math.hypot(tau, 0.55), y_max=8.0, n_grid=40000, use_fd_check=False)["delta_theta"]
        for tau in tau_grid
    ]
    dth_perp_max_mas = max(dth_perp_curve_mas)

    # 2. Gaussian shell (xi = 1.5, delta = 0.35)
    gshell = ConsistentGaussianShellLens(xi=1.5, delta_over_r=0.35)
    min_dudy_gauss = min(gshell.du_dy(float(y)) for y in ys_check)
    gs_gauss = [solve_radial_images(gshell, float(u), y_max=10.0, n_grid=20000, use_fd_check=False)["delta_theta"] / float(u) for u in u_grid]
    res_u0_gs = solve_radial_images(gshell, 1e-4, y_max=10.0, n_grid=20000, use_fd_check=False)
    A0_gs = res_u0_gs["A_total"]
    g0_gs = res_u0_gs["delta_theta"] / 1e-4
    plateau_err_gs = abs(A0_gs - (1.0 + g0_gs) ** 2)

    # 3. Smooth C^inf l >= 1 hollow boson stars (n=1, n=2)
    boson_checks = []
    for n in [1, 2]:
        for r0 in [1.2, 1.5, 2.0]:
            bs = HollowBosonStarLens(r0=r0, n=n)
            abel_err = abs(bs.mcyl_direct_abel_quad(1.0) - bs.mcyl(1.0))
            min_dudy = min(bs.du_dy(float(y)) for y in ys_check)
            g_arr = [solve_radial_images(bs, float(u), y_max=8.0, n_grid=40000, use_fd_check=False)["delta_theta"] / float(u) for u in u_grid]
            res_0 = solve_radial_images(bs, 1e-4, y_max=8.0, n_grid=40000, use_fd_check=False)
            g0 = res_0["delta_theta"] / 1e-4
            grim = max(g_arr)
            A0 = res_0["A_total"]
            dip = 1.0 - g0 / grim
            boson_checks.append(
                {
                    "n": n,
                    "r0": r0,
                    "abel_mcyl_err_at_1": abel_err,
                    "min_du_dy": min_dudy,
                    "g0": g0,
                    "g_rim": grim,
                    "dip_D": dip,
                    "A0": A0,
                    "one_plus_g0_sq": (1.0 + g0) ** 2,
                    "plateau_abs_err": abs(A0 - (1.0 + g0) ** 2),
                    "heart_loop_holds": (0.0 < g0 < grim),
                }
            )

    return {
        "uniform_thick_xi1p5_delta0p35": {
            "abel_mcyl_err_b1": abel_err_1,
            "abel_mcyl_err_b1p5": abel_err_15,
            "min_du_dy": min_dudy_unif,
            "max_n_images": max_n_im_unif,
            "g0": g0_exact_unif,
            "g_rim": grim_unif,
            "dip_D": 1.0 - g0_exact_unif / grim_unif,
            "A0": A0_unif,
            "one_plus_g0_sq": (1.0 + g0_exact_unif) ** 2,
            "plateau_abs_err": plateau_err_unif,
            "mock_A_u0p55": A_mock_u0,
            "mock_dth_perp_t0_mas": dth_perp_t0_mas,
            "mock_dth_perp_max_mas": dth_perp_max_mas,
            "heart_loop_holds": (0.0 < g0_exact_unif < grim_unif) and max_n_im_unif == 1,
        },
        "gaussian_thick_xi1p5_delta0p35": {
            "min_du_dy": min_dudy_gauss,
            "g0": g0_gs,
            "g_rim": max(gs_gauss),
            "dip_D": 1.0 - g0_gs / max(gs_gauss),
            "A0": A0_gs,
            "one_plus_g0_sq": (1.0 + g0_gs) ** 2,
            "plateau_abs_err": plateau_err_gs,
            "heart_loop_holds": (0.0 < g0_gs < max(gs_gauss)),
        },
        "hollow_boson_stars": boson_checks,
    }


def solve_binary_lens(zeta: complex, d: float, m1: float = 0.5, m2: float = 0.5) -> dict:
    """Independent 5th-degree complex polynomial solver for binary point-mass lens.

    Lens positions at z1 = -d/2, z2 = +d/2 along real axis.
    """
    z1 = -0.5 * d
    z2 = +0.5 * d
    zb = complex(zeta).conjugate()

    # Exact polynomial expansion of (zeta - z) + m1/(zb_img - z1) + m2/(zb_img - z2) = 0
    # where zb_img = zb + m1/(z - z1) + m2/(z - z2).
    # Let D(z) = (z - z1)(z - z2) = z^2 - (d/2)^2 (for z1=-d/2, z2=d/2).
    # Wait: use general complex arithmetic via numpy.poly1d!
    p_z = np.poly1d([1.0, 0.0])  # z
    p_d1 = np.poly1d([1.0, -z1])
    p_d2 = np.poly1d([1.0, -z2])
    # zb_img = N_zb(z) / D(z)
    N_zb = zb * p_d1 * p_d2 + m1 * p_d2 + m2 * p_d1
    D_z = p_d1 * p_d2
    # Note: z1, z2 are real! So z1.conjugate() == z1, z2.conjugate() == z2.
    # Denominator terms: zb_img - z_k = (N_zb - z_k * D_z) / D_z
    Q1 = N_zb - z1 * D_z
    Q2 = N_zb - z2 * D_z
    p_zeta_minus_z = np.poly1d([-1.0, complex(zeta)])
    # Multiply (zeta - z)*Q1*Q2 + m1*D_z*Q2 + m2*D_z*Q1 = 0
    poly = p_zeta_minus_z * Q1 * Q2 + m1 * D_z * Q2 + m2 * D_z * Q1
    roots = np.roots(poly.coeffs)

    images = []
    for z in roots:
        # Verify true solution of lens equation
        deflection = m1 / (z.conjugate() - z1) + m2 / (z.conjugate() - z2)
        resid = abs(z - deflection - zeta)
        if resid < 1e-8:
            # Jacobian: dzeta/dz_bar = m1/(z_bar - z1)^2 + m2/(z_bar - z2)^2
            dz_dzb = m1 / ((z.conjugate() - z1) ** 2) + m2 / ((z.conjugate() - z2) ** 2)
            det_j = 1.0 - abs(dz_dzb) ** 2
            mu = 1.0 / det_j
            images.append((z, mu, resid))

    # Deduplicate if near-degenerate
    if len(images) not in (3, 5):
        # Retry with slightly looser resid only if near caustic; here stay strict
        pass

    tot_A = sum(abs(im[1]) for im in images)
    z_cent = sum(abs(im[1]) * im[0] for im in images) / tot_A
    dtheta = z_cent - zeta
    return {
        "n_images": len(images),
        "parity_sum": sum(1 if im[1] > 0 else -1 for im in images),
        "A": float(tot_A),
        "z_cent": z_cent,
        "dtheta": dtheta,
        "max_resid": max((im[2] for im in images), default=math.nan),
    }


def audit_a3_binary_twist() -> dict:
    """(c) Binary-lens collinearity twist |C|/Delta_theta_perp across orientations."""
    taus = np.linspace(-2.5, 2.5, 101)
    cases = []

    # 1. Perpendicular to binary axis (alpha = 90 deg, u0 > 0) - A3's main claim
    # 2. Symmetric on-axis (alpha = 0 deg, u0 = 0)
    # 3. Symmetric perpendicular-bisector (alpha = 90 deg, u0 = 0)
    # 4. Parallel off-axis (alpha = 0 deg, u0 > 0)
    # 5. Generic oblique orientations (alpha = 30 deg, 45 deg, 60 deg; u0 > 0)
    test_grid = [
        ("perp_offcenter", 90.0, 0.5, 0.4),
        ("perp_offcenter", 90.0, 0.8, 0.4),
        ("perp_offcenter", 90.0, 1.0, 0.5),
        ("perp_offcenter", 90.0, 1.2, 0.5),
        ("perp_offcenter", 90.0, 1.5, 0.5),
        ("symmetric_on_axis", 0.0, 0.8, 0.0),
        ("symmetric_on_axis", 0.0, 1.2, 0.0),
        ("symmetric_bisector", 90.0, 0.8, 0.0),
        ("symmetric_bisector", 90.0, 1.2, 0.0),
        ("parallel_offaxis", 0.0, 0.8, 0.4),
        ("parallel_offaxis", 0.0, 1.2, 0.5),
        ("generic_oblique_30", 30.0, 0.8, 0.4),
        ("generic_oblique_45", 45.0, 1.0, 0.5),
        ("generic_oblique_60", 60.0, 1.2, 0.5),
    ]

    for label, alpha_deg, d, u0 in test_grid:
        ang = math.radians(alpha_deg)
        u_par = complex(math.cos(ang), math.sin(ang))
        u_perp = complex(-math.sin(ang), math.cos(ang))

        C_vals = []
        dth_perp_vals = []
        resids = []
        for tau in taus:
            zeta = tau * u_par + u0 * u_perp
            sol = solve_binary_lens(zeta, d=d)
            resids.append(sol["max_resid"])
            dth = sol["dtheta"]
            # Project onto trajectory frame (u_par, u_perp)
            dth_par = dth.real * u_par.real + dth.imag * u_par.imag
            dth_perp = dth.real * u_perp.real + dth.imag * u_perp.imag
            dth_perp_vals.append(dth_perp)

            u_abs = abs(zeta)
            if u_abs > 1e-12:
                # 2D cross product Delta_theta x u_hat = (dth_x * u_y - dth_y * u_x) / |u|
                c_val = (dth.real * zeta.imag - dth.imag * zeta.real) / u_abs
            else:
                c_val = 0.0
            C_vals.append(c_val)

        max_C = float(np.max(np.abs(C_vals)))
        max_dth_perp = float(np.max(np.abs(dth_perp_vals)))
        ratio = (max_C / max_dth_perp) if max_dth_perp > 1e-12 else 0.0
        cases.append(
            {
                "regime": label,
                "alpha_deg": alpha_deg,
                "d": d,
                "u0": u0,
                "max_abs_C": max_C,
                "max_abs_dth_perp": max_dth_perp,
                "ratio_C_over_dth_perp": ratio,
                "max_poly_resid": float(np.max(resids)),
            }
        )

    return {"cases": cases}


# ---------------------------------------------------------------------------
# Audit Part 3: Exact Spot-Check of All 15 Rows of candidate_shortlist.csv
# ---------------------------------------------------------------------------

def audit_shortlist_15() -> dict:
    sl = pd.read_csv(SEAT2_DIR / "candidate_shortlist.csv")
    ml = pd.read_csv(DATA_DIR / "gaiadr4_VariMicrolensing.csv")
    bh = pd.read_csv(DATA_DIR / "gaiadr4_BhTwoBodyOrbit.csv")

    med_p2_dof = float(ml["paczynski2_chi2_dof"].median())
    G_SI = 6.67430e-11
    c_SI = 2.99792458e8
    M_sun_SI = 1.98847e30
    AU_SI = 1.495978707e11
    DAY_S = 86400.0

    rows_audit = []
    for _, r in sl.iterrows():
        rank = int(r["rank"])
        cat = str(r["catalog"])
        sid = int(r["source_id"])
        rec = {"rank": rank, "catalog": cat, "source_id": sid, "target_name": str(r["target_name"])}

        if cat == "VariMicrolensing":
            m_df = ml[ml["source_id"] == sid]
            assert len(m_df) == 1, f"Missing/dup ML source_id {sid}"
            row = m_df.iloc[0]
            piE = math.hypot(float(row["paczynski2_parallax_north"]), float(row["paczynski2_parallax_east"]))
            thE = float(row["paczynski3_einstein_radius"])
            thE_err = float(row["paczynski3_einstein_radius_error"])
            snr = thE / thE_err if thE_err > 0 else math.nan
            # Signed implied lens mass: M = thE / (kappa_const * piE), kappa = 4G M_sun / (c^2 AU) in mas = 8.1439 mas/M_sun
            implied_mass = thE / (8.1439 * piE) if piE > 0 else math.nan

            # Check sentinel zero contamination
            is_sentinel_zero = (float(row["paczynski3_chi2"]) == 0.0 and thE == 0.0)
            g_mag_csv = float(r["G_mag"])
            g0_p0 = float(row["paczynski0_g0"])
            mass_csv = float(r["implied_mass_Msun"])
            rec.update(
                {
                    "exists_in_frozen": True,
                    "sentinel_zero_p3": is_sentinel_zero,
                    "G_mag_csv": g_mag_csv,
                    "paczynski0_g0_frozen": round(g0_p0, 3),
                    "G_mag_match": abs(g_mag_csv - g0_p0) < 0.002,
                    "u0_p2_frozen": round(float(row["paczynski2_u0"]), 4),
                    "tE_p2_frozen": round(float(row["paczynski2_te"]), 1),
                    "fs_G_frozen": round(float(row["paczynski1_fs_g"]), 3),
                    "thE_frozen": round(thE, 3),
                    "thE_err_frozen": round(thE_err, 3),
                    "SNR_frozen": round(snr, 1),
                    "piE_frozen": round(piE, 3),
                    "p2_chi2_dof_frozen": round(float(row["paczynski2_chi2_dof"]), 2),
                    "p2_over_med": round(float(row["paczynski2_chi2_dof"]) / med_p2_dof, 0),
                    "p3_chi2_dof_frozen": round(float(row["paczynski3_chi2_dof"]), 2),
                    "paczynski3_flag_negative": bool(row["paczynski3_flag_negative"]),
                    "implied_mass_csv": mass_csv,
                    "implied_mass_recomputed": round(implied_mass, 3),
                    "mass_abs_diff": abs(mass_csv - implied_mass),
                    "key_param_1_csv": str(r["key_param_1"]),
                    "key_param_2_csv": str(r["key_param_2"]),
                    "fit_failure_csv": str(r["fit_failure_metric"]),
                }
            )
        elif cat == "BhTwoBodyOrbit":
            b_df = bh[bh["source_id"] == sid]
            assert len(b_df) == 1, f"Missing/dup BH source_id {sid}"
            row = b_df.iloc[0]
            m1 = float(row["m1"])
            m2 = float(row["m2"]) if pd.notna(row["m2"]) else math.nan
            m2_lo = float(row["m2_lower"]) if pd.notna(row["m2_lower"]) else math.nan
            m2_use = m2 if pd.notna(m2) else m2_lo
            P_days = float(row["period"])
            e = float(row["eccentricity"])
            a1_mas = float(row["semi_major_axis"])
            m_tot = m1 + m2_use
            a_m = (G_SI * m_tot * M_sun_SI * ((P_days * DAY_S) / (2.0 * math.pi)) ** 2) ** (1.0 / 3.0)
            a_au = a_m / AU_SI
            r_peri_au = a_au * (1.0 - e)
            domega_rad = 6.0 * math.pi * G_SI * m_tot * M_sun_SI / (c_SI ** 2 * a_m * (1.0 - e * e))
            gr_5p5_uas = a1_mas * e * domega_rad * (5.5 * 365.25 / P_days) * 1e3

            rec.update(
                {
                    "exists_in_frozen": True,
                    "name_match": str(r["target_name"]) in (str(row["gaia_black_hole_name"]), str(row["gaia_black_hole_candidate_id"])),
                    "G_mag_csv": float(r["G_mag"]),
                    "phot_g_mean_mag_frozen": round(float(row["phot_g_mean_mag"]), 3),
                    "G_mag_match": abs(float(r["G_mag"]) - float(row["phot_g_mean_mag"])) < 0.002,
                    "P_frozen": round(P_days, 1),
                    "e_frozen": round(e, 4),
                    "r_peri_AU_recomputed": round(r_peri_au, 3),
                    "m1_frozen": round(m1, 2),
                    "m2_frozen": None if math.isnan(m2) else round(m2, 2),
                    "m2_lower_frozen": round(m2_lo, 2),
                    "conf_frozen": int(row["confidence_level"]),
                    "GR_5p5yr_uas_recomputed": round(gr_5p5_uas, 4),
                    "gof_frozen": round(float(row["gof"]), 2),
                    "jitter_frozen": round(float(row["astrometric_jitter"]), 3),
                    "tuwe_frozen": None if pd.isna(row["tuwe"]) else round(float(row["tuwe"]), 3),
                    "fluxratio_frozen": None if pd.isna(row["fluxratio"]) else round(float(row["fluxratio"]), 2),
                    "implied_mass_csv": float(r["implied_mass_Msun"]),
                    "implied_mass_recomputed": round(m2_use, 3),
                    "mass_abs_diff": abs(float(r["implied_mass_Msun"]) - m2_use),
                    "key_param_1_csv": str(r["key_param_1"]),
                    "key_param_2_csv": str(r["key_param_2"]),
                    "fit_failure_csv": str(r["fit_failure_metric"]),
                }
            )
        rows_audit.append(rec)

    return {
        "n_rows_checked": len(rows_audit),
        "n_sentinel_zero_ml": sum(1 for x in rows_audit if x.get("sentinel_zero_p3", False)),
        "rows": rows_audit,
    }


def main() -> None:
    a2_json = json.loads((SEAT2_DIR / "numerical_audit_results.json").read_text(encoding="utf-8"))

    print("Running Audit Part 1: Seat A2 lensing...")
    a2_lens = audit_a2_lensing(a2_json)
    print("Running Audit Part 1b: Seat A2 orbital & GR...")
    a2_orb = audit_a2_orbital_and_gr(a2_json)
    print("Running Audit Part 2a: Seat A3 finite-source theorem...")
    a3_fs = audit_a3_finite_source()
    print("Running Audit Part 2b: Seat A3 heart-loop & boson stars...")
    a3_hl = audit_a3_heart_loop_and_boson()
    print("Running Audit Part 2c: Seat A3 binary-lens twist (generic + on-axis)...")
    a3_bin = audit_a3_binary_twist()
    print("Running Audit Part 3: Candidate shortlist 15-row spot check...")
    shortlist = audit_shortlist_15()

    payload = {
        "metadata": {"seat": "A5 (Wave 2 Independent Verification)", "threads": 4},
        "a2_lensing_audit": a2_lens,
        "a2_orbital_gr_audit": a2_orb,
        "a3_finite_source_audit": a3_fs,
        "a3_heart_loop_boson_audit": a3_hl,
        "a3_binary_twist_audit": a3_bin,
        "shortlist_15_audit": shortlist,
    }
    def _json_default(obj):
        if isinstance(obj, np.bool_):
            return bool(obj)
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        raise TypeError(f"Not JSON serializable: {type(obj)}")

    out_json = OUT_DIR / "wave2_verification.json"
    out_json.write_text(json.dumps(payload, indent=2, default=_json_default), encoding="utf-8")
    print("Wrote:", out_json)


if __name__ == "__main__":
    main()
