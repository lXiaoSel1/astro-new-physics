"""Independent Gravitational Lensing Reference Harness (Seat A5, Wave 1).

Strictly derived from first principles for spherically symmetric density profiles:
  (a) Point mass (regularized Plummer/Gaussian limit + exact delta limit)
  (b) Uniform solid sphere of radius R_s
  (c) Infinitely thin spherical shell of radius R_s
  (d) Gaussian spherical shell of radius R_s and thickness Delta_R / R_s = 0.1

CPU-only, thread-capped (4 threads), RAM-bounded (<3 GB).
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
from scipy import integrate, optimize, special


OUT_DIR = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# 1. Exact analytical projected enclosed mass M_cyl(b) / M (R_s = 1 units)
# ---------------------------------------------------------------------------

def mcyl_point_exact(b: float) -> float:
    return 1.0 if b > 0.0 else 0.0


def mcyl_solid_sphere_exact(b: float, r_s: float = 1.0) -> float:
    if b <= 0.0:
        return 0.0
    if b >= r_s:
        return 1.0
    x = b / r_s
    return 1.0 - (1.0 - x * x) ** 1.5


def mcyl_thin_shell_exact(b: float, r_s: float = 1.0) -> float:
    if b <= 0.0:
        return 0.0
    if b >= r_s:
        return 1.0
    x = b / r_s
    return 1.0 - math.sqrt(1.0 - x * x)


# ---------------------------------------------------------------------------
# 2. Direct 2D / Abel numerical quadrature of 3D density rho(r)
# ---------------------------------------------------------------------------

def mcyl_solid_sphere_quad2d(b: float, r_s: float = 1.0) -> float:
    """Direct 2D (s, z) quadrature of uniform solid sphere rho(r) = 3/(4*pi*R_s^3) Theta(R_s - r)."""
    if b <= 0.0:
        return 0.0
    s_max = min(b, r_s)
    rho0 = 3.0 / (4.0 * math.pi * r_s ** 3)

    def integrand_s(s: float) -> float:
        z_max = math.sqrt(max(0.0, r_s * r_s - s * s))
        sigma_s, _ = integrate.quad(lambda z: 2.0 * rho0, 0.0, z_max, epsabs=1e-14, epsrel=1e-13, limit=100)
        return 2.0 * math.pi * s * sigma_s

    val, _ = integrate.quad(integrand_s, 0.0, s_max, epsabs=1e-14, epsrel=1e-13, limit=200)
    return float(val)


def mcyl_thin_shell_abel_quad(b: float, r_s: float = 1.0) -> float:
    """Direct numerical quadrature of the Abel-projected surface density of a thin spherical shell.

    Surface density: Sigma(s) = M / (2*pi*R_s * sqrt(R_s^2 - s^2)) for s < R_s.
    Using substitution s = R_s * sin(phi) removes the integrable endpoint singularity cleanly.
    Also cross-checked via direct 1D adaptive quadrature with algebraic weight at s = R_s.
    """
    if b <= 0.0:
        return 0.0
    s_max = min(b, r_s)
    phi_max = math.asin(min(1.0, s_max / r_s))
    # 2*pi*s*Sigma(s) ds = (s / (R_s * sqrt(R_s^2 - s^2))) ds
    # With s = R_s sin(phi), ds = R_s cos(phi) dphi -> integrand is sin(phi) dphi
    val, _ = integrate.quad(lambda phi: math.sin(phi), 0.0, phi_max, epsabs=1e-14, epsrel=1e-13, limit=200)
    return float(val)


def mcyl_thin_shell_direct_s_quad(b: float, r_s: float = 1.0) -> float:
    """Direct s-space adaptive quadrature of 2*pi*s*Sigma(s) with weight='alg' near R_s."""
    if b <= 0.0:
        return 0.0
    s_max = min(b, r_s)
    if s_max < r_s:
        val, _ = integrate.quad(
            lambda s: s / (r_s * math.sqrt(r_s * r_s - s * s)),
            0.0,
            s_max,
            epsabs=1e-14,
            epsrel=1e-13,
            limit=200,
        )
    else:
        val, _ = integrate.quad(
            lambda s: s / (r_s * math.sqrt(r_s + s)),
            0.0,
            r_s,
            weight="alg",
            wvar=(0.0, -0.5),
            epsabs=1e-14,
            epsrel=1e-13,
            limit=200,
        )
    return float(val)


class GaussianShellProfile:
    """Normalized 3D Gaussian spherical shell: rho(r) propto exp(-(r - R_s)^2 / (2 * delta_r^2))."""

    def __init__(self, r_s: float = 1.0, delta_over_r: float = 0.1):
        self.r_s = float(r_s)
        self.delta_over_r = float(delta_over_r)
        self.sigma = self.r_s * self.delta_over_r
        # Compute normalization Z = int_0^inf 4*pi*r^2 exp(-(r-R_s)^2 / (2 sigma^2)) dr
        r_hi = self.r_s + 20.0 * self.sigma
        val, _ = integrate.quad(
            lambda r: 4.0 * math.pi * r * r * math.exp(-0.5 * ((r - self.r_s) / self.sigma) ** 2),
            0.0,
            r_hi,
            points=[self.r_s],
            epsabs=1e-14,
            epsrel=1e-13,
            limit=300,
        )
        self.norm = float(val)

    def rho(self, r: float) -> float:
        t = (r - self.r_s) / self.sigma
        if abs(t) > 38.0:
            return 0.0
        return math.exp(-0.5 * t * t) / self.norm

    def sigma_surface_quad(self, s: float) -> float:
        """Abel transform Sigma(s) = 2 int_0^inf rho(sqrt(s^2 + z^2)) dz."""
        r_hi = self.r_s + 14.0 * self.sigma
        if s >= r_hi:
            return 0.0
        z_hi = math.sqrt(max(0.0, r_hi * r_hi - s * s))
        pts = []
        if s < self.r_s:
            pts.append(math.sqrt(self.r_s * self.r_s - s * s))
        val, _ = integrate.quad(
            lambda z: 2.0 * self.rho(math.hypot(s, z)),
            0.0,
            z_hi,
            points=pts if pts else None,
            epsabs=1e-14,
            epsrel=1e-12,
            limit=200,
        )
        return float(val)

    def mcyl_quad2d(self, b: float) -> float:
        """Direct 2D (s, z) numerical quadrature of M_cyl(b) / M."""
        if b <= 0.0:
            return 0.0
        pts = [self.r_s] if self.r_s < b else None
        val, _ = integrate.quad(
            lambda s: 2.0 * math.pi * s * self.sigma_surface_quad(s),
            0.0,
            b,
            points=pts,
            epsabs=1e-13,
            epsrel=1e-11,
            limit=200,
        )
        return float(val)

    def mcyl_1d_shell_cap(self, b: float) -> float:
        """Independent 1D spherical-cap shell quadrature for M_cyl(b) / M."""
        if b <= 0.0:
            return 0.0
        r_hi = self.r_s + 14.0 * self.sigma
        pts_in = [self.r_s] if self.r_s < b else None
        part1, _ = integrate.quad(
            lambda r: 4.0 * math.pi * r * r * self.rho(r),
            0.0,
            min(b, r_hi),
            points=pts_in,
            epsabs=1e-14,
            epsrel=1e-13,
            limit=200,
        )
        part2 = 0.0
        if b < r_hi:
            pts_out = [self.r_s] if b < self.r_s < r_hi else None
            part2, _ = integrate.quad(
                lambda r: 4.0 * math.pi * r * r * self.rho(r) * (1.0 - math.sqrt(max(0.0, 1.0 - (b / r) ** 2))),
                b,
                r_hi,
                points=pts_out,
                epsabs=1e-14,
                epsrel=1e-13,
                limit=200,
            )
        return float(part1 + part2)


def mcyl_point_plummer_quad2d(b: float, eps: float) -> float:
    """Regularized point-mass (Plummer sphere with core radius eps) via 2D quadrature."""
    if b <= 0.0:
        return 0.0
    # Exact Sigma_Plummer(s) = M * eps^2 / (pi * (s^2 + eps^2)^2), checked via z-quadrature
    def sigma_plummer(s: float) -> float:
        # Use z = sqrt(s^2+eps^2) * tan(theta) substitution to integrate to infinity cleanly
        scale = math.hypot(s, eps)
        val, _ = integrate.quad(
            lambda th: 2.0 * (3.0 / (4.0 * math.pi)) * (eps ** 2) * (math.cos(th) ** 3) / (scale ** 4),
            0.0,
            0.5 * math.pi,
            epsabs=1e-14,
            epsrel=1e-13,
            limit=100,
        )
        return float(val)

    val, _ = integrate.quad(
        lambda s: 2.0 * math.pi * s * sigma_plummer(s),
        0.0,
        b,
        points=[eps] if eps < b else None,
        epsabs=1e-13,
        epsrel=1e-12,
        limit=200,
    )
    return float(val)


# ---------------------------------------------------------------------------
# 3. 1D Radial Lens Models & Root-Bracketing Solver
# ---------------------------------------------------------------------------

class RadialLensModel:
    """Base interface for axisymmetric lens in Einstein units (R_E = 1, M = 1)."""

    def mcyl(self, abs_y: float) -> float:
        raise NotImplementedError

    def dm_dy(self, abs_y: float) -> float:
        """Derivative d m_cyl(|y|) / d|y|."""
        raise NotImplementedError

    def split_points(self) -> list:
        return [0.0]

    def alpha(self, y: float) -> float:
        """Signed deflection angle alpha(y) = m_cyl(|y|) / y with smooth y->0 limit."""
        ay = abs(y)
        if ay < 1e-14:
            return 0.0
        return self.mcyl(ay) / y

    def lens_eq(self, y: float, u: float) -> float:
        return y - self.alpha(y) - u

    def du_dy(self, y: float) -> float:
        """Radial eigenvalue du/dy = 1 + m_cyl(|y|)/y^2 - m_cyl'(|y|)/|y|."""
        ay = abs(y)
        if ay < 1e-12:
            # Taylor expansion for smooth/thin profiles
            return self.du_dy_origin()
        m = self.mcyl(ay)
        mp = self.dm_dy(ay)
        return 1.0 + m / (y * y) - mp / ay

    def du_dy_origin(self) -> float:
        raise NotImplementedError

    def du_dy_fd(self, y: float, h: float = 1e-7) -> float:
        """Independent central finite-difference check of du/dy."""
        return ((y + h - self.alpha(y + h)) - (y - h - self.alpha(y - h))) / (2.0 * h)


class PointMassLens(RadialLensModel):
    def mcyl(self, abs_y: float) -> float:
        return 1.0 if abs_y > 0.0 else 0.0

    def dm_dy(self, abs_y: float) -> float:
        return 0.0

    def du_dy_origin(self) -> float:
        return math.inf


class ThinShellLens(RadialLensModel):
    def __init__(self, xi: float):
        self.xi = float(xi)

    def split_points(self) -> list:
        return [-self.xi, 0.0, self.xi]

    def mcyl(self, abs_y: float) -> float:
        return mcyl_thin_shell_exact(abs_y, self.xi)

    def dm_dy(self, abs_y: float) -> float:
        if abs_y >= self.xi:
            return 0.0
        return (abs_y / (self.xi ** 2)) / math.sqrt(max(1e-30, 1.0 - (abs_y / self.xi) ** 2))

    def alpha(self, y: float) -> float:
        ay = abs(y)
        if ay < 1e-14:
            return 0.0
        if ay >= self.xi:
            return 1.0 / y
        x = ay / self.xi
        # Numerically stable form near y = 0: (1 - sqrt(1-x^2))/y = y / (xi^2 * (1 + sqrt(1-x^2)))
        return y / (self.xi * self.xi * (1.0 + math.sqrt(1.0 - x * x)))

    def du_dy_origin(self) -> float:
        return 1.0 - 1.0 / (2.0 * self.xi * self.xi)


class SolidSphereLens(RadialLensModel):
    def __init__(self, xi: float):
        self.xi = float(xi)

    def split_points(self) -> list:
        return [-self.xi, 0.0, self.xi]

    def mcyl(self, abs_y: float) -> float:
        return mcyl_solid_sphere_exact(abs_y, self.xi)

    def dm_dy(self, abs_y: float) -> float:
        if abs_y >= self.xi:
            return 0.0
        x = abs_y / self.xi
        return 3.0 * (abs_y / (self.xi ** 2)) * math.sqrt(max(0.0, 1.0 - x * x))

    def alpha(self, y: float) -> float:
        ay = abs(y)
        if ay < 1e-14:
            return 0.0
        if ay >= self.xi:
            return 1.0 / y
        x = ay / self.xi
        c = math.sqrt(1.0 - x * x)
        # 1 - c^3 = (1 - c)(1 + c + c^2) = x^2 * (1 + c + c^2) / (1 + c)
        return y * (1.0 + c + c * c) / (self.xi * self.xi * (1.0 + c))

    def du_dy_origin(self) -> float:
        return 1.0 - 3.0 / (2.0 * self.xi * self.xi)


class GaussianShellLens(RadialLensModel):
    """Pre-tabulated high-accuracy spline + exact quadrature evaluator for Gaussian shell."""

    def __init__(self, xi: float, delta_over_r: float = 0.1):
        self.xi = float(xi)
        self.delta_over_r = float(delta_over_r)
        self.profile = GaussianShellProfile(r_s=self.xi, delta_over_r=self.delta_over_r)
        # Build dense exact lookup + cubic spline for fast root bracketing,
        # then refine final observables with direct 1D shell-cap quadrature!
        self.r_cut = self.xi * (1.0 + 14.0 * self.delta_over_r)
        from scipy.interpolate import CubicSpline

        grid = np.unique(
            np.concatenate([
                np.linspace(0.0, max(0.0, self.xi - 6.0 * self.profile.sigma), 120),
                np.linspace(max(0.0, self.xi - 6.0 * self.profile.sigma), self.r_cut, 500),
            ])
        )
        m_vals = np.array([self.profile.mcyl_1d_shell_cap(float(b)) for b in grid])
        self._spline = CubicSpline(grid, m_vals, bc_type="natural")
        # Exact quadratic coefficient at origin: m_cyl(b) ~ pi * Sigma(0) * b^2
        self.sigma0 = self.profile.sigma_surface_quad(0.0)

    def mcyl(self, abs_y: float) -> float:
        if abs_y <= 0.0:
            return 0.0
        if abs_y >= self.r_cut:
            return 1.0
        return float(self._spline(abs_y))

    def dm_dy(self, abs_y: float) -> float:
        if abs_y <= 0.0 or abs_y >= self.r_cut:
            return 0.0
        # Exact 2*pi*b*Sigma(b) via Abel transform
        return 2.0 * math.pi * abs_y * self.profile.sigma_surface_quad(abs_y)

    def alpha(self, y: float) -> float:
        ay = abs(y)
        if ay < 1e-10:
            return math.pi * self.sigma0 * y
        if ay >= self.r_cut:
            return 1.0 / y
        # Direct exact shell-cap quadrature for high accuracy
        return self.profile.mcyl_1d_shell_cap(ay) / y

    def du_dy_origin(self) -> float:
        return 1.0 - math.pi * self.sigma0


def solve_radial_images(
    model: RadialLensModel,
    u: float,
    y_max: float = 10.0,
    n_grid: int = 80000,
    use_fd_check: bool = True,
) -> dict:
    """Find all radial images on (-y_max, y_max) via domain-split dense-grid root bracketing + brentq."""
    if u < 0.0:
        raise ValueError("u must be >= 0")

    # Domain boundaries where f(y) can have kinks or 1/y singularity (only for point mass at 0)
    splits = sorted(set([-y_max] + model.split_points() + [y_max]))
    roots = []

    for a, b in zip(splits[:-1], splits[1:]):
        if b - a <= 1e-12:
            continue
        # Distribute grid points proportionally, with minimum 4000 per subinterval
        n_sub = max(4000, int(n_grid * (b - a) / (2.0 * y_max)))
        # Avoid hitting exact 0 for point mass if singular
        eps_a = 1e-9 if (isinstance(model, PointMassLens) and abs(a) < 1e-12) else 0.0
        eps_b = 1e-9 if (isinstance(model, PointMassLens) and abs(b) < 1e-12) else 0.0
        ys = np.linspace(a + eps_a, b - eps_b, n_sub)
        # Fast evaluation using vectorized or cached lens_eq
        if isinstance(model, GaussianShellLens):
            # Use spline during grid scan, then refine with exact alpha in brentq
            ay = np.abs(ys)
            m_arr = np.where(ay >= model.r_cut, 1.0, model._spline(np.minimum(ay, model.r_cut)))
            alpha_arr = np.where(ay < 1e-10, math.pi * model.sigma0 * ys, m_arr / np.where(ay < 1e-10, 1.0, ys))
            fs = ys - alpha_arr - u
        else:
            fs = np.array([model.lens_eq(float(yv), u) for yv in ys])

        # Exact endpoint check (only left endpoint of each subinterval, excluding -y_max)
        if abs(fs[0]) < 1e-13 and a > -y_max:
            roots.append((float(ys[0]), a, b))

        # Sign-change bracketing
        prod = fs[:-1] * fs[1:]
        idx_sign = np.where(prod < 0.0)[0]
        for idx in idx_sign:
            y_lo, y_hi = float(ys[idx]), float(ys[idx + 1])
            root = optimize.brentq(lambda yv: model.lens_eq(yv, u), y_lo, y_hi, xtol=1e-13, rtol=1e-13)
            roots.append((float(root), a, b))

        # Near-zero interior points (for tangent touches)
        idx_zero = np.where(np.abs(fs[1:-1]) < 1e-12)[0] + 1
        for idx in idx_zero:
            roots.append((float(ys[idx]), a, b))

    # Deduplicate roots that are within 1e-8 of each other
    roots.sort(key=lambda item: item[0])
    dedup = []
    for r, sub_a, sub_b in roots:
        if not dedup or abs(r - dedup[-1][0]) > 1e-7:
            dedup.append((r, sub_a, sub_b))

    images = []
    total_A = 0.0
    weighted_y = 0.0
    max_fd_rel_err = 0.0

    for y_i, sub_a, sub_b in dedup:
        # Check if root sits right on a kink boundary (e.g. ThinShellLens at y = -xi when u = 1/xi - xi)
        on_kink = False
        if isinstance(model, ThinShellLens) and abs(abs(y_i) - model.xi) < 1e-9:
            on_kink = True
            # Exterior side has finite du/dy = 1 + 1/xi^2; interior side has du/dy -> -inf (mu_int = 0)
            y_i = math.copysign(model.xi, y_i)
            du = 1.0 + 1.0 / (model.xi ** 2)
            det_j = (u / y_i) * du
            mu_i = 1.0 / det_j
        else:
            du = model.du_dy(y_i)
            if use_fd_check and abs(du) > 1e-10:
                h = min(1e-7, 0.25 * min(abs(y_i - sub_a), abs(sub_b - y_i)))
                if h > 1e-11:
                    du_fd = model.du_dy_fd(y_i, h=h)
                    rel_fd = abs(du - du_fd) / max(1.0, abs(du))
                    max_fd_rel_err = max(max_fd_rel_err, rel_fd)
            lam_t = u / y_i if abs(y_i) > 1e-14 else model.du_dy_origin()
            det_j = lam_t * du
            mu_i = math.inf if abs(det_j) < 1e-15 else 1.0 / det_j

        abs_mu = abs(mu_i)
        total_A += abs_mu
        weighted_y += abs_mu * y_i
        images.append(
            {
                "y": float(y_i),
                "mu": float(mu_i),
                "abs_mu": float(abs_mu),
                "parity": "+" if mu_i > 0 else "-",
                "du_dy": float(du),
                "on_kink": on_kink,
            }
        )

    y_cent = weighted_y / total_A if (total_A > 0.0 and math.isfinite(total_A)) else math.nan
    delta_theta = y_cent - u if math.isfinite(y_cent) else math.nan

    return {
        "u": float(u),
        "n_images": len(images),
        "images": images,
        "A_total": float(total_A),
        "y_cent": float(y_cent),
        "delta_theta": float(delta_theta),
        "max_du_dy_fd_rel_err": float(max_fd_rel_err),
    }


def pspl_exact(u: float) -> tuple:
    a_pspl = (u * u + 2.0) / (u * math.sqrt(u * u + 4.0))
    dtheta_pspl = u / (u * u + 2.0)
    return a_pspl, dtheta_pspl


def main() -> None:
    b_ratios = [0.0, 0.05, 0.1, 0.25, 0.5, 0.75, 0.9, 0.95, 0.99, 0.999, 1.0, 1.001, 1.05, 1.2, 1.5, 2.0]

    # -----------------------------------------------------------------------
    # Verification 1: Projected enclosed mass M_cyl(b) / M
    # -----------------------------------------------------------------------
    mcyl_checks = {
        "solid_sphere": [],
        "thin_shell": [],
        "gaussian_shell_0p1": [],
        "gaussian_shell_to_thin_limit": [],
        "point_mass_plummer_limit": [],
    }

    max_thin_shell_rel_err = 0.0
    max_solid_sphere_rel_err = 0.0
    max_gshell_2d_vs_1d_rel_err = 0.0

    gshell_01 = GaussianShellProfile(r_s=1.0, delta_over_r=0.1)

    for b in b_ratios:
        # Solid sphere
        ss_exact = mcyl_solid_sphere_exact(b, 1.0)
        ss_q2d = mcyl_solid_sphere_quad2d(b, 1.0)
        ss_rel = abs(ss_q2d - ss_exact) / ss_exact if ss_exact > 0 else abs(ss_q2d)
        max_solid_sphere_rel_err = max(max_solid_sphere_rel_err, ss_rel)
        mcyl_checks["solid_sphere"].append(
            {"b_over_Rs": b, "exact": ss_exact, "quad2d": ss_q2d, "rel_err": ss_rel}
        )

        # Thin shell
        ts_exact = mcyl_thin_shell_exact(b, 1.0)
        ts_abel = mcyl_thin_shell_abel_quad(b, 1.0)
        ts_squad = mcyl_thin_shell_direct_s_quad(b, 1.0)
        rel_abel = abs(ts_abel - ts_exact) / ts_exact if ts_exact > 0 else abs(ts_abel)
        rel_squad = abs(ts_squad - ts_exact) / ts_exact if ts_exact > 0 else abs(ts_squad)
        max_thin_shell_rel_err = max(max_thin_shell_rel_err, rel_abel, rel_squad)
        mcyl_checks["thin_shell"].append(
            {
                "b_over_Rs": b,
                "exact": ts_exact,
                "abel_quad": ts_abel,
                "direct_s_quad": ts_squad,
                "rel_err_abel": rel_abel,
                "rel_err_s_quad": rel_squad,
            }
        )

        # Gaussian shell (Delta R / R_s = 0.1)
        gs_2d = gshell_01.mcyl_quad2d(b)
        gs_1d = gshell_01.mcyl_1d_shell_cap(b)
        gs_rel = abs(gs_2d - gs_1d) / gs_1d if gs_1d > 0 else abs(gs_2d)
        max_gshell_2d_vs_1d_rel_err = max(max_gshell_2d_vs_1d_rel_err, gs_rel)
        mcyl_checks["gaussian_shell_0p1"].append(
            {
                "b_over_Rs": b,
                "quad2d": gs_2d,
                "quad1d_shell_cap": gs_1d,
                "rel_err_2d_vs_1d": gs_rel,
                "diff_vs_thin_exact": gs_1d - ts_exact,
            }
        )

    # Smooth 3D Gaussian shell limit -> thin shell as Delta R / R_s -> 0 (at b/R_s = 0.5, 0.9, 1.0, 1.2)
    for delta in [0.1, 0.03, 0.01, 0.003, 0.001]:
        gp = GaussianShellProfile(r_s=1.0, delta_over_r=delta)
        row = {"delta_over_Rs": delta}
        for b_test in [0.5, 0.9, 1.0, 1.2]:
            val = gp.mcyl_quad2d(b_test)
            ex = mcyl_thin_shell_exact(b_test, 1.0)
            row[f"b_{b_test}_val"] = val
            row[f"b_{b_test}_abs_diff_vs_thin"] = abs(val - ex)
        mcyl_checks["gaussian_shell_to_thin_limit"].append(row)

    # Point-mass Plummer regularization limit -> 1 as eps -> 0 (at b = 0.1, 0.5, 1.0)
    for eps in [1e-1, 1e-2, 1e-3, 1e-4]:
        row = {"eps": eps}
        for b_test in [0.1, 0.5, 1.0]:
            val = mcyl_point_plummer_quad2d(b_test, eps)
            row[f"b_{b_test}_val"] = val
            row[f"b_{b_test}_rel_err_vs_1"] = abs(1.0 - val)
        mcyl_checks["point_mass_plummer_limit"].append(row)

    # -----------------------------------------------------------------------
    # Verification 2: Exact PSPL recovery (xi -> 0) and solver grid convergence
    # -----------------------------------------------------------------------
    u_list = [0.05, 0.2, 0.5, 1.0, 1.5, 2.0]
    xi_list = [0.5, 1.0, 1.5, 2.0]

    pspl_checks = []
    pm_lens = PointMassLens()
    for u in u_list:
        a_ex, dt_ex = pspl_exact(u)
        res_pm = solve_radial_images(pm_lens, u, y_max=10.0, n_grid=80000)
        pspl_checks.append(
            {
                "u": u,
                "A_exact": a_ex,
                "A_solver": res_pm["A_total"],
                "A_rel_err": abs(res_pm["A_total"] - a_ex) / a_ex,
                "dtheta_exact": dt_ex,
                "dtheta_solver": res_pm["delta_theta"],
                "dtheta_rel_err": abs(res_pm["delta_theta"] - dt_ex) / dt_ex,
            }
        )

    xi_to_zero_limit = []
    for xi_small in [1e-1, 1e-2, 1e-3, 1e-4]:
        ts_small = ThinShellLens(xi_small)
        max_a_rel = 0.0
        max_dt_rel = 0.0
        max_central_mu = 0.0
        for u in u_list:
            a_ex, dt_ex = pspl_exact(u)
            res = solve_radial_images(ts_small, u, y_max=10.0, n_grid=80000)
            max_a_rel = max(max_a_rel, abs(res["A_total"] - a_ex) / a_ex)
            max_dt_rel = max(max_dt_rel, abs(res["delta_theta"] - dt_ex) / dt_ex)
            # Central image is the one with |y| < xi_small
            for im in res["images"]:
                if abs(im["y"]) < xi_small:
                    max_central_mu = max(max_central_mu, im["abs_mu"])
        xi_to_zero_limit.append(
            {
                "xi": xi_small,
                "max_A_rel_err_vs_PSPL": max_a_rel,
                "max_dtheta_rel_err_vs_PSPL": max_dt_rel,
                "max_central_image_abs_mu": max_central_mu,
                "expected_4_xi_pow_4": 4.0 * (xi_small ** 4),
            }
        )

    # -----------------------------------------------------------------------
    # Verification 3: Reference Tables for Thin Shell, Gaussian Shell (0.1), Solid Sphere
    # -----------------------------------------------------------------------
    tables = {"thin_shell": [], "gaussian_shell_0p1": [], "solid_sphere": []}
    grid_convergence_max_diff = 0.0

    for xi in xi_list:
        ts = ThinShellLens(xi)
        gs = GaussianShellLens(xi, delta_over_r=0.1)
        ss = SolidSphereLens(xi)
        for u in u_list:
            res_ts = solve_radial_images(ts, u, y_max=12.0, n_grid=80000)
            # Grid convergence check on thin shell with 200,000 points
            res_ts_fine = solve_radial_images(ts, u, y_max=12.0, n_grid=200000, use_fd_check=False)
            if res_ts["n_images"] == res_ts_fine["n_images"]:
                grid_convergence_max_diff = max(
                    grid_convergence_max_diff,
                    abs(res_ts["A_total"] - res_ts_fine["A_total"]),
                    abs(res_ts["delta_theta"] - res_ts_fine["delta_theta"]),
                )
            else:
                raise RuntimeError(f"Grid refinement changed image count at xi={xi}, u={u}!")

            res_gs = solve_radial_images(gs, u, y_max=12.0, n_grid=80000)
            res_ss = solve_radial_images(ss, u, y_max=12.0, n_grid=80000)

            a_pspl, dt_pspl = pspl_exact(u)
            for key, res in [("thin_shell", res_ts), ("gaussian_shell_0p1", res_gs), ("solid_sphere", res_ss)]:
                tables[key].append(
                    {
                        "xi": xi,
                        "u": u,
                        "n_images": res["n_images"],
                        "A_total": res["A_total"],
                        "A_pspl": a_pspl,
                        "A_ratio_vs_pspl": res["A_total"] / a_pspl,
                        "delta_theta": res["delta_theta"],
                        "delta_theta_pspl": dt_pspl,
                        "delta_theta_diff_vs_pspl": res["delta_theta"] - dt_pspl,
                        "y_cent": res["y_cent"],
                        "max_du_dy_fd_rel_err": res["max_du_dy_fd_rel_err"],
                        "images": res["images"],
                    }
                )

    # Radial caustic locations for thin shell (xi > 1/sqrt(2))
    caustics = []
    for xi in xi_list:
        if xi <= 1.0 / math.sqrt(2.0):
            u_edge = abs(xi - 1.0 / xi)
            caustics.append({"xi": xi, "regime": "subcritical (xi <= 1/sqrt(2))", "u_edge_kink": u_edge, "u_radial_caustic": None})
        else:
            # c*(1+c) = 1/xi^2
            c_crit = 0.5 * (-1.0 + math.sqrt(1.0 + 4.0 / (xi * xi)))
            x_crit = math.sqrt(1.0 - c_crit * c_crit)
            y_crit = xi * x_crit
            ts = ThinShellLens(xi)
            u_crit = abs(y_crit - ts.alpha(y_crit))
            u_edge = abs(xi - 1.0 / xi)
            caustics.append(
                {
                    "xi": xi,
                    "regime": "supercritical (xi > 1/sqrt(2))",
                    "y_radial_crit": y_crit,
                    "u_radial_caustic": u_crit,
                    "u_edge_kink": u_edge,
                }
            )

    summary = {
        "metadata": {
            "seat": "A5 (Independent Re-Computation & Verification)",
            "threads": 4,
            "units": "M = 1, R_E = 1; angles in units of theta_E",
            "gaussian_shell_convention": "rho(r) propto exp(-(r - R_s)^2 / (2 * DeltaR^2)), DeltaR / R_s = 0.1",
        },
        "verification_gates": {
            "max_thin_shell_mcyl_rel_err": max_thin_shell_rel_err,
            "max_solid_sphere_mcyl_rel_err": max_solid_sphere_rel_err,
            "max_gshell_2d_vs_1d_mcyl_rel_err": max_gshell_2d_vs_1d_rel_err,
            "max_pspl_point_mass_A_rel_err": max(r["A_rel_err"] for r in pspl_checks),
            "max_pspl_point_mass_dtheta_rel_err": max(r["dtheta_rel_err"] for r in pspl_checks),
            "max_grid_convergence_diff_80k_vs_200k": grid_convergence_max_diff,
            "all_gates_pass_1e_8": (
                max_thin_shell_rel_err < 1e-8
                and max_solid_sphere_rel_err < 1e-8
                and max_gshell_2d_vs_1d_rel_err < 1e-8
                and grid_convergence_max_diff < 1e-10
            ),
        },
        "mcyl_checks": mcyl_checks,
        "pspl_checks": pspl_checks,
        "xi_to_zero_limit": xi_to_zero_limit,
        "thin_shell_caustics": caustics,
        "lensing_tables": tables,
    }

    out_path = OUT_DIR / "lens_benchmark.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("Wrote:", out_path)
    print("Verification gates:", json.dumps(summary["verification_gates"], indent=2))
    print("PSPL xi->0 limit:")
    for row in xi_to_zero_limit:
        print(" ", row)
    print("Thin-shell caustics:")
    for row in caustics:
        print(" ", row)


if __name__ == "__main__":
    main()
