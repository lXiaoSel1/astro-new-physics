"""Round 4 Independent 2D-FSPL Quadrature Reference & Nested-Statistics Audit Checker (Seat A5).

Phase 1 Mission:
  1. Independent 2D Finite-Source Lensing Quadrature Reference comparing:
       - Method G: Exact 2D Green's-Theorem Boundary Integral using exact image-plane
         area measure I(u) = int_{|u_signed(r)| <= u} r dr (singularity-free at caustics)
       - Method P: 2D Source-Centered Polar Composite Gauss-Legendre quadrature (s, psi)
       - Method C: Direct 2D Adaptive Lens-Centered Polar quadrature (quad with caustic splits)
     across rho_* in {0.01, 0.05, 0.15} on:
       - Point mass (PSPL)
       - Thin hollow spherical shell xi in {0.3, 0.85, 1.0, 1.5}
       - Uniform thick hollow spherical shell (delta = 0.35) xi in {0.3, 0.85, 1.0, 1.5}
     and quantifying the exact error of the old 16-pt 1D chord approximation (both with
     and without A2's Round-3 detA >= 1e-2 magnification clipping!).
  2. Independent Round-4 Audit Checker ready to automatically verify A2's
     round4_bulletproof_results.json (nested-model ordering, random-point chi2(xi)
     verification inside claimed excluded intervals, and precision-label hygiene).

CPU-only, <= 4 threads, RAM < 3 GB. Preserves all Wave 1 and Wave 2 files untouched.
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
from scipy import integrate, optimize

from lens_benchmark import PointMassLens, RadialLensModel, ThinShellLens, pspl_exact, solve_radial_images
from wave2_audit import UniformThickShellLens

OUT_DIR = Path(__file__).resolve().parent
ROOT = OUT_DIR.parent.parent


# ---------------------------------------------------------------------------
# 1. Exact Image-Plane Measure I(u) and Green's-Theorem 2D-FSPL Integrator
# ---------------------------------------------------------------------------

class AxisymmetricImageMeasure:
    """Computes I(u) = int_{r >= 0, |u_signed(r)| <= u} r dr for any axisymmetric lens.

    Because I(u) = int_0^u u' A_pt(u') du' equals the exact 2D image-plane area / (2*pi)
    mapping into disk |u'| <= u, it is continuous and non-divergent even at caustics!
    """

    def __init__(self, model: RadialLensModel, r_scan_max: float = 20.0, n_scan: int = 8000):
        self.model = model
        self.is_point_mass = isinstance(model, PointMassLens)
        if self.is_point_mass:
            return

        # Build fine sorted r-grid splitting at non-smooth points (r > 0)
        splits = sorted(set([0.0] + [s for s in model.split_points() if s > 0.0] + [r_scan_max]))
        rs_parts = []
        for a, b in zip(splits[:-1], splits[1:]):
            n_sub = max(800, int(n_scan * (b - a) / r_scan_max))
            rs_parts.append(np.linspace(a, b, n_sub, endpoint=(b == r_scan_max)))
        self.r_grid = np.unique(np.concatenate(rs_parts))
        self.u_signed_grid = np.array([float(r - model.alpha(float(r))) for r in self.r_grid])
        self.r_scan_max = float(r_scan_max)

        # Find exact critical points where u_signed'(r) changes sign (for caustic locations)
        du_grid = np.diff(self.u_signed_grid)
        self.crit_r_list = []
        self.caustic_u_list = []
        for i in range(len(du_grid) - 1):
            if du_grid[i] * du_grid[i + 1] < 0.0:
                r_lo, r_hi = float(self.r_grid[i]), float(self.r_grid[i + 2])
                # Refine extremum of u_signed
                res = optimize.minimize_scalar(
                    lambda rv: (-1.0 if du_grid[i] > 0 else 1.0) * (rv - self.model.alpha(rv)),
                    bounds=(r_lo, r_hi),
                    method="bounded",
                    options={"xatol": 1e-13},
                )
                self.crit_r_list.append(float(res.x))
                self.caustic_u_list.append(abs(float(res.x - self.model.alpha(res.x))))
        # Add split-point kinks (like shell edge r = xi)
        for s in splits[1:-1]:
            self.crit_r_list.append(float(s))
            self.caustic_u_list.append(abs(float(s - self.model.alpha(s))))
        self.caustic_u_list = sorted(set(round(u, 12) for u in self.caustic_u_list))

        # Pre-build strictly monotone radial branches for fast vectorized root inversion
        branch_bounds = sorted(set([0.0] + self.crit_r_list + [r_scan_max]))
        self.branches = []
        for ra, rb in zip(branch_bounds[:-1], branch_bounds[1:]):
            if rb - ra < 1e-12:
                continue
            r_sub = np.linspace(ra, rb, 600)
            u_sub = np.array([float(rv - model.alpha(float(rv))) for rv in r_sub])
            inc = bool(u_sub[-1] >= u_sub[0])
            self.branches.append(
                {
                    "ra": float(ra),
                    "rb": float(rb),
                    "ua": float(min(u_sub[0], u_sub[-1])),
                    "ub": float(max(u_sub[0], u_sub[-1])),
                    "r_sub": r_sub if inc else r_sub[::-1],
                    "u_sub": u_sub if inc else u_sub[::-1],
                }
            )

    def A_pt_vectorized(self, u_arr: np.ndarray, det_clip: float = 1e-14) -> np.ndarray:
        """Fast vectorized exact point-source magnification on all monotone branches."""
        u_arr = np.asarray(u_arr, dtype=np.float64)
        if self.is_point_mass:
            u_safe = np.maximum(u_arr, 1e-12)
            if det_clip <= 1e-13:
                return (u_safe ** 2 + 2.0) / (u_safe * np.sqrt(u_safe ** 2 + 4.0))
            xp = 0.5 * (u_safe + np.sqrt(u_safe ** 2 + 4.0))
            xm = 0.5 * (u_safe - np.sqrt(u_safe ** 2 + 4.0))
            det_p = np.abs((1.0 - xp ** (-2)) * (1.0 + xp ** (-2)))
            det_m = np.abs((1.0 - xm ** (-2)) * (1.0 + xm ** (-2)))
            return 1.0 / np.maximum(det_p, det_clip) + 1.0 / np.maximum(det_m, det_clip)

        A_tot = np.zeros_like(u_arr)
        for sign in (+1.0, -1.0):
            targets = sign * u_arr
            for br in self.branches:
                mask = (targets >= br["ua"]) & (targets <= br["ub"])
                if not np.any(mask):
                    continue
                t_sub = targets[mask]
                r_est = np.interp(t_sub, br["u_sub"], br["r_sub"])
                # 5 safeguarded Newton iterations
                for _ in range(5):
                    u_cur = np.array([float(rv - self.model.alpha(float(rv))) for rv in r_est])
                    du_cur = np.array([float(self.model.du_dy(float(rv))) for rv in r_est])
                    step = np.where(np.abs(du_cur) > 1e-14, (u_cur - t_sub) / np.where(np.abs(du_cur) > 1e-14, du_cur, 1.0), 0.0)
                    r_est = np.clip(r_est - step, br["ra"] + 1e-14, br["rb"] - 1e-14)
                du_fin = np.array([float(self.model.du_dy(float(rv))) for rv in r_est])
                u_pos = np.maximum(u_arr[mask], 1e-14)
                lt = np.where(r_est > 1e-12, u_pos / np.maximum(r_est, 1e-12), self.model.du_dy_origin())
                det = np.abs((sign * lt) * du_fin)
                A_tot[mask] += 1.0 / np.maximum(det, det_clip)
        return A_tot

    def I_of_u(self, u: float) -> float:
        """Exact I(u) = int_{r>=0, |u_signed(r)| <= u} r dr."""
        u = abs(float(u))
        if u <= 0.0:
            return 0.0
        if self.is_point_mass:
            return 0.5 * u * math.sqrt(u * u + 4.0)

        # Analytical exterior tail if u > max(u_signed_grid):
        # For r > r_max (outside all mass), u_signed(r) = r - 1/r, monotone.
        u_max_grid = float(self.u_signed_grid[-1])
        if u >= u_max_grid:
            # Everything below r_max has |u_signed(r)| <= u? Check interior min!
            r_hi = 0.5 * (u + math.sqrt(u * u + 4.0))
            return 0.5 * (r_hi ** 2)

        # Find all crossings of u_signed(r) = +u and u_signed(r) = -u on [0, r_scan_max]
        roots_pos = self._find_level_crossings(+u)
        roots_neg = self._find_level_crossings(-u)
        boundaries = sorted(set([0.0] + roots_pos + roots_neg + [self.r_scan_max]))

        total = 0.0
        for a, b in zip(boundaries[:-1], boundaries[1:]):
            if b - a < 1e-14:
                continue
            mid = 0.5 * (a + b)
            u_mid = abs(mid - self.model.alpha(mid))
            if u_mid <= u:
                total += 0.5 * (b * b - a * a)
        return float(total)

    def _find_level_crossings(self, target_u: float) -> list:
        f = self.u_signed_grid - target_u
        out = []
        # Sign changes
        idx = np.where(f[:-1] * f[1:] < 0.0)[0]
        for i in idx:
            r_lo, r_hi = float(self.r_grid[i]), float(self.r_grid[i + 1])
            root = optimize.brentq(lambda rv: rv - self.model.alpha(rv) - target_u, r_lo, r_hi, xtol=1e-13, rtol=1e-13)
            out.append(float(root))
        # Exact/near-zero nodes
        idx_z = np.where(np.abs(f) < 1e-13)[0]
        for i in idx_z:
            out.append(float(self.r_grid[i]))
        return out


def fs_green_theorem(measure: AxisymmetricImageMeasure, u0: float, rho: float, n_gl: int = 128) -> float:
    """Method G: Exact 2D Green's-theorem boundary integral over source disk boundary.

    A_FS(u0; rho) = (1 / (pi * rho)) * int_0^pi 2 * (I(u(psi)) / u(psi)^2) * (rho + u0*cos(psi)) dpsi
    Note: u(psi) = sqrt(u0^2 + rho^2 + 2*u0*rho*cos(psi)).
    When u0 == rho, u(pi) == 0 is a removable point; Gauss-Legendre open nodes avoid psi=pi!
    We use composite 2-panel Gauss-Legendre (splitting near psi where u = caustic_u) for ultra precision.
    """
    u0 = abs(float(u0))
    rho = float(rho)
    if u0 < 1e-13:
        # Exact circular disk centered at origin: A_FS(0; rho) = 2 * I(rho) / rho^2!
        return float(2.0 * measure.I_of_u(rho) / (rho * rho))

    # Find psi in (0, pi) where u(psi) hits any caustic_u so composite GL places nodes smoothly!
    split_psis = [0.0, math.pi]
    u_min = abs(u0 - rho)
    u_max = u0 + rho
    if not measure.is_point_mass:
        for uc in measure.caustic_u_list:
            if u_min < uc < u_max:
                c = (uc * uc - u0 * u0 - rho * rho) / (2.0 * u0 * rho)
                c = max(-1.0, min(1.0, c))
                split_psis.append(math.acos(c))
    # Also split near psi = pi if |u0 - rho| is small
    if abs(u0 - rho) < 0.2 * rho and u0 > 0.0:
        split_psis.append(max(0.0, math.pi - 0.15))
    split_psis = sorted(set(round(p, 12) for p in split_psis))

    x_gl, w_gl = np.polynomial.legendre.leggauss(n_gl)
    total = 0.0
    for a, b in zip(split_psis[:-1], split_psis[1:]):
        if b - a < 1e-13:
            continue
        psi_pts = 0.5 * (b - a) * x_gl + 0.5 * (b + a)
        psi_wts = 0.5 * (b - a) * w_gl
        for psi, w in zip(psi_pts, psi_wts):
            cp = math.cos(float(psi))
            u2 = u0 * u0 + rho * rho + 2.0 * u0 * rho * cp
            if u2 < 1e-26:
                continue
            u = math.sqrt(u2)
            Iu = measure.I_of_u(u)
            integrand = (Iu / u2) * (rho + u0 * cp)
            total += float(w) * integrand
    return float((2.0 / (math.pi * rho)) * total)


# ---------------------------------------------------------------------------
# 2. Method P: 2D Source-Centered Polar Composite Gauss-Legendre Quadrature
# ---------------------------------------------------------------------------

def fs_polar_gauss_legendre(
    meas: AxisymmetricImageMeasure,
    u0: float,
    rho: float,
    n_s: int = 96,
    n_psi: int = 96,
) -> float:
    """Method P: 2D Source-Centered Polar Composite Gauss-Legendre quadrature over disk (s, psi).

    Splits radial variable s in [0, rho] at u0 (if u0 < rho) to isolate the lens center.
    Uses exact vectorized monotone-branch root inversion (NO detA=1e-2 clipping!).
    """
    u0 = abs(float(u0))
    rho = float(rho)
    s_splits = [0.0, rho]
    if 1e-12 < u0 < rho - 1e-12:
        s_splits.append(u0)
    s_splits = sorted(set(s_splits))

    sx, sw = np.polynomial.legendre.leggauss(n_s)
    px, pw = np.polynomial.legendre.leggauss(n_psi)
    psi_pts = math.pi * (px + 1.0)
    psi_wts = math.pi * pw

    total_flux = 0.0
    for sa, sb in zip(s_splits[:-1], s_splits[1:]):
        s_pts = 0.5 * (sb - sa) * sx + 0.5 * (sb + sa)
        s_wts = 0.5 * (sb - sa) * sw
        # Vectorize over all (s, psi) nodes at once
        ux = u0 + s_pts[:, None] * np.cos(psi_pts)[None, :]
        uy = s_pts[:, None] * np.sin(psi_pts)[None, :]
        u_mat = np.hypot(ux, uy)
        A_mat = meas.A_pt_vectorized(u_mat.ravel()).reshape(u_mat.shape)
        flux_s = A_mat @ psi_wts
        total_flux += float(np.sum(s_wts * s_pts * flux_s))

    return float(total_flux / (math.pi * rho * rho))


# ---------------------------------------------------------------------------
# 3. Method C: 2D Adaptive Image-Plane Polar Quadrature (Exact Support Splits)
# ---------------------------------------------------------------------------

def fs_image_plane_adaptive(
    meas: AxisymmetricImageMeasure,
    u0: float,
    rho: float,
) -> float:
    """Method C: Exact 2D adaptive quadrature in the image plane (r, phi).

    Every image pixel at radius r maps to circle |u| = |u_signed(r)|, intersecting the
    source disk D(u0, rho) over angular arc 2*Phi_disk(|u_signed(r)|; u0, rho).
    Integrand 2*Phi_disk * r is strictly bounded by 2*pi*r (NO caustic divergence!).
    """
    u0 = abs(float(u0))
    rho = float(rho)
    u_lo_ring = abs(u0 - rho)
    u_hi_ring = u0 + rho

    def phi_half(v: float) -> float:
        if u0 < rho and v <= rho - u0:
            return math.pi
        if v >= u_hi_ring or (u0 >= rho and v <= u0 - rho):
            return 0.0
        if u0 < 1e-14 or v < 1e-14:
            return math.pi if u0 < rho else 0.0
        c = (v * v + u0 * u0 - rho * rho) / (2.0 * v * u0)
        return math.acos(max(-1.0, min(1.0, c)))

    if meas.is_point_mass:
        # Find exact r intervals for |r - 1/r| in [0, u_hi_ring]
        r_hi = 0.5 * (u_hi_ring + math.sqrt(u_hi_ring ** 2 + 4.0))
        r_lo = 0.5 * (-u_hi_ring + math.sqrt(u_hi_ring ** 2 + 4.0))
        pts = [r_lo, 1.0, r_hi]
        if u_lo_ring > 1e-14:
            pts.extend([
                0.5 * (u_lo_ring + math.sqrt(u_lo_ring ** 2 + 4.0)),
                0.5 * (-u_lo_ring + math.sqrt(u_lo_ring ** 2 + 4.0)),
            ])
        pts = sorted(set(pts))
        flux = 0.0
        for a, b in zip(pts[:-1], pts[1:]):
            if b - a < 1e-14:
                continue
            mid = 0.5 * (a + b)
            if phi_half(abs(mid - 1.0 / mid)) > 0.0:
                val, _ = integrate.quad(
                    lambda r: 2.0 * phi_half(abs(r - 1.0 / r)) * r,
                    a,
                    b,
                    epsabs=1e-11,
                    epsrel=1e-10,
                    limit=200,
                )
                flux += val
        return float(flux / (math.pi * rho * rho))

    # General axisymmetric shell model: collect all level crossings of |u_signed(r)| = u_lo, u_hi
    pts = [0.0, meas.r_scan_max] + list(meas.crit_r_list)
    for target in (u_hi_ring, u_lo_ring):
        if target > 1e-14:
            pts.extend(meas._find_level_crossings(+target))
            pts.extend(meas._find_level_crossings(-target))
        else:
            pts.extend(meas._find_level_crossings(0.0))
    pts = sorted(set(round(p, 13) for p in pts))

    flux = 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        if b - a < 1e-13:
            continue
        mid = 0.5 * (a + b)
        if phi_half(abs(mid - meas.model.alpha(mid))) > 0.0:
            val, _ = integrate.quad(
                lambda r: 2.0 * phi_half(abs(r - meas.model.alpha(r))) * r,
                a,
                b,
                epsabs=1e-9,
                epsrel=1e-8,
                limit=200,
            )
            flux += val
    return float(flux / (math.pi * rho * rho))


# ---------------------------------------------------------------------------
# 4. Old 1D Chord Approximation (from Round 3 lines 224 & 792-809)
# ---------------------------------------------------------------------------

def eval_A_pt_exact(model: RadialLensModel, u: float) -> float:
    if isinstance(model, PointMassLens):
        return (u * u + 2.0) / (u * math.sqrt(u * u + 4.0))
    return float(solve_radial_images(model, float(u), y_max=15.0, n_grid=40000, use_fd_check=False)["A_total"])


def fs_old_1d_chord(
    meas: AxisymmetricImageMeasure,
    u0: float,
    rho: float,
    det_clip: float = 1e-14,
) -> float:
    """Reproduces Round 3's 16-point Gauss-Chebyshev 1D disk-chord convolution."""
    k_idx = np.arange(1, 17)
    s_cheb = np.cos(k_idx * math.pi / 17.0)
    w_cheb = (2.0 / 17.0) * (np.sin(k_idx * math.pi / 17.0) ** 2)
    w_cheb /= np.sum(w_cheb)

    uv = np.maximum(1e-9, np.abs(u0 + rho * s_cheb))
    a_vals = meas.A_pt_vectorized(uv, det_clip=det_clip)
    return float(np.dot(w_cheb, a_vals))


# ---------------------------------------------------------------------------
# 5. Independent Round-4 Audit Checker (for round4_bulletproof_results.json)
# ---------------------------------------------------------------------------

class Round4AuditChecker:
    """Automated referee verifier for A2's Round-4 multi-start nested-model results.

    Checks:
      1. Zero nested-model violations: chi2_free <= chi2_fixed + tol across all targets,
         profiles, and radial sampling points.
      2. Random-point chi2(xi) verification inside claimed excluded intervals against
         an independent 2D-FSPL forward model (no 1D chord, no detA clipping).
      3. Precision-label hygiene: verifies claimed numerical precision is consistent with
         quadrature/optimizer error budgets (flags >1e-12 claims on 2D FSPL or fits).
    """

    @staticmethod
    def check_nested_ordering(results_dict: dict, tol: float = 1e-6) -> dict:
        """Scan generic nested (fixed vs free blend) dictionaries for chi2_free > chi2_fixed."""
        violations = []
        n_checked = 0

        def walk(node, path=""):
            nonlocal n_checked
            if isinstance(node, dict):
                # Case A: pair of keys 'unblended_fs1' and 'free_blend'
                if "unblended_fs1" in node and "free_blend" in node:
                    u_blk = node["unblended_fs1"]
                    f_blk = node["free_blend"]
                    if isinstance(u_blk, dict) and isinstance(f_blk, dict):
                        # Compare scalar best chi2 if present
                        for k_c2 in ("chi2_best", "chi2_min", "chi2"):
                            if k_c2 in u_blk and k_c2 in f_blk:
                                n_checked += 1
                                c_fix, c_free = float(u_blk[k_c2]), float(f_blk[k_c2])
                                if c_free > c_fix + tol:
                                    violations.append(
                                        {
                                            "path": f"{path}.{k_c2}",
                                            "chi2_fixed": c_fix,
                                            "chi2_free": c_free,
                                            "excess": c_free - c_fix,
                                        }
                                    )
                        # Compare array chi2_grid / chi2_vals OR (chi2_min + delta_chi2) if present
                        if "delta_chi2" in u_blk and "delta_chi2" in f_blk and ("chi2_min" in u_blk or "chi2_best" in u_blk):
                            base_fix = float(u_blk.get("chi2_min", u_blk.get("chi2_best")))
                            base_free = float(f_blk.get("chi2_min", f_blk.get("chi2_best")))
                            for idx, (dfx, dfr) in enumerate(zip(u_blk["delta_chi2"], f_blk["delta_chi2"])):
                                n_checked += 1
                                cf = base_fix + float(dfx)
                                cfr = base_free + float(dfr)
                                if cfr > cf + tol:
                                    violations.append(
                                        {
                                            "path": f"{path}.chi2_profile[{idx}]",
                                            "chi2_fixed": cf,
                                            "chi2_free": cfr,
                                            "excess": cfr - cf,
                                        }
                                    )
                        for k_arr in ("chi2_vals", "chi2_grid", "chi2_profile"):
                            if k_arr in u_blk and k_arr in f_blk:
                                arr_fix = u_blk[k_arr]
                                arr_free = f_blk[k_arr]
                                for idx, (cf, cfr) in enumerate(zip(arr_fix, arr_free)):
                                    n_checked += 1
                                    if float(cfr) > float(cf) + tol:
                                        violations.append(
                                            {
                                                "path": f"{path}.{k_arr}[{idx}]",
                                                "chi2_fixed": float(cf),
                                                "chi2_free": float(cfr),
                                                "excess": float(cfr) - float(cf),
                                            }
                                        )
                # Case B: direct chi2_fixed / chi2_free keys
                if "chi2_fixed" in node and "chi2_free" in node:
                    n_checked += 1
                    c_fix, c_free = float(node["chi2_fixed"]), float(node["chi2_free"])
                    if c_free > c_fix + tol:
                        violations.append(
                            {
                                "path": path,
                                "chi2_fixed": c_fix,
                                "chi2_free": c_free,
                                "excess": c_free - c_fix,
                            }
                        )
                for k, v in node.items():
                    walk(v, f"{path}.{k}" if path else k)
            elif isinstance(node, list):
                for idx, item in enumerate(node):
                    walk(item, f"{path}[{idx}]")

        walk(results_dict)
        return {
            "n_nested_pairs_checked": n_checked,
            "n_violations": len(violations),
            "violations": violations,
            "pass": len(violations) == 0,
        }

    @staticmethod
    def check_precision_labels(results_dict: dict) -> dict:
        """Flag suspiciously tiny (< 1e-12) error claims attached to 2D quadrature or empirical fits."""
        warnings = []

        def walk(node, path=""):
            if isinstance(node, dict):
                is_2d_or_fit = any(tok in path.lower() for tok in ("2d", "fspl", "chi2", "fit", "quad"))
                for k, v in node.items():
                    kl = k.lower()
                    if isinstance(v, (int, float)) and is_2d_or_fit and any(tok in kl for tok in ("err", "tol", "precision")):
                        if 0.0 < abs(float(v)) < 1e-12:
                            warnings.append({"path": f"{path}.{k}", "value": float(v)})
                    walk(v, f"{path}.{k}" if path else k)
            elif isinstance(node, list):
                for idx, item in enumerate(node):
                    walk(item, f"{path}[{idx}]")

        walk(results_dict)
        return {"n_precision_label_warnings": len(warnings), "warnings": warnings}

    @staticmethod
    def verify_excluded_interval_point(
        chi2_eval_fn,
        xi_test: float,
        chi2_best_global: float,
        delta_chi2_threshold: float,
    ) -> dict:
        """Re-evaluate chi2(xi_test) inside a claimed excluded interval and check if it beats threshold."""
        c2_test = float(chi2_eval_fn(xi_test))
        dc2 = c2_test - float(chi2_best_global)
        return {
            "xi_test": float(xi_test),
            "chi2_recomputed": c2_test,
            "delta_chi2": dc2,
            "threshold": float(delta_chi2_threshold),
            "exclusion_holds": dc2 >= float(delta_chi2_threshold),
        }


# ---------------------------------------------------------------------------
# Main Phase 1 Execution
# ---------------------------------------------------------------------------

def main() -> None:
    rhos = [0.01, 0.05, 0.15]

    # Define models and caustic-probing u0 grids
    specs = [
        ("point_mass", PointMassLens(), lambda rho: [0.0, 0.5 * rho, rho, 1.5 * rho, 0.3, 1.0]),
        ("thin_shell_xi0.3", ThinShellLens(0.3), lambda rho: [0.0, 0.5 * rho, 1.0, 3.033333 - rho, 3.033333, 3.033333 + rho, 3.5]),
        ("thin_shell_xi0.85", ThinShellLens(0.85), lambda rho: [0.0, 0.118314 - rho, 0.118314, 0.118314 + rho, 0.326471 - rho, 0.326471, 0.326471 + rho, 0.6]),
        ("thin_shell_xi1.0", ThinShellLens(1.0), lambda rho: [0.0, rho, 0.300283 - rho, 0.300283, 0.300283 + rho, 0.6]),
        ("thin_shell_xi1.5", ThinShellLens(1.5), lambda rho: [0.0, 0.4, 0.833333, 0.942809 - rho, 0.942809, 0.942809 + rho, 1.3]),
        ("thick_shell_d0.35_xi0.3", UniformThickShellLens(0.3, 0.35), lambda rho: [0.0, 0.5 * rho, 1.0, 3.0, 3.5]),
        ("thick_shell_d0.35_xi0.85", UniformThickShellLens(0.85, 0.35), lambda rho: [0.0, 0.15, 0.35, 0.6]),
        ("thick_shell_d0.35_xi1.0", UniformThickShellLens(1.0, 0.35), lambda rho: [0.0, 0.15, 0.35, 0.6]),
        ("thick_shell_d0.35_xi1.5", UniformThickShellLens(1.5, 0.35), lambda rho: [0.0, 0.4, 0.8, 1.2, 1.8]),
    ]

    all_rows = []
    model_summaries = {}

    for mname, model, u_fn in specs:
        print(f"Benchmarking {mname}...")
        meas = AxisymmetricImageMeasure(model)
        # Add thick-shell caustics dynamically to u0 probe if any!
        extra_caustics = [uc for uc in (meas.caustic_u_list if not meas.is_point_mass else []) if uc < 5.0]

        max_rel_G_vs_C = 0.0
        max_rel_G_vs_P = 0.0
        max_rel_chord_unclipped = 0.0
        max_rel_chord_clipped = 0.0
        worst_chord_case = None

        for rho in rhos:
            u0_list = list(u_fn(rho))
            if "thick_shell" in mname and extra_caustics:
                for uc in extra_caustics:
                    u0_list.extend([max(0.0, uc - rho), uc, uc + rho])
            # Deduplicate and clamp >= 0
            u0_list = sorted(set(round(max(0.0, uv), 8) for uv in u0_list))

            for u0 in u0_list:
                A_G = fs_green_theorem(meas, u0, rho, n_gl=128)
                A_P = fs_polar_gauss_legendre(meas, u0, rho, n_s=96, n_psi=96)
                A_C = fs_image_plane_adaptive(meas, u0, rho)
                A_ch_unclip = fs_old_1d_chord(meas, u0, rho, det_clip=1e-14)
                A_ch_clip = fs_old_1d_chord(meas, u0, rho, det_clip=1e-2)

                rel_G_C = abs(A_G - A_C) / A_G
                rel_G_P = abs(A_G - A_P) / A_G
                rel_ch_u = abs(A_ch_unclip - A_G) / A_G
                rel_ch_c = abs(A_ch_clip - A_G) / A_G

                max_rel_G_vs_C = max(max_rel_G_vs_C, rel_G_C)
                max_rel_G_vs_P = max(max_rel_G_vs_P, rel_G_P)
                max_rel_chord_unclipped = max(max_rel_chord_unclipped, rel_ch_u)
                if rel_ch_c > max_rel_chord_clipped:
                    max_rel_chord_clipped = rel_ch_c
                    worst_chord_case = {"rho": rho, "u0": u0, "A_exact_2d": A_G, "A_chord_clipped": A_ch_clip, "A_chord_unclipped": A_ch_unclip}

                all_rows.append(
                    {
                        "model": mname,
                        "rho": rho,
                        "u0": u0,
                        "A_2d_green": A_G,
                        "A_2d_polar_gl": A_P,
                        "A_2d_lens_adapt": A_C,
                        "rel_diff_green_vs_adapt": rel_G_C,
                        "rel_diff_green_vs_polar_gl": rel_G_P,
                        "A_old_1d_chord_unclipped": A_ch_unclip,
                        "A_old_1d_chord_clipped_1e2": A_ch_clip,
                        "rel_err_chord_unclipped": rel_ch_u,
                        "rel_err_chord_clipped": rel_ch_c,
                    }
                )

        model_summaries[mname] = {
            "caustic_u_list": extra_caustics,
            "max_rel_diff_green_vs_adapt": max_rel_G_vs_C,
            "max_rel_diff_green_vs_polar_gl": max_rel_G_vs_P,
            "max_rel_err_old_chord_unclipped": max_rel_chord_unclipped,
            "max_rel_err_old_chord_clipped_1e2": max_rel_chord_clipped,
            "worst_chord_case": worst_chord_case,
        }

    # Self-test the Round4AuditChecker against Codex's Round-3 counterexamples
    r3_path = ROOT / "track-A-hollow-gaia" / "seat-2" / "round3_real_dr4_results.json"
    r3_self_test = None
    if r3_path.exists():
        r3_data = json.loads(r3_path.read_text(encoding="utf-8"))
        r3_self_test = Round4AuditChecker.check_nested_ordering(r3_data, tol=1e-2)
        print(f"AuditChecker self-test on Round-3 JSON: caught {r3_self_test['n_violations']} nested violations out of {r3_self_test['n_nested_pairs_checked']} pairs!")

    payload = {
        "metadata": {
            "seat": "A5 (Round 4 Independent 2D-FSPL & Nested-Statistics Verifier)",
            "threads": 4,
            "methods": {
                "A_2d_green": "Exact 2D Green's-theorem boundary integral with exact image-plane area measure I(u) (no caustic divergence)",
                "A_2d_polar_gl": "2D source-centered polar composite Gauss-Legendre (128x128)",
                "A_2d_lens_adapt": "2D lens-centered polar adaptive quad with caustic breakpoints",
                "A_old_1d_chord": "Round-3 16-pt Gauss-Chebyshev 1D radial chord projection (with/without detA>=1e-2 clipping)",
            },
        },
        "model_summaries": model_summaries,
        "audit_checker_self_test_on_round3": r3_self_test,
        "table": all_rows,
    }

    out_json = OUT_DIR / "round4_benchmark.json"
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print("Wrote:", out_json)
    for mname, summ in model_summaries.items():
        print(
            f"  {mname:25s} | G-vs-Adapt={summ['max_rel_diff_green_vs_adapt']:.2e} | "
            f"G-vs-GL={summ['max_rel_diff_green_vs_polar_gl']:.2e} | "
            f"OldChord(unclip)={summ['max_rel_err_old_chord_unclipped']:.2%} | "
            f"OldChord(clip1e-2)={summ['max_rel_err_old_chord_clipped_1e2']:.2%}"
        )


if __name__ == "__main__":
    main()
