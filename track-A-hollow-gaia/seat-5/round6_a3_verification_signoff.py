"""Round 6 Independent Verification Sign-Off on Paper A-I (Seat A3 Closeout).

CPU-only, OMP/MKL/OPENBLAS/NUMEXPR=2, RAM < 1 GB.
Preserves all Wave 1-5 Seat-5 files untouched.
"""

import os

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import hashlib
import json
import math
import re
import time
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy import integrate, optimize
from scipy.interpolate import CubicSpline, RectBivariateSpline

from lens_benchmark import PointMassLens
from round4_2d_fs_benchmark import AxisymmetricImageMeasure, fs_green_theorem

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics")
SEAT3_DIR = ROOT / "track-A-hollow-gaia" / "seat-3"
OUT_DIR = Path(__file__).resolve().parent


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# 1. 50-Digit mpmath Verification of Proposition 2A (Blocker A8)
# ---------------------------------------------------------------------------

def verify_blocker_a8_mpmath(j6):
    mp.mp.dps = 60
    xi = mp.mpf("1.5")

    def shell_geom(delta):
        d = mp.mpf(delta)
        i = xi * (1 - d / 2)
        o = xi * (1 + d / 2)
        D = o**3 - i**3
        s = mp.sqrt(o**2 - i**2)
        return i, o, D, s

    def u_shell(x, delta):
        x = mp.mpf(x)
        i, o, D, _ = shell_geom(delta)
        if x <= 0:
            return mp.mpf(0)
        if x < i:
            m = ((o**3 - (o**2 - x**2) ** mp.mpf("1.5")) - (i**3 - (i**2 - x**2) ** mp.mpf("1.5"))) / D
        elif x < o:
            m = (o**3 - (o**2 - x**2) ** mp.mpf("1.5") - i**3) / D
        else:
            m = mp.mpf(1)
        return x - m / x

    def uprime_shell(x, delta):
        x = mp.mpf(x)
        i, o, D, _ = shell_geom(delta)
        if x < i:
            m = ((o**3 - (o**2 - x**2) ** mp.mpf("1.5")) - (i**3 - (i**2 - x**2) ** mp.mpf("1.5"))) / D
            k = mp.mpf("1.5") * (mp.sqrt(o**2 - x**2) - mp.sqrt(i**2 - x**2)) / D
        elif x < o:
            m = (o**3 - (o**2 - x**2) ** mp.mpf("1.5") - i**3) / D
            k = mp.mpf("1.5") * mp.sqrt(o**2 - x**2) / D
        else:
            m = mp.mpf(1)
            k = mp.mpf(0)
        return 1 + m / (x**2) - 2 * k

    def uprime_inner_edge(delta):
        i, o, D, s = shell_geom(delta)
        return 1 + (1 - s**3 / D) / (i**2) - 3 * s / D

    delta_crit = mp.findroot(uprime_inner_edge, mp.mpf("0.22736"))
    i_c, o_c, D_c, s_c = shell_geom(delta_crit)
    P_s_crit = 3 * (o_c**2) * (i_c**2) - 2 * s_c * (D_c - s_c**3)
    s_ratio_crit = s_c / (mp.sqrt(3) / 2 * o_c)

    # Counterexample delta = 0.227363 < delta_crit: bracket the two folds!
    d_cex = mp.mpf("0.227363")
    i_cex, o_cex, D_cex, s_cex = shell_geom(d_cex)
    up_i_cex = uprime_inner_edge(d_cex)
    x1 = mp.findroot(lambda x: uprime_shell(x, d_cex), (i_cex - mp.mpf("1e-9"), i_cex - mp.mpf("1e-13")))
    x2 = mp.findroot(lambda x: uprime_shell(x, d_cex), (i_cex + mp.mpf("1e-8"), i_cex + mp.mpf("1e-5")))
    caustic_gap = u_shell(x1, d_cex) - u_shell(x2, d_cex)

    # Above threshold delta = 0.227365
    up_i_above = uprime_inner_edge(mp.mpf("0.227365"))

    # Designated thick-shell benchmark delta = 0.35
    d_035 = mp.mpf("0.35")
    up_i_035 = uprime_inner_edge(d_035)
    # Check global minimum over [1e-4, 2.5] in float as sanity check
    xs_chk = np.linspace(1e-4, 2.5, 5000)
    min_up_float = min(float(uprime_shell(x, 0.35)) for x in xs_chk)

    t1 = j6["test1_A8"]
    assert abs(delta_crit - mp.mpf(t1["delta_crit_15_str"])) < mp.mpf("1e-32")
    assert abs(up_i_035 - mp.mpf(t1["min_uprime_035_str"])) < mp.mpf("1e-24")
    assert abs(x1 - mp.mpf(t1["cex_x1_str"])) < mp.mpf("1e-20")
    assert abs(x2 - mp.mpf(t1["cex_x2_str"])) < mp.mpf("1e-20")
    assert abs(float(caustic_gap) - float(t1["cex_caustic_gap"])) < 1e-22

    return {
        "delta_crit_15": mp.nstr(delta_crit, 34),
        "delta_crit_diff": float(abs(delta_crit - mp.mpf(t1["delta_crit_15_str"]))),
        "P_s_crit": float(P_s_crit),
        "s_ratio_crit": float(s_ratio_crit),
        "cex_x1": mp.nstr(x1, 22),
        "cex_x2": mp.nstr(x2, 22),
        "cex_caustic_gap": float(caustic_gap),
        "cex_uprime_i": float(up_i_cex),
        "above_uprime_i": float(up_i_above),
        "min_uprime_035": mp.nstr(up_i_035, 26),
        "min_uprime_035_grid_sanity": min_up_float,
    }


# ---------------------------------------------------------------------------
# 2. Theorem 3A/3B: Partial Occultation & Analytic Uniqueness (Blocker A9)
# ---------------------------------------------------------------------------

def verify_blocker_a9(j6):
    # Closed-form partial occultation formula & direct 2D quad verification
    rho0 = 1.0
    xp = 0.5 * (rho0 + math.sqrt(4.0 + rho0**2))
    mup = (xp**2) / math.sqrt(rho0**2 + 4.0) / rho0  # wait: mu_+ = (x_+ / rho) * (dx_+/drho)? Check exact!
    # For point-mass: x_+(r) = (r + sqrt(r^2+4))/2, dx_+/dr = (1 + r/sqrt(r^2+4))/2 = x_+/sqrt(r^2+4)
    # Wait: in area coordinates, A_+ = x_+(r) dx_+/dr / r = (r^2+2)/(2 r sqrt(r^2+4)) + 1/2
    mu_plus = (xp**2) / (rho0 * math.sqrt(rho0**2 + 4.0))
    # Verify: x_+(1)*dx_+/dr / 1 = xp * (xp/sqrt(5)) = xp^2 / sqrt(5) = ((1+sqrt(5))/2)^2 / sqrt(5)
    R_occ = 0.8
    g_part_exact = (rho0 * xp * mu_plus) / (xp**2 - R_occ**2) - 1.0
    # Wait: let's check directly from 2D integration over unocculted disk at small u0 = 1e-5!
    u0_test = 1e-5
    r_cut = 1.0 / R_occ - R_occ  # minor image |x_-| > R_occ <=> r < 1/R_occ - R_occ

    def _2d_partial(u0):
        # Integrate over source disk D(u0, rho0) in polar coordinates (s, phi) around lens center!
        # Wait: simpler in source-disk coords (r_s, th_s): u_vec = (u0 + r_s cos th, r_s sin th)
        # Positive image is never occulted since x_+ >= 1 > R_occ; negative image is occulted if |x_-(r)| < R_occ <=> r > r_cut
        def ig_r(rs, th):
            r2 = u0**2 + rs**2 + 2.0 * u0 * rs * math.cos(th)
            r = math.sqrt(r2)
            sq = math.sqrt(r2 + 4.0)
            ux = u0 + rs * math.cos(th)
            # x_+ contribution
            Ap = 0.5 * ((r2 + 2.0) / (r * sq) + 1.0)
            xp_loc = 0.5 * (r + sq)
            num_x = Ap * (xp_loc * ux / r)
            den_a = Ap
            if r < r_cut:
                Am = 0.5 * ((r2 + 2.0) / (r * sq) - 1.0)
                xm_loc = 0.5 * (r - sq)  # negative!
                num_x += Am * (xm_loc * ux / r)
                den_a += Am
            return rs * num_x, rs * den_a

        # Split r_s at exact boundary where |u_vec| == r_cut using lens-centered polar (r, psi)!
        # Exact lens-centered 1D angular integration (analytic psi_max):
        def _ang(a, b, include_minus):
            if b <= a:
                return 0.0, 0.0
            pts, wts = np.polynomial.legendre.leggauss(128)
            rs = 0.5 * (b - a) * pts + 0.5 * (a + b)
            ws = 0.5 * (b - a) * wts
            num, den = 0.0, 0.0
            for r, w in zip(rs, ws):
                c = np.clip((r * r + u0 * u0 - rho0 * rho0) / (2.0 * r * u0), -1.0, 1.0) if r > 1e-15 else -1.0
                psi = math.acos(float(c))
                sq = math.sqrt(r * r + 4.0)
                Ap = 0.5 * ((r * r + 2.0) / (r * sq) + 1.0)
                xp_loc = 0.5 * (r + sq)
                den += w * r * Ap * (2.0 * psi)
                num += w * r * Ap * xp_loc * (2.0 * math.sin(psi))
                if include_minus:
                    Am = 0.5 * ((r * r + 2.0) / (r * sq) - 1.0)
                    xm_loc = 0.5 * (r - sq)
                    den += w * r * Am * (2.0 * psi)
                    num += w * r * Am * xm_loc * (2.0 * math.sin(psi))
            return num, den

        n1, d1 = _ang(0.0, r_cut, True)
        n2, d2 = _ang(r_cut, rho0 + u0, False)
        xbar = (n1 + n2) / (d1 + d2)
        return (xbar - u0) / u0

    # Wait: in source-disk (r_s, th), r_min..r_max is [rho0 - u0, rho0 + u0], plus full interior [0, rho0 - u0]!
    def _2d_partial_exact(u0):
        # Full interior r in [0, rho0 - u0] has psi = pi, so sin(psi) = 0 -> zero x_bar numerator!
        # We still need its exact area for denominator!
        # Area on [0, r_cut] (both images) + [r_cut, rho0 - u0] (positive only):
        d_full = math.pi * r_cut * math.sqrt(r_cut**2 + 4.0)  # both images inside r_cut
        # plus positive image only on [r_cut, rho0 - u0]:
        r_in = rho0 - u0
        # int_{r_cut}^{r_in} r * ((r^2+2)/(r sqrt(r^2+4)) + 1)/2 * 2*pi dr = pi * [ (r sqrt(r^2+4) + r^2)/2 ]_{r_cut}^{r_in}
        d_pos = 0.5 * math.pi * ((r_in * math.sqrt(r_in**2 + 4.0) + r_in**2) - (r_cut * math.sqrt(r_cut**2 + 4.0) + r_cut**2))
        pts, wts = np.polynomial.legendre.leggauss(128)
        rs = 0.5 * (rho0 + u0 - r_in) * pts + 0.5 * (r_in + rho0 + u0)
        ws = 0.5 * (rho0 + u0 - r_in) * wts
        num, den = 0.0, d_full + d_pos
        for r, w in zip(rs, ws):
            c = np.clip((r * r + u0 * u0 - rho0 * rho0) / (2.0 * r * u0), -1.0, 1.0)
            psi = math.acos(float(c))
            sq = math.sqrt(r * r + 4.0)
            Ap = 0.5 * ((r * r + 2.0) / (r * sq) + 1.0)
            xp_loc = 0.5 * (r + sq)
            den += w * r * Ap * (2.0 * psi)
            num += w * r * Ap * xp_loc * (2.0 * math.sin(psi))
        return (num / den - u0) / u0

    g_part_2d = _2d_partial_exact(u0_test)
    R_occ_zero = math.sqrt(xp * (xp - mu_plus))

    # Verify analytic monotonicity dPhi_Gamma / drho_* < 0 and roots across Gamma in {0, 0.3, 0.5, 0.7, 0.9, 0.99}
    def Phi_Gamma(rho_v, Gam):
        s = math.sqrt(4.0 + rho_v**2)
        N_v = (s**2) / (rho_v * (s + rho_v) ** 3)
        # J_Gamma(rho) = int_0^1 (1 - Gam*(1 - 1.5*sqrt(1-t^2))) * ((4+rho^2)/(4+rho^2*t^2))^(3/2) dt
        # Substitute t = sin(theta) to make sqrt(1 - t^2) = cos(theta) completely smooth!
        def ig(th):
            st = math.sin(th)
            ct = math.cos(th)
            w = 1.0 - Gam * (1.0 - 1.5 * ct)
            return ct * w * ((4.0 + rho_v**2) / (4.0 + (rho_v**2) * (st**2))) ** 1.5
        J_v, _ = integrate.quad(ig, 0.0, 0.5 * math.pi, epsabs=1e-13, epsrel=1e-13, limit=200)
        return (1.0 - Gam) * N_v / J_v

    gamma_checks = {}
    t3 = j6["test3_A9"]
    for g_str, rep in t3["rho_flip_exact"].items():
        Gam = float(g_str)
        r_root = optimize.brentq(lambda rv: Phi_Gamma(rv, Gam) - 1.0, 1e-4, 2.0, xtol=1e-14, rtol=1e-14)
        R_cr = 0.5 * (math.sqrt(4.0 + r_root**2) - r_root)
        h = 1e-6 * r_root
        dphi = (Phi_Gamma(r_root + h, Gam) - Phi_Gamma(r_root - h, Gam)) / (2.0 * h)
        # Check strict monotonicity on a grid [0.002, 1.5]
        rs_m = np.geomspace(0.002, 1.5, 40)
        phis_m = [Phi_Gamma(float(rv), Gam) for rv in rs_m]
        monotone_dec = all(phis_m[k + 1] < phis_m[k] for k in range(len(phis_m) - 1))
        gamma_checks[g_str] = {
            "rho_flip_indep": r_root,
            "abs_diff": abs(r_root - float(rep["rho_flip"])),
            "R_crit_indep": R_cr,
            "dPhi_drho": dphi,
            "dPhi_diff": abs(dphi - float(rep["dPhi_drho"])),
            "strictly_decreasing": monotone_dec,
        }

    return {
        "g_partial_closed_form": g_part_exact,
        "g_partial_2d_at_1e5": g_part_2d,
        "g_partial_diff_vs_json": abs(g_part_exact - float(t3["g_partial_1_08_exact"])),
        "g_partial_2d_vs_exact": abs(g_part_2d - g_part_exact),
        "R_occ_zero_indep": R_occ_zero,
        "R_occ_zero_diff": abs(R_occ_zero - float(t3["R_occ_zero_1"])),
        "gamma_checks": gamma_checks,
    }


# ---------------------------------------------------------------------------
# 3. Open-Domain Confusion Minima & 96x360 Spline Audit (Blockers A11 & A10)
# ---------------------------------------------------------------------------

_GL256_X, _GL256_W = np.polynomial.legendre.leggauss(256)
_T256 = 0.5 * math.pi * (_GL256_X + 1.0)
_WT256 = 0.5 * math.pi * _GL256_W
_ST256, _CT256 = np.sin(_T256), np.cos(_T256)


def fs_bh_unif_quad_indep(u0, rho):
    """Independent 2D adaptive quad / cosine-substituted GL reference for uniform-disk FSPL."""
    u0 = float(u0)
    rho = float(rho)
    if u0 < 1e-12:
        return math.sqrt(1.0 + 4.0 / (rho * rho)), -1.0 / (rho * rho + 4.0)
    r_min = max(0.0, u0 - rho)
    r_max = u0 + rho
    r_split = abs(rho - u0)
    panels = [(r_min, r_split), (r_split, r_max)] if (r_min < r_split < r_max) else [(r_min, r_max)]
    I0 = 1.0 / (math.pi * rho * rho)
    At, Axt = 0.0, 0.0
    for a, b in panels:
        if b - a <= 1e-15:
            continue
        r = 0.5 * (a + b) - 0.5 * (b - a) * _CT256
        wr = 0.5 * (b - a) * _ST256 * _WT256
        c = ((r - rho) * (r + rho) + u0 * u0) / (2.0 * np.maximum(r * u0, 1e-30))
        thm = np.where(c <= -1.0, math.pi, np.where(c >= 1.0, 0.0, np.arccos(np.clip(c, -1.0, 1.0))))
        sq = np.sqrt(r * r + 4.0)
        At += float(np.sum(wr * ((r * r + 2.0) / sq) * (2.0 * thm) * I0))
        Axt += float(np.sum(wr * (r * (r * r + 3.0) / sq) * (2.0 * np.sin(thm)) * I0))
    return At, (Axt / At - u0) / u0


def verify_blocker_a11_and_a10(j6):
    # 3A. Independent 12,001-pt confusion table checks (rho=0.25 at fL=0.28105, rho=3.0, rho=4.0)
    u_grid = np.linspace(0.0, 3.0, 12001)
    u_nz = u_grid[1:]
    confusion_checks = {}

    for rho_str in ("0.25", "1.00", "3.00", "4.00"):
        rho = float(rho_str)
        A_fs = np.empty_like(u_grid)
        g_fs = np.empty_like(u_grid)
        A_fs[0] = math.sqrt(1.0 + 4.0 / (rho * rho))
        g_fs[0] = -1.0 / (rho * rho + 4.0)
        for idx, uv in enumerate(u_nz, start=1):
            A_fs[idx], g_fs[idx] = fs_bh_unif_quad_indep(float(uv), rho)

        fL_min = 0.25 * (1.0 + rho / math.sqrt(rho**2 + 4.0))
        A_fs_0 = math.sqrt(1.0 + 4.0 / (rho**2))
        g_fs_0 = -1.0 / (rho**2 + 4.0)

        def eval_I_sup(fL):
            A_tot = (1.0 - fL) * A_fs + fL
            g_tot = (A_fs * g_fs + fL * (A_fs - 1.0)) / A_tot
            A_tot[0] = (1.0 - fL) * A_fs_0 + fL
            g_tot[0] = (A_fs_0 * g_fs_0 + fL * (A_fs_0 - 1.0)) / A_tot[0]
            # Area closure F(u) = u^2*(1+g)^2 - 2 int_0^u v A_tot(v) dv
            F_u = (u_grid**2) * ((1.0 + g_tot) ** 2) - 2.0 * integrate.cumulative_trapezoid(u_grid * A_tot, u_grid, initial=0.0)
            anch = float(np.max(np.abs(F_u)))
            sub_sup = float(np.max(F_u) - np.min(F_u))
            return anch, sub_sup

        rep = j6["test4_A11"][rho_str]
        anch_at_rep, _ = eval_I_sup(float(rep["fL_at_min_anch"]))
        _, sup_at_rep = eval_I_sup(float(rep["fL_at_min_sup"]))
        entry = {
            "fL_min_diff": abs(fL_min - float(rep["fL_min_exact"])),
            "anch_indep_at_rep_fL": anch_at_rep,
            "anch_diff": abs(anch_at_rep - float(rep["min_anch_12k"])),
            "sup_indep_at_rep_fL": sup_at_rep,
            "sup_diff": abs(sup_at_rep - float(rep["min_sup_12k"])),
        }
        if rho_str == "0.25":
            anch_codex, sup_codex = eval_I_sup(0.28105)
            entry["codex_028105_anch"] = anch_codex
            entry["codex_028105_anch_diff"] = abs(anch_codex - float(rep["codex_extra"]["anchored_12k"]))
        confusion_checks[rho_str] = entry

    # 3B. Build 96x360 log-limb bicubic spline independently & check Codex R3 + R2 probes vs Green's theorem!
    eps_l = 1e-8
    rho_tab = np.geomspace(0.05, 2.50, 96)
    lrho_tab = np.log(rho_tab)
    t_in_tab = np.concatenate([
        np.linspace(np.log(eps_l), np.log(0.15 + eps_l), 115, endpoint=False),
        np.linspace(np.log(0.15 + eps_l), np.log(1.0 - 0.002 + eps_l), 65),
    ])
    z_in_tab = 1.0 + eps_l - np.exp(t_in_tab)
    z_in_tab[0] = 1.0
    z_in_tab[-1] = 0.002
    t_ex_tab = np.linspace(np.log(eps_l), np.log(159.0 + eps_l), 180)
    z_ex_tab = 1.0 - eps_l + np.exp(t_ex_tab)
    z_ex_tab[0] = 1.0

    # Use faster 64-pt cosine-GL for tabulating the 96x360 spline, then test against Green's theorem + 256-pt ref!
    glx64, glw64 = np.polynomial.legendre.leggauss(64)
    t64 = 0.5 * math.pi * (glx64 + 1.0)
    w64 = 0.5 * math.pi * glw64
    st64, ct64 = np.sin(t64), np.cos(t64)

    def _fast_tab_val(u0, rho):
        r_min = max(0.0, u0 - rho)
        r_max = u0 + rho
        r_split = abs(rho - u0)
        panels = [(r_min, r_split), (r_split, r_max)] if (r_min < r_split < r_max) else [(r_min, r_max)]
        I0 = 1.0 / (math.pi * rho * rho)
        At, Axt = 0.0, 0.0
        for a, b in panels:
            if b - a <= 1e-15:
                continue
            r = 0.5 * (a + b) - 0.5 * (b - a) * ct64
            wr = 0.5 * (b - a) * st64 * w64
            c = ((r - rho) * (r + rho) + u0 * u0) / (2.0 * np.maximum(r * u0, 1e-30))
            thm = np.where(c <= -1.0, math.pi, np.where(c >= 1.0, 0.0, np.arccos(np.clip(c, -1.0, 1.0))))
            sq = np.sqrt(r * r + 4.0)
            At += float(np.sum(wr * ((r * r + 2.0) / sq) * (2.0 * thm) * I0))
            Axt += float(np.sum(wr * (r * (r * r + 3.0) / sq) * (2.0 * np.sin(thm)) * I0))
        return At, (Axt / At - u0) / u0

    A_in = np.zeros((96, 180))
    g_in = np.zeros((96, 180))
    A_ex = np.zeros((96, 180))
    g_ex = np.zeros((96, 180))
    for ir, rr in enumerate(rho_tab):
        for iz, zz in enumerate(z_in_tab):
            A_in[ir, iz], g_in[ir, iz] = _fast_tab_val(float(zz * rr), float(rr))
        for iz, zz in enumerate(z_ex_tab):
            A_ex[ir, iz], g_ex[ir, iz] = _fast_tab_val(float(zz * rr), float(rr))

    sp_Ai = RectBivariateSpline(lrho_tab, t_in_tab, A_in, kx=3, ky=3)
    sp_gi = RectBivariateSpline(lrho_tab, t_in_tab, g_in, kx=3, ky=3)
    sp_Ae = RectBivariateSpline(lrho_tab, t_ex_tab, A_ex, kx=3, ky=3)
    sp_ge = RectBivariateSpline(lrho_tab, t_ex_tab, g_ex, kx=3, ky=3)

    pm_meas = AxisymmetricImageMeasure(PointMassLens())
    probes = [
        ("Codex R3 Limb Probe (rho=0.06, z=0.999998)", 0.06, 0.06 * 0.999998),
        ("Symm Limb Probe+   (rho=0.06, z=1.000002)", 0.06, 0.06 * 1.000002),
        ("Ultra-Limb-        (rho=0.06, z=0.9999999)", 0.06, 0.06 * 0.9999999),
        ("Ultra-Limb+        (rho=0.06, z=1.0000001)", 0.06, 0.06 * 1.0000001),
        ("Codex R2 Pt1       (rho=0.06, z=1.001)", 0.06, 0.06 * 1.001),
        ("Codex R2 Pt2       (rho=0.06, z=20.0001)", 0.06, 0.06 * 20.0001),
        ("Transition         (rho=0.06, z=160.001)", 0.06, 0.06 * 160.001),
    ]
    spline_probes = {}
    for lbl, rp, up in probes:
        z = up / rp
        lr = math.log(rp)
        if z <= 1.0:
            ti = math.log(1.0 - z + eps_l)
            As, gs = float(sp_Ai.ev(lr, ti)), float(sp_gi.ev(lr, ti))
        elif z <= z_ex_tab[-1]:
            te = math.log(z - 1.0 + eps_l)
            As, gs = float(sp_Ae.ev(lr, te)), float(sp_ge.ev(lr, te))
        else:
            As = (up**2 + 2.0) / (up * math.sqrt(up**2 + 4.0))
            gs = 1.0 / (up**2 + 2.0)
        A_gr = fs_green_theorem(pm_meas, up, rp, n_gl=192)
        A_q, g_q = fs_bh_unif_quad_indep(up, rp)
        rep_p = j6["test5_A10"]["probes"][lbl]
        spline_probes[lbl] = {
            "A_green": A_gr,
            "A_quad": A_q,
            "err_A_indep": abs(A_q - As),
            "err_A_vs_green": abs(A_gr - As),
            "err_A_a3": float(rep_p["err_A"]),
            "err_g_indep": abs(g_q - gs),
            "err_g_a3": float(rep_p["err_g"]),
        }

    return {"confusion_checks": confusion_checks, "spline_probes": spline_probes}


# ---------------------------------------------------------------------------
# 4. Report-to-JSON Transcription Check + Banned-Word Scan
# ---------------------------------------------------------------------------

def verify_transcription_and_hygiene(md_text, j6):
    lines = md_text.splitlines()
    mismatches = []
    n_checked = 0

    def _chk(lbl, s_val, exp, tol):
        nonlocal n_checked
        n_checked += 1
        got = float(str(s_val).replace(",", ""))
        if abs(got - float(exp)) > tol:
            mismatches.append((lbl, s_val, exp, abs(got - float(exp))))

    # Table 1: Section 4 25-Digit Critical Grazing Roots
    in_t1 = False
    t1_rows = []
    for ln in lines:
        if ln.startswith("| $\\Gamma$ | $\\rho_{*,\\rm flip}"):
            in_t1 = True
            continue
        if in_t1:
            if not ln.startswith("|"):
                break
            if ln.startswith("|---"):
                continue
            t1_rows.append([c.strip() for c in ln.split("|")[1:-1]])
    assert len(t1_rows) == 7
    for cols in t1_rows[:6]:
        g_s = f"{float(cols[0].strip('$')):.2f}".rstrip("0")
        if g_s.endswith("."):
            g_s += "0"
        rj = j6["test3_A9"]["rho_flip_exact"][g_s]
        _chk(f"Roots/{g_s}/rho", cols[1].strip("`"), rj["rho_flip"], 1e-15)
        _chk(f"Roots/{g_s}/Rc", cols[2].strip("`"), rj["R_crit"], 1e-12)
        dp_s = cols[3].split("(")[0].strip().strip("$").replace("−", "-")
        _chk(f"Roots/{g_s}/dPhi", dp_s, rj["dPhi_drho"], 1e-4)

    # Table 2: Section 5.1 Confusion Table (8 rows)
    in_t2 = False
    t2_rows = []
    for ln in lines:
        if ln.startswith("| $\\rho_*$ | Exact $f_{L,\\min}$"):
            in_t2 = True
            continue
        if in_t2:
            if not ln.startswith("|"):
                break
            if ln.startswith("|---"):
                continue
            t2_rows.append([c.strip() for c in ln.split("|")[1:-1]])
    assert len(t2_rows) == 8
    for cols in t2_rows:
        r_str = f"{float(cols[0].replace('*','').strip('$')):.2f}"
        rj = j6["test4_A11"][r_str]
        _chk(f"Conf/{r_str}/fLmin", cols[1].strip("$"), rj["fL_min_exact"], 1e-8)
        anch_main = re.findall(r"[0-9]+\.[0-9]+", cols[3])[0]
        _chk(f"Conf/{r_str}/anch", anch_main, rj["min_anch_12k"], 1e-8)
        if r_str == "0.25":
            anch_cx = re.findall(r"[0-9]+\.[0-9]+", cols[3])[2]
            _chk("Conf/0.25/codex_028105", anch_cx, rj["codex_extra"]["anchored_12k"], 1e-8)
        if not ("f_{L,\\min}" in cols[2]):
            _chk(f"Conf/{r_str}/fL_anch", cols[2].strip("$"), rj["fL_at_min_anch"], 1e-8)
        if not ("f_{L,\\min}" in cols[4]):
            _chk(f"Conf/{r_str}/fL_sup", cols[4].strip("$"), rj["fL_at_min_sup"], 1e-8)
        _chk(f"Conf/{r_str}/sup", cols[5].replace("*", "").strip("$"), rj["min_sup_12k"], 1e-8)

    # Table 3: Section 5.2 Spline Table (6 rows)
    in_t3 = False
    t3_rows = []
    for ln in lines:
        if ln.startswith("| Probe / Empirical Test Suite"):
            in_t3 = True
            continue
        if in_t3:
            if not ln.startswith("|"):
                break
            if ln.startswith("|---"):
                continue
            t3_rows.append([c.strip() for c in ln.split("|")[1:-1]])
    assert len(t3_rows) == 6
    p_map = [
        ("Codex R3 Limb Probe (rho=0.06, z=0.999998)",),
        ("Symm Limb Probe+   (rho=0.06, z=1.000002)",),
        ("Ultra-Limb-        (rho=0.06, z=0.9999999)", "Ultra-Limb+        (rho=0.06, z=1.0000001)"),
        ("Codex R2 Pt1       (rho=0.06, z=1.001)", "Codex R2 Pt2       (rho=0.06, z=20.0001)"),
        ("Transition         (rho=0.06, z=160.001)",),
    ]
    def _parse_sci(tok):
        tok = tok.replace("*", "").strip("$ ")
        m = re.match(r"([0-9.]+)\\times 10\^\{(-?[0-9]+)\}", tok)
        if m:
            return float(m.group(1)) * (10.0 ** int(m.group(2)))
        return float(tok)

    for cols, keys in zip(t3_rows[:5], p_map):
        arefs = [s.strip("$ ") for s in cols[1].split("/")]
        eas = [_parse_sci(s) for s in cols[2].split("/")]
        egs = [_parse_sci(s) for s in cols[3].split("/")]
        if len(egs) == 1 and len(keys) == 2:
            egs = [egs[0], egs[0]]
        for idx, pk in enumerate(keys):
            pj = j6["test5_A10"]["probes"][pk]
            _chk(f"Sp/{pk}/Aref", arefs[idx], pj["A_ref"], 2e-7)
            _chk(f"Sp/{pk}/eA", eas[idx], pj["err_A"], max(2e-8, 0.02 * pj["err_A"]))
            _chk(f"Sp/{pk}/eg", egs[idx], pj["err_g"], max(2e-9, 0.02 * pj["err_g"]))
    # Row 6: 10,000-pt suite (note |z-1| inside col 0 creates extra '|' splits, so index from right!)
    _chk("Sp/10k/eA", _parse_sci(t3_rows[5][-2].split("*(")[0]), j6["test5_A10"]["adv_10k_max_err_A"], 1e-8)
    _chk("Sp/10k/eg", _parse_sci(t3_rows[5][-1].split("*(")[0]), j6["test5_A10"]["adv_10k_max_err_g"], 1e-9)

    # Table 4: Section 5.3 SNR Ladder (5 rows)
    in_t4 = False
    t4_rows = []
    for ln in lines:
        if ln.startswith("| Synthetic SNR Tier"):
            in_t4 = True
            continue
        if in_t4:
            if not ln.startswith("|"):
                break
            if ln.startswith("|---"):
                continue
            t4_rows.append([c.strip() for c in ln.split("|")[1:-1]])
    assert len(t4_rows) == 5
    snr_keys = [
        "Tier1_RomanDR5_5p_Boson",
        "Tier1_RomanDR5_5p_Shell",
        "Tier2_BrightDR4_5p_Boson",
        "Tier2_BrightDR4_5p_Shell",
        "Tier3_ULENS0323_5p_Boson",
    ]
    for cols, sk in zip(t4_rows, snr_keys):
        sj = j6["test5_A10"]["snr_ladder_96x360"][sk]
        _chk(f"SNR/{sk}/phot", cols[2].strip("$"), sj["phot"], 0.11)
        _chk(f"SNR/{sk}/astro", cols[3].strip("$"), sj["astro"], 0.11)
        _chk(f"SNR/{sk}/joint", cols[4].strip("$"), sj["joint"], 0.11)
        _chk(f"SNR/{sk}/syn", cols[5].replace("*", "").strip("$ +"), sj["synergy"], 0.11)

    # Banned-word / hype scan
    banned = [
        r"\bkills?\b", r"\bforever\b", r"\bbulletproof\b", r"\bironclad\b",
        r"\birrefutable\b", r"\bgame[- ]over\b", r"\bcheckmate\b",
        r"\bproven beyond doubt\b", r"\bslam dunk\b", r"\b5[- ]sigma\b", r"5\\sigma",
    ]
    hits = []
    for pat in banned:
        for m in re.finditer(pat, md_text, flags=re.IGNORECASE):
            hits.append(m.group(0))

    return {"n_checked": n_checked, "n_mismatches": len(mismatches), "mismatches": mismatches, "banned_hits": hits}


def main():
    t0 = time.time()
    md_path = SEAT3_DIR / "round6_identifiability_theorem.md"
    json_path = SEAT3_DIR / "round6_theorem_verify_results.json"
    sha_md = sha256_file(md_path)
    sha_json = sha256_file(json_path)

    md_text = md_path.read_text(encoding="utf-8")
    j6 = json.loads(json_path.read_text(encoding="utf-8"))

    res_a8 = verify_blocker_a8_mpmath(j6)
    res_a9 = verify_blocker_a9(j6)
    res_a11_a10 = verify_blocker_a11_and_a10(j6)
    res_trans = verify_transcription_and_hygiene(md_text, j6)

    print("=" * 80)
    print("SEAT A5 ROUND 6 INDEPENDENT VERIFICATION — PAPER A-I CLOSEOUT")
    print("=" * 80)
    print(f"SHA256 md  : {sha_md} (prefix={sha_md[:8]})")
    print(f"SHA256 json: {sha_json} (prefix={sha_json[:8]})")
    print(f"Blocker A8 (50-digit mpmath): delta_crit(1.5)={res_a8['delta_crit_15']} (diff={res_a8['delta_crit_diff']:.2e})")
    print(f"   cex(0.227363): x1={res_a8['cex_x1']}, x2={res_a8['cex_x2']}, gap={res_a8['cex_caustic_gap']:.10e}")
    print(f"   delta=0.35 min u'(i)={res_a8['min_uprime_035']} (grid sanity={res_a8['min_uprime_035_grid_sanity']:.6f})")
    print(f"Blocker A9: g_partial(1,0.8)={res_a9['g_partial_closed_form']:.10f} (2D={res_a9['g_partial_2d_at_1e5']:.10f}, diff={res_a9['g_partial_diff_vs_json']:.2e})")
    print(f"   R_occ,0(1)={res_a9['R_occ_zero_indep']:.10f} (diff={res_a9['R_occ_zero_diff']:.2e})")
    for g, gv in res_a9["gamma_checks"].items():
        print(f"   Gamma={g}: rho_flip={gv['rho_flip_indep']:.12f} (diff={gv['abs_diff']:.2e}), dPhi={gv['dPhi_drho']:.4f}, dec={gv['strictly_decreasing']}")
    print("Blocker A11 (12,001-pt confusion):")
    for r_s, cv in res_a11_a10["confusion_checks"].items():
        print(f"   rho={r_s}: anch={cv['anch_indep_at_rep_fL']:.8f} (diff={cv['anch_diff']:.2e}), sup={cv['sup_indep_at_rep_fL']:.8f} (diff={cv['sup_diff']:.2e})")
        if "codex_028105_anch" in cv:
            print(f"      Codex fL=0.28105: anch={cv['codex_028105_anch']:.8f} (diff={cv['codex_028105_anch_diff']:.2e})")
    print("Blocker A10 (96x360 spline vs indep quad & Green's theorem):")
    for lbl, spv in res_a11_a10["spline_probes"].items():
        print(f"   {lbl}: |dA|_indep={spv['err_A_indep']:.2e} (a3={spv['err_A_a3']:.2e}), |dg|_indep={spv['err_g_indep']:.2e} (a3={spv['err_g_a3']:.2e}), |dA|_green={spv['err_A_vs_green']:.2e}")
    print(f"Transcription: checked={res_trans['n_checked']} mismatches={res_trans['n_mismatches']} {res_trans['mismatches']}")
    print(f"Banned hits: {len(res_trans['banned_hits'])} {res_trans['banned_hits']}")
    print(f"Wall time: {time.time()-t0:.2f}s")


if __name__ == "__main__":
    main()
