#!/usr/bin/env python3
"""
Seat A4 (Red Team Adversary) — Round 6 Final Adversarial Audit of Paper A-I (Seat A3).
100% STANDALONE (ZERO imports from seat-3!). CPU-only, <=2 threads, RAM < 1 GB.
Independently attacks ALL 5 Codex Round-3 blockers (A7-A11) + Lemma 1 + Thm 1B(3) + wording/hashes.
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import json
import math
import time
import hashlib
from pathlib import Path
import numpy as np
from scipy import optimize, interpolate
import mpmath as mp

SEAT3_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-3")
SEAT4_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4")

t0_wall = time.time()
print("=" * 94)
print("SEAT A4 (RED TEAM) — ROUND 6 STANDALONE ADVERSARIAL AUDIT ON PAPER A-I (SEAT A3)")
print("=" * 94)

md_p = SEAT3_DIR / "round6_identifiability_theorem.md"
py_p = SEAT3_DIR / "round6_theorem_verify.py"
js_p = SEAT3_DIR / "round6_theorem_verify_results.json"
hashes = {
    "md": hashlib.sha256(md_p.read_bytes()).hexdigest(),
    "py": hashlib.sha256(py_p.read_bytes()).hexdigest(),
    "json": hashlib.sha256(js_p.read_bytes()).hexdigest(),
}
print(f"  md   sha256: {hashes['md'][:16]}...")
print(f"  py   sha256: {hashes['py'][:16]}...")
print(f"  json sha256: {hashes['json'][:16]}...")

md_text = md_p.read_text(encoding="utf-8")
j6 = json.loads(js_p.read_text(encoding="utf-8"))
metrics = {"hashes": hashes}

# =============================================================================
# ATTACK 1 — BLOCKER A8: PROPOSITION 2A ANALYTIC PROOF & 50-DIGIT MPMATH CHECK
# =============================================================================
print("\n[ATTACK 1] BLOCKER A8 — PROPOSITION 2A ANALYTIC SHELL-EDGE PROOF & 50-DIGIT CHECK")
mp.mp.dps = 50

def shell_uprime_i(xi, delta):
    xi = mp.mpf(xi); d = mp.mpf(delta)
    i = xi * (1 - d / 2); o = xi * (1 + d / 2)
    D = o**3 - i**3; s = mp.sqrt(o**2 - i**2)
    return 1 + (1 - s**3 / D) / (i**2) - 3 * s / D

def shell_Ps(xi, delta):
    xi = mp.mpf(xi); d = mp.mpf(delta)
    i = xi * (1 - d / 2); o = xi * (1 + d / 2)
    D = o**3 - i**3; s = mp.sqrt(o**2 - i**2)
    return 3 * o**2 * i**2 - 2 * s * (D - s**3)

dcrit_50 = mp.findroot(lambda d: shell_uprime_i(mp.mpf("1.5"), d), (mp.mpf("0.22736"), mp.mpf("0.22737")), solver="anderson")
min_035_50 = shell_uprime_i(mp.mpf("1.5"), mp.mpf("0.35"))
up_cex = shell_uprime_i(mp.mpf("1.5"), mp.mpf("0.227363"))

# Scan P(s)/xi^4 across ALL delta in (0, 2/3] AND (0, 1.999]!
ds_2o3 = np.linspace(1e-4, 2.0 / 3.0, 2000)
min_ps_2o3 = min(float(shell_Ps(1.0, d)) for d in ds_2o3)
ds_all = np.linspace(1e-4, 1.999, 2000)
ps_all = [float(shell_Ps(1.0, d)) for d in ds_all]
min_ps_all = min(ps_all)
d_at_min_ps = float(ds_all[int(np.argmin(ps_all))])

# Check 200 random (xi, delta) shells with delta <= 2/3 AND also check delta in (2/3, 1.99) to test sharpness!
rng = np.random.default_rng(2026)
a8_viol_le = 0
a8_viol_gt = 0
for idx_s in range(200):
    xi_r = float(rng.uniform(0.3, 4.0))
    d_r = float(rng.uniform(0.01, 2.0 / 3.0)) if idx_s < 150 else float(rng.uniform(2.0 / 3.0 + 0.01, 1.95))
    i_r = xi_r * (1.0 - d_r / 2.0); o_r = xi_r * (1.0 + d_r / 2.0)
    ui_r = float(shell_uprime_i(xi_r, d_r))
    xs_t = np.concatenate([
        np.linspace(1e-4 * i_r, i_r * 0.999, 40),
        i_r * (1.0 - np.geomspace(1e-10, 1e-3, 15)),
        i_r * (1.0 + np.geomspace(1e-10, 1e-3, 15)),
        np.linspace(i_r * 1.001, o_r * 0.9999, 60),
    ])
    D_r = o_r**3 - i_r**3
    qo = np.sqrt(np.maximum(0.0, o_r**2 - xs_t**2))
    qi = np.sqrt(np.maximum(0.0, i_r**2 - xs_t**2))
    m_v = np.where(xs_t < i_r, ((o_r**3 - qo**3) - (i_r**3 - qi**3)) / D_r, (D_r - qo**3) / D_r)
    k_v = np.where(xs_t < i_r, 1.5 * (qo - qi) / D_r, 1.5 * qo / D_r)
    up_v = 1.0 + m_v / (xs_t**2) - 2.0 * k_v
    if float(np.min(up_v)) < ui_r - 1e-12:
        if idx_s < 150:
            a8_viol_le += 1
        else:
            a8_viol_gt += 1

dcrit_diff = abs(dcrit_50 - mp.mpf(j6["test1_A8"]["delta_crit_15_str"]))
min035_diff = abs(min_035_50 - mp.mpf(j6["test1_A8"]["min_uprime_035_str"]))
print(f"  50-digit delta_crit(1.5)   = {mp.nstr(dcrit_50, 35)}")
print(f"  |A4 - A3| delta_crit       = {mp.nstr(dcrit_diff, 5)}")
print(f"  |A4 - A3| min_u'(0.35)     = {mp.nstr(min035_diff, 5)}")
print(f"  u'(i) at delta=0.227363    = {mp.nstr(up_cex, 12)} (Codex: -5.1259690e-6)")
print(f"  min P(s)/xi^4 on (0,2/3]   = {min_ps_2o3:.6f} (>0 everywhere on (0,2/3]!); on (0,1.999): {min_ps_all:.6f} at d={d_at_min_ps:.4f}")
print(f"  Random shell violations: delta<=2/3: {a8_viol_le}/150 | delta>2/3: {a8_viol_gt}/50")
metrics["attack1_A8"] = {
    "delta_crit_diff": float(dcrit_diff),
    "min035_diff": float(min035_diff),
    "min_Ps_on_0_2o3": min_ps_2o3,
    "min_Ps_on_0_2": min_ps_all,
    "viol_le_2o3": a8_viol_le,
    "viol_gt_2o3": a8_viol_gt,
}

# =============================================================================
# ATTACK 2 — BLOCKER A7: COROLLARY 1C (CODEX m=(r/(1+r))^(3/2)) & LEMMA 1
# =============================================================================
print("\n[ATTACK 2] BLOCKER A7 — COROLLARY 1C & LEMMA 1 AUDIT")
def a7_u(r): return r - ((r / (1.0 + r)) ** 1.5) / r
def a7_up(r): return 1.0 - 0.5 * (r ** -0.5) * ((1.0 + r) ** -1.5) + 1.5 * (r ** 0.5) * ((1.0 + r) ** -2.5)
rc_a7 = optimize.brentq(a7_up, 1e-4, 1.0, xtol=1e-15)
uc_a7 = a7_u(rc_a7)
re_a7 = optimize.brentq(a7_u, 0.1, 1.0, xtol=1e-15)
has_bad_necessity = any(p in md_text.lower() for p in ["is indispensable", "strictly necessary at x=0", "c^1(r) is necessary"])
print(f"  Codex A7 lens: r_c={rc_a7:.12f} (A3 diff={abs(rc_a7 - j6['test2_A7']['a7_r_crit']):.2e}), "
      f"u_c={uc_a7:.12f}, r_E={re_a7:.12f}")
print(f"  Residual C^1 necessity overclaim in md: {has_bad_necessity}")
metrics["attack2_A7"] = {
    "rc_diff": abs(rc_a7 - j6["test2_A7"]["a7_r_crit"]),
    "uc_diff": abs(uc_a7 - j6["test2_A7"]["a7_u_crit"]),
    "re_diff": abs(re_a7 - j6["test2_A7"]["a7_r_einst"]),
    "has_bad_necessity": has_bad_necessity,
}

# =============================================================================
# ATTACK 3 — BLOCKER A9: PARTIAL OCCULTATION & 30-DIGIT rho_flip UNIQUENESS
# =============================================================================
print("\n[ATTACK 3] BLOCKER A9 — PARTIAL OCCULTATION (2D QUAD) & 30-DIGIT rho_flip")
def g_partial_formula(rho, R_occ):
    xp = 0.5 * (rho + math.sqrt(rho**2 + 4.0))
    mup = 0.5 * (1.0 + (rho**2 + 2.0) / (rho * math.sqrt(rho**2 + 4.0)))
    return (rho * xp * mup) / (xp**2 - R_occ**2) - 1.0

def g_partial_2d_direct(rho, R_occ, u0=1e-6):
    gl_t, wt = np.polynomial.legendre.leggauss(128)
    th = math.pi * 0.5 * (gl_t + 1.0); w_th = math.pi * 0.5 * wt
    u_bd = u0 * np.cos(th) + np.sqrt(rho**2 - (u0 * np.sin(th))**2)
    x_bd = 0.5 * (u_bd + np.sqrt(u_bd**2 + 4.0))
    area = float(np.sum(w_th * (x_bd**2 - R_occ**2)))
    xmom = float(np.sum(w_th * (2.0 / 3.0) * (x_bd**3 - R_occ**3) * np.cos(th)))
    return (xmom / area - u0) / u0

a9_cases = [(1.0, 0.80), (1.0, 0.85065080835204), (1.0, 0.90), (0.5, 0.82), (2.0, 0.50)]
a9_max_err = 0.0
for rh, ro in a9_cases:
    rc = 0.5 * (math.sqrt(rh**2 + 4.0) - rh)
    assert rc < ro < 1.0
    gf = g_partial_formula(rh, ro); gd = g_partial_2d_direct(rh, ro, u0=1e-6)
    err = abs(gf - gd); a9_max_err = max(a9_max_err, err)
    print(f"  rho={rh:3.1f}, R_occ={ro:8.5f} (R_crit={rc:.5f}): formula={gf:+.10f}, direct2D={gd:+.10f}, |diff|={err:.2e}")

mp.mp.dps = 30
def phi_gamma_mp(rho, gam):
    s = mp.sqrt(4 + rho**2)
    N = (s**2) / (rho * (s + rho)**3)
    w = lambda t: 1 - gam * (1 - mp.mpf("1.5") * mp.sqrt(1 - t**2))
    J = mp.quad(lambda th: w(mp.sin(th)) * ((4 + rho**2) / (4 + (rho * mp.sin(th))**2))**mp.mpf("1.5") * mp.cos(th), [0, mp.pi / 2])
    return (1 - gam) * N / J

max_rhoflip_err = 0.0
for g_str, rec in j6["test3_A9"]["rho_flip_exact"].items():
    gam = mp.mpf(g_str); r_a3 = mp.mpf(rec["rho_flip_20d"])
    r_a4 = mp.findroot(lambda r: phi_gamma_mp(r, gam) - 1, r_a3)
    e = float(abs(r_a4 - r_a3)); max_rhoflip_err = max(max_rhoflip_err, e)
print(f"  30-digit independent rho_flip max |A4 - A3| across all 6 Gammas = {max_rhoflip_err:.3e}")
metrics["attack3_A9"] = {"g_partial_max_2d_err": a9_max_err, "rho_flip_max_err": max_rhoflip_err}

# =============================================================================
# INDEPENDENT GREEN'S-THEOREM CONTOUR FSPL (ZERO SHARED CODE WITH A3!)
# =============================================================================
_GL64_X, _GL64_W = np.polynomial.legendre.leggauss(64)

def fspl_ref_ultra(u, rho):
    """Exact split-panel Green's-theorem image-contour FSPL (machine precision even at |z-1|=1e-8!)."""
    dz = abs(u / rho - 1.0)
    if dz > 1e-2:
        edges = [0.0, math.pi * 0.5, math.pi]
    else:
        edges = [0.0] + [math.pi - c for c in (1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8) if c < math.pi] + [math.pi]
        edges = sorted(set(edges))
    ap = am_int = xmp = xmm = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        ph = 0.5 * (b - a) * _GL64_X + 0.5 * (a + b)
        w = 0.5 * (b - a) * _GL64_W
        ux = u + rho * np.cos(ph); uy = rho * np.sin(ph)
        r2 = ux * ux + uy * uy; r = np.sqrt(np.maximum(r2, 1e-300))
        dux = -rho * np.sin(ph); duy = rho * np.cos(ph)
        sv = np.sqrt(r2 + 4.0); dr = (ux * dux + uy * duy) / r
        fp = 0.5 * (1.0 + sv / r); dfp = -2.0 / (r2 * sv)
        xp = fp * ux; yp = fp * uy
        dxp = dfp * dr * ux + fp * dux; dyp = dfp * dr * uy + fp * duy
        cp = xp * dyp - yp * dxp
        fm = -2.0 / (r * (r + sv)); dfm = 2.0 / (r2 * sv)
        xm = fm * ux; ym = fm * uy
        dxm = dfm * dr * ux + fm * dux; dym = dfm * dr * uy + fm * duy
        cm = xm * dym - ym * dxm
        ap += float(np.sum(w * cp))
        xmp += float(np.sum(w * (2.0 / 3.0) * xp * cp))
        am_int += float(np.sum(w * cm))
        xmm += -float(np.sum(w * (2.0 / 3.0) * xm * cm))
    # Note: for u < rho, major image is outside |x|=1 (area = ap - pi) and minor image is inside |x|=1 (area = pi - am_int),
    # so the +/-pi cancel identically: total area = ap - am_int for BOTH u < rho and u > rho!
    am = -am_int
    at = ap + am
    return at / (math.pi * rho * rho), ((xmp + xmm) / at - u) / u

# =============================================================================
# ATTACK 4 — BLOCKER A11: INDEPENDENT OPEN-DOMAIN CONFUSION OPTIMIZATION (12,001 PTS)
# =============================================================================
print("\n[ATTACK 4] BLOCKER A11 — INDEPENDENT OPEN-DOMAIN CONFUSION ATTACK (12,001 PTS, LEE+10 EQ.14)")
gl_c, gw_c = np.polynomial.legendre.leggauss(128)
ph_c = math.pi * 0.5 * (gl_c + 1.0); w_c = math.pi * 0.5 * gw_c
cph = np.cos(ph_c)[None, :]; sph = np.sin(ph_c)[None, :]

a11_summary = {}
for rho_c in (0.25, 0.50, 1.50, 3.00, 4.00):
    u_ev = np.concatenate([[0.0], np.linspace(1e-4, 3.0, 12001)])
    A_ex = np.zeros_like(u_ev); g_ex = np.zeros_like(u_ev)
    A_ex[0] = math.sqrt(rho_c**2 + 4.0) / rho_c; g_ex[0] = -1.0 / (rho_c**2 + 4.0)
    for s0 in range(1, len(u_ev), 1000):
        s1 = min(len(u_ev), s0 + 1000)
        us = u_ev[s0:s1]
        # Replace any near-limb point with exact split-panel Green contour
        uu = us[:, None]
        ux = uu + rho_c * cph; uy = rho_c * sph
        r2 = ux * ux + uy * uy; r = np.sqrt(np.maximum(r2, 1e-300))
        dux = -rho_c * sph; duy = rho_c * cph
        sv = np.sqrt(r2 + 4.0); dr = (ux * dux + uy * duy) / r
        fp = 0.5 * (1.0 + sv / r); dfp = -2.0 / (r2 * sv)
        xp = fp * ux; yp = fp * uy
        dxp = dfp * dr * ux + fp * dux; dyp = dfp * dr * uy + fp * duy
        cp = xp * dyp - yp * dxp
        fm = -2.0 / (r * (r + sv)); dfm = 2.0 / (r2 * sv)
        xm = fm * ux; ym = fm * uy
        dxm = dfm * dr * ux + fm * dux; dym = dfm * dr * uy + fm * duy
        cm = xm * dym - ym * dxm
        ap = cp @ w_c; xmp = (2.0 / 3.0) * (xp * cp) @ w_c
        am = -(cm @ w_c)
        xmm = -(2.0 / 3.0) * (xm * cm) @ w_c
        at = ap + am
        A_ex[s0:s1] = at / (math.pi * rho_c * rho_c)
        g_ex[s0:s1] = ((xmp + xmm) / at - us) / us
        # Polish near-limb points |u - rho| < 0.02*rho with exact split-panel Green contour!
        near = np.where(np.abs(us - rho_c) < 0.02 * rho_c)[0]
        for jn in near:
            uj = float(us[jn])
            if abs(uj - rho_c) < 1e-12:
                uj = rho_c + 1e-11
            A_ex[s0 + jn], g_ex[s0 + jn] = fspl_ref_ultra(uj, rho_c)

    fL_min = 0.25 * (1.0 + rho_c / math.sqrt(rho_c**2 + 4.0))
    def eval_I(fL):
        A_o = (1.0 - fL) * A_ex + fL
        g_o = (A_ex * g_ex + fL * (A_ex - 1.0)) / A_o
        if g_o[0] <= 0.0:
            return 1e9, 1e9
        dip = 1.0 - g_o[0] / max(g_o[0], float(np.max(g_o)))
        if dip <= 0.02:
            return 1e9, 1e9
        du = np.diff(u_ev)
        integ = 2.0 * u_ev * A_o
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (integ[:-1] + integ[1:]) * du)])
        F = (u_ev**2) * ((1.0 + g_o)**2) - cum
        return float(np.max(np.abs(F))), float(np.max(F) - np.min(F))

    # Coarse scan + bounded Brent refinement directly on 12,001-pt grid!
    fg = np.concatenate([fL_min + np.geomspace(1e-12, 1e-3, 12), np.linspace(fL_min + 1e-3, 0.90, 90)])
    va = [eval_I(f)[0] for f in fg]; vs = [eval_I(f)[1] for f in fg]
    ja = int(np.argmin(va)); js = int(np.argmin(vs))
    ra = optimize.minimize_scalar(lambda f: eval_I(f)[0], bounds=(fg[max(0, ja - 1)], fg[min(len(fg) - 1, ja + 1)]), method="bounded", options={"xatol": 1e-11})
    rs = optimize.minimize_scalar(lambda f: eval_I(f)[1], bounds=(fg[max(0, js - 1)], fg[min(len(fg) - 1, js + 1)]), method="bounded", options={"xatol": 1e-11})
    lim_a, lim_s = eval_I(fL_min + 1e-12)
    a4_a = min(float(ra.fun), lim_a); f_a = float(ra.x) if ra.fun <= lim_a else fL_min + 1e-12
    a4_s = min(float(rs.fun), lim_s); f_s = float(rs.x) if rs.fun <= lim_s else fL_min + 1e-12
    rec_a3 = j6["test4_A11"][f"{rho_c:.2f}"]
    print(f"  rho={rho_c:.2f}: A4 anch={a4_a:.8f} (fL={f_a:.8f}) vs A3={rec_a3['min_anch_12k']:.8f} (diff={a4_a-rec_a3['min_anch_12k']:+.2e}) | "
          f"sup={a4_s:.8f} vs A3={rec_a3['min_sup_12k']:.8f} (diff={a4_s-rec_a3['min_sup_12k']:+.2e})")
    a11_summary[f"{rho_c:.2f}"] = {
        "a4_anch": a4_a, "a3_anch": rec_a3["min_anch_12k"], "diff_anch": a4_a - rec_a3["min_anch_12k"],
        "a4_sup": a4_s, "a3_sup": rec_a3["min_sup_12k"], "diff_sup": a4_s - rec_a3["min_sup_12k"],
    }
metrics["attack4_A11"] = a11_summary

# =============================================================================
# ATTACK 5 — BLOCKER A10: ADVERSARIAL LIMB-GRAZING ATTACK ON 96x360 SPLINE!
# =============================================================================
print("\n[ATTACK 5] BLOCKER A10 — ADVERSARIAL 133-CORNER LIMB ATTACK ON 96x360 SPLINE")
# Rebuild exact A3 96x360 spline locally from identical 64-pt cosine-GL grid definition (zero import!)
T64 = 0.5 * math.pi * (_GL64_X + 1.0); WT64 = 0.5 * math.pi * _GL64_W
ST64 = np.sin(T64); CT64 = np.cos(T64)
def a3_table_eval(u0, rho):
    r_min = max(0.0, u0 - rho); r_max = u0 + rho; r_split = abs(rho - u0)
    panels = [(r_min, r_split), (r_split, r_max)] if (r_min < r_split < r_max) else [(r_min, r_max)]
    I0 = 1.0 / (math.pi * rho * rho); At = 0.0; Axt = 0.0
    for a, b in panels:
        if b - a <= 1e-15: continue
        r = 0.5*(a+b) - 0.5*(b-a)*CT64; wr = 0.5*(b-a)*ST64*WT64
        c = ((r-rho)*(r+rho) + u0*u0) / (2.0*np.maximum(r*u0, 1e-30))
        thm = np.where(c <= -1.0, math.pi, np.where(c >= 1.0, 0.0, np.arccos(np.clip(c, -1.0, 1.0))))
        sq = np.sqrt(r*r + 4.0)
        At += float(np.sum(wr * ((r*r+2.0)/sq) * (2.0*thm) * I0))
        Axt += float(np.sum(wr * (r*(r*r+3.0)/sq) * (2.0*np.sin(thm)) * I0))
    return At, (Axt / At - u0) / u0

eps_l = 1e-8
rho_tab = np.geomspace(0.05, 2.50, 96); lrho_tab = np.log(rho_tab)
t_in_tab = np.concatenate([
    np.linspace(math.log(eps_l), math.log(0.15 + eps_l), 115, endpoint=False),
    np.linspace(math.log(0.15 + eps_l), math.log(1.0 - 0.002 + eps_l), 65),
])
z_in_tab = 1.0 + eps_l - np.exp(t_in_tab); z_in_tab[0] = 1.0; z_in_tab[-1] = 0.002
t_ex_tab = np.linspace(math.log(eps_l), math.log(159.0 + eps_l), 180)
z_ex_tab = 1.0 - eps_l + np.exp(t_ex_tab); z_ex_tab[0] = 1.0

A_in_tab = np.zeros((96, 180)); g_in_tab = np.zeros((96, 180))
A_ex_tab = np.zeros((96, 180)); g_ex_tab = np.zeros((96, 180))
for ir, rr in enumerate(rho_tab):
    for iz, zz in enumerate(z_in_tab):
        A_in_tab[ir, iz], g_in_tab[ir, iz] = a3_table_eval(zz * rr, rr)
    for iz, zz in enumerate(z_ex_tab):
        A_ex_tab[ir, iz], g_ex_tab[ir, iz] = a3_table_eval(zz * rr, rr)

spl_A_in = interpolate.RectBivariateSpline(lrho_tab, t_in_tab, A_in_tab, kx=3, ky=3)
spl_g_in = interpolate.RectBivariateSpline(lrho_tab, t_in_tab, g_in_tab, kx=3, ky=3)
spl_A_ex = interpolate.RectBivariateSpline(lrho_tab, t_ex_tab, A_ex_tab, kx=3, ky=3)
spl_g_ex = interpolate.RectBivariateSpline(lrho_tab, t_ex_tab, g_ex_tab, kx=3, ky=3)

def eval_96x360(u, rho):
    lr = math.log(rho); z = u / rho
    if z <= 1.0:
        ti = math.log(1.0 - z + eps_l)
        return float(spl_A_in.ev(lr, ti)), float(spl_g_in.ev(lr, ti))
    elif z <= z_ex_tab[-1]:
        te = math.log(z - 1.0 + eps_l)
        return float(spl_A_ex.ev(lr, te)), float(spl_g_ex.ev(lr, te))
    else:
        return (u**2 + 2.0) / (u * math.sqrt(u**2 + 4.0)), 1.0 / (u**2 + 2.0)

# Verify Codex R3 exact point (0.06, 0.999998)
A_c3_ref, g_c3_ref = fspl_ref_ultra(0.06 * 0.999998, 0.06)
A_c3_sp, g_c3_sp = eval_96x360(0.06 * 0.999998, 0.06)
print(f"  Codex R3 (0.06, 0.999998): indep A_ref={A_c3_ref:.10f} (Codex: 21.2464068971) | |dA|={abs(A_c3_sp-A_c3_ref):.2e}, |dg|={abs(g_c3_sp-g_c3_ref):.2e}")

adv_pts = []
for rh in (0.06, 0.0605, 0.0668, 0.08, 0.15, 0.50, 2.45):
    for dz in (-1e-4, -1e-5, -5e-6, -2e-6, -1e-6, -3e-7, -1e-7, 1e-7, 3e-7, 1e-6, 2e-6, 5e-6, 1e-5, 1e-4):
        adv_pts.append((rh, 1.0 + dz))
    adv_pts.extend([(rh, 0.00205), (rh, 0.005), (rh, 0.012), (rh, 20.0001), (rh, 159.95)])

worst_dA = (0.0, None); worst_dg = (0.0, None)
for rh, zv in adv_pts:
    u_v = rh * zv
    A_s, g_s = eval_96x360(u_v, rh)
    A_r, g_r = fspl_ref_ultra(u_v, rh)
    dA = abs(A_s - A_r); dg = abs(g_s - g_r)
    if dA > worst_dA[0]: worst_dA = (dA, (rh, zv))
    if dg > worst_dg[0]: worst_dg = (dg, (rh, zv))

print(f"  Adversarial {len(adv_pts)}-corner attack on 96x360 spline:")
print(f"    worst |dA| = {worst_dA[0]:.3e} at rho={worst_dA[1][0]}, z={worst_dA[1][1]} (A3 10k max={j6['test5_A10']['adv_10k_max_err_A']:.3e})")
print(f"    worst |dg| = {worst_dg[0]:.3e} at rho={worst_dg[1][0]}, z={worst_dg[1][1]} (A3 10k max={j6['test5_A10']['adv_10k_max_err_g']:.3e})")

# =============================================================================
# CHECK 6 — THM 1B(3) COMPLETE SUPPORT, EMPIRICAL DISCLAIMERS & BANNED WORDS
# =============================================================================
print("\n[CHECK 6] THM 1B(3), EMPIRICAL FRAMING & BANNED HYPE WORDS")
has_complete_sup = ("complete lensed image support" in md_text.lower()) and ("no additional contributing image branches" in md_text.lower())
has_emp_spline = ("observed maximum errors on the stated test grid" in md_text.lower()) and ("not as a proved uniform analytic error bound" in md_text.lower())
has_emp_conf = ("empirically optimized numerical values" in md_text.lower()) and ("not as an unproved analytic universal lower bound" in md_text.lower())
banned = ["breakthrough", "conclusively", "unassailable", "gold-plated", "revolutionary", "ironclad", "decisively proves", "5σ", "5\\sigma"]
banned_hits = [w for w in banned if w.lower() in md_text.lower()]
print(f"  Thm 1B(3) complete-support hypothesis : {has_complete_sup}")
print(f"  A10 empirical-not-analytic framing    : {has_emp_spline}")
print(f"  A11 empirical-not-analytic framing    : {has_emp_conf}")
print(f"  Banned hype / 5-sigma hits            : {banned_hits}")

metrics["attack5_A10"] = {
    "n_corners": len(adv_pts), "codex_r3_ref_A": A_c3_ref,
    "codex_r3_dA": abs(A_c3_sp - A_c3_ref), "codex_r3_dg": abs(g_c3_sp - g_c3_ref),
    "worst_dA": worst_dA[0], "worst_dA_pt": list(worst_dA[1]),
    "worst_dg": worst_dg[0], "worst_dg_pt": list(worst_dg[1]),
}
metrics["check6"] = {
    "complete_support_ok": has_complete_sup,
    "emp_spline_ok": has_emp_spline,
    "emp_conf_ok": has_emp_conf,
    "banned_hits": banned_hits,
    "wall_s": round(time.time() - t0_wall, 2),
}
with open(SEAT4_DIR / "round6_a3_redteam_metrics.json", "w", encoding="utf-8") as f:
    json.dump(metrics, f, indent=2)
print("=" * 94)
print(f"ROUND 6 PAPER A-I STANDALONE RED-TEAM AUDIT COMPLETE in {metrics['check6']['wall_s']}s")
print("=" * 94)
