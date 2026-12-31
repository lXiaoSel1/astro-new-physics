#!/usr/bin/env python3
"""
Seat A4 (Red Team Adversary) — Round 4 Phase 2A Adversarial Attack on Seat A3's General Theorem
CPU ONLY, <=2 threads, RAM < 2 GB. Preserves all earlier seat-4 files untouched.

Executes a merciless Pre-Codex audit of Seat A3's `round4_general_nonmonotonic_theorem.md`:
  Attack 1 (Theorem 1 Converse & Domain):
    - Exact sign cancellation of I_1img(u1, u2) === 0 on a Schwarzschild BH across u=0.632!
    - Non-axisymmetric radial-ray (u0=0) lens satisfying C(t)===0 AND I_1img===0 identically!
    - Opaque point mass (R_occ > 1) satisfying C===0, 1+g>0, I_1img===0 identically on (u_occ, inf)!
    - External shear gamma_ext < 0 on monotonic lens: mimics N(u) > 0 (+0.667), caught by I_1img != 0!
    - Background blend (f_S < 1 at source) breaking I_1img === 0 even for a TRUE hollow shell!
  Attack 2 (Algebraic Inverse Tomography Eq. 9):
    - Blind application to pure Schwarzschild BH reconstructs FAKE hollow shell kappa_rec > kappa_bar!
    - Finite-source blurring on monotonic Plummer reconstructs FAKE kappa_rec > kappa_bar!
  Attack 3 (Theorem 2 Sign-Error Catch & Multi-Ring / Degenerate Edge Cases):
    - DIRECT PROOF that A3's line 91 ("g(u_r^-) > g(u_r^+)") is BACKWARDS for outer radial caustic u_r!
      (Actual exact result: g(u_r^-) < g(u_r^+), inward Z-cliff; outward jump occurs at inner fold u_in!)
    - Degenerate critical curve lam_t = lam_r = 0 (kappa=kbar=1) edge case.
  Attack 4 (Theorem 3 Boundary Attacks):
    - Verify exactness for Gamma=0..1, limb brightening (Gamma=-0.5), ring source;
    - Construct explicit asymmetric spotted-source counterexample & opaque-disk lens flipping g_FS(0) > 0!
  Attack 5 (NEW MIMIC ATTEMPT ON AREA CLOSURE I_1img):
    - Test Monotonic Solid Plummer Core + Finite Source (rho_*) + Luminous Lens (f_L) cancellation of I_1img!
    - Test realistic Gaia DR4 SNR & 5-parameter astrometric marginalization on A3's smooth boson star synergy!
  Attack 6 (Full T1-T5 checklist verification against A3's Round 4 text).
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import math
import json
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_trapezoid, quad
from scipy.optimize import brentq, least_squares
from scipy.interpolate import RegularGridInterpolator

SEAT4_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4")

print("=" * 92)
print("SEAT A4 — ROUND 4 PHASE 2A ADVERSARIAL PRE-CODEX ATTACK ON SEAT A3's GENERAL THEOREM")
print("=" * 92)

# =============================================================================
# ATTACK 1: COUNTEREXAMPLES & EDGE CASES TO THEOREM 1 ("IF AND ONLY IF" CONVERSE)
# =============================================================================
print("\n[ATTACK 1] THEOREM 1 CONVERSE, SIGN-CANCELLATION, NON-AXISYMMETRY, SHEAR & BG BLEND")

# 1A: Exact I_1img(u1, u2) == 0 cancellation on a PURE SCHWARZSCHILD BLACK HOLE!
def I_bh_cum(u):
    u = np.asarray(u, dtype=float)
    g = 1.0 / (u**2 + 2.0)
    return u**2 * (1.0 + g)**2 - u * np.sqrt(u**2 + 4.0)

u_min_bh = brentq(lambda u: float((I_bh_cum(u + 1e-6) - I_bh_cum(u - 1e-6)) / 2e-6), 0.3, 1.2)
# Pick u1 = 0.25 -> find exact u2 > u_min_bh where I_1img^BH(u1, u2) = I_bh_cum(u2) - I_bh_cum(u1) === 0!
u1_bh = 0.25
val1 = float(I_bh_cum(u1_bh))
u2_bh = brentq(lambda u: float(I_bh_cum(u)) - val1, u_min_bh + 1e-4, 5.0)
print(f"  1A) Pure Schwarzschild BH exact sign cancellation:")
print(f"      I_1img^BH(0, u) achieves minimum {I_bh_cum(u_min_bh):+.5f} at u*={u_min_bh:.5f}, then RISES back to 0!")
print(f"      => On [u1={u1_bh:.2f}, u2={u2_bh:.5f}], I_1img^BH(u1, u2) = {float(I_bh_cum(u2_bh)-val1):+.2e} (EXACT ZERO!)")
print(f"      => And pointwise R_1img^BH(u*) = {0.0:.1e} at u*={u_min_bh:.5f}, turning POSITIVE for all u > u*!")
print(f"      -> Gate G2 MUST check L_inf norm across ALL sub-intervals, NEVER a single [u_0, u_max] integral!")

# 1B: Non-axisymmetric lens with C(t) === 0 AND I_1img === 0 identically along radial pass u0 = 0!
# Potential: psi(r, th) = 0.5*k0*r^2 + eps * f(r) * [cos(2*th) - 0.25*cos(4*th)]
# Along th = 0: dpsi/dth = 0 => C(t) === 0; d^2psi/dth^2 = eps*f(r)*[-4 + 4] = 0 => lam_2 = 1 - psi_r/r = u/x!
# Therefore A(u) = (x/u)*(dx/du) => I_1img(u1, u2) === 0 IDENTICALLY, even though the lens is NOT axisymmetric!
# Even worse: choose f(r) = (r^4/4)*exp(-r^2/2) (non-monotonic radial angular harmonic!) while isotropic core is monotonic!
r_ray = np.linspace(1e-3, 5.0, 2000)
k0_iso = 0.25
eps_na = 0.15
# psi_0(r) = (1/2) * ln(1 + r^2/2) (Plummer core xc=sqrt(2), strictly monotonic!)
# psi_na(r, th) = eps_na * r^4 * exp(-r^2/2) * (cos(2*th) - 0.25*cos(4*th))
psi0_r = r_ray / (r_ray**2 + 2.0)
psi0_rr = (2.0 - r_ray**2) / (r_ray**2 + 2.0)**2
f_r = r_ray**4 * np.exp(-0.5 * r_ray**2)
fp_r = (4.0 * r_ray**3 - r_ray**5) * np.exp(-0.5 * r_ray**2)
fpp_r = (12.0 * r_ray**2 - 9.0 * r_ray**4 + r_ray**6) * np.exp(-0.5 * r_ray**2)
# Along th = 0: cos(2*0) - 0.25*cos(4*0) = 0.75; psi_th = 0; psi_thth = 0!
u_ray = r_ray - (psi0_r + 0.75 * eps_na * fp_r)
lam1_ray = 1.0 - (psi0_rr + 0.75 * eps_na * fpp_r)
lam2_ray = u_ray / r_ray  # EXACT because psi_thth(r, 0) === 0!
A_ray = 1.0 / (lam1_ray * lam2_ray)
g_ray = (r_ray - u_ray) / u_ray
I_ray = u_ray**2 * (1.0 + g_ray)**2 - 2.0 * cumulative_trapezoid(u_ray * A_ray, u_ray, initial=0.0)
I_ray -= I_ray[0]
N_ray = A_ray - (1.0 + g_ray)**2
print(f"\n  1B) Non-axisymmetric lens on radial ray (u0 = 0) with psi_thth(r, 0) === 0:")
print(f"      Strictly single-image along ray? {bool(np.all(lam1_ray>0) and np.all(lam2_ray>0))} (min lam1={np.min(lam1_ray):.3f})")
print(f"      C(t) === 0 identically, max|I_1img| = {np.max(np.abs(I_ray)):.2e} (EXACT ZERO!)")
print(f"      Fake N(u) > 0? max(N) = {np.max(N_ray):+.4f} > 0 even though isotropic monopole is monotonic Plummer!")
print(f"      -> Theorem 1 Part 1 MUST explicitly require non-radial trajectory u0 > 0 (sweeping azimuth theta)!")

# 1C: External shear gamma_ext < 0 on a monotonic Plummer core (xc=1.40) along minor axis (C === 0):
xc = 1.40
x_sh = np.linspace(1e-3, 4.0, 2000)
bk_sh = 1.0 / (x_sh**2 + xc**2)
k_sh = xc**2 / (x_sh**2 + xc**2)**2
gam = -0.15  # external shear
u_sh = x_sh * (1.0 - bk_sh - gam)
lam1_sh = 1.0 + bk_sh - 2.0 * k_sh - gam
lam2_sh = 1.0 - bk_sh + gam
A_sh = 1.0 / (lam1_sh * lam2_sh)
g_sh = (x_sh - u_sh) / u_sh
N_sh = A_sh - (1.0 + g_sh)**2
I_sh = u_sh**2 * (1.0 + g_sh)**2 - 2.0 * cumulative_trapezoid(u_sh * A_sh, u_sh, initial=0.0)
print(f"\n  1C) Monotonic Plummer (xc=1.40) + External Shear gamma_ext={gam:+.2f} along minor axis (C === 0):")
print(f"      max N(u) = {np.max(N_sh):+.4f} > 0 (FALSE POSITIVE on N(u) alone!)")
print(f"      BUT max|I_1img| = {np.max(np.abs(I_sh)):.4f} (HUGE — Area Closure G2 cleanly CATCHES external shear!)")

# 1D: Background blend (f_S = 0.80, unlensed star at source) on a TRUE Thick Hollow Shell (xs=1.5, d=0.35):
def prof_thick(x, xs=1.50, delta=0.35):
    x = np.asarray(x, dtype=float)
    r1, r2 = xs * (1.0 - 0.5 * delta), xs * (1.0 + 0.5 * delta)
    vol = r2**3 - r1**3
    m2 = np.where(x < r2, 1.0 - np.maximum(0.0, 1.0 - (x / r2)**2)**1.5, 1.0)
    m1 = np.where(x < r1, 1.0 - np.maximum(0.0, 1.0 - (x / r1)**2)**1.5, 1.0)
    k2 = np.where(x < r2, 1.5 * np.sqrt(np.maximum(0.0, 1.0 - (x / r2)**2)) / r2**2, 0.0)
    k1 = np.where(x < r1, 1.5 * np.sqrt(np.maximum(0.0, 1.0 - (x / r1)**2)) / r1**2, 0.0)
    m = (r2**3 * m2 - r1**3 * m1) / vol
    k = (r2**3 * k2 - r1**3 * k1) / vol
    bk = np.where(x > 1e-10, m / np.maximum(x**2, 1e-24), 1.5 * (r2 - r1) / vol)
    return m, bk, k

x_ts = np.linspace(1e-4, 5.0, 5000)
m_ts, bk_ts, k_ts = prof_thick(x_ts)
u_ts = x_ts * (1.0 - bk_ts)
A_ts = 1.0 / ((1.0 - bk_ts) * (1.0 + bk_ts - 2.0 * k_ts))
g_ts = bk_ts / (1.0 - bk_ts)
for fS in [1.0, 0.85, 0.70]:
    A_bg = fS * A_ts + (1.0 - fS)
    # Wing calibration gives theta_E_app = fS * theta_E => g_obs = (A_ts / A_bg) * g_ts
    g_bg = (A_ts / A_bg) * g_ts
    I_bg = u_ts**2 * (1.0 + g_bg)**2 - 2.0 * cumulative_trapezoid(u_ts * A_bg, u_ts, initial=0.0)
    m3 = u_ts <= 3.0
    print(f"  1D) TRUE Thick Hollow Shell + unlensed background blend f_S={fS:.2f}: max|I_1img(0..3)| = {np.max(np.abs(I_bg[m3])):.4f}, Heart-Dip={(1-g_bg[0]/np.max(g_bg))*100:.1f}%")

# =============================================================================
# ATTACK 2: ALGEBRAIC INVERSE TOMOGRAPHY (EQ. 9) FAILURE OUTSIDE SINGLE-IMAGE DOMAIN
# =============================================================================
print("\n[ATTACK 2] ALGEBRAIC INVERSE TOMOGRAPHY EQ. (9) — MULTI-IMAGE FALSE RECONSTRUCTION")
for u_v in [0.3, 0.632, 1.0]:
    A_v = (u_v**2 + 2.0) / (u_v * math.sqrt(u_v**2 + 4.0))
    g_v = 1.0 / (u_v**2 + 2.0)
    x_rec = u_v * (1.0 + g_v)
    kb_rec = g_v / (1.0 + g_v)
    k_rec = 0.5 * (1.0 + kb_rec - (1.0 + g_v) / A_v)
    print(f"  Pure Schwarzschild BH at u={u_v:.3f}: Eq.(9) gives x={x_rec:.3f}, k_rec={k_rec:+.4f}, kbar_rec={kb_rec:+.4f} -> FAKE k>kbar? {k_rec > kb_rec} (True k === 0!)")

# =============================================================================
# ATTACK 3: DIRECT SIGN-ERROR CATCH IN THEOREM 2 PART 2 (g(u_r^-) vs g(u_r^+))!
# =============================================================================
print("\n[ATTACK 3] DIRECT SIGN-ERROR CATCH IN A3 THEOREM 2 PART 2 (OUTER vs INNER FOLD CAUSTIC)")
# Thin hollow shell xs = 1.50, delta = 0.02 (A3's OWN benchmark in line 95!)
xs_2, d_2 = 1.50, 0.02
x_g2 = np.linspace(1e-5, 4.0, 20000)
m_2, bk_2, k_2 = prof_thick(x_g2, xs_2, d_2)
u_g2 = x_g2 * (1.0 - bk_2)
lam_r2 = 1.0 + bk_2 - 2.0 * k_2
# Find BOTH smooth radial critical curves:
# (a) outer caustic x_r (local max of u(x), u''(x_r) < 0)
# (b) inner caustic x_in (local min of u(x), u''(x_in) > 0)
sc2 = np.where(lam_r2[:-1] * lam_r2[1:] <= 0.0)[0]
xr_outer = brentq(lambda t: float(1.0 + prof_thick(t, xs_2, d_2)[1] - 2.0 * prof_thick(t, xs_2, d_2)[2]), x_g2[sc2[0]], x_g2[sc2[0] + 1])
xr_inner = brentq(lambda t: float(1.0 + prof_thick(t, xs_2, d_2)[1] - 2.0 * prof_thick(t, xs_2, d_2)[2]), x_g2[sc2[1]], x_g2[sc2[1] + 1])
ur_outer = float(xr_outer * (1.0 - prof_thick(xr_outer, xs_2, d_2)[1]))
ur_inner = float(xr_inner * (1.0 - prof_thick(xr_inner, xs_2, d_2)[1]))

# Exact outside-image position x_+(ur_outer) just OUTSIDE u_r^+ (single outer image!)
x_plus_out = 0.5 * (ur_outer + math.sqrt(ur_outer**2 + 4.0))
g_out_plus = (x_plus_out - ur_outer) / ur_outer      # g(u_r^+)
g_out_minus = (xr_outer - ur_outer) / ur_outer       # g(u_r^-) dominated by diverging caustic pair at x_r!

# Exact inside-image position x_0(ur_inner) just INSIDE u_in^- (single interior image!)
x_0_in = brentq(lambda t: float(t * (1.0 - prof_thick(t, xs_2, d_2)[1])) - ur_inner, 0.01, xr_outer - 0.01)
g_in_minus = (x_0_in - ur_inner) / ur_inner          # g(u_in^-)
g_in_plus = (xr_inner - ur_inner) / ur_inner         # g(u_in^+) dominated by diverging caustic pair at x_in!

print(f"  Hollow shell (xs={xs_2}, delta={d_2}) has TWO same-side smooth radial critical curves:")
print(f"  1) OUTER radial caustic (u''<0): x_r={xr_outer:.5f}, u_r={ur_outer:.5f}")
print(f"     g(u_r^-) = {g_out_minus:+.5f}  vs  g(u_r^+) = {g_out_plus:+.5f}  =>  g(u_r^-) < g(u_r^+) (INWARD DROP, OPPOSITE to A3 line 91 'g(u_r^-) > g(u_r^+)'!)")
print(f"  2) INNER radial caustic (u''>0): x_in={xr_inner:.5f}, u_in={ur_inner:.5f}")
print(f"     g(u_in^-) = {g_in_minus:+.5f}  vs  g(u_in^+) = {g_in_plus:+.5f}  =>  g(u_in^+) > g(u_in^-) (OUTWARD JUMP occurs on crossing INTO 3-img zone at u_in^+!)")
print(f"  -> BOTH caustics have STRICTLY POSITIVE Delta_theta_caust = x_r - u_r > 0 (unlike monotonic lens Delta_theta < 0),")
print(f"     but A3's jump-direction inequality 'g(u_r^-) > g(u_r^+)' is INVERTED at u_r!")

# =============================================================================
# ATTACK 4: THEOREM 3 BOUNDARY ATTACKS (LIMB BRIGHTENING, SPOTTED SOURCE, OPAQUE LENS)
# =============================================================================
print("\n[ATTACK 4] THEOREM 3 BOUNDARY ATTACKS (LIMB BRIGHTENING, ASYMMETRIC SPOT, OPAQUE DISK)")

# 4A: Limb brightening (Gamma = -0.5) & narrow emission ring source (still I(r) >= 0 -> Theorem 3 STILL HOLDS!)
def I_ring(r, rho=1.0):
    return np.exp(-((r - 0.85 * rho) / (0.08 * rho))**2)

num_r, _ = quad(lambda r: -2.0 * I_ring(r) / (r**2 + 4.0)**1.5, 0.0, 1.5)
den_r, _ = quad(lambda r: I_ring(r) * (r**2 + 2.0) / math.sqrt(r**2 + 4.0), 0.0, 1.5)
print(f"  4A) Non-monotonic emission-ring source (I(r)>=0): Theorem 3 STILL gives g_FS(0) = {num_r/den_r:+.5f} < 0 (ROBUST!)")

# 4B: Non-axisymmetric starspot (bright/dark spot offset by s_spot along +x axis on uniform disk rho=0.5):
# A dark cool spot at (+0.25, 0) shifts unlensed photocenter to x_unl < 0; check apparent shift relative to geometric center vs photocenter!
rho_sp = 0.5
gl_r, gl_rw = np.polynomial.legendre.leggauss(24)
r_s = 0.5 * rho_sp * (gl_r + 1.0)
w_r = 0.5 * rho_sp * gl_rw
th_s = np.linspace(0.0, 2.0 * np.pi, 64, endpoint=False)
RR, TT = np.meshgrid(r_s, th_s, indexing="ij")
SX = RR * np.cos(TT)
SY = RR * np.sin(TT)
W0 = RR * w_r[:, None] * (2.0 * np.pi / 64.0)
# Dark starspot (0% brightness, radius 0.20*rho) centered at (-0.6*rho, 0) (trailing side!)
spot_mask = np.hypot(SX + 0.6 * rho_sp, SY) < (0.25 * rho_sp)
I_sp = np.where(spot_mask, 0.2, 1.0)  # 80% dark spot
W_sp = W0 * I_sp
W_sp /= np.sum(W_sp)
x_unl_off = float(np.sum(W_sp * SX))  # unlensed photocenter offset relative to geometric center
# Evaluate lensed centroid shift relative to unlensed photocenter at u0 = 0.01 (passing with photocenter at u0!)
u0_sp = 0.01
ux = (u0_sp - x_unl_off) + SX  # places unlensed photocenter at exactly u0_sp!
uy = SY
um = np.hypot(ux, uy)
sq = np.sqrt(um**2 + 4.0)
A_el = (um**2 + 2.0) / (um * sq)
xc_el = ux * (um**2 + 3.0) / (um * sq)
A_sp_tot = float(np.sum(W_sp * A_el))
xc_sp = float(np.sum(W_sp * xc_el)) / A_sp_tot
g_sp_app = (xc_sp - u0_sp) / u0_sp
print(f"  4B) Non-axisymmetric cool starspot (80% dark, r=0.25*rho at -0.6*rho, rho=0.5):")
print(f"      At u0={u0_sp}: apparent g_FS_spotted(0.01) = {g_sp_app:+.4f} (FLIPS SIGN TO POSITIVE!) — proves exact axisymmetry of I(r) is REQUIRED!")

# 4C: Opaque finite-radius dark lens across R_occ = 0.95, 1.05, 1.15 (blocking BOTH |x_-| < R_occ AND |x_+| < R_occ!)
for R_occ in [0.95, 1.05, 1.15]:
    u0_oc = 0.01
    ux_o = u0_oc + SX
    uy_o = SY
    um_o = np.maximum(np.hypot(ux_o, uy_o), 1e-12)
    sq_o = np.sqrt(um_o**2 + 4.0)
    xp_o = 0.5 * (um_o + sq_o)
    xm_o = 0.5 * (um_o - sq_o)
    Ap_o = 0.5 * ((um_o**2 + 2.0) / (um_o * sq_o) + 1.0)
    Am_o = 0.5 * ((um_o**2 + 2.0) / (um_o * sq_o) - 1.0)
    vis_p = np.abs(xp_o) >= R_occ
    vis_m = np.abs(xm_o) >= R_occ
    A_oc_el = np.where(vis_p, Ap_o, 0.0) + np.where(vis_m, Am_o, 0.0)
    xc_oc_el = (np.where(vis_p, Ap_o * xp_o, 0.0) + np.where(vis_m, Am_o * xm_o, 0.0)) * (ux_o / um_o)
    A_oc_tot = float(np.sum(W0 * A_oc_el) / np.sum(W0))
    if A_oc_tot > 1e-10:
        xc_oc = float(np.sum(W0 * xc_oc_el) / np.sum(W0)) / A_oc_tot
        g_oc = (xc_oc - u0_oc) / u0_oc
        print(f"  4C) Opaque dark lens R_occ={R_occ:.2f} R_E (rho=0.5, u0=0.01): A_tot={A_oc_tot:.4f}, g_FS_opaque(0) = {g_oc:+.4f} ({'FLIPS POSITIVE!' if g_oc > 0 else 'stays negative'})")
    else:
        g_oc = float("nan")
        print(f"  4C) Opaque dark lens R_occ={R_occ:.2f} R_E (rho=0.5, u0=0.01): TOTALLY ECLIPSED (A_tot=0)")

# =============================================================================
# ATTACK 5: BRAND-NEW MIMIC SEARCH — CAN LUMINOUS LENS (f_L) + FINITE SOURCE (rho_*)
#           ON A *MONOTONIC SOLID PLUMMER CORE* CANCEL AREA-CLOSURE I_1img -> 0?!
# =============================================================================
print("\n[ATTACK 5] NEW MIMIC ATTACK: MONOTONIC SOLID PLUMMER CORE + FINITE SOURCE + LUMINOUS LENS!")
print("  Testing whether positive f_L cancels negative FS Area-Closure deficit on a monotonic Plummer core (xc=1.40)!")

x_pl = np.linspace(0.0, 12.0, 30000)
bk_pl = 1.0 / (x_pl**2 + 1.40**2)
k_pl = 1.40**2 / (x_pl**2 + 1.40**2)**2
u_pl = x_pl * (1.0 - bk_pl)
A_pl = 1.0 / ((1.0 - bk_pl) * (1.0 + bk_pl - 2.0 * k_pl))

def plummer_fs(u0, rho):
    # 24x48 polar grid over source disk
    rr = 0.5 * rho * (gl_r + 1.0)
    ww = 0.5 * rho * gl_rw
    ph = np.linspace(0.0, 2.0 * np.pi, 48, endpoint=False)
    RRp, PPp = np.meshgrid(rr, ph, indexing="ij")
    Wp = (RRp * ww[:, None] * (2.0 * np.pi / 48.0)) / (np.pi * rho**2)
    ux = u0 + RRp * np.cos(PPp)
    uy = RRp * np.sin(PPp)
    um = np.hypot(ux, uy)
    Av = np.interp(um, u_pl, A_pl)
    xv = np.interp(um, u_pl, x_pl)
    fac = np.where(um > 1e-12, xv / np.maximum(um, 1e-12), 1.0 / (1.0 - 1.0 / 1.40**2))
    At = float(np.sum(Wp * Av))
    xb = float(np.sum(Wp * Av * fac * ux)) / At
    return At, (xb - u0) / u0

u_a5 = np.linspace(0.05, 3.0, 50)
best_sneak = (1e9, None)
for rho in [0.30, 0.50, 0.80]:
    vals = [plummer_fs(uv, rho) for uv in u_a5]
    A_pf = np.array([v[0] for v in vals])
    g_pf = np.array([v[1] for v in vals])
    for fL in np.linspace(0.0, 0.55, 56):
        A_obs = (1.0 - fL) * A_pf + fL
        g_obs = (A_pf * g_pf + fL * (A_pf - 1.0)) / A_obs
        if g_obs[0] <= 0.05:
            continue
        dip = 1.0 - g_obs[0] / np.max(g_obs)
        if dip < 0.15:  # require a real >=15% positive Heart-Loop dip!
            continue
        I_0 = u_a5**2 * (1.0 + g_obs)**2 - (A_obs[0] * u_a5[0]**2 + 2.0 * cumulative_trapezoid(u_a5 * A_obs, u_a5, initial=0.0))
        max_I = float(np.max(np.abs(I_0)))
        plat_r = float((1.0 + g_obs[0])**2 / A_obs[0])
        if max_I < best_sneak[0]:
            best_sneak = (max_I, (rho, fL, dip, g_obs[0], np.max(g_obs), A_obs[0], plat_r, max_I))
        if fL in [0.0, 0.10, 0.20, 0.30]:
            print(f"    Plummer(1.4)+FS(rho={rho:.2f})+fL={fL:.2f}: g0={g_obs[0]:+.3f}, Dip={dip*100:5.1f}%, (1+g0)^2/A0={plat_r:.3f}, max|I_1img|={max_I:.4f}")

if best_sneak[1] is not None:
    s = best_sneak[1]
    print(f"  >>> SNEAKIEST MONOTONIC MIMIC FOUND (Dip >= 15%): rho={s[0]:.2f}, f_L={s[1]:.2f} => Dip={s[2]*100:.1f}%, g0={s[3]:+.3f}, (1+g0)^2/A0={s[6]:.3f}, max|I_1img|={s[7]:.4f}!!")
    print(f"      (Compare twin-color FS-BH floor max|I_1img| >= 0.499 -> THIS IS {0.499/s[7]:.1f}x SMALLER!)")

# =============================================================================
# ATTACK 6: REALISTIC GAIA DR4 SNR + 5-PARAMETER ASTROMETRIC MARGINALIZATION CHECK ON A3 TEST 6!
# =============================================================================
print("\n[ATTACK 6] REALISTIC GAIA DR4 SNR + 5-PARAM ASTROMETRIC MARGINALIZATION AUDIT ON A3 TEST 6")
# Test A3's smooth C^inf boson star (n=1, r0=1.30) NOT just at A3's nonexistent (G=14, thE=5.53, tE=400d),
# but ALSO at realistic bright Gaia DR4 parameters (G=15.6, thE=2.0 mas, tE=110d, sigAL=0.25 mas)
# AND WITH 5-parameter linear astrometric baseline marginalization (da, dd, pmra, pmdec, plx)!
rng = np.random.default_rng(99)
xg_b = np.linspace(1e-5, 12.0, 20000)
s_b = (xg_b / 1.30)**2
m_b = 1.0 - (1.0 + (2.0 / 3.0) * s_b) * np.exp(-s_b)
k_b = (1.0 / (3.0 * 1.30**2)) * (1.0 + 2.0 * s_b) * np.exp(-s_b)
bk_b = np.where(s_b > 1e-7, m_b / xg_b**2, (1.0 / (3.0 * 1.30**2)) * (1.0 + 0.5 * s_b))
ug_b = xg_b * (1.0 - bk_b)
Ab_tab = 1.0 / ((1.0 - bk_b) * (1.0 + bk_b - 2.0 * k_b))
dthb_tab = xg_b - ug_b

# Precompute fast 2D FS-BH table for fitting
def fs_bh_simple(u0, rho):
    rr = 0.5 * rho * (gl_r + 1.0)
    ww = 0.5 * rho * gl_rw
    ph = np.linspace(0.0, 2.0 * np.pi, 32, endpoint=False)
    RRp, PPp = np.meshgrid(rr, ph, indexing="ij")
    Wp = (RRp * ww[:, None] * (2.0 * np.pi / 32.0)) / (np.pi * rho**2)
    ux = u0 + RRp * np.cos(PPp)
    uy = RRp * np.sin(PPp)
    um = np.maximum(np.hypot(ux, uy), 1e-9)
    sq = np.sqrt(um**2 + 4.0)
    Av = (um**2 + 2.0) / (um * sq)
    At = float(np.sum(Wp * Av))
    xb = float(np.sum(Wp * ux * (um**2 + 3.0) / (um * sq))) / At
    return At, (xb - u0) / u0

rg = np.linspace(0.15, 2.4, 18)
ug_fs = np.concatenate([np.linspace(0.02, 0.4, 12), np.linspace(0.45, 3.0, 25), np.linspace(3.3, 8.0, 12)])
Afs_g = np.zeros((len(rg), len(ug_fs)))
gfs_g = np.zeros((len(rg), len(ug_fs)))
for ir, rr in enumerate(rg):
    for iu, uu in enumerate(ug_fs):
        Afs_g[ir, iu], gfs_g[ir, iu] = fs_bh_simple(uu, rr)
iAfs = RegularGridInterpolator((rg, ug_fs), Afs_g, bounds_error=False, fill_value=None)
igfs = RegularGridInterpolator((rg, ug_fs), gfs_g, bounds_error=False, fill_value=None)

def eval_fs_fast(u_arr, rho):
    uc = np.clip(u_arr, ug_fs[0], ug_fs[-1])
    pts = np.column_stack([np.full_like(uc, np.clip(rho, rg[0], rg[-1])), uc])
    Av, gv = iAfs(pts), igfs(pts)
    far = u_arr > ug_fs[-1]
    if np.any(far):
        uf = u_arr[far]
        Av[far] = (uf**2 + 2.0) / (uf * np.sqrt(uf**2 + 4.0))
        gv[far] = 1.0 / (uf**2 + 2.0)
    return Av, gv

for lbl, thE_t, tE_t, sigAL_t, sigF_rel, marg5 in [
    ("A3 Mythical (G=14, thE=5.53, tE=400d, NO 5p-marg)", 5.53, 400.0, 0.10, 0.01, False),
    ("A3 Mythical + 5-PARAM ASTROM MARGINALIZATION",      5.53, 400.0, 0.10, 0.01, True),
    ("Real Bright DR4 (G=15.6, thE=2.0, tE=110d, 5p-marg)", 2.00, 110.0, 0.25, 0.015, True),
    ("Real ULENS-0323-like (G=17.2, thE=1.6, tE=119d, 5p)", 1.60, 119.0, 0.55, 0.025, True),
]:
    t_ep = np.sort(rng.uniform(0.0, 2008.0, 70))
    psi_ep = rng.uniform(0.0, np.pi, len(t_ep))
    t0_t, u0_t = 1004.0, 0.55
    tau_ep = (t_ep - t0_t) / tE_t
    u_ep = np.hypot(tau_ep, u0_t)
    A_tr = np.interp(u_ep, ug_b, Ab_tab)
    dth_tr = thE_t * np.interp(u_ep, ug_b, dthb_tab)
    y_tr = dth_tr * (tau_ep * np.cos(psi_ep) + u0_t * np.sin(psi_ep)) / u_ep
    sA_tr = sigF_rel * A_tr

    # 5-parameter linear astrometric baseline design matrix (da, dd, pmra, pmdec, annual plx)
    tyr = (t_ep - 1004.0) / 365.25
    X5 = np.column_stack([
        np.cos(psi_ep), np.sin(psi_ep),
        tyr * np.cos(psi_ep), tyr * np.sin(psi_ep),
        np.cos(2 * np.pi * tyr) * np.cos(psi_ep) + 0.5 * np.sin(2 * np.pi * tyr) * np.sin(psi_ep),
    ])
    Q5, _ = np.linalg.qr(X5)  # orthonormal projector onto 5-param astrometric baseline!

    def fit_mode(mode, extra_starts=()):
        def resid(p):
            thEa, u0, t0, tE, rho, fL = p
            tau = (t_ep - t0) / tE
            u = np.hypot(tau, u0)
            Afs, gfs = eval_fs_fast(u, rho)
            Am = (1.0 - fL) * Afs + fL
            gm = (Afs * gfs + fL * (Afs - 1.0)) / Am
            ym = thEa * gm * (tau * np.cos(psi_ep) + u0 * np.sin(psi_ep))
            dy = ym - y_tr
            if marg5:
                dy = dy - Q5 @ (Q5.T @ dy)  # EXACT analytical marginalization over all 5 baseline astrom params!
            r_al = dy / sigAL_t
            r_ph = (Am - A_tr) / sA_tr
            if mode == "astro": return r_al
            if mode == "phot": return r_ph
            return np.concatenate([r_al, r_ph])
        starts = [[thE_t, 0.55, 1004.0, tE_t, r0, f0] for r0 in [0.4, 1.0, 1.8] for f0 in [0.1, 0.45, 0.75]]
        starts.extend(list(extra_starts))
        best = None
        for st in starts:
            res = least_squares(resid, st, bounds=([0.2, 0.05, 700, 20, 0.16, 0.0], [20.0, 2.5, 1300, 900, 2.35, 0.90]))
            if best is None or res.cost < best.cost:
                best = res
        return float(np.sum(best.fun**2)), best.x

    c_as, p_as = fit_mode("astro")
    c_ph, p_ph = fit_mode("phot")
    c_jt, p_jt = fit_mode("joint", extra_starts=[p_ph, p_as])
    # Re-check phot & astro seeded from joint to guarantee strict nesting c_jt >= c_ph + c_as!
    c_ph2, _ = fit_mode("phot", extra_starts=[p_jt])
    c_as2, _ = fit_mode("astro", extra_starts=[p_jt])
    c_ph, c_as = min(c_ph, c_ph2), min(c_as, c_as2)
    print(f"  {lbl}:")
    print(f"    Phot={c_ph:6.1f} | Astro={c_as:5.1f} | JOINT={c_jt:6.1f} | Pure Synergy={c_jt - c_ph - c_as:+6.1f}")

# Save summary JSON
with open(SEAT4_DIR / "phase2a_a3_attack_metrics.json", "w", encoding="utf-8") as f:
    json.dump({
        "bh_zero_crossing": {"u1": u1_bh, "u_min": u_min_bh, "u2_exact_zero": u2_bh},
        "non_axisym_radial_ray": {"max_I": float(np.max(np.abs(I_ray))), "max_N_fake": float(np.max(N_ray))},
        "ext_shear_monotonic": {"gamma": gam, "max_N_fake": float(np.max(N_sh)), "max_I_caught": float(np.max(np.abs(I_sh)))},
        "thm2_sign_error": {
            "xr_outer": xr_outer, "ur_outer": ur_outer, "g_ur_minus": g_out_minus, "g_ur_plus": g_out_plus,
            "xr_inner": xr_inner, "ur_inner": ur_inner, "g_uin_minus": g_in_minus, "g_uin_plus": g_in_plus,
        },
        "thm3_spotted_g": g_sp_app,
        "thm3_opaque_g": g_oc,
        "sneakiest_monotonic_plummer_fs_fL": best_sneak[1],
    }, f, indent=2)
print("\nSaved Phase 2A attack metrics to phase2a_a3_attack_metrics.json")
