#!/usr/bin/env python3
"""
Cleanroom Independent Zero-Float Exact-Integer Interval Certifier (Seat 5, Wave 4)
for Front 3 (M1-NL): Linear Quadrupolar (l=2) Radial-Orbit Instability of
Regular C^{1,1/2} Energy-Monotone Osipkov-Merritt Plummer Spheres.

Pure Python standard-library implementation using exact-integer arithmetic
throughout the mathematical proof path (floating-point is used only for
wall-clock timing metadata in the execution receipt).

Mathematical Theorem Certified:
  For the 3D gravitational Vlasov-Poisson equilibrium with Plummer potential
    Phi_0(r) = -(1 + r^2)^{-1/2},  Psi(r) = (1 + r^2)^{-1/2},
    rho_0(r) = (3 / (4 pi)) (1 + r^2)^{-5/2},
  and Osipkov-Merritt distribution F(Q) with Q = -E - (a / 2) L^2 (a = 1/r_a^2):
    F(Q) = (3 sqrt(2) / (2 pi^3)) Q_+^{3/2} [ a + (16/7)(1 - a) Q_+^2 ],
  which is strictly energy-monotone (F'(Q) > 0 on (0, 1]) for all a < 16/13
  (r_a > r_* = sqrt(13)/4), the self-adjoint compact l=2 Birman-Schwinger
  operator M_2(lambda_0) on H^1_dot_2(R^3) satisfies strictly
    < M_2(lambda_0) U_test, U_test >_{H^1_dot} > || U_test ||_{H^1_dot}^2
  for the explicit rational trial potential
    U_test(x) = phi_A(r) Y_{2,0}(hat{x}),
    phi_A(r) = r^2 / (1 + r^2)^2 + 7 r^2 / (4 + r^2)^2
             = u^2 (1 - u^2) [ 1 + 7 / (1 + 3 u^2)^2 ],   u = Psi(r),
    || U_test ||_{H^1_dot}^2 = 50239 / 82944,
  at three certified operating points across two energy-monotone models:
    1. r_a^2 = 5/6 (a = 6/5), lambda_0 = 1/200 (0.005): RQ_lo > 1.05 > 1
    2. r_a^2 = 5/6 (a = 6/5), lambda_0 = 1/100 (0.010): RQ_lo > 1.02 > 1
    3. r_a = 1.00  (a = 1),   lambda_0 = 1/1000 (0.001): RQ_lo > 1.002 > 1
  plus two global negative-control upper bounds (< 1):
    - a = 6/5, lambda_0 = 2 (high-lambda Parseval bound)
    - a = 0, all lambda > 0 (isotropic Plummer Antonov bound).

Proof Architecture:
  - Fixed-point exact-integer outward-rounded interval arithmetic at P = 56 bits
    using floor/ceil integer shifts and math.isqrt exclusively.
  - Pure-integer Machin pi and precomputed-factorial quadrant-reduced
    sincos_point_fast with explicit Taylor remainder bounds.
  - Degree-2 3-variable Taylor Model (TM2, 11 ints) giving O(h^3)-remainder
    integration in both 1D (orbit angle) and 2D (orbit space).
  - Desingularized (x, u_2) orbit coordinates (u_1 = 1 - x^2, du_1 du_2 = 2x dx du_2)
    eliminating sqrt(1 - u_1) singularities at radial orbits u_1 -> 1.
  - Switchover Lorentzian h(z) = 1/(1+z^2) for u(phi) and dphi/dchi; tm2_lorentz
    uses the global third-derivative bound (1/6)|h'''(z)| <= 2/(1 + z_min^2)^2
    valid on all of R, so soundness does not depend on |z| <= 1.
  - Harmonic tail bound: Parseval identity + lambda-free lower bound
    g(w) >= -max(0, 2 a L / W_3 - 1) for all n <= -3, folded as a smooth
    pointwise lower-bound Taylor Model S_2^{lb}(s_1, s_2).
  - Complement-domain accounting: exact Fraction area conservation over
    [x_min, 1] x [eps, u_core] via adaptive binary rectangular bisection,
    analytic positivity verification (S_2 >= 0) on D_core = {u_2 >= u_core}
    and D_rad_hi = {u_1 >= 1 - delta, u_2 >= u_*}, exact rational negative-tail
    bound on D_rad_lo = {u_1 >= 1 - delta, u_2 <= u_*}, and outward-rounded
    upper Riemann-sum negative-tail bound on D_weak = {u_2 <= eps}.
"""

import datetime
import hashlib
import heapq
import json
import math
import os
import platform
import sys
import time
from fractions import Fraction

# ==============================================================================
# SECTION 1: Pure-Integer Outward-Rounded Fixed-Point Interval Arithmetic
# ==============================================================================

P = 56
ONE = 1 << P
MASK = ONE - 1


def _floor_div(a, b):
    return a // b if b > 0 else (-a) // (-b)


def _ceil_div(a, b):
    return -((-a) // b) if b > 0 else -(a // (-b))


def iv_from_rat(num, den):
    if den < 0:
        num, den = -num, -den
    return ((num << P) // den, -((-(num << P)) // den))


def iv_from_frac(f):
    return iv_from_rat(f.numerator, f.denominator)


def iv_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def iv_sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def iv_neg(a):
    return (-a[1], -a[0])


def iv_mul(a, b):
    a0, a1 = a
    b0, b1 = b
    if a0 >= 0 and b0 >= 0:
        return ((a0 * b0) >> P, -((-(a1 * b1)) >> P))
    p1 = a0 * b0
    p2 = a0 * b1
    p3 = a1 * b0
    p4 = a1 * b1
    lo = min(p1, p2, p3, p4)
    hi = max(p1, p2, p3, p4)
    return (lo >> P, -((-hi) >> P))


def iv_sq(a):
    a0, a1 = a
    if a0 >= 0:
        return ((a0 * a0) >> P, -((-(a1 * a1)) >> P))
    if a1 <= 0:
        return ((a1 * a1) >> P, -((-(a0 * a0)) >> P))
    m = -a0 if -a0 > a1 else a1
    return (0, -((-(m * m)) >> P))


def iv_div(a, b):
    a0, a1 = a
    b0, b1 = b
    if b0 <= 0 <= b1:
        raise ZeroDivisionError("Interval division by interval containing 0")
    if a0 >= 0 and b0 > 0:
        return ((a0 << P) // b1, -((-(a1 << P)) // b0))
    q1l = _floor_div(a0 << P, b0); q1h = _ceil_div(a0 << P, b0)
    q2l = _floor_div(a0 << P, b1); q2h = _ceil_div(a0 << P, b1)
    q3l = _floor_div(a1 << P, b0); q3h = _ceil_div(a1 << P, b0)
    q4l = _floor_div(a1 << P, b1); q4h = _ceil_div(a1 << P, b1)
    return (min(q1l, q2l, q3l, q4l), max(q1h, q2h, q3h, q4h))


def iv_sqrt(a):
    a0, a1 = a
    if a0 < 0:
        raise ValueError(f"iv_sqrt of negative lower bound: {a0}")
    lo = math.isqrt(a0 << P)
    s1 = a1 << P
    hi = math.isqrt(s1)
    if hi * hi < s1:
        hi += 1
    return (lo, hi)


def iv_scale_rat(a, num, den):
    if num >= 0:
        return ((a[0] * num) // den, -((-(a[1] * num)) // den))
    return ((a[1] * num) // den, -((-(a[0] * num)) // den))


def int_to_dec_floor(v, digits=9):
    """Exact pure-integer decimal string <= v * 2^(-P) (rounds toward -inf)."""
    scale = 10 ** digits
    scaled = (v * scale) >> P  # floor(v * 10^digits / 2^P)
    if scaled < 0:
        av = -scaled
        return f"-{av // scale}.{av % scale:0{digits}d}"
    return f"{scaled // scale}.{scaled % scale:0{digits}d}"


def int_to_dec_ceil(v, digits=9):
    """Exact pure-integer decimal string >= v * 2^(-P) (rounds toward +inf)."""
    scale = 10 ** digits
    scaled = -((-(v * scale)) >> P)  # ceil(v * 10^digits / 2^P)
    if scaled < 0:
        av = -scaled
        return f"-{av // scale}.{av % scale:0{digits}d}"
    return f"{scaled // scale}.{scaled % scale:0{digits}d}"


def _atan_inv_int(m, prec_bits):
    """Rigorous outward enclosure of arctan(1/m) at scale 2^prec_bits (m >= 2)."""
    G = prec_bits + 32
    lo = 0
    hi = 0
    m2 = m * m
    m_pow = m
    k = 0
    while True:
        denom = (2 * k + 1) * m_pow
        t_lo = (1 << G) // denom
        t_hi = -((-(1 << G)) // denom)
        if k % 2 == 0:
            lo += t_lo
            hi += t_hi
        else:
            lo -= t_hi
            hi -= t_lo
            if t_hi <= 1:
                next_denom = (2 * k + 3) * (m_pow * m2)
                hi += -((-(1 << G)) // next_denom)
                break
        m_pow *= m2
        k += 1
    shift = G - prec_bits
    return (lo >> shift, -((-hi) >> shift))


def _compute_pi():
    a5 = _atan_inv_int(5, P + 8)
    a239 = _atan_inv_int(239, P + 8)
    return ((16 * a5[0] - 4 * a239[1]) >> 8, -((-(16 * a5[1] - 4 * a239[0])) >> 8))


PI = _compute_pi()
TWO_PI = (PI[0] << 1, PI[1] << 1)
HALF_PI = (PI[0] >> 1, -((-PI[1]) >> 1))
HALF_PI_MID = (HALF_PI[0] + HALF_PI[1]) >> 1
SQRT2 = iv_sqrt((ONE << 1, ONE << 1))

# Precomputed 1/k! at guard precision PG = P + 12 for fast exact sincos
G_TRIG = 12
PG = P + G_TRIG
INV_FACT_LO = []
INV_FACT_HI = []
_fac = 1
for _k in range(21):
    if _k > 1:
        _fac *= _k
    INV_FACT_LO.append((1 << PG) // _fac)
    INV_FACT_HI.append(-((-(1 << PG)) // _fac))

_MAX_R_NUM, _MAX_R_DEN = 81, 100
_MAX_R_INT = (_MAX_R_NUM << P) // _MAX_R_DEN
_SIN_TAIL_PG = -((-( (_MAX_R_NUM ** 17) << PG )) // ((_MAX_R_DEN ** 17) * math.factorial(17)))
_COS_TAIL_PG = -((-( (_MAX_R_NUM ** 18) << PG )) // ((_MAX_R_DEN ** 18) * math.factorial(18)))


def sincos_point_fast(x_int):
    """Rigorous outward enclosure ((cos_lo, cos_hi), (sin_lo, sin_hi)) of x_int * 2^(-P)."""
    if x_int >= 0:
        q = (x_int + (HALF_PI_MID >> 1)) // HALF_PI_MID
    else:
        q = -((-x_int + (HALF_PI_MID >> 1)) // HALF_PI_MID)
    if q == 0:
        r_lo = r_hi = x_int
    elif q > 0:
        r_lo = x_int - q * HALF_PI[1]
        r_hi = x_int - q * HALF_PI[0]
    else:
        r_lo = x_int - q * HALF_PI[0]
        r_hi = x_int - q * HALF_PI[1]
    rm = (r_lo + r_hi) >> 1
    rad_r = r_hi - rm
    if rm - r_lo > rad_r:
        rad_r = rm - r_lo

    neg_rm = rm < 0
    ar = -rm if neg_rm else rm
    if ar > _MAX_R_INT:
        raise ValueError(f"sincos reduced argument out of range: {ar}")

    y = ar << G_TRIG
    c_lo = c_hi = 1 << PG
    s_lo = s_hi = y
    p_lo = p_hi = y

    for k in range(1, 9):
        e_lo = (p_lo * y) >> PG
        e_hi = -((-(p_hi * y)) >> PG)
        t_lo = (e_lo * INV_FACT_LO[2 * k]) >> PG
        t_hi = -((-(e_hi * INV_FACT_HI[2 * k])) >> PG)
        if k & 1:
            c_lo -= t_hi
            c_hi -= t_lo
        else:
            c_lo += t_lo
            c_hi += t_hi
        if k < 8:
            p_lo = (e_lo * y) >> PG
            p_hi = -((-(e_hi * y)) >> PG)
            ts_lo = (p_lo * INV_FACT_LO[2 * k + 1]) >> PG
            ts_hi = -((-(p_hi * INV_FACT_HI[2 * k + 1])) >> PG)
            if k & 1:
                s_lo -= ts_hi
                s_hi -= ts_lo
            else:
                s_lo += ts_lo
                s_hi += ts_hi

    c_lo = ((c_lo - _COS_TAIL_PG) >> G_TRIG) - rad_r
    c_hi = (-((-(c_hi + _COS_TAIL_PG)) >> G_TRIG)) + rad_r
    s_lo = ((s_lo - _SIN_TAIL_PG) >> G_TRIG) - rad_r
    s_hi = (-((-(s_hi + _SIN_TAIL_PG)) >> G_TRIG)) + rad_r
    if neg_rm:
        s_lo, s_hi = -s_hi, -s_lo
    if c_lo < -ONE: c_lo = -ONE
    if c_hi > ONE: c_hi = ONE
    if s_lo < -ONE: s_lo = -ONE
    if s_hi > ONE: s_hi = ONE

    quad = q & 3
    if quad == 0:
        return (c_lo, c_hi), (s_lo, s_hi)
    elif quad == 1:
        return (-s_hi, -s_lo), (c_lo, c_hi)
    elif quad == 2:
        return (-c_hi, -c_lo), (-s_hi, -s_lo)
    else:
        return (s_lo, s_hi), (-c_hi, -c_lo)


# ==============================================================================
# SECTION 2: Degree-2 3-Variable Pure-Integer Taylor Model (TM2)
#   Tuple of 11 ints: (c, g1, g2, g3, q11, q12, q22, q13, q23, q33, r)
# ==============================================================================

def tm2_const_iv(iv):
    c = (iv[0] + iv[1]) >> 1
    r = iv[1] - c
    if c - iv[0] > r:
        r = c - iv[0]
    return (c, 0, 0, 0, 0, 0, 0, 0, 0, 0, r)


def tm2_const_int(c_int):
    return (c_int, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)


def tm2_var(iv, axis):
    """
    Construct a TM2 enclosing the affine parametrization
      x(s) = ((1 - s)/2) * a + ((1 + s)/2) * b   for s in [-1, 1],
    given outward-rounded endpoints iv = (l, u) with l = floor(2^P * a) and
    u = ceil(2^P * b) (so 0 <= 2^P * a - l < 1 and 0 <= u - 2^P * b < 1).
    Setting g = (u - l) >> 1 and c = l + g, the affine discrepancy
    d(s) = 2^P * x(s) - (c + g * s) attains its extrema at s = +-1:
      - at s = -1: c - g = l, so d(-1) = 2^P * a - l in [0, 1);
      - at s = +1: c + g = u - ((u - l) & 1), so d(+1) in (-1, 0] (even u - l)
                   or d(+1) in (0, 1] (odd u - l).
    Hence |d(s)| <= 1 for all s in [-1, 1] unconditionally, so r = 1 is valid
    for every exact rational interval [a, b] (including even-width non-dyadic
    intervals such as [1/4, 7/20]).
    """
    g = (iv[1] - iv[0]) >> 1
    c = iv[0] + g
    r = 1
    if axis == 1:
        return (c, g, 0, 0, 0, 0, 0, 0, 0, 0, r)
    elif axis == 2:
        return (c, 0, g, 0, 0, 0, 0, 0, 0, 0, r)
    return (c, 0, 0, g, 0, 0, 0, 0, 0, 0, r)


def tm2_bounds(x):
    c, g1, g2, g3, q11, q12, q22, q13, q23, q33, r = x
    sym = abs(g1) + abs(g2) + abs(g3) + abs(q12) + abs(q13) + abs(q23) + r
    lo_q = (q11 if q11 < 0 else 0) + (q22 if q22 < 0 else 0) + (q33 if q33 < 0 else 0)
    hi_q = (q11 if q11 > 0 else 0) + (q22 if q22 > 0 else 0) + (q33 if q33 > 0 else 0)
    return (c - sym + lo_q, c + sym + hi_q)


def tm2_add(x, y):
    return (x[0]+y[0], x[1]+y[1], x[2]+y[2], x[3]+y[3],
            x[4]+y[4], x[5]+y[5], x[6]+y[6], x[7]+y[7], x[8]+y[8], x[9]+y[9],
            x[10]+y[10])


def tm2_sub(x, y):
    return (x[0]-y[0], x[1]-y[1], x[2]-y[2], x[3]-y[3],
            x[4]-y[4], x[5]-y[5], x[6]-y[6], x[7]-y[7], x[8]-y[8], x[9]-y[9],
            x[10]+y[10])


def tm2_scale_int(x, k):
    ak = k if k >= 0 else -k
    return (x[0]*k, x[1]*k, x[2]*k, x[3]*k,
            x[4]*k, x[5]*k, x[6]*k, x[7]*k, x[8]*k, x[9]*k,
            x[10]*ak)


def tm2_scale_rat(x, num, den):
    an = num if num >= 0 else -num
    out = [0] * 11
    e = 0
    for i in range(10):
        q, rem = divmod(x[i] * num, den)
        out[i] = q
        if rem:
            e += 1
    out[10] = -((-(x[10] * an)) // den) + e
    return tuple(out)


def tm2_mul(x, y):
    xc, xg1, xg2, xg3, xq11, xq12, xq22, xq13, xq23, xq33, xr = x
    yc, yg1, yg2, yg3, yq11, yq12, yq22, yq13, yq23, yq33, yr = y

    p = xc * yc; c = p >> P; e = 1 if (p & MASK) else 0
    p = xc * yg1 + yc * xg1; g1 = p >> P
    if p & MASK: e += 1
    p = xc * yg2 + yc * xg2; g2 = p >> P
    if p & MASK: e += 1
    p = xc * yq11 + yc * xq11 + xg1 * yg1; q11 = p >> P
    if p & MASK: e += 1
    p = xc * yq12 + yc * xq12 + xg1 * yg2 + xg2 * yg1; q12 = p >> P
    if p & MASK: e += 1
    p = xc * yq22 + yc * xq22 + xg2 * yg2; q22 = p >> P
    if p & MASK: e += 1

    axc = xc if xc >= 0 else -xc
    ayc = yc if yc >= 0 else -yc

    if (xg3 == 0 and yg3 == 0 and xq13 == 0 and yq13 == 0
            and xq23 == 0 and yq23 == 0 and xq33 == 0 and yq33 == 0):
        lx = abs(xg1) + abs(xg2)
        ly = abs(yg1) + abs(yg2)
        qx = abs(xq11) + abs(xq12) + abs(xq22) + xr
        qy = abs(yq11) + abs(yq12) + abs(yq22) + yr
        err_raw = axc * yr + ayc * xr + lx * qy + qx * ly + qx * qy
        return (c, g1, g2, 0, q11, q12, q22, 0, 0, 0, (-((-err_raw) >> P)) + e)

    p = xc * yg3 + yc * xg3; g3 = p >> P
    if p & MASK: e += 1
    p = xc * yq13 + yc * xq13 + xg1 * yg3 + xg3 * yg1; q13 = p >> P
    if p & MASK: e += 1
    p = xc * yq23 + yc * xq23 + xg2 * yg3 + xg3 * yg2; q23 = p >> P
    if p & MASK: e += 1
    p = xc * yq33 + yc * xq33 + xg3 * yg3; q33 = p >> P
    if p & MASK: e += 1

    lx = abs(xg1) + abs(xg2) + abs(xg3)
    ly = abs(yg1) + abs(yg2) + abs(yg3)
    qx = abs(xq11) + abs(xq12) + abs(xq22) + abs(xq13) + abs(xq23) + abs(xq33) + xr
    qy = abs(yq11) + abs(yq12) + abs(yq22) + abs(yq13) + abs(yq23) + abs(yq33) + yr
    err_raw = axc * yr + ayc * xr + lx * qy + qx * ly + qx * qy
    return (c, g1, g2, g3, q11, q12, q22, q13, q23, q33, (-((-err_raw) >> P)) + e)


def tm2_sq(x):
    xc, xg1, xg2, xg3, xq11, xq12, xq22, xq13, xq23, xq33, xr = x
    p = xc * xc; c = p >> P; e = 1 if (p & MASK) else 0
    p = (xc * xg1) << 1; g1 = p >> P
    if p & MASK: e += 1
    p = (xc * xg2) << 1; g2 = p >> P
    if p & MASK: e += 1
    p = ((xc * xq11) << 1) + xg1 * xg1; q11 = p >> P
    if p & MASK: e += 1
    p = (xc * xq12 + xg1 * xg2) << 1; q12 = p >> P
    if p & MASK: e += 1
    p = ((xc * xq22) << 1) + xg2 * xg2; q22 = p >> P
    if p & MASK: e += 1
    axc = xc if xc >= 0 else -xc

    if xg3 == 0 and xq13 == 0 and xq23 == 0 and xq33 == 0:
        lx = abs(xg1) + abs(xg2)
        qx = abs(xq11) + abs(xq12) + abs(xq22) + xr
        err_raw = ((axc * xr) << 1) + ((lx * qx) << 1) + qx * qx
        return (c, g1, g2, 0, q11, q12, q22, 0, 0, 0, (-((-err_raw) >> P)) + e)

    p = (xc * xg3) << 1; g3 = p >> P
    if p & MASK: e += 1
    p = (xc * xq13 + xg1 * xg3) << 1; q13 = p >> P
    if p & MASK: e += 1
    p = (xc * xq23 + xg2 * xg3) << 1; q23 = p >> P
    if p & MASK: e += 1
    p = ((xc * xq33) << 1) + xg3 * xg3; q33 = p >> P
    if p & MASK: e += 1

    lx = abs(xg1) + abs(xg2) + abs(xg3)
    qx = abs(xq11) + abs(xq12) + abs(xq22) + abs(xq13) + abs(xq23) + abs(xq33) + xr
    err_raw = ((axc * xr) << 1) + ((lx * qx) << 1) + qx * qx
    return (c, g1, g2, g3, q11, q12, q22, q13, q23, q33, (-((-err_raw) >> P)) + e)


def _tm2_uni3(x, f_iv, fp_iv, fpp_iv, sixth_M3_hi):
    xc, xg1, xg2, xg3, xq11, xq12, xq22, xq13, xq23, xq33, xr = x
    fc = (f_iv[0] + f_iv[1]) >> 1
    ef = max(f_iv[1] - fc, fc - f_iv[0])
    fpc = (fp_iv[0] + fp_iv[1]) >> 1
    efp = max(fp_iv[1] - fpc, fpc - fp_iv[0])
    afp = max(abs(fp_iv[0]), abs(fp_iv[1]))
    fppc = (fpp_iv[0] + fpp_iv[1]) >> 1
    efpp = max(fpp_iv[1] - fppc, fppc - fpp_iv[0])
    afpp = max(abs(fpp_iv[0]), abs(fpp_iv[1]))
    hfppc = fppc >> 1
    ehfpp = (efpp + 1) >> 1
    if fppc & 1:
        ehfpp += 1

    e = 0
    p = fpc * xg1; g1 = p >> P
    if p & MASK: e += 1
    p = fpc * xg2; g2 = p >> P
    if p & MASK: e += 1

    pr = xg1 * xg1; g11 = pr >> P; eg = 1 if (pr & MASK) else 0
    pr = xg1 * xg2; g12 = pr >> P
    if pr & MASK: eg += 1
    pr = xg2 * xg2; g22 = pr >> P
    if pr & MASK: eg += 1

    p = fpc * xq11 + hfppc * g11; q11 = p >> P
    if p & MASK: e += 1
    p = fpc * xq12 + fppc * g12; q12 = p >> P
    if p & MASK: e += 1
    p = fpc * xq22 + hfppc * g22; q22 = p >> P
    if p & MASK: e += 1

    if xg3 == 0 and xq13 == 0 and xq23 == 0 and xq33 == 0:
        g3 = q13 = q23 = q33 = 0
        lx = abs(xg1) + abs(xg2)
        q_sum = abs(xq11) + abs(xq12) + abs(xq22)
    else:
        p = fpc * xg3; g3 = p >> P
        if p & MASK: e += 1
        pr = xg1 * xg3; g13 = pr >> P
        if pr & MASK: eg += 1
        pr = xg2 * xg3; g23 = pr >> P
        if pr & MASK: eg += 1
        pr = xg3 * xg3; g33 = pr >> P
        if pr & MASK: eg += 1
        p = fpc * xq13 + fppc * g13; q13 = p >> P
        if p & MASK: e += 1
        p = fpc * xq23 + fppc * g23; q23 = p >> P
        if p & MASK: e += 1
        p = fpc * xq33 + hfppc * g33; q33 = p >> P
        if p & MASK: e += 1
        lx = abs(xg1) + abs(xg2) + abs(xg3)
        q_sum = abs(xq11) + abs(xq12) + abs(xq22) + abs(xq13) + abs(xq23) + abs(xq33)

    Lg = lx + q_sum
    qd = q_sum + xr
    Rx = lx + qd

    lx2_hi = -((-(lx * lx)) >> P)
    quad_tail_hi = -((-(((lx * qd) << 1) + qd * qd)) >> P)
    Rx2_hi = -((-(Rx * Rx)) >> P)
    Rx3_hi = -((-(Rx2_hi * Rx)) >> P)

    err_raw = (efp * Lg + afp * xr + afpp * eg + ehfpp * lx2_hi
               + ((afpp * quad_tail_hi + 1) >> 1) + sixth_M3_hi * Rx3_hi)
    return (fc, g1, g2, g3, q11, q12, q22, q13, q23, q33, ef + (-((-err_raw) >> P)) + e)


def tm2_inv(x, min_lo=None):
    lo, hi = tm2_bounds(x)
    if min_lo is not None and min_lo > lo:
        lo = min_lo
    if lo <= 0:
        raise ZeroDivisionError(f"tm2_inv non-positive range [{lo}, {hi}]")
    xc = x[0]
    one_iv = (ONE, ONE)
    f_iv = iv_div(one_iv, (xc, xc))
    f2_iv = iv_sq(f_iv)
    fp_iv = iv_neg(f2_iv)
    fpp_iv = iv_scale_rat(iv_mul(f2_iv, f_iv), 2, 1)
    inv_lo2 = iv_sq(iv_div(one_iv, (lo, lo)))
    sixth_M3_hi = iv_sq(inv_lo2)[1]
    return _tm2_uni3(x, f_iv, fp_iv, fpp_iv, sixth_M3_hi)


def tm2_div(x, y, min_lo=None):
    return tm2_mul(x, tm2_inv(y, min_lo=min_lo))


def tm2_sqrt(x):
    lo, hi = tm2_bounds(x)
    if lo <= 0:
        raise ValueError(f"tm2_sqrt non-positive range [{lo}, {hi}]")
    xc = x[0]
    one_iv = (ONE, ONE)
    sq_c = iv_sqrt((xc, xc))
    fp_iv = iv_div(one_iv, (sq_c[0] << 1, sq_c[1] << 1))
    fpp_iv = iv_neg(iv_div(one_iv, iv_scale_rat(iv_mul((xc, xc), sq_c), 4, 1)))
    sq_lo = iv_sqrt((lo, lo))
    lo2_sq_lo = iv_mul(iv_sq((lo, lo)), sq_lo)
    sixth_M3_hi = iv_div(one_iv, iv_scale_rat(lo2_sq_lo, 16, 1))[1]
    return _tm2_uni3(x, sq_c, fp_iv, fpp_iv, sixth_M3_hi)


def tm2_cos(x):
    c_iv, s_iv = sincos_point_fast(x[0])
    fp_iv = (-s_iv[1], -s_iv[0])
    fpp_iv = (-c_iv[1], -c_iv[0])
    sixth_M3_hi = -((-ONE) // 6)
    return _tm2_uni3(x, c_iv, fp_iv, fpp_iv, sixth_M3_hi)


def tm2_lorentz(z_tm):
    """Exact TM2 for h(z) = 1 / (1 + z^2) with (1/6)|h'''(z)| <= 2 / (1 + z_min^2)^2."""
    zc = z_tm[0]
    zlo, zhi = tm2_bounds(z_tm)
    z_abs_lo = zlo if zlo > 0 else (-zhi if zhi < 0 else 0)
    one_iv = (ONE, ONE)
    zc_iv = (zc, zc)
    zc_sq = iv_sq(zc_iv)
    den_c = iv_add(one_iv, zc_sq)
    den_c2 = iv_sq(den_c)
    den_c3 = iv_mul(den_c2, den_c)
    f_c = iv_div(one_iv, den_c)
    fp_c = iv_neg(iv_div(iv_scale_rat(zc_iv, 2, 1), den_c2))
    fpp_c = iv_div(iv_sub(iv_scale_rat(zc_sq, 6, 1), (ONE << 1, ONE << 1)), den_c3)
    den_min = iv_add(one_iv, iv_sq((z_abs_lo, z_abs_lo)))
    sixth_M3_hi = iv_div((ONE << 1, ONE << 1), iv_sq(den_min))[1]
    return _tm2_uni3(z_tm, f_c, fp_c, fpp_c, sixth_M3_hi)


def tm2_f1_f2(w_tm, lam_iv):
    """Underflow-free exact TM2 for f1(w)=w^2/(lam^2+w^2) and f2(w)=w/(lam^2+w^2)."""
    wc = w_tm[0]
    w_lo, w_hi = tm2_bounds(w_tm)
    w_abs_lo = w_lo if w_lo > 0 else (-w_hi if w_hi < 0 else 0)
    w_abs_hi = max(abs(w_lo), abs(w_hi))
    one_iv = (ONE, ONE)
    lam_sq = iv_sq(lam_iv)
    wc_iv = (wc, wc)
    wc_sq = iv_sq(wc_iv)
    den_c = iv_add(lam_sq, wc_sq)
    inv_den_c = iv_div(one_iv, den_c)
    den_min = iv_add(lam_sq, iv_sq((w_abs_lo, w_abs_lo)))
    inv_den_min = iv_div(one_iv, den_min)

    r_lam_c = iv_mul(lam_sq, inv_den_c)
    r_w_c = iv_mul(wc_iv, inv_den_c)

    f1_c = iv_mul(wc_sq, inv_den_c)
    f1p_c = iv_scale_rat(iv_mul(r_lam_c, r_w_c), 2, 1)
    r_diff1 = iv_mul(iv_sub(lam_sq, iv_scale_rat(wc_sq, 3, 1)), inv_den_c)
    f1pp_c = iv_scale_rat(iv_mul(iv_mul(r_lam_c, r_diff1), inv_den_c), 2, 1)
    w2_hi = iv_sq((w_abs_hi, w_abs_hi))[1]
    t_a = iv_mul(lam_sq, inv_den_min)
    t_b = iv_mul((w_abs_hi, w_abs_hi), inv_den_min)
    mx = max(w2_hi, lam_sq[1])
    t_c = iv_mul((mx, mx), inv_den_min)
    m3_1 = iv_scale_rat(iv_mul(iv_mul(t_a, t_b), iv_mul(t_c, inv_den_min)), 4, 1)[1]
    inv_lam = iv_div(one_iv, lam_iv)
    g_m3_1 = iv_scale_rat(iv_mul(iv_sq(inv_lam), inv_lam), 2, 1)[1]
    if g_m3_1 < m3_1:
        m3_1 = g_m3_1
    f1_tm = _tm2_uni3(w_tm, f1_c, f1p_c, f1pp_c, m3_1)

    f2_c = r_w_c
    f2p_c = iv_mul(iv_mul(iv_sub(lam_sq, wc_sq), inv_den_c), inv_den_c)
    r_diff2 = iv_mul(iv_sub(wc_sq, iv_scale_rat(lam_sq, 3, 1)), inv_den_c)
    f2pp_c = iv_scale_rat(iv_mul(iv_mul(r_w_c, r_diff2), inv_den_c), 2, 1)
    m3_2 = iv_scale_rat(iv_sq(inv_den_min), 2, 1)[1]
    f2_tm = _tm2_uni3(w_tm, f2_c, f2p_c, f2pp_c, m3_2)
    return f1_tm, f2_tm


def tm2_integrate_s3_fast(x, h_c, h_r):
    """Simpson-level exact s3 integration scaled by positive scalar interval [h_c-h_r, h_c+h_r]."""
    q33_div3, rem3 = divmod(x[9], 3)
    c0 = x[0] + q33_div3
    r0 = x[10] + (1 if rem3 else 0)
    g1, g2, q11, q12, q22 = x[1], x[2], x[4], x[5], x[6]

    p0 = h_c * c0; nc = p0 >> P; e = 1 if (p0 & MASK) else 0
    p1 = h_c * g1; ng1 = p1 >> P
    if p1 & MASK: e += 1
    p2 = h_c * g2; ng2 = p2 >> P
    if p2 & MASK: e += 1
    p4 = h_c * q11; nq11 = p4 >> P
    if p4 & MASK: e += 1
    p5 = h_c * q12; nq12 = p5 >> P
    if p5 & MASK: e += 1
    p6 = h_c * q22; nq22 = p6 >> P
    if p6 & MASK: e += 1

    if h_r == 0:
        nr = (-((-(h_c * r0)) >> P)) + e
    else:
        tot_abs = abs(c0) + abs(g1) + abs(g2) + abs(q11) + abs(q12) + abs(q22) + r0
        nr = (-((-(h_c * r0 + h_r * tot_abs)) >> P)) + e
    return (nc, ng1, ng2, 0, nq11, nq12, nq22, 0, 0, 0, nr)


def tm2_avg_2d(x):
    """Exact 2D average over (s1, s2) in [-1, 1]^2: c + (q11 + q22)/3 +- r."""
    qdiv, rem = divmod(x[4] + x[6], 3)
    c_avg = x[0] + qdiv
    r_avg = x[10] + (1 if rem else 0)
    return (c_avg - r_avg, c_avg + r_avg, c_avg, r_avg)


def tm2_antideriv_s3(T_left, x_deriv, h_iv, h_c, h_r):
    """Exact O(h^3)-remainder forward antiderivative from s3 = -1 to s3 in [-1, 1]."""
    half_h = (h_iv[0] >> 1, -((-h_iv[1]) >> 1))
    xh = tm2_mul(x_deriv, tm2_const_iv(half_h))
    xc, xg1, xg2, xg3, xq11, xq12, xq22, xq13, xq23, xq33, xr = xh

    q33_3, e3 = divmod(xq33, 3)
    c_inc = xc - (xg3 >> 1) + q33_3
    e = (1 if (xg3 & 1) else 0) + (1 if e3 else 0)
    g1_inc = xg1 - (xq13 >> 2)
    if xq13 & 3: e += 1
    g2_inc = xg2 - (xq23 >> 2)
    if xq23 & 3: e += 1
    g3_inc = xc + (xq33 >> 2)
    if xq33 & 3: e += 1
    q33_inc = xg3 >> 1
    if xg3 & 1: e += 1

    r_inc = (abs(xq11) + abs(xq12) + abs(xq22)
             + ((abs(xq13) + 3) >> 2) + ((abs(xq23) + 3) >> 2)
             + ((abs(xq33) + 11) // 12) + e + (xr << 1))
    T_cell = (T_left[0] + c_inc, T_left[1] + g1_inc, T_left[2] + g2_inc, g3_inc,
              T_left[4] + xq11, T_left[5] + xq12, T_left[6] + xq22,
              xg1, xg2, q33_inc, T_left[10] + r_inc)
    T_right = tm2_add(T_left, tm2_integrate_s3_fast(x_deriv, h_c, h_r))
    return T_cell, T_right


def tm2_antideriv_s3_bwd(T_right, x_deriv, h_iv, h_c, h_r):
    """Exact O(h^3)-remainder backward antiderivative from s3 = +1 down to s3 in [-1, 1]."""
    half_h = (h_iv[0] >> 1, -((-h_iv[1]) >> 1))
    xh = tm2_mul(x_deriv, tm2_const_iv(half_h))
    xc, xg1, xg2, xg3, xq11, xq12, xq22, xq13, xq23, xq33, xr = xh

    q33_3, e3 = divmod(xq33, 3)
    c_dec = xc + (xg3 >> 1) + q33_3
    e = (1 if (xg3 & 1) else 0) + (1 if e3 else 0)
    g1_dec = xg1 + (xq13 >> 2)
    if xq13 & 3: e += 1
    g2_dec = xg2 + (xq23 >> 2)
    if xq23 & 3: e += 1
    g3_new = xc + (xq33 >> 2)
    if xq33 & 3: e += 1
    q33_new = xg3 >> 1
    if xg3 & 1: e += 1

    r_dec = (abs(xq11) + abs(xq12) + abs(xq22)
             + ((abs(xq13) + 3) >> 2) + ((abs(xq23) + 3) >> 2)
             + ((abs(xq33) + 11) // 12) + e + (xr << 1))
    T_cell = (T_right[0] - c_dec, T_right[1] - g1_dec, T_right[2] - g2_dec, g3_new,
              T_right[4] - xq11, T_right[5] - xq12, T_right[6] - xq22,
              xg1, xg2, q33_new, T_right[10] + r_dec)
    T_left = tm2_sub(T_right, tm2_integrate_s3_fast(x_deriv, h_c, h_r))
    return T_cell, T_left


# ==============================================================================
# SECTION 3: Exact Rational Trial Function phi_A, Grids, & Tail Bounds
# ==============================================================================

def exact_norm2_trial_A():
    """
    Exact H^1_dot norm^2 for phi_A(r) = psi_1(r) + 7 psi_2(r),
    where psi_m(r) = r^2 / (m^2 + r^2)^2 and the bilinear form is
      C(m, n) = (1/(4 pi)) int_0^infty (r^2 psi_m' psi_n' + 6 psi_m psi_n) dr
              = (m^2 + 5 m n + n^2) / (4 (m + n)^5).
    Evaluates to 50239 / 82944.
    """
    def C(m, n):
        return Fraction(m * m + 5 * m * n + n * n, 4 * ((m + n) ** 5))
    val = C(1, 1) + 14 * C(1, 2) + 49 * C(2, 2)
    if val != Fraction(50239, 82944):
        raise ArithmeticError(f"Unexpected norm^2 value: {val} != 50239/82944")
    return val


def eval_phi_A_iv(u_iv):
    """Rigorous enclosure of phi_A(u) = s(1-s) + 7 s(1-s)/(1+3s)^2 for s = u^2."""
    s0 = (u_iv[0] * u_iv[0]) >> P
    s1 = -((-(u_iv[1] * u_iv[1])) >> P)
    if s1 > ONE:
        s1 = ONE
    one_iv = (ONE, ONE)

    def f1(s):
        return iv_mul((s, s), (ONE - s, ONE - s))

    v1a, v1b = f1(s0), f1(s1)
    lo1 = min(v1a[0], v1b[0])
    hi1 = max(v1a[1], v1b[1])
    half = ONE >> 1
    if s0 <= half <= s1:
        hi1 = max(hi1, ONE >> 2)

    def f2(s):
        den = iv_add(one_iv, (3 * s, 3 * s))
        return iv_div(iv_mul((s, s), (ONE - s, ONE - s)), iv_sq(den))

    v2a, v2b = f2(s0), f2(s1)
    lo2 = min(v2a[0], v2b[0])
    hi2 = max(v2a[1], v2b[1])
    s_pk = iv_from_rat(1, 5)
    if s_pk[1] >= s0 and s_pk[0] <= s1:
        hi2 = max(hi2, ONE >> 4)

    return (lo1 + 7 * lo2, hi1 + 7 * hi2)


def make_graded_chi_nodes(level):
    if level == 0:
        segs = [(Fraction(0), Fraction(1, 16), 4),
                (Fraction(1, 16), Fraction(1, 4), 6),
                (Fraction(1, 4), Fraction(1), 10)]
    elif level == 1:
        segs = [(Fraction(0), Fraction(1, 128), 4),
                (Fraction(1, 128), Fraction(1, 32), 4),
                (Fraction(1, 32), Fraction(1, 8), 5),
                (Fraction(1, 8), Fraction(1, 2), 7),
                (Fraction(1, 2), Fraction(1), 6)]
    elif level == 2:
        segs = [(Fraction(0), Fraction(1, 512), 4),
                (Fraction(1, 512), Fraction(1, 128), 4),
                (Fraction(1, 128), Fraction(1, 32), 4),
                (Fraction(1, 32), Fraction(1, 8), 5),
                (Fraction(1, 8), Fraction(1, 2), 7),
                (Fraction(1, 2), Fraction(1), 6)]
    else:
        segs = [(Fraction(0), Fraction(1, 4096), 4),
                (Fraction(1, 4096), Fraction(1, 512), 4),
                (Fraction(1, 512), Fraction(1, 128), 4),
                (Fraction(1, 128), Fraction(1, 32), 4),
                (Fraction(1, 32), Fraction(1, 8), 5),
                (Fraction(1, 8), Fraction(1, 2), 7),
                (Fraction(1, 2), Fraction(1), 6)]
    nodes = [Fraction(0)]
    for a, b, n in segs:
        for k in range(1, n + 1):
            nodes.append(a + (b - a) * Fraction(k, n))
    return nodes


def make_scaled_nodes(base_nodes, mult):
    if mult == 1:
        return base_nodes
    out = [base_nodes[0]]
    for a, b in zip(base_nodes[:-1], base_nodes[1:]):
        for k in range(1, mult + 1):
            out.append(a + (b - a) * Fraction(k, mult))
    return out


def build_grid_tm2(frac_nodes):
    cells = []
    for fa, fb in zip(frac_nodes[:-1], frac_nodes[1:]):
        df = fb - fa
        mid_f = (fa + fb) * Fraction(1, 2)
        half_f = df * Fraction(1, 2)
        h_iv = iv_scale_rat(PI, df.numerator, df.denominator)
        h_c = (h_iv[0] + h_iv[1]) >> 1
        h_r = max(h_iv[1] - h_c, h_c - h_iv[0])
        x_mid = iv_scale_rat(PI, mid_f.numerator, mid_f.denominator)
        half_h = iv_scale_rat(PI, half_f.numerator, half_f.denominator)
        c_m = (x_mid[0] + x_mid[1]) >> 1
        r_m = max(x_mid[1] - c_m, c_m - x_mid[0])
        c_h = (half_h[0] + half_h[1]) >> 1
        r_h = max(half_h[1] - c_h, c_h - half_h[0])
        x_tm = (c_m, 0, 0, c_h, 0, 0, 0, 0, 0, 0, r_m + r_h)
        half_x = tm2_scale_rat(x_tm, 1, 2)
        sin_hx = tm2_cos(tm2_sub(half_x, tm2_const_iv(HALF_PI)))
        cos_hx = tm2_cos(half_x)
        c2_tm = tm2_sq(cos_hx)
        s2_tm = tm2_sq(sin_hx)
        tan_hx = tm2_div(sin_hx, cos_hx) if fb < Fraction(1) else None
        cot_hx = tm2_div(cos_hx, sin_hx) if fa > Fraction(0) else None
        inv_c2 = tm2_sq(tm2_inv(cos_hx)) if fb < Fraction(1) else None
        inv_s2 = tm2_sq(tm2_inv(sin_hx)) if fa > Fraction(0) else None
        cells.append((h_iv, h_c, h_r, c2_tm, s2_tm, tan_hx, cot_hx, inv_c2, inv_s2))
    return cells


def box_Q_iv(u1_iv, u2_iv, a_iv):
    one_iv = (ONE, ONE)
    s_iv = iv_add(u1_iv, u2_iv)
    p_iv = iv_mul(u1_iv, u2_iv)
    om_u1sq = iv_sub(one_iv, iv_sq(u1_iv))
    om_u2sq = iv_sub(one_iv, iv_sq(u2_iv))
    if om_u1sq[0] < 0: om_u1sq = (0, om_u1sq[1])
    if om_u2sq[0] < 0: om_u2sq = (0, om_u2sq[1])
    neg_E = iv_div(iv_mul(p_iv, iv_add(one_iv, p_iv)), s_iv)
    half_a_L2 = iv_div(iv_mul(a_iv, iv_mul(om_u1sq, om_u2sq)), s_iv)
    return iv_sub(neg_E, half_a_L2)


def eval_boundary_floor(u1_iv, u2_iv, a_iv, lam_iv):
    if a_iv[0] < ONE:
        raise ValueError("eval_boundary_floor requires a >= 1 (so F'(Q) <= (9 sqrt(2) a/(4 pi^3)) Q^{1/2})")
    one_iv = (ONE, ONE)
    Q_iv = box_Q_iv(u1_iv, u2_iv, a_iv)
    if Q_iv[1] <= 0 or u1_iv[1] <= u2_iv[0]:
        return (0, 0)
    Q_hi = Q_iv[1]
    fp_hi = iv_mul(iv_scale_rat(a_iv, 3, 1), iv_sqrt((Q_hi, Q_hi)))[1]
    s_iv = iv_add(u1_iv, u2_iv)
    p_iv = iv_mul(u1_iv, u2_iv)
    p32 = iv_mul(p_iv, iv_sqrt(p_iv))
    Tr_hi = iv_div(iv_mul(PI, s_iv), iv_mul(SQRT2, p32))[1]
    du_hi = u1_iv[1] - u2_iv[0]
    if du_hi <= 0:
        return (0, 0)
    one_p = iv_add(one_iv, p_iv)
    one_2p = iv_add(one_iv, (p_iv[0] << 1, p_iv[1] << 1))
    s_sq = iv_sq(s_iv)
    J_hi = iv_mul((du_hi, du_hi), iv_div(iv_add(iv_sq(one_p), iv_mul(one_2p, s_sq)), iv_mul(s_sq, s_iv)))[1]
    om_u1sq = iv_sub(one_iv, iv_sq(u1_iv))
    om_u2sq = iv_sub(one_iv, iv_sq(u2_iv))
    if om_u1sq[0] < 0: om_u1sq = (0, om_u1sq[1])
    if om_u2sq[0] < 0: om_u2sq = (0, om_u2sq[1])
    L_hi = iv_sqrt(iv_div(iv_scale_rat(iv_mul(om_u1sq, om_u2sq), 2, 1), s_iv))[1]
    mu_hi = iv_mul(a_iv, (L_hi, L_hi))[1]

    ratio_hi = iv_div((mu_hi, mu_hi), lam_iv)[1]
    neg_mult = min(ratio_hi, iv_sq((ratio_hi, ratio_hi))[1])

    op_u1 = (ONE + u1_iv[0], ONE + u1_iv[1])
    op_u2 = (ONE + u2_iv[0], ONE + u2_iv[1])
    den1 = iv_mul(op_u2, iv_add(one_iv, iv_add((p_iv[0] << 1, p_iv[1] << 1), iv_sq(u2_iv))))
    dpsi_hi_1 = iv_mul(iv_scale_rat(PI, 2, 1), iv_sqrt(iv_div(op_u1, den1)))[1]
    dpsi_hi_2 = iv_add(PI, iv_mul(iv_div(iv_scale_rat(PI, 3, 2), SQRT2), (L_hi, L_hi)))[1]
    dpsi_hi = min(dpsi_hi_1, dpsi_hi_2)
    two_pi_lo = PI[0] << 1
    if dpsi_hi < two_pi_lo:
        gap_lo = two_pi_lo - dpsi_hi
        W2_lo = iv_div((gap_lo << 1, gap_lo << 1), (Tr_hi, Tr_hi))[0]
        if W2_lo > 0:
            b2_hi = max(0, iv_sub(iv_div((mu_hi << 1, mu_hi << 1), (W2_lo, W2_lo)), one_iv)[1])
            if b2_hi < neg_mult:
                neg_mult = b2_hi

    phi_sq_hi = iv_sq(eval_phi_A_iv((u2_iv[0], u1_iv[1])))[1]
    wt = iv_mul((fp_hi, fp_hi), iv_mul((Tr_hi, Tr_hi), (J_hi, J_hi)))
    mag = iv_scale_rat(iv_mul(wt, iv_mul((neg_mult, neg_mult), (phi_sq_hi, phi_sq_hi))), 3, 4)[1]
    pos_mult = ONE + ratio_hi
    pos_hi = iv_mul(wt, iv_mul((pos_mult, pos_mult), (phi_sq_hi, phi_sq_hi)))[1]
    return (-mag, pos_hi)


def compute_outer_tails(a_frac, lam_frac, eps_frac, delta_frac, u_core_frac, u_star_frac, norm2_iv):
    """
    Pure-integer verification and upper bounds on the four complement regions of D_cert:
      1) D_core   = {u2 >= u_core}: verify a*L*T_r < 2*pi - Delta_psi => S_2 >= 0 pointwise.
      2) D_rad_hi = {u1 >= 1 - delta, u2 >= u_star}: verify a*L*T_r < 2*pi - Delta_psi => S_2 >= 0.
      3) D_rad_lo = {u1 >= 1 - delta, u2 <= u_star}: rational bound <= (9 a^3/(16 lam^2)) E_{u*} L_del^4.
      4) D_weak   = {u2 <= eps}: upper Riemann sum for (18 a^2/(pi^2 lam^2)) E_eps^{5/2} I_weak / norm2.
    """
    one_iv = (ONE, ONE)
    a_iv = iv_from_frac(a_frac)
    lam_iv = iv_from_frac(lam_frac)
    if not (Fraction(1) <= a_frac < Fraction(16, 13)):
        raise ValueError(f"compute_outer_tails requires energy-monotone a in [1, 16/13), got {a_frac}")

    # 1) D_core positivity verification
    uc = iv_from_frac(u_core_frac)
    L_core_hi = iv_div(iv_sub(one_iv, iv_sq(uc)), iv_sqrt(uc))[1]
    Tr_core_hi = iv_div(iv_mul(SQRT2, PI), iv_mul(iv_sq(uc), iv_sqrt(iv_add(one_iv, uc))))[1]
    op_uc = iv_add(one_iv, uc)
    dpsi_core_hi = iv_mul(iv_scale_rat(PI, 2, 1), iv_sqrt(iv_div((ONE << 1, ONE << 1), iv_mul(iv_sq(op_uc), op_uc))))[1]
    gap_core_lo = (PI[0] << 1) - dpsi_core_hi
    prod_core_hi = iv_mul(a_iv, iv_mul((L_core_hi, L_core_hi), (Tr_core_hi, Tr_core_hi)))[1]
    if not (gap_core_lo > prod_core_hi):
        raise ArithmeticError(f"D_core positivity condition failed: {gap_core_lo} <= {prod_core_hi}")

    # 2) D_rad_hi positivity verification
    u1c = iv_from_frac(Fraction(1) - delta_frac)
    us = iv_from_frac(u_star_frac)
    L_del2_frac = 2 * delta_frac * (2 - delta_frac) / (1 - delta_frac)
    L_del_hi = iv_sqrt(iv_from_frac(L_del2_frac))[1]
    dpsi_rad_hi = iv_add(PI, iv_mul(iv_div(iv_scale_rat(PI, 3, 2), SQRT2), (L_del_hi, L_del_hi)))[1]
    gap_rad_lo = (PI[0] << 1) - dpsi_rad_hi
    Tr_rad_hi = iv_div(iv_mul(PI, iv_add(u1c, us)),
                       iv_mul(SQRT2, iv_mul(iv_mul(u1c, iv_sqrt(u1c)), iv_mul(us, iv_sqrt(us)))))[1]
    prod_rad_hi = iv_mul(a_iv, iv_mul((L_del_hi, L_del_hi), (Tr_rad_hi, Tr_rad_hi)))[1]
    if not (gap_rad_lo > prod_rad_hi):
        raise ArithmeticError(f"D_rad_hi positivity condition failed: {gap_rad_lo} <= {prod_rad_hi}")

    # 3) D_rad_lo exact rational bound
    E_ustar_frac = u_star_frac * (1 + u_star_frac)
    rad_lo_frac = Fraction(9, 16) * (a_frac ** 3) / (lam_frac ** 2) * E_ustar_frac * (L_del2_frac ** 2)
    rad_lo_hi = iv_from_frac(rad_lo_frac)[1]

    # 4) D_weak rigorous 128-bin upper Riemann sum bound
    N_w = 128
    I_weak_hi = 0
    for m in range(N_w):
        ua = iv_from_rat(m, N_w)
        ub = iv_from_rat(m + 1, N_w)
        u_iv = (ua[0], ub[1])
        u2_iv = iv_sq(u_iv)
        om = iv_sub(one_iv, u2_iv)
        if om[0] < 0:
            om = (0, om[1])
        inv_d = iv_div(one_iv, iv_add(one_iv, iv_scale_rat(u2_iv, 3, 1)))
        fac = iv_add(one_iv, iv_scale_rat(iv_sq(inv_d), 7, 1))
        num = iv_mul(iv_mul(iv_mul(u2_iv, iv_sqrt(u_iv)), iv_mul(iv_sq(om), iv_sqrt(om))), iv_sq(fac))
        den = iv_add(a_iv, iv_mul(iv_sub(one_iv, a_iv), u2_iv))
        I_weak_hi += iv_div(num, den)[1]
    I_weak_hi = -((-I_weak_hi) // N_w)

    E_eps_iv = iv_from_frac(eps_frac * (1 + eps_frac))
    E_eps_52 = iv_mul(iv_sq(E_eps_iv), iv_sqrt(E_eps_iv))
    pref_weak = iv_div(iv_scale_rat(iv_sq(a_iv), 18, 1), iv_mul(iv_sq(PI), iv_sq(lam_iv)))
    weak_hi = iv_div(iv_mul(pref_weak, iv_mul(E_eps_52, (I_weak_hi, I_weak_hi))), norm2_iv)[1]

    return rad_lo_hi + weak_hi, {
        'core_gap_lo_minus_prod_hi': gap_core_lo - prod_core_hi,
        'rad_hi_gap_lo_minus_prod_hi': gap_rad_lo - prod_rad_hi,
        'rad_lo_hi': rad_lo_hi,
        'rad_lo_exact_frac': f"{rad_lo_frac.numerator}/{rad_lo_frac.denominator}",
        'weak_hi': weak_hi,
        'total_outer_tail_hi': rad_lo_hi + weak_hi,
    }


def compute_global_parseval_upper_bound(a_frac, lam_frac, norm2_iv):
    """
    Global Parseval upper bound on RQ(lam) over phase space D = {Q > 0} for a >= 1,
    used for the high-lambda negative control.
    Since g_0(w) <= 1 and g_2(w) <= 1 + a*L/lam <= 1 + sqrt(2 a)/lam
    (as Q = -E - (a/2)L^2 > 0 and -E <= 1 imply a*L <= sqrt(2 a)):
      <M_2(lam) U, U> <= (1 + (3/4) sqrt(2 a)/lam) * int_0^infty r^2 phi(r)^2 (int F'(Q) d^3v) dr.
    For a >= 1, F'(Q) <= (9 sqrt(2) a / (4 pi^3)) Q^{1/2}; integrating over velocity
    via int_0^1 sqrt(t(1-t)) dt = pi/8 and substituting u = (1 + r^2)^{-1/2} yields:
      <M_2(lam) U, U> <= (1 + (3/4) sqrt(2 a)/lam) * (9 a / (4 pi))
                         * int_0^1 (sqrt(1 - u^2) / (a + (1 - a) u^2)) phi(u)^2 du.
    Bounded from above by a 128-bin outward-rounded upper Riemann sum.
    """
    if a_frac < Fraction(1, 1):
        raise ValueError("compute_global_parseval_upper_bound requires a >= 1")
    if lam_frac <= Fraction(0, 1):
        raise ValueError("compute_global_parseval_upper_bound requires lam > 0")
    one_iv = (ONE, ONE)
    a_iv = iv_from_frac(a_frac)
    lam_iv = iv_from_frac(lam_frac)
    N_b = 128
    I_hi = 0
    for m in range(N_b):
        ua = iv_from_rat(m, N_b)
        ub = iv_from_rat(m + 1, N_b)
        u_iv = (ua[0], ub[1])
        u2_iv = iv_sq(u_iv)
        om = iv_sub(one_iv, u2_iv)
        if om[0] < 0:
            om = (0, om[1])
        phi_iv = eval_phi_A_iv(u_iv)
        num = iv_mul(iv_sqrt(om), iv_sq(phi_iv))
        den = iv_add(a_iv, iv_mul(iv_sub(one_iv, a_iv), u2_iv))
        I_hi += iv_div(num, den)[1]
    I_hi = -((-I_hi) // N_b)
    # Multiplier: 1 + (3/4) * sqrt(2 a) / lam
    mult_hi = iv_add(one_iv, iv_div(iv_scale_rat(iv_sqrt(iv_scale_rat(a_iv, 2, 1)), 3, 4), lam_iv))[1]
    pref_hi = iv_div(iv_scale_rat(a_iv, 9, 4), PI)[1]
    raw_hi = iv_mul((mult_hi, mult_hi), iv_mul((pref_hi, pref_hi), (I_hi, I_hi)))[1]
    return iv_div((raw_hi, raw_hi), norm2_iv)[1]


def compute_isotropic_antonov_upper_bound(norm2_iv):
    """
    Global Parseval upper bound on RQ(a=0, lam) valid for all lam > 0
    (isotropic Plummer sphere, a = 0, F(Q) = (24 sqrt(2)/(7 pi^3)) Q_+^{7/2}):
      Since a = 0, g_0(w) <= 1 and g_2(w) = w^2/(lam^2 + w^2) <= 1 everywhere,
      and int F'(Q) d^3v = d(rho_0)/d(Psi) = (15 / (4 pi)) Psi^4, we have
      <M_2(lam) U_A, U_A> <= (15 / (4 pi)) int_0^infty Psi(r)^4 r^2 phi_A(r)^2 dr
                           = (15 / (4 pi)) int_0^1 sqrt(1 - u^2) phi_A(u)^2 du
      for every lam > 0. Bounded from above via a 128-bin upper Riemann sum.
    """
    one_iv = (ONE, ONE)
    N_b = 128
    I_hi = 0
    for m in range(N_b):
        ua = iv_from_rat(m, N_b)
        ub = iv_from_rat(m + 1, N_b)
        u_iv = (ua[0], ub[1])
        u2_iv = iv_sq(u_iv)
        om = iv_sub(one_iv, u2_iv)
        if om[0] < 0:
            om = (0, om[1])
        phi_iv = eval_phi_A_iv(u_iv)
        I_hi += iv_mul(iv_sqrt(om), iv_sq(phi_iv))[1]
    I_hi = -((-I_hi) // N_b)
    pref_hi = iv_div((15 * ONE, 15 * ONE), iv_scale_rat(PI, 4, 1))[1]
    raw_hi = iv_mul((pref_hi, pref_hi), (I_hi, I_hi))[1]
    return iv_div((raw_hi, raw_hi), norm2_iv)[1]


# ==============================================================================
# SECTION 4: TM2 Box Evaluator & Adaptive Binary Rectangular Bisection Certifier
# ==============================================================================

def eval_box_tm2(x_iv, u2_iv, a_iv, lam_iv, grids_chi_by_mult, grids_phi_by_mult,
                 mult=1, n_pos_max=3, n_k0_max=1):
    x_tm = tm2_var(x_iv, 1)
    u2_tm = tm2_var(u2_iv, 2)
    one_tm = tm2_const_int(ONE)
    a_tm = tm2_const_iv(a_iv)

    x_lo_sq = (x_iv[0] * x_iv[0]) >> P
    gap2 = ONE - u2_iv[0]
    g2_ratio = gap2 // x_lo_sq if x_lo_sq > 0 else (1 << 30)
    u1_hi = ONE - x_lo_sq
    r2_ratio = (u1_hi * gap2) // (u2_iv[0] * x_lo_sq) if (u2_iv[0] > 0 and x_lo_sq > 0) else (1 << 30)

    def pick_lvl(ratio):
        if ratio < 20: return 0
        if ratio < 300: return 1
        if ratio < 5000: return 2
        return 3

    grid_phi = grids_phi_by_mult[mult][pick_lvl(g2_ratio)]
    grid_chi = grids_chi_by_mult[mult][pick_lvl(r2_ratio)]

    try:
        x2_tm = tm2_sq(x_tm)
        u1_tm = tm2_sub(one_tm, x2_tm)
        diff_u = tm2_sub(u1_tm, u2_tm)
        s_tm = tm2_add(u1_tm, u2_tm)
        p_tm = tm2_mul(u1_tm, u2_tm)
        neg_u3_tm = tm2_div(tm2_add(one_tm, p_tm), s_tm)

        om_u2 = tm2_sub(one_tm, u2_tm)
        op_u1 = tm2_add(one_tm, u1_tm)
        op_u2 = tm2_add(one_tm, u2_tm)
        L_tm = tm2_mul(x_tm, tm2_sqrt(tm2_div(tm2_scale_int(tm2_mul(op_u1, tm2_mul(om_u2, op_u2)), 2), s_tm)))
        L2_tm = tm2_sq(L_tm)

        Q_tm = tm2_sub(tm2_div(tm2_mul(p_tm, tm2_add(one_tm, p_tm)), s_tm), tm2_mul(tm2_scale_rat(a_tm, 1, 2), L2_tm))
        Q_lo, Q_hi = tm2_bounds(Q_tm)
        if Q_hi <= 0:
            return (0, 0, 0, 0, 0, 0, 'empty')

        one_p = tm2_add(one_tm, p_tm)
        one_2p = tm2_add(one_tm, tm2_scale_int(p_tm, 2))
        s_sq = tm2_sq(s_tm)
        J_u_tm = tm2_mul(diff_u, tm2_div(tm2_add(tm2_sq(one_p), tm2_mul(one_2p, s_sq)), tm2_mul(s_sq, s_tm)))
        J_xu_tm = tm2_mul(tm2_scale_int(x_tm, 2), J_u_tm)
        C_psi_tm = tm2_sqrt(tm2_div(tm2_scale_int(tm2_mul(op_u1, op_u2), 2), s_tm))

        sq_om_u2 = tm2_sqrt(om_u2)
        inv_sq_om_u2 = tm2_inv(sq_om_u2)
        inv_x = tm2_inv(x_tm)
        x_over_sq = tm2_mul(x_tm, inv_sq_om_u2)
        sq_over_x = tm2_mul(sq_om_u2, inv_x)

        dpsi_sum = tm2_const_int(0)
        for (_, hpc, hpr, _, _, tan_hx, cot_hx, _, _) in grid_phi:
            use_s = (cot_hx is None) or (tan_hx is not None and ((x_over_sq[0] * tan_hx[0]) >> P) <= ONE)
            if use_s:
                u_tm = tm2_add(u2_tm, tm2_mul(diff_u, tm2_lorentz(tm2_mul(x_over_sq, tan_hx))))
            else:
                u_tm = tm2_sub(u1_tm, tm2_mul(diff_u, tm2_lorentz(tm2_mul(sq_over_x, cot_hx))))
            sq_tm = tm2_sqrt(tm2_scale_int(tm2_add(u_tm, neg_u3_tm), 2))
            dpsi_sum = tm2_add(dpsi_sum, tm2_integrate_s3_fast(tm2_inv(tm2_mul(tm2_add(one_tm, u_tm), sq_tm)), hpc, hpr))
        Dpsi_half_tm = tm2_mul(C_psi_tm, dpsi_sum)

        inv_u1 = tm2_inv(u1_tm)
        inv_u2 = tm2_inv(u2_tm)
        inv_p32 = tm2_inv(tm2_mul(p_tm, tm2_sqrt(p_tm)))
        sq_r = tm2_sqrt(tm2_div(tm2_mul(u1_tm, om_u2), u2_tm))
        R_tm = tm2_mul(sq_r, inv_x)
        inv_R_tm = tm2_mul(x_tm, tm2_inv(sq_r))

        T_cur = tm2_const_int(0)
        Psi_cur = tm2_const_int(0)
        raw = []
        for (hc, hcc, hcr, c2_tm, s2_tm, tan_hx, cot_hx, inv_c2, inv_s2) in grid_chi:
            u_tm = tm2_inv(tm2_add(tm2_mul(c2_tm, inv_u1), tm2_mul(s2_tm, inv_u2)))
            inv_sq = tm2_inv(tm2_sqrt(tm2_scale_int(tm2_add(u_tm, neg_u3_tm), 2)))
            dt_dchi = tm2_mul(tm2_add(tm2_mul(u1_tm, s2_tm), tm2_mul(u2_tm, c2_tm)), tm2_mul(inv_p32, inv_sq))

            use_Rtan = (cot_hx is None) or (tan_hx is not None and ((R_tm[0] * tan_hx[0]) >> P) <= ONE)
            if use_Rtan:
                dphi_dchi = tm2_mul(tm2_mul(R_tm, inv_c2), tm2_lorentz(tm2_mul(R_tm, tan_hx)))
            else:
                dphi_dchi = tm2_mul(tm2_mul(inv_R_tm, inv_s2), tm2_lorentz(tm2_mul(inv_R_tm, cot_hx)))
            dpsi_dchi = tm2_mul(tm2_mul(C_psi_tm, dphi_dchi), tm2_mul(inv_sq, tm2_inv(tm2_add(one_tm, u_tm))))

            u_sq = tm2_sq(u_tm)
            inv_1p3u2 = tm2_inv(tm2_add(one_tm, tm2_scale_int(u_sq, 3)), min_lo=ONE)
            fac_A = tm2_add(one_tm, tm2_scale_int(tm2_sq(inv_1p3u2), 7))
            phi_val = tm2_mul(tm2_mul(u_sq, tm2_sub(one_tm, u_sq)), fac_A)
            phi_dt = tm2_mul(phi_val, dt_dchi)

            T_cell, T_cur = tm2_antideriv_s3(T_cur, dt_dchi, hc, hcc, hcr)
            Psi_fwd, Psi_cur = tm2_antideriv_s3(Psi_cur, dpsi_dchi, hc, hcc, hcr)
            raw.append([hc, hcc, hcr, phi_dt, phi_val, T_cell, Psi_fwd, dpsi_dchi])

        Psi_right = Dpsi_half_tm
        for m in range(len(raw) - 1, -1, -1):
            hc, hcc, hcr = raw[m][0], raw[m][1], raw[m][2]
            dpsi_dchi = raw[m][7]
            Psi_bwd, Psi_right = tm2_antideriv_s3_bwd(Psi_right, dpsi_dchi, hc, hcc, hcr)
            if Psi_bwd[10] < raw[m][6][10]:
                raw[m][6] = Psi_bwd

        T_half_tm = T_cur
        T_r_tm = tm2_scale_int(T_half_tm, 2)
        inv_T_half = tm2_inv(T_half_tm)

        P_num = tm2_const_int(0)
        for (_, hcc, hcr, phi_dt, phi_val, _, _, _) in raw:
            P_num = tm2_add(P_num, tm2_integrate_s3_fast(tm2_mul(phi_val, phi_dt), hcc, hcr))
        P_phi_tm = tm2_mul(P_num, inv_T_half)

        tau_cells = [tm2_mul(r[5], inv_T_half) for r in raw]
        two_psi_cells = [tm2_scale_int(r[6], 2) for r in raw]

        pi_tm = tm2_const_iv(PI)
        Omega_r_tm = tm2_mul(pi_tm, inv_T_half)
        mu_tm = tm2_mul(a_tm, L_tm)
        two_mu_tm = tm2_scale_int(mu_tm, 2)
        two_Dpsi = tm2_scale_int(Dpsi_half_tm, 2)

        def cc_k0(n):
            slope = tm2_scale_int(pi_tm, n)
            acc = tm2_const_int(0)
            for idx, (_, hcc, hcr, phi_dt, _, _, _, _) in enumerate(raw):
                ph = tm2_mul(slope, tau_cells[idx])
                acc = tm2_add(acc, tm2_integrate_s3_fast(tm2_mul(phi_dt, tm2_cos(ph)), hcc, hcr))
            return tm2_mul(acc, inv_T_half)

        def cc_k2(n):
            slope = tm2_add(tm2_scale_int(pi_tm, n), two_Dpsi)
            acc = tm2_const_int(0)
            for idx, (_, hcc, hcr, phi_dt, _, _, _, _) in enumerate(raw):
                ph = tm2_sub(tm2_mul(slope, tau_cells[idx]), two_psi_cells[idx])
                acc = tm2_add(acc, tm2_integrate_s3_fast(tm2_mul(phi_dt, tm2_cos(ph)), hcc, hcr))
            return tm2_mul(acc, inv_T_half)

        S0_tm = tm2_const_int(0)
        for n in range(1, n_k0_max + 1):
            c = cc_k0(n)
            w = tm2_scale_int(Omega_r_tm, n)
            f1, _ = tm2_f1_f2(w, lam_iv)
            S0_tm = tm2_add(S0_tm, tm2_scale_rat(tm2_mul(f1, tm2_sq(c)), 1, 2))

        S2_tm = tm2_const_int(0)
        kept = tm2_const_int(0)
        for n in range(-2, n_pos_max + 1):
            c = cc_k2(n)
            c2 = tm2_sq(c)
            kept = tm2_add(kept, c2)
            w = tm2_mul(tm2_add(tm2_scale_int(pi_tm, n), two_Dpsi), inv_T_half)
            f1, f2 = tm2_f1_f2(w, lam_iv)
            mult = tm2_add(f1, tm2_mul(two_mu_tm, f2))
            S2_tm = tm2_add(S2_tm, tm2_mul(mult, c2))

        W3_lo = tm2_bounds(tm2_mul(tm2_sub(tm2_scale_int(pi_tm, 3), two_Dpsi), inv_T_half))[0]
        mu_hi = tm2_bounds(mu_tm)[1]
        glob_hi = iv_div((mu_hi, mu_hi), lam_iv)[1]
        if W3_lo > 0:
            b3 = iv_sub(iv_div((mu_hi << 1, mu_hi << 1), (W3_lo, W3_lo)), (ONE, ONE))[1]
            neg_mult_hi = b3 if b3 > 0 else 0
            if glob_hi < neg_mult_hi:
                neg_mult_hi = glob_hi
        else:
            neg_mult_hi = glob_hi

        if neg_mult_hi > 0:
            S2_lb_tm = tm2_sub(S2_tm, tm2_mul(tm2_const_int(neg_mult_hi), tm2_sub(P_phi_tm, kept)))
        else:
            S2_lb_tm = S2_tm

        G_lb_tm = tm2_mul(tm2_mul(T_r_tm, J_xu_tm), tm2_add(S0_tm, tm2_scale_rat(S2_lb_tm, 3, 4)))

        q_lo_pos = Q_lo if Q_lo > 0 else 0
        one_iv = (ONE, ONE)
        q_iv = (q_lo_pos, Q_hi)
        poly_iv = iv_add(iv_scale_rat(a_iv, 3, 1),
                         iv_mul(iv_scale_rat(iv_sub(one_iv, a_iv), 16, 1), iv_sq(q_iv)))
        if poly_iv[0] < 0:
            poly_iv = (0, poly_iv[1])
        fp_iv = iv_mul(iv_sqrt(q_iv), poly_iv)
        G_pw = tm2_bounds(G_lb_tm)
        prod_iv = iv_mul(fp_iv, G_pw)

        if Q_lo > 0 and Q_hi <= (Q_lo << 3):
            poly_Q = tm2_add(tm2_scale_int(a_tm, 3), tm2_mul(tm2_scale_int(tm2_sub(one_tm, a_tm), 16), tm2_sq(Q_tm)))
            fp_tm = tm2_mul(tm2_sqrt(Q_tm), poly_Q)
            tot = tm2_mul(fp_tm, G_lb_tm)
            lo_a, hi_a, c_a, _ = tm2_avg_2d(tot)
            lo_use = lo_a if lo_a > prod_iv[0] else prod_iv[0]
            hi_use = hi_a if hi_a < prod_iv[1] else prod_iv[1]
            if lo_use > hi_use:
                raise ArithmeticError(f"Inconsistent TM2 enclosures: {lo_use} > {hi_use}")
            return (lo_use, hi_use, c_a,
                    abs(tot[1]) + (abs(tot[4]) << 2),
                    abs(tot[2]) + (abs(tot[6]) << 2),
                    (hi_use - lo_use) >> 1, 'tm2')
        else:
            mid_fp = (fp_iv[0] + fp_iv[1]) >> 1
            c_est = (mid_fp * G_lb_tm[0]) >> P
            return (prod_iv[0], prod_iv[1], c_est, abs(G_lb_tm[1]), abs(G_lb_tm[2]),
                    (prod_iv[1] - prod_iv[0]) >> 1, 'tmQ')
    except (ZeroDivisionError, ValueError):
        return None


def certify_target(target_id, a_frac, lam_frac, eps_frac, x_min_frac, u_core_frac, u_star_frac,
                   target_rq_lo, max_boxes, max_mult, n_pos_max, n_k0_max,
                   grids_chi_by_mult, grids_phi_by_mult, norm2_frac, norm2_iv, scale_iv):
    t0 = time.perf_counter()
    delta_frac = x_min_frac * x_min_frac
    a_iv = iv_from_frac(a_frac)
    lam_iv = iv_from_frac(lam_frac)

    tail_hi, tail_info = compute_outer_tails(
        a_frac, lam_frac, eps_frac, delta_frac, u_core_frac, u_star_frac, norm2_iv
    )

    x_init = [x_min_frac, Fraction(1, 50), Fraction(1, 25), Fraction(7, 100), Fraction(11, 100),
              Fraction(17, 100), Fraction(25, 100), Fraction(35, 100), Fraction(48, 100),
              Fraction(62, 100), Fraction(75, 100), Fraction(1)]
    x_init = sorted(set(v for v in x_init if x_min_frac <= v <= Fraction(1)))
    u2_init = [eps_frac, Fraction(1, 100), Fraction(1, 25), Fraction(1, 10), Fraction(1, 5),
               Fraction(7, 20), Fraction(1, 2), Fraction(13, 20), u_core_frac]
    u2_init = sorted(set(v for v in u2_init if eps_frac <= v <= u_core_frac))

    pruned_area = Fraction(0)

    def eval_rect(xa, xb, u2a, u2b, mult=1):
        nonlocal pruned_area
        u1a_f = Fraction(1) - xb * xb
        u1b_f = Fraction(1) - xa * xa
        rect_area = (xb - xa) * (u2b - u2a)
        if u1b_f <= u2a:
            pruned_area += rect_area
            return None
        x_iv = (iv_from_frac(xa)[0], iv_from_frac(xb)[1])
        u2_iv = (iv_from_frac(u2a)[0], iv_from_frac(u2b)[1])
        u1_iv = (iv_from_frac(u1a_f)[0], iv_from_frac(u1b_f)[1])
        u1_eff_iv = (u1_iv[0] if u1_iv[0] > u2_iv[0] else u2_iv[0], u1_iv[1])
        Q_iv = box_Q_iv(u1_eff_iv, u2_iv, a_iv)
        if Q_iv[1] <= 0:
            pruned_area += rect_area
            return None

        area_xu_iv = iv_from_frac(rect_area)
        area_u12_iv = iv_from_frac((u1b_f - u1a_f) * (u2b - u2a))
        bdy_u_iv = eval_boundary_floor(u1_eff_iv, u2_iv, a_iv, lam_iv)
        bdy_contrib = iv_mul(scale_iv, iv_mul(bdy_u_iv, area_u12_iv))

        if u1a_f > u2b:
            res = eval_box_tm2(x_iv, u2_iv, a_iv, lam_iv,
                               grids_chi_by_mult, grids_phi_by_mult,
                               mult=mult, n_pos_max=n_pos_max, n_k0_max=n_k0_max)
            if res is not None:
                lo_t, hi_t, c_t, s1_t, s2_t, r_t, mode = res
                if mode == 'empty':
                    pruned_area += rect_area
                    return None
                c_raw = iv_mul(scale_iv, iv_mul((lo_t, hi_t), area_xu_iv))
                # The certification proof uses only lo_use (a valid lower bound on
                # the physical integral from whichever of c_raw[0] or bdy_contrib[0]
                # is tighter). hi_use is kept strictly as the diagnostic upper bound
                # of that same selected method (no clamp needed; c_raw[1] bounds the
                # lower-bound Taylor surrogate rather than the physical integral).
                if c_raw[0] >= bdy_contrib[0]:
                    lo_use = c_raw[0]
                    hi_use = c_raw[1]
                else:
                    lo_use = bdy_contrib[0]
                    hi_use = bdy_contrib[1]
                if lo_use > hi_use:
                    raise ArithmeticError(f"Selected-method interval inverted: {lo_use} > {hi_use}")
                c_rq = iv_mul(scale_iv, iv_mul((c_t, c_t), area_xu_iv))[0]
                prio = c_rq - lo_use
                if prio <= 0:
                    prio = (hi_use - lo_use) >> 1
                return (prio, lo_use, hi_use, mode, mult, c_t, s1_t, s2_t, r_t)

        prio = (-bdy_contrib[0] if bdy_contrib[0] < 0 else 0) + (bdy_contrib[1] >> 5)
        return (prio, bdy_contrib[0], bdy_contrib[1], 'bdy', mult, 0, 0, 0, 0)

    heap = []
    tot_lo = 0
    tot_hi = 0
    eval_count = 0
    for i in range(len(x_init) - 1):
        for j in range(len(u2_init) - 1):
            ev = eval_rect(x_init[i], x_init[i + 1], u2_init[j], u2_init[j + 1], mult=1)
            eval_count += 1
            if ev is None:
                continue
            prio, cl, ch, mode, mult, ct, s1, s2, rt = ev
            tot_lo += cl
            tot_hi += ch
            heapq.heappush(heap, (-prio, x_init[i], x_init[i + 1], u2_init[j], u2_init[j + 1],
                                  cl, ch, mode, mult, ct, s1, s2, rt))

    target_int = iv_from_frac(target_rq_lo)[1]
    n_splits = 0
    n_mult_up = 0
    while heap and len(heap) < max_boxes:
        if (tot_lo - tail_hi) >= target_int:
            break
        neg_p, xa, xb, u2a, u2b, c_lo, c_hi, mode, mult, c_t, s1_t, s2_t, r_t = heapq.heappop(heap)
        tot_lo -= c_lo
        tot_hi -= c_hi

        if mode == 'tm2' and mult < max_mult and abs(c_t) > 0 and ((s1_t + s2_t) << 1) < abs(c_t):
            ev = eval_rect(xa, xb, u2a, u2b, mult=mult + 1)
            eval_count += 1
            n_mult_up += 1
            prio, cl, ch, cmode, cm, ct, s1, s2, rt = ev
            tot_lo += cl
            tot_hi += ch
            heapq.heappush(heap, (-prio, xa, xb, u2a, u2b, cl, ch, cmode, cm, ct, s1, s2, rt))
            continue

        if mode == 'tm2' and (s1_t != 0 or s2_t != 0):
            split_x = (s1_t >= s2_t)
        else:
            split_x = ((xb - xa) * u2a >= (u2b - u2a) * xa)

        if split_x:
            mid = (xa + xb) * Fraction(1, 2)
            children = [(xa, mid, u2a, u2b), (mid, xb, u2a, u2b)]
        else:
            mid = (u2a + u2b) * Fraction(1, 2)
            children = [(xa, xb, u2a, mid), (xa, xb, mid, u2b)]

        for (cxa, cxb, cu2a, cu2b) in children:
            ev = eval_rect(cxa, cxb, cu2a, cu2b, mult=mult)
            eval_count += 1
            if ev is None:
                continue
            prio, cl, ch, cmode, cm, ct, s1, s2, rt = ev
            tot_lo += cl
            tot_hi += ch
            heapq.heappush(heap, (-prio, cxa, cxb, cu2a, cu2b, cl, ch, cmode, cm, ct, s1, s2, rt))
        n_splits += 1

    # Exact Fraction area conservation check over [x_min, 1] x [eps, u_core]
    leaf_area = Fraction(0)
    hist = {'tm2': 0, 'tmQ': 0, 'bdy': 0}
    sub_lo = {'tm2': 0, 'tmQ': 0, 'bdy': 0}
    recomputed_lo = 0
    for item in heap:
        _, xa, xb, u2a, u2b, cl, ch, mode, cm, _, _, _, _ = item
        leaf_area += (xb - xa) * (u2b - u2a)
        hist[mode] = hist.get(mode, 0) + 1
        sub_lo[mode] = sub_lo.get(mode, 0) + cl
        recomputed_lo += cl
    expected_area = (Fraction(1) - x_min_frac) * (u_core_frac - eps_frac)
    if leaf_area + pruned_area != expected_area:
        raise ArithmeticError(
            f"Area conservation mismatch: {leaf_area + pruned_area} != {expected_area}"
        )
    if recomputed_lo != tot_lo:
        raise ArithmeticError(f"Leaf lower-bound sum mismatch: {recomputed_lo} != {tot_lo}")

    rq_lo_net = tot_lo - tail_hi
    if rq_lo_net < target_int:
        raise ArithmeticError(
            f"{target_id}: advertised threshold not attained ({rq_lo_net} < {target_int})"
        )
    certified = (rq_lo_net > ONE)
    if not certified:
        raise ArithmeticError(
            f"Target {target_id} did not certify RQ_lo > 1: {int_to_dec_floor(rq_lo_net)}"
        )
    elapsed_sec = time.perf_counter() - t0

    r_a_sq = Fraction(1, 1) / a_frac
    cert_record = {
        "target_id": target_id,
        "a_exact": f"{a_frac.numerator}/{a_frac.denominator}",
        "r_a_sq_exact": f"{r_a_sq.numerator}/{r_a_sq.denominator}",
        "energy_monotone_margin_16_minus_13a": f"{(16 - 13 * a_frac).numerator}/{(16 - 13 * a_frac).denominator}",
        "lambda_0_exact": f"{lam_frac.numerator}/{lam_frac.denominator}",
        "domain_params": {
            "eps_exact": f"{eps_frac.numerator}/{eps_frac.denominator}",
            "x_min_exact": f"{x_min_frac.numerator}/{x_min_frac.denominator}",
            "delta_exact": f"{delta_frac.numerator}/{delta_frac.denominator}",
            "u_core_exact": f"{u_core_frac.numerator}/{u_core_frac.denominator}",
            "u_star_exact": f"{u_star_frac.numerator}/{u_star_frac.denominator}",
        },
        "spectral_truncation": {
            "k0_harmonics_kept": list(range(1, n_k0_max + 1)),
            "k2_harmonics_kept": list(range(-2, n_pos_max + 1)),
            "k2_negative_tail_method": "exact_parseval_plus_lambda_free_W3_bound",
        },
        "bisection_stats": {
            "leaf_count": len(heap),
            "leaves_by_mode": hist,
            "total_evals": eval_count,
            "splits": n_splits,
            "mult_upgrades": n_mult_up,
            "max_mult": max_mult,
            "area_conservation_exact": True,
            "leaf_area_exact": f"{leaf_area.numerator}/{leaf_area.denominator}",
            "pruned_area_exact": f"{pruned_area.numerator}/{pruned_area.denominator}",
        },
        "outer_tail_proofs": {
            "D_core_S2_nonneg_verified": True,
            "D_core_margin_2pi_m_dpsi_m_aLTr_lo": int_to_dec_floor(tail_info['core_gap_lo_minus_prod_hi'], 9),
            "D_rad_hi_S2_nonneg_verified": True,
            "D_rad_hi_margin_2pi_m_dpsi_m_aLTr_lo": int_to_dec_floor(tail_info['rad_hi_gap_lo_minus_prod_hi'], 9),
            "D_rad_lo_neg_tail_hi_exact": tail_info['rad_lo_exact_frac'],
            "D_rad_lo_neg_tail_hi": int_to_dec_ceil(tail_info['rad_lo_hi'], 9),
            "D_weak_neg_tail_hi": int_to_dec_ceil(tail_info['weak_hi'], 9),
            "total_outer_tail_hi": int_to_dec_ceil(tail_hi, 9),
            "total_outer_tail_hi_scaled": tail_hi,
        },
        "rayleigh_bounds": {
            "interior_lb_scaled": tot_lo,
            "interior_lb_dec": int_to_dec_floor(tot_lo, 9),
            "bdy_subsum_lb_dec": int_to_dec_floor(sub_lo['bdy'], 9),
            "tmQ_subsum_lb_dec": int_to_dec_floor(sub_lo['tmQ'], 9),
            "net_rq_lo_scaled": rq_lo_net,
            "net_rq_lo_dec": int_to_dec_floor(rq_lo_net, 9),
            "margin_above_one_scaled": rq_lo_net - ONE,
            "margin_above_one_dec": int_to_dec_floor(rq_lo_net - ONE, 9),
            "certified_gt_one": certified,
        },
    }
    return cert_record, elapsed_sec


def main():
    t_start = time.perf_counter()
    norm2_frac = exact_norm2_trial_A()
    norm2_iv = iv_from_frac(norm2_frac)
    pref_iv = iv_div(iv_scale_rat(SQRT2, 3, 1), iv_scale_rat(iv_sq(PI), 2, 1))
    scale_iv = iv_div(pref_iv, norm2_iv)

    # Precompute orbit-angle grids once (max_mult = 2 across all targets)
    grids_chi_by_mult = {}
    grids_phi_by_mult = {}
    for mult in (1, 2):
        grids_chi_by_mult[mult] = [
            build_grid_tm2(make_scaled_nodes(make_graded_chi_nodes(lvl), mult))
            for lvl in (0, 1, 2, 3)
        ]
        grids_phi_by_mult[mult] = [
            build_grid_tm2([Fraction(1) - z for z in reversed(make_scaled_nodes(make_graded_chi_nodes(lvl), mult))])
            for lvl in (0, 1, 2, 3)
        ]

    specs = [
        ("OM_Plummer_ra2_5over6_lam_0p005", Fraction(6, 5), Fraction(1, 200),
         Fraction(1, 1000), Fraction(1, 100), Fraction(17, 20), Fraction(2, 25),
         Fraction(105, 100), 2500, 2, 3, 1),
        ("OM_Plummer_ra2_5over6_lam_0p010", Fraction(6, 5), Fraction(1, 100),
         Fraction(1, 500), Fraction(1, 80), Fraction(17, 20), Fraction(1, 10),
         Fraction(102, 100), 3000, 2, 3, 1),
        ("OM_Plummer_ra_1p00_lam_0p001", Fraction(1, 1), Fraction(1, 1000),
         Fraction(1, 4000), Fraction(1, 300), Fraction(17, 20), Fraction(1, 25),
         Fraction(1002, 1000), 6500, 2, 4, 2),
    ]

    certs = []
    timings = {}
    for sp in specs:
        tid = sp[0]
        print(f"[Seat-5 W4 Zero-Float Certifier] Running {tid} ...", flush=True)
        rec, dt = certify_target(*sp, grids_chi_by_mult, grids_phi_by_mult, norm2_frac, norm2_iv, scale_iv)
        certs.append(rec)
        timings[tid] = dt
        print(f"  -> CERTIFIED {tid}: RQ_lo = {rec['rayleigh_bounds']['net_rq_lo_dec']} > 1 "
              f"(net_int={rec['rayleigh_bounds']['net_rq_lo_scaled']}, "
              f"leaves={rec['bisection_stats']['leaf_count']}, "
              f"outer_tail<={rec['outer_tail_proofs']['total_outer_tail_hi']}, "
              f"time={dt:.2f}s)", flush=True)

    # Negative controls:
    # (1) High-lambda stability bound at a = 6/5, lam_0 = 2 (global Parseval RQ_hi < 1)
    # (2) Isotropic Plummer (a = 0) Antonov stability bound for all lam > 0 (global RQ_hi < 1)
    neg_ctrl_hi = compute_global_parseval_upper_bound(Fraction(6, 5), Fraction(2, 1), norm2_iv)
    if not (neg_ctrl_hi < ONE):
        raise ArithmeticError(f"High-lambda negative control failed: {int_to_dec_ceil(neg_ctrl_hi)}")
    iso_ctrl_hi = compute_isotropic_antonov_upper_bound(norm2_iv)
    if not (iso_ctrl_hi < ONE):
        raise ArithmeticError(f"Isotropic Antonov negative control failed: {int_to_dec_ceil(iso_ctrl_hi)}")
    neg_ctrl_recs = [
        {
            "control_id": "high_lambda_stability_bound_a_6over5_lam_2",
            "a_exact": "6/5",
            "lambda_0_exact": "2/1",
            "global_parseval_rq_hi_scaled": neg_ctrl_hi,
            "global_parseval_rq_hi_dec": int_to_dec_ceil(neg_ctrl_hi, 9),
            "verified_lt_one": neg_ctrl_hi < ONE,
        },
        {
            "control_id": "isotropic_plummer_antonov_bound_a_0_all_lam",
            "a_exact": "0/1",
            "lambda_0_exact": "all_positive_lambda",
            "global_parseval_rq_hi_scaled": iso_ctrl_hi,
            "global_parseval_rq_hi_dec": int_to_dec_ceil(iso_ctrl_hi, 9),
            "verified_lt_one": iso_ctrl_hi < ONE,
        },
    ]
    print(f"  -> NEGATIVE CONTROL 1 (a=6/5, lam=2): global Parseval RQ_hi = {neg_ctrl_recs[0]['global_parseval_rq_hi_dec']} < 1 PASS", flush=True)
    print(f"  -> NEGATIVE CONTROL 2 (a=0, all lam>0): Antonov global RQ_hi = {neg_ctrl_recs[1]['global_parseval_rq_hi_dec']} < 1 PASS", flush=True)

    # Assemble deterministic payload (no timestamps, runtimes, paths, or host metadata)
    payload = {
        "schema_version": "m1nl_linear_mode_exact_int_cert_w4_v1",
        "seat": "seat-5-cleanroom",
        "front": "Front-3-M1-NL",
        "arithmetic": {
            "implementation": "pure_python_stdlib_zero_float_exact_integer_interval_TM2",
            "fixed_point_scale_bits": P,
            "one_scaled": ONE,
            "pi_enclosure_dec": [int_to_dec_floor(PI[0], 15), int_to_dec_ceil(PI[1], 15)],
        },
        "equilibrium_family": {
            "potential": "Phi_0(r) = -(1 + r^2)^(-1/2)",
            "osipkov_merritt_Q": "Q = -E - (a / 2) L^2, a = 1 / r_a^2",
            "distribution_function": "F(Q) = (3 sqrt(2) / (2 pi^3)) Q_+^(3/2) * (a + (16/7)(1 - a) Q_+^2)",
            "energy_monotone_threshold": "a < 16/13 (r_a > sqrt(13)/4)",
        },
        "trial_potential": {
            "harmonic": "l = 2, m = 0 (Y_{2,0} unit L^2(S^2) normalized)",
            "radial_formula_r": "phi_A(r) = r^2/(1 + r^2)^2 + 7 r^2/(4 + r^2)^2",
            "radial_formula_u": "phi_A(u) = u^2 (1 - u^2) (1 + 7 / (1 + 3 u^2)^2), u = (1 + r^2)^(-1/2)",
            "h1_dot_norm_sq_exact": f"{norm2_frac.numerator}/{norm2_frac.denominator}",
            "h1_dot_norm_sq_dec": [int_to_dec_floor(norm2_iv[0], 12), int_to_dec_ceil(norm2_iv[1], 12)],
        },
        "certificates": certs,
        "negative_controls": neg_ctrl_recs,
        "all_targets_certified_gt_one": all(c["rayleigh_bounds"]["certified_gt_one"] for c in certs),
        "all_negative_controls_verified_lt_one": all(nc["verified_lt_one"] for nc in neg_ctrl_recs),
    }

    out_dir = os.path.dirname(os.path.abspath(__file__))
    payload_path = os.path.join(out_dir, "m1nl_linear_mode_cert_w4_payload.json")
    receipt_path = os.path.join(out_dir, "m1nl_linear_mode_cert_w4_exec_receipt.json")

    payload_text = json.dumps(payload, indent=2, sort_keys=True) + "\n"
    payload_bytes = payload_text.encode("utf-8")
    if b"\r" in payload_bytes:
        raise RuntimeError("CRLF detected in payload")
    if len(payload_bytes) >= 12288:
        raise RuntimeError(f"Payload exceeds 12 KB: {len(payload_bytes)} bytes")

    with open(payload_path, "wb") as f:
        f.write(payload_bytes)

    payload_sha256 = hashlib.sha256(payload_bytes).hexdigest()
    with open(os.path.abspath(__file__), "rb") as sf:
        script_sha256 = hashlib.sha256(sf.read()).hexdigest()

    total_sec = time.perf_counter() - t_start
    receipt = {
        "schema_version": "m1nl_linear_mode_cert_w4_exec_receipt_v1",
        "utc_timestamp": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "python_version": sys.version.split()[0],
        "platform": platform.platform(),
        "thread_env": {
            "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS", ""),
            "MKL_NUM_THREADS": os.environ.get("MKL_NUM_THREADS", ""),
            "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS", ""),
            "NUMEXPR_NUM_THREADS": os.environ.get("NUMEXPR_NUM_THREADS", ""),
        },
        "total_runtime_seconds": round(total_sec, 3),
        "target_runtime_seconds": {k: round(v, 3) for k, v in timings.items()},
        "payload_bytes": len(payload_bytes),
        "payload_sha256": payload_sha256,
        "script_sha256": script_sha256,
    }
    receipt_text = json.dumps(receipt, indent=2, sort_keys=True) + "\n"
    receipt_bytes = receipt_text.encode("utf-8")
    if b"\r" in receipt_bytes:
        raise RuntimeError("CRLF detected in receipt")
    with open(receipt_path, "wb") as f:
        f.write(receipt_bytes)

    print(f"\n[DONE] Wrote W4 payload ({len(payload_bytes)} bytes, sha256={payload_sha256}) "
          f"and receipt in {total_sec:.2f}s.", flush=True)


if __name__ == "__main__":
    main()
