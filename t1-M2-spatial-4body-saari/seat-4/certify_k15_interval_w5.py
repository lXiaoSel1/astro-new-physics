"""
Wave-5 Camera-Ready Standalone Zero-Float-Trust Exact-Integer Outward-Rounded
85-Digit Interval Banach / Krawczyk Contraction Certifier for k=15 Spatial
4-Body Saari Jets (Closes W4-M2, W4-M7, and supports W4-B3).

Key upgrades over Wave-4 (additive; W4 files untouched):
  1. 100% standalone pure Python stdlib (zero numpy/scipy/mpmath/sympy imports,
     zero floating-point operations anywhere in the verifier, zero external
     data file reads — all four exact rational centers are self-contained).
  2. Fixes W4-M2 (Signed Volume Orientation + Raw vs Mass-Normalized Jacobi Det):
     - Certifies signed volume Vol(0) = det[q_2-q_1, q_3-q_1, q_4-q_1] / 6
       = +(2/3) a c (exact signs: W1 +, W2 -, W3 +, W4 +).
     - Explicitly distinguishes and certifies BOTH:
         * raw_edge_det_6Vol_enclosure = det[q_2-q_1, q_3-q_1, q_4-q_1] = 6 Vol(0),
         * mass_normalized_jacobi_det_enclosure = det(X_0) = sqrt((prod m_i)/M) * 6 Vol(0),
       cross-checked directly against det(J_0) = det(sum m_i q_i q_i^T) in Impl B!
  3. Every printed decimal enclosure is strictly outward-rounded (lo floored,
     hi ceiled at 15 significant digits) and verified by exact Fraction
     inequalities (lo_dec <= lo/10^85 <= hi/10^85 <= hi_dec, and lo_dec < hi_dec
     whenever lo < hi).
  4. Fixes W4-M7 & W4-B3 by separating outputs into two LF-normalized UTF-8 JSONs:
     - k15_interval_w5_payload.json (100% deterministic, timing-free, path-free,
       compact < 12 KB, bit-for-bit identical SHA-256 across independent runs)
     - k15_interval_w5_exec_receipt.json (UTC timestamp, runtime, Python version,
       payload_sha256, script_sha256).
"""

from __future__ import annotations
from datetime import datetime, timezone
from fractions import Fraction
import hashlib
import json
import math
import os
import sys
import time

OUT_DIR = os.path.dirname(os.path.abspath(__file__))

DIGITS = 85
SCALE = 10 ** DIGITS
NVAR = 7
NORD = 14
PRINT_SIG = 15


# =============================================================================
# 1. Exact-Integer Outward-Rounded Fixed-Point Interval Arithmetic (Zero Float)
# =============================================================================

class Iv:
    """Closed real interval [lo / SCALE, hi / SCALE] with exact Python ints."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int):
        if lo > hi:
            raise ValueError(f"Empty interval: lo={lo} > hi={hi}")
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n: int) -> "Iv":
        v = n * SCALE
        return Iv(v, v)

    @staticmethod
    def from_frac(num: int, den: int) -> "Iv":
        if den <= 0:
            if den == 0:
                raise ZeroDivisionError("Zero denominator")
            num, den = -num, -den
        p = num * SCALE
        return Iv(p // den, -((-p) // den))

    @staticmethod
    def from_decimal_str(s: str) -> "Iv":
        s = s.strip().replace("\u2212", "-")
        f = Fraction(s)
        return Iv.from_frac(f.numerator, f.denominator)

    def __add__(self, other: "Iv") -> "Iv":
        return Iv(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other: "Iv") -> "Iv":
        return Iv(self.lo - other.hi, self.hi - other.lo)

    def __neg__(self) -> "Iv":
        return Iv(-self.hi, -self.lo)

    def __mul__(self, other: "Iv") -> "Iv":
        a, b = self.lo, self.hi
        c, d = other.lo, other.hi
        p1, p2, p3, p4 = a * c, a * d, b * c, b * d
        mn = p1 if p1 < p2 else p2
        if p3 < mn:
            mn = p3
        if p4 < mn:
            mn = p4
        mx = p1 if p1 > p2 else p2
        if p3 > mx:
            mx = p3
        if p4 > mx:
            mx = p4
        return Iv(mn // SCALE, -((-mx) // SCALE))

    def sqr(self) -> "Iv":
        a, b = self.lo, self.hi
        if a >= 0:
            return Iv((a * a) // SCALE, -((-(b * b)) // SCALE))
        if b <= 0:
            return Iv((b * b) // SCALE, -((-(a * a)) // SCALE))
        m = -a if -a > b else b
        return Iv(0, -((-(m * m)) // SCALE))

    def mul_int(self, k: int) -> "Iv":
        if k >= 0:
            return Iv(self.lo * k, self.hi * k)
        return Iv(self.hi * k, self.lo * k)

    def div_int(self, k: int) -> "Iv":
        if k == 0:
            raise ZeroDivisionError("div_int by 0")
        if k > 0:
            return Iv(self.lo // k, -((-self.hi) // k))
        k = -k
        return Iv((-self.hi) // k, -((self.lo) // k))

    def inv(self) -> "Iv":
        a, b = self.lo, self.hi
        if a > 0:
            num = SCALE * SCALE
            return Iv(num // b, -((-num) // a))
        if b < 0:
            num = SCALE * SCALE
            return Iv(-((-num) // (-a)), -(num // (-b)))
        raise ZeroDivisionError("Interval reciprocal encloses zero")

    def __truediv__(self, other: "Iv") -> "Iv":
        a, b = self.lo, self.hi
        c, d = other.lo, other.hi
        if c > 0:
            aS, bS = a * SCALE, b * SCALE
            return Iv(
                min(aS // c, aS // d, bS // c, bS // d),
                max(-((-aS) // c), -((-aS) // d), -((-bS) // c), -((-bS) // d)),
            )
        if d < 0:
            return Iv(-b, -a) / Iv(-d, -c)
        raise ZeroDivisionError("Interval division encloses zero")

    def sqrt(self) -> "Iv":
        a, b = self.lo, self.hi
        if a <= 0:
            raise ValueError(f"Interval sqrt requires strictly positive interval, got lo={a}")
        aS, bS = a * SCALE, b * SCALE
        lo = math.isqrt(aS)
        r = math.isqrt(bS)
        hi = r if r * r == bS else r + 1
        return Iv(lo, hi)

    def abs_ub_int(self) -> int:
        al = -self.lo if self.lo < 0 else self.lo
        ah = -self.hi if self.hi < 0 else self.hi
        return al if al > ah else ah

    def mid_int(self) -> int:
        return (self.lo + self.hi) // 2

    def contains_zero(self) -> bool:
        return self.lo <= 0 <= self.hi

    def intersects(self, other: "Iv") -> bool:
        return self.lo <= other.hi and other.lo <= self.hi

    def hull(self, other: "Iv") -> "Iv":
        return Iv(min(self.lo, other.lo), max(self.hi, other.hi))


ZERO_IV = Iv(0, 0)
ONE_IV = Iv(SCALE, SCALE)


def iv_int_to_sci_str(val_int: int, sig: int, round_dir: str) -> str:
    """Strictly outward-rounded decimal formatting of val_int / 10^85 (pure int)."""
    if val_int == 0:
        return "0"
    neg = val_int < 0
    mag = -val_int if neg else val_int
    s = str(mag)
    exp = len(s) - 1 - DIGITS
    if len(s) <= sig:
        mant_digits = s.ljust(sig, "0")
    else:
        head = int(s[:sig])
        rem_nonzero = any(ch != "0" for ch in s[sig:])
        if round_dir == "up":
            if (not neg) and rem_nonzero:
                head += 1
        elif round_dir == "down":
            if neg and rem_nonzero:
                head += 1
        else:
            raise ValueError(f"round_dir must be 'down' or 'up', got {round_dir}")
        if head == 10 ** sig:
            head //= 10
            exp += 1
        mant_digits = str(head).zfill(sig)
    sign = "-" if neg else ""
    out = f"{sign}{mant_digits[0]}.{mant_digits[1:]}e{exp:+d}"
    # Exact Fraction verification of outward direction!
    f_out = Fraction(out)
    if round_dir == "down":
        assert f_out * SCALE <= val_int, f"Lower bound violated: {out} > {val_int}/10^{DIGITS}"
    else:
        assert f_out * SCALE >= val_int, f"Upper bound violated: {out} < {val_int}/10^{DIGITS}"
    return out


def iv_to_outer_str(iv: Iv, sig: int = PRINT_SIG) -> list[str]:
    """Strictly outward-rounded decimal enclosure [lo_down, hi_up], verified by exact Fraction."""
    lo_s = iv_int_to_sci_str(iv.lo, sig=sig, round_dir="down")
    hi_s = iv_int_to_sci_str(iv.hi, sig=sig, round_dir="up")
    if iv.lo < iv.hi:
        assert Fraction(lo_s) < Fraction(hi_s), f"Positive-width interval collapsed: [{lo_s}, {hi_s}]"
    return [lo_s, hi_s]


# =============================================================================
# 2. First-Order Interval Automatic Differentiation (7 Variables)
# =============================================================================

ZERO_G = (ZERO_IV,) * NVAR


class AD:
    __slots__ = ("v", "g")

    def __init__(self, v: Iv, g: tuple[Iv, ...]):
        self.v = v
        self.g = g

    @staticmethod
    def const(v: Iv) -> "AD":
        return AD(v, ZERO_G)

    @staticmethod
    def var(v: Iv, idx: int) -> "AD":
        g = [ZERO_IV] * NVAR
        g[idx] = ONE_IV
        return AD(v, tuple(g))

    def __add__(self, o: "AD") -> "AD":
        g1, g2 = self.g, o.g
        return AD(self.v + o.v, tuple(g1[i] + g2[i] for i in range(NVAR)))

    def __sub__(self, o: "AD") -> "AD":
        g1, g2 = self.g, o.g
        return AD(self.v - o.v, tuple(g1[i] - g2[i] for i in range(NVAR)))

    def __neg__(self) -> "AD":
        return AD(-self.v, tuple(-x for x in self.g))

    def __mul__(self, o: "AD") -> "AD":
        v1, v2 = self.v, o.v
        g1, g2 = self.g, o.g
        return AD(v1 * v2, tuple(v1 * g2[i] + v2 * g1[i] for i in range(NVAR)))

    def sqr(self) -> "AD":
        v1 = self.v
        two_v = v1.mul_int(2)
        return AD(v1.sqr(), tuple(two_v * gi for gi in self.g))

    def mul_int(self, k: int) -> "AD":
        return AD(self.v.mul_int(k), tuple(gi.mul_int(k) for gi in self.g))

    def div_int(self, k: int) -> "AD":
        return AD(self.v.div_int(k), tuple(gi.div_int(k) for gi in self.g))

    def __truediv__(self, o: "AD") -> "AD":
        q = self.v / o.v
        inv_v2 = o.v.inv()
        g1, g2 = self.g, o.g
        return AD(q, tuple((g1[i] - q * g2[i]) * inv_v2 for i in range(NVAR)))

    def pow_neg_half(self) -> "AD":
        rt = self.v.sqrt()
        h = rt.inv()
        fac = -(h / self.v).div_int(2)
        return AD(h, tuple(fac * gi for gi in self.g))

    def pow_neg_three_halves(self) -> "AD":
        rt = self.v.sqrt()
        h = (self.v * rt).inv()
        fac = -(h / self.v).mul_int(3).div_int(2)
        return AD(h, tuple(fac * gi for gi in self.g))


ZERO_AD = AD.const(ZERO_IV)
ONE_AD = AD.const(ONE_IV)


def ad_dot3(u: list[AD], v: list[AD]) -> AD:
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]


def ad_norm2_3(u: list[AD]) -> AD:
    return u[0].sqr() + u[1].sqr() + u[2].sqr()


def ad_series_s_step(d_ser: list[list[AD]], n: int) -> AD:
    acc = ZERO_AD
    for l in range((n + 1) // 2):
        acc = acc + ad_dot3(d_ser[l], d_ser[n - l])
    acc = acc.mul_int(2)
    if n % 2 == 0:
        acc = acc + ad_norm2_3(d_ser[n // 2])
    return acc


def ad_pow_series_step(s_ser: list[AD], h_ser: list[AD], n: int, j_exp: int, inv_s0: AD) -> AD:
    acc = ZERO_AD
    jm2 = j_exp - 2
    two_n = 2 * n
    for l in range(1, n + 1):
        acc = acc + (s_ser[l] * h_ser[n - l]).mul_int(two_n + jm2 * l)
    return -(acc * inv_s0).div_int(2 * n)


def det3_iv(r0: list[Iv], r1: list[Iv], r2: list[Iv]) -> Iv:
    return (
        r0[0] * (r1[1] * r2[2] - r1[2] * r2[1])
        - r0[1] * (r1[0] * r2[2] - r1[2] * r2[0])
        + r0[2] * (r1[0] * r2[1] - r1[1] * r2[0])
    )


# =============================================================================
# 3. Implementation A: Reduced 9D Pair-Vector Recurrence (R, A, B) with Parity
# =============================================================================

def eval_impl_A(X_iv: list[Iv], k_mass: int, need_grad: bool = True) -> dict:
    def mk(iv: Iv, idx: int) -> AD:
        return AD.var(iv, idx) if need_grad else AD.const(iv)

    a, b, c, d, e, f, g = [mk(X_iv[i], i) for i in range(NVAR)]

    R = [[ZERO_AD, ZERO_AD, ZERO_AD] for _ in range(NORD + 1)]
    A = [[ZERO_AD, ZERO_AD, ZERO_AD] for _ in range(NORD + 1)]
    B = [[ZERO_AD, ZERO_AD, ZERO_AD] for _ in range(NORD + 1)]
    R[0] = [ONE_AD, ZERO_AD, ZERO_AD]
    A[0] = [ZERO_AD, a, ZERO_AD]
    B[0] = [ZERO_AD, b, c]
    R[1] = [ZERO_AD, e, f]
    A[1] = [d, ZERO_AD, ZERO_AD]
    B[1] = [g, ZERO_AD, ZERO_AD]

    d12 = [[ZERO_AD] * 3 for _ in range(NORD + 1)]
    d34 = [[ZERO_AD] * 3 for _ in range(NORD + 1)]
    P = [[ZERO_AD] * 3 for _ in range(NORD + 1)]
    Q = [[ZERO_AD] * 3 for _ in range(NORD + 1)]

    s12, s34, sP, sQ = [ZERO_AD] * (NORD + 1), [ZERO_AD] * (NORD + 1), [ZERO_AD] * (NORD + 1), [ZERO_AD] * (NORD + 1)
    phi12, phi34, phiP, phiQ = [ZERO_AD] * (NORD + 1), [ZERO_AD] * (NORD + 1), [ZERO_AD] * (NORD + 1), [ZERO_AD] * (NORD + 1)
    inv12, inv34, invP, invQ = [ZERO_AD] * (NORD + 1), [ZERO_AD] * (NORD + 1), [ZERO_AD] * (NORD + 1), [ZERO_AD] * (NORD + 1)

    def set_vecs(n: int):
        for j in range(3):
            d12[n][j] = A[n][j].mul_int(2)
            d34[n][j] = B[n][j].mul_int(2)
            P[n][j] = R[n][j] + A[n][j] - B[n][j]
            Q[n][j] = R[n][j] + A[n][j] + B[n][j]

    set_vecs(0)
    s12[0], s34[0], sP[0], sQ[0] = ad_norm2_3(d12[0]), ad_norm2_3(d34[0]), ad_norm2_3(P[0]), ad_norm2_3(Q[0])
    inv_s12_0, inv_s34_0, inv_sP_0, inv_sQ_0 = ONE_AD / s12[0], ONE_AD / s34[0], ONE_AD / sP[0], ONE_AD / sQ[0]
    phi12[0], phi34[0], phiP[0], phiQ[0] = (
        s12[0].pow_neg_three_halves(),
        s34[0].pow_neg_three_halves(),
        sP[0].pow_neg_three_halves(),
        sQ[0].pow_neg_three_halves(),
    )
    inv12[0], inv34[0], invP[0], invQ[0] = (
        s12[0].pow_neg_half(),
        s34[0].pow_neg_half(),
        sP[0].pow_neg_half(),
        sQ[0].pow_neg_half(),
    )

    S_ref = (1, -1, -1)
    for n in range(NORD + 1):
        if n >= 1:
            set_vecs(n)
            s12[n] = ad_series_s_step(d12, n)
            s34[n] = ad_series_s_step(d34, n)
            sP[n] = ad_series_s_step(P, n)
            sQ[n] = ad_series_s_step(Q, n)

            inv12[n] = ad_pow_series_step(s12, inv12, n, 1, inv_s12_0)
            inv34[n] = ad_pow_series_step(s34, inv34, n, 1, inv_s34_0)
            invP[n] = ad_pow_series_step(sP, invP, n, 1, inv_sP_0)
            invQ[n] = ad_pow_series_step(sQ, invQ, n, 1, inv_sQ_0)

            if n <= NORD - 2:
                phi12[n] = ad_pow_series_step(s12, phi12, n, 3, inv_s12_0)
                phi34[n] = ad_pow_series_step(s34, phi34, n, 3, inv_s34_0)
                phiP[n] = ad_pow_series_step(sP, phiP, n, 3, inv_sP_0)
                phiQ[n] = ad_pow_series_step(sQ, phiQ, n, 3, inv_sQ_0)

        if n <= NORD - 2:
            W12, W34, WP, WQ = [ZERO_AD] * 3, [ZERO_AD] * 3, [ZERO_AD] * 3, [ZERO_AD] * 3
            for l in range(n + 1):
                p12, p34, pP, pQ = phi12[n - l], phi34[n - l], phiP[n - l], phiQ[n - l]
                for j in range(3):
                    W12[j] = W12[j] + A[l][j] * p12
                    W34[j] = W34[j] + B[l][j] * p34
                    WP[j] = WP[j] + P[l][j] * pP
                    WQ[j] = WQ[j] + Q[l][j] * pQ

            sgn_n = 1 if (n % 2 == 0) else -1
            denom = (n + 1) * (n + 2)
            for j in range(3):
                par = sgn_n * S_ref[j]
                if par == 1:
                    acc_R = -(WP[j] + WQ[j]).mul_int(k_mass + 1)
                    acc_A = -W12[j].mul_int(2)
                    acc_B = -W34[j].mul_int(2 * k_mass)
                else:
                    acc_R = ZERO_AD
                    acc_A = -W12[j].mul_int(2) - (WP[j] + WQ[j]).mul_int(k_mass)
                    acc_B = -W34[j].mul_int(2 * k_mass) + (WP[j] - WQ[j])
                R[n + 2][j] = acc_R.div_int(denom)
                A[n + 2][j] = acc_A.div_int(denom)
                B[n + 2][j] = acc_B.div_int(denom)

    k2 = k_mass * k_mass
    U_even = {
        n: inv12[n] + inv34[n].mul_int(k2) + (invP[n] + invQ[n]).mul_int(2 * k_mass)
        for n in range(0, NORD + 1, 2)
    }
    twoT = (e.sqr() + f.sqr()).mul_int(2 * k_mass).div_int(1 + k_mass) + d.sqr().mul_int(2) + g.sqr().mul_int(2 * k_mass)
    F_ad = [twoT - U_even[0], U_even[2], U_even[4], U_even[6], U_even[8], U_even[10], U_even[12]]

    # Signed edge determinant 6 Vol(0) = det[q_2 - q_1, q_3 - q_1, q_4 - q_1] = +4 a c
    # => Vol(0) = +(2/3) a c
    raw_edge_det_iv = (a.v * c.v).mul_int(4)
    vol0_iv = raw_edge_det_iv.div_int(6)

    # Mass-normalized Jacobi determinant det(X_0) = sqrt((prod m_i) / M) * 6 Vol(0)
    # For masses (1, 1, k, k): prod m_i = k^2, M = 2(1+k), factor = sqrt(k^2 / (2(1+k))).
    jac_factor = Iv.from_frac(k_mass * k_mass, 2 * (1 + k_mass)).sqrt()
    detX0_iv = jac_factor * raw_edge_det_iv

    # Angular momentum L = (0, -(2k/(1+k)) f + 2k c g, (2k/(1+k)) e - 2 a d - 2k b g)
    Lx_iv = ZERO_IV
    Ly_iv = -f.v.mul_int(2 * k_mass).div_int(1 + k_mass) + (c.v * g.v).mul_int(2 * k_mass)
    Lz_iv = e.v.mul_int(2 * k_mass).div_int(1 + k_mass) - (a.v * d.v).mul_int(2) - (b.v * g.v).mul_int(2 * k_mass)
    Lnorm_iv = (Lx_iv.sqr() + Ly_iv.sqr() + Lz_iv.sqr()).sqrt()

    min_s0_lo = min(s12[0].v.lo, s34[0].v.lo, sP[0].v.lo, sQ[0].v.lo)

    return {
        "F_ad": F_ad,
        "U14_iv": U_even[14].v,
        "Vol0_iv": vol0_iv,
        "raw_edge_det_iv": raw_edge_det_iv,
        "detX0_iv": detX0_iv,
        "L_iv": [Lx_iv, Ly_iv, Lz_iv],
        "Lnorm_iv": Lnorm_iv,
        "min_s0_lo": min_s0_lo,
    }


# =============================================================================
# 4. Implementation B: Unreduced Full 12D Cartesian Recurrence (NO Symmetry!)
# =============================================================================

PAIRS6 = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))


def eval_impl_B(X_iv: list[Iv], k_mass: int, need_grad: bool = True) -> dict:
    def mk(iv: Iv, idx: int) -> AD:
        return AD.var(iv, idx) if need_grad else AD.const(iv)

    a, b, c, d, e, f, g = [mk(X_iv[i], i) for i in range(NVAR)]
    masses = (1, 1, k_mass, k_mass)
    kp1 = 1 + k_mass

    q = [[[ZERO_AD] * 3 for _ in range(4)] for _ in range(NORD + 3)]
    c_pos_a = ONE_AD.mul_int(k_mass).div_int(kp1)
    c_pos_b = -ONE_AD.div_int(kp1)
    q[0][0] = [c_pos_a, a, ZERO_AD]
    q[0][1] = [c_pos_a, -a, ZERO_AD]
    q[0][2] = [c_pos_b, b, c]
    q[0][3] = [c_pos_b, -b, -c]

    e_a, f_a = e.mul_int(k_mass).div_int(kp1), f.mul_int(k_mass).div_int(kp1)
    e_b, f_b = -e.div_int(kp1), -f.div_int(kp1)
    q[1][0] = [d, e_a, f_a]
    q[1][1] = [-d, e_a, f_a]
    q[1][2] = [g, e_b, f_b]
    q[1][3] = [-g, e_b, f_b]

    d_ser = [[[ZERO_AD] * 3 for _ in range(NORD + 1)] for _ in range(6)]
    s_ser = [[ZERO_AD] * (NORD + 1) for _ in range(6)]
    phi = [[ZERO_AD] * (NORD + 1) for _ in range(6)]
    invr = [[ZERO_AD] * (NORD + 1) for _ in range(6)]
    inv_s0 = [ZERO_AD] * 6

    for n in range(NORD + 1):
        for p, (ia, ib) in enumerate(PAIRS6):
            for j in range(3):
                d_ser[p][n][j] = q[n][ib][j] - q[n][ia][j]
            if n == 0:
                s_ser[p][0] = ad_norm2_3(d_ser[p][0])
                inv_s0[p] = ONE_AD / s_ser[p][0]
                invr[p][0] = s_ser[p][0].pow_neg_half()
                phi[p][0] = s_ser[p][0].pow_neg_three_halves()
            else:
                s_ser[p][n] = ad_series_s_step(d_ser[p], n)
                invr[p][n] = ad_pow_series_step(s_ser[p], invr[p], n, 1, inv_s0[p])
                phi[p][n] = ad_pow_series_step(s_ser[p], phi[p], n, 3, inv_s0[p])

        denom = (n + 1) * (n + 2)
        acc = [[ZERO_AD, ZERO_AD, ZERO_AD] for _ in range(4)]
        for p, (ia, ib) in enumerate(PAIRS6):
            ma, mb = masses[ia], masses[ib]
            cv = [ZERO_AD, ZERO_AD, ZERO_AD]
            for l in range(n + 1):
                ph = phi[p][n - l]
                dl = d_ser[p][l]
                cv[0] = cv[0] + dl[0] * ph
                cv[1] = cv[1] + dl[1] * ph
                cv[2] = cv[2] + dl[2] * ph
            for j in range(3):
                acc[ia][j] = acc[ia][j] + cv[j].mul_int(mb)
                acc[ib][j] = acc[ib][j] - cv[j].mul_int(ma)
        for bi in range(4):
            for j in range(3):
                q[n + 2][bi][j] = acc[bi][j].div_int(denom)

    U_ser = []
    for n in range(NORD + 1):
        un = ZERO_AD
        for p, (ia, ib) in enumerate(PAIRS6):
            un = un + invr[p][n].mul_int(masses[ia] * masses[ib])
        U_ser.append(un)

    twoT = ZERO_AD
    for bi in range(4):
        twoT = twoT + ad_norm2_3(q[1][bi]).mul_int(masses[bi])
    F_ad = [twoT - U_ser[0], U_ser[2], U_ser[4], U_ser[6], U_ser[8], U_ser[10], U_ser[12]]

    I_ser_iv = []
    for n in range(NORD + 3):
        acc_iv = ZERO_IV
        for bi in range(4):
            s_bi = ZERO_IV
            for l in range((n + 1) // 2):
                qa, qb = q[l][bi], q[n - l][bi]
                s_bi = s_bi + (qa[0].v * qb[0].v + qa[1].v * qb[1].v + qa[2].v * qb[2].v)
            s_bi = s_bi.mul_int(2)
            if n % 2 == 0:
                qh = q[n // 2][bi]
                s_bi = s_bi + (qh[0].v.sqr() + qh[1].v.sqr() + qh[2].v.sqr())
            acc_iv = acc_iv + s_bi.mul_int(masses[bi])
        I_ser_iv.append(acc_iv)

    # W4-M2: Exact manuscript orientation 6 Vol(0) = det[q_2 - q_1, q_3 - q_1, q_4 - q_1]
    # (0-indexed: q[0][1]-q[0][0], q[0][2]-q[0][0], q[0][3]-q[0][0])
    e21 = [q[0][1][j].v - q[0][0][j].v for j in range(3)]
    e31 = [q[0][2][j].v - q[0][0][j].v for j in range(3)]
    e41 = [q[0][3][j].v - q[0][0][j].v for j in range(3)]
    raw_edge_det_iv = det3_iv(e21, e31, e41)
    vol0_iv = raw_edge_det_iv.div_int(6)

    # Direct 3x3 mass-orthonormal Jacobi matrix X_0 = [xi_3, xi_1, xi_2]^T constructed
    # directly from Cartesian positions (q_1, q_2, q_3, q_4):
    #   xi_1 = sqrt(1/2) * (q_1 - q_2),
    #   xi_2 = sqrt(k/2) * (q_3 - q_4),
    #   xi_3 = sqrt(2k/(1+k)) * ((q_1+q_2)/2 - (q_3+q_4)/2).
    # Positive orientation: det[xi_3, xi_1, xi_2] = +sqrt((prod m_i)/M) * det[q_2-q_1, q_3-q_1, q_4-q_1]!
    s_mu12 = Iv.from_frac(1, 2).sqrt()
    s_mu34 = Iv.from_frac(k_mass, 2).sqrt()
    s_muR = Iv.from_frac(2 * k_mass, 1 + k_mass).sqrt()
    xi1 = [s_mu12 * (q[0][0][j].v - q[0][1][j].v) for j in range(3)]
    xi2 = [s_mu34 * (q[0][2][j].v - q[0][3][j].v) for j in range(3)]
    xi3 = [s_muR * ((q[0][0][j].v + q[0][1][j].v).div_int(2) - (q[0][2][j].v + q[0][3][j].v).div_int(2)) for j in range(3)]
    detX0_iv = det3_iv(xi3, xi1, xi2)

    # Independent cross-check: det(J_0) = det(sum m_i q_i q_i^T) MUST intersect (det X_0)^2!
    J0 = [[ZERO_IV] * 3 for _ in range(3)]
    for bi in range(4):
        mi = masses[bi]
        qi = [q[0][bi][j].v for j in range(3)]
        for r in range(3):
            for col in range(3):
                J0[r][col] = J0[r][col] + (qi[r] * qi[col]).mul_int(mi)
    detJ0_iv = det3_iv(J0[0], J0[1], J0[2])
    jacobi_det_sq_consistent = detJ0_iv.intersects(detX0_iv.sqr())

    # Direct L = sum m_i (q_i x v_i)
    L_iv = [ZERO_IV, ZERO_IV, ZERO_IV]
    for bi in range(4):
        qi = [q[0][bi][j].v for j in range(3)]
        vi = [q[1][bi][j].v for j in range(3)]
        mi = masses[bi]
        L_iv[0] = L_iv[0] + (qi[1] * vi[2] - qi[2] * vi[1]).mul_int(mi)
        L_iv[1] = L_iv[1] + (qi[2] * vi[0] - qi[0] * vi[2]).mul_int(mi)
        L_iv[2] = L_iv[2] + (qi[0] * vi[1] - qi[1] * vi[0]).mul_int(mi)
    Lnorm_iv = (L_iv[0].sqr() + L_iv[1].sqr() + L_iv[2].sqr()).sqrt()

    min_s0_lo = min(s_ser[p][0].v.lo for p in range(6))
    odd_U_all_contain_zero = all(U_ser[n].v.contains_zero() for n in range(1, NORD + 1, 2))
    odd_I_all_contain_zero = all(I_ser_iv[n].contains_zero() for n in range(1, NORD + 3, 2))
    lj16_consistent = I_ser_iv[16].mul_int(16 * 15).intersects(U_ser[14].v.mul_int(2))

    return {
        "F_ad": F_ad,
        "U14_iv": U_ser[14].v,
        "I16_iv": I_ser_iv[16],
        "Vol0_iv": vol0_iv,
        "raw_edge_det_iv": raw_edge_det_iv,
        "detX0_iv": detX0_iv,
        "jacobi_det_sq_consistent": jacobi_det_sq_consistent,
        "L_iv": L_iv,
        "Lnorm_iv": Lnorm_iv,
        "min_s0_lo": min_s0_lo,
        "odd_U_all_contain_zero": odd_U_all_contain_zero,
        "odd_I_all_contain_zero": odd_I_all_contain_zero,
        "lj16_consistent": lj16_consistent,
    }


# =============================================================================
# 5. Exact Rational Matrix Inverse & Krawczyk Contraction Certifier
# =============================================================================

def invert_matrix_exact_fraction(M_frac: list[list[Fraction]]) -> list[list[Fraction]]:
    n = len(M_frac)
    A = [row[:] + [Fraction(1 if i == j else 0) for j in range(n)] for i, row in enumerate(M_frac)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        if A[piv][col] == 0:
            raise ValueError("Singular Jacobian matrix")
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                fac = A[r][col]
                A[r] = [A[r][j] - fac * A[col][j] for j in range(2 * n)]
    return [row[n:] for row in A]


def build_exact_preconditioner_C(J_mid_ints: list[list[int]], prec_digits: int = 30) -> list[list[Iv]]:
    round_shift = 10 ** (DIGITS - 25)
    M_f = [
        [Fraction(J_mid_ints[i][j] // round_shift, 10 ** 25) for j in range(NVAR)]
        for i in range(NVAR)
    ]
    C_f = invert_matrix_exact_fraction(M_f)
    C_scale = 10 ** prec_digits
    mul_to_S = 10 ** (DIGITS - prec_digits)
    return [
        [Iv(((C_f[i][j].numerator * C_scale) // C_f[i][j].denominator) * mul_to_S,
            ((C_f[i][j].numerator * C_scale) // C_f[i][j].denominator) * mul_to_S)
         for j in range(NVAR)]
        for i in range(NVAR)
    ]


def certify_witness(wid: str, label: str, k_mass: int, center_strs: list[str], radius_str: str, expected_vol_sign: int) -> dict:
    x_iv = [Iv.from_decimal_str(s) for s in center_strs]
    assert all(iv.lo == iv.hi for iv in x_iv)
    r_iv = Iv.from_decimal_str(radius_str)
    assert r_iv.lo == r_iv.hi and r_iv.lo > 0
    r_int = r_iv.lo
    X_iv = [Iv(iv.lo - r_int, iv.hi + r_int) for iv in x_iv]

    cA = eval_impl_A(x_iv, k_mass, need_grad=True)
    cB = eval_impl_B(x_iv, k_mass, need_grad=True)
    for i in range(NVAR):
        assert cA["F_ad"][i].v.intersects(cB["F_ad"][i].v)
        for j in range(NVAR):
            assert cA["F_ad"][i].g[j].intersects(cB["F_ad"][i].g[j])

    J_mid = [[cA["F_ad"][i].g[j].mid_int() for j in range(NVAR)] for i in range(NVAR)]
    C_iv = build_exact_preconditioner_C(J_mid, prec_digits=30)

    bA = eval_impl_A(X_iv, k_mass, need_grad=True)
    bB = eval_impl_B(X_iv, k_mass, need_grad=True)

    # Assert agreement across BOTH independent recurrences on every quantity over X
    for i in range(NVAR):
        assert bA["F_ad"][i].v.intersects(bB["F_ad"][i].v)
        for j in range(NVAR):
            assert bA["F_ad"][i].g[j].intersects(bB["F_ad"][i].g[j])
    assert bA["U14_iv"].intersects(bB["U14_iv"])
    assert bA["Vol0_iv"].intersects(bB["Vol0_iv"])
    assert bA["raw_edge_det_iv"].intersects(bB["raw_edge_det_iv"])
    assert bA["detX0_iv"].intersects(bB["detX0_iv"])
    assert bA["Lnorm_iv"].intersects(bB["Lnorm_iv"])
    for j in range(3):
        assert bA["L_iv"][j].intersects(bB["L_iv"][j])
    assert bB["odd_U_all_contain_zero"]
    assert bB["odd_I_all_contain_zero"]
    assert bB["lj16_consistent"]
    assert bB["jacobi_det_sq_consistent"]

    def krawczyk(center_res: dict, box_res: dict) -> dict:
        Y_ub = 0
        for i in range(NVAR):
            s = ZERO_IV
            for j in range(NVAR):
                s = s + C_iv[i][j] * center_res["F_ad"][j].v
            ub = s.abs_ub_int()
            if ub > Y_ub:
                Y_ub = ub
        Z_ub = 0
        for i in range(NVAR):
            row_sum = 0
            for j in range(NVAR):
                prod = ZERO_IV
                for l in range(NVAR):
                    prod = prod + C_iv[i][l] * box_res["F_ad"][l].g[j]
                entry = (ONE_IV - prod) if (i == j) else (-prod)
                row_sum += entry.abs_ub_int()
            if row_sum > Z_ub:
                Z_ub = row_sum
        strict_Z = Z_ub < SCALE
        kraw_lhs = Y_ub * SCALE + r_int * Z_ub
        kraw_rhs = r_int * SCALE
        certified = strict_Z and (kraw_lhs < kraw_rhs)
        ratio_ub = -((-kraw_lhs * SCALE) // kraw_rhs)
        tight_ub = -((-(Y_ub * SCALE)) // (SCALE - Z_ub)) if strict_Z else -1
        return {
            "Y_ub": Y_ub,
            "Z_ub": Z_ub,
            "ratio_ub": ratio_ub,
            "tight_ub": tight_ub,
            "certified": certified,
        }

    kA = krawczyk(cA, bA)
    kB = krawczyk(cB, bB)

    Y_hull = max(kA["Y_ub"], kB["Y_ub"])
    Z_hull = max(kA["Z_ub"], kB["Z_ub"])
    ratio_hull = max(kA["ratio_ub"], kB["ratio_ub"])
    tight_hull = max(kA["tight_ub"], kB["tight_ub"])

    U14_hull = bA["U14_iv"].hull(bB["U14_iv"])
    I16_deriv_hull = U14_hull.mul_int(2 * math.factorial(14))
    Vol0_hull = bA["Vol0_iv"].hull(bB["Vol0_iv"])
    raw_det_hull = bA["raw_edge_det_iv"].hull(bB["raw_edge_det_iv"])
    detX0_hull = bA["detX0_iv"].hull(bB["detX0_iv"])
    Lnorm_hull = bA["Lnorm_iv"].hull(bB["Lnorm_iv"])
    Lz_hull = bA["L_iv"][2].hull(bB["L_iv"][2])
    min_s0_lo = min(bA["min_s0_lo"], bB["min_s0_lo"])

    # Verify exact manuscript orientation sign of Vol(0) = +(2/3) a c!
    if expected_vol_sign > 0:
        assert Vol0_hull.lo > 0 and raw_det_hull.lo > 0 and detX0_hull.lo > 0
    else:
        assert Vol0_hull.hi < 0 and raw_det_hull.hi < 0 and detX0_hull.hi < 0

    all_ok = (
        kA["certified"]
        and kB["certified"]
        and (not U14_hull.contains_zero())
        and (not bB["I16_iv"].contains_zero())
        and (not Vol0_hull.contains_zero())
        and (not detX0_hull.contains_zero())
        and (not Lz_hull.contains_zero())
        and (Lnorm_hull.lo > 0)
        and (min_s0_lo > 0)
    )
    assert all_ok, f"Certification FAILED for {wid}"

    return {
        "id": wid,
        "label": label,
        "masses": [1, 1, k_mass, k_mass],
        "center_exact": center_strs,
        "radius_exact": radius_str,
        "contraction": {
            "CF_inf_ub": iv_int_to_sci_str(Y_hull, sig=12, round_dir="up"),
            "I_minus_CDF_inf_ub": iv_int_to_sci_str(Z_hull, sig=12, round_dir="up"),
            "krawczyk_ratio_ub": iv_int_to_sci_str(ratio_hull, sig=12, round_dir="up"),
            "tight_zero_radius_ub": iv_int_to_sci_str(tight_hull, sig=12, round_dir="up"),
            "impl_A_certified": kA["certified"],
            "impl_B_certified": kB["certified"],
        },
        "enclosures": {
            "Vol_0_enclosure": iv_to_outer_str(Vol0_hull, sig=PRINT_SIG),
            "raw_edge_det_6Vol_enclosure": iv_to_outer_str(raw_det_hull, sig=PRINT_SIG),
            "mass_normalized_jacobi_det_enclosure": iv_to_outer_str(detX0_hull, sig=PRINT_SIG),
            "U14_taylor_coeff_enclosure": iv_to_outer_str(U14_hull, sig=PRINT_SIG),
            "I16_derivative_enclosure": iv_to_outer_str(I16_deriv_hull, sig=PRINT_SIG),
            "L_norm_enclosure": iv_to_outer_str(Lnorm_hull, sig=PRINT_SIG),
            "L_z_enclosure": iv_to_outer_str(Lz_hull, sig=PRINT_SIG),
            "min_rij_sq_lb": iv_int_to_sci_str(min_s0_lo, sig=PRINT_SIG, round_dir="down"),
        },
        "checks": {
            "odd_U_all_contain_zero": bB["odd_U_all_contain_zero"],
            "odd_I_all_contain_zero": bB["odd_I_all_contain_zero"],
            "lj16_16x15xI16_intersects_2U14": bB["lj16_consistent"],
            "detJ0_intersects_detX0_sq": bB["jacobi_det_sq_consistent"],
            "ALL_CRITERIA_CERTIFIED": all_ok,
        },
    }


def write_lf_json(path: str, obj: dict) -> bytes:
    """Write strictly LF-normalized UTF-8 JSON with a single trailing newline."""
    text = json.dumps(obj, indent=2, ensure_ascii=True) + "\n"
    data = text.encode("utf-8")
    assert b"\r" not in data
    with open(path, "wb") as f:
        f.write(data)
    return data


def main():
    t0 = time.perf_counter()
    # Self-contained exact rational 7D centers (r = 1e-12):
    witness_specs = [
        (
            "W1",
            "codex_sec10_equal_1111",
            1,
            [
                "0.5608970887602794",
                "1.5209988126329749",
                "1.0618098219200279",
                "0.6952056712566894",
                "-0.3186064466123584",
                "-0.0950597031359743",
                "1.0039752841540947",
            ],
            "1e-12",
            +1,
        ),
        (
            "W2",
            "codex_sec10_pairwise_1122",
            2,
            [
                "0.3244374648049707",
                "0.7433149342806159",
                "-0.0768921507795928",
                "-0.8284070004037290",
                "1.2082829259775365",
                "1.6611167835181985",
                "-0.9526253890816502",
            ],
            "1e-12",
            -1,
        ),
        (
            "W3",
            "seat4_wave1_equal_1111",
            1,
            [
                "0.229351536824598799403270",
                "-0.073824310949828788938081",
                "0.341973791797668575310752",
                "-1.285236173835555301426017",
                "-0.485365596171422733352213",
                "1.575206396704728582521332",
                "-0.799998693814984491748531",
            ],
            "1e-12",
            +1,
        ),
        (
            "W4",
            "seat4_wave1_pairwise_1122",
            2,
            [
                "0.357731902493848336114399",
                "0.214036998087289024636954",
                "0.198556472590388384066110",
                "0.820696717293676213186542",
                "-1.299763540308193687749790",
                "1.363593716825408645042054",
                "1.539183200876098429292468",
            ],
            "1e-12",
            +1,
        ),
    ]

    witnesses = [certify_witness(*spec) for spec in witness_specs]

    # 100% deterministic, timing-free, path-free payload (< 12 KB)
    payload = {
        "schema": "spatial-4body-saari-k15-interval-certificate-w5",
        "arithmetic": {
            "mode": "exact_integer_outward_rounded_fixed_point",
            "scale": f"10^{DIGITS}",
            "zero_float_trust": True,
            "decimal_enclosure_sig_digits": PRINT_SIG,
            "decimal_enclosure_rounding": "strict_outward_verified_by_exact_Fraction",
            "recurrences": [
                "Impl A: reduced 9D pair-vector (R,A,B) with 4 distances and Z_2 parity",
                "Impl B: unreduced 12D Cartesian (q_1..q_4) with 6 distances, direct I[0..16] and det(J_0)",
            ],
        },
        "conventions": {
            "signed_volume": "Vol(0) = det[q_2 - q_1, q_3 - q_1, q_4 - q_1] / 6 = +(2/3) a c",
            "raw_edge_det": "6 Vol(0) = det[q_2 - q_1, q_3 - q_1, q_4 - q_1] = +4 a c",
            "mass_normalized_jacobi_det": "det(X_0) = det[xi_3, xi_1, xi_2] = sqrt((prod m_i)/M) * 6 Vol(0), with det(X_0)^2 = det(J_0)",
        },
        "num_boxes_certified": len(witnesses),
        "all_boxes_certified": all(w["checks"]["ALL_CRITERIA_CERTIFIED"] for w in witnesses),
        "witnesses": witnesses,
    }

    payload_path = os.path.join(OUT_DIR, "k15_interval_w5_payload.json")
    payload_bytes = write_lf_json(payload_path, payload)
    assert len(payload_bytes) < 12288, f"Payload exceeded 12 KB: {len(payload_bytes)} bytes"
    payload_sha256 = hashlib.sha256(payload_bytes).hexdigest()

    with open(os.path.abspath(__file__), "rb") as f:
        script_sha256 = hashlib.sha256(f.read()).hexdigest()

    runtime_sec = round(time.perf_counter() - t0, 4)
    exec_receipt = {
        "schema": "spatial-4body-saari-k15-interval-exec-receipt-w5",
        "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "runtime_sec": runtime_sec,
        "python_version": sys.version.split()[0],
        "payload_file": "k15_interval_w5_payload.json",
        "payload_bytes": len(payload_bytes),
        "payload_sha256": payload_sha256,
        "script_file": "certify_k15_interval_w5.py",
        "script_sha256": script_sha256,
        "all_boxes_certified": payload["all_boxes_certified"],
    }
    receipt_path = os.path.join(OUT_DIR, "k15_interval_w5_exec_receipt.json")
    write_lf_json(receipt_path, exec_receipt)

    print("=" * 78)
    print(f"WAVE-5 CAMERA-READY k=15 INTERVAL CERTIFICATE: 4/4 CERTIFIED in {runtime_sec}s")
    print(f"Payload bytes:  {len(payload_bytes)} (< 12288) | LF-normalized UTF-8")
    print(f"payload_sha256: {payload_sha256}")
    print(f"script_sha256:  {script_sha256}")
    print("=" * 78)
    for w in witnesses:
        c = w["contraction"]
        e = w["enclosures"]
        print(f"\n[{w['id']} | {w['label']}] masses={w['masses']} radius={w['radius_exact']}")
        print(f"  ||C F(x)||_inf <= {c['CF_inf_ub']} | ||I - C DF(X)||_inf <= {c['I_minus_CDF_inf_ub']} | Krawczyk <= {c['krawczyk_ratio_ub']}")
        print(f"  Vol(0)         in {e['Vol_0_enclosure']}")
        print(f"  6 Vol(0)       in {e['raw_edge_det_6Vol_enclosure']}")
        print(f"  det(X_0)       in {e['mass_normalized_jacobi_det_enclosure']}")
        print(f"  [t^14] U       in {e['U14_taylor_coeff_enclosure']}")
        print(f"  |L|            in {e['L_norm_enclosure']}  (L_z in {e['L_z_enclosure']})")
        print(f"  min r_ij^2     >= {e['min_rij_sq_lb']}")


if __name__ == "__main__":
    main()
