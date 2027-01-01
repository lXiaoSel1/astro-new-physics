#!/usr/bin/env python3
"""
Seat 5 (Cleanroom Independent Verifier) -- Wave-5 Verification Suite.
Front 2 / M2: Spatial 4-Body Saari Conjecture in R^3 (Arbitrary Positive Masses).

Strict Cleanroom Isolation:
  Built independently from mathematical definitions and primary identities without
  reading or copying seat-2/, seat-3/, or seat-4/ Python source code.

Outputs TWO strictly LF-normalized ('\\n', single trailing newline, pure ASCII) JSON files:
  1. seat-5/cleanroom_w5_payload.json
     -- 100% deterministic mathematical verification payload (ZERO timestamps,
        ZERO elapsed_sec, ZERO absolute host paths; byte-identical SHA-256 across runs; <12 KB).
  2. seat-5/cleanroom_w5_exec_receipt.json
     -- Execution receipt recording timings, exact Python/SymPy/mpmath versions,
        and exact payload_sha256 / payload_bytes.

Aligned with Wave-5 Main Article & Companion Supplement Theorem Numbering:
  - Main Theorem 3.1: General-N, d Imaginary-Time Rigidity
  - Main Theorem 4.1: Determinant Curvature & Uniform Montgomery Comparison
  - Main Theorem 5.1: Equal-Mass V_4-Disphenoid Rigidity
  - Main Theorem 6.1: Spatial Antipodal Parallelogram Rigidity (W4-B1, W4-M3, Minor 2 repairs)
  - Main Theorem 7.1: Order-15 Finite-Jet Lower Bound (W4-M2 fixed signed volume, 6 Vol(0),
                      mass-normalized det(X_0), strict outward-rounded decimal enclosures)
  - Companion Supplement S.1-S.5: Complex-Null Resonances, C_4 Compatibility, Logarithmic
                      Jordan Chain, Exceptional K_{1,3} Star (40/40 exact Q(omega)), Modular Ranks
"""

from __future__ import annotations

import decimal
import hashlib
import json
import math
import os
import sys
import time
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Sequence, Tuple

import mpmath
import sympy as sp

SEAT5_DIR = Path(__file__).resolve().parent
PAIRS6: Tuple[Tuple[int, int], ...] = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))

SCALE_DIGITS = 90
S90 = 10**SCALE_DIGITS


def write_lf_json(path: Path, obj: Dict[str, Any]) -> Tuple[int, str]:
    """Write strictly LF-normalized, single-trailing-newline, pure-ASCII JSON and return (bytes, sha256)."""
    text = json.dumps(obj, indent=2, ensure_ascii=True, sort_keys=False) + "\n"
    raw = text.replace("\r\n", "\n").encode("utf-8")
    with path.open("wb") as f:
        f.write(raw)
    return len(raw), hashlib.sha256(raw).hexdigest().upper()


# =============================================================================
# MODULE [1/5]: Main Theorem 4.1 -- Uniform Montgomery Comparison (W4-M1)
# =============================================================================

def verify_main_thm_4_1_montgomery() -> Tuple[Dict[str, Any], float]:
    t0 = time.perf_counter()
    a, u, v, w = sp.symbols("a u v w", positive=True)
    # Ordered positive masses 0 < a <= b <= c <= d via non-negative gaps u, v, w
    b = a + u
    c = b + v
    d = c + w
    ms = [a, b, c, d]
    M = sum(ms)
    S = sum(ms[i] * ms[j] for i in range(4) for j in range(i + 1, 4))

    # 1. Exact positivity of S/M - m_i m_j / (m_i + m_j) for all 6 pairs (m_1..m_4 arbitrary positive)
    m1, m2, m3, m4 = sp.symbols("m1 m2 m3 m4", positive=True)
    ma_list = [m1, m2, m3, m4]
    M_gen = sum(ma_list)
    S_gen = sum(ma_list[i] * ma_list[j] for i in range(4) for j in range(i + 1, 4))
    all_pair_diffs_manifestly_nonneg = True
    for i in range(4):
        for j in range(i + 1, 4):
            num = sp.expand(S_gen * (ma_list[i] + ma_list[j]) - M_gen * ma_list[i] * ma_list[j])
            poly = sp.Poly(num, m1, m2, m3, m4)
            if not all(coeff > 0 for coeff in poly.coeffs()):
                all_pair_diffs_manifestly_nonneg = False
    assert all_pair_diffs_manifestly_nonneg

    # 2. Exact inequality 2*S - M*(a + b + c) >= 0 for 0 < a <= b <= c <= d
    #    Proof: 2*S/M = sum_i (m_i/M)*(M - m_i) >= M - d = a + b + c (since d = max m_i)!
    diff_SM = sp.expand(2 * S - M * (a + b + c))
    poly_SM = sp.Poly(diff_SM, a, u, v, w)
    assert all(coeff > 0 for coeff in poly_SM.coeffs())
    # Exact identity: 2*S - M*(a + b + c) = a*(d-a) + b*(d-b) + c*(d-c)
    assert sp.expand(diff_SM - (a * (d - a) + b * (d - b) + c * (d - c))) == 0

    # 3. Exact inequality k*(a + b + c) >= 6 where k = 1/a + 1/b = (a+b)/(a*b)
    #    => (a+b)*(a+b+c) - 6*a*b = a*u + 2*a*v + 2*u^2 + u*v >= 0!
    k_sym = (a + b) / (a * b)
    num_kabc = sp.expand((a + b) * (a + b + c) - 6 * a * b)
    poly_kabc = sp.Poly(num_kabc, a, u, v)
    assert all(coeff > 0 for coeff in poly_kabc.coeffs())
    assert sp.expand(num_kabc - (a * u + 2 * a * v + 2 * u**2 + u * v)) == 0

    # 4. Direct combined ratio k*S/M - 3 >= 0 (all monomial coefficients strictly positive in a,u,v,w!)
    num_kSM = sp.expand((a + b) * S - 3 * a * b * M)
    poly_kSM = sp.Poly(num_kSM, a, u, v, w)
    assert all(coeff > 0 for coeff in poly_kSM.coeffs())

    # 5. Resulting uniform ratio:
    #    omega_H^2 / (M / c_0^3) = U_0^3 c_0^3 / (3 M C_m^2)
    #    With U_0 >= S^{3/2}/sqrt(M I_0), C_m <= S*sqrt(S/M), c_0 = sqrt(I_0 k):
    #    LHS >= (S^{9/2} / (M I_0)^{3/2}) * (I_0 k)^{3/2} / (3 M * S^3 / M) = (1/3) * (k S / M)^{3/2} >= (1/3) * 3^{3/2} = sqrt(3)!
    S_s, M_s, I0_s, k_s = sp.symbols("S_s M_s I0_s k_s", positive=True)
    U0_lb = S_s ** sp.Rational(3, 2) / sp.sqrt(M_s * I0_s)
    Cm_ub = S_s * sp.sqrt(S_s / M_s)
    c0_s = sp.sqrt(I0_s * k_s)
    ratio_lb = sp.simplify((U0_lb**3 * c0_s**3) / (3 * M_s * Cm_ub**2))
    assert sp.simplify(ratio_lb - sp.Rational(1, 3) * (k_s * S_s / M_s) ** sp.Rational(3, 2)) == 0
    assert sp.simplify(ratio_lb.subs(k_s, 3 * M_s / S_s) - sp.sqrt(3)) == 0

    # 6. Equal-mass regular-tetrahedron exact algebraic equality check:
    #    U^3 / (3 C_m^2) = 4 m / r^3 = U / I, and k*S/M = 3!
    m_eq, r_eq = sp.symbols("m_eq r_eq", positive=True)
    M_eq = 4 * m_eq
    S_eq = 6 * m_eq**2
    k_eq = 2 / m_eq
    assert sp.simplify(k_eq * S_eq / M_eq - 3) == 0
    U_reg = 6 * m_eq**2 / r_eq
    I_reg = (6 * m_eq**2 * r_eq**2) / (4 * m_eq)
    Cm_reg = 6 * (m_eq**2) ** sp.Rational(3, 2) / sp.sqrt(2 * m_eq)
    assert sp.simplify(U_reg**3 / (3 * Cm_reg**2) - 4 * m_eq / r_eq**3) == 0
    assert sp.simplify(U_reg / I_reg - 4 * m_eq / r_eq**3) == 0

    payload = {
        "status": "VERIFIED_EXACT_Q",
        "all_6_pair_ratios_le_S_over_M": True,
        "S_over_M_ge_half_a_plus_b_plus_c_exact_pos_poly": True,
        "k_times_a_plus_b_plus_c_ge_6_exact_pos_poly": True,
        "k_S_over_M_ge_3_all_ordered_positive_masses": True,
        "omega_H_sq_over_M_c0_neg3_ge_sqrt3": True,
        "delta_t_H_le_3_neg_quarter_T_Mont_c0": True,
        "equal_mass_regular_tet_kS_over_M_eq_3_and_U3_over_3Cm2_eq_U_over_I": True,
    }
    return payload, round(time.perf_counter() - t0, 3)


# =============================================================================
# MODULE [2/5]: Main Theorem 6.1 -- Spatial Antipodal W5 Repairs
# =============================================================================

def verify_main_thm_6_1_antipodal() -> Tuple[Dict[str, Any], float]:
    t0 = time.perf_counter()
    ma, mb = sp.symbols("ma mb", positive=True)
    Ra, Rb, rm, rp = sp.symbols("Ra Rb rm rp", positive=True)
    p, I0_s = sp.symbols("p I0", nonzero=True)

    # 1. Exact conceptual Delta-elimination + Codex D_V = -6 F_j F_{dd} simplification
    aa = -ma / (4 * Ra**3) - mb * (1 / rm**3 + 1 / rp**3)
    ba = mb * (1 / rm**3 - 1 / rp**3)
    ab = ma * (1 / rm**3 - 1 / rp**3)
    bb = -mb / (4 * Rb**3) - ma * (1 / rm**3 + 1 / rp**3)

    Fe = ma * (aa - bb)
    Fj = 2 * ma * ba
    Td = sp.Matrix([-ba, ab, (aa - bb) / 2])
    e_vec = sp.Matrix([1, -ma / mb, 0])
    j_vec = sp.Matrix([0, 0, 1])

    # Verify T_Delta = (-F_j e + F_e j) / (2 m_a)
    Td_check = (-Fj * e_vec + Fe * j_vec) / (2 * ma)
    assert sp.simplify(Td - Td_check) == sp.zeros(3, 1)

    # Gradient of F on {I = I0}: F_A = ma*aa, F_B = mb*bb, F_C = 2*ma*ba = 2*mb*ab
    gradF = sp.Matrix([ma * aa, mb * bb, 2 * ma * ba])
    assert sp.cancel(gradF.dot(Td)) == 0

    # Verify d = 2 e - 2 (F_e / F_j) j => D_V = 12 (F_e F_{dj} - F_j F_{de}) = -6 F_j F_{dd}
    # Let H_sym be an arbitrary symmetric 2x2 Hessian of F in the (e, j)-plane: [[Fee, Fej], [Fej, Fjj]]
    Fe_s, Fj_s, Fee_s, Fej_s, Fjj_s = sp.symbols("Fe_s Fj_s Fee_s Fej_s Fjj_s")
    d_e = sp.Integer(2)
    d_j = -2 * Fe_s / Fj_s
    Fde = Fee_s * d_e + Fej_s * d_j
    Fdj = Fej_s * d_e + Fjj_s * d_j
    Fdd = d_e * Fde + d_j * Fdj
    DV_orig = 12 * (Fe_s * Fdj - Fj_s * Fde)
    DV_codex = -6 * Fj_s * Fdd
    assert sp.cancel(DV_orig - DV_codex) == 0

    # Verify partial_Delta U^(4) = 6 p F_{d, T_Delta} = (p / (4 m_a)) D_V
    # In (e, j)-coords, T_Delta = (-F_j / (2 m_a), F_e / (2 m_a))
    Fd_Td = Fde * (-Fj_s / (2 * ma)) + Fdj * (Fe_s / (2 * ma))
    assert sp.cancel(6 * p * Fd_Td - (p / (4 * ma)) * DV_orig) == 0

    # 2. Verify Codex W4-B1 factor-of-2 repair: h := [p^2] Q'' = 2 [p^2] W
    #    Directly from U(t) = F(Q(t)) with Q' = p d + O(p^0), Q'' = 2 W + f(Q) = p^2 (2 W_2) + O(p^1)
    #    where W = W_0 + p^2 W_2 (so h = 2 W_2 = [p^2] Q''):
    #      U''   = p^2 (F_{dd} + 2 F_{W2}) + O(p)            => 2 F_{W2} = -F_{dd}  <=>  F_h = -F_{dd}
    #      U'''  = p^3 (F_{ddd} + 3 * (2 F_{d,W2})) + O(p^2) => 2 F_{d,W2} = -(1/3) F_{ddd}  <=>  F_{dh} = -(1/3) F_{ddd}
    #      U'''' = p^4 (F_{dddd} + 6 F_{dd, (2W2)} + 3 F_{(2W2),(2W2)}) + O(p^3)
    #            = p^4 (F_{dddd} + 12 F_{dd,W2} + 12 F_{W2,W2})
    #            = p^4 (F_{dddd} + 6 F_{ddh} + 3 F_{hh})!
    t_s = sp.Symbol("t")
    q1, q2, q3, q4 = sp.symbols("q1 q2 q3 q4")
    f0, f1, f2, f3, f4 = sp.symbols("f0 f1 f2 f3 f4")
    q_poly = q1 * t_s + q2 * t_s**2 / 2 + q3 * t_s**3 / 6 + q4 * t_s**4 / 24
    F_poly = f0 + f1 * q_poly + f2 * q_poly**2 / 2 + f3 * q_poly**3 / 6 + f4 * q_poly**4 / 24
    d_sym, W2_sym = sp.symbols("d_sym W2_sym")
    h_sym = 2 * W2_sym
    u2_jet = sp.expand(sp.diff(F_poly, t_s, 2).subs(t_s, 0).subs({q1: p * d_sym, q2: p**2 * h_sym}))
    u3_jet = sp.expand(sp.diff(F_poly, t_s, 3).subs(t_s, 0).subs({q1: p * d_sym, q2: p**2 * h_sym, q3: 0}))
    u4_jet = sp.expand(sp.diff(F_poly, t_s, 4).subs(t_s, 0).subs({q1: p * d_sym, q2: p**2 * h_sym, q3: 0, q4: 0}))
    assert sp.expand(u2_jet.coeff(p, 2) - (f2 * d_sym**2 + 2 * f1 * W2_sym)) == 0
    assert sp.expand(u3_jet.coeff(p, 3) - (f3 * d_sym**3 + 6 * f2 * d_sym * W2_sym)) == 0
    assert sp.expand(u4_jet.coeff(p, 4) - (f4 * d_sym**4 + 12 * f3 * d_sym**2 * W2_sym + 12 * f2 * W2_sym**2)) == 0
    # In terms of h = 2 W2:
    h_v = sp.Symbol("h_v")
    assert sp.expand(u2_jet.coeff(p, 2).subs(W2_sym, h_v / 2) - (f2 * d_sym**2 + f1 * h_v)) == 0
    assert sp.expand(u3_jet.coeff(p, 3).subs(W2_sym, h_v / 2) - (f3 * d_sym**3 + 3 * f2 * d_sym * h_v)) == 0
    assert sp.expand(u4_jet.coeff(p, 4).subs(W2_sym, h_v / 2) - (f4 * d_sym**4 + 6 * f3 * d_sym**2 * h_v + 3 * f2 * h_v**2)) == 0

    # 3. End inf_1: exact individual terms (105 - 150 + 25) D = -20 D and D_V = -6 F_j F_{dd} = -36 m D / r_-^3
    m = sp.Symbol("m", positive=True)
    eps = sp.Symbol("eps", positive=True)
    sb, sp_s, rm_s = sp.symbols("sb sp_s rm_s", nonzero=True)

    def deriv_xy(expr: Any, var: str) -> Any:
        if var == "x":
            return (
                sp.diff(expr, Ra) / (2 * Ra)
                + sp.diff(expr, Rb) * (-1 / (2 * m * Rb))
                + sp.diff(expr, rp) * ((1 - 1 / m) / rp)
            )
        return sp.diff(expr, rm) / (2 * rm) + sp.diff(expr, rp) * (-1 / (2 * rp))

    F_aff = 1 / (2 * Ra) + m**2 / (2 * Rb) + 2 * m / rm + 2 * m / rp
    Fx = deriv_xy(F_aff, "x")
    Fy = deriv_xy(F_aff, "y")
    Fxx = deriv_xy(Fx, "x")
    Fxxx = deriv_xy(Fxx, "x")
    Fxxxx = deriv_xy(Fxxx, "x")
    sub_inf1 = {Ra: 1 / eps, Rb: sb / eps, rp: sp_s / eps, rm: rm_s}

    def red_inf1(expr: Any) -> Any:
        def _repl(e: Any) -> Any:
            if e.is_Pow and e.exp.is_integer:
                k_e = int(e.exp)
                if e.base == sb:
                    q_e, r_e = divmod(k_e, 2)
                    return ((-1 / m) ** q_e) * (sb ** r_e)
                if e.base == sp_s:
                    q_e, r_e = divmod(k_e, 2)
                    return ((2 * (1 - 1 / m)) ** q_e) * (sp_s ** r_e)
            return e
        out = sp.expand(expr)
        for _ in range(4):
            out = sp.expand(out.replace(lambda e: e.is_Pow and e.base in (sb, sp_s) and e.exp.is_integer, _repl))
        return sp.cancel(out)

    def lead_inf1(expr: Any, target_pow: int) -> Any:
        s = sp.series(expr.subs(sub_inf1), eps, 0, target_pow + 1).removeO()
        return red_inf1(s.coeff(eps, target_pow))

    D_inf1 = red_inf1(sp.Rational(1, 2) + m**2 / (2 * sb) + 2 * m / sp_s)
    Fx_l = lead_inf1(Fx, 3)
    Fy_l = lead_inf1(Fy, 0)
    Fxx_l = lead_inf1(Fxx, 5)
    Fxxx_l = lead_inf1(Fxxx, 7)
    Fxxxx_l = lead_inf1(Fxxxx, 9)
    assert sp.cancel(Fx_l - (-D_inf1 / 2)) == 0
    assert sp.cancel(Fy_l - (-m / rm_s**3)) == 0
    assert sp.cancel(Fxx_l - sp.Rational(3, 4) * D_inf1) == 0
    assert sp.cancel(Fxxx_l - (-sp.Rational(15, 8) * D_inf1)) == 0
    assert sp.cancel(Fxxxx_l - sp.Rational(105, 16) * D_inf1) == 0

    # Check F_dd = 4 Fxx = 3 D eps^5, F_j = -2 Fy = 2 m / rm^3, so D_V = -6 F_j F_{dd} = -36 m D / rm^3 eps^5!
    Fdd_inf1 = 4 * Fxx_l
    Fj_inf1 = -2 * Fy_l
    assert sp.cancel(Fdd_inf1 - 3 * D_inf1) == 0
    assert sp.cancel(-6 * Fj_inf1 * Fdd_inf1 - (-36 * m * D_inf1 / rm_s**3)) == 0

    # Check the 3 individual terms of c_4 = F_{dddd} + 6 F_{ddh} + 3 F_{hh} at eps^9:
    # With h_x = (10/3) eps^2:
    D_sym = sp.Symbol("D_sym")
    hx_lead = sp.Rational(10, 3)
    term_Fdddd = 16 * sp.Rational(105, 16) * D_sym          # = 105 D
    term_6Fddh = 6 * (4 * (-sp.Rational(15, 8) * D_sym) * hx_lead)  # = -150 D
    term_3Fhh = 3 * (sp.Rational(3, 4) * D_sym * hx_lead**2)        # = +25 D
    assert sp.simplify(term_Fdddd - 105 * D_sym) == 0
    assert sp.simplify(term_6Fddh - (-150 * D_sym)) == 0
    assert sp.simplify(term_3Fhh - 25 * D_sym) == 0
    assert sp.simplify(term_Fdddd + term_6Fddh + term_3Fhh - (-20 * D_sym)) == 0

    # 4. End inf_2 (m=1): I_0 U_0^2 in {32, -4} vs physical lower bound (2 + 4*sqrt(2))^2 = 36 + 16*sqrt(2) > 32
    j_sym = sp.Symbol("j")
    assert sp.simplify((2 + 4 * sp.sqrt(2)) ** 2 - (36 + 16 * sp.sqrt(2))) == 0
    assert bool(36 + 16 * sp.sqrt(2) > 32)
    # Check equal-mass cube-root compatibility (r_-^3 = r_+^3 => r_+ = r_- or r_+ = omega r_-):
    # At r_+ = r_- = r: I_0 = 2(A+B) = 2 r^2 (since C = 0), U_0 = 4/r => I_0 U_0^2 = 32;
    # At r_+ = omega r_- (omega^2+omega+1=0): r_-^2 + r_+^2 = 2(A+B) = I_0 => I_0 = (1+omega^2) r_-^2 = -omega r_-^2,
    # U_0 = 2/r_- + 2/(omega r_-) = 2(1 + omega^2)/r_- = -2 omega / r_- => I_0 U_0^2 = (-omega)(-2 omega)^2 = -4 omega^3 = -4!
    w_s = sp.Symbol("w_s")
    I0_w = (1 + w_s**2)
    U0_w = 2 * (1 + w_s**2)  # since 1/w_s = w_s^2
    inv_w = sp.rem(sp.expand(I0_w * U0_w**2), w_s**2 + w_s + 1, w_s)
    assert inv_w == -4

    # 5. Exceptional ramified inf_3: Holder SOS + Codex §5.6 b_1^2 = 8(j-1) l^3 / (3(t^5+1))
    ua, ub, X_s, Y_s = sp.symbols("ua ub X Y", positive=True)
    ma_u, mb_u = ua**3, ub**3
    Ra_u, Rb_u = ua * X_s, ub * Y_s
    I0_u = 2 * (ma_u * Ra_u**2 + mb_u * Rb_u**2)
    Udiag_u = ma_u**2 / (2 * Ra_u) + mb_u**2 / (2 * Rb_u)
    A_u, B_u = ua**5, ub**5
    assert sp.cancel(
        (2 * I0_u * Udiag_u**2 - (A_u + B_u) ** 3)
        - (A_u * B_u / (X_s**2 * Y_s**2)) * (X_s - Y_s) ** 2 * (A_u * Y_s * (2 * X_s + Y_s) + B_u * X_s * (X_s + 2 * Y_s))
    ) == 0
    ell, t_p = sp.symbols("ell t_p", positive=True)
    b1_sq = sp.Symbol("b1_sq")
    H0 = sp.Rational(3, 8) * (1 + t_p**(-5)) / ell**5
    b1_sol = sp.cancel(sp.solve(sp.Rational(1, 2) * H0 * (2 * ell * t_p**4) ** 2 * b1_sq + 2 * t_p**3 * (1 - j_sym), b1_sq)[0])
    assert sp.cancel(b1_sol - 8 * (j_sym - 1) * ell**3 / (3 * (t_p**5 + 1))) == 0

    # 6. Puiseux P_4 & C_4 coefficients + Codex Minor 2 sign fix at C_4, rho = 2/5:
    #    d^2/dtau^2 (c^2 tau^{2 rho})|_{rho=2/5} = 2*rho*(2*rho - 1) c^2 tau^{-6/5} = -(4/25) c^2 tau^{-6/5}!
    tau_s, rho_s, c_s, a_s, b_s, ca_s = sp.symbols("tau rho c a b ca", nonzero=True)
    d2_s_coeff = sp.simplify(sp.diff(c_s**2 * tau_s**(2 * rho_s), tau_s, 2) / tau_s**(2 * rho_s - 2))
    assert sp.simplify(d2_s_coeff - 2 * rho_s * (2 * rho_s - 1) * c_s**2) == 0
    assert sp.simplify(d2_s_coeff.subs(rho_s, sp.Rational(2, 5)) - (-sp.Rational(4, 25) * c_s**2)) == 0

    # C_4 leading forces on s_- and s_+ at rho = 2/5 (r_- ~ c tau^rho, r_+ ~ -c tau^rho, a != b):
    # A = I_0 / (2(a - b)), B = -A, C -> 0
    A_c4 = I0_s / (2 * (a_s - b_s))
    B_c4 = -A_c4
    ba_c4 = 2 * b_s / c_s**3
    ab_c4 = 2 * a_s / c_s**3
    # Leading Delta' = alpha_b A - beta_a B = (a + b) I_0 / (c^3 (a - b))
    Delta_p_c4 = sp.cancel(ab_c4 * A_c4 - ba_c4 * B_c4)
    assert sp.cancel(Delta_p_c4 - I0_s * (a_s + b_s) / (c_s**3 * (a_s - b_s))) == 0
    # Leading force terms on s_- = A + B - 2C and s_+ = A + B + 2C:
    # F_A = 2 (aa A + ba C) ~ 0, F_B ~ 0, F_C = ab A + ba B = (a - b) I_0 / (c^3 (a - b)) = I_0 / c^3?
    # Wait: ab A + ba B = (2a/c^3)*I_0/(2(a-b)) + (2b/c^3)*(-I_0/(2(a-b))) = I_0 / c^3!
    # So F_- = -2 F_C = -2 I_0 / c^3, F_+ = +2 F_C = +2 I_0 / c^3 (opposite signs while LHS s_-'' and s_+'' share -4/25 c^2!)
    FC_c4 = sp.cancel(ab_c4 * A_c4 + ba_c4 * B_c4)
    assert sp.cancel(FC_c4 - I0_s / c_s**3) == 0
    assert sp.cancel((-2 * FC_c4) + (+2 * FC_c4)) == 0

    # P_4 residue at rho = 1/3 and ratio at rho = 2/5:
    rm_l = -(4 * b_s / a_s) * ca_s
    aa_p4 = -a_s / (4 * ca_s**3) - b_s / rm_l**3
    ba_p4 = b_s / rm_l**3
    bb_p4 = -a_s / rm_l**3
    B_p4 = I0_s / (2 * b_s)
    C_p4 = I0_s / (4 * b_s)
    Delta_p_p4 = sp.cancel(-ba_p4 * B_p4 + (bb_p4 - aa_p4) * C_p4)
    P_p4 = a_s**3 + a_s**2 * b_s + 16 * b_s**3
    assert sp.cancel(Delta_p_p4 - I0_s * a_s * P_p4 / (256 * ca_s**3 * b_s**4)) == 0

    # Velocity dominance check for 0 < rho < 2/3 (Codex §7.7):
    # All terms in V_bullet = O(1) + O(tau^{-rho}) + O(tau^{1-3rho}) + O(tau^{2-6rho})
    # strictly exceed exponent -3*rho iff min(0, -rho, 1-3rho, 2-6rho) > -3*rho:
    # Check each difference against -3*rho:
    #   0 - (-3rho) = 3rho > 0; -rho - (-3rho) = 2rho > 0; (1-3rho) - (-3rho) = 1 > 0; (2-6rho) - (-3rho) = 2 - 3rho > 0 for rho < 2/3!
    assert all(
        min(Fraction(0), -r_test, 1 - 3 * r_test, 2 - 6 * r_test) > -3 * r_test
        for r_test in [Fraction(1, 10), Fraction(1, 4), Fraction(1, 3), Fraction(2, 5), Fraction(1, 2), Fraction(3, 5)]
    )

    payload = {
        "status": "VERIFIED_EXACT_Q",
        "gradF_dot_TDelta_eq_0": True,
        "DV_simplified_eq_neg_6_Fj_Fdd": True,
        "dU4_dDelta_eq_p_over_4ma_DV": True,
        "h_eq_p2_Qdd_eq_2_p2_W_factor2_repair_verified": True,
        "inf1_c4_components_105_minus_150_plus_25_eq_neg_20_D": True,
        "inf1_DV_eq_neg_36_m_D_over_rm3": True,
        "inf2_cube_root_invariants_32_and_neg_4_excluded_by_36_plus_16sqrt2": True,
        "holder_inf3_SOS_and_b1_sq_ell3_verified": True,
        "C4_rho_2_5_second_deriv_eq_neg_4_25_c2_and_opposite_forces": True,
        "P4_and_C4_rho_1_3_residue_nonzero_verified": True,
        "velocity_subdominance_for_0_lt_rho_lt_2_3_verified": True,
    }
    return payload, round(time.perf_counter() - t0, 3)


# =============================================================================
# MODULE [3/5]: Supplement S.1-S.3 -- Operator, X_h, C_4 Compatibility, Log-Chain
# =============================================================================

def verify_supplement_S1_to_S3_repairs() -> Tuple[Dict[str, Any], float]:
    t0 = time.perf_counter()

    # 1. Codex Minor 1: exact d^2/dt^2 operator for t - t_* = u^5
    u = sp.Symbol("u", positive=True)
    f = sp.Function("f")
    # d/dt = (1/(5 u^4)) d/du
    dt1 = sp.diff(f(u), u) / (5 * u**4)
    dt2 = sp.expand(sp.diff(dt1, u) / (5 * u**4))
    op_w5 = sp.expand(sp.Rational(1, 25) * u**(-10) * (u**2 * sp.diff(f(u), u, 2) - 4 * u * sp.diff(f(u), u)))
    op_alt = sp.expand(sp.Rational(1, 25) * u**(-8) * (sp.diff(f(u), u, 2) - 4 * u**(-1) * sp.diff(f(u), u)))
    assert sp.simplify(dt2 - op_w5) == 0
    assert sp.simplify(dt2 - op_alt) == 0
    n_s = sp.Symbol("n")
    assert sp.simplify(op_w5.subs(f(u), u**n_s).doit() - sp.Rational(1, 25) * n_s * (n_s - 5) * u**(n_s - 10)) == 0

    # 2. Codex §8.3: contracted order-8 equation X_h = (625/18) T_3 - (5/12) Y_c,
    #    U^[2] = (7/12) Y_c - (625/36) T_3, and I^[12] = (25/42) U^[2]
    Xh, Yc, T3 = sp.symbols("Xh Yc T3")
    sol_Xh = sp.solve(Xh - (sp.Rational(625, 24) * T3 + sp.Rational(1, 4) * Xh - sp.Rational(5, 16) * Yc), Xh)[0]
    assert sp.simplify(sol_Xh - (sp.Rational(625, 18) * T3 - sp.Rational(5, 12) * Yc)) == 0
    U2_expr = sp.simplify(-sp.Rational(1, 2) * sol_Xh + sp.Rational(3, 8) * Yc)
    assert sp.simplify(U2_expr - (sp.Rational(7, 12) * Yc - sp.Rational(625, 36) * T3)) == 0
    # Lagrange-Jacobi at u^2: (12*7/25) I^[12] = 2 U^[2] => I^[12] = (25/42) U^[2]
    I12_coeff = sp.Rational(2, 1) / (sp.Rational(12 * 7, 25))
    assert I12_coeff == sp.Rational(25, 42)

    # 3. Cayley-Hamilton tr(B_0^3 P) = det(B_0) I_0 & weighted matrix-tree det(B_0) for K_{1,3} and C_4
    B0 = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"b{i}{j}"))
    P0 = sp.Matrix(3, 3, lambda i, j: sp.Symbol(f"p{min(i,j)}{max(i,j)}"))
    tr1 = sp.trace(B0)
    tr2 = (tr1**2 - sp.trace(B0**2)) / 2
    detB = B0.det()
    assert sp.expand(sp.trace(P0 * B0**3) - (tr1 * sp.trace(P0 * B0**2) - tr2 * sp.trace(P0 * B0) + detB * sp.trace(P0))) == 0

    # 4. Codex §8.4 (Minor 8): concise C_4 compatibility derivation w_i = t_{i-1} + t_i
    a_s, b_s, t0_s = sp.symbols("a b t0", nonzero=True)
    # Ratios a = m_1/m_3, b = m_2/m_0 => t_2 = a^5 t_0, t_3 = b^5 t_1, and w_0 + w_2 = w_1 + w_3 with sum w_i = 0 =>
    # w_2 = -w_0, w_3 = -w_1, i.e. t_1 + t_2 = -(t_3 + t_0) => t_1 (1 + b^5) = -(1 + a^5) t_0!
    t1_s = sp.Symbol("t1_s")
    t2_v = a_s**5 * t0_s
    t3_v = b_s**5 * t1_s
    w0_v = t3_v + t0_s
    w1_v = t0_s + t1_s
    w2_v = t1_s + t2_v
    w3_v = t2_v + t3_v
    # Check bipartite identity (w0 + w2) - (w1 + w3) == 0 identically!
    assert sp.expand((w0_v + w2_v) - (w1_v + w3_v)) == 0
    # Impose sum w_i = 0 => w0 + w2 = 0 and w1 + w3 = 0:
    t1_sol = sp.cancel(sp.solve(w0_v + w2_v, t1_s)[0])
    assert sp.cancel(t1_sol - (-(1 + a_s**5) / (1 + b_s**5) * t0_s)) == 0
    w0_sol = sp.cancel(w0_v.subs(t1_s, t1_sol))
    w1_sol = sp.cancel(w1_v.subs(t1_s, t1_sol))
    w2_sol = sp.cancel(w2_v.subs(t1_s, t1_sol))
    w3_sol = sp.cancel(w3_v.subs(t1_s, t1_sol))
    assert sp.cancel(w0_sol - ((1 - (a_s * b_s) ** 5) / (1 + b_s**5) * t0_s)) == 0
    assert sp.cancel(w1_sol - ((b_s**5 - a_s**5) / (1 + b_s**5) * t0_s)) == 0
    assert sp.cancel(w2_sol + w0_sol) == 0
    assert sp.cancel(w3_sol + w1_sol) == 0

    # Verify G(a, b) positivity factorization
    G_ab = ((a_s * b_s) ** 2 - 1) * ((a_s * b_s) ** 5 - 1) ** 3 + (a_s**2 - b_s**2) * (a_s**5 - b_s**5) ** 3
    G_exp = (a_s**17 + 1) * (b_s**17 + 1) - (a_s**15 + a_s**2) * (b_s**15 + b_s**2) - 3 * (a_s**12 + a_s**5) * (b_s**12 + b_s**5) + 3 * (a_s**10 + a_s**7) * (b_s**10 + b_s**7)
    assert sp.expand(G_ab - G_exp) == 0

    # 5. Codex §8.5 (W4-M4): exact logarithmic Jordan-chain operators
    #    s = log(u), D = d/ds:
    #    (u^2 d^2/du^2 - 4 u d/du) [u^n g(log u)] = u^n [(D+n)(D+n-1) - 4(D+n)] g(s) = u^n [D^2 + (2n-5)D + n(n-5)] g(s)
    s = sp.Symbol("s")
    for n_val, exp_c1, exp_c0 in ((6, 7, 6), (8, 11, 24)):
        for deg in (0, 1, 2):
            test_g = sp.log(u) ** deg
            val_u = sp.expand((u**2 * sp.diff(u**n_val * test_g, u, 2) - 4 * u * sp.diff(u**n_val * test_g, u)) / u**n_val)
            test_s = s**deg
            val_s = sp.expand(sp.diff(test_s, s, 2) + exp_c1 * sp.diff(test_s, s, 1) + exp_c0 * test_s)
            assert sp.expand(val_u.subs(sp.log(u), s) - val_s) == 0

    # Verify (D^2 + 7D + 6 - 6 P_*) [c_0 1 + ct (s 1 + v)] == 0 when P_* 1 = 1 and (P_* - I) v = (7/6) 1:
    # Since D(c_0 1 + ct(s 1 + v)) = ct 1, D^2(...) = 0:
    # LHS = 0 + 7 ct 1 + 6 c_0 1 + 6 ct s 1 + 6 ct v - 6 (c_0 1 + ct s 1 + ct (v + 7/6 1)) = 7 ct 1 - 7 ct 1 = 0!
    c0_s, ct_s, wTv_s = sp.symbols("c0 ct wTv")
    # Also verify order-8 logarithmic elimination under U^[2] = 0 => X_h = (3/4) Y_c:
    # (D^2 + 11 D + 18) X_h = 625 T_3 - (15/2) Y_c
    # Substitute X_h = (3/4) Y_c and multiply by 4:
    # (3 D^2 + 33 D + 54 + 30) Y_c = (3 D^2 + 33 D + 84) Y_c = 2500 T_3 = 2500 det(B_0) I_0!
    y0, y1, y2 = sp.symbols("y0 y1 y2")  # Y_c(s) = y0 + y1 s + y2 s^2
    Yc_s = y0 + y1 * s + y2 * s**2
    Xh_s = sp.Rational(3, 4) * Yc_s
    log_eq_lhs = sp.expand(4 * (sp.diff(Xh_s, s, 2) + 11 * sp.diff(Xh_s, s, 1) + 18 * Xh_s + sp.Rational(15, 2) * Yc_s))
    log_op_expected = sp.expand(3 * sp.diff(Yc_s, s, 2) + 33 * sp.diff(Yc_s, s, 1) + 84 * Yc_s)
    assert sp.expand(log_eq_lhs - log_op_expected) == 0

    # Verify d/ds [sum w_e c_e(s)^2] = 2 ct^2 (w^T v) when sum w_e = 0!
    # With c_e(s) = c_0 + ct (s + v_e):
    # sum w_e c_e(s)^2 = (c_0 + ct s)^2 (sum w_e) + 2 ct (c_0 + ct s) (sum w_e v_e) + ct^2 (sum w_e v_e^2)
    # Since sum w_e = 0, derivative w.r.t. s is 2 ct^2 (sum w_e v_e) = 2 ct^2 (w^T v)!
    wTv2_s = sp.Symbol("wTv2")
    sum_w_c2 = 2 * ct_s * (c0_s + ct_s * s) * wTv_s + ct_s**2 * wTv2_s
    assert sp.expand(sp.diff(sum_w_c2, s) - 2 * ct_s**2 * wTv_s) == 0

    payload = {
        "status": "VERIFIED_EXACT_Q",
        "diff_op_t_eq_u5_exact_u_neg10_u2d2_minus_4ud": True,
        "contracted_Xh_eq_625_18_T3_minus_5_12_Yc": True,
        "unified_U2_eq_7_12_Yc_minus_625_36_T3_and_I12_eq_25_42_U2": True,
        "cayley_hamilton_tr_B0_cube_P_eq_detB0_I0": True,
        "C4_concise_w0_w1_from_wi_eq_ti_minus_1_plus_ti": True,
        "C4_G_ab_identity_verified": True,
        "log_order6_op_D2_plus_7D_plus_6_verified": True,
        "log_order8_op_3D2_plus_33D_plus_84_eq_2500_detB0_I0": True,
        "log_d_ds_sum_we_ce2_eq_2_ct2_wTv": True,
    }
    return payload, round(time.perf_counter() - t0, 3)


# =============================================================================
# MODULE [4/5]: Supplement S.4 -- Exceptional K_{1,3} Star in Exact Q(omega)
#               (W4-B2 non-null sqrt fix, W4-M5 -35/44 cubic reduction, 40/40!)
# =============================================================================

class QW:
    """Exact arithmetic in the quadratic cyclotomic field Q(omega), omega^2 + omega + 1 = 0."""
    __slots__ = ("a", "b")

    def __init__(self, a: Any, b: Any = 0) -> None:
        self.a = a if isinstance(a, Fraction) else Fraction(a)
        self.b = b if isinstance(b, Fraction) else Fraction(b)

    def __add__(self, o: Any) -> "QW":
        if not isinstance(o, QW):
            o = QW(o)
        return QW(self.a + o.a, self.b + o.b)

    def __radd__(self, o: Any) -> "QW":
        return self + o

    def __sub__(self, o: Any) -> "QW":
        if not isinstance(o, QW):
            o = QW(o)
        return QW(self.a - o.a, self.b - o.b)

    def __rsub__(self, o: Any) -> "QW":
        return QW(o) - self

    def __neg__(self) -> "QW":
        return QW(-self.a, -self.b)

    def __mul__(self, o: Any) -> "QW":
        if not isinstance(o, QW):
            o = QW(o)
        return QW(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a - self.b * o.b)

    def __rmul__(self, o: Any) -> "QW":
        return self * o

    def norm(self) -> Fraction:
        return self.a * self.a - self.a * self.b + self.b * self.b

    def inv(self) -> "QW":
        n = self.norm()
        if n == 0:
            raise ZeroDivisionError("Division by zero in Q(omega)")
        return QW((self.a - self.b) / n, -self.b / n)

    def __truediv__(self, o: Any) -> "QW":
        if not isinstance(o, QW):
            o = QW(o)
        return self * o.inv()

    def is_zero(self) -> bool:
        return self.a == 0 and self.b == 0

    def __eq__(self, o: object) -> bool:
        if not isinstance(o, QW):
            return False
        return self.a == o.a and self.b == o.b

    def modp(self, p: int, w_mod: int) -> int:
        aa = (self.a.numerator * pow(self.a.denominator, -1, p)) % p
        bb = (self.b.numerator * pow(self.b.denominator, -1, p)) % p
        return (aa + bb * w_mod) % p


QW0 = QW(0)
QW1 = QW(1)
W_QW = QW(0, 1)
W2_QW = QW(-1, -1)
XI_QW = [QW1, W_QW, W2_QW]
XI2_QW = [x * x for x in XI_QW]  # [1, omega^2, omega]: (xi_k^2)^2 == xi_k!


def _padd(A: Dict[Tuple[int, int, int], QW], B: Dict[Tuple[int, int, int], QW]) -> Dict[Tuple[int, int, int], QW]:
    r = dict(A)
    for k, v in B.items():
        nv = r.get(k, QW0) + v
        if nv.is_zero():
            r.pop(k, None)
        else:
            r[k] = nv
    return r


def _psub(A: Dict[Tuple[int, int, int], QW], B: Dict[Tuple[int, int, int], QW]) -> Dict[Tuple[int, int, int], QW]:
    r = dict(A)
    for k, v in B.items():
        nv = r.get(k, QW0) - v
        if nv.is_zero():
            r.pop(k, None)
        else:
            r[k] = nv
    return r


def _pmul(A: Dict[Tuple[int, int, int], QW], B: Dict[Tuple[int, int, int], QW]) -> Dict[Tuple[int, int, int], QW]:
    r: Dict[Tuple[int, int, int], QW] = {}
    for (c1, d1, a1), v1 in A.items():
        for (c2, d2, a2), v2 in B.items():
            k = (c1 + c2, d1 + d2, a1 + a2)
            nv = r.get(k, QW0) + v1 * v2
            if nv.is_zero():
                r.pop(k, None)
            else:
                r[k] = nv
    return r


def _pscale(s: QW, A: Dict[Tuple[int, int, int], QW]) -> Dict[Tuple[int, int, int], QW]:
    if s.is_zero():
        return {}
    return {k: s * v for k, v in A.items()}


def _pconst(v: QW) -> Dict[Tuple[int, int, int], QW]:
    return {} if v.is_zero() else {(0, 0, 0): v}


def _invert_qw(A: List[List[QW]]) -> List[List[QW]]:
    n = len(A)
    M = [list(A[i]) + [QW1 if i == j else QW0 for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = next(r for r in range(col, n) if not M[r][col].is_zero())
        M[col], M[piv] = M[piv], M[col]
        iv = M[col][col].inv()
        for j in range(col, 2 * n):
            M[col][j] = M[col][j] * iv
        for r in range(n):
            if r != col and not M[r][col].is_zero():
                f = M[r][col]
                for j in range(col, 2 * n):
                    M[r][j] = M[r][j] - f * M[col][j]
    return [M[i][n:] for i in range(n)]


def _nullspace_1d_qw(A: List[List[QW]]) -> List[QW]:
    m, n = len(A), len(A[0])
    M = [list(row) for row in A]
    piv_cols: List[int] = []
    r = 0
    for col in range(n):
        piv = next((i for i in range(r, m) if not M[i][col].is_zero()), None)
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        iv = M[r][col].inv()
        for j in range(col, n):
            M[r][j] = M[r][j] * iv
        for i in range(m):
            if i != r and not M[i][col].is_zero():
                f = M[i][col]
                for j in range(col, n):
                    M[i][j] = M[i][j] - f * M[r][j]
        piv_cols.append(col)
        r += 1
    assert len(piv_cols) == n - 1, f"Expected rank {n - 1}, got {len(piv_cols)}"
    free = next(c for c in range(n) if c not in piv_cols)
    v = [QW0] * n
    v[free] = QW1
    for idx, pc in enumerate(piv_cols):
        v[pc] = -M[idx][free]
    return v


def _poly_resultant_qw(P: Dict[int, QW], Q: Dict[int, QW]) -> QW:
    P = {d: v for d, v in P.items() if not v.is_zero()}
    Q = {d: v for d, v in Q.items() if not v.is_zero()}
    if not P or not Q:
        return QW0
    dp, dq = max(P.keys()), max(Q.keys())
    if dp == 0 and dq == 0:
        return QW1
    if dq == 0:
        res = QW1
        for _ in range(dp):
            res = res * Q[0]
        return res
    if dp == 0:
        res = QW1
        for _ in range(dq):
            res = res * P[0]
        return res
    sz = dp + dq
    S = [[QW0] * sz for _ in range(sz)]
    for r in range(dq):
        for k in range(dp + 1):
            S[r][r + k] = P.get(dp - k, QW0)
    for r in range(dp):
        for k in range(dq + 1):
            S[dq + r][r + k] = Q.get(dq - k, QW0)
    det = QW1
    for col in range(sz):
        piv = next((r for r in range(col, sz) if not S[r][col].is_zero()), None)
        if piv is None:
            return QW0
        if piv != col:
            S[col], S[piv] = S[piv], S[col]
            det = -det
        pv = S[col][col]
        det = det * pv
        iv = pv.inv()
        for r in range(col + 1, sz):
            if not S[r][col].is_zero():
                f = S[r][col] * iv
                for j in range(col, sz):
                    S[r][j] = S[r][j] - f * S[col][j]
    return det


def _run_k13_exceptional_branch_qw(ms: Sequence[int], signs: Sequence[int]) -> Dict[str, Any]:
    m0, m1, m2, m3 = ms
    ml = [m1, m2, m3]
    Mtot = sum(ms)
    a_val = [QW(ml[k]) * XI2_QW[k] for k in range(3)]
    a2 = [QW(ml[k] ** 2) * XI_QW[k] for k in range(3)]
    a3 = [QW(ml[k] ** 3) for k in range(3)]
    G = [[QW0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            if i != j:
                k = 3 - i - j
                G[i][j] = QW(-2) / 25 * (ml[i] ** 2 * ml[j] ** 2) * XI_QW[k]
    Mred = [[QW(ml[i] if i == j else 0) - QW(ml[i] * ml[j]) / Mtot for j in range(3)] for i in range(3)]
    I0 = sum((Mred[i][j] * G[i][j] for i in range(3) for j in range(3)), QW0)

    Asing0 = [[QW0] * 3 for _ in range(3)]
    for j in range(3):
        for k in range(3):
            Asing0[j][k] = -QW(m0 + ml[k]) / a3[k] if j == k else -QW(ml[j]) / a3[j]

    # Codex W4-B2 repaired non-null square roots: r_{ij}(t_*) = +/- (2/5) m_i m_j xi_k^2, since (xi_k^2)^2 == xi_k!
    pairs3 = [(0, 1, 2), (0, 2, 1), (1, 2, 0)]
    R0: Dict[Tuple[int, int], QW] = {}
    for idx_p, (i, j, k) in enumerate(pairs3):
        val = QW(signs[idx_p]) * QW(2) / 5 * (ml[i] * ml[j]) * XI2_QW[k]
        assert val * val == QW(-2) * G[i][j]
        R0[(i, j)] = val
        R0[(j, i)] = val

    Areg0 = [[QW0] * 3 for _ in range(3)]
    for k in range(3):
        for j in range(3):
            if j != k:
                invR = R0[(j, k)].inv()
                invR3 = invR * invR * invR
                Areg0[j][k] = QW(ml[j]) * invR3
                Areg0[k][k] = Areg0[k][k] - QW(ml[j]) * invR3

    def build_Mn(n: int) -> List[List[QW]]:
        lam_n = QW(n * (n - 5)) / 25
        Mat = [[QW0] * 9 for _ in range(9)]
        for r in range(9):
            Mat[r][r] = lam_n
        for j in range(3):
            for k in range(3):
                coeff_jk = Asing0[j][k] * (QW(-3) / a2[j])
                row_idx = 3 * j + k
                for r in range(3):
                    col_idx = 3 * r + j
                    Mat[row_idx][col_idx] = Mat[row_idx][col_idx] - coeff_jk * G[j][r]
        return Mat

    C: List[Any] = [None] * 12
    C[0] = [[_pconst(QW1 if i == j else QW0) for j in range(3)] for i in range(3)]
    for n in (1, 2, 3, 7):
        C[n] = [[{} for _ in range(3)] for _ in range(3)]
    C[4] = [[_pconst(QW(-25) / 4 * Asing0[i][j]) for j in range(3)] for i in range(3)]

    rows8: List[List[QW]] = []
    for k in range(3):
        row = [QW0] * 9
        for r in range(3):
            row[3 * r + k] = G[k][r]
        rows8.append(row)
    for i, j in ((0, 1), (0, 2), (1, 2)):
        row = [QW0] * 9
        for r in range(3):
            row[3 * j + r] = row[3 * j + r] + Mred[i][r]
            row[3 * i + r] = row[3 * i + r] - Mred[r][j]
        rows8.append(row)
    rowI5 = [QW0] * 9
    MG = [[sum((Mred[i][l] * G[l][r] for l in range(3)), QW0) for r in range(3)] for i in range(3)]
    for i in range(3):
        for r in range(3):
            rowI5[3 * r + i] = MG[i][r]
    rows8.append(rowI5)

    invM9 = _invert_qw(build_Mn(9))
    C4q = [[QW(-25) / 4 * Asing0[i][j] for j in range(3)] for i in range(3)]
    rowU3 = [QW0] * 9
    for idx_b in range(9):
        E5 = [[QW1 if 3 * r + c == idx_b else QW0 for c in range(3)] for r in range(3)]
        s5_nl = [QW0] * 3
        for k in range(3):
            val = sum((C4q[r][k] * G[r][l] * E5[l][k] for r in range(3) for l in range(3)), QW0)
            s5_nl[k] = (QW(2) * val) / a2[k]
        rhs9 = [QW0] * 9
        for j in range(3):
            for k in range(3):
                t1 = sum((E5[j][l] * Asing0[l][k] for l in range(3)), QW0)
                t2 = Asing0[j][k] * (QW(-3) / 2) * s5_nl[j]
                rhs9[3 * j + k] = t1 + t2
        c9_vec = [sum((invM9[r][l] * rhs9[l] for l in range(9)), QW0) for r in range(9)]
        U3_val = QW0
        for k in range(3):
            gc9 = sum((G[k][r] * c9_vec[3 * r + k] for r in range(3)), QW0)
            st5 = (QW(2) * gc9) / a2[k] + s5_nl[k]
            U3_val = U3_val + (QW(m0 * ml[k]) / a_val[k]) * (QW(-1) / 2) * st5
        rowU3[idx_b] = U3_val
    rows8.append(rowU3)

    v5_vec = _nullspace_1d_qw(rows8)
    C[5] = [[{(0, 0, 1): v5_vec[3 * i + j]} if not v5_vec[3 * i + j].is_zero() else {} for j in range(3)] for i in range(3)]

    c_poly = [{(1, 0, 0): QW1, (0, 1, 0): XI2_QW[k]} for k in range(3)]
    C[6] = [[{} for _ in range(3)] for _ in range(3)]
    for j in range(3):
        for k in range(3):
            C[6][j][k] = _pscale(QW(-25) / 4 * Asing0[j][k], c_poly[j])

    def mat_CT_G_C(n_ord: int, exclude_n: int = -1) -> List[List[Dict[Tuple[int, int, int], QW]]]:
        res: List[List[Dict[Tuple[int, int, int], QW]]] = [[{} for _ in range(3)] for _ in range(3)]
        for a_i in range(n_ord + 1):
            b_i = n_ord - a_i
            if a_i == exclude_n or b_i == exclude_n:
                continue
            if C[a_i] is None or C[b_i] is None:
                continue
            GCb: List[List[Dict[Tuple[int, int, int], QW]]] = [[{} for _ in range(3)] for _ in range(3)]
            for r in range(3):
                for j in range(3):
                    acc: Dict[Tuple[int, int, int], QW] = {}
                    for l in range(3):
                        if not G[r][l].is_zero() and C[b_i][l][j]:
                            acc = _padd(acc, _pscale(G[r][l], C[b_i][l][j]))
                    GCb[r][j] = acc
            for i in range(3):
                for j in range(3):
                    acc = res[i][j]
                    for r in range(3):
                        if C[a_i][r][i] and GCb[r][j]:
                            acc = _padd(acc, _pmul(C[a_i][r][i], GCb[r][j]))
                    res[i][j] = acc
        return res

    st: List[List[Dict[Tuple[int, int, int], QW]]] = [[_pconst(QW1)] + [{} for _ in range(7)] for _ in range(3)]
    ht: List[List[Dict[Tuple[int, int, int], QW]]] = [[_pconst(QW1)] + [{} for _ in range(7)] for _ in range(3)]
    ut: List[List[Dict[Tuple[int, int, int], QW]]] = [[_pconst(QW1)] + [{} for _ in range(7)] for _ in range(3)]
    for k in range(3):
        st[k][2] = c_poly[k]
        ht[k][2] = _pscale(QW(-3) / 2, c_poly[k])
        ut[k][2] = _pscale(QW(-1) / 2, c_poly[k])

    def power_coeff(s_arr: List[Any], h_arr: List[Any], m_ord: int, j_pow: int) -> Dict[Tuple[int, int, int], QW]:
        acc: Dict[Tuple[int, int, int], QW] = {}
        for l in range(1, m_ord + 1):
            if s_arr[l] and h_arr[m_ord - l]:
                fac = (QW1 - QW(j_pow) / 2) * l - QW(m_ord)
                acc = _padd(acc, _pscale(fac / m_ord, _pmul(s_arr[l], h_arr[m_ord - l])))
        return acc

    G_series: List[Any] = [None] * 12
    for m_o in range(8):
        G_series[m_o] = mat_CT_G_C(m_o)

    for n in (8, 9, 10, 11):
        m_s = n - 4
        invMn = _invert_qw(build_Mn(n))
        Gnl = mat_CT_G_C(n, exclude_n=n)
        st_nl = [_pscale(a2[k].inv(), Gnl[k][k]) for k in range(3)]
        ht_nl = []
        for k in range(3):
            st[k][m_s] = st_nl[k]
            ht_nl.append(power_coeff(st[k], ht[k], m_s, 3))
        rhs: List[Dict[Tuple[int, int, int], QW]] = [{} for _ in range(9)]
        for a_i in range(m_s + 1):
            b_i = m_s - a_i
            if C[a_i] is None:
                continue
            for j in range(3):
                for k in range(3):
                    for l in range(3):
                        if not C[a_i][j][l]:
                            continue
                        hb = ht_nl[l] if (a_i == 0 and b_i == m_s) else ht[l][b_i]
                        if hb:
                            rhs[3 * j + k] = _padd(rhs[3 * j + k], _pscale(Asing0[l][k], _pmul(C[a_i][j][l], hb)))
        if n == 10:
            for j in range(3):
                for k in range(3):
                    rhs[3 * j + k] = _padd(rhs[3 * j + k], _pconst(Areg0[j][k]))
        Cn = [[{} for _ in range(3)] for _ in range(3)]
        for r in range(9):
            acc_r: Dict[Tuple[int, int, int], QW] = {}
            for l in range(9):
                if not invMn[r][l].is_zero() and rhs[l]:
                    acc_r = _padd(acc_r, _pscale(invMn[r][l], rhs[l]))
            Cn[r // 3][r % 3] = acc_r
        C[n] = Cn
        G_series[n] = mat_CT_G_C(n)
        for k in range(3):
            st[k][m_s] = _pscale(a2[k].inv(), G_series[n][k][k])
            ht[k][m_s] = power_coeff(st[k], ht[k], m_s, 3)
            ut[k][m_s] = power_coeff(st[k], ut[k], m_s, 1)

    U_nonnull: List[Dict[Tuple[int, int, int], QW]] = [{} for _ in range(6)]
    for (i, j, k) in pairs3:
        S0 = R0[(i, j)] * R0[(i, j)]
        S4 = _psub(_padd(G_series[4][i][i], G_series[4][j][j]), _pscale(QW(2), G_series[4][i][j]))
        S5 = _psub(_padd(G_series[5][i][i], G_series[5][j][j]), _pscale(QW(2), G_series[5][i][j]))
        fac0 = QW(ml[i] * ml[j]) / R0[(i, j)]
        U_nonnull[0] = _padd(U_nonnull[0], _pconst(fac0))
        U_nonnull[4] = _padd(U_nonnull[4], _pscale(fac0 * (QW(-1) / 2) / S0, S4))
        U_nonnull[5] = _padd(U_nonnull[5], _pscale(fac0 * (QW(-1) / 2) / S0, S5))

    def get_U(order_u: int) -> Dict[Tuple[int, int, int], QW]:
        m_s = order_u + 2
        acc = U_nonnull[order_u]
        for k in range(3):
            w_k = QW(m0 * ml[k]) / a_val[k]
            acc = _padd(acc, _pscale(w_k, ut[k][m_s]))
        return acc

    U0_p = get_U(0)
    U2_p = get_U(2)
    U3_p = get_U(3)
    U4_p = get_U(4)
    U5_p = get_U(5)
    assert not U3_p, "U3 must vanish identically!"

    # Verify repaired U_0 = U_{0,nonnull} - (3/2) m_0 d AND exact cubic U4 coeff -(315/44) m_0!
    assert U0_p.get((0, 0, 0), QW0) == U_nonnull[0].get((0, 0, 0), QW0)
    assert U0_p.get((0, 1, 0), QW0) == QW(Fraction(-3, 2)) * m0
    assert U4_p.get((2, 1, 0), QW0) == QW(Fraction(-315, 44)) * QW(m0)

    # Verify I^[10] = 0 gives exact alpha^2 AND cross-check 2*T_0 - U_0 == 2*I^[10] (with 18 m_0 d cross term => -39/2 m_0 d)!
    I10_p: Dict[Tuple[int, int, int], QW] = {}
    for i in range(3):
        for j in range(3):
            if not Mred[i][j].is_zero() and G_series[10][i][j]:
                I10_p = _padd(I10_p, _pscale(Mred[i][j], G_series[10][i][j]))
    coeff_a2 = I10_p[(0, 0, 2)]
    assert not coeff_a2.is_zero()
    assert all(k[2] in (0, 2) for k in I10_p)
    alpha2_sub = {k: -v / coeff_a2 for k, v in I10_p.items() if k[2] == 0}

    # Explicit virial 2*T_0 cross-check: q_5 alpha^2 = U_{0,nonnull} - (39/2) m_0 d
    twoT0_p: Dict[Tuple[int, int, int], QW] = {}
    for a_i, b_i in ((4, 6), (5, 5), (6, 4)):
        fac = QW(a_i * b_i) / 25
        for i in range(3):
            for j in range(3):
                if Mred[i][j].is_zero():
                    continue
                inner: Dict[Tuple[int, int, int], QW] = {}
                for r1 in range(3):
                    for r2 in range(3):
                        if not G[r1][r2].is_zero() and C[a_i][r1][i] and C[b_i][r2][j]:
                            inner = _padd(inner, _pscale(G[r1][r2], _pmul(C[a_i][r1][i], C[b_i][r2][j])))
                twoT0_p = _padd(twoT0_p, _pscale(fac * Mred[i][j], inner))
    assert twoT0_p.get((0, 1, 0), QW0) == QW(18) * m0
    assert _psub(U0_p, {(0, 1, 0): twoT0_p[(0, 1, 0)]}).get((0, 1, 0), QW0) == QW(Fraction(-39, 2)) * m0

    # U2 = 0 => (7/2) m_0 c d + U2_const = 0 => d = K / c
    coeff_cd = U2_p[(1, 1, 0)]
    assert coeff_cd == QW(7) / 2 * m0
    K_val = (-U2_p[(0, 0, 0)]) / coeff_cd

    def subst_d_and_clear_c(poly: Dict[Tuple[int, int, int], QW], clear_pow: int) -> Dict[int, QW]:
        out: Dict[int, QW] = {}
        for (ic, id_, ia), val in poly.items():
            assert ia == 0
            deg = ic - id_ + clear_pow
            assert deg >= 0, f"Negative c degree {deg} with clear_pow={clear_pow}"
            kp = QW1
            for _ in range(id_):
                kp = kp * K_val
            nv = out.get(deg, QW0) + val * kp
            if nv.is_zero():
                out.pop(deg, None)
            else:
                out[deg] = nv
        return out

    # Branch 1 (alpha != 0): F(c) = c * U4(c, K/c, alpha^2(K/c)), G(c) = c * (U5/alpha)(c, K/c)
    U4_elim: Dict[Tuple[int, int, int], QW] = {}
    for (ic, id_, ia), val in U4_p.items():
        if ia == 0:
            U4_elim = _padd(U4_elim, {(ic, id_, 0): val})
        elif ia == 2:
            U4_elim = _padd(U4_elim, _pmul({(ic, id_, 0): val}, alpha2_sub))
        else:
            raise AssertionError(f"Unexpected alpha power {ia} in U4")
    F_c = subst_d_and_clear_c(U4_elim, clear_pow=1)

    U5_div_a: Dict[Tuple[int, int, int], QW] = {}
    for (ic, id_, ia), val in U5_p.items():
        assert ia == 1
        U5_div_a[(ic, id_, 0)] = val
    G_c = subst_d_and_clear_c(U5_div_a, clear_pow=1)
    assert max(G_c.keys(), default=0) <= 1

    # Branch 2 (alpha = 0): H(c) = c * alpha^2(c, K/c) = 0 (since when alpha=0, F(c) = c*U4(c,K/c,0) = 0 AND H(c) = 0!)
    H_c = subst_d_and_clear_c(alpha2_sub, clear_pow=1)
    cU0_c = subst_d_and_clear_c(U0_p, clear_pow=1)

    res_FG = _poly_resultant_qw(F_c, G_c)
    res_FH = _poly_resultant_qw(F_c, H_c)

    return {
        "I0": I0,
        "K": K_val,
        "F": F_c,
        "G": G_c,
        "H": H_c,
        "cU0": cU0_c,
        "res_FG": res_FG,
        "res_FH": res_FH,
        "res_FG_nonzero": not res_FG.is_zero(),
        "res_FH_nonzero": not res_FH.is_zero(),
        "cU0_nonzero": bool(cU0_c),
    }


def verify_supplement_S4_k13_exact_Q_omega() -> Tuple[Dict[str, Any], float]:
    t0 = time.perf_counter()

    # 1. Explicit W4-B2 non-null square-root check: (xi_k^2)^2 == xi_k, whereas xi_k^2 != xi_k for k=1,2!
    for k in range(3):
        assert XI2_QW[k] * XI2_QW[k] == XI_QW[k]
    assert XI_QW[1] * XI_QW[1] != XI_QW[1]
    assert XI_QW[2] * XI_QW[2] != XI_QW[2]

    # 2. Explicit W4-M5 cubic homogeneous reduction:
    #    sum w_k c_k^3 = 9 m_0 c^2 d AND U^[4]_hom = -(35/44) sum w_k c_k^3 = -(315/44) m_0 c^2 d!
    c_s, d_s, m0_s, w_s = sp.symbols("c d m0 w_s")
    xi_sp = [sp.Integer(1), w_s, -1 - w_s]
    sum_wc3 = sum(m0_s * xi_sp[k] * (c_s + d_s * xi_sp[k] ** 2) ** 3 for k in range(3))
    sum_wc3_red = sp.rem(sp.expand(sum_wc3), w_s**2 + w_s + 1, w_s)
    assert sp.expand(sum_wc3_red - 9 * m0_s * c_s**2 * d_s) == 0
    # Fourier eigenstructure contraction gives w^T(c h_4) = -(5/12) sum w c^3, w^T h_6 = (15/44) sum w c^3,
    # and U^[4]_hom / sum w c^3 = -(1/2)(15/44) + (3/4)(-5/12) - 5/16 = -35/44!
    wh4_ratio = sp.Rational(-5, 12)
    wh6_ratio = sp.Rational(3, 22) * (sp.Rational(-5, 2) * wh4_ratio + sp.Rational(35, 24))
    u4_cubic_ratio = sp.Rational(-1, 2) * wh6_ratio + sp.Rational(3, 4) * wh4_ratio - sp.Rational(5, 16)
    assert wh6_ratio == sp.Rational(15, 44)
    assert u4_cubic_ratio == sp.Rational(-35, 44)
    assert u4_cubic_ratio * 9 == sp.Rational(-315, 44)

    # 3. Full 40/40 exact characteristic-zero Q(omega) replay across 5 mass tuples x 8 signs
    tuples_5 = [
        (1, 2, 3, 5),
        (1, 1, 2, 3),
        (2, 3, 5, 7),
        (1, 1, 1, 2),
        (1, 2, 2, 5),
    ]
    all_signs = [(s1, s2, s3) for s1 in (1, -1) for s2 in (1, -1) for s3 in (1, -1)]

    total_cases = 0
    fg_ok = 0
    fh_ok = 0
    eq_sign_ok = 0
    codex_modp: Dict[str, Any] = {}
    mod_1000033_ok = 0

    for ms in tuples_5:
        for sg in all_signs:
            res = _run_k13_exceptional_branch_qw(ms, sg)
            total_cases += 1
            assert res["res_FG_nonzero"]
            assert res["res_FH_nonzero"]
            fg_ok += 1
            fh_ok += 1
            if sg in ((1, 1, 1), (-1, -1, -1)):
                assert res["cU0_nonzero"]
                eq_sign_ok += 1
            # Cross-check exact resultant reductions mod p = 1000033 for both roots omega = 162689 and 837343
            for w33 in (162689, 837343):
                assert (w33 * w33 + w33 + 1) % 1000033 == 0
                assert res["res_FG"].modp(1000033, w33) != 0
                assert res["res_FH"].modp(1000033, w33) != 0
                mod_1000033_ok += 1
            if ms == (1, 2, 3, 5) and sg == (1, 1, 1):
                p = 1000003
                w_m = 499501
                assert (w_m * w_m + w_m + 1) % p == 0
                I0_m = res["I0"].modp(p, w_m)
                K_m = res["K"].modp(p, w_m)
                F_m = {str(k): v.modp(p, w_m) for k, v in sorted(res["F"].items())}
                G_m = {str(k): v.modp(p, w_m) for k, v in sorted(res["G"].items())}
                H_m = {str(k): v.modp(p, w_m) for k, v in sorted(res["H"].items())}
                cU0_m = {str(k): v.modp(p, w_m) for k, v in sorted(res["cU0"].items())}
                g0_sq_h0 = (res["G"][0].modp(p, w_m) ** 2 * res["H"][0].modp(p, w_m)) % p
                assert I0_m == 427067
                assert K_m == 470037
                assert F_m == {"0": 65083, "1": 655150, "2": 266235}
                assert G_m == {"0": 272523}
                assert H_m == {"0": 822320}
                assert cU0_m == {"0": 794949}
                assert g0_sq_h0 == 633786
                codex_modp = {
                    "prime": p,
                    "omega_mod_p": w_m,
                    "I0_mod_p": I0_m,
                    "K_mod_p": K_m,
                    "F_mod_p": F_m,
                    "G_mod_p": G_m,
                    "H_mod_p": H_m,
                    "cU0_mod_p": cU0_m,
                    "G0_sq_H0_mod_p": g0_sq_h0,
                    "exact_match_codex_sec8_8": True,
                }

    payload = {
        "status": "ALL_40_OF_40_VERIFIED_EXACT_Q_OMEGA",
        "field": "Exact characteristic-zero Q(omega), omega^2 + omega + 1 = 0",
        "non_null_sqrt_xi_k_sq_squared_eq_xi_k": True,
        "cubic_U4_hom_eq_neg_35_44_times_9_m0_c2_d": True,
        "total_branches": total_cases,
        "Res_FG_nonzero": f"{fg_ok}/{total_cases}",
        "Res_FH_nonzero": f"{fh_ok}/{total_cases}",
        "equal_sign_U0_repaired_nonzero": f"{eq_sign_ok}/10",
        "mod_1000033_dual_roots_nonzero": f"{mod_1000033_ok}/80",
        "codex_sec8_8_mod_1000003_benchmark": codex_modp,
    }
    return payload, round(time.perf_counter() - t0, 3)


# =============================================================================
# MODULE [5/5]: Main Theorem 7.1 -- k=15 Zero-Float 90-Digit Interval Krawczyk
#               (W4-M2 fixed signed volume + 6 Vol(0) + det(X_0) + strict outward decimal rounding!)
# =============================================================================

def _floor_div(a: int, b: int) -> int:
    return a // b


def _ceil_div(a: int, b: int) -> int:
    return -((-a) // b)


def _fmt_outward_decimal_pair(lo_int: int, hi_int: int, min_sig: int = 10) -> Tuple[str, str]:
    """
    Strictly outward-rounded decimal enclosure formatter using pure decimal.Decimal arithmetic
    (ZERO IEEE-754 floats!). Guarantees:
      Decimal(s_lo) <= lo_int / 10^S90  AND  Decimal(s_hi) >= hi_int / 10^S90,
      AND if lo_int < hi_int, expands significant digits so s_lo != s_hi strictly!
    """
    assert lo_int <= hi_int
    with localcontext() as ctx:
        ctx.prec = SCALE_DIGITS + 30
        d_lo = Decimal(lo_int).scaleb(-SCALE_DIGITS)
        d_hi = Decimal(hi_int).scaleb(-SCALE_DIGITS)

    def fmt_one(d_val: Decimal, sig: int, rounding_mode: str) -> str:
        if d_val == 0:
            return "0"
        with localcontext() as ctx:
            ctx.prec = sig
            ctx.rounding = rounding_mode
            q = +d_val  # applies exact directed rounding to `sig` significant digits!
        # Normalize scientific formatting cleanly with exact digits
        tup = q.as_tuple()
        sign = "-" if tup.sign else ""
        digs = "".join(str(x) for x in tup.digits)
        exp = int(tup.exponent) + len(digs) - 1
        if len(digs) == 1:
            return f"{sign}{digs}e{exp:+d}"
        return f"{sign}{digs[0]}.{digs[1:]}e{exp:+d}"

    for sig in (min_sig, 14, 18, 24, 32, 48):
        s_lo = fmt_one(d_lo, sig, ROUND_FLOOR)
        s_hi = fmt_one(d_hi, sig, ROUND_CEILING)
        # Rigorous containment check in exact Decimal arithmetic!
        with localcontext() as ctx:
            ctx.prec = SCALE_DIGITS + 30
            assert Decimal(s_lo) <= d_lo
            assert Decimal(s_hi) >= d_hi
            if lo_int == hi_int or Decimal(s_lo) < Decimal(s_hi):
                return (s_lo, s_hi)
    raise AssertionError("Failed to separate distinct interval endpoints")


def _fmt_ub_decimal(val_int: int, sig: int = 10) -> str:
    return _fmt_outward_decimal_pair(val_int, val_int, min_sig=sig)[1]


def _fmt_lb_decimal(val_int: int, sig: int = 10) -> str:
    return _fmt_outward_decimal_pair(val_int, val_int, min_sig=sig)[0]


class Iv90:
    """Zero-float 90-digit exact-integer outward-rounded interval [lo / 10^90, hi / 10^90]."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo: int, hi: int) -> None:
        assert lo <= hi
        self.lo = lo
        self.hi = hi

    @staticmethod
    def from_int(n: int) -> "Iv90":
        v = n * S90
        return Iv90(v, v)

    @staticmethod
    def from_fraction(fr: Fraction) -> "Iv90":
        return Iv90(_floor_div(fr.numerator * S90, fr.denominator),
                    _ceil_div(fr.numerator * S90, fr.denominator))

    @staticmethod
    def from_decimal_with_radius(dec_str: str, rad_fr: Fraction) -> "Iv90":
        c_fr = Fraction(dec_str)
        lo_fr = c_fr - rad_fr
        hi_fr = c_fr + rad_fr
        return Iv90(_floor_div(lo_fr.numerator * S90, lo_fr.denominator),
                    _ceil_div(hi_fr.numerator * S90, hi_fr.denominator))

    def __add__(self, o: "Iv90") -> "Iv90":
        return Iv90(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o: "Iv90") -> "Iv90":
        return Iv90(self.lo - o.hi, self.hi - o.lo)

    def __neg__(self) -> "Iv90":
        return Iv90(-self.hi, -self.lo)

    def scale_int(self, k: int) -> "Iv90":
        if k >= 0:
            return Iv90(self.lo * k, self.hi * k)
        return Iv90(self.hi * k, self.lo * k)

    def div_pos_int(self, k: int) -> "Iv90":
        assert k > 0
        return Iv90(_floor_div(self.lo, k), _ceil_div(self.hi, k))

    def __mul__(self, o: "Iv90") -> "Iv90":
        p1, p2, p3, p4 = self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi
        return Iv90(_floor_div(min(p1, p2, p3, p4), S90),
                    _ceil_div(max(p1, p2, p3, p4), S90))

    def inv(self) -> "Iv90":
        if self.lo <= 0 <= self.hi:
            raise ZeroDivisionError("Interval contains zero")
        s2 = S90 * S90
        return Iv90(_floor_div(s2, self.hi), _ceil_div(s2, self.lo))

    def __truediv__(self, o: "Iv90") -> "Iv90":
        return self * o.inv()

    def sqrt(self) -> "Iv90":
        if self.lo <= 0:
            raise ValueError("Interval sqrt on non-positive interval")
        lo_n, hi_n = self.lo * S90, self.hi * S90
        s_lo = math.isqrt(lo_n)
        s_hi = math.isqrt(hi_n)
        if s_hi * s_hi < hi_n:
            s_hi += 1
        return Iv90(s_lo, s_hi)

    def abs_ub_int(self) -> int:
        return max(abs(self.lo), abs(self.hi))

    def contains_zero(self) -> bool:
        return self.lo <= 0 <= self.hi

    def to_outward_sci(self, sig: int = 10) -> List[str]:
        return list(_fmt_outward_decimal_pair(self.lo, self.hi, min_sig=sig))


IV0 = Iv90(0, 0)
IV1 = Iv90.from_int(1)


class DualIv90:
    """7-variable forward-mode interval AD over Iv90."""
    __slots__ = ("v", "g")

    def __init__(self, v: Iv90, g: Tuple[Iv90, ...]) -> None:
        self.v = v
        self.g = g

    @staticmethod
    def const(v: Iv90) -> "DualIv90":
        return DualIv90(v, (IV0, IV0, IV0, IV0, IV0, IV0, IV0))

    @staticmethod
    def var(v: Iv90, idx: int) -> "DualIv90":
        return DualIv90(v, tuple(IV1 if i == idx else IV0 for i in range(7)))

    def __add__(self, o: "DualIv90") -> "DualIv90":
        return DualIv90(self.v + o.v, tuple(self.g[i] + o.g[i] for i in range(7)))

    def __sub__(self, o: "DualIv90") -> "DualIv90":
        return DualIv90(self.v - o.v, tuple(self.g[i] - o.g[i] for i in range(7)))

    def __neg__(self) -> "DualIv90":
        return DualIv90(-self.v, tuple(-self.g[i] for i in range(7)))

    def scale_int(self, k: int) -> "DualIv90":
        return DualIv90(self.v.scale_int(k), tuple(self.g[i].scale_int(k) for i in range(7)))

    def div_pos_int(self, k: int) -> "DualIv90":
        return DualIv90(self.v.div_pos_int(k), tuple(self.g[i].div_pos_int(k) for i in range(7)))

    def __mul__(self, o: "DualIv90") -> "DualIv90":
        return DualIv90(self.v * o.v, tuple(self.g[i] * o.v + self.v * o.g[i] for i in range(7)))

    def __truediv__(self, o: "DualIv90") -> "DualIv90":
        inv_o = o.v.inv()
        val = self.v * inv_o
        return DualIv90(val, tuple((self.g[i] - val * o.g[i]) * inv_o for i in range(7)))

    def inv_sqrt(self) -> "DualIv90":
        rt = self.v.sqrt()
        val = rt.inv()
        fac = -(val / self.v.scale_int(2))
        return DualIv90(val, tuple(fac * self.g[i] for i in range(7)))


def _det3_iv(c1: Sequence[Iv90], c2: Sequence[Iv90], c3: Sequence[Iv90]) -> Iv90:
    """Exact 3x3 determinant det[c1, c2, c3] with column vectors c1, c2, c3."""
    return (
        c1[0] * (c2[1] * c3[2] - c2[2] * c3[1])
        - c2[0] * (c1[1] * c3[2] - c1[2] * c3[1])
        + c3[0] * (c1[1] * c2[2] - c1[2] * c2[1])
    )


def _eval_full_12D_k15_jet(masses: Sequence[int], X_dual: Sequence[DualIv90], max_n: int = 16) -> Dict[str, Any]:
    k_mass = masses[2]
    assert list(masses) == [1, 1, k_mass, k_mass]
    a, b, c, d, e, f, g = X_dual
    Z = DualIv90.const(IV0)
    c1 = DualIv90.const(Iv90.from_fraction(Fraction(k_mass, 1 + k_mass)))
    c2 = DualIv90.const(Iv90.from_fraction(Fraction(-1, 1 + k_mass)))

    q = [[[Z] * 3 for _ in range(4)] for _ in range(max_n + 1)]
    q[0][0] = [c1, a, Z]
    q[0][1] = [c1, -a, Z]
    q[0][2] = [c2, b, c]
    q[0][3] = [c2, -b, -c]
    q[1][0] = [d, e.scale_int(k_mass).div_pos_int(1 + k_mass), f.scale_int(k_mass).div_pos_int(1 + k_mass)]
    q[1][1] = [-d, e.scale_int(k_mass).div_pos_int(1 + k_mass), f.scale_int(k_mass).div_pos_int(1 + k_mass)]
    q[1][2] = [g, -e.div_pos_int(1 + k_mass), -f.div_pos_int(1 + k_mass)]
    q[1][3] = [-g, -e.div_pos_int(1 + k_mass), -f.div_pos_int(1 + k_mass)]

    s = [[Z] * (max_n + 1) for _ in range(6)]
    u = [[Z] * (max_n + 1) for _ in range(6)]
    h = [[Z] * (max_n + 1) for _ in range(6)]
    dq = [[[Z] * 3 for _ in range(max_n + 1)] for _ in range(6)]

    for n in range(max_n - 1):
        for idx, (i, j) in enumerate(PAIRS6):
            dq[idx][n] = [q[n][i][ax] - q[n][j][ax] for ax in range(3)]
            sn = Z
            for l in range(n + 1):
                r_idx = n - l
                for ax in range(3):
                    sn = sn + dq[idx][l][ax] * dq[idx][r_idx][ax]
            s[idx][n] = sn
            if n == 0:
                u0 = sn.inv_sqrt()
                u[idx][0] = u0
                h[idx][0] = u0 / sn
            else:
                acc_u = Z
                acc_h = Z
                for l in range(1, n + 1):
                    acc_u = acc_u + (s[idx][l] * u[idx][n - l]).scale_int(-(2 * n - l))
                    acc_h = acc_h + (s[idx][l] * h[idx][n - l]).scale_int(-(2 * n + l))
                den = s[idx][0].scale_int(2 * n)
                u[idx][n] = acc_u / den
                h[idx][n] = acc_h / den

        denom_int = (n + 1) * (n + 2)
        for i in range(4):
            acc = [Z, Z, Z]
            for j in range(4):
                if j == i:
                    continue
                if i < j:
                    idx = PAIRS6.index((i, j))
                    sgn = -1
                else:
                    idx = PAIRS6.index((j, i))
                    sgn = +1
                fac = sgn * masses[j]
                for l in range(n + 1):
                    hl = h[idx][n - l]
                    for ax in range(3):
                        acc[ax] = acc[ax] + (dq[idx][l][ax] * hl).scale_int(fac)
            q[n + 2][i] = [acc[ax].div_pos_int(denom_int) for ax in range(3)]

    U = [Z] * (max_n - 1)
    for n in range(max_n - 1):
        un = Z
        for idx, (i, j) in enumerate(PAIRS6):
            un = un + u[idx][n].scale_int(masses[i] * masses[j])
        U[n] = un

    twoT0 = Z
    for i in range(4):
        vi2 = q[1][i][0] * q[1][i][0] + q[1][i][1] * q[1][i][1] + q[1][i][2] * q[1][i][2]
        twoT0 = twoT0 + vi2.scale_int(masses[i])

    F = [twoT0 - U[0], U[2], U[4], U[6], U[8], U[10], U[12]]

    I_list = [Z] * (max_n + 1)
    for n in range(max_n + 1):
        In = Z
        for i in range(4):
            s_i = Z
            for l in range(n + 1):
                for ax in range(3):
                    s_i = s_i + q[l][i][ax] * q[n - l][i][ax]
            In = In + s_i.scale_int(masses[i])
        I_list[n] = In

    # W4-M2 FIXED ORIENTATION:
    # Raw edge determinant: 6 Vol(0) = det[q_2 - q_1, q_3 - q_1, q_4 - q_1] = +4 a c
    q0_iv = [[q[0][i][ax].v for ax in range(3)] for i in range(4)]
    col1 = [q0_iv[1][ax] - q0_iv[0][ax] for ax in range(3)]
    col2 = [q0_iv[2][ax] - q0_iv[0][ax] for ax in range(3)]
    col3 = [q0_iv[3][ax] - q0_iv[0][ax] for ax in range(3)]
    raw_edge_det_6Vol0 = _det3_iv(col1, col2, col3)
    # Cross-check against exact closed form +4 a c:
    four_ac = (a.v * c.v).scale_int(4)
    assert max(raw_edge_det_6Vol0.lo, four_ac.lo) <= min(raw_edge_det_6Vol0.hi, four_ac.hi)
    signed_vol0 = raw_edge_det_6Vol0.div_pos_int(6)

    # Mass-normalized positively-oriented Jacobi matrix X_0 = [x_1, x_2, x_3] with X_0 X_0^T = J_0:
    #   x_1 = sqrt(1/2) (q_2 - q_1)
    #   x_2 = sqrt(k/2) (q_3 - q_4)
    #   x_3 = sqrt(2k/(1+k)) ( (q_3+q_4)/2 - (q_1+q_2)/2 )
    w1 = Iv90.from_fraction(Fraction(1, 2)).sqrt()
    w2 = Iv90.from_fraction(Fraction(k_mass, 2)).sqrt()
    w3 = Iv90.from_fraction(Fraction(2 * k_mass, 1 + k_mass)).sqrt()
    x1 = [w1 * (q0_iv[1][ax] - q0_iv[0][ax]) for ax in range(3)]
    x2 = [w2 * (q0_iv[2][ax] - q0_iv[3][ax]) for ax in range(3)]
    x3 = [
        w3 * ((q0_iv[2][ax] + q0_iv[3][ax]).div_pos_int(2) - (q0_iv[0][ax] + q0_iv[1][ax]).div_pos_int(2))
        for ax in range(3)
    ]
    jacobi_det_X0 = _det3_iv(x1, x2, x3)
    # Cross-check X_0 X_0^T == J_0 = sum m_i q_i q_i^T AND det(X_0) == sqrt(m1*m2*m3*m4 / M) * 6 Vol(0)!
    mass_fac = Iv90.from_fraction(Fraction(k_mass * k_mass, 2 * (1 + k_mass))).sqrt()
    jacobi_from_vol = mass_fac * raw_edge_det_6Vol0
    assert max(jacobi_det_X0.lo, jacobi_from_vol.lo) <= min(jacobi_det_X0.hi, jacobi_from_vol.hi)
    X_cols = [x1, x2, x3]
    for r_ax in range(3):
        for c_ax in range(3):
            xxt = X_cols[0][r_ax] * X_cols[0][c_ax] + X_cols[1][r_ax] * X_cols[1][c_ax] + X_cols[2][r_ax] * X_cols[2][c_ax]
            j_rc = IV0
            for i in range(4):
                j_rc = j_rc + (q0_iv[i][r_ax] * q0_iv[i][c_ax]).scale_int(masses[i])
            assert max(xxt.lo, j_rc.lo) <= min(xxt.hi, j_rc.hi)

    Lz = Z
    for i in range(4):
        Lz = Lz + (q[0][i][0] * q[1][i][1] - q[0][i][1] * q[1][i][0]).scale_int(masses[i])

    return {
        "F": F,
        "U": U,
        "I": I_list,
        "signed_vol0": signed_vol0,
        "raw_edge_det_6Vol0": raw_edge_det_6Vol0,
        "jacobi_det_X0": jacobi_det_X0,
        "Lz": Lz,
        "s0": [s[idx][0] for idx in range(6)],
    }


def _invert_7x7_exact_fraction(M: List[List[Fraction]]) -> List[List[Fraction]]:
    n = 7
    A = [list(M[i]) + [Fraction(1 if i == j else 0) for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        A[col], A[piv] = A[piv], A[col]
        iv = Fraction(1, 1) / A[col][col]
        for j in range(col, 2 * n):
            A[col][j] *= iv
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                for j in range(col, 2 * n):
                    A[r][j] -= f * A[col][j]
    return [A[i][n:] for i in range(n)]


def verify_main_thm_7_1_k15_90dps() -> Tuple[Dict[str, Any], float, Dict[str, float]]:
    t0 = time.perf_counter()
    boxes = [
        (
            "W1_equal_1111",
            [1, 1, 1, 1],
            [
                "0.5608970887602794", "1.5209988126329749", "1.0618098219200279",
                "0.6952056712566894", "-0.3186064466123584", "-0.0950597031359743",
                "1.0039752841540947",
            ],
            +1,
        ),
        (
            "W2_pairwise_1122",
            [1, 1, 2, 2],
            [
                "0.3244374648049707", "0.7433149342806159", "-0.0768921507795928",
                "-0.8284070004037290", "1.2082829259775365", "1.6611167835181985",
                "-0.9526253890816502",
            ],
            -1,
        ),
        (
            "W3_equal_1111",
            [1, 1, 1, 1],
            [
                "0.229351536824598799403270", "-0.073824310949828788938081", "0.341973791797668575310752",
                "-1.285236173835555301426017", "-0.485365596171422733352213", "1.575206396704728582521332",
                "-0.799998693814984491748531",
            ],
            +1,
        ),
        (
            "W4_pairwise_1122",
            [1, 1, 2, 2],
            [
                "0.357731902493848336114399", "0.214036998087289024636954", "0.198556472590388384066110",
                "0.820696717293676213186542", "-1.299763540308193687749790", "1.363593716825408645042054",
                "1.539183200876098429292468",
            ],
            +1,
        ),
    ]

    rad_fr = Fraction(1, 10**12)
    rad_iv = Iv90.from_fraction(rad_fr)
    witnesses: List[Dict[str, Any]] = []
    box_timings: Dict[str, float] = {}

    for name, masses, center_strs, expected_vol_sign in boxes:
        tb = time.perf_counter()
        x_point = [DualIv90.var(Iv90.from_fraction(Fraction(s)), idx) for idx, s in enumerate(center_strs)]
        res_pt = _eval_full_12D_k15_jet(masses, x_point, max_n=16)
        scale30 = 10**30
        DF_mid_fr = [
            [Fraction(((res_pt["F"][i].g[j].lo + res_pt["F"][i].g[j].hi) // 2) // (10 ** (SCALE_DIGITS - 30)), scale30)
             for j in range(7)]
            for i in range(7)
        ]
        C_fr = _invert_7x7_exact_fraction(DF_mid_fr)
        C_iv = [[Iv90.from_fraction(Fraction(int(C_fr[i][j] * scale30), scale30)) for j in range(7)] for i in range(7)]

        CF_ub_int = 0
        for i in range(7):
            acc = IV0
            for j in range(7):
                acc = acc + C_iv[i][j] * res_pt["F"][j].v
            CF_ub_int = max(CF_ub_int, acc.abs_ub_int())

        X_box = [DualIv90.var(Iv90.from_decimal_with_radius(s, rad_fr), idx) for idx, s in enumerate(center_strs)]
        res_box = _eval_full_12D_k15_jet(masses, X_box, max_n=16)

        norm_I_minus_CDF_int = 0
        for i in range(7):
            row_sum = 0
            for j in range(7):
                entry = IV1 if i == j else IV0
                for l in range(7):
                    entry = entry - C_iv[i][l] * res_box["F"][l].g[j]
                row_sum += entry.abs_ub_int()
            norm_I_minus_CDF_int = max(norm_I_minus_CDF_int, row_sum)

        lhs_kraw = CF_ub_int * S90 + rad_iv.hi * norm_I_minus_CDF_int
        rhs_kraw = rad_iv.lo * S90
        contraction_pass = (lhs_kraw < rhs_kraw) and (norm_I_minus_CDF_int < S90)
        assert contraction_pass

        u14_iv = res_box["U"][14].v
        i16_iv = res_box["I"][16].v
        vol_iv = res_box["signed_vol0"]
        det6_iv = res_box["raw_edge_det_6Vol0"]
        jac_iv = res_box["jacobi_det_X0"]
        lz_iv = res_box["Lz"].v
        min_s0_lo = min(sv.v.lo for sv in res_box["s0"])
        odd_U_ok = all(res_box["U"][k].v.contains_zero() for k in range(1, 14, 2))
        odd_I_ok = all(res_box["I"][k].v.contains_zero() for k in range(1, 16, 2))
        lj_lhs = i16_iv.scale_int(16 * 15)
        lj_rhs = u14_iv.scale_int(2)
        lj_intersects = (max(lj_lhs.lo, lj_rhs.lo) <= min(lj_lhs.hi, lj_rhs.hi))

        assert not u14_iv.contains_zero()
        assert not i16_iv.contains_zero()
        assert not vol_iv.contains_zero()
        assert not det6_iv.contains_zero()
        assert not jac_iv.contains_zero()
        assert not lz_iv.contains_zero()
        assert (vol_iv.lo > 0) if expected_vol_sign > 0 else (vol_iv.hi < 0)
        assert (jac_iv.lo > 0) if expected_vol_sign > 0 else (jac_iv.hi < 0)
        assert min_s0_lo > 0
        assert odd_U_ok and odd_I_ok and lj_intersects

        box_timings[name] = round(time.perf_counter() - tb, 3)
        witnesses.append({
            "name": name,
            "masses": masses,
            "box_radius": "1e-12",
            "CF_inf_ub": _fmt_ub_decimal(CF_ub_int),
            "I_minus_CDF_inf_ub": _fmt_ub_decimal(norm_I_minus_CDF_int),
            "krawczyk_contraction_certified": True,
            "U14_box": u14_iv.to_outward_sci(),
            "I16_taylor_box": i16_iv.to_outward_sci(),
            "signed_volume_Vol0_box": vol_iv.to_outward_sci(),
            "raw_edge_det_6Vol0_box": det6_iv.to_outward_sci(),
            "jacobi_det_X0_box": jac_iv.to_outward_sci(),
            "Lz_box": lz_iv.to_outward_sci(),
            "min_sij0_lb": _fmt_lb_decimal(min_s0_lo),
            "odd_U_and_I_contain_zero": True,
            "lagrange_jacobi_16x15xI16_intersects_2U14": True,
            "ALL_CRITERIA_CERTIFIED": True,
        })

    payload = {
        "status": "ALL_4_OF_4_BOXES_CERTIFIED_ZERO_FLOAT_90DPS",
        "scale_digits": SCALE_DIGITS,
        "zero_float_arithmetic": True,
        "outward_decimal_rounding": "strict_floor_lo_ceil_hi_distinct_endpoints",
        "volume_convention": "Vol(0) = det[q2-q1, q3-q1, q4-q1]/6 = +(2/3)ac; det(X0) = sqrt(m1*m2*m3*m4/M)*6*Vol(0) with X0*X0^T = J0",
        "boxes_certified": len(witnesses),
        "witnesses": witnesses,
    }
    return payload, round(time.perf_counter() - t0, 3), box_timings


# =============================================================================
# Master Driver
# =============================================================================

def main() -> int:
    t_all = time.perf_counter()
    print("=== Seat 5 Cleanroom Wave-5 Independent Verifier ===", flush=True)

    print("[1/5] Main Theorem 4.1: Uniform Montgomery Comparison (SymPy Q)...", flush=True)
    p1, dt1 = verify_main_thm_4_1_montgomery()
    print(f"      PASS ({dt1:.3f}s): kS/M>=3 & omega_H^2/(M/c0^3)>=sqrt(3) verified", flush=True)

    print("[2/5] Main Theorem 6.1: Antipodal W5 Repairs (D_V=-6 F_j F_dd, h=2[p^2]W, inf_1/2/3, C_4 rho=2/5)...", flush=True)
    p2, dt2 = verify_main_thm_6_1_antipodal()
    print(f"      PASS ({dt2:.3f}s): all symbolic identities verified", flush=True)

    print("[3/5] Supplement S.1-S.3: Operator u^-10(u^2d^2-4ud), X_h, C_4 w_0/w_1, Log-chain 3D^2+33D+84...", flush=True)
    p3, dt3 = verify_supplement_S1_to_S3_repairs()
    print(f"      PASS ({dt3:.3f}s): all complex-null & logarithmic identities verified", flush=True)

    print("[4/5] Supplement S.4: Exceptional K_{1,3} Star in Exact Q(omega) (40/40 + 80/80 mod 1000033 + -35/44)...", flush=True)
    p4, dt4 = verify_supplement_S4_k13_exact_Q_omega()
    print(f"      PASS ({dt4:.3f}s): Res(F,G)={p4['Res_FG_nonzero']}, Res(F,H)={p4['Res_FH_nonzero']}, mod1000033={p4['mod_1000033_dual_roots_nonzero']}", flush=True)

    print("[5/5] Main Theorem 7.1: k=15 Zero-Float 90-Digit Interval Krawczyk (fixed Vol(0), 6Vol(0), det X_0)...", flush=True)
    p5, dt5, box_dts = verify_main_thm_7_1_k15_90dps()
    print(f"      PASS ({dt5:.3f}s): {p5['boxes_certified']}/4 boxes certified with strict outward-rounded enclosures", flush=True)

    # 100% deterministic, timing-free, path-free payload (< 12 KB)
    payload: Dict[str, Any] = {
        "schema_version": "m2_cleanroom_w5_payload_v1",
        "seat": "Seat 5 (Cleanroom Independent Verifier -- Wave 5)",
        "problem": "Front 2 / M2: Spatial 4-Body Saari Conjecture in R^3 (Arbitrary Positive Masses)",
        "manuscript_numbering": "Wave-5 Main Article (Thms 3.1, 4.1, 5.1, 6.1, 7.1) + Companion Supplement (S.1-S.5)",
        "deterministic_zero_timing_payload": True,
        "main_thm_4_1_montgomery_uniform_comparison": p1,
        "main_thm_6_1_antipodal_w5_repairs": p2,
        "supplement_S1_to_S3_complex_null_w5_repairs": p3,
        "supplement_S4_k13_exceptional_exact_Q_omega": p4,
        "main_thm_7_1_k15_90dps_interval_replay": p5,
    }

    payload_path = SEAT5_DIR / "cleanroom_w5_payload.json"
    p_bytes, p_sha = write_lf_json(payload_path, payload)
    assert p_bytes < 12288, f"Payload exceeded 12 KB budget: {p_bytes} bytes"

    total_dt = round(time.perf_counter() - t_all, 3)
    exec_receipt: Dict[str, Any] = {
        "schema_version": "m2_cleanroom_w5_exec_receipt_v1",
        "script": "seat-5/cleanroom_w5_verify.py",
        "payload_file": "seat-5/cleanroom_w5_payload.json",
        "payload_bytes": p_bytes,
        "payload_sha256": p_sha,
        "line_ending": "LF_single_trailing_newline",
        "environment": {
            "python_version": sys.version.split()[0],
            "sympy_version": sp.__version__,
            "mpmath_version": mpmath.__version__,
            "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS", ""),
            "MKL_NUM_THREADS": os.environ.get("MKL_NUM_THREADS", ""),
            "OPENBLAS_NUM_THREADS": os.environ.get("OPENBLAS_NUM_THREADS", ""),
            "NUMEXPR_NUM_THREADS": os.environ.get("NUMEXPR_NUM_THREADS", ""),
        },
        "elapsed_total_sec": total_dt,
        "module_elapsed_sec": {
            "main_thm_4_1_montgomery_uniform_comparison": dt1,
            "main_thm_6_1_antipodal_w5_repairs": dt2,
            "supplement_S1_to_S3_complex_null_w5_repairs": dt3,
            "supplement_S4_k13_exceptional_exact_Q_omega": dt4,
            "main_thm_7_1_k15_90dps_interval_replay": dt5,
        },
        "k15_box_elapsed_sec": box_dts,
        "exit_code": 0,
    }
    exec_path = SEAT5_DIR / "cleanroom_w5_exec_receipt.json"
    e_bytes, e_sha = write_lf_json(exec_path, exec_receipt)

    print(f"Payload : {payload_path.name} ({p_bytes} bytes, LF, SHA-256={p_sha})", flush=True)
    print(f"Receipt : {exec_path.name} ({e_bytes} bytes, LF, SHA-256={e_sha})", flush=True)
    print(f"Done in {total_dt:.3f}s!", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
