#!/usr/bin/env python3
"""
Independent Sampled High-Precision Unit-Test & Static Zero-Float AST Audit (Final) for
seat-5/certify_m1nl_linear_mode_w4.py.

Uses mpmath (40-digit arbitrary precision) and an independent finite-resolution
IEEE-754 floating-point sanity check to perform:
  1. Static AST audit: zero float literals/calls, stdlib-only imports,
     exact-integer math.{isqrt,factorial} only, and zero ast.Assert statements
     in BOTH certify_m1nl_linear_mode_w4.py and verify_certifier_primitives_final.py.
  2. Sampled high-precision containment checks of constants, interval ops, and
     sincos_point_fast across 2,000 points including quadrant boundaries.
  3. Sampled high-precision containment checks of every TM2 operation (mul, sq,
     inv, div, sqrt, cos, lorentz, f1_f2 across lam in {1e-3, 5e-3, 1e-2, 2},
     integrate_s3_fast, avg_2d, antideriv_s3, antideriv_s3_bwd) at 40-digit precision.
  4. Sampled high-precision containment checks of ||U_A||_{H^1_dot}^2 = 50239/82944,
     eval_phi_A_iv, compute_outer_tails, negative controls, precondition guards,
     and eval_box_tm2 consistency against an independent finite-resolution float
     reference (2,048 angular cells, 24 radial harmonics, 4x4 outer GL).
  5. Suite 8 (Codex §14 / §18.3 regression test): exact rational-box affine
     parametrization and integration regression test on [1/4, 7/20] (confirming
     the old r = (u - l) & 1 formula fails while W4 r = 1 succeeds) plus a
     200-box randomized non-dyadic rational sweep (even & odd widths).
"""

if not __debug__:
    raise RuntimeError("Run verification without -O optimization flags.")

import ast
import datetime
import hashlib
import json
import math
import os
import random
import sys
import time
from fractions import Fraction

import mpmath as mp
import numpy as np

mp.mp.dps = 40

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, THIS_DIR)
import certify_m1nl_linear_mode_w4 as C  # noqa: E402

SCALE_MP = mp.mpf(1 << C.P)


def _require(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def to_mp(x_int):
    return mp.mpf(x_int) / SCALE_MP


def iv_contains(iv, val_mp, name=""):
    lo, hi = to_mp(iv[0]), to_mp(iv[1])
    if not (lo <= val_mp <= hi):
        raise RuntimeError(f"Containment FAILED for {name}: {val_mp} not in [{lo}, {hi}]")


def eval_tm2_poly_mp(tm, s1, s2, s3):
    c, g1, g2, g3, q11, q12, q22, q13, q23, q33, r = tm
    val = (to_mp(c)
           + to_mp(g1) * s1 + to_mp(g2) * s2 + to_mp(g3) * s3
           + to_mp(q11) * s1 * s1 + to_mp(q12) * s1 * s2 + to_mp(q22) * s2 * s2
           + to_mp(q13) * s1 * s3 + to_mp(q23) * s2 * s3 + to_mp(q33) * s3 * s3)
    return val, to_mp(r)


def tm2_encloses_fn(tm, fn_mp, pts, name=""):
    for s1, s2, s3 in pts:
        center, rad = eval_tm2_poly_mp(tm, s1, s2, s3)
        truth = fn_mp(s1, s2, s3)
        if not (center - rad <= truth <= center + rad):
            raise RuntimeError(
                f"TM2 containment FAILED for {name} at ({s1},{s2},{s3}): "
                f"|truth - center| = {abs(truth - center)} > rad = {rad}"
            )


def test_1_static_ast_zero_float_audit():
    print("[1/8] Running Static AST Zero-Float, Zero-Assert (Certifier + Verifier) & Stdlib Audit ...", flush=True)
    src_path = os.path.join(THIS_DIR, "certify_m1nl_linear_mode_w4.py")
    with open(src_path, "r", encoding="utf-8") as f:
        src = f.read()
    tree = ast.parse(src, filename=src_path)

    allowed_imports = {
        "datetime", "fractions", "hashlib", "heapq", "json",
        "math", "os", "platform", "sys", "time",
    }
    allowed_math_attrs = {"isqrt", "factorial"}
    cert_assert_lines = []

    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            cert_assert_lines.append(node.lineno)
        elif isinstance(node, ast.Import):
            for alias in node.names:
                _require(alias.name in allowed_imports, f"Disallowed import: {alias.name}")
        elif isinstance(node, ast.ImportFrom):
            _require(node.module in allowed_imports, f"Disallowed from-import: {node.module}")
        elif isinstance(node, ast.Constant):
            _require(not isinstance(node.value, float),
                     f"Float literal found at line {node.lineno}: {node.value}")
        elif isinstance(node, ast.Name):
            _require(node.id != "float", f"Reference to builtin float at line {node.lineno}")
        elif isinstance(node, ast.Attribute):
            if isinstance(node.value, ast.Name) and node.value.id == "math":
                _require(node.attr in allowed_math_attrs,
                         f"Disallowed math.{node.attr} at line {node.lineno}")

    _require(len(cert_assert_lines) == 0,
             f"Found assert statements in certifier at lines {cert_assert_lines}")

    # Verify this Wave-5 verifier script itself also has assert_count == 0
    ver_path = os.path.abspath(__file__)
    with open(ver_path, "r", encoding="utf-8") as vf:
        ver_tree = ast.parse(vf.read(), filename=ver_path)
    ver_assert_lines = [n.lineno for n in ast.walk(ver_tree) if isinstance(n, ast.Assert)]
    _require(len(ver_assert_lines) == 0,
             f"Found assert statements in verifier at lines {ver_assert_lines}")

    # Check ast.Div ONLY occurs on Fraction expressions (in compute_outer_tails / certify_target)
    div_lines = []
    for func in [n for n in ast.walk(tree) if isinstance(n, ast.FunctionDef)]:
        for sub in ast.walk(func):
            if isinstance(sub, ast.BinOp) and isinstance(sub.op, ast.Div):
                div_lines.append((func.name, sub.lineno))
    allowed_div_funcs = {"compute_outer_tails", "certify_target"}
    for fname, lineno in div_lines:
        _require(fname in allowed_div_funcs, f"Unexpected '/' operator in {fname} line {lineno}")
    print(f"  PASS: Zero float literals/calls, assert_count=0 (certifier & verifier), stdlib-only, "
          f"math attrs={sorted(allowed_math_attrs)}, Fraction-only '/' on {len(div_lines)} lines ({div_lines}).",
          flush=True)
    return {
        "pass": True,
        "certifier_assert_count": 0,
        "verifier_assert_count": 0,
        "fraction_div_sites": [{"func": fn, "line": ln} for fn, ln in div_lines],
    }


def test_2_constants_and_iv_ops():
    print("[2/8] Testing constants, interval primitives, and decimal rounders ...", flush=True)
    iv_contains(C.PI, mp.pi, "PI")
    iv_contains(C.TWO_PI, 2 * mp.pi, "TWO_PI")
    iv_contains(C.HALF_PI, mp.pi / 2, "HALF_PI")
    iv_contains(C.SQRT2, mp.sqrt(2), "SQRT2")
    _require((C.PI[1] - C.PI[0]) <= 2, f"PI interval too wide: {C.PI[1] - C.PI[0]}")

    rng = random.Random(20270101)
    for _ in range(500):
        a = Fraction(rng.randint(-50, 50), rng.randint(1, 40))
        b = Fraction(rng.randint(-50, 50), rng.randint(1, 40))
        a_mp = mp.mpf(a.numerator) / mp.mpf(a.denominator)
        b_mp = mp.mpf(b.numerator) / mp.mpf(b.denominator)
        a_iv = C.iv_from_frac(a)
        b_iv = C.iv_from_frac(b)
        iv_contains(a_iv, a_mp, "iv_from_frac")
        iv_contains(C.iv_add(a_iv, b_iv), a_mp + b_mp, "iv_add")
        iv_contains(C.iv_sub(a_iv, b_iv), a_mp - b_mp, "iv_sub")
        iv_contains(C.iv_neg(a_iv), -a_mp, "iv_neg")
        iv_contains(C.iv_mul(a_iv, b_iv), a_mp * b_mp, "iv_mul")
        iv_contains(C.iv_sq(a_iv), a_mp * a_mp, "iv_sq")
        if b_iv[0] > 0 or b_iv[1] < 0:
            iv_contains(C.iv_div(a_iv, b_iv), a_mp / b_mp, "iv_div")
        if a_iv[0] >= 0:
            iv_contains(C.iv_sqrt(a_iv), mp.sqrt(a_mp), "iv_sqrt")
        # Outward decimal rounding check
        df = mp.mpf(C.int_to_dec_floor(a_iv[0], 12))
        dc = mp.mpf(C.int_to_dec_ceil(a_iv[1], 12))
        _require(df <= to_mp(a_iv[0]) <= a_mp <= to_mp(a_iv[1]) <= dc,
                 f"Outward decimal rounding failed for {a}")
    print("  PASS: All constants, 500 random interval ops, and outward decimal formatters verified.", flush=True)


def test_3_sincos_exhaustive():
    print("[3/8] Testing sincos_point_fast on 2,000 points (incl. quadrant boundaries) ...", flush=True)
    rng = random.Random(31415926)
    xs = [0, 1, -1, C.ONE, -C.ONE]
    for k in range(-20, 21):
        base = int(mp.nint(k * (mp.pi / 4) * SCALE_MP))
        for off in (-3, -1, 0, 1, 3):
            xs.append(base + off)
    while len(xs) < 2000:
        xs.append(rng.randint(-500 * C.ONE, 500 * C.ONE))
    max_w = 0
    for x_int in xs:
        c_iv, s_iv = C.sincos_point_fast(x_int)
        x_mp = to_mp(x_int)
        iv_contains(c_iv, mp.cos(x_mp), f"cos({x_int})")
        iv_contains(s_iv, mp.sin(x_mp), f"sin({x_int})")
        max_w = max(max_w, c_iv[1] - c_iv[0], s_iv[1] - s_iv[0])
    print(f"  PASS: All {len(xs)} sincos points enclosed (max width = {max_w} ulp = {float(max_w)/C.ONE:.3e}).", flush=True)


def test_4_tm2_primitives():
    print("[4/8] Testing every TM2 primitive at 40-digit precision ...", flush=True)
    rng = random.Random(424242)
    pts = [(mp.mpf(s1), mp.mpf(s2), mp.mpf(s3))
           for s1 in (-1, 0, 1) for s2 in (-1, 0, 1) for s3 in (-1, 0, 1)]
    for _ in range(20):
        pts.append((mp.mpf(rng.uniform(-1, 1)), mp.mpf(rng.uniform(-1, 1)), mp.mpf(rng.uniform(-1, 1))))

    def make_rand_tm(c_lo, c_hi, scale_g=0.05, scale_q=0.005, with_s3=True):
        c = rng.randint(int(c_lo * C.ONE), int(c_hi * C.ONE))
        sg = int(scale_g * C.ONE)
        sq = int(scale_q * C.ONE)
        g1 = rng.randint(-sg, sg)
        g2 = rng.randint(-sg, sg)
        g3 = rng.randint(-sg, sg) if with_s3 else 0
        q11 = rng.randint(-sq, sq)
        q12 = rng.randint(-sq, sq)
        q22 = rng.randint(-sq, sq)
        q13 = rng.randint(-sq, sq) if with_s3 else 0
        q23 = rng.randint(-sq, sq) if with_s3 else 0
        q33 = rng.randint(-sq, sq) if with_s3 else 0
        r = rng.randint(0, int(0.001 * C.ONE))
        return (c, g1, g2, g3, q11, q12, q22, q13, q23, q33, r)

    for trial in range(25):
        with_s3 = (trial % 2 == 0)
        x = make_rand_tm(0.5, 3.0, 0.08, 0.006, with_s3=with_s3)
        y = make_rand_tm(-2.0, 2.0, 0.08, 0.006, with_s3=with_s3)
        for sign_r in (-1, 0, 1):
            fx = lambda s1, s2, s3, x=x, sr=sign_r: eval_tm2_poly_mp(x, s1, s2, s3)[0] + sr * to_mp(x[10])
            fy = lambda s1, s2, s3, y=y, sr=sign_r: eval_tm2_poly_mp(y, s1, s2, s3)[0] + sr * to_mp(y[10])

            xb = C.tm2_bounds(x)
            for s1, s2, s3 in pts:
                iv_contains(xb, fx(s1, s2, s3), "tm2_bounds")

            tm2_encloses_fn(C.tm2_mul(x, y), lambda s1, s2, s3: fx(s1, s2, s3) * fy(s1, s2, s3), pts, "tm2_mul")
            tm2_encloses_fn(C.tm2_sq(x), lambda s1, s2, s3: fx(s1, s2, s3) ** 2, pts, "tm2_sq")
            tm2_encloses_fn(C.tm2_inv(x), lambda s1, s2, s3: 1 / fx(s1, s2, s3), pts, "tm2_inv")
            tm2_encloses_fn(C.tm2_div(y, x), lambda s1, s2, s3: fy(s1, s2, s3) / fx(s1, s2, s3), pts, "tm2_div")
            tm2_encloses_fn(C.tm2_sqrt(x), lambda s1, s2, s3: mp.sqrt(fx(s1, s2, s3)), pts, "tm2_sqrt")
            tm2_encloses_fn(C.tm2_cos(y), lambda s1, s2, s3: mp.cos(fy(s1, s2, s3)), pts, "tm2_cos")
            tm2_encloses_fn(C.tm2_lorentz(y), lambda s1, s2, s3: 1 / (1 + fy(s1, s2, s3) ** 2), pts, "tm2_lorentz")

        for lam_f in (Fraction(1, 1000), Fraction(1, 200), Fraction(1, 100), Fraction(2, 1)):
            lam_iv = C.iv_from_frac(lam_f)
            lam_mp = mp.mpf(lam_f.numerator) / mp.mpf(lam_f.denominator)
            w_tm = make_rand_tm(-0.02, 0.02, 0.0004, 0.00005, with_s3=False) if trial < 10 else make_rand_tm(-1.5, 1.5, 0.03, 0.003, with_s3=False)
            f1_tm, f2_tm = C.tm2_f1_f2(w_tm, lam_iv)
            fw = lambda s1, s2, s3, w=w_tm: eval_tm2_poly_mp(w, s1, s2, s3)[0]
            tm2_encloses_fn(f1_tm, lambda s1, s2, s3: (fw(s1, s2, s3) ** 2) / (lam_mp ** 2 + fw(s1, s2, s3) ** 2), pts, f"tm2_f1(lam={lam_f})")
            tm2_encloses_fn(f2_tm, lambda s1, s2, s3: fw(s1, s2, s3) / (lam_mp ** 2 + fw(s1, s2, s3) ** 2), pts, f"tm2_f2(lam={lam_f})")

        h_frac = Fraction(rng.randint(1, 20), 64)
        h_iv = C.iv_from_frac(h_frac)
        h_mp = mp.mpf(h_frac.numerator) / mp.mpf(h_frac.denominator)
        h_c = (h_iv[0] + h_iv[1]) >> 1
        h_r = max(h_iv[1] - h_c, h_c - h_iv[0])

        xd = make_rand_tm(-1.5, 1.5, 0.1, 0.02, with_s3=True)
        integ_tm = C.tm2_integrate_s3_fast(xd, h_c, h_r)

        def exact_integ(s1, s2, s3, xd=xd, h_mp=h_mp):
            c, g1, g2, g3, q11, q12, q22, q13, q23, q33, r = xd
            return h_mp * (to_mp(c) + to_mp(g1)*s1 + to_mp(g2)*s2 + to_mp(q11)*s1**2
                           + to_mp(q12)*s1*s2 + to_mp(q22)*s2**2 + to_mp(q33)/3)
        tm2_encloses_fn(integ_tm, exact_integ, pts, "tm2_integrate_s3_fast")

        T_left = make_rand_tm(0.0, 2.0, 0.05, 0.005, with_s3=False)
        T_cell, T_right = C.tm2_antideriv_s3(T_left, xd, h_iv, h_c, h_r)

        def exact_fwd(s1, s2, s3, tl=T_left, xd=xd, h_mp=h_mp):
            c, g1, g2, g3, q11, q12, q22, q13, q23, q33, _ = xd
            base = eval_tm2_poly_mp(tl, s1, s2, mp.mpf(0))[0]
            A0 = to_mp(c) + to_mp(g1)*s1 + to_mp(g2)*s2 + to_mp(q11)*s1**2 + to_mp(q12)*s1*s2 + to_mp(q22)*s2**2
            A1 = to_mp(g3) + to_mp(q13)*s1 + to_mp(q23)*s2
            A2 = to_mp(q33)
            return base + (h_mp / 2) * (A0 * (s3 + 1) + A1 * (s3**2 - 1) / 2 + A2 * (s3**3 + 1) / 3)
        tm2_encloses_fn(T_cell, exact_fwd, pts, "tm2_antideriv_s3(cell)")
        tm2_encloses_fn(T_right, lambda s1, s2, s3: exact_fwd(s1, s2, mp.mpf(1)), pts, "tm2_antideriv_s3(right)")

        T_cell_b, T_left_b = C.tm2_antideriv_s3_bwd(T_right, xd, h_iv, h_c, h_r)
        tm2_encloses_fn(T_cell_b, exact_fwd, pts, "tm2_antideriv_s3_bwd(cell)")
        tm2_encloses_fn(T_left_b, lambda s1, s2, s3: exact_fwd(s1, s2, mp.mpf(-1)), pts, "tm2_antideriv_s3_bwd(left)")

        x2d = make_rand_tm(-2.0, 2.0, 0.2, 0.05, with_s3=False)
        lo_a, hi_a, _, _ = C.tm2_avg_2d(x2d)
        true_avg = to_mp(x2d[0]) + (to_mp(x2d[4]) + to_mp(x2d[6])) / 3
        iv_contains((lo_a, hi_a), true_avg, "tm2_avg_2d")

    print("  PASS: All 13 TM2 primitives verified across 25 random trials x 47 sample points at 40-dps.", flush=True)


def test_5_norm_and_phi_A():
    print("[5/8] Verifying ||U_A||_{H^1_dot}^2 = 50239/82944 and eval_phi_A_iv ...", flush=True)
    exact_n2 = C.exact_norm2_trial_A()
    _require(exact_n2 == Fraction(50239, 82944), f"Unexpected exact_norm2_trial_A: {exact_n2}")

    def phi_r(r):
        return r**2 / (1 + r**2)**2 + 7 * r**2 / (4 + r**2)**2

    def dphi_r(r):
        return (2*r*(1 - r**2)/(1 + r**2)**3) + 7 * (2*r*(4 - r**2)/(4 + r**2)**3)

    def integrand_t(t):
        r = mp.tan(t)
        dr = 1 / mp.cos(t)**2
        return (r**2 * dphi_r(r)**2 + 6 * phi_r(r)**2) * dr

    quad_n2 = mp.quad(integrand_t, [0, mp.pi / 4, mp.pi / 2]) / (4 * mp.pi)
    diff = abs(quad_n2 - mp.mpf(50239) / mp.mpf(82944))
    _require(diff < mp.mpf("1e-25"), f"Norm mismatch: diff={diff}")

    rng = random.Random(555)
    for _ in range(200):
        a = rng.uniform(0, 1)
        b = rng.uniform(a, 1)
        u_iv = (int(math.floor(a * C.ONE)), int(math.ceil(b * C.ONE)))
        u_iv = (max(0, u_iv[0]), min(C.ONE, u_iv[1]))
        phi_iv = C.eval_phi_A_iv(u_iv)
        for k in range(11):
            u_mp = to_mp(u_iv[0]) + (to_mp(u_iv[1]) - to_mp(u_iv[0])) * mp.mpf(k) / 10
            s = u_mp * u_mp
            val = s * (1 - s) * (1 + 7 / (1 + 3 * s)**2)
            iv_contains(phi_iv, val, f"eval_phi_A_iv({u_mp})")
    print(f"  PASS: ||U_A||^2 matches 50239/82944 to {mp.nstr(diff, 4)}; 200x11 phi_A enclosures verified.", flush=True)


def test_6_tails_and_negative_controls():
    print("[6/8] Verifying outer-tail proofs, precondition guards, and both negative controls ...", flush=True)
    norm2_iv = C.iv_from_frac(C.exact_norm2_trial_A())
    for label, a_f, lam_f, eps_f, x_min_f, uc_f, us_f in [
        ("ra2=5/6, lam=0.005", Fraction(6, 5), Fraction(1, 200), Fraction(1, 1000), Fraction(1, 100), Fraction(17, 20), Fraction(2, 25)),
        ("ra2=5/6, lam=0.010", Fraction(6, 5), Fraction(1, 100), Fraction(1, 500), Fraction(1, 80), Fraction(17, 20), Fraction(1, 10)),
        ("ra=1.00, lam=0.001", Fraction(1, 1), Fraction(1, 1000), Fraction(1, 4000), Fraction(1, 300), Fraction(17, 20), Fraction(1, 25)),
    ]:
        tot, info = C.compute_outer_tails(a_f, lam_f, eps_f, x_min_f * x_min_f, uc_f, us_f, norm2_iv)
        print(f"  Tail [{label}]: core_margin={C.int_to_dec_floor(info['core_gap_lo_minus_prod_hi'], 6)}, "
              f"rad_hi_margin={C.int_to_dec_floor(info['rad_hi_gap_lo_minus_prod_hi'], 6)}, "
              f"rad_lo<={C.int_to_dec_ceil(info['rad_lo_hi'], 6)}, weak<={C.int_to_dec_ceil(info['weak_hi'], 6)}, "
              f"total<={C.int_to_dec_ceil(tot, 6)}", flush=True)
        _require(info['core_gap_lo_minus_prod_hi'] > 0, f"core margin non-positive on {label}")
        _require(info['rad_hi_gap_lo_minus_prod_hi'] > 0, f"rad_hi margin non-positive on {label}")
        _require(tot < C.ONE // 100, f"total outer tail >= 0.01 on {label}")

    neg1 = C.compute_global_parseval_upper_bound(Fraction(6, 5), Fraction(2, 1), norm2_iv)
    neg2 = C.compute_isotropic_antonov_upper_bound(norm2_iv)
    print(f"  NegControl 1 (a=6/5, lam=2): global Parseval RQ_hi = {C.int_to_dec_ceil(neg1, 9)} < 1", flush=True)
    print(f"  NegControl 2 (a=0, all lam>0): Antonov global RQ_hi = {C.int_to_dec_ceil(neg2, 9)} < 1", flush=True)
    _require(neg1 < C.ONE, f"NegControl 1 failed: {C.int_to_dec_ceil(neg1, 9)}")
    _require(neg2 < C.ONE, f"NegControl 2 failed: {C.int_to_dec_ceil(neg2, 9)}")

    guard_parseval_ok = False
    try:
        C.compute_global_parseval_upper_bound(Fraction(1, 2), Fraction(2, 1), norm2_iv)
    except ValueError:
        guard_parseval_ok = True
    _require(guard_parseval_ok, "compute_global_parseval_upper_bound failed to reject a < 1")

    guard_bdy_ok = False
    try:
        C.eval_boundary_floor(C.iv_from_frac(Fraction(1, 2)), C.iv_from_frac(Fraction(1, 4)),
                              C.iv_from_frac(Fraction(1, 2)), C.iv_from_frac(Fraction(1, 100)))
    except ValueError:
        guard_bdy_ok = True
    _require(guard_bdy_ok, "eval_boundary_floor failed to reject a < 1")
    print("  PASS: All outer-tail bounds, precondition guards, & both negative controls verified.", flush=True)
    return {
        "pass": True,
        "neg_ctrl_1_hi_dec": C.int_to_dec_ceil(neg1, 9),
        "neg_ctrl_2_hi_dec": C.int_to_dec_ceil(neg2, 9),
        "precondition_guards_enforced": True,
    }


def independent_finite_resolution_float_reference(x, u2, a, lam, n_harm=24, n_chi_cells=2048):
    """
    Independent finite-resolution IEEE-754 double-precision reference evaluator
    for the (x, u2) integrand (sanity check only, NOT exact mathematical truth).

    Discretization:
      - n_chi_cells = 2,048 uniform trapezoidal angular cells on chi in [0, pi],
      - n_harm = 24 radial harmonics (k=0: n=1..24; k=2: n=-24..+24),
      - IEEE-754 binary64 arithmetic.
    """
    u1 = 1.0 - x * x
    if u1 <= u2:
        return 0.0
    s = u1 + u2
    p = u1 * u2
    neg_u3 = (1.0 + p) / s
    L2 = 2.0 * (1.0 - u1 * u1) * (1.0 - u2 * u2) / s
    L = math.sqrt(L2)
    neg_E = p * (1.0 + p) / s
    Q = neg_E - 0.5 * a * L2
    if Q <= 0.0:
        return 0.0
    fp = math.sqrt(Q) * (3.0 * a + 16.0 * (1.0 - a) * Q * Q)
    J_u = (u1 - u2) * ((1.0 + p) ** 2 + (1.0 + 2.0 * p) * s * s) / (s ** 3)
    J_xu = 2.0 * x * J_u

    # Cumulative t(chi) and psi(chi) via trapezoidal rule on n_chi_cells uniform cells
    M = n_chi_cells
    ch = np.linspace(0.0, math.pi, M + 1)
    dch = math.pi / M
    c2d = np.cos(0.5 * ch) ** 2
    s2d = np.sin(0.5 * ch) ** 2
    ud = 1.0 / (c2d / u1 + s2d / u2)
    sqd = np.sqrt(2.0 * (ud + neg_u3))
    dt_d = (u1 * s2d + u2 * c2d) / ((p ** 1.5) * sqd)
    C_psi = math.sqrt(2.0 * (1.0 + u1) * (1.0 + u2) / s)
    R = math.sqrt(u1 * (1.0 - u2) / u2) / x
    dphi_d = R / (c2d + R * R * s2d)
    dpsi_d = C_psi * dphi_d / ((1.0 + ud) * sqd)

    t_arr = np.concatenate([[0.0], np.cumsum(0.5 * (dt_d[:-1] + dt_d[1:]) * dch)])
    psi_arr = np.concatenate([[0.0], np.cumsum(0.5 * (dpsi_d[:-1] + dpsi_d[1:]) * dch)])
    T_half = t_arr[-1]
    T_r = 2.0 * T_half
    Dpsi_half = psi_arr[-1]
    tau = t_arr / T_half

    u2d = ud * ud
    phi_d = u2d * (1.0 - u2d) * (1.0 + 7.0 / (1.0 + 3.0 * u2d) ** 2)
    wt_d = phi_d * dt_d
    trap = np.ones(M + 1) * dch
    trap[0] = trap[-1] = 0.5 * dch

    S0 = 0.0
    for n in range(1, n_harm + 1):
        cn = np.sum(wt_d * np.cos(n * math.pi * tau) * trap) / T_half
        wn = n * math.pi / T_half
        S0 += 0.5 * (wn * wn / (lam * lam + wn * wn)) * cn * cn

    S2 = 0.0
    mu = a * L
    for n in range(-n_harm, n_harm + 1):
        cn = np.sum(wt_d * np.cos((n * math.pi + 2.0 * Dpsi_half) * tau - 2.0 * psi_arr) * trap) / T_half
        wn = (n * math.pi + 2.0 * Dpsi_half) / T_half
        S2 += (wn * (wn + 2.0 * mu) / (lam * lam + wn * wn)) * cn * cn

    return fp * T_r * J_xu * (S0 + 0.75 * S2)


def test_7_box_consistency_vs_float_reference():
    print("[7/8] Cross-checking eval_box_tm2 lower bounds vs independent finite-resolution float reference "
          "(2,048 chi cells, 24 harmonics, 4x4 outer GL, IEEE-754 double) on 8 boxes ...", flush=True)
    grids_chi = {1: [C.build_grid_tm2(C.make_graded_chi_nodes(l)) for l in range(4)]}
    grids_phi = {1: [C.build_grid_tm2([Fraction(1) - z for z in reversed(C.make_graded_chi_nodes(l))]) for l in range(4)]}

    gl_x, gl_w = np.polynomial.legendre.leggauss(4)
    boxes = [
        ("a=6/5 interior", Fraction(6, 5), Fraction(1, 200), Fraction(1, 4), Fraction(103, 400), Fraction(1, 4), Fraction(103, 400)),
        ("a=6/5 near-radial", Fraction(6, 5), Fraction(1, 200), Fraction(1, 100), Fraction(11, 1000), Fraction(1, 5), Fraction(21, 100)),
        ("a=6/5 eccentric", Fraction(6, 5), Fraction(1, 200), Fraction(1, 20), Fraction(52, 1000), Fraction(1, 50), Fraction(21, 1000)),
        ("a=6/5 near-core", Fraction(6, 5), Fraction(1, 100), Fraction(1, 10), Fraction(11, 100), Fraction(7, 10), Fraction(72, 100)),
        ("a=6/5 straddle-Q0", Fraction(6, 5), Fraction(1, 200), Fraction(46, 100), Fraction(48, 100), Fraction(40, 100), Fraction(42, 100)),
        ("a=1 interior", Fraction(1, 1), Fraction(1, 1000), Fraction(1, 5), Fraction(205, 1000), Fraction(1, 5), Fraction(205, 1000)),
        ("a=1 near-radial", Fraction(1, 1), Fraction(1, 1000), Fraction(1, 300), Fraction(11, 3000), Fraction(3, 20), Fraction(31, 200)),
        ("a=1 deep-ecc", Fraction(1, 1), Fraction(1, 1000), Fraction(1, 50), Fraction(21, 1000), Fraction(1, 100), Fraction(105, 10000)),
    ]
    for name, a_f, lam_f, xa, xb, u2a, u2b in boxes:
        x_iv = (C.iv_from_frac(xa)[0], C.iv_from_frac(xb)[1])
        u2_iv = (C.iv_from_frac(u2a)[0], C.iv_from_frac(u2b)[1])
        res = C.eval_box_tm2(x_iv, u2_iv, C.iv_from_frac(a_f), C.iv_from_frac(lam_f),
                             grids_chi, grids_phi, mult=1, n_pos_max=3, n_k0_max=1)
        _require(res is not None, f"Box {name} returned None")
        lo_t, hi_t, _, _, _, _, mode = res
        lo_f = lo_t / float(C.ONE)

        u1a_f = Fraction(1) - xb * xb
        u1b_f = Fraction(1) - xa * xa
        u1_iv = (C.iv_from_frac(u1a_f)[0], C.iv_from_frac(u1b_f)[1])
        bdy_u_iv = C.eval_boundary_floor(u1_iv, u2_iv, C.iv_from_frac(a_f), C.iv_from_frac(lam_f))
        bdy_lo_f = (bdy_u_iv[0] / float(C.ONE)) * float(xa + xb)
        bdy_hi_f = (bdy_u_iv[1] / float(C.ONE)) * float(xa + xb)

        xa_f, xb_f = float(xa), float(xb)
        u2a_f, u2b_f = float(u2a), float(u2b)
        ref_avg = 0.0
        for i in range(4):
            xv = 0.5 * (xa_f + xb_f) + 0.5 * (xb_f - xa_f) * gl_x[i]
            for j in range(4):
                u2v = 0.5 * (u2a_f + u2b_f) + 0.5 * (u2b_f - u2a_f) * gl_x[j]
                ref_avg += 0.25 * gl_w[i] * gl_w[j] * independent_finite_resolution_float_reference(
                    xv, u2v, float(a_f), float(lam_f)
                )
        print(f"  Box [{name:17s}] ({mode:3s}): bdy=[{bdy_lo_f:+.3e},{bdy_hi_f:+.3e}] "
              f"tm2_lo={lo_f:+.8f} <= float_ref={ref_avg:+.8f} (rel_gap={(ref_avg - lo_f)/(abs(ref_avg)+1e-12):+.3e})",
              flush=True)
        _require(lo_f <= ref_avg + 1e-12,
                 f"TM2 consistency check failed on {name}: tm2_lo={lo_f} > float_ref={ref_avg} + 1e-12")
        _require(bdy_lo_f - 1e-12 <= ref_avg <= bdy_hi_f + 1e-12,
                 f"Boundary floor check failed on {name}: {ref_avg} not in [{bdy_lo_f} - 1e-12, {bdy_hi_f} + 1e-12]")
    print("  PASS: All 8 boxes satisfy bdy_lo - 1e-12 <= float_ref <= bdy_hi + 1e-12 and "
          "tm2_lo <= float_ref + 1e-12 (independent finite-resolution float reference sanity check, "
          "floating-point tolerance 1e-12).", flush=True)


def test_8_rational_box_affine_regression():
    """
    Suite 8 (Codex §14 / §18.3 Regression Test):
      1. Explicitly verify the Codex counterexample [1/4, 7/20] at S = 2^56:
         - Outward endpoints are [18014398509481984, 25220157913274778] (even width).
         - Confirm old W3 formula r_old = (u - l) & 1 gives r_old = 0 and FAILS
           to enclose the exact midpoint 3/10 (overshoots by +1/(5*S)).
         - Confirm W4 tm2_var sets r = 1 and strictly encloses 3/10 via tm2_avg_2d
           and exact affine values across s in [-1, 1] on all axes.
      2. Randomized sweep over 200 non-dyadic rational boxes [xa, xb] x [ya, yb]
         covering both even and odd outward-rounded widths, verifying exact
         rational midpoint containment for tm2_var and affine linear combinations
         alpha*x + beta*y + gamma (both 2D average and 25 pointwise samples).
    """
    print("[8/8] Running Suite 8: Exact Rational-Box Affine Parametrization & Integration Regression Test ...", flush=True)
    S = C.ONE

    a_ce, b_ce = Fraction(1, 4), Fraction(7, 20)
    mid_ce = (a_ce + b_ce) * Fraction(1, 2)
    iv_ce = (C.iv_from_frac(a_ce)[0], C.iv_from_frac(b_ce)[1])
    _require(iv_ce == (18014398509481984, 25220157913274778), f"Unexpected endpoints: {iv_ce}")
    width_ce = iv_ce[1] - iv_ce[0]
    _require((width_ce & 1) == 0, "Expected even outward-rounded width on [1/4, 7/20]")

    g_old = width_ce >> 1
    c_old = iv_ce[0] + g_old
    r_old = width_ce & 1
    _require(r_old == 0, f"Expected r_old == 0, got {r_old}")
    old_discrepancy = Fraction(c_old, S) - mid_ce
    _require(old_discrepancy == Fraction(1, 5 * S), f"Unexpected old discrepancy: {old_discrepancy}")
    old_contains_mid = (Fraction(c_old - r_old, S) <= mid_ce <= Fraction(c_old + r_old, S))
    _require(not old_contains_mid, "Old r = (u - l) & 1 logic should FAIL on [1/4, 7/20]")

    s_samples = [Fraction(-1), Fraction(-7, 10), Fraction(-3, 10), Fraction(0),
                 Fraction(3, 10), Fraction(7, 10), Fraction(1)]
    for axis in (1, 2, 3):
        tm_ce = C.tm2_var(iv_ce, axis)
        _require(tm_ce[10] == 1, f"Expected r == 1 in W4 tm2_var, got {tm_ce[10]}")
        if axis in (1, 2):
            lo_a, hi_a, _, _ = C.tm2_avg_2d(tm_ce)
            _require(Fraction(lo_a, S) <= mid_ce <= Fraction(hi_a, S),
                     f"W4 tm2_avg_2d failed on [1/4, 7/20] axis={axis}")
        for sv in s_samples:
            exact_val = ((Fraction(1) - sv) * a_ce + (Fraction(1) + sv) * b_ce) * Fraction(1, 2)
            poly_val = Fraction(tm_ce[0], S) + Fraction(tm_ce[axis], S) * sv
            rad_val = Fraction(tm_ce[10], S)
            _require(poly_val - rad_val <= exact_val <= poly_val + rad_val,
                     f"W4 pointwise failed on [1/4, 7/20] axis={axis} s={sv}")

    rng = random.Random(20270404)
    non_dyadic_dens = [3, 5, 6, 7, 9, 10, 11, 12, 13, 15, 17, 19, 20, 21, 25, 30, 35, 37, 45, 50, 60, 75, 100]
    even_w_count = 0
    odd_w_count = 0
    old_bug_hits = 0

    grid_s = [Fraction(-1), Fraction(0), Fraction(1)]
    pts_2d = [(s1, s2) for s1 in grid_s for s2 in grid_s]
    for _ in range(16):
        pts_2d.append((Fraction(rng.randint(-100, 100), 100), Fraction(rng.randint(-100, 100), 100)))

    def rand_non_dyadic_interval():
        da = rng.choice(non_dyadic_dens)
        db = rng.choice(non_dyadic_dens)
        na = rng.randint(1, da - 1)
        nb = rng.randint(1, db - 1)
        fa, fb = Fraction(na, da), Fraction(nb, db)
        if fa == fb:
            fb = fa + Fraction(1, rng.choice(non_dyadic_dens))
        elif fa > fb:
            fa, fb = fb, fa
        return fa, fb

    for _ in range(200):
        xa, xb = rand_non_dyadic_interval()
        ya, yb = rand_non_dyadic_interval()
        x_iv = (C.iv_from_frac(xa)[0], C.iv_from_frac(xb)[1])
        y_iv = (C.iv_from_frac(ya)[0], C.iv_from_frac(yb)[1])

        for iv_pair, fa, fb in ((x_iv, xa, xb), (y_iv, ya, yb)):
            w = iv_pair[1] - iv_pair[0]
            if (w & 1) == 0:
                even_w_count += 1
                c_o = iv_pair[0] + (w >> 1)
                if Fraction(c_o, S) != (fa + fb) * Fraction(1, 2):
                    old_bug_hits += 1
            else:
                odd_w_count += 1

        x_tm = C.tm2_var(x_iv, 1)
        y_tm = C.tm2_var(y_iv, 2)
        _require(x_tm[10] == 1 and y_tm[10] == 1, "Expected r == 1 for tm2_var")

        mx_ex = (xa + xb) * Fraction(1, 2)
        my_ex = (ya + yb) * Fraction(1, 2)
        lx, hx, _, _ = C.tm2_avg_2d(x_tm)
        ly, hy, _, _ = C.tm2_avg_2d(y_tm)
        _require(Fraction(lx, S) <= mx_ex <= Fraction(hx, S), "x midpoint containment failed")
        _require(Fraction(ly, S) <= my_ex <= Fraction(hy, S), "y midpoint containment failed")

        an, ad = rng.randint(-7, 7), rng.randint(1, 7)
        bn, bd = rng.randint(-7, 7), rng.randint(1, 7)
        gn, gd = rng.randint(-10, 10), rng.randint(1, 10)
        alpha = Fraction(an, ad)
        beta = Fraction(bn, bd)
        gamma = Fraction(gn, gd)

        comb_tm = C.tm2_add(
            C.tm2_add(C.tm2_scale_rat(x_tm, an, ad), C.tm2_scale_rat(y_tm, bn, bd)),
            C.tm2_const_iv(C.iv_from_frac(gamma)),
        )
        exact_avg = alpha * mx_ex + beta * my_ex + gamma
        lc, hc, _, _ = C.tm2_avg_2d(comb_tm)
        _require(Fraction(lc, S) <= exact_avg <= Fraction(hc, S),
                 f"Affine combination average containment failed: {exact_avg} not in [{Fraction(lc, S)}, {Fraction(hc, S)}]")

        for s1, s2 in pts_2d:
            xv = ((Fraction(1) - s1) * xa + (Fraction(1) + s1) * xb) * Fraction(1, 2)
            yv = ((Fraction(1) - s2) * ya + (Fraction(1) + s2) * yb) * Fraction(1, 2)
            exact_pt = alpha * xv + beta * yv + gamma
            c_pt = (Fraction(comb_tm[0], S) + Fraction(comb_tm[1], S) * s1 + Fraction(comb_tm[2], S) * s2)
            r_pt = Fraction(comb_tm[10], S)
            _require(c_pt - r_pt <= exact_pt <= c_pt + r_pt,
                     f"Affine pointwise containment failed at ({s1}, {s2})")

    _require(even_w_count > 50 and odd_w_count > 50, "Sweep should cover both even and odd widths")
    _require(old_bug_hits > 50, "Expected frequent old-formula failures on non-dyadic even-width intervals")
    print(f"  PASS: [1/4, 7/20] counterexample confirmed (old formula fails by +1/(5*2^56), W4 passes); "
          f"200 non-dyadic boxes x 25 pts verified (even_w={even_w_count}, odd_w={odd_w_count}, "
          f"old_formula_failures={old_bug_hits}).", flush=True)
    return {
        "pass": True,
        "counterexample_1_4_7_20_old_failed": True,
        "counterexample_1_4_7_20_w4_passed": True,
        "sweep_boxes": 200,
        "even_width_intervals": even_w_count,
        "odd_width_intervals": odd_w_count,
        "old_formula_midpoint_failures_in_sweep": old_bug_hits,
    }


def main():
    t0 = time.perf_counter()
    r1 = test_1_static_ast_zero_float_audit()
    test_2_constants_and_iv_ops()
    test_3_sincos_exhaustive()
    test_4_tm2_primitives()
    test_5_norm_and_phi_A()
    r6 = test_6_tails_and_negative_controls()
    test_7_box_consistency_vs_float_reference()
    r8 = test_8_rational_box_affine_regression()
    dt = time.perf_counter() - t0

    cert_path = os.path.join(THIS_DIR, "certify_m1nl_linear_mode_w4.py")
    ver_path = os.path.abspath(__file__)
    cert_sha = hashlib.sha256(open(cert_path, "rb").read()).hexdigest()
    ver_sha = hashlib.sha256(open(ver_path, "rb").read()).hexdigest()

    receipt = {
        "schema_version": "verify_certifier_primitives_final_receipt_v1",
        "utc_timestamp": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "python_version": sys.version.split()[0],
        "runtime_seconds": round(dt, 3),
        "certifier_script_sha256": cert_sha,
        "verifier_script_sha256": ver_sha,
        "all_8_suites_passed": True,
        "suites": {
            "suite_1_static_ast_audit": r1,
            "suite_2_constants_and_iv_ops": {"pass": True, "random_trials": 500},
            "suite_3_sincos_sampled": {"pass": True, "points_tested": 2000},
            "suite_4_tm2_primitives": {"pass": True, "random_trials": 25, "points_per_trial": 47},
            "suite_5_norm_and_phi_A": {"pass": True, "exact_norm_sq": "50239/82944"},
            "suite_6_tails_guards_and_neg_controls": r6,
            "suite_7_box_consistency_vs_independent_finite_resolution_float_reference": {
                "pass": True,
                "boxes_tested": 8,
                "float_tolerance": "1e-12",
                "discretization": "2048_trapezoidal_chi_cells_24_radial_harmonics_4x4_outer_GL_IEEE754_binary64",
            },
            "suite_8_rational_box_affine_regression": r8,
        },
    }
    out_path = os.path.join(THIS_DIR, "verify_certifier_primitives_final_receipt.json")
    out_bytes = (json.dumps(receipt, indent=2, sort_keys=True) + "\n").encode("utf-8")
    _require(b"\r" not in out_bytes, "CRLF detected in final receipt")
    with open(out_path, "wb") as f:
        f.write(out_bytes)

    print(f"\n[ALL 8 INDEPENDENT FINAL PRIMITIVE & REGRESSION SUITES PASSED in {dt:.2f}s]", flush=True)
    print(f"Wrote receipt ({len(out_bytes)} bytes) to {out_path}", flush=True)


if __name__ == "__main__":
    main()
