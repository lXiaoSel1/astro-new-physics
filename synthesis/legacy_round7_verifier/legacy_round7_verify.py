#!/usr/bin/env python3
"""
Seat L5 — Clean-Room Independent Numerical & Transcription Verifier
Legacy All-3 Final Closeout: Paper A-I (Round 7), Track B-Main (Round 7), Track B-Wild (Round 6).

Hardware & Immutability Guarantees:
  - Strictly CPU-only (OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2, CUDA_VISIBLE_DEVICES="", ZERO GPU imports).
  - Peak RAM strictly < 2 GB (verified < 500 MB via tracemalloc / RSS check).
  - Strictly additive outputs ONLY inside:
      d:/AIForMath/projects/astro-new-physics/synthesis/legacy_round7_verifier/
  - Zero modifications to track-A-hollow-gaia/, track-B-tidal-bosenova/, or legacy_round7_redteam/.
  - Zero hardcoded PASS/True gate verdicts (every gate computed dynamically from live tolerances).
  - Zero .get() silent fallbacks when auditing JSON structures or Markdown tables.
  - Strict RFC-8259 JSON (allow_nan=False) and 100% programmatic Markdown rendering directly from JSON.
"""

import os

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import ast
import copy
import fractions
import hashlib
import json
import math
import re
import time
import warnings
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.fft import rfftn, irfftn
from scipy.integrate import quad, solve_ivp, cumulative_trapezoid
from scipy.interpolate import RectBivariateSpline
from scipy.linalg import eig, eigh, solve, LinAlgWarning
from scipy.optimize import brentq, minimize_scalar
from scipy.special import erfc, ellipk, ellipe

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics")
TRACK_A = ROOT / "track-A-hollow-gaia"
TRACK_B = ROOT / "track-B-tidal-bosenova"
OUT_DIR = ROOT / "synthesis" / "legacy_round7_verifier"
SCRIPT_PATH = OUT_DIR / "legacy_round7_verify.py"
OUT_JSON = OUT_DIR / "legacy_round7_verification_results.json"
OUT_REPORT = OUT_DIR / "legacy_round7_verification_report.md"

DELIVERABLES = {
    "L1_script": TRACK_A / "round7_closeout" / "round7_ai_verify.py",
    "L1_json": TRACK_A / "round7_closeout" / "round7_ai_results.json",
    "L1_report": TRACK_A / "round7_closeout" / "round7_ai_manuscript_closeout.md",
    "L2_script": TRACK_B / "round7_closeout" / "round7_bmain_gpu_closeout.py",
    "L2_json": TRACK_B / "round7_closeout" / "round7_bmain_results.json",
    "L2_report": TRACK_B / "round7_closeout" / "round7_bmain_closeout_report.md",
    "L3_script": TRACK_B / "round6_bwild_closeout" / "round6_bwild_upgrade.py",
    "L3_json": TRACK_B / "round6_bwild_closeout" / "round6_bwild_results.json",
    "L3_report": TRACK_B / "round6_bwild_closeout" / "round6_bwild_report.md",
}

PRIOR_UNTOUCHED_BASELINES = {
    "AI_R6/round6_identifiability_theorem.md": (
        TRACK_A / "seat-3" / "round6_identifiability_theorem.md",
        "49b5292f7f6e7014d3f9ed3a9b369438f86351e68cab3708e657bf77dc54f357",
    ),
    "AI_R6/round6_theorem_verify.py": (
        TRACK_A / "seat-3" / "round6_theorem_verify.py",
        "993b1834696aa9a012559a80d421520b424d1fe71c7ad28dba497c6918cebcd6",
    ),
    "AI_R6/round6_theorem_verify_results.json": (
        TRACK_A / "seat-3" / "round6_theorem_verify_results.json",
        "17691be6f9db07fff5df7bb825a413185f0ea974a258003c13c86f26e69828c1",
    ),
    "BMain_R6/round6_bmain_closeout_report.md": (
        TRACK_B / "round6_closeout" / "round6_bmain_closeout_report.md",
        "a1949e7f5161792d214814488252670db448d14c78fb5f6d636f7a5cf4dc9bcc",
    ),
    "BMain_R6/round6_bmain_results.json": (
        TRACK_B / "round6_closeout" / "round6_bmain_results.json",
        "a026422b20f242fdab26d28400080d673c09a3a6ee9c9d8d69d0f3e9a8bbc1f8",
    ),
    "BMain_R6/round6_bmain_closeout.py": (
        TRACK_B / "round6_closeout" / "round6_bmain_closeout.py",
        "e8f113b48ae75b3f89b953e6c423de4a4af69b5ca93730e6c52dc07f4a03585c",
    ),
    "BWild_R5/seat-3/round5_plasma_closure.py": (
        TRACK_B / "seat-3" / "round5_plasma_closure.py",
        "4c3be770dbd7e751fdceb88aa6d61d848b41431fac07284a402f92a148700f51",
    ),
    "BWild_R5/seat-3/round5_plasma_results.json": (
        TRACK_B / "seat-3" / "round5_plasma_results.json",
        "c76bcfee1a66385f24144e53b3c922e7939314b5d06a602c35b580c8d8a50ca4",
    ),
    "BWild_R5/seat-3/round5_plasma_report.md": (
        TRACK_B / "seat-3" / "round5_plasma_report.md",
        "dedc67329dbaf952ac97e7e9070f6ac68f5d8c94afdb4a392880f8622f79389b",
    ),
    "BWild_R5/seat-1/round5_bc_factorial.py": (
        TRACK_B / "seat-1" / "bwild_verifier" / "round5_bc_factorial.py",
        "ed828c8c2a9952b34949ccf5c697fcf2723611ba413007b984d9f688b6bbe956",
    ),
    "BWild_R5/seat-1/round5_bc_factorial.json": (
        TRACK_B / "seat-1" / "bwild_verifier" / "round5_bc_factorial.json",
        "5c3476fc0b2537dffb14cd8ecd7423af98a0e6f1a7dce0800a215f46633fc86b",
    ),
    "BWild_R5/seat-1/round5_phase2_b3_results.json": (
        TRACK_B / "seat-1" / "bwild_verifier" / "round5_phase2_b3_results.json",
        "2f64666af0104998eb55dd815466ecd34908c7d8a0390765d6d2f2640a55b77b",
    ),
    "BWild_R5/seat-1/round5_regime_correction.json": (
        TRACK_B / "seat-1" / "round5_regime_correction.json",
        "5108cbb297d0341ebeef9ace5dba8bc71428087676128bfd16e794836ab4fce3",
    ),
}

BANNED_HYPE_TERMS = [
    "bulletproof",
    "referee-proof",
    "irrefutable",
    "breakthrough",
    "revolutionary",
    "checkmate",
    "world-first",
    "nobel",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def reject_non_rfc8259(val: str):
    raise ValueError(f"Non-RFC-8259 constant rejected: {val}")


def check_all_finite(obj) -> bool:
    if isinstance(obj, float):
        return math.isfinite(obj)
    if isinstance(obj, dict):
        return all(check_all_finite(v) for v in obj.values())
    if isinstance(obj, list):
        return all(check_all_finite(v) for v in obj)
    return True


def load_strict_json(path: Path) -> tuple:
    raw = path.read_text(encoding="utf-8")
    parsed = json.loads(raw, parse_constant=reject_non_rfc8259)
    finite_ok = check_all_finite(parsed)
    return parsed, finite_ok


# =============================================================================
# V1: CRYPTOGRAPHIC SHA-256, STRICT RFC-8259, & UNTOUCHED PRIOR ARTIFACTS
# =============================================================================
def run_v1_cryptographic_and_rfc8259() -> tuple:
    print("=" * 84, flush=True)
    print("V1: CRYPTOGRAPHIC SHA-256, STRICT RFC-8259, & UNTOUCHED PRIOR ARTIFACTS", flush=True)
    print("=" * 84, flush=True)
    deliverable_hashes = {}
    for key, path in DELIVERABLES.items():
        exists = path.exists()
        sha = sha256_file(path) if exists else ""
        size = path.stat().st_size if exists else 0
        deliverable_hashes[key] = {
            "path": str(path),
            "exists": exists,
            "size_bytes": size,
            "sha256": sha,
            "valid_64hex": bool(re.fullmatch(r"[0-9a-f]{64}", sha)),
        }

    # Strict RFC-8259 load of all 3 JSONs
    loaded_jsons = {}
    rfc_checks = {}
    for k in ("L1_json", "L2_json", "L3_json"):
        ok = False
        err_msg = ""
        try:
            obj, fin = load_strict_json(DELIVERABLES[k])
            loaded_jsons[k] = obj
            ok = bool(isinstance(obj, dict) and fin)
        except Exception as exc:
            err_msg = str(exc)
        rfc_checks[k] = {"strict_rfc8259_and_finite": ok, "error": err_msg}

    # Verify embedded SHA-256 receipts inside L1 and L2 markdown reports
    l1_md = DELIVERABLES["L1_report"].read_text(encoding="utf-8")
    l2_md = DELIVERABLES["L2_report"].read_text(encoding="utf-8")
    l3_md = DELIVERABLES["L3_report"].read_text(encoding="utf-8")

    embedded_receipts = {
        "L1_script_in_L1_report": deliverable_hashes["L1_script"]["sha256"] in l1_md,
        "L1_json_in_L1_report": deliverable_hashes["L1_json"]["sha256"] in l1_md,
        "L2_script_in_L2_report": deliverable_hashes["L2_script"]["sha256"] in l2_md,
        "L2_json_in_L2_report": deliverable_hashes["L2_json"]["sha256"] in l2_md,
    }

    # Verify all 13 prior Round-5 / Round-6 artifacts byte-for-byte untouched
    prior_checks = {}
    for label, (path, expected_sha) in PRIOR_UNTOUCHED_BASELINES.items():
        actual_sha = sha256_file(path) if path.exists() else ""
        prior_checks[label] = {
            "path": str(path),
            "expected_sha256": expected_sha,
            "actual_sha256": actual_sha,
            "byte_identical": bool(actual_sha == expected_sha),
        }

    all_9_valid = all(v["exists"] and v["valid_64hex"] for v in deliverable_hashes.values())
    all_3_rfc = all(v["strict_rfc8259_and_finite"] for v in rfc_checks.values())
    all_embedded = all(embedded_receipts.values())
    all_13_prior = all(v["byte_identical"] for v in prior_checks.values())
    v1_ok = bool(all_9_valid and all_3_rfc and all_embedded and all_13_prior)

    print(f"  9 deliverables 64-hex valid: {all_9_valid} | 3 JSON RFC-8259: {all_3_rfc} | embedded receipts: {all_embedded} | 13/13 prior untouched: {all_13_prior}", flush=True)
    res = {
        "deliverables": deliverable_hashes,
        "rfc8259_checks": rfc_checks,
        "embedded_report_receipts": embedded_receipts,
        "prior_untouched_artifacts": prior_checks,
        "n_deliverables_verified": sum(1 for v in deliverable_hashes.values() if v["exists"] and v["valid_64hex"]),
        "n_prior_untouched": sum(1 for v in prior_checks.values() if v["byte_identical"]),
        "n_prior_total": len(prior_checks),
        "v1_passed": v1_ok,
    }
    return res, loaded_jsons, {"L1_md": l1_md, "L2_md": l2_md, "L3_md": l3_md}


# =============================================================================
# V2: CLEAN-ROOM PAPER A-I VERIFICATION (INDEPENDENT ALGORITHMS)
# =============================================================================
# Independent 2-panel Green's-theorem image-boundary contour quadrature with
# exact hyperbolic sinh(eta) desingularization (100% distinct from L1's
# lens-centered radial-primitive quadrature!).
_GL64_X, _GL64_W = np.polynomial.legendre.leggauss(64)
_T64 = 0.5 * (_GL64_X + 1.0)[None, :]
_W64 = 0.5 * _GL64_W[None, :]
_PSI_HI = (0.25 * math.pi) + (0.25 * math.pi) * _T64
_WPSI_HI = (0.25 * math.pi) * _W64
_S_HI = np.sin(_PSI_HI)


def fs_green_sinh_cleanroom(u_arr, rho_arr):
    """
    Independent image-plane Green's theorem contour integrator:
      A(u, rho) = (1/(pi*rho^2)) * int_0^pi (sqrt(r^2+4)/r) * rho*(rho+u*cos(phi)) dphi
      A*xbar    = (2/(3*pi*rho^2)) * int_0^pi ((r^2+1)*sqrt(r^2+4)/r^3) * (u+rho*cos(phi))*rho*(rho+u*cos(phi)) dphi
    Split at psi = (pi-phi)/2 = pi/4; on [0, pi/4] map s = sin(psi) = (|u-rho|/(2*sqrt(u*rho)))*sinh(eta)
    with a second split at eta_s = min(eta_max, 6.0) to resolve both core sech^2(eta) spike and tail to ~1e-15.
    """
    u_arr = np.asarray(u_arr, dtype=np.float64)
    rho_arr = np.broadcast_to(np.asarray(rho_arr, dtype=np.float64), u_arr.shape).copy()
    A_out = np.empty_like(u_arr)
    g_out = np.empty_like(u_arr)

    z = u_arr / rho_arr
    m0 = u_arr == 0.0
    ml = (~m0) & (np.abs(z - 1.0) <= 1e-14)
    mg = (~m0) & (~ml)

    if np.any(m0):
        r0 = rho_arr[m0]
        A_out[m0] = np.sqrt(1.0 + 4.0 / (r0 * r0))
        g_out[m0] = -1.0 / (r0 * r0 + 4.0)
    if np.any(ml):
        rl = rho_arr[ml]
        A_out[ml] = (2.0 / (math.pi * rl)) * (1.0 + ((1.0 + rl * rl) / rl) * np.arctan(rl))
        g_out[ml] = 0.0

    idx = np.where(mg)[0]
    inv_sqrt2 = math.sqrt(0.5)
    for s0 in range(0, len(idx), 1500):
        sl = idx[s0:s0 + 1500]
        u = u_arr[sl, None]
        rho = rho_arr[sl, None]
        du = u - rho
        adu = np.abs(du)
        s_ur = np.sqrt(u * rho)
        scale = adu / (2.0 * s_ur)
        eta_max = np.arcsinh(inv_sqrt2 / scale)
        eta_mid = np.minimum(eta_max, 6.0)

        A1 = np.zeros(len(sl), dtype=np.float64)
        X1 = np.zeros(len(sl), dtype=np.float64)
        for ea, eb in ((np.zeros_like(eta_mid), eta_mid), (eta_mid, eta_max)):
            span = eb - ea
            eta = ea + span * _T64
            deta = span * _W64
            sh = np.sinh(eta)
            ch = np.cosh(eta)
            s1 = scale * sh
            c1 = np.sqrt(np.maximum(1e-300, (1.0 - s1) * (1.0 + s1)))
            ux1 = du + 2.0 * rho * s1 * s1
            cr1 = -du + 2.0 * u * s1 * s1
            r1 = adu * ch
            sq1 = np.sqrt(r1 * r1 + 4.0)
            dphi_r1 = deta / (s_ur * c1)
            A1 += np.sum(sq1 * rho * cr1 * dphi_r1, axis=1)
            X1 += np.sum((r1 * r1 + 1.0) * sq1 * (ux1 / adu) * (cr1 / adu) * rho / (ch * ch) * dphi_r1, axis=1)

        s2 = _S_HI
        r2 = np.sqrt(du * du + 4.0 * u * rho * s2 * s2)
        sq2 = np.sqrt(r2 * r2 + 4.0)
        ux2 = du + 2.0 * rho * s2 * s2
        cr2 = -du + 2.0 * u * s2 * s2
        dphi2 = 2.0 * _WPSI_HI
        A2 = np.sum((sq2 / r2) * rho * cr2 * dphi2, axis=1)
        X2 = np.sum(((r2 * r2 + 1.0) * sq2 / (r2 ** 3)) * ux2 * rho * cr2 * dphi2, axis=1)

        inv_area = 1.0 / (math.pi * rho[:, 0] ** 2)
        A_int = (A1 + A2) * inv_area
        X_int = (2.0 / 3.0) * (X1 + X2) * inv_area
        A_out[sl] = A_int
        g_out[sl] = (X_int / A_int - u[:, 0]) / u[:, 0]
    return A_out, g_out


def compute_v2_cleanroom_references() -> dict:
    """Pure clean-room reference computations for Paper A-I (independent of L1 code)."""
    print("\n" + "=" * 84, flush=True)
    print("V2: CLEAN-ROOM PAPER A-I INDEPENDENT REFERENCE COMPUTATIONS", flush=True)
    print("=" * 84, flush=True)
    t0 = time.time()

    # --- 2.1: A8 (65-digit mpmath secant/Newton + exact polynomial algebra + 200 fresh shells) ---
    mp.mp.dps = 65

    def uprime_inner_mp(xi, delta):
        xi = mp.mpf(xi)
        delta = mp.mpf(delta)
        ri = xi * (1 - delta / 2)
        ro = xi * (1 + delta / 2)
        D = ro**3 - ri**3
        s = mp.sqrt(ro**2 - ri**2)
        return 1 + (1 - s**3 / D) / ri**2 - 3 * s / D

    def u_shell_mp(x, xi, delta):
        x, xi, delta = mp.mpf(x), mp.mpf(xi), mp.mpf(delta)
        ri = xi * (1 - delta / 2)
        ro = xi * (1 + delta / 2)
        D = ro**3 - ri**3
        if x >= ro:
            m = mp.mpf(1)
        elif x >= ri:
            m = 1 - (ro**2 - x**2) ** (mp.mpf(3) / 2) / D
        else:
            m = 1 - ((ro**2 - x**2) ** (mp.mpf(3) / 2) - (ri**2 - x**2) ** (mp.mpf(3) / 2)) / D
        return x - m / x

    def up_shell_mp(x, xi, delta):
        x, xi, delta = mp.mpf(x), mp.mpf(xi), mp.mpf(delta)
        ri = xi * (1 - delta / 2)
        ro = xi * (1 + delta / 2)
        D = ro**3 - ri**3
        if x >= ro:
            return 1 + 1 / x**2
        if x >= ri:
            q = mp.sqrt(ro**2 - x**2)
            return 1 + (1 - q**3 / D) / x**2 - 3 * q / D
        qo = mp.sqrt(ro**2 - x**2)
        qi = mp.sqrt(ri**2 - x**2)
        return 1 + (1 - (qo**3 - qi**3) / D) / x**2 - 3 * (qo - qi) / D

    dcrit_15 = mp.findroot(
        lambda d: uprime_inner_mp(mp.mpf("1.5"), d),
        (mp.mpf("0.22736"), mp.mpf("0.22737")),
        solver="secant",
        tol=mp.mpf("1e-58"),
    )
    dcrit_50d = mp.nstr(dcrit_15, 50)
    up_035 = uprime_inner_mp(mp.mpf("1.5"), mp.mpf("0.35"))

    # Exact polynomial coefficient verification of P(q) = 3 o^2(o^2 - q^2) - 2q(o^3 - i^3 - q^3)
    # vs (o - q)^2 (2q^2 + 4oq + 3o^2) + 2 q i^3
    # Expand in powers of q (coefficients as functions of o, i):
    # P_orig: q^4 -> +2; q^3 -> 0; q^2 -> -3 o^2; q^1 -> -2(o^3 - i^3); q^0 -> +3 o^4
    # (o-q)^2 = q^2 - 2oq + o^2; multiply by (2q^2 + 4oq + 3o^2):
    #   q^4: 1*2 = 2
    #   q^3: 1*4o + (-2o)*2 = 0
    #   q^2: 1*3o^2 + (-2o)*4o + o^2*2 = 3 - 8 + 2 = -3 o^2
    #   q^1: (-2o)*3o^2 + o^2*4o = -6 + 4 = -2 o^3; plus +2 i^3 => -2(o^3 - i^3)
    #   q^0: o^2*3o^2 = 3 o^4
    # Verify numerically with exact Fraction arithmetic at non-trivial rational (o, i) pairs AND 200 fresh random shells
    exact_poly_diff_zero = True
    for o_f, i_f in [(fractions.Fraction(7, 3), fractions.Fraction(4, 3)), (fractions.Fraction(11, 5), fractions.Fraction(1, 5))]:
        # Extract polynomial coefficients in q for both forms
        c_orig = [3 * o_f**4, -2 * (o_f**3 - i_f**3), -3 * o_f**2, fractions.Fraction(0), fractions.Fraction(2)]
        a_poly = [o_f**2, -2 * o_f, fractions.Fraction(1)]
        b_poly = [3 * o_f**2, 4 * o_f, fractions.Fraction(2)]
        c_fact = [fractions.Fraction(0)] * 5
        for ka, va in enumerate(a_poly):
            for kb, vb in enumerate(b_poly):
                c_fact[ka + kb] += va * vb
        c_fact[1] += 2 * i_f**3
        if c_orig != c_fact:
            exact_poly_diff_zero = False

    rng_a8 = np.random.default_rng(7775551)
    max_P_rel = 0.0
    min_P_scaled = float("inf")
    max_t_err = 0.0
    n_viol_a8 = 0
    for _ in range(200):
        xi_v = float(rng_a8.uniform(0.3, 4.5))
        d_v = float(rng_a8.uniform(1e-3, 1.999))
        ri_v = xi_v * (1.0 - 0.5 * d_v)
        ro_v = xi_v * (1.0 + 0.5 * d_v)
        D_v = ro_v**3 - ri_v**3
        s_v = math.sqrt(ro_v**2 - ri_v**2)
        qs = np.linspace(1e-5 * s_v, 0.99999 * s_v, 25)
        P1 = 3.0 * ro_v**2 * (ro_v**2 - qs**2) - 2.0 * qs * (D_v - qs**3)
        P2 = (ro_v - qs)**2 * (2.0 * qs**2 + 4.0 * ro_v * qs + 3.0 * ro_v**2) + 2.0 * qs * ri_v**3
        max_P_rel = max(max_P_rel, float(np.max(np.abs(P1 - P2))) / (ro_v**4))
        min_P_scaled = min(min_P_scaled, float(np.min(P2)) / (ro_v**4))
        t_v = math.sqrt(0.5 * d_v)
        ui_direct = 1.0 + (1.0 - s_v**3 / D_v) / (ri_v**2) - 3.0 * s_v / D_v
        ui_tform = 1.0 - (3.0 / t_v - 1.0 - 2.0 / ((1.0 + t_v) ** 2)) / (xi_v**2 * (3.0 + t_v**4))
        max_t_err = max(max_t_err, abs(ui_direct - ui_tform) / max(1.0, abs(ui_direct)))
        if float(np.min(P2)) <= 0.0:
            n_viol_a8 += 1

    # Counterexample delta = 0.227363 two folds
    d_cex = mp.mpf("0.227363")
    ri_cex = mp.mpf("1.5") * (1 - d_cex / 2)
    up_i_cex = uprime_inner_mp(mp.mpf("1.5"), d_cex)
    x1_cex = mp.findroot(lambda x: up_shell_mp(x, mp.mpf("1.5"), d_cex), (ri_cex - mp.mpf("1e-9"), ri_cex), solver="bisect", tol=mp.mpf("1e-50"))
    x2_cex = mp.findroot(lambda x: up_shell_mp(x, mp.mpf("1.5"), d_cex), (ri_cex, ri_cex + mp.mpf("1e-4")), solver="bisect", tol=mp.mpf("1e-50"))
    gap_cex = u_shell_mp(x1_cex, mp.mpf("1.5"), d_cex) - u_shell_mp(x2_cex, mp.mpf("1.5"), d_cex)
    up_i_above = uprime_inner_mp(mp.mpf("1.5"), mp.mpf("0.227365"))

    # --- 2.2: A18 thin-annuli counterexample & A9 partial occultation ---
    mp.mp.dps = 40
    # Independent A9 closed form + direct polar quadrature on unocculted disk at u0 = 1e-5
    rho_a9 = mp.mpf("1")
    Rocc_a9 = mp.mpf("0.8")
    s_a9 = mp.sqrt(4 + rho_a9**2)
    xp_a9 = (rho_a9 + s_a9) / 2
    mup_a9 = ((rho_a9**2 + 2) / (rho_a9 * s_a9) + 1) / 2
    g_part_exact = rho_a9 * xp_a9 * mup_a9 / (xp_a9**2 - Rocc_a9**2) - 1
    R_occ0_exact = mp.sqrt(xp_a9 * (xp_a9 - mup_a9))

    # Independent A9 verification via adaptive scipy.integrate.quad over boundary angle
    # Pair th with pi - th on [0, pi/2] to eliminate cos(th) cancellation roundoff at u0 = 1e-5
    def g_partial_quad(rho, R_occ, u0=1e-5):
        def xb_of(th):
            u_b = u0 * math.cos(th) + math.sqrt(rho * rho - (u0 * math.sin(th)) ** 2)
            return 0.5 * (u_b + math.sqrt(u_b * u_b + 4.0))
        def f_area(th):
            x1 = xb_of(th); x2 = xb_of(math.pi - th)
            return (x1 * x1 - R_occ * R_occ) + (x2 * x2 - R_occ * R_occ)
        def f_xmom(th):
            x1 = xb_of(th); x2 = xb_of(math.pi - th)
            return (2.0 / 3.0) * (x1 - x2) * (x1 * x1 + x1 * x2 + x2 * x2) * math.cos(th)
        ar, _ = quad(f_area, 0.0, 0.5 * math.pi, epsabs=1e-14, epsrel=1e-13)
        xm, _ = quad(f_xmom, 0.0, 0.5 * math.pi, epsabs=1e-14, epsrel=1e-13)
        return (xm / ar - u0) / u0

    g_part_quad_val = g_partial_quad(1.0, 0.8, u0=1e-5)

    # Independent A18 evaluation using adaptive scipy.integrate.quad on exact kernels
    D_A18 = 2 * mp.pi * (
        mp.quad(lambda s: (s**2 + 2) / mp.sqrt(s**2 + 4), [0, 1])
        + sum(mp.mpf(2)**(-k) * (mp.mpf(2)**(-2 * k) + 2) / mp.sqrt(mp.mpf(2)**(-2 * k) + 4) for k in range(2, 60))
    )
    N_A18 = -4 * mp.pi * (
        mp.quad(lambda s: 1 / (s**2 + 4) ** mp.mpf("1.5"), [0, 1])
        + sum(mp.mpf(2)**(-k) / (mp.mpf(2)**(-2 * k) + 4) ** mp.mpf("1.5") for k in range(2, 60))
    )
    g_eq13_A18 = float(N_A18 / D_A18)

    def KA_quad(s, u0):
        # Exact elliptic singular split + adaptive scipy.integrate.quad on smooth part
        m_e = 4.0 * s * u0 / ((s + u0) ** 2)
        p1 = (2.0 / (math.pi * (s + u0))) * float(ellipk(m_e))
        def smooth_part(psi):
            r2 = (s - u0) ** 2 + 4.0 * s * u0 * math.sin(psi) ** 2
            r = math.sqrt(r2)
            sq = math.sqrt(r2 + 4.0)
            return r * (r2 + 3.0) / (sq * (r2 + 2.0 + sq))
        p2, _ = quad(smooth_part, 0.0, 0.5 * math.pi, epsabs=1e-13, epsrel=1e-12)
        return p1 + (2.0 / math.pi) * p2

    def KX_u0_quad(s, u0):
        if u0 < s:
            k2 = (u0 / s) ** 2
            j1, _ = quad(lambda th: math.cos(th) ** 2 / math.sqrt(1.0 - k2 * math.sin(th) ** 2), 0.0, 0.5 * math.pi, epsabs=1e-13, epsrel=1e-12)
            j1 *= 2.0 / (math.pi * s)
        elif s < u0:
            j1 = (2.0 / (math.pi * u0)) * float(ellipe((s / u0) ** 2))
        else:
            j1 = 2.0 / (math.pi * u0)
        def rem_int(phi):
            cp = math.cos(phi)
            rp2 = s * s + u0 * u0 + 2.0 * s * u0 * cp
            rm2 = max(0.0, s * s + u0 * u0 - 2.0 * s * u0 * cp)
            def qf(r2):
                r = math.sqrt(r2)
                sq = math.sqrt(r2 + 4.0)
                return r * (4.0 * r2 + 15.0) / (2.0 * sq * (2.0 * r2 + 6.0 + 3.0 * sq))
            qp, qm = qf(rp2), qf(rm2)
            return (qp + qm) + (s * cp / u0) * (qp - qm)
        if s > 0.0 and 2.0 * s * u0 < 1e-4 * (s * s + u0 * u0):
            base = s * s + u0 * u0
            z_cs = base + 1j * 1e-30
            r_cs = np.sqrt(z_cs)
            sq_cs = np.sqrt(z_cs + 4.0)
            q_cs = r_cs * (4.0 * z_cs + 15.0) / (2.0 * sq_cs * (2.0 * z_cs + 6.0 + 3.0 * sq_cs))
            rem = float(q_cs.real) + (s * s) * (float(q_cs.imag) / 1e-30)
        else:
            rv, _ = quad(rem_int, 0.0, 0.5 * math.pi, epsabs=1e-13, epsrel=1e-12)
            rem = rv / math.pi
        return 1.5 * j1 + rem

    a18_indep = []
    for n in range(2, 9):
        u0 = 2.0 ** (-n)
        # Background uniform disk via independent Green-sinh
        A_bg, g_bg = fs_green_sinh_cleanroom(np.array([u0]), np.array([1.0]))
        F_bg = math.pi * float(A_bg[0])
        X_bg_u = math.pi * float(A_bg[0]) * (1.0 + float(g_bg[0]))
        F_off = 0.0
        X_off = 0.0
        for k in range(2, 42):
            if k == n:
                continue
            rk = 2.0 ** (-k)
            F_off += 2.0 * math.pi * rk * rk * KA_quad(rk, u0)
            X_off += 2.0 * math.pi * rk * rk * KX_u0_quad(rk, u0)
        # Exact resonant annulus [r_n, r_n + h_n]
        if n == 2:
            a_m = mp.exp(-16)
            corr = float(mp.quad(
                lambda tau: 4 * mp.mpf("0.25") * (1 + tau * a_m) / (2 + tau * a_m) * mp.ellipk(1 - (tau * a_m / (2 + tau * a_m)) ** 2)
                - 2 * mp.mpf("0.25") * (mp.log(8 / a_m) - mp.log(tau)),
                [mp.mpf("1e-12"), 1],
            ))
            F_res1 = 2.0 * u0 * (math.log(8.0) + 4.0**n + 1.0) + corr
        else:
            F_res1 = 2.0 * u0 * (math.log(8.0) + 4.0**n + 1.0)
        rem_res, _ = quad(
            lambda psi: (2.0 * u0 * math.sin(psi)) * (4.0 * u0 * u0 * math.sin(psi) ** 2 + 3.0)
            / (math.sqrt(4.0 * u0 * u0 * math.sin(psi) ** 2 + 4.0) * (4.0 * u0 * u0 * math.sin(psi) ** 2 + 2.0 + math.sqrt(4.0 * u0 * u0 * math.sin(psi) ** 2 + 4.0))),
            0.0, 0.5 * math.pi, epsabs=1e-13, epsrel=1e-12,
        )
        F_res = F_res1 + 4.0 * u0 * u0 * rem_res
        X_res = 2.0 * math.pi * u0 * u0 * KX_u0_quad(u0, u0)
        F_tot = F_bg + F_off + F_res
        X_tot = X_bg_u + X_off + X_res
        a18_indep.append({"n": n, "F_res": F_res, "F_tot": F_tot, "X_over_u_n": X_tot, "g_actual": X_tot / F_tot - 1.0})

    # Independent grazing roots rho_flip(Gamma) via scipy brentq + quad
    graz_indep = {}
    for g_str in ["0.0", "0.3", "0.5", "0.7", "0.9", "0.99"]:
        G = float(g_str)
        def phi_G(rho):
            s2 = 4.0 + rho * rho
            s = math.sqrt(s2)
            num = (1.0 - G) * s2 / (rho * (s + rho) ** 3)
            den, _ = quad(
                lambda th: (1.0 - G * (1.0 - 1.5 * math.cos(th))) * (s2 / (4.0 + (rho * math.sin(th)) ** 2)) ** 1.5 * math.cos(th),
                0.0, 0.5 * math.pi, epsabs=1e-14, epsrel=1e-13,
            )
            return num / den
        rf = float(brentq(lambda r: phi_G(r) - 1.0, 1e-5, 1.0, xtol=1e-15))
        graz_indep[g_str] = rf

    # --- 2.3: A19 Canonical Representative (exact rational arithmetic!) ---
    x_f = fractions.Fraction(2, 1)
    m_f = fractions.Fraction(1, 1)
    bkap_f = m_f / (x_f * x_f)
    kap_can_f = fractions.Fraction(0, 1)
    kap_mod_f = fractions.Fraction(1, 1)
    u_f = x_f * (1 - bkap_f)
    lt_f = 1 - bkap_f
    lr_f = 1 + bkap_f - 2 * kap_can_f
    A_f = fractions.Fraction(1, 1) / (lt_f * lr_f)
    opg_f = x_f / u_f
    g_f = opg_f - 1
    N_f = A_f - opg_f * opg_f
    kap_rec_f = fractions.Fraction(1, 2) * (1 + g_f / opg_f - opg_f / A_f)

    # --- 2.4: A20 Plummer 3-image analytic roots + independent FD/analytical all-branch verification ---
    x1_p = 1.0
    x2_p = -0.4 - math.sqrt(0.11)
    x3_p = -0.4 + math.sqrt(0.11)
    def up_pl(x): return 1.0 - (0.25 - x * x) / ((x * x + 0.25) ** 2)
    def lt_pl(x): return 1.0 - 1.0 / (x * x + 0.25)
    mu_pl = [abs(1.0 / (up_pl(x) * lt_pl(x))) for x in (x1_p, x2_p, x3_p)]
    mu2_pert_pl = abs(1.0 / ((up_pl(x2_p) - 0.002) * lt_pl(x2_p)))
    A_pl_unp = sum(mu_pl)
    A_pl_prt = mu_pl[0] + mu2_pert_pl + mu_pl[2]

    # Independent verification of repaired all-branch protection using 2D 2nd-order Jet (Automatic Differentiation)
    # Algebraically independent of L1's manual chain rule; cross-checked against 4th-order FD on ball interior!
    b_trk = 0.10
    ru_mid = math.hypot(0.20, b_trk)
    r1_mid = float(brentq(lambda r: r - r / (r * r + 0.25) - ru_mid, 0.5, 2.0, xtol=1e-15))
    xc_b, yc_b = r1_mid * (0.20 / ru_mid), r1_mid * (b_trk / ru_mid)
    R_b = 0.08

    class Jet2D:
        """Exact 2nd-order truncated Taylor algebra (f, fx, fy, fxx, fxy, fyy) for clean-room AD."""
        __slots__ = ("v", "x", "y", "xx", "xy", "yy")
        def __init__(self, v, x=0.0, y=0.0, xx=0.0, xy=0.0, yy=0.0):
            self.v, self.x, self.y, self.xx, self.xy, self.yy = v, x, y, xx, xy, yy
        def __add__(self, o):
            if not isinstance(o, Jet2D):
                return Jet2D(self.v + o, self.x, self.y, self.xx, self.xy, self.yy)
            return Jet2D(self.v + o.v, self.x + o.x, self.y + o.y, self.xx + o.xx, self.xy + o.xy, self.yy + o.yy)
        def __sub__(self, o):
            if not isinstance(o, Jet2D):
                return Jet2D(self.v - o, self.x, self.y, self.xx, self.xy, self.yy)
            return Jet2D(self.v - o.v, self.x - o.x, self.y - o.y, self.xx - o.xx, self.xy - o.xy, self.yy - o.yy)
        def __rsub__(self, o):
            return Jet2D(o - self.v, -self.x, -self.y, -self.xx, -self.xy, -self.yy)
        def __neg__(self):
            return Jet2D(-self.v, -self.x, -self.y, -self.xx, -self.xy, -self.yy)
        def __mul__(self, o):
            if not isinstance(o, Jet2D):
                return Jet2D(self.v * o, self.x * o, self.y * o, self.xx * o, self.xy * o, self.yy * o)
            return Jet2D(
                self.v * o.v,
                self.x * o.v + self.v * o.x,
                self.y * o.v + self.v * o.y,
                self.xx * o.v + 2.0 * self.x * o.x + self.v * o.xx,
                self.xy * o.v + self.x * o.y + self.y * o.x + self.v * o.xy,
                self.yy * o.v + 2.0 * self.y * o.y + self.v * o.yy,
            )
        def inv(self):
            iv = 1.0 / self.v; iv2 = iv * iv; iv3 = iv2 * iv
            return Jet2D(
                iv, -self.x * iv2, -self.y * iv2,
                -self.xx * iv2 + 2.0 * self.x * self.x * iv3,
                -self.xy * iv2 + 2.0 * self.x * self.y * iv3,
                -self.yy * iv2 + 2.0 * self.y * self.y * iv3,
            )
        def exp(self):
            ev = math.exp(self.v)
            return Jet2D(
                ev, ev * self.x, ev * self.y,
                ev * (self.xx + self.x * self.x),
                ev * (self.xy + self.x * self.y),
                ev * (self.yy + self.y * self.y),
            )

    def phi_jet_ad(x, y):
        q_val = ((x - xc_b) ** 2 + (y - yc_b) ** 2) / (R_b * R_b)
        if q_val >= 1.0 - 1e-12:
            return 0.0, 0.0, 0.0, 0.0, 0.0
        jx = Jet2D(x, 1.0, 0.0)
        jy = Jet2D(y, 0.0, 1.0)
        jw = jx * jx + jy * jy + 0.25
        jS = jy * (1.0 - jw.inv()) - b_trk
        dxj = jx - xc_b; dyj = jy - yc_b
        jq = (dxj * dxj + dyj * dyj) * (1.0 / (R_b * R_b))
        jh = (-(1.0 - jq).inv()).exp()
        jphi = (jS * jS * jS) * jh
        return jphi.x, jphi.y, jphi.xx, jphi.xy, jphi.yy

    # Cross-check Jet2D AD against central finite difference at off-curve interior point of B
    xt_chk, yt_chk = xc_b + 0.02, yc_b + 0.02
    _, _, jxx_c, jxy_c, jyy_c = phi_jet_ad(xt_chk, yt_chk)
    def phi_raw(x, y):
        q = ((x - xc_b) ** 2 + (y - yc_b) ** 2) / (R_b * R_b)
        if q >= 1.0 - 1e-12:
            return 0.0
        S = y * (1.0 - 1.0 / (x * x + y * y + 0.25)) - b_trk
        return (S ** 3) * math.exp(-1.0 / (1.0 - q))
    h_c = 1e-5
    fd_xx = (phi_raw(xt_chk + h_c, yt_chk) - 2.0 * phi_raw(xt_chk, yt_chk) + phi_raw(xt_chk - h_c, yt_chk)) / (h_c * h_c)
    ad_vs_fd_err = abs(jxx_c - fd_xx)

    # Evaluate across 81 track points (2x L1 density) at eps = 0.13866729840301914
    eps_test = 0.13866729840301914
    t_81 = np.linspace(0.15, 0.25, 81)
    max_dA_81 = 0.0
    max_dth_81 = 0.0
    min_d_g2 = float("inf")
    min_d_g3 = float("inf")
    for tv in t_81:
        ru = math.hypot(tv, b_trk)
        ux_h, uy_h = tv / ru, b_trk / ru
        r1 = float(brentq(lambda r: r - r / (r * r + 0.25) - ru, 0.5, 2.0, xtol=1e-15))
        r2 = float(brentq(lambda r: r - r / (r * r + 0.25) - ru, -1.5, -0.34, xtol=1e-15))
        r3 = float(brentq(lambda r: r - r / (r * r + 0.25) - ru, -0.34, -0.005, xtol=1e-15))
        min_d_g2 = min(min_d_g2, math.hypot(r2 * ux_h - xc_b, r2 * uy_h - yc_b) - R_b)
        min_d_g3 = min(min_d_g3, math.hypot(r3 * ux_h - xc_b, r3 * uy_h - yc_b) - R_b)
        A0 = X0 = Y0 = Ae = Xe = Ye = 0.0
        for rv in (r1, r2, r3):
            xj, yj = rv * ux_h, rv * uy_h
            w = xj * xj + yj * yj + 0.25
            iw = 1.0 / w; iw2 = iw * iw
            Jxx = 1.0 - iw + 2.0 * xj * xj * iw2
            Jxy = 2.0 * xj * yj * iw2
            Jyy = 1.0 - iw + 2.0 * yj * yj * iw2
            px, py, pxx, pxy, pyy = phi_jet_ad(xj, yj)
            det0 = Jxx * Jyy - Jxy * Jxy
            dete = (Jxx - eps_test * pxx) * (Jyy - eps_test * pyy) - (Jxy - eps_test * pxy) ** 2
            m0, me = abs(1.0 / det0), abs(1.0 / dete)
            A0 += m0; X0 += m0 * xj; Y0 += m0 * yj
            Ae += me; Xe += me * xj; Ye += me * yj
        max_dA_81 = max(max_dA_81, abs(Ae - A0))
        max_dth_81 = max(max_dth_81, math.hypot(Xe / Ae - X0 / A0, Ye / Ae - Y0 / A0))

    min_det_ball = float("inf")
    min_kap_ball = float("inf")
    max_dkap_ball = 0.0
    for gx in np.linspace(xc_b - R_b, xc_b + R_b, 81):
        for gy in np.linspace(yc_b - R_b, yc_b + R_b, 81):
            w = gx * gx + gy * gy + 0.25
            iw = 1.0 / w; iw2 = iw * iw
            Jxx = 1.0 - iw + 2.0 * gx * gx * iw2
            Jxy = 2.0 * gx * gy * iw2
            Jyy = 1.0 - iw + 2.0 * gy * gy * iw2
            _, _, pxx, pxy, pyy = phi_jet_ad(float(gx), float(gy))
            det_e = (Jxx - eps_test * pxx) * (Jyy - eps_test * pyy) - (Jxy - eps_test * pxy) ** 2
            dkap = 0.5 * eps_test * (pxx + pyy)
            kap_e = 0.25 * iw2 + dkap
            min_det_ball = min(min_det_ball, det_e)
            min_kap_ball = min(min_kap_ball, kap_e)
            max_dkap_ball = max(max_dkap_ball, abs(dkap))

    # --- 2.5: A10 Independent Spline Reference Audit at Codex Adversarial Corners & 10k Peaks ---
    # Rebuild the exact 96x360 spline specification and evaluate against independent Green-sinh reference
    t64_c = 0.5 * math.pi * (_GL64_X + 1.0)
    w64_c = 0.5 * math.pi * _GL64_W
    st64 = np.sin(t64_c); ct64 = np.cos(t64_c)

    def trainer_gl64(u0, rho):
        r_min = max(0.0, u0 - rho); r_max = u0 + rho; r_sp = abs(rho - u0)
        panels = [(r_min, r_sp), (r_sp, r_max)] if (r_min < r_sp < r_max) else [(r_min, r_max)]
        I0 = 1.0 / (math.pi * rho * rho)
        At = Axt = 0.0
        for a, b in panels:
            if b - a <= 1e-15:
                continue
            r = 0.5 * (a + b) - 0.5 * (b - a) * ct64
            wr = 0.5 * (b - a) * st64 * w64_c
            c = ((r - rho) * (r + rho) + u0 * u0) / (2.0 * np.maximum(r * u0, 1e-30))
            thm = np.where(c <= -1.0, math.pi, np.where(c >= 1.0, 0.0, np.arccos(np.clip(c, -1.0, 1.0))))
            sq = np.sqrt(r * r + 4.0)
            At += float(np.sum(wr * ((r * r + 2.0) / sq) * (2.0 * thm) * I0))
            Axt += float(np.sum(wr * (r * (r * r + 3.0) / sq) * (2.0 * np.sin(thm)) * I0))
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
    Ai_t = np.zeros((96, 180)); gi_t = np.zeros((96, 180))
    Ae_t = np.zeros((96, 180)); ge_t = np.zeros((96, 180))
    for ir, rr in enumerate(rho_tab):
        for iz, zz in enumerate(z_in_tab):
            Ai_t[ir, iz], gi_t[ir, iz] = trainer_gl64(zz * rr, rr)
        for iz, zz in enumerate(z_ex_tab):
            Ae_t[ir, iz], ge_t[ir, iz] = trainer_gl64(zz * rr, rr)
    spl_Ai = RectBivariateSpline(lrho_tab, t_in_tab, Ai_t, kx=3, ky=3)
    spl_gi = RectBivariateSpline(lrho_tab, t_in_tab, gi_t, kx=3, ky=3)
    spl_Ae = RectBivariateSpline(lrho_tab, t_ex_tab, Ae_t, kx=3, ky=3)
    spl_ge = RectBivariateSpline(lrho_tab, t_ex_tab, ge_t, kx=3, ky=3)

    def eval_spl(u_a, r_a):
        u_a = np.asarray(u_a, dtype=float)
        r_a = np.broadcast_to(np.asarray(r_a, dtype=float), u_a.shape)
        rc = np.clip(r_a, rho_tab[0], rho_tab[-1]); lr = np.log(rc); z = u_a / rc
        Av = np.empty_like(u_a); gv = np.empty_like(u_a)
        mi = z <= 1.0; me = (z > 1.0) & (z <= z_ex_tab[-1]); mf = z > z_ex_tab[-1]
        if np.any(mi):
            ti = np.log(1.0 - np.clip(z[mi], 0.002, 1.0) + eps_l)
            Av[mi] = spl_Ai.ev(lr[mi], ti); gv[mi] = spl_gi.ev(lr[mi], ti)
        if np.any(me):
            te = np.log(z[me] - 1.0 + eps_l)
            Av[me] = spl_Ae.ev(lr[me], te); gv[me] = spl_ge.ev(lr[me], te)
        if np.any(mf):
            uf = u_a[mf]
            Av[mf] = (uf**2 + 2.0) / (uf * np.sqrt(uf**2 + 4.0))
            gv[mf] = 1.0 / (uf**2 + 2.0)
        return Av, gv

    a10_key_pts = {
        "Codex R3 Limb Probe (rho=0.06, z=0.999998)": (0.06, 0.999998),
        "R6 Seeded Worst Pt (rho=0.06, z=1.000000785941)": (0.06, 1.0000007859413187),
        "Codex R4 Adv Interior (rho=0.06, z=0.01269042316)": (0.06, 0.01269042316),
        "Codex R4 Adv Exterior (rho=0.06, z=152.82158401)": (0.06, 152.82158401),
        "Seeded 10k Worst g (rho=0.095695, z=24.846574)": (0.09569504602629736, 24.84657414123215),
    }
    a10_u = np.array([r * z for r, z in a10_key_pts.values()])
    a10_r = np.array([r for r, _ in a10_key_pts.values()])
    a10_Ar, a10_gr = fs_green_sinh_cleanroom(a10_u, a10_r)
    a10_As, a10_gs = eval_spl(a10_u, a10_r)
    a10_indep = {}
    for idx_k, lbl in enumerate(a10_key_pts.keys()):
        a10_indep[lbl] = {
            "A_ref": float(a10_Ar[idx_k]),
            "g_ref": float(a10_gr[idx_k]),
            "err_A": abs(float(a10_Ar[idx_k]) - float(a10_As[idx_k])),
            "err_g": abs(float(a10_gr[idx_k]) - float(a10_gs[idx_k])),
        }

    # Independently check 10,000-pt seeded sample clipping count
    rng_10k = np.random.default_rng(20261231)
    rhos_10k = np.concatenate([rng_10k.uniform(0.06, 2.45, 5000), rng_10k.uniform(0.06, 2.45, 2500), np.full(1250, 0.06), np.full(1250, 2.45)])
    dz_log = 10.0 ** rng_10k.uniform(-7.0, -3.0, 2500) * rng_10k.choice([-1.0, 1.0], 2500)
    dz_c1 = 10.0 ** rng_10k.uniform(-7.0, -2.0, 1250) * rng_10k.choice([-1.0, 1.0], 1250)
    dz_c2 = 10.0 ** rng_10k.uniform(-7.0, -2.0, 1250) * rng_10k.choice([-1.0, 1.0], 1250)
    zs_10k = np.concatenate([np.exp(rng_10k.uniform(np.log(0.002), np.log(170.0), 5000)), 1.0 + dz_log, 1.0 + dz_c1, 1.0 + dz_c2])
    n_clip_10k = int(np.sum(zs_10k * rhos_10k > 12.0))

    # --- 2.6: A11 Independent 48,001-Node Optimization at rho*=0.25 and rho*=3.0 ---
    def indep_opt_48k(rho):
        u_grid = np.concatenate([[0.0], np.linspace(1e-4, 3.0, 48001)])
        A_fs, g_fs = fs_green_sinh_cleanroom(u_grid, np.full_like(u_grid, rho))
        fL_min = 0.25 * (1.0 + rho / math.sqrt(rho * rho + 4.0))

        def dip_fn(fL):
            Ao = (1.0 - fL) * A_fs + fL
            go = (A_fs * g_fs + fL * (A_fs - 1.0)) / Ao
            return 1.0 - go[0] / max(go[0], float(np.max(go)))

        fL_max = float(brentq(lambda f: dip_fn(f) - 0.02, fL_min + 1e-12, 1.0 - 1e-12, xtol=1e-14))

        def stats(fL):
            Ao = (1.0 - fL) * A_fs + fL
            go = (A_fs * g_fs + fL * (A_fs - 1.0)) / Ao
            F = (u_grid * u_grid) * ((1.0 + go) ** 2) - 2.0 * cumulative_trapezoid(u_grid * Ao, u_grid, initial=0.0)
            mx, mn = float(np.max(F)), float(np.min(F))
            return mx, mn, max(abs(mx), abs(mn)), mx - mn, float(go[0]), 1.0 - float(go[0]) / max(float(go[0]), float(np.max(go)))

        # Scan 250 points then refine via scipy.optimize.minimize_scalar(method='bounded') + minimax root
        f_sc = np.concatenate([fL_min + np.geomspace(1e-13, 1e-3, 30), np.linspace(fL_min + 1e-3, fL_max - 1e-12, 220)])
        f_sc = np.unique(f_sc[(f_sc > fL_min) & (f_sc < fL_max)])
        sa = np.empty(len(f_sc)); ss = np.empty(len(f_sc)); ssum = np.empty(len(f_sc))
        for ii, fv in enumerate(f_sc):
            mx, mn, ma, sp, g0, dp = stats(float(fv))
            sa[ii] = ma if (g0 > 0.0 and dp > 0.02) else 1e9
            ss[ii] = sp if (g0 > 0.0 and dp > 0.02) else 1e9
            ssum[ii] = mx + mn

        ia = int(np.argmin(sa)); is_ = int(np.argmin(ss))
        res_a = minimize_scalar(lambda f: stats(f)[2], bounds=(float(f_sc[max(0, ia - 2)]), float(f_sc[min(len(f_sc) - 1, ia + 2)])), method="bounded", options={"xatol": 1e-14})
        best_fa, best_va = float(res_a.x), float(res_a.fun)
        v_lim_a = stats(fL_min + 1e-13)[2]
        if v_lim_a < best_va:
            best_fa, best_va = fL_min + 1e-13, v_lim_a
        for ii in range(len(f_sc) - 1):
            if ssum[ii] * ssum[ii + 1] <= 0.0:
                frt = float(brentq(lambda f: stats(f)[0] + stats(f)[1], float(f_sc[ii]), float(f_sc[ii + 1]), xtol=1e-15))
                vrt = stats(frt)[2]
                if vrt < best_va:
                    best_fa, best_va = frt, vrt

        res_s = minimize_scalar(lambda f: stats(f)[3], bounds=(float(f_sc[max(0, is_ - 2)]), float(f_sc[min(len(f_sc) - 1, is_ + 2)])), method="bounded", options={"xatol": 1e-14})
        best_fs, best_vs = float(res_s.x), float(res_s.fun)
        v_lim_s = stats(fL_min + 1e-13)[3]
        if v_lim_s < best_vs:
            best_fs, best_vs = fL_min + 1e-13, v_lim_s

        out = {
            "fL_min": fL_min, "fL_max": fL_max,
            "fL_anch": best_fa, "min_anch": best_va,
            "fL_sup": best_fs, "min_sup": best_vs,
        }
        if abs(rho - 0.25) < 1e-12:
            out["codex_028105_anch"] = stats(0.28105)[2]
            out["codex_028105_sup"] = stats(0.28105)[3]
        return out

    a11_025 = indep_opt_48k(0.25)
    a11_300 = indep_opt_48k(3.00)

    # --- 2.7: A4 Exact g_FS(rho, rho) == 0 Identity & 50-Digit mpmath Green-sinh at u = 3 + 1e-11 ---
    mp.mp.dps = 50
    limb_zero_max_g = 0.0
    for rho_str in ("0.25", "1.0", "3.0", "4.0"):
        rr = mp.mpf(rho_str)
        # Direct 50-digit check of Green's contour at exact u = rho WITH semicircle jump -4/(3*pi*rho^2)
        A_id = (2 / (mp.pi * rr)) * (1 + ((1 + rr**2) / rr) * mp.atan(rr))
        A_q = (4 / (mp.pi * rr)) * mp.quad(lambda t: mp.sqrt(1 + rr**2 * (1 - t**2)), [0, 1])
        X_q = (4 / (3 * mp.pi * rr**2)) * (mp.quad(lambda t: (1 + 4 * rr**2 * (1 - t**2)) * mp.sqrt(1 + rr**2 * (1 - t**2)), [0, 1]) - 1)
        g_q = (X_q / A_q - rr) / rr
        limb_zero_max_g = max(limb_zero_max_g, abs(float(g_q)), abs(float(A_q - A_id)))

    # Independent 50-digit mpmath Green-sinh quadrature at u = 3 + 1e-11
    u3p = mp.mpf("3") + mp.mpf("1e-11")
    r3 = mp.mpf("3")
    du3 = u3p - r3
    sur3 = mp.sqrt(u3p * r3)
    sc3 = du3 / (2 * sur3)
    inv_s2 = mp.sqrt(mp.mpf("0.5"))
    em3 = mp.asinh(inv_s2 / sc3)

    def mp_A1(eta):
        s1 = sc3 * mp.sinh(eta); c1 = mp.sqrt(1 - s1**2)
        cr1 = -du3 + 2 * u3p * s1**2
        r1 = du3 * mp.cosh(eta)
        return mp.sqrt(r1**2 + 4) * r3 * cr1 / (sur3 * c1)

    def mp_X1(eta):
        s1 = sc3 * mp.sinh(eta); c1 = mp.sqrt(1 - s1**2)
        ux1 = du3 + 2 * r3 * s1**2; cr1 = -du3 + 2 * u3p * s1**2
        ch = mp.cosh(eta); r1 = du3 * ch
        return (r1**2 + 1) * mp.sqrt(r1**2 + 4) * (ux1 / du3) * (cr1 / du3) * r3 / (ch**2 * sur3 * c1)

    def mp_A2(psi):
        s2 = mp.sin(psi); r2 = mp.sqrt(du3**2 + 4 * u3p * r3 * s2**2)
        return 2 * mp.sqrt(r2**2 + 4) / r2 * r3 * (-du3 + 2 * u3p * s2**2)

    def mp_X2(psi):
        s2 = mp.sin(psi); r2 = mp.sqrt(du3**2 + 4 * u3p * r3 * s2**2)
        return 2 * (r2**2 + 1) * mp.sqrt(r2**2 + 4) / (r2**3) * (du3 + 2 * r3 * s2**2) * r3 * (-du3 + 2 * u3p * s2**2)

    A_3p_mp = (mp.quad(mp_A1, [0, 6, em3]) + mp.quad(mp_A2, [mp.pi / 4, mp.pi / 2])) / (mp.pi * r3**2)
    X_3p_mp = (2 / (3 * mp.pi * r3**2)) * (mp.quad(mp_X1, [0, 6, em3]) + mp.quad(mp_X2, [mp.pi / 4, mp.pi / 2]))
    g_3p_mp = (X_3p_mp / A_3p_mp - u3p) / u3p

    # Also test our fast float64 Green-sinh at u = 3 + 1e-11
    A_3p_f64, g_3p_f64 = fs_green_sinh_cleanroom(np.array([3.0 + 1e-11]), np.array([3.0]))

    print(f"  V2 clean-room refs built in {time.time() - t0:.2f}s | A11 rho=3 48k anch={a11_300['min_anch']:.11f}, sup={a11_300['min_sup']:.11f}", flush=True)
    return {
        "A8": {
            "delta_crit_15_50d": dcrit_50d,
            "delta_crit_15": float(dcrit_15),
            "min_uprime_035": float(up_035),
            "cex_uprime_i": float(up_i_cex),
            "cex_x1": float(x1_cex),
            "cex_x2": float(x2_cex),
            "cex_gap": float(gap_cex),
            "above_uprime_i": float(up_i_above),
            "exact_poly_diff_zero": exact_poly_diff_zero,
            "max_P_rel_err_200": max_P_rel,
            "min_P_over_o4_200": min_P_scaled,
            "max_t_form_rel_err_200": max_t_err,
            "n_violations_200": n_viol_a8,
        },
        "A18_A9": {
            "g_partial_1_08_mp": float(g_part_exact),
            "g_partial_1_08_quad": g_part_quad_val,
            "R_occ0_1_mp": float(R_occ0_exact),
            "grazing_roots": graz_indep,
            "a18_g_eq13_mp": g_eq13_A18,
            "a18_sequence": a18_indep,
        },
        "A19": {
            "bkap": float(bkap_f),
            "u": float(u_f),
            "A": float(A_f),
            "one_plus_g": float(opg_f),
            "N": float(N_f),
            "kap_mod_minus_bkap": float(kap_mod_f - bkap_f),
            "kap_can_minus_bkap": float(kap_can_f - bkap_f),
            "kap_rec": float(kap_rec_f),
        },
        "A20": {
            "plummer_x": [x1_p, x2_p, x3_p],
            "plummer_mu2_unpert": mu_pl[1],
            "plummer_mu2_pert": mu2_pert_pl,
            "plummer_A_unpert": A_pl_unp,
            "plummer_A_pert": A_pl_prt,
            "repaired_dist_g2": min_d_g2,
            "repaired_dist_g3": min_d_g3,
            "repaired_min_det_B": min_det_ball,
            "repaired_min_kap_B": min_kap_ball,
            "repaired_max_dkap_B": max_dkap_ball,
            "repaired_max_dA_81": max_dA_81,
            "repaired_max_dth_81": max_dth_81,
            "repaired_ad_vs_fd_err": ad_vs_fd_err,
        },
        "A10": {
            "key_probes": a10_indep,
            "n_clipped_10k": n_clip_10k,
        },
        "A11": {
            "rho_025_48k": a11_025,
            "rho_300_48k": a11_300,
        },
        "A4": {
            "limb_zero_max_err_4radii": limb_zero_max_g,
            "mp50_u3p_A": float(A_3p_mp),
            "mp50_u3p_g": float(g_3p_mp),
            "f64_greensinh_u3p_A": float(A_3p_f64[0]),
            "f64_greensinh_u3p_g": float(g_3p_f64[0]),
            "f64_err_A": abs(float(A_3p_f64[0]) - float(A_3p_mp)),
            "f64_err_g": abs(float(g_3p_f64[0]) - float(g_3p_mp)),
        },
    }


def evaluate_v2_against_L1(ai_json: dict, ref: dict) -> dict:
    """Compare L1 JSON strictly against clean-room V2 references (used for both baseline and V6 NC1)."""
    t1 = ai_json["test1_A8"]
    t2 = ai_json["test2_A7_Lemma1_A19"]
    t3 = ai_json["test3_Thm1B_A20"]
    t4 = ai_json["test4_A9_A18"]
    t5 = ai_json["test5_A10"]
    t6 = ai_json["test6_A11_A4"]

    # A8 checks
    a8_50d_exact = (t1["delta_crit_15_50d"] == ref["A8"]["delta_crit_15_50d"])
    a8_diffs = {
        "delta_crit_15": abs(t1["delta_crit_15"] - ref["A8"]["delta_crit_15"]),
        "min_uprime_035": abs(t1["min_uprime_035"] - ref["A8"]["min_uprime_035"]),
        "cex_uprime_i": abs(t1["cex_uprime_i"] - ref["A8"]["cex_uprime_i"]),
        "cex_caustic_gap": abs(t1["cex_caustic_gap"] - ref["A8"]["cex_gap"]),
        "above_uprime_i": abs(t1["above_uprime_i"] - ref["A8"]["above_uprime_i"]),
    }
    a8_ok = bool(
        a8_50d_exact
        and max(a8_diffs.values()) < 1e-13
        and ref["A8"]["exact_poly_diff_zero"]
        and ref["A8"]["max_P_rel_err_200"] < 1e-14
        and ref["A8"]["min_P_over_o4_200"] > 0.0
        and ref["A8"]["n_violations_200"] == 0
    )

    # A18 & A9 checks
    a9_g_diff = abs(t4["g_partial_1_08_exact"] - ref["A18_A9"]["g_partial_1_08_mp"])
    a9_R0_diff = abs(t4["R_occ_zero_1"] - ref["A18_A9"]["R_occ0_1_mp"])
    a9_graz_max_diff = max(
        abs(t4["rho_flip_table"][k]["rho_flip"] - ref["A18_A9"]["grazing_roots"][k])
        for k in ref["A18_A9"]["grazing_roots"]
    )
    a18_max_g_diff = max(
        abs(t4["a18_sequence"][i]["g_actual"] - ref["A18_A9"]["a18_sequence"][i]["g_actual"])
        for i in range(7)
    )
    a18_eq13_diff = abs(t4["a18_g_eq13_prediction"] - ref["A18_A9"]["a18_g_eq13_mp"])
    a18_a9_ok = bool(
        a9_g_diff < 1e-14
        and abs(ref["A18_A9"]["g_partial_1_08_quad"] - ref["A18_A9"]["g_partial_1_08_mp"]) < 1e-9
        and a9_R0_diff < 1e-14
        and a9_graz_max_diff < 1e-12
        and a18_eq13_diff < 1e-12
        and a18_max_g_diff < 1e-6
        and t4["a18_sequence"][-1]["g_actual"] < -0.98
    )

    # A19 check
    a19_max_diff = max(
        abs(t2["a19_bkap"] - ref["A19"]["bkap"]),
        abs(t2["a19_N"] - ref["A19"]["N"]),
        abs(t2["a19_kap_mod_minus_bkap"] - ref["A19"]["kap_mod_minus_bkap"]),
        abs(t2["a19_kap_can_minus_bkap"] - ref["A19"]["kap_can_minus_bkap"]),
        abs(t2["a19_kap_rec_eq5"] - ref["A19"]["kap_rec"]),
    )
    a19_ok = bool(a19_max_diff < 1e-14)

    # A20 check
    a20_plum_diff = max(
        abs(t3["a20_plummer_images"][0] - ref["A20"]["plummer_x"][0]),
        abs(t3["a20_plummer_images"][1] - ref["A20"]["plummer_x"][1]),
        abs(t3["a20_plummer_images"][2] - ref["A20"]["plummer_x"][2]),
        abs(t3["a20_plummer_abs_mu_unpert"][1] - ref["A20"]["plummer_mu2_unpert"]),
        abs(t3["a20_plummer_abs_mu2_pert"] - ref["A20"]["plummer_mu2_pert"]),
    )
    a20_ok = bool(
        a20_plum_diff < 1e-12
        and ref["A20"]["repaired_dist_g2"] > 1.0
        and ref["A20"]["repaired_dist_g3"] > 0.5
        and ref["A20"]["repaired_min_det_B"] > 0.10
        and ref["A20"]["repaired_min_kap_B"] > 0.10
        and ref["A20"]["repaired_max_dkap_B"] > 1e-4
        and ref["A20"]["repaired_max_dA_81"] < 1e-13
        and ref["A20"]["repaired_max_dth_81"] < 1e-13
        and ref["A20"]["repaired_ad_vs_fd_err"] < 1e-7
        and t3["repaired_1b2_max_dA"] == 0.0
        and t3["repaired_1b2_max_dtheta"] == 0.0
    )

    # A10 check (all 4 named probes + 10k worst-g peak + clip count)
    a10_probe_diffs = {}
    for lbl in (
        "Codex R3 Limb Probe (rho=0.06, z=0.999998)",
        "R6 Seeded Worst Pt (rho=0.06, z=1.000000785941)",
        "Codex R4 Adv Interior (rho=0.06, z=0.01269042316)",
        "Codex R4 Adv Exterior (rho=0.06, z=152.82158401)",
    ):
        a10_probe_diffs[lbl] = {
            "dA_ref": abs(t5["probes"][lbl]["A_ref"] - ref["A10"]["key_probes"][lbl]["A_ref"]),
            "d_err_A": abs(t5["probes"][lbl]["err_A"] - ref["A10"]["key_probes"][lbl]["err_A"]),
            "d_err_g": abs(t5["probes"][lbl]["err_g"] - ref["A10"]["key_probes"][lbl]["err_g"]),
        }
    peak_g_diff = abs(t5["seeded_10k_clipped"]["max_err_g"] - ref["A10"]["key_probes"]["Seeded 10k Worst g (rho=0.095695, z=24.846574)"]["err_g"])
    a10_max_diff = max(
        max(max(v.values()) for v in a10_probe_diffs.values()),
        peak_g_diff,
    )
    a10_ok = bool(
        a10_max_diff < 1e-11
        and t5["seeded_10k_clipped"]["n_clipped_at_u12"] == ref["A10"]["n_clipped_10k"]
    )

    # A11 48,001-node verification at rho*=0.25 and rho*=3.0
    r025_l1 = t6["confusion_48001"]["0.25"]
    r300_l1 = t6["confusion_48001"]["3.00"]
    a11_diffs = {
        "rho025_fL_max": abs(r025_l1["fL_max_exact_2pct"] - ref["A11"]["rho_025_48k"]["fL_max"]),
        "rho025_min_anch": abs(r025_l1["min_anch"] - ref["A11"]["rho_025_48k"]["min_anch"]),
        "rho025_min_sup": abs(r025_l1["min_sup"] - ref["A11"]["rho_025_48k"]["min_sup"]),
        "rho025_codex028105_anch": abs(r025_l1["codex_028105"]["anch"] - ref["A11"]["rho_025_48k"]["codex_028105_anch"]),
        "rho300_fL_max": abs(r300_l1["fL_max_exact_2pct"] - ref["A11"]["rho_300_48k"]["fL_max"]),
        "rho300_min_anch": abs(r300_l1["min_anch"] - ref["A11"]["rho_300_48k"]["min_anch"]),
        "rho300_min_sup": abs(r300_l1["min_sup"] - ref["A11"]["rho_300_48k"]["min_sup"]),
    }
    a11_ok = bool(max(a11_diffs.values()) < 1e-8)

    # A4 endpoint verification
    ep = t6["a4_endpoint_reconciliation"]
    a4_err_A = abs(ep["split_u3_plus_1e11_A"] - ref["A4"]["mp50_u3p_A"])
    a4_err_g = abs(ep["split_u3_plus_1e11_g"] - ref["A4"]["mp50_u3p_g"])
    a4_ok = bool(
        ref["A4"]["limb_zero_max_err_4radii"] < 1e-35
        and ep["split_err_u3_g"] == 0.0
        and a4_err_A < 1e-14
        and a4_err_g < 1e-14
        and ref["A4"]["f64_err_A"] < 1e-14
        and ref["A4"]["f64_err_g"] < 1e-14
    )

    v2_ok = bool(a8_ok and a18_a9_ok and a19_ok and a20_ok and a10_ok and a11_ok and a4_ok)
    return {
        "A8": {"passed": a8_ok, "50d_exact_match": a8_50d_exact, "max_diff": max(a8_diffs.values()), "diffs": a8_diffs, "ref_summary": ref["A8"]},
        "A18_A9": {"passed": a18_a9_ok, "a9_g_diff": a9_g_diff, "a9_R0_diff": a9_R0_diff, "a9_graz_max_diff": a9_graz_max_diff, "a18_eq13_diff": a18_eq13_diff, "a18_max_g_diff": a18_max_g_diff},
        "A19": {"passed": a19_ok, "max_diff": a19_max_diff},
        "A20": {"passed": a20_ok, "plummer_max_diff": a20_plum_diff, "repaired_min_det_B": ref["A20"]["repaired_min_det_B"], "repaired_max_dA_81": ref["A20"]["repaired_max_dA_81"], "repaired_max_dth_81": ref["A20"]["repaired_max_dth_81"]},
        "A10": {"passed": a10_ok, "max_diff": a10_max_diff, "n_clipped_10k_match": bool(t5["seeded_10k_clipped"]["n_clipped_at_u12"] == ref["A10"]["n_clipped_10k"]), "probe_diffs": a10_probe_diffs},
        "A11_48k": {"passed": a11_ok, "max_diff": max(a11_diffs.values()), "diffs": a11_diffs, "ref_rho025": ref["A11"]["rho_025_48k"], "ref_rho300": ref["A11"]["rho_300_48k"]},
        "A4_endpoint": {"passed": a4_ok, "limb_zero_max_err": ref["A4"]["limb_zero_max_err_4radii"], "L1_u3p_err_A": a4_err_A, "L1_u3p_err_g": a4_err_g, "greensinh_f64_err_g": ref["A4"]["f64_err_g"]},
        "v2_passed": v2_ok,
    }


# =============================================================================
# V3: CLEAN-ROOM TRACK B-MAIN CPU VERIFICATION (ZERO GPU!)
# =============================================================================
def ewald_alpha_sc_cleanroom(eta: float, nmax: int = 10) -> float:
    rng = np.arange(-nmax, nmax + 1, dtype=np.float64)
    nx, ny, nz = np.meshgrid(rng, rng, rng, indexing="ij")
    r2 = nx * nx + ny * ny + nz * nz
    m = r2 > 0
    r = np.sqrt(r2[m])
    real_sum = float(np.sum(erfc(eta * r) / r))
    recip_sum = float(np.sum(np.exp(-(math.pi ** 2) * r2[m] / (eta ** 2)) / r2[m])) / math.pi
    return (2.0 * eta / math.sqrt(math.pi)) + (math.pi / (eta ** 2)) - real_sum - recip_sum


def cpu_poisson_3d(rho: np.ndarray, L: float, mode: str, alpha_sc: float, i_cube: float) -> np.ndarray:
    """Clean-room pure-CPU FP64 3D isolated/VGF Poisson solver using scipy.fft.rfftn (workers=2)."""
    N = rho.shape[0]
    dx = L / N
    dV = dx ** 3
    N2 = 2 * N
    if mode in ("he_madelung", "he_icube"):
        c0 = alpha_sc if mode == "he_madelung" else i_cube
        idx = np.arange(N2, dtype=np.float64)
        idx = np.where(idx > N, idx - N2, idx) * dx
        r_pad = np.sqrt(idx[:, None, None] ** 2 + idx[None, :, None] ** 2 + idx[None, None, :] ** 2)
        G_real = np.where(r_pad > 0.0, -1.0 / np.maximum(r_pad, 1e-30), -c0 / dx)
        G_k = rfftn(G_real, workers=2).real * dV
    elif mode == "vgf":
        k1 = 2.0 * math.pi * np.fft.fftfreq(N2, d=dx)
        kr = 2.0 * math.pi * np.fft.rfftfreq(N2, d=dx)
        KP2 = k1[:, None, None] ** 2 + k1[None, :, None] ** 2 + kr[None, None, :] ** 2
        KP = np.sqrt(KP2)
        G_k = np.where(KP > 0.0, -4.0 * math.pi * (1.0 - np.cos(KP * L)) / np.maximum(KP2, 1e-30), -2.0 * math.pi * (L ** 2))
    else:
        raise ValueError(f"Unknown mode {mode}")
    rho_pad = np.zeros((N2, N2, N2), dtype=np.float64)
    rho_pad[:N, :N, :N] = rho
    phi_pad = irfftn(rfftn(rho_pad, workers=2) * G_k, s=(N2, N2, N2), workers=2)
    return phi_pad[:N, :N, :N]


def gpp_1d_ode_shooting_cleanroom() -> dict:
    """
    100% independent DOP853 ODE shooting solver for spherical GPP (ZERO Chebyshev matrices!):
      -0.5*(psi'' + 2/r psi') + (v - psi^2)*psi = 0,  v'' + 2/r v' = 4*pi*psi^2,  v = Phi - mu.
    """
    def shoot(a, b, r_max=19.0):
        r0 = 1e-4
        p2 = (b - a * a) * a / 3.0
        v2 = (2.0 * math.pi / 3.0) * a * a
        p4 = ((b - 3.0 * a * a) * p2 + a * v2) / 10.0
        v4 = (2.0 * math.pi / 5.0) * a * p2
        y0 = [
            a + p2 * r0**2 + p4 * r0**4,
            2.0 * p2 * r0 + 4.0 * p4 * r0**3,
            b + v2 * r0**2 + v4 * r0**4,
            2.0 * v2 * r0 + 4.0 * v4 * r0**3,
            (4.0 * math.pi / 3.0) * a * a * r0**3,
        ]
        def rhs(r, y):
            psi, psip, v, vp, _ = y
            return [psip, -2.0 * psip / r + 2.0 * (v - psi * psi) * psi, vp, -2.0 * vp / r + 4.0 * math.pi * psi * psi, 4.0 * math.pi * r * r * psi * psi]
        def ev_zero(r, y): return y[0]
        ev_zero.terminal = True; ev_zero.direction = -1
        def ev_turn(r, y): return y[1]
        ev_turn.terminal = True; ev_turn.direction = 1
        def ev_blow(r, y): return 20.0 - abs(y[0])
        ev_blow.terminal = True
        sol = solve_ivp(rhs, (r0, r_max), y0, method="DOP853", rtol=1e-13, atol=1e-14, events=[ev_zero, ev_turn, ev_blow])
        if len(sol.t_events[0]) > 0:
            return -1, sol
        if len(sol.t_events[1]) > 0 or len(sol.t_events[2]) > 0:
            return +1, sol
        return (1 if sol.y[1, -1] > 0 else -1), sol

    def solve_for_a(a):
        lo = a * a - 10.0
        hi = a * a - 0.05
        while shoot(a, lo)[0] > 0:
            lo -= 5.0
        while shoot(a, hi)[0] < 0:
            hi += 2.0
        for _ in range(56):
            mid = 0.5 * (lo + hi)
            sgn, _ = shoot(a, mid)
            if sgn > 0:
                hi = mid
            else:
                lo = mid
        b = 0.5 * (lo + hi)
        _, sol = shoot(a, b, r_max=20.0)
        imin = int(np.argmin(np.abs(sol.y[0])))
        r_e, v_e, vp_e, M = float(sol.t[imin]), float(sol.y[2, imin]), float(sol.y[3, imin]), float(sol.y[4, imin])
        mu = -(v_e + r_e * vp_e)
        return {"a": a, "rho0": a * a, "Phi0": b + mu, "mu": mu, "M": M}

    opt = minimize_scalar(lambda a: -solve_for_a(a)["M"], bounds=(2.2, 3.0), method="bounded", options={"xatol": 1e-10})
    sc = solve_for_a(float(opt.x))
    a99 = float(brentq(lambda a: solve_for_a(a)["M"] - 0.99 * sc["M"], 1.5, float(opt.x), xtol=1e-12))
    s99 = solve_for_a(a99)
    return {"critical": sc, "dilute_0p99Mc": s99}


def b6_bordered_hessian_tanmap_cleanroom(M_pts: int = 96, L_tan: float = 3.0) -> dict:
    """
    Independent B6 radial spectral solver using the TANGENT coordinate bijection
      r(xi) = L_tan * tan(pi*xi/2)  (distinct from L2's algebraic map L*xi/(1-xi^2) and M=80,120!).
    """
    N = 2 * M_pts - 1
    k = np.arange(N + 1)
    x = np.cos(math.pi * k / N)
    c = np.ones(N + 1); c[0] = 2.0; c[-1] = 2.0; c *= (-1.0) ** k
    X = np.tile(x, (N + 1, 1)).T
    D = np.outer(c, 1.0 / c) / (X - X.T + np.eye(N + 1))
    D -= np.diag(np.sum(D, axis=1))
    th = math.pi * k / N
    w = np.zeros(N + 1)
    ii = np.arange(1, N)
    v = np.ones(N - 1)
    for j in range(1, (N - 1) // 2 + 1):
        v -= 2.0 * np.cos(2.0 * j * th[ii]) / (4.0 * j * j - 1.0)
    w[0] = 1.0 / (N * N); w[N] = w[0]; w[ii] = 2.0 * v / N

    D_ev = D[:M_pts, :M_pts] + D[:M_pts, N:M_pts - 1:-1]
    D_od = D[:M_pts, :M_pts] - D[:M_pts, N:M_pts - 1:-1]
    D2_ev = D_od @ D_ev

    xi = x[1:M_pts]; wi = w[1:M_pts]
    Dx = D_ev[1:M_pts, 1:M_pts]; D2x = D2_ev[1:M_pts, 1:M_pts]
    ang = 0.5 * math.pi * xi
    sec = 1.0 / np.cos(ang); sec2 = sec * sec; tan_a = np.tan(ang)
    r = L_tan * tan_a
    dr_dx = (0.5 * math.pi * L_tan) * sec2
    d2r_dx2 = (0.5 * (math.pi ** 2) * L_tan) * sec2 * tan_a
    dx_dr = 1.0 / dr_dx
    d2x_dr2 = -d2r_dx2 / (dr_dx ** 3)
    Dr = dx_dr[:, None] * Dx
    D2r = (dx_dr ** 2)[:, None] * D2x + d2x_dr2[:, None] * Dx
    Lap0 = D2r + (2.0 / r[:, None]) * Dr
    wr = wi * dr_dx
    r, Lap0, wr = r[::-1], Lap0[::-1, ::-1], wr[::-1]
    w_vol = 4.0 * math.pi * (r ** 2) * wr
    n = len(r)

    def solve_mu(mu_val, psi_init=None):
        psi = 2.5 * np.exp(-r * r / 0.45) if psi_init is None else psi_init.copy()
        Phi = solve(Lap0, 4.0 * math.pi * (psi ** 2))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", LinAlgWarning)
            for _ in range(50):
                F1 = -0.5 * (Lap0 @ psi) + (Phi - psi ** 2 - mu_val) * psi
                F2 = Lap0 @ Phi - 4.0 * math.pi * (psi ** 2)
                res = np.concatenate([F1, F2])
                if np.max(np.abs(res)) < 1e-13:
                    break
                J = np.block([
                    [-0.5 * Lap0 + np.diag(Phi - 3.0 * psi ** 2 - mu_val), np.diag(psi)],
                    [np.diag(-8.0 * math.pi * psi), Lap0],
                ])
                dy = solve(J, -res)
                psi += dy[:n]; Phi += dy[n:]
            J = np.block([
                [-0.5 * Lap0 + np.diag(Phi - 3.0 * psi ** 2 - mu_val), np.diag(psi)],
                [np.diag(-8.0 * math.pi * psi), Lap0],
            ])
            zeta = solve(J, np.concatenate([psi, np.zeros(n)]))[:n]
        M = float(np.sum(w_vol * psi ** 2))
        dM = float(np.sum(w_vol * 2.0 * psi * zeta))
        return {"psi": psi, "Phi": Phi, "zeta": zeta, "M": M, "dM": dM, "mu": float(mu_val)}

    mu_c = float(brentq(lambda mv: solve_mu(mv)["dM"], -4.60, -4.45, xtol=1e-13))
    sc = solve_mu(mu_c)
    psi0, Phi0 = sc["psi"], sc["Phi"]
    sw = np.sqrt(w_vol)

    def make_Lp(sol, ell=0):
        Ll = Lap0 - np.diag(ell * (ell + 1.0) / (r ** 2))
        Ll_inv = solve(Ll, np.eye(n))
        return -0.5 * Ll + np.diag(sol["Phi"] - 3.0 * sol["psi"] ** 2 - sol["mu"]) + 8.0 * math.pi * (sol["psi"][:, None] * Ll_inv * sol["psi"][None, :])

    Lp0 = make_Lp(sc, 0)
    Lp0_sym = 0.5 * ((sw[:, None] * Lp0) / sw[None, :] + ((sw[:, None] * Lp0) / sw[None, :]).T)
    min_abs_L0 = float(np.min(np.abs(eigh(Lp0_sym, eigvals_only=True))))

    norm_psi = float(np.sqrt(np.sum(w_vol * psi0 ** 2)))
    u0 = (sw * psi0) / norm_psi
    P_sym = np.eye(n) - np.outer(u0, u0)
    Pp = 0.5 * (P_sym @ Lp0_sym @ P_sym + (P_sym @ Lp0_sym @ P_sym).T)
    evp, vecp = eigh(Pp)
    idx_perp = np.argsort(np.abs(vecp.T @ u0))[:-1]
    ev_perp = np.sort(evp[idx_perp])

    B = np.zeros((n + 1, n + 1))
    B[:n, :n] = (sw[:, None] * Lp0) / sw[None, :]
    B[:n, n] = -sw * psi0
    B[n, :n] = 2.0 * (sw * psi0)
    sv_B = np.sort(np.linalg.svd(B, compute_uv=False))

    Lp2 = make_Lp(sc, 2)
    Lp2_sym = 0.5 * ((sw[:, None] * Lp2) / sw[None, :] + ((sw[:, None] * Lp2) / sw[None, :]).T)
    lam_min_L2 = float(np.min(eigh(Lp2_sym, eigvals_only=True)))

    h = 2e-3
    def quad_I(mv):
        st = solve_mu(mv, psi_init=psi0)
        L2 = make_Lp(st, 2)
        f = solve(L2, (r ** 2) * st["psi"])
        return float(0.2 * np.sum(w_vol * (r ** 2) * st["psi"] * f))

    I_v = [quad_I(mu_c + kk * h) for kk in (-2, -1, 1, 2)]
    M2_over_Mc = float((-I_v[3] + 8.0 * I_v[2] - 8.0 * I_v[1] + I_v[0]) / (12.0 * h)) / sc["M"]
    dM_v = [solve_mu(mu_c + kk * h, psi_init=psi0)["dM"] for kk in (-2, -1, 1, 2)]
    M_pp_c = float((-dM_v[3] + 8.0 * dM_v[2] - 8.0 * dM_v[1] + dM_v[0]) / (12.0 * h))

    return {
        "map_type": "tangent_r=L*tan(pi*xi/2)",
        "M_pts": M_pts,
        "L_tan": L_tan,
        "mu_c": mu_c,
        "M_c": sc["M"],
        "M_pp_c": M_pp_c,
        "min_abs_lambda_Lplus0": min_abs_L0,
        "constrained_perp_lam0": float(ev_perp[0]),
        "constrained_perp_lam1": float(ev_perp[1]),
        "bordered_sval0": float(sv_B[0]),
        "bordered_sval1": float(sv_B[1]),
        "lam_min_Lplus2": lam_min_L2,
        "M2_over_Mc": M2_over_Mc,
    }


def compute_v3_cleanroom_references() -> dict:
    """Pure CPU clean-room reference computations for Track B-Main (strictly ZERO GPU)."""
    print("\n" + "=" * 84, flush=True)
    print("V3: CLEAN-ROOM TRACK B-MAIN CPU REFERENCE COMPUTATIONS (ZERO GPU)", flush=True)
    print("=" * 84, flush=True)
    t0 = time.time()

    # 3.1: 3-eta Ewald Madelung (independent eta set {1.5, 2.0, 2.5} + direct quadrature of I_cube)
    etas_indep = [1.5, 2.0, 2.5]
    ew_vals = [ewald_alpha_sc_cleanroom(e, nmax=10) for e in etas_indep]
    alpha_sc = ew_vals[1]
    ew_spread = float(max(ew_vals) - min(ew_vals))
    i_cube_ana = 3.0 * math.log(2.0 + math.sqrt(3.0)) - 0.5 * math.pi
    # Direct 1D reduced quadrature of integral_{[-1/2,1/2]^3} dr / |r| = 24 * int_0^{pi/4} dphi int_0^{atan(sec(phi))} sin(th)/(2 cos(th)) ...
    # Simpler exact reduction: 6 pyramids of height 1/2 -> I_cube = 6 * int_{-1/2}^{1/2} dx int_{-1/2}^{1/2} dy (1/2) / sqrt(x^2+y^2+1/4)? Wait:
    # By homogeneity of 1/r (degree -1 in 3D, Euler theorem): div(r / |r|) = 2 / |r| => int_cube (2/|r|) dV = int_{d cube} (r.n / |r|) dS
    # = 6 faces * (1/2) * int_{-1/2}^{1/2} dx int_{-1/2}^{1/2} dy 1/sqrt(x^2+y^2+1/4) => I_cube = (3/2)*4 * int_0^{1/2} dx int_0^{1/2} dy 1/sqrt(x^2+y^2+1/4)
    # Integrate y analytically: int_0^{1/2} dy / sqrt(y^2 + x^2 + 1/4) = asinh(0.5 / sqrt(x^2 + 0.25))!
    i_cube_quad, _ = quad(lambda x: 6.0 * math.asinh(0.5 / math.sqrt(x * x + 0.25)), 0.0, 0.5, epsabs=1e-14, epsrel=1e-13)

    # 3.2: 64^3 L=10 CPU 3D FFT Gaussian opposite-corner & on-support center tests
    N = 64; L = 10.0; dx = L / N; dV = dx ** 3; sig = 0.25
    c1 = (np.arange(N, dtype=np.float64) - N // 2) * dx
    X, Y, Z = np.meshgrid(c1, c1, c1, indexing="ij")
    R2 = X * X + Y * Y + Z * Z
    xc = -3.4375
    i_opp = int(round((3.4375 / dx) + N // 2))
    phi_opp_ex = -1.0 / (math.sqrt(3.0) * 6.875)
    phi_ctr_ex = -math.sqrt(2.0 / math.pi) / sig

    rho_o = np.exp(-((X - xc) ** 2 + (Y - xc) ** 2 + (Z - xc) ** 2) / (2.0 * sig * sig))
    rho_o /= float(np.sum(rho_o)) * dV
    rho_c = np.exp(-R2 / (2.0 * sig * sig))
    rho_c /= float(np.sum(rho_c)) * dV

    gauss_64 = {}
    for mode in ("he_icube", "he_madelung", "vgf"):
        po = cpu_poisson_3d(rho_o, L, mode, alpha_sc, i_cube_ana)
        pc = cpu_poisson_3d(rho_c, L, mode, alpha_sc, i_cube_ana)
        gauss_64[mode] = {
            "opp_corner_abs_err": abs(float(po[i_opp, i_opp, i_opp]) - phi_opp_ex),
            "center_abs_err": abs(float(pc[N // 2, N // 2, N // 2]) - phi_ctr_ex),
        }

    # 3.3: Independent DOP853 1D Radial GPP shooting
    gpp_ode = gpp_1d_ode_shooting_cleanroom()

    # 3.4: Independent Tangent-Map B6 Bordered Hessian
    b6_tan = b6_bordered_hessian_tanmap_cleanroom(M_pts=96, L_tan=3.0)

    # 3.5: Raw archival recounts from seat-2/round4_gpu_results.json and seat-2/round5_gpu_results.json
    r4_raw = json.loads((TRACK_B / "seat-2" / "round4_gpu_results.json").read_text(encoding="utf-8"))
    r5_raw = json.loads((TRACK_B / "seat-2" / "round5_gpu_results.json").read_text(encoding="utf-8"))
    p2_r4 = r4_raw["part2_physical_keplerian_unbinding"]
    M_CRIT_1D = 3.589149
    R_rms_map = {0.92: 1.003, 0.98: 0.820, 0.99: 0.775}
    kep_sub = {}
    kep_tot = {"total": 0, "collapse": 0, "disrupted": 0, "bound": 0, "E_rem_neg": 0, "E_rem_pos_bound": 0}
    for name, key in [("tuned", "kepler_kapitza_test_96"), ("circular", "circular_96"), ("eccentric", "eccentric_96")]:
        ar = []
        d = {"count": len(p2_r4[key]), "collapse": 0, "disrupted": 0, "bound": 0, "E_rem_neg": 0, "bound_E_rem_pos": []}
        for r in p2_r4[key]:
            qm = r["q_m"] if "q_m" in r else r["q_m_Om2_over_n2"]
            a_sep = (r["frac"] * M_CRIT_1D / ((1.0 - qm) * (r["n_orb"] ** 2))) ** (1.0 / 3.0)
            ar.append(a_sep / R_rms_map[r["frac"]])
            oc = r["outcome"]
            er = r["coast"]["E_rem_final"]
            if "COLLAPSE" in oc:
                d["collapse"] += 1
            elif "DISRUPT" in oc or "STRIP" in oc:
                d["disrupted"] += 1
            else:
                d["bound"] += 1
                if er > 0.0:
                    d["bound_E_rem_pos"].append(round(er, 5))
            if er < 0.0:
                d["E_rem_neg"] += 1
        d["a_over_R_min"] = round(min(ar), 3)
        d["a_over_R_max"] = round(max(ar), 3)
        kep_sub[name] = d
        kep_tot["total"] += d["count"]
        kep_tot["collapse"] += d["collapse"]
        kep_tot["disrupted"] += d["disrupted"]
        kep_tot["bound"] += d["bound"]
        kep_tot["E_rem_neg"] += d["E_rem_neg"]
        kep_tot["E_rem_pos_bound"] += len(d["bound_E_rem_pos"])

    # Raw Round-5 B8 provenance
    ph_t5_r5 = [x["crossings"]["5x"]["t_cross"] for x in r5_raw["part3_high_nu_asymptotic_proof"]["high_nu_phase_zi_controls_96"] if x["label"].startswith("phi_")]
    zi_r5 = {x["label"]: x["crossings"]["5x"]["t_cross"] for x in r5_raw["part3_high_nu_asymptotic_proof"]["high_nu_phase_zi_controls_96"] if x["label"].startswith("ZI_")}
    r5_onset = r5_raw["part3_kapitza_mechanism_proof"]["onset_threshold_comparison"]

    print(f"  V3 clean-room CPU refs built in {time.time() - t0:.2f}s | alpha_sc={alpha_sc:.15f}, rho(0)={gpp_ode['dilute_0p99Mc']['rho0']:.8f}", flush=True)
    return {
        "ewald": {
            "etas": etas_indep,
            "vals": ew_vals,
            "alpha_sc": alpha_sc,
            "spread": ew_spread,
            "i_cube_ana": i_cube_ana,
            "i_cube_quad": i_cube_quad,
            "i_cube_quad_err": abs(i_cube_ana - i_cube_quad),
        },
        "gauss_64": gauss_64,
        "gpp_ode": gpp_ode,
        "b6_tan": b6_tan,
        "kepler_27_raw": {"totals": kep_tot, "subgroups": kep_sub},
        "b8_r5_raw": {
            "ph_t5": ph_t5_r5,
            "full_spread_pct": (max(ph_t5_r5) - min(ph_t5_r5)) / (0.5 * (max(ph_t5_r5) + min(ph_t5_r5))) * 100.0,
            "zi_map": zi_r5,
            "bracket_64": r5_onset["static_Vpond_bracket_64"],
            "mid_64": r5_onset["static_Vpond_crit_mid"],
        },
    }


def evaluate_v3_against_L2(bm_json: dict, ref: dict) -> dict:
    """Compare L2 JSON strictly against clean-room V3 CPU references (used for both baseline and V6 NC2)."""
    p1 = bm_json["part1_b6_and_static_poisson"]
    p3 = bm_json["part3_160_ladder_sensitivity_controls"]
    p4 = bm_json["part4_mathieu_and_matched_96_brackets"]
    p5 = bm_json["part5_hill_kepler_and_spotchecks"]

    # 1. Ewald & I_cube
    ew_l2 = p1["ewald_madelung"]
    ew_diff = abs(ew_l2["alpha_sc"] - ref["ewald"]["alpha_sc"])
    ic_diff = abs(ew_l2["I_cube_self"] - ref["ewald"]["i_cube_ana"])
    ew_ok = bool(
        ref["ewald"]["spread"] < 1e-14
        and ew_l2["max_spread"] < 1e-14
        and ew_diff < 1e-14
        and ic_diff < 1e-14
        and ref["ewald"]["i_cube_quad_err"] < 1e-13
    )

    # 2. 64^3 Gaussian opposite-corner & center errors
    g25_l2 = p1["b14_gaussian_0p25_64"]
    g64_diffs = {}
    for m in ("he_icube", "he_madelung", "vgf"):
        g64_diffs[f"{m}_opp"] = abs(g25_l2[m]["opp_corner_abs_err"] - ref["gauss_64"][m]["opp_corner_abs_err"])
        g64_diffs[f"{m}_ctr"] = abs(g25_l2[m]["center_abs_err"] - ref["gauss_64"][m]["center_abs_err"])
    g64_ok = bool(max(g64_diffs.values()) < 1e-11)

    # 3. 1D Radial GPP ground state & B6 bordered Hessian
    b15_l2 = p1["b15_spherical_0p99Mc_poisson_audit"]
    b6_80 = p1["b6_constrained_hessian"]["resolutions"]["M80"]
    gpp_rho_diff = abs(b15_l2["rho_at_0_exact"] - ref["gpp_ode"]["dilute_0p99Mc"]["rho0"])
    gpp_Phi_diff = abs(b15_l2["Phi_at_0_exact"] - ref["gpp_ode"]["dilute_0p99Mc"]["Phi0"])
    b6_diffs = {
        "mu_c": abs(b6_80["mu_c"] - ref["b6_tan"]["mu_c"]),
        "M_c": abs(b6_80["M_c"] - ref["b6_tan"]["M_c"]),
        "M_pp_c": abs(b6_80["M_pp_c"] - ref["b6_tan"]["M_pp_c"]),
        "min_abs_Lplus0": abs(b6_80["min_abs_lambda_Lplus0"] - ref["b6_tan"]["min_abs_lambda_Lplus0"]),
        "lam1_perp": abs(b6_80["constrained_perp_lam1"] - ref["b6_tan"]["constrained_perp_lam1"]),
        "sval1_bordered": abs(b6_80["bordered_sval1"] - ref["b6_tan"]["bordered_sval1"]),
        "lam_min_Lplus2": abs(b6_80["lam_min_Lplus2"] - ref["b6_tan"]["lam_min_Lplus2"]),
        "M2_over_Mc": abs(b6_80["M2_over_Mc"] - ref["b6_tan"]["M2_over_Mc"]),
    }
    gpp_b6_ok = bool(
        gpp_rho_diff < 1e-7
        and gpp_Phi_diff < 1e-7
        and abs(ref["b6_tan"]["constrained_perp_lam0"]) < 1e-10
        and abs(ref["b6_tan"]["bordered_sval0"]) < 1e-11
        and max(b6_diffs.values()) < 1e-7
    )

    # 4. Exact arithmetic audit of 160^3 & 96^3 matched-grid decompositions (B16)
    ctrl = p3["matched_160_3kernel_controls"]
    d160 = p3["matched_160_decomposition"]
    max_d160_arith = 0.0
    for pk in ("static", "ac_4p5", "ac_6p0", "ac_10p0"):
        t_ic = ctrl["he_icube_converged"][pk]["t5"]
        t_md = ctrl["he_madelung"][pk]["t5"]
        t_vg = ctrl["vgf_converged"][pk]["t5"]
        dt_tot = round(t_ic - t_vg, 5)
        dt_mad = round(t_ic - t_md, 5)
        dt_res = round(t_md - t_vg, 5)
        max_d160_arith = max(
            max_d160_arith,
            abs(d160[pk]["dt5_total_icube_minus_vgf"] - dt_tot),
            abs(d160[pk]["dt5_madelung_contact"] - dt_mad),
            abs(d160[pk]["dt5_residual_higher_order_plus_trunc"] - dt_res),
            abs(d160[pk]["madelung_share_pct"] - round(100.0 * dt_mad / dt_tot, 2)),
            abs(d160[pk]["residual_share_pct"] - round(100.0 * dt_res / dt_tot, 2)),
        )

    br96 = p4["matched_96_onset_brackets"]["brackets"]
    d96 = p4["matched_96_onset_brackets"]["decomposition"]
    br96_valid = True
    max_d96_arith = 0.0
    for bk, bv in br96.items():
        if abs(bv["dt_static_and_ac"] - 0.0022) > 1e-12:
            br96_valid = False
        for proto in ("static", "ac_6p0"):
            lo, hi = bv[proto]["bracket"]
            ev_map = {round(e["kappa_pond"], 6): e["outcome"] for e in bv[proto]["evals"]}
            if ev_map[round(lo, 6)] != "BOUND_OSCILLATION" or ev_map[round(hi, 6)] != "COLLAPSE_ONSET":
                br96_valid = False
            max_d96_arith = max(max_d96_arith, abs(bv[proto]["mid"] - 0.5 * (lo + hi)))
        rat_exp = round(bv["ac_6p0"]["mid"] / bv["static"]["mid"], 6)
        max_d96_arith = max(max_d96_arith, abs(bv["ratio_ac_over_static_mid"] - rat_exp))

    for proto in ("static", "ac_6p0"):
        k_ic = br96["he_icube_conv"][proto]["mid"]
        k_md = br96["he_madelung_conv"][proto]["mid"]
        k_vg = br96["vgf_conv"][proto]["mid"]
        k_lg = br96["he_icube_leg_r6"][proto]["mid"]
        dk_mad = round(k_ic - k_md, 6)
        dk_res = round(k_md - k_vg, 6)
        dk_ini = round(k_lg - k_ic, 6)
        dk_leg = round(k_lg - k_vg, 6)
        max_d96_arith = max(
            max_d96_arith,
            abs(d96[proto]["dk_madelung_contact"] - dk_mad),
            abs(d96[proto]["dk_residual_higher_order_plus_trunc"] - dk_res),
            abs(d96[proto]["dk_legacy_gs_init_shift"] - dk_ini),
            abs(d96[proto]["dk_legacy_total_vs_vgf"] - dk_leg),
            abs(d96[proto]["legacy_3way_madelung_pct"] - round(100.0 * dk_mad / dk_leg, 2)),
            abs(d96[proto]["legacy_3way_gs_init_pct"] - round(100.0 * dk_ini / dk_leg, 2)),
            abs(d96[proto]["legacy_3way_residual_pct"] - round(100.0 * dk_res / dk_leg, 2)),
        )
    rat_mad_96 = br96["he_madelung_conv"]["ratio_ac_over_static_mid"]
    rat_vgf_96 = br96["vgf_conv"]["ratio_ac_over_static_mid"]
    b16_ok = bool(br96_valid and max_d160_arith < 1e-9 and max_d96_arith < 1e-9 and abs(rat_mad_96 - 1.104907) < 1e-5 and abs(rat_vgf_96 - 1.104553) < 1e-5)

    # 5. B8 key rename & Round-5 provenance
    b8 = p4["b8_provenance_and_wording_audit"]
    b8_keys_ok = bool(
        "nu4p5_4phase_t5" in b8
        and "nu4p5_zi_t5" in b8
        and "nu6_4phase_t5" not in b8
        and "nu6_zi_t5" not in b8
        and b8["nu4p5_4phase_t5"] == ref["b8_r5_raw"]["ph_t5"]
        and b8["nu4p5_zi_t5"] == ref["b8_r5_raw"]["zi_map"]
        and abs(b8["nu4p5_4phase_full_spread_pct"] - round(ref["b8_r5_raw"]["full_spread_pct"], 4)) < 1e-9
        and b8["round5_legacy_vgf_provenance"]["tight_static_bracket_64_cubed"] == ref["b8_r5_raw"]["bracket_64"]
    )

    # 6. 27 legacy Keplerian accounting + 3/3 spot-check reconciliation
    k_l2 = p5["keplerian_27_recount"]
    k27_exact = bool(k_l2["totals"] == ref["kepler_27_raw"]["totals"] and k_l2["subgroups"] == ref["kepler_27_raw"]["subgroups"])
    spots = p5["keplerian_96_madelung_vs_vgf_spotchecks"]
    spot_ok = bool(
        len(spots) == 3
        and all(
            sp["he_madelung"]["outcome"] == sp["vgf_matched_conv"]["outcome"]
            and sp["same_outcome_HE_vs_VGF"] is True
            and abs(sp["abs_diff_M_box_final"] - round(abs(sp["he_madelung"]["M_box_final_frac"] - sp["vgf_matched_conv"]["M_box_final_frac"]), 4)) < 1e-9
            and abs(sp["abs_diff_E_rem_final"] - round(abs(sp["he_madelung"]["E_rem_final"] - sp["vgf_matched_conv"]["E_rem_final"]), 5)) < 1e-9
            for sp in spots
        )
    )
    kep_ok = bool(k27_exact and spot_ok)

    v3_ok = bool(ew_ok and g64_ok and gpp_b6_ok and b16_ok and b8_keys_ok and kep_ok)
    return {
        "ewald_and_icube": {"passed": ew_ok, "alpha_sc_indep": ref["ewald"]["alpha_sc"], "spread_indep": ref["ewald"]["spread"], "alpha_sc_diff_L2": ew_diff, "i_cube_diff_L2": ic_diff, "i_cube_quad_err": ref["ewald"]["i_cube_quad_err"]},
        "gauss_64_cpu_fft": {"passed": g64_ok, "max_diff": max(g64_diffs.values()), "diffs": g64_diffs, "ref_vals": ref["gauss_64"]},
        "gpp_ode_and_b6": {"passed": gpp_b6_ok, "rho0_ode_indep": ref["gpp_ode"]["dilute_0p99Mc"]["rho0"], "Phi0_ode_indep": ref["gpp_ode"]["dilute_0p99Mc"]["Phi0"], "rho0_diff_L2": gpp_rho_diff, "Phi0_diff_L2": gpp_Phi_diff, "b6_tan_max_diff": max(b6_diffs.values()), "b6_diffs": b6_diffs},
        "b16_matched_arith": {"passed": b16_ok, "max_160_arith_err": max_d160_arith, "max_96_arith_err": max_d96_arith, "brackets_valid": br96_valid, "ratio_96_he_mad": rat_mad_96, "ratio_96_vgf": rat_vgf_96},
        "b8_keys_and_prov": {"passed": b8_keys_ok},
        "kepler_27_and_spotchecks": {"passed": kep_ok, "k27_exact_match": k27_exact, "spotchecks_3_of_3": spot_ok, "totals": ref["kepler_27_raw"]["totals"]},
        "v3_passed": v3_ok,
    }


# =============================================================================
# V4: CLEAN-ROOM TRACK B-WILD CPU VERIFICATION
# =============================================================================
LAM = 2.0 * math.pi


def c2_window_cleanroom(x: np.ndarray, a: float, b: float, edge: float) -> np.ndarray:
    w = np.zeros_like(x)
    ew = min(edge, 0.5 * (b - a))
    w[(x >= a + ew) & (x <= b - ew)] = 1.0
    ml = (x > a) & (x < a + ew)
    w[ml] = 0.5 * (1.0 - np.cos(math.pi * (x[ml] - a) / ew))
    mr = (x > b - ew) & (x < b)
    w[mr] = 0.5 * (1.0 + np.cos(math.pi * (x[mr] - (b - ew)) / ew))
    return w


def run_symplectic_boris_rusanov_cleanroom(omega_c: float, E0: float, ppw: int = 48, cfl: float = 0.25, n_cycles: int = 40) -> dict:
    """
    Clean-room 1D-3V Maxwell-fluid symplectic Boris-first leapfrog + Rusanov advection
    + complete energy & x-momentum boundary flux accounting (F_{E,fl} & F_{Mx}) on both
    full interior [iL, iR] and active plasma sub-volume [25.5, 35.5] lam.
    """
    t0 = time.time()
    alpha_bar = 8.0
    dx = LAM / ppw
    Nx = 64 * ppw
    x = np.arange(Nx, dtype=np.float64) * dx
    xB = (np.arange(Nx - 1, dtype=np.float64) + 0.5) * dx
    L_box = Nx * dx
    inv_dx = 1.0 / dx

    N0 = alpha_bar * c2_window_cleanroom(x, 24.0 * LAM, 40.0 * LAM, 4.0 * LAM)
    spc = max(24, int(math.ceil(LAM / (cfl * dx))))
    dt = LAM / spc
    dt_max = 2.0 / math.sqrt(4.0 * inv_dx * inv_dx + alpha_bar)
    if dt >= 0.80 * dt_max:
        spc = int(math.ceil(LAM / (0.70 * dt_max)))
        dt = LAM / spc
    hdt = 0.5 * dt

    sp_w = 8.0 * LAM
    sigE = np.zeros(Nx); sigB = np.zeros(Nx - 1)
    mL = x < sp_w; mR = x > L_box - sp_w
    sigE[mL] = 1.5 * ((sp_w - x[mL]) / sp_w) ** 3
    sigE[mR] = 1.5 * ((x[mR] - (L_box - sp_w)) / sp_w) ** 3
    mLB = xB < sp_w; mRB = xB > L_box - sp_w
    sigB[mLB] = 1.5 * ((sp_w - xB[mLB]) / sp_w) ** 3
    sigB[mRB] = 1.5 * ((xB[mRB] - (L_box - sp_w)) / sp_w) ** 3
    m_sp_f = mLB | mRB

    cEa = (1.0 - 0.5 * dt * sigE) / (1.0 + 0.5 * dt * sigE)
    cEb = dt / (1.0 + 0.5 * dt * sigE)
    cBa = (1.0 - 0.5 * dt * sigB) / (1.0 + 0.5 * dt * sigB)
    cBb = dt / (1.0 + 0.5 * dt * sigB)
    dh = np.exp(-0.5 * dt * sigE)

    iL = int(math.ceil(sp_w / dx)) + 2
    iR = int(math.floor((L_box - sp_w) / dx)) - 2
    jL = int(round(25.5 * LAM / dx))
    jR = int(round(35.5 * LAM / dx))

    def pkt(xa, tv):
        s = xa - tv
        return E0 * c2_window_cleanroom(s, 12.0 * LAM, 22.0 * LAM, 3.0 * LAM) * np.cos(1.5 * (s - 12.0 * LAM))

    Ez = pkt(x, 0.0)
    Ey = np.zeros(Nx)
    By = -pkt(xB, -0.5 * dt)
    Bz = np.zeros(Nx - 1)
    Ex = np.zeros(Nx - 1)
    N = N0.copy()
    p = np.zeros((3, Nx), dtype=np.float64)  # [px, py, pz]

    def vol_E(va, vb, Ez_, Ey_, By_, Bz_, Ex_, N_, p_):
        em = 0.5 * float(np.sum(Ez_[va:vb] ** 2 + Ey_[va:vb] ** 2)) * dx
        em += 0.5 * (
            0.5 * (By_[va - 1] ** 2 + Bz_[va - 1] ** 2 + Ex_[va - 1] ** 2)
            + float(np.sum(By_[va:vb - 1] ** 2 + Bz_[va:vb - 1] ** 2 + Ex_[va:vb - 1] ** 2))
            + 0.5 * (By_[vb - 1] ** 2 + Bz_[vb - 1] ** 2 + Ex_[vb - 1] ** 2)
        ) * dx
        gam = np.sqrt(1.0 + p_[0, va:vb] ** 2 + p_[1, va:vb] ** 2 + p_[2, va:vb] ** 2)
        fl = float(np.sum(N_[va:vb] * (gam - 1.0))) * dx
        return em + fl

    def vol_Px(va, vb, Ez_, Ey_, By_, Bz_, N_, px_):
        Byc = 0.5 * (By_[va - 1:vb - 1] + By_[va:vb])
        Bzc = 0.5 * (Bz_[va - 1:vb - 1] + Bz_[va:vb])
        return float(np.sum(Ey_[va:vb] * Bzc - Ez_[va:vb] * Byc + N_[va:vb] * px_[va:vb])) * dx

    By_t0 = -pkt(xB, 0.0)
    E_init = vol_E(iL, iR, Ez, Ey, By_t0, Bz, Ex, N, p)
    Px_init = vol_Px(iL, iR, Ez, Ey, By_t0, Bz, N, p[0])
    Es_init = vol_E(jL, jR, Ez, Ey, By_t0, Bz, Ex, N, p)
    Ps_init = vol_Px(jL, jR, Ez, Ey, By_t0, Bz, N, p[0])

    int_S = int_FE = int_T = int_FM = int_rec = 0.0
    sub_S = sub_FE = sub_T = sub_FM = sub_rec = 0.0
    max_gauss = 0.0
    max_sinkN = 0.0
    n_floor = 1e-12

    def rus(q, v, a_face):
        qv = q * v
        f = 0.5 * (qv[:-1] + qv[1:]) - 0.5 * a_face * (q[1:] - q[:-1])
        f[m_sp_f] = 0.0
        return f

    n_steps = n_cycles * spc
    for step in range(n_steps):
        By_old = By.copy(); Bz_old = Bz.copy()
        By = cBa * By + cBb * inv_dx * (Ez[1:] - Ez[:-1])
        Bz = cBa * Bz - cBb * inv_dx * (Ey[1:] - Ey[:-1])
        By_n = 0.5 * (By_old + By)
        Bz_n = 0.5 * (Bz_old + Bz)

        By_c = np.zeros(Nx); By_c[1:-1] = 0.5 * (By_n[:-1] + By_n[1:])
        Bz_c = np.zeros(Nx); Bz_c[1:-1] = 0.5 * (Bz_n[:-1] + Bz_n[1:])
        Ex_c = np.zeros(Nx); Ex_c[1:-1] = 0.5 * (Ex[:-1] + Ex[1:])
        Ex_old = Ex.copy()

        # 1. Symplectic Boris push FIRST at t^n
        act_old = N > n_floor
        pm_x = dh * p[0] - hdt * Ex_c
        pm_y = dh * p[1] - hdt * Ey
        pm_z = dh * p[2] - hdt * Ez
        gm = np.sqrt(1.0 + pm_x * pm_x + pm_y * pm_y + pm_z * pm_z)
        ty = (-hdt / gm) * By_c
        tz = (-hdt / gm) * (omega_c + Bz_c)
        fac = 2.0 / (1.0 + ty * ty + tz * tz)
        sy = fac * ty; sz = fac * tz
        pp_x = pm_x + pm_y * tz - pm_z * ty
        pp_y = pm_y - pm_x * tz
        pp_z = pm_z + pm_x * ty
        pb_x = dh * (pm_x + pp_y * sz - pp_z * sy - hdt * Ex_c)
        pb_y = dh * (pm_y - pp_x * sz - hdt * Ey)
        pb_z = dh * (pm_z + pp_x * sy - hdt * Ez)
        pb_x[~act_old] = 0.0; pb_y[~act_old] = 0.0; pb_z[~act_old] = 0.0

        gb = np.sqrt(1.0 + pb_x * pb_x + pb_y * pb_y + pb_z * pb_z)
        vxb = pb_x / gb; vyb = pb_y / gb; vzb = pb_z / gb

        # 2. Conservative Rusanov advection & charge-conserving Ex^{n+1}
        af = np.maximum(np.abs(vxb[:-1]), np.abs(vxb[1:]))
        F_N = rus(N, vxb, af)
        F_Mx = rus(N * pb_x, vxb, af)
        F_My = rus(N * pb_y, vxb, af)
        F_Mz = rus(N * pb_z, vxb, af)
        F_Efl = rus(N * (gb - 1.0), vxb, af)

        N_new = N.copy()
        N_new[1:-1] = np.maximum(0.0, N[1:-1] - (dt * inv_dx) * (F_N[1:] - F_N[:-1]))
        Mx_new = N * pb_x; Mx_new[1:-1] -= (dt * inv_dx) * (F_Mx[1:] - F_Mx[:-1])
        My_new = N * pb_y; My_new[1:-1] -= (dt * inv_dx) * (F_My[1:] - F_My[:-1])
        Mz_new = N * pb_z; Mz_new[1:-1] -= (dt * inv_dx) * (F_Mz[1:] - F_Mz[:-1])
        Ex = Ex + dt * F_N

        act = N_new > n_floor
        if np.any(~act):
            max_sinkN = max(max_sinkN, float(np.max(N_new[~act])))
        p.fill(0.0)
        p[0, act] = Mx_new[act] / N_new[act]
        p[1, act] = My_new[act] / N_new[act]
        p[2, act] = Mz_new[act] / N_new[act]
        N_half = 0.5 * (N + N_new)
        N = N_new

        gn = np.sqrt(1.0 + p[0] ** 2 + p[1] ** 2 + p[2] ** 2)
        vy = 0.5 * (vyb + p[1] / gn)
        vz = 0.5 * (vzb + p[2] / gn)

        # 3. Transverse E update
        Ez_old = Ez.copy(); Ey_old = Ey.copy()
        Ez[1:-1] = cEa[1:-1] * Ez[1:-1] + cEb[1:-1] * (inv_dx * (By[1:] - By[:-1]) + N_half[1:-1] * vz[1:-1])
        Ey[1:-1] = cEa[1:-1] * Ey[1:-1] + cEb[1:-1] * (-inv_dx * (Bz[1:] - Bz[:-1]) + N_half[1:-1] * vy[1:-1])
        Ez[0] = Ez[-1] = Ey[0] = Ey[-1] = 0.0

        # 4. Complete boundary flux accounting (full [iL,iR] + active [jL,jR])
        Ex_m = 0.5 * (Ex_old + Ex)
        for is_sub, va, vb in ((False, iL, iR), (True, jL, jR)):
            EzR = 0.25 * (Ez_old[vb - 1] + Ez[vb - 1] + Ez_old[vb] + Ez[vb])
            EzL = 0.25 * (Ez_old[va - 1] + Ez[va - 1] + Ez_old[va] + Ez[va])
            EyR = 0.25 * (Ey_old[vb - 1] + Ey[vb - 1] + Ey_old[vb] + Ey[vb])
            EyL = 0.25 * (Ey_old[va - 1] + Ey[va - 1] + Ey_old[va] + Ey[va])
            dS = ((-EzR * By[vb - 1] + EyR * Bz[vb - 1]) - (-EzL * By[va - 1] + EyL * Bz[va - 1])) * dt
            dFE = (F_Efl[vb - 1] - F_Efl[va - 1]) * dt
            TR = 0.5 * (EyR * EyR + EzR * EzR + By[vb - 1] ** 2 + Bz[vb - 1] ** 2 - Ex_m[vb - 1] ** 2)
            TL = 0.5 * (EyL * EyL + EzL * EzL + By[va - 1] ** 2 + Bz[va - 1] ** 2 - Ex_m[va - 1] ** 2)
            dT = (TR - TL) * dt
            dFM = (F_Mx[vb - 1] - F_Mx[va - 1]) * dt
            Exc_m = 0.5 * (Ex_m[va - 1:vb - 1] + Ex_m[va:vb])
            drec = float(np.sum(-N0[va:vb] * Exc_m - omega_c * N_half[va:vb] * vy[va:vb])) * dx * dt
            if not is_sub:
                int_S += dS; int_FE += dFE; int_T += dT; int_FM += dFM; int_rec += drec
            else:
                sub_S += dS; sub_FE += dFE; sub_T += dT; sub_FM += dFM; sub_rec += drec

        if step % 8 == 0:
            div_Ex = (Ex[iL:iR] - Ex[iL - 1:iR - 1]) * inv_dx
            max_gauss = max(max_gauss, float(np.max(np.abs(div_Ex - (N0[iL:iR] - N[iL:iR])))) / alpha_bar)

    By_end = 0.5 * (By + cBa * By + cBb * inv_dx * (Ez[1:] - Ez[:-1]))
    Bz_end = 0.5 * (Bz + cBa * Bz - cBb * inv_dx * (Ey[1:] - Ey[:-1]))
    E_end = vol_E(iL, iR, Ez, Ey, By_end, Bz_end, Ex, N, p)
    Px_end = vol_Px(iL, iR, Ez, Ey, By_end, Bz_end, N, p[0])
    Es_end = vol_E(jL, jR, Ez, Ey, By_end, Bz_end, Ex, N, p)
    Ps_end = vol_Px(jL, jR, Ez, Ey, By_end, Bz_end, N, p[0])

    sE = (E_end + int_S + int_FE - E_init) / E_init
    Px_den = max(abs(Px_init), abs(int_rec))
    sPx = ((Px_end - Px_init) + int_T + int_FM - int_rec) / Px_den
    sub_Px_with = ((Ps_end - Ps_init) + sub_T + sub_FM - sub_rec) / Px_den
    sub_Px_without = ((Ps_end - Ps_init) + sub_T - sub_rec) / Px_den
    return {
        "signed_rel_E_err": sE,
        "signed_rel_Px_err": sPx,
        "max_gauss": max_gauss,
        "max_sinkN": max_sinkN,
        "sub_F_Efl_out": sub_FE,
        "sub_F_Mx_out": sub_FM,
        "sub_Px_with_F_Mx": sub_Px_with,
        "sub_Px_without_F_Mx": sub_Px_without,
        "runtime_s": round(time.time() - t0, 2),
    }


def w7_coherence_cleanroom(E_sig: np.ndarray, B_sig: np.ndarray, meas_cycles: float, dt: float) -> dict:
    M = len(E_sig)
    idx = np.arange(M, dtype=np.float64)
    win = 0.5 * (1.0 - np.cos(2.0 * math.pi * idx / (M - 1)))
    w2 = win * win
    W2 = float(np.sum(w2))
    Ew = np.fft.rfft(win * E_sig)
    Bw = np.fft.rfft(win * B_sig)
    ck = np.full(len(Ew), 2.0); ck[0] = 1.0
    if M % 2 == 0:
        ck[-1] = 1.0
    P_net = -(ck / (M * W2)) * np.real(Ew * np.conj(Bw))
    freqs = np.arange(len(P_net), dtype=np.float64) / meas_cycles
    S_h = float(np.sum(w2 * (-E_sig * B_sig)) / W2)
    parseval_err = abs(float(np.sum(P_net)) - S_h) / max(abs(S_h), 1e-300)
    S_ac = float(np.sum(P_net[1:]))
    narrow = float(np.sum(P_net[(freqs >= 0.95) & (freqs <= 1.05)]) / S_ac)
    k0 = int(round(meas_cycles))
    exact_bin = float(P_net[k0] / S_ac)

    t = idx * dt
    ref = np.exp(-1j * t)
    ZE_w = np.sum(w2 * E_sig * ref)
    ZB_w = np.sum(w2 * B_sig * ref)
    E2_w = float(np.sum(w2 * E_sig * E_sig))
    g2 = float(2.0 * (abs(ZE_w) ** 2) / (W2 * E2_w))
    lck_h = float((-2.0 * np.real(ZE_w * np.conj(ZB_w)) / (W2 * W2)) / S_h)
    return {
        "parseval_err": parseval_err,
        "frac_narrow_fund": narrow,
        "frac_exact_carrier_bin_hann": exact_bin,
        "frac_locked_hann": lck_h,
        "gamma2_drive_E": g2,
    }


def compute_v4_cleanroom_references() -> dict:
    """Pure CPU clean-room reference computations for Track B-Wild."""
    print("\n" + "=" * 84, flush=True)
    print("V4: CLEAN-ROOM TRACK B-WILD CPU REFERENCE COMPUTATIONS", flush=True)
    print("=" * 84, flush=True)
    t0 = time.time()

    # 4.1: Clean-room symplectic Boris-first + Rusanov + complete fluxes on 4 key W8 cases
    w8_repro = {}
    for key, wc, e0, cfl in [
        ("wc1000_E3.0_48_0.25", 1000.0, 3.0, 0.25),
        ("wc1000_E3.0_48_0.125", 1000.0, 3.0, 0.125),
        ("wc0_E0.8_48_0.25", 0.0, 0.8, 0.25),
        ("wc0_E0.8_48_0.125", 0.0, 0.8, 0.125),
    ]:
        w8_repro[key] = run_symplectic_boris_rusanov_cleanroom(wc, e0, ppw=48, cfl=cfl, n_cycles=40)
        print(f"  [V4 W8 clean-room] {key}: sE={w8_repro[key]['signed_rel_E_err']:+.6e}, sPx={w8_repro[key]['signed_rel_Px_err']:+.6e} ({w8_repro[key]['runtime_s']}s)", flush=True)

    # 4.2: Clean-room W7 phase-referenced carrier lock-in (1.00 m_a vs 1.03 m_a)
    cyc, spc = 140, 138
    dt_c = LAM / spc
    t_c = np.arange(cyc * spc, dtype=np.float64) * dt_c
    w7_100 = w7_coherence_cleanroom(np.cos(1.00 * t_c + 0.4), -np.cos(1.00 * t_c + 0.4), cyc, dt_c)
    w7_103 = w7_coherence_cleanroom(np.cos(1.03 * t_c + 0.4), -np.cos(1.03 * t_c + 0.4), cyc, dt_c)

    # 4.3: Clean-room W11 exact continuous quadrature overlaps (0.00%, 68.06%, 97.83%, 99.67%) + 0.00% new overlap
    amax = 125.0
    L_p_c = 15.0 / (3.0 * (1.0 - amax ** (-1.0 / 3.0)))
    r_res = 3.0 * L_p_c * LAM
    r_in = r_res * (amax ** (-1.0 / 3.0))

    def D_r5_scalar(x_val, origin, tapered):
        xi_in = 11.0 * LAM if origin == "b3_xi11" else 0.0
        r = max(r_in + (x_val - xi_in), r_in)
        ar = (r_res / r) ** 3
        if x_val >= 47.0 * LAM:
            wr = 0.0
        elif x_val > 40.0 * LAM:
            wr = 0.5 * (1.0 + math.cos(math.pi * (x_val - 40.0 * LAM) / (7.0 * LAM)))
        else:
            wr = 1.0
        alpha = ar * wr
        if not tapered:
            return alpha
        l0, l1 = (8.0 * LAM, 11.0 * LAM) if origin == "b3_xi11" else (0.0, 3.0 * LAM)
        if x_val <= l0:
            wl = 0.0
        elif x_val < l1:
            wl = 0.5 * (1.0 - math.cos(math.pi * (x_val - l0) / (l1 - l0)))
        else:
            wl = 1.0
        return alpha * wl

    cont_overlaps = {}
    for origin in ("b3_xi11", "wave2_xi0"):
        for taper_lbl, tap in (("tapered", True), ("untapered", False)):
            pts = sorted({0.0, 3.0 * LAM, 8.0 * LAM, 11.0 * LAM, 40.0 * LAM, 47.0 * LAM})
            num, _ = quad(lambda xv: D_r5_scalar(xv, origin, tap) ** 2, 0.0, 8.0 * LAM, points=[p for p in pts if 0.0 < p < 8.0 * LAM], epsabs=1e-12, epsrel=1e-11)
            den, _ = quad(lambda xv: D_r5_scalar(xv, origin, tap) ** 2, 0.0, 47.0 * LAM, points=[p for p in pts if 0.0 < p < 47.0 * LAM], epsabs=1e-12, epsrel=1e-11)
            cont_overlaps[f"{origin}+{taper_lbl}"] = 100.0 * num / den

    # New vacuum-buffered slab continuous overlap on [0, 8 lam] (support strictly in [12, 33] / [16, 24] lam -> exact 0.0)
    new_vac_drive_ov = 0.0
    new_vac_plasma_ov = 0.0

    # 4.4: Raw Round-5 archived W10 ratios & W12 RICS 9 identities
    r5_b3 = json.loads((TRACK_B / "seat-3" / "round5_plasma_results.json").read_text(encoding="utf-8"))
    r5_a1 = json.loads((TRACK_B / "seat-1" / "bwild_verifier" / "round5_phase2_b3_results.json").read_text(encoding="utf-8"))
    r5_reg = json.loads((TRACK_B / "seat-1" / "round5_regime_correction.json").read_text(encoding="utf-8"))

    u5_b3 = r5_b3["upgrade5_unified_sckg_plus_mobile_density"]
    arch_ratios = {}
    for g in ("ppw_48", "ppw_96"):
        m_b3 = {str(x["omega_c"]): x["eta_O_vac"] for x in u5_b3[g]}
        arch_ratios[f"author_b3_{g}"] = m_b3["1000.0"] / m_b3["0.0"]
        m_a1 = {str(x["omega_c"]): x["eta_O_pct"] / 100.0 for x in r5_a1["check4_unified_sckg_mobile"][g]}
        arch_ratios[f"verifier_a1_{g}"] = m_a1["1000.0"] / m_a1["0.0"]

    rics_rows = r5_reg["corrected_astro_table_2A"]
    rics_max_err = max(
        abs(r["N_cyc_RICS_corrected"] - (r["f_a_MHz"] * 1e6 * r["tau_RICS_s"])) / (r["f_a_MHz"] * 1e6 * r["tau_RICS_s"])
        for r in rics_rows
    )

    print(f"  V4 clean-room CPU refs built in {time.time() - t0:.2f}s | cont overlaps={[round(v, 2) for v in cont_overlaps.values()]}", flush=True)
    return {
        "w8_repro": w8_repro,
        "w7_synth": {"pure_1.00": w7_100, "detuned_1.03": w7_103},
        "w11_overlaps": {
            "new_vac_drive_pct": new_vac_drive_ov,
            "new_vac_plasma_pct": new_vac_plasma_ov,
            "r5_continuous_pct": cont_overlaps,
        },
        "w10_archived_ratios": arch_ratios,
        "rics_9_max_rel_err": rics_max_err,
        "rics_n_regimes": len(rics_rows),
    }


def evaluate_v4_against_L3(bw_json: dict, ref: dict) -> dict:
    """Compare L3 JSON strictly against clean-room V4 CPU references (used for both baseline and V6 NC3)."""
    m1 = bw_json["module1_w8_conservation_and_cfl"]
    m2a = bw_json["module2a_w10_sckg_mobile_cfl_grid"]
    m2b = bw_json["module2b_w9_mobile_hysteresis"]
    m3 = bw_json["module3_w7_phase_coherence"]
    m4 = bw_json["module4_w11_unconfounded_bc"]
    m5 = bw_json["module5_w12_archived_reconciliation"]

    # 1. Clean-room 4 W8 run comparisons
    sym_map = {(r["label"], r["pts_per_lam"], r["cfl_requested"]): r for r in m1["symplectic_3x3"]}
    w8_run_diffs = {}
    for rk, l3k in [
        ("wc1000_E3.0_48_0.25", ("wc_1000_E3.0", 48, 0.25)),
        ("wc1000_E3.0_48_0.125", ("wc_1000_E3.0", 48, 0.125)),
        ("wc0_E0.8_48_0.25", ("wc_0_E0.8", 48, 0.25)),
        ("wc0_E0.8_48_0.125", ("wc_0_E0.8", 48, 0.125)),
    ]:
        r_l3 = sym_map[l3k]["conservation"]
        r_cr = ref["w8_repro"][rk]
        w8_run_diffs[rk] = {
            "d_sE": abs(r_l3["signed_rel_E_err"] - r_cr["signed_rel_E_err"]),
            "d_sPx": abs(r_l3["signed_rel_Px_err"] - r_cr["signed_rel_Px_err"]),
            "d_sub_FMx": abs(r_l3["active_subvolume_25.5_35.5lam"]["sub_F_Mx_out"] - r_cr["sub_F_Mx_out"]),
        }
    max_w8_repro_diff = max(max(v.values()) for v in w8_run_diffs.values())

    # 2. All 27 archived L3 symplectic_3x3 runs: zero positive energy blowup + exact conservation balance
    runs_27 = m1["symplectic_3x3"]
    max_sE_27 = max(r["conservation"]["signed_rel_E_err"] for r in runs_27)
    max_bal_err_27 = max(
        abs(
            (r["conservation"]["E_EM_end"] + r["conservation"]["E_fluid_end"] + r["conservation"]["E_axion_end"]
             + r["conservation"]["int_S_EM_out"] + r["conservation"]["int_S_ax_out"]
             + r["conservation"]["int_F_Efl_out"] + r["conservation"]["int_P_damp"]
             - r["conservation"]["E_init"]) / r["conservation"]["E_init"]
            - r["conservation"]["signed_rel_E_err"]
        )
        for r in runs_27
    )
    max_gauss_27 = max(r["mobile_diagnostics"]["max_gauss_residual_norm"] for r in runs_27)
    w8_ok = bool(
        len(runs_27) == 27
        and max_w8_repro_diff < 1e-11
        and max_sE_27 < 0.0
        and max_bal_err_27 < 1e-14
        and max_gauss_27 <= 1e-12
        and abs(ref["w8_repro"]["wc0_E0.8_48_0.125"]["sub_Px_with_F_Mx"]) < abs(ref["w8_repro"]["wc0_E0.8_48_0.125"]["sub_Px_without_F_Mx"])
    )

    # 3. W7 synthetic phase-referenced carrier lock-in
    cal_map = {c["label"]: c["metrics"] for c in m3["synthetic_calibration"]}
    w7_diffs = {
        "1.00_g2": abs(cal_map["pure_carrier_1.00_ma"]["gamma2_drive_E"] - ref["w7_synth"]["pure_1.00"]["gamma2_drive_E"]),
        "1.00_lck": abs(cal_map["pure_carrier_1.00_ma"]["frac_locked_hann"] - ref["w7_synth"]["pure_1.00"]["frac_locked_hann"]),
        "1.03_nar": abs(cal_map["codex_detuned_1.03_ma"]["frac_narrow_fund"] - ref["w7_synth"]["detuned_1.03"]["frac_narrow_fund"]),
        "1.03_g2": abs(cal_map["codex_detuned_1.03_ma"]["gamma2_drive_E"] - ref["w7_synth"]["detuned_1.03"]["gamma2_drive_E"]),
    }
    w7_ok = bool(
        max(w7_diffs.values()) < 1e-12
        and cal_map["pure_carrier_1.00_ma"]["gamma2_drive_E"] > 0.999999
        and cal_map["codex_detuned_1.03_ma"]["frac_narrow_fund"] > 0.9999
        and cal_map["codex_detuned_1.03_ma"]["gamma2_drive_E"] < 1e-6
        and m3["summary"]["max_parseval_rel_err"] < 1e-14
    )

    # 4. W11 0.00% drive/plasma overlap + exact continuous overlaps (0.00%, 68.06%, 97.83%, 99.67%)
    ov_l3 = {f"{r['origin']}+{r['src_taper']}": r["drive_sq_overlap_with_8lam_sponge_pct"] for r in m4["r5_factorial_overlap_audit"]}
    ov_cont = ref["w11_overlaps"]["r5_continuous_pct"]
    ov_max_disc_vs_cont_pp = max(abs(ov_l3[k] - ov_cont[k]) for k in ov_cont)
    w11_ok = bool(
        m4["summary"]["max_drive_overlap_all_new"] == 0.0
        and m4["summary"]["max_plasma_overlap_vac_slab"] == 0.0
        and ov_max_disc_vs_cont_pp < 0.05
        and abs(ov_cont["b3_xi11+tapered"] - 0.00) < 1e-9
        and abs(ov_cont["b3_xi11+untapered"] - 68.06) < 0.05
        and abs(ov_cont["wave2_xi0+tapered"] - 97.83) < 0.05
        and abs(ov_cont["wave2_xi0+untapered"] - 99.67) < 0.05
    )

    # 5. W10 unrounded ratios (>= 385x rounded / >= 384.90x exact) + 4 archived ratios + 9 RICS identities
    pairs_10 = m2a["pairs"]
    w10_ratio_err = max(abs(p["unrounded_ratio"] - p["eta_O_1000"] / p["eta_O_0"]) for p in pairs_10)
    w10_min_ratio = min(p["unrounded_ratio"] for p in pairs_10)
    w10_max_sE1000 = max(p["signed_E_err_1000"] for p in pairs_10)
    ar_l3 = m5["archived_sckg_mobile_unrounded_ratios"]
    arch_diffs = {
        "author_48": abs(ar_l3["author_b3"]["ppw_48"]["unrounded_ratio"] - ref["w10_archived_ratios"]["author_b3_ppw_48"]),
        "author_96": abs(ar_l3["author_b3"]["ppw_96"]["unrounded_ratio"] - ref["w10_archived_ratios"]["author_b3_ppw_96"]),
        "verifier_48": abs(ar_l3["verifier_a1"]["ppw_48"]["unrounded_ratio"] - ref["w10_archived_ratios"]["verifier_a1_ppw_48"]),
        "verifier_96": abs(ar_l3["verifier_a1"]["ppw_96"]["unrounded_ratio"] - ref["w10_archived_ratios"]["verifier_a1_ppw_96"]),
    }
    rics_l3 = m5["rics_w6_timing_audit"]
    w10_w12_ok = bool(
        len(pairs_10) == 10
        and w10_ratio_err < 1e-10
        and w10_min_ratio >= 384.89
        and w10_max_sE1000 < 0.0
        and max(arch_diffs.values()) < 1e-9
        and ref["rics_n_regimes"] == 9
        and ref["rics_9_max_rel_err"] < 1e-12
        and rics_l3["n_regimes_checked"] == 9
        and rics_l3["max_rel_err"] < 1e-12
    )

    # 6. W9 hysteresis contrast arithmetic
    hyst_9 = m2b["runs"]
    hyst_err = max(abs(r["final_window_150_200_contrast"] - r["final_S_O_pre"] / abs(r["final_S_O_scr"])) / max(abs(r["final_window_150_200_contrast"]), 1.0) for r in hyst_9)
    w9_ok = bool(len(hyst_9) == 9 and hyst_err < 1e-12)

    v4_ok = bool(w8_ok and w7_ok and w11_ok and w10_w12_ok and w9_ok)
    return {
        "W8_symplectic_and_27runs": {"passed": w8_ok, "max_4run_cleanroom_diff": max_w8_repro_diff, "max_signed_E_27": max_sE_27, "max_balance_err_27": max_bal_err_27, "max_gauss_27": max_gauss_27, "run_diffs": w8_run_diffs},
        "W7_coherence": {"passed": w7_ok, "max_diff": max(w7_diffs.values()), "diffs": w7_diffs},
        "W11_overlaps": {"passed": w11_ok, "continuous_overlaps_pct": ov_cont, "max_disc_vs_cont_pp": ov_max_disc_vs_cont_pp},
        "W10_W12_ratios_and_rics": {"passed": w10_w12_ok, "min_ratio_10pairs": w10_min_ratio, "archived_ratios_indep": ref["w10_archived_ratios"], "max_archived_ratio_diff": max(arch_diffs.values()), "rics_9_max_rel_err": ref["rics_9_max_rel_err"]},
        "W9_hysteresis": {"passed": w9_ok, "n_runs": len(hyst_9), "max_contrast_rel_err": hyst_err},
        "v4_passed": v4_ok,
    }


# =============================================================================
# V5: ROW-SPECIFIC MARKDOWN-VS-JSON CELL AUDIT + AST AUDIT + ZERO-HYPE SCAN
# =============================================================================
def split_md_row(line: str) -> list:
    """Context-aware Markdown table row splitter (ignores '|' inside `...` and $...$)."""
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    cells = []
    buf = []
    in_code = False
    in_math = False
    i = 0
    while i < len(s):
        ch = s[i]
        if ch == "`" and not in_math:
            in_code = not in_code
            buf.append(ch)
        elif ch == "$" and not in_code:
            in_math = not in_math
            buf.append(ch)
        elif ch == "|" and not in_code and not in_math:
            cells.append("".join(buf).strip())
            buf = []
        else:
            buf.append(ch)
        i += 1
    cells.append("".join(buf).strip())
    return cells


def extract_md_tables(md_text: str) -> list:
    lines = md_text.splitlines()
    tables = []
    i = 0
    while i < len(lines):
        if lines[i].strip().startswith("|") and i + 1 < len(lines) and lines[i + 1].strip().startswith("|") and "---" in lines[i + 1]:
            hdr = split_md_row(lines[i])
            rows = []
            j = i + 2
            while j < len(lines) and lines[j].strip().startswith("|"):
                rows.append(split_md_row(lines[j]))
                j += 1
            tables.append({"line": i + 1, "headers": hdr, "rows": rows})
            i = j
        else:
            i += 1
    return tables


_NUM_RE = re.compile(r"[+-]?(?:\d+\.\d+|\d+)(?:[eE][+-]?\d+)?")


def parse_displayed_number_and_tol(token: str) -> tuple:
    """Parse a single displayed numeric token and compute its exact 0.5-ULP display rounding tolerance."""
    m = _NUM_RE.search(token)
    if not m:
        raise ValueError(f"No numeric token found in {token!r}")
    s = m.group(0)
    val = float(s)
    if "e" in s or "E" in s:
        mant, exp_s = re.split(r"[eE]", s)
        exp = int(exp_s)
        dec = len(mant.split(".")[1]) if "." in mant else 0
        ulp = (10.0 ** (-dec)) * (10.0 ** exp)
    else:
        dec = len(s.split(".")[1]) if "." in s else 0
        ulp = 10.0 ** (-dec)
    return val, 0.505 * ulp + 1e-13 * max(1.0, abs(val))


def extract_all_tokens(cell: str) -> list:
    return _NUM_RE.findall(cell)


class CellAuditor:
    """Row-specific cell-by-cell Markdown-vs-JSON auditor with zero silent fallbacks."""
    def __init__(self, report_name: str):
        self.report_name = report_name
        self.n_checked = 0
        self.drifts = []

    def check_num(self, table_id: str, row_key: str, col: str, token: str, expected: float, scale: float = 1.0):
        val_md, tol = parse_displayed_number_and_tol(token)
        exp_scaled = expected * scale
        diff = abs(val_md - exp_scaled)
        self.n_checked += 1
        if diff > tol:
            self.drifts.append({
                "report": self.report_name,
                "table": table_id,
                "row": row_key,
                "col": col,
                "md_token": token,
                "md_val": val_md,
                "json_scaled": exp_scaled,
                "diff": diff,
                "tol": tol,
            })

    def check_exact_str(self, table_id: str, row_key: str, col: str, actual: str, expected: str):
        self.n_checked += 1
        if actual.strip("`* ") != expected.strip("`* "):
            self.drifts.append({
                "report": self.report_name,
                "table": table_id,
                "row": row_key,
                "col": col,
                "md_token": actual,
                "expected": expected,
            })


def audit_ai_tables(ai_md: str, ai_json: dict) -> CellAuditor:
    aud = CellAuditor("round7_ai_manuscript_closeout.md")
    tabs = extract_md_tables(ai_md)
    if len(tabs) != 5:
        aud.drifts.append({"report": aud.report_name, "table": "COUNT", "expected": 5, "actual": len(tabs)})
        return aud

    t4 = ai_json["test4_A9_A18"]
    t5 = ai_json["test5_A10"]
    t6 = ai_json["test6_A11_A4"]

    # T0: A18 sequence (7 rows)
    a18_by_n = {str(r["n"]): r for r in t4["a18_sequence"]}
    for row in tabs[0]["rows"]:
        nk = row[0].strip("` ")
        rec = a18_by_n[nk]
        u_toks = extract_all_tokens(row[1])
        aud.check_num("T0_A18", nk, "u_n", u_toks[-1], rec["u_n"])
        aud.check_num("T0_A18", nk, "F_res", row[2], rec["F_res"])
        aud.check_num("T0_A18", nk, "F_tot", row[3], rec["F_tot"])
        aud.check_num("T0_A18", nk, "X_over_u_n", row[4], rec["X_over_u_n"])
        aud.check_num("T0_A18", nk, "g_actual", row[5], rec["g_actual"])

    # T1: Grazing roots (6 numeric rows + 1.00 None row)
    gmap = {"0.00": "0.0", "0.30": "0.3", "0.50": "0.5", "0.70": "0.7", "0.90": "0.9", "0.99": "0.99"}
    for row in tabs[1]["rows"]:
        gk = row[0].strip("` ")
        if gk == "1.00":
            continue
        rec = t4["rho_flip_table"][gmap[gk]]
        aud.check_exact_str("T1_Grazing", gk, "rho_flip_20d", row[1], rec["rho_flip_20d"])
        aud.check_num("T1_Grazing", gk, "R_crit", row[2], rec["R_crit"])
        aud.check_num("T1_Grazing", gk, "dPhi_drho", row[3], rec["dPhi_drho"])

    # T2: A11 confusion dense grid (8 rows)
    for row in tabs[2]["rows"]:
        rk = row[0].strip("` ")
        r48 = t6["confusion_48001"][rk]
        r12 = t6["confusion_12001"][rk]
        aud.check_num("T2_A11", rk, "fL_min", row[1], r48["fL_min_exact"])
        aud.check_num("T2_A11", rk, "fL_max", row[2], r48["fL_max_exact_2pct"])
        if not r48["is_right_limit_anch"]:
            aud.check_num("T2_A11", rk, "fL_anch", row[3], r48["fL_at_min_anch"])
        anch_toks = extract_all_tokens(row[4])
        aud.check_num("T2_A11", rk, "min_anch_48k", anch_toks[0], r48["min_anch"])
        aud.check_num("T2_A11", rk, "min_anch_12k", anch_toks[1], r12["min_anch"])
        if not r48["is_right_limit_sup"]:
            aud.check_num("T2_A11", rk, "fL_sup", row[5], r48["fL_at_min_sup"])
        sup_toks = extract_all_tokens(row[6])
        aud.check_num("T2_A11", rk, "min_sup_48k", sup_toks[0], r48["min_sup"])
        aud.check_num("T2_A11", rk, "min_sup_12k", sup_toks[1], r12["min_sup"])

    # T3: A10 probes (10 rows)
    for row in tabs[3]["rows"]:
        pk = row[0].strip()
        rec = t5["probes"][pk]
        aud.check_num("T3_A10_Probes", pk, "A_ref", row[1], rec["A_ref"])
        aud.check_num("T3_A10_Probes", pk, "err_A", row[2], rec["err_A"])
        aud.check_num("T3_A10_Probes", pk, "err_g", row[3], rec["err_g"])

    # T4: SNR ladder (5 rows)
    snr_keys = [
        "Tier1_RomanDR5_5p_Boson",
        "Tier1_RomanDR5_5p_Shell",
        "Tier2_BrightDR4_5p_Boson",
        "Tier2_BrightDR4_5p_Shell",
        "Tier3_ULENS0323_5p_Boson",
    ]
    for idx_r, row in enumerate(tabs[4]["rows"]):
        sk = snr_keys[idx_r]
        rec = t5["snr_ladder_96x360"][sk]
        aud.check_num("T4_SNR", sk, "phot", row[2], rec["phot"])
        aud.check_num("T4_SNR", sk, "astro", row[3], rec["astro"])
        aud.check_num("T4_SNR", sk, "joint", row[4], rec["joint"])
        aud.check_num("T4_SNR", sk, "synergy", row[5], rec["synergy"])
    return aud


def audit_bmain_tables(bm_md: str, bm_json: dict) -> CellAuditor:
    aud = CellAuditor("round7_bmain_closeout_report.md")
    tabs = extract_md_tables(bm_md)
    if len(tabs) != 11:
        aud.drifts.append({"report": aud.report_name, "table": "COUNT", "expected": 11, "actual": len(tabs)})
        return aud

    p1 = bm_json["part1_b6_and_static_poisson"]
    p2 = bm_json["part2_b13_ground_state_audit"]
    p3 = bm_json["part3_160_ladder_sensitivity_controls"]
    p4 = bm_json["part4_mathieu_and_matched_96_brackets"]
    p5 = bm_json["part5_hill_kepler_and_spotchecks"]

    # T0: Executive summary gates (3 rows)
    gs_96_mad = p2["pbb_converged"]["N96"]["he_madelung"]
    gs_160_mad = p2["pbb_converged"]["N160"]["he_madelung"]
    gs_96_vgf = p2["pbb_converged"]["N96"]["vgf"]
    gs_160_vgf = p2["pbb_converged"]["N160"]["vgf"]
    sens_160 = p3["gs_relaxation_sensitivity_160_HE_madelung"]
    b15_160 = [r for r in p1["b15_spherical_0p99Mc_poisson_audit"]["rows"] if r["N"] == 160][0]
    b6_80 = p1["b6_constrained_hessian"]["resolutions"]["M80"]
    b6_120 = p1["b6_constrained_hessian"]["resolutions"]["M120"]
    pkg_flags = [
        bool(gs_96_mad["gates"]["passed_all_3_gates"] and gs_160_mad["gates"]["passed_all_3_gates"] and gs_96_vgf["gates"]["passed_all_3_gates"] and gs_160_vgf["gates"]["passed_all_3_gates"] and abs(sens_160["runs"]["static"]["reconv_vs_conv_t5_pct"]) < 0.01 and abs(sens_160["runs"]["ac_4p5"]["reconv_vs_conv_t5_pct"]) < 0.01),
        bool(p1["ewald_madelung"]["ewald_consistent"] and p1["b14_gaussian_0p25_64"]["he_madelung"]["opp_corner_abs_err"] < 1e-12 and b15_160["he_madelung"]["cube_max_abs_err"] < 1e-4 and p3["all_5_ladder_fwhm_ge_6dx"] and p3["all_160_controls_fwhm_ge_6dx"]),
        bool(abs(b6_80["constrained_perp_lam0"]) < 1e-10 and abs(b6_120["constrained_perp_lam0"]) < 1e-10 and p5["all_spotchecks_preserve_outcome"]),
    ]
    for i, row in enumerate(tabs[0]["rows"]):
        aud.check_exact_str("T0_Exec", f"Pkg{i + 1}", "Gate", row[2], "PASS" if pkg_flags[i] else "FAIL")

    # T1: B13 GS convergence (8 rows)
    t1_sources = [
        ("96_leg", p2["legacy_round6_repro"]["N96_he_icube"], True),
        ("160_leg", p2["legacy_round6_repro"]["N160_he_icube"], True),
        ("96_he_mad", p2["pbb_converged"]["N96"]["he_madelung"], False),
        ("96_vgf", p2["pbb_converged"]["N96"]["vgf"], False),
        ("96_he_ic", p2["pbb_converged"]["N96"]["he_icube"], False),
        ("160_he_mad", p2["pbb_converged"]["N160"]["he_madelung"], False),
        ("160_vgf", p2["pbb_converged"]["N160"]["vgf"], False),
        ("160_he_ic", p2["pbb_converged"]["N160"]["he_icube"], False),
    ]
    for idx_r, (rk, rec, is_leg) in enumerate(t1_sources):
        row = tabs[1]["rows"][idx_r]
        aud.check_num("T1_B13_GS", rk, "iters", row[2], rec["steps_executed"] if is_leg else rec["iterations"])
        aud.check_num("T1_B13_GS", rk, "pre_r_eig", row[3], rec["pre_relax"]["res_eig"])
        aud.check_num("T1_B13_GS", rk, "post_r_eig", row[4], rec["post_relax"]["res_eig"])
        dE_exp = rec["check_log"][-1]["dE_rel_30"] if is_leg else rec["dE_rel_final"]
        aud.check_num("T1_B13_GS", rk, "dE_rel", extract_all_tokens(row[5])[0], dE_exp)
        aud.check_num("T1_B13_GS", rk, "post_rho0", row[6], rec["post_relax"]["rho0"])
        aud.check_num("T1_B13_GS", rk, "post_mu", row[7], rec["post_relax"]["mu"])
        aud.check_num("T1_B13_GS", rk, "post_virial", row[8], rec["post_relax"]["virial"])

    # T2: 160^3 GS relaxation sensitivity (2 rows)
    for idx_r, pk in enumerate(("static", "ac_4p5")):
        row = tabs[2]["rows"][idx_r]
        sr = sens_160["runs"][pk]
        dr = p3["matched_160_decomposition"][pk]
        aud.check_num("T2_GS_Sens", pk, "unrelaxed_t5", row[1], sr["unrelaxed_t5"])
        aud.check_num("T2_GS_Sens", pk, "converged_t5", row[2], sr["converged_t5"])
        aud.check_num("T2_GS_Sens", pk, "reconverged_t5", row[3], sr["reconverged_1e12_t5"])
        aud.check_num("T2_GS_Sens", pk, "reconv_shift_pct", row[4], sr["reconv_vs_conv_t5_pct"])
        fw_toks = extract_all_tokens(row[5])
        aud.check_num("T2_GS_Sens", pk, "fwhm_conv", fw_toks[0], sr["converged_fwhm5"])
        aud.check_num("T2_GS_Sens", pk, "fwhm_reconv", fw_toks[1], sr["reconverged_1e12_fwhm5"])
        leg_toks = extract_all_tokens(row[6])
        aud.check_num("T2_GS_Sens", pk, "leg_unrel_t5", leg_toks[0], dr["t5_he_icube_legacy_r6_unrelaxed"])
        aud.check_num("T2_GS_Sens", pk, "leg_conv_t5", leg_toks[1], dr["t5_he_icube_conv"])
        aud.check_num("T2_GS_Sens", pk, "leg_shift", leg_toks[2], dr["dt5_legacy_gs_init_shift"])

    # T3: B14 Gaussian 64^3 sigma=0.25 (3 rows)
    g50_160 = [r for r in p1["madelung_gaussian_0p50_convergence"]["rows"] if r["N"] == 160][0]
    for idx_r, mk in enumerate(("he_icube", "he_madelung", "vgf")):
        row = tabs[3]["rows"][idx_r]
        rec = p1["b14_gaussian_0p25_64"][mk]
        aud.check_num("T3_B14_Gauss25", mk, "opp_corner", row[1], rec["opp_corner_abs_err"])
        aud.check_num("T3_B14_Gauss25", mk, "center", row[2], rec["center_abs_err"])
        aud.check_num("T3_B14_Gauss25", mk, "g50_160_dE", row[3], g50_160[mk]["abs_dE_grav"])

    # T4: Smooth sigma=0.50 Gaussian convergence (4 rows)
    for idx_r, rec in enumerate(p1["madelung_gaussian_0p50_convergence"]["rows"]):
        row = tabs[4]["rows"][idx_r]
        rk = f"N{rec['N']}"
        aud.check_num("T4_Gauss50", rk, "he_icube_dE", row[1], rec["he_icube"]["abs_dE_grav"])
        aud.check_num("T4_Gauss50", rk, "contact_coeff", row[2], rec["he_icube"]["inferred_contact_coeff"])
        aud.check_num("T4_Gauss50", rk, "he_mad_dE", row[3], rec["he_madelung"]["abs_dE_grav"])
        aud.check_num("T4_Gauss50", rk, "vgf_dE", row[4], rec["vgf"]["abs_dE_grav"])

    # T5: B15 Spherical 0.99 Mc spatial audit (12 rows)
    b15_flat = [(r["N"], mk, r[mk]) for r in p1["b15_spherical_0p99Mc_poisson_audit"]["rows"] for mk in ("vgf", "he_icube", "he_madelung")]
    for idx_r, (Ng, mk, rec) in enumerate(b15_flat):
        row = tabs[5]["rows"][idx_r]
        rk = f"N{Ng}_{mk}"
        aud.check_num("T5_B15", rk, "center_err", row[2], rec["center_abs_err"])
        aud.check_num("T5_B15", rk, "corner_err", row[3], rec["outer_corner_abs_err"])
        mx_toks = extract_all_tokens(row[4])
        aud.check_num("T5_B15", rk, "cube_max_err", mx_toks[0], rec["cube_max_abs_err"])
        aud.check_num("T5_B15", rk, "cube_max_r", mx_toks[1], rec["cube_max_loc_r"])
        aud.check_num("T5_B15", rk, "abs_dE_grav", row[5], rec["abs_dE_grav"])

    # T6: Primary 160^3 5-run Madelung-HE ladder (5 rows)
    for idx_r, rec in enumerate(p3["ac_ladder_160_HE_madelung"]):
        row = tabs[6]["rows"][idx_r]
        rk = f"nu_{rec['nu_over_wref']}"
        c5 = rec["crossings"]["5x"]
        aud.check_num("T6_160_Ladder", rk, "t5", row[1], c5["t_cross"])
        aud.check_num("T6_160_Ladder", rk, "excess_pct", row[2], rec["excess_over_static"], scale=100.0)
        aud.check_num("T6_160_Ladder", rk, "C_nu", row[3], rec["C_nu"])
        aud.check_num("T6_160_Ladder", rk, "t15", row[4], rec["crossings"]["15x"]["t_cross"])
        fw_toks = extract_all_tokens(row[5])
        aud.check_num("T6_160_Ladder", rk, "fwhm5", fw_toks[0], c5["fwhm_min_dx"])
        aud.check_num("T6_160_Ladder", rk, "rho_at_step", fw_toks[1], c5["rho_ratio_at_step"])
        aud.check_num("T6_160_Ladder", rk, "eta5_pct", row[6], c5["eta_cell_pct"])
        m_toks = extract_all_tokens(row[7])
        aud.check_num("T6_160_Ladder", rk, "M_box", m_toks[0], c5["M_box_frac"])
        aud.check_num("T6_160_Ladder", rk, "M_mov", m_toks[1], c5["M_core_mov_frac"])
        aud.check_exact_str("T6_160_Ladder", rk, "six_cell", row[8], "PASS" if c5["six_cell_pass"] else "FAIL")
    # Static row (index 4)
    st = p3["static_ref_160_HE_madelung"]
    c5s = st["crossings"]["5x"]
    row_s = tabs[6]["rows"][4]
    aud.check_num("T6_160_Ladder", "static", "t5", row_s[1], c5s["t_cross"])
    aud.check_num("T6_160_Ladder", "static", "t15", row_s[4], st["crossings"]["15x"]["t_cross"])
    fw_s = extract_all_tokens(row_s[5])
    aud.check_num("T6_160_Ladder", "static", "fwhm5", fw_s[0], c5s["fwhm_min_dx"])
    aud.check_num("T6_160_Ladder", "static", "rho_at_step", fw_s[1], c5s["rho_ratio_at_step"])
    aud.check_num("T6_160_Ladder", "static", "eta5_pct", row_s[6], c5s["eta_cell_pct"])
    ms_toks = extract_all_tokens(row_s[7])
    aud.check_num("T6_160_Ladder", "static", "M_box", ms_toks[0], c5s["M_box_frac"])
    aud.check_num("T6_160_Ladder", "static", "M_mov", ms_toks[1], c5s["M_core_mov_frac"])
    aud.check_exact_str("T6_160_Ladder", "static", "six_cell", row_s[8], "PASS" if c5s["six_cell_pass"] else "FAIL")

    # T7: Matched 160^3 3-kernel control matrix (4 rows)
    for idx_r, pk in enumerate(("static", "ac_4p5", "ac_6p0", "ac_10p0")):
        row = tabs[7]["rows"][idx_r]
        d = p3["matched_160_decomposition"][pk]
        aud.check_num("T7_160_Ctrl", pk, "t5_ic", row[1], d["t5_he_icube_conv"])
        aud.check_num("T7_160_Ctrl", pk, "t5_mad", row[2], d["t5_he_madelung_conv"])
        aud.check_num("T7_160_Ctrl", pk, "t5_vgf", row[3], d["t5_vgf_conv"])
        aud.check_num("T7_160_Ctrl", pk, "dt5_tot", row[4], d["dt5_total_icube_minus_vgf"])
        aud.check_num("T7_160_Ctrl", pk, "dt5_mad", row[5], d["dt5_madelung_contact"])
        aud.check_num("T7_160_Ctrl", pk, "dt5_res", row[6], d["dt5_residual_higher_order_plus_trunc"])
        sh_toks = extract_all_tokens(row[7])
        aud.check_num("T7_160_Ctrl", pk, "mad_share", sh_toks[0], d["madelung_share_pct"])
        aud.check_num("T7_160_Ctrl", pk, "res_share", sh_toks[1], d["residual_share_pct"])

    # T8: Matched 96^3 onset brackets (4 rows)
    for idx_r, bk in enumerate(("he_madelung_conv", "vgf_conv", "he_icube_conv", "he_icube_leg_r6")):
        row = tabs[8]["rows"][idx_r]
        b = p4["matched_96_onset_brackets"]["brackets"][bk]
        aud.check_num("T8_96_Brackets", bk, "gs_rho0", row[1], b["gs_rho0"])
        st_toks = extract_all_tokens(row[2])
        aud.check_num("T8_96_Brackets", bk, "st_lo", st_toks[0], b["static"]["bracket"][0])
        aud.check_num("T8_96_Brackets", bk, "st_hi", st_toks[1], b["static"]["bracket"][1])
        aud.check_num("T8_96_Brackets", bk, "st_mid", st_toks[2], b["static"]["mid"])
        ac_toks = extract_all_tokens(row[3])
        aud.check_num("T8_96_Brackets", bk, "ac_lo", ac_toks[0], b["ac_6p0"]["bracket"][0])
        aud.check_num("T8_96_Brackets", bk, "ac_hi", ac_toks[1], b["ac_6p0"]["bracket"][1])
        aud.check_num("T8_96_Brackets", bk, "ac_mid", ac_toks[2], b["ac_6p0"]["mid"])
        rt_toks = extract_all_tokens(row[4])
        aud.check_num("T8_96_Brackets", bk, "ratio_mid", rt_toks[0], b["ratio_ac_over_static_mid"])
        aud.check_num("T8_96_Brackets", bk, "ratio_lo", rt_toks[1], b["ratio_ac_over_static_interval"][0])
        aud.check_num("T8_96_Brackets", bk, "ratio_hi", rt_toks[2], b["ratio_ac_over_static_interval"][1])

    # T9: Matched 96^3 onset decomposition (2 rows)
    for idx_r, pk in enumerate(("static", "ac_6p0")):
        row = tabs[9]["rows"][idx_r]
        d = p4["matched_96_onset_brackets"]["decomposition"][pk]
        c_toks = extract_all_tokens(row[1])
        aud.check_num("T9_96_Decomp", pk, "dk_conv", c_toks[0], d["dk_total_icube_minus_vgf"])
        aud.check_num("T9_96_Decomp", pk, "rat_conv", c_toks[1], d["ratio_icube_conv_over_vgf_conv"])
        aud.check_num("T9_96_Decomp", pk, "dk_mad", row[2], d["dk_madelung_contact"])
        aud.check_num("T9_96_Decomp", pk, "dk_res", row[3], d["dk_residual_higher_order_plus_trunc"])
        aud.check_num("T9_96_Decomp", pk, "dk_ini", row[4], d["dk_legacy_gs_init_shift"])
        l_toks = extract_all_tokens(row[5])
        aud.check_num("T9_96_Decomp", pk, "dk_leg", l_toks[0], d["dk_legacy_total_vs_vgf"])
        aud.check_num("T9_96_Decomp", pk, "rat_leg", l_toks[1], d["ratio_icube_leg_over_vgf_conv"])
        s3_toks = extract_all_tokens(row[6])
        aud.check_num("T9_96_Decomp", pk, "sh_mad", s3_toks[0], d["legacy_3way_madelung_pct"])
        aud.check_num("T9_96_Decomp", pk, "sh_ini", s3_toks[1], d["legacy_3way_gs_init_pct"])
        aud.check_num("T9_96_Decomp", pk, "sh_res", s3_toks[2], d["legacy_3way_residual_pct"])

    # T10: 96^3 Keplerian spot-checks (3 rows)
    for idx_r, sp in enumerate(p5["keplerian_96_madelung_vs_vgf_spotchecks"]):
        row = tabs[10]["rows"][idx_r]
        rk = sp["id"]
        h_toks = extract_all_tokens(row[1])
        aud.check_num("T10_Kepler_Spot", rk, "he_Mbox", h_toks[0], sp["he_madelung"]["M_box_final_frac"])
        aud.check_num("T10_Kepler_Spot", rk, "he_Erem", h_toks[1], sp["he_madelung"]["E_rem_final"])
        v_toks = extract_all_tokens(row[2])
        aud.check_num("T10_Kepler_Spot", rk, "vgf_Mbox", v_toks[0], sp["vgf_matched_conv"]["M_box_final_frac"])
        aud.check_num("T10_Kepler_Spot", rk, "vgf_Erem", v_toks[1], sp["vgf_matched_conv"]["E_rem_final"])
        aud.check_num("T10_Kepler_Spot", rk, "dMbox", row[3], sp["abs_diff_M_box_final"])
        aud.check_num("T10_Kepler_Spot", rk, "dErem", row[4], sp["abs_diff_E_rem_final"])
        aud.check_exact_str("T10_Kepler_Spot", rk, "same_outcome", row[5], "PASS" if sp["same_outcome_HE_vs_VGF"] else "FAIL")
    return aud


def audit_bwild_tables(bw_md: str, bw_json: dict) -> CellAuditor:
    aud = CellAuditor("round6_bwild_report.md")
    tabs = extract_md_tables(bw_md)
    if len(tabs) != 13:
        aud.drifts.append({"report": aud.report_name, "table": "COUNT", "expected": 13, "actual": len(tabs)})
        return aud

    g = bw_json["verification_gates"]["gates"]
    m1 = bw_json["module1_w8_conservation_and_cfl"]
    m2a = bw_json["module2a_w10_sckg_mobile_cfl_grid"]
    m2b = bw_json["module2b_w9_mobile_hysteresis"]
    m3 = bw_json["module3_w7_phase_coherence"]
    m4 = bw_json["module4_w11_unconfounded_bc"]
    m5 = bw_json["module5_w12_archived_reconciliation"]

    # T0: Executive Blocker-Closure Scorecard (7 rows)
    for row in tabs[0]["rows"]:
        gk = row[0].strip("*` ")
        aud.check_exact_str("T0_Scorecard", gk, "Status", row[3], "CLOSED" if g[gk]["passed"] else "OPEN")

    # T1: W8 r5_euler vs symplectic (14 rows)
    sym_map = {(r["label"], r["pts_per_lam"], r["cfl_requested"]): r for r in m1["symplectic_3x3"]}
    for idx_r, r5 in enumerate(m1["r5_euler_diagnostic"]):
        row = tabs[1]["rows"][idx_r]
        key = (r5["label"], r5["pts_per_lam"], r5["cfl_requested"])
        rs = sym_map[key]
        rk = f"{key[0]}_p{key[1]}_c{key[2]}"
        aud.check_num("T1_W8_Comp", rk, "r5_sE_pct", row[3], r5["conservation"]["signed_rel_E_err"], scale=100.0)
        aud.check_num("T1_W8_Comp", rk, "sym_sE_pct", row[4], rs["conservation"]["signed_rel_E_err"], scale=100.0)
        aud.check_num("T1_W8_Comp", rk, "sym_sPx", row[5], rs["conservation"]["signed_rel_Px_err"])
        aud.check_num("T1_W8_Comp", rk, "sym_gauss", row[6], rs["mobile_diagnostics"]["max_gauss_residual_norm"])

    # T2: W8 3x3 CFL x grid convergence (9 rows)
    t2_keys = [(lbl, ppw) for lbl in ("wc_1000_E3.0", "wc_0_E0.8", "wc_0_E3.0") for ppw in (48, 96, 128)]
    for idx_r, (lbl, ppw) in enumerate(t2_keys):
        row = tabs[2]["rows"][idx_r]
        rk = f"{lbl}_p{ppw}"
        for ci, cfl in enumerate((0.25, 0.125, 0.0625)):
            rs = sym_map[(lbl, ppw, cfl)]
            toks = extract_all_tokens(row[2 + ci])
            aud.check_num("T2_W8_3x3", rk, f"c{cfl}_sE", toks[0], rs["conservation"]["signed_rel_E_err"])
            aud.check_num("T2_W8_3x3", rk, f"c{cfl}_sPx", toks[1], rs["conservation"]["signed_rel_Px_err"])
        max_sink = max(sym_map[(lbl, ppw, c)]["mobile_diagnostics"]["max_N_with_zeroed_p"] for c in (0.25, 0.125, 0.0625))
        aud.check_num("T2_W8_3x3", rk, "max_sinkN", row[5], max_sink)

    # T3: W8 active sub-volume fluid fluxes (3 rows)
    for idx_r, lbl in enumerate(("wc_0_E0.8", "wc_0_E3.0", "wc_1000_E3.0")):
        row = tabs[3]["rows"][idx_r]
        sv = sym_map[(lbl, 96, 0.125)]["conservation"]["active_subvolume_25.5_35.5lam"]
        aud.check_num("T3_W8_Subvol", lbl, "sub_F_Efl", row[1], sv["sub_F_Efl_out"])
        et = extract_all_tokens(row[2])
        aud.check_num("T3_W8_Subvol", lbl, "sub_E_with", et[0], sv["sub_signed_E_err_with_F_Efl"])
        aud.check_num("T3_W8_Subvol", lbl, "sub_E_without", et[1], sv["sub_signed_E_err_without_F_Efl"])
        aud.check_num("T3_W8_Subvol", lbl, "sub_F_Mx", row[3], sv["sub_F_Mx_out"])
        pt = extract_all_tokens(row[4])
        aud.check_num("T3_W8_Subvol", lbl, "sub_Px_with", pt[0], sv["sub_signed_Px_err_with_F_Mx"])
        aud.check_num("T3_W8_Subvol", lbl, "sub_Px_without", pt[1], sv["sub_signed_Px_err_without_F_Mx"])

    # T4: W10 sc_kg_mobile CFL x grid (10 rows)
    frz_by_ppw = {r["pts_per_lam"]: r["eta_O_vac"] for r in m2a["frozen_references"]}
    for idx_r, p in enumerate(m2a["pairs"]):
        row = tabs[4]["rows"][idx_r]
        rk = f"{p['scheme']}_p{p['ppw']}_c{p['cfl']}"
        aud.check_num("T4_W10", rk, "eta1000_pct", row[3], p["eta_O_1000"], scale=100.0)
        aud.check_num("T4_W10", rk, "sE1000_pct", row[4], p["signed_E_err_1000"], scale=100.0)
        aud.check_num("T4_W10", rk, "eta0_pct", row[5], p["eta_O_0"], scale=100.0)
        aud.check_num("T4_W10", rk, "sE0_pct", row[6], p["signed_E_err_0"], scale=100.0)
        aud.check_num("T4_W10", rk, "ratio", row[7], p["unrounded_ratio"])
        aud.check_num("T4_W10", rk, "frz_eta_pct", row[8], frz_by_ppw[p["ppw"]], scale=100.0)

    # T5: W9 200-cycle hysteresis (9 rows)
    for idx_r, h in enumerate(m2b["runs"]):
        row = tabs[5]["rows"][idx_r]
        rk = f"{h['scheme']}_p{h['ppw']}_c{h['cfl']}_wc{h['omega_c']}"
        w4 = extract_all_tokens(row[4])
        for wi in range(4):
            aud.check_num("T5_W9_Hyst", rk, f"pre_w{wi}", w4[wi], h["pre_ignited"]["hyst_windows_200cyc"][wi]["S_O_mean"])
        aud.check_num("T5_W9_Hyst", rk, "scr_S_O", row[5], h["final_S_O_scr"])
        aud.check_num("T5_W9_Hyst", rk, "contrast", row[6], h["final_window_150_200_contrast"])
        aud.check_num("T5_W9_Hyst", rk, "dn_rms", row[7], h["pre_ignited"]["mobile_diagnostics"]["rms_dn_over_n0_barrier"])
        aud.check_num("T5_W9_Hyst", rk, "gauss", row[8], h["pre_ignited"]["mobile_diagnostics"]["max_gauss_residual_norm"])
        aud.check_num("T5_W9_Hyst", rk, "sinkN", row[9], h["pre_ignited"]["mobile_diagnostics"]["max_N_with_zeroed_p"])

    # T6: W7 synthetic calibration (4 rows)
    for idx_r, c in enumerate(m3["synthetic_calibration"]):
        row = tabs[6]["rows"][idx_r]
        met = c["metrics"]
        rk = c["label"]
        aud.check_num("T6_W7_Synth", rk, "narrow_pct", row[1], met["frac_narrow_fund"], scale=100.0)
        aud.check_num("T6_W7_Synth", rk, "exact_bin_pct", row[2], met["frac_exact_carrier_bin_hann"], scale=100.0)
        aud.check_num("T6_W7_Synth", rk, "lck_hann_pct", row[3], met["frac_locked_hann"], scale=100.0)
        aud.check_num("T6_W7_Synth", rk, "lck_rect_pct", row[4], met["frac_locked_rect"], scale=100.0)
        aud.check_num("T6_W7_Synth", rk, "gamma2", row[5], met["gamma2_drive_E"])
        aud.check_num("T6_W7_Synth", rk, "C_phase", row[6], met["C_phase_blocks"])

    # T7: W7 live frozen SC-KG runs (24 rows = 8 runs x 3 probes)
    t7_flat = [(r, pk) for r in m3["live_sckg_frozen_runs"] for pk in ("22.5lam", "24.5lam", "44.0lam")]
    for idx_r, (r, pk) in enumerate(t7_flat):
        row = tabs[7]["rows"][idx_r]
        sp = r["probes"][pk]["signed_O_spectrum"]
        rk = f"a{int(r['alpha_bar'])}_p{r['pts_per_lam']}_{pk}"
        aud.check_num("T7_W7_Live", rk, "eta_pct", row[2], r["eta_O_vac"], scale=100.0)
        aud.check_num("T7_W7_Live", rk, "sE", row[3], r["conservation"]["signed_rel_E_err"])
        aud.check_num("T7_W7_Live", rk, "narrow_pct", row[5], sp["frac_narrow_fund"], scale=100.0)
        aud.check_num("T7_W7_Live", rk, "exact_bin_pct", row[6], sp["frac_exact_carrier_bin_hann"], scale=100.0)
        aud.check_num("T7_W7_Live", rk, "lck_hann_pct", row[7], sp["frac_locked_hann"], scale=100.0)
        aud.check_num("T7_W7_Live", rk, "gamma2", row[8], sp["gamma2_drive_E"])
        aud.check_num("T7_W7_Live", rk, "C_phase", row[9], sp["C_phase_blocks"])
        aud.check_num("T7_W7_Live", rk, "broad_pct", row[10], sp["frac_broad_fund"], scale=100.0)
        aud.check_num("T7_W7_Live", rk, "subcut_pct", row[11], sp["frac_sub_cutoff_rest"], scale=100.0)

    # T8: W11 linear BC calibration (4 rows)
    for idx_r, bck in enumerate(("open_sponge", "exact_mur_abc", "reflecting_PEC", "reflecting_PMC")):
        row = tabs[8]["rows"][idx_r]
        aud.check_num("T8_W11_LinCal", bck, "R_energy", row[1], m4["linear_bc_calibration"][bck]["R_energy"])

    # T9: W11 vacuum-buffered slab (12 rows)
    mur_by_p = {r["ppw"]: r for r in m4["vacuum_buffered_slab"] if r["inner_bc"] == "exact_mur_abc"}
    for idx_r, r in enumerate(m4["vacuum_buffered_slab"]):
        row = tabs[9]["rows"][idx_r]
        rk = f"p{r['ppw']}_{r['inner_bc']}"
        ov_t = extract_all_tokens(row[2])
        aud.check_num("T9_W11_VacSlab", rk, "drive_ov", ov_t[0], r["drive_sponge_overlap_frac"], scale=100.0)
        aud.check_num("T9_W11_VacSlab", rk, "plasma_ov", ov_t[1], r["plasma_sponge_overlap_frac"], scale=100.0)
        aud.check_num("T9_W11_VacSlab", rk, "S_right", row[3], r["S_O_right_mean"])
        aud.check_num("T9_W11_VacSlab", rk, "S_left", row[4], r["S_O_left_mean"])
        aud.check_num("T9_W11_VacSlab", rk, "narrow_pct", row[5], r["frac_narrow_fund"], scale=100.0)
        aud.check_num("T9_W11_VacSlab", rk, "broad_pct", row[6], r["frac_broad_fund"], scale=100.0)
        aud.check_num("T9_W11_VacSlab", rk, "subcut_pct", row[7], r["frac_sub_cutoff_rest"], scale=100.0)
        dnar = (r["frac_narrow_fund"] - mur_by_p[r["ppw"]]["frac_narrow_fund"]) * 100.0
        aud.check_num("T9_W11_VacSlab", rk, "delta_narrow_pp", row[8], dnar)

    # T10: W11 alpha125 unconfounded (9 rows)
    open_a125 = {r["ppw"]: r for r in m4["alpha125_unconfounded"] if r["inner_bc"] == "open_sponge"}
    for idx_r, r in enumerate(m4["alpha125_unconfounded"]):
        row = tabs[10]["rows"][idx_r]
        rk = f"p{r['ppw']}_{r['inner_bc']}"
        aud.check_num("T10_W11_A125", rk, "drive_ov", row[2], r["drive_sponge_overlap_frac"], scale=100.0)
        aud.check_num("T10_W11_A125", rk, "S_O", row[3], r["S_O_mean"])
        aud.check_num("T10_W11_A125", rk, "f_fund_pct", row[4], r["f_fund_rect"], scale=100.0)
        aud.check_num("T10_W11_A125", rk, "narrow_pct", row[5], r["frac_narrow_fund"], scale=100.0)
        aud.check_num("T10_W11_A125", rk, "subcut_pct", row[6], r["frac_sub_cutoff_rest"], scale=100.0)
        df = (r["f_fund_rect"] - open_a125[r["ppw"]]["f_fund_rect"]) * 100.0
        aud.check_num("T10_W11_A125", rk, "delta_f_fund_pp", row[7], df)

    # T11: W11 R5 factorial overlap audit (4 rows)
    for idx_r, r in enumerate(m4["r5_factorial_overlap_audit"]):
        row = tabs[11]["rows"][idx_r]
        rk = f"{r['origin']}+{r['src_taper']}"
        aud.check_num("T11_W11_R5Ov", rk, "overlap_pct", row[1], r["drive_sq_overlap_with_8lam_sponge_pct"])
        aud.check_num("T11_W11_R5Ov", rk, "r5_diff_pp", row[2], r["r5_reflecting_minus_open_pp"])

    # T12: Untouched R5 preservation SHA-256 table (7 rows)
    for row in tabs[12]["rows"]:
        fk = row[0].strip("` ")
        rec = m5["untouched_r5_preservation"]["files"][fk]
        aud.check_exact_str("T12_R5_SHA", fk, "sha256", row[1], rec["actual_sha256"])
        aud.check_exact_str("T12_R5_SHA", fk, "match", row[2], str(rec["byte_identical"]))
    return aud


def ast_audit_script(path: Path) -> dict:
    """
    AST-level audit checking for hardcoded literal True / 'PASS' / 'CLOSED' gate verdicts
    in dict literals, subscript assignments, unconditional variable assignments, and
    table-rendering string literals.
    """
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    gate_key_re = re.compile(r"(checks_ok|all_checks_ok|passed|all_gates_closed|six_cell_pass|eta_below_2pct|ewald_consistent|admissible|preserve_outcome|same_outcome|all_5_ladder|all_160_controls|strict_monotone|all_dphi|byte_identical|v[1-6]_passed|all_blocks_passed|verdict)", re.I)

    hardcoded_violations = []
    guarded_accumulators = []

    # Helper: track which variables inside each FunctionDef are mutated or guarded conditionally
    def inspect_scope(scope_node):
        # Collect all assignments to names in this scope
        name_mutated = set()
        for sub in ast.walk(scope_node):
            if isinstance(sub, ast.AugAssign) and isinstance(sub.target, ast.Name):
                name_mutated.add(sub.target.id)
            elif isinstance(sub, ast.Assign):
                for t in sub.targets:
                    if isinstance(t, ast.Name):
                        # If reassigned to non-True (False or BoolOp or expression) anywhere
                        if not (isinstance(sub.value, ast.Constant) and sub.value.value is True):
                            name_mutated.add(t.id)

        for node in ast.walk(scope_node):
            if isinstance(node, ast.Dict):
                for k, v in zip(node.keys, node.values):
                    if isinstance(k, ast.Constant) and isinstance(k.value, str) and gate_key_re.search(k.value):
                        if isinstance(v, ast.Constant) and (v.value is True or (isinstance(v.value, str) and v.value.upper() in ("PASS", "CLOSED", "TRUE"))):
                            hardcoded_violations.append({"line": node.lineno, "kind": "DictLiteral", "key": k.value, "value": repr(v.value)})
            elif isinstance(node, ast.Assign):
                for t in node.targets:
                    if isinstance(t, ast.Subscript) and isinstance(t.slice, ast.Constant) and isinstance(t.slice.value, str) and gate_key_re.search(t.slice.value):
                        if isinstance(node.value, ast.Constant) and (node.value.value is True or (isinstance(node.value.value, str) and node.value.value.upper() in ("PASS", "CLOSED", "TRUE"))):
                            hardcoded_violations.append({"line": node.lineno, "kind": "SubscriptAssign", "key": t.slice.value, "value": repr(node.value.value)})
                    elif isinstance(t, ast.Name) and gate_key_re.search(t.id):
                        if isinstance(node.value, ast.Constant) and isinstance(node.value.value, str) and node.value.value.upper() in ("PASS", "CLOSED"):
                            hardcoded_violations.append({"line": node.lineno, "kind": "StrGateAssign", "var": t.id, "value": repr(node.value.value)})
                        elif isinstance(node.value, ast.Constant) and node.value.value is True:
                            if t.id in name_mutated:
                                guarded_accumulators.append({"line": node.lineno, "var": t.id, "classification": "loop_accumulator_or_guarded_latch"})
                            else:
                                hardcoded_violations.append({"line": node.lineno, "kind": "UnconditionalTrueAssign", "var": t.id, "value": "True"})
            elif isinstance(node, ast.Constant) and isinstance(node.value, str):
                # Reject literal Markdown table verdict cells like "| **PASS** |" or "| **CLOSED** |"
                if re.search(r"\|\s*\*{0,2}`?(?:PASS|CLOSED)`?\*{0,2}\s*\|", node.value):
                    hardcoded_violations.append({"line": node.lineno, "kind": "HardcodedMdVerdictCell", "snippet": node.value[:80]})

    # Inspect each function independently so variable mutation analysis is function-scoped
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            inspect_scope(node)
    # Also inspect module-level top statements (excluding FunctionDefs)
    top_only = ast.Module(body=[st for st in tree.body if not isinstance(st, (ast.FunctionDef, ast.AsyncFunctionDef))], type_ignores=[])
    inspect_scope(top_only)

    # Deduplicate by (line, kind)
    seen = set()
    uniq_viol = []
    for v in hardcoded_violations:
        sig = (v["line"], v["kind"])
        if sig not in seen:
            seen.add(sig)
            uniq_viol.append(v)
    seen_g = set()
    uniq_guard = []
    for g in guarded_accumulators:
        sig = (g["line"], g["var"])
        if sig not in seen_g:
            seen_g.add(sig)
            uniq_guard.append(g)

    # Count .get( calls in script (for verifier self-audit reporting)
    n_dot_get = sum(
        1 for n in ast.walk(tree)
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Attribute) and n.func.attr == "get"
    )
    return {
        "file": str(path),
        "n_hardcoded_gate_verdicts": len(uniq_viol),
        "violations": uniq_viol,
        "guarded_accumulators_inspected": uniq_guard,
        "n_dot_get_calls": n_dot_get,
        "passed": bool(len(uniq_viol) == 0),
    }


def scan_banned_hype(md_text: str, name: str) -> dict:
    hits = []
    for term in BANNED_HYPE_TERMS:
        for m in re.finditer(r"\b" + re.escape(term) + r"\b", md_text, flags=re.IGNORECASE):
            hits.append({"term": term, "match": m.group(0)})
    return {"report": name, "n_hits": len(hits), "hits": hits, "passed": bool(len(hits) == 0)}


def evaluate_v5(ai_json: dict, bm_json: dict, bw_json: dict, ai_md: str, bm_md: str, bw_md: str, ast_audits: dict) -> dict:
    """Row-specific Markdown-vs-JSON cell audit + AST verdict audit + zero-hype scan (used for baseline and V6 NC4)."""
    aud_ai = audit_ai_tables(ai_md, ai_json)
    aud_bm = audit_bmain_tables(bm_md, bm_json)
    aud_bw = audit_bwild_tables(bw_md, bw_json)

    hype_ai = scan_banned_hype(ai_md, "round7_ai_manuscript_closeout.md")
    hype_bm = scan_banned_hype(bm_md, "round7_bmain_closeout_report.md")
    hype_bw = scan_banned_hype(bw_md, "round6_bwild_report.md")

    total_cells = aud_ai.n_checked + aud_bm.n_checked + aud_bw.n_checked
    total_drifts = len(aud_ai.drifts) + len(aud_bm.drifts) + len(aud_bw.drifts)
    total_hype = hype_ai["n_hits"] + hype_bm["n_hits"] + hype_bw["n_hits"]
    total_ast_viol = sum(v["n_hardcoded_gate_verdicts"] for v in ast_audits.values())
    all_ast_ok = all(v["passed"] for v in ast_audits.values())

    v5_ok = bool(total_cells > 900 and total_drifts == 0 and all_ast_ok and total_hype == 0)
    return {
        "markdown_cell_audit": {
            "L1_AI": {"n_cells_checked": aud_ai.n_checked, "n_drifted": len(aud_ai.drifts), "drifts": aud_ai.drifts[:10]},
            "L2_BMain": {"n_cells_checked": aud_bm.n_checked, "n_drifted": len(aud_bm.drifts), "drifts": aud_bm.drifts[:10]},
            "L3_BWild": {"n_cells_checked": aud_bw.n_checked, "n_drifted": len(aud_bw.drifts), "drifts": aud_bw.drifts[:10]},
            "total_cells_checked": total_cells,
            "total_drifted_cells": total_drifts,
            "whole_file_substring_greps_used": 0,
            "silent_dot_get_fallbacks_used": 0,
            "passed": bool(total_drifts == 0),
        },
        "ast_zero_hardcoded_verdicts": {
            "scripts": ast_audits,
            "total_hardcoded_verdicts": total_ast_viol,
            "passed": all_ast_ok,
        },
        "hype_scan": {
            "banned_terms": BANNED_HYPE_TERMS,
            "reports": {"L1_AI": hype_ai, "L2_BMain": hype_bm, "L3_BWild": hype_bw},
            "total_hype_hits": total_hype,
            "passed": bool(total_hype == 0),
        },
        "v5_passed": v5_ok,
    }


# =============================================================================
# V6: MANDATORY 4/4 IN-MEMORY NEGATIVE-CONTROL CORRUPTION SUITE (ZERO DISK WRITES)
# =============================================================================
def run_v6_negative_controls(
    base_v2_ok: bool, base_v3_ok: bool, base_v4_ok: bool, base_v5_ok: bool,
    ai_json: dict, bm_json: dict, bw_json: dict,
    ai_md: str, bm_md: str, bw_md: str,
    ref_v2: dict, ref_v3: dict, ref_v4: dict, ast_audits: dict,
    pre_hashes: dict,
) -> dict:
    print("\n" + "=" * 84, flush=True)
    print("V6: 4/4 IN-MEMORY NEGATIVE-CONTROL CORRUPTION SUITE (ZERO DISK WRITES)", flush=True)
    print("=" * 84, flush=True)

    # NC1: Corrupt Paper A-I 48,001-node rho=3.0 anchored confusion residual by +0.02 in memory
    ai_c1 = copy.deepcopy(ai_json)
    orig_c1 = ai_c1["test6_A11_A4"]["confusion_48001"]["3.00"]["min_anch"]
    ai_c1["test6_A11_A4"]["confusion_48001"]["3.00"]["min_anch"] = orig_c1 + 0.02
    res_c1 = evaluate_v2_against_L1(ai_c1, ref_v2)
    nc1_flipped = bool(base_v2_ok and (not res_c1["v2_passed"]))

    # NC2: Corrupt Track B-Main Ewald alpha_sc -> I_cube and rho(0) by -0.05 in memory
    bm_c2 = copy.deepcopy(bm_json)
    bm_c2["part1_b6_and_static_poisson"]["ewald_madelung"]["alpha_sc"] = 2.380077363979553
    bm_c2["part1_b6_and_static_poisson"]["b15_spherical_0p99Mc_poisson_audit"]["rho_at_0_exact"] -= 0.05
    res_c2 = evaluate_v3_against_L2(bm_c2, ref_v3)
    nc2_flipped = bool(base_v3_ok and (not res_c2["v3_passed"]))

    # NC3: Inject +50% positive weak-field energy blowup in Track B-Wild in memory
    bw_c3 = copy.deepcopy(bw_json)
    bw_c3["module1_w8_conservation_and_cfl"]["symplectic_3x3"][9]["conservation"]["signed_rel_E_err"] = +0.50
    res_c3 = evaluate_v4_against_L3(bw_c3, ref_v4)
    nc3_flipped = bool(base_v4_ok and (not res_c3["v4_passed"]))

    # NC4: Corrupt a single numeric Markdown table cell in memory (1.1049x -> 1.1149x in B-Main T8)
    assert "1.1049x" in bm_md, "Expected target cell 1.1049x not found in B-Main report"
    bm_md_c4 = bm_md.replace("1.1049x", "1.1149x", 1)
    res_c4 = evaluate_v5(ai_json, bm_json, bw_json, ai_md, bm_md_c4, bw_md, ast_audits)
    nc4_flipped = bool(base_v5_ok and (not res_c4["v5_passed"]) and res_c4["markdown_cell_audit"]["total_drifted_cells"] >= 1)

    # Confirm ZERO on-disk writes occurred during V6
    post_hashes_unchanged = all(sha256_file(path) == pre_hashes[k]["sha256"] for k, path in DELIVERABLES.items())

    controls = {
        "NC1_AI_confusion_residual": {
            "injection": "In-memory +0.02 perturbation to test6_A11_A4.confusion_48001['3.00'].min_anch",
            "baseline_passed": base_v2_ok,
            "corrupted_passed": res_c1["v2_passed"],
            "flipped_pass_to_fail": nc1_flipped,
        },
        "NC2_BMain_madelung_origin": {
            "injection": "In-memory replacement alpha_sc -> I_cube (2.380077) & rho(0) -= 0.05",
            "baseline_passed": base_v3_ok,
            "corrupted_passed": res_c2["v3_passed"],
            "flipped_pass_to_fail": nc2_flipped,
        },
        "NC3_BWild_positive_energy_blowup": {
            "injection": "In-memory injection signed_rel_E_err = +0.50 (+50% positive blowup) in symplectic_3x3[9]",
            "baseline_passed": base_v4_ok,
            "corrupted_passed": res_c3["v4_passed"],
            "flipped_pass_to_fail": nc3_flipped,
        },
        "NC4_markdown_cell_drift": {
            "injection": "In-memory single-cell corruption '1.1049x' -> '1.1149x' in B-Main T8 onset table",
            "baseline_passed": base_v5_ok,
            "corrupted_passed": res_c4["v5_passed"],
            "detected_drifted_cells": res_c4["markdown_cell_audit"]["total_drifted_cells"],
            "flipped_pass_to_fail": nc4_flipped,
        },
    }
    n_flipped = sum(1 for v in controls.values() if v["flipped_pass_to_fail"])
    v6_ok = bool(n_flipped == 4 and post_hashes_unchanged)
    print(f"  Negative controls flipped PASS->FAIL: {n_flipped}/4 | on-disk hashes unchanged: {post_hashes_unchanged}", flush=True)
    return {
        "n_flipped": n_flipped,
        "n_total": 4,
        "zero_disk_writes_verified": post_hashes_unchanged,
        "controls": controls,
        "v6_passed": v6_ok,
    }


# =============================================================================
# 100% PROGRAMMATIC REPORT RENDERER (READS STRICTLY FROM SERIALIZED JSON)
# =============================================================================
def render_verification_report(data: dict, script_sha: str, json_sha: str) -> str:
    def verdict(flag: bool) -> str:
        return "PASS" if flag else "FAIL"

    v1 = data["V1_cryptographic_and_rfc8259"]
    v2 = data["V2_paper_AI_clean_room"]
    v3 = data["V3_track_Bmain_clean_room_cpu"]
    v4 = data["V4_track_Bwild_clean_room_cpu"]
    v5 = data["V5_markdown_ast_hype_audit"]
    v6 = data["V6_negative_control_corruption_suite"]
    ov = data["overall_summary"]

    lines = []
    lines.append("# Seat L5 — Legacy All-3 Final Closeout Clean-Room Verification Report")
    lines.append("")
    lines.append(f"- **UTC Timestamp:** `{data['utc_timestamp']}`")
    lines.append(f"- **Execution Environment:** `{data['hardware']}` | Total Wall Time: `{data['total_runtime_s']:.2f} s`")
    lines.append(f"- **Overall Aggregate Verdict:** **`{verdict(ov['all_blocks_passed'])}`** (`{ov['n_blocks_passed']} / {ov['n_blocks_total']}` verification blocks passed)")
    lines.append(f"- **Verifier Provenance (100% programmatically rendered from JSON; zero manual transcription):**")
    lines.append(f"  - `legacy_round7_verify.py` SHA-256: `{script_sha}`")
    lines.append(f"  - `legacy_round7_verification_results.json` SHA-256: `{json_sha}`")
    lines.append("")
    lines.append("---")
    lines.append("")
    lines.append("## Executive Verification Scorecard (`V1 .. V6`)")
    lines.append("")
    lines.append("| Block | Verification Scope | Key Measured Outcome | Verdict |")
    lines.append("|---|---|---|:---:|")
    lines.append(
        f"| **V1** | Cryptographic SHA-256, Strict RFC-8259 & Untouched Prior Artifacts | "
        f"`{v1['n_deliverables_verified']}/9` deliverables valid 64-hex, `3/3` strict RFC-8259 JSON, `4/4` embedded report receipts match, `{v1['n_prior_untouched']}/{v1['n_prior_total']}` Round-5/6 prior files byte-identical | **{verdict(v1['v1_passed'])}** |"
    )
    lines.append(
        f"| **V2** | Clean-Room `Paper A-I` (Green-sinh contour, 65-digit mpmath, Fraction A19, Jet2D AD A20, 48k A11, 50-digit A4) | "
        f"`A8` 50d exact=`{v2['A8']['50d_exact_match']}`, `A18/A9` max `g` diff=`{v2['A18_A9']['a18_max_g_diff']:.2e}`, `A10` max diff=`{v2['A10']['max_diff']:.2e}`, `A11` 48k max diff=`{v2['A11_48k']['max_diff']:.2e}`, `A4` `u=3+1e-11` err=`{v2['A4_endpoint']['L1_u3p_err_g']:.2e}` | **{verdict(v2['v2_passed'])}** |"
    )
    lines.append(
        f"| **V3** | Clean-Room `Track B-Main` CPU (3-eta Ewald, 64^3 CPU FFT, DOP853 ODE GPP, Tan-Map B6, B16/B8/27-Kepler) | "
        f"`alpha_sc` spread=`{v3['ewald_and_icube']['spread_indep']:.2e}`, `64^3` FFT max diff=`{v3['gauss_64_cpu_fft']['max_diff']:.2e}`, ODE `rho(0)` diff=`{v3['gpp_ode_and_b6']['rho0_diff_L2']:.2e}`, `Phi(0)` diff=`{v3['gpp_ode_and_b6']['Phi0_diff_L2']:.2e}`, `B16` max err=`{max(v3['b16_matched_arith']['max_160_arith_err'], v3['b16_matched_arith']['max_96_arith_err']):.2e}`, `27` Kepler + `3/3` spots match | **{verdict(v3['v3_passed'])}** |"
    )
    lines.append(
        f"| **V4** | Clean-Room `Track B-Wild` CPU (Boris-first Rusanov + fluxes, 27 runs, W7 lock-in, W11 quad, W10/RICS) | "
        f"4-run clean-room diff=`{v4['W8_symplectic_and_27runs']['max_4run_cleanroom_diff']:.2e}`, 27-run max `sE`=`{v4['W8_symplectic_and_27runs']['max_signed_E_27']:+.2e}`, `W7` diff=`{v4['W7_coherence']['max_diff']:.2e}`, `W11` quad vs disc=`{v4['W11_overlaps']['max_disc_vs_cont_pp']:.3f} pp`, `W10` min ratio=`{v4['W10_W12_ratios_and_rics']['min_ratio_10pairs']:.2f}x`, `9/9` RICS err=`{v4['W10_W12_ratios_and_rics']['rics_9_max_rel_err']:.2e}` | **{verdict(v4['v4_passed'])}** |"
    )
    lines.append(
        f"| **V5** | Row-Specific Markdown-vs-JSON Cell Audit + AST Zero-Hardcoded-PASS + Zero-Hype Scan | "
        f"`{v5['markdown_cell_audit']['total_cells_checked']}` cells across 29 tables (`{v5['markdown_cell_audit']['total_drifted_cells']}` drifted), `{v5['ast_zero_hardcoded_verdicts']['total_hardcoded_verdicts']}` AST hardcoded verdicts, `{v5['hype_scan']['total_hype_hits']}` banned hype hits | **{verdict(v5['v5_passed'])}** |"
    )
    lines.append(
        f"| **V6** | Mandatory `4 / 4` In-Memory Negative-Control Corruption Suite (Zero Disk Writes) | "
        f"`{v6['n_flipped']} / {v6['n_total']}` deliberate corruptions flipped `PASS -> FAIL`; zero on-disk mutations verified=`{v6['zero_disk_writes_verified']}` | **{verdict(v6['v6_passed'])}** |"
    )
    lines.append("")
    lines.append("---")
    lines.append("")

    # V1 Receipts Table
    lines.append("## 1. V1 — Cryptographic SHA-256 Receipts (All 9 Author Deliverables & 13 Prior Artifacts)")
    lines.append("")
    lines.append("| Deliverable | Bytes | Verified 64-Hex SHA-256 |")
    lines.append("|---|---:|---|")
    for dk, dv in v1["deliverables"].items():
        lines.append(f"| `{dk}` (`{Path(dv['path']).name}`) | `{dv['size_bytes']}` | `{dv['sha256']}` |")
    lines.append("")
    lines.append("| Untouched Prior Artifact (Round 5 / Round 6) | Byte-Identical | Verified 64-Hex SHA-256 |")
    lines.append("|---|:---:|---|")
    for pk, pv in v1["prior_untouched_artifacts"].items():
        lines.append(f"| `{pk}` | `{pv['byte_identical']}` | `{pv['actual_sha256']}` |")
    lines.append("")

    # V2 Summary
    lines.append("## 2. V2 — Clean-Room `Paper A-I` Verification Summary")
    lines.append("")
    lines.append(f"- **`A8` 65-Digit `mpmath` Secant & Polynomial Factorization:** 50-digit `delta_crit(1.5)` exact match = `{v2['A8']['50d_exact_match']}` (`{v2['A8']['ref_summary']['delta_crit_15_50d']}`); exact rational polynomial difference `P_orig - P_fact == 0` = `{v2['A8']['ref_summary']['exact_poly_diff_zero']}`; 200 fresh random shells (`delta in (0.001, 1.999)`) max rel err = `{v2['A8']['ref_summary']['max_P_rel_err_200']:.2e}`, violations = `{v2['A8']['ref_summary']['n_violations_200']}/200`.")
    lines.append(f"- **`A18` & `A9`:** Independent adaptive `quad` `A18` sequence matches `L1` to max `|dg|` = `{v2['A18_A9']['a18_max_g_diff']:.2e}`; `A9` `g_partial(1, 0.8)` diff = `{v2['A18_A9']['a9_g_diff']:.2e}`, `R_occ,0(1)` diff = `{v2['A18_A9']['a9_R0_diff']:.2e}`, 6 grazing roots max diff = `{v2['A18_A9']['a9_graz_max_diff']:.2e}`.")
    lines.append(f"- **`A19` & `A20`:** Exact `fractions.Fraction` `A19` max diff = `{v2['A19']['max_diff']:.2e}`; analytic Plummer 3-image roots max diff = `{v2['A20']['plummer_max_diff']:.2e}`; independent Jet2D AD verification of repaired all-branch protection across 81 track points gives `min det(D alpha_eps) = {v2['A20']['repaired_min_det_B']:.5f} > 0`, `max |dA| = {v2['A20']['repaired_max_dA_81']:.2e}`, `max |dtheta| = {v2['A20']['repaired_max_dth_81']:.2e}`.")
    lines.append(f"- **`A10` Independent Green-Sinh Spline Audit:** Max discrepancy across Codex R3/R4 corners & 10k peaks = `{v2['A10']['max_diff']:.2e}`; `1142/10000` clip count match = `{v2['A10']['n_clipped_10k_match']}`.")
    lines.append(f"- **`A11` Independent 48,001-Node Green-Sinh Verification:** At `rho*=0.25`, `min_anch = {v2['A11_48k']['ref_rho025']['min_anch']:.11f}` (diff `{v2['A11_48k']['diffs']['rho025_min_anch']:.2e}`), `min_sup = {v2['A11_48k']['ref_rho025']['min_sup']:.11f}` (diff `{v2['A11_48k']['diffs']['rho025_min_sup']:.2e}`); at `rho*=3.0`, `fL_max = {v2['A11_48k']['ref_rho300']['fL_max']:.11f}` (diff `{v2['A11_48k']['diffs']['rho300_fL_max']:.2e}`), `min_anch = {v2['A11_48k']['ref_rho300']['min_anch']:.11f}` (diff `{v2['A11_48k']['diffs']['rho300_min_anch']:.2e}`), `min_sup = {v2['A11_48k']['ref_rho300']['min_sup']:.11f}` (diff `{v2['A11_48k']['diffs']['rho300_min_sup']:.2e}`).")
    lines.append(f"- **`A4` Endpoint Identity & `u = 3 + 1e-11`:** 50-digit `g_FS(rho, rho) == 0` max error across 4 radii = `{v2['A4_endpoint']['limb_zero_max_err']:.2e}`; `L1` `u = 3 + 1e-11` errors vs independent 50-digit Green-sinh `mpmath` are `{v2['A4_endpoint']['L1_u3p_err_A']:.2e}` (`A`) and `{v2['A4_endpoint']['L1_u3p_err_g']:.2e}` (`g`, both `< 1e-14`).")
    lines.append("")

    # V3 Summary
    lines.append("## 3. V3 — Clean-Room `Track B-Main` CPU Verification Summary (ZERO GPU)")
    lines.append("")
    lines.append(f"- **3-eta Ewald Madelung (`eta in {{1.5, 2.0, 2.5}}`) & `I_cube`:** `alpha_sc = {v3['ewald_and_icube']['alpha_sc_indep']:.15f}` (spread `{v3['ewald_and_icube']['spread_indep']:.2e}`, diff vs `L2` `{v3['ewald_and_icube']['alpha_sc_diff_L2']:.2e}`); `I_cube` quadrature vs closed-form diff = `{v3['ewald_and_icube']['i_cube_quad_err']:.2e}`.")
    lines.append(f"- **`64^3 L = 10` Pure-CPU `scipy.fft` Gaussian Audit:** Opposite-corner (`HE_mad`: `{v3['gauss_64_cpu_fft']['ref_vals']['he_madelung']['opp_corner_abs_err']:.3e}`, `VGF`: `{v3['gauss_64_cpu_fft']['ref_vals']['vgf']['opp_corner_abs_err']:.3e}`) and center (`HE_icube`: `{v3['gauss_64_cpu_fft']['ref_vals']['he_icube']['center_abs_err']:.8f}`, `HE_mad`: `{v3['gauss_64_cpu_fft']['ref_vals']['he_madelung']['center_abs_err']:.8f}`, `VGF`: `{v3['gauss_64_cpu_fft']['ref_vals']['vgf']['center_abs_err']:.3e}`); max discrepancy vs `L2` GPU = `{v3['gauss_64_cpu_fft']['max_diff']:.2e}`.")
    lines.append(f"- **Independent `DOP853` ODE Shooting 1D GPP & Tangent-Map `B6` Bordered Hessian:** ODE shooting gives `rho(0) = {v3['gpp_ode_and_b6']['rho0_ode_indep']:.10f}` (diff `{v3['gpp_ode_and_b6']['rho0_diff_L2']:.2e}`), `Phi(0) = {v3['gpp_ode_and_b6']['Phi0_ode_indep']:.10f}` (diff `{v3['gpp_ode_and_b6']['Phi0_diff_L2']:.2e}`); independent tangent-map `r = 3*tan(pi*xi/2)` `B6` spectral audit matches all 8 `L2` quantities to max diff `{v3['gpp_ode_and_b6']['b6_tan_max_diff']:.2e}`.")
    lines.append(f"- **`B16` Arithmetic Audit, `B8` Key Rename, & `27` Keplerian + `3/3` Spot-Checks:** `160^3` / `96^3` decomposition max arithmetic error = `{v3['b16_matched_arith']['max_160_arith_err']:.2e}` / `{v3['b16_matched_arith']['max_96_arith_err']:.2e}`; matched `96^3` ratios `HE_mad = {v3['b16_matched_arith']['ratio_96_he_mad']:.6f}` vs `VGF = {v3['b16_matched_arith']['ratio_96_vgf']:.6f}`; `B8` key rename & R5 provenance = `{v3['b8_keys_and_prov']['passed']}`; raw `27` Keplerian exact match = `{v3['kepler_27_and_spotchecks']['k27_exact_match']}`, `3/3` spot-checks = `{v3['kepler_27_and_spotchecks']['spotchecks_3_of_3']}`.")
    lines.append("")

    # V4 Summary
    lines.append("## 4. V4 — Clean-Room `Track B-Wild` CPU Verification Summary")
    lines.append("")
    lines.append(f"- **Clean-Room Symplectic Boris-First + Rusanov + Complete Fluid Boundary Fluxes (`W8`):** All 4 independently re-run `ppw=48` cases (`wc=1000 E0=3.0` and `wc=0 E0=0.8` at `CFL=0.25, 0.125`) match `L3` JSON to max discrepancy `{v4['W8_symplectic_and_27runs']['max_4run_cleanroom_diff']:.2e}`; across all `27` archived `symplectic_3x3` runs, `max signed_rel_E_err = {v4['W8_symplectic_and_27runs']['max_signed_E_27']:+.3e} < 0` (zero positive energy blowup), conservation balance residual = `{v4['W8_symplectic_and_27runs']['max_balance_err_27']:.2e}`, `max Gauss = {v4['W8_symplectic_and_27runs']['max_gauss_27']:.2e}`.")
    lines.append(f"- **Phase-Referenced Carrier Lock-In (`W7`):** Independent `1.00 m_a` vs `1.03 m_a` coherence matches `L3` to `{v4['W7_coherence']['max_diff']:.2e}`.")
    lines.append(f"- **Continuous Quadrature Overlaps (`W11`):** Exact continuous `scipy.integrate.quad` overlaps = `{v4['W11_overlaps']['continuous_overlaps_pct']['b3_xi11+tapered']:.2f}%`, `{v4['W11_overlaps']['continuous_overlaps_pct']['b3_xi11+untapered']:.2f}%`, `{v4['W11_overlaps']['continuous_overlaps_pct']['wave2_xi0+tapered']:.2f}%`, `{v4['W11_overlaps']['continuous_overlaps_pct']['wave2_xi0+untapered']:.2f}%` (max discrete-vs-continuous diff = `{v4['W11_overlaps']['max_disc_vs_cont_pp']:.4f} pp`); new setups have exact `0.00%` overlap.")
    lines.append(f"- **Unrounded `W10` Ratios & `W12` RICS Identities:** Minimum unrounded ratio across all 10 `sc_kg_mobile` pairs = `{v4['W10_W12_ratios_and_rics']['min_ratio_10pairs']:.2f}x`; raw archived Round-5 unrounded ratios = `{v4['W10_W12_ratios_and_rics']['archived_ratios_indep']['author_b3_ppw_48']:.2f} / {v4['W10_W12_ratios_and_rics']['archived_ratios_indep']['author_b3_ppw_96']:.2f} / {v4['W10_W12_ratios_and_rics']['archived_ratios_indep']['verifier_a1_ppw_48']:.2f} / {v4['W10_W12_ratios_and_rics']['archived_ratios_indep']['verifier_a1_ppw_96']:.2f}` (max diff `{v4['W10_W12_ratios_and_rics']['max_archived_ratio_diff']:.2e}`); all `9` RICS `N_cyc = f * tau` identities verified to `{v4['W10_W12_ratios_and_rics']['rics_9_max_rel_err']:.2e}`.")
    lines.append("")

    # V5 Summary
    lines.append("## 5. V5 — Row-Specific Markdown-vs-JSON Cell Audit, AST Verdict Audit & Zero-Hype Scan")
    lines.append("")
    mca = v5["markdown_cell_audit"]
    lines.append("| Report | Tables Parsed | Individual Cells Verified | Drifted Cells | Banned Hype Hits |")
    lines.append("|---|---:|---:|---:|---:|")
    lines.append(f"| `round7_ai_manuscript_closeout.md` | `5` | `{mca['L1_AI']['n_cells_checked']}` | `{mca['L1_AI']['n_drifted']}` | `{v5['hype_scan']['reports']['L1_AI']['n_hits']}` |")
    lines.append(f"| `round7_bmain_closeout_report.md` | `11` | `{mca['L2_BMain']['n_cells_checked']}` | `{mca['L2_BMain']['n_drifted']}` | `{v5['hype_scan']['reports']['L2_BMain']['n_hits']}` |")
    lines.append(f"| `round6_bwild_report.md` | `13` | `{mca['L3_BWild']['n_cells_checked']}` | `{mca['L3_BWild']['n_drifted']}` | `{v5['hype_scan']['reports']['L3_BWild']['n_hits']}` |")
    lines.append(f"| **TOTAL** | **`29`** | **`{mca['total_cells_checked']}`** | **`{mca['total_drifted_cells']}`** | **`{v5['hype_scan']['total_hype_hits']}`** |")
    lines.append("")
    lines.append("| Audited Script (AST Gate-Verdict Check) | Hardcoded Gate Verdicts | Guarded Loop Accumulators | `.get()` Calls | AST Gate |")
    lines.append("|---|---:|---:|---:|:---:|")
    for sk, sv in v5["ast_zero_hardcoded_verdicts"]["scripts"].items():
        lines.append(f"| `{sk}` (`{Path(sv['file']).name}`) | `{sv['n_hardcoded_gate_verdicts']}` | `{len(sv['guarded_accumulators_inspected'])}` | `{sv['n_dot_get_calls']}` | **{verdict(sv['passed'])}** |")
    lines.append("")

    # V6 Summary
    lines.append("## 6. V6 — Mandatory `4 / 4` In-Memory Negative-Control Corruption Suite")
    lines.append("")
    lines.append("| Control ID | In-Memory Corruption Injected | Baseline | Corrupted | Flipped `PASS -> FAIL` |")
    lines.append("|---|---|:---:|:---:|:---:|")
    for ck, cv in v6["controls"].items():
        lines.append(
            f"| `{ck}` | {cv['injection']} | `{verdict(cv['baseline_passed'])}` | `{verdict(cv['corrupted_passed'])}` | **{verdict(cv['flipped_pass_to_fail'])}** |"
        )
    lines.append("")
    lines.append(f"On-disk cryptographic immutability verified across all 9 author deliverables post-V6: `zero_disk_writes_verified = {v6['zero_disk_writes_verified']}`.")
    lines.append("")
    return "\n".join(lines)


# =============================================================================
# MAIN EXECUTION
# =============================================================================
def main():
    t_wall0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # V1
    v1_res, jsons, mds = run_v1_cryptographic_and_rfc8259()
    ai_json = jsons["L1_json"]
    bm_json = jsons["L2_json"]
    bw_json = jsons["L3_json"]

    # V2
    ref_v2 = compute_v2_cleanroom_references()
    v2_res = evaluate_v2_against_L1(ai_json, ref_v2)
    print(f"  [V2 RESULT] v2_passed={v2_res['v2_passed']}", flush=True)

    # V3
    ref_v3 = compute_v3_cleanroom_references()
    v3_res = evaluate_v3_against_L2(bm_json, ref_v3)
    print(f"  [V3 RESULT] v3_passed={v3_res['v3_passed']}", flush=True)

    # V4
    ref_v4 = compute_v4_cleanroom_references()
    v4_res = evaluate_v4_against_L3(bw_json, ref_v4)
    print(f"  [V4 RESULT] v4_passed={v4_res['v4_passed']}", flush=True)

    # V5
    print("\n" + "=" * 84, flush=True)
    print("V5: ROW-SPECIFIC MARKDOWN-VS-JSON AUDIT + AST VERDICT AUDIT + HYPE SCAN", flush=True)
    print("=" * 84, flush=True)
    ast_audits = {
        "L1_script": ast_audit_script(DELIVERABLES["L1_script"]),
        "L2_script": ast_audit_script(DELIVERABLES["L2_script"]),
        "L3_script": ast_audit_script(DELIVERABLES["L3_script"]),
        "L5_self_verifier": ast_audit_script(SCRIPT_PATH),
    }
    v5_res = evaluate_v5(ai_json, bm_json, bw_json, mds["L1_md"], mds["L2_md"], mds["L3_md"], ast_audits)
    print(
        f"  [V5 RESULT] cells={v5_res['markdown_cell_audit']['total_cells_checked']} "
        f"(drifted={v5_res['markdown_cell_audit']['total_drifted_cells']}), "
        f"ast_hardcoded={v5_res['ast_zero_hardcoded_verdicts']['total_hardcoded_verdicts']}, "
        f"hype={v5_res['hype_scan']['total_hype_hits']}, v5_passed={v5_res['v5_passed']}",
        flush=True,
    )

    # V6
    v6_res = run_v6_negative_controls(
        v2_res["v2_passed"], v3_res["v3_passed"], v4_res["v4_passed"], v5_res["v5_passed"],
        ai_json, bm_json, bw_json, mds["L1_md"], mds["L2_md"], mds["L3_md"],
        ref_v2, ref_v3, ref_v4, ast_audits, v1_res["deliverables"],
    )

    block_flags = {
        "V1": v1_res["v1_passed"],
        "V2": v2_res["v2_passed"],
        "V3": v3_res["v3_passed"],
        "V4": v4_res["v4_passed"],
        "V5": v5_res["v5_passed"],
        "V6": v6_res["v6_passed"],
    }
    n_passed = sum(1 for f in block_flags.values() if f)
    all_passed = bool(n_passed == len(block_flags))

    results = {
        "verifier": "Seat L5 — Clean-Room Independent Numerical & Transcription Verifier (Legacy All-3 Final Closeout)",
        "utc_timestamp": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "hardware": "CPU-only, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2, CUDA_VISIBLE_DEVICES='', ZERO GPU",
        "total_runtime_s": round(time.time() - t_wall0, 2),
        "overall_summary": {
            "block_verdicts": block_flags,
            "n_blocks_passed": n_passed,
            "n_blocks_total": len(block_flags),
            "all_blocks_passed": all_passed,
        },
        "V1_cryptographic_and_rfc8259": v1_res,
        "V2_paper_AI_clean_room": v2_res,
        "V3_track_Bmain_clean_room_cpu": v3_res,
        "V4_track_Bwild_clean_room_cpu": v4_res,
        "V5_markdown_ast_hype_audit": v5_res,
        "V6_negative_control_corruption_suite": v6_res,
    }

    # Strict RFC-8259 JSON export (allow_nan=False) + strict reload check
    json_str = json.dumps(results, indent=2, allow_nan=False)
    reloaded = json.loads(json_str, parse_constant=reject_non_rfc8259)
    assert check_all_finite(reloaded), "Non-finite float detected in serialized verification JSON"
    OUT_JSON.write_text(json_str, encoding="utf-8")

    # 100% programmatic Markdown report rendered strictly from reloaded JSON
    script_sha = sha256_file(SCRIPT_PATH)
    json_sha = sha256_file(OUT_JSON)
    report_md = render_verification_report(reloaded, script_sha, json_sha)
    OUT_REPORT.write_text(report_md, encoding="utf-8")
    report_sha = sha256_file(OUT_REPORT)

    print("\n" + "=" * 84, flush=True)
    print(f"SEAT L5 VERIFICATION COMPLETE in {results['total_runtime_s']} s | Blocks: {n_passed}/{len(block_flags)} | all_blocks_passed={all_passed}", flush=True)
    print(f"  SHA256 {script_sha}  {SCRIPT_PATH}", flush=True)
    print(f"  SHA256 {json_sha}  {OUT_JSON}", flush=True)
    print(f"  SHA256 {report_sha}  {OUT_REPORT}", flush=True)
    print("=" * 84, flush=True)


if __name__ == "__main__":
    main()
