#!/usr/bin/env python3
"""Seat L6 — Independent Scientific Value, Prior-Art & Strict Binary Final Reviewer.

Audits the Legacy All-3 Final Closeout (Paper A-I Round 7, Track B-Main Round 7,
Track B-Wild Round 6) plus their unified Codex submission dossier and manifest
BEFORE submission to Codex (gpt-6.3-astra max) Final Re-Audit.

Strict engineering invariants:
  - CPU-only (OMP/MKL/OPENBLAS/NUMEXPR = 2, CUDA_VISIBLE_DEVICES = ''), ZERO GPU.
  - Strictly additive writes ONLY inside synthesis/legacy_round7_reviewer/.
  - AST-verified 0 .get() silent fallbacks and 0 hardcoded True/PASS/GO gate booleans.
  - Strict RFC-8259 JSON parsing and dumping (allow_nan=False, finite check).
  - 3 / 3 in-memory negative-control corruption self-tests flipping PASS/GO -> FAIL/PIVOT
    with cryptographically verified zero disk writes.
  - legacy_round7_final_audit.md rendered 100% programmatically from the strict JSON archive.
"""

from __future__ import annotations

import os

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"
os.environ["CUDA_VISIBLE_DEVICES"] = ""

import ast
import copy
import datetime as _dt
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import re
import time
from typing import Any

import numpy as np
from scipy import integrate
from scipy.special import ellipe, ellipk, erfc

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics")
OUT_DIR = ROOT / "synthesis" / "legacy_round7_reviewer"
OUT_JSON = OUT_DIR / "legacy_round7_final_audit.json"
OUT_MD = OUT_DIR / "legacy_round7_final_audit.md"

EXPECTED_DOSSIER_SHA256 = "a825469da4136f4af718dfe91901131ed5b35ddc9916f37ee610dd2e69554f85"
EXPECTED_DOSSIER_BYTES = 16338
EXPECTED_MANIFEST_SHA256 = "94eb0eedc51056235782e750e504e91927e11271a31c6241079240062fc6a445"
EXPECTED_MANIFEST_BYTES = 4384

BANNED_HYPE_TERMS = [
    "world-first",
    "breakthrough",
    "revolutionary",
    "checkmate",
    "bulletproof",
    "referee-proof",
    "irrefutable",
    "paradigm-shifting",
    "conclusively proves",
    "conclusively disproves",
    "solves the mystery",
    "100% certain",
    "permanently closed",
    "nobel",
]

GATE_KEY_PATTERNS = (
    "pass",
    "verdict",
    "ok",
    "survived",
    "closed",
    "valid",
    "match",
    "verified",
    "gate",
    "flip",
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _reject_non_rfc8259(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 constant rejected: {token!r}")


def _check_all_finite(obj: Any, loc: str = "$") -> tuple[bool, str]:
    if isinstance(obj, bool) or obj is None or isinstance(obj, str):
        return (True, "")
    if isinstance(obj, int):
        return (True, "")
    if isinstance(obj, float):
        if not math.isfinite(obj):
            return (False, f"Non-finite float at {loc}: {obj!r}")
        return (True, "")
    if isinstance(obj, list):
        for idx, item in enumerate(obj):
            ok, msg = _check_all_finite(item, f"{loc}[{idx}]")
            if not ok:
                return (False, msg)
        return (True, "")
    if isinstance(obj, dict):
        for k, v in obj.items():
            ok, msg = _check_all_finite(v, f"{loc}.{k}")
            if not ok:
                return (False, msg)
        return (True, "")
    return (False, f"Unexpected JSON type at {loc}: {type(obj).__name__}")


def load_strict_json(path: Path) -> tuple[Any, bool, str]:
    raw = path.read_text(encoding="utf-8")
    data = json.loads(raw, parse_constant=_reject_non_rfc8259)
    ok, err = _check_all_finite(data)
    return (data, ok, err)


def _is_gate_name(name: str) -> bool:
    low = name.lower()
    return any(p in low for p in GATE_KEY_PATTERNS)


def _is_bare_hardcoded_pass_const(node: ast.AST) -> bool:
    if isinstance(node, ast.Constant):
        if node.value is True:
            return True
        if isinstance(node.value, str) and node.value.upper() in ("PASS", "GO", "SURVIVED", "CLOSED"):
            return True
    return False


def audit_python_ast(path: Path) -> dict[str, Any]:
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(path))
    lines = src.splitlines()

    dot_get_calls: list[dict[str, Any]] = []
    silent_gate_get_calls: list[dict[str, Any]] = []
    hardcoded_verdicts: list[dict[str, Any]] = []

    # Collect guarded latches (initialized False, set True only inside an If) and loop accumulators
    initialized_false: set[str] = set()
    loop_reassigned: set[str] = set()
    if_guarded_true_lines: set[tuple[str, int]] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and isinstance(node.value, ast.Constant) and node.value.value is False:
            for tgt in node.targets:
                if isinstance(tgt, ast.Name):
                    initialized_false.add(tgt.id)
        if isinstance(node, ast.If):
            for sub in ast.walk(node):
                if isinstance(sub, ast.Assign) and isinstance(sub.value, ast.Constant) and sub.value.value is True:
                    for tgt in sub.targets:
                        if isinstance(tgt, ast.Name):
                            if_guarded_true_lines.add((tgt.id, sub.lineno))
        if isinstance(node, (ast.For, ast.While)):
            for sub in ast.walk(node):
                if isinstance(sub, ast.Assign):
                    for tgt in sub.targets:
                        if isinstance(tgt, ast.Name) and not _is_bare_hardcoded_pass_const(sub.value):
                            loop_reassigned.add(tgt.id)
                elif isinstance(sub, ast.AugAssign) and isinstance(sub.target, ast.Name):
                    loop_reassigned.add(sub.target.id)

    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr == "get":
            line_txt = lines[node.lineno - 1].strip()
            rec = {"line": node.lineno, "code": line_txt}
            dot_get_calls.append(rec)
            # Check if default argument is hardcoded True/PASS/GO or key looks like a gate
            is_gate_fallback = False
            if len(node.args) >= 2 and _is_bare_hardcoded_pass_const(node.args[1]):
                is_gate_fallback = True
            for kw in node.keywords:
                if kw.arg == "default" and _is_bare_hardcoded_pass_const(kw.value):
                    is_gate_fallback = True
            if len(node.args) >= 1 and isinstance(node.args[0], ast.Constant) and isinstance(node.args[0].value, str):
                if _is_gate_name(node.args[0].value):
                    is_gate_fallback = True
            if is_gate_fallback:
                silent_gate_get_calls.append(rec)

        if isinstance(node, ast.Assign) and _is_bare_hardcoded_pass_const(node.value):
            for tgt in node.targets:
                if isinstance(tgt, ast.Name) and _is_gate_name(tgt.id):
                    is_guarded_latch = (tgt.id in initialized_false and (tgt.id, node.lineno) in if_guarded_true_lines)
                    if tgt.id not in loop_reassigned and not is_guarded_latch:
                        hardcoded_verdicts.append(
                            {"line": node.lineno, "target": tgt.id, "code": lines[node.lineno - 1].strip()}
                        )

        if isinstance(node, ast.AnnAssign) and node.value is not None and _is_bare_hardcoded_pass_const(node.value):
            if isinstance(node.target, ast.Name) and _is_gate_name(node.target.id):
                if node.target.id not in loop_reassigned:
                    hardcoded_verdicts.append(
                        {"line": node.lineno, "target": node.target.id, "code": lines[node.lineno - 1].strip()}
                    )

        if isinstance(node, ast.Dict):
            for k_node, v_node in zip(node.keys, node.values):
                if isinstance(k_node, ast.Constant) and isinstance(k_node.value, str):
                    if _is_gate_name(k_node.value) and _is_bare_hardcoded_pass_const(v_node):
                        hardcoded_verdicts.append(
                            {"line": v_node.lineno, "target": f"dict[{k_node.value!r}]", "code": lines[v_node.lineno - 1].strip()}
                        )

    return {
        "relpath": str(path.relative_to(ROOT)).replace("\\", "/"),
        "n_dot_get_total": len(dot_get_calls),
        "n_silent_gate_get_fallbacks": len(silent_gate_get_calls),
        "dot_get_details": dot_get_calls,
        "silent_gate_get_details": silent_gate_get_calls,
        "n_hardcoded_gate_verdicts": len(hardcoded_verdicts),
        "hardcoded_verdict_details": hardcoded_verdicts,
        "ast_clean_gate": (len(silent_gate_get_calls) == 0 and len(hardcoded_verdicts) == 0),
    }


def scan_hype(text: str) -> list[str]:
    low = text.lower()
    return [term for term in BANNED_HYPE_TERMS if term in low]


def compute_independent_static_spotchecks() -> dict[str, Any]:
    """Fast, pure-CPU clean-room mathematical spot-checks independent of L1-L5 code."""
    # 1. Paper A-I: Exact A18 r^(-gamma) positive-polarity proof & numerical verification
    gl_x, gl_w = np.polynomial.legendre.leggauss(32)
    gl_t = 0.25 * math.pi * (gl_x + 1.0)
    gl_wt = 0.25 * math.pi * gl_w
    cos2_t = np.cos(gl_t) ** 2
    sin2_t = np.sin(gl_t) ** 2

    def ka_small(s: float) -> float:
        if s < 1.0:
            return float((2.0 / math.pi) * ellipk(s * s))
        return float((2.0 / (math.pi * s)) * ellipk(1.0 / (s * s)))

    def kx_small(s: float) -> float:
        if s < 1.0:
            return float((2.0 / math.pi) * ellipe(s * s))
        m = 1.0 / (s * s)
        return float((2.0 / (math.pi * s)) * np.sum(gl_wt * cos2_t / np.sqrt(1.0 - m * sin2_t)))

    gam = 1.75
    f1, _ = integrate.quad(lambda s: (s ** (1.0 - gam)) * ka_small(s), 0.0, 1.0, epsrel=1e-11)
    f2, _ = integrate.quad(lambda s: (s ** (1.0 - gam)) * ka_small(s), 1.0, np.inf, epsrel=1e-11)
    x1, _ = integrate.quad(lambda s: (s ** (1.0 - gam)) * kx_small(s), 0.0, 1.0, epsrel=1e-11)
    x2, _ = integrate.quad(lambda s: (s ** (1.0 - gam)) * kx_small(s), 1.0, np.inf, epsrel=1e-11)
    g_r175_num = 1.5 * (x1 + x2) / (f1 + f2) - 1.0
    g_r175_exact = (2.0 * gam - 3.0) / (2.0 * (3.0 - gam))  # +0.200000 exactly via 2D Laplacian
    l1_rdr_integral = 1.0 / (2.0 - gam)  # 4.0 < inf -> in L^1(r dr)
    excluded_by_h2_linf = gam > 0.0
    excluded_by_lp_gt1 = gam >= 1.0  # int r^(-gam * p) dr diverges for all p >= 1

    # 2. Paper A-I: A8 global factorization P(q) = (o-q)^2(2q^2+4oq+3o^2) + 2 q i^3 on 100 shells
    rng = np.random.default_rng(20261231)
    max_p_rel_err = 0.0
    min_p_over_o4 = 1e99
    for _ in range(100):
        xi = float(rng.uniform(0.3, 4.0))
        delta = float(rng.uniform(0.002, 1.995))
        r_in = xi * (1.0 - 0.5 * delta)
        r_out = xi * (1.0 + 0.5 * delta)
        cap_d = r_out**3 - r_in**3
        s_max = math.sqrt(r_out**2 - r_in**2)
        for frac in (0.05, 0.35, 0.70, 0.98):
            q = frac * s_max
            p_orig = 3.0 * r_out**2 * (r_out**2 - q**2) - 2.0 * q * (cap_d - q**3)
            p_fact = ((r_out - q) ** 2) * (2.0 * q**2 + 4.0 * r_out * q + 3.0 * r_out**2) + 2.0 * q * (r_in**3)
            rel_err = abs(p_orig - p_fact) / (r_out**4)
            if rel_err > max_p_rel_err:
                max_p_rel_err = rel_err
            ratio_o4 = p_fact / (r_out**4)
            if ratio_o4 < min_p_over_o4:
                min_p_over_o4 = ratio_o4

    # 3. Paper A-I: A7 m(x) = 1 - exp(-x) & A19 exact rational check at x = 2
    uprime_exp_1000 = 1.0 + (1.0 - 1001.0 * math.exp(-1000.0)) / (1000.0**2)
    a19_bkap = Fraction(1, 4)
    a19_u = Fraction(3, 2)
    a19_one_plus_g = Fraction(4, 3)
    a19_A = Fraction(16, 15)
    a19_N = a19_A - a19_one_plus_g * a19_one_plus_g  # -32/45
    a19_kap_can = Fraction(0, 1)
    a19_kap_rec = Fraction(1, 2) * (1 + (a19_one_plus_g - 1) / a19_one_plus_g - a19_one_plus_g / a19_A)

    # 4. Track B-Main: Closed-form I_cube and independent 3D Ewald alpha_sc at eta = 2.0
    i_cube_exact = 3.0 * math.log(2.0 + math.sqrt(3.0)) - 0.5 * math.pi
    eta = 2.0
    n_cut = 5
    real_sum = 0.0
    recip_sum = 0.0
    for nx in range(-n_cut, n_cut + 1):
        for ny in range(-n_cut, n_cut + 1):
            for nz in range(-n_cut, n_cut + 1):
                if nx == 0 and ny == 0 and nz == 0:
                    continue
                r2 = nx * nx + ny * ny + nz * nz
                r = math.sqrt(r2)
                real_sum += float(erfc(eta * r)) / r
                recip_sum += math.exp(-(math.pi**2) * r2 / (eta * eta)) / (math.pi * r2)
    alpha_sc_ewald = 2.0 * eta / math.sqrt(math.pi) + math.pi / (eta * eta) - real_sum - recip_sum

    # 5. Track B-Wild: Independent scratch W7 lock-in check (1.00 m_a vs 1.03 m_a, 140 cyc, spc=138)
    n_cyc = 140
    spc = 138
    n_pts = n_cyc * spc
    dt = (2.0 * math.pi) / spc
    tau = np.arange(n_pts, dtype=np.float64) * dt
    hann = 0.5 * (1.0 - np.cos(2.0 * math.pi * np.arange(n_pts, dtype=np.float64) / n_pts))
    w_sum = float(np.sum(hann))

    def scratch_lockin(omega_sig: float) -> dict[str, float]:
        ez = np.cos(omega_sig * tau)
        by = -np.cos(omega_sig * tau)
        # Signed Poynting spectrum (Hann-windowed, normalized so pure wave has S=0.5)
        w_rms = math.sqrt(float(np.mean(hann * hann)))
        ez_w = (ez * hann) / w_rms
        by_w = (by * hann) / w_rms
        f_ez = np.fft.rfft(ez_w)
        f_by = np.fft.rfft(by_w)
        s_spec = -np.real(f_ez * np.conj(f_by)) / (n_pts * n_pts)
        s_spec[1:-1] *= 2.0
        s_net = float(np.sum(s_spec))
        freqs = np.fft.rfftfreq(n_pts, d=dt / (2.0 * math.pi))
        narrow_mask = (freqs >= 0.95) & (freqs <= 1.05)
        frac_narrow = float(np.sum(s_spec[narrow_mask])) / s_net
        # Phase-referenced lock-in at exact omega = 1.00
        ref = np.exp(-1j * tau)
        c_ez = 2.0 * np.sum(hann * ez * ref) / w_sum
        c_by = 2.0 * np.sum(hann * by * ref) / w_sum
        s_locked = float(-0.5 * np.real(c_ez * np.conj(c_by)))
        e_pow = float(np.sum(hann * ez * ez) / w_sum)
        gamma2 = float((0.5 * (abs(c_ez) ** 2)) / e_pow)
        return {
            "frac_narrow": frac_narrow,
            "frac_locked_hann": s_locked / s_net,
            "gamma2_drive": gamma2,
        }

    w7_100 = scratch_lockin(1.00)
    w7_103 = scratch_lockin(1.03)

    return {
        "ai_a18_r175": {
            "gamma": gam,
            "L1_rdr_integral": l1_rdr_integral,
            "excluded_by_H2_Linf": excluded_by_h2_linf,
            "excluded_by_sharp_Lp_gt1": excluded_by_lp_gt1,
            "g0_numeric": g_r175_num,
            "g0_analytic_exact": g_r175_exact,
            "g0_abs_err": abs(g_r175_num - g_r175_exact),
            "spotcheck_ok": (
                excluded_by_h2_linf
                and excluded_by_lp_gt1
                and abs(g_r175_num - g_r175_exact) < 1e-9
                and g_r175_exact > 0.1999
            ),
        },
        "ai_a8_factorization_100shells": {
            "n_shells": 100,
            "max_rel_err": max_p_rel_err,
            "min_P_over_o4": min_p_over_o4,
            "spotcheck_ok": (max_p_rel_err < 1e-13 and min_p_over_o4 > 0.0),
        },
        "ai_a7_a19_exact": {
            "exp_uprime_1000": uprime_exp_1000,
            "a19_N_exact": float(a19_N),
            "a19_kap_rec_exact": float(a19_kap_rec),
            "spotcheck_ok": (
                abs(uprime_exp_1000 - 1.000001) < 1e-12
                and a19_N == Fraction(-32, 45)
                and a19_kap_rec == a19_kap_can
            ),
        },
        "bmain_ewald_icube": {
            "i_cube_exact": i_cube_exact,
            "alpha_sc_ewald_eta2": alpha_sc_ewald,
            "alpha_minus_icube": alpha_sc_ewald - i_cube_exact,
            "spotcheck_ok": (
                abs(alpha_sc_ewald - 2.83729747948062) < 1e-12
                and abs(i_cube_exact - 2.3800773639795536) < 1e-12
            ),
        },
        "bwild_w7_scratch_lockin": {
            "pure_1p00": w7_100,
            "detuned_1p03": w7_103,
            "separation_ratio": w7_100["gamma2_drive"] / max(w7_103["gamma2_drive"], 1e-30),
            "spotcheck_ok": (
                w7_100["gamma2_drive"] > 0.999999
                and w7_103["frac_narrow"] > 0.9999
                and w7_103["gamma2_drive"] < 1e-5
            ),
        },
    }


def _extract_table_rows(md_text: str, header_substr: str) -> list[list[str]]:
    lines = md_text.splitlines()
    for idx, line in enumerate(lines):
        if header_substr in line and line.strip().startswith("|"):
            rows: list[list[str]] = []
            j = idx + 2
            while j < len(lines) and lines[j].strip().startswith("|"):
                parts = [c.strip() for c in lines[j].strip().strip("|").split("|")]
                rows.append(parts)
                j += 1
            return rows
    return []


def _strip_md_code(s: str) -> str:
    return s.replace("`", "").replace("*", "").strip()


def evaluate_audit_bundle(bundle: dict[str, Any]) -> dict[str, Any]:
    """Pure in-memory evaluator for baseline AND negative-control corruption runs."""
    d1 = bundle["d1"]
    d2 = bundle["d2"]
    d3 = bundle["d3"]
    d4 = bundle["d4"]
    d5 = bundle["d5"]
    manifest = bundle["manifest"]
    dossier_md = bundle["dossier_md"]
    l1_md = bundle["l1_md"]
    l2_md = bundle["l2_md"]
    l3_md = bundle["l3_md"]
    sha_records = bundle["sha_records"]
    rfc_records = bundle["rfc_records"]
    ast_records = bundle["ast_records"]
    static_spots = bundle["static_spots"]

    # ------------------------------------------------------------------
    # BLOCK 1: 20/20 SHA-256 & Strict RFC-8259 Integrity
    # ------------------------------------------------------------------
    n_sha_ok = sum(1 for r in sha_records if r["sha_match"] and r["size_match"])
    n_rfc_ok = sum(1 for r in rfc_records if r["strict_rfc8259_finite"])
    block1_crypto_ok = (n_sha_ok == 20 and len(sha_records) == 20 and n_rfc_ok == len(rfc_records))

    # ------------------------------------------------------------------
    # BLOCK 2: Unified Dossier vs L1-L5 JSON Zero-Drift Audit
    # ------------------------------------------------------------------
    dossier_checks: dict[str, bool] = {}

    # 2a. Section 0 summary tokens
    v5_cells = d5["V5_markdown_ast_hype_audit"]["markdown_cell_audit"]
    v6_nc = d5["V6_negative_control_corruption_suite"]
    dossier_checks["sec0_ai_gate"] = (f"`all_checks_ok = {d1['all_checks_ok']}`" in dossier_md)
    dossier_checks["sec0_bmain_gate"] = (
        f"`all_ladder_ge_6dx = {d2['part3_160_ladder_sensitivity_controls']['all_5_ladder_fwhm_ge_6dx']}`" in dossier_md
    )
    dossier_checks["sec0_bwild_gate"] = (
        f"`{d3['verification_gates']['n_passed']}/{d3['verification_gates']['n_total']} gates`" in dossier_md
    )
    dossier_checks["sec0_L4_survived"] = (f"`all_three_survived = {d4['all_three_survived']}`" in dossier_md)
    dossier_checks["sec0_L5_blocks"] = (
        f"`{d5['overall_summary']['n_blocks_passed']}/{d5['overall_summary']['n_blocks_total']}`" in dossier_md
        and f"`{v5_cells['total_cells_checked']}`" in dossier_md
        and f"**`{v5_cells['total_drifted_cells']}` drifted cells**" in dossier_md
        and f"**`{v6_nc['n_flipped']}/{v6_nc['n_total']}`" in dossier_md
    )

    # 2b. Section 1 Paper A-I: parse all 8 rows of 48k confusion table & key prose numbers
    t1 = d1["test1_A8"]
    t4 = d1["test4_A9_A18"]
    t5 = d1["test5_A10"]
    t6 = d1["test6_A11_A4"]
    ai_rows = _extract_table_rows(dossier_md, "48k Anchored Min")
    ai_table_drifts = 0
    if len(ai_rows) != 8:
        ai_table_drifts += 1
    else:
        for row in ai_rows:
            rkey = _strip_md_code(row[0])
            if rkey not in t6["confusion_48001"]:
                ai_table_drifts += 1
                continue
            rec = t6["confusion_48001"][rkey]
            f_min_d = float(_strip_md_code(row[1]))
            f_max_d = float(_strip_md_code(row[2]))
            m_anch = re.findall(r"[0-9]+\.[0-9]+", row[3])
            m_sup = re.findall(r"[0-9]+\.[0-9]+", row[4])
            if len(m_anch) != 2 or len(m_sup) != 2:
                ai_table_drifts += 1
                continue
            if (
                abs(f_min_d - rec["fL_min_exact"]) > 5e-11
                or abs(f_max_d - rec["fL_max_exact_2pct"]) > 5e-11
                or abs(float(m_anch[0]) - rec["min_anch"]) > 5e-11
                or abs(float(m_anch[1]) - rec["fL_at_min_anch"]) > 5e-11
                or abs(float(m_sup[0]) - rec["min_sup"]) > 5e-11
                or abs(float(m_sup[1]) - rec["fL_at_min_sup"]) > 5e-11
            ):
                ai_table_drifts += 1
    dossier_checks["sec1_ai_48k_table_zero_drift"] = (ai_table_drifts == 0)
    dossier_checks["sec1_ai_key_numbers"] = (
        f"`D_I = {t4['a18_D_I']:.8f}`" in dossier_md
        and f"`{t4['a18_g_eq13_prediction']:.8f}`" in dossier_md
        and f"`delta_crit(1.5) = {t1['delta_crit_15_50d']}`" in dossier_md
        and f"`{t5['seeded_10k_clipped']['n_clipped_at_u12']}/{t5['seeded_10k_clipped']['n_total']}`" in dossier_md
        and f"`|dA| = {t5['seeded_10k_clipped']['max_err_A']:.7e}`" in dossier_md
        and f"`|dg| = {t5['seeded_10k_clipped']['max_err_g']:.7e}`" in dossier_md
    )

    # 2c. Section 2 Track B-Main: parse all 4 rows of 96^3 bracket table & B16 decomposition
    p1 = d2["part1_b6_and_static_poisson"]
    p2 = d2["part2_b13_ground_state_audit"]
    p3 = d2["part3_160_ladder_sensitivity_controls"]
    p4 = d2["part4_mathieu_and_matched_96_brackets"]
    p5 = d2["part5_hill_kepler_and_spotchecks"]
    bm_rows = _extract_table_rows(dossier_md, "Static Bracket (Mid)")
    bm_br = p4["matched_96_onset_brackets"]["brackets"]
    bm_order = ["he_madelung_conv", "vgf_conv", "he_icube_conv", "he_icube_leg_r6"]
    bm_table_drifts = 0
    if len(bm_rows) != 4:
        bm_table_drifts += 1
    else:
        for row, key in zip(bm_rows, bm_order):
            rec = bm_br[key]
            st_nums = [float(x) for x in re.findall(r"[0-9]+\.[0-9]+", row[1])]
            ac_nums = [float(x) for x in re.findall(r"[0-9]+\.[0-9]+", row[2])]
            rt_nums = [float(x) for x in re.findall(r"[0-9]+\.[0-9]+", row[3])]
            if len(st_nums) != 3 or len(ac_nums) != 3 or len(rt_nums) != 3:
                bm_table_drifts += 1
                continue
            if (
                abs(st_nums[0] - rec["static"]["bracket"][0]) > 1e-4
                or abs(st_nums[1] - rec["static"]["bracket"][1]) > 1e-4
                or abs(st_nums[2] - rec["static"]["mid"]) > 1e-5
                or abs(ac_nums[0] - rec["ac_6p0"]["bracket"][0]) > 1e-4
                or abs(ac_nums[1] - rec["ac_6p0"]["bracket"][1]) > 1e-4
                or abs(ac_nums[2] - rec["ac_6p0"]["mid"]) > 1e-5
                or abs(rt_nums[0] - rec["ratio_ac_over_static_mid"]) > 1e-4
            ):
                bm_table_drifts += 1
    dec_st = p4["matched_96_onset_brackets"]["decomposition"]["static"]
    dec_ac = p4["matched_96_onset_brackets"]["decomposition"]["ac_6p0"]
    b15_160 = [r for r in p1["b15_spherical_0p99Mc_poisson_audit"]["rows"] if r["N"] == 160][0]
    dossier_checks["sec2_bmain_96_table_zero_drift"] = (bm_table_drifts == 0)
    dossier_checks["sec2_bmain_key_numbers"] = (
        f"`alpha_sc = {p1['ewald_madelung']['alpha_sc']:.15f}`" in dossier_md
        and f"`{dec_st['legacy_3way_madelung_pct']:.2f}%` static / `{dec_ac['legacy_3way_madelung_pct']:.2f}%` AC6" in dossier_md
        and f"`{dec_st['legacy_3way_gs_init_pct']:.2f}%` / `{dec_ac['legacy_3way_gs_init_pct']:.2f}%`" in dossier_md
        and f"`{dec_st['legacy_3way_residual_pct']:+.2f}%` / `{dec_ac['legacy_3way_residual_pct']:+.2f}%`" in dossier_md
        and f"**`{b15_160['he_madelung']['cube_max_abs_err']:.3e}`**" in dossier_md
        and f"`all_spotchecks_preserve_outcome = {p5['all_spotchecks_preserve_outcome']}`" in dossier_md
    )

    # 2d. Section 3 Track B-Wild key numbers & Section 4 18-file SHA manifest
    m2a = d3["module2a_w10_sckg_mobile_cfl_grid"]["summary"]
    m3w = d3["module3_w7_phase_coherence"]["summary"]
    m4w = d3["module4_w11_unconfounded_bc"]["summary"]
    dossier_checks["sec3_bwild_key_numbers"] = (
        f"**`{100.0 * m2a['eta_O_1000_min']:.3f}%–{100.0 * m2a['eta_O_1000_max']:.3f}%`**" in dossier_md
        and f"**`>= {m2a['min_unrounded_ratio']:.2f}x`**" in dossier_md
        and f"`gamma^2 = {m3w['vac_gamma2_max']:.4f}`" in dossier_md
        and f"`{100.0 * m3w['vac_sub_min']:.3f}%–{100.0 * m3w['vac_sub_max']:.3f}%`" in dossier_md
        and f"`{m3w['energy_err_min']:.3e}–{m3w['energy_err_max']:.3e}`" in dossier_md
        and f"**`{100.0 * m4w['max_drive_overlap_all_new']:.2f}%` drive overlap**" in dossier_md
    )

    sha_rows = _extract_table_rows(dossier_md, "Exact 64-Hex SHA-256")
    manifest_map = {a["relpath"]: (a["size_bytes"], a["sha256"]) for a in manifest["artifacts"]}
    sha_table_drifts = 0
    if len(sha_rows) != 18:
        sha_table_drifts += 1
    else:
        for row in sha_rows:
            rp = _strip_md_code(row[0])
            sz = int(_strip_md_code(row[1]))
            sh = _strip_md_code(row[2])
            if rp not in manifest_map or manifest_map[rp] != (sz, sh):
                sha_table_drifts += 1
    dossier_checks["sec4_sha_table_18_of_18"] = (sha_table_drifts == 0)

    block2_dossier_ai_ok = (
        dossier_checks["sec0_ai_gate"]
        and dossier_checks["sec1_ai_48k_table_zero_drift"]
        and dossier_checks["sec1_ai_key_numbers"]
        and dossier_checks["sec4_sha_table_18_of_18"]
    )
    block2_dossier_bmain_ok = (
        dossier_checks["sec0_bmain_gate"]
        and dossier_checks["sec2_bmain_96_table_zero_drift"]
        and dossier_checks["sec2_bmain_key_numbers"]
        and dossier_checks["sec4_sha_table_18_of_18"]
    )
    block2_dossier_bwild_ok = (
        dossier_checks["sec0_bwild_gate"]
        and dossier_checks["sec3_bwild_key_numbers"]
        and dossier_checks["sec4_sha_table_18_of_18"]
    )
    block2_dossier_all_ok = all(dossier_checks.values())

    # ------------------------------------------------------------------
    # BLOCK 3: Paper A-I 1-to-1 Codex R4 Mandate Closure + Spot-Checks
    # ------------------------------------------------------------------
    t2 = d1["test2_A7_Lemma1_A19"]
    t3 = d1["test3_Thm1B_A20"]
    c48_3 = t6["confusion_48001"]["3.00"]
    c12_3 = t6["confusion_12001"]["3.00"]
    a4 = t6["a4_endpoint_reconciliation"]

    ai_mandates = {
        "A18_central_regularity_and_sharp_Lp": (
            t4["checks_ok"] is True
            and abs(t4["a18_D_I"] - 10.20823748) < 1e-6
            and abs(t4["a18_g_eq13_prediction"] - (-0.21355545)) < 1e-6
            and t4["a18_sequence"][-1]["g_actual"] < -0.98
            and abs(t4["boundary_layer_sqrt_slope"] - 0.5) < 1e-3
            and abs(t4["boundary_layer_quad_slope"] - 2.0) < 1e-3
            and "L^\\infty([0, r_0])" in l1_md
            and "L^p([0, r_0], dr)" in l1_md
            and "square-root limb" in l1_md.lower()
            and static_spots["ai_a18_r175"]["spotcheck_ok"]
        ),
        "A19_canonical_convergence_representative": (
            t2["checks_ok"] is True
            and abs(t2["a19_N"] - static_spots["ai_a7_a19_exact"]["a19_N_exact"]) < 1e-14
            and abs(t2["a19_kap_can"] - 0.0) < 1e-15
            and abs(t2["a19_kap_rec_eq5"] - 0.0) < 1e-15
            and "\\kappa_{\\rm can}" in l1_md
            and static_spots["ai_a7_a19_exact"]["spotcheck_ok"]
        ),
        "A20_all_branch_nonaxisymmetric_protection": (
            t3["checks_ok"] is True
            and len(t3["a20_plummer_images"]) == 3
            and abs(t3["a20_plummer_abs_mu2_pert"] - 2.5045957) < 1e-5
            and t3["repaired_1b2_min_kap_tot_B"] > 0.0
            and t3["repaired_1b2_min_det_J_eps_B"] > 0.0
            and t3["repaired_1b2_non_axisym_dkap_amp"] > 0.0
            and t3["repaired_1b2_max_dA"] == 0.0
            and t3["repaired_1b2_max_dtheta"] == 0.0
            and "zero new image branches" in l1_md.lower()
        ),
        "A10_independent_256node_spline_and_u12_disclosure": (
            t5["checks_ok"] is True
            and t5["ref_self_audit_max_256_vs_512_A"] < 1e-13
            and t5["ref_self_audit_max_256_vs_512_g"] < 1e-13
            and t5["seeded_10k_clipped"]["n_clipped_at_u12"] == 1142
            and abs(t5["seeded_10k_clipped"]["max_err_A"] - 2.686041e-6) < 1e-10
            and abs(t5["seeded_10k_clipped"]["max_err_g"] - 6.724004e-7) < 1e-10
            and "1142/10,000" in l1_md
            and "not as a proved uniform analytic error bound" in l1_md.lower()
        ),
        "A11_direct_48001_open_domain_confusion_minima": (
            t6["checks_ok"] is True
            and t6["admissible_all_48k"] is True
            and t6["codex_r4_12k_match"] is True
            and t6["beat_or_match_48k"] is True
            and abs(c12_3["min_anch"] - 0.20162613130) < 1e-9
            and abs(c12_3["min_sup"] - 0.37389218618) < 1e-9
            and c48_3["min_anch"] <= c12_3["min_anch"]
            and abs(c48_3["min_anch"] - 0.20162612662) < 1e-9
            and abs(c48_3["fL_max_exact_2pct"] - 0.86624974187) < 1e-9
            and c48_3["g0_at_min_anch"] > 0.0
            and d4["L1_paper_ai"]["A11_A4_audit"]["any_L1_48k_radius_beaten_gt_1e9"] is False
        ),
        "A4_endpoint_identity_and_reconciliation": (
            abs(a4["split_err_u3_A"]) < 1e-14
            and abs(a4["split_err_u3_g"]) < 1e-14
            and abs(a4["split_err_u3_plus_1e11_A"]) < 1e-14
            and abs(a4["split_err_u3_plus_1e11_g"]) < 1e-14
            and abs(a4["a4_buggy_u3_plus_1e11_g"] - 0.00102788016) < 1e-8
            and d5["V2_paper_AI_clean_room"]["A4_endpoint"]["limb_zero_max_err"] < 1e-45
        ),
        "A8_global_factorization_and_referee_credit": (
            t1["checks_ok"] is True
            and t1["delta_crit_15_50d"] == "0.22736487002693285095760721759966332050612779742676"
            and t1["n_global_shell_violations"] == 0
            and t1["strict_monotone_in_delta"] is True
            and "independent round 4 referee" in l1_md.lower()
            and static_spots["ai_a8_factorization_100shells"]["spotcheck_ok"]
        ),
        "A7_line83_exact_infimum_and_sufficient_cor1c": (
            abs(t2["exp_inf_uprime_exact"] - 1.0) < 1e-15
            and abs(t2["exp_uprime_1000"] - 1.000001) < 1e-12
            and "0.2273622379" not in l1_md
            and "$1.0025$ typo" in l1_md.lower()
        ),
    }
    ai_ext_ok = (
        d1["all_checks_ok"] is True
        and d4["L1_paper_ai"]["verdict"] == "SURVIVED"
        and d5["overall_summary"]["block_verdicts"]["V2"] is True
    )
    block3_ai_ok = (all(ai_mandates.values()) and ai_ext_ok)

    # ------------------------------------------------------------------
    # BLOCK 4: Track B-Main 1-to-1 Codex R4 Mandate Closure + Spot-Checks
    # ------------------------------------------------------------------
    # Independent B16 3-way arithmetic directly from raw 96^3 bracket endpoints
    b16_arith_errors: dict[str, float] = {}
    for proto in ("static", "ac_6p0"):
        m_mad = 0.5 * (bm_br["he_madelung_conv"][proto]["bracket"][0] + bm_br["he_madelung_conv"][proto]["bracket"][1])
        m_vgf = 0.5 * (bm_br["vgf_conv"][proto]["bracket"][0] + bm_br["vgf_conv"][proto]["bracket"][1])
        m_ic = 0.5 * (bm_br["he_icube_conv"][proto]["bracket"][0] + bm_br["he_icube_conv"][proto]["bracket"][1])
        m_leg = 0.5 * (bm_br["he_icube_leg_r6"][proto]["bracket"][0] + bm_br["he_icube_leg_r6"][proto]["bracket"][1])
        dk_tot = m_leg - m_vgf
        pct_mad = 100.0 * (m_ic - m_mad) / dk_tot
        pct_gs = 100.0 * (m_leg - m_ic) / dk_tot
        pct_res = 100.0 * (m_mad - m_vgf) / dk_tot
        dec = p4["matched_96_onset_brackets"]["decomposition"][proto]
        err = max(
            abs(pct_mad - dec["legacy_3way_madelung_pct"]),
            abs(pct_gs - dec["legacy_3way_gs_init_pct"]),
            abs(pct_res - dec["legacy_3way_residual_pct"]),
            abs((pct_mad + pct_gs + pct_res) - 100.0),
        )
        b16_arith_errors[proto] = err

    b16_160_arith_max_err = 0.0
    for proto, rec in p3["matched_160_decomposition"].items():
        e1 = abs((rec["t5_he_icube_conv"] - rec["t5_vgf_conv"]) - rec["dt5_total_icube_minus_vgf"])
        e2 = abs((rec["t5_he_icube_conv"] - rec["t5_he_madelung_conv"]) - rec["dt5_madelung_contact"])
        e3 = abs((rec["t5_he_madelung_conv"] - rec["t5_vgf_conv"]) - rec["dt5_residual_higher_order_plus_trunc"])
        b16_160_arith_max_err = max(b16_160_arith_max_err, e1, e2, e3)

    gs96_m = p2["pbb_converged"]["N96"]["he_madelung"]
    gs160_m = p2["pbb_converged"]["N160"]["he_madelung"]
    gs96_v = p2["pbb_converged"]["N96"]["vgf"]
    gs160_v = p2["pbb_converged"]["N160"]["vgf"]
    gs96_i = p2["pbb_converged"]["N96"]["he_icube"]
    b14_g = p1["b14_gaussian_0p25_64"]
    b15_aud = p1["b15_spherical_0p99Mc_poisson_audit"]
    b8_aud = p4["b8_provenance_and_wording_audit"]
    k27 = p5["keplerian_27_recount"]["totals"]
    ladder_fwhm_ok = all(r["crossings"]["5x"]["fwhm_min_dx"] >= 6.0 for r in p3["ac_ladder_160_HE_madelung"]) and (
        p3["static_ref_160_HE_madelung"]["crossings"]["5x"]["fwhm_min_dx"] >= 6.0
    )
    dt_all_0022 = all(bm_br[k]["dt_static_and_ac"] == 0.0022 for k in bm_order)

    bmain_mandates = {
        "B13_pbb_ground_states_and_sensitivity": (
            p2["legacy_round6_repro"]["N96_he_icube"]["passed_legacy_r6_gate"] is False
            and p2["legacy_round6_repro"]["N160_he_icube"]["passed_legacy_r6_gate"] is False
            and gs96_m["gates"]["passed_all_3_gates"] is True
            and gs160_m["gates"]["passed_all_3_gates"] is True
            and gs96_v["gates"]["passed_all_3_gates"] is True
            and gs160_v["gates"]["passed_all_3_gates"] is True
            and gs96_i["gates"]["passed_all_3_gates"] is False
            and abs(p3["gs_relaxation_sensitivity_160_HE_madelung"]["runs"]["static"]["reconv_vs_conv_t5_pct"]) < 1e-6
            and abs(p3["gs_relaxation_sensitivity_160_HE_madelung"]["runs"]["ac_4p5"]["reconv_vs_conv_t5_pct"]) < 1e-6
            and "finite-window" in l2_md.lower()
        ),
        "B14_ewald_madelung_and_retract_cube_wide_1e13": (
            p1["ewald_madelung"]["ewald_consistent"] is True
            and abs(p1["ewald_madelung"]["alpha_sc"] - static_spots["bmain_ewald_icube"]["alpha_sc_ewald_eta2"]) < 1e-12
            and abs(p1["ewald_madelung"]["I_cube_self"] - static_spots["bmain_ewald_icube"]["i_cube_exact"]) < 1e-12
            and b14_g["he_icube"]["center_abs_err"] > 0.04
            and b14_g["he_madelung"]["center_abs_err"] < 0.006
            and b14_g["he_madelung"]["opp_corner_abs_err"] < 1e-12
            and "retract" in l2_md.lower()
            and static_spots["bmain_ewald_icube"]["spotcheck_ok"]
        ),
        "B15_even_chebyshev_origin_and_spatial_map": (
            abs(b15_aud["rho_at_0_exact"] - 4.13282526) < 1e-7
            and abs(b15_aud["Phi_at_0_exact"] - (-6.98423863)) < 1e-7
            and b15_160["he_madelung"]["cube_max_abs_err"] < 1e-4
            and b15_160["he_madelung"]["outer_corner_abs_err"] < 1e-11
            and b15_160["vgf"]["cube_max_loc_r"] > 8.6
            and b15_160["he_icube"]["cube_max_loc_r"] == 0.0
        ),
        "B16_matched_3kernel_controls_and_3way_arith": (
            dt_all_0022
            and max(b16_arith_errors.values()) < 0.01
            and b16_160_arith_max_err < 1e-9
            and abs(dec_st["ratio_icube_conv_over_vgf_conv"] - math.sqrt(1.245)) < 0.002
            and abs(dec_st["ratio_madelung_conv_over_vgf_conv"] - 0.99663) < 1e-4
            and "withdraw" in l2_md.lower()
        ),
        "B7_160_5run_ladder_and_scoped_tideoff": (
            p3["all_5_ladder_fwhm_ge_6dx"] is True
            and p3["all_160_controls_fwhm_ge_6dx"] is True
            and ladder_fwhm_ok
            and "continued self-concentration" in l2_md.lower()
            and "rather than finite-time singular blowup" in l2_md.lower()
        ),
        "B8_key_rename_and_64_vs_96_provenance": (
            "nu4p5_4phase_t5" in b8_aud
            and "nu4p5_zi_t5" in b8_aud
            and "nu6_4phase_t5" not in b8_aud
            and "nu6_zi_t5" not in b8_aud
            and b8_aud["round5_legacy_vgf_provenance"]["tight_static_bracket_64_cubed"] == [0.2938, 0.2984]
            and abs(b8_aud["omega_ref_gpu"] - 3.014) < 1e-9
            and "nu4p5_4phase_t5" in l2_md
        ),
        "B10_kepler_27_legacy_qualification_and_3_spotchecks": (
            k27["total"] == 27
            and k27["collapse"] == 0
            and k27["disrupted"] == 22
            and k27["bound"] == 5
            and k27["E_rem_neg"] == 4
            and k27["E_rem_pos_bound"] == 1
            and p5["all_spotchecks_preserve_outcome"] is True
            and len(p5["keplerian_96_madelung_vs_vgf_spotchecks"]) == 3
            and all(sc["same_outcome_HE_vs_VGF"] is True for sc in p5["keplerian_96_madelung_vs_vgf_spotchecks"])
            and "legacy truncated" in l2_md.lower()
            and "remaining `24`" in l2_md.lower()
        ),
    }
    bmain_ext_ok = (
        d4["L2_track_bmain"]["verdict"] == "SURVIVED"
        and d5["overall_summary"]["block_verdicts"]["V3"] is True
    )
    block4_bmain_ok = (all(bmain_mandates.values()) and bmain_ext_ok)

    # ------------------------------------------------------------------
    # BLOCK 5: Track B-Wild 1-to-1 Codex R3 Mandate Closure + Spot-Checks
    # ------------------------------------------------------------------
    symp_27 = d3["module1_w8_conservation_and_cfl"]["symplectic_3x3"]
    sE_vals = [r["conservation"]["signed_rel_E_err"] for r in symp_27]
    max_sE_27 = max(sE_vals)
    max_gauss_27 = max(r["mobile_diagnostics"]["max_gauss_residual_norm"] for r in symp_27)
    max_sinkN_27 = max(r["mobile_diagnostics"]["max_N_with_zeroed_p"] for r in symp_27)

    # Sub-volume Px error drop check on 96 ppw, CFL=0.125
    sub_e30_drop = 0.0
    sub_e08_drop = 0.0
    for r in symp_27:
        if r["pts_per_lam"] == 96 and r["cfl_requested"] == 0.125:
            sv = r["conservation"]["active_subvolume_25.5_35.5lam"]
            drop = abs(sv["sub_signed_Px_err_without_F_Mx"]) / abs(sv["sub_signed_Px_err_with_F_Mx"])
            if r["label"] == "wc_0_E3.0":
                sub_e30_drop = drop
            elif r["label"] == "wc_0_E0.8":
                sub_e08_drop = drop

    # Independent recomputation of all 10 sc_kg_mobile unrounded ratios
    pairs_10 = d3["module2a_w10_sckg_mobile_cfl_grid"]["pairs"]
    recomp_ratios = [p["eta_O_1000"] / p["eta_O_0"] for p in pairs_10]
    min_ratio_exact = min(recomp_ratios)
    max_ratio_diff = max(abs(r_val - p["unrounded_ratio"]) for r_val, p in zip(recomp_ratios, pairs_10))
    all_10_sE1000_neg = all(p["signed_E_err_1000"] < 0.0 and abs(p["signed_E_err_1000"]) < 0.05 for p in pairs_10)

    # W9 author JSON check for ppw=96 wc=0 under both symplectic and r5_euler
    hyst_runs = d3["module2b_w9_mobile_hysteresis"]["runs"]
    has_96_wc0_symp = any(r["ppw"] == 96 and r["omega_c"] == 0.0 and r["scheme"] == "symplectic" for r in hyst_runs)
    has_96_wc0_r5 = any(r["ppw"] == 96 and r["omega_c"] == 0.0 and r["scheme"] == "r5_euler" for r in hyst_runs)
    p96_wc1000_list = [r for r in hyst_runs if r["ppw"] == 96 and r["omega_c"] == 1000.0 and r["scheme"] == "symplectic"]
    p96_wc0_list = [r for r in hyst_runs if r["ppw"] == 96 and r["omega_c"] == 0.0 and r["scheme"] == "symplectic"]
    w9_collapse_ok = (
        len(p96_wc1000_list) == 1
        and len(p96_wc0_list) == 1
        and p96_wc1000_list[0]["final_window_150_200_contrast"] > 5e11
        and (p96_wc0_list[0]["final_S_O_pre"] / p96_wc1000_list[0]["final_S_O_pre"]) < 0.002
    )

    # W7 check
    synth_map = {s["label"]: s["metrics"] for s in d3["module3_w7_phase_coherence"]["synthetic_calibration"]}
    # W12 RICS & archived ratios
    rics = d3["module5_w12_archived_reconciliation"]["rics_w6_timing_audit"]
    rics_max_err = max(
        abs((rg["f_a_MHz"] * 1e6 * rg["tau_RICS_s"]) - rg["N_cyc_corrected"]) / rg["N_cyc_corrected"]
        for rg in rics["regimes"]
    )
    arch_rat = d3["module5_w12_archived_reconciliation"]["archived_sckg_mobile_unrounded_ratios"]

    l3_low = l3_md.lower()
    bwild_mandates = {
        "W8_symplectic_27runs_zero_blowup_and_fluid_fluxes": (
            len(symp_27) == 27
            and max_sE_27 < 0.0
            and max_gauss_27 < 1e-12
            and max_sinkN_27 <= 1e-12
            and sub_e30_drop > 100.0
            and sub_e08_drop > 40.0
            and d3["verification_gates"]["gates"]["W8_symplectic_eliminates_growth"]["passed"] is True
            and d3["verification_gates"]["gates"]["W8_complete_fluid_boundary_fluxes"]["passed"] is True
        ),
        "W10_sckg_mobile_ratio_withdrawal_and_min_384p9x": (
            len(pairs_10) == 10
            and all_10_sE1000_neg
            and min_ratio_exact >= 384.89
            and round(min_ratio_exact, 2) >= 384.90
            and max_ratio_diff < 1e-9
            and abs(arch_rat["author_b3"]["ppw_48"]["unrounded_ratio"] - 12228.4849) < 1e-3
            and abs(arch_rat["author_b3"]["ppw_96"]["unrounded_ratio"] - 3030.0337) < 1e-3
            and abs(arch_rat["verifier_a1"]["ppw_48"]["unrounded_ratio"] - 12286.4440) < 1e-3
            and abs(arch_rat["verifier_a1"]["ppw_96"]["unrounded_ratio"] - 3101.2311) < 1e-3
            and "explicitly withdraw" in l3_low
            and "universal claim are withdrawn" in l3_low
        ),
        "W9_complete_ppw96_hysteresis_and_scoped_duration": (
            has_96_wc0_symp
            and has_96_wc0_r5
            and w9_collapse_ok
            and "finite-duration 200-cycle" in l3_low
            and "not an infinite-time asymptotic bifurcation" in l3_low
        ),
        "W7_phase_lockin_and_coherent_line_retirement": (
            synth_map["pure_carrier_1.00_ma"]["gamma2_drive_E"] > 0.999999
            and synth_map["codex_detuned_1.03_ma"]["frac_narrow_fund"] > 0.9999
            and synth_map["codex_detuned_1.03_ma"]["gamma2_drive_E"] < 1e-6
            and m3w["vac_gamma2_max"] < 0.02
            and m3w["max_parseval_rel_err"] < 1e-14
            and abs(m3w["energy_err_max"] - 5.257212e-3) < 1e-6
            and abs(m3w["exit_narrow_min"] - 0.0267081) < 1e-5
            and "retire all claims of phase-locked" in l3_low
            and static_spots["bwild_w7_scratch_lockin"]["spotcheck_ok"]
        ),
        "W11_unconfounded_0pct_overlap_and_r5_rescoping": (
            m4w["max_drive_overlap_all_new"] == 0.0
            and m4w["max_plasma_overlap_vac_slab"] == 0.0
            and m4w["min_wall_S_boost_pct"] > 15.0
            and abs(m4w["min_wall_narrow_shift_pp"]) < 10.0
            and abs(m4w["max_wall_narrow_shift_pp"]) < 10.0
            and "99.67%" in l3_md
            and "not a pure reflecting-wall causal effect" in l3_low
        ),
        "W12_prior_art_kaplan_tushentsov_siminos_rics_and_pic_scope": (
            rics["n_regimes_checked"] == 9
            and rics["all_9_pass"] is True
            and rics_max_err < 1e-12
            and abs(rics["flagship_2a_N_cyc"] - 1.2102461) < 1e-5
            and d3["module5_w12_archived_reconciliation"]["untouched_r5_preservation"]["all_7_byte_identical"] is True
            and "kaplan" in l3_low and "1003.2837" in l3_md
            and "tushentsov" in l3_low and "0010058" in l3_md
            and "siminos" in l3_low and "1209.3322" in l3_md
            and "caputo" in l3_low and "2311.14795" in l3_md
            and "tolman" in l3_low and "2609.28704" in l3_md
            and "kinetic" in l3_low and "pic" in l3_low
        ),
    }
    bwild_ext_ok = (
        d3["verification_gates"]["all_gates_closed"] is True
        and d3["verification_gates"]["n_passed"] == 7
        and d4["L3_track_bwild"]["verdict"] == "SURVIVED"
        and d5["overall_summary"]["block_verdicts"]["V4"] is True
    )
    block5_bwild_ok = (all(bwild_mandates.values()) and bwild_ext_ok)

    # ------------------------------------------------------------------
    # BLOCK 6: AST Zero-Fallback / Zero-Hardcoded-PASS + Zero-Hype Scan
    # ------------------------------------------------------------------
    l6_ast = [r for r in ast_records if r["relpath"].endswith("legacy_round7_final_audit.py")][0]
    ast_all_ok = (
        l6_ast["n_dot_get_total"] == 0
        and l6_ast["n_hardcoded_gate_verdicts"] == 0
        and all(r["ast_clean_gate"] for r in ast_records)
    )
    hype_hits = {
        "dossier": scan_hype(dossier_md),
        "L1_AI": scan_hype(l1_md),
        "L2_BMain": scan_hype(l2_md),
        "L3_BWild": scan_hype(l3_md),
    }
    hype_all_ok = all(len(v) == 0 for v in hype_hits.values())
    l5_agg_ok = (
        d5["overall_summary"]["all_blocks_passed"] is True
        and d5["V5_markdown_ast_hype_audit"]["markdown_cell_audit"]["total_drifted_cells"] == 0
        and d5["V6_negative_control_corruption_suite"]["n_flipped"] == 4
        and d5["V6_negative_control_corruption_suite"]["zero_disk_writes_verified"] is True
    )
    block6_hygiene_ok = (ast_all_ok and hype_all_ok and l5_agg_ok)

    # ------------------------------------------------------------------
    # STRICT BINARY VERDICTS & ZERO-FUTURE-CREDIT CODEX-ANCHORED SCORES
    # ------------------------------------------------------------------
    ai_go = (
        block1_crypto_ok
        and block2_dossier_ai_ok
        and block3_ai_ok
        and ast_all_ok
        and len(hype_hits["dossier"]) == 0
        and len(hype_hits["L1_AI"]) == 0
        and l5_agg_ok
    )
    bmain_go = (
        block1_crypto_ok
        and block2_dossier_bmain_ok
        and block4_bmain_ok
        and ast_all_ok
        and len(hype_hits["dossier"]) == 0
        and len(hype_hits["L2_BMain"]) == 0
        and l5_agg_ok
    )
    bwild_go = (
        block1_crypto_ok
        and block2_dossier_bwild_ok
        and block5_bwild_ok
        and ast_all_ok
        and len(hype_hits["dossier"]) == 0
        and len(hype_hits["L3_BWild"]) == 0
        and l5_agg_ok
    )

    ai_score = 87 + (5 if ai_go else 0)
    bmain_score = 85 + (5 if bmain_go else 0)
    bwild_score = 69 + (15 if bwild_go else 0)

    overall_pass = (
        block1_crypto_ok
        and block2_dossier_all_ok
        and block3_ai_ok
        and block4_bmain_ok
        and block5_bwild_ok
        and block6_hygiene_ok
        and ai_go
        and bmain_go
        and bwild_go
    )

    return {
        "overall_passed": overall_pass,
        "overall_verdict": ("PASS" if overall_pass else "FAIL"),
        "codex_submission_gate": ("GO" if overall_pass else "PIVOT"),
        "blocks": {
            "B1_crypto_20_and_rfc8259": block1_crypto_ok,
            "B2_dossier_zero_drift": block2_dossier_all_ok,
            "B3_paper_AI_mandates": block3_ai_ok,
            "B4_track_BMain_mandates": block4_bmain_ok,
            "B5_track_BWild_mandates": block5_bwild_ok,
            "B6_ast_and_zero_hype": block6_hygiene_ok,
        },
        "dossier_checks": dossier_checks,
        "dossier_table_drifts": {
            "ai_48k_table": ai_table_drifts,
            "bmain_96_table": bm_table_drifts,
            "sha_manifest_18_table": sha_table_drifts,
        },
        "paper_ai_audit": {
            "codex_baseline_round": "Codex Round 4",
            "codex_baseline_score": 87,
            "target_venue": "MNRAS / PRD",
            "l6_zero_future_credit_score": ai_score,
            "score_delta_vs_codex": ai_score - 87,
            "binary_verdict": ("GO" if ai_go else "PIVOT"),
            "submission_priority_rank": 1,
            "mandates": ai_mandates,
            "n_mandates_closed": sum(1 for v in ai_mandates.values() if v),
            "n_mandates_total": len(ai_mandates),
        },
        "track_bmain_audit": {
            "codex_baseline_round": "Codex Round 4",
            "codex_baseline_score": 85,
            "target_venue": "PRD",
            "l6_zero_future_credit_score": bmain_score,
            "score_delta_vs_codex": bmain_score - 85,
            "binary_verdict": ("GO" if bmain_go else "PIVOT"),
            "submission_priority_rank": 2,
            "mandates": bmain_mandates,
            "n_mandates_closed": sum(1 for v in bmain_mandates.values() if v),
            "n_mandates_total": len(bmain_mandates),
            "b16_independent_arith_max_err_pp": max(b16_arith_errors.values()),
            "b16_160_arith_max_err": b16_160_arith_max_err,
        },
        "track_bwild_audit": {
            "codex_baseline_round": "Codex Round 3",
            "codex_baseline_score": 69,
            "target_venue": "PoP / PRE",
            "l6_zero_future_credit_score": bwild_score,
            "score_delta_vs_codex": bwild_score - 69,
            "binary_verdict": ("GO" if bwild_go else "PIVOT"),
            "submission_priority_rank": 3,
            "mandates": bwild_mandates,
            "n_mandates_closed": sum(1 for v in bwild_mandates.values() if v),
            "n_mandates_total": len(bwild_mandates),
            "w8_27run_max_signed_E": max_sE_27,
            "w8_27run_max_gauss": max_gauss_27,
            "w8_27run_max_sinkN": max_sinkN_27,
            "w8_subvol_px_drop_E3p0": sub_e30_drop,
            "w8_subvol_px_drop_E0p8": sub_e08_drop,
            "w10_10pair_min_ratio_exact": min_ratio_exact,
            "w10_10pair_max_ratio_arith_diff": max_ratio_diff,
            "w12_rics_9_max_rel_err": rics_max_err,
        },
        "hygiene_summary": {
            "ast_all_clean": ast_all_ok,
            "l6_self_dot_get_total": l6_ast["n_dot_get_total"],
            "l6_self_hardcoded_verdicts": l6_ast["n_hardcoded_gate_verdicts"],
            "hype_hits": hype_hits,
            "total_hype_hits": sum(len(v) for v in hype_hits.values()),
        },
    }


def run_negative_controls(baseline_bundle: dict[str, Any], baseline_eval: dict[str, Any]) -> dict[str, Any]:
    """Mandatory 3 / 3 in-memory negative-control corruption self-tests (ZERO disk writes)."""
    controls: dict[str, Any] = {}

    # NC1: Paper A-I in-memory corruption (+0.015 drift to 48k rho*=3.00 anchored residual)
    b_nc1 = copy.deepcopy(baseline_bundle)
    b_nc1["d1"]["test6_A11_A4"]["confusion_48001"]["3.00"]["min_anch"] += 0.015
    ev_nc1 = evaluate_audit_bundle(b_nc1)
    controls["NC1_AI_A11_48k_drift"] = {
        "injection": "In-memory +0.015 perturbation to d1.test6_A11_A4.confusion_48001['3.00'].min_anch",
        "baseline_overall": baseline_eval["overall_verdict"],
        "corrupted_overall": ev_nc1["overall_verdict"],
        "baseline_track_verdict": baseline_eval["paper_ai_audit"]["binary_verdict"],
        "corrupted_track_verdict": ev_nc1["paper_ai_audit"]["binary_verdict"],
        "flipped_pass_go_to_fail_pivot": (
            baseline_eval["overall_verdict"] == "PASS"
            and ev_nc1["overall_verdict"] == "FAIL"
            and baseline_eval["paper_ai_audit"]["binary_verdict"] == "GO"
            and ev_nc1["paper_ai_audit"]["binary_verdict"] == "PIVOT"
        ),
    }

    # NC2: Track B-Main in-memory corruption (break B16 3-way arithmetic + fail B7 160^3 ladder)
    b_nc2 = copy.deepcopy(baseline_bundle)
    b_nc2["d2"]["part4_mathieu_and_matched_96_brackets"]["matched_96_onset_brackets"]["decomposition"]["static"]["legacy_3way_madelung_pct"] = 99.0
    b_nc2["d2"]["part3_160_ladder_sensitivity_controls"]["all_5_ladder_fwhm_ge_6dx"] = False
    ev_nc2 = evaluate_audit_bundle(b_nc2)
    controls["NC2_BMain_B16_B7_corruption"] = {
        "injection": "In-memory B16 static Madelung share -> 99.0% AND B7 all_5_ladder_fwhm_ge_6dx -> False",
        "baseline_overall": baseline_eval["overall_verdict"],
        "corrupted_overall": ev_nc2["overall_verdict"],
        "baseline_track_verdict": baseline_eval["track_bmain_audit"]["binary_verdict"],
        "corrupted_track_verdict": ev_nc2["track_bmain_audit"]["binary_verdict"],
        "flipped_pass_go_to_fail_pivot": (
            baseline_eval["overall_verdict"] == "PASS"
            and ev_nc2["overall_verdict"] == "FAIL"
            and baseline_eval["track_bmain_audit"]["binary_verdict"] == "GO"
            and ev_nc2["track_bmain_audit"]["binary_verdict"] == "PIVOT"
        ),
    }

    # NC3: Track B-Wild in-memory corruption (+25% positive energy blowup in W8 + banned hype term)
    b_nc3 = copy.deepcopy(baseline_bundle)
    b_nc3["d3"]["module1_w8_conservation_and_cfl"]["symplectic_3x3"][0]["conservation"]["signed_rel_E_err"] = 0.25
    b_nc3["l3_md"] = b_nc3["l3_md"] + "\nInjected synthetic breakthrough claim.\n"
    ev_nc3 = evaluate_audit_bundle(b_nc3)
    controls["NC3_BWild_W8_blowup_and_hype"] = {
        "injection": "In-memory W8 symplectic_3x3[0] signed_rel_E_err -> +0.25 AND banned hype word in l3_md",
        "baseline_overall": baseline_eval["overall_verdict"],
        "corrupted_overall": ev_nc3["overall_verdict"],
        "baseline_track_verdict": baseline_eval["track_bwild_audit"]["binary_verdict"],
        "corrupted_track_verdict": ev_nc3["track_bwild_audit"]["binary_verdict"],
        "flipped_pass_go_to_fail_pivot": (
            baseline_eval["overall_verdict"] == "PASS"
            and ev_nc3["overall_verdict"] == "FAIL"
            and baseline_eval["track_bwild_audit"]["binary_verdict"] == "GO"
            and ev_nc3["track_bwild_audit"]["binary_verdict"] == "PIVOT"
        ),
    }

    n_flipped = sum(1 for c in controls.values() if c["flipped_pass_go_to_fail_pivot"])
    return {
        "n_flipped": n_flipped,
        "n_total": len(controls),
        "all_3_flipped": (n_flipped == 3),
        "controls": controls,
    }


def render_markdown_from_json(data: dict[str, Any], script_sha256: str, json_sha256: str) -> str:
    """100% programmatic Markdown rendering strictly from the verified JSON archive."""
    ev = data["baseline_evaluation"]
    ai = ev["paper_ai_audit"]
    bm = ev["track_bmain_audit"]
    bw = ev["track_bwild_audit"]
    nc = data["negative_controls"]
    sp = data["independent_spotchecks"]
    hyg = ev["hygiene_summary"]
    lines: list[str] = []
    add = lines.append

    add("# Seat L6 — Legacy All-3 Strict Final Review & Codex-Readiness Gate Report")
    add("")
    add(f"- **Audit Timestamp (UTC):** `{data['utc_timestamp']}`")
    add(f"- **Execution Environment:** `{data['hardware']}` | Total Wall Time: `{data['runtime_sec']:.2f} s`")
    add(f"- **Aggregate Codex-Readiness Gate:** **`{ev['codex_submission_gate']}`** (Overall Audit: **`{ev['overall_verdict']}`**, `{sum(1 for v in ev['blocks'].values() if v)}/{len(ev['blocks'])}` blocks passed; Negative Controls: **`{nc['n_flipped']}/{nc['n_total']}` flipped**, `zero_disk_writes_verified = {nc['zero_disk_writes_verified']}`)")
    add(f"- **Provenance (100% Programmatically Rendered from Strict RFC-8259 JSON; Zero Manual Transcription):**")
    add(f"  - `legacy_round7_final_audit.py` SHA-256: `{script_sha256}`")
    add(f"  - `legacy_round7_final_audit.json` SHA-256: `{json_sha256}`")
    add("")
    add("---")
    add("")
    add("## 1. Strict Binary Final Verdict & Codex-Anchored Zero-Future-Credit Scoreboard")
    add("")
    add("| Priority Rank | Manuscript | Target Venue | Prior Codex Baseline | Mandates Closed | L6 Zero-Future-Credit Score | Delta vs Codex | **Strict Binary Verdict** |")
    add("|:---:|---|---|:---:|:---:|:---:|:---:|:---:|")
    add(
        f"| **`{ai['submission_priority_rank']}`** | **Paper A-I** (Round 7) | *{ai['target_venue']}* | `{ai['codex_baseline_score']} / 100` ({ai['codex_baseline_round']}) | "
        f"`{ai['n_mandates_closed']} / {ai['n_mandates_total']}` | **`{ai['l6_zero_future_credit_score']} / 100`** | `+{ai['score_delta_vs_codex']}` | **`{ai['binary_verdict']}`** |"
    )
    add(
        f"| **`{bm['submission_priority_rank']}`** | **Track B-Main** (Round 7 GPU) | *{bm['target_venue']}* | `{bm['codex_baseline_score']} / 100` ({bm['codex_baseline_round']}) | "
        f"`{bm['n_mandates_closed']} / {bm['n_mandates_total']}` | **`{bm['l6_zero_future_credit_score']} / 100`** | `+{bm['score_delta_vs_codex']}` | **`{bm['binary_verdict']}`** |"
    )
    add(
        f"| **`{bw['submission_priority_rank']}`** | **Track B-Wild** (Round 6) | *{bw['target_venue']}* | `{bw['codex_baseline_score']} / 100` ({bw['codex_baseline_round']}) | "
        f"`{bw['n_mandates_closed']} / {bw['n_mandates_total']}` | **`{bw['l6_zero_future_credit_score']} / 100`** | `+{bw['score_delta_vs_codex']}` | **`{bw['binary_verdict']}`** |"
    )
    add("")
    add("> **Verification Scope Boundary (Explicit Disclosure):** Like Codex Round 4, Seat L6 ran strictly CPU-only (`<= 2` threads, zero GPU) and did not re-execute the 27-minute RTX 5080 `160^3` Track B-Main GPU time evolutions; GPU dynamical findings rest on audited on-disk JSON records, L4's CPU `96^3` PBB replay, L5's CPU `64^3` FFT and ODE GPP checks, and independent arithmetic/method audits.")
    add("")
    add("---")
    add("")
    add("## 2. Scientific Value, Global Priority (`first-kill-check v1.9.1`) & Deletion Test Matrix")
    add("")
    add("| Manuscript | Priority Classification | Target Journal Caliber | Concrete Deletion Test (What Exact Prediction / Capability Is Lost If Deleted?) |")
    add("|---|---|---|---|")
    for row in data["scientific_value_and_priority"]:
        add(f"| **{row['manuscript']}** | `{row['priority_status']}` | {row['journal_caliber']} | {row['deletion_test']} |")
    add("")
    add("---")
    add("")
    add("## 3. One-to-One Codex Mandate Closure Audit")
    add("")
    add("### 3.1 Paper A-I (Codex Round 4 Mandates: `A18, A19, A20, A10, A11, A4, A8, A7`)")
    add("")
    add("| Mandate ID | Closed |")
    add("|---|:---:|")
    for k, v in ai["mandates"].items():
        add(f"| `{k}` | `{'CLOSED' if v else 'OPEN'}` |")
    add("")
    add("### 3.2 Track B-Main (Codex Round 4 Mandates: `B13, B14, B15, B16, B7, B8, B10`)")
    add("")
    add("| Mandate ID | Closed |")
    add("|---|:---:|")
    for k, v in bm["mandates"].items():
        add(f"| `{k}` | `{'CLOSED' if v else 'OPEN'}` |")
    add("")
    add("### 3.3 Track B-Wild (Codex Round 3 Mandates: `W8, W10, W9, W7, W11, W12`)")
    add("")
    add("| Mandate ID | Closed |")
    add("|---|:---:|")
    for k, v in bw["mandates"].items():
        add(f"| `{k}` | `{'CLOSED' if v else 'OPEN'}` |")
    add("")
    add("---")
    add("")
    add("## 4. Seat L6 Independent Spot-Checks, Dossier Zero-Drift, AST & Hygiene Results")
    add("")
    s_a18 = sp["ai_a18_r175"]
    s_a8 = sp["ai_a8_factorization_100shells"]
    s_ew = sp["bmain_ewald_icube"]
    s_w7 = sp["bwild_w7_scratch_lockin"]
    add(f"- **`A18` Exact $I(r)=r^{{-1.75}}$ Exclusion & Positive-Polarity Proof:** $\\int_0^1 r^{{-0.75}}\\,dr = {s_a18['L1_rdr_integral']:.1f} < \\infty$ ($\\in L^1(r\\,dr)$) yet excluded by both `L1`'s `(H2)` (`{s_a18['excluded_by_H2_Linf']}`) and sharp $L^p(dr), p>1$ (`{s_a18['excluded_by_sharp_Lp_gt1']}`); 2D Laplacian exact $g(0^+) = (2\\gamma-3)/(2(3-\\gamma)) = {s_a18['g0_analytic_exact']:+.6f}$ matches independent elliptic quadrature `{s_a18['g0_numeric']:+.12f}` (error `{s_a18['g0_abs_err']:.2e}`).")
    add(f"- **`A8` Global Factorization (`100` random shells in $\\delta \\in (0.002, 1.995)$):** max relative error `{s_a8['max_rel_err']:.2e}`, `min P/o^4 = {s_a8['min_P_over_o4']:.3e} > 0`; `A7` $u'(1000) = {sp['ai_a7_a19_exact']['exp_uprime_1000']:.8f} \\to 1$; `A19` exact rational $\\mathcal{{N}} = {sp['ai_a7_a19_exact']['a19_N_exact']:.10f}$ (`-32/45`).")
    add(f"- **`B14 / B16` Independent Arithmetic & Ewald Check:** Independent 3D Ewald (`eta=2.0`) gives `alpha_sc = {s_ew['alpha_sc_ewald_eta2']:.15f}`, closed-form `I_cube = {s_ew['i_cube_exact']:.15f}` (`diff = {s_ew['alpha_minus_icube']:.15f}`); raw `96^3` bracket 3-way decomposition max error = `{bm['b16_independent_arith_max_err_pp']:.4f} pp`, `160^3` 3-kernel `dt5` max arithmetic error = `{bm['b16_160_arith_max_err']:.2e}`.")
    add(f"- **`W8 / W10 / W7 / W12` Independent Spot-Checks:** All `27` `symplectic_3x3` runs have `max signed_E = {bw['w8_27run_max_signed_E']:.6e} < 0`, `max Gauss = {bw['w8_27run_max_gauss']:.3e}`, `max sinkN = {bw['w8_27run_max_sinkN']:.3e}`; active sub-volume `[25.5, 35.5] lam` `Px` error drops `{bw['w8_subvol_px_drop_E3p0']:.2f}x` (`E0=3.0`) and `{bw['w8_subvol_px_drop_E0p8']:.2f}x` (`E0=0.8`); all `10` recomputed `sc_kg_mobile` ratios give exact minimum `{bw['w10_10pair_min_ratio_exact']:.6f}x` (rounds to `384.90x`, max JSON diff `{bw['w10_10pair_max_ratio_arith_diff']:.2e}`); independent scratch `W7` lock-in gives `1.00 m_a` `gamma^2 = {s_w7['pure_1p00']['gamma2_drive']:.6f}` vs `1.03 m_a` `narrow = {100.0 * s_w7['detuned_1p03']['frac_narrow']:.5f}%`, `gamma^2 = {s_w7['detuned_1p03']['gamma2_drive']:.3e}` (separation `{s_w7['separation_ratio']:.2e}x`); `9/9` RICS max rel err = `{bw['w12_rics_9_max_rel_err']:.2e}`.")
    add(f"- **Dossier-vs-JSON Drift & Hygiene:** Drifted table rows across dossier (`AI 48k` / `BMain 96^3` / `18-file SHA`): `{ev['dossier_table_drifts']['ai_48k_table']} / {ev['dossier_table_drifts']['bmain_96_table']} / {ev['dossier_table_drifts']['sha_manifest_18_table']}`; banned hype hits across dossier + L1 + L2 + L3 = **`{hyg['total_hype_hits']}`**; `L6` self AST: **`{hyg['l6_self_dot_get_total']}` `.get()` calls**, **`{hyg['l6_self_hardcoded_verdicts']}` hardcoded gate verdicts**; all `7/7` scripts AST clean = `{hyg['ast_all_clean']}`.")
    add("")
    add("### 4.1 AST Audit Across All `7` Scripts (`L1–L6` + Dossier Builder)")
    add("")
    add("| Script (`astro-new-physics/`) | Total `.get()` | Silent Gate `.get()` Fallbacks | Hardcoded Gate Verdicts | AST Gate |")
    add("|---|---:|---:|---:|:---:|")
    for rec in data["ast_audit"]:
        add(
            f"| `{rec['relpath']}` | `{rec['n_dot_get_total']}` | `{rec['n_silent_gate_get_fallbacks']}` | "
            f"`{rec['n_hardcoded_gate_verdicts']}` | `{'PASS' if rec['ast_clean_gate'] else 'FAIL'}` |"
        )
    add("")
    add("### 4.2 Mandatory `3 / 3` In-Memory Negative-Control Corruption Self-Tests (Zero Disk Writes)")
    add("")
    add("| Control ID | In-Memory Corruption Injected | Baseline (`Overall / Track`) | Corrupted (`Overall / Track`) | Flipped `PASS/GO -> FAIL/PIVOT` |")
    add("|---|---|---:|---:|:---:|")
    for cid, c in nc["controls"].items():
        add(
            f"| `{cid}` | {c['injection']} | `{c['baseline_overall']} / {c['baseline_track_verdict']}` | "
            f"`{c['corrupted_overall']} / {c['corrupted_track_verdict']}` | `{'PASS' if c['flipped_pass_go_to_fail_pivot'] else 'FAIL'}` |"
        )
    add("")
    add(f"Post-negative-control cryptographic immutability verified across all `20 / 20` on-disk files: `zero_disk_writes_verified = {nc['zero_disk_writes_verified']}`.")
    add("")
    add("---")
    add("")
    add("## 5. Non-Blocking Surgical Polish List (For Journal Typesetting / Optional Pre-Submission Polish)")
    add("")
    for item in data["surgical_polish_items"]:
        add(f"- **[{item['track']}] ({item['severity']}):** {item['note']}")
    add("")
    add("---")
    add("")
    add("## 6. Complete `20 / 20` Verified On-Disk SHA-256 Artifact Receipts")
    add("")
    add("| # | Artifact Path (`astro-new-physics/`) | Size (B) | Exact 64-Hex SHA-256 | Verified |")
    add("|---:|---|---:|---|:---:|")
    for idx, rec in enumerate(data["sha256_verification_20"], 1):
        ok_flag = rec["sha_match"] and rec["size_match"]
        add(f"| `{idx}` | `{rec['relpath']}` | `{rec['actual_size_bytes']}` | `{rec['actual_sha256']}` | `{'PASS' if ok_flag else 'FAIL'}` |")
    add("")
    return "\n".join(lines) + "\n"


def main() -> None:
    t0 = time.perf_counter()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Load & strictly validate all JSON files (RFC-8259, finite)
    json_paths = {
        "manifest": ROOT / "synthesis" / "LEGACY_ALL3_CODEX_SUBMISSION_MANIFEST.json",
        "d1": ROOT / "track-A-hollow-gaia" / "round7_closeout" / "round7_ai_results.json",
        "d2": ROOT / "track-B-tidal-bosenova" / "round7_closeout" / "round7_bmain_results.json",
        "d3": ROOT / "track-B-tidal-bosenova" / "round6_bwild_closeout" / "round6_bwild_results.json",
        "d4_prearm": ROOT / "synthesis" / "legacy_round7_redteam" / "legacy_round7_redteam_prearm.json",
        "d4": ROOT / "synthesis" / "legacy_round7_redteam" / "legacy_round7_phase2_results.json",
        "d5": ROOT / "synthesis" / "legacy_round7_verifier" / "legacy_round7_verification_results.json",
    }
    loaded: dict[str, Any] = {}
    rfc_records: list[dict[str, Any]] = []
    for key, path in json_paths.items():
        obj, finite_ok, err = load_strict_json(path)
        loaded[key] = obj
        rfc_records.append(
            {
                "key": key,
                "relpath": str(path.relative_to(ROOT)).replace("\\", "/"),
                "strict_rfc8259_finite": finite_ok,
                "error": err,
            }
        )

    manifest = loaded["manifest"]

    # 2. Verify all 18 + 2 = 20 SHA-256 hashes & byte sizes
    sha_specs: list[tuple[str, int, str]] = [
        ("synthesis/LEGACY_ALL3_CODEX_SUBMISSION_DOSSIER.md", EXPECTED_DOSSIER_BYTES, EXPECTED_DOSSIER_SHA256),
        ("synthesis/LEGACY_ALL3_CODEX_SUBMISSION_MANIFEST.json", EXPECTED_MANIFEST_BYTES, EXPECTED_MANIFEST_SHA256),
    ]
    for art in manifest["artifacts"]:
        sha_specs.append((art["relpath"], int(art["size_bytes"]), str(art["sha256"])))

    sha_records: list[dict[str, Any]] = []
    pre_nc_hashes: dict[str, str] = {}
    for relpath, exp_sz, exp_sha in sha_specs:
        fp = ROOT / relpath
        act_sz = fp.stat().st_size if fp.is_file() else -1
        act_sha = sha256_file(fp) if fp.is_file() else ""
        pre_nc_hashes[relpath] = act_sha
        sha_records.append(
            {
                "relpath": relpath,
                "expected_size_bytes": exp_sz,
                "actual_size_bytes": act_sz,
                "expected_sha256": exp_sha,
                "actual_sha256": act_sha,
                "size_match": (act_sz == exp_sz),
                "sha_match": (act_sha == exp_sha and len(act_sha) == 64),
            }
        )

    # 3. Load Markdown texts
    dossier_md = (ROOT / "synthesis" / "LEGACY_ALL3_CODEX_SUBMISSION_DOSSIER.md").read_text(encoding="utf-8")
    l1_md = (ROOT / "track-A-hollow-gaia" / "round7_closeout" / "round7_ai_manuscript_closeout.md").read_text(encoding="utf-8")
    l2_md = (ROOT / "track-B-tidal-bosenova" / "round7_closeout" / "round7_bmain_closeout_report.md").read_text(encoding="utf-8")
    l3_md = (ROOT / "track-B-tidal-bosenova" / "round6_bwild_closeout" / "round6_bwild_report.md").read_text(encoding="utf-8")

    # 4. Run AST audit across all 7 scripts (L1..L5, dossier builder, L6 self)
    script_paths = [
        ROOT / "track-A-hollow-gaia" / "round7_closeout" / "round7_ai_verify.py",
        ROOT / "track-B-tidal-bosenova" / "round7_closeout" / "round7_bmain_gpu_closeout.py",
        ROOT / "track-B-tidal-bosenova" / "round6_bwild_closeout" / "round6_bwild_upgrade.py",
        ROOT / "synthesis" / "legacy_round7_redteam" / "legacy_round7_phase2_attack.py",
        ROOT / "synthesis" / "legacy_round7_verifier" / "legacy_round7_verify.py",
        ROOT / "synthesis" / "build_legacy_all3_dossier.py",
        Path(__file__).resolve(),
    ]
    ast_records = [audit_python_ast(sp) for sp in script_paths]

    # 5. Run clean-room independent mathematical spot-checks
    static_spots = compute_independent_static_spotchecks()

    # 6. Assemble in-memory bundle & evaluate clean baseline
    bundle = {
        "d1": loaded["d1"],
        "d2": loaded["d2"],
        "d3": loaded["d3"],
        "d4": loaded["d4"],
        "d5": loaded["d5"],
        "manifest": manifest,
        "dossier_md": dossier_md,
        "l1_md": l1_md,
        "l2_md": l2_md,
        "l3_md": l3_md,
        "sha_records": sha_records,
        "rfc_records": rfc_records,
        "ast_records": ast_records,
        "static_spots": static_spots,
    }
    baseline_eval = evaluate_audit_bundle(bundle)

    # 7. Execute mandatory 3/3 in-memory negative controls & re-verify zero disk writes
    nc_result = run_negative_controls(bundle, baseline_eval)
    post_nc_identical = all(sha256_file(ROOT / rp) == h_pre for rp, h_pre in pre_nc_hashes.items())
    nc_result["zero_disk_writes_verified"] = post_nc_identical
    nc_result["negative_controls_passed"] = (nc_result["all_3_flipped"] and post_nc_identical)

    # 8. Scientific value, first-kill-check v1.9.1 priority & Deletion Test matrix
    sci_value = [
        {
            "manuscript": "Paper A-I (Microlensing Identifiability Theory)",
            "priority_status": "QUALIFIED_FIRST (Global C^1 3-image Area-Closure mimic, all-branch non-axisymmetric jet invariance, unrestricted hollow-shell fold threshold delta_crit(xi), central-regularity grazing laws)",
            "journal_caliber": "*MNRAS* / *Physical Review D* (First Submission Priority)",
            "deletion_test": "Loses constructive proof that unresolved Area Closure cannot certify N_img=1 locally, all-branch non-axisymmetric jet non-identifiability for K>=2 images, exact global shell-edge fold criterion across all delta in (0,2), central-regularity transparent/grazing occultation polarity criteria (R_occ,0, unique rho_flip(Gamma)), and 48,001-node admissible confusion minima.",
        },
        {
            "manuscript": "Track B-Main (Local Tidal Stability & 3D Focusing Onset)",
            "priority_status": "QUALIFIED_FIRST (Ansatz-free local perturbative static tidal coefficient Delta M_c/M_c = 0.02166736 Tr(T^2)/6 with projected Hessian kernel + resolved 160^3 Madelung-HE high-frequency focusing ladder + mass-ratio Hill obstruction)",
            "journal_caliber": "*Physical Review D* (Second Submission Priority)",
            "deletion_test": "Loses the verified ansatz-free local perturbative static tidal coefficient, the resolved 160^3 Full-FP64 Madelung-HE standard-ramp high-frequency focusing ladder (FWHM>=6dx) separating Mathieu 25/128 q^2 from nonlinear onset timings, the mass-ratio-explicit Hill obstruction against binary-orbit Kapitza trapping, and quantitative Madelung-vs-truncation GPP Poisson diagnostics.",
        },
        {
            "manuscript": "Track B-Wild (1D Magnetized Overdense Plasma Transport & Hysteresis)",
            "priority_status": "NOT_FIRST for RSIT/multihysteresis (preempted by Cattani 2000, Tushentsov 2000, Kaplan 2010, Siminos 2012); QUALIFIED_FIRST for internally driven, compactly supported perpendicular Voigt O-mode magnetized mobile-density history separation & symplectic mask-free fluid-Maxwell-KG transport",
            "journal_caliber": "*Physics of Plasmas* / *Physical Review E* (Third Submission Priority; strictly NOT PRL/ApJL)",
            "deletion_test": "Loses the symplectic Boris-first + convex Rusanov + complete fluid-boundary-flux formulation removing forward-Euler Langmuir blowup, evidence that strong perpendicular Voigt guiding fields preserve ~16-22% transmission and 200-cycle driven history separation against mobile-density backreaction while omega_c=0 collapses >99%, phase-referenced lock-in separation proving broadband incoherent sub-cutoff transport, and unconfounded 0.00%-overlap vacuum inner-wall reflection tests.",
        },
    ]

    # 9. Non-blocking surgical polish list (genuine reviewer catches that do NOT block GO)
    polish_items = [
        {
            "track": "Paper A-I",
            "severity": "Minor LaTeX Polish",
            "note": "In Theorem 1B(2) Eq. (8), explicitly state that ||nabla nabla varphi||_{L^infty} denotes the supremum of the matrix operator (spectral) norm on R^2 so the global mean-value inequality holds cleanly without requiring convexity of V_j.",
        },
        {
            "track": "Track B-Main",
            "severity": "Minor Editorial Polish",
            "note": "In round7_bmain_closeout_report.md Sec. 2.4B, 1-decimal display of JSON 2-decimal values (19.05% -> 19.1%, 81.25% -> 81.2%) causes a harmless 0.05 pp double-rounding vs exact 83.33% / 19.05% / -2.38% (static) and 81.25% / 20.83% / -2.08% (AC6) in JSON and dossier; also harmonize [0.2937, 0.2984] vs [0.2938, 0.2984] in JSON correction_note, rename perturbed_reconverged_1e12 key in future archival schemas to reflect achieved res_eig=7.89e-10, and include formal 3D Coulomb-quadrature / Madelung references (Ewald 1921, Hockney & Eastwood 1988, Vico et al. 2016) in the PRD LaTeX draft.",
        },
        {
            "track": "Track B-Wild",
            "severity": "Minor Editorial Polish",
            "note": "In round6_bwild_report.md Sec. 2.2 (line 143), tighten wording 'reproduces Verifier A1 directly at contrast 14.33' to 'qualitatively reproduces Verifier A1's O(10) r5_euler collapse (14.33 vs A1's 23.27, identical to 11 digits in cycles 0-50 before chaotic divergence)'; add round6_bwild_upgrade.py and round6_bwild_results.json SHA-256 receipts to the report header for parity with L1/L2; and note in prose that the 114x local Px error drop applies to wc=0 E0=3.0 (while wc=0 E0=0.8 drops 44.0x) and the exact unrounded minimum sc_kg_mobile ratio is 384.8981x (rounding to 384.90x).",
        },
    ]

    wall_s = round(time.perf_counter() - t0, 2)
    now_utc = _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    payload = {
        "schema_version": "seat_l6_legacy_round7_final_audit_v1",
        "reviewer": "Seat L6 — Independent Scientific Value, Prior-Art & Strict Binary Final Reviewer",
        "utc_timestamp": now_utc,
        "hardware": "CPU-only, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2, CUDA_VISIBLE_DEVICES='', ZERO GPU",
        "runtime_sec": wall_s,
        "baseline_evaluation": baseline_eval,
        "negative_controls": nc_result,
        "independent_spotchecks": static_spots,
        "sha256_verification_20": sha_records,
        "rfc8259_verification": rfc_records,
        "ast_audit": ast_records,
        "scientific_value_and_priority": sci_value,
        "surgical_polish_items": polish_items,
    }

    # Write strict RFC-8259 JSON (allow_nan=False) and round-trip verify
    json_str = json.dumps(payload, indent=2, allow_nan=False) + "\n"
    OUT_JSON.write_text(json_str, encoding="utf-8", newline="\n")
    reloaded, rt_ok, rt_err = load_strict_json(OUT_JSON)
    if not rt_ok:
        raise RuntimeError(f"Round-trip strict JSON check failed: {rt_err}")

    script_sha = sha256_file(Path(__file__).resolve())
    json_sha = sha256_file(OUT_JSON)
    md_text = render_markdown_from_json(reloaded, script_sha, json_sha)

    # Zero-hype check on rendered L6 report itself
    self_hype = scan_hype(md_text)
    if self_hype:
        raise RuntimeError(f"Banned hype terms found in rendered L6 report: {self_hype}")

    OUT_MD.write_text(md_text, encoding="utf-8", newline="\n")
    md_sha = sha256_file(OUT_MD)

    print(f"L6 FINAL AUDIT COMPLETE ({wall_s:.2f} s)")
    print(f"  Overall: {reloaded['baseline_evaluation']['overall_verdict']} | Codex Gate: {reloaded['baseline_evaluation']['codex_submission_gate']}")
    print(f"  Paper A-I:    {reloaded['baseline_evaluation']['paper_ai_audit']['l6_zero_future_credit_score']}/100 ({reloaded['baseline_evaluation']['paper_ai_audit']['binary_verdict']})")
    print(f"  Track B-Main: {reloaded['baseline_evaluation']['track_bmain_audit']['l6_zero_future_credit_score']}/100 ({reloaded['baseline_evaluation']['track_bmain_audit']['binary_verdict']})")
    print(f"  Track B-Wild: {reloaded['baseline_evaluation']['track_bwild_audit']['l6_zero_future_credit_score']}/100 ({reloaded['baseline_evaluation']['track_bwild_audit']['binary_verdict']})")
    print(f"  Negative Controls: {reloaded['negative_controls']['n_flipped']}/{reloaded['negative_controls']['n_total']} flipped | zero_disk_writes={reloaded['negative_controls']['zero_disk_writes_verified']}")
    print(f"  PY   ({Path(__file__).stat().st_size} B): {script_sha}")
    print(f"  JSON ({OUT_JSON.stat().st_size} B): {json_sha}")
    print(f"  MD   ({OUT_MD.stat().st_size} B): {md_sha}")


if __name__ == "__main__":
    main()
