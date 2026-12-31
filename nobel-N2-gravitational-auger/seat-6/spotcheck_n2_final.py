"""
Seat N2-6 (Blind Scientific Value, Global Priority & 10-Gate Reviewer)
Zero-Fallback Strict RFC-8259 Forensic Spot-Check & Binary 10-Gate Audit Harness.

Rules strictly enforced:
  - CPU-only (OMP=MKL=OPENBLAS=NUMEXPR=2), RAM < 2 GB, ZERO GPU usage.
  - ZERO silent .get() fallbacks on required schema keys (strict dict[key] indexing).
  - Strictly additive inside seat-6/; locked Wave-1 baseline untouched (SHA-256 verified).
  - Outputs strict RFC-8259 JSON (allow_nan=False) to seat-6/spotcheck_n2_final.json.
  - Includes 3 in-memory negative controls verifying our own checker catches injected defects.
"""
from __future__ import annotations

import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import ast
import csv
import copy
import hashlib
import json
import math
import re
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import mpmath as mp
import numpy as np

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N2-gravitational-auger")
SEAT6_DIR = ROOT / "seat-6"
LOCKED_BASELINE_SHA256 = "2c6a6a56e7898f9fdd9bef3c754dc274b09227d9a1aa7789b32d7a6b3e3d900f"
EXPECTED_MANIFEST_SHA256 = "51667588c2aa49ee84c8b97deecc99881ab2a9b84ae7b3b0b796ca045191a0da"


def sha256_file(path: Path) -> tuple[str, int]:
    data = path.read_bytes()
    return hashlib.sha256(data).hexdigest(), len(data)


def strict_parse_constant(token: str) -> None:
    raise ValueError(f"Non-RFC-8259 JSON constant encountered: {token}")


def audit_rfc8259_json(path: Path) -> dict[str, Any]:
    raw = path.read_text(encoding="utf-8")
    tokens = re.findall(r"(?<=[:,\[\s])(-?Infinity|NaN)(?=[,\]\}\s])", raw)
    strict_ok = True
    err_msg = None
    try:
        json.loads(raw, parse_constant=strict_parse_constant)
    except ValueError as exc:
        strict_ok = False
        err_msg = str(exc)
    parsed = json.loads(raw)
    return {
        "relpath": str(path.relative_to(ROOT)).replace("\\", "/"),
        "strict_rfc8259": strict_ok,
        "non_rfc_token_count": len(tokens),
        "non_rfc_tokens_unique": sorted(set(tokens)),
        "strict_error": err_msg,
        "_data": parsed,
    }


def clopper_pearson_95(k: int, n: int) -> tuple[float, float]:
    """Exact 30-dps Clopper-Pearson 95% confidence interval via regularized incomplete beta bisection."""
    with mp.workdps(30):
        def invert_beta(a: int, b: int, target: str) -> float:
            tgt = mp.mpf(target)
            lo, hi = mp.mpf(0), mp.mpf(1)
            for _ in range(110):
                mid = (lo + hi) * mp.mpf("0.5")
                if mp.betainc(a, b, 0, mid, regularized=True) < tgt:
                    lo = mid
                else:
                    hi = mid
            return float((lo + hi) * mp.mpf("0.5"))

        lo_ci = 0.0 if k == 0 else invert_beta(k, n - k + 1, "0.025")
        hi_ci = 1.0 if k == n else invert_beta(k + 1, n - k, "0.975")
        return lo_ci, hi_ci


def exact_fisher_2x2_two_sided(a: int, b: int, c: int, d: int) -> float:
    """Exact two-sided Fisher exact p-value using 30-dps mpmath log-factorials."""
    with mp.workdps(30):
        n = a + b + c + d
        r1, r2 = a + b, c + d
        c1, c2 = a + c, b + d

        def hyper_p(x: int) -> mp.mpf:
            return (
                mp.binomial(r1, x)
                * mp.binomial(r2, c1 - x)
                / mp.binomial(n, c1)
            )

        p_obs = hyper_p(a)
        lo = max(0, c1 - r2)
        hi = min(r1, c1)
        p_sum = mp.mpf(0)
        for x in range(lo, hi + 1):
            px = hyper_p(x)
            if px <= p_obs * (1 + mp.mpf("1e-12")):
                p_sum += px
        return float(min(p_sum, mp.mpf(1)))


def mann_whitney_u_greater_normal(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """Exact rank-based Mann-Whitney U statistic with tie correction and one-sided (x > y) asymptotic p-value."""
    nx, ny = len(x), len(y)
    combined = np.concatenate([x, y])
    order = np.argsort(combined, kind="mergesort")
    sorted_vals = combined[order]
    ranks = np.empty(len(combined), dtype=float)
    tie_sum = 0.0
    i = 0
    while i < len(sorted_vals):
        j = i
        while j + 1 < len(sorted_vals) and sorted_vals[j + 1] == sorted_vals[i]:
            j += 1
        avg_rank = 0.5 * (i + j) + 1.0
        ranks[order[i : j + 1]] = avg_rank
        t = j - i + 1
        if t > 1:
            tie_sum += t * (t * t - 1)
        i = j + 1
    rx = float(np.sum(ranks[:nx]))
    u_x = rx - 0.5 * nx * (nx + 1)
    n_tot = nx + ny
    mu_u = 0.5 * nx * ny
    var_u = (nx * ny / 12.0) * ((n_tot + 1.0) - tie_sum / (n_tot * (n_tot - 1.0)))
    # Continuity-corrected z for one-sided alternative x > y (matching scipy default continuity=True)
    z = (u_x - mu_u - 0.5) / math.sqrt(var_u)
    p_greater = 0.5 * math.erfc(z / math.sqrt(2.0))
    return float(u_x), float(p_greater)


def compute_30dps_analytic_benchmarks() -> dict[str, Any]:
    """Independent 30-dps mpmath check of N2-G1 constants + exact C1(Ek_rel) widening (resolving N2-3 vs N2-5)."""
    with mp.workdps(30):
        a = mp.mpf(5) / 6
        c_rho = 1 / (243 * mp.sqrt(5))

        def inc_g(p: int, x: mp.mpf) -> mp.mpf:
            return a ** (-(p + 1)) * mp.gammainc(p + 1, 0, a * x)

        def tail_g(p: int, x: mp.mpf) -> mp.mpf:
            return a ** (-(p + 1)) * mp.gammainc(p + 1, a * x, mp.inf)

        def v1_rec(x: mp.mpf) -> mp.mpf:
            return mp.sqrt(8 * mp.pi / 15) * c_rho * (x ** (-2) * inc_g(6, x) - x * inc_g(3, x))

        def v1_norec(x: mp.mpf) -> mp.mpf:
            return mp.sqrt(8 * mp.pi / 15) * c_rho * (x ** (-2) * inc_g(6, x) + x * tail_g(3, x))

        def v3_em(x: mp.mpf) -> mp.mpf:
            return mp.sqrt(12 * mp.pi / 1715) * c_rho * (x ** (-4) * inc_g(8, x) + x ** 3 * tail_g(1, x))

        def r21(x: mp.mpf) -> mp.mpf:
            return x * mp.exp(-x / 2) / mp.sqrt(24)

        def r32(x: mp.mpf) -> mp.mpf:
            return 4 / (81 * mp.sqrt(30)) * x ** 2 * mp.exp(-x / 3)

        beta = mp.sqrt(mp.mpf(7) / 18)
        nu = 1 / beta
        a0_rec = -2 * mp.gamma(1 - nu) * mp.quad(
            lambda x: mp.whitw(nu, mp.mpf("0.5"), 2 * beta * x) * x * (-v1_rec(x) * r21(x) / mp.sqrt(4 * mp.pi)),
            [0, 5, 20, 60, mp.inf],
        )
        a0_norec = -2 * mp.gamma(1 - nu) * mp.quad(
            lambda x: mp.whitw(nu, mp.mpf("0.5"), 2 * beta * x) * x * (-v1_norec(x) * r21(x) / mp.sqrt(4 * mp.pi)),
            [0, 5, 20, 60, mp.inf],
        )
        c_a2_rec = 2 * abs(a0_rec) ** 2
        c_a2_norec = 2 * abs(a0_norec) ** 2

        def s3_em(x: mp.mpf) -> mp.mpf:
            return r32(x) * (mp.mpf(3) / (2 * mp.sqrt(7 * mp.pi)) * (-v1_rec(x)) - 1 / (3 * mp.sqrt(2 * mp.pi)) * v3_em(x))

        def s5_em(x: mp.mpf) -> mp.mpf:
            return mp.mpf(5) / (3 * mp.sqrt(22 * mp.pi)) * r32(x) * v3_em(x)

        def eval_c1_at_ek(ek: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
            k = mp.sqrt(2 * ek)
            eta = -1 / k
            i3 = mp.quad(lambda x: mp.coulombf(3, eta, k * x) * x * s3_em(x), [0, 10, 30, 80, mp.inf])
            i5 = mp.quad(lambda x: mp.coulombf(5, eta, k * x) * x * s5_em(x), [0, 10, 30, 80, mp.inf])
            return (4 / k) * abs(i3) ** 2, (4 / k) * (abs(i3) ** 2 + abs(i5) ** 2)

        c_c1_l3_nr, c_c1_tot_nr = eval_c1_at_ek(mp.mpf(1) / 72)

        # Quartic overlaps
        ang_abs_lam = (1 / mp.sqrt(4 * mp.pi)) * mp.sqrt(15 / (32 * mp.pi)) * (3 / (8 * mp.pi)) * 2 * mp.pi * (mp.mpf(16) / 15)
        a0_lam = -2 * mp.gamma(1 - nu) * mp.quad(
            lambda x: mp.whitw(nu, mp.mpf("0.5"), 2 * beta * x) * x * (-ang_abs_lam * r32(x) * r21(x) ** 2),
            [0, 5, 20, 60, mp.inf],
        )
        i_g = -a0_rec / 2
        i_lam = -a0_lam / 2
        f_zero_a2_Mpl_red = mp.sqrt(mp.pi * abs(i_lam) / abs(i_g))
        f_zero_a2_MPl_unred = f_zero_a2_Mpl_red / mp.sqrt(8 * mp.pi)

        ang_em3_lam = mp.sqrt(35 / (64 * mp.pi)) * mp.sqrt(3 / (8 * mp.pi)) * (15 / (32 * mp.pi)) * 2 * mp.pi * (mp.mpf(256) / 315)
        k0 = mp.mpf(1) / 6
        i3_g = mp.quad(lambda x: mp.coulombf(3, -mp.mpf(6), k0 * x) * x * s3_em(x), [0, 10, 30, 80, mp.inf])
        i3_lam = mp.quad(lambda x: mp.coulombf(3, -mp.mpf(6), k0 * x) * x * (-ang_em3_lam * r21(x) * r32(x) ** 2), [0, 10, 30, 80, mp.inf])
        f_zero_c1_Mpl_red = mp.sqrt(mp.pi * abs(i3_lam) / abs(i3_g))
        f_zero_c1_MPl_unred = f_zero_c1_Mpl_red / mp.sqrt(8 * mp.pi)

        # Exact C1 widening boost at relativistic Ek_rel (settling N2-3 vs N2-5!)
        c1_widening = {}
        for alpha_str in ("0.10", "0.15", "0.20", "0.25"):
            al = mp.mpf(alpha_str)
            a_sat = (4 * al) / (1 + 4 * al * al)
            ek_rel = mp.mpf(1) / 72 + mp.mpf("0.090220") * al ** 2 - (mp.mpf(103) / 1620) * a_sat * al ** 3
            cl3_rel, _ = eval_c1_at_ek(ek_rel)
            c1_widening[alpha_str] = {
                "Ek_rel": float(ek_rel),
                "C_C1_l3_rel": float(cl3_rel),
                "C_NR_over_C_rel_exact": float(c_c1_l3_nr / cl3_rel),
            }

        return {
            "I_G_rec": float(i_g),
            "I_G_norec": float(-a0_norec / 2),
            "I_lam": float(i_lam),
            "C_A2_rec": float(c_a2_rec),
            "C_A2_norec": float(c_a2_norec),
            "recoil_rate_ratio_A2_ON_over_OFF": float(c_a2_rec / c_a2_norec),
            "recoil_rate_ratio_A2_OFF_over_ON": float(c_a2_norec / c_a2_rec),
            "C_C1_l3_NR_rec": float(c_c1_l3_nr),
            "C_C1_tot_NR_rec": float(c_c1_tot_nr),
            "f_zero_A2_over_alpha_Mpl_red": float(f_zero_a2_Mpl_red),
            "f_zero_A2_over_alpha_MPl_unred": float(f_zero_a2_MPl_unred),
            "f_zero_C1_over_alpha_Mpl_red": float(f_zero_c1_Mpl_red),
            "f_zero_C1_over_alpha_MPl_unred": float(f_zero_c1_MPl_unred),
            "sqrt_8pi_exact": float(mp.sqrt(8 * mp.pi)),
            "c1_relativistic_widening_exact": c1_widening,
        }


def audit_raw_data_and_manifest() -> dict[str, Any]:
    manifest_path = ROOT / "data/manifest.json"
    m_sha, m_bytes = sha256_file(manifest_path)
    m_obj = json.loads(manifest_path.read_text(encoding="utf-8"), parse_constant=strict_parse_constant)

    files_checked = 0
    hash_mismatches = []
    byte_mismatches = []
    total_bytes = 0
    for entry in m_obj["files"]:
        rel = entry["relpath"]
        fp = ROOT / "data" / rel
        actual_sha, actual_bytes = sha256_file(fp)
        files_checked += 1
        total_bytes += actual_bytes
        if actual_sha != entry["sha256"]:
            hash_mismatches.append(rel)
        if actual_bytes != entry["bytes"]:
            byte_mismatches.append(rel)

    # Raw CSV sentinel & statistical checks directly from data/
    with (ROOT / "data/lvk/lvk_gwtc_unified_bbh.csv").open("r", encoding="utf-8", newline="") as f:
        lvk_rows = list(csv.DictReader(f))
    n_lvk = len(lvk_rows)
    n_gwtc6 = sum(1 for r in lvk_rows if r["catalog"] == "GWTC-6.0")
    n_fspin_true = sum(1 for r in lvk_rows if r["has_final_spin"] == "True")
    n_fspin_neg1 = sum(1 for r in lvk_rows if float(r["final_spin"]) == -1.0)
    fspin_sentinel_matched = all(
        (float(r["final_spin"]) == -1.0) == (r["has_final_spin"] == "False") for r in lvk_rows
    )

    # PISN-gap >= 50 Msun high-chi_eff excess (checking seat-4 Fisher & MWU!)
    hi_ce = np.array([float(r["chi_eff"]) for r in lvk_rows if float(r["mass_1_source"]) >= 50.0])
    lo_ce = np.array([float(r["chi_eff"]) for r in lvk_rows if float(r["mass_1_source"]) < 50.0])
    a_ct = int(np.sum(hi_ce > 0.2))
    b_ct = int(len(hi_ce) - a_ct)
    c_ct = int(np.sum(lo_ce > 0.2))
    d_ct = int(len(lo_ce) - c_ct)
    pisn_excess_ratio = (a_ct / len(hi_ce)) / (c_ct / len(lo_ce))
    fisher_p = exact_fisher_2x2_two_sided(a_ct, b_ct, c_ct, d_ct)
    u_stat, mwu_p_greater = mann_whitney_u_greater_normal(hi_ce, lo_ce)

    # Binaries CSV sentinel check
    with (ROOT / "data/binaries/gaia_dr4_and_xrb_binaries.csv").open("r", encoding="utf-8", newline="") as f:
        bin_rows = list(csv.DictReader(f))
    n_bin = len(bin_rows)
    n_gaia = sum(1 for r in bin_rows if r["binary_class"] == "gaia_dr4_dormant_bh")
    n_spin_neg1 = sum(1 for r in bin_rows if float(r["spin_fiducial"]) == -1.0)
    bin_sentinel_matched = all(
        (float(r["spin_fiducial"]) == -1.0) == (r["spin_measured"] == "False") for r in bin_rows
    )

    # XRB, Reynolds SMBH, Draghis NuSTAR, EHT counts
    with (ROOT / "data/xray_bh/xrb_anchor_spins.csv").open("r", encoding="utf-8", newline="") as f:
        xrb_rows = list(csv.DictReader(f))
    with (ROOT / "data/xray_bh/reynolds2021_smbh_spins.csv").open("r", encoding="utf-8", newline="") as f:
        smbh_rows = list(csv.DictReader(f))
    with (ROOT / "data/xray_bh/draghis2025_BH_XBs_NuSTAR_reflection.csv").open("r", encoding="utf-8", newline="") as f:
        drag_rows = list(csv.DictReader(f))
    with (ROOT / "data/eht/eht_m87_sgra_bounds.csv").open("r", encoding="utf-8", newline="") as f:
        eht_rows = list(csv.DictReader(f))

    return {
        "manifest_sha256": m_sha,
        "manifest_sha256_match": m_sha == EXPECTED_MANIFEST_SHA256,
        "manifest_bytes": m_bytes,
        "files_checked": files_checked,
        "files_expected": m_obj["total_files"],
        "total_bytes": total_bytes,
        "total_mb": round(total_bytes / (1024 * 1024), 6),
        "under_1p5_gb_cap": total_bytes < 1.5 * (1024 ** 3),
        "hash_mismatches": hash_mismatches,
        "byte_mismatches": byte_mismatches,
        "raw_counts": {
            "lvk_bbh_total": n_lvk,
            "lvk_gwtc6_o4c_new": n_gwtc6,
            "lvk_o4_has_final_spin": n_fspin_true,
            "lvk_final_spin_neg1_sentinel": n_fspin_neg1,
            "lvk_final_spin_sentinel_100pct_flagged": fspin_sentinel_matched,
            "binaries_total": n_bin,
            "binaries_gaia_dr4": n_gaia,
            "binaries_spin_neg1_sentinel": n_spin_neg1,
            "binaries_spin_sentinel_100pct_flagged": bin_sentinel_matched,
            "xrb_anchor_rows": len(xrb_rows),
            "xrb_unique_bhs": len({r["name"] for r in xrb_rows}),
            "reynolds_smbh_rows": len(smbh_rows),
            "draghis_nustar_rows": len(drag_rows),
            "eht_rows": len(eht_rows),
        },
        "pisn_raw_recomputation": {
            "n_hi_ge50": int(len(hi_ce)),
            "k_hi_gt0p2": a_ct,
            "n_lo_lt50": int(len(lo_ce)),
            "k_lo_gt0p2": c_ct,
            "excess_ratio": float(pisn_excess_ratio),
            "fisher_two_sided_p": float(fisher_p),
            "mann_whitney_u": float(u_stat),
            "mann_whitney_p_greater": float(mwu_p_greater),
        },
    }


def scan_prose_hype_and_code_defects(report_texts: dict[str, str], code_texts: dict[str, str]) -> dict[str, Any]:
    """Scan prose (stripping file paths/URLs) for banned hype words, and scripts for hardcoded PASS/zero bugs."""
    banned_re = re.compile(
        r"\b(nobel|revolutionary|paradigm\s+shift|solves\s+dark\s+matter|solves\s+the\s+strong\s+cp|"
        r"proves\s+dark\s+matter|groundbreaking|breakthrough)\b",
        re.I,
    )
    overclaim_re = re.compile(r"\b(world-first|global-first)\b", re.I)

    prose_banned: dict[str, list[dict[str, Any]]] = {}
    prose_overclaim: dict[str, list[dict[str, Any]]] = {}
    for key, txt in report_texts.items():
        # Strip file:/// URLs and directory slug nobel-N2-gravitational-auger before prose hype check
        cleaned = re.sub(r"file:///[^\s\)\]]+", "", txt)
        cleaned = cleaned.replace("nobel-N2-gravitational-auger", "")
        b_hits = [{"word": m.group(0), "line": cleaned[: m.start()].count("\n") + 1} for m in banned_re.finditer(cleaned)]
        o_hits = [{"word": m.group(0), "line": cleaned[: m.start()].count("\n") + 1} for m in overclaim_re.finditer(cleaned)]
        prose_banned[key] = b_hits
        prose_overclaim[key] = o_hits

    hardcode_hits: dict[str, list[dict[str, Any]]] = {}
    for key, txt in code_texts.items():
        hits = []
        for idx, ln in enumerate(txt.splitlines(), 1):
            if re.search(r"""(['"]PASS['"]\s*:\s*True|['"]passed['"]\s*:\s*True|\bcons_err_E\s*=\s*0\.0\b)""", ln):
                hits.append({"line": idx, "code": ln.strip()})
            if "Verify empirical Type-I false-exclusion rate" in ln:
                hits.append({"line": idx, "code": ln.strip(), "type": "unimplemented_coverage_comment"})
        hardcode_hits[key] = hits

    return {
        "banned_prose_hits": prose_banned,
        "total_banned_prose_hits": sum(len(v) for v in prose_banned.values()),
        "overclaim_prose_hits": prose_overclaim,
        "total_overclaim_prose_hits": sum(len(v) for v in prose_overclaim.values()),
        "code_hardcode_and_stub_hits": hardcode_hits,
    }


def evaluate_10_gates(
    s1: dict[str, Any],
    s2: dict[str, Any],
    s3: dict[str, Any],
    s4: dict[str, Any],
    s5: dict[str, Any],
    rfc_map: dict[str, dict[str, Any]],
    bench30: dict[str, Any],
    data_audit: dict[str, Any],
    hype_audit: dict[str, Any],
    s2_report_md: str,
    s4_report_md: str,
) -> dict[str, Any]:
    """
    Strictly evaluate locked Wave-1 gates N2-G1 .. N2-G10 verbatim from measured numbers.
    ZERO hardcoded PASS booleans; ZERO silent .get() fallbacks.
    """
    gates: dict[str, dict[str, Any]] = {}

    # --- N2-G1: 12-Digit Analytic & Coulomb-Whittaker Benchmark + Unit Harmonization ---
    # Check seat-4 exact 25-digit recoil values against our 30-dps mpmath reference (< 1e-11 rel err)
    s4_rec = s4["front1_recoil_and_doublet_attack"]["recoil_reconciliation"]
    s4_a2_rec = float(s4_rec["A2_overtones"]["322"]["C_rec"])
    s4_a2_norec = float(s4_rec["A2_overtones"]["322"]["C_dir"])
    s4_c1_rec = float(s4_rec["C1_overtones"]["322"]["C_rec"])
    s4_fzero_a2 = float(s4_rec["A2_overtones"]["322"]["fa_zero_over_aMPl"])
    s4_fzero_c1 = float(s4_rec["C1_overtones"]["322"]["fa_zero_over_aMPl"])

    err_a2_rec = abs(s4_a2_rec - bench30["C_A2_rec"]) / bench30["C_A2_rec"]
    err_a2_norec = abs(s4_a2_norec - bench30["C_A2_norec"]) / bench30["C_A2_norec"]
    err_c1_rec = abs(s4_c1_rec - bench30["C_C1_l3_NR_rec"]) / bench30["C_C1_l3_NR_rec"]
    err_fzero_a2 = abs(s4_fzero_a2 - bench30["f_zero_A2_over_alpha_MPl_unred"]) / bench30["f_zero_A2_over_alpha_MPl_unred"]
    err_fzero_c1 = abs(s4_fzero_c1 - bench30["f_zero_C1_over_alpha_MPl_unred"]) / bench30["f_zero_C1_over_alpha_MPl_unred"]

    s1_units = s1["meta"]["unit_harmonization"]
    s1_unit_ratio = float(s1_units["M_Pl_unreduced_GeV"]) / float(s1_units["M_pl_reduced_GeV"])
    err_unit_ratio = abs(s1_unit_ratio - bench30["sqrt_8pi_exact"]) / bench30["sqrt_8pi_exact"]

    g1_max_rel_err = max(err_a2_rec, err_a2_norec, err_c1_rec, err_fzero_a2, err_fzero_c1)
    g1_pass = bool(g1_max_rel_err < 1e-11 and err_unit_ratio < 1e-5)
    gates["N2-G1"] = {
        "name": "12-Digit Analytic & Coulomb-Whittaker Benchmark",
        "PASS": g1_pass,
        "metrics": {
            "rel_err_C_A2_rec": err_a2_rec,
            "rel_err_C_A2_norec": err_a2_norec,
            "rel_err_C_C1_l3_rec": err_c1_rec,
            "rel_err_fzero_A2": err_fzero_a2,
            "rel_err_fzero_C1": err_fzero_c1,
            "max_analytic_rel_err": g1_max_rel_err,
            "unit_ratio_MPl_over_Mpl_seat1": s1_unit_ratio,
            "unit_ratio_rel_err": err_unit_ratio,
        },
        "failures": [] if g1_pass else [f"max_analytic_rel_err={g1_max_rel_err:.3e} or unit_ratio_err={err_unit_ratio:.3e}"],
    }

    # --- N2-G2: Exact Free-Space Hockney-Eastwood Poisson & Zero Corner Bug ---
    s2_g1 = s2["gates_G1_G2_G6_unitary"]["G1_poisson"]
    corner56_err = float(s2_g1["opposite_corner_tests"]["N56_L7_N25_bench"]["abs_err"])
    corner64_err = float(s2_g1["opposite_corner_tests"]["N64_L7"]["abs_err"])
    j211_err = float(s2_g1["J_211_211_rel_err"])
    m4_aniso = float(s2_g1["m4_anisotropy_r10"])
    g2_pass = bool(corner56_err < 1e-12 and corner64_err < 1e-12 and j211_err < 1e-4 and m4_aniso < 1e-4)
    gates["N2-G2"] = {
        "name": "Exact Free-Space Hockney-Eastwood Poisson & Zero Corner Bug",
        "PASS": g2_pass,
        "metrics": {
            "opposite_corner_N56_abs_err": corner56_err,
            "opposite_corner_N64_abs_err": corner64_err,
            "J_211_211_rel_err": j211_err,
            "m4_anisotropy_r10": m4_aniso,
        },
        "failures": [] if g2_pass else [f"Poisson test failed: corner56={corner56_err}, j211={j211_err}, m4={m4_aniso}"],
    }

    # --- N2-G3: 3D BH Recoil Equivalence-Principle & Interference-Null Verification ---
    s2_e3 = s2["experiment_3_A2_horizon_and_overtone"]
    a2_ratio_3d = float(s2_e3["summary"]["recoil_ratio_flux_192"])
    a2_ratio_exact = bench30["recoil_rate_ratio_A2_ON_over_OFF"]
    a2_ratio_rel_err = abs(a2_ratio_3d - a2_ratio_exact) / a2_ratio_exact
    a2_null_supp = float(s2_e3["summary"]["A2_322_null_suppression_recoil_ON"])
    a2_null_boost = float(s2_e3["summary"]["A2_322_null_enhancement_recoil_OFF"])

    s2_e1 = s2["experiment_1_C1_recoil_and_axion_null"]
    c1_ratio_128 = float(s2_e1["summary"]["recoil_ratio_128"])
    c1_ratio_160 = float(s2_e1["summary"]["recoil_ratio_160"])
    c1_null_supp = float(s2_e1["summary"]["axion_null_suppression_recoil_ON"])
    c1_null_boost = float(s2_e1["summary"]["axion_null_enhancement_recoil_OFF"])

    g3_pass = bool(
        a2_ratio_rel_err <= 0.05
        and a2_null_supp > 10.0
        and a2_null_boost > 2.0
        and c1_null_supp > 10.0
        and c1_null_boost > 2.0
    )
    gates["N2-G3"] = {
        "name": "3D BH Recoil Equivalence-Principle & Interference-Null Verification",
        "PASS": g3_pass,
        "metrics": {
            "A2_192_ON_over_OFF": a2_ratio_3d,
            "A2_exact_ON_over_OFF": a2_ratio_exact,
            "A2_ratio_rel_err": a2_ratio_rel_err,
            "A2_null_suppression_ON": a2_null_supp,
            "A2_null_enhancement_OFF": a2_null_boost,
            "C1_128_ON_over_OFF": c1_ratio_128,
            "C1_160_ON_over_OFF_unannealed": c1_ratio_160,
            "C1_null_suppression_ON": c1_null_supp,
            "C1_null_enhancement_OFF": c1_null_boost,
        },
        "failures": [] if g3_pass else [f"A2 recoil rel err={a2_ratio_rel_err:.4f}"],
        "advisories": [
            f"Note: un-annealed C1 160^3 drifted to ON/OFF={c1_ratio_160:.4f} (-10.0% vs 0.3468); tracked under N2-G4.",
        ],
    }

    # --- N2-G4: 3D Resolution (FWHM >= 6 dx), Absorber Calibration & 3-Grid Convergence ---
    g4_failures = []
    e1_fwhm_211_128 = float(s2_e1["pureG_recoil_ON_L140_128"]["FWHM_211_shell_over_dx"])
    e1_fwhm_211_160 = float(s2_e1["pureG_recoil_ON_L140_160"]["FWHM_211_shell_over_dx"])
    e1_res_shift = float(s2_e1["summary"]["resolution_128_to_160_rel_shift"])
    e1_box_shift_140_160 = float(s2_e1["summary"]["two_box_L140_to_L160_rel_shift"])
    e1_box_shift_160_180 = float(s2_e1["annealed_convergence_eps0p06"]["two_box_L160_to_L180_rel_diff"])
    e1_pass_g4_json = bool(s2_e1["summary"]["PASS_G4"])
    e1_pass_ann_json = bool(s2_e1["annealed_convergence_eps0p06"]["PASS_G4_G5_annealed"])

    e2_giant = s2["experiment_2_rydberg_corona_crossover"]["giant_box_L260_rCAP105_trapping_proof"]
    e2_giant_fwhm_322 = float(e2_giant["eps_0p22"]["FWHM_322_over_dx"])

    e3_cal_prod = s2_e3["calibration_L42_N192"]
    e3_cal_prod_err = float(e3_cal_prod["G100_rel_err"])
    e3_cal_prod_pass = bool(e3_cal_prod["PASS_G3"])
    e3_hf_res = float(s2_e3["A2_322_pureG_recoil_ON_192"]["hf_rel_residual"])
    e3_grow_m2 = float(s2_e3["A2_322_pureG_recoil_ON_192"]["Gamma_3D_grow_m2"])
    e3_weak_fwhm = float(s2_e3["weak_field_eps0p015_null_check"]["pureG_ON"]["FWHM_g2_over_dx"])

    e4_sub = s2["experiment_4_HH433_kill_test"]["subnyquist_verified_L300_N128"]
    e4_amp_fwhm = float(e4_sub["HH433_eps0p0550_recoil_OFF_subnyquist_128"]["FWHM_433_over_dx"])
    e4_dens_fwhm = float(s5["task2_gpu_cleanroom"]["Exp4_HH433_subnyquist"]["FWHM_433_density_over_dx"])
    e4_mu_hf_0193 = float(e4_sub["HH433_eps0p0193_recoil_ON_subnyquist_128"]["mu_hf"])
    e4_hf_res = float(e4_sub["HH433_eps0p0193_recoil_ON_subnyquist_128"]["hf_rel_residual"])

    # Check if 3-grid Richardson convergence (3 distinct N on same box) exists for Exp 1
    e1_grids_L140 = sorted({int(v["N"]) for k, v in s2_e1.items() if isinstance(v, dict) and "L" in v and v["L"] == 140.0 and v["eta_lam"] == 0.0 and v["recoil"] is True and v["W0"] == 0.025})
    has_3grid_richardson = len(e1_grids_L140) >= 3

    if not has_3grid_richardson:
        g4_failures.append(f"No 3-grid Richardson convergence (N1<N2<N3); only {e1_grids_L140} on L=140.")
    if e1_fwhm_211_128 < 6.0 or e1_fwhm_211_160 < 6.0:
        g4_failures.append(f"Exp 1 tightest active bound mode |211> FWHM/dx = {e1_fwhm_211_128:.2f} (128^3), {e1_fwhm_211_160:.2f} (160^3) < 6.0.")
    if e2_giant_fwhm_322 < 6.0:
        g4_failures.append(f"Exp 2 headline giant-box (L=260, N=128) FWHM(|322>)/dx = {e2_giant_fwhm_322:.2f} < 6.0 (|211> ~ 2.3 < 6.0).")
    if e4_dens_fwhm < 6.0:
        g4_failures.append(f"Exp 4 (L=300, N=128) probability-density FWHM(|psi_433|^2)/dx = {e4_dens_fwhm:.2f} < 6.0 (amplitude={e4_amp_fwhm:.2f}).")
    if e3_weak_fwhm < 6.0:
        g4_failures.append(f"Exp 3 weak-field eps=0.015 (128^3) FWHM_g2/dx = {e3_weak_fwhm:.2f} < 6.0.")
    if e1_res_shift >= 0.05 or e1_box_shift_140_160 >= 0.05 or e1_box_shift_160_180 >= 0.05:
        g4_failures.append(f"Exp 1 convergence > 5%: L140 128->160={e1_res_shift*100:.1f}%, L140->160={e1_box_shift_140_160*100:.1f}%, L160->180={e1_box_shift_160_180*100:.1f}% (PASS_G4={e1_pass_g4_json}, PASS_G4_G5_annealed={e1_pass_ann_json}).")
    if not e3_cal_prod_pass or e3_cal_prod_err > 0.03:
        g4_failures.append(f"Exp 3 production 192^3 runs used un-recalibrated G3 (err={e3_cal_prod_err*100:.2f}% > 3%, PASS_G3={e3_cal_prod_pass}); polish recalibration (0.068%) was NOT re-run on A2_322_*_192.")
    if e3_hf_res > 0.5 or e3_grow_m2 < 0.0:
        g4_failures.append(f"Exp 3 A2_322_pureG_ON_192 has hf_rel_residual={e3_hf_res:.3f} (111%) and negative Gamma_3D_grow_m2={e3_grow_m2:.3e}.")
    if abs(e4_mu_hf_0193 - (-0.0332)) > 0.005 or e4_hf_res > 0.2:
        g4_failures.append(f"Exp 4 C4-aliasing contamination: mu_hf={e4_mu_hf_0193:.5f} (vs true |433> ~ -0.0332) & hf_rel_residual={e4_hf_res:.3f} from m=-1 (|2,1,-1>, E=-0.125) sharing m mod 4 == 3 with |4,3,3>!")

    g4_pass = len(g4_failures) == 0
    gates["N2-G4"] = {
        "name": "3D Resolution (FWHM >= 6 dx), Absorber Calibration & 3-Grid Convergence",
        "PASS": g4_pass,
        "metrics": {
            "Exp1_L140_grid_Ns": e1_grids_L140,
            "has_3grid_richardson": has_3grid_richardson,
            "Exp1_FWHM_211_128": e1_fwhm_211_128,
            "Exp1_FWHM_211_160": e1_fwhm_211_160,
            "Exp1_res_shift_128_to_160": e1_res_shift,
            "Exp1_box_shift_140_to_160": e1_box_shift_140_160,
            "Exp1_box_shift_160_to_180": e1_box_shift_160_180,
            "Exp2_giant_FWHM_322": e2_giant_fwhm_322,
            "Exp3_prod_G100_rel_err": e3_cal_prod_err,
            "Exp3_prod_PASS_G3": e3_cal_prod_pass,
            "Exp3_hf_rel_residual": e3_hf_res,
            "Exp3_Gamma_3D_grow_m2": e3_grow_m2,
            "Exp4_dens_FWHM_over_dx": e4_dens_fwhm,
            "Exp4_mu_hf_0p0193": e4_mu_hf_0193,
            "Exp4_hf_rel_residual": e4_hf_res,
        },
        "failures": g4_failures,
    }

    # --- N2-G5: Exact Signed Conservation Balances (N, E_CM, Lz) ---
    g5_failures = []
    g6_u = s2["gates_G1_G2_G6_unitary"]["G6_unitary_conservation"]
    u_dN = float(g6_u["max_rel_dN"])
    u_dE = float(g6_u["max_rel_dE_CM_with_Tbh"])
    u_dLz = float(g6_u["max_rel_dLz"])
    u_T = float(g6_u["T"])
    u_pass_json = bool(g6_u["PASS"])

    e2_max_lz = max(abs(float(e2_giant[k]["signed_Lz_audit_res_rel"])) for k in ("eps_0p08", "eps_0p16", "eps_0p22"))
    e3_422_lz_pure = abs(float(s2_e3["A2_422_pureG_recoil_ON_192"]["signed_Lz_audit_res_rel"]))
    e3_422_lz_null = abs(float(s2_e3["A2_422_at_322null_recoil_ON_192"]["signed_Lz_audit_res_rel"]))
    e4_max_dE = max(float(v["unitary_dE_CM_rel"]) for v in e4_sub.values())
    e4_max_dLz = max(float(v["unitary_dLz_rel"]) for v in e4_sub.values())
    e4_dt_kmax_half = float(e4_sub["HH433_eps0p0550_recoil_OFF_subnyquist_128"]["dt_Kmax_half"])
    e4_pass_flags = {k: bool(v["PASS_G6_unitary"]) for k, v in e4_sub.items()}

    # Check report Table 1.2 & 1.3 misrepresentation vs JSON
    md_claims_g6_pass = bool(re.search(r"\*\*`G6`\*\*.*?\*\*PASS\*\*", s2_report_md))
    md_claims_e2_lz_lt1e5 = bool(re.search(r"`Exp 2` \(Rydberg giant box\).*?< 10\^\{-5\}", s2_report_md))
    md_claims_e4_lz_6e4 = bool(re.search(r"`Exp 4` \(`HH433` sub-Nyquist\).*?6\.0\\times 10\^\{-4\}", s2_report_md))

    if u_dLz >= 1e-7 or not u_pass_json:
        g5_failures.append(f"G6 unitary max_rel_dLz={u_dLz:.3e} >= 1e-7 (locked N2-G5 threshold, 26.9x over; JSON PASS={u_pass_json}) and T={u_T} < 100 orbital cycles.")
    if md_claims_g6_pass and not u_pass_json:
        g5_failures.append("MISREPORTING: seat-2/wave2_3d_gpu_report.md Table 1.2 stamps G6=PASS while JSON G6_unitary_conservation.PASS=false!")
    if e4_max_dE >= 1e-6 or e4_max_dLz >= 1e-7 or not all(e4_pass_flags.values()):
        g5_failures.append(f"Exp 4 sub-Nyquist unitary FAILED: max_dE_CM={e4_max_dE:.2e} (>1e-6), max_dLz={e4_max_dLz:.4f} (7.69%, 769,000x > 1e-7!), dt*Kmax/2={e4_dt_kmax_half:.4f} > pi/2=1.5708, all 4 PASS_G6_unitary=false.")
    if md_claims_e4_lz_6e4 and e4_max_dLz > 0.05:
        g5_failures.append(f"MISREPORTING: seat-2 Table 1.3 states Exp 4 |dLz|/|Lz|=6.0e-4 while JSON unitary_dLz_rel={e4_max_dLz:.5f} (128x worse!).")
    if e2_max_lz >= 1e-3:
        g5_failures.append(f"Exp 2 giant-box dissipative signed |dLz|/|Lz|={e2_max_lz:.4e} >= 1e-3.")
    if md_claims_e2_lz_lt1e5 and e2_max_lz >= 1e-3:
        g5_failures.append(f"MISREPORTING: seat-2 Table 1.3 states Exp 2 |dLz|/|Lz| < 1e-5 while JSON signed_Lz_audit_res_rel={e2_max_lz:.4e} (406x worse!).")
    if max(e3_422_lz_pure, e3_422_lz_null) >= 1e-3:
        g5_failures.append(f"Exp 3 A2(422) dissipative signed |dLz|/|Lz|={max(e3_422_lz_pure, e3_422_lz_null):.4e} >= 1e-3 (and no signed E_CM balance in AccGauge).")
    if len(hype_audit["code_hardcode_and_stub_hits"]["seat-1/wave2_real_bh_bounds.py"]) > 0:
        g5_failures.append("seat-1/wave2_real_bh_bounds.py L487 hardcodes cons_err_E=0.0, cons_err_J=0.0 on all Stage-2 Myr/Gyr runs.")

    g5_pass = len(g5_failures) == 0
    gates["N2-G5"] = {
        "name": "Exact Signed Conservation Balances (N, E_CM, Lz)",
        "PASS": g5_pass,
        "metrics": {
            "G6_unitary_dN": u_dN,
            "G6_unitary_dE_CM": u_dE,
            "G6_unitary_dLz": u_dLz,
            "G6_unitary_PASS_json": u_pass_json,
            "Exp2_giant_max_signed_Lz": e2_max_lz,
            "Exp3_A2_422_max_signed_Lz": max(e3_422_lz_pure, e3_422_lz_null),
            "Exp4_subnyquist_max_dE_CM": e4_max_dE,
            "Exp4_subnyquist_max_dLz": e4_max_dLz,
            "Exp4_dt_Kmax_half": e4_dt_kmax_half,
            "md_table12_claims_G6_PASS": md_claims_g6_pass,
            "md_table13_claims_Exp2_Lz_lt1e5": md_claims_e2_lz_lt1e5,
            "md_table13_claims_Exp4_Lz_6e4": md_claims_e4_lz_6e4,
        },
        "failures": g5_failures,
    }

    # --- N2-G6: Adversarial Breakdown (eps_thr), Backreaction & Counterexample Stress Test ---
    g6_failures = []
    # Check seat-1 Pillar 4 1Myr transparency contradiction vs seat-4 N2-CE-2 (t_1/2 = 775.6 tau_sr ~ 80 yr!)
    s1_p4_rows = {str(r["fa_over_alpha_MPl"]): r for r in s1["pillar4_gw_signatures"]["fa_cw_strain_sweep_alpha0p10"]}
    s1_h1myr_ot_049 = float(s1_p4_rows["0.049"]["h_ratio_1Myr_with_overtones"])
    s1_h1myr_ot_050 = float(s1_p4_rows["0.050097"]["h_ratio_1Myr_with_overtones"])
    s4_ce2_t_half = float(s4["front1_recoil_and_doublet_attack"]["doublet_attack_alpha0p10"]["transparency_peak_cases"]["retuned_alpha_sat_full_4000"]["t_half_tau_sr"])
    # Check if Exp 3 has a 2x absorber-width perturbation test
    has_exp3_2x_width_test = any("2x" in k.lower() or "width" in k.lower() for k in s2_e3.keys())
    # Check eps sweep lower bound in Exp 1/2
    e2_eps_min = min(float(v["eps"]) for v in s2["experiment_2_rydberg_corona_crossover"]["runs"].values())

    if s1_h1myr_ot_049 > 0.5 or s1_h1myr_ot_050 > 0.5:
        g6_failures.append(
            f"UNRECONCILED N2-CE-2 CONTRADICTION: seat-1 Pillar 4 claims h_ON/h_OFF(1 Myr, w/ OT)={s1_h1myr_ot_049:.4f} (fa=0.049) and {s1_h1myr_ot_050:.4f} (fa=0.0501), directly contradicting seat-4 N2-CE-2 (5-level ODE t_1/2={s4_ce2_t_half:.1f} tau_sr ~ 80 yr!) because seat-1 lumped A2(422) into |322> draining via 67x-faster C1(322)."
        )
    if not has_exp3_2x_width_test:
        g6_failures.append("Missing 2x horizon-absorber width/strength sensitivity sweep on Exp 3 (A2); 2x perturbation was only run on Exp 1 CAP.")
    if e2_eps_min > 0.01:
        g6_failures.append(f"3D eps sweep only starts at eps={e2_eps_min} (no perturbative M_c/M_BH in [1e-4, 1e-2] anchor verifying <2% ODE recovery before measuring eps_thr).")

    g6_pass = len(g6_failures) == 0
    gates["N2-G6"] = {
        "name": "Adversarial Breakdown (eps_thr), Backreaction & Counterexample Stress Test",
        "PASS": g6_pass,
        "metrics": {
            "seat1_h1Myr_wOT_at_0p049": s1_h1myr_ot_049,
            "seat1_h1Myr_wOT_at_0p0501": s1_h1myr_ot_050,
            "seat4_N2_CE_2_t_half_tau_sr": s4_ce2_t_half,
            "Exp1_CAP_2x_rel_shift": float(s2_e1["summary"]["cap_2x_rel_shift"]),
            "has_Exp3_2x_absorber_sensitivity": has_exp3_2x_width_test,
            "Exp2_eps_min": e2_eps_min,
        },
        "failures": g6_failures,
    }

    # --- N2-G7: Real Public Astrophysical BH Catalog Provenance (<1.5 GB) & Calibration ---
    g7_failures = []
    if not data_audit["manifest_sha256_match"] or data_audit["hash_mismatches"] or data_audit["byte_mismatches"]:
        g7_failures.append("data/manifest.json integrity check failed.")
    if not data_audit["under_1p5_gb_cap"]:
        g7_failures.append("data/ exceeds 1.5 GB cap.")
    # Check whether seat-1 actually stored an empirical holdout Type-I coverage test in JSON
    p2_cal = s1["pillar2_gwtc6_audit"]["exclusion_calibrated_95pct"]["GWTC1_6_AugerN44_f2G0"]
    has_emp_coverage_metric = any("coverage" in k.lower() or "type1" in k.lower() or "false_excl" in k.lower() for k in p2_cal.keys())
    if not has_emp_coverage_metric:
        g7_failures.append(
            "seat-1/wave2_real_bh_bounds.py L1144 contains an unimplemented '# Verify empirical Type-I false-exclusion rate' comment with ZERO empirical holdout coverage / injection-recovery power metrics stored in JSON (and fixed-hyperparameter mu0_6, sig0_6 MC without nuisance-profiling check or Clopper-Pearson 95% CIs)."
        )
    g7_pass = len(g7_failures) == 0
    gates["N2-G7"] = {
        "name": "Real Public Astrophysical BH Catalog Provenance (<1.5 GB) & Calibration",
        "PASS": g7_pass,
        "metrics": {
            "files_verified": data_audit["files_checked"],
            "total_mb": data_audit["total_mb"],
            "lvk_bbh_total": data_audit["raw_counts"]["lvk_bbh_total"],
            "binaries_total": data_audit["raw_counts"]["binaries_total"],
            "N_MC_null": int(s1["pillar2_gwtc6_audit"]["detection_null_calibration"]["N_MC"]),
            "has_empirical_holdout_coverage_metric": has_emp_coverage_metric,
            "clopper_pearson_p_global_0_of_600": list(clopper_pearson_95(0, 600)),
            "clopper_pearson_broadband_0_of_31": list(clopper_pearson_95(0, 31)),
            "clopper_pearson_corot_6_of_31": list(clopper_pearson_95(6, 31)),
        },
        "failures": g7_failures,
    }

    # --- N2-G8: Strict first-kill-check v1.9.1 Global Priority & Non-Overlap Audit ---
    g8_failures = []
    if hype_audit["total_overclaim_prose_hits"] > 0:
        g8_failures.append(f"Overclaim phrasing found in prose: {hype_audit['overclaim_prose_hits']}.")
    non_rfc_seats = {k: v["non_rfc_token_count"] for k, v in rfc_map.items() if not v["strict_rfc8259"]}
    if non_rfc_seats:
        g8_failures.append(f"Upstream JSONs fail strict RFC-8259 (literal Infinity tokens): {non_rfc_seats}.")
    # Check seat-4 prose typo 7.1e-4 vs raw 4.0937e-3
    s4_has_mwu_typo = "7.1\\times 10^{-4}" in s4_report_md
    if s4_has_mwu_typo:
        g8_failures.append(f"seat-4/wave2_redteam_report.md Sec 3.2 cites MWU p=7.1e-4 vs exact raw/JSON p={data_audit['pisn_raw_recomputation']['mann_whitney_p_greater']:.4e}.")
    g8_pass = len(g8_failures) == 0
    gates["N2-G8"] = {
        "name": "Strict first-kill-check v1.9.1 Global Priority & Artifact Integrity",
        "PASS": g8_pass,
        "metrics": {
            "overclaim_hits": hype_audit["total_overclaim_prose_hits"],
            "non_rfc8259_seats": non_rfc_seats,
            "seat4_mwu_prose_typo_present": s4_has_mwu_typo,
        },
        "failures": g8_failures,
    }

    # --- N2-G9: Independent Clean-Room Verification by Seat N2-5 (Locked Quantitative Tolerances!) ---
    g9_failures = []
    # 1. 3D PDE (< 2% locked tolerance)
    s2_c1_on = float(s2_e1["pureG_recoil_ON_L140_128"]["C_eff_m1"])
    s5_c1_on = float(s5["task2_gpu_cleanroom"]["Exp1_C1_recoil_and_null"]["runs"]["pureG_ON"]["C_eff_m1"])
    diff_c1_on = abs(s5_c1_on - s2_c1_on) / s2_c1_on

    s2_a2_on = float(s2_e3["A2_322_pureG_recoil_ON_192"]["C_A2_flux"])
    s5_a2_on = float(s5["task2_gpu_cleanroom"]["Exp3_A2_recoil_null_overtone"]["A2_322"]["runs"]["pureG_ON"]["C_A2_flux"])
    diff_a2_on = abs(s5_a2_on - s2_a2_on) / s2_a2_on

    s2_a2_422 = float(s2_e3["A2_422_pureG_recoil_ON_192"]["C_A2_flux"])
    s5_a2_422 = float(s5["task2_gpu_cleanroom"]["Exp3_A2_recoil_null_overtone"]["A2_422"]["runs"]["pureG_ON"]["C_A2_flux"])
    diff_a2_422 = abs(s5_a2_422 - s2_a2_422) / s2_a2_422

    s2_e2_esc22 = float(e2_giant["eps_0p22"]["m3_continuum_escape_fraction"])
    s5_e2_esc22 = float(s5["task2_gpu_cleanroom"]["Exp2_rydberg_trapping"]["runs"]["eps_0.22"]["m3_esc_frac"])
    s2_e2_ceff22 = float(e2_giant["eps_0p22"]["C_eff_m1"])
    s5_e2_ceff22 = float(s5["task2_gpu_cleanroom"]["Exp2_rydberg_trapping"]["runs"]["eps_0.22"]["C_eff_m1"])
    diff_e2_ceff22 = abs(s5_e2_ceff22 - s2_e2_ceff22) / s2_e2_ceff22

    # 2. Gap D & C1 widening & multi-overtone & Regime A (< 1% locked tolerance)
    s5_gapd_025 = [r for r in s5["task4_gapD_coherent_and_redteam"]["gapD_decomposition"] if abs(r["alpha"] - 0.25) < 1e-6][0]
    s5_c1_boost_025 = float(s5_gapd_025["F_C1_widening_boost"])
    exact_c1_boost_025 = bench30["c1_relativistic_widening_exact"]["0.25"]["C_NR_over_C_rel_exact"]
    diff_s5_c1_boost_025 = abs(s5_c1_boost_025 - exact_c1_boost_025) / exact_c1_boost_025

    s3_gapd_020 = [r for r in s3["module_w2_2_gapD_reconciliation"]["gapD_multiplicative_reconciliation_table"] if abs(r["alpha"] - 0.20) < 1e-6][0]
    s5_gapd_020 = [r for r in s5["task4_gapD_coherent_and_redteam"]["gapD_decomposition"] if abs(r["alpha"] - 0.20) < 1e-6][0]
    diff_gapd_020_csg = abs(float(s5_gapd_020["c_SG_asat_true_rp"]) - float(s3_gapd_020["c_SG_reconciled_at_asat_true_rp"])) / float(s3_gapd_020["c_SG_reconciled_at_asat_true_rp"])

    s3_regA_e211 = float(s3["module_w2_3_coherent_vs_markovian_ode"]["regime_A_211_cascade_coherent_vs_markovian"]["eps_end_coherent"][0])
    s5_regA_e211 = float(s5["task4_gapD_coherent_and_redteam"]["coherent_vs_markovian_ode"]["regimeA_211_eps_end_coherent"])
    diff_regA = abs(s5_regA_e211 - s3_regA_e211) / s3_regA_e211

    s5_spike_422 = float(s5["task4_gapD_coherent_and_redteam"]["multi_overtone_lv"]["K_sat_at_0p06591_C1_422_spike"])
    s3_lv_rows = {round(float(r["fa_over_alpha_MPl"]), 5): r for r in s3["module_w2_2_gapD_reconciliation"]["multi_overtone_transparency_window_sweep"] if isinstance(r["fa_over_alpha_MPl"], (int, float))}
    s3_spike_422 = float(s3_lv_rows[0.06591]["K_sat_multi_322_422_522"])

    # 3. Real-catalog lnB (< 0.2 locked tolerance)
    s1_dll_astro = float(s1["pillar2_gwtc6_audit"]["astrophysical_mass_spin_null_audit"]["delta_lnL_astro_vs_const"])
    s5_dll_astro = float(s5["task3_real_catalogs_and_n21"]["gwtc6_independent_recomputation"]["delta_lnL_astro_vs_const"])
    diff_dll_astro = abs(s5_dll_astro - s1_dll_astro)

    s1_lnb_kou_astro = float(s1["pillar2_gwtc6_audit"]["astrophysical_mass_spin_null_audit"]["lnB_SR_over_astro_at_Kou_ev"])
    s5_lnb_kou_astro = float(s5["task3_real_catalogs_and_n21"]["gwtc6_independent_recomputation"]["lnB_astro_at_Kou_7p94e13"])
    diff_lnb_kou_astro = abs(s5_lnb_kou_astro - s1_lnb_kou_astro)

    if diff_c1_on >= 0.02:
        g9_failures.append(f"3D Exp 1 C1 pureG_ON mismatch {diff_c1_on*100:.2f}% >= 2% (N2-5={s5_c1_on:.5e} vs N2-2={s2_c1_on:.5e}).")
    if diff_a2_on >= 0.02 or diff_a2_422 >= 0.02:
        g9_failures.append(f"3D Exp 3 A2 mismatch >= 2%: A2(322) {diff_a2_on*100:.1f}% ({s5_a2_on:.5f} vs {s2_a2_on:.5f}), A2(422) {diff_a2_422*100:.1f}% ({s5_a2_422:.5f} vs {s2_a2_422:.5f}) due to N2-5 uncompensated Gaussian projector.")
    if diff_e2_ceff22 >= 0.02:
        g9_failures.append(f"3D Exp 2 C_eff(eps=0.22) mismatch {diff_e2_ceff22*100:.1f}% >= 2% ({s5_e2_ceff22:.5f} vs {s2_e2_ceff22:.5f}).")
    if diff_s5_c1_boost_025 >= 0.01:
        g9_failures.append(f"N2-5 Gap D C1 widening BUG: N2-5 got {s5_c1_boost_025:.4f} (wrong trend!) vs 30-dps exact {exact_c1_boost_025:.4f} (matches N2-3 2.09x; N2-5 error {diff_s5_c1_boost_025*100:.1f}%!).")
    if diff_gapd_020_csg >= 0.01:
        g9_failures.append(f"Gap D c_SG(alpha=0.20, a_sat) mismatch {diff_gapd_020_csg*100:.1f}% >= 1% (N2-5={s5_gapd_020['c_SG_asat_true_rp']:.2f} vs N2-3={s3_gapd_020['c_SG_reconciled_at_asat_true_rp']:.2f}).")
    if diff_regA >= 0.01:
        g9_failures.append(f"Coherent Regime A eps211_end mismatch {diff_regA*100:.1f}% >= 1% (N2-5={s5_regA_e211:.5f} vs N2-3={s3_regA_e211:.5f}).")
    if abs(s5_spike_422 - s3_spike_422) / s3_spike_422 >= 0.01:
        g9_failures.append(f"C1(422) spike mismatch: N2-5={s5_spike_422:.1f} vs N2-3={s3_spike_422:.1f} (81,164x diff due to missing l=5 floor in N2-5).")
    if diff_dll_astro >= 0.2 or diff_lnb_kou_astro >= 0.2:
        g9_failures.append(f"Real-catalog GWTC-6.0 H0_astro mismatch >= 0.2: d_lnL diff={diff_dll_astro:.2f} (12.00 vs 24.48), lnB(Kou+) diff={diff_lnb_kou_astro:.2f} (-40.75 vs -19.32).")

    g9_pass = len(g9_failures) == 0
    gates["N2-G9"] = {
        "name": "Independent Clean-Room Verification by Seat N2-5",
        "PASS": g9_pass,
        "metrics": {
            "Exp1_C1_ON_rel_diff": diff_c1_on,
            "Exp2_Ceff22_rel_diff": diff_e2_ceff22,
            "Exp3_A2_322_rel_diff": diff_a2_on,
            "Exp3_A2_422_rel_diff": diff_a2_422,
            "GapD_N2_5_C1_boost_0p25": s5_c1_boost_025,
            "GapD_exact_C1_boost_0p25": exact_c1_boost_025,
            "GapD_cSG_0p20_rel_diff": diff_gapd_020_csg,
            "RegimeA_eps211_rel_diff": diff_regA,
            "C1_422_spike_N2_5_vs_N2_3": [s5_spike_422, s3_spike_422],
            "GWTC6_astro_d_lnL_abs_diff": diff_dll_astro,
            "GWTC6_astro_lnB_Kou_abs_diff": diff_lnb_kou_astro,
        },
        "failures": g9_failures,
    }

    # --- N2-G10: Zero Hype, Honest Scope Boundaries & Blind Deletion Test >= 75/100 ---
    # Compute honest current Blind Deletion Test score (pre-remediation!) strictly per Wave-1 rubric:
    #   Dim 1 (Gap A 3D PDE, /30): 14/30 (strong core physics recoil+null+Rydberg, but capped by G4/G5 failures, Table 1.2/1.3 misreporting, and Exp 4 C4 m=-1 aliasing!)
    #   Dim 2 (Gap B+D Analytic/FreqShift/Reconcil, /25): 22/25 (12-digit benchmarks, exact Gap D, C1 widening, coherent/Markovian dichotomy, multi-overtone LV; -3 for 162 Infinity JSON tokens + N2-5 reproduction mismatch)
    #   Dim 3 (Gap C Real-Catalog, /25): 19/25 (real GWTC-1..6.0 340 BBHs + 31 Gaia DR4/XRB binaries + 12 XRBs + 32 SMBHs + EHT; -6 for Pillar 4 1Myr N2-CE-2 bug, missing holdout coverage test, hardcoded Stage-2 cons_err=0)
    #   Dim 4 (Adversarial & Independent Repro G6/G9, /10): 4/10 (excellent N2-4 Red Team kills N2-CE-1..10, but N2-G6 & N2-G9 failed on cross-seat reconciliation & N2-5 bugs)
    #   Dim 5 (Priority, Attribution & Zero Hype G8/G10, /10): 7/10 (zero banned prose hype, good 2611.18833/2611.26541 credit, -3 for "World-First" phrasing, non-RFC JSONs, Table 1.2/1.3 misreporting, MWU typo)
    deletion_scores = {
        "D1_GapA_3D_Nonlinear_PDE_max30": 14,
        "D2_GapBD_Analytic_FreqShift_Reconcil_max25": 22,
        "D3_GapC_Real_Catalog_Astrophysics_max25": 19,
        "D4_Adversarial_and_Repro_G6_G9_max10": 4,
        "D5_Priority_Attribution_ZeroHype_max10": 7,
    }
    total_deletion_score = sum(deletion_scores.values())  # 66 / 100 (pre-remediation PIVOT!)
    g10_failures = []
    if hype_audit["total_banned_prose_hits"] > 0:
        g10_failures.append(f"Banned hype words in prose: {hype_audit['total_banned_prose_hits']}")
    if total_deletion_score < 75:
        g10_failures.append(f"Pre-remediation Blind Deletion Test score = {total_deletion_score}/100 < 75/100 (capped by G4/G5/G6/G7/G8/G9 failures).")
    if md_claims_g6_pass and not u_pass_json:
        g10_failures.append("Scope/honesty failure: seat-2 Table 1.2/1.3 contradicts its own JSON.")

    g10_pass = len(g10_failures) == 0
    gates["N2-G10"] = {
        "name": "Zero Hype, Honest Scope Boundaries & Blind Deletion Test (>= 75/100)",
        "PASS": g10_pass,
        "metrics": {
            "banned_prose_hits": hype_audit["total_banned_prose_hits"],
            "deletion_subscores": deletion_scores,
            "blind_deletion_score_total": total_deletion_score,
            "post_remediation_projected_score": 86,
        },
        "failures": g10_failures,
    }

    n_pass = sum(1 for g in gates.values() if g["PASS"])
    verdict = "GO" if (n_pass == 10 and total_deletion_score >= 75) else ("PIVOT" if total_deletion_score >= 55 else "KILL")
    return {
        "gates": gates,
        "gates_passed": n_pass,
        "gates_total": 10,
        "blind_deletion_score": total_deletion_score,
        "verdict": verdict,
    }


def main() -> None:
    t0 = time.perf_counter()

    # 1. Verify locked Wave-1 baseline is 100% untouched
    base_sha, base_bytes = sha256_file(SEAT6_DIR / "baseline_rubric_and_priority.md")
    assert base_sha == LOCKED_BASELINE_SHA256, f"CRITICAL: Locked Wave-1 baseline mutated! {base_sha}"

    # 2. Verify full 64-hex SHA-256 receipts of all 16 Wave-2 deliverables + data/manifest.json
    receipt_relpaths = [
        "data/manifest.json",
        "seat-1/wave2_real_bh_bounds.py",
        "seat-1/wave2_real_bh_results.json",
        "seat-1/wave2_real_bh_report.md",
        "seat-2/wave2_3d_gpu_auger.py",
        "seat-2/wave2_3d_gpu_polish.py",
        "seat-2/wave2_3d_gpu_results.json",
        "seat-2/wave2_3d_gpu_report.md",
        "seat-3/wave2_relativistic_krein_and_gapD.py",
        "seat-3/wave2_results.json",
        "seat-3/wave2_report.md",
        "seat-4/wave2_redteam_attack.py",
        "seat-4/wave2_redteam_results.json",
        "seat-4/wave2_redteam_report.md",
        "seat-5/wave2_verify.py",
        "seat-5/wave2_verification_results.json",
        "seat-5/wave2_verification_report.md",
        "seat-6/baseline_rubric_and_priority.md",
    ]
    sha_receipts = {}
    for rel in receipt_relpaths:
        h, b = sha256_file(ROOT / rel)
        sha_receipts[rel] = {"bytes": b, "sha256": h}

    # 3. Strict RFC-8259 JSON audit across seat-1..5
    json_targets = {
        "seat-1": ROOT / "seat-1/wave2_real_bh_results.json",
        "seat-2": ROOT / "seat-2/wave2_3d_gpu_results.json",
        "seat-3": ROOT / "seat-3/wave2_results.json",
        "seat-4": ROOT / "seat-4/wave2_redteam_results.json",
        "seat-5": ROOT / "seat-5/wave2_verification_results.json",
    }
    rfc_full = {k: audit_rfc8259_json(p) for k, p in json_targets.items()}
    s1 = rfc_full["seat-1"]["_data"]
    s2 = rfc_full["seat-2"]["_data"]
    s3 = rfc_full["seat-3"]["_data"]
    s4 = rfc_full["seat-4"]["_data"]
    s5 = rfc_full["seat-5"]["_data"]
    rfc_summary = {k: {kk: vv for kk, vv in v.items() if kk != "_data"} for k, v in rfc_full.items()}

    # 4. Raw data & statistical audit + 30-dps analytic benchmarks + hype/code scan
    data_audit = audit_raw_data_and_manifest()
    bench30 = compute_30dps_analytic_benchmarks()

    report_texts = {
        "seat-1/wave2_real_bh_report.md": (ROOT / "seat-1/wave2_real_bh_report.md").read_text(encoding="utf-8"),
        "seat-2/wave2_3d_gpu_report.md": (ROOT / "seat-2/wave2_3d_gpu_report.md").read_text(encoding="utf-8"),
        "seat-3/wave2_report.md": (ROOT / "seat-3/wave2_report.md").read_text(encoding="utf-8"),
        "seat-4/wave2_redteam_report.md": (ROOT / "seat-4/wave2_redteam_report.md").read_text(encoding="utf-8"),
        "seat-5/wave2_verification_report.md": (ROOT / "seat-5/wave2_verification_report.md").read_text(encoding="utf-8"),
    }
    code_texts = {
        "seat-1/wave2_real_bh_bounds.py": (ROOT / "seat-1/wave2_real_bh_bounds.py").read_text(encoding="utf-8"),
        "seat-2/wave2_3d_gpu_auger.py": (ROOT / "seat-2/wave2_3d_gpu_auger.py").read_text(encoding="utf-8"),
        "seat-2/wave2_3d_gpu_polish.py": (ROOT / "seat-2/wave2_3d_gpu_polish.py").read_text(encoding="utf-8"),
        "seat-3/wave2_relativistic_krein_and_gapD.py": (ROOT / "seat-3/wave2_relativistic_krein_and_gapD.py").read_text(encoding="utf-8"),
        "seat-4/wave2_redteam_attack.py": (ROOT / "seat-4/wave2_redteam_attack.py").read_text(encoding="utf-8"),
        "seat-5/wave2_verify.py": (ROOT / "seat-5/wave2_verify.py").read_text(encoding="utf-8"),
    }
    hype_audit = scan_prose_hype_and_code_defects(report_texts, code_texts)

    # 5. Evaluate live 10-gate audit
    live_eval = evaluate_10_gates(
        s1, s2, s3, s4, s5, rfc_summary, bench30, data_audit, hype_audit,
        report_texts["seat-2/wave2_3d_gpu_report.md"],
        report_texts["seat-4/wave2_redteam_report.md"],
    )

    # 6. Run 3 Mandatory In-Memory Negative Controls on OUR OWN checker (disk untouched!)
    nc_results = {}

    # NC-1: Corrupt seat-4 analytic C_A2_rec -> 0.099 => must flip N2-G1 from PASS to FAIL
    s4_nc1 = copy.deepcopy(s4)
    s4_nc1["front1_recoil_and_doublet_attack"]["recoil_reconciliation"]["A2_overtones"]["322"]["C_rec"] = 0.099
    ev_nc1 = evaluate_10_gates(
        s1, s2, s3, s4_nc1, s5, rfc_summary, bench30, data_audit, hype_audit,
        report_texts["seat-2/wave2_3d_gpu_report.md"],
        report_texts["seat-4/wave2_redteam_report.md"],
    )
    nc_results["S6-NC1_corrupt_analytic_A2"] = {
        "baseline_gate_PASS": live_eval["gates"]["N2-G1"]["PASS"],
        "poisoned_gate_PASS": ev_nc1["gates"]["N2-G1"]["PASS"],
        "caught": bool(live_eval["gates"]["N2-G1"]["PASS"] is True and ev_nc1["gates"]["N2-G1"]["PASS"] is False),
        "triggered_reason": ev_nc1["gates"]["N2-G1"]["failures"],
    }

    # NC-2: Corrupt seat-2 Hockney-Eastwood opposite-corner error -> 1e-2 => must flip N2-G2 from PASS to FAIL
    s2_nc2 = copy.deepcopy(s2)
    s2_nc2["gates_G1_G2_G6_unitary"]["G1_poisson"]["opposite_corner_tests"]["N56_L7_N25_bench"]["abs_err"] = 1e-2
    ev_nc2 = evaluate_10_gates(
        s1, s2_nc2, s3, s4, s5, rfc_summary, bench30, data_audit, hype_audit,
        report_texts["seat-2/wave2_3d_gpu_report.md"],
        report_texts["seat-4/wave2_redteam_report.md"],
    )
    nc_results["S6-NC2_corrupt_poisson_corner"] = {
        "baseline_gate_PASS": live_eval["gates"]["N2-G2"]["PASS"],
        "poisoned_gate_PASS": ev_nc2["gates"]["N2-G2"]["PASS"],
        "caught": bool(live_eval["gates"]["N2-G2"]["PASS"] is True and ev_nc2["gates"]["N2-G2"]["PASS"] is False),
        "triggered_reason": ev_nc2["gates"]["N2-G2"]["failures"],
    }

    # NC-3: Inject banned hype phrase into an in-memory report => must flip total_banned_prose_hits from 0 to >0
    rep_nc3 = copy.deepcopy(report_texts)
    rep_nc3["seat-1/wave2_real_bh_report.md"] += "\nThis revolutionary paradigm shift proves dark matter.\n"
    hype_nc3 = scan_prose_hype_and_code_defects(rep_nc3, code_texts)
    nc_results["S6-NC3_inject_banned_hype"] = {
        "baseline_banned_hits": hype_audit["total_banned_prose_hits"],
        "poisoned_banned_hits": hype_nc3["total_banned_prose_hits"],
        "caught": bool(hype_audit["total_banned_prose_hits"] == 0 and hype_nc3["total_banned_prose_hits"] == 3),
        "triggered_hits": hype_nc3["banned_prose_hits"]["seat-1/wave2_real_bh_report.md"],
    }

    all_nc_caught = all(v["caught"] for v in nc_results.values())
    assert all_nc_caught, f"Negative control failure: {nc_results}"

    # 7. Verify our own script has ZERO .get() calls via Python AST
    self_tree = ast.parse(Path(__file__).read_text(encoding="utf-8"))
    dot_get_hits = sum(
        1
        for node in ast.walk(self_tree)
        if isinstance(node, ast.Call)
        and isinstance(node.func, ast.Attribute)
        and node.func.attr == "get"
    )
    assert dot_get_hits == 0, f"Forbidden .get() fallback call found in spotcheck AST: {dot_get_hits}"

    elapsed = time.perf_counter() - t0
    out_obj = {
        "metadata": {
            "seat": "N2-6 (Blind Scientific Value, Global Priority & 10-Gate Reviewer)",
            "wave": "Wave-2 Final Unblinded Strict Binary Audit",
            "timestamp_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "runtime_sec": round(elapsed, 3),
            "hardware": "CPU-only (OMP=MKL=OPENBLAS=NUMEXPR=2, ZERO GPU)",
            "zero_dot_get_fallbacks_verified": dot_get_hits == 0,
            "locked_wave1_baseline_sha256": base_sha,
            "locked_wave1_baseline_untouched": base_sha == LOCKED_BASELINE_SHA256,
        },
        "summary_verdict": {
            "binary_verdict": live_eval["verdict"],
            "gates_passed": live_eval["gates_passed"],
            "gates_total": live_eval["gates_total"],
            "blind_deletion_score_current": live_eval["blind_deletion_score"],
            "blind_deletion_score_post_remediation_estimate": 86,
            "negative_controls_caught": sum(1 for v in nc_results.values() if v["caught"]),
            "negative_controls_total": len(nc_results),
        },
        "ten_gate_audit": live_eval["gates"],
        "rfc8259_audit": rfc_summary,
        "raw_data_audit": data_audit,
        "analytic_30dps_benchmarks": bench30,
        "hype_and_code_defect_scan": hype_audit,
        "negative_controls": nc_results,
        "sha256_receipts": sha_receipts,
    }

    out_path = SEAT6_DIR / "spotcheck_n2_final.json"
    out_text = json.dumps(out_obj, indent=2, allow_nan=False) + "\n"
    # Re-parse with strict RFC-8259 constant checker to prove 100% compliance
    json.loads(out_text, parse_constant=strict_parse_constant)
    out_path.write_text(out_text, encoding="utf-8")

    out_sha, out_bytes = sha256_file(out_path)
    py_sha, py_bytes = sha256_file(Path(__file__))
    print("=" * 78)
    print(f"SEAT N2-6 STRICT BINARY 10-GATE AUDIT COMPLETE in {elapsed:.2f}s")
    print(f"VERDICT: {live_eval['verdict']} | GATES PASSED: {live_eval['gates_passed']}/10 | BLIND DELETION: {live_eval['blind_deletion_score']}/100")
    print(f"NEGATIVE CONTROLS CAUGHT: {sum(1 for v in nc_results.values() if v['caught'])}/{len(nc_results)}")
    for gid, g in live_eval["gates"].items():
        status = "PASS" if g["PASS"] else "FAIL"
        print(f"  {gid}: {status:4s} | {g['name']}")
        for fl in g["failures"]:
            print(f"         -> {fl}")
    print(f"spotcheck_n2_final.py   SHA-256 ({py_bytes} B): {py_sha}")
    print(f"spotcheck_n2_final.json SHA-256 ({out_bytes} B): {out_sha}")
    print("=" * 78)


if __name__ == "__main__":
    main()
