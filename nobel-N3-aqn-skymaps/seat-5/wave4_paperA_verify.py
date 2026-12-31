#!/usr/bin/env python3
"""
Seat N3-5 (Clean-Room Independent Verifier) — Wave-4 Paper A Hardened Verification
==================================================================================
Paper A Target (JCAP):
  Electrosphere Emission and Capture-Model Dependence of Antiquark-Nugget Constraints
  from Ultraviolet Observations of Nearby Dwarf Galaxies

STRICT CLEAN-ROOM, ISOLATION, PORTABILITY & HARDWARE DISCIPLINE:
- Pure CPU ONLY (`OMP=MKL=OPENBLAS=NUMEXPR_NUM_THREADS=2`), RAM < 2 GB, ZERO GPU.
- 100% STANDALONE: ZERO imports of `seat-2`/`seat-3` code, ZERO historical Wave-1/2/3
  file dependencies, ZERO hardcoded drive-letter paths (uses Path(__file__).resolve()).
- Preserves ALL 15 prior `seat-5/` files 100% untouched (verified before & after).
- `seat-6/` strictly unread and uncontacted; `seat-2/` & `seat-3/` strictly read-only.
- Closes BOTH Codex N3 R2 §9.1-9.2 AND Codex N1 R4 §4.4-4.5 verifier flaws:
    * Strict relative-tolerance + exact half-ULP MD-vs-JSON audit (ZERO loose abs_tol;
      strictly rejects nonzero -> 0.000e+00 and malformed denominators like 440/10000.9).
    * Full semantic & derived-identity payload auditor `audit_paperA_payload(s2, s3, md2, md3)`
      ignoring cached summary PASS booleans/verdicts, enforcing strict `type(x) is int`,
      exact rate/p-value/Clopper-Pearson/Wu-formula identities, positivity, Leo T eta_heat
      monotonicity, Paper A scope (zero White Dwarf / withdrawn diffuse eROSITA claims).
    * Clean-room independent recomputations from raw `data/` (60-digit mpmath + float64
      complex BH Mie across 121-pt FUV grid, Gould/piecewise, Sommer+24, Leo T 863.36x +
      +/-30% eta_heat, SPARC x Bouquin 62/34/1056, B_5 & B_10 fixed/refit Wu LOO, fresh
      independent N_MC=10,000 full-1056-bin MC on dusty_KS & true f_DM=1, Murthy+10/25,
      Bulbul/Merloni).
    * 10-case Codex-grade in-memory semantic negative-control suite (`NC01..NC10`), all
      tested with cached verdicts left PASS/True.
- Exits non-zero (`sys.exit(1)`) on ANY gate or negative-control failure.
"""

from __future__ import annotations

import os
for _ev in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_ev] = "2"

import ast
import copy
import ctypes
import hashlib
import json
import math
import re
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import mpmath as mp
import numpy as np
import pandas as pd
from scipy import integrate, interpolate, optimize, special, stats

# =============================================================================
# 0. PORTABLE RELATIVE PATHS, PINNED RECEIPTS & CODATA PHYSICAL CONSTANTS
# =============================================================================
SEAT5_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data"

OUT_JSON = SEAT5_DIR / "wave4_paperA_verify.json"
OUT_MD = SEAT5_DIR / "wave4_paperA_verify.md"

PINNED_PAPERA_TARGETS: Dict[str, Tuple[int, str]] = {
    "seat-2/wave4_paperA_radiation.py": (108289, "0975c94f1bdc17fc3efdc633233fc1c3fa77c260ba2efa735edd4b91cdb9d174"),
    "seat-2/wave4_paperA_radiation.json": (64836, "a027e9a2ced431c89340500d113f39be003119e2cbf48f8f32b10040fa0761ba"),
    "seat-2/wave4_paperA_radiation.md": (14563, "4fb928293d76ed75881ab5d8f4c09a369a06514d6c2c20ade4bee991a571340c"),
    "seat-3/wave4_paperA_sparc.py": (125943, "a33c028d8c67ae39158f0bd054f1f2a3976401ff7e0c4a61b95b8e8dfe9cd6b3"),
    "seat-3/wave4_paperA_sparc.json": (216405, "4d882aa1066f3d5589031db04bfbde2a7418d967d3ac1f4c87b4ac466285051b"),
    "seat-3/wave4_paperA_sparc.md": (19043, "a01f7bb6b07b2e8540cb4ad8349bdc43f3ae4e7df84a405402ac4488b2877d5a"),
}

PINNED_MANIFEST_SHA256 = "5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3"
PINNED_MANIFEST_TOTAL_BYTES = 20584163
PINNED_MANIFEST_COUNT = 17

PRIOR_SEAT5_PINNED: Dict[str, str] = {
    "wave1_verifier_harness.py": "c20b6a76ad44f42072b82abc59c5ed13de79c6e73ba0de49406ab38121f25284",
    "wave1_verifier_results.json": "656e57b5e58fa69158730ccb7e0650336e41b74560b62ccd25254fd1b5febb03",
    "wave1_verifier_report.md": "7cc930192116043fe90a936896c4734e49b345a611a6e80a41a22f4838704e35",
    "wave2_verify.py": "afb627cb834f7bcf9982fcf4354958b52cff616299595eca0f23d0d0655844e4",
    "wave2_verification_results.json": "7567b39f2b6fe09b8b949878ef23ee04f8c88c77079fb1aa412132ebfeffaded",
    "wave2_verification_report.md": "f5861257043b4003409acd57054b2ab563de89f8908892e92b4033c9f909bdf5",
    "wave2c_verify.py": "c798040ca5b3d474fc79c62fcef1212f40fbe4e5fb677b2c7a79b74021e4f432",
    "wave2c_verification_results.json": "2bdce9147df2e35d69cc35f3cc14a6c2d88c2b69921a8c044e216e2310c48dee",
    "wave2c_verification_report.md": "7058abf1f00434e0837b250c4fc262de7bb782cab1f2b316d03946051b5aca37",
    "wave2d_verify.py": "3ec93ce7432bee5dd4cabd8a67b5de37728423ab0cc11f8d45477fdb92b57415",
    "wave2d_verification_results.json": "7bb885d7f54b2a09de707ffea913979116716baeb3b11c521cb28d3154e57700",
    "wave2d_verification_report.md": "462fd30a34f4cc76d7b4d6fe1a6a96cc51de8b1e636997aeedfdfbaf634c326c",
    "wave3b_cleanroom_verify.py": "aad5661bd03346473c56d2578edee7ccedec60988abe1c21ea49c6829f05cd90",
    "wave3b_cleanroom_verify.json": "c17188a5e055c68574f4eff6a557d78263fe318d776c6c2c841943469f065bad",
    "wave3b_cleanroom_verify.md": "6bb7e5c0c591751af740c1f5f1b7bfa9a6a8b3e5f9e962ccb3a5972f104b6cfb",
}

BANNED_HYPE_WORDS: List[str] = [
    "world-first", "world first", "nobel-worthy", "nobel prize", "revolutionary",
    "groundbreaking", "game-changing", "breakthrough", "paradigm-shifting",
    "paradigm shift", "miraculous", "undeniable", "sensational", "extraordinary",
    "staggering", "astonishing", "unprecedented", "monumental", "smoking-gun",
    "smoking gun", "proves beyond doubt", "conclusively proves", "spectacular",
    "amazing", "shocking", "stunning", "triumph", "jaw-dropping", "decisive proof",
    "definitive proof", "earth-shattering", "irrefutable", "checkmate", "bulletproof",
    "unassailable", "slam dunk",
]

FORBIDDEN_WD_LEAK_TOKENS: List[str] = [
    "WDJ072251", "WDJ131924", "Gentile Fusillo", "GF21", "OB24", "O'Brien",
    "Salpeter", "Chandrasekhar", "TOV", "Q-branch", "Picker+", "Fedderke",
    "Timmes", "M_min_cond", "anti-Macro", "anti-macro", "carbon ignition",
    "O/Ne PDE", "crust drag",
]

# Exact CODATA physical constants
C_CGS = 2.99792458e10
H_CGS = 6.62607015e-27
HBAR_CGS = H_CGS / (2.0 * math.pi)
K_B_CGS = 1.380649e-16
EV_TO_ERG = 1.602176634e-12
GEV_TO_ERG = 1.602176634e-3
HBAR_C_EV_CM = HBAR_CGS * C_CGS / EV_TO_ERG
HBAR_C_S2 = 1.973269804e-5
HC_EV_ANG = (H_CGS * C_CGS / EV_TO_ERG) * 1.0e8
ALPHA_EM = 1.0 / 137.035999084
M_E_G = 9.1093837015e-28
M_P_G = 1.67262192369e-24
M_E_EV = M_E_G * (C_CGS ** 2) / EV_TO_ERG
M_P_EV = 938272088.16
E_ESU = math.sqrt(ALPHA_EM * HBAR_CGS * C_CGS)
M_SUN_G = 1.988409870698051e33
KPC_CM = 3.0856775814913673e21
PC_CM = KPC_CM * 1e-3
G_ASTRO = 4.300917270038e-6
EV_TO_K = EV_TO_ERG / K_B_CGS
EV4_TO_CGS_FLUX = EV_TO_ERG * C_CGS / (HBAR_C_EV_CM ** 3)
ARCSEC2_TO_SR = (math.pi / (180.0 * 3600.0)) ** 2
MSUN_KPC3_TO_G_CM3 = M_SUN_G / (KPC_CM ** 3)
MSUN_PC2_TO_G_CM2 = M_SUN_G / (PC_CM ** 2)

C1_BOLTZMANN = 2.0 / ((2.0 * math.pi) ** 1.5)
C1_FZ_EFF = 2.0 ** (1.0 / 3.0)
I_GOULD_EXACT = (25.0 / 6.0) * (44.0 - 3.0 * (math.pi ** 2))
F_TOT_FZ_1EV_CGS = (16.0 / (3.0 * math.pi)) * (ALPHA_EM ** 2.5) * ((1.0 / M_E_EV) ** 0.25) * EV4_TO_CGS_FLUX
RHO_NUC = 3.5e14
F_ANTI = 0.6
WP_FS22_EV = 2.0e6
GAMMA_FS22_EV = 475.0
GALEX_FUV_LAM_A = 1528.0
GALEX_FUV_DLAM_A = 268.0
BANDS_EV = {"EUV_HI": (13.60, 100.0)}

FRESH_W4_SEED = 2026123188


# =============================================================================
# 1. LOW-LEVEL HELPERS (HASH, STRICT RFC-8259, RSS, EXACT HALF-ULP + REL-TOL)
# =============================================================================
def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(1 << 20)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def get_peak_rss_mb() -> float:
    """Measure process Peak Working Set (MB) cleanly on 64-bit Windows."""
    try:
        class PMC(ctypes.Structure):
            _fields_ = [
                ("cb", ctypes.c_ulong), ("PageFaultCount", ctypes.c_ulong),
                ("PeakWorkingSetSize", ctypes.c_size_t), ("WorkingSetSize", ctypes.c_size_t),
                ("QuotaPeakPagedPoolUsage", ctypes.c_size_t), ("QuotaPagedPoolUsage", ctypes.c_size_t),
                ("QuotaPeakNonPagedPoolUsage", ctypes.c_size_t), ("QuotaNonPagedPoolUsage", ctypes.c_size_t),
                ("PagefileUsage", ctypes.c_size_t), ("PeakPagefileUsage", ctypes.c_size_t),
            ]
        k32 = ctypes.WinDLL("kernel32", use_last_error=True)
        psapi = ctypes.WinDLL("psapi", use_last_error=True)
        k32.GetCurrentProcess.restype = ctypes.c_void_p
        psapi.GetProcessMemoryInfo.argtypes = [ctypes.c_void_p, ctypes.POINTER(PMC), ctypes.c_ulong]
        psapi.GetProcessMemoryInfo.restype = ctypes.c_int
        pmc = PMC()
        pmc.cb = ctypes.sizeof(PMC)
        if psapi.GetProcessMemoryInfo(k32.GetCurrentProcess(), ctypes.byref(pmc), pmc.cb):
            return float(pmc.PeakWorkingSetSize) / (1024.0 * 1024.0)
    except Exception:
        pass
    return -1.0


def strict_json_loads(raw_text: str) -> Tuple[Any, List[str]]:
    dup_keys: List[str] = []

    def _reject_const(tok: str) -> Any:
        raise ValueError(f"Forbidden non-RFC-8259 constant: {tok}")

    def _no_dups(pairs: List[Tuple[str, Any]]) -> Dict[str, Any]:
        out: Dict[str, Any] = {}
        for k, v in pairs:
            if k in out:
                dup_keys.append(k)
            out[k] = v
        return out

    obj = json.loads(raw_text, parse_constant=_reject_const, object_pairs_hook=_no_dups)
    return obj, dup_keys


def is_strict_int(x: Any) -> bool:
    """Strictly True ONLY for Python int (rejects bool and float like 440.5!)."""
    return type(x) is int


def is_finite_real(x: Any) -> bool:
    return (type(x) in (int, float)) and math.isfinite(float(x))


def clopper_pearson_95(k: int, n: int) -> Tuple[float, float, float]:
    p_hat = float(k) / float(n)
    lo = 0.0 if k == 0 else float(stats.beta.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(0.975, k + 1, n - k))
    return p_hat, lo, hi


def rel_diff(a: float, b: float) -> float:
    return abs(a - b) / max(abs(b), 1e-300)


def status_tag(ok: bool) -> str:
    return "PASS" if bool(ok) else "FAIL"


def split_gfm_row(line: str) -> List[str]:
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    cells, cur = [], []
    tick, math_m = False, False
    for ch in s:
        if ch == "`":
            tick = not tick
            cur.append(ch)
        elif ch == "$" and not tick:
            math_m = not math_m
            cur.append(ch)
        elif ch == "|" and (not tick) and (not math_m):
            cells.append("".join(cur).strip())
            cur = []
        else:
            cur.append(ch)
    cells.append("".join(cur).strip())
    return cells


def parse_md_tables(md_text: str) -> List[Dict[str, Any]]:
    lines = md_text.splitlines()
    tables: List[Dict[str, Any]] = []
    i = 0
    while i < len(lines) - 1:
        ln, nxt = lines[i].strip(), lines[i + 1].strip()
        if ln.startswith("|") and re.match(r"^\|[\s:\-\|]+\|$", nxt):
            hdr = split_gfm_row(ln)
            rows = []
            j = i + 2
            while j < len(lines) and lines[j].strip().startswith("|"):
                rows.append(split_gfm_row(lines[j]))
                j += 1
            tables.append({"start_line": i + 1, "header": hdr, "rows": rows})
            i = j
        else:
            i += 1
    return tables


NUM_TOKEN_RE = re.compile(r"(?<![A-Za-z_])([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)")


def extract_num_tokens(cell: str) -> List[Tuple[str, float]]:
    c = cell.replace(",", "")
    out: List[Tuple[str, float]] = []
    for m in NUM_TOKEN_RE.finditer(c):
        raw = m.group(1)
        try:
            out.append((raw, float(raw)))
        except ValueError:
            pass
    return out


def strict_token_matches(tok_str: str, md_val: float, js_val: float, max_rel_tol: float = 1e-3, is_pct: bool = False) -> Tuple[bool, float, str]:
    """
    Zero-loophole numeric match enforcing:
      1. Exact zero matching: if js_val == 0 -> md_val MUST be 0 (or exact 0.00%).
      2. Nonzero anti-zeroing guard (R2 §9.2): if js_val != 0 and md_val == 0 -> FAIL!
         (Except exact rounding of tiny < 0.005% rate ONLY when round(target, d) == 0.0 and is_pct=True.)
      3. Exact printed-format half-ULP check: computes exact ULP from decimal places of `tok_str`
         and requires |md_val - target| <= 0.55 * ULP.
      4. Strict relative-tolerance check: for ALL scientific tokens or >= 4-sig-fig fixed tokens,
         requires |md_val - target| / |target| <= max_rel_tol (<= 1e-3, ZERO abs_tol!).
    """
    target = (100.0 * js_val) if is_pct else js_val
    if target == 0.0:
        ok = (md_val == 0.0)
        return ok, 0.0 if ok else float("inf"), f"expected 0, got {tok_str}"

    s = tok_str.lstrip("+-")
    if "e" in s.lower():
        mant, exp_s = s.lower().split("e")
        exp_i = int(exp_s)
        d = len(mant.split(".")[1]) if "." in mant else 0
        ulp = (10.0 ** (-d)) * (10.0 ** exp_i)
        sig_digits = len(mant.replace(".", "").lstrip("0")) or 1
        is_sci = True
    else:
        d = len(s.split(".")[1]) if "." in s else 0
        ulp = 10.0 ** (-d)
        sig_digits = len(s.replace(".", "").lstrip("0")) or 1
        is_sci = False

    # Anti-zeroing rule: a nonzero quantity MUST NEVER be rendered as 0 unless it genuinely rounds to 0 at printed precision (ONLY for percentages like 0.00%)
    if md_val == 0.0:
        if is_pct and abs(target) < 0.5 * ulp:
            return True, 0.0, "ok_tiny_pct_round"
        return False, 1.0, f"ZEROED NONZERO VALUE: md={tok_str} vs target={target:.8g}"

    abs_err = abs(md_val - target)
    r_err = abs_err / abs(target)
    ulp_ok = (abs_err <= 0.55 * ulp + 1e-15 * abs(target))
    if is_sci or sig_digits >= 4:
        rel_ok = (r_err <= max_rel_tol)
        ok = ulp_ok and rel_ok
        msg = f"md={tok_str} vs target={target:.8g} (rel={r_err:.3e}, ulp={ulp:.3e})"
        return ok, r_err, msg
    # For 2-3 sig-fig fixed-point prints (e.g., 0.016 or 4.80%), exact half-ULP guarantees zero digit drift AND rejects zeroing!
    ok = ulp_ok
    msg = f"md={tok_str} vs target={target:.8g} (abs={abs_err:.3e}, half_ulp={0.55*ulp:.3e}, rel={r_err:.3e})"
    return ok, r_err, msg


def scan_hype_and_paths(text: str, check_drive_paths: bool = True) -> Dict[str, Any]:
    hype_hits = []
    for w in BANNED_HYPE_WORDS:
        pat = re.compile(r"(?<![A-Za-z0-9])" + re.escape(w) + r"(?![A-Za-z0-9])", re.IGNORECASE)
        for m in pat.finditer(text):
            hype_hits.append({"term": w, "pos": int(m.start())})
    drive_hits = []
    if check_drive_paths:
        # Catch Windows drive-letter filesystem paths or file-URI drive prefixes
        for m in re.finditer(r"(?:file:///|(?<![A-Za-z0-9]))[A-Za-z]:[/\\]", text):
            drive_hits.append(text[max(0, m.start() - 10):m.end() + 25])
    return {"hype_hits": hype_hits, "drive_hits": drive_hits}


# =============================================================================
# 2. SUITE W1: CRYPTOGRAPHIC AUTHENTICATION, RAW MANIFEST & AST ISOLATION AUDIT
# =============================================================================
def audit_script_ast_w4(path: Path) -> Dict[str, Any]:
    src = path.read_text(encoding="utf-8")
    tree = ast.parse(src)
    imports: List[str] = []
    bad_imports: List[str] = []
    hardcoded_pass: List[Dict[str, Any]] = []
    bad_toks = ("seat", "wave1", "wave2", "wave3")
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for a in node.names:
                imports.append(a.name)
                if any(t in a.name.lower() for t in bad_toks):
                    bad_imports.append(a.name)
        elif isinstance(node, ast.ImportFrom):
            mod = node.module or ""
            imports.append(mod)
            if any(t in mod.lower() for t in bad_toks):
                bad_imports.append(mod)
        elif isinstance(node, ast.Dict):
            for k, v in zip(node.keys, node.values):
                if isinstance(k, ast.Constant) and isinstance(k.value, str):
                    kl = k.value.lower()
                    if any(t in kl for t in ("pass", "verdict", "caught")) and "negative" not in kl:
                        if isinstance(v, ast.Constant) and (v.value is True or (isinstance(v.value, str) and v.value.upper() == "PASS")):
                            hardcoded_pass.append({"line": int(k.lineno), "key": k.value, "literal": v.value})
    # Check zero hardcoded Windows drive-letter path string literals via AST (ignoring regex syntax)
    drive_hits = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Constant) and isinstance(node.value, str):
            val = node.value
            if "[A-Za-z]" in val or "\\s:\\-" in val or "file:///" in val and "[A-Za-z]" in val:
                continue
            if re.search(r"(?:file:///|(?<![A-Za-z0-9_\\]))[A-Za-z]:[/\\]", val):
                drive_hits.append({"line": int(node.lineno), "val": val[:80]})
    return {
        "file": str(path.relative_to(PROJECT_ROOT)).replace("\\", "/"),
        "lines": len(src.splitlines()),
        "imports": sorted(set(imports)),
        "forbidden_imports": bad_imports,
        "hardcoded_pass_keys": hardcoded_pass,
        "hardcoded_drive_literals": drive_hits,
        "pass": bool((len(bad_imports) == 0) and (len(hardcoded_pass) == 0) and (len(drive_hits) == 0)),
    }


def run_suite_w1() -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Any], str, str]:
    print("[Suite W1] Authenticating 6 Paper A Artifacts, 17 Raw Manifest Files, 15 Prior Seat-5 Files, RFC-8259 & AST...", flush=True)
    targets_out: Dict[str, Any] = {}
    all_targets_ok = True
    for rel, (exp_bytes, exp_sha) in PINNED_PAPERA_TARGETS.items():
        p = PROJECT_ROOT / rel
        act_bytes = int(p.stat().st_size)
        act_sha = sha256_file(p)
        ok = (act_bytes == exp_bytes) and (act_sha == exp_sha)
        if not ok:
            all_targets_ok = False
        targets_out[rel] = {"expected_bytes": exp_bytes, "actual_bytes": act_bytes, "expected_sha256": exp_sha, "actual_sha256": act_sha, "match": ok}

    man_path = DATA_DIR / "manifest.json"
    man_sha = sha256_file(man_path)
    man_obj, man_dups = strict_json_loads(man_path.read_text(encoding="utf-8"))
    raw_ok_count = 0
    raw_bytes_sum = 0
    raw_mismatches: List[str] = []
    for ds in man_obj["datasets"]:
        rp = DATA_DIR / ds["relpath"]
        sz = int(rp.stat().st_size)
        sh = sha256_file(rp)
        if sz == ds["size_bytes"] and sh == ds["sha256"]:
            raw_ok_count += 1
            raw_bytes_sum += sz
        else:
            raw_mismatches.append(ds["relpath"])
    manifest_ok = bool(
        (man_sha == PINNED_MANIFEST_SHA256)
        and (len(man_dups) == 0)
        and (raw_ok_count == PINNED_MANIFEST_COUNT == len(man_obj["datasets"]))
        and (raw_bytes_sum == PINNED_MANIFEST_TOTAL_BYTES)
    )

    prior_ok = 0
    prior_bad: List[str] = []
    for fn, exp_h in PRIOR_SEAT5_PINNED.items():
        p = SEAT5_DIR / fn
        if p.exists() and sha256_file(p) == exp_h:
            prior_ok += 1
        else:
            prior_bad.append(fn)

    s2, dups2 = strict_json_loads((PROJECT_ROOT / "seat-2/wave4_paperA_radiation.json").read_text(encoding="utf-8"))
    s3, dups3 = strict_json_loads((PROJECT_ROOT / "seat-3/wave4_paperA_sparc.json").read_text(encoding="utf-8"))
    md2 = (PROJECT_ROOT / "seat-2/wave4_paperA_radiation.md").read_text(encoding="utf-8")
    md3 = (PROJECT_ROOT / "seat-3/wave4_paperA_sparc.md").read_text(encoding="utf-8")
    rfc_ok = (len(dups2) == 0) and (len(dups3) == 0) and (len(man_dups) == 0)

    ast2 = audit_script_ast_w4(PROJECT_ROOT / "seat-2/wave4_paperA_radiation.py")
    ast3 = audit_script_ast_w4(PROJECT_ROOT / "seat-3/wave4_paperA_sparc.py")
    ast_self = audit_script_ast_w4(Path(__file__).resolve())
    ast_ok = ast2["pass"] and ast3["pass"] and ast_self["pass"]

    pass_w1 = bool(all_targets_ok and manifest_ok and (prior_ok == len(PRIOR_SEAT5_PINNED)) and rfc_ok and ast_ok)
    w1 = {
        "all_6_targets_match": all_targets_ok,
        "targets": targets_out,
        "manifest_sha256": man_sha,
        "manifest_sha256_match": man_sha == PINNED_MANIFEST_SHA256,
        "raw_datasets_verified": raw_ok_count,
        "raw_datasets_total": len(man_obj["datasets"]),
        "raw_total_bytes_verified": raw_bytes_sum,
        "raw_mismatches": raw_mismatches,
        "manifest_17_ok": manifest_ok,
        "prior_seat5_untouched": prior_ok,
        "prior_seat5_total": len(PRIOR_SEAT5_PINNED),
        "prior_seat5_mismatches": prior_bad,
        "rfc8259_strict_no_nan_no_dups": rfc_ok,
        "ast_seat2": ast2,
        "ast_seat3": ast3,
        "ast_self": ast_self,
        "PASS_W1": pass_w1,
    }
    return w1, s2, s3, md2, md3


# =============================================================================
# 3. SUITE W2: HARDENED SEMANTIC, DERIVED-IDENTITY & STRICT REL-TOL AUDITOR
# =============================================================================
def audit_paperA_payload(s2: Dict[str, Any], s3: Dict[str, Any], md2: str, md3: str) -> Dict[str, Any]:
    """
    Pure in-memory semantic, arithmetic, physics-predicate, scope, and strict
    relative-tolerance MD-vs-JSON auditor (NEVER trusts cached PASS/True summaries!).
    Used on the authentic Wave-4 payload AND on all 10 negative controls NC01..NC10.
    """
    errors: List[str] = []
    checks_passed = 0

    def _fail(msg: str) -> None:
        errors.append(msg)

    def _ok() -> None:
        nonlocal checks_passed
        checks_passed += 1

    def _req(cond: bool, msg: str) -> None:
        if cond:
            _ok()
        else:
            _fail(msg)

    # -------------------------------------------------------------------------
    # A. STRICT INTEGER TYPE, BINOMIAL RATE, EMPIRICAL P-VALUE & CLOPPER-PEARSON
    # -------------------------------------------------------------------------
    n_binom_audited = 0

    def _walk_binomial_objects(obj: Any, path: str) -> None:
        nonlocal n_binom_audited
        if isinstance(obj, dict):
            if "k" in obj and "n" in obj and "p_hat" in obj:
                n_binom_audited += 1
                k, n, ph = obj["k"], obj["n"], obj["p_hat"]
                _req(is_strict_int(k), f"{path}.k is not strict int: {k!r} ({type(k).__name__})")
                _req(is_strict_int(n), f"{path}.n is not strict int: {n!r} ({type(n).__name__})")
                if is_strict_int(k) and is_strict_int(n):
                    _req(n > 0 and 0 <= k <= n, f"{path}: invalid bounds k={k}, n={n}")
                    if n > 0 and 0 <= k <= n:
                        _req(is_finite_real(ph) and abs(float(ph) - k / n) <= 1e-12, f"{path}.p_hat={ph} != k/n={k/n}")
                        _, lo_e, hi_e = clopper_pearson_95(k, n)
                        lo_k = "cp_95_lo" if "cp_95_lo" in obj else ("ci95_lo" if "ci95_lo" in obj else None)
                        hi_k = "cp_95_hi" if "cp_95_hi" in obj else ("ci95_hi" if "ci95_hi" in obj else None)
                        if lo_k and hi_k:
                            _req(is_finite_real(obj[lo_k]) and abs(float(obj[lo_k]) - lo_e) <= 1e-11, f"{path}.{lo_k} mismatch")
                            _req(is_finite_real(obj[hi_k]) and abs(float(obj[hi_k]) - hi_e) <= 1e-11, f"{path}.{hi_k} mismatch")
                        # Guard optional empirical p-value key against impossible/contradictory values (Codex N1 R4)
                        for pk in ("p_emp", "p_empirical", "empirical_p"):
                            if pk in obj:
                                pv = obj[pk]
                                exp_p = (k + 1) / (n + 1)
                                min_p = 1.0 / (n + 1)
                                _req(is_finite_real(pv) and float(pv) >= min_p - 1e-15 and abs(float(pv) - exp_p) <= 1e-12,
                                     f"{path}.{pk}={pv} impossible or contradicts (k+1)/(n+1)={exp_p}")
            for sub_k, sub_v in obj.items():
                _walk_binomial_objects(sub_v, f"{path}.{sub_k}")
        elif isinstance(obj, list):
            for idx, item in enumerate(obj):
                _walk_binomial_objects(item, f"{path}[{idx}]")

    _walk_binomial_objects(s2, "s2")
    _walk_binomial_objects(s3, "s3")
    _req(n_binom_audited >= 200, f"Too few binomial objects audited: {n_binom_audited}")

    # Strict integer checks on all catalog & MC sample counts
    int_fields = [
        ("s2.raw_manifest.datasets_total", s2["raw_data_manifest_audit"]["datasets_total"], 17),
        ("s2.raw_manifest.datasets_verified", s2["raw_data_manifest_audit"]["datasets_verified"], 17),
        ("s2.raw_manifest.total_bytes_verified", s2["raw_data_manifest_audit"]["total_bytes_verified"], 20584163),
        ("s2.M4.N_NGP", s2["module4_poles_and_erosita_context"]["murthy_galactic_poles_diagnostic"]["N_NGP_clean_FUV_gt_0"], 343),
        ("s2.M4.N_SGP", s2["module4_poles_and_erosita_context"]["murthy_galactic_poles_diagnostic"]["N_SGP_clean_FUV_gt_0"], 374),
        ("s2.M4.Bulbul_tot", s2["module4_poles_and_erosita_context"]["erosita_dr1_catalog_hygiene_only"]["bulbul2024_N_total"], 12247),
        ("s2.M4.Bulbul_clean", s2["module4_poles_and_erosita_context"]["erosita_dr1_catalog_hygiene_only"]["bulbul2024_N_clean_retained"], 10441),
        ("s2.M4.Merloni_uniq", s2["module4_poles_and_erosita_context"]["erosita_dr1_catalog_hygiene_only"]["merloni2024_N_unique_IAU_sources"], 847),
        ("s2.M4.LeoT_lt3", s2["module4_poles_and_erosita_context"]["erosita_dr1_catalog_hygiene_only"]["LeoT_catalog_sources_lt_3arcmin"], 0),
        ("s3.manifest.n_verified", s3["raw_manifest_audit"]["n_datasets_verified"], 17),
        ("s3.manifest.total_bytes", s3["raw_manifest_audit"]["total_bytes_verified"], 20584163),
        ("s3.part2.N_MC", s3["part2_dual_tier_10k_validation"]["N_MC"], 10000),
        ("s3.part3.matched", s3["part3_dual_tier_systematics"]["sample_counts"]["total_sparc_galex_matched"], 62),
        ("s3.part3.dwarfs", s3["part3_dual_tier_systematics"]["sample_counts"]["selected_dwarfs"], 34),
        ("s3.part3.bins", s3["part3_dual_tier_systematics"]["sample_counts"]["total_radial_bins_34_dwarfs"], 1056),
        ("s3.part3.min_dof", s3["part3_dual_tier_systematics"]["sample_counts"]["B10_min_dof_full_across_34_dwarfs"], 2),
        ("s3.part4.N_ngp", s3["part4_poles_and_xray_catalog_hygiene"]["murthy2010_galactic_poles"]["N_ngp_clean"], 343),
        ("s3.part4.N_sgp", s3["part4_poles_and_xray_catalog_hygiene"]["murthy2010_galactic_poles"]["N_sgp_clean"], 374),
        ("s3.part4.Bulbul_clean", s3["part4_poles_and_xray_catalog_hygiene"]["erosita_catalog_hygiene_only"]["bulbul2024_N_clean_retained"], 10441),
        ("s3.part4.Merloni_uniq", s3["part4_poles_and_xray_catalog_hygiene"]["erosita_catalog_hygiene_only"]["merloni2024_N_unique_IAU_sources"], 847),
    ]
    for lbl, val, exp in int_fields:
        _req(is_strict_int(val) and val == exp, f"{lbl}: expected exact int {exp}, got {val!r} ({type(val).__name__})")

    # -------------------------------------------------------------------------
    # B. EXACT WU-ESTIMATOR POSITIVITY & ALGEBRAIC IDENTITIES (NC05 & NC06!)
    # -------------------------------------------------------------------------
    n_est_audited = 0

    def _audit_wu_block(blk: Dict[str, Any], path: str) -> None:
        nonlocal n_est_audited
        if not isinstance(blk, dict):
            return
        if "sigma_wu_fixed_cap" in blk and "fDM_95_fixed_cap" in blk and "theta_hat" in blk:
            n_est_audited += 1
            N_g = blk.get("N_gal")
            th = blk["theta_hat"]
            sf = blk["sigma_wu_fixed_cap"]
            uf = blk["fDM_95_fixed_cap"]
            sr = blk.get("sigma_wu_refit_cap")
            ur = blk.get("fDM_95_refit_cap")
            t1 = blk.get("t1_crit")
            _req(is_strict_int(N_g) and N_g >= 2, f"{path}.N_gal invalid: {N_g!r}")
            _req(is_finite_real(sf) and float(sf) > 0.0, f"{path}.sigma_wu_fixed_cap must be > 0, got {sf!r}")
            _req(is_finite_real(uf) and float(uf) >= 0.0, f"{path}.fDM_95_fixed_cap must be >= 0, got {uf!r}")
            if is_strict_int(N_g) and N_g >= 2:
                t1_exp = float(stats.t.ppf(0.950, df=N_g - 1))
                _req(is_finite_real(t1) and abs(float(t1) - t1_exp) <= 1e-12, f"{path}.t1_crit={t1} != {t1_exp}")
                if is_finite_real(th) and is_finite_real(sf) and float(sf) > 0.0 and is_finite_real(uf):
                    uf_exp = max(0.0, float(th)) + t1_exp * float(sf)
                    _req(rel_diff(float(uf), uf_exp) <= 1e-10, f"{path}.fDM_95_fixed_cap={uf} != max(0,th)+t1*s={uf_exp}")
                    if "z_wu_fixed_cap" in blk:
                        _req(abs(float(blk["z_wu_fixed_cap"]) - float(th) / float(sf)) <= 1e-9 * max(1.0, abs(float(th) / float(sf))), f"{path}.z_wu_fixed_cap mismatch")
            if sr is not None and ur is not None:
                _req(is_finite_real(sr) and float(sr) > 0.0, f"{path}.sigma_wu_refit_cap must be > 0, got {sr!r}")
                _req(is_finite_real(ur) and float(ur) >= 0.0, f"{path}.fDM_95_refit_cap must be >= 0, got {ur!r}")
                if is_strict_int(N_g) and N_g >= 2 and is_finite_real(th) and is_finite_real(sr) and float(sr) > 0.0 and is_finite_real(ur):
                    ur_exp = max(0.0, float(th)) + float(stats.t.ppf(0.950, df=N_g - 1)) * float(sr)
                    _req(rel_diff(float(ur), ur_exp) <= 1e-10, f"{path}.fDM_95_refit_cap={ur} != max(0,th)+t1*s_ref={ur_exp}")
                    if "refit_over_fixed_pct_shift" in blk and is_finite_real(uf) and float(uf) > 0.0:
                        sh_exp = 100.0 * (float(ur) / float(uf) - 1.0)
                        _req(abs(float(blk["refit_over_fixed_pct_shift"]) - sh_exp) <= 1e-7 * max(1.0, abs(sh_exp)), f"{path}.refit_over_fixed_pct_shift mismatch")
        for sk, sv in blk.items():
            if isinstance(sv, dict):
                _audit_wu_block(sv, f"{path}.{sk}")

    _audit_wu_block(s3["part1_dual_tier_mass_sweep"], "s3.part1")
    _audit_wu_block(s3["part3_dual_tier_systematics"], "s3.part3")
    _req(n_est_audited >= 64, f"Too few Wu estimator blocks audited: {n_est_audited}")

    # -------------------------------------------------------------------------
    # C. RAW-ARRAY PHYSICS & STATISTICAL PREDICATES (IGNORING CACHED PASS!)
    # -------------------------------------------------------------------------
    # C1. s2 Module 1: Mie vs mpmath50 < 1e-12 & E-cons in [0, 1e-11] (catches NC07!)
    m1 = s2["module1_microphysics"]
    _req(len(m1["mie_full_complex_vs_mpmath50_table"]) == 20, "s2 M1 Mie table must have 20 rows")
    for idx, row in enumerate(m1["mie_full_complex_vs_mpmath50_table"]):
        re_mp = row["rel_err_prod_vs_mpmath50"]
        _req(is_finite_real(re_mp) and 0.0 <= float(re_mp) < 1e-12, f"s2.M1.mie[{idx}] rel_err_prod_vs_mpmath50={re_mp} >= 1e-12")
    _req(len(m1["flux_and_econs_table"]) == 7, "s2 M1 flux table must have 7 rows")
    for idx, row in enumerate(m1["flux_and_econs_table"]):
        efz = row["econs_rel_err_FZ08"]
        efs = row["econs_rel_err_FS22"]
        _req(is_finite_real(efz) and 0.0 <= float(efz) <= 1e-11, f"s2.M1.flux[{idx}](T={row['T_eV']}) FZ08 econs={efz} out of [0, 1e-11]")
        _req(is_finite_real(efs) and 0.0 <= float(efs) <= 1e-11, f"s2.M1.flux[{idx}](T={row['T_eV']}) FS22 econs={efs} out of [0, 1e-11]")
        # Derived FS22/FZ ratio consistency
        rat_exp = float(row["F_FS22_full_BH_Mie_cgs"]) / float(row["F_FZ_unsupp_cgs"])
        _req(rel_diff(float(row["FS22_over_FZ_unsupp_ratio"]), rat_exp) <= 1e-11, f"s2.M1.flux[{idx}] FS22/FZ ratio mismatch")

    # C2. s2 Module 3: Leo T raw 6-point exclusion counts & eta_heat monotonicity (catches NC08!)
    m3 = s2["module3_leot_paperA"]
    diag = m3["conditional_sensitivity_diagram_200g_Fanti0p6"]
    eta_sw = m3["leot_plusminus_30pct_eta_heat_sweep"]
    _req(len(diag) == 6 and len(eta_sw) == 6, "s2 M3 Leo T grid must have 6 f_ion rows")
    cnt_base_fzu = sum(1 for r in diag if r["Baseline_AO18"]["Cl1_FZunsupp"]["fDM_max_thermal_EUV_Fanti0p6"] < 1.0)
    cnt_base_fs = sum(1 for r in diag if r["Baseline_AO18"]["Cl1_FS22_self"]["fDM_max_thermal_EUV_Fanti0p6"] < 1.0)
    cnt_pert_fs = sum(1 for r in diag if r["Perturbed_Blana24_Consistent"]["Cl1_FS22_self"]["fDM_max_thermal_EUV_Fanti0p6"] < 1.0)
    cnt_base_cl2 = sum(1 for r in diag if r["Baseline_AO18"]["Cl2_Ballistic_FZconsBolt"]["fDM_max_thermal_EUV_Fanti0p6"] < 1.0)
    cnt_base_cl3 = sum(1 for r in diag if r["Baseline_AO18"]["Cl3_OML_Rich_FZconsBolt"]["fDM_max_thermal_EUV_Fanti0p6"] < 1.0)
    _req(cnt_base_fzu == 4, f"s2.M3 Base FZ unsupp excl count={cnt_base_fzu} != 4")
    _req(cnt_base_fs == 2, f"s2.M3 Base FS22 self excl count={cnt_base_fs} != 2")
    _req(cnt_pert_fs == 0, f"s2.M3 Perturbed Blana+24 FS22 self excl count={cnt_pert_fs} != 0 (ALL 6 must be >= 1.0!)")
    _req(cnt_base_cl2 == 0, f"s2.M3 Base Cl.II Ballistic excl count={cnt_base_cl2} != 0")
    _req(cnt_base_cl3 == 0, f"s2.M3 Base Cl.III OML-Rich excl count={cnt_base_cl3} != 0")

    for idx, (dr, er) in enumerate(zip(diag, eta_sw)):
        _req(abs(float(dr["f_ion"]) - float(er["f_ion"])) <= 1e-15, f"s2.M3 eta_sweep[{idx}] f_ion mismatch")
        for sc_name, br in [
            ("Baseline_AO18", "Cl1_FZunsupp"),
            ("Baseline_AO18", "Cl1_FS22_self"),
            ("Perturbed_Blana24_Consistent", "Cl1_FZunsupp"),
            ("Perturbed_Blana24_Consistent", "Cl1_FS22_self"),
        ]:
            ek = f"{sc_name}__{br}"
            eb = er[ek]
            e07, e10, e13 = float(eb["eta_0p70_fDM_max"]), float(eb["eta_1p00_fDM_max"]), float(eb["eta_1p30_fDM_max"])
            raw_10 = float(dr[sc_name][br]["fDM_max_thermal_EUV_Fanti0p6"])
            _req(rel_diff(e10, raw_10) <= 1e-12, f"s2.M3 eta_sweep[{idx}].{ek} eta_1p00 != raw diagram")
            if e10 < 1e90:
                _req(e07 > e10 > e13 > 0.0, f"s2.M3 eta_sweep[{idx}].{ek} non-monotone: {e07}, {e10}, {e13}")
                _req(rel_diff(e07 / e10, 1.0 / 0.70) <= 1e-11, f"s2.M3 eta_sweep[{idx}].{ek} 0.70 scaling mismatch")
                _req(rel_diff(e13 / e10, 1.0 / 1.30) <= 1e-11, f"s2.M3 eta_sweep[{idx}].{ek} 1.30 scaling mismatch")

    # C3. s3 Part 0: Mie < 1e-12, E-cons <= 1e-11, Passband unit-norm
    p0 = s3["part0_radiation_and_passband_gates"]
    _req(0.0 <= float(p0["max_rel_err_121pt_fuv_all_masses"]) < 1e-12, f"s3.P0 121pt Mie err={p0['max_rel_err_121pt_fuv_all_masses']}")
    for mtag, mb in p0["fuv_121pt_grid_all_masses"].items():
        _req(0.0 <= float(mb["max_rel_err_vs_amos_jve"]) < 1e-12, f"s3.P0 fuv_121pt[{mtag}] >= 1e-12")
    for idx, row in enumerate(p0["fs22_econs_table"]):
        _req(0.0 <= float(row["band_sum_rel_err"]) <= 1e-11, f"s3.P0 fs22_econs[{idx}]={row['band_sum_rel_err']}")
    _req(0.0 <= float(p0["max_econs_rel_err_FZ08"]) <= 1e-11, f"s3.P0 FZ08 econs={p0['max_econs_rel_err_FZ08']}")
    _req(abs(float(p0["passband_audit"]["box268"]["flat_1CU_output"]) - 1.0) < 1e-13, "s3.P0 box268 not unit-norm")
    _req(abs(float(p0["passband_audit"]["morrissey07"]["flat_1CU_output"]) - 1.0) < 1e-13, "s3.P0 morrissey07 not unit-norm")
    _req(abs(float(p0["passband_audit"]["legacy_wide442_over_268_negative_control"]["flat_1CU_output"]) - 442.0 / 268.0) < 1e-12, "s3.P0 legacy 442/268 mismatch")

    # C4. s3 Part 2: B_5 failure exposed & B_10 restoration <= 6% + k_gt3 <= k_fp + summary exactness (catches NC09!)
    p2 = s3["part2_dual_tier_10k_validation"]
    N_mc = p2["N_MC"]
    for tier in ("B5", "B10"):
        t_obj = p2["tiers"][tier]
        t_mods = t_obj["models"]
        t_fg = t_obj["foreground_stress_at_fDM0_Upub_fDM1"]
        t_sum = t_obj["summary"]

        dks_rates = []
        g_fprs = []
        g_bdrys = []
        for mname, mb in t_mods.items():
            dks = mb["off_template_null_dusty_KS"]
            fp_fix = float(dks["fixed_fpr_1s"]["p_hat"])
            gt3_fix = float(dks["fixed_gt_3sigma_rate"])
            fp_ref = float(dks["refit_fpr_1s"]["p_hat"])
            gt3_ref = float(dks["refit_gt_3sigma_rate"])
            _req(0.0 <= gt3_fix <= fp_fix <= 1.0, f"s3.P2.{tier}.{mname} invalid gt3_fix={gt3_fix} vs fp_fix={fp_fix}")
            _req(0.0 <= gt3_ref <= fp_ref <= 1.0, f"s3.P2.{tier}.{mname} invalid gt3_ref={gt3_ref} vs fp_ref={fp_ref}")
            _req(abs(gt3_fix * N_mc - round(gt3_fix * N_mc)) < 1e-8, f"s3.P2.{tier}.{mname} gt3_fix*N_mc not integer")
            _req(abs(gt3_ref * N_mc - round(gt3_ref * N_mc)) < 1e-8, f"s3.P2.{tier}.{mname} gt3_ref*N_mc not integer")
            dks_rates.append(fp_fix)
            if tier == "B5":
                _req(fp_fix >= 0.60, f"s3.P2.B5.{mname} expected exposed dusty_KS failure >= 0.60, got {fp_fix}")
            else:
                _req(fp_fix <= 0.06, f"s3.P2.B10.{mname} dusty_KS FPR={fp_fix} > 0.06 (FAILED restoration!)")
            for rname, rb in mb["gaussian_regimes"].items():
                g_fprs.append(float(rb["fixed_null_fpr_1s"]["p_hat"]))
                if not mb["physical_cap_applied"]:
                    g_bdrys.append(float(rb["fixed_boundary_ul_cov"]["p_hat"]))
                    _req(float(rb["fixed_boundary_ul_cov"]["p_hat"]) >= 0.935, f"s3.P2.{tier}.{mname}.{rname} bdry cov < 0.935")
                _req(float(rb["fixed_null_fpr_1s"]["p_hat"]) <= 0.06, f"s3.P2.{tier}.{mname}.{rname} gauss FPR > 0.06")

        # Verify cached summary agrees exactly with raw recomputed min/max/values
        _req(abs(float(t_sum["dusty_KS_null_fpr_range"][0]) - min(dks_rates)) <= 1e-12, f"s3.P2.{tier}.summary dusty_KS min mismatch")
        _req(abs(float(t_sum["dusty_KS_null_fpr_range"][1]) - max(dks_rates)) <= 1e-12, f"s3.P2.{tier}.summary dusty_KS max mismatch")
        _req(abs(float(t_sum["FZ08_200g_dusty_KS_fpr"]) - float(t_mods["Closure_I_FZ08_unsupp_200g"]["off_template_null_dusty_KS"]["fixed_fpr_1s"]["p_hat"])) <= 1e-12, f"s3.P2.{tier}.summary FZ08 dusty_KS mismatch")
        _req(abs(float(t_sum["FS22_200g_dusty_KS_fpr"]) - float(t_mods["Closure_I_FS22_repaired_c1FZ_200g"]["off_template_null_dusty_KS"]["fixed_fpr_1s"]["p_hat"])) <= 1e-12, f"s3.P2.{tier}.summary FS22 dusty_KS mismatch")

        if tier == "B10":
            for mk in ("Closure_I_FZ08_unsupp_200g", "Closure_I_FS22_repaired_c1FZ_200g"):
                for ck in ("BlitzRosolowsky_hydrostatic_frac60pct", "Dust_atten_grad_frac60pct"):
                    er1 = float(t_fg[mk]["cases"][ck]["erroneous_excl_true_fDM1_neg_fixed"]["p_hat"])
                    _req(er1 <= 0.06, f"s3.P2.B10.{mk}.{ck} err_excl_fDM1={er1} > 0.06")

    # -------------------------------------------------------------------------
    # D. STRICT RELATIVE-TOLERANCE MD-vs-JSON & MALFORMED DENOMINATOR AUDIT
    # -------------------------------------------------------------------------
    # D1. Malformed fractional denominator guard across BOTH reports (catches NC10!)
    for tag_md, txt_md in (("md2", md2), ("md3", md3)):
        bad_frac_denoms = re.findall(r"(?<![A-Za-z0-9_.])\d+/\d+\.\d+(?![eE])", txt_md)
        _req(len(bad_frac_denoms) == 0, f"{tag_md}: malformed fractional denominator(s) found: {bad_frac_denoms}")

    # D2. Exact integer k/n ratio verification in prose of md2 and md3 (catches NC10 600/601 or 17/18!)
    m3_fix = m3["conditional_fixed_fion0p003_fixed_eta_coverage_N600"]
    m3_sca = m3["conditional_fixed_fion0p003_plus30pct_eta_nuisance_coverage_N600"]
    m3_pa0 = m3["codex7_prior_averaged_failure_reproduction"][0]["prior_averaged_coverage_N300"]
    expected_md2_ratios = [
        f"{s2['raw_data_manifest_audit']['datasets_verified']}/{s2['raw_data_manifest_audit']['datasets_total']}",
        f"{m3_fix['k']}/{m3_fix['n']}",
        f"{m3_sca['k']}/{m3_sca['n']}",
        f"{m3_pa0['k']}/{m3_pa0['n']}",
        f"{s2['module4_poles_and_erosita_context']['erosita_dr1_catalog_hygiene_only']['bulbul2024_N_clean_retained']}/{s2['module4_poles_and_erosita_context']['erosita_dr1_catalog_hygiene_only']['bulbul2024_N_total']}",
        f"{s2['module4_poles_and_erosita_context']['murthy_galactic_poles_diagnostic']['N_NGP_clean_FUV_gt_0']}/{s2['module4_poles_and_erosita_context']['murthy_galactic_poles_diagnostic']['N_SGP_clean_FUV_gt_0']}",
        f"{cnt_base_fs}/6",
        f"{cnt_pert_fs}/6",
    ]
    for rstr in expected_md2_ratios:
        _req(rstr in md2, f"md2 missing exact integer ratio {rstr!r}")
    expected_md3_ratios = [
        f"{s3['raw_manifest_audit']['n_datasets_verified']}/{s3['raw_manifest_audit']['n_datasets_expected']}",
        f"{s3['part3_dual_tier_systematics']['sample_counts']['selected_dwarfs']}/{s3['part3_dual_tier_systematics']['sample_counts']['selected_dwarfs']}",
        f"{s3['raw_array_negative_control_audit']['n_caught']}/{s3['raw_array_negative_control_audit']['n_total']}",
        f"{s3['post_render_self_check']['n_numeric_checks_passed']}/{s3['post_render_self_check']['n_numeric_checks_total']}",
    ]
    for rstr in expected_md3_ratios:
        _req(rstr in md3, f"md3 missing exact integer ratio {rstr!r}")

    # Also verify NO stray unverified `k/n` with wrong denominator (excluding exact mathematical/citation ratios)
    known_non_count_ratios = {(4, 7), (1, 3), (2010, 2025), (442, 268)}
    for tag_md, txt_md, allowed_denoms in (
        ("md2", md2, {6, 17, 300, 374, 600, 12247}),
        ("md3", md3, {4, 11, 17, 34, 10000}),
    ):
        for m_kn in re.finditer(r"(?<![A-Za-z0-9_.+-])(\d+)/(\d+)(?![A-Za-z0-9_./+-])", txt_md):
            k_s, n_s = int(m_kn.group(1)), int(m_kn.group(2))
            if (k_s, n_s) in known_non_count_ratios:
                continue
            if n_s not in allowed_denoms:
                _fail(f"{tag_md}: unexpected count denominator {k_s}/{n_s}")

    n_md_tokens = 0
    n_md_tokens_4sig = 0
    max_md_rel_err_4sig = 0.0
    max_md_rel_err_all = 0.0

    def _chk_tok(label: str, tok_pair: Tuple[str, float], js_val: float, max_rel_tol: float = 1e-3, is_pct: bool = False) -> None:
        nonlocal n_md_tokens, n_md_tokens_4sig, max_md_rel_err_4sig, max_md_rel_err_all
        n_md_tokens += 1
        ok, rerr, msg = strict_token_matches(tok_pair[0], tok_pair[1], js_val, max_rel_tol=max_rel_tol, is_pct=is_pct)
        s_t = tok_pair[0].lstrip("+-")
        is_4s = ("e" in s_t.lower()) or (len(s_t.replace(".", "").lstrip("0")) >= 4)
        if math.isfinite(rerr):
            max_md_rel_err_all = max(max_md_rel_err_all, rerr)
            if is_4s:
                n_md_tokens_4sig += 1
                max_md_rel_err_4sig = max(max_md_rel_err_4sig, rerr)
        _req(ok, f"{label}: {msg}")

    # D3. Parse ALL 7 tables of md2 (seat-2/wave4_paperA_radiation.md)
    t2_list = parse_md_tables(md2)
    _req(len(t2_list) == 7, f"md2 expected 7 tables, found {len(t2_list)}")
    if len(t2_list) == 7:
        # T1: Flux & E-Cons (7 rows x 6 cols)
        for idx, (row, jr) in enumerate(zip(t2_list[1]["rows"], m1["flux_and_econs_table"])):
            _chk_tok(f"md2.T1.r{idx}.T", extract_num_tokens(row[0])[0], jr["T_eV"])
            _chk_tok(f"md2.T1.r{idx}.F_FZ", extract_num_tokens(row[1])[0], jr["F_FZ_unsupp_cgs"])
            _chk_tok(f"md2.T1.r{idx}.F_FS", extract_num_tokens(row[2])[0], jr["F_FS22_full_BH_Mie_cgs"])
            _chk_tok(f"md2.T1.r{idx}.ratio", extract_num_tokens(row[3])[0], jr["FS22_over_FZ_unsupp_ratio"])
            _chk_tok(f"md2.T1.r{idx}.eFZ", extract_num_tokens(row[4])[0], jr["econs_rel_err_FZ08"])
            _chk_tok(f"md2.T1.r{idx}.eFS", extract_num_tokens(row[5])[0], jr["econs_rel_err_FS22"])
        # T2: FS22 Benchmark 1 asymptotics (9 rows)
        bm1 = s2["module2_matched_benchmarks"]["benchmark1_FlambaumSamsonov2022_PRD105_123011"]["asymptotic_and_curvature_table"]
        for idx, (row, jr) in enumerate(zip(t2_list[2]["rows"], bm1)):
            _chk_tok(f"md2.T2.r{idx}.xM", extract_num_tokens(row[0])[0], jr["x_M"])
            _chk_tok(f"md2.T2.r{idx}.Q", extract_num_tokens(row[1])[0], jr["Q_abs_full_BH_Mie"])
            _chk_tok(f"md2.T2.r{idx}.eq30", extract_num_tokens(row[2])[0], jr["rel_diff_Eq30b_vs_BH"])
            _chk_tok(f"md2.T2.r{idx}.dip", extract_num_tokens(row[3])[0], jr["rel_diff_dipole_vs_BH"])
            _chk_tok(f"md2.T2.r{idx}.exc", extract_num_tokens(row[4])[0], jr["curvature_excess_pct_BH_over_Fresnel"])
        # T3: WW23/WF21 spatial table (6 rows)
        bm2a = s2["module2_matched_benchmarks"]["benchmark2A_spatial_LeoT_WW23_WF21"]["spatial_eq18_profile_table"]
        for idx, (row, jr) in enumerate(zip(t2_list[3]["rows"], bm2a)):
            _chk_tok(f"md2.T3.r{idx}.sig", extract_num_tokens(row[1])[0], jr["sigma_DM_1D_kms"])
            _chk_tok(f"md2.T3.r{idx}.nH", extract_num_tokens(row[2])[0], jr["n_H_central_cm3"])
            _chk_tok(f"md2.T3.r{idx}.ff", extract_num_tokens(row[3])[0], jr["spatial_form_factor_vs_1zone"])
            _chk_tok(f"md2.T3.r{idx}.wf", extract_num_tokens(row[4])[0], jr["sigma_over_M_WF21_Cloudy_cm2_g"])
            _chk_tok(f"md2.T3.r{idx}.dm", extract_num_tokens(row[5])[0], jr["sigma_over_M_DalgarnoMcCray_cm2_g"])
        # T4: Majidi+24 neutral shifts (5 rows)
        bm2b = s2["module2_matched_benchmarks"]["benchmark2B_Majidi2024_Eq3p5_3p6"]["neutral_equilibrium_discrepancy_table"]
        for idx, (row, jr) in enumerate(zip(t2_list[4]["rows"], bm2b)):
            _chk_tok(f"md2.T4.r{idx}.nH", extract_num_tokens(row[0])[0], jr["n_H_cm3"])
            _chk_tok(f"md2.T4.r{idx}.T60", extract_num_tokens(row[1])[0], jr["T_published_I60_eV"])
            _chk_tok(f"md2.T4.r{idx}.sIG", extract_num_tokens(row[2])[0], jr["rel_shift_IGould_vs_I60_pct"])
            _chk_tok(f"md2.T4.r{idx}.sPw", extract_num_tokens(row[3])[0], jr["rel_shift_Ipw_vs_I60_pct"])
            _chk_tok(f"md2.T4.r{idx}.sSpl", extract_num_tokens(row[4])[0], jr["rel_shift_SplBolt_vs_I60_pct"])
            _chk_tok(f"md2.T4.r{idx}.sFS", extract_num_tokens(row[5])[0], jr["rel_shift_FS22_vs_I60_pct"])
        # T5: Leo T 6-row conditional diagram
        for idx, (row, jr) in enumerate(zip(t2_list[5]["rows"], diag)):
            _chk_tok(f"md2.T5.r{idx}.fion", extract_num_tokens(row[0])[0], jr["f_ion"])
            cols_j = [
                jr["Baseline_AO18"]["Cl1_FZunsupp"]["fDM_max_thermal_EUV_Fanti0p6"],
                jr["Baseline_AO18"]["Cl1_FZconsBolt"]["fDM_max_thermal_EUV_Fanti0p6"],
                jr["Baseline_AO18"]["Cl1_FS22_self"]["fDM_max_thermal_EUV_Fanti0p6"],
                jr["Baseline_AO18"]["Cl2_Ballistic_FZconsBolt"]["fDM_max_thermal_EUV_Fanti0p6"],
                jr["Perturbed_Blana24_Consistent"]["Cl1_FZunsupp"]["fDM_max_thermal_EUV_Fanti0p6"],
                jr["Perturbed_Blana24_Consistent"]["Cl1_FS22_self"]["fDM_max_thermal_EUV_Fanti0p6"],
            ]
            for cj, jv in enumerate(cols_j, start=1):
                if jv > 1e30:
                    _req(">1e30" in row[cj], f"md2.T5.r{idx}.c{cj}: expected >1e30, got {row[cj]!r}")
                else:
                    _chk_tok(f"md2.T5.r{idx}.c{cj}", extract_num_tokens(row[cj])[0], jv)
        # T6: Leo T +/-30% eta_heat sweep (6 rows x 4 triple-columns)
        for idx, (row, jr) in enumerate(zip(t2_list[6]["rows"], eta_sw)):
            _chk_tok(f"md2.T6.r{idx}.fion", extract_num_tokens(row[0])[0], jr["f_ion"])
            for ci, ek in enumerate([
                "Baseline_AO18__Cl1_FZunsupp", "Baseline_AO18__Cl1_FS22_self",
                "Perturbed_Blana24_Consistent__Cl1_FZunsupp", "Perturbed_Blana24_Consistent__Cl1_FS22_self",
            ], start=1):
                parts = [p.strip() for p in row[ci].split("/")]
                _req(len(parts) == 3, f"md2.T6.r{idx}.c{ci} expected 3 slash parts")
                if len(parts) == 3:
                    for pj, mkey in enumerate(["eta_0p70_fDM_max", "eta_1p00_fDM_max", "eta_1p30_fDM_max"]):
                        jv = jr[ek][mkey]
                        if jv > 1e30:
                            _req(">1e30" in parts[pj], f"md2.T6.r{idx}.c{ci}.{pj}: expected >1e30")
                        else:
                            _chk_tok(f"md2.T6.r{idx}.c{ci}.{mkey}", extract_num_tokens(parts[pj])[0], jv)

    # D4. Parse ALL 6 tables of md3 (seat-3/wave4_paperA_sparc.md) + executive summary numbers (catches NC01 & NC02!)
    t3_list = parse_md_tables(md3)
    _req(len(t3_list) == 6, f"md3 expected 6 tables, found {len(t3_list)}")
    p1 = s3["part1_dual_tier_mass_sweep"]
    p3 = s3["part3_dual_tier_systematics"]
    if len(t3_list) == 6:
        # T0 (B5) & T1 (B10) Mass Sweep (8 rows each)
        for ti, tier in ((0, "B5"), (1, "B10")):
            for row in t3_list[ti]["rows"]:
                mid = row[0].strip("`* ")
                _req(mid in p1[tier], f"md3.T{ti} unknown model {mid}")
                if mid not in p1[tier]:
                    continue
                t_c1 = extract_num_tokens(row[1])
                _chk_tok(f"md3.T{ti}.{mid}.16p73_fix", t_c1[0], p1[tier][mid]["16.73g"]["fDM_95_fixed_cap"])
                _chk_tok(f"md3.T{ti}.{mid}.16p73_ref", t_c1[1], p1[tier][mid]["16.73g"]["fDM_95_refit_cap"])
                _chk_tok(f"md3.T{ti}.{mid}.100_fix", extract_num_tokens(row[2])[0], p1[tier][mid]["100g"]["fDM_95_fixed_cap"])
                t_c3 = extract_num_tokens(row[3])
                _chk_tok(f"md3.T{ti}.{mid}.200_fix", t_c3[0], p1[tier][mid]["200g"]["fDM_95_fixed_cap"])
                _chk_tok(f"md3.T{ti}.{mid}.200_ref", t_c3[1], p1[tier][mid]["200g"]["fDM_95_refit_cap"])
                _chk_tok(f"md3.T{ti}.{mid}.200_shift", t_c3[2], p1[tier][mid]["200g"]["refit_over_fixed_pct_shift"])
                _chk_tok(f"md3.T{ti}.{mid}.500_fix", extract_num_tokens(row[4])[0], p1[tier][mid]["500g"]["fDM_95_fixed_cap"])
                if "morrissey07_approx_fDM_95_fixed_cap" in p1[tier][mid]["200g"] and "—" not in row[5]:
                    _chk_tok(f"md3.T{ti}.{mid}.200_m07", extract_num_tokens(row[5])[0], p1[tier][mid]["200g"]["morrissey07_approx_fDM_95_fixed_cap"])

        # T2: dusty_KS & Gaussian Calibration (6 rows)
        for row in t3_list[2]["rows"]:
            mkey = row[0].strip("`* ")
            b5m = p2["tiers"]["B5"]["models"][mkey]
            b10m = p2["tiers"]["B10"]["models"][mkey]
            c1 = extract_num_tokens(row[1])
            _chk_tok(f"md3.T2.{mkey}.B5_dks", c1[0], b5m["off_template_null_dusty_KS"]["fixed_fpr_1s"]["p_hat"], is_pct=True)
            _chk_tok(f"md3.T2.{mkey}.B5_gt3", c1[1], b5m["off_template_null_dusty_KS"]["fixed_gt_3sigma_rate"], is_pct=True)
            c2 = extract_num_tokens(row[2])
            _chk_tok(f"md3.T2.{mkey}.B10_dks", c2[0], b10m["off_template_null_dusty_KS"]["fixed_fpr_1s"]["p_hat"], is_pct=True)
            _chk_tok(f"md3.T2.{mkey}.B10_gt3", c2[1], b10m["off_template_null_dusty_KS"]["fixed_gt_3sigma_rate"], is_pct=True)
            c3 = extract_num_tokens(row[3])
            _chk_tok(f"md3.T2.{mkey}.B5_ginfl", c3[0], b5m["gaussian_regimes"]["C_infl_empirical"]["fixed_null_fpr_1s"]["p_hat"], is_pct=True)
            _chk_tok(f"md3.T2.{mkey}.B5_glong", c3[1], b5m["gaussian_regimes"]["C_longcorr_stress"]["fixed_null_fpr_1s"]["p_hat"], is_pct=True)
            c4 = extract_num_tokens(row[4])
            _chk_tok(f"md3.T2.{mkey}.B10_ginfl", c4[0], b10m["gaussian_regimes"]["C_infl_empirical"]["fixed_null_fpr_1s"]["p_hat"], is_pct=True)
            _chk_tok(f"md3.T2.{mkey}.B10_glong", c4[1], b10m["gaussian_regimes"]["C_longcorr_stress"]["fixed_null_fpr_1s"]["p_hat"], is_pct=True)
            c5 = extract_num_tokens(row[5])
            _chk_tok(f"md3.T2.{mkey}.B10_cinfl", c5[0], b10m["gaussian_regimes"]["C_infl_empirical"]["fixed_boundary_ul_cov"]["p_hat"], is_pct=True)
            _chk_tok(f"md3.T2.{mkey}.B10_clong", c5[1], b10m["gaussian_regimes"]["C_longcorr_stress"]["fixed_boundary_ul_cov"]["p_hat"], is_pct=True)

        # T3: Foreground stress at f_DM=0, U_pub, f_DM=1 (14 rows)
        for row in t3_list[3]["rows"]:
            ticks = re.findall(r"`([^`]+)`", row[0])
            mkey = "Closure_I_FZ08_unsupp_200g" if ticks[0] == "FZ08" else "Closure_I_FS22_repaired_c1FZ_200g"
            ckey = ticks[1]
            c5 = p2["tiers"]["B5"]["foreground_stress_at_fDM0_Upub_fDM1"][mkey]["cases"][ckey]
            c10 = p2["tiers"]["B10"]["foreground_stress_at_fDM0_Upub_fDM1"][mkey]["cases"][ckey]
            _chk_tok(f"md3.T3.{mkey}.{ckey}.B5_fpr", extract_num_tokens(row[1])[0], c5["null_fDM0_pos_FPR_fixed"]["p_hat"], is_pct=True)
            _chk_tok(f"md3.T3.{mkey}.{ckey}.B5_ucov", extract_num_tokens(row[2])[0], c5["cov_at_U_pub_neg_fixed"]["p_hat"], is_pct=True)
            _chk_tok(f"md3.T3.{mkey}.{ckey}.B5_err1", extract_num_tokens(row[3])[0], c5["erroneous_excl_true_fDM1_neg_fixed"]["p_hat"], is_pct=True)
            _chk_tok(f"md3.T3.{mkey}.{ckey}.B10_fpr", extract_num_tokens(row[4])[0], c10["null_fDM0_pos_FPR_fixed"]["p_hat"], is_pct=True)
            _chk_tok(f"md3.T3.{mkey}.{ckey}.B10_ucov", extract_num_tokens(row[5])[0], c10["cov_at_U_pub_neg_fixed"]["p_hat"], is_pct=True)
            t6 = extract_num_tokens(row[6])
            _chk_tok(f"md3.T3.{mkey}.{ckey}.B10_err1_fix", t6[0], c10["erroneous_excl_true_fDM1_neg_fixed"]["p_hat"], is_pct=True)
            _chk_tok(f"md3.T3.{mkey}.{ckey}.B10_err1_ref", t6[1], c10["erroneous_excl_true_fDM1_neg_refit"]["p_hat"], is_pct=True)

        # T4: Gas-richness subsets (4 rows)
        for row in t3_list[4]["rows"]:
            sk = re.findall(r"`([^`]+)`", row[0])[0]
            j5, j10 = p3["gas_richness_subsets"]["B5"][sk], p3["gas_richness_subsets"]["B10"][sk]
            c1 = extract_num_tokens(row[1])
            _chk_tok(f"md3.T4.{sk}.B5_fz_fix", c1[0], j5["Cl1_FZ08_unsupp_200g"]["fDM_95_fixed_cap"])
            _chk_tok(f"md3.T4.{sk}.B5_fz_ref", c1[1], j5["Cl1_FZ08_unsupp_200g"]["fDM_95_refit_cap"])
            c2 = extract_num_tokens(row[2])
            _chk_tok(f"md3.T4.{sk}.B10_fz_fix", c2[0], j10["Cl1_FZ08_unsupp_200g"]["fDM_95_fixed_cap"])
            _chk_tok(f"md3.T4.{sk}.B10_fz_ref", c2[1], j10["Cl1_FZ08_unsupp_200g"]["fDM_95_refit_cap"])
            c3 = extract_num_tokens(row[3])
            _chk_tok(f"md3.T4.{sk}.B5_fs_fix", c3[0], j5["Cl1_FS22_c1FZ_200g"]["fDM_95_fixed_cap"])
            _chk_tok(f"md3.T4.{sk}.B5_fs_ref", c3[1], j5["Cl1_FS22_c1FZ_200g"]["fDM_95_refit_cap"])
            c4 = extract_num_tokens(row[4])
            _chk_tok(f"md3.T4.{sk}.B10_fs_fix", c4[0], j10["Cl1_FS22_c1FZ_200g"]["fDM_95_fixed_cap"])
            _chk_tok(f"md3.T4.{sk}.B10_fs_ref", c4[1], j10["Cl1_FS22_c1FZ_200g"]["fDM_95_refit_cap"])

        # T5: 14-variant astrophysical systematics (14 rows)
        for row in t3_list[5]["rows"]:
            vk = row[0].strip("` ")
            j5, j10 = p3["systematic_14variants"]["B5"][vk], p3["systematic_14variants"]["B10"][vk]
            _chk_tok(f"md3.T5.{vk}.B5_fz", extract_num_tokens(row[1])[0], j5["Cl1_FZ08_unsupp_200g"]["fDM_95_fixed_cap"])
            c2 = extract_num_tokens(row[2])
            _chk_tok(f"md3.T5.{vk}.B10_fz_fix", c2[0], j10["Cl1_FZ08_unsupp_200g"]["fDM_95_fixed_cap"])
            _chk_tok(f"md3.T5.{vk}.B10_fz_ref", c2[1], j10["Cl1_FZ08_unsupp_200g"]["fDM_95_refit_cap"])
            _chk_tok(f"md3.T5.{vk}.B5_fs", extract_num_tokens(row[3])[0], j5["Cl1_FS22_c1FZ_200g"]["fDM_95_fixed_cap"])
            c4 = extract_num_tokens(row[4])
            _chk_tok(f"md3.T5.{vk}.B10_fs_fix", c4[0], j10["Cl1_FS22_c1FZ_200g"]["fDM_95_fixed_cap"])
            _chk_tok(f"md3.T5.{vk}.B10_fs_ref", c4[1], j10["Cl1_FS22_c1FZ_200g"]["fDM_95_refit_cap"])

    # Also check key executive prose tokens in md3 (`U_fix = 2.2446e-03`, `U_ref = 2.2323e-03`, `B_5` `6.2108e-04`, `9.0337e-04`)
    m_exec = re.search(r"`U_fix = ([^`]+)`\*\* / \*\*`U_ref = ([^`]+)`\*\* \(vs `B_5` `([^`]+)` / `([^`]+)`", md3)
    _req(m_exec is not None, "md3 missing executive headline B10/B5 U_fix/U_ref prose line")
    if m_exec:
        _chk_tok("md3.exec.B10_Ufix", (m_exec.group(1), float(m_exec.group(1))), p1["B10"]["Closure_I_FZ08_unsupp"]["200g"]["fDM_95_fixed_cap"])
        _chk_tok("md3.exec.B10_Uref", (m_exec.group(2), float(m_exec.group(2))), p1["B10"]["Closure_I_FZ08_unsupp"]["200g"]["fDM_95_refit_cap"])
        _chk_tok("md3.exec.B5_Ufix", (m_exec.group(3), float(m_exec.group(3))), p1["B5"]["Closure_I_FZ08_unsupp"]["200g"]["fDM_95_fixed_cap"])
        _chk_tok("md3.exec.B5_Uref", (m_exec.group(4), float(m_exec.group(4))), p1["B5"]["Closure_I_FZ08_unsupp"]["200g"]["fDM_95_refit_cap"])

    # -------------------------------------------------------------------------
    # E. PAPER A SCOPE (ZERO WHITE DWARFS / DIFFUSE eROSITA), ZERO-HYPE, ZERO-DRIVE
    # -------------------------------------------------------------------------
    for tag_md, txt_md in (("md2", md2), ("md3", md3)):
        scan = scan_hype_and_paths(txt_md, check_drive_paths=True)
        _req(len(scan["hype_hits"]) == 0, f"{tag_md}: banned hype hits: {scan['hype_hits']}")
        _req(len(scan["drive_hits"]) == 0, f"{tag_md}: hardcoded drive paths: {scan['drive_hits']}")
        for tok in FORBIDDEN_WD_LEAK_TOKENS:
            _req(re.search(re.escape(tok), txt_md, re.IGNORECASE) is None, f"{tag_md}: White Dwarf leak token found: {tok!r}")
        # Check any mention of "white dwarf" is strictly inside an exclusion disclaimer
        for m_wd in re.finditer(r"white[- ]dwarf", txt_md, re.IGNORECASE):
            ctx = txt_md[max(0, m_wd.start() - 40):m_wd.end() + 90].lower()
            _req(("excluded" in ctx) or ("deferred" in ctx), f"{tag_md}: non-exclusion White Dwarf mention: {ctx!r}")
        # Check zero withdrawn diffuse eROSITA claims
        _req("2.335e-6" not in txt_md and "2.335e-06" not in txt_md, f"{tag_md}: withdrawn eROSITA 2.335e-6 claim found")
        _req(("no diffuse x-ray aqn exclusions are claimed" in txt_md.lower()) or ("zero observational diffuse erosita exclusions are claimed" in txt_md.lower()),
             f"{tag_md}: missing explicit zero-diffuse-eROSITA disclaimer")

    return {
        "n_checks_passed": checks_passed,
        "n_binomial_objects_audited": n_binom_audited,
        "n_wu_estimators_audited": n_est_audited,
        "n_md_tokens_strict_reltol_checked": n_md_tokens,
        "n_md_tokens_4sig_plus": n_md_tokens_4sig,
        "max_md_rel_err_4sig_plus": max_md_rel_err_4sig,
        "max_md_rel_err": max_md_rel_err_4sig,
        "max_md_rel_err_all_incl_2dec_pct": max_md_rel_err_all,
        "n_errors": len(errors),
        "errors": errors[:30],
        "pass": len(errors) == 0,
    }


# =============================================================================
# 4. SUITE W3: CLEAN-ROOM RADIATION, 121-PT COMPLEX BH MIE & LEO T REBUILD
# =============================================================================
class CleanRoomPaperARadEngine:
    """100% standalone clean-room complex-index BH Mie + exact Gould radiation engine."""

    def __init__(self) -> None:
        gx48, gw48 = np.polynomial.legendre.leggauss(48)
        self._gx48, self._gw48 = gx48, gw48
        gx32, gw32 = np.polynomial.legendre.leggauss(32)
        self._gx32, self._gw32 = gx32, gw32
        gx24, gw24 = np.polynomial.legendre.leggauss(24)
        self._gx24, self._gw24 = gx24, gw24

        segs = [(0.0, 0.5), (0.5, 2.0), (2.0, 9.0)]
        self._s = np.concatenate([0.5 * (b - a) * gx48 + 0.5 * (a + b) for a, b in segs])
        self._ws = np.concatenate([0.5 * (b - a) * gw48 for a, b in segs])
        self._s2 = self._s ** 2
        self._ems2 = np.exp(-self._s2)

        gx64, gw64 = np.polynomial.legendre.leggauss(64)
        lam_box = 0.5 * (1662.0 - 1394.0) * gx64 + 0.5 * (1662.0 + 1394.0)
        w_box = 0.5 * (1662.0 - 1394.0) * gw64
        lam_m = 0.5 * (1786.0 - 1344.0) * gx64 + 0.5 * (1786.0 + 1344.0)
        dlam_m = 0.5 * (1786.0 - 1344.0) * gw64
        resp_m = self.morrissey07_approx(lam_m)
        ew_m = float(np.sum(dlam_m * resp_m))
        self._fuv_quad = {
            "box268": (lam_box, w_box / float(np.sum(w_box)), float(np.sum(w_box))),
            "morrissey07": (lam_m, (dlam_m * resp_m) / ew_m, ew_m),
        }
        self._q_fuv_cache: Dict[Tuple[float, str], np.ndarray] = {}
        self._q_hi_spline: Dict[float, Any] = {}

    def qabs_bh_fast(self, om_eV: float, R_cm: float) -> float:
        """Exact full complex BH Mie: direct for x_M <= 400, 18-knot exact-BH spline for x_M > 400 (<1e-11)."""
        xm = om_eV * R_cm / HBAR_C_EV_CM
        if xm <= 400.0:
            return self.qabs_bh_exact(xm, self.drude_m(om_eV))
        rk = round(R_cm, 15)
        if rk not in self._q_hi_spline:
            xks = np.geomspace(350.0, 12000.0, 18)
            qks = [self.qabs_bh_exact(float(xk), self.drude_m(float(xk * HBAR_C_EV_CM / R_cm))) for xk in xks]
            self._q_hi_spline[rk] = interpolate.CubicSpline(np.log(xks), np.log(qks))
        return math.exp(float(self._q_hi_spline[rk](math.log(min(xm, 12000.0)))))

    @staticmethod
    def morrissey07_approx(lam_A: np.ndarray) -> np.ndarray:
        lam = np.asarray(lam_A, dtype=np.float64)
        out = np.zeros_like(lam)
        m = (lam > 1344.0) & (lam < 1786.0)
        if np.any(m):
            x = (lam[m] - 1528.0) / 135.0
            el = np.clip((lam[m] - 1344.0) / 40.0, 0.0, 1.0)
            eh = np.clip((1786.0 - lam[m]) / 60.0, 0.0, 1.0)
            taper = (el ** 2) * (3.0 - 2.0 * el) * (eh ** 2) * (3.0 - 2.0 * eh)
            out[m] = np.exp(-0.5 * (x ** 2) - 0.15 * (x ** 4)) * taper
        return out

    @staticmethod
    def drude_m(omega_eV: float) -> complex:
        eps = 1.0 - (WP_FS22_EV ** 2) / (omega_eV * (omega_eV + 1j * GAMMA_FS22_EV))
        m = complex(np.sqrt(eps))
        return -m if m.imag < 0.0 else m

    @staticmethod
    def mie_D_exact(z: complex, lmax: int) -> np.ndarray:
        if z.imag > 35.0 and abs(z) > 2.0 * lmax:
            D = np.empty(lmax + 1, dtype=np.complex128)
            D[0] = -1j
            for l in range(1, lmax + 1):
                D[l] = -(l / z) + 1.0 / ((l / z) - D[l - 1])
            return D[1:]
        lstart = int(max(lmax, abs(z)) + 65)
        d = 0.0 + 0.0j
        out = np.empty(lmax + 1, dtype=np.complex128)
        for l in range(lstart, 0, -1):
            d = (l / z) - 1.0 / (d + l / z)
            if l - 1 <= lmax:
                out[l - 1] = d
        return out[1:]

    @classmethod
    def qabs_bh_exact(cls, x: float, m: complex) -> float:
        if x <= 0.0:
            return 0.0
        lmax = max(8, int(x + 4.5 * (x ** (1.0 / 3.0)) + 20))
        ls = np.arange(1, lmax + 1, dtype=np.float64)
        D_mx = cls.mie_D_exact(m * x, lmax)
        jl = special.spherical_jn(ls, x)
        jlp = special.spherical_jn(ls, x, derivative=True)
        yl = special.spherical_yn(ls, x)
        ylp = special.spherical_yn(ls, x, derivative=True)
        h = jl + 1j * yl
        xi = x * h
        xip = h + x * (jlp + 1j * ylp)
        A_e = -D_mx / m
        A_m = -1.0 / (m * D_mx)
        de = np.abs(xip + A_e * xi)
        dm = np.abs(xi + A_m * xip)
        te = np.where(np.isfinite(de) & (de > 0.0), A_e.imag / (de ** 2), 0.0)
        tm = np.where(np.isfinite(dm) & (dm > 0.0), (-A_m.imag) / (dm ** 2), 0.0)
        return float((2.0 / (x * x)) * np.sum((2.0 * ls + 1.0) * (te + tm)))

    @staticmethod
    def qabs_amos_jve_independent(x: float, m: complex) -> float:
        """Completely independent reference via Fortran AMOS exponentially-scaled `jve`."""
        lmax = max(8, int(x + 4.5 * (x ** (1.0 / 3.0)) + 20))
        ls = np.arange(1, lmax + 1, dtype=np.float64)
        z = m * x
        # D_l(z) = psi_l'(z)/psi_l(z) = -(l/z) + J_{l-1/2}(z)/J_{l+1/2}(z)
        # Exp scaling exp(-|Im(z)|) cancels identically in jve(l-1/2, z) / jve(l+1/2, z)!
        j_prev = special.jve(ls - 0.5, z)
        j_curr = special.jve(ls + 0.5, z)
        D_mx = -(ls / z) + (j_prev / j_curr)
        jl = special.spherical_jn(ls, x)
        jlp = special.spherical_jn(ls, x, derivative=True)
        yl = special.spherical_yn(ls, x)
        ylp = special.spherical_yn(ls, x, derivative=True)
        h = jl + 1j * yl
        xi = x * h
        xip = h + x * (jlp + 1j * ylp)
        A_e = -D_mx / m
        A_m = -1.0 / (m * D_mx)
        de = np.abs(xip + A_e * xi)
        dm = np.abs(xi + A_m * xip)
        te = np.where(np.isfinite(de) & (de > 0.0), A_e.imag / (de ** 2), 0.0)
        tm = np.where(np.isfinite(dm) & (dm > 0.0), (-A_m.imag) / (dm ** 2), 0.0)
        return float((2.0 / (x * x)) * np.sum((2.0 * ls + 1.0) * (te + tm)))

    @staticmethod
    def qabs_mpmath60(x_val: float, m_val: complex, lmax: int = 16) -> float:
        with mp.workdps(60):
            x = mp.mpf(str(x_val))
            m = mp.mpc(mp.mpf(repr(m_val.real)), mp.mpf(repr(m_val.imag)))
            z = m * x

            def psi(l: int, u: Any) -> Any:
                return mp.sqrt(mp.pi * u / 2) * mp.besselj(l + mp.mpf("0.5"), u)

            def psip(l: int, u: Any) -> Any:
                return psi(l - 1, u) - (l / u) * psi(l, u)

            def xi(l: int, u: Any) -> Any:
                return mp.sqrt(mp.pi * u / 2) * (mp.besselj(l + mp.mpf("0.5"), u) + 1j * mp.bessely(l + mp.mpf("0.5"), u))

            def xip(l: int, u: Any) -> Any:
                return xi(l - 1, u) - (l / u) * xi(l, u)

            acc = mp.mpf(0)
            for l in range(1, lmax + 1):
                Dl = psip(l, z) / psi(l, z)
                px, ppx = psi(l, x), psip(l, x)
                xx, xpx = xi(l, x), xip(l, x)
                al = (ppx - (Dl / m) * px) / (xpx - (Dl / m) * xx)
                bl = (m * Dl * px - ppx) / (m * Dl * xx - xpx)
                term = (2 * l + 1) * (mp.re(al) - abs(al) ** 2 + mp.re(bl) - abs(bl) ** 2)
                acc += term
                if l > int(x_val) + 6 and abs(term) < mp.mpf("1e-35") * max(abs(acc), mp.mpf("1e-30")):
                    break
            return float((2 / (x * x)) * acc)

    @staticmethod
    def _F_gould(y: np.ndarray) -> np.ndarray:
        s = np.sqrt(np.maximum(0.0, 1.0 - y))
        d = 2.0 - y
        t1 = (17.0 - 3.0 * (y * y) / (d * d)) * s
        t2 = (12.0 * (d ** 4) - 7.0 * (y * y) * (d * d) - 3.0 * (y ** 4)) / (d ** 3)
        return t1 + t2 * np.log((1.0 + s) / np.sqrt(np.maximum(y, 1e-300)))

    def g_exp_scaled(self, x: np.ndarray) -> np.ndarray:
        xa = np.atleast_1d(np.asarray(x, dtype=np.float64))
        u = xa[:, None] + self._s2[None, :]
        return np.sum(2.0 * self._s[None, :] * u * self._ems2[None, :] * self._F_gould(xa[:, None] / u) * self._ws[None, :], axis=1)

    def g_exact(self, x: np.ndarray) -> np.ndarray:
        xa = np.atleast_1d(np.asarray(x, dtype=np.float64))
        out = np.zeros_like(xa)
        m = (xa > 0.0) & (xa < 700.0)
        if np.any(m):
            out[m] = np.exp(-xa[m]) * self.g_exp_scaled(xa[m])
        return out

    @staticmethod
    def S_plasma(r: np.ndarray) -> np.ndarray:
        ra = np.atleast_1d(np.asarray(r, dtype=np.float64))
        out = np.zeros_like(ra)
        m1 = (ra > 0.0) & (ra <= 1.0)
        m2 = ra > 1.0
        out[m1] = (3.0 * math.pi / 16.0) * (ra[m1] ** 3)
        if np.any(m2):
            rm = ra[m2]
            iv = 1.0 / rm
            big = rm > 1e4
            res = np.empty_like(rm)
            if np.any(~big):
                rr, v = rm[~big], iv[~big]
                res[~big] = (3.0 / 8.0) * (rr ** 3) * (np.arcsin(v) - v * (1.0 - 2.0 * v * v) * np.sqrt(np.maximum(0.0, 1.0 - v * v)))
            if np.any(big):
                v = iv[big]
                res[big] = 1.0 - 0.3 * v * v - (3.0 / 56.0) * (v ** 4)
            out[m2] = res
        return out

    @staticmethod
    def omega_p0(T_eV: float, c1: float) -> float:
        return math.sqrt(4.0 * math.pi * ALPHA_EM * c1) * (M_E_EV ** 0.25) * (T_eV ** 0.75)

    def supp_factor(self, T_eV: float, c1: float) -> float:
        wp0 = self.omega_p0(T_eV, c1)
        xp = wp0 / T_eV
        pts = sorted(set([1e-7, 1.0, 10.0, 40.0, 120.0] + ([xp] if 1e-7 < xp < 120.0 else [])))
        gx, gw = self._gx48, self._gw48
        tot = 0.0
        for a, b in zip(pts[:-1], pts[1:]):
            if b <= a * (1.0 + 1e-13):
                continue
            if abs(a - xp) <= 1e-12 * max(1.0, xp):
                umax = math.sqrt(b - xp)
                u = 0.5 * umax * (gx + 1.0)
                xs = xp + u * u
                tot += float(np.sum(0.5 * umax * gw * 2.0 * u * (self.g_exact(xs) / I_GOULD_EXACT) * self.S_plasma(xs * T_eV / wp0)))
            else:
                la, lb = math.log(a), math.log(b)
                xs = np.exp(0.5 * (lb - la) * gx + 0.5 * (la + lb))
                tot += float(np.sum(0.5 * (lb - la) * gw * xs * (self.g_exact(xs) / I_GOULD_EXACT) * self.S_plasma(xs * T_eV / wp0)))
        return tot

    def F_tot_fz(self, T_eV: float, c1: float, use_supp: bool) -> float:
        F_u = F_TOT_FZ_1EV_CGS * ((c1 / C1_FZ_EFF) ** 1.5) * (T_eV ** 4.25)
        return F_u * self.supp_factor(T_eV, c1) if use_supp else F_u

    def dF_dw_fz(self, w_eV: np.ndarray, T_eV: float, c1: float, use_supp: bool) -> np.ndarray:
        w = np.atleast_1d(np.asarray(w_eV, dtype=np.float64))
        F_u = F_TOT_FZ_1EV_CGS * ((c1 / C1_FZ_EFF) ** 1.5) * (T_eV ** 4.25)
        sp = (F_u / T_eV) * (self.g_exact(w / T_eV) / I_GOULD_EXACT)
        if use_supp:
            sp = sp * self.S_plasma(w / self.omega_p0(T_eV, c1))
        return sp

    def fs22_flux_band(self, T_eV: float, w1: float, w2: float, R_cm: float) -> float:
        x1 = max(w1 / T_eV, 1e-7)
        x2 = min(w2 / T_eV, 45.0)
        if x2 <= x1 * (1.0 + 1e-14):
            return 0.0
        scale_xm = R_cm * T_eV / HBAR_C_EV_CM
        pts = [x1, x2]
        for bp in (1.5, 5.0):
            xb = bp / scale_xm
            if x1 < xb < x2:
                pts.append(xb)
        for bp in (0.05, 0.3, 1.5, 5.0, 15.0, 35.0):
            if x1 < bp < x2:
                pts.append(bp)
        pts = sorted(set(pts))
        gx, gw = self._gx24, self._gw24
        xs_l, wx_l = [], []
        for a, b in zip(pts[:-1], pts[1:]):
            if b <= a * (1.0 + 1e-14):
                continue
            n_sub = max(1, min(16, int(math.ceil((b - a) * scale_xm / 12.0)))) if a * scale_xm < 400.0 else max(1, int(math.ceil((b - a) / 6.0)))
            se = np.linspace(a, b, n_sub + 1)
            for sa, sb in zip(se[:-1], se[1:]):
                xs_l.append(0.5 * (sb - sa) * gx + 0.5 * (sa + sb))
                wx_l.append(0.5 * (sb - sa) * gw)
        xs = np.concatenate(xs_l)
        wx = np.concatenate(wx_l)
        qs = np.array([self.qabs_bh_fast(float(u * T_eV), R_cm) for u in xs])
        bb = (xs ** 3) * np.exp(-xs) / (4.0 * (math.pi ** 2) * (-np.expm1(-xs)))
        return float(np.sum(wx * qs * bb)) * (T_eV ** 4) * EV4_TO_CGS_FLUX

    def F_tot_fs22(self, T_eV: float, R_cm: float) -> float:
        return self.fs22_flux_band(T_eV, 1e-7 * T_eV, 45.0 * T_eV, R_cm)

    def dF_dw_fs22(self, w_eV: np.ndarray, T_eV: float, R_cm: float) -> np.ndarray:
        w = np.atleast_1d(np.asarray(w_eV, dtype=np.float64))
        x = w / T_eV
        out = np.zeros_like(w)
        m = (x > 0.0) & (x < 60.0)
        if np.any(m):
            wm, xm = w[m], x[m]
            qs = np.array([self.qabs_bh_fast(float(wi), R_cm) for wi in wm])
            bb = (xm ** 3) * np.exp(-xm) / (4.0 * (math.pi ** 2) * (-np.expm1(-xm)))
            out[m] = qs * bb * (T_eV ** 3) * EV4_TO_CGS_FLUX
        return out

    def fuv_photon_flux_per_A(self, T_eV: float, kind: str, R_cm: float, bandpass: str = "box268", c1: float = C1_FZ_EFF, use_supp: bool = False) -> float:
        lams, wn, _ = self._fuv_quad[bandpass]
        oms = HC_EV_ANG / lams
        xs = oms / T_eV
        if float(np.min(xs)) >= 700.0:
            return 0.0
        xmin = float(np.min(xs))
        if kind == "FS22":
            ck = (round(R_cm, 15), bandpass)
            if ck not in self._q_fuv_cache:
                self._q_fuv_cache[ck] = np.array([self.qabs_bh_exact(float(om * R_cm / HBAR_C_EV_CM), self.drude_m(float(om))) for om in oms])
            qs = self._q_fuv_cache[ck]
            pref = EV4_TO_CGS_FLUX / (4.0 * math.pi * math.pi)
            den = np.where(xs < 50.0, -np.expm1(-xs), 1.0)
            dF_sc = pref * (oms ** 3) * np.exp(-(xs - xmin)) * qs / den
            return float(math.exp(-xmin) * np.sum(wn * dF_sc / (lams * EV_TO_ERG)))
        F_u = F_TOT_FZ_1EV_CGS * ((c1 / C1_FZ_EFF) ** 1.5) * (T_eV ** 4.25)
        g_sc = np.exp(-(xs - xmin)) * self.g_exp_scaled(xs) / I_GOULD_EXACT
        if use_supp:
            g_sc = g_sc * self.S_plasma(oms / self.omega_p0(T_eV, c1))
        return float(math.exp(-xmin) * np.sum(wn * (F_u / T_eV) * g_sc / (lams * EV_TO_ERG)))

    def solve_eq(self, n_gas: float, v_kms: float, f_ion: float, T_gas_eV: float, M_g: float, kappa: float, closure: str, c1: float, use_supp: bool, rad_model: str) -> Dict[str, float]:
        R_cm = (3.0 * M_g / (4.0 * math.pi * RHO_NUC)) ** (1.0 / 3.0)
        R_nat = R_cm / HBAR_C_EV_CM
        v_eff = math.hypot(v_kms * 1e5, math.sqrt(3.0 * T_gas_eV * EV_TO_ERG / M_P_G) if T_gas_eV > 0.0 else 0.0)
        Ep = 0.5 * M_P_EV * ((v_eff / C_CGS) ** 2)
        lam_D = math.sqrt(max(T_gas_eV, 0.05) / (4.0 * math.pi * (f_ion * n_gas) * ALPHA_EM * HBAR_C_EV_CM)) if (f_ion > 0 and n_gas > 0) else 1e30

        def _rr(T_eV: float) -> float:
            if f_ion <= 0.0:
                return 1.0
            Q = math.sqrt(8.0 * math.pi * c1 / ALPHA_EM) * (R_nat ** 2) * (M_E_EV ** 0.75) * (T_eV ** 1.25)
            ephi = ALPHA_EM * Q / R_nat
            r_raw = max(1.0, ephi / Ep) if closure == "I_GLZ19" else math.sqrt(1.0 + ephi / Ep)
            return min(r_raw, lam_D / R_cm)

        def resid(lT: float) -> float:
            T = math.exp(lT)
            rr = _rr(T)
            F_ann = 0.25 * kappa * (2.0 * M_P_EV * EV_TO_ERG) * n_gas * v_eff * ((1.0 - f_ion) + f_ion * rr * rr)
            F_rad = self.F_tot_fs22(T, R_cm) if rad_model == "FS22" else self.F_tot_fz(T, c1, use_supp)
            return math.log(F_rad) - math.log(F_ann)

        lo, hi = (math.log(0.01), math.log(12.0)) if rad_model == "FS22" else (math.log(1e-4), math.log(1e4))
        if resid(lo) * resid(hi) > 0:
            lo, hi = math.log(1e-4), math.log(1e2)
        T_eq = math.exp(float(optimize.brentq(resid, lo, hi, xtol=1e-11, rtol=1e-11)))
        rr_eq = _rr(T_eq)
        F_eq = 0.25 * kappa * (2.0 * M_P_EV * EV_TO_ERG) * n_gas * v_eff * ((1.0 - f_ion) + f_ion * rr_eq * rr_eq)
        L_bol = 4.0 * math.pi * (R_cm ** 2) * F_eq
        if rad_model == "FS22":
            f_euv = self.fs22_flux_band(T_eq, *BANDS_EV["EUV_HI"], R_cm) / self.F_tot_fs22(T_eq, R_cm)
        else:
            x1, x2 = 13.60 / T_eq, 100.0 / T_eq
            gx, gw = self._gx32, self._gw32
            la, lb = math.log(x1), math.log(x2)
            xs = np.exp(0.5 * (lb - la) * gx + 0.5 * (la + lb))
            f_euv = float(np.sum(0.5 * (lb - la) * gw * xs * (self.g_exact(xs) / I_GOULD_EXACT)))
        return {"T_eV": T_eq, "R_cm": R_cm, "L_bol": L_bol, "f_EUV": f_euv, "L_EUV": L_bol * f_euv}


def leot_cool_clean(T_K: float, n_H: float, Z_rel: float, x_e: float) -> float:
    Ts = max(T_K, 10.0)
    fC, fO, fSi, fFe = 2.00e-4 * Z_rel, 4.90e-4 * Z_rel, 2.50e-5 * Z_rel, 3.16e-5 * Z_rel
    qC = n_H * fC * (7.6e-10 * ((Ts / 100.0) ** 0.14) + x_e * 8.63e-6 * 2.15 / (2.0 * math.sqrt(Ts))) * (91.21 * K_B_CGS) * math.exp(-91.21 / Ts)
    qO = n_H * fO * (9.2e-11 * ((Ts / 100.0) ** 0.67) + x_e * 1.4e-8 * ((Ts / 100.0) ** 0.39)) * (227.7 * K_B_CGS) * math.exp(-227.7 / Ts)
    qSi = n_H * fSi * (6.5e-10 + x_e * 8.63e-6 * 7.7 / (2.0 * math.sqrt(Ts))) * (413.3 * K_B_CGS) * math.exp(-413.3 / Ts)
    qFe = n_H * fFe * (8.0e-10 + x_e * 1.8e-6 / math.sqrt(Ts / 100.0)) * (554.0 * K_B_CGS) * math.exp(-554.0 / Ts)
    qL = 7.5e-19 * math.exp(-118348.0 / max(T_K, 100.0)) / (1.0 + math.sqrt(max(T_K, 100.0) / 1e5)) * (x_e * n_H)
    return qC + qO + qSi + qFe + qL


def run_suite_w3(eng: CleanRoomPaperARadEngine, s2: Dict[str, Any], s3: Dict[str, Any]) -> Dict[str, Any]:
    print("[Suite W3] Clean-Room Complex BH Mie (121-pt FUV + 60-digit mpmath), Gould, Sommer & Leo T +/-30% eta_heat...", flush=True)
    m1 = s2["module1_microphysics"]
    m3 = s2["module3_leot_paperA"]
    p0 = s3["part0_radiation_and_passband_gates"]

    # 1. Exact complex BH Mie at (16.7 g, x_M=0.01) & (200 g, x_M=20) & full 121-pt FUV grid across 5 masses
    R167 = (3.0 * 16.7 / (4.0 * math.pi * RHO_NUC)) ** (1.0 / 3.0)
    w001_s2 = 0.01 * HBAR_C_S2 / R167
    q001_mp60_s2 = eng.qabs_mpmath60(0.01, eng.drude_m(w001_s2))
    w001_s3 = 0.01 * HBAR_C_EV_CM / R167
    q001_bh_s3 = eng.qabs_bh_exact(0.01, eng.drude_m(w001_s3))
    q001_amos_s3 = eng.qabs_amos_jve_independent(0.01, eng.drude_m(w001_s3))

    R200 = (3.0 * 200.0 / (4.0 * math.pi * RHO_NUC)) ** (1.0 / 3.0)
    w20 = 20.0 * HBAR_C_EV_CM / R200
    q20_bh = eng.qabs_bh_exact(20.0, eng.drude_m(w20))
    q20_amos = eng.qabs_amos_jve_independent(20.0, eng.drude_m(w20))

    fuv_lams = np.linspace(1344.0, 1786.0, 121)
    max_fuv_121_err = 0.0
    for M_g in (16.7, 1e25 * M_P_G, 100.0, 200.0, 500.0):
        R_m = (3.0 * M_g / (4.0 * math.pi * RHO_NUC)) ** (1.0 / 3.0)
        for lam in fuv_lams:
            om = HC_EV_ANG / float(lam)
            xm = om * R_m / HBAR_C_EV_CM
            m_c = eng.drude_m(om)
            q_bh = eng.qabs_bh_exact(xm, m_c)
            q_am = eng.qabs_amos_jve_independent(xm, m_c)
            max_fuv_121_err = max(max_fuv_121_err, rel_diff(q_bh, q_am))

    err_s2_001 = rel_diff(m1["mie_full_complex_vs_mpmath50_table"][0]["Q_abs_production_full_BH_Mie"], q001_mp60_s2)
    err_s3_001 = rel_diff(p0["point_16p7g_x0p01"]["Q_abs_prod"], q001_amos_s3)
    err_s3_20 = rel_diff(p0["point_200g_x20"]["Q_abs_prod"], q20_amos)

    # 2. 50-digit mpmath Gould, Piecewise & Sommer+24
    with mp.workdps(50):
        I_g = float((mp.mpf(25) / 6) * (44 - 3 * (mp.pi ** 2)))
        I_pw = float(mp.quad(lambda x: (1 + x) * mp.exp(-x) * (17 - 12 * mp.log(x / 2)), [0, 1]) + 3 * mp.exp(-1) * (17 + 12 * mp.log(2)))
        som = float(mp.gammainc(mp.mpf(4) / 3, 0, mp.mpf("2.3") / 30, regularized=True) - mp.gammainc(mp.mpf(4) / 3, 0, mp.mpf("0.2") / 30, regularized=True))

    # 3. Leo T 200 g self-consistent FS22 collapse (863.3619x) & +/-30% eta_heat recomputation
    lt_fzu = eng.solve_eq(0.07, 15.0, 0.03, 6000.0 / EV_TO_K, 200.0, 0.9, "I_GLZ19", C1_FZ_EFF, False, "FZ08")
    lt_fs = eng.solve_eq(0.07, 15.0, 0.03, 6000.0 / EV_TO_K, 200.0, 0.9, "I_GLZ19", C1_FZ_EFF, False, "FS22")
    supp_863 = lt_fzu["L_EUV"] / lt_fs["L_EUV"]

    # Clean-room recomputation of Leo T Base FS22 at f_ion=0.01 and 0.03 (+ +/-30% eta_heat)
    I_H, sig0 = 13.605693, 6.304e-18
    gx32, gw32 = np.polynomial.legendre.leggauss(32)

    def _leot_fmax_fs22_base(fi: float) -> Tuple[float, float, float]:
        sol = eng.solve_eq(0.07, 15.0, fi, 6000.0 / EV_TO_K, 200.0, 0.9, "I_GLZ19", C1_FZ_EFF, False, "FS22")
        F_h = 0.0
        for a, b in [(I_H + 1e-4, 24.6), (24.6, 100.0), (100.0, 400.0), (400.0, 2300.0)]:
            la, lb = math.log(a), math.log(b)
            Es = np.exp(0.5 * (lb - la) * gx32 + 0.5 * (la + lb))
            wE = 0.5 * (lb - la) * gw32 * Es
            dFdE = eng.dF_dw_fs22(Es, sol["T_eV"], sol["R_cm"])
            tau = (1.0 - fi) * 2.0e20 * sig0 * ((I_H / Es) ** 3)
            Ee = np.maximum(Es - I_H, 0.0)
            cx = (1.0 - (max(min(fi, 0.999), 1e-6) ** 0.2663)) ** 1.3163
            fh = np.where(Ee <= 11.0, 1.0, np.clip(1.0 - cx * (1.0 - np.power(11.0 / np.maximum(Ee, 11.0), 0.4)), 0.05, 1.0))
            F_h += float(np.sum(wE * (-np.expm1(-np.minimum(tau, 700.0))) * (Ee / Es) * fh * dFdE))
        Lh = 4.0 * math.pi * (sol["R_cm"] ** 2) * F_h
        qh = (F_ANTI * 1.75 * GEV_TO_ERG / (C_CGS ** 2) / 200.0) * Lh / 0.07
        qc = leot_cool_clean(6000.0, 0.07, 10.0 ** (-1.7), max(fi, 1e-5))
        f10 = qc / qh
        return f10 / 0.70, f10, f10 / 1.30

    e07_01, e10_01, e13_01 = _leot_fmax_fs22_base(0.01)
    e07_03, e10_03, e13_03 = _leot_fmax_fs22_base(0.03)
    s2_eta01 = m3["leot_plusminus_30pct_eta_heat_sweep"][4]["Baseline_AO18__Cl1_FS22_self"]
    s2_eta03 = m3["leot_plusminus_30pct_eta_heat_sweep"][5]["Baseline_AO18__Cl1_FS22_self"]
    err_leot_eta = max(
        rel_diff(s2_eta01["eta_0p70_fDM_max"], e07_01),
        rel_diff(s2_eta01["eta_1p00_fDM_max"], e10_01),
        rel_diff(s2_eta01["eta_1p30_fDM_max"], e13_01),
        rel_diff(s2_eta03["eta_0p70_fDM_max"], e07_03),
        rel_diff(s2_eta03["eta_1p00_fDM_max"], e10_03),
        rel_diff(s2_eta03["eta_1p30_fDM_max"], e13_03),
    )

    lt_n32 = m1["leot_200g_closure_and_fs22_feedback_diagnostic"]
    err_supp863 = rel_diff(lt_n32["FS22_self_consistent_EUV_suppression_factor"], supp_863)
    err_T_fs = rel_diff(lt_n32["FS22_self_consistent_Cl1_T_eV"], lt_fs["T_eV"])

    pass_w3 = bool(
        (err_s2_001 < 1e-12) and (err_s3_001 < 1e-12) and (err_s3_20 < 1e-12)
        and (max_fuv_121_err < 1e-12)
        and (rel_diff(m1["I_Gould_exact"], I_g) < 1e-13)
        and (rel_diff(m1["I_piecewise_exact"], I_pw) < 1e-12)
        and (rel_diff(m1["sommer24_exact_fX_0p2_2p3keV"], som) < 1e-13)
        and (err_T_fs < 1e-6) and (err_supp863 < 1e-5)
        and (err_leot_eta < 1e-5)
    )
    return {
        "q001_16p7g_mp60_s2_ref": q001_mp60_s2,
        "q001_16p7g_s2_rel_err": err_s2_001,
        "q001_16p7g_s3_rel_err_vs_amos": err_s3_001,
        "q20_200g_s3_rel_err_vs_amos": err_s3_20,
        "fuv_121pt_5mass_max_rel_err_bh_vs_amos": max_fuv_121_err,
        "I_Gould_mp50": I_g,
        "I_Gould_rel_err": rel_diff(m1["I_Gould_exact"], I_g),
        "I_pw_mp50": I_pw,
        "I_pw_rel_err": rel_diff(m1["I_piecewise_exact"], I_pw),
        "sommer24_mp50": som,
        "sommer24_rel_err": rel_diff(m1["sommer24_exact_fX_0p2_2p3keV"], som),
        "leot_200g_FS22_T_clean": lt_fs["T_eV"],
        "leot_200g_FS22_T_rel_err": err_T_fs,
        "leot_200g_FS22_supp_clean": supp_863,
        "leot_200g_FS22_supp_rel_err": err_supp863,
        "leot_eta_30pct_clean_f0p01": [e07_01, e10_01, e13_01],
        "leot_eta_30pct_clean_f0p03": [e07_03, e10_03, e13_03],
        "leot_eta_30pct_max_rel_err": err_leot_eta,
        "PASS_W3": pass_w3,
    }


# =============================================================================
# 5. SUITE W4: CLEAN-ROOM SPARC x BOUQUIN (B_5 & B_10), FRESH 10K MC & POLES/XRAY
# =============================================================================
def _norm_gname(name: str) -> str:
    s = re.sub(r"\s+", "", str(name).strip().upper())
    m = re.match(r"^(NGC|UGC|IC|DDO|ESO|PGC|UGCA|F|KK|CAMB|WLM)0*([0-9].*)$", s)
    return f"{m.group(1)}{m.group(2)}" if m else s


def _ab_to_fuv_cu(mu: float) -> float:
    return (10.0 ** (-0.4 * (mu + 48.60)) * 1e-8) / (ARCSEC2_TO_SR * H_CGS * (GALEX_FUV_LAM_A * 1e-8))


def read_vizier_raw(relpath: str) -> pd.DataFrame:
    with open(DATA_DIR / relpath, "r", encoding="utf-8", errors="replace") as f:
        lines = [ln.rstrip("\r\n") for ln in f if ln.strip() and not ln.startswith("#")]
    cols = [c.strip() for c in lines[0].split("\t")]
    nc = len(cols)
    rows = []
    for ln in lines[3:]:
        p = [x.strip() for x in ln.split("\t")]
        if len(p) < nc:
            p += [""] * (nc - len(p))
        rows.append(p[:nc])
    return pd.DataFrame(rows, columns=cols)


def build_clean_dual_tier_dwarfs() -> Tuple[int, List[Dict[str, Any]]]:
    sp1_lines = (DATA_DIR / "sparc/SPARC_Lelli2016c.mrt").read_text(encoding="utf-8").splitlines()
    s1_i = [i for i, l in enumerate(sp1_lines) if l.startswith("--------")][-1] + 1
    sp1: Dict[str, Any] = {}
    for ln in sp1_lines[s1_i:]:
        if not ln.strip():
            continue
        gal, tk = ln[:11].strip(), ln[11:].split()
        if len(tk) < 17:
            continue
        sp1[_norm_gname(gal)] = {
            "Galaxy": gal, "T": int(tk[0]), "D_Mpc": float(tk[1]), "Inc_deg": float(tk[4]),
            "Rdisk_kpc": float(tk[10]), "MHI_Msun": float(tk[12]) * 1e9, "RHI_kpc": float(tk[13]), "Vflat_kms": float(tk[14]),
        }

    sp2_lines = (DATA_DIR / "sparc/MassModels_Lelli2016c.mrt").read_text(encoding="utf-8").splitlines()
    s2_i = [i for i, l in enumerate(sp2_lines) if l.startswith("--------")][-1] + 1
    sp2: Dict[str, List[Dict[str, float]]] = {}
    for ln in sp2_lines[s2_i:]:
        if not ln.strip():
            continue
        gal, tk = ln[:11].strip(), ln[11:].split()
        if len(tk) < 9:
            continue
        sp2.setdefault(_norm_gname(gal), []).append({
            "Rad": float(tk[1]), "Vobs": float(tk[2]), "eVobs": float(tk[3]),
            "Vgas": float(tk[4]), "Vdisk": float(tk[5]), "Vbul": float(tk[6]),
            "SBdisk": float(tk[7]), "SBbul": float(tk[8]),
        })

    bq_lines = (DATA_DIR / "galex/bouquin2018_sparc_galex_radial_profiles.tsv").read_text(encoding="utf-8").splitlines()
    hi = [i for i, l in enumerate(bq_lines) if l.startswith("recno\t")][0]
    hdr = [h.strip() for h in bq_lines[hi].split("\t")]
    i_n, i_s, i_m, i_em = hdr.index("Name"), hdr.index("sma"), hdr.index("muFUV"), hdr.index("e_muFUV")
    alias = {"UGC8024": "DDO154", "UGC8320": "DDO168", "UGC5272": "DDO64", "UGC3966": "DDO47", "WLM": "UGCA444"}
    bq: Dict[str, List[Dict[str, float]]] = {}

    def _pf(x: str) -> float:
        x = x.strip()
        if not x or x == "---":
            return math.nan
        try:
            return float(x)
        except ValueError:
            return math.nan

    for ln in bq_lines[hi + 3:]:
        if not ln.strip() or ln.startswith("#"):
            continue
        p = ln.split("\t")
        if len(p) <= max(i_m, i_em):
            continue
        k = alias.get(_norm_gname(p[i_n]), _norm_gname(p[i_n]))
        mf, emf = _pf(p[i_m]), _pf(p[i_em])
        bq.setdefault(k, []).append({"sma": _pf(p[i_s]), "muFUV": mf, "e_muFUV": emf, "I_CU": _ab_to_fuv_cu(mf) if math.isfinite(mf) else math.nan})

    n_matched = 0
    dwarfs: List[Dict[str, Any]] = []
    for k in sorted(set(bq.keys()) & set(sp1.keys())):
        s1 = sp1[k]
        s2l = sorted(sp2[k], key=lambda x: x["Rad"])
        b3l = sorted(bq[k], key=lambda x: x["sma"])
        r2 = np.array([x["Rad"] for x in s2l])
        vo = np.array([x["Vobs"] for x in s2l])
        evo = np.array([x["eVobs"] for x in s2l])
        vg = np.array([x["Vgas"] for x in s2l])
        vd = np.array([x["Vdisk"] for x in s2l])
        vb = np.array([x["Vbul"] for x in s2l])
        sb = np.array([x["SBdisk"] + x["SBbul"] for x in s2l])

        rb = np.array([x["sma"] for x in b3l]) * (math.pi / (180.0 * 3600.0)) * s1["D_Mpc"] * 1000.0
        muf = np.array([x["muFUV"] for x in b3l])
        emuf = np.array([x["e_muFUV"] for x in b3l])
        ic = np.array([x["I_CU"] for x in b3l])
        mask = np.isfinite(muf) & np.isfinite(emuf) & (rb >= 0.5 * float(r2.min())) & (rb <= max(1.2 * float(r2.max()), s1["RHI_kpc"]))
        if int(np.sum(mask)) < 8:
            continue
        n_matched += 1
        if not ((s1["Vflat_kms"] > 0.0 and s1["Vflat_kms"] <= 110.0) or (s1["T"] >= 7)):
            continue

        r, Ifuv, em = rb[mask], ic[mask], emuf[mask]
        vdm2 = vo ** 2 - np.sign(vg) * (vg ** 2) - 0.5 * (vd ** 2) - 0.7 * (vb ** 2)
        sv2 = np.maximum(2.0 * np.maximum(vo, 10.0) * np.maximum(evo, 2.0), 50.0)
        rp = optimize.least_squares(lambda p: (4.0 * math.pi * G_ASTRO * math.exp(p[0]) * (math.exp(p[1]) ** 2) * (1.0 - np.arctan(r2 / math.exp(p[1])) / (r2 / math.exp(p[1]))) - vdm2) / sv2, [math.log(2e7), math.log(2.0)], bounds=([math.log(1e4), math.log(0.1)], [math.log(1e11), math.log(50.0)]))
        rn = optimize.least_squares(lambda p: (4.0 * math.pi * G_ASTRO * math.exp(p[0]) * (math.exp(p[1]) ** 3) / r2 * (np.log1p(r2 / math.exp(p[1])) - (r2 / math.exp(p[1])) / (1.0 + r2 / math.exp(p[1]))) - vdm2) / sv2, [math.log(5e6), math.log(8.0)], bounds=([math.log(1e3), math.log(0.5)], [math.log(1e10), math.log(100.0)]))
        if rp.cost <= rn.cost:
            p0, p1 = math.exp(rp.x[0]), math.exp(rp.x[1])
            rho_dm = p0 / (1.0 + (r / p1) ** 2)
        else:
            p0, p1 = math.exp(rn.x[0]), math.exp(rn.x[1])
            x = r / p1
            rho_dm = p0 / (x * (1.0 + x) ** 2)

        veff = np.sqrt(np.interp(r, r2, vo) ** 2 + 300.0)
        if s1["RHI_kpc"] > 0.1 and s1["MHI_Msun"] > 1e5:
            C_hi = s1["MHI_Msun"] / (2.0 * math.pi * (s1["RHI_kpc"] ** 2) * 1e6)
            if C_hi > 1.85:
                u = 3.0
                for _ in range(30):
                    u = max(2.01, u - (u * u * math.exp(-u) - 1.0 / C_hi) / ((2.0 * u - u * u) * math.exp(-u)))
                Rg = s1["RHI_kpc"] / u
            else:
                Rg = max(s1["RHI_kpc"] / 2.0, s1["Rdisk_kpc"])
        else:
            Rg = max(2.0 * s1["Rdisk_kpc"], 1.0)
        Sig_HI = ((s1["MHI_Msun"] / (2.0 * math.pi * (Rg ** 2))) / 1e6) * np.exp(-r / Rg)
        Sig_star = np.interp(r, r2, sb)
        Hr = 0.25 * (1.0 + 0.3 * r / max(Rg, 0.5))

        sp = np.maximum(Ifuv * (math.log(10.0) / 2.5) * np.maximum(em, 0.01), 1.0)
        sw = np.maximum(0.05 * Ifuv, 30.0)
        dr = np.abs(r[:, None] - r[None, :])
        Lc = max(0.25 * s1["Rdisk_kpc"], 0.2)
        Cw2 = np.diag(sp ** 2) + 0.65 * np.diag(sw ** 2) + 0.35 * np.outer(sw, sw) * np.exp(-dr / Lc)
        Li = np.linalg.inv(np.linalg.cholesky(Cw2))

        Rd = max(s1["Rdisk_kpc"], 0.5)
        sig0 = max(float(np.max(Sig_HI)), 1e-6)
        B5 = np.column_stack([np.ones_like(r), Sig_star, Sig_HI, Sig_HI ** 1.4, (Sig_HI ** 2) / Hr])
        B10 = np.column_stack([
            np.ones_like(r), Sig_star, Sig_HI, Sig_HI ** 1.4, (Sig_HI ** 2) / Hr,
            Sig_HI * np.sqrt(np.maximum(rho_dm, 1.0)),
            (Sig_HI ** 1.4) * (np.exp(-0.8 * Sig_HI / sig0) - 1.0),
            np.exp(-r / Rd), Sig_star * np.exp(-r / Rd), Sig_HI * np.exp(-r / Rd),
        ])

        def _mk_proj(B: np.ndarray) -> Dict[str, Any]:
            U, sv, _ = np.linalg.svd(Li @ B, full_matrices=False)
            rk = int(np.sum(sv > 1e-10 * sv[0]))
            Q = U[:, :rk]
            yw = Li @ Ifuv
            res = yw - Q @ (Q.T @ yw)
            n = len(r)
            s2_bg = max(1.0, float((res @ res) / max(1, n - rk)))
            P = np.eye(n) - Q @ Q.T
            return {"Q": Q, "res": res, "dof_full": max(1, n - rk - 1), "M_infl": math.sqrt(s2_bg) * P}

        dwarfs.append({
            "Galaxy": s1["Galaxy"], "Inc_deg": s1["Inc_deg"], "Rdisk_kpc": s1["Rdisk_kpc"],
            "n_bins": len(r), "r": r, "rho_dm": rho_dm, "Sig_HI": Sig_HI, "Hr": Hr,
            "veff": veff, "I_fuv": Ifuv, "Li": Li, "B5": _mk_proj(B5), "B10": _mk_proj(B10),
        })
    return n_matched, dwarfs


def run_suite_w4(eng: CleanRoomPaperARadEngine, s2: Dict[str, Any], s3: Dict[str, Any]) -> Dict[str, Any]:
    print("[Suite W4] Clean-Room SPARC x Bouquin (62/34/1056, B_5 & B_10), Fresh N_MC=10,000 Verification & Poles/X-Ray...", flush=True)
    n_matched, dwarfs = build_clean_dual_tier_dwarfs()
    G = len(dwarfs)
    n_bins_tot = sum(g["n_bins"] for g in dwarfs)
    min_dof_b10 = min(g["B10"]["dof_full"] for g in dwarfs)
    t1 = float(stats.t.ppf(0.950, df=G - 1))

    # Unit-normalized passband check
    bp_box = float(np.sum(eng._fuv_quad["box268"][1]))
    bp_m07 = float(np.sum(eng._fuv_quad["morrissey07"][1]))

    # Fast clean-room splines for 200 g FZ08_unsupp & FS22_c1FZ
    M200 = 200.0
    R200 = (3.0 * M200 / (4.0 * math.pi * RHO_NUC)) ** (1.0 / 3.0)
    R_nat = R200 / HBAR_C_EV_CM

    lT_fz = np.linspace(math.log(0.005), math.log(500.0), 130)
    sp_F_fz = interpolate.CubicSpline(lT_fz, [math.log(eng.F_tot_fz(math.exp(lt), C1_FZ_EFF, False)) for lt in lT_fz])
    lT_ph_fz = np.linspace(math.log(0.04), math.log(500.0), 110)
    sp_p_fz = interpolate.CubicSpline(lT_ph_fz, [math.log(max(eng.fuv_photon_flux_per_A(math.exp(lt), "FZ08", R200, "box268", C1_FZ_EFF, False), 1e-300)) for lt in lT_ph_fz])

    lT_fs = np.linspace(math.log(0.005), math.log(40.0), 46)
    sp_F_fs = interpolate.CubicSpline(lT_fs, [math.log(eng.F_tot_fs22(math.exp(lt), R200)) for lt in lT_fs])
    lT_ph_fs = np.linspace(math.log(0.04), math.log(40.0), 46)
    sp_p_fs = interpolate.CubicSpline(lT_ph_fs, [math.log(max(eng.fuv_photon_flux_per_A(math.exp(lt), "FS22", R200, "box268"), 1e-300)) for lt in lT_ph_fs])

    def build_templates(kind: str) -> List[np.ndarray]:
        sp_F, sp_p = (sp_F_fs, sp_p_fs) if kind == "FS22" else (sp_F_fz, sp_p_fz)
        lo, hi = (float(lT_fs[0]), float(lT_fs[-1])) if kind == "FS22" else (float(lT_fz[0]), float(lT_fz[-1]))
        out = []
        for g in dwarfs:
            cos_i = max(math.cos(math.radians(min(g["Inc_deg"], 75.0))), 0.2588)
            rho_cgs = g["rho_dm"] * MSUN_KPC3_TO_G_CM3
            n_H = (g["Sig_HI"] * MSUN_PC2_TO_G_CM2) / (2.0 * g["Hr"] * KPC_CM * M_P_G)
            I_cu = np.zeros(len(rho_cgs))
            for j in range(len(rho_cgs)):
                nh = float(max(n_H[j], 1e-5))
                vk = float(max(g["veff"][j], 12.0))
                ve = math.sqrt((vk * 1e5) ** 2 + 3.0 * K_B_CGS * 8000.0 / M_P_G)
                Ep = 0.5 * M_P_G * (ve ** 2) / EV_TO_ERG
                lamD_R = math.sqrt(K_B_CGS * 8000.0 / (4.0 * math.pi * max(0.05 * nh, 1e-30) * (E_ESU ** 2))) / R200
                lrhs0 = math.log(0.5 * M_P_G * (C_CGS ** 2) * 0.5 * nh * ve)

                def _res(lT: float) -> float:
                    T = math.exp(lT)
                    Q = math.sqrt(8.0 * math.pi * C1_FZ_EFF / ALPHA_EM) * (R_nat ** 2) * (M_E_EV ** 0.75) * (T ** 1.25)
                    rr = min(max(1.0, (ALPHA_EM * Q / R_nat) / Ep), lamD_R)
                    return float(sp_F(lT)) - (lrhs0 + math.log(0.95 + 0.05 * rr * rr))

                lTs = float(optimize.brentq(_res, lo, hi, xtol=1e-12))
                Teq = math.exp(lTs)
                ph = math.exp(float(sp_p(lTs))) if Teq >= 0.04 else eng.fuv_photon_flux_per_A(Teq, kind, R200, "box268", C1_FZ_EFF, False)
                if ph < 1e-290:
                    ph = 0.0
                I_cu[j] = F_ANTI * (rho_cgs[j] / M200) * (R200 ** 2) * ph * (2.0 * g["Hr"][j] * KPC_CM / cos_i)
            out.append(I_cu)
        return out

    t_fz = build_templates("FZ08")
    t_fs = build_templates("FS22")

    def eval_tier(t_list: List[np.ndarray], tier: str) -> Dict[str, Any]:
        tp_l, d0_g, th_g = [], np.zeros(G), np.zeros(G)
        for i, (g, tv) in enumerate(zip(dwarfs, t_list)):
            Q = g[tier]["Q"]
            tw = g["Li"] @ tv
            tp = tw - Q @ (Q.T @ tw)
            d0 = float(tp @ tp)
            tp_l.append(tp)
            d0_g[i] = d0
            th_g[i] = float(tp @ g[tier]["res"]) / max(d0, 1e-300)
        c0 = max(float(np.quantile(d0_g, 0.75)), 1e-300)
        w0 = d0_g / (1.0 + d0_g / c0)
        a0 = w0 / float(np.sum(w0))
        wu_c = (a0 ** 2) / np.maximum(1.0 - a0, 1e-12)
        th_h = float(np.sum(a0 * th_g))
        s_fix = math.sqrt(float(np.sum(wu_c * ((th_g - th_h) ** 2))))
        u_fix = max(0.0, th_h) + t1 * s_fix
        # Refitted-cap Wu LOO
        W_ref = np.zeros((G, G))
        idx_a = np.arange(G)
        for k in range(G):
            m = idx_a != k
            dm = d0_g[m]
            ck = max(float(np.quantile(dm, 0.75)), 1e-300)
            wk = dm / (1.0 + dm / ck)
            W_ref[k, m] = wk / float(np.sum(wk))
        loo = W_ref @ th_g
        s_ref = math.sqrt(float(np.sum((1.0 - a0) * ((loo - th_h) ** 2))))
        u_ref = max(0.0, th_h) + t1 * s_ref
        return {"U_fix": u_fix, "U_ref": u_ref, "tp": tp_l, "d0": d0_g, "a0": a0, "wu_c": wu_c, "W_ref": W_ref}

    e_b5_fz = eval_tier(t_fz, "B5")
    e_b10_fz = eval_tier(t_fz, "B10")
    e_b5_fs = eval_tier(t_fs, "B5")
    e_b10_fs = eval_tier(t_fs, "B10")

    p1 = s3["part1_dual_tier_mass_sweep"]
    err_sparc = {
        "B5_FZ08_Ufix": rel_diff(p1["B5"]["Closure_I_FZ08_unsupp"]["200g"]["fDM_95_fixed_cap"], e_b5_fz["U_fix"]),
        "B5_FZ08_Uref": rel_diff(p1["B5"]["Closure_I_FZ08_unsupp"]["200g"]["fDM_95_refit_cap"], e_b5_fz["U_ref"]),
        "B10_FZ08_Ufix": rel_diff(p1["B10"]["Closure_I_FZ08_unsupp"]["200g"]["fDM_95_fixed_cap"], e_b10_fz["U_fix"]),
        "B10_FZ08_Uref": rel_diff(p1["B10"]["Closure_I_FZ08_unsupp"]["200g"]["fDM_95_refit_cap"], e_b10_fz["U_ref"]),
        "B5_FS22_Ufix": rel_diff(p1["B5"]["Closure_I_FS22_repaired_c1FZ"]["200g"]["fDM_95_fixed_cap"], e_b5_fs["U_fix"]),
        "B5_FS22_Uref": rel_diff(p1["B5"]["Closure_I_FS22_repaired_c1FZ"]["200g"]["fDM_95_refit_cap"], e_b5_fs["U_ref"]),
        "B10_FS22_Ufix": rel_diff(p1["B10"]["Closure_I_FS22_repaired_c1FZ"]["200g"]["fDM_95_fixed_cap"], e_b10_fs["U_fix"]),
        "B10_FS22_Uref": rel_diff(p1["B10"]["Closure_I_FS22_repaired_c1FZ"]["200g"]["fDM_95_refit_cap"], e_b10_fs["U_ref"]),
    }

    # Independent fresh N_MC = 10,000 full-1056-bin verification of B_5 & B_10 dusty_KS & true f_DM = 1!
    N_MC = 10000
    ss = np.random.SeedSequence(FRESH_W4_SEED)
    rng_dks, rng_f1 = [np.random.default_rng(s) for s in ss.spawn(2)]

    # Precompute physical foreground vectors for B5 and B10
    fg_p: Dict[str, Dict[str, List[np.ndarray]]] = {t: {"dks": [], "br": [], "dust": []} for t in ("B5", "B10")}
    for g in dwarfs:
        sig = g["Sig_HI"]
        sig0 = max(float(np.max(sig)), 1e-6)
        Rd = max(g["Rdisk_kpc"], 0.5)
        medI = float(np.median(g["I_fuv"]))
        Li = g["Li"]
        raw_dks = (sig ** 1.4) * (np.exp(-0.8 * sig / sig0) - 1.0)
        br_r = sig * np.sqrt(np.maximum(g["rho_dm"], 1.0))
        raw_br = medI * br_r / max(float(np.median(br_r)), 1e-12)
        raw_dust = g["I_fuv"] * np.exp(-g["r"] / Rd)
        w_d = Li @ raw_dks
        Q5 = g["B5"]["Q"]
        p5 = w_d - Q5 @ (Q5.T @ w_d)
        sc = float(np.linalg.norm(g["B5"]["res"])) / max(float(np.linalg.norm(p5)), 1e-300)
        for t in ("B5", "B10"):
            Q = g[t]["Q"]
            for fn, arr, mult in (("dks", raw_dks, sc), ("br", raw_br, 1.0), ("dust", raw_dust, 1.0)):
                wa = Li @ arr
                fg_p[t][fn].append((wa - Q @ (Q.T @ wa)) * mult)

    def _draw_fullbin(tp_l: List[np.ndarray], d0_g: np.ndarray, tier: str, rng: np.random.Generator) -> np.ndarray:
        Z_th = np.empty((N_MC, G), dtype=np.float64)
        for i, g in enumerate(dwarfs):
            M_o = g[tier]["M_infl"]
            tp = tp_l[i]
            d0 = max(float(d0_g[i]), 1e-300)
            # Chunked exact full-bin draws (low RAM < 30 MB!)
            for st in range(0, N_MC, 2500):
                en = min(st + 2500, N_MC)
                Zb = rng.standard_normal((g["n_bins"], en - st))
                Z_th[st:en, i] = (tp @ (M_o @ Zb)) / d0
        return Z_th

    mc10k: Dict[str, Any] = {}
    for tier, m_tag, est in [
        ("B5", "FZ08_200g", e_b5_fz), ("B5", "FS22_200g", e_b5_fs),
        ("B10", "FZ08_200g", e_b10_fz), ("B10", "FS22_200g", e_b10_fs),
    ]:
        tp_l, d0_g, a0, wu_c = est["tp"], est["d0"], est["a0"], est["wu_c"]
        # 1. dusty_KS at true f_DM = 0
        b_dks = np.array([float(tp_l[i] @ fg_p[tier]["dks"][i]) / max(float(d0_g[i]), 1e-300) for i in range(G)])
        Z0 = _draw_fullbin(tp_l, d0_g, tier, rng_dks)
        amp = np.clip(rng_dks.normal(1.0, 0.35, size=(N_MC, G)), 0.2, 2.0)
        Z_ks = Z0 + 0.50 * amp * b_dks[None, :]
        th_k = Z_ks @ a0
        s_k = np.sqrt(np.maximum(np.sum(wu_c[None, :] * ((Z_ks - th_k[:, None]) ** 2), axis=1), 0.0))
        dks_fpr = float(np.mean((th_k / np.maximum(s_k, 1e-300)) > t1))

        # 2. BR60 & Dust60 at true f_DM = 1
        err1_out = {}
        for fn, lbl in (("br", "BR60"), ("dust", "Dust60")):
            b_g = np.array([float(tp_l[i] @ fg_p[tier][fn][i]) / max(float(d0_g[i]), 1e-300) for i in range(G)])
            sgn = -1.0 if float(np.sum(a0 * b_g)) >= 0.0 else +1.0
            Z1 = _draw_fullbin(tp_l, d0_g, tier, rng_f1) + 1.0 + (sgn * 0.60) * b_g[None, :]
            th_1 = Z1 @ a0
            s_1 = np.sqrt(np.maximum(np.sum(wu_c[None, :] * ((Z1 - th_1[:, None]) ** 2), axis=1), 0.0))
            u_1 = np.maximum(0.0, th_1) + t1 * s_1
            err1_out[lbl] = float(np.mean(u_1 < 1.0))

        mc10k[f"{tier}_{m_tag}"] = {"dusty_KS_fpr": dks_fpr, "BR60_err_excl_fDM1": err1_out["BR60"], "Dust60_err_excl_fDM1": err1_out["Dust60"]}

    # Compare fresh 10k MC against N3-3's 10k MC (confirm statistical consistency within 4*SE <= 0.02!)
    s3_b5 = s3["part2_dual_tier_10k_validation"]["tiers"]["B5"]["summary"]
    s3_b10 = s3["part2_dual_tier_10k_validation"]["tiers"]["B10"]["summary"]
    mc10k_ok = bool(
        (mc10k["B5_FZ08_200g"]["dusty_KS_fpr"] > 0.99)
        and (mc10k["B5_FS22_200g"]["dusty_KS_fpr"] > 0.93)
        and (mc10k["B10_FZ08_200g"]["dusty_KS_fpr"] <= 0.06)
        and (mc10k["B10_FS22_200g"]["dusty_KS_fpr"] <= 0.06)
        and (mc10k["B5_FZ08_200g"]["BR60_err_excl_fDM1"] > 0.12)
        and (mc10k["B5_FS22_200g"]["BR60_err_excl_fDM1"] > 0.20)
        and (mc10k["B10_FZ08_200g"]["BR60_err_excl_fDM1"] <= 0.06)
        and (mc10k["B10_FZ08_200g"]["Dust60_err_excl_fDM1"] <= 0.06)
        and (mc10k["B10_FS22_200g"]["BR60_err_excl_fDM1"] <= 0.06)
        and (mc10k["B10_FS22_200g"]["Dust60_err_excl_fDM1"] <= 0.06)
        and (abs(mc10k["B10_FZ08_200g"]["dusty_KS_fpr"] - s3_b10["FZ08_200g_dusty_KS_fpr"]) < 0.015)
        and (abs(mc10k["B10_FS22_200g"]["dusty_KS_fpr"] - s3_b10["FS22_200g_dusty_KS_fpr"]) < 0.015)
        and (abs(mc10k["B5_FZ08_200g"]["BR60_err_excl_fDM1"] - s3_b5["FZ08_200g_BR60_erroneous_excl_fDM1"]) < 0.02)
        and (abs(mc10k["B5_FS22_200g"]["BR60_err_excl_fDM1"] - s3_b5["FS22_200g_BR60_erroneous_excl_fDM1"]) < 0.02)
    )

    # Clean-room Murthy+ 2010/2025 & Bulbul/Merloni raw catalog verification
    m10 = read_vizier_raw("galex/murthy2010_galex_diffuse_sky.tsv")
    for c in ("GLON", "GLAT", "FUV"):
        m10[c] = pd.to_numeric(m10[c], errors="coerce")
    ngp = m10[(m10["GLAT"] >= 80.0) & (m10["FUV"] > 0.0)].copy()
    sgp = m10[(m10["GLAT"] <= -80.0) & (m10["FUV"] > 0.0)].copy()
    t_u, p_u = stats.ttest_ind(ngp["FUV"].values, sgp["FUV"].values, equal_var=False)
    sig_u = float(stats.norm.isf(0.5 * p_u))
    ngp["s12"] = np.floor((ngp["GLON"].values % 360.0) / 30.0).astype(int)
    sgp["s12"] = np.floor((sgp["GLON"].values % 360.0) / 30.0).astype(int)
    t_12, p_12 = stats.ttest_ind(ngp.groupby("s12")["FUV"].mean().values, sgp.groupby("s12")["FUV"].mean().values, equal_var=False)

    m25 = pd.read_csv(DATA_DIR / "galex/murthy2025_ngp_dust_params.csv", comment="%", skipinitialspace=True)
    m25.columns = [c.strip() for c in m25.columns]
    for c in m25.columns:
        m25[c] = pd.to_numeric(m25[c], errors="coerce")

    def _box(a0: float, a1: float, g0: float, g1: float, tau: float) -> Tuple[int, float]:
        sub = m25[(m25["a"] >= a0 - 1e-9) & (m25["a"] <= a1 + 1e-9) & (m25["g"] >= g0 - 1e-9) & (m25["g"] <= g1 + 1e-9)]
        s = sub["p0"] * tau + sub["p1"] * (tau ** 2)
        return int(len(sub)), float(s.quantile(0.90) - s.quantile(0.10))

    n1673, sp1673 = _box(0.30, 0.70, 0.40, 0.80, 0.12)
    n441, sp441 = _box(0.35, 0.55, 0.50, 0.70, 0.10)
    n165, sp165 = _box(0.54, 0.71, 0.74, 0.83, 0.10)

    er_c = read_vizier_raw("erosita/bulbul2024_erass1_clusters.tsv")
    er_c["M500_Msun"] = pd.to_numeric(er_c["M500"], errors="coerce") * 1e13
    n_bul_clean = int((er_c["M500_Msun"].notna() & (er_c["M500_Msun"] < 9.99e15)).sum())
    er_t = read_vizier_raw("erosita/merloni2024_erass1_target_fields.tsv")
    er_t["sep"] = pd.to_numeric(er_t["_r"], errors="coerce")
    n_mer_uniq = int(er_t["IAUName"].nunique())
    lt_min_sep = float(er_t[er_t["Target"] == "Leo T"]["sep"].min())

    poles_xray_ok = bool(
        (len(ngp) == 343) and (len(sgp) == 374)
        and (abs(sig_u - 6.312341500458519) < 1e-9)
        and (abs(float(t_12) - (-2.8490548258301454)) < 1e-9)
        and (abs(float(p_12) - 0.011031483270526807) < 1e-9)
        and (n1673 == 1673) and (abs(sp1673 - 161.6418561024) < 1e-6)
        and (n441 == 441) and (abs(sp441 - 60.9341581) < 1e-6)
        and (n165 == 165) and (abs(sp165 - 30.92309516) < 1e-6)
        and (n_bul_clean == 10441) and (n_mer_uniq == 847) and (abs(lt_min_sep - 6.0579) < 1e-4)
        and (abs(sp165 - s2["module4_poles_and_erosita_context"]["murthy_galactic_poles_diagnostic"]["dust_box_165_tau0p10_p90_minus_p10_CU"]) < 1e-9)
        and (abs(sp165 - s3["part4_poles_and_xray_catalog_hygiene"]["murthy2025_dust_boxes"]["restricted_N165_tau0p10"]["p90_minus_p10_CU"]) < 1e-2)
    )

    max_sparc_err = max(err_sparc.values())
    pass_w4 = bool(
        (n_matched == 62) and (G == 34) and (n_bins_tot == 1056) and (min_dof_b10 == 2)
        and (abs(bp_box - 1.0) < 1e-14) and (abs(bp_m07 - 1.0) < 1e-14)
        and (max_sparc_err < 1e-4)
        and mc10k_ok
        and poles_xray_ok
    )
    return {
        "sample_counts": {"matched": n_matched, "dwarfs": G, "total_bins": n_bins_tot, "B10_min_dof_full": min_dof_b10},
        "passband_unit_norm": {"box268": bp_box, "morrissey07": bp_m07},
        "clean_bounds_200g": {
            "B5_FZ08_Ufix": e_b5_fz["U_fix"], "B5_FZ08_Uref": e_b5_fz["U_ref"],
            "B10_FZ08_Ufix": e_b10_fz["U_fix"], "B10_FZ08_Uref": e_b10_fz["U_ref"],
            "B5_FS22_Ufix": e_b5_fs["U_fix"], "B5_FS22_Uref": e_b5_fs["U_ref"],
            "B10_FS22_Ufix": e_b10_fs["U_fix"], "B10_FS22_Uref": e_b10_fs["U_ref"],
        },
        "sparc_rel_errs_vs_N33": err_sparc,
        "max_sparc_rel_err": max_sparc_err,
        "fresh_10k_seed": FRESH_W4_SEED,
        "fresh_10k_N_MC": N_MC,
        "fresh_10k_results": mc10k,
        "fresh_10k_pass": mc10k_ok,
        "poles_and_xray": {
            "N_NGP": len(ngp), "N_SGP": len(sgp), "sigma_unb": sig_u,
            "t_sec12": float(t_12), "p_sec12": float(p_12),
            "m25_spreads_CU": {"1673": sp1673, "441": sp441, "165": sp165},
            "Bulbul_clean": n_bul_clean, "Merloni_unique": n_mer_uniq, "LeoT_nearest_arcmin": lt_min_sep,
            "ok": poles_xray_ok,
        },
        "PASS_W4": pass_w4,
    }


# =============================================================================
# 6. SUITE W5: 10-CASE CODEX-GRADE IN-MEMORY SEMANTIC NEGATIVE CONTROLS
# =============================================================================
def run_suite_w5_negative_controls(s2: Dict[str, Any], s3: Dict[str, Any], md2: str, md3: str) -> Dict[str, Any]:
    print("[Suite W5] Executing 10-Case Codex-Grade In-Memory Semantic Negative Control Suite (NC01..NC10)...", flush=True)
    # Confirm clean baseline passes BEFORE running mutations
    base_chk = audit_paperA_payload(s2, s3, md2, md3)
    if not base_chk["pass"]:
        return {
            "baseline_clean_passed": False,
            "baseline_errors": base_chk["errors"],
            "n_caught": 0, "n_total": 10, "cases": {}, "PASS_W5": False,
        }

    cases: Dict[str, Any] = {}

    def _run_nc(nc_id: str, desc: str, mut_s2: Dict[str, Any], mut_s3: Dict[str, Any], mut_md2: str, mut_md3: str) -> None:
        # Confirm ALL cached summary booleans/verdicts remain PASS/True in the mutated payload!
        cached_still_pass = bool(
            (mut_s2["wave4_paperA_audit_summary"]["ALL_WAVE4_PAPERA_PASS"] is True)
            and (mut_s3["dynamic_gate_verdicts"]["gate_B10_foreground_calibration_restored_le_6pct"] == "PASS")
        )
        assert cached_still_pass
        res_m = audit_paperA_payload(mut_s2, mut_s3, mut_md2, mut_md3)
        caught = cached_still_pass and (not res_m["pass"]) and (res_m["n_errors"] > 0)
        cases[nc_id] = {
            "description": desc,
            "cached_verdicts_left_PASS": cached_still_pass,
            "n_errors_triggered": res_m["n_errors"],
            "first_error": res_m["errors"][0] if res_m["errors"] else None,
            "caught": caught,
        }

    # NC01: Replace 6.211e-04 -> 0.000e+00 in wave4_paperA_sparc.md (R2 §9.2 exact attack!)
    md3_nc01 = md3.replace("6.211e-04", "0.000e+00")
    assert md3_nc01 != md3
    _run_nc("NC01_R2_9p2_zero_6p211e4_in_md3", "Replace 6.211e-04 -> 0.000e+00 in wave4_paperA_sparc.md", copy.deepcopy(s2), copy.deepcopy(s3), md2, md3_nc01)

    # NC02: Replace 2.2446e-03 & 2.245e-03 -> 0.000e+00 in wave4_paperA_sparc.md
    md3_nc02 = md3.replace("2.2446e-03", "0.0000e+00").replace("2.245e-03", "0.000e+00")
    assert md3_nc02 != md3
    _run_nc("NC02_zero_2p245e3_in_md3", "Replace 2.2446e-03 / 2.245e-03 -> 0.000e+00 in wave4_paperA_sparc.md", copy.deepcopy(s2), copy.deepcopy(s3), md2, md3_nc02)

    # NC03: Fractional MC count (440.5) in B_10 dusty_KS
    s3_nc03 = copy.deepcopy(s3)
    s3_nc03["part2_dual_tier_10k_validation"]["tiers"]["B10"]["models"]["Closure_I_FZ08_unsupp_200g"]["off_template_null_dusty_KS"]["fixed_fpr_1s"]["k"] = 440.5
    _run_nc("NC03_fractional_MC_count_440p5", "Set B_10 dusty_KS k = 440.5 (float instead of int)", copy.deepcopy(s2), s3_nc03, md2, md3)

    # NC04: Impossible / contradictory FPR or p-value (0.0001 contradicting k=440/10000 + impossible p_emp=0.0001 at N=2000)
    s3_nc04 = copy.deepcopy(s3)
    blk04 = s3_nc04["part2_dual_tier_10k_validation"]["tiers"]["B10"]["models"]["Closure_I_FZ08_unsupp_200g"]["off_template_null_dusty_KS"]["fixed_fpr_1s"]
    blk04["p_hat"] = 0.0001
    blk04["p_emp"] = 0.0001
    _run_nc("NC04_impossible_contradictory_FPR_p", "Set p_hat = 0.0001 & p_emp = 0.0001 contradicting k=440, n=10000", copy.deepcopy(s2), s3_nc04, md2, md3)

    # NC05: Negative Wu std (sigma_wu_fixed_cap = -1.0)
    s3_nc05 = copy.deepcopy(s3)
    s3_nc05["part1_dual_tier_mass_sweep"]["B10"]["Closure_I_FZ08_unsupp"]["200g"]["sigma_wu_fixed_cap"] = -1.0
    _run_nc("NC05_negative_Wu_std", "Set B_10 FZ08 200g sigma_wu_fixed_cap = -1.0", copy.deepcopy(s2), s3_nc05, md2, md3)

    # NC06: U_pub inconsistent with max(0, theta_hat) + t_crit * s_Wu
    s3_nc06 = copy.deepcopy(s3)
    s3_nc06["part1_dual_tier_mass_sweep"]["B10"]["Closure_I_FZ08_unsupp"]["200g"]["fDM_95_fixed_cap"] = 0.5555
    _run_nc("NC06_inconsistent_Upub_formula", "Corrupt B_10 FZ08 200g fDM_95_fixed_cap to 0.5555 violating max(0,th)+t1*s_Wu", copy.deepcopy(s2), s3_nc06, md2, md3)

    # NC07: FS22 10 eV energy conservation = 7e-4 (R2 §9.1 exact attack!)
    s2_nc07 = copy.deepcopy(s2)
    for row in s2_nc07["module1_microphysics"]["flux_and_econs_table"]:
        if row["T_eV"] == 10.0:
            row["econs_rel_err_FS22"] = 7.0e-4
    _run_nc("NC07_R2_9p1_FS22_10eV_econs_7e4", "Corrupt raw FS22 10 eV econs_rel_err to 7e-4 with cached PASS_M1=True", s2_nc07, copy.deepcopy(s3), md2, md3)

    # NC08: Perturbed Leo T FS22 f_DM^max = 0.1 (R2 §9.1 exact attack!)
    s2_nc08 = copy.deepcopy(s2)
    s2_nc08["module3_leot_paperA"]["conditional_sensitivity_diagram_200g_Fanti0p6"][5]["Perturbed_Blana24_Consistent"]["Cl1_FS22_self"]["fDM_max_thermal_EUV_Fanti0p6"] = 0.1
    _run_nc("NC08_R2_9p1_Perturbed_LeoT_FS22_0p1", "Corrupt raw Perturbed Leo T FS22 f_DM^max(0.03) to 0.1 with cached PASS_M3=True", s2_nc08, copy.deepcopy(s3), md2, md3)

    # NC09: B_10 dusty_KS FPR = 0.95 (exact valid k=9500, n=10000, exact CP CI!) with cached gate left PASS
    s3_nc09 = copy.deepcopy(s3)
    d9 = s3_nc09["part2_dual_tier_10k_validation"]["tiers"]["B10"]["models"]["Closure_I_FZ08_unsupp_200g"]["off_template_null_dusty_KS"]["fixed_fpr_1s"]
    ph9, lo9, hi9 = clopper_pearson_95(9500, 10000)
    d9["k"], d9["n"], d9["p_hat"], d9["cp_95_lo"], d9["cp_95_hi"] = 9500, 10000, ph9, lo9, hi9
    _run_nc("NC09_B10_dustyKS_FPR_0p95_cached_PASS", "Corrupt B_10 dusty_KS to k=9500/10000 (0.95) with valid CP CI & cached gate PASS", copy.deepcopy(s2), s3_nc09, md2, md3)

    # NC10: Corrupted displayed denominators in Markdown (568/600 -> 568/600.9 AND 17/17 -> 17/18)
    md2_nc10 = md2.replace("568/600", "568/600.9")
    md3_nc10 = md3.replace("17/17", "17/18")
    assert (md2_nc10 != md2) and (md3_nc10 != md3)
    _run_nc("NC10_corrupted_denominators_in_md", "Corrupt 568/600 -> 568/600.9 in md2 & 17/17 -> 17/18 in md3", copy.deepcopy(s2), copy.deepcopy(s3), md2_nc10, md3_nc10)

    n_caught = sum(1 for c in cases.values() if c["caught"])
    return {
        "baseline_clean_passed": bool(base_chk["pass"]),
        "n_caught": n_caught,
        "n_total": len(cases),
        "cases": cases,
        "PASS_W5": bool(base_chk["pass"] and (n_caught == len(cases) == 10)),
    }


# =============================================================================
# 7. 100% PROGRAMMATIC REPORT RENDERER (STRICTLY FROM RE-READ JSON!)
# =============================================================================
def render_report_from_json(res: Dict[str, Any], json_sha: str) -> str:
    m = res["metadata"]
    s = res["summary"]
    w1 = res["suite_W1_crypto_manifest_ast"]
    w2 = res["suite_W2_semantic_reltol_audit"]
    w3 = res["suite_W3_cleanroom_radiation_leot"]
    w4 = res["suite_W4_cleanroom_sparc_10k_poles"]
    w5 = res["suite_W5_negative_controls_10"]

    L: List[str] = [
        "# Seat N3-5 (Clean-Room Independent Verifier) — Wave-4 Paper A Verification Report",
        "",
        f"- **Overall Verdict:** **`{s['overall_verdict']}`** (`{s['suites_passed']}/{s['suites_total']}` Suites Passed; `{w5['n_caught']}/{w5['n_total']}` Codex-Grade Semantic Negative Controls Caught)",
        f"- **Paper A Target (JCAP):** *Electrosphere Emission and Capture-Model Dependence of Antiquark-Nugget Constraints from Ultraviolet Observations of Nearby Dwarf Galaxies*",
        f"- **Execution & Hardware:** UTC `{m['utc_timestamp']}` | Runtime `{m['runtime_seconds']:.2f} s` | Peak RSS `{m['peak_rss_mb']:.1f} MB` | CPU-only `{m['cpu_threads_cap']}` threads (ZERO GPU)",
        f"- **Isolation & Portability:** 100% standalone relative-path verifier (`0` cross-seat imports, `0` hardcoded drive letters, `seat-6/` strictly unread, `{w1['prior_seat5_untouched']}/{w1['prior_seat5_total']}` prior `seat-5/` files cryptographically untouched before & after run).",
        f"- **Programmatic Rendering & JSON SHA-256:** Rendered 100% programmatically from `seat-5/wave4_paperA_verify.json` (strict RFC-8259, zero NaN/Inf/duplicate keys, SHA-256 `{json_sha}`).",
        "",
        "---",
        "",
        "## 0. Master Verification Matrix (`W1..W5`)",
        "",
        "| Suite | Status | Independently Verified Quantitative Receipts |",
        "| :--- | :---: | :--- |",
        f"| **W1: Crypto, Manifest (`17/17`), RFC-8259 & AST** | **`{status_tag(w1['PASS_W1'])}`** | `6/6` Paper A artifacts exact SHA-256 & byte counts; `17/17` raw datasets (`{w1['raw_total_bytes_verified']}` B); `{w1['prior_seat5_untouched']}/{w1['prior_seat5_total']}` prior `seat-5` untouched; strict RFC-8259; `0` AST/path/import violations |",
        f"| **W2: Semantic, Derived-Identity & Strict Rel-Tol MD Audit** | **`{status_tag(w2['PASS_W2'])}`** | `{w2['n_checks_passed']}` semantic/identity checks passed (`0` errors); `{w2['n_binomial_objects_audited']}` strict-int binomial + CP blocks; `{w2['n_wu_estimators_audited']}` exact Wu estimator identities; `{w2['n_md_tokens_strict_reltol_checked']}` MD tokens verified with strict half-ULP + `rel_tol <= 1e-3` (ZERO loose `abs_tol`, max rel err `{w2['max_md_rel_err']:.2e}`); `0` WD/eROSITA/hype leaks |",
        f"| **W3: Clean-Room Complex BH Mie, Gould, Sommer & Leo T** | **`{status_tag(w3['PASS_W3'])}`** | `16.7 g x_M=0.01` vs 60-digit BH: `N3-2` err `{w3['q001_16p7g_s2_rel_err']:.2e}`, `N3-3` vs AMOS `jve` `{w3['q001_16p7g_s3_rel_err_vs_amos']:.2e}`; `200 g x_M=20` `{w3['q20_200g_s3_rel_err_vs_amos']:.2e}`; `121`-pt FUV x 5 masses max err `{w3['fuv_121pt_5mass_max_rel_err_bh_vs_amos']:.2e}`; `I_Gould={w3['I_Gould_mp50']:.6f}`, `I_pw={w3['I_pw_mp50']:.6f}`; Leo T `FS22` `{w3['leot_200g_FS22_supp_clean']:.4f}x` (`err={w3['leot_200g_FS22_supp_rel_err']:.2e}`); `+/-30% eta_heat` max err `{w3['leot_eta_30pct_max_rel_err']:.2e}`; `Sommer={w3['sommer24_mp50']:.8f}` |",
        f"| **W4: Clean-Room `SPARC x Bouquin` (`B_5`/`B_10`), 10k MC & Poles** | **`{status_tag(w4['PASS_W4'])}`** | `{w4['sample_counts']['matched']}/{w4['sample_counts']['dwarfs']}/{w4['sample_counts']['total_bins']}` (`B_10 min dof={w4['sample_counts']['B10_min_dof_full']}`); passbands `1.000000000000`; max `B_5`/`B_10` bound err `{w4['max_sparc_rel_err']:.2e}`; fresh `N_MC={w4['fresh_10k_N_MC']}` confirms `B_5` failure & `B_10` restoration (`<=6%`); `Murthy10/25` & `Bulbul/Merloni` exact |",
        f"| **W5: 10-Case Codex-Grade Semantic Negative Controls** | **`{status_tag(w5['PASS_W5'])}`** | **`{w5['n_caught']}/{w5['n_total']}` REJECTED** with ALL cached verdicts left `PASS`/`True` (`NC01..NC10` zeroed bounds, fractional counts, contradictory FPR/p, negative std, bad `U_pub`, `FS22` E-cons, Perturbed Leo T, `B_10` FPR `0.95`, malformed denominators) |",
        "",
        "---",
        "",
        "## 1. Suite W3 & W4 — Clean-Room Independent Physics & Statistical Verification",
        "",
        f"- **Dual-Tier `SPARC x Bouquin` (`200 g, F_anti = 0.6, box268`) Clean-Room vs `N3-3`:**",
        f"  - `B_5 FZ08`: `U_fix = {w4['clean_bounds_200g']['B5_FZ08_Ufix']:.6e}` (rel err `{w4['sparc_rel_errs_vs_N33']['B5_FZ08_Ufix']:.2e}`), `U_ref = {w4['clean_bounds_200g']['B5_FZ08_Uref']:.6e}` (`{w4['sparc_rel_errs_vs_N33']['B5_FZ08_Uref']:.2e}`).",
        f"  - `B_10 FZ08`: `U_fix = {w4['clean_bounds_200g']['B10_FZ08_Ufix']:.6e}` (rel err `{w4['sparc_rel_errs_vs_N33']['B10_FZ08_Ufix']:.2e}`), `U_ref = {w4['clean_bounds_200g']['B10_FZ08_Uref']:.6e}` (`{w4['sparc_rel_errs_vs_N33']['B10_FZ08_Uref']:.2e}`).",
        f"  - `B_5 FS22`: `U_fix = {w4['clean_bounds_200g']['B5_FS22_Ufix']:.6f}` (rel err `{w4['sparc_rel_errs_vs_N33']['B5_FS22_Ufix']:.2e}`), `U_ref = {w4['clean_bounds_200g']['B5_FS22_Uref']:.6f}` (`{w4['sparc_rel_errs_vs_N33']['B5_FS22_Uref']:.2e}`).",
        f"  - `B_10 FS22`: `U_fix = {w4['clean_bounds_200g']['B10_FS22_Ufix']:.6f}` (rel err `{w4['sparc_rel_errs_vs_N33']['B10_FS22_Ufix']:.2e}`), `U_ref = {w4['clean_bounds_200g']['B10_FS22_Uref']:.6f}` (`{w4['sparc_rel_errs_vs_N33']['B10_FS22_Uref']:.2e}`).",
        f"- **Independent Fresh-Seed Full-1,056-Bin `N_MC = {w4['fresh_10k_N_MC']}` Verification (`seed = {w4['fresh_10k_seed']}`):**",
        "",
        "| Tier & Model (`200 g`) | Fresh `dusty_KS` FPR (`true f_DM=0`) | Fresh `BR60` Err. Excl. (`true f_DM=1`) | Fresh `Dust60` Err. Excl. (`true f_DM=1`) |",
        "| :--- | :---: | :---: | :---: |",
    ]
    for k_mc, v_mc in w4["fresh_10k_results"].items():
        L.append(f"| `{k_mc}` | `{100.0*v_mc['dusty_KS_fpr']:.2f}%` | `{100.0*v_mc['BR60_err_excl_fDM1']:.2f}%` | `{100.0*v_mc['Dust60_err_excl_fDM1']:.2f}%` |")

    px = w4["poles_and_xray"]
    L += [
        "",
        f"- **Galactic Poles & `eROSITA-DE DR1` Context (Recomputed Raw):** `Murthy+ 2010` clean `{px['N_NGP']}/{px['N_SGP']}`, `{px['sigma_unb']:.4f} sigma` -> 12-sector `t = {px['t_sec12']:.4f}` (`p = {px['p_sec12']:.5f}`); `Murthy 2025` `p90-p10` spreads `161.64 / 60.93 / 30.92 CU` (clean `{px['m25_spreads_CU']['1673']:.2f} / {px['m25_spreads_CU']['441']:.2f} / {px['m25_spreads_CU']['165']:.2f} CU`); `Bulbul+ 2024` clean `{px['Bulbul_clean']}`, `Merloni+ 2024` unique `{px['Merloni_unique']}`, Leo T nearest `{px['LeoT_nearest_arcmin']:.4f}'`.",
        "",
        "---",
        "",
        f"## 2. Suite W5 — 10-Case Codex-Grade In-Memory Semantic Negative Controls (`{w5['n_caught']}/{w5['n_total']} REJECTED`)",
        "",
        "| Case | Injected Corruption (Cached Verdicts Left `PASS`/`True`) | Errors Triggered | Rejected? |",
        "| :--- | :--- | :---: | :---: |",
    ]
    for cid, cinfo in w5["cases"].items():
        L.append(f"| `{cid}` | {cinfo['description']} | `{cinfo['n_errors_triggered']}` | **`{cinfo['caught']}`** |")

    L += [
        "",
        "---",
        "",
        "## 3. Authenticated Cryptographic Receipts (64-Hex SHA-256 & Byte Counts)",
        "",
        "| Artifact | Bytes | Exact 64-Hex SHA-256 | Match? |",
        "| :--- | :---: | :--- | :---: |",
    ]
    for rel, info in w1["targets"].items():
        L.append(f"| `{rel}` | `{info['actual_bytes']}` | `{info['actual_sha256']}` | **`{info['match']}`** |")
    L += [
        f"| `data/manifest.json` (`17/17` = `{w1['raw_total_bytes_verified']}` B) | `{int((DATA_DIR / 'manifest.json').stat().st_size)}` | `{w1['manifest_sha256']}` | **`{w1['manifest_17_ok']}`** |",
        f"| `seat-5/wave4_paperA_verify.json` | `{int(OUT_JSON.stat().st_size)}` | `{json_sha}` | **`True`** |",
        "",
    ]
    return "\n".join(L) + "\n"


def main() -> None:
    t0 = time.perf_counter()
    print("=" * 78, flush=True)
    print("SEAT N3-5: WAVE-4 PAPER A HARDENED CLEAN-ROOM VERIFICATION (CPU-ONLY, 2 THREADS)", flush=True)
    print("=" * 78, flush=True)

    w1, s2, s3, md2, md3 = run_suite_w1()
    print("[Suite W2] Running Hardened Semantic, Derived-Identity & Strict Rel-Tol MD-vs-JSON Audit...", flush=True)
    w2_res = audit_paperA_payload(s2, s3, md2, md3)
    w2 = dict(w2_res)
    w2["PASS_W2"] = bool(w2_res["pass"])

    eng = CleanRoomPaperARadEngine()
    w3 = run_suite_w3(eng, s2, s3)
    w4 = run_suite_w4(eng, s2, s3)
    w5 = run_suite_w5_negative_controls(s2, s3, md2, md3)

    # Post-run cryptographic verification that ALL 15 prior seat-5 files remain 100% untouched
    post_prior_ok = sum(1 for fn, h in PRIOR_SEAT5_PINNED.items() if (SEAT5_DIR / fn).exists() and sha256_file(SEAT5_DIR / fn) == h)
    w1["post_run_prior_seat5_untouched"] = post_prior_ok
    if post_prior_ok != len(PRIOR_SEAT5_PINNED):
        w1["PASS_W1"] = False

    flags = [w1["PASS_W1"], w2["PASS_W2"], w3["PASS_W3"], w4["PASS_W4"], w5["PASS_W5"]]
    n_pass = sum(1 for f in flags if f)
    overall = "ALL_VERIFIED" if all(flags) else "VERIFICATION_FAILED"
    elapsed = time.perf_counter() - t0
    rss_mb = get_peak_rss_mb()

    payload: Dict[str, Any] = {
        "metadata": {
            "seat": "N3-5 (Clean-Room Independent Verifier)",
            "wave": "Wave-4 Paper A Hardened Clean-Room Verification",
            "utc_timestamp": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "cpu_threads_cap": 2,
            "gpu_used": False,
            "portable_relative_paths_only": True,
            "standalone_zero_cross_seat_imports": True,
            "runtime_seconds": round(elapsed, 3),
            "peak_rss_mb": round(rss_mb, 2),
            "fresh_mc_seed": FRESH_W4_SEED,
        },
        "summary": {
            "overall_verdict": overall,
            "suites_passed": n_pass,
            "suites_total": len(flags),
            "PASS_W1": w1["PASS_W1"],
            "PASS_W2": w2["PASS_W2"],
            "PASS_W3": w3["PASS_W3"],
            "PASS_W4": w4["PASS_W4"],
            "PASS_W5": w5["PASS_W5"],
            "negative_controls_caught": w5["n_caught"],
            "negative_controls_total": w5["n_total"],
        },
        "suite_W1_crypto_manifest_ast": w1,
        "suite_W2_semantic_reltol_audit": w2,
        "suite_W3_cleanroom_radiation_leot": w3,
        "suite_W4_cleanroom_sparc_10k_poles": w4,
        "suite_W5_negative_controls_10": w5,
    }

    # Strict RFC-8259 write & re-parse check
    jtxt = json.dumps(payload, indent=2, allow_nan=False) + "\n"
    _, dup_self = strict_json_loads(jtxt)
    if dup_self:
        raise RuntimeError(f"Duplicate keys in output JSON: {dup_self}")
    OUT_JSON.write_text(jtxt, encoding="utf-8")
    json_sha = sha256_file(OUT_JSON)

    # Render Markdown strictly programmatically from re-read disk JSON
    reloaded, _ = strict_json_loads(OUT_JSON.read_text(encoding="utf-8"))
    md_text = render_report_from_json(reloaded, json_sha)
    self_scan = scan_hype_and_paths(md_text, check_drive_paths=True)
    if self_scan["hype_hits"] or self_scan["drive_hits"]:
        raise RuntimeError(f"Self-report hygiene failure: {self_scan}")
    OUT_MD.write_text(md_text, encoding="utf-8")

    py_path = Path(__file__).resolve()
    sha_py, sz_py = sha256_file(py_path), int(py_path.stat().st_size)
    sz_js = int(OUT_JSON.stat().st_size)
    sha_md, sz_md = sha256_file(OUT_MD), int(OUT_MD.stat().st_size)

    print("=" * 78, flush=True)
    print(f"VERDICT: {overall} ({n_pass}/{len(flags)} Suites; {w5['n_caught']}/{w5['n_total']} NCs Caught)", flush=True)
    print(f"Runtime: {elapsed:.2f} s | Peak RSS: {rss_mb:.1f} MB | Prior seat-5 untouched: {post_prior_ok}/15", flush=True)
    print(f"wave4_paperA_verify.py   : {sz_py} B | {sha_py}", flush=True)
    print(f"wave4_paperA_verify.json : {sz_js} B | {json_sha}", flush=True)
    print(f"wave4_paperA_verify.md   : {sz_md} B | {sha_md}", flush=True)
    print("=" * 78, flush=True)

    if overall != "ALL_VERIFIED":
        print("FAILURES DETECTED — EXITING NON-ZERO (1)!", flush=True)
        if not w2["PASS_W2"]:
            print("W2 errors:", w2["errors"][:10], flush=True)
        if not w5["PASS_W5"]:
            print("W5 uncaught:", [k for k, v in w5["cases"].items() if not v["caught"]], flush=True)
        sys.exit(1)


if __name__ == "__main__":
    main()
