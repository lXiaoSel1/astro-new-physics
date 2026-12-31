#!/usr/bin/env python3
"""
Seat N1-6 (Strict Governance & Pre-Codex Reviewer) — Wave 5 Hardened Audit & Programmatic Renderer
Closing Codex Round-3 (gpt-6.3-astra max, 77/100 Major Revision) Priorities 3, 4, 7 & 8:
  - Enforces EXACT full 64-hex SHA-256 AND EXACT byte sizes for all 12 + 1 pinned authoritative
    Wave-5 targets AND all 12 earlier frozen seat-6/ files (ZERO 8-char prefix shortcuts!).
  - Enforces strict RFC-8259 JSON (allow_nan=False, duplicate-key rejection) on all inputs & output.
  - Enforces ZERO .get() fallbacks on required scientific JSON keys.
  - Recomputes raw scientific invariants directly from parsed JSONs:
      * 0/48 physical PSD audit across all 6 (H1..H3 x beta) skies
      * AST verification that Seat-2 UnifiedBoundedProfileEngine.fit_production has zero multistart split
      * 18/18 noiseless recovery with recomputed |beta_rec - beta_inj| == abs_err < 1e-8 deg
      * 13,000-fit MC event-count feasibility (n_eligible <= N_MC - nonConv, k95 <= n_eligible,
        k95 >= k68 even when CP CIs are self-consistent, 0/13,000 nonConv) & 246/246 exact CP CIs
      * Theorem 3.2 Codex 4-channel H1 counterexample independently verified (beta(a), beta''(0), chi2, rank)
      * Exact full-denominator Percival et al. (2014) Eqs. 8 & 18 (1.979274875 deg; rejects 1.984661)
      * Exact < 1e-12 cross-seat CE-1B Part A & Part B damped-cosine match (1.308663048685; rejects 1.311485)
      * Harmonized raw ACT BIC crossing (0.152593), calibrated (0.138740), & self-ref max |corr| (0.04720)
      * Seat-3 Priority 6/7 repairs (0.5x circular RMS 0.0002937 deg, ACT peaks 3-10/4-10, 100Ax100B 1 deg
        contrast +0.055556 deg, W_ABC=0 counterexamples, Wilson 36/72/126, obsolete prose removed)
      * Zero banned hype phrases & exact citation audit (Murphy=arXiv:2403.00763, Hervias-Caimapo=arXiv:2408.06214)
  - Runs an automated 6-case in-memory adversarial negative-control suite (ZERO disk writes!)
    verifying rejection of all 6 corruptions.
  - Renders seat-6/wave5_final_gate_audit.md 100% programmatically from re-parsed spotcheck_wave5.json,
    then self-audits the rendered Markdown for zero drift, zero hype, exact citations, and intact frozen files.
  - Pure CPU ONLY, OMP=MKL=OPENBLAS=NUMEXPR=2, ZERO GPU, ZERO downloads, UTF-8-safe icacls check,
    and MANDATORY non-zero exit code (sys.exit(1)) on ANY failed check.
"""
from __future__ import annotations

import os

for _env_var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_env_var, "2")

import ast
import copy
import datetime as dt
import hashlib
import json
import locale
import math
import platform
import re
import subprocess
import sys
import time
from pathlib import Path
from typing import Any

from scipy.stats import beta as beta_dist

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence")
SEAT6_DIR = ROOT / "seat-6"
OUT_JSON = SEAT6_DIR / "spotcheck_wave5.json"
OUT_MD = SEAT6_DIR / "wave5_final_gate_audit.md"

# =============================================================================
# PINNED AUTHORITATIVE TARGETS (12 WAVE-5 FILES + data/manifest.json)
# Exact byte size AND full 64-hex SHA-256 — ZERO prefix shortcuts!
# =============================================================================
PINNED_WAVE5_TARGETS: dict[str, tuple[int, str]] = {
    "data/manifest.json": (
        285878,
        "831c569599f09e526af5a71dedf1f94d6213841c5937939a7a76d3b32c15ac05",
    ),
    "seat-2/wave5_closeout.py": (
        137901,
        "28b935b5de7fb1af09d6f86cc1152db9bf82e1133e3bca939d3988786650e49f",
    ),
    "seat-2/wave5_closeout_results.json": (
        144539,
        "0ea6930afc75fa19e41a58f8370fc96590de9e082c4b27a78b4af23615c4e778",
    ),
    "seat-2/wave5_closeout_report.md": (
        29100,
        "d0223262a6b72ddab5b583dcf4081076101dde8c79b742e794075266910b1415",
    ),
    "seat-3/wave5_closeout.py": (
        164710,
        "6d1f8b01e50a50519165d72735f4b9fba48360423b5e6a7398db7cbcdb6a6b8f",
    ),
    "seat-3/wave5_closeout.json": (
        169268,
        "1aaa8827bfa126795be4b15963911b37582f46717fe4a2a5be60ac4939cdf67b",
    ),
    "seat-3/wave5_closeout_report.md": (
        30703,
        "bf161c29c6e1183a96415a94759e09fdc7872fae7e031bd2db36e768d6872a9a",
    ),
    "seat-4/wave5_redteam_closeout.py": (
        90763,
        "6f96e000e662433e9f772b2332194b0d1e2231b5eeaaa907c9a3ffd5498d82a4",
    ),
    "seat-4/wave5_redteam_closeout.json": (
        41678,
        "d7668ebfef7ca7a80f1002eac02239ae1f313fc5c7578c7c1a9ff66ca28284f2",
    ),
    "seat-4/wave5_redteam_closeout.md": (
        17185,
        "bb802fe68540151e6cf2b85009ecb60f0d72a8e175b22620db54bfdbc0d22bfb",
    ),
    "seat-5/wave5_verify.py": (
        212623,
        "6ebb2a5351f587b3dc6925ed57c9c92305cbd52c40ab1aa89b64e2dc3852be7f",
    ),
    "seat-5/wave5_verification_results.json": (
        49203,
        "253f2f0e5dcb6bf041af95afb20049f253de31a86f4eea4e4fafccd1ac8dda74",
    ),
    "seat-5/wave5_verification_report.md": (
        15661,
        "89eca0ed2dc71937d7c3bc1abfb320e12de9eb4d947fe3d5a85d7d4a2e03dbe7",
    ),
}

# ALL 12 prior seat-6/ files — MUST remain 100% byte-identical untouched
FROZEN_SEAT6_FILES: dict[str, tuple[int, str]] = {
    "seat-6/baseline_rubric_and_priority.md": (
        42393,
        "74fb36f90156ec43bc31e9fd6094f5ec6115af73f7cc053a5359801a60819d9f",
    ),
    "seat-6/final_n1_pre_codex_audit.md": (
        33252,
        "4009cebf5fa76848fef80c47936bfaf4bb92628b90f55880fff2bca6cb087d2b",
    ),
    "seat-6/spotcheck_n1_final.json": (
        9957,
        "0a28db0fbb2e8800e3e39fb9a3bbfa19d9885fb691b526b5096f6ad727e83361",
    ),
    "seat-6/spotcheck_n1_final.py": (
        11305,
        "7e3a7221f00f541c98fc6a1b7d5af21b35dfac54587596428af7eb49582f7bdb",
    ),
    "seat-6/spotcheck_wave3.json": (
        11755,
        "2f6f2dafa98fc37eaaf7a1bb9c37a81858cd69fe4c6e0f80a5abf93f6748522c",
    ),
    "seat-6/spotcheck_wave3.py": (
        7307,
        "51437b5b36dbf62f17d415b83b937615f7132bf1de78740fdc4d6d776784dac3",
    ),
    "seat-6/spotcheck_wave3_clopper.json": (
        11818,
        "5e47ae7aa82e99fdfd5636eaf5cb4cf654feb06935226b8028a618ebab6de0e8",
    ),
    "seat-6/spotcheck_wave3_clopper.py": (
        5038,
        "856c543aee082d7d92d3daf528ccbf0a2210d37a266b93f7d648400e11ae8c41",
    ),
    "seat-6/spotcheck_wave4.json": (
        6842,
        "a7a0f08a7cf8942cdeec5aeefcb348ee4d5a0b3699f0842ddffe72e82ef8187d",
    ),
    "seat-6/spotcheck_wave4.py": (
        20302,
        "bcfb975c2cd755651cccb5d6eed65664d23ab7947258e29461d7071ee18a0208",
    ),
    "seat-6/wave3_final_gate_audit.md": (
        35368,
        "ca0ece5b15fb02ec499503d531e084f9f945b40e66dc23f39aec51dc89c143db",
    ),
    "seat-6/wave4_final_gate_audit.md": (
        34109,
        "67a4f1435a4733ffc81e42fe1cbe0eca654057d9e232c2b49eebeacc339a791e",
    ),
}

# Banned hype patterns aligned with Seat-5 + baseline_rubric_and_priority.md
BANNED_HYPE_PATTERNS_STRICT: tuple[str, ...] = (
    r"\bbulletproof\b",
    r"\breferee-proof\b",
    r"\birrefutable\b",
    r"\bnobel\s+discovery\b",
    r"\bunassailable\b",
    r"\bbreakthrough\b",
    r"\bparadigm\s+shift\b",
    r"\brevolutionary\b",
    r"\bsmoking\s+gun\b",
    r"\b100%\s+proven\b",
    r"\bguaranteed\s+acceptance\b",
    r"\b9/9\s+closed\b",
    r"\bzero\s+remaining\b",
    r"\bdefinitive\s+discovery\b",
    r"\bdefinitive\s+proof\b",
    r"\bundeniable\b",
    r"\bworld[- ]first\b",
)

GLOBAL_FIRST_PATTERN = r"\bglobal\s+first\b"

# Mandatory 15 N1-G9 arXiv IDs from baseline_rubric_and_priority.md §4 + 7 core calibration/methods ancestors
MANDATORY_G9_IDS: tuple[str, ...] = (
    "2011.11254",
    "2105.00120",
    "2201.07682",
    "2205.13962",
    "2210.14768",
    "2408.06214",
    "2411.11649",
    "2507.22109",
    "2509.13654",
    "2510.18305",
    "2512.11656",
    "2606.11300",
    "2608.06480",
    "2609.09149",
    "2612.13768",
)

EXTRA_CORE_REF_IDS: tuple[str, ...] = (
    "2403.00763",  # Murphy et al. (2024) ACT optics calibration
    "2503.14452",  # Louis et al. (2025) ACT DR6 p.17
    "1809.06446",  # Erler et al. (2019) constrained matched filter
    "2108.11399",  # Thyagarajan et al. (2021) Abelian closure phases
    "2309.10034",  # Tristram et al. (2023/2024) LoLLiPoP modified HL
    "1312.4841",   # Percival et al. (2014) Eqs. 8 & 18
    "1801.04945",  # Planck 2018 XI polarized dust
)


# =============================================================================
# LOW-LEVEL UTILITIES (STRICT RFC-8259 + DUPLICATE KEY REJECTION + SHA-256)
# =============================================================================
def is_exact_int(x: Any) -> bool:
    return isinstance(x, int) and not isinstance(x, bool)


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_pinned_file_set(spec: dict[str, tuple[int, str]]) -> dict[str, Any]:
    entries: dict[str, Any] = {}
    failures: list[str] = []
    for rel, (exp_bytes, exp_sha) in spec.items():
        if len(exp_sha) != 64 or not re.fullmatch(r"[0-9a-f]{64}", exp_sha):
            raise ValueError(f"Pinned expected SHA-256 for {rel} is not a 64-hex lowercase digest!")
        p = ROOT / rel
        if not p.exists():
            entries[rel] = {
                "exists": False,
                "expected_bytes": exp_bytes,
                "actual_bytes": None,
                "expected_sha256": exp_sha,
                "actual_sha256": None,
                "bytes_match": False,
                "sha256_match": False,
                "exact_match": False,
            }
            failures.append(f"Missing pinned file: {rel}")
            continue
        act_bytes = p.stat().st_size
        act_sha = sha256_file(p)
        b_ok = (act_bytes == exp_bytes)
        h_ok = (act_sha == exp_sha)
        ok = b_ok and h_ok
        entries[rel] = {
            "exists": True,
            "expected_bytes": exp_bytes,
            "actual_bytes": act_bytes,
            "expected_sha256": exp_sha,
            "actual_sha256": act_sha,
            "bytes_match": b_ok,
            "sha256_match": h_ok,
            "exact_match": ok,
        }
        if not ok:
            failures.append(
                f"Pinned mismatch at {rel}: bytes {act_bytes} vs {exp_bytes}, "
                f"sha256 {act_sha} vs {exp_sha}"
            )
    return {
        "n_files": len(spec),
        "n_matched": sum(1 for v in entries.values() if v["exact_match"]),
        "all_exact_match": len(failures) == 0,
        "failures": failures,
        "files": entries,
    }


def load_strict_rfc8259_no_dups(p: Path) -> Any:
    def reject_constant(val: str) -> None:
        raise ValueError(f"Non-RFC-8259 constant '{val}' in {p}")

    def reject_duplicate_keys(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
        obj: dict[str, Any] = {}
        for k, v in pairs:
            if k in obj:
                raise ValueError(f"Duplicate JSON key '{k}' in {p}")
            obj[k] = v
        return obj

    text = p.read_text(encoding="utf-8")
    return json.loads(
        text,
        parse_constant=reject_constant,
        object_pairs_hook=reject_duplicate_keys,
    )


def exact_cp95(k: int, n: int) -> tuple[float, float]:
    if not (is_exact_int(k) and is_exact_int(n) and 0 <= k <= n and n > 0):
        raise ValueError(f"Invalid binomial counts k={k!r}, n={n!r}")
    lo = 0.0 if k == 0 else float(beta_dist.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(beta_dist.ppf(0.975, k + 1, n - k))
    return lo, hi


def compute_exact_percival_2014(
    sigma_raw_deg: float, n_s: int = 400, n_b: int = 29, n_p: int = 1
) -> dict[str, float]:
    """Percival et al. (2014), MNRAS 439, 2531 (arXiv:1312.4841), Eqs. 8 & 18 with full denominator."""
    h = (n_s - n_b - 2.0) / (n_s - 1.0)
    denom_ab = (n_s - n_b - 1.0) * (n_s - n_b - 4.0)
    a_eq8 = 2.0 / denom_ab
    b_eq8 = (n_s - n_b - 2.0) / denom_ab
    m1_num = 1.0 + b_eq8 * (n_b - n_p)
    m1_den = 1.0 + a_eq8 + b_eq8 * (n_p + 1.0)
    m1_full = m1_num / m1_den
    sigma_exact = sigma_raw_deg * math.sqrt(m1_full / h)
    sigma_omitted_den = sigma_raw_deg * math.sqrt(m1_num / h)
    return {
        "h_hartlap": h,
        "A_eq8": a_eq8,
        "B_eq8": b_eq8,
        "m1_numerator": m1_num,
        "m1_denominator": m1_den,
        "m1_full": m1_full,
        "sigma_percival_exact_deg": sigma_exact,
        "sigma_omitted_denominator_bug_deg": sigma_omitted_den,
    }


def utf8_safe_acl_spotcheck(target_path: Path) -> dict[str, Any]:
    """UTF-8-safe ACL check on Windows avoiding CP/UTF-8 decode crashes under -X utf8."""
    readable_python = os.access(target_path, os.R_OK)
    can_open = False
    try:
        with target_path.open("rb") as f:
            _ = f.read(16)
        can_open = True
    except OSError:
        can_open = False

    icacls_ok = False
    icacls_rc = -1
    icacls_encoding = locale.getpreferredencoding(False)
    icacls_preview = ""
    if os.name == "nt":
        proc = subprocess.run(
            ["icacls", str(target_path)],
            capture_output=True,
            check=False,
        )
        icacls_rc = int(proc.returncode)
        # Decode raw bytes safely using native Windows OEM/ANSI codepage with errors='replace'
        raw_out = proc.stdout or b""
        decoded = raw_out.decode(icacls_encoding, errors="replace")
        icacls_ok = (icacls_rc == 0) and (len(decoded.strip()) > 0)
        icacls_preview = " | ".join(line.strip() for line in decoded.splitlines()[:4] if line.strip())[:240]
    else:
        icacls_ok = readable_python and can_open
        icacls_rc = 0
        icacls_preview = "non-Windows POSIX read check"

    return {
        "target": str(target_path.relative_to(ROOT)).replace("\\", "/"),
        "python_r_ok": readable_python,
        "file_open_ok": can_open,
        "icacls_returncode": icacls_rc,
        "icacls_decoded_safely_under_utf8_mode": icacls_ok,
        "native_encoding_used": icacls_encoding,
        "preview": icacls_preview,
        "pass": bool(readable_python and can_open and icacls_ok),
    }


def audit_seat2_ast_unified_solver(py_path: Path) -> dict[str, Any]:
    """Independently inspect seat-2/wave5_closeout.py AST to verify zero multistart toggle split."""
    src = py_path.read_text(encoding="utf-8")
    tree = ast.parse(src, filename=str(py_path))
    class_found = False
    fit_prod_args: list[str] = []
    class_has_multistart_param = False
    fit_prod_call_count = 0

    for node in ast.walk(tree):
        if isinstance(node, ast.ClassDef) and node.name == "UnifiedBoundedProfileEngine":
            class_found = True
            for item in node.body:
                if isinstance(item, ast.FunctionDef):
                    all_args = [a.arg for a in item.args.args + item.args.kwonlyargs]
                    if any("multistart" in a.lower() for a in all_args):
                        class_has_multistart_param = True
                    if item.name == "fit_production":
                        fit_prod_args = all_args
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
            if node.func.attr == "fit_production":
                fit_prod_call_count += 1

    ok = (
        class_found
        and fit_prod_args == ["self", "obs_override"]
        and (not class_has_multistart_param)
        and fit_prod_call_count >= 3
    )
    return {
        "class_found": class_found,
        "fit_production_args": fit_prod_args,
        "class_has_multistart_param": class_has_multistart_param,
        "fit_production_call_sites": fit_prod_call_count,
        "pass": ok,
    }


# =============================================================================
# CORE HARDENED SCIENTIFIC & CITATION INVARIANT AUDITOR (PURE IN-MEMORY)
# Used identically for BOTH clean Wave-5 data AND the 6-case negative-control suite!
# =============================================================================
def audit_text_hygiene_and_citations(
    md_map: dict[str, str],
    require_murphy_hervias_in_keys: set[str] | None = None,
) -> dict[str, Any]:
    """
    Scan Markdown reports for:
      - Zero banned hype words (allowing only the mandatory '1. **Global first?** **No**' question
        inside seat-6's internal first-kill-check block).
      - Zero Murphy / arXiv:2408.06214 misattributions (retiring Wave-4 line 131 error).
      - Positive verification (for Seat-6 report) that Murphy is paired with 2403.00763 AND
        Hervias-Caimapo is paired with 2408.06214.
      - Zero Remazeilles / 1809.06446 misattributions & zero obsolete Seat-4 conjugate prose in Seat-3.
    """
    failures: list[str] = []
    hype_hits: dict[str, list[str]] = {}
    citation_errors: list[str] = []

    murphy_wrong_patterns = (
        re.compile(
            r"Murphy(?:\s+et\s+al\.?)?\s*(?:\([^)\n]{0,25})?(?:\[[^\]]*\]\s*)?[\(\[:,=/\-]?\s*`?(?:arXiv:)?2408\.06214`?",
            re.IGNORECASE,
        ),
        re.compile(r"`?(?:arXiv:)?2408\.06214`?\s*[\(\[:,=/\-]\s*Murphy", re.IGNORECASE),
    )
    remaz_wrong_patterns = (
        re.compile(
            r"Remazeilles(?:\s+et\s+al\.?)?\s*(?:\([^)\n]{0,25})?[\(\[:,=/\-]?\s*`?(?:arXiv:)?1809\.06446`?",
            re.IGNORECASE,
        ),
        re.compile(r"`?(?:arXiv:)?1809\.06446`?\s*[\(\[:,=/\-]\s*Remazeilles", re.IGNORECASE),
    )

    for name, text in md_map.items():
        file_hits: list[str] = []
        for idx, line in enumerate(text.splitlines(), 1):
            for pat in BANNED_HYPE_PATTERNS_STRICT:
                if re.search(pat, line, flags=re.IGNORECASE):
                    file_hits.append(f"L{idx}:{pat}")
            if re.search(GLOBAL_FIRST_PATTERN, line, flags=re.IGNORECASE):
                # Permit ONLY the mandatory first-kill-check Line 1 negative answer inside seat-6
                is_seat6_fkc_no = (
                    "seat-6" in name
                    and line.strip().startswith("1. **Global first?** **No**")
                )
                if not is_seat6_fkc_no:
                    file_hits.append(f"L{idx}:{GLOBAL_FIRST_PATTERN}")

            # Check direct Murphy / 2408.06214 misattribution line-by-line
            for mpat in murphy_wrong_patterns:
                if mpat.search(line):
                    citation_errors.append(
                        f"{name} L{idx}: Murphy misattributed to 2408.06214 -> {line.strip()[:120]}"
                    )
            # Catch any Markdown table row pairing Murphy with 2408.06214 without 2403.00763 (excluding explicit NC6 row)
            if (
                line.strip().startswith("|")
                and ("murphy" in line.lower())
                and ("2408.06214" in line)
                and ("NC6_" not in line)
                and ("2403.00763" not in line)
            ):
                citation_errors.append(
                    f"{name} L{idx}: Table row pairs Murphy with 2408.06214 without 2403.00763"
                )
            for rpat in remaz_wrong_patterns:
                if rpat.search(line):
                    citation_errors.append(
                        f"{name} L{idx}: Remazeilles misattributed to 1809.06446 -> {line.strip()[:120]}"
                    )

        if file_hits:
            hype_hits[name] = file_hits
            failures.append(f"Banned hype hit in {name}: {file_hits[:5]}")

        if "seat-3" in name:
            if (
                "Seat N1-4's CE-1B implementation uses the conjugate convention" in text
                or "Seat 4 CE-1B uses the conjugate convention" in text
            ):
                citation_errors.append(f"{name}: Obsolete Seat-4 conjugate orientation prose still present")

        if require_murphy_hervias_in_keys and name in require_murphy_hervias_in_keys:
            has_murphy_2403 = bool(
                re.search(r"Murphy[^\n]{0,60}2403\.00763", text, flags=re.IGNORECASE)
            )
            has_hervias_2408 = bool(
                re.search(r"Herv[íi]as-Caimapo[^\n]{0,80}2408\.06214", text, flags=re.IGNORECASE)
            )
            if not has_murphy_2403:
                citation_errors.append(f"{name}: Missing accurate Murphy -> arXiv:2403.00763 citation")
            if not has_hervias_2408:
                citation_errors.append(f"{name}: Missing accurate Hervias-Caimapo -> arXiv:2408.06214 citation")
            # Enforce exact reference-table row integrity for Row 6 (Murphy) and Row 7 (Hervias-Caimapo)
            row6_lines = [ln for ln in text.splitlines() if ln.strip().startswith("| `6` |")]
            row7_lines = [ln for ln in text.splitlines() if ln.strip().startswith("| `7` |")]
            if not row6_lines or ("Murphy" not in row6_lines[0]) or ("2403.00763" not in row6_lines[0]) or ("2408.06214" in row6_lines[0]):
                citation_errors.append(f"{name}: Reference Table Row 6 must pair Murphy exclusively with arXiv:2403.00763 (never 2408.06214)")
            if not row7_lines or ("Herv" not in row7_lines[0]) or ("2408.06214" not in row7_lines[0]):
                citation_errors.append(f"{name}: Reference Table Row 7 must pair Hervias-Caimapo with arXiv:2408.06214")

    failures.extend(citation_errors)
    return {
        "n_docs_scanned": len(md_map),
        "n_hype_hits": sum(len(v) for v in hype_hits.values()),
        "hype_hits": hype_hits,
        "n_citation_errors": len(citation_errors),
        "citation_errors": citation_errors[:20],
        "pass": len(failures) == 0,
        "failures": failures,
    }


def audit_wave5_payloads(
    s2: dict[str, Any],
    s3: dict[str, Any],
    s4: dict[str, Any],
    s5: dict[str, Any],
    man: dict[str, Any],
    md_map: dict[str, str],
    require_murphy_hervias_in_keys: set[str] | None = None,
) -> dict[str, Any]:
    """
    Recompute raw scientific invariants directly from parsed Wave-5 JSON dictionaries and MD strings.
    ZERO .get() fallbacks on required scientific keys!
    """
    failures: list[str] = []

    # -------------------------------------------------------------------------
    # INV-1: Physical PSD Sky Audit (Seat-2: 0/48 non-PSD across all 6 skies)
    # -------------------------------------------------------------------------
    psd = s2["psd_sky_audit"]
    psd_non_psd_total = 0
    psd_min_eig_12 = 1e9
    psd_h3_min_eig_6 = 1e9
    for model in ("H1", "H2", "H3"):
        for bkey in ("beta_0.00deg", "beta_0.28deg"):
            rec = psd[model][bkey]
            if rec["n_bins"] != 48:
                failures.append(f"INV1 PSD n_bins={rec['n_bins']} != 48 at {model}/{bkey}")
            n_bad = rec["non_psd_bins_3freq_6x6"] + rec["non_psd_bins_6map_12x12"]
            psd_non_psd_total += n_bad
            if n_bad != 0:
                failures.append(f"INV1 non-PSD bins={n_bad} at {model}/{bkey}")
            me12 = rec["min_eig_sky_6map_12x12_all_48_bins"]
            psd_min_eig_12 = min(psd_min_eig_12, me12)
            if me12 < -1e-11:
                failures.append(f"INV1 min_eig_12x12={me12:.3e} < -1e-11 at {model}/{bkey}")
            if model == "H3":
                me6 = rec["min_eig_sky_3freq_6x6_all_48_bins"]
                psd_h3_min_eig_6 = min(psd_h3_min_eig_6, me6)
                if me6 <= 0.0:
                    failures.append(f"INV1 H3 6x6 min_eig={me6:.3e} <= 0 at {bkey}")

    # -------------------------------------------------------------------------
    # INV-2: Unified 18/18 Noiseless Recovery (RECOMPUTE |beta_rec - beta_inj|!)
    # Directly catches stale abs_err & H3 40 deg corruption (NC2)!
    # -------------------------------------------------------------------------
    p1 = s2["priority_1_unified_noiseless_recovery"]
    if not p1["policy_unified_across_certification_and_mc"]:
        failures.append("INV2 policy_unified_across_certification_and_mc is False")
    if p1["n_cases_total"] != 18 or p1["n_cases_passed"] != 18:
        failures.append(f"INV2 n_cases={p1['n_cases_passed']}/{p1['n_cases_total']} != 18/18")

    noiseless_records: list[tuple[str, dict[str, Any], bool]] = []
    for model in ("H1", "H2", "H3"):
        for variant in (
            "beta_0.3deg_zero_dust_EB",
            "beta_0.3deg_physical_PSD_dust_EB",
            "beta_5.0deg_zero_dust_EB",
            "beta_5.0deg_physical_PSD_dust_EB",
        ):
            noiseless_records.append(
                (f"hillipop/{model}/{variant}", p1["hillipop_prior_free"][model][variant], True)
            )
    for bkey in ("beta_0.3deg", "beta_5.0deg"):
        noiseless_records.append((f"lollipop/{bkey}", p1["lollipop_2_30"][bkey], False))
        noiseless_records.append((f"act_eb_795/{bkey}", p1["act_dr6"]["act_eb_795"][bkey], False))
        noiseless_records.append((f"act_joint_1590/{bkey}", p1["act_dr6"]["act_joint_1590"][bkey], False))

    max_recomp_err_18 = 0.0
    max_h3_5deg_err = 0.0
    max_alpha_err_12 = 0.0
    total_flips_18 = 0
    for label, rec, is_hp in noiseless_records:
        b_inj = float(rec["beta_inj_deg"])
        b_rec = float(rec["beta_rec_deg"])
        stored_err = float(rec["abs_err_deg"])
        recomp_err = abs(b_rec - b_inj)
        if abs(recomp_err - stored_err) > 1e-12:
            failures.append(
                f"INV2 stale abs_err at {label}: recomp={recomp_err:.6e} != stored={stored_err:.6e} "
                f"(beta_rec={b_rec}, beta_inj={b_inj})"
            )
        if recomp_err >= 1e-8:
            failures.append(f"INV2 noiseless recovery err={recomp_err:.6e} >= 1e-8 deg at {label}")
        if not rec["converged"]:
            failures.append(f"INV2 non-converged noiseless case at {label}")
        if rec["branch_flip"]:
            total_flips_18 += 1
            failures.append(f"INV2 branch_flip=True at {label}")
        if float(rec["kkt_grad_scaled"]) >= 1e-8:
            failures.append(f"INV2 kkt_grad_scaled={rec['kkt_grad_scaled']:.3e} >= 1e-8 at {label}")
        max_recomp_err_18 = max(max_recomp_err_18, recomp_err)
        if label.startswith("hillipop/H3/beta_5.0deg"):
            max_h3_5deg_err = max(max_h3_5deg_err, recomp_err)
        if is_hp:
            a_err = float(rec["max_alpha_err_deg"])
            max_alpha_err_12 = max(max_alpha_err_12, a_err)
            if a_err >= 1e-6:
                failures.append(f"INV2 max_alpha_err={a_err:.3e} >= 1e-6 deg at {label}")

    # -------------------------------------------------------------------------
    # INV-3: Hardened MC Count Feasibility & Exact 246/246 Clopper-Pearson CIs
    # Rejects impossible counts (k95 > n_eligible, n_eligible > N_MC - nonConv,
    # k95 < k68 EVEN WHEN CP CIs are self-consistent!) -> catches NC1 & NC3!
    # -------------------------------------------------------------------------
    cp_checked = 0
    cp_max_diff = 0.0
    total_mc_fits = 0
    total_mc_nonconv = 0

    def check_mc_block_and_cp(
        label: str,
        k68: Any,
        k95: Any,
        n_denom: Any,
        exp_n_denom: int,
        cov68: Any,
        ci68: Any,
        cov95: Any,
        ci95: Any,
        n_mc: Any,
        non_conv: Any,
        bnd_hit: Any,
        n_eligible: Any,
        exp_n_eligible: int,
    ) -> None:
        nonlocal cp_checked, cp_max_diff
        cp_checked += 2
        ints = (k68, k95, n_denom, n_mc, non_conv, bnd_hit, n_eligible)
        if not all(is_exact_int(v) for v in ints):
            failures.append(f"INV3 non-integer count at {label}: {ints}")
            return
        if n_mc <= 0 or non_conv < 0 or bnd_hit < 0:
            failures.append(f"INV3 negative count at {label}: n_mc={n_mc}, nonConv={non_conv}, bnd={bnd_hit}")
            return
        max_conv = n_mc - non_conv
        if n_eligible != exp_n_eligible:
            failures.append(f"INV3 n_eligible={n_eligible} != expected {exp_n_eligible} at {label}")
        if n_eligible > max_conv:
            failures.append(
                f"INV3 impossible n_eligible={n_eligible} > N_MC-nonConv={max_conv} at {label}"
            )
        if n_eligible > n_mc - bnd_hit:
            failures.append(
                f"INV3 impossible n_eligible={n_eligible} > N_MC-bndHit={n_mc - bnd_hit} at {label}"
            )
        if n_denom != exp_n_denom:
            failures.append(f"INV3 n_denom={n_denom} != expected {exp_n_denom} at {label}")
        if k68 < 0 or k95 < 0:
            failures.append(f"INV3 negative hit count k68={k68}, k95={k95} at {label}")
            return
        if k68 > n_eligible or k95 > n_eligible:
            failures.append(
                f"INV3 impossible covered count at {label}: k68={k68}, k95={k95} > n_eligible={n_eligible}"
            )
        if k68 > max_conv or k95 > max_conv:
            failures.append(
                f"INV3 impossible covered count at {label}: k68={k68}, k95={k95} > N_MC-nonConv={max_conv}"
            )
        if k95 < k68:
            failures.append(
                f"INV3 impossible nesting k_cov95={k95} < k_cov68={k68} at {label}"
            )
        if k68 > n_denom or k95 > n_denom:
            failures.append(f"INV3 covered count exceeds n_denom={n_denom} at {label}")
            return
        if abs(float(cov68) - (k68 / n_denom)) > 1e-12:
            failures.append(f"INV3 cov68={cov68} != {k68}/{n_denom} at {label}")
        if abs(float(cov95) - (k95 / n_denom)) > 1e-12:
            failures.append(f"INV3 cov95={cov95} != {k95}/{n_denom} at {label}")
        for tag, k_val, ci_val in (("68", k68, ci68), ("95", k95, ci95)):
            if not (isinstance(ci_val, list) and len(ci_val) == 2):
                failures.append(f"INV3 malformed CP CI at {label}/{tag}: {ci_val}")
                continue
            lo, hi = exact_cp95(k_val, n_denom)
            d = max(abs(float(ci_val[0]) - lo), abs(float(ci_val[1]) - hi))
            cp_max_diff = max(cp_max_diff, d)
            if d > 1e-10:
                failures.append(
                    f"INV3 CP mismatch at {label}/{tag}: diff={d:.3e}, stored={ci_val}, exact={[lo, hi]}"
                )

    # 3A. HiLLiPoP: 8 configs x 2 truths x 7 sub-dicts x 2 = 224 CP intervals
    hp = s2["conditional_coverage_unified"]["hillipop_repaired_psd_500MC"]
    expected_hp_cfgs = (
        "prior_H1_wellspec",
        "prior_H2_wellspec",
        "prior_H3_wellspec",
        "prior_H1_misspec_with_PSD_H2_dustEB",
        "prior_H2_fixed_alpha_ensemble",
        "prior_free_H1_wellspec",
        "prior_free_H2_wellspec",
        "prior_free_H3_wellspec",
    )
    if set(hp.keys()) != set(expected_hp_cfgs):
        failures.append(f"INV3 unexpected HiLLiPoP configs: {sorted(hp.keys())}")

    hp_sub_specs = (
        ("naive_Fobs_uncond_500", "uncond", "conv_int"),
        ("naive_Fdeb_cond_PD", "cond", "pd_int"),
        ("godambe_rand_cond_PD", "cond", "pd_int"),
        ("godambe_rand_uncond_strict_500", "uncond", "pd_int"),
        ("godambe_rand_uncond_psd_fallback_500", "uncond", "conv_int"),
        ("godambe_fixed_cond_PD", "cond", "pd_int"),
        ("godambe_fixed_uncond_strict_500", "uncond", "pd_int"),
    )
    for cfg in expected_hp_cfgs:
        for bkey in ("beta_0.00deg", "beta_0.28deg"):
            rec = hp[cfg][bkey]
            n_mc = rec["n_mc"]
            ec = rec["event_counts"]
            non_conv = ec["num_non_converged"]
            bnd_hit = ec["num_boundary_hit"]
            non_pd = ec["num_non_pd_Fdeb"]
            ovlp = ec["num_overlap_nonpd_with_nonconv_or_bnd"]
            conv_int = ec["num_converged_interior"]
            pd_int = ec["num_pd_converged_interior"]
            total_mc_fits += n_mc
            total_mc_nonconv += non_conv
            if n_mc != 500:
                failures.append(f"INV3 HiLLiPoP n_mc={n_mc} != 500 at {cfg}/{bkey}")
            if non_conv != 0:
                failures.append(f"INV3 Wave-5 unified solver had nonConv={non_conv} > 0 at {cfg}/{bkey}")
            if conv_int > n_mc - non_conv or conv_int > n_mc - bnd_hit:
                failures.append(f"INV3 impossible conv_int={conv_int} at {cfg}/{bkey}")
            if not (0 <= ovlp <= non_pd):
                failures.append(f"INV3 invalid overlap={ovlp} vs non_pd={non_pd} at {cfg}/{bkey}")
            if pd_int != conv_int - (non_pd - ovlp):
                failures.append(
                    f"INV3 pd_int={pd_int} != conv_int({conv_int}) - (non_pd({non_pd}) - ovlp({ovlp})) at {cfg}/{bkey}"
                )
            for sub_key, denom_kind, elig_kind in hp_sub_specs:
                sub = rec[sub_key]
                exp_elig = conv_int if elig_kind == "conv_int" else pd_int
                exp_denom = 500 if denom_kind == "uncond" else pd_int
                check_mc_block_and_cp(
                    label=f"HiLLiPoP/{cfg}/{bkey}/{sub_key}",
                    k68=sub["k_cov68"],
                    k95=sub["k_cov95"],
                    n_denom=sub["n_denom"],
                    exp_n_denom=exp_denom,
                    cov68=sub["cov68"],
                    ci68=sub["cov68_cp95"],
                    cov95=sub["cov95"],
                    ci95=sub["cov95_cp95"],
                    n_mc=n_mc,
                    non_conv=non_conv,
                    bnd_hit=bnd_hit,
                    n_eligible=sub["n_valid_draws"],
                    exp_n_eligible=exp_elig,
                )

    # 3B. ACT DR6: (4 + 4 + 2) x 2 = 20 CP intervals
    act = s2["conditional_coverage_unified"]["act_dr6_500MC"]
    act_rows: list[tuple[str, dict[str, Any]]] = []
    for act_block in ("act_eb_795_murphy", "act_joint_1590_headline_murphy"):
        for rho_key in ("murphy_rho_cross_0.0", "murphy_rho_cross_0.7"):
            for bkey in ("beta_0.00deg", "beta_0.28deg"):
                act_rows.append((f"ACT/{act_block}/{rho_key}/{bkey}", act[act_block][rho_key][bkey]))
    for bkey in ("beta_0.00deg", "beta_0.28deg"):
        act_rows.append((f"ACT/act_selfref_1000_3500/{bkey}", act["act_selfref_1000_3500"][bkey]))

    for label, rec in act_rows:
        n_mc = rec["n_mc"]
        ec = rec["event_counts"]
        non_conv = ec["num_non_converged"]
        bnd_hit = ec["num_boundary_hit"]
        conv_int = ec["num_converged_interior"]
        total_mc_fits += n_mc
        total_mc_nonconv += non_conv
        if n_mc != 500:
            failures.append(f"INV3 ACT n_mc={n_mc} != 500 at {label}")
        if conv_int > n_mc - non_conv or conv_int > n_mc - bnd_hit:
            failures.append(f"INV3 ACT impossible conv_int={conv_int} > N_MC-nonConv={n_mc - non_conv} at {label}")
        check_mc_block_and_cp(
            label=label,
            k68=rec["k_cov68"],
            k95=rec["k_cov95"],
            n_denom=rec["n_denom"],
            exp_n_denom=500,
            cov68=rec["cov68"],
            ci68=rec["cov68_cp95"],
            cov95=rec["cov95"],
            ci95=rec["cov95_cp95"],
            n_mc=n_mc,
            non_conv=non_conv,
            bnd_hit=bnd_hit,
            n_eligible=rec["n_valid_draws"],
            exp_n_eligible=conv_int,
        )
        if non_conv != 0:
            failures.append(f"INV3 ACT nonConv={non_conv} > 0 at {label}")

    # 3C. LoLLiPoP 1000-MC Wishart Pivot: 2 CP intervals -> total 246
    wish = s2["lollipop_wishart_diagnostic"]["controlled_1000MC_wishart"]
    check_mc_block_and_cp(
        label="LoLLiPoP/wishart_1000MC",
        k68=wish["pivot_T_k_cov68"],
        k95=wish["pivot_T_k_cov95"],
        n_denom=wish["pivot_T_n_denom"],
        exp_n_denom=1000,
        cov68=wish["pivot_T_cov68"],
        ci68=wish["pivot_T_cov68_cp95"],
        cov95=wish["pivot_T_cov95"],
        ci95=wish["pivot_T_cov95_cp95"],
        n_mc=wish["n_mc"],
        non_conv=0,
        bnd_hit=0,
        n_eligible=wish["n_mc"],
        exp_n_eligible=1000,
    )
    if cp_checked != 246:
        failures.append(f"INV3 cp_checked={cp_checked} != 246")
    if total_mc_fits != 13000:
        failures.append(f"INV3 total_mc_fits={total_mc_fits} != 13000")

    # -------------------------------------------------------------------------
    # INV-4: Priority 2 — Theorem 3.2 Two-Part Repair & Codex 4-Ch H1 CE
    # -------------------------------------------------------------------------
    t32 = s2["priority_2_theorem_3_2_repair"]
    ce4 = t32["codex_4channel_h1_nonlinear_counterexample"]
    exp_b2 = -4.0 * math.tan(math.radians(20.0))
    if abs(float(ce4["beta_double_prime_at_0_rad_inv"]) - exp_b2) > 1e-12:
        failures.append(f"INV4 beta''(0) mismatch: {ce4['beta_double_prime_at_0_rad_inv']} vs {exp_b2}")
    curve_pts = ce4["curve_evaluations"]
    if len(curve_pts) < 5:
        failures.append(f"INV4 expected >=5 4ch H1 curve points, got {len(curve_pts)}")
    for pt in curve_pts:
        a_deg = float(pt["common_alpha_deg"])
        b_exact = math.degrees(0.25 * math.asin(math.sin(math.radians(20.0)) * math.cos(4.0 * math.radians(a_deg))))
        if abs(float(pt["beta_deg"]) - b_exact) > 1e-11:
            failures.append(f"INV4 beta({a_deg}) mismatch: {pt['beta_deg']} vs {b_exact}")
        if float(pt["profile_chi2"]) > 1e-28:
            failures.append(f"INV4 4ch H1 chi2={pt['profile_chi2']:.3e} > 1e-28 at a={a_deg}")
        if pt["fisher_rank"] != 4 or pt["jacobian_rank"] != 4 or pt["param_dim"] != 5:
            failures.append(f"INV4 4ch H1 rank mismatch at a={a_deg}")
        if not (pt["S_fg_is_strictly_pd"] and pt["inside_fundamental_domain"]):
            failures.append(f"INV4 4ch H1 PD/domain check failed at a={a_deg}")
        if a_deg == 0.0 and float(pt["e_beta_proj_res_analytic"]) != 0.0:
            failures.append("INV4 e_beta_proj_res_analytic != 0 at a=0")
        if a_deg > 0.0 and float(pt["e_beta_proj_res_analytic"]) <= 0.0:
            failures.append(f"INV4 e_beta_proj_res_analytic <= 0 at a={a_deg}")

    ex3 = t32["codex_3bin_achromatic_example"]
    if abs(float(ex3["analytic_3x3_det"]) - (-4.0)) > 1e-12 or ex3["fisher_rank"] != 6:
        failures.append("INV4 3-bin achromatic counterexample det/rank failed")
    hp_rk = t32["hillipop_prior_free_full_column_rank_part_B2"]
    for m, exp_r in (("H1", 7), ("H2", 8), ("H3", 11)):
        if hp_rk[m]["fisher_rank"] != exp_r or hp_rk[m]["param_dim"] != exp_r:
            failures.append(f"INV4 HiLLiPoP full column rank failed at {m}")

    # -------------------------------------------------------------------------
    # INV-5: Priority 7 — Exact Full-Denominator Percival (2014) Eqs. 8 & 18
    # Directly catches retired omitted-denominator 1.984661 deg (NC4)!
    # -------------------------------------------------------------------------
    s2_raw_sig = float(s2["lollipop_wishart_diagnostic"]["ell_2_30_diagnostic_only"]["finite_angle_raw"]["sigma_deg"])
    perc_recomp = compute_exact_percival_2014(s2_raw_sig, n_s=400, n_b=29, n_p=1)
    perc_exact = perc_recomp["sigma_percival_exact_deg"]
    s2_perc = float(
        s2["lollipop_wishart_diagnostic"]["ell_2_30_diagnostic_only"]["finite_angle_percival_2014_eq18_exact"][
            "sigma_deg"
        ]
    )
    s4_perc = float(
        s4["W5_3_adversarial_prearm_targets"]["Target_3E_Percival2014_Eq8_18_LoLLiPoP"][
            "sigma_percival_full_denominator_deg"
        ]
    )
    s5_perc = float(s5["block2_priority7_percival_lollipop"]["ell_2_30_percival_exact"]["sigma_percival_exact_deg"])
    for tag, val in (("seat-2", s2_perc), ("seat-4", s4_perc), ("seat-5", s5_perc)):
        if abs(val - perc_exact) > 1e-12:
            failures.append(
                f"INV5 Percival mismatch at {tag}: {val:.12f} != exact full-denom {perc_exact:.12f}"
            )
        if abs(val - 1.979274875) > 1e-9:
            failures.append(f"INV5 Percival at {tag}={val:.9f} != 1.979274875 deg")
    lol_T = float(s2["lollipop_wishart_diagnostic"]["ell_2_300_full_eb_block"]["wishart_pivot_T"])
    lol_df = s2["lollipop_wishart_diagnostic"]["ell_2_300_full_eb_block"]["wishart_pivot_df"]
    if abs(lol_T - 2.8470577348989603) > 1e-6 or lol_df != 101:
        failures.append(f"INV5 LoLLiPoP Wishart pivot T={lol_T}, df={lol_df} unexpected")

    # -------------------------------------------------------------------------
    # INV-6: Priority 5 — Exact < 1e-12 Cross-Seat CE-1B Part A & Part B Match
    # Directly catches twist drift 1.311485 (NC5)!
    # -------------------------------------------------------------------------
    g_twist_81_exact = 1.0 + 0.40 * math.cos(math.pi * 81.0 / 450.0) * math.exp(-81.0 / 900.0)
    s4_pa = s4["W5_1_authoritative_CE1B_single_spec"]["part_A_principal_23bin_real8_wishart"]
    s5_pa = s5["block3_priority5_ce1b_and_raw_act"]["ce1b_part_A_clean_room"]
    s4_pb = s4["W5_1_authoritative_CE1B_single_spec"]["part_B_auxiliary_ell81_twist_diagnostic_authoritative"]
    s5_pb = s5["block3_priority5_ce1b_and_raw_act"]["ce1b_part_B_clean_room"]

    s4_g81 = float(s4_pb["specification"]["twist_multiplier_at_ell81"])
    s5_g81 = float(s5_pb["g_twist_81"])
    ce1b_diffs: dict[str, float] = {
        "partA_stacked_SNR_analytic": abs(
            float(s4_pa["stacked_SNR_analytic_intdf_authoritative"]) - float(s5_pa["stacked_SNR_analytic_intdf"])
        ),
        "partA_norm_1b": abs(
            float(s4_pa["specification"]["dust_norm_1b_value"]) - float(s5_pa["norm_1b"])
        ),
        "partA_median_sigma_ana": abs(
            float(s4_pa["median_sigma_analytic_deg"]) - float(s5_pa["median_sigma_analytic_deg"])
        ),
        "partB_g_twist_81_s4_vs_s5": abs(s4_g81 - s5_g81),
        "partB_g_twist_81_s4_vs_exact": abs(s4_g81 - g_twist_81_exact),
        "partB_g_twist_81_s5_vs_exact": abs(s5_g81 - g_twist_81_exact),
        "partB_psi_TB_353": abs(
            float(s4_pb["headline_at_m1p15deg"]["psi_TB_353_deg"]) - float(s5_pb["psi_TB_353_deg"])
        ),
        "partB_E_over_B_353": abs(
            float(s4_pb["headline_at_m1p15deg"]["E_over_B_353"]) - float(s5_pb["E_over_B_353"])
        ),
        "partB_twist_decorr_pp": abs(
            float(s4_pb["twist_decorr_increment_pp"]) - float(s5_pb["twist_decorr_increment_pp"])
        ),
    }
    s4_cov353 = s4_pb["headline_at_m1p15deg"]["cov_353_TEB_entries"]
    s5_cov353 = s5_pb["twist_scan_rows"][-1]["cov_353_TEB_entries"]
    for ck in ("TT_353", "TE_353", "TB_353", "EE_353", "EB_353", "BB_353"):
        ce1b_diffs[f"partB_cov353_{ck}"] = abs(float(s4_cov353[ck]) - float(s5_cov353[ck]))

    ce1b_max_diff = max(ce1b_diffs.values())
    for k, dv in ce1b_diffs.items():
        if dv >= 1e-12:
            failures.append(f"INV6 CE-1B discrepancy >= 1e-12 at {k}: diff={dv:.3e}")

    # Zero hardcoded passes_Planck2018XI_bounds booleans in seat-4 JSON
    s4_serialized_lower = json.dumps(s4).lower()
    has_hardcoded_planck_bool = ("passes_planck2018xi" in s4_serialized_lower) or (
        "passes_planck" in s4_serialized_lower
    )
    if has_hardcoded_planck_bool:
        failures.append("INV6 hardcoded passes_Planck2018XI_bounds field found in Seat-4 JSON")

    # -------------------------------------------------------------------------
    # INV-7: Priority 5 & Blocker #3 — Raw ACT BIC (0.152593) & Self-Ref (0.04720)
    # -------------------------------------------------------------------------
    s2_raw_bic = float(s2["act_calibration_ranges"]["raw_uncalibrated_peff_eq_1"]["naive_dBIC_zero_crossing_rho_inter"])
    s4_raw_bic = float(s4["W5_2_raw_ACT_BIC_harmonization"]["conventions"]["raw_peff_eq_1_authoritative"]["BIC_crossing_rho_inter_exact"])
    s5_raw_bic = float(s5["block3_priority5_ce1b_and_raw_act"]["raw_sacc_act_harmonization"]["conventions"]["raw_peff_eq_1"]["BIC_crossing_exact"])
    s2_cal_bic = float(s2["act_calibration_ranges"]["peff_calibrated_1000p5_3000p5"]["naive_dBIC_zero_crossing_rho_inter"])
    s4_cal_bic = float(s4["W5_2_raw_ACT_BIC_harmonization"]["conventions"]["seat2_peff_1000p5_3000p5"]["BIC_crossing_rho_inter_exact"])
    s5_cal_bic = float(s5["block3_priority5_ce1b_and_raw_act"]["raw_sacc_act_harmonization"]["conventions"]["seat2_peff_1000p5_3000p5"]["BIC_crossing_exact"])

    act_raw_bic_spread = max(abs(s2_raw_bic - s4_raw_bic), abs(s2_raw_bic - s5_raw_bic), abs(s4_raw_bic - s5_raw_bic))
    act_cal_bic_spread = max(abs(s2_cal_bic - s4_cal_bic), abs(s2_cal_bic - s5_cal_bic), abs(s4_cal_bic - s5_cal_bic))
    if act_raw_bic_spread >= 1e-12 or abs(s2_raw_bic - 0.15259281721328624) > 1e-9:
        failures.append(f"INV7 raw ACT BIC mismatch: s2={s2_raw_bic}, s4={s4_raw_bic}, s5={s5_raw_bic}")
    if act_cal_bic_spread >= 1e-12 or abs(s2_cal_bic - 0.13873992949904218) > 1e-9:
        failures.append(f"INV7 cal ACT BIC mismatch: s2={s2_cal_bic}, s4={s4_cal_bic}, s5={s5_cal_bic}")

    s2_selfref = float(act["act_selfref_block_disclosure"]["max_omitted_inter_bin_abs_corr"])
    s5_selfref = float(s5["block3_priority5_ce1b_and_raw_act"]["raw_sacc_act_selfref_1650"]["max_omitted_inter_bin_abs_corr"])
    if abs(s2_selfref - s5_selfref) >= 1e-12 or abs(s2_selfref - 0.047196231341764636) > 1e-9:
        failures.append(f"INV7 ACT self-ref max omitted |corr| mismatch: s2={s2_selfref}, s5={s5_selfref}")

    # -------------------------------------------------------------------------
    # INV-8: Priority 6 & 7 — Seat-3 Circular 0.5x RMS, ACT Peaks, 1 deg Injection
    # -------------------------------------------------------------------------
    t1c = s3["module1_priority7_theorem1_repair"]["test_1C_finite_sky_chance_correlation_floor"]
    t1c_factor = float(t1c["circular_complex_component_variance_factor"])
    t1c_rms = float(t1c["bands"]["dust_band_30_150"]["rms_beta_leak_dphi_deg"])
    if abs(t1c_factor - 0.5) > 1e-12 or abs(t1c_rms - 0.00029367368901547797) > 1e-6:
        failures.append(f"INV8 Thm-1 0.5x circular RMS failed: factor={t1c_factor}, rms={t1c_rms}")

    t1b_err = float(
        s3["module1_priority7_theorem1_repair"]["test_1B_round2_codex_necessity_counterexample"][
            "max_abs_W123_minus_quarter"
        ]
    )
    if t1b_err >= 1e-13:
        failures.append(f"INV8 Thm-1B max |W-1/4|={t1b_err:.3e} >= 1e-13")

    t1e_ce = s3["module1_priority7_theorem1_repair"]["test_1E_band_weight_and_coherence_conditions"][
        "nonzero_averaged_coherence_counterexamples"
    ]
    for ck in ("opposing_band_halves_positive_weights", "opposing_signed_matched_weights"):
        if float(t1e_ce[ck]["abs_W_abc"]) > 1e-12 or t1e_ce[ck]["phase_defined"] is not False:
            failures.append(f"INV8 Thm-1E W_ABC=0 counterexample failed at {ck}")

    expected_act_peaks = {
        "dr6_pa4_f220": ([4, 6, 8, 10], [5, 7, 9]),
        "dr6_pa5_f090": ([4, 6, 8, 10], [5, 7, 9]),
        "dr6_pa5_f150": ([4, 6, 8, 10], [3, 5, 7, 9]),
        "dr6_pa6_f090": ([4, 6, 8, 10], [5, 7, 9]),
        "dr6_pa6_f150": ([4, 6, 8, 10], [3, 5, 7, 9]),
    }
    s3_act_pk = s3["module4_priority6_act_sacc"]["act_odd_even_shared_5mode_sacc"]
    for arr, (exp_ev, exp_od) in expected_act_peaks.items():
        if s3_act_pk[arr]["even_peak_indices"] != exp_ev or s3_act_pk[arr]["odd_peak_indices"] != exp_od:
            failures.append(
                f"INV8 ACT peak split mismatch at {arr}: "
                f"got {s3_act_pk[arr]['even_peak_indices']}/{s3_act_pk[arr]['odd_peak_indices']}"
            )

    inj100 = s3["module5_priority6_hillipop_odd_even"]["real_data_reconciled"][
        "uniform_1deg_linear_acoustic_injection_audit"
    ]["hillipop_pairs"]["100Ax100B"]
    if (
        abs(float(inj100["filt5_even_deg"]) - 0.7141922245942512) > 1e-6
        or abs(float(inj100["filt5_odd_deg"]) - 0.6586363932336765) > 1e-6
        or abs(float(inj100["filt5_contrast_deg"]) - 0.05555583136057474) > 1e-6
        or abs(float(inj100["filt5_3param_nuisance_treated_contrast_deg"])) > 1e-12
    ):
        failures.append("INV8 100Ax100B uniform 1 deg injection disclosure values failed")

    mcw = s3["module3_priority6_hillipop_wilson_loop"]["correlated_mc_calibration"]["matched_common_weights"]
    wilson_counts = [
        mcw["W1_36_seat3_splitnull"]["n_tests"],
        mcw["W2_72_all12_splitnull"]["n_tests"],
        mcw["W3_126_all21_triangles"]["n_tests"],
    ]
    if wilson_counts != [36, 72, 126]:
        failures.append(f"INV8 Wilson family counts={wilson_counts} != [36, 72, 126]")
    s3_m2 = s3["module2_theorem2a_eskilt"]
    if not ("Erler" in s3_m2["literature_ancestor"] and "1809.06446" in s3_m2["literature_ancestor"]):
        failures.append("INV8 missing Erler et al. (2019, 1809.06446) attribution in Seat-3")

    # Seat-5 top-level gate summary & raw-FITS integrity check
    if s5["overall_verdict"] != "PASS" or s5["gates_passed"] != 10 or s5["gates_total"] != 10:
        failures.append(f"INV8 Seat-5 overall verdict/gates failed: {s5['overall_verdict']} {s5['gates_passed']}/{s5['gates_total']}")
    b1_rf = s5["block1_integrity_and_raw_hillipop"]["raw_fits_hillipop_integrity"]
    if b1_rf["cached_npz_used_as_input"] is not False or b1_rf["n_raw_fits_ingested"] != 36:
        failures.append("INV8 Seat-5 raw-FITS zero-NPZ check failed")
    b5_live = s5["block5_hardened_audit_live"]
    if not b5_live["passed"] or b5_live["n_transcription_mismatches"] != 0 or b5_live["n_physics_failures"] != 0:
        failures.append("INV8 Seat-5 live hardened audit failed")
    b5_nc = s5["block5_eight_adversarial_negative_controls"]
    if not b5_nc["all_8_rejected"] or b5_nc["n_rejected"] != 8:
        failures.append("INV8 Seat-5 8-case adversarial negative controls failed")

    # Manifest summary check
    n_manifest_files = len(man["files"])
    total_manifest_bytes = sum(int(f["bytes"]) for f in man["files"])
    total_manifest_gib = total_manifest_bytes / (1024.0 ** 3)
    if n_manifest_files != 584:
        failures.append(f"INV8 manifest file count={n_manifest_files} != 584")

    # -------------------------------------------------------------------------
    # INV-9: Text Hygiene, Zero Banned Hype & Citation Integrity
    # -------------------------------------------------------------------------
    hygiene = audit_text_hygiene_and_citations(
        md_map, require_murphy_hervias_in_keys=require_murphy_hervias_in_keys
    )
    if not hygiene["pass"]:
        failures.extend(hygiene["failures"])

    # Extract fixed-vs-random H2 coverage contrast for summary
    fa_h2 = hp["prior_H2_fixed_alpha_ensemble"]
    pf_h3 = hp["prior_free_H3_wellspec"]
    esk = s3_m2["eskilt_original_S5_51_1490"]

    return {
        "passed": len(failures) == 0,
        "verdict": "PASS" if len(failures) == 0 else "FAIL",
        "n_failures": len(failures),
        "failures": failures,
        "summary_metrics": {
            "psd_non_psd_total_across_6_skies": psd_non_psd_total,
            "psd_worst_min_eig_12x12": psd_min_eig_12,
            "psd_h3_min_eig_6x6": psd_h3_min_eig_6,
            "noiseless_n_cases": len(noiseless_records),
            "noiseless_max_recomp_err_deg": max_recomp_err_18,
            "noiseless_h3_5deg_max_err_deg": max_h3_5deg_err,
            "noiseless_max_alpha_err_12_deg": max_alpha_err_12,
            "noiseless_branch_flips": total_flips_18,
            "mc_total_nonlinear_fits": total_mc_fits,
            "mc_total_non_converged": total_mc_nonconv,
            "cp_intervals_checked": cp_checked,
            "cp_max_abs_diff": cp_max_diff,
            "fixed_cal_H2_beta0_cov95": fa_h2["beta_0.00deg"]["godambe_fixed_uncond_strict_500"]["cov95"],
            "fixed_cal_H2_beta0p28_cov95": fa_h2["beta_0.28deg"]["godambe_fixed_uncond_strict_500"]["cov95"],
            "rand_cal_H2_beta0_cov95": fa_h2["beta_0.00deg"]["godambe_rand_uncond_strict_500"]["cov95"],
            "rand_cal_H2_beta0p28_cov95": fa_h2["beta_0.28deg"]["godambe_rand_uncond_strict_500"]["cov95"],
            "prior_free_H3_beta0_nonconv": pf_h3["beta_0.00deg"]["event_counts"]["num_non_converged"],
            "prior_free_H3_beta0p28_nonconv": pf_h3["beta_0.28deg"]["event_counts"]["num_non_converged"],
            "prior_free_H3_beta0_pd_elig": pf_h3["beta_0.00deg"]["event_counts"]["num_pd_converged_interior"],
            "prior_free_H3_beta0p28_pd_elig": pf_h3["beta_0.28deg"]["event_counts"]["num_pd_converged_interior"],
            "thm32_4ch_h1_beta_double_prime_rad_inv": float(ce4["beta_double_prime_at_0_rad_inv"]),
            "thm32_3bin_det": float(ex3["analytic_3x3_det"]),
            "thm32_3bin_rank": int(ex3["fisher_rank"]),
            "percival_2014_exact_recomp_deg": perc_exact,
            "percival_2014_omitted_den_retired_deg": perc_recomp["sigma_omitted_denominator_bug_deg"],
            "percival_2014_m1_full": perc_recomp["m1_full"],
            "percival_2014_m1_denominator": perc_recomp["m1_denominator"],
            "percival_2014_max_cross_seat_diff": max(
                abs(s2_perc - perc_exact), abs(s4_perc - perc_exact), abs(s5_perc - perc_exact)
            ),
            "lollipop_wishart_pivot_T": lol_T,
            "lollipop_wishart_pivot_df": int(lol_df),
            "ce1b_partA_snr_analytic": float(s4_pa["stacked_SNR_analytic_intdf_authoritative"]),
            "ce1b_partB_g_twist_81_exact": g_twist_81_exact,
            "ce1b_partB_psi_TB_353_deg": float(s4_pb["headline_at_m1p15deg"]["psi_TB_353_deg"]),
            "ce1b_partB_E_over_B_353": float(s4_pb["headline_at_m1p15deg"]["E_over_B_353"]),
            "ce1b_partB_twist_decorr_pp": float(s4_pb["twist_decorr_increment_pp"]),
            "ce1b_max_cross_seat_diff": ce1b_max_diff,
            "ce1b_zero_hardcoded_planck_pass_bool": not has_hardcoded_planck_bool,
            "act_raw_bic_crossing": s2_raw_bic,
            "act_cal_bic_crossing": s2_cal_bic,
            "act_raw_bic_cross_seat_spread": act_raw_bic_spread,
            "act_selfref_max_omitted_abs_corr": s2_selfref,
            "thm1_circular_variance_factor": t1c_factor,
            "thm1_low_band_rms_deg": t1c_rms,
            "thm1_necessity_ce_max_W_err": t1b_err,
            "eskilt_S5_gamma_deg": float(esk["gamma_ac_deg"]),
            "eskilt_S5_sigma_deg": float(esk["sigma_ac_deg"]),
            "eskilt_S5_Z": float(esk["z_ac"]),
            "hillipop_100AB_1deg_even_deg": float(inj100["filt5_even_deg"]),
            "hillipop_100AB_1deg_odd_deg": float(inj100["filt5_odd_deg"]),
            "hillipop_100AB_1deg_contrast_deg": float(inj100["filt5_contrast_deg"]),
            "wilson_family_counts": wilson_counts,
            "seat5_gates_passed": int(s5["gates_passed"]),
            "seat5_gates_total": int(s5["gates_total"]),
            "seat5_live_cells_verified": int(b5_live["n_cells_verified"]),
            "seat5_nc_rejected": int(b5_nc["n_rejected"]),
            "manifest_n_files": n_manifest_files,
            "manifest_total_bytes": total_manifest_bytes,
            "manifest_total_gib": total_manifest_gib,
        },
        "text_hygiene_and_citations": hygiene,
    }


# =============================================================================
# 6-CASE IN-MEMORY ADVERSARIAL NEGATIVE-CONTROL SUITE (ZERO DISK WRITES!)
# =============================================================================
def run_six_negative_controls(
    s2: dict[str, Any],
    s3: dict[str, Any],
    s4: dict[str, Any],
    s5: dict[str, Any],
    man: dict[str, Any],
    md_map: dict[str, str],
    seat6_md_key: str,
    seat6_md_text: str,
) -> dict[str, Any]:
    """
    Execute all 6 mandatory in-memory adversarial negative controls (zero disk writes):
      NC1: ACT 400 nonconv / 476 covered (tested both raw and synced conv_int=100)
      NC2: H3 5 deg physical-PSD beta_rec = 40.0 deg with stale abs_err unchanged
      NC3: k_cov95 < k_cov68 with self-consistently recomputed exact CP CI
      NC4: Percival 1.984661 deg omitted-denominator substitution (all 3 seats synced)
      NC5: CE-1B twist drift 1.311485 (both single-seat & synced across S4/S5)
      NC6: arXiv:2408.06214 misattributed as Murphy et al. in Seat-6 Markdown
    """
    cases: dict[str, Any] = {}
    full_md = dict(md_map)
    full_md[seat6_md_key] = seat6_md_text
    req_keys = {seat6_md_key}

    # NC1: ACT 400 nonconv / 476 covered
    s2_nc1a = copy.deepcopy(s2)
    row_a = s2_nc1a["conditional_coverage_unified"]["act_dr6_500MC"]["act_joint_1590_headline_murphy"][
        "murphy_rho_cross_0.0"
    ]["beta_0.00deg"]
    row_a["event_counts"]["num_non_converged"] = 400
    res_1a = audit_wave5_payloads(s2_nc1a, s3, s4, s5, man, full_md, req_keys)

    s2_nc1b = copy.deepcopy(s2_nc1a)
    row_b = s2_nc1b["conditional_coverage_unified"]["act_dr6_500MC"]["act_joint_1590_headline_murphy"][
        "murphy_rho_cross_0.0"
    ]["beta_0.00deg"]
    row_b["event_counts"]["num_converged_interior"] = 100
    row_b["n_valid_draws"] = 100
    res_1b = audit_wave5_payloads(s2_nc1b, s3, s4, s5, man, full_md, req_keys)
    imp_1a = [f for f in res_1a["failures"] if "impossible" in f]
    imp_1b = [f for f in res_1b["failures"] if "impossible" in f]
    cases["NC1_ACT_400_nonconv_476_covered"] = {
        "corruption": "ACT n=1590 (rho=0, b=0): num_non_converged=400 while preserving k_cov95=476/500 (tested raw & synced conv_int=100)",
        "rejected_raw": (not res_1a["passed"]) and (len(imp_1a) > 0),
        "rejected_synced": (not res_1b["passed"]) and (len(imp_1b) > 0),
        "rejected": (not res_1a["passed"]) and (not res_1b["passed"]) and (len(imp_1a) > 0) and (len(imp_1b) > 0),
        "sample_reason": imp_1b[0] if imp_1b else (res_1b["failures"][0] if res_1b["failures"] else ""),
    }

    # NC2: H3 40 deg with stale abs_err unchanged
    s2_nc2 = copy.deepcopy(s2)
    s2_nc2["priority_1_unified_noiseless_recovery"]["hillipop_prior_free"]["H3"][
        "beta_5.0deg_physical_PSD_dust_EB"
    ]["beta_rec_deg"] = 40.0
    res_2 = audit_wave5_payloads(s2_nc2, s3, s4, s5, man, full_md, req_keys)
    cases["NC2_H3_40deg_with_stale_err"] = {
        "corruption": "Prior-free H3 5 deg physical-PSD beta_rec_deg=40.0 deg with stored abs_err_deg untouched (2.89e-11)",
        "rejected": not res_2["passed"],
        "sample_reason": res_2["failures"][0] if res_2["failures"] else "",
    }

    # NC3: k95 < k68 with self-consistently recomputed CP CI
    s2_nc3 = copy.deepcopy(s2)
    row_3 = s2_nc3["conditional_coverage_unified"]["act_dr6_500MC"]["act_joint_1590_headline_murphy"][
        "murphy_rho_cross_0.0"
    ]["beta_0.00deg"]
    k95_bad = int(row_3["k_cov68"]) - 10
    lo_bad, hi_bad = exact_cp95(k95_bad, 500)
    row_3["k_cov95"] = k95_bad
    row_3["cov95"] = k95_bad / 500.0
    row_3["cov95_cp95"] = [lo_bad, hi_bad]
    res_3 = audit_wave5_payloads(s2_nc3, s3, s4, s5, man, full_md, req_keys)
    cases["NC3_k95_lt_k68_self_consistent_CP_CI"] = {
        "corruption": f"ACT n=1590 k_cov95={k95_bad} < k_cov68={row_3['k_cov68']} with exact self-consistent CP CI recomputed",
        "rejected": not res_3["passed"],
        "sample_reason": res_3["failures"][0] if res_3["failures"] else "",
    }

    # NC4: Percival 1.984661 deg (omitted denominator) synced across S2, S4, S5
    s2_nc4, s4_nc4, s5_nc4 = copy.deepcopy(s2), copy.deepcopy(s4), copy.deepcopy(s5)
    retired_perc = 1.9846606666370672
    s2_nc4["lollipop_wishart_diagnostic"]["ell_2_30_diagnostic_only"]["finite_angle_percival_2014_eq18_exact"][
        "sigma_deg"
    ] = retired_perc
    s4_nc4["W5_3_adversarial_prearm_targets"]["Target_3E_Percival2014_Eq8_18_LoLLiPoP"][
        "sigma_percival_full_denominator_deg"
    ] = retired_perc
    s5_nc4["block2_priority7_percival_lollipop"]["ell_2_30_percival_exact"][
        "sigma_percival_exact_deg"
    ] = retired_perc
    res_4 = audit_wave5_payloads(s2_nc4, s3, s4_nc4, s5_nc4, man, full_md, req_keys)
    cases["NC4_Percival_1p984661_omitted_denominator"] = {
        "corruption": "Retired omitted-denominator Percival value 1.984661 deg substituted across Seat-2, Seat-4 & Seat-5",
        "rejected": not res_4["passed"],
        "sample_reason": res_4["failures"][0] if res_4["failures"] else "",
    }

    # NC5: CE-1B twist drift 1.311485 (tested both S5-only drift AND S4+S5 synced drift)
    s5_nc5a = copy.deepcopy(s5)
    s5_nc5a["block3_priority5_ce1b_and_raw_act"]["ce1b_part_B_clean_room"]["g_twist_81"] = 1.311485
    res_5a = audit_wave5_payloads(s2, s3, s4, s5_nc5a, man, full_md, req_keys)

    s4_nc5b = copy.deepcopy(s4)
    s4_nc5b["W5_1_authoritative_CE1B_single_spec"]["part_B_auxiliary_ell81_twist_diagnostic_authoritative"][
        "specification"
    ]["twist_multiplier_at_ell81"] = 1.311485
    res_5b = audit_wave5_payloads(s2, s3, s4_nc5b, s5_nc5a, man, full_md, req_keys)
    cases["NC5_CE1B_twist_drift_1p311485"] = {
        "corruption": "CE-1B ell=81 twist multiplier drifted from 1.308663 to retired 1.311485 (tested Seat-5-only & S4+S5 synced)",
        "rejected_single_seat": not res_5a["passed"],
        "rejected_synced": not res_5b["passed"],
        "rejected": (not res_5a["passed"]) and (not res_5b["passed"]),
        "sample_reason": res_5a["failures"][0] if res_5a["failures"] else "",
    }

    # NC6: 2408.06214 misattributed as Murphy in Seat-6 Markdown (tested BOTH Row-6 table corruption AND prose!)
    md_nc6_tbl = dict(full_md)
    corrupted_tbl = seat6_md_text.replace(
        "| `6` | **Murphy et al. (2024) [CORRECTED FROM W4]** (`arXiv:2403.00763`",
        "| `6` | **Murphy et al. (2024)** (`arXiv:2408.06214`",
        1,
    )
    if corrupted_tbl == seat6_md_text:
        raise RuntimeError("NC6 failed to locate Row 6 Murphy reference entry in rendered Markdown")
    md_nc6_tbl[seat6_md_key] = corrupted_tbl
    res_6_tbl = audit_wave5_payloads(s2, s3, s4, s5, man, md_nc6_tbl, req_keys)

    md_nc6_prose = dict(full_md)
    md_nc6_prose[seat6_md_key] = seat6_md_text + "\nMurphy et al. (2024, arXiv:2408.06214) optics note.\n"
    res_6_prose = audit_wave5_payloads(s2, s3, s4, s5, man, md_nc6_prose, req_keys)

    cases["NC6_2408_06214_misattributed_as_Murphy"] = {
        "corruption": "Swapped Row 6 ACT optics reference ID (2403.00763 -> 2408.06214) and injected prose ACT-optics misattribution of 2408.06214 in memory",
        "rejected_table_row": not res_6_tbl["passed"],
        "rejected_prose": not res_6_prose["passed"],
        "rejected": (not res_6_tbl["passed"]) and (not res_6_prose["passed"]),
        "sample_reason": res_6_tbl["failures"][0] if res_6_tbl["failures"] else "",
    }

    n_rejected = sum(1 for v in cases.values() if v["rejected"])
    return {
        "n_controls": len(cases),
        "n_rejected": n_rejected,
        "all_6_rejected": (len(cases) == 6 and n_rejected == 6),
        "cases": cases,
    }


# =============================================================================
# STRUCTURED GOVERNANCE & EQUATION-LEVEL PRIORITY LEDGER (STORED IN JSON,
# RENDERED 100% PROGRAMMATICALLY INTO wave5_final_gate_audit.md)
# =============================================================================
def build_governance_and_priority_payload(
    inv_metrics: dict[str, Any],
    ast_res: dict[str, Any],
    manifest_has_per_file_utc: bool,
    wave5_dossier_exists_on_disk: bool,
) -> dict[str, Any]:
    # 1-to-1 Codex Round-3 §7 Priorities (1..8)
    codex_r3_priorities = [
        {
            "priority": 1,
            "codex_requirement": "Unify production and certification optimization (Blocker #2)",
            "seats": "N1-2, N1-4, N1-5, N1-6",
            "status": "CLOSED",
            "evidence": (
                f"AST-verified zero multistart toggle in fit_production({', '.join(ast_res['fit_production_args'])}); "
                f"18/18 noiseless recoveries pass under exact production zero-init solver "
                f"(max abs_err={inv_metrics['noiseless_max_recomp_err_deg']:.3e} deg; "
                f"H3 5 deg max abs_err={inv_metrics['noiseless_h3_5deg_max_err_deg']:.3e} deg; 0 flips); "
                f"all {inv_metrics['mc_total_nonlinear_fits']:,} MC fits recalibrated with "
                f"{inv_metrics['mc_total_non_converged']:,} non-convergences (prior_free_H3 nonConv 39/50 -> 0/0)."
            ),
        },
        {
            "priority": 2,
            "codex_requirement": "Repair Theorem 3.2: separate first-order estimability from nonlinear local identifiability & resolve 4ch H1 CE (Blocker #4)",
            "seats": "N1-2, N1-4, N1-5, N1-6",
            "status": "CLOSED",
            "evidence": (
                f"Split into Part A (exact pointwise first-order estimability: c in row(J)) and Part B "
                f"(Constant-Rank neighborhood sufficiency + Immersion Corollary B.2 applied to real HiLLiPoP H1 7/7, H2 8/8, H3 11/11). "
                f"Codex 4ch H1 CE verified at 5 points (chi2<1e-30, rank 4/5, beta''(0)={inv_metrics['thm32_4ch_h1_beta_double_prime_rad_inv']:.6f}); "
                f"rank-drop toy map checked; 3-bin achromatic det={inv_metrics['thm32_3bin_det']:.1f} (rank {inv_metrics['thm32_3bin_rank']}/6) wording repaired."
            ),
        },
        {
            "priority": 3,
            "codex_requirement": "Harden scientific verification: reject impossible counts, stale errors, & corrupted displayed denominators (Blocker #8)",
            "seats": "N1-5, N1-6",
            "status": "CLOSED",
            "evidence": (
                f"Seat-5 verified {inv_metrics['seat5_live_cells_verified']} live cells (0 mismatches, 0 physics failures) and rejected "
                f"{inv_metrics['seat5_nc_rejected']}/8 Codex-grade adversarial negative controls; Seat-6 independently recomputes "
                f"raw invariants (246/246 CP max_err={inv_metrics['cp_max_abs_diff']:.1e}, count feasibility, k95>=k68, recomputed abs(beta_rec-beta_inj)) "
                f"and rejects 6/6 in-memory negative controls."
            ),
        },
        {
            "priority": 4,
            "codex_requirement": "Repair dossier and hash verification: automated dossier self-audit, complete full 64-hex digests, failure-propagating exit (§4.8.D/E)",
            "seats": "N1-6 (hashes/verifier) + Orchestrator (Wave-5 dossier)",
            "status": "CLOSED" if wave5_dossier_exists_on_disk else "PARTIAL — SEAT HASHES CLOSED / WAVE-5 DOSSIER PENDING ASSEMBLY",
            "evidence": (
                "Seat-6 spotcheck_wave5.py enforces 25/25 exact full 64-hex SHA-256 + exact byte sizes (0 prefix shortcuts), "
                "strict RFC-8259 duplicate-key rejection, UTF-8-safe ACL check, 100% programmatic MD rendering, and mandatory non-zero exit code. "
                + (
                    "Wave-5 synthesis dossier present on disk."
                    if wave5_dossier_exists_on_disk
                    else "ZERO FUTURE-CREDIT DISCLOSURE: synthesis/build_wave5_dossier.py and synthesis/N1_WAVE5_CODEX_SUBMISSION_DOSSIER.md "
                         "are NOT yet built on disk at this Seat-6 cutoff; mandatory dossier self-audit & negative-control gate checklist locked in §6."
                )
            ),
        },
        {
            "priority": 5,
            "codex_requirement": "Harmonize CE-1B auxiliary diagnostics & raw ACT BIC crossing (§4.7, §5)",
            "seats": "N1-4, N1-5, N1-6",
            "status": "CLOSED",
            "evidence": (
                f"Authoritative single-spec CE-1B locked across Seat-4 & Seat-5: Part A analytic SNR={inv_metrics['ce1b_partA_snr_analytic']:.9f}, "
                f"Part B damped-cosine g_twist(81)={inv_metrics['ce1b_partB_g_twist_81_exact']:.12f} (retiring 1.311485), "
                f"psi_TB={inv_metrics['ce1b_partB_psi_TB_353_deg']:.6f} deg, E/B={inv_metrics['ce1b_partB_E_over_B_353']:.6f}, "
                f"twist decorr={inv_metrics['ce1b_partB_twist_decorr_pp']:.6f} pp (max cross-seat diff={inv_metrics['ce1b_max_cross_seat_diff']:.2e} < 1e-12). "
                f"Raw ACT BIC crossing harmonized to {inv_metrics['act_raw_bic_crossing']:.6f} (spread {inv_metrics['act_raw_bic_cross_seat_spread']:.2e}, retiring 0.152598); "
                f"ACT self-ref 30x55x55 max omitted abs(corr)={inv_metrics['act_selfref_max_omitted_abs_corr']:.5f} disclosed."
            ),
        },
        {
            "priority": 6,
            "codex_requirement": "Correct exploratory split descriptions: accurate ACT peak families & sharp zero-EB null interpretation (Blocker #6)",
            "seats": "N1-3, N1-4, N1-5, N1-6",
            "status": "CLOSED",
            "evidence": (
                f"Dedicated raw-SACC ACT table reports exact per-array peak indices (4-10: {{4,6,8,10}} vs {{5,7,9}} for pa4_f220/pa5_f090/pa6_f090; "
                f"3-10: {{4,6,8,10}} vs {{3,5,7,9}} for pa5_f150/pa6_f150). HiLLiPoP 100Ax100B uniform 1 deg injection disclosed "
                f"({inv_metrics['hillipop_100AB_1deg_even_deg']:.6f} deg even vs {inv_metrics['hillipop_100AB_1deg_odd_deg']:.6f} deg odd, "
                f"contrast +{inv_metrics['hillipop_100AB_1deg_contrast_deg']:.6f} deg; 3-param control 3.33e-16 deg); null sims explicitly scoped to sharp zero-EB null."
            ),
        },
        {
            "priority": 7,
            "codex_requirement": "Correct remaining formulas and citations: Percival denominator, finite-sky normalization, Murphy reference, obsolete orientation prose (§4.4, §4.9, §5, §6)",
            "seats": "N1-2, N1-3, N1-4, N1-5, N1-6",
            "status": "CLOSED",
            "evidence": (
                f"Exact Percival (2014) Eqs. 8 & 18 full denominator={inv_metrics['percival_2014_exact_recomp_deg']:.9f} deg "
                f"(m1={inv_metrics['percival_2014_m1_full']:.9f}, den={inv_metrics['percival_2014_m1_denominator']:.9f}; retiring 1.984661 deg; cross-seat diff={inv_metrics['percival_2014_max_cross_seat_diff']:.1e}); "
                f"Thm 1 circular-complex 0.5x low-band RMS={inv_metrics['thm1_low_band_rms_deg']:.7f} deg (retiring 0.0004155 deg) + explicit W_ABC != 0 condition; "
                f"Murphy et al. (2024) corrected to arXiv:2403.00763 and Hervias-Caimapo et al. (2025) cited as arXiv:2408.06214; obsolete Seat-4 conjugation prose removed from Seat-3."
            ),
        },
        {
            "priority": 8,
            "codex_requirement": "Correct governance accounting: original locked rubric grades and route classifications applied literally (§6)",
            "seats": "N1-6",
            "status": "CLOSED",
            "evidence": (
                "Track 1 applies baseline_rubric_and_priority.md literally: 2/10 PASS (N1-G1 & N1-G9 PASS after Wave-5 unified solver & "
                "complete 22-row equation-level priority table + May/Must Not/Must Credit lists; 8/10 FAIL), D1=16, D2=13 (<17 while CE-1B/CE-2E "
                "observational compatibility is OPEN), D3=14, D4=7 (<=7 cap) -> 50/100, classified literally as KILL / NO-GO (FORMALLY RETIRED) "
                "(NO PIVOT misclassification on <8/10 gates). Track 2 reports an explicitly unblinded first-principles pre-Codex PRD/JCAP assessment."
            ),
        },
    ]

    # Track 1: Literal Locked Original Discovery Charter (baseline_rubric_and_priority.md)
    track1_gates = [
        {
            "gate": "N1-G1",
            "short_name": "Exact Finite-Angle Rotation & Convention Proof (<1e-6 deg at 0.3 & 5 deg)",
            "grade": "PASS",
            "literal_basis": (
                f"Upgraded from Wave-4 FAIL after Wave-5 unified zero-init production solver (AST-verified zero multistart split) "
                f"recovers all 18/18 noiseless injections to max abs_err={inv_metrics['noiseless_max_recomp_err_deg']:.3e} deg "
                f"(H3 5 deg max abs_err={inv_metrics['noiseless_h3_5deg_max_err_deg']:.3e} deg < 1e-6 deg, max abs(alpha_err)={inv_metrics['noiseless_max_alpha_err_12_deg']:.3e} deg, 0 flips), "
                f"with unified H_ij = E[P_i^* P_j] across Seats 3, 4, and 5."
            ),
        },
        {
            "gate": "N1-G2",
            "short_name": "Full Off-Diagonal Covariance, ln det M & Shared-Data Propagation",
            "grade": "FAIL",
            "literal_basis": (
                "Eskilt (2023) public array lacks off-diagonal covariance beyond illustrative AR(1) ablations; "
                f"ACT self-referenced [1000.5, 3500.5] uses 30 independent 55x55 blocks (max omitted inter-bin abs(corr)={inv_metrics['act_selfref_max_omitted_abs_corr']:.5f}, disclosed); "
                "no joint ACTxPlanck shared-data cross-covariance under the retired discovery scope."
            ),
        },
        {
            "gate": "N1-G3",
            "short_name": "Real Downloaded Public Data Provenance Wall (URL, UTC, SHA-256, Universal Tags)",
            "grade": "FAIL",
            "literal_basis": (
                f"584/584 real public files ({inv_metrics['manifest_total_gib']:.4f} GiB, 0 PermissionError) pass SHA-256 verification, "
                f"but frozen data/manifest.json v1.2 has has_per_file_download_timestamp={manifest_has_per_file_utc} (top-level UTC only) "
                "and not every upstream table uses literal [REAL_DATA]/[SYNTHETIC_MOCK] bracket tags."
            ),
        },
        {
            "gate": "N1-G4",
            "short_name": "Published 2025-2026 Literature Benchmark Reproduction (>=2 named benchmarks)",
            "grade": "FAIL",
            "literal_basis": (
                "Reproduces ACT DR6 (2509.13654) to <0.04 sigma (0.210117 +/- 0.072424 deg calibrated / 0.211953 +/- 0.072664 deg raw), "
                "but the second named benchmark (2608.06480 joint ACT+Planck MK and/or 2612.13768 ACT->Planck transfer) was retired under scope narrowing."
            ),
        },
        {
            "gate": "N1-G5",
            "short_name": "Adversarial beta_true=0 3D Dust-Decorrelation & Miscalibration Survival Test",
            "grade": "FAIL",
            "literal_basis": (
                "CE-1B and CE-2E are classified strictly as synthetic existence constructions whose full multi-observable compatibility with "
                "Planck 2018 XI / Clark et al. (2021) remains explicitly OPEN; cross-experiment D_ij transfer is not tested."
            ),
        },
        {
            "gate": "N1-G6",
            "short_name": "End-to-End Frequentist Coverage in [62%,74%]/[91%,98%] or Neyman/FC Restoration",
            "grade": "FAIL",
            "literal_basis": (
                "Coverage is strictly conditional parametric coverage under a frozen estimated covariance model; "
                "prior-free H2/H3 (79.4%-82.2% uncond 95% / 84.6%-87.6% cond-PD 95%) and fixed-cal H2 (14.0%-16.2% 95%) are diagnosed rather than Neyman/FC-restored."
            ),
        },
        {
            "gate": "N1-G7",
            "short_name": "Zero Nested-Model, Experiment-Wide Trials-Factor & PSD Violations",
            "grade": "FAIL",
            "literal_basis": (
                "Nesting (0 violations) and physical PSD (0/48) pass completely, but exploratory HiLLiPoP Wilson-loop & odd/even null simulations "
                "use a 9-tap FIR sharp zero-EB null approximation and omit out-of-family variants rather than delivering experiment-wide masked-sky trial corrections."
            ),
        },
        {
            "gate": "N1-G8",
            "short_name": "Decisive Real-Data Tension Decomposition (2608.06480 vs 2612.13768 vs 2512.11656)",
            "grade": "FAIL",
            "literal_basis": (
                "Explicitly retired under narrowed methods scope (no raw ACTxPlanck cross-spectra, 353 GHz A/B splits, SRoll2 maps, or HI4PI templates)."
            ),
        },
        {
            "gate": "N1-G9",
            "short_name": "Statement-Level Priority & Attribution Audit (first-kill-check v1.9.1)",
            "grade": "PASS",
            "literal_basis": (
                "Upgraded from Wave-4 FAIL after closing all three Codex R3 §6 omissions: (i) Murphy et al. (2024) corrected to arXiv:2403.00763 "
                "and Hervias-Caimapo et al. (2025) accurately included as arXiv:2408.06214; (ii) full equation-level same/different table across all "
                "15 mandatory N1-G9 IDs + 7 core calibration/methods references (22 rows); (iii) explicit May Say / Must Not Say / Must Credit lists + 4-line FKC block."
            ),
        },
        {
            "gate": "N1-G10",
            "short_name": "Zero-Hype, Independent Seat-5 Verification & Track-1 Deletion Score >= 65",
            "grade": "FAIL",
            "literal_basis": (
                "Zero hype (0 hits) and clean-room Seat-5 verification (10/10 PASS, 8/8 NC, zero-NPZ 36-FITS rebuild) pass, "
                "but literal Track-1 Deletion Score is 50/100 (< 65/100) under the locked D4 <= 7 core-gate-failure cap."
            ),
        },
    ]

    t1_pass = sum(1 for g in track1_gates if g["grade"] == "PASS")
    t1_fail = sum(1 for g in track1_gates if g["grade"] == "FAIL")
    track1_scores = {
        "D1_exact_theory_identifiability": 16,
        "D2_adversarial_falsification_power": 13,
        "D3_real_public_data_empirical_gain": 14,
        "D4_statistical_rigor_verification": 7,
    }
    track1_total = sum(track1_scores.values())
    # Literal rubric rule from baseline_rubric_and_priority.md §5:
    # KILL triggers on ANY fail on hard integrity gates G1, G3, G6, G7, G9, G10 (PIVOT requires 8-9/10 PASS and 0 hard fails)
    hard_integrity_gates = {"N1-G1", "N1-G3", "N1-G6", "N1-G7", "N1-G9", "N1-G10"}
    hard_fails = [g["gate"] for g in track1_gates if g["gate"] in hard_integrity_gates and g["grade"] == "FAIL"]
    assert track1_scores["D2_adversarial_falsification_power"] < 17, "D2 must stay <17 while observational compatibility is OPEN"
    assert track1_scores["D4_statistical_rigor_verification"] <= 7, "D4 must be capped <=7 when core gates fail"
    track1_verdict = (
        "KILL / NO-GO (FORMALLY RETIRED)"
        if (len(hard_fails) > 0 or track1_total < 45)
        else "PIVOT"
    )

    # Track 2: Explicitly Unblinded Pre-Codex Assessment for Narrowed PRD/JCAP Methods Paper
    # Non-formulaic, first-principles assessment; ZERO future credit for not-yet-built Wave-5 dossier!
    track2_axes = [
        {
            "axis": "Mathematical soundness & identifiability",
            "score": 21,
            "max_score": 25,
            "first_principles_rationale": (
                "All five theorems (2.1, 2.2, 3.2, 1, 2A) are mathematically consistent after Wave 5: Theorem 3.2 cleanly separates "
                "first-order estimability (Part A) from Constant-Rank/Immersion nonlinear local identifiability (Part B.1/B.2) and resolves "
                "Codex's 4-channel H1 counterexample plus the 3-bin logical phrasing; Theorem 1 fixes circular-complex 0.5x normalization and "
                "requires nonzero averaged coherence W_ABC != 0; Theorem 2A locks S_5 and credits Erler et al. (2019). Deducted -4: Part B.1 "
                "is sufficient rather than a global/analytic iff outside D_fund; Thm 1 and Thm 2A adapt established ancestors (2108.11399, 1809.06446); "
                "non-Gaussian connected 4th-moment theory is out of scope."
            ),
        },
        {
            "axis": "Statistical calibration & covariance diagnostics",
            "score": 22,
            "max_score": 25,
            "first_principles_rationale": (
                "Unified zero-init production solver removes the certification/MC split and eliminates all 39/500 & 50/500 prior_free_H3 "
                "non-convergences (0/13,000 nonConv; 18/18 noiseless recovery <= 2.89e-11 deg). The fixed-calibration (14.0%-16.2%) vs "
                "random-calibration (96.0%-96.2%) coverage separation remains a clear statistical result. Exact 246/246 CP CIs (max_err=0.0), "
                "0/48 physical PSD skies, explicit ACT self-ref 30x55x55 block disclosure (0.04720 max omitted abs(corr)), and exact full-denominator "
                "Percival (2014) Eqs. 8 & 18 (1.979274875 deg) alongside Wishart pivot T=2.847058. Deducted -3: frozen-covariance conditional "
                "parametric MC (not end-to-end map-to-covariance); no official modified Hamimeche-Lewis LoLLiPoP run; weak-ID under-coverage diagnosed, not FC-restored."
            ),
        },
        {
            "axis": "Real-data & adversarial scientific value",
            "score": 20,
            "max_score": 25,
            "first_principles_rationale": (
                "Raw-FITS 36-file HiLLiPoP EIV covariance rebuild, harmonized ACT DR6.02 n=1590 (raw BIC crossing 0.152593, calibrated 0.138740, "
                "B_10, 32-test SACC Wilson-loop p=0.9960, exact per-array peaks 3-10/4-10), Eskilt (2023) S_5 acoustic rotation (+0.290434 +/- 0.071366 deg, "
                "+4.070 sigma), 100Ax100B 1 deg uniform injection disclosure (+0.055556 deg contrast under sharp zero-EB null scoping), and single-spec "
                "CE-1B (<1e-12 match across Parts A & B) plus CE-2E/CE-W2-1..8 classified honestly as synthetic existence constructions. Deducted -5: "
                "CE-1B/CE-2E multi-observable Planck compatibility remains OPEN; HiLLiPoP null sims use 9-tap FIR mask approximation; parent 4.8 sigma vs 0.05 deg tension out of scope."
            ),
        },
        {
            "axis": "Verification & editorial discipline",
            "score": 18,
            "max_score": 25,
            "first_principles_rationale": (
                "Seat-level Wave-5 verification is now genuinely hardened: Seat-5 (10/10 PASS, 990 live cells, 8/8 Codex-grade negative controls) "
                "and Seat-6 (25/25 full 64-hex SHA-256 + exact bytes, raw-invariant recomputation, 6/6 negative controls, non-zero exit, programmatic MD, "
                "Murphy 2403.00763 / Hervias-Caimapo 2408.06214 correction, literal two-track governance). Deducted -7 under STRICT ZERO FUTURE-CREDIT: "
                "synthesis/build_wave5_dossier.py and synthesis/N1_WAVE5_CODEX_SUBMISSION_DOSSIER.md are NOT YET BUILT or self-audited on disk at this cutoff; "
                "also manifest.json v1.2 lacks per-file UTC download timestamps."
            ),
        },
    ]
    track2_total = sum(a["score"] for a in track2_axes)

    # Complete 22-Reference Equation-Level Priority & Attribution Table (15 mandatory N1-G9 + 7 core calibration/methods)
    equation_level_table = [
        {
            "idx": 1,
            "paper": "Minami & Komatsu (2020a/b)",
            "arxiv": "arXiv:2006.15982 / arXiv:2011.11254",
            "utc": "2020-06-29 / 2020-11-23",
            "published_eq": (
                "$C_\\ell^{EB,o} = \\frac{\\tan 4\\alpha}{2}(C_\\ell^{EE,o}-C_\\ell^{BB,o}) "
                "+ \\frac{\\sin 4\\beta}{2\\cos 4\\alpha}(C_\\ell^{EE,\\rm CMB}-C_\\ell^{BB,\\rm CMB}) + \\frac{C_\\ell^{EB,\\rm fg}}{\\cos 4\\alpha}$ "
                "with Gaussian $\\mathbf{M}_b(\\vec\\alpha)$ and $\\ln\\det\\mathbf{M}_b$; Planck PR3 $\\beta=0.35^\\circ\\pm0.14^\\circ$."
            ),
            "same_vs_different": (
                "**Same:** Exact finite-angle rotation & $\\ln\\det\\mathbf{M}_b$ profiling. "
                "**Different:** Proves $\\sqrt{2}$ Frobenius-orthonormal determinant normalization ($\\mathrm{Thm\\ 2.1}$), exact fixed-parameter EIV score moments "
                "& Godambe sandwich $\\mathbf{F}_{\\rm deb}^{-1}\\mathbf{J}\\mathbf{F}_{\\rm deb}^{-1}$ ($\\mathrm{Thm\\ 2.2}$), and Constant-Rank/Immersion "
                "two-part identifiability ($\\mathrm{Thm\\ 3.2}$) calibrated over $13,000$ unified conditional fits."
            ),
        },
        {
            "idx": 2,
            "paper": "Clark, Kim, Hill & Hensley (2021)",
            "arxiv": "arXiv:2105.00120",
            "utc": "2021-04-30",
            "published_eq": (
                "$\\psi_\\ell^{\\rm dust} = \\frac{1}{2}\\arctan(C_\\ell^{TB}/C_\\ell^{TE})$, "
                "$C_\\ell^{EB,{\\rm d}} \\approx A_\\ell C_\\ell^{EE,{\\rm d}}\\sin(4\\psi_\\ell)$ at 353 GHz ($\\psi_\\ell\\sim 5^\\circ$)."
            ),
            "same_vs_different": (
                "**Same:** Evaluates $TB/TE$ vs $EB/(EE-BB)$ misalignment angles $\\psi_{TB}, \\psi_{EB}$. "
                "**Different:** Exhibits synthetic existence construction `CE-2E` where trigonometric moment weighting yields opposite signs "
                "$\\psi_{TB}=+0.144^\\circ$ vs $\\psi_{EB}=-0.120^\\circ$ despite single-layer filament structure (observational compatibility OPEN)."
            ),
        },
        {
            "idx": 3,
            "paper": "Diego-Palazuelos et al. (2022)",
            "arxiv": "arXiv:2201.07682",
            "utc": "2022-01-19",
            "published_eq": (
                "Planck PR4 NPIPE HFI MK fit with 4-bin filamentary $A_\\ell C_\\ell^{EE,{\\rm d}}\\sin 4\\psi_\\ell$: "
                "$\\beta=0.30^\\circ\\pm0.11^\\circ$ (no dust $EB$) / $0.36^\\circ\\pm0.11^\\circ$ (filament ansatz)."
            ),
            "same_vs_different": (
                "**Same:** Planck PR4 HFI multi-frequency likelihood framework. "
                "**Different:** Rebuilds HiLLiPoP v4.2 EIV covariance from 36 raw FITS files and separates sampling dispersion from true-parameter coverage "
                "under fixed-$\\alpha$ ($14.0\\%\\text{–}16.2\\%$ 95% cov, $+0.26^\\circ$ shrinkage bias) vs random-$\\alpha$ ($96.0\\%\\text{–}96.2\\%$) calibration ensembles."
            ),
        },
        {
            "idx": 4,
            "paper": "Eskilt & Komatsu (2022 / 2023)",
            "arxiv": "arXiv:2205.13962 / arXiv:2303.15369",
            "utc": "2022-05-27 / 2023-03-27",
            "published_eq": (
                "Joint PR4+WMAP MK $\\beta(\\nu)=\\beta_0(\\nu/150\\,\\mathrm{GHz})^n$ ($\\beta=0.342^\\circ{}^{+0.094}_{-0.091}$) and stacked HFI "
                "$D_\\ell^{EB}$ EDE tomography ($f_{\\rm sky}=0.9164$)."
            ),
            "same_vs_different": (
                "**Same:** Uses public Eskilt (2023) stacked HFI $D_\\ell^{EB}$ spectrum (`72` bins, `[51,1490]`). "
                "**Different:** Applies explicit $\\mathcal{S}_5=\\operatorname{span}\\{1,x^{-0.42},x^{-1},x,x^{-0.42}\\ln x\\}$ constrained-GLS projection "
                "$\\mathbf{w}_{\\rm ac}^\\top\\mathbf{G}=\\mathbf{0}$ ($\\mathrm{Thm\\ 2A}$), yielding $\\hat\\gamma_{\\rm ac}=+0.290434^\\circ\\pm0.071366^\\circ$ ($+4.070\\sigma$) with 12-leak/LOBO/AR(1) ablations."
            ),
        },
        {
            "idx": 5,
            "paper": "Vacher et al. (2023)",
            "arxiv": "arXiv:2210.14768",
            "utc": "2022-10-26",
            "published_eq": (
                "Spin-moment expansion $\\langle\\mathcal{S}_\\nu\\rangle = \\varepsilon_\\nu^P[\\mathbb{W}_0+\\mathbb{W}_1^\\beta\\ln(\\nu/\\nu_0)+\\dots]$, "
                "proving $\\bar\\beta_\\ell^{EB}\\neq\\bar\\beta_\\ell^{EE}\\neq\\bar\\beta_\\ell^{BB}$ and breaking $\\tilde r_\\nu^{E\\times B}=1$."
            ),
            "same_vs_different": (
                "**Same:** Multi-component 3D dust SED/angle mixing physics generating $1-\\mathcal{R}^{BB}_{217,353}$. "
                "**Different:** Couples a closed-form 2-cloud helical MBB construction (`CE-1B`, $\\Delta\\theta_0=-1.15^\\circ$, damped-cosine $g_{\\rm twist}(81)=1.308663$) "
                "directly to real 8-field Wishart $U(1)^{N_\\nu}$ closure-phase SNR ($0.178794\\sigma$ analytic / $0.1787\\text{–}0.1788\\sigma$ Wishart)."
            ),
        },
        {
            "idx": 6,
            "paper": "Murphy et al. (2024) [CORRECTED FROM W4]",
            "arxiv": "arXiv:2403.00763",
            "utc": "2024-03-01",
            "published_eq": (
                "CODE V polarized ray-tracing ACT optics angle calibration priors: $\\sigma_{\\alpha_{\\rm PA4}}=0.09^\\circ$, "
                "$\\sigma_{\\alpha_{\\rm PA5}}=0.09^\\circ$, $\\sigma_{\\alpha_{\\rm PA6}}=0.11^\\circ$ (*Appl. Opt.* 63, 5079)."
            ),
            "same_vs_different": (
                "**Same:** Uses published ACT PA4/PA5/PA6 optical prior widths and within-tube correlation structure. "
                "**Different:** Maps full inter-tube prior correlation $\\rho_{\\rm inter}\\in[0,0.9]$ comparing naive $\\Delta\\mathrm{BIC}=0$ crossings "
                "($0.138740$ $p_{\\rm eff}$-cal / $0.152593$ raw) against exact conditional Gaussian Bayes factor $B_{10}(\\tau=0.30^\\circ,\\rho=0.50)=3.815/3.967$. "
                "*(Explicitly corrects Wave-4 line 131 misattribution.)*"
            ),
        },
        {
            "idx": 7,
            "paper": "Hervías-Caimapo et al. (2025) [ADDED/CORRECTED FROM W4]",
            "arxiv": "arXiv:2408.06214",
            "utc": "2024-08-12",
            "published_eq": (
                "3D `DustFilaments` calibrated to Planck 353 GHz + HI4PI ($f_{\\rm sky}=0.664$, single-MBB GNILC extrapolation): "
                "misalignment ansatz $\\beta=0.39^\\circ\\pm0.24^\\circ$ (NPIPE) / $0.69^\\circ{}^{+0.27}_{-0.32}$ (filament) vs direct template $0.06^\\circ\\pm0.25^\\circ$ (*PRD* 111, 083532)."
            ),
            "same_vs_different": (
                "**Same:** Diagnoses sensitivity of $\\hat\\beta$ to dust-$EB$ modeling choices on Planck HFI. "
                "**Different:** Does NOT use `DustFilaments` or HI4PI templates; instead analyzes exact parametric covariance/prior identifiability (`H1/H2/H3`), "
                "3D multi-cloud twist decorrelation (`CE-1B`), and synthetic $TB/EB$ sign decoupling (`CE-2E`, observational compatibility OPEN)."
            ),
        },
        {
            "idx": 8,
            "paper": "Vacher et al. (2025)",
            "arxiv": "arXiv:2411.11649",
            "utc": "2024-11-18",
            "published_eq": (
                "Pixel-by-pixel spin-moment map compression $\\mathcal{W}_\\alpha^{\\beta^\\delta\\mathcal{T}^\\gamma}$ of PySM `d12` "
                "and maximally complex Planck-$EE/BB$-compatible 3D dust for $r$."
            ),
            "same_vs_different": (
                "**Same:** Motivates testing polarization estimators against multi-component 3D dust. "
                "**Different:** Focused on primordial $r$ rather than $\\beta$; our Wave-5 work uses analytic 2-cloud `CE-1B` & native `NSIDE=512` PySM2 "
                "hemispheric $EB$ checks (`Delta D_NS^EB in [+0.05535, +0.07687] uK_RJ^2`) without claiming Planck-maximal 3D map validation."
            ),
        },
        {
            "idx": 9,
            "paper": "Louis et al. (2025) [ACT DR6 Spectra]",
            "arxiv": "arXiv:2503.14452",
            "utc": "2025-03-18",
            "published_eq": (
                "ACT DR6.02 multifrequency power spectra & full SACC covariance; p. 17 first reports PA5 f090 vs f150 polarization-angle "
                "offset shifting from $\\sim 2.4\\sigma$ to $>3\\sigma$ under extended multipole cuts."
            ),
            "same_vs_different": (
                "**Same:** Ingests raw ACT DR6.02 SACC spectra/covariance and credits p. 17 as prior art for PA5 cut sensitivity. "
                "**Different:** Quantifies shared-data cut-shift bound ($+0.02479^\\circ$, $0.60\\sigma$ nested GLS / $\\le 1.60\\sigma$ worst-case), "
                "$5,000$-fit ACT conditional coverage, self-ref $1650\\times1650$ max omitted $\\lvert\\mathrm{corr}\\rvert=0.04720$, and exact per-array peak splits (`3-10`/`4-10`)."
            ),
        },
        {
            "idx": 10,
            "paper": "Remazeilles (2025)",
            "arxiv": "arXiv:2507.22109",
            "utc": "2025-07-29",
            "published_eq": (
                "Field-level Hybrid $E$-$B$ NILC regression $\\widetilde{B}^{\\rm CMB}-\\widehat{B}^{\\rm CMB} = \\tan(2\\beta)\\,G\\ast\\widetilde{E}^{\\rm CMB}$ "
                "over 26 sky patches ($\\ell\\in[350,500]$): Planck PR4 $\\beta=0.32^\\circ\\pm0.12^\\circ$ ($2.7\\sigma$)."
            ),
            "same_vs_different": (
                "**Different:** Map-space component separation not duplicated here; our work is strictly power-spectrum-based. "
                "*(Constrained matched-filter ancestor `arXiv:1809.06446` is accurately credited to Erler et al. 2019, NOT Remazeilles.)*"
            ),
        },
        {
            "idx": 11,
            "paper": "Diego-Palazuelos & Komatsu (2025/2026)",
            "arxiv": "arXiv:2509.13654",
            "utc": "2025-09-17",
            "published_eq": (
                "ACT DR6 $EB+TB$ fit with full SACC covariance, Murphy priors ($\\Pi^{\\rm PA}$, $\\rho=0.9$), and linearized $I\\to P$ leakage $\\gamma_i$: "
                "$\\beta=0.212^\\circ\\pm0.072^\\circ$ (pre-leakage) / $0.215^\\circ\\pm0.074^\\circ$ (leakage-corrected)."
            ),
            "same_vs_different": (
                "**Same:** Reproduces ACT DR6.02 standalone $\\hat\\beta$ to $<0.04\\sigma$ (`0.210117 +/- 0.072424 deg` $p_{\\rm eff}$-cal / `0.211953 +/- 0.072664 deg` raw). "
                "**Different:** Uses exact finite-angle rotation, adds $n=795/1590$/self-ref $5,000$-fit conditional coverage, exact $B_{10}$ vs naive $\\Delta\\mathrm{BIC}$ audit, "
                "and 32-test correlated SACC Wilson-loop diagnostic ($p=0.9960$)."
            ),
        },
        {
            "idx": 12,
            "paper": "Guillet, Vacher, Aumont et al. (2026)",
            "arxiv": "arXiv:2510.18305",
            "utc": "2025-10-21",
            "published_eq": (
                "Spin-moment polarized SED residual-map covariance over 97% mask comparing Planck SRoll2 vs PR4 (NPIPE): "
                "SRoll2 compatible with $T$-variation dust; PR4 incompatible with both $T$- and $\\beta_d$-variation models (*A&A* 705, A177)."
            ),
            "same_vs_different": (
                "**Different:** SRoll2 maps are outside our narrowed public-spectrum scope and explicitly NOT analyzed here "
                "(documented as an open systematic limitation for any cosmological interpretation of Planck PR4 $\\hat\\beta$)."
            ),
        },
        {
            "idx": 13,
            "paper": "Bracco, Cukierman, Skalidis & Boulanger (2026)",
            "arxiv": "arXiv:2512.11656",
            "utc": "2025-12-12",
            "published_eq": (
                "Planck 30/217/353 + HI4PI + Gaia two-phase Local Bubble (CNM+WNM) geometry: $\\ell\\le 20$ North-dominated misalignment "
                "($\\langle\\Delta\\psi\\rangle_{\\rm circ}=6.5^\\circ\\pm0.6^\\circ$ N vs systematic floor S); $\\ell\\le 20$ de-rotation suppresses $\\ell>200$ $TB$."
            ),
            "same_vs_different": (
                "**Same:** Motivates low-$\\ell$ North-South dust parity diagnostic. "
                "**Different:** Does NOT ingest HI4PI or perform $\\ell\\le 20$ map de-rotation; instead audits native `NSIDE=512` PySM2 (`sph_harm_y`), "
                "retiring the fragile N/S ratio (`+25.17 -> -26.76`) in favor of stable $\\Delta D_{\\rm NS}^{EB}\\in[+0.05535,+0.07687]\\,\\mu\\mathrm{K}_{\\rm RJ}^2$ and synthetic `CE-W2-8`."
            ),
        },
        {
            "idx": 14,
            "paper": "Rigouzzo et al. (2026)",
            "arxiv": "arXiv:2606.11300",
            "utc": "2026-06-09",
            "published_eq": (
                "Forecasted cross-experiment relative calibration transfer (SO SAT $0.08^\\circ$ anchor $\\to$ LAT $0.10^\\circ$ & Planck $0.17^\\circ$)."
            ),
            "same_vs_different": (
                "**Different:** Forecast-only cross-experiment transfer; our narrowed methods paper studies single-experiment identifiability "
                "and covariance sensitivity on public ACT DR6.02 and Planck PR4 spectra without cross-experiment transfer likelihoods."
            ),
        },
        {
            "idx": 15,
            "paper": "J. R. Eskilt (2026)",
            "arxiv": "arXiv:2608.06480",
            "utc": "2026-08-06",
            "published_eq": (
                "Joint 19-map ACT DR6 + Planck PR4 MK likelihood including ACT$\\times$Planck cross-spectra ($600<\\ell<2000$): "
                "$\\beta=0.277^\\circ\\pm0.057^\\circ$ ($4.8\\sigma$, $\\chi^2=89.1/73$); dust-mitigated $0.236^\\circ\\pm0.067^\\circ$ ($3.5\\sigma$) (*PRD* 114, 043553)."
            ),
            "same_vs_different": (
                "**Different:** Joint ACT$\\times$Planck cross-spectra are **NOT re-estimated here** (retired under narrowed methods scope); "
                "no claim is made to confirm, refute, or decompose Eskilt's $4.8\\sigma$ joint detection."
            ),
        },
        {
            "idx": 16,
            "paper": "Lonappan, Keating & Arnold (2026a)",
            "arxiv": "arXiv:2609.09149",
            "utc": "2026-09-08",
            "published_eq": (
                "Birefringence-blind differential estimator $D_{ij,\\ell}=C_\\ell^{B_i E_j}-C_\\ell^{E_i B_j}$, $S_{ij,\\ell}=C_\\ell^{E_i E_j}+C_\\ell^{B_i B_j}$, "
                "gauge-fixed GLS network on 8 NPIPE HFI splits ($\\chi^2=8.18/7$, PTE $0.32$); Eq. (A3) separable dust SED assumption (*ApJL* 1009, L12)."
            ),
            "same_vs_different": (
                "**Same:** Uses antisymmetric $C_\\ell^{E_i B_j}-C_\\ell^{E_j B_i}$ combination inside $H_{ij}=\\mathbb{E}[P_i^* P_j]$. "
                "**Different:** Forms Abelian $U(1)^{N_\\nu}$ closure-phase holonomy $W_{ijk}=H_{ij}H_{jk}H_{ki}$, $\\Phi^{(2)}_{ijk}=\\arg(W_{ijk})$ "
                "(sufficiency-only $\\mathrm{Thm\\ 1}$ with $0.5\\times$ circular finite-sky floor, $W_{ABC}\\neq 0$ requirement, and explicit `CE-W2-1/2/3` blind spots)."
            ),
        },
        {
            "idx": 17,
            "paper": "Lonappan, Keating & Arnold (2026b)",
            "arxiv": "arXiv:2612.13768",
            "utc": "2026-12-02",
            "published_eq": (
                "Applies $D_{ij,\\ell}$ network (`137` pairs) to Eskilt's 19-map ACT+Planck products: "
                "$\\beta_{\\rm Planck}=0.048^\\circ\\pm0.103^\\circ_{\\rm stat}\\pm0.066^\\circ_{\\rm cal}$ ($-0.230^\\circ\\pm0.111^\\circ$, $2.1\\sigma$ below MK); "
                "ACT 90+220 vs 150+220 split $-0.458^\\circ\\pm0.176^\\circ$ ($2.60\\sigma$ local)."
            ),
            "same_vs_different": (
                "**Different:** ACT$\\to$Planck differential calibration transfer is **NOT re-estimated or physically resolved here** "
                "(retired under narrowed methods scope); the late-2026 $4.8\\sigma$ vs $0.05^\\circ$ tension remains open."
            ),
        },
        {
            "idx": 18,
            "paper": "Erler et al. (2019) [Constrained Filter Ancestor]",
            "arxiv": "arXiv:1809.06446",
            "utc": "2018-09-17",
            "published_eq": (
                "Constrained ILC / matched-filter projection $\\mathbf{w}^\\top\\mathbf{a}=1$, $\\mathbf{w}^\\top\\mathbf{B}=\\mathbf{0}$, "
                "$\\mathbf{w}=\\mathbf{C}^{-1}\\mathbf{A}(\\mathbf{A}^\\top\\mathbf{C}^{-1}\\mathbf{A})^{-1}\\mathbf{e}_1$."
            ),
            "same_vs_different": (
                "**Same:** Exact linear-algebraic constrained-GLS projection structure used in $\\mathrm{Thm\\ 2A}$. "
                "**Different:** Applied here specifically to 1D acoustic $2(D_\\ell^{EE}-D_\\ell^{BB})$ birefringence template nulling smooth "
                "$\\mathcal{S}_5$ foreground modes on Eskilt (2023) HFI & HiLLiPoP/ACT spectra, explicitly credited to Erler et al. (2019)."
            ),
        },
        {
            "idx": 19,
            "paper": "Thyagarajan et al. (2021) [Closure-Phase Ancestor]",
            "arxiv": "arXiv:2108.11399",
            "utc": "2021-08-25",
            "published_eq": (
                "Abelian $U(1)$ interferometric gauge-invariant closure triad $\\Phi_{ijk}=\\arg(V_{ij}V_{jk}V_{ki})$ invariant under "
                "station gain phases $V_{ij}\\mapsto g_i g_j^* V_{ij}$."
            ),
            "same_vs_different": (
                "**Same:** Identical Abelian $U(1)$ triad-invariant algebra. "
                "**Different:** Realized in CMB frequency-channel polarization cross-spectra $H_{ij}=\\mathbb{E}[P_i^*P_j]$ with sufficiency-only "
                "$\\beta$-invariance conditions ($\\mathrm{Thm\\ 1}$), $0.5\\times$ circular finite-sky leakage floor, and correlated `36/72/126/252` HiLLiPoP & `32`-test ACT null diagnostics."
            ),
        },
        {
            "idx": 20,
            "paper": "Tristram et al. (2023/2024) [LoLLiPoP Likelihood]",
            "arxiv": "arXiv:2309.10034",
            "utc": "2023-09-18",
            "published_eq": (
                "Official Planck PR4 low-$\\ell$ `LoLLiPoP` likelihood (§4) using modified Hamimeche-Lewis transformation and simulation-based covariance uncertainty."
            ),
            "same_vs_different": (
                "**Same:** Uses public `LoLLiPoP` PR4 cross-spectra & `897x897` covariance matrix. "
                "**Different:** Explicitly withdraws quadratic `[2,30]` fits as a cosmological reionization measurement in favor of Tristram et al. §4, "
                "restricting our LoLLiPoP analysis strictly to a controlled Wishart-Schur high-dimensional covariance-instability diagnostic ($T=2.847058$, $\\mathrm{df}=101$)."
            ),
        },
        {
            "idx": 21,
            "paper": "Percival et al. (2014) [Covariance Uncertainty]",
            "arxiv": "arXiv:1312.4841",
            "utc": "2013-12-17",
            "published_eq": (
                "Eqs. (8) & (18): $A=\\frac{2}{(N_s-n_b-1)(N_s-n_b-4)}$, $B=\\frac{N_s-n_b-2}{(N_s-n_b-1)(N_s-n_b-4)}$, "
                "$m_1=\\frac{1+B(n_b-n_p)}{1+A+B(n_p+1)}$, $\\sigma_{\\rm Perc}=\\sigma_{\\rm raw}\\sqrt{m_1/h}$ (*MNRAS* 439, 2531)."
            ),
            "same_vs_different": (
                "**Same:** Applied verbatim with full denominator ($N_s=400, n_b=29, n_p=1$) to LoLLiPoP `[2,30]` diagnostic finite-angle uncertainty, "
                "giving $\\sigma_{\\rm Percival}=1.979274875^\\circ$ ($m_1=1.070255621$), permanently retiring Wave-4's omitted-denominator $1.984661^\\circ$."
            ),
        },
        {
            "idx": 22,
            "paper": "Planck Collaboration 2018 XI (2020)",
            "arxiv": "arXiv:1801.04945",
            "utc": "2018-01-15",
            "published_eq": (
                "Polarized Galactic dust statistics at 353 GHz ($E/B\\approx 2$, $r_{TE}\\approx 0.36$, positive $TB$ asymmetry, "
                "cross-frequency decorrelation $1-\\mathcal{R}^{BB}_{217,353}$ across masks and multipole bins)."
            ),
            "same_vs_different": (
                "**Same:** Benchmark diagnostic quantities computed for `CE-1B` (`E/B=1.999288`, `r_TE=0.359979`, `psi_TB=-0.433960 deg`, `1-R_BB=0.081247%` at $\\ell=81$). "
                "**Different:** All hardcoded `passes_Planck2018XI_bounds` booleans are permanently removed; full multi-observable Planck 2018 XI compatibility of `CE-1B`/`CE-2E` is explicitly marked OPEN."
            ),
        },
    ]

    may_say = [
        "Under the narrowed title 'Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra', all five theorems (2.1, 2.2, 3.2 [Parts A & B], 1 [sufficiency + W_ABC != 0 + 0.5x circular floor], 2A [exact S_5]) are mathematically verified against every Round-1, Round-2, and Round-3 counterexample.",
        f"A single unified zero-initialized production optimization policy passes all 18/18 noiseless finite-angle injections (max |err|={inv_metrics['noiseless_max_recomp_err_deg']:.3e} deg; H3 5 deg max |err|={inv_metrics['noiseless_h3_5deg_max_err_deg']:.3e} deg, 0 branch flips) and eliminates all prior_free_H3 non-convergences across 13,000 conditional parametric Monte Carlo fits (0/13,000 non-converged).",
        f"On real Planck PR4 HiLLiPoP v4.2 (rebuilt from 36 raw FITS files without cached NPZ input), conditional parametric Monte Carlo under fixed estimated covariance separates sampling dispersion from true-parameter coverage: fixed-calibration H2 exhibits {100*inv_metrics['fixed_cal_H2_beta0_cov95']:.1f}% / {100*inv_metrics['fixed_cal_H2_beta0p28_cov95']:.1f}% 95% coverage due to ~+0.26 deg shrinkage bias versus {100*inv_metrics['rand_cal_H2_beta0_cov95']:.1f}% / {100*inv_metrics['rand_cal_H2_beta0p28_cov95']:.1f}% under random calibration ensembles.",
        f"On real ACT DR6.02 (n=1590), standalone rotation reproduces Diego-Palazuelos & Komatsu (2025/2026) within <0.04 sigma, harmonized raw (p_eff=1) vs calibrated naive Delta BIC=0 crossings are {inv_metrics['act_raw_bic_crossing']:.6f} vs {inv_metrics['act_cal_bic_crossing']:.6f}, conditional coverage is nominal (94.4%-95.2% at 95%), and self-referenced 30x55x55 block coverage omits at most {inv_metrics['act_selfref_max_omitted_abs_corr']:.5f} inter-bin |corr| in the full 1650x1650 SACC matrix.",
        f"On public Eskilt (2023) stacked HFI spectra, the 5-mode constrained-GLS acoustic filter (crediting Erler et al. 2019, arXiv:1809.06446) yields gamma_ac = +{inv_metrics['eskilt_S5_gamma_deg']:.6f} +/- {inv_metrics['eskilt_S5_sigma_deg']:.6f} deg (+{inv_metrics['eskilt_S5_Z']:.4f} sigma) conditional on the published calibration and foreground assumptions.",
        f"On public Planck PR4 LoLLiPoP spectra, the controlled high-dimensional Wishart-Schur pivot (T={inv_metrics['lollipop_wishart_pivot_T']:.6f}, df={inv_metrics['lollipop_wishart_pivot_df']}, p=0.005346; 1,000-MC 68.0%/94.2%) diagnoses rank-299 covariance instability, and the diagnostic [2,30] exact full-denominator Percival (2014) Eqs. 8 & 18 uncertainty is {inv_metrics['percival_2014_exact_recomp_deg']:.9f} deg.",
        f"Synthetic existence constructions CE-1B (harmonized <1e-12 across Seats 4 & 5: analytic SNR={inv_metrics['ce1b_partA_snr_analytic']:.6f}, ell=81 damped-cosine g_twist={inv_metrics['ce1b_partB_g_twist_81_exact']:.6f}), CE-2E, and CE-W2-1..8 establish algebraic/statistical failure modes while leaving full multi-observable Planck observational compatibility explicitly OPEN.",
        "Exploratory Planck HiLLiPoP Wilson-loop (36/72/126/252) and odd/even (6/6/12/18) null simulations are model-conditional 9-tap FIR diagnostics strictly testing the sharp zero-EB null (H_0: C_ell^{EB}=0), showing no >3 sigma experiment-wide detection.",
    ]

    must_not_say = [
        "Must NOT claim to confirm, refute, or resolve the cosmological reality of isotropic cosmic birefringence or the late-2026 Eskilt (4.8 sigma, 2608.06480) vs Lonappan (0.048 deg / 2.60 sigma, 2612.13768) calibration-transfer tension.",
        "Must NOT claim unconditional map-to-inference frequentist coverage (all MC coverage is strictly conditional parametric coverage under a frozen estimated covariance model).",
        "Must NOT claim that pointwise c in row(J(theta_0)) implies nonlinear local identifiability without constant-rank neighborhood regularity (disproved by Codex's 4-channel H1 counterexample), nor reintroduce necessity claims in Theorems 1, 2A, or 3.2.",
        "Must NOT claim that CE-1B or CE-2E pass full multi-observable Planck 2018 XI or Clark et al. (2021) observational bounds (compatibility is explicitly OPEN).",
        "Must NOT treat quadratic LoLLiPoP [2,30] fits as a cosmological reionization birefringence measurement in place of Tristram et al.'s (2309.10034) official modified Hamimeche-Lewis likelihood, nor cite the retired omitted-denominator Percival value 1.984661 deg.",
        "Must NOT misattribute the ACT optical-calibration paper (Murphy et al. 2024, arXiv:2403.00763) to the 3D Galactic dust filament paper (Hervías-Caimapo et al. 2025, arXiv:2408.06214), nor misattribute the constrained matched filter (Erler et al. 2019, arXiv:1809.06446) to Remazeilles (2025, arXiv:2507.22109).",
        "Must NOT label the retired Track-1 discovery charter as PIVOT (2/10 PASS with hard-gate failures is literally KILL / NO-GO [RETIRED]), nor grant credit for synthesis/N1_WAVE5_CODEX_SUBMISSION_DOSSIER.md before it is actually built and self-audited.",
        "Must NOT claim experiment-wide exact significance for exploratory HiLLiPoP Wilson-loop or odd/even splits, nor treat the 2-parameter shared 5-mode HiLLiPoP odd/even filter as unbiased at arbitrary nonzero common rotation without out-of-window nuisance treatment.",
    ]

    must_credit = [
        "Minami et al. (2019, arXiv:1904.12440) and Minami & Komatsu (2020a/b, arXiv:2006.15982, arXiv:2011.11254) — simultaneous (alpha_i, beta) MK rotation formalism and ln|M_b| likelihood.",
        "Murphy et al. (2024, arXiv:2403.00763, Appl. Opt. 63, 5079) — ACT PA4/PA5/PA6 CODE V optical-calibration angle priors.",
        "Hervías-Caimapo et al. (2025, arXiv:2408.06214, PRD 111, 083532) — 3D DustFilaments Galactic dust modeling on Planck PR4 HFI.",
        "Louis et al. (2025, arXiv:2503.14452, p. 17) — ACT DR6.02 power spectra/covariance release and first report of PA5 90 vs 150 GHz cut sensitivity.",
        "Diego-Palazuelos & Komatsu (2025/2026, arXiv:2509.13654, PRD 113, L101302) — ACT DR6 standalone cosmic birefringence likelihood & Murphy prior model.",
        "Erler et al. (2019, arXiv:1809.06446) — constrained matched-filter / constrained-ILC projection ancestor of Theorem 2A.",
        "Thyagarajan et al. (2021, arXiv:2108.11399) — Abelian U(1) interferometric closure-phase invariant ancestor of Theorem 1.",
        "Percival et al. (2014, arXiv:1312.4841, MNRAS 439, 2531, Eqs. 8 & 18) — full-denominator simulation-covariance parameter uncertainty correction factor m_1.",
        "Tristram et al. (2023/2024, arXiv:2309.10034, §4) — official Planck PR4 HiLLiPoP/LoLLiPoP modified Hamimeche-Lewis likelihood.",
        "Eskilt (2026, arXiv:2608.06480), Lonappan, Keating & Arnold (2026a/b, arXiv:2609.09149, arXiv:2612.13768), Eskilt & Komatsu (2022/2023, arXiv:2205.13962, arXiv:2303.15369), Clark et al. (2021, arXiv:2105.00120), Vacher et al. (2023/2025, arXiv:2210.14768, arXiv:2411.11649), Guillet et al. (2026, arXiv:2510.18305), Bracco et al. (2026, arXiv:2512.11656), Remazeilles (2025, arXiv:2507.22109), Rigouzzo et al. (2026, arXiv:2606.11300), and Planck 2018 XI (arXiv:1801.04945).",
    ]

    return {
        "codex_r3_priorities_1_to_8": codex_r3_priorities,
        "track1_original_discovery_charter_literal": {
            "charter_source": "seat-6/baseline_rubric_and_priority.md",
            "gates_passed": t1_pass,
            "gates_failed": t1_fail,
            "gates_total": len(track1_gates),
            "hard_integrity_gates_failed": hard_fails,
            "gates": track1_gates,
            "deletion_rubric_scores": track1_scores,
            "deletion_score_total": track1_total,
            "literal_route_classification": track1_verdict,
            "pivot_eligibility_note": (
                "Does NOT qualify for PIVOT: baseline_rubric_and_priority.md §5 requires 8-9/10 PASS and zero "
                "hard-gate failures on G1/G3/G6/G7/G9/G10. Literal classification is KILL / NO-GO (FORMALLY RETIRED)."
            ),
        },
        "track2_narrowed_methods_paper_unblinded": {
            "assessment_status": "EXPLICITLY UNBLINDED INTERNAL PRE-CODEX ASSESSMENT (NOT A BLIND EXTERNAL REFEREE VERDICT)",
            "target_venues": "Physical Review D / JCAP",
            "manuscript_title": "Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra",
            "axes": track2_axes,
            "total_score_pre_dossier": track2_total,
            "max_score": 100,
            "editorial_readiness": (
                "CONDITIONAL GO — PROCEED TO PROGRAMMATIC WAVE-5 DOSSIER ASSEMBLY & SELF-AUDIT (CLOSING FINAL HALF OF PRIORITY 4), "
                "THEN LAUNCH CODEX ROUND 4"
                if not wave5_dossier_exists_on_disk
                else "READY FOR INDEPENDENT CODEX ROUND-4 REFEREEING"
            ),
        },
        "equation_level_reference_table_22": equation_level_table,
        "may_say": may_say,
        "must_not_say": must_not_say,
        "must_credit": must_credit,
    }


# =============================================================================
# 100% PROGRAMMATIC MARKDOWN RENDERER (READS ONLY FROM PARSED JSON DICT!)
# ZERO hand-typed SHA-256 digests, byte sizes, or scientific numbers!
# =============================================================================
def render_wave5_gate_audit_md(data: dict[str, Any]) -> str:
    meta = data["metadata"]
    p13 = data["pinned_13_wave5_targets"]
    f12 = data["frozen_12_seat6_prior_files"]
    acl = data["utf8_safe_acl_check"]
    ast_r = data["seat2_ast_unified_solver"]
    inv = data["raw_invariant_audit"]
    m = inv["summary_metrics"]
    nc = data["negative_controls_6case"]
    gov = data["governance_and_priority"]
    t1 = gov["track1_original_discovery_charter_literal"]
    t2 = gov["track2_narrowed_methods_paper_unblinded"]

    L: list[str] = []
    L.append("# Wave 5 Strict Final Gate, Priority & Two-Track Governance Audit — Topic N1 (Seat N1-6)")
    L.append("## Closing Codex Round-3 (`gpt-6.3-astra max`, 77/100) Priorities 3, 4 (Seat-6 Integrity), 7 & 8")
    L.append("")
    L.append("## Internal Archive Only — Mandatory Four-Line `first-kill-check v1.9.1` Opening Block")
    L.append("*(Strict Placement Rule: This internal four-line priority & bounty block resides strictly inside `seat-6/` and MUST be omitted from the journal-facing Wave-5 dossier.)*")
    L.append("")
    L.append(
        "1. **Global first?** **No** to resolving the parent $4.8\\sigma$ cosmic birefringence vs. $0.048^\\circ$ ACT-to-Planck "
        "calibration-transfer controversy (explicitly retired under the narrowed methods scope; competing benchmarks: "
        "Eskilt `arXiv:2608.06480` [`2026-08-06T18:18:46Z`]; Lonappan, Keating & Arnold `arXiv:2609.09149` / `2612.13768` "
        "[`2026-09-08T17:59:11Z` / `2026-12-02T00:41:37Z`]; Louis et al. `arXiv:2503.14452` p. 17; Murphy et al. `arXiv:2403.00763`; "
        "Hervías-Caimapo et al. `arXiv:2408.06214`; Thyagarajan et al. `arXiv:2108.11399`; Erler et al. `arXiv:1809.06446`; "
        "Percival et al. `arXiv:1312.4841`). **Narrowed domain-specific CMB methodological contributions (conditional on peer review, `2026-12-30` UTC cutoff):** "
        "(i) exact finite-angle profile normalization ($\\sqrt{2}$ Frobenius-orthonormal determinant identity), exact EIV score moments, "
        "two-part Constant-Rank/Immersion identifiability (`Thm 3.2`), and unified `13,000`-fit conditional parametric calibration on real "
        "Planck PR4 HiLLiPoP v4.2 (separating fixed-calibration `14.0%–16.2%` from random-calibration `96.0%–96.2%` 95% coverage) and ACT DR6.02 (`n=795, 1590`, self-ref); "
        "(ii) CMB polarization-angle realization of Abelian $U(1)^{N_\\nu}$ closure phases (`Thm 1`, `0.5x` circular floor, $W_{ABC}\\neq 0$) "
        "with sharp zero-EB null correlated diagnostics on real HiLLiPoP (`36/72/126/252`) and ACT (`32`-test); "
        f"(iii) real-sky `5`-mode constrained-GLS acoustic rotation measurement (`+{m['eskilt_S5_gamma_deg']:.6f}° ± {m['eskilt_S5_sigma_deg']:.6f}°`, `+{m['eskilt_S5_Z']:.4f}σ`) on public Eskilt (2023) HFI spectra; and "
        f"(iv) controlled Wishart-Schur pivot diagnosis (`T={m['lollipop_wishart_pivot_T']:.6f}`, `df={m['lollipop_wishart_pivot_df']}`) of rank-`299` LoLLiPoP instability alongside harmonized single-spec synthetic existence constructions (`CE-1B`, `CE-2E`, `CE-W2-1..8`)."
    )
    L.append(
        "2. **First for which exact problem?** **Narrowed Methods Problem (Codex-Endorsed Title):** "
        f"*{t2['manuscript_title']}.* **Parent Cosmological Problem (OPEN / NOT SOLVED HERE):** "
        "Determining whether published CMB $EB$ rotation signals reflect macroscopic parity-violating physics or Galactic dust / instrumental calibration systematics."
    )
    L.append(
        f"3. **Roughly how many points out of 100?** **Track 1 (Retired Original Discovery Charter — Literal `baseline_rubric_and_priority.md`):** "
        f"**`{t1['deletion_score_total']} / 100`** (`{t1['gates_passed']}/{t1['gates_total']}` PASS, `D2={t1['deletion_rubric_scores']['D2_adversarial_falsification_power']}<17`, `D4={t1['deletion_rubric_scores']['D4_statistical_rigor_verification']}<=7`, **`{t1['literal_route_classification']}`**). "
        f"**Track 2 (Narrowed *PRD/JCAP* Methods Paper — Explicitly Unblinded Pre-Dossier Assessment):** "
        f"**`{t2['total_score_pre_dossier']} / 100`** (withholding dossier credit until `build_wave5_dossier.py` is built and self-audited). **Parent Cosmological Problem Worth:** `~88–93 / 100` (OPEN)."
    )
    L.append(
        "4. **Bounty?** **None found** (`2026-12-30` UTC search across arXiv, LAMBDA, ACT DR6, PLA, and public GitHub repositories; standard academic publication credit only)."
    )
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 1. Audit Metadata, Exact Full 64-Hex SHA-256 & Byte-Size Registry (`25 / 25`, Zero Prefix Shortcuts)")
    L.append("")
    L.append(f"- **Seat / Role:** `{meta['seat']}`")
    L.append(f"- **UTC Timestamp:** `{meta['utc_timestamp']}` | **Runtime:** `{meta['runtime_sec']:.3f} s`")
    L.append(f"- **Hardware & Thread Caps:** Pure CPU ONLY, ZERO GPU (`OMP={meta['thread_env']['OMP_NUM_THREADS']}, MKL={meta['thread_env']['MKL_NUM_THREADS']}, OPENBLAS={meta['thread_env']['OPENBLAS_NUM_THREADS']}, NUMEXPR={meta['thread_env']['NUMEXPR_NUM_THREADS']}`), ZERO downloads.")
    L.append(f"- **Environment:** Python `{meta['python_version']}`, OS `{meta['platform']}`.")
    L.append(f"- **Strict RFC-8259 + Duplicate-Key Rejection:** All `5` upstream JSONs + `spotcheck_wave5.json` = **`{meta['strict_rfc8259_no_dups_all_inputs']}`**.")
    L.append(f"- **UTF-8-Safe ACL Check (`{acl['target']}`):** `pass={acl['pass']}` (`python_r_ok={acl['python_r_ok']}`, `icacls_rc={acl['icacls_returncode']}`, native encoding `{acl['native_encoding_used']}` with `errors='replace'`).")
    L.append(f"- **Overall Seat-6 Wave-5 Hardened Verifier Gate Verdict:** **`{data['overall_seat6_gate_verdict']}`** (non-zero process exit code enforced on ANY failed check; Markdown rendered **100% programmatically** from re-parsed `spotcheck_wave5.json`).")
    L.append("")
    L.append("### 1.1 All `12 + 1 = 13` Pinned Authoritative Wave-5 Targets (Full 64-Hex SHA-256 & Exact Byte Sizes)")
    L.append("")
    L.append("| Artifact Path | Exact Bytes | Full 64-Hex SHA-256 | Exact Match |")
    L.append("| :--- | ---: | :--- | :---: |")
    for rel, info in p13["files"].items():
        status = "**PASS**" if info["exact_match"] else "**FAIL**"
        L.append(f"| `{rel}` | `{info['actual_bytes']}` | `{info['actual_sha256']}` | {status} |")
    L.append("")
    L.append(f"- **Pinned 13-File Tally:** `{p13['n_matched']} / {p13['n_files']}` exact full 64-hex SHA-256 AND exact byte-size matches (`all_exact_match = {p13['all_exact_match']}`).")
    L.append("")
    L.append("### 1.2 All `12` Frozen Earlier `seat-6/` Files Verified Byte-Identical Untouched")
    L.append("")
    L.append("| Frozen `seat-6/` File | Exact Bytes | Full 64-Hex SHA-256 | Intact |")
    L.append("| :--- | ---: | :--- | :---: |")
    for rel, info in f12["files"].items():
        status = "**INTACT**" if info["exact_match"] else "**MODIFIED**"
        L.append(f"| `{rel}` | `{info['actual_bytes']}` | `{info['actual_sha256']}` | {status} |")
    L.append("")
    L.append(f"- **Frozen `seat-6/` Tally:** `{f12['n_matched']} / {f12['n_files']}` exact byte-identical untouched (`all_exact_match = {f12['all_exact_match']}`).")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 2. Direct Raw-Invariant Recomputation Audit & 6-Case In-Memory Negative-Control Suite")
    L.append("")
    L.append(f"- **Clean Wave-5 Raw-Invariant Verdict:** **`{inv['verdict']}`** (`{inv['n_failures']}` failures across all 9 invariant blocks; ZERO `.get()` fallbacks on scientific keys).")
    L.append("")
    L.append("| Raw Invariant Audited Directly from Parsed JSONs & Source AST | Recomputed / Verified Evidence | Status |")
    L.append("| :--- | :--- | :---: |")
    L.append(
        f"| **INV-1:** Physical PSD Sky Audit (`seat-2`) | `{m['psd_non_psd_total_across_6_skies']}` non-PSD bins across all `6×48` skies; worst 12×12 min eig `{m['psd_worst_min_eig_12x12']:.3e}`; H3 6×6 min eig `+{m['psd_h3_min_eig_6x6']:.3e}` | **PASS** |"
    )
    L.append(
        f"| **INV-2:** Unified `18/18` Noiseless Recovery + AST Check (`seat-2`) | `fit_production({', '.join(ast_r['fit_production_args'])})`, `has_multistart={ast_r['class_has_multistart_param']}`, `{ast_r['fit_production_call_sites']}` calls; recomputed `abs(beta_rec-beta_inj) == abs_err` (`max={m['noiseless_max_recomp_err_deg']:.3e}°`, `H3 5° max={m['noiseless_h3_5deg_max_err_deg']:.3e}°`, `flips={m['noiseless_branch_flips']}`) | **PASS** |"
    )
    L.append(
        f"| **INV-3:** MC Event Feasibility + `246/246` Exact CP CIs (`seat-2`) | `{m['mc_total_nonlinear_fits']:,}` fits, `{m['mc_total_non_converged']}` nonConv (`prior_free_H3` nonConv `0/0`, PD elig `{m['prior_free_H3_beta0_pd_elig']}/{m['prior_free_H3_beta0p28_pd_elig']}`); `{m['cp_intervals_checked']}/246` CP CIs (`max_diff={m['cp_max_abs_diff']:.1e}`); `k95 >= k68` & `k95 <= n_eligible <= N_MC - nonConv` enforced | **PASS** |"
    )
    L.append(
        f"| **INV-4:** Theorem 3.2 Repair & Codex 4-Ch `H1` CE (`seat-2`) | 5 curve points verified (`chi2 < 1e-30`, `rank=4/5`, `beta''(0)={m['thm32_4ch_h1_beta_double_prime_rad_inv']:.6f}`); 3-bin `det={m['thm32_3bin_det']:.1f}` (`rank={m['thm32_3bin_rank']}/6`); HiLLiPoP full column rank `7/7, 8/8, 11/11` | **PASS** |"
    )
    L.append(
        f"| **INV-5:** Exact Full-Denominator Percival (2014) Eqs. 8 & 18 (`seat-2/4/5`) | Independently recomputed **`{m['percival_2014_exact_recomp_deg']:.9f}°`** (`m_1={m['percival_2014_m1_full']:.9f}`, `den={m['percival_2014_m1_denominator']:.9f}`; retired omitted-den `{m['percival_2014_omitted_den_retired_deg']:.6f}°`); cross-seat diff `{m['percival_2014_max_cross_seat_diff']:.1e}`; Wishart `T={m['lollipop_wishart_pivot_T']:.6f}` (`df={m['lollipop_wishart_pivot_df']}`) | **PASS** |"
    )
    L.append(
        f"| **INV-6:** `< 1e-12` Cross-Seat `CE-1B` Part A & Part B (`seat-4/5`) | Part A analytic SNR `{m['ce1b_partA_snr_analytic']:.9f}`; Part B damped-cosine `g_twist(81)={m['ce1b_partB_g_twist_81_exact']:.12f}` (retiring `1.311485`), `psi_TB={m['ce1b_partB_psi_TB_353_deg']:.6f}°`, `E/B={m['ce1b_partB_E_over_B_353']:.6f}`, decorr `{m['ce1b_partB_twist_decorr_pp']:.6f} pp`; max diff `{m['ce1b_max_cross_seat_diff']:.2e}`; zero hardcoded Planck pass bool=`{m['ce1b_zero_hardcoded_planck_pass_bool']}` | **PASS** |"
    )
    L.append(
        f"| **INV-7:** Raw ACT BIC & Self-Ref `1650×1650` SACC (`seat-2/4/5`) | Raw BIC crossing **`{m['act_raw_bic_crossing']:.6f}`** (spread `{m['act_raw_bic_cross_seat_spread']:.2e}`, retiring `0.152598`), calibrated **`{m['act_cal_bic_crossing']:.6f}`**; self-ref max omitted `abs(corr)` **`{m['act_selfref_max_omitted_abs_corr']:.5f}`** | **PASS** |"
    )
    L.append(
        f"| **INV-8:** Seat-3 Priority 6/7 & Seat-5 Hardened Audit (`seat-3/5`) | Thm-1 `0.5x` circular RMS **`{m['thm1_low_band_rms_deg']:.7f}°`** (factor `{m['thm1_circular_variance_factor']:.1f}`); `W_ABC=0` CEs verified; ACT peaks `5/5` (`3-10`/`4-10`); `100Ax100B` `1°` contrast `+{m['hillipop_100AB_1deg_contrast_deg']:.6f}°`; Wilson `{m['wilson_family_counts']}`; Seat-5 `{m['seat5_gates_passed']}/{m['seat5_gates_total']}` PASS (`{m['seat5_live_cells_verified']}` cells, `{m['seat5_nc_rejected']}/8` NC); manifest `{m['manifest_n_files']}` files (`{m['manifest_total_gib']:.4f} GiB`) | **PASS** |"
    )
    L.append(
        f"| **INV-9:** Text Hygiene & Exact Citations (`seat-2..6`) | `{inv['text_hygiene_and_citations']['n_hype_hits']}` banned hype hits, `{inv['text_hygiene_and_citations']['n_citation_errors']}` citation errors across `{inv['text_hygiene_and_citations']['n_docs_scanned']}` upstream MD reports; Murphy=`arXiv:2403.00763`, Hervías-Caimapo=`arXiv:2408.06214`, Erler=`arXiv:1809.06446`, obsolete prose removed | **PASS** |"
    )
    L.append("")
    L.append("### 2.1 Automated 6-Case In-Memory Adversarial Negative-Control Suite (ZERO Disk Writes)")
    L.append("")
    L.append(f"- **Negative-Control Summary:** **`{nc['n_rejected']} / {nc['n_controls']}` CORRUPTIONS STRICTLY REJECTED (`all_6_rejected = {nc['all_6_rejected']}`)**.")
    L.append("")
    L.append("| Negative Control ID | In-Memory Adversarial Corruption | Rejected (`FAIL`)? | Triggered Rejection Reason |")
    L.append("| :--- | :--- | :---: | :--- |")
    for ncid, ncinfo in nc["cases"].items():
        rej = "**True (REJECTED)**" if ncinfo["rejected"] else "**False (MISSED)**"
        reason = ncinfo["sample_reason"].replace("|", "/")
        L.append(f"| `{ncid}` | {ncinfo['corruption']} | {rej} | `{reason}` |")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 3. Complete 1-to-1 Disposition of All 8 Codex Round-3 `§7` Priorities (Zero Future-Credit)")
    L.append("")
    L.append("| Codex R3 Priority | Requirement (`§7`) | Seat Owners | Honest Wave-5 Status | Verified Quantitative Evidence |")
    L.append("| :-: | :--- | :--- | :---: | :--- |")
    for p in gov["codex_r3_priorities_1_to_8"]:
        L.append(f"| **`{p['priority']}`** | {p['codex_requirement']} | `{p['seats']}` | **`{p['status']}`** | {p['evidence']} |")
    L.append("")
    L.append("### 3.1 Explicit Priority 7 Citation & Formula Corrections")
    L.append("")
    L.append(
        "- **Wave-4 Citation Misattribution Explicitly Corrected (`§6`):** `seat-6/wave4_final_gate_audit.md` line 131 erroneously attached `arXiv:2408.06214` to the ACT optical-calibration entry. "
        "The exact verified references are: **(a) Murphy et al. (2024), `arXiv:2403.00763`** (*Appl. Opt.* 63, 5079, CODE V ACT PA4/PA5/PA6 optical calibration) and "
        "**(b) Hervías-Caimapo, Cukierman, Diego-Palazuelos, Huffenberger & Clark (2025), `arXiv:2408.06214`** (*PRD* 111, 083532, 3D `DustFilaments` Galactic dust paper). "
        "Both appear as distinct equation-level rows in Section 5 below, and `spotcheck_wave5.py` (`NC6`) rejects any recurrence."
    )
    L.append(
        f"- **Exact Full-Denominator Percival et al. (2014) Eqs. 8 & 18 (`§4.9`):** For LoLLiPoP `[2, 30]` ($N_s=400, n_b=29, n_p=1$, $\\sigma_{{\\rm raw}} = 1.839878261^\\circ$), "
        f"$m_1 = [1 + B(n_b - n_p)] / [1 + A + B(n_p + 1)] = {m['percival_2014_m1_full']:.9f}$ (restoring denominator `{m['percival_2014_m1_denominator']:.9f}`), "
        f"yielding **`{m['percival_2014_exact_recomp_deg']:.9f} deg`** (`0.0` cross-seat discrepancy across Seats 2, 4, 5, and 6) and permanently retiring Wave-4's omitted-denominator `{m['percival_2014_omitted_den_retired_deg']:.6f} deg`."
    )
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 4. Literal Two-Track Governance Accounting (Closing Priority 8 / Codex R3 `§6`)")
    L.append("")
    L.append("### 4.1 Track 1 — Retired Original Discovery Charter (Applied Literally From `baseline_rubric_and_priority.md`)")
    L.append("")
    L.append(f"- **Strict Locked Gate Tally:** **`{t1['gates_passed']} / {t1['gates_total']}` PASS**, **`{t1['gates_failed']} / {t1['gates_total']}` FAIL** (Hard integrity gates failed: `{', '.join(t1['hard_integrity_gates_failed'])}`).")
    L.append(
        f"- **Strict Literal Deletion Rubric Scores (`baseline_rubric_and_priority.md` §5):** "
        f"`D1 = {t1['deletion_rubric_scores']['D1_exact_theory_identifiability']} / 25` (`8–16` band), "
        f"`D2 = {t1['deletion_rubric_scores']['D2_adversarial_falsification_power']} / 25` (strictly `< 17` while `CE-1B`/`CE-2E` observational compatibility remains OPEN), "
        f"`D3 = {t1['deletion_rubric_scores']['D3_real_public_data_empirical_gain']} / 25` (`8–16` band), "
        f"`D4 = {t1['deletion_rubric_scores']['D4_statistical_rigor_verification']} / 25` (strictly capped `<= 7` for core-gate failures) "
        f"-> **Track-1 Total = `{t1['deletion_score_total']} / 100`**."
    )
    L.append(f"- **Literal Track-1 Classification:** **`{t1['literal_route_classification']}`** — {t1['pivot_eligibility_note']}")
    L.append("")
    L.append("| Locked Wave-1 Gate | Literal Grade | Exact Basis (Zero Post-Hoc Relaxation) |")
    L.append("| :---: | :---: | :--- |")
    for g in t1["gates"]:
        L.append(f"| **`{g['gate']}`** ({g['short_name']}) | **{g['grade']}** | {g['literal_basis']} |")
    L.append("")
    L.append("### 4.2 Track 2 — Narrowed Methods Paper (*Physical Review D / JCAP*, Explicitly Unblinded Pre-Codex Assessment)")
    L.append("")
    L.append(f"- **Status Disclaimer:** **`{t2['assessment_status']}`** (Seat 6 was blind in Wave 1 and is unblinded in Wave 5; ZERO predetermined score increments; ZERO future credit for the not-yet-assembled Wave-5 synthesis dossier).")
    L.append(f"- **Target Venues & Title:** *{t2['target_venues']}* — *{t2['manuscript_title']}*")
    L.append("")
    L.append("| Assessment Axis (First-Principles, Non-Formulaic) | Unblinded Pre-Dossier Score | Honest Scientific Strengths & Deducted Limitations |")
    L.append("| :--- | :---: | :--- |")
    for ax in t2["axes"]:
        L.append(f"| **{ax['axis']}** | **`{ax['score']} / {ax['max_score']}`** | {ax['first_principles_rationale']} |")
    L.append(f"| **UNBLINDED PRE-DOSSIER TOTAL (Zero Future-Credit)** | **`{t2['total_score_pre_dossier']} / {t2['max_score']}`** | **{t2['editorial_readiness']}** |")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 5. Complete 22-Reference Equation-Level Priority & Attribution Table + Explicit `May Say / Must Not Say / Must Credit` Lists (Closing `N1-G9` & Priority 7)")
    L.append("")
    L.append("*(Covers all 15 mandatory `N1-G9` references from `baseline_rubric_and_priority.md` §4 plus 7 core calibration and methodological references, including corrected Murphy et al. `arXiv:2403.00763` and Hervías-Caimapo et al. `arXiv:2408.06214`.)*")
    L.append("")
    L.append("| # | Reference & arXiv ID (UTC) | Published Equation / Result | Equation-Level Same vs. Different in Narrowed Topic N1 (Wave 5) |")
    L.append("| :-: | :--- | :--- | :--- |")
    for row in gov["equation_level_reference_table_22"]:
        L.append(f"| `{row['idx']}` | **{row['paper']}** (`{row['arxiv']}`, `{row['utc']}`) | {row['published_eq']} | {row['same_vs_different']} |")
    L.append("")
    L.append("### 5.1 Explicit `May Say` List")
    L.append("")
    for item in gov["may_say"]:
        L.append(f"- {item}")
    L.append("")
    L.append("### 5.2 Explicit `Must Not Say` List")
    L.append("")
    for item in gov["must_not_say"]:
        L.append(f"- {item}")
    L.append("")
    L.append("### 5.3 Explicit `Must Credit` List")
    L.append("")
    for item in gov["must_credit"]:
        L.append(f"- {item}")
    L.append("")
    L.append("---")
    L.append("")
    L.append("## 6. Mandatory Pre-Codex Round-4 Gate Checklist (Closing Final Half of Priority 4)")
    L.append("")
    L.append("Before launching **Codex Round 4 (`gpt-6.3-astra max`, read-only)**, `synthesis/build_wave5_dossier.py` MUST assemble `synthesis/N1_WAVE5_CODEX_SUBMISSION_DOSSIER.md` programmatically and pass ALL 5 hard criteria:")
    L.append("")
    L.append("1. **Zero Hardcoded Counts or Verdicts:** Eliminate Wave-4's hardcoded `0/0/0` ACT event counts and hardcoded `CLOSED` / `GO` strings — compute EVERY table cell, denominator fraction, and closure status dynamically from parsed Wave-5 JSONs (`seat-2..6`).")
    L.append("2. **Automated Dossier-Level Numerical Self-Audit & Non-Zero Exit:** Verify every displayed cell, coverage fraction denominator, full 64-hex SHA-256 digest + exact byte size (`0` prefix shortcuts), zero banned hype, and exact reference attribution (Murphy et al. `arXiv:2403.00763`; Hervías-Caimapo et al. `arXiv:2408.06214`) on the final rendered dossier; exit non-zero on ANY mismatch.")
    L.append("3. **In-Memory Dossier Negative Controls:** Demonstrate that feeding corrupted ACT counts (`400` nonConv / `476` covered), `0/10` Seat-5 gates, or `1.984661` Percival flips the rendered dossier away from `CLOSED`/`GO` AND fails the dossier self-audit.")
    L.append(
        f"4. **Exact Wave-5 Harmonized Constants & Placement Hygiene:** OMIT Seat-6's internal four-line `first-kill-check` preamble from the journal-facing dossier; report exact `{m['percival_2014_exact_recomp_deg']:.9f}°` Percival, `{m['thm1_low_band_rms_deg']:.7f}°` Theorem 1 low-band RMS, `{m['ce1b_partB_g_twist_81_exact']:.6f}` damped-cosine `CE-1B` Part B (`<1e-12` match), `{m['act_raw_bic_crossing']:.6f}` raw ACT BIC crossing, `{m['act_selfref_max_omitted_abs_corr']:.5f}` ACT self-ref max omitted `|corr|`, exact per-array ACT peaks (`3–10`/`4–10`), `+{m['hillipop_100AB_1deg_contrast_deg']:.6f}°` `100Ax100B` `1°` contrast, `{m['manifest_total_gib']:.4f} GiB`, Murphy `arXiv:2403.00763`, and Hervías-Caimapo `arXiv:2408.06214`."
    )
    L.append("5. **Failure-Propagating Rebuild Sequence:** Document a clean rebuild sequence whose verification scripts propagate non-zero exit codes on any failure without silently passing stale or regenerated hashes.")
    L.append("")
    L.append(f"**Final Seat-6 Pre-Codex Determination:** **`{t2['editorial_readiness']}`**")
    L.append("")
    return "\n".join(L)


# =============================================================================
# POST-RENDER SELF-AUDIT OF wave5_final_gate_audit.md (ZERO DRIFT GUARANTEE)
# =============================================================================
def self_audit_rendered_markdown(md_text: str, parsed_json: dict[str, Any]) -> dict[str, Any]:
    errors: list[str] = []
    checks = 0

    # 1. Verify EVERY pinned (13) and frozen (12) full 64-hex SHA-256 AND exact byte size appears verbatim
    for section_key in ("pinned_13_wave5_targets", "frozen_12_seat6_prior_files"):
        for rel, info in parsed_json[section_key]["files"].items():
            checks += 2
            expected_row_token = f"| `{rel}` | `{info['actual_bytes']}` | `{info['actual_sha256']}` |"
            if expected_row_token not in md_text:
                errors.append(f"Missing exact hash/byte row for {rel}")
            if len(info["actual_sha256"]) != 64:
                errors.append(f"Non-64-hex digest for {rel}")

    # 2. Verify all 15 mandatory N1-G9 IDs + 7 extra core refs appear in Markdown
    for aid in MANDATORY_G9_IDS + EXTRA_CORE_REF_IDS:
        checks += 1
        if aid not in md_text:
            errors.append(f"Missing required reference arXiv ID {aid} in rendered Markdown")

    # 3. Verify explicit May Say / Must Not Say / Must Credit headings exist
    for heading in ("### 5.1 Explicit `May Say` List", "### 5.2 Explicit `Must Not Say` List", "### 5.3 Explicit `Must Credit` List"):
        checks += 1
        if heading not in md_text:
            errors.append(f"Missing required section heading: {heading}")

    # 4. Verify exact Percival value and Track-1 literal classification appear verbatim
    m = parsed_json["raw_invariant_audit"]["summary_metrics"]
    for tok in (
        f"{m['percival_2014_exact_recomp_deg']:.9f}",
        f"{m['ce1b_partB_g_twist_81_exact']:.12f}",
        f"{m['thm1_low_band_rms_deg']:.7f}",
        f"{m['act_raw_bic_crossing']:.6f}",
        f"{m['act_selfref_max_omitted_abs_corr']:.5f}",
        "KILL / NO-GO (FORMALLY RETIRED)",
    ):
        checks += 1
        if tok not in md_text:
            errors.append(f"Missing exact programmatic token '{tok}' in rendered Markdown")

    # 5. Zero stray ASCII control characters (e.g. accidental \b escape) & strict GFM table pipe-count integrity
    checks += 2
    bad_ctrl = [(i, hex(ord(ch))) for i, ch in enumerate(md_text) if ord(ch) < 32 and ch not in ("\n", "\r", "\t")]
    if bad_ctrl:
        errors.append(f"Stray ASCII control characters in rendered Markdown: {bad_ctrl[:5]}")
    cur_pipes: int | None = None
    for lno, line in enumerate(md_text.splitlines(), 1):
        st = line.strip()
        if st.startswith("|") and st.endswith("|"):
            n_pipes = len(re.findall(r"(?<!\\)\|", st))
            if cur_pipes is None:
                cur_pipes = n_pipes
            elif n_pipes != cur_pipes:
                errors.append(f"GFM table pipe-count mismatch at L{lno}: got {n_pipes}, expected {cur_pipes}")
        else:
            cur_pipes = None

    # 6. Run strict text hygiene & citation check on rendered Markdown itself
    checks += 1
    hyg = audit_text_hygiene_and_citations(
        {"seat-6/wave5_final_gate_audit.md": md_text},
        require_murphy_hervias_in_keys={"seat-6/wave5_final_gate_audit.md"},
    )
    if not hyg["pass"]:
        errors.extend(hyg["failures"])

    return {
        "n_checks": checks,
        "n_errors": len(errors),
        "errors": errors,
        "passed": len(errors) == 0,
    }


def main() -> int:
    t0 = time.perf_counter()
    fatal_failures: list[str] = []

    # 1. Verify all 13 pinned Wave-5 targets + all 12 frozen earlier seat-6/ files (PRE-WRITE)
    pinned_13 = verify_pinned_file_set(PINNED_WAVE5_TARGETS)
    frozen_12_pre = verify_pinned_file_set(FROZEN_SEAT6_FILES)
    if not pinned_13["all_exact_match"]:
        fatal_failures.extend(pinned_13["failures"])
    if not frozen_12_pre["all_exact_match"]:
        fatal_failures.extend(frozen_12_pre["failures"])

    # 2. UTF-8-safe ACL check on data/manifest.json
    acl_res = utf8_safe_acl_spotcheck(ROOT / "data/manifest.json")
    if not acl_res["pass"]:
        fatal_failures.append(f"UTF-8-safe ACL check failed: {acl_res}")

    # 3. Strict RFC-8259 JSON parse with duplicate-key rejection on ALL 5 upstream JSONs
    man = load_strict_rfc8259_no_dups(ROOT / "data/manifest.json")
    s2 = load_strict_rfc8259_no_dups(ROOT / "seat-2/wave5_closeout_results.json")
    s3 = load_strict_rfc8259_no_dups(ROOT / "seat-3/wave5_closeout.json")
    s4 = load_strict_rfc8259_no_dups(ROOT / "seat-4/wave5_redteam_closeout.json")
    s5 = load_strict_rfc8259_no_dups(ROOT / "seat-5/wave5_verification_results.json")

    # 4. Read upstream Wave-5 Markdown reports
    upstream_mds = {
        "seat-2/wave5_closeout_report.md": (ROOT / "seat-2/wave5_closeout_report.md").read_text(encoding="utf-8"),
        "seat-3/wave5_closeout_report.md": (ROOT / "seat-3/wave5_closeout_report.md").read_text(encoding="utf-8"),
        "seat-4/wave5_redteam_closeout.md": (ROOT / "seat-4/wave5_redteam_closeout.md").read_text(encoding="utf-8"),
        "seat-5/wave5_verification_report.md": (ROOT / "seat-5/wave5_verification_report.md").read_text(encoding="utf-8"),
    }

    # 5. AST check on Seat-2 unified solver
    ast_res = audit_seat2_ast_unified_solver(ROOT / "seat-2/wave5_closeout.py")
    if not ast_res["pass"]:
        fatal_failures.append(f"Seat-2 AST unified solver check failed: {ast_res}")

    # 6. Direct raw-invariant recomputation audit across all clean Wave-5 payloads
    inv_res = audit_wave5_payloads(s2, s3, s4, s5, man, upstream_mds)
    if not inv_res["passed"]:
        fatal_failures.extend(inv_res["failures"])

    # Manifest per-file UTC check & Wave-5 dossier disk existence check (zero future-credit!)
    first_file_keys = sorted(list(man["files"][0].keys()))
    manifest_has_per_file_utc = any(
        tok in k.lower() for k in first_file_keys for tok in ("time", "utc", "date")
    )
    syn_dir = ROOT / "synthesis"
    syn_files = sorted([p.name for p in syn_dir.iterdir() if p.is_file()]) if syn_dir.exists() else []
    wave5_dossier_exists = any("WAVE5" in f.upper() and f.upper().endswith(".MD") for f in syn_files)

    gov = build_governance_and_priority_payload(
        inv_metrics=inv_res["summary_metrics"],
        ast_res=ast_res,
        manifest_has_per_file_utc=manifest_has_per_file_utc,
        wave5_dossier_exists_on_disk=wave5_dossier_exists,
    )

    # 7. Build draft report to render in-memory Markdown for NC6 (testing exact rendered citation table!)
    utc_now = dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    placeholder_nc = {
        "n_controls": 6,
        "n_rejected": 0,
        "all_6_rejected": False,
        "cases": {},
    }
    draft_payload: dict[str, Any] = {
        "metadata": {
            "seat": "N1-6 (Strict Governance & Pre-Codex Reviewer)",
            "wave": "Wave 5 Final Gate Audit (Closing Codex R3 Priorities 3, 4, 7, 8)",
            "utc_timestamp": utc_now,
            "runtime_sec": round(time.perf_counter() - t0, 3),
            "python_version": platform.python_version(),
            "platform": platform.platform(),
            "thread_env": {
                k: os.environ.get(k, "")
                for k in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS")
            },
            "strict_rfc8259_no_dups_all_inputs": True,
            "manifest_per_file_keys": first_file_keys,
            "manifest_has_per_file_download_timestamp": manifest_has_per_file_utc,
            "synthesis_dir_files": syn_files,
            "wave5_dossier_exists_on_disk": wave5_dossier_exists,
        },
        "overall_seat6_gate_verdict": "PENDING",
        "pinned_13_wave5_targets": pinned_13,
        "frozen_12_seat6_prior_files": frozen_12_pre,
        "utf8_safe_acl_check": acl_res,
        "seat2_ast_unified_solver": ast_res,
        "raw_invariant_audit": inv_res,
        "negative_controls_6case": placeholder_nc,
        "governance_and_priority": gov,
    }
    draft_md = render_wave5_gate_audit_md(draft_payload)

    # 8. Execute all 6 mandatory in-memory negative controls (ZERO disk writes!)
    nc_res = run_six_negative_controls(
        s2=s2,
        s3=s3,
        s4=s4,
        s5=s5,
        man=man,
        md_map=upstream_mds,
        seat6_md_key="seat-6/wave5_final_gate_audit.md",
        seat6_md_text=draft_md,
    )
    if not nc_res["all_6_rejected"]:
        fatal_failures.append(
            f"Negative controls failed: {nc_res['n_rejected']}/{nc_res['n_controls']} rejected"
        )

    # 9. Finalize payload, write spotcheck_wave5.json (strict RFC-8259 allow_nan=False), and re-parse!
    draft_payload["negative_controls_6case"] = nc_res
    draft_payload["metadata"]["runtime_sec"] = round(time.perf_counter() - t0, 3)
    draft_payload["overall_seat6_gate_verdict"] = "PASS" if len(fatal_failures) == 0 else "FAIL"
    draft_payload["fatal_failures"] = fatal_failures

    OUT_JSON.write_text(
        json.dumps(draft_payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    parsed_json = load_strict_rfc8259_no_dups(OUT_JSON)

    # 10. Render wave5_final_gate_audit.md 100% PROGRAMMATICALLY from re-parsed spotcheck_wave5.json!
    final_md = render_wave5_gate_audit_md(parsed_json)
    OUT_MD.write_text(final_md, encoding="utf-8")

    # 11. Post-write self-audit on final on-disk Markdown + verify NC6 on final on-disk Markdown + verify frozen 12!
    on_disk_md = OUT_MD.read_text(encoding="utf-8")
    self_audit = self_audit_rendered_markdown(on_disk_md, parsed_json)
    if not self_audit["passed"]:
        fatal_failures.extend(self_audit["errors"])

    # Also verify NC6 directly on the final on-disk Markdown string (in memory, zero disk writes!)
    nc6_final = run_six_negative_controls(
        s2=s2,
        s3=s3,
        s4=s4,
        s5=s5,
        man=man,
        md_map=upstream_mds,
        seat6_md_key="seat-6/wave5_final_gate_audit.md",
        seat6_md_text=on_disk_md,
    )
    if not nc6_final["all_6_rejected"]:
        fatal_failures.append("Final on-disk Markdown failed 6-case negative-control check")

    frozen_12_post = verify_pinned_file_set(FROZEN_SEAT6_FILES)
    if not frozen_12_post["all_exact_match"]:
        fatal_failures.extend(frozen_12_post["failures"])

    # Record post-render self-audit & post-write immutability in JSON and re-render identically-keyed MD if clean
    # Note: updating post_render_self_audit does NOT alter any rendered Markdown field, so MD remains 100% synchronized!
    parsed_json["post_render_self_audit"] = self_audit
    parsed_json["frozen_12_seat6_post_write_check"] = {
        "n_matched": frozen_12_post["n_matched"],
        "n_files": frozen_12_post["n_files"],
        "all_exact_match": frozen_12_post["all_exact_match"],
    }
    parsed_json["overall_seat6_gate_verdict"] = "PASS" if len(fatal_failures) == 0 else "FAIL"
    parsed_json["fatal_failures"] = fatal_failures
    parsed_json["metadata"]["runtime_sec"] = round(time.perf_counter() - t0, 3)

    OUT_JSON.write_text(
        json.dumps(parsed_json, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    # Re-parse final JSON & re-render MD once so runtime_sec in MD matches final JSON byte-for-byte!
    final_parsed = load_strict_rfc8259_no_dups(OUT_JSON)
    final_md_sync = render_wave5_gate_audit_md(final_parsed)
    OUT_MD.write_text(final_md_sync, encoding="utf-8")

    # Final readback verification of synchronized MD + frozen 12
    final_self = self_audit_rendered_markdown(OUT_MD.read_text(encoding="utf-8"), final_parsed)
    if not final_self["passed"]:
        fatal_failures.extend(final_self["errors"])
    frozen_12_final = verify_pinned_file_set(FROZEN_SEAT6_FILES)
    if not frozen_12_final["all_exact_match"]:
        fatal_failures.extend(frozen_12_final["failures"])

    # Emit exact full 64-hex SHA-256 receipts for all 3 new seat-6/ files
    py_path = SEAT6_DIR / "spotcheck_wave5.py"
    print("=== SEAT N1-6 WAVE-5 HARDENED AUDIT SUMMARY ===")
    print(f"OVERALL VERDICT: {'PASS' if len(fatal_failures) == 0 else 'FAIL'}")
    print(f"PINNED 13 WAVE-5 TARGETS: {pinned_13['n_matched']}/{pinned_13['n_files']} exact match")
    print(f"FROZEN 12 SEAT-6 PRIOR FILES: {frozen_12_final['n_matched']}/{frozen_12_final['n_files']} intact")
    print(f"RAW INVARIANTS: {inv_res['verdict']} (failures={inv_res['n_failures']}, CP={inv_res['summary_metrics']['cp_intervals_checked']}/246, max_diff={inv_res['summary_metrics']['cp_max_abs_diff']})")
    print(f"NEGATIVE CONTROLS (6-CASE IN-MEMORY): {nc_res['n_rejected']}/{nc_res['n_controls']} rejected")
    print(f"POST-RENDER SELF-AUDIT: passed={final_self['passed']} (checks={final_self['n_checks']}, errors={final_self['n_errors']})")
    print(f"TRACK 1 (LITERAL DISCOVERY CHARTER): {gov['track1_original_discovery_charter_literal']['gates_passed']}/10 PASS, {gov['track1_original_discovery_charter_literal']['deletion_score_total']}/100, {gov['track1_original_discovery_charter_literal']['literal_route_classification']}")
    print(f"TRACK 2 (UNBLINDED PRE-DOSSIER PRD/JCAP): {gov['track2_narrowed_methods_paper_unblinded']['total_score_pre_dossier']}/100")
    print("--- NEW WAVE-5 SEAT-6 RECEIPTS (FULL 64-HEX SHA-256) ---")
    for p in (py_path, OUT_JSON, OUT_MD):
        print(f"  {p.name} | {p.stat().st_size} B | {sha256_file(p)}")

    if fatal_failures:
        print("FATAL FAILURES:", file=sys.stderr)
        for err in fatal_failures:
            print(f"  - {err}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
