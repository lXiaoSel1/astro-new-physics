#!/usr/bin/env python3
"""
Master End-to-End Wave-5 Verification Replay for Front 2 (M2: Spatial 4-Body Saari Conjecture in R^3).
Closes Codex Wave-4 Audit Items: W4-B3, W4-M6, W4-M7, Minor 9, Minor 11, Minor 12.

Separates:
  1. seat-5/m2_w5_immutable_manifest.json -- 100% deterministic, LF-normalized, ZERO timestamps/runtimes:
       - Exact software/toolchain pins (Python, SymPy, mpmath, Lean 4.37.1 commit)
       - Immutable manuscript input hashes (Main Article + Companion Supplement)
       - Immutable verification script & Lean 4 source hashes (Seat-2, Seat-4, Seat-5)
       - Timing-free canonical payload hashes (cleanroom_w5_payload, lean_audit_w5_payload, k15_interval_w5_payload)
  2. seat-5/m2_w5_exec_receipt.json -- LF-normalized execution receipt:
       - UTC timestamp, per-stage elapsed seconds & exit codes, manifest_sha256,
         and timing-dependent execution/legacy receipt hashes.

Windows PowerShell replay command:
  $env:OMP_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'; $env:OPENBLAS_NUM_THREADS='1'; $env:NUMEXPR_NUM_THREADS='1'; d:\\AIForMath\\projects\\astro-new-physics\\.venv-astro\\Scripts\\python.exe -u seat-5\\run_all_m2_w5_verification.py

POSIX sh/bash replay command:
  OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -u seat-5/run_all_m2_w5_verification.py
"""

from __future__ import annotations

import datetime
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import mpmath
import sympy as sp

SEAT5 = Path(__file__).resolve().parent
ROOT = SEAT5.parent
SEAT4 = ROOT / "seat-4"
SEAT2 = ROOT / "seat-2"


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest().upper()


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def write_lf_json(path: Path, obj: Dict[str, Any]) -> Tuple[int, str]:
    text = json.dumps(obj, indent=2, ensure_ascii=True, sort_keys=False) + "\n"
    raw = text.replace("\r\n", "\n").encode("utf-8")
    with path.open("wb") as f:
        f.write(raw)
    return len(raw), sha256_bytes(raw)


def child_env() -> Dict[str, str]:
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["NUMEXPR_NUM_THREADS"] = "1"
    env["PYTHONUTF8"] = "1"
    return env


def locate_lean() -> str:
    for cand in (
        Path(r"C:\Users\Administrator\.elan\bin\lean.exe"),
        Path(os.path.expanduser("~/.elan/bin/lean.exe")),
        Path(os.path.expanduser("~/.elan/bin/lean")),
    ):
        if cand.is_file():
            return str(cand)
    found = shutil.which("lean")
    if found:
        return found
    raise FileNotFoundError("lean executable not found in ~/.elan/bin or PATH")


def hash_entry(path: Path, required: bool = True) -> Dict[str, Any]:
    rel = str(path.relative_to(ROOT)).replace("\\", "/")
    if not path.is_file():
        return {
            "path": rel,
            "present": False,
            "required": required,
            "bytes": 0,
            "sha256": "MISSING",
        }
    raw = path.read_bytes()
    has_crlf = b"\r\n" in raw
    ends_lf = raw.endswith(b"\n")
    return {
        "path": rel,
        "present": True,
        "bytes": len(raw),
        "line_ending": "CRLF" if has_crlf else ("LF" if ends_lf else "LF_NO_TRAILING_NL"),
        "sha256": sha256_bytes(raw),
    }


def run_stage(
    stage_id: str,
    label: str,
    script_path: Path,
    expected_outputs: List[Path],
    cwd: Path,
) -> Dict[str, Any]:
    t0 = time.perf_counter()
    if not script_path.is_file():
        return {
            "stage": stage_id,
            "label": label,
            "script": str(script_path.relative_to(ROOT)).replace("\\", "/"),
            "returncode": -1,
            "passed": False,
            "elapsed_sec": 0.0,
            "detail": f"Missing script: {script_path.name}",
        }
    proc = subprocess.run(
        [sys.executable, "-u", str(script_path)],
        cwd=str(cwd),
        env=child_env(),
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )
    elapsed = round(time.perf_counter() - t0, 3)
    missing = [p.name for p in expected_outputs if not p.is_file()]
    json_err: Optional[str] = None
    for p in expected_outputs:
        if p.is_file() and p.suffix == ".json":
            try:
                json.loads(p.read_text(encoding="utf-8"))
            except Exception as exc:
                json_err = f"{p.name}: {exc}"
                break
    ok = proc.returncode == 0 and not missing and json_err is None
    detail = f"rc={proc.returncode}, outputs={len(expected_outputs) - len(missing)}/{len(expected_outputs)}"
    if not ok:
        tail = (proc.stderr or proc.stdout or "")[-500:]
        detail += f" | missing={missing} | json_err={json_err} | tail={tail!r}"
    return {
        "stage": stage_id,
        "label": label,
        "script": str(script_path.relative_to(ROOT)).replace("\\", "/"),
        "returncode": proc.returncode,
        "passed": ok,
        "elapsed_sec": elapsed,
        "detail": detail,
    }


def run_w5_integrity_gate() -> Dict[str, Any]:
    t0 = time.perf_counter()
    errors: List[str] = []

    # 1. Cleanroom W5 deterministic payload checks
    c5_path = SEAT5 / "cleanroom_w5_payload.json"
    if not c5_path.is_file():
        errors.append("Missing seat-5/cleanroom_w5_payload.json")
    else:
        raw = c5_path.read_bytes()
        if b"\r\n" in raw or not raw.endswith(b"\n"):
            errors.append("cleanroom_w5_payload.json is not strictly LF + single trailing newline")
        if len(raw) >= 12288:
            errors.append(f"cleanroom_w5_payload.json exceeds 12 KB ({len(raw)} bytes)")
        c5 = json.loads(raw.decode("utf-8"))
        s4 = c5.get("supplement_S4_k13_exceptional_exact_Q_omega", {})
        if s4.get("Res_FG_nonzero") != "40/40":
            errors.append("cleanroom_w5_payload Res_FG_nonzero != 40/40")
        if s4.get("Res_FH_nonzero") != "40/40":
            errors.append("cleanroom_w5_payload Res_FH_nonzero != 40/40")
        if s4.get("mod_1000033_dual_roots_nonzero") != "80/80":
            errors.append("cleanroom_w5_payload mod_1000033_dual_roots_nonzero != 80/80")
        if not s4.get("codex_sec8_8_mod_1000003_benchmark", {}).get("exact_match_codex_sec8_8"):
            errors.append("cleanroom_w5_payload Codex sec 8.8 mod-1000003 match failed")
        t7 = c5.get("main_thm_7_1_k15_90dps_interval_replay", {})
        if t7.get("boxes_certified") != 4:
            errors.append("cleanroom_w5_payload boxes_certified != 4")
        for w in t7.get("witnesses", []):
            for key in ("U14_box", "I16_taylor_box", "signed_volume_Vol0_box", "raw_edge_det_6Vol0_box", "jacobi_det_X0_box", "Lz_box"):
                pair = w.get(key, [])
                if len(pair) != 2 or pair[0] == pair[1]:
                    errors.append(f"Collapsed/invalid enclosure {w.get('name')}.{key}: {pair}")

    # 2. Lean W5 payload + scope map checks
    l5_path = SEAT5 / "lean_audit_w5_payload.json"
    if not l5_path.is_file():
        errors.append("Missing seat-5/lean_audit_w5_payload.json")
    else:
        raw_l = l5_path.read_bytes()
        if b"\r\n" in raw_l or not raw_l.endswith(b"\n"):
            errors.append("lean_audit_w5_payload.json is not strictly LF + single trailing newline")
        l5 = json.loads(raw_l.decode("utf-8"))
        tot = l5.get("totals", {})
        if tot.get("unique_audited_declarations") != 63:
            errors.append(f"Lean unique decls != 63: {tot.get('unique_audited_declarations')}")
        if tot.get("theorems") != 62 or tot.get("instances") != 1:
            errors.append(f"Lean theorem/instance split mismatch: {tot}")
        if tot.get("scope_map_total_references") != 65:
            errors.append(f"Lean scope refs != 65: {tot.get('scope_map_total_references')}")
        if tot.get("ghost_declarations") != 0 or tot.get("unmapped_declarations") != 0:
            errors.append(f"Lean scope closure gaps: {tot}")

    # 3. Cleanroom W3 Codex §12.4 key check
    w3_path = SEAT5 / "cleanroom_w3_receipts.json"
    if w3_path.is_file():
        txt3 = w3_path.read_text(encoding="utf-8")
        if "agreement_lt_1e_minus_12" not in txt3 or '"agreement_lt_1e12"' in txt3:
            errors.append("cleanroom_w3_receipts.json failed Sec-12.4 naming gate")
    else:
        errors.append("Missing seat-5/cleanroom_w3_receipts.json")

    # 4. Seat-4 W5 interval payload JSON check
    s4_k15_path = SEAT4 / "k15_interval_w5_payload.json"
    if not s4_k15_path.is_file():
        errors.append("Missing seat-4/k15_interval_w5_payload.json")

    dt = round(time.perf_counter() - t0, 3)
    return {
        "stage": "AUDIT-W5-GATE",
        "label": "Wave-5 LF-canonical, 63/63 Lean closure, distinct-endpoint & Sec-12.4 gate",
        "script": "seat-5/run_all_m2_w5_verification.py",
        "returncode": 0 if not errors else 1,
        "passed": len(errors) == 0,
        "elapsed_sec": dt,
        "errors": errors,
        "detail": "errors=0, LF/determinism/63-decls/40-40/80-80/4-boxes OK" if not errors else f"ERRORS: {errors}",
    }


def main() -> int:
    t_start = time.perf_counter()
    utc_started = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")

    lean_exe = locate_lean()
    lean_version = subprocess.run(
        [lean_exe, "--version"],
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    ).stdout.strip()

    ps_cmd = (
        "$env:OMP_NUM_THREADS='1'; $env:MKL_NUM_THREADS='1'; "
        "$env:OPENBLAS_NUM_THREADS='1'; $env:NUMEXPR_NUM_THREADS='1'; "
        r"d:\AIForMath\projects\astro-new-physics\.venv-astro\Scripts\python.exe -u "
        r"seat-5\run_all_m2_w5_verification.py"
    )
    posix_cmd = (
        "OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 "
        "python3 -u seat-5/run_all_m2_w5_verification.py"
    )

    print("=" * 98)
    print("  FRONT 2 (M2: SPATIAL 4-BODY SAARI CONJECTURE IN R^3) -- MASTER WAVE-5 VERIFICATION REPLAY")
    print("=" * 98)
    print(f"Python : {sys.version.split()[0]} | SymPy: {sp.__version__} | mpmath: {mpmath.__version__}")
    print(f"Lean   : {lean_version}")
    print(f"Threads: OMP=1, MKL=1, OPENBLAS=1, NUMEXPR=1")
    print(f"PowerShell : {ps_cmd}")
    print(f"POSIX sh   : {posix_cmd}")
    print("-" * 98)

    stage_specs: List[Tuple[str, str, Path, List[Path], Path]] = [
        ("W1-EXACT", "Seat-5 W1 exact F_p prolongation ranks (k=1..12) & identities",
         SEAT5 / "exact_prolongation_verify.py", [SEAT5 / "exact_rank_receipts.json"], SEAT5),
        ("W2-EXACT", "Seat-5 W2 dual-prime F_p M_{cop,0} ranks, OB-4 & Vol^{1/3}",
         SEAT5 / "exact_wave2_verify.py", [SEAT5 / "exact_wave2_receipts.json"], SEAT5),
        ("W3-CLEANROOM", "Seat-5 W3 W2-A, K_{1,3}, C_4/G(a,b), W3-A V_4-disphenoid",
         SEAT5 / "cleanroom_w3_theorems.py", [SEAT5 / "cleanroom_w3_receipts.json"], SEAT5),
        ("W5-CLEANROOM", "Seat-5 W5 Thm4.1/6.1/7.1, S.1-S.4 Q(omega) 40/40, 90-dps 4/4 k=15",
         SEAT5 / "cleanroom_w5_verify.py",
         [SEAT5 / "cleanroom_w5_payload.json", SEAT5 / "cleanroom_w5_exec_receipt.json"], SEAT5),
        ("S2-W4-REPAIRS", "Seat-2 W4 symbolic verification repairs",
         SEAT2 / "verify_w4_repairs.py", [SEAT2 / "wave4_repairs_receipt.json"], ROOT),
        ("S2-K13-EXACT", "Seat-2 W4 exceptional K_{1,3} exact symbolic check",
         SEAT2 / "fix_K13_exceptional_w4.py", [SEAT2 / "wave4_k13_exact_receipt.json"], ROOT),
        ("S2-W5-MATH", "Seat-2 W5 exact symbolic math repair suite",
         SEAT2 / "verify_w5_exact_math.py", [SEAT2 / "wave5_exact_math_receipt.json"], ROOT),
        ("S4-K15-INT-W5", "Seat-4 W5 zero-float 85-dps 4/4 k=15 interval certifier (fixed Vol)",
         SEAT4 / "certify_k15_interval_w5.py",
         [SEAT4 / "k15_interval_w5_payload.json", SEAT4 / "k15_interval_w5_exec_receipt.json"], ROOT),
        ("S4-K13-MODP", "Seat-4 W4 fresh-prime p=1000033 80/80 repaired K_{1,3} certifier",
         SEAT4 / "verify_k13_repaired_modp_w4.py", [SEAT4 / "k13_repaired_modp_receipt_w4.json"], ROOT),
        ("LEAN-W5-AUDIT", "Seat-5 W5 Lean 4.37.1 compile (W1-W4, 63 decls, std3) + scope closure",
         SEAT5 / "audit_lean_w5.py",
         [SEAT5 / "lean_audit_w5_payload.json", SEAT5 / "lean_audit_w5_exec_receipt.json"], SEAT5),
    ]

    results: List[Dict[str, Any]] = []
    for sid, label, spath, outs, cwd in stage_specs:
        print(f"[RUN ] {sid:14s} | {label} ...", flush=True)
        res = run_stage(sid, label, spath, outs, cwd)
        results.append(res)
        tag = "PASS" if res["passed"] else "FAIL"
        print(f"[{tag}] {sid:14s} | {res['elapsed_sec']:6.3f}s | {res['detail']}", flush=True)

    print(f"[RUN ] {'AUDIT-W5-GATE':14s} | Wave-5 LF-canonical, 63/63 Lean closure & integrity gate ...", flush=True)
    gate_res = run_w5_integrity_gate()
    results.append(gate_res)
    tag = "PASS" if gate_res["passed"] else "FAIL"
    print(f"[{tag}] {'AUDIT-W5-GATE':14s} | {gate_res['elapsed_sec']:6.3f}s | {gate_res['detail']}", flush=True)

    # Build 100% deterministic, timing-free immutable manifest (ZERO timestamps/runtimes!)
    manuscript_paths = [
        ROOT / "M2_WAVE5_CAMERA_READY_MANUSCRIPT.md",
        ROOT / "M2_WAVE5_COMPLEX_NULL_SUPPLEMENT.md",
    ]
    source_paths = [
        SEAT5 / "run_all_m2_w5_verification.py",
        SEAT5 / "exact_prolongation_verify.py",
        SEAT5 / "exact_wave2_verify.py",
        SEAT5 / "cleanroom_w3_theorems.py",
        SEAT5 / "cleanroom_w5_verify.py",
        SEAT5 / "audit_lean_w5.py",
        SEAT5 / "Spatial4BodySaari.lean",
        SEAT5 / "Spatial4BodySaari_W2.lean",
        SEAT5 / "Spatial4BodySaari_W3.lean",
        SEAT5 / "Spatial4BodySaari_W4.lean",
        SEAT5 / "lean_formal_scope_map_w5.json",
        SEAT2 / "verify_w4_repairs.py",
        SEAT2 / "fix_K13_exceptional_w4.py",
        SEAT2 / "verify_w5_exact_math.py",
        SEAT4 / "certify_k15_interval_w5.py",
        SEAT4 / "verify_k13_repaired_modp_w4.py",
    ]
    canonical_payload_paths = [
        SEAT5 / "cleanroom_w5_payload.json",
        SEAT5 / "lean_audit_w5_payload.json",
        SEAT4 / "k15_interval_w5_payload.json",
    ]
    timing_receipt_paths = [
        SEAT5 / "exact_rank_receipts.json",
        SEAT5 / "exact_wave2_receipts.json",
        SEAT5 / "cleanroom_w3_receipts.json",
        SEAT5 / "cleanroom_w5_exec_receipt.json",
        SEAT5 / "lean_audit_w5_exec_receipt.json",
        SEAT2 / "wave4_repairs_receipt.json",
        SEAT2 / "wave4_k13_exact_receipt.json",
        SEAT2 / "wave5_exact_math_receipt.json",
        SEAT4 / "k15_interval_w5_exec_receipt.json",
        SEAT4 / "k13_repaired_modp_receipt_w4.json",
    ]

    manuscript_entries = [hash_entry(p, required=False) for p in manuscript_paths]
    source_entries = [hash_entry(p, required=True) for p in source_paths]
    payload_entries = [hash_entry(p, required=True) for p in canonical_payload_paths]
    receipt_entries = [hash_entry(p, required=True) for p in timing_receipt_paths]

    missing_required = [
        e["path"] for e in (source_entries + payload_entries) if not e["present"]
    ]
    all_passed = all(r["passed"] for r in results) and (len(missing_required) == 0)

    immutable_manifest: Dict[str, Any] = {
        "schema_version": "m2_w5_immutable_manifest_v1",
        "problem": "Front 2 / M2: Spatial 4-Body Saari Conjecture in R^3 (Arbitrary Positive Masses)",
        "deterministic_zero_timing_manifest": True,
        "environment_pins": {
            "python_version": sys.version.split()[0],
            "sympy_version": sp.__version__,
            "mpmath_version": mpmath.__version__,
            "lean_version_verbatim": lean_version,
            "lean_dependencies": "NONE (pure Lean 4.37.1 core; zero Mathlib)",
            "thread_caps": {
                "OMP_NUM_THREADS": "1",
                "MKL_NUM_THREADS": "1",
                "OPENBLAS_NUM_THREADS": "1",
                "NUMEXPR_NUM_THREADS": "1",
            },
        },
        "replay_commands": {
            "windows_powershell": ps_cmd,
            "posix_sh_bash": posix_cmd,
        },
        "immutable_manuscript_inputs": manuscript_entries,
        "immutable_source_scripts_and_lean": source_entries,
        "deterministic_canonical_payloads": payload_entries,
    }

    manifest_path = SEAT5 / "m2_w5_immutable_manifest.json"
    m_bytes, m_sha = write_lf_json(manifest_path, immutable_manifest)

    total_elapsed = round(time.perf_counter() - t_start, 3)
    pass_cnt = sum(1 for r in results if r["passed"])

    exec_receipt: Dict[str, Any] = {
        "schema_version": "m2_w5_exec_receipt_v1",
        "utc_started": utc_started,
        "total_elapsed_sec": total_elapsed,
        "stages_passed": pass_cnt,
        "stages_total": len(results),
        "all_passed": all_passed,
        "exit_code": 0 if all_passed else 1,
        "immutable_manifest_file": "seat-5/m2_w5_immutable_manifest.json",
        "immutable_manifest_bytes": m_bytes,
        "immutable_manifest_sha256": m_sha,
        "missing_required_files": missing_required,
        "replay_commands": {
            "windows_powershell": ps_cmd,
            "posix_sh_bash": posix_cmd,
        },
        "stages": results,
        "execution_and_legacy_receipt_hashes": receipt_entries,
    }
    exec_path = SEAT5 / "m2_w5_exec_receipt.json"
    e_bytes, e_sha = write_lf_json(exec_path, exec_receipt)

    print("\n" + "=" * 98)
    print("  WAVE-5 MASTER REPLAY SUMMARY")
    print("=" * 98)
    print(f"  {'STAGE':15s} | {'STATUS':6s} | {'TIME':8s} | DETAIL")
    print("  " + "-" * 94)
    for r in results:
        st = "PASS" if r["passed"] else "FAIL"
        print(f"  {r['stage']:15s} | {st:6s} | {r['elapsed_sec']:7.3f}s | {r['detail']}")
    print("  " + "-" * 94)
    print(
        f"  OVERALL: {pass_cnt}/{len(results)} STAGES PASSED | "
        f"MANIFEST SHA-256: {m_sha} ({m_bytes}B LF) | TOTAL TIME: {total_elapsed:.3f}s"
    )
    print("=" * 98)
    print("  IMMUTABLE MANUSCRIPT & CANONICAL PAYLOAD HASHES")
    print("-" * 98)
    for e in manuscript_entries + payload_entries:
        print(f"  {e['sha256']}  {e['bytes']:8d}B  {e.get('line_ending', 'MISSING'):16s}  {e['path']}")
    print("=" * 98)
    print(f"Immutable Manifest : {manifest_path} ({m_bytes}B LF, SHA-256={m_sha})")
    print(f"Execution Receipt  : {exec_path} ({e_bytes}B LF, SHA-256={e_sha})")
    print(f"FINAL EXIT CODE    : {0 if all_passed else 1}")
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
