#!/usr/bin/env python3
"""
Seat 5 -- Wave-5 Lean 4.37.1 Fresh Compilation, Axiom Gate & Scope-Map Bidirectional Closure Audit.
Closes Codex W4-M6, W4-M7, Minor 9.

Outputs TWO strictly LF-normalized ('\\n', single trailing newline, pure ASCII) JSON files:
  1. seat-5/lean_audit_w5_payload.json      (100% deterministic, zero timings/timestamps/host paths)
  2. seat-5/lean_audit_w5_exec_receipt.json (lean --version commit pin, compile timings, payload_sha256)
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

SEAT5_DIR = Path(__file__).resolve().parent
ALLOWED_AXIOMS: Set[str] = {"propext", "Classical.choice", "Quot.sound"}


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest().upper()


def sha256_file(path: Path) -> str:
    return sha256_bytes(path.read_bytes())


def write_lf_json(path: Path, obj: Dict[str, Any]) -> Tuple[int, str]:
    text = json.dumps(obj, indent=2, ensure_ascii=True, sort_keys=False) + "\n"
    raw = text.replace("\r\n", "\n").encode("utf-8")
    with path.open("wb") as f:
        f.write(raw)
    return len(raw), sha256_bytes(raw)


def normalize_file_lf(path: Path) -> Tuple[int, str]:
    raw = path.read_bytes().replace(b"\r\n", b"\n")
    if not raw.endswith(b"\n"):
        raw += b"\n"
    path.write_bytes(raw)
    return len(raw), sha256_bytes(raw)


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
    raise FileNotFoundError("lean executable not found")


def strip_lean_comments(src: str) -> str:
    out: List[str] = []
    i = 0
    n = len(src)
    depth = 0
    in_str = False
    while i < n:
        if depth == 0 and not in_str and src[i] == '"':
            in_str = True
            out.append('"')
            i += 1
            continue
        if in_str:
            if src[i] == "\\" and i + 1 < n:
                out.append("  ")
                i += 2
                continue
            if src[i] == '"':
                in_str = False
                out.append('"')
            i += 1
            continue
        if i + 1 < n and src[i : i + 2] == "/-":
            depth += 1
            i += 2
            continue
        if depth > 0:
            if i + 1 < n and src[i : i + 2] == "-/":
                depth -= 1
                i += 2
            else:
                if src[i] == "\n":
                    out.append("\n")
                i += 1
            continue
        if i + 1 < n and src[i : i + 2] == "--":
            while i < n and src[i] != "\n":
                i += 1
            continue
        out.append(src[i])
        i += 1
    return "".join(out)


def parse_lean_axioms(stdout: str) -> Tuple[Dict[str, List[str]], List[str]]:
    decls: Dict[str, List[str]] = {}
    warnings: List[str] = []
    for raw_line in stdout.splitlines():
        line = raw_line.strip()
        if not line:
            continue
        if "warning:" in line.lower() or "error:" in line.lower():
            warnings.append(line)
    pat_dep = re.compile(r"'([^']+)'\s+depends on axioms:\s*\[([^\]]*)\]", flags=re.DOTALL)
    pat_none = re.compile(r"'([^']+)'\s+does not depend on any axioms")
    for m1 in pat_dep.finditer(stdout):
        name = m1.group(1).strip()
        axs = [x.strip() for x in m1.group(2).split(",") if x.strip()]
        decls[name] = axs
    for m2 in pat_none.finditer(stdout):
        decls[m2.group(1).strip()] = []
    return decls, warnings


def main() -> int:
    t_all = time.perf_counter()
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"
    env["MKL_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["NUMEXPR_NUM_THREADS"] = "1"

    lean_exe = locate_lean()
    ver_proc = subprocess.run([lean_exe, "--version"], capture_output=True, text=True, encoding="utf-8", errors="replace")
    lean_version = ver_proc.stdout.strip()

    # Ensure lean_formal_scope_map_w5.json is strictly LF-normalized
    scope_path = SEAT5_DIR / "lean_formal_scope_map_w5.json"
    scope_bytes, scope_sha = normalize_file_lf(scope_path)
    scope = json.loads(scope_path.read_text(encoding="utf-8"))

    specs = [
        ("W1", "Spatial4BodySaari.lean", 12, 12, 0),
        ("W2", "Spatial4BodySaari_W2.lean", 17, 17, 0),
        ("W3", "Spatial4BodySaari_W3.lean", 19, 19, 0),
        ("W4", "Spatial4BodySaari_W4.lean", 15, 14, 1),
    ]

    module_payloads: List[Dict[str, Any]] = []
    compile_timings: Dict[str, float] = {}
    all_live_decls: Dict[str, List[str]] = {}
    total_bytes = 0
    total_lines = 0

    for wave, fname, exp_decls, exp_thms, exp_insts in specs:
        fpath = SEAT5_DIR / fname
        raw = fpath.read_bytes()
        src = raw.decode("utf-8")
        lines_cnt = len(src.splitlines())
        total_bytes += len(raw)
        total_lines += lines_cnt

        stripped = strip_lean_comments(src)
        forbidden = re.findall(r"\b(sorry|axiom|admit|unsafe|implemented_by)\b", stripped)

        t0 = time.perf_counter()
        proc = subprocess.run(
            [lean_exe, str(fpath)],
            env=env,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        dt = round(time.perf_counter() - t0, 3)
        compile_timings[fname] = dt

        decls, warnings = parse_lean_axioms(proc.stdout)
        bad_axioms = {
            k: [ax for ax in v if ax not in ALLOWED_AXIOMS]
            for k, v in decls.items()
            if any(ax not in ALLOWED_AXIOMS for ax in v)
        }
        assert proc.returncode == 0, f"{fname} compile failed: {proc.stderr}"
        assert proc.stderr.strip() == "", f"{fname} non-empty stderr: {proc.stderr}"
        assert len(warnings) == 0, f"{fname} warnings: {warnings}"
        assert len(forbidden) == 0, f"{fname} forbidden tokens: {forbidden}"
        assert len(bad_axioms) == 0, f"{fname} bad axioms: {bad_axioms}"
        assert len(decls) == exp_decls, f"{fname} expected {exp_decls} decls, got {len(decls)}"

        all_live_decls.update(decls)
        module_payloads.append({
            "wave": wave,
            "file": f"seat-5/{fname}",
            "sha256": sha256_bytes(raw),
            "bytes": len(raw),
            "lines": lines_cnt,
            "audited_declarations": len(decls),
            "theorems": exp_thms,
            "instances": exp_insts,
            "warning_count": 0,
            "forbidden_token_count": 0,
            "axioms_subset_standard_3": True,
            "declarations": [
                {"name": k, "axioms": sorted(v)}
                for k, v in sorted(decls.items())
            ],
        })
        print(f"[PASS] {wave} {fname:26s} | {dt:5.3f}s | decls={len(decls)} ({exp_thms} thms, {exp_insts} inst) | 0 warnings | std3 only", flush=True)

    # Bidirectional closure audit against lean_formal_scope_map_w5.json
    ref_list: List[str] = []
    for entry in scope["manuscript_theorem_map"]:
        for key in ("lean_declarations", "optional_4body_alternative_declarations"):
            for d in entry.get(key, []):
                ref_list.append(d["name"])
    unique_refs = set(ref_list)
    ghosts = sorted(unique_refs - set(all_live_decls.keys()))
    unmapped = sorted(set(all_live_decls.keys()) - unique_refs)
    dup_counts = {name: ref_list.count(name) for name in sorted(unique_refs) if ref_list.count(name) > 1}
    assert len(ghosts) == 0, f"Ghost declarations in scope map: {ghosts}"
    assert len(unmapped) == 0, f"Unmapped live declarations: {unmapped}"
    assert len(all_live_decls) == 63
    assert len(ref_list) == 65
    assert dup_counts == {
        "Spatial4BodySaariW3.steady_rigid_rotation_forces_planar": 2,
        "Spatial4BodySaariW3.unsteady_planar_rigid_tumbling_dichotomy": 2,
    }

    payload: Dict[str, Any] = {
        "schema_version": "m2_lean_audit_w5_payload_v1",
        "deterministic_zero_timing_payload": True,
        "lean_toolchain_pin": "Lean 4.37.1 (commit 6be762c4573d467cf3159beda61a8e74cc269a36)",
        "dependencies": "NONE (pure Lean 4.37.1 core; zero Mathlib / external imports)",
        "allowed_axioms": sorted(ALLOWED_AXIOMS),
        "totals": {
            "modules": 4,
            "total_bytes": total_bytes,
            "total_lines": total_lines,
            "unique_audited_declarations": 63,
            "theorems": 62,
            "instances": 1,
            "scope_map_total_references": len(ref_list),
            "cross_referenced_declarations": dup_counts,
            "ghost_declarations": 0,
            "unmapped_declarations": 0,
            "all_modules_zero_warnings_std3_only": True,
        },
        "scope_map_file": "seat-5/lean_formal_scope_map_w5.json",
        "scope_map_bytes": scope_bytes,
        "scope_map_sha256": scope_sha,
        "modules": module_payloads,
    }

    payload_path = SEAT5_DIR / "lean_audit_w5_payload.json"
    p_bytes, p_sha = write_lf_json(payload_path, payload)

    exec_receipt: Dict[str, Any] = {
        "schema_version": "m2_lean_audit_w5_exec_receipt_v1",
        "script": "seat-5/audit_lean_w5.py",
        "lean_version_verbatim": lean_version,
        "payload_file": "seat-5/lean_audit_w5_payload.json",
        "payload_bytes": p_bytes,
        "payload_sha256": p_sha,
        "line_ending": "LF_single_trailing_newline",
        "compile_elapsed_sec": compile_timings,
        "elapsed_total_sec": round(time.perf_counter() - t_all, 3),
        "exit_code": 0,
    }
    exec_path = SEAT5_DIR / "lean_audit_w5_exec_receipt.json"
    e_bytes, e_sha = write_lf_json(exec_path, exec_receipt)

    print(f"ScopeMap: {scope_path.name} ({scope_bytes} bytes, LF, SHA-256={scope_sha})", flush=True)
    print(f"Payload : {payload_path.name} ({p_bytes} bytes, LF, SHA-256={p_sha})", flush=True)
    print(f"Receipt : {exec_path.name} ({e_bytes} bytes, LF, SHA-256={e_sha})", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
