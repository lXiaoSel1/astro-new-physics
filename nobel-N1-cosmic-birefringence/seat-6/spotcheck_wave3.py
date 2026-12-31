#!/usr/bin/env python3
"""
Seat N1-6 Independent Wave-3 Forensic Spot-Check Script
Strictly read-only on seats 1..5 and data/; writes output only to seat-6/spotcheck_wave3.json.
CPU-only, OMP/MKL/OPENBLAS/NUMEXPR=2, RAM < 1 GB.
"""
import hashlib
import json
import re
from pathlib import Path

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence")
OUT_JSON = ROOT / "seat-6" / "spotcheck_wave3.json"

TARGETS = {
    "seat6_wave1_rubric": ROOT / "seat-6" / "baseline_rubric_and_priority.md",
    "seat6_wave2_audit": ROOT / "seat-6" / "final_n1_pre_codex_audit.md",
    "data_manifest": ROOT / "data" / "manifest.json",
    "seat1_w3_md": ROOT / "seat-1" / "wave3_repro_and_acl_fix.md",
    "seat2_w3_md": ROOT / "seat-2" / "wave3_closeout_report.md",
    "seat2_w3_json": ROOT / "seat-2" / "wave3_closeout_results.json",
    "seat2_w3_spec": ROOT / "seat-2" / "wave3_common_spec.json",
    "seat3_w3_md": ROOT / "seat-3" / "wave3_closeout_report.md",
    "seat3_w3_json": ROOT / "seat-3" / "wave3_closeout_results.json",
    "seat4_w3_md": ROOT / "seat-4" / "wave3_redteam_report.md",
    "seat4_w3_json": ROOT / "seat-4" / "wave3_redteam_results.json",
    "seat5_w3_md": ROOT / "seat-5" / "wave3_verification_report.md",
    "seat5_w3_json": ROOT / "seat-5" / "wave3_verification_results.json",
}

EXPECTED_PREFIXES = {
    "seat6_wave1_rubric": "74fb36f90156ec43",
    "data_manifest": "831c5695",
    "seat1_w3_md": "ae13d51f",
    "seat2_w3_md": "c53aa64f",
    "seat2_w3_json": "9cd0e81f",
    "seat2_w3_spec": "c78b9850",
    "seat3_w3_md": "7de11345",
    "seat3_w3_json": "f1267ce6",
    "seat4_w3_md": "78ce48d1",
    "seat4_w3_json": "e11ca7ac",
    "seat5_w3_md": "9bbbae8c",
    "seat5_w3_json": "089ab5a2",
}

BANNED_HYPE_PATTERNS = [
    r"\bbulletproof\b",
    r"\breferee-proof\b",
    r"\birrefutable\b",
    r"\bNobel discovery\b",
    r"\bdefinitive proof\b",
    r"\bglobal first\b",
]

RETIRED_CLAIM_PATTERNS = [
    r"0\.25\s*(?:°|\\circ|\^\{\\circ\}|deg)\s*(?:±|\\pm)\s*0\.11",
    r"1\.8\s*[–\-]\s*2\.6\s*(?:σ|\\sigma)",
    r"k_?\{?Hartlap\}?\s*=\s*1\.17",
    r"1\.06546",
    r"0\.295\s*(?:σ|\\sigma)",
    r"smooth-foreground immunity",
    r"unconditional BIC reversal",
    r"exact [ŠS]id[áa]k",
    r"CONDITIONAL[- ]PASS",
]


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def scan_text(path: Path, patterns: list[str]) -> list[dict]:
    txt = path.read_text(encoding="utf-8", errors="replace")
    hits = []
    for idx, line in enumerate(txt.splitlines(), start=1):
        for pat in patterns:
            if re.search(pat, line, flags=re.IGNORECASE):
                hits.append({"line": idx, "pattern": pat, "snippet": line.strip()[:180]})
    return hits


def main() -> None:
    # Auto-detect npz in seat-2
    for npz in sorted((ROOT / "seat-2").glob("wave3*.npz")):
        TARGETS["seat2_w3_npz"] = npz
        EXPECTED_PREFIXES["seat2_w3_npz"] = "b6ba8e70"

    report = {
        "hashes": {},
        "strict_json": {},
        "hype_hits_w3_md": {},
        "retired_claim_context_w3_md": {},
        "synthesis_files": [],
        "cross_seat_checks": {},
    }

    for key, path in TARGETS.items():
        exists = path.exists()
        digest = sha256_file(path) if exists else None
        exp = EXPECTED_PREFIXES.get(key)
        report["hashes"][key] = {
            "path": str(path),
            "exists": exists,
            "size_bytes": path.stat().st_size if exists else None,
            "sha256": digest,
            "expected_prefix": exp,
            "prefix_match": (digest.startswith(exp) if (digest and exp) else None),
        }

    parsed = {}
    for key in ("data_manifest", "seat2_w3_json", "seat2_w3_spec", "seat3_w3_json", "seat4_w3_json", "seat5_w3_json"):
        p = TARGETS[key]
        with p.open("r", encoding="utf-8") as f:
            parsed[key] = json.load(
                f,
                parse_constant=lambda x: (_ for _ in ()).throw(ValueError(f"Non-RFC8259: {x}")),
            )
        report["strict_json"][key] = True

    for key in ("seat1_w3_md", "seat2_w3_md", "seat3_w3_md", "seat4_w3_md", "seat5_w3_md"):
        report["hype_hits_w3_md"][key] = scan_text(TARGETS[key], BANNED_HYPE_PATTERNS)
        report["retired_claim_context_w3_md"][key] = scan_text(TARGETS[key], RETIRED_CLAIM_PATTERNS)

    syn_dir = ROOT / "synthesis"
    for f in sorted(syn_dir.iterdir()):
        if f.is_file():
            report["synthesis_files"].append(
                {"name": f.name, "size_bytes": f.stat().st_size, "sha256": sha256_file(f)}
            )

    s2 = parsed["seat2_w3_json"]
    s3 = parsed["seat3_w3_json"]
    s4 = parsed["seat4_w3_json"]
    s5 = parsed["seat5_w3_json"]

    # Deep cross-seat checks
    # 1. Inspect Seat 2 vs Seat 4 ACT Bayes Factor (3.81 vs 3.9665)
    s2_p11 = s2.get("P1_1_act_bf_and_cut", s2.get("p1_1", {}))
    s4_p11 = s4.get("P1_1_act_bf_and_joint", s4.get("p1_1", {}))
    report["cross_seat_checks"]["s2_top_keys"] = list(s2.keys())
    report["cross_seat_checks"]["s3_top_keys"] = list(s3.keys())
    report["cross_seat_checks"]["s4_top_keys"] = list(s4.keys())
    report["cross_seat_checks"]["s5_top_keys"] = list(s5.keys())

    # Print exact keys & key sub-tables
    print("=== TOP KEYS ===")
    print("S2:", list(s2.keys()))
    print("S3:", list(s3.keys()))
    print("S4:", list(s4.keys()))
    print("S5:", list(s5.keys()))

    # Find Bayes factor & MC coverage in S2
    for k, v in s2.items():
        if any(tok in k.lower() for tok in ("p1_1", "bayes", "bf", "p1_3", "mc", "cov", "p1_6", "loll")):
            print(f"\n--- S2[{k}] ---")
            s = json.dumps(v, indent=2)
            print(s[:2200] + ("..." if len(s) > 2200 else ""))

    for k, v in s4.items():
        if any(tok in k.lower() for tok in ("p1_1", "bic", "bf", "joint", "act", "w2_7", "ce_1b")):
            print(f"\n--- S4[{k}] ---")
            s = json.dumps(v, indent=2)
            print(s[:1800] + ("..." if len(s) > 1800 else ""))

    for k, v in s5.items():
        if any(tok in k.lower() for tok in ("gate", "p1_", "verdict", "summary", "transcrip", "ce_w2")):
            print(f"\n--- S5[{k}] ---")
            s = json.dumps(v, indent=2)
            print(s[:2000] + ("..." if len(s) > 2000 else ""))

    # Verify manifest file count and zero stale 0.19%
    man_text = TARGETS["data_manifest"].read_text(encoding="utf-8")
    report["cross_seat_checks"]["manifest_files"] = len(parsed["data_manifest"].get("files", []))
    report["cross_seat_checks"]["manifest_schema"] = parsed["data_manifest"].get("schema_version")
    report["cross_seat_checks"]["manifest_has_stale_019"] = ("0.19%" in man_text)
    report["cross_seat_checks"]["all_expected_hashes_match"] = all(
        v["prefix_match"] for v in report["hashes"].values() if v["expected_prefix"] is not None
    )

    OUT_JSON.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
    print("\nALL EXPECTED HASHES MATCH:", report["cross_seat_checks"]["all_expected_hashes_match"])
    print("SEAT2 NPZ:", report["hashes"].get("seat2_w3_npz"))


if __name__ == "__main__":
    main()
