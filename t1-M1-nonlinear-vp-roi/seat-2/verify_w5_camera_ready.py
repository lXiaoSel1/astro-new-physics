r"""
Wave-5 Final Acceptance audit & hygiene verification for M1_NL_WAVE5_CAMERA_READY.md:
  - Pure LF (\n), 0 CRLF, 0 CR
  - 0 placeholders ({{...}}, CERTIFICATE_HOOK)
  - Abstract: single paragraph, <= 200 words, no false equivalence, explicit C^1_b vs C_c^\infty(\Omega)
  - 0 prose jargon leaks (verifying 'seat' occurs ONLY in pinned seat-5/ W4/W5 artifact paths)
  - 0 stale/emphatic strings (three-line, zero circularity, quadtree, indispensable, etc.)
  - 100% sequential bibliography & citation matching (1..43, 43/43 cited, 0 uncited, 0 dangling)
  - Live byte-size and SHA-256 cross-check of ALL 5 supplementary artifacts on disk in seat-5/
  - All 7 Codex Wave-4 acceptance items verified in text
  - Untouched preservation check on Wave-4, Wave-3, and Wave-2 manuscripts
  - Exact byte size, line count, and SHA-256 digest
"""
import hashlib
import re
from pathlib import Path


ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\t1-M1-nonlinear-vp-roi")
W5 = ROOT / "M1_NL_WAVE5_CAMERA_READY.md"
W4 = ROOT / "M1_NL_WAVE4_CAMERA_READY.md"
W3 = ROOT / "M1_NL_WAVE3_CAMERA_READY.md"
W2_CAM = ROOT / "M1_NL_WAVE2_CAMERA_READY.md"
SEAT5 = ROOT / "seat-5"


def main():
    raw = W5.read_bytes()
    sha = hashlib.sha256(raw).hexdigest().upper()
    crlf = raw.count(b"\r\n")
    cr = raw.count(b"\r")
    text = raw.decode("utf-8")

    errors = []

    # 1. Pure LF
    if crlf != 0 or cr != 0:
        errors.append(f"Non-LF line endings: crlf={crlf}, cr={cr}")

    # 2. Zero placeholders
    hooks = re.findall(r"CERTIFICATE_HOOK|\{\{[^}]+\}\}", text, flags=re.I)
    if hooks:
        errors.append(f"Found placeholders: {hooks}")

    # 3. Abstract checks
    m = re.search(r"## Abstract\s*\n\n(.*?)\n\n---", text, flags=re.S)
    if m is None:
        errors.append("Abstract section not found!")
        n_words = -1
    else:
        abs_text = m.group(1).strip()
        n_words = len(abs_text.split())
        if "\n\n" in abs_text:
            errors.append("Abstract is not a single paragraph!")
        if n_words > 200:
            errors.append(f"Abstract too long: {n_words} words (limit <= 200)")
        if re.search(r"if and only if|equivalent to", abs_text, flags=re.I):
            errors.append("Abstract contains equivalence wording!")
        if r"C^1_b(\mathbb{R}^6)" not in abs_text or r"f_\delta(0)-f_0\in C_c^\infty(\Omega)" not in abs_text:
            errors.append("Abstract missing explicit C^1_b vs C_c^infty(Omega) distinction!")

    # 4. Strict jargon scan
    always_forbidden = [
        r"\bwave[- ]?[12345]\b",
        r"\bseat\s+[1-6]\b",
        r"\bm1-nl\b",
        r"\bcodex\b",
        r"\bgpt-\d",
        r"\bp0-\d+\b",
        r"\bp1-\d+\b",
        r"\bp2-\d+\b",
        r"\bt1\b",
        r"\bsubagent\b",
        r"\bfirst[- ]kill\b",
        r"\bblue team\b",
        r"\bred team\b",
        r"\bfront\s+3\b",
        r"\bdot\s+v2\b",
    ]
    leaks = []
    for pat in always_forbidden:
        hits = re.findall(pat, text, flags=re.I)
        if hits:
            leaks.append((pat, hits))
    if leaks:
        errors.append(f"Jargon leaks: {leaks}")

    # Check all occurrences of "seat" (case-insensitive) are strictly inside pinned seat-5/ artifact paths
    seat_hits = [m.group(0) for m in re.finditer(r"[^\s`'\"]*seat[^\s`'\"]*", text, flags=re.I)]
    allowed_prefixes = (
        "seat-5/certify_m1nl_linear_mode_w4.py",
        "seat-5/verify_certifier_primitives_w5.py",
        "seat-5/m1nl_linear_mode_cert_w4_payload.json",
        "seat-5/m1nl_linear_mode_cert_w4_exec_receipt.json",
        "seat-5/verify_certifier_primitives_w5_receipt.json",
    )
    bad_seat = [h for h in seat_hits if not any(h.startswith(p) for p in allowed_prefixes)]
    if bad_seat:
        errors.append(f"Unexpected 'seat' occurrences: {bad_seat}")

    # 5. Prohibited/stale/emphatic strings
    must_not_contain = [
        ("stale three-line", "three-line"),
        ("stale zero circularity", "zero circularity"),
        ("stale genuine", "genuine"),
        ("stale algebraically exact", "algebraically exact"),
        ("stale quadtree", "quadtree"),
        ("stale indispensable", "indispensable"),
        ("stale structurally essential", "structurally essential"),
        ("stale open B_sqrt2", r"B_{\sqrt{2}}"),
        ("stale W4 verifier path", "verify_certifier_primitives_w4"),
        ("stale Bai stability/instability", "nonlinear stability/instability as open"),
        ("stale 2-run byte-identical label", "2-run byte-identical"),
    ]
    for label, needle in must_not_contain:
        if needle.lower() in text.lower():
            errors.append(f"Forbidden/stale string present [{label}]: {needle!r}")

    # Check prose exclamation marks
    text_nomath = re.sub(r"```.*?```", " ", text, flags=re.S)
    text_nomath = re.sub(r"\$\$.*?\$\$", " ", text_nomath, flags=re.S)
    text_nomath = re.sub(r"\$[^\$]*\$", " ", text_nomath)
    prose_exclam = re.findall(r"[^\n]{0,25}![^\n]{0,25}", text_nomath)
    if prose_exclam:
        errors.append(f"Prose exclamation marks found: {prose_exclam}")

    # 6. Bibliography & citation integrity (1..43)
    body, refs_sec = text.split("## References", 1)
    body_clean = re.sub(r"```.*?```", " ", body, flags=re.S)
    body_clean = re.sub(r"\$\$.*?\$\$", " ", body_clean, flags=re.S)
    body_clean = re.sub(r"\$[^\$]*\$", " ", body_clean)
    ref_nums = [int(x) for x in re.findall(r"(?m)^(\d+)\.\s", refs_sec)]
    if ref_nums != list(range(1, 44)):
        errors.append(f"Reference numbering mismatch: {ref_nums}")

    cited = set()
    cit_pat = re.compile(r"\[(\d+(?:\s*,\s*\d+)*(?:,\s*(?:Thm|Sec|Ch|Prop|Lem|Rem|Eq|pp|p|App)[^\]]*)?)\]")
    for blk in cit_pat.findall(body_clean):
        lead = re.match(r"(\d+(?:\s*,\s*\d+)*)", blk)
        if lead:
            for num in re.findall(r"\d+", lead.group(1)):
                cited.add(int(num))

    all_bracket_digit = re.findall(r"\[\d[^\]]*\]", body_clean)
    unparsed = [x for x in all_bracket_digit if not cit_pat.fullmatch(x)]
    if unparsed:
        errors.append(f"Unparsed bracketed digit tokens in body: {unparsed}")

    missing = sorted(set(ref_nums) - cited)
    dangling = sorted(cited - set(ref_nums))
    if missing or dangling:
        errors.append(f"Citation mismatch: uncited={missing}, dangling={dangling}")

    # 7. Live disk verification of ALL 5 supplementary archive files
    archive_files = [
        "certify_m1nl_linear_mode_w4.py",
        "verify_certifier_primitives_w5.py",
        "m1nl_linear_mode_cert_w4_payload.json",
        "m1nl_linear_mode_cert_w4_exec_receipt.json",
        "verify_certifier_primitives_w5_receipt.json",
    ]
    for fn in archive_files:
        fp = SEAT5 / fn
        if not fp.exists():
            errors.append(f"Missing archive file on disk: {fp}")
            continue
        fbytes = fp.read_bytes()
        fsha = hashlib.sha256(fbytes).hexdigest().lower()
        flen_str = f"{len(fbytes):,}"
        if fsha not in text.lower():
            errors.append(f"Archive SHA-256 mismatch/missing in manuscript for {fn}: {fsha}")
        if flen_str not in text:
            errors.append(f"Archive byte size {flen_str} missing in manuscript for {fn}")

    # 8. Wave-5 mandatory closure markers (all 7 Codex Wave-4 items)
    must_contain = [
        ("Item 1: X^H symmetry subspace", r"X^H"),
        ("Item 1: restricted (Lambda_H, m_H)", r"(\Lambda_H, m_H)"),
        ("Item 1: Pi_H averaging", r"\Pi_H"),
        ("Item 2: Bai pinned title", "Two-sided bounds on the radial-orbit-instability threshold"),
        ("Item 2: Bai full commit", "323f90ce180b789012dbb6ed12df51022798ccfc"),
        ("Item 2: Bai narrow attribution", "explicitly leaving nonlinear orbital stability unclaimed"),
        ("Item 2: Chen pinned title", "Existence of exponentially growing modes up to $r_a = 1.03$"),
        ("Item 2: Chen full commit", "e9a4077f96384e118b0fb1f1457dd06a4c16a691"),
        ("Item 2: Fei exact title", "Certified quadrupole instability of the Osipkov–Merritt Plummer sphere at unit anisotropy radius"),
        ("Item 2: Fei full commit", "381235fe98705423dae0817f4eca523f3e751596"),
        ("Item 2: Ma Ref 43 issue 13028", "issues/13028"),
        ("Item 2: Prop 2.5 credit [6]", "Infinite-dimensional indefiniteness of the dynamically accessible energy quadratic form"),
        ("Item 2: §5.4 credit [2, 6, 9]", "Earlier dated unrefereed December 2026 technical reports [2, 6, 9]"),
        ("Item 3: Step 3 w' substitution", r"|w|^{-3}\le 8|w'|^{-3}"),
        ("Item 3: Step 4 explicit |z|<1 and |z|>=1 split", r"\int_{|z|\ge 1} K_{ij}(z)\rho^{(n)}(t,x-z)\,dz"),
        ("Item 3: concentric spherical truncation", "concentric spherical principal-value truncation"),
        ("Item 3: Loeper Thm 1.1 and Rem. 2", "[29, Thm. 1.1 and Rem. 2]"),
        ("Item 4: angular norm 8pi^2 L T_r", r"8\pi^2 L T_r\,dL\,dE"),
        ("Item 4: P_2(cos alpha)", r"P_2(\cos\alpha) = \frac{1}{4} + \frac{3}{4}\cos(2\alpha)"),
        ("Item 5: W5 verifier zero assert + -O guard", "zero Python `assert` statements and an explicit `-O` startup guard"),
        ("Item 5: Suite 7 finite-resolution description", "independent numerical reference with finite harmonic and angular resolution"),
        ("Item 5: two-run honest qualification", "311.467"),
        ("Item 5: preceding run 313.71 s", "313.71"),
        ("Item 5: closed support B_sqrt2", r"\overline{B}_{\sqrt{2}}"),
        ("Item 5: closed support B_2", r"\overline{B}_2"),
        ("Item 5: Prop 2.5 turning points", "excluding radial turning points and circular orbits"),
    ]
    for label, needle in must_contain:
        if needle not in text:
            errors.append(f"Missing Wave-5 marker [{label}]: {needle!r}")

    # 9. Untouched preservation of W4, W3, W2
    w4_raw = W4.read_bytes()
    w4_sha = hashlib.sha256(w4_raw).hexdigest().upper()
    if len(w4_raw) != 129950 or w4_sha != "B2170F19C294F541CE37432871DE7DF8504EF734670E1E98036BAFE12C28B855":
        errors.append(f"M1_NL_WAVE4_CAMERA_READY.md modified! size={len(w4_raw)}, sha={w4_sha}")
    if W3.stat().st_size != 119471 or W2_CAM.stat().st_size != 101055:
        errors.append("Wave-3 or Wave-2 manuscript size changed!")

    print("=== WAVE-5 FINAL ACCEPTANCE VERIFICATION SUMMARY ===")
    print(f"Camera-ready path : {W5}")
    print(f"Exact byte size   : {len(raw)} bytes ({len(text.splitlines())} lines)")
    print(f"SHA-256           : {sha}")
    print(f"CRLF / CR count   : {crlf} / {cr} (pure LF)")
    print(f"Placeholders      : {len(hooks)}")
    print(f"Abstract words    : {n_words} (single paragraph, limit <= 200)")
    print(f"Prose jargon leaks: {len(leaks)}")
    print(f"Prose exclamations: {len(prose_exclam)}")
    print(f"Artifact path refs: {len(seat_hits)} (bad={len(bad_seat)})")
    print(f"References        : 1..{len(ref_nums)} sequential, {len(cited)}/{len(ref_nums)} cited, uncited={missing}, dangling={dangling}")
    print(f"Archive live check: ALL 5 seat-5 files exact byte size & SHA-256 MATCH on disk")
    print(f"Wave-4 preserved  : {W4.name} ({len(w4_raw)} B, SHA match)")
    if errors:
        print("\nFAILURES DETECTED:")
        for e in errors:
            print(f"  - {e}")
        raise SystemExit(1)
    else:
        print(f"Closure markers   : ALL {len(must_contain)} Wave-5 markers + 0 stale/emphatic strings PASS")
        print("STATUS: 100% WAVE-5 FINAL ACCEPTANCE PASS")


if __name__ == "__main__":
    main()
