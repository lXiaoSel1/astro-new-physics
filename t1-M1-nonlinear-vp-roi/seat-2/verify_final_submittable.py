r"""
Final Submittable Seal Audit for M1_NL_FINAL_SUBMITTABLE.md:
  - Pure LF (\n), 0 CRLF, 0 CR
  - 0 placeholders
  - Single-paragraph Abstract <= 200 words
  - 0 prose jargon leaks (all 'seat' refs strictly inside the 5 pinned seat-5/ archive paths)
  - 0 residual overstatements ('one-line', 'once and for all', 'trivially', 'verify_certifier_primitives_w5')
  - 43/43 sequential references cited (0 uncited, 0 dangling)
  - Live disk byte-size & SHA-256 verification of all 5 pinned archive files
  - Untouched preservation of M1_NL_WAVE5_CAMERA_READY.md
"""
import hashlib
import re
from pathlib import Path


ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\t1-M1-nonlinear-vp-roi")
FIN = ROOT / "M1_NL_FINAL_SUBMITTABLE.md"
W5 = ROOT / "M1_NL_WAVE5_CAMERA_READY.md"
SEAT5 = ROOT / "seat-5"


def main():
    raw = FIN.read_bytes()
    sha = hashlib.sha256(raw).hexdigest().upper()
    crlf = raw.count(b"\r\n")
    cr = raw.count(b"\r")
    text = raw.decode("utf-8")

    errors = []
    if crlf != 0 or cr != 0:
        errors.append(f"Non-LF endings: crlf={crlf}, cr={cr}")

    hooks = re.findall(r"CERTIFICATE_HOOK|\{\{[^}]+\}\}", text, flags=re.I)
    if hooks:
        errors.append(f"Placeholders found: {hooks}")

    m = re.search(r"## Abstract\s*\n\n(.*?)\n\n---", text, flags=re.S)
    abs_text = m.group(1).strip() if m else ""
    n_words = len(abs_text.split())
    if not m or "\n\n" in abs_text or n_words > 200:
        errors.append(f"Abstract failure: words={n_words}")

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
    for pat in always_forbidden:
        hits = re.findall(pat, text, flags=re.I)
        if hits:
            errors.append(f"Jargon leak {pat}: {hits}")

    seat_hits = [m.group(0) for m in re.finditer(r"[^\s`'\"]*seat[^\s`'\"]*", text, flags=re.I)]
    allowed_prefixes = (
        "seat-5/certify_m1nl_linear_mode_w4.py",
        "seat-5/verify_certifier_primitives_final.py",
        "seat-5/m1nl_linear_mode_cert_w4_payload.json",
        "seat-5/m1nl_linear_mode_cert_w4_exec_receipt.json",
        "seat-5/verify_certifier_primitives_final_receipt.json",
    )
    bad_seat = [h for h in seat_hits if not any(h.startswith(p) for p in allowed_prefixes)]
    if bad_seat:
        errors.append(f"Unexpected 'seat' refs: {bad_seat}")

    for bad in ["one-line", "once and for all", "trivially", "verify_certifier_primitives_w5"]:
        if bad.lower() in text.lower():
            errors.append(f"Residual string present: {bad!r}")

    for good in [
        "Rigorous Two-Sided Bounds on the Radial-Orbit-Instability Threshold of the Osipkov–Merritt Plummer Sphere (PC-90440)",
        "Rigorous Existence of Exponentially Growing Radial-Orbit-Instability Modes in the Osipkov–Merritt Plummer Sphere up to $r_a = 1.03$",
        r"Introduce canonical action–angle variables $(J_r, L, L_z; \theta_r, \theta_\psi, \psi_{\mathrm{node}})$, and subsequently replace $J_r$ by $E$ using $\partial J_r / \partial E = T_r / (2\pi)$",
        "sampled high-precision containment checks",
        r"$10^{-12}$ floating-point comparison tolerance",
    ]:
        if good not in text:
            errors.append(f"Missing required final text: {good!r}")

    body, refs_sec = text.split("## References", 1)
    body_clean = re.sub(r"```.*?```", " ", body, flags=re.S)
    body_clean = re.sub(r"\$\$.*?\$\$", " ", body_clean, flags=re.S)
    body_clean = re.sub(r"\$[^\$]*\$", " ", body_clean)
    ref_nums = [int(x) for x in re.findall(r"(?m)^(\d+)\.\s", refs_sec)]
    if ref_nums != list(range(1, 44)):
        errors.append(f"Ref numbering error: {ref_nums}")
    cited = set()
    cit_pat = re.compile(r"\[(\d+(?:\s*,\s*\d+)*(?:,\s*(?:Thm|Sec|Ch|Prop|Lem|Rem|Eq|pp|p|App)[^\]]*)?)\]")
    for blk in cit_pat.findall(body_clean):
        lead = re.match(r"(\d+(?:\s*,\s*\d+)*)", blk)
        if lead:
            for num in re.findall(r"\d+", lead.group(1)):
                cited.add(int(num))
    missing = sorted(set(ref_nums) - cited)
    dangling = sorted(cited - set(ref_nums))
    if missing or dangling:
        errors.append(f"Citation mismatch: uncited={missing}, dangling={dangling}")

    for fn in [
        "certify_m1nl_linear_mode_w4.py",
        "verify_certifier_primitives_final.py",
        "m1nl_linear_mode_cert_w4_payload.json",
        "m1nl_linear_mode_cert_w4_exec_receipt.json",
        "verify_certifier_primitives_final_receipt.json",
    ]:
        fp = SEAT5 / fn
        fb = fp.read_bytes()
        fsha = hashlib.sha256(fb).hexdigest().lower()
        flen = f"{len(fb):,}"
        if fsha not in text.lower() or flen not in text:
            errors.append(f"Archive mismatch for {fn}: {flen} / {fsha}")

    w5_raw = W5.read_bytes()
    w5_sha = hashlib.sha256(w5_raw).hexdigest().upper()
    if len(w5_raw) != 135275 or w5_sha != "39514255BCAC423C42E4259DC1E4397CC7FA9C64E2023FFA06582D777D97E798":
        errors.append(f"M1_NL_WAVE5_CAMERA_READY.md modified! {len(w5_raw)} / {w5_sha}")

    print("=== FINAL SUBMITTABLE SEAL SUMMARY ===")
    print(f"Final path        : {FIN}")
    print(f"Exact byte size   : {len(raw)} bytes ({len(text.splitlines())} lines)")
    print(f"SHA-256           : {sha}")
    print(f"CRLF / CR count   : {crlf} / {cr} (pure LF)")
    print(f"Abstract words    : {n_words} (single paragraph, limit <= 200)")
    print(f"References        : 1..43 sequential, {len(cited)}/43 cited, 0 uncited, 0 dangling")
    print(f"Artifact path refs: {len(seat_hits)} (all 5 pinned seat-5 files exact byte/SHA-256 MATCH)")
    print(f"Wave-5 preserved  : {W5.name} ({len(w5_raw)} B, SHA match)")
    if errors:
        print("FAILURES:")
        for e in errors:
            print(f"  - {e}")
        raise SystemExit(1)
    print("STATUS: 100% FINAL SUBMITTABLE SEAL PASS")


if __name__ == "__main__":
    main()
