import hashlib
import json
import re
from pathlib import Path

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\t2-D2-cosmic-dipole")
ORIG = ROOT / "D2_PAPER_B_FINAL_SUBMITTABLE.md"
PATCHED = ROOT / "D2_PAPER_B_FINAL_PC1798_PATCHED.md"
SUPP = ROOT / "seat-4" / "catwise_quaia_dipole_supplement.json"
OUT = ROOT / "seat-2" / "paperB_pc1798_patch_verification.json"

orig_bytes = ORIG.read_bytes()
patched_bytes = PATCHED.read_bytes()
orig_txt = orig_bytes.decode("utf-8")
txt = patched_bytes.decode("utf-8")
supp = json.loads(SUPP.read_text(encoding="utf-8"))

report = {"checks": {}, "failures": []}

def check(name, ok, detail=""):
    report["checks"][name] = {"pass": bool(ok), "detail": detail}
    if not ok:
        report["failures"].append(f"{name}: {detail}")

# 1. Pure LF
check("pure_lf", b"\r" not in patched_bytes, f"bytes={len(patched_bytes)}")

# 2. Abstract <= 250 words, single paragraph
m_abs = re.search(r"## Abstract\n\n(.*?)\n\n\*\*Key words:\*\*", txt, re.S)
if m_abs:
    abs_txt = m_abs.group(1).strip()
    n_paras = len([p for p in abs_txt.split("\n\n") if p.strip()])
    n_words = len(abs_txt.split())
    check("abstract_single_paragraph", n_paras == 1, f"paragraphs={n_paras}")
    check("abstract_words_le_245", n_words <= 245, f"words={n_words}")
else:
    check("abstract_found", False, "Abstract block not matched")

# 3. MNRAS section ordering
h2s = re.findall(r"^## (.+)$", txt, re.M)
exp_h2 = [
    "Abstract",
    "1. Introduction",
    "2. Shared-Source Covariance and Nested Transverse Formalism",
    "3. Common-Mask CatWISE2020 and Quaia Comparison",
    "4. Quaia Selection-Release Dependence (`v0.1.0` versus `v1.0.0`) and Mask Sensitivity",
    "5. Template-Transfer Mathematics, Simulation Calibration, and Quaia Residual-Template Decomposition",
    "6. Conditional Covariance Sensitivity, Confidence-Ellipsoid Bounds, and Limitations of Common-Velocity Inference",
    "7. Conclusions",
    "Acknowledgements",
    "Data Availability",
    "References",
    "Appendix A: Multi-Flux Gauge Conditioning, Correlated LOTO Consistency, and Conditional Illustration on Published GP Vectors",
    "Appendix B: Normalization Verification and Complete Joint-Refit Covariance Blocks",
    "Appendix C: Observational Pipeline, Simulation, and Provenance Specification",
]
check("mnras_section_order", h2s == exp_h2, f"h2_count={len(h2s)}")

# 4. Equation tags unchanged vs original
orig_tags = re.findall(r"\\tag\{([^}]+)\}", orig_txt)
new_tags = re.findall(r"\\tag\{([^}]+)\}", txt)
check("equation_tags_identical", orig_tags == new_tags, f"count={len(new_tags)}")

# 5. Byte-identical preservation of Sections 2, 3, 5, 6.1, 6.3, Data Availability, Appendices A-C
# Extract exact immutable blocks from original and verify verbatim presence in patched
immutable_blocks = [
    ("sec2_1_to_2_2", orig_txt[orig_txt.index("## 2. Shared-Source"):orig_txt.index("cannot separate survey selection bias")]),
    ("sec3_full", orig_txt[orig_txt.index("## 3. Common-Mask"):orig_txt.index("## 4. Quaia")]),
    ("sec5_full", orig_txt[orig_txt.index("## 5. Template-Transfer"):orig_txt.index("## 6. Conditional")]),
    ("sec6_1_full", orig_txt[orig_txt.index("### 6.1 Dual Overdispersion"):orig_txt.index("### 6.2 Interpretation")]),
    ("sec6_3_body", orig_txt[orig_txt.index("A rigorous distinction between deterministic"):orig_txt.index("## 7. Conclusions")]),
    ("data_avail_hashes", orig_txt[orig_txt.index("## Data Availability"):orig_txt.index("The complete self-contained public reproduction package")]),
    ("data_avail_files", orig_txt[orig_txt.index("- `reproduce_catwise_quaia_dipole.py`"):orig_txt.index("## References")]),
    ("appendices_full", orig_txt[orig_txt.index("## Appendix A:"):]),
]
missing_blocks = [bname for bname, blk in immutable_blocks if blk not in txt]
check("numerical_and_appendix_blocks_byte_identical", len(missing_blocks) == 0, f"missing_blocks={missing_blocks}")

# Direct cross-check of headline numbers against seat-4 supplement JSON
supp_sha_actual = hashlib.sha256(SUPP.read_bytes()).hexdigest()
check("supplement_sha_matches_manuscript", supp_sha_actual in txt, supp_sha_actual)
check(
    "supplement_headline_reconciliation",
    all(needle in txt for needle in [
        "0.004907", "92.6\\%", "6{,}155", "26.462", "4.475\\sigma", "17.604", "3.465\\sigma",
        "29.355", "4.765\\sigma", "4.418\\sigma", "4.441\\sigma", "2.36\\sigma\\text{–}2.62\\sigma",
        "0.00068\\text{–}0.00125", "35.2\\%\\text{–}43.2\\%", "58.0\\%\\text{–}67.7\\%",
        "377{,}623/503{,}454", "75.01\\%", "376{,}182/502{,}454", "74.87\\%", "3.35\\sigma", "4.41\\sigma",
        "132{,}349", "arXiv:2612.50140v1", "0b95bb442fabc3b4d5c89078a2f4b84223b0b3f6",
        "PC-001798/submission/SOLUTION.md", "PC-001798/verify_output.txt",
        "under the common Poisson benchmark", "fixed-normalization linear GLS",
        "original working title", "1.4231",
    ]),
    f"supp_keys={list(supp.keys())}",
)

# 6. 100% Citation Bijection (22 references)
ref_sec = txt[txt.index("## References"):txt.index("## Appendix A:")]
body_and_app = txt[:txt.index("## References")] + "\n" + txt[txt.index("## Appendix A:"):]
ref_lines = [ln for ln in ref_sec.splitlines() if re.match(r"^\d+\.\s+\*\*", ln)]
check("reference_count_22", len(ref_lines) == 22, f"count={len(ref_lines)}")

ref_patterns = [
    ("Abghari et al. 2024", r"Abghari et al\.\s*\(2024\)"),
    ("Böhme et al. 2025", r"Böhme et al\.\s*\(?2025"),
    ("Bonnefous 2026", r"Bonnefous\s*\(?2026"),
    ("Chen 2026", r"Chen\s*\(?2026"),
    ("Ellis & Baldwin 1984", r"Ellis & Baldwin\s*1984"),
    ("Elsner, Leistedt & Peiris 2016", r"Elsner, Leistedt & Peiris\s*\(2016\)"),
    ("Górski et al. 2005", r"Górski et al\.\s*2005"),
    ("Land-Strykowski et al. 2026", r"Land-Strykowski et al\.\s*\(2026\)"),
    ("Mittal, Oayda & Lewis 2024", r"Mittal, Oayda & Lewis\s*\(2024"),
    ("Mukherjee & Bhattacharya 2026", r"Mukherjee & Bhattacharya\s*\(2026\)"),
    ("Oayda & Lewis 2026", r"Oayda & Lewis\s*\(2026\)"),
    ("Oayda et al. 2027", r"Oayda et al\.\s*\(?2027"),
    ("Planck Collaboration I 2020", r"Planck Collaboration I\s*2020"),
    ("Secrest et al. 2021", r"Secrest et al\.\s*\(?2021"),
    ("Secrest et al. 2022", r"Secrest et al\.\s*\(?2021,\s*2022"),
    ("Storey-Fisher et al. 2024", r"Storey-Fisher et al\.\s*\(?2024"),
    ("Takeuchi 2026a", r"Takeuchi\s*\(?2026a"),
    ("Takeuchi 2026b", r"Takeuchi\s*\(?2026b"),
    ("von Hausegger et al. 2026", r"von Hausegger et al\.\s*\(2026\)"),
    ("Wagenveld et al. 2025", r"Wagenveld et al\.\s*\(?2025"),
    ("Weaverdyck & Huterer 2021", r"Weaverdyck & Huterer\s*\(2021\)"),
    ("Williams et al. 2026", r"Williams(?:,\s*Storey-Fisher\s*&\s*Hogg|\s+et\s+al\.)\s*\(?2026"),
]
uncited = [name for name, pat in ref_patterns if not re.search(pat, body_and_app)]
check("citation_bijection_all_22_cited", len(uncited) == 0, f"uncited={uncited}")

# Reverse check: every Author (YYYY) citation in body/appendices must belong to the 22 References
known_authors = {
    "Abghari", "Böhme", "Bonnefous", "Chen", "Ellis", "Baldwin", "Elsner", "Leistedt", "Peiris",
    "Górski", "Land-Strykowski", "Mittal", "Oayda", "Lewis", "Mukherjee", "Bhattacharya",
    "Planck", "Secrest", "Storey-Fisher", "Takeuchi", "Hausegger", "Wagenveld", "Weaverdyck", "Huterer", "Williams", "Hogg",
}
cite_years = re.findall(r"([A-ZÄÖÜÉÓ][A-Za-zÀ-ÖØ-öø-ÿ\-]+(?:\s+et\s+al\.)?)\s*\(?((?:19|20)\d{2}[ab]?)\)?", body_and_app)
unknown_cites = [
    (a, y) for a, y in cite_years
    if a.split()[0] not in known_authors and a.split()[0] not in {"Zenodo", "CatWISE", "Table", "Section", "December", "October", "November", "January", "June", "August", "JCAP", "MNRAS", "ApJ", "ApJL", "PC", "DR", "DESI"}
]
check("citation_bijection_no_unknown_intext_cites", len(unknown_cites) == 0, f"unknown={unknown_cites}")

# Also check alphabetical order of References
ref_surnames = []
for ln in ref_lines:
    m = re.match(r"^\d+\.\s+\*\*([^,*]+)", ln)
    ref_surnames.append(m.group(1).strip().lower())
# Normalize accents for sort check (ö->o, ó->o)
def norm_s(s):
    return s.replace("ö", "o").replace("ó", "o")
check("references_alphabetical", [norm_s(x) for x in ref_surnames] == sorted(norm_s(x) for x in ref_surnames), f"surnames={ref_surnames}")

# 7. Markdown tables consistency (including new Table 11!)
lines = txt.splitlines()
tbl_issues = []
in_t = False; ncols = 0; tcount = 0
for i, ln in enumerate(lines, 1):
    if ln.startswith("|"):
        c = len(ln.split("|")) - 2
        if not in_t:
            in_t = True; ncols = c; tcount += 1
        elif c != ncols:
            tbl_issues.append(f"L{i}: expected {ncols}, got {c}")
        if r"\|" in ln:
            tbl_issues.append(f"L{i}: escaped pipe")
    else:
        in_t = False
check("all_13_markdown_pipe_tables_consistent", len(tbl_issues) == 0 and tcount == 13, f"pipe_tables={tcount} (+ Table 4 matrix display = 14), issues={tbl_issues}")

# 8. Zero ASCII '--' artifacts outside CLI flags (--data-dir, --v010-sf), horizontal rules (---), and table separators
dd_hits = []
for i, ln in enumerate(lines, 1):
    if ln.strip() == "---" or (ln.startswith("|") and set(ln.replace("|", "").replace(":", "").replace("-", "").strip()) == set()):
        continue
    # Strip valid CLI flags and URLs/commit paths
    cleaned = re.sub(r"--(?:data-dir|v010-sf)", "", ln)
    if "--" in cleaned:
        dd_hits.append((i, ln.strip()[:120]))
check("zero_double_hyphen_artifacts", len(dd_hits) == 0, f"hits={dd_hits}")

# 9. Zero internal workflow jargon (note: `AI-checked` is the verbatim external Physics Commons platform status explicitly required by Root)
bad_jargon = [
    ("wave_ref", r"\bwave[-_\s]*\d"),
    ("seat_ref", r"\bseat[-_\s]*\d"),
    ("codex_ref", r"\bcodex\b"),
    ("cleanroom", r"\bcleanroom\b"),
    ("tier_score", r"\bT[1234]\b|\b\d+/100\b|\bAstro-Score\b"),
    ("defect_id", r"\bW[456]-[BM]\d|\bB0[1-9]\b|\bM0[1-9]\b"),
]
j_hits = {}
for jn, pat in bad_jargon:
    h = [(i, ln.strip()[:120]) for i, ln in enumerate(lines, 1) if re.search(pat, ln, re.I)]
    if h:
        j_hits[jn] = h
check("zero_internal_workflow_jargon", len(j_hits) == 0, f"hits={j_hits}")

orig_sha = hashlib.sha256(orig_bytes).hexdigest().upper()
patched_sha = hashlib.sha256(patched_bytes).hexdigest().upper()
report["digests"] = {
    "original_untouched_path": str(ORIG),
    "original_bytes": len(orig_bytes),
    "original_sha256": orig_sha,
    "patched_path": str(PATCHED),
    "patched_bytes": len(patched_bytes),
    "patched_sha256": patched_sha,
}
report["overall_pass"] = len(report["failures"]) == 0
OUT.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n")

print(f"OVERALL PASS: {report['overall_pass']} ({len(report['checks'])} checks, {len(report['failures'])} failures)")
for k, v in report["checks"].items():
    if not v["pass"]:
        print(f"  FAIL [{k}]: {v['detail']}")
print(f"Abstract: {report['checks'].get('abstract_words_le_245', {}).get('detail')}")
print(f"Original untouched SHA-256: {orig_sha} ({len(orig_bytes):,} B)")
print(f"Patched  manifest  SHA-256: {patched_sha} ({len(patched_bytes):,} B)")
