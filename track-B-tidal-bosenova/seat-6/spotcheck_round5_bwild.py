import json
import math
import pathlib

base_b = pathlib.Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova")

json_files = {
    "b3_r5":   base_b / "seat-3" / "round5_plasma_results.json",
    "a1_fac":  base_b / "seat-1" / "bwild_verifier" / "round5_bc_factorial.json",
    "a1_p2":   base_b / "seat-1" / "bwild_verifier" / "round5_phase2_b3_results.json",
    "b1_r5":   base_b / "seat-1" / "round5_regime_correction.json",
}

data = {}
for k, p in json_files.items():
    print(f"[FILE] {k}: exists={p.exists()}, size={p.stat().st_size if p.exists() else 0}")
    if p.exists():
        data[k] = json.loads(p.read_text(encoding="utf-8"))

print("\n=== 1. TOP-LEVEL KEYS ===")
for k, d in data.items():
    print(f"  {k}: {list(d.keys())}")

# =====================================================================
# 2. INSPECT B3 UPGRADE 2: WHY WAS rel_E_err = 4.963 & 2.656 AT ppw=48?!
# =====================================================================
b3 = data["b3_r5"]
print("\n=== 2. B3 UPGRADE 2 ENERGY & MOMENTUM AUDIT (INSPECTING 4.963 & 2.656!) ===")
for k in b3:
    if "upgrade2" in k.lower() or "u2" in k.lower() or "conserv" in k.lower():
        print(f"  key={k}:")
        print(json.dumps(b3[k], indent=2)[:2400])

# Also inspect round5_plasma_closure.py around rel_E_err definition!
b3_py = (base_b / "seat-3" / "round5_plasma_closure.py").read_text(encoding="utf-8")
print("\n=== 2B. B3 CODE FOR UPGRADE 2 CONSERVATION AUDIT ===")
for i, l in enumerate(b3_py.splitlines(), 1):
    if any(w in l for w in ["rel_E", "rel_Px", "E_err", "4.96", "E0", "audit_conserv", "run_conservation", "E_tot", "Px_"]):
        print(f"  L{i:3d}: {l.strip()[:115]}")

# =====================================================================
# 3. INSPECT B3 UPGRADE 5 EXACT UNROUNDED RATIOS (ppw=48 AND ppw=96!)
# =====================================================================
print("\n=== 3. B3 UPGRADE 5 EXACT UNROUNDED RATIOS ===")
for k in b3:
    if "upgrade5" in k.lower() or "u5" in k.lower() or "unified" in k.lower() or "sc_kg_mobile" in k.lower():
        print(f"  key={k}:")
        rows = b3[k]
        if isinstance(rows, dict):
            for sk, sv in rows.items():
                print(f"    sub={sk}: {str(sv)[:300]}")
        elif isinstance(rows, list):
            for r in rows:
                print("   ", {kk: r.get(kk) for kk in ["ppw", "pts_per_lam", "omega_c", "eta_O", "eta_X", "rel_E_err", "signed_E_err", "max_N_with_zeroed_p", "max_gauss_res"] if kk in r})

# Also check A1 phase2 Check 4 JSON!
a1p2 = data["a1_p2"]
print("\n=== 3B. A1 PHASE 2 CHECK 4 EXACT VALUES ===")
for k in a1p2:
    if "4" in k or "unified" in k.lower() or "sc_kg" in k.lower():
        print(f"  a1_p2[{k}]:", json.dumps(a1p2[k], indent=2)[:1500])

# =====================================================================
# 4. CHECK A1 PHASE 1 vs B3 UPGRADE 3 PARAMETER DIFFERENCE (343.62 vs 400.58)
# =====================================================================
print("\n=== 4. A1 PHASE 1 (343.62) vs B3 UPGRADE 3 (400.58) PARAMETER DIFF ===")
a1f = data["a1_fac"]
print("  a1_fac keys:", list(a1f.keys()))
for k in a1f:
    if "1d3v" in k.lower() or "mobile" in k.lower() or "barrier" in k.lower() or "bw6" in k.lower():
        print(f"  a1_fac[{k}]:", json.dumps(a1f[k], indent=2)[:1000])
for k in b3:
    if "upgrade3" in k.lower() or "same_grid" in k.lower():
        print(f"  b3[{k}] preview:", json.dumps(b3[k], indent=2)[:900])

# =====================================================================
# 5. CHECK B1 ROUND 5 ARITHMETIC (RICS N_cyc = f_a * tau_RICS)
# =====================================================================
print("\n=== 5. B1 ROUND 5 RICS ARITHMETIC CHECK ===")
b1 = data["b1_r5"]
print("  b1_r5 keys:", list(b1.keys()))
rows_b1 = b1.get("corrected_astro_table", b1.get("astro_cases", b1.get("regimes", [])))
if isinstance(rows_b1, list):
    for r in rows_b1[:5]:
        print("  B1 row:", {kk: r.get(kk) for kk in ["name", "f_a_MHz", "tau_RICS_s", "old_N_rad", "N_cyc_RICS_old_rad", "N_cyc_RICS_corrected", "N_cyc_corrected"] if kk in r})
else:
    print("  b1_r5 preview:", json.dumps(b1, indent=2)[:800])

# =====================================================================
# 6. CODEX SEC 2.1 BANNED / HYPERBOLIC WORD SCAN ACROSS ALL 4 REPORTS!
# =====================================================================
print("\n=== 6. CODEX SEC 2.1 BANNED / HYPERBOLIC WORD SCAN ===")
reports = [
    base_b / "seat-3" / "round5_plasma_report.md",
    base_b / "seat-1" / "bwild_verifier" / "round5_bc_factorial_report.md",
    base_b / "seat-1" / "bwild_verifier" / "round5_phase2_b3_report.md",
    base_b / "seat-1" / "round5_regime_correction.md",
]
banned = ["bulletproof", "referee-proof", "irrefutable", "permanently", "complete", "100%", "universal", "rock-solid", "killing", "unlocked", "proves", "proof", "10\\gamma", "10 \\gamma"]
for rp in reports:
    txt = rp.read_text(encoding="utf-8")
    lines = txt.splitlines()
    hits = []
    for i, line in enumerate(lines, 1):
        low = line.lower()
        for w in banned:
            if w in low:
                hits.append((i, w, line.strip()[:115]))
    print(f"  [{rp.parent.name}/{rp.name}]: {len(hits)} hits")
    for ln, w, snip in hits:
        print(f"    L{ln:3d} ({w}): {snip}")
