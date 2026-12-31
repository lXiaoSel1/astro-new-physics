import json
import math
import pathlib
import numpy as np
from scipy.integrate import solve_ivp, quad

base_b = pathlib.Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova")

json_files = {
    "b2_r5":   base_b / "seat-2" / "round5_gpu_results.json",
    "b4_r5":   base_b / "seat-4" / "round5_results.json",
    "b4_add":  base_b / "seat-4" / "round5_high_nu_floquet_addendum.json",
    "b5_p1":   base_b / "seat-5" / "round5_phase1_erratum.json",
    "b5_p2":   base_b / "seat-5" / "round5_phase2_gpu_results.json",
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
# 2. FIRST-PRINCIPLES MATHIEU a=0 FLOQUET EXPANSION CHECK (25/128?)
#    u''(tau) - 2*q*cos(2*tau)*u(tau) = 0, period pi.
#    Floquet multiplier trace Tr(M) = 2 cos(pi * beta).
#    In t-units (tau = nu*t/2): omega_Fl = (nu/2) * beta.
#    Kapitza limit: beta_Kap = q / sqrt(2) -> omega_Kap = (nu/(2*sqrt(2))) * q.
#    Expand beta(q) = (q/sqrt(2)) * (1 + c2 * q^2 + O(q^4))!
# =====================================================================
print("\n=== 2. FIRST-PRINCIPLES MATHIEU a=0 EXACT COEFFICIENT CHECK ===")
def mathieu_beta(q):
    def rhs(tau, y):
        # y = [u1, u1', u2, u2']
        c = 2.0 * q * math.cos(2.0 * tau)
        return [y[1], c * y[0], y[3], c * y[2]]
    sol = solve_ivp(rhs, [0.0, math.pi], [1.0, 0.0, 0.0, 1.0],
                    method="DOP853", rtol=1e-13, atol=1e-15)
    tr = sol.y[0, -1] + sol.y[3, -1]
    beta = math.acos(max(-1.0, min(1.0, 0.5 * tr))) / math.pi
    return beta

for q in [0.01, 0.02, 0.05, 0.1, 0.1338, 0.2973, 0.6082]:
    b = mathieu_beta(q)
    b_kap = q / math.sqrt(2.0)
    rel = (b - b_kap) / b_kap
    c2_eff = rel / (q * q)
    print(f"  q={q:7.4f}: beta={b:.10f}, rel={rel:+.8e}, rel/q^2={c2_eff:.8f} (25/128={25/128:.8f})")

# =====================================================================
# 3. EXACT B2 vs B4 vs B5 NUMERICAL CONSISTENCY CHECKS
# =====================================================================
print("\n=== 3. B2 ROUND 5 JSON DETAILS ===")
b2 = data["b2_r5"]
for k, v in b2.items():
    if isinstance(v, dict):
        print(f"  b2[{k}]: {list(v.keys())[:12]}")
    elif isinstance(v, list):
        print(f"  b2[{k}]: list(len={len(v)})")
    else:
        print(f"  b2[{k}]: {v}")

print("\n=== 4. B5 PHASE 2 GPU JSON DETAILS ===")
b5p2 = data["b5_p2"]
for k, v in b5p2.items():
    if isinstance(v, dict):
        print(f"  b5p2[{k}]: {list(v.keys())[:12]}")
    else:
        print(f"  b5p2[{k}]: {v}")

# Compare B2 vs B5 exact numbers for Check 1A, 1B, 2, 3, 4
print("\n=== 5. B2 vs B5 EXACT SIDE-BY-SIDE NUMBERS ===")
# Inspect B5 check1, check2, check3, check4
for ck in ["check1_160_and_phase", "check2_matched_dx", "check3_kapitza_scaling", "check4_recount_and_chi"]:
    if ck in b5p2:
        print(f"  [B5 {ck}]:", json.dumps(b5p2[ck], indent=2)[:1200])

# Inspect B2 high-nu and frequency scaling ramp type!
print("\n=== 6. CHECK RAMP TYPE IN B2 FREQUENCY SCALING & B2 vs B4 KAPPA_POND ===")
for k in b2:
    if any(w in k.lower() for w in ["freq", "scal", "high", "kap", "pon", "part", "160"]):
        s = json.dumps(b2[k])
        print(f"  b2[{k}] preview: {s[:500]}")

# Check B4 round5_results.json QCD and ALP numbers
b4 = data["b4_r5"]
print("\n=== 7. B4 ROUND 5 JSON AUDIT ===")
for k, v in b4.items():
    if isinstance(v, dict):
        print(f"  b4[{k}]: {list(v.keys())[:12]}")
if "module3_astro" in b4:
    m3 = b4["module3_astro"]
    print("  module3_astro keys:", list(m3.keys()))
    for subk in ["qcd_10uev_thresholds", "counterexample_B5", "grid_size"]:
        if subk in m3:
            print(f"    {subk}: {m3[subk]}")

# Check B4 Phase 1 kappa_pond vs B2/B4-addendum kappa_pond
print("\n=== 8. KAPPA_POND RECONCILIATION (B4 R5 vs B2/B4-ADD/B5) ===")
wQ_b2 = 3.01400
nu22 = 2.2 * wQ_b2
# Check what Om_s gives kappa_pond = 1.008220 vs 1.009521
om_s_1 = math.sqrt(1.008220 * nu22) / 3.2
om_s_2 = math.sqrt(1.009521 * nu22) / 3.2
print(f"  kappa=1.008220 -> Om0={math.sqrt(1.008220*nu22):.6f}, Om_s={om_s_1:.6f}, 3*k^2={3*1.008220**2:.6f}")
print(f"  kappa=1.009521 -> Om0={math.sqrt(1.009521*nu22):.6f}, Om_s={om_s_2:.6f}, 3*k^2={3*1.009521**2:.6f}")
print(f"  rel diff in kappa_pond = {(1.009521 - 1.008220)/1.008220*100:.4f}%")

# Check B5 Phase 1 Table 2.2 dx = 2L/N vs L/N discrepancy!
print("\n=== 9. B5 PHASE 1 ERRATUM GRID/TAIL AUDIT ===")
b5p1 = data["b5_p1"]
for k, v in b5p1.items():
    if isinstance(v, dict):
        print(f"  b5p1[{k}]: {list(v.keys())[:10]}")
if "preflight_grid_budget" in b5p1:
    print("  preflight_grid_budget:", b5p1["preflight_grid_budget"][:3])

# =====================================================================
# 10. HYPERBOLIC / BANNED WORD AUDIT ACROSS ALL 5 ROUND-5 REPORTS!
#     Codex Sec 2.1 line 84: "bulletproof", "referee-proof", "complete",
#     "irrefutable", "permanently" + extra hype terms!
# =====================================================================
print("\n=== 10. CODEX SEC 2.1 BANNED / HYPERBOLIC WORD SCAN ===")
reports = [
    base_b / "seat-2" / "round5_report.md",
    base_b / "seat-4" / "round5_remediation.md",
    base_b / "seat-4" / "round5_high_nu_floquet_addendum.md",
    base_b / "seat-5" / "round5_phase1_erratum.md",
    base_b / "seat-5" / "round5_phase2_gpu_report.md",
]
banned = ["bulletproof", "referee-proof", "irrefutable", "permanently", "complete", "100%", "universal", "first-principles proof", "global first", "proves", "proof"]
for rp in reports:
    txt = rp.read_text(encoding="utf-8")
    lines = txt.splitlines()
    hits = []
    for i, line in enumerate(lines, 1):
        low = line.lower()
        for w in banned:
            if w in low:
                hits.append((i, w, line.strip()[:110]))
    print(f"  [{rp.parent.name}/{rp.name}]: {len(hits)} hits")
    for ln, w, snip in hits:
        print(f"    L{ln:3d} ({w}): {snip}")
