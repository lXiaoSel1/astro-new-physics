import json
import pathlib

base_b = pathlib.Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova")
b2_gpu = json.loads((base_b / "seat-2" / "round4_gpu_results.json").read_text(encoding="utf-8"))
b2_kap = json.loads((base_b / "seat-2" / "kapitza_killtest.json").read_text(encoding="utf-8"))
b4_rem = json.loads((base_b / "seat-4" / "round4_results.json").read_text(encoding="utf-8"))
b4_rec = json.loads((base_b / "seat-4" / "round4_3d_reconciliation.json").read_text(encoding="utf-8"))
b5_p1  = json.loads((base_b / "seat-5" / "round4_phase1_results.json").read_text(encoding="utf-8"))
b5_p2  = json.loads((base_b / "seat-5" / "round4_phase2_gpu_results.json").read_text(encoding="utf-8"))

print("=== 1. WHY B4 rem HAD 2.77 vs rec 2.9165 ===")
for fn in [
    base_b / "seat-4" / "round4_exact_theory_and_astro.py",
    base_b / "seat-4" / "round4_3d_reconciliation.py",
]:
    lines = fn.read_text(encoding="utf-8", errors="replace").splitlines()
    hits = [(i+1, l.strip()) for i, l in enumerate(lines) if any(w in l for w in ["2.77", "2.91", "hydro", "Q_from", "eta_Q1", "chi_Q1", "chi_from", "def "])]
    print(f"  [{fn.name}]:")
    for ln, s in hits:
        if any(w in s for w in ["2.77", "2.91", "hydro", "Q", "chi", "eta"]):
            print(f"    L{ln}: {s}")

print("\n=== 2. B2 vs B5 GPU JSON COMPARISON ===")
print("  B5 p2 keys:", list(b5_p2.keys()))
for k, v in b5_p2.items():
    if isinstance(v, dict):
        print(f"  B5[{k}] subkeys: {list(v.keys())}")
    elif isinstance(v, list):
        print(f"  B5[{k}] list len={len(v)}")

print("\n  B2 kapitza_killtest.json entries:")
for r in b2_kap:
    print("   ", {kk: r.get(kk) for kk in ["label", "f_mass", "N", "L", "dt", "use_fp64_phi", "status", "t_10x", "t_15x", "eta_cell_15x", "M_mov_15x", "max_rho"] if kk in r})

print("\n  B5 p2 test1_kapitza:")
print(json.dumps(b5_p2.get("test1_kapitza", b5_p2.get("test1_ac_kapitza", {})), indent=2)[:1800])

print("\n  B5 p2 test2_keplerian:")
print(json.dumps(b5_p2.get("test2_keplerian", b5_p2.get("test2_keplerian_kapitza", {})), indent=2)[:1000])

print("\n  B5 p2 test3_shear:")
print(json.dumps(b5_p2.get("test3_shear", b5_p2.get("test3_shear_boundary", {})), indent=2)[:1200])

print("\n  B5 p2 test4_convergence:")
print(json.dumps(b5_p2.get("test4_convergence", b5_p2.get("test4_convergence_and_brackets", {})), indent=2)[:1500])

print("\n=== 3. STALE CLAIM & PRIOR-ART AUDIT ACROSS ALL 5 REPORTS ===")
reports = [
    base_b / "seat-2" / "round4_report.md",
    base_b / "seat-4" / "round4_remediation.md",
    base_b / "seat-4" / "round4_3d_reconciliation.md",
    base_b / "seat-5" / "round4_phase1_report.md",
    base_b / "seat-5" / "round4_phase2_gpu_report.md",
]
patterns = ["Global First", "028", "099", "Braaten", "1604.00669", "17/8", "-9/8", "Eby", "1701.01476", "Lai", "Glennon", "Chaika", "2e-5", "2.10", "256.8", "rc > 1.15", "2.77", "2.9165", "5.4772"]
for rp in reports:
    txt = rp.read_text(encoding="utf-8")
    found = {p: txt.count(p) for p in patterns if txt.count(p) > 0}
    print(f"  {rp.parent.name}/{rp.name}: {found}")

print("\n=== 4. CHECK B2 PART 3 & PART 4 EXACT JSON VALUES ===")
p3 = b2_gpu["part3_convergence_ladder_thresholds"]
print("  B2 part3 keys:", list(p3.keys()))
for k, v in p3.items():
    if isinstance(v, dict):
        print(f"    part3[{k}]:", json.dumps(v)[:300])
    elif isinstance(v, list):
        print(f"    part3[{k}] len={len(v)}: sample={json.dumps(v[0])[:240]}")

p4 = b2_gpu["part4_shear_vs_compression_boundary"]
print("  B2 part4 keys:", list(p4.keys()))
for k, v in p4.items():
    if isinstance(v, list):
        print(f"    part4[{k}] len={len(v)}")
        for item in v:
            if isinstance(item, dict) and item.get("chi") in (3.5, 4.0, 4.5, 5.0):
                print("      ", {kk: item.get(kk) for kk in ["chi", "omega_z", "omega_K", "status", "outcome", "max_rho", "M_esc", "E_rem_final", "E_rem_at_off", "eta_cell_15x", "M_mov"] if kk in item})
