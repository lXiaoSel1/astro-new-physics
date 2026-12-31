import json
import pathlib

base_b = pathlib.Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova")
b2_gpu = json.loads((base_b / "seat-2" / "round4_gpu_results.json").read_text(encoding="utf-8"))
b4_rec = json.loads((base_b / "seat-4" / "round4_3d_reconciliation.json").read_text(encoding="utf-8"))

print("=== B2 PART 2 KEPLERIAN ALL 27 RUNS AUDIT ===")
p2 = b2_gpu["part2_physical_keplerian_unbinding"]
print("Keys:", list(p2.keys()))
total = 0
max_qm = 0.0
bad_qm = 0
for k, v in p2.items():
    if isinstance(v, list):
        print(f"  [{k}] count={len(v)}")
        for r in v:
            total += 1
            qm = r.get("q_m", r.get("q_m_actual", r.get("qm", None)))
            if qm is not None:
                max_qm = max(max_qm, float(qm))
                if float(qm) > 1.0 + 1e-12:
                    bad_qm += 1
        sample_keys = list(v[0].keys()) if v else []
        outcomes = {}
        for r in v:
            o = r.get("outcome")
            outcomes[o] = outcomes.get(o, 0) + 1
        print(f"    sample keys: {sample_keys[:12]}")
        print(f"    outcomes: {outcomes}")
print(f"TOTAL Keplerian runs={total}, max q_m={max_qm}, violations(q_m>1)={bad_qm}")

print("\n=== B4 3D RECONCILIATION PART 1 ENVS & PART 2 FGR ===")
for e in b4_rec["part1_astro_3d"]["envs"]:
    print(" ", e)
print("\nPart 2 Kapitza FGR:", json.dumps(b4_rec["part2_kapitza_fgr"], indent=2))
