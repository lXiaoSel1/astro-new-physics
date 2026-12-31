import json
import pathlib

base_b = pathlib.Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova")
b3 = json.loads((base_b / "seat-3" / "round4_fdtd_results.json").read_text(encoding="utf-8"))
b1_add = json.loads((base_b / "seat-1" / "round4_addendum_results.json").read_text(encoding="utf-8"))
b1_reg = json.loads((base_b / "seat-1" / "round4_regime_results.json").read_text(encoding="utf-8"))

print("U2 driven sample spec_full:", b3["upgrade2_barrier_tunneling"]["driven_compact_support"]["alpha_bar_16"][2]["spec_full"])
print("U2 sc_kg sample spectrum:", b3["upgrade2_barrier_tunneling"]["selfconsistent_kg_compact_support"]["alpha_bar_16"][1]["spectrum"])
print("U3A sample spec_full:", b3["upgrade3A_4grid_convergence"]["alpha125_rho1.0_codex"]["gamma_0.01"]["runs"][1]["spec_full"])

print("\n=== U3A ALL CASES ===")
for case, gd in b3["upgrade3A_4grid_convergence"].items():
    for g, d in gd.items():
        print(f"[{case} | {g}] S_spread={d['ppw_64_96_128_S_rel_spread']*100:.2f}% "
              f"fund_sp={d['ppw_64_96_128_fund_abs_spread']*100:.2f}pp "
              f"cont_sp={d['ppw_64_96_128_cont_abs_spread']*100:.2f}pp")
        for r in d["runs"]:
            sp = r["spec_full"]
            w1 = r["spec_W1"]
            w2 = r["spec_W2"]
            ckey = [k for k in sp.keys() if "cont" in k][0]
            fkey = [k for k in sp.keys() if "fund" in k][0]
            w1f, w2f = w1[fkey]*100, w2[fkey]*100
            relf = abs(w1f - w2f) / max(0.5*(w1f+w2f), 1e-9) * 100
            print(f"   ppw={r['pts_per_lam']:3d}: S={r['S_avg']:8.2f} W1W2_S={r['W1_W2_rel_diff']*100:5.2f}% "
                  f"fund={sp[fkey]*100:5.2f}% (W1={w1f:4.1f}/W2={w2f:4.1f}, rel={relf:4.1f}%) "
                  f"cont={sp[ckey]*100:5.2f}% (W1={w1[ckey]*100:4.1f}/W2={w2[ckey]*100:4.1f})")

print("\n=== B1 ADDENDUM LAB CASES ===")
for c in b1_add["lab_cases"]:
    print(f"  {c['name']} | wc={c['w_c_tilde']:.3f} | wc/gam={c['w_c_tilde_over_gamma_bar']:.3f} | NF={c['N_F']:.2f}")

print("\n=== B1 REGIME AUDIT LAB CASES ===")
for c in b1_reg["lab_cases"]:
    print(" ", c)
