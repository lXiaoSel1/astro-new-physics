import json
import pathlib

base_b = pathlib.Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova")
b2 = json.loads((base_b / "seat-2" / "round5_gpu_results.json").read_text(encoding="utf-8"))
b4 = json.loads((base_b / "seat-4" / "round5_results.json").read_text(encoding="utf-8"))
b5p1 = json.loads((base_b / "seat-5" / "round5_phase1_erratum.json").read_text(encoding="utf-8"))
b5p2 = json.loads((base_b / "seat-5" / "round5_phase2_gpu_results.json").read_text(encoding="utf-8"))

print("=== 1. B2 FLAGSHIP PARAMS & HIGH-NU RAMP TYPE ===")
print("  flagship_params:", b2["flagship_params"])
hn = b2["part3_high_nu_asymptotic_proof"]
print("  static_ref_t5/t15:", hn.get("static_ref_t5"), hn.get("static_ref_t15"))
for r in hn.get("high_nu_fixed_Vpond_96", []):
    print("  high_nu_fixed_Vpond_96:", {k: r.get(k) for k in ["nu_over_wQ", "nu", "Om0", "q_z", "ramp_type", "phi", "t_ramp", "outcome", "t_5x", "t_15x", "rel_diff_t5_pct", "M_box_final_frac", "M_core_mov_final_frac"] if k in r})
print("  high_nu_160_verify:", json.dumps(hn.get("high_nu_160_verify"), indent=2)[:1200])
print("  extra_nu4p5_box_and_nu6p0_onset:", json.dumps(hn.get("extra_nu4p5_box_and_nu6p0_onset"), indent=2)[:1200])

print("\n=== 2. B5 PHASE 2 FULL CHECK ===")
for k in ["test1_160_and_phase", "test2_matched_dx", "test3_vpond_convergence", "test4_kepler_and_chi"]:
    print(f"--- B5 {k} ---")
    v = b5p2[k]
    if k == "test1_160_and_phase":
        print("  zi3_integral:", v.get("zi3_integral_0_to_tr"))
        for sub in ["nu4p5_ZI3cyc_160_fp64", "nu2p2_flagship_160_fp64"]:
            s = v[sub]
            print(f"  {sub}:", {kk: s.get(kk) for kk in ["nu_over_wQ", "nu", "dt_base", "t_5x", "t_15x", "eta_cell_5x_pct", "fwhm_min_5x_dx", "M_mov_5x", "poisson_err", "max_int_lap", "tide_off_from_5x"] if kk in s})
    elif k == "test2_matched_dx":
        print(json.dumps(v, indent=2)[:900])
    elif k == "test3_vpond_convergence":
        print("  static_Vpond_runs:", [{kk: r.get(kk) for kk in ["label", "t_5x", "t_15x", "M_mov_final"] if kk in r} for r in v.get("static_Vpond_runs", [])])
        print("  freq_scaling_96:", [{kk: r.get(kk) for kk in ["nu_over_wQ", "q_z", "ramp_type", "t_5x", "rel_diff_t5_pct", "t_15x", "M_mov_final"] if kk in r} for r in v.get("freq_scaling_96", [])])
        print("  onset_static_bracket_96:", v.get("onset_static_bracket_96"))
        print("  onset_nu6wQ_bracket_96:", v.get("onset_nu6wQ_bracket_96"))
    elif k == "test4_kepler_and_chi":
        print("  recount_totals:", v.get("recount_totals"))
        print("  unrounded_chi_4p5:", {kk: v["unrounded_chi_4p5_gpu_check"].get(kk) for kk in ["chi_exact", "Om_z", "Om_K", "outcome", "max_rho_ratio", "t_5x", "M_mov_final"] if kk in v["unrounded_chi_4p5_gpu_check"]})

print("\n=== 3. B4 REBUILT ASTRO AUDIT ===")
m3 = b4["module3_rebuilt_astro"]
print("  grid_counts:", m3.get("grid_counts"))
print("  qcd_10ueV_trace_matched:", m3.get("qcd_10ueV_trace_matched"))
print("  counterexample_B5_audit:", m3.get("counterexample_B5_audit"))
for r in m3.get("qcd_1d_results", []):
    if r.get("S_emb", 0) > 0 or r.get("S_incl", 0) > 0 or r.get("R1", 0) > 0:
        print("  QCD env:", r)

print("\n=== 4. B5 PHASE 1 PREFLIGHT GRID BUDGET CHECK ===")
print(json.dumps(b5p1["module2_preflight_and_envelope"]["grid_vram_preflight"][:4], indent=2))
print("  B5 P1 states[0.99]:", b5p1["module2_preflight_and_envelope"]["states"].get("0.99"))
