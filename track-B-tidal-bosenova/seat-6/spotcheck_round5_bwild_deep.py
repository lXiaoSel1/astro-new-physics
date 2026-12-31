import json
import pathlib

base_b = pathlib.Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova")
b3 = json.loads((base_b / "seat-3" / "round5_plasma_results.json").read_text(encoding="utf-8"))
b1 = json.loads((base_b / "seat-1" / "round5_regime_correction.json").read_text(encoding="utf-8"))
a1p2 = json.loads((base_b / "seat-1" / "bwild_verifier" / "round5_phase2_b3_results.json").read_text(encoding="utf-8"))

print("=== 1. ALL 9 ROWS OF B3 UPGRADE 2 CONSERVATION AUDIT (SIGNED!) ===")
for cname, rows in b3["upgrade2_maskfree_conservation_audit"].items():
    print(f"\n[{cname}]")
    for r in rows:
        c = r["conservation"]
        E0 = c["E_init"]
        Et = c["E_EM_end"] + c["E_fluid_end"] + c["E_axion_end"] + c["int_S_EM_out"] + c["int_S_ax_out"]
        signed_E = (Et - E0) / E0
        pxk = [kk for kk in c.keys() if "px" in kk.lower() and "err" in kk.lower()]
        pxv = c[pxk[0]] if pxk else -1.0
        print(f"  ppw={r['pts_per_lam']:3d} cfl={r['cfl_eff']} | E0={E0:.3f} E_EM={c['E_EM_end']:.3f} E_fl={c['E_fluid_end']:.3f} Sout={c['int_S_EM_out']:.3f} "
              f"| signed_E={signed_E:+.4e} | rel_Px={pxv:.4e} | gauss={r['mobile_diagnostics']['max_gauss_residual_norm']:.2e}")

print("\n=== 2. ALL ROWS OF B3 UPGRADE 5 UNIFIED SC-KG + 1D-3V (UNROUNDED RATIOS + SIGNED E!) ===")
u5 = b3["upgrade5_unified_sckg_plus_mobile_density"]
for ppw_k, rows in u5.items():
    print(f"\n[{ppw_k}]")
    if isinstance(rows, dict):
        rows = rows.get("runs", [])
    eta_by_wc = {}
    for r in rows:
        wc = r["omega_c"]
        c = r["conservation"]
        E0 = c["E_init"]
        Et = c["E_EM_end"] + c["E_fluid_end"] + c["E_axion_end"] + c["int_S_EM_out"] + c["int_S_ax_out"]
        signed_E = (Et - E0) / E0
        eta_O = r["eta_O_vac"]
        eta_by_wc[wc] = eta_O
        print(f"  wc={str(wc):6s}: eta_O={eta_O:.8f} ({eta_O*100:.4f}%) eta_X={r['eta_X_vac']*100:.4f}% signed_E={signed_E:+.4e} gauss={r['mobile_diagnostics']['max_gauss_residual_norm']:.2e}")
    if 0.0 in eta_by_wc and 1000.0 in eta_by_wc:
        print(f"  >>> EXACT UNROUNDED RATIO eta_O(1000)/eta_O(0) = {eta_by_wc[1000.0]/eta_by_wc[0.0]:.2f}x <<<")

print("\n=== 3. B3 UPGRADE 3 vs A1 PHASE 1 PROTOCOL DIFFERENCE (343.62 vs 400.58) ===")
print("  B3 U3 ppw=96 cfl/n_cycles/meas_cycles:",
      [(r["omega_c"], r["cfl_eff"], r["n_cycles"], r["meas_cycles"], r["probes"]["44.0lam"]["S_O_mean"])
       for r in b3["upgrade3_same_grid_mobile_vs_frozen"]["ppw_96"]["runs"]])

print("\n=== 4. B1 COUNTEREXAMPLE W6 TABLE CHECK ===")
for r in b1["corrected_astro_table_2A"]:
    f_hz = r["f_a_MHz"] * 1e6
    tau = r["tau_RICS_s"]
    recomp = f_hz * tau
    diff = abs(recomp - r["N_cyc_RICS_corrected"]) / max(recomp, 1e-30)
    print(f"  {r['name'][:38]:38s} | old={r['N_cyc_RICS_old_rad']:.3e} | corr={r['N_cyc_RICS_corrected']:.4f} | f*tau={recomp:.4f} (rel_diff={diff:.2e})")
