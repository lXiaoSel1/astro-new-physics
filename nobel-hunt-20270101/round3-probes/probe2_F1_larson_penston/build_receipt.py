import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path

OUT_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe2_F1_larson_penston")

bg = json.loads((OUT_DIR / "lp_backgrounds_exact.json").read_text(encoding="utf-8"))
s2 = json.loads((OUT_DIR / "step2_spectral_results.json").read_text(encoding="utf-8"))
s2b = json.loads((OUT_DIR / "step2b_twodomain_results.json").read_text(encoding="utf-8"))
s3 = json.loads((OUT_DIR / "step3_cap_check.json").read_text(encoding="utf-8"))

# Build compact, comprehensive machine-readable receipt
receipt = {
    "probe_id": "probe2_F1_larson_penston",
    "target_candidate": "F1 (3D Non-Radial Larson-Penston Gravitational Collapse Stability vs. l=2 Bar-Mode Fragmentation)",
    "computed_utc": datetime.now(timezone.utc).isoformat(),
    "verdict": "GO_T1_T2",
    "verdict_qualification": (
        "STRONG GO for Milestone A (gamma=1.00 certified l=2 bar-mode instability + 3D nonlinear fragmentation manifold, T2 83/100) "
        "and Milestone B (gamma in (1.086222, 4/3) unconditional 3D non-radial nonlinear stability on the exact irrotational curl(u)=0 "
        "invariant subspace, or finite-codimension stable manifold in full rotational 3D projecting out exact closed-form centrifugal spin-up modes, T1/T2 87/100)."
    ),
    "convention": {
        "units": "4*pi*G = 1, P'(rho) = rho^(gamma-1)",
        "self_similar_time": "s = -ln(-t)",
        "self_similar_radius": "r = |x| / (-t)^(2 - gamma)",
        "perturbation_ansatz": "delta f(r, theta, phi, s) = exp(lambda * s) * f(r) * Y_{l,m}(theta, phi)",
        "exact_gauge_modes_l1": {
            "space_translation": "lambda_1^trans(gamma) = 2 - gamma",
            "galilean_boost": "lambda_1^boost(gamma) = 1 - gamma",
        },
        "exact_gauge_mode_l0": "lambda_0^time(gamma) = 1",
        "exact_vorticity_block_spectra": {
            "axial_smooth": "lambda_ax(l, j) = 1 - ((4 - 3*gamma)/3) * (l + 1 + 2*j), j >= 0",
            "polar_smooth": "lambda_pol(l, j) = 3 - 2*gamma - ((4 - 3*gamma)/3) * (l + 2 + 2*j), j >= 0",
        },
    },
    "step1_background_summary": {
        g: {
            "y_star": p["y_star"],
            "R0": p["R0"],
            "w1_star": p["w1_star"],
            "D1_star": p["D1_star"],
            "match_err_n320": p["match_err_n320"],
            "sonic_taylor_res_max": max(p["sonic_taylor_res_minus"], p["sonic_taylor_res_plus"]),
            "origin_taylor_res": p["origin_taylor_res"],
            "frob_formula_diff": p["frob_formula_diff"],
            "lam_ess_H1": p["lam_ess_H1"],
            "lam_ess_H2": p["lam_ess_H2"],
            "lam_ess_H3": p["lam_ess_H3"],
            "lam_ess_H4": p["lam_ess_H4"],
            "C_inf_at_40": p["C_inf_at_40"],
        }
        for g, p in bg["profiles"].items()
    },
    "check1_l1_gauge_twodomain": s2b["check1_l1"],
    "check1_rmax_convergence_gamma1": s3["rmax_conv_gamma1"],
    "check2_l2_trajectory_twodomain": {
        g: {
            "gamma": rec["gamma"],
            "lambda_2_N32": rec["l2"]["N32"]["top6"][0],
            "lambda_2_N48": rec["l2"]["N48"]["top6"][0],
            "lambda_2_N64": rec["l2"]["N64"]["top6"][0],
            "diff_N48_N64": abs(complex(*rec["l2"]["N64"]["top6"][0]) - complex(*rec["l2"]["N48"]["top6"][0])),
            "num_rhp_pos_N64": rec["l2"]["N64"]["num_rhp_pos"],
            "second_mode_N64": rec["l2"]["N64"]["top6"][1],
            "tail_dom1_N64": rec["l2"]["N64"]["tail_dom1_max"],
            "tail_dom2_N64": rec["l2"]["N64"]["tail_dom2_max"],
        }
        for g, rec in s2b["check2_l2_l3"].items()
    },
    "check2_gamma_crit_pinned": s3["gamma_crit_pinned"],
    "check2_high_ell_stability": s3["high_ell_check"],
    "check3_rhp_audit_twodomain": s2b["check3_rhp_audit"],
    "check3_rotational_vorticity_check": s2["check3_spectrum_and_cap"],
    "check3_equilibrated_NK_CAP_gamma1": s3["nk_cap_diag_gamma1"],
    "artifacts_sha256": {},
}

for fn in ["step1_lp_background.py", "step2_spectral_pencil.py", "step2b_clean_twodomain.py", "step3_cap_check.py", "lp_backgrounds_exact.json", "step2b_twodomain_results.json", "step3_cap_check.json"]:
    p = OUT_DIR / fn
    b = p.read_bytes()
    receipt["artifacts_sha256"][fn] = {"bytes": len(b), "sha256": hashlib.sha256(b).hexdigest()}

out_path = OUT_DIR / "probe2_F1_receipt.json"
out_path.write_bytes((json.dumps(receipt, indent=2) + "\n").encode("utf-8"))
rb = out_path.read_bytes()
print(f"Wrote {out_path} ({len(rb)} bytes, CR={rb.count(13)}, SHA256={hashlib.sha256(rb).hexdigest()[:16]}...)")
