import hashlib
import json
import math
import os
import re
from pathlib import Path

ROOT = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence")


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_strict_json(p: Path):
    def bad_const(c):
        raise ValueError(f"Non-RFC8259 constant {c} in {p}")
    with p.open("r", encoding="utf-8") as f:
        return json.load(f, parse_constant=bad_const)


def main():
    report = {}

    # 1. Live SHA-256 verification of all audited deliverables
    files = {
        "manifest": ROOT / "data" / "manifest.json",
        "seat1_audit": ROOT / "seat-1" / "wave2_sign_unit_prior_audit.md",
        "seat2_w1": ROOT / "seat-2" / "wave1_blue_theory.md",
        "seat2_w2_md": ROOT / "seat-2" / "wave2_real_data_report.md",
        "seat2_w2_json": ROOT / "seat-2" / "wave2_real_data_results.json",
        "seat3_w1": ROOT / "seat-3" / "wave1_blind_wildbrain.md",
        "seat3_w2_md": ROOT / "seat-3" / "wave2_real_wilson_acoustic_report.md",
        "seat3_w2_json": ROOT / "seat-3" / "wave2_real_wilson_acoustic_results.json",
        "seat4_w1": ROOT / "seat-4" / "wave1_blind_redteam.md",
        "seat4_w2_md": ROOT / "seat-4" / "wave2_redteam_report.md",
        "seat4_w2_json": ROOT / "seat-4" / "wave2_redteam_results.json",
        "seat5_p2a_md": ROOT / "seat-5" / "wave2_phase2a_raw_audit.md",
        "seat5_p2b_md": ROOT / "seat-5" / "wave2_phase2b_verification_report.md",
        "seat5_p2b_json": ROOT / "seat-5" / "wave2_phase2b_verification.json",
        "seat6_rubric": ROOT / "seat-6" / "baseline_rubric_and_priority.md",
    }
    expected_prefixes = {
        "manifest": "93a66da8",
        "seat1_audit": "92b0e5ad",
        "seat2_w2_md": "bffbb517",
        "seat2_w2_json": "1ced7c7a",
        "seat3_w2_md": "de4c47ee",
        "seat3_w2_json": "8cf5a2d7",
        "seat4_w2_md": "f869b571",
        "seat4_w2_json": "77325d65",
        "seat5_p2b_md": "ed1b3826",
    }
    hashes = {}
    for k, p in files.items():
        h = sha256_file(p)
        exp = expected_prefixes.get(k)
        ok = (exp is None) or h.startswith(exp)
        hashes[k] = {"path": str(p), "bytes": p.stat().st_size, "sha256": h, "prefix_match": ok}
    report["hashes"] = hashes

    # 2. Manifest disk-sync check (count files on disk excluding manifest.json itself)
    manifest = load_strict_json(files["manifest"])
    data_root = ROOT / "data"
    disk_files = [
        p for p in data_root.rglob("*")
        if p.is_file() and p.name != "manifest.json"
    ]
    disk_bytes = sum(p.stat().st_size for p in disk_files)
    m_files = manifest.get("files", [])
    m_rel_paths = {entry.get("relative_path", entry.get("path", "")) for entry in m_files}
    has_beta = any("pysm2_dust_beta_ns512.fits" in r for r in m_rel_paths)
    has_temp = any("pysm2_dust_temp_ns512.fits" in r for r in m_rel_paths)
    stale_019 = "0.19%" in json.dumps(manifest.get("dataset_metadata", {}))
    report["manifest_check"] = {
        "schema_version": manifest.get("schema_version"),
        "manifest_total_files": manifest.get("total_files"),
        "manifest_list_len": len(m_files),
        "disk_files_excl_manifest": len(disk_files),
        "manifest_total_bytes": manifest.get("total_bytes"),
        "disk_total_bytes": disk_bytes,
        "patch3_beta_present": has_beta,
        "patch3_temp_present": has_temp,
        "stale_019_note_remaining": stale_019,
        "lollipop_units": manifest.get("dataset_metadata", {}).get("planck_pr4_lollipop", {}).get("units"),
    }

    # 3. Banned hype word scan across ALL seat-1..seat-5 reports & JSONs
    banned = [
        r"\bbulletproof\b",
        r"\breferee[- ]proof\b",
        r"\birrefutable\b",
        r"\bglobal first\b",
        r"\bnobel discovery\b",
        r"\bdefinitive proof\b",
        r"\bconclusive discovery\b",
    ]
    hype_hits = {}
    for k, p in files.items():
        if k in ("manifest", "seat6_rubric"):
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        hits = []
        for pat in banned:
            for m in re.finditer(pat, txt, flags=re.IGNORECASE):
                ctx = txt[max(0, m.start() - 40):min(len(txt), m.end() + 40)].replace("\n", " ")
                hits.append({"pattern": pat, "context": ctx})
        hype_hits[k] = hits
    report["banned_hype_scan"] = hype_hits

    # 4. PATCH-1..4 verification directly on text
    s4_md = files["seat4_w2_md"].read_text(encoding="utf-8")
    s3_md = files["seat3_w2_md"].read_text(encoding="utf-8")
    s2_md = files["seat2_w2_md"].read_text(encoding="utf-8")
    s1_md = files["seat1_audit"].read_text(encoding="utf-8")
    report["patch_verification"] = {
        "PATCH1_no_stale_0766_in_seat4": ("0.766" not in s4_md and "5.099" not in s4_md and "5.865" not in s4_md),
        "PATCH1_0624_present_in_seat4": ("+0.624" in s4_md and "4.803" in s4_md and "5.427" in s4_md),
        "PATCH2_seat1_relabelled": ("inter-partner scatter" in s1_md and "0.212" in s1_md),
        "PATCH2_seat2_relabelled": ("inter-partner scatter" in s2_md and "0.212" in s2_md),
        "PATCH2_seat4_relabelled": ("inter-partner scatter" in s4_md and "0.212" in s4_md),
        "PATCH3_manifest_584_synced": (len(m_files) == 584 and len(disk_files) == 584 and has_beta and has_temp),
        "PATCH4_seat3_spin2_labelled": ("\\Phi^{(2)}_{ijk}" in s3_md and "2\\times" in s3_md),
        "N1_3_thm3BC_retired": ("formally retired" in s3_md.lower() and "theorem 3b/3c" in s3_md.lower()),
    }

    # 5. Inspect JSONs strictly & check nested monotonicity + MC counts + Track B Hartlap math
    j2 = load_strict_json(files["seat2_w2_json"])
    j3 = load_strict_json(files["seat3_w2_json"])
    j4 = load_strict_json(files["seat4_w2_json"])
    j5 = load_strict_json(files["seat5_p2b_json"])

    report["json_top_keys"] = {
        "seat2": list(j2.keys()),
        "seat3": list(j3.keys()),
        "seat4": list(j4.keys()),
        "seat5": list(j5.keys()),
    }

    # Check N1-2 nested chi2 values
    def find_chi2_nested(obj, prefix=""):
        out = {}
        if isinstance(obj, dict):
            for kk, vv in obj.items():
                if kk in ("H0", "H1", "H2", "H3", "H4", "H5", "H5_D1", "null", "1_const", "3_freq", "5_arr", "models"):
                    out[prefix + kk] = vv
                elif isinstance(vv, dict):
                    out.update(find_chi2_nested(vv, prefix + kk + "."))
        return out

    # Independent check of N1-2 Track B1/B2 Hartlap multiplication bug vs stat-only Hartlap!
    # Look up exact numbers in j2["joint_kill3"] or similar
    kill3_dump = {}
    for k in j2:
        if "kill" in k.lower() or "joint" in k.lower() or "deliv4" in k.lower() or "d4" in k.lower():
            kill3_dump[k] = j2[k]
    report["seat2_joint_section_keys"] = list(kill3_dump.keys())

    # Independent arithmetic spot-check on ACT Murphy (rho_cross=0.70):
    # From N1-2 report: ACT standalone Murphy rho=0.70 = +0.2079 ± 0.0936 deg
    # Published Planck full-HFI raw = +0.30 ± 0.11 deg, mitigated = +0.25 ± 0.11 deg
    # Godambe EIV on Planck = 1.0655x, k_NG = 1.5, k_Hart = 1.17
    act_beta, act_sig_tot = 0.2079, 0.0936
    act_sig_stat = 0.0320  # ACT EB+BE stat-only
    act_sig_cal = math.sqrt(max(act_sig_tot**2 - act_sig_stat**2, 0.0))
    plk_raw, plk_mit, plk_sig = 0.30, 0.25, 0.11
    k_eiv, k_ng, k_hart = 1.0655, 1.5, 1.17

    # Case A: inflating BOTH ACT stat+cal by k_hart (what N1-5 noted N1-2 did)
    s_act_A = act_sig_tot * k_hart
    s_plk_A = plk_sig * k_eiv * k_ng * k_hart
    w1A, w2A = 1.0 / s_act_A**2, 1.0 / s_plk_A**2
    b_raw_A = (w1A * act_beta + w2A * plk_raw) / (w1A + w2A)
    s_raw_A = (w1A + w2A) ** -0.5
    b_mit_A = (w1A * act_beta + w2A * plk_mit) / (w1A + w2A)

    # Case B: inflating ONLY stat by k_hart on ACT (keeping analytical Murphy optics prior un-Hartlapped!)
    s_act_B = math.sqrt((act_sig_stat * k_hart) ** 2 + act_sig_cal ** 2)
    s_plk_B = plk_sig * k_eiv * k_ng * k_hart
    w1B, w2B = 1.0 / s_act_B**2, 1.0 / s_plk_B**2
    b_raw_B = (w1B * act_beta + w2B * plk_raw) / (w1B + w2B)
    s_raw_B = (w1B + w2B) ** -0.5
    b_mit_B = (w1B * act_beta + w2B * plk_mit) / (w1B + w2B)

    # Case C: inflating ONLY Planck by k_ng * k_hart (ACT SACC cov is semi-analytic/high-N_sim, NOT N_sim=400!)
    s_act_C = act_sig_tot
    w1C, w2C = 1.0 / s_act_C**2, 1.0 / s_plk_B**2
    b_raw_C = (w1C * act_beta + w2C * plk_raw) / (w1C + w2C)
    s_raw_C = (w1C + w2C) ** -0.5
    b_mit_C = (w1C * act_beta + w2C * plk_mit) / (w1C + w2C)

    report["hartlap_prior_spotcheck"] = {
        "CaseA_Hartlap_on_ACT_optics_prior_too": {
            "s_act": round(s_act_A, 5), "s_plk": round(s_plk_A, 5),
            "raw_beta": round(b_raw_A, 4), "raw_sig": round(s_raw_A, 4), "raw_Z": round(b_raw_A / s_raw_A, 3),
            "mit_beta": round(b_mit_A, 4), "mit_Z": round(b_mit_A / s_raw_A, 3),
        },
        "CaseB_Hartlap_on_ACT_stat_only": {
            "s_act": round(s_act_B, 5), "s_plk": round(s_plk_B, 5),
            "raw_beta": round(b_raw_B, 4), "raw_sig": round(s_raw_B, 4), "raw_Z": round(b_raw_B / s_raw_B, 3),
            "mit_beta": round(b_mit_B, 4), "mit_Z": round(b_mit_B / s_raw_B, 3),
        },
        "CaseC_No_Hartlap_on_ACT_only_Planck": {
            "s_act": round(s_act_C, 5), "s_plk": round(s_plk_B, 5),
            "raw_beta": round(b_raw_C, 4), "raw_sig": round(s_raw_C, 4), "raw_Z": round(b_raw_C / s_raw_C, 3),
            "mit_beta": round(b_mit_C, 4), "mit_Z": round(b_mit_C / s_raw_C, 3),
        },
    }

    # Check Eskilt Rao-Blackwell ac - bb check
    # N1-3: ac = 0.2904 ± 0.0714, bb = 0.2874 ± 0.0324, ac-bb = 0.0031 ± 0.0636
    rb_sig = math.sqrt(0.0714**2 - 0.0324**2)
    report["eskilt_rb_check"] = {
        "sqrt_sig_ac2_minus_sig_bb2": round(rb_sig, 5),
        "reported_sig_ac_minus_bb": 0.0636,
        "exact_match": abs(rb_sig - 0.0636) < 2e-4,
    }

    # Check trials-factor sensitivity for exploratory splits
    # 1. N1-3 split-null WL: Z = -4.005 / +3.736 across 36 (6 triangles x 6 bands) or 72 (incl pairs)
    from scipy.stats import norm
    def sidak_z(z_loc, n_trials):
        p_loc = 2.0 * norm.sf(abs(z_loc))
        p_glob = 1.0 - (1.0 - p_loc) ** n_trials
        z_glob = norm.isf(p_glob / 2.0) if p_glob < 1.0 else 0.0
        return {"z_loc": z_loc, "p_loc": p_loc, "n_trials": n_trials, "p_glob_sidak": p_glob, "z_glob_sidak": round(float(z_glob), 3)}

    report["trials_factor_audit"] = {
        "N1_3_splitnull_WL_4p00_36trials": sidak_z(4.005, 36),
        "N1_3_splitnull_WL_4p05_72trials": sidak_z(4.052, 72),
        "N1_2_ACT_lmin600_f150_f090_3p39_3cuts": sidak_z(3.393, 3),
        "N1_4_100Ax100B_odd_even_3p36_6splits": sidak_z(3.36, 6),
        "N1_4_PA5_150_90_2p47_2tubes": sidak_z(2.468, 2),
        "N1_4_LoLLiPoP_101_150_2p79_5windows": sidak_z(2.79, 5),
    }

    out_path = ROOT / "seat-6" / "spotcheck_n1_final.json"
    with out_path.open("w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, allow_nan=False)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
