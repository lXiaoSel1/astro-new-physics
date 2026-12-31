import os

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import hashlib
import json
import math

R4_MAIN_JSON = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-1\round4_regime_results.json"
R4_ADD_JSON = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-1\round4_addendum_results.json"
OUT_JSON = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-1\round5_regime_correction.json"

HBAR_S_EV = 6.582119569e-16


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    with open(R4_MAIN_JSON, "r", encoding="utf-8") as f:
        r4_main = json.load(f)
    with open(R4_ADD_JSON, "r", encoding="utf-8") as f:
        r4_add = json.load(f)

    corrected_astro = []
    for c in r4_main["astro_cases"]:
        m_a_eV = c["m_a_eV"]
        f_a_Hz = m_a_eV / (2.0 * math.pi * HBAR_S_EV)
        omega_a_s_inv = m_a_eV / HBAR_S_EV
        tau_RICS_s = c["tau_RICS_s"]
        Gamma_RICS = c["Gamma_RICS_s_inv"]

        # Round 4 erroneously computed radians (omega_a / Gamma_RICS) instead of cycles (f_a * tau_RICS)
        n_rad_old = c["N_cycles_RICS"]
        n_cyc_corrected = f_a_Hz * tau_RICS_s
        ratio_check = n_rad_old / n_cyc_corrected

        assert abs(ratio_check - 2.0 * math.pi) / (2.0 * math.pi) < 1e-6

        corrected_astro.append({
            "name": c["name"],
            "m_a_eV": m_a_eV,
            "f_a_MHz": f_a_Hz * 1e-6,
            "alpha_GJ": c["alpha_GJ"],
            "alpha_tw_min": c["alpha_tw_min"],
            "D": c["D"],
            "D_over_alpha_tw": c["D_over_alpha_tw"],
            "E_tilde_RSIT": c["E_tilde_RSIT"],
            "E_tilde_RICS": c["E_tilde_RICS"],
            "E_tilde_curv": c["E_tilde_curv"],
            "tau_RICS_s": tau_RICS_s,
            "N_rad_RICS_old_r4": n_rad_old,
            "N_cyc_RICS_corrected": n_cyc_corrected,
            "timescale_caveat": "Single-scattering RICS mean-free-time estimate only (f_a * tau_RICS); full pair-avalanche shorting duration requires kinetic QED-PIC.",
        })

    # Verify exact 10 GHz/20 T and 30 GHz/45 T conditional lab entries from r4_add
    conditional_lab = []
    for lc in r4_add["lab_cases"]:
        if any(tag in lc["name"] for tag in ("1. 1-THz", "2d. 10-GHz", "2f. 30-GHz", "2g. 10-GHz")):
            conditional_lab.append({
                "name": lc["name"],
                "f0_GHz": lc["f0_GHz"],
                "B_T": lc["B_T"],
                "alpha": lc["alpha"],
                "gamma_bar_est": lc["gamma_bar_est"],
                "w_c_tilde": lc["w_c_tilde"],
                "w_c_tilde_over_gamma_bar": lc["w_c_tilde_over_gamma_bar"],
                "N_F": lc["N_F"],
                "I_W_cm2": lc["I_W_cm2"],
                "scope_status": (
                    "Conditional order-of-magnitude feasibility estimate (modest alpha=1.5-2, NOT alpha_bar=16; optimistic full-bore W_perp)"
                    if ("2d." in lc["name"] or "2f." in lc["name"])
                    else lc["bw6_regime"]
                ),
            })

    payload = {
        "round4_untouched_sha256": {
            "round4_regime_results.json": sha256_file(R4_MAIN_JSON),
            "round4_addendum_results.json": sha256_file(R4_ADD_JSON),
        },
        "counterexample_W6_fix": {
            "bug_description": "round4_regime_calc.py computed omega_a / Gamma_RICS (radians) and labeled it N_cycles_RICS; true oscillation cycles = omega_a / (2*pi*Gamma_RICS) = f_a * tau_RICS.",
            "exact_factor": 2.0 * math.pi,
            "flagship_2a_2b_old": r4_main["astro_cases"][-1]["N_cycles_RICS"],
            "flagship_2a_2b_corrected": corrected_astro[-1]["N_cyc_RICS_corrected"],
        },
        "corrected_astro_table_2A": corrected_astro,
        "conditional_lab_summary": conditional_lab,
        "oblique_bound_status": {
            "formula": "|cos(theta)| <= min(0.1, alpha^-1/2) ~ 0.08-0.10",
            "epistemic_status": "Heuristic analytical scaling estimate only; pending direct oblique 1D/2D magnetized plasma simulations.",
        },
    }

    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)

    print(f"Saved {OUT_JSON}")
    print("Counterexample W6 verification (old radians vs corrected f_a * tau_RICS cycles):")
    for row in corrected_astro:
        print(
            f"  {row['name']}: f_a={row['f_a_MHz']:.2f} MHz, tau_RICS={row['tau_RICS_s']:.3e} s, "
            f"old_rad={row['N_rad_RICS_old_r4']:.3e} -> corrected_N_cyc={row['N_cyc_RICS_corrected']:.4f}"
        )


if __name__ == "__main__":
    main()
