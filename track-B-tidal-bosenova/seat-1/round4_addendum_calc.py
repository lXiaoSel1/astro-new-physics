import os

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import json
import math

OUT_JSON = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-1\round4_addendum_results.json"

C_CMS = 2.99792458e10
HBAR_S_EV = 6.582119569e-16
HBAR_C_EV_CM = 1.973269804e-5
M_E_EV = 0.51099895e6
ALPHA_EM = 1.0 / 137.035999084
E_SCHW_V_CM = 1.323285e16
# Exact f_c / B [Hz / G] = e / (2 pi m_e c) in CGS = 2.799249e6 Hz / G
F_C_PER_GAUSS_HZ = 2.799248987e6


def eval_lab_case(
    name: str,
    f0_Hz: float,
    B_T: float,
    alpha: float,
    a0_or_D: float,
    gamma_bar_est: float,
    W_perp_cm: float,
    L_bar_cm: float,
    notes: str,
):
    B_G = B_T * 1.0e4
    fc_Hz = F_C_PER_GAUSS_HZ * B_G
    w_c_tilde = fc_Hz / f0_Hz
    w_c_over_gamma = w_c_tilde / gamma_bar_est
    lam_cm = C_CMS / f0_Hz
    hw_eV = 2.0 * math.pi * f0_Hz * HBAR_S_EV
    Lp_over_lam = L_bar_cm / lam_cm
    N_F = (W_perp_cm ** 2) / (lam_cm * L_bar_cm)
    E_tilde_S = M_E_EV / hw_eV
    E_over_E_S = a0_or_D / E_tilde_S
    # Physical peak E-field: E_peak = a0 * (m_e * omega_0 / e) = E_S * (a0 / E_tilde_S)
    E_peak_V_cm = E_SCHW_V_CM * E_over_E_S
    # Required wave intensity I = c/(8pi) E^2 in CGS -> SI (c*eps0/2) E^2
    I_W_cm2 = 0.5 * 2.6544187e-3 * (E_peak_V_cm ** 2)
    # Approximate cross-field density perturbation scale from BW-G6: (gamma / w_c_tilde)^2
    dn_est = (gamma_bar_est / w_c_tilde) ** 2 if w_c_tilde > gamma_bar_est else 1.0

    return {
        "name": name,
        "f0_GHz": f0_Hz * 1e-9,
        "lambda_cm": lam_cm,
        "B_T": B_T,
        "fc_GHz": fc_Hz * 1e-9,
        "w_c_tilde": w_c_tilde,
        "alpha": alpha,
        "D_or_a0": a0_or_D,
        "D_over_alpha": a0_or_D / alpha,
        "gamma_bar_est": gamma_bar_est,
        "w_c_tilde_over_gamma_bar": w_c_over_gamma,
        "W_perp_cm": W_perp_cm,
        "L_bar_cm": L_bar_cm,
        "Lp_over_lambda": Lp_over_lam,
        "N_F": N_F,
        "E_peak_V_cm": E_peak_V_cm,
        "I_W_cm2": I_W_cm2,
        "E_over_E_S": E_over_E_S,
        "dn_over_n0_est": dn_est,
        "bw6_regime": (
            "UNMAGNETIZED_BLOCKADE (w_c_tilde <= 20 << gamma_bar)"
            if w_c_tilde < 20.0 or w_c_over_gamma < 1.0
            else (
                "INTERMEDIATE_OX_CONVERSION (1 <= w_c_tilde/gamma_bar < 10)"
                if w_c_over_gamma < 10.0
                else "MAGNETIZED_UNBLOCKED (w_c_tilde >= 10 * gamma_bar)"
            )
        ),
        "notes": notes,
    }


def eval_magnetar_oblique(
    name: str,
    B_G: float,
    f0_Hz: float,
    alpha: float,
    gamma_bar: float,
    L_bar_cm: float,
    W_perp_cm: float,
    E_over_E_S: float,
):
    fc_Hz = F_C_PER_GAUSS_HZ * B_G
    w_c_tilde = fc_Hz / f0_Hz
    lam_cm = C_CMS / f0_Hz
    N_F = (W_perp_cm ** 2) / (lam_cm * L_bar_cm)
    # Oblique validity bound:
    # 1) Single-cycle longitudinal continuity: |dn/n0| ~ |cos(theta)| << 1 => |cos(theta)| <= 0.1 (theta within ~6 deg of perp)
    # 2) Multi-cycle ponderomotive snowplow across barrier: parallel drift v_|| ~ cos(theta), effective restoring plasma freq sqrt(alpha/gamma)*|cos(theta)|
    #    Strong bunching develops once |cos(theta)| >= 1 / sqrt(alpha) or multi-cycle drift ~ lam/L_bar
    cos_theta_1cyc = 0.1
    cos_theta_snowplow = min(0.1, 1.0 / math.sqrt(max(alpha, 1.0)))
    return {
        "name": name,
        "B_G": B_G,
        "f0_GHz": f0_Hz * 1e-9,
        "w_c_tilde": w_c_tilde,
        "w_c_tilde_over_gamma_bar": w_c_tilde / gamma_bar,
        "alpha": alpha,
        "Lp_over_lambda": L_bar_cm / lam_cm,
        "N_F": N_F,
        "E_over_E_S": E_over_E_S,
        "max_cos_theta_1cyc": cos_theta_1cyc,
        "max_cos_theta_snowplow": cos_theta_snowplow,
    }


def main():
    # Exact Magnetization-Fresnel invariant coefficient:
    # w_c_tilde * sqrt(N_F) = (e B_0 W_perp) / (2 pi m_e c^2) * sqrt(lambda / L_bar)
    inv_10T_10cm = (F_C_PER_GAUSS_HZ * 1.0e5 * 10.0) / C_CMS

    lab_cases = [
        eval_lab_case(
            name="1. 1-THz 10-T FEL Plasma (Reclassified)",
            f0_Hz=1.0e12,
            B_T=10.0,
            alpha=2.0,
            a0_or_D=2.5,
            gamma_bar_est=5.0,
            W_perp_cm=3.0,
            L_bar_cm=1.0,
            notes="w_c_tilde = 0.28 << gamma_bar: UNMAGNETIZED Tushentsov/Siminos blockade testbed, NOT frozen-n_e O-mode!",
        ),
        eval_lab_case(
            name="2a. 1-GHz 10-T HPM Plasma (30 cm bore)",
            f0_Hz=1.0e9,
            B_T=10.0,
            alpha=2.0,
            a0_or_D=2.5,
            gamma_bar_est=5.0,
            W_perp_cm=30.0,
            L_bar_cm=30.0,
            notes="w_c_tilde=280 >= 10*gamma_bar=50, BUT N_F=1.0 (waveguide-confined, NOT 1D free-space!).",
        ),
        eval_lab_case(
            name="2b. 1-GHz 20-T HPM Plasma (20 cm bore, alpha=4)",
            f0_Hz=1.0e9,
            B_T=20.0,
            alpha=4.0,
            a0_or_D=5.0,
            gamma_bar_est=12.0,
            W_perp_cm=20.0,
            L_bar_cm=30.0,
            notes="w_c_tilde=560 >= 10*gamma_bar=120, BUT N_F=0.44 << 1 (strictly waveguide-mode).",
        ),
        eval_lab_case(
            name="2c. 3-GHz 20-T HPM Plasma (20 cm bore, alpha=2)",
            f0_Hz=3.0e9,
            B_T=20.0,
            alpha=2.0,
            a0_or_D=2.5,
            gamma_bar_est=5.0,
            W_perp_cm=20.0,
            L_bar_cm=20.0,
            notes="w_c_tilde=187 >= 10*gamma_bar=50; N_F=2.0 (quasi-1D / few-mode waveguide).",
        ),
        eval_lab_case(
            name="2d. 10-GHz 20-T Large-Bore Plasma (20 cm bore, alpha=2)",
            f0_Hz=10.0e9,
            B_T=20.0,
            alpha=2.0,
            a0_or_D=2.5,
            gamma_bar_est=5.0,
            W_perp_cm=20.0,
            L_bar_cm=9.0,
            notes="w_c_tilde=56.0 >= 10*gamma_bar=50; N_F=14.8 > 1! Sweet-spot for mildly relativistic alpha~2, breaks down for alpha~16 (gamma~100).",
        ),
        eval_lab_case(
            name="2e. 15-GHz 45-T NHMFL Hybrid Magnet (3.2 cm bore, alpha=2)",
            f0_Hz=15.0e9,
            B_T=45.0,
            alpha=2.0,
            a0_or_D=2.5,
            gamma_bar_est=5.0,
            W_perp_cm=3.2,
            L_bar_cm=4.0,
            notes="NHMFL 45-T hybrid (fc=1.26 THz, bore=32 mm): w_c_tilde=84.0 >= 10*gamma_bar=50, N_F=1.28 (marginal waveguide).",
        ),
        eval_lab_case(
            name="2f. 30-GHz 45-T NHMFL Hybrid Magnet (3.2 cm bore, alpha=1.5)",
            f0_Hz=30.0e9,
            B_T=45.0,
            alpha=1.5,
            a0_or_D=1.8,
            gamma_bar_est=3.5,
            W_perp_cm=3.2,
            L_bar_cm=2.0,
            notes="NHMFL 45-T hybrid at 30 GHz: w_c_tilde=42.0 >= 10*gamma_bar=35, N_F=5.12 > 1 (requires ~30 GW/cm^2 at 30 GHz!).",
        ),
        eval_lab_case(
            name="2g. 10-GHz 45-T Magnet vs High-alpha Barrier (alpha=16, gamma_bar=120)",
            f0_Hz=10.0e9,
            B_T=45.0,
            alpha=16.0,
            a0_or_D=24.0,
            gamma_bar_est=120.0,
            W_perp_cm=3.2,
            L_bar_cm=6.0,
            notes="At B3's alpha=16 benchmark (gamma_bar~120), w_c_tilde=126 ~ gamma_bar: O-to-X mode conversion regime, NOT frozen-n_e!",
        ),
    ]

    astro_oblique = [
        eval_magnetar_oblique(
            name="3a. Dead Untwisted Magnetar (r=1.5 R_ns, B_loc=8.9e13 G, 604 MHz, xi=0.5 KSVZ)",
            B_G=8.9e13,
            f0_Hz=6.045e8,
            alpha=154.0,
            gamma_bar=321.0,
            L_bar_cm=3.08e6,
            W_perp_cm=3.7e7,
            E_over_E_S=1.57e-9,
        ),
        eval_magnetar_oblique(
            name="3b. Outer Magnetar (r=10 R_ns, B_loc=1e12 G, 604 MHz, alpha=16)",
            B_G=1.0e12,
            f0_Hz=6.045e8,
            alpha=16.0,
            gamma_bar=120.0,
            L_bar_cm=4.0e6,
            W_perp_cm=1.2e7,
            E_over_E_S=1.1e-10,
        ),
    ]

    out = {
        "magnetization_fresnel_invariant_10T_10cm": inv_10T_10cm,
        "lab_cases": lab_cases,
        "astro_oblique": astro_oblique,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    print(f"Saved {OUT_JSON}")
    print(f"Magnetization-Fresnel invariant at 10 T, 10 cm, L_bar=lambda: w_c_tilde * sqrt(N_F) = {inv_10T_10cm:.2f}\n")
    for c in lab_cases:
        print(
            f"{c['name']}\n"
            f"  w_c_tilde={c['w_c_tilde']:.2f}, w_c_tilde/gamma_bar={c['w_c_tilde_over_gamma_bar']:.2f}, "
            f"N_F={c['N_F']:.2f}, Lp/lam={c['Lp_over_lambda']:.2f}, E/E_S={c['E_over_E_S']:.2e}, "
            f"I={c['I_W_cm2']:.2e} W/cm^2 -> {c['bw6_regime']}"
        )
    print("\nASTROPYSICAL OBLIQUE BOUNDS:")
    for a in astro_oblique:
        print(
            f"{a['name']}\n"
            f"  w_c_tilde={a['w_c_tilde']:.2e}, w_c_tilde/gamma_bar={a['w_c_tilde_over_gamma_bar']:.2e}, "
            f"N_F={a['N_F']:.2e}, max|cos(theta)|_snowplow={a['max_cos_theta_snowplow']:.3f}"
        )


if __name__ == "__main__":
    main()
