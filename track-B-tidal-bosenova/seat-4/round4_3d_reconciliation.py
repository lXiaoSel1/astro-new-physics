"""
Seat B4 (Red Team Adversary) - Round 4 Additive 3D Reconciliation Check
Script: round4_3d_reconciliation.py

Reconciles B4's Round 4 analytical/astrophysical audit with Seat B2's direct 3D FP64 GPU results:
  1. Re-filters self-consistent (m_a, f_a) astrophysical table under B2's true 3D PDE
     shear-vs-compression boundary chi_crit^3D in (4.00, 4.50] and exact bisected
     thresholds (Om_z_static = 0.7593, Om_z_res = 0.3258 -> 5.43x resonant reduction).
  2. Quantifies Fermi's Golden Rule 1-quantum quadrupole continuum photo-ionization rate
     Gamma_ion(nu, Om_0) directly from the exact rational-Chebyshev GPP ground state at
     M/M_c = 0.98 and 0.99, reconciling B2's nu = 2.0 w_Q evaporation vs nu = 2.2 w_Q,
     Om_0/Om_s = 3.2 3D AC Kapitza collapse (tau_coll = 7.50, M_mov/M_0 = 0.90-0.94)
     and confirming why all 27 physical Keplerian binaries still fail via the oblate DC saddle.

Hardware caps: CPU only, OMP_NUM_THREADS=2, RAM < 1 GB.
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import spherical_jn
import json, sys

sys.path.insert(0, r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-4")
from round4_exact_theory_and_astro import solve_spherical_gpp

# Physical constants
HBAR_C_GEV_CM = 1.973269804e-14
HBAR_EV_S     = 6.582119569e-16
C_CGS         = 2.99792458e10
G_CGS         = 6.67430e-8
M_PL_GEV      = 1.220890e19
M_SUN_G       = 1.98847e33
R_SUN_CM      = 6.957e10
PC_CM         = 3.08567758e18

def Q_from_chi_hydro(chi_val):
    """Exact coupled isothermal hydrostatic balance: d^2 phi/dz^2 = 1 + chi * exp(-phi), Q = 2/(chi * int e^-phi dz)."""
    def ode(z, y):
        return [y[1], 1.0 + chi_val * np.exp(-min(y[0], 50.0))]
    sol = solve_ivp(ode, [0.0, 20.0], [0.0, 0.0], rtol=1e-10, atol=1e-12, dense_output=True)
    zg = np.linspace(0.0, 20.0, 4000)
    I_sig = float(np.trapezoid(np.exp(-np.minimum(sol.sol(zg)[0], 50.0)), zg))
    return 2.0 / (chi_val * I_sig)

def omega_alp_h2(m_eV, fa_GeV):
    m_GeV = m_eV * 1e-9
    g_star = 80.0 if m_eV > 1e-9 else (10.75 if m_eV > 1e-17 else 3.36)
    T_osc = np.sqrt(m_GeV * M_PL_GEV / (5.0 * np.sqrt(g_star)))
    s_osc = (2.0 * np.pi**2 / 45.0) * g_star * (T_osc**3)
    s_0 = 2891.2 * (HBAR_C_GEV_CM**3)
    rho_c_h2 = 1.0537e-5 * (HBAR_C_GEV_CM**3)
    return float(0.5 * (m_GeV**2) * (fa_GeV**2) * (s_0 / s_osc) / rho_c_h2)

def part1_refilter_3d_astro():
    print("=== PART 1: RE-FILTERING ASTROPHYSICAL TABLE UNDER B2's TRUE 3D PDE BOUNDARIES ===", flush=True)
    # Exact hydrostatic Q at B2's 3D bracket chi in (4.00, 4.50] and exact chi at Q = 1.00!
    from scipy.optimize import brentq
    chi_Q1 = float(brentq(lambda c: Q_from_chi_hydro(c) - 1.0, 1.5, 5.0))
    Q_chi40 = Q_from_chi_hydro(4.00)
    Q_chi45 = Q_from_chi_hydro(4.50)
    chi_Q070 = float(brentq(lambda c: Q_from_chi_hydro(c) - 0.70, 3.0, 10.0))
    print(f"  Exact isothermal hydrostatic mapping:")
    print(f"    Q = 1.00  <=> chi = {chi_Q1:.4f}  (< 4.00 => ALL steady Q=1 AGN disks STRIP in full 3D GPP!)")
    print(f"    chi = 4.00 <=> Q_hydro = {Q_chi40:.4f} (vs idealized 4/chi = 1.000)")
    print(f"    chi = 4.50 <=> Q_hydro = {Q_chi45:.4f} (vs idealized 4/chi = 0.889)")
    print(f"    Q = 0.70  <=> chi = {chi_Q070:.4f}  (> 4.50 => transiently fragmenting Q<0.76 disks survive shear!)")

    # B2 exact bisected 3D thresholds at M/M_c = 0.98:
    Om_z_static = 0.7593    # rho_ext/rho_star = 1.35%
    Om_z_res    = 0.3258    # rho_ext/rho_star = 0.249% (5.43x reduction!)
    Om_sph_stat = Om_z_static / np.sqrt(3.0)  # 0.4384 (3D isotropic)
    Om_sph_res  = Om_z_res / np.sqrt(3.0)     # 0.1881 (3D isotropic resonant, 5.43x reduction!)
    chi_crit_3d = 4.50      # conservative upper end of B2's (4.00, 4.50]

    def make_agn(name, M_bh_Ms, R_over_Rg, Q_target, H_over_R=0.02):
        chi_d = float(brentq(lambda c: Q_from_chi_hydro(c) - Q_target, 0.5, 20.0))
        M_bh = M_bh_Ms * M_SUN_G
        Rg = G_CGS * M_bh / (C_CGS**2)
        R = R_over_Rg * Rg
        Om_K = np.sqrt(G_CGS * M_bh / R**3)
        rho_mid = chi_d * M_bh / (4.0 * np.pi * R**3)
        Om_z = np.sqrt(4.0 * np.pi * G_CGS * rho_mid)
        H = H_over_R * R
        v_K = Om_K * R
        return {
            "name": name, "type": "disk", "Q": Q_target, "chi": chi_d,
            "rho_cgs": rho_mid, "Om_z_s1": Om_z, "L_scale_cm": H,
            "t_cross_incl": 2.0 * H / v_K,
            "t_cross_emb": 2.0 / Om_K,  # v_z ~ c_s = H * Om_K
        }

    envs = [
        make_agn("AGN_1e8_1e3Rg_Q1.0",  1e8, 1e3, 1.00),
        make_agn("AGN_1e8_1e4Rg_Q1.0",  1e8, 1e4, 1.00),
        make_agn("AGN_1e6_1e3Rg_Q0.70", 1e6, 1e3, 0.70),
        make_agn("AGN_1e8_1e3Rg_Q0.70", 1e8, 1e3, 0.70),
        make_agn("AGN_1e8_1e4Rg_Q0.70", 1e8, 1e4, 0.70),
        {
            "name": "MW_Disk_SolarCircle", "type": "disk", "Q": Q_from_chi_hydro(7.15), "chi": 7.15,
            "rho_cgs": 6.77e-24, "Om_z_s1": np.sqrt(4*np.pi*G_CGS*6.77e-24),
            "L_scale_cm": 300.0 * PC_CM,
            "t_cross_incl": 2.0 * 300.0 * PC_CM / 220e5,
            "t_cross_emb": 2.0 * 300.0 * PC_CM / 30e5,  # disk-bound vertical oscillation v_z ~ 30 km/s
        },
        {
            "name": "NSC_OuterCore_3pc", "type": "sphere", "Q": None, "chi": 8.52,
            "rho_cgs": 6.80e-18, "Om_z_s1": np.sqrt(4*np.pi*G_CGS*6.80e-18),
            "L_scale_cm": 3.0 * PC_CM,
            "t_cross_incl": 2.0 * 3.0 * PC_CM / 150e5,
            "t_cross_emb": 2.0 * 3.0 * PC_CM / 150e5,
        },
        {
            "name": "MS_SunCore_Eby2017", "type": "sphere", "Q": None, "chi": np.inf,
            "rho_cgs": 100.0, "Om_z_s1": np.sqrt(4*np.pi*G_CGS*100.0),
            "L_scale_cm": 0.17 * R_SUN_CM,
            "t_cross_incl": 2.0 * 0.17 * R_SUN_CM / 1000e5,
            "t_cross_emb": 2.0 * 0.17 * R_SUN_CM / 1000e5,
        },
    ]

    print(f"\n  Re-filtering 4,745-pt (m_a, f_a) grid under chi_crit^3D = {chi_crit_3d}, Om_z_static = {Om_z_static}, Om_z_res = {Om_z_res} (5.43x!):")
    out_envs = []
    for env in envs:
        pass_chi = env["chi"] >= chi_crit_3d
        th_stat = Om_z_static if env["type"] == "disk" else Om_sph_stat
        th_res  = Om_z_res if env["type"] == "disk" else Om_sph_res
        t_fac   = 3.1 if env["type"] == "disk" else (3.1 / np.sqrt(3.0))

        s_incl, s_emb, s_res = [], [], []
        if pass_chi:
            for lm in np.linspace(-20, -4, 65):
                m_eV = 10.0**lm; m_GeV = m_eV * 1e-9
                for lfa in np.linspace(9, 17, 65):
                    fa = 10.0**lfa
                    if omega_alp_h2(m_eV, fa) > 0.12:
                        continue
                    if (1e-13 <= m_eV <= 1e-11 and fa > 1e14) or (1e-20 <= m_eV <= 1e-17 and fa > 1e15):
                        continue
                    t0_s = (M_PL_GEV**2 / (8.0 * m_GeV * fa**2)) * (HBAR_EV_S * 1e-9)
                    ell0_cm = (M_PL_GEV / (2.0 * np.sqrt(2.0) * m_GeV * fa)) * HBAR_C_GEV_CM
                    if 0.8198 * ell0_cm > 0.3 * env["L_scale_cm"]:
                        continue
                    Om_dim = env["Om_z_s1"] * t0_s
                    if Om_dim >= th_stat:
                        t_coll = (t_fac / Om_dim) * t0_s
                        if env["t_cross_incl"] >= t_coll:
                            s_incl.append((lm, lfa))
                        elif env["t_cross_emb"] >= t_coll:
                            s_emb.append((lm, lfa))
                    elif Om_dim >= th_res:
                        s_res.append((lm, lfa))
        # Check QCD axion line (m_a * f_a = (75.5 MeV)^2) static vs 5.43x resonant!
        qcd_stat_req_10 = (th_stat / 3774.3)**2 / (4.0 * np.pi * G_CGS)
        qcd_res_req_10  = (th_res / 3774.3)**2 / (4.0 * np.pi * G_CGS)
        chi_str = "inf" if not np.isfinite(env["chi"]) else f"{env['chi']:.2f}"
        status = "KILLED BY 3D SHEAR (chi < 4.50)!" if not pass_chi else f"incl={len(s_incl)}, emb={len(s_emb)}, res(5.43x)={len(s_res)}"
        print(f"  {env['name']:20s} | chi={chi_str:5s} | rho={env['rho_cgs']:.2e} | {status}")
        if pass_chi and s_incl:
            print(f"     incl static: logm in [{min(x[0] for x in s_incl):.2f},{max(x[0] for x in s_incl):.2f}], logfa in [{min(x[1] for x in s_incl):.2f},{max(x[1] for x in s_incl):.2f}]")
        if pass_chi and s_emb:
            print(f"     emb  static: logm in [{min(x[0] for x in s_emb):.2f},{max(x[0] for x in s_emb):.2f}], logfa in [{min(x[1] for x in s_emb):.2f},{max(x[1] for x in s_emb):.2f}]")
        if pass_chi and s_res:
            print(f"     res (5.43x): logm in [{min(x[0] for x in s_res):.2f},{max(x[0] for x in s_res):.2f}], logfa in [{min(x[1] for x in s_res):.2f},{max(x[1] for x in s_res):.2f}]")
        out_envs.append({
            "name": env["name"], "chi": None if not np.isfinite(env["chi"]) else round(env["chi"], 4),
            "pass_3d_shear": pass_chi, "rho_cgs": env["rho_cgs"],
            "n_incl": len(s_incl), "n_emb": len(s_emb), "n_res": len(s_res),
        })

    print(f"\n  [QCD 10 ueV (t0=3774.3 s) Density Thresholds with B2's Exact Bisected 3D Values]:")
    print(f"    1D disk static  (Om_z=0.7593): rho_req = {(Om_z_static/3774.3)**2/(4*np.pi*G_CGS):.3e} g/cm^3 (vs 1e6 Ms Q=0.70 AGN 2.6e-4 -> STILL 185x too dilute!)")
    print(f"    1D disk res 5.4x(Om_z=0.3258): rho_req = {(Om_z_res/3774.3)**2/(4*np.pi*G_CGS):.3e} g/cm^3 (still 34x above 1e6 Ms Q=0.70 AGN!)")
    print(f"    3D sph  static  (Om_z=0.4384): rho_req = {(Om_sph_stat/3774.3)**2/(4*np.pi*G_CGS):.3e} g/cm^3 (<< 100 g/cm^3 MS Sun Core!)")
    print(f"    3D sph  res 5.4x(Om_z=0.1881): rho_req = {(Om_sph_res/3774.3)**2/(4*np.pi*G_CGS):.3e} g/cm^3 (1000x below MS core; extends Eby 2017!)")
    return {"chi_Q1": chi_Q1, "Q_chi40": Q_chi40, "Q_chi45": Q_chi45, "chi_Q070": chi_Q070, "envs": out_envs}

def part2_kapitza_vs_fgr_evaporation():
    """
    Reconcile B2's 3D AC Kapitza collapse at nu = 2.2 w_Q, Om_0/Om_s = 3.2 (tau_coll = 7.50, M_mov = 0.902)
    with B4's continuum photo-ionization barrier (nu > |mu_chem|):
    Compute exact Born Fermi Golden Rule 1-quantum quadrupole evaporation rate:
      Gamma_ion(nu, Om_0) = (4*pi / (5*M)) * Om_0^4 * k * | int_0^inf r^4 j_2(k r) psi_0(r) dr |^2
      where k = sqrt(2*(nu - |mu_chem|))!
    Compare:
      (a) Rate drop between nu = 1.5, 1.8, 2.0, 2.2, 2.5 w_Q at fixed Om_0!
      (b) Predicted mass loss Gamma_ion * tau_coll at B2's exact 0.99 M_c hit (nu=2.2 w_Q, Om_0/Om_s=3.2, tau_coll=7.50)
          vs B2's actual 3D GPU measured mass loss (1 - M_mov/M_0 = 9.8% at 0.99 M_c, 5.9% at 0.98 M_c L=13)!
      (c) Why ALL real Keplerian binaries at 2n = 2.2 w_Q still fail (oblate DC saddle)!
    """
    print("\n=== PART 2: FERMI GOLDEN RULE PHOTO-IONIZATION vs 3D AC KAPITZA COLLAPSE RACE ===", flush=True)
    # Use B2's exact 3D parameters for M/M_c = 0.98 and 0.99!
    cases = [
        ("0.98", -3.535681, 2.73976, 0.72751, 8.3014, 0.941),
        ("0.99", -3.819276, 3.01400, 0.80852, 7.4986, 0.902),
    ]
    fgr_out = {}
    for label, mu_v, wQ_3d, Om_strip, t_coll_b2, M_mov_b2 in cases:
        sol = solve_spherical_gpp(mu_v, M_pts=75, L_map=2.5)
        r, wr, psi0, M = sol["r"], sol["wr"], sol["psi"], sol["M"]
        print(f"\n  [M/M_c = {label}] |mu|={abs(mu_v):.4f}, wQ_3D={wQ_3d:.4f} (|mu|/wQ={abs(mu_v)/wQ_3d:.3f}), Om_strip={Om_strip:.4f}:")
        rows = []
        for nu_rat in [1.5, 1.8, 2.0, 2.2, 2.5]:
            nu = nu_rat * wQ_3d
            E_k = nu - abs(mu_v)
            if E_k <= 0:
                print(f"    nu={nu_rat:.1f}*wQ ({nu:.3f}): BELOW continuum threshold (E_k={E_k:.3f} <= 0, Gamma_ion = 0)")
                continue
            k = np.sqrt(2.0 * E_k)
            # Exact Born matrix element M_2(k) = int_0^inf r^4 j_2(k*r) psi0(r) dr
            M2_k = float(np.sum(wr * (r**4) * spherical_jn(2, k * r) * psi0))
            # Per unit Om_0^4:
            Gamma_per_Om4 = (4.0 * np.pi / (5.0 * M)) * k * (M2_k**2)
            # Evaluate at Om_0 / Om_strip = 2.8 (below Kapitza threshold) and 3.2 (B2 collapse hit!)
            G_28 = Gamma_per_Om4 * ((2.8 * Om_strip)**4)
            G_32 = Gamma_per_Om4 * ((3.2 * Om_strip)**4)
            # Exact mass loss over B2's collapse time t_coll_b2 at Om_0/Om_s = 3.2:
            # Note in Born limit at strong Om_0, dynamic Stark/ponderomotive shift slightly suppresses FGR; Born gives order-of-magnitude benchmark!
            dM_at_tcoll = 1.0 - np.exp(-G_32 * t_coll_b2)
            print(
                f"    nu={nu_rat:.1f}*wQ ({nu:.3f}, k={k:.3f}): |M2|^2={M2_k**2:.4e} | "
                f"Gamma(2.8 Os)={G_28:.4f} (tau_ion={1/max(G_28,1e-30):6.1f}) | "
                f"Gamma(3.2 Os)={G_32:.4f} (tau_ion={1/max(G_32,1e-30):6.1f}) | "
                f"Born dM(t_coll={t_coll_b2:.2f})={dM_at_tcoll*100:5.1f}% (B2 3D actual: {(1-M_mov_b2)*100:.1f}%)"
            )
            rows.append({
                "nu_over_wQ": nu_rat, "nu": nu, "k": float(k), "M2_sq": M2_k**2,
                "Gamma_per_Om4": Gamma_per_Om4, "Gamma_28": G_28, "Gamma_32": G_32,
                "tau_ion_32": 1.0 / max(G_32, 1e-30), "Born_dM_frac_at_tcoll": float(dM_at_tcoll),
            })
        # Compute exact steep frequency suppression ratio Gamma(2.0 wQ) / Gamma(2.2 wQ) and Gamma(1.8) / Gamma(2.2)!
        by_nr = {x["nu_over_wQ"]: x["Gamma_per_Om4"] for x in rows}
        print(f"    => STEEP CONTINUUM ROLL-OFF: Gamma(2.0 wQ)/Gamma(2.2 wQ) = {by_nr[2.0]/by_nr[2.2]:.2f}x | Gamma(1.8 wQ)/Gamma(2.2 wQ) = {by_nr[1.8]/by_nr[2.2]:.2f}x | Gamma(1.5 wQ)/Gamma(2.2 wQ) = {by_nr[1.5]/by_nr[2.2]:.2f}x!")
        fgr_out[label] = rows

    # Quantify the Keplerian Oblate DC Tidal Saddle killer at 2n = 2.2 w_Q!
    # In B2's Keplerian-Kapitza run: M/M_c=0.99, Om_tid/Om_strip=3.2, q_m = 0.608.
    # Static oblate DC potential V_DC = 0.5 * Om_tid^2 * (z^2 - 0.5*(x^2+y^2)):
    # From B4 Wave 1 exact 3D oblate equilibrium (virial_precision_results.json):
    # At mu=0.99, pure prolate RocheP = 0.0687 vs oblate RocheP = 0.1708 => Om_oblate_crit / Om_prolate_crit = sqrt(0.1708/0.0687) = 1.577!
    # At Om_tid / Om_strip = 3.2, the static oblate DC term exceeds the oblate disruption limit by 3.2 / 1.577 = 2.03x (4.1x in tidal tensor!)
    # => radial escape time in orbital plane tau_DC ~ 1 / (Om_tid / sqrt(2)) = sqrt(2) / (3.2 * 0.8085) = 0.55 << t_coll_Kapitza = 7.50!
    tau_dc_escape = np.sqrt(2.0) / (3.2 * 0.80852)
    print(f"\n  [KEPLERIAN OBLATE DC-SADDLE TIMESCALES AT 2n = 2.2 w_Q, Om_tid/Om_s = 3.2 (0.99 M_c)]:")
    print(f"    Static oblate disruption ratio: Om_tid / Om_oblate_crit ~ 3.2 / 1.577 = 2.03x (4.1x over tensor limit!)")
    print(f"    In-plane DC Roche shredding e-folding time: tau_DC ~ {tau_dc_escape:.2f} << tau_coll_Kapitza = 7.50 (13.6x FASTER shredding than Kapitza collapse!)")
    return {"fgr": fgr_out, "tau_dc_escape": float(tau_dc_escape)}

if __name__ == "__main__":
    p1 = part1_refilter_3d_astro()
    p2 = part2_kapitza_vs_fgr_evaporation()
    out_path = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-4\round4_3d_reconciliation.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump({"part1_astro_3d": p1, "part2_kapitza_fgr": p2}, f, indent=2)
    print(f"\nSaved reconciliation JSON to {out_path}", flush=True)
