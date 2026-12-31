"""
Seat B4 (Red Team Adversary) - Wave 2 Confrontation
Script 4: Confronting Seat B2's Vacuum No-Go, Positive-Laplacian Matter-Crossing Collapse,
          and Quintic Pulsation Train.

Strict hardware caps: CPU only, max 4 threads, RAM < 2 GB.
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import numpy as np
from scipy.optimize import root
from scipy.integrate import solve_ivp
import json

# Physical constants (CGS & natural GeV)
HBAR_C_GEV_CM = 1.973269804e-14
HBAR_EV_S     = 6.582119569e-16
C_CGS         = 2.99792458e10
G_CGS         = 6.67430e-8
M_PL_GEV      = 1.220890e19
GEV_TO_G      = 1.78266192e-24
M_SUN_G       = 1.98847e33
R_SUN_CM      = 6.957e10
PC_CM         = 3.08567758e18
YR_S          = 3.15576e7

# ==============================================================================
# PART 1: EXTERIOR-VACUUM ROCHE PRE-SHREDDING VS INTERIOR-CROSSING TRANSIT AUDIT
# ==============================================================================
def b2_star_units(m_eV, f_a_GeV):
    """Exact Seat B2 canonical units (theory_derivation.md Sec 1.2) at M = 0.98 M_crit."""
    m_GeV = m_eV * 1e-9
    ell0_cm = (M_PL_GEV / (2.0 * np.sqrt(2.0) * m_GeV * f_a_GeV)) * HBAR_C_GEV_CM
    t0_s = (M_PL_GEV**2 / (8.0 * m_GeV * f_a_GeV**2)) * (HBAR_EV_S * 1e-9)
    M0_g = (2.0 * np.sqrt(2.0) * M_PL_GEV * f_a_GeV / m_GeV) * GEV_TO_G
    rho0_cgs = M0_g / (ell0_cm**3)
    # Exact 3D values at M/M_crit = 0.98 from B2 summary.json:
    M_98_g = 3.517366 * M0_g
    rho_star_98 = 3.3878 * rho0_cgs
    R_rms_98_cm = 0.8198 * ell0_cm
    Om_strip_98 = 0.7275 / t0_s          # physical s^-1
    T_B_98_s = (2.0 * np.pi / 1.0763) * t0_s
    # Self-escape velocity of axion star at M = 0.98 M_crit:
    v_esc_AS_cms = np.sqrt(2.0 * G_CGS * M_98_g / R_rms_98_cm)
    # Exact physical quintic coupling kappa_6 = (16/3) * (f_a / M_Pl)^2 for cosine axion potential!
    kappa6_phys = (16.0 / 3.0) * (f_a_GeV / M_PL_GEV)**2
    # Dense core radius & period for real cosine potential: R_dense ~ ell0 * (kappa6 * M)^{1/3}
    R_dense_cm = ell0_cm * (kappa6_phys * 3.517)**(1.0/3.0)
    compton_cm = HBAR_C_GEV_CM / m_GeV
    T_dense_s = 2.0 * np.pi * (m_eV / HBAR_EV_S) * (R_dense_cm / C_CGS)**2
    # Visinelli et al. 2018 / Eby et al. 2019 dense axion star lifetime ~ 10^3 - 10^5 * m^{-1}
    tau_compton_s = HBAR_EV_S / m_eV
    return {
        "m_eV": m_eV, "f_a_GeV": f_a_GeV,
        "ell0_km": ell0_cm / 1e5, "R_rms_km": R_rms_98_cm / 1e5,
        "t0_s": t0_s, "T_B_s": T_B_98_s,
        "M_98_Msun": M_98_g / M_SUN_G,
        "rho_star_cgs": rho_star_98,
        "Om_strip_s1": Om_strip_98,
        "v_esc_AS_kms": v_esc_AS_cms / 1e5,
        "kappa6_phys": kappa6_phys,
        "kappa6_ratio_B2_over_phys": 1e-3 / kappa6_phys,
        "R_dense_m": R_dense_cm / 100.0,
        "m_R_dense": R_dense_cm / compton_cm,
        "T_dense_s": T_dense_s,
        "T_dense_over_m_inv": T_dense_s / tau_compton_s,
    }

def exterior_preshred_audit():
    print("=== PART 1A: EXTERIOR-VACUUM ROCHE PRE-SHREDDING & TRANSIT TIMESCALE AUDIT ===")
    # Host environments: (name, benchmark_key, M_host_Msun, R_host_cm, rho_local_cgs, v_inf_kms, is_disk, Q_toomre)
    benches = {
        "QCD_10ueV":   b2_star_units(10e-6, 6e11),
        "Radio_ALP":   b2_star_units(1e-9, 1e13),
        "Stellar_ALP": b2_star_units(1e-12, 1e15),
        "Fuzzy_ALP":   b2_star_units(1e-20, 1e16),
    }

    envs = [
        ("MS_Sun_Envelope",     "QCD_10ueV",   1.0,    R_SUN_CM,        2.7e-2,  220.0, False, None),
        ("MS_Sun_Core",         "QCD_10ueV",   1.0,    0.25*R_SUN_CM,   150.0,   220.0, False, None),
        ("M_Dwarf_Envelope",    "QCD_10ueV",   0.2,    0.25*R_SUN_CM,   0.5,     220.0, False, None),
        ("White_Dwarf",         "QCD_10ueV",   0.6,    8e8,             2e5,     220.0, False, None),
        ("Red_Giant_Envelope",  "Radio_ALP",   1.0,    100*R_SUN_CM,    2e-5,    220.0, False, None),
        ("Stellar_ALP_in_Sun",  "Stellar_ALP", 1.0,    R_SUN_CM,        2e-3,    220.0, False, None),
        ("AGN_Disk_Q100_1e8BH", "Radio_ALP",   1e8,    1e16,            2e-5,    5000., True,  100.0),
        ("AGN_Disk_Q1_1e8BH",   "Radio_ALP",   1e8,    1e17,            2e-5,    1500., True,  1.0),
        ("MW_Disk_Fuzzy",       "Fuzzy_ALP",   6e10,   3e20,            7e-24,   220.0, True,  0.15),
        ("NSC_Core_Fuzzy",      "Fuzzy_ALP",   3e7,    3.0*PC_CM,       2e-15,   150.0, False, None),
    ]

    results = []
    hdr = f"{'Environment':21s} | {'R_Roch/R*':9s} | {'R_AS/R*':8s} | {'dv_tid/v_e':10s} | {'t_tr/t_0':8s} | {'t_col/t_0':9s} | {'Verdict'}"
    print(hdr)
    print("-" * len(hdr))
    for name, bkey, Mh_Ms, Rh_cm, rho_loc, vinf_kms, is_disk, Q_t in envs:
        b = benches[bkey]
        Mh_g = Mh_Ms * M_SUN_G
        # Exterior vacuum tidal frequency at r = R_host:
        Om_ext_surf = np.sqrt(G_CGS * Mh_g / (Rh_cm**3))
        R_roche_cm = (G_CGS * Mh_g / (b["Om_strip_s1"]**2))**(1.0/3.0)
        R_roche_over_Rh = R_roche_cm / Rh_cm
        R_AS_over_Rh = (b["R_rms_km"] * 1e5) / Rh_cm

        # Approach velocity at R_host
        v_esc_host = np.sqrt(2.0 * G_CGS * Mh_g / Rh_cm)
        v_app = np.sqrt((vinf_kms * 1e5)**2 + v_esc_host**2)

        # Exterior vacuum tidal velocity kick accumulated from r = inf down to r = R_host:
        # dv_tid ~ int_{R_h}^{inf} (2 G M_h R_rms / r^3) dr / v(r) ~ (G M_h R_rms) / (R_h^2 * v_app)
        dv_tid_cms = (G_CGS * Mh_g * (b["R_rms_km"] * 1e5)) / (Rh_cm**2 * v_app)
        dv_over_vesc = dv_tid_cms / (b["v_esc_AS_kms"] * 1e5)

        # Interior crossing time (2*R_host / v_app) vs B2's t0 and local collapse time!
        t_transit_s = (2.0 * Rh_cm) / v_app
        t_tr_over_t0 = t_transit_s / b["t0_s"]
        # Local compressive frequency inside environment: Omega_z = sqrt(4*pi*G*rho_loc)
        Om_z_dimless = np.sqrt(4.0 * np.pi * G_CGS * rho_loc) * b["t0_s"]
        # Static 1D disk collapse threshold at 0.98 is Om_z = 0.873 (isotropic 3D is 0.873/sqrt(3) = 0.504);
        # collapse time scales as ~ 3.5 / max(Om_z, 0.5) if above threshold, else inf (needs multi-pass resonance!)
        Om_thresh = 0.873 if is_disk else 0.504
        if Om_z_dimless >= Om_thresh:
            # Approximate collapse time in units of t0: calibrated to 3.56 at Om_z=0.873 (static disk), scaling ~ 3.1/Om_z
            t_coll_over_t0 = 3.1 / Om_z_dimless
        else:
            # Below single-pass threshold: needs B2 resonant multi-crossing (~17 t0 over multiple orbits!)
            t_coll_over_t0 = 17.1

        # Verdict logic
        if R_AS_over_Rh > 0.5:
            verdict = "KILL: Star > Host (not uniform interior!)"
        elif is_disk and Q_t is not None and Q_t > 4.0:
            verdict = f"KILL: SMBH shear > Disk compression (Q={Q_t:.0f}>>1)"
        elif dv_over_vesc > 2.0 and R_roche_over_Rh > 1.5:
            verdict = "KILL: Exterior Roche Pre-Shredded!"
        elif t_tr_over_t0 < 0.5 * t_coll_over_t0:
            verdict = "KILL: Transit too brief (t_tr << t_coll)!"
        elif dv_over_vesc > 0.5 and R_roche_over_Rh > 1.2:
            verdict = "MARGINAL/STRIPPED: Strong exterior kick"
        else:
            verdict = "SURVIVES PRE-SHRED & TRANSIT!"

        print(f"{name:21s} | {R_roche_over_Rh:9.2f} | {R_AS_over_Rh:8.2e} | {dv_over_vesc:10.2e} | {t_tr_over_t0:8.3f} | {t_coll_over_t0:9.3f} | {verdict}")
        results.append({
            "env": name, "bench": bkey, "R_roche_over_Rh": float(R_roche_over_Rh),
            "R_AS_over_Rh": float(R_AS_over_Rh), "dv_over_vesc": float(dv_over_vesc),
            "t_tr_over_t0": float(t_tr_over_t0), "t_coll_over_t0": float(t_coll_over_t0),
            "Om_z_dimless": float(Om_z_dimless), "verdict": verdict
        })

    print("\n=== PART 1B: REAL AXION QUINTIC COUPLING kappa_6^phys vs B2's SIMULATED kappa_6 = 1e-3 ===")
    for k, b in benches.items():
        print(f"  {k:12s}: f_a={b['f_a_GeV']:.1e} GeV | kappa6_phys={b['kappa6_phys']:.2e} (B2 too large by {b['kappa6_ratio_B2_over_phys']:.1e}x!) | R_dense={b['R_dense_m']:.2e} m (m*R_d={b['m_R_dense']:.1f}) | T_dense={b['T_dense_s']:.2e} s ({b['T_dense_over_m_inv']:.1e} m^-1)")
    return results, benches

# ==============================================================================
# PART 2: EXACT 3D TRIAXIAL AUDIT OF COMBINED AGN-DISK + SMBH KEPLERIAN TIDE!
# ==============================================================================
def agn_disk_toomre_q_audit():
    """
    Inside a real accretion disk around an SMBH, the TOTAL external quadratic potential is:
      V_tot = 0.5 * Om_K^2 * (y^2 + z^2 - 2*x^2) + 0.5 * Om_z^2 * z^2
    where Om_z^2 = 4*pi*G*rho_disk and Om_z^2 / Om_K^2 = 4 / Q (Toomre Q!).
    In B2's dimensionless Gaussian units (Eq. 7 of theory_derivation.md, M_crit_G = 3.847649):
      E(rx, ry, rz) = (M/4)*(1/rx^2 + 1/ry^2 + 1/rz^2) - (M^2/sqrt(2*pi))*F_3d(rx,ry,rz)
                      - M^2 / (4*sqrt(2)*pi^{3/2}*rx*ry*rz) + V_ext
      where V_ext = (M/4) * [ Om_K^2 * (ry^2 + rz^2 - 2*rx^2) + Om_z^2 * rz^2 ]
    Test at M = 0.98 M_crit_G whether increasing Om_z at FIXED Q = 4*Om_K^2/Om_z^2 causes:
      - COLLAPSE (rho_c shoots up > 5x) OR
      - RADIAL ROCHE DISRUPTION along x (rx -> inf, rho_c drops)!
    """
    print("\n=== PART 2: COMBINED AGN-DISK + SMBH VACUUM SHEAR (EXACT TOOMRE-Q KILL TEST) ===")
    th, w_th = np.polynomial.legendre.leggauss(48)
    th = 0.25 * np.pi * (th + 1.0)
    w_th = 0.25 * np.pi * w_th
    u_q = np.tan(th)**2
    wq = 0.5 * w_th * 2.0 * np.tan(th) / (np.cos(th)**2)

    M_cG = np.sqrt(1.5) * np.pi
    mu = 0.98
    M = mu * M_cG
    R_cG = np.sqrt(3.0) / (2.0 * np.sqrt(np.pi))
    Rp = (R_cG / mu) * (1.0 + np.sqrt(1.0 - mu*mu))

    def grad_3d(v, Om_z, Q_val):
        x, y, z = v
        # Om_K^2 = (Q / 4) * Om_z^2
        Om_z2 = Om_z * Om_z
        Om_K2 = (Q_val / 4.0) * Om_z2
        # Self-gravity W = -(M^2/sqrt(2*pi)) * sum(wq / sqrt((u+x^2)(u+y^2)(u+z^2)))
        # Wait: check normalization at x=y=z=R: sum(wq / (u+R^2)^{3/2}) = 1/R.
        denom = np.sqrt((u_q + x*x) * (u_q + y*y) * (u_q + z*z))
        cg = M*M / np.sqrt(2.0 * np.pi)
        dW_dx = cg * np.sum(wq * x / ((u_q + x*x) * denom))
        dW_dy = cg * np.sum(wq * y / ((u_q + y*y) * denom))
        dW_dz = cg * np.sum(wq * z / ((u_q + z*z) * denom))
        ci = M*M / (4.0 * np.sqrt(2.0) * (np.pi**1.5))
        # E_qp = (M/4)*(1/x^2 + 1/y^2 + 1/z^2) => dE_qp/dx = -M/(2 x^3)
        # E_int = -ci / (x*y*z) => dE_int/dx = +ci / (x^2 y z)
        # E_ext = (M/4) * (-2*Om_K^2 x^2 + Om_K^2 y^2 + (Om_K^2 + Om_z^2) z^2)
        return np.array([
            -M/(2.0*x**3) + dW_dx + ci/(x*x*y*z) - M*Om_K2*x,
            -M/(2.0*y**3) + dW_dy + ci/(x*y*y*z) + 0.5*M*Om_K2*y,
            -M/(2.0*z**3) + dW_dz + ci/(x*y*z*z) + 0.5*M*(Om_K2 + Om_z2)*z,
        ])

    def hess_3d(v, Om_z, Q_val, h=1e-5):
        H = np.zeros((3, 3))
        for i in range(3):
            ei = np.zeros(3); ei[i] = h
            H[:, i] = (grad_3d(v+ei, Om_z, Q_val) - grad_3d(v-ei, Om_z, Q_val)) / (2*h)
        return 0.5*(H + H.T)

    q_results = []
    # Scan Q from 0 (pure isolated slab, B2's idealization!) up to Q = 100 (real inner AGN disk)
    for Q_val in [0.0, 0.25, 0.50, 0.75, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0, 100.0]:
        u = np.array([np.log(Rp)]*3)
        Om_z = 0.0
        step = 0.02
        last = (0.0, np.array([Rp, Rp, Rp]), 1.0, np.zeros(3))
        for _ in range(400):
            Om_try = Om_z + step
            sol = root(lambda ul: grad_3d(np.exp(np.clip(ul,-6,6)), Om_try, Q_val)*np.exp(np.clip(ul,-6,6)), u, tol=1e-11)
            if sol.success:
                vt = np.exp(sol.x)
                if np.all(vt > 0.05) and np.all(vt < 50.0):
                    H = hess_3d(vt, Om_try, Q_val)
                    evals, evecs = np.linalg.eigh(H)
                    if evals[0] > 1e-8:
                        Om_z = Om_try
                        u = sol.x
                        rho_rel = (Rp**3) / (vt[0]*vt[1]*vt[2])
                        last = (Om_z, vt.copy(), rho_rel, evecs[:, 0])
                        continue
            step *= 0.5
            if step < 1e-6:
                break
        Om_c, vc, rc, vsoft = last
        # Determine bifurcation type: COLLAPSE if rho_rel > 1.2 (star compressed toward saddle), DISRUPTION if rho_rel < 1.0 (stretched along x!)
        btype = "COLLAPSE_BOSENOVA" if rc > 1.15 else "RADIAL_ROCHE_DISRUPTION"
        print(f"  Q={Q_val:6.2f} (Om_z^2/Om_K^2={'inf' if Q_val==0 else f'{4/Q_val:5.2f}'}): Om_z_crit={Om_c:.4f} | xyz={np.round(vc,3)} | rho_c/rho0={rc:.4f} | {btype}")
        q_results.append({"Q": Q_val, "Om_z_crit": float(Om_c), "xyz": vc.tolist(), "rho_rel": float(rc), "outcome": btype})
    return q_results

if __name__ == "__main__":
    p1_res, benches = exterior_preshred_audit()
    p2_res = agn_disk_toomre_q_audit()
    out_path = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-4\wave2_b2_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump({"exterior_preshred": p1_res, "benches": benches, "agn_toomre_Q": p2_res}, f, indent=2)
    print(f"\nSaved Wave 2 B2 audit to {out_path}")
