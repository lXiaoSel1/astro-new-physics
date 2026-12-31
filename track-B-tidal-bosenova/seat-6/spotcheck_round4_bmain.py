import json
import math
import pathlib
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

base_b = pathlib.Path(r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova")

json_files = {
    "b2_gpu":   base_b / "seat-2" / "round4_gpu_results.json",
    "b2_kap":   base_b / "seat-2" / "kapitza_killtest.json",
    "b4_rem":   base_b / "seat-4" / "round4_results.json",
    "b4_rec":   base_b / "seat-4" / "round4_3d_reconciliation.json",
    "b5_p1":    base_b / "seat-5" / "round4_phase1_results.json",
    "b5_p2":    base_b / "seat-5" / "round4_phase2_gpu_results.json",
}

data = {}
for k, p in json_files.items():
    print(f"[FILE] {k}: exists={p.exists()}, size={p.stat().st_size if p.exists() else 0}")
    if p.exists():
        data[k] = json.loads(p.read_text(encoding="utf-8"))

# =====================================================================
# 1. FIRST-PRINCIPLES SOLVE OF ISOTHERMAL HYDROSTATIC Q(chi) EQUATION!
#    d^2 phi / d zeta^2 = 1 + chi * exp(-phi), phi(0)=0, phi'(0)=0
#    Multiply by phi': 1/2 (phi')^2 = phi + chi*(1 - exp(-phi))
#    Check relation between Q = c_s * kappa / (pi G Sigma) and chi!
#    With Omega_z^2 = 4 pi G rho_0, kappa = Omega_K (Keplerian):
#    Sigma = 2 rho_0 H_eff, where H_eff = (c_s / Omega_K) * I(chi),
#    I(chi) = int_0^inf exp(-phi(zeta)) d zeta.
#    Then pi G Sigma = (pi G) * 2 rho_0 (c_s / Omega_K) I(chi)
#                    = (1/2) (4 pi G rho_0) (c_s / Omega_K) I(chi)
#                    = (1/2) Omega_z^2 (c_s / Omega_K) I(chi).
#    Therefore Q = c_s Omega_K / (pi G Sigma) = 2 / (chi * I(chi)) !!
# =====================================================================
def exact_Q_hydro(chi):
    # Integrate d zeta / d phi = 1 / sqrt(2*(phi + chi*(1 - exp(-phi))))
    # Wait: use exact integral over phi in (0, inf) to machine precision!
    def integrand(phi):
        denom = math.sqrt(2.0 * (phi + chi * (1.0 - math.exp(-phi))))
        return math.exp(-phi) / denom
    I_chi, err = quad(integrand, 0.0, np.inf, epsabs=1e-13, epsrel=1e-13, limit=200)
    return 2.0 / (chi * I_chi), I_chi

print("\n=== 1. FIRST-PRINCIPLES EXACT ISOTHERMAL HYDROSTATIC Q(chi) ===")
for chi in [1.93190, 2.77, 2.9165, 4.00, 4.50, 5.15]:
    Q, I_val = exact_Q_hydro(chi)
    print(f"  chi={chi:7.5f} -> I(chi)={I_val:.8f}, Q_exact={Q:.6f}, Q_naive(4/chi)={4.0/chi:.6f}")

chi_Q1 = brentq(lambda c: exact_Q_hydro(c)[0] - 1.0, 0.5, 10.0, xtol=1e-12)
chi_Q07 = brentq(lambda c: exact_Q_hydro(c)[0] - 0.7, 0.5, 20.0, xtol=1e-12)
print(f"  EXACT chi(Q=1.00) = {chi_Q1:.8f}  (B4 rem said 2.77; B4 rec said 2.9165!)")
print(f"  EXACT chi(Q=0.70) = {chi_Q07:.8f}  (B4 rec said 5.15!)")

# Check what equation gives 2.77 vs 2.9165!
# Could 2.77 come from finite z_max truncation or Spitzer/Gaussian approx?
# Check B4's round4_results.json and round4_3d_reconciliation.json!
print("\n=== 2. CHECK B4 JSONs FOR 2.77 vs 2.9165 ===")
print("  b4_rem top keys:", list(data["b4_rem"].keys()))
print("  b4_rec top keys:", list(data["b4_rec"].keys()))

# =====================================================================
# 2. FIRST-PRINCIPLES PAUL TRAP & KEPLERIAN q_m < 8/9 & STATIC c_exact
# =====================================================================
print("\n=== 3. PAUL TRAP, KEPLERIAN q_m < 8/9 & c_exact NORMALIZATION ===")
# B4 exact raw values:
M_c_b4 = data["b4_rem"]["module1_exact_pde"]["M_crit"] if "module1_exact_pde" in data["b4_rem"] else None
print("  Inspecting B4 & B5 exact static PDE keys:")
for k in data["b4_rem"]:
    v = data["b4_rem"][k]
    if isinstance(v, dict):
        print(f"    b4_rem[{k}]: {list(v.keys())[:12]}")
for k in data["b5_p1"]:
    v = data["b5_p1"][k]
    if isinstance(v, dict):
        print(f"    b5_p1[{k}]: {list(v.keys())[:12]}")

# Direct numerical check of Paul Trap at nu=6.631, Om0=2.587
nu_k = 6.631
om0_k = 2.587
c_xy = (om0_k**4) / (4.0 * nu_k**2)
c_z = 4.0 * c_xy
lap_pond = 3.0 * (om0_k**4) / (nu_k**2)
print(f"  Paul Trap (nu={nu_k}, Om0={om0_k}): c_xy={c_xy:.6f}, c_z={c_z:.6f}, lap={lap_pond:.6f}")

# Check Keplerian q_m for B2 (wQ=3.014) and B5 (wQ=3.0883)
# Wait: check exact Om_strip used by B2 and B5!
for qm in [0.342, 0.608, 0.858, 0.5799, 8.0/9.0]:
    coeff = -0.25 + (9.0/32.0) * qm
    print(f"  Keplerian q_m={qm:.4f} -> V_eff_plane coeff = {coeff:+.6f}")

# Check exact normalization identity: c_exact = C_B2 / ((4*pi/27) * R_rms^6 / M_c^2)
R_rms_b4 = 0.6787722211
M_c_exact = 3.5892055430
C_B2_b4 = 0.02166736
norm_factor = (4.0 * math.pi / 27.0) * (R_rms_b4**6) / (M_c_exact**2)
c_rms_recomp = C_B2_b4 / norm_factor
c_raw_recomp = C_B2_b4 / ((R_rms_b4**6) / (M_c_exact**2))
print(f"  Recomputed from C_B2={C_B2_b4}: c_raw={c_raw_recomp:.6f}, c_rms={c_rms_recomp:.6f}")
C_B2_b5 = 0.07776672 / M_c_exact
c_rms_b5 = C_B2_b5 / ((4.0 * math.pi / 27.0) * (0.67877207**6) / (M_c_exact**2))
print(f"  Recomputed from B5 M2=0.07776672: C_B2={C_B2_b5:.8f}, c_rms={c_rms_b5:.6f}, diff vs B4={abs(c_rms_recomp-c_rms_b5)/c_rms_recomp*100:.5f}%")

# Check resonant density reduction factor & relative bracket widths
om_st_lo, om_st_hi = 0.7503, 0.7683
om_rs_lo, om_rs_hi = 0.3167, 0.3349
om_st_mid, om_st_err = 0.5*(om_st_lo+om_st_hi), 0.5*(om_st_hi-om_st_lo)
om_rs_mid, om_rs_err = 0.5*(om_rs_lo+om_rs_hi), 0.5*(om_rs_hi-om_rs_lo)
ratio_mid = (om_st_mid / om_rs_mid)**2
ratio_lo = (om_st_lo / om_rs_hi)**2
ratio_hi = (om_st_hi / om_rs_lo)**2
ratio_lin_err = ratio_mid * 2.0 * math.sqrt((om_st_err/om_st_mid)**2 + (om_rs_err/om_rs_mid)**2)
print(f"\n=== 4. RESONANT BRACKET PRECISION CHECK ===")
print(f"  Static:   {om_st_mid:.4f} +/- {om_st_err:.4f} (rel half-width = {om_st_err/om_st_mid*100:.2f}%)")
print(f"  Resonant: {om_rs_mid:.4f} +/- {om_rs_err:.4f} (rel half-width = {om_rs_err/om_rs_mid*100:.2f}%)")
print(f"  Density ratio (Om_st/Om_rs)^2: mid={ratio_mid:.3f}, quad-err=+/-{ratio_lin_err:.3f}, strict min/max=[{ratio_lo:.3f}, {ratio_hi:.3f}] (worst-case +/-{0.5*(ratio_hi-ratio_lo):.3f})")

# =====================================================================
# 3. SCAN B2 & B5 GPU JSONs FOR EXACT NUMBERS
# =====================================================================
print("\n=== 5. B2 & B5 GPU JSON STRUCTURE & KEY VALUES ===")
print("  b2_gpu keys:", list(data["b2_gpu"].keys()))
print("  b2_kap keys:", list(data["b2_kap"].keys()))
print("  b5_p2  keys:", list(data["b5_p2"].keys()))

# Check B4's round4_remediation.md vs round4_3d_reconciliation.md for exact code causing 2.77 vs 2.9165
for fn in [
    base_b / "seat-4" / "round4_exact_theory_and_astro.py",
    base_b / "seat-4" / "round4_3d_reconciliation.py",
]:
    txt = fn.read_text(encoding="utf-8", errors="replace")
    lines = txt.splitlines()
    hits = [(i+1, l.strip()) for i, l in enumerate(lines) if any(w in l for w in ["2.77", "2.91", "hydro", "exp(-phi)", "d2phi", "Q_from", "eta_Q1", "chi_Q1", "chi_for_Q"])]
    print(f"\n  [{fn.name}] hydrostatic hits (first 15):")
    for ln, s in hits[:15]:
        print(f"    L{ln}: {s}")

# Check for any leftover stale terms across all 5 Round-4 markdown reports!
print("\n=== 6. STALE CLAIM / RETRACTION GREP ACROSS ALL 5 ROUND-4 REPORTS ===")
reports = [
    base_b / "seat-2" / "round4_report.md",
    base_b / "seat-4" / "round4_remediation.md",
    base_b / "seat-4" / "round4_3d_reconciliation.md",
    base_b / "seat-5" / "round4_phase1_report.md",
    base_b / "seat-5" / "round4_phase2_gpu_report.md",
]
patterns = ["Global First", "028", "099", "Braaten", "17/8", "-9/8", "Eby", "1701.01476", "Lai", "Glennon", "Chaika", "2e-5", "2.10", "256.8", "rc > 1.15"]
for rp in reports:
    txt = rp.read_text(encoding="utf-8")
    found = {p: txt.count(p) for p in patterns if txt.count(p) > 0}
    print(f"  {rp.parent.name}/{rp.name}: {found}")
