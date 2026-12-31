import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import numpy as np

# High-accuracy Gauss-Legendre quadrature on [0, pi/2]
_GL_X, _GL_W = np.polynomial.legendre.leggauss(128)
_TH = 0.25 * np.pi * (_GL_X + 1.0)
_WT = 0.25 * np.pi * _GL_W
_SIN2 = np.sin(_TH) ** 2

def K_avg(eta):
    """Exact <sqrt(1 + eta^2 sin^2 th)> over [0, 2*pi]."""
    eta = np.asarray(eta, dtype=float)
    s = np.sqrt(1.0 + (eta[..., None] ** 2) * _SIN2)
    return (2.0 / np.pi) * np.sum(s * _WT, axis=-1)

def v1_func(eta):
    """Exact fundamental Fourier harmonic of relativistic 1D velocity:
    v1(eta) = (4/pi) int_0^{pi/2} (eta sin^2 th / sqrt(1 + eta^2 sin^2 th)) dth
    Note: exact identity dK/deta == 0.5 * v1(eta).
    """
    eta = np.asarray(eta, dtype=float)
    integrand = (eta[..., None] * _SIN2) / np.sqrt(1.0 + (eta[..., None] ** 2) * _SIN2)
    return (4.0 / np.pi) * np.sum(integrand * _WT, axis=-1)

def dv1_deta(eta):
    """Exact derivative dv1/deta = (4/pi) int_0^{pi/2} (sin^2 th / (1 + eta^2 sin^2 th)^{3/2}) dth."""
    eta = np.asarray(eta, dtype=float)
    integrand = _SIN2 / (1.0 + (eta[..., None] ** 2) * _SIN2) ** 1.5
    return (4.0 / np.pi) * np.sum(integrand * _WT, axis=-1)

def bisect(f, a, b, tol=1e-12, maxiter=100):
    fa, fb = f(a), f(b)
    if fa * fb > 0:
        raise ValueError(f"Root not bracketed: f({a})={fa}, f({b})={fb}")
    for _ in range(maxiter):
        m = 0.5 * (a + b)
        fm = f(m)
        if abs(fm) < tol or 0.5 * (b - a) < tol:
            return m
        if fa * fm <= 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return 0.5 * (a + b)

def find_D_crit(alpha):
    """Find fold bifurcation point where dg/deta = 1 - alpha * dv1/deta = 0 for alpha > 1."""
    if alpha <= 1.0:
        return 0.0, 0.0
    hi = 1.0
    while 1.0 - alpha * dv1_deta(hi) < 0.0:
        hi *= 2.0
    eta_f = bisect(lambda x: 1.0 - alpha * dv1_deta(x), 0.0, hi)
    D_c = alpha * v1_func(eta_f) - eta_f
    return D_c, eta_f

print("=== 1. Exact Identity & Small-eta Expansion Checks ===")
for eta in [0.01, 0.1, 1.0, 5.0, 20.0]:
    eps = 1e-6 * max(1.0, eta)
    dK = (K_avg(eta + eps) - K_avg(eta - eps)) / (2 * eps)
    v1 = v1_func(eta)
    print(f"eta={eta:6.2f}: dK/deta={dK:.10f}, 0.5*v1={0.5*v1:.10f}, err={abs(dK - 0.5*v1):.2e}")

eta_test = 1e-2
print(f"Small-eta quartic coeff check: (K - 1 - eta^2/4)/eta^4 = {(K_avg(eta_test)-1-0.25*eta_test**2)/eta_test**4:.8f} vs -3/64 = {-3/64:.8f}")

print("\n=== 2. Exact Fold Bifurcation Threshold D_crit(alpha) ===")
for alpha in [1.01, 1.05, 1.1, 1.2, 1.5, 2.0, 5.0, 10.0, 50.0, 100.0]:
    Dc, etaf = find_D_crit(alpha)
    delta = alpha - 1.0
    # Small-delta analytical approximation:
    # g(eta) ~ -delta*eta + (3/8)*alpha*eta^3 => eta_f ~ sqrt(8*delta/(9*alpha))
    # D_c ~ (2/3) * delta * sqrt(8*delta/(9*alpha)) = (4*sqrt(2)/(9*sqrt(alpha))) * delta^(3/2)
    Dc_small = (4.0 * np.sqrt(2.0) / (9.0 * np.sqrt(alpha))) * (delta ** 1.5)
    print(f"alpha={alpha:6.2f}: D_crit={Dc:9.5f}, eta_fold={etaf:7.4f}, D_c/alpha={Dc/alpha:.4f} (asymp 4/pi={4/np.pi:.4f}), small-d approx={Dc_small:.5f}")

# =============================================================================
# 3. Physical Numbers: Dilute Axion Star + Magnetar Magnetosphere
# =============================================================================
print("\n=== 3. Physical Scalings: QCD Axion vs String-Scale ALP in Magnetar ===")
# Natural units: GeV, with conversions:
GeV_to_eV = 1e9
GeV_inv_to_m = 1.9732698e-16
GeV_inv_to_s = 6.5821196e-25
GeV_to_kg = 1.7826619e-27
GeV_to_erg = 1.6021766e-3
M_sun_kg = 1.98847e30
M_Pl = 1.22089e19       # G^(-1/2) in GeV
m_e = 0.51099895e-3     # GeV
alpha_em = 1.0 / 137.035999
e_HL = np.sqrt(4.0 * np.pi * alpha_em)  # Heaviside-Lorentz e ~ 0.30282
# Magnetic field conversion:
# 1 G in Heaviside-Lorentz GeV^2:
# Recall B_QED = m_e^2 / e_HL = (0.511e-3)^2 / 0.30282 = 8.622e-7 GeV^2 corresponds to 4.414e13 G!
# Check: 1 G = 8.622e-7 / 4.414e13 = 1.953e-20 GeV^2 !!
G_to_GeV2 = (m_e ** 2 / e_HL) / 4.414005e13
print(f"Check 1 G in HL GeV^2 = {G_to_GeV2:.4e} (standard 1.95e-20)")

# Exact Gaussian variational coefficients for dilute axion star (Chavanis 2011, PRD 84, 043531):
# Ansatz: |psi(r)|^2 = N / (pi^(3/2) R^3) * exp(-r^2 / R^2), M = N * m_a
# Energy functional:
#   E(R) = (3/4) * M / (m_a^2 R^2) - (1 / sqrt(2*pi)) * G M^2 / R - (1 / (32 * (2*pi)^(3/2))) * (M^2 / (m_a^2 f_a^2 R^3))
# Wait: let's double check EVERY Gaussian integral!
#   int d^3r |psi|^2 = N
#   int d^3r |grad psi|^2 / (2 m_a) = (3/4) N / (m_a R^2) = (3/4) M / (m_a^2 R^2)
#   - (1/2) G m_a^2 int int |psi(r)|^2 |psi(r')|^2 / |r-r'| = - (1 / sqrt(2*pi)) G M^2 / R  (since 1/sqrt(2*pi) = 0.39894)
#   H_self = - (1 / (16 f_a^2)) int d^3r |psi|^4
#     int d^3r (N / (pi^(3/2) R^3))^2 exp(-2 r^2 / R^2) = N^2 / (pi^3 R^6) * (pi/2)^(3/2) R^3 = N^2 / ((2*pi)^(3/2) R^3)
#     So E_self = - (1 / (16 * (2*pi)^(3/2))) * (M^2 / (m_a^2 f_a^2 R^3)) !!
# Let's check M_crit and R_crit from dE/dR = 0 and d^2E/dR^2 = 0!
#   Write E(R) = A / R^2 - B / R - C / R^3
#   dE/dR = -2A/R^3 + B/R^2 + 3C/R^4 = 0  =>  B R^2 - 2 A R + 3 C = 0
#   Critical point (discriminant = 0): A^2 = 3 B C, R_crit = A / B = sqrt(3 C / B)!
A_coeff = 0.75
B_coeff = 1.0 / np.sqrt(2.0 * np.pi)
C_coeff = 1.0 / (16.0 * (2.0 * np.pi) ** 1.5)
# A = A_coeff * M / m_a^2; B = B_coeff * M^2 / M_Pl^2; C = C_coeff * M^2 / (m_a^2 f_a^2)
# A^2 = 3 B C => A_coeff^2 M^2 / m_a^4 = 3 B_coeff C_coeff M^4 / (M_Pl^2 m_a^2 f_a^2)
# => M_crit = (A_coeff / sqrt(3 B_coeff C_coeff)) * (M_Pl f_a / m_a)
M_crit_pref = A_coeff / np.sqrt(3.0 * B_coeff * C_coeff)
# R_crit = A / B = (A_coeff / B_coeff) * (M_Pl^2 / (M_crit m_a^2)) = sqrt(3 C_coeff / B_coeff) * M_Pl / (m_a f_a)
R_crit_pref = np.sqrt(3.0 * C_coeff / B_coeff)
# Central field amplitude a_0 at R_crit:
#   rho_0 = (1/2) m_a^2 a_0^2 = M_crit / (pi^(3/2) R_crit^3)
#   => a_0 = sqrt(2 M_crit / (pi^(3/2) m_a^2 R_crit^3)) = sqrt(2 M_crit_pref / (pi^(3/2) R_crit_pref^3)) * (f_a^2 / M_Pl)
a0_crit_pref = np.sqrt(2.0 * M_crit_pref / (np.pi ** 1.5 * R_crit_pref ** 3))
print(f"Gaussian variational exact prefactors (M_Pl = G^-1/2):")
print(f"  M_crit = {M_crit_pref:.3f} * M_Pl * f_a / m_a  (exact ODE is ~10.15; Gaussian is {M_crit_pref:.3f})")
print(f"  R_crit (Gaussian sigma) = {R_crit_pref:.3f} * M_Pl / (m_a * f_a)  (R_99 ~ 2.38*R_crit = {2.38*R_crit_pref:.3f})")
print(f"  a0_crit = {a0_crit_pref:.3f} * f_a^2 / M_Pl")

def analyze_model(name, m_a_ueV, f_a_GeV, C_agamma, B_surf_G=1e15, P_spin_s=5.0, xi=0.5, mult=10.0):
    m_a = m_a_ueV * 1e-15 # GeV
    g_ag = (alpha_em / (2.0 * np.pi * f_a_GeV)) * C_agamma # GeV^-1
    nu_a_MHz = (m_a / (2.0 * np.pi * GeV_inv_to_s)) * 1e-6

    M_crit = M_crit_pref * M_Pl * f_a_GeV / m_a # GeV
    R_crit = R_crit_pref * M_Pl / (m_a * f_a_GeV) # GeV^-1
    # For sub-critical mass M = xi * M_crit (0 < xi < 1):
    # Equilibrium radius on stable dilute branch: R_eq = R_crit * (1 + sqrt(1 - xi^2)) / xi
    R_eq = R_crit * (1.0 + np.sqrt(1.0 - xi**2)) / xi
    M_star = xi * M_crit
    a0_star = np.sqrt(2.0 * M_star / (np.pi**1.5 * m_a**2 * R_eq**3))

    # Breathing mode frequency on stable branch (from Gaussian Lagrangian L = (3/4) M R_dot^2 - E(R)):
    # Wait: kinetic energy of breathing ansatz psi ~ R^(-3/2) exp(-r^2/(2R^2) + i b r^2):
    #   b = m_a R_dot / (2 R)  =>  T = int (1/(2 m_a)) |2 b r|^2 |psi|^2 = (3/4) M R_dot^2!
    #   d^2E / dR^2 = 6 A / R^4 - 2 B / R^3 - 12 C / R^5
    #   At equilibrium (B R^2 = 2 A R - 3 C):
    #   E''(R_eq) = (2/R_eq^4) * (A - 3C/R_eq) = (2 A / R_eq^4) * sqrt(1 - xi^2) / (1 + sqrt(1 - xi^2)) ... wait let's compute directly!
    A = A_coeff * M_star / m_a**2
    B = B_coeff * M_star**2 / M_Pl**2
    C = C_coeff * M_star**2 / (m_a**2 * f_a_GeV**2)
    Epp = 6*A/R_eq**4 - 2*B/R_eq**3 - 12*C/R_eq**5
    omega_br = np.sqrt(Epp / (1.5 * M_star)) # since M_eff = 3/2 * M_star in (1/2) M_eff R_dot^2!
    T_br_s = (2.0 * np.pi / omega_br) * GeV_inv_to_s

    # Roche radius around 1.4 M_sun NS:
    M_star_kg = M_star * GeV_to_kg
    R_eq_km = R_eq * GeV_inv_to_m * 1e-3
    R_99_km = 2.38 * R_eq_km
    r_Roche_km = R_99_km * ((1.4 * M_sun_kg) / M_star_kg) ** (1.0 / 3.0)

    # Magnetar resonance radius where omega_p = m_a (with pair multiplicity mult):
    # n_GJ(r) = 2 * Omega * B(r) / e_HL (in HL natural units!)
    # omega_p^2(r) = e_HL^2 * mult * n_GJ(r) / m_e = 2 * mult * Omega * e_HL * B(r) / m_e = 2 * mult * Omega * omega_c(r)
    Omega = (2.0 * np.pi / P_spin_s) * GeV_inv_to_s # GeV
    B_surf = B_surf_G * G_to_GeV2
    omega_c_surf = e_HL * B_surf / m_e
    alpha_surf = (2.0 * mult * Omega * omega_c_surf) / (m_a ** 2)
    r_res_RNS = alpha_surf ** (1.0 / 3.0) # since B(r) ~ (R_NS/r)^3
    r_res_km = 10.0 * r_res_RNS
    B_res_G = B_surf_G / (r_res_RNS ** 3)
    B_res = B_res_G * G_to_GeV2

    # Key dimensionless numbers AT r_res (alpha = 1):
    # 1. Drive D_res = (omega_c(r_res) / m_a) * (g_ag * a0_star)
    D_res = (e_HL * B_res / (m_e * m_a)) * (g_ag * a0_star)
    # 2. Ratio D / alpha = J_a / (mult * J_GJ) = g_ag * m_a * a0_star / (2 * mult * Omega)  (INDEPENDENT of r!)
    D_over_alpha = (g_ag * m_a * a0_star) / (2.0 * mult * Omega)
    # 3. Perturbative quartic enhancement R_lambda(alpha) * (1 - alpha)^4 / (3 * alpha):
    #    R_lam_pref = (omega_c / m_a)^2 * (g B / m_a)^2 * (g f_a)^2
    R_lam_pref_res = ((e_HL * B_res / (m_e * m_a)) * (g_ag * B_res / m_a) * (g_ag * f_a_GeV)) ** 2
    # Also evaluate at r = max(2 R_NS, r_Roche) or r = 0.5 * r_res (deep overdense, alpha = 8):
    r_test_RNS = max(2.0, 0.5 * r_res_RNS)
    B_test = B_surf / (r_test_RNS ** 3)
    alpha_test = alpha_surf / (r_test_RNS ** 3)
    D_test = (e_HL * B_test / (m_e * m_a)) * (g_ag * a0_star)
    R_lam_test = (3.0 * alpha_test / (1.0 - alpha_test)**4) * ((e_HL * B_test / (m_e * m_a)) * (g_ag * B_test / m_a) * (g_ag * f_a_GeV)) ** 2

    # Check non-perturbative energy density ratio:
    # u_bind_star ~ (1/64) (m_a^2 / f_a^2) a0^4  (internal self-interaction energy density at center)
    # u_pl_res = n_e(r_res) * m_e = m_a^2 m_e^2 / e_HL^2
    u_self_center = (1.0 / 64.0) * (m_a**2 / f_a_GeV**2) * a0_star**4
    u_pl_res = (m_a**2 * m_e**2) / (e_HL**2)
    # Exact saturation potential depth at alpha = 0.9 vs u_bind:
    # |delta H_pl| ~ (m_a^2 m_e^2 / e_HL^2) * D_res * alpha  (at D ~ 1)

    print(f"\n--- {name} (m_a={m_a_ueV} ueV [{nu_a_MHz:.0f} MHz], f_a={f_a_GeV:.1e} GeV, C={C_agamma}, xi={xi}, mult={mult}) ---")
    print(f"  M_star = {M_star_kg/M_sun_kg:.2e} M_sun ({M_star*GeV_to_erg:.2e} erg), R_eq(gauss)={R_eq_km:.2f} km (R_99={R_99_km:.2f} km)")
    print(f"  T_breathing = {T_br_s:.3e} s,  r_Roche = {r_Roche_km:.1f} km ({r_Roche_km/10:.1f} R_NS)")
    print(f"  r_res (wp=ma) = {r_res_km:.1f} km ({r_res_RNS:.1f} R_NS), B(r_res) = {B_res_G:.2e} G")
    print(f"  g_ag * a0 = {g_ag*a0_star:.2e},  D(r_res) = {D_res:.3e},  D/alpha = J_a/(M*J_GJ) = {D_over_alpha:.3e}")
    print(f"  R_lambda prefactor at r_res [x 3a/(1-a)^4] = {R_lam_pref_res:.3e}")
    print(f"  At r={r_test_RNS:.1f} R_NS (alpha={alpha_test:.1f}): D={D_test:.3e}, R_lambda_pert={R_lam_test:.3e}")
    print(f"  Energy density check at r_res: u_pl_res / u_self_center = {u_pl_res / u_self_center:.3e}")
    print(f"  Linear conversion prob P_lin at r_res (v=0.1c): {(0.5*np.pi)*(g_ag*B_res)**2 * (r_res_km*1e3/(3*GeV_inv_to_m)) / (m_a * 0.1):.3e}")

analyze_model("Standard KSVZ QCD Axion (xi=0.5)", 2.5, 2.3e12, 1.92, B_surf_G=1e15, P_spin_s=10.0, xi=0.5, mult=1.0)
analyze_model("Standard KSVZ QCD Axion (xi=0.1)", 2.5, 2.3e12, 1.92, B_surf_G=1e15, P_spin_s=10.0, xi=0.1, mult=1.0)
analyze_model("Photophilic QCD Axion (C=30, xi=0.5)", 2.5, 2.3e12, 30.0, B_surf_G=1e15, P_spin_s=5.0, xi=0.5, mult=10.0)
analyze_model("String/GUT ALP (f_a=1e14, g=1e-13)", 2.5, 1.0e14, 1e-13/(alpha_em/(2*np.pi*1e14)), B_surf_G=1e15, P_spin_s=5.0, xi=0.5, mult=10.0)
analyze_model("String/GUT ALP (f_a=1e15, g=1e-12)", 2.5, 1.0e15, 1e-12/(alpha_em/(2*np.pi*1e15)), B_surf_G=1e15, P_spin_s=5.0, xi=0.5, mult=100.0)
analyze_model("String/GUT ALP (f_a=3e15, g=1e-12)", 2.5, 3.0e15, 1e-12/(alpha_em/(2*np.pi*3e15)), B_surf_G=1e15, P_spin_s=5.0, xi=0.5, mult=100.0)
