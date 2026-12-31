import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import numpy as np

def rk4_steady(alpha, D, gamma_d=0.05, n_cycles=600, steps_per_cycle=128, u0=0.0, v0=0.0):
    dt = 2.0 * np.pi / steps_per_cycle
    n_steps = n_cycles * steps_per_cycle
    u, v, tau = u0, v0, 0.0
    keep_cycles = 32
    keep_start = (n_cycles - keep_cycles) * steps_per_cycle
    u_hist = np.empty(keep_cycles * steps_per_cycle)
    for i in range(n_steps):
        def acc(uu, vv, tt):
            return -gamma_d * vv - alpha * uu / np.sqrt(1.0 + uu * uu) - D * np.sin(tt)
        k1u = v; k1v = acc(u, v, tau)
        k2u = v + 0.5*dt*k1v; k2v = acc(u + 0.5*dt*k1u, k2u, tau + 0.5*dt)
        k3u = v + 0.5*dt*k2v; k3v = acc(u + 0.5*dt*k2u, k3u, tau + 0.5*dt)
        k4u = v + dt*k3v; k4v = acc(u + dt*k3u, k4u, tau + dt)
        u += (dt/6.0)*(k1u + 2*k2u + 2*k3u + k4u)
        v += (dt/6.0)*(k1v + 2*k2v + 2*k3v + k4v)
        tau += dt
        if i >= keep_start:
            u_hist[i - keep_start] = u
    vz = u_hist / np.sqrt(1.0 + u_hist**2)
    fft_vz = np.abs(np.fft.rfft(vz)) * (2.0 / len(vz))
    amps = [fft_vz[keep_cycles * k] for k in range(1, 6)]
    # Also check DC (k=0) and half-harmonic (k=0.5)
    dc = fft_vz[0] * 0.5
    subhalf = fft_vz[keep_cycles // 2]
    return np.max(np.abs(u_hist)), amps, dc, subhalf

print("=== Steady-State Check (600 cycles) for Exact Odd-Harmonic Purity ===")
for alpha, D in [(2.0, 5.0), (5.0, 8.0), (5.0, 20.0), (10.0, 50.0)]:
    umax, amps, dc, sub = rk4_steady(alpha, D, gamma_d=0.05, n_cycles=600, steps_per_cycle=128, u0=0.0, v0=0.0)
    p3_p1 = (amps[2]/amps[0])**2
    p5_p1 = (amps[4]/amps[0])**2
    p5_p3 = (amps[4]/amps[2])**2
    p2_p3 = (amps[1]/amps[2])**2
    print(f"alpha={alpha:4.1f}, D={D:4.1f}: umax={umax:6.2f}, DC={dc:.2e}, sub1/2={sub:.2e} | P3/P1={p3_p1:.4f}, P5/P1={p5_p1:.4f}, P5/P3={p5_p3:.4f}, P2/P3={p2_p3:.2e}")

# Check exact turn-off threshold D_off vs gamma_d * (4/pi) * alpha!
print("\n=== Exact Turn-Off Threshold D_off vs Analytical (4/pi)*gamma_d*alpha ===")
for alpha in [5.0, 10.0]:
    for gd in [0.02, 0.05, 0.10]:
        # Start on upper branch at D = 2*alpha and step down carefully
        u0, v0 = 3.0 * alpha, 0.0
        D_curr = 2.0 * alpha
        # Coarse-to-fine scan
        D_grid = np.linspace(1.5 * alpha, 0.02 * alpha, 60)
        D_off_num = 0.0
        for D in D_grid:
            umax, _, _, _ = rk4_steady(alpha, D, gamma_d=gd, n_cycles=200, steps_per_cycle=64, u0=u0, v0=v0)
            if umax < 1.5:
                D_off_num = D
                break
            # Re-seed close to upper branch amplitude
            u0, v0 = umax, 0.0
        D_off_ana = (4.0 / np.pi) * gd * alpha
        # Wait! On the upper branch near turn-off, u ~ alpha + D? No, check the exact turn-off condition!
        # Harmonic balance with damping:
        #   (u - alpha*v1(u))^2 + (gamma_d * u)^2 = D^2
        # Minimum of LHS over u > u_zero (where u_zero - alpha*v1(u_zero) = 0, i.e. u_zero ~ (4/pi)*alpha!)
        # At u = u_zero, first term = 0, second term = (gamma_d * u_zero)^2 => D_off = gamma_d * u_zero ~ (4/pi) * gamma_d * alpha!!
        print(f"  alpha={alpha:4.1f}, gamma_d={gd:4.2f}: D_off_num ~ {D_off_num:.3f}, analytical (4/pi)*gd*alpha = {D_off_ana:.3f}, D_on/D_off ~ {1.0/gd:.1f}")

# Check exact RSIT Conversion Probability & Luminosity Table
print("\n=== Complete Astrophysical Budget Table (RSIT Inner-Magnetosphere Boost) ===")
M_Pl = 1.22089e19
m_e = 0.51099895e-3
alpha_em = 1.0 / 137.035999
e_HL = np.sqrt(4.0 * np.pi * alpha_em)
G_to_GeV2 = (m_e ** 2 / e_HL) / 4.414005e13
GeV_inv_to_m = 1.9732698e-16
GeV_inv_to_s = 6.5821196e-25
GeV_to_kg = 1.7826619e-27
GeV_to_erg = 1.6021766e-3
M_sun_kg = 1.98847e30
G_SI = 6.67430e-11
M_NS_kg = 1.4 * M_sun_kg

for label, m_a_ueV, f_a_GeV, g_ag_GeVinv, xi, B_surf_G, P_s, mult, r_SIT_RNS in [
    ("KSVZ QCD (Galactic/Nearby)", 2.5, 2.3e12, (alpha_em/(2*np.pi*2.3e12))*1.92, 0.07, 1e15, 10.0, 1.0, 1.5),
    ("Photophilic QCD (C=30)",     2.5, 2.3e12, (alpha_em/(2*np.pi*2.3e12))*30.0, 0.07, 1e15, 10.0, 10.0, 1.5),
    ("Photophilic QCD (C=100)",    2.5, 2.3e12, (alpha_em/(2*np.pi*2.3e12))*100.0,0.07, 1e15, 10.0, 30.0, 1.5),
    ("String ALP (f=3e13,g=3e-13)",2.5, 3.0e13, 3.0e-13,                         0.07, 1e15, 10.0, 100.0, 2.0),
    ("String ALP (f=1e14,g=1e-12)",2.5, 1.0e14, 1.0e-12,                         0.10, 1e15, 10.0, 100.0, 2.0),
]:
    m_a = m_a_ueV * 1e-15
    M_crit = 10.883 * M_Pl * f_a_GeV / m_a
    R_crit = 0.173 * M_Pl / (m_a * f_a_GeV)
    M_star = xi * M_crit
    R_eq = R_crit * (1.0 + np.sqrt(1.0 - xi**2)) / xi
    R_99_m = 2.38 * R_eq * GeV_inv_to_m
    M_star_kg = M_star * GeV_to_kg
    r_Roche_m = R_99_m * (M_NS_kg / M_star_kg) ** (1.0 / 3.0)
    v_ff_Roche = np.sqrt(2.0 * G_SI * M_NS_kg / r_Roche_m)
    dt_plunge = 2.0 * R_99_m / v_ff_Roche
    Edot_stream = (M_star * GeV_to_erg) / dt_plunge

    # Tidal-focused stream amplitude boost at r_SIT (conservative impact param b = 30 km):
    b_m = max(30e3, r_SIT_RNS * 10e3)
    rho_boost = max(1.0, ((R_99_m / b_m)**2) / np.sqrt(r_Roche_m / (r_SIT_RNS * 10e3)))
    a0_star = np.sqrt(2.0 * M_star / (np.pi**1.5 * m_a**2 * R_eq**3))
    a0_stream = a0_star * np.sqrt(rho_boost)

    Omega = (2.0 * np.pi / P_s) * GeV_inv_to_s
    B_surf = B_surf_G * G_to_GeV2
    alpha_surf = 2.0 * mult * Omega * (e_HL * B_surf / m_e) / (m_a**2)
    r_lin_RNS = alpha_surf ** (1.0 / 3.0)
    B_lin = B_surf / (r_lin_RNS**3)
    B_SIT = B_surf / (r_SIT_RNS**3)

    D_over_alpha = (g_ag_GeVinv * m_a * a0_stream) / (2.0 * mult * Omega)
    D_SIT = D_over_alpha * (alpha_surf / r_SIT_RNS**3)
    # Conversion probabilities (v_r = 0.4 c at r_SIT, 0.15 c at r_lin):
    L_lin = (r_lin_RNS * 10e3 / 3.0) / GeV_inv_to_m
    L_SIT = (r_SIT_RNS * 10e3 / 3.0) / GeV_inv_to_m
    P_lin = min(1.0, 0.5 * np.pi * (g_ag_GeVinv * B_lin)**2 * L_lin / (m_a * 0.15))
    P_SIT = min(1.0, 0.5 * np.pi * (g_ag_GeVinv * B_SIT)**2 * L_SIT / (m_a * 0.4))
    boost = P_SIT / P_lin
    L_iso_10xbeam = Edot_stream * P_SIT * 10.0  # modest 10x magnetospheric beaming
    E_burst_5ms = L_iso_10xbeam * 5e-3
    print(f"\n[{label}]")
    print(f"  dt_plunge={dt_plunge:.1f} s, rho_boost={rho_boost:.1f}x, D/alpha={D_over_alpha:.2f} (need >1.27), D_SIT={D_SIT:.1e}")
    print(f"  r_lin={r_lin_RNS:.1f} R_NS -> r_SIT={r_SIT_RNS:.1f} R_NS: P_lin={P_lin:.2e} -> P_SIT={P_SIT:.2e} (BOOST = {boost:.1e}x!)")
    print(f"  L_iso(10x beam) = {L_iso_10xbeam:.2e} erg/s, E_burst(5ms) = {E_burst_5ms:.2e} erg")
