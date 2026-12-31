import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import numpy as np

# =============================================================================
# Exact Time-Domain RK4 Integration of the Relativistic Axion-Plasma Equation:
#   u'' + gamma_d * u' + alpha * u / sqrt(1 + u^2) = -D * sin(tau)
# where u = e A_z / m_e, tau = m_a * t, alpha = wp0^2 / m_a^2, D = (wc/ma)*(g a0).
# =============================================================================

def rk4_integrate(alpha, D, gamma_d=0.05, n_cycles=120, steps_per_cycle=64, u0=0.0, v0=0.0):
    dt = 2.0 * np.pi / steps_per_cycle
    n_steps = n_cycles * steps_per_cycle
    u = u0
    v = v0
    tau = 0.0
    # Store last 32 cycles for steady-state analysis
    keep_start = (n_cycles - 32) * steps_per_cycle
    u_hist = np.empty(n_steps - keep_start)
    v_hist = np.empty(n_steps - keep_start)
    for i in range(n_steps):
        def acc(uu, vv, tt):
            return -gamma_d * vv - alpha * uu / np.sqrt(1.0 + uu * uu) - D * np.sin(tt)
        k1u = v
        k1v = acc(u, v, tau)
        k2u = v + 0.5 * dt * k1v
        k2v = acc(u + 0.5 * dt * k1u, k2u, tau + 0.5 * dt)
        k3u = v + 0.5 * dt * k2v
        k3v = acc(u + 0.5 * dt * k2u, k3u, tau + 0.5 * dt)
        k4u = v + dt * k3v
        k4v = acc(u + dt * k3u, k4u, tau + dt)
        u += (dt / 6.0) * (k1u + 2.0 * k2u + 2.0 * k3u + k4u)
        v += (dt / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
        tau += dt
        if i >= keep_start:
            u_hist[i - keep_start] = u
            v_hist[i - keep_start] = v
    return u_hist, v_hist, dt

# 1. Hysteresis Sweep in D for alpha = 2.0 and alpha = 5.0 (Exact ODE vs Harmonic Balance!)
print("=== 1. Exact Time-Domain Fold Bifurcation & Hysteresis Sweep ===")
for alpha, D_list, D_hb in [
    (2.0, [0.1, 0.3, 0.45, 0.50, 0.52, 0.54, 0.56, 0.60, 0.80, 1.50], 0.52955),
    (5.0, [0.5, 1.5, 2.5, 3.0, 3.15, 3.25, 3.40, 3.60, 4.00, 6.00], 3.20733),
]:
    print(f"\n--- alpha = {alpha} (Harmonic-balance D_crit = {D_hb:.4f}, gamma_d = 0.05) ---")
    # Adiabatic upward sweep (carrying state forward from small D!)
    u0, v0 = 0.0, 0.0
    for D in D_list:
        uh, vh, dt = rk4_integrate(alpha, D, gamma_d=0.05, n_cycles=140, steps_per_cycle=64, u0=u0, v0=v0)
        u0, v0 = uh[-1], vh[-1]
        u_max = np.max(np.abs(uh))
        e_rms = np.sqrt(np.mean(vh**2))  # E_z normalized to m_e m_a / e
        # Compute plasma current vz = u / sqrt(1 + u^2) harmonics via FFT
        vz = uh / np.sqrt(1.0 + uh**2)
        fft_vz = np.abs(np.fft.rfft(vz)) * (2.0 / len(vz))
        # Fundamental is bin 32 (since 32 cycles kept!)
        h1, h2, h3, h4, h5 = fft_vz[32], fft_vz[64], fft_vz[96], fft_vz[128], fft_vz[160]
        state = "UPPER (TRANSPARENT)" if u_max > 2.5 * (D / (alpha - 1.0)) and u_max > 1.5 else "SCREENED"
        print(f"  D={D:5.2f}: u_max={u_max:8.3f}, E_rms={e_rms:8.3f} | vz harmonics (1,2,3,4,5)=({h1:.3f},{h2:.4f},{h3:.3f},{h4:.4f},{h5:.3f}) [{state}]")

# 2. Check Downward Sweep (True Hysteresis Bistability!) for alpha = 5.0
print("\n=== 2. Downward Sweep Hysteresis Check (alpha = 5.0, gamma_d = 0.05) ===")
uh, vh, dt = rk4_integrate(5.0, 6.0, gamma_d=0.05, n_cycles=140, steps_per_cycle=64, u0=12.0, v0=0.0)
u0, v0 = uh[-1], vh[-1]
for D in [6.0, 4.0, 3.0, 2.0, 1.0, 0.5, 0.3, 0.2, 0.1]:
    uh, vh, dt = rk4_integrate(5.0, D, gamma_d=0.05, n_cycles=140, steps_per_cycle=64, u0=u0, v0=v0)
    u0, v0 = uh[-1], vh[-1]
    u_max = np.max(np.abs(uh))
    print(f"  Downward D={D:4.2f}: u_max={u_max:8.3f}")

# 3. Exact Odd-Harmonic Power Ratios in Post-Breakthrough Regime (alpha=5.0, D=8.0 and D=20.0)
print("\n=== 3. Exact Time-Domain Odd-Harmonic Spectrum (Zero Even Harmonics!) ===")
for alpha, D in [(2.0, 5.0), (5.0, 8.0), (5.0, 20.0), (10.0, 50.0)]:
    uh, vh, dt = rk4_integrate(alpha, D, gamma_d=0.05, n_cycles=160, steps_per_cycle=128, u0=D+alpha, v0=0.0)
    vz = uh / np.sqrt(1.0 + uh**2)
    fft_vz = np.abs(np.fft.rfft(vz)) * (2.0 / len(vz))
    # 32 cycles kept -> fundamental is bin 32
    bins = [32 * k for k in range(1, 8)]
    amps = [fft_vz[b] for b in bins]
    p3_p1 = (amps[2] / amps[0]) ** 2
    p5_p1 = (amps[4] / amps[0]) ** 2
    p5_p3 = (amps[4] / amps[2]) ** 2
    p2_p3 = (amps[1] / amps[2]) ** 2
    print(f"  alpha={alpha:4.1f}, D={D:4.1f}: u_max={np.max(np.abs(uh)):6.2f} | P3/P1={p3_p1:.4f}, P5/P1={p5_p1:.4f}, P5/P3={p5_p3:.4f}, P2/P3={p2_p3:.2e}")

# 4. Macroscopic Episodic Burst Train Simulation:
#    Sub-critical KSVZ QCD Axion Stream (xi = 0.08 -> plunge duration ~ 65-110 s)
#    passing through a rotating magnetar (P = 11.8 s, oblique dipole null-charge gate)
#    coupled to pair-cascade millisecond quench!
print("\n=== 4. Macroscopic Burst-Train Timing & Energy Scaling Check ===")
# Check exact plunge duration and tidal compression across xi in [0.04, 0.5]
M_Pl = 1.22089e19
GeV_inv_to_m = 1.9732698e-16
GeV_to_kg = 1.7826619e-27
GeV_to_erg = 1.6021766e-3
M_sun_kg = 1.98847e30
G_SI = 6.67430e-11
M_NS_kg = 1.4 * M_sun_kg

m_a = 2.5e-15 # 2.5 ueV (604 MHz)
f_a = 2.3e12  # standard QCD axion
M_crit = 10.883 * M_Pl * f_a / m_a
R_crit = 0.173 * M_Pl / (m_a * f_a)

print("Standard QCD Axion (m_a=2.5 ueV, f_a=2.3e12 GeV) Tidal-Plunge Stream Duration:")
for xi in [0.5, 0.2, 0.1, 0.07, 0.05]:
    M_star = xi * M_crit
    R_eq = R_crit * (1.0 + np.sqrt(1.0 - xi**2)) / xi
    R_99_m = 2.38 * R_eq * GeV_inv_to_m
    M_star_kg = M_star * GeV_to_kg
    r_Roche_m = R_99_m * (M_NS_kg / M_star_kg) ** (1.0 / 3.0)
    v_ff_Roche = np.sqrt(2.0 * G_SI * M_NS_kg / r_Roche_m)
    dt_plunge = 2.0 * R_99_m / v_ff_Roche
    E_star_erg = M_star * GeV_to_erg
    Edot_stream = E_star_erg / dt_plunge
    print(f"  xi={xi:4.2f}: M={M_star_kg/M_sun_kg:.2e} M_sun, R_99={R_99_m/1e3:7.1f} km, r_Roche={r_Roche_m/1e6:6.2f}e3 km, dt_plunge={dt_plunge:6.1f} s, E_dot_stream={Edot_stream:.2e} erg/s")
