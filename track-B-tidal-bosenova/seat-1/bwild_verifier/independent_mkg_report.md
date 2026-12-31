# Independent 1D+1T MKG–Relativistic-Fluid FDTD Verification Report (Phase 1)

**Verifier:** Seat A1 (cross-assigned independent numerical verifier for Track B-Wild)  
**Date:** 2026-12-30  
**Code & Data:** [`independent_mkg_fdtd.py`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-1/bwild_verifier/independent_mkg_fdtd.py), [`independent_mkg_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-1/bwild_verifier/independent_mkg_results.json)  
**Clean-Room Constraint:** Built strictly from first principles and Codex's audit ([Section 4.1–4.6](file:///d:/AIForMath/projects/astro-new-physics/synthesis/codex_audit_gpt63_astra_max_20261230.md)); Seat B3 Round-4 code was NOT inspected. CPU-only ($\le 4$ threads).

---

## 1. First-Principles Solver Verification

The solver integrates the coupled 1D+1T Yee FDTD system in natural units ($c = 1, m_a = 1, \lambda_a = 2\pi$):
$$\partial_t B_z = -\partial_x E_y, \qquad \partial_t E_y = -\partial_x B_z - \alpha(x)\frac{p}{\sqrt{1+p^2}} - g_{\rm eff}\pi_a - J_{\rm ext}(x,t),$$
$$\partial_t p = E_y - \gamma_d p, \qquad \partial_t a = \pi_a, \qquad \partial_t \pi_a = \partial_x^2 a - m_a^2 a + g_{\rm eff} E_y.$$

1. **Exact Total Energy Conservation ($\gamma_d = 0$, $J_{\rm ext} = 0$, $g_{\rm eff} = 0.2$, $E_0 = 1.2$, $a_0 = 1.5$, $\alpha_0 = 2.5$, $N_x = 4096$, $\text{CFL} = 0.15$):**
   - Tracks $E_{\rm tot}(t) = E_{\rm EM} + E_{\rm fluid} + E_{\rm axion} + E_{\rm radiated}$ (EM Poynting flux + KG scalar flux across interior monitors $[0.25 L, 0.75 L]$).
   - Initial energy $E_0 = 19.7082$, final radiated $10.0369$, max relative drift over 10 cycles:
     $$\max_t \frac{|E_{\rm tot}(t) - E_{\rm tot}(0)|}{E_{\rm tot}(0)} = 5.214 \times 10^{-6} \quad (< 10^{-5}\text{ PASS}).$$

2. **Dynamical Klein–Gordon Axion Linear WKB Conversion ($\eta_{\rm WKB} = \pi \frac{g_{\rm eff}^2 \omega_a^2 L_{\rm eff}}{m_a^2 k_a}$):**
   - Tested in the turning-point-free linear regime ($\alpha_{\max} < \omega_a^2$, $g_{\rm eff} = 0.002$, $L_{\rm ramp} = 14 \lambda_a$, $\text{ppw} = 48$):
     - $\omega_a = 1.8$ ($\alpha_{\max} = 2.2$): $\eta_{\rm FDTD} = 4.3914 \times 10^{-3}$ vs. $\eta_{\rm WKB} = 4.3871 \times 10^{-3}$ (**0.097% error**, $<1\%$ PASS).
     - $\omega_a = 2.0$ ($\alpha_{\max} = 2.5$): $\eta_{\rm FDTD} = 4.2747 \times 10^{-3}$ vs. $\eta_{\rm WKB} = 4.2547 \times 10^{-3}$ (**0.472% error**, $<1\%$ PASS).
   - *(Physics note: when $\alpha_{\max} > \omega_a^2$, an upstream EM turning point reflects the backward-coupled EM wave and introduces a 3–6% interference ripple, which we also verified directly against a banded 1D Helmholtz ODE solver to 0.011%.)*

3. **Linear Airy–WKB Dipole Calibration ($\alpha_{\max} = 125$, $\mathcal{D}/\alpha = 10^{-3}$, $\gamma_d = 0$):**
   - Analytical Airy–WKB flux $S_{\rm WKB} = \frac{\pi}{2} L_p \mathcal{D}_{\rm res}^2 = 6.16850 \times 10^{-5}$ vs. $S_{\rm FDTD} = 6.19617 \times 10^{-5}$ (**ratio = 1.0045**, 0.45% error, $<1\%$ PASS).

---

## 2. Dipole Convergence Failure & Damping Stabilization Audit ($\alpha_{\max} = 125$, $\mathcal{D}/\alpha = 1$)

Physical profile: $\alpha(r) = 125 (r_{\rm in}/r)^3$ with $r_{\rm in} = 3.75\lambda_a$, $r_{\rm res} = 18.75\lambda_a$, $L_p = 6.25\lambda_a$, $L_{\rm box} = 64\lambda_a$ ($N_x = 2048, 4096, 6144, 8192$ for $\text{ppw} = 32, 64, 96, 128$). Continuum fraction follows Codex Eq. (line 542): $f_{\rm cont} = 1 - \sum_{k=1}^5 P(|\omega - k m_a| \le 0.05 m_a) / P_{\rm total}$. Tested under **both** reflecting inner wall ($E[0]=0$) and open absorbing inner buffer:

| Inner BC | $\gamma_d$ | Avg Window (cyc) | `ppw=32` ($S/S_{\rm WKB}$, $f_{\rm cont}$) | `ppw=64` ($S/S_{\rm WKB}$, $f_{\rm cont}$) | `ppw=96` ($S/S_{\rm WKB}$, $f_{\rm cont}$) | `ppw=128` ($S/S_{\rm WKB}$, $f_{\rm cont}$) | Max $f_{\rm cont}$ Spread | $<5\%$ Spectral Conv.? |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Reflecting | `0` | 60–80 | 309.54x, **63.41%** | 313.55x, **56.53%** | 317.71x, **54.34%** | 321.63x, **55.06%** | **9.07 pp** (+10.9 pp on 80–100 shift: 43.42%) | **FAIL** |
| Reflecting | `2e-3` | 60–120 | 305.36x, **57.39%** | 303.94x, **14.00%** | 316.41x, **59.50%** | 300.23x, **36.98%** | **45.50 pp** | **FAIL (severe)** |
| Reflecting | `1e-2` | 60–120 | 278.91x, **15.13%** | 273.30x, **4.35%** | 273.31x, **13.69%** | 273.35x, **4.60%** | **10.78 pp** (9.34 pp across 64–128) | **FAIL** (flux converges to 0.02%, spectrum bifurcates at `ppw=96`) |
| Open | `0` | 60–80 | 119.16x, **66.68%** | 135.71x, **68.08%** | 110.82x, **67.03%** | 111.89x, **70.32%** | **3.64 pp** (+7.59 pp on 80–100 shift: 74.62%) | **FAIL** (window & flux non-convergent) |
| Open | `2e-3` | 60–120 | 107.21x, **71.51%** | 126.63x, **65.97%** | 118.70x, **71.34%** | 108.45x, **64.56%** | **6.95 pp** | **FAIL** |
| Open | `1e-2` | 60–120 | 103.11x, **73.68%** | 109.52x, **73.94%** | 95.44x, **73.93%** | 104.33x, **72.15%** | **1.79 pp** | **PASS (spectrum)** / **13.7% flux spread** |

**Key Diagnostic Finding:**  
We independently confirm Codex's spectral non-convergence at $\gamma_d = 0$. Adding weak damping $\gamma_d = 2\times 10^{-3}$ with 60-cycle averaging **does not** restore $<5\%$ spectral convergence under either boundary condition (45.5 pp swing under reflecting BC; 7.0 pp under open BC). At $\gamma_d = 10^{-2}$, an **open** inner boundary stabilizes $f_{\rm cont}$ to $72.2\%\text{--}73.9\%$ ($<2\%$ spread), whereas a **reflecting** inner cavity still exhibits a discrete grid-detuning bifurcation between harmonic lock-in (`4.4%–4.6%` at `ppw=64,128`) and quasiperiodic broadening (`13.7%–15.1%` at `ppw=32,96`).

---

## 3. Compact-Support Barrier Tunneling at $\alpha_{\rm bar} = 16$ ($\omega_{p,\rm bar} = 4 m_a$)

Geometry: Compact $\sin^2$ antenna at $[11.0, 11.5]\lambda_a$ ($J_{\rm drive} \equiv 0$ everywhere for $x \ge 12\lambda_a$), strictly drive-free gap $[11.5, 18.0]\lambda_a$, smooth compact barrier $[18.0, 22.0]\lambda_a$ with plateau $\alpha_{\rm bar} = 16$ ($\omega_{p,\rm bar} = 4 m_a$), transmission probe at $28.0\lambda_a$ ($\text{ppw} = 64$). Vacuum calibration ($\alpha_{\rm bar} = 0$, $E_{\rm inc}=1$): $T = 1.00059$. Both $1 m_a$ and $3 m_a$ are **strictly linearly evanescent** inside the barrier.

| $E_{\rm inc}$ | $\max \gamma_{\rm bar}$ | $S_{\rm trans}$ | $T = S_{\rm trans}/S_{\rm inc}$ | $1 m_a$ Flux | $2 m_a$ Flux | $3 m_a$ Flux | $4 m_a$ Flux | $5 m_a+$ Flux | Dominant Escape Mechanism |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 0.5 | 1.00 | $1.271\times 10^{-8}$ | $1.017\times 10^{-7}$ | $2.28\times 10^{-21}$ | $6.57\times 10^{-21}$ | $4.97\times 10^{-20}$ | $1.29\times 10^{-16}$ | $1.27\times 10^{-8}$ | Over-barrier $5m_a+$ harmonics (>99.99%) |
| 2.0 | 1.00 | $6.492\times 10^{-6}$ | $3.246\times 10^{-6}$ | $7.19\times 10^{-19}$ | $2.58\times 10^{-18}$ | $2.27\times 10^{-17}$ | $2.05\times 10^{-14}$ | $6.49\times 10^{-6}$ | Over-barrier $5m_a+$ harmonics (>99.99%) |
| 5.0 | 1.00 | $3.188\times 10^{-4}$ | $2.550\times 10^{-5}$ | $4.61\times 10^{-17}$ | $1.49\times 10^{-16}$ | $1.98\times 10^{-15}$ | $7.98\times 10^{-12}$ | $3.19\times 10^{-4}$ | Over-barrier $5m_a+$ harmonics (>99.99%) |
| 10.0 | 1.00 | $3.445\times 10^{-3}$ | $6.889\times 10^{-5}$ | $6.93\times 10^{-16}$ | $1.15\times 10^{-15}$ | $1.46\times 10^{-12}$ | $3.03\times 10^{-8}$ | $3.44\times 10^{-3}$ | Over-barrier $5m_a+$ harmonics (>99.99%) |
| 14.0 | 1.10 | $1.572\times 10^{-2}$ | $1.604\times 10^{-4}$ | $4.76\times 10^{-14}$ | $6.58\times 10^{-15}$ | $2.33\times 10^{-10}$ | $1.14\times 10^{-5}$ | $1.57\times 10^{-2}$ | Over-barrier $5m_a+$ harmonics (99.93%) |
| **16.0** | **44.98** | **25.19** | **0.1968** | **14.51 (57.6%)** | 6.49 (25.8%) | 2.66 (10.6%) | 0.567 (2.3%) | 0.674 (2.7%) | **Relativistic $1m_a$ self-transparency** |
| **22.0** | **55.14** | **170.6** | **0.7048** | **117.7 (69.0%)** | 25.1 (14.7%) | 13.7 (8.0%) | 4.82 (2.8%) | 8.84 (5.2%) | **Relativistic $1m_a$ self-transparency** |
| **30.0** | **70.05** | **374.9** | **0.8332** | **286.6 (76.5%)** | 52.9 (14.1%) | 11.2 (3.0%) | 11.0 (2.9%) | 11.0 (2.9%) | **Relativistic $1m_a$ self-transparency** |

**Key Physics Separation:**  
1. For $E_{\rm inc} \le 14$, the barrier remains opaque ($\gamma \le 1.10$), fundamental $1 m_a$ transmission is negligible ($\le 10^{-15}$), and **100% of escaping flux is $5 m_a+$ harmonic leakage**—confirming Codex's concern that low-threshold barriers ($\alpha_{\max}=5$) conflate harmonic generation with transparency.
2. Above the relativistic transparency threshold $E_{\rm inc} \ge \alpha_{\rm bar} = 16$, the plasma drills open ($\gamma \approx 45\text{--}70$), $T$ jumps by **3–4 orders of magnitude** ($1.6\times 10^{-4} \to 0.197 \to 0.833$), and **true fundamental $1 m_a$ relativistic self-induced transparency** accounts for **57.6%–76.5%** of the transmitted flux.
