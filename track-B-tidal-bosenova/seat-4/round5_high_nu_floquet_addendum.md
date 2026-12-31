# Seat B4 — Round 5 High-Frequency Floquet–Kapitza Addendum ($\nu/\omega_Q = 2.2 \to 10.0$)

**Track:** Track B-Main (`track-B-tidal-bosenova`, Seat B4 — Red Team Adversary)  
**Date:** 2026-12-30  
**Alignment Target:** Seat B2 Round 5 Direct 3D Full-FP64 Gravitational Paul-Trap Proof ([seat-2/round5_report.md](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-2/round5_report.md), §2–§3).  
**Preservation:** All Wave 1–4 and earlier Round 5 files remain **100% untouched**.  
**Verification Script (`OMP/MKL/OPENBLAS/NUMEXPR=2`, CPU-only, 0.12 s):** [round5_high_nu_floquet_addendum.py](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-4/round5_high_nu_floquet_addendum.py) $\to$ [round5_high_nu_floquet_addendum.json](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-4/round5_high_nu_floquet_addendum.json).

---

## 1. Exact Asymptotic Mathieu/Floquet Scaling at Fixed $\kappa_{\rm pond} = 1.008220$

Holding Seat B2's exact Round-5 Gravitational Paul-Trap parameter $\kappa_{\rm pond} \equiv \Omega_0^2/\nu = 1.008220$ fixed ($\omega_Q^{\rm B2} = 3.01400$, $\Omega_s = 0.80852$) fixes the leading high-frequency ponderomotive potential identically across all frequencies:
$$V_{\rm pond}(\mathbf{r}) = \frac{\kappa_{\rm pond}^2}{4}(x^2 + y^2 + 4 z^2), \qquad \nabla^2 V_{\rm pond} = 3\kappa_{\rm pond}^2 = \mathbf{3.049523}, \qquad \omega_{\rm Kap,\perp} = \mathbf{0.712919}, \quad \omega_{\rm Kap,z} = \mathbf{1.425838}.$$

For the exact linear test-particle Mathieu equations $u''(\tau) - 2q\cos(2\tau)u(\tau) = 0$ ($\tau = \nu t/2$, $q_\perp = 2\kappa_{\rm pond}/\nu$, $q_z = 4\kappa_{\rm pond}/\nu$, stability ceiling $q_{\rm crit} = \mathbf{0.9080463337}$), Richardson extrapolation of our exact `DOP853` monodromy solver verifies the exact analytic $a=0$ Mathieu expansion:
$$\boxed{\frac{\omega_{\rm Fl,z}(\nu) - \omega_{\rm Kap,z}}{\omega_{\rm Kap,z}} = \frac{25}{128}\,q_z^2 + O(q_z^4) = \frac{25}{8}\,\frac{\kappa_{\rm pond}^2}{\nu^2} + O(\nu^{-4}),}$$
where our numerical coefficient $c_2 = \mathbf{0.195309}$ matches the exact analytic value $\frac{25}{128} = \mathbf{0.1953125}$ to 5 significant digits, predicting an asymptotic invariant $(\nu/\omega_Q)^2 \cdot (\delta\omega_{\rm Fl,z}/\omega_{\rm Kap,z}) \to \frac{25}{8}(\kappa_{\rm pond}/\omega_Q)^2 \times 100\% = \mathbf{34.969\%}$.

---

## 2. Full 8-Point Ladder ($\nu/\omega_Q \in \{2.2, 2.6, 3.0, 3.5, 4.5, 6.0, 8.0, 10.0\}$) Paired Directly with Seat B2's Full-3D FP64 GPU Results

| $\nu/\omega_Q$ | $\Omega_0/\Omega_s$ | $q_z$ ($\%$ of $q_{\rm crit}$) | $\delta z/z_0$ ($\approx q_z/2$) | $\omega_{\rm Fl,\perp}$ (`0.7129`) | $\omega_{\rm Fl,z}$ (`1.4258`) | $\delta\omega_{\rm Fl,z}/\omega_{\rm Kap,z}$ | $(\frac{\nu}{\omega_Q})^2 \delta\omega_{\rm Fl,z}$ (`34.97` asym) | $\nabla^2 V_{\rm Fl}^{\rm eff}$ (`3.0495`) | Rel. 1q Born Indicator* | B2 $96^3$ FP64 $t(5\times)$ (vs Static `1.5597`) | B2 $M_{\rm box}$ / $M_{\rm mov}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`2.2`** | `3.198` | `0.6082` (`67.0%`) | `30.4%` | `0.7265` | `1.5581` | `+9.28%` | `44.90` | `3.4833` (`+14.22%`) | `1.00` | `7.3654` (`+372.2%`, phase/ramp-sensitive) | `0.9226` / `0.8944` |
| `2.6` | `3.477` | `0.5146` (`56.7%`) | `25.7%` | `0.7225` | `1.5130` | `+6.12%` | `41.34` | `3.3333` (`+9.30%`) | `0.782` | `BOUND` (continuum-loss dip) | `0.8220` / `0.7850` |
| `3.0` | `3.734` | `0.4460` (`49.1%`) | `22.3%` | `0.7200` | `1.4884` | `+4.39%` | `39.47` | `3.2522` (`+6.64%`) | `0.564` | `BOUND` (recovery) | `0.8690` / `0.8300` |
| `3.5` | `4.034` | `0.3823` (`42.1%`) | `19.1%` | `0.7181` | `1.4702` | `+3.11%` | `38.13` | `3.1929` (`+4.70%`) | `0.366` | `BOUND` (recovery) | `0.9460` / `0.9200` |
| **`4.5`** | `4.574` | **`0.2973`** (`32.7%`) | `14.9%` | `0.7160` | `1.4517` | **`+1.82%`** | `36.79` | `3.1330` (`+2.74%`) | `0.158` | **`1.7405` (`+11.59%`, phase/ZI-inv.)** | **`0.9997` / `0.9898`** |
| **`6.0`** | `5.281` | **`0.2230`** (`24.6%`) | `11.2%` | `0.7147` | `1.4401` | **`+1.00%`** | `35.96` | `3.0953` (`+1.50%`) | `0.051` | **`1.6270` (`+4.32%`)** | **`0.9999` / `0.9977`** |
| **`8.0`** | `6.098` | **`0.1673`** (`18.4%`) | `8.4%` | `0.7139` | `1.4338` | **`+0.55%`** | `35.52` | `3.0749` (`+0.83%`) | `0.014` | **`1.5860` (`+1.69%`)** | **`1.0000` / `0.9994`** |
| **`10.0`** | `6.818` | **`0.1338`** (`14.7%`) | `6.7%` | `0.7135` | `1.4309` | **`+0.35%`** | `35.32` | `3.0657` (`+0.53%`) | `0.0046` | **`1.5743` (`+0.94%`)** | **`1.0000` / `0.9998`** |

*\*Note: `Rel. 1q Born Indicator` is strictly a relative perturbative quadrupole form-factor measure $\propto k|\mathcal{M}_2(k)|^2\Omega_0^4$ normalized to `1.00` at $\nu = 2.2\,\omega_Q$, used solely as a qualitative indicator of high-$k$ continuum decoupling (no absolute strong-drive ionization rate is claimed).*

---

## 3. Unified Physical Explanation of All Three Frequency Regimes (B2 $\leftrightarrow$ B4 Zero Contradiction)

1. **Transitional Near-Mathieu Island ($\nu = 2.2\,\omega_Q$, $q_z = 0.608 = 67\%$ of $q_{\rm crit}$):** Large micromotion ($\delta z/z_0 \approx 30\%$) and $O(1)$ continuum coupling make collapse sensitive to carrier phase $\phi$ and ramp integral (`phi=0` collapses at $t_5 = 7.365$; `phi != 0` and `ZI` rebound).
2. **Intermediate Continuum-Depletion Dip ($\nu = 2.6\text{–}3.5\,\omega_Q$, $q_z = 0.515 \to 0.382$):** As $q_z$ drops below the near-Mathieu stiffening zone while high-$k$ quadrupole continuum coupling remains appreciable (`0.78 -> 0.37` relative indicator), `5%–18%` mass loss (`M_box = 0.822 -> 0.946`) lowers $M/M_c$ and prevents barrier crossing, recovering monotonically as $\nu$ increases.
3. **Clean Asymptotic Gravitational Paul-Trap Regime ($\nu = 4.5 \to 10.0\,\omega_Q$, $q_z = 0.297 \to 0.134 \ll q_{\rm crit}$):**
   - Continuum coupling collapses by **`6.3×` (`4.5 wQ`) $\to$ `20×` (`6.0 wQ`) $\to$ `217×` (`10.0 wQ`)**, matching B2's conserved box/core mass (`M_box = 0.9997 -> 1.0000`, `M_mov = 0.9898 -> 0.9998`).
   - Exact test-particle Floquet excess scales cleanly as **`nu^(-2.051)`** over `4.5 -> 10.0 wQ` and **`nu^(-2.025)`** over `8.0 -> 10.0 wQ` (asymptoting to exact `nu^(-2.000)` with analytic coefficient `25/128`).
   - In the nonlinear 3D GPP field, B2's `t(5x)` excess (`+11.59% -> +4.32% -> +1.69% -> +0.94%`, empirical exponent `-3.17` over `4.5 -> 10` relaxing toward `-2.63` over `8 -> 10`) approaches the exact static Paul-Trap limit (`1.55971`) from *above* because finite-$\nu$ quadrupole micro-motion slightly dilutes the instantaneous attractive $-\int|\psi|^4$ core overlap at $O(1/\nu^2)$ while the small residual `1.02% -> 0.02%` core-mass loss adds a steeper decaying delay at $\nu = 4.5\,\omega_Q$.
   - Together, B4's exact Floquet–Mathieu asymptotics and B2's `160^3` Full-FP64 phase/zero-integral/taper-invariant runs establish **High-Frequency Asymptotic AC Kapitza / Gravitational Paul-Trap Collapse ($\nu \ge 4.5\,\omega_Q, q_z \le 0.30$)** with **zero internal contradiction**.
