# Seat B5 Independent First-Principles Verification & Reference Benchmark (Wave 1)

**Seat**: B5 (Independent Re-Computation & Verification, Track B)  
**Date**: 2026-12-30  
**Strict Independence**: Built strictly from first principles and frozen `chimefrbcat2.csv` without reading `seat-2` or any sibling seat.  
**Artifacts**:
- [variational_benchmark.py](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-5/variational_benchmark.py)
- [variational_benchmark.json](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-5/variational_benchmark.json)
- [verify_chime_stats.py](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-5/verify_chime_stats.py)
- [chime_verification.json](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-5/chime_verification.json)

---

## 1. Dimensionless GPP Conventions & Cross-Normalization Rule

Canonical dimensionless units ($\hbar = m = G = 1$, $\kappa_G = 4\pi$, $\gamma = 1$):
$$i\,\partial_t \psi = \left[-\frac{1}{2}\nabla^2 + \Phi - \gamma |\psi|^2 + V_{\rm tid}(\mathbf{r},t)\right]\psi, \qquad \nabla^2 \Phi = \kappa_G |\psi|^2, \qquad M = \int |\psi|^2\,d^3x,$$
with external tidal potential:
$$V_{\rm tid}(x,y,z,t) = \frac{1}{2}\Omega^2(t)\left(x^2 + y^2 - 2z^2\right).$$

Total energy functional (for $\Omega = 0$):
$$E[\psi] = E_K + E_G + E_I = \int \left[\frac{1}{2}|\nabla\psi|^2 + \frac{1}{2}\Phi|\psi|^2 - \frac{\gamma}{2}|\psi|^4\right] d^3x.$$

**Conversion to arbitrary normalization $(\tilde{\kappa}_G, \tilde{\gamma})$** (keeping $-\frac{1}{2}\nabla^2$ kinetic term):
$$M_{\rm canonical} = \sqrt{\frac{\kappa_G \gamma}{\tilde{\kappa}_G \tilde{\gamma}}}\,\tilde{M}, \qquad \text{e.g., } \tilde{M}_{{\rm Chavanis}\,(\tilde{\kappa}_G=4\pi,\tilde{\gamma}=4\pi)} = \frac{M_{\rm canonical}}{\sqrt{4\pi}}, \qquad \tilde{M}_{(\tilde{\kappa}_G=1,\tilde{\gamma}=1)} = \sqrt{4\pi}\,M_{\rm canonical}.$$

---

## 2. Boundary Test Cases & Conservation Checks (Verified)

| Test Case | Metric | Verified Value | Criterion |
|---|---|---|---|
| Pure Schrödinger-Newton limit ($\gamma=0, \phi_0=0.1$) | $E/M^3$, $\mu/M^2$, virial residual | $E/M^3 = -0.0542564026$, $\mu/M^2 = -0.1627692078$ ($\mu M = 3E$ exact) | `virial_res = 1.25e-9`, `mu_res = 6.63e-14` |
| Pure Quartic Townes limit ($\kappa_G=0, \phi_0=1.0$) | $M$, $E>0$, virial residual | $M = 28.97889938$, $E = +1.54037125$, $\mu = -0.05315493$ | `virial_res = 5.39e-10`, `mu_res = 9.13e-16` |
| Anisotropic ODE Force Gradient Check ($M/M_c=0.80$) | $\max|\nabla U_{\rm eff} - \text{FD}|$ | `3.524e-10` | Exact match |
| Time-Independent Energy Conservation ($\Omega=0, T=500$) | $\max_t |(E(t)-E_0)/E_0|$ (`DOP853`, `rtol=1e-13`) | `4.548e-13` | Strictly $< 10^{-10}$ |
| Linear Frequency Analytic vs ODE FFT ($M/M_c=0.80$) | Relative diff $(\omega_{\rm ana}, \omega_{\rm FFT})$ | $\Delta\omega_{\rm breathe}/\omega = 2.813\times 10^{-4}$, $\Delta\omega_{\rm quad}/\omega = 1.454\times 10^{-4}$ | Sub-0.03% match |

---

## 3. Exact Critical Mass Ground Truth ($M_{\rm crit}^{\rm var}$ vs $M_{\rm crit}^{\rm exact}$)

- **Gaussian Variational Critical Mass**:
  $$M_{\rm crit}^{\rm var} = \pi\sqrt{\frac{6\pi}{\kappa_G \gamma}} = \pi\sqrt{\frac{3}{2}} = \mathbf{3.8476494905}, \qquad R_{\rm crit}^{\rm var} = \frac{\sqrt{3}}{2\sqrt{\pi}} = 0.4886025119, \qquad E_{\rm crit}^{\rm var} = -4.0292491243.$$
- **Exact 1D Spherical Shooting Ground State**:
  $$M_{\rm crit}^{\rm exact} = \mathbf{3.5892055431} \quad (\text{at } \phi_0 = 2.55292561,\; R_{99} = 1.54632816,\; E = -3.3101505931,\; \mu = -4.5364845229).$$
  - Shooting virial residual $|2E_K + E_G + 3E_I|/E_K = 1.20 \times 10^{-10}$; chemical potential residual $= 9.56 \times 10^{-15}$.
  - Ratio: $M_{\rm crit}^{\rm exact} / M_{\rm crit}^{\rm var} = \mathbf{0.9328306936}$.
  - Chavanis (2011) units ($\tilde{\kappa}_G=4\pi, \tilde{\gamma}=4\pi$): $M_{\rm crit}^{\rm var} = 1.08540188$, $M_{\rm crit}^{\rm exact} = 1.01249619$ (exact agreement with $1.012$).

---

## 4. Linear Breathing & Quadrupole Frequencies ($\omega_{\rm breathe}, \omega_{\rm quad}$)

Gaussian variational exact analytical eigenvalues at stable equilibrium $R_0(M)$:
$$\omega_{\rm breathe}^2 = \frac{1}{R_0^4}\left(\frac{4 M R_0}{3\sqrt{2\pi}} - 1\right), \qquad \omega_{\rm quad}^2 = \frac{2}{R_0^4} + \frac{8 M}{15\sqrt{2\pi} R_0^3}.$$
Exact PDE Bogoliubov-de Gennes (BdG) frequencies are computed via $N_{\rm cheb}=151$ even-parity Chebyshev collocation on $[0, R_{\rm box}]$ around the 1D shooting profile (with exact exterior Robin Poisson BC and gauge zero-mode removal for $l=0$).

| $M/M_{\rm crit}$ | $\omega_{\rm br}^{\rm var}$ | $\omega_{\rm qd}^{\rm var}$ | $\omega_{\rm qd}^{\rm var}/\omega_{\rm br}^{\rm var}$ | $\omega_{\rm br}^{\rm BdG}$ | $\omega_{\rm qd}^{\rm BdG}$ | $\omega_{\rm qd}^{\rm BdG}/\omega_{\rm br}^{\rm BdG}$ | $R_{99}^{\rm exact}$ | Virial Res |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.200 | 0.0423 | 0.0714 | 1.688 | 0.0355 | 0.0553 | 1.557 | 13.738 | 4.9e-09 |
| 0.400 | 0.1747 | 0.3035 | 1.737 | 0.1467 | 0.2328 | 1.587 | 6.684 | 6.1e-10 |
| 0.500 | 0.2799 | 0.4984 | 1.781 | 0.2350 | 0.3791 | 1.613 | 5.229 | 6.5e-10 |
| 0.600 | 0.4163 | 0.7676 | 1.844 | 0.3497 | 0.5770 | 1.650 | 4.227 | 9.6e-10 |
| 0.700 | 0.5903 | 1.1448 | 1.939 | 0.4964 | 0.8462 | 1.705 | 3.478 | 3.2e-11 |
| 0.800 | 0.8112 | 1.7015 | 2.098 | 0.6833 | 1.2269 | 1.796 | 2.872 | 7.6e-11 |
| 0.850 | 0.9423 | 2.0977 | 2.226 | 0.7951 | 1.4861 | 1.869 | 2.599 | 1.2e-10 |
| 0.900 | 1.0865 | 2.6404 | 2.430 | 0.9192 | 1.8258 | 1.986 | 2.331 | 3.1e-10 |
| 0.950 | 1.2267 | 3.4884 | 2.844 | 1.0430 | 2.3220 | 2.226 | 2.047 | 1.3e-11 |
| 0.980 | 1.2483 | 4.4065 | 3.530 | 1.0680 | 2.8185 | 2.639 | 1.839 | 2.3e-10 |
| 0.995 | 1.0834 | 5.3547 | 4.943 | 0.9334 | 3.2887 | 3.523 | 1.684 | 1.8e-10 |

**Key Structural Note**: The Gaussian ansatz systematically overpredicts $\omega_{\rm br}$ by ~16–19% and $\omega_{\rm qd}$ by ~29–63% (increasing near $M_{\rm crit}$ as the exact profile develops a denser core and broader exponential halo). At $M \to M_{\rm crit}$, $\omega_{\rm breathe} \to 0$ (tested down to $0.4083$ at $M/M_c = 0.9999$) while $\omega_{\rm quad}$ stays finite, causing $\omega_{\rm quad}/\omega_{\rm breathe}$ to diverge.

---

## 5. Static Roche Limit & Parametric Tidal Resonance Scan (Anisotropic Gaussian ODE)

For periodic tidal forcing $\Omega^2(t) = \Omega_0^2 \cdot \frac{1}{2}(1 - \cos(\omega_d t))$ across $\omega_d/\omega_{\rm br} \in [0.4, 3.6]$ (25 steps) and $\Omega_0 / \Omega_{\rm Roche} \in \{0.15, 0.30, 0.50, 0.70, 0.90\}$:

| $M/M_{\rm crit}^{\rm var}$ | $R_0$ | $\Omega_{\rm Roche}$ | $\Omega_{\rm Roche} R_0^2$ | Static Roche Mode | Collapse Hits | Disrupt Hits | $\min(R/R_0)$ | Lowest-Amp Collapse Window |
|---:|---:|---:|---:|---|---:|---:|---:|---|
| 0.70 | 1.1965 | 0.2325 | 0.3328 | `disrupt` | **0** | 4 | 0.699 | None |
| 0.80 | 0.9772 | 0.3339 | 0.3189 | `disrupt` | **0** | 8 | 0.639 | None |
| 0.90 | 0.7795 | 0.4877 | 0.2963 | `disrupt` | **0** | 9 | 0.669 | None |
| 0.95 | 0.6749 | 0.6062 | 0.2761 | `disrupt` | **0** | 13 | 0.604 | None |
| 0.98 | 0.5978 | 0.7103 | 0.2538 | `disrupt` | **4** | 13 | 0.100 | $\Omega_0 = 0.70\,\Omega_{\rm Roche}$ at $\omega_d/\omega_{\rm br} = 0.933$ ($t_c=78.31$) and $\omega_d/\omega_{\rm qd} \in \{0.907, 0.982\}$ ($t_c=66.59, 142.04$) |

**Physical Obstruction / Threshold Identified**: In the traceless quadrupolar tidal potential $V_{\rm tid} = \frac{1}{2}\Omega^2(t)(x^2+y^2-2z^2)$, **tidal disruption** ($R_z \to \infty$) dominates the instability boundary for $M/M_{\rm crit}^{\rm var} \le 0.95$; sub-critical **tidal collapse** only emerges very close to criticality ($M/M_{\rm crit}^{\rm var} \gtrsim 0.98$) under strong periodic driving ($\Omega_0 \ge 0.70\,\Omega_{\rm Roche}$) near either the breathing resonance ($\omega_d \approx \omega_{\rm br}$) or the quadrupole resonance ($\omega_d \approx \omega_{\rm qd}$, via nonlinear quadrupole-to-breathing coupling). Note that in the full 3D PDE (where mass can be stripped along $z$ rather than constrained to a fixed-$M$ Gaussian), disruption may further suppress sub-critical collapse — this is a decisive prediction to test against Seat B2's 3D GPU PDE runs in Wave 2!

---

## 6. Frozen CHIME/FRB Catalog 2 Verification (`chimefrbcat2.csv`)

- **File**: `d:\AIForMath\projects\astro-new-physics\data\chimefrbcat2.csv`
- **SHA-256**: `5108ada779d279a2547d9f9e73ae25bfdd40d8496d6ba7255ec29c6629057a48`
- **Dimensions**: `5045` total rows $\times$ `60` columns (`4,057,396` bytes)
- **Exact Counts**:
  - `sub_num == 0` (unique bursts): **`4539`** (`sub_num > 0` sub-bursts: `506`)
  - `excluded_flag == 0`: `4636` total rows (`4170` with `sub_num == 0`); `sidelobe_flag == 1`: `37` rows
  - **Unique repeaters** (`repeater_name` non-empty): **`83`** (`83` in `sub_num==0`; `81` with `excluded_flag==0 & sub_num==0`)
  - `sub_num == 0` split: `981` repeater bursts + `3558` non-repeater bursts = `4539`

**Top Episodic / Clustered Repeaters (`sub_num == 0`, arrival times from `mjd_inf`, zero NaNs)**:

| Repeater | $N_{\rm burst}$ | Span (d) | Episodes ($\Delta t \ge 1800\text{s}$) | Max in 120s | Max in 900s | $k_{\rm all}$ (Weibull) | $B_{\rm all}$ (Burstiness) | $k_{\rm transit}$ ($\Delta t < 1800\text{s}$) | $B_{\rm transit}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **FRB20210601A** | **9** | **0.0012** | **1** | **9** | **9** | **0.754** | **-0.077** | **0.754** | **-0.077** |
| FRB20220912A | 373 | 368.00 | 162 | 5 | 11 | 0.296 | +0.465 | 0.825 | +0.076 |
| FRB20201124A | 34 | 301.18 | 25 | 3 | 4 | 0.337 | +0.433 | 0.672 | -0.072 |
| FRB20181030A | 9 | 449.76 | 3 | 2 | 4 | 0.186 | +0.477 | 0.939 | +0.060 |
| FRB20180916B | 113 | 1748.22 | 89 | 2 | 3 | 0.419 | +0.128 | 1.224 | -0.094 |
| FRB20190303A | 35 | 1655.47 | 35 | 1 | 1 | 0.831 | +0.119 | — | — |

**FRB 20210601A Exact Burst Train** (ranked **#1** across all 83 repeaters in 120s window):
- All 9 `sub_num == 0` bursts (`FRB20210601A`, `C`, `D`, `E`, `F`, `G`, `H`, `I`, `J`) arrive within **106.519 seconds** on MJD 59366.190324–59366.191557 (`mjd_inf`).
- Inter-burst wait times $\Delta t$ (seconds): `[31.622, 17.107, 28.353, 6.062, 7.317, 10.822, 0.0045, 5.231]`.
- Note: Within this single 106.5 s burst storm, the wait-time distribution has $k_{\rm MLE} = 0.754 \pm 0.208$ (consistent with Poisson $k=1$ within $1.2\sigma$, slightly skewed by the single 4.5 ms pair `H->I`), rather than strictly periodic ($k \gg 1$).

---

## 7. Universal Research Ruler Summary (Wave 1 → Wave 2)

- **Prediction**: In the 3D GPP system with traceless quadrupolar tide, (a) 3D grid critical mass $M_{\rm crit}^{\rm 3D}$ must converge to $M_{\rm crit}^{\rm exact} = 3.5892055431$ (canonical units) and linear frequencies to the BdG table above; (b) sub-critical tidal collapse in the 3D PDE will be even narrower than the Gaussian variational window ($M/M_c \gtrsim 0.98$, $\Omega_0 \ge 0.70\,\Omega_{\rm Roche}$) due to tidal mass-stripping along $z$.
- **Evidence**: Exact 1D shooting + $N=151$ Chebyshev BdG + `DOP853` anisotropic ODE (`4.5e-13` energy drift) + exact `chimefrbcat2.csv` verification.
- **Judgment Update**: Reference ground truth is locked; Gaussian variational analysis reveals tidal disruption strongly competes against sub-critical collapse for $M/M_c \le 0.95$.
- **Next Decisive Action (Wave 2)**: Upon coordinator signal, cross-check Seat B2's 3D GPU solver against $M_{\rm crit}^{\rm exact}$, BdG $(\omega_{\rm breathe}, \omega_{\rm quad})$, energy conservation, and test whether any 3D sub-critical tidal bosenova occurs below $M/M_c = 0.98$ or under impulsive eccentric pericenter kicks.
- **Falsification Criteria**: Any 3D grid claim of $M_{\rm crit}$ deviating from $3.5892$ (after unit conversion) beyond grid-resolution error, or sub-critical collapse claimed without checking tidal stripping / norm conservation / resolution convergence, is falsified by this benchmark.
