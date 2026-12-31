# Seat A5 Round 4 Phase 2A — Independent Verification Report on Seat A3's General Non-Monotonic Theorem

- **Seat**: A5 (Independent Verifier), Track A (`track-A-hollow-gaia`)
- **Date**: 2026-12-30
- **Audited Artifacts**:
  - [`round4_general_nonmonotonic_theorem.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round4_general_nonmonotonic_theorem.md)
  - [`round4_theorem_verify.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round4_theorem_verify.py)
- **Independent Verification Script & Data**:
  - [`phase2a_a3_verify.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/phase2a_a3_verify.py)
  - [`phase2a_a3_verification.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/phase2a_a3_verification.json)
- **Compute Policy**: CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`), RAM < 2 GB. All Wave 1, Wave 2, and Round 4 Phase 1 files remain untouched.

---

## Executive Verdict Summary

| Item | Audited Claim / Theorem | Verdict | Key Independent Verification Metric |
| :--- | :--- | :---: | :--- |
| **1a** | Theorem 1: $\mathcal{N}(u) = u(1+g)g' = \frac{2(\kappa-\bar{\kappa})}{(1-\bar{\kappa})^2\lambda_r}$ (5 single-image regimes) | **PASS** | `max|N - N_ana| <= 6.0e-15`; `sgn(N) == sgn(kappa - bar_kappa)` on 5/5 profiles |
| **1b** | Theorem 1: Area Closure $\mathcal{I}_{\rm 1-img} \equiv 0$ (1-img) & failure in multi-image | **PASS** | 1-img adaptive `quad` err `1.8e-15`–`3.2e-8`; BH `-0.5239`; Hernquist core `-0.0338` vs wing `-2.9e-14` |
| **1c** | Theorem 1: Algebraic Inverse Tomography $\kappa(x) = \frac{1}{2}[1 + \frac{g}{1+g} - \frac{1+g}{A}]$ | **PASS** | Exact pointwise reconstruction err `2.5e-16`–`1.7e-15` across all 5 profiles |
| **2** | Theorem 2: Same-side radial caustic criterion $\lambda_t(x_r) = 2[\kappa(x_r)-\bar{\kappa}(x_r)]$ | **PASS** | Exact match `1.3e-15`–`1.1e-13` (hollow shells: Same-Side `True`; Plummer/Hernquist: `False`) |
| **3** | Theorem 3: Universal limb-darkened FSPL $g_{\rm FS}(0;I)<0$ & $\rho_*\to 0 \Rightarrow -1/4$ | **PASS** | Independent 2D source-polar GL matches Eq. (11) to `2.91e-5` across all 24 $(\Gamma,\rho_*)$; `all < 0` |
| **4** | Confusion-wedge Area-Closure ($\ge 0.499$) & Gaia DR4 joint synergy | **PASS (with table note)** | Fine 400-pt 2D Green's check gives `min max|I_1img| = 0.5037`; smooth cubic 2D table yields `+517.3`–`+570.0` (Boson) & `+4,947`–`+5,615` (Shell) synergy |

---

## 1. Theorem 1 Verification Across 5 Distinct Profiles & Multi-Image Failure

Using our own independent implementations — including a **2D Abel-integrated cored broken power-law / NFW-like profile** (`BrokenPowerLawNFWLens`: $\rho \propto (1+r^2/r_c^2)^{-1/2}(1+r^2/r_s^2)^{-3/2}$, $r_c=0.25, r_s=1.5$) and an **analytical Hernquist NFW-like cusp** (`HernquistNFWCuspLens`: $\rho \propto r^{-1}(r+r_s)^{-3}$) alongside Plummer ($x_c=1.40$), uniform thick hollow shell ($x_s=1.50, \delta=0.35$), and smooth $C^\infty$ hollow boson star ($n=1, r_0=1.30$):

### 1.1 Single-Image Subcritical Domain (Adaptive `scipy.integrate.quad`, No Trapezoidal Bias)

| Profile | $\max|\mathcal{N} - \mathcal{N}_{\rm ana}|$ | $\max|\mathcal{N} - u(1+g)g'_{\rm num}|$ | $|\mathcal{I}_{\rm 1-img}|$ (`quad`) | $\max|\kappa_{\rm rec} - \kappa|$ | $\operatorname{sgn}\mathcal{N} = \operatorname{sgn}(\kappa-\bar{\kappa})$ | $\exists\,\mathcal{N} > 0$? |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Monotonic Plummer ($x_c=1.40$) | `2.59e-15` | `1.79e-05` | `1.78e-15` | `2.60e-16` | True | False |
| Thick Hollow Shell ($x_s=1.50, \delta=0.35$) | `6.00e-15` | `8.26e-02`* | `4.50e-11` | `1.67e-15` | True | **True** |
| Smooth $C^\infty$ Boson Star ($n=1, r_0=1.30$) | `7.91e-16` | `3.42e-06` | `1.78e-15` | `2.74e-16` | True | **True** |
| Broken Power-Law NFW-like ($r_c=0.25, r_s=1.5$) | `3.06e-15` | `4.26e-05` | `3.16e-08` | `2.53e-16` | True | False |
| Hernquist Cusp Outer Wing ($r_s=1.0$, $u > u_r$) | `2.66e-15` | `2.51e-03` | `1.04e-12` | `2.78e-16` | True | False |

*\*Note on `Thick Hollow Shell`*: The `8.26e-2` finite-difference discrepancy in `u(1+g)g'_num` occurs specifically at the piecewise-uniform shell boundaries $x = R_{\rm in}, R_{\rm out}$ where $\kappa(x)$ has a square-root derivative kink ($g'(u)$ is $C^0$ with infinite slope); this directly highlights why A3's differentiation-free $\mathcal{N}(u) = A - (1+g)^2$ and integral Area Closure $\mathcal{I}_{\rm 1-img}$ are numerically superior to differentiating $g(u)$.

### 1.2 Multi-Image Failure Quantification
- **Schwarzschild Point-Mass BH ($N_{\rm img} = 2$)**: Adaptive `quad` gives $\min \mathcal{I}_{\rm 1-img}(0, u) = \mathbf{-0.523868}$ at $u = 0.6340$ (matching A3's `-0.5239` at `0.632`).
- **Supercritical Hernquist Cusp ($r_s = 1.0$, radial caustic $u_r = 0.10324$)**:
  - Entering the multi-image core $[0.05, 0.7 u_r]$ yields $\mathcal{I}_{\rm 1-img} = \mathbf{-0.033816}$ (violating Area Closure);
  - Restricting to the single-image outer wing $[u_r + 0.1, 2.5]$ restores $\mathcal{I}_{\rm 1-img} = \mathbf{-2.93\times 10^{-14}}$.

---

## 2. Theorem 2 — Same-Side Radial Fold-Caustic Criterion (`PASS`)

| Model | $x_r$ | $u_r$ | $\lambda_t(x_r)$ | $2[\kappa(x_r)-\bar{\kappa}(x_r)]$ | Abs Err | Same-Side ($x_r u_r > 0$)? |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Hollow Shell ($x_s=1.25, \delta=0.02$) | `1.120117` | `+0.623537` | `+0.556671` | `+0.556671` | `1.06e-13` | **True** |
| Hollow Shell ($x_s=1.50, \delta=0.02$) | `1.413563` | `+0.942589` | `+0.666818` | `+0.666818` | `4.51e-14` | **True** |
| Supercritical Plummer ($x_c=0.60$) | `0.353392` | `-0.375423` | `-1.062341` | `-1.062341` | `1.33e-15` | **False** |
| Supercritical Hernquist ($r_s=1.0$) | `0.109681` | `-0.103239` | `-0.941264` | `-0.941264` | `5.11e-15` | **False** |

---

## 3. Theorem 3 — Universal Limb-Darkened FSPL via Independent 2D Quadrature (`PASS`)

Using our independent **2D source-centered polar composite Gauss–Legendre integrator** (`96 x 96`, split at $s = u_0$) at $u_0 = 10^{-3}\min(1, \rho_*)$ across all 24 pairs $\Gamma \in \{0.0, 0.3, 0.6, 1.0\}$ and $\rho_* \in \{0.01, 0.1, 0.5, 1.0, 2.0, 5.0\}$:
- **Strict negative polarity**: `24/24` cases give $g_{\rm FS}(0; I) < 0$;
- **Agreement with Eq. (11)**: `max |g_theorem - g_2d_polar_gl| = 2.91e-5` (consistent with finite-$u_0$ $O(u_0^2)$ and 96-node GL precision);
- **Small-source universal limit ($\rho_* = 0.01$)**: `max |g_2d - (-0.25)| = 3.38e-5` across all $\Gamma \in [0.0, 1.0]$, confirming independence of limb darkening as $\rho_* \to 0$.

---

## 4. Independent Re-Computation of Confusion Wedge & Gaia DR4 Synergy (`PASS` with Audit Notes)

### 4.1 Fine-Grid Confusion-Wedge Area-Closure Bound
Recomputing $(A_{\rm obs}, g_{\rm obs})$ across the $(f_L, \rho_*)$ confusion wedge using **exact 2D Green's-theorem $A_{\rm FS}$** and **64x64 2D source-polar GL $g_{\rm FS}$** on a 400-point $u$-grid starting at $u = 0.002$ (incorporating the exact $u \in [0, 0.002]$ flux term $A_{\rm obs}(0) u_{\min}^2$):
- Across $\rho_* \in \{0.25, 0.50, 0.80, 1.00, 1.50, 2.00\}$, the global minimum Area-Closure violation anywhere in the $>2\%$-dip positive wedge is **$\min\max|\mathcal{I}_{\rm 1-img}| = 0.5037$** (at $\rho_* = 0.25$), confirming A3's `>= 0.499` lower bound;
- Along the fine-tuned plateau-mimic curve $(1+g_{\rm obs}(0))^2 = A_{\rm obs}(0)$, $\max|\mathcal{I}_{\rm 1-img}|$ ranges from **`1.132` to `1.353`** (A3: `1.108–1.353`).
- *(Minor precision note)*: Because our grid begins at $u = 0.002$ instead of $0.01$, $f_{L,\max}$ (where the $>2\%$ dip vanishes) extends slightly higher (`0.937` at $\rho_*=0.25$, `>= 0.95` at $\rho_* \ge 1.5$) than A3's `0.822–0.915`, without weakening the `>= 0.504` Area-Closure lower bound.

### 4.2 Gaia DR4 Cross-Channel Synergy (Replacing A3's `25x65` Linear Table with `60x160` Smooth Cubic 2D-FS Table)
We noticed A3's `round4_theorem_verify.py` used a coarse `25 x 65` piecewise-linear `RegularGridInterpolator` inside `least_squares` (with `rho >= 0.16`). Recomputing the Asimov $\Delta\chi^2$ fits against a **6-parameter twin-color blended FS-BH** using a **`60 x 160` cubic-interpolated 2D Green's-theorem/GL table** (`rho >= 0.06`) on BOTH A3's epoch realization (`seed=20261230`) and an independent realization (`seed=99991`):

| Case / Realization | `Phot-Only` $\Delta\chi^2$ | `Astro-Only` $\Delta\chi^2$ | `Joint` $\Delta\chi^2$ | Pure Synergy Gain |
| :--- | :---: | :---: | :---: | :---: |
| **Boson Star ($n=1, r_0=1.30$)** — A3 (`25x65` linear) | `175.2` | `3.6` | `740.4` | **`+561.6`** |
| **Boson Star ($n=1, r_0=1.30$)** — A5 (`seed=20261230`, `60x160` cubic) | `150.3` | `1.3` | `668.9` | **`+517.3`** |
| **Boson Star ($n=1, r_0=1.30$)** — A5 (`seed=99991`, `60x160` cubic) | `168.2` | `1.0` | `739.2` | **`+570.0`** |
| **Thick Shell ($x_s=1.50, \delta=0.35$)** — A3 (`25x65` linear) | `29,135.9` | `6.1` | `35,339.1` | **`+6,197.1`** |
| **Thick Shell ($x_s=1.50, \delta=0.35$)** — A5 (`seed=20261230`, `60x160` cubic) | `29,062.4` | `29.7` | `34,706.8` | **`+5,614.7`** |
| **Thick Shell ($x_s=1.50, \delta=0.35$)** — A5 (`seed=99991`, `60x160` cubic) | `9,924.6` | `14.9` | `14,886.6` | **`+4,947.1`** |

**Audit Conclusion on Synergy**:
- A3's coarse `25 x 65` linear table introduced ~10% upward optimization inflation on the smooth boson star (`740.4` vs `668.9` on identical epochs) and shifted the `astro_only` local minimum on the thick shell (`6.1` vs `29.7`, though with only 3 starts; both confirm astrometry-only is weak compared to photometry/joint!).
- Crucially, **the core scientific claim holds robustly**: across both smooth cubic 2D interpolation and independent random Gaia cadence realizations, astrometry alone is near-degenerate on the smooth boson star ($\Delta\chi^2_{\rm astro} \approx 1.0\text{--}1.3$), while joint fitting unlocks **$+517\text{ to }+570$ pure cross-channel Area-Closure synergy** (and **$+4,947\text{ to }+5,615$** on the thick hollow shell). There are zero sign mistakes and no fatal numerical artifacts.
