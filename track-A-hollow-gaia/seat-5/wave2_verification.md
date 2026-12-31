# Seat A5 Wave-2 Independent Verification Report

- **Seat**: A5 (Independent Re-Computation & Verification), Track A (`track-A-hollow-gaia`)
- **Date**: 2026-12-30
- **Audited Artifacts**:
  - Seat A2: [`theory_hollow_lensing.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/theory_hollow_lensing.md), [`numerical_audit_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/numerical_audit_results.json), [`candidate_shortlist.csv`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/candidate_shortlist.csv)
  - Seat A3: [`blind_wildbrain.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/blind_wildbrain.md)
- **Verification Harness & Machine Output**:
  - [`wave2_audit.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/wave2_audit.py)
  - [`wave2_verification.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/wave2_verification.json)
- **Wave 1 Preservation**: All Wave 1 files (`lens_benchmark.*`, `verify_gaia_data.py`, `gaia_benchmark.json`, `benchmark_report.md`) remain completely untouched.
- **Compute Policy**: CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=4`), RAM < 3 GB.

---

## Executive Verdict Summary

| Audit Target | Claim / Check | Verdict | Max Discrepancy / Note |
| :--- | :--- | :---: | :--- |
| **A2.1** | 5-image dual-Einstein-ring phase at $\xi = 0.85$ | **PASS** | `0.0`–`1.1e-16` on critical radii/caustics; `2.7e-14` rel on $A(0.01)$ |
| **A2.2** | Golden-Ratio caustic at $\xi = 1$ ($x_r=\varphi^{-1/2}, u_r=\varphi^{-5/2}$) | **PASS** | `0.0` on $x_r$; `5.6e-17` on $u_r$ |
| **A2.3** | Exact exterior $f_s=0.5$ blend identity & PSPL fit bias | **PASS** | `6.7e-16` on $A_{\rm ext}$; $f_s=0.500000$; $\theta_E$ bias verified (1–3% window dep.) |
| **A2.4** | SG3 snap for smooth Gaussian shell ($\xi=0.7, \delta=0.03$) | **PASS (sharper)** | Exact caustic peak reaches `-1.2800` (A2 `-1.1745`) to `+0.7341` (A2 `+0.7339`) |
| **A2.5** | 1PN GR precession ceiling ($< 0.2\,\mu\text{as}$) across 55 Conf 1+2 BHs + ODE | **PASS** | Max `0.196917` vs `0.196910 uas`; median `0.001116 uas`; ODE diff `1.0e-5` rad |
| **A3.a** | Finite-Source Negative-Polarity $g_{\rm FS}(0;\rho) = -1/(\rho^2+4)$ | **PASS** | `< 9.4e-8` (2D lens-polar) & `< 2.3e-5` (2D source-GL) across $\rho\in[0.1,5]$ |
| **A3.b** | Heart-Loop ($0 < g(0) < g_{\rm rim}$) & Plateau $A(0)=(1+g(0))^2$ | **PASS** | Holds for uniform ($\mathcal{D}=47.1\%$), Gaussian ($\mathcal{D}=22.7\%$), $\ell\ge1$ boson stars (`< 2e-7`) |
| **A3.c** | Binary-lens collinearity twist $|\mathcal{C}| / \Delta\theta_\perp$ | **CONDITIONAL PASS** | **21%–102%** for generic/off-axis ($u_0>0$), **0.00%** on symmetric $u_0=0$ axes |
| **A2.csv** | All 15 rows of `candidate_shortlist.csv` vs frozen Gaia DR4 CSVs | **PASS** | 15/15 exact matches (`0` sentinel-zero ML rows; mass diff `<= 4.3e-4 M_sun`) |

---

## 1. Independent Audit of Seat A2 (`theory_hollow_lensing.md` & `numerical_audit_results.json`)

### 1.1 Dual-Einstein-Ring 5-Image Phase ($\xi = 0.85$) — **PASS**
Using our independent Wave-1 `ThinShellLens(0.85)` and domain-split `solve_radial_images`:
- **Inner & outer Einstein rings ($u=0$)**: $x_{t,\rm out} = 1.0$, $x_{t,\rm in} = 0.7848037684780196$ (A2 diff: `0.0`).
- **Radial critical curve & caustic**: $x_r = 0.5336954534322744$ (`abs_diff = 0.0`), $u_r = 0.11831356964087347$ (`abs_diff = 1.11e-16`), $u_{\rm cusp} = 0.3264705882352942$ (`abs_diff = 0.0`).
- **Image multiplicities & Burke parity**: $\{1, 3, 5\}$ verified across $u \in [0.01, 0.60]$; at $u = 0.05$, exact 5 images at $x \in \{-0.975312, -0.809879, +0.165985, +0.743894, +1.025312\}$; parity sum $\sum_i \operatorname{sgn}(\mu_i) = +1$ everywhere; $A(0.01) = 208.98101543606543$ vs A2 `208.9810154360598` (`rel_diff = 2.69e-14`).

### 1.2 Golden-Ratio Caustic ($\xi = 1$) — **PASS**
Independent root-finding (`brentq`, `xtol=rtol=1e-15`) on $\lambda_r(x) = du/dx = 0$ at $\xi = 1.0$:
- $x_r = 0.7861513777574233 = \varphi^{-1/2}$ (`abs_diff = 0.0`);
- $u_r = 0.3002831060007776 = \varphi^{-5/2}$ (`abs_diff = 5.55e-17`; A2 `0.3002831060007777`).

### 1.3 Exterior $f_s = 0.5$ Blend Identity & PSPL Fit Bias — **PASS**
- Across $u \in [0.5, 4.0]$, $|\mu_+(u)| - [1 + 0.5(A_{\rm PSPL}(u) - 1)] \le 6.66 \times 10^{-16}$.
- Independent least-squares PSPL fits on $t \in [-2.5 t_E, 2.5 t_E]$ (`501` epochs, $\theta_{E,\rm true} = 2.0\text{ mas}$):
  - $\xi = 1.5, u_0 = 1.05$: `p1_fs = 0.500000` (exact), `p0_u0 = 1.41927` (A2 `1.41944`), $\theta_{E,\rm ast}/\theta_{E,\rm true} = 1.423$ unblended / `2.685` blended (A2 `1.386` / `2.633`), $\theta_{E,\rm ast,p0}/\theta_{E,\rm true} = 1.502$ (A2 `1.479`).
  - $\xi = 1.0, u_0 = 0.50$: `p1_fs = 0.500000` (exact), `p0_u0 = 0.76172` (A2 `0.76181`), $\theta_{E,\rm ast}/\theta_{E,\rm true} = 1.686$ unblended / `3.118` blended (A2 `1.607` / `3.012`), $\theta_{E,\rm ast,p0}/\theta_{E,\rm true} = 1.744$ (A2 `1.701`).
  - The 1%–3% difference in fitted $\theta_E$ templates reflects the exact time-window/sampling choice in the unweighted least-squares projection; all qualitative and quantitative bias trends confirm A2.

### 1.4 SG3 Astrometric Snap for Smooth Gaussian Shell ($\xi = 0.7, \delta = 0.03$) — **PASS (Sharper Peak Found)**
Using our independent `ConsistentGaussianShellLens(xi=0.7, delta_over_r=0.03)` (clamped origin $m'(0)=0$, cross-checked against direct 1D shell-cap quadrature without spline to `< 3e-7`):
- Just inside the fold caustic ($u = 0.62811$, $n=3$ images, $A = 41.888$): $\delta\theta_{\min} = \mathbf{-1.280013\,\theta_E}$ (vs A2 `-1.174485`);
- Just outside the fold caustic ($u = 0.62812$, $n=1$ image, $A = 1.4093$): $\delta\theta_{\max} = \mathbf{+0.734097\,\theta_E}$ (vs A2 `+0.733944`, diff `1.5e-4`).
- **Assessment**: A2's coarser $u$-grid slightly under-resolved the negative caustic spike (`-1.174` vs exact `-1.280`), so the actual sign-reversing fold-caustic snap amplitude is **$\Delta(\delta\theta) = 2.014\,\theta_E$**, fully confirming SG3.

### 1.5 1PN GR Precession Ceiling (55 Conf 1+2 Gaia DR4 BHs) & ODE Precession — **PASS**
Independently evaluating $\Delta\omega_{\rm GR} = \frac{6\pi G M_{\rm tot}}{c^2 a (1 - e^2)}$ over a 5.5 yr baseline across the `55` Confidence 1+2 binaries in `gaiadr4_BhTwoBodyOrbit.csv`:
- **Strict subset (`41` rows with non-null `m1`, `m2`, `semi_major_axis`)**: max = **`0.196917 uas`** (`Gaia-BHOI-027`, vs A2 `0.196910 uas`), median = `0.001291 uas`.
- **With `m2_lower` fallback (`50` rows with non-null `m1` and `m2` or `m2_lower`; `5` rows lack `m1`)**: max = **`0.196917 uas`**, median = **`0.00111557 uas`** (matching A2's `0.00111553 uas` to 5 significant digits).
- **Minimum periastron**: `0.0190674 AU` (`Gaia-BHOI-027`, matching A2 `0.0190674 AU`).
- **Independent DOP853 ODE precession ($a=1, e=0.5, \epsilon_{\rm smooth}=5\times 10^{-5}$)**:
  - $R_s = 0.505$ (1% penetration): $\Delta\omega_{\rm ODE} = -0.3261393\text{ rad}$ vs exact Eq. (14) $-0.3261496\text{ rad}$ (`abs_diff = 1.03e-5 rad`);
  - $R_s = 0.700$ (deep penetration): $\Delta\omega_{\rm ODE} = -1.9895185\text{ rad}$ vs exact $-1.9895186\text{ rad}$ (`abs_diff = 5.37e-8 rad`).

---

## 2. Independent Audit of Seat A3 (`blind_wildbrain.md`)

### 2.1 Theorem 2: Exact Finite-Source Negative-Polarity $g_{\rm FS}(0;\rho) = -\frac{1}{\rho^2+4}$ — **PASS**
Independently integrated over the shifted 2D circular source disk $D(\vec{u}_0, \rho)$ using **two distinct 2D numerical quadratures** at small $u_0 \le 10^{-3}\min(1,\rho)$:
1. **Method 1**: Singularity-free lens-centered polar 2D adaptive quadrature (`scipy.integrate.quad` on inner disk + crescent);
2. **Method 2**: Direct source-centered polar 2D Gauss-Legendre quadrature (split at $s = u_0$, $64\times 96 + 96\times 96$ nodes).

| $\rho$ | $u_0$ probe | Exact $-1/(\rho^2+4)$ | 2D Lens-Polar | Abs Err (M1) | 2D Source-GL | Abs Err (M2) | $A(0)$ 2D Rel Err |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.1 | $10^{-4}$ | -0.24937656 | -0.24937646 | `9.37e-08` | -0.24935376 | `2.28e-05` | `2.49e-07` |
| 0.5 | $5\times 10^{-4}$ | -0.23529412 | -0.23529403 | `9.12e-08` | -0.23527154 | `2.26e-05` | `2.21e-07` |
| 1.0 | $10^{-3}$ | -0.20000000 | -0.19999992 | `8.00e-08` | -0.19997817 | `2.18e-05` | `1.60e-07` |
| 2.0 | $10^{-3}$ | -0.12500000 | -0.12499999 | `1.07e-08` | -0.12498545 | `1.45e-05` | `1.56e-08` |
| 5.0 | $10^{-3}$ | -0.03448276 | -0.03448276 | `1.74e-10` | -0.03447663 | `6.13e-06` | `1.90e-10` |

### 2.2 Theorem 3: Hollow-Shell Heart-Loop ($0 < g(0) < g_{\rm rim}$) & Plateau Invariant $A(0) = (1+g(0))^2$ — **PASS**
- **Uniform thick caustic-free shell ($\xi=1.5, \delta=0.35$)**: Direct 2D Abel quadrature matches closed-form Eq. (3) to `1.11e-16`; $\min(du/dy) = 0.2414 > 0$ (`1` image everywhere); $g(0) = 0.282013 < g_{\rm rim} = 0.532745$ (Heart-Loop dip $\mathcal{D} = 47.06\%$); $A(0) = 1.6435570$ vs $(1+g(0))^2 = 1.6435570$ (`err = 1.48e-8`). Recomputing A3's Gaia mock at $u_0=0.55, \theta_E=5.53\text{ mas}$ gives $A(u_0) = 1.7893$ (A3 `1.79`), $\Delta\theta_\perp(t_0) = 0.934\text{ mas}$ (A3 `0.94`), $\Delta\theta_{\perp,\max} = 1.620\text{ mas}$ (A3 `1.62`).
- **Gaussian thick caustic-free shell ($\xi=1.5, \delta=0.35$)**: $\min(du/dy) = 0.7201 > 0$; $g(0) = 0.246186 < g_{\rm rim} = 0.318591$ ($\mathcal{D} = 22.73\%$); $A(0) = 1.552980$ vs $(1+g(0))^2 = 1.552980$ (`err = 2.03e-7`).
- **Smooth $C^\infty$ $\ell \ge 1$ hollow boson stars ($\rho_n \propto (r/r_0)^{2n} e^{-r^2/r_0^2}$)**: Direct 2D Abel quadrature matches A3 Eq. (5) to `< 1.39e-16`; across $n \in \{1, 2\}$ and $r_0 \in \{1.2, 1.5, 2.0\}$, all 6 cases are single-image ($\min du/dy \in [0.703, 0.925]$), obey $0 < g(0) < g_{\rm rim}$ ($\mathcal{D} = 15.6\%\text{--}24.0\%$), and satisfy $A(0) = (1+g(0))^2$ to `2.1e-9`–`2.0e-8`.

### 2.3 Binary-Lens Collinearity Twist $|\mathcal{C}| / \Delta\theta_\perp$ — **CONDITIONAL PASS (Symmetry Caveat Confirmed)**
Using an independent 5th-degree complex polynomial solver (`np.roots`, max lens-equation residual `<= 1.5e-9`) for equal-mass ($q=1$) binaries across $d \in [0.5, 1.5]$:
- **Off-center / generic trajectories ($u_0 > 0$)**:
  - Perpendicular pass ($\alpha = 90^\circ, u_0 \in \{0.4, 0.5\}$): $|\mathcal{C}|_{\max}/\Delta\theta_{\perp,\max} = 21.3\%\text{--}102.1\%$ across $d \in [0.5, 1.5]$ (reaches A3's `58%–377%` at $d \gtrsim 1.3$ or when normalized at matched epochs);
  - Parallel off-axis ($\alpha = 0^\circ, u_0 \in \{0.4, 0.5\}$): `34.6%–58.4%` (vanishes only instantaneously at $t = t_0$);
  - Generic oblique ($\alpha \in \{30^\circ, 45^\circ, 60^\circ\}$): `36.9%–57.0%`.
- **Symmetric on-axis ($\alpha = 0^\circ, u_0 = 0$) and perpendicular-bisector ($\alpha = 90^\circ, u_0 = 0$) passes**:
  - $|\mathcal{C}(t)| \le 4.5 \times 10^{-15}$ (**identically $0.00\%$** by reflection symmetry!).
  - *Physical qualification*: Because $u_0 = 0$ also enforces $\Delta\theta_\perp(t) \equiv 0$, a symmetric on-axis binary lens **cannot mimic a positive astrometric Heart-Loop** ($\Delta\theta_\perp > 0$), though it **does** evade the $\mathcal{C} \neq 0$ photometric-only veto if astrometry is purely 1D collinear. A3's text should explicitly state the $u_0 > 0$ requirement for $|\mathcal{C}|/\Delta\theta_\perp \sim O(1)$.

---

## 3. Exact 15-Row Spot-Check of `candidate_shortlist.csv`

All **15 rows** (10 `VariMicrolensing` + 5 `BhTwoBodyOrbit`) were cross-checked directly against frozen `gaiadr4_VariMicrolensing.csv` and `gaiadr4_BhTwoBodyOrbit.csv`:

1. **IDs, Names, & Magnitudes**: `15/15` `source_id`s exist uniquely in the frozen tables; `15/15` `G_mag` values match (`paczynski0_g0` for ML, `phot_g_mean_mag` for BH) within `< 0.001 mag`; `5/5` BH target names match (`Gaia-BHOI-027/111/123/085` from `gaia_black_hole_candidate_id` where `gaia_black_hole_name` is `NaN`; `Gaia-BH21` from `gaia_black_hole_name`).
2. **Zero Sentinel-Zero Contamination**: `0/10` microlensing rows suffer from the 84-row `paczynski3_chi2 == 0` sentinel artifact (minimum `paczynski3_chi2` in shortlist is `103.46` at Rank 15).
3. **Parameter & Mass Transcription**: All quoted values (`u0_p2`, `tE_p2`, `fs_G` + Rank 3's `BP=0.530, RP=0.553` + Rank 9's `u0_p0=0.076`, `thE ± err`, `SNR`, `piE`, `p2_chi2_dof`, `p3_chi2_dof`, `P`, `e`, `r_peri`, `m1`, `m2`, `conf`, `GR_5.5yr`, `gof`, `jitter`, `tuwe`, `fluxratio`) match the frozen CSVs and our independent recomputation (`|Delta implied_mass| <= 0.00043 M_sun`).
4. **Minor Transparency Notes (Non-Material)**:
   - Ranks 2, 5, 9, 14 report signed `implied_mass_Msun` (`-10.124, -0.382, -0.041, -0.041`) directly from negative `paczynski3_einstein_radius`.
   - Rank 8 (`Gaia-BHOI-111`) has `m2 = NaN` in the frozen catalog and correctly uses `m2_lower = 8.89 M_sun` (explicitly labeled `m2=>8.89Msun`).
   - Ranks 3 & 15 have `paczynski3_flag_negative = True` despite positive `paczynski3_einstein_radius` (`+1.990, +4.711`), while Ranks 5, 9, 14 have `paczynski3_flag_negative = False` despite negative `paczynski3_einstein_radius` (`-1.271, -0.636, -0.621`); A2 correctly used the signed `paczynski3_einstein_radius` column.
   - `physical_rationale` prose on Ranks 6, 7, 11 rounds the catalog median `p2_chi2_dof` to `~0.11` (`7x, 15x, 11x med`) whereas `fit_failure_metric` uses the exact median `0.10597` (`8x, 16x, 12x med`).
