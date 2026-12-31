# Seat A5 Wave-1 Independent Benchmark & Verification Report

- **Seat**: A5 (Independent Re-Computation & Verification), Track A (`track-A-hollow-gaia`)
- **Date**: 2026-12-30
- **Independence**: Built strictly from first principles and the two frozen Gaia DR4 CSVs (`d:\AIForMath\projects\astro-new-physics\data\`). `seat-2` was **not read** during Wave 1.
- **Compute Policy**: CPU-only (`OMP_NUM_THREADS=4`, `MKL_NUM_THREADS=4`, `OPENBLAS_NUM_THREADS=4`, `NUMEXPR_NUM_THREADS=4`), RAM < 3 GB.
- **Deliverables in `seat-5`**:
  - [`lens_benchmark.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/lens_benchmark.py)
  - [`lens_benchmark.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/lens_benchmark.json)
  - [`verify_gaia_data.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/verify_gaia_data.py)
  - [`gaia_benchmark.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/gaia_benchmark.json)
  - [`benchmark_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/benchmark_report.md)

---

## 1. Gravitational Lensing Reference Harness (`lens_benchmark.py`)

### 1.1 First-Principles Formulation (Dimensionless Einstein Units: $M=1, R_E=1$)

For a spherically symmetric 3D mass density $\rho(r)$ normalized to $\int_0^\infty 4\pi r^2 \rho(r)\,dr = M$, the projected surface mass density (Abel transform) and cylindrical enclosed mass are:
$$\Sigma(s) = 2 \int_0^\infty \rho\!\left(\sqrt{s^2 + z^2}\right) dz, \qquad M_{\rm cyl}(b) = \int_0^b 2\pi s\, \Sigma(s)\,ds.$$
An independent 1D spherical-cap identity provides a cross-check:
$$M_{\rm cyl}(b) = \int_0^b 4\pi r^2 \rho(r)\,dr + \int_b^\infty 4\pi r^2 \rho(r)\left[1 - \sqrt{1 - \frac{b^2}{r^2}}\right] dr.$$

In units of $\theta_E$ ($\xi \equiv R_s / R_E$, $y \equiv \theta / \theta_E \in \mathbb{R}$, $u \equiv \beta / \theta_E \ge 0$), the signed 1D radial lens equation is:
$$f(y) = y - \alpha(y) - u = 0, \qquad \alpha(y) = \frac{m_{\rm cyl}(|y|)}{y} \quad (y \ne 0), \quad m_{\rm cyl}(|y|) \equiv \frac{M_{\rm cyl}(|y| R_E)}{M}.$$
For each image $y_i$, the signed magnification and observables are:
$$\mu_i = \left[\left(\frac{u}{y_i}\right)\left(\frac{du}{dy}\Big|_{y_i}\right)\right]^{-1}, \qquad A(u) = \sum_i |\mu_i|, \qquad \delta\theta(u) = \frac{\sum_i |\mu_i|\, y_i}{A(u)} - u.$$
Roots are bracketed on a domain-split dense grid ($N_{\rm grid} = 80{,}000$, cross-checked against $200{,}000$) splitting at $y = 0$ and $y = \pm \xi$, refined via Brent's method (`xtol=rtol=1e-13`), and derivatives $du/dy$ are cross-checked against central finite differences.

### 1.2 Analytical Limit & Quadrature Verification Gates

| Verification Gate | Method / Comparison | Max Observed Error | Pass Threshold |
| :--- | :--- | :---: | :---: |
| Thin spherical shell $M_{\rm cyl}(b)/M$ ($b \in [0, 2 R_s]$) | Abel & $s$-quadrature vs $1 - \sqrt{1-(b/R_s)^2}$ ($b \le R_s$), $1$ ($b \ge R_s$) | `2.25e-15` (rel) | `< 1e-8` |
| Uniform solid sphere $M_{\rm cyl}(b)/M$ | Direct 2D $(s,z)$ quadrature vs $1 - (1-(b/R_s)^2)^{3/2}$ | `2.18e-14` (rel) | `< 1e-8` |
| Gaussian shell ($\Delta R/R_s = 0.1$, $\sigma=\Delta R$) | Direct 2D $(s,z)$ quadrature vs 1D spherical-cap integral | `4.73e-15` (rel) | `< 1e-8` |
| Point-mass PSPL recovery (exact point mass) | Solver $A(u)$ vs $(u^2+2)/(u\sqrt{u^2+4})$ | `5.00e-14` (rel) | `< 1e-8` |
| Point-mass PSPL recovery (exact point mass) | Solver $\delta\theta(u)$ vs $u/(u^2+2)$ | `1.28e-12` (rel) | `< 1e-8` |
| Thin-shell grid refinement ($80\text{k}$ vs $200\text{k}$) | Max $\Delta A$, $\Delta(\delta\theta)$ across all $(\xi, u)$ | `1.29e-12` (abs) | `< 1e-10` |
| Finite-difference derivative check $du/dy$ | Max relative error across all 3 models & $(\xi, u)$ | `4.87e-09` (rel) | `< 1e-7` |

**PSPL $\xi \to 0$ Scaling Law (Thin Shell)**:
For any fixed $u > 0$, as $\xi \to 0^+$ such that $1/\xi - \xi > u$, a third interior central image persists at $y_c \approx -2\xi^2 u$, but its magnification vanishes strictly as $|\mu_c| \approx 4\xi^4$:
- $\xi = 10^{-1}$: $\max|\mu_c| = 4.164\times 10^{-4}$ ($4\xi^4 = 4\times 10^{-4}$), $\max|\Delta A/A_{\rm PSPL}| = 3.34\times 10^{-4}$, $\max|\Delta\delta\theta/\delta\theta_{\rm PSPL}| = 2.36\times 10^{-3}$.
- $\xi = 10^{-2}$: $\max|\mu_c| = 4.002\times 10^{-8}$ ($4\xi^4 = 4\times 10^{-8}$), $\max|\Delta A/A_{\rm PSPL}| = 3.77\times 10^{-8}$, $\max|\Delta\delta\theta/\delta\theta_{\rm PSPL}| = 2.64\times 10^{-7}$.
- $\xi = 10^{-3}$: $\max|\mu_c| = 4.000\times 10^{-12}$, $\max|\Delta A/A_{\rm PSPL}| = 3.77\times 10^{-12}$, $\max|\Delta\delta\theta/\delta\theta_{\rm PSPL}| = 2.64\times 10^{-11}$.
- $\xi = 10^{-4}$: $\max|\mu_c| = 4.000\times 10^{-16}$, $\max|\Delta A/A_{\rm PSPL}| = 4.57\times 10^{-14}$, $\max|\Delta\delta\theta/\delta\theta_{\rm PSPL}| = 1.80\times 10^{-13}$.

### 1.3 Thin Spherical Shell Radial Caustics & Edge Kinks

- $\xi = 0.5$ ($\le 1/\sqrt{2}$): Subcritical ($du/dy < 0$ for all $|y| < \xi$). No smooth radial caustic; shell-edge kink at $u_{\rm edge} = |0.5 - 2.0| = 1.5$.
- $\xi = 1.0$ ($> 1/\sqrt{2}$): Supercritical. Radial critical curve at $y_{\rm rad,crit} = 0.786151$, radial caustic at $u_{\rm rad} = 0.300283$, shell-edge kink at $u_{\rm edge} = 0.0$.
- $\xi = 1.5$: Radial critical curve at $y_{\rm rad,crit} = 1.414214$, radial caustic at $u_{\rm rad} = 0.942809$, shell-edge kink at $u_{\rm edge} = 0.833333$.
- $\xi = 2.0$: Radial critical curve at $y_{\rm rad,crit} = 1.956637$, radial caustic at $u_{\rm rad} = 1.551404$, shell-edge kink at $u_{\rm edge} = 1.5$.

### 1.4 Reference Lensing Tables ($\xi \in \{0.5, 1.0, 1.5, 2.0\}$, $u \in \{0.05, 0.2, 0.5, 1.0, 1.5, 2.0\}$)

*(Full per-image coordinates and magnifications are stored in `lens_benchmark.json`.)*

| $\xi$ | $u$ | $A_{\rm PSPL}$ | $\delta\theta_{\rm PSPL}$ | Thin Shell ($n$, $A$, $\delta\theta$) | Gaussian Shell $\Delta R/R_s=0.1$ ($n$, $A$, $\delta\theta$) | Solid Sphere ($n$, $A$, $\delta\theta$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.5 | 0.05 | 20.018745 | 0.024969 | 3, 20.999113, 0.019146 | 3, 21.037424, 0.018882 | 3, 20.058764, 0.024799 |
| 0.5 | 0.20 | 5.074690 | 0.098039 | 3, 5.828121, 0.035449 | 3, 5.841388, 0.034139 | 3, 5.115001, 0.095375 |
| 0.5 | 0.50 | 2.182821 | 0.222222 | 3, 2.478503, 0.092628 | 3, 2.453680, 0.102501 | 3, 2.224893, 0.206650 |
| 0.5 | 1.00 | 1.341641 | 0.333333 | 3, 1.391780, 0.268080 | 3, 1.454557, 0.191417 | 3, 1.392688, 0.276700 |
| 0.5 | 1.50 | 1.133333 | 0.352941 | 2, 1.133333, 0.352941 | 1, 1.066667, 0.500000 | 3, 1.249608, 0.146569 |
| 0.5 | 2.00 | 1.060660 | 0.333333 | 1, 1.030330, 0.414214 | 1, 1.030330, 0.414214 | 1, 1.030330, 0.414214 |
| 1.0 | 0.05 | 20.018745 | 0.024969 | 3, 15.723515, 0.735585 | 1, 3.961679, 0.049268 | 3, 29.655257, -0.190465 |
| 1.0 | 0.20 | 5.074690 | 0.098039 | 3, 10.390348, 0.544992 | 1, 4.884920, 0.216263 | 3, 29.831339, -0.652090 |
| 1.0 | 0.50 | 2.182821 | 0.222222 | 1, 1.591410, 0.780776 | 1, 1.611204, 0.780377 | 1, 1.591410, 0.780776 |
| 1.0 | 1.00 | 1.341641 | 0.333333 | 1, 1.170820, 0.618034 | 1, 1.170820, 0.618034 | 1, 1.170820, 0.618034 |
| 1.0 | 1.50 | 1.133333 | 0.352941 | 1, 1.066667, 0.500000 | 1, 1.066667, 0.500000 | 1, 1.066667, 0.500000 |
| 1.0 | 2.00 | 1.060660 | 0.333333 | 1, 1.030330, 0.414214 | 1, 1.030330, 0.414214 | 1, 1.030330, 0.414214 |
| 1.5 | 0.05 | 20.018745 | 0.024969 | 1, 1.653931, 0.014294 | 1, 1.644624, 0.014113 | 1, 8.824168, 0.099260 |
| 1.5 | 0.20 | 5.074690 | 0.098039 | 1, 1.667418, 0.057694 | 1, 1.658233, 0.056975 | 1, 6.897721, 0.360014 |
| 1.5 | 0.50 | 2.182821 | 0.222222 | 1, 1.763257, 0.152631 | 1, 1.756616, 0.151014 | 1, 3.301658, 0.634749 |
| 1.5 | 1.00 | 1.341641 | 0.333333 | 1, 1.170820, 0.618034 | 1, 2.425210, 0.552309 | 1, 1.170820, 0.618034 |
| 1.5 | 1.50 | 1.133333 | 0.352941 | 1, 1.066667, 0.500000 | 1, 1.068079, 0.499945 | 1, 1.066667, 0.500000 |
| 1.5 | 2.00 | 1.060660 | 0.333333 | 1, 1.030330, 0.414214 | 1, 1.030330, 0.414214 | 1, 1.030330, 0.414214 |
| 2.0 | 0.05 | 20.018745 | 0.024969 | 1, 1.306275, 0.007145 | 1, 1.302590, 0.007064 | 1, 2.557545, 0.029981 |
| 2.0 | 0.20 | 5.074690 | 0.098039 | 1, 1.308590, 0.028679 | 1, 1.304940, 0.028358 | 1, 2.521211, 0.118780 |
| 2.0 | 0.50 | 2.182821 | 0.222222 | 1, 1.322630, 0.073183 | 1, 1.319272, 0.072410 | 1, 2.333374, 0.281610 |
| 2.0 | 1.00 | 1.341641 | 0.333333 | 1, 1.395804, 0.159775 | 1, 1.397535, 0.158844 | 1, 1.813768, 0.467766 |
| 2.0 | 1.50 | 1.133333 | 0.352941 | 2, 3.200560, 0.381907 | 1, 2.013253, 0.339182 | 1, 1.066667, 0.500000 |
| 2.0 | 2.00 | 1.060660 | 0.333333 | 1, 1.030330, 0.414214 | 1, 1.060913, 0.411867 | 1, 1.030330, 0.414214 |

---

## 2. Frozen Gaia DR4 CSV Verification (`verify_gaia_data.py`)

### 2.1 Exact File Integrity & Dimensions

| Dataset | Size (bytes) | SHA-256 | Rows | Cols | Unique `source_id` |
| :--- | :---: | :--- | :---: | :---: | :---: |
| `gaiadr4_BhTwoBodyOrbit.csv` | `206,926` | `6fec77f007f3b6784f78a4373b264487efb07cfd7c2ee74df0e5491f440aee59` | `126` | `75` | `126` |
| `gaiadr4_VariMicrolensing.csv` | `1,112,039` | `b0a55ff80c994d164b4de7fdea9ad9e8e74f4000789cf2cc561bebfba6e27d6a` | `1,360` | `70` | `1,360` |

Both files passed independent cross-checks between Python's `csv.reader` and `pandas.read_csv` with zero malformed rows and zero `inf`/`-inf` values.

### 2.2 Key Column Missingness & Exact Summary Statistics

#### `gaiadr4_BhTwoBodyOrbit.csv` ($N = 126$)

| Column | Missing | Missing Rate | Min | Median | Mean | p95 | Max |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `m2` | 40 / 126 | 31.75% | 2.56043 | 7.48014 | 8.05785 | 14.5260 | 37.3954 |
| `period` | 0 / 126 | 0.00% | 1.87779 | 149.316 | 649.026 | 2299.83 | 4399.63 |
| `eccentricity` | 0 / 126 | 0.00% | 0.002428 | 0.334944 | 0.382274 | 0.806929 | 0.989860 |
| `astrometric_jitter` | 7 / 126 | 5.56% | 0.0 | 0.030242 | 0.050321 | 0.142066 | 0.568560 |

Additional domain counts (`BhTwoBodyOrbit`):
- `confidence_level == 1`: `26` rows (`confidence_level > 1`: `100` rows);
- `m2 > 3 M_sun` (among non-null): `83`; `m2 > 5 M_sun`: `60`;
- `astrometric_jitter == 0`: `30` rows (`> 0`: `89` rows; `7` missing);
- `m2.notna() & astrometric_jitter.notna()`: `85` rows.

#### `gaiadr4_VariMicrolensing.csv` ($N = 1,360$)

| Column | Missing | Missing Rate | Min | Median | Mean | p95 | Max |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `paczynski0_chi2` | 0 / 1360 | 0.00% | 0.560257 | 16.4879 | 130.861 | 161.388 | 44970.1 |
| `paczynski1_chi2` | 0 / 1360 | 0.00% | 0.560257 | 15.6114 | 126.455 | 155.987 | 44562.7 |
| `paczynski2_chi2` | 0 / 1360 | 0.00% | 0.460957 | 14.9766 | 103.575 | 136.048 | 26305.3 |
| `paczynski3_chi2` | 0 / 1360 | 0.00% | 0.0 | 104.663 | 905.466 | 2776.83 | 473589 |
| `paczynski3_chi2_dof` | 0 / 1360 | 0.00% | 0.0 | 1.66599 | 20.3329 | 52.9262 | 12462.9 |
| `paczynski3_einstein_radius` | 0 / 1360 | 0.00% | -489.137 | 0.634877 | 2.21878 | 20.2119 | 190.705 |

Categorical & Data-Hygiene Findings (`VariMicrolensing`):
- `paczynski3_flag_negative`: `False = 726` (53.38%), `True = 634` (46.62%).
- **Critical Wave-2 Hygiene Alert (Sentinel Zeros)**: Exactly **84** rows have `paczynski3_chi2 == 0` AND `paczynski3_chi2_dof == 0` AND `paczynski3_einstein_radius == 0` AND `paczynski3_einstein_radius_error == 0`. Excluding these 84 zeroed-out rows, only **47** rows (not 131) have `paczynski3_chi2 < paczynski2_chi2`, and **16** rows (not 100) have `paczynski3_chi2_dof < paczynski2_chi2_dof`.
- **Negative Flag vs Negative Radius Independence**: `paczynski3_flag_negative == True` (634 rows) includes **492** rows with `paczynski3_einstein_radius > 0` and **142** rows with `<= 0`, while `paczynski3_flag_negative == False` (726 rows) includes **486** rows with `> 0` and **240** rows with `<= 0`. Among rows with `paczynski3_flag_negative == False`, `einstein_radius > 0`, and `SNR >= 3`, there are **191** events.

---

## 3. Universal Research Ruler Summary

- **Prediction**: Direct 2D/Abel numerical quadrature of 3D $\rho(r)$ and domain-split radial root-bracketing will reproduce exact analytical shell/sphere/PSPL limits to $< 10^{-8}$, while revealing multi-image/caustic transitions sensitive to shell thickness $\Delta R/R_s$ and Gaia DR4 table caveats.
- **Evidence**: All 6 analytical/convergence gates passed at $10^{-15}$ to $10^{-12}$ precision (`lens_benchmark.json`). Thin shells at $\xi \sim 1$ exhibit sharp positive astrometric jumps ($\delta\theta = 0.736\,\theta_E$ vs PSPL $0.025\,\theta_E$ at $u=0.05$) and flat-top suppression at $\xi \ge 1.5$, while Gaussian thickness $\Delta R/R_s = 0.1$ washes out the $\xi = 1.0, u = 0.05$ radial caustic ($A: 15.72 \to 3.96$). Frozen Gaia DR4 tables match exact row counts `(126, 75)` and `(1360, 70)` with `84` sentinel-zero `paczynski3` rows and `31.75%` missing `m2`.
- **Judgment Update**: Independent Wave-1 reference benchmarks and data integrity invariants are locked. Any Wave-2 candidate ranking on `VariMicrolensing` MUST mask out the 84 sentinel-zero `paczynski3` rows and account for `paczynski3_chi2` combining astrometry + photometry vs photometric-only `paczynski0/1/2_chi2`.
- **Next Decisive Action (Wave 2)**: Upon coordinator authorization, independently re-compute Seat A2's hollow-shell light-curve/astrometric fits, orbital precession predictions, and top Gaia DR4 candidate rankings against this locked reference harness.
- **Falsification Criteria**: Any Seat A2 numerical solver deviating from `lens_benchmark.json` beyond discretization tolerances, failing the PSPL $\xi \to 0$ recovery, or ranking `VariMicrolensing` anomalies using the 84 sentinel-zero `paczynski3` rows will be flagged as a reproducible numerical or selection defect.
