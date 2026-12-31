# Seat N2-5 Wave-1 Independent Verification Harness & Reference Benchmarks

- **Timestamp (UTC):** `2026-12-30T22:45:37Z`
- **Environment:** Python `3.12.10`, NumPy `2.6.0`, SciPy `1.18.1`, mpmath `1.3.0`, SymPy `1.14.0`
- **Hardware Policy:** CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`, `CUDA_VISIBLE_DEVICES=''`), Peak RSS `1106.61 MiB` (`< 2048 MiB`), Total Runtime `145.97 s`
- **Overall Self-Test Verdict:** `ALL_4_MODULES_PASSED`
- **Harness SHA-256:** `3571855b57239c13a3e18817e97e538bf9c0b270ed19f19419803d7f15bf6f5e` (`wave1_verifier_harness.py`)

---
## Module 1 — Exact Hydrogenic & Coulomb–Whittaker Continuum Overlap Engine

- **Status:** `PASS` (runtime `15.566 s`)
- **Units & Continuum Normalization (Convention A):** Bohr units $a_0 = 1/(\alpha\mu) = 1$, energy unit $\alpha^2\mu$, $R_{k\ell}^{(k)}(r) = \sqrt{2/\pi}\, F_\ell(-1/k, kr)/r$ ($\langle k\ell | k'\ell\rangle = \delta(k-k')$). Energy-normalized conversion: $R_{k\ell}^{(E)} = R_{k\ell}^{(k)}/\sqrt{k}$. Stimulated classical Auger rate: $\gamma_{\rm Auger}^{\rm stim} = \mathcal{A} (M_1/M)(M_2/M)(\alpha^2\mu)$ where $\mathcal{A} = (2\pi/k)|\tilde{I}_{\rm tot}|^2$.
- **Orthonormality Checks:** Bound–bound max error `5.33e-15` (float64 Gauss–Laguerre), `0.00e+00` (50-digit exact); Continuum–bound max error `1.02e-56` (55-digit exact ${}_2F_1$), `1.42e-14` (float64 Gauss–Legendre) across 20 pairs.
- **3-Way Slater Cross-Check Max Discrepancies:** `|2F1 - mpmath.quad| = 6.05e-34`, `|2F1 - scipy_f64_2D| = 6.11e-17`, `|Wigner3j - sph_harm_y_2D| = 7.77e-16`.

### Table 1A — Exact 15-Digit Radial Slater Integrals $R^L$, Angular Factors $A^L$, and Rate Coefficients $\mathcal{A}$

| Channel | $k$ ($a_0^{-1}$) | Term ($L$) | $R^L$ (exact 16 digits) | $|R^L_{\rm 2F1}-R^L_{\rm quad}|$ | $|R^L_{\rm 2F1}-R^L_{\rm f64}|$ | $A^L$ (exact) | $\tilde{I}_{\rm tot}$ ($k$-norm) | $\mathcal{A} = \frac{2\pi}{k}|\tilde{I}_{\rm tot}|^2$ |
|---|---:|---|---:|---:|---:|---|---:|---:|
| 2\|211> -> \|100> + \|k22> | `0.7071067812` | `direct_L1` ($L=1$) | `0.06175945706657355` | `6.3e-35` | `4.4e-17` | `sqrt(30)/15` | `0.022551365183089` | `4.518981273531e-03` |
| 2\|322> -> \|211> + \|k33> | `0.1666666667` | `direct_L1` ($L=1$) | `0.04870115851732885` | `1.6e-34` | `6.1e-17` | `sqrt(210)/35` | `0.020766537532303` | `1.625770733988e-02` |
| ↳ (coherent term) |  | `direct_L3` ($L=3$) | `0.03055068796677382` | `6.1e-34` | `4.6e-17` | `sqrt(210)/735` |  |  |
| 2\|322> -> \|100> + \|k44> | `0.8819171037` | `direct_L2` ($L=2$) | `0.003966631986335925` | `8.3e-36` | `1.1e-17` | `sqrt(70)/35` | `0.000948206406554` | `6.405571359251e-06` |
| \|211> + \|322> -> \|100> + \|k33> | `0.7993052539` | `direct_L1` ($L=1$) | `0.01720312348778369` | `1.5e-35` | `5.4e-17` | `sqrt(7)/7` | `0.008954093795835` | `6.302465536337e-04` |
| ↳ (coherent term) |  | `exchange_L2` ($L=2$) | `0.0108119698532367` | `5.5e-35` | `5.2e-18` | `3*sqrt(7)/35` |  |  |
| 2\|322> -> \|211> + \|k53> [bonus] | `0.1666666667` | `direct_L3` ($L=3$) | `0.01187999515028082` | `7.1e-35` | `1.3e-17` | `-sqrt(2310)/1617` | `-0.000353111802190` | `4.700624778216e-06` |
| 2\|322> -> \|200> + \|k44> [bonus] | `0.1666666667` | `direct_L2` ($L=2$) | `-0.04037952127061206` | `2.2e-34` | `3.4e-17` | `sqrt(70)/35` | `-0.009652551810772` | `3.512492467388e-03` |

### Table 1B — Exact Self-Gravity Energy Shifts (Hartree & Exchange)

Single-particle shift $\Delta E_a^{\rm self} = -(M_c/M)(\alpha^2\mu)\,\mathcal{C}_{a,a}$; cross-level shift $\Delta E_{b\leftarrow a} = -(M_a/M)(\alpha^2\mu)\,\mathcal{C}_{b\leftarrow a}$.

| Coefficient | Exact Rational | Value (16 digits) | `scipy` float64 | $|\Delta_{\rm f64}|$ |
|---|---|---:|---:|---:|
| `C_100_self` | `5/8` | `0.625` | `0.625000000000000` | `2.2e-16` |
| `C_211_self` | `237/1280` | `0.18515625` | `0.185156250000000` | `2.8e-17` |
| `C_322_self` | `43459/483840` | `0.08982101521164021` | `0.089821015211640` | `1.4e-16` |
| `C_100_from_211_Hartree` | `59/243` | `0.242798353909465` | `0.242798353909465` | `8.3e-17` |
| `C_100_from_211_Exchange` | `112/6561` | `0.01707056851089773` | `0.017070568510898` | `0.0e+00` |
| `C_100_from_211_Hartree_plus_Exchange` | `1705/6561` | `0.2598689224203627` | — | — |
| `C_211_from_322_Hartree` | `1482743/13671875` | `0.1084520594285714` | — | — |
| `C_211_from_322_Exchange` | `26002944/1708984375` | `0.01521543694628571` | — | — |
| `C_211_from_322_Hartree_plus_Exchange` | `211345819/1708984375` | `0.1236674963748571` | — | — |

- **Net self-gravity shift of continuum ejection energy for $2|211\rangle \to |100\rangle + |k22\rangle$:** $\delta \tilde{E}_k / (M_{211}/M) = `-463757/4199040` = `-0.110443577580`$ (Hartree+Exchange) vs `-19831/155520` = `-0.127514146091` (Hartree only).

---
## Module 2 — Exact Free-Space 2x-Padded Hockney–Eastwood 3D Poisson Kernel Audit

- **Status:** `PASS` (runtime `4.883 s`)
- **Exact self-cell integral:** $C_{\rm cube} = 3\ln(2+\sqrt{3}) - \pi/2 = `2.380077363979553`$.

### Table 2A — Opposite-Corner Unit Test (Separation $1.19078493\,L > L$)

| $N$ | $\sigma/h$ | Exact $\Phi(\mathbf{r}_1)$ | HE Cell-Avg Rel Err | HE Pointwise Rel Err | Buggy $R_{\rm trunc}=L$ Rel Err |
|---:|---:|---:|---:|---:|---:|
| 32 | 1.50 | `-0.8397822097` | `1.146e-07` | `1.146e-07` | `1.000000` |
| 64 | 2.00 | `-0.8397822097` | `5.658e-14` | `5.658e-14` | `1.000000` |
| 96 | 2.00 | `-0.8397822097` | `2.644e-16` | `6.610e-16` | `1.000000` |

### Table 2B — Exact $|211\rangle$ Analytical Self-Potential ($L = 48\,a_0$) & Azimuthal $m=4$ Cubic Aliasing Floor

| $N$ | $h/a_0$ | Cell-Avg `max|dPhi|` | Cell-Avg `rel_L2` | Cell-Avg `E_self` rel err | Pointwise `max|dPhi|` | $m=4$ Vol-Err | $m=4$ Ring ($r=4a_0$) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 32 | 1.500 | `4.027e-03` | `2.719e-03` | `8.579e-03` | `3.781e-03` | `3.739e-04` | `1.428e-04` |
| 64 | 0.750 | `7.549e-04` | `5.012e-04` | `1.515e-03` | `6.611e-04` | `2.751e-06` | `5.198e-07` |
| 96 | 0.500 | `3.443e-04` | `2.211e-04` | `6.589e-04` | `3.014e-04` | `1.226e-07` | `1.356e-08` |
| 128 | 0.375 | `1.955e-04` | `1.244e-04` | `3.699e-04` | `1.709e-04` | `1.204e-08` | `1.950e-09` |

- **Empirical Convergence Order ($N=64\to 128$):** Cell-Avg $L_\infty = 1.95$, Cell-Avg $L_2 = 2.01$, Pointwise $L_\infty = 1.95$.

---
## Module 3 — Exact Kerr Leaver–Nollert Eigenvalues vs Small-$\alpha$ Approximation & Conservation Audit

- **Status:** `PASS` (runtime `123.337 s`)
- **Convention Check:** Dolan (2007) Eq. (28) / Baumann+ (2019) Eq. (2.21) corrects Detweiler (1980) Eq. (25) by factor 1/2: Im(w_{211}) -> (1/48)*a_* * alpha^8 * mu (field amplitude rate), while cloud mass/number rate is Gamma_cloud = 2*Im(w) -> (1/24)*a_* * alpha^8 * mu.
- **Internal Leaver Convergence ($N_1\to 2N_1$):** max relative change in $\operatorname{Im}(\omega)$ = `1.42e-07`.
- **Independent ODE Shooting Cross-Check (5 points):** max rel diff in $\operatorname{Re}(\omega)$ = `2.14e-14`, in $\operatorname{Im}(\omega)$ = `6.74e-11`.

### Table 3A — Exact Kerr $\operatorname{Im}(\omega)/\mu$ vs Detweiler/Dolan Small-$\alpha$ Formula

| Mode | $a_*$ | $\alpha$ | $\operatorname{Re}(\omega)/\mu$ | $\operatorname{Im}(\omega)/\mu$ (Exact) | $\operatorname{Im}(\omega)/\mu$ (Det/Dolan) | Ratio Exact/Det | Small-$\alpha$ Rel Err | Regime |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| \|100> | 0.90 | 0.05 | `0.9987222587` | `-2.376060e-06` | `-1.792619e-06` | `1.3255` | `2.455e-01` | absorbing |
| \|100> | 0.90 | 0.10 | `0.9944887787` | `-1.385878e-04` | `-5.714842e-05` | `2.4251` | `5.876e-01` | absorbing |
| \|100> | 0.90 | 0.20 | `0.9750301800` | `-8.312109e-03` | `-1.801180e-03` | `4.6148` | `7.833e-01` | absorbing |
| \|100> | 0.90 | 0.30 | `0.9584859684` | `-3.465529e-02` | `-1.332879e-02` | `2.6000` | `6.154e-01` | absorbing |
| \|100> | 0.90 | 0.40 | `0.9537769312` | `-6.498477e-02` | `-5.410893e-02` | `1.2010` | `1.674e-01` | absorbing |
| \|100> | 0.99 | 0.05 | `0.9987219756` | `-2.140455e-06` | `-1.424551e-06` | `1.5025` | `3.345e-01` | absorbing |
| \|100> | 0.99 | 0.10 | `0.9944769755` | `-1.401523e-04` | `-4.541448e-05` | `3.0861` | `6.760e-01` | absorbing |
| \|100> | 0.99 | 0.20 | `0.9751068789` | `-8.529087e-03` | `-1.431355e-03` | `5.9588` | `8.322e-01` | absorbing |
| \|100> | 0.99 | 0.30 | `0.9590898872` | `-3.476423e-02` | `-1.059207e-02` | `3.2821` | `6.953e-01` | absorbing |
| \|100> | 0.99 | 0.40 | `0.9547407725` | `-6.461494e-02` | `-4.299907e-02` | `1.5027` | `3.345e-01` | absorbing |
| \|211> | 0.90 | 0.05 | `0.9996866886` | `+4.270540e-13` | `+4.692301e-13` | `0.9101` | `9.876e-02` | superradiant |
| \|211> | 0.90 | 0.10 | `0.9987371756` | `+6.875156e-11` | `+7.230310e-11` | `0.9509` | `5.166e-02` | superradiant |
| \|211> | 0.90 | 0.20 | `0.9947936688` | `+7.781017e-09` | `+5.219856e-09` | `1.4907` | `3.292e-01` | superradiant |
| \|211> | 0.90 | 0.30 | `0.9876517878` | `+4.925865e-08` | `+1.265968e-08` | `3.8910` | `7.430e-01` | superradiant |
| \|211> | 0.90 | 0.40 | `0.9760942636` | `-1.102922e-05` | `-7.426483e-07` | `14.8512` | `9.327e-01` | absorbing |
| \|211> | 0.99 | 0.05 | `0.9996866909` | `+4.653036e-13` | `+5.611074e-13` | `0.8293` | `2.059e-01` | superradiant |
| \|211> | 0.99 | 0.10 | `0.9987372534` | `+7.389143e-11` | `+9.536271e-11` | `0.7748` | `2.906e-01` | superradiant |
| \|211> | 0.99 | 0.20 | `0.9947965553` | `+8.034029e-09` | `+8.774901e-09` | `0.9156` | `9.222e-02` | superradiant |
| \|211> | 0.99 | 0.30 | `0.9876811304` | `+8.935584e-08` | `+5.045462e-08` | `1.7710` | `4.354e-01` | superradiant |
| \|211> | 0.99 | 0.40 | `0.9763110052` | `+3.311376e-07` | `+3.777688e-08` | `8.7656` | `8.859e-01` | superradiant |
| \|322> | 0.90 | 0.05 | `0.9998609805` | `+1.620546e-20` | `+1.877282e-20` | `0.8632` | `1.584e-01` | superradiant |
| \|322> | 0.90 | 0.10 | `0.9994423874` | `+4.185967e-17` | `+5.164874e-17` | `0.8105` | `2.339e-01` | superradiant |
| \|322> | 0.90 | 0.20 | `0.9977455694` | `+7.595447e-14` | `+8.716053e-14` | `0.8714` | `1.475e-01` | superradiant |
| \|322> | 0.90 | 0.30 | `0.9948384941` | `+4.798582e-12` | `+4.024783e-12` | `1.1923` | `1.613e-01` | superradiant |
| \|322> | 0.90 | 0.40 | `0.9905994441` | `+7.829773e-11` | `+3.766861e-11` | `2.0786` | `5.189e-01` | superradiant |
| \|322> | 0.99 | 0.05 | `0.9998609808` | `+2.048264e-20` | `+2.565319e-20` | `0.7984` | `2.524e-01` | superradiant |
| \|322> | 0.99 | 0.10 | `0.9994423963` | `+5.288238e-17` | `+7.695661e-17` | `0.6872` | `4.552e-01` | superradiant |
| \|322> | 0.99 | 0.20 | `0.9977458652` | `+9.559814e-14` | `+1.589293e-13` | `0.6015` | `6.625e-01` | superradiant |
| \|322> | 0.99 | 0.30 | `0.9948408944` | `+5.988499e-12` | `+9.397501e-12` | `0.6372` | `5.693e-01` | superradiant |
| \|322> | 0.99 | 0.40 | `0.9906106067` | `+9.627328e-11` | `+1.184053e-10` | `0.8131` | `2.299e-01` | superradiant |

### Table 3B — Auger Stimulated $|100\rangle$ Pumping vs Exact Kerr Horizon Absorption ($2|211\rangle \to |100\rangle + |k22\rangle$)

| $a_*$ | $\alpha$ | $\Gamma_{100}^{\rm abs}/\mu$ | $\Gamma_{211}^{\rm sr}/\mu$ | $(M_c/M)_{\rm crit}$ for $|100\rangle$ runaway | $\gamma_{\rm Auger}^{\rm stim}/\Gamma_{100}^{\rm abs}$ at $M_c/M=0.05$ |
|---:|---:|---:|---:|---:|---:|
| 0.90 | 0.05 | `4.7521e-06` | `+8.5411e-13` | `0.6486` | `5.9434e-03` |
| 0.90 | 0.10 | `2.7718e-04` | `+1.3750e-10` | `2.4766` | `4.0759e-04` |
| 0.90 | 0.20 | `1.6624e-02` | `+1.5562e-08` | `9.5900` | `2.7183e-05` |
| 0.90 | 0.30 | `6.9311e-02` | `+9.8517e-08` | `13.0544` | `1.4670e-05` |
| 0.90 | 0.40 | `1.2997e-01` | `-2.2058e-05` | `13.4073` | `1.3908e-05` |
| 0.99 | 0.05 | `4.2809e-06` | `+9.3061e-13` | `0.6156` | `6.5976e-03` |
| 0.99 | 0.10 | `2.8030e-04` | `+1.4778e-10` | `2.4905` | `4.0304e-04` |
| 0.99 | 0.20 | `1.7058e-02` | `+1.6068e-08` | `9.7144` | `2.6492e-05` |
| 0.99 | 0.30 | `6.9528e-02` | `+1.7871e-07` | `13.0749` | `1.4624e-05` |
| 0.99 | 0.40 | `1.2923e-01` | `+6.6228e-07` | `13.3691` | `1.3987e-05` |

### Conservation & Signed-Balance Audit (GLRK3 6th-Order Symplectic Integrator)
- Unitary mode: `max |dN/N| = 8.88e-16`, `max |dL_z| = 9.99e-16`, `max |dE/E| = 8.98e-16`.
- Open dissipative mode ($\Gamma_{100}<0, \Gamma_{211}>0$): signed-balance relative residuals `N: 3.93e-14`, `L_z: 2.03e-14`, `E: 9.32e-14`.

---
## Module 4 — Regge-Plane Exclusion & Coverage Audit

- **Status:** `PASS` (runtime `2.185 s`)
- **Audit 4A (Nested Monotonicity across 100 boson masses):** `T_excl` violations = `0`, Bayesian `P_surv` violations = `0`. 95% CL excluded mass points: Auger OFF = `68`, depletion $0.1\times$ = `63`, depletion $0.01\times$ = `59`.
- **Audit 4B (Coverage Calibration on 2000 synthetic $K=5$ catalogs):**
  - Exact Chernoff $\bar{\chi}^2_5$ 95% critical value = `7.4797` → boundary empirical FPR = `0.0560` (target `0.050`), interior FPR = `0.0000`, forbidden-zone power = `1.0000`.
  - Negative control (naive $\chi^2_1$ crit = `3.8415`) → boundary FPR = `0.2415` (severe under-coverage detected).
- **Audit 4C (Zero `T_det` vs `T_excl` Confusion):**
  - Pile-up catalog (below Regge curve): `T_excl = 0.0000` (`p_excl = 1.0000`), `T_det = 7.1950`.
  - Forbidden catalog (above Regge curve): `T_excl = 309.60` (`p_excl = 4.420e-66`), `T_det = 0.0000`.

---
Full machine-readable results: `wave1_verifier_results.json` (strict RFC-8259 JSON, `allow_nan=False`).
