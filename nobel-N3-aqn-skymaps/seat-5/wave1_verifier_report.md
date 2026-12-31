# Seat N3-5 Wave-1 Independent Verification & Benchmark Report

- **Seat:** N3-5 (Independent Numerical Verifier & High-Precision Benchmark Builder)
- **Topic:** N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Sky-Map Hunt & White-Dwarf Ignition
- **Isolation Status:** Strictly blind Wave-1 clean-room execution inside `seat-5/` (zero reads of `seat-1..seat-4`, `seat-6`, or `data/`)
- **Environment:** Python `3.12.10`, NumPy `2.6.0`, SciPy `1.18.1`, mpmath `1.3.0` (CPU-only, threads=`2`)
- **Total Wall-Clock Runtime:** `15.382 s`
- **Peak RSS (Windows PeakWorkingSetSize):** `105.95 MiB` (limit `< 2048 MiB`)
- **Overall Self-Test Verdict:** `ALL_4_MODULES_PASS`

## 0. Module-Level Pass/Fail & Performance Summary

| Module | Status | Runtime (s) | Key Precision / Verification Metric |
| :--- | :---: | :---: | :--- |
| **Module 1:** 30-Digit AQN Electrosphere & Bandpasses | `PASS` | 0.646 | mpquad rel err `0.00e+00`, GL+Lag rel err `1.32e-14`, root err `5.52e-51` |
| **Module 2:** Exact LOS Projection & Spatial Orthogonality | `PASS` | 0.896 | analytic limit err `3.66e-16`, 3-method max rel err `1.36e-14` |
| **Module 3:** Relativistic WD Structure & Carbon Ignition | `PASS` | 10.203 | virial err `2.13e-12`, RK4 vs DOP853 M err `2.66e-10`, drag err `3.64e-11` |
| **Module 4:** Survival-Likelihood & Spatial Coverage (`N_MC=2000`) | `PASS` | 3.635 | monotonicity violations `0`, guard `OK`, GLS err `7.63e-15` |

## 1. Module 1 — 30-Digit `mpmath` AQN Electrosphere Bremsstrahlung & Bandpasses

### 1.1 Exact Spectral Integral Identities (`mp.dps = 50`)

From first-principles derivation of the Forbes & Zhitnitsky (2008, `arXiv:0802.3830`) electrosphere spectral exitance
$\frac{dF}{d\omega}(\omega, T) = \frac{4}{45}\frac{\alpha^{5/2}}{\pi} T^3 (T/m_e)^{1/4} (1+x)e^{-x} h(x)$ with $x = \omega/T$:

| Kernel Convention | Exact Analytic Formula for $I = \int_0^\infty (1+x)e^{-x}h(x)\,dx$ | 30-Digit Value | Ratio to FZ08 `60` | `mp.quad` Rel. Err. | Gauss-Laguerre Rel. Err. |
| :--- | :--- | :---: | :---: | :---: | :---: |
| Exact Boltzmann (FZ08 App. A) | $58 + 24\ln 2$ | `74.635532333438687426013570914996` | `1.243926` | `0.00e+00` | `1.32e-14` |
| Piecewise (FZ08 Eq. 10) | $22 + 24\ln 2 + 12e^{-1} + 24\gamma + 24E_1(1)$ | `62.168476010625270507968076929954` | `1.036141` | `0.00e+00` | `1.78e-14` |
| 2-Particle CM Exact | $58 + 48\ln 2$ (with $\sqrt{2}$ prefactor) | `91.271064666877` | `1.521184` | — | — |

- **Audit Note for Wave 2:** Using the exact Appendix A kernel raises $F_{\rm tot}(T)$ by **+24.39%** relative to FZ08's rounded `60` ($16/3$ prefactor), while the exact integral of FZ08's piecewise $h(x)$ raises $F_{\rm tot}(T)$ by **+3.61%**. Both conventions must be tracked explicitly when comparing Seat 2 outputs.
- **$T = 1\,\text{eV}$ Surface Flux Check:** $F_{\rm tot}^{\rm FZ08} = 1.805630e+06\,\text{erg cm}^{-2}\text{s}^{-1} = 1.126986e+09\,\text{GeV cm}^{-2}\text{s}^{-1}$; $F_{\rm tot}^{\rm exact} = 2.246070e+06\,\text{erg cm}^{-2}\text{s}^{-1}$ ($F_{\rm tot}^{\rm exact}/F_{\rm BB} = 2.184254e-06$).
- **Partition Conservation Check:** Max error of sum over 8 disjoint bands covering $[0, \infty)$ across all 14 temperatures: `2.67e-51`.
- **Flambaum-Samsonov / `2512.05401` Eq. (7) Check:** At $M_{\rm AQN}=100\,\text{g}$, $\rho_{\rm nuc}=3.5\times 10^{14}\,\text{g/cm}^3$, $k_B T=0.3\,\text{eV}$, unscreened $(R_{\rm eff}/R)^2 = 936.13$ (published `936`).

### 1.2 Exact Bandpass Fractions (Exact Boltzmann Kernel `h_exact`, Selected Temperatures)

| $T_{\rm AQN}$ (eV) | $F_{\rm tot}^{\rm exact}$ ($\text{erg cm}^{-2}\text{s}^{-1}$) | GALEX NUV (`4.38–7.00 eV`) | GALEX FUV (`6.94–9.22 eV`) | EUV (`13.6–100 eV`) | eROSITA (`200–2300 eV`) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.2 | `2.4033e+03` | `2.550997e-09` | `1.073606e-14` | `7.023046e-29` | `0.000000e+00` |
| 0.5 | `1.1804e+05` | `5.955767e-04` | `5.141003e-06` | `1.549828e-11` | `2.614725e-172` |
| 1 | `2.2461e+06` | `2.650320e-02` | `2.715556e-03` | `6.776795e-06` | `9.505120e-86` |
| 2 | `4.2737e+07` | `1.196571e-01` | `3.954260e-02` | `3.524640e-03` | `1.293197e-42` |
| 5 | `2.0992e+09` | `1.644353e-01` | `1.015676e-01` | `1.184818e-01` | `6.122642e-17` |
| 10 | `3.9941e+10` | `1.235141e-01` | `9.001354e-02` | `3.478676e-01` | `1.572852e-08` |
| 50 | `3.7329e+13` | `3.964068e-02` | `3.181779e-02` | `5.778939e-01` | `4.073707e-02` |
| 100 | `7.1027e+14` | `2.277050e-02` | `1.850039e-02` | `4.218324e-01` | `2.114272e-01` |
| 500 | `6.6381e+17` | `5.912093e-03` | `4.883556e-03` | `1.338277e-01` | `6.917271e-01` |
| 1000 | `1.2631e+19` | `3.248066e-03` | `2.695930e-03` | `7.665623e-02` | `6.684988e-01` |

### 1.3 Equilibrium Temperature Benchmarks $T_{\rm AQN}(n_{\rm gas}, v, R_{\rm eff}/R)$ ($g=0.1, \kappa_{\rm ann}=1$)

| Environment | $n_{\rm gas}$ ($\text{cm}^{-3}$) | $v$ (km/s) | $R_{\rm eff}/R$ | $T_{\rm eq}^{\rm exact}$ (eV) | $T_{\rm eq}^{\rm pw}$ (eV) | $T_{\rm eq}^{\rm FZ08}$ (eV) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Dwarf_HI_LeoT | 0.1 | 15 | 1 | `0.094979` | `0.099153` | `0.099985` |
| Dwarf_HI_DDO154 | 1 | 30 | 1 | `0.192200` | `0.200646` | `0.202329` |
| MW_WNM | 0.5 | 220 | 1 | `0.260929` | `0.272395` | `0.274680` |
| MW_CNM | 30 | 220 | 1 | `0.683772` | `0.713818` | `0.719806` |
| MW_WIM_Reff10 | 0.03 | 220 | 10 | `0.397756` | `0.415235` | `0.418718` |
| MW_WIM_Reff100 | 0.03 | 220 | 100 | `1.175453` | `1.227105` | `1.237399` |
| Fornax_ICM_Reff1 | 0.001 | 350 | 1 | `0.067440` | `0.070403` | `0.070994` |
| Fornax_ICM_Reff30 | 0.001 | 350 | 30 | `0.334220` | `0.348907` | `0.351834` |
| Virgo_ICM_Reff100 | 0.01 | 600 | 100 | `1.149386` | `1.199893` | `1.209958` |

Coupled Nonlinear Debye-Screened Ionized Plasma Solutions ($M_{\rm AQN} = 100\,\text{g}$, verified `mpmath` vs `scipy.brentq` max rel err `4.45e-16`):

| Environment | $n_{\rm gas}$ ($\text{cm}^{-3}$) | $v$ (km/s) | $T_{\rm gas}$ (K) | Self-Consistent $R_{\rm eff}/R$ | $R_{\rm eff}/\lambda_D$ | $T_{\rm AQN}^{\rm exact}$ (eV) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Dwarf_HII_100g | 0.1 | 30 | 1.0e+04 | `17.2745` | `3.234e-07` | `0.427334` |
| MW_WIM_100g | 0.03 | 220 | 8.0e+03 | `5.7312` | `6.571e-08` | `0.306090` |
| Fornax_ICM_100g | 0.001 | 350 | 1.5e+07 | `1.7092` | `8.263e-11` | `0.086788` |
| Virgo_ICM_100g | 0.01 | 600 | 2.5e+07 | `2.1159` | `2.506e-10` | `0.187269` |

## 2. Module 2 — Exact Halo + Gas LOS Projection & Spatial-Filter Orthogonality

- **Analytic Boundary Unit Tests:** Spherical $\exp(-r) \to 2R K_1(R)$ rel err `3.01e-16`; pure pISO rel err `2.00e-16`; pure NFW (Bartelmann 1996) rel err `2.19e-16`; pure Burkert $R=0$ rel err `1.41e-16`; face-on exponential disk $N_{\rm HI}$ rel err `3.66e-16`.

### 2.1 Three-Method LOS Quadrature Convergence (`quad` vs Double-Exponential vs Composite Gauss-Legendre)

| Halo Profile | DE `N=64` Max Rel. Err. | DE `N=128` Max Rel. Err. | DE `N=256` Max Rel. Err. | DE `N=384` Max Rel. Err. | Comp-GL `N=256` Max Rel. Err. |
| :--- | :---: | :---: | :---: | :---: | :---: |
| NFW | `1.57e-04` | `1.31e-07` | `5.26e-12` | `4.06e-15` | `2.02e-16` |
| Burkert | `2.89e-03` | `9.15e-07` | `3.23e-11` | `4.09e-15` | `3.63e-16` |
| pISO | `4.40e-03` | `3.32e-06` | `2.49e-10` | `1.36e-14` | `3.71e-16` |

### 2.2 Area-Weighted Spatial-Filter Orthogonality ($R/R_d \in [0.05, 5.0]$)

| Geometry | Halo | $r_{\rm halo}/R_d$ | $r(T_{\rm AQN}, N_{\rm HI})$ | $r(T_{\rm AQN}, N_{\rm HI}^{1.4})$ | $R^2$ vs $[1, N_{\rm HI}, N_{\rm HI}^{1.4}]$ | VIF | Surviving $\eta_\perp$ | $\kappa(G)$ |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Spherical exp | NFW | 0.5 | 0.55287 | 0.62749 | 0.565238 | 2.3 | `0.65085` | `5.01e+02` |
| Spherical exp | NFW | 1 | 0.64986 | 0.72584 | 0.698778 | 3.3 | `0.53725` | `6.05e+02` |
| Spherical exp | NFW | 2 | 0.73308 | 0.80576 | 0.799470 | 5.0 | `0.43337` | `7.27e+02` |
| Spherical exp | NFW | 5 | 0.80938 | 0.87411 | 0.874652 | 8.0 | `0.33661` | `8.58e+02` |
| Spherical exp | Burkert | 0.5 | 0.70024 | 0.78112 | 0.804344 | 5.1 | `0.43195` | `8.11e+02` |
| Spherical exp | Burkert | 1 | 0.84412 | 0.91180 | 0.952452 | 21.0 | `0.20790` | `1.80e+03` |
| Spherical exp | Burkert | 2 | 0.94112 | 0.98230 | 0.996317 | 271.5 | `0.05554` | `8.44e+03` |
| Spherical exp | Burkert | 5 | 0.99043 | 0.99974 | 0.999991 | 116349.4 | `0.00249` | `9.53e+05` |
| Spherical exp | pISO | 0.5 | 0.82436 | 0.89310 | 0.924390 | 13.2 | `0.26222` | `1.29e+03` |
| Spherical exp | pISO | 1 | 0.91808 | 0.96751 | 0.988815 | 89.4 | `0.09780` | `3.94e+03` |
| Spherical exp | pISO | 2 | 0.97547 | 0.99812 | 0.999895 | 9505.2 | `0.00904` | `1.30e+05` |
| Spherical exp | pISO | 5 | 0.99805 | 0.99490 | 0.999822 | 5620.9 | `0.01085` | `4.54e+04` |
| exp_HI_disk_inc0deg | NFW | 1.5 | 0.61311 | 0.70979 | 0.689055 | 3.2 | `0.55226` | `3.48e+02` |
| exp_HI_disk_inc0deg | Burkert | 1.5 | 0.92327 | 0.97943 | 0.997188 | 355.7 | `0.05068` | `8.16e+03` |
| exp_HI_disk_inc0deg | pISO | 1.5 | 0.96879 | 0.99798 | 0.998824 | 850.1 | `0.03199` | `8.77e+03` |
| exp_HI_disk_inc60deg | NFW | 1.5 | 0.65098 | 0.75422 | 0.732844 | 3.7 | `0.51355` | `2.63e+02` |
| exp_HI_disk_inc60deg | Burkert | 1.5 | 0.92391 | 0.98306 | 0.996276 | 268.5 | `0.05948` | `4.47e+03` |
| exp_HI_disk_inc60deg | pISO | 1.5 | 0.96732 | 0.99893 | 0.999577 | 2366.1 | `0.01978` | `1.97e+04` |

- **Key Structural Finding for Wave-2 Audit:** For cored halos (`Burkert`, `pISO`) with $r_c / R_d \ge 2$, $\Sigma_{\rm AQN}(R)$ has $R^2 > 0.996$ against $\operatorname{span}\{1, N_{\rm HI}, N_{\rm HI}^{1.4}\}$ ($\text{VIF} > 270$, rising above $10^4$ at $r_c/R_d \ge 2\text{–}5$, with surviving orthogonal fraction $\eta_\perp < 0.06$), meaning single-galaxy spatial filtering suffers severe degeneracy unless halos are cuspy (`NFW`, $\eta_\perp \approx 0.34\text{–}0.65$ spherical and $0.51\text{–}0.55$ disk) or multi-galaxy amplitude scaling across distinct $\rho_{\rm DM}/\Delta v$ systems breaks collinearity.

## 3. Module 3 — Relativistic-Degenerate WD Structure & Carbon-Ignition Verifier

- **Chandrasekhar Limit Cross-Check ($\mu_e=2.0$):** Analytic Lane-Emden $n=3$ limit $M_{\rm Ch} = 1.456298\,M_\odot$, numerical $x_c=500$ $M = 1.456266\,M_\odot$ (rel err `2.20e-05`). GR TOV ideal peak mass: `1.41661 M_sun`; GR TOV + Salpeter C/O Coulomb peak mass: `1.38157 M_sun`.
- **ODE Solver Verification:** Max Newtonian relativistic virial identity error $|3\int P\,dV + W|/|W| = 2.13e-12$; independent RK4 vs DOP853 cross-check at $x_c=2.0$: $\Delta M/M = 2.66e-10$, $\Delta R/R = 5.22e-06$.

### 3.1 Relativistic WD Structure & Timmes–Woosley (1992) Ignition Grid ($M_{\rm WD} \in [0.80, 1.38]\,M_\odot$)

| $M_{\rm WD}$ ($M_\odot$) | $\rho_c^{\rm TOV}$ ($\text{g/cm}^3$) | $\rho_c^{\rm TOV+Coul}$ ($\text{g/cm}^3$) | $R_{\rm WD}^{\rm TOV}$ (km) | $v_{\rm esc,surf}$ (km/s) | $v_{\rm esc,core}$ (km/s) | $\lambda_{\rm trig}^{\rm FGR20}$ (cm) | $E_{\rm crit}^{\rm FGR20}$ (GeV) | $\sigma_{\min}^{\rm SS20}$ ($\text{cm}^2$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.80 | `9.263e+06` | `1.081e+07` | 7192.5 | 5433 | 8755 | `6.060e-02` | `9.807e+24` | `1.707e-02` |
| 0.85 | `1.211e+07` | `1.424e+07` | 6814.4 | 5754 | 9326 | `3.544e-02` | `2.138e+24` | `5.837e-03` |
| 0.90 | `1.595e+07` | `1.891e+07` | 6442.1 | 6089 | 9933 | `2.045e-02` | `4.533e+23` | `1.944e-03` |
| 1.00 | `2.855e+07` | `3.475e+07` | 5702.7 | 6822 | 11292 | `6.381e-03` | `1.750e+22` | `1.892e-04` |
| 1.10 | `5.502e+07` | `6.993e+07` | 4946.3 | 7683 | 12948 | `1.718e-03` | `4.713e+20` | `1.372e-05` |
| 1.15 | `7.993e+07` | `1.051e+08` | 4550.6 | 8190 | 13952 | `8.139e-04` | `6.161e+19` | `3.079e-06` |
| 1.20 | `1.217e+08` | `1.679e+08` | 4134.0 | 8778 | 15141 | `3.511e-04` | `6.349e+18` | `5.729e-07` |
| 1.25 | `1.987e+08` | `2.959e+08` | 3685.4 | 9488 | 16612 | `1.317e-04` | `4.583e+17` | `8.064e-08` |
| 1.30 | `3.633e+08` | `6.220e+08` | 3185.3 | 10408 | 18560 | `1.011e-04` | `3.125e+17` | `4.323e-08` |
| 1.33 | `5.724e+08` | `1.151e+09` | 2845.0 | 11139 | 20137 | `8.346e-05` | `2.437e+17` | `2.744e-08` |
| 1.35 | `8.269e+08` | `2.025e+09` | 2591.2 | 11760 | 21489 | `7.148e-05` | `2.010e+17` | `1.900e-08` |
| 1.37 | `1.301e+09` | `4.912e+09` | 2303.7 | 12564 | 23258 | `5.905e-05` | `1.601e+17` | `1.208e-08` |
| 1.38 | `1.717e+09` | `1.294e+10` | 2140.8 | 13080 | 24400 | `5.254e-05` | `1.400e+17` | `9.150e-09` |

### 3.2 Published Literature Cross-Checks (`Fedderke+ 2020 Table 1` & `Sidhu & Starkman 2020`)

| $M_{\rm WD}$ ($M_\odot$) | $\rho_c$ Ours vs FGR20 Table 1 | $R_{\rm WD}/R_\odot$ Ours vs FGR20 | $c_s/c$ Ours vs FGR20 | $E_{\rm crit}$ (GeV) Ours vs FGR20 |
| :---: | :---: | :---: | :---: | :---: |
| 0.85 | `1.211e+07` vs `1.20e+07` (1.009x) | `9.7950e-03` vs `1.0e-02` | `0.0122` vs `0.020` | `2.14e+24` vs `1.0e+24` (2.14x) |
| 1.10 | `5.502e+07` vs `5.50e+07` (1.000x) | `7.1099e-03` vs `7.0e-03` | `0.0163` vs `0.028` | `4.71e+20` vs `2.0e+20` (2.36x) |
| 1.20 | `1.217e+08` vs `1.30e+08` (0.936x) | `5.9422e-03` vs `6.0e-03` | `0.0187` vs `0.030` | `6.35e+18` vs `2.0e+18` (3.17x) |

- **Sound-Speed Audit Note:** Exact relativistic Fermi gas sound speed obeys $c_s/c = \sqrt{dP/d\varepsilon} = \sqrt{m_e/(3\mu_e m_u)}\,x_F/(1+x_F^2)^{1/4}$ (`0.0122, 0.0163, 0.0187` at `0.85, 1.10, 1.20 M_sun`), whereas FGR20 Table 1 quotes values larger by $\approx \sqrt{3}$ (consistent with dropping the $1/3$ factor in $P \sim \frac{1}{3} n_e p_F v_F$).
- **Sidhu & Starkman (2020) Elastic-Macro Drag Upper Bound ($1.20\,M_\odot$, $C_d=2$):** $(\sigma_x/M_x)_{\max} = 8.747e-16\,\text{cm}^2\text{g}^{-1}$ at $r=0.5 R_{\rm WD}$ ($1.931e-16\,\text{cm}^2\text{g}^{-1}$ at $r=0.2 R_{\rm WD}$), directly matching Sidhu & Starkman's published $\sim 10^{-16}\,\text{cm}^2\text{g}^{-1}$ benchmark (integrating-factor vs DOP853 cross-check err `3.64e-11`).
- **Gravitational Focusing & Single-WD Exposure ($1.20\,M_\odot$, $1\,\text{Gyr}$, $\rho_{\rm DM}=0.4\,\text{GeV/cm}^3$, $v_\infty=220\,\text{km/s}$):** focusing factor `1 + (v_esc/v_inf)^2 = 1592.9`, $A_{\rm gccs} = 8.552e+20\,\text{cm}^2$, 95% C.L. single-WD mass reach $M_{\max} = 1.413e+20\,\text{g}$.
- **AQN vs Elastic-Macro Deposition Contrast:** At $1.20\,M_\odot$ core, AQN baryon-annihilation linear energy deposition exceeds elastic scattering at the same geometric cross section by `789.7x`, yielding $E_{\rm dep}(\lambda_{\rm trig})/E_{\rm crit} = 3.988e+01$ for $M_{\rm AQN}=100\,\text{g}$.

## 4. Module 4 — Frequentist Survival-Likelihood & Spatial Coverage Verifier (`N_MC = 2,000`)

### 4.1 White-Dwarf Ensemble Survival Likelihood

- **25-WD Ensemble ($E_{\rm tot} = 6.238063$):** Exact Poisson 95% C.L. limit $f_{95} = 0.480234$; Gaussian-nuisance marginalized limit ($\sigma_{\rm sys} = 0.2$) $f_{95}^{\rm sys} = 0.513076$ (inflation factor `1.0684x`, numerical quadrature cross-check rel err `0.00e+00`).
- **Monotonicity & Coverage (`N_MC = 2,000`):** Subset monotonicity violations: `0`; Garwood exact Poisson coverage: `0.9475` ($\mu=3$) and `0.9600` ($\mu=50$); WD survival-with-nuisance ($\sigma_{\rm sys}=0.15$) coverage: `0.9450` (inside `[0.935, 0.965]`).

### 4.2 Multi-Galaxy Correlated Spatial Profile-Likelihood Engine (`6 galaxies x 12 bins = 72 bins`)

- **Guards & Exact Consistency:** Strict `T_det` vs `T_excl` guard: `PASS`; total nested monotonicity violations (WD subsets + galaxy Fisher + nuisance $\sigma_\mu$ + 2,000-MC nested $\chi^2$ + $T_{\rm excl}(\mu)$ + CL nesting): `0`; Cholesky GLS vs direct 19x19 block-normal solve max error: `7.63e-15`.
- **Nested Galaxy Fisher Monotonicity ($\sigma_\mu$ for $G=1\dots 6$):** `0.03959`, `0.03074`, `0.03037`, `0.03034`, `0.03024`, `0.02322`
- **Nested Nuisance Monotonicity ($\sigma_\mu$ for $p=0,1,2,3$ bg terms/galaxy):** `0.00985`, `0.01016`, `0.01542`, `0.02322`

| $\mu_{\rm true} / \sigma_\mu$ | `N_MC` | Exact Neyman 95% Cov. | $\tilde{q}_\mu$ Asymptotic 95% Cov. | Power-Constrained 95% Cov. | Empirical $\operatorname{std}(\hat{\mu}) / \sigma_\mu$ |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.0 | 2000 | `1.0000` | `1.0000` | `1.0000` | `1.0196` |
| 0.5 | 2000 | `0.9535` | `0.9960` | `1.0000` | `0.9908` |
| 1.0 | 2000 | `0.9515` | `0.9705` | `1.0000` | `1.0238` |
| 2.0 | 2000 | `0.9530` | `0.9530` | `0.9530` | `1.0042` |
| 5.0 | 2000 | `0.9475` | `0.9475` | `0.9475` | `1.0010` |

- **Null Discovery Distribution Check ($\mu_{\rm true} = 0$):** Empirical $P(T_{\rm det} = 0) = 0.5000$ (expected `0.5000`); $P(T_{\rm det} > 2.7055) = 0.0545$ (expected `0.0500`).

## 5. Wave-2 Audit Readiness Protocol

In Wave 2, this independent harness is ready to audit `N3-1..N3-4` on:
1. Exact AQN spectral normalization convention (`16/3` vs `I_pw` vs `I_exact`), GALEX/eROSITA bandpass fractions, and coupled Debye-screened $T_{\rm AQN}$ equilibrium roots (`< 1e-12`).
2. Exact SPARC/LITTLE THINGS/HI4PI halo+gas LOS projections, radial covariance conditioning, and VIF/orthogonality degeneration in cored vs cuspy dwarfs (`< 1e-10`).
3. Exact Gaia DR3 massive-WD $\rho_c(M_{\rm WD})$, $R_{\rm WD}(M_{\rm WD})$, GR TOV + Salpeter Coulomb sensitivity near $1.35\text{–}1.38\,M_\odot$, Timmes–Woosley trigger energies, and Sidhu–Starkman drag cutoff.
4. Exact frequentist WD survival limits and multi-galaxy profile-likelihood exclusion curves with verified `T_det`/`T_excl` separation, `0` nested monotonicity violations, and end-to-end `N_MC >= 500` coverage calibration.
