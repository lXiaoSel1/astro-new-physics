# Seat N3-4 (Red Team Adversary): Wave-3 Standalone Adversarial Attack Harness (`N3-W3-RT-1 .. N3-W3-RT-10`)

- **Seat / Role:** Seat N3-4 — Blind Red Team Adversary (Counterexample & Failure-Mode Hunter)
- **Scope:** Standalone, clean-room first-principles reproduction and weaponization of Codex Round-1 counterexamples (`#2, #3, #4, #7, #12, #13, #14, #21, #24, #25, #31, #32`, plus real `GF21` Q-branch CMD fraction and `Picker+ 2026` Table I sum) ready to audit `N3-2` (`seat-2/wave3_aqn_*`) and `N3-3` (`seat-3/wave3_sparc_galex_*`) before `N3-5` verification and `N3-6` final audit.
- **Isolation & Hardware:** Strictly additive inside `seat-4/` (all 6 Wave-1 & Wave-2 files preserved byte-identical); ZERO imports from `seat-2` or `seat-3`; NEVER read `seat-6/`; CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR_NUM_THREADS=2`), RAM `< 500 MB`, ZERO GPU; deterministic seed `2026123104`; runtime `58.36 s`.
- **Artifact Receipts (64-hex SHA-256):**
  - `seat-4/wave3_redteam_prearm.py`: `1410411503ab66d9836d29ce019367edc25cffd308c8902475092c2945cf4264`
  - `seat-4/wave3_redteam_prearm.json` (strict RFC-8259, `60,552 B`): `e1e6da9ec3c325eac65989906d9e1982d76f021e55bbc4337abcd305828aff2a`

---

## Executive Summary of Independently Verified Wave-3 Reference Targets

| Codex ID | Adversarial Target | Provenance | N3-4 Clean-Room Verified Reference | Wave-2D Defect Exposed |
|---|---|---|---|---|
| `#2` | Full complex-index Mie $Q_{\rm abs}(x_M=0.01,\,16.7\,\mathrm{g})$ | `[MODEL]` | **`4.3290675619e-6`** (`rel_diff = 2.47e-10` vs `4.329067563e-6`) | `N3-2` `+i*zeta*xi_l'` sign bug gives `4.3303171304e-6` (`+2.89e-4` error) |
| `#3` | Mie transition extended to $x_M=400$ & FS22 band-sum conservation | `[MODEL]` | `x_M=400` Fresnel jump `-0.40%` (vs `-2.88%` at `x_M=40`); max band-sum err **`4.89e-12`** (`10/10 < 1e-8`) | `N3-2` switched early at `x_M=40` with unverified band conservation |
| `#4` | Self-consistent `FS22` vs `FZ08` Leo T `200 g` EUV ratio (`f_ion=0.03`, Cl.I) | `[MODEL]` | **`1.1583e-3`** (**`863.36x` suppression** on `13.6-100 eV`; `1.1321e-3` / `883.33x` on `13.6-200 eV`) | `N3-2` headlined fixed-$\dot{E}_{\rm ann}$ `1.868x` (`1.87x`) artificial boost |
| `#21` | Exact Sommer nonthermal `0.2-2.3 keV` fraction ($E_0 = 30\,\mathrm{keV}$) | `[MODEL]` | $P(4/3,2.3/30)-P(4/3,0.2/30) =$ **`0.0251378217`** (`quad` diff `1.83e-13`) | `N3-2` `exp(-0.2/30)-exp(-2.3/30) = 0.067157` inflates bounds by **`2.67155x`** |
| `#7` | Fixed-nuisance Leo T frequentist coverage (`N_MC = 600`) | `[SYNTHETIC]` | `N3-2` estimator crashes to **`57.50%`** (`f_ion=0.003`) & **`82.17%`** (`0.004`); worst-case `f_ion=0.003` fix gives **`94.50%-100%`** | `N3-2` prior-averaged Bayesian SBC (`94.83%`) mislabeled as frequentist; also omitted `F_ANTI=0.6` (`1.667x`) |
| `#24` | Mass-matched `1.05 M_sun` GR TOV + Salpeter (`DOP853`) | `[MODEL]` | **`rho_c = 4.855190e+7 g/cm^3`**, **`Sigma_c = 8.312906e+15 g/cm^2`** (`M_min^NoGo = 3.3156e7 g`) | `N3-2` used Newtonian `3.87e7 g/cm^3`, which is actually **`1.0165 M_sun`** under TOV+Salpeter |
| `#25` | Piecewise-coupling $f_{\rm ann}(\rho)$ No-Go counterexample (`1.05 M_sun`) | `[MODEL]` | At `M = 1e6 g` (`3.0%` of `M_min^NoGo`), `f_crust = 1e-6 -> f_core = 1` violates ceiling by **`3,292x`** and ignites at `rho_th` (`16.0x` threshold) | No-Go Theorem strictly requires explicit hypothesis: $f_{\rm ann}(\rho)$ constant or non-increasing with $\rho$ |
| `#31` | 40-bin chord convergence on real `GF21` `S1` (`N=4,639`, `10,858.23 Gyr`) | `[REAL+MODEL]` | `4`-bin `1.1322e-5` -> `20`-bin `8.5774e-6` -> **`40`-bin `8.2836e-6 cm^2`** (`80`-bin `8.1441e-6`) | `N3-2` 4-bin split over `[0.95, 1.05)` carries **`1.367x`** (`+36.7%`) discretization bias |
| `#32` | Anti-Macro onset (`90`-step vs `1,800`-step vs adaptive `RK45`) | `[REAL+MODEL]` | `1.5e13 g`: `90`-step `0 km` vs `RK45` `470.3 km`; `S1` `3e13 g`: `90`-step `6.278e9` vs `1,800`-step **`1.123e10`** (`1.788x` shift!) | `N3-2` `90`-step misses `1.5e13 g` completely and underestimates `3e13 g` `N_exp` by `-44.1%` |
| Q-branch | Real `GF21` Q-branch CMD fraction (`1.08 <= MassH <= 1.23`) | `[REAL]` | **`1,076 / 2,455 = 43.8289%`** | Dossier cited stale `45.25%` |
| `Picker+26` | `Picker+ (2026, arXiv:2609.05626v1)` Table I 9 MWDD WDs | `[REAL]` | Exact sum **`39.196 Gyr`**; `GF21 S1` ratio **`277.024x`** | Dossier misquoted `27 Gyr` / `402.16x` |
| `#12,#13,#14` | Real 34 `SPARC x Bouquin` Wu clamped/refit-cap/off-template SFR (`N_MC=600`) | `[REAL+SYNTH]` | Clamping inflates `theta=0` cov to `100%`; `9` capped dwarfs create `0.418x` $c^*$ cliff -> refit/frozen $\sigma$ jumps **`1.616x` med / `1.830x` mean / `4.786x` max**; Blitz-Rosolowsky hydrostatic SFR crashes frozen cov to **`85.17%`** | `N3-3` froze caps outside LOO, only reported clamped UL, and omitted physical off-template SFR residuals |

---

## Suite 1 (`#2, #3, #4`): Full Complex-Index Mie Reference, Sign-Error Audit & Self-Consistent `FS22` Leo T Suppression `[MODEL]`

### 1.1 Exact Zero-Cancellation Bohren-Huffman Formulation & `D_l(y)` Stability Proof
For a conducting Drude sphere ($\omega_p = 2\,\mathrm{MeV}$, $\gamma = 475\,\mathrm{eV}$, $m = \sqrt{1 - \omega_p^2/(\omega^2 + i\omega\gamma)}$ with $\operatorname{Im}(m) > 0$, $\zeta = 1/m$, $y = m x_M$), the exact Wronskian absorption terms free of catastrophic subtractive cancellation are:
$$\operatorname{Re}(a_l) - |a_l|^2 = \frac{-\operatorname{Im}(\zeta D_l(y))}{|\xi_l'(x_M) - \zeta D_l(y)\xi_l(x_M)|^2}, \qquad \operatorname{Re}(b_l) - |b_l|^2 = \frac{+\operatorname{Im}(\zeta D_l^*(y))}{|D_l(y)\xi_l(x_M) - \zeta \xi_l'(x_M)|^2},$$
where $D_l(y) = \psi_l'(y)/\psi_l(y)$ and $\xi_l(x) = x(j_l(x) + i y_l(x))$. In the high-index Leontovich limit $D_l(y) \to -i$, the denominators reduce to $\xi_l' + i\zeta\xi_l$ and $-i(\xi_l - i\zeta\xi_l')$, proving directly that `N3-2` Wave-2D's `xi_l + i*zeta*xi_l'` had the **wrong sign** in $b_l$.

Computing $D_l(y)$ requires guarding against upward-recurrence instability ($\prod_{l=1}^{l_{\max}} |1/(-i + l/y)|^2 \approx \exp(l_{\max}^2 \operatorname{Im}(y)/|y|^2)$): using upward Hankel-2 recurrence from $D_0 = -i$ strictly when $\operatorname{Im}(y) > 25$ AND $l_{\max}^2 \operatorname{Im}(y) < 2|y|^2$, and exact downward recurrence from $n_{\max} = \max(l_{\max}, \lceil |y|\rceil) + 60$ otherwise, achieves verified relative error `0.0` at $y=500+500i$ (`lmax=60`), `0.0` at $y=2000+2000i$ (`lmax=440`), and `4.12e-15` at $y=50000+50000i$ (`lmax=440`).

| $x_M$ (`16.7 g`, $R=2.250021\times 10^{-5}\,\mathrm{cm}$) | $\omega$ [eV] | Exact Complex Mie $Q_{\rm abs}$ | Corrected Impedance Mie | `N3-2` Wrong-Sign $b_l$ | Rel. Error (`N3-2` Bug) | Hemispherical Fresnel Jump |
|---:|---:|---:|---:|---:|---:|---:|
| `0.01` | `0.00877` | **`4.3290675619e-6`** | `4.3290676070e-6` | `4.3303171304e-6` | `+2.886e-4` | `-11.10%` |
| `0.10` | `0.08770` | `1.3717752426e-5` | `1.3717752440e-5` | `1.3718983375e-5` | `+8.973e-5` | `-11.29%` |
| `1.00` | `0.87700` | `7.2972986620e-5` | `7.2972986619e-5` | `7.2973912522e-5` | `+1.269e-5` | `-47.31%` |
| `10.0` | `8.77001` | `1.3430123301e-4` | `1.3430123298e-4` | `1.3430380530e-4` | `+1.915e-5` | `-10.24%` |
| `40.0` | `35.0800` | `2.4141766991e-4` | `2.4141766967e-4` | `2.4142585542e-4` | `+3.391e-5` | **`-2.88%`** |
| `100.0` | `87.7001` | `3.5516816746e-4` | `3.5516816643e-4` | `3.5518589725e-4` | `+4.992e-5` | `-1.23%` |
| `400.0` | `350.800` | `5.4827095689e-4` | `5.4827094447e-4` | `5.4831331237e-4` | `+7.725e-5` | **`-0.40%`** |

### 1.2 Band-Sum Energy Conservation (`10/10` Strictly `< 1e-8`, Max Error `4.89e-12`)
Using composite 48-node Gauss-Legendre integration split across both thermal scales and Mie ripple panels ($x_M \in \{0.3, 1, 2.5, 6, 12, 22, 38, 65, 110, 180, 280, 400\}$, resolving the $\Delta x_M \approx \pi$ diffraction oscillations), the summed band flux across `[4.428, 7.005, 8.856, 13.6, 100, 200, 2300] eV` reproduces total `F_tot_FS22` across $T \in \{0.2, 1, 5, 10, 50\}\,\mathrm{eV}$ to **`<= 4.89e-12`** (`16.7 g`: `8.88e-16` to `4.89e-12`; `200 g`: `2.22e-16` to `7.76e-14`).

### 1.3 Counterexample `#4`: Self-Consistent `FS22` vs `FZ08` Leo T EUV Luminosity Collapse (`863x` Suppression!)
- **Assumptions satisfied:** Leo T WNM (`M = 200 g`, $n_H = 0.07\,\mathrm{cm}^{-3}$, $v_{\rm rel} = 15\,\mathrm{km/s}$, $f_{\rm ion} = 0.03$, $T_{\rm gas} = 6000\,\mathrm{K}$, $\kappa = 0.9$, Closure I `GLZ19`).
- **Conclusion refuted:** `N3-2` Wave-2D held $\dot{E}_{\rm ann}$ artificially fixed at the `FZ08` flux ($9.795\times 10^{11}\,\mathrm{erg\,cm^{-2}\,s^{-1}}$), obtaining $T = 8.140\,\mathrm{eV}$ and $f_{\rm EUV}(13.6\text{--}100\,\mathrm{eV}) = 0.9236$ — a misleading **`1.868x`** (`1.87x`) apparent enhancement over `FZ08` ($f_{\rm EUV} = 0.4945$).
- **Self-consistent reality:** Because `FS22` radiates ~50x more efficiently than `FZ08` at $1\text{--}20\,\mathrm{eV}$, self-consistent energy balance cools the AQN from $T_{\rm eq} = 22.349\,\mathrm{eV}$ (`FZ08`) down to **$T_{\rm eq} = 2.225\,\mathrm{eV}$** (`FS22`). Since Closure I capture scales as $(R_{\rm eff}/R)^2 \propto Q^2 \propto T^{5/2}$, cooling collapses $R_{\rm eff}/R$ from `597,261` to `33,400`, collapsing $L_{\rm bol}$ by **`319.8x`** (`32,617` $\to$ `102.0 erg/s`) AND suppressing $f_{\rm EUV}$ by `2.70x` (`0.4945` $\to$ `0.1831`):
  $$\frac{L_{\rm EUV}^{\rm FS22,self}(13.6\text{--}100\,\mathrm{eV})}{L_{\rm EUV}^{\rm FZ08}(13.6\text{--}100\,\mathrm{eV})} = \frac{18.681}{16,128.8} = \mathbf{1.1583 \times 10^{-3}} \quad (\mathbf{863.36\times\text{ suppression!}})$$
  (On `13.6-200 eV`: `1.1321e-3`, **`883.33x` suppression**.) Under Closures II and III (`FS22`), $T_{\rm eq}$ drops to `0.0573 eV` and `0.0450 eV`, yielding $f_{\rm EUV} \sim 10^{-97}$ and $10^{-124}$.
- **What remains alive & survival condition:** Any Wave-3 Leo T `FS22` bound MUST be solved self-consistently (yielding ~860x weaker thermal EUV heating than `FZ08` under Closure I, so the Leo T constraint relaxes dramatically toward the nonthermal/X-ray floor unless Closure I + `FZ08` is explicitly treated as a conditional emissivity branch).

---

## Suite 2 (`#21`): Exact Sommer Nonthermal Incomplete Gamma Audit `[MODEL]`

For the normalized nonthermal Sommer-like spectrum $dP/dE = \frac{E^{1/3} e^{-E/E_0}}{\Gamma(4/3) E_0^{4/3}}$, the exact band energy fraction in $[E_1, E_2]$ is $P(4/3, E_2/E_0) - P(4/3, E_1/E_0)$ (`scipy.special.gammainc`), NOT $e^{-E_1/E_0} - e^{-E_2/E_0}$ (`P(1, E_2/E_0) - P(1, E_1/E_0)`):
- **Canonical `0.2-2.3 keV`, $E_0 = 30\,\mathrm{keV}$:**
  - Exact incomplete gamma: **`0.0251378217`** (independent `quad` cross-check `0.0251378217`, `rel_diff = 1.83e-13`; matches Codex `0.02513782` to `1.66e-9`).
  - `N3-2` erroneous exponential proxy: `0.0671569713`.
  - **Exact inflation ratio:** **`2.671551x`** (every Wave-2D eROSITA `0.2-2.3 keV` nonthermal bound is artificially `2.67155x` too tight and MUST relax by `2.67155x`!).
- **Sensitivity across $E_0$ (`0.2-2.3 keV` / `0.5-2.0 keV`):** `E_0 = 15 keV`: `0.060566` (`2.128x`) / `0.044207` (`2.082x`); `20 keV`: `0.042205` (`2.338x`) / `0.030780` (`2.290x`); `30 keV`: `0.025138` (`2.672x`) / `0.018317` (`2.619x`); `50 keV`: `0.012953` (`3.163x`) / `0.009431` (`3.102x`).

---

## Suite 3 (`#7`): Fixed-Nuisance Leo T Frequentist Coverage Trap `[MODEL + SYNTHETIC]`

- **Assumptions satisfied:** Exact clean-room Leo T WNM Dalgarno-McCray cooling + Closure I `FZ08` 2D grid (`200 g`, $n_H = 0.07\,\mathrm{cm}^{-3}$, $T_{\rm gas} = 6000\,\mathrm{K}$), `N_MC = 600`, `K_inner = 250`.
- **Conclusion refuted:** `N3-2` Wave-2D claimed "frequentist 95% coverage" after drawing hidden `f_ion_true ~ LogUniform(3e-3, 3e-2)` in the outer loop AND the exact same prior in the inner loop — which is Bayesian Simulation-Based Calibration (`569/600 = 94.83%`, `[92.75%, 96.46%]`), NOT frequentist coverage at fixed nuisance parameter! Furthermore, `N3-2`'s `_actual_leot_ln_fmax` omitted `F_ANTI = 0.6` (understating total `f_DM` by `1.667x`).

| Fixed $f_{\rm ion}^{\rm true}$ | $f_{\max}^{\rm true}$ (nominal, no `F_ANTI`) | `N3-2` Prior-Avg Estimator Coverage (`N_MC=600`) | Freq. Worst-Case $f_{\rm ion}=0.003$ Coverage | Freq. Worst-Case $f_{\rm ion}=0.003,\,\eta=0.15$ Coverage |
|---:|---:|---:|---:|---:|
| **`0.003`** | `7.399e-5` | **`57.50%`** (`345/600`, `[53.4%, 61.5%]`) — **FAIL** | **`94.50%`** (`567/600`, `[92.4%, 96.2%]`) | **`96.33%`** (`578/600`, `[94.5%, 97.7%]`) |
| **`0.004`** | `3.452e-5` | **`82.17%`** (`493/600`, `[78.9%, 85.1%]`) — **FAIL** | `99.17%` (`595/600`) | `99.33%` (`596/600`) |
| `0.007` | `8.077e-6` | `98.33%` (`590/600`) | `100.0%` (`600/600`) | `100.0%` (`600/600`) |
| `0.010` | `3.347e-6` | `100.0%` (`600/600`) | `100.0%` (`600/600`) | `100.0%` (`600/600`) |
| `0.020` | `6.924e-7` | `100.0%` (`600/600`) | `100.0%` (`600/600`) | `100.0%` (`600/600`) |
| `0.030` | `3.006e-7` | `100.0%` (`600/600`) | `100.0%` (`600/600`) | `100.0%` (`600/600`) |

- **Observed `200 g` Leo T 95% Upper Limit Impact:** `N3-2` prior-averaged without `F_ANTI`: `9.158e-5` -> with `F_ANTI = 0.6`: `1.526e-4` -> **true frequentist worst-case $f_{\rm ion} = 0.003$ with `F_ANTI = 0.6`: `6.531e-4`** (`7.305e-4` with $\eta = 0.15$) — a **`7.13x-7.98x` relaxation** required to achieve valid frequentist coverage across all fixed $f_{\rm ion} \in [0.003, 0.030]$!

---

## Suite 4 (`#24, #25, #31, #32`, Q-Branch CMD, `Picker+ 2026`): White-Dwarf Structure, No-Go Counterexample & Chord Convergence `[REAL + MODEL]`

### 4.1 Mass-Matched GR TOV + Salpeter (`#24`) `[MODEL]`
Clean-room `DOP853` enthalpy GR TOV + Salpeter root-finding to exact $M = 1.0500000000\,M_\odot$ gives:
- **`rho_c = 4.855190e+07 g/cm^3`** (`rel_diff = 3.64e-8` vs Codex `4.85519e7`)
- **`Sigma_c = 8.312906e+15 g/cm^2`** (`rel_diff = 4.36e-7` vs Codex `8.31291e15`)
- `R = 4,993.69 km`, `dEdx_crit_CO_PDE = 6.0567e20 erg/cm`, constant-$f_{\rm ann}$ `M_min_NoGo = 3.3156e7 g`.
- By contrast, `N3-2`'s Newtonian `rho_c = 3.87e7 g/cm^3` corresponds to **`M = 1.0165 M_sun`** under TOV+Salpeter (`-0.0335 M_sun` mismatch!).

### 4.2 Explicit Piecewise-Coupling Survival Counterexample (`#25`) `[MODEL]`
- **Construction:** On exact `1.05 M_sun` TOV+Salpeter ($\rho_{\rm th} = 0.5\rho_c = 2.428\times 10^7\,\mathrm{g/cm^3}$, $r_{\rm th} = 1,586.2\,\mathrm{km}$, $\Sigma_{\rm crust} = 2.143\times 10^{15}\,\mathrm{g/cm^2}$), set $f_{\rm ann}(\rho) = f_{\rm crust} \ll 1$ for $\rho < \rho_{\rm th}$ and $f_{\rm core} = 1.0$ for $\rho \ge \rho_{\rm th}$, testing masses $M \in \{10^4, 10^6, 10^7\}\,\mathrm{g}$ — **ALL strictly below the constant-$f_{\rm ann}$ No-Go floor $M_{\min}^{\rm NoGo} = 3.316\times 10^7\,\mathrm{g}$** (while above the unablated core ignition floor `344.6 g`):

| $M_{\rm test}$ [g] | $M/M_{\min}^{\rm NoGo}$ | $f_{\rm crust}$ | $R_{\rm entry}/R_0$ | Max $(dE/dx)_{\rm dep}$ [erg/cm] | Ratio vs Const-$f_{\rm ann}$ Ceiling | Ratio vs $(dE/dx)_{\rm crit}(\rho_{\rm th})$ | Ignites `1.05 M_sun` (Full Drag)? |
|---:|---:|---:|---:|---:|---:|---:|:---:|
| `1e4` | `0.00030` | `1.0` | `0.000` | `0` | `0x` | `0x` | No |
| **`1e4`** | **`0.00030`** | **`1e-6`** | **`0.992`** | **`2.756e21`** | **`15,088x` VIOLATION** | `0.735x` (`4.55x` center) | No (drag stalls to `0.47 km/s`) |
| **`1e6`** | **`0.0302`** | **`1e-6`** | **`0.998`** | **`6.014e22`** | **`3,292x` VIOLATION** | **`16.05x`** | **YES** (even under full drag!) |
| **`1e7`** | **`0.3016`** | **`1e-3`** | **`0.193`** | **`1.042e22`** | **`57.07x` VIOLATION** | **`2.78x`** | **YES** (even under full drag!) |
| **`1e7`** | **`0.3016`** | **`1e-6`** | **`0.999`** | **`2.797e23`** | **`1,531x` VIOLATION** | **`74.62x`** | **YES** (even under full drag!) |

- **Conclusion refuted & survival condition:** The unconstrained Mass-Conservation Survival No-Go bound $(dE/dx)_{\rm dep} \le 6 f_{\rm dep} M c^2 \rho_c/\Sigma_c$ is **FALSE** if $f_{\rm ann}(\rho)$ can be crust-suppressed and turn on at high $\rho$. **What remains alive:** The theorem is mathematically airtight once the explicit hypothesis **"$f_{\rm ann}(\rho)$ is constant or non-increasing with $\rho$"** is stated (which standard QCD/nuclear-density AQN physics satisfies since nuclear annihilation cross-sections do not vanish in degenerate C/O crusts!). Even in the adversarial piecewise counterexample, canonical $B=10^{25}$ (`16.7 g`) AQNs remain `20.6x` below the unablated core ignition threshold (`344.6 g`) at `1.05 M_sun`.

### 4.3 40-Bin Chord Convergence (`#31`) & `1,800`-Step / Adaptive Anti-Macro Onset (`#32`) `[REAL + MODEL]`
On real `GF21` `S1` (`0.95 <= MassH < 1.05`, `N = 4,639`, `sum_age = 10,858.2314 Gyr`, `mu_95 = 3.2138657866`):
- **Chord Mass-Bin Convergence (`#31`):** `4`-bin `[0.95, 1.05)`: `sigma_X_min(1e18 g) = 1.1322e-5 cm^2` -> `10`-bin: `9.1969e-6` -> `20`-bin: `8.5774e-6` -> **`40`-bin: `8.2836e-6 cm^2`** -> `80`-bin: `8.1441e-6 cm^2`. `N3-2`'s coarse 4-bin split overestimates `sigma_X_min` by **`1.367x` (`+36.7%`)** by missing the steep high-density tail near `1.045-1.050 M_sun`.
- **Anti-Macro Onset Integration (`#32`):**
  - Single `1.05 M_sun` WD `r_ig` (`90`-step vs `1,800`-step vs adaptive `RK45`):
    * `1.5e13 g`: `0.00 km` (`-100%` MISS!) vs `439.39 km` (`-6.6%`) vs `470.29 km` (`RK45`)
    * `2.0e13 g`: `1,034.71 km` (`-31.2%`) vs `1,494.50 km` (`-0.65%`) vs `1,504.29 km` (`RK45`)
    * `3.0e13 g`: `1,859.60 km` (`-12.5%`) vs `2,121.15 km` (`-0.25%`) vs `2,126.45 km` (`RK45`)
    * `5.0e13 g`: `2,468.25 km` (`-3.27%`) vs `2,550.01 km` (`-0.07%`) vs `2,551.71 km` (`RK45`)
  - Real `40`-bin `GF21` `S1` at `3e13 g`: `90`-step `N_exp = 6.2779e9` (`f_DM_95 = 5.119e-10`) vs `600`-step `1.0937e10` vs **`1,800`-step `1.1227e10`** (`f_DM_95 = 2.863e-10`) vs `3,600`-step `1.1322e10`. **`N3-2`'s `90`-step integration underestimates `N_exp(3e13 g)` by `-44.1%` (`1.788x` shift)!**

### 4.4 Real Catalog Audits (Q-Branch CMD & `Picker+ 2026` Table I) `[REAL]`
- **Real `GF21` Q-branch CMD (`1.08 <= MassH <= 1.23`, `12.8 <= GMAG <= 13.7`, `-0.2 <= BP-RP <= 0.5`):** Exact count **`1,076 / 2,455 = 43.8289%`** (refuting Dossier's inconsistent `45.25%`).
- **Exact `Picker+ (2026, arXiv:2609.05626v1)` Table I (9 MWDD WDs verified directly from arXiv HTML):** `7.720 + 6.651 + 4.200 + 3.860 + 3.507 + 3.396 + 3.390 + 3.360 + 3.112 =` **`39.196 Gyr`**. Exact `GF21 S1` exposure ratio = `10,858.2314 / 39.196 =` **`277.024x`** (refuting Dossier's misquoted `27 Gyr` / `402.16x`).

---

## Suite 5 (`#12, #13, #14`): Real 34 `SPARC x Bouquin+ 2018` Dwarfs — Clamped UL, Inside-LOO Refit-Cap Cliff, & Off-Template SFR Stress Test `[REAL + SYNTHETIC]`

### 5.1 Discovery of the `alpha_max = 0.10` 9-Galaxy Cliff Singularity (`#13`) `[REAL + SYNTHETIC]`
On the real `34` `SPARC x Bouquin+ 2018` gas-rich dwarfs (`Closure I, FZ08 unsuppressed, B=1e25, f_ion=0.05`):
- **Exact real-data cap structure:** Exactly **`9` galaxies** saturate `alpha_max = 0.10` (`9 x 0.10 = 0.90` of total weight!), galaxy #10 has `alpha = 0.05816`, and the remaining `24` galaxies share `0.04184`.
- **Analytic cliff mechanism:** The cap threshold satisfies $c^* = \frac{\alpha_{\max}}{1 - K_{\rm cap}\alpha_{\max}} S_{\rm uncap}$. Because $1 - 9(0.10) = 0.10$ sits right at the saturation pole, dropping ANY one of the 9 capped galaxies inside a leave-one-out fold shifts $1 - 8(0.10) = 0.20$, **collapsing $c^*$ by `0.4184x` (`207,023 -> 86,613`)** and abruptly doubling the relative weight of all 25 low-Fisher-weight noisy galaxies!
- **Impact:** On the real 34 dwarfs, refitting caps inside every LOO fold shifts $\sigma_{\rm Wu}$ by `-8.45%` (`0.002792 -> 0.002556`, `f_DM_95` `0.006559 -> 0.006159`). Across `N_MC = 600` stochastic realizations, however, the cliff amplifies `sigma_wu_refit / sigma_wu_frozen` to **`1.616x` median / `1.830x` mean / `4.786x` max**, proving `N3-3`'s Wave-2D frozen-cap LOO hides severe weight-cap non-smoothness!

### 5.2 Clamped vs Unclamped Wu LOO Coverage (`#12`, `N_MC = 600`) `[SYNTHETIC]`
| $\theta_{\rm true} / \sigma_{\rm frz}$ | Clamped Frozen (`N3-3` W2D) | Unclamped Frozen | Clamped Refit | Unclamped Refit (`t33`) | Unclamped Refit (`t_Geff`) |
|---:|---:|---:|---:|---:|---:|
| **`0.0`** | **`100.0%`** (`600/600`) — *clamping artifact* | `96.17%` (`577/600`) | **`100.0%`** (`600/600`) | `98.83%` (`593/600`) | `99.17%` (`595/600`) |
| `0.5` | `96.17%` (`577/600`) | `96.17%` (`577/600`) | `98.83%` (`593/600`) | `98.83%` (`593/600`) | `99.17%` (`595/600`) |
| `1.0` | `96.17%` (`577/600`) | `96.17%` (`577/600`) | `98.83%` (`593/600`) | `98.83%` (`593/600`) | `99.17%` (`595/600`) |
| `1.5` | `96.17%` (`577/600`) | `96.17%` (`577/600`) | `98.83%` (`593/600`) | `98.83%` (`593/600`) | `99.17%` (`595/600`) |
| `3.0` | `96.17%` (`577/600`) | `96.17%` (`577/600`) | `98.83%` (`593/600`) | `98.83%` (`593/600`) | `99.17%` (`595/600`) |

### 5.3 Astrophysical Off-Template SFR Injection Outside `span(B5)` (`#14`, `N_MC = 600`) `[REAL + SYNTHETIC]`
Testing three realistic astrophysical FUV profiles strictly outside `span(B5)`:
1. **`BlitzRosolowsky_hydrostatic`** ($I_{\rm FUV} \propto \Sigma_{\rm HI}\sqrt{\rho_{\rm DM}}$, hydrostatic midplane-pressure SFR coupling gas to DM potential!);
2. **`Dust_atten_grad`** ($I_{\rm FUV}(r) e^{-r/R_d}$, radial metallicity/dust FUV extinction gradient);
3. **`Nonlinear_HI_flare`** ($\Sigma_{\rm HI}^2 / [0.25(1 + 0.8(r/R_g)^2)]$, nonlinear outer-disk scale-height flare).

| Off-Template Mode | Amplitude (`frac` of obs. FUV) | Capped Bias / $\sigma$ | Unclamped Frozen Cov (`1 sigma`) | Unclamped Refit Cov (`1 sigma`) | False Positive $z \ge 2$ Frozen (`theta=0`) |
|---|---:|---:|---:|---:|---:|
| **`BlitzRosolowsky_hydrostatic`** | `0.10` | `0.044` | `93.83%` (`563/600`) | `98.50%` (`591/600`) | `1.17%` (`7/600`) |
| **`BlitzRosolowsky_hydrostatic`** | **`0.30`** | `0.132` | **`90.17%`** (`541/600`, `[87.5%, 92.4%]`) — **FAIL** | `97.00%` (`582/600`) | `4.00%` (`24/600`) |
| **`BlitzRosolowsky_hydrostatic`** | **`0.60`** | `0.263` | **`85.17%`** (`511/600`, `[82.1%, 87.9%]`) — **FAIL** | `94.17%` (`565/600`) | **`4.50%`** (`27/600`) |
| `Dust_atten_grad` | `0.30` | `0.205` | `93.17%` (`559/600`) | `99.67%` (`598/600`) | `1.50%` (`9/600`) |
| `Dust_atten_grad` | `0.60` | `0.409` | `93.00%` (`558/600`) | `100.0%` (`600/600`) | `1.67%` (`10/600`) |
| `Nonlinear_HI_flare` | `0.30` | `0.292` | `98.17%` (`589/600`) | `99.83%` (`599/600`) | `0.50%` (`3/600`) |

- **Conclusion refuted & survival condition:** `N3-3`'s `B5` basis does NOT insulate against physical off-template SFR mechanisms coupled to the halo potential (`Blitz & Rosolowsky 2006` hydrostatic pressure drives frozen-cap coverage down to **`85.17%`** and nearly doubles `z >= 2` false positives to `4.5%`). Wave-3 `N3-3` MUST (i) replace or audit the hard `alpha_max = 0.10` 9-galaxy cliff with inside-LOO refitting (or smooth Huber/soft-cap weighting), (ii) report both unclamped and clamped UL coverage across $\theta_{\rm true} \ge 0$, and (iii) quantify an explicit off-template hydrostatic/dust systematic floor outside `span(B5)`.

---

## Pre-Armed Binary Wave-3 Pass/Fail Audit Gates (`N3-W3-RT-1 .. N3-W3-RT-10`)

Every single gate below will be tested programmatically against `seat-2/wave3_aqn_*` and `seat-3/wave3_sparc_galex_*` immediately upon delivery:

1. **`N3-W3-RT-1` (`N3-2`, `#2`):** Full complex-index Mie $Q_{\rm abs}(x_M=0.01,\,16.7\,\mathrm{g})$ matches **`4.329067562e-6`** within `< 1e-7` relative error (zero `+i*zeta*xi_l'` sign bug).
2. **`N3-W3-RT-2` (`N3-2`, `#3`):** Mie transition extended to $x_M \ge 400$ with `FS22` band-sum conservation **`< 1e-8`** across all $T \in \{0.2, 1, 5, 10, 50\}\,\mathrm{eV}$.
3. **`N3-W3-RT-3` (`N3-2`, `#4`):** Self-consistent Closure-I `FS22` vs `FZ08` Leo T EUV luminosity ratio reported honestly as **`~1.16e-3`** (**`~863x` suppression** on `13.6-100 eV`; `1.132e-3` / `883x` on `13.6-200 eV`), NOT fixed-$\dot{E}_{\rm ann}$ `1.87x`.
4. **`N3-W3-RT-4` (`N3-2`, `#21`):** Sommer nonthermal `0.2-2.3 keV` fraction equals exact $P(4/3, 2.3/30) - P(4/3, 0.2/30) =$ **`0.02513782`** (relaxing all Wave-2D eROSITA nonthermal bounds by exact **`2.67155x`**).
5. **`N3-W3-RT-5` (`N3-2`, `#7`):** Leo T coverage evaluated at **FIXED** nuisance $f_{\rm ion}^{\rm true} \in \{0.003, 0.004, 0.01, 0.03\}$ (NEVER prior-averaged SBC mislabeled as frequentist); worst-case/profile frequentist estimator achieves `>= 92%` at ALL fixed $f_{\rm ion}$ AND includes `F_ANTI = 0.6`.
6. **`N3-W3-RT-6` (`N3-2`, `#24`):** `1.05 M_sun` No-Go benchmark uses mass-matched GR TOV+Salpeter **`rho_c = 4.85519e7 g/cm^3`**, **`Sigma_c = 8.31291e15 g/cm^2`** (NOT Newtonian `3.87e7 g/cm^3`).
7. **`N3-W3-RT-7` (`N3-2`, `#25`):** Mass-Conservation Survival No-Go Theorem explicitly states the hypothesis **"$f_{\rm ann}(\rho)$ constant or non-increasing with $\rho$"**, acknowledging the piecewise crust-suppressed counterexample.
8. **`N3-W3-RT-8` (`N3-2`, `#31, #32`):** Real `GF21` `S1` chord bound uses `>= 40` mass bins across `[0.95, 1.05) M_sun` (`sigma_X_min ~ 8.27-8.28e-6 cm^2`) AND anti-Macro onset uses `>= 1,800` steps or adaptive ODE (eliminating `-44.1%` error at `3e13 g` and `100%` miss at `1.5e13 g`).
9. **`N3-W3-RT-9` (`N3-2`, Q-branch & `Picker+ 2026`):** Exact `GF21` Q-branch CMD fraction **`1,076/2,455 = 43.8289%`** and exact `Picker+ 2026` Table I sum **`39.196 Gyr`** (`277.02x`, NOT `27 Gyr` / `402.16x`).
10. **`N3-W3-RT-10` (`N3-3`, `#12, #13, #14`):** Wu LOO reports BOTH unclamped and clamped UL coverage across $\theta_{\rm true} \in \{0, 0.5, 1, 1.5, 3\}\,\sigma$, refits leverage caps INSIDE every LOO fold (addressing the 9-galaxy `0.418x` $c^*$ cliff), and reports explicit off-template astrophysical SFR sensitivity (`Blitz-Rosolowsky`, dust gradient, nonlinear HI flare) outside `span(B5)`.
