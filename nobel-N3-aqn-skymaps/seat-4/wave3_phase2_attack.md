# Seat N3-4 (Red Team Adversary): Wave-3 Phase-2 Adversarial Confrontation Audit (`N3-W3-RT-1..10` & `N3-W3-KILL-1..7`)

- **Seat / Role:** Seat N3-4 — Red Team Adversary (Counterexample & Failure-Mode Hunter)
- **Targets Audited:**
  - Seat N3-2 (`seat-2/wave3_aqn_rebuild.py`, `wave3_aqn_results.json`, `wave3_aqn_report.md`)
  - Seat N3-3 (`seat-3/wave3_sparc_galex_rebuild.py`, `wave3_sparc_galex_results.json`, `wave3_sparc_galex_report.md`)
- **Isolation & Hardware:** Strictly additive inside `seat-4/` (all 9 prior Wave-1, Wave-2, and Wave-3 Pre-Arm files preserved byte-identical); `seat-6/` strictly unread; CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR_NUM_THREADS=2`), RAM `< 500 MB`, ZERO GPU; deterministic RNG seed `2026123142`; runtime `71.98 s`.
- **Seat N3-4 Phase-2 Artifact Receipts (64-Hex SHA-256):**
  - `seat-4/wave3_phase2_attack.py` (`58,997 B`): `a3be30aa3d7b6e44e772c0144b6867cc1167a2c2cbea4081555a1657d38a2b79`
  - `seat-4/wave3_phase2_attack.json` (`45,465 B`, strict RFC-8259): `9ffe280df988970930ea8fef047f2c17b0b27865c5a2f9dd80c69a6dbdef7c8f`

---

## 0. Pinned Authoritative Target SHA-256 Receipts & Hygiene Verification

All 3 `seat-2/wave3_aqn_*` files match the Orchestrator's authoritative pinned checksums bit-for-bit (`3/3 MATCH = True`), all JSON outputs parse under strict RFC-8259 (`allow_nan=False`), and both reports contain `0` banned hype words:

| Target File | Size [B] | Verified On-Disk 64-Hex SHA-256 | Pinned Match / Status |
|---|---:|---|:---:|
| `seat-2/wave3_aqn_rebuild.py` | `144,273` | `e7e7ca188b09ae9067a09625caa540505c97c1b54e3e9c3fdf83e653ae166e3d` | **EXACT PIN MATCH** |
| `seat-2/wave3_aqn_results.json` | `59,197` | `9b6670cb1d8cd21f8af8ef55e047720de2dbe317d894c51a0a0d34a4e0799ca0` | **EXACT PIN MATCH** (RFC-8259) |
| `seat-2/wave3_aqn_report.md` | `18,816` | `dd52eca0bbd70e5f40291c8f51fe4e8ab788331034c548bd83d155d53460006c` | **EXACT PIN MATCH** (0 hype) |
| `seat-3/wave3_sparc_galex_rebuild.py` | `90,751` | `1374d17aebce86a06801f4f6ea9061446188aa0aee0f1ee05119645671c12c80` | **VERIFIED** |
| `seat-3/wave3_sparc_galex_results.json` | `78,165` | `6813e158ba9f48ef051f33a0b7500efce13abd2089f7d82c816d7c5e572685cc` | **VERIFIED** (RFC-8259) |
| `seat-3/wave3_sparc_galex_report.md` | `19,019` | `53242eb445f58bfcd5f105f061f5942bbf32acd56b5e367f4012138b24915f75` | **VERIFIED** (0 hype) |

---

## 1. Part A — Programmatic Verdict on All 10 Pre-Armed Binary Gates (`N3-W3-RT-1 .. N3-W3-RT-10`)

Scorecard: **`7 PASS`**, **`1 PASS_WITH_CAVEAT`** (`N3-W3-RT-5`), **`2 PARTIAL_BUG / PARTIAL_FAIL`** (`N3-W3-RT-7`, `N3-W3-RT-10`).

| Gate | Target | Verdict | Key Quantitative Comparison (`Target` vs `N3-4 Clean-Room`) |
|---|---|---:|---|
| **`N3-W3-RT-1`** | `N3-2 (#2)` | **`PASS`** | Full complex Mie $Q_{\rm abs}(0.01,\,16.7\,\mathrm{g})$: `4.3290675626e-6` vs `4.3290675619e-6` (`rel_diff = 1.56e-10`); fixed `-i*zeta*xi_l'` matches to `1.04e-8`. |
| **`N3-W3-RT-2`** | `N3-2 (#3)` | **`PASS`** | `x_M_switch = 400.0`; `max_econs_rel_err_FS22 = 2.25e-13` (`< 1e-8`). *(Note: `N3-3` still uses impedance Mie switching at `x_M = 250` with no band-sum audit.)* |
| **`N3-W3-RT-3`** | `N3-2 (#4)` | **`PASS`** | Self-consistent `FS22/FZ08` Leo T EUV ratio: `1.158262891e-3` vs `1.158262889e-3` (`rel_diff = 1.26e-9`, `863x` suppression honestly reported). |
| **`N3-W3-RT-4`** | `N3-2 (#21)` | **`PASS`** | Sommer nonthermal `0.2-2.3 keV` fraction: `0.0251378216602412` vs `0.0251378216602412` (`rel_diff = 0.0`); proxy eROSITA limits withdrawn. |
| **`N3-W3-RT-5`** | `N3-2 (#7)` | **`PASS_WITH_CAVEAT`** | `9.0449e-5` withdrawn; prior-avg undercoverage reproduced (`48.67%` at `f_ion=0.003`); `F_ANTI=0.6` included; conditional fixed-`f_ion=0.003` noise cov `96.0%`. **Caveat:** holds `eta_heat` fixed (zero optical-depth/SvS85 nuisance) & `FS22`/`Blaña+24` collapse Leo T (`KILL-4`). |
| **`N3-W3-RT-6`** | `N3-2 (#24)` | **`PASS`** | Exact `1.05 M_sun` Salpeter TOV: `rho_c = 4.85518978e7` vs `4.85518982e7` (`rel_diff = 8.55e-9`), `Sigma_c = 8.31290633e15` vs `8.31290638e15` (`5.62e-9`). |
| **`N3-W3-RT-7`** | `N3-2 (#25)` | **`PARTIAL_BUG`** | Theorem properly conditioned on `H1-H5` (non-increasing $f_{\rm ann}$), **BUT** `codex25_piecewise_coupling_counterexample` code accidentally retained **stale Newtonian `rho_c = 3.87e7 g/cm^3`** (`1.0165 M_sun`, `0.0` rel err match!) instead of `4.85519e7` (`KILL-2`). |
| **`N3-W3-RT-8`** | `N3-2 (#31,#32)` | **`PASS`** | 40-bin `S1` chord `sigma_X_min = 8.2770e-6` vs `8.2836e-6 cm^2` (`rel_diff = 0.08%`); adaptive `solve_ivp` `3e13 g` `N_exp = 1.1301e10` vs `1,800`-step `1.1227e10` (`0.66%`; `0.19%` vs `3,600`-step). |
| **`N3-W3-RT-9`** | `N3-2 (Catalogs)` | **`PASS`** | Exact `GF21` Q-branch `1,076/2,455 = 43.8289%` and exact `Picker+ 2026` Table I `39.196 Gyr` verified; `402.16x` claim withdrawn. |
| **`N3-W3-RT-10`** | `N3-3 (#12-#14)` | **`PARTIAL_FAIL`** | Separated null FPR from interior `U_pub` coverage & implemented inside-LOO refit, **BUT** (1) left the singular 9-galaxy `alpha_max=0.10` cliff unfixed (`0.00%` FPR, `99.5%-100%` cov, failing `4/6` CP-95 checks; `KILL-6`), (2) omitted negative off-template SFR UL-coverage testing at `theta=U_pub` (`KILL-7`), and (3) omitted headline `FS22 (200 g)` from all Part-3 systematics & over-integrated `442 A / 268 A` (`KILL-5`). |

---

## 2. Part B — Seven Brand-New Wave-3 Adversarial Kill Findings (`N3-W3-KILL-1 .. N3-W3-KILL-7`)

### `N3-W3-KILL-1` (`N3-2` M5 1D Cylindrical `O/Ne` PDE): Isochoric Breakdown & `1,841x` Unbounded $T_{\rm hot}$ Drift `[MODEL]`
- **Assumptions satisfied:** Direct execution of `N3-2`'s exact `solve_cylindrical_ignition_pde(rho, "ONe", T_hot)` across $T_{\rm hot} \in [4.5, 10.0]\,\mathrm{GK}$ and $\rho \in [10^7, 10^9]\,\mathrm{g/cm^3}$.
- **Conclusion refuted:** `N3-2` presents its `5.5 / 6.5 GK` 1D cylindrical `O/Ne` PDE table (`O/Ne / C/O = 66-404x` at `5.5 GK`, `10-93x` at `6.5 GK`) as a first-principles replacement for the withdrawn `560x` factor. Direct adversarial sweeps expose **two severe physical gaps**:
  1. **Isochoric assumption violated at $\rho = 10^7\,\mathrm{g/cm^3}$:** At `5.5 GK` and `6.5 GK`, radiation pressure ALONE exceeds degenerate electron pressure by **$P_{\rm rad}/P_{\rm deg} = 2.728$ and $5.321$** (`4.24` and `9.43` including thermal $e^+e^-$ pairs!). A constant-density heat-diffusion PDE is unphysical when $P_{\rm th} > P_{\rm deg}$ because hydrodynamic expansion cools the hot cylinder on the sound-crossing timescale $R_{\rm trig}/c_s$.
  2. **Monotonic `1,841x` unconstrained $T_{\rm hot}$ drift at $\rho = 10^9\,\mathrm{g/cm^3}$ (where $P_{\rm rad}/P_{\rm deg} \le 0.05$):** Because `N3-2` omitted $e^+e^-$ pair heat capacity, thermal pair/plasma neutrino cooling, $^{20}\mathrm{Ne}$/$^{16}\mathrm{O}$ endothermic photodisintegration, AND $T_{\rm hot}$ minimization, its `O/Ne / C/O` ratio collapses monotonically with the user-chosen initial temperature:

| $\rho$ [g/cm$^3$] | `O/Ne / C/O` (`4.5 GK`) | `5.5 GK` (`N3-2`) | `6.5 GK` (`N3-2`) | `7.5 GK` | `8.5 GK` | `10.0 GK` | $P_{\rm rad}/P_{\rm deg}$ (`5.5 / 6.5 GK`) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `1.00e7` | `4,405x` | `403.8x` | `92.8x` | `38.1x` | `22.6x` | `15.3x` | **`2.73 / 5.32`** *(isochoric INVALID)* |
| `4.86e7` | `3,673x` | `287.4x` | `58.5x` | `22.0x` | `12.4x` | `8.0x` | `0.29 / 0.57` (`1.01` at `7.5 GK`) |
| `1.00e8` | `3,227x` | `230.5x` | `43.9x` | `15.7x` | `8.5x` | `5.4x` | `0.11 / 0.21` |
| `1.00e9` | **`1,942x`** | `101.2x` | `14.5x` | `4.1x` | `1.9x` | **`1.05x`** | `0.005 / 0.009` (`0.052` at `10 GK`) |

- **What remains alive & survival condition:** `N3-2`'s `50/50 C/O` PDE matches `Fedderke+ 2020` within `0.87-2.09x` (`P_rad/P_deg << 1` at `4.3 GK`), and qualitative suppression of `O/Ne` relative to `C/O` remains physically real (`Shen & Moore 2014`). However, `N3-2`'s `O/Ne` PDE numbers MUST be labeled as an **isochoric fixed-$T_{\rm hot}$ order-of-magnitude sensitivity bracket** (NOT a converged ignition threshold!) and NEVER used to claim precision `O/Ne` bounds above `1.05 M_sun` without full hydro-nuclear + photodisintegration + $e^+e^-$/neutrino modeling.

### `N3-W3-KILL-2` (`N3-2` M5 `Codex #25` Counterexample): Confirmed Stale Newtonian `3.87e7` Bug + Crust Drag Stall `[MODEL]`
- **Conclusion refuted:** Although `N3-2` fixed Table 5.2 to mass-matched `1.05 M_sun` (`rho_c = 4.85519e7 g/cm^3`), its `codex25_piecewise_coupling_counterexample` (`M_0 = 10^4 g`, `R_c = 1.84583e-4 cm`, `dE/dx = 4.31859e21 erg/cm`, `ratio_above_Fedderke_PDE = 3.9275x`) accidentally evaluated **BOTH** `dE/dx` AND the Fedderke threshold at the **stale Newtonian density `rho_c = 3.870000e7 g/cm^3`** (`rel_diff = 0.0`, corresponding to `1.0165 M_sun` under Salpeter TOV!). At exact `1.05 M_sun` (`4.85519e7 g/cm^3`), the same `R_c` yields `5.4180e21 erg/cm` (`8.945x` Fedderke PDE). Moreover, `N3-2` omitted full geometric crust drag (`C_D = 1`), which stalls a `10^4 g` penetrator to `0.466 km/s < 1 km/s` before core entry; a clean drag-safe counterexample at `1.05 M_sun` requires $M_0 \ge 10^6\,\mathrm{g}$ (`3.0%` of `M_min^NoGo`, where `v_entry = 0.90 km/s` and `dE/dx = 16.05x` threshold).
- **Survival condition:** Patch `codex25_piecewise_coupling_counterexample` to use the exact mass-matched `4.85519e7 g/cm^3` profile and note the drag-safe mass regime (`10^6 g`).

### `N3-W3-KILL-3` (`N3-2` M5 Tier-A & Tier-B): `OB24` Column Mixup & Tier-B Fixed-Nuisance Undercoverage `[REAL + MODEL]`
1. **Tier-A `OB24` Column Mixup (`WDJ072251.38-304234.38`):** In raw `obrien2024_gaia_dr3_40pc_wd.tsv`, `WDJ072251.38-304234.38` has uncorrected `Mass_Msun = 0.950`, `Teff = 5141 K` vs low-mass-corrected **`Massc_Msun = 1.014`, `Teffc = 5197 K`, `Agec_Gyr = 9.01`**. `N3-2` paired uncorrected `Mass_Msun = 0.950` with corrected `Agec_Gyr = 9.01`, shifting `sigma_X_min(1e18 g)` by **`5.136x`** (`1.109e-4 cm^2` mixed vs **`2.160e-5 cm^2`** for consistent `Massc = 1.014, Agec = 9.01`; clean column-invariant alternative `WDJ131924.74-214754.87` has `Mass = 0.989, Massc = 0.987, Agec = 6.33 Gyr` -> `4.391e-5 cm^2`, `M_X_max = 2.116e20 g`).
2. **Tier-B Fixed-Nuisance Undercoverage & Catalog Selection Fragility:** Because `mu_95 = 3.213866` is a prior-averaged Cousins-Highland threshold, exact analytic Poisson coverage at fixed exposure multiplier $\nu$ is $1 - e^{-3.213866\,\nu}$: it **FAILS `< 92%`** for all $\nu < 0.786$ (**`89.46%`** analytic / `87.5%` MC at $\nu = 0.70$, **`85.46%`** at $\nu = 0.60$, **`79.95%`** at $\nu = 0.50$). Meanwhile, **`4,290 / 4,639` (`92.48%`)** of Nominal C/O stars cross $1.05\,M_\odot$ at $+1\sigma$, so imposing strict H-atmosphere + uncertainty + `OB24` $T_{\rm eff}$ guards retains only **`305 / 4,639` (`6.57%`)** stars and collapses `M_X_max(1e-3 cm^2)` by **`26.37x`** (`3.515e23 -> 1.333e22 g`).
- **Survival condition:** Fix Tier-A to consistent `(Massc, Agec)` (or column-invariant `WDJ131924`) and state explicitly that Tier-B `mu_95 = 3.2139` is a nuisance-marginalized (not fixed-nuisance frequentist) ensemble bound that requires $\nu \ge 0.79$ to maintain `>= 92%` coverage.

### `N3-W3-KILL-4` (`N3-2` M3 Leo T): Complete Survival Collapse Under `FS22` + `Blaña+ 2024` `[REAL + MODEL]`
- **Conclusion audited:** Reading `N3-2`'s own gas-consistent Table 3 (`F_anti = 0.6`, `200 g`) directly shows:
  - Under **Perturbed `Blaña+ 2024` + Self-Consistent `FS22`:** **`0 / 6`** ambient ionization points (`f_ion in [0, 0.03]`) exclude `f_DM = 1` (`f_DM <= 200.5` even at `f_ion = 0.03`; `2.09e+20` at `f_ion = 0.003`!).
  - Under **Base Leo T + Self-Consistent `FS22`:** `f_ion = 0.003` gives `f_DM <= 3,640` (**NO exclusion**); exclusion returns ONLY for `f_ion >= 0.01`.
  - Under **Closure II (Ballistic):** **`0 / 6`** points exclude `f_DM = 1` (`f_DM <= 1.27e+5` at `f_ion = 0.03`).
  - Even under `FZ08` Unsuppressed + `Blaña+ 2024`, `f_ion = 0.003` gives `f_DM <= 3.093` (**NO exclusion**).
- **What remains alive:** Leo T's `200 g` AQN exclusion survives **STRICTLY** inside the double-optimistic corner **(Closure I `GLZ19` + `FZ08` emissivity + `f_ion >= 0.001` unperturbed OR `f_ion >= 0.01` `Blaña+24`)**, and `N3-2`'s `96.0%` conditional noise check fixes `eta_heat` without photoionization/optical-depth nuisance scatter.

### `N3-W3-KILL-5` (`N3-3` Headline `Closure_I_FS22_repaired_c1FZ (200 g) < 0.117`): Bandpass Over-Integration & Omitted Systematics Destruction `[REAL + MODEL]`
- **Assumptions satisfied:** Clean-room exact full complex-index Mie (`x_M = 400`, `F_anti = 0.6`, `200 g`) on the exact `34` real `SPARC x Bouquin+ 2018` dwarfs. Reproduces `N3-3`'s `0.117` (`0.11693`) and `c1_Bolt = 24.812` (`24.8127`) to 4–5 significant digits!
- **Two fatal vulnerabilities exposed:**
  1. **Internal GALEX FUV Bandpass Over-Integration (`1.56x` Tightening Artifact):** `N3-3` integrates a flat top-hat photon flux over `1344-1786 A` (**`442 A`** wide!) while dividing by the effective bandwidth `GALEX_FUV_DLAM_A = 268.0 A` to form Continuum Units (`CU`). On `FS22 (200 g)`'s steep red Wien tail ($T \approx 1.61\,\mathrm{eV}$), integrating across `442 A` down to `1786 A` (`6.942 eV`) inflates FUV flux by **`1.619x`** relative to the exact `268 A` centered passband (`1394-1662 A`, `7.460-8.894 eV`), artificially tightening `N3-3`'s baseline bound by **`1.561x`** (`0.1169 -> 0.1825`)!
  2. **Omitted Systematics Destroy `f_DM < 1`:** `N3-3` omitted `Closure_I_FS22_repaired_c1FZ (200 g)` from BOTH Table 4.1 (gas-richness subsets) AND Table 4.2 (astrophysical systematics). Evaluating those exact variants destroys the `f_DM < 1` exclusion:

| `Closure_I_FS22 (200 g, F_anti = 0.6)` Variant | `N_gal` | Refit Wu `f_DM_95` | Frozen `f_DM_95` | Excludes `f_DM = 1`? |
|---|---:|---:|---:|:---:|
| `Baseline_34` (`N3-3` wide `442 A / 268 A`, `f_ion=0.05`) | `34` | `0.1169` | `0.1185` | Yes *(bandpass-inflated)* |
| `Baseline_34` (**Exact `268 A` passband**, `f_ion=0.05`) | `34` | **`0.1825`** | `0.1851` | Yes |
| `Subset_fgas_ge_0p50` (`N3-3` wide band) | `24` | `0.2088` | `0.1597` | Yes |
| `Subset_MHI_L36_ge_1p0` (`N3-3` wide band) | `14` | `0.7547` | `0.5697` | Marginal |
| **`Subset_MHI_L36_ge_1p0` (Exact `268 A` passband)** | `14` | **`1.1815`** | `0.8910` | **NO (`> 1.0`)** |
| **`Combined_fion0p02_Hr2x` (`N3-3` wide band)** | `34` | **`1.0699`** | `1.1482` | **NO (`> 1.0`)** |
| **`Ambient_fion_0p01` (`N3-3` wide band)** | `34` | **`2.1397`** | `2.2964` | **NO (`> 1.0`)** |
| **`Ambient_fion_0p01` (Exact `268 A` passband)** | `34` | **`3.5173`** | `3.7764` | **NO (`> 1.0`)** |
| **`c1Q_BoltzmannSpin2` (`N3-3` wide band)** | `34` | **`24.813`** | `8.671` | **NO (`> 1.0`)** |

- **Survival condition:** Downgrade `Closure_I_FS22_c1FZ (200 g)` from a "firm exclusion" to a **conditional baseline-only sensitivity** (`f_ion = 0.05, c1 = c1_FZ`) that collapses above `f_DM = 1` under `f_ion = 0.01`, `c1 = c1_Bolt`, or gas-rich `M_HI/L_3.6 >= 1` with exact `268 A` bandpass convolution (or actual GALEX FUV transmission curve $T_{\rm FUV}(\lambda)$!).

### `N3-W3-KILL-6` (`N3-3` Part 2): 9-Galaxy `alpha_max = 0.10` Cliff & Proof of Deterministic Design-Weight Fix `[REAL + SYNTHETIC]`
- **Conclusion refuted:** `N3-3`'s inside-LOO refit of hard `alpha_max = 0.10` fails `4/6` Clopper-Pearson 95% boundary checks (`0.00-1.00%` null FPR, `98.5-100%` coverage). Moreover, we prove that **EVEN smooth data-adaptive quantile soft-capping** (`q75` refit inside LOO) STILL severely over-covers (`0.33%` FPR, `98.67%` cov) because random per-galaxy $s_{2,f}$ scatter perturbs data-adaptive weight thresholds across a `>4`-decade Fisher spread!
- **Exact constructive fix verified (`N_MC = 600` on `Closure_I_FZ08_unsupp 200 g`):** Building deterministic design weights strictly from the noiseless model Fisher norms $w_g \propto \|t_{p,0}^{(g)}\|^2 / (1 + \|t_{p,0}^{(g)}\|^2 / c_{0.75})$ (zero random $s_{2,f}$ feedback into LOO weights!) restores **EXACT NOMINAL FREQUENTIST CALIBRATION**:

| Estimator (`200 g Cl.I FZ08`, `N_MC = 600`) | Real `U_pub` (`G_eff`) | Null 1-Sided FPR (Target `5.0%`) | `U_pub` Boundary Cov (Target `95.0%`) | Calibrated? |
|---|---:|---:|---:|:---:|
| `N3-3` Hard `alpha_max=0.10` Refit | `6.782e-4` (`10.70`) | **`0.67%`** (`4/600`, `[0.18%, 1.70%]`) | **`99.17%`** (`595/600`, `[98.1%, 99.7%]`) | Over-conservative |
| Adaptive Quantile Soft-Cap `q75` Refit | `6.605e-4` (`9.90`) | **`0.33%`** (`2/600`, `[0.04%, 1.20%]`) | **`98.67%`** (`592/600`, `[97.4%, 99.4%]`) | Over-conservative |
| **Deterministic Design-Weight Wu LOO** | **`4.794e-4`** (`10.99`) | **`4.50%`** (`27/600`, `[2.99%, 6.48%]`) | **`94.83%`** (`569/600`, `[92.7%, 96.5%]`) | **EXACT PASS** |

### `N3-W3-KILL-7` (`N3-3` Part 2): Unaudited Negative Off-Template SFR Upper-Limit Coverage Collapse `[REAL + SYNTHETIC]`
- **Conclusion refuted:** `N3-3` Table 3.2 ONLY tested off-template foreground misspecification at $\theta_{\rm true} = 0$ (discovery FPR), omitting the adversarial test that actually breaks an upper-limit paper: **negative-projected astrophysical off-template residuals at $\theta_{\rm true} = U_{\rm pub}$**!
- **Quantified coverage breakdown (`N_MC = 600`, injecting negative-projected `Blitz & Rosolowsky 2006` hydrostatic pressure $\Sigma_{\rm HI}\sqrt{\rho_{\rm DM}}$ or radial `Dust_atten_grad` $I_{\rm FUV} e^{-r/R_d}$ outside `span(B5)`):**

| Model (`200 g`, tested at $\theta_{\rm true} = U_{\rm pub}$) | Off-Template Mode (`frac` of obs. FUV) | Frozen Hard `0.10` Cov | **Refit Hard `0.10` Cov** | Refit Soft-Cap Cov |
|---|---|---:|---:|---:|
| `Closure_I_FZ08_unsupp` (`U_pub=6.78e-4`) | `BlitzRosolowsky_hydrostatic` (`0.30`) | **`88.00%`** (`528/600`) | `95.83%` (`575/600`) | `97.33%` |
| `Closure_I_FZ08_unsupp` (`U_pub=6.78e-4`) | `BlitzRosolowsky_hydrostatic` (`0.60`) | **`84.67%`** (`508/600`) | `94.67%` (`568/600`) | `95.17%` |
| **`Closure_I_FS22_c1FZ` (`U_pub=0.1169`)** | **`BlitzRosolowsky_hydrostatic` (`0.30`)** | **`86.33%`** (`518/600`) | **`90.33%`** (`542/600`) — **FAIL** | **`89.50%`** |
| **`Closure_I_FS22_c1FZ` (`U_pub=0.1169`)** | **`BlitzRosolowsky_hydrostatic` (`0.60`)** | **`81.33%`** (`488/600`) | **`84.00%`** (`504/600`) — **FAIL** | **`82.67%`** |
| **`Closure_I_FS22_c1FZ` (`U_pub=0.1169`)** | **`Dust_atten_grad` (`0.30`)** | **`85.33%`** (`512/600`) | **`90.67%`** (`544/600`) — **FAIL** | **`91.67%`** |
| **`Closure_I_FS22_c1FZ` (`U_pub=0.1169`)** | **`Dust_atten_grad` (`0.60`)** | **`72.83%`** (`437/600`) | **`79.50%`** (`477/600`) — **FAIL** | **`80.50%`** |

- **What remains alive & survival condition:** On `Closure_I_FZ08_unsupp (200 g)`, full-refit coverage stays `>= 94.67%` even under `60%` negative `Blitz-Rosolowsky` injection (leaving the `~10^3x` exclusion of unsuppressed `FZ08` Closure I intact!). Conversely, `N3-3`'s headline **`Closure_I_FS22_c1FZ (200 g) < 0.117`** upper limit suffers severe coverage collapse down to **`79.5%-84.0%`** EVEN WITH FULL REFITTING — proving it cannot be claimed as a robust calibrated 95% exclusion without an explicit astrophysical off-template systematic inflation factor.

---

## 3. Concise Actionable Patch List Before `N3-5` Verification & `N3-6` Final Audit

1. **For `N3-2` (3 surgical patches + 1 framing guard):**
   - **Patch `KILL-2` (`#25`):** Fix `codex25_piecewise_coupling_counterexample` to evaluate at mass-matched `1.05 M_sun` (`rho_c = 4.85519e7 g/cm^3`, NOT stale `3.87e7 g/cm^3`) and note the crust-drag-safe `10^6 g` regime.
   - **Patch `KILL-3` (Tier-A `OB24`):** Fix `WDJ072251.38-304234.38` column pairing to consistent `(Massc = 1.014, Agec = 9.01)` or switch to column-invariant `WDJ131924.74-214754.87` (`0.987 M_sun, 6.33 Gyr`); label Tier-B `mu_95 = 3.2139` explicitly as nuisance-marginalized (undercovers for fixed $\nu < 0.79$).
   - **Guard `KILL-1` (`O/Ne` PDE):** Explicitly state that the 1D isochoric `O/Ne` PDE is unphysical at `1e7 g/cm^3` (`P_rad/P_deg = 2.7-5.3`) and sensitive by `>10^3x` to arbitrary `T_hot` without $e^+e^-$/neutrino/photodisintegration hydrodynamics; keep `O/Ne` strictly as an order-of-magnitude warning against naive C/O bounds above `1.05 M_sun`.
   - **Guard `KILL-4` (Leo T):** State prominently in the abstract/summary that Leo T `200 g` exclusion vanishes (`0/6` `f_ion` points) under `Blaña+ 2024 + FS22` and under ballistic Closure II.
2. **For `N3-3` (3 surgical patches + 1 downgrade):**
   - **Patch `KILL-5` (Bandpass & Omitted `FS22` Systematics):** Replace flat `442 A / 268 A` GALEX FUV top-hat integration with the true GALEX FUV transmission curve (or consistent `268 A` bandwidth `1394-1662 A`), add `Closure_I_FS22_c1FZ (200 g)` to Tables 4.1 & 4.2, and downgrade it from a firm exclusion to a conditional `f_ion = 0.05, c1 = c1_FZ` sensitivity (`> 1.0` at `f_ion = 0.01`, `c1_Bolt`, and `M_HI/L_3.6 >= 1`).
   - **Patch `KILL-6` (9-Galaxy Cliff):** Adopt deterministic design weights (`||tp0||^2` soft-cap, restoring `4.50%` FPR and `94.83%` `U_pub` coverage!) or explicitly disclose why adaptive-cap refitting over-covers at `99.2%-100%`.
   - **Patch `KILL-7` (Negative Off-Template UL Coverage):** Report negative-projected `Blitz-Rosolowsky` and `Dust_atten_grad` coverage at $\theta_{\rm true} = U_{\rm pub}$ alongside Table 3.2's $\theta_{\rm true} = 0$ FPR table, and upgrade `Part 0` to full complex-index Mie (`x_M = 400`) with `< 1e-8` band-sum conservation.
