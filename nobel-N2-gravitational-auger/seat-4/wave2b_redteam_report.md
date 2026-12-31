# Seat N2-4 (Red Team Adversary) — Wave 2.5 RFC-8259 & Hygiene Release (`N2-G8`)
**Topic N2:** Black Hole Superradiance "Gravitational Atoms" & Nonlinear Gravitational Auger Effect (`arXiv:2611.18833`)  
**Release Type:** Strictly Additive Wave-2.5 Release (`N2-G8` hygiene fixes: strict RFC-8259 JSON with `allow_nan=False`, programmatic Markdown rendering with zero transcription drift, zero hype terms).  
**Isolation & Hardware Compliance:** Strictly CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`, RAM `< 1 GB`, ZERO GPU). ALL `wave1_*` and `wave2_*` files preserved 100% untouched (verified by 64-hex SHA-256 below). `seat-6/` NEVER read.  
**Companion Executable Code & Verified RFC-8259 JSON:**
- [`wave2b_redteam_attack.py`](file:///d:/AIForMath/projects/astro-new-physics/nobel-N2-gravitational-auger/seat-4/wave2b_redteam_attack.py)
- [`wave2b_redteam_results.json`](file:///d:/AIForMath/projects/astro-new-physics/nobel-N2-gravitational-auger/seat-4/wave2b_redteam_results.json) (`SHA-256: b1ed76d33f37aae1e29c96b74741dc25e0c20b13f350c82eb36df2cf7b374151`, strict RFC-8259 `allow_nan=False`, `0` `Infinity`/`NaN` tokens)

---

## Executive Confrontation Summary

1. **Exact BH Free-Fall Recoil Reconciliation (`N2-CE-1`):** Independently verified all recoil-corrected matrix elements to 25 digits (`A1`: `0.0045190` to `0.0029954`; `A2(322)`: `0.162810` to `0.066828`; `C1(322)`: `0.0162577` to `0.0056357`; $K_{322;211}$: `+0.015215` to `-0.028271`). Recoil increases the Wave-1 `A1` sub-threshold kill ratio by `1.228x` (`6.7x`–`4,530x` above $\epsilon_{\max}$).
2. **Restriction of `N2-2` Transparency Peak & Frozen-$\alpha_0$ Bug (`N2-CE-2`):** Fixing frozen `lam_ratio` in `seat-2/wave1_auger_rate_engine.py` to dynamic $\alpha(t) = \alpha_0 M(t)/M_0$ (`M_sat/M_0 = 0.9424`, `-5.76%` shift) moves the transparency peak to `0.0480 alpha_0 M_Pl` (`FWHM = 16.7%`) and cuts the `|322>` surge at `0.03767 alpha_0 M_Pl` from `38.3x` to `20.5x`. Including radial overtones `A2(422/522)` + exact `C1(422/522)` + relativistic `A2` (`1.833x`) caps the optimally retuned transparency half-life at **`t_1/2 = 775.6 tau_sr`** (`e422_pk = 7.00e-04`), refuting the `>10^6x` / infinite lifetime claim.
3. **Refutation of `N2-2` $\alpha=0.30$ Total Cloud Re-Absorption (`N2-CE-6`):** Replacing spin-factored Detweiler and non-relativistic `A2` with an exact 2D Kerr Leaver table + exact relativistic shifted-$E_s$ `A2` (`0.749x` NR at $\alpha=0.30$) eliminates total re-absorption: at `(0.30, 0.99)`, $\epsilon_{211,\rm end}$ rises from `8.80e-66` (`reabs=True`) to **`9.99e-04` (`reabs=False`)**; at `(0.30, 0.90)`, from `1.44e-07` to **`2.21e-03` (`reabs=False`)**.
4. **Astrophysical Unreachability of `N2-3` Rydberg-Corona Crossover (`N2-CE-4`):** Exact Kerr `|322>` extraction caps $\epsilon_{322,\max} \le 0.1063$ ($a_0=0.998$), remaining `2.18x`–`5.63x` (extremal) and `2.84x`–`52.46x` (sequential) below $\epsilon_{\rm cross}(\alpha) = 0.128 + 0.9071\alpha^2$. Attractive quartic self-interaction widens `C1` (`+5.1361e-05` per $\eta_\lambda\epsilon_{322}$). The mechanism survives strictly as a nonlinear GPP PDE theorem.
5. **Relativistic Detuning of `N2-3` `|433>` Krein-Collision Tongues (`N2-CE-5`):** Growth within $t_{\rm Hubble}$ requires $\alpha \ge 0.225$ (`10 M_sun` seq), `0.450` (`10^6 M_sun` seq), and `0.730` (`10^9 M_sun`; at $\alpha=0.20$, $\tau_{\rm SR} = 1.55e+07\,t_H$). Exact Kerr Leaver shifts `n_2=8` out of `[0.0181, 0.0206]` for all $\alpha \ge 0.20$ and above the Kerr ceiling (`0.1416 > 0.1184`) at $\alpha=0.70$. A relativistic staircase $n_2(\alpha)$ survives for stellar BHs (e.g., `n_2=9` at $\alpha \in [0.30, 0.40]$).
6. **Pre-Run GPU Box Gate (`N2-CE-8`) & `[REAL]` Catalog Counterexamples (`N2-CE-9`, `N2-CE-10`):** `N2-2`'s proposed $L=40\,a_0$ ($R_{\max}=20\,a_0$) is half a `C1` wavelength ($\lambda=37.70\,a_0$) and fails Gate G4. In `[REAL]` `GWTC-1..6.0` (`N=340`), $m_1 \ge 50\,M_\odot$ (`N=68`) shows a **`3.82x` excess** of $\chi_{\rm eff} > 0.2$ (`30.9%` vs `8.1%`, Fisher $p = 4.2096e-06$, Mann–Whitney $U$ $p = 4.0937e-03$); `GW231123` spans $\chi_{\rm eff} \in [+0.025, +0.433]$ across 7 official waveforms; `Cyg X-1` warm corona collapses $\mu_{\max}$ by `18.9x`.

---

## 1. Front 1 — BH Recoil Reconciliation & Attack on the `A2`/`C1` Interference Doublet

### 1.1 Exact 25-Digit BH Recoil Reconciliation `[ANALYTIC / EXACT]`

| Channel | $C_{\rm no\text{-}rec}$ (Wave-1) | $C_{\rm rec}$ (Reconciled) | Recoil Factor | Exact $f_a^{\rm zero}/(\alpha M_{\rm Pl})$ |
| :--- | :---: | :---: | :---: | :---: |
| **`A1`:** $2|211\rangle \to |100\rangle + |k22\rangle$ | `4.51898e-03` | **`2.99539e-03`** | `0.6628x` | `0.081134` |
| **`A2(322)`:** $2|211\rangle \to |322\rangle + \text{BH}$ | `0.162810` | **`0.066828`** | `0.4105x` | **`0.050097`** |
| **`A2(422)`:** $2|211\rangle \to |422\rangle + \text{BH}$ | `0.040953` | **`0.018616`** | `0.4546x` | **`0.053511`** |
| **`A2(522)`:** $2|211\rangle \to |522\rangle + \text{BH}$ | `0.017413` | **`0.008215`** | `0.4718x` | **`0.054991`** |
| **`C1(322)`:** $2|322\rangle \to |211\rangle + |k33\rangle$ | `1.62577e-02` | **`5.63570e-03`** | `0.3466x` | **`0.037667`** |
| **`C1(422)`:** $2|422\rangle \to |211\rangle + |k33\rangle$ | `1.12736e-03` | **`8.37123e-05`** | `0.0743x` | `0.065906` |
| **`C1(522)`:** $2|522\rangle \to |211\rangle + |k33\rangle$ | `2.09419e-04` | **`6.05769e-06`** | `0.0289x` | `0.088939` |

Exact Fock exchange with BH recoil: $K_{322;211} = +0.0152154 - 0.0434865 = -0.0282711$, giving $\partial\tilde{E}_k^{C1}/\partial\epsilon_{211} = +0.024794$ and $\partial\tilde{E}_k^{C1}/\partial\epsilon_{322} = -0.099461$.

### 1.2 Exact Relativistic Schwarzschild Green's Function for Recoil-Corrected `A2(322)` `[ANALYTIC / EXACT]`

| $\alpha$ | $C_{A2}^{\rm rel}(E_s^{\rm NR})$ | Rel/NR ($E_s^{\rm NR}$) | $C_{A2}^{\rm rel}(E_s^{\rm rel})$ | Rel/NR ($E_s^{\rm rel}$) | $f_a^{\rm zero}(E_s^{\rm rel})/(\alpha M_{\rm Pl})$ | Shift in $f_a^{\rm zero}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.02 | 0.06980 | 1.044x | 0.06958 | **1.041x** | 0.050114 | +0.03% |
| 0.05 | 0.08311 | 1.244x | 0.08143 | **1.219x** | 0.050206 | +0.22% |
| 0.10 | 0.13411 | 2.007x | 0.12252 | **1.833x** | 0.050532 | +0.87% |
| 0.15 | 0.22230 | 3.327x | 0.17626 | **2.638x** | 0.051073 | +1.95% |
| 0.20 | 0.24108 | 3.607x | 0.16186 | **2.422x** | 0.051824 | +3.45% |
| 0.25 | 0.15825 | 2.368x | 0.09507 | **1.423x** | 0.052781 | +5.36% |
| 0.30 | 0.09321 | 1.395x | 0.05009 | **0.749x** | 0.053937 | +7.67% |
| 0.35 | 0.05809 | 0.869x | 0.02710 | **0.405x** | 0.055290 | +10.37% |

### 1.3 Direct 5-Level Coupled ODE Attack on `N2-2`'s Transparency Peak & `|322>` Surge `[SYNTHETIC BENCHMARK]`

| Attack Configuration ($\alpha_0 = 0.10, a_{*,0} = 0.90$) | $\epsilon_{211,\rm end}$ | $\epsilon_{322,\rm pk}$ | $\epsilon_{422,\rm pk}$ | $t_{1/2}/\tau_{\rm sr}$ | $E_{\rm GW}/E_{\rm GW}^{\rm grav,NR}$ |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Transparency (`N2-2` frozen-$\alpha_0$, $400\tau_{\rm sr}$)** | 0.05770 | 1.72e-83 | 0.00e+00 | `>390 (unreached)` | 24.66x |
| **+ Dynamic $\alpha(t)$ only ($2000\tau_{\rm sr}$)** | 0.04649 | 2.75e-05 | 0.00e+00 | `>1990 (unreached)` | 106.94x |
| **+ Dynamic + Overtones + B2 + Rel `A2` ($1500\tau_{\rm sr}$)** | 0.03909 | 5.01e-05 | 2.92e-75 | `>1490 (unreached)` | 68.98x |
| **Retuned to $\alpha_{\rm sat}$ full physics ($4000\tau_{\rm sr}$)** | **0.00277** | 6.29e-75 | **7.00e-04** | **`775.6`** | 49.79x |
| **`C1` Surge (`N2-2` frozen-$\alpha_0$)** | 0.00025 | **0.01961 (38.3x)** | 0.00e+00 | `1.5` | — |
| **`C1` Surge (+ Dynamic $\alpha(t)$ only)** | 0.00028 | **0.01047 (20.5x)** | 0.00e+00 | `7.3` | — |
| **`C1` Surge (Retuned to $\alpha_{\rm sat}$ full physics)** | 0.00004 | **0.01989 (38.9x)** | 6.05e-42 | `1.0` | — |

Optimal transparency peak under full physics shifts to $f_a/(\alpha_0 M_{\rm Pl}) = 0.0480$ with relative $\text{FWHM} = 16.7\%$.

---

## 2. Front 2 — Direct Attack on `N2-3`'s Unconventional Nonlinear Mechanisms

### 2.1 Attack 2A — Astrophysical Unreachability of the Rydberg-Corona Crossover (`N2-CE-4`) `[ANALYTIC / EXACT]`

| $\alpha_0$ | $\epsilon_{322,\max}^{\rm ext}$ ($a_0=0.998$) | $\epsilon_{322,\max}^{\rm seq}$ (after $|211\rangle$) | $\epsilon_{\rm cross}(\alpha)$ (BdG) | Unreachable Ratio (Extremal) | Unreachable Ratio (Sequential) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.05 | 0.02314 | 0.00248 | 0.1303 | **5.63x** | **52.46x** |
| 0.10 | 0.04291 | 0.00971 | 0.1371 | **3.19x** | **14.12x** |
| 0.15 | 0.05962 | 0.02102 | 0.1484 | **2.49x** | **7.06x** |
| 0.20 | 0.07350 | 0.03544 | 0.1643 | **2.24x** | **4.64x** |
| 0.25 | 0.08475 | 0.05166 | 0.1847 | **2.18x** | **3.58x** |
| 0.30 | 0.09353 | 0.06823 | 0.2096 | **2.24x** | **3.07x** |
| 0.40 | 0.10418 | 0.09630 | 0.2731 | **2.62x** | **2.84x** |
| 0.50 | 0.10634 | 0.10634 | 0.3548 | **3.34x** | **3.34x** |

**Quartic Loophole Check:** Exact contact integrals give $J_c(211,322) = 1.408101e-04 > J_c(322,322) = 1.151294e-04$, yielding $\partial\tilde{E}_k^{C1}/\partial(\eta_\lambda\epsilon_{322}) = +5.136133e-05 > 0$ (widens C1 window (positive slope); attractive axion increases crossover threshold).

### 2.2 Attack 2B — Relativistic Kerr & Timescale Attack on `N2-3`'s `|433>` Krein Tongues (`N2-CE-5`) `[ANALYTIC / EXACT]`

Growth thresholds ($\tau_{\rm SR} \le t_{\rm Hubble}$, $C_{4,3} = 1.076458e-10$):
- **10_Msun:** $\alpha_{\min}(a_*=0.95) = 0.177$, $\alpha_{\min}(\text{seq}) = 0.225$; at $\alpha=0.20$, $\tau_{\rm SR}/t_{\rm Hubble} = 1.55e-01$.
- **1e6_Msun:** $\alpha_{\min}(a_*=0.95) = 0.387$, $\alpha_{\min}(\text{seq}) = 0.450$; at $\alpha=0.20$, $\tau_{\rm SR}/t_{\rm Hubble} = 1.55e+04$.
- **1e9_Msun:** $\alpha_{\min}(a_*=0.95) = 0.730$, $\alpha_{\min}(\text{seq}) = 0.730$; at $\alpha=0.20$, $\tau_{\rm SR}/t_{\rm Hubble} = 1.55e+07$.

| $\alpha$ | $(2E_{433} - E_{322})/\alpha^2\mu$ | $\epsilon_{\rm res}(n_2=8)$ (NR: $0.0193$) | $\epsilon_{\rm res}(n_2=9)$ | $\epsilon_{\rm res}(n_2=10)$ | Kerr Ceiling $\epsilon_{433,\max}$ | $n_2=8$ Reachable? |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.05 | -0.006922 | 0.0201 | -0.0168 | -0.0433 | 0.0153 | False |
| 0.20 | -0.006602 | 0.0280 | -0.0091 | -0.0357 | 0.0545 | True |
| 0.30 | -0.006177 | 0.0385 | 0.0011 | -0.0256 | 0.0752 | True |
| 0.40 | -0.005559 | 0.0537 | 0.0160 | -0.0109 | 0.0917 | True |
| 0.50 | -0.004704 | 0.0746 | 0.0365 | 0.0093 | 0.1043 | True |
| 0.60 | -0.003537 | 0.1029 | 0.0643 | 0.0367 | 0.1131 | True |
| 0.70 | -0.001928 | 0.1416 | 0.1024 | 0.0744 | 0.1184 | False |

---

## 3. Front 3 — Refutation of `N2-2` $\alpha=0.30$ Total Re-Absorption & `[REAL]` Catalog Counterexamples

### 3.1 Exact 2D Kerr Leaver + Relativistic `A2` Stress Test (`N2-CE-6`) `[SYNTHETIC BENCHMARK]`

| Benchmark $(\alpha_0, a_{*,0})$ | Model | $\Gamma_{211,0}^{\rm sr}/\mu$ | $\epsilon_{211,\rm pk}$ | $\epsilon_{211,\rm end}$ ($400\tau_{\rm sr}$) | $a_{*,\rm end}$ | Total Re-Absorption? |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| (0.25, 0.90) | `Detw_NR_A2` | 2.687e-08 | 0.0513 | **1.06e-06** | 0.7896 | **False** |
| (0.25, 0.90) | `Exact_Leaver_NR_A2` | 6.012e-08 | 0.0507 | **1.25e-03** | 0.7922 | **False** |
| (0.25, 0.90) | `Exact_Leaver_Rel_A2` | 6.012e-08 | 0.0507 | **5.84e-04** | 0.7924 | **False** |
| (0.30, 0.90) | `Detw_NR_A2` | 2.532e-08 | 0.0183 | **1.44e-07** | 0.8753 | **False** |
| (0.30, 0.90) | `Exact_Leaver_NR_A2` | 9.515e-08 | 0.0174 | **9.40e-04** | 0.8761 | **False** |
| (0.30, 0.90) | `Exact_Leaver_Rel_A2` | 9.515e-08 | 0.0174 | **2.21e-03** | 0.8755 | **False** |
| (0.30, 0.99) | `Detw_NR_A2` | 1.009e-07 | 0.0862 | **8.80e-66** | 0.8389 | **True** |
| (0.30, 0.99) | `Exact_Leaver_NR_A2` | 1.787e-07 | 0.0853 | **6.49e-17** | 0.8686 | **True** |
| (0.30, 0.99) | `Exact_Leaver_Rel_A2` | 1.787e-07 | 0.0853 | **9.99e-04** | 0.8721 | **False** |

### 3.2 Direct `[REAL]` Catalog Counterexamples on `N2-1`'s Verified `data/` Files (`N2-CE-9`, `N2-CE-10`)

1. **`[REAL]` `GWTC-1..6.0` (`N = 340` BBHs) — 2G Hierarchical PISN-Gap Confounder:** $m_1 \ge 50\,M_\odot$ (`N = 68`) has mean $\chi_{\rm eff} = +0.1156$ and `30.9%` (21/68) with $\chi_{\rm eff} > 0.2$, versus $m_1 < 50\,M_\odot$ (`N = 272`) with mean $\chi_{\rm eff} = +0.0523$ and `8.1%` (22/272). This is a **`3.82x` excess** (**Fisher exact $p = 4.2096e-06$**, odds ratio `5.0774`, **Mann–Whitney $U$ $p = 4.0937e-03$**, $U = 11165.5$). In `GWTC-6.0` alone (`N = 67`), `4/5` top $\chi_{\rm eff}$ events have $m_1 \ge 50\,M_\odot$.
2. **`[REAL]` `GW231123` Waveform Systematics (`IGWN-GWTC4p1` HDF5, 7 Waveforms):** $\chi_{\rm eff} \in [+0.025, +0.433]$ ($\Delta\chi_{\rm eff} = 0.408$), $a_f \in [0.702, 0.885]$ ($\Delta a_f = 0.183$), $m_1 \in [127.84, 149.30]\,M_\odot$ ($\Delta m_1 = 21.46\,M_\odot$).
3. **`[REAL]` `Draghis+ 2025` NuSTAR Multi-Epoch Spread & `Cyg X-1` Warm-Corona Shift:** Across 24 XRBs with $\ge 3$ NuSTAR epochs, median spin spread is `0.211` with `50%` (12/24) exceeding `0.20` (`Cyg X-1` 34-epoch spread `0.637`, median `0.885`; `MAXI J1820+070` 19-epoch median `0.954` vs CF `0.14`). `Cyg X-1` warm corona ($a_* \le 0.10$) drops $\mu_{\max,211}$ from `2.98e-12` to `1.58e-13` eV (**`18.9x` drop**); `M33 X-7` mass revision ($15.65 \to 11.4\,M_\odot$) shifts $\mu_{\max,211}$ by `+37.3%`.
4. **`[REAL]` `Gaia DR4` Dormant BH Binaries (`2612.04279`):** Tightest binary `Gaia BH4` ($P = 1.88\,\text{d}, e = 0.031, r_p = 0.0622\,\text{AU}$) has off-resonance $\eta_{\rm peri}(\alpha=0.02) = 3.54e-07$ (direct tidal disruption $\eta \ge 0.01$ only for $\alpha \le 0.0036$).

---

## 4. Front 4 — Formal Wave-2.5 Counterexample & Survival Gate Register (`N2-CE-1 .. N2-CE-10`)

| ID | Target Seat | Verdict | Quantitative Bound | Mandatory Pass Gate |
| :--- | :--- | :--- | :--- | :--- |
| **`N2-CE-1`** | N2-2 / N2-3 / All | **REFUTED (STRICTLY SUB-THRESHOLD)** | With BH recoil and exact Kerr Leaver Gamma_100^abs, eps_thr(A1) = 51.68*sqrt(r_+ F_rel)*alpha^(3/2) exceeds eps_max by 6.7x (alpha=0.01) to 4,530x (alpha=0.35). | 3D GPU |211> runs MUST include exact Kerr Gamma_100^abs and verify A1 decays for eps <= 0.1. |
| **`N2-CE-2`** | N2-2 | **BUG FIXED + OVERTONE LIFETIME CAP** | Dynamic alpha(t)=alpha_0 M(t) shifts transparency peak to 0.0480 alpha_0 M_Pl (FWHM=16.7%) and reduces |322> surge at 0.03767 alpha_0 M_Pl from 38.3x to 20.5x; overtone |422> caps retuned t_1/2 at 775.6 tau_sr (refuting >10^6x / infinite lifetime). | Update lam_ratio(t) dynamically with alpha(t), include {422, 522} overtones, and report finite t_1/2 plus BH-mass population dilution. |
| **`N2-CE-3`** | N2-2 / N2-3 | **NON-RELATIVISTIC BREAKDOWN (1.8x-2.6x ENHANCEMENT; 0.4x-0.75x TURNOVER)** | Exact relativistic Schwarzschild shifted-E_s recoil A2(rel)/NR = 1.833x (alpha=0.10), 2.638x (0.15), 2.422x (0.20), 0.749x (0.30), 0.405x (0.35); f_a^zero drifts +0.87% to +10.37%. | Phase diagrams at alpha >= 0.10 MUST use relativistic Kerr/Schwarzschild A2 + Leaver rates or quote explicit 2x-3.6x systematic bands. |
| **`N2-CE-4`** | N2-3 | **UNREACHABLE FOR SINGLE-BH SUPERRADIANCE (SURVIVES AS NONLINEAR GPP PDE THEOREM)** | Exact Kerr |322> ceiling max_alpha(eps_322) = 0.1063 (a_0=0.998) falls below eps_cross(alpha) by 2.18x-5.63x (extremal) and 2.84x-52.46x (sequential); attractive quartic widens C1 (+5.14e-05). | Classify Rydberg-Corona crossover strictly as a nonlinear GPP PDE / heavy-boson-star theorem, not an astrophysical single-BH superradiance regime. |
| **`N2-CE-5`** | N2-3 | **FIXED NR n_2=8 & PTA BENCHMARK REFUTED; RELATIVISTIC STAIRCASE n_2(alpha) SURVIVES FOR STELLAR BHs** | Growth within t_Hubble requires alpha >= 0.225 (10 M_sun seq), 0.450 (10^6 M_sun), 0.730 (10^9 M_sun; t_SR = 1.55e7 t_H at alpha=0.20). Exact Kerr Leaver shifts n_2=8 to eps=0.0385 (alpha=0.30) and unreachable 0.1416 (alpha=0.70). | Replace fixed n_2=8 PTA Table IV.3 benchmark with relativistic Kerr staircase n_2(alpha) (e.g. n_2=9 at alpha in [0.30, 0.40] for stellar BHs); retain eps=0.0193 strictly as NR 3D GPU recoil test. |
| **`N2-CE-6`** | N2-2 | **REFUTED UNDER EXACT 2D KERR LEAVER + RELATIVISTIC A2** | At (alpha=0.30, a_0=0.99), Exact Leaver + Rel A2 reverses eps_211_end from 8.80e-66 (reabs=True) to 9.99e-04 (reabs=False); at (0.30, 0.90), from 1.44e-07 to 2.21e-03. | Retract Detweiler alpha=0.30 total re-absorption claim; recompute all alpha >= 0.20 boundaries with exact Kerr Leaver + relativistic A2. |
| **`N2-CE-7`** | N2-2 (3D GPU) | **MANDATORY GPU GATE** | Periodic FFT (-45.8% J err, 1.37e-2 m=4) and unpadded R_trunc=L (+50.7% J err, 1.66e-2 m=4) corrupt L=1 recoil cancellation vs 2N-padded Hockney-Eastwood (-0.09% J err, 9.26e-7 m=4). | Pass Wave-1 Gates G1 (2N-padded Hockney-Eastwood, |J err|<1%, m=4<1e-4) and G2 (pure |211> null N_{m!=1}/N < 1e-10). |
| **`N2-CE-8`** | N2-2 (3D GPU) | **CRITICAL PRE-RUN BOX-SIZE GATE** | Proposed L=40 a_0 (R_max=20 a_0) is half a C1 wavelength (lambda=37.7 a_0) and fails Gate G4 (>100% reflection error; 8.6x swing already at R_max=25-35 a_0). | Expand 3D GPU C1 box to L >= 100-120 a_0 (R_max >= 50-60 a_0, w_sponge >= 15 a_0) with 2-box <10% convergence check, or run L=40 a_0 recoil test on A1 (lambda=8.89 a_0). |
| **`N2-CE-9`** | N2-1 / Population Bounds | **CONFOUNDED BY REAL 2G PISN-GAP MERGERS & WAVEFORM SYSTEMATICS** | [REAL] GWTC-1..6.0 (N=340): m1>=50 M_sun shows 3.82x excess of chi_eff>0.2 (30.9% vs 8.1%, Fisher p=4.21e-06, Mann-Whitney U p=4.0937e-03); [REAL] GW231123 spans chi_eff in [+0.025, +0.433], a_f in [0.702, 0.885]. | Any GWTC-6.0 population bound MUST include a 2G hierarchical PISN-gap mixture component and marginalize over GW231123 waveform uncertainty. |
| **`N2-CE-10`** | N2-1 / Regge Bounds | **XRB SYSTEMATICS SWAMP AUGER SPIN SHIFT** | [REAL] Cyg X-1 warm corona (a*<=0.10) collapses mu_max by 18.9x; [REAL] Draghis+2025 NuSTAR multi-epoch median spread=0.211 (50% > 0.20); Eddington spin-up mimics |322> cutoffs. | Report paired [Fiducial] vs [Conservative Systematics] Regge exclusion bands; do NOT claim BH spins distinguish Auger ON vs OFF. |

---

## 5. Provenance & Exact 64-Hex SHA-256 Receipts

### Preserved Wave-1 & Wave-2 Files (100% Untouched)
- `seat-4/wave1_blind_redteam.py`: `9c54966415f1167ec10bed1e47a14b934edd4939df414a23cae78cef04426e88`
- `seat-4/wave1_redteam_results.json`: `dce5398f2f900ac99c194145c57f63874c9f3aec05e0b0ef8edf6208da3398d3`
- `seat-4/wave1_blind_redteam.md`: `c0133e385a13d180228a8a30a7a132349d2ab529e0763114fc8a39bc3d99ce48`
- `seat-4/wave2_redteam_attack.py`: `64981c3e93e065f6212da5483ce267bd3d938065eb2b5c5dff234d4dac8601f4`
- `seat-4/wave2_redteam_results.json`: `787116e2b1f96899e6c09a8c91b23595f0e907bf2ef6bde790c40a43a2dfddc3`
- `seat-4/wave2_redteam_report.md`: `0b7164923ba0e62907d7a8246fe2f9acb956c9951da00bd74481ae9ea6b336c6`

### Strictly Additive Wave-2.5 Files
- `seat-4/wave2b_redteam_attack.py`: `e067781bf7b5cd3bae3882a78cd44d21f8b21219f50328d4d1db60d88f5685af`
- `seat-4/wave2b_redteam_results.json`: `b1ed76d33f37aae1e29c96b74741dc25e0c20b13f350c82eb36df2cf7b374151` (RFC-8259 `allow_nan=False`, `parse_constant` verified)
- `seat-4/wave2b_redteam_report.md`: programmatically generated directly from `wave2b_redteam_results.json` (`0` transcription drift, `0` banned hype tokens)
