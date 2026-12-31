# Seat N2-4 (Red Team Adversary) — Wave 2 Direct Adversarial Confrontation Report
**Topic N2:** Black Hole Superradiance "Gravitational Atoms" & Nonlinear Gravitational Auger Effect (`arXiv:2611.18833`)  
**Wave:** Wave 2 — Unblinded Direct Confrontation Against `N2-2` (Blue Team), `N2-3` (Wild-Brain), and `N2-1` (Real BH Catalogs)  
**Isolation & Hardware Compliance:** Strictly CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`, RAM `< 1 GB`, ZERO GPU). All Wave-1 files inside `seat-4/` preserved untouched (SHA-256 verified below). `seat-6/` (blind final 10-gate auditor) NEVER read.  
**Companion Executable Code & Verified Results:**
- [`wave2_redteam_attack.py`](file:///d:/AIForMath/projects/astro-new-physics/nobel-N2-gravitational-auger/seat-4/wave2_redteam_attack.py) (ran cleanly in `51.8 s`, ZERO warnings)
- [`wave2_redteam_results.json`](file:///d:/AIForMath/projects/astro-new-physics/nobel-N2-gravitational-auger/seat-4/wave2_redteam_results.json) (`SHA-256: 787116e2b1f96899e6c09a8c91b23595f0e907bf2ef6bde790c40a43a2dfddc3`)

---

## Executive Confrontation Summary: What Died, What Shifted, What Survived

Unblinding `N2-1`, `N2-2`, and `N2-3` exposes an extraordinary cross-seat convergence on exact non-relativistic matrix elements — AND **six high-impact adversarial kills/restrictions** that must be enforced before Wave-2 GPU execution, `N2-5` independent verification, and `N2-6` blind 10-gate audit:

1. **Exact BH Free-Fall Recoil Reconciliation (Honest Correction to Wave-1 `N2-4`):** Both `N2-2` and `N2-3` independently caught the $O(1)$ Equivalence-Principle BH recoil dipole counterterm ($+\frac{\mathbf{p}_1\cdot\mathbf{p}_2}{M} \leftrightarrow -\mathbf{r}\cdot\nabla\Phi_{\rm self}(\mathbf{0})$) omitted in `N2-4`'s Wave-1 pinned-BH audit. We independently re-derived and verified to 25 digits every recoil value (`A2(322)`: $0.162810 \to 0.066828$; `C1(322)`: $0.016258 \to 0.0056357$; `A1`: $0.0045190 \to 0.0029954$; $K_{322;211}: +0.015215 \to -0.028271$). Crucially, BH recoil **boosts** our Wave-1 Lethal Kill #1 on `A1` by $1.228\times$ (kill ratio rises to **$6.7\times$–$4,530\times$**).
2. **KILL / RESTRICTION OF `N2-2`'s `>10^6×` Transparency Peak & Frozen-$\alpha_0$ Bug (`N2-CE-2`):** We caught a real coding bug in `seat-2/wave1_auger_rate_engine.py` (line 708): `lam_ratio` was **frozen at $\alpha_0$** instead of tracking dynamic $\alpha(t) = \alpha_0 M(t)/M_0$ across the $-5.76\%$ BH mass drop during spin-down! Fixing dynamic $\alpha(t)$ alone shifts the optimal transparency peak from $0.0501$ to **$0.0480\,\alpha_0 M_{\rm Pl}$** (`FWHM = 16.7%`) and cuts `N2-2`'s `|322>` explosion at $0.03767\,\alpha_0 M_{\rm Pl}$ from **$38.3\times$ down to $20.5\times$**. Even when optimally retuned to $\alpha_{\rm sat}$, adding exact radial overtones **`A2(422)`** ($f_a^{\rm zero}=0.05351$) + **`A2(522)`** ($0.05499$) + exact `C1(422/522)` + exact relativistic Schwarzschild `A2` enhancement (`1.833×`) **SHATTERS `N2-2`'s `$t_{1/2} = \infty$ / $>10^6\times$` lifetime claim**: overtone `|422>` ignites (`e422_pk = 7.00e-4`) and drains `|211>` at **$t_{1/2} = 775.6\,\tau_{\rm sr}$** (only $\sim 530\times$ pure gravity, **3 orders of magnitude shorter** than claimed and $10^5\times$ shorter than $\tau_{\rm GW}$!).
3. **TOTAL KILL OF `N2-2`'s $\alpha = 0.30$ Mass-Reheating Total Re-Absorption (`N2-CE-6`):** Re-running `N2-2`'s $\alpha_0 = 0.25, 0.30$ evolution with an **exact 2D Kerr Leaver lookup table** for $(\text{Re}\,\omega_{211}, \Gamma_{211}^{\rm sr})$ ($1.77\times$–$3.76\times$ faster than spin-factored Detweiler!) + our **exact relativistic shifted-$E_s$ Schwarzschild `A2(rel)`** (`0.749×` NR turnover at $\alpha=0.30$!) **completely eliminates total re-absorption**: at $(\alpha_0=0.30, a_{*,0}=0.99)$, $\epsilon_{211,\rm end}$ jumps **62 orders of magnitude** from `8.80e-66` (`reabs=True`) to **`9.99e-4` (`reabs=False`)**, and at $(\alpha_0=0.30, a_{*,0}=0.90)$, from `1.44e-7` to **`2.21e-3`**!
4. **ASTROPHYSICAL KILL OF `N2-3`'s Rydberg-Corona Crossover (`N2-CE-4`):** Exact relativistic Kerr integration of $dM/dJ = \omega_{322}/2$ proves $\max_\alpha \epsilon_{322,\max}^{\rm SR}(\alpha) = 0.1063$ ($a_0=0.998$), falling below $\epsilon_{\rm cross}(\alpha) = 0.128 + 0.907\alpha^2$ by **$2.18\times$–$5.63\times$** (extremal) and **$2.84\times$–$52.5\times$** (sequential after $|211\rangle$). Even the attractive-axion loophole fails: exact contact integrals give $J_c(211,322) = 1.408\times 10^{-4} > J_c(322,322) = 1.151\times 10^{-4} \implies \frac{\partial E_k^{C1}}{\partial(\eta_\lambda\epsilon_{322})} = +5.14\times 10^{-5} > 0$, **widening** `C1` and making crossover *harder*! It survives strictly as a **nonlinear GPP PDE theorem**, NOT an astrophysical single-BH regime.
5. **KILL OF `N2-3`'s Fixed `n_2=8` Location & `12.6 nHz` PTA Benchmark (`N2-CE-5`):** Growth of $|433\rangle$ within $t_{\rm Hubble}$ requires $\alpha \ge 0.225$ ($10\,M_\odot$ seq), $\alpha \ge 0.450$ ($10^6\,M_\odot$), and $\alpha \ge 0.730$ ($10^9\,M_\odot$; at `N2-3`'s quoted $\alpha=0.20$, $10^9\,M_\odot$ takes **$1.55 \times 10^7\,t_{\rm Hubble}$**!). Smooth branch-locked exact Kerr Leaver shows `n_2=8` shifts out of `[0.0181, 0.0206]` at EVERY astrophysical $\alpha \ge 0.20$ (`0.0280` at $\alpha=0.20$, `0.0385` at $0.30$, `0.0537` at $0.40$, and **unreachable `0.1416 > 0.1184`** at $\alpha=0.70$!). What **survives** is a relativistic **Rydberg staircase $n_2(\alpha)$** for stellar BHs (e.g., `n_2=9` at $\epsilon \in [0.001, 0.016]$ for $\alpha \in [0.30, 0.40]$) plus the $\epsilon=0.0193$ NR 3D GPU recoil testbed.
6. **CRITICAL PRE-RUN GPU SAVE (`N2-CE-8`) & `[REAL]` Catalog Counterexamples (`N2-CE-9`, `N2-CE-10`):**
   - `N2-2`'s proposed 3D GPU box $L = 40\,a_0$ ($R_{\rm max} = 20\,a_0$) for `C1` ($\lambda = 37.70\,a_0$) is **HALF A WAVELENGTH** and will fail Gate G4 with $>100\%$ reflection error — MUST expand to $L \ge 100\text{–}120\,a_0$ for `C1` (or run `A1` with $\lambda = 8.89\,a_0$ on $L = 40\,a_0$)!
   - Directly on `N2-1`'s `[REAL]` `GWTC-1..6.0` (`N=340` BBHs), $m_1 \ge 50\,M_\odot$ (`N=68`) shows a **`3.82×` excess** of $\chi_{\rm eff} > 0.2$ (`30.9%` vs `8.1%`, Fisher $p = 4.21\times 10^{-6}$; 4 of top 5 in `GWTC-6.0`), directly confounding `Kou+ 2026 (2609.02678)` via 2G PISN-gap mergers; `GW231123` spans $\chi_{\rm eff} \in [+0.025, +0.433]$ across 7 official waveforms; `Cyg X-1` warm corona collapses $\mu_{\max}$ by **`18.9×`**; `Draghis+ 2025` NuSTAR reflection has **`0.211` median multi-epoch spread** (`50%` $> 0.20$).

---

## 1. Front 1 — BH Recoil Reconciliation & Attack on the `A2`/`C1` Interference Doublet

### 1.1 Exact 25-Digit BH Recoil Reconciliation `[ANALYTIC / EXACT]`
Including the exact dipole recoil potential $\Phi_1^{\rm rec}(r) = \Phi_1^{\rm dir}(r) - r\int_0^\infty R_{a}(r')R_b(r')\,dr'$ independently reproduces `N2-2` and `N2-3` to all published digits and supplies the **exact** continuum drain coefficients for radial overtones `C1(422)` and `C1(522)`:

| Channel | $C_{\rm no\text{-}rec}$ (Wave-1 `N2-4`) | $C_{\rm rec}$ (Wave-2 Reconciled) | Recoil Factor | Exact $f_a^{\rm zero}/(\alpha M_{\rm Pl})$ | Impact on Wave-1 Kill-List |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **`A1`:** $2\|211\rangle \to \|100\rangle + \|k22\rangle$ | $4.51898\times 10^{-3}$ | **$2.99539\times 10^{-3}$** | $0.6628\times$ | $0.081134$ | **Boosts Kill #1 by $1.228\times$** ($\epsilon_{\rm thr} = 51.68\sqrt{\tilde{r}_+ F_{\rm rel}}\,\alpha^{3/2}$, $6.7\times\text{–}4{,}530\times > \epsilon_{\max}$) |
| **`A2(322)`:** $2\|211\rangle \to \|322\rangle + \text{BH}$ | $0.162810$ | **$0.066828$** | $0.4105\times$ | **$0.050097$** | Sign flip creates destructive zero |
| **`A2(422)`:** $2\|211\rangle \to \|422\rangle + \text{BH}$ | $0.040953$ | **$0.018616$** | $0.4546\times$ | **$0.053511$** | **Nonzero at `A2(322)` zero** (caps transparency lifetime!) |
| **`A2(522)`:** $2\|211\rangle \to \|522\rangle + \text{BH}$ | $0.017413$ | **$0.008215$** | $0.4718\times$ | **$0.054991$** | Adds to overtone leakage |
| **`C1(322)`:** $2\|322\rangle \to \|211\rangle + \|k33\rangle$ | $1.62577\times 10^{-2}$ | **$5.63570\times 10^{-3}$** | $0.3466\times$ | **$0.037667$** | Sign flip creates `\|322>` surge zero |
| **`C1(422)`:** $2\|422\rangle \to \|211\rangle + \|k33\rangle$ | — | **$8.37123\times 10^{-5}$** | — | $0.065906$ | Exact overtone drain (70× smaller than `C1(322)`, making `\|422>` pile up!) |
| **`C1(522)`:** $2\|522\rangle \to \|211\rangle + \|k33\rangle$ | — | **$6.05769\times 10^{-6}$** | — | $0.088939$ | Exact overtone drain |
| **Fock $K_{322;211}$** | $+0.0152154$ | **$-0.0282711$** | sign flip! | — | Flips $\partial \tilde{E}_k^{C1}/\partial\epsilon_{211}$ from $-0.06218$ to $+0.024794$; sets $\partial\tilde{E}_k^{C1}/\partial\epsilon_{322} = -0.099461$ |

### 1.2 Exact Relativistic Schwarzschild Green's Function for Recoil-Corrected `A2(322)` `[ANALYTIC / EXACT]`
Evaluating our exact Schwarzschild radial Klein–Gordon Green's function for **both** recoil-corrected gravity $S_G^{\rm rec}(r)$ and quartic $S_Q(r)$ at (i) fixed NR $E_s = -7/36$ and (ii) exact relativistic $E_s^{\rm rel}(\alpha) = -\frac{7}{36} - 0.24433\,\alpha^2$ reveals BOTH a massive non-monotonic rate distortion AND a **$+0.9\%$ to $+10.4\%$ upward drift of $f_a^{\rm zero}(\alpha)$**:

| $\alpha$ | $C_{A2}^{\rm rel}(E_s^{\rm NR})$ | Rel/NR ($E_s^{\rm NR}$) | $C_{A2}^{\rm rel}(E_s^{\rm rel})$ | **Rel/NR ($E_s^{\rm rel}$)** | $f_a^{\rm zero}(E_s^{\rm rel})/(\alpha M_{\rm Pl})$ | **Shift in $f_a^{\rm zero}$** |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.02 | 0.06980 | $1.044\times$ | 0.06958 | $1.041\times$ | 0.050114 | $+0.03\%$ |
| 0.05 | 0.08311 | $1.244\times$ | 0.08143 | $1.219\times$ | 0.050206 | $+0.22\%$ |
| **0.10** | 0.13411 | $2.007\times$ | **0.12252** | **$1.833\times$** | 0.050532 | **$+0.87\%$** |
| **0.15** | 0.22230 | $3.327\times$ | **0.17626** | **$2.638\times$** | 0.051073 | **$+1.95\%$** |
| **0.20** | 0.24108 | $3.607\times$ | **0.16186** | **$2.422\times$** | 0.051824 | **$+3.45\%$** |
| 0.25 | 0.15825 | $2.368\times$ | 0.09507 | $1.423\times$ | 0.052781 | $+5.36\%$ |
| **0.30** | 0.09321 | $1.395\times$ | **0.05009** | **$0.749\times$ (turnover!)** | 0.053937 | **$+7.67\%$** |
| **0.35** | 0.05809 | $0.869\times$ | **0.02710** | **$0.405\times$ ($2.5\times$ drop!)** | 0.055290 | **$+10.37\%$** |

### 1.3 Direct 5-Level ODE Attack on `N2-2`'s Transparency Peak & `|322>` Explosion `[SYNTHETIC BENCHMARK]`
Inspecting `seat-2/wave1_auger_rate_engine.py` (line 708) uncovered a concrete bug: `lam_ratio` was frozen at $\alpha_0$, ignoring the $-5.76\%$ BH mass extraction ($M_{\rm sat}/M_0 = 0.9424$) during $|211\rangle$ saturation, and radial overtones $\{|422\rangle, |522\rangle\}$ plus `B2(433)` were omitted. Integrating the full 5-level ODE ($\{|211\rangle, |322\rangle, |422\rangle, |522\rangle, |433\rangle\}$, $\alpha_0 = 0.10, a_{*,0} = 0.90$, exact `C1(422/522)`, dynamic $\alpha(t) = \alpha_0 M(t)$, and relativistic `1.833×` `A2`):

| Attack Configuration ($\alpha_0 = 0.10, a_{*,0} = 0.90$) | $\epsilon_{211,\rm end}$ | $\epsilon_{322,\rm pk}$ | $\epsilon_{422,\rm pk}$ | $t_{1/2}/\tau_{\rm sr}$ | $E_{\rm GW}/E_{\rm GW}^{\rm grav,NR}$ | Adversarial Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **Transparency Peak ($f_a = 0.050097\,\alpha_0 M_{\rm Pl}$):** `N2-2` frozen-$\alpha_0$ ($400\,\tau_{\rm sr}$) | 0.05770 | $1.7\times 10^{-83}$ | 0 | $\infty$ | $24.66\times$ | Frozen-$\alpha_0$ artifact |
| + Dynamic $\alpha(t)$ + overtones + rel `A2` ($1500\,\tau_{\rm sr}$) | **0.03909** | $1.2\times 10^{-4}$ | $2.9\times 10^{-75}$ | finite | $68.98\times$ | Self-detuned off zero by $-5.8\%$ |
| **Optimally Retuned to $\alpha_{\rm sat}$ ($f_a = 0.04721\,\alpha_0 M_{\rm Pl}$), $4000\,\tau_{\rm sr}$** | **0.00277** | $2.4\times 10^{-51}$ | **$7.00\times 10^{-4}$** | **$775.6$** | $49.79\times$ | **KILLS `$>10^6\times$ / $\infty$` claim by $1{,}000\times$!** Overtone `\|422>` drains cloud! |
| **`C1` `\|322>` Explosion ($f_a = 0.037667\,\alpha_0 M_{\rm Pl}$):** `N2-2` frozen-$\alpha_0$ | 0.00025 | **0.01961 ($38.3\times$)** | 0 | 1.46 | — | Frozen-$\alpha_0$ baseline |
| + Dynamic $\alpha(t)$ ONLY (at `N2-2`'s $0.03767\,\alpha_0 M_{\rm Pl}$) | 0.00028 | **0.01047 ($20.5\times$)** | 0 | **7.32** | — | **Dynamic $\alpha(t)$ cuts peak nearly in half!** |
| + Dynamic $\alpha(t)$ + overtones + `B2(433)` + rel `A2` (retuned to $\alpha_{\rm sat}$) | 0.00004 | **0.01989 ($38.9\times$)** | $1.2\times 10^{-4}$ | 0.98 | — | Qualitatively survives once retuned to $\alpha_{\rm sat}$! |

**Fine-Tuning & Population-Averaging Restriction:** Scanning $f_a/(\alpha_0 M_{\rm Pl}) \in [0.036, 0.064]$ with full physics shows the transparency peak shifts from $0.0501$ to **$0.0480\,\alpha_0 M_{\rm Pl}$** (`-4.2%`) with **`FWHM = 16.7%`**. Across a real astrophysical BH mass distribution (where $\alpha_{\rm sat} \propto M_{\rm BH}$ spans a factor of $2\text{–}10$), only a narrow $\sim 17\%$ slice of BH masses can sit inside the transparency peak for a single fixed axion $f_a$!

---

## 2. Front 2 — Direct Attack on `N2-3`'s Two World-First Mechanisms

### 2.1 Attack 2A — Astrophysical Kill of the Rydberg-Corona Crossover (`N2-CE-4`) `[ANALYTIC / EXACT]`
Integrating exact Kerr energy/angular-momentum extraction $dM/dJ = \omega_{322}(M)/2$ down to $\omega_{322} = 2\Omega_H(a_{*,f})$ from (a) Thorne extremality $a_{*,0} = 0.998$ and (b) realistic sequential spin-down after $|211\rangle$ ($a_{*,0} = \frac{4\alpha}{1+4\alpha^2}$), and comparing with `N2-3`'s nonlinear BdG threshold $\epsilon_{\rm cross}(\alpha) = 0.128 + 0.9071\,\alpha^2$:

| $\alpha_0$ | $\epsilon_{322,\max}^{\rm ext}$ ($a_0=0.998$) | $\epsilon_{322,\max}^{\rm seq}$ (after $\|211\rangle$) | $\epsilon_{\rm cross}(\alpha)$ (`N2-3` BdG) | Unreachable Ratio (Extremal) | Unreachable Ratio (Sequential) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.05 | 0.02314 | 0.00248 | 0.1303 | **$5.63\times$** | **$52.46\times$** |
| 0.10 | 0.04291 | 0.00971 | 0.1371 | **$3.19\times$** | **$14.12\times$** |
| 0.15 | 0.05962 | 0.02102 | 0.1484 | **$2.49\times$** | **$7.06\times$** |
| 0.20 | 0.07350 | 0.03544 | 0.1643 | **$2.24\times$** | **$4.64\times$** |
| **0.25** | **0.08475** | 0.05166 | **0.1847** | **$2.18\times$ (closest!)** | **$3.58\times$** |
| 0.30 | 0.09353 | 0.06823 | 0.2096 | **$2.24\times$** | **$3.07\times$** |
| 0.40 | 0.10418 | 0.09630 | 0.2731 | **$2.62\times$** | **$2.84\times$ (closest!)** |
| 0.50 | **0.10634 (max)** | 0.10634 | 0.3548 | **$3.34\times$** | **$3.34\times$** |

**Quartic Axion Loophole Slammed Shut:** Could an attractive axion quartic $-\eta_\lambda |\psi|^2$ pull $\epsilon_{\rm cross}$ down into the reachable regime? Exact contact overlaps yield $J_c(211,322) = 1.40810\times 10^{-4} > J_c(322,322) = 1.15129\times 10^{-4}$, so:
$$\left.\frac{\partial \tilde{E}_k^{\rm C1}}{\partial (\eta_\lambda \epsilon_{322})}\right|_{\rm quartic} = 2\left[J_c(211,322) - J_c(322,322)\right] = \mathbf{+5.1361\times 10^{-5} > 0}.$$
Attractive axions **widen** $E_k^{C1}$, pushing $\epsilon_{\rm cross}$ **even higher**! Furthermore, Auger `C1` caps $\epsilon_{322} \lesssim 0.005$ (and even `N2-2`'s `C1`-zero surge only reaches $0.0199 \ll 0.137$). **Verdict:** Strictly **unreachable** for single-BH superradiance; must be framed exclusively as an exact **nonlinear GPP PDE / heavy-boson-star threshold theorem**.

### 2.2 Attack 2B — Relativistic Kerr & Timescale Attack on `N2-3`'s `|433>` Krein Tongues (`N2-CE-5`) `[ANALYTIC / EXACT]`
1. **Extreme $|433\rangle$ Growth Timescale ($\Gamma_{433}^{\rm sr} \propto \alpha^{17}/r_g$, $C_{4,3} = 1.07646\times 10^{-10}$):**
   - $10\,M_\odot$: requires $\alpha \ge \mathbf{0.177}$ ($a_*=0.95$) or $\mathbf{0.225}$ (sequential after $|322\rangle$).
   - $10^6\,M_\odot$: requires $\alpha \ge \mathbf{0.387}$ ($a_*=0.95$) or $\mathbf{0.450}$ (sequential); at `N2-3`'s Table IV.3 benchmark $\alpha = 0.20$, $\tau_{\rm SR}(433) = \mathbf{1.55 \times 10^4\,t_{\rm Hubble}}$!
   - $10^9\,M_\odot$ (PTA): requires $\alpha \ge \mathbf{0.730}$; at `N2-3`'s $\alpha = 0.20$, $\tau_{\rm SR}(433) = \mathbf{1.55 \times 10^7\,t_{\rm Hubble}}$!
2. **Smooth Branch-Locked Exact Kerr Leaver Detuning ($a_* = 0.95$, residual $\le 10^{-12}$):**

| $\alpha$ | $(2E_{433} - E_{322})/\alpha^2\mu$ | $\epsilon_{\rm res}(n_2=8)$ (NR: $0.0193$) | $\epsilon_{\rm res}(n_2=9)$ | $\epsilon_{\rm res}(n_2=10)$ | Kerr Ceiling $\epsilon_{433,\max}$ | $n_2=8$ Reachable? |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.05 | $-0.006922$ | **0.0201** | $-0.0168$ | $-0.0433$ | 0.0153 | No (exceeds ceiling) |
| **0.20** | $-0.006602$ | **0.0280** ($+45\%$!) | $-0.0091$ | $-0.0357$ | 0.0545 | Shifted outside NR tongue |
| **0.30** | $-0.006177$ | **0.0385** ($2.0\times$!) | **0.0011 (NEW!)** | $-0.0256$ | 0.0752 | $n_2=9$ hits FIRST! |
| **0.40** | $-0.005559$ | **0.0537** ($2.8\times$!) | **0.0160** | $-0.0109$ | 0.0917 | $n_2=9$ hits FIRST! |
| **0.50** | $-0.004704$ | **0.0746** ($3.9\times$!) | 0.0365 | **0.0093 (NEW!)** | 0.1043 | $n_2=10$ hits FIRST! |
| 0.60 | $-0.003537$ | 0.1029 | 0.0643 | 0.0367 | 0.1131 | $n_2 \ge 11$ hit FIRST! |
| **0.70** | $-0.001928$ | **0.1416 (DEAD!)** | 0.1024 | 0.0744 | 0.1184 | **UNREACHABLE!** |

**Verdict:** `N2-3`'s fixed `n_2 = 8` location ($\epsilon = 0.0193$) and `12.6 nHz` PTA strain benchmark at $10^9\,M_\odot, \alpha=0.20$ are **killed** (at the required $\alpha \ge 0.73$, $n_2=8$ exceeds the Kerr mass ceiling, only $n_2 \ge 16$ remain, and $f_{\rm GW} \propto \alpha^3$ jumps $\sim 55\times$ to $\sim 700\,\text{nHz}$ outside PTA peak sensitivity!). **What genuinely survives:** a **relativistic Rydberg staircase $n_2(\alpha)$** for stellar-mass BHs (e.g., `n_2 = 9` at $\epsilon \in [0.001, 0.016]$ for $\alpha \in [0.30, 0.40]$), while $\epsilon = 0.0193$ remains a crisp NR 3D GPU recoil discriminator.

---

## 3. Front 3 — Kill of `N2-2`'s $\alpha = 0.30$ Total Re-Absorption & `[REAL]` Catalog Counterexamples

### 3.1 Exact 2D Kerr Leaver + Relativistic `A2` Stress Test of `N2-2`'s $\alpha \ge 0.25$ Re-Absorption (`N2-CE-6`) `[SYNTHETIC BENCHMARK]`
Building an exact 2D Kerr Leaver interpolator over $(\alpha, a_*) \in [0.22, 0.34] \times [0.68, 0.99]$ (every grid point residual $< 10^{-10}$) and coupling it to our exact shifted-$E_s$ relativistic `C_A2(rel)` (**`1.423×`** NR at $\alpha=0.25$, turning over to **`0.749×`** NR at $\alpha=0.30$!):

| Benchmark $(\alpha_0, a_{*,0})$ | Model | $\Gamma_{211,0}^{\rm sr}/\mu$ | $\epsilon_{211,\rm pk}$ | **$\epsilon_{211,\rm end}$ ($400\,\tau_{\rm sr}$)** | $a_{*,\rm end}$ | Total Re-Absorption? |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| **(0.25, 0.90)** | `N2-2` Detweiler + NR `A2` | $2.687\times 10^{-8}$ | 0.0513 | $1.06\times 10^{-6}$ | 0.7896 | No |
| | Exact Leaver + Rel `A2` (`1.42×`) | $6.012\times 10^{-8}$ | 0.0507 | **$5.84\times 10^{-4}$** | 0.7924 | **No** ($550\times$ larger cloud!) |
| **(0.30, 0.90)** | `N2-2` Detweiler + NR `A2` | $2.532\times 10^{-8}$ | 0.0183 | $1.44\times 10^{-7}$ | 0.8753 | App. `0.0000` in Table 5.1 |
| | **Exact Leaver + Rel `A2` (`0.75×`)** | **$9.515\times 10^{-8}$ ($3.76\times$!)** | 0.0174 | **$2.21\times 10^{-3}$** | 0.8755 | **KILLED ($15{,}300\times$ larger!)** |
| **(0.30, 0.99)** | `N2-2` Detweiler + NR `A2` | $1.009\times 10^{-7}$ | 0.0862 | **$8.80\times 10^{-66}$** | 0.8389 | **YES (artifact!)** |
| | Exact Leaver + NR `A2` | $1.787\times 10^{-7}$ | 0.0853 | $6.49\times 10^{-17}$ | 0.8686 | Weakened by $10^{49}\times$ |
| | **Exact Leaver + Rel `A2` (`0.75×`)** | **$1.787\times 10^{-7}$** | 0.0853 | **$9.99\times 10^{-4}$** | **0.8721** | **KILLED ($10^{62}\times$ reversal!)** |

**Lethal Finding:** `N2-2`'s $\alpha = 0.30$ total cloud re-absorption (`eps211_end = 0.0000`) was an **artifact of pairing spin-factored Detweiler (which underestimates $\Gamma_{211}^{\rm sr}$ by $1.8\times$–$3.8\times$) with non-relativistic `C_A2` (which overestimates the true relativistic `A2` rate at $\alpha = 0.30$ by $+33\%$)**! Under exact Kerr Leaver + exact relativistic `A2`, the cloud survives on the normal `A2+C1` power-law tail (`e211_end ~ 1–2e-3`) with zero catastrophic re-absorption!

### 3.2 Direct `[REAL]` Catalog Counterexamples on `N2-1`'s Verified `data/` Files (`N2-CE-9`, `N2-CE-10`)
1. **`[REAL]` `GWTC-1..6.0` (`lvk_gwtc_unified_bbh.csv`, `N = 340` BBHs) — 2G Hierarchical PISN-Gap Confounder:**
   - Events in the pair-instability mass gap ($m_1 \ge 50\,M_\odot$, `N = 68`): mean $\chi_{\rm eff} = +0.1156$, fraction with $\chi_{\rm eff} > 0.2$ is **`30.9%`** (21/68).
   - Events below the gap ($m_1 < 50\,M_\odot$, `N = 272`): mean $\chi_{\rm eff} = +0.0523$, fraction with $\chi_{\rm eff} > 0.2$ is **`8.1%`** (22/272).
   - **Statistical Significance:** **`3.82×` excess** of high-$\chi_{\rm eff}$ systems at $m_1 \ge 50\,M_\odot$ (**Fisher exact $p = 4.21\times 10^{-6}$**, odds ratio `5.07`, Mann–Whitney $U$ $p = 7.1\times 10^{-4}$). In brand-new **`GWTC-6.0`** alone (`N = 67`), **4 of the top 5** highest-$\chi_{\rm eff}$ events have $m_1 > 50\,M_\odot$ (`73.1, 52.8, 68.1, 69.9 M_sun`). Any positive mass-spin correlation (such as `Kou+ 2026`, `2609.02678`) is directly mimicked by **2G hierarchical mergers** born young at $a_{\rm 2G} \approx 0.69$!
2. **`[REAL]` `GW231123` Waveform Collapse (`IGWN-GWTC4p1-...PESummaryTable.hdf5`, 7 Official Waveforms):**
   - `SEOBNRv5PHM`: $m_1 = 133.38\,M_\odot$, $\chi_{\rm eff} = +0.433$, $a_f = 0.876$.
   - `IMRPhenomXPHM-SpinTaylor`: $m_1 = 149.30\,M_\odot$, **$\chi_{\rm eff} = +0.025$** (consistent with zero!), **$a_f = 0.702$** ($\Delta\chi_{\rm eff} = 0.408$, $\Delta a_f = 0.183$, $\Delta m_1 = 21.5\,M_\odot$ across the 7 official models!). Single-event `GW231123` exclusion bounds (`Caputo+ 2025`) are not robust without waveform marginalization.
3. **`[REAL]` `Draghis+ 2025` NuSTAR Reflection Multi-Epoch Dispersion (`245` Obs / `36` XRBs) & `Cyg X-1` Warm-Corona Collapse:**
   - Across all `24` XRBs with $\ge 3$ NuSTAR epochs: **median spin spread $\Delta a_* = 0.211$**, with **50% (12/24)** exceeding $\Delta a_* > 0.20$ (`GX 339-4`: `1.920`, `LMC X-3`: `1.860`, **`Cyg X-1` (34 epochs)**: `[0.36, 0.997]` spread `0.637`, median `0.885`; **`MAXI J1820+070` (19 epochs)**: NuSTAR median `0.954` contradicting CF `0.14 ± 0.09` by $\Delta a_* = 0.81$!).
   - Switching `Cyg X-1` from fiducial Zhao+ 2021 ($a_* > 0.9985$) to Zdziarski+ 2024 warm corona ($a_* \le 0.10$) collapses its upper exclusion mass $\mu_{\max,211}$ from $2.98\times 10^{-12}\,\text{eV}$ to $1.58\times 10^{-13}\,\text{eV}$ (**`18.9×` collapse**!), while `M33 X-7`'s mass revision ($15.65 \to 11.4\,M_\odot$) shifts $\mu_{\max,211}$ upward by $+37.3\%$.
4. **`[REAL]` `Gaia DR4` Dormant BH Binaries (`2612.04279`, `26` Systems):**
   - Even the tightest system, **`Gaia BH4`** ($M = 8.89\,M_\odot, P = 1.878\,\text{d}, e = 0.031, r_p = 0.0622\,\text{AU}$), has off-resonance periastron tidal ratio $\eta_{\rm peri}(\alpha=0.02) = 3.54\times 10^{-7}$ (direct tidal disruption $\eta_{\rm peri} \ge 0.01$ only for $\alpha \le 0.0036$); second tightest `Gaia BH22` ($r_p = 0.296\,\text{AU}$) gives $\alpha_{\rm tid} \le 0.0018$. Thus dormant Gaia DR4 BHs are clean against *non-resonant* tides (though resonant Bohr/hyperfine orbital crossings remain open, and spin is unmeasured for all 26 systems).

---

## 4. Front 4 — Formal Wave-2 Counterexample & Survival Gate Register (`N2-CE-1 .. N2-CE-10`)

Every Wave-2 deliverable from `N2-2`, `N2-3`, and `N2-1` MUST satisfy its assigned gate below before `N2-5` independent verification and `N2-6` blind 10-gate audit:

| ID | Target Seat | Verdict | Quantitative Failure / Survival Criterion | Mandatory Pass Gate |
| :--- | :--- | :--- | :--- | :--- |
| **`N2-CE-1`** | All | **LETHALLY KILLED** | Recoil-corrected `A1` threshold $\epsilon_{\rm thr} = 51.68\sqrt{\tilde{r}_+ F_{\rm rel}}\,\alpha^{3/2}$ exceeds $\epsilon_{\max}$ by $6.7\times\text{–}4{,}530\times$ ($\alpha\in[0.01,0.35]$). | 3D GPU `\|211>` runs MUST include exact Kerr $\Gamma_{100}^{\rm abs}$ and verify `A1` decays for $\epsilon \le 0.1$. |
| **`N2-CE-2`** | `N2-2` | **BUG FIXED + CAPPED** | Dynamic $\alpha(t)=\alpha_0 M(t)$ shifts transparency peak to $0.0480\,\alpha_0 M_{\rm Pl}$ (`FWHM=16.7%`) and cuts `\|322>` surge from $38.3\times$ to $20.5\times$ at `0.03767`; overtone `\|422>` caps optimal retuned $t_{1/2}$ at **$775.6\,\tau_{\rm sr}$** (kills `$>10^6\times$/$\infty$`). | Update `lam_ratio(t)` with dynamic $\alpha(t)$, include `{422, 522}` overtones, and report finite $t_{1/2}$ + population mass-averaging dilution. |
| **`N2-CE-3`** | `N2-2`, `N2-3` | **NR BROKEN ($2\text{–}3.6\times$)** | Relativistic shifted-$E_s$ `A2(rel)/NR` = `1.83×` ($\alpha=0.10$), `2.64×` ($0.15$), `2.42×` ($0.20$), `0.75×` ($0.30$), `0.41×` ($0.35$); $f_a^{\rm zero}$ shifts up to $+10.4\%$. | Phase diagrams at $\alpha \ge 0.10$ must embed relativistic Kerr/Schwarzschild `A2` + Leaver rates or quote explicit $2\text{–}3.6\times$ systematic bands. |
| **`N2-CE-4`** | `N2-3` | **ASTROPHYSICALLY KILLED** | Kerr `\|322>` ceiling $\le 0.1063$ misses $\epsilon_{\rm cross}(\alpha) = 0.128 + 0.907\alpha^2$ by $2.18\times\text{–}52.5\times$; attractive axion widens `C1` ($+5.14\times 10^{-5}$). | Classify Rydberg-Corona crossover strictly as a **nonlinear GPP PDE theorem**, NOT a single-BH astrophysical superradiance regime. |
| **`N2-CE-5`** | `N2-3` | **NR LOCATION & PTA KILLED** | `\|433>` growth needs $\alpha \ge 0.225$ ($10\,M_\odot$) / $0.730$ ($10^9\,M_\odot$); Kerr Leaver pushes `n_2=8` to $\epsilon=0.0385$ ($\alpha=0.30$) and unreachable $0.1416$ ($\alpha=0.70$). | Replace fixed `n_2=8` PTA benchmark with relativistic Kerr staircase $n_2(\alpha)$ (`n_2=9` at $\alpha\in[0.30,0.40]$ for stellar BHs); keep $\epsilon=0.0193$ as NR 3D GPU recoil test. |
| **`N2-CE-6`** | `N2-2` | **LETHALLY KILLED** | Exact 2D Kerr Leaver + relativistic `A2` (`0.75×` at $\alpha=0.30$) turns `eps211_end = 8.8e-66` into **`9.99e-4`** (`a0=0.99`) and `1.4e-7` into **`2.21e-3`** (`a0=0.90`). | Retract Detweiler $\alpha = 0.30$ total re-absorption claim; recompute all $\alpha \ge 0.20$ boundaries with exact Kerr Leaver + relativistic `A2`. |
| **`N2-CE-7`** | `N2-2` (GPU) | **MANDATORY GPU GATE** | Unpadded periodic (`-45.8%` $J$, `1.37e-2` $m=4$) & $R_{\rm trunc}=L$ (`+50.7%` $J$, `1.66e-2` $m=4$) destroy $L=1$ recoil cancellation vs Hockney–Eastwood (`-0.09%`, `9.26e-7`). | Pass Wave-1 Gates **G1** ($2N$-padded Hockney–Eastwood) & **G2** (pure `\|211>` null $N_{m\neq 1}/N < 10^{-10}$). |
| **`N2-CE-8`** | `N2-2` (GPU) | **CRITICAL PRE-RUN ALERT** | `N2-2`'s proposed $L = 40\,a_0$ ($R_{\rm max}=20\,a_0$) is **HALF** a `C1` wavelength ($\lambda=37.7\,a_0$) and fails Gate G4 with $>100\%$ reflection error ($8.6\times$ swing already at $R_{\rm max}=25\text{–}35\,a_0$!). | For 3D GPU `C1` tests, MUST expand box to $L \ge 100\text{–}120\,a_0$ ($R_{\rm max} \ge 50\text{–}60\,a_0, w_{\rm sponge} \ge 15\,a_0$) & check 2-box convergence $<10\%$; or test recoil cancellation first on `A1` ($\lambda = 8.89\,a_0$, fits cleanly in $L=40\,a_0$!). |
| **`N2-CE-9`** | `N2-1` / Pop | **CONFOUNDED (`[REAL]`)** | `GWTC-1..6.0` (`N=340`): $3.82\times$ excess of $\chi_{\rm eff}>0.2$ at $m_1\ge 50\,M_\odot$ ($p=4.21\times 10^{-6}$); `GW231123` spans $\chi_{\rm eff}\in[+0.025, +0.433]$ across 7 waveforms. | Any GWTC-6.0 population bound MUST include a 2G hierarchical PISN-gap mixture component and marginalize over `GW231123` waveform spread. |
| **`N2-CE-10`** | `N2-1` / Regge | **SYSTEMATICS-DOMINATED (`[REAL]`)** | `Cyg X-1` warm corona collapses $\mu_{\max}$ by $18.9\times$; `Draghis+2025` NuSTAR median spread $=0.211$ (`50%` $>0.20$); Eddington spin-up mimics `\|322>` cutoffs. | Report paired `[Fiducial]` vs `[Conservative Systematics]` Regge exclusion bands; do NOT claim BH spins distinguish Auger ON vs OFF (target isolated-BH CW GW searches). |

---

## 5. Provenance & SHA-256 Integrity Checksums

- **Wave-1 Preserved Untouched (Verified):**
  - `seat-4/wave1_blind_redteam.py`: verified untouched (SHA-256 recorded in `wave2_redteam_results.json`)
  - `seat-4/wave1_redteam_results.json`: verified untouched
  - `seat-4/wave1_blind_redteam.md`: verified untouched
- **Wave-2 New Deliverables:**
  - `seat-4/wave2_redteam_attack.py`
  - `seat-4/wave2_redteam_results.json` (`SHA-256: 787116e2b1f96899e6c09a8c91b23595f0e907bf2ef6bde790c40a43a2dfddc3`)
  - `seat-4/wave2_redteam_report.md`
