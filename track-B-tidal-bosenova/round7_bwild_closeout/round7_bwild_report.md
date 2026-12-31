# Track B-Wild — Final Surgical Round-7 Closeout Report (`W8-A/B/C/D`, `W10`, `W9`, `W11`)

**UTC Timestamp:** `2026-12-31T04:40:57Z`  
**Execution Environment:** `CPU-only, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2, ZERO GPU` | Total Wall Time: `777.99 s`  
**Audit Target:** Codex (`gpt-6.3-astra max`) Final Independent Referee Report (`codex_audit_legacy_all3_final_gpt63_astra_max_20261231.md`, §4 Track B-Wild `80 / 100`).  
**Preservation & Data-Driven Rendering:** All `3 / 3` `round6_bwild_closeout/` files (`all_3_round6_untouched = True`) and all `7 / 7` historical Round-5 files (`all_7_round5_untouched = True`) remain byte-for-byte untouched. Every table entry, narrative number, and gate verdict below is recomputed directly from `round7_bwild_results.json` and checked by an in-memory negative-control perturbation test.

---

## Executive Closeout Scorecard (Recomputed Directly from JSON Payload)

| Gate ID | Quantitative Criterion | Measured Result | Computed Status |
|---|---|---|---|
| **W8D_coupled_momentum_conservation** | Clean coupled KG Form 1 (+kappa*pi*By) < 1e-4 & >1000x below omitted-source error; Form 2 (canonical +dkappa*a*Ez) < 5e-4; empirical orders > 1.8; driven -S_ext*By residual < 1e-2 | Form1=3.87e-05 (vs no-kpiB 6.40e-01), p1=1.991; Form2=2.77e-04, p2=2.001; driven=7.18e-05 | **CLOSED** |
| **W8AB_stability_proof_and_13cyc_transient** | Convex-sum counterexample weight_sum != 1 verified (1.125); 13-cycle transient > 0 (+0.740% at 48, 0.25) reproduced and shrinks linearly as O(dt) (~2x per CFL halving) while 40-cycle returns negative | weight_sum=1.125; 13-cyc dE(0.25)=+0.7401%, dE(0.125)=+0.3742% (ratio 1.98x), dE(0.0625)=+0.1880% (ratio 1.99x), end dE=-0.0703% | **CLOSED** |
| **W8C_telescoping_energy_decomposition** | Telescoping channel sum matches total signed_rel_E_err to < 1e-12 across all 5 runs; isolated advection step <= 1e-13; unified KG wc=0 non-advection Ex-exchange share > 15% of total deficit | max_tele_err=2.89e-15, max_step_adv=+5.4e-19; KG wc=0: adv=-48.34%, Ex_exch=-23.37%, tot=-71.67% | **CLOSED** |
| **W10_192ppw_ladder_and_floor_withdrawal** | Full 6-pair ladder up through 192 ppw executed; fixed-CFL=0.25 enhancement decreases monotonically 96 -> 128 -> 144 -> 192 ppw while remaining > 200x; 192 ppw strong-field abs(dE) < 2% while weak-field deficit remains < -50% (fixed floor withdrawn) | ratio(96->192 ppw)=384.90x->215.90x (monotone_down=True, min=215.90x); 192ppw sE(1000)=-1.443%, sE(0)=-63.40% | **CLOSED** |
| **W9_W11_minor_reconciliations** | W9 separates final-window [102.77, 132.25] from earlier peak (237.92) & discloses 14.33 vs 23.27 as qualitative Euler agreement; W11 restricts 0.00% plasma overlap to vacuum slab and discloses 68.04%-68.06% plasma overlap in tapered alpha=125 | W9 final=[102.77, 132.25], w0_96=237.92, Euler=14.33 vs 23.27; W11 vac_plasma=0.00%, a125_plasma=[68.04%, 68.06%] | **CLOSED** |
| **Preservation_10_of_10_untouched** | All 3 round6_bwild_closeout/ files AND all 7 historical Round-5 files retain byte-identical SHA-256 hashes | Round-6 3/3 untouched=True, Round-5 7/7 untouched=True | **CLOSED** |

**Aggregate Gate Summary:** `6 / 6` gates closed (`all_gates_closed = True`).

---

## 1. Major `W8-D` — Exact Coupled EM + Fluid + Klein–Gordon Longitudinal Momentum Conservation

### 1.1 Complete Continuum Momentum Laws (Fixing Round-6's Omitted $+\kappa\pi B_y$ Term)

With coupling Lagrangian density $\mathcal{L}_{\rm int} = +\kappa(\xi)\,a\,E_z$ ($\partial_\tau E_z = \partial_\xi B_y + N v_z - \kappa\pi$, $\partial_\tau\pi = \partial_\xi^2 a - a + \kappa E_z$), differentiating $g_x = E_y B_z - E_z B_y$ gives $\partial_\tau g_x \supset +\kappa\pi B_y$. Two equivalent exact continuum momentum conservation laws hold on a sponge-free interior $[\xi_L, \xi_R]$:

1. **Form 1 — EM + Fluid Momentum with Explicit KG Exchange Source ($+\kappa\pi B_y$):**
   $$\partial_\tau (g_x + N p_x) + \partial_\xi \big(T^{\rm EM}_{xx} + N p_x v_x\big) = -N_0 E_x - \tilde{\omega}_c N v_y - \gamma_d N p_x + \kappa(\xi)\,\pi\,B_y.$$
2. **Form 2 — Combined Canonical EM + Fluid + KG Momentum (Noether Identity with $D_z = E_z + \kappa a$):**
   Using $\kappa\pi B_y - \kappa E_z\partial_\xi a = \partial_\tau(\kappa a B_y) - \partial_\xi(\kappa a E_z) + (\partial_\xi\kappa)a E_z$, adding the Klein–Gordon balance $\partial_\tau(-\pi\partial_\xi a) + \partial_\xi[\tfrac{1}{2}(\pi^2 + (\partial_\xi a)^2 - a^2)] = -\kappa E_z\partial_\xi a$ cancels all internal exchange terms, leaving only the explicit Noether spatial-inhomogeneity force $+(\partial_\xi\kappa)a E_z$:
   $$\partial_\tau \big(E_y B_z - (E_z + \kappa a)B_y + N p_x - \pi\partial_\xi a\big) + \partial_\xi \big(T^{\rm EM}_{xx} + N p_x v_x + T^{\rm ax}_{xx} + \kappa a E_z\big) = -N_0 E_x - \tilde{\omega}_c N v_y - \gamma_d N p_x + (\partial_\xi\kappa)\,a\,E_z.$$
3. **Driven External-Source Form (`driven_mobile`):** Replacing $-\kappa\pi$ by $+S_{z,\rm ext}$ gives $\partial_\tau(g_x + N p_x) + \partial_\xi(T^{\rm EM}_{xx} + N p_x v_x) = -N_0 E_x - \tilde{\omega}_c N v_y - \gamma_d N p_x - S_{z,\rm ext} B_y$.

### 1.2 Numerical Convergence Verification (Smooth Asymmetric Coupled KG, Flagship `sc_kg_mobile`, and `driven_mobile`)

| Test System (`wc=1000`, `CFL=0.25`) | `ppw` | Signed $\delta E$ | Form 1 (WITH $+\kappa\pi B_y$) | Form 1 (OMITTING $+\kappa\pi B_y$) | Form 2 (Canonical EM+Fl+KG) | $\int\kappa\pi B_y\,d\xi d\tau$ | $\int(\partial_\xi\kappa)a E_z\,d\xi d\tau$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `clean_coupled_kg` (`12 cyc`) | `48` | `-3.071e-04` | **`-2.704e-04`** | `-6.415e-01` | **`-1.971e-03`** | `-3.296e+01` | `-6.526e-01` |
| `clean_coupled_kg` (`12 cyc`) | `96` | `-7.424e-05` | **`-6.861e-05`** | `-6.401e-01` | **`-4.927e-04`** | `-3.320e+01` | `-6.392e-01` |
| `clean_coupled_kg` (`12 cyc`) | `128` | `-4.078e-05` | **`-3.869e-05`** | `-6.399e-01` | **`-2.770e-04`** | `-3.323e+01` | `-6.375e-01` |
| `sc_kg_mobile` (`40 cyc`) | `48` | `-2.062e-02` | **`-2.374e-02`** | `-9.107e-03` | **`-3.318e-02`** | `+2.050e+02` | `+1.538e+01` |
| `sc_kg_mobile` (`40 cyc`) | `96` | `-1.374e-02` | **`-4.601e-03`** | `-2.720e-02` | **`-6.747e-03`** | `-4.867e+02` | `+3.149e+01` |
| `sc_kg_mobile` (`40 cyc`) | `128` | `-1.241e-02` | **`-3.718e-03`** | `-2.075e-02` | **`-5.524e-03`** | `-2.437e+02` | `+1.851e+02` |

**Clean Coupled KG Empirical Convergence Orders:** Form 1 (`+kappa*pi*By`): `p = 1.978, 1.991` (omitting `+kappa*pi*By` leaves a persistent `63.99%` $O(1)$ error); Form 2 (combined canonical EM+fluid+KG): `p = 2.000, 2.001`.

**Driven-Source Momentum Balance (`clean_driven_mobile`, $\alpha_{\rm bar}=4, \rho_D=0.25, \tilde{\omega}_c=1000, \gamma_d=0.005$):**

| Driven Check (`12 cyc`) | `ppw` | Energy Balance vs $\int S_{z,\rm ext} E_z$ | Momentum Residual (WITH $-S_{z,\rm ext} B_y$) | Momentum Residual (OMITTING $-S_{z,\rm ext} B_y$) |
|---|---:|---:|---:|---:|
| `clean_driven_mobile` | `48` | `+2.925e-04` | **`-2.871e-04`** | `-9.130e-02` |
| `clean_driven_mobile` | `96` | `+9.907e-05` | **`-7.179e-05`** | `-9.095e-02` |

**Explicit Archival Conservation Disclosure:** Historical Round-6 200-cycle driven hysteresis records stored `conservation = null` (`all_r6_hysteresis_conservation_null = True`); coupled momentum residuals are explicitly computed and archived here for both `sc_kg_mobile` (including all 12 runs of the `W10` ladder below) and the driven-source check above.

---

## 2. Major `W8-A / W8-B` — Repaired Stability Analysis & 13-Cycle Positive Transient Counterexample

### 2.1 Retraction of Invalid Convex-Combination Proof & Exact Replacement Statements

Round-6's claim that the 1D Rusanov cell update $U_j^{\rm adv} = w_{j,-}U_{j-1} + w_{j,0}U_j + w_{j,+}U_{j+1}$ is a local cell-wise convex combination is **withdrawn**: the row sum is $w_{j,-} + w_{j,0} + w_{j,+} = 1 + \frac{\lambda}{2}(v_{j-1} - v_{j+1})$, which equals **`1.1250 != 1`** for Codex's counterexample $v_{j-1}=+0.50, v_{j+1}=-0.50, \lambda=0.25$. We replace it strictly with two exact, narrowly scoped statements:

1. **Linear Boris-Leapfrog Oscillator Stability:** For small longitudinal oscillations ($\dot{p}_x = -E_x$, $\dot{E}_x = \omega_p^2 p_x$), Boris-first leapfrog satisfies $(z - 1)^2 + (\omega_p\Delta\tau)^2 z = 0$, giving $|z| = 1$ for all $\omega_p\Delta\tau < 2$ (eliminating Round-5's forward-Euler secular amplification $|z|^2 = 1 + \omega_p^2\Delta\tau^2 > 1$).
2. **Exact Isolated Rusanov Advection Substep Dissipation (NOT a Full-System Monotone Theorem):** Under $\lambda\max_k a_{k+1/2} \le 1$, every weight $w_{j,-}, w_{j,0}, w_{j,+} \ge 0$. Because $u_{\rm fl}(U) = \sqrt{N^2 + |\mathbf{M}|^2} - N$ (and non-relativistically $|\mathbf{M}|^2/(2N)$) is positively 1-homogeneous and subadditive on $N \ge 0$,
   $$u_{\rm fl}(U_j^{\rm adv}) \le w_{j,-} u_{\rm fl}(U_{j-1}) + w_{j,0} u_{\rm fl}(U_j) + w_{j,+} u_{\rm fl}(U_{j+1}).$$
   Summing over $j = i_L, \dots, i_R - 1$ uses the **exact column-sum identity** $w_{k-1,+} + w_{k,0} + w_{k+1,-} = 1$ for every interior cell $k$, yielding the exact isolated-substep dissipation inequality
   $$\sum_{j=i_L}^{i_R-1} \big(u_{\rm fl}(U_j^{\rm adv}) - u_{\rm fl}(U_j)\big) + \lambda\big(F_{E,\rm fl,i_R-1/2} - F_{E,\rm fl,i_L-1/2}\big) \le 0.$$
   **Explicit Scope Limit:** This inequality governs ONLY the isolated Rusanov advection substep; it does **NOT** establish global nonlinear monotone energy decay of the full coupled split algorithm (Yee EM + Boris + Rusanov + KG + damping).

### 2.2 Explicit Verification of Codex's 13-Cycle Positive Transient Counterexample (`W8-A`)

| Unforced Strong-Field Run (`alpha=8, wc=1000, E0=3.0`) | `ppw` | `CFL` | **Cycle-13 $\delta E$** | Peak Positive $\delta E$ (Cycle) | Terminal 40-Cyc $\delta E$ | Cycle-13 Channel Attribution (`trEM` / `adv` / `Ex_B`) |
|---|---:|---:|---:|---:|---:|---|
| `unforced_mobile` | `48` | `0.2500` | **`+0.740128%`** | `+0.7401%` (cyc `13`) | `-0.07026%` | `+0.740%` / `-0.000%` / `-0.000%` |
| `unforced_mobile` | `48` | `0.1250` | **`+0.374171%`** | `+0.3742%` (cyc `13`) | `-0.01801%` | — |
| `unforced_mobile` | `48` | `0.0625` | **`+0.187953%`** | `+0.1880%` (cyc `13`) | `-0.00495%` | — |
| `unforced_mobile` | `96` | `0.2500` | **`+0.368044%`** | `+0.3680%` (cyc `13`) | `-0.01785%` | — |

**Physical Interpretation (`W8-A`):** At `48 ppw, CFL=0.25`, cycle 13 reproduces Codex's exact positive transient **`+0.740128%`** (defeating any claim of monotone-nonincreasing total energy). Substep telemetry confirms that `100.05%` of this transient resides in transverse Yee EM-fluid time-staggering during peak slab reflection, and halving `CFL` (`0.25 -> 0.125 -> 0.0625`) shrinks the cycle-13 positive excursion linearly at first order $O(\Delta\tau)$ — characteristic of Lie–Trotter operator splitting between transverse EM and fluid updates (`+0.7401% -> +0.3742% -> +0.1880%`, reduction factors `1.98x` and `1.99x`) — reaching `-0.07026%` by cycle `40` with zero secular Euler blowup.

---

## 3. Major `W8-C` — Exact 4-Channel Telescoping Substep Energy-Deficit Decomposition

We instrument every operator substep so that the four physical channels plus Boris-rotation roundoff sum identically to the terminal signed energy residual (`|sum - signed_rel_E_err| < 1e-12`):

| Instrumented Run (`CFL=0.25`) | Total Signed $\delta E$ | **Ch.1: Rusanov Advection** | **Ch.2: Electrostatic $E_x$ Exchange** | Ch.3: Transverse EM-Fl | Ch.4: KG-EM Coupling | Telescoping Err | Max Step $\Delta E_{\rm adv}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `unforced_wc0_E0.8_48` | **`-9.182%`** | **`-6.315%`** (`68.8%`) | **`-2.810%`** (`30.6%`) | `-0.057%` | `+0.000%` | `1.471e-15` | `+5.361e-19` |
| `unforced_wc0_E3.0_48` | **`-45.625%`** | **`-32.693%`** (`71.7%`) | **`-12.885%`** (`28.2%`) | `-0.047%` | `+0.000%` | `1.943e-15` | `+7.659e-22` |
| `unforced_wc0_E3.0_96` | **`-40.620%`** | **`-30.271%`** (`74.5%`) | **`-10.336%`** (`25.4%`) | `-0.013%` | `+0.000%` | `1.110e-15` | `+4.132e-20` |
| `sc_kg_mobile_wc0_48` | **`-71.671%`** | **`-48.344%`** (`67.5%`) | **`-23.374%`** (`32.6%`) | `+0.072%` | `-0.025%` | `2.887e-15` | `+0.000e+00` |
| `sc_kg_mobile_wc1000_48` | **`-2.486%`** | **`-2.452%`** (`98.6%`) | **`+0.000%`** (`-0.0%`) | `-0.012%` | `-0.023%` | `2.692e-15` | `+0.000e+00` |

**Honest Deficit Attribution (`W8-C`):** We stop attributing the entire weak-field energy deficit to Rusanov advection shock dissipation. In unified KG `wc=0` (`48 ppw, CFL=0.25`), Rusanov momentum/density advection accounts for **`-48.344%`** (`67.5%` of total `-71.671%`), while the remaining **`-23.374%`** (`32.6%`) arises from the **charge-conserving electrostatic update $E_x^{n+1} = E_x^n + \Delta\tau F_N$**, where the Rusanov density-diffusion term $-\frac{1}{2}a\Delta N$ required for exact Gauss preservation acts as electrostatic dissipation ($\approx -\int a(\partial_\xi E_x)^2 d\xi \le 0$) across steep unmagnetized wave-breaking spikes. Transverse EM-fluid (`+0.072%`) and KG coupling (`-0.025%`) remain minor, and isolated advection satisfies $\Delta E_{\rm adv}^{(n)} \le 0$ at every step (`max_step = +0.000e+00`).

---

## 4. Major `W10` — Extended High-Resolution `sc_kg_mobile` Ladder up through `192 ppw` & Complete Withdrawal of Fixed Enhancement Floor

Boris-first `symplectic` `sc_kg_mobile` (`alpha_bar = 16, rho_D = 1.5, gamma_d = 0, 140` cycles, `44 lam` vacuum probe) extended cleanly up to **`192 ppw`** (`Nx = 12,288`), with complete signed energy residuals (including $F_{E,\rm fl}$) and coupled momentum residuals (Form 1 with $+\kappa\pi B_y$):

| `ppw` | `CFL` | Weak-Field $\eta_O(0)$ | Strong-Field $\eta_O(1000)$ | Unrounded Ratio $\eta_O(1000)/\eta_O(0)$ | Signed $\delta E(1000)$ | Signed $\delta E(0)$ | Coupled Mom. Err (`wc=1000`, Form 1) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `48` | `0.250` | `0.01961%` | **`16.3539%`** | **`834.154x`** | `-2.486%` | `-71.67%` | `+6.407e-03` |
| `96` | `0.250` | `0.04535%` | **`17.4562%`** | **`384.898x`** | `-1.823%` | `-64.04%` | `+1.597e-03` |
| `128` | `0.250` | `0.06063%` | **`18.1118%`** | **`298.709x`** | `-1.549%` | `-65.09%` | `+9.679e-04` |
| `128` | `0.125` | `0.06571%` | **`20.8677%`** | **`317.594x`** | `-1.743%` | `-62.71%` | `+1.106e-03` |
| `144` | `0.250` | `0.07804%` | **`18.3873%`** | **`235.618x`** | `-1.323%` | `-64.92%` | `+2.540e-04` |
| `192` | `0.250` | `0.10856%` | **`23.4386%`** | **`215.898x`** | `-1.443%` | `-63.40%` | `-7.172e-04` |

**Explicit Complete Withdrawal of Any Fixed Enhancement Floor or Narrow Converged Numerator Interval (`W10`):**
- **Monotonic Downward Refinement Trend:** At fixed `CFL=0.25`, refining from `96 ppw` to `192 ppw` changes the unrounded enhancement ratio from **`384.898x`** to **`215.898x`** (**`-43.91%`**), driven by steady growth of the under-resolved weak-field denominator (`0.04535% -> 0.10856%`) whose signed energy deficit remains severe (`-63.40%` at `192 ppw`).
- **Numerator Spread & Strong-Field Convergence:** Meanwhile, strong-field $\eta_O(1000)$ spans `16.3539% – 23.4386%` across the 6 configurations (reaching `23.4386%` at `192 ppw`, compared to Round-6's `20.006%` symplectic sample ceiling under chaotic finite-duration variation), while its signed energy residual reaches **`-1.443%`** at `192 ppw`.
- **Defensible Qualitative Statement:** We **completely withdraw** all fixed numerical floor claims (`>= 385x`, `>= 384.90x`) and narrow converged numerator intervals. The evidence establishes **substantial qualitative strong-field magnetic enhancement** (remaining `> 200x` across every tested grid up to `192 ppw`, specifically `215.898x` minimum across the ladder, while decreasing with grid refinement because unmagnetized cold-fluid wave-breaking remains under-resolved at `-63.40%` energy deficit) — **explicitly NOT a grid-converged numerical floor**. Quantitative unmagnetized floor determination requires kinetic PIC.

---

## 5. Minors `W9` & `W11` — Exact Hysteresis Window & Plasma-Sponge Overlap Precision Fixes

### 5.1 Minor `W9` — Exact 4-Window Hysteresis Table & Qualitative Euler Agreement

| Round-6 Untouched Run (`scheme, ppw, CFL, wc`) | Window 1 (`0–50` cyc) | Window 2 (`50–100` cyc) | Window 3 (`100–150` cyc) | **Final Window (`150–200` cyc)** | Screened (`150–200` cyc) | Final Contrast |
|---|---:|---:|---:|---:|---:|---:|
| `symplectic, ppw=48, CFL=0.250, wc=1000.0` | `1.851e+02` | `1.157e+02` | `1.409e+02` | **`1.256e+02`** | `7.890e-10` | `1.591e+11` |
| `symplectic, ppw=48, CFL=0.250, wc=0.0` | `1.649e-01` | `1.290e-01` | `3.684e-02` | **`6.182e-02`** | `8.043e-08` | `7.686e+05` |
| `symplectic, ppw=48, CFL=0.250, wc=inf` | `2.918e+02` | `1.184e+02` | `1.270e+02` | **`1.276e+02`** | `7.890e-10` | `1.618e+11` |
| `symplectic, ppw=48, CFL=0.125, wc=1000.0` | `2.498e+02` | `1.432e+02` | `1.153e+02` | **`1.028e+02`** | `1.018e-09` | `1.009e+11` |
| `symplectic, ppw=48, CFL=0.125, wc=0.0` | `1.651e-01` | `1.523e-01` | `1.285e-01` | **`4.295e-02`** | `8.410e-08` | `5.107e+05` |
| `symplectic, ppw=96, CFL=0.250, wc=1000.0` | `2.379e+02` | `1.372e+02` | `1.156e+02` | **`1.322e+02`** | `2.515e-10` | `5.259e+11` |
| `symplectic, ppw=96, CFL=0.250, wc=0.0` | `4.283e-01` | `3.015e-01` | `2.470e-01` | **`2.307e-01`** | `2.397e-09` | `9.624e+07` |
| `symplectic, ppw=96, CFL=0.250, wc=inf` | `2.554e+02` | `1.352e+02` | `1.249e+02` | **`1.318e+02`** | `2.515e-10` | `5.240e+11` |
| `r5_euler, ppw=96, CFL=0.250, wc=0.0` | `8.032e-03` | `4.863e-03` | `8.361e-03` | **`1.413e-02`** | `9.863e-04` | `1.433e+01` |

- **Window-Range Precision Fix:** The strong-field `symplectic` interval **`[102.77, 132.25]`** applies strictly to the **final 50-cycle hold window (`150–200` cyc)**; earlier hold windows are substantially larger (reaching **`237.92`** in window `0–50` at `96 ppw`, and `249.77` overall).
- **Qualitative Euler Suppression Fix:** At `96 ppw, wc=0`, the Round-6 legacy-Euler author contrast (`14.3273`) and the historical independent Euler verifier contrast (`23.2738`) show **qualitative Euler suppression agreement** (both collapsed by $\sim 10^{10}\times$ below `wc=1000`), NOT exact numerical reproduction. Under Boris-first `symplectic`, `96 ppw, wc=0` suppresses upper-branch flux by **`99.82555%`** while keeping the screened lower branch genuinely evanescent.

### 5.2 Minor `W11` — Exact Plasma-Sponge Overlap Separation (Vacuum Slab vs Tapered $\alpha=125$)

| Geometry | `ppw` | Squared Drive Inside `[0, 8] lam` Sponge | **Squared Plasma ($\int\alpha^2 d\xi$) Inside `[0, 8] lam` Sponge** | Epistemic Status for Pure Wall Reflection |
|---|---:|---:|---:|---|
| `vacuum_buffered_slab (alpha=16)` | `48` | **`0.0000%`** | **`0.0000%`** | **STRICTLY UNCONFOUNDED** (primary reflection evidence) |
| `vacuum_buffered_slab (alpha=16)` | `96` | **`0.0000%`** | **`0.0000%`** | **STRICTLY UNCONFOUNDED** (primary reflection evidence) |
| `vacuum_buffered_slab (alpha=16)` | `128` | **`0.0000%`** | **`0.0000%`** | **STRICTLY UNCONFOUNDED** (primary reflection evidence) |
| `tapered_alpha125 (b3_xi11)` | `64` | `0.0000%` | **`68.0397%`** | Zero drive overlap ONLY; plasma tail damped inside sponge |
| `tapered_alpha125 (b3_xi11)` | `96` | `0.0000%` | **`68.0549%`** | Zero drive overlap ONLY; plasma tail damped inside sponge |
| `tapered_alpha125 (b3_xi11)` | `128` | `0.0000%` | **`68.0625%`** | Zero drive overlap ONLY; plasma tail damped inside sponge |

**Explicit Scope Restriction (`W11`):** The `"0.00% plasma-sponge overlap"` claim is restricted **strictly to the vacuum-buffered slab** (`drive = 0.00%`, `plasma = 0.00%`). Because the tapered $\alpha=125$ profile retains **`68.04%–68.06%`** of $\int\alpha^2 d\xi$ inside the switched `[0, 8] lam` sponge (with only the drive zeroed there), our clean pure-reflection conclusion rests exclusively on the vacuum-buffered slab experiment.

---

## 6. Negative-Control Data-Driven Check & Untouched Preservation Receipts (`10 / 10` SHA-256)

- **In-Memory Negative Control (Addressing Codex §5.2):** Perturbing deep-copied JSON inputs in memory (`192 ppw` ratio $\to 50\times$, `Form 1` coupled momentum residual $\to +0.95$, telescoping error $\to 0.25$) flips the re-rendered gate count from `6/6` (`all_gates_closed = True`) to **`3/6`** (`all_gates_closed = False`, text changed = `True`), directly verifying data-driven synchronization without touching disk.

| Untouched Prior File | Verified 64-Hex SHA-256 | Byte-Identical |
|---|---|---|
| `round6_bwild_closeout/round6_bwild_upgrade.py` | `1d8d8e3cccf855ce9c6dc5b1db706e7eba443561d25706ad1a7c2817f4f5184a` | `True` |
| `round6_bwild_closeout/round6_bwild_results.json` | `4c6c4964c92d0b53fdedc3610f96223b85c83bf30a865114d75031430899c1a6` | `True` |
| `round6_bwild_closeout/round6_bwild_report.md` | `dcecb54e0bfdff64796a7fd2254349fd90274b82b1b63ce394ccb2345fe8df4c` | `True` |
| `seat-3/round5_plasma_closure.py` | `4c3be770dbd7e751fdceb88aa6d61d848b41431fac07284a402f92a148700f51` | `True` |
| `seat-3/round5_plasma_results.json` | `c76bcfee1a66385f24144e53b3c922e7939314b5d06a602c35b580c8d8a50ca4` | `True` |
| `seat-3/round5_plasma_report.md` | `dedc67329dbaf952ac97e7e9070f6ac68f5d8c94afdb4a392880f8622f79389b` | `True` |
| `seat-1/bwild_verifier/round5_bc_factorial.py` | `ed828c8c2a9952b34949ccf5c697fcf2723611ba413007b984d9f688b6bbe956` | `True` |
| `seat-1/bwild_verifier/round5_bc_factorial.json` | `5c3476fc0b2537dffb14cd8ecd7423af98a0e6f1a7dce0800a215f46633fc86b` | `True` |
| `seat-1/bwild_verifier/round5_phase2_b3_results.json` | `2f64666af0104998eb55dd815466ecd34908c7d8a0390765d6d2f2640a55b77b` | `True` |
| `seat-1/round5_regime_correction.json` | `5108cbb297d0341ebeef9ace5dba8bc71428087676128bfd16e794836ab4fce3` | `True` |
