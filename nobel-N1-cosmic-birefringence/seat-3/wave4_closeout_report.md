# Seat N1-3 (Wild-Brain) — Wave 4 Surgical Closeout Report

- **Seat:** N1-3 (Internal Wild-Brain)
- **Scope:** Additive Wave 4 closeout addressing Codex Round 2 (`gpt-6.3-astra max`, 69/100) Blockers **#4b** (Theorem 1 & Theorem 2A necessity repairs + exact basis), **#6** (model-conditional exploratory scoping + exact `36 / 72 / 126` family counts), **§5.2** (zero transcription drift via programmatic JSON rendering fixing all 4 reported mismatches), and **§7** (accurate attribution to Erler et al. 2019, `arXiv:1809.06446`).
- **UTC Timestamp:** `2026-12-30T23:40:14Z` | **Runtime:** `23.2 s` (`CPU-only`, `OMP=MKL=OPENBLAS=NUMEXPR=2`, `RAM < 2 GB`).
- **Immutability Guarantee:** All Wave 1 (`wave1_*`), Wave 2 (`wave2_*`), and Wave 3 (`wave3_*`) files remain byte-for-byte untouched.
- **Zero-Drift Guarantee:** Every table cell and number below is rendered programmatically from `seat-3/wave4_closeout_results.json` (strict RFC-8259) and verified by automated row-specific checks.

---

## Executive Summary of Wave 4 Repairs

1. **Blocker #4b — Theorem 1 (Wilson-Loop Holonomy $\Phi^{(2)}_{ijk}$):** Removed all disproved necessity claims. Verified Codex Round 2's 3-channel counterexample ($P_1 = zC + rC - A - B + N$, $P_2 = zC + A$, $P_3 = zC + B$, $r=0.5$): $\mathbb{E}[C^* D_1] = 0.5 \neq 0$, strictly PD coherence matrices across all `1001` angles ($\min\lambda = 1.000000 > 0$), yet $\max|W_{123}(\beta) - 1/4| = 3.334e-16$ and $\max|\Phi^{(2)}(\beta)| = 3.181e-15^\circ$. Restated vanishing population CMB–foreground coherence ($\mathbb{E}[C^* D_a] = 0$) and matched edge weights strictly as **sufficient** conditions.
2. **Blocker #4b & §7 — Theorem 2A (Constrained Acoustic-Harmonic GLS Filter):** Locked the exact implemented five-mode space verbatim everywhere as $\mathcal{S}_5 = \operatorname{span}\{1, x^{-0.42}, x^{-1}, x, x^{-0.42}\ln x\}$ ($x = \ell/600$ for Planck/Eskilt, $x = \ell/1500$ for ACT). Removed the disproved necessity claim on the filter nullspace: verified Codex Round 2's out-of-span zero-response function $g_{\rm null}(x) = x^3 - (\mathbf{w}^T \mathbf{x}^3 / \mathbf{w}^T \mathbf{x}^2) x^2$ has augmented design rank `6` ($\dim\ker\mathbf{w}^T = 71 > 5 = \dim\mathcal{S}_5$) yet response `+2.113e-18 rad`. Restated strictly as the sufficient guarantee $\mathbf{g} \in \mathcal{S}_5 \implies \mathbf{w}_{\rm ac}^T \mathbf{g} = 0$. Credited **Erler et al. (2019, `arXiv:1809.06446`)** accurately for the constrained matched-filter literature.
3. **Blocker #6 — Exploratory Inference Scoping & Exact `36 / 72 / 126` Family Counts:** Standardized all HiLLiPoP Wilson-loop family counts to exact **`36 / 72 / 126`** tests (plus combined `252`-test cross-weighting and `18`-test Peak-1 odd/even diagnostics), framed ALL Wilson-loop and odd/even null simulations strictly as **exploratory, model-conditional, family-specific empirical diagnostics** (explicitly stating the 9-tap FIR mask approximation $r_2 = -0.0525$, $r_4 = -0.0269$, calibration/validation range overlap `[50, 1500)` vs `[850, 1150)`, and omitted ACT low-$\ell$/aggregate & local `100A TB-EB` variants), and maintained full withdrawal of experiment-wide exact significance claims.
4. **§5.2 — Zero Transcription Drift (All 4 Wave-3 Mismatches Fixed Programmatically):**
   - $x^{-2}$ leakage under $\mathcal{S}_5$: **`+0.853138°`** per unit $D_\ell$ (Wave-3 report erroneously printed `-0.000516°`).
   - $x^3$ leakage under $\mathcal{S}_5$: **`-0.096897°`** per unit $D_\ell$ (Wave-3 report erroneously printed `-0.070671°`).
   - $\ln^2(x)$ leakage under $\mathcal{S}_5$: **`+0.005733°`** per unit $D_\ell$ (Wave-3 report erroneously printed `+0.011056°`).
   - HiLLiPoP `143Ax143B` unfiltered even/odd peaks: **`+0.59851° ± 0.08785°`** / **`+0.42049° ± 0.13142°`** (Wave-3 report erroneously printed `+0.0680° / -0.0445°`; all 6 rows now generated directly from JSON).

---

## Section 1 (Blocker #4b): Corrected Theorem 1 (Wilson-Loop Holonomy — Sufficiency Only)

### 1.1 Standardized Sign Convention

Define $P_i(\ell,m) \equiv E_i(\ell,m) + i B_i(\ell,m)$ (COSMO positive-$EB$ rotation: $P_i' = e^{+2i(\alpha_i+\beta)}P_i$) and:
$$H_{ij}(\ell) \equiv \mathbb{E}[P_i^* P_j] = (C_\ell^{E_i E_j} + C_\ell^{B_i B_j}) + i(C_\ell^{E_i B_j} - C_\ell^{E_j B_i}), \qquad W_{ijk} \equiv H_{ij} H_{jk} H_{ki}, \qquad \Phi^{(2)}_{ijk} \equiv \arg(W_{ijk}) = 2\Phi^{\rm phys}_{ijk}.$$
Seat N1-3 (Wave 3/4) and Seat N1-5 share this convention (`Im H_ab = cl_eb(a,b) - cl_be(a,b)` on ACT SACC); Seat N1-4's CE-1B implementation uses the conjugate convention $\mathbb{E}[P_i P_j^*]$ (squared SNR invariant). Relative to Wave 2, $\Phi^{(2)}_{\rm Wave3/4,std} = -\Phi^{(2)}_{\rm Wave2}$.

### 1.2 Restated Theorem 1 (Sufficient Conditions — Disproved Necessity Claims Removed)

1. **Node-Rephasing Invariance (Exact):** If $H_{ij} \mapsto e^{2i(\alpha_j - \alpha_i)} H_{ij}$ and $W_{ijk} \neq 0$, then $W_{ijk}$ and $\Phi^{(2)}_{ijk}$ are strictly invariant under $U(1)^{N_\nu}$.
2. **Cosmic-Birefringence Invariance (Sufficient Condition, Not Necessary):** For $P_i = e^{2i\alpha_i}(e^{2i\beta}C + \sum_a f_{ia} D_a)$, vanishing population CMB–foreground cross-coherence ($\mathbb{E}[C^* D_a] = 0\ \forall a$) is a **sufficient** condition for exact population $\beta$-invariance of $W_{ijk}$ and $\Phi^{(2)}_{ijk}$. It is **not necessary** (Test 1B below exhibits a strictly PD model with $\mathbb{E}[C^* D_1] = 1/2 \neq 0$ and constant $W_{123}(\beta) = 1/4$). Conversely, when $\mathbb{E}[C^* D_a] \neq 0$, $\beta$-invariance fails generically (Test 1A). Finite observed skies retain $O(\text{chance } C\times D)$ single-realization perturbations (Test 1C).
3. **Real-Product Phase Set:** $W_{ijk} \in \mathbb{R}\setminus\{0\} \implies \Phi^{(2)}_{ijk} \in \{0, \pi\}$ (Test 1D).
4. **Band-Averaged Split-Null Identity (Sufficient Condition, Not Necessary):** For identical-sky splits $A, B$ paired with $C$, matched sky response, masks, transfer functions, and **matched common band weights $w_\ell$** across $(B,C)$ and $(C,A)$ are **sufficient** for $\Phi^{(2)}_{ABC} = 0$, but **not necessary** because symmetric phase/weight pairings can cancel under unequal weights (Test 1E).
5. **Literature & Known Blind Spots:** Abelian closure phases follow established interferometric gauge invariants (Thyagarajan et al., `arXiv:2108.11399`). Rank-1, uncorrelated multi-cloud, and canceling-triangle blind spots (`CE-W2-1/2/3`) remain in force; Wave-1 unanchored Theorems 3B/3C remain formally retired (`CE-W2-6/6b`).

### 1.3 Verified Algebraic & Synthetic Boundary Suite (SYNTHETIC / EXACT ALGEBRA)

| Test ID | Construction | Metric / Standardized $\Phi^{(2)}_{\rm std}$ | Secondary Check | Status |
|---|---|---:|---:|---|
| **1A (R1 Codex $C\times D$, $\beta=0$)** | $f=(0.1,1,2)$, $\mathbb{E}[CD^*]=0.5$ | `+0.0000000°` | $\min\lambda = -0.000000$ | PSD null baseline |
| **1A (R1 Codex $C\times D$, $\beta=0.28^\circ$)** | Same model at $\beta=0.28^\circ$ | **`+0.0214955°`** | conj `-0.0214955°` | $\beta$-invariance fails when $\mathbb{E}[CD^*]\neq 0$ |
| **1A (Restored)** | Same model with $\mathbb{E}[CD^*]=0$ | `+0.000e+00°` | conj `+0.000e+00°` | Sufficiency confirmed |
| **1B (R2 Codex Necessity CE)** | $P_1=zC+rC-A-B+N, P_2=zC+A, P_3=zC+B$ ($r=0.5$, 1001 angles) | $\max|\Phi^{(2)}|=3.181e-15^\circ$ | $\max|W-\frac{1}{4}|=3.334e-16$, $\min\lambda=1.000000$ | **Disproves necessity** ($\mathbb{E}[C^*D_1]=0.5\neq 0$) |
| **1C (Finite-sky `[30,150)`)** | 2,000 Gaussian skies ($N_{\rm eff}=14040$) | $\text{RMS}(\Delta\Phi)=0.000415^\circ$ | $\text{RMS}(\Phi_0)=0.04276^\circ$ | Chance $C\times D$ floor |
| **1C (Finite-sky `[850,1150)`)** | 2,000 Gaussian skies ($N_{\rm eff}=390000$) | $\text{RMS}(\Delta\Phi)=1.594e-07^\circ$ | $\text{RMS}(\Phi_0)=0.00002^\circ$ | Negligible at mid-$\ell$ |
| **1D ($W < 0$ real product)** | $H = V_{120}V_{120}^T + 0.01I$ ($W = -0.12500$) | **`+180.0000°`** ($\pi$) | $\min\lambda = 0.0100$ | Real $W \implies \Phi^{(2)} \in \{0,\pi\}$ |
| **1E (Split-null weights)** | Varying phase $1^\circ\to 4^\circ$: matched vs generic unequal | `-3.833e-16°` vs **`+0.154948°`** | sym. unequal `-2.153e-16°` | Matched weights **sufficient, not necessary** |

---

## Section 2 (Blocker #4b & §7): Corrected Theorem 2A & Real Eskilt 2023 Sensitivity Suite

### 2.1 Exact Implemented Subspace & Restated Sufficient Annihilation Guarantee

The actual implemented five-mode nuisance subspace across all Wave 2–4 results is verbatim:
$$\mathcal{S}_5 = \operatorname{span}\left\{1,\; x^{-0.42},\; x^{-1},\; x,\; x^{-0.42}\ln x\right\}, \qquad x = \frac{\ell}{600}\text{ (Planck/Eskilt) or }\frac{\ell}{1500}\text{ (ACT)}.$$
*(Audit contrast: the erroneous basis `{1, x^-2, x^-1, x, ln x}` printed on line 77 of the Wave-3 dossier yields `+0.290252° ± 0.070120°`, `Z = +4.13935σ`, and $x^2$ leak `-0.048335°`, confirming it was a transcription error and NOT the implemented basis.)*

**Theorem 2A (Constrained Acoustic-Harmonic GLS Filter — Sufficient Annihilation Guarantee).** Using whitened QR projection (`Erler et al. 2019, arXiv:1809.06446`) with $\mathbf{L}^{-1}\mathbf{B}_5 = \mathbf{Q}\mathbf{R}$ and $\mathbf{P}_\perp = \mathbf{I} - \mathbf{Q}\mathbf{Q}^T$, the linear estimator $\hat\gamma_{\rm ac} = \mathbf{w}_{\rm ac}^T \mathbf{y}$ satisfies the **sufficient** annihilation guarantee:
$$\mathbf{g} \in \mathcal{S}_5 \;\Longrightarrow\; \mathbf{w}_{\rm ac}^T \mathbf{g} = 0$$
in exact arithmetic (on Eskilt 2023: $\|\mathbf{B}_5^T\mathbf{w}_{\rm ac}\|_2/(\|\mathbf{B}_5\|_F\|\mathbf{w}_{\rm ac}\|_2) = 1.368e-15$, $\|\mathbf{P}_\perp\mathbf{B}_w\|_F/\|\mathbf{B}_w\|_F = 4.019e-16$, $|\mathbf{w}_{\rm ac}^T\mathbf{t} - 1| = 6.661e-16$). The converse **fails**: for $N = 72$ bins, $\dim\ker(\mathbf{w}_{\rm ac}^T) = 71 > 5 = \dim\mathcal{S}_5$. Specifically, Codex Round 2's out-of-span function $g_{\rm null}(x) = x^3 - (4.233675)\, x^2$ satisfies $\operatorname{rank}([\mathbf{B}_5, \mathbf{g}_{\rm null}]) = 6$ (normalized $\sigma_{\min} = 1.759e-03$, hence $g_{\rm null} \notin \mathcal{S}_5$) yet has zero filter response $\mathbf{w}_{\rm ac}^T \mathbf{g}_{\rm null} = +2.113e-18\,\text{rad}$ (`+1.211e-16°`). Interpretation of $\hat\gamma_{\rm ac}$ as absolute cosmic birefringence remains conditional on external instrumental-angle calibration (`CE-W2-4`, `arXiv:2303.15369`).

### 2.2 Programmatically Verified Out-of-Span Contaminant Leakage Table (EXACT FILTER RESPONSE)

| Contaminant $g(x)$ ($x = \ell/600$, $1\,\mu\text{K}^2$ scale) | Wave 2–4 $\mathcal{S}_5$ Leak (deg / unit $D_\ell$) | Extended $\mathcal{S}_6 = \mathcal{S}_5 \oplus \{x^2\}$ Leak (deg / unit $D_\ell$) |
|---|---:|---:|
| 1 (in S_5) | `-5.439e-15°` | `-6.657e-15°` |
| x^{-0.42} (in S_5) | `-1.792e-14°` | `-1.942e-14°` |
| x^{-1} (in S_5) | `-6.235e-14°` | `-7.095e-14°` |
| x (in S_5) | `+5.309e-16°` | `+2.013e-16°` |
| x^{-0.42} ln x (in S_5) | `+3.824e-14°` | `+4.295e-14°` |
| x^2 (out of S_5; Codex R1 test) | **`-0.022887°`** | `+1.018e-15°` |
| x^{-2} (out of S_5; steep low-ell) | **`+0.853138°`** | `+0.482929°` |
| x^3 (out of S_5; steep high-ell) | **`-0.096897°`** | `+0.019984°` |
| ln^2(x) (out of S_5; curvature) | **`+0.005733°`** | `+0.001935°` |
| x^{-0.42} ln^2(x) (out of S_5) | **`-0.005083°`** | `-0.002187°` |
| g_null = x^3 - (w^T x^3 / w^T x^2) x^2 (out of S_5, in ker w^T) | `+1.211e-16°` | `+0.019984°` |
| 2(D_ell^{EE} - D_ell^{BB}) * 1 deg (CMB template) | **`+1.000000°`** | `+1.000000°` |

### 2.3 Complete Real Eskilt 2023 HFI Sensitivity Suite (REAL PUBLIC DATA)

| Protocol / Sensitivity Variant | $\hat\gamma_{\rm ac}$ (deg) | $\sigma_{\rm ac}$ (deg) | $Z_{\rm ac}$ | $\chi^2 / \text{dof}$ |
|---|---:|---:|---:|---:|
| **Original Wave-2 ($\mathcal{S}_5$, `[51,1490]`, 72 bins)** | **`+0.290434°`** | **`0.071366°`** | **`+4.06962σ`** | `65.40 / 66` |
| Broadband (unprojected, `[51,1490]`) | `+0.287361°` | `0.032364°` | `+8.8790σ` | `65.85 / 71` |
| Average theory in $C_\ell$ before conversion | `+0.290314°` | `0.071330°` | `+4.07000σ` | `65.40 / 66` |
| Restrict bin centers to Wave-1 `[200,1350]` ($\mathcal{S}_5$) | `+0.315312°` | `0.081072°` | `+3.88930σ` | `47.65 / 52` |
| Strict bins entirely inside `[200,1350]` ($\mathcal{S}_5$) | `+0.312319°` | `0.082508°` | `+3.78530σ` | `47.61 / 51` |
| Wave-1 basis $\mathcal{S}_4$ on centers `[200,1350]` | `+0.299029°` | `0.079079°` | `+3.78140σ` | `48.48 / 53` |
| Extended $\mathcal{S}_6 = \mathcal{S}_5 \oplus \{x^2\}$ (`[51,1490]`) | `+0.284231°` | `0.071827°` | `+3.95714σ` | `64.82 / 65` |
| Leave-One-Bin-Out range (all 72 bins) | `[+0.2665°, +0.3303°]` | — | `[3.618σ, 4.491σ]` | min drop $\ell=400.5$, max drop $\ell=340.5$ |
| *Illustrative* AR(1) cov $\rho=0.10$ *(not measured)* | `+0.28917°` | `0.07773°` | `+3.7200σ` | — |
| *Illustrative* AR(1) cov $\rho=0.20$ *(not measured)* | `+0.28766°` | `0.08434°` | `+3.4105σ` | — |
| *Illustrative* AR(1) cov $\rho=0.30$ *(not measured)* | `+0.28589°` | `0.09110°` | `+3.1380σ` | — |

Acoustic-minus-broadband difference: `+0.003073° ± 0.063606°` (`+0.0483σ`), $\Delta\chi^2 = 0.4451/5$.

---

## Section 3 (Blocker #6): Exploratory Model-Conditional Wilson-Loop Diagnostics

### 3.1 Explicit Exploratory & Model-Conditional Scoping

> **Scope Boundary:** All Planck HiLLiPoP Wilson-loop and odd/even null-simulation p-values are strictly exploratory, model-conditional, family-specific empirical diagnostics. They do NOT establish experiment-wide exact significance: (1) mask-induced multipole correlations are approximated by a fitted 9-tap FIR filter (r_2 = -0.0525, r_4 = -0.0269) on Gaussian Wishart-moment bandpowers rather than reprocessed masked sky maps; (2) calibration over [50, 1500) overlaps the [850, 1150) validation slice; and (3) additional exploratory variants (e.g., ACT low-ell/aggregate cuts, alternate window definitions, and local 100A TB-EB comparisons) lie outside the simulated maximum-statistic families.

- **Simulator Parameters:** `N_MC = 2000` correlated 6-map Gaussian Wishart-moment bandpower draws; frequency-specific $f_{\rm sky,eff} = [0.733, 0.661, 0.562]$; $c_{\rm mc} = [1.1587, 1.1408, 1.2304]$ (pooled median `1.1936`); fitted 9-tap FIR mask approximation $r_2 = -0.0525$ (`FIR=-0.0525`), $r_4 = -0.0269$ (`FIR=-0.0269`); `[850, 1150)` $\operatorname{median}(\sigma_{\rm JK}/\sigma_{\rm ERR})$: REAL `1.0456` vs SIM `1.0472` (noting calibration range `[50, 1500)` overlaps `[850, 1150)`).

### 3.2 Real Standardized HiLLiPoP Wilson-Loop Results (`850 <= ell < 1150`, REAL PUBLIC DATA)

| Triangle | Matched Common Weights $\Phi^{(2)}$ | Matched $Z_{\rm JK}$ | Per-Edge Weights (Seat 5) $\Phi^{(2)}$ | Per-Edge $Z_{\rm JK}$ |
|---|---:|---:|---:|---:|
| `143A_143B_217A` | `+8.1427° ± 2.0330°` | **`+4.0053`** | `+8.1421° ± 2.0094°` | **`+4.0521`** |
| `217A_217B_143A` | `-8.8122° ± 2.3587°` | **`-3.7360`** | `-8.7193° ± 2.3125°` | **`-3.7706`** |
| `143A_143B_217B` | `+0.2261° ± 2.0471°` | **`+0.1104`** | `+0.3384° ± 2.0414°` | **`+0.1658`** |
| `COADD_100_143_217` | `-3.0802° ± 1.5747°` | **`-1.9561`** | `-3.0839° ± 1.4785°` | **`-2.0858`** |

*(Retraction maintained: although 6-band coadd $\chi^2_6 = 5.075$ (`p_emp = 0.5532`) matched / `5.123` (`p_emp = 0.5507`) per-edge is unremarkable, the specific `[850,1150)` coadd band retains $Z_{\rm JK} = -1.956$ / `-2.086`; any claim that a specific instrumental anomaly was identified or demonstrably canceled remains withdrawn.)*

### 3.3 Exact `36 / 72 / 126` (and Combined `252`) Model-Conditional Family Diagnostics (CORRELATED NULL SIMULATIONS)

| Enumerated Family (Exact Test Count) | Weighting | Obs. $\max|Z_{\rm JK}|$ | MC $\ge$ Obs (`N=2000`) | Model-Cond. $p_{\rm fam}$ | Equiv. $Z_{\rm fam}$ | MC `p95 / p99` | *Retired Šidák $Z$* |
|---|---|---:|---:|---:|---:|---:|---:|
| W1: Seat-3 6 split-null × 6 bands (**36 tests**) | Matched | `4.0053` | `32 / 2000` | **`0.01649`** | **`2.40σ`** | `3.58 / 4.22` | *3.06σ* |
| W1: Seat-3 6 split-null × 6 bands (**36 tests**) | Per-edge | `4.0521` | `30 / 2000` | **`0.01549`** | **`2.42σ`** | `3.61 / 4.33` | *3.12σ* |
| W2: All 12 split-null × 6 bands (**72 tests**) | Matched | `4.0053` | `80 / 2000` | **`0.04048`** | **`2.05σ`** | `3.93 / 4.63` | *2.84σ* |
| W2: All 12 split-null × 6 bands (**72 tests**) | Per-edge | `4.0521` | `72 / 2000` | **`0.03648`** | **`2.09σ`** | `3.91 / 4.65` | *2.91σ* |
| W3: All 21 HiLLiPoP tris × 6 bands (**126 tests**) | Matched | `4.0053` | `126 / 2000` | **`0.06347`** | **`1.86σ`** | `4.10 / 4.98` | *2.66σ* |
| W3: All 21 HiLLiPoP tris × 6 bands (**126 tests**) | Per-edge | `4.0521` | `120 / 2000` | **`0.06047`** | **`1.88σ`** | `4.16 / 4.91` | *2.73σ* |
| W4: Combined both weightings (**252 tests**) | Matched + Per-edge | `4.0521` | `152 / 2000` | **`0.07646`** | **`1.77σ`** | `4.29 / 5.08` | — |

30-block jackknife `[850, 1150)` single-test tail calibration (`24,000` null draws): $P(|Z_{\rm JK}|\ge 3.0) = 0.00554$ (`2.05×` normal), $P(|Z_{\rm JK}|\ge 4.0) = 0.00021$ (`3.29×` normal; Student-$t_{29}$ = `0.00040`).

### 3.4 Real ACT DR6.02 Joint Correlated SACC Wilson-Loop Diagnostic (`32` Clean-Band Tests, `N_MC = 2,000`)

| ACT DR6 Triangle | Kind | Clean $\chi^2_4$ | Analytic $p_4$ | Correlated Empirical $p_4$ | $\max|Z_{\rm SACC}|$ |
|---|---|---:|---:|---:|---:|
| `cross_pa5_90_150_220` | cross_freq | `1.094` | `0.8952` | `0.8996` | `0.854` |
| `cross_pa6_90_150_220` | cross_freq | `1.194` | `0.8791` | `0.8746` | `0.826` |
| `cross_pa5_90_pa6_150_220` | cross_freq | `1.264` | `0.8675` | `0.8481` | `0.883` |
| `cross_pa6_90_pa5_150_220` | cross_freq | `1.098` | `0.8946` | `0.8976` | `0.779` |
| `null_90_pa5_pa6_x_pa5_150` | same_freq_null | `2.804` | `0.5911` | `0.5862` | `1.262` |
| `null_90_pa5_pa6_x_pa6_150` | same_freq_null | `2.381` | `0.6661` | `0.6577` | `1.112` |
| `null_150_pa5_pa6_x_pa5_90` | same_freq_null | `0.804` | `0.9379` | `0.9340` | `0.656` |
| `null_150_pa5_pa6_x_pa4_220` | same_freq_null | `1.374` | `0.8487` | `0.8441` | `0.911` |
| **Joint 32-Test Clean Family (8 tris × 4 bands)** | All 8 × 4 | — | — | **`p = 0.9960` (`0.01σ`)** | **`1.262`** (MC med `2.27`, p95 `3.25`) |

> **Framing:** No significant rejection of closure under the submitted clean-band null models across 8 triangles (32 correlated clean-band tests). Previously examined low-ell/aggregate exploratory cuts lie outside this 32-test clean-band family.

---

## Section 4 (Blocker #6 & §5.2): Programmatically Verified Physical Odd-vs-Even Peak Splits

### 4.1 Real Planck PR4 HiLLiPoP, Eskilt 2023 & ACT DR6 Odd-vs-Even Table (REAL PUBLIC DATA)

Physical CMB $(D_\ell^{EE} - D_\ell^{BB})$ peaks: #1 ($\ell=140$), #2 ($\ell=395$), #3 ($\ell=688$), #4 ($\ell=990$), #5 ($\ell=1299$). Standardized difference: **Even physical $EE$ peaks `{2,4}`** (`[300,500] ∪ [900,1100]`) minus **Odd physical $EE$ peaks `{3,5}`** (`[600,800] ∪ [1200,1400]`), with ONE shared 5-mode smooth nuisance projection on `[50, 1490]`. *(Wave-2 `quick_half()` fitted 3 separate nuisance columns per subset, inflating $\sigma$ by $3\text{–}4\times$ and collapsing `100Ax100B` to `-0.2172σ` even on Seat 5 windows.)*

| Dataset / Pair (REAL PUBLIC DATA) | Unfilt. $\gamma_{\{2,4\}}$ | Unfilt. $\gamma_{\{3,5\}}$ | Unfilt. $Z_{\rm nom}$ ($Z_{\rm cal}$) | 5-Mode $\gamma_{\{2,4\}}$ | 5-Mode $\gamma_{\{3,5\}}$ | **5-Mode $Z_{\rm nom}$ ($Z_{\rm cal}$)** | +Pk1 $Z_{\rm nom}$ | $\chi^2_{\rm red}$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `100Ax100B` | `-0.24702° ± 0.12426°` | `+0.66919° ± 0.24229°` | `-3.3647` (`-3.0338`) | `-0.39975° ± 0.17081°` | `+0.46044° ± 0.30780°` | **`-2.7813`** (`-2.5077`) | `-2.5861` | `1.2300` |
| `143Ax143B` | `+0.59851° ± 0.08785°` | `+0.42049° ± 0.13142°` | `+1.1261` (`+0.9232`) | `+0.55073° ± 0.11851°` | `+0.47224° ± 0.16281°` | **`+0.4666`** (`+0.3825`) | `+0.4474` | `1.4878` |
| `217Ax217B` | `+0.33126° ± 0.15119°` | `-0.10042° ± 0.21458°` | `+1.6446` (`+1.2888`) | `-0.02112° ± 0.21098°` | `-0.46447° ± 0.27130°` | **`+1.6079`** (`+1.2601`) | `+1.6032` | `1.6282` |
| `100x143_coadd` | `+0.20358° ± 0.05303°` | `+0.19989° ± 0.09023°` | `+0.0352` (`+0.0282`) | `+0.10760° ± 0.07234°` | `+0.21935° ± 0.11285°` | **`-0.9685`** (`-0.7738`) | `-0.8503` | `1.5663` |
| `143x217_coadd` | `+0.46193° ± 0.05810°` | `+0.41936° ± 0.08434°` | `+0.4157` (`+0.2991`) | `+0.26871° ± 0.07974°` | `+0.29064° ± 0.10538°` | **`-0.2028`** (`-0.1459`) | `-0.2270` | `1.9321` |
| `100x217_coadd` | `+0.11858° ± 0.06982°` | `+0.13005° ± 0.11547°` | `-0.0850` (`-0.0625`) | `-0.05374° ± 0.09773°` | `-0.06385° ± 0.14482°` | **`+0.0684`** (`+0.0503`) | `+0.0251` | `1.8484` |
| `Eskilt 2023 HFI` | `+0.26560° ± 0.04381°` | `+0.34684° ± 0.05866°` | `-1.1096` | `+0.17734° ± 0.05667°` | `+0.26045° ± 0.07190°` | `-1.0948` | — | — |
| `ACT dr6_pa4_f220` | `+1.0780° ± 1.6701°` | `-3.8172° ± 2.2027°` | `+1.768` | `-17.8770° ± 7.9349°` | `-16.9554° ± 5.6692°` | `-0.182` | — | exact SACC |
| `ACT dr6_pa5_f090` | `+0.0455° ± 0.1060°` | `+0.0385° ± 0.1419°` | `+0.039` | `+0.5216° ± 0.5204°` | `+0.3104° ± 0.3602°` | `+0.639` | — | exact SACC |
| `ACT dr6_pa5_f150` | `+0.2160° ± 0.0938°` | `+0.3085° ± 0.1361°` | `-0.554` | `+0.2219° ± 0.2647°` | `+0.2893° ± 0.3309°` | `-0.316` | — | exact SACC |
| `ACT dr6_pa6_f090` | `+0.2606° ± 0.1327°` | `-0.1562° ± 0.1800°` | `+1.867` | `+0.2892° ± 0.6720°` | `-0.6022° ± 0.4600°` | `+2.088` | — | exact SACC |
| `ACT dr6_pa6_f150` | `+0.2147° ± 0.1185°` | `+0.1147° ± 0.1044°` | `+0.625` | `+0.0759° ± 0.2438°` | `-0.0056° ± 0.2777°` | `+0.411` | — | exact SACC |

### 4.2 Model-Conditional Correlated Null Calibration of HiLLiPoP Odd-vs-Even Families (`N_MC = 2,000`, CORRELATED NULL SIMULATIONS)

| Enumerated Diagnostic Family | Obs. Max $|Z|$ | Sim $\operatorname{std}(Z_{\rm 100AB})$ | 1-Pair `100AB` $p$ ($Z$) | MC $\ge$ Obs | **Family $p_{\rm fam}$** | **Equiv. $Z_{\rm fam}$** | MC `p95 / p99` |
|---|---:|---:|---:|---:|---:|---:|---:|
| Unfiltered 6 pairs (nominal ERR) | `3.3647` (`100Ax100B`) | `1.0779` | `0.0030` (`2.97σ`) | `46 / 2000` | **`0.0235`** | **`2.27σ`** | `3.01 / 3.70` |
| Shared 5-mode 6 pairs (nominal ERR) | `2.7813` (`100Ax100B`) | `1.0671` | `0.0105` (`2.56σ`) | `168 / 2000` | **`0.0845`** | **`1.73σ`** | `2.97 / 3.63` |
| Unfiltered 6 pairs ($\chi^2$-rescaled) | `3.0338` (`100Ax100B`) | `0.9290` | `0.0020` (`3.09σ`) | `16 / 2000` | **`0.0085`** | **`2.63σ`** | `2.40 / 2.97` |
| Shared 5-mode 6 pairs ($\chi^2$-rescaled) | `2.5077` (`100Ax100B`) | `0.9195` | `0.0065` (`2.72σ`) | `59 / 2000` | **`0.0300`** | **`2.17σ`** | `2.38 / 2.90` |
| Combined 12-test `{Unfilt, 5-mode} × 6` (nom ERR) | `3.3647` | — | — | `56 / 2000` | **`0.0285`** | **`2.19σ`** | `3.15 / 3.80` |
| Combined 18-test `{Unfilt, 5-mode, +Pk1} × 6` (nom ERR) | `3.3647` | — | — | `58 / 2000` | **`0.0295`** | **`2.18σ`** | `3.16 / 3.80` |

**Exploratory Diagnostic Conclusion:** Across all enumerated model-conditional families, neither the HiLLiPoP `(143A, 143B, 217A)` Wilson-loop excursion (`p_fam = 0.0155–0.0635`, `1.86σ–2.42σ`; `0.0765` across `252` combined weighting tests) nor the `100Ax100B` odd-vs-even acoustic contrast (`p_fam = 0.0235–0.0845`, `1.73σ–2.27σ`; `0.0295` across `18` tests including Peak 1) constitutes an established $>3\sigma$ experiment-wide detection. Both are retained strictly as exploratory diagnostics.

---

## Section 5 (§7): Literature Attribution & Provenance

- **Abelian interferometric closure-phase invariants:** Thyagarajan et al., `arXiv:2108.11399`.
- **Constrained matched-filter projection:** **Erler et al. (2019, `arXiv:1809.06446`)** (corrected attribution).
- **Stacked HFI $EB$ spectrum:** Eskilt & Komatsu (2022/2023, `arXiv:2303.15369`).
- **Real data vs simulation separation:** Every section above explicitly tags `REAL PUBLIC DATA`, `SYNTHETIC / EXACT ALGEBRA`, and `CORRELATED NULL SIMULATIONS`, and every table cell is programmatically verified against `wave4_closeout_results.json`.
