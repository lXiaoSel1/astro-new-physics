# Seat N1-3 (Wild-Brain) — Wave 5 Final Surgical Closeout Report

- **Seat:** N1-3 (Internal Wild-Brain)
- **Scope:** Strictly additive Wave 5 surgical closeout addressing Codex Round 3 (`gpt-6.3-astra max`, 77/100) **Priority 6** (Blocker #6: programmatic per-array ACT acoustic peak index sets, HiLLiPoP filtered uniform `1°` acoustic injection disclosure, sharp zero-EB null scoping) and **Priority 7** (Blocker #4 Theorem 1 & Polish #4: `0.5x` circular-complex Gaussian finite-sky variance fix, explicit $W_{ABC} \neq 0$ averaged-coherence hypothesis, removal of obsolete orientation statement).
- **UTC Timestamp:** `2026-12-31T05:26:42Z` | **Runtime:** `23.7 s` (`CPU-only`, `OMP=MKL=OPENBLAS=NUMEXPR=2`, `RAM < 2 GB`).
- **Immutability Guarantee:** All 16 Wave 1 (`wave1_*`), Wave 2 (`wave2_*`), Wave 3 (`wave3_*`), and Wave 4 (`wave4_*`) files inside `seat-3/` remain 100% byte-for-byte untouched.
- **Zero-Drift Guarantee:** Every table cell, peak-index set, injection contrast, and variance metric below is rendered 100% programmatically from `seat-3/wave5_closeout.json` (strict RFC-8259, no duplicate keys) and verified by automated scientific gates and in-memory raw-array negative controls.

---

## Executive Summary of Wave 5 Repairs

1. **Priority 6 (Blocker #6) — Exact Per-Array ACT Acoustic Peak Splits (No Hardcoded Labels):** Replaced Wave-4's mislabeled `{2,4}` vs `{3,5}` column headers over ACT rows with a dedicated ACT table whose per-array peak index sets are extracted directly from the raw SACC arrays via `k_phys = round((ell - 395.0) / 304.5) + 2 over ell_min_cut <= ell <= 3000.5`: ACT arrays span peak indices `3–10` or `4–10` depending on the array multipole cut (specifically `{4,6,8,10}` vs `{5,7,9}` for `dr6_pa4_f220`/`dr6_pa5_f090`/`dr6_pa6_f090`, and `{4,6,8,10}` vs `{3,5,7,9}` for `dr6_pa5_f150`/`dr6_pa6_f150`).
2. **Priority 6 (Blocker #6) — HiLLiPoP `1°` Uniform Injection Disclosure & Sharp Zero-EB Null Scope:** Reproduced Codex Round 3's finding verbatim: injecting a uniform `1°` linear acoustic signal into the 2-parameter shared 5-mode `100Ax100B` filter yields **`0.714192°`** (even) vs **`0.658636°`** (odd), an apparent **`+0.055556°`** contrast (`+0.1796σ` per `1°`) despite identical rotation, driven by unmodeled out-of-window acoustic power leaking through the shared smooth projection (`-0.285808°` / `-0.341364°`). Explicitly scoped all correlated null simulations strictly to testing the **sharp zero-EB null** ($H_0: C_\ell^{EB} = 0$), not arbitrary nonzero common-rotation equality without out-of-window nuisance treatment (verified via a 3-parameter `[t_even, t_odd, t_out]` control returning contrast `+3.331e-16°`).
3. **Priority 7 (Blocker #4 & Polish #4) — Theorem 1 Finite-Sky Normalization, $W_{ABC} \neq 0$ Coherence Condition & Unified Orientation:** Fixed the `2x` variance bug in Wave 4 Test 1C: under independent circular-complex Gaussian noise with total complex variance $S_C S_D / N_{\rm eff}$, each real and imaginary cross-moment component has variance $\frac{1}{2} S_C S_D / N_{\rm eff}$ (factor `0.5`). Recomputed low-band `[30,150)` finite-sky leakage RMS drops cleanly from Wave-4's erroneous `0.0004155°` to **`0.0002937°`** (ratio `0.70685 ≈ 1/√2`; empirical $\mathbb{E}[|cd|^2]/(S_C S_D/N) = 1.0123$). Preserved exact population-level Theorem 1 verification ($\max_\beta|W_{123}(\beta)-1/4| = 3.334e-16$, $\min_\beta\lambda_{\min}(H) = 1.000000$), added the explicit nonzero averaged-coherence hypothesis ($W_{ABC} \neq 0$) with verified $W_{ABC}=0$ examples, and removed the obsolete conjugation statement from Wave-4 report line 30.
4. **Preserved Verified Numerical Core:** All 8 correlated sharp zero-EB null family $p$-values (Wilson `36/72/126/252`: `0.01649 / 0.04048 / 0.06347 / 0.07646`; Odd/even `6/6/12/18`: `0.02349 / 0.08446 / 0.02849 / 0.02949`) and all 4 leakage/unfiltered reference values (`+0.853138°`, `-0.096897°`, `+0.005733°`, `+0.59851° / +0.42049°`) reproduce identically.

---

## Section 1 (Priority 7 / Blocker #4 & Polish #4): Repaired Theorem 1 (Wilson-Loop Holonomy)

### 1.1 Standardized Sign Convention (Unified Across Seats N1-3, N1-4, and N1-5)

Define $P_i(\ell,m) \equiv E_i(\ell,m) + i B_i(\ell,m)$ (COSMO positive-$EB$ rotation: $P_i' = e^{+2i(\alpha_i+\beta)}P_i$) and:
$$H_{ij}(\ell) \equiv \mathbb{E}[P_i^* P_j] = (C_\ell^{E_i E_j} + C_\ell^{B_i B_j}) + i(C_\ell^{E_i B_j} - C_\ell^{E_j B_i}), \qquad W_{ijk} \equiv H_{ij} H_{jk} H_{ki}, \qquad \Phi^{(2)}_{ijk} \equiv \arg(W_{ijk}) = 2\Phi^{\rm phys}_{ijk}.$$
All Wave 4 and Wave 5 numerical implementations across Seats N1-3, N1-4, and N1-5 share the standardized principal orientation H_ij = E[P_i^* P_j] (Im H_ab = cl_eb(a,b) - cl_be(a,b)). Relative to Wave 2, $\Phi^{(2)}_{\rm std} = -\Phi^{(2)}_{\rm Wave2}$.

### 1.2 Restated Theorem 1 (Sufficient Conditions & Nonzero Averaged-Coherence Requirement)

1. **Node-Rephasing Invariance (Exact):** If $H_{ij} \mapsto e^{2i(\alpha_j - \alpha_i)} H_{ij}$ and $W_{ijk} \neq 0$, then $W_{ijk}$ and $\Phi^{(2)}_{ijk}$ are strictly invariant under $U(1)^{N_\nu}$.
2. **Cosmic-Birefringence Invariance (Sufficient Condition, Not Necessary):** For $P_i = e^{2i\alpha_i}(e^{2i\beta}C + \sum_a f_{ia} D_a)$, vanishing population CMB–foreground cross-coherence ($\mathbb{E}[C^* D_a] = 0\ \forall a$) is a **sufficient** condition for exact population $\beta$-invariance of $W_{ijk}$ and $\Phi^{(2)}_{ijk}$. It is **not necessary** (Test 1B exhibits a strictly PD model with $\mathbb{E}[C^* D_1] = 1/2 \neq 0$ and constant $W_{123}(\beta) = 1/4$). Conversely, when $\mathbb{E}[C^* D_a] \neq 0$, $\beta$-invariance fails generically (Test 1A). Finite observed skies retain $O(\text{chance } C\times D)$ single-realization perturbations normalized with $\operatorname{Var}(\operatorname{Re}) = \operatorname{Var}(\operatorname{Im}) = \frac{1}{2} S_C S_D / N_{\rm eff}$ (Test 1C).
3. **Real-Product Phase Set:** $W_{ijk} \in \mathbb{R}\setminus\{0\} \implies \Phi^{(2)}_{ijk} \in \{0, \pi\}$ (Test 1D).
4. **Band-Averaged Split-Null Identity (Sufficient Condition with Explicit $W_{ABC} \neq 0$ Hypothesis, Not Necessary):** For identical-sky splits $A, B$ paired with $C$ (so $H_{AB}(\ell) \in \mathbb{R}_{>0}$ and $H_{CA}(\ell) = H_{BC}(\ell)^*$ pointwise), matched sky response, masks, transfer functions, **nonnegative matched common band weights $w_\ell \ge 0$** across $(B,C)$ and $(C,A)$, and **nonzero averaged coherence ($W_{ABC} \neq 0$, equivalently $\bar H_{AB} > 0$ and $\bar H_{BC} \neq 0$)** are **sufficient** for $W_{ABC} = \bar H_{AB}|\bar H_{BC}|^2 > 0$ and $\Phi^{(2)}_{ABC} = 0$. The $W_{ABC} \neq 0$ hypothesis is indispensable: matched opposing weights or opposing band segments can yield $W_{ABC} = 0$, where $\arg(W_{ABC})$ is undefined (Test 1E). Matched weights are not necessary because symmetric phase/weight pairings can still cancel under unequal weights (Test 1E).
5. **Literature & Known Blind Spots:** Abelian closure phases follow established interferometric gauge invariants (Thyagarajan et al., `arXiv:2108.11399`). Rank-1, uncorrelated multi-cloud, and canceling-triangle blind spots (`CE-W2-1/2/3`) remain in force; Wave-1 unanchored Theorems 3B/3C remain formally retired (`CE-W2-6/6b`).

### 1.3 Verified Algebraic & Synthetic Boundary Suite (SYNTHETIC / EXACT ALGEBRA)

| Test ID | Construction | Metric / Standardized $\Phi^{(2)}_{\rm std}$ | Secondary Check | Status |
|---|---|---:|---:|---|
| **1A (R1 Codex $C\times D$, $\beta=0$)** | $f=(0.1,1,2)$, $\mathbb{E}[CD^*]=0.5$ | `+0.0000000°` | $\min\lambda = -0.000000$ | PSD null baseline |
| **1A (R1 Codex $C\times D$, $\beta=0.28^\circ$)** | Same model at $\beta=0.28^\circ$ | **`+0.0214955°`** | $\Phi^{\rm phys} = +0.0107477°$ | $\beta$-invariance fails when $\mathbb{E}[CD^*]\neq 0$ |
| **1A (Restored)** | Same model with $\mathbb{E}[CD^*]=0$ | `+0.000e+00°` | $\min\lambda = -0.000000$ | Sufficiency confirmed |
| **1B (R2 Codex Necessity CE)** | $P_1=zC+rC-A-B+N, P_2=zC+A, P_3=zC+B$ ($r=0.5$, `1001` angles) | $\max|\Phi^{(2)}|=3.181e-15^\circ$ | $\max|W-\frac{1}{4}|=3.334e-16$, $\min\lambda=1.000000$ | **Population sufficiency intact** ($\mathbb{E}[C^*D_1]=0.5\neq 0$) |
| **1C (Finite-sky `[30,150)`, FIXED `0.5x`)** | `2,000` circular-complex skies ($N_{\rm eff}=14040$) | **`RMS(ΔΦ) = 0.0002937°`** | `RMS(Φ_0) = 0.030246°`, $\mathbb{E}[|cd|^2]/(S_CS_D/N)=1.0123$ | Corrected `1/2` per Re/Im component (Wave-4 `1.0x` bug was `0.0004155°`) |
| **1C (Finite-sky `[850,1150)`, FIXED `0.5x`)** | `2,000` circular-complex skies ($N_{\rm eff}=390000$) | `RMS(ΔΦ) = 1.127e-07°` | `RMS(Φ_0) = 0.000012°`, $\mathbb{E}[|cd|^2]/(S_CS_D/N)=0.9888$ | Negligible at mid-$\ell$ |
| **1D ($W < 0$ real product)** | $H = V_{120}V_{120}^T + 0.01I$ ($W = -0.12500$) | **`+180.0000°`** ($\pi$) | $\min\lambda = 0.0100$ | Real $W \implies \Phi^{(2)} \in \{0,\pi\}$ |
| **1E (Split-null weights, $W \neq 0$)** | Varying phase $1^\circ\to 4^\circ$: matched vs generic unequal | `-3.833e-16°` vs **`+0.154948°`** | sym. unequal `-2.153e-16°` | Matched weights **sufficient ($W \neq 0$), not necessary** |
| **1E ($W_{ABC} = 0$, opposing halves)** | Strictly PD $H(\ell)$ ($\min\lambda=0.50$), $w_\ell > 0$, $\pm H_{BC}$ halves | $|W_{ABC}| = 0.000e+00$ (phase undefined) | $|\bar H_{BC}| = 0.000e+00$ | Demonstrates **$W_{ABC} \neq 0$ requirement** |
| **1E ($W_{ABC} = 0$, opposing weights)** | Strictly PD constant $H$, matched signed opposing weights | $|W_{ABC}| = 0.000e+00$ (phase undefined) | $|\bar H_{AB}| = 1.776e-15$ | Demonstrates **$W_{ABC} \neq 0$ requirement** |

---

## Section 2 (Theorem 2A Preservation): Exact $\mathcal{S}_5$ Subspace & Real Eskilt 2023 Suite

### 2.1 Exact Implemented Subspace & Out-of-Span Leakage Verification (EXACT FILTER RESPONSE)

The implemented five-mode nuisance subspace across Waves 2–5 is verbatim:
$$\mathcal{S}_5 = \operatorname{span}\left\{1,\; x^{-0.42},\; x^{-1},\; x,\; x^{-0.42}\ln x\right\}, \qquad x = \frac{\ell}{600}\text{ (Planck/Eskilt) or }\frac{\ell}{1500}\text{ (ACT)}.$$
Using whitened QR projection (`Erler et al. 2019, arXiv:1809.06446`), $\mathbf{g} \in \mathcal{S}_5 \implies \mathbf{w}_{\rm ac}^T \mathbf{g} = 0$ (sufficient; converse fails since $\dim\ker\mathbf{w}_{\rm ac}^T = 71 > 5 = \dim\mathcal{S}_5$, verified by $g_{\rm null}(x) = x^3 - (4.233675) x^2$ with rank `6` and response `+2.113e-18 rad`). *(Audit contrast: erroneous Wave-3 dossier basis `{1, x^-2, x^-1, x, ln x}` gives `+0.290252° ± 0.070120°`, `Z = +4.13935σ`.)*

| Contaminant $g(x)$ ($x = \ell/600$, $1\,\mu\text{K}^2$ scale) | Wave 2–5 $\mathcal{S}_5$ Leak (deg / unit $D_\ell$) | Extended $\mathcal{S}_6 = \mathcal{S}_5 \oplus \{x^2\}$ Leak (deg / unit $D_\ell$) |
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

### 2.2 Complete Real Eskilt 2023 HFI Sensitivity Suite (REAL PUBLIC DATA)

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

---

## Section 3 (Priority 6 / Blocker #6): Exploratory Sharp Zero-EB Null Wilson-Loop Diagnostics

### 3.1 Explicit Exploratory & Sharp Zero-EB Null Scoping

> **Scope Boundary:** All Planck HiLLiPoP Wilson-loop and odd/even null-simulation p-values are strictly exploratory, model-conditional, family-specific empirical diagnostics testing the sharp zero-EB null (H_0: C_ell^{EB} = 0). They do NOT establish experiment-wide exact significance and, for the 2-parameter shared 5-mode filtered odd/even estimator on restricted peak windows, they do NOT constitute an unbiased equality test at arbitrary nonzero common rotation (gamma_even = gamma_odd = gamma_0 != 0) without explicit nuisance treatment of out-of-window acoustic power: (1) mask-induced multipole correlations are approximated by a fitted 9-tap FIR filter (r_2 = -0.0525, r_4 = -0.0269) on Gaussian Wishart-moment bandpowers rather than reprocessed masked sky maps; (2) calibration over [50, 1500) overlaps the [850, 1150) validation slice; and (3) additional exploratory variants (e.g., ACT low-ell/aggregate cuts, alternate window definitions, and local 100A TB-EB comparisons) lie outside the simulated maximum-statistic families.

- **Simulator Parameters:** `N_MC = 2000` correlated 6-map Gaussian Wishart-moment bandpower draws under the **sharp zero-EB null** ($H_0: C_\ell^{EB} = 0$); frequency-specific $f_{\rm sky,eff} = [0.733, 0.661, 0.562]$; $c_{\rm mc} = [1.1587, 1.1408, 1.2304]$ (pooled median `1.1936`); fitted 9-tap FIR mask approximation $r_2 = -0.0525$ (`FIR=-0.0525`), $r_4 = -0.0269$ (`FIR=-0.0269`); `[850, 1150)` $\operatorname{median}(\sigma_{\rm JK}/\sigma_{\rm ERR})$: REAL `1.0456` vs SIM `1.0472`.

### 3.2 Real Standardized HiLLiPoP Wilson-Loop Results (`850 <= ell < 1150`, REAL PUBLIC DATA)

| Triangle | Matched Common Weights $\Phi^{(2)}$ | Matched $Z_{\rm JK}$ | Per-Edge Weights (Seat 5) $\Phi^{(2)}$ | Per-Edge $Z_{\rm JK}$ |
|---|---:|---:|---:|---:|
| `143A_143B_217A` | `+8.1427° ± 2.0330°` | **`+4.0053`** | `+8.1421° ± 2.0094°` | **`+4.0521`** |
| `217A_217B_143A` | `-8.8122° ± 2.3587°` | **`-3.7360`** | `-8.7193° ± 2.3125°` | **`-3.7706`** |
| `143A_143B_217B` | `+0.2261° ± 2.0471°` | **`+0.1104`** | `+0.3384° ± 2.0414°` | **`+0.1658`** |
| `COADD_100_143_217` | `-3.0802° ± 1.5747°` | **`-1.9561`** | `-3.0839° ± 1.4785°` | **`-2.0858`** |

*(Retraction maintained: although 6-band coadd $\chi^2_6 = 5.075$ (`p_emp = 0.5532`) matched / `5.123` (`p_emp = 0.5507`) per-edge is unremarkable, the specific `[850,1150)` coadd band retains $Z_{\rm JK} = -1.956$ / `-2.086`.)*

### 3.3 Exact `36 / 72 / 126` (and Combined `252`) Sharp Zero-EB Null Family Diagnostics (CORRELATED NULL SIMULATIONS)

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

## Section 4 (Priority 6 / Blocker #6): Acoustic Peak Parity Splits, Exact ACT Peak Sets & `1°` Injection Audit

### 4.1A Real Planck PR4 HiLLiPoP & Eskilt 2023 Odd-vs-Even Table (`{2,4}` vs `{3,5}`, REAL PUBLIC DATA)

Physical CMB $(D_\ell^{EE} - D_\ell^{BB})$ peaks on Planck scales: #1 ($\ell=140$), #2 ($\ell=395$), #3 ($\ell=688$), #4 ($\ell=990$), #5 ($\ell=1299$). Planck/Eskilt standardized split: **Even peaks `{2,4}`** (`[300,500] ∪ [900,1100]`) minus **Odd peaks `{3,5}`** (`[600,800] ∪ [1200,1400]`), with ONE shared 5-mode smooth nuisance projection on `[50, 1490]`. *(Wave-2 `quick_half()` fitted 3 separate nuisance columns per subset, collapsing `100Ax100B` to `-0.2172σ`.)*

| Planck / Eskilt Pair (REAL PUBLIC DATA) | Even / Odd Peak Sets | Unfilt. Even | Unfilt. Odd | Unfilt. $Z_{\rm nom}$ ($Z_{\rm cal}$) | 5-Mode Even | 5-Mode Odd | **5-Mode $Z_{\rm nom}$ ($Z_{\rm cal}$)** | +Pk1 $Z_{\rm nom}$ | 3-Param Ctrl $Z_{\rm nom}$ | $\chi^2_{\rm red}$ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `100Ax100B` | `{2,4}` vs `{3,5}` | `-0.24702° ± 0.12426°` | `+0.66919° ± 0.24229°` | `-3.3647` (`-3.0338`) | `-0.39975° ± 0.17081°` | `+0.46044° ± 0.30780°` | **`-2.7813`** (`-2.5077`) | `-2.5861` | `-2.7983` | `1.2300` |
| `143Ax143B` | `{2,4}` vs `{3,5}` | `+0.59851° ± 0.08785°` | `+0.42049° ± 0.13142°` | `+1.1261` (`+0.9232`) | `+0.55073° ± 0.11851°` | `+0.47224° ± 0.16281°` | **`+0.4666`** (`+0.3825`) | `+0.4474` | `+0.3619` | `1.4878` |
| `217Ax217B` | `{2,4}` vs `{3,5}` | `+0.33126° ± 0.15119°` | `-0.10042° ± 0.21458°` | `+1.6446` (`+1.2888`) | `-0.02112° ± 0.21098°` | `-0.46447° ± 0.27130°` | **`+1.6079`** (`+1.2601`) | `+1.6032` | `+1.5935` | `1.6282` |
| `100x143_coadd` | `{2,4}` vs `{3,5}` | `+0.20358° ± 0.05303°` | `+0.19989° ± 0.09023°` | `+0.0352` (`+0.0282`) | `+0.10760° ± 0.07234°` | `+0.21935° ± 0.11285°` | **`-0.9685`** (`-0.7738`) | `-0.8503` | `-0.8555` | `1.5663` |
| `143x217_coadd` | `{2,4}` vs `{3,5}` | `+0.46193° ± 0.05810°` | `+0.41936° ± 0.08434°` | `+0.4157` (`+0.2991`) | `+0.26871° ± 0.07974°` | `+0.29064° ± 0.10538°` | **`-0.2028`** (`-0.1459`) | `-0.2270` | `-0.2239` | `1.9321` |
| `100x217_coadd` | `{2,4}` vs `{3,5}` | `+0.11858° ± 0.06982°` | `+0.13005° ± 0.11547°` | `-0.0850` (`-0.0625`) | `-0.05374° ± 0.09773°` | `-0.06385° ± 0.14482°` | **`+0.0684`** (`+0.0503`) | `+0.0251` | `+0.0538` | `1.8484` |
| `Eskilt 2023 HFI` | `{2,4}` vs `{3,5}` | `+0.26560° ± 0.04381°` | `+0.34684° ± 0.05866°` | `-1.1096` | `+0.17734° ± 0.05667°` | `+0.26045° ± 0.07190°` | `-1.0948` | — | — | — |

### 4.1B Real ACT DR6.02 Per-Array Acoustic Peak Parity Table (EXACT PROGRAMMATIC PEAK SETS, REAL PUBLIC DATA)

*(Wave-4 Correction: `wave4_closeout_report.md` lines 159–174 erroneously placed ACT arrays under Planck `{2,4}` / `{3,5}` column headers. Directly reading the raw SACC arrays via `k_phys = round((ell - 395.0) / 304.5) + 2 over ell_min_cut <= ell <= 3000.5` shows that ACT arrays cover peak indices `3–10` or `4–10` depending on each array's multipole cut, with EVERY bin exhaustively assigned to even or odd parity.)*

| ACT DR6 Array (Exact SACC Cov) | $\ell$ Range ($N$ bins) | All Peaks | Even Peak Set ($N_{\rm even}$) | Odd Peak Set ($N_{\rm odd}$) | Unfilt. Even | Unfilt. Odd | Unfilt. $Z$ | 5-Mode Even | 5-Mode Odd | **5-Mode $Z$** | `1°` 5-Mode Contrast |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ACT dr6_pa4_f220` | `[1000.5, 2825.5]` (`28`) | `4–10` | `{4,6,8,10}` (`14`) | `{5,7,9}` (`14`) | `+1.0780° ± 1.6701°` | `-3.8172° ± 2.2027°` | `+1.768` | `-17.8770° ± 7.9349°` | `-16.9554° ± 5.6692°` | **`-0.182`** | `-2.22e-16°` |
| `ACT dr6_pa5_f090` | `[1000.5, 2825.5]` (`28`) | `4–10` | `{4,6,8,10}` (`14`) | `{5,7,9}` (`14`) | `+0.0455° ± 0.1060°` | `+0.0385° ± 0.1419°` | `+0.039` | `+0.5216° ± 0.5204°` | `+0.3104° ± 0.3602°` | **`+0.639`** | `+4.44e-16°` |
| `ACT dr6_pa5_f150` | `[800.5, 2825.5]` (`32`) | `3–10` | `{4,6,8,10}` (`16`) | `{3,5,7,9}` (`16`) | `+0.2160° ± 0.0938°` | `+0.3085° ± 0.1361°` | `-0.554` | `+0.2219° ± 0.2647°` | `+0.2893° ± 0.3309°` | **`-0.316`** | `+0.00e+00°` |
| `ACT dr6_pa6_f090` | `[1000.5, 2825.5]` (`28`) | `4–10` | `{4,6,8,10}` (`14`) | `{5,7,9}` (`14`) | `+0.2606° ± 0.1327°` | `-0.1562° ± 0.1800°` | `+1.867` | `+0.2892° ± 0.6720°` | `-0.6022° ± 0.4600°` | **`+2.088`** | `-4.44e-16°` |
| `ACT dr6_pa6_f150` | `[600.5, 2825.5]` (`36`) | `3–10` | `{4,6,8,10}` (`16`) | `{3,5,7,9}` (`20`) | `+0.2147° ± 0.1185°` | `+0.1147° ± 0.1044°` | `+0.625` | `+0.0759° ± 0.2438°` | `-0.0056° ± 0.2777°` | **`+0.411`** | `+0.00e+00°` |

### 4.2 Uniform `1°` Linear Acoustic Signal Injection Audit & Sharp Zero-EB Null Scope Disclosure (EXACT LINEAR FILTER RESPONSE)

> **Substantive Scope Disclosure:** Injecting a uniform 1 deg linear acoustic rotation signal across [50, 1490] into the 2-parameter shared 5-mode HiLLiPoP filter induces an apparent even-minus-odd contrast (+0.055556 deg on 100Ax100B: 0.714192 deg even vs 0.658636 deg odd) because the shared smooth projection uses data outside the two restricted template windows, leaking unmodeled out-of-window acoustic power differentially into the two window amplitudes. Consequently, the existing correlated null simulations strictly test the sharp zero-EB null (H_0: C_ell^{EB} = 0), not arbitrary nonzero common-rotation equality (gamma_even = gamma_odd = gamma_0 != 0) without explicit out-of-window nuisance treatment (such as the 3-parameter [t_even, t_odd, t_out] control, which recovers exact 1.000000 deg / 1.000000 deg with zero contrast).

| Dataset / Pair (`1°` Uniform Linear Acoustic Injection) | Unfilt. Even / Odd (Contrast) | 2-Param 5-Mode Even | 2-Param 5-Mode Odd | **2-Param 5-Mode Contrast** | Out-of-Window Leak (Even / Odd) | 3-Param `[t_even,t_odd,t_out]` Contrast |
|---|---:|---:|---:|---:|---:|---:|
| `100Ax100B` | `1.000000° / 1.000000°` (`+0.00e+00°`) | **`0.714192°`** | **`0.658636°`** | **`+0.055556°`** (`+0.1796σ`) | `-0.285808° / -0.341364°` | `+3.33e-16°` |
| `143Ax143B` | `1.000000° / 1.000000°` (`-2.22e-16°`) | **`0.684170°`** | **`0.668513°`** | **`+0.015657°`** (`+0.0931σ`) | `-0.315830° / -0.331487°` | `+2.22e-16°` |
| `217Ax217B` | `1.000000° / 1.000000°` (`+0.00e+00°`) | **`0.661341°`** | **`0.652641°`** | **`+0.008700°`** (`+0.0316σ`) | `-0.338659° / -0.347359°` | `+8.88e-16°` |
| `100x143_coadd` | `1.000000° / 1.000000°` (`-4.44e-16°`) | **`0.700715°`** | **`0.668461°`** | **`+0.032254°`** (`+0.2795σ`) | `-0.299285° / -0.331539°` | `-2.22e-16°` |
| `143x217_coadd` | `1.000000° / 1.000000°` (`+0.00e+00°`) | **`0.671376°`** | **`0.661248°`** | **`+0.010128°`** (`+0.0937σ`) | `-0.328624° / -0.338752°` | `-4.44e-16°` |
| `100x217_coadd` | `1.000000° / 1.000000°` (`+2.22e-16°`) | **`0.687430°`** | **`0.667814°`** | **`+0.019616°`** (`+0.1328σ`) | `-0.312570° / -0.332186°` | `-2.22e-16°` |
| `Eskilt 2023 HFI` | `1.000000° / 1.000000°` (`+0.00e+00°`) | `0.676653°` | `0.655914°` | `+0.020739°` | (non-exhaustive windowing) | — |
| `ACT DR6 (all 5 arrays)` | `max |Δ| = 4.44e-16°` | `1.000000°` | `1.000000°` | `max |Δ| = 4.44e-16°` (exact zero) | exhaustive partition (0 out-of-window bins) | N/A (zero out-of-window bins) |

### 4.3 Model-Conditional Correlated Sharp Zero-EB Null Calibration of HiLLiPoP Odd-vs-Even Families (`N_MC = 2,000`, CORRELATED NULL SIMULATIONS)

*(Scope: tests strictly the **sharp zero-EB null** $H_0: C_\ell^{EB} = 0$, NOT arbitrary nonzero common-rotation equality without out-of-window nuisance treatment.)*

| Enumerated Diagnostic Family | Obs. Max $|Z|$ | Sim $\operatorname{std}(Z_{\rm 100AB})$ | 1-Pair `100AB` $p$ ($Z$) | MC $\ge$ Obs | **Family $p_{\rm fam}$** | **Equiv. $Z_{\rm fam}$** | MC `p95 / p99` |
|---|---:|---:|---:|---:|---:|---:|---:|
| Unfiltered 6 pairs (nominal ERR) | `3.3647` (`100Ax100B`) | `1.0779` | `0.00300` (`2.97σ`) | `46 / 2000` | **`0.02349`** | **`2.27σ`** | `3.01 / 3.70` |
| Shared 5-mode 6 pairs (nominal ERR) | `2.7813` (`100Ax100B`) | `1.0671` | `0.01049` (`2.56σ`) | `168 / 2000` | **`0.08446`** | **`1.73σ`** | `2.97 / 3.63` |
| Unfiltered 6 pairs ($\chi^2$-rescaled) | `3.0338` (`100Ax100B`) | `0.9290` | `0.00200` (`3.09σ`) | `16 / 2000` | **`0.00850`** | **`2.63σ`** | `2.40 / 2.97` |
| Shared 5-mode 6 pairs ($\chi^2$-rescaled) | `2.5077` (`100Ax100B`) | `0.9195` | `0.00650` (`2.72σ`) | `59 / 2000` | **`0.02999`** | **`2.17σ`** | `2.38 / 2.90` |
| Combined 12-test `{Unfilt, 5-mode} × 6` (nom ERR) | `3.3647` | — | — | `56 / 2000` | **`0.02849`** | **`2.19σ`** | `3.15 / 3.80` |
| Combined 18-test `{Unfilt, 5-mode, +Pk1} × 6` (nom ERR) | `3.3647` | — | — | `58 / 2000` | **`0.02949`** | **`2.18σ`** | `3.16 / 3.80` |

**Exploratory Diagnostic Conclusion:** Under the sharp zero-EB null across all enumerated model-conditional families, neither the HiLLiPoP `(143A, 143B, 217A)` Wilson-loop excursion (`p_fam = 0.01549–0.06347`, `1.86σ–2.42σ`; `0.07646` across `252` combined weighting tests) nor the `100Ax100B` odd-vs-even acoustic contrast (`p_fam = 0.02349–0.08446`, `1.73σ–2.27σ`; `0.02949` across `18` tests including Peak 1) constitutes an established $>3\sigma$ experiment-wide detection. Both remain strictly exploratory sharp zero-EB null diagnostics.

---

## Section 5: Automated Scientific Gates & In-Memory Raw-Array Negative Controls

| Negative Control | Underlying Raw Array / Artifact Mutation (In-Memory Only) | Report Dynamically Flipped | Target Gate Flipped (`PASS -> FAIL`) | Status |
|---|---|---|---|---|
| `NC1_act_peak_index_array_mutation` | Replaced raw ACT `dr6_pa6_f150` multipole array `es` with `[395, 1300]` so computed `k_phys` yields `{2,4}` vs `{3,5}` | `True` (dr6_pa6_f150 row flipped `{4,6,8,10}/{3,5,7,9}` -> `{2,4}/{3,5}`) | `G-ACT-PEAKS` (`PASS -> FAIL`) | **`PASS`** |
| `NC2_thm1_variance_factor_2x_array_mutation` | Re-drew Theorem 1 finite-sky complex noise array `cd` with erroneous `variance_factor = 1.0` (Wave-4 `2x` bug) | `True` (low-band RMS flipped `0.0002937°` -> `0.0004155°` (`E[|cd|^2]/(ScSd/N)=2.025`)) | `G-THM1-VAR` (`PASS -> FAIL`) | **`PASS`** |
| `NC3_hillipop_1deg_injection_array_mutation` | Zeroed out-of-window multipoles in `100Ax100B` `1°` injection array (`include_out_of_window=False`), collapsing contrast to `0` | `True` (`100Ax100B` contrast flipped `+0.055556°` -> `+0.000000°` (`1.000000° / 1.000000°`)) | `G-INJ-1DEG` (`PASS -> FAIL`) | **`PASS`** |
| `NC4_report_transcription_and_orientation_corruption` | Corrupted rendered Markdown low-band RMS to `0.0004155°` and re-inserted obsolete Wave-4 orientation statement | `True` (Stale RMS cell and obsolete orientation phrase injected into in-memory Markdown) | `G-ORIENT + G-TRANSCRIPTION` (`PASS -> FAIL`) | **`PASS`** |

**Clean Baseline Scientific Gates:** `8 / 8` PASS | **Frozen Wave 1–4 Immutability:** `16 / 16` files verified byte-for-byte intact.

---

## Section 6: Literature Attribution & Provenance

- **Abelian interferometric closure-phase invariants:** Thyagarajan et al., `arXiv:2108.11399`.
- **Constrained matched-filter projection:** **Erler et al. (2019, `arXiv:1809.06446`)**.
- **Stacked HFI $EB$ spectrum:** Eskilt & Komatsu (2022/2023, `arXiv:2303.15369`).
- **Real data vs simulation separation:** Every section above explicitly tags `REAL PUBLIC DATA`, `SYNTHETIC / EXACT ALGEBRA`, `EXACT LINEAR FILTER RESPONSE`, and `CORRELATED NULL SIMULATIONS`, and every table cell is rendered 100% programmatically from `wave5_closeout.json`.
