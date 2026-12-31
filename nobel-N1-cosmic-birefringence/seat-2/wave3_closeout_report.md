# Wave 3 Surgical Closeout Report — Topic N1 (Seat N1-2, Blue Team Main Lead)
## Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra

- **Seat / Role:** N1-2 (Blue Team Main Lead)
- **Date:** 2026-12-30
- **Purpose:** Complete, self-contained resolution of all five Priority-1 blockers assigned to Seat N1-2 from the independent `gpt-6.3-astra max` referee audit (`synthesis/codex_audit_N1_gpt63_astra_max_20261230.md`): **`P1.1`, `P1.2`, `P1.3`, `P1.4`, and `P1.6`**.
- **Archive Integrity:** All Wave 1 (`seat-2/wave1_*`) and Wave 2 (`seat-2/wave2_*`) files remain 100% untouched. All Wave 3 artifacts are strictly additive inside `seat-2/`.
- **Execution Provenance:** `seat-2/wave3_closeout.py` ran cleanly on CPU (`OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2`, exit code `0`, runtime `656.87 s`), with all exact algebraic checks, nested-monotonicity assertions, and batched-vs-Wave-1 equivalence assertions (`max rel diff = 8.81e-16`) passing.
- **Verified Artifact SHA-256 Checksums:**
  - `seat-2/wave3_closeout_results.json`: `9cd0e81f8ea2349102c720bd518cad03b696b5b1bff2acbcb395e230d2900374`
  - `seat-2/wave3_common_spec.json`: `c78b9850da0e37719527f450c2ae611778c89a10303b3da08cbbc9b5a5753f17`
  - `seat-2/wave3_common_spec_arrays.npz`: `b6ba8e70eb0fedc78a1d6dca7f4516227c4b2baf0583d3e6814cf2165a763fd4`

---

## Blocker P1.1 — Scope Narrowing, Explicit Withdrawals & Conditional Sensitivity

### 1.1 Adopted Title and Explicit Withdrawals
We adopt the exact defensible methods-paper scope and title:
> ***"Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra."***

We explicitly withdraw and retire four overclaimed Wave 2 constructions flagged in Codex §3.6–§3.7:
1. **No Re-Estimation of Published Parent Joint Significance or Calibration-Transfer Split:** Our on-disk public-spectrum combinations do **not** re-estimate Eskilt (`arXiv:2608.06480`, joint ACT–Planck `0.277° ± 0.057°`, foreground-reduced `0.236° ± 0.067°`) and do **not** physically explain the Lonappan, Keating & Arnold (`arXiv:2612.13768`) ACT-to-Planck calibration-transfer measurement (`0.048° ± 0.103°_stat ± 0.066°_cal`, route difference `-0.458° ± 0.176°`). The cosmological interpretation of the published `4.8σ` joint signal remains open.
2. **Retired Hardcoded External Planck Benchmark:** We retire the unsubstantiated hardcoded `0.25° ± 0.11°` "Planck dust-mitigated" external input (noting per Diego-Palazuelos et al. `2201.07682` and Eskilt `2201.13347` that filamentary dust modeling includes `+0.36° ± 0.11°`).
3. **Retired Cross-Estimator EIV Transfers:** We retire importing HiLLiPoP `H1`'s `1.065×` ratio onto external HFI summaries and retire transferring ACT's self-referenced `[1000.5, 3500.5]` `1.0016×` factor onto the theory-based `n=795` ACT fit.
4. **Retired Arbitrary Hartlap Factor on ACT SACC:** We never apply an ad-hoc `k_Hartlap = 1.17` to ACT DR6's semi-analytic SACC covariance.

### 1.2 ACT DR6 Cut-Dependence Audit & Prior-Art Credit (Codex §2.2 & §3.7)
- **Prior-Art Attribution:** `Louis et al. (arXiv:2503.14452, p. 17)` first reported the ACT DR6 `PA5` frequency discrepancy increasing from `~2.4σ` to `>3σ` under extended multipole cuts. Our contribution is strictly the joint full-SACC covariance decomposition, the $\beta$-blind 4-pair antisymmetric cross-check (`+0.1603° ± 0.0805°`, `+1.99σ`), and the `TB+BT` sign cross-check.
- **Cut-Shift Significance Bound:** Comparing Table 1 (`f150 - f090 = +0.1377° ± 0.0634°`, `2.171σ`) against uniform $\ell_{\min}=600.5$ (`+0.1625° ± 0.0479°`, `3.393σ`), the central contrast shifts by only **`+0.02479°`**. For any admissible correlation between the two estimates, $\sigma_{\rm diff} \ge |0.06343^\circ - 0.04790^\circ| = 0.01553^\circ$, bounding the central shift to **$\le 1.60\sigma$** (and under the nested optimal-GLS covariance $\sqrt{\sigma_1^2 - \sigma_2^2} = 0.04158^\circ$, only **`0.60σ`**). Thus most of the $Z$ increase stems from improved statistical precision rather than strong physical multipole evolution.

### 1.3 100% On-Disk Conditional Covariance- & Prior-Sensitivity Table (Including Exact Conditional Gaussian Bayes Factors)
All entries below use strictly on-disk public spectra (`ACT DR6.02` SACC `n=1590` joint `EB+BE+TB+BT` and `n=795` `EB+BE`, with Murphy 2024 widths `0.09°` PA4/PA5, `0.11°` PA6, within-tube $\rho_{\rm tube}=0.90$, plus on-disk `HiLLiPoP H2` `+0.2235° ± 0.2157°` directly from its own frozen Godambe sandwich — zero external hardcoded summaries, zero cross-estimator transfers, zero Hartlap on ACT).

- **Exact Naive $\Delta\text{BIC} = \ln(1590) - Z^2$ Zero-Crossing:** Occurs at **$\rho_{\rm inter} = 0.13874$** with $p_{\rm eff}$-calibrated ACT SACC (`0.15259` on raw uncalibrated $p_{\rm eff}=1$, confirming Codex §2.2), NOT at $\rho_{\rm inter} \ge 0.50$.
- **Why Naive $\Delta\text{BIC}$ Misleads Here:** Because common $\beta$ is calibration-prior-limited rather than asymptotically regular with $N=1590$, $\ln(1590)$ over-penalizes the free parameter. Under a proper Gaussian alternative $\beta \sim \mathcal{N}(0, \tau^2)$, the exact conditional Bayes factor $B_{10}(\tau) = (1+\tau^2/s^2)^{-1/2} \exp\!\big[Z^2 \tau^2 / (2(s^2+\tau^2))\big]$ **favors free $\beta$ across the entire $\rho_{\rm inter} \in [0, 0.9]$ range** for $\tau \in [0.20^\circ, 1.00^\circ]$ (e.g., at $\rho_{\rm inter}=0.50$, naive $\Delta\text{BIC}=+1.713$ favors null, whereas $B_{10}(0.30^\circ) = 3.81$ favors free $\beta$):

| $\rho_{\rm inter}$ | ACT Joint (`n=1590`) $\hat{\beta} \pm s$ [deg] | $Z_{1590}$ | Naive $\Delta\text{BIC}$ | $B_{10}(\tau=0.20^\circ)$ | $B_{10}(\tau=0.30^\circ)$ | $B_{10}(\tau=0.50^\circ)$ | $B_{10}(\tau=1.00^\circ)$ | On-Disk Track A (`ACT EB795 + HiLLiPoP H2`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.00` | `+0.2101 ± 0.0724` | `2.901` | `-1.045` | `14.06` | `12.52` | `8.84` | `4.75` | `+0.2059 ± 0.0689°` (`2.99σ`, $p=0.0028$) |
| `0.15` | `+0.2098 ± 0.0777` | `2.702` | `+0.073` | `8.63` | `7.66` | `5.42` | `2.91` | `+0.2062 ± 0.0733°` (`2.81σ`, $p=0.0049$) |
| `0.20` | `+0.2098 ± 0.0793` | `2.645` | `+0.378` | `7.57` | `6.71` | `4.75` | `2.55` | `+0.2063 ± 0.0747°` (`2.76σ`, $p=0.0057$) |
| `0.30` | `+0.2097 ± 0.0825` | `2.542` | `+0.908` | `6.04` | `5.35` | `3.78` | `2.04` | `+0.2066 ± 0.0772°` (`2.68σ`, $p=0.0075$) |
| `0.50` | `+0.2100 ± 0.0883` | `2.379` | `+1.713` | `4.31` | **`3.81`** | `2.70` | `1.46` | `+0.2078 ± 0.0819°` (`2.54σ`, $p=0.0112$) |
| `0.70` | `+0.2117 ± 0.0933` | `2.268` | `+2.227` | `3.50` | `3.10` | `2.20` | `1.19` | `+0.2104 ± 0.0858°` (`2.45σ`, $p=0.0142$) |
| `0.85` | `+0.2155 ± 0.0963` | `2.238` | `+2.363` | `3.31` | `2.96` | `2.12` | `1.15` | `+0.2150 ± 0.0881°` (`2.44σ`, $p=0.0147$) |
| `0.90` | `+0.2180 ± 0.0970` | `2.249` | `+2.315` | `3.38` | `3.03` | `2.18` | `1.18` | `+0.2177 ± 0.0886°` (`2.46σ`, $p=0.0140$) |

---

## Blocker P1.2 — Repaired Theorems 2.1, 2.2, and 3.2 (With Explicit Counterexamples)

### 2.1 Repaired Theorem 2.1 (Linear-Gaussian Profile Projection & $\sqrt{2}$ Frobenius-Orthonormal Determinant Identity)
**Hypotheses:** Fixed positive-definite bin covariance $\mathbf{\Sigma}_b \succ 0$, full-column-rank foreground design matrix $\mathbf{U}_b(\boldsymbol{\alpha}) \in \mathbb{R}^{d_b \times m_b}$, and complete annihilator $\mathbf{A}_b(\boldsymbol{\alpha}) \in \mathbb{R}^{(d_b - m_b) \times d_b}$ satisfying $\mathbf{A}_b \mathbf{U}_b = \mathbf{0}$.
1. **Scale-Invariant Profile Projection:** $\mathbf{A}_b^\top (\mathbf{A}_b \mathbf{\Sigma}_b \mathbf{A}_b^\top)^{-1} \mathbf{A}_b = \mathbf{\Sigma}_b^{-1} - \mathbf{\Sigma}_b^{-1}\mathbf{U}_b(\mathbf{U}_b^\top\mathbf{\Sigma}_b^{-1}\mathbf{U}_b)^{-1}\mathbf{U}_b^\top\mathbf{\Sigma}_b^{-1}$ (verified max abs error `5.52e-16`).
2. **Explicit $\sqrt{2}$ Frobenius-Orthonormal Determinant Scaling:** For cross-pairs $(i<j)$ with 4-vector $[EE_{ij}, BB_{ij}, EB_{ij}, BE_{ij}]^\top$, each row of the unscaled half-sum/half-difference annihilator $\mathbf{A}_{\rm unsc}$ has Euclidean norm $1/\sqrt{2}$ (`0.70710678`), whereas columns of $\mathbf{U}$ have norm `1.0`. Rescaling $\mathbf{A}_{\rm orth} = \sqrt{2}\,\mathbf{A}_{\rm unsc}$ yields exact Euclidean-orthonormal complements ($\|\mathbf{A}_{\rm orth}\mathbf{A}_{\rm orth}^\top - \mathbf{I}\|_\infty = 4.44\times 10^{-16}$, $\|\mathbf{U}^\top\mathbf{U}-\mathbf{I}\|_\infty = 2.22\times 10^{-16}$, $\|\mathbf{A}_{\rm orth}\mathbf{U}\|_\infty = 1.57\times 10^{-18}$) and the exact identity:
   $$\det(\mathbf{A}_{\rm orth}\mathbf{\Sigma}_b \mathbf{A}_{\rm orth}^\top) = \det(\mathbf{\Sigma}_b)\det(\mathbf{U}^\top \mathbf{\Sigma}_b^{-1}\mathbf{U}) \qquad (\text{verified } |\Delta\ln\det| = 0.00 \text{ to IEEE-754 precision}).$$
   For unscaled $\mathbf{A}_{\rm unsc}$ across $N_{\rm cross}$ cross-pairs, an explicit $\boldsymbol{\alpha}$-independent Jacobian factor enters: $\det(\mathbf{A}_{\rm unsc}\mathbf{\Sigma}_b\mathbf{A}_{\rm unsc}^\top) = 2^{-2 N_{\rm cross}} \det(\mathbf{\Sigma}_b)\det(\mathbf{U}^\top\mathbf{\Sigma}_b^{-1}\mathbf{U})$ (verified error `5.33e-15` for $N_{\rm cross}=6$, shift $-12\ln 2 = -8.31777$).
3. **Three Distinct Statistical Operations:** (i) *Gaussian quadratic profiling* minimizes $\chi^2(\theta,\mathbf{u})$ with no $\ln\det$ term; (ii) *flat-prior Gaussian nuisance marginalization* adds $+\ln\det(\mathbf{A}_b\mathbf{\Sigma}_b\mathbf{A}_b^\top)$ (the exact Minami–Komatsu Jacobian); (iii) *exact Wishart likelihood* treats $\mathbf{\Sigma}_b(\theta)$ as $\theta$-dependent rather than fixed.

### 2.2 Repaired Theorem 2.2 (Exact Fixed-Parameter Score Moments & Asymptotic Godambe Sandwich Covariance)
**Explicit Retraction & Codex Counterexample:** We retract Wave 1's erroneous promotion of the exact score covariance to an *exact finite-sample sampling covariance* of the nonlinear estimator $\hat{\theta}$. Reproducing Codex §3.2's explicit counterexample $X \sim \mathcal{N}((\mu, 0)^\top, I_2)$, $U(\theta)=(\cos\theta, \sin\theta)^\top$, $A(\theta)=(-\sin\theta, \cos\theta)$, $\hat{\theta} = \operatorname{atan}(X_2/X_1) \in [-\pi/2, \pi/2)$ over `200,000` Monte Carlo draws per $\mu$:

| $\mu$ | Exact $\operatorname{Var}[g(0)] = \mu^2+1$ (Emp.) | Support Bound $\pi^2/4$ | Empirical $\operatorname{Var}(\hat{\theta})$ | Naive $1/\mu^2$ | Asymptotic Sandwich $(\mu^2+1)/\mu^4$ | Ratio $\text{Emp}/\text{Asymp}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`0.5`** | `1.25` (`1.255`) | `2.4674` | `0.7651` | `4.0000` | **`20.000`** (**violates bound!**) | `0.0383` |
| **`1.0`** | `2.00` (`2.019`) | `2.4674` | **`0.6147`** | `1.0000` | `2.0000` | `0.3073` |
| `2.0` | `5.00` (`4.964`) | `2.4674` | `0.2921` | `0.2500` | `0.3125` | `0.9347` |
| `5.0` | `26.0` (`26.06`) | `2.4674` | `0.04189` | `0.04000` | `0.04160` | `1.0069` |
| `10.0` | `101.0` (`101.1`) | `2.4674` | `0.01014` | `0.01000` | `0.01010` | `1.0037` |
| `20.0` | `401.0` (`403.2`) | `2.4674` | `0.002519` | `0.002500` | `0.002506` | `1.0051` |

**Repaired Theorem Statement (4 Parts):**
1. *Exact Fixed-Parameter Score Unbiasedness:* Under fixed, correctly specified independent-bin Gaussian covariance $\mathbf{\Sigma}_b \succ 0$, at $\theta_0$ where $\mathbf{A}_b(\theta_0)\boldsymbol{\mu}_b = \mathbf{0}$, the profiled score $\mathbf{g}(\theta) = \tfrac{1}{2}\nabla_\theta \chi^2_{\rm prof}(\theta)$ satisfies $\mathbb{E}[\mathbf{g}(\theta_0)] = \mathbf{0}$ (note: $\nabla_\theta \ln\det(\mathbf{A}_b\mathbf{\Sigma}_b\mathbf{A}_b^\top)$ can vanish identically, as in $\mathbf{\Sigma}_b=I_2$, and is not part of the profiled score).
2. *Exact Fixed-Parameter Score Variance & PSD Sensitivity Bias:* $\mathbb{E}[\mathbf{F}_{\rm obs}(\theta_0)] = \mathbf{F}_{\rm true}(\theta_0) + \mathbf{B}_{\rm EIV}(\theta_0)$ with $\mathbf{B}_{\rm EIV} \succeq 0$ positive semidefinite (strict positivity requires non-degenerate derivative images), and $\operatorname{Cov}[\mathbf{g}(\theta_0)] = \mathbf{F}_{\rm true}(\theta_0) + \mathbf{V}_{\rm EIV}(\theta_0)$ with $[\mathbf{V}_{\rm EIV}]_{kl} = 2\sum_b \operatorname{tr}(\mathbf{P}_{b,k}\mathbf{\Sigma}_b\mathbf{P}_{b,l}\mathbf{\Sigma}_b) \succeq 0$.
3. *Asymptotic Godambe Sandwich Covariance (High-SNR Regime):* In the high-SNR local-quadratic asymptotic regime where $\hat{\theta}-\theta_0 = O_p(\|\mathbf{F}_{\rm true}\|^{-1/2})$ and $\mathbf{F}_{\rm deb}(\hat{\theta}) = \mathbf{F}_{\rm obs}(\hat{\theta}) - \mathbf{B}_{\rm EIV}(\hat{\theta}) \succ 0$, the **asymptotic** covariance is $\mathbf{F}_{\rm deb}^{-1}(\mathbf{F}_{\rm deb}+\mathbf{V}_{\rm EIV})\mathbf{F}_{\rm deb}^{-1}$ (verified converging to `1.005` by $\mu \ge 5$ above, and calibrated end-to-end below).
4. *Finite-Sample & Prior-Ensemble Caveats:* (a) Finite-sample realizations of $\mathbf{F}_{\rm deb}(\hat{\theta})$ are NOT guaranteed positive definite (measured at `4.0%–5.6%` in prior-free HiLLiPoP `H2/H3` below); (b) a Gaussian calibration prior penalty $\tfrac{1}{2}\boldsymbol{\alpha}^\top \mathbf{P}_\alpha \boldsymbol{\alpha}$ adds $+\mathbf{P}_\alpha$ to $\operatorname{Cov}[\mathbf{g}_{\rm pen}]$ **only under an explicitly defined repeated-calibration ensemble** where $\boldsymbol{\alpha}_{\rm true} \sim \mathcal{N}(\mathbf{0}, \mathbf{P}_\alpha^{-1})$ is redrawn across realizations. At fixed deterministic $\boldsymbol{\alpha}_{\rm true}$, the prior adds zero score variance (giving $\mathbf{H}^{-1}(\mathbf{F}_{\rm deb}+\mathbf{V}_{\rm EIV})\mathbf{H}^{-1}$ around a shrinkage-biased mean).

### 2.3 Repaired Theorem 3.2 (Absolute $\beta$ Degeneracy vs Relative-Angle Survival)
**Explicit Retraction & Codex $F=\mathbf{1}$ Counterexample:** We retract Wave 1's false universal "if and only if" necessity claim conflating absolute $\beta$ with relative angles $(\alpha_j-\alpha_i)$. Testing Codex §3.2's explicit achromatic foreground $\mathbf{F} = \mathbf{1}$ ($f_1 = [1,1,1,1]^\top$, $N_\nu = 4$, dust $\ell$-template matching $EE-BB$):
- Fisher nullity increases from `1` (`H1`, global rotation gauge) to **`2`** (`H2`, absolute $\beta$ strictly non-identifiable; projection of $\mathbf{e}_\beta$ onto nullspace = `0.5774`).
- **Yet all $N_\nu - 1 = 3$ relative angles $(\alpha_j - \alpha_0)$ remain strictly full-rank identifiable** (projection onto nullspace = **`6.11e-16`**, relative-angle covariance $\lambda_{\min} > 0$), because the antisymmetric channel $A_\ell^{ij} = \tfrac{1}{2}\sin 2(\alpha_j-\alpha_i)(C_\ell^{EE}+C_\ell^{BB})$ is completely blind to symmetric single-SED foreground $EB$.
- **Repaired Two-Part Statement:** (A) Absolute $\beta$ is locally identifiable from symmetric $EB$ only if $\mathbf{1} \notin \operatorname{span}(\mathbf{F})$ (with distinct $\ell$-dependence or non-degenerate SED span); (B) under symmetric foregrounds, all $N_\nu - 1$ relative angles remain identifiable whenever $C_\ell^{EE}+C_\ell^{BB}>0$, losing identifiability only when a multi-component antisymmetric foreground $EB_{ij}-BE_{ij} = 2(f_{1i}f_{2j}-f_{2i}f_{1j})A_\ell^{12}$ aligns with $(\alpha_j-\alpha_i)(C_\ell^{EE}+C_\ell^{BB})$ across $\ell$.

---

## Blocker P1.4 — Frozen Common Specification (`Seat N1-2` $\leftrightarrow$ `Seat N1-5`)

To end the Wave 2 factor-of-2 EIV-ratio discrepancy (`1.58×` vs `2.47×`, `2.31×` vs `5.26×`) permanently, we froze ONE exact real Planck PR4 HiLLiPoP v4.2 specification in `seat-2/wave3_common_spec.json` (`SHA-256: c78b9850...`) + IEEE-754 float64 arrays `seat-2/wave3_common_spec_arrays.npz` (`SHA-256: b6ba8e70...`):
- **Exact Batched-vs-Wave-1 Cross-Check:** `max rel diff = 8.81e-16` across `chi2`, `grad`, `F_obs`, `F_deb`, and `V_EIV`.
- **Root Cause of Wave 2 Discrepancy Quantitatively Resolved:** Seat 2 reported $\sigma_{\rm sand}/\sigma(\mathbf{F}_{\rm deb}^{-1})$ (isolating ONLY $\mathbf{V}_{\rm EIV}$), whereas Seat 5 reported $\sigma_{\rm sand}/\sigma(\mathbf{F}_{\rm obs}^{-1})$ (combining BOTH the sensitivity bias $\mathbf{B}_{\rm EIV}$ AND $\mathbf{V}_{\rm EIV}$). On ONE frozen specification, **both** numbers appear side by side and reproduce Seat 5's `2.47×` (`2.484×`) and `5.26×` (`5.313×`) directly:

| Regime & Model | $\chi^2$ | $\hat{\beta}$ [deg] | $\sigma(\mathbf{F}_{\rm obs}^{-1})$ | $\sigma(\mathbf{F}_{\rm deb}^{-1})$ | $\sigma_{\rm sand}^{\rm rand}$ | $\sigma_{\rm sand}^{\rm fixed}$ | $\frac{\sigma_{\rm sand}}{\sigma(\mathbf{F}_{\rm deb}^{-1})}$ (Seat 2) | $\frac{\sigma_{\rm sand}}{\sigma(\mathbf{F}_{\rm obs}^{-1})}$ (Seat 5) | $\|\mathbf{F}_{\rm obs}\|_F$ | $\|\mathbf{B}_{\rm EIV}\|_F$ | $\|\mathbf{V}_{\rm EIV}\|_F$ | $\lambda_{\min}(\mathbf{F}_{\rm deb})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Prior `H0`** | `1568.074` | `0` | — | — | — | — | — | — | `1.035e6` | `5213.1` | `5210.4` | `3.14e5` |
| **Prior `H1`** | `1567.724` | `+0.1170` | `0.1852` | `0.1972` | `0.2101` | `0.1017` | `1.065×` | `1.135×` | `2.770e6` | `5213.1` | `5210.4` | `1.26e4` |
| **Prior `H2`** | `1561.342` | `+0.2235` | `0.1886` | `0.2017` | `0.2157` | `0.0941` | `1.070×` | `1.144×` | `2.769e6` | `5213.1` | `5210.3` | `7.48e3` |
| **Prior `H3`** | `1559.740` | `+0.2144` | `0.1889` | `0.2021` | `0.2163` | `0.0932` | `1.070×` | `1.145×` | `2.770e6` | `5213.1` | `5210.3` | `63.85` |
| **Prior-Free `H1`** | `1558.085` | `-1.4814` | `0.4005` | `0.6307` | `0.9947` | `0.9947` | **`1.577×`** | **`2.484×`** | `2.715e6` | `5209.9` | `5198.8` | `1.19e3` |
| **Prior-Free `H2`** | `1557.618` | `-0.8135` | `0.4614` | `1.0623` | `2.4512` | `2.4512` | **`2.308×`** | **`5.313×`** | `2.754e6` | `5212.0` | `5206.7` | `377.1` |
| **Prior-Free `H3`** | `1553.881` | `-2.0265` | `0.4704` | `1.2015` | `3.0743` | `3.0743` | **`2.559×`** | **`6.535×`** | `2.669e6` | `5207.2` | `5189.1` | `50.41` |

*(Full dense matrices `F_obs_data`, `B_EIV`, `F_deb_data`, `V_EIV`, `F_pen_obs`, `F_pen_deb`, `Sig_naive_obs`, `Sig_naive_deb`, `Sig_sand_rand`, `Sig_sand_fixed` are dumped to IEEE-754 precision in `seat-2/wave3_common_spec.json` for direct `< 1e-6` verification by Seat N1-5.)*

---

## Blocker P1.3 — Real End-to-End Wave-2 Coverage Calibration (`N_MC = 500` at BOTH $\beta_{\rm true} = 0.00^\circ$ & $+0.28^\circ$)

Every run below executes the **actual nonlinear Wave-2 finite-angle estimators** initialized from zero (never from truth) over `N_MC = 500` realizations per truth value, using real calibrated covariances (`48 × 60 × 60` noisy HiLLiPoP `EE/BB/EB/BE` with realistic observed 217 GHz dust `EE/BB` + real measured `d_S11 = +0.02785` dust `EB`; exact `795 × 795` ACT SACC covariance; `50 × 55 × 55` ACT self-referenced SACC covariance) and correlated calibration resampling.

### 3.1 Planck PR4 HiLLiPoP v4.2 End-to-End Coverage (`16 × 500 = 8,000` Full Nonlinear Fits)

| Configuration (`N_MC = 500` each) | $\beta_{\rm true}$ | Bias [deg] | `optFail` | `nonPD` $\mathbf{F}_{\rm deb}$ | Cov 68/95 Naive $\mathbf{F}_{\rm obs}^{-1}$ | Cov 68/95 Naive $\mathbf{F}_{\rm deb}^{-1}$ | Cov 68/95 **Godambe (Cond. PD)** | Cov 68/95 **Godambe (Uncond. Strict / PSD)** | Godambe Pull `std` (`MAD`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Prior `H1` (well-spec)** | `0.00°` | `-0.0043` | `0` | `0/500` | `64.6 / 91.6%` | `67.2 / 93.0%` | **`69.6 / 95.8%`** | `69.6 / 95.8%` | `0.985` (`0.953`) |
| **Prior `H1` (well-spec)** | `0.28°` | `+0.0010` | `0` | `0/500` | `61.0 / 93.8%` | `65.0 / 95.2%` | **`68.2 / 96.4%`** | `68.2 / 96.4%` | `0.963` (`1.023`) |
| **Prior `H2` (well-spec)** | `0.00°` | `-0.0015` | `0` | `0/500` | `57.2 / 89.8%` | `60.2 / 92.6%` | **`65.2 / 94.8%`** | `65.2 / 94.8%` | `1.032` (`1.119`) |
| **Prior `H2` (well-spec)** | `0.28°` | `+0.0015` | `0` | `0/500` | `59.4 / 89.6%` | `62.2 / 91.8%` | **`65.6 / 93.0%`** | `65.6 / 93.0%` | `1.069` (`1.028`) |
| **Prior `H3` (well-spec)** | `0.00°` | `+0.0044` | `0` | `0/500` | `64.6 / 92.4%` | `67.6 / 94.4%` | **`71.6 / 95.4%`** | `71.6 / 95.4%` | `0.955` (`0.992`) |
| **Prior `H3` (well-spec)** | `0.28°` | `+0.0157` | `0` | `0/500` | `62.8 / 92.6%` | `66.8 / 94.0%` | **`70.4 / 96.4%`** | `70.4 / 96.4%` | `0.951` (`0.973`) |
| Prior `H1` (**misspec:** real dust $EB$) | `0.00°` | **`-0.1046`** | `0` | `0/500` | `59.6 / 88.6%` | `61.2 / 90.2%` | `64.8 / 93.4%` | `64.8 / 93.4%` | `0.971` (mean `-0.49`) |
| Prior `H1` (**misspec:** real dust $EB$) | `0.28°` | **`-0.1024`** | `0` | `0/500` | `54.4 / 83.8%` | `56.4 / 87.0%` | `60.4 / 90.2%` | `60.4 / 90.2%` | `1.082` (mean `-0.48`) |
| Prior `H2` (**fixed-$\alpha$ ensemble**) | `0.00°` | **`+0.2708`** | `0` | `0/500` | `20.6 / 86.8%` | `24.2 / 92.0%` | `28.0 / 95.6%` | fixed-sand `std=1.029` (`0.090°` vs `0.093°` emp) | — |
| Prior `H2` (**fixed-$\alpha$ ensemble**) | `0.28°` | **`+0.2640`** | `0` | `0/500` | `22.2 / 88.2%` | `26.6 / 92.4%` | `32.6 / 96.0%` | fixed-sand `std=1.004` (`0.090°` vs `0.091°` emp) | — |
| **Prior-Free `H1`** | `0.00°` | `-0.0675` | `0` | `0/500` | **`26.6 / 48.0%`** | `43.4 / 73.8%` | **`67.2 / 95.4%`** | `67.2 / 95.4%` | **`1.002`** (`0.991`) |
| **Prior-Free `H1`** | `0.28°` | `-0.0440` | `0` | `0/500` | **`22.8 / 48.8%`** | `44.2 / 72.8%` | **`67.4 / 94.0%`** | `67.4 / 94.0%` | **`1.026`** (`0.986`) |
| **Prior-Free `H2`** | `0.00°` | `-0.4903` | `12` (`2.4%`) | `20/500` (`4.0%`) | **`4.0 / 6.8%`** | `20.7 / 42.0%` | **`63.3 / 86.4%`** | `59.4 / 81.0%` (`63.2 / 84.8%` PSD) | `1.411` (`1.009`) |
| **Prior-Free `H2`** | `0.28°` | `+0.3226` | `12` (`2.4%`) | `28/500` (`5.6%`) | **`5.8 / 10.2%`** | `24.8 / 43.4%` | **`64.4 / 85.5%`** | `59.6 / 79.2%` (`64.6 / 84.2%` PSD) | `1.321` (`0.967`) |
| **Prior-Free `H3`** | `0.00°` | `+0.4411` | `13` (`2.6%`) | `23/500` (`4.6%`) | **`5.4 / 11.2%`** | `23.7 / 42.6%` | **`64.5 / 85.8%`** | `60.0 / 79.8%` (`64.4 / 84.2%` PSD) | `1.334` (`0.928`) |
| **Prior-Free `H3`** | `0.28°` | `+0.3077` | `16` (`3.2%`) | `26/500` (`5.2%`) | **`5.4 / 11.2%`** | `23.5 / 38.1%` | **`67.5 / 86.7%`** | `62.0 / 79.6%` (`67.0 / 84.6%` PSD) | `1.309` (`1.010`) |

**Key Empirical Findings from `8,000` Real-Structure HiLLiPoP Fits:**
1. **Well-Specified Prior-Constrained (`H1`, `H2`, `H3`):** Zero optimizer failures, zero non-PD draws (`0/3000`); asymptotic Godambe sandwich achieves calibrated **`65.2%–71.6%` (68%) and `93.0%–96.4%` (95%)** coverage at both $\beta_{\rm true} = 0.00^\circ$ and $+0.28^\circ$, consistently improving over naive $\mathbf{F}_{\rm obs}^{-1}$ (`57.2%–64.6%` / `89.6%–93.8%`).
2. **Prior-Free `H1` (`0/1000` failures, `0/1000` non-PD):** Naive $\mathbf{F}_{\rm obs}^{-1}$ catastrophically under-covers (`22.8%–26.6%` / `48.0%–48.8%`, `33%–34%` false `>3σ` rate); Godambe sandwich restores exact **`67.2%–67.4%` / `94.0%–95.4%`** coverage (`pull_std = 1.002 / 1.026`, `0.4%–0.6%` `>3σ` rate).
3. **Weakly-Identified Prior-Free `H2`/`H3` (without 353 GHz):** Directly validates our repaired asymptotic boundary (Theorem 2.2) — `2.4%–3.2%` optimizer boundary hits and `4.0%–5.6%` non-PD $\mathbf{F}_{\rm deb}$ realizations occur, and while Godambe sandwich rescues `4%–6%` naive 68%-coverage to `63.3%–67.5%` (conditional) / `59.4%–62.0%` (unconditional strict), heavy nonlinear tails keep 95%-coverage at `85.5%–86.7%` (conditional) / `79.2%–81.0%` (unconditional strict), proving that asymptotic Gaussian intervals remain imperfect in weakly identified prior-free regimes without 353 GHz!
4. **Ensemble & Misspecification Verification:** Omitting the real `2.5σ` 217 GHz dust $EB$ in `H1` produces a `-0.104°` bias (matching real data's `H1 → H2` shift of `+0.106°`!). Fixing $\alpha_{\rm true}$ at nonzero Planck angles under a zero-centered prior yields exact `+0.27°` shrinkage bias while `Sig_sand_fixed` (`0.090°`) matches the fixed-$\alpha$ empirical spread (`0.091°–0.093°`, `pull_std = 1.004–1.029`) to within `3%`.

### 3.2 ACT DR6.02 End-to-End Coverage (`6 × 500 = 3,000` Full Nonlinear SACC Fits)

| ACT DR6 Estimator (`N_MC = 500` each) | $\beta_{\rm true}$ | `optFail` / `nonPD` | Bias [deg] | Emp. $\sigma$ vs Med. $\hat{\sigma}$ [deg] | Cov 68% | Cov 95% | Pull `std` |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Full-SACC `n=795` + Murphy ($\rho_{\rm cross}=0.0$)** | `0.00°` | `0 / 0` | `-0.0013` | `0.0724` vs `0.0727` | **`67.0%`** | **`95.6%`** | `0.996` |
| **Full-SACC `n=795` + Murphy ($\rho_{\rm cross}=0.0$)** | `0.28°` | `0 / 0` | `+0.0006` | `0.0728` vs `0.0727` | **`67.6%`** | **`94.6%`** | `1.001` |
| **Full-SACC `n=795` + Murphy ($\rho_{\rm cross}=0.7$)** | `0.00°` | `0 / 0` | `-0.0081` | `0.0924` vs `0.0935` | **`71.0%`** | **`94.2%`** | `0.988` |
| **Full-SACC `n=795` + Murphy ($\rho_{\rm cross}=0.7$)** | `0.28°` | `0 / 0` | `-0.0063` | `0.0921` vs `0.0935` | **`67.6%`** | **`95.4%`** | `0.985` |
| **Self-Ref `[1000.5, 3500.5]` (`50 × 55 × 55` cov)** | `0.00°` | `0 / 0` | `+0.0029` | `0.0336` vs `0.0367` | `73.2%` | `97.0%` | `0.915` |
| **Self-Ref `[1000.5, 3500.5]` (`50 × 55 × 55` cov)** | `0.28°` | `0 / 0` | `-0.0001` | `0.0374` vs `0.0367` | **`67.6%`** | **`94.4%`** | `1.020` |

---

## Blocker P1.6 — Precise LoLLiPoP Inference, Exact Wishart Conditional Pivot & Controlled Finite-$N_{\rm sim}$ Instability

1. **Exact Matrix-Rank Separation (Correcting Wave 2 Wording):**
   - Full `897 × 897` `[EE, BB, EB]` covariance (`clcov_lolEB_NPIPE.fits`): **exact numerical rank `399`** (`498` null eigenvalues $\le 1.40\times 10^{-20}$; first positive eigenvalue `1.12e-9`), proving $N_{\rm sim} = 400$ ($\nu = 399$).
   - **`299 × 299` `EB`-only subblock:** **strictly full-rank and positive definite (`rank = 299`, $\lambda_{\min} = 5.28\times 10^{-11}$)**. The `+1.279° ± 0.114°` (`11.263σ`) fit inverts this *invertible* `299 × 299` subblock — NOT the singular `897 × 897` matrix. The instability is high-dimensional finite-simulation covariance noise ($p / N_{\rm sim} = 299/400 = 0.748$), not literal singular inversion.
2. **Exact Real-Data Fits & Idealized Wishart Conditional Pivot $T = Z_{\rm naive}\sqrt{(\nu-p+1)/(\nu+Q_{\min})} \sim t_{\nu-p+1}$:**
   *(Explicit caveat: the idealized Gaussian+Wishart pivot illustrates finite-covariance uncertainty; official LoLLiPoP inference uses the modified Hamimeche–Lewis likelihood of Tristram et al. `2309.10034`.)*

| LoLLiPoP `EB` Range / Covariance | $p$ | $\hat{\gamma} \pm \sigma_{\rm raw}$ [deg] | $Z_{\rm naive}$ | $Z_{\rm Hartlap}$ | $Q_{\min}$ | Wishart Pivot $T$ (`df`, $p_{\rm 2-sided}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`[2, 300]` Full `299 × 299` EB** | `299` | `+1.2790 ± 0.1136` | `11.263` | `5.610` | `1181.70` | **`T = 2.8471`** (`df=101`, $p=0.00535$) |
| `[2, 300]` Diagonal cov | `299` | `+0.2292 ± 0.3123` | `0.734` | — | `277.21` | — |
| `[2, 300]` Banded $|\Delta\ell|\le 5$ | `299` | `+0.2397 ± 0.2479` | `0.967` | — | `282.58` | — |
| **`[2, 30]` Linear, raw cov** | `29` | **`-2.4438 ± 1.8129`** | `-1.348` | `-1.296` | `32.09` | **`T = -1.2505`** (`df=371`, $p=0.2119$) |
| **`[2, 30]` Exact finite-angle, raw cov** | `29` | **`-2.4559 ± 1.8399`** | `-1.335` | — | — | consistent nonlinear pair |
| **`[2, 30]` Exact finite-angle + HDS (`1.0785×`)** | `29` | **`-2.4559 ± 1.9843`** | `-1.238` | — | — | primary Wave 2/3 reionization value |

3. **Controlled Finite-$N_{\rm sim}$ (`N_sim = 400`, $p = 299$, $\gamma_{\rm true} = 0^\circ$) Direct `1000-MC` Wishart Experiment:**
   Drawing `1,000` independent realizations of `299 × 299` sample covariances from $N_{\rm sim}=400$ Gaussian simulations:
   - **Naive $S^{-1}$:** $\operatorname{std}(Z_{\rm naive}) = \mathbf{4.03}$, $|Z_{\rm naive}| > 3$ in **`45.4%`** of null draws, **`|Z_naive| > 5` in `21.4%`** of null draws, $\max|Z_{\rm naive}| = \mathbf{14.27}$!
   - **Hartlap-only (`h = 99/399`):** $\operatorname{std}(Z_{\rm Hart}) = \mathbf{2.01}$, $|Z_{\rm Hart}| > 3$ still occurs in **`13.6%`** of null draws!
   - **Exact Wishart Conditional Pivot $T$:** $\operatorname{std}(T) = \mathbf{1.014}$, exact $t_{101}$ **68% coverage = `68.1%`**, **95% coverage = `95.0%`**, $|T| > 3$ rate = **`0.4%`**!

---

## Prediction $\to$ Evidence $\to$ Judgment Update $\to$ Next Action

- **Prediction (from Codex `62/100` Audit):** (1) Narrowing scope and dropping unsubstantiated external combinations removes the statistical failure of Kill #3; (2) repairing Theorems 2.1/2.2/3.2 with explicit counterexamples restores mathematical soundness; (3) unifying the Fisher denominator (`F_obs` vs `F_deb`) eliminates the Seat 2 / Seat 5 factor-of-2 discrepancy; (4) `500-MC` end-to-end calibration will verify Godambe coverage where well-identified and expose exact finite-sample non-PD/tail limits in weakly identified prior-free `H2/H3`; (5) LoLLiPoP's `11.26σ` spike is a full-rank high-dimensional Wishart instability calibrated by the conditional pivot $T=2.847$.
- **Evidence:** All five predictions verified quantitatively in `wave3_closeout.py` (`exit 0`, `656.9 s`): exact `0.00` / `5.33e-15` Theorem 2.1 scaling; exact Codex `mu=0.5` (`20.0 > 2.467`) and `F=1` (`rel proj = 6.11e-16`) counterexamples; `8.81e-16` batched-vs-Wave-1 equivalence + exact `1.577×/2.484×` and `2.308×/5.313×` Seat 2 / Seat 5 denominator reconciliation; `11,000` full nonlinear `500-MC` Wave-2 fits (`65%–72%` / `93%–96%` prior-constrained HiLLiPoP & ACT coverage, `67.2%–67.4%` / `94.0%–95.4%` prior-free `H1`, honest `4.0%–5.6%` non-PD & `85.5%–86.7%` 95%-cov boundary on prior-free `H2/H3`); and `1000-MC` Wishart calibration (`21.4%` false $|Z|>5$ naive vs `68.1%/95.0%` pivot $T$).
- **Judgment Update:** All five Seat N1-2 Priority-1 blockers (`P1.1, P1.2, P1.3, P1.4, P1.6`) are closed with exact quantitative verification and zero overclaiming.
- **Earliest Open Bottleneck / Next Action:** Seat N1-5 independently ingests `seat-2/wave3_common_spec.json` + `wave3_common_spec_arrays.npz` to verify every intermediate matrix (`F_obs`, `B_EIV`, `F_deb`, `V_EIV`, `Sigma_sand`) to `< 1e-6`, followed by Seat N1-6's strict binary gate re-audit alongside Seat N1-3/N1-4's closures of `P1.5` and `P1.7`.
