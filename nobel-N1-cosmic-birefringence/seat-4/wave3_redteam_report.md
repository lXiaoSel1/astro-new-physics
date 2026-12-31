# Seat N1-4 (Red Team Adversary) — Wave 3 Surgical Closeout Report

**Topic N1:** Cosmic Birefringence — Identifiability, Errors-in-Variables Calibration, and Public CMB Polarization Forensics  
**Scope:** Additive Wave 3 closeout of Codex (`gpt-6.3-astra max`, `62/100`) Priority-1 items **`P1.1, P1.5, P1.7, P1.8`** and Priority-2 hemispheric / cycle-space upgrades.  
**Preservation Guarantee:** ALL Wave 1 (`wave1_*`) and Wave 2 (`wave2_*`) deliverables in `seat-4/` remain **100% unmodified**.  
**Executable Source & Machine-Readable Output:**
- Script: `seat-4/wave3_redteam_closeout.py` (CPU-only, `OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2`, total runtime `5.16 s`)
- JSON: `seat-4/wave3_redteam_results.json`

> **Strict Provenance & Scope Separation:**  
> - **REAL PUBLIC DATA (RAW, disk SHA-256 verified below):** ACT DR6.02 full SACC (`dr6_data.fits`, `1590` `EB+BE+TB+BT` bandpowers and exact `1590×1590` covariance), ACT DR6 best-fit ΛCDM spectra, Planck PR4 Eskilt (2023) HFI stacked `EB` (`72` bins), Planck PR4 HiLLiPoP v4.2 (`100A` cross-splits), Planck PR4 LoLLiPoP (`cl_lolEB_NPIPE.dat`, `clcov_lolEB_NPIPE.fits`, `mask_PR4_Lollipop_ns512.fits`), Planck PR3 theory, and native `NSIDE=512` PySM2 dust maps (`Q, U, beta_d, T_d`).  
> - **SYNTHETIC / HYPOTHETICAL PARAMETRIC STRESS TESTS:** `CE-1B` (real 8-field Wishart & twist scan), `CE-2E` (trigonometric-moment validation), `CE-W2-3` (3-cloud canceling triangle), `CE-W2-7` (scalar EIV replay), and the `1%–5%` dust-shell LoLLiPoP injections. None of these synthetic/parametric tests re-executes Eskilt (2026)'s cross-experiment likelihood or Lonappan et al. (2026)'s calibration-transfer likelihood.

---

## Executive Summary of Wave 3 Fixes (Codex `P1.1, P1.5, P1.7, P1.8`)

| Audit Item | Wave-2 Issue Caught by Codex | Wave-3 Resolution (`wave3_redteam_closeout.py`) | Status |
| :--- | :--- | :--- | :--- |
| **`P1.7a`** | `CE-1B` Wilson-loop SNR (`0.295σ`) used `H+N` proper complex Wishart; prose overstated zero-twist decorrelation & Cloud-2 sky-frame `EB`; `CE-2E` used loose Jensen wording & lacked observational validation table | Exact **real 8-field $(E,B)$ Wishart (`4,000` draws/bin)** gives **`0.1789σ`** and independent **analytic first-order propagation** gives **`0.1788σ`** (both **`0.179σ`**); twist-induced $\Delta(1-\mathcal{R}_{217,353}^{BB}) = \mathbf{0.001197\text{ pp}}$ on top of `0.080050%` baseline (quadratic ratio `4.0033`); rotated Cloud-2 sky-frame $C^{E_2B_2}_{\rm tot}/C^{E_1E_1} = \mathbf{-0.004736}$; `CE-2E` full rigid complex phase $\frac{1}{4}\arg\langle e^{4i\psi}\rangle = \mathbf{-0.1196^\circ}$; full Planck 2018 XI validation table added | **CLOSED** |
| **`P1.7b`** | `CE-W2-3` Wave-2 prose transcribed stale draft values (`-0.3712`, `+0.029°`) disagreeing with JSON | Reconciled 100% to committed JSON: **`lambda = -0.408787`**, **`max|Im H|/|Re H| = 0.001163`**, **`Phi_{143,217,353} = 0.0°`**, **`Phi_{100,217,353} = -0.006305°`**, plus exact $K_4$ cycle-space residual `1.21e-17 deg` | **CLOSED** |
| **`P1.7c`** | `CE-W2-7` `>3σ` counts (`45/600`, `79/600`) confounded heavy tails with intentionally omitted second-moment variance $c=1+1.5s^2$ & AR(1) correlation $R$ | Exact `seed=20261232` replay reports BOTH misspecified (`45/600 = 7.50%`, `79/600 = 13.17%`) and exact covariance-aware denominator $\sqrt{M_0 c\,j^T R j}$ (**`10/600 = 1.67%`** in BOTH branches, `6.2×` Gaussian `0.27%`), plus clean 4,000-draw unit-variance heavy-tail check (`1.725%–1.875%`) and explicit 1D scalar scope caveat | **CLOSED** |
| **`P1.1 / §2.2`** | Unqualified ACT *"BIC reversal proves $\beta\equiv 0$ favored at $\rho_{\rm inter}\ge 0.50$"*; overstated joint-significance reassessment | **Withdrawn** as a model-selection reversal; exact finite-angle SACC naive BIC crossing located at **`rho_inter = 0.152598`** (linearized `0.152610`); replaced by exact **centered-Gaussian Bayes factor $B_{10}(\tau)$** across $\tau\in\{0.15^\circ, 0.30^\circ, 0.50^\circ, 1.00^\circ\}$ showing **`B_10(0.30°) = 3.9665`** (`3.97`) at $\rho_{\rm inter}=0.50$ still modestly favors $\beta\neq 0$; joint table reframed strictly as **conditional prior sensitivity**; `Louis et al. (2503.14452)` cited for `PA5` prior art | **CLOSED** |
| **`P1.5 / §2.5–2.6`** | LoLLiPoP `11.3σ` framed as singular inversion; `100A` `TB-EB` quoted as `1.7–2.2σ` | Separated singular `897×897` (rank `399`) from strictly PD `299×299` EB subblock (rank `299`, min eig `5.28e-11`); verified exact Wishart-Schur conditional pivot **`T = 2.8471` (`p = 0.00535`)** vs Hartlap-only `5.61σ`; `100A` `TB-EB` (`+0.3747°`) yields **`Z = 1.445σ`** with median per-pair FITS errors (`1.350σ` symmetrized); both `100A` `TB-EB` and `100A×100B` odd-vs-even explicitly classified as **exploratory local diagnostics** | **CLOSED** |
| **`P1.7d / P2`** | PySM2 N/S ratio (`+25.17`) unstable; shell injection used constant SED & risked Local Bubble over-attribution | Native `NSIDE=512` ring-FFT spin-2 SHT (`scipy.special.sph_harm_y`, zero `healpy`) confirms N/S ratio sign-flip (`+9.442 -> +25.173 -> -26.762 -> +11.338`, overall `[-105.54, +147.32]` on $\ell_{\max}\in[10,30]$) and **retires** it in favor of the strictly positive hemispheric difference **`Delta D_NS^EB in [+0.05535, +0.07687] uK_RJ^2`**; propagates **actual spatially-varying $(\beta_d, T_d)$ SED** consistently into LoLLiPoP $C_\ell$ (`+0.1046°/+0.2616°` on `[2,15]`, `+0.1682°/+0.4204°` on `[2,30]` at `2%/5%`), strictly labeled **hypothetical parametric sensitivity** | **CLOSED** |

---

## 1. Module W3-1 (`P1.7a`): `CE-1B` Exact Real 8-Field Wishart, Twist Scaling, `CE-2E` Harmonic Moments & Observational Validation

### 1.1 `CE-1B` Wilson-Loop Finite-Noise Sensitivity: Real 8-Field Wishart vs Analytic Propagation (Synthetic)

Wave 2 (`seat-4/wave2_redteam_real_attack.py:943–959`) erroneously formed `H + 2*N` unused, drew complex Wishart samples from `H + N` (omitting the second polarization noise term in $\operatorname{Var}(E+iB) = C^{EE}+C^{BB}+2N_P$), and assumed a proper complex field despite $C^{EE}\neq C^{BB}$ ($S = E[PP^T] \neq 0$). In Wave 3 (`W3-1`), we construct the exact real $8\times 8$ covariance $\Sigma_{8\times 8}(\ell)$ for $(E_{100}, E_{143}, E_{217}, E_{353}, B_{100}, B_{143}, B_{217}, B_{353})$ across `23` multipole bins ($\ell \in [51, 491]$, $\Delta\ell=20$, $f_{\rm sky}=0.93$) and compute $\sigma(\widehat{\Phi}_{143,217,353})$ via:
1. **Exact real $8\times 8$ Wishart Bartlett sampling (`4,000` draws per bin)**, and
2. **Exact analytic first-order Wishart propagation**: $\operatorname{Var}(\widehat{\Phi}) = \frac{2}{n_m}\operatorname{tr}\!\left(M_\Phi \Sigma_{8\times 8} M_\Phi \Sigma_{8\times 8}\right)$, where $M_\Phi$ is the symmetric first-order phase-gradient matrix with respect to $\Sigma_{8\times 8}$.

| Method (Planck HFI noise, `23` bins, $\ell \in [51, 491]$) | Median $\sigma(\Phi_{143,217,353})$ (deg) | Stacked Total SNR ($\sigma$) | Diagnosis |
| :--- | :---: | :---: | :--- |
| Wave-2 buggy proper complex Wishart (`H + N`) | — | `0.295` | **Retired:** omitted second $N_P$ and improper $E[PP^T]\neq 0$ |
| Diagnostic proper complex Wishart (`H + 2N`) | — | `0.178707` | Isolates `H+N` bug as dominant error at 353 GHz noise floor |
| **Wave-3 Exact Real 8-Field $(E,B)$ Wishart (`4,000`/bin)** | **`0.4161`** | **`0.178892`** (`0.179σ`) | Exact improper-field Wishart distribution |
| **Wave-3 Exact Analytic First-Order Propagation** | **`0.4187`** | **`0.178794`** (`0.179σ`) | Max per-bin diff vs Wishart = `1.868%` |

Maximum noiseless $|\Phi_{143,217,353}| = 0.03361^\circ$. Correcting the Wishart implementation **strengthens** the noise-floor obstruction: the `CE-1B` helical-twist dust model sits at **`0.179σ`** in the Planck HFI Wilson-loop closure phase (far below detection).

### 1.2 `CE-1B` Exact Zero-Twist Baseline, Quadratic Twist Increment & Sky-Frame Cloud-2 `EB` (Synthetic)

Evaluating Wave-1 `CE-1B` ($\beta_{d,1}=1.65, T_{d,1}=21.0\text{ K}$; $\beta_{d,2}=1.25, T_{d,2}=13.5\text{ K}$; $w_{2,353}=0.25, \rho_{12}=0.85$; scale-decay factor $1.308663$ at $\ell=81$):

| Nominal $\Delta\theta_{B,0}$ (deg) | Effective $\Delta\theta_B(\ell=81)$ (deg) | $100(1-\mathcal{R}_{217,353}^{BB})$ (%) | $100(1-\mathcal{R}_{217,353}^{EE})$ (%) | $C^{E_2B_2}_{\rm tot}/C^{E_1E_1}$ | $\psi_{TB}(353)$ (deg) | $\psi_{EB}(353)$ (deg) | $\psi_{EB}(143)$ (deg) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.000` | `0.000000` | **`0.080050`** | `0.080050` | `0.000000` | `0.00000` | `0.00000` | `0.00000` |
| `-0.575` | `-0.752481` | **`0.080349`** | `0.080151` | `-0.002371` | `-0.21700` | `-0.21700` | `-0.29499` |
| `-1.150` | `-1.504963` | **`0.081247`** | `0.080455` | **`-0.004736`** | `-0.43396` | `-0.43396` | `-0.58995` |

- **Zero-twist baseline vs quadratic twist increment:** The `0.081247%` $BB$ decorrelation already contains **`0.080050%`** at zero twist (from the uncorrelated component $1-\rho_{12}^2 = 0.2775$ with distinct SEDs). The **twist-induced increment** is **`0.001197` percentage points** (`0.00120 pp`), scaling purely quadratically with twist (full-over-half increment ratio = **`4.0033`**). (Without the $\ell=81$ decay factor, constant $\Delta\theta=-1.15^\circ$ gives $100(1-\mathcal{R}^{BB})=0.080749\%$ and $C^{E_2B_2}_{\rm tot}/C^{E_1E_1}=-0.003621$.)
- **Corrected physical description:** We retire the inaccurate Wave-1 phrase *"both final clouds individually have zero EB"*. The accurate statement is: **two parity-even input dust components ($\psi_1=\psi_2=0$) with Cloud 2 rotated by a relative LOS magnetic twist**; in observable sky coordinates, the rotated Cloud 2 acquires nonzero $C^{E_2B_2}_{\rm tot}/C^{E_1E_1} = \mathbf{-0.004736}$ at $\ell=81$.

### 1.3 `CE-2E` Trigonometric Moments & Observational Validation Table (Synthetic)

For `CE-2E` at $\ell=81$ ($w_a=0.80, w_b=0.20, \psi_a=-3.1^\circ - 0.85^\circ(\ell-200)/1000, \psi_b=+13.1^\circ - 0.255^\circ(\ell-200)/1000$), the sign flip between $TB$ and $EB$ arises from **distinct 2nd and 4th angular harmonic moments** (replacing the earlier loose Jensen-inequality framing):
- $\langle\cos 2\psi\rangle = \mathbf{0.974979}$, $\langle\sin 2\psi\rangle = \mathbf{+0.004900} \implies \psi_{TB}(353) = \frac{1}{2}\operatorname{atan2}(\langle\sin 2\psi\rangle, \langle\cos 2\psi\rangle) = \mathbf{+0.14399^\circ}$ (`+0.144°`).
- $\langle\cos 4\psi\rangle = \mathbf{0.904225}$, $\langle\sin 4\psi\rangle = \mathbf{-0.007550} \implies$ Wave-1 code (setting $EE-BB = E_1-B_1$) gives $\psi_{EB,\rm code} = \frac{1}{4}\operatorname{atan2}(\langle\sin 4\psi\rangle, 1) = \mathbf{-0.10815^\circ}$ (`-0.108°`), whereas a literal rigid-rotation mixture including the $\langle\cos 4\psi\rangle$ factor in $EE-BB$ gives exact full complex phase $\frac{1}{4}\arg\langle e^{4i\psi}\rangle = \frac{1}{4}\operatorname{atan2}(\langle\sin 4\psi\rangle, \langle\cos 4\psi\rangle) = \mathbf{-0.11960^\circ}$ (`-0.1196°`).
- Accounting for $\langle\cos 4\psi\rangle = 0.904225$ in a literal rigid mixture shifts observed $E/B$ from `2.0000` to **`1.8629`**; starting from intrinsic $E/B = \mathbf{2.1678}$ restores observed $E/B = 2.0000$ identically while preserving $\psi_{TB}=+0.1440^\circ$ and $\psi_{EB}=-0.1196^\circ$.

| Observable ($\ell=81$, 353 GHz unless noted) | Published Planck 2018 XI / PR4 Constraint | `CE-1B` | `CE-2E` | Passes Bound? |
| :--- | :--- | :---: | :---: | :---: |
| $E/B$ power ratio | $2.00 \pm 0.05$ (Planck 2018 XI) | `1.9993` | `2.0000` (code) / `1.8629` (rigid; `2.0000` if $E/B_{\rm int}=2.1678$) | **Yes** |
| $r_\ell^{TE} = C_\ell^{TE}/\sqrt{C_\ell^{TT}C_\ell^{EE}}$ | $0.355 \pm 0.015$ (Planck 2018 XI) | `0.3600` | `0.3510` | **Yes** |
| $\psi_\ell^{TB}$ (353 GHz) | $|\psi^{TB}| \sim 1^\circ\text{–}5^\circ$ (Planck 2018 XI / Clark 2021) | `-0.4340°` | `+0.1440°` | **Yes** |
| $\psi_\ell^{EB}$ (353 GHz) | Small/sub-degree high-lat residual | `-0.4340°` (`-0.5900°` at 143 GHz) | `-0.1081°` (code) / `-0.1196°` (rigid) | **Yes** |
| $100(1-\mathcal{R}_{217,353}^{BB})$ | $\lesssim 1\text{–}3\%$ upper bound (Planck 2018 XI) | `0.0812%` | `0.0000%` | **Yes** |
| $100(1-\mathcal{R}_{217,353}^{EE})$ | $\lesssim 1\text{–}3\%$ upper bound (Planck 2018 XI) | `0.0805%` | `0.0000%` | **Yes** |

**Explicit Scope Boundary:** `CE-1B` and `CE-2E` are **synthetic existence constructions** satisfying published Planck 2018 XI dust-spectrum and decorrelation constraints under their stated forward sky models. They do **not** constitute a re-execution of Eskilt (2026, arXiv:2608.06480)'s cross-experiment likelihood or its sky-mask scaling tests.

---

## 2. Module W3-2 (`P1.7b`): `CE-W2-3` Exact JSON Reconciliation & $K_4$ Cycle-Space Audit (Synthetic)

Wave-2 prose erroneously transcribed stale draft values (`-0.3712`, `+0.029°`) for `CE-W2-3` at $\ell=151$. Independent Wave-3 recomputation matches `seat-4/wave2_redteam_results.json` to **exact floating-point precision (`exact_match_to_wave2_json = true`)** and records all 4 triangles of the 4-frequency graph $K_4$:

| Quantity (`CE-W2-3`, $\ell = 151$) | Wave-2 Committed JSON | Wave-3 Independent Recomputation | Match? |
| :--- | :---: | :---: | :---: |
| Exact twist ratio $\lambda = X_{13}/X_{12}$ | `-0.408787` | **`-0.408787`** | Exact |
| Non-zero twist amplitude $\max|\operatorname{Im} H|/\max|\operatorname{Re} H|$ | `0.001163` | **`0.001163`** | Exact |
| $\Phi_{143,217,353}$ (targeted null triangle) | `0.0°` | **`0.0°`** (`0.00e+00`) | Exact |
| $\Phi_{100,217,353}$ (second triangle) | `-0.006305°` | **`-0.006305°`** | Exact |
| $\Phi_{100,143,217}$ | — | **`-0.003907°`** | New ($K_4$ basis) |
| $\Phi_{100,143,353}$ | — | **`-0.010212°`** | New ($K_4$ basis) |
| Cycle-space identity $|\Phi_{012}+\Phi_{023}-\Phi_{013}-\Phi_{123}|$ | — | **`1.214e-17°`** | Exact ($K_4$ cycle rank 3) |

---

## 3. Module W3-3 (`P1.7c`): `CE-W2-7` Unconfounded Replay (`seed=20261232`) & Heavy-Tail Isolation (Synthetic)

Replaying the exact Wave-2 RNG sequence (`seed=20261232`, `n_mc=600`, `n_bins=30`) cleanly separates **second-moment covariance misspecification** ($c = 1 + 1.5s^2$ and AR(1) correlation $R_{ab}=\rho^{|a-b|}$ omitted from the naive denominator) from **pure heavy-tail excess** via the covariance-aware statistic $Z_{\rm cov} = -(j^T EB)/\sqrt{M_0\,c\,j^T R j}$:

| Branch (`seed = 20261232`, `n_mc = 600`) | Non-PD $F_{\rm deb}\le 0$ | Injected $(c, \rho)$ | Unadjusted (Misspecified) $>3\sigma$ | **Covariance-Aware $Z_{\rm cov}$ $>3\sigma$** | Unadj. MAD | Cov-Aware MAD / Std |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `Gaussian_HighSNR_Control` (SNR `1.5`) | `0/600` (`0.00%`) | `(1.0000, 0.00)` | `0/600` (`0.00%`) | **`0/600` (`0.00%`)** | `1.002` | `1.002` / `0.972` |
| `Gaussian_LowSNR_0p22_NonPD` | **`51/600` (`8.50%`)** | `(1.0000, 0.00)` | `1/549` (`0.18%`) | **`1/549` (`0.18%`)** | `0.945` | `0.945` / `1.018` |
| `Gaussian_VeryLowSNR_0p12_SevereNonPD` | **`197/600` (`32.83%`)** | `(1.0000, 0.00)` | `0/403` (`0.00%`) | **`0/403` (`0.00%`)** | `0.975` | `0.975` / `0.971` |
| `NonGaussian_MildLogNormal` (`s=0.65`) | `0/600` (`0.00%`) | `(1.6338, 0.35)` | `45/600` (`7.50%`) | **`10/600` (`1.67%`)** | `1.046` | `0.596` / `0.949` |
| `NonGaussian_Filamentary` (`s=0.80`) | `0/600` (`0.00%`) | `(1.9600, 0.65)` | `79/600` (`13.17%`) | **`10/600` (`1.67%`)** | `1.182` | `0.433` / `0.992` |

- **Clean decomposition:** Most of the Wave-2 `7.50%–13.17%` exceedance rate came from intentionally omitting $(c, R)$ from the denominator; once exact second moments are restored, **both non-Gaussian branches drop to `10/600` (`1.67%`)**, which remains **`6.2×` above the Gaussian `0.27%` tail rate**.
- **Independent unit-variance heavy-tail confirmation (`4,000` draws, $E[m_{\rm env}^2]\equiv 1.0$, $c=1, \rho=0$):** Gaussian $s=0.00$ yields `8/4000` (`0.200%`, `0` above `4σ`); $s=0.65$ yields **`69/4000` (`1.725%`, `6.39×` Gaussian, `27` above `4σ`)**; $s=0.80$ yields **`75/4000` (`1.875%`, `6.94×` Gaussian, `31` above `4σ`)**.
- **Explicit Scope Caveat:** This is a **1D scalar one-step scoring experiment** isolating non-PD debiasing (`8.50%`, `32.83%`) and lognormal heavy-tail behavior. It is **not** a finite-sample coverage validation of the full multi-parameter HiLLiPoP `H3` estimator.

---

## 4. Module W3-4 (`P1.1 / §2.2 / §2.5 / §2.6`): REAL ACT DR6.02 Exact Bayes Factors, Conditional Joint Sensitivity, REAL LoLLiPoP & `100A` Audit (RAW PUBLIC DATA)

### 4.1 REAL ACT DR6.02 (`1590` `EB+BE+TB+BT` Bandpowers): Exact Finite-Angle Fit, BIC Crossing & Gaussian Bayes Factor

Directly from raw `data/act_dr6/sacc/v1.0/dr6_data.fits` (`1590` bandpowers, exact `1590×1590` SACC covariance), exact finite-angle Gauss-Newton yields 5-band angles `[pa4_f220, pa5_f090, pa5_f150, pa6_f090, pa6_f150]` = **`[+0.35411 ± 0.26657, +0.10921 ± 0.06320, +0.31848 ± 0.05780, +0.13961 ± 0.07288, +0.19706 ± 0.05795] deg`**. Note that `Louis et al. (arXiv:2503.14452)` established the ACT DR6 `PA5` 90 vs 150 GHz discrepancy and its cut sensitivity as prior art.

Applying Murphy (2024) optics priors (`[0.09, 0.09, 0.09, 0.11, 0.11]°`, within-tube $\rho_{\rm tube}=0.90$) across inter-tube correlation $\rho_{\rm inter} \in [0.00, 0.90]$:
- **Withdrawal of Wave-2 BIC reversal headline:** We formally withdraw the unqualified Wave-2 statement that naive $\ln(1590)$ BIC proves $\beta\equiv 0$ is favored at $\rho_{\rm inter}\ge 0.50$. The exact crossing of $\Delta\text{BIC} = \ln(1590) - Z^2 = 0$ occurs at **`rho_inter = 0.152598`** (finite-angle; linearized `0.152610`), and conventional BIC over-penalizes a common cosmic angle whose Fisher information does not grow with $N_{\rm data}=1590$ once limited by calibration priors.
- **Proper Centered-Gaussian Bayes Factor** for $H_1: \beta \sim \mathcal{N}(0,\tau^2)$ vs $H_0: \beta=0$, $B_{10}(\tau) = (1+\tau^2/s^2)^{-1/2}\exp\!\left[\frac{Z^2\tau^2}{2(s^2+\tau^2)}\right]$:

| $\rho_{\rm inter}$ | $\hat\beta$ (deg) | $\sigma_\beta$ (deg) | $Z$ | Naive $\Delta\text{BIC}$ | $B_{10}(0.15^\circ)$ | **$B_{10}(0.30^\circ)$** | $B_{10}(0.50^\circ)$ | $B_{10}(1.00^\circ)$ | $B_{10}^{\max}$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.000000` | `0.21195` | `0.07266` | `2.917` | `-1.1368` | `13.6725` | **`13.0913`** | `9.2714` | `4.9891` | `14.6380` |
| `0.100000` | `0.21174` | `0.07618` | `2.779` | `-0.3533` | `9.7585` | **`9.2677`** | `6.5656` | `3.5347` | `10.3831` |
| `0.150000` | `0.21166` | `0.07787` | `2.718` | `-0.0166` | `8.4564` | **`8.0007`** | `5.6691` | `3.0528` | `8.9720` |
| **`0.152598`** | `0.21166` | `0.07796` | `2.715` | **`0.0000`** | `8.3971` | **`7.9431`** | `5.6283` | `3.0309` | `8.9077` |
| `0.200000` | `0.21160` | `0.07951` | `2.661` | `+0.2893` | `7.4320` | **`7.0066`** | `4.9657` | `2.6747` | `7.8640` |
| `0.300000` | `0.21155` | `0.08266` | `2.559` | `+0.8218` | `5.9507` | **`5.5741`** | `3.9526` | `2.1302` | `6.2660` |
| **`0.500000`** | `0.21193` | `0.08845` | `2.396` | `+1.6305` | `4.2738` | **`3.9665`** | `2.8174` | `1.5204` | `4.4668` |
| `0.700000` | `0.21372` | `0.09348` | `2.286` | `+2.1448` | `3.4741` | **`3.2210`** | `2.2957` | `1.2415` | `3.6199` |
| `0.850000` | `0.21771` | `0.09646` | `2.257` | `+2.2769` | `3.2790` | **`3.0794`** | `2.2080` | `1.1978` | `3.4322` |
| `0.900000` | `0.22033` | `0.09714` | `2.268` | `+2.2266` | `3.3293` | **`3.1608`** | `2.2748` | `1.2362` | `3.5023` |

Even at $\rho_{\rm inter} = 0.50$ where naive $\Delta\text{BIC} = +1.6305$ flips sign, the exact Gaussian Bayes factor **`B_10(0.30°) = 3.9665`** (`3.97`) still modestly favors $\beta \neq 0$ (and stays above `3.0` across $\rho_{\rm inter} \le 0.90$ for $\tau \le 0.30^\circ$, dropping toward inconclusive `1.20–1.52` only for wide $\tau = 1.00^\circ$).

### 4.2 Conditional Joint ACT DR6 + Eskilt 2023 HFI Prior-Sensitivity Table (NOT a Joint Likelihood Re-Estimation)

**Strict Scope Label:** The table below is a **conditional prior-sensitivity stress test** combining our ACT DR6.02 finite-angle SACC covariance with Eskilt (2023) stacked HFI EB under explicit assumed nuisance priors. It does **not** re-estimate Eskilt (2026, arXiv:2608.06480)'s cross-experiment likelihood or Lonappan et al. (2026, arXiv:2612.13768)'s transfer likelihood:

| Conditional Prior Scenario | $\hat\beta$ (deg) | $\sigma_\beta$ (deg) | $Z_{\rm cond}$ | $B_{10}(\tau=0.30^\circ)$ |
| :--- | :---: | :---: | :---: | :---: |
| `Murphy2024_Base_Tube0.90_Inter0.00_HFI0.11` | `0.2336` | `0.0614` | `3.806` | `209.271` |
| `Murphy2024_Tube0.90_Inter0.50_HFI0.11` | `0.2401` | `0.0700` | `3.428` | `59.846` |
| `Murphy2024_Tube0.90_Inter0.70_HFI0.20` | `0.2267` | `0.0849` | `2.670` | `7.389` |
| `ACT0.15_Tube0.90_Inter0.70_HFI0.28` | `0.2202` | `0.1249` | `1.763` | `1.446` |
| `ACT0.20_Tube0.90_Inter0.85_HFI0.31` | `0.2251` | `0.1636` | `1.376` | `0.993` |

### 4.3 REAL Planck PR4 LoLLiPoP Covariance Rank Separation & Wishart-Schur Pivot (§2.6)

From raw `clcov_lolEB_NPIPE.fits` and `cl_lolEB_NPIPE.dat` (`C_ell` in $\mu{\rm K}_{\rm CMB}^2$):
- **Full `897×897` matrix:** Numerical rank **`399`** (`498` null eigenvalues; spectral jump from `4.599e-20` to `1.116e-09`).
- **`299×299` EB subblock:** **Strictly full-rank `299` positive-definite** (minimum eigenvalue **`5.282e-11`**). The `+11.263σ` fit on $\ell \in [2, 300]$ (`+1.27905° ± 0.11356°`) does **not** invert a singular matrix; it reflects severe **finite-simulation (`N_sim = 400`, `p = 299`) precision-matrix instability**.
- **Controlled comparisons on $\ell \in [2, 300]$:** Diagonal-only gives `+0.22921° ± 0.31227°` (`0.734σ`); banded $|\Delta\ell|\le 5$ gives `+0.23972° ± 0.24794°` (`0.967σ`); Hartlap-only gives `Z = 5.610`; exact idealized **Wishart-Schur conditional $t$-pivot** ($\nu=399, p=299, \text{df}=101, Q_{\min}=\mathbf{1181.7013}$) yields **`T = 2.8471`** (two-sided **`p = 0.00535`**).
- **Official low-$\ell$ range ($\ell \in [2, 30]$):** Linear fit **`-2.44381° ± 1.81290°`** (`-1.348σ`); exact finite-angle fit **`-2.45582° ± 1.83988°`** (`-1.335σ`) — keeping central value and uncertainty on consistent footing.

### 4.4 REAL Planck PR4 HiLLiPoP `100A` Clarification (§2.5)

Across the 5 cross-partners of `100A`, mean `TB = +0.3735°` vs `EB = -0.0012°` (`TB - EB = +0.3747°`). The `±0.0197°` inter-partner scatter reflects shared $B_{100A}$ map noise and is **not** an independent error bar. Using median per-pair FITS errors (`0.2140°` TB, `0.1465°` EB) gives **`Z = 1.445σ`** (consistent with Seat 5's symmetrized `1.350σ`). Both `100A` `TB - EB` and the `100A×100B` odd-vs-even split (`-3.36σ / -3.40σ` local) are classified strictly as **exploratory local diagnostics** lacking correlated experiment-wide trial calibration.

---

## 5. Module W3-5 (`P1.7d / Priority 2`): Native `NSIDE=512` Ring-FFT Spin-2 SHT on REAL PySM2 Maps & Spatial-SED Sensitivity (RAW MAPS + PARAMETRIC INJECTION)

Using an exact native `NSIDE=512` isolatitude ring-FFT spin-2 harmonic transform (`3,145,728` pixels, `2,047` rings, `scipy.special.sph_harm_y`, zero `healpy`) on REAL `pysm2_dust_{q,u}_ns512_353GHz.fits`, `pysm2_dust_{beta,temp}_ns512.fits`, and `mask_PR4_Lollipop_ns512.fits`:

### 5.1 Retirement of Fragile N/S Ratio & Replacement with Stable Hemispheric Difference $\Delta D_{\rm NS}^{EB}(\ell_{\max})$

The Southern cap mean $\bar{D}_{\rm South}^{EB}(2..\ell_{\max})$ crosses zero repeatedly across $\ell_{\max} \in [10, 30]$, causing the N/S ratio to swing wildly between **`-105.53798`** ($\ell_{\max}=25$) and **`+147.32221`** ($\ell_{\max}=11$) — including a single-multipole sign flip from **`+25.17284`** ($\ell_{\max}=15$) to **`-26.76228`** ($\ell_{\max}=16$). We **retire** the N/S ratio and replace it with the stable hemispheric difference $\Delta D_{\rm NS}^{EB}(\ell_{\max}) \equiv \bar{D}_{\rm North}^{EB} - \bar{D}_{\rm South}^{EB}$, which stays strictly positive across **every** $\ell_{\max} \in [10, 30]$ (`[+0.05535, +0.07687]` $\mu{\rm K}_{\rm RJ}^2$):

| $\ell_{\max}$ | $\bar{D}_{\rm North}^{EB}$ ($\mu{\rm K}_{\rm RJ}^2$) | $\bar{D}_{\rm South}^{EB}$ ($\mu{\rm K}_{\rm RJ}^2$) | Retired N/S Ratio (Unstable) | **Stable $\Delta D_{\rm NS}^{EB} = \text{N}-\text{S}$ ($\mu{\rm K}_{\rm RJ}^2$)** |
| :---: | :---: | :---: | :---: | :---: |
| `10` | `0.06033027` | `-0.00518153` | `-11.64332` | **`+0.06551180`** |
| `11` | `0.06315930` | `+0.00042872` | `+147.32221` | **`+0.06273058`** |
| `12` | `0.06126663` | `+0.00137039` | `+44.70737` | **`+0.05989624`** |
| `13` | `0.06317233` | `+0.00437855` | `+14.42769` | **`+0.05879378`** |
| `14` | `0.06190534` | `+0.00655662` | `+9.44165` | **`+0.05534872`** |
| `15` | `0.05937566` | `+0.00235872` | **`+25.17284`** | **`+0.05701694`** |
| `16` | `0.05956695` | `-0.00222578` | **`-26.76228`** | **`+0.06179273`** |
| `17` | `0.06070288` | `-0.00474464` | `-12.79399` | **`+0.06544752`** |
| `18` | `0.06497826` | `-0.00824392` | `-7.88196` | **`+0.07322218`** |
| `19` | `0.06909156` | `-0.00777904` | `-8.88176` | **`+0.07687061`** |
| `20` | `0.06711842` | `-0.00163389` | `-41.07902` | **`+0.06875231`** |
| `21` | `0.06622820` | `+0.00255119` | `+25.95974` | **`+0.06367701`** |
| `22` | `0.07094144` | `+0.00175869` | `+40.33758` | **`+0.06918275`** |
| `23` | `0.07376727` | `-0.00083026` | `-88.84834` | **`+0.07459753`** |
| `24` | `0.07314863` | `-0.00192669` | `-37.96595` | **`+0.07507532`** |
| `25` | `0.07339444` | `-0.00069543` | `-105.53798` | **`+0.07408988`** |
| `26` | `0.07442270` | `+0.00133761` | `+55.63875` | **`+0.07308510`** |
| `27` | `0.07477855` | `+0.00516494` | `+14.47812` | **`+0.06961361`** |
| `28` | `0.07349883` | `+0.01012681` | `+7.25784` | **`+0.06337201`** |
| `29` | `0.07115484` | `+0.01020902` | `+6.96980` | **`+0.06094582`** |
| `30` | `0.06935259` | `+0.00611660` | `+11.33843` | **`+0.06323599`** |

### 5.2 Native `NSIDE=512` Spatial-MBB Drift & Consistent Spatial-SED Hypothetical Shell Injection

- **Native `NSIDE=512` 353 → 143 GHz spatial-MBB $(\beta_d(\hat n), T_d(\hat n))$ angle drift:**
  - $\ell \in [2, 15]$: $\psi_{143} = 5.411052^\circ$, $\psi_{353} = 4.790314^\circ \implies \Delta\psi = \mathbf{+0.620737^\circ}$.
  - $\ell \in [2, 30]$: $\psi_{143} = 6.542532^\circ$, $\psi_{353} = 6.126224^\circ \implies \Delta\psi = \mathbf{+0.416308^\circ}$.
- **Consistent Spatially-Varying SED vs Constant SED (`0.540799` amp factor) Hypothetical $5^\circ$ Shell Injections into Exact LoLLiPoP $C_\ell$ Covariance:**

| Hypothetical Parametric Residual Power Fraction | Spatial SED `[2, 15]` (deg) | Spatial SED `[2, 30]` (deg) | Constant SED `[2, 15]` (deg) | Constant SED `[2, 30]` (deg) |
| :---: | :---: | :---: | :---: | :---: |
| `1%` | **`+0.0523`** | **`+0.0841`** | `+0.0541` | `+0.0876` |
| `2%` | **`+0.1046`** | **`+0.1682`** | `+0.1082` | `+0.1752` |
| `5%` | **`+0.2616`** | **`+0.4204`** | `+0.2706` | `+0.4380` |

**Strict Attribution Disclaimer:** The `1%–5%` residual power fraction and `5°` misalignment angle are **hypothetical parametric sensitivity inputs**, **not** an observational identification of a Local Bubble dust shell (cf. Bracco et al. 2512.11656) in Planck PR4 maps.

---

## 6. Ingested Real Public Data Provenance Ledger (SHA-256)

| Relative Path under `data/` | Disk SHA-256 |
| :--- | :--- |
| `act_dr6/sacc/v1.0/dr6_data.fits` | `eca996ddb1fc57750299bf5757a40f5d178c1a8b3446d3341a99ca5ba7378e8b` |
| `act_dr6/best_fits/dr6_lcdm_best_fits/cmb.dat` | `8a83622627c48b925f01c8f14347f7a6877f11e87a4a7cedd086366af96f82b1` |
| `planck_pr4/eskilt2023_HFI_f_sky_092_EB_o.npy` | `ae5a6ca11abbdb335876667d3da676dc8496c7663caa2e215f6c5a9d7b429dea` |
| `planck_pr4/planck_2020/lollipop/cl_lolEB_NPIPE.dat` | `9125f8ce5a36fafb5f43d4dddd620d8638759f0846033cea5d66f7dbb06a422d` |
| `planck_pr4/planck_2020/lollipop/clcov_lolEB_NPIPE.fits` | `59c527b840a852243423bf903ef2227a6076b2a217460f0f96796f05b0970155` |
| `planck_pr4/mask_PR4_Lollipop_ns512.fits` | `87064a9f94991e8429057819cae3d3293bac47a79ce5bfcdeef363c7b7b4a1d2` |
| `planck_pr3/COM_PowerSpect_CMB-base-plikHM-TTTEEE-lowl-lowE-lensing-minimum-theory_R3.01.txt` | `50eecd4422e22026070bdacf9fa8a7e7ef3badf4fa50fffea040df669715cf51` |
| `dust_templates/pysm2_dust_q_ns512_353GHz.fits` | `b972b683d2bd8242f00e8713e82fe243607fee402b0c2104424c918580ae1266` |
| `dust_templates/pysm2_dust_u_ns512_353GHz.fits` | `fc5f9454e068d63f902165e757323dfb464ba31e9311e051a012df0736148ab2` |
| `dust_templates/pysm2_dust_beta_ns512.fits` | `e3f9d5e782da21415630c227494d286ff331f6abd4c97aca159c74106d748ca6` |
| `dust_templates/pysm2_dust_temp_ns512.fits` | `b4104dfd8c7dfdfa3c7bc047f49bee4303d9104e8ddb36748bd6e0a89ae60bab` |
| `planck_pr4/hillipop_v4.2_bin/planck_2020/hillipop/data/dl_PR4_v4.2_100Ax100B.fits` | `d576eb1423774bbd10557b054a7246c3715b54ce9ce25e17214a0d587229e215` |
