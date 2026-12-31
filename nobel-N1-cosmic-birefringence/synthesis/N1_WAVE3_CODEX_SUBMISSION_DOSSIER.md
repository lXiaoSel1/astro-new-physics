# Topic N1 (Wave 3 Closeout — Codex Round 2 Submission Dossier)

## Working Title (Narrowed Under Codex `P1.1`)

**Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra**

- **Date (UTC):** `2026-12-30`
- **Workspace Root:** `d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\`
- **Supersedes (Additive Only — Prior Wave 1 & Wave 2 Artifacts Preserved Bit-for-Bit Untouched):** `synthesis/N1_CODEX_SUBMISSION_DOSSIER.md` (Wave 2, audited at `62 / 100` in `synthesis/codex_audit_N1_gpt63_astra_max_20261230.md`)
- **Target Venue:** *Physical Review D* / *JCAP* (Methods & Public-Data Audit)
- **Strict Scope Boundary:** This manuscript does **NOT** claim to resolve the parent cosmological parity-violation tension (`Eskilt 2608.06480` $4.8\sigma$ vs. `Lonappan+ 2612.13768` transfer split), which remains **OPEN** and explicitly outside our narrowed methods scope.

---

## 0. Mandatory Four-Line `first-kill-check v1.9.1` Opening (Narrowed `P1.1` Scope)

1. **Global first?** **No** to resolving the parent $4.8\sigma$ vs. $0.05^\circ$ cosmic birefringence tension (explicitly retired under `P1.1`; prior art credited: `Eskilt 2608.06480`, `Lonappan+ 2609.09149` / `2612.13768`, `Louis+ 2503.14452` p. 17, `Thyagarajan+ 2108.11399`, `Remazeilles+ 1809.06446`, `Minami & Komatsu 2020`, `Eskilt 2023`, `Tristram+ 2024`, `ACT DR6 2509.13654`). **First for (narrowed methodological & public-data additions, search cutoff `2026-12-30` UTC):** (i) exact EIV score-moment identities & `11,000`-fit end-to-end asymptotic Godambe calibration on real Planck PR4 HiLLiPoP v4.2 (`1.58x–2.56x` vs. `F_deb` / `2.48x–6.54x` vs. `F_obs`, reconciling `Seat 2` and `Seat 5` to `4.94e-12`); (ii) real-sky CMB $U(1)^{N_\nu}$ spin-2 Wilson-loop holonomy with correlated `N_MC = 2,000` null calibration; (iii) real Eskilt (2023) `5`-mode constrained-GLS acoustic measurement (`+0.290434° ± 0.071366°`, `+4.070σ`); and (iv) exact Wishart-Schur conditional pivot diagnosis (`T = 2.8471`, `df = 101`, `1,000-MC`) of rank-`299` LoLLiPoP covariance instability alongside Planck-calibrated $\beta_{\rm true} = 0$ counterexamples (`CE-1B`, `CE-2E`, `CE-W2-1..8`).
2. **First for which exact narrowed problem?** *"Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra."*
3. **Roughly how many points out of 100?** Narrowed PRD/JCAP Methods Paper: **`76 / 100`** (`N1-6` blind deletion test: `D1=19, D2=19, D3=16, D4=22`; parent cosmological problem `92/100` remains OPEN).
4. **Bounty?** **None found** (`2026-12-30` UTC audit across arXiv, LAMBDA, ACT DR6, PLA, GitHub).

---

## 1. Transparent Dual Governance Scorecard (Zero Conditional Passes — Honoring Codex §3.8)

| Audit Framework | Strict Binary Result | Exact Breakdown |
| :--- | :---: | :--- |
| **Scorecard A — Codex Round-1 Priority-1 Blockers (`P1.1–P1.8`)** | **`8 / 8 PASS`, `0 / 8 FAIL`** | `P1.1`, `P1.2`, `P1.3`, `P1.4`, `P1.5`, `P1.6`, `P1.7`, `P1.8` — all independently verified by `N1-5` (`12.50 s`, `85/85` report-to-JSON transcription checks `0` mismatches) and audited by `N1-6`. |
| **Scorecard B — Locked Unrelaxed Wave-1 Gates (`N1-G1..N1-G10`)** | **`8 / 10 PASS`, `2 / 10 FAIL`** | Hard Integrity (`6/6` PASS: `G1, G3, G6, G7, G9, G10`) + Methods/Adversarial (`2/2` PASS: `G2, G5`). **Explicitly NOT relaxed:** `N1-G4` **FAIL** (1 of 2 named 2025–2026 benchmarks reproduced: ACT DR6 `2509.13654` matches to `<0.04σ`, while joint `2608.06480` / transfer `2612.13768` was retired under `P1.1`) and `N1-G8` **FAIL** (raw ACT×Planck cross-spectra, 353 GHz A/B, SRoll2, and HI4PI were not ingested; parent tension retired under `P1.1`). |
| **Red-Team Counterexamples (`CE-W2-1 .. CE-W2-8`)** | **`8 / 8 EXPLICIT PASS`** | Explicitly verified inside `N1-5` gate `W3_G8` (including `CE-W2-8` native `NSIDE=512` PySM2 hemispheric diff & spatial-SED shell, permanently closing Codex `§3.8`). |
| **Hygiene, ACLs & JSON Provenance** | **`PASS`** | **`584 / 584`** data files SHA-256 matched (`0` `PermissionError`, `icacls` `BUILTIN\Users` & `Everyone` read verified), `0` active banned hype hits, `0` active retired-claim violations, `5 / 5` strict RFC-8259 JSONs (`allow_nan=False`). |

---

## 2. Exact Verified Wave-3 Artifact Registry (100% Verified on Disk)

All prior Wave-1 and Wave-2 artifacts across `seat-1..6/` remain bit-for-bit untouched. Every Wave-3 file below is readable in a read-only sandbox:

| Seat | Artifact Path (relative to `nobel-N1-cosmic-birefringence/`) | Size (B) | Exact SHA-256 |
| :---: | :--- | :---: | :--- |
| `N1-1` | `data/manifest.json` (`v1.2`, `584/584` files, `1.2625 GB < 1.5 GB`) | `285,878` | `831c569599f09e526af5a71dedf1f94d6213841c5937939a7a76d3b32c15ac05` |
| `N1-1` | `seat-1/wave3_repro_and_acl_fix.md` | `3,778` | `ae13d51f3ddec194c6748baafc9e3d72c34f6f8358370a62c5dca32c357fec58` |
| `N1-2` | `seat-2/wave3_closeout.py` | `99,398` | `0e81389500e22f6f00a358e5a3affcecaefd82ccca7b60738e50abd1b34280aa` |
| `N1-2` | `seat-2/wave3_closeout_results.json` | `88,419` | `9cd0e81f8ea2349102c720bd518cad03b696b5b1bff2acbcb395e230d2900374` |
| `N1-2` | `seat-2/wave3_closeout_report.md` | `30,261` | `c53aa64f996bd68e6826873ac7d4e2e16308172c668f6acdac24357635d707f5` |
| `N1-2` | `seat-2/wave3_common_spec.json` | `230,062` | `c78b9850da0e37719527f450c2ae611778c89a10303b3da08cbbc9b5a5753f17` |
| `N1-2` | `seat-2/wave3_common_spec_arrays.npz` | `912,226` | `b6ba8e70eb0fedc78a1d6dca7f4516227c4b2baf0583d3e6814cf2165a763fd4` |
| `N1-3` | `seat-3/wave3_closeout_results.json` | `124,884` | `f1267ce6980c01371d76db606572b84accb981a60c4b890a8f06af72ac27442d` |
| `N1-3` | `seat-3/wave3_closeout_report.md` | `34,625` | `7de11345c1e137cb35306b3cead004c0fa200bbcc222f2ecdd160be097d4d815` |
| `N1-4` | `seat-4/wave3_redteam_results.json` | `29,901` | `e11ca7ac6bbe4d02acc804234c2b0cc503fca3aadca684537d2bb65eccca7c50` |
| `N1-4` | `seat-4/wave3_redteam_report.md` (patched `CE-2E`: `2.1678`) | `28,885` | `78ce48d18c497524b4f1ddb7f2a6f5cac13f7af870482120e7ba6f0decd82477` |
| `N1-5` | `seat-5/wave3_verify.py` (`12.50 s`, Peak RSS `1,300.8 MB`*) | `116,268` | `6b367f471b2065695010ccee8dda709b21a9bb135ae66e6ed1fe622d7cc020e7` |
| `N1-5` | `seat-5/wave3_verification_results.json` | `35,093` | `089ab5a28a5b94bd5f29a884330adc2dd34fce9e5f1100a6ce434ed483921128` |
| `N1-5` | `seat-5/wave3_verification_report.md` | `20,974` | `9bbbae8c4dfb3059d13931f70a37921b8705ac9aa31a3d21bd445944a786d315` |
| `N1-6` | `seat-6/wave3_final_gate_audit.md` | `35,368` | `ca0ece5b15fb02ec499503d531e084f9f945b40e66dc23f39aec51dc89c143db` |
| `N1-6` | `seat-6/spotcheck_wave3_clopper.json` | `11,818` | `5e47ae7aa82e99fd...` |

*\*Neutral resource note: `N1-5/wave3_verify.py` runs CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`, `12.50 s`, zero GPU) with Peak RSS `1,300.8 MB` (within the `2,048 MB` per-seat hard cap; briefly above the soft `1,024 MB` guideline while loading full native `NSIDE=512` PySM2 FITS arrays for `CE-W2-8`).*

---

## 3. Point-by-Point Closure of All 8 Codex Round-1 Priority-1 Blockers (`P1.1–P1.8`)

### 3.1 `P1.1` — Narrowed Scope, Explicit Retirements, ACT Cut-Shift & Conditional Bayes Factor Harmonization
- **Explicitly Retired Wave-2 Claims:** (i) re-estimating `Eskilt (2608.06480)` $4.8\sigma$ or explaining `Lonappan+ (2612.13768)` transfer split; (ii) hardcoded `0.25°±0.11°` external Planck dust-mitigated input; (iii) cross-estimator EIV inflation transfers (`1.065×`, `1.0016×`); (iv) arbitrary `k_Hartlap = 1.17` on ACT's semi-analytic SACC covariance.
- **ACT DR6.02 Cut-Shift Audit (`Codex §2.2`):** Uniform $\ell_{\min}=600.5$ vs. ACT Table 1 yields $\Delta = +0.02479^\circ$, bounded by $Z \le 1.596$ under any correlation ($\sigma_{\min} = 0.01553^\circ$) and $Z = 0.596\sigma$ under nested GLS ($\sigma = 0.04158^\circ$). **Prior art explicitly credited:** `Louis et al. (2503.14452, p. 17)` for PA5 multipole-cut sensitivity.
- **ACT DR6.02 (`n=1590`) Murphy Optics Sensitivity — Harmonized Primary Convention:**
  - *Primary (`p_eff`-calibrated `cl_ee`, `N1-2`):* $+0.21007^\circ \pm 0.0724^\circ$ ($\rho_{\rm inter}=0$); naive $\Delta\mathrm{BIC} = \ln(1590) - Z^2$ crosses zero at $\rho_{\rm inter} = \mathbf{0.13874}$ (`N1-5`: `0.13836`), whereas the exact conditional Gaussian Bayes factor favors free $\beta$ across all $\rho_{\rm inter} \in [0, 0.9]$, with **$B_{10}(\tau=0.30^\circ, \rho_{\rm inter}=0.50) = \mathbf{3.81}$** (`N1-5`: `3.8164`).
  - *(Parenthetical raw `p_eff = 1` convention matching `N1-4` & Codex §2.2: $+0.21193^\circ \pm 0.0727^\circ$ at $\rho=0$, BIC crossing at $\rho_{\rm inter} = \mathbf{0.15259}$, and **$B_{10}(\tau=0.30^\circ, \rho_{\rm inter}=0.50) = \mathbf{3.9665}$** — exact 6-digit reconciliation by `N1-5`, zero contradiction.)*
- **Primary 100% On-Disk Sensitivity Table (`Track A`, zero external inputs — `ACT EB795 + HiLLiPoP H2`):** Combined significance varies smoothly from **`2.99σ`** ($\rho_{\rm inter}=0$) to **`2.45σ`** ($\rho_{\rm inter}=0.70$). *(Note: `N1-4 §4.2`'s assumed-independence combination of ACT + Eskilt HFI summary estimates across nuisance priors `0.11°–0.31°` is explicitly demoted to an illustrative appendix sensitivity box and excluded from all headline tables.)*

### 3.2 `P1.2` — Repaired Theorems `2.1`, `2.2`, `3.2`, `1`, and `2A` With Verified Codex Counterexamples
- **Theorem 2.1 (`N1-2`):** Explicit $\sqrt{2}$ Frobenius-orthonormal symmetrization scaling verified (`err_A_orth = 4.44e-16`, `err_logdet_orth = 0.00`, `N1-5` `7.1e-15`; unscaled shift $-2N_{\rm cross}\ln 2 = -8.317766$ verified to `5.33e-15`), cleanly separating Gaussian profiling, flat-prior marginalization, and Wishart likelihood.
- **Theorem 2.2 (`N1-2`):** Retracted "exact finite-sample sampling covariance of nonlinear $\hat\theta$". Verified Codex's $X\sim\mathcal{N}((\mu,0)^\top, I_2)$ counterexample (`200,000` MC/$\mu$): asymptotic Godambe predicts `20.000 > pi^2/4 = 2.4674` at $\mu=0.5$ and `2.0` vs. empirical **`0.6147`** at $\mu=1.0$ (`N1-5` exact match `0.6147`), converging cleanly in the high-SNR asymptotic regime (`emp/asymp = 1.0069, 1.0037, 1.0051` at $\mu=5,10,20$). Restated strictly as exact fixed-parameter score moments + PSD $\mathbf{B}_{\rm EIV}\succeq 0$ + **asymptotic** Godambe sandwich (with explicit non-PD and repeated- vs. fixed-calibration caveats).
- **Theorem 3.2 (`N1-2`):** Retracted false relative-angle "iff" claim; verified Codex's $\mathbf{F}=\mathbf{1}$ achromatic-dust counterexample: nullity rises `1 -> 2` ($\mathbf{e}_\beta$ nullspace proj `0.5774`), YET all $N_\nu - 1$ relative angles remain strictly identifiable via antisymmetric $(\alpha_j-\alpha_i)(EE+BB)$ (nullspace proj `6.11e-16`, `N1-5` `4.8e-16`).
- **Theorem 1 (`N1-3`):** Added explicit $\mathbb{E}[CD^*]=0$ assumption and verified Codex's correlated-dust counterexample ($\beta=0.28^\circ, \rho_{CD}=0.5 \implies \Phi^{(2)} = \mathbf{+0.0214955^\circ}$, exact 7-digit `N1-5` match) and real-product $\pi$ jump ($W=-0.125 \implies \Phi=180.0^\circ$).
- **Theorem 2A (`N1-3`):** Restricted verbatim to the explicit 5D linear span $\mathcal{S}_5 = \operatorname{span}\{1, \ell, \ell^{-1}, \ell^{-2}, \ln\ell\}$; verified Codex's out-of-span $g(x)=x^2$ ($x=\ell/600$) leakage **`-0.022887°`** per unit $D_\ell$ (annihilated to `<1e-14` in $\mathcal{S}_6$). **Scope note:** The 5-mode Eskilt acoustic filter is formulated in the linear small-angle regime ($\sim 8\times 10^{-5}\,$deg accuracy at $\beta=0.3^\circ$), whereas all multi-band HiLLiPoP and ACT likelihoods use exact finite-angle rotation matrices.

### 3.3 `P1.4` — Frozen `N1-2 ↔ N1-5` Common Spec & Permanent Closure of Factor-of-2 EIV Gap (`4.94e-12`!)
Independently loading all `36` raw Planck PR4 HiLLiPoP v4.2 FITS files reproduces `seat-2/wave3_common_spec_arrays.npz` (`b6ba8e70...`) to `1.42e-14`. Across all **10 intermediate matrices** (`F_obs_data`, `B_EIV`, `F_deb_data`, `V_EIV`, `F_pen_obs`, `F_pen_deb`, `Sig_naive_obs`, `Sig_naive_deb`, `Sig_sand_rand`, `Sig_sand_fixed`) × `8` fits (`H0–H3` prior & prior-free), `N1-2` and `N1-5` agree to **`4.94e-12`** at frozen $\hat\theta$ and **`1.16e-08`** after independent re-optimization (`max |Δθ| = 2.34e-08`, `0` nesting violations):

| Regime & Model | Max Matrix Rel Diff (Frozen / Re-Opt) | $\sigma(\mathbf{F}_{\rm obs}^{-1})$ [deg] | $\sigma(\mathbf{F}_{\rm deb}^{-1})$ [deg] | $\sigma_{\rm sand}^{\rm rand}$ [deg] | `Seat 2` Ratio ($\sigma_{\rm sand}/\sigma_{\rm deb}$) | `Seat 5` Ratio ($\sigma_{\rm sand}/\sigma_{\rm obs}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Prior `H1` | `9.86e-14` / `3.13e-11` | `0.1852` | `0.1972` | `0.2101` | `1.065×` | `1.135×` |
| Prior `H2` | `3.44e-14` / `6.18e-11` | `0.1886` | `0.2017` | `0.2157` | `1.070×` | `1.144×` |
| Prior `H3` | `2.48e-14` / `5.40e-11` | `0.1889` | `0.2021` | `0.2163` | `1.070×` | `1.145×` |
| Prior-Free `H1` | `1.02e-13` / `2.92e-09` | `0.4005` | `0.6307` | `0.9947` | **`1.577×`** | **`2.484×`** |
| Prior-Free `H2` | `1.35e-12` / `1.02e-10` | `0.4614` | `1.0623` | `2.4512` | **`2.308×`** | **`5.313×`** |
| Prior-Free `H3` | **`4.94e-12`** / **`1.16e-08`** | `0.4704` | `1.2015` | `3.0743` | **`2.559×`** | **`6.535×`** |

### 3.4 `P1.3` — Real `11,000`-Fit End-to-End Wave-2 Coverage Calibration With Exact Clopper-Pearson 95% CIs
All values transcribed verbatim from `seat-2/wave3_closeout_results.json` (`9cd0e81f...`) and exact binomial Clopper-Pearson 95% CIs from `seat-6/spotcheck_wave3_clopper.json` (`5e47ae7a...`; `N_MC = 500` each; `N_MC = 1,000` for LoLLiPoP Wishart pivot):

| Estimator & Regime | $\beta_{\rm true}$ | `optFail` / `nonPD` | 68% Cov `[CP 95% CI]` | 95% Cov `[CP 95% CI]` | Classification |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **HiLLiPoP Prior `H1`** | `0.00° / 0.28°` | `0 / 0` ; `0 / 0` | `69.6% [65.36, 73.61]` / `68.2% [63.92, 72.26]` | **`95.8% [93.65, 97.38]` / `96.4% [94.37, 97.85]`** | Calibrated Primary |
| **HiLLiPoP Prior `H2`** | `0.00° / 0.28°` | `0 / 0` ; `0 / 0` | `65.2% [60.84, 69.37]` / `65.6% [61.25, 69.76]` | **`94.8% [92.47, 96.58]` / `93.0% [90.40, 95.08]`** | Calibrated Primary |
| **HiLLiPoP Prior `H3`** | `0.00° / 0.28°` | `0 / 0` ; `0 / 0` | `71.6% [67.43, 75.51]` / `70.4% [66.19, 74.37]` | **`95.4% [93.18, 97.06]` / `96.4% [94.37, 97.85]`** | Calibrated Primary |
| **HiLLiPoP Prior-Free `H1`** | `0.00° / 0.28°` | `0 / 0` ; `0 / 0` | `67.2% [62.89, 71.30]` / `67.4% [63.10, 71.50]` | **`95.4% [93.18, 97.06]` / `94.0% [91.55, 95.92]`** *(vs naive `F_obs` `48.0–48.8%`!)* | Calibrated Primary |
| **ACT SACC 795 (`rho_x=0.0`)** | `0.00° / 0.28°` | `0 / 0` ; `0 / 0` | `67.0% [62.69, 71.11]` / `67.6% [63.30, 71.69]` | **`95.6% [93.41, 97.22]` / `94.6% [92.24, 96.41]`** | Calibrated Primary |
| **ACT SACC 795 (`rho_x=0.7`)** | `0.00° / 0.28°` | `0 / 0` ; `0 / 0` | `71.0% [66.81, 74.94]` / `67.6% [63.30, 71.69]` | **`94.2% [91.78, 96.08]` / `95.4% [93.18, 97.06]`** | Calibrated Primary |
| **ACT Self-Ref `[1000.5, 3500.5]`** | `0.00° / 0.28°` | `0 / 0` ; `0 / 0` | `73.2% [69.09, 77.04]` / `67.6% [63.30, 71.69]` | **`97.0% [95.10, 98.31]` / `94.4% [92.01, 96.25]`** | Calibrated Primary |
| **LoLLiPoP Wishart Pivot `T` (`1000-MC`)** | `0.00°` | `0 / 0` | `68.1% [65.11, 70.98]` | **`95.0% [93.46, 96.27]`** | Calibrated Primary |
| *HiLLiPoP Prior `H1` misspec (real dust-EB)* | `0.00° / 0.28°` | `0 / 0` ; `0 / 0` | `64.8% [60.44, 68.99]` / `60.4% [55.96, 64.71]` | `93.4% [90.86, 95.41]` / `90.2% [87.25, 92.66]` | Misspec Diagnostic (`-0.105°` bias) |
| *HiLLiPoP Prior `H2` fixed-$\alpha$* | `0.00° / 0.28°` | `0 / 0` ; `0 / 0` | `28.0% [24.10, 32.16]` / `32.6% [28.50, 36.90]` | `95.6% [93.41, 97.22]` / `96.0% [93.89, 97.54]` | Fixed-Cal Diagnostic (`+0.27°` shrinkage; `pull_std=1.004–1.029`) |
| **Prior-Free `H2` (UNCOND / COND PD)** | `0.00° / 0.28°` | `12/20` ; `12/28` | `59.4%` (`63.33%`) / `59.6%` (`64.36%`) | **`81.0% [77.18, 84.47]` (`86.35% [82.91, 89.33]`)** / **`79.2% [75.28, 82.87]` (`85.53% [81.99, 88.61]`)** | **Uncalibrated Weak-Identifiability Failure Regime (NOT claimed 95% CI!)** |
| **Prior-Free `H3` (UNCOND / COND PD)** | `0.00° / 0.28°` | `13/23` ; `16/26` | `60.0%` (`64.52%`) / `62.0%` (`67.54%`) | **`79.8% [75.84, 83.34]` (`85.81% [82.30, 88.85]`)** / **`79.6% [75.53, 83.12]` (`86.71% [83.26, 89.68]`)** | **Uncalibrated Weak-Identifiability Failure Regime (NOT claimed 95% CI!)** |

### 3.5 `P1.5` — Standardized Wilson Loops, Fixed `100A×100B` Split & Correlated `N_MC = 2,000` Null Trials (`N1-3` + `N1-5`)
- **Sign Aligned Across All Seats:** $\operatorname{Im}H_{ij} = EB_{ij} - EB_{ji}$; `(143A, 143B, 217A)` `[850, 1150)` = **`+8.142°`, `z_jk = +4.005σ`** (per-edge weighted `+4.052σ`).
- **Eskilt (2023) Five-Mode Acoustic Filter:** `[51, 1490]` = **`+0.290434° ± 0.071366° (+4.070σ)`**; peak centers `[200, 1350]` = **`+0.31531° ± 0.08107° (+3.889σ)`** (5-digit `N1-3`/`N1-5`/Codex agreement).
- **Fixed `100A × 100B` Odd/Even Split:** Peaks 2,4 minus Peaks 3,5 = **`-3.365σ`** (unfiltered) / **`-2.781σ`** (shared 5-mode filtered), exact 4-digit `N1-5` match.
- **Correlated Null Calibration (`N_MC = 2,000`, Retiring Šidák):** `N1-3` correlated null gives `2.40σ / 2.05σ / 1.86σ` across `18 / 36 / 72` WL tests (`N1-5` independent RNG Wishart null: `2.11σ / 1.88σ` for `36 / 72`), `100A×100B` `2.27σ / 1.73σ`, and ACT `8×4` (32-test) Cholesky null **`p_glob = 0.9960`** (`N1-5`: `0.9865`).

### 3.6 `P1.6` — LoLLiPoP Rank Separation (`399` vs. Full-Rank `299×299` EB) & Exact Wishart Pivot (`N1-2` + `N1-4` + `N1-5`)
- Full `897×897` `clcov_lolEB_NPIPE.fits` has rank `399` (`498` null eigenvalues $\le 1.40\times 10^{-20}$), whereas its **`299×299` `EB` subblock is strictly positive-definite (`rank = 299`, $\lambda_{\min} = 5.282\times 10^{-11}$)**.
- On `[2, 300]` full EB: $+1.27905^\circ \pm 0.11356^\circ$ ($Z_{\rm naive} = 11.263$, $Z_{\rm Hart} = 5.610$, $Q_{\min} = 1181.7013$), exact Wishart-Schur conditional pivot **`T = 2.8471`** (`df = 101`, $p = 0.00535$), contrasted with diagonal (`0.734σ`) and banded $|\Delta\ell|\le 5$ (`0.967σ`). Consistent `[2, 30]` pairs: linear `-2.4438° ± 1.8129°` (`T = -1.2505, p = 0.2119`), finite-angle raw `-2.4559° ± 1.8399°`, finite-angle HDS **`-2.4559° ± 1.9843°`**.
- Controlled `1,000-MC` exact Wishart null ($p=299, N_{\rm sim}=400$): naive $S^{-1}$ gives $\operatorname{std}(Z) = 4.03$ (`N1-5`: `4.09`), $|Z|>5$ in **`21.4%`** (`N1-5`: `21.1%`); Hartlap-only gives $|Z|>3$ in `13.6%` (`N1-5`: `13.0%`); exact pivot $T$ calibrates cleanly to **`68.1% / 95.0%`** (`N1-5`: `67.8% / 94.4%`).

### 3.7 `P1.7` — Red-Team Fixes & Explicit `8/8` `CE-W2-1..8` Verification (`N1-4` + `N1-5`)
- **Real 8-Field Wishart `CE-1B`:** Exact real 8-field Wishart vs. analytic propagation agrees to **`0.4%`** (`0.1789σ` vs. `0.1788σ`), confirming exact consistency without complex-Wishart inflation.
- **`CE-2E` (`CE-W2-1`) Patched on Disk (`78ce48d1...`):** Exact intrinsic $E/B = \mathbf{2.1678}$ (`2.167764`) synced across `N1-4` report & JSON (`0` remaining mismatches).
- **`CE-W2-3` Synced:** $\lambda = -0.408787$, $\Phi_{100,217,353} = -0.006305^\circ$, $K_4$ cycle-space residual `0.00e+00`.
- **Unconfounded `CE-W2-7`:** Exact unit-variance log-normal kurtosis ($E[m^2]=1$, zero covariance/AR(1) misspecification) yields `10/600` (`1.67%`) `>3σ` (`4,000-MC`: `1.875%`; `N1-5` independent `4,000-MC`: `1.85%` vs. `0.20%` Gaussian).
- **Native `NSIDE=512` PySM2 (`CE-W2-8`, Explicitly Verified in `N1-5` `W3_G8`):** Retired N/S ratio flips sign between $\ell_{\max}=15$ (`+25.17284`) and $\ell_{\max}=16$ (`-26.76228`), while stable hemispheric difference $\Delta D_{\rm NS}^{EB}$ stays strictly positive in **`[+0.05535, +0.07687] μK_RJ^2`**; native spatial-MBB `353→143` drift = **`+0.620737°`**; exact spatial-SED `2%` / `5%` hypothetical $5^\circ$ shell injections into LoLLiPoP $C_\ell$ = **`+0.1046° / +0.2616°`** (`[2, 15]`) and **`+0.1682° / +0.4204°`** (`[2, 30]`), matching `N1-5` to 4–6 digits.

### 3.8 `P1.8` — Windows ACL Repair (`584/584`), Manifest v1.2 & Zero Transcription Drift (`N1-1` + `N1-5`)
- Applied `icacls` `BUILTIN\Users:(OI)(CI)R` and `Everyone:(OI)(CI)R` across the entire `data/` tree (`0` byte changes), verified by `N1-5` across all **`584 / 584`** files (`0` `PermissionError`, `0` SHA-256 mismatches against `data/manifest.json` `831c5695...`). Stale `"~0.19%"` SACC scaling comment removed from `data/manifest.json`.
- `N1-5` automated audit passed **`85 / 85`** report-to-JSON transcription checks (`0` mismatches) across `N1-1..4`.
