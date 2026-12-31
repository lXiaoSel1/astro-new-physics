# Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra

**Topic N1 — Wave 4 Closeout (Codex Round 3 Submission Dossier)**  
- **Date (UTC):** `2026-12-31`  
- **Target Venue:** *Physical Review D* / *JCAP* (Methods & Public-Data Audit)  
- **Supersedes (Additive Only — Prior Wave 1, Wave 2, and Wave 3 Artifacts Preserved Bit-for-Bit Untouched):** `synthesis/N1_WAVE3_CODEX_SUBMISSION_DOSSIER.md` (audited at `69 / 100 — Major Revision` in `synthesis/codex_audit_N1_round2_gpt63_astra_max_20261230.md`)  
- **Programmatic Zero-Drift Generation:** Rendered 100% programmatically from disk-verified Wave-4 JSON outputs (`seat-2..6/` + `data/manifest.json`) by `synthesis/build_wave4_dossier.py`.  
- **Strict Scope Boundary:** This manuscript is strictly a methods and public-data identifiability/covariance audit. It does **not** claim to resolve the parent cosmological parity-violation tension (`Eskilt 2608.06480` vs. `Lonappan+ 2612.13768`), which remains **OPEN** and outside our narrowed scope. *(Internal priority/bounty archive metadata is maintained separately in `seat-6/wave4_final_gate_audit.md`, omitted from this journal-facing dossier per Codex Round 2 §7.)*

---

## 1. Transparent Two-Track Governance Summary (Zero Internal Rubric Contradiction)

| Governance Track | Strict Binary Verdict | Exact Verified Breakdown |
| :--- | :---: | :--- |
| **Codex Round-2 Publication Blockers (`§6 #1..#9`)** | **`9 / 9 CLOSED`** | `#1` (`0/48` PSD skies), `#2` (fundamental domain & `18/18` noiseless recovery `<= 8.93e-10°`), `#3` (conditional parametric coverage scope + headline ACT `n=1590`), `#4` (disproved necessity claims removed in `Thm 3.2/1/2A` + exact `S_5`), `#5` (fixed-cal `16.2%/14.0%` vs. random-cal `96.2%/96.0%` + separated `nonConv/bndHit/nonPD` + `246/246` exact CP CIs), `#6` (exploratory model-conditional `36/72/126` scoping), `#7` (synthetic existence classification, zero hardcoded Planck pass booleans), `#8` (zero-cached-NPZ raw-FITS rebuild + `776/776` row-specific cells `0` drift + `5/5` negative controls caught + executable rebuild), `#9` (restricted LoLLiPoP Wishart diagnostic scope). |
| **Codex Round-2 Localized Polish (`§7`)** | **`9 / 9 CLOSED`** | Exact `rho=0` ACT values, explicit `[1000.5, 3000.5]` vs. Table-1 `[lmin_i, 4000.5]` calibration ranges, `36/72/126` Wilson families, standardized `H_ij = E[P_i^* P_j]` across all Wave-4 seats (`N1-3/4/5`), full 64-hex SHA-256 registry, `1.2625 GiB`, rank-vs-Wishart distinction, **`Erler et al. (2019, arXiv:1809.06446)`** credit, no journal-facing priority/bounty preamble. |
| **Seat `N1-5` Hardened Clean-Room Verification** | **`10 / 10 PASS`** | `cached_npz_used_as_input = False`; `776/776` row-specific cells (`0` drift); `5/5` negative controls caught; `0` hype hits; `0` retired-claim hits; `584/584` data files (`1.2625 GiB`, `1,355,626,386 B`, `0` `PermissionError`). |
| **Seat `N1-6` Narrowed Methods-Paper Rubric (Track 2)** | **`GO` (`83 / 100`)** | Zero-fallback `spotcheck_wave4.py`: `246/246` CP CIs (`max_abs_diff = 0.0`), `3/3` Seat-6 negative controls caught. |
| **Original Locked Wave-1 Discovery Charter (Track 1, Verbatim)** | **`2 / 10 PASS`, `8 / 10 FAIL`** | Transparently preserved with zero retroactive relaxation (`N1-G1, G9` PASS; `G2..G8, G10` FAIL under original discovery charter; `D4 <= 7` cap strictly enforced -> `59 / 100`; Track 1 retired/pivoted to Track 2). |

---

## 2. Full 64-Hex SHA-256 Artifact Registry (Zero Truncated Digests)

All prior Wave-1, Wave-2, and Wave-3 files remain bit-for-bit untouched. Every Wave-4 artifact below is readable in a read-only sandbox:

| Seat | Artifact Path (relative to `nobel-N1-cosmic-birefringence/`) | Size (B) | Exact 64-Hex SHA-256 |
| :---: | :--- | :---: | :--- |
| `N1-1` | `data/manifest.json` | `285,878` | `831c569599f09e526af5a71dedf1f94d6213841c5937939a7a76d3b32c15ac05` |
| `N1-1` | `seat-1/wave3_repro_and_acl_fix.md` | `3,778` | `ae13d51f3ddec194c6748baafc9e3d72c34f6f8358370a62c5dca32c357fec58` |
| `N1-2` | `seat-2/wave4_closeout.py` | `91,541` | `eaa8ab6a117c4a7627aad8045c197b909f29dbcdc3f6d84f95ba7aa5dbb061e4` |
| `N1-2` | `seat-2/wave4_closeout_results.json` | `111,670` | `14dcf55e1abcd4aaf8e7e82c7bd5e5a8fe2fc85d2564e30a3a3642dfd6c2f788` |
| `N1-2` | `seat-2/wave4_closeout_report.md` | `20,266` | `2794c0cf3a0df68e3844c78937969c46bd4dfd4fe5bf249fbdaf32b16fe60254` |
| `N1-2` | `seat-2/wave3_common_spec.json` | `230,062` | `c78b9850da0e37719527f450c2ae611778c89a10303b3da08cbbc9b5a5753f17` |
| `N1-2` | `seat-2/wave3_common_spec_arrays.npz` | `912,226` | `b6ba8e70eb0fedc78a1d6dca7f4516227c4b2baf0583d3e6814cf2165a763fd4` |
| `N1-3` | `seat-3/wave4_closeout.py` | `117,009` | `ad4420b7cb215932dd1e63a2ce834c5e930318228a02bf4a82ac396655933c14` |
| `N1-3` | `seat-3/wave4_closeout_results.json` | `145,683` | `55e2d044debca8c96fb76ef27c5437293e47e71eed6f3e061042f38e49712258` |
| `N1-3` | `seat-3/wave4_closeout_report.md` | `24,457` | `075b4a84cdf41f19addc16e85a6b605ab832406c5905bbd042784caeedd00c3a` |
| `N1-4` | `seat-4/wave4_redteam_closeout.py` | `54,238` | `ca2507111d5748669895c3fb1f847a728291d9e926d670e4f79733c8769012f0` |
| `N1-4` | `seat-4/wave4_redteam_results.json` | `14,330` | `e14dda15257d871ab6a0f4dc0759da6d6672d2a14d2b37867f64b04efcfac304` |
| `N1-4` | `seat-4/wave4_redteam_report.md` | `12,540` | `6e8b349028df2e1bf9cea81de63a217dd2b9936fab18bb847bf06bb706c18718` |
| `N1-5` | `seat-5/wave4_verify.py` | `205,228` | `9f59ed6b2306ec8783a83c71eb8af775d49948c600df346ab78e2c6317460447` |
| `N1-5` | `seat-5/wave4_verification_results.json` | `47,388` | `5f740b600cae44583c01bdcf6961f100159adbde1088e692552bcb722c8a9a92` |
| `N1-5` | `seat-5/wave4_verification_report.md` | `17,836` | `86aa1573b829d403909adbe5eba2da231cb162311ce0d30b21a0f381b1e75614` |
| `N1-6` | `seat-6/spotcheck_wave4.py` | `20,302` | `bcfb975c2cd755651cccb5d6eed65664d23ab7947258e29461d7071ee18a0208` |
| `N1-6` | `seat-6/spotcheck_wave4.json` | `6,842` | `a7a0f08a7cf8942cdeec5aeefcb348ee4d5a0b3699f0842ddffe72e82ef8187d` |
| `N1-6` | `seat-6/wave4_final_gate_audit.md` | `34,109` | `67a4f1435a4733ffc81e42fe1cbe0eca654057d9e232c2b49eebeacc339a791e` |

---

## 3. Complete Point-by-Point Closure of Codex Round-2 Blockers `#1 .. #9`

### 3.1 Blocker `#1` — Strictly Physical PSD Noiseless Sky Generator (`0 / 48` Non-PSD Bins)
- Replaced independently clipped foreground `EE/BB` with a strictly PSD per-bin $4\times 4$ latent two-component $(E_1, E_2, B_1, B_2)$ dust covariance matrix mapped via physical MBB SEDs $\mathbf{F} = [f_1, f_2]$ (`seat-2/wave4_closeout.py`).
- **Hard `assert non_psd_bins == 0` verified independently by `N1-5` (`max eig diff = 2.822e-14`):**
  - `H1` (`0.00° / 0.28°`): **`0/48` & `0/48`** non-PSD (`min_eig_3freq = -3.084e-14`).
  - `H2` (`0.00° / 0.28°`): **`0/48` & `0/48`** non-PSD (`min_eig_3freq = -2.155e-14`).
  - `H3` (`0.00° / 0.28°`): **`0/48` & `0/48`** non-PSD (`min_eig_3freq = +8.590e-06`).

### 3.2 Blocker `#2` — Fundamental Angular Domain & `18 / 18` Noiseless Recovery (`0` Branch Flips)
- Explicitly defined the injective fundamental parameter domain $\mathcal{D}_{\rm fund} = \{|\alpha_i| < 22.5^\circ, |\beta| < 22.5^\circ\}$ resolving the exact profiled symmetry $\beta \mapsto 45^\circ - \beta$ of $\frac{1}{2}\sin(4\beta)(EE-BB)$ (verified exact $\chi^2$ invariance diff `1.455e-11`), enforced bounded LM + `L-BFGS-B` inside `[-22.0°, +22.0°]` with multi-start verification, and tightened LoLLiPoP `xatol = 1e-13` + Gauss–Newton polish.
- **All `18 / 18` noiseless recoveries from zero initialization PASS (`0` branch flips):**
  - Prior-free HiLLiPoP `H1, H2, H3` at `0.3°` & `5.0°` (both zero-dust-$EB$ and PSD dust-$EB$), LoLLiPoP `[2, 30]` (`0.00e+00°` error), ACT `n=795` & `n=1590` (`<= 5.55e-17°`): Seat-2 `max |beta_hat - beta_inj| = 8.934e-10°`; independent Seat-5 verification `max |err| = 3.553e-15°`.

### 3.3 Blockers `#3` & `#5` — Conditional Parametric Coverage (`13,000` Nonlinear Fits + `1,000` Wishart MC), Fixed-Cal Collapse & Exact `k/n_denom` Clopper–Pearson CIs
- **Explicit Scope (`Blocker #3`):** All HiLLiPoP and ACT Monte Carlo experiments below are strictly **conditional parametric coverage calibrations under a frozen estimated covariance model** ($\widehat{\mathbf{\Sigma}}$, $c_{\rm mc}$, and $p_{\rm eff}$ held fixed during Monte Carlo replication).
- **Headline ACT `n=1590` Coverage Added:** Added `2,000` full fits (`N_MC = 500` × `rho_cross in {0.0, 0.7}` × `beta in {0.00°, 0.28°}`) matching the headline `n=1590` joint estimator (`0/2,000` failures).
- **Prominent Fixed-Calibration vs. Random-Calibration `H2` Contrast (`Blocker #5`):** Under a fixed instrumental calibration realization (`prior_H2_fixed_alpha_ensemble`), the random-calibration sandwich achieves `96.2%` / `96.0%` 95% coverage (`pull_std = 0.443 / 0.382`), whereas the **fixed-calibration sandwich** — while accurately tracking dispersion around the shrinkage-biased mean (`pull_std = 1.074 / 0.927`, bias `+0.2620° / +0.2670°`) — collapses to **`16.2%` [13.08, 19.73]%** (`0°`) and **`14.0%` [11.08, 17.35]%** (`0.28°`) nominal 95% coverage of the true parameter.
- **Exact Event Separation (`nonConv / bndHit / nonPD`) & Exact Clopper–Pearson 95% CIs (`246 / 246` independently verified by both `N1-5` and `N1-6` to `max_abs_diff = 0.0`):**

| Estimator & Regime (`beta = 0.00° / 0.28°`) | `nonConv/bndHit/nonPD` | 68% Cov `[CP 95% CI]` | 95% Cov `[CP 95% CI]` | Classification |
| :--- | :---: | :---: | :---: | :--- |
| HiLLiPoP Prior `H1` (uncond `k/500`) | `0/0/0` ; `0/0/0` | `71.2%` [67.01, 75.13]% / `68.2%` [63.92, 72.26]% | **`96.0%`** [93.89, 97.54]% / **`95.4%`** [93.18, 97.06]% | Calibrated Conditional Primary |
| HiLLiPoP Prior `H2` (uncond `k/500`) | `0/0/0` ; `0/0/0` | `68.4%` [64.12, 72.46]% / `66.6%` [62.28, 70.73]% | **`94.8%`** [92.47, 96.58]% / **`93.4%`** [90.86, 95.41]% | Calibrated Conditional Primary |
| HiLLiPoP Prior `H3` (uncond `k/500`) | `0/0/0` ; `0/0/0` | `72.6%` [68.46, 76.47]% / `64.6%` [60.23, 68.79]% | **`94.2%`** [91.78, 96.08]% / **`95.0%`** [92.71, 96.74]% | Calibrated Conditional Primary |
| HiLLiPoP Prior-Free `H1` (uncond `k/500`) | `0/0/0` ; `0/0/0` | `72.0%` [67.84, 75.90]% / `71.6%` [67.43, 75.51]% | **`95.2%`** [92.94, 96.90]% / **`95.8%`** [93.65, 97.38]% | Calibrated Conditional Primary |
| ACT DR6 Headline `n=1590` (`rho_cross=0.0`) | `0/0/0` ; `0/0/0` | `67.8%` [63.51, 71.88]% / `70.6%` [66.39, 74.56]% | **`95.2%`** [92.94, 96.90]% / **`95.2%`** [92.94, 96.90]% | Calibrated Conditional Primary |
| ACT DR6 Headline `n=1590` (`rho_cross=0.7`) | `0/0/0` ; `0/0/0` | `67.8%` [63.51, 71.88]% / `71.8%` [67.63, 75.71]% | **`94.4%`** [92.01, 96.25]% / **`94.4%`** [92.01, 96.25]% | Calibrated Conditional Primary |
| ACT DR6 `n=795` EB (`rho_cross=0.0`) | `0/0/0` ; `0/0/0` | `72.2%` [68.05, 76.09]% / `67.2%` [62.89, 71.30]% | **`96.2%`** [94.13, 97.70]% / **`95.4%`** [93.18, 97.06]% | Calibrated Conditional Primary |
| ACT DR6 `n=795` EB (`rho_cross=0.7`) | `0/0/0` ; `0/0/0` | `70.2%` [65.98, 74.18]% / `68.6%` [64.33, 72.65]% | **`95.4%`** [93.18, 97.06]% / **`95.6%`** [93.41, 97.22]% | Calibrated Conditional Primary |
| ACT Self-Ref `[1000.5, 3500.5]` (`k/500`) | `0/0/0` ; `0/0/0` | `68.4%` [64.12, 72.46]% / `66.4%` [62.07, 70.53]% | **`96.8%`** [94.86, 98.16]% / **`97.2%`** [95.35, 98.46]% | Calibrated Conditional Primary |
| LoLLiPoP Wishart Pivot `T` (`1000-MC`, `b=0°`) | `0/0/0` | `68.0%` [65.01, 70.88]% | **`94.2%`** [92.57, 95.57]% | Controlled Wishart Diagnostic |
| *HiLLiPoP Prior `H1` misspec (PSD `H2` dust-EB)* | `0/0/0` ; `0/0/0` | `61.6%` [57.18, 65.88]% / `63.0%` [58.60, 67.24]% | **`91.8%`** [89.04, 94.05]% / **`92.4%`** [89.72, 94.57]% | Misspecification Diagnostic |
| **Fixed-Cal `H2` — Random-Cal Sandwich** | `0/0/0` ; `0/0/0` | `31.0%` [26.97, 35.26]% / `27.8%` [23.91, 31.95]% | **`96.2%`** [94.13, 97.70]% / **`96.0%`** [93.89, 97.54]% | Fixed-alpha Ensemble (Random-Cal SE) |
| **Fixed-Cal `H2` — Fixed-Cal Sandwich** | `0/0/0` ; `0/0/0` | `5.0%` [3.26, 7.29]% / `1.0%` [0.33, 2.32]% | **`16.2%`** [13.08, 19.73]% / **`14.0%`** [11.08, 17.35]% | **Fixed-alpha Coverage Collapse (Shrinkage Bias!)** |
| Prior-Free `H2` (UNCOND `k/500`) | `0/6/28` ; `0/9/23` | `62.0%` [57.58, 66.27]% / `62.6%` [58.19, 66.86]% | **`82.2%`** [78.56, 85.45]% / **`79.4%`** [75.59, 82.86]% | Uncalibrated Weak-ID Failure Regime (NOT claimed 95% CI) |
| Prior-Free `H2` (COND-PD `411/469` ; `397/469`) | `0/6/28` ; `0/9/23` | `66.1%` [61.62, 70.38]% / `66.7%` [62.27, 70.99]% | **`87.6%`** [84.31, 90.47]% / **`84.6%`** [81.06, 87.79]% | Uncalibrated Weak-ID Failure Regime (NOT claimed 95% CI) |
| Prior-Free `H3` (UNCOND `k/500`) | `39/6/26` ; `50/5/31` | `55.2%` [50.72, 59.62]% / `57.6%` [53.13, 61.98]% | **`76.2%`** [72.22, 79.87]% / **`75.4%`** [71.38, 79.12]% | Uncalibrated Weak-ID Failure Regime (NOT claimed 95% CI) |
| Prior-Free `H3` (COND-PD `381/435` ; `377/424`) | `39/6/26` ; `50/5/31` | `63.4%` [58.73, 67.98]% / `67.9%` [63.25, 72.35]% | **`87.6%`** [84.11, 90.54]% / **`88.9%`** [85.53, 91.74]% | Uncalibrated Weak-ID Failure Regime (NOT claimed 95% CI) |

*(Note: Prior-free `H1` naive `F_obs` coverage is `51.8%` / `49.2%`, rescued to `95.2%` / `95.8%` by Godambe sandwich. Weakly identified Prior-Free `H2/H3` are explicitly retained solely as diagnosed uncalibrated finite-sample failure regimes, never as claimed calibrated 95% CIs.)*

### 3.4 Blocker `#4` — Repaired Mathematical Theorems (`Thm 2.1, 2.2, 3.2, 1, 2A`) & Exact $\mathcal{S}_5$ Basis
- **Theorem 2.1 (`PASS` Round 2):** Explicit $\sqrt{2}$ Frobenius-orthonormal symmetrization scaling (`-12 ln 2 = -8.317766` unscaled shift) under orthonormal-complement hypotheses, separating Gaussian profiling, flat-prior marginalization, and Wishart likelihood.
- **Theorem 2.2 (`PASS` Round 2):** Exact fixed-parameter score moments + PSD $\mathbf{B}_{\rm EIV}\succeq 0$ + **asymptotic** Godambe sandwich under explicit regular-identification and increasing-information assumptions (verified on Codex $X\sim\mathcal{N}((\mu,0)^\top, I_2)$ counterexample).
- **Theorem 3.2 (`Blocker #4a` Repaired):** Retracted false necessity claim ("only if $\mathbf{1}\notin\operatorname{span}(\mathbf{F})$"). Verified Codex §4.2's 4-channel, 3-bin restricted-template counterexample ($\mathbf{F}=\mathbf{1}$, $C=(1,2,1), G=(1,1,2), t=(1,1,1)$): $\det = -4.0$, full Fisher **rank `6/6`** (`min_eig = 0.958204`). Restated strictly via the stacked frequency-pair $\times$ multipole-bin Jacobian (with graph connectivity & spanning-tree nondegeneracy for relative angles).
- **Theorem 1 (`Blocker #4b` Repaired):** Retracted false "if and only if" claim. Verified Codex R2's 3-channel counterexample ($P_1 = zC + rC - A - B + N$, $P_2 = zC + A$, $P_3 = zC + B$, $r=0.5$, `1,001` angles): $\mathbb{E}[C^* D_1] = 0.5 \ne 0$, strictly PD coherence (`min_eig = 1.000000`), yet **`max |W_123(beta) - 1/4| = 3.334e-16`**. Restated vanishing CMB–foreground cross-coherence and matched edge weights strictly as **sufficient** conditions (retaining R1 correlated-dust counterexample `+0.0214955°` and $W<0 \implies \Phi=180.0^\circ$).
- **Theorem 2A (`Blocker #4b` Repaired & Exact Basis Locked):**
  - Exact implemented five-mode basis: **$\mathcal{S}_5 = \operatorname{span}\{1, x^{-0.42}, x^{-1}, x, x^{-0.42}\ln x\}$**, with $x = \ell/600$ (Planck/Eskilt) or $\ell/1500$ (ACT).
  - Flagship Eskilt (2023) conditional acoustic rotation measurement: **`+0.290434° ± 0.071366° (+4.06962σ)`** (linear small-angle regime; calibration-dependent as absolute cosmic birefringence; credited to **`Erler et al. (2019, arXiv:1809.06446)`** for constrained matched filtering).
  - Retracted false necessity claim ($\dim\ker\mathbf{w}_{\rm ac}^\top = 71 > 5$). Verified Codex R2's out-of-span zero-response function $g_{\rm null}(x) = x^3 - (w^\top x^3 / w^\top x^2) x^2$: augmented design rank **`6`**, filter response **`-7.526e-18 rad`**. Restated strictly as the **sufficient** annihilation guarantee $\mathbf{g}\in\mathcal{S}_5 \implies \mathbf{w}_{\rm ac}^\top \mathbf{g} = 0$.
  - Synchronized out-of-span leakages (`N1-3` vs. `N1-5` max diff `6.616e-13`): $x^2 \to$ `-0.022887°`, $x^{-2} \to$ **`+0.853138°`**, $x^3 \to$ **`-0.096897°`**, $\ln^2(x) \to$ **`+0.005733°`**.

### 3.5 Zero-Cached-NPZ `P1.4` Raw-FITS Reconciliation (`N1-5` Independent Rebuild)
`N1-5` rebuilt ALL `15` common-spec arrays (`c_mc_cal = 1.199557082117`) and ALL `80` intermediate matrices **100% directly from all `36` raw HiLLiPoP FITS files** (`cached_npz_used_as_input = False`), matching `seat-2/wave3_common_spec_arrays.npz` to `rel_frob = 1.013e-15` (`cov_cal_batch` `3.109e-16`) and matching all `80` matrices to **`1.073e-12`** (frozen) / **`1.808e-08`** (independent re-opt, `0` nesting violations):

| Regime & Model | Max Matrix Rel Diff (Frozen / Re-Opt) | $\sigma(\mathbf{F}_{\rm obs}^{-1})$ [deg] | $\sigma(\mathbf{F}_{\rm deb}^{-1})$ [deg] | $\sigma_{\rm sand}^{\rm rand}$ [deg] | `Seat 2` Ratio ($\sigma_{\rm sand}/\sigma_{\rm deb}$) | `Seat 5` Ratio ($\sigma_{\rm sand}/\sigma_{\rm obs}$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Prior `H1` | `3.061e-14` / `3.367e-11` | `0.1852` | `0.1972` | `0.2101` | **`1.065x`** | **`1.135x`** |
| Prior `H2` | `4.021e-14` / `6.193e-11` | `0.1886` | `0.2017` | `0.2157` | **`1.070x`** | **`1.144x`** |
| Prior `H3` | `3.007e-14` / `5.397e-11` | `0.1889` | `0.2021` | `0.2163` | **`1.070x`** | **`1.145x`** |
| Prior-Free `H1` | `2.115e-13` / `2.918e-09` | `0.4005` | `0.6307` | `0.9947` | **`1.577x`** | **`2.484x`** |
| Prior-Free `H2` | `1.073e-12` / `2.209e-10` | `0.4614` | `1.0623` | `2.4512` | **`2.308x`** | **`5.313x`** |
| Prior-Free `H3` | `9.193e-13` / `1.808e-08` | `0.4704` | `1.2015` | `3.0743` | **`2.559x`** | **`6.535x`** |

### 3.6 Blocker `#6` — Exploratory Model-Conditional Wilson-Loop & Odd/Even Split Diagnostics (`36 / 72 / 126`)
- **Standardized Orientation Across All Wave-4 Seats (`N1-3`, `N1-4`, `N1-5`):** $H_{ij} = \mathbb{E}[P_i^* P_j] = (EE_{ij}+BB_{ij}) + i(EB_{ij}-EB_{ji})$ *(explicitly superseding Seat 3 line 27's parallel-execution reference to Seat 4's retired Wave-3 orientation)*.
- **Raw Measurements (`N1-3` & `N1-5`):** `(143A, 143B, 217A)` `[850, 1150)` = **`+8.1427°` (`+4.0053σ` matched / `+4.0521σ` per-edge)**; `143A×143B` unfiltered even/odd = **`+0.59851° ± 0.08785°` / `+0.42049° ± 0.13142°`**; `100A×100B` odd/even contrast = **`-3.3647σ`** (unfiltered) / **`-2.7813σ`** (shared 5-mode filtered).
- **Exploratory Model-Conditional `N_MC = 2,000` Null Families (9-Tap FIR Mask Approximation `r_2=-0.0525, r_4=-0.0269`; Experiment-Wide Exact Significance Explicitly Withdrawn):**
  - HiLLiPoP matched-weight Wilson-loop families (**`36 / 72 / 126`** tests): `p_fam = 0.01649 (2.40σ)` / `0.04048 (2.05σ)` / `0.06347 (1.86σ)`; combined `252`-test cross-weighting family: `p_fam = 0.07646 (1.77σ)`.
  - HiLLiPoP odd/even (`6 / 12 / 18` tests incl. Peak-1 variant): `unfilt 6` `p_fam = 0.0235 (2.27σ)`, `filt5 6` `p_fam = 0.0845 (1.73σ)`, `combined 12` `p_fam = 0.0285 (2.19σ)`, `combined 18 (incl. Peak-1)` `p_fam = 0.0295 (2.18σ)`. ACT `32`-test clean SACC null: `max|Z| = 1.2625`, `p_fam = 0.9960`.

### 3.7 Blocker `#7` — Synthetic Existence Constructions & Exact `CE-1B` / `8/8` `CE-W2-1..8` Verification
- Completely removed all hardcoded `"passes_Planck2018XI_bounds": True` booleans (`no_hardcoded_pass_booleans = True`). All constructions (`CE-1B`, `CE-2E`, `CE-W2-1..8`) are formally classified strictly as **synthetic existence constructions satisfying selected physical diagnostics**; full multi-observable compatibility with Planck 2018 XI / Clark et al. (2021) remains explicitly **OPEN**.
- **Standardized `CE-1B` (`dust_amp = 3200`, `23` bins, `H_ij = E[P_i^* P_j]`):** Seat-4 real 8-field Wishart = **`0.178682σ`** vs. analytic **`0.178794σ`**; independent Seat-5 exact-spec Wishart = **`0.179018σ`** vs. analytic **`0.178792σ`** (`psi_TB(ell=81) = -0.43396°`, `E/B = 1.999288`).
- **`CE-2E` & `CE-W2-1..8` (`8 / 8` Verified):** `CE-2E` rigid `E/B = 1.862902` / restoring `2.0` at **`2.167765`** (`psi_TB = +0.14399°`); `CE-W2-3` `lambda = -0.408787`, `Phi_100_217_353 = -0.006305°`; **`CE-W2-5` exact std = `2.027707°`** (stale `3.28°` retired); `CE-W2-7` exact analytic lognormal `>3σ` tail = **`1.9270%`** (`s=0.80`, vs. `4000-MC` `1.875%`); `CE-W2-8` native `NSIDE=512` PySM2 N/S ratio flip **`+25.17284 -> -26.76228`**, stable diff **`[+0.05535, +0.07687] uK_RJ^2`**, drift **`+0.620737°`**, hypothetical spatial-SED 2%/5% shells **`+0.1046° / +0.2616°`** (`[2, 15]`) and **`+0.1682° / +0.4204°`** (`[2, 30]`).

### 3.8 Blockers `#8` & `#9` — ACT Dual-Range Harmonization, Restricted LoLLiPoP Diagnostic, Row-Specific Audit & `5 / 5` Negative Controls
- **ACT DR6 (`n=1590`) Exact `rho=0` & Dual EE-Calibration Range Reconciliation:**
  - *Primary (`Seat 2`, EE `[1000.5, 3000.5]` `p_eff`-calibrated):* $\hat\beta(\rho=0) = \mathbf{+0.210117^\circ \pm 0.072424^\circ}$ (`Z = 2.9012`), BIC crossing **`0.138740`**, $B_{10}(\tau=0.30^\circ, \rho=0.50) = \mathbf{3.814646}$.
  - *Raw `p_eff = 1` (`Seat 4` / Codex convention):* $\hat\beta(\rho=0) = \mathbf{+0.211953^\circ \pm 0.072664^\circ}$, BIC crossing **`0.152593`**, $B_{10} = \mathbf{3.966539}$.
  - *Table-1 `[lmin_i, 4000.5]` EE sensitivity (`Seat 5` Wave-3 range):* $\hat\beta(\rho=0) = +0.210104^\circ \pm 0.072437^\circ$, BIC crossing `0.138368`, $B_{10} = 3.816455$.
- **LoLLiPoP Restricted Scope (`Blocker #9`):** Explicitly restricted strictly to a **controlled high-dimensional Wishart covariance-instability diagnostic** (withdrawing primary cosmological reionization interpretation in favor of `Tristram et al. (2309.10034)` modified Hamimeche–Lewis likelihood, and noting numerical rank `399` is consistent with — but does not prove — a 400-simulation Wishart covariance). Full `897×897` rank **`399`** vs. strictly PD `299×299` EB subblock rank **`299`** (`min_eig = 5.282385e-11`); `[2, 300]` full EB = `+1.279045° ± 0.113560°` (`Q_min = 1181.701301`, exact Wishart pivot **`T = 2.847058`**, `df = 101`, `p = 0.005346`); `[2, 30]` diagnostic-only linear `-2.443809° ± 1.812903°` (`T = -1.250529`), finite-angle raw `-2.455822° ± 1.839878°`, and finite-angle HDS **`-2.455822° ± 1.984280°`** (simplified Dodelson–Schneider primary matching Codex R2; exact Percival 2014 $\sqrt{m_1/h}$ variant in `N1-5`: `± 1.984661°`, `0.019%` delta).
- **Hardened Verification (`Blocker #8`):** `776/776` explicit table cells verified (`0` drift, `0` substring greps, `0` silent fallbacks); **`5/5` in-memory negative controls CAUGHT** (`NC-1` BIC=`888`, `NC-2` `H1 cov68=0% / cov95=93%`, `NC-3` `CE-W2-8` sign violation, `NC-4` `H2 min_eig=-0.01` & `5°->40°`, `NC-5` deleted required JSON keys -> all flipped `PASS -> FAIL`).

---

## 4. Complete Executable Rebuild Sequence & Environment Lock (`P1.8`)

- **Verified Environment:** `Python 3.12.10`, `NumPy 2.6.0`, `SciPy 1.18.1` (`scipy.special.sph_harm_y`), `Astropy 8.0.3`, `Windows-11-10.0.26300-SP0`, CPU-only (`OMP_NUM_THREADS=2`, `MKL_NUM_THREADS=2`, `OPENBLAS_NUM_THREADS=2`, `NUMEXPR_NUM_THREADS=2`), Peak RSS `1,364.6 MB < 2,048 MB`.
- **Payload Integrity:** `584 / 584` files (`1,355,626,386 B` = **`1.2625 GiB`**), `0` `PermissionError`, `0` SHA-256 mismatches.

```powershell
$env:OMP_NUM_THREADS='2'; $env:MKL_NUM_THREADS='2'; $env:OPENBLAS_NUM_THREADS='2'; $env:NUMEXPR_NUM_THREADS='2'
$py = 'd:\AIForMath\projects\astro-new-physics\.venv-astro\Scripts\python.exe'
$n1 = 'd:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence'
& $py "$n1\seat-2\wave4_closeout.py"
& $py "$n1\seat-3\wave4_closeout.py"
& $py "$n1\seat-4\wave4_redteam_closeout.py"
& $py "$n1\seat-5\wave4_verify.py"
& $py "$n1\seat-6\spotcheck_wave4.py"
& $py "$n1\synthesis\build_wave4_dossier.py"
```
