# Wave 2 Real-Data Cosmic Birefringence Forensics Report
## Seat N1-2 (Blue Team Main Lead) — Unblinded Clash on Real Public ACT DR6.02 × Planck PR4 (HiLLiPoP v4.2, LoLLiPoP, Eskilt HFI) × Planck PR3 × WMAP DR5

- **Seat / Role:** N1-2 (Blue Team Main Lead)
- **Date:** 2026-12-30
- **Data Provenance:** **100% real public CMB bandpowers & covariances on disk** (zero synthetic data in any Wave 2 fit; Wave 1 synthetic benchmark files remain untouched in `seat-2/wave1_*`).
- **Pipeline Script:** `seat-2/wave2_real_data_pipeline.py` (CPU-only, `OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2`, runtime `15.58 s`, exit code `0`, all nested-monotonicity `assert` checks passed with `tol = 1e-6`).
- **Verified Results JSON:** `seat-2/wave2_real_data_results.json`
  - **SHA-256:** `1ced7c7ae27790930ee73ab239ebeea9d40f5db7248c9017ff4b02ef283541c9`
- **Polarization Sign Convention (Verified Across All Datasets per Seat N1-1 Audit):** COSMO / HEALPix convention:
  $$E^o_\ell = E_\ell \cos 2\theta - B_\ell \sin 2\theta, \qquad B^o_\ell = E_\ell \sin 2\theta + B_\ell \cos 2\theta,$$
  so positive total rotation $\gamma_i = \alpha_i + \beta > 0$ produces $+C_\ell^{EB} = +\tfrac{1}{2}\sin(4\gamma)(C_\ell^{EE}-C_\ell^{BB}) > 0$ and $+C_\ell^{TB} = +\sin(2\gamma) C_\ell^{TE} > 0$.

---

## Executive Summary (Unvarnished Verdict)

1. **No `>3σ` Cosmic Birefringence Discovery Survives Realistic Systematics:**
   When our exact finite-angle multi-frequency estimator, full-covariance SACC/NPIPE likelihoods, exact **Theorem 2.2 Godambe Errors-in-Variables (EIV) Sandwich**, Hartlap + Dodelson–Schneider debiasing, and Seat N1-4's Kill #3 systematic budget ($\rho_{\alpha,\rm ACT}=0.70$, non-Gaussian dust inflation $k_{\rm NG}=1.5$, Hartlap $k_{\rm Hart}=1.17$) are applied directly to the real public ACT DR6 + Planck PR4 data:
   - **ACT DR6 standalone** drops from $+6.10\sigma$ (stat-only, $\hat{\gamma}=+0.1953^\circ \pm 0.0320^\circ$) to **$+2.80\sigma$** under official Murphy (2024) optics priors (`0.09°/0.11°`, within-tube $\rho_{\rm tube}=0.90$, cross-tube $\rho_{\rm cross}=0$), to **$+2.22\sigma$** at $\rho_{\rm cross}=0.70$ ($+0.2079^\circ \pm 0.0936^\circ$), and to **$+1.37\sigma$** ($+0.1863^\circ \pm 0.1360^\circ$) under Seat N1-4's conservative `0.15°` uniform prior at $\rho=0.70$.
   - **Joint ACT DR6 + Published Full-HFI Planck PR4 (`100–353 GHz`)** drops from **`+3.73σ` raw / `+3.51σ` dust-mitigated** (Murphy baseline, $\rho_{\rm cross}=0$) down to **`+2.56σ` ($p=0.0103$) raw / `+2.46σ` ($p=0.0138$) dust-mitigated** at the Kill #3 operating point ($\rho_{\rm cross}=0.7, k_{\rm NG}=1.5, k_{\rm Hart}=1.17$) with official Murphy priors — and collapses to **`+1.95σ` ($p=0.0516$) raw / `+1.81σ` ($p=0.0701$) dust-mitigated** under Seat N1-4's conservative `0.15°` ACT prior budget.
   - **100% On-Disk Joint (`Murphy ACT DR6` + `Planck PR4 HiLLiPoP H2`, no 353 GHz):** **`+2.99σ`** baseline $\to$ **`+2.23σ`** ($p=0.0258$) under Kill #3.

2. **Real Internal ACT DR6 `90 vs 150 GHz` Chromatic/Instrumental Tension Independently Confirmed Across Four Orthogonal Probes:**
   Directly probing the `2.60σ` tension flagged by Lonappan, Keating & Arnold (`arXiv:2612.13768v1`):
   - Same-frequency inter-array nulls are clean: `pa5_f090 - pa6_f090 = -0.0122° ± 0.0965° (-0.13σ)`, `pa5_f150 - pa6_f150 = +0.1271° ± 0.0824° (+1.54σ)`.
   - Yet **`f150 - f090`** is consistently positive across every independent channel and $\ell$-cut:
     - `EB+BE` (Table 1 cuts, $n=795$, full `6840×6840` SACC cov): **`+0.1377° ± 0.0634° (+2.17σ, p=0.0299)`** (`f090 = +0.1151° ± 0.0484°`, `f150 = +0.2528° ± 0.0422°`).
     - Joint `EB+BE+TB+BT` ($n=1590$): **`+0.1355° ± 0.0622° (+2.18σ, p=0.0294)`**.
     - Independent `TB+BT` only ($n=795$): **`+0.3205° ± 0.2304° (+1.39σ)`** (exact same positive sign!).
     - **$\beta$-Blind Pure-Antisymmetric 4-Pair `90 × 150` Channel** ($A_\ell^{ij} = (E_i B_j - B_i E_j)/2$, where isotropic $\beta$ cancels algebraically): **`+0.1603° ± 0.0805° (+1.99σ, p=0.0466, Δχ²=3.96)`**, with **all 4 `90 × 150` cross-pairs positive** and BOTH dichroic optics tubes (`PA5` and `PA6`) showing `~+0.21°` larger rotation at 150 GHz than at 90 GHz inside the *same* tube!
     - **Uniform $\ell_{\min}=600.5$ Cut ($n=975$):** jumps to **`+0.1625° ± 0.0479° (+3.39σ, p=6.9×10⁻⁴)`** (explaining why analyses using uniform low-$\ell$ cuts see stronger `90 vs 150` tension than Table 1's asymmetric `f090` $\ell_{\min}=1000.5$ cut!). Even at matched uniform $\ell_{\min}=1000.5$, `f150 - f090 = +0.1466° ± 0.0701° (+2.09σ)`.
   - Crucially, in ACT DR6 alone under Murphy priors, **`f090` is only `+1.34σ` (`+1.10σ` at $\rho_{\rm cross}=0.7$)**, whereas **`f150` carries `+3.06σ` (`+2.49σ` at $\rho_{\rm cross}=0.7$)**!

3. **Real Planck PR4 HiLLiPoP Forensics: Live `1.58×–2.56×` Godambe EIV Inflation, Real `2.53σ` 217 GHz Dust $EB$, and `100A` $I\to P$ Leakage Jackknife:**
   - **Live Theorem 2.2 Validation on Real Data (with Applicability Boundary):** On prior-free HiLLiPoP (`100–217 GHz`, no 353 GHz), Naive Fisher severely under-covers true uncertainty compared to our exact Godambe EIV sandwich by **`1.58×` (`H1`)**, **`2.31×` (`H2`)**, and **`2.56×` (`H3`: `1.20° -> 3.07°`)**! With the official correlated HFI prior (`0.31°`/split, $\rho_{\rm HFI}=0.31$), EIV inflation is **`1.065×–1.070×`**. *(Boundary noted from Seat N1-4 Attack 3A: the analytic Gaussian-Wick $\mathbf{V}_{\rm EIV}$ can still under-cover strongly non-Gaussian filamentary dust and lose positive-definiteness in low-SNR `H3`, so simulation-based covariances remain mandatory in strongly non-Gaussian regimes.)*
   - **Real 217 GHz Dust $EB$ Detection:** Adding single-SED dust $EB$ (`H1 -> H2`) improves fit by $\Delta\chi^2 = 6.382$ (1 dof, $p=0.0115$, `2.53σ`, $d_{S,11} = +0.0279 \pm 0.0111$, implied $\hat{\psi}_{217} \approx +1.77^\circ$), lifting $\hat{\beta}$ from `+0.117° ± 0.210°` (`H1`) to **`+0.223° ± 0.216°` (`H2`)**; 2-component decorrelated dust (`H3`) adds only $\Delta\chi^2 = 1.60$ (3 dof, $p=0.659$).
   - **`100A` $I\to P$ Leakage Jackknife:** Confirming Seat N1-1's catch, `100A` exhibits `gamma_TB - gamma_EB = +0.375°` (`+0.373°` vs `-0.001°`), while the other 5 splits agree within `0.01°–0.09°` (note: true per-pair FITS `ERR` on `TB` is `±0.212°`, so `TB - EB = +0.375°` is a `~1.7σ–2.2σ` hint consistent with Seat N1-4's `-3.36σ` `100A×100B` odd-vs-even split, NOT an `18σ` detection). Dropping `100A` shifts HiLLiPoP `H2` $\hat{\beta}$ upward by **`+0.131°`** to **`+0.355° ± 0.218°`**!

4. **Real Reionization-vs-Recombination Gauge-Invariant Tomography (`LoLLiPoP`, `N_sim = 400` Exact Rank `399`):**
   - Real Planck PR4 LoLLiPoP low-$\ell$ (`[2, 30]`, exact Hartlap + Dodelson–Schneider debiasing for `rank = 399 => N_sim = 400`) gives $\hat{\gamma}_{\rm reio} = -2.456^\circ \pm 1.984^\circ$ (`-1.24σ`), independently corroborated in sign and significance by Planck PR3 low-$\ell$ `EB` (`-7.73° ± 6.15°, -1.26σ`) and consistent with WMAP DR5 binned `TB` (`-0.27° ± 1.29°, -0.21σ`).
   - The dust- and calibration-gauge-invariant Planck contrast (Theorem 4.1) is $\widehat{\Delta\beta}_{\rm tomo} = \hat{\gamma}_{\rm rec}^{\rm HFI} - \hat{\gamma}_{\rm reio}^{\rm LoLLiPoP} = +2.743^\circ \pm 1.985^\circ$ (`+1.38σ`, $p=0.167$). With current `±1.98°` reionization noise, DESI-like thawing DE ($\Delta\beta=0$, $\chi^2=1.91$) and ultralight axion steps ($\Delta\beta\approx 0.28^\circ$, $\chi^2=1.54$, $\Delta\chi^2=0.37$) are statistically indistinguishable.

---

## Input Real-Data Provenance & Pre-Audit Checks

| Dataset | Local File Path (Relative to `nobel-N1-cosmic-birefringence/data/`) | SHA-256 | Native Units & Schema Verified |
| :--- | :--- | :--- | :--- |
| **ACT DR6.02 SACC** | `act_dr6/sacc/v1.0/dr6_data.fits` | `eca996ddb1fc57750299bf5757a40f5d178c1a8b3446d3341a99ca5ba7378e8b` | $D_\ell$ [$\mu\text{K}_{\rm CMB}^2$], `6840` bandpowers, `6840×6840` cov (pre-cal SACC strictly matched to SACC cov; `cl_0b` reverse `(i_s2,j_s0)=B_i T_j` handled cleanly) |
| **Planck PR4 HiLLiPoP v4.2** | `planck_pr4/hillipop_v4.2/dl_PR4_v4.2_*.fits` (36 ordered pairs) | verified in `data/manifest.json` | $D_\ell$ [$K_{\rm CMB}^2 \times 10^{12} \to \mu\text{K}_{\rm CMB}^2$]; Row 3/4/5 of `m1×m2` = `T_{m1}E_{m2}, T_{m1}B_{m2}, E_{m1}B_{m2}`; strictly 30 cross-pairs in likelihood, 6 autos for empirical noise only |
| **Planck PR4 Eskilt HFI** | `planck_pr4/eskilt2023_HFI_f_sky_092_EB_o.npy` | `ae5a6ca11abbdb335876667d3da676dc8496c7663caa2e215f6c5a9d7b429dea` | $C_\ell$ [$\mu\text{K}_{\rm CMB}^2$] (NOT $D_\ell$), 72 bins $\ell\in[51,1490]$, $f_{\rm sky}=0.9164$ |
| **Planck PR4 LoLLiPoP** | `planck_pr4/planck_2020/lollipop/clcov_lolEB_NPIPE.fits` | `59c527b840a852243423bf903ef2227a6076b2a217460f0f96796f05b0970155` | $C_\ell$ [$\mu\text{K}_{\rm CMB}^2$] (NOT $D_\ell$), mode-major `[0:299]=EE, [299:598]=BB, [598:897]=EB`, exact numerical rank `399` $\implies N_{\rm sim}=400$ |
| **Planck PR3 Low-$\ell$ EB** | `planck_pr3/COM_PowerSpect_CMB-low-ell-EB-full_R3.01.txt` | verified in `data/manifest.json` | $D_\ell$ [$\mu\text{K}_{\rm CMB}^2$], $\ell\in[2,29]$ matched to Planck PR3 $D_\ell$ theory |
| **WMAP DR5 Binned TB** | `wmap_dr5/wmap_binned_tb_spectrum_9yr_v5.txt` | verified in `data/manifest.json` | $(\ell+1)C_\ell/(2\pi) = D_\ell/\ell$ [$\mu\text{K}_{\rm CMB}^2$] (NOT $D_\ell$), $\ell\in[24,800]$ |

### Three Mandatory Pre-Audit Checks
- **(a) Leading terms, boundaries & smooth weights:** Exact finite-angle rotation matrices used in every fit (no small-angle $\sin 4\gamma \approx 4\gamma$ approximation); ACT SACC bandpowers convolved with the exact released `120` bandpower window functions (`bp_win` $\ell \in [2, 8500]$); HiLLiPoP binned with exact $(2\ell+1)$ mode weighting over 48 uniform $\Delta\ell=30$ bins (`[50, 1490)`); LoLLiPoP exact visibility weights $(w_{\rm rec}(\ell), w_{\rm reio}(\ell))$ applied cleanly with zero out-of-range leakage.
- **(b) Coefficient/normalization consistency & common-sample validity:** Every single dataset's unit trap from Seat N1-1's audit (`LoLLiPoP` $C_\ell$, `Eskilt` $C_\ell$, `HiLLiPoP` $K^2\to\mu\text{K}^2$, `WMAP TB` $D_\ell/\ell$, `ACT SACC` $p_{\rm eff}$ pre-calibration scale & reverse `cl_0b` tracer ordering) is explicitly verified. ACT SACC pre-calibration scale $p_{\rm eff}$ extracted from `cl_ee` (`pa5_f090: 1.0086`, `pa5_f150: 1.0062`, `pa6_f090: 0.9987`, `pa6_f150: 0.9994`, `pa4_f220: 1.0283`) changes $\hat{\gamma}$ by only `0.0013°` and `f150-f090` by `0.0007°`.
- **(c) Error margins, numerical convergence & conservation laws:** All ACT SACC sub-covariances strictly positive definite (`min_eig = 0.0218`); all nested-model chains enforce strict monotonicity $\chi^2_{\rm child} \le \chi^2_{\rm parent} + 10^{-6}\max(1,|\chi^2_{\rm parent}|)$ via hard `assert`; exact Godambe EIV sandwich verified both on ACT (`1.0016×`) and Planck (`1.065×–1.070×` with priors, `1.58×–2.56×` prior-free, `1.51×` on LoLLiPoP `[2,30]`); exact Hartlap + Dodelson–Schneider debiasing applied to LoLLiPoP (`rank = 399 => N_sim = 400`).

---

## Deliverable 1: Real ACT DR6.02 (`6840 × 6840` Full SACC Covariance) Internal Tension & $S/A$ Decomposition

### 1.1 Exact Finite-Angle Multi-Array & Multi-Frequency Fits (Full SACC Covariance)

For each ordered pair $(i,j)$ of the 5 ACT DR6 arrays (`pa4_f220`, `pa5_f090`, `pa5_f150`, `pa6_f090`, `pa6_f150`), using exact finite-angle rotation with effective polarization efficiency $p_{{\rm eff},i}$ extracted from `cl_ee`:
$$D_\ell^{E_i B_j,\rm model} = \frac{p_{{\rm eff},i} p_{{\rm eff},j}}{2}\Big[\sin 2(\gamma_i+\gamma_j)\,(D_\ell^{EE}-D_\ell^{BB}) + \sin 2(\gamma_j-\gamma_i)\,(D_\ell^{EE}+D_\ell^{BB})\Big],$$
$$D_\ell^{T_i B_j,\rm model} = p_{{\rm eff},j} \sin(2\gamma_j)\,D_\ell^{TE}, \qquad D_\ell^{B_i T_j,\rm model} = p_{{\rm eff},i} \sin(2\gamma_i)\,D_\ell^{TE}.$$

Using the official ACT DR6 Table 1 $\ell_{\min}$ cuts (`pa6_f150: 600.5`, `pa5_f150: 800.5`, `pa5_f090/pa6_f090/pa4_f220: 1000.5`) and $\ell_{\max}=4000.5$:

| Model / Parameter | `EB + BE` Full SACC ($n=795$) | `TB + BT` Full SACC ($n=795$) | Joint `EB+BE+TB+BT` ($n=1590$) |
| :--- | :---: | :---: | :---: |
| **Null ($\gamma \equiv 0$) $\chi^2 / \text{dof}$** | `865.36 / 795` | `829.16 / 795` | `1686.63 / 1590` |
| **`1-const` $\hat{\gamma}$ [deg] (stat-only $z$)** | **`+0.1953 ± 0.0320`** (`+6.10σ`) | **`+0.2560 ± 0.1125`** (`+2.27σ`) | **`+0.2009 ± 0.0314`** (`+6.41σ`) |
| `1-const` $\chi^2 / \text{dof}$ ($\Delta\chi^2$ vs null) | `828.13 / 794` (`37.23`) | `823.98 / 794` (`5.18`) | `1645.56 / 1589` (`41.07`) |
| **`3-freq`: `f090` (`pa5+pa6`) [deg]** | **`+0.1151 ± 0.0484`** | `+0.0567 ± 0.1812` | **`+0.1211 ± 0.0477`** |
| **`3-freq`: `f150` (`pa5+pa6`) [deg]** | **`+0.2528 ± 0.0422`** | `+0.3772 ± 0.1442` | **`+0.2566 ± 0.0411`** |
| **`3-freq`: `f220` (`pa4`) [deg]** | `+0.3222 ± 0.2621` | `+0.4100 ± 0.8928` | `+0.3422 ± 0.2581` |
| `3-freq` $\Delta\chi^2$ vs `1-const` (2 dof, $p$) | `4.99` ($p=0.0826$) | — | `5.09` ($p=0.0786$) |
| **`5-arr`: `pa4_f220` [deg]** | `+0.3218 ± 0.2621` | `+0.4136 ± 0.8929` | `+0.3422 ± 0.2582` |
| **`5-arr`: `pa5_f090` [deg]** | `+0.1101 ± 0.0634` | `+0.1270 ± 0.2405` | `+0.1078 ± 0.0624` |
| **`5-arr`: `pa5_f150` [deg]** | **`+0.3142 ± 0.0580`** | `+0.4115 ± 0.2017` | **`+0.3149 ± 0.0572`** |
| **`5-arr`: `pa6_f090` [deg]** | `+0.1223 ± 0.0736` | `-0.0337 ± 0.2735` | `+0.1398 ± 0.0727` |
| **`5-arr`: `pa6_f150` [deg]** | `+0.1871 ± 0.0599` | `+0.3415 ± 0.2052` | `+0.1969 ± 0.0578` |
| `5-arr` $\Delta\chi^2$ vs `1-const` (4 dof, $p$) | `7.39` ($p=0.1168$) | — | `7.36` ($p=0.1181$) |
| `5-arr` $\Delta\chi^2$ vs `3-freq` (2 dof, $p$) | `2.40` ($p=0.3013$) | — | `2.27` ($p=0.321$) |

### 1.2 Decomposition of the ACT DR6 `90 vs 150 GHz` Tension

| Diagnostic Contrast | Value [deg] | $z$-score | Two-sided $p$ | Physical Interpretation |
| :--- | :---: | :---: | :---: | :--- |
| **Same-freq null:** `pa5_f090 - pa6_f090` (`EB+BE`) | `-0.0122 ± 0.0965` | `-0.13σ` | `0.8991` | **PASS:** 90 GHz tubes agree to `0.012°` |
| **Same-freq null:** `pa5_f150 - pa6_f150` (`EB+BE`) | `+0.1271 ± 0.0824` | `+1.54σ` | `0.1228` | Mild within-150 scatter (`pa5_f150` highest at `+0.314°`) |
| **Cross-freq (`EB+BE`, Table 1, $\ell_{\max}=4000$):** `f150 - f090` | **`+0.1377 ± 0.0634`** | **`+2.17σ`** | **`0.0299`** | Significant chromatic/band offset (identical at $\ell_{\max}=7525$: `+2.17σ`) |
| **Cross-freq (`EB+BE`, raw uncal $p_{\rm eff}=1$):** `f150 - f090` | `+0.1385 ± 0.0639` | `+2.17σ` | `0.0303` | Proves SACC $p_{\rm eff}$ pre-cal is NOT the cause |
| **Cross-freq (Joint `EB+BE+TB+BT`):** `f150 - f090` | **`+0.1355 ± 0.0622`** | **`+2.18σ`** | **`0.0294`** | Stable when adding all 795 `TB+BT` bandpowers |
| **Cross-freq (`TB+BT` ONLY):** `f150 - f090` | **`+0.3205 ± 0.2304`** | **`+1.39σ`** | `0.1642` | **Independent confirmation with exact same positive sign!** |
| **Cross-freq (Uniform $\ell_{\min}=600.5$, $n=975$):** `f150 - f090` | **`+0.1625 ± 0.0479`** | **`+3.39σ`** | **`0.00069`** | **Strongest tension when `f090` includes `[600, 1000]`!** |
| **Cross-freq (Uniform $\ell_{\min}=1000.5$, $n=775$):** `f150 - f090` | **`+0.1466 ± 0.0701`** | **`+2.09σ`** | **`0.0365`** | Persists on strictly matched $\ell$-range `[1000.5, 4000.5]` |
| **$\beta$-Blind 4-Pair Antisymmetric `90 × 150` ($A_\ell^{ij}$, $n=124$)** | **`+0.1603 ± 0.0805`** | **`+1.99σ`** | **`0.0466`** | **Algebraically cancels isotropic $\beta$; $\Delta\chi^2=3.96$!** |
| Cross-freq `f150 - f220` / `f090 - f220` (`EB+BE`) | `-0.069 ± 0.265` / `-0.207 ± 0.265` | `-0.26σ` / `-0.78σ` | `0.79 / 0.44` | `pa4_f220` too noisy (`±0.26°`) to distinguish `f090` vs `f150` |

### 1.3 Exact Antisymmetric Channel $A_\ell^{ij} = (E_i B_j - B_i E_j)/2$ Across All 10 ACT Cross-Pairs (`[1000.5, 4000.5]`)

Because isotropic cosmic birefringence $\beta$ drops out of $A_\ell^{ij} = \tfrac{1}{2}\sin 2(\gamma_j-\gamma_i)(D_\ell^{EE}+D_\ell^{BB})$ identically, this channel directly measures $(\alpha_j-\alpha_i) + (\beta_j-\beta_i) + \text{dust twist}$:

| Cross-Pair $(i \times j)$ | Type | $\widehat{\Delta\gamma}_{j-i}$ [deg] | $z$-score | $\hat{\gamma}_{\rm sym} = (\gamma_i+\gamma_j)/2$ [deg] |
| :--- | :--- | :---: | :---: | :---: |
| `pa5_f090 × pa6_f090` | Same-freq `90 × 90` null | `+0.084 ± 0.132` | `+0.64σ` | `+0.122 ± 0.067` |
| `pa5_f150 × pa6_f150` | Same-freq `150 × 150` null | `-0.041 ± 0.118` | `-0.35σ` | `+0.355 ± 0.061` |
| **`pa5_f090 × pa5_f150`** | **Within-tube `PA5` (`90 → 150`)** | **`+0.221 ± 0.123`** | **`+1.80σ`** | `+0.295 ± 0.063` |
| **`pa6_f090 × pa6_f150`** | **Within-tube `PA6` (`90 → 150`)** | **`+0.204 ± 0.158`** | **`+1.30σ`** | `+0.149 ± 0.081` |
| **`pa5_f150 × pa6_f090`** | **Cross-tube (`150 → 90`)** | **`-0.206 ± 0.140`** | **`-1.48σ`** (`150>90`) | `+0.257 ± 0.072` |
| **`pa5_f090 × pa6_f150`** | **Cross-tube (`90 → 150`)** | **`+0.060 ± 0.139`** | **`+0.43σ`** | `+0.120 ± 0.071` |
| `pa4_f220 × {pa5/pa6}` (4 pairs) | Cross with `220` | `-0.172, -0.349, -0.082, +0.140` (`±0.44–0.53°`) | `-0.74σ .. +0.26σ` | `+0.184 .. +0.310` |

**Critical Insight:** Both dichroic optics tubes (`PA5` and `PA6`) independently show `~+0.21°` larger rotation at `150 GHz` than at `90 GHz` **within the same optics tube**! This directly challenges the assumption that `f090` and `f150` share a frequency-independent mechanical roll angle with $\rho_{\rm tube}=0.90$, and points either to chromatic polarization-angle rotation inside the silicon-lens/orthomode-transducer optics or a frequency-dependent high-$\ell$ foreground/beam-leakage systematic.

### 1.4 ACT DR6 Multipole Tomography, Wilson-Loop Closure Phases (`N1-3`), and Self-Referenced Godambe EIV

- **Multipole Tomography (`EB+BE`, full SACC cov):**
  - Low `[600, 1200]` ($n=145$): $\hat{\gamma}_{\rm const} = +0.2418^\circ \pm 0.0415^\circ$; `f090 = +0.146° ± 0.068°`, `f150 = +0.292° ± 0.052°`, `f150 - f090 = +0.146° ± 0.084° (+1.73σ)`.
  - Mid `[1200, 2000]` ($n=400$): $\hat{\gamma}_{\rm const} = +0.1249^\circ \pm 0.0506^\circ$; `f090 = +0.075° ± 0.069°`, `f150 = +0.182° ± 0.074°`, `f150 - f090 = +0.107° ± 0.100° (+1.06σ)`.
  - High `[2000, 3500]` ($n=225$): $\hat{\gamma}_{\rm const} = +0.1912^\circ \pm 0.3232^\circ$; `f150 - f090 = -0.328° ± 0.642° (-0.51σ)`.
  - Note mild `low - mid` constant-angle shift: $+0.1169^\circ \pm 0.0654^\circ$ ($+1.79\sigma$).
- **Seat N1-3 $U(1)$ Wilson-Loop Closure Phases (`[1000, 2500]`, 26 bins):**
  - `pa5_090 → pa5_150 → pa4_220`: $\Phi_{\rm agg} = -1.70^\circ$ (bin IQR `12.3°`); `pa6_090 → pa6_150 → pa4_220`: $+0.61^\circ$ (IQR `21.1°`); `pa5_090 → pa6_090 → pa5_150`: $-0.65^\circ$ (IQR `4.4°`). Consistent with Abelian closure (no detectable 3-frequency non-Abelian dust twist on ACT's clean high-$\ell$ sky).
- **Exact Self-Referenced Orthogonal Annihilator & Theorem 2.2 Godambe EIV (`[1000.5, 3500.5]`, 55×55 per-bin SACC `[EE,BB,EB,BE]` cov, $\chi^2/\text{dof}=765.3/745$):**
  - `1-const`: Naive Fisher `0.03670°` vs Godambe EIV `0.03676°` (**`1.0016×`**); `f150 - f090`: `+0.1541° ± 0.0723° (Naive)` vs `±0.0724° (Godambe, 1.0013×)`. Because ACT's `EE` spectrum is high-SNR on `[1000, 3500]`, EIV bias is negligible (`< 0.2%`) on ACT.

---

## Deliverable 2: Real Planck PR4 HiLLiPoP v4.2 (30 Cross-Pairs) + Eskilt 2023 HFI Forensics

### 2.1 Mode-Coupling Calibration, Same-Frequency Half-Mission Nulls & Cross-Frequency $A_\ell^{ij}$

From the 36 ordered HiLLiPoP v4.2 FITS spectra of `{100A, 100B, 143A, 143B, 217A, 217B}`, we use strictly the 30 noise-free cross-pairs ($m_1 \neq m_2$) in the likelihood and the 6 auto-pairs ($m_1 = m_2$) only to extract real empirical noise $N_\ell = D_\ell^{\rm auto} - D_\ell^{\rm cross}$ for the exact 6-map cross-Wishart covariance over 48 uniform $\Delta\ell=30$ bins (`[50, 1490)`). Direct empirical $\chi^2/\text{dof}$ on `[500, 1490]` yields mode-coupling variance scale $c_{\rm mc} = 1.200$ (`100Ax100B: 1.65`, `143Ax143B: 1.20`, `217Ax217B: 1.03`), bringing full 6-map $\chi^2/\text{dof}$ cleanly to `1.090` (vs `1.308` raw Wishart).

- **Same-Frequency Half-Mission Antisymmetric Nulls ($A_\ell^{ij}$, 48 bins):**
  - `100A × 100B`: $\Delta\gamma = -0.288^\circ \pm 0.220^\circ$ (`-1.31σ`, $\hat{\gamma}_{\rm sym} = +0.012^\circ \pm 0.111^\circ$).
  - `143A × 143B`: $\Delta\gamma = -0.040^\circ \pm 0.149^\circ$ (`-0.27σ`, $\hat{\gamma}_{\rm sym} = +0.540^\circ \pm 0.075^\circ$).
  - `217A × 217B`: $\Delta\gamma = -0.548^\circ \pm 0.255^\circ$ (**`-2.15σ`**, $\hat{\gamma}_{\rm sym} = +0.283^\circ \pm 0.129^\circ$ — mild split pull at 217 GHz!).
- **Cross-Frequency Antisymmetric Detection of Real Planck HFI Relative Calibration Offsets:**
  - `100B × 143A`: **`+0.567° ± 0.179° (+3.18σ)`**; `100B × 143B`: **`+0.545° ± 0.171° (+3.19σ)`**; `100A × 143B`: **`+0.439° ± 0.189° (+2.33σ)`**; `100A × 143A`: `+0.360° ± 0.197° (+1.83σ)`. Directly measures Planck's real inter-band offset $\alpha_{143} - \alpha_{100} \approx +0.48^\circ$ without assuming any $\beta$!
  - `143A × 217A`: `-0.469° ± 0.201° (-2.33σ)`, reflecting $\alpha_{217} - \alpha_{143} \approx -0.11^\circ$ plus 217 GHz dust $EB$.
- **Seat N1-3 Wilson-Loop Closure Phase $\Phi_{100,143,217}$:**
  - Dust-rich `[50, 350]` (10 bins): $\Phi_{\rm agg} = +0.077^\circ$ (bin median `-0.43°`, std `2.38°`); full `[50, 1490]`: $\Phi_{\rm agg} = -0.85^\circ$ (std `24.7°`). Consistent with zero non-Abelian 3D twist across 100–217 GHz.

### 2.2 Exact Finite-Angle Nested Hierarchy (`H0`–`H5`) & Live Theorem 2.2 Godambe EIV Proof

All strict nested monotonicity assertions (`H0 >= H1 >= H2 >= H3`, `H1 >= H4`, `H1 >= H5 >= H5_D1`, `H2 >= H5_D1`) passed to `tol = 1e-6`. Official Planck HFI calibration prior (Rosset et al. 2010; Eskilt 2026 §II): $\sigma_{\alpha,\rm split} = 0.31^\circ$ with inter-split focal-plane correlation $\rho_{\rm HFI} = 0.31$.

| Model | $\chi^2 / \text{dof}$ (Official HFI Prior) | $\hat{\beta}$ [deg] (Official Prior) | $\sigma_{\rm Naive} \to \sigma_{\rm Godambe}$ [deg] (Ratio) | $\hat{\beta}$ [deg] (**Prior-Free**) | $\sigma_{\rm Naive} \to \sigma_{\rm Godambe}$ (**Prior-Free**, Ratio) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **`H0`** ($\beta \equiv 0$) | `1568.07 / 1434` | `0` | — | `0` (`χ²=1563.19`) | — |
| **`H1`** (isotropic $\beta$, no dust) | `1567.72 / 1433` | `+0.1170` | `0.1972 → 0.2101` (**`1.065×`**) | `-1.4814` (`χ²=1558.08`) | `0.6307 → 0.9947` (**`1.577×`**) |
| **`H2`** (+ 1-SED 217 GHz dust $EB$) | **`1561.34 / 1432`** | **`+0.2235`** | `0.2017 → 0.2157` (**`1.070×`**) | `-0.8135` (`χ²=1557.62`) | `1.0623 → 2.4512` (**`2.308×`**) |
| **`H3`** (+ 2-comp decorr. dust) | `1559.74 / 1429` | `+0.2144` | `0.2021 → 0.2163` (**`1.070×`**) | `-2.0265` (`χ²=1553.88`) | `1.2015 → 3.0743` (**`2.559×`**) |
| **`H4`** (chromatic $\beta(\nu) \propto \nu^p$) | `1566.85 / 1432` | $\beta_{143}=+0.126^\circ, p=+1.80\pm 3.63$ | `1.041×` (on $p$) | $\beta_{143}=-1.55^\circ, p=-0.36\pm 0.87$ | `1.199×` (on $p$) |
| **`H5_D1`** ($\ell<350$ vs $\ge 350$ + dust) | `1560.92 / 1431` | $\Delta\beta_{\rm hi-lo} = -0.063^\circ \pm 0.097^\circ$ | `-0.65σ` (flat!) | $\Delta\beta_{\rm hi-lo} = -0.054^\circ \pm 0.104^\circ$ | `-0.52σ` (flat!) |

**Three Major Findings from Table 2.2:**
1. **Live Real-Data Validation of Blind Wave 1 Theorem 2.2 (Godambe EIV) & Applicability Boundary:** Without 353 GHz or priors, HiLLiPoP (`100–217 GHz`) sits near the dust–calibration degeneracy valley (Theorem 3.1/3.2). Naive Fisher reports a spurious `-2.35σ` pull on `H1` (`-1.48° ± 0.63°`) and under-covers true uncertainty by **`1.58×` (`H1`)**, **`2.31×` (`H2`)**, and **`2.56×` (`H3`: `1.20° -> 3.07°`)**! Applying our exact Godambe sandwich immediately restores statistical calibration (`z_H1 = -1.49σ`, `z_H2 = -0.33σ`, `z_H3 = -0.66σ`). **Applicability Boundary (`Seat N1-4 Attack 3A`):** our analytic Gaussian-Wick $\mathbf{V}_{\rm EIV}$ captures Gaussian errors-in-variables noise exactly, but can still under-cover strongly non-Gaussian filamentary dust and lose positive-definiteness in low-SNR `H3`, so simulation-based covariances are required in strongly non-Gaussian dust regimes.
2. **Real `2.53σ` Detection of Single-SED 217 GHz Galactic Dust $EB$ (`H1 → H2`):** With official HFI priors, adding 1-SED dust $EB$ drops $\chi^2$ by **`6.382`** (1 dof, $p=0.0115$), measuring $d_{S,11} = +0.0279 \pm 0.0111$ (implied filament misalignment $\hat{\psi}_{217} \approx +1.77^\circ$ assuming $B/E$ ratio `0.55`), and shifting $\hat{\beta}$ upward by `+0.106°` from `+0.117°` to **`+0.2235° ± 0.2157°`**. Adding 2-component decorrelated dust (`H3`, +3 dof) improves $\chi^2$ by only `1.60` ($p=0.659$).
3. **Independent `TB` vs `EB` Audit & `100A` $I\to P$ Leakage Jackknife (Corroborating Seat N1-1):**
   Across all 5 off-diagonal partners for each map $m_2$, `TB` (`T_{m1} B_{m2}`) and `EB` (`E_{m1} B_{m2}`) agree within `0.008°–0.091°` for `100B, 143A, 143B, 217A, 217B`, **except `100A`**:
   - **`100A`:** $\bar{\gamma}_{TB} = +0.373^\circ$ (`inter-partner scatter ±0.020°`) vs $\bar{\gamma}_{EB} = -0.001^\circ$ (`inter-partner scatter ±0.100°`) $\implies$ **`TB - EB = +0.375°`**. **Critical Uncertainty Clarification:** the `±0.020°` spread is strictly the *inter-partner scatter* across the 5 heavily correlated `T_other × B_100A` pairs sharing the identical noisy $B_{100A}$ map ($\rho > 0.95$), NOT the statistical error bar! The true per-pair FITS `ERR` uncertainty on `TB` is `±0.212°`, so `TB - EB = +0.375°` is a **`~1.7σ–2.2σ` hint** (consistent with Seat N1-4's `-3.36σ` `100A×100B` odd-vs-even split, NOT an `18σ` detection).
   - **Drop-`100A` 5-Map Jackknife (`10` cross-pairs, 5×5 correlated HFI prior):**
     - `H1_no100A`: $\hat{\beta} = \mathbf{+0.2614^\circ \pm 0.2129^\circ}$ (`+0.144°` upward shift vs 6-map `H1`!).
     - `H2_no100A`: $\hat{\beta} = \mathbf{+0.3545^\circ \pm 0.2180^\circ}$ (`+0.131°` upward shift vs 6-map `H2`; $\Delta\chi^2_{H_1\to H_2}=4.87$!).
   - Thus, the downward pull in 6-map HiLLiPoP (`+0.117° → +0.224°`) relative to published full-HFI Planck (`~+0.30°`) is directly tied to the anomalous `100A` split!

### 2.3 Real Eskilt 2023 HFI Stacked $C_\ell^{EB}$ (`f_sky = 0.9164`, 72 Bins): Tomography & Acoustic Peak-vs-Trough Test

*(Important provenance caveat: `eskilt2023_HFI_f_sky_092_EB_o.npy` is the total stacked observed rotation $\gamma_{\rm tot} = \alpha_{\rm HFI,eff} + \beta + \text{dust}_{EB}$, NOT $\alpha$-marginalized.)*
- **Full `[51, 1490]` (72 bins):** $\hat{\gamma}_{\rm tot} = +0.2875^\circ \pm 0.0324^\circ$ ($+8.88\sigma$ stat-only, $\chi^2 = 65.84/71$).
- **Multipole Tomography:** `[51, 350]`: $+0.229^\circ \pm 0.072^\circ$; `[351, 850]`: $+0.309^\circ \pm 0.040^\circ$; `[851, 1490]`: $+0.269^\circ \pm 0.091^\circ$ — flat across 1.5 decades in $\ell$.
- **Acoustic Peak vs Trough Split (`[150, 1350]`, 30 peak bins vs 30 trough bins):**
  - Peaks: $+0.3020^\circ \pm 0.0374^\circ$ ($+8.07\sigma$); Troughs: $+0.2699^\circ \pm 0.0683^\circ$ ($+3.95\sigma$).
  - **`Peak - Trough = +0.0322° ± 0.0779° (+0.41σ)`** — confirms the signal tracks the acoustic $C_\ell^{EE}-C_\ell^{BB}$ oscillations rather than a smooth non-acoustic dust power law!

---

## Deliverable 3: Real Reionization-vs-Recombination Gauge-Invariant Tomography (`Planck PR4 LoLLiPoP`)

Eigenvalue inspection of the full `897 × 897` LoLLiPoP NPIPE covariance matrix (`clcov_lolEB_NPIPE.fits`) reveals **exact numerical rank `399`** (498 null eigenvalues), proving it was estimated from $N_{\rm sim} = 400$ NPIPE simulations. We apply exact Hartlap precision debiasing $h = (N_{\rm sim}-p-2)/(N_{\rm sim}-1)$ and Dodelson–Schneider parameter-variance inflation $f_{\rm DS} = (N_{\rm sim}-2)/(N_{\rm sim}-p-1)$, giving total $\sigma$-inflation multiplier $\sqrt{f_{\rm DS}/h}$. **Critical Covariance-Rank Hygiene (independently confirmed by Seat N1-5):** because $N_{\rm sim}=400$, primary reionization inference MUST stay strictly within the official low-$\ell$ block $\ell \in [2, 30]$ ($p=29$, strictly PD, modest `1.078×` Hartlap+DS inflation); inverting high-$p$ blocks (already `1.431×` on `[31, 150]` with unmodeled mid-$\ell$ dust, and catastrophic on the full $299\times 299$ `EB` block) produces severe finite-simulation precision artifacts.

| Real Dataset & $\ell$-Range | $p$ | $\sqrt{f_{\rm DS}/h}$ | $\hat{\gamma}$ [deg] | $\sigma_{\rm raw} \to \sigma_{\rm HDS}$ [deg] | $z$-score | $\chi^2 / \text{dof}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **LoLLiPoP `EB` `reio [2, 15]`** | 14 | `1.036×` | `-2.976` | `2.025 → 2.098` | `-1.42σ` | `10.86 / 13` |
| **LoLLiPoP `EB` `reio [2, 20]`** | 19 | `1.050×` | `-3.213` | `1.966 → 2.064` | `-1.56σ` | `21.95 / 18` |
| **LoLLiPoP `EB` `reio [2, 30]`** | 29 | `1.078×` | **`-2.456`** | `1.840 → 1.984` | **`-1.24σ`** | `29.68 / 28` |
| LoLLiPoP `EB` `mid [31, 100]` | 70 | `1.213×` | `+0.966` | `0.655 → 0.794` | `+1.22σ` | `64.12 / 69` |
| LoLLiPoP `EB` `mid [31, 150]` | 120 | `1.431×` | `+1.514` | `0.369 → 0.529` | `+2.86σ` | `121.91 / 119` |
| **LoLLiPoP Self-Ref `[EE,BB,EB]` `[2, 30]`** | 87 | `1.281×` | `-0.147` | `2.479 → 3.752` (**`1.513×` Godambe EIV!**) | `-0.04σ` | `26.43 / 28` |
| **Planck PR3 Low-$\ell$ `EB` `[2, 29]` ($D_\ell$)** | 28 | — | **`-7.732`** | `6.151` | **`-1.26σ`** | `24.07 / 27` |
| **WMAP DR5 Binned `TB` `[24, 800]` ($D_\ell/\ell$)** | 29 | — | **`-0.268`** | `1.293` | **`-0.21σ`** | `35.82 / 28` |

### Gauge-Invariant Tomographic Contrast $\widehat{\Delta\beta}_{\rm tomo} = \hat{\beta}_{\rm rec} - \hat{\beta}_{\rm reio}$ (Theorem 4.1)

- **Planck-Internal (`Eskilt HFI rec` $-$ `LoLLiPoP reio [2, 30]` — shared HFI $\alpha$ cancels identically!):**
  $$\widehat{\Delta\beta}_{\rm tomo}^{\rm Planck} = (+0.288^\circ) - (-2.456^\circ) = \mathbf{+2.743^\circ \pm 1.985^\circ} \quad (\mathbf{+1.38\sigma}, \; p = 0.1669).$$
- **LoLLiPoP-Internal 2-Epoch Visibility-Weighted Fit (`[2, 100]`):** $\hat{\gamma}_{\rm rec} = +1.180^\circ \pm 0.845^\circ$, $\hat{\gamma}_{\rm reio} = -2.890^\circ \pm 2.381^\circ$, $\widehat{\Delta\beta}_{\rm tomo}^{\rm internal} = +4.070^\circ \pm 2.547^\circ$ (`+1.60σ`).
- **Cross-Experiment (`ACT DR6 rec` $-$ `LoLLiPoP reio [2, 30]`):** $+2.651^\circ \pm 1.985^\circ\text{ (stat)} \to \pm 2.010^\circ\text{ (with cal priors)}$ (`+1.32σ`).
- **Dark-Sector Physics Discrimination Test:**
  - DESI-like thawing DE ($\mathcal{R}_{\rm tomo}=1 \implies \Delta\beta_{\rm tomo} = 0^\circ$): $\chi^2 = 1.911$.
  - Ultralight axion step ($m \sim 1000 H_0 \implies \Delta\beta_{\rm tomo} \approx +0.28^\circ$): $\chi^2 = 1.541$ ($\Delta\chi^2 = +0.370$).
  - Ultralight axion sign-flip ($m \sim 100 H_0 \implies \Delta\beta_{\rm tomo} \approx +0.34^\circ$): $\chi^2 = 1.467$ ($\Delta\chi^2 = +0.444$).
  - **Honest Verdict:** Current Planck low-$\ell$ reionization noise (`±1.98°`) is `~7×` larger than the `0.28°` dark-sector signal and **cannot discriminate** thawing DE from ultralight axions today. Resolving $\Delta\beta_{\rm tomo}$ at `>5σ` requires next-generation full-sky low-$\ell$ polarization (`LiteBIRD`, $\sigma_{\rm reio} \sim 0.05^\circ$).

---

## Deliverable 4: Honest Joint Significance & Seat N1-4 Kill #3 Survival Matrix

To avoid hiding any modeling assumption, we report **BOTH** the official ACT DR6 Murphy (2024, `arXiv:2403.00763` Table 5) optics priors (`PA4/PA5 = 0.09°`, `PA6 = 0.11°`, within-tube $\rho_{\rm tube}=0.90$, cross-tube $\rho_{\rm cross} \in \{0.0, 0.3, 0.5, 0.7, 0.9\}$) **AND** Seat N1-4's conservative uniform optics priors (`0.15°` PA5/PA6, `0.18°` PA4), combined with **Track A** (100% on-disk real HiLLiPoP `H2`: $+0.2235^\circ \pm 0.2157^\circ$ Godambe) and **Track B** (published full-HFI `100–353 GHz` Planck PR4 benchmark: $+0.30^\circ \pm 0.11^\circ$ raw / $+0.25^\circ \pm 0.11^\circ$ dust-mitigated, scaled by our measured Planck Godambe EIV factor `1.0655×`). All ACT fits include our measured `1.0016×` Godambe EIV factor.

### 4.1 Real ACT DR6 Standalone Calibration-Correlation Curve

| ACT Prior Model | $\rho=0.0$ | $\rho=0.3$ | $\rho=0.5$ | $\rho=0.7$ | $\rho=0.9$ | Internal $\chi^2/4\text{ dof}$ ($\rho=0.7$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Murphy (2024) Official** (`0.09°/0.11°`, $\rho_{\rm tube}=0.90$; diag-all = `+3.39σ`) | `+0.2039 ± 0.0727°` (**`+2.80σ`**) | `+0.2041 ± 0.0827°` (`+2.47σ`) | `+0.2051 ± 0.0885°` (`+2.32σ`) | **`+0.2079 ± 0.0936°` (`+2.22σ`)** | `+0.2165 ± 0.0972°` (`+2.23σ`) | `5.67 / 4` ($p=0.225$) |
| **Seat N1-4 Conservative** (`0.15°` PA5/6, `0.18°` PA4, uniform $\rho$) | `+0.1934 ± 0.0793°` (**`+2.44σ`**) | `+0.1906 ± 0.1078°` (`+1.77σ`) | `+0.1884 ± 0.1229°` (`+1.53σ`) | **`+0.1863 ± 0.1360°` (`+1.37σ`)** | `+0.1852 ± 0.1476°` (`+1.25σ`) | `2.74 / 4` ($p=0.603$) |

### 4.2 Full Kill #3 Joint Survival Matrix (`ACT DR6 + Planck PR4`)

| Scenario ($\rho_{\rm ACT}$, $k_{\rm NG}$, $k_{\rm Hart}$) | Track A: On-Disk `Murphy ACT + HiLLiPoP H2` | Track B1: `Murphy ACT + Pub Full-HFI (Raw)` | Track B2: `Murphy ACT + Pub Full-HFI (Mit)` | Track B3: `N1-4 0.15° ACT + Pub Full-HFI (Raw)` | Track B4: `N1-4 0.15° ACT + Pub Full-HFI (Mit)` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Ideal Baseline** (`0.0, 1.0, 1.0`) | `+0.206 ± 0.069°` (**`2.99σ`**, $p=2.8\text{e-}3$) | `+0.231 ± 0.062°` (**`3.73σ`**, $p=1.9\text{e-}4$) | `+0.217 ± 0.062°` (**`3.51σ`**, $p=4.5\text{e-}4$) | `+0.227 ± 0.066°` (**`3.45σ`**, $p=5.5\text{e-}4$) | `+0.211 ± 0.066°` (**`3.21σ`**, $p=1.3\text{e-}3$) |
| Moderate (`0.3, 1.25, 1.0`) | `+0.206 ± 0.079°` (`2.60σ`, $p=9.3\text{e-}3$) | `+0.227 ± 0.072°` (`3.16σ`, $p=1.6\text{e-}3$) | `+0.215 ± 0.072°` (`2.99σ`, $p=2.8\text{e-}3$) | `+0.229 ± 0.087°` (`2.64σ`, $p=8.4\text{e-}3$) | `+0.211 ± 0.087°` (`2.43σ`, $p=1.5\text{e-}2$) |
| Mid-Stress (`0.5, 1.25, 1.17`) | `+0.205 ± 0.087°` (`2.35σ`, $p=1.9\text{e-}2$) | `+0.225 ± 0.080°` (`2.80σ`, $p=5.1\text{e-}3$) | `+0.214 ± 0.080°` (`2.66σ`, $p=7.7\text{e-}3$) | `+0.227 ± 0.101°` (`2.26σ`, $p=2.4\text{e-}2$) | `+0.210 ± 0.101°` (`2.09σ`, $p=3.7\text{e-}2$) |
| **Kill #3 Point (`0.7, 1.5, 1.17`)** | **`+0.207 ± 0.093°` (`2.23σ`, $p=0.0258$)** | **`+0.223 ± 0.087°` (`2.56σ`, $p=0.0103$)** | **`+0.214 ± 0.087°` (`2.46σ`, $p=0.0138$)** | **`+0.222 ± 0.114°` (`1.95σ`, $p=0.0516$)** | **`+0.207 ± 0.114°` (`1.81σ`, $p=0.0701$)** |
| Worst Corner (`0.9, 1.5, 1.17`) | `+0.213 ± 0.097°` (`2.20σ`, $p=0.0276$) | `+0.229 ± 0.090°` (`2.55σ`, $p=0.0109$) | `+0.219 ± 0.090°` (`2.44σ`, $p=0.0147$) | `+0.226 ± 0.121°` (`1.88σ`, $p=0.0608$) | `+0.209 ± 0.121°` (`1.73σ`, $p=0.0832$) |

### 4.3 Track C: ACT Frequency-Split Sensitivity (`f090`-Only vs `f150`-Only, Murphy Priors)

| ACT Frequency Subset | Standalone ($\rho_{\rm cross}=0.0$) | Standalone ($\rho_{\rm cross}=0.7$) | + Pub Full-HFI Raw ($\rho_{\rm cross}=0.0$) | + Pub Full-HFI Raw ($\rho_{\rm cross}=0.7$) |
| :--- | :---: | :---: | :---: | :---: |
| **`ACT f090` only** | `+0.115 ± 0.086°` (**`+1.34σ`**) | `+0.115 ± 0.104°` (**`+1.10σ`**) | `+0.180 ± 0.069°` (`+2.59σ`) | `+0.197 ± 0.078°` (`+2.53σ`) |
| **`ACT f150` only** | `+0.253 ± 0.083°` (**`+3.06σ`**) | `+0.253 ± 0.102°` (**`+2.49σ`**) | `+0.268 ± 0.068°` (`+3.97σ`) | `+0.273 ± 0.077°` (`+3.56σ`) |

---

## Prediction $\to$ Evidence $\to$ Judgment Update $\to$ Next Action

- **Wave 1 Prediction:** (i) Naive Fisher under-covers multi-frequency birefringence errors via quadratic EIV score covariance $\mathbf{V}_{\rm EIV}$ (Theorem 2.2); (ii) ACT + Planck joint significance will drop substantially below `4.8σ` once correlated calibration priors, NG dust, Hartlap, and Godambe EIV are enforced; (iii) internal chromatic/instrumental tensions (`ACT 90 vs 150`) should be testable algebraically in our $\beta$-blind antisymmetric channel $A_\ell^{ij}$.
- **Wave 2 Real-Data Evidence:**
  1. Theorem 2.2 Godambe EIV inflation is **directly observed on real Planck data**: `1.58×–2.56×` on prior-free HiLLiPoP (`100–217 GHz`), `1.51×` on self-referenced LoLLiPoP `[2, 30]`, `1.07×` on prior-regularized HiLLiPoP, and `1.0016×` on high-SNR ACT DR6.
  2. Joint `ACT DR6 + Planck PR4` cosmic birefringence drops to **`2.46σ–2.56σ`** under official Murphy priors + Kill #3 (and **`1.81σ–1.95σ`** under Seat N1-4's conservative `0.15°` ACT priors) — **NOT a `>3σ` discovery**.
  3. Two concrete internal real-data systematics are exposed: (a) **ACT DR6 `f150 - f090 = +0.138° ± 0.063° (+2.17σ)`** Table 1 / **`+0.163° ± 0.048° (+3.39σ)`** uniform $\ell_{\min}=600$ / **`+0.160° ± 0.081° (+1.99σ)`** $\beta$-blind 4-pair antisymmetric $A_\ell^{ij}$ (with both `PA5` and `PA6` dichroic tubes showing `~+0.21°` higher angle at 150 GHz inside the same tube); (b) **Planck HiLLiPoP `100A` $I\to P$ anomaly (`TB - EB = +0.375°`)** whose removal shifts HiLLiPoP `H2` $\hat{\beta}$ upward by `+0.131°` (`+0.224° → +0.355°`).
  4. Real Planck LoLLiPoP low-$\ell$ tomography yields $\widehat{\Delta\beta}_{\rm tomo} = +2.74^\circ \pm 1.98^\circ$ (`+1.38σ`), unable to separate DESI thawing DE from ultralight axions ($\Delta\chi^2 = 0.37$).
- **Judgment Update:** The `4.8σ` cosmic birefringence claim is **premature as a discovery claim**: it survives only as a **`~1.8σ–2.6σ` suggestive hint** under realistic correlated systematics, and is currently **systematics-limited by two verified internal anomalies** (`ACT 90 vs 150 GHz` within-tube chromaticity and `Planck 100A` $I\to P$ leakage) plus missing public `353 GHz` PR4 full-cov cross-spectra.
- **Earliest Open Bottleneck & Next Action (Wave 3):**
  1. **Cross-experiment ACT DR6 × Planck PR4 `EB` cross-calibration (`Lonappan+2026` check) & `353 GHz` PR4 full-HFI self-calibration:** Directly test whether ACT's `f150 - f090` offset persists in cross-spectra against Planck `100/143/217 GHz` (pinpointing whether `ACT f090` or `ACT f150` is biased!).
  2. **Forward-model ACT DR6 `90 vs 150 GHz` within-tube chromatic optics / $T\to P$ beam leakage** on real SACC `TE/TB/EE/EB` data to test whether the `+0.14°–0.16°` step is instrumental vs chromatic foregrounds, and hand our locked Wave 2 JSON + hashes to **Seat N1-6** for blind 10-gate verification.
