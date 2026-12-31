# Seat N1-4 (Red Team Adversary) — Wave 2 Real-Data Stress-Test & Direct Attack on Seats N1-2 and N1-3
## Topic N1: Cosmic Birefringence ($4.8\sigma$ Macroscopic Parity Violation in Public CMB Sky Maps)

- **Seat:** `N1-4` (Red Team Adversary — Wave 2 unblinded against `N1-1`, `N1-2`, `N1-3`; `N1-6` remains strictly blind).
- **Wave 1 Preservation:** All Wave 1 artifacts (`seat-4/wave1_*`) preserved untouched.
- **Wave 2 Reproducible Artifacts:**
  - Script: [wave2_redteam_real_attack.py](file:///d:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-4/wave2_redteam_real_attack.py) (CPU-only, `OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2`, `scipy.special.sph_harm_y`, runtime `30.7s`, RAM `< 1 GB`)
  - Machine-readable JSON: [wave2_redteam_results.json](file:///d:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-4/wave2_redteam_results.json)
- **Strict Real-vs-Synthetic Separation:** Every result below explicitly tags whether it is measured directly on **REAL downloaded public data** (with exact disk SHA-256 checksums in Section 5) or from **SYNTHETIC / MONTE CARLO** adversarial counterexamples enforcing $\beta_{\rm true} \equiv 0.000^\circ$.

---

## Executive Adversarial Verdict (Zero Hype)

1. **FRONT 1 (Real Public Data $\beta_{\rm true} \equiv 0$ Null Fits — ACT DR6.02 `1590x1590` SACC + Planck PR4 HiLLiPoP + Eskilt 2023 HFI):**
   - **Real ACT DR6.02 itself exhibits an internal chromatic anomaly ($p = 0.0398$ intra-wafer!)**: On ALL `1590` real `EB+BE+TB+BT` bandpowers with exact `1590x1590` SACC covariance, `pa5_f150` (`+0.3185° ± 0.0578°`) and `pa5_f090` (`+0.1092° ± 0.0632°`) — sitting on the **exact same dichroic optics tube `PA5`** — disagree by **`+0.2092° ± 0.0848°` ($+2.47\sigma$)**, violating Murphy (2024)'s within-tube correlation prior ($\rho = 0.90 \implies \sigma_{\Delta\alpha} = 0.040^\circ$); freeing intra-wafer angles over 3 physical tubes `[PA4, PA5, PA6]` gives **$\Delta\chi^2 = 6.45$ for $2$ dof ($p = 0.0398$)**. A 3-frequency chromatic model (`f090 = +0.122°`, `f150 = +0.258°`, `f220 = +0.354°`) beats 1-parameter achromatic $\beta$ by **$\Delta\chi^2 = 5.08$ ($2$ dof, $\Delta\text{AIC} = -1.08$)**, independently confirmed in calibrated `binning_50` ASCII spectra (`90x90 = +0.090° ± 0.056°` vs `150x150 = +0.266° ± 0.062°`).
   - **Real ACT DR6.02 + Murphy (2024) optics priors:** Under Murphy baseline ($\rho_{\rm tube}=0.90, \rho_{\rm inter}=0$), real ACT gives $\beta = +0.2119^\circ \pm 0.0727^\circ$ ($\Delta\chi^2 = 8.51, Z = 2.92\sigma$, matching `Diego-Palazuelos & Komatsu 2025` `$0.215^\circ \pm 0.074^\circ$`). Adding shared-telescope inter-tube correlation $\rho_{\rm inter} = 0.50\text{–}0.85$ with the **same** `0.09°/0.11°` widths immediately flips **BIC in favor of $\beta_{\rm true} \equiv 0$** ($\Delta\chi^2 = 5.09\text{–}5.74$, $Z = 2.26\sigma\text{–}2.40\sigma$, $\Delta\text{BIC} = +1.63\text{ to }+2.28$).
   - **Real Planck PR4 HiLLiPoP (`30` cross-pairs $\times$ `28` bins):** Under official `Eskilt 2026` / `Rosset 2010` 6-split ground-cal priors ($\sigma = 0.31^\circ, \rho = 0.31$), $\beta_{\rm true} \equiv 0$ fits real HiLLiPoP with **$\Delta\chi^2 = 1.72$ ($Z = 1.31\sigma, p = 0.19$)** (and `0.67` / `0.82σ` at $\sigma = 0.50^\circ$).
   - **Minimum Physically Admissible Systematic Explaining 100% of Real Public Data (ACT DR6.02 `1590` pts + Eskilt HFI `72` bins) with $\beta_{\rm true} \equiv 0$:** A common-mode ACT optical roll of **`+0.20°`** (within $\sigma_{\rm ACT} = 0.15^\circ, \rho_{\rm inter}=0.70$) plus a Planck HFI effective roll / skewed-dust bias of **`+0.29°`** (literally $1.0\sigma$ of Planck XLIX's `0.28°` ground calibration / Eskilt's `0.31°` split prior) reduces the **joint** real-data preference for $\beta \neq 0$ to **$\Delta\chi^2 = 3.11$ ($Z = 1.76\sigma, p = 0.078$)** — and to **$\Delta\chi^2 = 1.89$ ($Z = 1.38\sigma, p = 0.169$)** at $\sigma_{\rm ACT} = 0.20^\circ, \rho_{\rm inter} = 0.85, \sigma_{\rm HFI} = 0.31^\circ$!
2. **FRONT 2 (Direct Attack on `N1-3` Wild-Brain):**
   - **Theorem 1 (Wilson-Loop $\Phi_{ijk}$):** Broken by **3 exact $\Phi_{ijk} \equiv 0.000000000000^\circ$ blind spots** (`CE-W2-1` rank-1 skewed filament, `CE-W2-2` uncorrelated 2-cloud dust, `CE-W2-3` 3-cloud canceling-triangle WITH nonzero 3D magnetic twists!), AND on our $+4.26\sigma$ helical-twist mimic `CE-1B`, Planck HFI finite noise limits `N1-3`'s stacked $\Phi_{143,217,353}$ sensitivity to **`0.295 sigma`** ($14\times$ too noisy to detect a $4.3\sigma$ mimic!).
   - **Theorem 2A (Acoustic-Harmonic Filter):** Acoustic-oscillating beam leakage passes **straight through** $\mathcal{D}$ ($0.5\%$–$1.0\%$ monopole $T\to P$ injects **$-0.156^\circ\text{ to }-0.448^\circ$**; $0.5\%$–$1.0\%$ spin-2 cross-polar $E\to B$ injects **$+0.143^\circ\text{ to }+0.287^\circ$**). Directly supported on **REAL Planck PR4 HiLLiPoP `100A`**: `TB = +0.373°` (inter-partner scatter `±0.020°` across 5 correlated cross-spectra sharing the same $B_{100A}$ map, $\rho > 0.95$; true per-pair FITS `ERR = ±0.212°`) vs `EB = -0.001°` (inter-partner scatter `±0.100°`), giving a `~1.7σ–2.2σ` `TB - EB = +0.375°` $I\to P$ leakage hint that reinforces the verified **`-3.40 sigma`** odd-vs-even acoustic peak parity split (`-0.433° ± 0.163°` vs `+0.757° ± 0.310°`) on `100A x 100B`; on real ACT DR6, projecting out smooth polynomials inside $\ell \in [800, 2200]$ inflates $\sigma(\gamma)$ by **`3.4×`**.
   - **Theorems 3B-BO & 3C (Chiral-Nulling Rayleigh Quotient):** Suffer **exact 1-to-1 catastrophic failure** whenever the low-frequency synchrotron anchor violates $B_{KK} \equiv 0$: $\psi_{\rm sync} = -0.30^\circ$ gives fake **`+0.2999°`**, and a realistic high-latitude Galactic Faraday rotation measure of just **$\mathrm{RM} = 30\,\mathrm{rad/m^2}$** at 23–30 GHz gives fake **`-0.2848°`**, BOTH with **$\min \mathcal{R} = 0.00000000$** (zero warning flag!). Blind Theorem 3C jumps to the false dust valley in **`65.3%`** of noisy `CE-2E` realizations (mean `+0.244° ± 0.204°`), and `Thm3B-BO` explodes to **`std = 3.11°`** on noisy 25-component 3D-twisted dust (`CE-W2-5`).
3. **FRONT 3 (Direct Attack on `N1-2` Blue Lead):**
   - **Theorem 2.2 (Godambe EIV Sandwich):** In low-SNR `H3` regimes, $\mathbf{F}_{\rm deb} = \mathbf{F}_{\rm obs} - \mathbf{B}_{\rm EIV}$ loses positive-definiteness in **`8.5%`–`32.8%`** of realizations; under non-Gaussian filamentary dust (breaking Gaussian Wick's theorem in $\mathbf{V}_{\rm EIV}$), Godambe's false $>3\sigma$ rate explodes to **`7.5%`–`13.2%`** ($28\times\text{–}49\times$ Gaussian!).
   - **Theorem 4.1 (Tomographic Contrast $\Delta\beta_{\rm tomo}$):** On **REAL Planck PR4 LoLLiPoP** (verified in **$C_\ell$** units, `897x897` exact cov), $\hat{\beta}_{\rm reio}(\ell\in[2,15]) = \mathbf{-2.95^\circ \pm 1.98^\circ}$ and $\hat{\beta}_{\rm reio}(\ell\in[2,30]) = \mathbf{-2.44^\circ \pm 1.81^\circ}$ (zero discriminating power at $0.28^\circ$, plus an unexplained $+1.43^\circ \pm 0.51^\circ$ [$+2.79\sigma$] anomaly at $\ell\in[101,150]$). Using `scipy.special.sph_harm_y` on **REAL PySM2 353 GHz** inside the actual `mask_PR4_Lollipop_ns512.fits`, we measure a **`15.2×` North-over-South Galactic cap $D_\ell^{EB}$ asymmetry** (`+0.0579` vs `+0.0038` $\mu{\rm K}_{\rm RJ}^2$ at downgraded `NSIDE=32`, and even stronger **`25.2×`** at native `NSIDE=512` per N1-5 independent verification; $\psi_{\rm North}=+12.14^\circ$ vs $\psi_{\rm South}=+1.60^\circ$) and a real spatial-$(\beta_d, T_d)$ frequency drift of **`+0.624°`** (`+4.803° -> +5.427°`; native `NSIDE=512`: `+0.621°`) between 353 and 143 GHz. A $2\%\text{–}5\%$ unsubtracted Local Bubble $5^\circ$ parity shell (`Bracco et al. 2512.11656v2`) at $\ell \le 20$ injects **`+0.113°`–`+0.449°`** directly into $\hat{\beta}_{\rm reio}$ — breaking Theorem 4.1's rigid-shift gauge invariance!

---

## Front 1 — Real-Data $\beta_{\rm true} \equiv 0$ Null Fits to Actual Public CMB Bandpowers

### 1.1 Real ACT DR6.02 (`v1.0/dr6_data.fits`, Exact `1590x1590` Covariance + `binning_50` Cross-Check)

Using `ACTDR6SaccReader` with official Table-1 $\ell_{\min}$ cuts (`pa4_f220>=1000.5, pa5_f090>=1000.5, pa5_f150>=800.5, pa6_f090>=1000.5, pa6_f150>=600.5`, $\ell \le 4000$) and exact bandpower window convolution of `act_dr6/best_fits/dr6_lcdm_best_fits/cmb.dat` (**100% REAL PUBLIC DATA**):

| Model on REAL ACT DR6.02 (`1590` EB+BE+TB+BT pts) | $k$ | Fitted Angles (deg) | $\chi^2$ | $\Delta\chi^2$ vs Null | AIC | BIC | $p_{\rm GoF}$ |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| Strict Null ($\beta\equiv 0, \alpha_i\equiv 0$) | 0 | $0$ | `1686.63` | `0.00` | `1686.63` | `1686.63` | `0.0446` |
| **1-Param Achromatic ($\beta$ or common roll)** | 1 | $+0.2023 \pm 0.0316$ | `1645.61` | `41.02` | `1647.61` | `1652.98` | `0.1576` |
| **3-Wafer `[PA4, PA5, PA6]`** | 3 | $+0.362\pm 0.267,\; +0.223\pm 0.043,\; +0.175\pm 0.046$ | `1644.62` | `42.01` | `1650.62` | `1666.73` | `0.1533` |
| **3-Freq Chromatic `[f090, f150, f220]`** | 3 | **`+0.1219±0.0481, +0.2580±0.0414, +0.3541±0.2665`** | **`1640.53`** | **`46.10`** | **`1646.53`** | `1662.65` | `0.1707` |
| **5-Array Free `[PA4_220, PA5_90, PA5_150, PA6_90, PA6_150]`** | 5 | `+0.354±0.267, +0.109±0.063, +0.319±0.058, +0.140±0.073, +0.197±0.058` | **`1638.17`** | **`48.46`** | `1648.17` | `1675.03` | `0.1721` |

**Exact Chromatic & Intra-Wafer Internal Consistency Tests on REAL ACT DR6.02:**
- **`PA5_f150 - PA5_f090` (SAME physical optics tube PA5!):** **`+0.2092° ± 0.0848°` ($Z = +2.47\sigma$)** on `1590` EB+BE+TB+BT (`+0.2064° ± 0.0861°`, $Z = +2.40\sigma$ on `795` EB+BE).
- **`Mean(f150) - Mean(f090)`:** **`+0.1333° ± 0.0631°` ($Z = +2.11\sigma$)** on `1590` pts (`+0.1358° ± 0.0643°`, $Z = +2.11\sigma$ on `795` pts).
- **3-Freq Chromatic vs 1-Param Achromatic:** $\Delta\chi^2 = \mathbf{5.08}$ for $2$ dof ($p = 0.0789$, **$\Delta\text{AIC} = -1.08$ favoring chromatic $\alpha(\nu)$!**).
- **Intra-Wafer 5-Array vs 3-Wafer `[PA4, PA5, PA6]`:** **$\Delta\chi^2 = 6.45$ for $2$ dof ($p = 0.0398$)** (`6.18`, $p = 0.0454$ on EB+BE alone) — directly flagging an unmodeled intra-wafer chromatic systematic inside ACT DR6!
- **Calibrated `binning_50` ASCII Cross-Check ($\ell \in [1000, 4000]$, best-fit `cal` & `pol_eff` applied):**
  - `90x90_EB`: $+0.0904^\circ \pm 0.0560^\circ$ ($+1.61\sigma$) | `90x150_EB`: $+0.2062^\circ \pm 0.0418^\circ$ ($+4.93\sigma$) | `150x150_EB`: $+0.2656^\circ \pm 0.0623^\circ$ ($+4.27\sigma$) — confirming the **`+0.175°` 150-vs-90 GHz split** is NOT a SACC pre-calibration artifact!

### 1.2 Model N1 ($\beta_{\rm true} \equiv 0$ + Correlated ACT Optics Priors) on REAL ACT DR6.02 (`1590` pts)

Using exact Murphy (2024 `arXiv:2403.00763`) 5-band optics priors (`pa4: 0.09°, pa5: 0.09°, pa6: 0.11°`, within-tube $\rho_{\rm tube}=0.90$) and varying inter-tube common-mode correlation $\rho_{\rm inter}$ and prior width:

| ACT DR6.02 Optics Prior Scenario (REAL `1590` pts) | $\hat{\beta}_{\rm free}$ (deg) | $\chi^2(\beta\equiv 0)$ | $\chi^2(\beta\text{ free})$ | $\Delta\chi^2$ | $Z_{\rm equiv}$ | $p(\beta\equiv 0)$ | $\Delta\text{AIC}$ (free$-$null) | $\Delta\text{BIC}$ (free$-$null) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Murphy 2024 Indep ($\rho_{\rm tube}=0, \rho_{\rm inter}=0$) | $+0.2036 \pm 0.0577$ | `1652.14` | `1639.69` | `12.45` | `3.53σ` | `0.0004` | `-10.45` | `-5.07` |
| **Murphy 2024 Baseline ($\rho_{\rm tube}=0.90, \rho_{\rm inter}=0$)** | **`+0.2119 ± 0.0727`** | `1653.47` | `1644.96` | **`8.51`** | **`2.92σ`** | `0.0035` | `-6.51` | `-1.14` |
| Murphy 2024 + Inter-Tube $\rho_{\rm inter} = 0.50$ | $+0.2119 \pm 0.0884$ | `1650.70` | `1644.96` | `5.74` | `2.40σ` | `0.0166` | `-3.74` | **`+1.63` (BIC $\to \beta=0$)** |
| Murphy 2024 + Inter-Tube $\rho_{\rm inter} = 0.70$ | $+0.2137 \pm 0.0935$ | `1650.19` | `1644.96` | `5.23` | `2.29σ` | `0.0222` | `-3.23` | **`+2.15` (BIC $\to \beta=0$)** |
| Murphy 2024 + Inter-Tube $\rho_{\rm inter} = 0.85$ | $+0.2177 \pm 0.0965$ | `1650.06` | `1644.96` | `5.09` | `2.26σ` | `0.0240` | `-3.10` | **`+2.28` (BIC $\to \beta=0$)** |
| **Expanded $\sigma=0.15^\circ, \rho_{\rm tube}=0.90, \rho_{\rm inter}=0.70$** | $+0.2038 \pm 0.1393$ | `1644.13` | `1641.99` | **`2.14`** | **`1.46σ`** | **`0.1436`** | `-0.14` | **`+5.23`** |
| **Expanded $\sigma=0.20^\circ, \rho_{\rm tube}=0.90, \rho_{\rm inter}=0.85$** | $+0.2013 \pm 0.1921$ | `1641.92` | `1640.82` | **`1.10`** | **`1.05σ`** | **`0.2947`** | **`+0.90`** | **`+6.27`** |

### 1.3 Real Planck PR4 HiLLiPoP v4.2 (`30` Off-Diagonal Cross-Pairs $\times$ `28` Bins) & Eskilt 2023 HFI (`72` Bins)

- **REAL Planck PR4 HiLLiPoP (`840` binned `EB` points, $\ell\in[100,1500]$, full $30\times 30$ cross-pair cov/bin):**
  - 3-frequency angles: **`100 GHz: -0.008° ± 0.068°`**, **`143 GHz: +0.451° ± 0.052°`**, **`217 GHz: +0.353° ± 0.075°`** ($\chi^2 = 1011.29$, beating 1-param achromatic $\chi^2 = 1040.91$ by **$\Delta\chi^2 = 29.62$**!).
  - Under **OFFICIAL Eskilt (2026) / Rosset (2010) 6-split prior ($\sigma = 0.31^\circ, \rho = 0.31$)** with $\beta_{\rm true} \equiv 0$: **$\Delta\chi^2 = 1.72$ ($Z = 1.31\sigma$, $\hat{\beta}_{\rm free} = +0.270^\circ \pm 0.206^\circ$)**; at $\sigma = 0.50^\circ$: **$\Delta\chi^2 = 0.67$ ($Z = 0.82\sigma$)**.
  - **Empirical Real-Sky $I\to P$ Leakage Hint (per-detset off-diagonal `TB` vs `EB`, $\ell\in[100,1200]$):**
    - **`100A`: `EB = -0.001°` (inter-partner scatter `±0.100°`) vs `TB = +0.373°` (inter-partner scatter `±0.020°` across 5 correlated cross-spectra sharing the same $B_{100A}$ map, $\rho > 0.95$; true per-pair FITS `ERR = ±0.212°`)** — yielding a **`TB - EB = +0.375°`** (`~1.7σ–2.2σ` hint, NOT an `18σ` detection) that reinforces our independently significant `-3.40σ` (`-3.36σ` per N1-5) `100A x 100B` odd-vs-even acoustic peak parity split! (`100B`: `TB-EB=+0.079°`, `143A`: `+0.011°`, `143B`: `+0.043°`, `217A`: `+0.091°`, `217B`: `+0.008°`).
- **REAL Eskilt 2023 HFI Stacked `EB` (`72` bins, $\ell\in[51,1490], f_{\rm sky}=0.9164$):**
  - Strict null $\chi^2 = 144.69$; pure unrotated power-law dust $A_{\rm pl}(\ell/80)^{-2.42}$ **fails** ($\chi^2 = 142.43$ — proving the stacked HFI signal follows CMB acoustic peaks!); achromatic CMB rotation $\alpha_{\rm HFI,eff} + \beta$ gives **`+0.2875° ± 0.0324°` (stat only)** with $\chi^2 = 65.83 / 71\ {\rm dof}$. Under **Model N3 (`CE-2E` skewed-filament dust absorbed into $\hat{\alpha}_{\rm HFI}$ + $\beta_{\rm true} \equiv 0$)**, the data $\chi^2$ is **identically `65.83`**!

### 1.4 Joint Real-Data Verdict: Minimum Physically Admissible Systematic Explaining 100% of Real Public Data with $\beta_{\rm true} \equiv 0$

Combining **REAL ACT DR6.02 (`1590` EB+BE+TB+BT pts)** + **REAL Eskilt 2023 HFI (`72` EB bins)**:

| Joint Real-Data Systematic Budget (ACT `1590` pts + Eskilt HFI `72` bins) | $\hat{\beta}_{\rm free}$ (deg) | $\Delta\chi^2(\beta\text{ free vs }\beta\equiv 0)$ | $Z_{\rm equiv}$ | $p(\beta\equiv 0)$ | Required Null $\alpha_{\rm HFI}$ (deg) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Murphy 2024 Baseline ($\rho_{\rm tube}=0.90, \rho_{\rm inter}=0$) + HFI $0.11^\circ$ | $+0.2336 \pm 0.0614$ | `14.48` | `3.81σ` | `0.00014` | $+0.264^\circ$ |
| Murphy 2024 + Inter-Tube $\rho_{\rm inter}=0.50$ + HFI $0.11^\circ$ | $+0.2401 \pm 0.0700$ | `11.75` | `3.43σ` | `0.00061` | $+0.264^\circ$ |
| Murphy 2024 + $\rho_{\rm inter}=0.70$ + Mild HFI Dust Sys $0.20^\circ$ | $+0.2267 \pm 0.0849$ | **`7.13`** | **`2.67σ`** | `0.00759` | $+0.280^\circ$ |
| **ACT $0.15^\circ$ ($\rho_{\rm inter}=0.70$) + Planck XLIX Ground Cal $0.28^\circ$** | $+0.2202 \pm 0.1249$ | **`3.11`** | **`1.76σ`** | **`0.0777`** | **`+0.284^\circ$** |
| **ACT $0.20^\circ$ ($\rho_{\rm inter}=0.85$) + Eskilt 2026 HFI Prior $0.31^\circ$** | $+0.2251 \pm 0.1636$ | **`1.89`** | **`1.38σ`** | **`0.1689`** | **`+0.284^\circ$** |
| ACT $0.20^\circ$ ($\rho_{\rm inter}=0.90$) + SkewDust+NG HFI $0.40^\circ$ | $+0.2165 \pm 0.1753$ | **`1.52`** | **`1.24σ`** | **`0.2169`** | $+0.286^\circ$ |

**Brutal Answer:** Explaining **100% of the real public ACT DR6.02 + Planck PR4 data at $\beta_{\rm true} \equiv 0$** with $p > 0.07$ ($<1.8\sigma$) requires **ONLY** a **`+0.20°`** common-mode ACT optical roll (with $\sigma_{\rm ACT}=0.15^\circ, \rho_{\rm inter}=0.70$, noting ACT's own `PA5` wafer already shows an unexplained `+0.209°` internal chromatic shift!) plus a **`+0.28°`** Planck HFI effective roll / skewed-filament bias (literally $1.0\sigma$ of Planck's published ground calibration uncertainty!).

---

## Front 2 — Direct Mathematical & Numerical Attack on Seat N1-3 (Wild-Brain)

### 2.1 Attack 2A — Wilson-Loop Closure Phase $\Phi_{ijk}(\ell)$ (Theorem 1): Exact Blind Spots & Finite-Noise Killer

1. **Three Exact $\Phi_{ijk} \equiv 0$ Blind Spots (Verified to Machine Precision $<10^{-15}$):**
   - **`CE-W2-1` (Rank-1 Skewed Filament `CE-2E`, $\beta_{\rm true} \equiv 0$):** Induces $+0.270^\circ (+4.72\sigma)$ fake Joint $\hat{\beta}_{\rm MK}$, yet $\max_\ell |\Phi_{143,217,353}(\ell)| = \mathbf{0.00 \times 10^0\;\text{deg}}$ identically.
   - **`CE-W2-2` (Uncorrelated 2-Cloud Decorrelated Dust `CE-1C`, $\beta_{\rm true} \equiv 0$):** $1-\mathcal{R}_{217,353}^{BB} = 0.95\%$, fake Planck $\hat{\beta}_{\rm MK} = +0.265^\circ$, yet $\max_\ell |\Phi_{143,217,353}(\ell)| = \mathbf{0.00 \times 10^0\;\text{deg}}$ identically (because $\mathcal{X}_{12} \equiv 0$).
   - **`CE-W2-3` (3-Cloud Canceling-Triangle Twisted Dust — NON-ZERO 3D Magnetic Twists!):** Even with genuine 3D LOS magnetic twists ($\mathcal{X}_{12} \neq 0, \mathcal{X}_{13} = -0.3712\,\mathcal{X}_{12}$, $\max|\mathrm{Im}\,H|/|\mathrm{Re}\,H| = 0.0044$), exact cancellation of signed complex triangle areas forces **$\Phi_{143,217,353} = 0.00 \times 10^0\;\text{deg}$ identically** (leaving only residual $\Phi_{100,217,353} = +0.029^\circ$ on another triple)!
2. **Finite-Noise Sensitivity Killer on `CE-1B` ($+4.26\sigma$ Helical-Twist Mimic, 500 Complex Wishart Trials, Planck HFI Noise):**
   - Even when `CE-1B` induces a **`+4.26 sigma`** fake Planck detection ($\hat{\beta}_{\rm fake} = +0.447^\circ$, $1-\mathcal{R}_{217,353}^{BB}=0.081\%$), its true Wilson-loop phase is only $\max|\Phi_{143,217,353}| = \mathbf{0.0117^\circ}$, whereas Planck HFI finite noise produces a median per-bin scatter of $\sigma(\Phi) = \mathbf{0.200^\circ}$!
   - **Total stacked SNR of `N1-3`'s Theorem 1 over $\ell \in [51, 500]$: ONLY `0.295 sigma`!** Theorem 1 is **$14\times$ too noisy** on Planck HFI to detect a $>4\sigma$ 3D twisted-dust mimic!
3. **Real-Data Wilson-Loop Measurements:**
   - **REAL ACT DR6.02** (`pa5_f090, pa5_f150, pa4_f220`, $\ell\in[1000, 2500]$, 27 bins): band-averaged $\Phi = \mathbf{-1.698^\circ}$ (median $|\Phi_{\rm bin}| = 14.3^\circ$, completely noise-dominated by `pa4_f220`).
   - **REAL Planck PR4 HiLLiPoP** (`100A, 143A, 217A`, $\ell\in[50, 600]$): band-averaged $\Phi = \mathbf{-0.754^\circ}$ (11 $\Delta\ell=50$ bins ranging $-21^\circ$ to $+34^\circ$, noise-dominated).

### 2.2 Attack 2B — Acoustic-Harmonic Leakage Attack on `N1-3` Theorem 2A Filter

Implementing `N1-3`'s exact smooth-power-law-annihilating filter $\mathcal{D}$ ($\mathcal{D}[\ell^q]=\mathcal{D}[\ell^{-2.42}\ln\ell]=\mathcal{D}[\ell^{-2.42}\ln^2\ell]=0$, $\mathcal{D}[\Delta^{\rm CMB}]=1$) on REAL Planck 2018 CMB theory ($\ell\in[200, 1350]$) verifies smooth-dust annihilation to `$2.1 \times 10^{-16}$` ($\sigma_\gamma = 0.097^\circ$ at 143 GHz). **However, because instrumental $T\to P$ and cross-polar $E\to B$ beam leakages multiply the oscillating $C_\ell^{TE}, C_\ell^{TT}, C_\ell^{EE}$ acoustic peaks, they pass STRAIGHT THROUGH $\mathcal{D}$:**

| Injected Leakage Amplitude ($\beta_{\rm true}\equiv 0$) | Monopole $T\to B$ only ($\hat\gamma^{\rm ac}$) | Monopole $T\to E + T\to B$ ($\hat\gamma^{\rm ac}$) | Dipole Pointing $T\to B$ ($\hat\gamma^{\rm ac}$) | Quadrupole Ellip $T\to E,B$ ($\hat\gamma^{\rm ac}$) | Spin-2 Cross-Polar Flat ($\hat\gamma^{\rm ac}$) | Spin-2 Cross-Polar Quad ($\hat\gamma^{\rm ac}$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.1%` | $-0.018^\circ$ | $-0.020^\circ$ | $-0.005^\circ$ | $-0.003^\circ$ | $+0.029^\circ$ | $+0.010^\circ$ |
| `0.3%` | $-0.053^\circ$ | $-0.077^\circ$ | $-0.014^\circ$ | $-0.010^\circ$ | $+0.086^\circ$ | $+0.028^\circ$ |
| **`0.5%`** | **$-0.088^\circ$** | **`-0.156°`** | $-0.024^\circ$ | $-0.019^\circ$ | **`+0.143°`** | $+0.047^\circ$ |
| **`1.0%`** | **`-0.176°`** | **`-0.448°`** | $-0.048^\circ$ | $-0.053^\circ$ | **`+0.287°`** | **`+0.095°`** |

*(Sign reverses for opposite-sign leakage!)*

**Direct Evaluation of `N1-3`'s Own Theorem 2A on REAL Public Data:**
- **REAL Planck PR4 HiLLiPoP `100A x 100B`:** $\hat{\gamma}^{\rm ac}_{\rm Thm2A} = \mathbf{+0.908^\circ \pm 0.487^\circ}$ ($+1.87\sigma$, vs unfiltered `-0.159°`), AND odd vs even acoustic peaks split at **`-3.40 sigma`** (`odd: -0.433° ± 0.163°` vs `even: +0.757° ± 0.310°`) — directly reflecting the real `100A` $I\to P$ leakage (`TB - EB = +0.375°`) caught in Section 1.3!
- **REAL Planck PR4 HiLLiPoP `143A x 143B`:** $\hat{\gamma}^{\rm ac}_{\rm Thm2A} = +0.748^\circ \pm 0.300^\circ$ ($+2.49\sigma$, `odd: +0.520°±0.117°`, `even: +0.448°±0.171°`, $Z_{\rm o-e}=+0.35$).
- **REAL Planck PR4 HiLLiPoP `217A x 217B`:** $\hat{\gamma}^{\rm ac}_{\rm Thm2A} = -0.250^\circ \pm 0.547^\circ$ ($-0.46\sigma$).
- **REAL ACT DR6.02 ($\ell\in[800, 2200]$):** Projecting out smooth polynomials inside `[800, 2200]` inflates uncertainty by **`3.43×`** (`pa5_f150 x pa6_f150`: $+0.195^\circ \pm 0.304^\circ$ vs unfiltered $+0.326^\circ \pm 0.089^\circ$; `pa5_f090 x pa6_f090`: $+0.344^\circ \pm 0.266^\circ$ vs unfiltered $+0.201^\circ \pm 0.078^\circ$).

### 2.3 Attack 2C — Stress Test of `N1-3` Theorems 3B-BO & 3C (Chiral-Nulling Rayleigh Quotient)

On 7 bands (`23, 30, 70, 100, 143, 217, 353` GHz, $\beta_{\rm true} \equiv 0.000^\circ$):
- **`CE-W2-6` (Chiral Synchrotron Anchor Break, $\psi_{\rm sync} = -0.30^\circ$, e.g. Loop I / North Polar Spur):** BOTH `Thm3B-BO` and `Thm3C` suffer **EXACT 1-to-1 catastrophic bias: $\hat{\beta} = +0.2999^\circ$** with **$\min\mathcal{R} = 0.00000000$** (ZERO internal diagnostic alarm!).
- **`CE-W2-6b` (Realistic High-Latitude Galactic Faraday Rotation, $\mathrm{RM} = 30\,\mathrm{rad/m^2}$):** Typical Milky Way $|\mathrm{RM}| \sim 10\text{–}40\,\mathrm{rad/m^2}$ rotates 23–30 GHz synchrotron by $0.17^\circ\text{–}0.29^\circ$, causing BOTH `Thm3B-BO` and `Thm3C` to output **$\hat{\beta} = -0.2848^\circ$** with **$\min\mathcal{R} = 0.00000000$**!
- **`CE-W2-5` (Continuous 25-Component 3D-Twisted Dust, $\beta_d \in [1.25, 1.85], T_d \in [14, 24]\,{\rm K}, \sigma_\psi = 2.5^\circ$):** Noiseless recovery works ($-0.0003^\circ$ / $-0.0002^\circ$), **but** under 2% CMB-nulled noise (`100` MC trials), `Thm3B-BO` suffers severe ill-conditioning blowup to **`-0.079° ± 3.113°`** (`Thm3C`: `-0.090° ± 0.259°`).
- **`CE-W2-7` (Noisy Valley-Jumping of Blind `Thm3C` on `CE-2E`, `150` MC trials):** With $\beta_{\rm true} \equiv 0$ and a weakly $\ell$-drifting dust valley at $+0.35^\circ$, blind $\arg\min_{\mathbf{q}}\mathcal{R}(\mathbf{q})$ jumps to the **false dust valley in `65.3%` of realizations**, producing a heavily biased ensemble mean **`+0.244° ± 0.204°`**!

---

## Front 3 — Direct Mathematical & Numerical Attack on Seat N1-2 (Blue Lead)

### 3.1 Attack 3A — Breaking `N1-2` Theorem 2.2 (Godambe EIV Sandwich Covariance)

Testing `N1-2`'s exact $\operatorname{Cov}_{\rm Godambe} = \mathbf{F}_{\rm deb}^{-1}(\mathbf{F}_{\rm deb} + \mathbf{V}_{\rm EIV})\mathbf{F}_{\rm deb}^{-1}$ with $\mathbf{F}_{\rm deb} = \mathbf{F}_{\rm obs} - \mathbf{B}_{\rm EIV}$ (`600` MC trials per regime, `30` bins, $\alpha_{\rm true} = \beta_{\rm true} = 0$):

| Godambe EIV Stress-Test Regime | $F_{\rm true} / B_{\rm EIV}$ | **Non-PD $\mathbf{F}_{\rm deb} \le 0$ Rate** | Godambe Pull MAD $\sigma$ | Naive Pull MAD $\sigma$ | **Godambe False $>3\sigma$ Rate** (Gaussian = `0.27%`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Gaussian High-SNR Control (`SNR/bin=1.5`) | `7.11` | `0.0%` | `1.002` | `1.031` | `0.00%` |
| **Gaussian Low-SNR `H3` Regime (`SNR/bin=0.22`)** | `0.38` | **`8.5%`** | `0.945` | `0.625` | `0.18%` |
| **Gaussian Very-Low-SNR `H3` (`SNR/bin=0.12`)** | `0.12` | **`32.8%`** | `0.975` | `0.359` | `0.00%` |
| **Non-Gaussian Mild Log-Normal Dust (Wick Failure)** | `7.11` | `0.0%` | `1.046` | `1.084` | **`7.50%` ($28\times$ Gaussian!)** |
| **Non-Gaussian Filamentary Dust (Wick Failure)** | `7.11` | `0.0%` | `1.182` | `1.224` | **`13.17%` ($49\times$ Gaussian!)** |

- **Two Proven Breakdowns of Theorem 2.2:**
  1. **Non-PD Debiased Fisher Collapse:** In low-SNR `H3` 2-component dust regimes (where $F_{\rm true} \lesssim B_{\rm EIV}$), subtracting $\mathbf{B}_{\rm EIV}$ from noisy $\mathbf{F}_{\rm obs}$ produces a **non-positive-definite $\mathbf{F}_{\rm deb} \le 0$ in `8.5%`–`32.8%` of skies**, crashing $\mathbf{F}_{\rm deb}^{-1}$!
  2. **Non-Gaussian Wick Breakdown:** Because $(\mathbf{V}_{\rm EIV})_{kl} = 2\sum_b \operatorname{Tr}(\mathbf{P}_{b,k}\mathbf{\Sigma}_b\mathbf{P}_{b,l}\mathbf{\Sigma}_b)$ invokes **Gaussian Wick's theorem** (dropping connected 4-point dust trispectra and cross-$\ell$ covariance), non-Gaussian filamentary dust inflates Godambe's false $>3\sigma$ rate by **$28\times\text{–}49\times$** (`7.5%–13.2%`), compounding the $1.18\times\text{–}1.35\times$ Hartlap/Dodelson–Schneider bias whenever $\mathbf{\Sigma}_b$ is estimated from $N_{\rm sim}=400$ simulations!

### 3.2 Attack 3B — Real Planck PR4 LoLLiPoP (`897x897` Exact $C_\ell$ Cov) + Real PySM2 Low-$\ell$ N/S Asymmetry on `N1-2` Theorem 4.1 ($\Delta\beta_{\rm tomo}$)

1. **EXACT REAL-DATA Measurements on Planck PR4 LoLLiPoP (`cl_lolEB_NPIPE.dat` & `clcov_lolEB_NPIPE.fits`, verified in $C_\ell\ [\mu{\rm K}_{\rm CMB}^2]$):**
   - **CRITICAL REAL-DATA HARTLAP & RANK-DEFICIENCY AUDIT (Directly Verified on Disk):** The official `897x897` LoLLiPoP covariance matrix (built from $N_{\rm sim} = 400$ NPIPE simulations) has **exact numerical rank `399 / 897`** (`498` exact null eigenvalues!). Restricting strictly to the official low-$\ell$ window ($\ell\in[2,30]$, $p=29 \ll 399$, strictly PD) yields the genuine low-$\ell$ measurement below; by contrast, naively inverting the full $299\times 299$ `EB` block ($p=299, N_{\rm sim}=400 \implies$ Hartlap $h = 0.248$, $4\times$ precision bias!) manufactures a **spurious `+1.279° ± 0.114°` (`+11.26σ`!) real-data Hartlap artifact** — empirical proof of our Wave 1 Trap 3A warning on actual Planck PR4 files!
   - Pure reionization bump ($\ell \in [2, 15]$, 14 $\ell$'s, strictly PD): **$\hat{\beta}_{\rm reio} = -2.954^\circ \pm 1.981^\circ$ ($Z = -1.49\sigma$, $\chi^2_0 = 13.51$)**.
   - Official LoLLiPoP range ($\ell \in [2, 30]$, 29 $\ell$'s, strictly PD): **$\hat{\beta}_{\rm reio} = -2.444^\circ \pm 1.813^\circ$ ($Z = -1.35\sigma$, $\chi^2_0 = 33.91$)**.
   - Mid-$\ell$ LoLLiPoP anomaly check ($\ell \in [101, 150]$, $p=50$): **`+1.433° ± 0.514°` ($+2.79\sigma$)** while $\ell \in [151, 300]$ ($p=150$) is **`-0.031° ± 0.228°` ($-0.13\sigma$)**!
   - **Real Public-Data Tomographic Contrast $\widehat{\Delta\beta}_{\rm tomo} = \hat{\beta}_{\rm rec} - \hat{\beta}_{\rm reio}$:**
     - `Eskilt HFI - LoLLiPoP (2..15)`: `$+3.24° ± 1.98°$` (`1.63σ`) | `Eskilt HFI - LoLLiPoP (2..30)`: `$+2.73° ± 1.82°$` (`1.50σ`) | `ACT DR6 - LoLLiPoP (2..30)`: `$+2.64° ± 1.81°$` (`1.46σ`).
     - **Conclusion:** Current Planck PR4 low-$\ell$ noise ($\sigma \approx 1.8^\circ\text{–}2.0^\circ$, $6.5\times$ larger than $\beta = 0.28^\circ$) renders Theorem 4.1 **completely unconstraining** on current public data!
2. **EXACT REAL PySM2 353 GHz Low-$\ell$ ($\ell\in[2,30]$) Spin-2 Analysis (`scipy.special.sph_harm_y` inside ACTUAL `mask_PR4_Lollipop_ns512.fits`):**
   - *(Note on raw `pysm2_dust2comp` 353 GHz: pixel-level complex correlation $\langle P_1^* P_2\rangle / \|P_1\|\|P_2\| = +0.9978 - 0.0000i$, i.e. zero intrinsic pixel twist $\Delta\psi \equiv 0^\circ$ by PySM2 `d4` construction; therefore all 3D twisted-dust stress tests `CE-1B`, `CE-W2-3`, `CE-W2-5` explicitly inject physical LOS magnetic twists $\Delta\theta_B \neq 0$.)*
   - **Full LoLLiPoP mask ($f_{\rm sky,w2} = 0.4015$):** $\bar{D}_{EE}(2..15) = 0.486$, $\bar{D}_{BB} = 0.361$, $\bar{D}_{EB} = \mathbf{+0.0218\,\mu{\rm K}_{\rm RJ}^2} \implies \psi_{\rm eff} = \mathbf{+4.80^\circ}$ ($\ell\in[2,30]: +6.29^\circ$).
   - **North Galactic Cap ($b > +10^\circ$, $f_{\rm sky,w2} = 0.2362$):** $\bar{D}_{EB} = \mathbf{+0.0579\,\mu{\rm K}_{\rm RJ}^2} \implies \psi_{\rm eff} = \mathbf{+12.14^\circ}$!
   - **South Galactic Cap ($b < -10^\circ$, $f_{\rm sky,w2} = 0.1653$):** $\bar{D}_{EB} = \mathbf{+0.0038\,\mu{\rm K}_{\rm RJ}^2} \implies \psi_{\rm eff} = \mathbf{+1.60^\circ}$!
   - **Measured Real-Sky Hemispheric Parity Asymmetry:** **`15.2×` stronger $D_\ell^{EB}$ in the Northern Galactic Cap than the Southern Cap (`+10.54°` N–S angle split!)** at downgraded `NSIDE=32` (and **`25.2×`** at native `NSIDE=512` per N1-5 verification), directly reflecting nearby **Local Bubble** wall structure (`Bracco et al. 2512.11656v2`)!
   - **Real Spatially-Varying $(\beta_d, T_d)$ Frequency Drift (`pysm2_dust_beta_ns512.fits` + `pysm2_dust_temp_ns512.fits`):** Exact pixel-by-pixel MBB scaling shifts $\psi_{\rm eff}(\ell\in[2,15])$ by **`+0.624°`** between 353 GHz (`+4.803°`) and 143 GHz (`+5.427°`) (matching N1-5's native `NSIDE=512` spin-2 SHT `+0.621°`) purely from real spatial spectral-index/temperature variations!
3. **Breaking `N1-2` Theorem 4.1 via Local Bubble Low-$\ell$ Dust Residuals (Injected in EXACT $C_\ell$ Units into LoLLiPoP `29x29` & `14x14` Estimator):**
   - Theorem 4.1 ONLY cancels an **$\ell$-independent rigid dust rotation $\delta$**. Nearby Local Bubble dust ($d \sim 100\text{–}300\,\mathrm{pc}$) projects preferentially onto $\ell \lesssim 20$ with a different chirality than distant disk dust at $\ell \gtrsim 50$:
     - Real PySM2 143 GHz map-level dust residual of `10%` / `20%` injects **`+0.094°` / `+0.377°`** ($\ell\in[2,15]$) and **`+0.147°` / `+0.586°`** ($\ell\in[2,30]$) directly into $\hat{\beta}_{\rm reio}$!
     - A `2%` / `5%` unsubtracted Local Bubble $5^\circ$ parity shell at 143 GHz injects **`+0.113°` / `+0.282°`** ($\ell\in[2,15]$) and **`+0.180°` / `+0.449°`** ($\ell\in[2,30]$) — **exceeding the entire $0.28^\circ$ signal** and faking $\Delta\beta_{\rm tomo} \neq 0$ even at LiteBIRD sensitivity!

---

## Front 4 — Formal Wave-2 Counterexample Register (`CE-W2-1` .. `CE-W2-8`) & Binary Kill Gates

Every counterexample below is executable in [wave2_redteam_real_attack.py](file:///d:/AIForMath/projects/astro-new-physics/nobel-N1-cosmic-birefringence/seat-4/wave2_redteam_real_attack.py) and MUST be survived by `N1-2`, `N1-3`, and `N1-5` before final `N1-6` audit:

| ID | Counterexample ($\beta_{\rm true} \equiv 0$) | Target Defeated | Exact Quantitative Failure | Mandatory Binary PASS/FAIL Gate |
| :--- | :--- | :--- | :--- | :--- |
| **`CE-W2-1`** | Rank-1 Skewed Bimodal Filament (`CE-2E`) | `N1-3` Thm 1 ($\Phi_{ijk}$) & Clark $TB/TE$ | Fake Joint $+0.270^\circ (+4.72\sigma)$, yet $\max|\Phi_{ijk}| = \mathbf{0.00\times 10^0}$ deg | **FAIL** if pipeline uses $\Phi_{ijk}=0$ or $TB/TE$ to certify dust-$EB$ safety |
| **`CE-W2-2`** | Uncorrelated 2-Cloud Dust (`CE-1C`, $1-\mathcal{R}_{217,353}^{BB}=0.95\%$) | `N1-3` Thm 1 ($\Phi_{ijk}$) | Fake Planck $+0.265^\circ$, yet $\max|\Phi_{ijk}| = \mathbf{0.00\times 10^0}$ deg | **FAIL** without leave-one-band-out & symmetric decorrelation tests |
| **`CE-W2-3`** | 3-Cloud Canceling-Triangle Twisted Dust + Planck Finite Noise on `CE-1B` | `N1-3` Thm 1 (Single-Triple $\Phi_{ijk}$) | Nonzero 3D twists yet $\Phi_{143,217,353} = \mathbf{0.00^\circ}$; Planck stacked SNR on `+4.26σ` `CE-1B` = **`0.295σ`** | **FAIL** if claiming $\Phi_{ijk}$ null on Planck excludes $>3\sigma$ twisted-dust mimics |
| **`CE-W2-4`** | Acoustic-Phase Beam Leakage ($T\to P$ & Spin-2 $E\to B$) + Real `100A` | `N1-3` Thm 2A Acoustic Filter | $0.5\%$–$1\%$ leakage injects `±0.14°–0.45°` through $\mathcal{D}$; Real `100A` shows `TB-EB=+0.375°` & `-3.40σ` odd/even split | **FAIL** unless paired with `TB-EB` consistency + odd/even peak parity |
| **`CE-W2-5`** | Continuous 25-Comp 3D-Twisted Dust ($\beta_d, T_d, \theta_B$) + 2% Noise | `N1-3` Thm 3B-BO & 3C | Noiseless works, noisy `Thm3B-BO` explodes to **`std = 3.11°`** | **FAIL** unless foreground subspace rank $K > 2$ & noise stability verified |
| **`CE-W2-6`** | Chiral Synchrotron ($\psi_s=-0.30^\circ$) & Galactic Faraday ($\mathrm{RM}=30$) | `N1-3` Thm 3B-BO/3C & `N1-2` Sync Anchor | Exact fake **`+0.300°`** (chiral) & **`-0.285°`** ($\mathrm{RM}=30$), BOTH with $\min\mathcal{R} = 0.0000$ | **FAIL** unless low-$\nu$ anchor explicitly marginalizes $\mathrm{RM}$ & Loop I chirality |
| **`CE-W2-7`** | Low-SNR `H3` Non-PD Debiasing & Non-Gaussian Wick Failure + Blind `Thm3C` Valley Jump | `N1-2` Thm 2.2 (Godambe) & `N1-3` Thm 3C | Non-PD $\mathbf{F}_{\rm deb}$ in **`8.5%–32.8%`**; NG false $>3\sigma$ **`7.5%–13.2%`**; `Thm3C` valley jump **`65.3%`** | **FAIL** unless PSD-regularized Fisher + non-Gaussian cross-$\ell$ cov + band-order labeling enforced |
| **`CE-W2-8`** | Real LoLLiPoP Variance Floor + Real PySM2 $15.2\times$ N/S Asymmetry & Local Bubble Shell | `N1-2` Thm 4.1 ($\Delta\beta_{\rm tomo}$) | Real $\hat{\beta}_{\rm reio}=-2.44^\circ\pm 1.81^\circ$; 2–5% Local Bubble shell injects **`+0.11°–0.45°`** fake $\Delta\beta_{\rm tomo}$ | **FAIL** unless North vs South cap invariance at $\ell \le 30$ is enforced |

---

## 5. Exact Real-Data Provenance & SHA-256 Checksum Ledger

All real public files ingested directly from `d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\data\` by `wave2_redteam_real_attack.py` (computed fresh from disk):

| Relative Path under `data/` | Exact Disk SHA-256 |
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
| `dust_templates/pysm2_dust2comp_Q1_ns512_353.fits` | `ec29f24a47814adb7cacdd567f3fc0871ccb4adea633e5f7f4f997e527854b3a` |
| `dust_templates/pysm2_dust2comp_Q2_ns512_353.fits` | `6f31cc6f624009598647cc4da90c9667f975072ea4fc156c23db21c6d14009e8` |
| `dust_templates/pysm2_dust_beta_ns512.fits` | `e3f9d5e782da21415630c227494d286ff331f6abd4c97aca159c74106d748ca6` |
| `dust_templates/pysm2_dust_temp_ns512.fits` | `b4104dfd8c7dfdfa3c7bc047f49bee4303d9104e8ddb36748bd6e0a89ae60bab` |
| `planck_pr4/hillipop_v4.2_bin/planck_2020/hillipop/data/dl_PR4_v4.2_143Ax143B.fits` | `a81a98655e44ed7cf111b90da6ebe8734d8a44de7355eaae144347162ca6a3dc` |
| `planck_pr4/hillipop_v4.2_bin/planck_2020/hillipop/data/dl_PR4_v4.2_100Ax100B.fits` | `d576eb1423774bbd10557b054a7246c3715b54ce9ce25e17214a0d587229e215` |
