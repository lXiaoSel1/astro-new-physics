# Topic N1 — Seat N1-5 Wave 2 Phase 2A Independent Raw-File Audit Report

- **Seat / Role:** Seat N1-5 (Independent Numerical Verifier)
- **Phase:** Wave 2 Phase 2A — Independent Raw-File Integrity, Sign/Unit Convention, Covariance PD/Rank & Baseline Reproduction Audit
- **Independence & Provenance:** Read **100% real public CMB sky datasets** directly from raw FITS/NPY/TXT/DAT bytes via `astropy.io.fits` and `numpy`, using Seat N1-5's own Wave-1 `Spin2RotationEngine` and `FullKnoxCovarianceEngine` (ZERO imports from `seat-1/cmb_data_loader.py` or any other seat). Wave 1 files verified byte-for-byte untouched.
- **Hardware & Runtime Telemetry:** CPU-only, `OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2`, Python 3.12.10 (`.venv-astro`, NumPy 2.6.0, SciPy 1.18.1, Astropy 8.0.3), **Peak RSS = 1,674.1 MB** (< 2,048 MB cap), runtime = **14.96 s**.
- **Exact Reproducible Command:**
  ```powershell
  $env:OMP_NUM_THREADS="2"; $env:MKL_NUM_THREADS="2"; $env:OPENBLAS_NUM_THREADS="2"; $env:NUMEXPR_NUM_THREADS="2"; & "D:\AIForMath\projects\astro-new-physics\.venv-astro\Scripts\python.exe" -u "d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-5\wave2_phase2a_raw_audit.py"
  ```
- **Deliverable Checksums (SHA-256):**
  - `wave2_phase2a_raw_audit.py` (77,136 B): `80ce9f760aa3e2257066ef3e7cbb6e4f71a729b58d72ced36465d70863f1207b`
  - `wave2_phase2a_raw_audit.json` (62,367 B, strict RFC-8259 JSON verified with `allow_nan=False`): `be34f72b1cc2892f45e0a76258cc1b518a5ed3c7f651705fd9dcacfa6d8407c3`

---

## Executive Phase 2A Gate Summary (10 / 10 PASSED)

| Gate | Audit Target | Status | Quantitative Proof |
| :--- | :--- | :---: | :--- |
| **G1** | Raw-file SHA-256 & byte-size check against `data/manifest.json` | **PASS** | **256 / 256** core real files (**1,185.2 MB**) matched 100%, 0 mismatches |
| **G2** | ACT DR6.02 SACC `6,840 × 6,840` covariance PD & symmetry | **PASS** | Cholesky **PASS**; rel sym err $1.13\times 10^{-16}$; $\lambda_{\min}^{\rm raw}=2.274\times 10^{-3}$, $\kappa_{\rm eq}=2.95\times 10^4$ |
| **G3** | ACT DR6.02 SACC `window:Bandpower` exact theory convolution | **PASS** | `W @ cmb_EE` vs `binning_50` `(bf - fg)` agrees to **$< 3.8\times 10^{-9}$** across all 4 arrays |
| **G4** | ACT DR6 positive COSMO sign lock (`EB` and `TB` independent) | **PASS** | Full SACC cov `EB` $= +0.1949^\circ \pm 0.0326^\circ$ ($+5.98\sigma$); `TB` $= +0.2556^\circ \pm 0.1140^\circ$ ($+2.24\sigma$) |
| **G5** | Planck PR4 positive COSMO sign lock (HiLLiPoP `EB`/`TB` + Eskilt) | **PASS** | HiLLiPoP `EB` $= +0.2963^\circ \pm 0.0353^\circ$; `TB` $= +0.386^\circ \pm 0.034^\circ$; Eskilt 2023 $= +0.2875^\circ \pm 0.0324^\circ$ |
| **G6** | **Advisory #1** — Planck PR4 LoLLiPoP $C_\ell$ units & rank-399 audit | **CONFIRMED** | `fid_EE / PR3 C_l = 1.0011` at $\ell=100,200$ (NOT $D_\ell$); exact rank **399** ($N_{\rm sim}=400$), 498 null eigs |
| **G7** | **Advisory #2** — ACT SACC `cl_0b` reverse `(s2,s0)` & `pa5_f090` cal | **CONFIRMED** | `cl_0b` has 15 `(s0,s2)` + 10 `(s2,s0) = B_i T_j`; `SACC/DAT` `pa5_f090 EE` $= \mathbf{+2.21\%}$ |
| **G8** | **Advisory #3** — HiLLiPoP Row 3/4/5 convention & `100A` `TB - EB` | **CONFIRMED** | Row 3/4/5 $= T_1E_2, T_1B_2, E_1B_2$; `100A` `TB - EB` $= \mathbf{+0.346^\circ}$ (other 5 splits $\le 0.11^\circ$) |
| **G9** | **Advisory #4** — WMAP DR5 `binned_{te,tb}` stores $D_\ell/\ell$ | **CONFIRMED** | Official header + `TE` regression slope vs PR3 $D_\ell/\ell = \mathbf{1.0002}$; $\hat\gamma_{\rm WMAP,TB} = -0.20^\circ \pm 1.29^\circ$ |
| **G10** | Hardware safety RAM cap ($< 2,048$ MB) | **PASS** | Peak RSS = **1,674.1 MB** (CPU-only, 2 threads) |

---

## 1. Raw-File Integrity & Locked Polarization Sign Convention

### 1.1 Streaming SHA-256 Checksum Audit
All 256 core real data files (**1,185.2 MB**) matched `data/manifest.json` byte-for-byte with zero mismatches:
- `act_dr6_sacc` (1 file, `dr6_data.fits`, 896,860,800 B): `eca996ddb1fc57750299bf5757a40f5d178c1a8b3446d3341a99ca5ba7378e8b` — **MATCH**
- `act_dr6_spectra_bin50` (89 files: 83 `array_bands/*.dat` + 6 `combined/fg_subtracted_*.dat`) + 2 `best_fits/cmb.dat` — **MATCH**
- `planck_pr4_hillipop_v42` (all 46 files: 36 split spectra + `binning_v4.2.fits` + `invfll` + 8 foreground models) — **MATCH**
- `planck_pr4_lollipop` (3 files) + `planck_pr4` (5 files incl. `eskilt2023_HFI_f_sky_092_EB_o.npy`) — **MATCH**
- `planck_pr3` (10 files) + `wmap_dr5` (9 files) + `dust_templates` (all 8 PySM2/Commander maps) — **MATCH**

### 1.2 Locked Sign Convention (Zero Ambiguity Entering Phase 2B)
Across **ACT DR6** (`EB`, `BE`, `TB`), **Planck PR4 HiLLiPoP v4.2** (`EB`, `TB`), and **Eskilt 2023 HFI** (`EB`), raw released spectra obey the **COSMO/HEALPix** convention identical to Seat N1-5's Wave-1 `Spin2RotationEngine`:
$$(E_{\ell m} \pm i B_{\ell m})' = e^{\pm 2i(\alpha_i + \beta)}(E_{\ell m} \pm i B_{\ell m}), \qquad C_\ell^{E_i B_j,\rm obs} = \cos(2\gamma_i)\sin(2\gamma_j) C_\ell^{EE} - \sin(2\gamma_i)\cos(2\gamma_j) C_\ell^{BB}, \qquad C_\ell^{T_i B_j,\rm obs} = \sin(2\gamma_j) C_\ell^{TE},$$
so positive $\gamma = \alpha + \beta > 0$ yields **positive** $EB$ (when $C_\ell^{EE} > C_\ell^{BB}$) and **positive** $TB / TE$.

---

## 2. ACT DR6.02 SACC (`dr6_data.fits`) & Calibrated `binning_50` Audit

### 2.1 Exact `6,840 × 6,840` SACC Covariance & Window Function Verification
- **Covariance (`HDU 150`):** Strictly positive definite (**Cholesky PASS**); symmetry error $\|\mathbf{C}-\mathbf{C}^T\|_\infty = 6.98\times 10^{-10}$ (relative $1.13\times 10^{-16}$); diagonal range $[3.199\times 10^{-3}, 6.167\times 10^6]\,\mu\mathrm{K}^4$; raw Lanczos eigenvalues $[\lambda_{\min}, \lambda_{\max}] = [2.274\times 10^{-3}, 6.319\times 10^6]$ ($\kappa_{\rm raw} = 2.78\times 10^9$); diagonally equilibrated $\kappa_{\rm eq} = 2.95\times 10^4$. Dense `EB+BE` (`1,425 × 1,425`) subblock has $\lambda_{\min} = 2.495\times 10^{-3}$, $\kappa_{\rm eq} = \mathbf{502.7}$.
- **Spin-Suffix Ordering (Advisory #2 Confirmed):** `data:cl_0e` and `data:cl_0b` each contain **15** forward `(i_s0, j_s2)` pairs ($T_i E_j, T_i B_j$) and **10** reverse `(i_s2, j_s0)` pairs ($E_i T_j, B_i T_j$). For reverse pairs, the spin-2 polarization angle belongs to `tracer_0`, not `tracer_1`.
- **Exact Window Convolution:** Convolving `dr6_lcdm_best_fits/cmb.dat` with the SACC `window:Bandpower` matrices (`ell = 2..8501`, column sums $= 1.0$) matches `binning_50` `(Dl_bestfit - Dl_fg)` to **$< 3.8\times 10^{-9}$** across all 4 arrays.

### 2.2 SACC (Pre-Cal) vs Calibrated `binning_50/*.dat` Factorization Audit (Advisory #2)
Comparing raw SACC values against calibrated `binning_50/array_bands/*.dat` proves `manifest.json`'s casual `"~0.19%"` note understates polarization calibration differences by **>10×** on `pa5_f090` (while `sigma(Dl)` is virtually unscaled, ratio `0.99998`):

| ACT Array | `TT` `DAT/SACC` | `TT` `SACC/DAT - 1` | Implied $c_T$ | `EE` `DAT/SACC` | **`EE` `SACC/DAT - 1`** | Implied $c_P$ | Implied `pol_eff` ($c_P/c_T$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `pa4_f220` | $0.96509$ | $+3.62\%$ | $0.98239$ | *(not in `bin50`)* | — | — | — |
| **`pa5_f090`** | $1.00342$ | $-0.34\%$ | $1.00171$ | **$0.97839$** | **$+2.21\%$** | **$0.98914$** | **$0.98745$** |
| `pa5_f150` | $1.00132$ | $-0.13\%$ | $1.00066$ | $0.99648$ | $+0.35\%$ | $0.99824$ | $0.99758$ |
| `pa6_f090` | $1.00274$ | $-0.27\%$ | $1.00137$ | $0.99788$ | $+0.21\%$ | $0.99894$ | $0.99757$ |
| `pa6_f150` | $1.00596$ | $-0.59\%$ | $1.00298$ | $0.99969$ | $+0.03\%$ | $0.99985$ | $0.99688$ |

### 2.3 Independent ACT DR6 Exact Finite-Angle Baseline Reproduction (Full SACC Covariance)

| ACT DR6 Configuration (Table-1 $\ell_{\min}$ Cuts) | $N_{\rm pts}$ | $\hat\gamma_{\rm ACT}$ [deg] | $\sigma_{\rm stat}$ [deg] | SNR | $\chi^2 / \mathrm{dof}$ (PTE) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **4-array `EB+BE` (raw SACC, full cov, $\ell\le 7525$)** | 644 | **$+0.1949^\circ$** | **$0.0326^\circ$** | **$+5.98\sigma$** | $683.9/643 = 1.064$ ($0.128$) |
| **4-array `EB+BE` (`pol_eff`-calibrated, full cov)** | 644 | **$+0.1934^\circ$** | **$0.0324^\circ$** | **$+5.97\sigma$** | $684.0/643 = 1.064$ ($0.128$) |
| 4-array `EB+BE` ($\ell_{\max}=3000.5$, full cov) | 468 | $+0.1951^\circ$ | $0.0326^\circ$ | $+5.99\sigma$ | $486.1/467 = 1.041$ ($0.261$) |
| 4-array `EB+BE` (cross-array only, full cov) | 476 | $+0.2327^\circ$ | $0.0361^\circ$ | $+6.45\sigma$ | $501.6/475 = 1.056$ ($0.192$) |
| **5-array incl. `pa4_f220` `EB+BE` (full cov)** | 995 | **$+0.1966^\circ$** | **$0.0323^\circ$** | **$+6.10\sigma$** | $1029.3/994 = 1.035$ ($0.213$) |
| **4-array `TB+BT` (full cov — independent sign check)** | 644 | **$+0.2556^\circ$** | **$0.1140^\circ$** | **$+2.24\sigma$** | $644.0/643 = 1.002$ ($0.481$) |
| **4-array `EB+BE` (DIAG-ONLY cov — WARNING!)** | 644 | $+0.2024^\circ$ | **$0.0241^\circ$** | **$+8.42\sigma$** | *(Fake $+2.4\sigma$ inflation!)* |

*(Note: $\sigma_{\rm stat} \approx 0.033^\circ$ excludes ACT's $\sim 0.07^\circ$ instrumental pointing/angle calibration systematic; combining in quadrature gives $\sigma_{\rm tot} \approx 0.074^\circ$ matching Diego-Palazuelos & Komatsu 2025's $0.215^\circ \pm 0.074^\circ$.)*

#### ACT DR6 Per-Frequency & Per-Array Joint Full-Covariance Fits + Antisymmetric Nulls
- **5-array Per-Frequency Joint Fit ($\Delta\chi^2_{\rm vs\,achrom} = 4.99$, $\mathrm{df}=2$, PTE $= 0.0824$, $1.74\sigma$; 4-array `90 vs 150`: $\Delta\chi^2 = 4.95$, $\mathrm{df}=1$, PTE $= 0.0261$, $2.22\sigma$):**
  - **`90 GHz`**: **$+0.1157^\circ \pm 0.0488^\circ$** ($+2.37\sigma$)
  - **`150 GHz`**: **$+0.2542^\circ \pm 0.0425^\circ$** ($+5.98\sigma$)
  - **`220 GHz` (`pa4_f220`)**: **$+0.3341^\circ \pm 0.2706^\circ$** ($+1.23\sigma$)
- **5-array Per-Array Joint Fit ($\Delta\chi^2_{\rm vs\,achrom} = 7.49$, $\mathrm{df}=4$, PTE $= 0.1122$):**
  - `pa5_f090`: $+0.112^\circ \pm 0.064^\circ$, `pa6_f090`: $+0.122^\circ \pm 0.074^\circ$, `pa5_f150`: **$+0.318^\circ \pm 0.059^\circ$** ($+5.42\sigma$), `pa6_f150`: $+0.187^\circ \pm 0.060^\circ$ ($+3.12\sigma$), `pa4_f220`: $+0.334^\circ \pm 0.271^\circ$.
- **Antisymmetric Cross-Array Null Checks $A_b^{ij} = D_b^{E_i B_j} - D_b^{B_i E_j}$ (strictly $\beta$-independent):** All 10 pairs pass null consistency ($\Delta\alpha_{ij}$ within $\pm 1.8\sigma$; largest shifts `pa5_f090 - pa5_f150` $= -0.224^\circ \pm 0.125^\circ$ ($-1.80\sigma$) and `pa5_f150 - pa6_f090` $= +0.207^\circ \pm 0.140^\circ$ ($+1.48\sigma$); `pa5_f150 vs pa6_f150` $\chi^2/\mathrm{dof} = 64.0/43$, PTE $= 0.0205$).

---

## 3. Planck PR4 HiLLiPoP v4.2, Eskilt 2023 HFI, & LoLLiPoP Audit

### 3.1 Planck PR4 HiLLiPoP v4.2 (36 Split FITS, $K^2 \to \mu\mathrm{K}^2$ via $10^{12}$, Full $30\times 30$ Knox Cov per Bin)
- **Units & Knox Verification:** `143Ax143B` `TT / PR3` $= 1.0024$, `EE / PR3` $= 1.0434$, `corr(TE, PR3)` $= 0.978$. Seat-5's Wave-1 `FullKnoxCovarianceEngine` reproduces raw HiLLiPoP FITS `HDU 2 ERR` with median ratio **`1.00096`** ($0.10\%$ agreement!), and all 72 binned $30\times 30$ Knox-correlated covariance matrices are strictly positive definite.
- **Joint PR4 Total Angle ($\ell \in [51, 1490]$, 30 cross-splits, full $30\times 30$ Knox cov):**
  - **$\hat\gamma_{\rm PR4}$ = $+0.2963^\circ \pm 0.0353^\circ$** ($+8.40\sigma$ raw total $\bar\alpha + \beta$; diag-only underestimates $\sigma$ by $-33\%$ to $0.0236^\circ$!).
  - **Independent Eskilt 2023 HFI stacked `HFI_f_sky_092_EB_o.npy` ($f_{\rm sky}=0.9164$):** **$\hat\gamma_{\rm HFI} = +0.2875^\circ \pm 0.0324^\circ$** ($+8.88\sigma$, $\chi^2/\mathrm{dof} = 65.83/71 = 0.927$, PTE $= 0.651$).
- **Per-Frequency Joint Fit (full Knox cov):**
  - `100 GHz`: **$-0.010^\circ \pm 0.066^\circ$** | `143 GHz`: **$+0.449^\circ \pm 0.051^\circ$** | `217 GHz`: **$+0.349^\circ \pm 0.069^\circ$**
- **Advisory #3 Confirmed — Per-Split `EB` vs `TB` Table (Row 3/4/5 = $T_{m1}E_{m2}, T_{m1}B_{m2}, E_{m1}B_{m2}$):**

| Split | `EB` Full-Knox $\hat\gamma$ [deg] | `TB` (as 2nd/$B$ channel) [deg] | `TB` (as 1st/$T$ channel, avg of others) | **`TB - EB` [deg]** |
| :---: | :---: | :---: | :---: | :---: |
| **`100A`** | $+0.0514 \pm 0.0996$ | **$+0.3974 \pm 0.0977$** | $+0.3816$ | **$+0.3461^\circ$ (ANOMALY!)** |
| `100B` | $-0.0590 \pm 0.0888$ | $-0.0278 \pm 0.0871$ | $+0.4566$ | $+0.0312^\circ$ |
| `143A` | $+0.4802 \pm 0.0737$ | $+0.5870 \pm 0.0722$ | $+0.3237$ | $+0.1068^\circ$ |
| `143B` | $+0.4217 \pm 0.0703$ | $+0.4553 \pm 0.0684$ | $+0.3732$ | $+0.0336^\circ$ |
| `217A` | $+0.3306 \pm 0.0969$ | $+0.3637 \pm 0.0963$ | $+0.4016$ | $+0.0331^\circ$ |
| `217B` | $+0.3661 \pm 0.0963$ | $+0.4122 \pm 0.0961$ | $+0.3755$ | $+0.0461^\circ$ |

- **Cross-Frequency & Same-Frequency Antisymmetric Null Checks $A_b^{ij} = D_b^{E_i B_j} - D_b^{E_j B_i}$ (Strictly $\beta$-Independent!):**
  - **`crossfreq_100_vs_143`**: $\Delta\alpha_{100-143} = \mathbf{-0.4367^\circ \pm 0.0984^\circ}$ (**$-4.44\sigma$**, $\chi^2/\mathrm{dof}=96.7/72$, PTE $= 0.028$) — directly detecting Planck HFI's relative instrumental offset between 100 and 143 GHz!
  - **`crossfreq_100_vs_217`**: $\Delta\alpha_{100-217} = \mathbf{-0.3216^\circ \pm 0.1270^\circ}$ (**$-2.53\sigma$**, PTE $= 0.103$)
  - `crossfreq_143_vs_217`: $\Delta\alpha_{143-217} = +0.1336^\circ \pm 0.1033^\circ$ ($+1.29\sigma$, PTE $= 0.245$)
  - Same-frequency splits: `100A vs 100B` ($+0.270^\circ \pm 0.202^\circ$, $+1.34\sigma$, PTE $0.022$); `143A vs 143B` ($+0.056^\circ \pm 0.134^\circ$, $+0.42\sigma$, PTE $0.079$); **`217A vs 217B`** ($+0.577^\circ \pm 0.231^\circ$, $+2.50\sigma$, PTE $0.053$).

### 3.2 CRITICAL AUDIT CATCH — Planck PR4 LoLLiPoP `897 × 897` Units (Advisory #1) & Rank-399 Hartlap Trap
- **Units (Advisory #1 Confirmed, Corrects `manifest.json`):** `cl_lolEB_NPIPE.dat`, `fiducial_lolEB`, and `clcov_lolEB_NPIPE.fits` are in **$C_\ell$ [$\mu\mathrm{K}_{\rm CMB}^2$]** (NOT $D_\ell$! `fid_EE / PR3 C_l = 1.0011` at $\ell=100, 200$ and `1.0026` at $\ell=300$, vs `0.0001–0.0006` against $D_\ell$), stored in 3 mode-major blocks `[0:299]=EE, [299:598]=BB, [598:897]=EB`.
- **Rank Deficiency & Hartlap Hazard (Major Seat-5 Catch!):** `clcov_lolEB_NPIPE.fits` (`897 × 897`) has **exact rank 399** ($N_{\rm sim}-1$ from 400 NPIPE simulations!) and **498 null eigenvalues** (248 negative down to $-2.03\times 10^{-20}$; first nonzero eig $= 1.116\times 10^{-9}$). Full `897 × 897` Cholesky **FAILS**. While the official low-$\ell$ `EB` subblock ($\ell \in [2, 30]$, $29\times 29$, $p/N_{\rm sim} = 0.0725$) is strictly PD ($\lambda_{\min} = 3.52\times 10^{-9}$), blindly inverting the full $299\times 299$ `EB` subblock ($\ell \in [2, 300]$, $p/N_{\rm sim}=0.748$, Hartlap $= 0.248$) creates a **catastrophic fake $+1.281^\circ \pm 0.114^\circ$ ($11.3\sigma$) artifact** that completely vanishes under banded (`|l-l'| <= 5`: $+0.240^\circ \pm 0.248^\circ$) or diagonal (`+0.229° ± 0.312°`) covariance!

| LoLLiPoP Range | $p/400$ | Hartlap | Raw Full-Inv $\hat\gamma \pm \sigma$ [deg] | Hartlap $\sigma$ [deg] | Diag-Only $\hat\gamma \pm \sigma$ [deg] | Banded ($|\Delta\ell|\le 5$) $\hat\gamma \pm \sigma$ [deg] |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $\ell \in [2, 30]$ *(official)* | 0.073 | 0.925 | $-2.46^\circ \pm 1.81^\circ$ | $1.89^\circ$ | $-1.52^\circ \pm 2.03^\circ$ | $-2.09^\circ \pm 1.88^\circ$ |
| $\ell \in [2, 100]$ | 0.248 | 0.749 | $+0.69^\circ \pm 0.59^\circ$ | $0.68^\circ$ | $+0.43^\circ \pm 0.83^\circ$ | $+0.25^\circ \pm 0.67^\circ$ |
| $\ell \in [2, 300]$ *(HAZARD!)* | **0.748** | **0.248** | **$+1.28^\circ \pm 0.11^\circ$ ($11.3\sigma$ FAKE!)** | $0.23^\circ$ | **$+0.23^\circ \pm 0.31^\circ$** | **$+0.24^\circ \pm 0.25^\circ$** |

---

## 4. WMAP DR5 (Advisory #4) & PySM2 `dust2comp` Physical Audit
- **WMAP DR5 (Advisory #4 Confirmed):** Official headers explicitly state `wmap_binned_{te,tb}` store unweighted bin means of $(\ell+1)/(2\pi) C_\ell = D_\ell / \ell$ [$\mu\mathrm{K}^2$] (whereas `EE/BB` store $D_\ell$). Regressing WMAP `TE` against Planck PR3 $D_\ell^{TE}/\ell$ gives slope **`1.0002`** ($r = 0.994$). Unit-matched WMAP 9-yr `TB` rotation angle: **$\hat\gamma_{\rm WMAP,TB} = -0.2033^\circ \pm 1.2897^\circ$** ($-0.16\sigma$, null $\chi^2/\mathrm{dof} = 34.0/35$, PTE $= 0.517$), consistent with WMAP 9-yr published $-0.36^\circ \pm 1.24^\circ$.
- **PySM2 `dust2comp` (`Q1, Q2, U1, U2`, 353 GHz, `NSIDE=512, RING`) Major Physical Warning:** All 4 maps are finite (`3,145,728` pixels), `POLCCONV` is unspecified in FITS headers, AND **`P`-weighted RMS polarization-angle difference between Component 1 and Component 2 is $4.47\times 10^{-7}\,\text{deg}$** ($\approx 0^\circ$! `corr(Q1, Q2) = 0.9973`, `corr(U1, U2) = 0.9985`). That means `PySM2 dust2comp` (`d4`) has **identical pixelwise polarization angles in both components** (varying only the intensity/SED ratio $P_2/P_1$) and CANNOT by itself produce intrinsic 3D LOS helical angle twist $\psi_2(\hat n) \neq \psi_1(\hat n)$ without an added physical LOS angle-misalignment model!

---

## 5. Readiness for Wave 2 Phase 2B
Sign conventions, units, exact SACC window convolutions, covariance PD/rank boundaries, and all 4 data advisories are locked from raw bytes. Seat N1-5 is standing by for Phase 2B independent re-computation of `N1-2`, `N1-3`, and `N1-4`.
