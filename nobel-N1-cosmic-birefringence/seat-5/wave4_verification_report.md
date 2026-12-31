# Seat N1-5 (Independent Numerical Verifier) — Wave 4 Clean-Room Verification Report
## Closing Codex Round 2 Blocker #8 (`§4.4, §4.7, §5.1–§5.4, §6 #8, §7`)

- **Overall Strict Binary Verdict:** **`PASS`** (`10/10` Strict Binary Gates Passed)
- **UTC Timestamp:** `2026-12-31T00:16:38Z` | **Total Runtime:** `25.48 s` | **Peak RSS:** `1364.6 MB` (`< 2,048 MB` cap)
- **Hardware & Thread Caps:** CPU-only, ZERO GPU (`OMP=2, MKL=2, OPENBLAS=2, NUMEXPR=2`)
- **Environment Versions:** Python `3.12.10`, NumPy `2.6.0`, SciPy `1.18.1` (`scipy.special.sph_harm_y` only), Astropy `8.0.3`, OS `Windows-11-10.0.26300-SP0`
- **Zero-Drift Generation:** Rendered **100% programmatically** from `seat-5/wave4_verification_results.json` (strict RFC-8259, `allow_nan=False`) followed by automated self-audit (`0` drift, `0` hype hits).
- **Archive Immutability:** All `13/13` frozen Wave 1–3 files in `seat-5/` verified byte-for-byte untouched (`True`).

---

## 1. Strict Binary Gate Summary (`10 / 10` Target — Zero Partial Credit)

| Gate ID | Requirement Verified | Key Quantitative Evidence | Verdict |
| :--- | :--- | :--- | :---: |
| `G1_Data_Integrity_GiB_ACL_And_Frozen_Archive` | 584/584 SHA-256, 0 PermErr, exact 1.2625 GiB, ACLs, 13/13 frozen seat-5 intact | `584/584` matched, `1.2625 GiB`, `PermErr=0`, `Frozen13=True` | **`PASS`** |
| `G2_ZeroNPZ_RawFITS_CovRebuild_And_80Matrix_P14` | Zero cached-NPZ input; 15 raw-FITS arrays (<1e-11) & 80 P1.4 matrices (<1e-6), 0 nesting violations | `cov` rel=`3.11e-16`, 80-mat frozen=`1.07e-12`, reopt=`1.81e-08`, nest=`0` | **`PASS`** |
| `G3_Seat2_Blockers_1_2_3_4a_5_9_Independent` | 0/48 PSD, 18/18 recovery (<1e-8 deg), Thm 3.2 rank 6/6, 246/246 CP CIs, raw ACT & LoLLiPoP | PSD=`0/48`, rec=`18/18` (`3.55e-15°`), CP=`246/246` (`err=0`), ACT cross=`0.138740`, LoL `T=2.8471` | **`PASS`** |
| `G4_Seat3_Blockers_4b_6_And_Eskilt_Independent` | Thm 1/2A CEs, raw Eskilt S_5 + 12 leaks, raw HiLLiPoP WL & 6-pair odd/even, 36/72/126/252, Erler 1809.06446 | `|W-1/4|=3.33e-16`, `g_null=7.53e-18`, Eskilt=`+4.0696σ`, 12-leak diff=`6.62e-13`, OE diff=`5.46e-13` | **`PASS`** |
| `G5_Seat4_Blocker_7_Exact_CE1B_And_All_8_CE` | Zero hardcoded pass booleans, exact CE-1B (3200, std H_ij), CE-2E, ALL 8/8 CE-W2-1..8 (incl. CE-W2-5=2.027707 & CE-W2-8) | NoPassBool=`True`, CE-1B ana=`0.178792σ` / MC=`0.179018σ`, CE-W2-5=`2.027707°`, All8=`True` | **`PASS`** |
| `G6_RowSpecific_Report_To_JSON_Audit_Zero_Drift` | Strict row-specific Markdown table & labeled-cell audit across seat-2/3/4 (zero substring grep, zero fallbacks) | `776` cells checked, `mismatches=0`, `phys_fail=0`, `schema_err=0` | **`PASS`** |
| `G7_Five_Poison_InMemory_Negative_Control_Suite` | Mandatory 5-poison in-memory negative controls (NC-1..NC-5, Codex §5.3) all flip PASS -> FAIL | `5/5` negative controls caught strictly as `FAIL` | **`PASS`** |
| `G8_Zero_Hype_And_Zero_Retired_Claims` | Zero banned hype words & zero unwithdrawn retired claims across all Wave-4 reports | `hype_hits=0`, `retired_hits=0` | **`PASS`** |
| `G9_Hardware_And_RFC8259_Compliance` | CPU-only, OMP/MKL/OPENBLAS/NUMEXPR=2, Peak RSS < 2,048 MB, sph_harm_y, strict RFC-8259 JSON | Peak RSS=`1364.6 MB < 2048 MB`, threads=`2/2/2/2`, RFC-8259=`True` | **`PASS`** |
| `G10_SelfAudit_Programmatic_Report_Zero_Drift` | Programmatic seat-5 report rendered 100% from JSON & verified back with 0 drift, 0 hype, 0 truncated hashes | `21` self-checks, `errors=0` | **`PASS`** |

---

## 2. Block 1 (`P1.8`, `§5.1`, `§7`) — Raw Data Integrity (`GiB`), Windows ACLs & Full 64-Hex SHA-256 Registry

- **Manifest Payload:** `data/manifest.json` (`schema_version = 1.2`, SHA-256 `831c569599f09e526af5a71dedf1f94d6213841c5937939a7a76d3b32c15ac05`)
- **Complete Binary Verification:** **`584/584`** files SHA-256 matched, **`0`** `PermissionError`, **`0`** hash mismatches, **`0`** byte mismatches.
- **Exact Payload Size (Binary `GiB`):** **`1.2625 GiB`** (`1,355,626,386 B`), stale `~0.19%` note absent = `True`, all `icacls` `BUILTIN\Users` & `Everyone` read ACL checks = `True`.

### 2.1 Full 64-Hex SHA-256 Registry of Verified Upstream Artifacts (`0` Truncated Digests)

| Artifact Path | Size [Bytes] | Full 64-Hex SHA-256 |
| :--- | :---: | :--- |
| `data/manifest.json` | `285878` | `831c569599f09e526af5a71dedf1f94d6213841c5937939a7a76d3b32c15ac05` |
| `seat-2/wave3_common_spec.json` | `230062` | `c78b9850da0e37719527f450c2ae611778c89a10303b3da08cbbc9b5a5753f17` |
| `seat-2/wave3_common_spec_arrays.npz` | `912226` | `b6ba8e70eb0fedc78a1d6dca7f4516227c4b2baf0583d3e6814cf2165a763fd4` |
| `seat-2/wave4_closeout.py` | `91541` | `eaa8ab6a117c4a7627aad8045c197b909f29dbcdc3f6d84f95ba7aa5dbb061e4` |
| `seat-2/wave4_closeout_results.json` | `111670` | `14dcf55e1abcd4aaf8e7e82c7bd5e5a8fe2fc85d2564e30a3a3642dfd6c2f788` |
| `seat-2/wave4_closeout_report.md` | `20266` | `2794c0cf3a0df68e3844c78937969c46bd4dfd4fe5bf249fbdaf32b16fe60254` |
| `seat-3/wave4_closeout.py` | `117009` | `ad4420b7cb215932dd1e63a2ce834c5e930318228a02bf4a82ac396655933c14` |
| `seat-3/wave4_closeout_results.json` | `145683` | `55e2d044debca8c96fb76ef27c5437293e47e71eed6f3e061042f38e49712258` |
| `seat-3/wave4_closeout_report.md` | `24457` | `075b4a84cdf41f19addc16e85a6b605ab832406c5905bbd042784caeedd00c3a` |
| `seat-4/wave4_redteam_closeout.py` | `54238` | `ca2507111d5748669895c3fb1f847a728291d9e926d670e4f79733c8769012f0` |
| `seat-4/wave4_redteam_results.json` | `14330` | `e14dda15257d871ab6a0f4dc0759da6d6672d2a14d2b37867f64b04efcfac304` |
| `seat-4/wave4_redteam_report.md` | `12540` | `6e8b349028df2e1bf9cea81de63a217dd2b9936fab18bb847bf06bb706c18718` |

---

## 3. Block 2 (`§4.4`, `§5.4 G10`) — ZERO-NPZ Raw-FITS `48 × 60 × 60` Covariance Rebuild & 80-Matrix `P1.4` Audit

- **Cached NPZ Input Used:** **`False`** — ALL `15` arrays (including `obs_batch (48,60)`, `cov_cal_batch (48,60,60)`, `c_mc_cal = 1.199557082117`, MBB SEDs, `P_prior_hfi`) were rebuilt 100% directly from all `36` raw HiLLiPoP FITS files and raw Planck PR3 theory.
- **End-Only Oracle Comparison vs `wave3_common_spec_arrays.npz`:** max relative Frobenius across all 15 arrays = **`1.013e-15`** (`cov_cal_batch` rel Frobenius = **`3.109e-16`**, max abs = `1.137e-12`; `obs_batch` max abs = `1.421e-14`).
- **80 Intermediate Matrices (`10` matrices × `8` fits) on Raw-Rebuilt Arrays:** max rel diff at frozen $\theta$ = **`1.073e-12`**, under fresh bounded independent re-optimization = **`1.808e-08`** (max $\Delta\chi^2$ = `1.137e-12`, nested monotonicity violations = **`0`**).

| Regime & Model | Raw-Rebuilt $\chi^2$ | $\hat{\beta}$ [deg] | $\sigma(F_{\rm obs}^{-1})$ | $\sigma(F_{\rm deb}^{-1})$ | $\sigma_{\rm sand}^{\rm rand}$ | Ratio Seat 2 ($/F_{\rm deb}^{-1}$) | Ratio Seat 5 ($/F_{\rm obs}^{-1}$) | Max 10-Mat Frozen Rel |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Prior H0` | `1568.0739` | `0` | — | — | — | — | — | `5.053e-15` |
| `Prior H1` | `1567.7240` | `+0.1170` | `0.1852` | `0.1972` | `0.2101` | `1.065x` | `1.135x` | `3.061e-14` |
| `Prior H2` | `1561.3421` | `+0.2235` | `0.1886` | `0.2017` | `0.2157` | `1.070x` | `1.144x` | `4.021e-14` |
| `Prior H3` | `1559.7396` | `+0.2144` | `0.1889` | `0.2021` | `0.2163` | `1.070x` | `1.145x` | `3.007e-14` |
| `Prior-Free H0` | `1563.1880` | `0` | — | — | — | — | — | `5.479e-15` |
| `Prior-Free H1` | `1558.0850` | `-1.4814` | `0.4005` | `0.6307` | `0.9947` | `1.577x` | `2.484x` | `2.115e-13` |
| `Prior-Free H2` | `1557.6184` | `-0.8135` | `0.4614` | `1.0623` | `2.4512` | `2.308x` | `5.313x` | `1.073e-12` |
| `Prior-Free H3` | `1553.8807` | `-2.0265` | `0.4704` | `1.2015` | `3.0743` | `2.559x` | `6.535x` | `9.193e-13` |

---

## 4. Block 3 — Independent Verification of Seat N1-2 (`#1, #2, #3, #4a, #5, #9`) & Raw ACT / LoLLiPoP

- **Blocker #1 (PSD Noiseless Skies):** Independently verified **`0/48`** non-PSD bins across all 6 `(H1, H2, H3) × (0.00°, 0.28°)` configurations (`all_zero = True`, max eigenvalue diff vs Seat 2 JSON = `2.822e-14`).
- **Blocker #2 (`18/18` Noiseless Finite-Angle Recovery on `[-22°, +22°]`):** `18/18` converged with **`0` branch flips** and **`max |err| = 3.553e-15 deg`** (exact $\beta \mapsto 45^\circ - \beta$ $\chi^2$ invariance diff = `1.455e-11`).
- **Blocker #4a (Theorem 3.2 Codex 3-Bin `F=1` Counterexample):** Analytic `det = -4.0`, full Fisher rank = **`6/6`** (symmetric-only rank = `6/6`, `min_eig = 0.479102`).
- **Blockers #3 & #5 (`246/246` Exact Clopper–Pearson 95% CIs):** Independently verified **`246`** intervals via `scipy.stats.beta.ppf` across all HiLLiPoP (`k/500` unconditional AND `k/n_pd` conditional), ACT, and LoLLiPoP rows: **`0` CP errors**, **`0` denominator errors**, max CP abs diff = **`0.000e+00`**.
- **Blocker #9 (Raw LoLLiPoP):** Full `897×897` rank = **`399`**, `299×299` EB rank = **`299`** (`min_eig = 5.282385e-11`); `[2, 300]` `gamma = +1.279045° ± 0.113560°` (`Z = 11.263`, `Q_min = 1181.7013`, Wishart pivot **`T = 2.847058`**, `df = 101`, `p = 0.005346`); `[2, 30]` linear `-2.443809° ± 1.812903°`, finite-angle raw `-2.455822° ± 1.839878°` (HDS `± 1.984661°`).

### 4.1 Raw ACT DR6.02 (`n = 1590`) Dual-Range EE Calibration Reconciliation & Sensitivity Row

| ACT Calibration Convention | EE $\ell$-Range | $\hat{\beta}(\rho=0) \pm \sigma$ [deg] | Naive $\Delta\text{BIC}=0$ Crossing $\rho_{\rm inter}$ | $B_{10}(\tau=0.30^\circ, \rho=0.50)$ |
| :--- | :---: | :---: | :---: | :---: |
| Aligned Seat 2 & Seat 5 ($p_{\rm eff}$-cal) | `[1000.5, 3000.5]` | `+0.210117 ± 0.072424` | `0.138740` | `3.814646` |
| Raw Uncalibrated ($p_{\rm eff} \equiv 1$, Seat 4) | none | `+0.211953 ± 0.072664` | `0.152593` | `3.966539` |
| Sensitivity Row (Wave-3 Seat 5 Table-1 EE) | `[lmin_i, 4000.5]` | `+0.210104 ± 0.072437` | `0.138368` | `3.816455` |

---

## 5. Block 4 — Independent Verification of Seat N1-3 (`#4b, #6, §5.2, §7`)

- **Theorem 1 Codex R2 Necessity CE (`1001` angles):** `max |W_123 - 1/4| = 3.334e-16`, `max |Phi^(2)| = 3.181e-15 deg`, `min_eig(H) = 1.000000` (`1A` at `0.28°` = `+0.0214955°`, `1D` = `180.0°`).
- **Theorem 2A (`S_5 = {1, x^-0.42, x^-1, x, x^-0.42 ln x}`) on Raw Eskilt 2023:** **`+0.290434° ± 0.071366°`** (**`+4.06962σ`**, `chi2 = 65.4041/66`); `[200, 1350]` centers = `+0.315312°` (`+3.88930σ`); `g_null` augmented rank = **`6`** with `|w^T g_null| = 7.526e-18 rad`; ALL 12 leakages match Seat 3 JSON to **`6.616e-13`** (specifically fixing Wave-3 typos: `x^-2 = +0.853138°`, `x^3 = -0.096897°`, `ln^2(x) = +0.005733°`, `x^2 = -0.022887°`).
- **Raw Standardized HiLLiPoP Wilson Loops (`[850, 1150)`):** `143A_143B_217A` matched = **`+8.1427° ± 2.0330°` (`+4.0053σ`)**, per-edge = `+8.1421°` (`+4.0521σ`); `217A_217B_143A` matched = `-8.8122°` (`-3.7360σ`).
- **Raw HiLLiPoP 6-Pair Odd/Even Splits:** Max diff vs Seat 3 JSON = **`5.456e-13`** (`100Ax100B` unfilt `-3.3647σ` / 5-mode `-2.7813σ`; fixed `143Ax143B` unfilt even/odd = **`+0.59851° ± 0.08785°`** / **`+0.42049° ± 0.13142°`**).
- **Families & Attribution:** Exact `36 / 72 / 126 / 252` counts = `True` (max `p/Z` arithmetic err = `0.000e+00`), `Erler et al. (2019, arXiv:1809.06446)` attribution = `True`.

---

## 6. Block 5 — Independent Verification of Seat N1-4 (`#7`), Exact `CE-1B`, `CE-W2-5` Fix & ALL `8/8` `CE-W2-1..8`

- **Blocker #7 Governance:** Zero hardcoded Planck-bound pass booleans = **`True`**, all 10 register IDs present = `True`.
- **Exact `CE-1B` Latent-Field Spec Match (`dust_amp = 3200`, `23` bins, `H_ij = E[P_i^* P_j]`):** noiseless 8×8 `min_eig = -3.229e-16`, `Phi(ell=51) = -0.000622°`, `max |Phi| = 0.033607°`, **independent real 8-field Wishart SNR = `0.179018 sigma`** vs **independent analytic Jacobian SNR = `0.178792 sigma`** (`ell=81` zero-twist `0.080050%`, twist increment `0.001202 pp`, quadratic ratio `3.9991`).
- **`CE-2E` Rigid Mixture:** `E/B = 1.862902`, intrinsic restoring `E/B = 2.0000` = **`2.167765`**, `psi_TB = +0.14399°`, `psi_EB = -0.11960°`.

| Counterexample ID | Independently Recomputed Quantitative Result | Verified? |
| :--- | :--- | :---: |
| `CE-W2-1` | Rank-1 skewed filament `Phi = 0.000e+00°` | **`True`** |
| `CE-W2-2` | Uncorrelated 2-cloud `Phi = 0.000e+00°` | **`True`** |
| `CE-W2-3` | 3-cloud `K_4`: `lambda = -0.408787`, `Phi_143_217_353 = -1.965e-16°`, `Phi_100_217_353 = -0.006305°`, `K_4` resid = `2.458e-16°` | **`True`** |
| `CE-W2-4` | Flat `0.5% / 1.0%` spin-2 `E->B` acoustic leak = `+0.1432° / +0.2865°` | **`True`** |
| `CE-W2-5` | 25-comp dust noisy std = **`2.027707°`** *(fixed from stale Wave-3 typo `3.28°`)* | **`True`** |
| `CE-W2-6/6b` | Chiral sync bias = `+0.3000°`, Faraday `RM=30` at 23 GHz = `0.29°` | **`True`** |
| `CE-W2-7` | Exact analytic unit-var lognormal `P(|Z|>3)`: `s=0.00 -> 0.2700%`, `s=0.65 -> 1.8089%`, `s=0.80 -> 1.9270%` (`4000`-MC `1.825%`) | **`True`** |
| `CE-W2-8` | Native `NSIDE=512` PySM2 (`sph_harm_y`): N/S ratio flips **`+25.17284` (`lmax=15`) -> `-26.76228` (`lmax=16`)**; stable `Delta D_NS^EB in [+0.05535, +0.07687] uK_RJ^2`; spatial-MBB drift = `+0.620737°`; spatial-SED `2%/5%` shell `[2,15]` = `+0.1046° / +0.2616°`, `[2,30]` = `+0.1682° / +0.4204°` | **`True`** |

---

## 7. Blocks 6 & 7 (`§5.2, §5.3`, Blocker #8) — Row-Specific Audit & Mandatory 5-Poison Negative Controls

- **Row-Specific Table & Labeled-Cell Audit (`seat-2`, `seat-3`, `seat-4`):** **`776`** individual table/labeled numeric cells verified directly against live JSON schemas (ZERO whole-file substring greps, ZERO hardcoded expected literals, ZERO silent `.get()` fallbacks): **`0`** transcription mismatches, **`0`** physics failures, **`0`** schema errors -> **`PASS`**.
- **Bans & Hygiene Scan:** **`0`** banned hype hits, **`0`** unwithdrawn retired claims across all Wave-4 reports.
- **Mandatory 5-Poison In-Memory Negative Controls (Zero Disk Writes):** **`5/5` NEGATIVE CONTROLS CAUGHT (`all_5_caught = True`)**.

| Negative Control | In-Memory Poison Injected | Verifier Outcome | Caught? |
| :--- | :--- | :---: | :---: |
| `NC_1_ACT_BIC_crossing_888` | Corrupt ACT calibrated naive-BIC crossing to 888.0 (tested both JSON-only and synchronized JSON+MD) | JSON-only=`FAIL`, Sync=`FAIL` | **`True`** |
| `NC_2_Prior_H1_cov68_0pct_cov95_93pct` | Corrupt Prior H1 (0 deg) nominal 68% coverage to 0.0% and 95% coverage to 93.0% | `FAIL` | **`True`** |
| `NC_3_CE_W2_8_sign_flip_violated` | Corrupt CE-W2-8 lmax=16 N/S ratio from -26.76228 to +18.50000 (breaking sign flip) | `FAIL` | **`True`** |
| `NC_4_PSD_min_eig_m0p01_and_5deg_to_40deg` | Subtest 4a: H2 noiseless sky min_eig = -0.01; Subtest 4b: H1 5.0 deg recovery = 40.0 deg | 4a=`FAIL`, 4b=`FAIL` | **`True`** |
| `NC_5_delete_required_JSON_schema_key` | Delete required JSON keys (Seat 2 wishart_pivot_T and Seat 4 stacked_SNR_analytic_first_order) | Seat2-del=`FAIL`, Seat4-del=`FAIL` | **`True`** |

---

## 8. Complete Executable 4-Command Rebuild Sequence (Windows PowerShell 5.1, CPU-Only)

```powershell
$env:OMP_NUM_THREADS="2"; $env:MKL_NUM_THREADS="2"; $env:OPENBLAS_NUM_THREADS="2"; $env:NUMEXPR_NUM_THREADS="2"
& "D:\AIForMath\projects\astro-new-physics\.venv-astro\Scripts\python.exe" "d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-2\wave4_closeout.py"
& "D:\AIForMath\projects\astro-new-physics\.venv-astro\Scripts\python.exe" "d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-3\wave4_closeout.py"
& "D:\AIForMath\projects\astro-new-physics\.venv-astro\Scripts\python.exe" "d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-4\wave4_redteam_closeout.py"
& "D:\AIForMath\projects\astro-new-physics\.venv-astro\Scripts\python.exe" "d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence\seat-5\wave4_verify.py"
```

---

## 9. Frozen Wave 1–3 Preservation Receipts (`seat-5/`, 13/13 Byte-for-Byte Intact)

| Frozen File (`seat-5/`) | Size [Bytes] | Full 64-Hex SHA-256 | Intact? |
| :--- | :---: | :--- | :---: |
| `wave1_verifier_harness.py` | `139219` | `1aad1088cfc82c2e71887d4cb19f18913cbced6e14aae4f169e2be65c9da6b77` | **`True`** |
| `wave1_verifier_report.md` | `27799` | `c129976440fdbf41e0c99b20a61e9faa1f75246dcc955dfbadd022b2b3a9234b` | **`True`** |
| `wave1_verifier_results.json` | `79210` | `fcd7c0d7e85edb7bc0ea48c61b25e940945650cfdfd97b8ee90ab5140810c151` | **`True`** |
| `wave2_phase2a_raw_audit.json` | `62367` | `be34f72b1cc2892f45e0a76258cc1b518a5ed3c7f651705fd9dcacfa6d8407c3` | **`True`** |
| `wave2_phase2a_raw_audit.md` | `17321` | `48c4ad4497bb0de7ccf6ff2ca602e5ba737d59dd553a1e5350776ab23df9b452` | **`True`** |
| `wave2_phase2a_raw_audit.py` | `77136` | `80ce9f760aa3e2257066ef3e7cbb6e4f71a729b58d72ced36465d70863f1207b` | **`True`** |
| `wave2_phase2b_verification.json` | `86470` | `fdda24a56fba7fdb3757e440a889309ee20ec0f77c9b739de721b36a8f4e086c` | **`True`** |
| `wave2_phase2b_verification_report.md` | `25635` | `ed1b38265c96730ee14af2a4d5b63a7b99fbefef0579eda0b80a6909f3de04f7` | **`True`** |
| `wave2_phase2b_verify.py` | `139494` | `7374aa7b9ffccb2c6efe22ba119248a9992fdc29f34bec44ec39b4417ec16fc8` | **`True`** |
| `wave3_verification.json` | `35093` | `089ab5a28a5b94bd5f29a884330adc2dd34fce9e5f1100a6ce434ed483921128` | **`True`** |
| `wave3_verification_report.md` | `20974` | `9bbbae8c4dfb3059d13931f70a37921b8705ac9aa31a3d21bd445944a786d315` | **`True`** |
| `wave3_verification_results.json` | `35093` | `089ab5a28a5b94bd5f29a884330adc2dd34fce9e5f1100a6ce434ed483921128` | **`True`** |
| `wave3_verify.py` | `116268` | `6b367f471b2065695010ccee8dda709b21a9bb135ae66e6ed1fe622d7cc020e7` | **`True`** |
