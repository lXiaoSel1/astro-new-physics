# Seat N1-5 (Hardened Independent Verifier) — Wave 5 Clean-Room Verification Report
## Closing Codex Round 3 Priorities 3, 5 & 7 (`§4.7`, `§4.8`, `§4.9`, `§7`)

- **Overall Strict Binary Verdict:** **`PASS`** (`10/10` Strict Binary Gates Passed)
- **UTC Timestamp:** `2026-12-31T06:04:50Z` | **Total Runtime:** `11.16 s` | **Peak RSS:** `1374.8 MB` (`< 2,048 MB` cap)
- **Hardware & Thread Caps:** Pure CPU ONLY, ZERO GPU (`OMP=2, MKL=2, OPENBLAS=2, NUMEXPR=2`), `seat-6/` strictly unread.
- **Environment:** Python `3.12.10`, NumPy `2.6.0`, SciPy `1.18.1`, Astropy `8.0.3`, OS `Windows-11-10.0.26300-SP0`.
- **Zero-Drift Generation:** Rendered **100% programmatically** from parsed `seat-5/wave5_verification_results.json` (strict RFC-8259, `allow_nan=False`, duplicate-key rejection), followed by automated self-audit (`0` drift, `0` banned hype).
- **Immutability Guarantee:** ALL `16/16` earlier `wave1..wave4` files inside `seat-5/` verified 100% byte-identical untouched (`all_intact = True`).

---

## 1. Strict Binary Gate Summary (`10 / 10` — Non-Zero Exit on Any Failure)

| Gate ID | Codex R3 Requirement Verified | Quantitative Evidence | Verdict |
| :--- | :--- | :--- | :---: |
| `G1_Pinned9_Frozen16_Manifest584_RawFITS` | 9/9 pinned Wave-5 SHA-256, 16/16 frozen seat-5 intact, 584/584 manifest (1.2625 GiB), ZERO-NPZ 36-FITS rebuild | Pinned9=True, Frozen16=True, Data=584/584, RawFITS rel=1.01e-15 | **`PASS`** |
| `G2_Priority7_Percival_Eq8_18_Exact_LoLLiPoP` | Exact Percival (2014) Eqs. 8 & 18 full denominator on LoLLiPoP [2,30] (<1e-9 vs N1-2/N1-4/Codex) + Wishart T | sigma_Percival=1.979274875 deg (diffs 0.0e+00/0.0e+00), T=2.847058, p=0.005346 | **`PASS`** |
| `G3_Priority5_CE1B_PartA_And_PartB_Lt_1e12` | Clean-room CE-1B Part A (23-bin df_int SNR) & Part B (ell=81 damped-cosine 6-latent T1+T2) < 1e-12 vs N1-4 | PartA max_diff=4.65e-16 (SNR=0.178793844), PartB max_diff=4.44e-14 | **`PASS`** |
| `G4_Priority5_Raw_ACT_BIC_And_SelfRef_SACC` | Raw SACC ACT BIC crossing harmonized (0.152593), calibrated (0.138740), & self-ref 1650x1650 max|corr| = 0.04720 | raw_cross=0.152592817, cal_cross=0.138740, selfref=0.04720 | **`PASS`** |
| `G5_N1_2_UnifiedSolver_H3_5deg_Thm32_MC_246CP` | AST zero multistart split, 0/48 PSD, 18/18 recovery (H3 5 deg <1e-8), 4ch H1 CE, 0/13,000 nonConv, 246/246 CP (max_err=0) | AST=True, H3_5deg=2.66e-15, 4chCE=True, MC=0/13000, CP=246/246 (err=0.0) | **`PASS`** |
| `G6_N1_3_Circular0p5x_ACTPeaks_1deg_ProseClean` | 0.5x circular RMS (0.0002937 deg), raw SACC ACT peaks (3-10/4-10), 100Ax100B 1 deg (+0.055556 deg), obsolete prose removed | RMS=0.0002937, ACT_pks=5/5, 100AB=+0.055556, ConjRemoved=True | **`PASS`** |
| `G7_Priority3_Hardened_Live_MD_JSON_Audit` | Hardened raw-table, displayed-denominator, event-feasibility, recomputed-error, & BIC/Percival audit across N1-2/3/4 | 990 cells checked, mism=0, phys_fail=0, schema_err=0 | **`PASS`** |
| `G8_Priority3_Eight_Codex_Adversarial_Controls` | 8-case in-memory Codex-grade adversarial negative-control suite (NC1..NC8) rejects ALL 8 corruptions | 8/8 adversarial corruptions strictly REJECTED (FAIL) | **`PASS`** |
| `G9_ZeroHype_CPUOnly_RFC8259_RAM` | Zero banned hype / retired claims, CPU-only OMP/MKL/OPENBLAS/NUMEXPR=2, Peak RSS < 2,048 MB, strict RFC-8259 | hype=0, retired=0, PeakRSS=1374.8 MB, threads=2/2/2/2 | **`PASS`** |
| `G10_Programmatic_Report_SelfAudit_And_Frozen16` | 100% programmatic Markdown rendered from parsed RFC-8259 JSON, self-audited 0 drift, & 16/16 frozen seat-5 preserved | self_checks=39, errors=0, post_frozen16=True | **`PASS`** |

---

## 2. Priority 7 (`Blocker #9`) — Exact Percival et al. (2014) Eqs. 8 & 18 Denominator Fix on Real LoLLiPoP

- **Full `897×897` / EB `299×299` Matrix Ranks:** `399/897` and `299/299` (`min_eig = 5.282385e-11`).
- **`[2, 300]` Wishart Pivot:** $\hat\gamma = +1.279045^\circ \pm 0.113560^\circ$, $Q_{\min} = 1181.701301$, **`T = 2.847058`** (`df = 101`, **`p = 0.005346`**).
- **Exact Percival (2014) Eqs. 8 & 18 on LoLLiPoP `[2, 30]` ($N_s=400, n_b=29, n_p=1$):**
  $$m_1 = \frac{1 + B(n_b - n_p)}{1 + A + B(n_p + 1)}$$

| LoLLiPoP `[2, 30]` Percival (2014) Quantity | Exact Clean-Room Value |
| :--- | :---: |
| Finite-angle $\hat\gamma_{\rm fa} \pm \sigma_{\rm raw}$ | `-2.455822375° ± 1.839878261°` |
| Hartlap factor $h = (N_s - n_b - 2)/(N_s - 1)$ | `0.924812030075` |
| Percival Eq. 8 $A$ / $B$ | `1.472862508285e-05` / `2.717431327786e-03` |
| Numerator $1 + B(n_b - n_p)$ | `1.076088077178` |
| Denominator $1 + A + B(n_p + 1)$ *(restored from Wave-4 omission)* | `1.005449591281` |
| Full $m_1 = \text{num} / \text{den}$ | `1.070255621475` |
| **Exact $\sigma_{\rm Percival}$ (Full Denominator)** | **`1.979274875°`** |
| Retired Wave-4 Omitted-Denominator Value ($\Delta$) | `1.984660667°` (`-0.005385792°`) |
| Max Discrepancy vs `N1-2` / `N1-4` / Codex R3 | `0.000e+00°` / `0.000e+00°` / `2.909e-10°` |

---

## 3. Priority 5 (`Blocker #7` & `§5`) — Exact `< 1e-12` `CE-1B` Cross-Implementation Match & Raw ACT Harmonization

- **Part A (23-Bin Real 8-Field Wishart & Analytic Stacked SNR, `df_int` locked):**
  - Clean-room analytic stacked SNR (`df_int`): **`0.178793844`** (vs `N1-4` diff = **`3.608e-16`**; independent FD Jacobian SNR = `0.178793844`; `df_float` sensitivity = `0.178791606`).
  - Independent `scipy.stats.wishart.rvs` real 8-field SNR (`seed=202612315`, `23×4,000` draws): **`0.178829`** (`median sigma = 0.415356°` vs analytic `0.418704°`).
  - Max deterministic discrepancy across SEDs, `norm_1b`, all 23 bins, and stacked SNR vs `N1-4`: **`4.649e-16`** (`< 1e-12` = **`True`**).
- **Part B (`ell = 81` 6-Latent-Field `12×12` `(T, E, B)` Dust-Only Damped-Cosine Twist with BOTH `T1` and `T2`):**

| Auxiliary `ell=81` `CE-1B` Diagnostic | Clean-Room Seat-5 Value | `|Seat 5 - Seat 4|` |
| :--- | :---: | :---: |
| Damped-cosine twist multiplier `g_twist(81)` | **`1.308663048685`** | `0.000e+00` |
| `psi_TB` (353 GHz, $\Delta\theta_0=-1.15^\circ$) | **`-0.433960304°`** | `5.551e-17` |
| `E/B` (353 GHz, $\Delta\theta_0=-1.15^\circ$) | **`1.999288318`** | `0.000e+00` |
| Twist decorrelation increment (`pp`) | **`0.001196853 pp`** | `4.441e-14` |
| Max diff across ALL primary Part B scalars & ALL 6 `cov_353` entries | **`< 1e-12` (`True`)** | **`4.441e-14`** |
| `M12` latent-vs-explicit max diff / Quad ratio diff (blocks / latent 1-ULP) | `8.882e-16` | `0.000e+00` / `1.483e-10` |

### 3.1 Harmonized Raw ACT DR6.02 (`n = 1590`) Conventions & Self-Ref `1650×1650` SACC Audit

| ACT DR6.02 Joint `n=1590` Convention | $\hat\beta(\rho=0) \pm \sigma$ [deg] | Exact $\Delta\text{BIC}=0$ Crossing | $B_{10}(\tau=0.30^\circ, \rho=0.50)$ |
| :--- | :---: | :---: | :---: |
| Seat 2 $p_{\rm eff}$-calibrated (`[1000.5, 3000.5]`) | `+0.210117° ± 0.072424°` | **`0.138739929`** (`0.138740`) | `3.814646` |
| **Raw uncalibrated ($p_{\rm eff}\equiv 1$, harmonized)** | `+0.211953° ± 0.072664°` | **`0.152592817`** (`0.152593`) | `3.966539` |
| Seat 5 Table-1 sensitivity (`[lmin, 4000.5]`) | `+0.210104° ± 0.072437°` | **`0.138367702`** (`0.138368`) | `3.816455` |

- **Raw ACT Crossing Cross-Checks:** Clean-room **`0.152592817`** (`0.152593`; Wave-3 `round(dbic,4)` bug reproduced at `0.152595031`); `|diff vs N1-4| = 6.939e-16`, `|diff vs N1-2| = 6.939e-16`.
- **Raw SACC ACT Self-Ref (`30 × 55 = 1650`):** `max omitted inter-bin |corr| =` **`0.04720`** (`0.047196231342`, `p99 = 0.00185`, `median = 0.00000`, `|diff vs N1-2| = 0.000e+00`).

---

## 4. Independent Scientific Spot-Checks of `N1-2` & `N1-3` Wave-5 + Raw-FITS Integrity

- **`N1-2` Unified Production Solver AST Audit:** `UnifiedBoundedProfileEngine.fit_production` signature = `['self', 'obs_override']`, `class_has_multistart_arg = False`, `4` unified call sites -> **`zero_multistart_toggle_split_verified = True`**.
- **`N1-2` Independent `18/18` Noiseless Recovery & `0/48` PSD Audit:** `psd_all_zero = True`, `18/18` recovered with **`0` flips**, `max |err| all 18 = 3.553e-15°`, **BOTH `H3` `5°` recoveries `max |err| = 2.665e-15° < 1e-8°`**.
- **`N1-2` Codex 4-Channel `H1` Theorem 3.2 Nonlinear Counterexample:** `all_5_points_verified = True` (`a = 0, 0.001, 0.1, 1.0, 2.0 deg`: all `chi2 < 1e-30`, `rank = 4/5`, strictly PD diagonal `S_fg`, `beta''(0) = -1.455881`); 3-bin achromatic `det = -4.0`, `rank = 6/6`, logical wording repaired = `True`.
- **`N1-2` MC Non-Convergences & `246/246` Clopper–Pearson CIs:** **`0/13000`** MC non-convergences; **`246`** Clopper–Pearson 95% CIs verified via `scipy.stats.beta.ppf` with **`0` errors**, **`max_err = 0.0`**, **`0` count-feasibility violations**.
- **`N1-3` Corrected `0.5x` Circular-Complex Low-Band RMS:** Clean-room **`0.0002937°`** (`|diff vs N1-3| = 0.000e+00`; independent seed `202612399` = `0.0002858°`; Wave-4 `1.0x` bug = `0.0004155°`, ratio `0.70685`).
- **`N1-3` Raw SACC Per-Array ACT Peaks (`3–10` / `4–10`):** `all_5_arrays_match = True`, max odd/even diff vs `N1-3` = `3.553e-15`.
- **`N1-3` Raw HiLLiPoP `100Ax100B` `1°` Uniform Injection:** 2-param `even = 0.714192°`, `odd = 0.658636°`, contrast = **`+0.055556°`**; 3-param complement-window contrast = `+3.331e-16°`; max diff across all 6 pairs vs `N1-3` = `5.456e-13`.
- **`N1-3` Prose & Attribution Hygiene:** Obsolete conjugation prose removed = **`True`** (`hits = 0`), `Erler et al. (2019, arXiv:1809.06446)` = `True`.
- **Raw-FITS HiLLiPoP & Manifest Integrity:** `data/manifest.json` `584/584` matched (`1.2625 GiB`, `PermErr = 0`, UTF-8-safe `icacls = True`); ZERO-NPZ `36`-FITS rebuild of `15` arrays (`c_mc = 1.199557082117`, max rel diff vs NPZ oracle = `1.013e-15`).

---

## 5. Priority 3 (`Blocker #8`) — Hardened Verification & 8-Case Codex-Grade Adversarial Negative Controls

- **Hardened Live Audit (`N1-2`, `N1-3`, `N1-4` Wave-5 Markdown + JSON):** **`990`** individual table/labeled numeric cells & displayed denominator tokens verified: **`0`** transcription mismatches, **`0`** physics/invariant failures, **`0`** schema errors -> **`PASS`**.
- **Banned Hype & Retired Claims Scan:** **`0`** banned hype hits, **`0`** retired claim hits.
- **8-Case Codex-Grade In-Memory Adversarial Negative-Control Suite (Zero Disk Writes):** **`8/8` REJECTED (`all_8_rejected = True`)**.

| Negative Control ID | Adversarial In-Memory Corruption | Outcome | Rejected? |
| :--- | :--- | :---: | :---: |
| `NC1_ACT_400_nonconv_476_of_500_covered` | ACT n=1590 (rho=0, b=0): num_non_converged=400 (even with conv_int=n_val=100) while preserving k_cov95=476/500 (Codex R3 §4.8.C #1) | JSON=`FAIL`, Sync=`FAIL` | **`True`** |
| `NC2_H3_beta_rec_40deg_stale_abs_err` | Prior-free H3 5 deg physical-PSD beta_rec=40.0 deg with stale abs_err unchanged (Codex R3 §4.8.C #2) | JSON=`FAIL`, Sync=`FAIL` | **`True`** |
| `NC3_ACT_MD_displayed_fraction_476_of_999` | ACT Markdown row displayed fraction mutated 476/500 -> 476/999 with JSON untouched (Codex R3 §4.8.C #3) | `FAIL` | **`True`** |
| `NC4_N1_4_raw_ACT_BIC_crossing_888` | N1-4 raw ACT BIC crossing mutated to 888.0 (tested both JSON-only and synced JSON+MD; Codex R3 §4.8.C #4) | JSON=`FAIL`, Sync=`FAIL` | **`True`** |
| `NC5_ACT_CP_upper_endpoint_plus_0p001` | ACT n=1590 95% Clopper-Pearson upper endpoint perturbed by +0.001 (Codex R3 §4.8.C #5) | JSON=`FAIL`, Sync=`FAIL` | **`True`** |
| `NC6_N1_2_calibrated_ACT_BIC_crossing_888` | N1-2 calibrated ACT BIC crossing mutated to 888.0 (tested both JSON-only and synced JSON+MD; Codex R3 §4.8.C #6) | JSON=`FAIL`, Sync=`FAIL` | **`True`** |
| `NC7_self_consistent_CP_CI_with_k95_lt_k68` | Self-consistent exact CP CI with k_cov95=329 < k_cov68=339 on ACT row (both JSON-only and synced JSON+MD) | JSON=`FAIL`, Sync=`FAIL` | **`True`** |
| `NC8_omitted_denominator_Percival_1p984661` | Omitted-denominator Wave-4 Percival value 1.984661 deg substituted in N1-2 and N1-4 (synced JSON+MD) | N1-2=`FAIL`, N1-4=`FAIL` | **`True`** |

---

## 6. Full 64-Hex SHA-256 Cryptographic Receipts

### 6.1 All `9/9` Pinned Authoritative Wave-5 Targets Verified

| Target Artifact | Bytes | Full 64-Hex SHA-256 | Matches Pinned? |
| :--- | ---: | :--- | :---: |
| `seat-2/wave5_closeout.py` | `137901` | `28b935b5de7fb1af09d6f86cc1152db9bf82e1133e3bca939d3988786650e49f` | **`True`** |
| `seat-2/wave5_closeout_results.json` | `144539` | `0ea6930afc75fa19e41a58f8370fc96590de9e082c4b27a78b4af23615c4e778` | **`True`** |
| `seat-2/wave5_closeout_report.md` | `29100` | `d0223262a6b72ddab5b583dcf4081076101dde8c79b742e794075266910b1415` | **`True`** |
| `seat-3/wave5_closeout.py` | `164710` | `6d1f8b01e50a50519165d72735f4b9fba48360423b5e6a7398db7cbcdb6a6b8f` | **`True`** |
| `seat-3/wave5_closeout.json` | `169268` | `1aaa8827bfa126795be4b15963911b37582f46717fe4a2a5be60ac4939cdf67b` | **`True`** |
| `seat-3/wave5_closeout_report.md` | `30703` | `bf161c29c6e1183a96415a94759e09fdc7872fae7e031bd2db36e768d6872a9a` | **`True`** |
| `seat-4/wave5_redteam_closeout.py` | `90763` | `6f96e000e662433e9f772b2332194b0d1e2231b5eeaaa907c9a3ffd5498d82a4` | **`True`** |
| `seat-4/wave5_redteam_closeout.json` | `41678` | `d7668ebfef7ca7a80f1002eac02239ae1f313fc5c7578c7c1a9ff66ca28284f2` | **`True`** |
| `seat-4/wave5_redteam_closeout.md` | `17185` | `bb802fe68540151e6cf2b85009ecb60f0d72a8e175b22620db54bfdbc0d22bfb` | **`True`** |

### 6.2 All `16/16` Earlier `wave1..wave4` Files in `seat-5/` Preserved Byte-Identical Untouched

| Frozen File (`seat-5/`) | Bytes | Full 64-Hex SHA-256 | Intact? |
| :--- | ---: | :--- | :---: |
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
| `wave4_verification_report.md` | `17836` | `86aa1573b829d403909adbe5eba2da231cb162311ce0d30b21a0f381b1e75614` | **`True`** |
| `wave4_verification_results.json` | `47388` | `5f740b600cae44583c01bdcf6961f100159adbde1088e692552bcb722c8a9a92` | **`True`** |
| `wave4_verify.py` | `205228` | `9f59ed6b2306ec8783a83c71eb8af775d49948c600df346ab78e2c6317460447` | **`True`** |

