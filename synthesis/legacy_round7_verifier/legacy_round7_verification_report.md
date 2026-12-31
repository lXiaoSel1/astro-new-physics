# Seat L5 — Legacy All-3 Final Closeout Clean-Room Verification Report

- **UTC Timestamp:** `2026-12-31T02:31:44Z`
- **Execution Environment:** `CPU-only, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2, CUDA_VISIBLE_DEVICES='', ZERO GPU` | Total Wall Time: `32.34 s`
- **Overall Aggregate Verdict:** **`PASS`** (`6 / 6` verification blocks passed)
- **Verifier Provenance (100% programmatically rendered from JSON; zero manual transcription):**
  - `legacy_round7_verify.py` SHA-256: `12c12007d67c83883b7ff87d030d874116a6ed9ef877d1a89c1bd856de7cbc1a`
  - `legacy_round7_verification_results.json` SHA-256: `4ff7d0ef930fe67410c2d55ba18f372b55ecfb397fa603eb3ec52a9cdd7a77db`

---

## Executive Verification Scorecard (`V1 .. V6`)

| Block | Verification Scope | Key Measured Outcome | Verdict |
|---|---|---|:---:|
| **V1** | Cryptographic SHA-256, Strict RFC-8259 & Untouched Prior Artifacts | `9/9` deliverables valid 64-hex, `3/3` strict RFC-8259 JSON, `4/4` embedded report receipts match, `13/13` Round-5/6 prior files byte-identical | **PASS** |
| **V2** | Clean-Room `Paper A-I` (Green-sinh contour, 65-digit mpmath, Fraction A19, Jet2D AD A20, 48k A11, 50-digit A4) | `A8` 50d exact=`True`, `A18/A9` max `g` diff=`2.44e-15`, `A10` max diff=`1.84e-12`, `A11` 48k max diff=`8.89e-10`, `A4` `u=3+1e-11` err=`7.41e-17` | **PASS** |
| **V3** | Clean-Room `Track B-Main` CPU (3-eta Ewald, 64^3 CPU FFT, DOP853 ODE GPP, Tan-Map B6, B16/B8/27-Kepler) | `alpha_sc` spread=`4.44e-16`, `64^3` FFT max diff=`1.33e-15`, ODE `rho(0)` diff=`8.05e-13`, `Phi(0)` diff=`1.50e-13`, `B16` max err=`0.00e+00`, `27` Kepler + `3/3` spots match | **PASS** |
| **V4** | Clean-Room `Track B-Wild` CPU (Boris-first Rusanov + fluxes, 27 runs, W7 lock-in, W11 quad, W10/RICS) | 4-run clean-room diff=`3.54e-15`, 27-run max `sE`=`-8.30e-06`, `W7` diff=`0.00e+00`, `W11` quad vs disc=`0.023 pp`, `W10` min ratio=`384.90x`, `9/9` RICS err=`0.00e+00` | **PASS** |
| **V5** | Row-Specific Markdown-vs-JSON Cell Audit + AST Zero-Hardcoded-PASS + Zero-Hype Scan | `1181` cells across 29 tables (`0` drifted), `0` AST hardcoded verdicts, `0` banned hype hits | **PASS** |
| **V6** | Mandatory `4 / 4` In-Memory Negative-Control Corruption Suite (Zero Disk Writes) | `4 / 4` deliberate corruptions flipped `PASS -> FAIL`; zero on-disk mutations verified=`True` | **PASS** |

---

## 1. V1 — Cryptographic SHA-256 Receipts (All 9 Author Deliverables & 13 Prior Artifacts)

| Deliverable | Bytes | Verified 64-Hex SHA-256 |
|---|---:|---|
| `L1_script` (`round7_ai_verify.py`) | `147595` | `03da439d59ee8479256e006fa0ac101e57d751b1f84d476760bbd08d36e6ad39` |
| `L1_json` (`round7_ai_results.json`) | `24692` | `19140b97b2178c0d4b6a05d0ca4919d12e4be2399eff84ec466c6ee24d0a4449` |
| `L1_report` (`round7_ai_manuscript_closeout.md`) | `50238` | `b78dfda49bb64e9efaf811f237167982722fe406b17fb2079dbec94f6ed2169e` |
| `L2_script` (`round7_bmain_gpu_closeout.py`) | `128482` | `218ef85366b0d5cd96add1aac165eb171d4b47fa618b47755c3846a15473a3c6` |
| `L2_json` (`round7_bmain_results.json`) | `67731` | `7c127fe8595ba1d261089fc6ee8127d580d659a39e2bcc91cdad268c69ed6682` |
| `L2_report` (`round7_bmain_closeout_report.md`) | `23136` | `6d88ace21a7e9a5154d212d961f346e61202b12d26fcc2551db149ab45a5081d` |
| `L3_script` (`round6_bwild_upgrade.py`) | `136294` | `1d8d8e3cccf855ce9c6dc5b1db706e7eba443561d25706ad1a7c2817f4f5184a` |
| `L3_json` (`round6_bwild_results.json`) | `466290` | `4c6c4964c92d0b53fdedc3610f96223b85c83bf30a865114d75031430899c1a6` |
| `L3_report` (`round6_bwild_report.md`) | `34742` | `dcecb54e0bfdff64796a7fd2254349fd90274b82b1b63ce394ccb2345fe8df4c` |

| Untouched Prior Artifact (Round 5 / Round 6) | Byte-Identical | Verified 64-Hex SHA-256 |
|---|:---:|---|
| `AI_R6/round6_identifiability_theorem.md` | `True` | `49b5292f7f6e7014d3f9ed3a9b369438f86351e68cab3708e657bf77dc54f357` |
| `AI_R6/round6_theorem_verify.py` | `True` | `993b1834696aa9a012559a80d421520b424d1fe71c7ad28dba497c6918cebcd6` |
| `AI_R6/round6_theorem_verify_results.json` | `True` | `17691be6f9db07fff5df7bb825a413185f0ea974a258003c13c86f26e69828c1` |
| `BMain_R6/round6_bmain_closeout_report.md` | `True` | `a1949e7f5161792d214814488252670db448d14c78fb5f6d636f7a5cf4dc9bcc` |
| `BMain_R6/round6_bmain_results.json` | `True` | `a026422b20f242fdab26d28400080d673c09a3a6ee9c9d8d69d0f3e9a8bbc1f8` |
| `BMain_R6/round6_bmain_closeout.py` | `True` | `e8f113b48ae75b3f89b953e6c423de4a4af69b5ca93730e6c52dc07f4a03585c` |
| `BWild_R5/seat-3/round5_plasma_closure.py` | `True` | `4c3be770dbd7e751fdceb88aa6d61d848b41431fac07284a402f92a148700f51` |
| `BWild_R5/seat-3/round5_plasma_results.json` | `True` | `c76bcfee1a66385f24144e53b3c922e7939314b5d06a602c35b580c8d8a50ca4` |
| `BWild_R5/seat-3/round5_plasma_report.md` | `True` | `dedc67329dbaf952ac97e7e9070f6ac68f5d8c94afdb4a392880f8622f79389b` |
| `BWild_R5/seat-1/round5_bc_factorial.py` | `True` | `ed828c8c2a9952b34949ccf5c697fcf2723611ba413007b984d9f688b6bbe956` |
| `BWild_R5/seat-1/round5_bc_factorial.json` | `True` | `5c3476fc0b2537dffb14cd8ecd7423af98a0e6f1a7dce0800a215f46633fc86b` |
| `BWild_R5/seat-1/round5_phase2_b3_results.json` | `True` | `2f64666af0104998eb55dd815466ecd34908c7d8a0390765d6d2f2640a55b77b` |
| `BWild_R5/seat-1/round5_regime_correction.json` | `True` | `5108cbb297d0341ebeef9ace5dba8bc71428087676128bfd16e794836ab4fce3` |

## 2. V2 — Clean-Room `Paper A-I` Verification Summary

- **`A8` 65-Digit `mpmath` Secant & Polynomial Factorization:** 50-digit `delta_crit(1.5)` exact match = `True` (`0.22736487002693285095760721759966332050612779742676`); exact rational polynomial difference `P_orig - P_fact == 0` = `True`; 200 fresh random shells (`delta in (0.001, 1.999)`) max rel err = `1.60e-15`, violations = `0/200`.
- **`A18` & `A9`:** Independent adaptive `quad` `A18` sequence matches `L1` to max `|dg|` = `2.44e-15`; `A9` `g_partial(1, 0.8)` diff = `0.00e+00`, `R_occ,0(1)` diff = `0.00e+00`, 6 grazing roots max diff = `2.78e-16`.
- **`A19` & `A20`:** Exact `fractions.Fraction` `A19` max diff = `1.11e-16`; analytic Plummer 3-image roots max diff = `2.78e-17`; independent Jet2D AD verification of repaired all-branch protection across 81 track points gives `min det(D alpha_eps) = 0.10694 > 0`, `max |dA| = 0.00e+00`, `max |dtheta| = 0.00e+00`.
- **`A10` Independent Green-Sinh Spline Audit:** Max discrepancy across Codex R3/R4 corners & 10k peaks = `1.84e-12`; `1142/10000` clip count match = `True`.
- **`A11` Independent 48,001-Node Green-Sinh Verification:** At `rho*=0.25`, `min_anch = 0.50347590551` (diff `1.42e-14`), `min_sup = 0.72658958980` (diff `1.41e-14`); at `rho*=3.0`, `fL_max = 0.86624974187` (diff `1.11e-16`), `min_anch = 0.20162612662` (diff `2.66e-15`), `min_sup = 0.37389217666` (diff `8.89e-10`).
- **`A4` Endpoint Identity & `u = 3 + 1e-11`:** 50-digit `g_FS(rho, rho) == 0` max error across 4 radii = `1.07e-50`; `L1` `u = 3 + 1e-11` errors vs independent 50-digit Green-sinh `mpmath` are `2.22e-16` (`A`) and `7.41e-17` (`g`, both `< 1e-14`).

## 3. V3 — Clean-Room `Track B-Main` CPU Verification Summary (ZERO GPU)

- **3-eta Ewald Madelung (`eta in {1.5, 2.0, 2.5}`) & `I_cube`:** `alpha_sc = 2.837297479480620` (spread `4.44e-16`, diff vs `L2` `0.00e+00`); `I_cube` quadrature vs closed-form diff = `0.00e+00`.
- **`64^3 L = 10` Pure-CPU `scipy.fft` Gaussian Audit:** Opposite-corner (`HE_mad`: `2.855e-13`, `VGF`: `8.398e-02`) and center (`HE_icube`: `0.04011316`, `HE_mad`: `0.00524710`, `VGF`: `2.430e-08`); max discrepancy vs `L2` GPU = `1.33e-15`.
- **Independent `DOP853` ODE Shooting 1D GPP & Tangent-Map `B6` Bordered Hessian:** ODE shooting gives `rho(0) = 4.1328252608` (diff `8.05e-13`), `Phi(0) = -6.9842386253` (diff `1.50e-13`); independent tangent-map `r = 3*tan(pi*xi/2)` `B6` spectral audit matches all 8 `L2` quantities to max diff `1.50e-11`.
- **`B16` Arithmetic Audit, `B8` Key Rename, & `27` Keplerian + `3/3` Spot-Checks:** `160^3` / `96^3` decomposition max arithmetic error = `0.00e+00` / `0.00e+00`; matched `96^3` ratios `HE_mad = 1.104907` vs `VGF = 1.104553`; `B8` key rename & R5 provenance = `True`; raw `27` Keplerian exact match = `True`, `3/3` spot-checks = `True`.

## 4. V4 — Clean-Room `Track B-Wild` CPU Verification Summary

- **Clean-Room Symplectic Boris-First + Rusanov + Complete Fluid Boundary Fluxes (`W8`):** All 4 independently re-run `ppw=48` cases (`wc=1000 E0=3.0` and `wc=0 E0=0.8` at `CFL=0.25, 0.125`) match `L3` JSON to max discrepancy `3.54e-15`; across all `27` archived `symplectic_3x3` runs, `max signed_rel_E_err = -8.302e-06 < 0` (zero positive energy blowup), conservation balance residual = `0.00e+00`, `max Gauss = 5.96e-14`.
- **Phase-Referenced Carrier Lock-In (`W7`):** Independent `1.00 m_a` vs `1.03 m_a` coherence matches `L3` to `0.00e+00`.
- **Continuous Quadrature Overlaps (`W11`):** Exact continuous `scipy.integrate.quad` overlaps = `0.00%`, `68.09%`, `97.84%`, `99.67%` (max discrete-vs-continuous diff = `0.0227 pp`); new setups have exact `0.00%` overlap.
- **Unrounded `W10` Ratios & `W12` RICS Identities:** Minimum unrounded ratio across all 10 `sc_kg_mobile` pairs = `384.90x`; raw archived Round-5 unrounded ratios = `12228.48 / 3030.03 / 12286.44 / 3101.23` (max diff `0.00e+00`); all `9` RICS `N_cyc = f * tau` identities verified to `0.00e+00`.

## 5. V5 — Row-Specific Markdown-vs-JSON Cell Audit, AST Verdict Audit & Zero-Hype Scan

| Report | Tables Parsed | Individual Cells Verified | Drifted Cells | Banned Hype Hits |
|---|---:|---:|---:|---:|
| `round7_ai_manuscript_closeout.md` | `5` | `157` | `0` | `0` |
| `round7_bmain_closeout_report.md` | `11` | `323` | `0` | `0` |
| `round6_bwild_report.md` | `13` | `701` | `0` | `0` |
| **TOTAL** | **`29`** | **`1181`** | **`0`** | **`0`** |

| Audited Script (AST Gate-Verdict Check) | Hardcoded Gate Verdicts | Guarded Loop Accumulators | `.get()` Calls | AST Gate |
|---|---:|---:|---:|:---:|
| `L1_script` (`round7_ai_verify.py`) | `0` | `1` | `0` | **PASS** |
| `L2_script` (`round7_bmain_gpu_closeout.py`) | `0` | `1` | `6` | **PASS** |
| `L3_script` (`round6_bwild_upgrade.py`) | `0` | `0` | `1` | **PASS** |
| `L5_self_verifier` (`legacy_round7_verify.py`) | `0` | `0` | `0` | **PASS** |

## 6. V6 — Mandatory `4 / 4` In-Memory Negative-Control Corruption Suite

| Control ID | In-Memory Corruption Injected | Baseline | Corrupted | Flipped `PASS -> FAIL` |
|---|---|:---:|:---:|:---:|
| `NC1_AI_confusion_residual` | In-memory +0.02 perturbation to test6_A11_A4.confusion_48001['3.00'].min_anch | `PASS` | `FAIL` | **PASS** |
| `NC2_BMain_madelung_origin` | In-memory replacement alpha_sc -> I_cube (2.380077) & rho(0) -= 0.05 | `PASS` | `FAIL` | **PASS** |
| `NC3_BWild_positive_energy_blowup` | In-memory injection signed_rel_E_err = +0.50 (+50% positive blowup) in symplectic_3x3[9] | `PASS` | `FAIL` | **PASS** |
| `NC4_markdown_cell_drift` | In-memory single-cell corruption '1.1049x' -> '1.1149x' in B-Main T8 onset table | `PASS` | `FAIL` | **PASS** |

On-disk cryptographic immutability verified across all 9 author deliverables post-V6: `zero_disk_writes_verified = True`.
