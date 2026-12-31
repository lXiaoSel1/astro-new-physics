# Topic N1 — Wave-5 Final Closeout Submission Dossier (Codex Round-4 Re-Audit)

- **Manuscript Target (Track 2 — Narrowed Methods & Identifiability Paper):** *Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra* (*Physical Review D* / *JCAP*)
- **Track 1 (Original Discovery Charter) Governance Status:** **`KILL / NO-GO (FORMALLY RETIRED)`** (literal deletion score `50/100`; permanently retired and excluded from Track 2 claims)
- **Prior External Referee Baseline:** Codex Round-3 (`gpt-6.3-astra max`, read-only, `77 / 100`, Major Revision) — SHA-256 `770690e2ac2a85de524cb0bd7b8faee791216a592640656bd41ff4e850dc8425` (`34681` bytes)
- **Dossier Raw-Leaf Readiness Gate:** **`PASS (ALL RAW-LEAF INVARIANTS VERIFIED)`**
- **Dossier Generation Timestamp (UTC):** `2026-12-31T06:45:06Z`
- **Important Independence Disclosure:** Internal Seat `N1-6` (`81/100` pre-dossier assessment) is explicitly **unblinded internal pre-audit governance** and does not substitute for blind external refereeing. This dossier builder verifies internal raw-leaf consistency and cryptographic receipts; scientific acceptance rests solely with external read-only review.

---

## 1. One-to-One Closure Matrix Against Codex Round-3 Priorities (Priorities 1–8 & Polish #9)

Every quantitative entry below is recomputed directly from the raw underlying JSON leaves of `seat-2` through `seat-6` and `data/manifest.json` (zero cached-summary trust; zero hardcoded numbers).

| Codex R3 Item | Authoritative Wave-5 Seat(s) | Recomputed Raw-Leaf Verification Metric | Gate Status |
|---|---|---|---|
| **Priority 1 — Unified Zero-Init Production Optimizer & MC Convergence** | `N1-2`, `N1-5`, `N1-6` | Policy `UNIFIED_ZERO_INIT_LM60_PRECOND_LBFGSB_ACTIVESET_NEWTON_KKT1E-8`; AST `class_has_multistart_param=False`; noiseless `18/18` passed (`max |beta_rec - beta_inj| = 2.890e-11` deg, `H3 5 deg max = 2.890e-11` deg vs Wave-4 single-start `0.005305` / `0.000173` deg, `branch_flips = 0`); unified MC `0/13000` non-converged (`prior_free_H3` nonConv `0/0`, PD-eligible `467` / `464`); exact CP `246/246` (`max_diff = 0.0e+00`); ACT self-ref `30x55` block disclosure (`max omitted |corr| = 0.04720`). | `CLOSED` |
| **Priority 2 — Theorem 3.2 Two-Part Repair & Counterexamples** | `N1-2`, `N1-4`, `N1-5` | Separated Part A (first-order local estimability) from Part B (Constant-Rank / Immersion nonlinear local identifiability). Codex 4-channel H1 nonlinear curve verified (`max chi2 = 9.244e-33`, rank `4/5`, `beta''(0) = -1.455881` rad^-1); 3-bin achromatic det `-4.0`, Fisher rank `6`; HiLLiPoP Part B.2 full column rank `H1=7/7`, `H2=8/8`, `H3=11/11`. | `CLOSED` |
| **Priority 3 — Hardened Clean-Room Verifier (`N1-5`) & Negative Controls** | `N1-5` | `10/10` strict binary gates `PASS`; `990` live parsed MD-vs-JSON cells (`mismatches=0`, `physics_failures=0`, `schema_errors=0`); `8/8` Codex-grade adversarial negative controls REJECTED; `584/584` raw data files verified (`1.2625` GiB); zero-NPZ `36`-FITS HiLLiPoP covariance rebuild (`max_rel_frob = 1.013e-15`). | `CLOSED` |
| **Priority 4 — Programmatic Corruption-Proof Dossier & Non-Zero Exit** | `N1-6`, `build_wave5_dossier.py` | Seat-6 verified `13/13` pinned + `12/12` frozen full 64-hex hashes, `6/6` NC rejected, `0` hype hits, `0` citation errors. This dossier builder recomputes all raw invariants directly (zero cached booleans), renders every metric dynamically, and passes a 12-case raw-leaf corruption suite (both gate flip and non-identical Markdown). | `CLOSED` |
| **Priority 5 & Polish #9 — Single-Spec `CE-1B` & Raw ACT BIC Harmonization** | `N1-4`, `N1-5` | `CE-1B` classified strictly as a synthetic existence construction (Planck multi-observable compatibility `OPEN`); Part A analytic stacked SNR `0.178793844`; Part B `ell=81` 6-latent-field damped-cosine twist `g_twist(81) = 1.308663048685`, `psi_TB(353) = -0.433960` deg, `E/B(353) = 1.999288`, twist decorr increment `0.001197` pp; cross-seat `N1-4` vs `N1-5` max diff `4.441e-14`. Raw ACT `p_eff=1` BIC crossing harmonized to `0.152593` (calibrated `0.138740`, cross-seat diff `1.499e-15`; retired Wave-3 `round(dbic,4)` bug `0.152598` documented); `N1-4` `6/6` NC PASS. | `CLOSED` |
| **Priority 6 — ACT Per-Array Peaks & HiLLiPoP `100Ax100B` `1 deg` Scope** | `N1-3`, `N1-4`, `N1-5` | Exact raw-SACC per-array ACT peak indices (`{4,6,8,10}/{5,7,9}` vs `{4,6,8,10}/{3,5,7,9}`; zero forbidden Planck `{2,4}/{3,5}` labels); ACT 32-test Wilson-loop family correlated `p_global = 0.9960`. HiLLiPoP `100Ax100B` `1 deg` uniform acoustic injection yields `0.714192` deg even vs `0.658636` deg odd (contrast `+0.055556` deg), scoping the 2-parameter correlated null test strictly to the sharp zero-EB null (`H_0: C_ell^EB = 0`), while the 3-parameter `[t_even, t_odd, t_out]` control yields contrast `3.331e-16` deg. | `CLOSED` |
| **Priority 7 — Theorem 1 `0.5x` Circular-Complex & Exact Percival (2014)** | `N1-3`, `N1-5` | Theorem 1 circular-complex component variance factor `0.5` (`E[|C^* D|^2] = S_C S_D / N_eff`), low-band `[30,150)` RMS `0.0002937` deg, explicit `W_ABC != 0` requirement, necessity CE max error `3.334e-16`; Eskilt (2023) `S_5` acoustic rotation `+0.290434 +/- 0.071366` deg (`Z = +4.070`). Exact full-denominator Percival (2014) Eqs. 8 & 18 (`N_s=400`, `n_b=29`, `n_p=1`, `m1_den=1.005449591`, `m1=1.070255621`) yields **`1.979274875` deg** (replacing retired Wave-4 omitted-denominator `1.984660667` deg); LoLLiPoP `ell=[2,300]` Wishart pivot `T = 2.847058` (`df = 101`, `p = 0.005346`). | `CLOSED` |
| **Priority 8 — Citation Corrections & Literal Two-Track Governance** | `N1-6` | Explicitly distinguishes **Murphy et al. (2024, `arXiv:2403.00763`)** (ACT DR6 polarization-angle calibration) from **Hervias-Caimapo et al. (2024, `arXiv:2408.06214`)** (foreground dust decorrelation / cosmic birefringence). Literal Track 1 remains `KILL / NO-GO (FORMALLY RETIRED)` (`50/100`). Manifest per-file download timestamp disclosure: `manifest_has_per_file_download_timestamp = False`. | `CLOSED` |

---

## 2. Core Quantitative Results Summary (Track 2 — Conditional & Real-Data Findings)

1. **Physical Sky PSD & Calibration-Ensemble Separation (HiLLiPoP v4.2, 36 Raw FITS Rebuild):**
   - Physical PSD sky audit across `6` skies (`H1/H2/H3 x {0.00, 0.28} deg`): `0` non-PSD bins (`worst min_eig 12x12 = -1.039e-13`, `H3 min_eig 6x6 = 8.590e-06`).
   - Conditional parametric MC under frozen estimated covariance (`13000` nonlinear fits, `0` non-converged, `max_alpha_err = 2.909e-11` deg):
     - **Fixed-calibration realization ensemble (`prior_H2_fixed_alpha_ensemble`, shrinkage bias `+0.2620` deg at `beta=0.00 deg`):** `godambe_fixed` 95% coverage drops to `16.2%` (`beta=0.00 deg`) and `14.0%` (`beta=0.28 deg`), whereas `godambe_rand` achieves `96.2%` (`beta=0.00 deg`) and `96.0%` (`beta=0.28 deg`).
     - **Random-calibration ensemble (`prior_H2_wellspec`, calibration drawn fresh each realization):** `godambe_rand` 95% coverage is `94.8%` (`beta=0.00 deg`) and `93.4%` (`beta=0.28 deg`), while `godambe_fixed` under-covers at `57.2%` and `56.6%`.
   - Scope qualification: MC coverage is conditional parametric coverage under a frozen estimated covariance (not end-to-end map-to-covariance Monte Carlo), and weak-identification under-coverage in `prior_free_H3` is diagnosed rather than restored via Feldman-Cousins inversion.
2. **ACT DR6.02 Per-Array Acoustic Peak Assignment (Raw SACC):**

| ACT DR6 Array | `ell_min_cut` | Physical Peak Range | Even Peaks | Odd Peaks | `1 deg` Injection `filt5` Contrast (deg) |
|---|---:|---|---|---|---|
| `dr6_pa4_f220` | `1000.5` | `4–10` | `{4,6,8,10}` | `{5,7,9}` | `-2.220e-16` |
| `dr6_pa5_f090` | `1000.5` | `4–10` | `{4,6,8,10}` | `{5,7,9}` | `+4.441e-16` |
| `dr6_pa5_f150` | `800.5` | `3–10` | `{4,6,8,10}` | `{3,5,7,9}` | `+0.000e+00` |
| `dr6_pa6_f090` | `1000.5` | `4–10` | `{4,6,8,10}` | `{5,7,9}` | `-4.441e-16` |
| `dr6_pa6_f150` | `600.5` | `3–10` | `{4,6,8,10}` | `{3,5,7,9}` | `+0.000e+00` |

3. **Explicit Open Limitations (Retained Outside Track 2 Claims):**
   - Multi-observable Planck 2018 XI / Clark et al. (2021) observational compatibility of synthetic existence constructions `CE-1B` and `CE-2E` remains **OPEN**.
   - Official modified Hamimeche-Lewis LoLLiPoP likelihood is not re-executed; LoLLiPoP diagnostics use the public `clcov_lolEB_NPIPE.fits` EB covariance with exact Percival (2014) Eqs. 8 & 18 and Wishart pivot `T`.
   - `data/manifest.json` (`584` files, `1.2625` GiB) verifies exact bytes and SHA-256 digests (`0` mismatches) but records no per-file UTC download timestamps (`False`).

---

## 3. Raw-Leaf Invariant Audit Result

- **Overall Readiness Gate:** `PASS (ALL RAW-LEAF INVARIANTS VERIFIED)`
- **Detected Failures:**
- None (`0` raw-leaf invariant failures).

---

## 4. Complete Authoritative Wave-5 Artifact Receipts (Full 64-Hex SHA-256 & Exact Bytes)

| Artifact Path (relative to `nobel-N1-cosmic-birefringence/`) | Exact Bytes | Full 64-Hex SHA-256 | Receipt Check |
|---|---:|---|---|
| `data/manifest.json` | `285878` | `831c569599f09e526af5a71dedf1f94d6213841c5937939a7a76d3b32c15ac05` | `MATCH` |
| `seat-2/wave5_closeout.py` | `137901` | `28b935b5de7fb1af09d6f86cc1152db9bf82e1133e3bca939d3988786650e49f` | `MATCH` |
| `seat-2/wave5_closeout_results.json` | `144539` | `0ea6930afc75fa19e41a58f8370fc96590de9e082c4b27a78b4af23615c4e778` | `MATCH` |
| `seat-2/wave5_closeout_report.md` | `29100` | `d0223262a6b72ddab5b583dcf4081076101dde8c79b742e794075266910b1415` | `MATCH` |
| `seat-3/wave5_closeout.py` | `164710` | `6d1f8b01e50a50519165d72735f4b9fba48360423b5e6a7398db7cbcdb6a6b8f` | `MATCH` |
| `seat-3/wave5_closeout.json` | `169268` | `1aaa8827bfa126795be4b15963911b37582f46717fe4a2a5be60ac4939cdf67b` | `MATCH` |
| `seat-3/wave5_closeout_report.md` | `30703` | `bf161c29c6e1183a96415a94759e09fdc7872fae7e031bd2db36e768d6872a9a` | `MATCH` |
| `seat-4/wave5_redteam_closeout.py` | `90763` | `6f96e000e662433e9f772b2332194b0d1e2231b5eeaaa907c9a3ffd5498d82a4` | `MATCH` |
| `seat-4/wave5_redteam_closeout.json` | `41678` | `d7668ebfef7ca7a80f1002eac02239ae1f313fc5c7578c7c1a9ff66ca28284f2` | `MATCH` |
| `seat-4/wave5_redteam_closeout.md` | `17185` | `bb802fe68540151e6cf2b85009ecb60f0d72a8e175b22620db54bfdbc0d22bfb` | `MATCH` |
| `seat-5/wave5_verify.py` | `212623` | `6ebb2a5351f587b3dc6925ed57c9c92305cbd52c40ab1aa89b64e2dc3852be7f` | `MATCH` |
| `seat-5/wave5_verification_results.json` | `49203` | `253f2f0e5dcb6bf041af95afb20049f253de31a86f4eea4e4fafccd1ac8dda74` | `MATCH` |
| `seat-5/wave5_verification_report.md` | `15661` | `89eca0ed2dc71937d7c3bc1abfb320e12de9eb4d947fe3d5a85d7d4a2e03dbe7` | `MATCH` |
| `seat-6/spotcheck_wave5.py` | `147513` | `52553a80296082de3dce58deaf5cb73e3b77f00cf9e16a107e3bbc73b5d77ad2` | `MATCH` |
| `seat-6/spotcheck_wave5.json` | `58477` | `6aa8583f12342b713e5c6ffe2f3ff72ebcdf2e97bdbb9787b19a66accb96ba6a` | `MATCH` |
| `seat-6/wave5_final_gate_audit.md` | `51151` | `34e4308e122d6e204b14f74ed963d210b655bf4c05dea80a36df4ec1ab3f46a1` | `MATCH` |
