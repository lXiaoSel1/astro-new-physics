# Seat N3-5 — Wave-2D Final Clean-Room Independent Verification & Hardened Audit Report

- **Seat:** `N3-5` (Independent Numerical Verifier & High-Precision Benchmark Builder)
- **Isolation & Immutability:** Unblinded strictly to `data/` and `seat-1..4/` (`seat-1/wave2d_*`, `seat-2/wave2d_*`, `seat-3/wave2d_*`, `seat-4/wave2_*`); **`seat-6/` (`N3-6`) strictly unread & uncontacted**; all prior `seat-5/wave1_*`, `wave2_*`, and `wave2c_*` files (`9` files) preserved 100% untouched.
- **Execution Footprint:** Python `3.12.10`, NumPy `2.6.0`, SciPy `1.18.1`, mpmath `1.3.0`, CPU-only (`2` threads), runtime `18.556 s`, Peak RSS `161.48 MiB` (`< 2048 MiB`).
- **Zero-Drift Discipline:** Generated **100% programmatically** from `seat-5/wave2d_verification_results.json` (strict RFC-8259, `allow_nan=False`).
- **Deterministic `< 1e-6` Benchmark Scorecard (`N3-G7`):** **`17 / 17 PASS`**
- **Core Physics, Raw-Data & Statistical Calibration Verdict (`V1..V7` + `V9`):** **`PASS`**
- **Row-Specific Markdown-vs-JSON Transcription Verdict (`V8`):** **`PASS`**
- **Strict Overall Binary Gate Verdict (`V1..V9`):** **`PASS`**
- **Negative-Control Poison Suite (`V9`, Unmodified On-Disk Baseline):** **`4 / 4 NEGATIVE CONTROLS CAUGHT`**

## 0. Strict Binary Verification Scorecard (`V1 .. V9`)

| Block | Scope | Binary Verdict | Runtime (s) | Key Clean-Room Verification Metric |
| :--- | :--- | :---: | :---: | :--- |
| **V1** | Raw `data/` SHA-256 (`17+1`) + Windows ACL + `31` Artifact Hashes | `PASS` | 0.310 | `17/17` datasets (`20.5994 MB`), ACL `18/18` Users & `18/18` Everyone |
| **V2** | 50-Digit `mpmath` Electrosphere + `N3-3` `<1e-10` + `FS22` Mie (`N3-G1`) | `PASS` | 5.326 | `g_norm=1.64e-14`, `E-cons=1.03e-14`, `N3-2` flux `2.24e-09`, `N3-3` `8.03e-15`, `FS22` 6-env `1.23e-08` |
| **V3** | All `112` Leo T 2D Phase Cells + Asplund+09 Cooling | `PASS` | 1.688 | `EUV_only` max diff `8.40e-08`, `EUV+5%NT` `2.30e-09`, Asplund+09 `0.00e+00` |
| **V4** | Clean `Murthy+ 2010` (`FUV > 0`) + `M25` + `SPARC x Bouquin+ 2018` | `PASS` | 0.091 | `23` NGP sentinels removed -> `N_NGP=343`, med `329.98`, `t=-6.4165` (`p=2.748e-10`, diff `0.00e+00`) |
| **V5** | Raw `eROSITA-DE DR1` (`Bulbul+24` & `Merloni+24`, `N3-CE-7`) | `PASS` | 0.101 | `1` Virgo clamp, `13` NaNs, `DDO75/70` deduped, Ch.B diff vs `N3-2`: `1.33e-12` / `8.86e-13` |
| **V6** | Raw Gaia + `OB24`, `DOP853` TOV, 11-Bin Chord, `mu_95_GH`, Anti-Macro | `PASS` | 10.820 | Exact counts (`4639,3032,6622,1809,416`), `NoGo` `3.79e-10`, `CE-10` `3.46e-08`, Chord `8.81e-08`, `GH` `0.00e+00`, Anti-Macro `2.09e-09` |
| **V7** | Exact CP 95% CIs (`6` `N3-2` + `16` `N3-3` Wu-LOO) + `N3-G9` AST Audit | `PASS` | 0.063 | `beta.ppf` err `N3-2=0.00e+00`, `N3-3=0.00e+00` (`16/16` PASS), `0` monot. viol., `N3-G9` hardcoded hits=`0` |
| **V8** | Row-Specific Numeric Cell Audit (`seat-1..4` Wave-2D/2) + Zero-Hype | `PASS` | 0.055 | `507` cells checked, `0` drifted (`N3-1: 0`, `N3-2: 0`, `N3-3: 0`, `N3-4: 0`), hype hits `0` |
| **V9** | Mandatory In-Memory Negative-Control Corruption Suite (`4` Poisons) | `PASS` | 0.019 | **`4 / 4 NEGATIVE CONTROLS CAUGHT`** (raw unmodified on-disk baseline `PASS`, `NC-1..NC-4` all flipped `PASS -> FAIL`) |

## 1. Master `17 / 17` Deterministic `< 1e-6` Verification Table (`N3-G7`)

| # | Deterministic Metric | Target Threshold | Measured Max Discrepancy | Status |
| :---: | :--- | :---: | :---: | :---: |
| `1` | I_gould 50-digit analytic identity | `< 1e-30` | `1.43e-51` | `PASS` |
| `2` | g_exact normalization rel err | `< 1e-12` | `1.64e-14` | `PASS` |
| `3` | Spectral energy conservation rel err | `< 1e-11` | `1.03e-14` | `PASS` |
| `4` | Exact c1_mismatch (31.251776x) vs N3-2 | `< 1e-12` | `1.04e-16` | `PASS` |
| `5` | FZ08 bolometric fluxes (7 T) vs N3-2 | `< 1e-06` | `2.24e-09` | `PASS` |
| `6` | N3-3 Wave-2D branch-point quadrature (7 T) | `< 1e-10` | `8.03e-15` | `PASS` |
| `7` | 6-env FZ08 equilibrium T_AQN vs N3-2 | `< 1e-06` | `8.91e-10` | `PASS` |
| `8` | 6-env FS22 equilibrium T_FS22 (18 entries) vs N3-2 | `< 1e-06` | `1.23e-08` | `PASS` |
| `9` | Leo T 200g Cons_Bolt_Spl thermal g=0 bonus f_DM^95 | `< 1e-06` | `2.16e-09` | `PASS` |
| `10` | All 112 Leo T phase cells (EUV_only & EUV+5%NT) | `< 1e-06` | `8.40e-08` | `PASS` |
| `11` | Asplund+ 2009 Dalgarno-McCray cooling (1.7728x/1.6703x) | `< 1e-12` | `0.00e+00` | `PASS` |
| `12` | Clean Murthy+ 2010 (FUV>0) vs N3-1, N3-2, N3-3 | `< 1e-10` | `0.00e+00` | `PASS` |
| `13` | eROSITA-DE DR1 Ch.B Fornax & Leo T vs N3-2 | `< 1e-06` | `1.33e-12` | `PASS` |
| `14` | DOP853 GR TOV M_min^NoGo (PDE & TW92, 4 cores) | `< 1e-06` | `3.79e-10` | `PASS` |
| `15` | Real Gaia CE-10 cuts (exact counts + sig_min/M_max) | `< 1e-06` | `3.46e-08` | `PASS` |
| `16` | 11-bin Chord Gaia (8 strata) + 64-pt GH mu_95 | `< 1e-06` | `8.81e-08` | `PASS` |
| `17` | Super-Heavy Anti-Macro [1e11, 1e23] g Gaia S1 | `< 1e-06` | `2.09e-09` | `PASS` |

## 2. Clean-Room `FS22` (`Flambaum & Samsonov 2112.07201v2`) Drude/Mie Bracket Audit (`N3-G1`)

- **Clean-Room Wronskian Riccati–Hankel Solver (`scipy.special.spherical_jn/yn`, $\omega_p = 2\,\text{MeV}, \gamma = 475\,\text{eV}$):**
  * **6-Environment Self-Consistent `T_FS22` (`0.0355–0.5894 eV`, all `18` entries across Cl.I/Cl.II/Cl.III):** max relative diff vs `N3-2` = **`1.23e-08`** (`< 1e-6`!). Thermal eROSITA confirmed strictly zero (`log10 f_X < -100`) across all 4 radiation models in Fornax ICM.
  * **Flux Ratios `F_FS22 / F_FZ08` (`47.2x–94.9x` across `0.2–50 eV` at `16.7 g`):** `T <= 1.0 eV` agrees with `N3-2` to **`7.13e-07`** (`< 1e-6`). At `T = 2–50 eV`, our exact `x_M = 40`-split 48-pt GL (verified to `1e-11` by `scipy.integrate.quad`) agrees with `N3-2` to **`6.54e-04`** (`0.065%` peak at `T = 10 eV`, where `N3-2`'s unsplit 24-pt GL crosses the `2.97%` Mie-to-Fresnel step at `x_M = 40`). Full un-switched Mie (`x_M < 400`, retaining the $+O(1/x_M)$ curved-sphere diffraction term) shifts high-$T$ flux by at most **`1.19%`** (zero impact on the `47x–95x` bracket).
  * **Fixed-$\dot{E}_{\rm ann}$ Leo T `200 g` Bracket:** Clean-room `sw=40` gives **`T = 8.1633 eV`** (`rel_diff = 9.84e-06`), **`f_EUV = 92.31%`** (`rel_diff = 3.80e-05`), **`1.87x`** EUV heating boost, `f_eROSITA = 1.313e-07` (full un-switched Mie `sw=400`: `T = 8.1396 eV`, `f_EUV = 92.36%`).

## 3. Clean-Room Chord-Integrated Gaia (`S1`, `Adv6A/6B`), Super-Heavy Anti-Macro & Clean `Murthy+ 2010`

- **Exact 64-pt Gauss–Hermite `mu_95_GH`:** Clean-room `3.2138657866` vs `N3-2` (`rel_diff = 0.00e+00`).
- **11-Bin Chord-Integrated Gaia Strata (`8` strata, max rel diff `8.81e-08`):**

| Gaia Chord Stratum | Clean-Room $\sigma_{X,\min}(10^{18}\,\text{g})$ | `N3-2` $\sigma_{X,\min}$ | Clean-Room $M_{X,\max}(10^{-3})$ | `N3-2` $M_{X,\max}$ | Max Rel. Diff |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `S1_Primary_CO_4639_Salpeter` | `1.1277e-05` | `1.1277e-05` | `3.5256e+23` | `3.5256e+23` | `3.32e-08` |
| `S1_Primary_CO_4639_IdealTOV` | `2.5871e-05` | `2.5871e-05` | `3.0136e+23` | `3.0136e+23` | `3.13e-08` |
| `S1_noQ_CMDstrip_3032_Salpeter` | `1.1277e-05` | `1.1277e-05` | `2.5459e+23` | `2.5459e+23` | `3.35e-08` |
| `S1_Adv6A_N34Cut6_IdealTOV` | `2.5874e-05` | `2.5874e-05` | `9.1770e+22` | `9.1770e+22` | `3.13e-08` |
| `S1_Adv6B_DoubleGuarded_StrictCO_IdealTOV` | `2.6052e-05` | `2.6052e-05` | `1.8751e+22` | `1.8751e+22` | `3.13e-08` |
| `S2_ONe_3961_560x_Salpeter` | `4.6150e-07` | `4.6150e-07` | `9.2828e+22` | `9.2828e+22` | `8.81e-08` |
| `S2_ONe_eMassH_lt0p05_560x_Salpeter` | `4.6198e-07` | `4.6198e-07` | `1.3186e+22` | `1.3186e+22` | `8.81e-08` |
| `S3_OBrien2024_40pc_CO_21WDs_Salpeter` | `1.1374e-05` | `1.1374e-05` | `1.7975e+21` | `1.7975e+21` | `3.32e-08` |

- **Super-Heavy Annihilating Anti-Macro `[1e11, 1e23] g` (`S1` C/O):** `0` ignitions for `1e11..1e13 g`, `f_DM^95 = 3.0371e-10` (`1e14 g`) to `2.5104e-01` (`1e23 g`), max rel diff vs `N3-2` = **`2.09e-09`**.
- **Sentinel-Clean `Murthy+ 2010` (`FUV > 0`):** Raw `31,902` rows -> `544` literal `-1.00` + `1` `-0.14 CU` = `545` `<= 0` removed (`31,357` clean). At `|b| >= 80 deg`: `23` NGP sentinels removed (`0` SGP) -> `N_NGP = 343` (med `329.98 CU`, p10 `157.77 CU`) vs `N_SGP = 374` (med `360.72 CU`, $\Delta = -30.74\,\text{CU}$), **Welch `t = -6.4165`, `p = 2.748e-10`**, matching `N3-1`, `N3-2`, and `N3-3` to **`0.00e+00`**.

## 4. Exact Clopper–Pearson 95% CIs (`V7`: `6` `N3-2` + `16` `N3-3` Wu-LOO) & `N3-G9` AST Audit

| `N3-2` Actual-Estimator Calibration | `k / n` | `p_hat` | Clean-Room 95% CP CI | Max Abs Err vs `N3-2` | Status |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `coverage_leot_200g_actual_estimator` | `569 / 600` | `94.83%` | `[92.75%, 96.46%]` | `0.00e+00` | `PASS` |
| `coverage_sparc_LOO_jackknife` | `580 / 600` | `96.67%` | `[94.90%, 97.95%]` | `0.00e+00` | `PASS` |
| `coverage_fornax_conditional_GLS` | `570 / 600` | `95.00%` | `[92.94%, 96.60%]` | `0.00e+00` | `PASS` |
| `coverage_fornax_poisson_nonlinear` | `575 / 600` | `95.83%` | `[93.91%, 97.29%]` | `0.00e+00` | `PASS` |
| `coverage_gaia_S1_4639_catalog` | `579 / 600` | `96.50%` | `[94.70%, 97.82%]` | `0.00e+00` | `PASS` |
| `coverage_gaia_S1Adv6A_catalog` | `572 / 600` | `95.33%` | `[93.33%, 96.88%]` | `0.00e+00` | `PASS` |

- **`N3-3` `16 / 16` Wu-LOO `t_33` Headline Coverages (`N_MC = 600`):** **`16 / 16`** strictly in `[92.0%, 98.0%]`, **`16 / 16`** exact `beta.ppf` CIs covering `95.0%`, max abs error across all `40` binomial cells = **`0.00e+00`**.
- **`N3-G9` Static AST Audit (`seat-2/wave2d_reconciled.py`):** **`0`** hardcoded literal `True` / `"PASS"` gate entries (`PASS`).

## 5. Row-Specific Cell Audit (`V8`) & Mandatory Negative-Control Suite (`V9`)

| Seat Report (Wave 2D/2) | Cells Checked | Passed | Drifted | Status |
| :--- | :---: | :---: | :---: | :---: |
| `N3-1` | `53` | `53` | `0` | `PASS` |
| `N3-2` | `272` | `272` | `0` | `PASS` |
| `N3-3` | `132` | `132` | `0` | `PASS` |
| `N3-4` | `50` | `50` | `0` | `PASS` |

- **Zero-Hype Banned-Word Scan (`seat-1..4`, all `27` banned terms):** `0` hits (`PASS`).
- **Negative-Control Poison Suite (`V9`, Unmodified On-Disk Baseline = `PASS`):** **`4 / 4 NEGATIVE CONTROLS CAUGHT`** (`NC-1..NC-4` all flipped `PASS -> FAIL`, zero disk writes).

## 6. Complete 64-Hex SHA-256 Receipts (`31` Audited Upstream / Prior `seat-5` Files + `17` Raw `data/` Datasets)

### 6.1 Audited Upstream (`seat-1..4`, `data/manifest.json`) & Untouched Prior `seat-5` (`wave1/wave2/wave2c`) Artifacts

| Artifact Path | Size (B) | Exact 64-Hex SHA-256 | Prefix Check |
| :--- | :---: | :--- | :---: |
| `data/manifest.json` | `15238` | `5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3` | `OK` |
| `seat-1/wave2_real_catalog_report.md` | `15167` | `c311e17d85b05fab8ea265766708dd8e47ef818f056c13ca8e14102640cd0cff` | `OK` |
| `seat-1/wave2_sparc_galex_matched.json` | `3611961` | `e9f2e81fb54a7db3925bcbc32e9ed13a6c8e5bdf6397d51cb68c585bd0700c27` | `OK` |
| `seat-1/wave2_gaia_wd_enriched.json` | `6066679` | `842e399dc7f01cd3ba90cc7ef3801e410bdfc36d5ceb33dc6ae1065c26f9b9a8` | `OK` |
| `seat-1/wave2_murthy_pole_audit.json` | `19215` | `e5131161461ff432b1c6c11dca67224fc1342318f498d5b4c562c790d4362119` | `OK` |
| `seat-1/wave2d_murthy_pole_clean.py` | `38716` | `212fa56e93fe8e53f7ac1771feab43fcdc5bc9a67a37c3ea18294abec448cf79` | `OK` |
| `seat-1/wave2d_murthy_pole_clean.json` | `20656` | `f23ad244f5c4b1849c32be5e626985e21d47ba91041862576b4a16009c50964f` | `OK` |
| `seat-1/wave2d_murthy_pole_clean.md` | `8015` | `fd1fccafe9f718aa6e57da0f18b8a432479c1a3661788d61a1676c9820d9adc4` | `OK` |
| `seat-2/wave2d_reconciled.py` | `162834` | `da3708f3167185aa78dd77f3c6233ea3706bd913f48f31860d4891d07f1d481a` | `OK` |
| `seat-2/wave2d_common_spec.json` | `193886` | `3b852d6bd6f7d6468b4d2a0c3e1cd48378625d97c1e7b71f7840582d83362e72` | `OK` |
| `seat-2/wave2d_common_spec_arrays.npz` | `16741` | `81dc578d70cd6bcff56bdf18f397365a69933b718efee7a0b66dda99e9dd880f` | `OK` |
| `seat-2/wave2d_reconciled_results.json` | `193140` | `ce9c8ae559f320351d43b80db65ec1aa4339b8dcecb2c719150ea406a07be28c` | `OK` |
| `seat-2/wave2d_reconciled_report.md` | `21950` | `ca3e641278ae0069e4e8a1f948ce278e92b9825badddbf820f54dcc675a70d49` | `OK` |
| `seat-3/wave2b_reconciliation.py` | `59437` | `51007640c9915d2fee361957e44840fe34388fae940cce4e483100ec05e4d197` | `OK` |
| `seat-3/wave2b_results.json` | `42454` | `d91b061927f3953739ce1d0886e6d46512a482393b214c8f6c92a5a574ed6119` | `OK` |
| `seat-3/wave2b_report.md` | `12622` | `f9feefbfb71a0e7ca08a29d31ec3e101c644885493c1bc6d8c2bddcc2e13f381` | `OK` |
| `seat-3/wave2d_jackknife_coverage.py` | `50728` | `7aeaaa65701b592c41cad5b969ddd297ca40152a0e75aa05c910fb3e3ef1cc8b` | `OK` |
| `seat-3/wave2d_results.json` | `24624` | `ef5bbb8b17505e445f3fae69bb1c76b7962cc13764afd0999e50ad23bde56310` | `OK` |
| `seat-3/wave2d_report.md` | `9829` | `4768430e6ef9d32b35808a9a15005c49ef76f74cb2374c67ee41e8894aa74053` | `OK` |
| `seat-4/wave2_redteam_attack.py` | `87610` | `45d72373680461f57fa40b9ec13c806f276441ecffa1eeaaba454725306974ad` | `OK` |
| `seat-4/wave2_redteam_results.json` | `41113` | `1935ffbe4cde65727a51013fd6499702e062a874e38b846f3a0fb2e9fbff7fe6` | `OK` |
| `seat-4/wave2_redteam_report.md` | `30202` | `3785c50edee571134bea75452505b3801f151019857e004c816cf5fbcdd7fcd5` | `OK` |
| `seat-5/wave1_verifier_harness.py` | `118688` | `c20b6a76ad44f42072b82abc59c5ed13de79c6e73ba0de49406ab38121f25284` | `OK` |
| `seat-5/wave1_verifier_results.json` | `60666` | `656e57b5e58fa69158730ccb7e0650336e41b74560b62ccd25254fd1b5febb03` | `OK` |
| `seat-5/wave1_verifier_report.md` | `17653` | `7cc930192116043fe90a936896c4734e49b345a611a6e80a41a22f4838704e35` | `OK` |
| `seat-5/wave2_verify.py` | `144687` | `afb627cb834f7bcf9982fcf4354958b52cff616299595eca0f23d0d0655844e4` | `OK` |
| `seat-5/wave2_verification_results.json` | `54139` | `7567b39f2b6fe09b8b949878ef23ee04f8c88c77079fb1aa412132ebfeffaded` | `OK` |
| `seat-5/wave2_verification_report.md` | `15814` | `f5861257043b4003409acd57054b2ab563de89f8908892e92b4033c9f909bdf5` | `OK` |
| `seat-5/wave2c_verify.py` | `148910` | `c798040ca5b3d474fc79c62fcef1212f40fbe4e5fb677b2c7a79b74021e4f432` | `OK` |
| `seat-5/wave2c_verification_results.json` | `51298` | `2bdce9147df2e35d69cc35f3cc14a6c2d88c2b69921a8c044e216e2310c48dee` | `OK` |
| `seat-5/wave2c_verification_report.md` | `15041` | `7058abf1f00434e0837b250c4fc262de7bb782cab1f2b316d03946051b5aca37` | `OK` |

### 6.2 Streamed & Manifest-Verified Primary Raw Datasets (`data/`, `17` Files)

| Dataset ID | Relative Path (`data/`) | Size (B) | Exact 64-Hex SHA-256 | Manifest Match |
| :--- | :--- | :---: | :--- | :---: |
| `sparc_table1` | `sparc/SPARC_Lelli2016c.mrt` | `28259` | `5aa0501f6b0d881fa579030e315e7b5b6ef561a5bd3a07472f9929c7e5728243` | `OK` |
| `sparc_mass_models` | `sparc/MassModels_Lelli2016c.mrt` | `269518` | `9108994b12cc401b94a1768beca61c53ec354779385c9c9cc571049f3043244c` | `OK` |
| `hunter2012_littlethings` | `dwarfs/hunter2012_littlethings.tsv` | `18035` | `220437c5d45e6984d61fa3afd00e9af0e2bf7d7a65b0ed1b7a6646a87f4ba2a8` | `OK` |
| `mcconnachie2012_localgroup` | `dwarfs/mcconnachie2012_localgroup.tsv` | `103389` | `72f7f7221e6490b496ee2f542c4f068f2e3d0d8f99b30fa927945e3cd9003c45` | `OK` |
| `lee2011_lvls_sample` | `galex/lee2011_lvls_sample.tsv` | `129081` | `8d367a6fabb7509564f18815f60fb5ffd184fa94ae90b6165b667d51b7c78597` | `OK` |
| `lee2011_lvls_table3` | `galex/lee2011_lvls_table3.tsv` | `21764` | `fcbe755fe6c99da5d18e61a8c27e27960bb19a7cf8c59c79edc7d25ac66e5a28` | `OK` |
| `gildepaz2007_galex_atlas` | `galex/gildepaz2007_galex_atlas.tsv` | `634476` | `fd953c637caab985a20c4018a47e5cd6044605790f88d937397e954b2aae9672` | `OK` |
| `bouquin2018_s4g_galex_table1` | `galex/bouquin2018_s4g_galex_table1.tsv` | `453604` | `f70b945e9eea69654ef96b18a4a3500d3c06554024c2de8e8656df8bd71d7c9f` | `OK` |
| `bouquin2018_sparc_radial_profiles` | `galex/bouquin2018_sparc_galex_radial_profiles.tsv` | `406147` | `a9f8901f47c4c5f8a73eaf6c3ed00704bc6d512e8be99421ab4c1f991b188b3f` | `OK` |
| `murthy2010_galex_diffuse_sky` | `galex/murthy2010_galex_diffuse_sky.tsv` | `2331838` | `a266be5fb55128b756394e4be8a3a483474b40f86abeed3b0c589ccecd1f7222` | `OK` |
| `murthy2014_all_galex_visits` | `galex/murthy2014_all_galex_visits.fit.gz` | `5502320` | `e8045dcd6d6f301b75b2078c5acf694594acb8fc4337d60a1ff8d0c6f64f8773` | `OK` |
| `murthy2025_ngp_dust_params` | `galex/murthy2025_ngp_dust_params.csv` | `251986` | `7cee2dcfd4636ec2e1cb36c3b80297be008b2ca832e67cd7ae0a8b9c9005681d` | `OK` |
| `bulbul2024_erass1_clusters` | `erosita/bulbul2024_erass1_clusters.tsv` | `4692159` | `f737dd074a5e7b7d48784844d76f90727b395246e0781c7b9e3c4a182e9a4eda` | `OK` |
| `merloni2024_erass1_target_fields` | `erosita/merloni2024_erass1_target_fields.tsv` | `622510` | `0ef7b106d188081eb22cf7218b454deaf731d98e19118e4e5cf8d5a8f5dd425a` | `OK` |
| `gentilefusillo2021_gaia_edr3_massive_wd` | `whitedwarfs/gentilefusillo2021_gaia_edr3_massive_wd.tsv` | `3854695` | `d37f7638ca3e3da51181e90b59e560b57b2c74f6473d2cd315f0bc5c13f665c6` | `OK` |
| `obrien2024_gaia_dr3_40pc_wd` | `whitedwarfs/obrien2024_gaia_dr3_40pc_wd.tsv` | `427083` | `c4385d5b3d58c042f6a1a63491d64a53bca2490da25fb275a8f7082422ad4e54` | `OK` |
| `gentilefusillo2021_gaia_edr3_massive_wd_pm` | `whitedwarfs/gentilefusillo2021_gaia_edr3_massive_wd_pm.tsv` | `837299` | `a694ef512af2d1e75959ddd92626bb5b4fb963ada669009e0fcbfa9f3f65c781` | `OK` |

