# Seat N3-5 — Wave-2B Clean-Room Independent Verification & Hardened Audit Report

- **Seat:** `N3-5` (Independent Numerical Verifier & High-Precision Benchmark Builder)
- **Isolation & Immutability:** Unblinded strictly to `data/` and `seat-1..4/`; **`seat-6/` (`N3-6`) strictly unread & uncontacted**; all Wave-1 files (`seat-5/wave1_*`) preserved 100% untouched.
- **Execution Footprint:** Python `3.12.10`, NumPy `2.6.0`, SciPy `1.18.1`, mpmath `1.3.0`, CPU-only (`2` threads), runtime `3.636 s`, Peak RSS `163.20 MiB` (`< 2048 MiB`).
- **Zero-Drift Discipline:** Generated **programmatically** from `seat-5/wave2_verification_results.json` (strict RFC-8259, `allow_nan=False`).
- **Core Physics & Raw-Data Re-Computation Verdict (`V1..V7` + `V9`):** **`PASS`**
- **Strict Overall Binary Gate Verdict (`V1..V9` incl. Row-Specific Transcription `V8`):** **`FAIL`**
- **Negative-Control Poison Suite:** **`4 / 4 NEGATIVE CONTROLS CAUGHT`**

## 0. Strict Binary Verification Scorecard (`V1 .. V9`)

| Block | Scope | Binary Verdict | Runtime (s) | Key Clean-Room Verification Metric |
| :--- | :--- | :---: | :---: | :--- |
| **V1** | Raw `data/` SHA-256 (`17+1`) + Windows ACL + `19` Artifact Hashes | `PASS` | 0.297 | `17/17` datasets (`20.5994 MB`), ACL `18/18` Users & `18/18` Everyone |
| **V2** | 50-Digit `mpmath` Electrosphere & `N3-CE-1/2` + Leo T Bonus | `PASS` | 0.898 | `I_gould` err `1.43e-51`, flux max diff `5.66e-07`, 6-env T max diff `2.29e-07`, Fornax eROSITA zero=`True` |
| **V3** | Leo T 2D Phase Diagram (`N3-CE-3/4`) from Raw `McConnachie 2012` | `PASS` | 0.648 | `EUV+5%NT` max diff vs `N3-2`: `2.49e-06`, vs `N3-4 CE-3`: `7.01e-04` (secondary `q_dm` bug logged) |
| **V4** | Raw `Murthy+ 2010/2025` & `SPARC x Bouquin+ 2018` (`N3-CE-5/6`) | `PASS` | 0.101 | `|b|>=80` Welch `t=-8.2719` (diff `0.00e+00`), `M25` spread `161.6 CU`, `62` matched, `S_FN med=-0.0305` |
| **V5** | Raw `eROSITA-DE DR1` (`Bulbul+24` & `Merloni+24`, `N3-CE-7`) | `PASS` | 0.110 | `1` Virgo `1e16` clamp, `13` `z<0.02` NaNs, `DDO75/70` `22/22` & `19/19`, `0` East, Ch.B diff vs `N3-2`: `6.05e-05` / `3.02e-05` |
| **V6** | Raw Gaia eDR3 (`8,600`+PM) & `OB24` (`1,078`) + Clean GR TOV (`N3-CE-8..10`) | `PASS` | 1.389 | `4,639` C/O (`0` Q-flag vs `43.83%` in `1.08–1.23`), `10858.2 Gyr` (`514.6x SS20`), `CE-10` diff `7.88e-03` |
| **V7** | Exact Clopper–Pearson 95% CIs (`N_MC=600`) & `T_det`/`T_excl` Guards | `PASS` | 0.002 | `beta.ppf` max abs err `0.00e+00`, monotonicity violations `0`, Fornax `A_NT` diff `0.00e+00` |
| **V8** | Row-Specific Numeric Cell Audit (`seat-1..4`) + Zero-Hype Scan | `FAIL` | 0.055 | `339` cells checked, `12` drifted (`N3-1: 0`, `N3-2: 12`, `N3-3: 0`, `N3-4: 0`), hype hits `0` |
| **V9** | Mandatory In-Memory Negative-Control Corruption Suite (`4` Poisons) | `PASS` | 0.013 | **`4 / 4 NEGATIVE CONTROLS CAUGHT`** (`NC-1..NC-4` all flipped `PASS -> FAIL`) |

## 1. Clean-Room Physics Verification (`V2` Microphysics & `V3` Leo T 2D Phase Diagram)

- **50-Digit `mpmath` Spectral Integrals:** `I_gould = (25/6)(44 - 3 pi^2) = 59.963278319716` (quad rel err `1.43e-51`), `I_FZ08_round = 60.0`, `I_pw_exact = 62.168476010625`, `I_bolt_exact = 74.635532333439`.
- **Exact `c1_rad == c1_plasma` Identity:** `(c1_FZ/c1_Bolt)^(3/2) = 31.251776384195224811709748876` (rel diff vs `N3-2` JSON `1.04e-16`); clean-room `S_pl(r)` integral err `1.55e-16`; spectral energy conservation `1.03e-14`.
- **Cross-Seat Agreement:** Flux audit max rel diff vs `N3-2`: `5.66e-07`, vs `N3-3`: `1.86e-05`; 6-environment equilibrium $T_{\rm AQN}$ max rel diff vs `N3-2`: `2.29e-07`. Thermal eROSITA in Fornax ICM confirmed strictly zero across all closures.
- **Bonus Finding Verified (`Cons_Bolt_Spl + Closure I` Leo T WNM `200 g`):** Clean-room $T_{\rm AQN} = 76.5809\,\text{eV}$ (`rel_diff = 2.82e-09`), $f_{\rm eROSITA} = 0.188915$ (`18.89%`; `Cons_FZ_Spl`: `92.09 eV`, `73.06%`), purely thermal (`g=0`) eROSITA-DE bound $f_{\rm DM}^{95\%} = 2.3353e-06$ vs `N3-2` `2.3352e-06` (`rel_diff = 3.39e-05`).
- **Leo T 2D Phase Diagram (`V3`):** Raw `McConnachie 2012` Leo T verified (`D=417.0 kpc, sigHI=6.9 km/s, [Fe/H]=-1.99`). Max rel diff on `EUV+5%NT` vs `N3-2`: `2.49e-06`; vs `N3-4 CE-3`: `7.01e-04`; vs `N3-3` $T$: `2.73e-05`.
- **Secondary Code Catch on `N3-2` `leot_cooling_dalgarno_mccray()`:** Primary `N3-2` tables use canonical `q_n34` (`6.06e-29` / `2.39e-28`, verified above), but secondary `leot_cooling_dalgarno_mccray()` omits solar O/H & Fe/H abundance prefactors in `lam_OI`/`lam_FeII`, yielding JSON ratios `25.56x` / `11.22x` instead of `1.44x / 1.48x` stated in `seat-2/wave2b_reconciled_report.md` line 80.

## 2. Clean-Room Raw-Catalog Re-Computation (`V4` GALEX, `V5` eROSITA, `V6` Gaia WDs, `V7` Coverage)

- **`V4` Raw `Murthy+ 2010` (`31902` rows) & `Murthy 2025` (`5992` rows):** `|b|>=80` NGP (`366`, med `322.15 CU`) vs SGP (`374`, med `360.72 CU`), $\Delta = -38.57\,\text{CU}$, Welch `t = -8.2719` (`p = 8.36e-16`, exact match to `N3-1` to `0.00e+00`). `Murthy 2025` `1-sigma` box: `165` rows (`delta_S = 73.51 CU`); physical dust grid (`1673` rows at `tau=0.12`): `p10/med/p90 = 54.8 / 110.9 / 216.4 CU` (spread `161.6 CU`).
- **`V4` Raw `SPARC` (`175` gal, `3391` RC rows) x `Bouquin+ 2018` (`2704` rows, `62` matched):** Across `30` gas-rich dwarfs with `>=5` outer (`r > R_d`) bins, median `S_FN = -0.0305 < 0`, while `33.3%` redden outward (`23.3% > +2 sigma`).
- **`V5` Raw `Bulbul+ 2024` (`12247` clusters) & `Merloni+ 2024` (`888` rows):** Confirmed exact `1` Virgo clamp (`1eRASS J123049.2+122332`, `M500 = 1.00e+16 M_sun`) excluded, `13` `z<0.02` NaNs excluded, `53` physical rich clusters & `10441` clean clusters retained, Fornax `M500 = 5.43e+13 M_sun`, `L500 = 6.173e+42 erg/s`. Deduplication confirmed: `DDO 75 subset of Sextans A` (`22/22` shared), `DDO 70 subset of Sextans B` (`19/19` shared), `0` Eastern dwarfs. Channel B reconciliation matches `N3-2` to `6.05e-05` (Fornax `8.152e+06`) and `3.02e-05` (Leo T `9.366e+07`).
- **`V6` Raw Gaia eDR3 (`8600` + PM exact 1-to-1 join, `0` NaNs) & `OB24` (`1078`):** Canonical C/O `[0.95, 1.05)` = `4639` (`0` physical Q-branch flags vs `1076/2455 = 43.83%` in `1.08–1.23 M_sun`; `3032` if CMD strip excised). Clean-room `OB24` cooling-age exposure = `10858.23 Gyr` (`514.6x` `SS20`, rel diff vs `N3-2` `1.68e-16`). Clean-room GR TOV + Salpeter vs Ideal shift at `1.38 M_sun`: `7.56x`. `M_min^NoGo` (`1.05 M_sun`: `6.442e+07 g` PDE vs `1.724e+09 g` TW92, ratio `26.76x`, `560x` O/Ne) matches `N3-2` within `1.99e-04` (solver discretization diff RK45 vs DOP853); `CE-10` cuts (`S1`, `S1-noQ-CMD`, `S2-ONe 560x`, `S1-Adv6A` `1,811`, `S1-Adv6B` `417`) match `N3-2` within `7.88e-03`.

### Exact Clopper–Pearson 95% CIs (`V7`, `scipy.stats.beta.ppf`, Exact Denominator `n = 600`)

| `N3-2` Calibration | `k / n` | `p_hat` | Clean-Room 95% CP CI | Max Abs Err vs `N3-2` JSON | In `[92%, 98%]` & Covers `95%` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `coverage_leot_200g` | `562 / 600` | `93.67%` | `[91.41%, 95.48%]` | `0.00e+00` | `PASS` |
| `coverage_fornax` | `570 / 600` | `95.00%` | `[92.94%, 96.60%]` | `0.00e+00` | `PASS` |
| `coverage_gaia_S1` | `567 / 600` | `94.50%` | `[92.36%, 96.18%]` | `0.00e+00` | `PASS` |
| `coverage_gaia_S1Adv` | `568 / 600` | `94.67%` | `[92.55%, 96.32%]` | `0.00e+00` | `PASS` |

## 3. Row-Specific Markdown-vs-JSON Cell Audit (`V8`, Zero Substring Grep, Zero Fallbacks)

| Seat Report | Cells Checked | Passed | Drifted | Status |
| :--- | :---: | :---: | :---: | :---: |
| `N3-1` | `14` | `14` | `0` | `PASS` |
| `N3-2` | `203` | `191` | `12` | `FAIL` |
| `N3-3` | `72` | `72` | `0` | `PASS` |
| `N3-4` | `50` | `50` | `0` | `PASS` |

### Exact Drifted Cells Requiring Surgical Repair Before `N3-6` Unblinding

| Seat | Exact Report Location | Markdown Value | Authoritative JSON Value | Rel. Diff | Tol |
| :---: | :--- | :---: | :---: | :---: | :---: |
| `N3-2` | `Header:npz_array_count` | `32` | `45` | `28.89%` | `0.00%` |
| `N3-2` | `Sec2.1:DM_mult_base` | `1.44` | `25.559` | `94.37%` | `1.50%` |
| `N3-2` | `Sec2.1:DM_mult_blana` | `1.48` | `11.224` | `86.81%` | `1.50%` |
| `N3-2` | `Sec4.3:mu_95_nuisance_marginalized` | `3.299` | `3.21011` | `2.77%` | `0.50%` |
| `N3-2` | `T1.3[LeoT_WNM_ConsBolt]:f_eROSITA_pct` | `19.1` | `18.8916` | `1.10%` | `0.60%` |
| `N3-2` | `T1.3[LeoT_WNM_ConsFZ]:f_eROSITA_pct` | `72.4` | `73.0618` | `0.91%` | `0.60%` |
| `N3-2` | `T2.1[M=200.0,f=0.03,Extreme_Blana2024__Unsupp_FZ]:EUV` | `0.000114` | `7.46631e-05` | `52.69%` | `1.50%` |
| `N3-2` | `T2.1[M=200.0,f=0.03,Extreme_Blana2024__Unsupp_FZ]:EUV5NT` | `4.65e-05` | `2.92662e-05` | `58.89%` | `1.50%` |
| `N3-2` | `T2.1[M=200.0,f=0.03,Extreme_Blana2024__Cons_Bolt_Spl]:EUV` | `4.94e-06` | `5.52872e-06` | `10.65%` | `1.50%` |
| `N3-2` | `T2.1[M=200.0,f=0.03,Extreme_Blana2024__Cons_Bolt_Spl]:EUV5NT` | `3.78e-06` | `4.14175e-06` | `8.73%` | `1.50%` |
| `N3-2` | `T4.1[1.25_Msun_ONe_or_merger]:Sigma_center` | `2.14e+16` | `2.13132e+16` | `0.41%` | `0.40%` |
| `N3-2` | `T4.1[1.33_Msun_ONe_or_merger]:Sigma_center` | `4.22e+16` | `4.1989e+16` | `0.50%` | `0.40%` |

- **Zero-Hype Banned-Word Scan (`seat-1..4`):** `0` hits (`PASS`).

## 4. Mandatory In-Memory Negative-Control Corruption Suite (`V9`)

- **Clean Baseline Evaluation:** `PASS`
- **Suite Result:** **`4 / 4 NEGATIVE CONTROLS CAUGHT`**

| Control ID | Deliberate In-Memory Poison (Zero Disk Writes) | Gate Flipped to `FAIL`? | Caught |
| :---: | :--- | :---: | :---: |
| `NC_1` | Corrupt `coverage_leot_200g` to `k=0, p_hat=0.0%` | `gate_coverage = False` | `YES (CAUGHT)` |
| `NC_2` | Corrupt `leot_closureI_consBoltSpl_pure_thermal_g0_fDM95 = 888.0` in JSON only | `gate_row_transcription = False` | `YES (CAUGHT)` |
| `NC_3` | Re-inject Bulbul+24 Virgo `1e16` clamp (`excluded=0`) + `31.25x` `c1` mismatch | `gate_physics_hygiene = False` | `YES (CAUGHT)` |
| `NC_4` | Delete required `pre_audit_summary.coverage_fornax` JSON key | `gate_schema = False` | `YES (CAUGHT)` |

## 5. Complete 64-Hex SHA-256 Receipts (`19` Audited Upstream & Wave-1 Files + `17` Raw `data/` Datasets)

### 5.1 Audited Upstream (`seat-1..4`, `data/manifest.json`) & Untouched Wave-1 (`seat-5`) Artifacts

| Artifact Path | Size (B) | Exact 64-Hex SHA-256 | Prefix Check |
| :--- | :---: | :--- | :---: |
| `data/manifest.json` | `15238` | `5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3` | `OK` |
| `seat-1/wave2_real_catalog_report.md` | `15167` | `c311e17d85b05fab8ea265766708dd8e47ef818f056c13ca8e14102640cd0cff` | `OK` |
| `seat-1/wave2_sparc_galex_matched.json` | `3611961` | `e9f2e81fb54a7db3925bcbc32e9ed13a6c8e5bdf6397d51cb68c585bd0700c27` | `OK` |
| `seat-1/wave2_gaia_wd_enriched.json` | `6066679` | `842e399dc7f01cd3ba90cc7ef3801e410bdfc36d5ceb33dc6ae1065c26f9b9a8` | `OK` |
| `seat-1/wave2_murthy_pole_audit.json` | `19215` | `e5131161461ff432b1c6c11dca67224fc1342318f498d5b4c562c790d4362119` | `OK` |
| `seat-2/wave2b_reconciled.py` | `94845` | `d88b83c06403e52fc99e6137e2d1a05e637fcce1887760b0404ba637f4a930f2` | `OK` |
| `seat-2/wave2b_common_spec.json` | `159987` | `e01ff8e036869ac1b4fda81db8d4f707a9a8eda158e6f33d45034b64f72b0121` | `OK` |
| `seat-2/wave2b_common_spec_arrays.npz` | `15551` | `f2d838b1c2f63e8c84b34044b9b5414fa63771c9bac80469545770c2e713a4fb` | `OK` |
| `seat-2/wave2b_reconciled_results.json` | `158945` | `8c3d2a156ed20339cc9e0027f51836672ced3f6fe6e0d93697e9d7b1a3d9ddcc` | `OK` |
| `seat-2/wave2b_reconciled_report.md` | `33364` | `53f73656343f557b17601616536f19bcea6b2d6cc5afd9be864f4624c7606d7d` | `OK` |
| `seat-3/wave2b_reconciliation.py` | `59437` | `51007640c9915d2fee361957e44840fe34388fae940cce4e483100ec05e4d197` | `OK` |
| `seat-3/wave2b_results.json` | `42454` | `d91b061927f3953739ce1d0886e6d46512a482393b214c8f6c92a5a574ed6119` | `OK` |
| `seat-3/wave2b_report.md` | `12622` | `f9feefbfb71a0e7ca08a29d31ec3e101c644885493c1bc6d8c2bddcc2e13f381` | `OK` |
| `seat-4/wave2_redteam_attack.py` | `87610` | `45d72373680461f57fa40b9ec13c806f276441ecffa1eeaaba454725306974ad` | `OK` |
| `seat-4/wave2_redteam_results.json` | `41113` | `1935ffbe4cde65727a51013fd6499702e062a874e38b846f3a0fb2e9fbff7fe6` | `OK` |
| `seat-4/wave2_redteam_report.md` | `30202` | `3785c50edee571134bea75452505b3801f151019857e004c816cf5fbcdd7fcd5` | `OK` |
| `seat-5/wave1_verifier_harness.py` | `118688` | `c20b6a76ad44f42072b82abc59c5ed13de79c6e73ba0de49406ab38121f25284` | `OK` |
| `seat-5/wave1_verifier_results.json` | `60666` | `656e57b5e58fa69158730ccb7e0650336e41b74560b62ccd25254fd1b5febb03` | `OK` |
| `seat-5/wave1_verifier_report.md` | `17653` | `7cc930192116043fe90a936896c4734e49b345a611a6e80a41a22f4838704e35` | `OK` |

### 5.2 Streamed & Manifest-Verified Primary Raw Datasets (`data/`, `17` Files)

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

