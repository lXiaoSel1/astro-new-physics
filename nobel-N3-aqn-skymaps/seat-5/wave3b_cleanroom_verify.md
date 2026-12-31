# Seat N3-5 (Clean-Room Independent Verifier) — Wave-3B Verification Report

- **Verdict:** **`ALL_VERIFIED`** (`5/5` Suites Passed; `6/6` Adversarial In-Memory Negative Controls Caught)
- **UTC Timestamp:** `2026-12-31T05:33:05Z` | **Runtime:** `177.86 s` | **Peak RSS:** `215.7 MB` | **CPU Threads:** `2` (ZERO GPU)
- **Clean-Room Provenance:** `Suites V1..V4` execute 100% standalone from scratch reading ONLY raw `data/` files (`17/17` SHA-256 verified against `data/manifest.json`) and frozen read-only `seat-2/3/4` artifacts; `seat-6/` strictly unread; all `12/12` prior `seat-5/` files cryptographically untouched.
- **Programmatic Rendering & JSON Receipt:** Rendered 100% programmatically from `seat-5/wave3b_cleanroom_verify.json` (strict RFC-8259, zero NaN/Inf/duplicate keys, SHA-256 `c17188a5e055c68574f4eff6a557d78263fe318d776c6c2c841943469f065bad`).

---

## 0. Master Verification Scorecard (`V1..V5`)

| Suite | Status | Key Independently Verified Quantitative Receipts |
| :--- | :---: | :--- |
| **V1: Crypto, RFC-8259, Zero-Hype, AST & Zero-Drift** | **`PASS`** | `6/6` targets SHA-256 exact; `17/17` raw `data/` exact; `12/12` prior `seat-5` untouched; `0` hype hits; `0` AST violations; `157` (`N3-2`) + `305` (`N3-3`) parsed cells, `0` drift |
| **V2: 60-Digit BH Mie, Fixed `-i*zeta`, E-Cons, Leo T & Bandpass** | **`PASS`** | `m=15+15i,x=3`: `N3-3` err `1.20e-16`; `x=0.01`: `N3-2` err `1.96e-16`, `N3-3` err `1.795e-05` (diagnosed; `<2e-11` in FUV); `FZ08` E-cons `1.12e-14`; `FS22` E-cons `2.25e-13`; Leo T `T=2.2250 eV` (`863.36x` drop); Sommer `0.02513782`; GALEX `1 CU -> 1.000000000000` |
| **V3: Raw Catalogs, GR TOV, `KILL-1..3`, 40-Bin Chord & Poles** | **`PASS`** | `1.05 M_sun` TOV err `0.00e+00`; `KILL-1` `1e7` `P_rad/P_deg = 2.73/5.32` (`+pairs 6.52/12.95` -> INVALID); `KILL-2` err `7.38e-07`; `KILL-3` OB24 err `1.22e-04`; Q-branch `1076/2455`; 40-bin err `7.92e-05`; Picker `39.196 Gyr`; `Murthy10/25` `N3-2==N3-3` = `True` |
| **V4: Clean-Room `SPARC x GALEX` Wu LOO & Fresh-Seed MC** | **`PASS`** | `62` matched / `34` dwarfs; `FZ08(200g)=6.2108e-04` (err `2.54e-08`); `FS22(200g)=0.2470` (err `1.86e-06`); fresh seed `2026123199` `N_MC=2000` FPR/cov = `True/True`; `111` CP CIs err `0.00e+00` |
| **V5: Adversarial & Codex-5.2 In-Memory Negative Controls** | **`PASS`** | **`6/6` CAUGHT** (`+i*zeta`, `442/268`, omitted Sommer factor, OB24 column mixup, `N3-2` & `N3-3` dynamic renderer mutation) |

---

## 1. Suite V1 — Cryptographic, Schema, AST & Parsed-Cell Zero-Drift Audit

- **Pinned 6 Wave-3B Targets:** All 6 SHA-256 digests match Orchestrator pinned hashes (`True`).
- **Raw Data & Prior Seat-5 Immutability:** `17/17` primary raw datasets verified against `data/manifest.json` (`5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3`); `12/12` prior `seat-5/` artifacts cryptographically unchanged.
- **RFC-8259, Zero-Hype & AST Standalone Gates:** Strict JSON (no NaN/Inf/duplicate keys) = `True`; banned-term scan hits = `0` (`N3-2`) and `0` (`N3-3`); AST zero cross-seat/old-wave imports & zero hardcoded literal pass flags = `True` (`N3-2`) and `True` (`N3-3`).
- **Parsed-Cell Row-Specific Zero-Drift Audit:** `N3-2` (`5` tables, `157` cells -> `0` mismatches); `N3-3` (`5` tables, `305` cells -> `0` mismatches).

---

## 2. Suite V2 — Independent Microphysics & Full Complex-Index Mie Verification

- **Codex Round-1 `#2` Sign-Bug Closure (`-i*zeta*xi_l'`):** At `m = 15 + 15i, x = 3.0`, 60-digit `mpmath` exact Bohren-Huffman gives **`0.231324965789125`**; our float64 full complex BH gives `0.231324965789125`; `N3-3` matches to **`1.20e-16`**; fixed `-i*zeta` impedance gives `0.231242274425286` vs buggy `+i*zeta` `0.240004168980997`.
- **Precision Diagnostic Finding on `N3-3` `Q_abs(x=0.01, 16.7 g)`:** 60-digit `mpmath` exact BH gives **`4.329067562606e-06`**. `N3-2` matches to **`1.96e-16`** across all 7 `x_M in [0.01, 400]` (max full rel err `2.90e-13`, max fixed-impedance vs full `2.27e-08`). `N3-3` reports `4.328989868423e-06`, a genuine **`1.795e-05` (`0.0018%`)** numerical residual caused by initializing downward recurrence `D_{lmax+40} = -1j` at `lstart = 61 << |m*x| = 9,799` where contraction is `~0.996/step`; in the GALEX FUV band (`x_M ~ 20`), this decays to `< 2e-11` and has **zero impact** on any `SPARC x GALEX` bound.
- **50-Digit Integrals, Conservation & Leo T Collapse:** `I_Gould = 59.963278319716` (err `2.37e-16`), `I_pw = 62.168476010625` (err `1.07e-14`), `Sommer+ 24 f_X = 0.025137821660` (err `5.52e-16`); max `FS22/FZ` ratio rel diff across `0.2–50 eV` = `8.06e-09`; `N3-3` `200 g` `FS22` flux rel diff = `4.08e-08`; Leo T `200 g` self-consistent `FS22` `T = 2.224976 eV` (err `1.25e-10`), `L_EUV` suppression = `863.36x` (err `5.24e-10`).
- **Unit-Normalized GALEX FUV Bandpass:** Clean-room 64-pt quadrature gives flat `1 CU -> 1.000000000000` (`box268`, `lam_eff = 1528.000 A`) and `1.000000000000` (`morrissey07`, `lam_eff = 1536.602 A`).

| `x_M` (`16.7 g`) | Clean-Room Full BH `Q_abs` | Clean-Room Fixed `-i*zeta` | `N3-2` Full BH Rel. Err | Imp. vs Full |
| :---: | :---: | :---: | :---: | :---: |
| `0.01` | `4.3290675626e-06` | `4.3290676077e-06` | `0.00e+00` | `1.04e-08` |
| `0.10` | `1.3717752428e-05` | `1.3717752442e-05` | `0.00e+00` | `1.02e-09` |
| `1.00` | `7.2972986632e-05` | `7.2972986631e-05` | `0.00e+00` | `1.34e-11` |
| `10.00` | `1.3430123303e-04` | `1.3430123300e-04` | `0.00e+00` | `2.20e-10` |
| `40.00` | `2.4141766994e-04` | `2.4141766971e-04` | `4.49e-16` | `9.65e-10` |
| `100.00` | `3.5516816750e-04` | `3.5516816647e-04` | `1.30e-14` | `2.89e-09` |
| `400.00` | `5.4827095693e-04` | `5.4827094450e-04` | `2.90e-13` | `2.27e-08` |

---

## 3. Suite V3 — Independent Real-Catalog & White-Dwarf Rebuild

- **Mass-Matched Salpeter GR TOV (`DOP853`):** `1.050000 M_sun`: `rho_c = 4.855190e+07 g/cm^3`, `Sigma_c = 8.312906e+15 g/cm^2`, `M_min_cond (Fedderke, f_dep=0.58) = 3.31560e+07 g` (max rel err across all 4 masses `1.05–1.33 M_sun` vs `N3-2`: **`0.00e+00`**; vs `N3-4` `1.05 M_sun` `rho_c`: `8.55e-09`).
- **`KILL-1` Charge-Neutral Fermi-Dirac $e^+e^-$ & `1e9` `Nr=44` Sweep:** At `1e7 g/cm^3`: `P_rad/P_deg = 2.7278` (`5.5 GK`) / `5.3212` (`6.5 GK`), with exact charge-neutral pairs `6.5250` / `12.9479` (max rel err vs `N3-2`: `2.61e-09` -> **ISOCHORIC INVALID** confirmed!). Independent higher-resolution `Nr = 44` cylindrical PDE at `1e9 g/cm^3` reproduces the `O/Ne / C/O` sweep `1937.0x -> 1.05x` across `4.5–10.0 GK` (max `Nr=44` vs `Nr=32` mesh diff `2.67e-03`).
- **`KILL-2` Exact `1.050000 M_sun` Crust-Drag Counterexamples (`DOP853`):** `1e4 g` (`0.5*rho_c`): `v_entry = 22.619 km/s`, `0.7505x < 1` (`l_stop = 108.47 m`, ignites=`False`); `1e4 g` (`0.9*rho_c`): `6.176x` (ignites=`True`); `1e6 g` (`0.5*rho_c`): `v_entry = 48.892 km/s`, `16.381x` (ignites=`True`). Max rel err vs `N3-2`: **`7.38e-07`**.
- **`KILL-3` Column-Consistent `OB24`, `GF21`, 40-Bin Chord, `Picker+ 26` & Adaptive Anti-Macro:** `WDJ072251.38-304234.38` (`Massc=1.014, Agec=9.01`): `2.15938e-05 cm^2` (vs mixed `Mass=0.950`: `1.10899e-04`, `5.136x` shift); `WDJ131924.74-214754.87` (`Massc=0.987, Agec=6.33`): `4.39150e-05 cm^2` (Tier-A max err `1.22e-04`). Raw `GF21`: Q-branch `1076/2455` (`43.8289%`), nominal C/O `4639` (`10858.231 Gyr`), strict H-CO `305`. 40-bin chord (`mu_95 = 3.213866`): `8.27633e-06 cm^2`, `3.51491e+23 g` (max err `7.92e-05`). `Picker+ 26` Table I exact sum = `39.196 Gyr`. Adaptive `DOP853` anti-Macro at `3e13 g`: `N_exp = 1.1175e+10`, `f_DM^95 = 2.8761e-10` (max err `1.14e-02`).
- **Cross-Seat Aligned `Murthy+ 2010/2025` & `eROSITA-DE DR1`:** Raw `Murthy+ 2010` (`FUV > 0`): `343/374`, `6.3123 sigma` -> 12-sector `t = -2.8491` (`p = 0.01103`). All 3 `Murthy 2025` boxes (`1673 -> 161.64 CU`, `441 -> 60.93 CU`, `165 -> 30.92 / 73.51 CU`) match BOTH `N3-2` and `N3-3` (`match = True`). Raw `Bulbul+ 2024`: `12247` rows, `1` Virgo `1e16`, `13` `z<0.02` NaNs, `10441` clean; `Merloni+ 2024` Leo T `N(<3') = 0`.

---

## 4. Suite V4 — Clean-Room `SPARC x GALEX` Design-Weighted Wu LOO & Fresh-Seed Calibration

- **Exact Raw Sample & Deterministic Wu LOO Bounds (`200 g, F_anti = 0.6`):** Raw `SPARC x Bouquin+ 2018` yields `62` matched (`>=8` bins) and `34` dwarfs:
  - `Closure_I_FZ08_unsupp (200 g)`: clean `6.210794e-04` vs `N3-3` `6.210794e-04` (rel err **`2.54e-08`**; `Morrissey+07` err `9.94e-07`).
  - `Closure_I_FS22_repaired_c1FZ (200 g)`: clean `0.247041` vs `N3-3` `0.247042` (rel err **`1.86e-06`**; `Morrissey+07` err `5.49e-06`; at `f_ion = 0.01`, clean = `2.7518 > 1`, err `2.45e-06`, independently confirming `FS22` fragility!).
  - `Closure_I_FZ08_consBolt (200 g)`: clean `3.5591` (err `5.60e-07`).
- **Independent Fresh-Seed Calibration (`seed = 2026123199`, `N_MC = 2000`) & Clopper-Pearson Audit:** All `111` Clopper-Pearson 95% CIs across `N3-2` and `N3-3` match exact `scipy.stats.beta.ppf` to **`0.00e+00`**.

| Model & Noise Regime (`Fresh Seed = 2026123199, N_MC = 2000`) | `G_eff_var` | Null 1s FPR (95% CP CI) | `U_pub` Boundary Coverage (95% CP CI) |
| :--- | :---: | :---: | :---: |
| `Cl1_FZ08_unsupp_200g__C_infl_empirical` | `7.87` | `96/2000` (`4.80%`, `[3.91%, 5.83%]`) | `1927/2000` (`96.35%`, `[95.43%, 97.13%]`) |
| `Cl1_FZ08_unsupp_200g__C_longcorr_stress` | `7.58` | `82/2000` (`4.10%`, `[3.27%, 5.06%]`) | `1912/2000` (`95.60%`, `[94.61%, 96.46%]`) |
| `Cl1_FS22_c1FZ_200g__C_infl_empirical` | `12.96` | `92/2000` (`4.60%`, `[3.72%, 5.61%]`) | `1915/2000` (`95.75%`, `[94.77%, 96.59%]`) |
| `Cl1_FS22_c1FZ_200g__C_longcorr_stress` | `13.61` | `92/2000` (`4.60%`, `[3.72%, 5.61%]`) | `1899/2000` (`94.95%`, `[93.90%, 95.87%]`) |

---

## 5. Suite V5 — Adversarial & Codex-5.2 In-Memory Negative Controls (`6/6 CAUGHT`)

| Negative Control Probe (Strictly In-Memory, Zero Disk Writes) | Quantified Corruption Signal | Caught? |
| :--- | :--- | :---: |
| `NC-1`: Wrong Mie magnetic sign (`+i*zeta`) at `m=15+15i, x=3` | `Q_buggy = 0.240004` vs `0.231325` (`rel_err = 3.752e-02`) | **`True`** |
| `NC-2`: Wrong `442 A / 268 A` GALEX FUV bandpass | Flat `1 CU -> 1.649254` (`err = 0.649254`) | **`True`** |
| `NC-3`: Omitted `x^(1/3)/Gamma(4/3)` Sommer factor | Naive exp = `0.067157` vs `0.025138` (`2.6716x`) | **`True`** |
| `NC-4`: `OB24` `Mass` (`0.950`) vs `Agec` (`9.01`) column mixup | `sig_mixed = 1.1090e-04` vs `2.1594e-05` (`5.136x`) | **`True`** |
| `NC-5`: In-memory JSON mutation into `N3-2` `render_wave3b_report` | `M1 -> FAIL`, injected `0.77777777` & `9.87654e+09`, parsed-cell drift caught `4` mismatches | **`True`** |
| `NC-6`: In-memory JSON mutation into `N3-3` `generate_wave3b_report` | `KILL-6 -> FAIL`, `51.23%`, `FZ08 surv -> False`, `7.777`, parsed-cell drift caught `3` mismatches | **`True`** |

---

## 6. Cryptographic SHA-256 Verification Receipts

| Audited Target Artifact | Exact 64-Hex SHA-256 | Match? |
| :--- | :--- | :---: |
| `seat-2/wave3b_aqn_rebuild.py` | `d202405171975c9c8e6a40b5650d6da2411adb7ff36d0adbbda6059deb97f14e` | **`True`** |
| `seat-2/wave3b_aqn_results.json` | `305a72134d48662a76e18644d43fba071f0ceacce1b12150340369d72014fd9f` | **`True`** |
| `seat-2/wave3b_aqn_report.md` | `7b0d8afd36fdbc78e4a44dd11edf6469bee90cee2f390d9af8d914509fc00850` | **`True`** |
| `seat-3/wave3b_sparc_galex_rebuild.py` | `7924a85abb60af376f59fb1189e1f9698765a5befddd8c5afc82eff8eee4cd82` | **`True`** |
| `seat-3/wave3b_sparc_galex_results.json` | `0ea5497eb0fc5a80e823509b13610a15262a4ee6086b8f23c728d1022bc071ae` | **`True`** |
| `seat-3/wave3b_sparc_galex_report.md` | `b6a35c979c943ff1e4b16a7c3a6791a42a7350ba3c7a58544d0af28fc674c162` | **`True`** |
| `seat-5/wave3b_cleanroom_verify.json` | `c17188a5e055c68574f4eff6a557d78263fe318d776c6c2c841943469f065bad` | **`True`** |

