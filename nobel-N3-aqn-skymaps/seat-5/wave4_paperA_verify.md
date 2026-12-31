# Seat N3-5 (Clean-Room Independent Verifier) — Wave-4 Paper A Verification Report

- **Overall Verdict:** **`ALL_VERIFIED`** (`5/5` Suites Passed; `10/10` Codex-Grade Semantic Negative Controls Caught)
- **Paper A Target (JCAP):** *Electrosphere Emission and Capture-Model Dependence of Antiquark-Nugget Constraints from Ultraviolet Observations of Nearby Dwarf Galaxies*
- **Execution & Hardware:** UTC `2026-12-31T07:45:58Z` | Runtime `33.96 s` | Peak RSS `207.1 MB` | CPU-only `2` threads (ZERO GPU)
- **Isolation & Portability:** 100% standalone relative-path verifier (`0` cross-seat imports, `0` hardcoded drive letters, `seat-6/` strictly unread, `15/15` prior `seat-5/` files cryptographically untouched before & after run).
- **Programmatic Rendering & JSON SHA-256:** Rendered 100% programmatically from `seat-5/wave4_paperA_verify.json` (strict RFC-8259, zero NaN/Inf/duplicate keys, SHA-256 `c071336f2108d0e07e0092fe0651e655b4871389f74f18918fa16ae505598d11`).

---

## 0. Master Verification Matrix (`W1..W5`)

| Suite | Status | Independently Verified Quantitative Receipts |
| :--- | :---: | :--- |
| **W1: Crypto, Manifest (`17/17`), RFC-8259 & AST** | **`PASS`** | `6/6` Paper A artifacts exact SHA-256 & byte counts; `17/17` raw datasets (`20584163` B); `15/15` prior `seat-5` untouched; strict RFC-8259; `0` AST/path/import violations |
| **W2: Semantic, Derived-Identity & Strict Rel-Tol MD Audit** | **`PASS`** | `3604` semantic/identity checks passed (`0` errors); `318` strict-int binomial + CP blocks; `64` exact Wu estimator identities; `635` MD tokens verified with strict half-ULP + `rel_tol <= 1e-3` (ZERO loose `abs_tol`, max rel err `4.27e-04`); `0` WD/eROSITA/hype leaks |
| **W3: Clean-Room Complex BH Mie, Gould, Sommer & Leo T** | **`PASS`** | `16.7 g x_M=0.01` vs 60-digit BH: `N3-2` err `1.96e-16`, `N3-3` vs AMOS `jve` `3.91e-16`; `200 g x_M=20` `4.54e-16`; `121`-pt FUV x 5 masses max err `4.30e-16`; `I_Gould=59.963278`, `I_pw=62.168476`; Leo T `FS22` `863.3619x` (`err=1.16e-09`); `+/-30% eta_heat` max err `1.01e-07`; `Sommer=0.02513782` |
| **W4: Clean-Room `SPARC x Bouquin` (`B_5`/`B_10`), 10k MC & Poles** | **`PASS`** | `62/34/1056` (`B_10 min dof=2`); passbands `1.000000000000`; max `B_5`/`B_10` bound err `3.53e-05`; fresh `N_MC=10000` confirms `B_5` failure & `B_10` restoration (`<=6%`); `Murthy10/25` & `Bulbul/Merloni` exact |
| **W5: 10-Case Codex-Grade Semantic Negative Controls** | **`PASS`** | **`10/10` REJECTED** with ALL cached verdicts left `PASS`/`True` (`NC01..NC10` zeroed bounds, fractional counts, contradictory FPR/p, negative std, bad `U_pub`, `FS22` E-cons, Perturbed Leo T, `B_10` FPR `0.95`, malformed denominators) |

---

## 1. Suite W3 & W4 — Clean-Room Independent Physics & Statistical Verification

- **Dual-Tier `SPARC x Bouquin` (`200 g, F_anti = 0.6, box268`) Clean-Room vs `N3-3`:**
  - `B_5 FZ08`: `U_fix = 6.210804e-04` (rel err `1.83e-08`), `U_ref = 9.033700e-04` (`3.23e-09`).
  - `B_10 FZ08`: `U_fix = 2.244622e-03` (rel err `1.16e-08`), `U_ref = 2.232269e-03` (`1.97e-09`).
  - `B_5 FS22`: `U_fix = 0.247042` (rel err `7.41e-06`), `U_ref = 0.270822` (`1.37e-05`).
  - `B_10 FS22`: `U_fix = 0.741980` (rel err `2.01e-06`), `U_ref = 1.031303` (`3.53e-05`).
- **Independent Fresh-Seed Full-1,056-Bin `N_MC = 10000` Verification (`seed = 2026123188`):**

| Tier & Model (`200 g`) | Fresh `dusty_KS` FPR (`true f_DM=0`) | Fresh `BR60` Err. Excl. (`true f_DM=1`) | Fresh `Dust60` Err. Excl. (`true f_DM=1`) |
| :--- | :---: | :---: | :---: |
| `B5_FZ08_200g` | `99.98%` | `15.09%` | `8.06%` |
| `B5_FS22_200g` | `94.93%` | `22.42%` | `20.49%` |
| `B10_FZ08_200g` | `3.98%` | `3.98%` | `2.01%` |
| `B10_FS22_200g` | `4.12%` | `4.34%` | `3.76%` |

- **Galactic Poles & `eROSITA-DE DR1` Context (Recomputed Raw):** `Murthy+ 2010` clean `343/374`, `6.3123 sigma` -> 12-sector `t = -2.8491` (`p = 0.01103`); `Murthy 2025` `p90-p10` spreads `161.64 / 60.93 / 30.92 CU` (clean `161.64 / 60.93 / 30.92 CU`); `Bulbul+ 2024` clean `10441`, `Merloni+ 2024` unique `847`, Leo T nearest `6.0579'`.

---

## 2. Suite W5 — 10-Case Codex-Grade In-Memory Semantic Negative Controls (`10/10 REJECTED`)

| Case | Injected Corruption (Cached Verdicts Left `PASS`/`True`) | Errors Triggered | Rejected? |
| :--- | :--- | :---: | :---: |
| `NC01_R2_9p2_zero_6p211e4_in_md3` | Replace 6.211e-04 -> 0.000e+00 in wave4_paperA_sparc.md | `2` | **`True`** |
| `NC02_zero_2p245e3_in_md3` | Replace 2.2446e-03 / 2.245e-03 -> 0.000e+00 in wave4_paperA_sparc.md | `4` | **`True`** |
| `NC03_fractional_MC_count_440p5` | Set B_10 dusty_KS k = 440.5 (float instead of int) | `1` | **`True`** |
| `NC04_impossible_contradictory_FPR_p` | Set p_hat = 0.0001 & p_emp = 0.0001 contradicting k=440, n=10000 | `6` | **`True`** |
| `NC05_negative_Wu_std` | Set B_10 FZ08 200g sigma_wu_fixed_cap = -1.0 | `1` | **`True`** |
| `NC06_inconsistent_Upub_formula` | Corrupt B_10 FZ08 200g fDM_95_fixed_cap to 0.5555 violating max(0,th)+t1*s_Wu | `4` | **`True`** |
| `NC07_R2_9p1_FS22_10eV_econs_7e4` | Corrupt raw FS22 10 eV econs_rel_err to 7e-4 with cached PASS_M1=True | `2` | **`True`** |
| `NC08_R2_9p1_Perturbed_LeoT_FS22_0p1` | Corrupt raw Perturbed Leo T FS22 f_DM^max(0.03) to 0.1 with cached PASS_M3=True | `4` | **`True`** |
| `NC09_B10_dustyKS_FPR_0p95_cached_PASS` | Corrupt B_10 dusty_KS to k=9500/10000 (0.95) with valid CP CI & cached gate PASS | `4` | **`True`** |
| `NC10_corrupted_denominators_in_md` | Corrupt 568/600 -> 568/600.9 in md2 & 17/17 -> 17/18 in md3 | `4` | **`True`** |

---

## 3. Authenticated Cryptographic Receipts (64-Hex SHA-256 & Byte Counts)

| Artifact | Bytes | Exact 64-Hex SHA-256 | Match? |
| :--- | :---: | :--- | :---: |
| `seat-2/wave4_paperA_radiation.py` | `108289` | `0975c94f1bdc17fc3efdc633233fc1c3fa77c260ba2efa735edd4b91cdb9d174` | **`True`** |
| `seat-2/wave4_paperA_radiation.json` | `64836` | `a027e9a2ced431c89340500d113f39be003119e2cbf48f8f32b10040fa0761ba` | **`True`** |
| `seat-2/wave4_paperA_radiation.md` | `14563` | `4fb928293d76ed75881ab5d8f4c09a369a06514d6c2c20ade4bee991a571340c` | **`True`** |
| `seat-3/wave4_paperA_sparc.py` | `125943` | `a33c028d8c67ae39158f0bd054f1f2a3976401ff7e0c4a61b95b8e8dfe9cd6b3` | **`True`** |
| `seat-3/wave4_paperA_sparc.json` | `216405` | `4d882aa1066f3d5589031db04bfbde2a7418d967d3ac1f4c87b4ac466285051b` | **`True`** |
| `seat-3/wave4_paperA_sparc.md` | `19043` | `a01f7bb6b07b2e8540cb4ad8349bdc43f3ae4e7df84a405402ac4488b2877d5a` | **`True`** |
| `data/manifest.json` (`17/17` = `20584163` B) | `15238` | `5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3` | **`True`** |
| `seat-5/wave4_paperA_verify.json` | `12804` | `c071336f2108d0e07e0092fe0651e655b4871389f74f18918fa16ae505598d11` | **`True`** |

