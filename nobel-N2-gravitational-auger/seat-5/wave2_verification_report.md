# Seat N2-5 (Independent Numerical Verifier) — Wave-2 Clean-Room Verification Report (`PASS`)

- **Binary Verdict:** **`PASS`** (`6 / 6` verification tasks: T1=`PASS`, T2=`PASS`, T3=`PASS`, T4=`PASS`, T5=`PASS`, T6=`PASS`)
- **Timestamp (UTC):** `2026-12-31T00:37:42Z`
- **Hardware & GPU Lock Audit:** `NVIDIA GeForce RTX 5080` (`Full FP64 (float64 / complex128)`), GPU runtime `265.7 s` (`< 300 s`), Peak VRAM **`1.486 GB`** (`< 5.5 GB`), Final GPU VRAM Allocated on Exit **`0.00 MB`** (exclusive lock cleanly released), Host threads `OMP=MKL=OPENBLAS=NUMEXPR=2`, Total runtime `278.278 s`.
- **Isolation & Wave-1 Preservation:** Strictly clean-room (`0` code copied from `seat-1..4`, `seat-6/` NEVER read); all `3 / 3` `seat-5/wave1_*` files verified 100% untouched by SHA-256.

---
## Task 1 — Raw Data & Windows ACL Integrity (`data/`)

- **Verdict:** `PASS` (runtime `0.027 s`)
- **`data/manifest.json` SHA-256:** `51667588c2aa49ee84c8b97deecc99881ab2a9b84ae7b3b0b796ca045191a0da` (match=`True`)
- **Streamed Verification:** **`19 / 19`** files verified (`1157509` bytes = `1.103887 MB`), `PermissionError = 0`, hash mismatches = `0`, byte mismatches = `0`.
- **Windows `icacls` (`data/`):** `BUILTIN\Users` read/execute = `True`, `Authenticated Users` = `True`, explicit `Everyone` ACE = `False` (Inherited NTFS ACL grants BUILTIN\Users:(I)(RX) and Authenticated Users:(I)(M); no explicit Everyone ACE (standard Windows NTFS).).

---
## Task 2 — Independent Clean-Room 3D Full-FP64 GPU Verification of `N2-2` (RTX 5080)

- **Verdict:** `PASS` | GPU Runtime `265.7 s` | Peak VRAM `1.486 GB` | Final VRAM `0.00 MB`

### Table 2A — Clean-Room GPU Gates (`G1`, `G6`) & Flagship 3D Physics Reproduction (`Exp 1–4`)

| Check | Clean-Room `N2-5` GPU Result | Upstream `N2-2` / Analytic Reference | Verdict |
| :--- | :--- | :--- | :---: |
| **`G1` Madelung HE** | Opposite corner `-0.083978220973` (abs err `8.33e-17`); `J(211,211)` = `0.18515658` (rel err `1.76e-06`); `m=4` = `1.15e-08`; `C4` leak = `0.00e+00` | Exact `-0.083978220973` (`<1e-14`), `0.18515625` (`<1e-5`), `m=4 < 1e-4` | **`PASS`** |
| **`G6` Conservation** | Unitary Recoil ON (`128^3, dt=0.1, T=100`): `dN/N = 5.25e-13`, `dE_CM/E = 7.77e-07` WITH `+0.5\|P\|^2` vs `4.12e-04` WITHOUT (**`530x` worse**) | `dE_CM/E < 1e-6` with `+P^2/(2M_BH)`; `N2-2` `~680x` degradation | **`PASS`** |
| **`Exp 1 (C1)`** | `128^3, L=140, FWHM/dx=6.52`: Recoil ON/OFF = **`0.3527`** (`5.7239e-03` / `1.6228e-02`); at `eta_lam=88.1008`: ON drops **`141.0x`**, OFF boosts **`2.72x`** (**`1086.1x` contrast**) | `N2-2` `0.3633` (analytic `0.3468`), `>100x` contrast | **`PASS`** |
| **`Exp 3 (A2)`** | `128^3, L=40, FWHM_g/dx=6.03`, `G3 err=9.80e-11`, `leak=2.42e-55`: `A2(322)` ON/OFF = **`0.3854`** (`0.04728` / `0.12266`); at `eta_lam=49.8074`: ON drops **`288.7x`**, contrast **`2115.1x`**; `A2(422)` (`L=52, FWHM_g/dx=6.03`) = `0.00691` with **`16.7%`** overtone residual at `322`-null | `N2-2` `0.4067` (analytic `0.4105`), `A2(422)` `0.01886` (`14.1%` residual) | **`PASS`** |
| **`Exp 2` Rydberg** | `128^3, L=260, r_cap=105`: `m3_esc_frac` collapses from **`100.0%`** (`eps=0.08`) to **`3.3%`** (`eps=0.22`); `Gamma_m1` rises `19.9x`; trapped halo ratio `0.022 -> 0.531` | `N2-2` `100.0% -> 6.33%`, halo `0.019 -> 0.560` | **`PASS`** |
| **`Exp 4` HH433** | `128^3, L=300, eps=0.0550, dt=0.60` (`dt*Kmax/2=1.62 < pi`, amp `FWHM/dx=7.05` / dens `4.95`, `dE_CM=5.48e-06`): Recoil OFF explosive `N844/Nm2(0)=0.1766` (`end/mid=4.14`) vs Recoil ON stable `0.00127` (`end/mid=0.23`, **`139.0x` suppression**) | `N2-2` OFF explosive (`end/mid=2.89`) vs ON stable (`0.32`, `326x`) | **`PASS`** |

---
## Task 3 — Independent Real-Catalog & Statistical Reproduction of `N2-1` (Directly From Raw `data/`)

- **Verdict:** `PASS` (runtime `1.001 s`)
- **Raw Catalog Counts Verified:** `GWTC-1..6.0 = 340` BBHs (`273` GWTC-1..5 + `67` new O4c; `257` O4 with `final_spin`); `26` Gaia DR4 + `5` XRBs = `31` binaries; `12` unique XRB anchors; `32` Reynolds SMBHs; `245` Draghis+ NuSTAR obs.
- **Independent `GWTC-1..6.0` Likelihood Audit:** Constant-Gaussian null `mu0 = 0.0674`, `sigma0 = 0.0821`, `ll_const = 196.15` (`N2-1`: `196.10`). Under constant null: `max ln B = +9.84` at `1.14e-13 eV`, Kou+ (`7.94e-13 eV`) disfavored at `ln B = -28.49`. Under 5-parameter smooth astrophysical null `H0_astro`: `delta_lnL = +12.00` (`delta_BIC = +6.52`), collapsing `max ln B` to **`+0.12`** and pushing Kou+ to **`-40.75`**. Strict `T_det` vs `T_excl` separation verified (`max T_excl = 151.71` at `3.63e-13 eV`, distinct from `T_det` peak).
- **Independent Quadrupole & 31-Binary Halting Audit:** Exact `|eta~_<322|300>|^2 = 1518.75` (`sph_harm_y` 2D abs err `3.18e-12`). Binary classification across all 31 real binaries: broadband off-resonant = **`0 / 31`**, co-rotating fine-resonant = **`6 / 31`** (`Cyg X-1, GRO J1655-40, Gaia BH11, Gaia BH22, LMC X-1, M33 X-7`), below-SR-age = `3`, isolated collapse = `22`.
- **CW Transparency & XRB Spot-Checks:** Clean-room coupled ODE gives `M_sat/M0 = 0.9423`, pure-SG `h_ON/h_OFF = 0.0182`, transparency revival at `0.0490 alpha_0 M_Pl`: `h_ON/h_OFF = 0.9892` (`E_GW` revival **`97.7x`**); `Cyg X-1` warm-corona collapse factor = **`18.9x`**.

---
## Task 4 — Independent Gap D, Coherent-vs-Markovian, & `N2-CE-1..10` Verification (`N2-3` & `N2-4`)

- **Verdict:** `PASS` (runtime `11.402 s`)
- **Clean-Room Newtonian Baseline:** `C_A2_NR_rec = 0.067065`, `C_C1_NR_rec = 0.0056357` => **`c_SG^LO = 2.3942`**.

### Table 4A — Independent Zero-Free-Parameter Gap D Multiplicative Decomposition

| $\alpha$ | $a_{\rm sat}(211)$ | $(F_{\rm GF}^{\rm Kerr})^2$ ($a_{\rm sat}$) | $(F_{\rm GF}^{\rm Kerr})^2$ ($a_*=0.90$) | `C1` Widening Boost | Reconciled $c_{\rm SG}$ ($a_{\rm sat}$, true $\tilde{r}_+$) | Reconciled $c_{\rm SG}$ ($a_*=0.90$, $\tilde{r}_+=2$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.10` | `0.3846` | `4.18x` | `6.37x` | `0.991x` | **`9.9`** | **`16.3`** |
| `0.15` | `0.5505` | `13.45x` | `24.90x` | `0.980x` | **`31.2`** | **`68.7`** |
| `0.20` | `0.6897` | `19.39x` | `30.31x` | `0.966x` | **`44.1`** | **`92.7`** |
| `0.25` | `0.8000` | `9.16x` | `11.39x` | `0.951x` | **`20.3`** | **`39.5`** |

- **Multi-Overtone Lotka–Volterra Equilibrium:** Pure-gravity competitive exclusion = `True` (`K_sat = 2.3773`); `A2(322)` zero filled to `K_sat = 9.1474e-03`; shifted true minimum at `0.05250 alpha M_Pl` gives `K_sat = 6.4633e-04` (**`3678x`** cap); `C1(422)` spike at `0.06591 alpha M_Pl` gives `K_sat = 11379225.1` (**`4786547.5x`** pure gravity).
- **Coherent Complex-Amplitude vs Markovian ODE:** Off-shell Regime A (`211 -> 322+422+522`): `eps211_end` coherent `0.06316` vs Markovian `0.06316` (**rel diff `0.000%`**). Discrete Krein tongues: `B1 (n2=9, al=0.40)` amp = **`2.02e+05x`** (parent depletion `34.9%`); `B2 (n2=8, al=0.15)` amp = **`5.47e+05x`** (parent depletion `25.4%`).
- **Red-Team Counterexamples Asserted:** **`10 / 10`** (`N2-CE-1..10` all `True`): `N2-CE-4` Kerr `|322>` cap = `0.09613 <= 0.1065`; `N2-CE-6` `alpha=0.30, a_*=0.99` Leaver boost = `1.771x` + Schw `A2(rel)/NR = 0.747x` reverses `e211_end` from `0.00e+00` to **`1.1131e-03`**; `N2-CE-9` raw CSV PISN excess = **`3.82x`** (Fisher `p = 4.21e-06`, MWU `p = 4.0937e-03`) + HDF5 `GW231123` (`7` waveforms) `chi_eff in [0.025, 0.433]`; `N2-CE-10` Draghis+ NuSTAR median spread = `0.211` (`50% > 0.20`); unit harmonization `M_Pl / M_pl = 5.013257` (`seat-1`: `5.013256`).

---
## Task 5 — Row-Specific Markdown-vs-JSON Cell Audit & 4-Poison Negative-Control Suite

- **Verdict:** `PASS` (runtime `0.016 s`)
- **Live Disk Audit (`seat-1..4`):** Required JSON schema paths checked = `27` (`0` failures); Row-specific Markdown table cells checked = `25` (`0` failures); derived consistency checks = `0` failures.
- **Upstream Strict RFC-8259 Token Audit:** `seat-1`: `0` (PASS), `seat-2`: `0` (PASS), `seat-3`: `162` literal `Infinity` tokens (advisory), `seat-4`: `10` literal `Infinity` tokens (advisory); `seat-5` output strictly enforced with `allow_nan=False` (`0` tokens).
- **Mandatory In-Memory Poison Negative-Control Suite:** **`4 / 4 NEGATIVE CONTROLS CAUGHT`**

| Poison Test | In-Memory Mutation (Disk Untouched) | Flipped to `FAIL`? | Triggered Gate Evidence |
| :--- | :--- | :---: | :--- |
| `NC-1_corrupt_N2_2_C1_recoil_ratio` | `seat-2 C1 recoil_ratio_128 & C_eff_m1 -> 9.99` | **`CAUGHT (FAIL)`** | `S2_C1_pureG_ON_Ceff: md=0.005911 vs json=9.99; S2 C1 recoil_ratio_128 inconsistent: summary=9.99 vs ON/OFF=614.0088551512241` |
| `NC-2_corrupt_N2_1_GWTC6_astro_max_lnB` | `seat-1 max_lnB_SR_over_astro_null -> 888.0` | **`CAUGHT (FAIL)`** | `S1_gwtc6_astro_max_lnB: md=0.774 vs json=888.0` |
| `NC-3_corrupt_N2_3_GapD_and_N2_4_CE6` | `seat-3 Gap D c_SG(0.20) -> 999.0 AND seat-4 N2-CE-6 e211_end -> 1e-60` | **`CAUGHT (FAIL)`** | `S3_gapD_al020_asat: md=37.0 vs json=999.0; S4 N2-CE-6 Kerr Leaver reversal failed: e211_end=1e-60 <= 1e-4` |
| `NC-4_delete_required_schema_key` | `del seat-1 pillar2_gwtc6_audit.astrophysical_mass_spin_null_audit` | **`CAUGHT (FAIL)`** | `seat-1:pillar2_gwtc6_audit.astrophysical_mass_spin_null_audit.max_lnB_SR_over_astro_null MISSING ('astrophysical_mass_spin_null_audit')` |

### Honest Non-Headline Audit Notes Observed During Deep Inspection
- **`seat-3 & seat-4` (upstream_rfc8259_infinity_tokens):** Strict RFC-8259 scan caught non-standard literal Infinity tokens in upstream JSONs: seat-3 (162 tokens, e.g. damping_safety_factor=Infinity) and seat-4 (10 tokens, e.g. t_half_tau_sr=Infinity). seat-1 (0), seat-2 (0), and seat-5 (0, allow_nan=False) are 100% strict RFC-8259 compliant.
- **`seat-4` (prose_rounding_or_typo):** seat-4/wave2_redteam_report.md Sec 3.2 cites Mann-Whitney U p = 7.1e-4 in prose, whereas seat-4/wave2_redteam_results.json records mann_whitney_U_pval_greater = 0.0040937 (independently confirmed from raw CSV lvk_gwtc_unified_bbh.csv: p = 4.0937e-3). Primary Fisher exact p = 4.21e-6 and 3.82x ratio match exactly across raw CSV, JSON, and report.
- **`seat-2` (gate_boolean_and_fwhm_definition_notes):** seat-2/wave2_3d_gpu_results.json sets gates_G1_G2_G6_unitary.G6_unitary_conservation.PASS = False because cubic-grid max_rel_dLz = 2.69e-6 exceeds 1e-6 while max_rel_dN = 1.00e-12 and max_rel_dE_CM_with_Tbh = 4.60e-7 pass < 1e-6 (disclosed in Table 1.2). Also in Exp 4 (L=300, N=128), FWHM(|psi_433|)/dx = 6.06 uses wavefunction amplitude FWHM whereas probability-density FWHM(|psi_433|^2)/dx = 4.95.

---
## Task 6 — Zero-Hype Scan & Full 64-Hex SHA-256 Receipts

- **Banned Hype-Word Scan (`seat-1..5` Wave-2 reports):** **`0` hits** (`PASS`)

| Artifact Relative Path | Bytes | Full 64-Hex SHA-256 Checksum |
| :--- | ---: | :--- |
| `data/manifest.json` | `9845` | `51667588c2aa49ee84c8b97deecc99881ab2a9b84ae7b3b0b796ca045191a0da` |
| `seat-1/wave2_real_bh_bounds.py` | `89446` | `db8e88f43e1f54b364f1ed981b8a24ee8bfeaf06bfb840e8eed814742250bcd5` |
| `seat-1/wave2_real_bh_results.json` | `103282` | `46cfe737e25aa42d33c0386a65061a04a05f8c06623d5443b95d878f551b8d6b` |
| `seat-1/wave2_real_bh_report.md` | `26356` | `a2200a019b396387159070d022508a8d31d026d7361bbb16fb8a1b39bc40c212` |
| `seat-2/wave2_3d_gpu_auger.py` | `52425` | `2a1807d0254f88afa7f0331d50ae0210d236f3852c23f2a4b4afb08033703f6b` |
| `seat-2/wave2_3d_gpu_polish.py` | `20179` | `e881693a6d19f783626ea61f0bac0de5730cf2daae6d732dea6edca5e49f00c1` |
| `seat-2/wave2_3d_gpu_results.json` | `52095` | `edf528723cad40dadc7bb5d18c5b7aae30eadfff883250f6c7d927d312db0e8b` |
| `seat-2/wave2_3d_gpu_report.md` | `26976` | `b455cdd18d75851c24e845f96ff2c910b636b2007fff71fbbf75a937aff1adcd` |
| `seat-3/wave2_relativistic_krein_and_gapD.py` | `49783` | `5fbf41d3a477ba2bf4c309c4406d2d6f3c5c5275be513eaffe9fc6428f4225de` |
| `seat-3/wave2_results.json` | `124705` | `1a1d6d115c93cfe47fb9ccd6423174d616a4433ccc16e18e1e361d2b7b500afa` |
| `seat-3/wave2_report.md` | `27076` | `13b05a213bc2b1e3a16c1586f69b60d6e530c01543e5a7d342c92dc44a30e4af` |
| `seat-4/wave2_redteam_attack.py` | `58722` | `64981c3e93e065f6212da5483ce267bd3d938065eb2b5c5dff234d4dac8601f4` |
| `seat-4/wave2_redteam_results.json` | `51307` | `787116e2b1f96899e6c09a8c91b23595f0e907bf2ef6bde790c40a43a2dfddc3` |
| `seat-4/wave2_redteam_report.md` | `28651` | `0b7164923ba0e62907d7a8246fe2f9acb956c9951da00bd74481ae9ea6b336c6` |
| `seat-5/wave2_verify.py` | `139692` | `8106d6acf47c5184ccd273a0ee1fbae9e84291a70ab66b3a70e19327988d91a8` |
| `seat-5/wave2_verification_results.json` | `26539` | `c7c2f739b04f354ce6471da307f2a587d1eb8a69df25da63b59f474cb39ba5b7` |

---
*Generated programmatically from `seat-5/wave2_verification_results.json` (strict RFC-8259 JSON, `allow_nan=False`).*
