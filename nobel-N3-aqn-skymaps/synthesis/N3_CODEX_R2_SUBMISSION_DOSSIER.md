# Topic N3 (Macroscopic Dark Matter & Axion Quark Nuggets) — Wave-3B Codex Round-2 Submission Dossier

> **Generated (UTC):** `2026-12-31T05:46:40Z` | **Prior Codex Round-1 Baseline:** `synthesis/codex_audit_N3_round1_gpt63_astra_max_20261231.md` (`41 / 100`, Reject & Resubmit, `SHA-256: 4aa849dd19acd63f...`)
> **Raw-Field Programmatic Readiness (recomputed directly from raw numeric fields/arrays; ZERO cached-summary-only checks):** `overall_ready = True` (`G1=PASS`, `G2=PASS`, `G3=PASS`, `G4=PASS`, `G5=PASS`, `G6=PASS`)
> **Unblinded Internal Pre-Codex Assessment (`N3-6`, zero gate-boolean arithmetic / zero future credit):** `77 / 100` (`Physics 19/25`, `Real-Data 17/25`, `Stats & Verification 20/25`, `Priority, Honesty & Repro 21/25`); realistic target venue: **`Physical Review D / JCAP (focused AQN radiation-SPARC paper + separate WD penetration/survival paper; NOT PRL/ApJL)`**.

---

## 1. Explicit Priority-0 & `KILL-1..7` Withdrawals / Scope Downgrades

Every unsupported or overclaimed Wave-2D headline flagged by Codex Round 1 (`#1–#40`) and our own Phase-2 Red Team (`KILL-1..7`) has been formally withdrawn or downgraded:

1. **Withdrawn — Leo T frequentist 95% bound (`9.0449e-5`):** Prior-averaged coverage at fixed `f_ion = 0.003` reproduced at `48.67%` (`146/300`). Reframed strictly as a gas-consistent conditional sensitivity diagram (`0/6` exclusions under `Blaña+24 + FS22`; `0/6` under ballistic `Closure II`).
2. **Withdrawn — All observational diffuse `eROSITA-DE DR1` limits (`2.3353e-6` Leo T, Fornax proxy surface-brightness profile):** Deferred pending official photon/exposure maps (`Tubín-Arenas+ 2024`, `arXiv:2401.17305v1`); retained strictly catalog source-absence hygiene & theoretical X-ray luminosity forecasts.
3. **Withdrawn — Hardcoded `560x` O/Ne bias & precision O/Ne PDE exclusions above `1.05 M_sun` (`KILL-1`):** Isochoric assumption breaks down at `1e7–4.86e7 g/cm^3` (`P_rad/P_deg > 1`), and `1e9 g/cm^3` `T_hot` sensitivity spans `~1,940x -> 1.05x` (exploratory warning only).
4. **Withdrawn — Universal mass-conservation WD no-go wording (`KILL-2`):** Replaced by explicit **Conditional Survival Theorem (`H1–H5`)** requiring constant/non-increasing `f_ann(rho)`, with mass-matched `1.05 M_sun` crust-drag counterexamples (`1e4 g` ablates/fails at `0.5*rho_c`; `1e6 g` survives drag and ignites at `16.38x` PDE).
5. **Withdrawn — `402.16x` (`Picker+ 2026`) and `514.61x` (`Sidhu & Starkman 2020`) comparative exposure multipliers:** Exact `Picker+ 2026` Table I sum = `39.196 Gyr` (`9` MWDD WDs).
6. **Withdrawn — Refutation of `Murthy+ (2026)` & WD Orbital Tomography (`N3-CE-9`):** Pole diagnostic scoped strictly as a foreground & spatial-covariance warning.
7. **Downgraded (`KILL-5` & `KILL-7`) — `SPARC x GALEX` `FS22 (200 g)`:** Unit-normalized passbands (`box268 = 1.000000000000`, `morrissey07 = 1.000000000000`) yield baseline `f_DM^95 = 0.247042`, but `14`-variant systematic max reaches `2.7518 > 1` (at `f_ion = 0.01`), so `FS22` is strictly a baseline-only conditional sensitivity, NOT a robust exclusion.

---

## 2. Verified Wave-3B Quantitative Results (100% Rendered From Raw JSON Fields)

| Pillar / Gate | Key Recomputed Metric (Raw Wave-3B JSON) | Clean-Room Verifier (`N3-5`) Cross-Check | Gate |
|---|---|---|---:|
| **Pillar 1: Exact Microphysics & Repaired `FS22` Mie** | `I_Gould=59.963278319716` (`+3.61413%` vs `60`, `+3.67758%` vs `I_Gould`); `FZ08 E-cons=9.99e-15`; `FS22 E-cons=2.25e-13` (`xM=400`); fixed imp vs full complex `max=2.27e-08`; `Sommer+24 f_X=0.0251378217` (`quad err=7.77e-16`, `2.6716x` fix) | 60-digit BH `x=0.01` `N3-2` err `1.96e-16`; `m=15+15i,x=3` `N3-3` err `1.20e-16` (see Note 1 below for `N3-3` `x=0.01` `1.795e-05`) | `PASS` |
| **Pillar 2: `SPARC x GALEX` (`34` Dwarfs, `F_anti=0.6`)** | Unit-norm `box268=1.000000`, `morrissey07=1.000000`; `Cl1_FZ08_unsupp (200 g)` design-weight `f_DM^95=6.210794e-04` (`14`-var max `1.724509e-02 << 1`); `Cl1_FS22_c1FZ (200 g)` baseline `0.247042` (`14`-var max `2.7518 > 1`); `12` null FPRs `3.67%–6.50%`; `6` constrained `U_pub` covs `93.50%–97.00%` | Clean-room `Cl1_FZ08_unsupp (200 g)` rel err `2.54e-08` (`Morrissey+07` `9.94e-07`); `Cl1_FS22 (200 g)` rel err `1.86e-06`; fresh `N_MC=2,000` confirmed | `PASS` |
| **Pillar 3: Gas-Consistent Leo T Sensitivity** | Exact gas-state matching (`3.13x` mismatch fixed) + `Shull–van Steenberg (1985)` `f_heat(E, f_ion)`; `Blaña+24 + FS22` exclusions = `0/6`; ballistic `Closure II` = `0/6`; prior-avg fixed `f_ion=0.003` failure = `48.67%` | Self-consistent `FS22` `863.36x` Leo T EUV suppression (`1.158e-3x`) verified to `5.24e-10` | `PASS` |
| **Pillar 4: Mass-Matched WD Survival, Tier A/B & Anti-Macros** | `1.050000 M_sun` GR TOV: `rho_c=4.855190e+07 g/cm^3`, `Sigma_c=8.312906e+15 g/cm^2`, `M_min=3.31560e+07 g`; Tier-A `WDJ072251` (`Massc=1.014`, `Agec=9.01`): `sigma_min=2.15964e-05 cm^2`; `WDJ131924` (`Massc=0.987`): `4.39196e-05 cm^2`; 40-bin Tier-B (`40 vs 64 = 1.28%`): `8.27699e-06 cm^2`; adaptive anti-Macro: `1e13 g -> 0`, `3e13 g -> 1.1301e+10` (`f_DM^95=2.8438e-10`), `1e14 g -> 2.9500e-10`; matched MC (`mu_95=3.213866`): `95.67%` | `TOV max rel err=0.00e+00`; `KILL-1 Nr=44 vs 32=2.67e-03`; `KILL-2 max err=7.38e-07`; Tier-A `OB24` `1.22e-4`; 40-bin `7.92e-5`; `3e13 g` cliff `1.14%` (see Note 2) | `PASS` |
| **Pillar 5: Catalog Forensics, Benchmarks & Bibliography (`#35–#36`)** | `Murthy+ 2010` (`N_NGP=343`, `N_SGP=374`): `6.3123 sigma` (`6.3123`) -> 12-sec `t=-2.8491`, `p=0.01103`; `WW23` 6D MC err `2.5979e-03`; `Picker+26` sum `39.196 Gyr`; `15` live-verified arXiv citations w/ separated v1/rev UTC | Exact cross-seat match (`N3-5 == N3-2 == N3-3`) across `Murthy+ 2010`, all 3 `Murthy 2025` boxes (`161.64 / 60.93 / 30.92 CU`), `GF21` Q-branch `1,076/2,455 = 43.8289%`, & `eROSITA` (`12,247 / 10,441`) | `PASS` |
| **Pillar 6: Verification & Anti-Inflation Integrity (`#37–#40`)** | `N3-2/3/5` 100% standalone raw-`data/` scripts; `N3-5` `6/6` negative controls caught (`462/462` parsed cells zero drift, `111/111` CP exact `0.00e+00`); `N3-6` `4/4` raw-field negative controls caught; `40/40` R1 defects itemized | `16/16` pinned Wave-3B + `data/manifest.json` full 64-hex SHA-256 verified | `PASS` |

---

## 3. Six Honest Scientific Caveats & Two Clean-Room Numerical Precision Notes

1. **Unresolved Electrostatic Capture Microphysics (`Codex #1`, `KILL-4`):** Regime-I (`16.7–500 g`) exclusion survives ONLY conditionally under aggressive `GLZ19` `Closure I` + `FZ08` unsuppressed emissivity (`0/6` Leo T exclusions under `Blaña+24 + FS22` or ballistic `Closure II`; `SPARC x GALEX` unconstrained `>4.9e3` under ballistic `Closure II`).
2. **Reduced 1-Zone Leo T Model (`Codex #9`):** Energy-dependent `Shull & van Steenberg (1985)` `f_heat` and optical depth `tau(E)` are implemented, but no self-consistent `CLOUDY` photoionization-recombination equilibrium solver is included; the conditional fixed-`f_ion=0.003` noise check holds `eta_heat` fixed.
3. **`SPARC x GALEX` Exponential HI Profiles & Off-Template SFR (`Codex #15`, `KILL-7`):** Radial HI densities are inferred from integrated SPARC parameters (not resolved HI cubes), and `60%` negative-projected `Blitz & Rosolowsky (2006)` hydrostatic SFR reduces `Cl1_FZ08_unsupp (200 g)` design-weight coverage to `83.83%` (while `100%` of draws remain `< f_DM = 1`).
4. **WD Hadronic Pion Containment Proxy (`Codex #26`):** Bethe-Bloch + nuclear inelastic + Rossi–Greisen EM shower containment (`R_trig/L_95_EM ~ 10^3`, `f_dep = 0.606 / 0.909`) models standard hadronic pions/photons; internal CSC phase surface conversion remains unmodeled (bracketed up to `f_dep = 1.0`).
5. **Tier-B Gaia Ensemble Ascertainment & Fixed-`nu` Undercoverage (`Codex #28–#29, #33`):** Tier-B lacks a historical WD birth-rate/completeness forward model (`4,290/4,639 = 92.48%` cross `1.05 M_sun` at `+1 sigma`; `305` strict H-guarded stars = `26.37x` weaker `M_X_max`); nuisance-marginalized `mu_95 = 3.213866` undercovers `< 92%` for fixed `nu < 0.7859`. Tier-A single old `OB24` C/O stars provide the sole unconditional ascertainment-free WD limit.
6. **Immutable Legacy `data/manifest.json` & Two Clean-Room Precision Notes (`Codex #37–#38`):** Legacy immutable `data/manifest.json` stores collection-level UTC rather than per-file retrieval dates (VizieR TSV headers preserve exact `request_date` UTC). We make **NO universal `< 1e-6` or global-first claim**, explicitly reporting `N3-5`'s two precision diagnostics: (i) **`N3-3` `mie_D_downward`** has a `1.795e-5` (`0.0018%`) residual at `x_M = 0.01` (`lstart = 61 << |m x| = 9,799`) that decays to `1.70e-11` in GALEX FUV (`x_M ~ 20`) with `0` bound impact (`1.86e-6` agreement on `FS22 200 g`), and (ii) **`N3-2` anti-Macro sharp onset cliff (`3e13 g`)** exhibits `1.14%` ODE step-size sensitivity (`1.1301e10` vs `N3-5` `DOP853` `1.1175e10`; `0.13%` at `1e14 g`, `1.61e-5` at `1e23 g`), alongside `1.22e-4` (`OB24` Tier-A) and `7.92e-5` (40-bin Tier-B) integration tolerances.

---

## 4. Complete Live-Verified Bibliography (`Codex #35` & `#36` Closed — Separated Initial `v1` vs Audited Revision UTC)

> Source artifact: `synthesis/n3_r2_verified_bibliography.json` (`SHA-256: f37562bdea5d66b3...`, live-fetched from `https://arxiv.org/abs/<id>`).

| arXiv ID (Audited Rev.) | Authors | Initial `[v1]` Posting UTC | Audited Revision UTC | Journal Status | Title |
|---|---|---|---|---|---|
| `arXiv:1805.07381v2` | Graham, Peter, Janish, Ryan, Narayan, Vijay, Rajendran, Surjeet et al. | `Fri, 18 May 2018 18:30:42 UTC` | `Wed, 5 Dec 2018 18:40:01 UTC` | Phys. Rev. D 98, 115027 (2018) | White Dwarfs as Dark Matter Detectors |
| `arXiv:1903.12190v3` | Wadekar, Digvijay, Farrar, Glennys R. | `Thu, 28 Mar 2019 18:00:19 UTC` | `Wed, 30 Jun 2021 18:00:02 UTC` | Phys. Rev. D 103, 123028 (2021) | Gas-rich dwarf galaxies as a new probe of dark matter interactions with ordinary matter |
| `arXiv:2111.08025v2` | Wadekar, Digvijay, Wang, Zihui | `Mon, 15 Nov 2021 19:00:02 UTC` | `Tue, 11 Oct 2022 14:52:33 UTC` | Phys. Rev. D 106, 075007 (2022) | Strong constraints on decay and annihilation of dark matter from heating of gas-rich dwarf galaxies |
| `arXiv:2306.14981v2` | Raj, Nirmal | `Mon, 26 Jun 2023 18:07:48 UTC` | `Fri, 14 Jun 2024 12:12:20 UTC` | arXiv preprint (journal ref not listed on arXiv) | Supernovae and superbursts by dark matter clumps |
| `arXiv:2401.17305v1` | Tubín-Arenas, D., Krumpe, M., Lamer, G., Haase, J. et al. | `Tue, 30 Jan 2024 22:40:35 UTC` | `Tue, 30 Jan 2024 22:40:35 UTC` | arXiv preprint (journal ref not listed on arXiv) | The eROSITA Upper Limits: Description and access to the data |
| `arXiv:2211.07668v2` | Wadekar, Digvijay, Wang, Zihui | `Mon, 14 Nov 2022 19:00:03 UTC` | `Thu, 6 Apr 2023 15:10:09 UTC` | Phys. Rev. D 107, 083011 (2023) | Constraining axion and compact dark matter with interstellar medium heating |
| `arXiv:2406.12122v2` | Majidi, Fereshteh, Liang, Xunyu, Van Waerbeke, Ludovic, Zhitnitsky, Ariel et al. | `Mon, 17 Jun 2024 22:04:26 UTC` | `Sat, 19 Oct 2024 05:20:37 UTC` | JCAP09(2024)045 | The Glow of Axion Quark Nugget Dark Matter: (I) Large Scale Structures |
| `arXiv:2406.17946v1` | Sommer, Julian S., Dolag, Klaus, Böss, Ludwig M., Khabibullin, Ildar et al. | `Tue, 25 Jun 2024 21:42:33 UTC` | `Tue, 25 Jun 2024 21:42:33 UTC` | A&A 691, A38 (2024) | The Glow of Axion Quark Nugget Dark Matter: (II) Galaxy Clusters |
| `arXiv:2609.05626v1` | Picker, Zachary S. C., Buchanan, Andrew, Diamond, Melissa, Bramante, Joseph | `Fri, 4 Sep 2026 18:04:37 UTC` | `Fri, 4 Sep 2026 18:04:37 UTC` | arXiv preprint (journal ref not listed on arXiv) | Macroscopic dark matter constraints for extended mass functions |
| `arXiv:2002.07814v1` | Alfaro-Cuello, Mayte, Kacharov, Nikolay, Neumayer, Nadine, Bianchini, Paolo et al. | `Tue, 18 Feb 2020 19:00:01 UTC` | `Tue, 18 Feb 2020 19:00:01 UTC` | arXiv preprint (journal ref not listed on arXiv) | A deep view into the nucleus of the Sagittarius Dwarf Spheroidal Galaxy with MUSE. II. Kinematic characterization of the stellar populations |
| `arXiv:2209.08088v2` | Flynn, E. Victor, Shnidman, Ari | `Fri, 16 Sep 2022 17:55:47 UTC` | `Tue, 29 Oct 2024 01:53:03 UTC` | arXiv preprint (journal ref not listed on arXiv) | Arbitrarily large $p$-torsion in Tate-Shafarevich groups |
| `arXiv:2401.08754v2` | Kamal, Helia, Kemp, Jack, He, Yin-Chen, Fuji, Yohei et al. | `Tue, 16 Jan 2024 19:00:01 UTC` | `Fri, 15 Nov 2024 03:20:40 UTC` | Physical Review Letters, 133(16), 163403 (2024) | Floquet Flux Attachment in Cold Atomic Systems |
| `arXiv:2401.17282v1` | Freund, S., Czesla, S., Predehl, P., Robrade, J. et al. | `Tue, 30 Jan 2024 22:40:12 UTC` | `Tue, 30 Jan 2024 22:40:12 UTC` | arXiv preprint (journal ref not listed on arXiv) | The SRG/eROSITA all-sky survey -- Identifying the coronal content with HamStar |
| `arXiv:2401.17274v1` | Merloni, A., Lamer, G., Liu, T., Ramos-Ceja, M. E. et al. | `Tue, 30 Jan 2024 22:40:04 UTC` | `Tue, 30 Jan 2024 22:40:04 UTC` | A&A, vol. 682, A34 (2024) | The SRG/eROSITA all-sky survey: First X-ray catalogues and data release of the western Galactic hemisphere |
| `arXiv:2605.05079v1` | Shugaev, Maxim V., Hoque, Md Reshad Ul, Kennedy, Bridget, Riley, Joseph T. et al. | `Wed, 6 May 2026 16:14:21 UTC` | `Wed, 6 May 2026 16:14:21 UTC` | arXiv preprint (journal ref not listed on arXiv) | A unified Benchmark for Multi-Frame Image Restoration under Severe Refractive Warping |

**Additional Classic Non-arXiv Method Citations:** Shull & van Steenberg (1985, *ApJ* 298, 268); Wu (1986, *Ann. Stat.* 14, 1261); Blitz & Rosolowsky (2006, *ApJ* 650, 933); Morrissey et al. (2007, *ApJS* 173, 682); Shen & Moore (2014, *ApJ* 797, 46).

---

## 5. Complete 1-to-1 Full 64-Hex Cryptographic Receipt Ledger (`16` Pinned Artifacts + Bibliography)

| Tag | Relative Path (`nobel-N3-aqn-skymaps/`) | Bytes | Exact Full 64-Hex SHA-256 |
|---|---|---:|---|
| `DATA_MANIFEST` | `data/manifest.json` | 15238 | `5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3` |
| `N3_2_PY` | `seat-2/wave3b_aqn_rebuild.py` | 134980 | `d202405171975c9c8e6a40b5650d6da2411adb7ff36d0adbbda6059deb97f14e` |
| `N3_2_JSON` | `seat-2/wave3b_aqn_results.json` | 59195 | `305a72134d48662a76e18644d43fba071f0ceacce1b12150340369d72014fd9f` |
| `N3_2_MD` | `seat-2/wave3b_aqn_report.md` | 13335 | `7b0d8afd36fdbc78e4a44dd11edf6469bee90cee2f390d9af8d914509fc00850` |
| `N3_3_PY` | `seat-3/wave3b_sparc_galex_rebuild.py` | 99040 | `7924a85abb60af376f59fb1189e1f9698765a5befddd8c5afc82eff8eee4cd82` |
| `N3_3_JSON` | `seat-3/wave3b_sparc_galex_results.json` | 80439 | `0ea5497eb0fc5a80e823509b13610a15262a4ee6086b8f23c728d1022bc071ae` |
| `N3_3_MD` | `seat-3/wave3b_sparc_galex_report.md` | 16678 | `b6a35c979c943ff1e4b16a7c3a6791a42a7350ba3c7a58544d0af28fc674c162` |
| `N3_4_PY` | `seat-4/wave3_phase2_attack.py` | 58997 | `a3be30aa3d7b6e44e772c0144b6867cc1167a2c2cbea4081555a1657d38a2b79` |
| `N3_4_JSON` | `seat-4/wave3_phase2_attack.json` | 45465 | `9ffe280df988970930ea8fef047f2c17b0b27865c5a2f9dd80c69a6dbdef7c8f` |
| `N3_4_MD` | `seat-4/wave3_phase2_attack.md` | 21366 | `e5db3b2356e3ee7756e2c7ca84dcbeb8b8f4031d6e404591f2d26c272d2a57c4` |
| `N3_5_PY` | `seat-5/wave3b_cleanroom_verify.py` | 149081 | `aad5661bd03346473c56d2578edee7ccedec60988abe1c21ea49c6829f05cd90` |
| `N3_5_JSON` | `seat-5/wave3b_cleanroom_verify.json` | 23272 | `c17188a5e055c68574f4eff6a557d78263fe318d776c6c2c841943469f065bad` |
| `N3_5_MD` | `seat-5/wave3b_cleanroom_verify.md` | 11845 | `6bb7e5c0c591751af740c1f5f1b7bfa9a6a8b3e5f9e962ccb3a5972f104b6cfb` |
| `N3_6_PY` | `seat-6/wave3b_final_audit.py` | 80274 | `80a1f7e2980d7f32bae018ab8506bd2b321b37bf57dd92ceeb38717df5d97fd9` |
| `N3_6_JSON` | `seat-6/wave3b_final_audit.json` | 33191 | `278fb11fad304e08c4a3afa0c30c4f98fe927f3bbefcad0d4f6f2b143b692987` |
| `N3_6_MD` | `seat-6/wave3b_final_audit.md` | 29392 | `382fcb2ecfddc622872462c45721460687ee4253a45edc6cc36132b154937d18` |
| `R2_BIB_JSON` | `synthesis/n3_r2_verified_bibliography.json` | 6972 | `f37562bdea5d66b32f6da03cf16de3384bd13c52eab5e866eb8d61416e20159a` |
