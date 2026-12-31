# Seat N3-3 (Wild-Brain) — Wave 2B Reconciliation Report (`N3-CE-1, 3, 4, 5, 8, 9`)

- **Seat:** `N3-3 (Wild-Brain)` (Wave 2B — strictly additive reconciliation against `N3-4` Wave-2 catches; `N3-6` strictly unread; all `wave1_*` and `wave2_*` files untouched)
- **UTC Timestamp:** `2026-12-30T23:41:22Z` (runtime `12.033 s`, CPU-only `2` threads, `seed = 20261230`)
- **Provenance Discipline:** Generated **programmatically** from [wave2b_results.json](file:///d:/AIForMath/projects/astro-new-physics/nobel-N3-aqn-skymaps/seat-3/wave2b_results.json) (zero manual transcription drift; strict RFC-8259 JSON).
- **Results JSON SHA-256:** `d91b061927f3953739ce1d0886e6d46512a482393b214c8f6c92a5a574ed6119`

---

## 1. Fix of `N3-CE-1` (`31.2518x` `c1_rad != c1_plasma` Bug) & Consistent 8-Closure Reconciliation `[MODEL]`

In Wave 2, our spline matched `seat-2/wave1_aqn_engine.py`, which evaluated $F_{\rm tot}^{\rm FZ}(T)$ with $c_1^{\rm FZ} = 2^{1/3} = 1.25992$ while evaluating $\omega_{p,0}$ with $c_1^{\rm Bolt} = 0.12699$, inflating $S_{\rm pl}$-suppressed radiative cooling by $(c_1^{\rm FZ}/c_1^{\rm Bolt})^{3/2} = \mathbf{31.2518\times}$. Enforcing $c_{1,\rm rad} = c_{1,\rm pl}$ strictly restores exact $c_1$-cancellation below $\omega_{p,0}$:

| $T$ [eV] | $F_{\rm unsupp}^{\rm FZ}$ | $F_{\rm N3\text{-}2}^{\rm bug}$ | $F_{\rm Bolt}^{\rm cons}$ | $F_{\rm FZ}^{\rm cons}$ | Bug / Bolt-Cons | Bug / FZ-Cons |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.2 | `1931.997` | `69.596` | `2.227` | `2.660` | `31.252x` | `26.168x` |
| 1.0 | `1.806e+06` | `1.565e+05` | `5007.139` | `8276.602` | `31.252x` | `18.907x` |
| 5.0 | `1.688e+09` | `2.872e+08` | `9.189e+06` | `2.478e+07` | `31.252x` | `11.589x` |
| 50.0 | `3.001e+13` | `9.975e+12` | `3.192e+11` | `1.843e+12` | `31.252x` | `5.412x` |

### Consistent 8-Closure Bridge ($B = 10^{25}$, $\kappa_{\rm eff} = 0.5$) `[MODEL]`

| Closure | Dwarf WIM $T$ (`Unsupp` / `Bolt-S_pl` / `FZ-S_pl`) [eV] | Dwarf WIM `f_FUV` (`Bolt-S_pl`) | MW WIM $T$ (`Bolt-S_pl`) [eV] | Fornax ICM $T$ (`Bolt-S_pl`) [eV] | Fornax `f_eROSITA` (`Bolt-S_pl`) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `Closure_I` | `5.786` / `23.302` / `32.612` | `2.75e-03` | `4.674` | `0.3360` | `3.48e-257` |
| `Closure_II` | `0.234` / `1.109` / `1.304` | `0.02` | `1.270` | `0.3565` | `2.48e-242` |
| `N35_Coupled_Debye_FS25` | `0.166` / `1.109` / `0.964` | `0.02` | `1.270` | `0.3565` | `2.48e-242` |
| `N34_Dirac_Ceiling` | `1.044` / `3.660` / `3.059` | `0.26` | `4.016` | `1.1606` | `5.03e-74` |
| `N33_OML_52T_core` | `0.108` / `0.500` / `0.465` | `1.89e-05` | `0.705` | `0.3364` | `7.87e-257` |
| `N33_OML_39T_surf` | `0.107` / `0.491` / `0.458` | `1.47e-05` | `0.699` | `0.3363` | `6.36e-257` |
| `N34_Thermal_20T` | `0.106` / `0.477` / `0.446` | `9.98e-06` | `0.692` | `0.3361` | `4.69e-257` |
| `N32_Cl_III_10T_Spitzer` | `0.106` / `0.470` / `0.440` | `8.11e-06` | `0.688` | `0.3945` | `6.99e-219` |

**Reconciliation Verdict (`N3-CE-1/2`):** Consistent $S_{\rm pl}$ raises Closure I Dwarf WIM $T$ to `23.30 eV` (`Bolt-Cons`) / `32.61 eV` (`FZ-Cons`), raises Closure II Dwarf WIM to `1.109 eV` (`f_FUV = 1.84%`, coinciding identically with `N35_Coupled_Debye_FS25` under `Bolt-Cons`), keeps ALL four self-consistent OML/Richardson closures (`10T, 20T, 39T, 52T`) tightly clustered at `0.470`–`0.500 eV` in Dwarf WIM (`f_FUV <= 1.89e-05`), and leaves **Fornax ICM 100% Wien-dead in eROSITA** ($T \le 0.3945\,\text{eV}$, $f_{\rm eROSITA} \le 6.99e-219$ across all 7 physical closures; and $T = 1.1606\,\text{eV}$, $f_{\rm eROSITA} = 5.03e-74$ even at the unphysical `N34_Dirac_Ceiling`).

---

## 2. Reconciled 2D Leo T Calorimeter Over $f_{\rm ion} \in [10^{-4}, 3\times 10^{-2}]$ (`N3-CE-3 & N3-CE-4`) `[REAL+MODEL]`

We explicitly withdraw the Wave-1 statement that a $10\times$ lower $f_{\rm ion}$ leaves unsuppressed Closure I EUV-only excluded by $>10^3\times$: per `N3-CE-3`, lowering $f_{\rm ion}$ triggers steep exponential EUV Wien cutoff in unsuppressed Closure I. Below is the exact 2D Leo T exclusion table at $B = 10^{25}$ (`f_DM^max`, using conservative $\kappa_{\rm eff} = 0.5$ and thermally broadened $v_{\rm eff} = \sqrt{v^2 + 3 k_B T_{\rm gas}/m_p}$ — even slightly more conservative than `N3-4`'s $\kappa=1, v=15\,\text{km/s}$ benchmark), comparing Cuspy benchmark ($\rho_{\rm DM}=1.75\,\text{GeV/cm}^3, v=15\,\text{km/s}, n_{\rm H}=0.07$) against conservative `Blaña+ 2024` cored + offset ($\rho_{\rm DM}=0.45, v=20, n_{\rm H}=0.04, Z=0.03\,Z_\odot, 8000\,\text{K}$):

| $f_{\rm ion}$ | Unsupp Bench $T$ (eV) | Unsupp Bench `EUV` / `EUV+5%NT` | **Bolt-Cons $S_{\rm pl}$ Bench `EUV` / `EUV+5%NT`** | **Bolt-Cons $S_{\rm pl}$ `Blaña+24` `EUV` / `EUV+5%NT`** | **FZ-Cons $S_{\rm pl}$ `Blaña+24` `EUV` / `EUV+5%NT`** |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `1e-04` | `0.24` | `4.84e+24` / `17.01` | `82.82` / `1.39` | `8.02e+05` / `76.79` | `1.96` / `0.78` |
| `3e-04` | `0.45` | `1.80e+12` / `1.21` | `0.40` / `0.10` | `502.33` / `7.40` | `0.05` / `0.04` |
| `1e-03` | `0.89` | `3.20e+04` / `0.07` | `4.62e-03` / `3.14e-03` | `1.46` / `0.41` | `2.45e-03` / `2.05e-03` |
| `3e-03` | `1.67` | `2.04` / `4.52e-03` | `1.79e-04` / `1.48e-04` | `0.03` / `0.02` | `2.12e-04` / `1.83e-04` |
| `1e-02` | `3.31` | `2.10e-03` / `2.18e-04` | `9.41e-06` / `8.16e-06` | `7.31e-04` / `6.11e-04` | `1.72e-05` / `1.49e-05` |
| `3e-02` | `6.21` | `2.27e-05` / `9.68e-06` | `8.15e-07` / `7.06e-07` | `5.03e-05` / `4.36e-05` | `2.14e-06` / `1.82e-06` |

- **Leo T Survival Boundary:** Under consistent `Bolt-Cons S_pl` + conservative `Blaña+ 2024` cored/offset halo ($\kappa_{\rm eff} = 0.5$), Closure I (`f_DM = 0.6`) remains excluded by **`821x`** at $f_{\rm ion} = 10^{-2}$ (`EUV-only` `7.31e-04`), by **`23.4x`** at $f_{\rm ion} = 3\times 10^{-3}$ (`EUV-only` `0.03`; `2835x` under `FZ-Cons`), and by **`1.47x`** down to $f_{\rm ion} = 10^{-3}$ with the 5% non-thermal $e^\pm$ floor (`EUV+5%NT` `0.41`), while losing EUV-only exclusion at $f_{\rm ion} = 10^{-4}$. Under `Blaña+ 2024` (`8000 K`, $Z=0.03\,Z_\odot$), our Leo T elastic-Macro aerodynamic drag limit relaxes from `11.2` to **`187.8 cm^2/g`** (compared to `264.3 cm^2/g` under `N3-4`'s multiplicative cooling envelope).

---

## 3. Fix of `N3-CE-5`: Real SPARC × GALEX Overdispersion-Inflated & Cluster-Robust NKOP Bounds + `S_FN` Scope `[REAL]` + `[SYNTHETIC CALIBRATION]`

Directly confirming `N3-CE-5`, raw photometric covariance on the `34` real SPARC × `Bouquin+ 2018` dwarfs yields median single-galaxy background $\chi^2_{\nu,\rm bg} = \mathbf{57.9}$ (and `6.73` under our Wave-2 cirrus covariance; median empirical inflation factor `2.59x`). Below we report BOTH raw Mode A and empirically overdispersion-inflated (`sqrt(max(1, chi2_nu_bg))` per galaxy + Birge guard) Mode A, **Mode B (primary, independent per-galaxy nuisances, with BOTH per-bin inflated AND galaxy-level Leave-One-Galaxy-Out Jackknife cluster-robust SE immune to intra-galaxy radial residual correlation)**, and **Mode C (outer disk $r \ge 1.5 R_d$)** across `34` real dwarfs (`B = 10^25`, `f_ion = 0.05`) using consistent `c1_rad == c1_plasma`:

| Consistent Microphysics Model | Max Pred. CU (`f_DM=1`) | Mode A Raw $\chi^2_{\rm red}$ / $z$ | Mode B Infl. $\chi^2_{\rm red}$ / $z$ / `f_DM_95` | **Mode B Jackknife $z_{\rm rob}$ / `f_DM_95_rob`** | Mode C Outer Infl. `f_DM_95` | `N_MC=500` Cov. (Null / $3\sigma$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `Closure_I_unsupp_FZ` | `1.73e+08` | `403.4` / `+25.1` | `0.99` / `-0.70` / `1.76e-04` | `-0.18` / **`6.71e-04`** | `9.11e-03` | — |
| `Closure_I_cons_Bolt` | `5.74e+05` | `403.4` / `-11.8` | `0.99` / `-3.64` / `0.11` | `-0.28` / **`1.42`** | `0.64` | `95.4%` / `95.8%` |
| `Closure_I_cons_FZ` | `7.76e+05` | `403.4` / `-19.1` | `0.99` / `-3.87` / `0.09` | `-0.28` / **`1.25`** | `0.39` | — |
| `Closure_II_cons_Bolt` | `362.09` | `403.4` / `+114.9` | `0.99` / `-1.58` / `868.48` | `-0.19` / **`7354.60`** | `7467.18` | `94.2%` / `94.2%` |
| `Closure_II_cons_FZ` | `1241.21` | `403.4` / `+71.1` | `0.99` / `-3.40` / `177.58` | `-0.27` / **`2224.62`** | `761.72` | — |
| `Closure_III_cons_Bolt` | `1.17` | `403.4` / `+137.7` | `0.99` / `+3.70` / `2.23e+06` | `+3.34` / **`2.31e+06`** | `1.91e+06` | — |

- **Key Consistent-Physics & Cluster-Robust Result (The FUV–EUV Seesaw):** After per-galaxy overdispersion inflation (`Mode B chi2_red = 0.99`, `N_MC = 500` coverage `94.2%`–`95.8%`, strictly inside `[92%, 98%]`), `Closure_I_unsupp_FZ` (`B = 10^25`, `f_ion = 0.05`) is excluded at `f_DM < 1.76e-04` — and remains excluded by `>10^3x` even under galaxy-level Leave-One-Galaxy-Out Jackknife (`z_rob = -0.18`, **`f_DM < 6.71e-04`**). Once consistent $S_{\rm pl}$ is enabled, raising $T_{\rm AQN}$ to `23–33 eV` drains `>99%` of Closure I power out of GALEX FUV (`max_pred_CU` drops `300x`) and dumps it into EUV (where Leo T strengthens by `10^2–10^5x`!): on real GALEX dwarfs, per-bin inflated Mode B still gives `f_DM < 1.10e-01` (`Bolt-Cons`) / `< 9.10e-02` (`FZ-Cons`) and outer-disk Mode C gives `< 0.64` / `< 0.39`, whereas galaxy-level LOO Jackknife absorbs single-galaxy dominance (collapsing `z` from `-3.64` to `-0.28`) and relaxes the cluster-robust 95% ceiling to **`f_DM < 1.42`** (`Bolt-Cons`) and **`< 1.25`** (`FZ-Cons`, right at the `f_DM = 1` boundary; at `f_ion = 0.01`, Mode B inflated `< 3.08e-01` / `< 2.19e-01`, Jackknife-robust `< 3.83` / `< 2.90`). Thus GALEX NKOP firmly excludes unsuppressed Closure I, while Leo T EUV calorimetry cleanly carries the consistent-$S_{\rm pl}$ Closure I exclusion. Meanwhile, fixing `N3-CE-1` lifts `Closure II (Bolt-Cons)` to `362.1 CU` (Mode B inflated `f_DM_95 = 868.5`, Jackknife-robust `7354.6` — unconstrained, zero detection claim; `Closure_III` `theta_hat ~ 1.5e6` is `10^6x` above `f_DM = 1`, pure background mismatch).
- **Honest `S_FN` Scope (`N3-CE-5`):** Directly checking `r > R_d` on our `34` real SPARC dwarfs (`N = 34` with `>=5` FUV/NUV bins) confirms **`29.4%` (`10/34`) redden outward** and **`20.6%` (`7/34`) exceed $+2\sigma$** (led by `UGC07577` at `+12.79 sigma`). Therefore $\mathcal{S}_{\rm FN}$ rules out ONLY **universal/stacked** AQN outward reddening across the dwarf population (median $\mathcal{S}_{\rm FN} = -0.062 < 0$), NOT individual outer-disk reddening driven by stochastic O-star IMF truncation.

---

## 4. Honest Scoping of `N3-CE-8/9` (Gaia DR3 Orbital DM-Dose Tomography) `[REAL]`

- **Formal Scope Withdrawal (`N3-CE-9`):** Wave-1 claim that negative orbital-tomography z_orb < 0 above 1.05 M_sun is an astrophysically unique opposite-sign discovery discriminator is formally withdrawn per N3-CE-9 (double-WD merger clock-reset produces mean Z = -3.54 on Macro=0 skies).
- **Direct Verification on Real `O'Brien+ 2024` 40 pc Data:** Magnetic/DQ merger-product signatures jump from **`14.3%`** (`0.95–1.05 M_sun`, `N = 21`, median cooling age `1.98 Gyr`) to **`50.0%`** (`>= 1.05 M_sun`, `N = 20`, median age `1.03 Gyr`), directly confirming `N3-4`'s merger clock-reset mechanism above `1.05 M_sun`.
- **Surviving Scoped Role:** Real 103,200-orbit Gaia DR3 orbital tomography is retained strictly as an IMF-free null consistency check and conservative upper-limit diagnostic anchored to canonical single-star C/O WDs (0.95-1.05 M_sun), with Q-masked v_pec-matched >1.05 M_sun reported only as a supplementary null consistency check.
  - **Anchored `103,200`-orbit Gaia DR3 Canonical C/O (`0.95–1.05 M_sun`) Null Consistency:** Full (`N=4,639`): `z_orb = +6.43`; volume-limited `d <= 100 pc` (`N=390`): `z_orb = +1.67`; peculiar-speed-matched `v_pec in [50,120]` (`N=736`): `z_orb = +1.26`; supplementary Q-masked `v_pec`-matched `[1.05, 1.25)` (`N=361`): `z_orb = +0.55` (`p_MW = 0.951`).
  - **Eddington-Protected (`e_MassH`-cleaned, `N3-CE-8`) Canonical C/O Checks (`hi` vs `lo` $v_\perp$ quartile):**
    - `CO_eMassH_le_0p05` (`N = 248`): med age hi/lo $v_\perp$ = `2.10` / `0.59 Gyr`, Welch `z = +7.20` (`p_MW = 2.47e-14`) — strictly positive (older at higher speed; zero Macro age inversion).
    - `CO_MassH_plus_1sig_le_1p05` (`N = 349`): med age hi/lo $v_\perp$ = `2.19` / `0.67 Gyr`, Welch `z = +6.96` (`p_MW = 6.59e-15`) — strictly positive (older at higher speed; zero Macro age inversion).
    - `CO_H_preferred_chisqH_le_chisqHe` (`N = 3278`): med age hi/lo $v_\perp$ = `2.33` / `1.33 Gyr`, Welch `z = +15.65` (`p_MW = 1.49e-60`) — strictly positive (older at higher speed; zero Macro age inversion).
