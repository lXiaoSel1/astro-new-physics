# Topic N3 (Macroscopic Dark Matter / AQNs) — Wave-3B Codex Round-2 Submission Dossier

> **Generated (UTC):** `2026-12-31T05:53:25Z` | **Codex Round-1 Baseline:** `41 / 100` (Reject & Resubmit, `40` defects; [`codex_audit_N3_round1_gpt63_astra_max_20261231.md`](file:///d:/AIForMath/projects/astro-new-physics/synthesis/codex_audit_N3_round1_gpt63_astra_max_20261231.md), `SHA-256: 4aa849dd19acd63f...`)
> **Raw-Data Recomputed Technical Readiness:** `overall_ok = True` (`M1=PASS`, `M3=PASS`, `M4=PASS`, `M5=PASS`, `SPARC=PASS`, `N3-5=PASS`, `N3-6=PASS`)
> **Unblinded Internal Pre-Audit Assessment (`N3-6`, non-gameable, ZERO gate-derived increments):** `77 / 100` (`Physics 19/25`, `Real Data 17/25`, `Stats/Verification 20/25`, `Honesty/Repro 21/25`; realistic target venue: *Physical Review D / JCAP (focused AQN radiation-SPARC paper + separate WD penetration/survival paper; NOT PRL/ApJL)* — NOT *PRL / ApJL*).
> **Scope & Governance Hygiene (Codex §7 & #40):** Internal priority-check preambles are omitted; all 6 Priority-0 overclaims and Red-Team `KILL-1..7` findings have been explicitly withdrawn or narrowed; all authoritative Wave-3B scripts are 100% standalone reading ONLY SHA-256-verified raw files in `data/`.

---

## 1. Explicit Withdrawals & Scope Narrowings Since Round 1 (Priority-0 + `KILL-1..7`)

1. **Withdrawn — Leo T frequentist `9.0449e-5` bound (`Codex #7, #8, KILL-4`):** Prior-averaged Bayesian coverage collapses to `48.67%` (`146/300`) at fixed `f_ion = 0.003` and `79.33%` (`238/300`) at `0.004`. Under gas-state-consistent cooling + emission (`F_anti = 0.6`, `200 g`), Leo T exclusion vanishes completely (**`0/6` `f_ion` points**) under Perturbed `Blaña+ 2024` + self-consistent `FS22` AND under ballistic `Closure II` (`0/6`), surviving only in the double-optimistic `(Closure I GLZ19 + FZ08)` corner.
2. **Withdrawn — Observational diffuse `eROSITA-DE DR1` limits (`Codex #19, #20, #22`):** Both the Leo T thermal `2.335e-6` limit and Fornax `MLBkg1/MLExp1` proxy profile are completely withdrawn (`0` cataloged point sources `!= 0` diffuse photons; `10.71` expected bkg counts in `3'`). `eROSITA-DE DR1` is scoped strictly to catalog hygiene (`12,247` clusters incl. `1` Virgo boundary `1e16 M_sun` and `13` `z<0.02` NaN rows) plus theoretical X-ray luminosity forecasts (`Tubín-Arenas et al., arXiv:2401.17305v1`).
3. **Withdrawn — Hardcoded `560x` O/Ne bias & precision O/Ne PDE exclusion (`Codex #23, KILL-1`):** Exact isochoric diagnostics show $P_{\rm rad}/P_{\rm deg} = 2.728 / 5.321$ (`6.525 / 12.948` with $e^+e^-$ pairs) at `1e7 g/cm^3` (`5.5 / 6.5 GK`), invalidating the 1D isochoric PDE at low density, and a `T_hot in [4.5, 10.0] GK` sweep at `1e9 g/cm^3` varies `O/Ne / C/O` by `1,841x` (`1937x -> 1.05x`). Downgraded to a qualitative order-of-magnitude sensitivity warning.
4. **Withdrawn — Universal `(1-g)`-independent WD No-Go Theorem (`Codex #25, KILL-2`):** Replaced by an explicit **Conditional Survival Theorem (`H1–H5`)** requiring non-increasing `f_ann(rho)` (`H3`), demonstrated directly by an exact crust-drag-surviving `1e6 g` piecewise-coupling counterexample on mass-matched `1.05 M_sun` (`16.38x` Fedderke ignition threshold).
5. **Withdrawn — `402.16x Picker+26` & `514.61x SS20` exposure claims & `OB24` mixed-column Tier-A (`Codex #27, #34, KILL-3`):** Exact `Picker+ 2026` Table I sum is `39.196 Gyr` (`N = 9` stars); Tier-A `O'Brien+ 2024` stars now use strictly consistent `(Massc, Agec)` pairs (`WDJ072251`: `Massc=1.014, Agec=9.01`; `WDJ131924`: `Massc=0.987, Agec=6.33`); Gaia `[0.95, 1.05)` is honestly titled *nominal mass-selected C/O candidate sample* with `mu_95 = 3.213866` explicitly labeled as nuisance-marginalized (Cousins–Highland).
6. **Withdrawn — Refutation of `Murthy+ (2026)` & `SPARC x GALEX FS22 (200 g)` unconditional exclusion (`Codex #16, #17, KILL-5..7`):** Galactic-pole audit is framed strictly as a spatial-covariance & dust-foreground caution (`Murthy+ 2010/2014` credited); `SPARC x GALEX` GALEX passbands are unit-normalized (`1 CU -> 1.000000`); `Closure_I_FS22_repaired_c1FZ (200 g)` is downgraded to baseline-only conditional sensitivity (`0.247` baseline, but `2.752 > 1` at `f_ion = 0.01` and `78.83%` coverage under `60%` negative-projected `Blitz–Rosolowsky` SFR).

---

## 2. Verified Surviving Scientific Pillars (100% Rendered From Raw JSONs)

| Pillar / Audit Suite | Quantitative Results (Rendered Strictly From Raw JSONs) | Clean-Room `N3-5` Agreement | Status |
|---|---|---|---|
| **P1: AQN Electrosphere, Fixed `-i*zeta*xi'` Mie & Exact `Sommer+24`** | $I_{\rm Gould} = 59.963278319716$ (`+3.614%` vs `60`), `FZ08` E-cons `9.99e-15`, `FS22` E-cons `2.25e-13` (`N3-2`) / `8.12e-13` (`N3-3`), fixed imp vs full complex Mie `<= 2.27e-08`, Leo T `200 g` `FS22` `863.36x` EUV drop, `Sommer+24` $f_X = 0.0251378217$ (`2.6716x` fix) | 60-digit BH Mie vs `N3-2`: `1.96e-16`; `N3-3` `m=15+15i, x=3`: `1.20e-16` | `PASS` |
| **P2: `SPARC x Bouquin+18` (`34` Dwarfs) Design-Weight Wu LOO (`F_anti=0.6`)** | Unit-norm `box268` (`err=0.0e+00`) & `morrissey07` (`err=0.0e+00`); `Cl1_FZ08_unsupp (200 g)` = **`6.210794e-04`** (all 14 variants `<= 1.724509e-02`); `Cl1_FS22_c1FZ (200 g)` = `0.247042` baseline, fragile `2.7518` at `f_ion=0.01`; `12/12` null FPR `3.67%–6.50%`, `6/6` `U_pub` cov `93.50%–97.00%` | `N3-5` clean-room `FZ08`: `2.54e-08`, `FS22`: `1.86e-06`, fresh `N_MC=2000` FPR `4.10–4.80%`, `111/111` CP err `0.00e+00` | `PASS` |
| **P3: Mass-Matched WD Survival Theorem (`H1–H5`), Tier-A `OB24` & 40-Bin Gaia** | Exact `1.050000 M_sun` Salpeter GR TOV: $\rho_c = 4.855190e+07\,\mathrm{g/cm^3}$, $M_{\min}^{\rm Fed} = 3.31560e+07\,\mathrm{g}$; 1D C/O PDE (`0.87–2.09x` vs Fedderke+20); Tier-A `WDJ072251` (`Massc=1.014, Agec=9.01`): `2.1596e-05 cm^2`; `WDJ131924` (`0.987, 6.33`): `4.3920e-05 cm^2`; `GF21` Q-branch `1,076/2,455` = `43.8289%`; 40-vs-64-bin diff `1.28%` | TOV max rel err `0.00e+00`; `17/17` raw `data/` SHA-256 exact; `6/6` negative controls caught | `PASS` |
| **P4: Scratch Literature Benchmarks & Galactic-Pole Spatial Audit** | `WW23` 6D MC err `2.598e-03` (`sigma/M <= 3.145 / 1.271 cm^2/g`); `Picker+26` Table I exact sum `39.196 Gyr`; `Murthy+10` (`FUV>0`: `343/374`): unblocked `6.3123 sigma` -> 12-sector `t = -2.8491`, `p = 0.01103`; `Murthy 2025` boxes aligned (`161.64 / 60.93 / 30.92 CU`) | Exact cross-seat match `N3-5 == N3-2 == N3-3`; `462/462` parsed MD table cells zero drift | `PASS` |

---

## 3. Six Honest Residual Caveats & Two `N3-5` Precision Notes (Disclosed Openly)

1. **Unresolved AQN Electrostatic Capture Microphysics:** Aggressive `Closure I (GLZ19)` exclusions disappear under ballistic `Closure II` (`0/6` Leo T, `>4.9e3` SPARC); our paper frames Closure-I bounds strictly as conditional microphysical exclusions.
2. **Reduced 1-Zone Leo T Model:** No self-consistent `CLOUDY` photoionization equilibrium; fixed-`f_ion` noise test holds `eta_heat` fixed (supplemented by `+/-30%` sensitivity audit).
3. **SPARC Radial HI & Off-Template SFR:** Radial HI uses exponential model profiles; `60%` negative-projected `Blitz & Rosolowsky (2006)` off-template SFR lowers `FZ08` design-weight coverage to `83.83%` (still `100% < f_DM = 1`), and degrades `FS22` to `78.83%`.
4. **WD Hadronic Pion-Containment Proxy:** Bethe–Bloch + EM shower containment uses standard hadronic pions (internal CSC surface conversion unmodeled; theorem brackets up to `f_dep = 1.0`).
5. **Tier-B Gaia Ensemble Population Scope:** Lacks historical birth-rate/ascertainment model (`4,290/4,639 = 92.48%` cross `1.05 M_sun` at `+1 sigma`; `305` strict H-guarded C/O stars give `26.37x` weaker `M_X_max`; marginalized `mu_95 = 3.2139` undercovers `< 92%` for fixed `nu < 0.7859`).
6. **Immutable `data/manifest.json` Collection Timestamps & Two `N3-5` Precision Notes:**
   - Legacy immutable `data/manifest.json` records collection-level UTC rather than per-file retrieval timestamps (exact `request_date` headers sit inside raw VizieR TSV files).
   - **`N3-5` Precision Note A (`N3-3` `mie_D_downward` at `x_M = 0.01`):** `N3-3` initializes `D_{lmax+40} = -1j` at `lstart = 61 << |m*x| = 9799`, leaving `1.795e-05` (`0.0018%`) residual at `x_M = 0.01` (`N3-2` matches 60-digit BH Mie to `1.96e-16`), decaying to `1.70e-11` in GALEX FUV (`x_M ~ 20`) with zero bound impact (`N3-5` clean-room `FS22 200 g` agrees to `1.86e-06`).
   - **`N3-5` Precision Note B (`N3-2` Anti-Macro Sharp Onset Cliff at `3e13 g`):** Right on the discontinuous ablation cliff (`1e13 -> 0`, `3e13 -> 1.12e10`), `N3-5`'s `DOP853` (`512`-pt, `s_max/40`) gives `1.1175e10` (`2.8761e-10`) vs `N3-2`'s `RK45` (`384`-pt, `s_max/35`) `1.1301e10` (`2.8438e-10`, `1.14%` step sensitivity), tightening to `0.13%` at `1e14 g` and `1.61e-5` at `1e23 g` (and `1.22e-4` on Tier-A `OB24`, `7.92e-5` on 40-bin Tier-B). No universal `< 1e-6` precision claim is made.

---

## 4. Complete 1-to-1 Disposition of All 40 Codex Round-1 Defects (`N3-6` Registry)

| ID | Sev | Topic | Wave-3B Status | Resolution Summary |
|---|---|---|---|---|
| `#1` | `BLOCKER` | Closure I Coulomb deflection vs ballistic capture | `SCOPED_AND_BRACKETED` | Explicitly bracketed Closure I (GLZ19) vs ballistic Closure II vs OML-Rich Closure III; Leo T & SPARC report 0/6 and >4.9e3 non-exclusion under ballistic Cl.II; Regime-I exclusion explicitly scoped as conditional on aggressive GLZ19 capture. |
| `#2` | `MAJOR` | Shared magnetic Mie +i*zeta sign error | `FIXED_VERIFIED` | Fixed to -i*zeta*xi_l' AND upgraded to full complex-index Bohren-Huffman (x_M=400); N3-2 matches 60-digit mpmath to 1.96e-16 across [0.01,400]; N3-3 matches m=15+15i,x=3 to 1.20e-16 (minor 1.795e-5 residual at x=0.01 decaying to <2e-11 in FUV disclosed). |
| `#3` | `MAJOR` | FS22 spectral conservation 7.08e-4 fail at 10 eV | `FIXED_VERIFIED` | Unified quadrature & x_M=400 switch drives FS22 disjoint band-sum conservation to 2.25e-13 (N3-2) and 8.12e-13 (N3-3). |
| `#4` | `MAJOR` | 1.87x EUV boost incomplete vs 860x self-consistent suppression | `FIXED_VERIFIED` | Self-consistent FS22 Leo T feedback (T=2.2250 eV, 863.36x EUV suppression = 1.158e-3x FZ08) explicitly computed, verified to 5.24e-10, and propagated into full Leo T table (0/6 exclusions under Blana+24+FS22, KILL-4). |
| `#5` | `MAJOR` | Gould (+3.614% vs +3.678%) & c1 (31.25x vs 1.653x) overstated | `FIXED_VERIFIED` | Both denominators (+3.61413% vs 60; +3.67758% vs I_Gould) and consistent FZ/Bolt 1.6530x at 1 eV explicitly distinguished. |
| `#6` | `MINOR` | 'Extinguished everywhere' overstates FS22 | `FIXED_VERIFIED` | Universal extinction phrase removed; nonzero DDO154_WIM_fion0p1 f_FUV = 3.633e-3 explicitly reported. |
| `#7` | `BLOCKER` | Leo T 95% coverage fails (58.67% fixed-nuisance) | `WITHDRAWN_AND_FIXED` | Priority-0 withdrawal of 9.0449e-5 frequentist claim; N3-2 independently reproduces prior-avg failure (48.67% at f_ion=0.003) and reframes Leo T strictly as a conditional sensitivity diagram (fixed-f_ion noise check 96.0% explicitly notes fixed eta_heat). |
| `#8` | `MAJOR` | Inconsistent extreme Leo T gas states (7500K/0.07 vs 6000K/0.04) | `FIXED_VERIFIED` | Enforced exact gas-state consistency (Perturbed Blana+24 at 7500 K, n_H=0.04 cm^-3) and audited old 3.133x discrepancy explicitly. |
| `#9` | `MAJOR` | Simplified cooling & constant 35% EUV heating | `UPGRADED_WITH_CAVEAT` | Implemented Shull & van Steenberg (1985) energy-dependent f_heat(Ee, x_e) + optical depth tau(E)=(1-f_ion) N_HI sigma_0 (I_H/E)^3. Caveat retained: 1-zone reduced model without self-consistent CLOUDY photoionization-recombination equilibrium. |
| `#10` | `MAJOR` | Inconsistent F_anti = 0.6 conventions across seats | `FIXED_VERIFIED` | Unified F_anti = 0.6 consistently across N3-2 Leo T, N3-2 anti-Macros, and N3-3 SPARC x GALEX (16.73-500 g). |
| `#11` | `MAJOR` | FUV-EUV seesaw conditional & mass-mismatched (16.7 vs 100-500 g) | `FIXED_AND_SCOPED` | Full 16.73, 100, 200, 500 g mass sweep computed in N3-3 with F_anti=0.6; seesaw explicitly scoped as conditional model comparison under Closure I. |
| `#12` | `BLOCKER` | 8 Wu null-coverage cells used wrong unclamped estimator | `FIXED_VERIFIED` | Explicitly separated null 1-sided discovery FPR (target 5%), 2-sided CI, and clamped U_pub interior boundary coverage (target 95%), recognizing P(U_pub >= 0 | theta=0) = 1 identically. |
| `#13` | `MAJOR` | Conditional/tautological Wu injections & uncalibrated 5th model | `FIXED_VERIFIED` | Upgraded to 4 independent RNG streams, 6 models calibrated at actual published U_pub (capped at physical f_DM <= 1), plus KILL-7 negative off-template SFR/dust UL coverage at theta=U_pub; N3-5 independently verified on fresh seed N_MC=2000. |
| `#14` | `MAJOR` | Frozen leverage cap not refit inside LOO | `FIXED_VERIFIED` | Implemented inside-LOO full refit AND resolved the resulting 9-galaxy singular cliff (KILL-6) via Deterministic Design-Weight Wu LOO (zero response s_{2,f} feedback: FPR 3.67-6.50%, U_pub cov 93.50-97.00%; N3-5 fresh N_MC=2000 confirms 4.10-4.80% / 94.95-96.35%). |
| `#15` | `MAJOR` | SPARC gas-richness selection, model HI profiles & Seat-2 31-gal mismatch | `PARTIALLY_FIXED_SCOPED` | Removed discordant Seat-2 31-gal SPARC loop; added strict gas-richness subsets (f_gas>=0.50: 24 gal; M_HI/L_3.6>=1: 14 gal; Q=1: 13 gal) & 14-var systematics incl. FS22 (200 g) with unit-normalized 268 A & Morrissey+07 passbands (KILL-5). Caveat: radial HI remains exponential model profile, and 60% negative off-template SFR degrades FZ08 design cov to 83.83% (100% < f_DM=1). |
| `#16` | `MAJOR` | Pole statistic does not refute Murthy+ 2026 (6.31 sigma, spatial corr.) | `WITHDRAWN_AND_FIXED` | Priority-0 withdrawal of Murthy+ 2026 refutation; exact 6.3123 sigma & 12-sector spatial block t=-2.8491 (p=0.01103) adopted across N3-2/N3-3/N3-5 strictly as a foreground & spatial-covariance warning. |
| `#17` | `MINOR` | Incompatible Murthy 2025 dust spread definitions (p90-p10 vs min-max) | `FIXED_VERIFIED` | All 3 Murthy 2025 boxes aligned 100% across N3-2, N3-3, and N3-5 with BOTH p90-p10 (161.64 / 60.93 / 30.92 CU) and min-max (317.15 / 105.92 / 73.51 CU). |
| `#18` | `BLOCKER` | Leo T thermal eROSITA 2.335e-6 lacks photon likelihood | `WITHDRAWN` | Priority-0 complete withdrawal of 2.3353e-6 observational limit; deferred pending raw photon/exposure maps (Tubin-Arenas+ 2024). |
| `#19` | `BLOCKER` | Fornax surface-brightness profile is catalog-background proxy | `WITHDRAWN` | Priority-0 complete withdrawal of Fornax diffuse proxy likelihood; retained strictly verified Bulbul+24/Merloni+24 catalog hygiene. |
| `#20` | `MAJOR` | Fornax nonlinear clumping perturbation negligible leverage | `WITHDRAWN` | Withdrawn together with the proxy Fornax diffuse profile (#19). |
| `#21` | `MAJOR` | Sommer+24 nonthermal f_X omitted x^(1/3)/Gamma(4/3) (2.67x error) | `FIXED_VERIFIED` | Fixed to exact incomplete gamma P(4/3,2.3/30)-P(4/3,0.2/30) = 0.02513782166 (quad err 7.77e-16, N3-5 & N3-6 verified). |
| `#22` | `MINOR` | Bulbul 1,805 missing masses & Virgo clamping wording | `FIXED_VERIFIED` | Explicitly reported 12,247 total, 1 boundary 1e16 Virgo entry, 1,805 missing masses (incl. 13 low-z), 10,441 clean, and 847 unique Merloni sources. |
| `#23` | `BLOCKER` | 560x O/Ne bias imposed by construction | `WITHDRAWN_AND_AUDITED` | Priority-0 complete withdrawal of hardcoded 560x claim; replaced with isochoric-validity-audited 1D O/Ne PDE sweep exposing isochoric breakdown at 1e7-4.86e7 g/cm^3 and 1942x->1.05x T_hot sensitivity at 1e9 g/cm^3 (KILL-1: strictly exploratory warning, NOT a headline exclusion). |
| `#24` | `MAJOR` | No-Go stellar masses mislabeled (1.0165 vs 1.05 M_sun) | `FIXED_VERIFIED` | Solved exact mass-matched Salpeter GR TOV (1.050000 M_sun -> rho_c=4.85519e7, Sigma_c=8.31291e15, M_min=3.31560e7 g PDE / 9.36079e8 g TW92; N3-5 err 0.00e+00), including patching stale 3.87e7 in counterexample (KILL-2). |
| `#25` | `BLOCKER` | Mass conservation alone does not prove universal no-go theorem | `SCOPED_AND_FIXED` | Priority-0 withdrawal of universal wording; restated as Conditional Survival Theorem with explicit H1-H5 hypotheses (requiring constant/non-increasing f_ann) + exact mass-matched 1.05 M_sun crust-drag counterexamples (1e4 g fails 0.750x at 0.5*rho_c; 1e6 g survives drag & ignites 16.38x, KILL-2). |
| `#26` | `BLOCKER` | Pion/CSC-meson stopping asserted without transport calculation | `FIXED_WITH_CAVEAT` | Implemented Bethe-Bloch CSDA + hadronic interaction + Rossi-Greisen EM shower containment (R_trig/L_95_EM = 938-3107, deriving f_dep = 0.606 w/ 1/3 axion or 0.909 w/o axion). Caveat retained: standard hadronic pion spectrum proxy (internal CSC surface conversion unmodeled; theorem also brackets f_dep=1.0 ceiling). |
| `#27` | `MAJOR` | Claimed PDE threshold was sparse 4-point interpolation | `FIXED_VERIFIED` | Implemented genuine 1D cylindrical BDF diffusion-reaction ignition PDE (Nr=32, N3-5 verified at Nr=44 to 0.27%) matching Fedderke+20 C/O literature within 0.87-2.09x across 1e7-1e10 g/cm^3. |
| `#28` | `BLOCKER` | WD survival likelihood lacks historical risk set (ascertainment bias) | `BIFURCATED_TIER_A_B` | Separated into ascertainment-free Tier-A individual old OB24 C/O WDs (WDJ072251 consistent Massc=1.014, Agec=9.01 -> 2.160e-5 cm^2; column-invariant WDJ131924 Massc=0.987, Agec=6.33 -> 4.392e-5 cm^2; KILL-3) vs conditional Tier-B Gaia ensemble (explicitly scoped as lacking historical birth-rate/selection forward model). |
| `#29` | `MAJOR` | Nominal mass selection != verified C/O (4290/4639 cross 1.05, 1219 He chi2) | `FIXED_VERIFIED` | 'Verified C/O' removed; exact 4290/4639 (+1sig), 1219/4639 (He chi2), 60 hot-extrapolated stars audited; strict H-best + uncertainty + Teff-guarded Tier-B subset (305/4639 = 6.57% stars -> 26.37x weaker M_X_max = 1.333e22 g) published explicitly. |
| `#30` | `MAJOR` | Q-branch 45.25% literal vs 43.8289% exact CMD | `FIXED_VERIFIED` | Corrected to exact 1,076 / 2,455 = 43.8289% everywhere (N3-2, N3-5, N3-6 raw recomputation match); no-Q CMD stripping verified cleanly. |
| `#31` | `MAJOR` | 11-bin chord unconverged (27% off 40-bin) | `FIXED_VERIFIED` | Demonstrated explicit 4 -> 8 -> 16 -> 40 -> 64 bin mesh convergence (40 vs 64 rel diff = 1.28%); upgraded Tier-B to 40-bin (sigma_min = 8.2770e-6 cm^2, M_max = 3.5149e23 g; N3-5 err 7.92e-5). |
| `#32` | `MAJOR` | Anti-Macro 90-step onset 57% off at 3e13 g | `FIXED_WITH_PRECISION_NOTE` | Replaced 90-step Euler with adaptive solve_ivp + event detection (3e13 g -> 2.8438e-10 vs N3-5 2.8761e-10 = 1.14% sharp-cliff step sensitivity transparently disclosed; 1e14 g -> 2.9500e-10). |
| `#33` | `BLOCKER` | Gaia coverage used different estimator / mu_95 / belt | `FIXED_AND_EXPOSED` | Matched calibration uses exact production 40-bin elastic & adaptive 1e14 g anti-Macro exposures + exact mu_95 = 3.213866 (95.67% / 94.33% marginalized), AND explicitly exposes fixed-nu undercoverage below nu = 0.7859 (89.46% analytic at nu=0.70, KILL-3). |
| `#34` | `MAJOR` | Picker 27 Gyr & 402.16x / 514.61x comparisons factually wrong | `WITHDRAWN_AND_FIXED` | Priority-0 withdrawal of 402.16x & 514.61x claims; exact Picker+ 2026 Table I sum 39.196 Gyr & 90% CL (mu=2.3026) single-star benchmark (3.1594e-5 cm^2, 1.4038e20 g) reproduced in Module 2 & 5. |
| `#35` | `MAJOR` | 5 material references omitted (1903.12190, 2111.08025, 1805.07381, 2306.14981, 2401.17305) | `PENDING_R2_DOSSIER` | Referenced in Wave-3B code/reports (Tubin-Arenas+24, Wadekar+21/23, Fedderke+20); MUST be embedded with full equation-level attribution in the new Wave-3B Codex Round-2 submission dossier before external launch. |
| `#36` | `MINOR` | arXiv initial vs audited revision UTC & journal status conflated | `PENDING_R2_DOSSIER` | MUST separate initial posting UTC, audited version/revision UTC, and journal status in the new Wave-3B Codex Round-2 dossier bibliography. |
| `#37` | `BLOCKER` | Computational package not dependency-complete (cross-seat/old-wave imports) | `FIXED_WITH_MANIFEST_NOTE` | N3-2, N3-3, and N3-5 Wave-3B scripts are 100% standalone reading ONLY raw data/ files (0 cross-seat or prior-wave imports, AST verified). Legacy immutable data/manifest.json lacks per-file retrieval timestamps (disclose openly + note VizieR TSV request_date headers). |
| `#38` | `BLOCKER` | G7 <1e-6 relaxed post-lock & 17-row selective reporting | `REMEDIATED_BY_HONEST_PRECISION` | Dropped universal '<1e-6' & '17/17' rhetoric; exact per-module precision reported transparently including N3-3 1.795e-5 x=0.01 Mie residual (<2e-11 in FUV), N3-2 1.14% 3e13 g cliff sensitivity, 1.22e-4 OB24 Tier-A diff, and 7.92e-5 40-bin diff. |
| `#39` | `MAJOR` | Published benchmark reproduction used literal stored numbers | `FIXED_VERIFIED` | 3 independent benchmarks recomputed from scratch with zero hardcoded limits: Wadekar & Wang (2023) 6D MC (err 2.60e-3), Majidi+ (2024) scaling (2.00e-15), and Picker+ (2026) Table I (39.196 Gyr + 90% CL benchmark). |
| `#40` | `MAJOR` | Seat N3-6 unblinded gate-derived score procedurally invalid | `FIXED_IN_THIS_AUDIT` | Eliminated gate-derived boolean scoring & false 'blind' label completely; this review is explicitly an unblinded pre-Codex readiness & first-principles scientific evaluation with honest caveats and zero future credit. |

---

## 5. Complete Live-Verified Bibliography (`Codex #35` & `#36` — Separated Posting / Revision / Journal Dates)

### 5.1 Live-Verified arXiv Papers (`10` records fetched from `export.arxiv.org`, incl. all `5` missing `Codex #35` papers)

| arXiv ID (Audited Version) | First Author | Initial Posting (UTC) | Audited Revision (UTC) | Journal / Preprint Status | Title |
|---|---|---|---|---|---|
| `arXiv:1510.07646v2` | Kyle Lawson | `2015-10-26` | `2016-02-04` | Phys. Rev. D 95, 063521 (2017) | Quark Nugget Dark Matter: No contradictions with neutrino flux constraints |
| `arXiv:1805.07381v2` | Peter Graham | `2018-05-18` | `2018-12-05` | Phys. Rev. D 98, 115027 (2018) | White Dwarfs as Dark Matter Detectors |
| `arXiv:1903.12190v3` | Digvijay Wadekar | `2019-03-28` | `2021-06-30` | Phys. Rev. D 103, 123028 (2021) | Gas-rich dwarf galaxies as a new probe of dark matter interactions with ordinary matter |
| `arXiv:2111.08025v2` | Digvijay Wadekar | `2021-11-15` | `2022-10-11` | Phys. Rev. D 106, 075007 (2022) | Strong constraints on decay and annihilation of dark matter from heating of gas-rich dwarf galaxies |
| `arXiv:2211.07668v2` | Digvijay Wadekar | `2022-11-14` | `2023-04-06` | Phys. Rev. D 107, 083011 (2023) | Constraining axion and compact dark matter with interstellar medium heating |
| `arXiv:2306.14981v2` | Nirmal Raj | `2023-06-26` | `2024-06-14` | Preprint (no journal_ref on arXiv) | Supernovae and superbursts by dark matter clumps |
| `arXiv:2401.17305v1` | D. Tubín-Arenas | `2024-01-30` | `2024-01-30` | Preprint (no journal_ref on arXiv) | The eROSITA Upper Limits: Description and access to the data |
| `arXiv:2406.12122v2` | Fereshteh Majidi | `2024-06-17` | `2024-10-19` | JCAP09(2024)045 | The Glow of Axion Quark Nugget Dark Matter: (I) Large Scale Structures |
| `arXiv:2406.17946v1` | Julian S. Sommer | `2024-06-25` | `2024-06-25` | A&A 691, A38 (2024) | The Glow of Axion Quark Nugget Dark Matter: (II) Galaxy Clusters |
| `arXiv:2609.05626v1` | Zachary S. C. Picker | `2026-09-04` | `2026-09-04` | Preprint (no journal_ref on arXiv) | Macroscopic dark matter constraints for extended mass functions |

### 5.2 Foundational Peer-Reviewed Journal References

| Short Cite | Full Reference | Status |
|---|---|---|
| **Wu (1986)** | C. F. J. Wu, 'Jackknife, Bootstrap and Other Resampling Methods in Regression Analysis', Annals of Statistics 14(4), 1261–1295 (1986) | Peer-reviewed journal |
| **Shull & van Steenberg (1985)** | J. M. Shull & M. E. van Steenberg, 'X-ray secondary heating and ionization in quasar emission-line clouds', ApJ 298, 268–274 (1985) | Peer-reviewed journal |
| **Blitz & Rosolowsky (2006)** | L. Blitz & E. Rosolowsky, 'The Role of Pressure in GMC Formation II: The H2-Pressure Relation', ApJ 650, 933–944 (2006) | Peer-reviewed journal |
| **Morrissey et al. (2007)** | P. Morrissey et al., 'The Calibration and Data Products of GALEX', ApJS 173, 682–697 (2007) | Peer-reviewed journal |
| **Shen & Moore (2014)** | K. J. Shen & K. Moore, 'The Initiation and Propagation of Helium Detonations in White Dwarf Envelopes', ApJ 797, 46 (2014) | Peer-reviewed journal |

---

## 6. Complete 1-to-1 Cryptographic Receipt Ledger (Full 64-Hex SHA-256)

| Tag | Relative Path (under `nobel-N3-aqn-skymaps/`) | Bytes | Full 64-Hex SHA-256 |
|---|---|---:|---|
| `N3-2_PY` | `seat-2/wave3b_aqn_rebuild.py` | 134980 | `d202405171975c9c8e6a40b5650d6da2411adb7ff36d0adbbda6059deb97f14e` |
| `N3-2_JSON` | `seat-2/wave3b_aqn_results.json` | 59195 | `305a72134d48662a76e18644d43fba071f0ceacce1b12150340369d72014fd9f` |
| `N3-2_MD` | `seat-2/wave3b_aqn_report.md` | 13335 | `7b0d8afd36fdbc78e4a44dd11edf6469bee90cee2f390d9af8d914509fc00850` |
| `N3-3_PY` | `seat-3/wave3b_sparc_galex_rebuild.py` | 99040 | `7924a85abb60af376f59fb1189e1f9698765a5befddd8c5afc82eff8eee4cd82` |
| `N3-3_JSON` | `seat-3/wave3b_sparc_galex_results.json` | 80439 | `0ea5497eb0fc5a80e823509b13610a15262a4ee6086b8f23c728d1022bc071ae` |
| `N3-3_MD` | `seat-3/wave3b_sparc_galex_report.md` | 16678 | `b6a35c979c943ff1e4b16a7c3a6791a42a7350ba3c7a58544d0af28fc674c162` |
| `N3-4_PY` | `seat-4/wave3_phase2_attack.py` | 58997 | `a3be30aa3d7b6e44e772c0144b6867cc1167a2c2cbea4081555a1657d38a2b79` |
| `N3-4_JSON` | `seat-4/wave3_phase2_attack.json` | 45465 | `9ffe280df988970930ea8fef047f2c17b0b27865c5a2f9dd80c69a6dbdef7c8f` |
| `N3-4_MD` | `seat-4/wave3_phase2_attack.md` | 21366 | `e5db3b2356e3ee7756e2c7ca84dcbeb8b8f4031d6e404591f2d26c272d2a57c4` |
| `N3-5_PY` | `seat-5/wave3b_cleanroom_verify.py` | 149081 | `aad5661bd03346473c56d2578edee7ccedec60988abe1c21ea49c6829f05cd90` |
| `N3-5_JSON` | `seat-5/wave3b_cleanroom_verify.json` | 23272 | `c17188a5e055c68574f4eff6a557d78263fe318d776c6c2c841943469f065bad` |
| `N3-5_MD` | `seat-5/wave3b_cleanroom_verify.md` | 11845 | `6bb7e5c0c591751af740c1f5f1b7bfa9a6a8b3e5f9e962ccb3a5972f104b6cfb` |
| `N3-6_PY` | `seat-6/wave3b_final_audit.py` | 80274 | `80a1f7e2980d7f32bae018ab8506bd2b321b37bf57dd92ceeb38717df5d97fd9` |
| `N3-6_JSON` | `seat-6/wave3b_final_audit.json` | 33191 | `278fb11fad304e08c4a3afa0c30c4f98fe927f3bbefcad0d4f6f2b143b692987` |
| `N3-6_MD` | `seat-6/wave3b_final_audit.md` | 29392 | `382fcb2ecfddc622872462c45721460687ee4253a45edc6cc36132b154937d18` |
| `DATA_MANIFEST` | `data/manifest.json` (`17/17` raw datasets verified) | 15238 | `5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3` |
| `CODEX_R1_BASELINE` | `../synthesis/codex_audit_N3_round1_gpt63_astra_max_20261231.md` | 70400 | `4aa849dd19acd63fe3f6c1dd2090446c094528b05152f30ed51762a7dfda976e` |
