# Unified Final Revision Dossier: Paper A-I (Round 7), Track B-Main (Round 7), and Track B-Wild (Round 6)

**Programmatic Build UTC:** `2026-12-31T02:37:49Z`  
**Prior Codex Baselines Addressed:** Paper A-I `87 / 100` (Codex Round 4, *MNRAS/PRD* Major Revision); Track B-Main `85 / 100` (Codex Round 4, *PRD* Major Revision); Track B-Wild `69 / 100` (Codex Round 3, *Physics of Plasmas / PRE* Major Revision).  
**Zero-Drift Guarantee:** Every number, verdict, and SHA-256 digest in this dossier is rendered programmatically by `synthesis/build_legacy_all3_dossier.py` directly from strict RFC-8259 JSON archives on disk (`allow_nan=False`). All prior Round-5 and Round-6 files remain byte-for-byte untouched.

---

## 0. Independent Verification (`L5`) & Live Adversarial Red-Team (`L4`) Gate Summary

| Manuscript | Author Closeout Gate | `L4` Live Red-Team Verdict | `L5` Clean-Room Block | `L5` Parsed Table Cells (Drifted) | Banned Hype Hits |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **Paper A-I** (`round7_closeout/`) | `all_checks_ok = True` | **`SURVIVED`** | `V2 = True` | `157 (0)` | `0` |
| **Track B-Main** (`round7_closeout/`) | `all_ladder_ge_6dx = True` | **`SURVIVED`** | `V3 = True` | `323 (0)` | `0` |
| **Track B-Wild** (`round6_bwild_closeout/`) | `7/7 gates` | **`SURVIVED`** | `V4 = True` | `701 (0)` | `0` |

- **Aggregate Independent Verifier (`L5`):** `6/6` blocks passed (`all_blocks_passed = True`), `1181` explicit Markdown cells checked with **`0` drifted cells**, `0` hardcoded literal `PASS`/`True` gate verdicts across `L1/L2/L3/L5` (AST-verified), and **`4/4` in-memory negative controls flipped `PASS -> FAIL`** (`zero_disk_writes_verified = True`).
- **Aggregate Live Adversarial Red-Team (`L4` Phase 2):** `all_three_survived = True` (`Paper A-I: SURVIVED`, `Track B-Main: SURVIVED`, `Track B-Wild: SURVIVED`).

---

## 1. Paper A-I — Microlensing Identifiability Theory (Round 7 Final Closeout)

**Target Venue:** *MNRAS* / *Physical Review D* (Prior Codex Round 4: `87 / 100`).

### 1.1 Mathematical Hypotheses & Counterexamples Resolved (`A18`, `A19`, `A20`, `A8`, `A7`)
- **`A18` Central Regularity (Theorems 3A–3B):** Added explicit sufficient central boundedness $I \in L^\infty([0, r_0])$ (and sharp Hölder extension $I \in L^p([0, r_0], dr)$ for any $p > 1$, cleanly excluding both Codex's thin-annuli counterexample and `L4`'s positive-polarity $r^{-1.75}$ singularity) with full dominated-convergence interchange proof. Reproduced Codex's `A18` sequence (`D_I = 10.20823748`, Eq. (13) prediction `-0.21355545`, actual $g(2^{-n}) \to -1$); restricted the $+C_{1/2}\sqrt{u_0/\rho_*}$ boundary layer strictly to square-root limb profiles. Preserved `A9` partial occultation (`g_partial(1, 0.8) = -0.04226762443188`, `R_occ,0(1) = 0.85065080835204`) and all 6 grazing roots (`all_dPhi_negative = True`).
- **`A19` Pointwise Representative & `A7` Line-83 Fix:** Specified unique continuous canonical derivative representative $\kappa_{\rm can}(x) \equiv m'(x)/(2x) \in C^0((x_a, x_b))$ in Theorem 1A (and differentiability points in Lemma 1); repaired $m(x)=1-e^{-x}$ to exact $\inf_{x>0} u'(x) = 1.0$ (`u'(0^+) = 1.500000`, `u'(1000) = 1.00000100`).
- **`A20` Theorem 1B(2) All-Branch Protection:** Stated and proved protection covering **all** contributing branches $\gamma_1, \dots, \gamma_K$ plus quantitative small-$|\epsilon|$ positivity/non-creation bounds. Reproduced Codex's Plummer 3-image counterexample (`images = [1.0, -0.731662, -0.068338]`) and verified repaired all-branch non-axisymmetric perturbation (`max|dA| = 0`, `max|dtheta| = 0`, independently verified by `L5` Jet AD and `L4` `251x251` FD).
- **`A8` 80-Digit Threshold & Global Factorization:** `delta_crit(1.5) = 0.22736487002693285095760721759966332050612779742676` (`L5` 65-digit match `0.0`); exact global curvature factorization $P(q) = (o-q)^2(2q^2+4oq+3o^2) + 2qi^3 > 0$ verified across all $\delta \in (0, 2)$ (credited to the independent referee).

### 1.2 Unified 256-Node Spline Audit (`A10`), 48,001-Node Confusion Minima (`A11`), & `A4` Endpoint Fix
- **`A10` Zero-Mismatch Reference & `u=12` Clipping Disclosure:** Replaced GL64 inside the full 10,000-pt loops with independent **256-node lens-centered analytical-radial-primitive angular quadrature** (self-audited vs 512-node to `|dA| = 7.11e-15`, `|dg| = 3.41e-15`). Seeded 10k replay (`seed=20261231`, **explicitly disclosing `1142/10000` points clipped at `u=12`**): max `|dA| = 2.6860410e-06`, max `|dg| = 6.7240043e-07`. On the unclipped `u > 12` points: max `|dA| = 6.182e-08`, max `|dg| = 4.016e-07`. Reported strictly as empirical test-grid maxima (no uniform analytic claim).
- **`A11` Direct 48,001-Node Open-Domain Confusion Minima (All 8 Radii; `L4` Independent 90-Step Attack Beat `0/8` Radii):**

| $\rho_*$ | Exact $f_{L,\min}$ | Exact $f_{L,\max}$ (2% dip) | 48k Anchored Min ($f_L$) | 48k Subinterval Min ($f_L$) |
| :---: | :---: | :---: | :---: | :---: |
| `0.25` | `0.28100868365` | `0.91516333618` | `0.50347590551` (`0.28100868365`) | `0.72658958980` (`0.28100868365`) |
| `0.50` | `0.31063390626` | `0.86110515290` | `0.56167264673` (`0.31063390626`) | `0.88433018388` (`0.31063390626`) |
| `0.80` | `0.34284766909` | `0.82867116134` | `0.61847959332` (`0.34284766909`) | `0.99165372733` (`0.34284766909`) |
| `1.00` | `0.36180339887` | `0.82033413669` | `0.64687383872` (`0.36180339888`) | `1.03502399408` (`0.36180339888`) |
| `1.50` | `0.40000000000` | `0.82310555741` | `0.67870716385` (`0.40000000000`) | `1.08086523795` (`0.42981996486`) |
| `2.00` | `0.42677669530` | `0.83838960148` | `0.63971904187` (`0.42677669530`) | `1.04033371280` (`0.50372129552`) |
| `3.00` | `0.45801257358` | `0.86624974187` | `0.20162612662` (`0.53804819270`) | `0.37389217577` (`0.47758581840`) |
| `4.00` | `0.47360679775` | `0.84618269975` | `0.01793157015` (`0.63218585473`) | `0.02798830090` (`0.62602320062`) |

- **`A4` Endpoint Identity & Singularity-Split Reconciliation:** Proved exact uniform-disk identity $g_{\rm FS}^{\rm unif}(\rho_*, \rho_*) \equiv 0$ (verified to `1.07e-50` by `L5` `mpmath`), reproduced A4's `u = 3 + 1e-11` quadrature bug (`g_buggy = 1.02788016e-03`), and verified singularity-split accuracy against 35-digit `mpmath` (`|dA| = 2.22e-16`, `|dg| = 7.41e-17`).

---

## 2. Track B-Main — Local Tidal Stability & 3D Focusing Onset (Round 7 GPU Closeout)

**Target Venue:** *Physical Review D* (Prior Codex Round 4: `85 / 100`). **Hardware:** `NVIDIA GeForce RTX 5080` Full FP64, Peak VRAM `2500.89 MB`, verified exit VRAM `0.00 MB`.

### 2.1 Ground-State Convergence (`B13`) & Madelung Poisson Upgrade (`B14`, `B15`)
- **`B13` Converged Sobolev-PBB Ground States:** Upgrading from legacy split-step to Even-Chebyshev warm-start + Sobolev-preconditioned Barzilai–Borwein closes all 3 GS convergence gates for `HE(alpha_sc)` (`96^3`: `res_eig = 9.29e-12`, `vir = +6.249e-05`, `all_3_gates = True`; `160^3`: `res_eig = 9.28e-12`, `vir = +8.045e-06`, `all_3_gates = True`) and `VGF`, while transparently preserving the irreducible `96^3 HE(I_cube)` continuum-virial obstruction (`vir = -2.693e-03`, `all_3_gates = False`). Reconvergence sensitivity at `160^3` `HE(alpha_sc)`: **`0.000000%`** on both static and AC `4.5 w_ref`.
- **`B14` & `B15` Ewald Madelung & Even-Chebyshev Origin:** 3-eta Ewald `alpha_sc = 2.837297479480620` (`spread = 4.44e-16`). False cube-wide `10^-13` claim is formally retracted. Even-Chebyshev origin (`r=0`) recovers exact `rho(0) = 4.13282526`, `Phi(0) = -6.98423863` (reproduced to `<1e-12` by `L5` `DOP853` ODE shooting). At `160^3` on `0.99 M_c`: max cube-wide error drops `89.1x` from `HE(I_cube)` `7.299e-03` to `HE(alpha_sc)` **`8.195e-05`** (and `17.9x` below `VGF` corner `1.470e-03`), while keeping opposite-corner accuracy `7.095e-12`.

### 2.2 Matched `96^3` Dynamical Brackets (`dt = 0.0022`, `t_win = 18.0`) & `B16` Attribution Resolution
*(Explicitly qualified as finite-window numerical onset thresholds; exclusive 100% causal attribution of Round-6 `HE-VGF` differences is formally withdrawn.)*

| `96^3` Configuration (`dt = 0.0022`) | Static Bracket (Mid) | AC `6.0 w_ref` Bracket (Mid) | Ratio `AC / Static` [Interval] |
| :--- | :---: | :---: | :---: |
| `HE(alpha_sc)` (Converged PBB) | `[0.295, 0.296]` (`0.29550`) | `[0.326, 0.327]` (`0.32650`) | **`1.1049x`** `[1.1014, 1.1085]` |
| `VGF(R=L)` (Converged PBB) | `[0.296, 0.297]` (`0.29650`) | `[0.327, 0.328]` (`0.32750`) | **`1.1046x`** `[1.1010, 1.1081]` |
| `HE(I_cube)` (Converged PBB) | `[0.330, 0.331]` (`0.33050`) | `[0.365, 0.366]` (`0.36550`) | **`1.1059x`** `[1.1027, 1.1091]` |
| `HE(I_cube)` (Legacy R6 Unrelaxed) | `[0.338, 0.339]` (`0.33850`) | `[0.375, 0.376]` (`0.37550`) | **`1.1093x`** `[1.1062, 1.1124]` |

- **`B16` Exact 3-Way Decomposition:** Converged `HE(I_cube) / VGF = 1.11467` (static) and `1.11603` (AC6), matching analytical $\sqrt{1.245} = 1.11580$, while Round-6's legacy shift decomposes into **Madelung contact (`83.33%` static / `81.25%` AC6) + Round-6 unrelaxed GS (`19.05%` / `20.83%`) + residual (`-2.38%` / `-2.08%`)**. Switching to `HE(alpha_sc)` collapses the matched `96^3` `HE - VGF` gap to `-0.00100` (`0.99663x`) and `160^3` `dt5` to `-0.0034%..-0.0038%`.
- **Primary `160^3` `HE(alpha_sc)` 5-Run Ladder (`B7`):** `all_5_ladder_fwhm_ge_6dx = True`, `all_160_controls_fwhm_ge_6dx = True`; `B8` `nu6_* -> nu4p5_*` key rename and `64^3 vs 96^3` provenance fixed; all `27` legacy Keplerian runs explicitly qualified as legacy truncated `VGF(R=L)` with `3/3` matched `96^3` `HE(alpha_sc)` spot-checks preserving outcomes (`all_spotchecks_preserve_outcome = True`).

---

## 3. Track B-Wild — 1D Magnetized Overdense Plasma Transport & Hysteresis (Round 6 Major Upgrade)

**Target Venue:** *Physics of Plasmas* / *Physical Review E* (Prior Codex Round 3: `69 / 100`). **Hardware:** `CPU-only, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2, ZERO GPU`. **Programmatic Gates:** `7/7 CLOSED`.

### 3.1 Symplectic Boris-First Leapfrog (`W8`), Complete Fluid Boundary Fluxes & CFL Stability
- **First-Principles Diagnosis & Repair (`W8`):** Round-5 advection-first ordering introduced explicit forward-Euler Langmuir amplification ($|z|^2 = 1 + \omega_p^2\Delta t^2 > 1$), causing Codex's `+496.35% -> -6.38%` `CFL` flip at `wc=0`. Reordering to **symplectic Boris-first leapfrog** gives $|z|=1$ for $\omega_p\Delta t < 2$ plus strictly non-positive discrete Rusanov kinetic dissipation across **all `27 / 27`** `3x3x3` `(regime, ppw in {48,96,128}, CFL in {0.25,0.125,0.0625})` runs (`max signed_rel_E_err = -8.302e-6 < 0`, zero positive blowup; confirmed on 4 further extreme stress tests up to $\alpha_{\rm bar}=64$ by `L4`). Strong-field (`wc=1000, E0=3.0`) converges at 2nd order down to `|dE| = 8.302e-6`, `|dPx| = 4.272e-4`. Explicit advected fluid energy/momentum boundary fluxes (`F_{E,fl}, F_{Mx}`) included everywhere and verified on active sub-volume `[25.5, 35.5] lam` (`114x` local `Px` error drop).

### 3.2 Unified `sc_kg_mobile` (`W10`), Complete Author Hysteresis (`W9`), Carrier Lock-In (`W7`), & Clean Wall (`W11`)
- **Unified `sc_kg_mobile` (`W10`):** Across all 10 `(scheme, ppw, CFL)` pairs, strong-field numerator `eta_O(1000)` remains tightly bounded in **`16.354%–21.677%`** (`signed_E` in `-2.99%..-1.79%`), whereas unmagnetized `eta_O(0)` spans `0.00144%–0.04535%` under `-71.7%..-64.0%` cold-fluid wave-breaking loss. Both exact enhancement ratios (`3,030x / 12,228x`) and any universal `> 10^3x` bound are **explicitly withdrawn** in favor of exact unrounded tables and qualitative lower bound **`>= 384.90x`** (`> 2–4` orders of magnitude; reinforced by `L4`'s Lyapunov sensitivity probe). Archived unrounded Round-5 ratios reconciled (`12,228.48 / 3,030.03` Author; `12,286.44 / 3,101.23` Verifier; retiring rounded `12,683 / 3,105`).
- **Complete Author 200-Cycle Hysteresis (`W9`):** Added `ppw=96, wc=0` directly in author JSON under both `symplectic` and `r5_euler`. Strong-field `symplectic wc=1000` (`ppw=96`) gives contrast `5.26e11` (matching frozen `131.8` to `+0.33%`), whereas `wc=0` collapses upper-branch flux by `99.83%` (`132.2 -> 0.231`). Strictly scoped as finite-duration 200-cycle driven history separation dominated by the screened denominator.
- **Phase-Referenced Carrier Lock-In (`W7`):** Separates `1.00 m_a` (`gamma^2 = 1.000000`) from Codex's detuned `1.03 m_a` (`gamma^2 = 6.155e-7`) by `> 6` orders of magnitude. On all 8 live frozen SC-KG runs, max vacuum `gamma^2 = 0.0102` (max phase-locked flux `1.06%`); all "coherent carrier / coherent narrow line" claims are **formally retired** in favor of measured narrow-band & sub-cutoff (`73.909%–83.247%`) signed transport (full frozen energy error `3.737e-04–5.257e-03`, exit narrow-band `2.671%–25.494%`).
- **Unconfounded Clean Inner-Wall Test (`W11`) & `W12` Scoping:** New vacuum-buffered slab & `alpha125` tapered tests enforce **`0.00%` drive overlap** (and `0.00%` plasma overlap); pure reflecting walls redirect left flux (`+18.8%..+51.1%`) while shifting narrow-band fraction by only `-6.92..+1.48 pp` (re-scoping Round-5's `+62.314 pp` jump strictly as a `99.67%` drive-sponge damping intervention). Credits A. E. Kaplan (`2010, arXiv:1003.2837`), verifies all 9 RICS timings (`1.21025` cycles), and explicitly scopes quantitative unmagnetized wave-breaking / oblique / magnetospheric physics as requiring future relativistic kinetic PIC.

---

## 4. Complete Authoritative 64-Hex SHA-256 Artifact Manifest (`18` Files)

| Artifact Path (`astro-new-physics/`) | Size (B) | Exact 64-Hex SHA-256 |
| :--- | :---: | :--- |
| `track-A-hollow-gaia/round7_closeout/round7_ai_verify.py` | `147595` | `03da439d59ee8479256e006fa0ac101e57d751b1f84d476760bbd08d36e6ad39` |
| `track-A-hollow-gaia/round7_closeout/round7_ai_results.json` | `24692` | `19140b97b2178c0d4b6a05d0ca4919d12e4be2399eff84ec466c6ee24d0a4449` |
| `track-A-hollow-gaia/round7_closeout/round7_ai_manuscript_closeout.md` | `50238` | `b78dfda49bb64e9efaf811f237167982722fe406b17fb2079dbec94f6ed2169e` |
| `track-B-tidal-bosenova/round7_closeout/round7_bmain_gpu_closeout.py` | `128482` | `218ef85366b0d5cd96add1aac165eb171d4b47fa618b47755c3846a15473a3c6` |
| `track-B-tidal-bosenova/round7_closeout/round7_bmain_results.json` | `67731` | `7c127fe8595ba1d261089fc6ee8127d580d659a39e2bcc91cdad268c69ed6682` |
| `track-B-tidal-bosenova/round7_closeout/round7_bmain_closeout_report.md` | `23136` | `6d88ace21a7e9a5154d212d961f346e61202b12d26fcc2551db149ab45a5081d` |
| `track-B-tidal-bosenova/round6_bwild_closeout/round6_bwild_upgrade.py` | `136294` | `1d8d8e3cccf855ce9c6dc5b1db706e7eba443561d25706ad1a7c2817f4f5184a` |
| `track-B-tidal-bosenova/round6_bwild_closeout/round6_bwild_results.json` | `466290` | `4c6c4964c92d0b53fdedc3610f96223b85c83bf30a865114d75031430899c1a6` |
| `track-B-tidal-bosenova/round6_bwild_closeout/round6_bwild_report.md` | `34742` | `dcecb54e0bfdff64796a7fd2254349fd90274b82b1b63ce394ccb2345fe8df4c` |
| `synthesis/legacy_round7_redteam/legacy_round7_redteam_prearm.py` | `148065` | `9c2c7485fe56e616c7acbdf8090765fbeb7ba6dd2ec034ab05e848123708590f` |
| `synthesis/legacy_round7_redteam/legacy_round7_redteam_prearm.json` | `49268` | `d81871bcfeee1411da1dd06ce1e29684268919af55942a83ad0a94444b598a23` |
| `synthesis/legacy_round7_redteam/legacy_round7_redteam_prearm.md` | `25120` | `b96e169b7000dd439620f862e4920e48ab81d77b6ba0fb7bffab3b7b8c11f5ff` |
| `synthesis/legacy_round7_redteam/legacy_round7_phase2_attack.py` | `95498` | `b8cea30c0fb529c62d2b5ebb1b2e4e989394e5754720fc29749be410e90c4c31` |
| `synthesis/legacy_round7_redteam/legacy_round7_phase2_results.json` | `18693` | `8a4740f8d323caedac9d01e9ce70a8a3112c7ff7444fbb8b14b931fa635d6f4a` |
| `synthesis/legacy_round7_redteam/legacy_round7_phase2_report.md` | `10723` | `88ca4fa47f71feaf6eafd45c6e70def8a7a8a09b9395204b4195b18116c42ce0` |
| `synthesis/legacy_round7_verifier/legacy_round7_verify.py` | `163137` | `12c12007d67c83883b7ff87d030d874116a6ed9ef877d1a89c1bd856de7cbc1a` |
| `synthesis/legacy_round7_verifier/legacy_round7_verification_results.json` | `22664` | `4ff7d0ef930fe67410c2d55ba18f372b55ecfb397fa603eb3ec52a9cdd7a77db` |
| `synthesis/legacy_round7_verifier/legacy_round7_verification_report.md` | `11207` | `d10b95116c3cfc490f86858cb7cd9a592af46427169cffa1645c2b920f31de16` |

