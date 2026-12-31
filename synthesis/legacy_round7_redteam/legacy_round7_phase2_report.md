# Seat L4 (Red Team Adversary) — Round 7 Phase-2 Live Adversarial Confrontation Report

- **Timestamp (UTC):** `2026-12-31T02:32:47Z`
- **Execution Environment:** `CPU-only, OMP=MKL=OPENBLAS=NUMEXPR=2, RAM < 2 GB, ZERO GPU` (Total runtime: `112.45 s`)
- **Phase-2 Attack Script:** `legacy_round7_phase2_attack.py` (`sha256: b8cea30c0fb529c62d2b5ebb1b2e4e989394e5754720fc29749be410e90c4c31`)
- **Phase-2 Strict RFC-8259 JSON:** `legacy_round7_phase2_results.json` (`sha256: 8a4740f8d323caedac9d01e9ce70a8a3112c7ff7444fbb8b14b931fa635d6f4a`)
- **Pre-Arm Preservation Verified (Byte-Identical Untouched):**
  - `legacy_round7_redteam_prearm.py`: `9c2c7485fe56e616c7acbdf8090765fbeb7ba6dd2ec034ab05e848123708590f`
  - `legacy_round7_redteam_prearm.json`: `d81871bcfeee1411da1dd06ce1e29684268919af55942a83ad0a94444b598a23`
  - `legacy_round7_redteam_prearm.md`: `b96e169b7000dd439620f862e4920e48ab81d77b6ba0fb7bffab3b7b8c11f5ff`

> **Zero-Drift & Zero-Fallback Guarantee:** Every metric and verdict below is rendered programmatically from `legacy_round7_phase2_results.json` with zero manual transcription, zero `.get()` fallbacks, and zero hardcoded `True`/`PASS` flags.

---

## 0. Executive Phase-2 Live Confrontation Scoreboard

| Manuscript (Author) | Gates Passed | Surviving Lethal Defects | **Binary Verdict** |
|---|---:|---|:---:|
| **Paper A-I (`L1`, Round 7)** | `5 / 5` | `NONE` | **`SURVIVED`** |
| **Track B-Main (`L2`, Round 7)** | `4 / 4` | `NONE` | **`SURVIVED`** |
| **Track B-Wild (`L3`, Round 6)** | `7 / 7` | `NONE` | **`SURVIVED`** |

---

## 1. Live Attack 1 — `L1` Paper A-I Round 7 (`SURVIVED`)

- **Verified Author SHA-256 Receipts:** `.py = 03da439d59ee8479256e006fa0ac101e57d751b1f84d476760bbd08d36e6ad39`, `.json = 19140b97b2178c0d4b6a05d0ca4919d12e4be2399eff84ec466c6ee24d0a4449`, `.md = b78dfda49bb64e9efaf811f237167982722fe406b17fb2079dbec94f6ed2169e` (`rfc8259_ok=True`, `hashes_embedded_ok=True`).
- **`A9 / A18` Sharpness & Positive-Polarity $r^{-\gamma}$ Probe:**
  - Our new transparent positive-polarity counterexample $I(r)=r^{-1.75}$ ($g(0^+)=+0.2000>0$ at $R_{\rm occ}=0$, inside $L^1(r\,dr)$) is **strictly excluded** by BOTH `L1`'s stated `(H1)+(H2)` ($I\in L^\infty([0,r_0])$) AND `L1`'s sharp Hölder remark ($I\in L^p([0,r_0], dr), p>1$, since $1.75 p > 1$).
  - Both Step-2 elliptic identities in `L1`'s Theorem 3A proof verified independently to `max_err = 8.88e-16`.
  - Independent 200-digit `mpmath` evaluation confirms `L1`'s exact Codex `A18` values: $D_I = 10.2082374837$ (diff `4.09e-09`), $g_{\rm Eq.(13)} = -0.2135554451$ (diff `1.83e-10`), max sequence diff $n=2..8$: `3.82e-08`. *(Self-correction note: L4's Phase-1 pre-arm had a `dps=60` underflow on $k=4..6$ for $D_I$; `L1`'s 200-digit-verified `10.20823748` / `-0.21355545` is exact!)*
- **`A19 / A20 / A8 / A7` Live FD & Injectivity Attack:**
  - Independent `251x251` central-FD check of `L1`'s Plummer all-branch perturbation confirms `min kap_tot = 0.11877 > 0`, `min det(D alpha_eps) = 0.16752 > 0`, non-axisymmetry `|dkap| = 4.1443e-04 > 0`, disjointness `d(B,g2)=1.6183, d(B,g3)=0.9968`, zero new branches (`min_dist_away = 1.0005e-03 > 0`), and 41-point invariance `max|dA| = 1.30e-10`, `max|dtheta| = 1.61e-11`.
- **`A10` Spline Audit:** `L1`'s 256-node analytical-primitive 10k replay matches L4's 1024-node reference to `dA_diff = 1.78e-14`, `dg_diff = 1.94e-16`, discloses `n_clipped_at_u12 = 1142`, and explicitly avoids uniform analytic bound overclaims.
- **`A11 & A4` 48,001-Node Head-to-Head Attack (All 8 Radii):** `any_L1_48k_radius_beaten_gt_1e9 = False`, `all_L1_48k_admissible = True`, max table difference across all 8 radii = **`1.26e-13`**! `A4` Eq. (16) error = `2.22e-16`, `g(3+1e-11)` diff = `0.00e+00`.

| $\rho_*$ | `L1` 48k Anchored | `L4` Indep 48k Anchored | `L4` Beat (`L1 - L4`) | `L1` 48k Subint | `L4` Indep 48k Subint | `L1` $f_{L,\max}$ | Admissible |
|---:|---:|---:|---:|---:|---:|---:|:---:|
| `0.25` | `0.50347590551` | `0.50347590551` | `+7.11e-15` | `0.72658958980` | `0.72658958980` | `0.91516333618` | `True` |
| `0.50` | `0.56167264673` | `0.56167264673` | `-5.33e-15` | `0.88433018388` | `0.88433018388` | `0.86110515290` | `True` |
| `0.80` | `0.61847959332` | `0.61847959332` | `-5.33e-15` | `0.99165372733` | `0.99165372733` | `0.82867116134` | `True` |
| `1.00` | `0.64687383872` | `0.64687383872` | `+3.55e-15` | `1.03502399408` | `1.03502399408` | `0.82033413669` | `True` |
| `1.50` | `0.67870716385` | `0.67870716385` | `-3.55e-15` | `1.08086523795` | `1.08086523795` | `0.82310555741` | `True` |
| `2.00` | `0.63971904187` | `0.63971904187` | `-3.55e-15` | `1.04033371280` | `1.04033371280` | `0.83838960148` | `True` |
| `3.00` | `0.20162612662` | `0.20162612662` | `-1.78e-15` | `0.37389217577` | `0.37389217577` | `0.86624974187` | `True` |
| `4.00` | `0.01793157015` | `0.01793157015` | `+3.55e-15` | `0.02798830090` | `0.02798830090` | `0.84618269975` | `True` |

---

## 2. Live Attack 2 — `L2` Track B-Main Round 7 (`SURVIVED`)

- **Verified Author SHA-256 Receipts:** `.py = 218ef85366b0d5cd96add1aac165eb171d4b47fa618b47755c3846a15473a3c6`, `.json = 7c127fe8595ba1d261089fc6ee8127d580d659a39e2bcc91cdad268c69ed6682`, `.md = 6d88ace21a7e9a5154d212d961f346e61202b12d26fcc2551db149ab45a5081d` (`rfc8259_ok=True`, `hashes_embedded_ok=True`).
- **`B13` Independent CPU Replay of `L2`'s `96^3` PBB Discrete Equilibria (`M_FLAG = 0.99 * 3.589149`):**

| `96^3` Kernel | `L4` CPU $\rho_0$ | `L2` GPU $\rho_0$ | $|\Delta\rho_0|$ | `L4` CPU Virial | `L2` GPU Virial | `L4` CPU `res_eig` | `L2` All-3 Gates |
|---|---:|---:|---:|---:|---:|---:|:---:|
| `he_madelung` | `4.13517109` | `4.13517109` | `4.42e-10` | `+6.249e-05` | `+6.249e-05` | `1.72e-11` | `True` |
| `vgf` | `4.13131567` | `4.13131567` | `7.55e-12` | `-3.918e-08` | `-3.918e-08` | `1.12e-11` | `True` |
| `he_icube` | `3.95414780` | `3.95414780` | `3.62e-10` | `-2.693e-03` | `-2.693e-03` | `9.36e-11` | `False` |

- **`B13` Sensitivity & Legacy Failure:** `160^3` reconverged vs converged `t5` shift: static = `0.000000%`, AC `4.5 w_ref` = `0.000000%`; Round-6 legacy `96^3/160^3` gate pass = `False/False`.
- **`B14 & B15` Static Poisson & Even-Chebyshev Origin Cross-Check:** `alpha_sc` diff = `0.00e+00`, `64^3` center `I_cube / Madelung` diffs = `8.88e-16 / 4.44e-16`, cube-wide `10^-13` explicitly retracted = `True`; `B15` origin diffs `rho(0)=1.07e-14, Phi(0)=5.68e-14`, `160^3` `VGF / HE_ic / HE_md` max diffs = `6.97e-14 / 1.78e-13 / 1.77e-13`.
- **`B16 / B7 / B8 / B10` Arithmetic & Wording Audit:** All 5 `160^3` ladder runs `FWHM >= 6 dx = True`, `max C(nu) arith err = 1.99e-05`, `96^3` 3-way decomposition max error = `0.0033 pp`, identical `dt=0.0022` matched = `True`, old `nu6` typo absent = `True`, `3/3` Keplerian spot-checks preserve outcome = `True`, banned overclaim hits = `[]`.

---

## 3. Live Attack 3 — `L3` Track B-Wild Round 6 (`SURVIVED`)

- **Verified Author SHA-256 Receipts:** `.py = 1d8d8e3cccf855ce9c6dc5b1db706e7eba443561d25706ad1a7c2817f4f5184a`, `.json = 4c6c4964c92d0b53fdedc3610f96223b85c83bf30a865114d75031430899c1a6`, `.md = dcecb54e0bfdff64796a7fd2254349fd90274b82b1b63ce394ccb2345fe8df4c` (`rfc8259_ok=True`).
- **`W8` Symplectic Leapfrog Direct Confrontation & Extreme Stress Tests:**
  - All 27 runs in `L3` JSON: `max signed_rel_E_err = -8.302e-06` (zero positive growth!), `max Gauss = 5.96e-14`, `max sinkN = 1.00e-12`.
  - Independent `L4` 6-case direct replay max discrepancy vs `L3` = **`4.06e-14`**.
  - Extreme stress tests beyond `L3`'s matrix (`any_stress_positive_growth = False`):

| Extreme Stress Case (48 ppw, `wc=0`) | $\alpha_{\rm bar}$ | $E_0$ | `CFL_eff` | $\omega_p\Delta\tau$ | Signed $\delta E$ | Max Gauss |
|---|---:|---:|---:|---:|---:|---:|
| `smooth_lowE0_100cyc_E0.05` | `8.0` | `0.05` | `0.2500` | `0.0926` | **`-7.917931e-04`** | `2.18e-14` |
| `smooth_lowE0_100cyc_E0.15` | `8.0` | `0.15` | `0.2500` | `0.0926` | **`-2.274856e-03`** | `2.29e-14` |
| `high_density_a64_cfl0.25` | `64.0` | `0.10` | `0.2500` | `0.2618` | **`-1.136896e-03`** | `1.34e-14` |
| `high_density_a64_cfl0.60` | `64.0` | `0.10` | `0.5926` | `0.6206` | **`-3.913625e-03`** | `8.44e-15` |

- **`W8` Active Sub-Volume `[25.5, 35.5] lam` Flux Replay (`wc=0, E0=0.8, 96 ppw, CFL=0.125`):** `|L4 - L3| F_Mx = 1.89e-15`; `|sub_Px|` drops `1.304e-02` (omitting $F_{M_x}$) $\to$ **`2.962e-04`** (complete).
- **`W10` Unified `sc_kg_mobile` Symplectic Replay (`48 ppw`, 140 cyc):** max relative diff in $\eta_O(1000)$ = **`0.997%`**, max relative diff in unrounded ratio = **`1.079%`**, max $|\Delta\delta E(1000)| = 1.55e-04`, zero positive energy growth = `True`, exact ratio explicitly withdrawn = `True`.
  - *Independent Chaotic Lyapunov Probe (`1e-15` initial-condition seed at `48 ppw, CFL=0.25`, 140 cyc):* $|\Delta\eta_O| = 9.640e-05$, $|\Delta\delta E| = 3.050e-04$ — proving independently that the `~1e-4` 140-cycle difference between `L4` and `L3` (identical to `1e-16` at early cycles) is genuine positive-Lyapunov turbulent sensitivity, reinforcing `L3`'s withdrawal of exact converged ratios!

| `sc_kg_mobile` `48 ppw` (`symplectic`) | `L4` $\eta_O(1000)$ | `L3` $\eta_O(1000)$ | `L4` $\eta_O(0)$ | `L4` Ratio | `L3` Ratio | `L4` $\delta E(1000)$ |
|---|---:|---:|---:|---:|---:|---:|
| `CFL=0.250` | `16.36564%` | `16.35390%` | `0.019612%` | `834.47x` | `834.15x` | `-0.02502` |
| `CFL=0.125` | `19.44389%` | `19.25199%` | `0.017209%` | `1129.86x` | `1117.79x` | `-0.02999` |

- **`W7` Phase Coherence:** `1.00 m_a` $\gamma^2_{\rm drive} = 1.000000$; `1.03 m_a` narrow = `99.99878%`, $\gamma^2_{\rm drive} = 6.155e-07$; coherent-line claims retired (`w7_passed=True`).
- **`W11` Independent Live Replay of `0.00%` Overlap Vacuum-Buffered Slab (`48 ppw`, all 4 BCs):** max `|L4 - L3|` flux diff = **`0.00e+00`**:

| Inner BC (`48 ppw`) | Drive / Plasma Overlap | `L4` $S_O(48\lambda)$ | `L3` $S_O(48\lambda)$ | $|\Delta S_O|$ |
|---|---:|---:|---:|---:|
| `open_sponge` | `0.00% / 0.00%` | `389.7362` | `389.7362` | `0.00e+00` |
| `exact_mur_abc` | `0.00% / 0.00%` | `403.6010` | `403.6010` | `0.00e+00` |
| `reflecting_PEC` | `0.00% / 0.00%` | `506.3486` | `506.3486` | `0.00e+00` |
| `reflecting_PMC` | `0.00% / 0.00%` | `570.0323` | `570.0323` | `0.00e+00` |

- **`W9 & W12` Hysteresis, Kaplan (2010), & R5 Preservation:** `ppw=96, wc=0` present in author JSON (`symp=True, r5=True`), `ppw=96, wc=1000` contrast = `5.259e+11`, `wc=0` `S_pre = 0.2307`; live SHA-256 verification of all 7 untouched Round-5 files = `True`; Kaplan (2010, `1003.2837`) cited = `True`; unrounded ratios & 9 RICS identities verified = `True`.
