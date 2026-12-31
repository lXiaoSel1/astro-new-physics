# Track B-Main Round-8 Final CPU Micro-Polish Report (Codex R5 Minor Revision Closeout)

**Closeout Owner:** Seat L2 (Blue Team Lead — Strictly CPU-Only, ZERO GPU)  
**Audit Reference:** Codex (`gpt-6.3-astra max`) Final Independent Referee Report (`codex_audit_legacy_all3_final_gpt63_astra_max_20261231.md`, §3 — Track B-Main `92 / 100`, Minor Revision)  
**Compute Mode:** `CPU_ONLY_ZERO_GPU_NUMPY_SCIPY` (host CPU threads capped at `2`, runtime **`14.55 s`**).  
**Provenance & 64-Hex SHA-256 Receipts (rendered dynamically from `round8_bmain_results.json`):**
- Round-8 CPU Script: `round8_bmain_cpu_polish.py` (`sha256: 6e526a0c93d6f9e07f485b411a8b1f70f917e13cd262da2c414b8f32b4b579ba`)
- Round-8 Results Archive (strict RFC-8259): `round8_bmain_results.json` (`sha256: d6b39a5897f2565f770df0caf6ebd9711a17348635db14e89e78335ab6673afb`)
- Round-7 Artifact Preservation (`3/3` hashes verified byte-identical untouched): **`PASS`**

---

## Executive Minor-Revision Closure Scorecard

| Codex R5 Minor Item | Quantitative Verification & Corrected Reporting | Gate |
|---|---|:---:|
| **Minor 1 (`B13` Convergence Labels & Precision)** | Archived `96^3 HE(I_cube)` explicitly relabelled **`relaxed 900-iteration PBB state (r_eig = 2.01e-10)`** (not fully converged; `r_eig = 2.00501208e-10 > 1e-10`). Fresh CPU `96^3 HE(I_cube)` reaches octant/even **`r_eig = 3.27e-13` / `3.27e-13`** (full-grid total **`1.054e-11`**, matching Codex's `1.07e-11`) while retaining virial **`-2.693296e-03`** (discretization obstruction confirmed). Archived `160^3` `1.02`-stretched run disclosed as stopping at `1,200` iters (`r_eig = 7.8877e-10` vs baseline `9.2756e-12`); exact-zero wording replaced by rounding-bounded precision (`<= 0.00064%` static, `<= 0.00057%` AC `4.5 w_ref`). Fresh CPU `160^3 HE(alpha_sc)` ordinary (`oct=4.59e-13`, `full=4.89e-12`) vs `1.02`-stretched (`oct=4.66e-13`, `full=4.90e-12`) agree to **`max |dpsi| = 5.773e-13`**. | **PASS** |
| **Minor 2A (`B16` Bracket Resolution & `15x`/`5x` Scope)** | Matched `96^3` Madelung–VGF midpoint difference (`-0.0010` static / `-0.0010` AC6) lies strictly inside the bracket-propagated interval **`[-0.0020, +0.0000]`** (no physical/causal interpretation attached to `-2.38%` / `-2.08%` residual midpoint shares). Classification uses `15x` stopping condition while saved `96^3` width diagnostics at `5x` are `4.058–4.327` cells; strictly scoped as matched finite-window numerical evidence (`t_win = 18.0`, `dt = 0.0022`). | **PASS** |
| **Minor 2B (`B8` Stale JSON Provenance Note)** | Stale Round-7 note string `[0.2937, 0.2984]` corrected dynamically from parsed Round-5 array to **`[0.2938, 0.2984]`** (mid `0.2961`, `64^3`; `96^3` legacy check `[0.2787, 0.3134]`). | **PASS** |
| **Round-7 Archival Preservation** | All `3/3` files inside `round7_closeout/` verified byte-identical via SHA-256 (`3/3`). | **PASS** |

---

## 1. Minor `B13`: Exact Convergence Labels, Pure-CPU Full-Grid Equilibria & Rounding-Bounded Sensitivity

### 1.1 Fresh Pure-CPU Full-Grid Equilibrium Verification (`96^3` Cube Kernel & `160^3` Stretched Uniqueness)
Using reflection-symmetric octant DCT-I Anderson acceleration (`m = 6`) followed by exact full-grid $N^3$ `2x`-padded `rfftn` verification on `coords = (arange(N) - N//2) * dx` (zero GPU, 2 CPU threads), we report the octant residual `r_oct`, the exact full-grid even residual `r_even`, the full-grid total residual `r_full` (whose tiny odd component `r_odd` arises strictly from the single unbalanced `x = -L/2` boundary plane on an even-`N` centered grid), and the virial residual:

| Fresh CPU Verified Run ($L=10$) | Stretch | Octant Iters (`r_oct`) | Full-Grid `r_even` | Full-Grid `r_full` (`r_odd` bdry) | Full-Grid `rho(0)` | Full-Grid `mu` | Full-Grid `virial` | `even<1e-12` / `|vir|<1e-3` |
|---|---:|---:|---:|---:|---:|---:|---:|:---:|
| `96^3 HE(I_cube)` | `1.00` | `15` (`3.27e-13`) | **`3.27e-13`** | `1.054e-11` (`1.05e-11`) | `3.954147795664179` | `-3.7583772228` | `-2.693296e-03` | `PASS / FAIL` |
| `160^3 HE(alpha_sc)` ordinary | `1.00` | `17` (`4.59e-13`) | **`4.53e-13`** | `4.894e-12` (`4.87e-12`) | `4.131813476478614` | `-3.8187178005` | `+8.044953e-06` | `PASS / PASS` |
| `160^3 HE(alpha_sc)` stretched | `1.02` | `17` (`4.66e-13`) | **`4.79e-13`** | `4.896e-12` (`4.87e-12`) | `4.131813476476267` | `-3.8187178005` | `+8.044953e-06` | `PASS / PASS` |

- **`96^3 HE(I_cube)` discretization obstruction:** Converged to `r_oct = 3.27e-13`, full-grid even residual `r_even = 3.27e-13` (`< 1e-12`: `PASS`), and full-grid total residual `r_full = 1.054e-11` (matching Codex's `1.07e-11`), `96^3 HE(I_cube)` retains `rho(0) = 3.95414780` and continuum virial residual **`-2.693296e-03`** (`|virial| < 1e-3`: `FAIL`), independently confirming the $O(\Delta x^2)$ Madelung contact obstruction. In all tables citing the archived Round-7 `96^3 HE(I_cube)` GPU bracket state, that state is now explicitly labelled **`relaxed 900-iteration PBB state (r_eig = 2.01e-10)`** rather than a fully converged PBB state.
- **`160^3 HE(alpha_sc)` ordinary vs `1.02`-stretched equilibrium uniqueness:** Both initializations converge strictly below `1e-12` in reflection-symmetric / full-grid even residual (`r_oct = 4.59e-13` ordinary, `4.66e-13` stretched; `r_even = 4.53e-13`; full-grid total `4.894e-12` / `4.896e-12 < 1e-11`), with maximum pointwise absolute field difference across all `160^3 = 4,096,000` points **`max |psi_stretched - psi_ordinary| = 5.773e-13`** and central density difference **`|drho(0)| = 2.347e-12`** (`same_equilibrium_within_1e11 = PASS`).

### 1.2 Corrected Precision Qualification of Archived Round-7 `160^3` Dynamical Sensitivity
In the archived Round-7 GPU run, the `1.02`-stretched initialization requested `tol_res = 1e-12` but terminated at its `1,200`-iteration cap at **`r_eig = 7.8877e-10`** (compared with baseline **`r_eig = 9.2756e-12`**). Because Round-7 crossing times were archived rounded to `5` decimal places (`+-0.5e-5` each, permitting up to `1.0e-5` absolute difference between equal rounded values) and widths to `3` decimal places (`+-0.5e-3` each, permitting up to `1.0e-3 dx`), we replace Round 7's `0.000000%` wording with the exact rounding-consistent precision bounds:

| Protocol (`160^3 HE(alpha_sc)` Archived GPU) | Baseline `t_5` (`r_eig=9.28e-12`) | Archived Stretched `t_5` (`r_eig=7.89e-10`) | Archived Equality | Rounding-Consistent `|dt_5|/t_5` Bound | Baseline / Stretched `FWHM(5x)` | Rounding-Consistent `|dFWHM|` Bound |
|---|---:|---:|:---:|---:|---:|---:|
| Static $r(t)^2 V_{\rm pond}$ | `1.55952` | `1.55952` | `Identical to 5 dec` | **`<= 0.00064%`** (`|dt_5| <= 1.0e-05`) | `7.049` / `7.049 dx` | **`<= 1.0e-03 dx`** (`<= 0.0142%`) |
| AC $\nu = 4.5\,\omega_{\rm ref}$ | `1.74068` | `1.74068` | `Identical to 5 dec` | **`<= 0.00057%`** (`|dt_5| <= 1.0e-05`) | `6.288` / `6.288 dx` | **`<= 1.0e-03 dx`** (`<= 0.0159%`) |

Exact statement: for both tested `160^3` protocols, the archived baseline and `1.02`-stretched trajectories are **identical to all archived decimal places (`5` decimals in `t_5`, `3` decimals in `FWHM`; bounding relative timing sensitivity to `<= 0.00064%` static and `<= 0.00057%` at `4.5 w_ref`, rather than claiming exact zero sensitivity)**.

---

## 2. Minors `B16` & `B8`: Bracket Resolution Uncertainty, Finite-Window Scope & Corrected Provenance

### 2.1 Corrected `96^3` Matched Bracket Table & Interval-Propagated Residual Qualification (`B16`)
All four `96^3` configurations below share identical box `L = 10.0`, common base time step `dt = 0.0022`, and finite observation window `t_win = 18.0` (~`3.0 T_B`), with outcome classification determined by the **`15x` stopping condition** while saved resolution diagnostics at **`5x`** span **`FWHM_min(5x) = 4.058–4.327` cells** (`eta_cell(5x) = 0.629%–0.665%`). Consequently, these `96^3` brackets constitute **matched finite-window numerical onset evidence** rather than continuum critical thresholds (six-cell onset resolution `FWHM_min(5x) >= 6.0 dx` is established by the `160^3` ladder in Round 7, where all five runs pass at sampled `5x` onset and narrow below six cells by `10x`).

| `96^3` Configuration (`dt = 0.0022`, `t_win = 18.0`, `15x` stop) | Initial-State Convergence Label | Static Bracket (Mid) | AC `6.0 w_ref` Bracket (Mid) | Ratio `AC / Static` [Interval] |
|---|---|---:|---:|---:|
| `HE(alpha_sc)` | converged PBB (`r_eig=9.29e-12`) (`rho0=4.13517`) | `[0.29500, 0.29600]` (`0.29550`) | `[0.32600, 0.32700]` (`0.32650`) | **`1.1049x`** `[1.1014, 1.1085]` |
| `VGF(R=L)` | converged PBB (`r_eig=9.79e-12`) (`rho0=4.13132`) | `[0.29600, 0.29700]` (`0.29650`) | `[0.32700, 0.32800]` (`0.32750`) | **`1.1046x`** `[1.1010, 1.1081]` |
| `HE(I_cube)` | relaxed 900-iteration PBB state (`r_eig=2.01e-10`) (`rho0=3.95415`) | `[0.33000, 0.33100]` (`0.33050`) | `[0.36500, 0.36600]` (`0.36550`) | **`1.1059x`** `[1.1027, 1.1091]` |
| `HE(I_cube) legacy R6` | legacy Round-6 unrelaxed (`r_eig=4.53e-03`) (`rho0=4.12503`) | `[0.33800, 0.33900]` (`0.33850`) | `[0.37500, 0.37600]` (`0.37550`) | **`1.1093x`** `[1.1062, 1.1124]` |

**Bracket-Propagated Madelung–VGF Residual Uncertainty:**

| Protocol (`96^3`, `t_win = 18.0`) | Madelung Midpoint | VGF Midpoint | Midpoint Diff (`Mad - VGF`) | Exact Bracket-Propagated Interval | Legacy Residual Midpoint Share | Inside Bracket Resolution? |
|---|---:|---:|---:|---:|---:|:---:|
| Static $V_{\rm pond}$ | `0.2955` (`[0.2950, 0.2960]`) | `0.2965` (`[0.2960, 0.2970]`) | `-0.0010` | **`[-0.0020, +0.0000]`** | `-2.38%` *(midpoint arithmetic only)* | **PASS** |
| AC $6.0\,\omega_{\rm ref}$ | `0.3265` (`[0.3260, 0.3270]`) | `0.3275` (`[0.3270, 0.3280]`) | `-0.0010` | **`[-0.0020, +0.0000]`** | `-2.08%` *(midpoint arithmetic only)* | **PASS** |

Because `0.0000` lies at the endpoint of `[-0.0020, +0.0000]` for both protocols, the `-0.0010` midpoint difference between converged `HE(alpha_sc)` and converged `VGF` lies within the bracket resolution; **no physical or causal significance is attached to the sign or magnitude of the `-2.38%` / `-2.08%` residual midpoint shares**.

### 2.2 Corrected `B8` Round-5 Provenance Note (Stale `0.2937` Removed)
- Verified `64^3` Round-5 tight static VGF bracket: **`[0.2938, 0.2984]`** (midpoint **`0.2961`**).
- Verified `96^3` Round-5 wide static VGF check: **`[0.2787, 0.3134]`**.
- Dynamically generated provenance note in `round8_bmain_results.json`: *"Round-5 tight VGF static bracket [0.2938, 0.2984] (mid 0.2961) was computed at 64^3; 96^3 checked only [0.2787, 0.3134]. Round 7 provides the direct matched 96^3 tight VGF bracket [0.2960, 0.2970]."* (contains stale `0.2937`: **`False`**; matches parsed array exactly: **`PASS`**).

---

## 3. Round-7 Preservation Audit & Scoped Submission Boundaries

| Round-7 Artifact (`round7_closeout/`) | Expected SHA-256 | Verified Live SHA-256 | Match |
|---|---|---|:---:|
| `round7_bmain_gpu_closeout.py` | `218ef85366b0d5cd96add1aac165eb171d4b47fa618b47755c3846a15473a3c6` | `218ef85366b0d5cd96add1aac165eb171d4b47fa618b47755c3846a15473a3c6` | **PASS** |
| `round7_bmain_results.json` | `7c127fe8595ba1d261089fc6ee8127d580d659a39e2bcc91cdad268c69ed6682` | `7c127fe8595ba1d261089fc6ee8127d580d659a39e2bcc91cdad268c69ed6682` | **PASS** |
| `round7_bmain_closeout_report.md` | `6d88ace21a7e9a5154d212d961f346e61202b12d26fcc2551db149ab45a5081d` | `6d88ace21a7e9a5154d212d961f346e61202b12d26fcc2551db149ab45a5081d` | **PASS** |

All preserved physical scope boundaries from Round 7 remain strictly intact: (i) `B6` constrained radial Hessian applies within local formal perturbation theory; (ii) `160^3` `HE(alpha_sc)` five-run ladder passes `FWHM_min(5x) >= 6.0 dx` at sampled onset (`6.288–7.049 dx`, gate `PASS`) and narrows below six cells by `10x`; (iii) `160^3` `6.0 w_ref` `5x` tide-off (`5.043x -> 25.37x` in `dt = 0.156`, terminal `FWHM = 3.606 dx`) documents continued self-concentration over the recorded interval rather than singular blowup; (iv) `24/27` archived Keplerian runs retain their legacy truncated `VGF(R=L)` qualification alongside `3/3` outcome-preserving `96^3` `HE(alpha_sc)` vs `VGF` spot-checks (`PASS`).
