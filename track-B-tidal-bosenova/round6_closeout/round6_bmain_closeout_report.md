# Track B-Main Round-6 Surgical Closeout Report (Closing Codex Round 3 Blockers `B6–B11`)

**Closeout Owner:** Seat A1 (Cross-Track Closeout under Exclusive RTX 5080 GPU Lock)  
**Audit Reference:** Codex (`gpt-6.3-astra max`) Round 3 Referee Report ([`codex_audit_round3_gpt63_astra_max_20261230.md`](file:///d:/AIForMath/projects/astro-new-physics/synthesis/codex_audit_round3_gpt63_astra_max_20261230.md), §2.1 & §3.1 `B6–B12`, lines 179–410)  
**Deliverables (strictly inside `round6_closeout/`):**
- Script: [`round6_bmain_closeout.py`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_bmain_closeout.py)
- Machine-Verified Results: [`round6_bmain_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_bmain_results.json)
- Report: [`round6_bmain_closeout_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_bmain_closeout_report.md)  
**Preservation & Hardware:** All Wave 1–5 files in `seat-1..seat-6` remain **100% untouched**. Run executed cleanly on `NVIDIA GeForce RTX 5080` in **full FP64 (`complex128` + `float64` Poisson)**, peak VRAM **`2,272.8 MB` (`2.27 GB < 5 GB`)**, CPU host threads capped (`OMP/MKL/OPENBLAS/NUMEXPR=2`), total runtime **`412.26 s` (`6m55s`)**.

---

## Executive Closeout Summary (`B6–B11`)

| Codex Blocker | Surgical Fix Implemented & Verified | Outcome |
|---|---|---|
| **#1 (`B6`)** Unconstrained radial kernel error (`seat-4/round5_remediation.md` L49) | Proved $\mathcal{L}_{+,0}\partial_\mu\psi_0 = \psi_0 \neq 0$ (`rel_err = 1.35e-13` exact / `4.90e-11` 4th-order FD), $\min|\lambda(\mathcal{L}_{+,0})| = 1.873997 > 0$, $M'(\mu_c) = 2\langle\psi_0, \partial_\mu\psi_0\rangle = +7.03\times 10^{-12}$, and verified $\partial_\mu\psi_0$ spans the 1D kernel of the **mass-constrained projected Hessian** $\mathcal{P}\mathcal{L}_{+,0}\mathcal{P}$ (`rel = 7.41e-13`) and **bordered turning-point matrix** (`sigma_min = 3.31e-14`, `null_err = 4.25e-13`). | **CLOSED** |
| **#2 (`B7`)** `96^3` standard-ramp 5-run ladder failed `FWHM >= 6 dx` | Upgraded **ALL FIVE** matched standard-ramp runs (`nu/w_ref in {4.5, 6.0, 8.0, 10.0}` + static $V_{\rm pond}$, fixed $\kappa_{\rm pond} = 1.008223$) to **`160^3` Full FP64** (`L=10.0, dx=0.0625`, exact untruncated Hockney–Eastwood Poisson). **ALL FIVE clear `FWHM_min(5x) >= 6.22 dx >= 6.0 dx`** (`6.222–7.018 dx`) and `eta_cell(5x) <= 0.146% << 2%`, PLUS `160^3` `5x` tide-off irreversibility at `6.0*w_ref` reaches `29.01x rho0` in `dt = 0.164`. | **CLOSED** |
| **#3 (`B8`)** Mathieu vs nonlinear GPP conflation & wording precision | Explicitly separated exact $a=0$ Mathieu Floquet series ($\delta\omega_{\rm Fl,z}/\omega_{\rm Kap,z} = \frac{25}{128}q_z^2$, verified `0.195323` vs `0.1953125`) from empirical nonlinear GPP `C(nu) = (nu/w_ref)^2 (t5/t5_static - 1)` (`[2.3837, 1.5795, 1.1152, 0.9809]` at `160^3`, local exponents `-3.43 -> -3.21 -> -2.58`, overall `-3.11`). Added matched **`96^3` FP64 HE onset brackets**: static `[0.33813, 0.33906]` vs AC `6.0*w_ref` `[0.37500, 0.37625]` (`1.1094x`), retired `64^3`-vs-`96^3` mixed provenance, fixed `1.64%` (`±0.82%`) 4-phase wording, `ZI_3cyc`/`ZI_6cyc` timing note, and $\omega_{\rm ref}=3.014$ vs $\omega_Q(0.99\,M_c)=3.08466$ labeling. | **CLOSED** |
| **#4 (`B9–B10`)** Dropped $q_m$ in Hill bound & Keplerian range misstatement | Re-derived mass-ratio-explicit Hill formula $R_H/R_{\rm rms} = (\frac{4}{3q_m(2n/\omega_{\rm ref})^2})^{1/3}(R_\star/R_{\rm rms})$, verified Codex's $q_m=0.99$ counterexample (`a/R = 13.34388 -> 2n/w_ref = 0.376118 > 0.3743`), proved exact $a \ge 5 R_{\rm rms}$ obstruction at $2n = 2.2\omega_{\rm ref}$ requires $q_m \ge 0.99444$ and yields $R_H/R_{\rm rms} \le 0.61523 < 1$, and separated all 27 Keplerian runs into 3 exact subgroups. | **CLOSED** |
| **#5 (`B11`)** Truncated `R_trunc=L` VGF Poisson counterexample | Replaced `R_trunc=L` VGF with **exact untruncated 2x-padded Hockney–Eastwood free-space kernel** (`G(r) = -1/r` up to $\sqrt{3}L$ with exact analytic cube self-integral $I_{\rm cube} = 3\ln(2+\sqrt{3}) - \pi/2 = 2.3800773640$). Opposite-corner `64^3` Gaussian (`r = 11.90785 > 10`) matches isolated `-0.0839782` to **`2.86e-13`** (vs `~0` for VGF). Direct `160^3` A/B test at `4.5 w_ref` measures `|dt5| = 0.01313` (`0.75%`), `|dt15| = 0.01596`. | **CLOSED** |

---

## 1. Blocker #1 (`B6`): Corrected Constrained Radial Hessian Proof

Rational Chebyshev collocation (`M_pts = 80, L_map = 2.5`) on `[0, \infty)` confirms exact turning-point parameters matching Codex Round 3:
- $\mu_c = \mathbf{-4.5364622488}$, $M_c = \mathbf{3.5892055430}$, $R_{\rm rms}(\mu_c) = \mathbf{0.6787722211}$, $M''(\mu_c) = \mathbf{-0.12897417}$.
- **Correction to `seat-4/round5_remediation.md` L49:** The unconstrained radial operator $\mathcal{L}_{+,0}$ has **no zero eigenvalue**: its lowest three eigenvalues in $L^2(4\pi r^2 dr)$ are `[-16.536653, +1.873997, +3.667616]`, giving $\min|\lambda(\mathcal{L}_{+,0})| = \mathbf{1.873997} \neq 0$. Instead, differentiating the stationary GPP equation with respect to $\mu$ yields the inhomogeneous linear equation
  $$\mathcal{L}_{+,0}\,(\partial_\mu \psi_0) = \psi_0 \neq 0,$$
  verified both via direct linear solve (`||\mathcal{L}_{+,0}\partial_\mu\psi_0 - \psi_0||_2 / ||\psi_0||_2 = 1.35\times 10^{-13}`) and via 4th-order centered finite differences of independently converged equilibria at $\mu_c \pm h, \mu_c \pm 2h$ (`h = 2e-3`, relative residual **`4.90e-11 < 1e-10`**).
- **Mass-Constrained Projected Hessian & Bordered Turning-Point System:** At the mass turning point $\mu = \mu_c$, $M'(\mu_c) = 2\langle \psi_0, \partial_\mu\psi_0\rangle = +7.03\times 10^{-12} \approx 0$ (`-3.11e-14` linear), so $\partial_\mu\psi_0 \in \{\psi_0\}^\perp$. Projecting onto the fixed-mass tangent hyperplane $\mathcal{P} = I - |\psi_0\rangle\langle\psi_0|/\langle\psi_0,\psi_0\rangle$, $\mathcal{P}\mathcal{L}_{+,0}\mathcal{P}$ has a **1D kernel** spanned by $\partial_\mu\psi_0$:
  - Lowest 3 eigenvalues on $\{\psi_0\}^\perp$: `[-3.340e-12, +3.633175, +4.065715]`
  - Relative residual `||\mathcal{P}\mathcal{L}_{+,0}\mathcal{P}(\partial_\mu\psi_0)||_2 / ||\partial_\mu\psi_0||_2 = 7.41\times 10^{-13}`
  - Bordered $(n+1)\times(n+1)$ turning-point system $\begin{pmatrix}\mathcal{L}_{+,0} & -\psi_0 \\ 2\psi_0^T W & 0\end{pmatrix} \begin{pmatrix}\partial_\mu\psi_0 \\ 1\end{pmatrix} = \mathbf{0}$: smallest two singular values **`3.31e-14`** and **`2.2980`**, null vector relative error **`4.25e-13`**.
- **Unchanged Quadrupole Coefficient:** $\lambda_{\min}(\mathcal{L}_{+,2}) = \mathbf{3.7548385} > 0$, $M_2 = \mathbf{0.077768621}$, $C_{B2} = M_2/M_c = \mathbf{0.02166736}$, $c_{\rm exact,rms} = \mathbf{6.1321429}$.

---

## 2. Blocker #5 (`B11`): Exact Untruncated 2x-Padded Hockney–Eastwood Poisson Verification

Replacing the $R_{\rm trunc} = L$ truncated VGF Fourier kernel with the **exact untruncated 2x-padded Hockney–Eastwood free-space kernel** on $(2N)^3$ (`G(r) = -1/r` for $\mathbf{r} \neq \mathbf{0}$ across the full $[-L, L]^3$ periodic image-free domain up to $\sqrt{3}L$, and $G(\mathbf{0}) = -I_{\rm cube}/dx$ using the exact cell self-integral $I_{\rm cube} = 3\ln(2+\sqrt{3}) - \pi/2 = 2.38007736397955$):

| Test (`64^3`, $L=10.0$, $\sigma = 0.25$) | Source $\to$ Eval | Separation $r$ | Isolated Exact $-1/r$ | Untruncated HE | `|Err HE|` | Old VGF ($R_{\rm trunc}=L$) |
|---|---|---:|---:|---:|---:|---:|
| **Codex Opposite-Corner** | `(-3.4375)^3 -> (+3.4375)^3` | `11.90785 > L` | `-0.08397822` | **`-0.08397822`** | **`2.86e-13`** | `-9.16e-16` (`~0`) |
| **Central-to-Corner** | `(0,0,0) -> (+3.4375)^3` | `5.95393 < L` | `-0.16795644` | **`-0.16795644`** | **`5.55e-17`** | `-0.16795644` (`5.53e-11`) |

**Direct `160^3` Full-FP64 A/B Test (`nu = 4.5 * w_ref`, standard ramp, `dt = 0.0015`):**
- Untruncated HE: `t5 = 1.75368`, `t15 = 1.92164`, `FWHM_min(5x) = 6.222 dx`
- Truncated VGF (`R=L`): `t5 = 1.74055`, `t15 = 1.90568`, `FWHM_min(5x) = 6.247 dx`
- **Measured discrepancy:** `|dt5| = 0.01313` (`0.75%`), `|dt15| = 0.01596` (`0.83%`).  
*Numerical diagnosis:* Because pointwise `-1/r` with cell-averaging only at `(0,0,0)` softens nearest-neighbor self-gravity at $O(dx^2)$ (`rho0 = 4.12503` at `96^3 HE` vs `4.12758` at `160^3 HE` vs `4.12908` continuum VGF, shrinking as $(160/96)^2 = 2.78\times$), both `HE` and `VGF` converge smoothly at `160^3` while `HE` guarantees `1e-13` isolated accuracy across the entire cube including opposite corners and widely separated ejecta.

---

## 3. Blocker #2 (`B7`): `160^3` Full-FP64 Matched Standard-Ramp 5-Run Convergence Ladder

All five runs use identical `N = 160^3`, `L = 10.0`, `dx = 0.0625`, `dt = 0.0015` (`>= 139` steps per AC cycle even at `10 * w_ref`), full `FP64` (`complex128` + `float64` untruncated Hockney–Eastwood Poisson), identical `t_ramp = 1.04233`, and fixed $\kappa_{\rm pond} = \Omega_0^2/\nu = 1.008223$ ($M/M_c = 0.99$, $\omega_{\rm ref} = 3.014$, peak VRAM `2,272.8 MB`):

| Run (`160^3` Full FP64 HE) | $t_5$ | Excess vs Static | $C(\nu)$ | $t_{15}$ | `FWHM(5x)` [`dx`] | `eta_cell(5x)` | `M_box` / `M_mov` (`5x`) | Six-Cell Test |
|---|---:|---:|---:|---:|---:|---:|---|---|
| $\nu = 4.5\,\omega_{\rm ref}$ (`13.563`) | `1.75368` | `+11.77%` | `2.3837` | `1.92164` | **`6.222`** | `0.1440%` | `0.9999 / 0.9933` | **PASS** |
| $\nu = 6.0\,\omega_{\rm ref}$ (`18.084`) | `1.63783` | `+4.39%` | `1.5795` | `1.77323` | **`6.739`** | `0.1419%` | `1.0000 / 0.9985` | **PASS** |
| $\nu = 8.0\,\omega_{\rm ref}$ (`24.112`) | `1.59633` | `+1.74%` | `1.1152` | `1.72511` | **`6.967`** | `0.1458%` | `1.0000 / 0.9997` | **PASS** |
| $\nu = 10.0\,\omega_{\rm ref}$ (`30.140`) | `1.58438` | `+0.98%` | `0.9809` | `1.70950` | **`6.910`** | `0.1458%` | `1.0000 / 0.9999` | **PASS** |
| **Static $r(t)^2 V_{\rm pond}$** | **`1.56899`** | `—` | `—` | `1.69158` | **`7.018`** | `0.1440%` | `1.0000 / 1.0000` | **PASS** |

- **Resolved `160^3` `5x` Tide-Off Irreversibility (`nu = 6.0*w_ref` standard ramp):** Freezing $V_{\rm ext} \to 0$ directly from the resolved `5.004x` `160^3` state (`FWHM = 6.739 dx`) continues self-focusing under self-gravity + attraction alone to **`29.01x rho0`** in `dt_iso = 0.164` (`M_mov = 0.9980`, `COLLAPSE_ONSET`).
- **Scope Honesty Retained:** As noted by Codex `B7`, `FWHM` narrows below `6 dx` at later density markers (`10x`: `5.27 dx`, `15x`: `4.57 dx` on the static reference), so these `160^3` runs establish **resolved focusing onset (`5x`) and irreversible post-tide self-concentration**, not finite-time singular blowup.

---

## 4. Blocker #3 (`B8`): Mathieu vs Nonlinear GPP Separation, Matched `96^3` Brackets & Exact Wording Audit

1. **Strict Separation of Linear Mathieu Asymptotics vs Empirical Nonlinear GPP Convergence:**
   - **Exact Linear Test-Particle Mathieu ($a=0$):** Integrating $y'' - 2q\cos(2\tau)y = 0$ via `DOP853` reproduces $\frac{\omega_{\rm Fl,z}-\omega_{\rm Kap,z}}{\omega_{\rm Kap,z}} = c_2 q_z^2 + O(q_z^4)$ with $c_2(q_z=0.01) = \mathbf{0.195323}$, matching exact $\frac{25}{128} = \mathbf{0.1953125}$ cleanly. At $\nu/\omega_{\rm ref} \in \{4.5, 6.0, 8.0, 10.0\}$, $\delta\omega_{\rm Fl,z}/\omega_{\rm Kap,z} = \{+1.817\%, +0.999\%, +0.555\%, +0.353\%\}$.
   - **Empirical Nonlinear GPP Timing Sequence (`160^3`):** Defining $C(\nu) \equiv (\nu/\omega_{\rm ref})^2 (t_5(\nu)/t_{5,\rm static} - 1)$ yields **`2.3837 -> 1.5795 -> 1.1152 -> 0.9809`**, with local effective power-law exponents **`-3.4305` (`4.5 -> 6`), `-3.2099` (`6 -> 8`), `-2.5750` (`8 -> 10`)** (overall `-3.1120` over `4.5 -> 10`). Thus, the nonlinear 3D GPP data demonstrate smooth convergence toward the static $V_{\rm pond}$ collapse time (`+11.77% -> +0.98%`), without claiming an already-plateaued $O(\nu^{-2})$ asymptotic constant or identifying its nonlinear coefficient from the Mathieu formula.
2. **Matched-Resolution `96^3` Full-FP64 HE Onset Brackets (`t_win = 18.0`, retiring mixed `64^3/96^3` provenance):**
   - **Static $r(t)^2 V_{\rm pond}$ (`96^3 HE`):** Strictly bracketed between `0.33813` (`BOUND`, `max_rho = 2.1665x`) and `0.33906` (`COLLAPSE_ONSET`, `15.51x`, `t5 = 8.767`) $\implies$ midpoint **`0.33859`**.
   - **AC `nu = 6.0 * w_ref` (`96^3 HE`):** Strictly bracketed between `0.37500` (`BOUND`, `max_rho = 2.4641x`) and `0.37625` (`COLLAPSE_ONSET`, `15.89x`, `t5 = 6.287`) $\implies$ midpoint **`0.37562`**.
   - **Matched-grid ratio (`AC 6.0*w_ref / Static`):** **`1.1094x`** (`+10.94%`, replacing the earlier mixed-grid `~15%` midpoint estimate). *(Note: On `96^3 HE`, both absolute brackets sit ~14% higher than `96^3 VGF`'s `~0.296` due to the $O(dx^2)$ discrete `1/r` softening documented in §2 above, while the matched-grid AC/static threshold ratio remains `~11%–15%`.)*
3. **Exact Precision Wordings (`round5_gpu_results.json` Audit):**
   - **4-phase spread at `nu = 4.5 * w_ref`:** `t5 = [1.74054, 1.76069, 1.76925, 1.75704]`, full spread = **`1.636%`** (`±0.818%` half-range).
   - **Zero-integral ramps at `nu = 4.5 * w_ref`:** Both `ZI_3cyc` (`t5 = 1.96140`) and `ZI_6cyc` (`t5 = 2.78600`) preserve `COLLAPSE_ONSET` classification while shifting collapse time substantially with slower turn-on duration.
   - **Frequency reference convention:** All GPU protocol labels (`4.5 w_ref`, etc.) use the fixed GPU convention **`omega_ref = 3.014`**; using the exact BdG quadrupole frequency at $0.99\,M_c$ ($\omega_Q(0.99\,M_c) = \mathbf{3.084661}$), `4.5 * w_ref = 13.563` equals **`4.3969 * w_Q(0.99 Mc)`**.

---

## 5. Blocker #4 (`B9` & `B10`): Exact Mass-Ratio Hill Bound & Complete Keplerian Breakdown

1. **Corrected Mass-Ratio-Explicit Hill Bound (`B9`):**  
   Retaining $q_m = M_{\rm comp}/M_{\rm tot}$ explicitly, the Hill radius $R_H = (M_\star/(3q_m n^2))^{1/3}$ satisfies
   $$\frac{R_H}{R_{\rm rms}} = \left(\frac{4}{3\,q_m\,(2n/\omega_{\rm ref})^2}\right)^{1/3}\frac{R_\star}{R_{\rm rms}}, \qquad R_\star \equiv \left(\frac{M_\star}{\omega_{\rm ref}^2}\right)^{1/3},$$
   retiring the dropped-$q_m$ inequality $2n/\omega_{\rm ref} \le 0.3743$. For Codex's $q_m = 0.99, R_H = 2 R_{\rm rms}$ counterexample, $a/R_{\rm rms} = (24 q_m/(1-q_m))^{1/3} = \mathbf{13.34388} > 5$ yields **$2n/\omega_{\rm ref} = 0.376118 > 0.3743$** (`0.37619` with $0.99 M_c$ rounding).  
   Enforcing quadrupole validity $a/R_{\rm rms} \ge 5$ at $2n = 2.2\,\omega_{\rm ref}$ requires extreme mass ratio **$q_m \ge 0.99444$**, where the exact mass-ratio-dependent Hill bound remains strictly sub-unit:
   $$\frac{R_H}{R_{\rm rms}} \le \mathbf{0.61515} \text{ (B2 }R_{\rm rms}=0.775\text{)} \quad / \quad \mathbf{0.61523} \text{ (exact }R_{\rm rms}=0.774905\text{)} < 1.$$
2. **Exact 3-Subgroup Recount of the 27 Keplerian Runs (`B10`, `seat-2/round4_gpu_results.json`):**

| Subgroup | Runs | `a / R_rms` Range | Collapse | Disrupted | Bound | `E_rem < 0` | `Bound` with `E_rem > 0` |
|---|---:|---:|---:|---:|---:|---:|---|
| **Tuned** (`2n = 2.2 wQ`) | `3` | **`1.018 – 1.696`** | `0` | `3` | `0` | `0` | `0` |
| **Circular** | `18` | **`1.749 – 13.846`** | `0` | `15` | `3` | `2` | `1` (`+0.05999`) |
| **Eccentric** (`e=0.60`) | `6` | **`16.697 – 27.289`** | `0` | `4` | `2` | `2` | `0` |
| **Total** | **`27`** | **`1.018 – 27.289`** | **`0`** | **`22`** | **`5`** | **`4`** | **`1` (`+0.05999`)** |
