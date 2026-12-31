# Round 6 Surgical Closeout Dossier — Paper A-I & Track B-Main (For Codex Round 4 Verification)

**Date (UTC):** `2026-12-30`  
**Audit Baseline:** [`codex_audit_round3_gpt63_astra_max_20261230.md`](file:///d:/AIForMath/projects/astro-new-physics/synthesis/codex_audit_round3_gpt63_astra_max_20261230.md) (`gpt-6.3-astra`, `max`, read-only):
- **Rank #1 — Paper A-I (Theory):** `83 / 100` (*Major Revision — MNRAS / PRD*, 5 remaining blockers: `A7–A11` + Lemma 1 + Thm 1B(3)).
- **Rank #2 — Track B-Main (3D GPP):** `81 / 100` (*Major Revision — PRD*, 5 remaining blockers: `B6–B11`).

**Provenance Policy:** All Wave 1–5 files across `track-A-hollow-gaia/` and `track-B-tidal-bosenova/` remain untouched byte-for-byte. Every Round-6 closeout artifact is strictly additive, independently audited by BOTH Seat `A4` (Blind Red Team) and Seat `A5` (Independent Verifier, including fresh independent `160^3` Full-FP64 GPU runs on RTX 5080), with `0` banned hype words and `0` transcription mismatches.

---

## 1. Paper A-I (Microlensing Identifiability Theory — Target: *MNRAS / PRD*, Round 3 Anchor `83 / 100`)

### 1.1 Verified Artifacts & SHA-256 Receipts
- **Author (`Seat A3`):**
  - [`round6_identifiability_theorem.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round6_identifiability_theorem.md) — `sha256: 49b5292f7f6e7014d3f9ed3a9b369438f86351e68cab3708e657bf77dc54f357`
  - [`round6_theorem_verify.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round6_theorem_verify.py) — `sha256: 993b1834696aa9a012559a80d421520b424d1fe71c7ad28dba497c6918cebcd6`
  - [`round6_theorem_verify_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round6_theorem_verify_results.json) — `sha256: 17691be6f9db07fff5df7bb825a413185f0ea974a258003c13c86f26e69828c1` *(identical scientific outputs to initial `a07ad9c6...`; only `"runtime_sec"` refreshed during audit import)*
- **Independent Sign-Offs (UNCONDITIONAL PASS):**
  - `Seat A4` Red-Team Sign-Off: [`round6_a3_redteam_signoff.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/round6_a3_redteam_signoff.md) (`0/200` shell violations, `7.21e-34`, `3.67e-21`, `133` adversarial spline corners `<= 3.16e-6`)
  - `Seat A5` Verifier Sign-Off: [`round6_a3_verification_signoff.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/round6_a3_verification_signoff.md) (`92/92` table entries matched, `0` mismatches, `0` banned words)

### 1.2 1-to-1 Closure of All 5 Codex Round-3 Blockers (`A7–A11`)
1. **Blocker #1 (`A8` — Analytic No-Fold Shell-Edge Threshold & Root Isolation): CLOSED**
   - Proved analytically (Proposition 2A): on $(0, i)$, $\kappa'' > 0 \implies u''(x) \le -\frac{4}{3}\kappa'(x) < 0$ unconditionally; on $(i, o)$, $u''(x) = P(q)/(D x^3 q) > 0$ whenever $\delta \le 2/3$ and $P(s) = 3 o^2 i^2 - 2 s(D - s^3) > 0$ (and $u'(i) < 1$ unconditionally), so $\min_{x\ge 0} u'(x) = u'(i) = 1 + \frac{1 - s^3/D}{i^2} - \frac{3s}{D}$ is uniquely attained at $x = i$. Independently verified across `200` random shells (`0/200` violations) and 60-digit `mpmath`:
     - Exact threshold at $\xi = 1.5$: **`delta_crit(1.5) = 0.2273648700269328509576072176...`** (A4 & A5 independent match `7.21e-34`).
     - At $\delta = 0.227363 < \delta_{\rm crit}$: $u'(i) = -5.12596900522\times 10^{-6} < 0$, isolating exact simple folds $x_1 = 1.3294777499941310025$, $x_2 = 1.329480056267428686$ (caustic separation `5.9109387793e-12`).
     - At $\delta = 0.227365 > \delta_{\rm crit}$: $u'(i) = +3.562694\times 10^{-7} > 0, P(s) > 0 \implies$ zero folds proved.
     - At $\delta = 0.35$: exact $\min_{x\ge 0} u'(x) = u'(i) = \mathbf{0.24076271363508101378...}$
2. **Blocker #2 (`A7` — Sufficient-Only Corollary 1C & Repaired Lemma 1): CLOSED**
   - Corollary 1C stated strictly as a **sufficient** condition under $u \in C^0(\mathbb{R}) \cap C^1(\mathbb{R}\setminus\{0\})$ with $u(0) = 0$; all $C^1$-necessity/sharpness claims removed. Incorporates Codex's continuous non-$C^1$ lens $m(r) = (r/(1+r))^{3/2}$ ($r_c = 0.099665, u(r_c) = -0.174102, r_E = 0.380278$, verified to `4.16e-17`), contrasted against origin-discontinuity counterexamples ($m(x) = 1 - e^{-x}$ and central point mass).
   - Lemma 1 separates direct integral monotonicity for any monotonically non-increasing $\kappa$ (verified on non-AC downward step) from its locally absolutely continuous special case.
3. **Blocker #3 (`A9` — Partial-Occultation Formula, Interior Limb Trace $I(\rho_*^-)$, & Analytic Uniqueness): CLOSED**
   - Retracted false universal positive-polarity claim for $R_{\rm occ} > R_{\rm crit}(\rho_*)$; derived exact closed-form $g_{\rm partial}(\rho_*, R_{\rm occ}) = \frac{\rho_* x_+ \mu_+}{x_+^2 - R_{\rm occ}^2} - 1$ for $R_{\rm crit} < R_{\rm occ} < 1$, confirming Codex's counterexample $g_{\rm partial}(1, 0.8) = \mathbf{-0.0422676244 < 0}$ (2D quadrature match `3.69e-11`) and exact zero-crossing $R_{\rm occ,0}(1) = 0.8506508084$.
   - Restated Eq. (15) strictly via interior left-hand trace $I(\rho_*^-)$ under piecewise-$C^1$/left-continuous limb regularity, explicitly displayed $w_\Gamma(t) = 1 - \Gamma(1 - \frac{3}{2}\sqrt{1-t^2})$, and proved **analytic existence and uniqueness** of $\rho_{*,\rm flip}(\Gamma)$ for all $\Gamma \in [0, 1)$ via strict monotonicity $\frac{d}{d\rho_*}\ln N < \frac{-2\rho_*^2-4}{\rho_* s^2} < 0$ and $J_\Gamma'(\rho_*) > 0$ (all 6 roots matched to `<= 3.67e-21`).
4. **Blocker #4 (`A10` & `A11` — Open-Domain Confusion Minima & Upgraded `96 × 360` Log-Limb Spline): CLOSED**
   - Removed the artificial $+10^{-4}$ offset and optimized over $f_L \in (f_{L,\min}, f_{L,\max})$: reproduces Codex's $\rho_*=0.25, f_L=0.28105$ (`0.50356609`, right-hand limit `0.50347598`, subinterval sup `0.72658956`) and $\rho_*=3.0$ (`0.20162670` at $f_L=0.53804798$), reported strictly as empirically optimized numerical values.
   - Upgraded spline to `96 × 360` ($\varepsilon = 10^{-8}$): Codex's limb point ($\rho_*=0.06, z=0.999998$, $A_{\rm ref} = 21.2464068971$) drops `14×` to `|dA| = 1.32e-6, |dg| = 6.85e-8`; 10,000-pt test-grid maxima `2.64e-6 / 6.72e-7` (and `A4`'s 133 adversarial limb/corner probes `<= 3.16e-6`) are reported strictly as empirical test-grid maxima, not uniform analytic bounds.
5. **Blocker #5 (Theorem 1B(3) Affine Finite-Source Invariance): CLOSED**
   - Explicitly requires the complete lensed image support of the finite source disk to lie strictly inside the affine mapping region, with no additional contributing image branches outside that region.

---

## 2. Track B-Main (Static & High-Frequency AC Tidal Stability of 3D GPP Boson Stars — Target: *PRD*, Round 3 Anchor `81 / 100`)

### 2.1 Verified Artifacts & SHA-256 Receipts
- **Author (`Seat A1`, RTX 5080 Full FP64, peak VRAM `2,272.8 MB`):**
  - [`round6_bmain_closeout_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_bmain_closeout_report.md) — `sha256: a1949e7f5161792d214814488252670db448d14c78fb5f6d636f7a5cf4dc9bcc`
  - [`round6_bmain_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_bmain_results.json) — `sha256: a026422b20f242fdab26d28400080d673c09a3a6ee9c9d8d69d0f3e9a8bbc1f8`
  - [`round6_bmain_closeout.py`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_bmain_closeout.py) — `sha256: e8f113b48ae75b3f89b953e6c423de4a4af69b5ca93730e6c52dc07f4a03585c`
- **Independent Sign-Offs (UNCONDITIONAL PASS):**
  - `Seat A4` Red-Team Sign-Off: [`round6_a4_redteam_signoff.md`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_a4_redteam_signoff.md) (exact 3D simple-cubic Madelung quadrature proof!)
  - `Seat A5` Verifier Sign-Off: [`round6_a5_verification_signoff.md`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_a5_verification_signoff.md) (independent `160^3` Full-FP64 GPU reproduction with independent ground-state solver `0.064%–0.071%`, `59/59` table match, `0` banned words)

### 2.2 1-to-1 Closure of All 5 Codex Round-3 Blockers (`B6–B11`)
1. **Blocker #1 (`B6` — Constrained Radial Hessian Proof): CLOSED**
   - Retracted false unconstrained-kernel wording; explicitly proved & verified: unconstrained $\mathcal{L}_{+,0}$ has $\min|\lambda(\mathcal{L}_{+,0})| = 1.873997 \neq 0$ (`[-16.536653, +1.873997, +3.667616]`), $\mathcal{L}_{+,0}\partial_\mu\psi_0 = \psi_0$ (`1.35e-13` linear, `4.90e-11` 4th-order FD), $M'(\mu_c) = 2\langle\psi_0, \partial_\mu\psi_0\rangle = +7.03\times 10^{-12}$, $M''(\mu_c) = -0.128974$, mass-constrained projected Hessian $P\mathcal{L}_{+,0}P$ has exact 1D kernel spanned by $\partial_\mu\psi_0$ (`-3.34e-12`, null residual `7.41e-13`), and bordered turning-point matrix has $\sigma_{\min} = 3.31\times 10^{-14}$ vs $\sigma_2 = 2.2980$.
2. **Blocker #2 (`B7` — ALL 5 Matched Standard-Ramp Runs Resolved at `160^3` Full-FP64 with Untruncated Hockney–Eastwood Poisson!): CLOSED**
   - Every single run in the direct convergence ladder (`L = 10.0`, `dx = 0.0625`, `dt = 0.0015`, $\kappa_{\rm pond} = 1.008223$, untruncated 2x-padded Hockney–Eastwood) clears **`FWHM(5x) >= 6.0 dx`** and `eta_cell(5x) <= 0.146%`:
     | Protocol (`160^3` Full-FP64 HE) | `t5` | Excess vs Static | `C(nu)` | `t15` | `FWHM(5x)` | `eta_cell(5x)` | `M_mov` | 6-Cell Gate |
     |---|---:|---:|---:|---:|---:|---:|---:|:---:|
     | **Static $V_{\rm pond}$** | `1.56899` *(A5: `1.56798`)* | — | — | `1.69158` | **`7.018 dx`** *(A5: `7.012`)* | `0.1440%` | `1.0000` | **PASS** |
     | **`4.5 w_ref`** | `1.75368` | `+11.77%` | `2.3837` | `1.92164` | **`6.222 dx`** | `0.1440%` | `0.9933` | **PASS** |
     | **`6.0 w_ref`** | `1.63783` | `+4.39%` | `1.5795` | `1.77323` | **`6.739 dx`** | `0.1419%` | `0.9985` | **PASS** |
     | **`8.0 w_ref`** | `1.59633` | `+1.74%` | `1.1152` | `1.72511` | **`6.967 dx`** | `0.1458%` | `0.9997` | **PASS** |
     | **`10.0 w_ref`** | `1.58438` *(A5: `1.58326`)* | `+0.98%` *(A5: `+0.974%`)* | `0.9809` | `1.70950` | **`6.910 dx`** *(A5: `6.941`)* | `0.1458%` | `0.9999` | **PASS** |
   - Direct `160^3` `5x` tide-off (`V_ext = 0`) at `6.0 w_ref` continues irreversibly to `29.01x rho0` in `dt = 0.164` (`M_mov = 0.9980`). Explicitly framed as resolved focusing onset & continued concentration (NOT finite-time singular blowup proof).
3. **Blocker #3 (`B8` — Separate Exact Mathieu Asymptotics from Empirical GPP Timing & Precision Audit): CLOSED**
   - Exact test-particle $a=0$ Mathieu coefficient `25/128 = 0.1953125` (`0.19532323` via DOP853) is strictly separated from the empirical `160^3` nonlinear GPP timing sequence `C(nu) = [2.3837, 1.5795, 1.1152, 0.9809]` (local exponents `-3.43 -> -3.21 -> -2.58`, explicitly noting no asymptotic plateau is claimed!).
   - Matched `96^3` Full-FP64 HE onset brackets (`t_win = 18.0`): static `[0.33813, 0.33906]` (mid `0.33859`) vs AC `6.0 w_ref` `[0.37500, 0.37625]` (mid `0.37562`), ratio `1.1094x` (retiring mixed `64^3/96^3` brackets).
   - Precision wordings locked: 4-phase full spread `1.636%` (`±0.818%` half-range), `ZI_3cyc = 1.96140` vs `ZI_6cyc = 2.78600` (outcome invariant, onset timing ramp-dependent), and $\omega_{\rm ref} = 3.014$ (GPU convention) vs exact radial $\omega_Q(0.99 M_c) = 3.084661$ (`4.5 w_ref = 4.3969 wQ_exact`). *(Tiny non-blocking JSON key note: `b8_wording_audit` uses keys `"nu6_4phase_t5"`/`"nu6_zi_t5"` for the `nu = 4.5*w_ref` controls; report text L84–85 is exact.)*
4. **Blocker #4 (`B9` & `B10` — Exact Mass-Ratio Hill Bound & Full Keplerian Separation Subgroups): CLOSED**
   - Verified Codex B9 counterexample (`q_m = 0.99, R_H = 2R => a/R = 13.34388 => 2n/w_ref = 0.376121 > 0.3743`); retired dropped-$q_m$ inequality. Enforcing $a \ge 5R$ at $2n = 2.2\omega_{\rm ref}$ requires $q_m \ge 0.99444$ and yields $R_H/R \le 0.61523 < 1$ with explicit $q_m$ dependence.
   - All 27 Keplerian runs (`0` collapse, `22` disrupted, `5` bound [`4 E_rem < 0`, `1 +0.05999`]) reported across all 3 exact separation subgroups: tuned (`3`): `1.018–1.696`, circular (`18`): `1.749–13.847`, eccentric (`6`): `16.697–27.289`.
5. **Blocker #5 (`B11` — Untruncated 2x-Padded Hockney–Eastwood Poisson + Exact Madelung Contact-Term Resolution): CLOSED**
   - Analytic cube self-integral $I_{\rm cube} = 3\ln(2+\sqrt{3}) - \pi/2 = 2.3800773640$ passes Codex's `64^3` opposite-corner Gaussian test (`(-3.4375)^3 -> (+3.4375)^3`, separation `11.90785 > L = 10`): expected `-0.08397822`, HE `-0.08397822` (**`abs_err = 2.86e-13`, `rel_err = 3.40e-12`** vs old truncated VGF `-9.16e-16`).
   - **Exact 3D Simple-Cubic Madelung Diagnosis of `96^3` (`0.296 -> 0.3386`) & `160^3` (`+0.59% / +0.75%`) HE-vs-VGF Shift (Independently Proved by `A4` & `A5`):** Pointwise `-1/r` ($r>0$) with $G(\mathbf{0}) = -I_{\rm cube}/\Delta x$ introduces the exact second-order lattice contact term $\Phi_{\rm HE} - \Phi_{\rm exact} = +(\alpha_{\rm sc} - I_{\rm cube})\Delta x^2 \rho = +0.457220\,\Delta x^2\,\rho$ ($\alpha_{\rm sc} = 2.8372974795$; independently verified `O(dx^2)` convergence `64^3 -> 96^3 -> 128^3 -> 160^3` by `A5`), shifting discrete $M_c$ upward by $+0.248\%$ at `96^3` (expanding the `1%` margin $1-M/M_c$ by $+24.5\%$ -> `0.33859` vs `0.296` VGF) and shrinking by $(160/96)^2 = 2.78\times$ at `160^3` (`+0.59%` static / `+0.75%` `4.5 w_ref`) while canceling cleanly out of the matched `96^3` HE AC/static ratio (`1.1094x`)! *(And setting $G(\mathbf{0}) = -\alpha_{\rm sc}/\Delta x$ eliminates the $O(\Delta x^2)$ contact term completely while keeping identical `2.86e-13` opposite-corner accuracy.)*
