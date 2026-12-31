# Track A — Seat A4 Round 4 Phase 2A Adversarial Pre-Codex Audit of Seat A3's General Non-Monotonicity Theorem

- **Role**: Seat A4 — Red Team Adversary (Pre-Codex Acceptance Gatekeeper)
- **Date**: 2026-12-30
- **Audited Deliverables**:
  - [`round4_general_nonmonotonic_theorem.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round4_general_nonmonotonic_theorem.md)
  - [`round4_theorem_verify.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round4_theorem_verify.py)
- **Independent Adversarial Attack Code & Metrics (CPU-only, $\le 2$ threads, RAM $< 2\,\text{GB}$)**:
  - [`phase2a_a3_attack.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/phase2a_a3_attack.py)
  - [`phase2a_a3_attack_metrics.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/phase2a_a3_attack_metrics.json)
- **Prior Seat-4 Files Preserved Untouched**: `blind_redteam.md`, `wave2_confrontation.md`, `round3_redteam_audit.md`, `round4_prep.md`.

---

## Executive Pre-Codex Verdict Scorecard (Claim-by-Claim)

Seat A3's Round-4 elevation is **genuinely strong mathematics** — the differentiation-free identity $\mathcal{N}(u) = A(u) - (1+g)^2 = u(1+g)g'$, Area Closure $\mathcal{I}_{\rm 1-img}(u_1,u_2) = 0$, algebraic inverse tomography Eq. (9), and layer-cake Theorem 3 are publication-grade. **However, we caught ONE direct sign-inversion error (FAIL), ONE unproven / broken "if and only if" converse (FAIL as stated), and FOUR missing scope/observational hypotheses (CONDITIONAL PASS) that Codex Round 2 would immediately exploit if left unpatched!**

| Claim / Component in A3 Round 4 | Pre-Codex Verdict | Verified Bug / Counterexample Caught by Seat A4 | Exact Surgical Fix Required Before Codex |
| :--- | :---: | :--- | :--- |
| **Theorem 1 — Forward Identities ($\mathcal{N}(u) = u(1+g)g' = \frac{2(\kappa-\bar{\kappa})}{(1-\bar{\kappa})^2\lambda_r}$, $\mathcal{I}_{\rm 1-img}=0$, Eq. 9 Tomography)** | **PASS** *(on certified domain)* | Forward algebra 100% exact. External shear $\gamma_{\rm ext}=-0.15$ fakes $\mathcal{N}=+2.16>0$ along minor axis ($\mathcal{C}\equiv 0$), **but** Area Closure catches it ($\max|\mathcal{I}_{\rm 1-img}|=6.92$)! | Keep intact; explicitly emphasize that **Eq. (9) produces fake $\kappa_{\rm rec}>\bar{\kappa}_{\rm rec}$ on a pure BH** at $u=0.30$ ($\kappa_{\rm rec}=+0.447 > \bar{\kappa}_{\rm rec}=+0.324$) if applied without Gate G2 certification. |
| **Theorem 1 Part 1 — Unqualified "If and Only If" Converse (Lines 57–58 & 66)** | **FAIL (Must Patch!)** | **THREE counterexamples break $\Leftarrow$ as written**: (1) **Non-axisymmetric lens on radial ray $u_0=0$** ($\psi_{\theta\theta}(r,0)\equiv 0$) satisfies $\mathcal{C}\equiv 0, 1+g>0, \mathcal{I}_{\rm 1-img}\equiv 0$ ($5.6\times 10^{-6}$) AND fakes $\mathcal{N}=+0.61>0$! (2) **Opaque sphere ($R_{\rm occ}>1$)** satisfies all 3 conditions on $(u_{\rm occ},\infty)$. (3) **Pure Schwarzschild BH** gives **exact zero $\mathcal{I}_{\rm 1-img}^{\rm BH}(0.25, 1.3168) = -1.11\times 10^{-15}$** due to sign reversal across $u_*=0.6315$! Proof on line 66 only checked one example (BH from $u_1=0$), NOT general $N_{\rm img}\ge 2$! | (a) Explicitly add **$u_0 > 0$ (non-radial trajectory sweeping open azimuth $\theta$)** and **transparent lens** to Theorem 1 hypotheses; (b) downgrade the universal multi-image converse to **"Necessary (Only If) + proved violation for all $N=2$ point masses & finite-source/blended mimics"** (or supply a general proof for $N\ge 2$); (c) tighten Gate G2 to require **$\sup_{[u_1,u_2]\subset(u_a,u_b)} |\mathcal{I}_{\rm 1-img}(u_1,u_2)| = 0$**, NEVER a single $[u_0, u_{\max}]$ integral! |
| **Theorem 2 — Same-Side Radial Fold-Caustic Criterion (Lines 86–91)** | **FAIL (Sign Error on Line 91!)** | Exact identity $\lambda_t(x_r) = 2[\kappa(x_r)-\bar{\kappa}(x_r)]$ is **PASS**, **BUT line 91's jump inequality "`with g(u_r^-) > g(u_r^+)`" is LITERALLY BACKWARDS** at the outer radial caustic $u_r$! Verified on A3's own benchmark ($x_s=1.50, \delta=0.02$): **$g(u_r^-) = +0.4997 < +0.6728 = g(u_r^+)$** (inward drop!). Outward jump ($+0.3778 \to +0.7715$) occurs at the *inner* fold $u_{\rm in}$ ($u''>0$)! Also needs $\lambda_t(x_r)\neq 0$ (excludes degenerate $\kappa=\bar{\kappa}=1$). | Fix line 91 to state: at any non-degenerate smooth radial critical curve ($\lambda_t\neq 0$), the caustic-dominated deflection $\Delta\theta_{\rm caust} = x_r - u_r$ is **strictly positive (same-side, $g_{\rm caust} > 0$) iff $\kappa(x_r) > \bar{\kappa}(x_r)$** (jumping **inward** $g(u_r^-) < g(u_r^+)$ at an outer fold $u''<0$ and **outward** $g(u_{\rm in}^+) > g(u_{\rm in}^-)$ at an inner fold $u''>0$). |
| **Theorem 3 — Universal Limb-Darkened FSPL Negative-Polarity Formula (Lines 109–116)** | **CONDITIONAL PASS** | Proof via layer-cake integration is **100% exact** even for non-monotonic emission-ring sources ($g=-0.1554<0$). **Two strict boundary counterexamples verified**: (1) **Non-axisymmetric cool starspot** (80% dark, $r=0.25\rho_*$) flips apparent $g_{\rm FS}(0.01) = \mathbf{+0.4326 > 0}$; (2) **Opaque dark lens $R_{\rm occ}=1.05\,R_E$** flips $g_{\rm FS}(0.01) = \mathbf{+0.1834 > 0}$! | Keep Theorem 3 intact and explicitly add one sentence flagging exact **circular source symmetry $I(\vec{s}) = I(|\vec{s}|)$** (broken by starspots) and **point-mass transparency ($R_{\rm occ} < 1$)** as sharp necessary boundaries. |
| **Theorem 4 & Confusion Boundary / Area Closure Bounds (Lines 122–177)** | **CONDITIONAL PASS** | **THREE gaps found**: (1) **Unlensed background blend $f_S < 1$** (omitted by A3!) breaks $\mathcal{I}_{\rm 1-img}$ even on a **TRUE hollow shell** ($\max|\mathcal{I}| = 0.374$ at $f_S=0.85$; $0.783$ at $f_S=0.70$)! (2) **Sneakier Monotonic Mimic**: Monotonic Plummer ($x_c=1.40$) + $\rho_*=0.50$ + tiny $f_L=0.04$ gives **29.8% dip**, $g_0=+0.268$, and **$\max|\mathcal{I}_{\rm 1-img}| = 0.1002$** (**5.0$\times$ smaller** than A3's `0.499` twin-color BH floor!). (3) **Realistic Gaia DR4 SNR + 5-param astrometric marginalization**: A3's `+561.6` boson-star synergy survives 5p-marg at mythical $G=14, \theta_E=5.53\text{ mas}$ (`+547.3`), **but drops $46\times$ to `+11.8`** at bright DR4 ($G=15.6, \theta_E=2.0\text{ mas}$) and **vanishes (`+0.5`)** at `ULENS-0323`-like ($G=17.2, \theta_E=1.6\text{ mas}$)! | (a) Restrict `0.499` explicitly to **point-mass BH** mimics (quoting `0.056–0.100` for extended monotonic solid cores + FSPL); (b) explicitly add **background blending $f_S < 1$** caveat (requiring $F_B$ removal before Gate G2); (c) add **5-parameter astrometric marginalization** to Tests 5–6 and explicitly label the $\theta_E = 5.53\text{ mas}, \sigma_{\rm AL}=0.10\text{ mas}$ mock as **Roman / Gaia DR5 high-SNR benchmark** (0/1,360 real Gaia DR4 events reach it!). |
| **Logical Hierarchy (S) $\Rightarrow$ (M2) $\Rightarrow$ (M3) & Stress-Tests T1–T5** | **PASS (with T1/T2/T5 caveats explicit)** | A3 properly handles T1 (multi-image veto), T2 (Eq. 6 explicitly distinguishes local $\kappa > \bar{\kappa}$ from $\rho(0)=0$), T3 (Theorem 3), T4 (Area Closure), and T5 (exact $\pi_{E,\rm crit}$ Eq. 15). Note $\mathcal{W}_\infty = (A-1)/g^2$ has degenerate value $1.000$ at $f_L = 0.500$ (or background $f_S = 0.500$) and $A-1 < 1\%$ for $u > 3$ (unmeasurable in noise!). | Remove/downgrade $\mathcal{W}_\infty$ as a primary operational gate (since $f_L=0.5$ gives $\mathcal{W}_\infty = 1.000$ identically and $u>3$ photometry is noise-dominated), keeping **joint Area Closure + BP/RP + SB2/isochrone** as the true operational gates. |

---

## Detailed Forensic Evidence (Verified in `phase2a_a3_attack.py`)

### 1. Attack 1 — Breaking the Unqualified "If and Only If" Converse of Theorem 1 Part 1

1. **Exact Zero Sign-Cancellation of $\mathcal{I}_{\rm 1-img}$ on a Pure Schwarzschild Black Hole (`Attack 1A`)**:
   - For a point-mass BH ($N_{\rm img} = 2$), the cumulative Area-Closure integral $\mathcal{I}_{\rm 1-img}^{\rm BH}(0, u) = u^2\!\left(\frac{u^2+3}{u^2+2}\right)^2 - u\sqrt{u^2+4}$ reaches a global minimum of **$-0.52387$ at $u_* = 0.63150$**, where its derivative $\mathcal{R}_{\rm 1-img}^{\rm BH}(u_*) = 0$ changes sign! For all $u > u_*$, $\mathcal{I}_{\rm 1-img}^{\rm BH}(0, u)$ **increases monotonically back toward $0$** ($\mathcal{R}_{\rm 1-img}^{\rm BH}(u) > 0$!).
   - Consequently, for every $u_1 \in (0, 0.6315)$, there exists a $u_2 > 0.6315$ where the interval integral cancels to **exact zero** — e.g.:
     $$\mathcal{I}_{\rm 1-img}^{\rm BH}(0.25,\; 1.31679) = \mathbf{-1.11 \times 10^{-15}}.$$
   - **Required Fix**: (i) Gate G2 (`round4_general_nonmonotonic_theorem.md` line 201) MUST evaluate $\sup_{[u_1,u_2]\subset(u_a,u_b)} |\mathcal{I}_{\rm 1-img}(u_1, u_2)|$ across **all sub-intervals** (never just the endpoints $[u_0, u_{\max}]$); (ii) because $\mathcal{R}_{\rm 1-img}(u)$ takes *both* negative ($u<u_*$) and positive ($u>u_*$) signs for multi-image lenses, A3's line-66 converse proof (which only tested the BH from $u_1=0$) is **incomplete** as a universal proof over arbitrary $N_{\rm img}\ge 2$ lenses. State Part 1 honestly as a **necessary condition** plus proved contradiction for $N=2$ point masses and all finite-source / blended mimics.

2. **Non-Axisymmetric Lens Passing ALL Three Conditions of Eq. (7) Along Radial Trajectory $u_0 = 0$ (`Attack 1B`)**:
   - Consider the strictly non-axisymmetric potential $\psi(r,\theta) = \frac{1}{2}\ln(1 + r^2/2) + \epsilon\,r^4 e^{-r^2/2}\big[\cos(2\theta) - \frac{1}{4}\cos(4\theta)\big]$ ($\epsilon = 0.15$) probed along the symmetry ray $\theta = 0$ ($u_0 = 0$).
   - Because $\psi_\theta(r, 0) \equiv 0$ AND $\psi_{\theta\theta}(r, 0) = \epsilon f(r)[-4 + \frac{1}{4}(16)] \equiv 0$ identically for all $r > 0$, we obtain $\lambda_2(r, 0) \equiv u(r)/r$, single-image invertibility ($\min\lambda_1 = 0.405 > 0$), **$\mathcal{C}(t) \equiv 0$**, **$1+g > 0$**, and **$\max|\mathcal{I}_{\rm 1-img}| = 5.65 \times 10^{-6}$ (exact zero up to grid trapz!)** — YET it fakes **$\max\mathcal{N}(u) = +0.6099 > 0$** even though its isotropic monopole is a strictly monotonic Plummer core!
   - **Required Fix**: Theorem 1 Part 1 MUST explicitly assume a **non-radial trajectory ($u_0 > 0$, sweeping an open interval of azimuth $\theta$)** plus **optical transparency** (since an opaque sphere of radius $R_{\rm occ} > 1$ also satisfies Eq. 7 identically on $(u_{\rm occ}, \infty)$).

3. **External Shear $\gamma_{\rm ext}$ vs. Area Closure (`Attack 1C` — Positive Validation of G2!)**:
   - Along the minor axis of a monotonic Plummer core ($x_c = 1.40$) perturbed by external shear $\gamma_{\rm ext} = -0.15$, $\mathcal{C}(t) \equiv 0$ and $\max\mathcal{N}(u) = \mathbf{+2.1568 > 0}$ (severe false positive if Gate G2 is skipped!). However, because $\gamma_{\rm ext}$ enters $\lambda_2 = 1-\bar{\kappa}+\gamma_{\rm ext}$ with the opposite sign to $u/x = 1-\bar{\kappa}-\gamma_{\rm ext}$, Area Closure yields **$\max|\mathcal{I}_{\rm 1-img}| = 6.9194$** — cleanly catching external shear!

4. **Unlensed Background Blend ($f_S < 1$ at the Source) Breaks Area Closure on a *TRUE* Hollow Shell (`Attack 1D`)**:
   - Unlike luminous-lens blending ($f_L$ at $x=0$), an unlensed background/companion star at the source ($\vec{u}$) gives $A_{\rm bg} = f_S A + 1 - f_S$, $\theta_{\rm E,app} = f_S\theta_{\rm E}$, and $g_{\rm bg} = (A/A_{\rm bg}) g$.
   - On a **100% genuine thick hollow shell** ($x_s = 1.50, \delta = 0.35$), a modest Galactic-bulge background blend leaves the Heart-Loop intact ($48.8\%\text{–}51.0\%$ dip) while driving **$\max|\mathcal{I}_{\rm 1-img}(0,3)| = 0.3742$ ($f_S = 0.85$) and $0.7828$ ($f_S = 0.70$)** — causing Gate G2 to **false-negative reject a real hollow shell** unless unlensed blend flux $F_B$ is independently constrained!

---

### 2. Attack 2 — Algebraic Inverse Tomography Eq. (9) Outside Single-Image Certification
Applying Eq. (9) blindly to a **pure Schwarzschild BH** ($N_{\rm img}=2$, true $\kappa \equiv 0$ for all $x>0$) yields:
- At $u = 0.300$: $x_{\rm rec} = 0.444$, **$\kappa_{\rm rec} = +0.4472 > \bar{\kappa}_{\rm rec} = +0.3236$** (**reconstructs a FAKE non-monotonic hollow shell from a pure black hole!!**).
- At $u = 1.000$: $x_{\rm rec} = 1.333$, $\kappa_{\rm rec} = +0.1281$ (true $\kappa = 0$).
- **Required Fix**: Explicitly warn in Section 2 that Eq. (9) is **strictly invalid** whenever Gate G2 fails ($\mathcal{I}_{\rm 1-img} \neq 0$) or finite-source blurring is non-negligible.

---

### 3. Attack 3 — Direct Proof of the Sign Error in Theorem 2 Part 2 (Line 91)
Evaluating A3's own thin-shell benchmark ($x_s = 1.50, \delta = 0.02$) reveals **two** smooth same-side radial critical curves ($\lambda_r(x_r) = 0, \lambda_t(x_r) > 0$):
1. **Outer radial fold caustic** ($u''(x_r) < 0$: $x_r = 1.41356, u_r = 0.94259$):
   - Just outside ($u_r^+$): single outer image $x_+ = 1.5764 \implies \mathbf{g(u_r^+) = +0.67283}$.
   - Just inside ($u_r^-$): newly born diverging caustic pair at $x_r = 1.4136 \implies \mathbf{g(u_r^-) = +0.49966}$.
   - **Exact inequality**: **$g(u_r^-) < g(u_r^+)$** (**inward drop** — directly contradicting A3 line 91 "`with g(u_r^-) > g(u_r^+)`"!).
2. **Inner radial fold caustic** ($u''(x_{\rm in}) > 0$: $x_{\rm in} = 1.51190, u_{\rm in} = 0.85345$):
   - Just inside ($u_{\rm in}^-$): single interior image $x_0 \implies g(u_{\rm in}^-) = +0.37781$.
   - Just outside ($u_{\rm in}^+$): caustic pair at $x_{\rm in} \implies g(u_{\rm in}^+) = +0.77151 > g(u_{\rm in}^-)$ (outward jump!).
- **Required Fix**: Correct line 91 to state that **the caustic-dominated deflection $\Delta\theta_{\rm caust} = +x_r - u_r > 0$ is strictly positive (same-side) iff $\kappa(x_r) > \bar{\kappa}(x_r)$** (dropping inward at an outer fold $u''<0$ and jumping outward at an inner fold $u''>0$), and add the non-degeneracy hypothesis $\lambda_t(x_r) \neq 0$.

---

### 4. Attack 4 — Theorem 3 Sharp Boundary Verification (`4A`, `4B`, `4C`)
- **Robustness Confirmed (`4A`)**: Even for a non-monotonic emission-ring source $I(r) = \exp[-((r-0.85)/0.08)^2] \ge 0$, Eq. (11) holds strictly ($g_{\rm FS}(0) = -0.15542 < 0$).
- **Boundary Counterexample 1 — Asymmetric Starspot (`4B`)**: Placing an 80%-dark cool starspot of radius $0.25\,\rho_*$ centered at $(-0.6\,\rho_*, 0)$ on a $\rho_* = 0.5$ disk flips apparent central susceptibility (relative to unlensed photocenter) to **$g_{\rm FS,spotted}(0.01) = +0.4326 > 0$**!
- **Boundary Counterexample 2 — Opaque Finite-Radius Dark Lens (`4C`)**: Blocking all rays with $|x_\pm| < R_{\rm occ}$ on a $\rho_* = 0.5$ source at $u_0 = 0.01$ stays negative at $R_{\rm occ} = 0.95\,R_{\rm E}$ ($g = -0.1946$) **but flips strictly POSITIVE at $R_{\rm occ} = 1.05\,R_{\rm E}$** ($A_{\rm tot} = 2.148$, **$g_{\rm FS,opaque}(0.01) = +0.1834 > 0$**!).
- **Required Fix**: Explicitly note circular source symmetry $I(\vec{s}) = I(|\vec{s}|)$ and point-mass transparency ($R_{\rm occ} < 1$) as sharp necessary hypotheses of Theorem 3.

---

### 5. Attack 5 & Attack 6 — Sneakier Monotonic Mimic & Realistic Gaia DR4 SNR Audit

1. **Sneakier Monotonic Mimic (`Attack 5`)**: Combining a **monotonic solid Plummer core ($x_c = 1.40$)** + finite source ($\rho_* = 0.50$) + just **$4\%$ luminous lens light ($f_L = 0.04$)** yields **$g_0 = +0.268 > 0$**, a **29.8% positive Heart-Loop dip**, and **$\max|\mathcal{I}_{\rm 1-img}| = 0.1002$** — **$5.0\times$ smaller** than A3's headline `0.499` floor (and dark Plummer + $\rho_* = 0.30$ already sits at `0.056`!). *(Note: $(1+g_0)^2/A_0 = 0.631$ still distinguishes it at $<5\%$ precision, so A3 simply needs to restrict the `0.499` floor strictly to point-mass BH mimics, NOT all monotonic lenses!)*
2. **Wing Ratio $\mathcal{W}_\infty = (A-1)/g^2$ Limitation**: At $f_L = 0.500$ (or background $f_S = 0.500$), a blended 2-image BH gives $\mathcal{W}_\infty = 2(1-f_L) = \mathbf{1.000}$, identically matching a single-image dark lens; moreover at $u > 3$, $A-1 < 1.2\%$ is buried in Gaia photometric noise. Downgrade Gate G3's reliance on $\mathcal{W}_\infty$.
3. **5-Parameter Astrometric Baseline Marginalization & Realistic Gaia DR4 SNR (`Attack 6`, Smooth $C^\infty$ Boson Star $n=1, r_0=1.30$)**:

| Benchmark Regime (70 epochs, 66 mo, strictly nested multi-start fits) | Phot-Only $\Delta\chi^2$ | Astro-Only $\Delta\chi^2$ | **Joint $\Delta\chi^2$** | **Pure Synergy** | Verdict |
| :--- | :---: | :---: | :---: | :---: | :--- |
| A3 Mythical ($G=14, \theta_E=5.53\text{ mas}, t_E=400\text{ d}$, NO 5p-marg) | 110.1 | 5.5 | **865.4** | **+749.8** | High-SNR synergy is **GENUINELY REAL** |
| A3 Mythical **+ 5-Param Astrom Marginalization** | 138.5 | 1.0 | **686.7** | **+547.3** | Survives 5p-marg cleanly ($-27\%$) — **Roman / Gaia DR5 regime!** |
| **Real Bright Gaia DR4** ($G=15.6, \theta_E=2.0\text{ mas}, t_E=110\text{ d}, \sigma_{\rm AL}=0.25$, 5p-marg) | 47.5 | 0.0 | **59.4** | **+11.8** | $46\times$ smaller ($3.4\sigma$ synergy) |
| **Real `ULENS-0323`-like** ($G=17.2, \theta_E=1.6\text{ mas}, t_E=119\text{ d}, \sigma_{\rm AL}=0.55$, 5p-marg) | 14.6 | 0.0 | **15.1** | **+0.5** | **Synergy vanishes completely** in typical DR4! |

---

## Summary Action Checklist for Seat A3 Before Codex Round 2

Fixing these **5 concrete items** turns A3's manuscript from *"two direct mathematical flaws Codex will catch"* into an **airtight, referee-proof PRL/PRD-grade theorem section**:
1. **Fix Theorem 2 line 91 sign error**: replace `g(u_r^-) > g(u_r^+)` with exact inward drop at outer folds ($u''<0$) vs. outward jump at inner folds ($u''>0$), keeping $\Delta\theta_{\rm caust} = x_r - u_r > 0$, plus add $\lambda_t(x_r)\neq 0$.
2. **Repair Theorem 1 Part 1 converse & Gate G2**: add non-radial trajectory ($u_0 > 0$) and transparency hypotheses; state Area Closure as **necessary** (+ proved violation for BH/FSPL/blends) unless a full $N\ge 2$ converse proof is added; require $\sup_{[u_1,u_2]}|\mathcal{I}_{\rm 1-img}| = 0$ across *all* sub-intervals (preventing the exact BH cancellation at $[0.25, 1.3168]$).
3. **Add unlensed background-blend ($f_S < 1$) & non-BH monotonic-core (`0.056–0.100`) caveats** and downgrade noisy/degenerate $\mathcal{W}_\infty$.
4. **Add circular-source ($I(\vec{s})=I(|\vec{s}|)$, spot-free) & point-mass ($R_{\rm occ}<1$) sharp-boundary remarks** to Theorem 3.
5. **Add 5-parameter astrometric marginalization** to Tests 5–6 and explicitly label the $\theta_E = 5.53\text{ mas}, \sigma_{\rm AL}=0.10\text{ mas}$ mock as a **Roman / Gaia DR5 high-SNR benchmark** (reporting the honest `G=15.6` / `G=17.2` DR4 scaling alongside it!).
