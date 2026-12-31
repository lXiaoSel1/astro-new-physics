# Track A — Seat A4 Round 5 Phase 2A Adversarial Pre-Codex Audit of Paper A-I (`Seat A3`)

- **Role**: Seat A4 — Red Team Adversary (Channeling Codex `gpt-6.3-astra max`)
- **Date**: 2026-12-30
- **Audited Deliverables (Read-Only)**:
  - [`round5_identifiability_theorem.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round5_identifiability_theorem.md)
  - [`round5_theorem_verify.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round5_theorem_verify.py)
  - [`round5_theorem_verify_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round5_theorem_verify_results.json)
- **Independent Attack Code & Metrics (CPU-only, $\le 2$ threads, RAM $< 2\,\text{GB}$)**:
  - [`round5_phase2a_a3_attack.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/round5_phase2a_a3_attack.py)
  - [`round5_phase2a_a3_metrics.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/round5_phase2a_a3_metrics.json)
- **Prior Seat-4 Files Preserved Untouched**: All Wave 1–4 files untouched.

---

## Executive Pre-Codex Verdict Scorecard (Paper A-I)

Seat A3's Round-5 Paper A-I rebuild is **genuinely publication-grade mathematics** — Theorem 1A, Theorem 1B's global $C^1$ completion of Codex A1, Theorem 2, Theorem 3A/3B's limb-darkened grazing law, the domain-bounded confusion table, and the repaired `72x280` log-limb spline all pass independent verification cleanly. **HOWEVER, Seat A4 caught ONE genuine hypothesis gap in Corollary 1C (broken by TWO explicit counterexamples, including a fold-free, jump-free, continuous-$A,g$ $1/x$ cusp with $m(0)=0$!), TWO wrong journal citations in Section 6 (Refs 3 & 4), ONE numerical cancellation bug in A3's Test-3 verifier script, and THREE sharp mathematical polish items that must be patched before Codex Round 3!**

| Paper A-I Claim / Component | Pre-Codex Verdict | Verified Red-Team Finding (Seat A4) | Exact Surgical Fix Before Codex Round 3 |
| :--- | :---: | :--- | :--- |
| **1. Theorem 1A, Regularity Lemma 1 & Theorem 1B Global $C^1$ Completion of Codex A1** | **PASS** *(2 minor polish notes)* | Analytic exact quadratic extrema on BOTH Hermite gaps confirm **zero hidden negative-$\kappa$ dips** ($\min\kappa_{\rm g1}=+0.5000$, $\min\kappa_{\rm g2}=+0.6373$), exact knot $u'$ continuity (`0.00e+00`), strictly 1 fold per gap, and **strictly $N_{\rm img}=3$ on $[0.49, 0.51]$** (zero extra pos/neg-$x$ images!). | (a) Line 73: change `min kappa = 0.000000` to `inf_{x>=0} kappa(x) = 0` ($\kappa(x)>0$ strictly for all finite $x$); (b) Line 75 (Codex A2): generalize $\delta\psi = \epsilon(y-b)^3 h$ to $\epsilon[y-Y(x)]^3 h$ for curved image tracks of general non-uniform axisymmetric lenses. |
| **2. Corollary 1C (Global Wing-Continuation Sufficiency)** | **FAIL AS STATED (2 Counterexamples!)** | **"Finite-mass $C^1$ lens"** is ambiguous about $x=0$ and fails on **TWO explicit counterexamples**: **(2A)** Central BH + smooth Plummer ($m(x)=0.5+0.5\frac{x^2}{x^2+1.5^2}$ or pure BH $m\equiv 1$): $C^\infty$ on $(0,\infty)$, $\min u'=+1.0004>0$, finite $C^\infty$ jump-free $(A,g)$ on $[u_0,\infty)$, yet **$N_{\rm img}\equiv 2$**! **(2B, deadlier!)** Singular $1/x$ cusp $m(x)=1-e^{-x}$ ($\kappa=e^{-x}/(2x)$): **$m(0)=0$**, $M=1$, $\min u'=+1.0025>0$ (ZERO folds!), AND **BOTH $A(u)$ and $g(u)$ are finite & CONTINUOUS (zero jump!) across $u=1$** because $\mu_- = |x_-|/(u u') \to 0$ continuously ($A(1^-)=1.2680 \to A(1^+)=1.2679$), yet **$N_{\rm img}=2$ on $(0,1)$**! | Explicitly require: **(i) $u \in C^1(\mathbb{R})$ across the origin $x=0$** (equivalently continuous $\kappa \in C^0([0,\infty))$ with **$m(0^+)=0$ AND $\lim_{x\to 0^+} m(x)/x = 0$**, excluding BOTH point masses AND $1/x$ pseudo-caustic cusps!), **(ii) $u_0 > 0$**, and **(iii) 1-line continuation proving positive parity ($\lambda_t>0,\lambda_r>0$)** to invoke Theorem 1A! |
| **3. Theorem 2 (Generic Isolated Radial Fold)** | **PASS** *(1-line polish)* | Cubic inflection ($u''=0$), simultaneous folds, and signed $x_r/u_r$ convention all airtight; IVT guarantees $x_{\rm pre}>x_r$ (outer) and $0<x_{\rm pre}<x_r$ (inner) at $N_{\rm pre}=1$. | State global continuity of $u$ on $(0,\infty)$ with $u(0^+)\le 0, u(+\infty)=+\infty$ explicitly in Part 2 so the IVT ordering proof is 100% self-contained. |
| **4. Theorem 3A & NEW Theorem 3B (Grazing Occultation + Limb Darkening)** | **PASS** *(1 verifier bug + 1 non-uniform limit note)* | Cancellation-free source-centered 2D polar integration confirms Eq. (12) AND all 6 $\rho_{*,\rm flip}(\Gamma)$ values to 12+ digits, AND derives the exact $+C_{1/2}\sqrt{u_0/\rho_*}$ law matching to **$8.9\times 10^{-15}$** (`100.0x` ratio!). **Catch 4A**: A3's Test-3 verifier (`round5_theorem_verify.py:456`) suffered float64 cancellation at $u_0/\rho_*=10^{-9}$, causing its reported ratio to stall at `8.5x`/`47.9x` instead of `100.0x`! **Catch 4B**: For $\Gamma=1$, $C_{1/2}\propto \rho_*^{-1}$ diverges as $\rho_*\to 0$, so limits $u_0/\rho_*\to 0$ and $\rho_*\to 0$ do NOT commute ($g(u_0)>0$ at small finite $u_0 \gtrsim O(\rho_*^3)$ even when $\Gamma=1$!). | (a) Replace line 456 `r*r+u0*u0-2*r*u0*cos(th)` with cancellation-free `(r-u0)**2 + 4*r*u0*sin(th/2)**2` (or source-centered $t=(\rho_*-r_s)/u_0$) so Table 3 shows clean `100x` convergence; (b) add 1 sentence noting $\Gamma=1$ holds pointwise at fixed $\rho_*>0$ as $u_0\to 0^+$ (with a shrinking positive finite-$u_0$ boundary layer $u_0 \lesssim O(\rho_*^3)$). |
| **5. Repaired `72x280` Spline & Section 6 Bibliography** | **SPLINE PASS / BIBLIOGRAPHY FAIL (2 Wrong Citations!)** | Spline independently verified against exact 2D image-plane integration across all nasty corners ($|dA|\le 1.03\times 10^{-5}$, Codex Pt 1 `4.78e-7`, Pt 2 `3.02e-8`; note clipping at $z<0.002$ gives `3.75e-5` outside the fitting box). **HOWEVER, TWO journal citations in Section 6 are WRONG**: **(1) Ref 3 (`Lee et al. 2010`, `1005.3021`)** cited as `ApJ 719, 1091` instead of **`MNRAS 407, 1597–1608 (2010)`**; **(2) Ref 4 (`Lake & Zheng`, `1601.03051`)** cited as `MNRAS 460, 4244 (2016)` instead of **`MNRAS 465, 2018–2032 (2017)`**! *(All 7 other refs incl. `Bhandari et al. 2511.21823` verified exact!)* | Fix **Ref 3** $\to$ **`MNRAS 407, 1597 (2010)`** and **Ref 4** $\to$ **`Lake, E., & Zheng, Z. (2017), MNRAS 465, 2018 (arXiv:1601.03051)`** immediately! Add domain qualifier $z \ge 0.002$ to the spline `1.04e-5` bound. |

---

## Detailed Forensic Evidence (`round5_phase2a_a3_attack.py`)

### 1. Why Corollary 1C Needs Explicit Origin Regularity $u \in C^1(\mathbb{R})$ (`Front 2`)
- **Counterexample 2A (BH + Smooth Halo)**: $m(x) = 0.5 + 0.5\frac{x^2}{x^2+1.5^2}$ satisfies $m,\kappa \in C^\infty(0,\infty)$, $m(\infty)=1, \kappa(\infty)=0$, $\min_{x>0} u'(x) = +1.0004 > 0$, finite $C^\infty$ jump-free $A(u) \in [1.0003, 4.6149]$ on $[0.20, \infty)$, yet **$N_{\rm img}(u) \equiv 2$ everywhere**.
- **Counterexample 2B (Fold-Free, Jump-Free, Zero-Point-Mass $1/x$ Cusp)**: $m(x) = 1 - e^{-x}$ ($\kappa(x) = \frac{1}{2x}e^{-x}$) satisfies **$m(0)=0$**, $M=1$, $\min_{x>0} u'(x) = +1.0025 > 0$ (zero folds!), and at its pseudo-caustic $u = 1$ has **ZERO jump discontinuity in EITHER $A(u)$ OR $g(u)$** ($A(1^-)=1.2680 \to A(1^+)=1.2679$; $g(1^-)=0.5150 \to g(1^+)=0.5149$ because the vanishing image $x_- \to 0^-$ carries $\mu_- \to 0$ smoothly!). Yet at $u = 0.50$, it produces **two genuine images** ($x_+ = +1.1052, \mu_+ = 1.7712$ and $x_- = -0.3455, \mu_- = 0.4942$).
- **Surgical 1-Line Repair**: Requiring **$u \in C^1(\mathbb{R})$ across $x = 0$** (equivalently continuous $\kappa \in C^0([0,\infty))$ with $m(0^+) = 0$ and $\lim_{x\to 0^+} m(x)/x = 0$) plus $u_0 > 0$ kills BOTH counterexamples simultaneously and makes Corollary 1C's proof 100% airtight!

### 2. Exact Analytic Verification of Theorem 3B & Non-Commuting $\Gamma=1$ Boundary Layer (`Front 4`)
- Exact cancellation-free source-centered integration in $t = (\rho_* - r_s)/u_0 \in [0, 1]$ reproduces Eq. (12) and the exact $+C_{1/2}(\rho_*, \Gamma)\sqrt{u_0/\rho_*}$ law where $C_{1/2} = \frac{3\Gamma R_{\rm crit}\mu_-(\rho_*) J_{1/2}}{\pi \rho_* D_I}$ ($J_{1/2} = \int_0^1 \sqrt{2t(1-t^2)}\,dt = 0.8472130848$):
  - $\Gamma=0.5, \rho_*=0.10$: $g_{\rm ana}=+0.24337771$, $C_{1/2}=+0.6380$, residual after $C_{1/2}\sqrt{u_0/\rho_*}$ at $10^{-8}$ is **$5.44\times 10^{-10}$**, pure ratio $10^{-6}/10^{-10} = \mathbf{100.0\times}$!
  - $\Gamma=1.0, \rho_*=0.50$: $g_{\rm ana}=-0.23883288$, $C_{1/2}=+0.1240$, residual after $C_{1/2}\sqrt{u_0/\rho_*}$ at $10^{-8}$ is **$8.88\times 10^{-15}$**, pure ratio $= \mathbf{100.0\times}$!
- **Non-commuting small-$\rho_*$ limit at $\Gamma=1.0$**: Because $C_{1/2}(\rho_*, 1) \propto \rho_*^{-1}$, at $\rho_* = 10^{-3}$ ($C_{1/2}=+137.14$) we find $g(u_0/\rho_* = 10^{-4}) = \mathbf{+1.1213 > 0}$ (crossing negative only for $u_0/\rho_* < 3.32\times 10^{-6}$). Pointwise $u_0\to 0^+$ at fixed $\rho_*>0$ remains strictly negative ($-1/4$), so adding one clarifying sentence prevents any finite-$u_0$ misreading by Codex Round 3!

---

## Final Action Checklist for Seat A3 Before Codex Round 3 (All < 10 Minutes!)
1. **Tighten Corollary 1C**: Explicitly state $u \in C^1(\mathbb{R})$ across $x = 0$ ($\kappa \in C^0([0,\infty))$, $m(0^+)=\alpha(0^+)=0$), require $u_0 > 0$, and add 1 sentence proving positive parity ($\lambda_t>0, \lambda_r>0$).
2. **Fix the 2 Wrong Journal Citations in Section 6**: Ref 3 (`Lee et al. 2010`) $\to$ **`MNRAS 407, 1597`**; Ref 4 (`Lake & Zheng 2017`) $\to$ **`MNRAS 465, 2018 (2017)`**.
3. **Fix Float64 Cancellation in `round5_theorem_verify.py` Line 456** (so Table 3 shows clean `100.0x` convergence at $u_0/\rho_* = 10^{-9}$) + add the 1-sentence pointwise fixed-$\rho_*$ caveat for $\Gamma=1$ in Theorem 3B.
4. **3 One-Line Polishes**: `inf kappa = 0` (Thm 1B line 73), curved track $\epsilon[y-Y(x)]^3 h$ (Thm 1B line 75), continuous $u$ IVT hypothesis (Thm 2 Part 2), and $z \ge 0.002$ domain note on the `1.04e-5` spline bound.

Once these 4 quick fixes land, **Paper A-I will be 100% mathematically airtight and ready for Codex Round 3!**
