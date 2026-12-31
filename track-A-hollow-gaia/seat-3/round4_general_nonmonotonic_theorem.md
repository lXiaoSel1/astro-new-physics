# Round 4 (v2 — Pre-Codex Patched) — Exact Joint Photometric–Astrometric Diagnostic Theorem for Non-Monotonic Projected Mass Profiles in Unresolved Microlensing

- **Track / Seat**: Track A (`track-A-hollow-gaia`) — Seat A3 (Round 4 Theorem Elevation & Pre-Codex Adversarial Hardening)
- **Date (UTC)**: `2026-12-30`
- **Verification Script & Live JSON**: `round4_theorem_verify.py` $\to$ `round4_theorem_verify_results.json` (CPU-only, $\le 2$ threads; all Wave 1 files preserved untouched)
- **Cross-Audit Provenance**: Incorporates every surgical mathematical fix, boundary counterexample, and SNR calibration surfaced by Seat A4 (`phase2a_a3_redteam_report.md`) and Seat A5 (`phase2a_a3_verification_report.md`) in response to the independent referee audit (`codex_audit_gpt63_astra_max_20261230.md`, §§5–6).
- **Core Scientific Question**:
  > *Given only unresolved joint photometric $A_{\rm obs}(t)$ and astrometric $\Delta\vec{\theta}_{\rm obs}(t)$ trajectories of a microlensing event, under what exact necessary and sufficient conditions can we rigorously prove that a dark axisymmetric lens possesses a non-monotonic projected mass profile ($\exists\,x > 0 : \kappa(x) > \bar{\kappa}(x)$)? Conversely, where is the exact astrophysical confusion boundary in $(f_L, f_S, \rho_*, \Gamma, \vec{\pi}_E)$ where ordinary monotonic lenses mimic the astrometric dip, and what exact joint invariants break every degeneracy across realistic Gaia DR4, Gaia DR5, and Roman SNR regimes?*

---

## Executive Summary of v2 Patched Theorems

1. **Theorem 1 (Master Joint Diagnostic, Necessary Area-Closure Certification & Exact Inverse Tomography)**:
   - Under the explicit hypotheses of a **transparent, axisymmetric, dark, unblended ($f_S = 1, f_L = 0$), point-source** lens probed along a **non-radial trajectory ($u_0 > 0$)** on a subcritical single-image branch ($N_{\rm img}=1$, $\lambda_t = 1 - \bar{\kappa} > 0$, $\lambda_r = u'(x) > 0$), surface-brightness conservation locks photometry $A(u)$ to the normalized astrometric susceptibility $g(u) \equiv \Delta\theta(u)/(\theta_{\rm E} u)$ via two exact differentiation-free laws:
     $$\mathcal{N}(u) \equiv A(u) - \big(1 + g(u)\big)^2 = u\big(1 + g(u)\big)\,g'(u) = \frac{2\big[\kappa(x) - \bar{\kappa}(x)\big]}{\big[1 - \bar{\kappa}(x)\big]^2\,\lambda_r(x)}, \tag{1}$$
     $$\sup_{[u_1, u_2]\subset(u_a, u_b)}\!\left|\mathcal{I}_{\rm 1-img}(u_1, u_2)\right| \equiv \sup_{[u_1, u_2]}\!\left|\Big[u^2\big(1 + g(u)\big)^2\Big]_{u_1}^{u_2} - 2\int_{u_1}^{u_2} u\,A(u)\,du\right| \equiv 0. \tag{2}$$
   - **Patched Converse & Gate G2**: Eq. (2) together with $\mathcal{C}(t) \equiv \Delta\vec{\theta}\times\hat{u} \equiv 0$ ($u_0 > 0$) and $1+g>0$ is a **strict necessary condition** for every transparent axisymmetric dark unblended single-image branch, and is **provably violated** by all $N=2$ point-mass BHs ($\min \mathcal{I}_{\rm 1-img}^{\rm BH}(0, u) = -0.523873$ at $u_* = 0.63150$), supercritical cusps, external shear ($\gamma_{\rm ext}$), luminous-lens FSPL blends, and finite-source monotonic cores. Checking the **sub-interval supremum** $\sup_{[u_1,u_2]}|\mathcal{I}_{\rm 1-img}(u_1,u_2)|$ (rather than a single $[u_0, u_{\max}]$ integral) eliminates accidental sign-cancellation zeros such as $\mathcal{I}_{\rm 1-img}^{\rm BH}(0.25, 1.31679) = +2.22\times 10^{-16}$. On any certified single-image branch, $\mathcal{N}(u) > 0 \iff g'(u) > 0 \iff \kappa(x) > \bar{\kappa}(x)$ is an exact *if-and-only-if*, and Eq. (9) reconstructs $\kappa(x)$ algebraically — whereas blind application of Eq. (9) without Gate G2 produces fake non-monotonicity even on a pure BH ($\kappa_{\rm rec} = +0.4472 > \bar{\kappa}_{\rm rec} = +0.3236$ at $u = 0.30$).
2. **Theorem 2 (Patched Radial Fold-Caustic Criterion — Outer vs. Inner Fold Polarity)**:
   - At any **non-degenerate** ($\lambda_t(x_r) \neq 0$, excluding $\kappa = \bar{\kappa} = 1$) smooth radial critical curve $u'(x_r) = 0$, the exact identity $\lambda_t(x_r) \equiv u(x_r)/x_r = 2[\kappa(x_r) - \bar{\kappa}(x_r)]$ proves that the caustic-dominated deflection $\Delta\theta_{\rm caust} = x_r - u_r$ is **strictly positive (same-side, $g_{\rm caust} > 0$) if and only if $\kappa(x_r) > \bar{\kappa}(x_r)$**. The jump polarity is governed by $u''(x_r)$: an **inward drop** $g(u_r^-) < g(u_r^+)$ at outer radial folds ($u'' < 0$; verified $+0.6728 \to +0.4997$ on $x_s = 1.50, \delta = 0.02$) and an **outward jump** $g(u_{\rm in}^+) > g(u_{\rm in}^-)$ at inner radial folds ($u'' > 0$; verified $+0.3778 \to +0.7715$).
3. **Theorem 3 (Universal Profile-Independent Finite-Source Theorem + Sharp Boundary Hypotheses)**:
   - Generalizing **Mao & Witt (1998)**, we prove via layer-cake integration and the 2D Divergence Theorem that for **every circularly symmetric** non-negative source brightness profile $I(\vec{s}) = I(|\vec{s}|) \ge 0$ (arbitrary limb darkening $\Gamma \in [0,1]$) lensed by a **transparent** point-mass BH ($R_{\rm occ} \le R_{\rm occ,crit}(\rho_*) \equiv \frac{\sqrt{\rho_*^2+4}-\rho_*}{2}$), $g_{\rm FS}(0; I) < 0$ strictly, with $\lim_{\rho_*\to 0} g_{\rm FS}(0; I) = -1/4$ independent of $\Gamma$. We explicitly verify both sharp boundary counterexamples: an asymmetric 80%-dark starspot flips $g_{\rm app} = +0.107 > 0$ (Seat A4: $+0.433 > 0$), and occultation past $R_{\rm occ,crit}(0.50) = 0.7808$ flips $g = +0.0188$ ($R_{\rm occ}=0.80$) to $+0.8948$ ($R_{\rm occ}=1.05$).
4. **Confusion Manifolds, Background Blend Caveat & Honest 3-Tier SNR Ladder (60×160 Split-Limb Bicubic Table + 5-Param Astrometric Marginalization)**:
   - We restrict the `>= 0.502` Area-Closure lower bound strictly to **point-mass BH (+ FSPL + luminous-lens) mimics**, explicitly documenting (i) the **soft monotonic core boundary** (Plummer $x_c=1.40$ + $\rho_*=0.30\text{--}0.50$ + $f_L=0.00\text{--}0.04$: $\max|\mathcal{I}_{\rm 1-img}| = 0.056\text{--}0.101$), (ii) **unlensed background blending ($f_S < 1$)** breaking Area Closure even on a true hollow shell ($\max|\mathcal{I}| = 0.374$ at $f_S=0.85$), and (iii) **downgrading wing ratio $\mathcal{W}_\infty$** from Gate G3 due to its $f_L = 0.5$ / $f_S = 0.5$ degeneracy and $u > 3$ noise burial.
   - Using a smooth **split-limb `60x160` bicubic FS spline** (interior error $\le 6.2\times 10^{-5}$) and exact QR **5-parameter astrometric baseline marginalization** $(\Delta\alpha_0, \Delta\delta_0, \Delta\mu_\alpha, \Delta\mu_\delta, \Delta\varpi)$, we present a **3-tier SNR ladder** showing honestly that pure cross-channel Area-Closure synergy on a smooth $C^\infty$ hollow boson star ($n=1, r_0=1.30$) is massive in the **Roman / Gaia DR5 high-SNR regime** ($\Delta\chi^2_{\rm syn} = +381.0$, 5p-marg), moderate in the **bright Gaia DR4 regime** ($G=15.6, \theta_{\rm E}=2.0\text{ mas}$: $+23.4$), and weak/vanishing in the **faint `ULENS-0323`-like DR4 regime** ($G=17.2, \theta_{\rm E}=1.6\text{ mas}$: $+4.6$, dropping to $\sim 0.5$ under realistic scanning cadences).

---

## 1. Exact Governing Equations & Strict Non-Monotonicity Hierarchy

Let a transparent, axisymmetric, dark ($f_L = 0$) gravitational lens of total mass $M$ have projected surface mass density $\Sigma(\xi) \ge 0$, dimensionless convergence $\kappa(x) = \Sigma(x R_{\rm E})/\Sigma_{\rm cr}$ ($x = \theta/\theta_{\rm E} \ge 0$, $\int_0^\infty 2 x \kappa(x)\,dx = 1$), and mean interior convergence $\bar{\kappa}(x) = m(x)/x^2 = \frac{2}{x^2}\int_0^x x'\kappa(x')\,dx'$. The radial lens mapping $u(x)$ and Jacobian eigenvalues are:
$$u(x) = x\big(1 - \bar{\kappa}(x)\big), \qquad \lambda_t(x) = \frac{u(x)}{x} = 1 - \bar{\kappa}(x), \qquad \lambda_r(x) = u'(x) = 1 + \bar{\kappa}(x) - 2\kappa(x), \tag{3}$$
with radial identity $\bar{\kappa}'(x) = \frac{2}{x}[\kappa(x) - \bar{\kappa}(x)]$.

For an unresolved point source on a parallax-corrected trajectory $\vec{u}(t)$ with $u(t) = |\vec{u}(t)|$, the centroid shift $\Delta\vec{\theta}(t) = \theta_{\rm E}[\bar{\vec{x}}(t) - \vec{u}(t)]$ defines:
$$g(u) \equiv \frac{\Delta\vec{\theta}(t)\cdot\hat{u}(t)}{\theta_{\rm E}\,u(t)} = \frac{\Delta\theta_\perp(t)}{\theta_{\rm E}\,u_0} \quad (\text{rectilinear } \vec{u}=(\tau,u_0)), \qquad \mathcal{C}(t) \equiv \Delta\vec{\theta}(t) \times \hat{u}(t). \tag{4}$$

### 1.1 Logical Hierarchy & Local Unidentifiability Remark

We preserve the strict distinction between **shell excess** and **local non-monotonicity**:
$$\underbrace{\exists\,x>0:\;\kappa(x) > \bar{\kappa}(x)}_{\text{(S) Shell Excess}} \;\Longrightarrow\; \underbrace{\exists\,x_1\in(0,x):\;\kappa'(x_1) > 0}_{\text{(M2) Non-monotonic 2D }\Sigma(x)} \;\Longrightarrow\; \underbrace{\exists\,r_1>0:\;\rho'(r_1) > 0}_{\text{(M3) Non-monotonic 3D }\rho(r)\text{ (if spherical)}}. \tag{5}$$
If $\kappa'(x') \le 0$ a.e. on $[0,x]$, then $\bar{\kappa}(x) \ge \kappa(x)$, proving (S) $\Rightarrow$ (M2); differentiating the Abel transform $\Sigma(x) = 2\int_0^\infty \rho(\sqrt{x^2+z^2})\,dz$ yields $\Sigma'(x) = 2x\int_0^\infty \rho'(r)/r\,dz \le 0$ when $\rho' \le 0$, proving (M2) $\Rightarrow$ (M3). Conversely, a weak outer ring bump riding atop a dominant central core can satisfy $\kappa'(x_1) > 0$ locally while retaining $\kappa(x) \le \bar{\kappa}(x)$ everywhere (unidentifiable by sign of $g'$ or $\mathcal{N}$ alone). Our diagnostic therefore establishes an exact *if-and-only-if* for **Condition (S)**, which is **strictly sufficient** for both 2D and spherical-3D non-monotonicity.

---

## 2. Theorem 1 — Master Joint Diagnostic Theorem (Single-Image Subcritical Branch)

**Theorem 1 (Necessary Area-Closure Certification, Exact Single-Image Equivalence & Inverse Tomography).**
*Consider an unresolved microlensing event with exact parallax-corrected trajectory $\vec{u}(t)$ spanning a radial interval $u \in (u_a, u_b)$ ($u_a \ge 0$), normalized by the exterior-wing Einstein radius $\theta_{\rm E} = \lim_{u\to\infty} u\,|\Delta\vec{\theta}(u)|$. Assume the following explicit sharp hypotheses:*
- *(H1) **Non-radial trajectory ($u_0 > 0$)** sweeping an open interval of azimuth $\theta$ (excluding radial symmetry rays where non-axisymmetric potentials can satisfy $\psi_\theta = \psi_{\theta\theta} = 0$);*
- *(H2) **Optically transparent lens** ($R_{\rm occ} = 0$, excluding opaque spheres of radius $R_{\rm occ} > 1$);*
- *(H3) **Dark, unblended / background-subtracted point source** ($f_S = 1, f_L = 0, \rho_* \to 0$).*

*Then:*
1. **(Necessary Conditions for an Axisymmetric Single-Image Subcritical Branch)** *If the lens is axisymmetric and maps $(u_a, u_b)$ diffeomorphically onto a single positive-parity image branch ($N_{\rm img} = 1$, $\lambda_t = 1 - \bar{\kappa} > 0$, $\lambda_r = u'(x) > 0$), then necessarily:*
   $$\mathcal{C}(t) \equiv 0, \qquad 1 + g(u) > 0, \qquad \sup_{[u_1, u_2]\subset(u_a, u_b)}\!\left|\mathcal{I}_{\rm 1-img}(u_1, u_2)\right| \equiv 0, \tag{6}$$
   *where $\mathcal{I}_{\rm 1-img}(u_1, u_2) \equiv \big[u^2(1+g(u))^2\big]_{u_1}^{u_2} - 2\int_{u_1}^{u_2} u\,A(u)\,du$ (equivalently $\mathcal{R}_{\rm 1-img}(u) \equiv A(u) - (1+g)^2 - u(1+g)g' \equiv 0$ on $(u_a, u_b)$).*
   *Conversely, Eq. (6) is **provably violated** across all tested multi-image and confounded regimes: point-mass BHs ($N_{\rm img}=2$), supercritical cusps, external shear ($\gamma_{\rm ext}$), finite-source point masses, luminous-lens blends, and finite-source extended cores.* *(We deliberately state Part 1 as a necessary condition + proved violation across these physical classes rather than an unqualified universal "if and only if" over arbitrary pathological $N_{\rm img} \ge 2$ mappings.)*
2. **(Exact If-and-Only-If Non-Monotonicity Criterion on a Certified Branch)** *On any transparent, axisymmetric, dark, unblended single-image subcritical branch ($N_{\rm img}=1, \lambda_t>0, \lambda_r>0$), define $\mathcal{N}(u) \equiv A(u) - (1 + g(u))^2$. Then at every $u \in (u_a, u_b)$ with unique image $x = u(1 + g(u))$:*
   $$\mathcal{N}(u) = u\big(1 + g(u)\big)\,g'(u) = \frac{2\big[\kappa(x) - \bar{\kappa}(x)\big]}{\big[1 - \bar{\kappa}(x)\big]^2\,\lambda_r(x)} \quad \Longrightarrow \quad \boxed{\operatorname{sgn}\mathcal{N}(u) = \operatorname{sgn}g'(u) = \operatorname{sgn}\big[\kappa(x) - \bar{\kappa}(x)\big].} \tag{7}$$
3. **(Exact Algebraic Inverse Tomography — Strictly Conditional on Gate G2)** *On any certified single-image branch, the mass profile is recovered algebraically without differentiating noisy astrometry:*
   $$x(u) = u\big(1 + g(u)\big), \qquad \bar{\kappa}(x) = \frac{g(u)}{1 + g(u)}, \qquad \kappa(x) = \frac{1}{2}\!\left[1 + \frac{g(u)}{1 + g(u)} - \frac{1 + g(u)}{A(u)}\right]. \tag{8}$$

*Proof of Forward Laws.* On a single-image branch ($\lambda_t > 0, \lambda_r > 0$), $x(u) = u(1+g(u))$ is strictly increasing and surface-brightness conservation yields $A(u) = \frac{x}{u}\frac{dx}{du} = \frac{1}{2u}\frac{d}{du}[u^2(1+g(u))^2]$. Integrating on any $[u_1, u_2] \subset (u_a, u_b)$ gives Eq. (6); expanding the derivative yields $\mathcal{N}(u) = u(1+g)g'$; substituting $1+g = (1-\bar{\kappa})^{-1}$, $A = [(1-\bar{\kappa})(1+\bar{\kappa}-2\kappa)]^{-1}$, and $\bar{\kappa}' = 2(\kappa-\bar{\kappa})/x$ gives Eqs. (7)–(8). $\square$

### 2.1 Four Mandatory Operational Warnings Caught by Adversarial Stress-Testing

1. **Sub-Interval Supremum Mandate (Eliminating BH Endpoint Cancellation)**: For a Schwarzschild BH ($N_{\rm img}=2$), $\mathcal{I}_{\rm 1-img}^{\rm BH}(0, u) = u^2(\frac{u^2+3}{u^2+2})^2 - u\sqrt{u^2+4}$ reaches a global minimum of **$-0.523873$ at $u_* = 0.63150$**, where its derivative $-\mathcal{R}_{\rm 1-img}^{\rm BH}$ reverses sign! Consequently, a single endpoint integral can cancel to exact zero — verified in `round4_theorem_verify.py` (Test 1):
   $$\mathcal{I}_{\rm 1-img}^{\rm BH}(0.25,\; 1.31679) = +2.22 \times 10^{-16}.$$
   Checking the **sub-interval supremum** $\sup_{[u_1, u_2]\subset[0.25, 1.32]}|\mathcal{I}_{\rm 1-img}(u_1, u_2)| \ge 0.1578$ cleanly catches it!
2. **Necessity of $u_0 > 0$ & Area Closure Against Non-Axisymmetry**: Along the radial symmetry ray $\theta = 0$ ($u_0 = 0$) of the non-axisymmetric potential $\psi(r,\theta) = \frac{1}{2}\ln(1+r^2/2) + 0.15\,r^4 e^{-r^2/2}[\cos(2\theta) - \frac{1}{4}\cos(4\theta)]$ (Seat A4 Counterexample 1B), $\psi_\theta(r,0) = \psi_{\theta\theta}(r,0) \equiv 0$, so $\mathcal{C}\equiv 0$, $1+g>0$, and $\mathcal{I}_{\rm 1-img}\equiv 0$ all hold while faking $\max\mathcal{N} = +0.61$. Requiring $u_0 > 0$ removes this measure-zero ray. For external shear $\gamma_{\rm ext} = -0.15$ along a principal axis ($\mathcal{C}\equiv 0$, fake $\mathcal{N} = +2.16$), Area Closure already catches it decisively ($\max|\mathcal{I}_{\rm 1-img}| = 6.92$, Seat A4 Attack 1C).
3. **Warning Against Blind Eq. (8) Tomography**: Applying Eq. (8) blindly to a pure Schwarzschild BH without passing Gate G2 yields at $u = 0.30$: **$\kappa_{\rm rec} = +0.4472 > \bar{\kappa}_{\rm rec} = +0.3236$** (a completely spurious hollow shell from true $\kappa \equiv 0$!).
4. **Unlensed Background Blending ($f_S < 1$) False-Negative Risk**: An unsubtracted background star at the source ($\vec{u}$) rescales $A_{\rm bg} = f_S A + 1 - f_S$ and $g_{\rm bg} = (A/A_{\rm bg}) g$, breaking Area Closure even on a **100% genuine thick hollow shell** ($x_s=1.50, \delta=0.35$, Test 1):
   - $f_S = 1.00$: HeartDip $= 47.1\%$, $\max|\mathcal{I}_{\rm 1-img}(0,3)| = 0.0000$;
   - $f_S = 0.85$: HeartDip $= 48.8\%$, **$\max|\mathcal{I}_{\rm 1-img}(0,3)| = 0.3742$**;
   - $f_S = 0.70$: HeartDip $= 51.0\%$, **$\max|\mathcal{I}_{\rm 1-img}(0,3)| = 0.7827$**.
   Thus baseline background flux $F_B$ must be independently subtracted/constrained (e.g., high-resolution AO/HST/JWST imaging or multi-epoch color modeling) prior to Gate G2!

### 2.2 Numerical Verification of Theorem 1 (Test 1 of `round4_theorem_verify.py`)

| Axisymmetric Single-Image Model | $\max|\mathcal{N} - \mathcal{N}_{\rm ana}|$ | $\max|\kappa_{\rm rec} - \kappa|$ | $\max|\mathcal{I}_{\rm 1-img}|$ (trapz) | $\operatorname{sgn}\mathcal{N} = \operatorname{sgn}(\kappa-\bar{\kappa})$ | $\exists\,\mathcal{N}>0$? |
|---|---:|---:|---:|:---:|:---:|
| Monotonic Plummer ($x_c = 1.40$) | $2.90\times 10^{-15}$ | $2.78\times 10^{-16}$ | $8.16\times 10^{-9}$ | True | False |
| Monotonic Solid Sphere ($x_s = 1.50$) | $6.38\times 10^{-15}$ | $2.36\times 10^{-16}$ | $6.65\times 10^{-7}$ | True | False |
| Thick Hollow Shell ($x_s = 1.50, \delta = 0.35$) | $1.78\times 10^{-15}$ | $2.22\times 10^{-16}$ | $3.59\times 10^{-6}$ | True | **True** |
| Smooth $C^\infty$ Boson Star ($n=1, r_0 = 1.30$) | $9.09\times 10^{-16}$ | $2.78\times 10^{-16}$ | $4.49\times 10^{-9}$ | True | **True** |

*(Seat A5 independently confirmed identical accuracy on cored broken power-law NFW-like and Hernquist outer-wing profiles using adaptive `quad` with $|\mathcal{I}_{\rm 1-img}| = 1.8\times 10^{-15}\text{--}3.2\times 10^{-8}$, vs $-0.0338$ inside the multi-image Hernquist core.)*

---

## 3. Theorem 2 — Patched Extension Across Radial Fold Caustics & Credit to Lake & Zheng (2016)

**Theorem 2 (Non-Degenerate Same-Side Radial Fold-Caustic Criterion & Jump Polarity).**
*At any **non-degenerate** ($\lambda_t(x_r) \neq 0$, excluding the degenerate Einstein-ring case $\kappa(x_r) = \bar{\kappa}(x_r) = 1$) smooth radial critical curve $x_r > 0$ ($\lambda_r(x_r) = 1 + \bar{\kappa}(x_r) - 2\kappa(x_r) = 0$) of an axisymmetric dark lens, the tangential eigenvalue obeys:*
$$\boxed{\lambda_t(x_r) \equiv \frac{u(x_r)}{x_r} = 1 - \bar{\kappa}(x_r) = 2\big[\kappa(x_r) - \bar{\kappa}(x_r)\big].} \tag{9}$$
*Consequently:*
1. *Every monotonically non-increasing lens ($\kappa \le \bar{\kappa}$) has $x_r u(x_r) < 0$: its radial fold caustics nucleate their diverging image pair exclusively on the **opposite side** of the lens, yielding a strictly **negative (inward)** caustic deflection $\Delta\theta_{\rm caust} = -|x_r| - |u_r| < 0$ ($g_{\rm caust} < 0$).*
2. *The caustic-dominated image pair forms on the **same side** of the lens — with strictly **positive** caustic deflection $\Delta\theta_{\rm caust} = x_r - u_r > 0$ and $g_{\rm caust} = (x_r - u_r)/u_r > 0$ — **if and only if** $\kappa(x_r) > \bar{\kappa}(x_r)$.*
3. ***Exact Jump Polarity Determined by $u''(x_r)$**: Approaching from the 1-image side into the 3-image side across a same-side fold ($u_r > 0, x_r > 0$):*
   - *At an **outer radial fold** ($u''(x_r) < 0$, local maximum of $u(x)$): the caustic pair at $x_r$ lies **inside** the pre-existing exterior image $x_+ > x_r$, causing an **inward drop** $g(u_r^-) = g_{\rm caust} < g(u_r^+)$ (while staying strictly positive!).*
   - *At an **inner radial fold** ($u''(x_{\rm in}) > 0$, local minimum of $u(x)$): the caustic pair at $x_{\rm in}$ lies **outside** the pre-existing interior image $x_0 < x_{\rm in}$, causing an **outward jump** $g(u_{\rm in}^+) = g_{\rm caust} > g(u_{\rm in}^-)$!*

### Numerical Verification of Outer & Inner Fold Polarity (Test 2 of `round4_theorem_verify.py`)

| Radial Critical Curve | $x_r$ | $u_r$ | $u''(x_r)$ | $\lambda_t(x_r) = 2(\kappa-\bar{\kappa})$ (err) | $g_{\rm 1-img} \to g_{\rm caust}$ | Jump Polarity |
|---|---:|---:|---:|---:|---:|---|
| Hollow Shell ($x_s=1.25, \delta=0.02$) OUTER | $1.12012$ | $+0.62354$ | $-4.8$ | $+0.556671$ ($2.0\times 10^{-15}$) | $+1.1799 \to +0.7964$ | Same-side **inward drop** |
| Hollow Shell ($x_s=1.50, \delta=0.02$) OUTER | $1.41356$ | $+0.94259$ | $-7.1$ | $+0.666818$ ($4.6\times 10^{-14}$) | $+0.6728 \to +0.4997$ | Same-side **inward drop** |
| Hollow Shell ($x_s=1.50, \delta=0.02$) INNER | $1.51190$ | $+0.85345$ | $+231.5$ | $+0.564489$ ($3.5\times 10^{-14}$) | $+0.3778 \to +0.7715$ | Same-side **outward jump** |
| Supercritical Plummer ($x_c=0.60$) | $0.35339$ | $-0.37542$ | $+5.9$ | $-1.062341$ ($8.9\times 10^{-16}$) | $+1.8826 \to -1.9413$ | **Opposite-side** negative |

- **Literature Credit**: **Lake & Zheng (2016, arXiv:1601.03051)** studied 2D infinitely thin annular rings ($\Sigma \propto \delta(x-x_s)$), where $\kappa(0) = 0$ and $g(u)\equiv 0$ inside the ring with discontinuous pseudo-caustics. Projected 3D hollow shells (and smooth hollow boson stars, cf. **Bhandari et al. 2025, arXiv:2511.21823**) differ qualitatively because sightlines pierce front and back caps ($\kappa(0) > 0, g(0) > 0$), smooth finite-thickness shells obey Theorem 2 at paired outer/inner smooth folds, and thick shells ($\delta > \delta_{\rm crit}$) eliminate caustics altogether while retaining Theorem 1's Heart-Loop concavity.

---

## 4. Theorems 3–4 — Universal Finite-Source & Limb-Darkening Theory (Crediting Mao & Witt 1998)

Finite-source astrometric microlensing for point-mass lenses was founded by **Mao & Witt (1998, arXiv:astro-ph/9804045)**, who discovered the inward deflection reversal during lens transits (the non-commuting limits $u_0 \gg \rho_* \Rightarrow g \to +1/2$ vs. $u_0 \ll \rho_* \Rightarrow g \to -1/4$).

### 4.1 Theorem 3 — Universal Profile-Independent Negative-Polarity Theorem & Sharp Boundaries

**Theorem 3.** *Let a dark Schwarzschild point-mass lens ($f_L = 0$) satisfy two sharp necessary hypotheses:*
- *(B1) **Circular source symmetry**: $I(\vec{s}) = I(|\vec{s}|) \ge 0$ supported on $[0, \rho_*]$ (including arbitrary linear limb darkening $I(r) = \frac{1}{\pi\rho_*^2}[1 - \Gamma(1 - \frac{3}{2}\sqrt{1 - r^2/\rho_*^2})]$ for all $\Gamma \in [0, 1]$, or even radial emission rings);*
- *(B2) **Zero-occultation lens transparency**: opaque radius $R_{\rm occ} \le R_{\rm occ,crit}(\rho_*) \equiv \frac{\sqrt{\rho_*^2 + 4} - \rho_*}{2} < 1$ (guaranteeing no minor-image ray $|x_-(r)| \ge R_{\rm occ,crit}(\rho_*)$ from the source disk is blocked).*

*Then the exact central astrometric susceptibility is strictly negative:*
$$\boxed{g_{\rm FS}(0;\,I) \equiv \lim_{u_0 \to 0} \frac{\bar{x}(u_0) - u_0}{u_0} = \frac{-2\displaystyle\int_0^{\rho_*} \frac{I(r)}{(r^2 + 4)^{3/2}}\,dr}{\displaystyle\int_0^{\rho_*} I(r)\frac{r^2 + 2}{\sqrt{r^2 + 4}}\,dr} < 0,} \tag{10}$$
*with uniform-disk closed form $g_{\rm FS}(0; \rho_*) = -(\rho_*^2 + 4)^{-1}$ and limb-darkening-independent universal small-source limit $\lim_{\rho_*\to 0} g_{\rm FS}(0; I) = -1/4$ (with next order $g_{\rm FS}(0; I) = -\frac{1}{4}[1 - \frac{3}{4}\langle r^2\rangle_{1D} + O(\rho_*^4)]$, where limb darkening shifts $g_{\rm FS}(0)$ slightly more negative at finite $\rho_*$).*

*Proof.* Decomposing $I(r)$ via layer-cake integration of uniform disks ($D_{\rm disk}(R) = \pi R\sqrt{R^2+4}$, $N'_{\rm disk}(R) = \pi R\frac{R^2+3}{\sqrt{R^2+4}}$) gives $D'_{\rm disk}(r) = \pi\frac{2r^4+12r^2+16}{(r^2+4)^{3/2}}$ and $N''_{\rm disk}(r) = \pi\frac{2r^4+12r^2+12}{(r^2+4)^{3/2}}$, whose difference cancels identically to $-4\pi(r^2+4)^{-3/2}$, yielding Eq. (10). $\square$

- **Verification & Sharp Boundary Counterexamples (Test 3 of `round4_theorem_verify.py`)**:
  - **20/20 $(\Gamma \in \{0.0, 0.3, 0.6, 1.0\}, \rho_* \in \{0.1, 0.5, 1.0, 2.0, 5.0\})$ strictly negative**: e.g., at $\rho_* = 1.0$, $g_{\rm FS}(0) = -0.20000$ ($\Gamma=0$), $-0.20357$ ($\Gamma=0.3$), $-0.20685$ ($\Gamma=0.6$), $-0.21083$ ($\Gamma=1.0$). Fixed-order 48×48 GL matches Eq. (10) to $5.62\times 10^{-4}$ (radial $\sqrt{\rho-r}$ limb-edge error at $\Gamma=1$); adaptive `quad` (v1) matched to $1.61\times 10^{-7}$ and Seat A5's 96×96 source-polar GL matched to $2.91\times 10^{-5}$.
  - **Boundary Counterexample (B1 Broken — Asymmetric Starspot)**: An 80%-dark cool starspot ($r_{\rm spot}=0.25\rho_*$ at $(-0.6\rho_*, 0)$ on a $\rho_*=0.5$ disk, $u_0=0.01$) breaks circular symmetry and flips apparent susceptibility strictly positive: **$g_{\rm app} = +0.1070 > 0$** (and $+0.433 > 0$ under Seat A4's coordinate normalization).
  - **Boundary Counterexample (B2 Broken — Opaque Lens)**: At $\rho_* = 0.50$, the exact occultation threshold is $R_{\rm occ,crit}(0.50) = \mathbf{0.7808}$. Exact `quad` integration confirms $R_{\rm occ} = 0.75 \implies g = -0.23526$ (identical to Eq. 10), whereas blocking minor-image rays past the threshold flips polarity strictly positive: **$R_{\rm occ} = 0.80 \implies g = +0.01876 > 0$** and **$R_{\rm occ} = 1.05 \implies A = 2.151, g = +0.89480 > 0$**!

### 4.2 Theorem 4 — Smooth Extended-Lens Finite-Source Perturbation & Soft Monotonic Core Boundary

For any smooth single-image axisymmetric lens convolved with a source of second moment $\sigma_*^2 = \frac{\rho_*^2}{2}(1 - \frac{\Gamma}{5})$:
$$g_{\rm FS}(u) = g(u) + \frac{\sigma_*^2}{4}\left[g''(u) + \frac{3}{u}g'(u) + \frac{2 A'(u)}{u\,A(u)}\big(1 + g(u) + u g'(u)\big)\right] + O(\sigma_*^4). \tag{11}$$
Because $A_2 < 0$ and $g_2 < 0$ on a monotonic core, large sources ($\rho_* \gtrsim 0.2\,x_c$) generate a **false-positive astrometric dip** even on a **dark or nearly-dark monotonic Plummer sphere ($x_c = 1.40$)** (Test 4B of `round4_theorem_verify.py`):

| Soft Monotonic Core Mimic (`Plummer xc=1.40`) | $g_{\rm obs}(0.02)$ | Fake HeartDip | $\max|\mathcal{I}_{\rm 1-img}(0,3)|$ | $(1+g_0)^2/A_0$ (True 1-img $=1.000$) |
|---|---:|---:|---:|---:|
| Dark Plummer + $\rho_* = 0.30, f_L = 0.00$ | $+0.4912$ | $+8.8\%$ | **$0.0564$** | $0.6876$ |
| Dark Plummer + $\rho_* = 0.50, f_L = 0.00$ | $+0.2359$ | $+34.1\%$ | **$0.1351$** | $0.5829$ |
| Faint-Lens Plummer + $\rho_* = 0.50, f_L = 0.04$ | $+0.2673$ | **$+30.1\%$** | **$0.1009$** | $0.6284$ |

**Critical Scope Clarification**: Unlike point-mass BH mimics (whose Area-Closure violation has a hard `>= 0.502` floor below), **soft extended monotonic cores + large finite sources ($\rho_* \sim 0.3\text{--}0.5$)** can approach $\max|\mathcal{I}_{\rm 1-img}| \approx 0.056\text{--}0.101$ ($5\times\text{--}9\times$ smaller than the BH floor!). Distinguishing soft extended monotonic cores therefore requires either higher joint SNR (detecting the $30\%\text{--}40\%$ violation of $(1+g_0)^2/A_0 = 1$) or independent spectroscopic/CMD upper bounds on $\rho_* = \theta_*/\theta_{\rm E} \ll 0.2$.

---

## 5. Complete Astrophysical Confusion Boundaries & 3-Tier SNR Ladder

### 5.1 Point-Mass BH + FSPL + Luminous-Lens Confusion Wedge $(f_L, \rho_*)$

For a luminous stellar lens of baseline flux fraction $f_L \in [0, 1)$ lensing a finite source $(\rho_*, \Gamma=0)$, normalizing by the apparent wing Einstein radius $\theta_{\rm E,app} = (1-f_L)\theta_{\rm E}$ yields $A_{\rm obs} = (1-f_L)A_{\rm FS} + f_L$ and $g_{\rm obs} = [A_{\rm FS}g_{\rm FS} + f_L(A_{\rm FS}-1)]/A_{\rm obs}$. The exact analytical lower boundary where $g_{\rm obs}(0) > 0$ is:
$$\boxed{f_{L,\min}(\rho_*) = \frac{1}{4}\!\left(1 + \frac{\rho_*}{\sqrt{\rho_*^2 + 4}}\right) \in \left(\frac{1}{4},\;\frac{1}{2}\right).} \tag{12}$$

#### Verified Point-Mass BH Confusion Wedge (`round4_theorem_verify.py`, Test 4A, 300-pt grid $u \ge 0.002$)

| $\rho_*$ | $f_{L,\min}$ (Eq. 12) | $f_{L,\max}$ ($>2\%$ dip) | Plateau-Mimic $f_L$ | Mimic Dip | Mimic $\max|\mathcal{I}(0,u)|$ | **BH Wedge $\min\max|\mathcal{I}_{\rm 1-img}|$** |
|---:|---:|---:|---:|---:|---:|---:|
| $0.25$ | $0.2810$ | $0.9141$ | $0.671$ | $40.4\%$ | $1.355$ | **$0.5021$** |
| $0.50$ | $0.3106$ | $0.8607$ | $0.631$ | $38.9\%$ | $1.264$ | **$0.5600$** |
| $0.80$ | $0.3428$ | $0.8285$ | $0.618$ | $38.4\%$ | $1.225$ | **$0.6163$** |
| $1.00$ | $0.3618$ | $0.8191$ | $0.617$ | $38.7\%$ | $1.212$ | **$0.6441$** |
| $1.50$ | $0.4000$ | $0.8225$ | $0.623$ | $40.5\%$ | $1.186$ | **$0.6735$** |
| $2.00$ | $0.4268$ | $0.8371$ | $0.631$ | $43.0\%$ | $1.124$ | **$0.6290$** |

- **Strict Scope of `0.5021` Floor**: Across the **entire point-mass BH (+ FSPL + luminous-lens) confusion wedge** (including zero-chromaticity twin-color stars finely tuned onto $A_{\rm obs}(0) = (1+g_{\rm obs}(0))^2$), $\max|\mathcal{I}_{\rm 1-img}| \ge \mathbf{0.5021}$ (confirming Seat A5's `0.5037`). This floor applies **strictly to point-mass BH mimics**, NOT to soft extended monotonic cores (§4.2).
- **Downgrade of Wing Ratio $\mathcal{W}_\infty = (A-1)/g^2$**: Although $\mathcal{W}_\infty = 2(1-f_L)$ theoretically distinguishes dark 2-image BHs ($\mathcal{W}_\infty = 2$) from single-image dark lenses ($\mathcal{W}_\infty = 1$), we **explicitly remove $\mathcal{W}_\infty$ as a primary operational gate** because (i) it suffers an exact degeneracy $\mathcal{W}_\infty = 1.000$ at $f_L = 0.500$ (or background blend $f_S = 0.500$), and (ii) at $u > 3$, $A - 1 < 1.2\%$ is buried in Gaia photometric noise. Operational blend control must rely on **sub-interval Area Closure**, **BP/RP achromaticity**, **isochrone luminosity excess ($\Delta M_G \ge 0.36\text{--}1.20\text{ mag}$ for $f_L \ge 0.28\text{--}0.67$)**, and **SB2/AO follow-up**.

### 5.2 Annual Microlensing Parallax Boundary $\vec{\pi}_E$ (Test 5)

Even in the worst-case time-symmetric solstice alignment on a point-mass BH, annual parallax creates a fake central dip in rectilinear $\Delta\theta_\perp(t)$ iff:
$$\boxed{\pi_{E,\perp} > \pi_{E,\rm crit}(u_0, t_{\rm E}) \equiv \frac{2 u_0}{|2 - u_0^2|\,(\omega_\oplus t_{\rm E})^2} \qquad (u_0 < \sqrt{2}).} \tag{13}$$
Verified across $(u_0, t_{\rm E}) \in \{(0.3, 60\text{ d}), (0.5, 150\text{ d}), (0.5, 300\text{ d}), (0.8, 150\text{ d})\}$ (`0.95*pi_crit => False`, `1.50*pi_crit => True`; e.g., $\pi_{E,\rm crit} = 0.0215$ at $u_0=0.5, t_{\rm E}=300\text{ d}$). Excluded by (i) rectilinear collinearity twist $\mathcal{C}_{\rm rect}$ ($8.3\%\text{--}59.3\%$ even at exact solstice), (ii) generic photometric asymmetry away from solstice, and (iii) parallax-covariant re-mapping onto heliocentric $\vec{u}(t)$, where a BH immediately reveals $\mathcal{I}_{\rm 1-img}^{\rm BH} < 0$ and $g'_{\rm BH}(u) < 0$.

### 5.3 3-Tier Realistic SNR Ladder (`60x160` Split-Limb Bicubic Table + Exact 5-Param Astrometric Marginalization)

To eliminate coarse-table interpolation artifacts and realistically account for Gaia's 5 linear baseline astrometric parameters $(\Delta\alpha_0, \Delta\delta_0, \Delta\mu_\alpha, \Delta\mu_\delta, \Delta\varpi)$, we build a **split-limb `60x160` bicubic FS spline** in $(\ln\rho, z = u/\rho)$ split at $z = 1$ (max interior error $A = 5.16\times 10^{-5}$, $g = 6.20\times 10^{-5}$), profile out the 5 baseline astrometric parameters analytically via exact QR projection at every evaluation (enforcing strict nested monotonicity $\chi^2_{\rm 5p-marg} \le \chi^2_{\rm NO-5p}$), and fit a free 6-parameter **twin-color blended FS-BH** $(\theta_{\rm E,app}, u_0, t_0, t_{\rm E}, \rho_*, f_L)$ across three honest observational SNR tiers (Test 6 of `round4_theorem_verify.py`, 66-month baseline, $u_0 = 0.55$):

| Observational SNR Tier | True Lens Profile | Phot-Only $\Delta\chi^2$ | Astro-Only $\Delta\chi^2$ | **Joint $\Delta\chi^2$** | **Pure Joint Synergy** | Realistic Interpretation |
|---|---|---:|---:|---:|---:|---|
| **Tier 1: Roman / Gaia DR5 High-SNR** ($G=14, \theta_{\rm E}=5.53\text{ mas}, t_{\rm E}=400\text{ d}, \sigma_{\rm AL}=0.10\text{ mas}, 1\%$ phot, 80 ep; **NO 5p-marg**) | Smooth $C^\infty$ Boson ($n=1, r_0=1.30$) | $149.1$ | $3.1$ | **$764.0$** | **$+611.8$** | Idealized unmarginalized ceiling |
| | Thick Hollow Shell ($x_s=1.50, \delta=0.35$) | $26,333.1$ | $5.2$ | **$32,238.3$** | **$+5,900.0$** | Idealized unmarginalized ceiling |
| **Tier 1: Roman / Gaia DR5 High-SNR** (**WITH 5p-marg**, $G=14, \theta_{\rm E}=5.53\text{ mas}, \sigma_{\rm AL}=0.10\text{ mas}$) | Smooth $C^\infty$ Boson ($n=1, r_0=1.30$) | $149.1$ | $1.3$ | **$531.4$** | **$+381.0$** | **Flagship discovery regime** (5p-marg retains $62\%$ of synergy!) |
| | Thick Hollow Shell ($x_s=1.50, \delta=0.35$)* | $26,333.1$ | $1.9$ | **$28,812.1$** | **$+2,477.1$** | *25-trial noisy MC: Astro $-4.0\pm 4.0$, Joint $28,786\pm 328$* |
| **Tier 2: Bright Gaia DR4** (**5p-marg**, $G=15.6, \theta_{\rm E}=2.0\text{ mas}, t_{\rm E}=110\text{ d}, \sigma_{\rm AL}=0.25\text{ mas}, 1.5\%$ phot, 70 ep) | Smooth $C^\infty$ Boson ($n=1, r_0=1.30$) | $28.1$ | $0.0$ | **$51.5$** | **$+23.4$** | **Marginal–moderate DR4 discovery** ($\sim 3\text{--}5\sigma$ synergy; cf. A4: $+11.8$) |
| | Thick Hollow Shell ($x_s=1.50, \delta=0.35$) | $5,873.4$ | $0.1$ | **$5,960.6$** | **$+87.1$** | Photometry dominates; astrometry provides confirmation |
| **Tier 3: Faint `ULENS-0323`-like DR4** (**5p-marg**, $G=17.2, \theta_{\rm E}=1.6\text{ mas}, t_{\rm E}=119\text{ d}, \sigma_{\rm AL}=0.55\text{ mas}, 2.5\%$ phot, 70 ep) | Smooth $C^\infty$ Boson ($n=1, r_0=1.30$) | $10.9$ | $0.0$ | **$15.5$** | **$+4.6$** | **Synergy effectively vanishes** (drops to $+0.5$ under A4's cadence!) |
| | Thick Hollow Shell ($x_s=1.50, \delta=0.35$) | $1,731.3$ | $0.0$ | **$1,742.5$** | **$+11.2$** | Astrometry too noisy to break smooth mimics alone |

**Honest Observational Takeaway**: None of the 1,360 current Gaia DR4 microlensing events reaches Tier 1 ($\theta_{\rm E} \sim 5.5\text{ mas}, G=14, \sigma_{\rm AL}=0.10\text{ mas}$). Thus **Tier 1 represents the upcoming Roman Space Telescope / Gaia DR5 / bright nearby dark-lens regime**, **Tier 2** marks the threshold of the very brightest Gaia DR4 events where joint synergy first emerges ($\Delta\chi^2_{\rm syn} \sim 12\text{--}23$), and **Tier 3** confirms honestly that faint DR4 events ($G \gtrsim 17$) cannot exploit astrometric Area-Closure synergy!

---

## 6. Hardened 5-Gate Operational Protocol & Scope Honesty

| Gate | Diagnostic / Test | Passing Criterion (Non-Monotonic Dark Lens) | Astrophysical Mimics Excluded |
|---|---|---|---|
| **G1** | Parallax-covariant axisymmetry $\mathcal{C}(t)$ ($u_0 > 0$) | $|\mathcal{C}(t)|$ consistent with noise after Earth-ephemeris $\vec{\pi}_E$ fit on non-radial trajectory | Binary lenses ($58\%\text{--}377\%$ twist), unmodeled parallax ($8\%\text{--}59\%$ twist), radial-ray $u_0=0$ mimics |
| **G2** | Sub-interval Area Closure $\sup_{[u_1,u_2]}|\mathcal{I}_{\rm 1-img}(u_1, u_2)|$ | Flat $\mathcal{I}_{\rm 1-img}(u_1, u_2) \approx 0$ on **all** sub-intervals after background $F_B$ removal (OR non-degenerate same-side fold $x_r u_r > 0$ via Thm. 2) | Multi-image BH (incl. endpoint-canceling intervals), external shear ($6.92$), twin-color BH wedge ($\ge 0.502$), soft FSPL monotonic cores ($\ge 0.056\text{--}0.101$, SNR-dependent) |
| **G3** | Multi-band & Baseline Flux Control *(no $\mathcal{W}_\infty$)* | $\Delta(G_{\rm BP}-G_{\rm RP}) = 0$, no baseline isochrone excess / SB2 lines, independent AO/CMD bound on $F_B$ and $\rho_*$ | Chromatic lenses, twin-color $f_L \ge 0.28$ lenses, unsubtracted background $f_S < 1$, giant-source soft cores |
| **G4** | Pointwise Non-Monotonicity $\mathcal{N}(u)$ | $\exists\,u : \mathcal{N}(u) = A(u) - (1+g(u))^2 > 0$ ($>3\sigma$) with $g'(u) > 0$ | All monotonic dark lenses ($\rho'(r) \le 0$: solid boson star, Plummer, NFW) |
| **G5** | Certified Algebraic Tomography (Eq. 8) | Reconstruct $\kappa(x) > \bar{\kappa}(x) > 0$ (strictly AFTER passing G1–G4!) | Rejects unphysical $\kappa < 0$; avoids BH blind-tomography artifacts |

- **Verified Here**: Theorems 1–4, exact sub-interval Area Closure, outer/inner fold jump polarity, universal limb-darkened FSPL theorem + exact opaque threshold $R_{\rm occ,crit}(\rho_*) = (\sqrt{\rho_*^2+4}-\rho_*)/2$ and starspot counterexamples, separate BH (`>= 0.502`) vs. soft monotonic core (`0.056–0.101`) Area-Closure bounds, unlensed background-blend caveat, exact parallax threshold, and split-limb `60x160` bicubic 5p-marginalized 3-tier SNR ladder (100% matched to `round4_theorem_verify_results.json`).
- **Explicitly NOT Claimed**: No real Gaia DR4 per-epoch along-scan astrometric trajectory has been fitted here and no observational detection or population exclusion bound is claimed by this theory paper.
- **Primary Credits**: Mao & Witt (1998, `astro-ph/9804045`); Lake & Zheng (2016, `1601.03051`); Bhandari et al. (2025, `2511.21823`).
