# Round 2 Independent Adversarial Referee Report

**Project** — `D:\AIForMath\projects\astro-new-physics`  
**Submission reviewed** — `synthesis/ROUND2_SUBMISSION_DOSSIER_20261230.md`  
**Review standard** — PRL / PRD / JCAP / MNRAS / Physics of Plasmas  
**Assessment date** — December 30, 2026

## 1. Executive verdict

**The rebuild represents substantial scientific progress. The claim that all major objections have been resolved is false.**

I found new numerical counterexamples against the formal Gaia exclusions for **all three targets**, an analytical three-image counterexample against the operational interpretation of Area Closure, an incorrect boundary condition in Theorem 3, four negative-energy Keplerian remnants contradicting the B-Main headline, and substantial unresolved spectral and numerical issues in B-Wild.

I also independently reproduced several genuinely valuable results, particularly the positive full-PDE static tidal coefficient, the nonlinear plasma transmission phenomenon, and the remarkably persistent hysteresis.

My ranking changes from Round 1.

### 1.1 Executive score comparison

| Rank | Research track | Round 1 | Internal Round 4 assessment | **Independent Round 2** | Change | Editorial decision |
|---:|---|---:|---:|---:|---:|---|
| **1** | B-Main — Boson-star tidal stability | 59 | 86 | **76/100** | **+17** | **Major Revision** — PRD / JCAP |
| **2** | A — Non-monotonic dark-lens microlensing | 68 | 85–86 | **70/100** | **+2** | **Major Revision** for theory, **Reject & Resubmit** for observational exclusions |
| **3** | B-Wild — Relativistic axion-plasma RSIT | 39 | 75 | **62/100** | **+23** | **Reject & Resubmit** — Physics of Plasmas / PRE |

These scores reflect the submitted evidence, with no credit for proposed future calculations.

**None of the three tracks is ready for PRL in its present form.** B-Main now contains the strongest candidate for a substantial theoretical physics paper. Track A contains interesting mathematics together with a repeated failure of the observational inference. B-Wild has undergone the largest scientific rehabilitation.

### 1.2 Most consequential findings

| Finding | Severity | Independent result |
|---|---|---|
| A — Tier-A exclusions | **Fatal** | Every target admits a thick-shell solution beyond its published 5σ boundary that also passes its nominal 95% cutoff |
| A — Tier-B ULENS-0826 | **Fatal** | Independent Fermi-ball fit beyond the reported 95% endpoint |
| A — Area Closure | **Major** | Exact three-image, transparent, axisymmetric lens satisfying every subinterval closure identity |
| A — Theorem 3 | **Major** | At the included grazing-occultation boundary, a uniform circular source gives \(g(0)=+0.823892\) |
| B-Main — Static coefficient | **Strong confirmation** | Independent radial boundary-value solver gives \(c_{\rm rms}=6.1321442\) |
| B-Main — Keplerian unbinding | **Fatal** | 22 disrupted, 5 classified bound, 4 negative final energies, 0 collapses |
| B-Main — AC focusing | **Promising** | Independent GPU records agree on strong focusing, although the quoted resolution and causal interpretation overreach |
| B-Wild — Hysteresis | **Strong confirmation** | Fresh 96-points-per-wavelength run preserves approximately \(7.3\times10^{11}\) flux contrast |
| B-Wild — Spectral convergence | **Major** | SC-KG broad fundamental fraction falls from 29.14% to 20.23% under refinement |
| B-Wild — Boundary-condition attribution | **Major** | Holding the source and density profiles fixed eliminates the reported switch to a line-dominated spectrum |

### 1.3 Audit methodology and limitations

I used the requested `.venv-astro\Scripts\python.exe`, CPU-only computation, the specified four-thread environment, and memory-conscious sequential numerical tests. I inspected the dossier, Round 1 report, linked Round 4 implementations, independent verification reports, raw numerical arrays and Gaia photometry.

I used two independent review passes for cross-checking code and reported conclusions. All newly constructed numerical attacks ran in memory. No project files were modified.

The dossier's SHA-256 was

```text
c289af500870c93498f4df969b002edb5dc77e5019979d30203805b7dce7709b
```

All 50 local artifact links resolved.

**Important verification boundary:** I did not execute the GPU simulations. I independently audited their equations, implementation, precision settings, records, classifications and derived quantities. The radial GPP calculations, microlensing counterexamples, plasma reruns and additional convergence experiments include fresh CPU calculations.

Throughout this report, `D` denotes the submission dossier. `A2`, `A3`, `B2`, etc. denote the respective seat directories.

---

# 2. Round 1 counterexample closure scorecard

## 2.1 Mandatory Section 7 retractions

The six original demands appear in `codex_audit_gpt63_astra_max_20261230.md:1032–1037`.

| Mandatory retraction | Status | Round 2 judgment |
|---|---|---|
| Three verified global firsts | **CLOSED** | The explicit priority claims were withdrawn. Absolute novelty remains unestablished. |
| General vacuum-tidal anti-collapse theorem | **PARTIALLY CLOSED** | The original argument was withdrawn. A new universal Keplerian prohibition exceeds both the analysis and the recorded simulations. |
| Exact \(Q_{\rm crit}=2.10\) phase transition | **PARTIALLY CLOSED** | The original number and heuristic were withdrawn. The replacement 3D boundary is presented with unjustified universality. |
| Universal relativistic radiation ceiling | **CLOSED** | The violating cases are acknowledged and the ceiling abandoned. |
| Narrowband searches lose 90% of axion energy | **CLOSED** | The observational claim is withdrawn. Spectral convergence remains unresolved. |
| Established Gaia 95% radius exclusions | **STILL OPEN** | Old exclusions were withdrawn, then replaced with new formal exclusions that independent feasible solutions directly violate. |

**The dossier's “100% Honored” declaration fails substantive review.**

The same problem affects the language of the underlying reports. Examples include `A2/round4_bulletproof_report.md:108–113`, `B2/round4_report.md:123–124`, `B4/round4_3d_reconciliation.md:60–66`, and `D:91,108,133`.

Terms such as “bulletproof,” “referee-proof,” “complete,” “irrefutable,” and “permanently” should disappear from the scientific manuscript.

## 2.2 Track A closure ledger

| Round 1 finding | Status | Verification |
|---|---|---|
| Any finite shell thickness generates a radial caustic | **CLOSED** | Independently obtained \(\delta_{\rm crit}(1.5)=0.22736487\) and \(\min u'=0.24076271\) at \(\delta=0.35\). |
| Off-grid \(\xi=0.30\) counterexample | **CLOSED** | Reproduced \(\chi^2=96.9561\) at \(\rho_*=0.003\), and 98.2322 at 0.01. |
| 13/104 nested-likelihood violations | **CLOSED** | Direct elementwise comparison gives 0/1,041. |
| Approximate chord integration and arbitrary amplification treatment | **CLOSED** | New image-plane finite-source integration agrees with independently implemented adaptive quadrature at the counterexample points. |
| Unique Heart-Loop interpretation | **PARTIALLY CLOSED** | Explicit uniqueness withdrawn. New Area Closure interpretation still admits exact mimics. |
| Exterior half-flux plateau uniquely identifies hollow objects | **CLOSED** | Opaque-lens and blend alternatives are acknowledged, although the plateau is still oversold. |
| Unqualified finite-source negative-sign theorem | **PARTIALLY CLOSED** | Transparent-source formula survives. Included grazing boundary fails analytically. |
| Blanket machine-precision claims | **PARTIALLY CLOSED** | Old claim withdrawn. Spline accuracy and confusion floor still exceed demonstrated coverage. |
| 749 real joint photometric and astrometric epochs | **CLOSED** | Real photometry, catalog summaries and synthetic astrometry are now distinguished. |
| ULENS-0323 treated as a clean white-noise event | **PARTIALLY CLOSED** | Explicit source variability is a real improvement. Noise calibration and amplitude constraints remain defective. |
| Outdated ULENS-0826 and ULENS-0323 masses | **CLOSED** | Updated literature adopted with substantially improved target descriptions. |
| Formal 95% and higher-significance exclusions | **STILL OPEN** | New counterexamples against both tiers, plus invalid confidence calibration. |
| AU-scale shell microphysics and Golden Ratio promotion | **CLOSED** | Phenomenological scope and stability limitations acknowledged. |
| Binary-lens, luminous-lens and blending confounders | **PARTIALLY CLOSED** | Useful theoretical treatments exist. The real-data comparison remains incomplete. |

## 2.3 Track B-Main closure ledger

| Round 1 finding | Status | Verification |
|---|---|---|
| Global-minimum Hellmann–Feynman argument | **CLOSED** | Replaced by local response theory. The original global argument is no longer required. |
| Unsupported full-PDE static coefficient | **PARTIALLY CLOSED** | Independent numerical confirmation is excellent. The infinite-domain existence proof remains incomplete. |
| Time-dependent \(\nu=2\omega_Q\) counterexample | **CLOSED** | General prohibition withdrawn. Nearby stronger AC driving produces a new focusing regime. |
| 7/24 unphysical Keplerian configurations | **CLOSED** | All 27 replacement configurations respect the stated mass-fraction condition. |
| Central-aperture depletion interpreted as permanent unbinding | **PARTIALLY CLOSED** | Coasting, remnant energy and mass diagnostics added. Four negative-energy remnants contradict the new universal conclusion. |
| 31.9% single-cell collapse and 256.8× physical peak | **CLOSED** | Old terminal-peak interpretation withdrawn. Resolved early-onset diagnostics materially improve the evidence. |
| Genuine bosenova or physical terminal collapse | **STILL OPEN** | No resolved terminal solution or controlled relativistic completion. |
| Coarse 2.9× resonant reduction | **PARTIALLY CLOSED** | Improved brackets support approximately 5.43× in the specified protocols. |
| `rc > 1.15` heuristic | **CLOSED** | Removed from the current bifurcation treatment. |
| Exact \(Q_{\rm crit}=2.10\) | **PARTIALLY CLOSED** | Gaussian geometry is improved. The proposed universal 3D transition remains unsupported. |
| \(3.16\times10^5\) AGN density error | **CLOSED** | Hydrostatic density calculation corrected. New astrophysical selection claims contain different errors. |
| Missing Eby stellar-crossing prior art | **CLOSED** | Directly credited. |
| Incorrect repulsive real-axion sextic assumption | **CLOSED** | Correct EFT matching acknowledged, with \(\kappa_6=0\) in the rebuilt simulations. |

## 2.4 Track B-Wild closure ledger

| Round 1 finding | Status | Verification |
|---|---|---|
| \(1.8\alpha_{\max}^2\) universal ceiling | **CLOSED** | Original 4.846 and 4.01 counterexamples acknowledged. |
| 429× attributed to crossing \(4/\pi\) | **CLOSED** | Corrected. New hysteresis occurs substantially below this value. |
| Undamped `ppw=96` non-convergence | **PARTIALLY CLOSED** | Damping improves stability. Undamped and other spectral convergence issues remain. |
| 75.5–93% turbulent continuum | **CLOSED** | Retired as a universal quantitative claim. |
| Exact odd-line 9.60% versus claimed below 0.8% | **CLOSED** | The original incompatible headline is retired. |
| Narrowband observers lose 90% of energy | **CLOSED** | Withdrawn. |
| 1.86 m miniature-box extrapolation | **CLOSED** | Direct extrapolation abandoned and scale-length dependence studied. |
| Gaussian source tail contaminating the barrier | **CLOSED** | Compact-support drive and coupling genuinely vanish throughout the barrier. |
| Third-harmonic escape mistaken for fundamental tunneling | **PARTIALLY CLOSED** | Sub-cutoff transport is strongly supported. Coherent fundamental transmission remains quantitatively unresolved. |
| Frozen-density approximation | **PARTIALLY CLOSED** | Mobile-density calculations added, with significant remaining numerical and physical limitations. |
| Missing axion backreaction and energy bookkeeping | **PARTIALLY CLOSED** | SC-KG treatment exists separately from the full mobile-density model. |
| Missing Tushentsov, Siminos, Tolman and related literature | **CLOSED** | Named works credited. Additional relevant hysteresis literature remains. |
| Magnetar, FRB and 1-THz experimental promotion | **PARTIALLY CLOSED** | Major corrections made. The proposed replacement laboratory regimes remain feasibility estimates. |

---

# 3. Deep technical and adversarial audit

# Track A — Non-monotonic dark-lens microlensing

**Score: 70/100 — Major Revision for theory, Reject & Resubmit for the Gaia exclusions.**

The analytical framework has improved considerably. The observational inference remains the fatal weakness.

## A.1 Theorem 1 — The forward mathematics survives

I independently checked the equations in `A3/round4_general_nonmonotonic_theorem.md:49–64`.

On a transparent, unblended, axisymmetric, positive-parity single-image branch,

\[
x=u(1+g),\qquad
A=\frac{x}{u}\frac{dx}{du}.
\]

Consequently,

\[
\boxed{
A-(1+g)^2
=u(1+g)g'
=\frac{2(\kappa-\bar\kappa)}
{(1-\bar\kappa)^2\lambda_r}
}
\]

and

\[
\boxed{
\kappa=
\frac12\left[
1+\frac{g}{1+g}-\frac{1+g}{A}
\right].
}
\]

These identities are correct under the stated branch assumptions.

The sign criterion for shell excess is mathematically useful. The distinction between shell excess, increasing projected density and increasing spherical three-dimensional density is also a meaningful improvement.

One regularity condition needs repair. The inference concerning \(\kappa'\leq0\) almost everywhere assumes sufficient absolute continuity or monotonicity in the distributional sense. An upward discontinuity provides a simple counterexample to the current almost-everywhere argument.

### The subinterval supremum is the correct improvement

Define

\[
F(u)=u^2(1+g)^2-2\int^u vA(v)\,dv.
\]

Then

\[
\sup_{a,b}|{\cal I}(a,b)|
=\max F-\min F.
\]

This eliminates the accidental cancellation demonstrated by the Schwarzschild example at approximately \(u=0.25\) and \(1.31679\).

I accept this part of the rebuild.

### NEW COUNTEREXAMPLE A1 — An exact three-image lens passes every Area Closure test

This is the most important theoretical counterexample I found.

The submission carefully describes Area Closure as a necessary condition in part of the theorem. However, the dossier and operational protocol repeatedly grant it a certification role.

Consider three same-side images on a small source interval around \(u=1/2\). Define

\[
X(u)=\frac73+\frac{36}{7}\left(u-\frac12\right),
\qquad x_1(u)=2u.
\]

Define \(x_2,x_3\) implicitly by

\[
x_1^2-x_2^2+x_3^2=X^2+\frac59,
\]

\[
x_1^3-x_2^3+x_3^3=X^3+\frac{197}{27}.
\]

At \(u=1/2\),

\[
(x_1,x_2,x_3)=(1,2,3),
\qquad
(x_1',x_2',x_3')=(2,-2,2).
\]

The unresolved magnification is

\[
A=\frac{x_1x_1'-x_2x_2'+x_3x_3'}{u}
=\frac{XX'}{u}.
\]

The unresolved centroid satisfies

\[
\bar x=
\frac{x_1^2x_1'-x_2^2x_2'+x_3^2x_3'}
{x_1x_1'-x_2x_2'+x_3x_3'}
=X.
\]

Therefore

\[
\boxed{{\cal I}(u_1,u_2)=0}
\]

for **every subinterval**, despite the presence of three images.

At the central test point,

\[
A=24,\qquad
1+g=\frac{14}{3},\qquad
{\cal N}=\frac{20}{9}>0.
\]

This construction also permits a physical nonnegative projected mass distribution. On each branch,

\[
\kappa_i=1-\frac12\left(\frac{u}{x_i}+\frac1{x_i'}\right).
\]

My numerical continuation over 2,001 points on \(u\in[0.49,0.51]\) gave the following results.

| Quantity | Result |
|---|---:|
| Minimum \(\kappa_1\) | 0.5000 |
| Minimum \(\kappa_2\) | 1.1053 |
| Minimum \(\kappa_3\) | 0.6373 |
| Maximum centroid identity error | \(1.46\times10^{-15}\) |
| Subinterval Area Closure residual after mass normalization | \(1.17\times10^{-15}\) |

The intervening radial segments can be connected above and below the observed source interval while preserving nonnegative density, then extended to a finite exterior mass.

This is an axisymmetric, transparent, dark-lens counterexample with a nonradial observational trajectory permitted.

**Consequence:** Area Closure alone cannot establish image count or justify applying the inverse tomography formula.

The forward theorem remains valuable. The operational certification claim requires revision.

### NEW COUNTEREXAMPLE A2 — Nonradial trajectories do not guarantee axisymmetry

The new \(u_0>0\) restriction removes the specific radial-ray example in the internal audit.

A more general counterexample survives.

Start with an axisymmetric subcritical lens having a locally uniform positive-density core. Consider an unperturbed image trajectory \(y=b\), with \(b\neq0\). Add a sufficiently small smooth perturbation to its lens potential,

\[
\delta\psi(x,y)=\epsilon(y-b)^3h(x,y),
\]

where \(h\) has compact support inside the positive-density region.

Along the entire observed trajectory,

\[
\nabla\delta\psi=0,\qquad
\nabla\nabla\delta\psi=0.
\]

The astrometry and magnification are unchanged. The lens is non-axisymmetric. Positivity of the total surface density can be preserved by choosing sufficiently small \(\epsilon\).

Thus a single nonradial trajectory cannot certify global circular symmetry.

A finite circular source entirely inside an ideal uniform subcritical core supplies another loophole. Its mapping is affine, hence finite-source averaging preserves exact closure.

---

## A.2 Theorem 2 — Fold polarity is correct under genuine fold assumptions

The identity

\[
\lambda_t(x_r)=2[\kappa(x_r)-\bar\kappa(x_r)]
\]

follows directly from \(\lambda_r(x_r)=0\).

I reproduced the corrected polarity examples.

| Fold | Susceptibility transition | Judgment |
|---|---:|---|
| Outer, \(u''<0\) | \(0.6728\rightarrow0.4997\) | Correct inward drop |
| Inner, \(u''>0\) | \(0.3778\rightarrow0.7715\) | Correct outward jump |

I also independently recovered

\[
\delta_{\rm crit}(1.5)=0.2273648700,
\]

\[
\min u'(x)\big|_{\xi=1.5,\delta=.35}
=0.2407627136.
\]

The original `theory_hollow_lensing.md:62` error is genuinely resolved.

### Remaining mathematical qualification

The condition \(\lambda_t\neq0\) excludes a simultaneous tangential critical curve. It does not ensure a generic fold.

For example,

\[
u(x)=a+c(x-x_r)^3
\]

can have \(u'(x_r)=0\), \(\lambda_t\neq0\), and no pair creation.

The theorem should explicitly require \(u''(x_r)\neq0\), an isolated fold, and the prescribed preceding image multiplicity for the centroid-jump ordering.

The same-side criterion should also use the signed image/source ordering consistently. For a positive-radius image, \(x-u=m(x)/x\) is positive regardless of the source-side convention. The physically meaningful distinction is the sign relative to the source direction.

---

## A.3 Theorem 3 — The transparent formula is correct, the sharp boundary is false

The expression

\[
g_{\rm FS}(0;I)=
-\frac{2\int_0^{\rho_*}I(r)(r^2+4)^{-3/2}\,dr}
{\int_0^{\rho_*}I(r)(r^2+2)(r^2+4)^{-1/2}\,dr}
\]

is correct for a circular source with finite, nonzero lensed flux and unobstructed rays in a neighborhood of alignment.

The uniform-disk specialization and small-source limit also survive.

### NEW COUNTEREXAMPLE A3 — Grazing occultation reverses the sign

`A3/round4_general_nonmonotonic_theorem.md:123–131` explicitly permits

\[
R_{\rm occ}\leq R_{\rm crit}
=\frac{\sqrt{4+\rho_*^2}-\rho_*}{2}.
\]

The equality case is wrong.

At exact alignment, the outermost minor-image ray grazes the opaque boundary. An infinitesimal displacement then removes a first-order crescent of minor-image flux.

For a uniform disk, writing \(s=\sqrt{4+\rho_*^2}\), the susceptibility at equality becomes

\[
\boxed{
g_{\rm grazing}=
-\frac1{s^2}
+\frac{R_{\rm crit}[A_{\rm PSPL}(\rho_*)-1]}{4s}.
}
\]

The extra term is the centroid contribution of the newly obscured crescent.

| \(\rho_*\) | \(R_{\rm crit}\) | Submitted transparent formula | Actual grazing derivative |
|---:|---:|---:|---:|
| 0.10 | 0.95124922 | −0.249377 | **+0.823892** |
| 0.50 | 0.78077641 | −0.235294 | **−0.123301** |

An independent small-offset numerical integration at \(\rho_*=0.10\), \(u=10^{-5}\), gave \(+0.8238889\).

This directly falsifies the stated universal negative-polarity theorem at an explicitly included boundary.

**Minimal repair:** use strict \(R_{\rm occ}<R_{\rm crit}\) for the general statement. Treat equality separately with the necessary limb-intensity conditions.

---

## A.4 The claimed luminous-lens confusion floor is not universal

The submitted floor

\[
\max|{\cal I}_{\rm 1-img}|\geq0.5021
\]

comes from a numerical scan of six source radii between 0.25 and 2.

`A3/round4_theorem_verify.py:407–432` calculates both the anchored maximum and the genuine subinterval supremum. The minimization selects the anchored maximum.

I extended the same calculation.

| \(\rho_*\) | \(f_L\) | \(g(0)\) | Central dip | Anchored maximum | Subinterval supremum |
|---:|---:|---:|---:|---:|---:|
| 3.0 | 0.538113 | 0.01479 | ≈70% | **0.20185** | **0.40330** |
| 4.0 | 0.632207 | Positive | Passes mimic selection | **0.01800** | **0.03590** |

These examples satisfy the relevant positive-center and dip-selection conditions.

The published six-radius table may remain as a numerical benchmark. The claimed universal lower bound fails.

---

## A.5 Five-parameter astrometric marginalization and the SNR ladder

The QR implementation in `round4_theorem_verify.py:589–603` is algebraically correct for the assumed equal-weight baseline.

I verified the projector's orthogonality to approximately \(4.9\times10^{-16}\) and reproduced the benchmark results.

| Synthetic tier | Joint \(\Delta\chi^2\) | Cross-channel improvement |
|---|---:|---:|
| Tier 1 | 531.4 | +381.0 |
| Tier 2 | 51.5 | +23.4 |
| Tier 3 | 15.5 | +4.6 |

Additional Tier 3 cadence seeds produced improvements of approximately 1.9, 2.8 and 3.8.

This is credible evidence that joint photometry and astrometry can help considerably in favorable configurations.

Three limitations remain.

1. These are synthetic scan times and directions with simplified parallax factors. The six-parameter lens fit omits additional physical nuisance freedoms, including lens trajectory orientation and full orbital microlensing parallax.
2. The reported improvements are conditional fitting statistics. Their distribution and detection significance require separate calibration.
3. The claimed spline accuracy is based on a small random validation sample. At \(\rho_*=0.06\), \(u/\rho_*=1.001\), I obtained an amplification discrepancy of \(8.43\times10^{-4}\). At \(u/\rho_*=20.0001\), I found a susceptibility discrepancy of approximately \(4.57\times10^{-4}\).

The claimed \(\leq6.2\times10^{-5}\) bound is therefore unsupported across the full fitting domain.

---

## A.6 Direct raw-array nesting audit

**Result: 0/1,041 confirmed.**

I explicitly evaluated the following comparison across every stored family and target.

```python
d = np.concatenate([
    np.asarray(m["free_blend"]["chi2"])
    - np.asarray(m["unblended_fs1"]["chi2"])
    for m in profile["models"].values()
])
```

| Target | Comparisons | Violations | Exact ties in saved arrays | Maximum difference |
|---|---:|---:|---:|---:|
| ULENS-0826 | 308 | 0 | 137 | 0 |
| Anubysia | 350 | 0 | 34 | 0 |
| ULENS-0323 | 383 | 0 | 20 | 0 |
| **Total** | **1,041** | **0** | **191** | **0** |

The original numerical inconsistency has been fixed.

However, `A2/round4_bulletproof_dr4.py:768` explicitly enforces nesting. This test establishes the ordering of the stored solutions. It provides no guarantee that either solution is globally optimized.

The next result demonstrates the difference.

---

## A.7 FATAL — New counterexamples against all three Tier-A exclusions

I used multistart searches followed by continuation of secondary solution branches. I then independently evaluated the finite-source amplification using a separately implemented projected mass function, radial critical-point isolation, branch inversion, adaptive image-plane quadrature and weighted linear flux fitting.

The strongest results use the ordinary thick shell with \(\delta=0.35\), \(\rho_*=0.01\).

### Counterexamples beyond even the published 5σ boundaries

| Target | Published 95% edge | Published 5σ edge | **New feasible \(\xi\)** | \(\chi^2\) | \(\Delta\chi^2_{\rm null}\) | Allowed cutoff |
|---|---:|---:|---:|---:|---:|---:|
| ULENS-0826 | 1.0540 | 1.3637 | **1.390** | 106.64581 | **6.35421** | 6.8865 |
| Anubysia | 1.2472 | 1.2958 | **1.625** | 79.54116 | **4.50026** | 5.1277 |
| ULENS-0323 | 1.1397 | 1.1664 | **1.380** | 56.27913 | **5.46263** | 6.8865 |

**All three points lie beyond the respective published 5σ exclusion and remain allowed even by the submission's own nominal 95% rule.**

These discrepancies are much larger than rounding errors.

### Reproduction parameters

Use the submitted parameter ordering

\[
p=(t_0,u_0,t_E,\pi_{E,N},\pi_{E,E}).
\]

```text
ULENS-0826   ThickHollowShell_d0.35   xi=1.390
p = [2423.533463489,  0.830808120,  84.112609075,
       -0.485341063, -0.208991407]
Fs = 215.17536806
Fb = 481.72233087
fs = 0.30876177

Anubysia     ThickHollowShell_d0.35   xi=1.625
p = [2628.991395319, -1.004952641,  66.599737103,
        0.107773327, -0.446518395]
Fs = 412.69804702
Fb = 920.94138320
fs = 0.30945249

ULENS-0323   ThickHollowShell_d0.35   xi=1.380
p = [2945.147158868,  0.749962770, 267.362583621,
       -0.026400325,  0.066215531]
Fs = 430.016490
Fb = 1804.30701
fs = 0.19245937
```

The ULENS-0323 fitted relative harmonic coefficients are approximately

\[
(-0.035403,\ 0.000539,\ -0.125319,\ -0.063010).
\]

Therefore,

\[
A_{1,\rm src}=3.54\%,\qquad
A_{2,\rm src}=14.03\%.
\]

This counterexample survives the stated 15% cap.

All three solutions satisfy the submitted broad trajectory bounds and nonnegative blending constraints.

### The optimizer fails even at existing grid points

The problem extends beyond interpolation between sampled radii.

| Target | \(\xi\) | Stored free-blend \(\chi^2\) | Independent feasible \(\chi^2\) |
|---|---:|---:|---:|
| ULENS-0826 | 1.30 | 175.9673 | **104.4048** |
| Anubysia | 1.36 | 183.4010 | **72.9901** |
| Anubysia | 1.60 | 223.7674 | **77.8677** |

The Anubysia \(\xi=1.36\) solution actually beats the reported free point-mass reference of 75.0409.

The independent and submitted noninterpolated finite-source integrators agreed to better than \(10^{-10}\) in amplification at these tests.

The primary failure is therefore the search for nuisance-parameter minima.

### Additional independent Fermi-ball counterexamples

| Target | Tier | Published edge | New \(\xi\) | Independent \(\chi^2\) | Relevant \(\Delta\chi^2\) |
|---|---|---:|---:|---:|---:|
| ULENS-0826 | A, 95% | 1.2211 | 1.22210 | 105.73582 | **5.44422** |
| ULENS-0826 | B, 95% | 1.2195 | 1.22035 | 103.87216 | **6.72466** |
| Anubysia | A, 95% | 1.2140 | 1.21600 | 79.51140 | **4.47050** |
| ULENS-0323 | A, 95% | 1.3219 | 1.32215 | 51.85311 | **1.03661** |
| ULENS-0323 | A, 5σ | 1.3333 | 1.33380 | 64.64623 | **13.82973** |

All five use \(f_s=1\), which is a valid member of the free-blending domain.

For direct Tier-B reproduction,

```text
ULENS-0826
DarkFermiBall_fw1o3
rho_star = 0.01
xi = 1.22035

p = [2414.171094690, -0.430928971, 127.956623664,
        0.055755891, -0.049912323]

Fs = 696.67622194
Fb = 0
chi2 = 103.872164706
```

The stored Tier-B minimum is 97.1475. The resulting difference is 6.724665, below 6.8865.

A future discovery of a lower global minimum could change the Tier-B likelihood ratio. The present counterexample invalidates the submitted profile and its reported endpoint.

### Why internal DE verification missed these solutions

`A2/round4_bulletproof_dr4.py:633–654` uses a restricted differential-evolution box around existing parameter estimates. Its parallax search can be limited to approximately \(\pm0.18\) around the incumbent.

The newly identified thick-shell branches include strong alternative parallax and blending combinations.

The subsequent spot-check procedure samples selected gaps and offsets. `outer_above_null` at lines 668–678 then interpolates the last sampled crossing.

This combination permits an entire disconnected solution branch to disappear from the reported likelihood profile.

The descending-crossing denominator in `extract_allowed_intervals` at line 696 is also incorrect. It clips a negative denominator to \(10^{-12}\). A4 acknowledged this as conservative left-edge rounding. That characterization is reasonable for the sampled endpoints, although the routine cannot claim exact interval extraction.

**Editorial action:** withdraw the entire formal exclusion table in `D:74–78`, including the derived AU exclusions, until the global profiling and calibration are rebuilt.

These counterexamples establish feasible fits. They do not establish a positive detection of any exotic lens.

---

## A.8 Independent statistical objection — The confidence calibration targets the wrong statistic

Even perfect optimization would leave another fatal problem.

The calibration in `A2/round4_bulletproof_dr4.py:1050–1161` generates point-mass data and computes essentially

\[
T_{\rm detection}
=
\chi^2_{\rm PM}
-\min\bigl(\chi^2_{\rm PM},\min_\xi\chi^2_{\rm thick}(\xi)\bigr).
\]

The Tier-A exclusion uses

\[
T_{\rm exclusion}(\xi)
=
\chi^2_{\rm model}(\xi)-\chi^2_{\rm PM}.
\]

These have different null hypotheses, different sampling distributions and opposite comparison directions.

The calibration additionally uses:

- 60 and 40 null simulations.
- A 22-radius thick-shell calibration scan ending at 2.20.
- Narrower optimization bounds than the principal analysis.
- A single injected shell radius of 1.25 for the 20 source-injection tests.
- Reuse of the ULENS-0826 threshold for ULENS-0323.
- Reuse across structurally different lens families.

The ULENS-0826 bootstrap interval of approximately 4.56–8.20 around the reported 95% critical value already indicates substantial calibration uncertainty.

The quoted 5σ classification merely applies \(\Delta\chi^2=25\). Its tail probability has not been established.

A genuine confidence construction requires candidate-radius injections, nuisance treatment, matching optimization procedures and demonstrated coverage.

---

## A.9 ULENS-0323, Anubysia and data provenance

### ULENS-0323

I confirmed the following.

| Diagnostic | Independent assessment |
|---|---|
| Number of fitted epochs | 84 |
| Baseline selection | 23 epochs beyond 400 days |
| Empirical stochastic floor | 1.35559% |
| Initial-model maximum baseline amplification | 1.01081 |
| Submitted source-ELL raw \(\chi^2\) | 404.059 |
| Submitted blend-ELL raw \(\chi^2\) | 448.918 |
| Difference | 44.859 |
| Reported period | 72.90 days |

My independent refinement obtained approximately

\[
\chi^2_{\rm source}=398.05,\quad P=72.9175\ {\rm d},
\]

\[
\chi^2_{\rm blend}=443.97,\quad P=72.9834\ {\rm d}.
\]

The relative preference survives. Its significance remains conditional on the adopted noise model.

The “wing-free” designation is overstated. The stored free-blend trajectory reaches source amplification of approximately 1.072 in the selected far sample. Blending dilutes the observed variation, but the baseline is not automatically lens-free.

### NEW COUNTEREXAMPLE A4 — The 15% cap is bypassable

`solve_linear_flux`, lines 493–537, returns unconstrained coefficients through several early exits.

I constructed a synthetic observation on the actual ULENS-0323 timestamps,

\[
F_i=A_i[1+0.25\cos(2\omega t_i)].
\]

With `max_ell_amp=0.15`, both blending modes returned

```text
Recovered A2_src = 0.250000
chi2             = 1.65e-33
```

This is a direct software counterexample.

The current implementation profiles unconstrained harmonic coefficients along a one-dimensional blend trajectory. The fully constrained least-squares problem requires enforcing the amplitude cones jointly.

I have not established that the saved production solutions exceed the cap. The claimed general enforcement guarantee is nevertheless false.

### Anubysia — Source ID `5254312773454650880`

I confirmed the two removed epochs at TCB days 1954.1813 and 1954.2553, with acquisition flags 12576 and 12320. Both exhibit the exceptional CCD flag pattern described in the report.

The code at `round4_anubysia_addon.py:166–170` applies a numerical acquisition-flag threshold. It does not implement the stated direct bit-64 predicate.

The current data happen to select the intended pair. The physical hardware attribution remains insufficiently documented.

Other findings:

- 92 retained epochs and 62 baseline epochs are confirmed.
- The stochastic floor is 0.8559%.
- The reported color difference is \(0.0551\pm0.0242\) mag, approximately 2.28σ.
- The unclipped-94 sensitivity check samples selected radii with a changed uncertainty floor. It does not reproduce a full 94-epoch exclusion analysis.

### Provenance

| Data product | Verified scope |
|---|---|
| Original nine targets | 749 rows, 748 valid G measurements |
| Anubysia | 94 additional rows |
| Combined | 843 rows, 842 valid G measurements |
| Fitted real photometry | 275 epochs |
| Fitted real per-CCD along-scan astrometry | **0** |

The provenance correction is substantial and should remain.

The astronomical interpretation still relies on point-mass-derived geometry, an approximate Earth parallax projection and external catalog information. A fitted alternative lens generally changes the inferred event geometry. The conversion from \(\xi\) to AU therefore requires additional joint inference.

---

## A.10 Literature and priority audit

I checked the nine mandatory literature entries against primary sources.

| Prior work | Judgment |
|---|---|
| [Mao & Witt 1998](https://arxiv.org/abs/astro-ph/9804045) | Correct foundational attribution for extended-source astrometric effects. |
| [Takahashi 2003](https://iopscience.iop.org/article/10.1086/377151) | Correctly relevant to opaque finite-size lenses and image occultation. |
| [Lee et al. 2010](https://arxiv.org/pdf/1005.3021) | Relevant finite-source, finite-lens and luminous-lens treatment. Equations 11 and 14 are appropriate references. |
| [Lake & Zheng](https://arxiv.org/pdf/1601.03051) | The distinction between planar rings and Abel-projected spherical shells is valid. The dossier's “edge pseudo-caustics only” description is incomplete. The paper also analyzes formal caustics, inclination and smoothing. |
| [Bhandari et al.](https://arxiv.org/abs/2511.21823v1) | Important extended-dark-object astrometric prior art. A6's title differs from the actual arXiv title. |
| [Wyrzykowski et al. — Gaia16aye](https://arxiv.org/abs/1901.07281) | Correct binary-lens identification and relevant confounder. |
| [Gaia DR4 microlensing release](https://arxiv.org/abs/2612.04044v1) | Correct catalog context. |
| [Kaczmarek et al.](https://arxiv.org/html/2612.06217v1) | Material correction to target parameters and variability. Anubysia belongs to the silver sample. Its model-dependent dark-lens classification and 99.5% BH classification should be distinguished. |
| [Qi et al.](https://arxiv.org/abs/2612.09854v1) | Retirement of Gaia-BHOI-027 is justified by the spectroscopic discrepancy. |

One additional analytical qualification concerns the claimed exterior plateau. A sole exterior major image has

\[
A_+=\frac{1+A_{\rm PSPL}}2.
\]

This explains its exact photometric degeneracy with a half-blended PSPL curve. Additional rays, finite support conditions and noncompact profiles matter. The real photometry alone does not identify the physical origin of that plateau.

Likewise, the central-image formula for a thin spherical shell cannot be interpreted as the total aligned magnification in the parameter range containing additional Einstein rings.

### Track A conclusion

The conditional diagnostic equations and corrected fold geometry are publishable mathematical ingredients.

The observational exclusion paper fails the Round 1 acceptance criterion again.

---

# Track B-Main — Boson-star tidal stability

**Score: 76/100 — Major Revision. Strongest research track.**

This track experienced the most important improvement in fundamental theoretical credibility.

## B.1 Independent reproduction of the full-PDE static coefficient

I implemented a separate radial boundary-value calculation using `scipy.integrate.solve_bvp`, with the regularized radial variables \(r\psi\) and \(r\Phi\), coupled quadrupole response equations and a finite-difference nonlocal Poisson eigenproblem.

This calculation did not call the submitted Chebyshev ground-state solvers.

### Independent numerical results

| Quantity | Submitted result | Independent result |
|---|---:|---:|
| Critical chemical potential | −4.536462249 | −4.536462249, evaluation point |
| Critical mass | 3.5892055430 | **3.5892055432** |
| \(R_{\rm rms}\) | 0.6787722211 | **0.6787722212** |
| \(M'(\mu_c)\) | 0 | approximately \(-7.3\times10^{-9}\) |
| \(M''(\mu_c)\) | Negative | **−0.128974** |
| Quadratic mass coefficient \(M_2\) | ≈0.07777 | **0.077768638** |
| \(c_{\rm exact,rms}\) | 6.132143 / 6.132001 | **6.1321442** |

The radial eigenvalue refinement gave

| Radial spacing | Lowest \(\ell=2\) eigenvalue |
|---:|---:|
| 0.04 | 3.754671 |
| 0.02 | 3.754797 |
| 0.01 | 3.754828 |
| Extrapolated | **3.754838** |

This is excellent agreement.

I accept the following as a strong numerical perturbative result.

\[
\boxed{
\frac{\Delta M_c}{M_c}
=
0.02166736\,\frac{\operatorname{Tr}(T^2)}6
+O(\|T\|^3).
}
\]

Equivalently, under the submitted normalization,

\[
\boxed{
\frac{\Delta M_c}{M_c}
\simeq 6.132144\,\widetilde\Omega_{\rm rms}^{\,4}.
}
\]

The positive sign, normalization and approximately 12.13% correction to the Gaussian prediction are supported.

### What Schur's lemma actually establishes

The spherical background is rotationally invariant. A symmetric traceless tidal tensor transforms as the irreducible \(\ell=2\) representation. Its quadratic rotational scalar is proportional to \(\operatorname{Tr}(T^2)\).

The extension from an axisymmetric tide to arbitrary orientations at quadratic order is justified.

The positivity of the coefficient comes from the response calculation. Schur's lemma supplies its invariant form.

### Remaining proof gap

`B4/round4_remediation.md:35–40` moves too quickly from positive \(\ell=2\) response to a smooth stationary full-PDE branch under an unrestricted saddle potential.

A nonzero static traceless quadratic potential is unbounded below along at least one direction. The following issues require explicit treatment.

- Function space and boundary conditions.
- Translation and phase zero modes.
- The constrained radial turning point.
- The domain of the unbounded external perturbation.
- The relationship between a formal localized expansion and metastable escape.

The small residual of a truncated nonlinear angular expansion cannot establish the corresponding infinite-domain existence theorem.

**Independent verdict:** zero numerical counterexamples found against the positive quadratic coefficient. The exact mathematical existence and stability theorem remains overstated.

---

## B.2 AC Kapitza collapse — The mechanism is plausible and the phenomenology is interesting

### Tracelessness audit

Both GPU implementations use the intended central quadrupole

\[
Q(\mathbf x)=\frac12(x^2+y^2-2z^2).
\]

Consequently,

\[
\nabla^2Q=0.
\]

I checked the implementation in:

- `B2/round4_gpu_closure.py:111–120`
- `B2/kapitza_killtest.py:49–51`
- `B5/round4_phase2_gpu_verify.py:99–138,426–428`

The interior discrete Laplacian is zero in the inspected configuration.

### NEW QUALIFICATION B1 — The implemented field is not globally vacuum

Both codes multiply the spatial quadrupole by a taper near the box boundary,

\[
V_{\rm ext}\propto Q(\mathbf x)W(\mathbf x).
\]

Therefore,

\[
\nabla^2(QW)
=2\nabla Q\cdot\nabla W+Q\nabla^2W.
\]

This generally differs from zero.

My reconstruction at \(128^3,L=10\) gave zero interior Laplacian and an outer transition-region maximum of approximately \(1.33\times10^3\) for the normalized spatial shape.

The taper is a defensible numerical device. Its effect on ejected material and refocusing requires a controlled box-size and taper-dependence study.

### NEW QUALIFICATION B2 — Zero mean applies only to the plateau waveform

The implemented temporal factor is

\[
h(t)=\frac12[1-\cos(\pi\min(t/t_r,1))]\cos(\nu t).
\]

It has zero mean over an integer number of constant-amplitude cycles. The finite ramp and finite observation window do not generally have zero mean.

For the submitted convention, I obtained a ramp-average normalized coefficient of approximately \(+0.0961\). The averages through the reported focusing times were approximately −0.00887 for B2 and +0.01767 for B5.

These residuals alone do not explain away the focusing. A phase sweep and a deliberately zero-integral envelope would substantially strengthen the mechanism claim.

### The ponderomotive coefficient is correct

For the ideal untapered drive,

\[
V_{\rm AC}=
\frac12\Omega_0^2(x^2+y^2-2z^2)\cos\nu t,
\]

the leading high-frequency average gives

\[
\boxed{
V_{\rm pond}
=
\frac{\Omega_0^4}{4\nu^2}(x^2+y^2+4z^2)
}
\]

and

\[
\boxed{
\nabla^2V_{\rm pond}
=\frac{3\Omega_0^4}{\nu^2}>0.
}
\]

I obtain approximately 3.057 in B2's convention and 2.911 in B5's.

I additionally integrated the associated linear test-particle Floquet problem.

| Direction | Leading averaged frequency | Direct Floquet frequency |
|---|---:|---:|
| Transverse | 0.7138 | 0.7275 |
| Axial | 1.4277 | 1.5606 |

The agreement supports dynamic confinement. The finite discrepancies show that the leading high-frequency approximation cannot be presented as an exact nonlinear explanation.

### AC convergence and irreversibility

The GPU records indicate the following.

| Configuration | Time to 15× density |
|---|---:|
| B2, \(96^3\), FP64 | 7.4986 |
| B2, \(128^3\), FP32 potential | 7.4990 |
| B5, \(96^3\), FP64 | ≈7.565 |
| B5, \(128^3\), FP64 | 7.542 |

B2 and B5 use different quadrupole-frequency calibrations. Their agreement remains encouraging.

The tide-off experiments also show continued focusing beyond 30× density following removal at approximately 10×.

However, the B5 \(128^3\) result reports

\[
{\rm FWHM}(5\times)=4.922\,\Delta x,
\]

\[
{\rm FWHM}(15\times)=3.498\,\Delta x.
\]

The submitted six-cell resolution criterion is not satisfied for the flagship AC example.

The larger-box strengthening experiment also concerns a different \(M/M_c=0.98\) configuration and changes physical grid spacing. It cannot establish fixed-resolution box convergence for the \(0.99\) flagship case.

### The claimed 155× ionization suppression

`B4/round4_3d_reconciliation.md:46–58` compares a Born estimate of approximately 2.15 with

\[
\Gamma_{\rm eff}=
-\frac{\ln(0.902)}{7.50}\approx0.0138.
\]

The arithmetic is correct.

The 0.902 quantity is a moving-aperture mass fraction. The associated box still contains approximately 0.9212 of the original mass.

Aperture depletion is not a continuum ionization measurement. The rate comparison also uses a perturbative estimate in a strong-drive regime.

The exact 155× attribution should be removed. The broader hypothesis of substantial suppression of continuum loss remains worth investigating.

### Assessment

**The AC focusing observation deserves publication-quality follow-up.** It survives several independent numerical challenges and represents a significant improvement over Round 1.

The strongest defensible wording is that sufficiently strong oscillatory quadrupole driving produces pronounced self-focusing and continued growth following drive removal in the tested GPP configurations.

---

## B.3 FATAL — The 27/27 Keplerian unbinding claim is contradicted by the raw JSON

This is the clearest internal contradiction in the B-Main submission.

I directly recounted `B2/round4_gpu_results.json:3389–4479`.

| Run group | Total | Disruption label | Bound label | Final \(E_{\rm rem}>0\) | Collapse |
|---|---:|---:|---:|---:|---:|
| Circular | 18 | 15 | 3 | 16 | 0 |
| Eccentric | 6 | 4 | 2 | 4 | 0 |
| Kapitza-frequency cross-tests | 3 | 3 | 0 | 3 | 0 |
| **Total** | **27** | **22** | **5** | **23** | **0** |

The four negative-energy remnants are particularly damaging.

| Configuration | Final energy | Retained moving-core fraction |
|---|---:|---:|
| Circular, \(M/M_c=0.92,\ \Omega_{\rm tid}/\Omega_s=0.7,\ q_m=0.90\) | **−2.03266** | 0.9586 |
| Circular, same amplitude, \(q_m=0.99\) | **−2.10072** | 0.9675 |
| Eccentric, near-limit configuration, \(M/M_c=0.92\) | **−1.55292** | 0.8934 |
| Eccentric, near-limit configuration, \(M/M_c=0.98\) | **−1.26881** | 0.7621 |

A fifth case remains classified as bound despite a positive final energy of approximately +0.05999.

`round4_gpu_closure.py:437–443` only reclassifies runs previously marked as pending disruption. Its condition also includes an alternative low-box-mass test.

Consequently, the classification system does not implement a universal positive-remnant-energy criterion.

**The following statement may be retained:**

> None of the 27 tested Keplerian configurations triggered the collapse criterion. Twenty-two were classified as disrupted during the finite-time numerical protocol.

The following claims must be withdrawn:

- All 27 permanently unbind.
- All 27 have positive remnant energy.
- Physical Keplerian binaries universally cannot collapse.

B2's detailed table is more qualified than the synthesis. B2's concluding language, B4's reconciliation and the dossier subsequently overstate the results.

### The \(q_m<8/9\) argument

For the ideal circular tidal field, the second-order averaged potential is correctly calculated as

\[
V_{\rm eff,plane}
=
\left(-\frac14+\frac{9q_m}{32}\right)
\Omega_{\rm tid}^2(x^2+y^2).
\]

Its coefficient changes sign at \(q_m=8/9\).

As an independent check, the rotating-frame test-particle characteristic equation in units of orbital frequency is

\[
s^4+(2-q_m)s^2+(1+2q_m)(1-q_m)=0.
\]

The discriminant of the quadratic in \(s^2\) is

\[
q_m(9q_m-8).
\]

The distinguished value therefore has a genuine dynamical origin.

However, the sign of the external averaged potential cannot determine the fate of every nonlinear self-gravitating solution.

At fixed mass ratio, the binary separation can grow arbitrarily large and the forcing can become arbitrarily weak. An isolated stable star is recovered in that limit. The asserted universal disruption conclusion already fails this elementary limit.

The quarter-orbit argument for \(q_m>8/9\) likewise requires an independent amplitude assumption.

### Additional physical-realizability issue

For the three tuned circular cross-tests, I recovered approximate orbital separations

\[
a\simeq0.789,\ 0.938,\ 1.315
\]

in the numerical units, compared with a stellar rms radius near 0.775.

The quadrupole expansion requires a meaningful separation hierarchy. These values raise serious concerns about the physical correspondence between the imposed local tidal field and a realizable point-companion binary.

The mass-ratio constraint is necessary. It is insufficient by itself.

---

## B.4 Resolved positive-Laplacian compression and resonant threshold

This is one of the strongest numerical components of the dossier.

### Resolution ladder

| Grid | Static \(t_{5\times}\) | Resonant \(t_{5\times}\) |
|---|---:|---:|
| \(64^3\) | 3.13664 | 16.81992 |
| \(96^3\) | 3.12925 | 16.80533 |
| \(128^3\) | 3.12647 | 16.79905 |

The \(128^3\) records give

| Quantity | Static | Resonant |
|---|---:|---:|
| Single-cell mass fraction at 5× | 0.1717% | 0.1707% |
| Minimum FWHM | \(6.701\Delta x\) | \(6.715\Delta x\) |

B5 independently reports a static 5× onset at 3.110 with a 0.1678% cell fraction and \(6.759\Delta x\) width.

This is materially better evidence than the Round 1 terminal peak.

The 96³ removal experiment beginning near \(5.187\times\) progresses to approximately \(20.91\times\), with retained mass near 0.9998.

The numerical distinction between resolved early focusing and an unresolved final singular state should remain explicit. The removal run itself has only approximately five cells across the relevant early core.

### Resonant reduction

Both independent implementations reproduce the four endpoint classifications for

\[
\Omega_s\in[0.7503,0.7683],
\qquad
\Omega_r\in[0.3167,0.3349].
\]

The midpoint density ratio is

\[
\left(\frac{0.7593}{0.3258}\right)^2
=5.43156.
\]

Direct endpoint propagation gives

\[
\boxed{5.01926\leq R_\rho\leq5.88526}.
\]

The stated quadrature propagation gives approximately 0.32961.

**The arithmetic passes.**

The interpretation requires three qualifications.

- The ±0.33 value is an uncertainty propagation convention, without an established statistical confidence level.
- The interval assumes monotonic threshold behavior on the selected branches.
- The static and resonant drives employ different temporal protocols and observation durations, approximately six versus eight breathing periods.

A scoped statement of approximately fivefold density reduction is defensible for these simulations.

---

## B.5 Gaussian bifurcations and the 3D shear boundary

### Independent Gaussian reconstruction

I independently solved the local fold conditions and projected control-parameter derivatives.

| Geometric quantity | Independent result |
|---|---:|
| \(\eta_{\rm pinch}\) | **1.93190409** |
| \(\Omega_z\) at pinch | 1.44156213 |
| \(\eta_{\rm cusp}\) | **1.93590588** |
| \(\Omega_z\) at cusp | 1.46221160 |
| Reduced fourth-order coefficient | approximately **−62.69** |

These agree very well with B4's geometry.

### NEW COUNTEREXAMPLE B3 — B5's volume-zero interpretation fails

`B5/round4_phase1_report.md:51` lists

\[
d\ln V/ds=0
\]

at approximately 1.9319.

However, its own saved calculation near \(\eta=1.9319011\) gives approximately

\[
d\ln V/ds=+3.166606.
\]

The code at `round4_exact_static_and_bifurcation.py:428–438` applies Brent root finding across an apparent sign change.

The selected fold branch changes discontinuously.

At \(\eta=1.932\), I obtained three fold frequencies approximately

\[
1.438105,\quad1.444986,\quad1.456235.
\]

The agreement on the numerical location of the transition does not validate the statement that the selected volume derivative continuously crosses zero there.

B4's neck-pinch interpretation is better supported. The B5 table and claimed independent mechanistic confirmation require correction.

### Full 3D shear experiments

The raw endpoints support a switch in the tested protocol.

| \(\chi\) | Recorded behavior |
|---:|---|
| 4.00 | Strong disruption, final energy approximately +0.00204, approximately 99.89% escaped |
| 4.50 | Focusing to approximately 18.27–19.02× |

However, `B2/round4_refine.py:103–112` combines a fixed-axis prolate quadrupole with a fixed disk compression potential. It changes the driving amplitude when changing \(\chi\).

The experiment therefore samples a particular path through a multidimensional parameter space.

It does not establish a universal rotating-disk Roche boundary.

Even the rounded B5 amplitude values give

\[
(0.883/0.416)^2=4.5054.
\]

The careful interpretation is a transition near \(\chi=4\)–4.5 under the specified mass, orientation, ramp and amplitude-selection procedure.

---

## B.6 Exact hydrostatic conversion and astrophysical map

I independently integrated the first integral of the hydrostatic equation,

\[
(\phi')^2=
2[\phi+\chi(1-e^{-\phi})].
\]

This gives

\[
Q(\chi)=
\frac{2}{
\chi\displaystyle\int_0^\infty
\frac{e^{-\phi}\,d\phi}
{\sqrt{2[\phi+\chi(1-e^{-\phi})]}}
}.
\]

| Quantity | Independent result |
|---|---:|
| \(\chi(Q=1)\) | **2.916508** |
| \(\chi(Q=0.70)\) | **5.15183** |
| \(Q(4)\) | **0.81736433** |
| \(Q(4.5)\) | **0.75995993** |

This conversion is correct for the assumed hydrostatic model.

### NEW COUNTEREXAMPLE B4 — The astrophysical grid is miscounted and misidentified

`B4/round4_3d_reconciliation.py:126–159` constructs

```python
for lm in np.linspace(-20, -4, 65):
    for lfa in np.linspace(9, 17, 65):
```

That is

\[
65^2=\boxed{4225},
\]

rather than the advertised 4,745 points.

More importantly, the loop scans independent \(m_a\) and \(f_a\). It does not enforce the QCD axion relation.

The quoted 384 static and 10 resonant solar-core points are general ALP-grid counts. They cannot be reported as 394 QCD points.

### NEW COUNTEREXAMPLE B5 — The “zero QCD points in all disks” conclusion fails its own amplitude screen

Use the submitted QCD relation

\[
m_af_a=(75.5\,{\rm MeV})^2.
\]

At \(m_a=100\,\mu{\rm eV}\),

\[
f_a=5.70025\times10^{10}\ {\rm GeV},
\qquad
t_0\simeq37743.4\ {\rm s}.
\]

For the submitted \(10^6M_\odot,\ 10^3R_g,\ Q=0.70\) AGN configuration,

\[
\rho_{\rm mid}=2.53175\times10^{-4}\ {\rm g\,cm^{-3}}.
\]

Then

\[
\Omega_z t_0\simeq0.550>0.3258.
\]

This passes the submission's resonant amplitude threshold.

It does not demonstrate an astrophysically realized resonance. It establishes that the blanket zero-point conclusion cannot follow from the implemented screening calculation.

### Further astrophysical weaknesses

1. The `s_res.append` branch at lines 155–156 checks amplitude alone. It does not require adequate forcing duration or resonance frequency.
2. The spherical environments use \(\sqrt{4\pi G\rho}\) while also dividing the disk threshold by \(\sqrt3\). For an isotropic harmonic potential the individual-axis frequency is \(\sqrt{4\pi G\rho/3}\). The present conversion risks counting the isotropic enhancement twice.
3. The quoted \(2.96\times10^{-3}\ {\rm g\,cm^{-3}}\) stellar threshold consequently lacks a demonstrated three-dimensional calibration. A simple trace-matched conversion would instead give approximately \(8.88\times10^{-3}\ {\rm g\,cm^{-3}}\).
4. Applying the local compression result to real stellar encounters requires an exterior approach, tidal disruption and residence-time calculation.
5. The conclusion that every steady \(Q=1\) disk strips follows only if the current 3D boundary generalizes to those environments. That generalization is unproved.

### Literature

The corrected treatment of [Eby et al. 2017](https://arxiv.org/abs/1701.01476) is essential. Stellar encounters capable of inducing collapse have direct prior art.

The EFT correction based on [Braaten, Mohapatra & Zhang](https://arxiv.org/abs/1604.00669) is appropriate.

\[
v_3=\lambda_6-\frac{17}{8}\lambda_4^2
\]

gives the negative instanton coefficient \(-9/8\), with the cited chiral coefficient also negative.

The paper should additionally retain the distinctions from [Lai's tidal stabilization](https://arxiv.org/abs/astro-ph/9605095), [Glennon et al.'s soliton disruption](https://arxiv.org/abs/2205.10336), and [Chaika et al.'s baryonic-environment calculation](https://arxiv.org/abs/2612.02768).

### Track B-Main conclusion

The static full-PDE coefficient is the most convincing individual result across the three projects.

The AC focusing mechanism could become a second substantial result. The universal Keplerian conclusion and current astrophysical population map should be removed from the principal claim.

---

# Track B-Wild — Relativistic axion-plasma RSIT

**Score: 62/100 — Reject & Resubmit, with a credible path toward Physics of Plasmas.**

The rebuilt plasma study contains genuine nonlinear numerical phenomena. It continues to combine evidence obtained under distinct approximations more aggressively than the results justify.

## W.1 SC-KG energy conservation and compact support

I independently reran the CPU verifier's Maxwell–Klein–Gordon–fluid equations.

| Test | Result | Judgment |
|---|---:|---|
| Dipole, ppw 64, CFL 0.04 | \(7.5600847\times10^{-7}\) | Confirmed |
| Dipole, ppw 64, CFL 0.08 | \(3.01259\times10^{-6}\) | Consistent with second-order time error |
| Barrier, \(\alpha=5,\rho_{\cal D}=1.5\) | 0.0944% | Confirmed |
| Barrier, \(\alpha=16,\rho_{\cal D}=1.5\) | 0.2273% | Confirmed |
| Barrier, \(\alpha=36,\rho_{\cal D}=1.5\) | 0.5257% | Confirmed |

The energy bookkeeping is substantially improved.

I also directly confirmed the vanishing drive and coupling over the barrier.

\[
\max_{20\lambda\leq x\leq25\lambda}|D|=0,
\]

\[
\max_{20\lambda\leq x\leq25\lambda}|\kappa|=0.
\]

This holds for the tested \(\alpha_{\rm bar}=16,36\) configurations.

**The original Gaussian-tail objection is closed.**

The compact-support calculation at \(\alpha=36\) is particularly useful because the first, third and fifth harmonics all fall below the nominal linear cutoff \(6m_a\).

---

## W.2 Frequency-resolved transmission — Real effect, unstable quantitative percentages

The submission's most promising plasma observation is strong transmission through an overdense region without direct local forcing.

I accept the existence of substantial sub-cutoff transport in these calculations.

I do not accept the submitted universal percentage ranges.

### NEW COUNTEREXAMPLE W1 — SC-KG spectral fractions change substantially under refinement

I reran the independent SC-KG implementation at \(\alpha_{\rm bar}=36,\rho_{\cal D}=1.5\), holding the physical geometry and duration fixed.

| Points per wavelength | Conversion efficiency | Energy error | Hann broad fundamental, \(0.5–1.5\) | Hann narrow fundamental, \(1\pm0.05\) | Broad sub-cutoff* |
|---:|---:|---:|---:|---:|---:|
| 48 | 20.664% | 0.5257% | **29.14%** | 2.72% | 74.57% |
| 72 | 15.280% | 0.1567% | **19.82%** | 2.10% | 70.54% |
| 96 | 18.173% | 0.1098% | **20.23%** | 2.53% | 76.15% |

\*Using the verifier's wider lower-frequency convention.

The nominal 30% lower limit fails at the two finer grids.

Halving the CFL at ppw 48 also changes the broad fundamental fraction to approximately 33.55%.

At \(\alpha_{\rm bar}=16\), the conversion efficiency changes from approximately 17.85% to 22.20% between ppw 48 and 96.

These variations are scientifically material.

### NEW COUNTEREXAMPLE W2 — Broad fundamental-band power is not coherent line power

The original B3 record around `round4_fdtd_results.json:2845–2879` already contains approximately 29.77% in the broad fundamental band and only 2.78% in the narrow fundamental.

The difference is fundamental to the interpretation of axion-photon conversion.

A frequency interval from \(0.5m_a\) to \(1.5m_a\) includes a large amount of broadband power. A coherent drive-frequency transmission claim requires a narrower and explicitly justified measurement.

### Independent Poynting-flux diagnostic inside the barrier

I added in-memory probes and evaluated time-centered electromagnetic cross-spectra,

\[
P_{\rm net}(\omega)
=
\operatorname{Re}
[\widetilde E(\omega)\widetilde B^*(\omega)].
\]

The \(\alpha_{\rm bar}=36,\rho_{\cal D}=1.5,\mathrm{ppw}=96\) rerun gave approximately

| Probe location | Broad fundamental fraction | Narrow fundamental fraction | Sub-cutoff fraction |
|---|---:|---:|---:|
| \(22.5\lambda_a\), barrier interior | 50.2% | 3.35% | 74.5% |
| \(24.5\lambda_a\), near barrier exit | 33.3% | 13.45% | 76.4% |
| \(44\lambda_a\), exterior | 20.8% | 2.61% | 77.4% |

This is constructive evidence for genuine nonlinear transport below the unperturbed plasma cutoff.

It also shows considerable spectral redistribution with position.

The submitted electric-field FFT is insufficient to measure signed transmitted energy inside a region with reflected waves.

### Additional reporting inconsistencies

- The SC-KG 14.9–20.7% efficiency range belongs to selected \(\rho_{\cal D}=1.5\) cases.
- The approximately 59.5% broad fundamental fraction occurs in a different case with approximately 3.51% efficiency.
- An A1 driven Hann result near 38.15% is omitted from the dossier's narrower 48.9–55.3% characterization.
- The approximately 92.5% quantity includes frequencies below \(0.5m_a\). The corresponding restricted interval gives approximately 90.4%.

Every spectral percentage needs an explicit physical run, frequency interval, window function, measurement location and denominator.

---

## W.3 Hysteresis — The strongest B-Wild result

The independent confirmation of large history dependence is impressive.

At \(\alpha_{\rm bar}=16,\gamma_d=0.005,\rho_{\cal D}=0.50\), I inspected the 48-points-per-wavelength run and performed an additional 96-points-per-wavelength experiment.

### Fresh ppw 96, 200-cycle constant-drive test

| Cycle window | Pre-ignited branch flux | Initially screened branch flux |
|---|---:|---:|
| 0–50 | 253.58 | \(1.67\times10^{-10}\) |
| 50–100 | 126.12 | \(2.91\times10^{-10}\) |
| 100–150 | 128.33 | \(2.11\times10^{-10}\) |
| 150–200 | **153.82** | **\(2.10\times10^{-10}\)** |

The final-window contrast is approximately

\[
\boxed{7.34\times10^{11}}.
\]

An additional independent extension to 1,000 cycles retained approximately 157.27 on the upper branch and \(5.30\times10^{-10}\) on the lower branch.

This is strong evidence for persistent history dependence in the driven, frozen-density model.

The following corrections are necessary.

1. The lower-branch \(1.33\times10^{-9}\) value attributed to ppw 48 belongs to ppw 32. The ppw 48 final-window value is approximately \(5.30\times10^{-10}\).
2. With \(\tau=m_at\), 200 cycles correspond to \(400\pi\) dimensionless time units. For \(\gamma_d=0.005\), this is approximately 6.28 inverse-damping times.
3. A finite-time branch separation does not establish a rigorous asymptotic bifurcation theorem.
4. The hysteresis has not been established in the unified finite-energy, mobile-density, magnetized system.

The observation remains compelling after these qualifications.

---

## W.4 Mobile-density Boris/Rusanov magnetic unblocking

### Qualitative result

The available calculations support strong magnetic suppression of density rearrangement and recovery of O-mode transmission.

For B3 at \(\rho_{\cal D}=1.5\),

\[
S_O(0)\simeq0.28554,\qquad
S_O(1000)\simeq355.842,
\]

giving

\[
\frac{S_O(1000)}{S_O(0)}\simeq1246.
\]

This verifies the stated large enhancement for that particular discretization.

The intermediate-field conversion is also visible. At \(\tilde\omega_c=100\), B3 reports approximately \(S_X=40.49\) against \(S_O=7.91\).

The case \(\tilde\omega_c=20\) already has appreciable X-mode output. Treating it as simultaneously an endpoint of complete blockade and a sharp conversion boundary is overly rigid.

### NEW COUNTEREXAMPLE W3 — The 1.1% independent agreement compares different grids

The independent verifier computes a ppw 96 mobile-density solution and compares it against a ppw 48 frozen-density reference.

I recalculated the missing same-grid control.

| Resolution | Mobile-density \(S_O\) | Frozen-density \(S_O\) | Relative difference |
|---|---:|---:|---:|
| ppw 48 | 399.854 | 351.451 | **+13.77%** |
| ppw 96 | 347.425 | 339.851 | **+2.23%** |

The dossier's 1.1% figure arises from comparing 347.425 with 351.451.

It is numerically reproducible as a mixed-grid comparison. It cannot be presented as same-resolution agreement.

The unmagnetized mobile-density solver also changes from approximately \(2.10\times10^{-5}\) at ppw 48 to 0.015375 at ppw 96, a factor of approximately 732.

The qualitative blockade survives. Its exact magnitude is unresolved.

### RMS versus pointwise density perturbations

| Configuration | RMS density perturbation | Pointwise maximum |
|---|---:|---:|
| B3, zero field, \(\rho=1.5\) | 0.5399 | 20.63 |
| B3, field 1000, \(\rho=1.5\) | 0.00856 | 0.105 |
| A1, field 1000, ppw 96 | 0.00473 | 0.0878 |
| B3, field 1000, \(\rho=3.0\) | 0.01237 | 0.106 |

The pointwise disclosure is valuable.

The frozen-density approximation is supported considerably better in the strong-field cases. It still cannot be advertised as uniformly accurate at the 1% level.

At \(\rho_{\cal D}=3.0\), the mobile flux of approximately 622.44 remains 16.4% below the frozen reference of 744.73.

Furthermore,

\[
\frac{\tilde\omega_c}{\gamma_{\max}}
=
\frac{1000}{120.24}\simeq8.32.
\]

The purported \(10\gamma\) transition is a heuristic regime indicator. The sampled simulations do not establish a sharp universal threshold.

### NEW COUNTEREXAMPLE W4 — Both solvers share a vacuum-mask assumption

I found related reset logic in:

- `B3/round4_gates_bw2_bw6.py:371,483–504`
- `B1/bwild_verifier/phase2b_bw2_bw6_verify.py:277,351–375,402–404`

The codes can retain advected density in cells with zero initial background density while resetting momentum there.

This introduces a potential momentum sink shared by both implementations.

An independent test found a cell with approximately \(N=0.1174\) and reset longitudinal momentum. Changing only the momentum-validity mask in an in-memory strong-field test changed the ppw 96 flux from approximately 347.43 to 343.63 and the Hann broad fundamental fraction from 40.27% to 37.12%.

The discrepancy is limited in that particular test. Its effect in the strongly compressive weak-field cases remains undetermined.

### Gauss conservation

The strong-field discrete Gauss residuals are genuinely small, approximately \(10^{-14}\).

The independent zero-field ppw 96 run gives approximately \(7.55\times10^{-13}\), outside the narrow range advertised for the verifier.

Gauss-law preservation cannot diagnose momentum loss, energy dissipation, cold-fluid wave breaking or an incorrect fluid closure.

The verifier's reported mobile-fluid energy errors of approximately 7.2% and 3.63% in its refinement control deserve substantially more attention.

---

## W.5 BW-G4 — The convergence disclosure remains insufficient

The submission deserves credit for acknowledging:

- The original undamped non-convergence.
- The introduced damping.
- The absence of an internal ppw 256 calculation.
- Approximately 6.14% flux spread.
- Large sub-window spectral fluctuations.
- Sensitivity to the inner-boundary treatment.

I performed the missing ppw 256 tests.

| Case | ppw | Flux | Narrow fundamental | Reported continuum statistic |
|---|---:|---:|---:|---:|
| \(\alpha_{\max}=125,\rho=1.0\) | 256 | 22,190.03 | 16.91% | 80.17% |
| \(\alpha_{\max}=27,\rho=1.2\) | 256 | 919.04 | 4.85% | 91.78% |

The first case has substantial time-window variation, approximately 10.94–21.49% in the narrow fundamental.

This supports appreciable spectral redistribution. It does not establish a universal turbulent continuum.

### NEW COUNTEREXAMPLE W5 — The reflecting-wall experiment is confounded

`B1/bwild_verifier/phase2_crosscheck_b3.py:575–608,631–650` changes more than the inner boundary.

The reflecting case translates the density profile and removes the original inner source taper.

I repeated the reflecting calculation while holding the original density and drive profiles fixed.

| Resolution | Original open boundary | Reflecting boundary, identical profiles |
|---|---:|---:|
| ppw 64 | 16.86% | 15.73% |
| ppw 96 | 14.87% | 14.00% |
| ppw 128 | 16.30% | 14.35% |

These are narrow fundamental fractions.

The reported 68–76% line-dominated transition does not appear in this controlled comparison.

The original experiment demonstrates sensitivity to a combined geometry/source/boundary change. It cannot attribute the effect specifically to reflection.

**BW-G4 should remain open.**

---

## W.6 The \(L_p^{-0.805}\) decay law

I independently fitted the stored scale-length sequence and reran the \(L_p/\lambda_a=100\) case missing from the independent verifier's original three-point comparison.

| Regime | Fitted exponent | Fresh \(L_p=100\) enhancement |
|---|---:|---:|
| \(\rho_{\cal D}=1,\gamma_d=0\) | **−0.805036** | **1.897365** |
| \(\rho_{\cal D}=1,\gamma_d=0.01\) | **−0.998654** | **0.907837** |

These calculations pass.

However, the reported \(\rho_{\cal D}=1.5\) sequences yield different exponents, approximately −0.736 and −0.835.

The fitted enhancement is normalized to a linear WKB reference that grows with scale length. A declining enhancement ratio does not necessarily imply declining absolute flux.

The appropriate result is an empirical four-point scaling over the simulated range. Its extrapolation to magnetospheric scales is unsupported.

The original miniature-box extrapolation is correctly abandoned.

---

## W.7 Magnetization–Fresnel invariant and physical realizability

I independently checked the dimensional algebra and numerical coefficient.

With the report's specific diameter-based convention,

\[
N_F=\frac{W_\perp^2}{\lambda L_{\rm bar}},
\]

\[
\boxed{
\tilde\omega_c\sqrt{N_F}
=
93.3729
\left(\frac B{10\,{\rm T}}\right)
\left(\frac{W_\perp}{10\,{\rm cm}}\right)
\sqrt{\frac{\lambda}{L_{\rm bar}}}.
}
\]

This is correct.

| Configuration | \(N_F\) | \(\tilde\omega_c/\gamma\) | Assessment |
|---|---:|---:|---|
| 1 THz, 10 T | 300.2 in the addendum geometry | 0.056 | Weakly magnetized |
| 10 GHz, 20 T | 14.825 | 11.197 | Potentially interesting |
| 30 GHz, 45 T | 5.123 | 11.997 | Marginal diffraction regime |

The proposed microwave implementations involve assumed Lorentz factors, modest overdensity and intensities of approximately \(9.5\times10^9\) and \(4.4\times10^{10}\ {\rm W\,cm^{-2}}\).

They have not been shown to reproduce the \(\alpha_{\rm bar}=16\) numerical regime.

The use of full bore diameter as the illuminated aperture also represents an optimistic geometrical assumption. A real transverse-propagation configuration requires an aperture, magnetic-field uniformity, plasma preparation and field-access model.

### NEW COUNTEREXAMPLE W6 — A factor-of-\(2\pi\) magnetar timing error

`B1/round4_regime_calc.py:186–188` calculates

```python
omega_a_s_inv = m_a_eV / HBAR_S_EV
N_cycles_RICS = omega_a_s_inv / Gamma_RICS_s_inv
```

This produces angular phase in radians.

The number of complete oscillation cycles is

\[
N_{\rm cyc}=\frac{\omega_a}{2\pi\Gamma_{\rm RICS}}.
\]

For \(f_a\simeq604.5\) MHz and a 2 ns scattering time,

\[
N_{\rm cyc}=604.5\times10^6(2\times10^{-9})
\simeq1.209.
\]

The reported 7.6 cycles are off by \(2\pi\).

The correction strengthens the concern about rapid plasma response. A scattering-time estimate alone still does not establish the full pair-avalanche shorting time.

The oblique-angle criterion in `round4_addendum_calc.py:98–103` is also a heuristic prescription. Its apparent precision exceeds the available oblique-plasma calculations.

---

## W.8 Priority and literature

The rebuilt study substantially improves the literature treatment.

- [Tushentsov et al.](https://arxiv.org/abs/physics/0010058) directly studied electromagnetic penetration in relativistically self-induced transparency.
- [Siminos et al.](https://arxiv.org/abs/1209.3322) established important density, heating and transparency effects.
- [Caputo et al.](https://arxiv.org/abs/2311.14795) address axion-cloud-driven pulsar electrodynamics.
- [Terças, Mendonça & Bingham](https://arxiv.org/abs/2502.12983) address resonant axion-plasmon conversion.
- [Tolman](https://arxiv.org/abs/2609.28704) provides directly relevant plasma-instability and spectral-splitting prior art.

I also identified an important additional reference.

**[A. E. Kaplan, 2010 — Optical Multi-hysteresises and “Rogue Waves” in Nonlinear Plasma](https://arxiv.org/abs/1003.2837).**

This work already addresses strong nonlinear plasma transmission and multihysteresis. Its externally illuminated geometry differs from the internally driven compact-support system studied here.

A defensible novelty claim should concentrate on the internal source geometry, finite-energy coupling, strong-field mobile-density response and their quantitative interaction.

Generic relativistic plasma hysteresis is established prior art.

---

# 4. Final verdict on “Solid Big Result” readiness

## 4.1 What I would permit the authors to claim today

| Track | Defensible scientific result | Claim that must be removed |
|---|---|---|
| **B-Main** | Positive ansatz-free quadratic static tidal response with independently reproduced \(c_{\rm rms}\simeq6.13214\), strong AC-induced focusing and a protocol-dependent approximately fivefold resonant reduction | Complete tidal dichotomy, all Keplerian binaries unbind, universal shear boundary, exact 155× ionization suppression |
| **A** | Conditional single-image non-monotonicity diagnostic, differentiation-free inverse relations, corrected radial-fold ordering and transparent circular-source susceptibility | Certified image count from Area Closure, unconditional Gaia exclusions, universal 0.5021 confusion floor, inclusive grazing boundary |
| **B-Wild** | Compact-support nonlinear sub-cutoff transport, long-lived history-dependent transmission and strong magnetic recovery in simplified plasma models | Universal fundamental percentages, 1.1% resolved agreement, exclusive boundary-condition explanation, established magnetar or laboratory realization |

## 4.2 Minimal remaining work for a credible submission

### Priority 1 — B-Main

**Recommended first manuscript.**

I would concentrate the paper around the static full-PDE response and controlled nonlinear dynamical experiments.

Required revisions:

1. State the static result as a local perturbative calculation with explicit functional assumptions and numerical convergence.
2. Correct the 27-run classification throughout the dossier and reports.
3. Establish AC focusing at a resolution satisfying the authors' own six-cell criterion at the principal onset.
4. Perform matched-resolution box-size, taper and phase controls.
5. Establish the Kapitza mechanism through controlled frequency scaling and direct effective-potential comparisons.
6. Correct the Gaussian branch-selection interpretation and restrict the 3D shear result to the actual numerical protocol.
7. Remove or separately rebuild the astrophysical population map.

**Potential publication:** a substantial PRD paper, with JCAP also reasonable if the astrophysical application survives.

The theoretical coefficient already constitutes a serious result worthy of manuscript preparation.

### Priority 2 — Track A

I recommend separating the theoretical paper from the observational exclusion analysis.

For the theory manuscript:

1. Make Area Closure a necessary consistency condition.
2. Include the three-image counterexample and specify independent branch-identification requirements.
3. Repair Theorem 3 at grazing occultation.
4. Explicitly require generic folds.
5. Restrict the numerical confusion floor and spline-accuracy statements to demonstrated domains.

For the Gaia manuscript:

1. Seed all newly identified solution branches, including the broad alternative parallax and blend configurations.
2. Perform bidirectional continuation across radius and preserve distinct local minima.
3. Solve the harmonic-amplitude-constrained flux problem correctly.
4. Save the full parameter vectors for every profile point.
5. Calibrate confidence coverage under each candidate family and radius.
6. Confront observationally plausible blending, variability and alternative trajectory models.
7. Incorporate real epoch astrometry before making joint observational diagnostic claims.

**Potential publication:** MNRAS or PRD for the mathematical diagnostic. The current observational exclusion table is unsuitable for publication.

The necessary observational work exceeds final polishing.

### Priority 3 — B-Wild

The clearest paper would investigate nonlinear transmission and hysteresis in internally driven overdense plasma.

Required revisions:

1. Establish matched-grid spectral convergence for the compact-support SC-KG barrier.
2. Report frequency-resolved signed Poynting flux at multiple locations.
3. Separate coherent fundamental transmission from broad fundamental-band power.
4. Correct the shared vacuum-mask treatment and audit mobile-fluid momentum and energy conservation.
5. Repeat hysteresis under mobile-density strong-field conditions.
6. Factor the boundary, source taper and density translation into separate controlled experiments.
7. Present laboratory and magnetospheric estimates as conditional applications.

**Potential publication:** Physics of Plasmas or PRE after substantial numerical revision.

A stronger axion-astrophysics submission would additionally require coupling the finite-energy KG and mobile-density models, followed by kinetic and oblique-propagation checks.

---

## 4.3 Final scientific ranking

| Criterion | A | B-Main | B-Wild |
|---|---|---|---|
| Core mathematical reliability | Strong, conditional | **Very strong perturbative evidence** | Moderate |
| Independent numerical reproducibility | Mixed | **Strong for selected results** | Improving |
| Headline withstands adversarial attack | No | Partially | Partially |
| Present astrophysical interpretation | Weak | Weak | Very weak |
| Potential significance after repair | High | **Very high** | Moderate–high |
| Remaining work | Major observational rebuild | Targeted theoretical and numerical revision | Major numerical and model integration |
| **Final score** | **70** | **76** | **62** |

## Final referee recommendation

**If the research team can pursue only one result immediately, I would now choose Track B-Main.**

The independently reproduced coefficient

\[
\boxed{c_{\rm exact,rms}=6.1321442}
\]

is the strongest quantitative achievement in this submission. The accompanying AC focusing phenomenon is sufficiently interesting to justify a serious investigation of dynamic confinement and collapse.

Track A remains intellectually valuable. Its most interesting new contribution may ultimately concern the limits of unresolved microlensing identifiability. The newly constructed three-image solution makes that question considerably more interesting. Its current Gaia exclusion claims must be withdrawn.

B-Wild has progressed from an unreliable astrophysical extrapolation into a credible nonlinear plasma research program. The compact-support transmission and persistent hysteresis deserve continued work.

**My Round 2 conclusion is that the team has produced three credible research directions, several substantial numerical findings, and one particularly strong theoretical coefficient. It has not yet established three submission-ready major discoveries.**