# Final independent referee report — Legacy All-3 R8/R8/R7

**Verdict — The A-I mathematical blocker is closed. B-Main’s equilibrium calculations reproduce. B-Wild’s conservation analysis is substantially improved. However, the submitted package still fails unconditional sign-off.**

I found two surviving Major defects and two narrow numerical reporting defects.

## 1. Executive scoreboard

| Manuscript | Prior R5 | Final score | Δ | Publication decision | Target journal |
|---|---:|---:|---:|---|---|
| **Paper A-I** | 90 | **96 / 100** | +6 | **Minor Revision** | MNRAS / PRD |
| **Track B-Main** | 92 | **94 / 100** | +2 | **Minor Revision** | PRD |
| **Track B-Wild** | 80 | **89 / 100** | +9 | **Major Revision** | Physics of Plasmas / PRE |

The unified dossier receives a separate **Major Revision** for its failed semantic synchronization guarantee.

All scores reflect the submitted evidence, with zero credit for prospective corrections.

**Audit conditions:** Strictly read-only, designated `.venv-astro` interpreter, all four requested thread limits set to two, zero GPU use. The largest measured Python working set was 1.509 GB. All submission hashes were rechecked after testing.

---

## 2. Paper A-I — 96/100

[Manuscript](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/round8_closeout/round8_ai_manuscript_closeout.md) · [Verification code](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/round8_closeout/round8_ai_verify.py)

| R5 item | Final verdict | Independent finding |
|---|---|---|
| **A8 — Blocker** | **CLOSED** | Four-regime classification survives analytical and numerical attacks. |
| **A10 — Minor** | **CLOSED** | Hybrid quadrature and genuine dual-branch refinement reproduce. |
| **A18 — Minor** | **CLOSED** | Fixed-shape restriction and varying-shape counterexample are correct. |
| **A20 — Minor** | **PARTIALLY CLOSED** | The theorem and five-decimal minima survive. Claimed global numerical maxima remain inaccurate. |
| **A11 — Minor** | **CLOSED** | All sixteen numerical infima reproduce at published precision. |
| **A4** | **CLOSED** | Endpoint identity and historical attribution verified. |

### A8 — Proposition 2A survives

The central-convergence formula is correct:

\[
\kappa(0)=\frac{6}{\xi^2(12+\delta^2)}.
\]

Strict decrease of \(u'\) inside the cavity establishes \(u'(i)<u'(0^+)=0\) at the origin-critical boundary. Together with the strictly increasing inner-edge minimum as a function of thickness, this proves

\[
0<\delta_0(\xi)<\delta_{\rm crit}(\xi)<2
\]

throughout the stated intermediate interval.

My independent high-precision reconstruction gives:

| Test | Recomputed result |
|---|---|
| \(\xi=2/3,\delta=1/2\) | Zero cavity roots, one wall root at \(0.734365990065655\) |
| \(\delta_0(2/3)\) | \(1.224744871391589\) |
| \(\delta_{\rm crit}(2/3)\) | \(1.749651543437097\) |
| Origin-critical boundary | One positive wall root at \(0.611292259130352\) |
| \(\xi=2/3,\delta=1.50\) | Two simple roots at \(0.110154263490015,\ 0.436028368840388\) |
| Tangential–radial degeneracy at \(\delta=0.5\) | \(\xi_{\rm deg}=0.851215565147118\) |

**Additional adversarial test.** I independently located a distinct caustic-coincidence configuration at

\[
\delta=0.5,\qquad \xi=0.812036345304004,
\]

where the two critical radii give

\[
u(x_1)=+0.0818289012667463,\qquad
u(x_2)=-0.0818289012667463.
\]

The repaired isolation condition correctly excludes this configuration from the generic isolated-fold interpretation.

I also independently checked the 1,200 sampled shells, including tangential eigenvalues and caustic separation, which the submitted randomized test only partially checks. No classification failure emerged.

**The original mathematical blocker is genuinely resolved.**

### A10, A18, A11 and A4

All six author verification modules were freshly replayed. Every substantive numerical result matched the archive.

- **A10:** Both seeded samples use 4,955 ordinary and 5,045 composite-limb evaluations. Independently varying the two quadrature orders affects precisely the intended three probes each. The maximum refinement discrepancies reproduce as \(6.39\times10^{-14}\) and \(3.41\times10^{-15}\).
- **A18:** Independent integration gives the fixed-shape coefficient \(0.1373450121\) and varying-shape limit \(0.1525519527\).
- **A11:** All sixteen reported infima reproduce. The \(2.08\times10^{-13}\) boundary-stop margin is appropriately disclosed.
- **A4:** The zero-shift identity is correctly attributed to [Mao & Witt (1998), equations 14–15](https://arxiv.org/pdf/astro-ph/9804045#page=5).

One negligible implementation qualification remains for A10. The exact-limb shortcut actually uses \(|u/\rho_*-1|\le10^{-14}\). None of the seeded samples falls inside that tolerance.

### A20 — Surviving Minor

Equation (8) now correctly specifies the global Hessian operator norm. Independent continuous-domain optimization confirms the reported minima to five decimals.

| Quantity | Submitted | Independent result |
|---|---:|---:|
| Minimum convergence | 0.11872 | 0.1187165341 |
| Minimum Jacobian determinant | 0.16720 | 0.1672034873 |
| Hessian operator norm | 0.12928 | **At least 0.1292982414** |
| Maximum \(|\delta\kappa|\) | 0.00041443 | **At least 0.0086492104** |

At the explicit interior point \((0.95669272,0.50898055)\), independent 55-digit differentiation confirms the last two discrepancies.

The [implementation, lines 862–877](D:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/round8_closeout/round8_ai_verify.py#L862) estimates the Hessian maximum on a finite polar grid and measures the perturbation amplitude along one particular circle. The manuscript presents both as global extrema.

The positivity and image-invariance conclusions survive. Correct the numerical labels and extrema.

**Decision — Minor Revision.**

---

## 3. Track B-Main — 94/100

[Closeout report](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round8_closeout/round8_bmain_closeout_report.md) · [CPU implementation](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round8_closeout/round8_bmain_cpu_polish.py)

| R5 item | Final verdict | Independent finding |
|---|---|---|
| **B13 — Equilibrium labels** | **CLOSED** | Archived failures correctly disclosed. Fresh equilibria reproduce. |
| **B13 — Decimal precision** | **PARTIALLY CLOSED** | Exact-zero wording withdrawn. Two claimed timing upper bounds round downward. |
| **B16 — Minor** | **CLOSED** | Both propagated intervals and finite-window qualifications verified. |
| **B8 — Minor** | **CLOSED** | Corrected provenance agrees with the original R5 archive. |
| **R7 preservation** | **CLOSED** | All three full hashes match. |

### B13 — Fresh CPU equilibrium verification

I reran all three equilibrium calculations and separately reconstructed the \(96^3\) full-grid residual.

| Grid | \(r_{\rm even}\) | \(r_{\rm full}\) | Virial |
|---|---:|---:|---:|
| \(96^3\) HE(\(I_{\rm cube}\)) | \(3.2682\times10^{-13}\) | \(1.0541\times10^{-11}\) | \(-2.693296\times10^{-3}\) |
| \(160^3\), ordinary | \(4.5253\times10^{-13}\) | \(4.8940\times10^{-12}\) | \(+8.044953\times10^{-6}\) |
| \(160^3\), stretched | \(4.7942\times10^{-13}\) | \(4.8965\times10^{-12}\) | \(+8.044953\times10^{-6}\) |

The independently replayed field difference is

\[
\boxed{\max|\psi_{\rm stretched}-\psi_{\rm ordinary}|
=5.7731597281\times10^{-13}.}
\]

The archived \(96^3\) residual \(2.00501208\times10^{-10}\) and stretched \(160^3\) residual \(7.88773379\times10^{-10}\) are correctly relabelled.

This establishes excellent agreement between the two tested initializations. Global mathematical uniqueness remains outside that experiment.

### Surviving Minor — Incorrect strict rounding bounds

The [precision calculation, lines 743–758](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round8_closeout/round8_bmain_cpu_polish.py#L743), rounds upper bounds to nearest decimal.

For an archived crossing time \(T\), the worst-case relative rounding discrepancy has supremum

\[
100\frac{10^{-5}}{T-5\times10^{-6}}\%.
\]

| Quantity | Claimed upper bound | Actual supremum | Safe displayed bound |
|---|---:|---:|---:|
| Static timing | 0.00064% | 0.0006412250% | **0.00065%** |
| AC timing | 0.00057% | 0.0005744898% | **0.00058%** |
| AC FWHM | 0.0159% | 0.01590457% | **0.0160%** |

For example, \(1.55951500001\) and \(1.55952499999\) both round to \(1.55952\), yet differ by \(0.0006412237\%\).

The absolute rounding bounds are valid. The strict relative inequalities require outward rounding.

A further minor wording correction concerns the odd residual. Individual-axis reflection checks give approximately \(6.083\times10^{-12}\) on **each** coordinate axis. The report attributes the effect exclusively to one \(x=-L/2\) plane.

### B16 and B8

I reconstructed all 48 archived classifications, including the 25 positive outcomes.

- Static and AC6 Madelung–VGF intervals both equal \([-0.0020,0.0000]\).
- Both midpoint differences equal \(-0.0010\).
- The \(15\times\) stopping condition and \(5\times\) width range of 4.058–4.327 cells are correctly distinguished.
- The original R5 archive confirms \([0.2938,0.2984]\) at \(64^3\). The corrected note has `stale_0p2937_present_in_r8_note = False`.

**Decision — Minor Revision.** The remaining precision defect has no material effect on the physical conclusions.

---

## 4. Track B-Wild — 89/100

[Closeout report](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round7_bwild_closeout/round7_bwild_report.md) · [Solver implementation](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round7_bwild_closeout/round7_bwild_final.py)

| R5 item | Final verdict |
|---|---|
| **W8-D — Major** | **CLOSED** |
| **W8-A — Major** | **CLOSED** |
| **W8-B — Major** | **CLOSED** |
| **W8-C — Major** | **PARTIALLY CLOSED — Major survives** |
| **W10 — Major** | **CLOSED within the stated qualitative scope** |
| **W9 — Minor** | **CLOSED** |
| **W11 — Minor** | **CLOSED** |

### W8-D — Coupled momentum conservation

Both continuum formulations are correct. In particular,

\[
\kappa\pi B_y-\kappa E_z\partial_\xi a
=
\partial_\tau(\kappa aB_y)
-\partial_\xi(\kappa aE_z)
+(\partial_\xi\kappa)aE_z.
\]

This establishes the canonical momentum correction, associated stress and explicit spatial-inhomogeneity force. The driven-source sign \(-S_{z,\rm ext}B_y\) is also correct.

Fresh numerical replays give:

| Smooth coupled test | Form 1 | Form 2 |
|---|---:|---:|
| 48 ppw | \(2.704\times10^{-4}\) | \(1.971\times10^{-3}\) |
| 96 ppw | \(6.861\times10^{-5}\) | \(4.927\times10^{-4}\) |
| 128 ppw | \(3.869\times10^{-5}\) | \(2.770\times10^{-4}\) |
| Fine-grid order | **1.99134** | **2.00138** |

The driven residual at 96 ppw falls from \(0.09095\) to \(7.1793\times10^{-5}\) upon including the external source.

All **18/18** historical pre-ignited and screened hysteresis records contain `conservation = null`, as disclosed.

### W8-A/B — Stability and transient

The repaired proof is valid for isolated Rusanov advection. Nonnegative weights, positive one-homogeneity, subadditivity and the conservative column-sum identity establish the stated inequality with boundary fluxes.

The invalid row-sum argument is explicitly withdrawn.

| CFL | Fresh cycle-13 energy residual |
|---:|---:|
| 0.2500 | **+0.74012762%** |
| 0.1250 | +0.37417142% |
| 0.0625 | +0.18795276% |

The observed temporal orders are \(0.9841\) and \(0.9933\). The 40-cycle replay returns \(-0.0702624\%\).

The restricted stability claims survive. No full-system monotone-energy theorem follows.

### W8-C — Remaining Major

**The telescoping decomposition is correct. Its specific diffusion attribution is overstated.**

I reran all five instrumented configurations. Every archived conservation and decomposition field reproduced exactly. The worst telescoping discrepancy is \(2.88658\times10^{-15}\).

For the flagship 48-ppw unmagnetized run:

| Channel | Recomputed contribution |
|---|---:|
| Rusanov advection | −48.344074% |
| Electrostatic exchange | −23.374097% |
| Transverse EM–fluid exchange | +0.072297% |
| KG coupling | −0.025336% |
| **Total** | **−71.671209%** |

However, [solver line 733](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round7_bwild_closeout/round7_bwild_final.py#L733) accumulates the complete electrostatic field-energy change plus longitudinal Boris work.

I independently instrumented that channel in memory, separating the centered and diffusive components of \(F_N\) using the exact midpoint field-energy identity.

| Electrostatic component | Percentage of initial energy |
|---|---:|
| Rusanov density-diffusion work | **−25.448963%** |
| Centered-current field work | +25.449354% |
| Longitudinal Boris work | −23.374488% |
| **Net electrostatic channel** | **−23.374097%** |

Thus the centered-current/Boris mismatch contributes **+2.074866 percentage points**.

The diffusion mechanism is quantitatively important. The dossier’s identification of the entire −23.374% channel with diffusion is nevertheless false. The proposed sign-definite diffusion expression also lacks the necessary qualifications for nonuniform background density and variable face speeds.

Additionally, [the W8-C gate](D:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round7_bwild_closeout/round7_bwild_final.py#L1086) tests an absolute fraction of initial energy while declaring a signed share of total deficit. A positive electrostatic contribution can pass that gate.

**Required correction:** Preserve the verified four-channel accounting, separately report the diffusive work and remaining exchange mismatch, and correct the gate’s denominator and sign.

### W10 — High-resolution ladder

I freshly reran both field configurations at all four requested fixed-CFL resolutions, through 140 cycles.

| ppw | \(\eta_O(0)\) | \(\eta_O(1000)\) | Enhancement |
|---:|---:|---:|---:|
| 96 | 0.045353% | 17.456181% | 384.898× |
| 128 | 0.060633% | 18.111784% | 298.709× |
| 144 | 0.078038% | 18.387279% | 235.618× |
| 192 | 0.108563% | 23.438576% | **215.898×** |

The recomputed decline is **43.907698%**. At 192 ppw, the strong-field and weak-field signed energy residuals are respectively −1.44254% and −63.40068%.

The manuscript correctly withdraws the grid-independent numerical floor. The remaining \(>200\times\) statement is defensible strictly as a description of the tested sample. The numerical gates still impose that sample threshold.

### W9 and W11

Both corrections survive archival reconstruction.

- **W9:** The strong-field final-window range is 102.76535–132.24580. The earlier 96-ppw window reaches 237.92351. Euler contrasts of 14.32735 and 23.27379 support qualitative agreement only.
- **W11:** Independent reconstruction gives tapered plasma overlaps of 68.039738%, 68.054916% and 68.062491%. The zero-overlap conclusion is correctly restricted to the vacuum-buffered slab.

**Decision — Major Revision**, confined principally to the W8-C mechanistic interpretation.

---

## 5. Dossier integrity and independent negative controls

[Manifest](D:/AIForMath/projects/astro-new-physics/synthesis/LEGACY_ALL3_FINAL_R8_MANIFEST.json) · [Dossier](D:/AIForMath/projects/astro-new-physics/synthesis/LEGACY_ALL3_FINAL_R8_DOSSIER.md) · [Builder](D:/AIForMath/projects/astro-new-physics/synthesis/build_legacy_all3_r8_dossier.py)

| R5 engineering item | Result |
|---|---|
| §5.1 — User-designated full SHA-256 receipts | **12/12 PASS** |
| §5.1 — Preserved prior-round receipts | **9/9 PASS** |
| R5 referee baseline receipt | **PASS** |
| Historical B-Wild R5 preservation | **7/7 PASS** |
| Strict UTF-8 JSON, finite values, duplicate-key rejection | **7/7 PASS** |
| Reconstructed reports, dossier and manifest | **5/5 byte-identical** |
| Applicable banned-phrase scans | **Zero hits** |
| Builder’s six built-in negative controls | **6/6 PASS** |
| §5.2 — Independent semantic negative controls | **FAIL — Major** |
| §5.3 — Predetermined internal score increments | **CLOSED** |

All receipt comparisons used complete 64-character digests. The linked manifest contains the full artifact ledger. Its independently verified SHA-256 is:

```text
08111ce4d3aea201cca324c28d07ca54480c414f4b9baf098346e6956cbf14ab
```

### §5.2 — Independent negative-control failure

I executed the builder’s pure renderer against deep-copied JSON inputs, keeping receipts and timestamp fixed to isolate scientific rendering.

| Independent mutation | Overall gate | Rendered dossier |
|---|---|---|
| L1 — Introduce 101 global-minimum violations | PASS | Unchanged |
| L1 — Remove dual-branch probe evidence | PASS | Unchanged |
| L2 — Introduce a 99% actual paired timing shift | PASS | Unchanged |
| L2 — Invalidate B16 interval and change stopping markers | PASS | Unchanged |
| L3 — Remove W9 rows and reverse null disclosure | PASS | Unchanged |
| L3 — Collapse the underlying 192-ppw ratio to 1 | PASS | Unchanged |
| L3 — Change the measured fine-grid momentum residual to 0.88 | PASS | Unchanged |

**All seven simultaneous mutations also retained `overall_ok = True`.** The rendered dossier retained its original full digest:

```text
04ef765b24c93f1a3f32533277b37895badcdb4cdfca1092f8a549b77bc15ba7
```

The central implementation problem is visible in [builder lines 125–203](D:/AIForMath/projects/astro-new-physics/synthesis/build_legacy_all3_r8_dossier.py#L125). Several decisions rely on cached summaries, and B16 and W9 evidence is effectively ignored.

The built-in P3 probe changes a rounding allowance. Changing the actual paired measurements produces a different outcome. The B-Main report correctly switches to failure while the unified dossier continues to declare closure.

I also repeated a combined mutation with the B-Wild gates recomputed. The dossier can still remain byte-identical.

**The universal data-driven synchronization guarantee is decisively falsified.** Cryptographic integrity remains intact.

---

## 6. Consolidated surviving defects

| Severity | Manuscript | Remaining defect |
|---|---|---|
| **Major** | B-Wild | W8-C conflates net electrostatic exchange with isolated density-diffusion work. Its gate tests the wrong quantity. |
| **Major** | Unified dossier | Builder preserves stale scientific conclusions under independent input mutations. |
| **Minor** | A-I | A20 numerical global Hessian and density-perturbation extrema are incorrectly reported. |
| **Minor** | B-Main | B13 strict decimal bounds round downward. Boundary-plane attribution also needs clarification. |

**Surviving mathematical blockers: zero.**

## 7. Final submission readiness

| Priority | Manuscript | Sign-off |
|---|---|---|
| 1 | **Paper A-I — 96** | Ready after localized A20 numerical disclosure corrections. |
| 2 | **B-Main — 94** | Ready after outward rounding and the minor residual-description correction. |
| 3 | **B-Wild — 89** | Withhold submission pending correction of W8-C attribution. |
| — | **Unified dossier** | Withhold engineering sign-off pending evidence-level synchronization checks. |

The strongest outcome of this round is the successful repair of Proposition 2A. The strongest new adverse finding is the independently measured separation of electrostatic diffusion from the remaining Boris/current exchange.

**Final referee determination — All three manuscripts retain publishable scientific contributions. None earns unconditional acceptance in the exact submitted package.**