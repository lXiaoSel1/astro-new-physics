# Independent Referee Report — Topic N3, Round 1

**Manuscript:** *Multi-Wavelength Astrophysical & White-Dwarf Survival Constraints on Axion Quark Nuggets and Penetrating Macroscopic Dark Matter*

**Submission examined:** Wave-2D reconciled dossier, SHA-256 `21e7eb2f3245ae01a15fdcbef507435151eff2ef4ef60fbacc2d840eafe6153f`

**Recommendation: REJECT & RESUBMIT**

**Independent score: 41/100**

| Evaluation dimension | Score | Principal reason |
|---|---:|---|
| Physics and microphysics | **10/25** | Substantial numerical work, undermined by an incorrect Mie coefficient, uncontrolled capture physics, and an overgeneralized WD theorem |
| Real-data and observational reach | **13/25** | Genuine catalog ingestion and valuable sample construction, with serious deficiencies in the observational likelihoods |
| Statistical calibration and verification | **7/25** | Reproducible simulations, demonstrably invalid claims of general frequentist coverage |
| Priority, honesty and reproducibility | **11/25** | Strong artifact preservation, compromised by incomplete dependencies, numerical misrepresentation and inaccurate literature comparisons |
| **Total** | **41/100** | **Zero future credit** |

## 1. Executive assessment

The submission contains useful scientific work. In particular, the spectral normalization calculations, independent catalog cross-matching, foreground sensitivity analysis, and numerical exploration of WD penetration deserve preservation.

However, **I would reject the manuscript in its current form at PRD, JCAP and ApJ.** Several central conclusions fail under direct counterexamples that require neither new astronomical observations nor speculative alternative theories.

The most damaging findings are:

1. The advertised Leo T 95% confidence procedure achieves **58.67% coverage** in my combined 1,200-realization fixed-nuisance experiment.
2. Eight of the sixteen headline Wu jackknife calibration cells evaluate a different upper-limit formula from the published estimator.
3. The two purportedly independent FS22 implementations share a magnetic-mode sign error.
4. The eROSITA Leo T limit treats an absence of cataloged sources as the basis for an extended-emission constraint without establishing the required photon likelihood.
5. The claimed exact **560-fold O/Ne bias is an input assumption**.
6. The nominal \(1.05\,M_\odot\) WD used for the headline survival theorem has an actual calculated mass of **\(1.016523\,M_\odot\)**.
7. The claimed 402-fold exposure improvement over Picker et al. uses an incorrect description of that paper's statistical benchmark.
8. The submission's own pre-locked verification criteria are violated despite its reported 10/10 GO decision.

### Journal calibration

| Venue | Current recommendation | Assessment |
|---|---|---|
| **Physical Review D** | Reject & Resubmit | Potentially viable after rebuilding the physical models and statistical inference |
| **JCAP** | Reject & Resubmit | A focused AQN phenomenology paper could become competitive |
| **ApJ** | Reject & Resubmit | Requires substantially stronger observational analysis and selection modeling |
| **PRL / ApJL** | Reject | No sufficiently robust, broadly consequential discovery survives the audit |

The recommendation reflects the submitted evidence alone.

---

## 2. Audit scope and integrity

I conducted this audit in strictly read-only mode using the specified Python 3.12 environment, CPU calculations, two-thread numerical-library limits, and in-memory processing. I did not run submission entrypoints that write results, inspect the prohibited preliminary drafts, or modify workspace files.

I independently implemented numerical checks where feasible and separately replayed the relevant production-estimator routines with fresh raw-data adapters. Those two forms of verification are distinguished below.

### 2.1 Cryptographic and access-control results

| Check | Independent finding | Verdict |
|---|---|---|
| Submission dossier SHA-256 | `21e7eb2f3245ae01a15fdcbef507435151eff2ef4ef60fbacc2d840eafe6153f` | PASS |
| Submission manifest SHA-256 | `c9b3f338b7ef114eee6caa1f71961ff9f74a5da856f3656469b0028fb4f641e1` | PASS |
| Raw-data manifest SHA-256 | `5c29a86e724fed8454ff7668200693dee002eb999ce6c2c37f90bf2739b789a3` | PASS |
| Dossier builder SHA-256 | `3497c417c01fc5dcd78aa736e58eb81915cff6f5db9e108a81d6a6467d5cdf68` | PASS |
| Submission-manifest artifacts | 22/22 hashes and sizes matched | PASS |
| Raw astronomical files | 17/17 hashes and sizes matched | PASS |
| Raw catalog footprint | 20,584,163 bytes | PASS |
| Including raw manifest | 20,599,401 bytes | PASS |
| Strict JSON parsing | 11/11 authorized JSON files, including duplicate-key and nonfinite-value rejection | PASS |
| Windows readable ACLs | 18/18 for `BUILTIN\Users` and `Everyone`, zero read failures | PASS |
| Dossier reconstruction | Byte-identical 36,570-byte rendering with frozen build timestamp | PASS |
| Every numerical claim traceable to its stated source | Multiple counterexamples | **FAIL** |
| Complete standalone computational dependencies | Several missing inputs | **FAIL** |

The archive is genuinely present and readable. I found no evidence of corrupted catalog files.

The ACL findings establish readability. Inherited modification privileges also exist, so the ACLs themselves do not establish immutability.

### 2.2 Numerical provenance defects

The dossier's opening assertion that every numerical entry is rendered directly from verified JSON is false.

| Dossier claim | Actual source or discrepancy |
|---|---|
| 45.25% Q-branch CMD pileup | Builder literal. The production JSON gives 43.8289% for the specified CMD selection |
| Exact 560-fold composition bias | Explicit multiplier in the production physics and dossier builder |
| Picker exposure of 27 Gyr | Constructed from nine times three Gyr, inconsistent with the cited paper's inference |
| Extreme Blaña nonthermal Leo T result | The table labels both scenarios but renders only the baseline value |
| 507 cells with zero drift | Verification covers the four seat reports, excluding the final synthesized dossier |
| Complete `<10⁻⁶` reconciliation | Selected verification rows omit documented discrepancies exceeding that tolerance |

The 507 checked cells comprise 53, 272, 132 and 50 cells from Seats 1–4 respectively. All four corruption controls were recorded as caught. These checks do not establish the semantic correctness of the final dossier.

---

# 3. Independent CPU recomputations

## 3.1 Electrosphere microphysics

| Quantity | Submission | Independent result | Assessment |
|---|---:|---:|---|
| Gould kernel integral | 59.963278319716 | 59.9632783197163506 | Confirmed |
| Piecewise integral | Implied normalization mismatch | 62.16847601062527 | Confirmed |
| Piecewise excess relative to 60 | +3.6141% | +3.614126684% | Confirmed |
| Piecewise excess relative to exact Gould integral | Not distinguished | **+3.677580267%** | Qualification required |
| Density-normalization mismatch factor | 31.251776 | 31.2517763841952 | Confirmed algebraically |
| Spectral normalization residual | \(1.64\times10^{-14}\) | \(1.64313\times10^{-14}\) | Confirmed for submitted quadrature |
| FZ suppressed-model energy residual | \(9.99\times10^{-15}\) | \(9.99201\times10^{-15}\) | Confirmed |
| FS22 spectral closure at 10 eV | General energy-balance claim | **\(7.077\times10^{-4}\)** | FAIL |
| Mie/Fresnel discontinuity at \(x_M=40\) | 2.97% | 2.962% | Confirmed |
| FS22 fixed-power Leo T EUV enhancement | 1.87× | 1.8678× | Confirmed conditionally |
| FS22 self-consistent Leo T EUV luminosity relative to unsuppressed FZ | Not a headline quantity | **0.00116×** | Critical physical distinction |

The independent high-precision integral gives

\[
\boxed{
I_{\mathrm{Gould}}
=\frac{25}{6}(44-3\pi^2)
=59.96327831971635059790219583488144414191209074282345
}
\]

I obtained agreement at approximately \(10^{-51}\) with 50-digit arithmetic and repeated the calculation at higher precision.

### Independent FS22 flux calculation

I evaluated the complex-index Mie coefficients using scaled interior Bessel functions and extended the partial-wave calculation to \(x_M=400\), followed by higher-order Fresnel integration.

| \(T\), eV | Submitted \(F_{\rm FS22}/F_{\rm FZ}\) | Independent extended Mie | Relative change |
|---:|---:|---:|---:|
| 0.2 | 47.22924 | 47.22840 | −0.0018% |
| 1 | 55.94636 | 55.94547 | −0.0016% |
| 5 | 68.41483 | 68.59336 | +0.261% |
| 10 | 76.60053 | 77.46835 | +1.133% |
| 50 | 94.88964 | 95.52952 | +0.674% |

The broad enhancement is real within the chosen Drude model.

The independently calculated six-environment Closure-I temperature range is approximately **0.035482–0.589392 eV**, consistent with the reported range.

The advertised numerical exactness does not survive.

## 3.2 Leo T, GALEX dwarfs and Galactic poles

| Quantity | Submission | Independent result | Assessment |
|---|---:|---:|---|
| Leo T phase-diagram numerical outputs | Deterministic agreement | 672 derived limits, maximum relative discrepancy \(3.55\times10^{-12}\) | Confirmed under submitted equations |
| Cooling ratio, baseline | 1.773 | 1.7728406 | Confirmed |
| Cooling ratio, extreme | 1.670 | 1.6703154 | Confirmed arithmetically |
| 200 g, \(f_{\rm ion}=0.03\), unsuppressed EUV limit | \(4.818\times10^{-8}\) | \(4.81752\times10^{-8}\) | Confirmed |
| Same coordinates, consistent Boltzmann suppression | \(2.993\times10^{-8}\) | \(2.99251\times10^{-8}\) | Confirmed |
| Neutral 200 g, consistent Boltzmann model, EUV plus NT | \(>1\) | 1,606.08 | Confirmed |
| SPARC matches | 62 / 2,704 bins | 62 / 2,704 | Confirmed |
| Selected dwarf sample | 34 / 1,056 bins | 34 / 1,056 | Confirmed |
| Murthy 2010 raw rows | 31,902 | 31,902 | Confirmed |
| Literal −1.00 rows | 544 | 544 | Confirmed |
| Other negative value | 1 | 1 at −0.14 CU | Confirmed |
| NGP missing sentinels | 23 | 23 | Confirmed |
| Clean NGP / SGP | 343 / 374 | 343 / 374 | Confirmed |
| NGP / SGP medians | 329.98 / 360.72 | 329.980 / 360.715 | Confirmed |
| Clean Welch statistic | −6.4165 | −6.41648719 | Confirmed |
| Welch two-sided \(p\) | \(2.748\times10^{-10}\) | \(2.748449\times10^{-10}\) | Confirmed |
| Equivalent normal significance | 6.42σ | **6.3123σ** | Incorrect conversion |
| Dust-grid spread | 161.64 CU | 161.641856 CU | Confirmed |
| Restricted dust-box spread | 73.51 CU | 73.513275 CU, full range | Different spread definition |

### Wu estimator, including independent mass sensitivity tests

The following calculations reproduce the submitted capped estimator using the raw SPARC and Bouquin measurements. The last three columns are additional referee calculations at the specifically claimed mass window.

All entries retain Seat 3's \(f_{\rm ion}=0.05\), \(\kappa=0.5\) and fraction convention.

| Radiation model | Submitted 16.73 g | Recomputed 16.73 g | 100 g | 200 g | 500 g |
|---|---:|---:|---:|---:|---:|
| Closure I unsuppressed | 0.005301 | 0.00530094 | 0.0007296 | 0.0003519 | 0.0001371 |
| Closure I consistent Bolt | 1.993 | 1.99300 | 1.6984 | 1.6050 | 1.4957 |
| Closure I consistent FZ | 1.513 | 1.51341 | 1.4345 | 1.4089 | 1.3699 |
| Closure II consistent Bolt | 8,006 | 8,006.05 | — | — | — |
| Closure II consistent FZ | 1,973 | 1,972.52 | — | — | — |

**The qualitative model sensitivity survives this additional check.** This is one of the stronger positive scientific findings in the submission. Its interpretation as a calibrated exclusion remains unsupported.

## 3.3 eROSITA-DE DR1

| Quantity | Submission | Independent result |
|---|---:|---:|
| Bulbul cluster rows | 12,247 | 12,247 |
| Virgo high-mass entry | \(10^{16}M_\odot\) | Confirmed |
| Low-redshift missing masses | 13 | 13 |
| Total missing masses | Not prominent | 1,805 |
| Retained cluster rows | 10,441 | 10,441 |
| Fornax \(M_{500}\) | \(5.43\times10^{13}M_\odot\) | Confirmed |
| Fornax gas mass | — | \(3.161\times10^{12}M_\odot\) |
| Fornax \(R_{500}\) | — | 575 kpc |
| Fornax temperature | — | 1.26 keV |
| Merloni cone rows | 888 | 888 |
| DDO 75 / DDO 70 shared sources | 22 / 19 | 22 / 19 |
| Unique catalog sources | Implied | 847 |
| Leo T sources within 3′ | 0 | 0 |
| Nearest Leo T catalog source | — | 6.0579′ |
| Fornax profile GLS upper amplitude | 499,006 | 499,006.29 |
| Fornax profile VIF | 8,687 | 8,687.18 |
| Leo T thermal temperature | 76.58 eV | 76.580919 eV |
| Leo T thermal X-ray fraction | 18.89% | 18.89154% |
| Leo T thermal fraction limit | \(2.3353\times10^{-6}\) | \(2.33529\times10^{-6}\), conditional on imported luminosity ceiling |

The raw catalog checks pass. The statistical interpretation of the X-ray measurements fails for reasons developed below.

## 3.4 White dwarfs and anti-Macros

| Quantity | Submission | Independent result |
|---|---:|---:|
| Massive Gaia WDs | 8,600 | 8,600 |
| Unique proper-motion join | 1:1 | Confirmed |
| O'Brien 40-pc sample | 1,078 | 1,078 |
| Cooling-age fit objects | — | 92 |
| Cooling-age fit RMS | 0.0786 dex | 0.078562 dex |
| Nominal C/O mass window | 4,639 | 4,639 |
| Above \(1.05M_\odot\) | 3,961 | 3,961 |
| Nominal summed cooling age | 10,858.23 Gyr | 10,858.23136 Gyr |
| CE-10 specified counts | 4,639 / 3,032 / 6,622 / 1,809 / 416 | Confirmed with contributing-star qualifications |
| Q-branch mass-window population | 2,455 | 2,455 |
| Magnitude-only Q selection | 45.25% | 1,111/2,455 = 45.2546% |
| Specified color–magnitude selection | 45.25% claimed | **1,076/2,455 = 43.8289%** |
| \(\mu_{95}\) | 3.2138657866 | 3.21386578655 |
| S1 minimum cross section | \(1.1277\times10^{-5}\) | \(1.12768984\times10^{-5}\,\mathrm{cm^2}\) |
| S1 maximum mass | \(3.5256\times10^{23}\) | \(3.52560048\times10^{23}\,\mathrm g\) |
| Anti-Macro limit at \(10^{14}\) g | \(3.0371\times10^{-10}\) | \(3.037127\times10^{-10}\) on the submitted grid |
| Anti-Macro limit at \(10^{23}\) g | 0.251 | 0.25104 |

I independently reconstructed the TOV problem using the electron Fermi-momentum variable, integrated the radial column as an additional differential equation, reconstructed the WD age weights from the raw catalogs, and numerically evaluated the chord survival problem.

All ten elastic strata and all ten tabulated anti-Macro mass points reproduce on the submitted discretization.

That agreement is important. It establishes implementation reproducibility for these equations, while leaving their physical validity and mesh convergence open.

---

# 4. Numbered adversarial findings

Source references below use `P2`, `P3`, `P4`, `P5` and `P6` for the authoritative seat scripts, `D` for the dossier and `B` for its builder.

## A. Electrosphere and capture physics

### 1. BLOCKER — Closure I conflates Coulomb deflection with physical collection

**Location:** P2 lines 474–505, P3 lines 324–350.

The dominant exclusion depends on

\[
\frac{R_{\rm eff}}R
=\max\left(1,\frac{e\Phi}{E_{\rm kin}}\right).
\]

Its corresponding cross-section enhancement scales quadratically with the potential ratio.

For collisionless particles incident on an absorbing spherical surface, energy and angular-momentum conservation give the ballistic collection condition

\[
\frac{b_{\max}^2}{R^2}
=1+\frac{e\Phi}{E_{\rm kin}}.
\]

A much larger deflection radius can produce scattering. Establishing capture at that radius requires a dissipative or collective mechanism.

At the locked Leo T thermal coordinates, I recover

\[
R_{\rm eff}/R=883\,987.89,
\]

\[
e\Phi=1.724\ \mathrm{MeV},\qquad
e\Phi/T=22\,509.5.
\]

These imply an extraordinary effective collection enhancement of \(7.81\times10^{11}\) for incident protons.

The potential exceeding \(2m_ec^2\) does not independently prove discharge or pair production. It makes a quantitative treatment of current balance, screening, charge replenishment and energetics particularly important.

The submission's own alternative closures already provide the decisive counterexample. At the same 200 g Leo T coordinates, the ballistic closure gives approximately

\[
T=1.2473\ \mathrm{eV},
\qquad f_X\simeq7.46\times10^{-69},
\]

and the EUV ceiling relaxes to approximately \(7.36\times10^3\).

The OML/Richardson alternative gives approximately 0.463 eV.

The principal exclusion therefore depends on a disputed capture prescription that spans many orders of magnitude in predicted observability.

### 2. MAJOR — Incorrect magnetic Riccati–Hankel denominator

**Location:** P2 line 397, P5 approximately line 538.

Equation (30b) of [Flambaum & Samsonov](https://arxiv.org/pdf/2112.07201) gives, with \(\zeta=1/N\),

\[
b_\ell=
\frac{i\psi_\ell'-N\psi_\ell}
{i\xi_\ell'-N\xi_\ell}
=
\frac{\psi_\ell-i\zeta\psi_\ell'}
{\xi_\ell-i\zeta\xi_\ell'}.
\]

For the outgoing convention used in the submission, the absorption contribution becomes

\[
\operatorname{Re}b_\ell-|b_\ell|^2
=
\frac{\operatorname{Re}\zeta}
{|\xi_\ell-i\zeta\xi_\ell'|^2}.
\]

Both submitted implementations instead employ the positive imaginary sign in the magnetic denominator.

An independent full-complex-index calculation resolves the discrepancy.

| At \(x_M=0.01\), 16.7 g | Emissivity |
|---|---:|
| Submitted Wronskian expression | \(4.330317131\times10^{-6}\) |
| Corrected Wronskian expression | \(4.329067608\times10^{-6}\) |
| Full complex-index Mie solution | \(4.329067563\times10^{-6}\) |

The submitted expression differs by approximately \(2.89\times10^{-4}\) at this point.

The integrated physical impact is modest across the headline temperature range. Its importance is methodological. Two solvers can agree extremely closely while sharing the same algebraic error.

### 3. MAJOR — FS22 fails the advertised spectral energy-conservation standard

**Location:** P2 lines 401–445 and 564–568.

The spectacular \(9.99\times10^{-15}\) conservation figure comes from the suppressed FZ spectra.

Applying the same disjoint spectral-band summation test to the submitted FS22 calculation yields:

| \(T\), eV | \(\sum_i f_i-1\) |
|---:|---:|
| 0.2 | \(+2.29\times10^{-13}\) |
| 0.5 | \(+1.40\times10^{-9}\) |
| 1 | \(-7.13\times10^{-7}\) |
| 2 | \(-7.08\times10^{-5}\) |
| 5 | \(+3.03\times10^{-5}\) |
| 10 | **\(-7.08\times10^{-4}\)** |
| 50 | \(+3.56\times10^{-5}\) |

This directly violates locked gate G1's \(10^{-6}\) criterion.

The discrepancy arises from inconsistent bolometric and band quadratures in the presence of the Mie/Fresnel switch. The angular Fresnel quadrature also contributes. Splitting the spectral panel alone does not establish convergence of both integrations.

### 4. MAJOR — The 1.87-fold EUV boost is physically incomplete

At identical imposed bolometric power,

\[
F_{\rm bol}=9.79469\times10^{11}
\ \mathrm{erg\,cm^{-2}\,s^{-1}},
\]

the independent comparison gives:

| Model | Temperature | EUV fraction |
|---|---:|---:|
| Unsuppressed FZ | 22.3492 eV | 0.49448 |
| Extended FS22, fixed power | 8.1396 eV | 0.92358 |
| Extended FS22, capture recomputed | ≈2.225 eV | ≈0.183 |

The fixed-power enhancement is legitimate as a spectral diagnostic.

Once the capture power responds to the lower temperature, my calculated EUV luminosity ratio becomes approximately

\[
\boxed{
\frac{L_{\rm EUV}^{\rm FS22,self}}
{L_{\rm EUV}^{\rm FZ,self}}
\simeq1.16\times10^{-3}
}
\]

This amounts to an approximately **860-fold reduction** in delivered EUV luminosity under the selected feedback model.

The full Leo T phase diagram needs this alternative radiation branch. The current comparison greatly understates the resulting model uncertainty.

### 5. MAJOR — The Gould and \(c_1\) consistency findings are overstated

The piecewise correction is mathematically reproducible. [Forbes & Zhitnitsky](https://arxiv.org/pdf/0802.3830) explicitly describe an approximate spectral construction with considerably larger inherent approximation uncertainty.

There are two distinct normalization comparisons:

\[
\frac{62.16847601}{60}-1=3.61413\%,
\]

\[
\frac{62.16847601}{59.96327832}-1=3.67758\%.
\]

The paper should identify the denominator whenever presenting the correction.

Likewise,

\[
\left(\frac{2^{1/3}}{2/(2\pi)^{3/2}}\right)^{3/2}
=31.2517763842.
\]

This is the mismatch generated by combining incompatible normalization conventions while retaining a common suppression function.

The two consistently recomputed suppressed fluxes at 1 eV have ratio

\[
8276.5/5007.0\simeq1.653.
\]

The exact factor 31.251776 cannot be advertised as a universal physical flux ratio between independently consistent electrospheres.

### 6. MINOR — “Extinguished everywhere” overstates the FS22 result

Dossier line 41 itself reports a thermal FUV fraction of \(3.633\times10^{-3}\) in the DDO154 ionized environment.

A nonzero fraction may still produce undetectable emission. Establishing that requires a predicted intensity and a sensitivity comparison.

The manuscript should retain the quantitative fractions and remove the universal extinction claim.

---

## B. Leo T, external dwarfs and the Galactic poles

### 7. BLOCKER — The Leo T 95% coverage claim fails a direct fixed-nuisance counterexample

**Location:** P2 lines 1193–1263.

The submitted procedure draws uncertain halo, chemical and ionization parameters and reports the 95th percentile of the implied heating ceiling.

Its calibration redraws the physical truth from substantially the same distributions used for inference. It therefore measures prior-averaged coverage of a random derived ceiling.

I tested the published 4,000-inner-draw procedure under repeated noisy observations of a fixed physical configuration, retaining the submitted measurement-error model.

The fixed values were

\[
[\mathrm{Fe/H}]=-1.7,\quad
\rho_{\rm DM}=1.10\ \mathrm{GeV\,cm^{-3}},
\quad v=17.5\ \mathrm{km\,s^{-1}},\quad
\eta=0.35.
\]

| True \(f_{\rm ion}\) | True heating ceiling | Independent coverage |
|---:|---:|---:|
| 0.003, experiment A | \(7.39939\times10^{-5}\) | 333/600 = 55.50% |
| 0.003, experiment B | \(7.39939\times10^{-5}\) | 371/600 = 61.83% |
| **0.003, combined** | Same | **704/1,200 = 58.67%** |
| 0.004 | \(3.45207\times10^{-5}\) | **503/600 = 83.83%** |
| 0.010 | \(3.34718\times10^{-6}\) | 600/600 |
| 0.030 | \(3.00644\times10^{-7}\) | 600/600 |

The combined low-ionization result has a 95% exact binomial interval of approximately **55.82–61.47%**.

The interior \(f_{\rm ion}=0.004\) result independently demonstrates undercoverage away from the imposed endpoint.

The original 569/600 result reproduces exactly. It answers a different statistical question.

Further, the simulations compare inferred and true cooling ceilings. They never inject a fixed underlying \(f_{\rm DM}\) into an astronomical gas-heating observation.

**The claimed \(9.0449\times10^{-5}\) frequentist bound must be withdrawn or redefined as a distribution-dependent physical sensitivity estimate.**

### 8. MAJOR — The extreme Leo T scenario combines inconsistent gas states

**Location:** P2 lines 1032–1074.

The extreme cooling calculation uses

\[
T=7500\ \mathrm K,\qquad n_H=0.07\ \mathrm{cm^{-3}},
\]

while the corresponding equilibrium emission calculation uses

\[
T=6000\ \mathrm K,\qquad n_H=0.04\ \mathrm{cm^{-3}}.
\]

The submitted extreme atomic cooling rate is

\[
3.99823\times10^{-28}
\ \mathrm{erg\,s^{-1}\,H^{-1}}.
\]

Recomputing it at the extreme scenario's stated density yields

\[
2.28470\times10^{-28}.
\]

Matching both density and temperature yields approximately

\[
1.27614\times10^{-28}.
\]

That last value is smaller by a factor of 3.13.

[Blaña et al.](https://arxiv.org/abs/2411.08963v1) support investigating perturbed gas distributions and cored halos. Their work does not establish the particular combination of independently selected parameter multipliers used here.

### 9. MAJOR — The atomic cooling and photon deposition treatments are insufficient

**Location:** P2 lines 777–803, 1029 and 1072–1078.

The adopted cooling model is a simplified analytic reconstruction. [Asplund et al.](https://arxiv.org/abs/0909.0948) provide solar abundances, while the atomic collision rates, ionic abundances, depletion and gas structure require independent justification.

Specific problems include:

- Fixed cooling electron fractions of 0.02 or 0.03 across a much wider ionization grid.
- A different ionization treatment in the Monte Carlo estimator.
- A stored threshold optical depth of 1,260 that does not enter the phase-diagram deposition integral.
- A constant 35% conversion of EUV energy into heating.
- A 5% nonthermal component directly counted as deposited heat.
- No joint equilibrium between AQN ionization, recombination, cooling and capture.

A photon just above 13.6 eV cannot immediately deliver its entire energy as photoelectron heat. The absorption probability and secondary ionization yield are energy-dependent.

Relevant existing treatments include [Wadekar & Farrar](https://arxiv.org/abs/1903.12190) and [Wadekar & Wang's annihilation and decay analysis](https://arxiv.org/abs/2111.08025).

The reported neutral-gas relaxation survives independent checking. The location and sharpness of the exclusion contour remain model-dependent.

### 10. MAJOR — Inconsistent dark-matter fraction conventions

**Location:** P2 lines 879, 1073–1074, 1115, 1212 and 1439, P3 line 473.

The eROSITA and several other calculations explicitly include the antimatter abundance factor \(F_{\rm anti}=0.6\).

The Leo T phase and marginal estimators, and the published Seat-3 dwarf templates, omit that factor. The critical-ionization root additionally targets 0.6 internally.

If \(f_{\rm DM}\) denotes the total AQN fraction, the nominal dwarf result changes from

\[
0.00530094\rightarrow0.00883491.
\]

If it denotes the antimatter fraction, the various channels need conversion before comparison.

The manuscript must establish one common abundance parameter and propagate it through every observable.

### 11. MAJOR — The FUV–EUV seesaw is a conditional model comparison

The original headline dwarf analysis evaluates \(B=10^{25}\), corresponding to 16.726 g, while the interpretation emphasizes a 100–500 g window.

My additional calculations at those masses confirm the qualitative separation between the suppressed and unsuppressed models.

However, the proposed energy redistribution is not universally directed into EUV.

At the locked 200 g coordinates:

| Radiation model | \(f_{\rm EUV}\) | \(f_X\) |
|---|---:|---:|
| Unsuppressed FZ | 0.49448 | 0.0001477 |
| Consistent Boltzmann suppression | 0.36339 | 0.18892 |

The EUV fraction decreases while the X-ray fraction rises dramatically.

The stronger EUV heating ceiling arises partly through changes in the total capture power. The study has yet to construct a common multi-galaxy likelihood with consistent radiation physics, thermal partition, ionization and shared nuisance parameters.

### 12. BLOCKER — Eight Wu null-coverage cells use the wrong estimator

**Location:** P3 lines 548, 669–725 and 731–746.

The published upper limit is

\[
U_{\rm pub}=\max(0,\hat\theta)+t_{33,0.95}s_{\rm Wu}.
\]

The null-calibration code evaluates

\[
U_{\rm null}=\hat\theta+t_{33,0.95}s_{\rm Wu}.
\]

For any finite nonnegative uncertainty,

\[
P_{\theta=0}(U_{\rm pub}\geq0)=1.
\]

This is an exact mathematical counterexample.

The published procedure necessarily covers the null in **600/600** simulations. The reported one-sided null cells instead obtain values between 563 and 575 successes.

The eight positive-injection cells implement the clamped formula. The eight null cells do not.

The authors must distinguish nominal coverage of an unconstrained statistic, coverage of a physical nonnegative limit, and the false-positive probability of a discovery test.

### 13. MAJOR — The Wu injections are substantially conditional and partially tautological

**Location:** P3 lines 591–615 and 680–699.

The covariance matrices are constructed from observed FUV intensities and real-data background residuals. The simulations retain those observed quantities in the generating process.

The injected vector satisfies

\[
r_s=r_n+\theta_{\rm inj}t_\perp.
\]

Projection perpendicular to the same template gives

\[
P_{t_\perp}^{\perp}r_s=
P_{t_\perp}^{\perp}r_n.
\]

The noise-scale estimator consequently has identical signal and null residuals within each paired simulation.

This is a legitimate conditional regression identity. It substantially limits the evidentiary strength of the claimed end-to-end validation.

Further problems include:

- Only four of the five published radiation/closure combinations are calibrated.
- Null and signal cells share realizations.
- The injected amplitude is three analytic standard errors, instead of the published exclusion boundary.
- Closure II's injection is approximately \(f_{\rm DM}=7,644\), outside the physical fraction range.
- The unsuppressed model's analytic error is 0.0002999, whereas its empirical Wu error is 0.002254, a factor of 7.52 larger.
- Halo selection, gas profiles, observed photometric weights and the foreground construction are frozen.

At the nominal unsuppressed point, the injected fraction of 0.0008996 is only 17% of the published upper limit.

### 14. MAJOR — The reported jackknife does not fully refit leverage regularization

**Location:** P3 lines 478–522.

The capped weights are calculated once from the full sample. Each deletion subsequently removes a contribution while retaining the original cap multipliers.

I recalculated the leverage cap for each reduced sample.

| Model | Submitted upper limit | Refit-cap sensitivity |
|---|---:|---:|
| Closure I unsuppressed, 16.73 g | 0.00530094 | 0.00498021 |
| Closure I unsuppressed, 200 g | 0.00035189 | 0.00032966 |
| Closure I consistent Bolt, 16.73 g | 1.99300 | 1.98961 |

The first change is approximately 6%.

The frozen-weight calculation may be reported as an explicitly conditional jackknife. A claim of full leave-one-galaxy-out refitting requires repeating data-dependent regularization.

### 15. MAJOR — Gas templates and foreground models remain underconstrained

The 34-object selection uses a rotation-velocity or morphological criterion. It does not directly enforce a measured gas-richness threshold.

The signal calculation infers radial HI distributions from integrated gas masses, characteristic radii and assumed scale heights. These are model profiles.

Moreover, NGC0024 carries approximately 55.0%, 95.8% and 95.9% of the uncapped information in the three Closure-I models.

The leverage cap reduces this concentration but cannot validate the inferred HI structure or eliminate correlated star-formation foregrounds.

The Seat-2 SPARC Monte Carlo also uses a different 31-galaxy, 855-bin, 200 g estimator. Its 580/600 result cannot validate the published Seat-3 Wu analysis.

### 16. MAJOR — The pole statistic does not refute Murthy et al. (2026)

The sentinel removal is correct.

The physical interpretation is unsupported for three independent reasons.

First, the two-sided Welch probability corresponds to approximately 6.31 Gaussian standard deviations.

Second, the analysis treats angular samples as independent. As a diagnostic, I grouped the observations into twelve equal longitude sectors per hemisphere and repeated the comparison using sector means.

\[
t=-2.8491,\qquad p=0.01103.
\]

This diagnostic is sensitive to the arbitrary sector definition. Its purpose is to show that the quoted significance depends strongly on the spatial independence assumption.

Third, [Murthy et al. (2026)](https://arxiv.org/pdf/2608.22231) use the Murthy 2014 maps and their own foreground fitting, masking and block-resampling procedure. The 23 sentinel entries identified in the 2010 catalog do not demonstrate contamination of their 2026 estimator.

A common isotropic component cancels in the hemispheric difference,

\[
(I_N+A)-(I_S+A)=I_N-I_S.
\]

Consequently, the asymmetry alone cannot determine the existence or amplitude of an isotropic AQN contribution.

The defensible result is a foreground and spatial-covariance warning.

### 17. MINOR — Dust-grid ranges are presented with incompatible definitions

The 161.64 CU value is a 90th-minus-10th percentile spread for 1,673 models at \(\tau=0.12\).

The 73.51 CU value is a maximum-minus-minimum range for the 165 selected models at \(\tau=0.10\).

Using the same 90th-minus-10th percentile convention for the latter gives approximately **30.92 CU**.

Neither grid spread constitutes a marginalized uncertainty without a physically justified parameter distribution.

---

## C. eROSITA observations and likelihood

### 18. BLOCKER — The Leo T thermal eROSITA limit lacks a valid observational likelihood

**Location:** P2 lines 1399–1428, P5 lines 1090–1094.

I verified zero cataloged sources within 3′ of Leo T.

The surrounding catalog measurements imply approximately:

| Quantity | Independent value |
|---|---:|
| Median exposure | 70.135 s |
| Median background | 0.378674 counts arcmin\(^{-2}\) |
| Expected background in a 3′ circle | 10.707 counts |

**Zero cataloged sources does not establish zero detected photons.**

A diffuse AQN signal may enter the background, fail the point-source detection threshold, or distribute its counts across multiple resolution elements.

The numerical AQN luminosity under the locked model is reproducible:

\[
L_X(f_{\rm DM}=1)\simeq8.7964\times10^{41}
\ \mathrm{erg\,s^{-1}}.
\]

The headline limit implies an adopted observational luminosity ceiling of approximately

\[
L_X^{95}\simeq2.0542\times10^{36}
\ \mathrm{erg\,s^{-1}}.
\]

Both verifiers obtain that ceiling from an older shared specification.

A valid analysis requires actual target-aperture counts, background, exposure, absorption, extended morphology and a spectrum-dependent response conversion. The official [eROSITA upper-limit methodology](https://arxiv.org/abs/2401.17305) explicitly provides count-based products and spectral-model conversions.

The distinction is especially important for a 76.58 eV spectrum seen through the low-energy edge of the detector band.

Setting \(g=0\) also requires an explicit energy-budget relation to the retained \(\kappa=0.9\).

**I reject \(2.3353\times10^{-6}\) as an established observational 95% bound.** It is reproducible as a conditional model-to-assumed-luminosity ratio.

### 19. BLOCKER — The Fornax surface-brightness observations are catalog-background proxies

**Location:** P2 lines 1453–1528.

I reconstructed the ten radial surface-brightness entries from the raw Merloni source table.

The archived profile agrees with annular medians of

\[
\frac{\mathrm{MLBkg1}}{\mathrm{MLExp1}}
\frac{3600}{1.074\times10^{12}}
\]

evaluated at detected-source positions, to approximately \(3\times10^{-8}\) relative precision.

Those measurements do not constitute a direct annular photon-count dataset for diffuse emission.

The distinction affects the selection function, spatial sampling, noise distribution, source masking and covariance between background estimates.

The real cluster parameters from [Bulbul et al.](https://arxiv.org/abs/2402.08452) and source catalog entries from [Merloni et al.](https://arxiv.org/abs/2401.17274) are legitimate inputs. The subsequent diffuse-emission likelihood requires reconstruction.

### 20. MAJOR — The nonlinear Fornax stress test has negligible independent leverage

My independent reconstruction gives

\[
\hat A\simeq81\,349,\qquad
\sigma_A\simeq253\,918,
\]

\[
A_{95}=499\,006.29,\qquad
\mathrm{VIF}=8\,687.18.
\]

There are only four residual degrees of freedom.

The nonlinear clumping perturbation has an orthogonal weighted fraction

\[
\frac{\|P_B^\perp C\|}{\|C\|}
=7.37145\times10^{-4}.
\]

At the maximum injected coefficient, its direct projected shift along the signal estimator is approximately

\[
-4.74\times10^{-5}\sigma_A
\]

with the original weights.

The perturbation is technically outside the fitted basis. It is almost entirely absorbed by that basis.

The four-standard-error injected signal additionally exceeds the actual first-bin brightness by a factor of approximately 18.6.

The Poisson test re-estimates weights and applies a Birge inflation procedure which differs from the frozen conditional calculation. The reported 575/600 coverage provides little evidence against realistic diffuse-background misspecification.

### 21. MAJOR — The Sommer nonthermal spectral fraction is incorrect

**Location:** P2 line 1403.

The submission calculates

\[
f_X=e^{-0.2/30}-e^{-2.3/30}=0.06715697.
\]

Equations (22)–(23) of [Sommer et al.](https://arxiv.org/html/2406.17946v1) contain an additional spectral factor \(x^{1/3}\), normalized by \(\Gamma(4/3)\).

The correct unabsorbed energy fraction for that spectrum is

\[
f_X =
P\left(\frac43,\frac{2.3}{30}\right)
-
P\left(\frac43,\frac{0.2}{30}\right)
=0.02513782.
\]

The adopted fraction is excessive by a factor of **2.67155**.

Holding the other submitted channel-C assumptions fixed changes

\[
1.29516\times10^{-4}
\longrightarrow
3.4601\times10^{-4}.
\]

This correction concerns the nonthermal channel. It is independent of the shortcomings in the purely thermal \(g=0\) limit.

The inherited channel-A templates require separate regeneration before their final correction can be certified.

### 22. MINOR — Catalog hygiene is confirmed, with reporting qualifications

The Virgo value is genuinely \(10^{16}M_\odot\). The catalog alone establishes an anomalous boundary-valued entry. A specific pipeline-clamping mechanism needs documentation.

There are 1,805 missing masses in the full sample, including the stated 13 low-redshift cases.

The submission should also explicitly render both channel-C limits:

- Baseline, \(1.29516\times10^{-4}\).
- Extreme scenario, \(1.05161\times10^{-2}\).

The geometric \(1.45\times10^6\)–\(1.86\times10^7\) range describes Fornax. Including Leo T expands the quoted range to approximately \(1.15\times10^6\)–\(2.14\times10^8\).

---

## D. White dwarfs, composition, survival and anti-Macros

### 23. BLOCKER — The 560-fold O/Ne bias is imposed by construction

**Location:** P2 lines 1852–1853, 1931 and 2159–2160, P4 lines 1289–1290, P5 around line 2008, B line 178.

The implementation explicitly multiplies the high-mass ignition threshold by 560.

Consequently, where that same WD population determines the limiting cross section,

\[
\sigma_{\min}^{\rm ONe}
=
560\,\sigma_{\min}^{\rm CO}.
\]

The returned ratio is predetermined.

[Jiang, Yang & Huang](https://arxiv.org/abs/2511.23263v2) indeed use 4,361 WDs extending through the high-mass regime with a C/O ignition treatment. Their analysis does not supply this measured or independently derived 560-fold correction.

Even within the submitted calculations, the corresponding maximum mass at \(10^{-6}\,\mathrm{cm^2}\) changes from

\[
3.3856\times10^{22}
\rightarrow
6.5690\times10^{20}\ \mathrm g,
\]

a factor of approximately **51.5**.

The manuscript may report the 560-fold case as an assumed threshold sensitivity scenario. The claim of an exact, newly quantified composition bias must be removed.

### 24. MAJOR — The stellar masses in the no-go theorem are mislabeled

**Location:** P2 lines 1830–1846, D lines 104–107.

The submission fixes four central densities and attaches nominal WD masses. Its own TOV solver returns different masses.

| Dossier mass label | Actual Salpeter-TOV mass | Adopted central density |
|---:|---:|---:|
| \(1.05M_\odot\) | **1.016523** | \(3.87\times10^7\) |
| \(1.15M_\odot\) | **1.114508** | \(7.83\times10^7\) |
| \(1.25M_\odot\) | **1.211848** | \(1.90\times10^8\) |
| \(1.33M_\odot\) | **1.288958** | \(5.16\times10^8\) |

Solving the submitted Salpeter EOS for the actual \(1.05M_\odot\) configuration gives approximately

\[
\rho_c=4.85519\times10^7\ \mathrm{g\,cm^{-3}},
\]

\[
\Sigma_c=8.31291\times10^{15}\ \mathrm{g\,cm^{-2}}.
\]

Using the submission's own threshold interpolants:

| Quantity | Headline result | Correct mass-matched calculation |
|---|---:|---:|
| PDE minimum mass | \(6.44187\times10^7\) g | **\(3.31560\times10^7\) g** |
| TW92 minimum mass | \(1.72357\times10^9\) g | **\(9.36079\times10^8\) g** |

The qualitative separation from \(10^4\) g remains large under the adopted model. The claimed exact benchmark and 6,400-fold minimum margin do not survive mass matching.

### 25. BLOCKER — Mass conservation alone does not prove the universal survival theorem

The submitted expression is

\[
M_{\min}
=
\frac{D_{\rm crit}\Sigma_c}
{6f_{\rm dep}c^2\rho_c}.
\]

I recover the headline numerical result at the specified density:

\[
\Sigma_c=7.0911798715\times10^{15}\ \mathrm{g\,cm^{-2}},
\]

\[
D_{\rm crit}^{\rm PDE}
=1.09957626\times10^{21}\ \mathrm{erg\,cm^{-1}},
\]

\[
M_{\min}^{\rm PDE}=6.44187424\times10^7\ \mathrm g.
\]

The cancellation in the formula follows under additional assumptions, including constant effective annihilation efficiency along the trajectory, a spherical fixed-density object, geometric ablation, a prescribed density profile and a local deposition condition.

Mass conservation provides an integrated constraint,

\[
\int_0^{\Sigma_c}
\left(-\frac{dm}{d\Sigma}\right)d\Sigma
\leq M_0.
\]

It provides no general pointwise upper bound on the local terminal derivative.

#### Explicit counterexample

Consider a \(10^4\) g object with internal density \(3.5\times10^{14}\,\mathrm{g\,cm^{-3}}\), with effective destructive coupling \(10^{-6}\) during envelope transit and order unity only in a sufficiently dense central segment. Assume correspondingly negligible envelope drag for this mathematical example.

The initial and surviving radii are approximately

\[
R_0=1.89648\times10^{-4}\ \mathrm{cm},
\]

\[
R_c=1.84583\times10^{-4}\ \mathrm{cm}.
\]

At the submitted reference central density, its instantaneous deposited energy under the same \(f_{\rm dep}=0.58\) prescription becomes

\[
\frac{dE}{dx}
\simeq4.32\times10^{21}\ \mathrm{erg\,cm^{-1}},
\]

which exceeds the submitted PDE threshold by approximately a factor of 3.9.

Traversing 0.015 cm at this rate consumes approximately 0.062 g. Mass conservation is satisfied.

This counterexample does not establish that realistic AQNs have such a coupling transition or that hydrodynamic ignition follows. It establishes that the asserted universal implication requires additional microphysical hypotheses.

A rigorous conditional theorem remains possible. Its statement must identify those hypotheses explicitly.

### 26. BLOCKER — Pion and CSC-meson stopping are asserted without the required transport calculation

**Location:** P2 lines 1828 and 2275–2281, D line 99.

The submitted code fixes

\[
f_{\rm dep}=0.58
\]

and includes a prose statement about a stopping length of \(10^{-6}\) cm.

[Lawson & Zhitnitsky](https://arxiv.org/pdf/1510.07646) discuss light pseudo-Goldstone excitations inside color-superconducting quark matter and their consequences for neutrino production.

That does not supply an escaping spectrum of freely propagating 20 MeV vacuum mesons in WD matter.

The following calculations are absent:

- Conversion of internal CSC excitations into escaping particles.
- Energy-dependent charged-pion stopping and nuclear interaction probabilities.
- Neutral-pion photon cascades.
- Electromagnetic shower development in dense degenerate C/O material.
- The partition into neutrinos, axions, escaping radiation and local heat.
- Deposition within the actual trigger radius.

Relevant prior treatments include [Graham et al.](https://arxiv.org/abs/1805.07381) and [Raj](https://arxiv.org/abs/2306.14981).

This is a direct failure of the locked G2 requirement for first-principles transport.

### 27. MAJOR — The claimed PDE ignition threshold is a sparse interpolation

**Location:** P2 lines 1756–1776.

The PDE threshold uses four stored energy-loss anchors,

\[
(3.86\times10^{22},\ 9.06\times10^{19},\
5.91\times10^{18},\ 2.42\times10^{17}),
\]

with logarithmic interpolation and prescribed low-density extrapolation.

The TW92 branch similarly uses four stored values.

There is no independently solved temperature diffusion and nuclear feedback PDE in this implementation.

Interpolation can be scientifically appropriate when the underlying table, composition, geometry, trigger definition and interpolation errors are documented. The current manuscript overstates the verification.

### 28. BLOCKER — The WD survival likelihood does not establish the historical risk set

This is the most consequential statistical problem in the WD component.

The sample contains currently surviving WDs. The calculation treats their summed cooling ages as exposure to zero ignition events.

For a population of surviving stars, an observational model generally involves

\[
\lambda_{\rm obs}(m,t)
=
\lambda_{\rm formation}(m,t)
S_{\rm catalog}(m,t)
\exp[-f_{\rm DM}\Gamma(m)t].
\]

If the original formation intensity and catalog selection are insufficiently constrained, a reduction in survival probability can be absorbed by changes in the inferred initial population.

Conditioning on stars already known to exist introduces ascertainment bias. Treating thousands of selected survivors as an independently monitored historical cohort requires justification.

Individual old stars can yield meaningful conservative survival arguments. Extending such an argument to the product of 4,639 survival factors demands a population model, an independently established risk set, or an explicit conservative statistical construction.

The current \(\mu_{95}=3.2138657866\) calculation is mathematically reproducible. Its connection to the observed WD catalog remains unjustified.

### 29. MAJOR — Nominal mass selection does not verify core composition

The sample includes 4,639 objects satisfying the reported hydrogen-atmosphere mass cut.

My raw-data tests find:

- **4,290/4,639** have \(M_H+\sigma_{M_H}\geq1.05M_\odot\).
- **1,219/4,639** have a finite helium-atmosphere fit with lower reported \(\chi^2\).
- The cooling-age calibration uses only 92 qualifying objects.
- Sixty primary candidates have temperatures exceeding the hottest calibration object.
- The archive's ages are fitted estimates subject to clipping and extrapolation.

These observations do not imply that all such WDs are misclassified.

They demonstrate why the term *verified C/O exposure* is unjustified.

The correct description is a nominal mass-selected C/O candidate sample with uncertain composition, mass and age.

### 30. MAJOR — The Q-branch headline is numerically inconsistent

The authoritative Seat-2 JSON, Seat-4 red-team analysis and Seat-5 verifier support

\[
\frac{1076}{2455}=43.8289\%.
\]

Seat 6 obtains

\[
\frac{1111}{2455}=45.2546\%
\]

by dropping the color condition.

The builder hardcodes 45.25%.

The dossier also states that the Q branch is excised from the Adv6A and Adv6B strata. Direct reconstruction finds 2,586 and 1,607 objects respectively satisfying the CMD strip within their underlying selection masks.

The dedicated no-Q selection does remove the strip, leaving 3,032 objects and 7,853.93 Gyr.

Furthermore, strip occupancy does not establish a statistically significant pileup without a comparison population and completeness model. [Bédard et al.](https://arxiv.org/abs/2409.04419v1) provide an important physical cooling-delay explanation, requiring a substantially more careful observational comparison.

### 31. MAJOR — The 11-bin chord result is numerically unconverged

Only four of the eleven mass bins are populated by the primary \(0.95\)–\(1.05M_\odot\) sample.

I refined the primary mass discretization while using higher-resolution radial and chord integrations.

| Primary occupied mass bins | Recomputed \(\sigma_{\min}(10^{18}\mathrm g)\), cm² |
|---:|---:|
| 4 | \(1.12646\times10^{-5}\) |
| 8 | \(9.4948\times10^{-6}\) |
| 16 | \(8.71813\times10^{-6}\) |
| 40 | \(8.26567\times10^{-6}\) |

The 40-bin value is approximately **27% below** the submitted result.

The corresponding maximum-mass ceiling is considerably more stable, approximately \(3.51676\times10^{23}\) g.

The reported \(10^{-8}\)-level cross-implementation agreement measures agreement on a common mesh. It does not establish physical convergence.

### 32. MAJOR — Anti-Macro onset is sensitive to integration resolution

**Location:** P2 lines 2041–2085.

The annihilating trajectory uses only 90 integration steps. If the updated radius becomes nonpositive, the algorithm returns failure before checking ignition within the partially traversed final step.

At \(10^{14}\) g:

| Numerical treatment | \(f_{\rm DM}^{95}\) |
|---|---:|
| Submitted discretization | \(3.03713\times10^{-10}\) |
| Refined integration and impact-parameter search | \(2.93507\times10^{-10}\) |

A stronger counterexample occurs between the published decade-spaced points. At \(3\times10^{13}\) g, keeping the same refined impact-parameter search:

| Trajectory steps | Expected event count |
|---:|---:|
| 90 | \(7.6179\times10^9\) |
| 1,800 | \(1.19875\times10^{10}\) |

The difference is approximately 57%.

The \(10^{11}\)–\(10^{13}\) g nulls and the high-mass asymptotic scaling reproduce in the tested model. The onset of sensitivity requires adaptive integration and event localization.

Additional model assumptions include fixed nuclear density, full annihilation, the 0.6 active fraction, the minimum ignition density and a straight-chord trajectory combined with gravitational focusing.

### 33. BLOCKER — The Gaia coverage simulations use a different estimator

**Location:** P2 lines 1973–2169 versus 2181–2268.

The publication uses mass-binned exposures and a common nuisance-marginalized zero-event threshold.

The calibration substitutes:

- Per-star interpolation across representative WD masses.
- Mass scatter scaled by \(0.35\sigma_M\).
- Additional selection rules.
- A separately calibrated nuisance ensemble with 800 draws.
- A different stratum-specific Poisson confidence belt.

| Quantity | Published procedure | Coverage procedure |
|---|---:|---:|
| Primary \(\mu_{95}\) | 3.213866 | 3.282680 |
| Adv6A \(\mu_{95}\) | 3.213866 | 3.120929 |
| Adv6A reference exposure | ≈294,938 | ≈257,456 |
| Injection | Published exclusion curves | One elastic parameter point |

The simulated truth is defined as

\[
f_{\rm true}=1.0001\frac{\mu_{95,0}}{E_{\rm cat}}.
\]

At this construction, the coverage indicator is effectively the occurrence of at least one simulated ignition event.

The confidence belt is calibrated from the same nuisance distribution used to generate those events.

This is a restricted Poisson-belt closure test. It provides no calibration of the published mass-root searches, anti-Macro curve, composition selection, exposure reconstruction or historical survivor ascertainment.

---

# 5. Full coverage audit

## 5.1 Seat-2 simulations

I replayed the six specified simulation loops with fresh raw-data adapters and the frozen Fornax arrays.

| Calibration | Published | Replay | Referee interpretation |
|---|---:|---:|---|
| Leo T | 569/600 | 569/600 | Prior-averaged ceiling coverage |
| SPARC LOO | 580/600 | 580/600 | Different 31-galaxy estimator |
| Fornax conditional GLS | 570/600 | 570/600 | Conditional linear-model validation |
| Fornax Poisson/nonlinear | 575/600 | 575/600 | Weak out-of-basis perturbation applied to proxy observations |
| Gaia S1 | 579/600 | 579/600 | Separate interpolated confidence belt |
| Gaia Adv6A | 572/600 | 572/600 | Different catalog selection and confidence belt |

All six exact binomial confidence intervals reproduce.

## 5.2 Seat-3 simulations

I reproduced all **48 stored Monte Carlo success counts**, including all sixteen headline entries.

The headline counts are shown as null / positive injection.

| Model | Empirical inflated covariance | Long-correlation stress |
|---|---:|---:|
| Closure I unsuppressed | 571 / 577 | 569 / 573 |
| Closure I consistent Bolt | 574 / 575 | 564 / 565 |
| Closure I consistent FZ | 575 / 575 | 567 / 567 |
| Closure II consistent Bolt | 563 / 563 | 567 / 567 |

No discrepancy was found in the stored random-seed outcomes.

**The simulations are real. Their claimed validation scope is incorrect.**

The pre-locked requirement that a physically nonnegative one-sided upper limit achieve 92–98% coverage at exactly zero is itself mathematically incoherent. A zero true value is covered with probability one by construction.

The authors need a replacement validation target that separates boundary coverage, interior coverage, discovery size and power.

---

# 6. Priority and attribution audit — all 18 competitors

I checked the eighteen arXiv entries represented by the seventeen combined rows in dossier §8. The table below distinguishes established prior scope from unsupported priority extensions.

| # | Competitor | Referee finding |
|---:|---|---|
| 1 | [Forbes & Zhitnitsky, 0802.3830](https://arxiv.org/abs/0802.3830) | Foundational thermal emissivity correctly credited. The piecewise normalization issue is an approximation correction. Novelty of the algebraic consistency observation remains unestablished. |
| 2 | [Lawson & Zhitnitsky, 1510.07646](https://arxiv.org/abs/1510.07646) | Correct attribution of light CSC excitations. The claimed WD stopping extension lacks a transport calculation. |
| 3 | [Sidhu & Starkman, 1912.04053](https://arxiv.org/abs/1912.04053v1) | Existing MWDD survival and ignition constraints must be credited. I could not substantiate the submission's unique 21.1 Gyr denominator as a directly comparable aggregate risk exposure. |
| 4 | [Sidhu, Scherrer & Starkman, 2006.01200](https://arxiv.org/abs/2006.01200) | Section 5.3 discusses anti-Macro runaway and its uncertainties. Describing the treatment as a simple dismissal materially understates the prior work. |
| 5 | [Flambaum & Samsonov, 2112.07201](https://arxiv.org/abs/2112.07201v2) | Correct competing model identified. Submitted magnetic coefficient disagrees with Eq. (30b). |
| 6 | [Wadekar & Wang, 2211.07668](https://arxiv.org/abs/2211.07668v2) | The paper treats several heating mechanisms, including composite hard-sphere scattering. Broader annihilation-calorimetry prior art is missing. |
| 7 | [Flambaum, Samsonov & Vong, 2405.17775](https://arxiv.org/abs/2405.17775v2) | Broadly correct conditional terrestrial comparison. Alternative parameter branches and IceCube qualifications should be retained. |
| 8 | [Majidi et al., Glow I](https://arxiv.org/abs/2406.12122v2) | Correctly credited for cosmological AQN modeling and effective-radius prescriptions. The present multi-closure novelty claim still requires narrower wording. |
| 9 | [Sommer et al., Glow II](https://arxiv.org/abs/2406.17946v1) | Cluster forecasts correctly identified. Their nonthermal spectral equation is implemented incorrectly. |
| 10 | [Bédard et al., 2409.04419](https://arxiv.org/abs/2409.04419v1) | Cooling-delay physics correctly relevant. The claimed direct reproduction of its Q-branch result is unsupported. |
| 11 | [Blaña et al., 2411.08963](https://arxiv.org/abs/2411.08963v1) | Cored-halo and wind systematics are relevant. The dossier's particular numerical relaxation factors are additional assumptions. |
| 12 | [Sekatchev et al., Glow III](https://arxiv.org/abs/2504.15382v2) | The 100–500 g interpretation is model-dependent. The present external-dwarf calculation is a useful complementary test, pending common physical conventions. |
| 13 | [Balaji et al., 2506.02310](https://arxiv.org/abs/2506.02310v3) | Correct distinction between particle/PBH scenarios and AQNs. Their genuine diffuse X-ray methodology is relevant to rebuilding the observational analysis. |
| 14 | [Kim, Lu & Takhistov, 2508.18344](https://arxiv.org/abs/2508.18344v2) | Different compact-object regime. The summary understates mechanisms beyond gravitational wakes, including accretion-related heating. |
| 15 | [Jiang, Yang & Huang, 2511.23263](https://arxiv.org/abs/2511.23263v2) | Correct 4,361-WD sample and C/O treatment. The 560-fold correction is unsupported as an empirical or independently derived result. |
| 16 | [Majidi et al., Glow IV](https://arxiv.org/abs/2512.05401) | Complementarity is reasonable. The prior encompasses CMB anisotropy as well as spectral distortion. |
| 17 | [Murthy et al., 2608.22231](https://arxiv.org/abs/2608.22231v2) | Reported UV residuals are relevant. The manuscript's sentinel analysis does not reproduce or invalidate the 2026 foreground estimator. |
| 18 | [Picker et al., 2609.05626](https://arxiv.org/abs/2609.05626v1) | The composition cutoff is correctly credited. The claimed 27 Gyr exposure benchmark is incorrectly constructed. |

### 34. MAJOR — The Picker comparison is factually incorrect

[Picker et al., Table I and accompanying discussion](https://arxiv.org/pdf/2609.05626) list nine example WDs with respective ages in Gyr of

\[
7.720,\ 6.651,\ 4.200,\ 3.860,\ 3.507,\ 
3.396,\ 3.390,\ 3.360,\ 3.112.
\]

Their sum is

\[
39.196\ \mathrm{Gyr}.
\]

Their actual conservative exclusion argument considers 2.3 expected destructive encounters with an approximately \(1M_\odot\) object over 3 Gyr, corresponding to a 90% criterion.

The submitted computation

\[
10858.23136/27=402.1567
\]

is arithmetically correct.

Its denominator has been constructed by multiplying the illustrative object count by the adopted individual benchmark age.

Even dividing by the nine listed ages gives approximately 277.02, which still does not establish an equivalent improvement in constraint strength.

The 402.16-fold claim should be removed. The same applies to the 514.61-fold comparison until the Sidhu–Starkman risk exposure is established under common assumptions.

### 35. MAJOR — Material prior work is omitted

The priority matrix is incomplete even within the restricted physical topics.

At minimum, the following works need explicit discussion:

- [Wadekar & Farrar, gas-rich dwarfs as dark-matter probes](https://arxiv.org/abs/1903.12190).
- [Wadekar & Wang, decay and annihilation heating in Leo T](https://arxiv.org/abs/2111.08025).
- [Graham et al., White Dwarfs as Dark Matter Detectors](https://arxiv.org/abs/1805.07381).
- [Raj, Supernovae and superbursts by dark matter clumps](https://arxiv.org/abs/2306.14981).
- [Tubín-Arenas et al., eROSITA upper-limit methodology](https://arxiv.org/abs/2401.17305).

These references do not establish that every proposed AQN-specific application has already been published. They invalidate the submission's claim of complete equation-level positioning.

### 36. MINOR — Literature timestamps and version identification need clarification

The listed dates generally correspond to first arXiv submission dates, while many entries name later versions.

For example, the Jiang v2 and Murthy v2 records were revised substantially later than their displayed dates.

The bibliography should distinguish initial posting, audited version, revision date and journal publication status.

### Priority verdict

I find credible potential originality in the combination of external-dwarf surface brightness, AQN closure comparisons and composition-sensitive WD phenomenology.

I cannot certify any global-first claim from the submitted evidence.

**Zero uncredited prior overlap is not established. Zero textual banned-word hits is confirmed only within the stated lexical scan.**

---

# 7. Reproducibility and verification architecture

### 37. BLOCKER — The computational package is not dependency-complete

The authoritative scripts reference inputs outside the frozen deliverable.

| Location | Dependency problem |
|---|---|
| P2 line 67 | Unmanifested Seat-1 data loader |
| P2 lines 1176 and 1399–1401 | Older common-specification JSON and NPZ inputs |
| P2 lines 1411–1412 | Imported Fornax published amplitudes |
| P2 lines 1422–1424 | Imported Leo T luminosity ceiling |
| P3 lines 51–58 | Absolute paths and unmanifested engine dependency |
| P3 line 375 | Comparison references an expressly excluded older Seat-5 verification product |
| P5 lines 1092–1094 | Same imported luminosity ceiling as Seat 2 |
| P5 lines 3411–3417 | Additional earlier comparison inputs |

I identified the prohibited dependency through the authoritative source code only. I did not open the prohibited draft.

The original entrypoints cannot be certified as independently reproducible from the listed Wave-2D package alone.

The raw manifest also contains generation and update timestamps without individual dataset retrieval timestamps, contrary to the strict G3 wording.

### 38. BLOCKER — G7 tolerances were relaxed after being pre-locked

The locked baseline requires relative error below \(10^{-6}\) across all deterministic physics and primary exclusion outputs.

P5 lines 1109–1112 instead implement

| Observable | Locked tolerance | Implemented tolerance |
|---|---:|---:|
| Low-temperature FS22 flux | \(10^{-6}\) | \(10^{-6}\) |
| All-temperature FS22 flux | \(10^{-6}\) | \(10^{-3}\) |
| Fixed-power Leo T temperature | \(10^{-6}\) | \(5\times10^{-5}\) |
| Fixed-power EUV fraction | \(10^{-6}\) | \(10^{-4}\) |

The dossier discloses discrepancies of \(6.54\times10^{-4}\), \(9.84\times10^{-6}\) and \(3.80\times10^{-5}\) respectively.

Disclosure is positive. The subsequently asserted strict pass remains incorrect.

The 17-row summary reports a selected subset of results that meet the chosen thresholds.

### 39. MAJOR — Published benchmark reproduction is inadequately established

The locked G4 criterion requires at least two literature benchmarks independently regenerated under their published inputs.

P2 lines 1128–1131 contain literal elastic limits of 11.2, 14.26 and 31.91. Seat 6's gate logic relies substantially on stored numbers and internal consistency checks.

The submitted evidence does not establish the required independently reproduced prior curves with a documented error budget.

### 40. MAJOR — The final blind score is procedurally invalid

P6 identifies itself as a final **unblinded** re-audit.

Its scoring logic around lines 875–881 constructs numerical scores from gate booleans.

The locked rubric explicitly requires independent scoring of anonymized deliverables.

An unblinded automated score computed from the same gate results cannot provide that independent evidence.

I therefore assign no independent evidentiary weight to the reported 90/100 or 10/10 GO outcome.

---

# 8. Independent disposition of the ten locked gates

Applying the submission's original strict binary requirements, including its explicit prohibition of partial passes:

| Gate | Internal decision | Independent decision | Reason |
|---|---|---|---|
| G1 — Spectral physics | PASS | **FAIL** | Shared Mie error and FS22 conservation residual |
| G2 — WD ignition and transport | PASS | **FAIL** | Missing transport, assumed composition multiplier and overstated theorem |
| G3 — Real-data provenance | PASS | **FAIL** | Missing per-dataset retrieval dates and proxy observations used for diffuse inference |
| G4 — Literature reproduction | PASS | **FAIL** | Two independently demonstrated benchmark reproductions missing |
| G5 — Confounder survival | PASS | **FAIL** | Unmarginalized capture, foreground and population uncertainties |
| G6 — Frequentist calibration | PASS | **FAIL** | Explicit undercoverage and estimator mismatch |
| G7 — Independent verification | PASS | **FAIL** | Relaxed tolerances and shared inputs |
| G8 — Priority | PASS | **FAIL** | Incorrect comparators and incomplete attribution |
| G9 — Physical honesty | PASS | **FAIL** | Unsupported exactness, refutation and exposure claims |
| G10 — Blind independent scoring | PASS | **FAIL** | Unblinded gate-derived score |

**Independent strict-gate outcome: 0/10 fully satisfied.**

This outcome follows from the submission's unusually demanding conjunctive gate definitions. It is compatible with the substantial number of individual numerical and catalog checks that passed.

---

# 9. Required revisions, in priority order

## Priority 0 — Withdraw unsupported headline claims

Before further journal circulation, withdraw or explicitly downgrade:

1. The 95% frequentist interpretation of the Leo T \(9.0449\times10^{-5}\) result.
2. The claim of complete actual-estimator calibration.
3. The observational interpretation of the thermal Leo T \(2.3353\times10^{-6}\) limit.
4. The exact 560-fold O/Ne discovery claim.
5. The universal mass-conservation no-go theorem.
6. The 402.16-fold and 514.61-fold comparative exposure claims.
7. The claimed refutation of Murthy et al. (2026).
8. The 17/17 universal precision declaration and 10/10 independent GO claim.

## Priority 1 — Rebuild the microphysical prediction

- Correct the magnetic Mie denominator.
- Validate against full complex-index Mie coefficients over the complete frequency domain.
- Split all quadratures at model transitions and demonstrate radial, spectral and angular convergence separately.
- Repeat spectral conservation tests for every radiation model.
- Derive or explicitly parameterize the collection probability, including current balance and any required dissipation.
- Propagate FZ, consistent suppression and FS22 through the same complete equilibrium and likelihood calculation.
- Normalize \(f_{\rm DM}\), the antimatter share, annihilation probability, \(g\) and thermal efficiency consistently.
- Implement the actual Sommer nonthermal spectral function.

## Priority 2 — Reconstruct astronomical likelihoods

### Leo T

Construct a spatially resolved or physically justified reduced gas model with consistent density, temperature, metallicity and ionization. Include radiative transfer, energy-dependent heating efficiency, recombination and a physically motivated nuisance distribution.

If adequate frequentist identification cannot be achieved, publish a conditional sensitivity diagram with explicit assumptions.

### SPARC and GALEX

Use matched resolved gas data where available. Propagate rotation-curve, gas-profile and inclination uncertainty. Re-estimate data-dependent weights and leverage caps inside each simulated analysis.

Perform foreground-only injections with realistic off-template star formation, dust and spatial correlations.

### eROSITA

Obtain actual photon and exposure products, apply masks, model the response and absorption, and evaluate a joint counts likelihood.

For Fornax, include the radial ICM structure and foreground covariance with genuinely distinguishable alternative spatial morphologies.

For Leo T, construct an aperture or extended-template likelihood with the correct thermal spectrum.

### Galactic poles

Reproduce the actual Murthy 2026 map selection and foreground regression. Use spatially blocked uncertainty estimation and explicitly test the residual common monopole.

## Priority 3 — Rebuild the WD analysis

1. Solve the stellar structure at the requested WD masses.
2. Document the ignition-threshold source tables and validate interpolation.
3. Compute or independently justify O/Ne trigger conditions.
4. Replace the fixed 560 multiplier with a composition-dependent calculation or sensitivity family.
5. Provide explicit pion, electromagnetic and CSC escape/deposition transport.
6. State the survival theorem with its minimal necessary assumptions.
7. Model mass, atmosphere, core composition, merger history and cooling-age uncertainty jointly.
8. Establish a statistically defensible survivor population likelihood.
9. Demonstrate mesh convergence of minimum cross sections and maximum masses.
10. Use adaptive event detection for ablation and ignition.

## Priority 4 — Replace the statistical acceptance tests

For every retained primary limit:

- Specify the data-generating process and the parameter being covered.
- Run the identical production estimator inside each realization.
- Evaluate coverage over fixed nuisance configurations, including adverse interior points.
- Test actual published boundaries and physically relevant alternatives.
- Report null discovery size separately from upper-limit coverage.
- Include model misspecification and foreground-only experiments.
- Calibrate anti-Macro limits independently.
- Preserve failed configurations alongside successful ones.

The number of simulations should be chosen to resolve the required coverage tolerance. Increasing the simulation count cannot repair an incorrect generating model.

## Priority 5 — Repair the publication package

Freeze all executable dependencies and independently reconstruct the dossier exclusively from immutable source values.

Add semantic provenance checks for each numerical claim, including its sample mask, units, benchmark mass, confidence construction and reference denominator.

Rebuild the priority matrix with the missing publications and distinguish genuine methodological novelty from additional applications of existing methods.

Commission a genuinely anonymized independent review after the physical and statistical revisions.

---

# 10. Final scientific judgment

Three findings merit serious continued attention.

**First**, the different electrosphere prescriptions produce large, reproducible changes in equilibrium temperature and predicted spectral brightness.

**Second**, external GALEX dwarf profiles exhibit potentially interesting sensitivity to the aggressive Coulomb-capture prescription, including throughout the independently tested 100–500 g range.

**Third**, the competition between envelope ablation and local ignition provides a useful conditional argument against ordinary gram-scale annihilating nuggets as WD ignition agents.

These are worthwhile research directions. Their present implementation cannot support the manuscript's advertised combination of calibrated exclusions, universal no-go results and priority claims.

The most promising publication strategy is a focused AQN radiation-and-calorimetry paper and a separate WD penetration-and-survival paper. Each requires its own physical validation and observational inference.

**Final disposition: REJECT & RESUBMIT — 41/100.**

The raw archive and numerous deterministic calculations survive independent scrutiny. The central scientific confidence claims do not.