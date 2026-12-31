# Track A — Seat A4 Round 4 Phase-1 Adversarial Attack Harness & Calibration Prep

- **Role**: Seat A4 — Red Team Adversary (Pre-Codex Acceptance Gatekeeper)
- **Date**: 2026-12-30
- **Prior Files Preserved Untouched**: `blind_redteam.md` (Wave 1), `wave2_confrontation.md` (Wave 2), `round3_redteam_audit.md` (Round 3).
- **Executable Attack Harness (CPU-only, $\le 4$ threads)**:
  - [`round4_adversarial_harness.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/round4_adversarial_harness.py)
  - [`round4_phase1_metrics.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/round4_phase1_metrics.json)
- **Target Acceptance Gate (Codex Referee Report, Sections 5.6 & 6)**:
  > *"Any formally excluded parameter interval MUST NOT yield a better fit when independently probed at skipped intermediate points!"* + zero nested-model violations ($\chi^2_{\rm free} \le \chi^2_{f_s=1}$) + true 2D finite-source integration + explicit ~73-day ellipsoidal modeling on `ULENS-0323` + airtight boundary/applicability conditions around $\operatorname{sgn} g'(u) = \operatorname{sgn}[\kappa(x)-\bar{\kappa}(x)]$.

---

## 1. Exact Singularity-Free 2D Image-Plane Polar Finite-Source Integrator (Calibrated to $1.78 \times 10^{-16}$)

To eliminate BOTH defects Codex flagged in A2's Round-3 solver (`detA >= 1e-2` clipping and 1D Gauss–Chebyshev chord approximation), we derived and implemented a completely independent **exact image-plane 2D polar finite-source integrator** (`build_exact_2d_polar_fs_table` in `round4_adversarial_harness.py`). By exact area conservation from the source disk $D(\vec{u}_0, \rho_*)$ to the image plane ($u\,du = |x|\,dx / |\mu(x)|$), for any axisymmetric lens $u(x) = x - m(|x|)/x$:
$$A_{\rm FS}(u_0;\,\rho_*) = \frac{1}{\pi\rho_*^2} \int_0^\infty \Delta\phi\!\left(|u(x)|;\,u_0,\rho_*\right)\,x\,dx,$$
where $\Delta\phi = 2\pi$ for $|u(x)| \le \rho_* - u_0$ and $\Delta\phi = 2\arccos\!\left(\frac{u(x)^2+u_0^2-\rho_*^2}{2|u(x)|u_0}\right)$ inside the annulus $|u_0 - \rho_*| < |u(x)| < u_0 + \rho_*$. Finding exact boundary crossings via `brentq` and applying $\sin^2$-mapped 16-point Gauss–Legendre on each smooth sub-interval eliminates ALL caustic singularities with **zero `detA` floor**:
- **Exact PSPL Verification**: $A_{\rm FS}(0;\,\rho_*=0.05) = 40.012498047485$ vs. exact $\sqrt{1+4/0.05^2}$ $\implies$ **relative error $= 1.78 \times 10^{-16}$** (IEEE-754 machine precision!).
- **Quantified Round-3 1D-Chord + Clipping Bias**: On `ULENS-0826` (`ThickHollowShell`, $\xi=0.30, \delta=0.35, \rho_*=0.01$), A2's 1D chord + `detA>=1e-2` cap deviates from exact 2D polar integration by up to **$\Delta A = 0.0389$ ($3.6\%$)** at the caustic $u = 2.5180$ ($A_{\rm 2D} = 1.1287$ vs. $A_{\rm 1D} = 1.0898$).

---

## 2. Independent Verification & Deepening of Codex's $\xi = 0.30$ Counterexample on `ULENS-0826` (`4511290951726598656`)

Using real Gaia DR4 G-band photometry ($N_G = 99$, calibrated $\sigma_{\rm sys} = 0.00000$) and independent Gould (2004) parallax projection:

| Test Case on `ULENS-0826` (`ThickHollowShell`, $\delta=0.35$) | Our Independent $\chi^2$ | Codex Reference $\chi^2$ | $\Delta\chi^2$ vs. PSPL ($100.29$) | Verdict |
| :--- | :---: | :---: | :---: | :--- |
| PSPL baseline ($f_s = 1$ / free blend) | **100.29167** / 100.29167 | 100.29166 | $0.00$ | Exact 7-digit match |
| Codex $\xi = 0.30$ ($f_s=1$) under 1D chord + `detA>=1e-2` | **96.21341** | 96.21211 | $-4.08$ | **Codex counterexample independently confirmed!** |
| Codex $\xi = 0.30$ ($f_s=1$) under **TRUE 2D polar ($\rho_*=0.01$)** (at Codex params) | 98.23223 | — | $-2.06$ | Survives exact 2D polar integration |
| Codex $\xi = 0.30$ ($f_s=1$) under **TRUE 2D polar ($\rho_*=0.01$)** (re-optimized) | **96.21584** | — | **$-4.08$** | **Confirmed under exact 2D polar FS!** ($t_0=2413.29, u_0=-0.6763, t_E=90.92$) |
| **NEW Deeper Counterexample at $\xi = 0.35$ (`free_blend`, TRUE 2D polar)** | **95.316** | — | **$-4.98$** | **Beats EVEN Codex's $\xi=0.30$!** |

### Dense 18-Point Adversarial Profile Scan (`ULENS-0826`, `ThickHollowShell d=0.35`, TRUE 2D Polar $\rho_*=0.01$)
Every point enforces strict nesting (`chi2_free <= chi2_fs1`, **0/18 nested violations**):
- **Allowed compact/grazing island**: $\xi \in [0.10, 0.30]$ ($f_s=1$: $\chi^2 = 96.21\text{–}99.77$) and $\xi \in [0.10, 0.35]$ (free blend: $\chi^2 = 95.32\text{–}99.76$).
- **Caustic-collision exclusion wall**: $\xi \in [0.40, 0.70]$ ($f_s=1$: $\chi^2 = 144.5\text{–}2298.0$; free blend: $\chi^2 = 106.3\text{–}201.6$).
- **CRITICAL DISCONTINUOUS EXTERIOR-PASS ISLAND at $\xi \in [0.80, 1.00]$**: $\chi^2(f_s=1) = \chi^2(\text{free}) = \mathbf{103.954\text{–}103.956}$!
  - Relative to PSPL (`100.29`), $\Delta\chi^2 = \mathbf{+3.66 < 3.841}$ (NOT excluded at 2-sided 95% CL relative to PSPL!), and relative to the $\xi=0.30$ global minimum (`96.21`), $\Delta\chi^2 = +7.74$! Any Round-4 code that reports a single contiguous bound $\xi < \xi_{95}$ without carefully preserving discontinuous islands around $\xi \in [0.75, 1.05]$ WILL BE KILLED in Phase 2!
- **Large-radius exclusion**: $\xi \ge 1.15$ ($\chi^2(f_s=1) = 155\text{–}4842$; $\chi^2(\text{free}) = 155\text{–}1204$).

---

## 3. Direct Lomb–Scargle & Joint-Fit Verification of `OGLE-BLG-ELL-010538` (~73-Day Ellipsoidal Variable) in `ULENS-0323` (`4055680099471023616`)

Directly auditing the real Gaia DR4 G-band photometry of `ULENS-0323` ($N_G = 84$, out-of-event $N_{\rm far} = 21$, raw baseline fractional RMS $= 2.71\%$ vs. median formal error $0.54\%$):
1. **Out-of-Event Lomb–Scargle Periodogram (`2,000`-shuffle permutation FAP at exact Gaia timestamps)**:
   - Ellipsoidal variables exhibit two maxima/minima per orbit, placing dominant sinusoidal power at $P_{\rm half} = P_{\rm orb}/2 \approx 36.5\,\text{d}$.
   - Inside $[34, 39]\,\text{d}$, we directly detect **$P_{\rm half} = 36.600\,\text{d} \implies P_{\rm orb} = 73.20\,\text{d}$** (normalized power $= 0.6390$, global 10–150 d permutation FAP $= 0.063$; alongside a Gaia scanning-law alias peak at $P_{\rm sin} = 20.90\,\text{d}$, power $= 0.7080$, FAP $= 0.014$).
2. **Direct Raw-Error Joint Fit (`PSPL` vs. `PSPL + 2-Harmonic Multiplicative Ellipsoidal Source` across all 84 real G transits)**:
   - `PSPL alone` (raw formal errors): $\chi^2_{\rm raw} = \mathbf{1169.42}$ ($\chi^2/\text{dof} = 14.99$).
   - `PSPL + 2-Harmonic Ellipsoidal` (**fitted $P_{\rm orb} = 72.962\,\text{d}$** — matching `OGLE-BLG-ELL-010538` to $<0.1\%$!): $\chi^2_{\rm raw} = \mathbf{457.85}$ ($\chi^2/\text{dof} = 6.27$).
   - **Improvement**: **$\Delta\chi^2 = +711.57$** for 5 extra parameters, with 2nd-harmonic semi-amplitude **$2.46\%$** and 1st-harmonic **$1.05\%$**!
   - **Phase-2 Attack Mandate**: Because `chi2/dof` STILL sits at `6.27` even after subtracting the 72.96-day 2-harmonic ellipsoidal wave (indicating spot evolution / higher harmonics / residual giant jitter), Seat A2's Round-4 `ULENS-0323` bounds MUST model the 73-day ellipsoidal modulation explicitly *and* calibrate residual red-noise uncertainty honestly — and MUST satisfy $\chi^2_{\rm free} \le \chi^2_{f_s=1}$ and $\chi^2_{\rm ellip+shell} \le \chi^2_{\rm shell}$ everywhere!

---

## 4. Five Pre-Armed Adversarial Stress-Tests for Seat A3's General $\operatorname{sgn} g'(u) = \operatorname{sgn}[\kappa(x)-\bar{\kappa}(x)]$ Theorem

When Seat A3 submits its Round-4 general theorem, Seat A4 will immediately test whether A3 explicitly proved/stated the boundary conditions defeating ALL FIVE verified counterexamples (`round4_adversarial_harness.py` Mission 2):

| ID | Adversarial Stress-Test | Verified Quantitative Result | Exact Hypothesis A3 MUST State & Enforce |
| :-: | :--- | :--- | :--- |
| **T1** | **Supercritical Monotonic Solid Core** (Gaussian $\xi=0.60$, $\rho'(r)<0, \kappa'(x)<0$ everywhere!) | Multi-image caustic jump drives $g(u)$ from **$-1.1857$ ($N_{\rm img}=3, u=0.498$)** up to **$+1.3017$ ($N_{\rm img}=1$)** $\implies$ huge $g'(u) > 0$ despite strictly monotonic density! | Strict **single-image / subcritical invertibility** ($u'(x) > 0$ everywhere on the probed radial interval) MUST be explicitly proved and observationally verified (e.g. absence of caustic discontinuities / $A(u)$ parity consistency). |
| **T2** | **Non-Hollow Bimodal Core+Ring** (Global max at $x=0$: $\kappa(0)=0.560 > \kappa_{\rm ring}=0.507$, strictly single-image $\min u'(x) = 0.183 > 0$) | Local annulus has $\kappa = 0.505 > \bar{\kappa} = 0.194 \implies$ **$\max g'(u) = +3.2044 > 0$** at $u=1.317$ ($g$ dips to $0.1286$ then rises to $0.3305$)! | $g'(u) > 0$ strictly certifies **local non-monotonicity of projected surface density ($\kappa > \bar{\kappa}$, hence $\Sigma'(b) > 0$ somewhere)** — NOT necessarily a hollow central cavity ($\rho(0)=0$)! |
| **T3** | **Dark Point-Mass BH + Finite Source ($\rho_* > 0$)** | $g_{\rm FS}(u)$ rises strictly from $g_{\rm FS}(0) = -(\rho_*^2+4)^{-1} < 0$ to positive $+0.35$, giving **$g_{\rm FS}'(u) > 0$ everywhere on $(0, u_{\rm peak})$** for a pure point mass! | Must require **BOTH $g(u) > 0$ AND $g'(u) > 0$** (plus upper bound on $\rho_*$ from photometry/spectroscopy). |
| **T4** | **Twin-Color Luminous Lens + FSPL** ($f_L \in [0.55, 0.70]$, $\rho_* \in [0.5, 2.0]$) | Produces **$g_{\rm obs}(0) > 0$**, **$g_{\rm obs}'(u) > 0$ (32%–58% dip)**, $\mathcal{C}\equiv 0$, zero chromaticity, AND $(1+g_{\rm obs}(0))^2/A_{\rm obs}(0) = 1.00 \pm 0.09$! | Must explicitly include **dark-lens condition ($f_L \ll 0.3$)** via post-event AO imaging, spectral single-star veto, or high mass ($M > 3\,M_\odot$). |
| **T5** | **Pure Point-Mass BH + Unmodeled Annual Parallax** ($\pi_{E,N}=0.30, t_E=120\,\text{d}, u_0=0.50$) | Naive straight-line susceptibility $g_{\rm app}(t) = \Delta\theta_\perp(t)/(\theta_E u_0)$ gives $g_{\rm app}(0) = 0.4444 < \max g_{\rm app} = 0.5049 \implies$ **fake $+12.0\%$ central dip ($g_{\rm app}'(u) > 0$)** on a pure BH! | Theorem applies **strictly in the parallax-corrected lens-source frame $\vec{u}_{\rm true}(t)$**; any observational test must propagate $(\pi_{E,N}, \pi_{E,E})$ covariance and $u_0 \leftrightarrow -u_0$ degeneracy! |

---

## 5. Phase-2 Execution Plan (Ready to Fire Immediately Upon A2 & A3 Delivery)

The moment Seat A2 and Seat A3 publish their Round-4 outputs, Seat A4 will run a full automated **Pre-Codex Executioner Pass**:
1. Load A2's Round-4 profile-likelihood JSON for `ULENS-0826` and `ULENS-0323` across every model (`ThinShell`, `ThickShell`, `l1_BosonStar`, etc.).
2. Assert **ZERO nested-model violations** ($\chi^2_{\rm free} \le \chi^2_{f_s=1} + 10^{-4}$ and $\chi^2_{\rm ellip+lens} \le \chi^2_{\rm lens} + 10^{-4}$).
3. Probe **20+ skipped intermediate $\xi$ midpoints** inside EVERY formally excluded interval using our independent exact 2D polar finite-source integrator + multi-start global optimization (`differential_evolution` + `Nelder-Mead`), explicitly trying to beat A2's 95% CL / $3\sigma$ thresholds.
4. Audit A3's general theorem statement and proof line-by-line against `T1`–`T5`, issuing a ruthless **PASS / BLOCK-BEFORE-CODEX** verdict.
