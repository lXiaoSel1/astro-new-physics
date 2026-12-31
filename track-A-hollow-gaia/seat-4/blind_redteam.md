# Track A — Seat A4 Blind Red Team Adversary Memo (Wave 1)

- **Role**: Seat A4 — Blind Red Team Adversary (Track A: *Hollow & Transparent Macroscopic Quantum Objects in Gaia DR4*)
- **Date**: 2026-12-30
- **Blindness Status**: STRICTLY BLIND (did NOT read Seat A2, Seat A3, Seat A5, or Seat A6; attacked the Mother Problem purely from first principles + Gaia DR4 observational specifications + independent numerical calculations).
- **Reproducible Verification Code & Artifacts (CPU-only, $\le 4$ threads)**:
  - `d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4\redteam_kill_suite.py`
  - `d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4\redteam_deep_audit.py`
  - `d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4\redteam_metrics.json`
  - `d:\AIForMath\projects\astro-new-physics\track-A-hollow-gaia\seat-4\redteam_deep_metrics.json`

---

## Executive Verdict (Brutally Honest Bottom Line)

| Sub-Hypothesis | Overall Wave-1 Red Team Verdict | Deadliest Single Killer | Does Anything Narrowly Survive? |
| :--- | :--- | :--- | :--- |
| **A1. Hollow-Shell / Transparent Macro-Quantum Microlensing in Gaia DR4 (`vari_microlensing`, 1,360 events)** | **95% KILLED** (Physics Existence + Gaia Cadence/Selection-Bias Catch-22) | **Double Execution**: (1) No stable hollow macro-quantum object exists at $C \equiv GM/(R_s c^2) \sim 10^{-9}$ ($R_s \sim 1\text{–}20\text{ AU}$) without violating fission stability, rearrangement/hydrostatics, dynamical decay ($t_{\rm dyn}\sim 1\text{ yr}$), superradiance, or mirror-DM abundance; (2) In Gaia DR4 alone, $>90\%$ of events have median $\Delta\chi^2_{\rm FSPL} \lesssim 5$, while bright slow events ($G\le 14.5, t_E \gtrsim 100\text{ d}$) have $\chi^2_{\rm PSPL, red} > 10^3$ and get **ejected by `vari_microlensing`'s PSPL cuts**. | **YES — ONE narrow observational discriminant** (assuming a hypothetical stable shell/core): **Super-PSPL positive astrometric jump** ($\delta_c > 0$, up to $+0.78\,\theta_E$, *opposite in sign* to FSPL's $\delta_c < 0$ inside $y < \rho$) + strictly radial, time-symmetric shift (breaking 2L1S), **ONLY** for $G \lesssim 15, t_E \gtrsim 80\text{ d}, \theta_E \gtrsim 2\text{ mas}$ with external ground photometry + unfiltered Gaia epoch astrometry. |
| **A2. Retrograde Precession / Penetrating-Halo Anomalies in Gaia DR4 (`bh_two_body_orbit`, 126 systems)** | **99% KILLED** (Birkhoff/Shell Theorem + Fisher Sensitivity + Dynamical Friction + Polar Inner-Binary Mimic) | **Quadruple Execution**: (1) GR precession is **$10^3\text{–}3\times 10^5\times$ below** Gaia DR4's 13-parameter astrometric Fisher precision ($\sigma_{\Delta\omega} \sim 3^\circ\text{–}14^\circ$); (2) Non-penetrating hollow shells ($R_s < r_{\rm peri}$) give **identically zero** precession by Birkhoff/Newton, while penetrating shells give wildly non-Keplerian billiard orbits ($-138^\circ/\text{orbit}$), rejected by `bh_two_body_orbit`; (3) Required $f_{\rm ext} \ge 0.6\%$ inside $2\text{ AU}$ suffers dynamical friction destruction in **$\tau_{\rm DF} = 0.2\text{–}42\text{ yr}$**; (4) A **polar inner compact binary** ($i_{\rm mut} \approx 80^\circ\text{–}90^\circ$) mimics $-5^\circ\text{ to }-17^\circ$ **pure retrograde precession with ZERO CM acceleration**. | **ONLY via non-Gaia-DR4-only follow-up**: multi-year $\sim\text{m/s}$ RV monitoring (ESPRESSO/HARPS) + Gaia DR4+DR5 ($10\text{ yr}$) on tight eccentric binaries ($P \sim 20\text{–}200\text{ d}$) to push below $f_{\rm ext} \sim 10^{-4}$ while simultaneously excluding inner-binary $2f_{\rm in}$ RV harmonics, CM drift, and nodal/eccentricity drift ($\dot{\Omega}=\dot{i}=\dot{e}=0$). |

---

## Universal Research Ruler (Wave 1 Pass)

- **Prediction (Red Team Null Hypothesis)**: Neither `gaiadr4.vari_microlensing` (1,360 events, 66 months, ~40–80 epochs) nor `gaiadr4.bh_two_body_orbit` (126 entries, 26 solid BHs) can robustly establish a hollow/transparent macro-quantum object over standard astrophysics (FSPL, 1L2S, 2L1S, opaque occultation, inclined triples, inner compact binaries), and no known stable UV-complete field-theoretic hollow shell populates the required $R_s \sim 1\text{–}20\text{ AU}$, $M \sim 0.1\text{–}30\,M_\odot$ parameter island.
- **Evidence (Verified Computationally in `seat-4/`)**: Exact thin/thick hollow-shell lensing solver; exact Gauss-Legendre uniform-disk FSPL photometry & astrometry; exact Witt (1990) degree-5 polynomial 2L1S binary-lens photometry & astrometry; 30-seed Gaia DR4 cadence Monte Carlo; direct `solve_ivp` ODE orbit integrations; full 13-parameter Gaia DR4 AL astrometric Fisher matrix; exact quadrupole secular triple & dynamical friction calculations.
- **Judgment Update**: Both hypotheses are **nearly dead as originally posed against bare Gaia DR4 catalog tables**, *except* for one genuinely non-trivial astrometric-sign degeneracy breaker in Sub-Hypothesis 1 (hollow shell $\delta_c > 0$ vs. FSPL $\delta_c < 0$, discovered directly from our exact numerical solver!) that survives *only* in bright, long, high-$\theta_E$ events outside strict PSPL cuts and *only* if a physically viable extended-lens candidate is supplied.
- **Next Decisive Action (Wave 2 Confrontation)**: When Blue Team's (Seat A2) frozen draft arrives, audit whether Seat A2 (a) silently violated the thin-shell fission/hydrostatic no-go or super-Planckian/dynamical-timescale bounds, (b) tested its claimed signature against FSPL *astrometry*, 1L2S, 2L1S, opaque occultation, and Gaia's 1D AL scanning-law sparsity, and (c) accounted for the full 13-parameter astrometric covariance, Birkhoff/billiard dichotomy, dynamical friction, and polar inner-binary retrograde mimics.

---

## PART I: Merciless Kill-Test of Sub-Hypothesis 1
### (*Hollow-Shell & Transparent Macro-Quantum Microlensing in Gaia DR4 `vari_microlensing`*)

### 1.1 Exact Hollow-Shell Lensing Physics & The Razor-Thin Parameter Window

Consider a spherically symmetric uniform-density hollow shell of mass $M$, outer radius $R_s$, inner radius $R_{\rm in} = f_{\rm in} R_s$, and dimensionless radius $r_s \equiv R_s / R_E$, where for Galactic microlensing ($x \equiv D_L/D_S$):
$$R_E = \sqrt{\frac{4 G M D_L (1 - x)}{c^2}} = 4.036\,\text{AU}\,\left(\frac{M}{1\,M_\odot}\right)^{1/2}\left(\frac{D_L}{4\,\text{kpc}}\right)^{1/2}\left(\frac{1-x}{0.5}\right)^{1/2}.$$
The exact Abel-projected dimensionless enclosed mass $m(x) \equiv M_{2\rm D}(< x R_E)/M$ is:
$$m(x) = \frac{m_{\rm sph}(x; r_s) - f_{\rm in}^3\,m_{\rm sph}(x; f_{\rm in} r_s)}{1 - f_{\rm in}^3}, \qquad m_{\rm sph}(x; R) = \begin{cases} 1 - \left[1 - (x/R)^2\right]^{3/2}, & |x| < R, \\ 1, & |x| \ge R, \end{cases}$$
which reduces in the thin-shell limit ($f_{\rm in} \to 1^-$) to $m(x) = 1 - \sqrt{1 - (x/r_s)^2}$ for $|x| < r_s$ and $1$ for $|x| \ge r_s$, with surface convergence $\kappa(x) = \frac{1}{2x}\frac{dm}{dx}$. Solving $y = x - m(|x|)/x$ for all real roots $x_i(y)$ yields total magnification $A(y) = \sum_i |\frac{x_i}{y}\frac{dx_i}{dy}|$ and radial centroid shift $\delta_c(y) = \frac{\sum_i A_i x_i}{\sum_i A_i} - y$ (in units of $\theta_E$).

**Computed Exact Parameter Window (`redteam_kill_suite.py` Module 2A, $y \in [0.05, 2.5]$):**

| $f_{\rm in} = R_{\rm in}/R_s$ | $r_s = R_s/R_E$ | $\kappa_{\max}$ | $A_{\max}$ ($y\ge 0.05$) | $\max|\Delta A / A_{\rm PSPL}|$ | $\max|\Delta\delta_c / \theta_E|$ | Regime Verdict |
| :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| 0.80 | 0.15 | 81.67 | 20.02 | **0.1%** | **0.0024** | **DEAD** (indistinguishable from PSPL) |
| 0.80 | 0.30 | 20.42 | 20.05 | **1.4%** | **0.0217** | **DEAD** (indistinguishable from PSPL) |
| 0.80 | 0.50 | 7.35 | 20.48 | 55.7% | 0.8435 | Anomalous window (caustic active) |
| 0.80 | 1.00 | 1.84 | 40.50 | 573.5% | 0.8274 | Anomalous window (caustic active) |
| 0.80 | 1.30 | 1.09 | 54.54 | 2450.3% | 0.5417 | Anomalous window (caustic active) |
| 0.80 | 1.80 | 0.57 | 9.83 | 652.5% | 0.2086 | Weak smooth (no caustic, $\kappa_{\max}<1$) |
| 0.80 | 3.50 | 0.15 | **1.25** | 94.5% | 0.2828 | **DEAD** (subcritical $A_{\max} < 1.34$) |
| 0.98 | 0.30 | 53.72 | 20.06 | **2.1%** | **0.0294** | **DEAD** (indistinguishable from PSPL) |
| 0.98 | 1.00 | 4.84 | 62.58 | 1637.7% | 0.7248 | Anomalous window (caustic active) |
| 0.98 | 3.50 | 0.40 | **1.14** | 94.6% | 0.2948 | **DEAD** (subcritical $A_{\max} < 1.34$) |

**Why $r_s \le 0.30$ is Killed by Birkhoff/Gauss Lensing Blindness:** For a point mass, the outer image ALWAYS sits at $x_+ \ge 1 > r_s$ and NEVER probes the shell. The minor image $|x_-|$ only enters $r_s$ when $y > r_s^{-1} - r_s$, where its magnification is already $A_- \sim y^{-4} \sim r_s^4 \lesssim 10^{-2}$. Conversely, for $r_s \ge 3.5$, the shell is subcritical ($\kappa_{\max} < 0.4$) and never exceeds the standard $A \ge 1.34$ ($u_0 \le 1$) microlensing trigger. **Every observable hollow-shell lensing effect is locked into the razor-thin window $0.4 \lesssim R_s / R_E \lesssim 2.5$.**

---

### 1.2 Fundamental Physics Killers: No Known Stable Hollow Quantum Object Populates $R_s \sim R_E$

Placing $R_s = R_E(M; 4\text{ kpc}, 8\text{ kpc})$ across $M \in [10^{-3}, 100]\,M_\odot$ forces extreme ultra-dilute macro-physics (`redteam_kill_suite.py` Module 1):

| $M\,(M_\odot)$ | $R_E$ (AU) | $\theta_E$ (mas) | Compactness $C = GM/(R_E c^2)$ | Mean Density $\bar{\rho}$ ($\text{g cm}^{-3}$) | Free-Fall $t_{\rm dyn}$ (yr) | Dilute BS $m_\phi$ (eV) | Gauged Q-Shell $m_\phi^{\min}$ (GeV, $\alpha_D=10^{-2}$) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $10^{-3}$ | 0.128 | 0.032 | $7.73 \times 10^{-11}$ | $6.82 \times 10^{-8}$ | 0.229 | $3.70 \times 10^{-12}$ | $1.07 \times 10^{13}$ |
| $0.1$ | 1.276 | 0.319 | $7.73 \times 10^{-10}$ | $6.82 \times 10^{-9}$ | 0.726 | $1.17 \times 10^{-13}$ | $3.40 \times 10^{13}$ |
| $1.0$ | 4.036 | 1.009 | $2.45 \times 10^{-9}$ | $2.16 \times 10^{-9}$ | 1.290 | $2.08 \times 10^{-14}$ | $6.04 \times 10^{13}$ |
| $10$ | 12.76 | 3.191 | $7.73 \times 10^{-9}$ | $6.82 \times 10^{-10}$ | 2.295 | $3.70 \times 10^{-15}$ | $1.07 \times 10^{14}$ |
| $30$ | 22.11 | 5.526 | $1.34 \times 10^{-8}$ | $3.94 \times 10^{-10}$ | 3.020 | $1.62 \times 10^{-15}$ | $1.41 \times 10^{14}$ |
| $100$ | 40.36 | 10.09 | $2.45 \times 10^{-8}$ | $2.16 \times 10^{-10}$ | 4.081 | $6.58 \times 10^{-16}$ | $1.91 \times 10^{14}$ |

#### Killer 1-A: Newtonian Thin-Shell Fission / Collapse No-Go Theorem (Kills Gauged Q-Shells!)
- **Assumptions Satisfied**: Any weakly gravitating ($C \sim 10^{-9} \ll 1$) gauged $U(1)_D$ Q-shell stabilized by scalar surface tension $\sigma > 0$ against dark Coulomb repulsion $\alpha_D Q^2/(2R)$ and Newtonian gravity $-G M^2/(2R)$ (Arodz & Lis 2009; Kleihaus et al. 2009; Tamaki & Sakai 2014).
- **Exact Obstruction**:
  1. *Electrostatic Ceiling ($e_D \Phi < m_\phi$)*: Preventing spontaneous discharge/superradiance caps total charge at $Q \lesssim m_\phi R_s/\alpha_D \implies M \approx m_\phi Q \lesssim m_\phi^2 R_s / \alpha_D$. At $\alpha_D = 10^{-2}$ and $M=1\,M_\odot, R_s = 4\text{ AU}$, this forces **GUT-scale scalars $m_\phi \ge 6.0 \times 10^{13}\text{ GeV}$**, giving wall thickness $\Delta R \sim m_\phi^{-1} \sim 3 \times 10^{-30}\text{ m}$ (an absurd aspect ratio $R_s/\Delta R \sim 10^{41}$!).
  2. *Exact Fission–Collapse Dichotomy*: The effective shell energy is
     $$E(R) = \omega_0 Q + 4\pi \sigma R^2 + \frac{\alpha_D Q^2 - G M^2}{2 R}.$$
     - If $\alpha_D Q^2 \le G M^2$: $E(R)$ has **NO minimum** at finite $R$ — the shell collapses monotonically to $R \to 0$.
     - If $\alpha_D Q^2 > G M^2$: Minimizing w.r.t. $R$ yields $R_* = \left[\frac{(\alpha_D - G m_\phi^2) Q^2}{16\pi\sigma}\right]^{1/3}$ and excess energy $E_{\rm excess}(Q) = E(R_*) - \omega_0 Q \propto Q^{4/3}$. Because $Q^{4/3}$ is **strictly convex**, splitting into two identical Q-shells of charge $Q/2$ ALWAYS lowers energy by:
       $$\frac{\Delta E_{\rm fiss}}{E_{\rm excess}} = 1 - 2^{-1/3} = \mathbf{20.63\%} > 0.$$
     This is the scalar-soliton Rayleigh instability: large-charge gauged Q-shells fragment via $\ell \ge 2$ non-radial modes into smaller solid Q-balls (Panin & Smolyakov 2019; Heefer et al.; Kinach et al. 2023–2024).
- **Conclusion Refuted**: Cosmologically long-lived ($\sim 10^{10}\text{ yr}$), stellar-mass, AU-radius gauged Q-shells.
- **What Remains Alive**: Only microscopic/low-charge gauged Q-balls below the fission threshold ($Q < Q_{\rm fiss}$), which have $R \ll R_E$ and act as exact point masses in microlensing.

#### Killer 1-B: Hydrostatic & Rearrangement No-Go (Kills Barotropic & Competing-Kernel Nonlocal Hollow States!)
- **Assumptions Satisfied**: Any static self-gravitating bosonic/fermionic fluid with attractive $1/r$ gravity plus short-range/contact/Yukawa repulsion (e.g., Thomas-Fermi-Choquard / repulsive-$\lambda|\phi|^4$ BEC / dark-atom gas).
- **Exact Obstruction**: Inside a hollow cavity ($r < R_{\rm in}$), $\rho = 0$ and $\nabla\Phi_g = 0$ by Newton's shell theorem. At the inner wall $r = R_{\rm in}^+$, $d\rho/dr > 0$, so for any barotropic EOS ($dP/d\rho > 0$), BOTH the pressure gradient $-\nabla P$ AND self-gravity $-\rho\nabla\Phi_g$ point **INWARD** into the cavity. Equivalently, by the Riesz symmetric decreasing rearrangement inequality, shifting mass inward strictly lowers gravitational energy without increasing local repulsive energy. **No static ground state of attractive gravity + short-range repulsion can be hollow.**
- **Conclusion Refuted**: Hollow ground-state competing-kernel / Thomas-Fermi-Choquard or repulsive-BEC stars.
- **What Remains Alive**: Solid monotonically decreasing cores (non-hollow!) OR non-ground-state / multi-field centrifugal states (attacked next).

#### Killer 1-C: Dynamical Instability & Superradiance/Cosmology Obstructions (Kills Excited, Rotating, $\ell$-Boson, and Dilute Boson Stars!)
- **Excited ($n \ge 1$) radial-shell boson stars & rotating ($\ell \ge 1$) toroidal boson stars**: Dynamically unstable to radial decay to the $n=0$ solid core or non-axisymmetric bar-mode instability (Sanchis-Gual et al. 2019, *PRL* 123, 221101) on the **free-fall timescale $t_{\rm dyn} = \sqrt{R_s^3 / (GM)} = 0.23\text{–}4.1\text{ yr}$** — **$10^9\text{–}10^{10}\times$ shorter than Galactic ages**.
- **Multi-field $\ell$-boson stars (Alcubierre et al. 2018)**: Creating a distinct hollow cavity ($R_{\rm in}/R_{\rm out} \gtrsim 0.5$) requires $\ell \gtrsim 5$, i.e. $N = 2\ell+1 \ge 11$ **exact degenerate $SU(N)$ scalar species** equally populated across all $m=-\ell\dots+\ell$ with zero $\ell=0$ occupation; moreover, to place $R \sim R_E$ for $M \in [10^{-3}, 0.1]\,M_\odot$ requires $m_\phi \sim \ell \sqrt{\hbar^2/(G M R_E)} \sim 5 \times 10^{-13}\text{ to }10^{-11}\text{ eV}$, directly colliding with **stellar-BH superradiance spin exclusions** ($[2\times 10^{-13}, 10^{-11}]\text{ eV}$).
- **Dilute solid ground-state boson stars ($n=0$, non-hollow)**: For $M = 1\,M_\odot, R_{99} \approx 4\text{ AU}$, $m_a = 2.08 \times 10^{-14}\text{ eV}$.
  - If QCD axion: requires $f_a = 3.35 \times 10^{20}\text{ GeV} = 27.5\,M_{\rm Pl}$ (**super-Planckian**, violating quantum gravity / WGC).
  - If string ALP ($\Omega_a h^2 = 0.12$ at $\theta_i \sim 1$): $f_a = 8.76 \times 10^{14}\text{ GeV}$, $M_{\rm crit}^{\rm attr} = 5.72\,M_\odot$, **but** the matter-radiation equality Jeans mass is $M_{J,\rm eq} = 1.83 \times 10^{-3}\,M_\odot$ (3 orders of magnitude below $1\,M_\odot$!), AND the density profile is **solid, NOT hollow** (produces no double-caustic horns; at $\sigma_{\rm BS}/R_E = 1.3$, 60-point 2% photometry is fit by FSPL with $\chi^2_{\rm red} = 1.77$ — see `redteam_deep_audit.py` Part 3B).

#### Killer 1-D: Mirror / Dark Stars Are Either Point-Like ($r_s \sim 10^{-3}$) or Rate-Killed ($< 0.4$ Events)!
- **Mirror main-sequence star ($1\,M_\odot, 1\,R_\odot$)**: $r_s = R_\odot / R_E = \mathbf{1.15 \times 10^{-3}}$. Fractional deviation from PSPL is $\mathcal{O}(r_s^4) = \mathbf{1.76 \times 10^{-12}}$ — **completely indistinguishable from a point-mass BH/star**.
- **Mirror red giant ($R \sim 1\text{ AU}$)**: Possesses a compact degenerate He/CO core ($R_{\rm core} \ll R_E$) inside a $r^{-2}$ envelope (NOT hollow!). Combining CMB/BBN ($\Delta N_{\rm eff} < 0.28$), Bullet Cluster SIDM bounds on dissipative atomic/mirror DM ($f_{\rm mirror} \lesssim 0.05$), giant phase lifetime fraction ($\sim 2\%$), and halo-to-disk microlensing optical depth ($\lesssim 0.3$) caps expected mirror red-giant events across all 1,360 Gaia DR4 events at:
  $$N_{\rm mirror\ RG} \le 1360 \times 0.05 \times 0.02 \times 0.3 = \mathbf{0.41\text{ events}}.$$

---

### 1.3 Observational & Mundane Mimic Kill-Tests in Gaia DR4 (`vari_microlensing`)

Even if we **suspend disbelief** and grant an un-killed hollow shell ($f_{\rm in} = 0.85, r_s \in [0.8, 1.5]$), we confront it with Gaia DR4's actual 66-month cadence (30 transit pairs = 60 epochs, 1D along-scan [AL] projection with random scan angles $\psi_k$, realistic Gaia $\sigma_G(G)$ and $\sigma_{\rm AL}(G)$) against **FOUR mundane mimics**: (i) Blended PSPL, (ii) Blended **Finite-Source Point-Lens (FSPL)** (exact Gauss-Legendre disk photometry + astrometry), (iii) Blended **Binary-Source Point-Lens (1L2S)** (exact flux-weighted centroid), and (iv) Exact **Binary-Lens (2L1S)** (Witt 1990 5th-degree polynomial photometry + 2D astrometry).

#### Quantitative Mimic Table A: 30-Seed Gaia DR4 Scanning-Law Monte Carlo (`redteam_deep_audit.py` Part 2, $u_0=0.25, f_{\rm in}=0.85$)
*(Asimov $\Delta\chi^2 = \chi^2_{\rm mimic} - \chi^2_{\rm shell}$; $\Delta\chi^2 < 9$ means mimic passes at $<3\sigma$; $\Delta\chi^2 > 25$ required for $5\sigma$ rejection of FSPL.)*

| Gaia DR4 Event Regime $(r_s, t_E, \theta_E, G)$ | Median $N_{\rm core}$ ($y < \max(r_s,1)$) | $P(N_{\rm core} \ge 4)$ | Median $\Delta\chi^2_{\rm PSPL}$ | Median $\Delta\chi^2_{\rm FSPL}$ | 90th-pct $\Delta\chi^2_{\rm FSPL}$ | $P(\Delta\chi^2_{\rm FSPL} > 25)$ | Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| Faint typical $(1.2, 30\text{ d}, 0.8\text{ mas}, G=17.5)$ | **2.0** | 40.0% | **0.1** | **0.1** | 10.9 | **10.0%** | **KILLED** by Gaia sparsity + FSPL/PSPL |
| Faint bulge $(1.2, 25\text{ d}, 0.8\text{ mas}, G=19.0)$ | **0–2** | $<25\%$ | **0.0** | **0.0** | $<3$ | **$<5\%$** | **100% KILLED** |
| Disk typical $(0.8, 50\text{ d}, 1.2\text{ mas}, G=16.0)$ | **2.0** | 46.7% | 5.8 | **4.7** | 202.8 | 26.7% | **KILLED** in $>73\%$ of scan phases |
| Disk typical $(1.2, 50\text{ d}, 1.2\text{ mas}, G=16.0)$ | **4.0** | 56.7% | 4.3 | **4.3** | 1335.7 | 30.0% | **KILLED** in $70\%$ of scan phases |
| Wide shell $(1.5, 50\text{ d}, 1.2\text{ mas}, G=16.0)$ | **4.0** | 60.0% | 4.9 | **4.9** | 204.8 | 20.0% | **KILLED** in $80\%$ of scan phases |
| **Golden bright BH-like** $(1.2, 100\text{ d}, 2.5\text{ mas}, G=14.0)$ | **6.0** | 76.7% | **402.7** | **402.7** | 18024.6 | **80.0%** | **SURVIVES FSPL**, hits **PSPL Selection Killer & 2L1S!** |

#### Killer 1-E: The `vari_microlensing` PSPL Selection-Bias Catch-22 & 2L1S Mimicry (`redteam_deep_audit.py` Part 3)
On a well-sampled bright golden hollow-shell event ($G=14, t_E=120\text{ d}, \theta_E=3.0\text{ mas}$, 15-day core cadence, 61 epochs):
- **PSPL Selection Killer**:
  - For $r_s = 1.0$: $\chi^2_{\rm PSPL, phot} = \mathbf{116,708}$ ($\chi^2_{\rm red} = \mathbf{2,084}$!).
  - For $r_s = 1.3$: $\chi^2_{\rm PSPL, phot} = \mathbf{76,275}$ ($\chi^2_{\rm red} = \mathbf{1,362}$!).
  - **Refuted Conclusion**: Searching *inside* `gaiadr4.vari_microlensing` (which applies PSPL+parallax model quality cuts to filter 1,360 events from millions of variables) suffers a fatal **selection-bias Catch-22**: any hollow-shell event bright and anomalous enough to beat FSPL/1L2S at $>5\sigma$ fails PSPL fit cuts by $\chi^2_{\rm red} \sim 10^2\text{–}10^3$ and is **ejected before entering `vari_microlensing`** (or pushed into binary-lens tables), whereas events soft enough to pass `vari_microlensing` are buried by FSPL/blending/parallax ($\Delta\chi^2 \lesssim 5$).
- **2L1S Binary-Lens Photometric Collapse**:
  - For $r_s = 1.0$, a mundane equal-ish binary lens ($s=0.39, q=0.92$) collapses $\chi^2_{\rm phot}$ by **$\sim 1000\times$** (from $116,708$ down to $118.4$ at $0.5\%$ $G=14$ photometry — equivalent to $\chi^2_{\rm phot} \approx 20$ at $G=16$ and $\approx 3$ at $G=17.5$!). In photometry alone, 2L1S mimics double-horned hollow shells almost effortlessly at typical $G \ge 16$ precision.

#### 1.4 Honest Survival Analysis: The ONE Discriminant That Survives Against FSPL/1L2S/2L1S!

Our exact numerical solver (`redteam_kill_suite.py` Module 2C) uncovered a genuinely sharp physical difference between a transparent hollow shell ($r_s \sim 1.2, f_{\rm in} = 0.9$) and a flat-top finite-source point lens (FSPL, $\rho = 1.2$):

| Impact $y$ | $A_{\rm shell}$ | $A_{\rm FSPL}$ | $A_{\rm PSPL}$ | $\delta_c^{\rm shell} / \theta_E$ | $\delta_c^{\rm FSPL} / \theta_E$ | $\delta_c^{\rm PSPL} / \theta_E$ | $N_{\rm img}$ (Shell) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.05 | 2.647 | 1.943 | 20.019 | **+0.0313** | **$-$0.0090** | +0.0250 | 1 |
| 0.20 | 2.793 | 1.941 | 5.075 | **+0.1294** | **$-$0.0362** | +0.0980 | 1 |
| 0.50 | 1.591 | 1.870 | 2.183 | **+0.7808** | **$-$0.0801** | +0.2222 | 1 |
| 0.80 | 1.266 | 1.782 | 1.532 | **+0.6770** | **$-$0.1044** | +0.3030 | 1 |
| 1.20 | 1.115 | 1.452 | 1.229 | **+0.5662** | **+0.0190** | +0.3488 | 1 |
| 2.00 | 1.030 | 1.085 | 1.061 | **+0.4142** | +0.2659 | +0.3333 | 1 |

**Why This Happens (Exact Lensing Topology)**:
1. **FSPL Sign Inversion (Mao & Witt 1998; Lee et al. 2009)**: When a giant disk ($\rho > 1$) overlaps the lens ($y < \rho$), the limb near $x=0$ forms an Einstein ring centered at $x=0 < y$, pulling the centroid **toward the lens ($\delta_c^{\rm FSPL} < 0$)**.
2. **Hollow-Shell Super-PSPL Positive Jump**: By Burke's odd-number theorem, for $r_s > 1$ outside the narrow radial caustic ring ($y \in [0.367, 0.437]$ here), the negative-parity minor image $x_-$ **vanishes**! Only the single outer image $x_+ = \frac{y+\sqrt{y^2+4}}{2}$ remains, producing a **massive positive astrometric excursion** $\delta_c^{\rm shell} = x_+ - y = \mathbf{+0.781\,\theta_E}$ at $y=0.5$ (**$3.5\times$ larger than PSPL** and **opposite sign to FSPL**)!
3. **Breaking 2L1S**: In our `G=14, thE=3 mas` golden test, even after 2L1S collapses photometry, joint astrometry still yields $\Delta\chi^2_{\rm ast, 2L1S} = \mathbf{1,134\text{–}2,021}$ because a circular shell produces **strictly radial, time-symmetric** ($\delta\boldsymbol{\theta} \parallel \mathbf{y}$, zero tangential component) astrometric shifts, whereas caustic-crossing 2L1S lenses produce asymmetric tangential loops.
4. **Remaining Mundane Mimic Against Even This Signature — Opaque Finite Occulting Lens**: A dusty giant star or circumstellar opaque disk of radius $R_{\rm dust} \sim R_E$ ALSO occults the minor image $x_-$ and produces the **exact same** $\delta_c = x_+ - y = +0.78\,\theta_E$ outside $y > y_{\rm occ}$! Separating a transparent hollow shell from an opaque occulting lens strictly requires observing **unocculted, magnified, positive-shift transmission ($A > 1, \delta_c > 0$) inside the cavity** ($y < y_{\rm caust}$), where an opaque lens gives $A = 0$ (eclipse)!
5. **Exact Survival Conditions for Sub-Hypothesis 1**:
   - **Observational**: Must target events with $G \lesssim 15$, $t_E \gtrsim 80\text{ d}$, $\theta_E \gtrsim 2\text{ mas}$, **escaping `vari_microlensing` PSPL cuts** by combining dense external photometry (OGLE/KMTNet/ZTF/ASAS-SN) with unfiltered Gaia DR4 epoch astrometry, and testing the joint **(flat/double-horned photometry) + (no-eclipse cavity transmission) + (super-PSPL positive strictly radial $\delta_c > 0$)** signature.
   - **Theoretical**: Still requires solving Killers 1-A through 1-D — **no currently known stable microphysical model produces a hollow shell at $R_s \sim 10\text{ AU}, M \sim 10\,M_\odot$**.

---

## PART II: Merciless Kill-Test of Sub-Hypothesis 2
### (*Retrograde Precession & Penetrating-Halo Anomalies in Gaia DR4 `bh_two_body_orbit`*)

### 2.1 Exact GR Precession vs. Full 13-Parameter Gaia DR4 Astrometric Fisher Sensitivity

Over the $T_{\rm DR4} = 66\text{ months} = 2008.9\text{ d}$ ($5.5\text{ yr}$) baseline, a binary of total mass $M_{\rm tot} = M_{\rm BH} + M_*$, period $P$, semi-major axis $a$, and eccentricity $e$ executes $N_{\rm orb} = T_{\rm DR4}/P$ orbits and accumulates GR prograde precession:
$$\Delta\omega_{\rm GR, DR4} = N_{\rm orb}\,\frac{6\pi G M_{\rm tot}}{c^2 a (1 - e^2)}.$$
In contrast, an extended uniform dark halo enclosing mass $M_{\rm ext}(a) = f_{\rm ext} M_{\rm tot}$ inside $r=a$ induces **retrograde** precession (derived via Lagrange's planetary equations and verified to **1.84%** by direct `solve_ivp` ODE integration in `redteam_kill_suite.py` Module 3A: ODE $-0.08012\text{ rad/orb}$ vs. analytical $-0.08162\text{ rad/orb}$ at $f_{\rm ext}=0.01, e=0.5$):
$$\Delta\omega_{\rm halo, DR4} = -3\pi N_{\rm orb}\,f_{\rm ext}\sqrt{1 - e^2}.$$

We compute Gaia DR4's exact astrometric sensitivity $\sigma(\Delta\omega_{\rm DR4})$ via the **full 13-parameter Fisher matrix** (`redteam_deep_audit.py` Part 4), simultaneously fitting the 5 standard astrometric parameters $(\Delta\alpha_0, \Delta\delta_0, \varpi, \mu_\alpha, \mu_\delta)$ and 8 precessing orbital parameters $(a_1, e, P, T_0, \omega_0, \Omega, i, \dot{\omega})$ across 60 AL epochs over 66 months:

| Representative Gaia DR4 System | $P$ (d) | $N_{\rm orb}$ (5.5 yr) | $a$ (AU) | $a_1$ (mas) | $\Delta\omega_{\rm GR, DR4}$ (deg) | 13-Param $\sigma(\Delta\omega_{\rm DR4})$ (deg) | $\text{SNR}_{\rm GR}$ | Required $f_{\rm ext}$ ($5\sigma$) | Tidal $\Delta\omega_{\rm tide, DR4}$ (arcsec) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Gaia BH4-like** (ultra-short, $e=0.05$) | 1.88 | 1068.6 | 0.06 | 0.11 | $1.66$ | **2016.2** | **$8.2\times 10^{-4}$** | 1.75% | **9,971$''$ ($>1.7\times$ GR!)** |
| **Gaia BH17-like** (tight, $e=0.30$) | 21.65 | 92.8 | 0.34 | 0.51 | $3.54\times 10^{-2}$ | **52.3** | **$6.8\times 10^{-4}$** | 0.55% | $0.16''$ |
| **Gaia BH1** (benchmark, $e=0.45$) | 185.6 | 10.8 | 1.40 | 2.65 | $1.09\times 10^{-3}$ | **7.00** | **$1.6\times 10^{-4}$** | 0.67% | $3.6\times 10^{-5}\,''$ |
| **Gaia BH21-like** (closest, $d=200\text{ pc}$) | 400.0 | 5.02 | 2.33 | 11.01 | $2.90\times 10^{-4}$ | **3.11** | **$9.3\times 10^{-5}$** | 0.62% | $1.5\times 10^{-16}\,''$ |
| **Gaia BH16-like** (high-$e$, $e=0.90$) | 800.0 | 2.51 | 3.97 | 3.66 | $4.62\times 10^{-4}$ | **3.30** | **$1.4\times 10^{-4}$** | 2.79% | $0.38''$ |
| **Gaia BH2** (red giant, $e=0.52$) | 1277.0 | 1.57 | 4.96 | 3.82 | $4.62\times 10^{-5}$ | **13.73** | **$3.4\times 10^{-6}$** | 9.46% | $4.1\times 10^{-4}\,''$ |
| **Gaia BH15-like** ($37\,M_\odot$, $e=0.60$) | 2630.0 | 0.76 | 12.54 | 6.10 | $3.86\times 10^{-5}$ | **9.43** | **$4.1\times 10^{-6}$** | 14.3% | $1.4\times 10^{-4}\,''$ |
| **Gaia BH3** ($33\,M_\odot$ halo, $e=0.73$) | 4253.0 | 0.47 | 16.55 | 27.42 | $2.18\times 10^{-5}$ | **4.43** | **$4.9\times 10^{-6}$** | 12.7% | $1.8\times 10^{-6}\,''$ |

#### Killer 2-A: GR Precession Is Completely Unmeasurable Across All 126 Systems
- Even for the single highest-SNR wide system (Gaia BH1 / BH21), GR precession is **$6,000\text{–}300,000\times$ smaller** than Gaia DR4's astrometric precision ($\text{SNR}_{\rm GR} \in [3\times 10^{-6}, 8\times 10^{-4}]$).
- In the sole short-period outlier (Gaia BH4, $P=1.88\text{ d}$), astrometric $a_1 = 0.11\text{ mas}$ and tidal circularization ($e \to 0$) destroy astrometric $\dot{\omega}$ precision ($\sigma \sim 2000^\circ$), AND even with spectroscopic RV follow-up, **classical tidal apsidal motion** ($9,971'' = 2.77^\circ$ for $R_*=1.2\,R_\odot, k_2=0.02$) **swamps GR ($1.66^\circ$) by $1.7\times$**!
- Furthermore, when $N_{\rm orb} < 1.5$ (BH2, BH15, BH3), covariance with $(\mu_\alpha, \mu_\delta, P, T_0)$ inflates $\sigma(\Delta\omega_{\rm DR4})$ by **$4\text{–}8\times$** relative to a naive fixed-astrometry orbit fit!

---

### 2.2 Fundamental Physics Killers Against Penetrating Hollow Shells & Dark Halos in `bh_two_body_orbit`

#### Killer 2-B: Birkhoff/Newton Shell Theorem vs. Non-Keplerian Billiard Selection Catch-22 (`redteam_kill_suite.py` Module 3A)
- **Case 1: Non-Penetrating Hollow Shell ($R_s < r_{\rm peri} = a(1-e)$)**:
  - By **Birkhoff's Theorem** (and Newton's Shell Theorem), the exterior spacetime of a spherical hollow shell is **identically Schwarzschild**. Direct ODE integration for $R_s = 0.45a < r_{\rm peri} = 0.50a$ yields $\Delta\omega = \mathbf{+2.16 \times 10^{-11}\text{ rad/orb}}$ (exact numerical zero). **Zero precession, zero orbital anomaly, 100% indistinguishable from a BH.**
- **Case 2: Penetrating Hollow Shell ($R_s > r_{\rm peri}$)**:
  - Once the luminous star crosses $r = R_s$ into the cavity, gravitational acceleration drops to **zero**; the star coasts ballistically across the cavity in a straight line. Direct ODE integration for $R_s = 0.80a, e = 0.50$ yields **$\Delta\omega = -2.4175\text{ rad/orbit} = -138.5^\circ/\text{orbit}$** — a violently non-Keplerian polygonal rosette!
  - **Refuted Conclusion**: No penetrating hollow shell could ever pass Gaia DR4's static Keplerian `bh_two_body_orbit` goodness-of-fit pipeline (especially not the 26 solid BHs verified to m/s RV and $0.1\text{ mas}$ astrometric residuals).

#### Killer 2-C: Dynamical Friction Destruction & Dark-Matter Spike Deficit (`redteam_kill_suite.py` Module 3C)
To reach $5\sigma$ in Gaia DR4 astrometry requires **$f_{\rm ext} = M_{\rm ext}(a)/M_{\rm tot} \ge 0.62\%\text{–}14.3\%$** (i.e., $0.06\text{–}5\,M_\odot$ of dark mass distributed inside $r \lesssim 1.4\text{–}16\text{ AU}$!). Every physical dark-halo mechanism fails catastrophically:
1. **Chandrasekhar Dynamical Friction Catastrophe**: For a $1\,M_\odot$ star orbiting a $10\,M_\odot$ dark companion at $a = 2\text{ AU}$ through a dark particle/cloud halo of fractional mass $f_{\rm ext}$:
   - $f_{\rm ext} = 0.5\%$ (minimum detectable): **$\tau_{\rm DF} = 41.5\text{ yr}$** ($8.3 \times 10^{-9}$ of a $5\text{ Gyr}$ system age!).
   - $f_{\rm ext} = 5.0\%$: **$\tau_{\rm DF} = 4.1\text{ yr}$**!
   - $f_{\rm ext} = 50\text{–}100\%$ (full extended dark object): **$\tau_{\rm DF} = 0.2\text{–}0.4\text{ yr}$** (literally $<1$ orbit!).
   The star either spirals to the center or unbinds/clears the inner halo within **decades**, never surviving Gyr (note Gaia BH3's companion is an $\sim 11\text{ Gyr}$ old metal-poor giant!). Even for an ultralight wave/boson star where Chandrasekhar DF is wave-suppressed, a mass ratio $m_1/M_2 \sim 0.1$ injects $\Delta E/|E_{\rm BS}| \sim (m_1/M_2)^2 \sim 10^{-2}$ per pericenter passage into tidal/gravitational-cooling modes, disrupting or circularizing the system in $\ll 10^6\text{ yr} \ll \text{Gyr}$.
2. **Gondolo-Silk Adiabatic DM Spike**: For a $10\,M_\odot$ Galactic BH ($\rho_{\rm DM} = 0.4\text{ GeV cm}^{-3}, \sigma_v = 200\text{ km/s}$), $r_h = 0.2\text{ AU}$ and $M_{\rm spike}(<2\text{ AU}) = \mathbf{1.07 \times 10^{-18}\,M_\odot}$ ($f_{\rm ext} = 1.07 \times 10^{-19}$ — **17 orders of magnitude too small**).
3. **Maximally Optimistic Unstripped PBH $r^{-9/4}$ Primordial Dress**: Even ignoring Galactic tidal stripping and $10^{10}\text{ yr}$ of stellar clearing, $r_{\rm ta}(z_{\rm eq}) = 0.06\text{ pc} \implies M_{\rm dress}(<2\text{ AU}) = 0.014\,M_\odot$ ($f_{\rm ext} = 1.42 \times 10^{-3}$), which is STILL **$4.5\times$ below** Gaia DR4's $5\sigma$ astrometric threshold — and dynamical friction from the orbiting star wipes out that inner $2\text{ AU}$ dress in $\sim 150\text{ yr}$!

---

### 2.3 The Two Lethal Mundane Mimics of *Retrograde* Precession in `bh_two_body_orbit`

Even if an anomalous system among the 126 `bh_two_body_orbit` candidates (100 of which are *not* vetted solid BHs!) displays $-3^\circ\text{ to }-17^\circ$ of **retrograde** apsidal precession in DR4, TWO completely mundane hierarchical triple mechanisms easily produce it:

#### Mundane Mimic 2-A: Inclined Outer Third Body (von Zeipel–Lidov–Kozai Retrograde Precession)
- **Exact Quadrupole Secular Rate**:
  $$\dot{\omega}_{\rm in, 3B} = \frac{3}{4} n_{\rm in} \frac{M_3}{M_1+M_2}\left(\frac{a_{\rm in}}{a_{\rm out}\sqrt{1-e_{\rm out}^2}}\right)^3 \frac{1}{\sqrt{1-e_{\rm in}^2}}\left[2(1-e_{\rm in}^2) + 5\sin^2\omega_{\rm in}\left(e_{\rm in}^2 - \sin^2 i_{\rm mut}\right)\right].$$
  Whenever $\sin^2 i_{\rm mut} > e_{\rm in}^2 + \frac{2(1-e_{\rm in}^2)}{5\sin^2\omega_{\rm in}}$, $\dot{\omega}_{\rm in, 3B}$ is **strictly negative (RETROGRADE!)**.
- **Concrete Realizations (`redteam_kill_suite.py` Module 3D)**:
  - Optically invisible $0.5\,M_\odot$ M-dwarf/WD at $a_{\rm out}/a_{\rm in} = 6, i_{\rm mut} = 75^\circ$ around Gaia BH1 ($P=185.6\text{ d}$): **$\Delta\omega_{\rm DR4} = -1.66^\circ$** (retrograde).
  - $1.0\,M_\odot$ dark/faint tertiary at $a_{\rm out}/a_{\rm in} = 5, i_{\rm mut} = 75^\circ$ around Gaia BH1: **$\Delta\omega_{\rm DR4} = -5.73^\circ$** (retrograde).
  - $1.0\,M_\odot$ tertiary at $a_{\rm out}/a_{\rm in} = 5, i_{\rm mut} = 80^\circ$ around Gaia BH21-like ($P=400\text{ d}$): **$\Delta\omega_{\rm DR4} = -2.80^\circ$** (retrograde).
- **Assumptions Satisfied / What It Refutes**: Standard dynamically stable hierarchical triple (leading formation channel for Gaia BHs!). Refutes any claim that observed $\dot{\omega} < 0$ uniquely implies an extended dark halo.
- **Survival Test Against Mimic 2-A**: An outer tertiary induces a large **center-of-mass acceleration** ($\Delta V_{\rm CM} = 7.6\text{–}21.9\text{ km/s}$ in RV and $2.2\text{–}6.3\text{ mas}$ astrometric sagitta over 5.5 yr at $500\text{ pc}$!) plus secular $\dot{e}, \dot{i}_{\rm sky}, \dot{\Omega}_{\rm sky}$.

#### Mundane Mimic 2-B (THE ULTIMATE KILLER): Polar / Highly-Inclined *Inner* Compact Binary ($M_2 = M_{2a} + M_{2b}$) — ZERO CM Acceleration!
- **Exact Quadrupole Physics**: Replace the single BH $M_2$ by a tight dark compact binary (BH+BH, BH+NS, NS+NS, or faint M+M binary — the classic El-Badry/Nagarajan mimic!) of separation $a_{\rm in}$, mass-ratio factor $\eta = M_{2a} M_{2b}/M_2^2$, inclined at $i_{\rm mut}$ to the luminous star's orbit. Its oblate quadrupole $J_2 R^2 = \frac{1}{2}\eta a_{\rm in}^2$ drives secular precession:
  $$\Delta\omega_{\rm inner} = \frac{3\pi}{4}\,\eta\,\left(\frac{a_{\rm in}}{a_{\rm out}(1-e_{\rm out}^2)}\right)^2 \left(5\cos^2 i_{\rm mut} - 1\right) \quad \text{rad/orbit}.$$
  For **ANY mutual inclination beyond the critical inclination $63.43^\circ < i_{\rm mut} < 116.57^\circ$**, $(5\cos^2 i_{\rm mut} - 1) < 0 \implies$ **RETROGRADE PRECESSION WITH STRICTLY ZERO CENTER-OF-MASS ACCELERATION ($\mathbf{a}_{\rm CM} \equiv 0$)**! Moreover, at the polar limit $i_{\rm mut} \to 90^\circ$, $\cos i_{\rm mut} \to 0 \implies \dot{\Omega} = \dot{i} = \dot{e} = 0$ at quadrupole order — **a mathematical clone of a spherically symmetric extended dark halo in Gaia DR4 astrometry!**
- **Concrete Mardling-Aarseth-Stable Realizations (`redteam_deep_audit.py` Part 5)**:
  - $(5+5\,M_\odot) + 1\,M_\odot$, $P=185.6\text{ d}, e=0.40, a_{\rm in}/a_{\rm out}=0.10, i=85^\circ$: **$\Delta\omega_{\rm DR4} = -4.98^\circ$ (RETROGRADE)**, MA-stable ($10.0 > 6.1$), $t_{\rm GW} = 520\text{ Gyr}$, $\mathbf{a}_{\rm CM} \equiv 0$.
  - $(5+5\,M_\odot) + 1\,M_\odot$, $P=100\text{ d}, e=0.35, a_{\rm in}/a_{\rm out}=0.10, i=80^\circ$: **$\Delta\omega_{\rm DR4} = -7.48^\circ$ (RETROGRADE)**, MA-stable ($10.0 > 5.5$), $t_{\rm GW} = 99\text{ Gyr}$, $\mathbf{a}_{\rm CM} \equiv 0$.
  - $(3+3\,M_\odot) + 1\,M_\odot$, $P=50\text{ d}, e=0.35, a_{\rm in}/a_{\rm out}=0.10, i=85^\circ$: **$\Delta\omega_{\rm DR4} = -16.94^\circ$ (RETROGRADE)**, MA-stable ($10.0 > 5.6$), $t_{\rm GW} = 40\text{ Gyr}$, $\mathbf{a}_{\rm CM} \equiv 0$.
- **Honest Caveat & Survival Test Against Mimic 2-B**: Notice in `redteam_deep_audit.py` Part 5 that at $a_{\rm in}/a_{\rm out}=0.10$, the inner-binary GR suppression parameter is $\epsilon_{\rm GR} = 0.016\text{–}0.23 < 1$ (so the inner BH-BH binary undergoes Lidov-Kozai cycles unless $a_{\rm in}/a_{\rm out} \lesssim 0.03$, where $\epsilon_{\rm GR} = 1.99 > 1$ makes it completely LK-immune for $4.2\text{ Gyr}$ while yielding $\Delta\omega_{\rm DR4} = -0.45^\circ$). To distinguish a polar inner binary from a spherical dark halo requires **high-precision ground-based RV monitoring** ($\sim 1\text{–}10\text{ m/s}$ over multiple orbits to detect or rule out the short-period $2 f_{\rm in}$ quadrupole RV harmonic) AND multi-epoch **nodal/inclination stability ($\dot{\Omega}=\dot{i}=0$)** at $i_{\rm mut} \ne 90^\circ$.

#### Mundane Mimic 2-C: Giant-Star Convective Red Noise & Sub-Orbit Aliasing
- In `bh_two_body_orbit`, red giants (BH2, BH3, BH15) suffer convective photocenter jitter ($\sim 0.05\text{–}0.2\text{ mas}$) and RV jitter ($\sim 20\text{–}100\text{ m/s}$) on months-to-years timescales; over $N_{\rm orb} \le 2$ orbits, correlated red noise mimics secular $\dot{\omega}$.

---

## Master Summary Table: Kill-List, Mimics, & Exact Survival Requirements

| # | Target Claim | Killer / Mimic Class | Verified Quantitative Killing Blow | What Remains Alive (Exact Survival Regime) |
| :-: | :--- | :--- | :--- | :--- |
| **K1** | Hollow Q-shell at $R_s \sim R_E$ | Fundamental Physics (Charge Ceiling + Fission No-Go) | $e_D\Phi \le m_\phi \Rightarrow m_\phi \ge 6\times 10^{13}\text{ GeV}$ ($\alpha_D=10^{-2}$); $\Delta E_{\rm fiss}/E_{\rm excess} = 20.63\%$ for $\alpha_D Q^2 > GM^2$; collapse for $\alpha_D Q^2 \le GM^2$. | None in standard gauged Q-shell EFT at AU/stellar-mass scales. |
| **K2** | Hollow boson / nonlocal star at $R_s \sim R_E$ | Fundamental Physics (Rearrangement + $t_{\rm dyn}$ + Superradiance) | Barotropic ground state is strictly solid; excited/toroidal decay in $t_{\rm dyn}=0.23\text{–}4.1\text{ yr}$; $\ell$-boson stars need $N \ge 11$ degenerate scalars & hit BH superradiance at $M\lesssim 0.1\,M_\odot$; QCD axion needs $f_a = 27.5\,M_{\rm Pl}$. | Only fine-tuned solid ALP boson stars ($m_a\sim 10^{-14}\text{ eV}$, non-hollow!) or hypothetical new stabilization physics. |
| **K3** | Mirror star extended microlensing | Fundamental Physics (Radius + Abundance) | Mirror MS star has $r_s=1.15\times 10^{-3} \Rightarrow \Delta A/A \sim 10^{-12}$; mirror RG rate $\le 0.41$ events in 1,360 DR4 events. | Point-like mirror MS stars (indistinguishable from PBH/compact remnants via lensing alone). |
| **K4** | Hollow-shell lensing in `vari_microlensing` | Gaia Cadence + FSPL/1L2S + PSPL Selection Bias | Typical events ($G\ge 16, t_E\le 50\text{ d}$): median $\Delta\chi^2_{\rm FSPL} = 0.1\text{–}4.9$ ($70\text{–}95\%$ indistinguishable!). Golden events ($G=14, t_E=120\text{ d}$): $\chi^2_{\rm PSPL, red} = 1362\text{–}2084 \Rightarrow$ **rejected by `vari_microlensing` PSPL cuts**; 2L1S collapses $\chi^2_{\rm phot}$ by $1000\times$. | **ONLY** bright ($G\lesssim 15$), slow ($t_E\gtrsim 80\text{ d}$), large-$\theta_E$ ($\gtrsim 2\text{ mas}$) events outside PSPL cuts with external photometry + Gaia DR4 astrometry testing **super-PSPL positive radial shift ($\delta_c > 0$ vs. FSPL $\delta_c < 0$) + unocculted cavity transmission ($A>1$ vs. opaque disk $A=0$)**. |
| **K5** | GR precession in `bh_two_body_orbit` | 13-Param Astrometric Fisher Precision + Tides | $\sigma(\Delta\omega_{\rm DR4}) = 3.1^\circ\text{–}13.7^\circ$ vs. $\Delta\omega_{\rm GR} = 2\times 10^{-5}\text{–}10^{-3}\text{ deg}$ ($\text{SNR}_{\rm GR} \sim 10^{-6}\text{–}10^{-3}$). At $P=1.88\text{ d}$, tidal precession ($2.77^\circ$) beats GR ($1.66^\circ$). | None in Gaia DR4 astrometry. Requires multi-year m/s RV on tight eccentric systems ($P\sim 10\text{–}50\text{ d}$). |
| **K6** | Hollow shell / dark halo in `bh_two_body_orbit` | Birkhoff Theorem + Billiard Rejection + Dynamical Friction | $R_s < r_{\rm peri} \Rightarrow \Delta\omega \equiv 0$; $R_s > r_{\rm peri} \Rightarrow \Delta\omega = -138.5^\circ/\text{orb}$ (rejected by Keplerian fit); $f_{\rm ext} \ge 0.6\%$ suffers $\tau_{\rm DF} = 0.2\text{–}42\text{ yr}$; Gondolo-Silk spike $f_{\rm ext}=10^{-19}$; PBH dress $f_{\rm ext}=1.4\times 10^{-3}$ ($<5\sigma$ & cleared by DF). | Only ultra-tiny non-disruptive perturbations ($f_{\rm ext} \ll 10^{-4}$), totally invisible to Gaia DR4 astrometry. |
| **K7** | Retrograde $\dot{\omega}<0$ as dark-halo proof | Inclined Outer Tertiary & **Polar Inner Binary** Mimics | Outer tertiary ($M_3=0.5\text{–}1\,M_\odot$): $\Delta\omega_{\rm DR4} = -1.7^\circ\text{ to }-5.7^\circ$. **Polar inner BH-BH binary** ($i=80^\circ\text{–}85^\circ, a_{\rm in}/a_{\rm out}=0.10$): $\Delta\omega_{\rm DR4} = -5.0^\circ\text{ to }-16.9^\circ$ with **$\mathbf{a}_{\rm CM} \equiv 0$**, MA-stable, $t_{\rm GW} > 40\text{ Gyr}$! | Pure $\dot{\omega}<0$ survives *only* if joint RV+astrometry simultaneously proves $\mathbf{a}_{\rm CM}=0$, $\dot{e}=\dot{i}=\dot{\Omega}=0$, AND rules out $2f_{\rm in}$ inner-binary RV harmonics down to $\sim 1\text{ m/s}$. |

---

*End of Seat A4 Wave-1 Blind Red Team Memo. Preserved untouched for Wave-2 Blue Team confrontation.*
