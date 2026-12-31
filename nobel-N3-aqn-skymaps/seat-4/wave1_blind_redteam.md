# Seat N3-4 — Wave 1 Blind Red Team Adversarial Audit

- **Topic:** Topic N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Public Sky-Map Hunt & White-Dwarf Ignition
- **Seat Role:** Seat N3-4 (Blind Red Team Adversary — Counterexample & Failure-Mode Hunter)
- **Blindness Status:** Strictly blind in Wave 1 (zero reads of `seat-1`, `seat-2`, `seat-3`, `seat-5`, or `seat-6`; Charter only).
- **Executable Kill Suite:** `d:\AIForMath\projects\astro-new-physics\nobel-N3-aqn-skymaps\seat-4\wave1_blind_redteam.py`
- **Machine-Readable Audit Output:** `d:\AIForMath\projects\astro-new-physics\nobel-N3-aqn-skymaps\seat-4\wave1_redteam_results.json`
- **Compute Hygiene:** CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR_NUM_THREADS=2`), RAM `< 200 MB`, deterministic RNG seed `20261230`.

---

## Executive Kill-List & Survival Summary

| Front | Kill / Failure Mode | Assumptions Satisfied | Claimed Conclusion Refuted | What Remains Alive / Surviving Regime |
| :--- | :--- | :--- | :--- | :--- |
| **1A** | **Thermal Wien-Cutoff Kill of eROSITA `0.2–2.3 keV` Soft X-Rays** | Exact Forbes–Zhitnitsky $F_{\rm tot}(T) \propto T^{17/4}$ energy balance, neutral-HI induced-dipole Langevin limit ($R_{\rm pol} < R$), collisionless Coulomb focusing in Knudsen $> 10^{16}$ plasma, thermal charge balance ($|e\Phi| \le 20 T_{\rm AQN}$), AND absolute Dirac vacuum-sparking ceiling ($|e\Phi| \le 2 m_e c^2$) | Any thermal AQN electrosphere X-ray bound from eROSITA (`0.2–2.3 keV`) in dwarf HI or Fornax/Virgo ICM: Wien-suppressed by $10^{-1555}$ to $10^{-306}$ (charge-balance) and STILL $10^{-373}$ to $10^{-59}$ even at the unphysical Dirac ceiling. Reaching $f_{\rm eROSITA} = 10^{-3}$ requires $T_{\rm AQN} = 24.0\,\text{eV}$, i.e., $R_{\rm eff}/R \sim (1.1\text{–}3.9)\times 10^5$ ($|e\Phi| \sim 10^4\text{–}10^8 \times 2 m_e c^2$). | Only ultra-dense gas ($n \gtrsim 10^8\text{–}10^{12}\,\text{cm}^{-3}$, e.g. solar transition region / molecular shocks) reaches $T_{\rm AQN} \gtrsim 20\,\text{eV}$. Non-thermal IC-starlight from $30\,\text{MeV}$ $\pi^\pm \to e^\pm$ captures only $< 5.8\times 10^{-4}$ (Fornax) and $< 3.4\times 10^{-5}$ (dwarfs) of total $2 m_p c^2$ power. |
| **1B** | **Thermal Wien-Cutoff Kill of Neutral-HI GALEX FUV (`8.1 eV`) + Microphysical Systematic Envelope** | Same exact $F_{\rm tot}(T)$ balance in neutral dwarf HI (`Leo T`, `DDO 154`) and MW CNM; full microphysical grid over $g \in [0.1,0.9]$, $f_{\rm th} \in [0.05,0.9]$, $f_{\rm anti} \in [0.3,0.6]$, $\rho_{\rm CS} \in [2.3,10]\times 10^{14}\,\text{g/cm}^3$, and size spectrum $dN/dB \propto B^{-\alpha_B}$ | Any model-independent GALEX FUV bound in neutral dwarf HI: $T_{\rm AQN} \simeq 0.096\text{–}0.103\,\text{eV}$ gives $f_{\rm FUV} \sim 10^{-31}\text{–}10^{-29}$ (peaking instead in **Optical/NIR `0.5–3 eV`**!). Even at fixed $B=10^{25}$ and fixed $T_{\rm AQN}$, microphysics spans a **$911\times$** normalization envelope (**$4.2\times 10^4\times$** across $B \in [10^{23},10^{28}]$). | (i) **Optical/NIR (`0.5–3 eV`)** emission in neutral dwarf HI ($f_{\rm OptNIR} \approx 1.6\text{–}2.1\%$); (ii) **Ionized WIM** in dwarfs ONLY IF an explicit non-equilibrium charging mechanism beyond thermal charge balance is derived (even at the Dirac ceiling, DDO 154 WIM reaches $T_{\rm AQN} = 1.43\,\text{eV}$, $f_{\rm FUV} = 1.4\%$); (iii) **Non-thermal** $511\,\text{keV}$ / MeV $\gamma$ / IC-CMB (`2.9 eV` optical/NUV). |
| **2A** | **Cored-Dwarf GALEX FUV Degeneracy (DGL / Internal Dust Scattering + Kennicutt–Schmidt SF + Leo T Velocity Blending)** | Exact LOS projection of Burkert/ISO cored halos + exponential HI disks, plus $N_{\rm MC} = 500$ $\text{AQN} \equiv 0$ synthetic DDO 154 skies | Single-galaxy morphological separation of $\rho_{\rm DM} n_{\rm HI}$ from $N_{\rm HI}$ (DGL/scattering) and $N_{\rm HI}^{1.4}$ (KS SF) in cored dwarfs with $R_{\rm HI}/r_c \lesssim 0.6$: $r(\text{AQN}, N_{\rm HI}) = 0.944\text{–}0.999$, Fisher $\text{VIF} = 247\text{–}4.6\times 10^5$ ($\sigma$ inflation $16\times\text{–}675\times$). Omitting DGL+SF yields **`Z = +33.2`** (`100%` FPR $> 5\sigma$) on an $\text{AQN} \equiv 0$ sky! Unfiltered HI4PI on Leo T ($v_{\rm hel} = +35\,\text{km/s}$) leaks `99.96%` of MW HI/DGL. | (i) **Extended-HI dwarfs** ($R_{\rm HI}/r_c \gtrsim 1.5\text{–}2.0$, $\text{VIF} \lesssim 11.5$) or **cuspy NFW dwarfs** ($\text{VIF} \lesssim 4.8$); (ii) **Multi-dwarf cross-galaxy scaling** across matched-$N_{\rm HI}$ targets spanning wide $\rho_{\rm DM}/\Delta v$; (iii) Strict narrow velocity-sliced HI cubes (`20–50 km/s` for Leo T). |
| **2B** | **eROSITA Fornax Outskirts Morphological Degeneracy, Gas Clumping Over-Exclusion Bias & Unresolved BCG/XRB Floor** | Hydrostatic NFW + $\beta$-model Fornax sky ($N_{\rm MC} = 500$, $\text{AQN} \equiv 0$) with Nagai–Lau clumping $C(1.5\,r_{500})=2.13$, LHB+CGM+CXB (`18.5e-12`), SWCX gradient (`1.8e-12`), and NGC 1399 central cusp | Treating smooth $\beta$-model residuals as AQN signal/bound: $r(S_{\rm AQN}, S_{\rm brem}) = 0.9916$ ($\text{VIF} = 59.4$, rising to `199.8` with clumping). Because $3\beta = 1.65 < 3$, unmodeled clumping biases naive $A_{\rm AQN}$ to **`Z = -5.04`** (`97.2% < -3 sigma`), fabricating over-tight upper bounds if truncated at $A_{\rm AQN} \ge 0$, while a modest $25\times 10^{-12}$ unresolved BCG cusp biases naive fits to `+1.2 sigma` (`4.2%` FPR $>3\sigma$, scaling to `+9.6 sigma` at NGC 1399's observed central SB). | Only joint multi-component fits marginalizing over clumping $C(r)$, SWCX spatial gradients, CXB confusion floor, and BCG stellar/LMXB templates (which recover unbiased $Z = -0.06 \pm 0.97$ at $3.07\times$ wider SE) — and only for non-thermal X-ray models passing Front 1. |
| **3A/3B** | **WD Outer-Crust Complete Mass-Annihilation Evaporation & Momentum-Drag Stopping** | Exact Newtonian Chandrasekhar relativistic degenerate-electron ODE ($\mu_e=2$) for $M_{\rm WD} \in [0.60, 1.38]\,M_\odot$ + exact baryon-conservation ablation $dR/dr = (1-g)\rho/(4\rho_{\rm CS})$ | ALL WD thermonuclear ignition bounds for anti-AQNs in the entire Charter window $M_{\rm AQN} \in [10^{-3}, 10^3]\,\text{g}$ ($B \in [10^{21}, 10^{27}]$): a $B=10^{25}$ AQN ($\Sigma_{\rm evap} = 3.50\times 10^{10}\,\text{g/cm}^2$) completely vaporizes inside the outer H/He envelope at $\rho_{\rm evap} = 1.11\times 10^4\,\text{g/cm}^3$ (depth `78.8 km`, $1.5\% R_{\rm WD}$) in a $1.05\,M_\odot$ WD and $2.65\times 10^4\,\text{g/cm}^3$ (`33.0 km`) in a $1.33\,M_\odot$ WD — **$7200\times$ to $23,000\times$ short** of reaching $\rho = 10^7\,\text{g/cm}^3$! Reaching $\rho = 10^7\,\text{g/cm}^3$ requires $B \ge 1.19\times 10^{38}$ ($2.0\times 10^{14}\,\text{g}$, $1.05\,M_\odot$) or $B \ge 3.77\times 10^{36}$ ($6.3\times 10^{12}\,\text{g}$, $1.33\,M_\odot$). Even if $g \to 1$, momentum drag decelerates $v$ by $e^{-33000}$ to $v_{\rm term} = 3.6\,\text{km/s}$. | (i) **High-$\Sigma_X$ Elastic Macros** ($\Sigma_X = M_X/\sigma_X \gtrsim 10^{16}\,\text{g/cm}^2$, Sidhu & Starkman 2020); (ii) **Ultra-heavy AQNs** ($M \gtrsim 10^{12}\text{–}10^{14}\,\text{g}$); (iii) **Non-ignition WD anomalous heating** ONLY in ultra-dense DM regions ($\rho_{\rm DM} \ge 905\,\text{GeV/cm}^3$, e.g. Galactic Center $r \lesssim 1\,\text{pc}$; local solar-neighborhood heating is $4.4\times 10^{-4} L_{3000\text{K}}$). |
| **3C** | **Exact $(1-g)$-Independent Mass-Conservation Survival No-Go Theorem + Honest Pion/Gamma Stopping Audit** | Exact baryon conservation + Chandrasekhar $\Sigma_{\rm core}$ + PDG Carbon stopping columns ($\Sigma_{\rm stop}^\pi = 120$, $\Sigma_{\rm pair}^\gamma = 54.9$, $\Sigma_{\rm KN}^{2\text{MeV}} = 25\,\text{g/cm}^2$) | (a) **Self-audit correction:** Hadronic/EM secondaries do **NOT** escape $\lambda_{\rm trig}^{\rm CO}$ because $\ell_{\rm mfp}^{\pi,\gamma} = \Sigma/\rho_c \sim 2\times 10^{-7}\text{–}3\times 10^{-6}\,\text{cm} \ll \lambda_{\rm trig}^{\rm CO}$ (`3e-4–1.5e-2 cm`); ~30% axions + ~12% $\pi^+/\mu^+$ neutrinos escape ($f_{\rm dep} \approx 0.58$). (b) **Ironclad No-Go Theorem:** Even tuning $g \to 1$ (Leidenfrost cocoon) to survive to the core cancels $(1-g)$, $R_0$, and $\rho_{\rm CS}$ identically: $(dE/dx)_{\rm dep} \le 6 f_{\rm dep} M c^2 \rho_c / \Sigma_{\rm center}$. For $M = 10^3\,\text{g}$, this fails ignition by **$1.7\times 10^6\times$** ($1.05\,M_\odot$ C/O) and **$1700\times$** (hypothetical $1.33\,M_\odot$ C/O). Minimum surviving igniting mass is $M_{\min}^{\rm NoGo} = 1.74\times 10^9\,\text{g}$ ($1.05\,M_\odot$ C/O) and $1.69\times 10^6\,\text{g}$ (hypothetical $1.33\,M_\odot$ C/O). | Any annihilating macro-DM WD ignition bound MUST satisfy $M \ge M_{\min}^{\rm NoGo}(M_{\rm WD})$ AND $R_0 / \Sigma_{\rm evap}$ survival simultaneously (no loophole via $g \to 1$ or $\rho_{\rm CS}$ tuning). |
| **3D** | **Gaia DR3 O/Ne vs C/O Core Composition Trap (`M_WD > 1.05–1.08 M_sun`)** | Single-star super-AGB evolution boundary $M_{\rm WD} \approx 1.05\text{–}1.08\,M_\odot$ + Timmes–Woosley (1992) O/Ne vs C/O laminar flame scaling ($\lambda_{\rm trig}^{\rm ONe} \simeq 20\,\lambda_{\rm trig}^{\rm CO}$, $T_{\rm ign}^{\rm ONe} \simeq 1.4\,T_{\rm ign}^{\rm CO}$) | Applying naive C/O ignition thresholds to unverified Gaia DR3 massive WDs ($M_{\rm WD} > 1.08\,M_\odot$): underestimates $(dE/dx)_{\rm crit}$ by **$560\times$** (and $E_{\rm crit}$ by $\sim 1.1\times 10^4\times$), producing a **$560\times$ false exclusion** in $\sigma_X$ even for valid high-$\Sigma$ Elastic Macros! | Restrict conservative Gaia DR3 bounds strictly to **$M_{\rm WD} \le 1.05\,M_\odot$** ($\rho_c \le 3.87\times 10^7\,\text{g/cm}^3$), OR apply O/Ne thresholds above $1.05\,M_\odot$, OR restrict ultra-massive targets to individually verified C/O merger products with explicit C/O-fraction marginalization. |

---

## Front 1 — Microphysical AQN Suppressors, Electrostatic Upper Bounds & Wien-Cutoff Kill

### 1.1 Exact Electrosphere Energy Balance & Band-Fraction Calibration

From first principles (Forbes & Zhitnitsky 2008, PRD 78, 083505), the optically thin non-relativistic Thomas–Fermi positron/electron electrosphere radiates thermal bremsstrahlung flux per unit surface area:
$$F_{\rm tot}(T) = \frac{16}{3\pi} \alpha^{5/2} T^4 \left(\frac{T}{m_e}\right)^{1/4} = F_{\rm BB}(T) \cdot \frac{320}{\pi^3} \alpha^{5/2} \left(\frac{T}{m_e}\right)^{1/4}$$
At $T = 1\,\text{eV}$ ($11604.5\,\text{K}$), exact numerical evaluation gives:
- $F_{\rm BB}(1\,\text{eV}) = 1.02830 \times 10^{12}\,\text{erg}\,\text{cm}^{-2}\,\text{s}^{-1}$,
- $F_{\rm tot}(1\,\text{eV}) = 1.80563 \times 10^6\,\text{erg}\,\text{cm}^{-2}\,\text{s}^{-1}$ ($1.756 \times 10^{-6}\,F_{\rm BB}$),
- Spectral integral verification: $\int_0^\infty (1+x) e^{-x} h(x)\, dx = 62.1685$ (matching $\frac{16/3}{4/45} = 60$ within $3.6\%$).

Equating $F_{\rm tot}(T_{\rm AQN})$ to the annihilation heating flux per unit radiating area $4\pi R^2$,
$$F_{\rm heat} = \frac{1}{4}\left(\frac{R_{\rm eff}}{R}\right)^2 n_{\rm gas} v_{\rm rel} (2 m_p c^2)\, \kappa_{\rm th}, \qquad \kappa_{\rm th} \equiv (1-g) f_{\rm th},$$
yields the exact temperature thresholds required to keep the band radiative fraction $f_{\rm band}(T) \ge 10^{-3}$ (avoiding catastrophic Wien suppression):
- **GALEX NUV (`175–280 nm`, `4.43–7.08 eV`):** $T_{\rm req} = 0.5313\,\text{eV}$,
- **GALEX FUV (`135–175 nm`, `7.08–9.18 eV`):** $T_{\rm req} = 0.8620\,\text{eV}$,
- **eROSITA Soft X-ray (`0.2–2.3 keV`):** $T_{\rm req} = 23.964\,\text{eV}$.

### 1.2 Physical Audit of Electrostatic Enhancement $R_{\rm eff}/R$

A critical flaw in optimistic AQN X-ray/UV claims is invoking $R_{\rm eff}/R \gg 10^2$ via an energy-equality radius $Q\alpha/R_{\rm eff} = \frac{1}{2} m_p v^2$ without checking three first-principles plasma constraints:

1. **Neutral HI Has Zero Net Charge (Induced-Dipole Langevin Ceiling):** For atomic hydrogen ($\alpha_H = \frac{9}{2} a_0^3$), the orbiting capture radius is $R_{\rm pol} = (4 \alpha_H Q^2 e^2 / (m_p v^2))^{1/4}$. Across all neutral-HI environments (`Leo T`, `DDO 154`, `MW CNM`) under thermal charge balance, $R_{\rm pol}/R \in [0.0069, 0.0160] \ll 1$, so **$R_{\rm eff}/R = 1.000$ identically**.
2. **Collisionless Orbital Angular-Momentum Conservation in Ionized Gas:** In Fornax/Virgo ICM and dwarf WIM, the Spitzer proton–proton Coulomb mean free path is $\ell_{pp} \sim 1.9\times 10^{12}\text{–}4.3\times 10^{20}\,\text{cm}$, yielding **Knudsen numbers $\ell_{pp}/R_{\rm eff} = 7.7\times 10^{16}\text{–}1.9\times 10^{25}$** (100% collisionless; Debye length $\lambda_D \sim 3\times 10^3\text{–}1.2\times 10^6\,\text{cm} \gg R_{\rm eff}$). By exact energy and angular-momentum conservation, hyperbolic flybys only strike the core $r = R$ inside the Sommerfeld/Coulomb focusing cross-section:
   $$\left(\frac{R_{\rm eff}}{R}\right)^2_{\rm Coulomb} = 1 + \frac{2 |e\Phi(R)|}{m_p v_{\rm rel}^2}$$
   — scaling as $\sqrt{|e\Phi|}$, **NOT** linearly in $|e\Phi|$!
3. **Thermal Charge-Balance Cap & Absolute Dirac Vacuum-Sparking Ceiling:** Every captured proton injects $+e$ into a negatively charged anti-AQN ($-Q|e|$), neutralizing it unless positrons thermally boil off at rate $\propto e^{-|e\Phi(R)|/T_{\rm AQN}}$; steady-state charge balance therefore caps $|e\Phi(R)| \le \Lambda_{\rm boil} T_{\rm AQN}$ ($\Lambda_{\rm boil} \approx 20$). Even if charge neutralization is completely ignored, vacuum pair production / Dirac negative-continuum diving sets an absolute QED ceiling at $|e\Phi(R)| = 2 m_e c^2 = 1.022\,\text{MeV}$ ($Q_{\rm Dirac} = 1.60\times 10^8$ at $R = 2.25\times 10^{-5}\,\text{cm}$).

### 1.3 Quantitative Wien-Kill Table Across Six Real Environments ($\kappa_{\rm th} = 0.5$, $B = 10^{25}$)

| Environment | $n$ ($\text{cm}^{-3}$) | $v_{\rm rel}$ (km/s) | $x_e$ | Regime B: $T_{\rm AQN}$ (eV) | $R_{\rm eff}/R$ (Reg. B) | $\log_{10} f_{\rm eROSITA}$ (Reg. B) | $\log_{10} f_{\rm FUV}$ (Reg. B) | $\log_{10} f_{\rm OptNIR}$ (Reg. B) | Regime C (Dirac): $T_{\rm AQN}$ (eV) | $\log_{10} f_{\rm eROSITA}$ (Reg. C) | $(R_{\rm eff}/R)_{\rm req}$ (`eROSITA`, $f=10^{-3}$) | $|e\Phi|_{\rm req} / (2m_e c^2)$ (`eROSITA`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **Leo T (neutral HI)** | 0.20 | 15 | 0 | 0.1025 | 1.000 | **-844.5** | **-28.6** | -1.67 | 0.3207 | **-268.4** | $1.08\times 10^5$ | $1.34\times 10^4$ |
| **DDO 154 (neutral HI)** | 0.05 | 45 | 0 | 0.0958 | 1.000 | **-903.9** | **-30.6** | -1.80 | 0.2314 | **-372.8** | $1.25\times 10^5$ | $1.61\times 10^5$ |
| **DDO 154 (WIM)** | 0.05 | 45 | 1 | 0.0998 | 1.090 | **-867.7** | **-29.4** | -1.72 | 1.4267 | **-59.1** | $1.25\times 10^5$ | $1.61\times 10^5$ |
| **MW CNM (neutral HI)** | 1.00 | 220 | 0 | 0.2816 | 1.000 | **-306.0** | **-9.9** | -0.58 | 0.4683 | **-183.2** | $1.26\times 10^4$ | $3.94\times 10^4$ |
| **Fornax ICM ($r_{500}$)** | $5\times 10^{-4}$ | 450 | 1 | 0.0557 | 1.001 | **-1555.3** | **-53.5** | -3.25 | 0.2809 | **-306.8** | $3.95\times 10^5$ | $1.61\times 10^8$ |
| **Virgo ICM (outskirts)** | $3\times 10^{-3}$ | 800 | 1 | 0.0973 | 1.000 | **-890.1** | **-30.1** | -1.77 | 0.3742 | **-229.8** | $1.21\times 10^5$ | $4.77\times 10^7$ |

**Verdict on Front 1:**
1. **Thermal `0.2–2.3 keV` eROSITA X-rays from AQNs are DEAD in every dwarf galaxy and galaxy cluster.** Even at the unphysical Dirac vacuum-sparking ceiling, Wien suppression ranges from $10^{-373}$ to $10^{-59}$. Reaching $f_{\rm eROSITA} = 10^{-3}$ under collisionless focusing demands surface potentials $10^4\text{–}10^8 \times (2 m_e c^2)$!
2. **Non-Thermal Secondary X-Ray Loophole Check:** Relativistic $e^\pm$ ($E \approx 30\,\text{MeV}$, $\gamma = 58.7$) from $\pi^\pm \to \mu^\pm \to e^\pm$ lose energy overwhelmingly to Coulomb heating (`3.46e-10 eV/s` in Fornax, `3.28e-8 eV/s` in dwarfs) and IC off the CMB (`2.38e-11 eV/s`, producing **$2.91\,\text{eV}$ optical/NUV photons**, NOT X-rays). IC off $1\,\text{eV}$ starlight produces `4.6 keV` X-rays, but captures only $4.82\times 10^{-3}$ (Fornax) and $2.79\times 10^{-4}$ (dwarfs) of $e^\pm$ energy — i.e., **$< 5.8\times 10^{-4}$ (Fornax)** and **$< 3.4\times 10^{-5}$ (dwarfs)** of total $2 m_p c^2$ annihilation power!
3. **Thermal GALEX FUV (`8.1 eV`) in Neutral Dwarf HI is ALSO Wien-Killed:** $T_{\rm AQN} \approx 0.10\,\text{eV}$ puts $f_{\rm FUV} \sim 10^{-31}\text{–}10^{-29}$ (shifting the surviving thermal window into **Optical/NIR `0.5–3 eV`**, where $f_{\rm OptNIR} \approx 1.6\text{–}2.1\%$ in dwarfs and `26%` in MW CNM). GALEX FUV only turns on in **ionized WIM** if an explicit non-equilibrium charging mechanism sustains $|e\Phi| \gtrsim 0.12 \times (2 m_e c^2) \approx 120\,\text{keV}$ against proton neutralization (`Reff/R >= 107` in DDO 154 WIM).

### 1.4 Full Microphysical Systematic Uncertainty Envelope

Even at fixed $T_{\rm AQN}$ and fixed $B = 10^{25}$, bolometric emissivity scales as $\varepsilon \propto (1-g) f_{\rm th} f_{\rm anti} \rho_{\rm CS}^{-2/3} \langle B_{\rm eff} \rangle^{-1/3}$:
- **Conservative** ($g=0.90, f_{\rm th}=0.05, f_{\rm anti}=0.30, \rho_{\rm CS}=1.0\times 10^{15}$): **$2.76\times 10^{-3}\times$** benchmark (fixed $B=10^{25}$), or **$2.76\times 10^{-4}\times$** at $B_{\rm eff}=10^{28}$.
- **Optimistic** ($g=0.05, f_{\rm th}=0.90, f_{\rm anti}=0.60, \rho_{\rm CS}=2.3\times 10^{14}$): **$2.51\times$** benchmark (fixed $B=10^{25}$), or **$11.67\times$** at $B_{\rm eff}=10^{23}$.
- **Total systematic bracket:** **$911.1\times$** at fixed $B=10^{25}$, and **$4.23\times 10^4\times$** across $B \in [10^{23}, 10^{28}]$!
- **Size-Distribution Bias ($dN/dB \propto B^{-\alpha_B}$ on $[10^{23}, 10^{28}]$):** Replacing mass-weighted $\langle B_{\rm eff} \rangle = (\langle B \rangle / \langle B^{2/3} \rangle)^3$ with number-averaged $\langle B \rangle$ overestimates emissivity by **$1.93\times$ ($\alpha_B=1.2$)**, **$2.65\times$ ($\alpha_B=1.5$)**, and **$1.74\times$ ($\alpha_B=2.0$)** (e.g. at $\alpha_B=1.5$, $\langle B \rangle = 3.16\times 10^{25}$ while $\langle B_{\rm eff} \rangle = 5.91\times 10^{26}$!).

---

## Front 2 — Astrophysical Sky-Map Confounders (Synthetic $\text{AQN} \equiv 0$ Skies)

### 2.1 GALEX FUV Cored-Dwarf Degeneracy (`DGL` / Internal Dust Scattering + Kennicutt–Schmidt SF)

Inside a cored DM halo (Burkert or ISO, preferred by SPARC rotation curves for gas-rich dwarfs like DDO 154, NGC 3109, IC 1613, WLM), $\rho_{\rm DM}(r) \approx \rho_0$ is nearly flat inside $r_c$, making the projected AQN profile $I_{\rm AQN}(R) \propto \int \rho_{\rm DM} n_{\rm HI}\, dz$ nearly collinear with both linear $N_{\rm HI}(R)$ (internal dust-scattered UV + foreground DGL cirrus) and $N_{\rm HI}^{1.4}(R)$ (outer-disk Kennicutt–Schmidt star formation):

| Halo Profile | $R_{\rm HI}/r_c$ | Pearson $r(I_{\rm AQN}, N_{\rm HI})$ | $\text{VIF}$ (given $\{1, N_{\rm HI}\}$) | $\sigma$ Inflation (DGL only) | $\text{VIF}$ (given $\{1, N_{\rm HI}, N_{\rm HI}^{1.4}\}$) | $\sigma$ Inflation (DGL + KS SF) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Burkert cored** | 0.20 | 0.9945 | 91.6 | $9.6\times$ | 455,697 | **$675.1\times$** |
| **Burkert cored** | 0.40 | 0.9742 | 19.6 | $4.4\times$ | 2,610 | **$51.1\times$** |
| **Burkert cored** | 0.60 | 0.9437 | 9.1 | $3.0\times$ | 247.4 | **$15.7\times$** |
| **Burkert cored** | 1.00 | 0.8762 | 4.3 | $2.1\times$ | 33.8 | $5.8\times$ |
| **Burkert cored** | 2.00 | 0.7372 | 2.2 | $1.5\times$ | 6.5 | $2.6\times$ |
| **ISO cored** | 0.20 | 0.9992 | 636.7 | $25.2\times$ | 14,226 | **$119.3\times$** |
| **ISO cored** | 0.40 | 0.9921 | 63.2 | $8.0\times$ | 7,947 | **$89.2\times$** |
| **ISO cored** | 1.00 | 0.9393 | 8.5 | $2.9\times$ | 179.8 | $13.4\times$ |
| **NFW cuspy** | 0.40 | 0.7729 | 2.5 | $1.6\times$ | 6.1 | $2.5\times$ |
| **NFW cuspy** | 1.50 | 0.6137 | 1.6 | $1.3\times$ | 2.8 | $1.7\times$ |

**Explicit $\text{AQN} \equiv 0$ Mock Dwarf Injection ($N_{\rm MC} = 500$, Burkert $r_c = 2.0\,\text{kpc}$, $R_{\rm HI} = 0.8\,\text{kpc}$, true $I = 300 + 150 N_{\rm HI} + 80 N_{\rm HI}^{1.25}\,\text{CU}$):**
- **Naive fit (`const + AQN`):** $\bar{Z} = \mathbf{+33.23 \pm 1.00}$, **100.0% false-positive rate $> 5\sigma$**!
- **DGL-only marginalized (`const + N_HI + AQN`):** Residual KS nonlinearity still induces $\bar{Z} = +0.92 \pm 0.96$ (`1.8%` FPR $>3\sigma$, SE inflation $4.42\times$).
- **Full marginalized (`const + N_HI + N_HI^1.4 + AQN`):** Completely unbiased ($\bar{Z} = 0.00 \pm 1.02$, `0.0%` FPR $>3\sigma$), at the cost of a **$51.06\times$ SE inflation** (`386.1 CU` vs naive `7.56 CU`)!
- **Leo T HI Velocity-Blending Trap:** Because Leo T sits at $v_{\rm hel} = +35\,\text{km/s}$, naive broad-velocity HI4PI integration (`[-50, +80] km/s`) includes **`99.96%`** of Milky Way HI (and its proportional DGL cirrus!). Even a narrow `[+20, +50] km/s` slice still admits `9.1%` of a $\sigma_v=15\,\text{km/s}$ MW CNM wing and `18.9%` of a $\sigma_v=25\,\text{km/s}$ WNM/IVC wing unless local MW baseline subtraction is applied.

### 2.2 eROSITA Soft X-Ray Fornax Cluster Outskirts Confounders ($\text{AQN} \equiv 0$, $N_{\rm MC} = 500$)

For a realistic Fornax cluster ($r_{500} = 400\,\text{kpc}$, $r_s = 120\,\text{kpc}$, $r_{\rm core} = 35\,\text{kpc}$, $\beta = 0.55$, clumping $C(r) = 1 + 0.5(r/r_{500})^2 \implies C(1.5\,r_{500}) = 2.125$, LHB+CGM+CXB floor `18.5e-12`, SWCX gradient `1.8e-12 erg cm^-2 s^-1 deg^-2`):
- **Morphological Degeneracy:** $r(S_{\rm AQN}, S_{\rm brem}) = 0.9916$ ($\text{VIF} = 59.44$, rising to **$\text{VIF} = 199.79$** once clumping is included; $r(S_{\rm clump\text{-}excess}, S_{\rm AQN}) = 0.825$ for $R \ge 100\,\text{kpc}$).
- **Failure Mode 2B-1 (Over-Exclusion Bias from Clumping):** Because $3\beta = 1.65 < 3$ (the NFW outer slope), $S_{\rm AQN}$ falls *steeper* than smooth $n_e^2$ while rising clumping $C(r)$ *flattens* outskirts. Fitting `const + smooth_beta + AQN` to an $\text{AQN} \equiv 0$ clumped sky drives $\bar{Z} = \mathbf{-5.04 \pm 1.05}$ (`97.2%` of draws $< -3\sigma$!), creating **artificially over-tight exclusions** if truncated at $A_{\rm AQN} \ge 0$!
- **Failure Mode 2B-2 (Positive False Detection from Unresolved BCG / Cool-Core Cusp):** Adding even a modest $25 \times 10^{-12}\,(R/40\,\text{kpc})^{-2}$ unresolved central LMXB/cool-core cusp biases naive fits positive ($\bar{Z} = +1.2$, inflating $>3\sigma$ FPR to `4.2%`, and scaling linearly to $+9.6\sigma$ for NGC 1399's observed $\sim 200 \times 10^{-12}$ central SB).
- **Hardened Estimator (jointly marginalizing clumping + foreground gradient + BCG cusp):** Recovers unbiased $\bar{Z} = -0.06 \pm 0.97$ (clumped) and $\bar{Z} = 0.00$ (BCG cusp), with $3.07\times$ wider SE.

---

## Front 3 — White-Dwarf Ignition Quad-Lock Audit (Exact Chandrasekhar ODE + No-Go Theorem)

Solving the exact Newtonian Chandrasekhar relativistic degenerate-electron hydrostatic equilibrium ODE ($\mu_e = 2$) from $r = 0$ to surface across $M_{\rm WD} \in [0.60, 1.38]\,M_\odot$ exposes **four stacked physical obstructions** — including a clean, parameter-independent **Mass-Conservation Survival No-Go Theorem** — while also honestly refuting an incorrect intuitive objection about pion mean free paths!

### 3.1 Exact Chandrasekhar WD Structure & Core Column Densities

| $M_{\rm WD}$ ($M_\odot$) | Single-Star Core | $\rho_c$ ($\text{g/cm}^3$) | $R_{\rm WD}$ (km) | $v_{\rm esc}$ (km/s) | $\Sigma(\rho=10^4)$ ($\text{g/cm}^2$) | $\Sigma(\rho=10^7)$ ($\text{g/cm}^2$) | $\Sigma_{\rm center}$ ($\text{g/cm}^2$) | $\lambda_{\rm trig}^{\rm CO}$ (cm) | $(dE/dx)_{\rm crit}^{\rm CO}$ (erg/cm) | $(dE/dx)_{\rm crit}^{\rm ONe}$ (erg/cm) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| 0.60 | C/O | $3.21\times 10^6$ | 8841 | 4244 | $1.35\times 10^{11}$ | — | $1.17\times 10^{15}$ | $5.20\times 10^{-1}$ | $1.30\times 10^{25}$ | $7.28\times 10^{27}$ |
| 0.80 | C/O | $9.23\times 10^6$ | 7200 | 5431 | $6.88\times 10^{10}$ | — | $2.57\times 10^{15}$ | $1.12\times 10^{-1}$ | $8.10\times 10^{23}$ | $4.54\times 10^{26}$ |
| 1.00 | C/O | $2.83\times 10^7$ | 5716 | 6814 | $3.56\times 10^{10}$ | $9.39\times 10^{14}$ | $5.74\times 10^{15}$ | $2.28\times 10^{-2}$ | $6.01\times 10^{22}$ | $3.37\times 10^{25}$ |
| **1.05** | **C/O (top)** | $3.87\times 10^7$ | 5345 | 7221 | $2.95\times 10^{10}$ | **$7.99\times 10^{14}$** | **$7.16\times 10^{15}$** | $1.46\times 10^{-2}$ | $2.94\times 10^{22}$ | $1.65\times 10^{25}$ |
| 1.08 | C/O–O/Ne | $4.72\times 10^7$ | 5119 | 7484 | $2.62\times 10^{10}$ | $7.26\times 10^{14}$ | $8.23\times 10^{15}$ | $1.10\times 10^{-2}$ | $1.82\times 10^{22}$ | $1.02\times 10^{25}$ |
| 1.15 | **O/Ne/Mg** | $7.83\times 10^7$ | 4575 | 8169 | $1.98\times 10^{10}$ | $5.76\times 10^{14}$ | $1.17\times 10^{16}$ | $5.38\times 10^{-3}$ | $5.45\times 10^{21}$ | $3.05\times 10^{24}$ |
| 1.25 | **O/Ne/Mg** | $1.90\times 10^8$ | 3726 | 9436 | $1.22\times 10^{10}$ | $3.91\times 10^{14}$ | $2.16\times 10^{16}$ | $1.48\times 10^{-3}$ | $6.58\times 10^{20}$ | $3.69\times 10^{23}$ |
| 1.33 | **O/Ne/Mg** | $5.16\times 10^8$ | 2923 | 10990 | $7.04\times 10^{9}$ | **$2.53\times 10^{14}$** | **$4.24\times 10^{16}$** | $3.43\times 10^{-4}$ | $6.43\times 10^{19}$ | $3.60\times 10^{22}$ |
| 1.38 | **O/Ne/Mg** | $1.33\times 10^9$ | 2294 | 12638 | $4.19\times 10^{9}$ | $1.65\times 10^{14}$ | $8.03\times 10^{16}$ | $8.58\times 10^{-5}$ | $7.55\times 10^{18}$ | $4.23\times 10^{21}$ |

### 3.2 Killers 3A & 3B — Complete Outer-Envelope Mass-Annihilation Evaporation & Momentum-Drag Stopping

By exact baryon-number conservation, an anti-AQN sweeping mass $\pi R^2 \rho(x)\, dx$ with annihilation probability $(1-g)$ loses equal rest mass $dM_{\rm AQN}/dx = -(1-g)\pi R^2 \rho(x)$, giving exact radius ablation independent of velocity $v$:
$$\frac{dR}{dx} = -\frac{1-g}{4\rho_{\rm CS}}\rho(x) \quad \Longrightarrow \quad \Sigma_{\rm evap} = \frac{4\rho_{\rm CS} R_0}{1-g} = \frac{3\Sigma_{\rm AQN}}{1-g} = 3.50\times 10^{10}\,\text{g/cm}^2 \left(\frac{B}{10^{25}}\right)^{1/3}\left(\frac{0.9}{1-g}\right)$$
Comparing $\Sigma_{\rm evap}$ to the exact Chandrasekhar column density to $\rho = 10^7\,\text{g/cm}^3$ ($\Sigma(\rho=10^7) = 7.99\times 10^{14}\,\text{g/cm}^2$ at $1.05\,M_\odot$ and $2.53\times 10^{14}\,\text{g/cm}^2$ at $1.33\,M_\odot$):
- **$B = 10^{21}$ ($1.67\,\text{mg}$):** Completely annihilates to $R = 0$ at $\rho_{\rm evap} = 1.74\times 10^3\,\text{g/cm}^3$ (depth `23.3 km` in $1.05\,M_\odot$).
- **$B = 10^{25}$ ($16.7\,\text{g}$):** Completely annihilates to $R = 0$ at $\rho_{\rm evap} = 1.11\times 10^4\,\text{g/cm}^3$ (`78.8 km`, `1.47%` of $R_{\rm WD}$ in $1.05\,M_\odot$) and $2.65\times 10^4\,\text{g/cm}^3$ (`33.0 km` in $1.33\,M_\odot$) — **entirely inside the outer H/He envelope**, never touching a single Carbon core atom!
- **$B = 10^{28}$ ($16.7\,\text{kg}$, above the Charter top!):** Still vaporizes at $\rho_{\rm evap} = 4.57\times 10^4\,\text{g/cm}^3$ ($1.05\,M_\odot$) or $1.08\times 10^5\,\text{g/cm}^3$ ($1.33\,M_\odot$).
- **Minimum baryon number merely to reach $\rho = 10^7\,\text{g/cm}^3$:**
  $$B_{\min}^{\rm pen}(1.05\,M_\odot) = \mathbf{1.19 \times 10^{38}} \; (1.99\times 10^{14}\,\text{g}), \qquad B_{\min}^{\rm pen}(1.33\,M_\odot) = \mathbf{3.77 \times 10^{36}} \; (6.30\times 10^{12}\,\text{g})$$
  — **9 to 11 orders of magnitude above the entire Charter $10^{-3}\text{–}10^3\,\text{g}$ window!**
- **Killer 3B (Momentum Drag Even if $g \to 1$):** Even if annihilation were quenched, ram-pressure drag ($\Sigma_{\rm stop} = \Sigma_{\rm AQN} = 1.05\times 10^{10}\,\text{g/cm}^2$ at $B=10^{25}$) suppresses $v/v_{\rm esc}$ by $10^{-33035}$ before $\rho=10^7\,\text{g/cm}^3$, leaving terminal settling velocity $v_{\rm term} = 3.64\,\text{km/s}$ ($2.5\times 10^{-7}$ elastic heating suppression).

### 3.3 Exact $(1-g)$-Independent Mass-Conservation Survival No-Go Theorem & Honest Pion/Gamma Stopping Audit

Can an AQN evade Killer 3A by invoking a radiation/Leidenfrost cocoon with $(1-g) \ll 1$? **NO.**

> **Theorem (Mass-Conservation Survival No-Go for Annihilating Macro-DM in WDs).** *Any annihilating macroscopic dark-matter particle of mass $M$ that survives mass ablation down to core column density $\Sigma_{\rm core}$ with nonzero radius satisfies*
> $$\Delta R = \frac{(1-g)\Sigma_{\rm core}}{4\rho_{\rm CS}} < R_0 \;\Longrightarrow\; (1-g)\pi R^2 \le (1-g)\pi R_0^2 < \frac{4\pi\rho_{\rm CS} R_0^3}{\Sigma_{\rm core}} = \frac{3 M}{\Sigma_{\rm core}},$$
> *and therefore its local annihilation linear energy deposition at core density $\rho_c$ is strictly bounded — **independently of $(1-g)$, $R_0$, and $\rho_{\rm CS}$** — by*
> $$\left(\frac{dE}{dx}\right)_{\rm dep}^{\rm surviving} < \frac{6 f_{\rm dep} M c^2 \rho_c}{\Sigma_{\rm core}}.$$

**Honest First-Principles Secondary Transport Audit (Self-Correction of Naive $\ell_{\rm mfp} \gg \lambda_{\rm trig}$ Intuition):**
Our executable audit checked exact Carbon-12 stopping columns ($\Sigma_{\rm stop}^\pi = 120\,\text{g/cm}^2$, $\Sigma_{\rm pair}^\gamma = 54.9\,\text{g/cm}^2$, $\Sigma_{\rm KN}^{2\text{MeV}} = 25\,\text{g/cm}^2$) divided by actual WD core densities $\rho_c = 3.87\times 10^7\text{–}5.16\times 10^8\,\text{g/cm}^3$:
- The true hadronic/EM mean free paths are $\ell_{\rm mfp}^\pi = 2.3\times 10^{-7}\text{–}3.1\times 10^{-6}\,\text{cm}$, $\ell_{\rm pair}^\gamma = 1.1\times 10^{-7}\text{–}1.4\times 10^{-6}\,\text{cm}$, and $\ell_{\rm th}^{2\text{MeV}} = 4.8\times 10^{-8}\text{–}6.5\times 10^{-7}\,\text{cm}$ — ALL **$1500\times$ to $4700\times$ SMALLER** than $\lambda_{\rm trig}^{\rm CO}$ (`3.4e-4` to `1.46e-2 cm`, trigger column $\Sigma_{\rm trig} = \rho_c \lambda_{\rm trig} = 1.8\text{–}5.7\times 10^5\,\text{g/cm}^2 \gg 120\,\text{g/cm}^2$)!
- **Conclusion:** Relativistic pions and gammas do **NOT** spatially escape $\lambda_{\rm trig}^{\rm CO}$ (the intuition $\ell_{\rm mfp} \sim 1\text{–}10\,\text{cm}$ erroneously omits dividing by $\rho_{\rm WD} \sim 10^8\,\text{g/cm}^3$!). Only axions ($\sim 30\%$) and $\pi^+/\mu^+$ rest-decay neutrinos ($\sim 12\%$) escape, leaving $f_{\rm dep} \approx 0.58$ deposited inside $\lambda_{\rm trig}$.
- **Yet the No-Go Theorem STILL kills ALL annihilating AQNs across $M \in [10^{-3}, 10^3]\,\text{g}$ by 3 to 6 orders of magnitude!**

| WD Case | $\rho_c$ ($\text{g/cm}^3$) | $\ell_{\rm mfp}^\pi$ (cm) | $\lambda_{\rm trig}^{\rm CO}$ (cm) | $R_{\rm ign}^{\rm NoGo}(M=10^3\,\text{g}, \text{C/O})$ | $M_{\min}^{\rm NoGo}$ (C/O) [g] | $M_{\min}^{\rm NoGo}$ (O/Ne) [g] | Teleported (unphysical) $R_{\rm ign}(B=10^{25}, \text{C/O})$ | Teleported $R_{\rm ign}(B=10^{25}, \text{O/Ne})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **1.05 $M_\odot$ (C/O top)** | $3.87\times 10^7$ | $3.10\times 10^{-6}$ | $1.46\times 10^{-2}$ | **$5.75\times 10^{-7}$** | **$1.74\times 10^9$** | $9.74\times 10^{11}$ | $2.0\times 10^{-3}$ | $3.5\times 10^{-6}$ |
| **1.15 $M_\odot$ (O/Ne)** | $7.83\times 10^7$ | $1.53\times 10^{-6}$ | $5.38\times 10^{-3}$ | **$3.84\times 10^{-6}$** | **$2.61\times 10^8$** | $1.46\times 10^{11}$ | $2.1\times 10^{-2}$ | $3.8\times 10^{-5}$ |
| **1.25 $M_\odot$ (O/Ne)** | $1.90\times 10^8$ | $6.31\times 10^{-7}$ | $1.48\times 10^{-3}$ | **$4.20\times 10^{-5}$** | **$2.38\times 10^7$** | $1.34\times 10^{10}$ | $4.3\times 10^{-1}$ | $7.7\times 10^{-4}$ |
| **1.33 $M_\odot$ (O/Ne)** | $5.16\times 10^8$ | $2.32\times 10^{-7}$ | $3.43\times 10^{-4}$ | **$5.92\times 10^{-4}$** | **$1.69\times 10^6$** | $9.46\times 10^8$ | $12.0$ (fake!) | $2.1\times 10^{-2}$ |

Even if an intact $B = 10^{25}$ AQN were unphysically teleported into the center of a guaranteed C/O WD ($1.05\,M_\odot$), its linear heating still falls **$500\times$ short** of $(dE/dx)_{\rm crit}^{\rm CO}$, and $R_0/\lambda_{\rm trig} = 1.5\times 10^{-3}$ means sub-trigger filament expansion/conduction quenches burning unless the full cylinder $\pi\lambda_{\rm trig}^2$ is heated.

### 3.4 Killer 3D — O/Ne vs C/O Core Composition Trap (`M_WD > 1.05–1.08 M_sun`) & Surviving Channels

Single-star evolution produces O/Ne/Mg cores above $M_{\rm WD} \approx 1.05\text{–}1.08\,M_\odot$, where $\lambda_{\rm trig}^{\rm ONe} \simeq 20\,\lambda_{\rm trig}^{\rm CO}$ and $T_{\rm ign}^{\rm ONe} \simeq 1.4\,T_{\rm ign}^{\rm CO}$ raise $(dE/dx)_{\rm crit}$ by **$560\times$**. For surviving high-$\Sigma$ **Elastic Macros** ($\Sigma_X \gtrsim \Sigma_{\rm center}$, where ion recoils stop in $\sim 10^{-8}\,\text{cm} \ll \lambda_{\rm trig}$):
- At $1.05\,M_\odot$ (guaranteed C/O): $\sigma_{X,\min} = 1.46\times 10^{-3}\,\text{cm}^2$, core penetration requires $M_X \ge 1.04\times 10^{13}\,\text{g}$.
- At $1.33\,M_\odot$ (single-star O/Ne): naive C/O assumption claims $\sigma_{X,\min} = 1.03\times 10^{-7}\,\text{cm}^2$, whereas true O/Ne requires $\sigma_{X,\min} = 5.77\times 10^{-5}\,\text{cm}^2$ — a **$560\times$ false exclusion**!

**What Remains Alive for White Dwarfs:**
1. **High-$\Sigma$ Elastic Macros ($M_X \gtrsim 10^{12}\text{–}10^{14}\,\text{g}$, Sidhu & Starkman 2020)** on Gaia DR3 WDs stratified strictly at $M_{\rm WD} \le 1.05\,M_\odot$ (or verified C/O mergers).
2. **Ultra-heavy AQNs ($M \gtrsim 10^{12}\text{–}10^{14}\,\text{g}$, $B \gtrsim 10^{36}\text{–}10^{38}$)** far above the Charter window.
3. **Non-ignition WD anomalous surface heating:** Every anti-AQN captured onto a $1.0\,M_\odot$ WD (gravitational focusing $960.4\times$, $\dot{M} = 9.28\times 10^3\,\text{g/s}$ at local $\rho_{\rm DM}=0.4\,\text{GeV/cm}^3$) dumps $L_{\rm AQN} = 8.34\times 10^{24}\,\text{erg/s}$ into the outer envelope — $4.42\times 10^{-4}$ of a cold $3000\,\text{K}$ WD ($1.89\times 10^{28}\,\text{erg/s}$), becoming testable ONLY in ultra-dense DM environments with **$\rho_{\rm DM} \ge 905\,\text{GeV/cm}^3$** (e.g., Galactic Center $r \lesssim 1\,\text{pc}$)!

---

## Front 4 — Six Pre-Armed Wave-2 Binary Survival Gates (`N3-RT-1 .. N3-RT-6`)

Before `N3-5` verification and `N3-6` strict binary audit accept any Wave-2 claim from `N3-1`, `N3-2`, or `N3-3`, all six gates MUST evaluate to **PASS** (zero conditional downgrades):

1. **`N3-RT-1` (Electrostatic & Wien-Cutoff Physicality Gate — `N3-2, N3-3`):** Every AQN thermal emission prediction solves exact $F_{\rm tot}(T)=F_{\rm heat}$ under (a) $R_{\rm eff}/R=1$ in neutral HI, (b) collisionless Coulomb focusing + thermal charge balance ($|e\Phi|\le 20 T_{\rm AQN}$), and (c) Dirac ceiling ($|e\Phi|\le 2 m_e c^2$). **FAIL** if any thermal eROSITA `0.2–2.3 keV` bound is claimed in dwarfs/ICM, or if $R_{\rm eff}/R$ exceeds collisionless focusing without deriving a collisional dissipation mechanism in Knudsen $>10^{16}$ plasma, or if the full microphysical envelope ($g, f_{\rm th}, f_{\rm anti}, \rho_{\rm CS}, \alpha_B$) is omitted.
2. **`N3-RT-2` (Cored-Dwarf DGL / KS-SF Marginalization & Null Gate — `N3-1, N3-2, N3-3`):** Dwarf UV estimators jointly marginalize over $\{1, N_{\rm HI}, N_{\rm HI}^{1.4}\}$, report Fisher $\text{VIF} = (1-R^2)^{-1}$, flag/exclude single-galaxy morphological claims with $\text{VIF} > 10$ ($R_{\rm HI}/r_c < 0.8$ in Burkert/ISO), enforce narrow velocity-sliced HI cubes for low-$|v_{\rm hel}|$ dwarfs (e.g., Leo T $+35\,\text{km/s}$), and pass calibrated coverage ($|\bar{Z}| < 0.3$) on $N_{\rm MC} \ge 500$ $\text{AQN} \equiv 0$ mocks.
3. **`N3-RT-3` (eROSITA Soft X-Ray Foreground & Cluster Clumping Null Gate — `N3-1, N3-2, N3-3`):** Any eROSITA `0.2–2.3 keV` cluster-outskirt fit jointly marginalizes over LHB, SWCX gradient, Galactic Halo CGM, unresolved CXB confusion floor, BCG/LMXB cusp, and radial gas clumping $C(r)=1+c_2(r/r_{500})^2$ ($c_2 \in [0,2]$), passing $|Z_{\rm AQN}| < 2.0$ on our clumped $\text{AQN} \equiv 0$ Fornax mock.
4. **`N3-RT-4` (WD Crust Evaporation & Momentum-Drag Penetration Gate — `N3-2, N3-3`):** Every WD ignition analysis integrates exact Chandrasekhar $\Sigma(r)$ and enforces BOTH mass survival $\Sigma_{\rm evap} > \Sigma(r_{\rm core})$ (for annihilating AQNs) AND decelerated core velocity $v(r_{\rm core}) = v_{\rm esc} e^{-\Sigma/\Sigma_X}$ (for elastic Macros). **FAIL** if any WD ignition bound is claimed for nuclear-density AQNs in $M \in [10^{-3}, 10^{11}]\,\text{g}$ ($B < 10^{35}$).
5. **`N3-RT-5` (Mass-Conservation Survival No-Go & Partition Gate — `N3-2, N3-3`):** Every annihilating-DM WD ignition claim satisfies $(dE/dx)_{\rm dep} \le 6 f_{\rm dep} M c^2 \rho_c / \Sigma_{\rm center} \ge (dE/dx)_{\rm crit}^{\rm cyl}$ ($M \ge 1.74\times 10^9\,\text{g}$ at $1.05\,M_\odot$ C/O; $M \ge 1.69\times 10^6\,\text{g}$ even at hypothetical $1.33\,M_\odot$ C/O), includes escaping axion+neutrino partition ($f_{\rm esc} \approx 0.42$), and requires full trigger-cylinder ($\pi\lambda_{\rm trig}^2$) heating rather than sub-trigger ($R_0 \ll \lambda_{\rm trig}$) hot spots.
6. **`N3-RT-6` (Gaia DR3 O/Ne vs C/O Stratification Gate — `N3-1, N3-2, N3-3`):** Every Gaia DR3 WD ignition bound (for surviving high-$\Sigma$ Elastic Macros or $B > 10^{36}$ AQNs) stratifies strictly at $M_{\rm WD} \le 1.05\,M_\odot$ (with $1.08\,M_\odot$ sensitivity check), OR applies O/Ne/Mg ignition thresholds ($(dE/dx)_{\rm crit}^{\rm ONe} \ge 225\text{–}560\,(dE/dx)_{\rm crit}^{\rm CO}$) above $1.05\,M_\odot$, unless targets are individually confirmed C/O merger products with explicit C/O-fraction marginalization.

---

## Cryptographic Receipts (SHA-256)

- `wave1_blind_redteam.py`: `22ccaec2c7da0c01f7ab0463c63fe909a2f56b081d75b769b3a77743d5eadfb0`
- `wave1_redteam_results.json`: `b7c3e6847ea644f996b4ae4384940e7a621d5b73131e7445d9321f71586f1552`
- `wave1_blind_redteam.md`: verified via `Get-FileHash` upon completion.
