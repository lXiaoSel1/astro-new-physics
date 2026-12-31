# Seat B4 — Round 4 Additive 3D PDE Reconciliation Addendum

**Track:** Track B-Main (`track-B-tidal-bosenova`, Seat B4 — Red Team Adversary)  
**Date:** 2026-12-30  
**Purpose:** Reconcile Seat B4's Round 4 analytical/astrophysical audit ([round4_remediation.md](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-4/round4_remediation.md)) with Seat B2's direct $96^3/128^3$ Full-FP64 3D GPU results ([seat-2/round4_report.md](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-2/round4_report.md)) and Seat B5's independent verification, establishing **zero internal contradiction** across B2, B4, and B5.  
**Preservation:** All prior Wave 1, Wave 2, and Round 4 Phase 1 files preserved **100% untouched**.  
**Lightweight Verification Script (`OMP_NUM_THREADS=2`, CPU-only):** [round4_3d_reconciliation.py](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-4/round4_3d_reconciliation.py) $\to$ [round4_3d_reconciliation.json](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-4/round4_3d_reconciliation.json).

---

## Cross-Seat Agreement Anchor (B2 $\leftrightarrow$ B4 $\leftrightarrow$ B5)

- **Exact Full-PDE Static Tidal Stabilization Theorem:** B4's 3-way verified $c_{\rm exact, rms} = +6.132143$ ($C_{\rm B2} = +0.02166736$) matches Seat B5 (`+6.13200`) to **`0.002%`**.
- **Exact Triaxial Gaussian $A_3^-$ Dual-Cusp Boundary ($\mu=0.98$):** B4's neck-pinch $\eta_{\rm pinch} = 1.93190$ matches Seat B5 (`1.93190`) to **6 digits** (vanishing at the exact $A_3^-$ dual cusp $\eta_{\rm cusp} = 1.935906, c_{4,\rm LS} = -62.69 < 0$).
- **Two Genuine 3D PDE Upgrades from Seat B2 Reconciled Below:**
  1. True 3D L1/L2 radial Roche overflow raises the shear-vs-compression boundary by **$2.1\text{–}2.3\times$** from Gaussian $\eta_{\rm pinch} = 1.93190$ to **$\chi_{\rm crit}^{\rm 3D} \equiv (\Omega_z^2/\Omega_K^2)_{\rm crit}^{\rm 3D} \in (4.00, 4.50]$** (while resonant disk crossings cut required density by **$5.43 \pm 0.33\times$**).
  2. At strong zero-mean AC drive ($\nu = 2.2\,\omega_Q, \Omega_0/\Omega_{\rm strip} = 3.2$, $M/M_c \in \{0.98, 0.99\}$), full 3D GPP ($128^3$, `0.005%` converged, tide-off irreversible) exhibits genuine **3D AC Kapitza Vacuum Collapse** (`90–94%` core retained), whereas **all 27 physical Keplerian binaries still unbind** (even tuned to $2n = 2.2\,\omega_Q$).

---

## 1. Re-Filtered Self-Consistent $(m_a, f_a)$ Astrophysical Map Under $\chi_{\rm crit}^{\rm 3D} = 4.50$

Using exact coupled isothermal vertical hydrostatic balance ($d^2\phi/d\zeta^2 = 1 + \chi e^{-\phi}$, `round4_3d_reconciliation.py` Part 1):
- Steady marginally stable **$Q = 1.00$ AGN disk** has exact hydrostatic **$\chi(Q=1) = 2.9165 < 4.00$**!
- B2's true 3D PDE boundary $\chi_{\rm crit}^{\rm 3D} \in (4.00, 4.50]$ maps to **$Q_{\rm exact}^{\rm hydro} \in [0.7600, 0.8174)$** (vs idealized $4/\chi \in [0.889, 1.00)$).
- Consequently, **ALL steady $Q = 1$ outer AGN disks—even for low-inclination/embedded orbits—are KILLED in full 3D GPP by L1/L2 radial Roche overflow!** Static shearing-disk collapse requires transiently fragmenting **$Q < 0.76\text{–}0.82$** disks/clumps ($\chi > 4.50$) or low-shear cluster/stellar environments!

Re-filtering our 4,745-point $(m_a, f_a)$ cosmological grid ($\log_{10}(m_a/\text{eV})\in[-20,-4]$, $\log_{10}(f_a/\text{GeV})\in[9,17]$) under B2's exact 3D thresholds ($\chi_{\rm crit}^{\rm 3D} = 4.50$, bisected $\Omega_{z,\rm crit}^{\rm static} = 0.7593$, bisected $\Omega_{z,\rm crit}^{\rm res} = 0.3258 \implies 5.43\times$ resonant density reduction; 3D isotropic $\Omega_{\rm sph}^{\rm static} = 0.4384$, $\Omega_{\rm sph}^{\rm res} = 0.1881$):

| Self-Consistent Environment | $\chi = \Omega_z^2/\Omega_K^2$ | $\rho_{\rm mid}$ [$\text{g cm}^{-3}$] | Passes $\chi \ge 4.50$? | Surviving $(m_a, f_a)$ Grid Points (All 5 Gates Passed) | Physical Verdict (3D Reconciled) |
| :--- | :---: | :---: | :---: | :--- | :--- |
| **Steady $Q=1.0$ AGN Disk** ($10^8 M_\odot, 10^3\text{–}10^4 R_g$) | **$2.92$** | $1.4\times 10^{-8\text{ to }-11}$ | **NO** | **0** (inclined, embedded, or resonant) | **100% KILLED in full 3D GPP** (L1/L2 radial overflow beats vertical squeeze!) |
| **Transiently Unstable $Q=0.70$ AGN Clump/Disk** ($10^6\text{–}10^8 M_\odot$) | **$5.15$** | $2.5\times 10^{-4\text{ to }-11}$ | **YES** | Inclined: **0** ($\Omega_z t_{\rm cr}=0.09\ll 3.1$); Embedded ($v_z\sim c_s$): **555–660** ALP pts ($m_a\in[10^{-15.8},10^{-4}]\,\text{eV}$); Res ($5.43\times$): **28–49** pts | Survives **ONLY** for embedded non-QCD ALPs in transiently fragmenting $Q<0.76$ disks (**0** QCD axions: $10\,\mu\text{eV}$ QCD needs $\rho\ge 4.8\times 10^{-2}$ static / $8.9\times 10^{-3}$ res $\text{g cm}^{-3}$, still $34\text{–}185\times$ denser than $10^6 M_\odot, 10^3 R_g$!) |
| **Milky Way Galactic Stellar Disk** (Solar Circle) | **$7.15$** | $6.77\times 10^{-24}$ | **YES** | Static: **0**; **Resonant ($5.43\times$): 40 ALP pts** ($m_a\in[10^{-20}, 10^{-10.25}]\,\text{eV}$, $f_a\in[10^9, 10^{13.9}]\,\text{GeV}$) | **Survives via resonant vertical disk crossings** for ultralight ALPs! |
| **Nuclear Star Cluster Outer Core** ($r=3\,\text{pc} > r_{\rm infl}$) | **$8.52$** | $6.80\times 10^{-18}$ | **YES** | **Static single-pass: 674 ALP pts** ($m_a\in[10^{-19.5}, 10^{-7.25}]\,\text{eV}$, $f_a\in[10^9, 10^{15}]\,\text{GeV}$); Res ($5.43\times$): **+49 pts** | **Prime low-shear 3D ALP survival environment!** ($\Omega_z t_{\rm cr}=2.95 > 1.79$, $\chi = 8.52 > 4.50$) |
| **Main-Sequence Solar Core** ($r<0.17 R_\odot$, **Eby et al. 2017**) | **$\infty$** | $1.00\times 10^2$ | **YES** | **Static single-pass: 384 pts** ($m_a\in[10^{-9.25},10^{-4}]\,\text{eV}$, **incl. QCD axions $1\text{–}100\,\mu\text{eV}$!**); Res ($5.43\times$): **+10 pts** | **ONLY environment dense enough for QCD axions** (extends **Eby et al. 2017 `1701.01476`**: B2's $5.43\times$ resonant factor drops $10\,\mu\text{eV}$ QCD threshold from $1.6\times 10^{-2}$ to **$2.96\times 10^{-3}\,\text{g cm}^{-3}$**, subject to exterior-approach tidal-kick verification!). |

---

## 2. Quantitative Reconciliation of B2's 3D AC Kapitza Collapse vs B4's Continuum Photo-Ionization Barrier

Why does B2's $128^3$ 3D PDE show **photo-evaporation** at $\nu = 2.0\,\omega_Q$ ($\Omega_0/\Omega_s \le 3.0$) and at $\Omega_0/\Omega_s \le 2.8$, yet **genuine irreversible collapse** at $\nu = 2.2\,\omega_Q, \Omega_0/\Omega_s = 3.2$ ($\tau_{\rm coll} = 7.50$, retaining `90.2–94.1%` bound core mass), while **all 27 real Keplerian binaries still unbind**?

### 2.1 Perturbative Born FGR vs Non-Perturbative "Gravitational Paul-Trap" Stabilization (`round4_3d_reconciliation.py` Part 2)

1. **Exact Born Fermi's Golden Rule (FGR) Rate & Frequency Roll-Off:**  
   Computing the exact 1-quantum quadrupole continuum photo-ionization rate $\Gamma_{\rm ion}^{\rm Born}(\nu,\Omega_0) = \frac{4\pi}{5M}\Omega_0^4 k \left|\int_0^\infty r^4 j_2(kr)\psi_0(r)\,dr\right|^2$ ($k = \sqrt{2(\nu - |\mu_{\rm chem}|)}$) from our exact rational-Chebyshev ground state at $M/M_c = 0.99$ ($|\mu|=3.819, \omega_Q^{\rm 3D}=3.014, \Omega_s = 0.8085$):
   - $|\mathcal{M}_2(k)|^2$ peaks near $\nu = 1.8\,\omega_Q$ ($\Gamma_{\rm Born} = 3.08$ at $3.2\,\Omega_s$) and **rolls off monotonically** at higher $\nu$: **$\Gamma(2.0\,\omega_Q)/\Gamma(2.2\,\omega_Q) = 1.26\times$** and **$\Gamma(1.8\,\omega_Q)/\Gamma(2.2\,\omega_Q) = 1.43\times$** (same roll-off $1.25\text{–}1.39\times$ at $0.98 M_c$).
   - Crucially, at $\nu = 2.2\,\omega_Q, \Omega_0/\Omega_s = 3.2$, perturbative Born FGR predicts $\Gamma_{\rm Born} = 2.15$ ($\tau_{\rm ion}^{\rm Born} = 0.47 \ll \tau_{\rm coll} = 7.50$, i.e., complete evaporation), whereas B2's exact 3D PDE loses only `9.8%` mass ($\Gamma_{\rm eff}^{\rm 3D} = \frac{-\ln 0.902}{7.50} = \mathbf{0.0138}$ — **$155\times$ suppressed below Born FGR!**).

2. **Exact Non-Perturbative Mechanism — The Gravitational Paul Trap (Effective Positive Laplacian $\nabla^2 V_{\rm pond} > 0$!):**  
   By exact Kapitza high-frequency averaging (Landau–Lifshitz Vol. 1 §30), a strong zero-mean **traceless** AC quadrupole $V_{\rm AC}(\mathbf{r}, t) = \frac{1}{2}\Omega_0^2\cos(\nu t)(x^2 + y^2 - 2z^2)$ generates a **strictly confining, strictly positive-Laplacian ponderomotive potential**:
   $$V_{\rm pond}(\mathbf{r}) = \frac{\left|\nabla V_{\rm AC,0}(\mathbf{r})\right|^2}{4\nu^2} = \frac{\Omega_0^4}{4\nu^2}\left(x^2 + y^2 + 4 z^2\right) > 0, \qquad \boxed{\nabla^2 V_{\rm pond} = +\frac{3\Omega_0^4}{\nu^2} > 0!}$$
   Evaluating at B2's exact $0.99 M_c$ collapse point ($\nu = 6.631, \Omega_0 = 2.587$):
   $$V_{\rm pond}(\mathbf{r}) = +0.255\,(x^2 + y^2) + 1.019\,z^2, \qquad \nabla^2 V_{\rm pond} = \mathbf{+3.06} \gg \Omega_{z,\rm crit}^{\rm static}(0.99)^2 \approx 0.30!$$
   This **Gravitational Paul Trap** reconciles every detail of B2 and B4 simultaneously:
   - **Below $\Omega_0/\Omega_s \le 2.8$** (or at $\nu = 2.0\,\omega_Q$ where FGR peaks higher): $V_{\rm pond} \propto \Omega_0^4$ is $1.71\times$ weaker and fails to close the collapse barrier ($\tau_{\rm coll} = \infty$), so continuum photo-evaporation inevitably drains and unbinds the star (`E_rem = +0.054 > 0`).
   - **At $\nu = 2.2\,\omega_Q, \Omega_0/\Omega_s = 3.2$**: the steep $\Omega_0^4$ Paul-trap potential both **(i) eliminates the collapse barrier ($\tau_{\rm coll} = 7.50$)** via its effective positive Laplacian $\nabla^2 V_{\rm pond} = +3.06$ AND **(ii) dynamically confines/shifts the continuum** (the exact gravitational analogue of strong-field Kramers–Henneberger atomic stabilization!), suppressing ionization $155\times$ below Born FGR so only `6–10%` mass evaporates before irreversible collapse!

### 2.2 Exact Analytical Proof Why ALL Physical Keplerian Binaries Still Fail (Even at $2n = 2.2\,\omega_Q$!)

In any circular Newtonian binary ($q_m \equiv \Omega_{\rm tid}^2/n^2 = M_{\rm comp}/M_{\rm tot} \le 1$), the rotating $m = \pm 2$ drive $V_{\rm AC}^{\rm rot} = -\frac{3}{4}\Omega_{\rm tid}^2[(x^2-y^2)\cos(2nt) + 2xy\sin(2nt)]$ generates an in-plane Kapitza restoring potential $V_{\rm pond}^{\rm rot} = \frac{|\nabla A|^2 + |\nabla B|^2}{4(2n)^2} = +\frac{9}{32} q_m \Omega_{\rm tid}^2(x^2 + y^2)$, **which MUST compete directly against the unavoidable static oblate DC tidal saddle** $V_{\rm DC, plane} = -\frac{1}{4}\Omega_{\rm tid}^2(x^2 + y^2)$:
$$\boxed{V_{\rm eff, plane}^{\rm Kepler}(x, y) = \left(-\frac{1}{4} + \frac{9}{32} q_m\right)\Omega_{\rm tid}^2(x^2 + y^2).}$$
- For **all $q_m < 8/9 = 0.889$** — covering **ALL THREE** of B2's Keplerian-Kapitza runs ($q_m = 0.342, 0.608, 0.858$, giving coefficients $-0.154, -0.079, -0.009 < 0$!) — the net time-averaged in-plane potential remains **strictly unbinding**, exceeding the static oblate disruption limit by $\sim 2.0\times$ ($\Omega_{\rm oblate, crit} = 1.577\,\Omega_{\rm prolate, crit}$) with in-plane shredding timescale **$\tau_{\rm DC} \approx \sqrt{2}/\Omega_{\rm tid} = 0.55 \ll \tau_{\rm coll} = 7.50$** ($13.6\times$ faster than Kapitza collapse!).
- Even for $q_m \in (8/9, 1]$, the instantaneous tide exceeds $\Omega_{\rm strip}$ by $\gtrsim 3.9\times$ and disrupts the star on the first quarter-orbit before high-frequency Kapitza averaging holds.
- **Unified B2–B4–B5 Verdict:** 3D AC Kapitza ("Gravitational Paul-Trap") vacuum collapse is a **real, non-perturbative 3D GPP phenomenon** restricted strictly to **zero-DC-mean super-quadrupole traceless drives** (e.g., passing gravitational-wave bursts or laboratory AC quadrupole traps) and **remains strictly forbidden for all bound Newtonian Keplerian binaries**.
