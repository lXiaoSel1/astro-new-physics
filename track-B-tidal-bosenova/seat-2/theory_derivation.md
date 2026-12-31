# First-Principles Theoretical Derivation: 3D Gross–Pitaevskii–Poisson Boson/Axion Stars in External Gravitational Tidal Fields

**Author:** Seat B2 (Blue Team Lead — Track B: Sub-Critical Tidal Bosenova & Periodic Burst Trains)  
**Date:** 2026-12-30  

---

## 1. Microscopic Action, Non-Relativistic Limit, and Exact Dimensionless Scaling

### 1.1 Relativistic Scalar Field to 3D Gross–Pitaevskii–Poisson (GPP) Action
Consider a real self-gravitating scalar field $\phi(\mathbf{r}, t)$ of mass $m$ with cosine-type attractive self-interaction (axion / ALP potential $V(\phi) = m^2 f_a^2 [1 - \cos(\phi/f_a)]$, in natural units $\hbar = c = 1$):
$$\mathcal{L}_{\rm rel} = \frac{1}{2}(\partial_\mu \phi)^2 - \frac{1}{2} m^2 \phi^2 + \frac{\lambda_4}{4!}\phi^4 - \frac{\lambda_6}{6!}\phi^6 + \dots, \qquad \lambda_4 = \frac{m^2}{f_a^2}, \quad \lambda_6 = \frac{m^2}{f_a^4}.$$
Taking the non-relativistic, slowly varying envelope $\phi(\mathbf{r}, t) = \frac{1}{\sqrt{2m}}\left(\Psi(\mathbf{r}, t) e^{-i m t/\hbar} + \Psi^*(\mathbf{r}, t) e^{+i m t/\hbar}\right)$ and averaging over fast Compton oscillations $2 m c^2/\hbar$:
- $\langle \phi^4 \rangle \to \binom{4}{2}\frac{1}{(2m)^2}|\Psi|^4 = \frac{3}{2m^2}|\Psi|^4$, giving the attractive cubic interaction Hamiltonian density $\mathcal{H}_4 = -\frac{g}{2}|\Psi|^4$ with
  $$g = \frac{4\pi \hbar^2 |a_s|}{m} > 0, \qquad |a_s| = \frac{m}{32\pi f_a^2} \;\; (\hbar = c = 1).$$
- $\langle \phi^6 \rangle \to \binom{6}{3}\frac{1}{(2m)^3}|\Psi|^6 = \frac{5}{2m^3}|\Psi|^6$, giving the repulsive stabilizing quintic Hamiltonian density $\mathcal{H}_6 = +\frac{g_6}{3}|\Psi|^6$ with $g_6 = \frac{1}{96 m f_a^4} > 0$ (in $\hbar = c = 1$).

Coupling to self-gravity $\Phi(\mathbf{r}, t)$ and an external Newtonian gravitational potential $\Phi_{\rm ext}(\mathbf{r}_{\rm lab}, t)$ in the freely falling center-of-mass frame $\mathbf{r}_{\rm lab} = \mathbf{R}_{\rm CoM}(t) + \mathbf{r}$ (after the exact Galilean gauge transformation removing $-\mathbf{r}\cdot\nabla\Phi_{\rm ext}(\mathbf{R}_{\rm CoM})$, leaving **zero** Coriolis or centrifugal terms in the non-rotating CoM frame), the physical 3D GPP action is $S = \int dt\, L[\Psi, \Psi^*, \Phi]$ with:
$$L = \int d^3r \left[ \frac{i\hbar}{2}\left(\Psi^*\partial_t\Psi - \Psi\partial_t\Psi^*\right) - \frac{\hbar^2}{2m}|\nabla\Psi|^2 - \frac{1}{2} m \Phi |\Psi|^2 - m V_{\rm ext}(\mathbf{r}, t) |\Psi|^2 + \frac{g}{2}|\Psi|^4 - \frac{g_6}{3}|\Psi|^6 \right],$$
yielding the coupled 3D GPP field equations:
$$i\hbar \frac{\partial \Psi}{\partial t} = \left[ -\frac{\hbar^2}{2m}\nabla^2 + m \Phi(\mathbf{r}, t) - g|\Psi|^2 + g_6 |\Psi|^4 + m V_{\rm ext}(\mathbf{r}, t) \right] \Psi,$$
$$\nabla^2 \Phi = 4\pi G m |\Psi|^2, \qquad M_{\rm phys} = m \int |\Psi|^2 d^3r.$$

### 1.2 Canonical Dimensionless Variables
Rescale $\mathbf{r} = \ell_0 \tilde{\mathbf{r}}$, $t = t_0 \tilde{t}$, $\Psi = \psi_0 \tilde{\psi}$, $\Phi = \Phi_0 \tilde{\Phi}$ so that kinetic ($1/2$), self-gravity ($4\pi$), and cubic attraction ($-1$) all have exact $O(1)$ coefficients:
$$\ell_0 = \sqrt{\frac{g}{G m^2}} = \sqrt{\frac{4\pi\hbar^2 |a_s|}{G m^3}} = \frac{M_{\rm Pl}}{2\sqrt{2}\,m f_a},$$
$$t_0 = \frac{m \ell_0^2}{\hbar} = \frac{g}{\hbar G m} = \frac{M_{\rm Pl}^2}{8 m f_a^2}, \qquad \Phi_0 = \frac{\hbar^2}{m^2 \ell_0^2}, \qquad \psi_0^2 = \frac{\hbar^2}{G m^3 \ell_0^4},$$
$$M_0 = m \psi_0^2 \ell_0^3 = \frac{\hbar^2}{\sqrt{G m^2 g}} = \frac{\hbar}{2\sqrt{\pi G m |a_s|}} = \frac{2\sqrt{2}\, M_{\rm Pl} f_a}{m}, \qquad \rho_0 = \frac{M_0}{\ell_0^3} = 64\,\frac{m^2 f_a^4}{M_{\rm Pl}^2},$$
where $M_{\rm Pl} = G^{-1/2} = 1.22089 \times 10^{19}\,\text{GeV}$ (non-reduced Planck mass). Dropping tildes, the dimensionless 3D GPP equations are:
$$i \frac{\partial \psi}{\partial t} = \left[ -\frac{1}{2}\nabla^2 + \Phi(\mathbf{r}, t) - |\psi|^2 + \kappa_6 |\psi|^4 + V_{\rm ext}(\mathbf{r}, t) \right] \psi, \tag{1}$$
$$\nabla^2 \Phi = 4\pi |\psi|^2 \iff \Phi(\mathbf{r}, t) = -\int \frac{|\psi(\mathbf{r}', t)|^2}{|\mathbf{r} - \mathbf{r}'|} d^3r', \qquad M = \int |\psi|^2 d^3r, \tag{2}$$
with dimensionless quintic coupling $\kappa_6 = \frac{g_6 \psi_0^2}{g}$ and dimensionless external tidal frequency $\Omega_{\rm tid} = \Omega_{\rm tid, phys} t_0$. Notice the universal exact scaling identity for any external matter density $\rho_{\rm ext}$ satisfying $\nabla^2 V_{\rm ext, phys} = 4\pi G \rho_{\rm ext}$:
$$\frac{\rho_{\rm ext}}{\rho_{\rm star}(0)} = \frac{\tilde{\nabla}^2 \tilde{V}_{\rm ext}}{4\pi |\tilde{\psi}(0)|^2}, \tag{3}$$
which is **completely independent of $(m, f_a)$**!

### 1.3 Vacuum Traceless Tide vs Non-Vacuum Compressive Tide
Two fundamentally distinct classes of quadratic external gravitational potentials exist:
1. **Vacuum Newtonian Tidal Potential ($\nabla^2 V_{\rm tidal} = 0$)**:
   - Fixed-axis perturber along $\hat{\mathbf{z}}$ at distance $D(t)$ ($\Omega_{\rm tid}^2(t) = G M_{\rm ext} / D(t)^3$):
     $$V_{\rm tidal}(\mathbf{r}, t) = \frac{1}{2}\Omega_{\rm tid}^2(t)\left(x^2 + y^2 - 2 z^2\right). \tag{4a}$$
   - Rotating Keplerian orbit in the $x\text{--}y$ plane with true anomaly $\theta(t)$, $\hat{\mathbf{n}}(t) = (\cos\theta, \sin\theta, 0)$:
     $$V_{\rm tidal}^{\rm orb}(\mathbf{r}, t) = \frac{1}{2}\Omega_{\rm tid}^2(t)\left[z^2 - \frac{1}{2}(x^2+y^2) - \frac{3}{2}\left((x^2-y^2)\cos 2\theta + 2xy\sin 2\theta\right)\right]. \tag{4b}$$
   Both are strictly harmonic ($\nabla^2 V = 0$): pure $l=2$ quadrupole, unbounded below along the stretching axis (creating Roche-lobe Lagrange saddles).
2. **Non-Vacuum Matter-Crossing Compressive Tide ($\nabla^2 V_{\rm disk} = 4\pi G \rho_{\rm ext} > 0$)**:
   - Passage through a planar galactic/accretion disk or baryonic sheet of local density $\rho_{\rm ext}(t)$ ($\Omega_z^2(t) = 4\pi G \rho_{\rm ext}(t)$):
     $$V_{\rm disk}(\mathbf{r}, t) = \frac{1}{2}\Omega_z^2(t)\, z^2. \tag{4c}$$
   Unlike Eqs. (4a–b), $V_{\rm disk}$ has positive Laplacian $\nabla^2 V_{\rm disk} = +\Omega_z^2 > 0$, has **no** Roche-lobe escape saddle, and couples linearly to the $l=0$ monopole breathing mode!

---

## 2. Exact Anisotropic Gaussian Variational Theory ($R_\perp(t), R_z(t)$)

### 2.1 Effective 2-DOF Lagrangian
Insert the exact normalized axisymmetric Gaussian ansatz with independent transverse width $R_\perp(t)$, axial width $R_z(t)$, and quadratic phase chirps $b_\perp(t), b_z(t)$:
$$\psi(\mathbf{r}, t) = \frac{M^{1/2}}{\pi^{3/4} R_\perp R_z^{1/2}} \exp\left( -\frac{x^2+y^2}{2 R_\perp^2} - \frac{z^2}{2 R_z^2} + \frac{i}{2} b_\perp (x^2+y^2) + \frac{i}{2} b_z z^2 \right). \tag{5}$$
Evaluating all terms of $L = \int \frac{i}{2}(\psi^*\partial_t\psi - \text{c.c.})\,d^3r - E[\psi]$ analytically and eliminating $b_\perp = \dot{R}_\perp/R_\perp$, $b_z = \dot{R}_z/R_z$ via Euler–Lagrange equations yields the exact 2-DOF mechanical Lagrangian:
$$L_{\rm eff}(R_\perp, R_z, \dot{R}_\perp, \dot{R}_z) = \frac{M}{2}\dot{R}_\perp^2 + \frac{M}{4}\dot{R}_z^2 - U(R_\perp, R_z, t), \tag{6}$$
with exact anisotropic potential (setting $\kappa_6 = 0$ first):
$$U(R_\perp, R_z, t) = \underbrace{\frac{M}{2 R_\perp^2} + \frac{M}{4 R_z^2}}_{E_{\rm qp}} - \underbrace{\frac{M^2}{\sqrt{2\pi} R_\perp} f\!\left(\frac{R_z}{R_\perp}\right)}_{E_{\rm grav}} - \underbrace{\frac{M^2}{4\sqrt{2}\pi^{3/2} R_\perp^2 R_z}}_{E_{\rm int}} + E_{\rm ext}(R_\perp, R_z, t), \tag{7}$$
where the exact anisotropic self-gravity integral in Fourier space is:
$$f(\eta) = \int_0^1 \frac{d\xi}{\sqrt{1 + (\eta^2 - 1)\xi^2}} = \begin{cases} \dfrac{\operatorname{arcsinh}\!\left(\sqrt{\eta^2 - 1}\right)}{\sqrt{\eta^2 - 1}}, & \eta > 1 \text{ (prolate)}, \\[8pt] 1, & \eta = 1 \text{ (sphere)}, \\[8pt] \dfrac{\arcsin\!\left(\sqrt{1 - \eta^2}\right)}{\sqrt{1 - \eta^2}}, & \eta < 1 \text{ (oblate)}, \end{cases} \qquad \eta \equiv \frac{R_z}{R_\perp}, \tag{8}$$
and the external potential energy is:
$$E_{\rm tidal} = \frac{1}{2} M \Omega_{\rm tid}^2(t) \left(R_\perp^2 - R_z^2\right) \quad [\text{vacuum Eq. (4a)}], \qquad E_{\rm disk} = +\frac{1}{4} M \Omega_z^2(t)\, R_z^2 \quad [\text{disk Eq. (4c)}]. \tag{9}$$
The resulting exact 2-DOF equations of motion are:
$$M \ddot{R}_\perp = -\frac{\partial U}{\partial R_\perp}, \qquad \frac{M}{2}\ddot{R}_z = -\frac{\partial U}{\partial R_z}. \tag{10}$$

### 2.2 Isolated Critical Mass $M_{\rm crit}$, Saddle-Node Bifurcation, and Normal Modes
For $V_{\rm ext} = 0$, the isotropic equilibrium $R_\perp = R_z = R$ satisfies $\frac{d U_{\rm iso}}{dR} = 0$:
$$\frac{M}{\sqrt{2\pi}} R^2 - \frac{3}{2} R + \frac{3 M}{4\sqrt{2}\pi^{3/2}} = 0. \tag{11}$$
Its discriminant $\Delta = \frac{9}{4} - \frac{3 M^2}{2\pi^2} = 0$ yields the exact Gaussian critical mass and radius:
$$M_{\rm crit}^{\rm Gauss} = \sqrt{\frac{3}{2}}\,\pi \approx 3.847649 \;\; \left(1.08540\,\frac{\hbar}{\sqrt{G m |a_s|}}\right), \qquad R_{\rm crit}^{\rm Gauss} = \frac{\sqrt{3}}{2\sqrt{\pi}} \approx 0.488603. \tag{12}$$
For sub-critical $\mu \equiv M / M_{\rm crit}^{\rm Gauss} \in (0, 1)$, Eq. (11) has a stable dilute minimum $R_+$ and an unstable collapse saddle $R_-$:
$$R_\pm(\mu) = \frac{R_{\rm crit}^{\rm Gauss}}{\mu}\left(1 \pm \sqrt{1 - \mu^2}\right), \qquad \Delta U(\mu) = U_{\rm iso}(R_-) - U_{\rm iso}(R_+) \propto (1 - \mu)^{3/2} \;\; (\mu \to 1^-). \tag{13}$$

Introduce exact orthogonal normal coordinates $(q_B, q_Q)$ around $(R_+, R_+)$:
$$R_\perp = R_+(1 + q_B - q_Q), \qquad R_z = R_+(1 + q_B + 2 q_Q). \tag{14}$$
The kinetic energy diagonalizes identically:
$$T_{\rm eff} = \frac{3}{4} M R_+^2 \dot{q}_B^2 + \frac{3}{2} M R_+^2 \dot{q}_Q^2, \tag{15}$$
and expanding $U(q_B, q_Q)$ to quadratic order using the exact equilibrium identity $3|E_{\rm int,0}| = \frac{3M}{2R_+^2} - |E_{\rm grav,0}|$ yields the **exact analytical monopole breathing ($\omega_B$) and quadrupole ($\omega_Q$) frequencies**:
$$\omega_B^2(\mu) = \frac{\sqrt{1 - \mu^2}}{R_+(\mu)^4}, \qquad \omega_Q^2(\mu) = \frac{\frac{12}{5} + \frac{2}{5}\sqrt{1 - \mu^2}}{R_+(\mu)^4}. \tag{16}$$
Key structural consequences of Eq. (16):
1. **Critical Softening**: As $\mu \to 1^-$, $\omega_B(\mu) \propto (1-\mu)^{1/4} \to 0$, whereas $\omega_Q(\mu) \to \sqrt{12/5}/R_{\rm crit}^2 > 0$ remains strictly stiff!
2. **Exact 2:1 Internal (Fermi / Autoparametric) Resonance**: Solving $\omega_Q(\mu_*) = 2\omega_B(\mu_*)$ gives $\sqrt{1 - \mu_*^2} = 2/3 \implies \mu_* = \frac{\sqrt{5}}{3} \approx 0.7454$ in the Gaussian ansatz. In the **exact 3D PDE** (measured directly on RTX 5080, Table 1), the 2:1 internal resonance shifts to **$M/M_{\rm crit} \approx 0.92$** ($\omega_Q^{\rm 3D}/\omega_B^{\rm 3D} = 2.00$ at $M/M_{\rm crit} = 0.92$)!

---

## 3. Exact Analytical Proof of the Vacuum Tidal Anti-Collapse Obstruction

Why does a vacuum gravitational tide fail to trigger sub-critical collapse even near $M \to M_{\rm crit}$? We identify **three rigorous physical obstructions**:

### Obstruction I: Quantum-Pressure Quadrupole Anti-Collapse Theorem ($F_{B,QQ} > 0$)
Expand the full isolated potential $U(q_B, q_Q; \Omega_{\rm tid}=0)$ to cubic order $O(q_B q_Q^2)$ using $a \equiv 1 + q_B$ and $u \equiv q_Q / a$:
- **Quantum pressure**:
  $$E_{\rm qp} = \frac{M}{2 R_+^2}(a - q_Q)^{-2} + \frac{M}{4 R_+^2}(a + 2 q_Q)^{-2} = \frac{3M}{4 R_+^2} a^{-2} + \frac{9 M}{2 R_+^2} a^{-4} q_Q^2 + O(q_Q^3).$$
- **Attractive cubic self-interaction** (volume $R_\perp^2 R_z = R_+^3[a^3 - 3 a q_Q^2 + 2 q_Q^3]$ shrinks at $O(q_Q^2)$):
  $$E_{\rm int} = -|E_{\rm int,0}|\left(a^{-3} + 3 a^{-5} q_Q^2 + O(q_Q^3)\right).$$
- **Self-gravity** (using $f(\eta)/(1-u) = 1 + \frac{1}{5} u^2 + O(u^3)$):
  $$E_{\rm grav} = -|E_{\rm grav,0}|\left(a^{-1} + \frac{1}{5} a^{-3} q_Q^2 + O(q_Q^3)\right).$$

Differentiating w.r.t. $q_B$ at $(q_B, q_Q) = (0, 0)$ yields the exact nonlinear force on the breathing mode induced by ANY quadrupole distortion $q_Q \ne 0$ (prolate OR oblate!):
$$F_B(q_Q) \equiv -\left.\frac{\partial U}{\partial q_B}\right|_{q_B=0} = F_{B,QQ}\, q_Q^2 + O(q_Q^3),$$
$$F_{B,QQ} = +\frac{18 M}{R_+^2} - \frac{3}{5}|E_{\rm grav,0}| - 15 |E_{\rm int,0}|. \tag{17}$$
Substituting the exact radial equilibrium condition $3|E_{\rm int,0}| = \frac{3M}{2R_+^2} - |E_{\rm grav,0}|$ eliminates $|E_{\rm int,0}|$ identically:
$$F_{B,QQ} = \frac{18 M}{R_+^2} - \frac{3}{5}|E_{\rm grav,0}| - 5\left(\frac{3M}{2R_+^2} - |E_{\rm grav,0}|\right) = \mathbf{+\frac{21 M}{2 R_+^2} + \frac{22}{5}\frac{M^2}{\sqrt{2\pi} R_+} > 0 \quad \forall\,\mu \in (0, 1]!} \tag{18}$$
At the critical mass ($\mu = 1$), $|E_{\rm grav,0}| = E_{\rm qp,0} = 3|E_{\rm int,0}|$, so:
$$F_{B,QQ}(\mu=1) = \left(+24 - 0.6 - 5\right) E_{\rm qp,0} = \mathbf{+18.4\, E_{\rm qp,0} > 0}.$$
**Physical meaning:** Any quadrupole deformation stiffens the anisotropic quantum gradient energy $+24 E_{\rm qp,0} q_Q^2$, generating an **outward (expansive) ponderomotive force** on $q_B$ that overwhelms the inward attractive cubic enhancement ($-5 E_{\rm qp,0} q_Q^2$) and gravity ($-0.6 E_{\rm qp,0} q_Q^2$) by **$4.3 : 1$**! Moreover, the vacuum tidal potential energy itself is
$$E_{\rm tidal} = -3 M \Omega_{\rm tid}^2 R_+^2 \left[(1 + q_B) q_Q + \frac{1}{2} q_Q^2\right], \tag{19}$$
which exerts **zero** linear force on $q_B$ and a strictly **outward** bilinear force $-\partial E_{\rm tidal}/\partial q_B = +3 M \Omega_{\rm tid}^2 R_+^2 q_Q > 0$ when stretched ($q_Q > 0$). Consequently:
- In the **static tidal limit**, the equilibrium volume $V/V_0 = R_\perp^2 R_z / R_+^3$ **strictly increases** ($V/V_0 = 1.395 \to 1.592$ for prolate; $1.616 \to 1.823$ for oblate!) all the way to the static saddle-node bifurcation, which is **100% tidal disruption** for all $\mu \le 0.99$!
- In the **dynamic/KAM regime**, small-to-moderate quadrupole oscillations live on KAM tori shifted **outward** ($q_B > 0$), blocking inward collapse unless chaotic mode mixing is driven at huge excitation energy $\Delta E \gtrsim 0.6\text{--}0.8 |E_0|$.

### Obstruction II: Positive-Energy Collapse Saddle ($E_{\rm saddle} > 0$) for $M/M_{\rm crit} < 0.8625$
Exact 1D radial shooting of Eqs. (1–2) (Table 1) establishes $M_{\rm crit}^{\rm exact} = 3.589149$ ($M_{\rm crit}/(2\sqrt{\pi}) = 1.012480$, reproducing Chavanis 2011's $1.012$ to 4 digits!) and traces both the stable dilute branch and the unstable dense saddle branch. For all $M/M_{\rm crit} < 0.8625$ ($M < 3.0956$, $\psi_c^{\rm saddle} > 5.717$), the unstable saddle has **$E_{\rm saddle} > 0$** (strictly above the zero-energy unbinding threshold!). Only in the narrow near-critical window $M/M_{\rm crit} > 0.8625$ does $E_{\rm saddle} < 0$ permit energetically bound collapse ($\Delta E_{\rm barrier}/|E_0| = 34.7\%$ at $0.92$, $10.3\%$ at $0.96$, $3.36\%$ at $0.98$, $1.14\%$ at $0.99$).

### Obstruction III: Static & Dynamic Roche-Lobe Stripping Beats Mode Mixing
Along the unstable stretching axis $\pm z$, the effective one-particle potential outside the star is $V_{\rm eff}(z) \approx -M/|z| - \Omega_{\rm tid}^2 z^2$, with Lagrange saddle points at $z_L = (M / 2\Omega_{\rm tid}^2)^{1/3}$ and saddle height $V_{\rm eff}(z_L) = -3(M^2 \Omega_{\rm tid}^2 / 4)^{1/3}$. Equating $V_{\rm eff}(z_L) = \mu_{\rm chem} < 0$ gives the exact classical **Roche-lobe stripping threshold**:
$$\Omega_{\rm strip}(M) = \frac{2 |\mu_{\rm chem}(M)|^{3/2}}{3\sqrt{3}\, M}. \tag{20}$$
Even when $M/M_{\rm crit} = 0.99$ (where $E_{\rm saddle} < 0$ and $\Delta E_{\rm barrier}/|E_0| = 1.14\%$), driving the quadrupole amplitude large enough to break the outward-shifted KAM barrier ($\Delta E \sim 0.6|E_0|$) requires $\Omega_{\rm tid} \gtrsim 0.55\,\Omega_{\rm strip}$, where continuous tunneling/overflow across $z_L$ strips $>1\text{--}2\%$ of the star's mass! Removing even $1\%$ of mass from a $0.99\,M_{\rm crit}$ star immediately drops it to $0.98\,M_{\rm crit}$, **tripling** its collapse barrier $\Delta E_{\rm barrier} \propto (1 - M/M_{\rm crit})^{3/2}$ — creating a **self-stabilizing tidal stripping feedback loop**!

---

## 4. Exact Contrast: Why Non-Vacuum Compressive Tides ($\nabla^2 V > 0$) DO Trigger Sub-Critical Collapse

Replace the traceless vacuum tide by the non-vacuum disk/matter-crossing potential $V_{\rm disk} = \frac{1}{2}\Omega_z^2(t) z^2$ (Eq. 4c). In normal coordinates Eq. (14):
$$E_{\rm disk}(q_B, q_Q) = \frac{1}{4} M \Omega_z^2(t) R_+^2 \left(1 + q_B + 2 q_Q\right)^2 = \frac{1}{4} M \Omega_z^2(t) R_+^2 \left[1 + \mathbf{2 q_B} + 4 q_Q + \dots\right]. \tag{21}$$
Two decisive changes occur simultaneously:
1. **Direct First-Order Inward Monopole Force**: $-\partial E_{\rm disk}/\partial q_B = -\frac{1}{2} M \Omega_z^2(t) R_+^2 < 0$ pushes $q_B$ **directly inward** toward the collapse saddle $R_-$, AND periodic disk crossings ($\omega_d \approx \omega_B$) drive the breathing mode at **first order** (linear resonance!) rather than second-order quadrupole mixing!
2. **Zero Roche-Lobe Stripping Saddle**: $V_{\rm disk} \ge 0$ everywhere; $M_{\rm core}/M_0 = 1.00$ is strictly retained up to the moment of collapse!

With a small repulsive quintic stabilization $+\kappa_6 |\psi|^4 \psi$ (the physical $\phi^6$ term of the cosine axion potential), once the collapsing star crosses $R_-$ it cannot reach $R \to 0$; instead it bounces off the dense-branch equilibrium where $-|\psi|^2 + \kappa_6 |\psi|^4 \approx 0 \implies \rho_{\rm dense} \sim \kappa_6^{-1}$, $R_{\rm dense} \sim (\kappa_6 M)^{1/3}$, shedding $\sim 15\text{--}18\%$ of its mass in a scalar-wave burst and locking into coherent high-frequency dense-core breathing pulsations with period:
$$T_{\rm dense} \sim 2\pi R_{\rm dense}^2 \propto \kappa_6^{2/3}. \tag{22}$$

---

## 5. Exact 1D Radial vs 3D GPU Calibration Table ($M_{\rm crit}^{\rm exact} = 3.589149$)

| $M/M_{\rm crit}$ | $M$ | $E_{\rm tot}$ (1D / 3D) | $\Delta E_{\rm barrier}/|E_{\rm tot}|$ | $E_{\rm saddle}$ | $\mu_{\rm chem}$ | $\rho_0$ (3D) | $R_{\rm rms}$ (3D) | $\omega_B^{\rm 3D}$ | $\omega_Q^{\rm 3D}$ | $\omega_Q/\omega_B$ | $\Omega_{\rm strip}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.60 | 2.1535 | $-0.5784 / -0.5784$ | 1845.5% | $+10.096$ | $-0.8455$ | 0.132 | 1.952 | 0.352 | 0.565 | 1.60 | 0.139 |
| 0.75 | 2.6919 | $-1.1827 / -1.1826$ | 409.6% | $+3.662$ | $-1.4413$ | 0.415 | 1.450 | 0.585 | 0.998 | 1.70 | 0.247 |
| 0.85 | 3.0508 | $-1.7994 / -1.7993$ | 120.3% | $+0.365$ | $-2.0311$ | 0.895 | 1.183 | 0.798 | 1.450 | 1.82 | 0.365 |
| 0.92 | 3.3020 | $-2.3808 / -2.3805$ | 34.7% | $-1.556$ | $-2.6357$ | 1.645 | 1.003 | 0.962 | 1.924 | **2.00** | 0.499 |
| 0.96 | 3.4456 | $-2.7938 / -2.7935$ | 10.3% | $-2.505$ | $-3.1518$ | 2.540 | 0.889 | 1.060 | 2.381 | 2.25 | 0.625 |
| 0.98 | 3.5174 | $-3.0331 / -3.0328$ | 3.36% | $-2.931$ | $-3.5357$ | 3.388 | 0.820 | 1.076 | 2.740 | 2.55 | 0.728 |
| 0.99 | 3.5533 | $-3.1648 / -3.1644$ | 1.14% | $-3.129$ | $-3.8193$ | 4.125 | 0.775 | 1.026 | 3.014 | 2.94 | 0.808 |

*All 3D ground states verified to virial residual $|2E_{\rm kin} + E_{\rm grav} + 3E_{\rm int}|/E_{\rm kin} \le 1.7\times 10^{-4}$, norm conservation $|\Delta M/M| \le 1.2\times 10^{-12}$, and isolated energy conservation $|\Delta E/E| \le 2.4\times 10^{-5}$.*

---

## 6. Exact Astrophysical Scaling Benchmarks

Using Eq. (3) and the verified resonant disk-crossing collapse threshold at $M/M_{\rm crit} = 0.98$ ($\tilde{\Omega}_z = 0.509 \implies \rho_{\rm ext}/\rho_{\rm star}(0) = 0.61\%$; static threshold $\tilde{\Omega}_z = 0.873 \implies 1.8\%$):

| Benchmark | $(m, f_a)$ | $M_{\rm crit}$ | $\ell_0$ | $T_B(0.98)$ | $\rho_{\rm star}(0.98)$ | $\rho_{\rm ext, coll}^{\rm res}(0.98)$ | Matching Environment |
|---|---|---:|---:|---:|---:|---:|---|
| QCD Axion | $(10\,\mu\text{eV}, 6\times 10^{11}\,\text{GeV})$ | $6.67\times 10^{-12}\,M_\odot$ | $142\,\text{km}$ | $1.99\times 10^4\,\text{s}$ | $4.38\,\text{g/cm}^3$ | $2.67\times 10^{-2}\,\text{g/cm}^3$ | Main-sequence stellar envelope / WD layer |
| Radio-ALP | $(10^{-9}\,\text{eV}, 10^{13}\,\text{GeV})$ | $1.11\times 10^{-6}\,M_\odot$ | $8.52\times 10^4\,\text{km}$ | $7.17\times 10^5\,\text{s}$ | $3.38\times 10^{-3}\,\text{g/cm}^3$ | $2.06\times 10^{-5}\,\text{g/cm}^3$ | Dense AGN disk / red-giant envelope |
| Stellar-ALP | $(10^{-12}\,\text{eV}, 10^{15}\,\text{GeV})$ | $0.111\,M_\odot$ | $8.52\times 10^5\,\text{km}$ | $7.17\times 10^4\,\text{s}$ | $0.338\,\text{g/cm}^3$ | $2.06\times 10^{-3}\,\text{g/cm}^3$ | Stellar outer layers |
| Fuzzy-ALP | $(10^{-20}\,\text{eV}, 10^{16}\,\text{GeV})$ | $1.11\times 10^8\,M_\odot$ | $0.276\,\text{pc}$ | $2.27\times 10^3\,\text{yr}$ | $3.38\times 10^{-13}\,\text{g/cm}^3$ | $3.04\times 10^7\,M_\odot/\text{pc}^3$ | Galactic nucleus / NSC (scales $\propto f_a^4$) |
