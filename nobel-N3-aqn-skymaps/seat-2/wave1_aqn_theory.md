# Seat N3-2 (Blue Team Main Lead) — Wave-1 First-Principles AQN / Macro Emissivity & White-Dwarf Thermonuclear Ignition Theory

- **Project:** Topic N3 — Macroscopic Dark Matter / Axion Quark Nuggets (AQNs) Multi-Wavelength Sky-Map Hunt & White-Dwarf Ignition
- **Author Role:** Seat N3-2 (Blue Team Main Lead)
- **Code & Quantitative Outputs:** `seat-2/wave1_aqn_engine.py`, `seat-2/wave1_aqn_results.json`
- **Strict Wave-1 Provenance:** Every derivation and number in this document is strictly `[ANALYTIC / EXACT]` (derived from first principles and verified numerically in `wave1_aqn_engine.py`) or `[SYNTHETIC BENCHMARK]` (for the synthetic $N_{\rm WD}=1{,}000$ Gaia-like massive white-dwarf population template). Zero claims from real observational catalogs are made in Wave 1.

---

## Executive Verdict (Brutally Honest First-Principles Audit)

1. **AQN Electrosphere Radiation & Exact Energy Conservation `[ANALYTIC / EXACT]`:**
   - Re-derived from scratch from the planar Boltzmann-Poisson electrosphere profile $n(z) = \frac{T}{2\pi\alpha\hbar c (z+\bar{z})^2}$ and exact non-relativistic $e^+ e^+$ electric-quadrupole bremsstrahlung (Fedyushin 1952; Maxon & Corman 1967; Gould 1980).
   - Every scaling exponent in Forbes & Zhitnitsky (2008) $F_{\rm tot}^{\rm FZ}(T) = \frac{16}{3\pi}\alpha^{5/2} T^4 (T/m_e)^{1/4} = 1.8056\times 10^6\,(T/1\,\text{eV})^{17/4}\,\text{erg cm}^{-2}\text{s}^{-1}$ follows strictly from the vanishing of identical-particle electric-dipole radiation (introducing the $(T/m_e)$ quadrupole factor).
   - **Two First-Principles Corrections Uncovered:**
     1. The exact thermally averaged quadrupole integral $\int_0^\infty g_{\rm exact}(x)\,dx = \frac{25}{6}(44-3\pi^2) = 59.963278$ reproduces $\frac{4}{45}\times 60 = \frac{16}{3}$ to $0.061\%$ while guaranteeing exact energy conservation $\int_0^\infty \frac{dF}{d\omega}\,d\omega = F_{\rm tot}(T)$ (verified to $3.12\times 10^{-9}$ across $T\in[0.1,1000]\,\text{eV}$). By contrast, the piecewise Forbes & Zhitnitsky (2008) formula $h_{\rm FZ}(x)$ overshoots total flux by **$+3.61\%$** and overestimates the high-energy Wien tail ($\omega \gg T$) by a growing factor $\sim 1.79\sqrt{x}$ ($4.08\times$ at $x=10$, $11.4\times$ at $x=50$).
     2. At $T \lesssim 100\,\text{eV}$, the inner Boltzmann-boundary plasma frequency $\omega_{p,0}(T) = \sqrt{4\pi\alpha c_1}\,m_e^{1/4}T^{3/4} \approx 2.89\,(T/1\,\text{eV})^{3/4}\,\text{eV}$ **exceeds $T$** ($\omega_{p,0}/T = 2.89$ at $1\,\text{eV}$). Exact depth integration above the plasma horizon $\omega_p(z) \le \omega$ introduces the $C^1$-smooth suppression factor $S_{\rm pl}(\omega/\omega_{p,0})$, which reduces $F_{\rm tot}(T)$ to $8.7\%$ of $F_{\rm tot}^{\rm FZ}$ at $1\,\text{eV}$ (scaling $\propto \alpha T^5/m_e$, independent of the inner boundary parameter $c_1$) and shifts the spectral peak blueward to $\omega \approx 3\text{–}4\,T$.

2. **eROSITA Soft X-Rays (`0.2–2.3 keV`) vs GALEX FUV/NUV vs Optical/NIR `[ANALYTIC / EXACT]`:**
   - **eROSITA (`200–2300 eV`) is killed by exponential Wien suppression across ALL neutral gas AND ALL hot galaxy-cluster ICM environments!**
     * In **Fornax ICM** ($n_e = 10^{-3}\,\text{cm}^{-3}$, $v = 400\,\text{km/s}$, $T_{\rm ICM} = 1\,\text{keV}$), **Virgo ICM** ($n_e = 10^{-2}$, $v = 700\,\text{km/s}$, $T_{\rm ICM} = 2\,\text{keV}$), and **Cluster Outskirts** ($n_e = 10^{-4}$, $v = 500\,\text{km/s}$), thermal ICM protons move at $v_{\rm th,p} = 536\text{–}758\,\text{km/s}$ ($E_{\rm kin,p} = 1.5\text{–}5.2\,\text{keV}$), shutting off electrostatic capture ($R_{\rm eff}/R \approx 1.0\text{–}1.4$) across **all three charging closures** and across $M_{\rm AQN} \in [10^{-3}, 10^4]\,\text{g}$. Equilibrium temperatures remain **$T_{\rm AQN} = 0.043\text{–}0.285\,\text{eV}$** (max $0.64\,\text{eV}$ at $M=10^4\,\text{g}$), giving **zero thermal eROSITA flux** ($f_{\rm eROSITA} < 10^{-135}$).
     * Across the full 216-point 3D scan ($M_{\rm AQN}\in[10^{-3},10^4]\,\text{g}$, $n_{\rm gas}\in[10^{-4},10^2]\,\text{cm}^{-3}$, $v_{\rm rel}\in[10,1000]\,\text{km/s}$): **0/216 points** in neutral HI gas and **0/216 points** under exact Keplerian Coulomb focusing (`Closure II`) reach $f_{\rm eROSITA} \ge 1\%$.
     * Thermal eROSITA X-rays ($\ge 1\%$ band fraction, requiring $T_{\rm AQN} \gtrsim 40\,\text{eV}$) occur **only** on 46/216 grid points under Zhitnitsky's unscreened quadratic capture (`Closure I`) in **cold, dense, low-velocity ionized gas** (e.g., dwarf HII regions or cluster H$\alpha$ cold filaments with $n \gtrsim 0.1\text{–}10\,\text{cm}^{-3}$, $v \lesssim 100\,\text{km/s}$, $M_{\rm AQN} \gtrsim 1\,\text{g}$) — where Closure I simultaneously develops an extreme spherical surface potential $e|\phi(R)| \sim (1\text{–}3)\times 10^4\,T_{\rm AQN} \sim 0.1\text{–}1.2\,\text{MeV}$ that exceeds $T_{\rm AQN}$ by four orders of magnitude.
   - **Neutral HI Dwarfs ($f_{\rm ion}=0$, $n_{\rm HI}=0.1\text{–}1\,\text{cm}^{-3}$, $v=30\,\text{km/s}$):** $T_{\rm AQN} = 0.103\text{–}0.176\,\text{eV}$ (unsuppressed) or $0.221\text{–}0.356\,\text{eV}$ (with plasma-horizon suppression), strictly independent of $M_{\rm AQN}$ and charging closure. The spectrum peaks in **Optical/NIR (`0.5–3 eV`)**, with negligible GALEX FUV ($f_{\rm FUV} \le 9.1\times 10^{-8}$) and zero eROSITA X-rays.
   - **Where GALEX FUV/NUV + EUV Actually Live:** Warm ionized gas ($f_{\rm ion} \in [0.1, 1.0]$, $T_{\rm gas} \sim 10^4\,\text{K}$) in **low-velocity-dispersion dwarfs** ($v \sim 20\text{–}50\,\text{km/s}$) and **Milky Way WIM** ($v \sim 220\,\text{km/s}$). Under `Closure I`, MW WIM ($M=16.7\,\text{g}$) yields $T_{\rm AQN} = 0.87\text{–}0.96\,\text{eV}$ (reproducing Zhitnitsky's published $\sim 1\,\text{eV}$ GALEX diffuse UV scale), while Dwarf WIM/HII yields $T_{\rm AQN} = 4.4\text{–}21.6\,\text{eV}$ (placing $7\text{–}21\%$ of bolometric power directly into GALEX FUV and $9\text{–}91\%$ into HI-ionizing EUV, making `Closure I` acutely falsifiable by Wave-2 SPARC/LITTLE THINGS + GALEX cross-correlations!). Under exact orbital Coulomb focusing (`Closure II`), Dwarf HII drops to $T_{\rm AQN} = 0.50\,\text{eV}$ ($f_{\rm FUV} = 1.1\times 10^{-6}$), and under spherical thermionic/OML equilibrium (`Closure III`) it drops to $0.11\,\text{eV}$.

3. **White-Dwarf Thermonuclear Ignition — Elastic Macros vs Annihilating Anti-AQNs `[ANALYTIC / EXACT]` + `[SYNTHETIC BENCHMARK]`:**
   - Solved exact General Relativistic TOV + Chandrasekhar + Salpeter C/O white-dwarf profiles across $M_{\rm WD}\in[0.859, 1.381]\,M_\odot$ ($\rho_c\in[1.5\times 10^7, 2.0\times 10^{10}]\,\text{g cm}^{-3}$, hydrostatic residual $\le 2.26\times 10^{-7}$).
   - Solved the exact 1D spherical ($d=3$) and cylindrical ($d=2$) reactive-diffusive $^{12}\text{C}+{}^{12}\text{C}$ flame-propagation PDE with CF88 rates, Salpeter/Itoh strong screening, Yakovlev-Urpin electron conductivity, exact degenerate heat capacity, and explicit $^{12}\text{C}$ fuel depletion. Pure-diffusion energy conservation holds to $\le 7.68\times 10^{-16}$, grid convergence ($N=48\to 64$) is $0.06\%$, and the derived spherical trigger radii match Timmes & Woosley (1992) Table 6 across four orders of magnitude in density ($\text{PDE}/\text{TW92} = 2.25, 0.57, 1.14, 1.07$ at $\rho = 10^7, 10^8, 10^9, 10^{10}\,\text{g cm}^{-3}$).
   - **Critical Anti-AQN Mass-Ablation Discovery:** An anti-AQN entering a WD obeys $\frac{dR}{ds} = -\frac{f_{\rm ann}\rho(s)}{4\rho_{\rm nuc}}$, giving an exact destruction column depth $\Sigma_{\rm destroy} = \frac{4\rho_{\rm nuc} R_0}{f_{\rm ann}} = 3.15\times 10^{10}\,(M_{\rm AQN}/16.7\,\text{g})^{1/3}\,f_{\rm ann}^{-1}\,\text{g cm}^{-2}$. Because the WD outer envelope down to the minimum C-ignition density $\rho = 10^7\,\text{g cm}^{-3}$ has column density $\Sigma(\rho=10^7) \sim (0.5\text{–}3)\times 10^{14}\,\text{g cm}^{-2}$, **canonical anti-AQNs ($M_{\rm AQN}\in[10^{-3}, 10^4]\,\text{g}$) annihilate completely in the outer non-degenerate crust ($\rho_{\rm stop}\lesssim 10^5\,\text{g cm}^{-3}$) and NEVER reach the C/O core ($N_{\rm exp} = 0$ identically)**. Their bolometric heating of a cold $3000\,\text{K}$ WD is also negligible ($L_{\rm heat}/L_{3000\rm K} = 7.95\times 10^{-4}$).
   - **Genuine WD Discovery Windows (`[SYNTHETIC BENCHMARK]`, $N_{\rm WD}=1{,}000$, conservative $f_{\rm CO}$):**
     * **Super-heavy annihilating anti-AQNs ($f_{\rm ann}=1$):** Excluded across **$M_{\rm AQN}\in[10^{11}, 10^{23}]\,\text{g}$** (reaching $3\text{–}4$ orders of magnitude lower in mass than elastic nuclear-density Macros at $[10^{14}, 10^{23}]\,\text{g}$, because the $(2\kappa_{\rm ann} c^2 / v_{\rm esc}^2) \sim 200\text{–}1{,}500\times$ annihilation boost ignites carbon as soon as the nugget reaches $\rho \ge 10^7\,\text{g cm}^{-3}$).
     * **General elastic composite Macros $(M_X, \sigma_X)$:** Excluded across **$M_X\in[10^8, 10^{23}]\,\text{g}$** and **$\sigma_X\in[10^{-10}, 10^2]\,\text{cm}^2$** via exact drag-coupled chord integration and unified narrow/wide track ignition criteria.

---

## Pillar 1: First-Principles AQN Electrosphere Radiation & Energy Balance

### 1.1 Electrosphere Structure and Planar Boltzmann-Poisson Profile `[ANALYTIC / EXACT]`

An anti-matter AQN of baryon number $B$ and mass $M_{\rm AQN} \simeq B m_p$ consists of a nuclear-density color-superconducting (CFL/2SC) antiquark core of density $\rho_{\rm nuc} \simeq 3.5\times 10^{14}\,\text{g cm}^{-3}$ and physical radius
$$R = \left(\frac{3 M_{\rm AQN}}{4\pi \rho_{\rm nuc}}\right)^{1/3} = 2.250\times 10^{-5}\,\text{cm}\left(\frac{M_{\rm AQN}}{16.7\,\text{g}}\right)^{1/3}\left(\frac{3.5\times 10^{14}\,\text{g cm}^{-3}}{\rho_{\rm nuc}}\right)^{1/3}.$$
In the standard AQN baryogenesis scenario ($\Omega_{\rm DM}/\Omega_B \approx 5$ with $B_{\rm anti} - B_{\rm mat} = B_{\rm vis}$ and $B_{\rm anti} + B_{\rm mat} = 5 B_{\rm vis}$), the mass fraction of dark matter in annihilating anti-AQNs is $f_{\rm anti} = 3/5 = 0.6$.

Outside the negatively charged antiquark core ($z = r - R > 0$, planar approximation valid for $z \ll R$), the neutralizing positron cloud at non-relativistic temperature $T \ll m_e c^2$ obeys Gaussian-CGS Poisson-Boltzmann equilibrium. Writing the positron binding potential energy as $\psi(z) \equiv -e\phi(z) > 0$ with $n(z) = \bar{n}\,e^{\psi(z)/T}$:
$$\frac{d^2 \psi}{dz^2} = 4\pi e^2 n(z) = 4\pi \alpha \hbar c \, \bar{n}\,e^{\psi/T}.$$
Setting $u(z) = \psi(z)/T$ and integrating with $e^u \to 0$, $u' \to 0$ as $z \to \infty$ gives $\frac{1}{2}(u')^2 = \kappa^2 e^u$ ($\kappa^2 \equiv 4\pi\alpha\hbar c\,\bar{n}/T$), whose exact unique solution is
$$n(z) = \frac{T}{2\pi \alpha \hbar c}\frac{1}{(z + \bar{z})^2} \qquad \left(\text{natural units } \hbar = c = k_B = 1:\; n(z) = \frac{T}{2\pi\alpha (z + \bar{z})^2}\right).$$
Matching the inner Boltzmann boundary $z = 0$ to the non-relativistic quantum degeneracy scale $n(0) = c_1 (m_e T / \hbar^2)^{3/2}$ fixes the scale height:
$$\frac{1}{\bar{z}} = \sqrt{2\pi \alpha c_1}\,\frac{m_e^{3/4} T^{1/4}}{\hbar^{3/2} c^{-1/2}} \quad\text{(natural units: }\bar{z}^{-1} = \sqrt{2\pi\alpha c_1}\,m_e^{3/4} T^{1/4}\text{)},$$
where $c_1^{\rm Bolt} = 2/(2\pi)^{3/2} = 0.12699$ is the exact spin-$1/2$ non-relativistic Boltzmann density at $\mu = 0$. Integrating $n(z)^2$ over the Boltzmann layer yields:
$$\int_0^\infty n(z)^2\,dz = \left(\frac{T}{2\pi\alpha}\right)^2 \frac{1}{3\bar{z}^3} = \frac{\sqrt{2}}{6\sqrt{\pi}}\,c_1^{3/2}\,\alpha^{-1/2}\,m_e^{9/4}\,T^{11/4}.$$

### 1.2 Exact $e^+ e^+$ Electric-Quadrupole Bremsstrahlung, $F_{\rm tot}(T)$, and Audit of FZ08 `[ANALYTIC / EXACT]`

Because the electrosphere consists exclusively of identical positrons ($q_1/m_1 = q_2/m_2$), the center-of-mass electric dipole moment vanishes identically ($\ddot{\mathbf{d}} = 0$). Leading radiation is therefore electric quadrupole (order $v^2/c^2 \sim T/m_e$ relative to $e$-$p$ dipole bremsstrahlung). In the non-relativistic Born limit, the exact angle-integrated differential cross section for CM energy $E = \frac{1}{4} m_e v_{\rm rel}^2$ emitting a photon $\omega = y E$ ($y \in (0, 1]$) is (Fedyushin 1952; Maxon & Corman 1967 Eq. 17; Gould 1980 Eq. 50):
$$\omega \frac{d\sigma_{ee}^{\rm NR}}{d\omega} = \frac{4}{15}\frac{\alpha^3}{m_e^2}\,F_{\rm Gould}(y),$$
$$F_{\rm Gould}(y) = \left[17 - \frac{3 y^2}{(2-y)^2}\right]\sqrt{1-y} + \frac{12(2-y)^4 - 7 y^2(2-y)^2 - 3 y^4}{(2-y)^3}\ln\!\left(\frac{1 + \sqrt{1-y}}{\sqrt{y}}\right).$$
Thermally averaging $\frac{1}{2} n^2 \langle v_{\rm rel}\,\omega \frac{d\sigma_{ee}}{d\omega}\rangle$ over the relative Maxwell-Boltzmann distribution ($u \equiv E/T$, $x \equiv \omega/T$) gives the exact volume spectral emissivity:
$$\frac{dQ_{ee}^{\rm exact}}{dV\,dt\,d\omega} = \frac{8}{15\sqrt{\pi}}\,\frac{\alpha^3 n^2 T^{1/2}}{m_e^{5/2}}\,g_{\rm exact}(x), \qquad g_{\rm exact}(x) \equiv \int_x^\infty u\,e^{-u}\,F_{\rm Gould}\!\left(\frac{x}{u}\right)du.$$
Integrating over $d\omega = T\,dx$ reproduces the exact Gould (1980) / Svensson (1982) total $e$-$e$ volume emissivity to machine precision ($6.10\times 10^{-15}$ relative error in `wave1_aqn_engine.py`):
$$\int_0^\infty g_{\rm exact}(x)\,dx = 2\int_0^1 F_{\rm Gould}(y)\,dy = \frac{25}{6}(44 - 3\pi^2) = 59.96327832,$$
$$\epsilon_{ee}^{\rm exact} = \frac{20(44 - 3\pi^2)}{9\sqrt{\pi}}\,\frac{\alpha^3 n^2 T^{3/2}}{m_e^{5/2}} = 18.043017\,\frac{\alpha^3 n^2 T^{3/2}}{m_e^{5/2}}.$$
Multiplying by the outward-hemisphere escape factor $\frac{1}{2}$ and integrating over $\int_0^\infty n(z)^2\,dz$ gives:
$$\frac{dF_{\rm out}}{d\omega} = \frac{2\sqrt{2}}{45\pi}\,c_1^{3/2}\,\alpha^{5/2}\,T^3\left(\frac{T}{m_e}\right)^{1/4} g_{\rm exact}\!\left(\frac{\omega}{T}\right),$$
which reproduces the exact canonical Forbes & Zhitnitsky (2008) scaling $F_{\rm tot}^{\rm FZ}(T) \propto \alpha^{5/2} T^4 (T/m_e)^{1/4}$. Setting the effective boundary coefficient $c_1^{\rm FZ} = 2^{1/3} = 1.25992$ yields $\frac{2\sqrt{2}}{45\pi}(c_1^{\rm FZ})^{3/2} = \frac{4}{45\pi}$ and $\frac{4}{45\pi}\times 59.963278 = \frac{16}{3\pi}\times 0.999388$:
$$F_{\rm tot}^{\rm FZ}(T) = \frac{16}{3}\frac{T^4 \alpha^{5/2}}{\pi}\sqrt[4]{\frac{T}{m_e}} \quad \xrightarrow{\text{CGS}} \quad 1.805630\times 10^6 \left(\frac{T}{1\,\text{eV}}\right)^{17/4}\,\text{erg cm}^{-2}\text{s}^{-1},$$
using the exact natural-to-CGS flux conversion $1\,\text{eV}^4 = \frac{1\,\text{eV}}{(\hbar c)^2 \hbar} = 6.251319359\times 10^{12}\,\text{erg cm}^{-2}\text{s}^{-1}$ (validated against CODATA $\sigma_{\rm SB} = \frac{\pi^2}{60}\text{eV}^4/(11604.518\,\text{K})^4 = 5.670374423\times 10^{-5}\,\text{erg cm}^{-2}\text{s}^{-1}\text{K}^{-4}$, relative error $7.11\times 10^{-10}$). Relative to a blackbody, $F_{\rm tot}^{\rm FZ}(T)/(\sigma_{\rm SB} T^4) = 1.756\times 10^{-6}\,(T/1\,\text{eV})^{1/4}$.

**Key Normalization & Boundary Sensitivity Audit:**
1. **Exact energy-conserving spectral shape:** Defining $\tilde{g}_{\rm exact}(x) \equiv g_{\rm exact}(x) / I_{g,\rm exact}$ with $\frac{dF_{\rm exact}}{d\omega} = \frac{F_{\rm tot}^{\rm FZ}(T)}{T}\tilde{g}_{\rm exact}(\omega/T)$ satisfies $\int_0^\infty \frac{dF_{\rm exact}}{d\omega}\,d\omega = F_{\rm tot}^{\rm FZ}(T)$ to $3.12\times 10^{-9}$.
2. **Audit of FZ08 piecewise approximation $h_{\rm FZ}(x)$:** Using $h_{\rm FZ}(x) = 17 - 12\ln(x/2)$ ($x<1$) and $17 + 12\ln 2$ ($x\ge 1$) produces $\frac{4}{45}\int_0^\infty (1+x)e^{-x}h_{\rm FZ}(x)\,dx = 5.52609$ vs $16/3 = 5.33333$ (a **$+3.61\%$** normalization excess). Crucially, in the Wien tail ($x \gg 1$), $g_{\rm exact}(x) \sim 8\sqrt{\pi x}\,e^{-x}$ whereas $(1+x)e^{-x}h_{\rm FZ}(x) \sim 25.32\,x\,e^{-x}$, causing FZ08 to overestimate the Wien tail by **$1.37\times$ ($x=2$), $2.53\times$ ($x=5$), $4.08\times$ ($x=10$), $6.48\times$ ($x=20$), and $11.41\times$ ($x=50$)**.
3. **Boundary normalization sensitivity ($c_1^{\rm Bolt} = 0.127$ vs $c_1^{\rm FZ} = 1.26$):** Using pure non-degenerate Boltzmann density $c_1^{\rm Bolt}$ without inner degenerate-layer contribution reduces unsuppressed $F_{\rm tot}$ by $(0.127/1.26)^{3/2} = 0.032\times$, which shifts $T_{\rm AQN} \propto F_{\rm tot}^{-4/17}$ upward by $31^{4/17} = 2.24\times$. However, as shown next, at $T \lesssim 100\,\text{eV}$ the **plasma frequency horizon** hides $z=0$ and removes the $c_1$ dependence entirely!

### 1.3 Exact Plasma-Frequency Horizon Suppression $S_{\rm pl}(\omega/\omega_{p,0})$ `[ANALYTIC / EXACT]`

At height $z$, the local positron plasma frequency is $\omega_p(z) = \sqrt{4\pi\alpha n(z)/m_e} = \omega_{p,0}\,\frac{\bar{z}}{z+\bar{z}}$, where
$$\omega_{p,0}(T) = \sqrt{4\pi\alpha c_1}\,m_e^{1/4}\,T^{3/4} = 2.885\,\text{eV}\left(\frac{c_1}{c_1^{\rm Bolt}}\right)^{1/2}\left(\frac{T}{1\,\text{eV}}\right)^{3/4}.$$
Photons of frequency $\omega$ can only propagate outward from heights $z \ge z_{\rm crit}(\omega)$ where $\omega_p(z) \le \omega$, weighted by the photon phase-space dispersion factor $\sqrt{1 - \omega_p(z)^2/\omega^2}$. Changing variable to $u = \bar{z}/(z+\bar{z}) \in (0, 1]$ and setting $r \equiv \omega/\omega_{p,0}$ yields the exact closed-form suppression factor:
$$S_{\rm pl}(r) = 3\int_0^{\min(1, r)} u^2 \sqrt{1 - \frac{u^2}{r^2}}\,du = \begin{cases} \dfrac{3\pi}{16}\,r^3, & r \le 1, \\[8pt] \dfrac{3}{8}\,r^3\left[\arcsin\!\left(\dfrac{1}{r}\right) - \dfrac{1}{r}\!\left(1 - \dfrac{2}{r^2}\right)\sqrt{1 - \dfrac{1}{r^2}}\right], & r > 1. \end{cases}$$
$S_{\rm pl}(r)$ is strictly $C^1$ across $r=1$ ($S_{\rm pl}(1) = \frac{3\pi}{16}$, $S'_{\rm pl}(1^-) = S'_{\rm pl}(1^+) = \frac{9\pi}{16}$, with $S_{\rm pl}(1+\epsilon) = \frac{3\pi}{16} + \frac{9\pi}{16}\epsilon - 2\sqrt{2}\,\epsilon^{3/2} + O(\epsilon^2)$, verified numerically to $8.17\times 10^{-7}$), and approaches $1 - \frac{3}{10 r^2}$ as $r \to \infty$.

When $\omega < \omega_{p,0}$, the inner boundary $c_1$ cancels identically: $\frac{dF_{\rm pl}}{d\omega} = \frac{\sqrt{2}}{480\pi^{3/2}}\frac{\alpha T \omega^3}{m_e} g_{\rm exact}(\omega/T)$ and $F_{\rm tot}^{\rm pl}(T) \propto \alpha T^5/m_e$. Consequently, at $T = 0.2\text{–}10\,\text{eV}$, plasma-horizon reflection cuts total radiative cooling to $3.6\%\text{–}21.5\%$ of $F_{\rm tot}^{\rm FZ}(T)$, which raises equilibrium $T_{\rm AQN}$ by $1.4\text{–}2.2\times$ and pushes spectral weight blueward from IR/optical into NUV/FUV/EUV. Notice also that plasma reflection ($\omega \lesssim \omega_{p,0} \sim 3\,\text{eV}$) acts orders of magnitude higher in frequency than free-free self-absorption ($\omega_{\rm RJ} \approx 4.4\times 10^{-3}\,\text{eV}$ at $T=1\,\text{eV}$), automatically preventing any Rayleigh-Jeans blackbody violation.

### 1.4 Coupled Energy Balance & Three Ionized-Gas Charging Closures `[ANALYTIC / EXACT]`

An anti-AQN moving at relative speed $v_{\rm rel}$ through gas of density $n_{\rm gas}$, temperature $T_{\rm gas}$, and ionization fraction $f_{\rm ion} \in [0, 1]$ experiences an effective proton encounter speed $v_{\rm eff} = \sqrt{v_{\rm rel}^2 + 3 k_B T_{\rm gas}/m_p}$ (kinetic energy $E_{\rm kin,p} = \frac{1}{2} m_p v_{\rm eff}^2$) and surface annihilation heating flux:
$$F_{\rm ann}(T, R_{\rm eff}) = \frac{\dot{E}_{\rm ann}}{4\pi R^2} = \frac{1}{4}\,\kappa_{\rm eff}\,(2 m_p c^2)\,n_{\rm gas}\,v_{\rm eff}\left[(1 - f_{\rm ion}) + f_{\rm ion}\left(\frac{R_{\rm eff}}{R}\right)^2\right],$$
where $\kappa_{\rm eff} \equiv (1-g) f_{\rm ann}$ ($\kappa_{\rm eff} = 0.5$ canonical benchmark; $(1-g)\simeq 0.9$ thermalized fraction). For neutral HI ($f_{\rm ion} = 0$), $R_{\rm eff} = R$ and $T_{\rm AQN}$ is independent of $M_{\rm AQN}$:
$$T_{\rm AQN}^{\rm neutral} = 0.176\,\text{eV}\left(\frac{\kappa_{\rm eff}}{0.5}\right)^{4/17}\left(\frac{n_{\rm HI}}{1\,\text{cm}^{-3}}\right)^{4/17}\left(\frac{v_{\rm eff}}{30\,\text{km/s}}\right)^{4/17}.$$
For ionized gas ($f_{\rm ion} > 0$), we solve $F_{\rm rad}(T) = F_{\rm ann}(T, R_{\rm eff})$ across **three physically distinct electrostatic closures** (always capped at the ambient Debye length $\lambda_D = \sqrt{k_B T_{\rm gas}/(4\pi f_{\rm ion} n_{\rm gas} e^2)}$):

| Closure | Net Charge $Q$ / Surface Potential $e|\phi(R)|$ | Capture Enhancement $(R_{\rm eff}/R)^2$ | Ionized Equilibrium Scaling ($R_{\rm eff} \gg R$) | Volumetric Emissivity Scaling $\varepsilon_{\rm bol}$ |
| :--- | :--- | :--- | :--- | :--- |
| **Closure I (`zhitnitsky`)** | $Q_{\rm Zhit} = \sqrt{\frac{8\pi c_1}{\alpha}}\,R^2 m_e^{3/4} T^{5/4}$ | $\max\!\left(1,\; \dfrac{e|\phi(R)|}{E_{\rm kin,p}}\right)^2$ | $T \propto n_{\rm gas}^{4/7} M_{\rm AQN}^{8/21} v_{\rm eff}^{-12/7}$ | $\propto f_{\rm DM}\rho_{\rm DM} M_{\rm AQN}^{+9/7} n_{\rm gas}^{17/7} v_{\rm eff}^{-51/7}$ |
| **Closure II (`coulomb_focusing`)** | Same $Q_{\rm Zhit}(T)$ | $1 + \dfrac{e|\phi(R)|}{E_{\rm kin,p}}$ (exact Keplerian) | $T \propto n_{\rm gas}^{1/3} M_{\rm AQN}^{1/9} v_{\rm eff}^{-1/3}$ | $\propto f_{\rm DM}\rho_{\rm DM} M_{\rm AQN}^{+5/36} n_{\rm gas}^{17/12} v_{\rm eff}^{-17/12}$ |
| **Closure III (`thermionic_oml`)** | $e|\phi(R)| = \max(2.504\,T_{\rm gas},\,10\,T_{\rm AQN})$ | $1 + \dfrac{e|\phi(R)|}{E_{\rm kin,p}}$ (exact Keplerian) | $T \propto (n_{\rm gas} v_{\rm eff})^{4/17}$ ($R_{\rm eff}\sim R$) | $\propto f_{\rm DM}\rho_{\rm DM} M_{\rm AQN}^{-1/3} n_{\rm gas} v_{\rm eff}$ |

**First-Principles Electrostatics Audit of Closure I:** If all outer planar positrons $Q_{\rm Zhit}$ are stripped to infinity, the resulting spherical Coulomb potential at the quark surface is $e|\phi(R)| = \frac{\alpha\hbar c Q_{\rm Zhit}}{R} = 2(R/\bar{z}) T \sim (5\times 10^3\text{–}3\times 10^4)\,T_{\rm AQN}$. In Dwarf HII ($T_{\rm AQN}=21.6\,\text{eV}$), this reaches $e|\phi(R)| = 487\,\text{keV}$ (approaching the supercritical QED pair-creation threshold $2 m_e c^2 = 1.022\,\text{MeV}$ for $T \gtrsim 40\,\text{eV}$ in Cluster Cold Filaments!). Thermal positrons at $T_{\rm AQN}$ cannot surmount a $10^4\,T_{\rm AQN}$ barrier; moreover, in a collisionless plasma without dissipation inside $r \sim R_{\rm eff}$, angular momentum conservation restricts capture onto $r=R$ to linear Coulomb focusing (`Closure II`) rather than quadratic (`Closure I`). We retain all three closures in Wave 1/Wave 2 so Wave 2 can directly test Zhitnitsky's published `Closure I` alongside the physically self-consistent `Closure II` and `Closure III`.

### 1.5 Exact Band Fractions vs Temperature & Benchmark Environments `[ANALYTIC / EXACT]`

Exact observational band definitions ($hc = 12398.41984\,\text{eV}\,\text{\AA}$): Optical/NIR (`0.50–3.00 eV`), **GALEX NUV** (`1771–2831 Å` = `4.3795–7.0008 eV`), **GALEX FUV** (`1344–1786 Å` = `6.9420–9.2250 eV`), **EUV** (`13.6–100.0 eV`), and **eROSITA Soft X-ray** (`200–2300 eV`).

| $T_{\rm AQN}$ [eV] | $F_{\rm tot}^{\rm FZ}$ [$\text{erg cm}^{-2}\text{s}^{-1}$] | $F_{\rm pl}/F_{\rm FZ}$ | $\omega_{p,0}^{\rm Bolt}$ [eV] | Opt/NIR | GALEX NUV | GALEX FUV | EUV (`13.6–100`) | eROSITA (`0.2–2.3 keV`) | Pl-Supp FUV / eROSITA |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $0.2$ | $1.93\times 10^3$ | $0.036$ | $0.86$ | $7.89\times 10^{-2}$ | $4.41\times 10^{-10}$ | $1.40\times 10^{-15}$ | $6.32\times 10^{-30}$ | $0$ | $3.87\times 10^{-14}$ / $0$ |
| $0.5$ | $9.49\times 10^4$ | $0.061$ | $1.72$ | $3.39\times 10^{-1}$ | $1.77\times 10^{-4}$ | $1.16\times 10^{-6}$ | $2.35\times 10^{-12}$ | $9.22\times 10^{-174}$ | $1.87\times 10^{-5}$ / $1.5\times 10^{-172}$ |
| $1.0$ | $1.81\times 10^6$ | $0.087$ | $2.89$ | $5.17\times 10^{-1}$ | $1.17\times 10^{-2}$ | $9.35\times 10^{-4}$ | $1.55\times 10^{-6}$ | $4.79\times 10^{-87}$ | $1.03\times 10^{-2}$ / $5.5\times 10^{-86}$ |
| $2.0$ | $3.44\times 10^7$ | $0.119$ | $4.85$ | $5.27\times 10^{-1}$ | $7.68\times 10^{-2}$ | $2.06\times 10^{-2}$ | $1.20\times 10^{-3}$ | $9.42\times 10^{-44}$ | $1.52\times 10^{-1}$ / $7.9\times 10^{-43}$ |
| $5.0$ | $1.69\times 10^9$ | $0.170$ | $9.65$ | $3.62\times 10^{-1}$ | $1.56\times 10^{-1}$ | $8.40\times 10^{-2}$ | $6.37\times 10^{-2}$ | $7.43\times 10^{-18}$ | $1.69\times 10^{-1}$ / $4.4\times 10^{-17}$ |
| $10.0$ | $3.21\times 10^{10}$ | $0.215$ | $16.22$ | $2.31\times 10^{-1}$ | $1.42\times 10^{-1}$ | $9.48\times 10^{-2}$ | $2.40\times 10^{-1}$ | $2.86\times 10^{-9}$ | $3.22\times 10^{-2}$ / $1.3\times 10^{-8}$ |
| $25.0$ | $1.58\times 10^{12}$ | $0.280$ | $32.26$ | $1.16\times 10^{-1}$ | $8.72\times 10^{-2}$ | $6.62\times 10^{-2}$ | $5.22\times 10^{-1}$ | $3.73\times 10^{-4}$ | $2.21\times 10^{-3}$ / $1.3\times 10^{-3}$ |
| $50.0$ | $3.00\times 10^{13}$ | $0.332$ | $54.25$ | $6.57\times 10^{-2}$ | $5.34\times 10^{-2}$ | $4.23\times 10^{-2}$ | $5.90\times 10^{-1}$ | $1.84\times 10^{-2}$ | $2.51\times 10^{-4}$ / $5.4\times 10^{-2}$ |
| $100.0$ | $5.71\times 10^{14}$ | $0.386$ | $91.24$ | $3.66\times 10^{-2}$ | $3.11\times 10^{-2}$ | $2.52\times 10^{-2}$ | $4.94\times 10^{-1}$ | $1.28\times 10^{-1}$ | $2.71\times 10^{-5}$ / $3.2\times 10^{-1}$ |

**Benchmark Astrophysical Environments ($M_{\rm AQN} = 16.7\,\text{g}$, $B = 10^{25}$, $\kappa_{\rm eff} = 0.5$) `[ANALYTIC / EXACT]`:**

| Environment | Closure I (`zhitnitsky_canon`): $T$ [eV] ($R_{\rm eff}/R$) | Closure I + Plasma: $T$ [eV] ($R_{\rm eff}/R$) | Closure II (`coulomb_foc`): $T$ [eV] ($R_{\rm eff}/R$) | Closure III (`therm_oml`): $T$ [eV] ($R_{\rm eff}/R$) | Dominant Thermal Band (Closure I / II) | eROSITA Fraction (Max across closures) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **Dwarf HI low** ($n=0.1, v=30, f_i=0$) | $0.103$ ($1.0$) | $0.221$ ($1.0$) | $0.103$ ($1.0$) | $0.103$ ($1.0$) | NIR / IR | $0$ |
| **Dwarf HI core** ($n=1.0, v=30, f_i=0$) | $0.176$ ($1.0$) | $0.356$ ($1.0$) | $0.176$ ($1.0$) | $0.176$ ($1.0$) | Optical / NIR | $\le 9\times 10^{-243}$ |
| **Dwarf WIM** ($n=0.1, v=30, f_i=0.1$) | $5.785$ ($1.57\times 10^4$) | $4.403$ ($3.54\times 10^3$) | $0.234$ ($16.9$) | $0.106$ ($1.2$) | **NUV+FUV+EUV** / NIR | $1.6\times 10^{-15}$ |
| **Dwarf HII** ($n=0.1, v=30, f_i=1.0$) | $21.56$ ($8.13\times 10^4$) | $13.30$ ($1.41\times 10^4$) | $0.498$ ($27.1$) | $0.113$ ($1.2$) | **EUV+FUV+NUV** / Opt | $1.1\times 10^{-4}$ |
| **MW WNM** ($n=0.5, v=220, f_i=0.05$) | $0.415$ ($13.8$) | $0.601$ ($6.9$) | $0.258$ ($2.9$) | $0.239$ ($1.0$) | Opt / Opt | $1.5\times 10^{-143}$ |
| **MW WIM** ($n=0.1, v=220, f_i=1.0$) | $0.868$ ($34.6$) | $0.958$ ($12.4$) | $0.277$ ($3.0$) | $0.164$ ($1.0$) | **Opt+NUV+FUV** / NIR | $9.0\times 10^{-90}$ |
| **MW MolCloud** ($n=100, v=220, f_i=0$) | $0.832$ ($1.0$) | $1.423$ ($1.0$) | $0.832$ ($1.0$) | $0.832$ ($1.0$) | Opt + NUV/FUV (Pl) | $2.7\times 10^{-60}$ |
| **Fornax ICM** ($n_e=10^{-3}, v=400, 1\,\text{keV}$) | $0.072$ ($1.0$) | $0.162$ ($1.0$) | $0.075$ ($1.1$) | $0.085$ ($1.4$) | IR / IR | **$0$** |
| **Virgo ICM** ($n_e=10^{-2}, v=700, 2\,\text{keV}$) | $0.137$ ($1.0$) | $0.285$ ($1.0$) | $0.142$ ($1.1$) | $0.159$ ($1.4$) | IR-Opt / IR | **$0$** |
| **Cluster Outsk** ($n_e=10^{-4}, v=500, 1\,\text{keV}$) | $0.043$ ($1.0$) | $0.103$ ($1.0$) | $0.044$ ($1.0$) | $0.050$ ($1.4$) | FIR / FIR | **$0$** |
| **Cluster Cold Fil** ($n=10, v=100, 1\,\text{eV}$) | $45.71$ ($2.32\times 10^4$) | $25.41$ ($3.53\times 10^3$) | $1.604$ ($18.8$) | $0.410$ ($1.0$) | **EUV+eROSITA** / Opt+UV | $1.27\times 10^{-2}$ (Cl. I only!) |

**3D Scan Verdict ($M_{\rm AQN}\in[10^{-3}, 10^4]\,\text{g}$, $n_{\rm gas}\in[10^{-4}, 10^2]\,\text{cm}^{-3}$, $v_{\rm rel}\in[10, 1000]\,\text{km/s}$, 216 grid points):**
- Neutral HI (`f_ion=0`): $T_{\rm AQN}\in[0.016, 1.19]\,\text{eV}$; **0/216** points have $f_{\rm FUV}\ge 1\%$; **0/216** have $f_{\rm eROSITA}\ge 1\%$.
- Ionized Coulomb Focusing (`Closure II`, $T_{\rm gas}=0.86\,\text{eV}$): $T_{\rm AQN}\in[0.023, 12.36]\,\text{eV}$; **42/216** have $f_{\rm FUV}\ge 1\%$; **0/216** have $f_{\rm eROSITA}\ge 1\%$.
- Ionized Zhitnitsky (`Closure I`, $T_{\rm gas}=0.86\,\text{eV}$): $T_{\rm AQN}\in[0.021, 817.1]\,\text{eV}$; **97/216** have $f_{\rm FUV}\ge 1\%$; **46/216** have $f_{\rm eROSITA}\ge 1\%$ (exclusively cold dense low-$v$ ionized gas, never hot ICM).
- **Non-thermal X-ray footnote:** Non-thermal $p\bar{p}$ annihilation channels ($g\sim 0.1$) escape predominantly at $E_\gamma \sim 511\,\text{keV}$ and $10\text{–}300\,\text{MeV}$ ($\pi^0 \to 2\gamma$). The Ore-Powell orthopositronium $3\gamma$ continuum contributes only $\sim (2.3/511)^2 \sim 2\times 10^{-5}$ of the $511\,\text{keV}$ luminosity inside `0.2–2.3 keV`. Thus **GALEX FUV/NUV + HI thermal-balance heating in gas-rich dwarfs** (not eROSITA cluster-outskirt X-rays!) is the true smoking-gun multi-wavelength channel for canonical AQNs!

---

## Pillar 2: First-Principles Macro / AQN White-Dwarf Thermonuclear Ignition Engine

### 2.1 Exact Relativistic TOV C/O White-Dwarf Sequence `[ANALYTIC / EXACT]`

Using the exact Chandrasekhar (1935) relativistic degenerate electron equation of state ($\mu_e = 2.000$ for 50/50 $^{12}\text{C}/{}^{16}\text{O}$, $B_{\rm Ch} = 1.9479\times 10^6\,\text{g cm}^{-3}$, $A_{\rm Ch} = 6.0023\times 10^{22}\,\text{dyn cm}^{-2}$) plus Salpeter (1961) electrostatic lattice correction $P_{\rm Coul} = -\frac{3}{10}(4\pi/3)^{1/3}\langle Z^{2/3}\rangle e^2 n_e^{4/3}$ and exact relativistic electron internal energy $\varepsilon_{\rm tot} = \rho c^2 + u_e(x_F)$ in the Tolman-Oppenheimer-Volkoff (TOV) equations:

| $\rho_c$ [$\text{g cm}^{-3}$] | $M_{\rm WD}$ [$M_\odot$] | $R_{\rm WD}$ [km] | $v_{\rm esc,surf}/c$ | $v_{\rm esc,core}/c$ | $(c/v_{\rm esc,core})^2$ | $\Sigma_{\rm center}$ [$\text{g cm}^{-2}$] | HSE Residual |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $1.5\times 10^7$ | $0.8593$ | $6383.3$ | $0.0199$ | $0.0323$ | $958$ | $3.612\times 10^{15}$ | $1.07\times 10^{-7}$ |
| $3.5\times 10^7$ | $1.0011$ | $5356.3$ | $0.0235$ | $0.0389$ | $661$ | $6.607\times 10^{15}$ | $1.06\times 10^{-7}$ |
| $1.0\times 10^8$ | $1.1442$ | $4253.7$ | $0.0282$ | $0.0482$ | $431$ | $1.372\times 10^{16}$ | $7.37\times 10^{-8}$ |
| $3.0\times 10^8$ | $1.2510$ | $3289.3$ | $0.0335$ | $0.0593$ | $285$ | $2.908\times 10^{16}$ | $6.46\times 10^{-8}$ |
| $1.0\times 10^9$ | $1.3239$ | $2435.1$ | $0.0401$ | $0.0735$ | $185$ | $6.556\times 10^{16}$ | $8.18\times 10^{-8}$ |
| $3.0\times 10^9$ | $1.3603$ | $1819.7$ | $0.0470$ | $0.0888$ | $127$ | $1.369\times 10^{17}$ | $1.65\times 10^{-7}$ |
| $1.0\times 10^{10}$ | $1.3782$ | $1299.6$ | $0.0560$ | $0.1088$ | $84$ | $3.058\times 10^{17}$ | $2.26\times 10^{-7}$ |
| $2.0\times 10^{10}$ | $1.3813$ | $1062.8$ | $0.0620$ | $0.1222$ | $67$ | $4.851\times 10^{17}$ | $1.97\times 10^{-7}$ |

Note that GR + Coulomb softening brings the exact C/O Chandrasekhar ceiling to $M_{\max}^{\rm CO} = 1.3813\,M_\odot$ at $\rho_c = 2\times 10^{10}\,\text{g cm}^{-3}$ (just before inverse $\beta$-decay neutronization).

### 2.2 1D Reactive-Diffusive Carbon-Ignition PDE Validated vs Timmes & Woosley (1992) `[ANALYTIC / EXACT]`

We solve the exact 1D spherical ($d=3$) and cylindrical ($d=2$) conservative reactive-diffusive PDE system for thermal energy density $u(r, t)$ and $^{12}\text{C}$ mass fraction $X_{\rm C}(r, t)$:
$$\frac{\partial u}{\partial t} = \frac{1}{r^{d-1}}\frac{\partial}{\partial r}\!\left(r^{d-1}\kappa(\rho, T)\frac{\partial T}{\partial r}\right) + \rho\,(-\dot{X}_{\rm C})\frac{q_{\rm CO}}{0.5}, \qquad \frac{\partial X_{\rm C}}{\partial t} = -\frac{\rho X_{\rm C}^2}{12}\,(N_A\langle\sigma v\rangle_{\rm CF88})\,f_{\rm scr}(\rho, T),$$
with exact ion + Sommerfeld relativistic electron + radiation heat capacity $c_V(\rho, T)$, Yakovlev & Urpin (1980) degenerate electron conductivity $\kappa_e$ + radiative conductivity, Caughlan & Fowler (1988) $^{12}\text{C}+{}^{12}\text{C}$ rate, Salpeter/Itoh strong screening $H_{12} = 1.0573(2^{5/3}-2)\Gamma_{\rm C}$, and Timmes & Woosley (1992) 50/50 C/O burn release $q_{\rm CO} = 5.6\times 10^{17}\,\text{erg g}^{-1}$. Ignition is defined strictly by an outward self-propagating deflagration wave consuming $>50\%$ of $^{12}\text{C}$ at $r = 4\lambda_{\rm ref}$.

| $\rho$ [$\text{g cm}^{-3}$] | $u_{\rm ig}(4\times 10^9\text{K})$ [$\text{erg cm}^{-3}$] | PDE $R_{\rm trig}$ [cm] | TW92 Table 6 [cm] | PDE / TW92 | $M_{\rm trig}$ [g] | $E_{\rm crit}^{\rm sph}$ [erg] | $(dE/dx)_{\rm crit}^{\rm cyl}$ [$\text{erg cm}^{-1}$] | $\zeta_{\rm cyl}$ | $\tau_{\rm diff}/\tau_{\rm hydro}$ | $v_{\rm cond}$ [$\text{cm s}^{-1}$] |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $10^7$ | $4.957\times 10^{24}$ | $8.33\times 10^{-2}$ | $3.7\times 10^{-2}$ | $2.25$ | $2.42\times 10^4$ | $1.20\times 10^{22}$ | $3.86\times 10^{22}$ | $0.36$ | $7989$ | $4.16\times 10^4$ |
| $10^8$ | $1.975\times 10^{25}$ | $1.37\times 10^{-3}$ | $2.4\times 10^{-3}$ | $0.57$ | $1.08\times 10^0$ | $2.14\times 10^{17}$ | $9.06\times 10^{19}$ | $0.78$ | $1627$ | $3.26\times 10^5$ |
| $10^9$ | $1.067\times 10^{26}$ | $1.48\times 10^{-4}$ | $1.3\times 10^{-4}$ | $1.14$ | $1.37\times 10^{-2}$ | $1.46\times 10^{15}$ | $5.91\times 10^{18}$ | $0.80$ | $557$ | $1.43\times 10^6$ |
| $10^{10}$ | $6.858\times 10^{26}$ | $1.18\times 10^{-5}$ | $1.1\times 10^{-5}$ | $1.07$ | $6.84\times 10^{-5}$ | $4.69\times 10^{12}$ | $2.42\times 10^{17}$ | $0.81$ | $138$ | $8.53\times 10^6$ |

**Hydrodynamic-vs-Conductive Sub-$\lambda_{\rm trig}$ Track Analysis:** Across all core densities $\rho \in [10^7, 10^{10}]\,\text{g cm}^{-3}$, $\tau_{\rm diff}(\lambda_{\rm trig}) / \tau_{\rm hydro}(\lambda_{\rm trig}) = 138\text{–}7989 \gg 1$. Consequently, energy deposited in a narrow track $r_0 \ll \lambda_{\rm trig}$ expands isobarically to pressure equilibrium before thermal conduction acts, so the conservative cylindrical ignition condition is strictly governed by the full trigger-scale linear energy threshold $(dE/dx)_{\rm crit}^{\rm cyl}(\rho) \approx 0.80\,\pi R_{\rm trig}^2 u_{\rm ig}$ (and for wide Macros with $R_X > R_{\rm trig}$, by the energy-density condition $\rho v^2 \ge u_{\rm ig}$).

### 2.3 Radial Penetration, Anti-AQN Mass Ablation, and Population Survival Bounds `[ANALYTIC / EXACT]` + `[SYNTHETIC BENCHMARK]`

Along any chord of pericenter $r_p$ inside a WD, we integrate the exact inward penetration equations:
- **Elastic Macro ($M_X, \sigma_X$):**
  $$\frac{d(v^2)}{ds} = 2 g_\parallel(s) - \frac{2\sigma_X \rho(s)}{M_X} v^2, \qquad \left(\frac{dE}{dx}\right)_{\rm Macro} = \sigma_X \rho v^2 \ge \max\!\left[\left(\frac{dE}{dx}\right)_{\rm crit}^{\rm cyl}(\rho),\; \sigma_X u_{\rm ig}(\rho)\right].$$
- **Annihilating Anti-AQN ($M_{\rm AQN}, f_{\rm ann}$):** Each swept nucleon annihilates one antinucleon in the AQN core, yielding exact analytical radius ablation and coupled drag:
  $$\frac{dR}{ds} = -\frac{f_{\rm ann}\rho(s)}{4\rho_{\rm nuc}} \implies R(s) = R_0 - \frac{f_{\rm ann}}{4\rho_{\rm nuc}}\Sigma(s), \qquad \Sigma_{\rm destroy} = \frac{4\rho_{\rm nuc} R_0}{f_{\rm ann}},$$
  $$\left(\frac{dE}{dx}\right)_{\rm AQN} = \pi R(s)^2 \rho(s)\left[\kappa_{\rm ann} f_{\rm ann}(2 c^2) + (1 - f_{\rm ann}) v(s)^2\right], \qquad \kappa_{\rm ann} = 0.72,$$
  where $\kappa_{\rm ann} = 0.72$ reflects the exact dense-matter pion-capture budget ($\pi^0 \to 2\gamma$ 100% thermalized; $\pi^-$ nuclear-captured on C/O before decay since $\lambda_{\pi N} \sim 10^{-6}\,\text{cm} \ll c\tau_\pi = 780\,\text{cm}$; $\pi^+$ stops and yields $\frac{1}{3}$ to $e^+$ and $\frac{2}{3}$ to escaping $\nu$).

Averaging the gravitationally focused encounter cross section $\pi r_{\rm ig}^2 (1 + v_{\rm esc}(r_{\rm ig})^2/v_\infty^2)$ over a shifted 3D Maxwellian halo ($v_0 = v_{\rm WD} = 220\,\text{km/s}$, $\rho_{\rm DM} = 0.4\,\text{GeV cm}^{-3}$) gives the exact single-WD ignition rate $\Gamma_{\rm ig}$ and joint population survival probability $P_{\rm surv} = \exp(-\sum_i f_{{\rm CO}, i}\,\Gamma_{{\rm ig}, i}\,t_i)$.

On our `[SYNTHETIC BENCHMARK]` Gaia-like massive WD population ($N_{\rm WD} = 1{,}000$ across $1.00\text{–}1.36\,M_\odot$, cooling ages $1.5\text{–}4.0\,\text{Gyr}$, conservative C/O composition fractions $f_{\rm CO} = 1.0, 0.5, 0.3, 0.2, 0.1$ accounting for O/Ne/Mg contamination above $1.1\,M_\odot$):
1. **Canonical Anti-AQNs ($M_{\rm AQN} \in [10^{-3}, 10^4]\,\text{g}$):** $\Sigma_{\rm destroy} \le 2.66\times 10^{11}\,f_{\rm ann}^{-1}\,\text{g cm}^{-2} \ll \Sigma(\rho=10^7) \sim 10^{14}\,\text{g cm}^{-2}$. Every nugget annihilates completely in the outer crust; **$N_{\rm exp} = 0$ identically** ($P_{\rm surv} = 1$). Even steady bolometric surface heating of a cold $1.0\,M_\odot$, $3000\,\text{K}$ WD is only $L_{\rm heat} = 1.32\times 10^{25}\,\text{erg s}^{-1} = 3.44\times 10^{-9}\,L_\odot$ ($7.95\times 10^{-4}$ of $L_{3000\rm K}$).
2. **Super-Heavy Annihilating Anti-AQNs vs Elastic Nuclear-Density Macros ($\rho_{\rm nuc} = 3.5\times 10^{14}\,\text{g cm}^{-3}$):**
   - Annihilating anti-AQNs ($f_{\rm ann}=1.0$): Excluded at $\ge 95\%$ CL across **$M_{\rm AQN}\in[10^{11}, 10^{23}]\,\text{g}$** (for $f_{\rm ann}=0.1$: **$[10^{10}, 10^{23}]\,\text{g}$**).
   - Elastic nuclear-density Macros: Excluded at $\ge 95\%$ CL across **$M_X\in[10^{14}, 10^{23}]\,\text{g}$** ($3\text{–}4$ decades narrower at the low-mass edge).
3. **General Composite Elastic Macros $(M_X, \sigma_X)$:** Excluded at $\ge 95\%$ CL across **$M_X \in [10^8, 10^{23}]\,\text{g}$** and **$\sigma_X \in [10^{-10}, 10^2]\,\text{cm}^2$** (e.g., at $M_X = 10^{10}\,\text{g}$, $\sigma_X \in [10^{-10}, 10^{-5}]\,\text{cm}^2$; at $M_X = 10^{16}\,\text{g}$, $\sigma_X \in [10^{-10}, 10^1]\,\text{cm}^2$; at $M_X = 10^{22}\,\text{g}$, $\sigma_X \in [10^{-5}, 10^2]\,\text{cm}^2$).

---

## Pre-Audit Verification Summary (`wave1_aqn_engine.py`)

| Pre-Audit Gate | Verified Quantitative Metrics | Requirement | Verdict |
| :--- | :--- | :---: | :---: |
| **(a) Leading Terms, Boundaries & Smooth Weights** | $\sigma_{\rm SB}$ CGS rel. err $= 7.11\times 10^{-10}$; $S_{\rm pl}(r)$ $C^1$ left/right err $= 8.93\times 10^{-9} / 8.17\times 10^{-7}$; shifted-Maxwell $\langle v\rangle,\langle 1/v\rangle$ err $= 0 / 3.16\times 10^{-16}$; TOV max HSE residual $= 2.26\times 10^{-7}$ | All $< 10^{-4}$ | **PASS** |
| **(b) Normalization Consistency & Common-Sample Validity** | Gould-Svensson $e^+e^+$ norm err $= 6.10\times 10^{-15}$; spectral energy conservation $\max|\frac{1}{F_{\rm tot}}\int \frac{dF}{d\omega}d\omega - 1| = 3.12\times 10^{-9}$ across $T\in[0.1,1000]\,\text{eV}$; quad vs 4000-pt bandpass err $= 5.13\times 10^{-5}$; FZ08 $+3.61\%$ excess & Wien overestimate explicitly quantified | Energy cons. $< 10^{-6}$ | **PASS** |
| **(c) Convergence, Conservation & Literature Validation** | TOV mass step convergence ($10^7\to 2\times 10^6\,\text{cm}$) $= 1.76\times 10^{-8}$; PDE pure-diffusion energy conservation $= 7.68\times 10^{-16}$ (3D) / $4.92\times 10^{-16}$ (2D); PDE grid convergence ($N=48\to 64$) $= 0.056\%$; AQN mass-ablation ana vs num $= 4.04\times 10^{-16}$; TW92 Table 6 ratios $= 2.25, 0.57, 1.14, 1.07$ | All converged & conserved | **PASS** |

---

## Prediction $\to$ Evidence $\to$ Judgment Update $\to$ Next Action

- **Prediction (Charter Hypothesis):** Anti-AQNs in dwarf galaxies and Fornax/Virgo cluster outskirts emit broadband thermal FUV/NUV/EUV and eROSITA soft X-rays ($T_{\rm AQN} \sim 1\text{–}100\,\text{eV}$), and anti-AQNs traversing C/O white dwarfs ignite thermonuclear supernovae with $(c/v_{\rm esc})^2 \sim 2{,}500\times$ boost over elastic Macros.
- **Evidence (Wave-1 First-Principles Computation):**
  1. In hot cluster ICM (Fornax/Virgo, $T_{\rm ICM} = 1\text{–}2\,\text{keV}$), thermal ion speeds shut off $R_{\rm eff}$ enhancement, giving $T_{\rm AQN} = 0.04\text{–}0.29\,\text{eV}$ and **zero thermal eROSITA (`0.2–2.3 keV`) X-rays** across all three charging closures and all $M_{\rm AQN}\in[10^{-3}, 10^4]\,\text{g}$.
  2. In purely neutral HI dwarfs ($f_{\rm ion}=0$), $T_{\rm AQN} = 0.10\text{–}0.36\,\text{eV}$ peaks in Optical/NIR, not GALEX FUV. **Only warm ionized gas ($f_{\rm ion} > 0$, low $v$)** reaches GALEX FUV/NUV + EUV ($T = 4.4\text{–}21.6\,\text{eV}$ under Closure I; $0.23\text{–}0.50\,\text{eV}$ under Closure II).
  3. Inside WDs, canonical anti-AQNs ($M_{\rm AQN} \le 10^4\,\text{g}$) completely annihilate in the outer crust ($\Sigma_{\rm destroy} \le 2.7\times 10^{11}\,\text{g cm}^{-2} \ll 10^{14}\,\text{g cm}^{-2}$) and **never reach the C/O core**; WD ignition constrains **general elastic Macros** ($M_X \in [10^8, 10^{23}]\,\text{g}$, $\sigma_X \in [10^{-10}, 10^2]\,\text{cm}^2$) and **super-heavy annihilating nuggets** ($M_{\rm AQN} \in [10^{10}, 10^{23}]\,\text{g}$).
- **Judgment Update:** Pivot Wave-2 multi-wavelength strategy away from naive eROSITA thermal cluster-outskirt X-rays (which are Wien-dead) toward: **(i) GALEX FUV/NUV + ionized-gas H$\alpha$/WIM fraction + HI heating bounds in SPARC/LITTLE THINGS gas-rich dwarfs** (directly testing Zhitnitsky's Closure I vs Closure II/III), **(ii) Optical/NIR diffuse bounds in neutral HI dwarfs**, and **(iii) real Gaia DR3 massive-WD survival bounds on elastic Macros $(M_X, \sigma_X)$ and super-heavy annihilating nuggets ($10^{10}\text{–}10^{23}\,\text{g}$)** with explicit C/O vs O/Ne/Mg composition marginalization!
- **Next Action & Earliest Open Bottleneck:** Freeze the common Wave-2 interface with `N3-5` (Independent Verifier) and confront `N3-1`'s real SPARC/LITTLE THINGS/GALEX and Gaia DR3 massive-WD datasets. **Earliest open bottleneck:** (1) quantifying the actual ionized gas fraction $f_{\rm ion}(r)$ and $T_{\rm gas}(r)$ profiles in real gas-rich dwarfs (which controls Closure I's FUV/EUV amplitude by $>10^8\times$), and (2) modeling the real Gaia DR3 C/O vs O/Ne/Mg composition fraction $f_{\rm CO}(M_{\rm WD})$ and cooling-age uncertainties for $M_{\rm WD} > 1.05\,M_\odot$.
