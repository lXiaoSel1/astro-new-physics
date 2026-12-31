# Round 5 — Track B-Wild Regime & Literature Correction (Counterexample W6 + Kaplan 2010)

- **Seat:** B1 (Tool & Data Hunter) — Track B-Wild
- **Date:** 2026-12-30
- **Companion Script & Data:** `round5_regime_correction.py`, `round5_regime_correction.json` (CPU-only, `OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2`, RAM < 1 GB)
- **Preservation Guarantee:** All Wave 1–4 files (`round4_regime_calc.py`, `round4_regime_results.json`, `round4_plasma_regime_audit.md`, `round4_addendum_calc.py`, `round4_addendum_results.json`, `round4_regime_addendum_bw6.md`, and all Wave 1 files) are completely untouched.
- **Reference Audit:** Codex (`gpt-6.3-astra max`) Round 2 (`synthesis/codex_audit_round2_gpt63_astra_max_20261230.md`, lines 1676–1763).

---

## 1. Fix for Codex Counterexample W6 — Factor-of-$2\pi$ Magnetar RICS Timing Error

In `round4_regime_calc.py:186–188`, `N_cycles_RICS` was computed as $\omega_a / \Gamma_{\rm RICS}$ (`omega_a_s_inv / Gamma_RICS_s_inv`), which yields **angular phase in radians** rather than complete oscillation cycles:
$$N_{\rm cyc,RICS} \equiv \frac{\omega_a}{2\pi\,\Gamma_{\rm RICS}} = f_a\,\tau_{\rm RICS}.$$
At $f_a = 604.50\,\text{MHz}$ and $\tau_{\rm RICS} = 2.002\times 10^{-9}\,\text{s}$ (`2a`, `2b`), the true oscillation cycle count is **$N_{\rm cyc,RICS} = 1.210$ cycles** (or $1.209$ at rounded $2.0\times 10^{-9}\,\text{s}$), NOT $7.60$ cycles (which was off by $2\pi$).

**Physical Scoping Caveat:** Correcting `7.60` $\to$ **`1.21` cycles** *strengthens* the warning that plasma response in an active magnetar occurs on ~single-cycle timescales; however, $\tau_{\rm RICS} \equiv \Gamma_{\rm RICS}^{-1}$ is strictly a **single-scattering mean-free-time estimate** for an electron near $\gamma_{\rm RICS}$ off surface thermal X-rays, **not** a full self-consistent QED-PIC pair-avalanche cascade duration (which depends on secondary photon $\gamma + B \to e^+e^-$ mean free path, multiplicity buildup, and spatial field screening).

### Corrected Table 2A (All 9 Astrophysical Regimes, `round5_regime_correction.py`)

| Regime | $f_a$ [MHz] | $\mathcal{D}/\alpha_{\rm tw}$ | $\tilde{E}_{\rm RSIT}$ vs $\tilde{E}_{\rm RICS}$ | $\tau_{\rm RICS}$ [s] | Old Round 4 (rad) | **Corrected $N_{\rm cyc,RICS} = f_a\tau_{\rm RICS}$** |
|---|---:|---:|---|---:|---:|---:|
| **1a0.** Untwisted Old High-$B$ Pulsar + Caputo Eq.(S16) QCD Cloud | $604.50$ | $2.23\times 10^{-3}$ | $10.2 < 2.43\times 10^3$ | $2.002\times 10^{-7}$ | $760.4$ | **$121.02$** |
| **1a.** Untwisted Old Pulsar + Noordhuis QCD Cloud ($10^{22}$) | $604.50$ | $4.62\times 10^{-4}$ | $0.21 < 40.5$ | $9.269\times 10^{-9}$ | $35.20$ | **$5.603$** |
| **1a-relic.** Dead Untwisted Magnetar + Relic QCD Cloud ($10^{22}$) | $604.50$ | $0.408$ | $62.9 < 1.22\times 10^4$ | $2.781\times 10^{-6}$ | $1.056\times 10^4$ | **$1680.9$** |
| **1b.** Dead Untwisted Magnetar + Bound ALP Cloud ($g=10^{-11}$) | $604.50$ | $4.19\times 10^3$ | $2.15\times 10^5 \gg 2.43\times 10^3$ | $2.002\times 10^{-7}$ | $760.4$ | **$121.02$** |
| **1c.** Dead Untwisted Magnetar + Low-Mass Cloud ($50\,\text{neV}$) | $12.09$ | $41.9$ | $5.38\times 10^6 \gg 2.43\times 10^3$ | $2.002\times 10^{-7}$ | $15.21$ | **$2.420$** |
| **1d.** Dead Untwisted Magnetar + Near-Crit KSVZ Star ($\xi=0.5$) | $604.50$ | $2.08$ | $321 < 1.22\times 10^4$ | $2.781\times 10^{-6}$ | $1.056\times 10^4$ | **$1680.9$** |
| **1e.** Dead Untwisted Magnetar + B3 String-ALP Star | $604.50$ | $10.6$ | $5.43\times 10^3 < 2.43\times 10^4$ | $2.002\times 10^{-6}$ | $7.604\times 10^3$ | **$1210.2$** |
| **2a.** Active Twisted Magnetar $j$-bundle ($\Delta\phi_{\rm tw}=0.3$) + B3 ALP Star | $604.50$ | $2.93\times 10^{-3}$ | $5.43\times 10^3 > 2.43\times 10^3$ | $2.002\times 10^{-9}$ | $7.604$ | **$1.210$** |
| **2b.** Active Twisted Magnetar $j$-bundle ($\Delta\phi_{\rm tw}=0.3$) + Bound QCD Cloud | $604.50$ | $1.13\times 10^{-4}$ | $210 < 2.43\times 10^3$ | $2.002\times 10^{-9}$ | $7.604$ | **$1.210$** |

---

## 2. Additive Literature Boundary Row: A. E. Kaplan (2010), `arXiv:1003.2837`

Add the following **statement-level comparison row** to the Literature Boundary Table (`round4_plasma_regime_audit.md` §3):

| Paper (arXiv / Date / Pub) | Exact Governing Equations & Physics | Core Assumptions | Overlap with B3 (`round4_selfconsistent_fdtd.py` & `BW-G6`) | Exact Boundary / Distinct Contribution |
|---|---|---|---|---|
| **A. E. Kaplan (2010)** [`arXiv:1003.2837`](https://arxiv.org/abs/1003.2837) (posted 2010-03-15; related *Opt. Express* **21**, 13134–13144, 2013) | 1D steady-state nonlinear Helmholtz equation for complex amplitude $E = u(\zeta)e^{i\varphi(\zeta)}$ with relativistic cold-electron permittivity $\varepsilon(u^2) = 1 - \frac{\omega_{p0}^2}{\omega^2\sqrt{1+u^2}}$; integrable in quadratures via third-order autonomous ODE for $u(\zeta)$. | **External CW / long-pulse circularly polarized** wave $\mathbf{E}(\zeta)(\hat{e}_x+i\hat{e}_y)e^{-i\omega t/2}+\text{c.c.}$ incident on a finite cold overdense slab; fixed ions, negligible longitudinal density bunching and harmonics due to CP + CW steady state; no $\mathbf{B}_0$, no axion. | **Prior art for generic relativistic plasma multihysteresis & self-trapped "rogue wave" transmission spikes** through classically overdense ($\omega_{p0}>\omega$) slabs. Establishes that bistable/multi-branch relativistic transmission hysteresis is known classical laser-plasma physics. | **B3's defensible distinct contribution** is NOT generic relativistic hysteresis, but the combination of: (1) **internal compact-support volumetric axion source** $-\kappa(\xi)\tilde{\pi}$ (zero external EM illumination); (2) **linearly polarized O-mode** in $\mathbf{B}_0$ (time-oscillating $\gamma(\tau)$ driving odd harmonics and broadband sub-cutoff turbulence, absent in CP CW); (3) **finite-energy Klein–Gordon pump depletion** ($+\kappa(\xi)\tilde{E}$ backreaction); and (4) **1D-3V magnetized mobile-density unblocking** (`BW-G6`: demonstrating that unmagnetized linear-O-mode pile-up kills RSIT, whereas $\tilde{\omega}_c \gtrsim 10\gamma_{\rm bar}$ restores hysteresis and tunneling). |

---

## 3. Conditional Scoping of Laboratory & Oblique-Angle Estimates

Following Codex Round 2 (§W.7), the laboratory microwave and oblique-angle entries in `round4_regime_addendum_bw6.md` are explicitly scoped as follows:

1. **Laboratory Microwave Regimes (`10 GHz / 20 T` and `30 GHz / 45 T`) — Conditional Order-of-Magnitude Feasibility Estimates Only:**
   - The `10 GHz / 20 T` ($I \approx 9.5\times 10^9\,\text{W/cm}^2$, $N_F = 14.83$, $\tilde{\omega}_c/\gamma_{\rm bar} = 11.20$) and `30 GHz / 45 T` ($I \approx 4.4\times 10^{10}\,\text{W/cm}^2$, $N_F = 5.12$, $\tilde{\omega}_c/\gamma_{\rm bar} = 12.00$) numbers are **conditional order-of-magnitude feasibility estimates** evaluated at modest overdensity ($\alpha = 1.5\text{–}2.0$, assumed $\gamma_{\rm bar} \approx 3.5\text{–}5.0$).
   - They **do not** reproduce B3's strongly overdense numerical benchmark ($\alpha_{\rm bar} = 16$, $\gamma_{\rm bar} \sim 120$), where even 10 GHz in a 45-T magnet gives $\tilde{\omega}_c/\gamma_{\rm bar} = 1.05$ (intermediate O-to-X conversion, not frozen-$n_e$ unblocking).
   - Setting the illuminated beam width $W_\perp$ equal to the full magnet bore ($20\,\text{cm}$ or $3.2\,\text{cm}$) is an **optimistic geometric upper bound**; any physical realization requires detailed transverse aperture, field-uniformity, plasma-preparation, and waveguide-window coupling engineering.
2. **Oblique-Angle Bound ($|\cos\theta| \lesssim 0.08\text{–}0.10$) — Heuristic Analytical Scaling Estimate Only:**
   - The bound $|\cos\theta| = |\hat{k}\cdot\hat{B}_0| \lesssim \min(0.1,\,\alpha^{-1/2})$ from continuity/snowplow scaling is strictly a **heuristic analytical scaling estimate** highlighting the qualitative breakdown of frozen-$n_e$ O-mode RSIT away from $\mathbf{k}\perp\mathbf{B}_0$. Exact angular thresholds require direct oblique 1D-3V / 2D magnetized plasma simulations, which have not yet been performed.
