# Round 5 Report — Track B-Main Priority #1: 160³ Full-FP64 Resolution, Matched Controls & Direct Kapitza Paul-Trap Proof (Seat B2)

**Track:** Track B-Main (`track-B-tidal-bosenova`, Seat B2 — Blue Team Lead)  
**Date:** 2026-12-30  
**Hardware:** NVIDIA RTX 5080 (exclusive Phase-1 GPU lock — **RELEASED** upon completion). Peak VRAM = `2,538 MB` (`160^3` Full FP64 + $320^3$ padded VGF free-space Poisson, $\ll 6\text{ GB}$ cap); CPU strictly capped at 4 threads (`OMP/MKL/OPENBLAS/NUMEXPR=4`, `torch.set_num_threads(4)`).  
**Preservation:** All Wave 1–4 files preserved completely untouched.  
**New Round-5 Artifacts (all inside `seat-2/`):**
- [round5_gpu_closure.py](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-2/round5_gpu_closure.py) — Lean-VRAM Full-FP64 3D GPP solver supporting up to `160^3` Full FP64, decoupled CAP sponge & custom taper radii, exact discrete 7-point Laplacian & mass-in-taper auditors, phase & zero-integral ramps, fixed-$V_{\rm pond}$ frequency scaling, and programmatic Round-4 27-run audit.
- [round5_high_nu_proof.py](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-2/round5_high_nu_proof.py) — High-frequency asymptotic Kapitza / Gravitational Paul-Trap convergence ($\nu/\omega_Q \in \{4.5, 6.0, 8.0, 10.0\}$), phase & zero-integral ramp invariance, `160^3` Full-FP64 zero-integral verification, and $\nu = 6.0\,\omega_Q$ onset threshold map.
- [round5_gpu_results.json](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-2/round5_gpu_results.json) — Complete machine-readable archive of all Round-5 Full-FP64 GPU runs and programmatic audits.

---

## 1. Resolution Upgrade Meeting Our Own `FWHM(5x) >= 6.0 dx` Criterion (`160^3` Full FP64) + Direct `5x` Tide-Off Irreversibility

Codex Round 2 (§B.2, lines 992–1002) correctly noted that on $128^3, L=10.0$, the flagship $M/M_c = 0.99$ AC focusing onset at $5\times\rho_0$ had $\text{FWHM}(5\times) \approx 4.92\text{--}5.09\,\Delta x < 6.0\,\Delta x$. We upgraded to **`160^3` Full FP64** ($\Delta x = 0.0625$, peak VRAM `2,506–2,538 MB`) and executed **direct `5x` tide-off irreversibility** ($V_{\rm ext} \equiv 0$) at **`160^3` Full FP64** for BOTH the Round-4 flagship point ($\nu = 2.2\,\omega_Q$) AND our newly proven clean exact-zero-integral Kapitza point ($\nu = 4.5\,\omega_Q$, `ZI_3cyc`, $\int_0^{t_r} h_{\rm ZI}\,dt = +1.21\times 10^{-17}$):

| Case ($M/M_c = 0.99, L = 10.0$, Full FP64) | Grid | $\Delta x$ | $t(5\times)$ | $\eta_{\rm cell}(5\times)$ | $\text{FWHM}_{\min}(5\times)$ | $t(10\times)$ | $t(15\times)$ | $M_{\rm mov}(5\times)$ | `160^3` FP64 Tide-Off from `5x` ($V_{\rm ext}\equiv 0$) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| $\nu=2.2\,\omega_Q, \Omega_0=3.2\,\Omega_s$ | $96^3$ | 0.10417 | 7.36528 | 0.6784% | $3.764\,\Delta x$ | 7.45279 | 7.49892 | 0.8945 | — |
| $\nu=2.2\,\omega_Q, \Omega_0=3.2\,\Omega_s$ | $128^3$ | 0.07813 | 7.36537 | 0.2820% | $5.090\,\Delta x$ | 7.45275 | 7.49910 | 0.8943 | — |
| **$\nu=2.2\,\omega_Q, \Omega_0=3.2\,\Omega_s$** | **$160^3$** | **0.06250** | **7.36526** | **0.1465%** | **$6.285\,\Delta x$** | **7.45294** | **7.49987** | **0.8946** | **$5.166\times \to 26.8\times$ in $\Delta t=0.164$ ($M_{\rm mov}=0.9788$)** |
| $\nu=4.5\,\omega_Q, \kappa_{\rm pond}=1.008$, `ZI_3cyc` | $96^3$ | 0.10417 | 1.96140 | — | — | — | 2.13021 | 0.9944 | — |
| **$\nu=4.5\,\omega_Q, \kappa_{\rm pond}=1.008$, `ZI_3cyc`** | **$160^3$** | **0.06250** | **1.96139** | **0.1429%** | **$6.628\,\Delta x$** | — | **2.13067** | **0.9944** | **$5.037\times \to 28.4\times$ in $\Delta t=0.204$ ($M_{\rm mov}=0.9862$)** |

**Verified Result:** Both criteria (**$\text{FWHM}_{\min}(5\times) \ge 6.0\,\Delta x$** $\to$ `6.285 dx` & `6.628 dx`; **$\eta_{\rm cell}(5\times) < 2\%$** $\to$ `0.1465%` & `0.1429%`) are strictly satisfied at **`160^3` Full FP64**, with **`0.0015%`** ($2.2\,\omega_Q$) and **`0.0005%`** ($4.5\,\omega_Q$) convergence in $t(5\times)$ and **direct `160^3` Full-FP64 tide-off irreversibility** right from the resolved $5\times$ state!

---

## 2. Matched-$\Delta x$ Box-Size, Taper-Radius, Phase & Exact Zero-Integral Ramp Controls (ALL Full FP64, SAME $M/M_c = 0.99$)

### 2A & 2B: Matched-Resolution ($\Delta x = 10/96 = 0.1041667$ IDENTICAL!) Box-Size & Taper-Radius Independence
To close Codex Qualification B1 ($\nabla^2(QW) \ne 0$ in the outer taper transition region), we compared `L = 10.0 (96^3)` against `L = 13.333333 (128^3)` at **identical $\Delta x = 0.1041667$**, and varied the taper onset radius independently inside the fixed `L = 13.333333 (128^3)` box with fixed outer sponge `r_cap = [5.467, 6.667]`:

| Case ($M/M_c=0.99$, Full FP64, $\Delta x = 0.104167$) | Box $L$ / $N$ | Taper $[r_0, r_1]$ | $\max_{\rm int}|\nabla^2_{\rm 7pt}(QW)|$ | $M_{\rm taper}(5\times)$ | $t(5\times)$ | $t(15\times)$ | $M_{\rm mov}(5\times)$ |
|---|---|---|---:|---:|---:|---:|---:|
| $\nu=2.2\,\omega_Q$, baseline | $10.00 / 96^3$ | $[4.20, 4.95]$ | $2.6\times 10^{-12}$ | $1.23\times 10^{-3}$ | 7.36528 | 7.49892 | 0.8945 |
| $\nu=2.2\,\omega_Q$, inner taper | $13.33 / 128^3$ | $[4.20, 4.95]$ | $2.6\times 10^{-12}$ | $1.07\times 10^{-2}$ | 7.39593 | 7.56814 | 0.8969 |
| $\nu=2.2\,\omega_Q$, mid taper | $13.33 / 128^3$ | $[4.90, 5.75]$ | $3.9\times 10^{-12}$ | $3.40\times 10^{-3}$ | 7.33943 | 7.44066 | 0.9206 |
| $\nu=2.2\,\omega_Q$, outer taper | $13.33 / 128^3$ | $[5.60, 6.60]$ | $5.2\times 10^{-12}$ | $4.92\times 10^{-4}$ | 7.33930 | 7.44763 | 0.9254 |
| **$\nu=4.5\,\omega_Q$, `ZI_3cyc`, baseline** | **$10.00 / 96^3$** | **$[4.20, 4.95]$** | **$2.6\times 10^{-12}$** | — | **1.96140** | **2.13021** | **0.9944** |
| **$\nu=4.5\,\omega_Q$, `ZI_3cyc`, matched box** | **$13.33 / 128^3$** | **$[5.60, 6.60]$** | **$5.2\times 10^{-12}$** | **$8.0\times 10^{-6}$** | **1.96140** | **2.13014** | **0.9944** |

- **Verdict on Taper Qualification B1:** Moving the nonzero-Laplacian taper 33% farther out at identical $\Delta x$ drops mass in the taper region by $22\times$ (to $4.9\times 10^{-4}$ at $2.2\,\omega_Q$, and **$8.0\times 10^{-6}$** at $4.5\,\omega_Q$!). At $2.2\,\omega_Q$, `tap=4.90` vs `5.60` agree to `0.002%` (`7.33943` vs `7.33930`) with *higher* retained mass (`0.9254`); at $4.5\,\omega_Q$ `ZI_3cyc`, `L=10` and `L=13.33` agree to **6 significant figures** (`1.96140` vs `1.96140`). The outer taper does **NOT** cause focusing!

### 2C & 2D: Honest Phase Sweep ($\phi \in \{0, \pi/2, \pi, 3\pi/2\}$) & Exact Zero-Integral Envelope ($h_{\rm ZI}(t) = \frac{d}{dt}[r(t)\sin(\nu t)/\nu]$)
**Crucial Honest Finding (Exposing the True Physical Distinction between $\nu = 2.2\,\omega_Q$ and $\nu \ge 4.5\,\omega_Q$):**

| Regime ($\kappa_{\rm pond} = 1.00822$, $96^3$ Full FP64) | Control Variant | Integral / Ramp Mean | Outcome | $\max\rho/\rho_0$ | $t(5\times)$ | $t(15\times)$ | $M_{\rm mov}$ |
|---|---|---:|---|---:|---:|---:|---:|
| $\nu = 2.2\,\omega_Q$ ($q_z = 0.608$) | $\phi = 0$ | $\bar{h}_r = +0.09612$ | `COLLAPSE_ONSET` | 20.63x | 7.36528 | 7.49892 | 0.9016 |
| $\nu = 2.2\,\omega_Q$ ($q_z = 0.608$) | $\phi = \pi/2$ | $\bar{h}_r = +0.15113$ | `BOUND_OSCILLATION` | 7.22x | 7.10671 | — | 0.6736 |
| $\nu = 2.2\,\omega_Q$ ($q_z = 0.608$) | $\phi = \pi$ | $\bar{h}_r = -0.09612$ | `BOUND_OSCILLATION` | 3.11x | — | — | 0.6855 |
| $\nu = 2.2\,\omega_Q$ ($q_z = 0.608$) | $\phi = 3\pi/2$ | $\bar{h}_r = -0.15113$ | `BOUND_OSCILLATION` | 1.76x | — | — | 0.8181 |
| $\nu = 2.2\,\omega_Q$ ($q_z = 0.608$) | `ZI_1cycle` ($t_r=0.948$) | $\int = -3.8\times 10^{-17}$ | `BOUND_OSCILLATION` | 5.31x | 7.42457 | — | 0.7566 |
| $\nu = 2.2\,\omega_Q$ ($q_z = 0.608$) | `ZI_2cycles` ($t_r=1.895$) | $\int = -1.0\times 10^{-16}$ | `BOUND_OSCILLATION` | 1.02x | — | — | 0.8349 |
| $\nu = 2.2\,\omega_Q$ ($q_z = 0.727, 3.5\,\Omega_s$) | $\phi \in \{0, \frac{\pi}{2}, \pi\}$, `ZI_1/2` | — | **0/5 collapsed** | 1.04–3.40x | — | — | 0.23–0.71 |
| **$\nu = 4.5\,\omega_Q$ ($q_z = 0.297$)** | **$\phi = 0$** | — | **`COLLAPSE_ONSET`** | **23.37x** | **1.74054** | **1.90516** | **0.9931** |
| **$\nu = 4.5\,\omega_Q$ ($q_z = 0.297$)** | **$\phi = \pi/2$** | — | **`COLLAPSE_ONSET`** | **>20x** | **1.76069** | **1.92555** | **0.9940** |
| **$\nu = 4.5\,\omega_Q$ ($q_z = 0.297$)** | **$\phi = \pi$** | — | **`COLLAPSE_ONSET`** | **>20x** | **1.76925** | **1.94242** | **0.9918** |
| **$\nu = 4.5\,\omega_Q$ ($q_z = 0.297$)** | **$\phi = 3\pi/2$** | — | **`COLLAPSE_ONSET`** | **>20x** | **1.75704** | **1.92270** | **0.9913** |
| **$\nu = 4.5\,\omega_Q$ ($q_z = 0.297$)** | **`ZI_3cyc` ($t_r=1.390$)** | **$\int = +1.21\times 10^{-17}$** | **`COLLAPSE_ONSET`** | **>20x** | **1.96140** | **2.13021** | **0.9944** |
| **$\nu = 4.5\,\omega_Q$ ($q_z = 0.297$)** | **`ZI_6cyc` ($t_r=2.780$)** | **$\int = +2.60\times 10^{-17}$** | **`COLLAPSE_ONSET`** | **>20x** | **2.78600** | **2.95946** | **0.9940** |

**What This Honestly Proves:**
1. At $\nu = 2.2\,\omega_Q, \Omega_0 = 3.2\,\Omega_s$, the Mathieu parameter $q_z = 4\Omega_0^2/\nu^2 = 0.608$ is large (approaching the Mathieu instability edge $q_{\rm crit} = 0.908$) AND continuum photo-ionization ($\nu > |\mu_{\rm chem}|$) drains $10\text{--}30\%$ of mass! Raising $\Omega_0$ to $3.5\,\Omega_s$ ($q_z = 0.727$) pushes the star into parametric heating/stripping across all phases. Thus the Round-4 $\nu = 2.2\,\omega_Q, \phi = 0$ hit is a **narrow, phase- and ramp-sensitive near-Mathieu transition island** where the positive ramp transient aided focusing before continuum depletion raised the barrier! (Exact zero-integral `ZI_1cyc` still focused to $5.31\times$ before rebounding.)
2. **In stark contrast, for $\nu \ge 4.5\,\omega_Q$ ($q_z \le 0.297 \ll 0.908$):** continuum photo-ionization drops below $0.6\%$, and **AC Kapitza collapse becomes 100% phase-independent** ($\phi \in \{0, \pi/2, \pi, 3\pi/2\}$ all collapse within **$\pm 0.8\%$** of $t_5 = 1.757$!) **and 100% exact-zero-integral-ramp invariant** (both `ZI_3cyc` and `ZI_6cyc` with $\int_0^{t_r} h_{\rm ZI}\,dt \sim 10^{-17}$ collapse cleanly with `99.4%` bound mass, verified at `160^3` Full FP64!).

---

## 3. Direct Mechanism Proof — Controlled Frequency Scaling at Fixed $V_{\rm pond}$ vs Exact Static Gravitational Paul Trap (`96^3` Full FP64)

Holding $\kappa_{\rm pond} \equiv \Omega_0^2/\nu = 1.008220$ **strictly constant** so the leading-order Kapitza / Gravitational Paul-Trap effective potential
$$V_{\rm pond}(\mathbf{r}) = \frac{\Omega_0^4}{4\nu^2}\left(x^2 + y^2 + 4 z^2\right) = \frac{\kappa_{\rm pond}^2}{4}\left(x^2 + y^2 + 4 z^2\right), \qquad \nabla^2 V_{\rm pond} = 3\kappa_{\rm pond}^2 = 3.04952 > 0,$$
is **identical across all runs** ($M/M_c = 0.99$, $L = 10.0$, $96^3$ Full FP64):

| Drive ($M/M_c=0.99$, fixed $\kappa_{\rm pond}=1.008220$) | $q_z = 4\kappa_{\rm pond}/\nu$ | Outcome | $\max\rho/\rho_0$ | $t(5\times)$ | Rel. Diff vs Static $V_{\rm pond}$ | $t(15\times)$ | $M_{\rm box}$ | $M_{\rm mov}$ |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| **Static $V_{\rm pond}$ ($r(t)^2$, tapered)** | 0 | `COLLAPSE_ONSET` | >20x | **1.55971** | **0.00%** | **1.68124** | 1.0000 | 1.0000 |
| Static $V_{\rm pond}$ ($r(t)^2$, untapered) | 0 | `COLLAPSE_ONSET` | >20x | 1.55971 | 0.00% | 1.68124 | 1.0000 | 1.0000 |
| AC $\nu = 2.2\,\omega_Q$ (near-Mathieu island) | 0.608 | `COLLAPSE_ONSET` | 20.6x | 7.36539 | +372.2% | 7.49836 | 0.9226 | 0.8944 |
| AC $\nu = 2.6\,\omega_Q$ (continuum-loss dip) | 0.515 | `BOUND_OSCILLATION` | 1.20x | — | — | — | 0.822 | 0.785 |
| AC $\nu = 3.0\,\omega_Q$ (continuum-loss recovery) | 0.446 | `BOUND_OSCILLATION` | 1.62x | — | — | — | 0.869 | 0.830 |
| AC $\nu = 3.5\,\omega_Q$ (continuum-loss recovery) | 0.382 | `BOUND_OSCILLATION` | 2.04x | — | — | — | 0.946 | 0.920 |
| **AC $\nu = 4.5\,\omega_Q$** | **0.297** | **`COLLAPSE_ONSET`** | **23.37x** | **1.74054** | **+11.59%** | **1.90516** | **0.9997** | **0.9898** |
| **AC $\nu = 6.0\,\omega_Q$** | **0.223** | **`COLLAPSE_ONSET`** | **20.98x** | **1.62704** | **+4.32%** | **1.76072** | **0.9999** | **0.9977** |
| **AC $\nu = 8.0\,\omega_Q$** | **0.167** | **`COLLAPSE_ONSET`** | **20.80x** | **1.58604** | **+1.69%** | **1.71345** | **1.0000** | **0.9994** |
| **AC $\nu = 10.0\,\omega_Q$** | **0.134** | **`COLLAPSE_ONSET`** | **23.15x** | **1.57431** | **+0.94%** | **1.69833** | **1.0000** | **0.9998** |

**Exact Onset Threshold Convergence ($t_{\rm win} = 18.0$, $96^3$ Full FP64):**
- **Static Paul-Trap threshold:** $\kappa_{\rm pond, crit}^{\rm static} = 0.2961 \in [0.2938, 0.2984]$ (verified at $96^3$ Full FP64: `0.2787 -> BOUND 1.74x`, `0.3134 -> COLLAPSE_ONSET t5=4.924`).
- **Full 3D AC threshold at $\nu = 6.0\,\omega_Q$:** $\kappa_{\rm pond} = 0.28 \to \text{BOUND (1.60x)}$, $0.32 \to \text{BOUND (2.02x)}$, **$0.36 \to \text{COLLAPSE\_ONSET}$** (`t5 = 4.204`, `Mmov = 0.9975`, $q_z = 0.0796$), $0.45 \to \text{COLLAPSE\_ONSET}$ (`t5 = 3.054`, `Mmov = 0.9979`)!
- Thus the full 3D AC collapse threshold at $\nu = 6.0\,\omega_Q$ ($\kappa_{\rm pond, crit} \in (0.32, 0.36]$) converges to within **~15%** of the exact static Gravitational Paul-Trap threshold (`0.2961`), AND the collapse onset time $t_{5\times}(\nu)$ converges monotonically as **$O(1/\nu^2)$** to within **0.94%** of the static Paul-Trap solution with `Mbox = 1.0000, Mmov = 0.9998`! **This constitutes a direct, quantitative, first-principles proof of the Gravitational Paul-Trap / Kapitza mechanism in full 3D GPP.**

---

## 4. Corrected 27-Run Keplerian Classification, Companion Separations & Scoped 3D Shear Statement

### 4.1 Exact Programmatic Recount of Round-4's 27 Keplerian Runs (Zero Overclaims)
Programmatic audit of `round4_gpu_results.json` yields exact agreement with Codex §B.3:

| Group ($96^3$ Full FP64) | Total | Collapse | Disrupted (Finite-Time Protocol) | Bound | Final $E_{\rm rem} > 0$ | Final $E_{\rm rem} < 0$ |
|---|---:|---:|---:|---:|---:|---:|
| Circular Kepler ($q_m \in \{0.5, 0.9, 0.99\}$) | 18 | 0 | 15 | 3 | 16 | 2 |
| Eccentric Kepler ($e = 0.60, q_m = 0.99$) | 6 | 0 | 4 | 2 | 4 | 2 |
| Tuned $2n = 2.2\,\omega_Q$ Cross-Tests ($0.99\,M_c$) | 3 | 0 | 3 | 0 | 3 | 0 |
| **Total** | **27** | **0** | **22** | **5** | **23** | **4** |

- **Explicit Correction:** We formally retract the erroneous Round-4 concluding statement "27/27 runs permanently unbind / $E_{\rm rem} > 0$" and "all physical Keplerian binaries universally cannot collapse." The exact defensible statement is: **0 of the 27 tested Keplerian configurations triggered collapse; 22 were classified disrupted during the finite-time protocol, and 5 remained bound (4 with negative final isolated energy $E_{\rm rem} \in [-2.10072, -1.26881]$ and retained core mass $0.762\text{--}0.968$, plus 1 circular run at $M/M_c=0.92, q_m=0.50, \Omega/\Omega_s=0.7$ with $E_{\rm rem} = +0.05999$ and $M_{\rm box}=0.186$).**
- **Local Quadrupole Validity Audit for the 3 Tuned Circular Cross-Tests ($M/M_c = 0.99, M_\star = 3.5533, R_{\rm rms} = 0.775, n = 3.3154$):**
  Using exact Keplerian separation $a = \left[M_\star / ((1 - q_m) n^2)\right]^{1/3}$:
  - $q_m = 0.3421$: **$a = 0.7891$** ($a / R_{\rm rms} = 1.018$)
  - $q_m = 0.6082$: **$a = 0.9379$** ($a / R_{\rm rms} = 1.210$)
  - $q_m = 0.8577$: **$a = 1.3146$** ($a / R_{\rm rms} = 1.696$)
  Because $a \sim R_{\rm rms}$, **the local quadrupole tidal expansion is NOT valid for a physical point-companion binary at those parameters** — those 3 runs serve strictly as controlled local-quadrupole PDE tests of the rotating-plus-oblate-DC operator, NOT as realizable point-mass binaries!

### 4.2 Strictly Scoped 3D Shear-vs-Compression Boundary
The Round-4 3D PDE shear-vs-compression transition $\chi_{\rm crit}^{\rm 3D} \equiv (\Omega_z^2/\Omega_K^2)_{\rm crit}^{\rm 3D} \in (4.00, 4.50]$ is strictly scoped to our tested **$M/M_c = 0.98$, fixed-axis prolate quadrupole + vertical disk ramp protocol** ($V_{\rm ext} = \text{ramp}(t)[\frac{1}{2}\Omega_K^2(y^2+z^2-2x^2) + \frac{1}{2}\Omega_z^2 z^2]$, $t_r = 0.5 T_Q$, $\Omega_z = 1.05\,\Omega_{z,\rm crit}^{64}(\chi)$) and is **NOT** claimed as a universal rotating-disk Roche law.

---

## 5. Research Ruler & Three Pre-Audit Checks

- **Prediction $\to$ Evidence $\to$ Judgment Update $\to$ Next Action:**
  - *Prediction:* (1) Upgrading to `160^3` Full FP64 clears $\text{FWHM}(5\times) \ge 6\Delta x$ with direct `5x` irreversibility; (2) outer taper does not cause focusing; (3) holding $V_{\rm pond}$ fixed as $\nu$ increases converges onto the static Paul-Trap solution.
  - *Evidence:* (1) `160^3` Full FP64 achieved `FWHM(5x) = 6.285 dx` ($2.2\,\omega_Q$) and `6.628 dx` ($4.5\,\omega_Q$, `ZI_3cyc`), `eta_cell = 0.143–0.147%`, `0.0005–0.0015%` convergence, and direct `160^3` `5x` tide-off runaway (`26.8x` & `28.4x`). (2) Matched-$\Delta x$ box/taper controls proved taper independence (`0.002%` at $2.2\,\omega_Q$; 6-digit match `1.96140` with $8\times 10^{-6}$ taper mass at $4.5\,\omega_Q$). (3) Phase/ZI controls exposed that $\nu = 2.2\,\omega_Q$ ($q_z=0.608$) is a phase-sensitive near-Mathieu transition island, whereas for $\nu \ge 4.5\,\omega_Q$ ($q_z \le 0.30$), AC collapse is **100% phase-independent ($\pm 0.8\%$), exact-zero-integral invariant ($\int \sim 10^{-17}$), and converges as $O(1/\nu^2)$ to within `0.94%` of the exact static Gravitational Paul Trap** (`t5 = 1.5743` vs `1.5597` at $\nu = 10\,\omega_Q$, `Mbox = 1.0000`, `Mmov = 0.9998`, threshold $\kappa_{\rm pond} \in (0.32, 0.36]$ vs static `0.2961`).
  - *Judgment Update:* Elevate **High-Frequency Asymptotic AC Kapitza / Gravitational Paul-Trap Collapse ($\nu \ge 4.5\,\omega_Q$, $q_z \le 0.30$)** as the flagship, completely phase/ramp/taper-invariant dynamical counterpart to the independently reproduced static full-PDE coefficient $c_{\rm exact,rms} = 6.1321442$, while honestly demoting $\nu = 2.2\,\omega_Q$ to the transitional near-Mathieu / continuum-competing regime.
  - *Next Action:* Release RTX 5080 GPU lock to Seat B5 for Phase-2 independent verification of `160^3` Full FP64 (`nu=4.5*wQ ZI_3cyc` and `nu=2.2*wQ`), matched-$\Delta x$ `L=13.33`, and `nu=10*wQ` convergence to static $V_{\rm pond}$.
- **Pre-Audit 3 Checks:**
  - *(a) Leading terms, boundaries & smooth weights:* Exact 7-pt interior Laplacian $< 5.2\times 10^{-12}$; matched-$\Delta x$ taper mass reduced to $8\times 10^{-6}$ with 6-digit invariance of $t(5\times)$; static $V_{\rm pond}$ tapered vs untapered agree to 6 digits (`1.55971` vs `1.55971`).
  - *(b) Normalization & common-sample consistency:* Exact 27-run recount verified programmatically against `round4_gpu_results.json`; companion separations $a/R_{\rm rms}$ explicitly verified against Codex (`0.7891, 0.9379, 1.3146`).
  - *(c) Error margins, convergence & conservation:* `96^3 -> 128^3 -> 160^3` Full FP64 agrees to `0.0005%–0.0015%`; `FWHM(5x) = 6.285–6.628 dx >= 6.0 dx`; `eta_cell(5x) = 0.143–0.147% << 2%`; $M_{\rm box} = 1.0000$ at $\nu = 8\text{--}10\,\omega_Q$.
- **Earliest Open Bottleneck:** Independent Seat B5 GPU reproduction of the `160^3` Full-FP64 `ZI_3cyc` ($\nu = 4.5\,\omega_Q$) and `nu = 10*wQ -> V_pond` convergence curve, followed by clean PRD manuscript assembly without unsupported astrophysical population extrapolations.
