# Round 4 Addendum (`BW-G6` Alignment): Magnetized O-Mode RSIT vs. Diffraction & Oblique Guiding Bounds

- **Seat:** B1 (Tool & Data Hunter) — Track B-Wild
- **Date:** 2026-12-30
- **Companion Scripts/Data:** `round4_addendum_calc.py`, `round4_addendum_results.json` (CPU-only, max 2 threads; all prior Wave 1/Wave 2 and Phase 1 Round 4 files preserved untouched)
- **Alignment Target:** Seat B3 Gate `BW-G6` (`seat-3/round4_gates_bw2_bw6_report.md` §2)

---

## 1. Critical Consistency Fix: Reclassifying the 1-THz 10-T FEL Entry

Seat B3's 1D-3V mobile-density + electrostatic $\tilde{E}_x$ check (`BW-G6`) establishes three distinct regimes for O-mode RSIT with $\mathbf{B}_0 = B_0 \hat{z}$ and $\mathbf{k} \perp \mathbf{B}_0$:
1. **Unmagnetized Tushentsov/Siminos Blockade ($\tilde{\omega}_c \lesssim 20 \ll \gamma_{\rm bar}$):** Cross-field ponderomotive pile-up ($\max|\delta n/n_0| \sim 15\text{–}41$, $|E_x/E_z| \sim 0.4$) suppresses fundamental O-mode RSIT by $>1,200\times$.
2. **Intermediate Cyclotron O-to-X Conversion ($\tilde{\omega}_c \sim \gamma_{\rm bar} \sim 20\text{–}100$):** Hall drift $\mathbf{F}_{\rm pond}\times\mathbf{B}_0$ converts energy into escaping X-mode ($S_X \sim 5\text{–}6\,S_O$).
3. **Magnetized Guiding-Center Unblocking ($\tilde{\omega}_c \gtrsim 10\,\gamma_{\rm bar}$):** Cross-field density compression scales down as $|\delta n/n_0| \sim (\gamma/\tilde{\omega}_c)^2 \ll 1$, restoring frozen-$n_e$ O-mode RSIT.

**Correction to `round4_plasma_regime_audit.md` Table 2B:**
At $f_0 = 1.0\,\text{THz}$ and $B_0 = 10\,\text{T}$ ($f_c = 279.9\,\text{GHz}$),
$$\tilde{\omega}_c \equiv \frac{\omega_c}{\omega_0} = \mathbf{0.280}, \qquad \frac{\tilde{\omega}_c}{\gamma_{\rm bar}} \approx \mathbf{0.056} \ll 10 \quad (\gamma_{\rm bar} \approx 5).$$
Therefore, the **1-THz 10-T FEL plasma sits squarely in the UNMAGNETIZED Tushentsov/Siminos mobile-density blockade regime**, **not** the frozen-$n_e$ magnetized O-mode regime! It is a valid laboratory testbed for the $\tilde{\omega}_c \to 0$ blockade (or circularly polarized laser RSIT), not magnetized unblocking.

---

## 2. Exact Laboratory Trade-Off: The Magnetization–Fresnel Invariant

For any laboratory magnet of bore diameter $W_\perp$, field $B_0$, wavelength $\lambda = c/f_0$, and plasma slab thickness $L_{\rm bar}$, the `BW-G6` guiding-center ratio $\tilde{\omega}_c = f_c/f_0$ and the 3D diffraction Fresnel number $N_F = W_\perp^2/(\lambda L_{\rm bar})$ satisfy an exact geometric constraint:
$$\boxed{\tilde{\omega}_c \sqrt{N_F} = \frac{e B_0 W_\perp}{2\pi m_e c^2}\sqrt{\frac{\lambda}{L_{\rm bar}}} = \mathbf{93.37}\left(\frac{B_0}{10\,\text{T}}\right)\left(\frac{W_\perp}{10\,\text{cm}}\right)\left(\frac{\lambda}{L_{\rm bar}}\right)^{1/2}.}$$

This invariant reveals why **no compact table-top lab magnet can simultaneously reach both strongly overdense $\gamma_{\rm bar} \sim 100$ ($\tilde{\omega}_c \gtrsim 1000$) AND free-space 1D diffraction $N_F \gg 1$**, while cleanly identifying the two realistic experimental regimes:

| Laboratory Regime | $f_0$ ($\lambda$) | $B_0$ ($f_c$) | $\alpha$ / $a_0$ ($\gamma_{\rm bar}$) | $\tilde{\omega}_c$ | $\tilde{\omega}_c / \gamma_{\rm bar}$ | $L_p/\lambda$ | $N_F = \frac{W_\perp^2}{\lambda L_{\rm bar}}$ | $E_{\rm peak}/E_S$ ($I$ [W/cm$^2$]) | Exact `BW-G6` Classification |
|---|---|---|---|---:|---:|---:|---:|---|---|
| **1. 1-THz, 10-T FEL** ($W_\perp=3\,\text{cm}, L_{\rm bar}=1\,\text{cm}$) | $1.0\,\text{THz}$ ($0.03\,\text{cm}$) | $10\,\text{T}$ ($280\,\text{GHz}$) | $2.0$ / $2.5$ ($5$) | **$0.280$** | **$0.056$** | $33.4$ | **$300.2$** | $2.02\times 10^{-8}$ ($9.5\times 10^{13}$) | **UNMAGNETIZED BLOCKADE** (1D free-space; tests Tushentsov/Siminos pile-up) |
| **2a. 1-GHz, 10-T HPM** ($W_\perp=30\,\text{cm}, L_{\rm bar}=30\,\text{cm}$) | $1.0\,\text{GHz}$ ($30.0\,\text{cm}$) | $10\,\text{T}$ ($280\,\text{GHz}$) | $2.0$ / $2.5$ ($5$) | **$279.9$** | **$56.0$** | $1.00$ | **$1.00$** | $2.02\times 10^{-11}$ ($9.5\times 10^7$) | **MAGNETIZED UNBLOCKED**, *strictly waveguide-confined* ($N_F \sim 1$) |
| **2b. 1-GHz, 20-T HPM** ($W_\perp=20\,\text{cm}, L_{\rm bar}=30\,\text{cm}$) | $1.0\,\text{GHz}$ ($30.0\,\text{cm}$) | $20\,\text{T}$ ($560\,\text{GHz}$) | $4.0$ / $5.0$ ($12$) | **$559.8$** | **$46.7$** | $1.00$ | **$0.44$** | $4.05\times 10^{-11}$ ($3.8\times 10^8$) | **MAGNETIZED UNBLOCKED**, *strictly waveguide-mode* ($N_F < 1$) |
| **2c. 3-GHz, 20-T HPM** ($W_\perp=20\,\text{cm}, L_{\rm bar}=20\,\text{cm}$) | $3.0\,\text{GHz}$ ($10.0\,\text{cm}$) | $20\,\text{T}$ ($560\,\text{GHz}$) | $2.0$ / $2.5$ ($5$) | **$186.6$** | **$37.3$** | $2.00$ | **$2.00$** | $6.07\times 10^{-11}$ ($8.6\times 10^8$) | **MAGNETIZED UNBLOCKED**, marginal quasi-1D / few-mode waveguide |
| **2d. 10-GHz, 20-T Large-Bore** ($W_\perp=20\,\text{cm}, L_{\rm bar}=9\,\text{cm}$) | $10.0\,\text{GHz}$ ($3.00\,\text{cm}$) | $20\,\text{T}$ ($560\,\text{GHz}$) | $2.0$ / $2.5$ ($5$) | **$56.0$** | **$11.2$** | $3.00$ | **$14.8$** | $2.02\times 10^{-10}$ ($9.5\times 10^9$) | **SWEET SPOT**: Magnetized unblocked + free-space 1D ($N_F > 10$) for mild $\alpha\sim 2$ |
| **2e. 15-GHz, 45-T NHMFL Hybrid** ($W_\perp=3.2\,\text{cm}, L_{\rm bar}=4\,\text{cm}$) | $15.0\,\text{GHz}$ ($2.00\,\text{cm}$) | $45\,\text{T}$ ($1.26\,\text{THz}$) | $2.0$ / $2.5$ ($5$) | **$84.0$** | **$16.8$** | $2.00$ | **$1.28$** | $3.03\times 10^{-10}$ ($2.1\times 10^{10}$) | **MAGNETIZED UNBLOCKED**, marginal waveguide ($32\,\text{mm}$ NHMFL bore) |
| **2f. 30-GHz, 45-T NHMFL Hybrid** ($W_\perp=3.2\,\text{cm}, L_{\rm bar}=2\,\text{cm}$) | $30.0\,\text{GHz}$ ($1.00\,\text{cm}$) | $45\,\text{T}$ ($1.26\,\text{THz}$) | $1.5$ / $1.8$ ($3.5$) | **$42.0$** | **$12.0$** | $2.00$ | **$5.12$** | $4.37\times 10^{-10}$ ($4.4\times 10^{10}$) | **MAGNETIZED UNBLOCKED** ($N_F > 5$, requires $44\,\text{GW/cm}^2$ at 30 GHz) |
| **2g. 10-GHz, 45-T vs. $\alpha_{\rm bar}=16$** ($W_\perp=3.2\,\text{cm}, L_{\rm bar}=6\,\text{cm}$) | $10.0\,\text{GHz}$ ($3.00\,\text{cm}$) | $45\,\text{T}$ ($1.26\,\text{THz}$) | $16.0$ / $24.0$ ($120$) | **$126.0$** | **$1.05$** | $2.00$ | **$0.57$** | $1.94\times 10^{-9}$ ($8.8\times 10^{11}$) | **INTERMEDIATE O-to-X CONVERSION** ($\tilde{\omega}_c/\gamma_{\rm bar} \sim 1$); *not* frozen-$n_e$ |

**Key Laboratory Takeaway:**
- A **1–3 GHz, 10–20 T HPM experiment** reaches $\tilde{\omega}_c / \gamma_{\rm bar} \approx 37\text{–}56 \ge 10$, but only as a **1D waveguide/cavity-guided system** ($N_F \approx 0.4\text{–}2.0$, relying on conducting walls rather than free-space $N_F \gg 1$ to suppress diffraction).
- Free-space quasi-1D magnetized unblocking ($N_F \approx 5\text{–}15$ *and* $\tilde{\omega}_c/\gamma_{\rm bar} \gtrsim 11$) is achievable at **10 GHz in a 20-T large-bore ($20\,\text{cm}$) magnet** or **30 GHz in the 45-T NHMFL hybrid ($32\,\text{mm}$ bore)**, but only for **moderately overdense plasmas ($\alpha \sim 1.5\text{–}2$, $\gamma_{\rm bar} \lesssim 5$)**; at B3's strongly overdense $\alpha_{\rm bar}=16$ ($\gamma_{\rm bar}\sim 120$), even 45 T at 10 GHz enters the intermediate O-to-X mode-conversion regime ($\tilde{\omega}_c/\gamma_{\rm bar} \approx 1.05$).

---

## 3. Magnetars & Oblique-Angle $\cos\theta = \hat{k}\cdot\hat{B}_0$ Validity Bound

In magnetar environments at $f_0 = 604.5\,\text{MHz}$ ($\lambda_a = 49.6\,\text{cm}$):
- **Inner dead untwisted magnetar** ($r = 1.5\,R_{\rm NS}$, $B_{\rm loc} = 8.9\times 10^{13}\,\text{G}$, $\gamma_{\rm bar} = 321$): $\tilde{\omega}_c = 4.12\times 10^{11}$, $\tilde{\omega}_c/\gamma_{\rm bar} = 1.28\times 10^9 \gg 10$, $N_F = 8.96\times 10^6$.
- **Outer magnetar** ($r = 10\,R_{\rm NS}$, $B_{\rm loc} = 10^{12}\,\text{G}$, $\gamma_{\rm bar} = 120$): $\tilde{\omega}_c = 4.63\times 10^9$, $\tilde{\omega}_c/\gamma_{\rm bar} = 3.86\times 10^7 \gg 10$, $N_F = 7.26\times 10^5$.

**Crucial Oblique-Propagation Caveat ($\mu \equiv \hat{k}\cdot\hat{B}_0 = \cos\theta \neq 0$):**
Even in the $\tilde{\omega}_c \to \infty$ limit, the magnetic field freezes **only perpendicular motion** ($\mathbf{v}_\perp = 0$), leaving parallel motion $v_\parallel$ along $\mathbf{B}_0$ completely uninhibited. Along the 1D wave propagation direction $\hat{k}$, the continuity equation $\partial_\tau N + \partial_\xi(N v_k) = 0$ retains the parallel projection $v_k = v_\parallel \cos\theta$:
1. **Single-cycle relativistic bunching:** With $v_\parallel \sim \pm c$, longitudinal compression produces $|\delta n / n_0|_{\rm 1\,cycle} \sim |\cos\theta|$, requiring $|\cos\theta| \ll 1$ (within $\lesssim 6^\circ$ of perpendicular $\mathbf{k}\perp\mathbf{B}_0$) to keep $|\delta n/n_0| \lesssim 0.1$.
2. **Multi-cycle ponderomotive snowplow along $\mathbf{B}_0$:** The parallel projection of the ponderomotive gradient $F_{\rm pond,\parallel} = -\cos\theta\,\partial_\xi\gamma$ is unopposed by $\mathbf{B}_0$, driving electrostatic plasma pile-up unless $|\cos\theta| \lesssim \min(0.1,\,\alpha^{-1/2})$ (e.g. $|\cos\theta| \lesssim 0.08$ at $\alpha = 154$).

Thus, even at magnetar $\tilde{\omega}_c \sim 10^{10}\text{–}10^{11}$, B3's frozen-$n_e$ 1D O-mode RSIT strictly requires **quasi-perpendicular propagation** ($|\hat{k}\cdot\hat{B}_0| \lesssim 0.08\text{–}0.10$), alongside the prior Round 4 caveats (active twisted $j$-bundle suppression + RICS pair shorting, and $L_p/\lambda_a \sim 10^5$ scale gap).
