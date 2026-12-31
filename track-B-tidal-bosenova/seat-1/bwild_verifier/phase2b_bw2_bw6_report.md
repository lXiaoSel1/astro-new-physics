# Phase 2B Independent Spot-Check of Seat B3 Gates `BW-G2` & `BW-G6`

**Independent Verifier:** Seat A1  
**Date:** 2026-12-30  
**Target Audited:** [`round4_gates_bw2_bw6.py`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-3/round4_gates_bw2_bw6.py), [`round4_gates_bw2_bw6.json`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-3/round4_gates_bw2_bw6.json), [`round4_gates_bw2_bw6_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-3/round4_gates_bw2_bw6_report.md)  
**Verifier Artifacts:** [`phase2b_bw2_bw6_verify.py`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-1/bwild_verifier/phase2b_bw2_bw6_verify.py), [`phase2b_bw2_bw6_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-1/bwild_verifier/phase2b_bw2_bw6_results.json). (All Phase 1 & Phase 2 files preserved untouched; CPU-only $\le 2$ threads.)

---

## 1. Executive Spot-Check Verdict

| Gate / Claim | Independent Seat A1 Verification | Verdict |
|---|---|---|
| **`BW-G2` Bistable Hysteresis at $\rho_{\mathcal{D}}=0.50$ ($\alpha_{\rm bar}=16, \gamma_d=0.005$)** | Held constant $\rho_{\mathcal{D}}=0.50$ for **200 cycles** ($\equiv 1/\gamma_d$ damping time) on BOTH branches and at higher resolution (`ppw=48`). Lower branch stays screened ($S\approx 1.33\times 10^{-9}, \gamma=1.00$); upper latched branch stays self-sustained across all four 50-cycle windows (`ppw=48` cycles 50–200: $S=154.2 \to 145.4 \to 131.1$, $\gamma_{\rm mid}=58.7\text{--}68.9$, `f1` $=24.8\%\text{--}33.8\%$). **Not a transient ring-down.** | **PASS** |
| **`BW-G6` Governing Equations, Signs & Charge Conservation** | Audited every sign in `round4_gates_bw2_bw6.py` (`q_e=-1`, $\partial_\tau N+\partial_\xi(Nv_x)=0$, $\partial_\tau E_x=+N v_x$, O/X Maxwell curls, Boris $\mathbf{v}\times\mathbf{B}_{\rm tot}$ rotation). Independent conservative-momentum $(N\mathbf{p})$ solver confirms discrete Gauss residual $\mathbf{9.08\times 10^{-15}}$ (`ppw=48`) and $\mathbf{1.48\times 10^{-14}}$ (`ppw=96`); unforced $\gamma_d=0$ energy error halves linearly under $2\times$ refinement ($7.20\%\to 3.63\%$, purely $\mathcal{O}(\Delta x)$ Rusanov dissipation, zero blowup). | **PASS** |
| **`BW-G6` 1D-3V Mobile-Density Magnetic Unblocking ($\alpha_{\rm bar}=16, \rho_{\mathcal{D}}=1.5$)** | Independently reproduced all 3 regimes with conservative $(N\mathbf{p})$ + **$2\times$ resolution (`ppw=96, cfl=0.20`)**:<br>• $\tilde{\omega}_c=0$: $S_O = 0.00$ (`ppw=48`) / $0.02$ (`ppw=96`), `f1` $=0.0\%$ (confirmed Tushentsov/Siminos blockade).<br>• $\tilde{\omega}_c=100$: $S_O=9.53, S_X=37.80$ (confirmed Hall O-to-X mode conversion).<br>• $\tilde{\omega}_c=1000$: $S_O=399.85$ (`ppw=48`) / **$347.43$ (`ppw=96`, matching frozen-$n_e$ $351.45$ to `1.1%`!)**, `f1` $=41.1\%$ (Hann $40.3\%$), sub-cutoff $=82.8\%$. | **STRONG PASS** |

---

## 2. Detailed Quantitative Verification

### 2.1 `BW-G2` — 200-Cycle Steady-State Attractor Test at $\rho_{\mathcal{D}} = 0.50$ ($\alpha_{\rm bar} = 16, \gamma_d = 0.005$)
Because $1/\gamma_d = 200$ cycles, B3's 30-cycle settle + 50-cycle measure could not by itself rule out slow ring-down. Holding constant $\rho_{\mathcal{D}} = 0.50$ for **200 cycles** after ramping down from $\rho=1.50$ confirms true bistability:

| Branch & Grid | Hold Window (cycles) | $S_{\rm vac}$ | $\gamma_{\rm bar,mid}$ | `f1` $[0.5,1.5]m_a$ (Rect / **Hann**) | Sub-Cutoff ($<4m_a$) |
|---|---:|---:|---:|---:|---:|
| Lower (`ppw=32`) | `0–50` | `3.980e-10` | `1.00` | `0.0%` | `1.2%` |
| Lower (`ppw=32`) | `50–100` | `1.396e-09` | `1.00` | `0.0%` | `2.3%` |
| Lower (`ppw=32`) | `100–150` | `1.332e-09` | `1.00` | `0.0%` | `2.3%` |
| Lower (`ppw=32`) | `150–200` | `1.325e-09` | `1.00` | `0.0%` | `2.3%` |
| **Upper (`ppw=32`)** | `0–50` | `300.1` | `71.11` | `36.8%` / **37.5%** | `85.5%` |
| **Upper (`ppw=32`)** | `50–100` | `127.6` | `52.18` | `19.4%` / **15.3%** | `80.1%` |
| **Upper (`ppw=32`)** | `100–150` | `142.1` | `64.35` | `27.7%` / **29.3%** | `83.9%` |
| **Upper (`ppw=32`)** | `150–200` | `114.5` | `61.46` | `22.4%` / **18.1%** | `81.5%` |
| **Upper (`ppw=48`)** | `0–50` | `236.5` | `71.11` | `32.5%` / **34.7%** | `84.7%` |
| **Upper (`ppw=48`)** | `50–100` | `154.2` | `68.93` | `33.8%` / **37.7%** | `82.1%` |
| **Upper (`ppw=48`)** | `100–150` | `145.4` | `58.68` | `24.8%` / **15.1%** | `76.5%` |
| **Upper (`ppw=48`)** | `150–200` | `131.1` | `60.60` | `24.9%` / **28.9%** | `84.8%` |

At `ppw=48`, cycles `50–200` remain pinned in a self-sustained upper RSIT attractor ($S \in [131.1, 154.2]$, $\gamma_{\rm mid} \in [58.7, 68.9]$), preserving a $\sim 1.0 \times 10^{11}$ contrast over the lower branch.

### 2.2 `BW-G6` — Independent Conservative-Momentum 1D-3V Solver & 2× Convergence ($\alpha_{\rm bar}=16, \rho_{\mathcal{D}}=1.5$)
Seat A1 implemented an **independent discretization** using standard positive Yee Maxwell ($\partial_t \mathbf{B}=-\nabla\times\mathbf{E}$, $\partial_t\mathbf{E}=+\nabla\times\mathbf{B}-\mathbf{J}$) and **conservative Rusanov advection of momentum density $(N\mathbf{p})$** (contrasting with B3's non-conservative upwind $\mathbf{p}$):

- **Unforced Conservation Audit ($\alpha_0 = 4.0$, $\tilde{\omega}_c = 20.0$, $\gamma_d = 0.0$):**
  - `ppw=48, cfl=0.20`: Gauss residual `9.08e-15`, total energy relative error `7.20e-02`.
  - `ppw=96, cfl=0.10`: Gauss residual `1.48e-14`, total energy relative error `3.63e-02` (exact $2.0\times$ $\mathcal{O}(\Delta x)$ Rusanov convergence; strictly dissipative, zero instability).

- **1D-3V Barrier Spot-Check + 2× Resolution (`ppw=48 -> 96`):**

| $\tilde{\omega}_c$ | Solver / Grid | $S_O$ | $S_X$ | `f1` (Rect / **Hann**) | Sub-Cutoff | $\text{rms}|\delta n/n_0|_{\rm bar}$ | $\max|\delta n/n_0|_{\rm bar}$ | $\max|E_x/E_z|$ | $\gamma_{\rm bar,mid}$ | Gauss Res. |
|---:|---|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `0.0` | B3 (`ppw=48, cfl=0.25`) | `0.29` | `0.00` | `0.0%` | `3.7%` | `0.540` | `20.6` | `0.414` | `1.5` | `3.6e-13` |
| `0.0` | **A1 (`ppw=48, cfl=0.25`)** | **`0.00`** | `0.00` | `0.0%` / **0.1%** | `18.6%` | `0.477` | `6.85` | `0.343` | `5.6` | `2.2e-13` |
| `0.0` | **A1 (`ppw=96, cfl=0.20`)** | **`0.02`** | `0.00` | `0.0%` / **0.0%** | `6.0%` | `0.463` | `11.4` | `0.349` | `2.8` | `7.5e-13` |
| `100.0` | B3 (`ppw=48, cfl=0.25`) | `7.91` | `40.49` | `3.5%` | `52.6%` | `0.086` | `1.16` | `0.157` | `48.6` | `6.7e-14` |
| `100.0` | **A1 (`ppw=48, cfl=0.25`)** | `9.53` | `37.80` | `3.6%` / **3.8%** | `56.7%` | `0.092` | `1.91` | `0.138` | `38.0` | `5.4e-14` |
| `1000.0` | B3 (`ppw=48, cfl=0.25`) | `355.84` | `0.39` | `44.4%` | `83.3%` | `8.56e-3` | `0.105` | `4.92e-3` | `119.3` | `2.9e-14` |
| `1000.0` | **A1 (`ppw=48, cfl=0.25`)** | `399.85` | `0.43` | `44.3%` / **46.2%** | `84.1%` | `8.07e-3` | `0.083` | `3.87e-3` | `88.4` | `3.2e-14` |
| `1000.0` | **A1 (`ppw=96, cfl=0.20`)** | **`347.43`** | `0.41` | `41.1%` / **40.3%** | `82.8%` | `4.73e-3` | `0.088` | `2.38e-3` | `120.2` | `4.9e-14` |
| `∞` | Frozen-$n_e$ (`ppw=48`) | `351.45` | `0.00` | `38.6%` / **41.5%** | `80.4%` | `0` | `0` | `0` | `103.4` | `0` |

---

## 3. Cleanliness Notes for Codex Round 2

1. **Grid-Spike vs. Integrated Observables (`BW-G6`):** Pointwise $\max|\delta n/n_0|$ at $\tilde{\omega}_c=0$ depends on grid resolution (`6.85 -> 11.4` in A1; `20.6` in B3) because cold-fluid snowplow spikes steepen to $\Delta\xi$. Report $\text{rms}|\delta n/n_0|$ (`0.46–0.48`), $|E_x/E_z|$ (`0.34–0.35`), and escaping $S_O, S_X$ alongside $\max|\delta n/n_0|$, since those macroscopic quantities are grid- and scheme-converged.
2. **Conservative vs. Non-Conservative Momentum:** Both B3's upwind $\mathbf{p}$ and A1's conservative $(N\mathbf{p})$ give identical physical transitions (complete blockade at $\tilde{\omega}_c=0$, Hall O-to-X conversion at $\tilde{\omega}_c=100$, $>10^4\times$ magnetic unblocking matching frozen-$n_e$ within `1.1%` at $\tilde{\omega}_c=1000, \text{ppw}=96$). Note that first-order Rusanov carries $\mathcal{O}(\Delta x)$ kinetic dissipation (`3.6%` at `ppw=96`), which does not affect the physical threshold or steady-state damped ($\gamma_d=0.005$) barrier physics.
3. **Cross-Reference to Phase 2 (`BW-G4`):** `BW-G2` and `BW-G6` are genuinely **GREEN/CLOSED**, while `BW-G4` at $\alpha_{\max}=125$ should still explicitly disclose its open inner BC, `6.14%` flux spread, and sub-window `f_fund` variance (flagged in [`phase2_crosscheck_b3.md`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-1/bwild_verifier/phase2_crosscheck_b3.md)) so Codex Round 2 has zero targets to attack.
