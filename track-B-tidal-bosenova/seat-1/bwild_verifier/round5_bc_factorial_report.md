# Round 5 Track B-Wild Phase 1 Report: Clean 2×2×2 BC Factorial Ablation & Mask-Free 1D-3V Benchmark

**Verifier:** Seat A1 (cross-assigned independent verifier)  
**Date:** 2026-12-30  
**Artifacts:** [`round5_bc_factorial.py`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-1/bwild_verifier/round5_bc_factorial.py), [`round5_bc_factorial.json`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/seat-1/bwild_verifier/round5_bc_factorial.json)  
**Preservation Guarantee:** All Wave 1–4 files preserved untouched. CPU-only (`OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2`), RAM < 2 GB.

---

## 1. Resolution of Codex Counterexample W5: Clean 2×2×2 Factorial Ablation (`alpha125_rho1.0`, $\gamma_d=0.01$, 200 cycles)

In Round 4 (`phase2_crosscheck_b3.py:575–650`), our `open` vs `reflecting` test confounded three factors: (1) inner boundary condition (`open_sponge` vs `reflecting_E0`), (2) inner source taper (`tapered` vs `untapered`), and (3) profile origin (`b3_xi11` with an $11\lambda_a$ flat $\alpha=125$ buffer vs `wave2_xi0` starting $r_{\rm in}$ at $x=0$). Below is the full unconfounded $2\times 2\times 2$ factorial across `ppw = 64, 96, 128`, plus exact `ppw = 256` controls:

| Origin | Inner Source Taper | Inner BC | $S_{\rm mean}$ (64/96/128) | `f_fund` (64 / 96 / 128) | Mean `f_fund` | `f_cont` (64 / 96 / 128) |
|---|---|---|---|---:|---:|---|
| `b3_xi11` | `tapered` `[8,11]` | `open_sponge` *(B3 R4)* | `22830.8` | `16.86% / 14.87% / 16.30%` | **16.01%** | `80.16% / 82.26% / 81.40%` |
| `b3_xi11` | `tapered` `[8,11]` | `reflecting_E0` *(Codex W5)* | `22296.6` | `15.73% / 14.00% / 14.35%` | **14.70%** | `80.14% / 82.95% / 83.24%` |
| `b3_xi11` | `untapered` | `open_sponge` | `27050.6` | `8.07% / 10.28% / 6.49%` | **8.28%** | `87.12% / 85.77% / 89.97%` |
| `b3_xi11` | `untapered` | `reflecting_E0` | `51576.4` | `3.92% / 7.64% / 7.38%` | **6.31%** | `91.33% / 86.39% / 87.31%` |
| `wave2_xi0` | `tapered` `[0,3]` | `open_sponge` | `41.5` | `9.76% / 12.15% / 10.92%` | **10.94%** | `87.05% / 84.17% / 85.55%` |
| `wave2_xi0` | `tapered` `[0,3]` | `reflecting_E0` | `1320.9` | `11.87% / 10.86% / 8.33%` | **10.35%** | `85.64% / 86.60% / 89.07%` |
| `wave2_xi0` | `untapered` | `open_sponge` | `44.3` | `10.97% / 8.04% / 9.87%` | **9.63%** | `85.59% / 88.31% / 87.13%` |
| `wave2_xi0` | `untapered` | `reflecting_E0` *(Wave 2)* | `16514.8` | **`67.69% / 71.82% / 76.32%`** | **71.94%** | **`25.69% / 19.61% / 13.38%`** |

### `ppw = 256` Identical-Profile Controls (`b3_xi11 + tapered`)
- **`open_sponge` (`ppw=256`):** $S = 22190.03$, `f_fund` = **`16.91%`**, `f_cont` = **`80.17%`**, `W1/W2` `f_fund` = `(17.44% / 17.17%)`. *(Matches Codex Round 2 §W.5 `22190.03 / 16.91% / 80.17%` to 6 digits!)*
- **`reflecting_E0` (`ppw=256`):** $S = 23201.73$, `f_fund` = **`15.76%`**, `f_cont` = **`81.94%`**, `W1/W2` `f_fund` = `(13.54% / 18.09%)`.

### Brutally Honest Attribution & Retraction
1. **Confounded attribution retired:** Changing **only** the inner BC (`open_sponge` $\to$ `reflecting_E0`) with identical `b3_xi11 + tapered` profiles shifts `f_fund` by only **$-1.31\text{ pp}$** (`16.01% -> 14.70%`; $-1.15\text{ pp}$ at `ppw=256`), leaving `f_cont ~ 80–83%` completely intact. Thus our Round-4 "pure reflecting-BC line-dominated flip" attribution is **formally retired**.
2. **True cause of the `68–76%` shift:** Only **1 of the 8 cells** (`wave2_xi0` + `untapered` + `reflecting_E0`) enters the line-dominated `71.9%` regime (`13–26%` continuum). It is a **three-way interaction** caused by placing an untapered peak drive $\mathcal{D}(0) = \alpha_{\max} = 125$ directly against a reflecting wall $E[0]=0$ with no $11\lambda_a$ buffer plateau (`wave2_xi0`). Restoring either the inner source taper (`10.35%`) or the $11\lambda_a$ plateau (`6.31%–14.70%`) eliminates the `68–76%` regime completely. *(Note: `BW-G4` still sees `W1/W2` sub-window variation—e.g. `13.54% vs 18.09%` at `ppw=256` reflecting—consistent with Codex §W.5).*

---

## 2. Corrections to Codex §W.3 & §W.4 Provenance/Units + Mask-Free 1D-3V Solver

### 2.1 Explicit Corrections to Round-4 Citations (§W.3 & §W.4)
- **Lower-branch hysteresis flux (`BW-G2`):** The `1.33e-9` lower-branch value cited in Round 4 belonged to `ppw=32`; at `ppw=48`, the final 150–200 cycle lower-branch flux is **`5.30e-10`** (and Codex confirmed `2.10e-10` at `ppw=96` over cycles 150–200, giving `7.34e11` bistable contrast, persisting to `1,000` cycles).
- **Damping-time arithmetic (`BW-G2`):** With $\tau = m_a t$, 200 cycles $= 400\pi \approx 1256.6$ dimensionless time units $= \mathbf{6.283}$ inverse-damping times at $\gamma_d = 0.005$ (NOT $1.0$ damping time as stated in Phase 2B).
- **Same-grid comparison (`BW-G6`, Counterexample W3):** We retire the mixed-grid `1.1%` comparison (`ppw=96` mobile vs `ppw=48` frozen) and report strictly **same-grid** comparisons below.

### 2.2 Mask-Free Conservative-$(N\mathbf{p})$ Rusanov + Yee 1D-3V Solver (Fixing Counterexample W4)
Removed the `N0 > 1e-12` vacuum-mask momentum reset (`phase2b_bw2_bw6_verify.py:277, 369, 402–404`); momentum is now evolved everywhere instantaneous electron density $N > 10^{-12}$ exists, eliminating the artificial vacuum-boundary momentum sink.

- **Unforced Conservation Audit ($\alpha_0 = 4.0$, $\tilde{\omega}_c = 20.0$, $\gamma_d = 0.0$, mask-free):**
  - `ppw=48, cfl=0.20`: Gauss residual `9.08e-15`, rel. energy error `7.20e-02`.
  - `ppw=96, cfl=0.10`: Gauss residual `1.50e-14`, rel. energy error `3.63e-02`.
  - `ppw=128, cfl=0.08`: Gauss residual `2.31e-14`, rel. energy error `2.79e-02` (monotonic $\mathcal{O}(\Delta x)$ Rusanov convergence).

- **Same-Grid Barrier Checks ($\alpha_{\rm bar}=16, \rho_{\mathcal{D}}=1.5, \gamma_d=0.005$, mask-free):**

| `ppw` | $\tilde{\omega}_c$ | $S_O$ | $S_X$ | `f_fund` (Rect / **Hann**) | $\text{rms}|\delta n/n_0|_{\rm bar}$ | Gauss Res. | Same-Grid $S_O$ vs Frozen-$\infty$ |
|---:|---:|---:|---:|---|---:|---:|---|
| 48 | `0.0` | `0.00` | `0.00` | `0.1% / 0.1%` | `4.86e-01` | `2.2e-13` | `-100.0%` (blockade) |
| 48 | `100.0` | `9.95` | `37.16` | `3.7% / 4.1%` | `8.53e-02` | `5.4e-14` | O-to-X conversion |
| 48 | `1000.0` | `417.75` | `0.42` | `48.0% / 57.0%` | `8.77e-03` | `2.8e-14` | **`+18.88%`** vs `351.45` |
| 48 | `inf` | `351.45` | `0.00` | `38.6% / 41.5%` | `0` | `0` | ref |
| 96 | `0.0` | `0.01` | `0.00` | `0.0% / 0.0%` | `4.80e-01` | `9.6e-13` | `-100.0%` (blockade) |
| 96 | `100.0` | `12.40` | `44.47` | `2.1% / 2.2%` | `1.04e-01` | `1.8e-13` | O-to-X conversion |
| 96 | `1000.0` | **`343.62`** | `0.46` | `38.6%` / **`37.1%`** | `3.94e-03` | `5.4e-14` | **`+1.11%`** vs `339.85` *(same-grid!)* |
| 96 | `inf` | `339.85` | `0.00` | `35.3% / 32.7%` | `0` | `0` | ref |

*Note: At `ppw=96, wc=1000`, our mask-free solver reproduces Codex's exact in-memory mask-free check (`343.63`, Hann `37.12%` in Codex §W.4) to 4 digits (`343.62`, Hann `37.1%`), and matches same-grid `ppw=96` frozen-$n_e$ (`339.85`) to `+1.11%` (compared to `+18.88%` at `ppw=48`).*

Ready for Phase 2 independent verification of Seat B3's Round 5 mobile-density hysteresis & unified SC-KG+1D-3V deliverables.
