# Seat A5 Round 5 Phase 2A — Independent Verification Report on Paper A-I (`Seat A3`)

- **Seat**: A5 (Independent Verifier), Track A (`track-A-hollow-gaia`)
- **Date**: 2026-12-30
- **Audited Paper A-I Artifacts**:
  - [`round5_identifiability_theorem.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round5_identifiability_theorem.md)
  - [`round5_theorem_verify.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round5_theorem_verify.py)
  - [`round5_theorem_verify_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-3/round5_theorem_verify_results.json)
- **Independent Verification Script & Data**:
  - [`round5_phase2a_a3_verify.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/round5_phase2a_a3_verify.py)
  - [`round5_phase2a_a3_verification.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-5/round5_phase2a_a3_verification.json)
- **Compute Policy**: CPU-only (`OMP=MKL=OPENBLAS=NUMEXPR=2`), RAM < 2 GB. All Wave 1–4 files preserved untouched.

---

## Executive Verdict Summary

| Audit Item | Paper A-I Claim / Requirement | Verdict | Independent Verification Metric |
| :--- | :--- | :---: | :--- |
| **1a** | Theorem 1B 3-image patch (`[0.49, 0.51]`, $\mathcal{N}=+20/9$, $\mathcal{I}_{\rm 1-img}\equiv 0$) | **PASS** | Cubic-quad `sup|I_1img| = 1.60e-14 <= 1e-13`; `N(0.5) = +2.222222222222218`; `min kap >= 0.5` |
| **1b** | Global $C^1$ completion on 20,000-pt grid $\tilde{x}\in[0,15]$ ($\kappa \ge 0$, folds) | **PASS** | `min kappa = 2.59e-35 >= 0`; joint jumps `<= 3.55e-12` ($u$), `1.01e-10` ($u'$); $\tilde{u}_{\rm out}=+0.201973$, $\tilde{u}_{\rm in}=+0.115589$ |
| **2a** | Theorem 3B grazing susceptibility & 12-digit roots $\rho_{*,\rm flip}(\Gamma)$ | **PASS** | All 6 roots match to **`<= 4.93e-13`** (`0.313171217313`, `0.176207710394`, `0.004223710663`) |
| **2b** | Independent 2D grazing quadrature & $\Gamma=1.0$ ($I(\rho_*)=0$) limit | **PASS** | `Gamma=0` err `<= 7.5e-9`; `Gamma=0.5, 0.99, 1.0` err `<= 1.5e-4`; $\Gamma=1$ follows $+O(\sqrt{u_0/\rho_*})$ to `g_transp < 0` |
| **3a** | Repaired `72x280` spline vs Green's theorem & `quad` (Codex + 2,000 pts) | **PASS** | Codex Pt1/Pt2 `4.78e-7`/`3.02e-8` ($A$), `4.01e-10`/`1.33e-7` ($g$); 2,000-pt max `|dA| = 1.53e-5`, `|dg| = 2.38e-7` |
| **3b** | Extended confusion table ($\rho_* = 0.25..4.00$) & JSON-to-MD transcription | **PASS** | $\rho_*=3.0, 4.0$ decay confirmed to 12 digits (`0.20348`/`0.01799`); **`0 / 37`** transcription errors |

---

## 1. Theorem 1B & Global $C^1$ Completion on Dense 20,000-Point Grid (`PASS`)

- **3-Image Mimic Patch ($u \in [0.49, 0.51]$, independent `brentq` solver)**:
  - At $u = 0.50$: $A = 24.000000000000007$, $1 + g = 4.666666666666668$ ($14/3$), $\mathcal{N} = +2.222222222222218$ ($+20/9$).
  - Positivity across all 3 branches: $\min\kappa_1 = 0.5000$, $\min\kappa_2 = 1.1053$, $\min\kappa_3 = 0.6373$.
  - Independent `CubicSpline` integration of $2uA(u)$ gives $\sup_{[u_1,u_2]\subset[0.49,0.51]}|\mathcal{I}_{\rm 1-img}(u_1,u_2)| = \mathbf{1.60\times 10^{-14}}$ (`<= 1e-13`).
- **Global $C^1$ Finite-Mass Completion (`20,000`-point grid on $\tilde{x} \in [0, 15.0]$, plus tail check at $\tilde{x}=50$)**:
  - **Nonnegative convergence everywhere**: $\min_{\tilde{x}\in[0,15]}\kappa(\tilde{x}) = 2.59\times 10^{-35} \ge 0$ (`True` on all 20,000 points).
  - **Exact $C^1$ joint continuity** across all 5 Hermite/branch joints: $\max|\Delta \tilde{u}| = 3.55\times 10^{-12}$, $\max|\Delta u'| = 1.01\times 10^{-10}$.
  - **Unit total mass normalization**: $m_{\rm norm}(15) = 1.000000$, $m_{\rm norm}(50) = 1.000000$.
  - **Mandatory Radial Fold Caustics (Corollary 1C)**: Rescaled mimic window $\tilde{u} \in [0.154952, 0.161276]$ is strictly flanked by an **outer radial fold** at $\tilde{u}_{\rm outer} = +0.2019733$ ($\tilde{x}_{\rm outer} = 0.477860$) and an **inner radial fold** at $\tilde{u}_{\rm inner} = +0.1155892$ ($\tilde{x}_{\rm inner} = 0.798331$).

---

## 2. Theorem 3B — Limb-Darkened Grazing Law (`PASS`)

### 2.1 12-Digit Critical Sign-Reversal Roots $\rho_{*,\rm flip}(\Gamma)$
| $\Gamma$ | $\rho_{*,\rm flip}$ (A5 Independent) | $\rho_{*,\rm flip}$ (Paper A-I) | Abs Diff | $R_{\rm crit}(\rho_{*,\rm flip})$ |
| :---: | :---: | :---: | :---: | :---: |
| `0.00` | `0.313171217313014` | `0.313171217313` | `1.38e-14` | `0.8555996772` |
| `0.30` | `0.233963277785544` | `0.233963277786` | `4.56e-13` | `0.8898374630` |
| `0.50` | `0.176207710393767` | `0.176207710394` | `2.33e-13` | `0.9157697869` |
| `0.70` | `0.112619727089704` | `0.112619727090` | `2.96e-13` | `0.9452742821` |
| `0.90` | `0.040548150540493` | `0.040548150540` | `4.93e-13` | `0.9799314227` |
| `0.99` | `0.004223710663170` | `0.004223710663` | `1.70e-13` | `0.9978903746` |

### 2.2 Independent 2D Grazing Integration & $\Gamma=1.0$ ($I(\rho_*)=0$) Boundary Layer
Using our independent 2D source-centered polar composite Gauss–Legendre integrator (split along the exact occultation boundary $|u_0 + s e^{i\psi}| = \rho_*$, with cosine-substituted limb panels):
- **$\Gamma = 0.0$** ($\rho_* = 0.10, 0.50$ at $u_0/\rho_* = 10^{-8}$): matches Eq. (13) (`+0.82389241`, `-0.12330106`) to **`1.73e-9`** and **`7.49e-9`**.
- **$\Gamma = 0.50, 0.99$**: matches Eq. (12) (`+0.243378`, `-0.185577`, `-0.240404`, `-0.237843`) at $u_0/\rho_* = 10^{-8}$ to **`2.54e-5`–`1.50e-4`**.
- **$\Gamma = 1.0$ ($I(\rho_*)=0$, $\rho_*=0.10$, $g_{\rm transp} = -0.249532$)**: as $u_0/\rho_*$ steps from $10^{-2}$ down to $10^{-9}$, $g_{\rm 2D} - g_{\rm transp}$ shrinks monotonically (`+0.11760` $\to$ `+0.03729` $\to$ `+0.01180` $\to$ `+0.00373` $\to$ `+0.00121` $\to$ `+0.000436` $\to$ `+0.000152` $\to$ `+4.96e-5`), scaling as $\approx +1.18\sqrt{u_0/\rho_*}$ and proving that $I(\rho_*)=0$ completely eliminates the first-order grazing sign reversal.

---

## 3. Domain-Wide Spline Audit, Extended Confusion Table & Transcription Check (`PASS`)

- **Spline Verification (vs Independent Green's-Theorem 2D $A_{\rm FS}$ & Adaptive `quad` $g_{\rm FS}$)**:
  - Codex Probe 1 ($\rho_* = 0.06, z = 1.001$): $|dA| = \mathbf{4.78\times 10^{-7}}$, $|dg| = \mathbf{4.01\times 10^{-10}}$ (A3: `4.78e-7`, `4.02e-10`).
  - Codex Probe 2 ($\rho_* = 0.06, z = 20.0001$): $|dA| = \mathbf{3.02\times 10^{-8}}$, $|dg| = \mathbf{1.33\times 10^{-7}}$ (A3: `3.02e-8`, `1.33e-7`).
  - Codex Probe 3 ($\rho_* = 0.05, z = 20.0001$): $|dA| = \mathbf{2.67\times 10^{-8}}$, $|dg| = \mathbf{1.98\times 10^{-7}}$.
  - Outer Transition ($\rho_* = 0.06, z = 160.001$): $|dA| = \mathbf{1.67\times 10^{-8}}$, $|dg| = \mathbf{1.72\times 10^{-8}}$.
  - **2,000-Point Adversarial Full-Domain Audit** ($\rho_* \in [0.06, 2.45]$, $u \in [0.005, 12.0]$, incl. $\rho_*=0.06/2.45$ edges and $z\in[0.998, 1.002]$): `max |dA| = 1.53e-5` (refined `n_gl=128` check at worst point $(\rho_*=0.06, z=1.000025)$ gives `6.09e-6`), `max |dg| = 2.38e-7`.
- **Extended Confusion Table ($\rho_* \in [0.25, 4.00]$)**:
  - $\rho_* \in \{0.25, 0.50, 1.00, 2.00\}$: `min_anchored` = `{0.50386, 0.56190, 0.64714, 0.63998}`, `min_subint_sup` = `{0.72453, 0.88421, 1.03508, 1.04033}` (exact match to 12+ digits).
  - $\rho_* = 3.00$: `min_anchored = 0.20348`, `min_subint_sup = 0.37414`; at Codex's $f_L=0.538113$: `0.20186` / `0.40331` (exact match).
  - $\rho_* = 4.00$: `min_anchored = 0.01799`, `min_subint_sup = 0.02802`; at Codex's $f_L=0.632207$: `0.01799` / `0.03589` (exact match).
- **JSON-to-MD Transcription Audit**: All **37 / 37** checked numerical values in `round5_identifiability_theorem.md` match `round5_theorem_verify_results.json` (`0` transcription errors).
