# Seat A5 Round 6 — Independent Verification Sign-Off on Track B-Main (`Seat A1` Closeout)

- **Verdict**: **PASS (GPU Lock Released Cleanly — `0.0 MB` Allocated)**
- **Seat**: A5 (Independent Verifier), Track B-Main (`track-B-tidal-bosenova`)
- **Date**: 2026-12-30
- **Compute Policy**: Brief exclusive RTX 5080 GPU lock (`peak VRAM = 2,043.4 MB < 4 GB`, Full FP64, host CPU `OMP/MKL/OPENBLAS/NUMEXPR=2`, wall time `65.87 s`). All Wave 1–5 files in `seat-1..seat-6` preserved 100% untouched.
- **Independent Verification Script & Data**:
  - [`round6_a5_verify.py`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_a5_verify.py)
  - [`round6_a5_verification.json`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_a5_verification.json)

---

## 1. SHA-256 Checksums, Transcription & Hype Audit (`PASS`)

- **SHA-256 Checksums**:
  - [`round6_bmain_closeout_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_bmain_closeout_report.md): `a1949e7f5161792d214814488252670db448d14c78fb5f6d636f7a5cf4dc9bcc` (`a1949e7f...` MATCH)
  - [`round6_bmain_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_bmain_results.json): `a026422b20f242fdab26d28400080d673c09a3a6ee9c9d8d69d0f3e9a8bbc1f8` (`a026422b...` MATCH)
  - [`round6_bmain_closeout.py`](file:///d:/AIForMath/projects/astro-new-physics/track-B-tidal-bosenova/round6_closeout/round6_bmain_closeout.py): `e8f113b48ae75b3f89b953e6c423de4a4af69b5ca93730e6c52dc07f4a03585c` (`e8f113b4...` MATCH)
- **Report-to-JSON Transcription**: **`59 / 59`** checked table values (`160^3` ladder + `27` Keplerian breakdown) match `round6_bmain_results.json` with **`0` mismatches**.
- **Banned-Word / Hype Scan**: **`0`** hits (`[]`).

---

## 2. Forensic Diagnosis of Hockney–Eastwood (`B11`) & `96^3` Bracket Shift (`PASS`)

- **Codex `64^3` Opposite-Corner Gaussian Test** (`(-3.4375)^3 \to (+3.4375)^3`, $r = 11.90785 > L=10$):
  - Independent `2x`-padded `G_HE` recovers `-0.083978220973322` vs exact isolated `-1/r = -0.083978220973036`, abs error = **`2.86e-13 < 1e-10`**.
- **Exact $O(\Delta x^2)$ Convergence on Spherical $0.99\,M_c$ Ground State** ($\rho_{0,\rm exact} = 4.122374$, $E_{\rm grav,exact} = -8.367558$):

| Grid $N^3$ | $\Delta x$ | HE $\max|\Delta\Phi|$ | HE $|\Delta E_{\rm grav}|$ | HE $\rho_{0,\rm gs}$ | VGF $\max|\Delta\Phi|$ *(outer box)* | VGF $|\Delta E_{\rm grav}|$ | VGF $\rho_{0,\rm gs}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `64^3` | `0.15625` | `3.892e-2` | **`2.226e-2`** | `4.108443` | `3.966e-3` | `8.376e-5` | `4.117109` |
| `96^3` | `0.10417` | `1.880e-2` | **`1.002e-2`** | `4.113021` | `4.235e-3` | `2.581e-5` | `4.117043` |
| `128^3` | `0.07812` | `1.073e-2` | **`5.667e-3`** | `4.114493` | `4.327e-3` | `1.435e-5` | `4.116789` |
| `160^3` | `0.06250` | `7.591e-3` | **`3.629e-3`** | `4.115372` | `4.406e-3` | `3.145e-6` | `4.116851` |

- **Root-Cause Diagnosis of the `96^3` Static Bracket Shift (`~0.296` VGF $\to$ `0.3386` HE, `+14%`)**:
  - Point-sampling $G_{\rm HE}(\mathbf{r}) = -1/|\mathbf{r}|$ at all $\mathbf{r} \neq \mathbf{0}$ (with cell-averaging only at $\mathbf{r}=\mathbf{0}$, $I_{\rm cube} = 2.38007736$) produces clean **$O(\Delta x^2)$ convergence** ($|\Delta E_{\rm grav}|$ shrinks by `6.13x` from `64^3` to `160^3`, vs theoretical $(160/64)^2 = 6.25\times$), whereas $R_{\rm trunc}=L$ `VGF` has spectral core self-gravity (`2.58e-5` at `96^3`) while saturating at `~4.3e-3` at the outer box boundaries.
  - Because the flagship boson star sits only **1% below the turning point** ($M = 0.99\,M_c$), the `96^3` HE $O(\Delta x^2)$ self-gravity softening ($|\Delta E_{\rm grav}| = 1.002\times 10^{-2}$, slightly lower $\rho_{0,\rm gs}$) increases the discrete stability margin $(M_c^{\rm 3D} - M)/M_c^{\rm 3D}$, shifting the static collapse threshold upward from `~0.296` (`96^3` VGF) to `[0.33813, 0.33906]` (`96^3` HE).
  - Crucially, at **`160^3`** this $O(\Delta x^2)$ offset shrinks by $(160/96)^2 = 2.78\times$ (`|\Delta E_grav| = 3.629e-3`, explaining the small `+0.75%` `160^3` `t5_HE = 1.75368` vs `t5_VGF = 1.74055`), while the matched `96^3` HE brackets cleanly preserve the relative AC/static ratio (`1.1094x`).

---

## 3. Independent GPU Reproduction of 2 Flagship `160^3` Full-FP64 Runs (`PASS`)

Using an independent 3D Full-FP64 solver (`IndepGPU3DGPP`, initialized from independent `M=90, L=2.6` radial Chebyshev equilibrium):
- **`160^3` Full-FP64 HE Static $V_{\rm pond}$**:
  - Independent `t5 = 1.56798` (A1 `1.56899`, diff **`0.064%`**), `t15 = 1.69086` (A1 `1.69158`, diff `0.043%`), **`FWHM_min(5x) = 7.012 dx >= 6.0 dx`** (A1 `7.018 dx`), **`eta(5x) = 0.1443% <= 0.15%`** (A1 `0.1440%`).
- **`160^3` Full-FP64 HE `10.0 * w_ref`**:
  - Independent `t5 = 1.58326` (**`+0.974%`** vs static; A1 `1.58438`, `+0.981%`, diff **`0.071%`**), `t15 = 1.70870` (A1 `1.70950`, diff `0.047%`), **`FWHM_min(5x) = 6.941 dx >= 6.0 dx`** (A1 `6.910 dx`), **`eta(5x) = 0.1419% <= 0.15%`** (A1 `0.1458%`).

---

## 4. Independent CPU Verification of `B6`, `B8`, `B9`, `B10` (`PASS`)

- **`B6` (Independent `M=90, L=2.6` Chebyshev collocation)**: $\mu_c$ diff `3.50e-13`, $\min|\lambda(\mathcal{L}_{+,0})| = \mathbf{1.873997}$ (diff `2.69e-12`), $\|\mathcal{L}_{+,0}\partial_\mu\psi_0 - \psi_0\|/\|\psi_0\| = \mathbf{2.50\times 10^{-13}}$, projected Hessian $\mathcal{P}\mathcal{L}_{+,0}\mathcal{P}$ kernel and bordered turning-point system verified, $\omega_Q(0.99\,M_c)$ diff `2.36e-13`.
- **`B8`**: Independent `DOP853` Mathieu $c_2(q=0.01) = \mathbf{0.19532323}$ (vs exact $25/128 = 0.1953125$, diff `1.07e-5`); `round5_gpu_results.json` 4-phase full spread = **`1.636%`** (`±0.818%`).
- **`B9`**: Codex counterexample $q_m = 0.99 \implies a/R_{\rm rms} = 13.34388 \implies 2n/\omega_{\rm ref} = \mathbf{0.376121} > 0.3743$ (`0.376118` under `M_CRIT_EXACT_1D`); enforcing $a \ge 5 R_{\rm rms}$ at $2n = 2.2\,\omega_{\rm ref}$ requires $q_m \ge \mathbf{0.99444}$ and yields $R_H/R_{\rm rms} \le \mathbf{0.61523} < 1$.
- **`B10`**: All 27 Keplerian runs in `seat-2/round4_gpu_results.json` independently recounted into 3 exact subgroups: **Tuned** (`3`, `a/R = 1.018–1.696`, `3` disrupted), **Circular** (`18`, `a/R = 1.749–13.847` [`13.846` with `M_CRIT_EXACT_1D`], `15` disrupted, `3` bound [`2` $E_{\rm rem} < 0$, `1` $+0.05999$]), **Eccentric** (`6`, `a/R = 16.697–27.289`, `4` disrupted, `2` bound [$E_{\rm rem} < 0$]).
