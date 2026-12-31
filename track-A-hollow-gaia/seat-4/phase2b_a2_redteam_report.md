# Track A — Seat A4 Round 4 Phase 2B Adversarial Pre-Codex Audit of Seat A2's Real Gaia DR4 Results

- **Role**: Seat A4 — Red Team Adversary (Pre-Codex Gate G6 Acceptance Gatekeeper)
- **Date**: 2026-12-30
- **Audited Deliverables (Read-Only)**:
  - [`round4_bulletproof_dr4.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round4_bulletproof_dr4.py)
  - [`round4_bulletproof_results.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round4_bulletproof_results.json)
  - [`round4_bulletproof_report.md`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-2/round4_bulletproof_report.md)
- **Independent Adversarial Attack Code & Metrics (CPU-only, $\le 2$ threads, RAM $< 2\,\text{GB}$)**:
  - [`phase2b_a2_attack.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/phase2b_a2_attack.py) (44 main DE + 14-seed off-grid probes + 4 forensic fronts)
  - [`phase2b_followup_kills.py`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/phase2b_followup_kills.py) (on-grid trap anatomy + 10 ultra-wide `free_blend` cliff probes + ELL blowup check)
  - [`phase2b_a2_attack_metrics.json`](file:///d:/AIForMath/projects/astro-new-physics/track-A-hollow-gaia/seat-4/phase2b_a2_attack_metrics.json)
- **Prior Seat-4 Files Preserved Untouched**: `blind_redteam.md`, `wave2_confrontation.md`, `round3_redteam_audit.md`, `round4_prep.md`, `phase2a_a3_redteam_report.md`.

---

## Executive Pre-Codex Verdict Scorecard

Seat A2's Round-4 engineering rebuild is a **massive leap forward**: the exact 2D image-plane Liouville integrator, `delta_crit(xi)` erratum table, Birkhoff exterior plateau (`103.9535`), zero nested violations (`0/681`), Codex $\xi=0.30$ physical resolution, and **ALL Tier-A Null-Anchored Birkhoff-Wall bounds (`0 / 54` off-grid kills!)** are **100% BULLETPROOF**.

**HOWEVER, Seat A4 caught ONE direct FAIL on Gate G6 (5 confirmed counterexamples inside A2's claimed Tier-B `ULENS-0826` excluded slivers caused by local-minimum trapping on caustic ridges!), ONE unreproducible table entry (`0/24 free_blend`), and FOUR quantitative statistical/physical flaws on `ULENS-0323` that Codex Round 2 would immediately punish if left unpatched!**

| Audited Component of Seat A2 Round 4 | Pre-Codex Verdict | Verified Forensic Evidence (Seat A4) | Exact Surgical Fix Required Before Codex |
| :--- | :---: | :--- | :--- |
| **1. Exact 2D Finite-Source Integrator (`Axisymmetric2DLens`)** | **PASS** | Independent Seat-A4 2D polar integrator agrees to **`1.46e-10`–`1.27e-6`** across all 4 optima (`5.34e-11`–`5.25e-9` at $\xi=0.7, 1.1$); exact $\chi^2$ reproduces A2 JSON within **`0.00000–0.00131`**. | None — 100% verified. |
| **2. Erratum (`delta_crit(xi)`, $\ell=1$ BS $\xi_{\rm crit}$) & Birkhoff Exterior Plateau** | **PASS** | All 5 $\delta_{\rm crit}(\xi)$ (`1.6104, 0.7466, 0.4517, 0.2274, 0.0871`) and $\ell=1$ BS $\xi_{\rm crit}=0.6539$ reproduced to **`0.0000`**; Birkhoff plateau verified (`chi2_ext=103.9537`, `tE=127.30 d`, `u0=-0.4235`, `r_+(u_min)=1.2337`). | None — 100% verified. |
| **3. Nested Invariant (`chi2_free <= chi2_fs1`) & Codex $\xi=0.30$ Resolution** | **PASS** | **`0 / 681`** nested violations across JSON; Codex $\xi=0.30$ dip confirmed physically (`96.22` exact 2D opt vs `100.29` PSPL); `ULENS-0826` 60-seed MC (`Emp95=6.929`) properly resolves non-Wilks dips. | None on `ULENS-0826` nesting or MC. |
| **4. Tier A — Unconditional Null-Anchored Birkhoff-Wall Exclusion** | **PASS (`0/54` Kills!)** | **ZERO kills across 54 hard off-grid probes** (44 main DE+14-seed probes + 10 ultra-wide $t_E \le 580\,\text{d}$ `free_blend` shelf probes) across ALL 4 models on BOTH targets! | Keep Tier A as the **headline primary Gaia DR4 bound** (`ULENS-0826`: $\xi > 1.054\text{--}1.213$, $R_s < 7.45\text{--}8.58\,\text{AU}$). |
| **5. Tier B — Disconnected Excluded Gaps on `ULENS-0826` (Gate G6)** | **FAIL (Direct Gate-G6 Kills!)** | **A2's local optimizer got trapped on caustic ridges (fixed $\pi_N,\pi_E$ seeds!), creating FAKE excluded slivers that Seat A4's DE crushed by `4.48–9.08` $\chi^2$**: (1) `ThickShell fs=1`: $\xi=0.230$ (`105.97 -> 100.11`), $0.2315$ (`99.83`, $\Delta\chi^2=+4.75$), $0.235$ (`108.11 -> 99.50`), $0.2496$ (`97.78`, $\Delta\chi^2=+2.71$), $0.250$ (`102.22 -> 97.74`); (2) `ThinShell fs=1`: $\xi=0.260$ (`101.91 -> 96.66`, $\Delta\chi^2=+1.84$); (3) `l1 BS fs=1`: $\xi=0.1375$ (`110.39 -> 101.31`, $\Delta\chi^2=+5.91$), $0.140$ (`99.79`, $\Delta\chi^2=+4.39`)! Also, **report line 188's `0/24 free_blend` spot-check is NOT persisted in `round4_bulletproof_dr4.py` or JSON** (`11+12=23` `fs=1`-only entries!). | Add perturbed-$(\pi_N,\pi_E)$ / DE seeding at narrow caustic spikes (`ThickShell 0.22–0.26`, `ThinShell 0.25–0.27`, `l1 BS 0.08–0.16`) so fake excluded slivers collapse into contiguous allowed bands (`ThickShell fs=1: [0.050, 0.340]`, `ThinShell fs=1: [0.050, 0.409]`); persist both `fs=1` and `free_blend` spot-checks in code + JSON! |
| **6. `ULENS-0323` 73-Day ELL Modeling, Error Floor, ELL Amplitudes & MC** | **CONDITIONAL PASS (Must Patch!)** | **One major validation + FOUR flaws**: **(+)** Raw-error test confirms **Magnified Source-ELL beats Blend-ELL by $\Delta\chi^2_{\rm raw} = +45.92$**! **(-1)** **`7/8` Tier-B intervals falsely exclude the true point-mass BH $\xi=0$** ($\Delta\chi^2=7.34\text{--}11.11 > 6.93$), contradicting line 176! Direct 30-seed `ULENS-0323` MC shows `fs=1` is model-misspecified ($q_{95}=4.23, \max=5.95$ vs $T_{\rm obs}=8.47\text{--}11.11$, driven by genuine blending $f_s\approx 0.27$!), while `free` has $q_{95}=7.11, \max=10.66 > 6.93$! **(-2)** `far3 = |t-2948| > 250 d` contains **22/45 epochs with $A_{\rm PSPL} > 1.01$ (up to `1.040`)**, over-inflating `sig_stoch` by **`+13.9%`** vs $>400\,\text{d}$ (`1.371%` vs `1.204%`) and **`+26.1%`** vs full PSPL+ELL (`1.088%`), giving under-dispersed $\chi^2_{\rm PSPL,free}/\text{dof} = 0.70$! **(-3)** Unconstrained linear ELL harmonics explode to unphysical **`A2_src = 15.5–22.9%` (`31–46%` p-t-p)** at best-fit $f_s=0.11\text{--}0.18$ and **`36.2%` (`72.4%` p-t-p!!)** at `DarkFermiBall` $\xi=0.84, f_s=0.050$! **(-4)** Frozen $P_{\rm orb}=73.062\,\text{d}$ vs joint free-period $72.921\,\text{d}$ shifts PSPL $\chi^2$ by `-1.18`. | (a) Calibrate `sig_stoch` on $|t-2948|>400\,\text{d}$ (or PSPL-subtracted residuals); (b) bound physical Roche-lobe ELL amplitude ($A_{2,\rm src} \le 12\text{--}15\%$, implying $f_s \gtrsim 0.13$) or flag extreme-$f_s$ fits explicitly; (c) drop uncalibrated `fs=1` Tier-B exclusions on blended `ULENS-0323` and make **Tier A null-anchored Birkhoff wall** the sole formal `ULENS-0323` exclusion (plus dedicated `ULENS-0323` `free_blend` MC if Tier B is retained!). |

---

## Detailed Forensic Evidence (Verified in `phase2b_a2_attack.py` & `phase2b_followup_kills.py`)

### 1. Gate G6 Direct Counterexamples on `ULENS-0826` Tier-B Excluded Slivers (FAIL — Must Fix!)

Codex's acceptance criterion is explicit: *"Any formally excluded parameter interval MUST NOT yield a better fit when independently probed at skipped intermediate points."* Across 54 total probes (44 main DE+14-seed probes + 10 wide-box `free_blend` probes), **ALL Tier-A null-anchored bounds held with `0 / 54` kills**, AND **ALL `free_blend` Tier-B gaps held with `0 / 44` kills** — **BUT Seat A4 directly killed THREE claimed Tier-B `fs=1` excluded intervals on `ULENS-0826`** (and proved **FIVE** of A2's own on-grid spike points were trapped in local minima by `4.48–9.08` $\chi^2$!):

| Model (`ULENS-0826`, $f_s=1$) | Claimed Excluded Sliver / On-Grid Spike | A2 Reported $\chi^2$ ($\Delta\chi^2_{\rm vs\,min}$) | **Seat A4 Exact 2D $\chi^2$ ($\Delta\chi^2_{\rm vs\,min}$)** | Improvement Over A2 | Root Cause & Exact Fix |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `ThickHollowShell_d0.35` | On-grid $\xi=0.2300$ (inside `[0.228, 0.235]`) | $105.973$ ($+10.896$, EXCL) | **$100.109$ ($+5.031 \le 6.93$, ALLOWED!)** | **$-5.86$** | Simplex trapped on caustic ridge (`piN=+0.0269, piE=-0.1039` steps over ridge!) |
| `ThickHollowShell_d0.35` | **Off-grid $\xi=0.2315$** (mid of `[0.228, 0.235]`) | Claimed EXCL ($>6.93$) | **$99.83$ ($+4.75 \le 6.93$, ALLOWED!)** | **Gate-G6 KILL #1** | Fake excluded sliver vanishes $\to$ contiguous `[0.050, 0.340]`! |
| `ThickHollowShell_d0.35` | On-grid $\xi=0.2350$ | $108.111$ ($+13.033$, EXCL) | **$99.498$ ($+4.420 \le 6.93$, ALLOWED!)** | **$-8.61$** | Local-minimum trap on A2's own grid! |
| `ThickHollowShell_d0.35` | **Off-grid $\xi=0.2496$** (mid of `[0.249, 0.250]`) | Claimed EXCL ($>6.93$) | **$97.78$ ($+2.71 \le 6.93$, ALLOWED!)** | **Gate-G6 KILL #2** | Beats PSPL by $-2.51$! Fake sliver vanishes! |
| `ThickHollowShell_d0.35` | On-grid $\xi=0.2500$ | $102.220$ ($+7.142$, EXCL) | **$97.739$ ($+2.661 \le 6.93$, ALLOWED!)** | **$-4.48$** | Local-minimum trap on A2's own grid! |
| `ThinHollowShell_d0.05` | On-grid $\xi=0.2600$ (splits `[0.05,0.26],[0.26,0.41]`) | $101.913$ ($+7.084$, EXCL) | **$96.664$ ($+1.836 \le 6.93$, ALLOWED!)** | **$-5.25$** | Fake split at $0.260$ vanishes $\to$ contiguous `[0.050, 0.409]`! |
| `l1_HollowBosonStar` | **On-grid $\xi=0.1375$** (mid of `[0.131, 0.144]`) | $110.392$ ($+14.991$, EXCL) | **$101.31$ ($+5.91 \le 6.93$, ALLOWED!)** | **$-9.08$ (KILL #3)** | Trapped on caustic ridge; off-grid $\xi=0.1400$ also yields **$99.789$ ($\Delta\chi^2=+4.39$)**! |

*(Note: By contrast, `l1_HollowBosonStar` at $\xi=0.09375$ (`A4=105.29` vs `A2=105.40`), $\xi=0.1350$ (`A4=107.05`), and $\xi=0.6520$ (`A4=102.73`) ARE genuine sharp single-epoch caustic spikes where even global DE agrees with A2!)*

**Why A2 fell into these traps:** Every seed in A2's `make_diverse_seeds()` (`round4_bulletproof_dr4.py:651–659`) copied the identical point-mass parallax `(piN, piE) = (+0.0099, -0.1112)`. When a thin radial caustic sweeps across a single wing epoch, stepping over the caustic ridge requires shifting $(\pi_N, \pi_E)$ by $\sim 0.015\text{--}0.035$ (e.g. to `(+0.0269, -0.1039)` at $\xi=0.230$ or `(+0.0439, -0.0940)` at $\xi=0.140$). Adding 4 perturbed-$(\pi_N,\pi_E)$ seeds or a brief DE escape pass whenever $\chi^2$ spikes sharply between adjacent $\xi$ grid points eliminates 100% of these fake slivers in $<15\,\text{s}$!

**Reproducibility Gap (`round4_bulletproof_report.md` line 188):** Section 6's summary table claims `0 / 24 counterexamples (0/12 ULENS-0826, 0/12 ULENS-0323)` for `free_blend`, but `round4_bulletproof_dr4.py` (`lines 1030–1077`) ONLY runs `adversarial_midpoint_spotcheck` on `fs=1` (`11 + 12 = 23` points total in `round4_bulletproof_results.json`) and ONLY flags `counterexample_fs1_emp95`. Persist the `free_blend` adversarial spot-check directly inside `round4_bulletproof_dr4.py` and `round4_bulletproof_results.json` so Codex sees 100% reproducible provenance.

---

### 2. Tier-A Unconditional Birkhoff-Wall Exclusion & Independent 2D Cross-Check (100% PASS!)

1. **Independent 2D Polar Integrator Cross-Check**: Our completely independent image-plane 2D polar integrator (`build_a4_exact_2d_polar_integrator`, zero shared code with A2) reproduced A2's `Axisymmetric2DLens.A_2d_exact` across all 4 models to **`1.46e-10`–`1.27e-6`** at the global optima and **`5.34e-11`–`5.25e-9`** at $\xi \in \{0.70, 1.10\}$, matching A2's saved JSON $\chi^2$ to within `0.00000–0.00131`.
2. **Erratum & Birkhoff Plateau Verification**: All 5 uniform-shell caustic thresholds $\delta_{\rm crit}(\xi) \in \{1.6104, 0.7466, 0.4517, 0.2274, 0.0871\}$ and $\ell=1$ BS $\xi_{\rm crit} = 0.6539$ match to `0.0000`; the Birkhoff exterior plateau on `ULENS-0826` matches to 4 significant digits (`chi2_ext = 103.9537` vs `103.9535`, `tE = 127.30 d`, `u0 = -0.4235`, `r_+(u_min) = 1.2337`).
3. **Zero Tier-A Kills Under Wide-Box Global Search**: Even probing 10 extreme wide-box `free_blend` points ($t_E \in [20, 580]\,\text{d}$, $|u_0|$ down to $0.005$, including `ThickHollowShell` $\xi \in [1.27, 1.33]$ where A2 saw a `chi2_free = 116.71, fs = 0.054` dip at $\xi=1.30$), **NO point broke ANY Tier-A null-anchored 95% or $3\sigma$ Birkhoff-wall bound** (`0 / 54` Tier-A kills total across both targets and all 4 models!).

---

### 3. Deep Forensics on `ULENS-0323` 73-Day ELL Modeling & Data Hygiene (4 Patches Required!)

1. **Positive Validation — Magnified Source-ELL Confirmed at $\Delta\chi^2_{\rm raw} = +45.92$!**
   - Testing `F = F_b + F_s A(t)[1 + ELL]` (magnified source ELL, A2's physical choice) against `F = F_b[1 + ELL] + F_s A(t)` (unmagnified blend ELL) directly on RAW Gaia DR4 photon errors `Fe3` yields **`chi2_raw = 398.05` (`P = 72.9175 d`) vs `443.97` (`P = 72.9834 d`)** — decisively confirming ($\Delta\chi^2_{\rm raw} = +45.92$) that `OGLE-BLG-ELL-010538` IS the **lensed source star**!
2. **Flaw 1 — `7 / 8` `ULENS-0323` Tier-B Intervals Falsely Exclude the True Point-Mass BH ($\xi = 0$)!**
   - Because A2 applied `ULENS-0826`'s MC threshold (`6.929`) blindly to `ULENS-0323`, **7 out of 8 model-modes on `ULENS-0323` formally exclude $\xi = 0$** (`chi2_PSPL - chi2_min = 7.34–11.11 > 6.93`), contradicting A2's own line-176 statement (*"we do NOT claim any extended-lens detection"*).
   - **Direct 30-seed `ULENS-0323` Real-Timestamp MC Calibration (Seat A4)** reveals the exact physical reason:
     * Under `fs=1`, null $T_{95} = 4.233$ ($\max = 5.948$, $P(T > 6.93) = 0.0\%$) vs observed $T_{\rm obs} = 8.47\text{--}11.11$ $\implies$ **unblended `fs=1` is model-misspecified on `ULENS-0323`** because `ULENS-0323` is genuinely strongly blended ($f_s \approx 0.27$, improving PSPL alone by $\Delta\chi^2 = 5.69$), so extended shells absorb the missing blending!
     * Under `free_blend`, null $T_{95} = \mathbf{7.114}$ ($\max = \mathbf{10.664}$, $P(T > 6.93) = 6.7\%$) — **larger than `ULENS-0826`'s `6.929`**, placing observed `free_blend` $T_{\rm obs} = 5.84\text{--}8.80$ cleanly inside the null distribution!
3. **Flaw 2 — Microlensing-Wing Contamination Inflates `sig_stoch` by $+13.9\%$ to $+26.1\%$!**
   - A2's baseline `far3 = |t - 2948| > 250 d` (`N = 45`) still contains **22 epochs with $A_{\rm PSPL} > 1.01$ (up to $A_{\rm PSPL} = 1.0398$, $+4.0\%$ lensing wings!)**, inflating `sig_stoch` to **`1.371%`** vs **`1.204%`** on $|t-2948|>400\,\text{d}$ (`max A = 1.0089`) and **`1.088%`** on full PSPL+ELL free-blend residuals! That causes A2's `chi2_PSPL_free / dof = 51.09 / 73 = 0.70` to be systematically under-dispersed (attenuating all $\Delta\chi^2$ by $\sim 20\text{--}35\%$).
4. **Flaw 3 — Unconstrained Linear ELL Harmonics Explode to Unphysical `31–72%` Peak-to-Peak Amplitudes at Low $f_s$!**
   - Because `solve_linear_flux` leaves `(a1, b1, a2, b2)` unbounded as $f_s \to 0$, intrinsic source ellipsoidal semi-amplitude $A_{2,\rm src} \approx 1.86\%/f_s$ explodes to:
     * `PSPL free` ($f_s=0.273$): $A_{2,\rm src} = 9.64\%$ (`19.3%` p-t-p — already near the Roche-lobe ceiling for a non-eclipsing red giant);
     * `ThinShell / ThickShell / l1 BS` best fits ($f_s=0.140\text{--}0.182$): **$A_{2,\rm src} = 15.5\text{--}17.8\%$ (`31–36%` p-t-p!)**;
     * `DarkFermiBall` best fit ($f_s=0.108$): **$A_{2,\rm src} = 22.88\%$ (`45.8%` p-t-p!)**;
     * `DarkFermiBall` grid min-$f_s$ ($\xi=0.84, f_s=0.0498$): **$A_{2,\rm src} = 36.18\%$ (`72.4%` peak-to-peak!!)** — physically impossible for a non-eclipsing ellipsoidal giant!
5. **Flaw 4 — Frozen Unblended Period Bias**: Fixing $P_{\rm orb} = 73.0620\,\text{d}$ from frozen unblended PSPL misses the joint blended optimum **$P_{\rm orb} = 72.9211\,\text{d}$**, costing $\Delta\chi^2 = 1.18$ on PSPL alone (`51.085 -> 49.901`).

---

## Final Action Checklist for Seat A2 Before Codex Round 2

1. **Fix the 5 Gate-G6 local-minimum caustic-ridge traps on `ULENS-0826`** (`ThickShell 0.22–0.26`, `ThinShell 0.26`, `l1 BS 0.13–0.145`) by adding perturbed-$(\pi_N, \pi_E)$ seeds / brief DE escape whenever adjacent grid $\chi^2$ spikes, collapsing the fake excluded slivers into clean contiguous bands.
2. **Persist the `free_blend` adversarial midpoint spot-check** directly in `round4_bulletproof_dr4.py` and `round4_bulletproof_results.json` (closing the Section-6 line-188 reproducibility gap).
3. **Clean up `ULENS-0323` before Codex**: calibrate `sig_stoch` on $|t-2948|>400\,\text{d}$ (or PSPL-subtracted residuals), fit $P_{\rm orb}$ jointly (`72.92 d`), enforce a physical Roche-lobe ELL amplitude prior ($A_{2,\rm src} \le 15\%$, or flag $f_s < 0.15$ solutions explicitly), and report **ONLY Tier-A null-anchored Birkhoff-wall bounds** as formal exclusions on `ULENS-0323` (never reporting `fs=1` Tier-B intervals that falsely exclude $\xi=0$!).

With those 3 surgical patches (zero change to the headline Tier-A Birkhoff-wall bounds on `ULENS-0826`!), Seat A2's real-data Gaia DR4 pipeline will pass Codex Round 2 with **zero counterexamples and zero statistical contradictions**.
