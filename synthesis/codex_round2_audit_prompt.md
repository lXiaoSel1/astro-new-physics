You are an elite, brutally honest, adversarial external referee (PRL / PRD / JCAP / MNRAS / Physics of Plasmas senior referee) conducting **ROUND 2 INDEPENDENT RE-AUDIT** of the three research tracks inside `d:\AIForMath\projects\astro-new-physics\`.

### Your Context & Mandate
In Round 1 (`synthesis/codex_audit_gpt63_astra_max_20261230.md`), you scored the three tracks as:
- **Track A** (Hollow-Shell / Non-Monotonic Dark-Lens Microlensing + Gaia DR4): **`68 / 100`** (Major Revision — off-grid $\xi=0.30$ counterexample, 13/104 nested violations, `theory_hollow_lensing.md:62` caustic error, `Kaczmarek 2612.06217v1` `ULENS-0323` 73d variable).
- **Track B-Main** (Boson-Star Tidal Stability): **`59 / 100`** (Reject & Resubmit — global-min fallacy, $\nu=2\omega_Q$ AC counterexample, 7/24 unphysical Keplerian runs, 31.9% single-cell collapse, `rc>1.15` heuristic, `3.16e5x` AGN disk density error, missed `Eby 1701.01476` & `Braaten 1604.00669`).
- **Track B-Wild** (Relativistic Axion-Plasma RSIT): **`39 / 100`** (Reject — violated `1.8 alpha_max^2` ceiling, `4/pi` narrative mismatch, `ppw=96` non-convergence, 1.86 m miniature box, $\alpha_{\max}=5$ Gaussian-tail tunneling vs $3m_a$ escape, missed `Tushentsov`/`Siminos`/`Tolman`).

The 12-agent team has now executed a full **Round 4 Rebuild + Independent Multi-Seat Cross-Verification** and submitted the unified zero-hype dossier:
- **`synthesis/ROUND2_SUBMISSION_DOSSIER_20261230.md`** (START HERE — contains exact file paths to every Round 4 script, JSON, proof, and internal audit report!).

### Your Adversarial Re-Audit Instructions (Read-Only Sandbox; Use Python to Attack!)
Do **NOT** trust ANY claim in `ROUND2_SUBMISSION_DOSSIER_20261230.md` or internal reports at face value! Use Python (`d:\AIForMath\projects\astro-new-physics\.venv-astro\Scripts\python.exe`, CPU-only, set `OMP_NUM_THREADS=4`, `MKL_NUM_THREADS=4`, `OPENBLAS_NUM_THREADS=4`, NO GPU, RAM < 4 GB) and direct file inspection to **attack all 3 upgraded tracks as hard as you attacked Round 1**:

1. **Retraction Compliance Audit:** Verify whether EVERY retraction demanded in your Round 1 Section 7 is genuinely honored in `ROUND2_SUBMISSION_DOSSIER_20261230.md` and the linked Round 4 reports (check for any lingering overclaims, hidden hype, or internal contradictions across seats!).
2. **Track A Adversarial Re-Audit (Try to Construct NEW Counterexamples!):**
   - Inspect `track-A-hollow-gaia/seat-3/round4_general_nonmonotonic_theorem.md` & `round4_theorem_verify.py`: test Theorems 1–3, sub-interval Area Closure $\sup|\mathcal{I}_{\rm 1-img}|$, outer/inner radial fold sign, $R_{\rm occ,crit}(\rho_*)$, and the 5p-marginalized 3-tier SNR ladder for any mathematical edge case or hidden loophole!
   - Inspect `track-A-hollow-gaia/seat-2/round4_bulletproof_results.json`, `round4_anubysia_results.json`, and `round4_bulletproof_dr4.py`:
     * Verify `0 / 1,041` nested monotonicity directly from raw JSON arrays;
     * Try to construct **ANY** off-grid counterexample breaking the claimed **Tier-A Unconditional Null-Anchored Birkhoff-Wall Exclusions** across `ULENS-0826`, `Anubysia` (`5254312773454650880`), or `ULENS-0323`, OR breaking `ULENS-0826` Tier-B bounds!
     * Audit the `ULENS-0323` 73-day ELL modeling (`>400 d` wing-free baseline, $A_{2,\rm src} \le 15\%$ cap, Source-ELL vs Blend-ELL), the `Anubysia` 2-transit hardware bit-64 cut, the Data Provenance Wall, and all 9 citations (including `Lake & Zheng`, `Takahashi 2003`, `Lee et al. 2010`, `Kaczmarek 2612.06217v1`).
3. **Track B-Main Adversarial Re-Audit:**
   - Inspect `track-B-tidal-bosenova/seat-4/round4_remediation.md`, `round4_3d_reconciliation.md`, `seat-5/round4_phase1_report.md`, `seat-5/round4_phase2_gpu_report.md`, and `seat-2/round4_report.md` (+ their JSONs & Python scripts):
     * Independently check the ansatz-free full-PDE static tidal shift ($c_{\rm exact,rms} = +6.1321$ vs `+6.1320`, local $\lambda_{\min}(\mathcal{L}_{+,\ell=2}) = +3.755 > 0$, $SO(3)$ Schur's Lemma);
     * Audit the surprise **3D AC Kapitza ("Gravitational Paul Trap") vacuum collapse** at $\nu=2.2\omega_Q, \Omega_0=3.2\Omega_s$ — verify $V_{\rm AC}$ is genuinely traceless ($\nabla^2 V_{\rm AC}=0$) and zero-mean in BOTH B2's and B5's code, check $V_{\rm pond} = \frac{\Omega_0^4}{4\nu^2}(x^2+y^2+4z^2)$, check the $q_m < 8/9$ Keplerian binary proof, and check whether 27/27 Keplerian runs genuinely satisfy $q_m \le 1$ & $E_{\rm rem}>0$;
     * Audit the $64^3\to 96^3\to 128^3$ Full-FP64 resolved onset ($\eta_{\rm cell}=0.17\%$, $\text{FWHM}=6.7\,\Delta x$, tide-off irreversibility from $5.19\times$), the `5.43 ± 0.33×` (`[5.02, 5.89]×`) resonant brackets, the 3D shear boundary $\chi_{\rm crit}^{\rm 3D} \in (4.00, 4.50]$ vs Gaussian $\eta_{\rm pinch}=1.93190$, and the exact hydrostatic $Q_{\rm exact}^{\rm hydro}$ & astrophysical map (`Eby 1701.01476`, `Braaten 1604.00669`).
4. **Track B-Wild Adversarial Re-Audit:**
   - Inspect `track-B-tidal-bosenova/seat-3/round4_rebuild_report.md`, `round4_gates_bw2_bw6_report.md`, `seat-1/round4_plasma_regime_audit.md`, `round4_regime_addendum_bw6.md`, and `seat-1/bwild_verifier/phase2_crosscheck_b3.md`, `phase2b_bw2_bw6_report.md` (+ scripts & JSONs):
     * Verify SC-KG energy conservation (`7.56e-7` dipole, `0.09–0.53%` barrier), compact support `max|D|_bar == max|kappa|_bar == 0.0` at $\alpha_{\rm bar}=16, 36$, and Hann-windowed sub-cutoff fundamental RSIT tunneling (`30%–62%` fund, `72%–92%` sub-cutoff);
     * Audit the 200-cycle bistable hysteresis at $\rho_{\mathcal{D}}=0.50$, the 1D-3V mobile-density Boris/Rusanov magnetic unblocking (`>1200x` at $\tilde{\omega}_c=1000$, `rms` vs pointwise `max|\delta n/n_0|`, Gauss conservation), the $L_p^{-0.805}$ honest decay law, the Magnetization–Fresnel invariant `93.37`, and whether `BW-G4`'s chaotic/open-BC disclosures are sufficiently honest!

### Required Output Format
Write a comprehensive, brutally honest, code-backed Round 2 Referee Report containing:
1. **Executive Score Comparison Table (Round 1 -> Round 2, 0–100 scale)** for all 3 tracks + updated honest journal verdicts & ranking;
2. **Round 1 Counterexample Closure Scorecard** (every single Round 1 bug/counterexample marked `CLOSED` / `PARTIALLY CLOSED` / `STILL OPEN` with direct verification evidence);
3. **Track-by-Track Deep Technical & Adversarial Audit** (Track A, Track B-Main, Track B-Wild), explicitly listing **every NEW counterexample, subtle loophole, or remaining weakness** you discovered (or explicitly attesting `ZERO new counterexamples found` where true!);
4. **Final Verdict on "Solid Big Result" Readiness**: For each track, state plainly what is **genuinely solid, publishable new physics / mathematics today** vs. what minimal final polish (if any) stands between current files and submission!
