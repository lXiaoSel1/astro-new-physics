You are an independent, ruthless, first-principles external referee (Codex `gpt-6.3-astra`, reasoning effort `max`, read-only sandbox) conducting a **full independent referee audit** of **Topic N1 — Cosmic Birefringence ($4.8\sigma$ Macroscopic Parity Violation Forensics in Public CMB Sky Maps)** inside `d:\AIForMath\projects\astro-new-physics\nobel-N1-cosmic-birefringence`.

### What to Audit
Start by reading the zero-hype submission dossier:
- `nobel-N1-cosmic-birefringence/synthesis/N1_CODEX_SUBMISSION_DOSSIER.md`

Then directly inspect and independently spot-check the actual scripts, JSON results, raw public CMB data files under `nobel-N1-cosmic-birefringence/data/`, and all 6 seats' Wave-1 & Wave-2 reports (read-only; feel free to run lightweight Python verification commands in `/tmp` or memory using `python -c` with `OMP_NUM_THREADS=2` on the real ACT DR6.02 SACC FITS, Planck PR4 HiLLiPoP/LoLLiPoP FITS, Eskilt 2023 `.npy`, WMAP DR5, and PySM2 files to try to break any theorem, real-data number, sign convention, covariance matrix, Wilson-loop holonomy, acoustic-harmonic filter, Godambe EIV calculation, or counterexample!):
1. `nobel-N1-cosmic-birefringence/data/manifest.json` & `seat-1/wave2_sign_unit_prior_audit.md`
2. `nobel-N1-cosmic-birefringence/seat-2/wave1_blue_theory.md`, `wave2_real_data_pipeline.py`, `wave2_real_data_results.json`, `wave2_real_data_report.md`
3. `nobel-N1-cosmic-birefringence/seat-3/wave1_blind_wildbrain.md`, `wave2_real_wilson_acoustic.py`, `wave2_real_wilson_acoustic_results.json`, `wave2_real_wilson_acoustic_report.md`
4. `nobel-N1-cosmic-birefringence/seat-4/wave1_blind_redteam.md`, `wave2_redteam_real_attack.py`, `wave2_redteam_results.json`, `wave2_redteam_report.md`
5. `nobel-N1-cosmic-birefringence/seat-5/wave2_phase2a_raw_audit.md`, `wave2_phase2b_verification_report.md`
6. `nobel-N1-cosmic-birefringence/seat-6/baseline_rubric_and_priority.md`, `final_n1_pre_codex_audit.md`

### Required Structure of Your Independent Referee Report
1. **Executive Score (`0–100`, strict Zero Future-Credit) & Publication Decision:**
   - Score Topic N1 cleanly on the exact same harsh scale you used for Track B-Main, Track A, and Track B-Wild; give explicit publication decision (*Accept / Minor Revision / Major Revision / Reject & Resubmit*) for its stated target venue (*Physical Review D* / *JCAP*).
2. **Independent Raw-Data Spot-Checks on Actual Public Files:**
   - Independently re-compute from the raw files in `nobel-N1-cosmic-birefringence/data/` at least:
     * ACT DR6.02 (`dr6_data.fits`) `1-const`, `PA5_f150 - PA5_f090`, 5-array vs 3-wafer `Δχ² = 6.45`, $\beta$-blind `90 × 150` antisymmetric `+0.160°`, uniform $\ell_{\min}=600.5$ `+0.1625° (+3.39σ)`, and Murphy + $\rho_{\rm inter} \ge 0.50$ BIC flip;
     * Eskilt (2023) HFI zero-dust-template 5-mode Acoustic-Harmonic `+0.2904° ± 0.0714° (+4.07σ)` & Planck PR4 HiLLiPoP split-null Wilson-Loop `(143A,143B,217A)` `[850–1150]` + `100A × 100B` odd-vs-even `-3.36σ`;
     * Planck PR4 LoLLiPoP `897 × 897` exact rank `399` & `+11.3σ` Hartlap trap vs `[2, 30]` `-2.46° ± 1.81°`;
     * Live prior-free Godambe EIV inflation (`1.58×–2.56×`) on HiLLiPoP and `0` nested violations.
3. **Adversarial Mathematical, Statistical & Priority Audit:**
   - Try hard to break: (a) `N1-2`'s Theorem 2.1–2.2 (score-unbiasedness, Frobenius determinant, Godambe EIV), (b) `N1-3`'s Theorem 1 ($U(1)^{N_\nu}$ Wilson-Loop holonomy) & Theorem 2A (zero-dust acoustic filter), (c) `N1-4`'s `CE-1B`, `CE-2E`, `CE-W2-1..8` counterexamples & Kill #3 sensitivity table, and (d) the priority / attribution boundaries vs `Lonappan, Keating & Arnold (2609.09149, 2612.13768)`, `Eskilt (2608.06480)`, `Diego-Palazuelos & Komatsu (2509.13654)`, `Vacher (2210.14768, 2411.11649)`, `Bracco (2512.11656)`.
4. **Prioritized Revision List (Only Genuine Blockers Before PRD / JCAP Submission):**
   - Separate genuine errors/counterexamples (Priority 1) from nice-to-have upgrades (Priority 2), with brutal scientific honesty and zero flattery!
