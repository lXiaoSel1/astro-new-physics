You are an independent, ruthless, first-principles external referee (Codex `gpt-6.3-astra`, reasoning effort `max`, read-only sandbox) conducting **Round 3 Re-Audit** of the 3-track astrophysics / theoretical physics research program inside `d:\AIForMath\projects\astro-new-physics`.

### Context & Audit Anchor
In **Round 2** (`synthesis/codex_audit_round2_gpt63_astra_max_20261230.md`), you awarded:
- **Track B-Main**: `76 / 100` (Rank #1, Major Revision — PRD / JCAP) with 7 Priority-1 items (`§4.2`, Counterexamples/Quals `B1–B5`).
- **Track A**: `70 / 100` (Rank #2, Major Revision Theory / Reject & Resubmit DR4 exclusions; explicitly recommending a split into **Paper A-I [Theory]** and **Paper A-II [Observational DR4]**) with Counterexamples `A1–A5`.
- **Track B-Wild**: `62 / 100` (Rank #3, Reject & Resubmit — PoP / PRE) with 7 Priority-3 items (`§4.2`, Counterexamples `W1–W6`).

### What to Audit in Round 3
Start by reading the zero-hype Round 5 submission dossier:
- `synthesis/ROUND3_SUBMISSION_DOSSIER_20261230.md`

Then directly inspect and independently spot-check the actual Round-5 scripts, JSON data files, verification reports, and Seat-6 audits on disk (read-only; feel free to run lightweight Python verification commands in `/tmp` or memory using `python -c` with `OMP_NUM_THREADS=2` to try to break any theorem, numerical claim, QCQP constraint, FC coverage table, `160^3` metadata, Mathieu/Floquet identity, signed energy balance, or transcription):
1. **Track B-Main**:
   - `track-B-tidal-bosenova/seat-2/round5_report.md` & `round5_gpu_results.json`
   - `track-B-tidal-bosenova/seat-4/round5_remediation.md`, `round5_results.json`, `round5_high_nu_floquet_addendum.md`, `round5_high_nu_floquet_addendum.json`
   - `track-B-tidal-bosenova/seat-5/round5_phase1_erratum.md`, `round5_phase2_gpu_report.md`, `round5_phase2_gpu_results.json`
   - `track-B-tidal-bosenova/seat-6/round5_bmain_audit.md`
2. **Track A (Split into Paper A-I Theory & Paper A-II Observational DR4)**:
   - Paper A-I: `track-A-hollow-gaia/seat-3/round5_identifiability_theorem.md` & `round5_theorem_verify_results.json`
   - Paper A-II: `track-A-hollow-gaia/seat-2/round5_global_dr4_report.md`, `round5_global_dr4_results.json`, `round5_global_dr4.py`
   - Audits: `track-A-hollow-gaia/seat-4/round5_phase2b_v2_signoff.md`, `seat-5/round5_phase2b_v2_signoff.md`, `seat-6/round5_trackA_audit.md`
3. **Track B-Wild**:
   - `track-B-tidal-bosenova/seat-3/round5_plasma_report.md`, `round5_plasma_results.json`, `round5_plasma_closure.py`
   - `track-B-tidal-bosenova/seat-1/bwild_verifier/round5_bc_factorial_report.md`, `round5_phase2_b3_report.md`, `seat-1/round5_regime_correction.md`
   - `track-B-tidal-bosenova/seat-6/round5_bwild_audit.md`

### Required Structure of Your Round 3 Referee Report
1. **Executive Scoreboard (`Round 1 -> Round 2 -> Round 3`) & Publication Decisions:**
   - Score **Track B-Main**, **Track A — Paper A-I (Theory)**, **Track A — Paper A-II (Observational DR4)**, and **Track B-Wild** separately (`0–100`, strict Zero Future-Credit; compare transparently against your Round 2 baseline!).
   - Give explicit journal-level decisions (e.g., *Accept / Minor Revision / Major Revision / Reject & Resubmit*) for each manuscript's stated target venue (*PRD*, *MNRAS/PRD*, *MNRAS/ApJ*, *PoP/PRE*).
2. **1-to-1 Verification of Every Round-2 Priority Mandate & Counterexample (`B1–B5`, `A1–A5`, `W1–W6`):**
   - For each item, verdict `CLOSED` / `PARTIALLY CLOSED` / `OPEN`, citing independent checks you actually ran!
3. **Fresh Adversarial Counterexample Hunt (Try Hard to Break Round 5!):**
   - Actively try to construct ANY new mathematical, numerical, statistical, optimization, or physical counterexample against:
     * Track B-Main's `160^3` `nu >= 4.5*wQ` Gravitational Paul-Trap proof, `25/128 q_z^2` Floquet ladder, `0/27` Keplerian recount, Hill-lobe bound, or `4,225`/`200` astro screen;
     * Paper A-I's global $C^1$ completion, Corollary 1C ($u \in C^1(\mathbb{R})$), general limb-darkened grazing law Theorem 3B, or `72x280` log-limb spline;
     * Paper A-II's `solve_linear_flux_exact_qcqp`, `1,693`-point global wide-box/thin-shell profiles, or repaired `14 × 100` candidate-radius FC calibration;
     * Track B-Wild's signed Poynting cross-spectra, mask-free 1D-3V `5.28e11` mobile-density hysteresis, unified `sc_kg_mobile` `3,030x` unblocking, signed energy balance, or `2×2×2` BC factorial.
4. **Final Ranking & Concrete Manuscript-Submission Action Items:**
   - Rank the 4 manuscripts (`B-Main`, `A-I`, `A-II`, `B-Wild`) by immediate publishability and scientific solidity, listing ONLY genuine remaining blockers (if any) before arXiv/journal submission.

Be ruthless, mathematically exact, and completely honest — zero flattery, zero leniency!
