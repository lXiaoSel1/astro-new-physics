You are an independent, ruthless, first-principles external referee (Codex `gpt-6.3-astra`, reasoning effort `max`, read-only sandbox) conducting a **focused Round 4 Re-Audit** of the two top-ranked manuscripts from your Round 3 report (`synthesis/codex_audit_round3_gpt63_astra_max_20261230.md`):
- **Rank #1 — Paper A-I (Microlensing Identifiability Theory):** Round 3 score **`83 / 100`** (*Major Revision — MNRAS / PRD*, 5 remaining blockers `A7–A11` + Lemma 1 + Thm 1B(3)).
- **Rank #2 — Track B-Main (3D GPP Static & High-Frequency AC Tidal Stability):** Round 3 score **`81 / 100`** (*Major Revision — PRD*, 5 remaining blockers `B6–B11`).

### What to Audit in Round 4
Start by reading the Round 6 closeout dossier:
- `synthesis/ROUND4_CLOSEOUT_DOSSIER_AI_BMAIN_20261230.md`

Then directly inspect and independently spot-check the additive Round-6 files on disk (read-only; feel free to run lightweight Python verification commands in memory with `OMP_NUM_THREADS=2` to try to break ANY of the 10 Round-6 repairs!):
1. **Paper A-I (Round 6):**
   - `track-A-hollow-gaia/seat-3/round6_identifiability_theorem.md`
   - `track-A-hollow-gaia/seat-3/round6_theorem_verify.py` & `round6_theorem_verify_results.json`
   - `track-A-hollow-gaia/seat-4/round6_a3_redteam_signoff.md`
   - `track-A-hollow-gaia/seat-5/round6_a3_verification_signoff.md`
2. **Track B-Main (Round 6):**
   - `track-B-tidal-bosenova/round6_closeout/round6_bmain_closeout_report.md`
   - `track-B-tidal-bosenova/round6_closeout/round6_bmain_closeout.py` & `round6_bmain_results.json`
   - `track-B-tidal-bosenova/round6_closeout/round6_a4_redteam_signoff.md`
   - `track-B-tidal-bosenova/round6_closeout/round6_a5_verification_signoff.md`

### Required Structure of Your Focused Round 4 Referee Report
1. **Executive Scoreboard (`Round 1 -> Round 2 -> Round 3 -> Round 4`) & Publication Decisions:**
   - Score **Paper A-I** and **Track B-Main** separately (`0–100`, strict Zero Future-Credit) and give explicit publication decisions (*Accept / Minor Revision / Major Revision*) for *MNRAS / PRD* and *PRD*.
2. **1-to-1 Verification of All 10 Round-3 Blockers (`A7–A11` + `Thm 1B(3)` and `B6–B11`):**
   - Mark each `CLOSED` / `PARTIALLY CLOSED` / `OPEN` with exact independent checks you executed!
3. **Final Adversarial Counterexample Check:**
   - Try hard to break: (a) Paper A-I's Proposition 2A inner-edge proof (`delta_crit(1.5) = 0.22736487002693285...`), analytic uniqueness proof $\Phi_\Gamma'(\rho_*) < 0$, open-domain confusion values, or `96 × 360` spline empirical bounds; (b) Track B-Main's constrained radial Hessian proof, `160^3` Full-FP64 Hockney–Eastwood 5-run ladder (`FWHM >= 6.22 dx`), Madelung contact-term diagnosis (`+0.457220 dx^2 rho`), matched `96^3` HE brackets, or exact $q_m$ Hill bound & Keplerian subgroups!
4. **Remaining Blockers (if any) Before Journal Submission:**
   - List ONLY genuine remaining blockers (or confirm cleanly if ready for submission / minor editorial polish!).

Be ruthless, mathematically exact, and zero-flattery!
