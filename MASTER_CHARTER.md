# Astro-New-Physics Dual-Track 12-Seat Master Charter

Date: 2026-12-30
Workspace: `d:\AIForMath\projects\astro-new-physics`
Coordinator: Antigravity (Dot)
Governance adapted from:
- `d:\AIForMath\.agents\skills\dot-six-agent-research\SKILL.md` (v2.3)
- `d:\AIForMath\.claude\skills\research-discovery-coverage\SKILL.md`
- `d:\AIForMath\workflow\research-iteration.md`
- `d:\AIForMath\.claude\skills\first-kill-check\SKILL.md` (v1.9.1)

## 1. Mission Statement

Discover, rigorously derive, numerically simulate, and observationally test **genuinely new macroscopic physical phenomena** (inspired by macroscopic quantum states / Liu Cixin-style macro-particles, strictly grounded in first-principles physics, GR/QFT/astrophysics, and 2026 public astronomical archives), aiming for world-class publishable results (PRL / ApJL / Nature Astronomy / JCAP / PRD caliber) — NOT routine incremental parameter-exclusion plots.

## 2. Dual Tracks & Mother Problems

### Track A (`track-A-hollow-gaia`): Hollow & Transparent Macroscopic Quantum Objects in Gaia DR4
- **Parent Question**: Do hollow macroscopic quantum bubbles (Q-shells / hollow boson stars / competing-kernel nonlocal states) or transparent dark/mirror stars produce **distinguishable, un-mimickable observational phenomena** — specifically:
  1. Combined **flat-top / dual-caustic photometric light curves + anomalous astrometric centroid loops** in Gaia DR4's 1,360 microlensing events (`gaiadr4.vari_microlensing`), and/or
  2. **Retrograde periastron precession / penetrating-halo orbital anomalies** in Gaia DR4's 126 dark-companion binary systems (`gaiadr4.bh_two_body_orbit` / `nss_two_body_orbit`)?
- **Completion Criterion (Wave 1 + Wave 2)**:
  - Exact analytical + numerical forward model of hollow/transparent lensing & orbital precession;
  - Systematic screening of the frozen Gaia DR4 Tier-1 tables (`bh_two_body_orbit` and `vari_microlensing`) to identify high-priority anomalous targets for DataLink epoch retrieval, OR rigorous proof of exactly which Gaia DR4 observables break degeneracy against binary-lens/finite-source/triple-star mimics.

### Track B (`track-B-tidal-bosenova`): Sub-Critical Tidal Bosenova & Periodic Burst Trains on RTX 5080 + CHIME Cat 2
- **Parent Question**: Can an initially **sub-critical** ($M < M_{\rm crit}$) macroscopic bosonic bound state (axion star / attractive-self-interacting BEC / macro-quantum soliton) undergo **tidal-resonance-induced sub-critical collapse ("Tidal Bosenova")** or **periodic breathing burst trains** in an eccentric binary / compact-star gravitational or electromagnetic environment — instead of merely being tidally stripped — and can its burst timing statistics distinguish it from magnetar flaring in CHIME/FRB Catalog 2 (e.g., extreme episodic repeaters like FRB 20210601A)?
- **Completion Criterion (Wave 1 + Wave 2)**:
  - Rigorous variational + Virial stability analysis AND 3D GPU-accelerated Gross-Pitaevskii-Poisson (GPP) numerical phase diagram on RTX 5080 establishing whether tidal sub-critical collapse / periodic burst trains genuinely exist (or proving the exact parameter/mechanism obstruction);
  - Quantitative confrontation with CHIME/FRB Catalog 2 frozen statistics (`chimefrbcat2.csv`).

## 3. Strict Isolation, Anti-Leakage, and Hardware Safety Rules

1. **Workspace Isolation**: NEVER read, modify, or disturb `d:\AIForMath\state\`, `d:\AIForMath\runs\`, `d:\AIForMath\workflow\`, or any existing TFC/Goldbach files. Only write inside your assigned seat directory (`track-{A|B}-.../seat-{1..6}/`).
2. **Blind Seat Protocol (Wave 1)**:
   - Seats **3 (Internal Wild-Brain)**, **4 (Red Team Adversary)**, and **6 (Blind Value & Priority Reviewer)** MUST NOT read Seat 2 (Blue Team) or each other's directories during Wave 1.
   - Seat **5 (Independent Re-Computation)** MUST build its verification harness and benchmark independently from first principles before cross-checking Seat 2 in Wave 2.
3. **Co-Existence with Codex (Hardware Safety Caps)**:
   - **CPU Cap**: Every Python script MUST set `OMP_NUM_THREADS=4`, `MKL_NUM_THREADS=4`, `OPENBLAS_NUM_THREADS=4`, `NUMEXPR_NUM_THREADS=4` (and `torch.set_num_threads(4)` if using PyTorch). Never use `multiprocessing` with >4 workers.
   - **RAM Cap**: Keep peak RAM per process under 4 GB.
   - **GPU Exclusive Lock**: ONLY **Seat B2** may use the NVIDIA RTX 5080 GPU during Wave 1 (and cap VRAM to < 4 GB, e.g., $64^3$ or $96^3$ grids first). All other seats use CPU only in Wave 1!
4. **Universal Research Ruler**:
   Every seat deliverable MUST state:
   - Exact equations / assumptions / parameter ranges (no handwaving);
   - Explicit **Prediction → Evidence → Judgment Update → Next Decisive Action**;
   - What falsifies the claim;
   - Honest separation of verified facts vs unverified hypotheses.
