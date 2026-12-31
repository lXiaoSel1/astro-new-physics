# Seat L4 (Red Team Adversary) — Round 7 Pre-Arm Adversarial Counterexample Harness

- **Generated (UTC):** `2026-12-31T01:16:22Z`
- **Hardware & Thread Cap:** `CPU-only, OMP=MKL=OPENBLAS=NUMEXPR=2, RAM < 2 GB, ZERO GPU` (Total runtime: `280.44 s`)
- **Script:** `legacy_round7_redteam_prearm.py` (`sha256: 9c2c7485fe56e616c7acbdf8090765fbeb7ba6dd2ec034ab05e848123708590f`)
- **RFC-8259 JSON Archive:** `legacy_round7_redteam_prearm.json` (`sha256: d81871bcfeee1411da1dd06ce1e29684268919af55942a83ad0a94444b598a23`)
- **Read-Only Audited Codex Baselines:**
  - Round 4 (`Paper A-I`, `Track B-Main`): `6740cc0afdcda8fccb18e7ec3f8061d0a8e4b03635de1a7c7cd66cd97652b106`
  - Round 3 (`Track B-Wild` §3.4): `aefebf5aac16939e9afc2d6df7eb42db8c08a570d84ea110f38263521f17add4`

> **Zero-Drift Guarantee:** Every number in this report is generated programmatically from `legacy_round7_redteam_prearm.json` with zero manual transcription.

---

## 0. Executive Lethal Kill-List & Phase-2 Survival Gates (`L1`, `L2`, `L3`)

| Manuscript | Target Blocker | Lethal Red-Team Counterexample / Discrepancy | Exact Phase-2 Survival Gate for Author |
|---|---|---|---|
| **Paper A-I (`L1`)** | `A9 / A18` | (1) Codex thin annuli: $D_I=9.520358<\infty$, smooth limb $I(1^-)=1$, yet $g(u_8)=-0.984625\to -1$ vs Eq.(13) $-0.210957$. (2) **New power-law sign flip**: $I_\gamma(r)=r^{-\gamma}$ ($\gamma\in(3/2,2)$) is in $L^1(r\,dr)$ yet yields **strictly positive** $g(0^+)=\frac{2\gamma-3}{2(3-\gamma)}>0$ at $R_{\rm occ}=0$ ($\gamma=1.75\to +0.2000$)! | Must strengthen Thms 3A–3B hypothesis to $I\in L^\infty([0,\delta])$ (or $L^p([0,\delta],dr), p>1$) + $I\in L^1([0,\rho_*],dr)$ + interior trace $I(\rho_*^-)$; restrict $\sqrt{u_0/\rho_*}$ boundary layer to $\sqrt{1-r/\rho_*}$ limb behavior. |
| **Paper A-I (`L1`)** | `A10` | Round-6 10k audit used GL64 (`2.6418194e-06`), NOT advertised GL256 (`2.6860449e-06` at `rho=0.06, z=1.0000007859`, prim1024=`2.6860410e-06`); clipped `1142/10000` points at `u=12`; fresh in-domain corners hit `|dA|=3.16355e-06` and `|dg|=1.07227e-06`. | Must evaluate full 10k audit with independent $\ge 256$-pt or analytical-primitive quadrature, disclose `u=12` clipping (or remove it), and never claim a uniform analytic bound. |
| **Paper A-I (`L1`)** | `A11 / A4` | Round-6 optimized on 1,201 pts then evaluated on 12,001 pts; at $\rho_*=3$, direct dense optimization beats Round-6 (`0.20162613395` anchored, `0.37389217763` subint, exact $f_{L,\max}=0.86624974187$). A4 contour glitch at $u=\rho_*+10^{-11}$ gives spurious $g_{\rm FS}=0.00102788$ vs exact `0` (`1.67e-11`). | Must optimize directly on dense grid and match all 8 radii against our 48,001-node reference table to $\le 10^{-7}$, with reconciled independent sign-off. |
| **Paper A-I (`L1`)** | `A19 / A20 / A7-L83` | `A19`: redefining $\kappa(2)=1$ breaks Eq.(4) pointwise ($\mathcal{N}=-32/45<0$ vs $\kappa-\bar{\kappa}=+3/4>0$). `A20`: Plummer 3-image perturbation shifts $|\mu_2|$ `2.501171 -> 2.504596` leaving branch 1 untouched. `A7 L83`: $\inf u'(x)=1$, not `1.0025`. | Specify continuous / derivative representative (or a.e.) in Thm 1A; protect all contributing image branches + exclude new branches in Thm 1B(2); fix `1.0025 -> 1`; adopt Codex's global $P(q)$ factorization if claiming all $\delta\in(0,2)$. |
| **Track B-Main (`L2`)** | `B14` | Claimed $10^{-13}$ cube-wide accuracy is FALSE: centered $\sigma=0.25$ Gaussian at $64^3$ has $|\Delta\Phi(0)|=0.04011316$ (`HE(I_cube)`), dropping `7.6x -> 53.7x` across $64^3\to 160^3$ with Madelung $G(0)=-\alpha_{\rm sc}/\Delta x$. | Withdraw cube-wide $10^{-13}$ accuracy claim; distinguish distant opposite-corner free-space isolation from on-support $O(\Delta x^2)$ / $O(\Delta x^4)$ discretization error. |
| **Track B-Main (`L2`)** | `B15 / B13` | `B15`: A5 assigned $r_1=0.02281750027$ to $r=0$ (bias `0.00450310`), misidentifying VGF's max error as outer vs center. Exact even-Chebyshev & independent Sine-basis BOTH give $\rho(0)=4.13282526$, $\Phi(0)=-6.98423863$. `B13`: 100-step ITE fails its own `1e-9 / 1e-3` gate at step 90 (`96^3`: $dE=8.51e-07$, virial `+1.352e-03`). | Repair origin interpolation using even Chebyshev evaluation; relax 3D initial states via true discrete energy minimization (Sobolev PGD / annealed symmetric Strang) until virial, $\Delta E$, and discrete GPP residual genuinely converge (and check onset sensitivity). |
| **Track B-Main (`L2`)** | `B16` | Contact scaling predicts $\sqrt{1.245}=1.11580$ (exact GPP scaling `1.11619`) vs `0.33859375/0.2961=1.14351` (`2.42%` gap); `0.2961` was $64^3$ (not $96^3$); `1.55971` static VGF was $96^3$ (not $160^3$). | Either run matched-grid `HE(I_cube)` vs `HE(Madelung)` vs `VGF` dynamical controls OR withdraw 100% causal attribution and purge all mixed-grid comparisons. |
| **Track B-Wild (`L3`)** | `W7` | Round-5 narrow-band estimator assigns `99.998781%` to a detuned `1.03 m_a` wave; live $\alpha_{\rm bar}=36$ 96-ppw interior carrier bin is `-0.0953%` vs narrow `+3.449%`! | Must use phase-referenced lock-in + multi-window phase stability (rejecting `1.03 m_a` to `< 0.01%`) OR strictly reframe claims as narrow-band net transmission (no coherent-carrier claims). |
| **Track B-Wild (`L3`)** | `W8 / W10` | `W8`: 48-ppw $\omega_c=0, E_0=0.8$ jumps `+496.35%` (`CFL=0.25`) to `-6.38%` (`CFL=0.125`); Round-5 omitted advected fluid-energy & momentum boundary fluxes. `W10`: halving CFL drops 48-ppw `sc_kg_mobile` unblocking ratio `12228.48x -> 5464.51x` (`-55.31%`). | Include exact advected fluid-energy & momentum boundary fluxes; resolve weak-field temporal stability or withdraw quantitative unmagnetized energy/enhancement-factor claims. |
| **Track B-Wild (`L3`)** | `W11` | Factorial drive-vs-sponge overlaps: `0.00%`, `68.09%`, `97.84%`, `99.67%` (up to `99.67%` of $D^2$ inside switched sponge!). | Clean wall test MUST achieve strictly **`0.00%`** drive overlap with any switched absorbing region and preserve identical interior evolution across the entire driven support. |

---

## 1. Suite 1 — Paper A-I Adversarial Reference Results

### 1.1 `A9 / A18`: Exact Codex Thin-Annuli Counterexample & Sharp Boundary of Theorems 3A–3B

For Codex's A18 profile ($\rho_*=1, r_n=2^{-n}, h_n=r_n e^{-4^n}, I(r)=1+\sum_{n=2}^\infty \frac{r_n}{h_n}\mathbf{1}_{[r_n,r_n+h_n]}(r)$), we independently verify $\int_0^1 I(r)\,dr = 1.500000 < \infty$, aligned flux $D_I = 9.5203581959 < \infty$, smooth outer limb $I(1^-)=1$, and Eq. (13) prediction $g_{\rm Eq.(13)} = -0.2109566324 \in (-1/4, 0)$. Evaluating the exact 60-digit elliptic-kernel lensed integrals at $u_n = 2^{-n}$ gives:

| $n$ | $u_n = 2^{-n}$ | Resonant Annulus $F_n(u_n)$ | Total Flux $F(u_n)$ | $\bar{x}(u_n)/u_n$ | Exact $g(u_n)$ | $g(u_n) - g_{\rm Eq.(13)}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | `0.250000` | `9.5858` | `17.1058` | `4.621478e-01` | **`-0.53785219`** | `-0.32689556` |
| 3 | `0.125000` | `16.7757` | `25.7860` | `3.106501e-01` | **`-0.68934986`** | `-0.47839323` |
| 4 | `0.062500` | `32.3857` | `42.0259` | `1.910583e-01` | **`-0.80894172`** | `-0.59798509` |
| 5 | `0.031250` | `64.1926` | `74.1241` | `1.083491e-01` | **`-0.89165089`** | `-0.68069426` |
| 6 | `0.015625` | `128.0962` | `138.1679` | `5.812031e-02` | **`-0.94187969`** | `-0.73092306` |
| 7 | `0.007812` | `256.0481` | `266.1885` | `3.016449e-02` | **`-0.96983551`** | `-0.75887888` |
| 8 | `0.003906` | `512.0241` | `522.1985` | `1.537512e-02` | **`-0.98462488`** | `-0.77366825` |

#### Borderline Power-Law Family $I_\gamma(r) = r^{-\gamma}$ on $(0, 1]$ ($R_{\rm occ} = 0$, Strict Transparency)

By exact 2D scaling of the potential $\Delta_{\vec{u}}|\vec{u}+\vec{s}| = |\vec{u}+\vec{s}|^{-1}$, for **all** $\gamma \in [1, 2)$ (which satisfy Round-6's stated $I \in L^1(r\,dr)$ hypothesis!), $\lim_{{u_0\to 0^+}} g(u_0; r^{{-\gamma}}) = \frac{{3}}{{2(3-\gamma)}} - 1 = \frac{{2\gamma-3}}{{2(3-\gamma)}}$. Consequently, for **every** $\gamma \in (3/2, 2)$, strict transparency ($R_{\rm occ}=0$) produces **strictly positive** central polarity ($g(0^+) > 0$), refuting both Eq. (13) and the negative-polarity sign claim under $L^1(r\,dr)$ alone:

| $\gamma$ | $D_I < \infty$? | $g(10^{-3})$ | $g(10^{-4})$ | $g(10^{-5})$ | Exact Analytic Limit | Regime |
|---:|:---:|---:|---:|---:|---:|---|
| `0.00` | `YES` | `-0.1999999` | `-0.2000000` | `-0.2000000` | **`-0.2000000`** | `L^p(dr)_p>1_EQ13_HOLDS` |
| `0.25` | `YES` | `-0.2078412` | `-0.2080841` | `-0.2081272` | **`-0.2081365`** | `L^p(dr)_p>1_EQ13_HOLDS` |
| `0.50` | `YES` | `-0.2159467` | `-0.2176517` | `-0.2181844` | **`-0.2184297`** | `L^p(dr)_p>1_EQ13_HOLDS` |
| `0.75` | `YES` | `-0.2180319` | `-0.2245125` | `-0.2278466` | **`-0.2318420`** | `L^p(dr)_p>1_EQ13_HOLDS` |
| `0.90` | `YES` | `-0.2092242` | `-0.2194529` | `-0.2258155` | **`-0.2420197`** | `L^p(dr)_p>1_EQ13_HOLDS` |
| `1.00` | `NO` | `-0.1956601` | `-0.2072719` | `-0.2147949` | **`-0.2500000`** | `BORDERLINE_LOG_DIV` |
| `1.25` | `NO` | `-0.1250366` | `-0.1333909` | `-0.1376947` | **`-0.1428571`** | `D_I_INF_EQ13_FAILS` |
| `1.50` | `NO` | `+0.0040645` | `+0.0012741` | `+0.0004018` | **`+0.0000000`** | `ZERO_POLARITY_FLIP` |
| `1.75` | `NO` | `+0.2006005` | `+0.2001067` | `+0.2000190` | **`+0.2000000`** | `POSITIVE_POLARITY_VIOLATION` |
| `1.90` | `NO` | `+0.3637472` | `+0.3636503` | `+0.3636381` | **`+0.3636364`** | `POSITIVE_POLARITY_VIOLATION` |

#### Bounded $I \in L^\infty$ Profiles & Theorem 3B Grazing Boundary-Layer Exponent Check

| Profile / Limb Test | Numerical Value | Analytic Reference | Discrepancy / Empirical $u_0$ Exponent |
|---|---:|---:|---:|
| `L_inf_step_core_1+5*1_[0,0.1]` ($u_0=10^{-4}$) | `-0.2153075355` | `-0.2152713614` | `|err| = 3.62e-05` |
| `L_inf_gaussian_exp(-10r^2)` ($u_0=10^{-4}$) | `-0.2410665413` | `-0.2410665600` | `|err| = 1.87e-08` |
| `L_inf_linear_LD_Gamma0.5` ($u_0=10^{-4}$) | `-0.2057882933` | `-0.2057884057` | `|err| = 1.12e-07` |
| Thm 3B grazing $I(r)=(1-r)^{0.5}$ | `dg(1e-3)=7.0564e-04` | `dg(1e-4)=2.2330e-04` | `u0-exp = 0.4997` (pred `0.5`) |
| Thm 3B grazing $I(r)=(1-r)^{1.0}$ | `dg(1e-3)=2.1117e-05` | `dg(1e-4)=2.1131e-06` | `u0-exp = 0.9997` (pred `1.0`) |
| Thm 3B grazing $I(r)=(1-r)^{2.0}$ | `dg(1e-3)=1.9085e-08` | `dg(1e-4)=1.9097e-10` | `u0-exp = 1.9997` (pred `2.0`) |

### 1.2 `A10`: Round-6 `96x360` Spline Quadrature Discrepancy & Adversarial Hunt

- **10,000-point seeded replay (`seed=20261231`, `u=12` clipped points = `1142`):**
  - Against GL64 (what Round 6 actually executed): `max |dA| = 2.6418194e-06`, `max |dg| = 6.7240043e-07`.
  - Against GL256 (what Round 6 advertised): **`max |dA| = 2.6860449e-06`**, `max |dg| = 6.7240043e-07` at `rho=0.0600, z=1.0000007859413187`.
  - Independent analytical-primitive angular quadrature cross-check at worst seeded point: `A_prim512 = 21.24597935929601`, `A_prim1024 = 21.24597935929600` (`|512-1024| = 1.42e-14`), giving `|dA| = 2.6860410e-06`.
- **Independent knot-midpoint adversarial hunt:** worst `|dA| = 2.919111e-06` at `(rho=0.06, z=0.01655937)`; worst `|dg| = 1.003554e-06` at `(rho=0.06, z=150.22300287)`.

| Probe | $\rho_*$ | $z$ | Exact $A_{\rm prim512}$ | $|\Delta A|$ | $|\Delta g|$ |
|---|---:|---:|---:|---:|---:|
| `Codex_R4_worst_seeded` | `0.06` | `1.000000785941` | `21.24597935929601` | `2.6860410e-06` | `1.1980899e-07` |
| `Codex_R4_adv_A` | `0.06` | `0.012690423160` | `33.34698967204609` | `3.1635465e-06` | `4.4046916e-08` |
| `Codex_R4_adv_g` | `0.06` | `152.821584010000` | `1.00027007048682` | `6.2554986e-07` | `1.0722694e-06` |
| `Codex_R3_limb_repaired` | `0.06` | `0.999998000000` | `21.24640689706261` | `1.3157712e-06` | `6.8546172e-08` |

### 1.3 `A11 & A4`: 48,001-Node Open-Domain Dense-Grid Reference Targets (All 8 Radii) & A4 Endpoint Glitch

Independent analytical-primitive angular FSPL optimized directly on BOTH 12,001-node and 48,001-node dense grids (`u in [0, 3]` with exact `u=0` and exact analytical `g_FS(rho, rho) = 0`):

| $\rho_*$ | $f_{L,\min}$ | Exact $f_{L,\max}$ (2% dip) | 48k Anchored Min | $f_L$ (Anch) | 48k Subint. Min | $f_L$ (Subint) | 12k Anchored Min |
|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.25` | `0.28100868` | `0.91516333618` | **`0.50347590551`** | `0.28100868365` | **`0.72658958980`** | `0.28100868365` | `0.50347597530` |
| `0.50` | `0.31063391` | `0.86110515290` | **`0.56167264673`** | `0.31063390626` | **`0.88433018388`** | `0.31063390626` | `0.56167267912` |
| `0.80` | `0.34284767` | `0.82867116134` | **`0.61847959332`** | `0.34284766909` | **`0.99165372733`** | `0.34284766909` | `0.61847961219` |
| `1.00` | `0.36180340` | `0.82033413669` | **`0.64687383872`** | `0.36180339888` | **`1.03502399408`** | `0.36180339888` | `0.64687385343` |
| `1.50` | `0.40000000` | `0.82310555741` | **`0.67870716386`** | `0.40000000000` | **`1.08086523795`** | `0.42981996796` | `0.67870717352` |
| `2.00` | `0.42677670` | `0.83838960148` | **`0.63971904187`** | `0.42677669530` | **`1.04033371280`** | `0.50372129315` | `0.63971904840` |
| `3.00` | `0.45801257` | `0.86624974187` | **`0.20162613395`** | `0.53804819489` | **`0.37389217763`** | `0.47758582362` | `0.20162613868` |
| `4.00` | `0.47360680` | `0.84618269975` | **`0.01793158181`** | `0.63218585873` | **`0.02798830141`** | `0.62602320032` | `0.01793158192` |

- **Codex $\rho_*=0.25, f_L=0.28105$ check:** `g0=4.80116895e-05`, `dip=99.9922%`, 12k anchored=`0.50356608654`, 48k anchored=`0.50356601676`.
- **A4 Endpoint Integration Bug Reproduction (`u = 3 + 1e-11`, `edges` stopping at `1e-8`):** buggy `g_FS = 0.00102788` vs exact `g_FS(3 + 1e-11) = 1.6745e-11` and exact analytical `g_FS(3.0, 3.0) = 0.00e+00`. Injecting that single glitch corrupts $\rho_*=3.0$ residuals to anchored=`0.21073227` (A4 archived: `0.21073227`) and subinterval=`0.39192390` (A4 archived: `0.39192390`).

### 1.4 Extra Codex Round-4 Checks (`A19`, `A20`, `A8` Global Factorization, `A7` L83)

- **`A19`:** $\bar{\kappa}(2)=0.2500$, $\mathcal{N}(2)=-0.71111111<0$, yet redefined $\kappa(2)-\bar{\kappa}(2)=+0.7500>0$.
- **`A20`:** Plummer $m(r)=r^2/(r^2+1/4)$ at $u=0.2$ has 3 signed images `[1.0, -0.731662479, -0.068337521]`; local radial Hessian perturbation `0.002` at branch 2 shifts $|\mu_2|$ from `2.501171` to `2.504596` while leaving branch 1 untouched.
- **`A8` Global $P(q)$ Factorization:** max identity error across 500 random shells ($\delta\in(0,2)$) = `1.17e-14`, `min P(q)/xi^4 = 1.596e-01 > 0`.
- **`A7` Line 83 ($m=1-e^{-x}$):** $u'(20)=1.00250000$, $u'(100)=1.00010000$, true infimum = `1.0`.

---

## 2. Suite 2 — Track B-Main Adversarial Reference Results

### 2.1 `B14`: On-Support Gaussian Center Error & Exact Madelung Reduction ($64^3, 96^3, 128^3, 160^3$)

- **Exact constants:** analytic $I_{\rm cube} = 2.3800773639795532$, 3-$\eta$ Ewald $\alpha_{\rm sc} = 2.8372974794806196$ (spread `4.44e-16`), contact shift $\alpha_{\rm sc} - I_{\rm cube} = 0.4572201155010664$.
- **64³ Opposite-Corner & Identity Cross-Check:** `HE(I_cube)` err = `2.855e-13`, `HE(Madelung)` err = `2.855e-13`, `VGF` err = `8.398e-02`, FFT shift identity max err = `4.44e-16`.
- **Empirical Convergence Orders ($128^3 \to 160^3$):** $\Phi(0)$: `HE(I_cube)` $p=1.953$ vs `HE(Madelung)` $p=4.006$; $E_{\rm grav}$: `HE(I_cube)` $p=1.994$ vs `HE(Madelung)` $p=4.001$.

| Grid ($L=10$) | $\sigma=0.25$ $|\Delta\Phi(0)|$ (`I_cube`) | $\sigma=0.25$ $|\Delta\Phi(0)|$ (`Madelung`) | Center Reduction | $\sigma=0.50$ $\Delta E_{\rm grav}$ (`I_cube`) | $\sigma=0.50$ $\Delta E_{\rm grav}$ (`Madelung`) | $E_{\rm grav}$ Reduction | Inferred $c_{\rm cont}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| `64^3` | **`0.0401131598`** | **`0.0052471020`** | `7.6x` | `+9.880341e-04` | `-1.429558e-05` | `69.1x` | `0.450699` |
| `96^3` | **`0.0191327495`** | **`0.0010273669`** | `18.6x` | `+4.426590e-04` | `-2.820844e-06` | `156.9x` | `0.454325` |
| `128^3` | **`0.0110159751`** | **`0.0003240904`** | `34.0x` | `+2.496902e-04` | `-8.922044e-07` | `279.9x` | `0.455592` |
| `160^3` | **`0.0071250771`** | **`0.0001325648`** | `53.7x` | `+1.600074e-04` | `-3.653848e-07` | `437.9x` | `0.456178` |

### 2.2 `B15 & B13`: Independent Even-Chebyshev & Sine-Basis 1D GPP + 3D Ground-State Benchmarks

- **Turning point ($M=80$ even-Chebyshev):** $\mu_c = -4.5364622488$, $M_c = 3.5892055430$, $R_{\rm rms,c} = 0.6787722211$.
- **Exact $0.99\,M_c$ origin values (fixing `B15`):**
  - Even-Chebyshev ($M=80$): $\rho(0) = 4.13282526$, $\Phi(0) = -6.98423863$ (virial `+7.36e-16`).
  - Even-Chebyshev ($M=120$): **$\rho(0) = 4.13282526$, $\Phi(0) = -6.98423863$** (virial `+4.69e-14`).
  - Completely independent Sine-basis ($N=255$): $\rho(0) = 4.13282526$, $\Phi(0) = -6.98423863$.
  - A5 first-node bug (`M=90, L=2.6`, $r_1 = 0.02281750027$): $\rho(r_1) = 4.12237357$, $\Phi(r_1) = -6.97973552$ (**bias `|dPhi(0)| = 0.00450310`**!).

#### Exact 3D Spherical Potential Spatial Error Audit (Using Exact Even-Chebyshev Reference)

| Grid | `VGF` Center Err | `VGF` Max Err (Loc) | `HE(I_cube)` Max Err (Loc) | `HE(Madelung)` Center Err | `HE(Madelung)` Max Err (Loc) |
|---|---:|---:|---:|---:|---:|
| `64^3` | `4.702e-07` | `1.470e-03` (`OUTER_CORNER`) | `4.290e-02` (`CENTER`) | `3.234e-03` | `3.234e-03` (`CENTER`) |
| `96^3` | `1.574e-09` | `1.470e-03` (`OUTER_CORNER`) | `1.987e-02` (`CENTER`) | `6.345e-04` | `6.345e-04` (`CENTER`) |
| `128^3` | `1.431e-09` | `1.470e-03` (`OUTER_CORNER`) | `1.133e-02` (`CENTER`) | `2.003e-04` | `2.003e-04` (`CENTER`) |
| `160^3` | `1.424e-09` | `1.470e-03` (`OUTER_CORNER`) | `7.299e-03` (`CENTER`) | `8.195e-05` | `8.195e-05` (`CENTER`) |

#### `B13` 3D Ground-State Relaxation Replay & Exact Converged Discrete Equilibria (for Auditing `L2`)

| Grid & Kernel | Method / Step | $\rho_0$ | $E_{\rm iso}$ | Rel. $\Delta E$ | Virial Residual | Discrete PDE Residual | Passes R6 Gate (`1e-9` & `1e-3`)? |
|---|---|---:|---:|---:|---:|---:|:---:|
| `64³ HE(I_cube)` | `R6-ITE step 90` | `4.12249413` | `-3.14251240` | `3.44e-06` | `+3.003e-03` | `1.005e-02` | `FAIL` |
| `64³ HE(I_cube)` | `R6-ITE step 100` | `4.12149746` | `-3.14251591` | `1.12e-06` | `+2.995e-03` | `9.987e-03` | `FAIL` |
| `64³ HE(I_cube)` | **`Sobolev-PGD (160 st)`** | **`3.77553808`** | **`-3.14342009`** | `exact min` | **`-5.806e-03`** | **`8.091e-06`** | `CONVERGED` |
| `64³ HE(Madelung)` | `R6-ITE step 90` | `4.13105486` | `-3.16523006` | `3.72e-08` | `-8.380e-05` | `1.063e-03` | `FAIL` |
| `64³ HE(Madelung)` | `R6-ITE step 100` | `4.13089523` | `-3.16523003` | `1.23e-08` | `-8.457e-05` | `1.095e-03` | `FAIL` |
| `64³ HE(Madelung)` | **`Sobolev-PGD (160 st)`** | **`4.15258924`** | **`-3.16523261`** | `exact min` | **`+3.180e-04`** | **`1.283e-06`** | `CONVERGED` |
| `96³ HE(I_cube)` | `R6-ITE step 90` | `4.12673889` | `-3.15466648` | `8.51e-07` | `+1.352e-03` | `4.533e-03` | `FAIL` |
| `96³ HE(I_cube)` | `R6-ITE step 100` | `4.12616420` | `-3.15466734` | `2.75e-07` | `+1.348e-03` | `4.507e-03` | `FAIL` |
| `96³ HE(I_cube)` | **`Sobolev-PGD (120 st)`** | **`3.95660813`** | **`-3.15486496`** | `exact min` | **`-2.666e-03`** | **`3.739e-05`** | `CONVERGED` |
| `96³ HE(Madelung)` | `R6-ITE step 90` | `4.13054694` | `-3.16476979` | `2.13e-08` | `-2.027e-05` | `7.612e-04` | `FAIL` |
| `96³ HE(Madelung)` | `R6-ITE step 100` | `4.13034499` | `-3.16476976` | `7.41e-09` | `-2.113e-05` | `8.058e-04` | `FAIL` |
| `96³ HE(Madelung)` | **`Sobolev-PGD (120 st)`** | **`4.13664613`** | **`-3.16477004`** | `exact min` | **`+6.170e-05`** | **`1.122e-06`** | `CONVERGED` |

> **Critical `B13` Red-Team Finding (Discrete Contact Virial Obstruction):** At the TRUE converged discrete 3D equilibrium (`Sobolev-PGD`, `pde_res ~ 1e-5`), `HE(I_cube)` suffers BOTH a severe central-density shift (`96^3`: `4.1328 -> 3.9566`, `-4.26%`; `64^3`: `4.1328 -> 3.7755`, `-8.65%`) AND an irreducible continuum-virial offset $2\delta g_{\rm disc} E_{\rm int}/E_{\rm kin} \approx -2.67\times 10^{{-3}}$ (`96^3`) / $-5.81\times 10^{{-3}}$ (`64^3`) — meaning `96^3 HE(I_cube)` can **NEVER** satisfy the `< 1e-3` continuum virial gate no matter how many steps are run! Switching to Madelung `HE(alpha_sc)` eliminates this obstruction completely (`96^3`: $\rho_0=4.1366$ within `+0.09%`, virial `+6.17e-5`, `pde_res = 1.12e-6`)!

### 2.3 `B16`: Causal Attribution & Mixed-Grid Provenance Audit

- **96³ Contact Shift:** $\delta g_{\rm disc} = 0.004961$ ($160^3$: `0.001786`), exact continuum GPP $M_c$ scaling ratio $(1-\delta g)^{-1/2} = 1.002490$, stability-margin widening = `1.24588`, giving $\sqrt{\text{margin}} = 1.11619$ (A4 quoted $\sqrt{1.245} = 1.11580$).
- **Observed Mixed-Grid Ratio:** `0.33859375 / 0.2961 = 1.14351` (**`2.42%`** mismatch against `1.11580`, **`2.39%`** against exact `1.11620`).
- **Actual Matched $96^3$ VGF Bracket `[0.2787, 0.3134]`:** spans HE/VGF ratio `[1.0804, 1.2149]` — too wide to distinguish `1.116` from `1.144` without matched-grid dynamical controls.

---

## 3. Suite 3 — Track B-Wild Adversarial Reference Results

### 3.1 `W7`: Detuned `1.03 m_a` False Positive & Phase-Referenced Coherent Lock-In Detector

| Synthetic / Live Signal | Round-5 Narrow Band `[0.95, 1.05]` | Exact Carrier Bin (`1.00 m_a`) | Phase-Referenced Lock-In Coherent % | 4-Window Phase Stability $R_4$ |
|---|---:|---:|---:|---:|
| `pure_carrier_1.00ma` | **`100.000000%`** | `+66.664935%` | **`+100.000000%`** | `1.0000` |
| `codex_detuned_1.03ma` | **`99.998781%`** | `+0.000477%` | **`+0.000716%`** | `0.9393` |
| `mild_detuned_1.005ma` | **`99.999915%`** | `+34.689004%` | **`+52.034858%`** | `0.3871` |
| `phase_jumping_1.00ma` | **`80.759885%`** | `+7.610663%` | **`+11.416289%`** | `0.5263` |
| `broadband_gaussian_noise` | **`0.076594%`** | `+0.001608%` | **`+0.002412%`** | `0.4339` |
| `LIVE alpha=36 96ppw 22.5lam_interior` | `+3.4492%` | **`-0.0953%`** | `-0.1429%` | `0.4014` |
| `LIVE alpha=36 96ppw 24.5lam_exit` | `+14.7251%` | **`+0.6779%`** | `+1.0169%` | `0.2974` |
| `LIVE alpha=36 96ppw 44.0lam_vacuum` | `+2.8784%` | **`+0.2601%`** | `+0.3901%` | `0.9214` |

### 3.2 `W8 & W10`: Weak-Field CFL Instability, Advected Fluid Boundary Fluxes & Unified CFL Audit

| Experiment (`unforced_mobile`, $\alpha_{\rm bar}=8$, 40 cyc) | `CFL` | Signed $E$ Residual (Old / Omitted Flux) | Signed $E$ Residual (Complete) | Signed $P_x$ Residual (Complete) |
|---|---:|---:|---:|---:|
| `48 ppw, wc=0, E0=0.8` | `0.2500` | **`+496.3485%`** | `+496.3492%` | `+72.1544%` |
| `48 ppw, wc=0, E0=0.8` | `0.1250` | **`-6.3824%`** | `-6.3812%` | `-0.4033%` |
| `48 ppw, wc=0, E0=0.8` | `0.0625` | **`-8.6032%`** | `-8.6016%` | `-0.2885%` |
| `48 ppw, wc=1000, E0=3.0` | `0.2500` | `-0.07087%` | `-0.07087%` | `-0.38532%` |

#### Exact Advected Fluid Boundary Flux Verification (Smooth Transmissive Slab $\alpha_{\rm bar}=1.0, E_0=0.4$, $x_R = 28.0\,\lambda$ Inside Active Plasma, 22 cyc)

| Grid / `CFL` | Advected $F_{E,\rm fl}/E_0$ | $E$ Err (Omitted) | $E$ Err (**Complete**) | Advected $F_{M_x}/P_{x,0}$ | $P_x$ Err (Omitted) | $P_x$ Err (**Complete**) |
|---|---:|---:|---:|---:|---:|---:|
| `96 ppw, CFL=0.0625` | `+0.2452%` | `-0.57199%` | **`-0.32679%`** | `+0.2105%` | `-0.06508%` | **`+0.14546%`** |
| `144 ppw, CFL=0.0625` | `+0.2456%` | `-0.45768%` | **`-0.21205%`** | `+0.2109%` | `-0.13364%` | **`+0.07731%`** |

*(Without advected boundary fluxes, $E$ residual stalls at $-F_{E,\rm fl}/E_0 = -0.246\%$ and $P_x$ residual drifts past zero toward $-F_{M_x}/P_{x,0} = -0.211\%$; including exact Rusanov $F_{E,\rm fl}$ and $F_{M_x}$ drives BOTH monotonically toward $0\%$!)*

- **`W10` Unified `sc_kg_mobile` CFL Sensitivity (`48 ppw, alpha=16, 140 cyc`):**
  - `CFL=0.250`: $\eta_O(0)=0.001450\%$, $\eta_O(1000)=17.725573\%$, ratio = **`12228.48x`** ($E_{\rm err}(0)=-66.23\%$).
  - `CFL=0.125`: $\eta_O(0)=0.003712\%$, $\eta_O(1000)=20.286734\%$, ratio = **`5464.51x`** (**`-55.31%`** drop on halving CFL!).

### 3.3 `W11`: Exact Drive-vs-Sponge Overlap Audit (All 4 Factorial Cells)

| Density Origin | Source Taper | Continuous $\int_0^{8\lambda} D^2 dx / \int D^2 dx$ | Discrete `128 ppw` Overlap | $\sigma_E$-Weighted Overlap | Passes Clean `0.00%` Wall Gate? |
|---|---|---:|---:|---:|:---:|
| `11*lam` | `tapered` | **`0.00%`** | `0.00%` | `0.00%` | `PASS` |
| `11*lam` | `untapered` | **`68.09%`** | `68.06%` | `17.05%` | `FAIL` |
| `0` | `tapered` | **`97.84%`** | `97.83%` | `32.50%` | `FAIL` |
| `0` | `untapered` | **`99.67%`** | `99.67%` | `73.66%` | `FAIL` |

---

## 4. Phase-2 Live Audit Readiness

This harness is fully armed inside `d:\AIForMath\projects\astro-new-physics\synthesis\legacy_round7_redteam\`. Upon completion of `L1`, `L2`, and `L3`, Seat L4 can execute an immediate Phase-2 live confrontation checking every numerical table, theorem hypothesis, Poisson error claim, ground-state convergence receipt, lock-in detector output, advected boundary flux term, and wall-overlap percentage directly against the frozen reference targets certified above.
