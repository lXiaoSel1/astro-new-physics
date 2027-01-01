"""
Step 2b: Exact Two-Domain First-Order Chebyshev Collocation split at the sonic point y_*!
  - Domain I  (Subsonic interior):  r in [0, y_*],  factored by r^ell (exact even parity, 0 singularity at r=0)
  - Domain II (Supersonic exterior): u = ln(r / y_*) in [0, ln(R_max / y_*)] (constant-coefficient O(1) advection!)

5 First-Order / Algebraic Variables (strictly linear in lambda: A x = lambda B x):
  Domain I:  (sigma_t, v_t, chi_t, phi_t, psi_t) where f = r^ell * f_t and chi_t' = v_t, phi_t' = psi_t
  Domain II: (sigma, vr, chi, phi, psi)         where d/dr = (1/r) d/du, chi' = vr, phi' = psi

Exact Sonic-Point Interface at r = y_* (u = 0):
  - Continuity Eq collocated AT r = y_* on Domain I -> exact sonic regularity condition!
  - Algebraic Momentum Eq collocated at ALL nodes of Domain I and Domain II!
  - Outgoing IVP matching into Domain II: chi_II(y_*)=chi_I(y_*), vr_II(y_*)=vr_I(y_*)!
  - Elliptic Poisson matching across y_*: phi_II(y_*)=phi_I(y_*), psi_I(y_*)=psi_II(y_*)!
  - Outer BC at r = R_max: exact linear-in-lambda multipole Poisson Robin BC!
"""
import json
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy.linalg import eig

from step2_spectral_pencil import build_background_on_grid, cheb_diff, cheb_tail_ratio, eigen_condition_number

OUT_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe2_F1_larson_penston")


def assemble_twodomain_pencil(prof, ell, N1, N2, R_max=150.0):
    """
    Assemble clean 2-domain first-order generalized eigenvalue pencil A x = lambda B x.
    Total dimension: 5*(N1+1) + 5*(N2+1).
    """
    gamma = prof["gamma"]
    y_star = float(prof["y_star"])

    # Domain I: r in [0, y_*], j=0 is r=0, j=N1 is r=y_*
    xi1, Dxi1 = cheb_diff(N1)
    xi1 = xi1[::-1]
    Dxi1 = Dxi1[::-1, ::-1]
    r1 = 0.5 * y_star * (1.0 + xi1)
    Dr1 = (2.0 / y_star) * Dxi1
    n1 = N1 + 1
    bg1 = build_background_on_grid(prof, r1)

    # Domain II: u = ln(r / y_*) in [0, U_max], j=0 is u=0 (r=y_*), j=N2 is u=U_max (r=R_max)
    U_max = float(np.log(R_max / y_star))
    xi2, Dxi2 = cheb_diff(N2)
    xi2 = xi2[::-1]
    Dxi2 = Dxi2[::-1, ::-1]
    u2 = 0.5 * U_max * (1.0 + xi2)
    r2 = y_star * np.exp(u2)
    Du2 = (2.0 / U_max) * Dxi2
    Dr2 = np.diag(1.0 / r2) @ Du2  # d/dr = (1/r) d/du
    n2 = N2 + 1
    bg2 = build_background_on_grid(prof, r2)

    # Variable layout:
    # Domain I (0 .. 5*n1 - 1):
    #   0: sigma_t (0..n1-1)
    #   1: v_t     (n1..2*n1-1)   where v_t = chi_t'
    #   2: chi_t   (2*n1..3*n1-1)
    #   3: phi_t   (3*n1..4*n1-1)
    #   4: psi_t   (4*n1..5*n1-1) where psi_t = phi_t'
    # Domain II (5*n1 .. 5*n1 + 5*n2 - 1):
    #   0: sigma   (off..off+n2-1)
    #   1: vr      (off+n2..off+2*n2-1) where vr = chi'
    #   2: chi     (off+2*n2..off+3*n2-1)
    #   3: phi     (off+3*n2..off+4*n2-1)
    #   4: psi     (off+4*n2..off+5*n2-1) where psi = phi'
    off = 5 * n1
    dim = 5 * n1 + 5 * n2
    A = np.zeros((dim, dim), dtype=np.float64)
    B = np.zeros((dim, dim), dtype=np.float64)

    # Slices
    s1 = slice(0, n1)
    v1 = slice(n1, 2 * n1)
    c1 = slice(2 * n1, 3 * n1)
    p1 = slice(3 * n1, 4 * n1)
    q1 = slice(4 * n1, 5 * n1)

    s2 = slice(off, off + n2)
    v2 = slice(off + n2, off + 2 * n2)
    c2s = slice(off + 2 * n2, off + 3 * n2)
    p2 = slice(off + 3 * n2, off + 4 * n2)
    q2 = slice(off + 4 * n2, off + 5 * n2)

    # ==========================================================
    # DOMAIN I EQUATIONS (r in [0, y_*], factored by r^ell)
    # Note: for f = r^ell * f_t:
    #   f' = r^ell * (f_t' + (ell/r) f_t)
    #   Delta_ell(f)/r^ell = f_t'' + (2*ell + 2)/r * f_t' = v_t' + (2*ell + 2)/r * v_t
    #   At r = 0 (even f_t): v_t(0) = 0, so v_t/r -> v_t'(0), hence Delta_ell(f)/r^ell |_{r=0} = (2*ell + 3) * v_t'(0)!
    # ==========================================================
    w1 = bg1["w"]
    R1 = bg1["R"]
    qr1 = bg1["q"]  # R'/R
    cs2_1 = bg1["c2"]
    wor1 = bg1["w_over_r"]  # w/r (smooth at 0!)
    qor1 = bg1["q_over_r"]  # (R'/R)/r (smooth at 0!)

    # Block 0 (rows 0..n1-1): Continuity on Domain I
    #   w*(sigma_t' + (ell/r)*sigma_t) + [v_t' + ((2*ell+2)/r)*v_t] + q*(v_t + (ell/r)*chi_t) = -lambda * sigma_t
    #   => A x = lambda B x with B = I on sigma_t, A = -(LHS)!
    #   At r = 0 (j=0): v_t(0) = 0, sigma_t'(0)=0, so Continuity at r=0 is:
    #     (ell * w_over_r[0]) * sigma_t(0) + (2*ell + 3) * v_t'(0) + ell * q_over_r[0] * chi_t(0) = -lambda * sigma_t(0)
    #   Collocate at ALL j = 0..N1 (INCLUDING r=0 AND r=y_*!).
    # Row 0 (r=0):
    A[0, 0] = -ell * wor1[0]
    A[0, v1] = -(2.0 * ell + 3.0) * Dr1[0, :]
    A[0, 2 * n1 + 0] = -ell * qor1[0]
    B[0, 0] = 1.0
    # Rows 1..N1 (r > 0, including r = y_* at j=N1!):
    for j in range(1, n1):
        A[j, s1] = -w1[j] * Dr1[j, :]
        A[j, j] -= ell * wor1[j]
        A[j, v1] = -Dr1[j, :]
        A[j, n1 + j] -= (2.0 * ell + 2.0) / r1[j] + qr1[j]
        A[j, 2 * n1 + j] = -ell * qor1[j]
        B[j, j] = 1.0

    # Block 1 (rows n1..2*n1-1): Momentum (algebraic in sigma_t, holds at ALL j=0..N1!)
    #   (2*gamma - 3 + ell*w/r)*chi_t + w*v_t + c^2*sigma_t + phi_t = -lambda * chi_t
    for j in range(n1):
        row = n1 + j
        A[row, j] = -cs2_1[j]
        A[row, n1 + j] = -w1[j]
        A[row, 2 * n1 + j] = -(2.0 * gamma - 3.0 + ell * wor1[j])
        A[row, 3 * n1 + j] = -1.0
        B[row, 2 * n1 + j] = 1.0

    # Block 2 (rows 2*n1..3*n1-1): First-order definition chi_t' - v_t = 0
    #   j = 0 (r=0): BC v_t(0) = 0 (exact even regularity chi_t'(0) = 0!)
    #   j = 1..N1:   chi_t'(r_j) - v_t(r_j) = 0
    A[2 * n1, n1 + 0] = 1.0  # v_t(0) = 0
    for j in range(1, n1):
        row = 2 * n1 + j
        A[row, c1] = Dr1[j, :]
        A[row, n1 + j] = -1.0

    # Block 3 (rows 3*n1..4*n1-1): First-order definition phi_t' - psi_t = 0
    #   j = 0 (r=0): BC psi_t(0) = 0 (exact even regularity phi_t'(0) = 0!)
    #   j = 1..N1:   phi_t'(r_j) - psi_t(r_j) = 0
    A[3 * n1, 4 * n1 + 0] = 1.0  # psi_t(0) = 0
    for j in range(1, n1):
        row = 3 * n1 + j
        A[row, p1] = Dr1[j, :]
        A[row, 4 * n1 + j] = -1.0

    # Block 4 (rows 4*n1..5*n1-1): Poisson on Domain I
    #   psi_t' + (2*ell+2)/r * psi_t - R * sigma_t = 0
    #   j = 0 (r=0): (2*ell+3)*psi_t'(0) - R(0)*sigma_t(0) = 0
    #   j = 1..N1-1: interior Poisson
    #   j = N1 (r=y_*): Interface matching psi_I(y_*) = psi_II(y_*)!
    #     Recall phi = r^ell * phi_t => psi = phi' = r^ell * psi_t + ell * r^(ell-1) * phi_t
    A[4 * n1, q1] = (2.0 * ell + 3.0) * Dr1[0, :]
    A[4 * n1, 0] = -R1[0]
    for j in range(1, n1 - 1):
        row = 4 * n1 + j
        A[row, q1] = Dr1[j, :]
        A[row, 4 * n1 + j] += (2.0 * ell + 2.0) / r1[j]
        A[row, j] = -R1[j]
    # Interface j = N1: y_*^ell * psi_t(y_*) + ell * y_*^(ell-1) * phi_t(y_*) - psi_II(y_*) = 0
    row_psi_match = 4 * n1 + (n1 - 1)
    ys_l = y_star ** ell
    ys_lm1 = y_star ** (ell - 1)
    A[row_psi_match, 4 * n1 + (n1 - 1)] = ys_l
    A[row_psi_match, 3 * n1 + (n1 - 1)] = ell * ys_lm1
    A[row_psi_match, off + 4 * n2 + 0] = -1.0

    # ==========================================================
    # DOMAIN II EQUATIONS (u = ln(r/y_*) in [0, U_max], unfactored!)
    # ==========================================================
    w2 = bg2["w"]
    R2 = bg2["R"]
    qr2 = bg2["q"]
    cs2_2 = bg2["c2"]

    # Block II.0 (rows off..off+n2-1): Continuity on Domain II
    #   j = 0 (r=y_*): Outgoing matching vr_II(y_*) = vr_I(y_*)
    #     vr_I(y_*) = y_*^ell * v_t(y_*) + ell * y_*^(ell-1) * chi_t(y_*)
    #   j = 1..N2 (r > y_*, INCLUDING r = R_max!):
    #     w*sigma' + vr' + (q + 2/r)*vr - ell*(ell+1)/r^2 * chi = -lambda * sigma
    A[off, off + n2 + 0] = 1.0
    A[off, n1 + (n1 - 1)] = -ys_l
    A[off, 2 * n1 + (n1 - 1)] = -ell * ys_lm1
    for j in range(1, n2):
        row = off + j
        A[row, s2] = -w2[j] * Dr2[j, :]
        A[row, v2] = -Dr2[j, :]
        A[row, off + n2 + j] -= qr2[j] + 2.0 / r2[j]
        A[row, off + 2 * n2 + j] = (ell * (ell + 1.0)) / (r2[j] * r2[j])
        B[row, off + j] = 1.0

    # Block II.1 (rows off+n2..off+2*n2-1): Algebraic Momentum on Domain II (ALL j=0..N2!)
    #   (2*gamma - 3)*chi + w*vr + c^2*sigma + phi = -lambda * chi
    #   (At j=0, combined with chi_II=chi_I, vr_II=vr_I, phi_II=phi_I, this AUTOMATICALLY enforces sigma_II(y_*)=sigma_I(y_*)!)
    for j in range(n2):
        row = off + n2 + j
        A[row, off + j] = -cs2_2[j]
        A[row, off + n2 + j] = -w2[j]
        A[row, off + 2 * n2 + j] = -(2.0 * gamma - 3.0)
        A[row, off + 3 * n2 + j] = -1.0
        B[row, off + 2 * n2 + j] = 1.0

    # Block II.2 (rows off+2*n2..off+3*n2-1): chi' - vr = 0
    #   j = 0 (r=y_*): Outgoing matching chi_II(y_*) = y_*^ell * chi_t(y_*)
    #   j = 1..N2:     chi' - vr = 0
    A[off + 2 * n2, off + 2 * n2 + 0] = 1.0
    A[off + 2 * n2, 2 * n1 + (n1 - 1)] = -ys_l
    for j in range(1, n2):
        row = off + 2 * n2 + j
        A[row, c2s] = Dr2[j, :]
        A[row, off + n2 + j] = -1.0

    # Block II.3 (rows off+3*n2..off+4*n2-1): phi' - psi = 0
    #   j = 0 (r=y_*): Elliptic matching phi_II(y_*) = y_*^ell * phi_t(y_*)
    #   j = 1..N2:     phi' - psi = 0
    A[off + 3 * n2, off + 3 * n2 + 0] = 1.0
    A[off + 3 * n2, 3 * n1 + (n1 - 1)] = -ys_l
    for j in range(1, n2):
        row = off + 3 * n2 + j
        A[row, p2] = Dr2[j, :]
        A[row, off + 4 * n2 + j] = -1.0

    # Block II.4 (rows off+4*n2..off+5*n2-1): Poisson on Domain II
    #   j = 0..N2-1: psi' + (2/r)*psi - ell*(ell+1)/r^2 * phi - R * sigma = 0
    #   j = N2 (r=R_max): Exact linear-in-lambda multipole Robin BC!
    #     [(2-gamma)*(ell-2) + 2 + lambda] * (R_max * psi(R_max) + (ell+1)*phi(R_max))
    #       + (2-gamma) * R_max^2 * R(R_max) * sigma(R_max) = 0
    for j in range(n2 - 1):
        row = off + 4 * n2 + j
        A[row, q2] = Dr2[j, :]
        A[row, off + 4 * n2 + j] += 2.0 / r2[j]
        A[row, off + 3 * n2 + j] = -(ell * (ell + 1.0)) / (r2[j] * r2[j])
        A[row, off + j] = -R2[j]

    row_bc = off + 5 * n2 - 1
    r_end = r2[-1]
    alpha_bc = (2.0 - gamma) * (ell - 2.0) + 2.0
    # -alpha_bc*(r_end*psi + (ell+1)*phi) - (2-gamma)*r_end^2*R_end*sigma = lambda*(r_end*psi + (ell+1)*phi)
    A[row_bc, off + 4 * n2 + (n2 - 1)] = -alpha_bc * r_end
    A[row_bc, off + 3 * n2 + (n2 - 1)] = -alpha_bc * (ell + 1.0)
    A[row_bc, off + (n2 - 1)] = -(2.0 - gamma) * (r_end ** 2) * R2[-1]
    B[row_bc, off + 4 * n2 + (n2 - 1)] = r_end
    B[row_bc, off + 3 * n2 + (n2 - 1)] = ell + 1.0

    return A, B, r1, r2, bg1, bg2


def solve_clean(A, B):
    vals, vl, vr = eig(A, B, left=True, right=True)
    ok = np.isfinite(vals) & (np.abs(vals) < 1e3)
    return vals[ok], vl[:, ok], vr[:, ok]


def main():
    bg_data = json.loads((OUT_DIR / "lp_backgrounds_exact.json").read_text(encoding="utf-8"))
    profiles = bg_data["profiles"]
    out = {
        "computed_utc": datetime.now(timezone.utc).isoformat(),
        "method": "Two-domain first-order Chebyshev (Domain I [0, y_*], Domain II log-r [y_*, R_max])",
        "check1_l1": {},
        "check2_l2_l3": {},
        "check3_rhp_audit": {},
    }

    print("=" * 100)
    print("TWO-DOMAIN CHECK 1: EXACT l=1 GAUGE MODES (trans = 2 - gamma, boost = 1 - gamma)")
    print("=" * 100)
    for gkey in ["1.00", "1.05", "1.09", "1.15"]:
        prof = profiles[gkey]
        g = prof["gamma"]
        ex_t, ex_b = 2.0 - g, 1.0 - g
        out["check1_l1"][gkey] = {}
        for N in [24, 32, 48, 64]:
            A, B, r1, r2, bg1, bg2 = assemble_twodomain_pencil(prof, ell=1, N1=N, N2=N, R_max=200.0)
            vals, vl, vr = solve_clean(A, B)
            it = int(np.argmin(np.abs(vals - ex_t)))
            ib = int(np.argmin(np.abs(vals - ex_b)))
            rhp_pos = sorted([v for v in vals if np.real(v) > 0.05], key=lambda z: -np.real(z))
            out["check1_l1"][gkey][f"N{N}"] = {
                "bg1_res": [bg1["bg_res_cont"], bg1["bg_res_mom"]],
                "bg2_res": [bg2["bg_res_cont"], bg2["bg_res_mom"]],
                "trans": [float(np.real(vals[it])), float(np.imag(vals[it]))],
                "err_trans": float(abs(vals[it] - ex_t)),
                "boost": [float(np.real(vals[ib])), float(np.imag(vals[ib]))],
                "err_boost": float(abs(vals[ib] - ex_b)),
                "num_rhp_gt_0.05": len(rhp_pos),
                "rhp_gt_0.05": [[float(np.real(z)), float(np.imag(z))] for z in rhp_pos[:6]],
            }
            print(
                f"gamma={gkey} N={N:2d} | trans={np.real(vals[it]):+.13f} (err={abs(vals[it]-ex_t):.2e}) | "
                f"boost={np.real(vals[ib]):+.10f} (err={abs(vals[ib]-ex_b):.2e}) | #RHP(>0.05)={len(rhp_pos)}"
            )

    print("\n" + "=" * 100)
    print("TWO-DOMAIN CHECK 2: l=2 BAR MODE & CROSSING gamma_crit + l=3 CHECK (N=32, 48, 64)")
    print("=" * 100)
    curve = []
    for gkey in sorted(profiles.keys(), key=float):
        prof = profiles[gkey]
        g = prof["gamma"]
        rec = {"gamma": g, "l2": {}, "l3": {}}
        for N in [32, 48, 64]:
            A, B, r1, r2, bg1, bg2 = assemble_twodomain_pencil(prof, ell=2, N1=N, N2=N, R_max=200.0)
            vals, vl, vr = solve_clean(A, B)
            cands = sorted([v for v in vals if abs(np.imag(v)) < 5.0], key=lambda z: -np.real(z))
            top = cands[0]
            extra = {}
            if N == 64:
                idx = int(np.argmin(np.abs(vals - top)))
                kappa, eres = eigen_condition_number(vl[:, idx], vr[:, idx], A, B, top)
                n1 = N + 1
                # Chebyshev decay on Domain I (subsonic [0, y_*]) and Domain II (supersonic [y_*, R_max])!
                t1_s, _ = cheb_tail_ratio(np.real(vr[0:n1, idx]), N)
                t1_c, _ = cheb_tail_ratio(np.real(vr[2 * n1:3 * n1, idx]), N)
                t1_p, _ = cheb_tail_ratio(np.real(vr[3 * n1:4 * n1, idx]), N)
                off = 5 * n1
                t2_s, _ = cheb_tail_ratio(np.real(vr[off:off + n1, idx]), N)
                t2_c, _ = cheb_tail_ratio(np.real(vr[off + 2 * n1:off + 3 * n1, idx]), N)
                extra = {
                    "kappa_eig": kappa,
                    "eig_rel_res": eres,
                    "tail_dom1_max": max(t1_s, t1_c, t1_p),
                    "tail_dom2_max": max(t2_s, t2_c),
                }
            rec["l2"][f"N{N}"] = {
                "top6": [[float(np.real(z)), float(np.imag(z))] for z in cands[:6]],
                "num_rhp_pos": int(sum(1 for v in vals if np.real(v) > 1e-6)),
                **extra,
            }
        # R_max independence & l=3 check on key gammas
        if gkey in {"1.00", "1.05", "1.08", "1.09", "1.15"}:
            rmx = {}
            for Rm in [80.0, 200.0, 500.0]:
                A, B, *_ = assemble_twodomain_pencil(prof, ell=2, N1=48, N2=48, R_max=Rm)
                vals, _, _ = solve_clean(A, B)
                cands = sorted([v for v in vals if abs(np.imag(v)) < 5.0], key=lambda z: -np.real(z))
                rmx[f"R{int(Rm)}"] = [float(np.real(cands[0])), float(np.imag(cands[0]))]
            rec["l2_Rmax_N48"] = rmx
            for N in [32, 48, 64]:
                A3, B3, *_ = assemble_twodomain_pencil(prof, ell=3, N1=N, N2=N, R_max=200.0)
                v3, _, _ = solve_clean(A3, B3)
                c3 = sorted([v for v in v3 if abs(np.imag(v)) < 5.0], key=lambda z: -np.real(z))
                rec["l3"][f"N{N}"] = {
                    "top4": [[float(np.real(z)), float(np.imag(z))] for z in c3[:4]],
                    "num_rhp_pos": int(sum(1 for v in v3 if np.real(v) > 1e-6)),
                }

        z32 = rec["l2"]["N32"]["top6"][0]
        z48 = rec["l2"]["N48"]["top6"][0]
        z64 = rec["l2"]["N64"]["top6"][0]
        z2nd = rec["l2"]["N64"]["top6"][1]
        d48_64 = abs(complex(*z64) - complex(*z48))
        d32_64 = abs(complex(*z64) - complex(*z32))
        curve.append((g, z64[0]))
        print(
            f"gamma={gkey} | l=2 top={z64[0]:+.12f}{z64[1]:+.1e}i | "
            f"|N48-N64|={d48_64:.2e} | |N32-N64|={d32_64:.2e} | "
            f"#RHP(>0)={rec['l2']['N64']['num_rhp_pos']} | 2nd=({z2nd[0]:+.5f},{z2nd[1]:+.5f}i) | "
            f"tail1={rec['l2']['N64']['tail_dom1_max']:.1e} tail2={rec['l2']['N64']['tail_dom2_max']:.1e} | kap={rec['l2']['N64']['kappa_eig']:.1e}"
        )
        if rec["l3"]:
            w48 = rec["l3"]["N48"]["top4"][0]
            w64 = rec["l3"]["N64"]["top4"][0]
            print(
                f"    -> l=3 top: N48=({w48[0]:+.8f},{w48[1]:+.4f}i) N64=({w64[0]:+.8f},{w64[1]:+.4f}i) "
                f"|diff|={abs(complex(*w64)-complex(*w48)):.2e} #RHP(>0)={rec['l3']['N64']['num_rhp_pos']} | Rmax={rec['l2_Rmax_N48']}"
            )
        out["check2_l2_l3"][gkey] = rec

    # Refine exact crossing gamma_crit!
    g_crit = None
    for i in range(len(curve) - 1):
        g0, v0 = curve[i]
        g1, v1 = curve[i + 1]
        if v0 > 0 and v1 <= 0:
            g_crit = g0 + (g1 - g0) * v0 / (v0 - v1)
            print(f"\n>>> EXACT TWO-DOMAIN CROSSING: gamma_crit ~= {g_crit:.6f} (bracket [{g0:.2f}, {g1:.2f}]) <<<")
            break
    out["gamma_crit_est"] = g_crit

    print("\n" + "=" * 100)
    print("TWO-DOMAIN CHECK 3: RIGHT-HALF-PLANE SPURIOUS / ESSENTIAL SPECTRUM AUDIT (Re > -0.5)")
    print("=" * 100)
    for gkey in ["1.00", "1.05", "1.09", "1.15"]:
        prof = profiles[gkey]
        A48, B48, *_ = assemble_twodomain_pencil(prof, ell=2, N1=48, N2=48, R_max=200.0)
        A64, B64, *_ = assemble_twodomain_pencil(prof, ell=2, N1=64, N2=64, R_max=200.0)
        v48, _, _ = solve_clean(A48, B48)
        v64, _, _ = solve_clean(A64, B64)
        cand64 = sorted([v for v in v64 if np.real(v) > -0.6 and abs(np.imag(v)) < 10.0], key=lambda z: -np.real(z))
        conv = []
        drift = []
        for z in cand64:
            sh = float(np.min(np.abs(v48 - z)))
            row = {"re": float(np.real(z)), "im": float(np.imag(z)), "shift_48_64": sh}
            if sh < 1e-4:
                conv.append(row)
            else:
                drift.append(row)
        out["check3_rhp_audit"][gkey] = {"converged_lt_1e-4": conv, "drifting": drift}
        c_str = [(round(x["re"], 8), round(x["im"], 6), f"{x['shift_48_64']:.1e}") for x in conv]
        d_str = [(round(x["re"], 4), round(x["im"], 4), f"{x['shift_48_64']:.1e}") for x in drift[:6]]
        print(f"gamma={gkey} | CONVERGED (shift<1e-4): {c_str}")
        print(f"           | DRIFTING  (Re>-0.6):    count={len(drift)} top={d_str}")

    (OUT_DIR / "step2b_twodomain_results.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("\nSaved step2b_twodomain_results.json")


if __name__ == "__main__":
    main()
