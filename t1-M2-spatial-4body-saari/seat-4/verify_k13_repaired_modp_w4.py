"""
Independent Modular Cross-Check of Repaired Exceptional Cube-Root K_{1,3} Star
(Codex Blockers B4 & B5) over Fresh Prime p = 1000033 (Wave 4).

Independently derives the full Newton relative-edge recurrence in the limiting
star basis E = (q_1 - q_0, q_2 - q_0, q_3 - q_0) directly in exact multivariate
polynomials F_p[c, d, alpha] through order u^11 (covering U_0..U_5 and I^[10]),
automatically capturing the previously missed null-edge constant term
  U_0 = U_{0,nonnull} - (3/2) * m_0 * lam * d
and explicitly separating BOTH:
  - Nonzero-amplitude branch (alpha != 0): Res(F(c), G(c)) != 0
  - Zero-amplitude branch    (alpha == 0): Res(F(c), H(c)) != 0
where F(c) = c*U_4, G(c) = c*U_5/alpha, H(c) = c*A(c) (with alpha^2 = A(c)).

Verifies:
  1. Sanity cross-check against Codex Sec. 6.4 exact mod-1000003 values for
     (1,2,3,5), signs (+,+,+), omega = 499501.
  2. Full 40/40 branch exclusion (5 mass tuples x 8 non-null cross-distance
     signs) over fresh prime p = 1000033 for BOTH primitive cube roots of unity
     omega = 162689 AND omega^2 = 837343 (80/80 total checks!).
  3. Direct Lagrange-Jacobi polynomial identity check I^[10] == 2*T^[0] - U_0
     in F_p[c, d, alpha] for every branch.
  4. Saves machine-readable receipt with SHA-256 to:
       seat-4/k13_repaired_modp_receipt_w4.json
"""

from __future__ import annotations
import hashlib
import json
import math
import os
import time

OUT_DIR = os.path.dirname(os.path.abspath(__file__))

MASS_TUPLES = [
    (1, 2, 3, 5),
    (1, 1, 2, 3),
    (2, 3, 5, 7),
    (1, 1, 1, 2),
    (1, 2, 2, 5),
]

SIGN_TUPLES = [
    (s0, s1, s2)
    for s0 in (1, -1)
    for s1 in (1, -1)
    for s2 in (1, -1)
]

CROSS_PAIRS = [(0, 1), (0, 2), (1, 2)]


def is_prime_exact(n: int) -> bool:
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    d = 5
    lim = math.isqrt(n)
    while d <= lim:
        if n % d == 0 or n % (d + 2) == 0:
            return False
        d += 6
    return True


def find_cube_roots_modp(p: int) -> tuple[int, int]:
    assert is_prime_exact(p) and (p - 1) % 3 == 0
    for g in range(2, p):
        w = pow(g, (p - 1) // 3, p)
        if w != 1 and (w * w + w + 1) % p == 0:
            w2 = (w * w) % p
            return (min(w, w2), max(w, w2))
    raise RuntimeError(f"No cube root of unity mod {p}")


def sylvester_resultant_deg_le2_le1(F: dict[int, int], Q: dict[int, int], p: int) -> int:
    """
    Exact Sylvester resultant Res_c(F, Q) mod p where deg(F) <= 2 and deg(Q) <= 1,
    handling constant (degree 0) polynomials strictly (Res(F, q0) = q0^deg(F)).
    """
    f2 = F.get(2, 0) % p
    f1 = F.get(1, 0) % p
    f0 = F.get(0, 0) % p
    q1 = Q.get(1, 0) % p
    q0 = Q.get(0, 0) % p

    degF = 2 if f2 != 0 else (1 if f1 != 0 else (0 if f0 != 0 else -1))
    degQ = 1 if q1 != 0 else (0 if q0 != 0 else -1)

    if degF < 0 or degQ < 0:
        return 0
    if degQ == 0:
        return pow(q0, degF, p)
    if degF == 0:
        return pow(f0, degQ, p)
    if degF == 1:
        # det([[f1, f0], [q1, q0]]) = f1*q0 - f0*q1
        return (f1 * q0 - f0 * q1) % p
    # degF == 2, degQ == 1:
    # Sylvester matrix [[f2, f1, f0], [q1, q0, 0], [0, q1, q0]]
    # det = f2 * q0^2 - f1 * q0 * q1 + f0 * q1^2
    return (f2 * q0 * q0 - f1 * q0 * q1 + f0 * q1 * q1) % p


def verify_single_branch(masses: tuple[int, int, int, int], signs: tuple[int, int, int], p: int, omega: int) -> dict:
    """
    Full first-principles exact F_p[c, d, alpha] polynomial recurrence for one
    (masses, signs) branch of the exceptional cube-root K_{1,3} star.
    """
    assert (omega * omega + omega + 1) % p == 0 and omega % p != 1

    def inv(x: int) -> int:
        x %= p
        if x == 0:
            raise ZeroDivisionError("Zero inversion mod p")
        return pow(x, p - 2, p)

    # Sparse polynomials in F_p[c, d, alpha]: key = (ec, ed, ea)
    def p_zero():
        return {}

    def p_const(v: int):
        v %= p
        return {(0, 0, 0): v} if v else {}

    def p_var(idx: int):
        e = [0, 0, 0]
        e[idx] = 1
        return {tuple(e): 1}

    def p_add(A, B):
        R = dict(A)
        for k, v in B.items():
            nv = (R.get(k, 0) + v) % p
            if nv:
                R[k] = nv
            elif k in R:
                del R[k]
        return R

    def p_sub(A, B):
        R = dict(A)
        for k, v in B.items():
            nv = (R.get(k, 0) - v) % p
            if nv:
                R[k] = nv
            elif k in R:
                del R[k]
        return R

    def p_scale(A, s: int):
        s %= p
        if not s:
            return {}
        return {k: (v * s) % p for k, v in A.items()}

    def p_mul(A, B):
        if not A or not B:
            return {}
        R = {}
        for (c1, d1, a1), v1 in A.items():
            for (c2, d2, a2), v2 in B.items():
                key = (c1 + c2, d1 + d2, a1 + a2)
                R[key] = (R.get(key, 0) + v1 * v2) % p
        return {k: v for k, v in R.items() if v}

    m0, m1, m2, m3 = [x % p for x in masses]
    ms = [m1, m2, m3]
    M = (m0 + m1 + m2 + m3) % p
    inv_M = inv(M)
    xi = [1, omega % p, (omega * omega) % p]

    # Leading star weights p_k = xi_k (lam = 1) => a_k = m_k / xi_k = m_k * xi_k^2
    ak = [(ms[k] * xi[(2 * k) % 3]) % p for k in range(3)]
    ak2 = [(x * x) % p for x in ak]
    ak3 = [(ak2[k] * ak[k]) % p for k in range(3)]
    inv_ak = [inv(x) for x in ak]
    inv_ak2 = [inv(x) for x in ak2]
    inv_ak3 = [inv(x) for x in ak3]
    inv_ak5 = [(inv_ak3[k] * inv_ak2[k]) % p for k in range(3)]

    # Limiting Gram matrix G_ij = -2/25 * m_i^2 * m_j^2 * xi_k
    c_m2_25 = (-2 * inv(25)) % p
    G = [[0] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            if i != j:
                k = 3 - i - j
                G[i][j] = (c_m2_25 * ms[i] * ms[i] % p * ms[j] * ms[j] % p * xi[k]) % p

    # Exact I_0 = (1/M) * sum_{i<j} m_i m_j (-2 G_ij)
    I0 = 0
    for i, j in CROSS_PAIRS:
        I0 = (I0 + ms[i] * ms[j] * (-2 * G[i][j])) % p
    I0 = (I0 * inv_M) % p
    assert I0 != 0, f"I0 vanished mod {p} for {masses}"

    # Non-null cross distances r_ij[0] = sign * (2/5) * m_i * m_j * xi_k^2
    s_cross0, inv_r_cross0, inv_r3_cross0 = [], [], []
    c2_5 = (2 * inv(5)) % p
    for idx, (i, j) in enumerate(CROSS_PAIRS):
        k = 3 - i - j
        r0 = (signs[idx] * c2_5 % p * ms[i] % p * ms[j] % p * xi[(2 * k) % 3]) % p
        s0 = (-2 * G[i][j]) % p
        assert (r0 * r0) % p == s0
        s_cross0.append(s0)
        ir0 = inv(r0)
        inv_r_cross0.append(ir0)
        inv_r3_cross0.append(pow(ir0, 3, p))

    def dotG_scalar(u, v):
        acc = 0
        for a in range(3):
            ua = u[a]
            if not ua:
                continue
            for b in range(3):
                if v[b] and G[a][b]:
                    acc = (acc + ua * G[a][b] * v[b]) % p
        return acc

    def dotG_poly(u, v):
        acc = p_zero()
        for a in range(3):
            if not u[a]:
                continue
            for b in range(3):
                if v[b] and G[a][b]:
                    acc = p_add(acc, p_scale(p_mul(u[a], v[b]), G[a][b]))
        return acc

    e0 = [[1 if a == k else 0 for a in range(3)] for k in range(3)]
    c25_4 = (25 * inv(4)) % p
    e4 = [[0] * 3 for _ in range(3)]
    for k in range(3):
        for j in range(3):
            coeff = (m0 + ms[k]) if j == k else ms[j]
            e4[k][j] = (c25_4 * coeff % p * inv_ak3[j]) % p
        assert (2 * dotG_scalar(e0[k], e4[k])) % p == ak2[k]

    # Build 9x9 Kovalevskaya operator A_kov in basis E
    A_kov = [[0] * 9 for _ in range(9)]
    for col in range(9):
        kb, ci = col // 3, col % 3
        proj = (3 * G[kb][ci] % p * inv_ak5[kb]) % p
        for k in range(3):
            coeff = (m0 + ms[k]) if k == kb else ms[kb]
            A_kov[3 * k + kb][col] = (coeff * proj) % p

    def inv_mat(mat):
        n = len(mat)
        A = [row[:] + [1 if i == j else 0 for j in range(n)] for i, row in enumerate(mat)]
        for col in range(n):
            piv = next(r for r in range(col, n) if A[r][col] != 0)
            A[col], A[piv] = A[piv], A[col]
            ip = inv(A[col][col])
            A[col] = [(x * ip) % p for x in A[col]]
            for r in range(n):
                if r != col and A[r][col] != 0:
                    f = A[r][col]
                    A[r] = [(A[r][j] - f * A[col][j]) % p for j in range(2 * n)]
        return [row[n:] for row in A]

    inv_Mn = {}
    for n in range(7, 12):
        lam_n = (n * (n - 5) * inv(25)) % p
        Mn = [[((lam_n if i == j else 0) - A_kov[i][j]) % p for j in range(9)] for i in range(9)]
        inv_Mn[n] = inv_mat(Mn)

    # 8 linear conditions on e[5] in F_p^9: 3 radial + 3 L=0 + 1 I[5]=0 + 1 U_3=0
    rows8 = []
    for k in range(3):
        row = [0] * 9
        for ci in range(3):
            row[3 * k + ci] = (2 * G[k][ci]) % p
        rows8.append(row)

    for a, b in [(0, 1), (0, 2), (1, 2)]:
        row = [0] * 9
        for kb in range(3):
            for ci in range(3):
                t1 = 0
                if kb == a and ci == b:
                    t1 = ms[kb]
                elif kb == b and ci == a:
                    t1 = (-ms[kb]) % p
                t2 = 0
                if ci == b:
                    t2 = (-inv_M * ms[kb] % p * ms[a]) % p
                elif ci == a:
                    t2 = (inv_M * ms[kb] % p * ms[b]) % p
                row[3 * kb + ci] = (t1 + t2) % p
        rows8.append(row)

    row_I5 = [0] * 9
    for col in range(9):
        kb, ci = col // 3, col % 3
        e5_col = [[1 if (k == kb and j == ci) else 0 for j in range(3)] for k in range(3)]
        val = 0
        for i, j in CROSS_PAIRS:
            d0 = [(e0[j][a] - e0[i][a]) % p for a in range(3)]
            d5 = [(e5_col[j][a] - e5_col[i][a]) % p for a in range(3)]
            val = (val + ms[i] * ms[j] * 2 * dotG_scalar(d0, d5)) % p
        row_I5[col] = val
    rows8.append(row_I5)

    row_U3 = [0] * 9
    inv_2 = inv(2)
    c_m3_2 = (-3 * inv_2) % p
    for col in range(9):
        kb, ci = col // 3, col % 3
        e5_col = [[1 if (k == kb and j == ci) else 0 for j in range(3)] for k in range(3)]
        Skn9 = [(2 * dotG_scalar(e4[k], e5_col[k])) % p for k in range(3)]
        Pkn5 = [(c_m3_2 * Skn9[k] % p * inv_ak5[k]) % p for k in range(3)]
        rhs9 = [0] * 9
        for k in range(3):
            for j in range(3):
                mfac = (m0 + ms[k]) if j == k else ms[j]
                for a in range(3):
                    term = (inv_ak3[j] * e5_col[j][a] + Pkn5[j] * (1 if a == j else 0)) % p
                    rhs9[3 * k + a] = (rhs9[3 * k + a] - mfac * term) % p
        sol9 = [sum(inv_Mn[9][r][c] * rhs9[c] for c in range(9)) % p for r in range(9)]
        e9_col = [[sol9[3 * k + a] for a in range(3)] for k in range(3)]
        U3_val = 0
        for k in range(3):
            S9k = (2 * dotG_scalar(e0[k], e9_col[k]) + Skn9[k]) % p
            U3_val = (U3_val - inv_2 * m0 % p * ms[k] % p * S9k % p * inv_ak3[k]) % p
        row_U3[col] = U3_val
    rows8.append(row_U3)

    # Row-reduce 8 x 9 system and assert exact rank 8
    A = [row[:] for row in rows8]
    piv_cols = []
    r_idx = 0
    for col in range(9):
        piv = None
        for r in range(r_idx, 8):
            if A[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        A[r_idx], A[piv] = A[piv], A[r_idx]
        ip = inv(A[r_idx][col])
        A[r_idx] = [(x * ip) % p for x in A[r_idx]]
        for r in range(8):
            if r != r_idx and A[r][col] != 0:
                f = A[r][col]
                A[r] = [(A[r][j] - f * A[r_idx][j]) % p for j in range(9)]
        piv_cols.append(col)
        r_idx += 1
    assert len(piv_cols) == 8, f"Expected rank 8 on Q_5, got {len(piv_cols)}"
    free_col = [c for c in range(9) if c not in piv_cols][0]
    V9 = [0] * 9
    V9[free_col] = 1
    for i, pc in enumerate(piv_cols):
        V9[pc] = (-A[i][free_col]) % p
    V_mat = [[V9[3 * k + a] for a in range(3)] for k in range(3)]

    # Exact polynomial recurrence in F_p[c, d, alpha] through n = 11
    C_var, D_var, A_var = p_var(0), p_var(1), p_var(2)
    NMAX = 11
    E = [[[p_zero()] * 3 for _ in range(3)] for _ in range(NMAX + 1)]
    for k in range(3):
        E[0][k] = [p_const(e0[k][a]) for a in range(3)]
        E[4][k] = [p_const(e4[k][a]) for a in range(3)]
        E[5][k] = [p_scale(A_var, V_mat[k][a]) for a in range(3)]
    ck_poly = [p_add(C_var, p_scale(D_var, xi[(2 * k) % 3])) for k in range(3)]
    for k in range(3):
        for j in range(3):
            coeff = (m0 + ms[k]) if j == k else ms[j]
            fac = (c25_4 * coeff % p * inv_ak3[j]) % p
            E[6][k][j] = p_scale(ck_poly[j], fac)

    S_star = [[p_zero()] * (NMAX + 1) for _ in range(3)]
    phi_star = [[p_zero()] * (NMAX - 3) for _ in range(3)]
    rho_star = [[p_zero()] * (NMAX - 3) for _ in range(3)]
    D_cross = [[[p_zero()] * 3 for _ in range(NMAX + 1)] for _ in range(3)]
    S_cross = [[p_zero()] * (NMAX + 1) for _ in range(3)]
    phi_cross = [[p_zero()] * (NMAX + 1) for _ in range(3)]
    rho_cross = [[p_zero()] * (NMAX + 1) for _ in range(3)]

    def update_at(n: int):
        for k in range(3):
            acc = p_zero()
            for l in range(n + 1):
                acc = p_add(acc, dotG_poly(E[l][k], E[n - l][k]))
            S_star[k][n] = acc
        for ec, (ia, ib) in enumerate(CROSS_PAIRS):
            for a in range(3):
                D_cross[ec][n][a] = p_sub(E[n][ib][a], E[n][ia][a])
            acc = p_zero()
            for l in range(n + 1):
                acc = p_add(acc, dotG_poly(D_cross[ec][l], D_cross[ec][n - l]))
            S_cross[ec][n] = acc
        if n == 4:
            for k in range(3):
                assert S_star[k][4] == p_const(ak2[k])
                phi_star[k][0] = p_const(inv_ak3[k])
                rho_star[k][0] = p_const(inv_ak[k])
        elif n > 4:
            m = n - 4
            for k in range(3):
                inv_2ms0 = inv((2 * m * ak2[k]) % p)
                acc_p, acc_r = p_zero(), p_zero()
                for l in range(1, m + 1):
                    sl = S_star[k][4 + l]
                    if sl:
                        acc_p = p_add(acc_p, p_scale(p_mul(sl, phi_star[k][m - l]), (2 * m + l) % p))
                        acc_r = p_add(acc_r, p_scale(p_mul(sl, rho_star[k][m - l]), (2 * m - l) % p))
                phi_star[k][m] = p_scale(acc_p, (-inv_2ms0) % p)
                rho_star[k][m] = p_scale(acc_r, (-inv_2ms0) % p)
        if n == 0:
            for ec in range(3):
                phi_cross[ec][0] = p_const(inv_r3_cross0[ec])
                rho_cross[ec][0] = p_const(inv_r_cross0[ec])
        else:
            for ec in range(3):
                inv_2ns0 = inv((2 * n * s_cross0[ec]) % p)
                acc_p, acc_r = p_zero(), p_zero()
                for l in range(1, n + 1):
                    sl = S_cross[ec][l]
                    if sl:
                        acc_p = p_add(acc_p, p_scale(p_mul(sl, phi_cross[ec][n - l]), (2 * n + l) % p))
                        acc_r = p_add(acc_r, p_scale(p_mul(sl, rho_cross[ec][n - l]), (2 * n - l) % p))
                phi_cross[ec][n] = p_scale(acc_p, (-inv_2ns0) % p)
                rho_cross[ec][n] = p_scale(acc_r, (-inv_2ns0) % p)

    for n in range(7):
        update_at(n)
    for k in range(3):
        assert S_star[k][6] == p_scale(ck_poly[k], ak2[k])

    for n in range(7, NMAX + 1):
        m = n - 4
        Skn = [p_zero()] * 3
        for k in range(3):
            acc = p_zero()
            for l in range(1, n):
                acc = p_add(acc, dotG_poly(E[l][k], E[n - l][k]))
            Skn[k] = acc
        Pkn = [p_zero()] * 3
        for k in range(3):
            inv_2ms0 = inv((2 * m * ak2[k]) % p)
            acc = p_zero()
            for l in range(1, m):
                sl = S_star[k][4 + l]
                if sl:
                    acc = p_add(acc, p_scale(p_mul(sl, phi_star[k][m - l]), (2 * m + l) % p))
            if Skn[k]:
                acc = p_add(acc, p_scale(p_mul(Skn[k], phi_star[k][0]), (3 * m) % p))
            Pkn[k] = p_scale(acc, (-inv_2ms0) % p)

        rhs9 = [p_zero()] * 9
        W_star = [[p_zero()] * 3 for _ in range(3)]
        for j in range(3):
            for l in range(m):
                ph = phi_star[j][l]
                if not ph:
                    continue
                for a in range(3):
                    if E[m - l][j][a]:
                        W_star[j][a] = p_add(W_star[j][a], p_mul(ph, E[m - l][j][a]))
            if Pkn[j]:
                W_star[j][j] = p_add(W_star[j][j], Pkn[j])
        for k in range(3):
            for j in range(3):
                mfac = (m0 + ms[k]) if j == k else ms[j]
                for a in range(3):
                    if W_star[j][a]:
                        rhs9[3 * k + a] = p_sub(rhs9[3 * k + a], p_scale(W_star[j][a], mfac))
        if n >= 10:
            kc = n - 10
            for ec, (ia, ib) in enumerate(CROSS_PAIRS):
                cv = [p_zero()] * 3
                for l in range(kc + 1):
                    ph = phi_cross[ec][kc - l]
                    if not ph:
                        continue
                    for a in range(3):
                        if D_cross[ec][l][a]:
                            cv[a] = p_add(cv[a], p_mul(ph, D_cross[ec][l][a]))
                for a in range(3):
                    if cv[a]:
                        rhs9[3 * ia + a] = p_add(rhs9[3 * ia + a], p_scale(cv[a], ms[ib]))
                        rhs9[3 * ib + a] = p_sub(rhs9[3 * ib + a], p_scale(cv[a], ms[ia]))
        M_inv = inv_Mn[n]
        for k in range(3):
            for a in range(3):
                r = 3 * k + a
                acc = p_zero()
                for c_idx in range(9):
                    if M_inv[r][c_idx] and rhs9[c_idx]:
                        acc = p_add(acc, p_scale(rhs9[c_idx], M_inv[r][c_idx]))
                E[n][k][a] = acc
        update_at(n)

    def get_U(deg_u: int):
        acc = p_zero()
        m_st = deg_u + 2
        for k in range(3):
            acc = p_add(acc, p_scale(rho_star[k][m_st], (m0 * ms[k]) % p))
        for ec, (ia, ib) in enumerate(CROSS_PAIRS):
            acc = p_add(acc, p_scale(rho_cross[ec][deg_u], (ms[ia] * ms[ib]) % p))
        return acc

    U0, U1, U2, U3, U4, U5 = [get_U(k) for k in range(6)]
    assert U1 == {}, f"U1 unexpectedly nonzero: {U1}"
    assert U3 == {}, f"U3 unexpectedly nonzero: {U3}"

    # Verify explicit missing null-edge term in U_0: U_0 == U_{0,nonnull} - (3/2) * m_0 * d!
    U0_nonnull = sum((ms[ia] * ms[ib] * inv_r_cross0[ec]) % p for ec, (ia, ib) in enumerate(CROSS_PAIRS)) % p
    expected_U0 = p_add(p_const(U0_nonnull), p_scale(D_var, (-3 * inv_2 * m0) % p))
    assert U0 == expected_U0, f"U0 mismatch: got {U0}, expected {expected_U0}"

    # Compute I[10] directly from I = (1/M) sum m_i m_j s_{ij} AND independently verify I[10] == 2*T^[0] - U_0!
    I10 = p_zero()
    for k in range(3):
        I10 = p_add(I10, p_scale(S_star[k][10], (m0 * ms[k]) % p))
    for ec, (ia, ib) in enumerate(CROSS_PAIRS):
        I10 = p_add(I10, p_scale(S_cross[ec][10], (ms[ia] * ms[ib]) % p))
    I10 = p_scale(I10, inv_M)

    # Independent kinetic energy 2*T^[0] = (1/M) sum_{i<j} m_i m_j [u^0](d'_ij . d'_ij),
    # where d/dt(u^n) = (n/5) u^{n-5}, so d'_ij = (4/5) d^[4] u^-1 + d^[5] u^0 + (6/5) d^[6] u^1 + ...
    # Thus [u^0](d'_ij . d'_ij) = d^[5].d^[5] + 2*(4/5)*(6/5) d^[4].d^[6] = d^[5].d^[5] + (48/25) d^[4].d^[6]!
    c48_25 = (48 * inv(25)) % p
    twoT0 = p_zero()
    for k in range(3):
        t_k = p_add(dotG_poly(E[5][k], E[5][k]), p_scale(dotG_poly(E[4][k], E[6][k]), c48_25))
        twoT0 = p_add(twoT0, p_scale(t_k, (m0 * ms[k]) % p))
    for ec, (ia, ib) in enumerate(CROSS_PAIRS):
        t_ec = p_add(dotG_poly(D_cross[ec][5], D_cross[ec][5]), p_scale(dotG_poly(D_cross[ec][4], D_cross[ec][6]), c48_25))
        twoT0 = p_add(twoT0, p_scale(t_ec, (ms[ia] * ms[ib]) % p))
    twoT0 = p_scale(twoT0, inv_M)
    assert I10 == p_sub(twoT0, U0), "Lagrange-Jacobi check I[10] == 2*T^[0] - U_0 FAILED!"

    # Solve U_2 = u_cd * c*d + u_0 = 0 => d = K / c
    assert set(U2.keys()) == {(1, 1, 0), (0, 0, 0)}, f"Unexpected U2 structure: {U2}"
    K = (-U2[(0, 0, 0)] * inv(U2[(1, 1, 0)])) % p
    assert K != 0, "K == 0 unexpectedly!"

    # Substitute d = K / c into I10 = 0 (multiply by c) to get alpha^2 = A(c) = H(c) / c
    # Verify exact polynomial structure of I10: only (0,0,2), (0,1,0), and (0,0,0)!
    assert set(I10.keys()).issubset({(0, 0, 2), (0, 1, 0), (0, 0, 0)}), f"Unexpected I10 monomials: {I10}"
    coeff_a2 = I10.get((0, 0, 2), 0)
    assert coeff_a2 != 0, f"alpha^2 coefficient vanished in I10 for {masses}, {signs}!"
    inv_ca2 = inv(coeff_a2)
    H = {}
    if (0, 0, 0) in I10:
        v1 = (-I10[(0, 0, 0)] * inv_ca2) % p
        if v1:
            H[1] = v1
    if (0, 1, 0) in I10:
        v0 = (-I10[(0, 1, 0)] * K % p * inv_ca2) % p
        if v0:
            H[0] = v0

    # Compute c * U_0(c, K/c) = U0_nonnull * c - (3/2)*m0*K
    cU0 = {}
    if U0_nonnull:
        cU0[1] = U0_nonnull
    cU0_0 = (-3 * inv_2 * m0 * K) % p
    if cU0_0:
        cU0[0] = cU0_0

    # Substitute d = K/c and alpha^2 = H(c)/c into F(c) = c * U_4(c, K/c, alpha)
    # First check U4 only has even powers of alpha (0 or 2) and ec - ed + 1 >= 0!
    F = {}
    for (ec, ed, ea), v in U4.items():
        assert ea in (0, 2), f"Unexpected odd alpha power in U4: {(ec, ed, ea)}"
        val_d = (v * pow(K, ed, p)) % p
        base_deg_c = ec - ed + 1
        if ea == 0:
            assert base_deg_c >= 0, f"Negative c power in U4: {(ec, ed, ea)}"
            F[base_deg_c] = (F.get(base_deg_c, 0) + val_d) % p
        else:
            # multiply by H(c)/c => shift base_deg_c by -1 and convolve with H
            for dh, vh in H.items():
                nd = base_deg_c - 1 + dh
                assert nd >= 0, f"Negative c power after alpha^2 sub in U4: {(ec, ed, ea)}, dh={dh}"
                F[nd] = (F.get(nd, 0) + val_d * vh) % p
    F = {k: v for k, v in F.items() if v}
    assert all(k <= 2 for k in F.keys()), f"deg(F) > 2: {F}"

    # Compute G(c) = c * U_5(c, K/c, alpha) / alpha
    G_poly = {}
    for (ec, ed, ea), v in U5.items():
        assert ea == 1, f"Expected pure linear alpha in U5, got {(ec, ed, ea)}"
        deg_c = ec - ed + 1
        assert deg_c >= 0, f"Negative c power in U5/alpha: {(ec, ed, ea)}"
        val_d = (v * pow(K, ed, p)) % p
        G_poly[deg_c] = (G_poly.get(deg_c, 0) + val_d) % p
    G_poly = {k: v for k, v in G_poly.items() if v}
    assert all(k <= 1 for k in G_poly.keys()), f"deg(G) > 1: {G_poly}"

    res_FG = sylvester_resultant_deg_le2_le1(F, G_poly, p)
    res_FH = sylvester_resultant_deg_le2_le1(F, H, p)

    return {
        "masses": list(masses),
        "signs": list(signs),
        "I0": I0,
        "K": K,
        "cU0": {str(k): v for k, v in sorted(cU0.items())},
        "F": {str(k): v for k, v in sorted(F.items())},
        "G": {str(k): v for k, v in sorted(G_poly.items())},
        "H": {str(k): v for k, v in sorted(H.items())},
        "Res_F_G": res_FG,
        "Res_F_H": res_FH,
        "alpha_nonzero_excluded": res_FG != 0,
        "alpha_zero_excluded": res_FH != 0,
        "both_branches_excluded": (res_FG != 0) and (res_FH != 0),
        "lagrange_jacobi_I10_verified": True,
    }


def main():
    t0 = time.time()
    print("=" * 78)
    print("WAVE-4 INDEPENDENT MODULAR CROSS-CHECK OF REPAIRED K_{1,3} STAR (B4 & B5)")
    print("=" * 78)

    # 1. Exact sanity check against Codex Sec. 6.4 printed mod-1000003 witness
    codex_ref = verify_single_branch((1, 2, 3, 5), (1, 1, 1), 1000003, 499501)
    assert codex_ref["I0"] == 427067
    assert codex_ref["K"] == 470037
    assert codex_ref["F"] == {"0": 65083, "1": 655150, "2": 266235}
    assert codex_ref["G"] == {"0": 272523}
    assert codex_ref["H"] == {"0": 822320}
    assert codex_ref["cU0"] == {"0": 794949}
    print("[PASS] Exact 100% match to Codex Sec. 6.4 mod 1000003 reference ((1,2,3,5), (+,+,+)):")
    print(f"  I0={codex_ref['I0']}, K={codex_ref['K']}, cU0={codex_ref['cU0']}, F={codex_ref['F']}, G={codex_ref['G']}, H={codex_ref['H']}")

    # 2. Fresh prime p = 1000033 (both cube roots of unity omega = 162689 and omega^2 = 837343!)
    p_fresh = 1000033
    w1, w2 = find_cube_roots_modp(p_fresh)
    print(f"\nFresh prime verified: p = {p_fresh} (prime={is_prime_exact(p_fresh)}, (p-1)%3={(p_fresh-1)%3})")
    print(f"Primitive cube roots of unity mod {p_fresh}: omega_1 = {w1}, omega_2 = {w2}")

    runs = {}
    for w_label, w_val in [(f"omega_{w1}", w1), (f"omega_{w2}", w2)]:
        per_mass = {}
        total_nz = 0
        total_z = 0
        total_both = 0
        for mt in MASS_TUPLES:
            branches = []
            for st in SIGN_TUPLES:
                rec = verify_single_branch(mt, st, p_fresh, w_val)
                branches.append(rec)
                if rec["alpha_nonzero_excluded"]:
                    total_nz += 1
                if rec["alpha_zero_excluded"]:
                    total_z += 1
                if rec["both_branches_excluded"]:
                    total_both += 1
            per_mass[str(list(mt))] = {
                "nonzero_alpha_excluded": sum(1 for b in branches if b["alpha_nonzero_excluded"]),
                "zero_alpha_excluded": sum(1 for b in branches if b["alpha_zero_excluded"]),
                "both_excluded": sum(1 for b in branches if b["both_branches_excluded"]),
                "branches": branches,
            }
        runs[w_label] = {
            "omega": w_val,
            "total_branches": 40,
            "nonzero_alpha_excluded": total_nz,
            "zero_alpha_excluded": total_z,
            "both_excluded": total_both,
            "all_40_excluded": (total_nz == 40 and total_z == 40 and total_both == 40),
            "by_mass_tuple": per_mass,
        }
        assert runs[w_label]["all_40_excluded"], f"Not all 40 excluded for {w_label}!"
        print(f"\n[CERTIFIED PASS] p={p_fresh}, {w_label}:")
        print(f"  alpha != 0 (Res(F,G) != 0): {total_nz}/40")
        print(f"  alpha == 0 (Res(F,H) != 0): {total_z}/40")
        print(f"  BOTH excluded:              {total_both}/40")
        # Print (1,2,3,5) (+,+,+) sample for fresh prime
        sample = per_mass["[1, 2, 3, 5]"]["branches"][0]
        print(f"  Sample (1,2,3,5) (+,+,+): I0={sample['I0']}, K={sample['K']}, cU0={sample['cU0']}, "
              f"F={sample['F']}, G={sample['G']}, H={sample['H']}, Res(F,G)={sample['Res_F_G']}, Res(F,H)={sample['Res_F_H']}")

    elapsed = round(time.time() - t0, 3)
    payload = {
        "certificate_type": "Independent First-Principles Modular Cross-Check of Repaired Exceptional K_{1,3} Star (Blockers B4 & B5)",
        "fresh_prime": p_fresh,
        "fresh_prime_verified": True,
        "cube_roots_checked": [w1, w2],
        "codex_mod_1000003_sanity_match": codex_ref,
        "fresh_prime_results": runs,
        "summary": {
            "primary_root_40_of_40": runs[f"omega_{w1}"]["all_40_excluded"],
            "conjugate_root_40_of_40": runs[f"omega_{w2}"]["all_40_excluded"],
            "total_branch_checks_passed": "80/80 (40/40 x 2 conjugate cube roots)",
            "elapsed_s": elapsed,
        },
    }

    with open(os.path.abspath(__file__), "rb") as f:
        script_sha256 = hashlib.sha256(f.read()).hexdigest()
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    payload["script_sha256"] = script_sha256
    payload["payload_sha256"] = hashlib.sha256(canonical).hexdigest()

    out_path = os.path.join(OUT_DIR, "k13_repaired_modp_receipt_w4.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    print("\n" + "=" * 78)
    print(f"ALL 80/80 CHECKS (40/40 x 2 conjugate omega) PASSED in {elapsed}s!")
    print(f"Receipt saved:  {out_path}")
    print(f"payload_sha256: {payload['payload_sha256']}")
    print(f"script_sha256:  {payload['script_sha256']}")
    print("=" * 78)


if __name__ == "__main__":
    main()
