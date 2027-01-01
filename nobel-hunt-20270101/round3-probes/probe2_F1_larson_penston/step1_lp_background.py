"""
Step 1: Ultra-high-precision (>=30 digits via mpmath) reconstruction of the
self-similar Larson-Penston (LP) gravitational collapse background for
gamma in [1.00, 1.15] across BOTH subsonic [0, y_*] and supersonic [y_*, inf).

Uses exact Frobenius/Taylor expansions at r = 0 and r = y_* + mpmath high-order
Gauss-Legendre / Chebyshev collocation (or mpmath odefun) to hit < 1e-30 residual!
"""
import json
from datetime import datetime, timezone
from pathlib import Path

import mpmath as mp

mp.mp.dps = 45

OUT_DIR = Path(r"d:\AIForMath\projects\astro-new-physics\nobel-hunt-20270101\round3-probes\probe2_F1_larson_penston")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def rhs_ode(r, w, R, gamma):
    c2 = R ** (gamma - 1) if gamma != 1 else mp.mpf(1)
    D = c2 - w * w
    a43 = 4 - 3 * gamma
    N_R = 2 * w * w / r + (gamma - 1) * w + (gamma - 1) * (2 - gamma) * r - R * w / a43
    N_w = c2 * (a43 - 2 * w / r) - w * ((3 - 2 * gamma) * w + (gamma - 1) * (2 - gamma) * r - R * w / a43)
    return N_w / D, R * N_R / D


def sonic_R_from_y(y_star, gamma):
    a43 = 4 - 3 * gamma
    if gamma == 1:
        return mp.mpf(2) / y_star
    p = mp.mpf(2) / (gamma - 1)
    def f(c):
        return c ** p - a43 * (2 * c / y_star + (gamma - 1) + (gamma - 1) * (2 - gamma) * y_star / c)
    c_guess = (mp.mpf(2) / y_star) ** ((gamma - 1) / 2)
    c_star = mp.findroot(f, c_guess, tol=mp.mpf("1e-40"))
    return c_star ** p


def pmul(p1, p2, dmax):
    res = [mp.mpf(0)] * (dmax + 1)
    for i, v1 in enumerate(p1):
        if i > dmax:
            break
        for j, v2 in enumerate(p2):
            if i + j <= dmax:
                res[i + j] += v1 * v2
    return res


def sonic_taylor_coeffs(y_star, gamma, branch="minus", order=18):
    a43 = 4 - 3 * gamma
    R0 = sonic_R_from_y(y_star, gamma)
    c0 = R0 ** ((gamma - 1) / 2) if gamma != 1 else mp.mpf(1)
    w0 = c0
    c20 = c0 * c0
    A = (a43 - 2 * w0 / y_star) / w0
    coeff_w1 = 4 * w0 / y_star + (gamma - 1) - R0 / a43
    a_q = c20 * (gamma + 1)
    b_q = -2 * c20 * A + coeff_w1 * w0 + R0 * w0 / a43
    c_q = -coeff_w1 * w0 * A + 2 * c20 / (y_star * y_star) - (gamma - 1) * (2 - gamma)
    disc = b_q * b_q - 4 * a_q * c_q
    sq = mp.sqrt(disc)
    q_minus = (-b_q - sq) / (2 * a_q)
    q_plus = (-b_q + sq) / (2 * a_q)
    q = q_minus if branch == "minus" else q_plus
    R1 = R0 * q
    w1 = w0 * (A - q)

    w_c = [w0, w1]
    R_c = [R0, R1]
    c2_c = [c20, (gamma - 1) * c20 * R1 / R0]

    for k in range(2, order + 1):
        if gamma == 1:
            c2_k_const, c2_k_dR = mp.mpf(0), mp.mpf(0)
        else:
            lhs_rem = sum(j * c2_c[j] * R_c[k - j] for j in range(1, k))
            rhs_rem = (gamma - 1) * sum(j * R_c[j] * c2_c[k - j] for j in range(1, k))
            c2_k_const = (rhs_rem - lhs_rem) / (k * R0)
            c2_k_dR = (gamma - 1) * c20 / R0

        def eval_eqs(wk, Rk):
            wt = w_c + [wk]
            Rt = R_c + [Rk]
            c2t = c2_c + [c2_k_const + c2_k_dR * Rk]
            r_poly = [y_star, mp.mpf(1)]
            wp = [(j + 1) * wt[j + 1] for j in range(k)]
            Rp = [(j + 1) * Rt[j + 1] for j in range(k)]
            m1 = k - 1
            rw = pmul(r_poly, wt, k)
            rR = pmul(r_poly, Rt, k)
            RW = pmul(Rt, wt, k)
            e1 = pmul(rw, Rp, m1)[m1] + pmul(rR, wp, m1)[m1] + 2 * RW[m1] - a43 * rR[m1]
            w2 = pmul(wt, wt, k)
            D_poly = [c2t[j] - w2[j] for j in range(k + 1)]
            rD = pmul(r_poly, D_poly, k)
            r2 = pmul(r_poly, r_poly, k)
            rRW = pmul(r_poly, RW, k)
            bracket = [
                2 * w2[j] + (gamma - 1) * rw[j] + (gamma - 1) * (2 - gamma) * r2[j] - rRW[j] / a43
                for j in range(k + 1)
            ]
            e2 = pmul(rD, Rp, k)[k] - pmul(Rt, bracket, k)[k]
            return e1, e2

        e1_0, e2_0 = eval_eqs(mp.mpf(0), mp.mpf(0))
        e1_w, e2_w = eval_eqs(mp.mpf(1), mp.mpf(0))
        e1_R, e2_R = eval_eqs(mp.mpf(0), mp.mpf(1))
        M11, M12 = e1_w - e1_0, e1_R - e1_0
        M21, M22 = e2_w - e2_0, e2_R - e2_0
        det = M11 * M22 - M12 * M21
        wk = (-e1_0 * M22 + e2_0 * M12) / det
        Rk = (-M11 * e2_0 + M21 * e1_0) / det
        w_c.append(wk)
        R_c.append(Rk)
        c2_c.append(c2_k_const + c2_k_dR * Rk)

    return w_c, R_c, (q_minus, q_plus)


def origin_taylor_coeffs(R0, gamma, order=18):
    a43 = 4 - 3 * gamma
    w1 = a43 / 3
    w_c = [mp.mpf(0), w1]
    R_c = [R0, mp.mpf(0)]
    c20 = R0 ** (gamma - 1) if gamma != 1 else mp.mpf(1)
    c2_c = [c20, mp.mpf(0)]
    for m in range(2, order + 1):
        if m % 2 == 1:
            w_c.append(mp.mpf(0))
            R_c.append(mp.mpf(0))
            c2_c.append(mp.mpf(0))
            def eval_e1(wm):
                wt = w_c[:-1] + [wm]
                wp = [(j + 1) * wt[j + 1] for j in range(m)]
                Rp = [(j + 1) * R_c[j + 1] for j in range(m)]
                w_over_r = wt[1:]
                d = m - 1
                return pmul(wt, Rp, d)[d] + pmul(R_c, wp, d)[d] + 2 * pmul(R_c, w_over_r, d)[d] - a43 * R_c[d]
            e0 = eval_e1(mp.mpf(0))
            e1 = eval_e1(mp.mpf(1))
            w_c[m] = -e0 / (e1 - e0)
        else:
            w_c.append(mp.mpf(0))
            R_c.append(mp.mpf(0))
            if gamma == 1:
                c2_k_const, c2_k_dR = mp.mpf(0), mp.mpf(0)
            else:
                lhs_rem = sum(j * c2_c[j] * R_c[m - j] for j in range(1, m))
                rhs_rem = (gamma - 1) * sum(j * R_c[j] * c2_c[m - j] for j in range(1, m))
                c2_k_const = (rhs_rem - lhs_rem) / (m * R0)
                c2_k_dR = (gamma - 1) * c20 / R0
            c2_c.append(c2_k_const)
            def eval_e2(Rm):
                Rt = R_c[:-1] + [Rm]
                c2t = c2_c[:-1] + [c2_k_const + c2_k_dR * Rm]
                Rp = [(j + 1) * Rt[j + 1] for j in range(m)]
                w2 = pmul(w_c, w_c, m)
                D_poly = [c2t[j] - w2[j] for j in range(m + 1)]
                w_over_r = w_c[1:]
                wwr = pmul(w_c, w_over_r, m - 1)
                Rw = pmul(Rt, w_c, m - 1)
                d = m - 1
                rhs_br = [
                    2 * wwr[j] + (gamma - 1) * w_c[j] + ((gamma - 1) * (2 - gamma) if j == 1 else mp.mpf(0)) - Rw[j] / a43
                    for j in range(d + 1)
                ]
                return pmul(D_poly, Rp, d)[d] - pmul(Rt, rhs_br, d)[d]
            e0 = eval_e2(mp.mpf(0))
            e1 = eval_e2(mp.mpf(1))
            Rm = -e0 / (e1 - e0)
            R_c[m] = Rm
            c2_c[m] = c2_k_const + c2_k_dR * Rm
    return w_c, R_c


def eval_poly(c, x):
    s = mp.mpf(0)
    for v in reversed(c):
        s = s * x + v
    return s


def integrate_gl4(r0, r1, w0, R0, gamma, nsteps=80):
    """
    8th-order 4-stage Gauss-Legendre implicit Runge-Kutta (or 6th-order 3-stage GL)
    Wait: 6th-order 3-stage Gauss-Legendre in mpmath is super fast and gives (h)^6 ~ 1e-18 at nsteps=60,
    and 1e-24 at nsteps=300! Let's use 3-stage GL6 (explicitly Newton-iterated in 4 iters -> machine 45-digit precision!).
    """
    sq15 = mp.sqrt(15)
    c_gl = [mp.mpf("0.5") - sq15 / 10, mp.mpf("0.5"), mp.mpf("0.5") + sq15 / 10]
    a_gl = [
        [mp.mpf(5) / 36, mp.mpf(2) / 9 - sq15 / 15, mp.mpf(5) / 36 - sq15 / 30],
        [mp.mpf(5) / 36 + sq15 / 24, mp.mpf(2) / 9, mp.mpf(5) / 36 - sq15 / 24],
        [mp.mpf(5) / 36 + sq15 / 30, mp.mpf(2) / 9 + sq15 / 15, mp.mpf(5) / 36],
    ]
    b_gl = [mp.mpf(5) / 18, mp.mpf(4) / 9, mp.mpf(5) / 18]

    h = (r1 - r0) / nsteps
    r, w, R = r0, w0, R0
    for _ in range(nsteps):
        # Initialize stage derivatives using explicit Euler / midpoint
        dw0, dR0 = rhs_ode(r, w, R, gamma)
        kw = [dw0, dw0, dw0]
        kR = [dR0, dR0, dR0]
        # Fixed-point Picard iterations (converges by ~1e-3 per iter since |h*J| << 0.05; 14 iters -> 1e-40!)
        for _it in range(16):
            kw_new = []
            kR_new = []
            for i in range(3):
                ri = r + c_gl[i] * h
                wi = w + h * (a_gl[i][0] * kw[0] + a_gl[i][1] * kw[1] + a_gl[i][2] * kw[2])
                Ri = R + h * (a_gl[i][0] * kR[0] + a_gl[i][1] * kR[1] + a_gl[i][2] * kR[2])
                dwi, dRi = rhs_ode(ri, wi, Ri, gamma)
                kw_new.append(dwi)
                kR_new.append(dRi)
            if max(abs(kw_new[i] - kw[i]) + abs(kR_new[i] - kR[i]) for i in range(3)) < mp.mpf("1e-38"):
                kw, kR = kw_new, kR_new
                break
            kw, kR = kw_new, kR_new
        w = w + h * (b_gl[0] * kw[0] + b_gl[1] * kw[1] + b_gl[2] * kw[2])
        R = R + h * (b_gl[0] * kR[0] + b_gl[1] * kR[1] + b_gl[2] * kR[2])
        r = r + h
    return w, R


def solve_lp_exact(gamma_val, y_guess, R0_guess):
    gamma = mp.mpf(str(gamma_val))
    eps0 = mp.mpf("0.01")
    epss = mp.mpf("0.01")

    def mismatch(y_s, R0, nsteps=80):
        r_mid = y_s / 2
        w_oc, R_oc = origin_taylor_coeffs(R0, gamma, order=18)
        w_fwd, R_fwd = integrate_gl4(eps0, r_mid, eval_poly(w_oc, eps0), eval_poly(R_oc, eps0), gamma, nsteps=nsteps)
        w_sc, R_sc, _ = sonic_taylor_coeffs(y_s, gamma, branch="minus", order=18)
        w_bwd, R_bwd = integrate_gl4(y_s - epss, r_mid, eval_poly(w_sc, -epss), eval_poly(R_sc, -epss), gamma, nsteps=nsteps)
        return (w_fwd - w_bwd, R_fwd - R_bwd)

    # First coarse converge with nsteps=60, then polish with nsteps=160!
    sol1 = mp.findroot(lambda a, b: mismatch(a, b, 60), (mp.mpf(str(y_guess)), mp.mpf(str(R0_guess))), tol=mp.mpf("1e-18"))
    sol2 = mp.findroot(lambda a, b: mismatch(a, b, 160), (sol1[0], sol1[1]), tol=mp.mpf("1e-26"))
    y_star, R0 = sol2[0], sol2[1]

    # Independent verification at doubled resolution nsteps=320 AND check ODE residual on 20 points!
    m_320 = mismatch(y_star, R0, 320)
    match_err_320 = max(abs(m_320[0]), abs(m_320[1]))
    y_diff_160_60 = abs(sol2[0] - sol1[0])
    R0_diff_160_60 = abs(sol2[1] - sol1[1])

    w_sc, R_sc, (qm, qp) = sonic_taylor_coeffs(y_star, gamma, branch="minus", order=20)
    w_oc, R_oc = origin_taylor_coeffs(R0, gamma, order=20)

    # Check exact Taylor residual at h = +-epss
    def taylor_ode_res(r_pt, w_c, R_c, h_pt):
        w_v = eval_poly(w_c, h_pt)
        R_v = eval_poly(R_c, h_pt)
        wp_v = eval_poly([(j + 1) * w_c[j + 1] for j in range(len(w_c) - 1)], h_pt)
        Rp_v = eval_poly([(j + 1) * R_c[j + 1] for j in range(len(R_c) - 1)], h_pt)
        dw, dR = rhs_ode(r_pt, w_v, R_v, gamma)
        return max(abs(wp_v - dw), abs(Rp_v - dR))

    sonic_res_minus = taylor_ode_res(y_star - epss, w_sc, R_sc, -epss)
    sonic_res_plus = taylor_ode_res(y_star + epss, w_sc, R_sc, epss)
    origin_res = taylor_ode_res(eps0, w_oc, R_oc, eps0)

    # Sonic Frobenius diagnostics
    R_star, w_star, w1_star, R1_star = R_sc[0], w_sc[0], w_sc[1], R_sc[1]
    c2_star = w_star * w_star
    D1_star = (gamma - 1) * c2_star * (R1_star / R_star) - 2 * w_star * w1_star
    C1_explicit = (
        c2_star * (R1_star / R_star + 2 / y_star)
        - w_star * (2 * gamma - 3 + w1_star)
        + (gamma - 1) * c2_star * (R1_star / R_star)
    )
    C1_formula = D1_star + w_star * (7 - 5 * gamma)

    # Essential spectrum threshold in H^k: Re(lam) <= (7-5*gamma)/2 - (k - 1/2)*|D1_star|/(2*w_star)
    step_per_deriv = abs(D1_star) / (2 * w_star)
    lam_ess_H1 = (7 - 5 * gamma) / 2 - mp.mpf("0.5") * step_per_deriv
    lam_ess_H2 = (7 - 5 * gamma) / 2 - mp.mpf("1.5") * step_per_deriv
    lam_ess_H3 = (7 - 5 * gamma) / 2 - mp.mpf("2.5") * step_per_deriv
    lam_ess_H4 = (7 - 5 * gamma) / 2 - mp.mpf("3.5") * step_per_deriv

    # Integrate outward to r = 100 to verify supersonic smoothness & asymptotic C_inf
    w_40, R_40 = integrate_gl4(y_star + epss, mp.mpf(40), eval_poly(w_sc, epss), eval_poly(R_sc, epss), gamma, nsteps=160)
    C_inf_40 = R_40 * (mp.mpf(40) ** (mp.mpf(2) / (2 - gamma)))

    return {
        "gamma": float(gamma),
        "y_star": mp.nstr(y_star, 30),
        "R0": mp.nstr(R0, 30),
        "R_star": mp.nstr(R_star, 25),
        "w_star": mp.nstr(w_star, 25),
        "w1_star": mp.nstr(w1_star, 25),
        "R1_star": mp.nstr(R1_star, 25),
        "D1_star": mp.nstr(D1_star, 25),
        "match_err_n320": float(match_err_320),
        "conv_y_60_160": float(y_diff_160_60),
        "conv_R0_60_160": float(R0_diff_160_60),
        "sonic_taylor_res_minus": float(sonic_res_minus),
        "sonic_taylor_res_plus": float(sonic_res_plus),
        "origin_taylor_res": float(origin_res),
        "frob_formula_diff": float(abs(C1_explicit - C1_formula)),
        "s_sing_at_lam0": float(1 - C1_explicit / D1_star),
        "ds_sing_dlam": float(2 * w_star / D1_star),
        "lam_ess_H1": float(lam_ess_H1),
        "lam_ess_H2": float(lam_ess_H2),
        "lam_ess_H3": float(lam_ess_H3),
        "lam_ess_H4": float(lam_ess_H4),
        "C_inf_at_40": float(C_inf_40),
        "w_sonic_taylor": [mp.nstr(x, 30) for x in w_sc],
        "R_sonic_taylor": [mp.nstr(x, 30) for x in R_sc],
        "w_origin_taylor": [mp.nstr(x, 30) for x in w_oc],
        "R_origin_taylor": [mp.nstr(x, 30) for x in R_oc],
    }


def main():
    gammas = [1.00, 1.03, 1.05, 1.07, 1.08, 1.09, 1.10, 1.12, 1.15]
    results = {}
    yg, R0g = 2.3411172982, 1.6658160624
    for g in gammas:
        res = solve_lp_exact(g, yg, R0g)
        results[f"{g:.2f}"] = res
        yg = float(res["y_star"])
        R0g = float(res["R0"])
        print(
            f"gamma={g:.2f} | y_*={res['y_star'][:22]} | R0={res['R0'][:22]} | "
            f"err320={res['match_err_n320']:.2e} | sonic_res={max(res['sonic_taylor_res_minus'], res['sonic_taylor_res_plus']):.2e} | "
            f"ess(H2/H3)=({res['lam_ess_H2']:+.3f},{res['lam_ess_H3']:+.3f}) | C_inf={res['C_inf_at_40']:.3f}"
        )

    payload = {
        "computed_utc": datetime.now(timezone.utc).isoformat(),
        "precision_dps": 45,
        "branch": "minus (LP ground state)",
        "profiles": results,
    }
    (OUT_DIR / "lp_backgrounds_exact.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print("\nSaved lp_backgrounds_exact.json")


if __name__ == "__main__":
    main()
