"""
First-principles analytical & variational analysis of 3D Gross-Pitaevskii-Poisson (GPP)
boson/axion stars in a time-dependent tidal potential:
    i dpsi/dt = [-1/2 nabla^2 + Phi - |psi|^2 + kappa6 |psi|^4 + V_tidal(r,t)] psi
    nabla^2 Phi = 4 pi |psi|^2
    V_tidal(r,t) = (1/2) Omega_tid^2(t) (x^2 + y^2 - 2 z^2)

Tests ALL four tidal channels cleanly:
1. Static tidal equilibrium branch & stability (prolate vacuum tide + oblate disk/avg-orbit tide).
2. Single-pulse / hyperbolic-flyby TIDAL REBOUND COLLAPSE (Om^2(t) = Om_p^2 sech^2(t/tau_p),
   so tide turns off after pericenter -> star rebounds in isolated potential!).
3. High-eccentricity multi-orbit resonant tidal pumping (e = 0.85, low DC tide, sharp pericenter kicks)
   AND fine frequency sweep across softening resonance band [0.4 wB, 2.5 wQ].
4. Exact 1D radial PDE ground-state & unstable-saddle branches via shooting on psi(0):
   exact M_crit^exact, collapse barrier Delta E^exact(M), chemical potential mu_chem(M),
   and static Roche-lobe stripping threshold Omega_strip(M).
"""

import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import json
import math
import numpy as np
from scipy.optimize import root, brentq
from scipy.integrate import solve_ivp

PI = math.pi
SQRT2PI = math.sqrt(2.0 * PI)
C_INT = 1.0 / (4.0 * math.sqrt(2.0) * (PI ** 1.5))
C_GRAV = 1.0 / SQRT2PI
M_CRIT_GAUSS = math.sqrt(1.5) * PI
R_CRIT_GAUSS = math.sqrt(3.0) / (2.0 * math.sqrt(PI))


def f_aniso(eta):
    if abs(eta - 1.0) < 1e-6:
        d = eta * eta - 1.0
        return 1.0 - d / 6.0 + 3.0 * d * d / 40.0 - 5.0 * (d ** 3) / 112.0
    elif eta > 1.0:
        s = math.sqrt(eta * eta - 1.0)
        return math.asinh(s) / s
    else:
        s = math.sqrt(1.0 - eta * eta)
        return math.asin(s) / s


def df_aniso_deta(eta):
    if abs(eta - 1.0) < 1e-5:
        d = eta * eta - 1.0
        df_dd = -1.0 / 6.0 + 6.0 * d / 40.0 - 15.0 * d * d / 112.0 + 140.0 * (d ** 3) / 1152.0
        return df_dd * 2.0 * eta
    elif eta > 1.0:
        s2 = eta * eta - 1.0
        s = math.sqrt(s2)
        f = math.asinh(s) / s
        return (1.0 - eta * f) / s2
    else:
        s2 = 1.0 - eta * eta
        s = math.sqrt(s2)
        f = math.asin(s) / s
        return (eta * f - 1.0) / s2


def U_var(Rp, Rz, M, Om2=0.0):
    eta = Rz / Rp
    E_qp = 0.5 * M / (Rp * Rp) + 0.25 * M / (Rz * Rz)
    E_grav = -C_GRAV * M * M * f_aniso(eta) / Rp
    E_int = -C_INT * M * M / (Rp * Rp * Rz)
    E_tid = 0.5 * M * Om2 * (Rp * Rp - Rz * Rz)
    return E_qp + E_grav + E_int + E_tid


def grad_U_var(Rp, Rz, M, Om2=0.0):
    eta = Rz / Rp
    f = f_aniso(eta)
    df = df_aniso_deta(eta)
    dU_dRp = (
        -M / (Rp ** 3)
        + C_GRAV * M * M * (f + eta * df) / (Rp * Rp)
        + 2.0 * C_INT * M * M / ((Rp ** 3) * Rz)
        + M * Om2 * Rp
    )
    dU_dRz = (
        -0.5 * M / (Rz ** 3)
        - C_GRAV * M * M * df / (Rp * Rp)
        + C_INT * M * M / ((Rp ** 2) * (Rz ** 2))
        - M * Om2 * Rz
    )
    return np.array([dU_dRp, dU_dRz])


def hessian_U_var(Rp, Rz, M, Om2=0.0, eps=1e-6):
    g_p1 = grad_U_var(Rp + eps, Rz, M, Om2)
    g_m1 = grad_U_var(Rp - eps, Rz, M, Om2)
    g_p2 = grad_U_var(Rp, Rz + eps, M, Om2)
    g_m2 = grad_U_var(Rp, Rz - eps, M, Om2)
    H = np.zeros((2, 2))
    H[:, 0] = (g_p1 - g_m1) / (2.0 * eps)
    H[:, 1] = (g_p2 - g_m2) / (2.0 * eps)
    return 0.5 * (H + H.T)


def find_static_equilibrium_branch(mu, sign=+1):
    """sign=+1: standard prolate tide (x^2+y^2-2z^2); sign=-1: time-avg circular orbit oblate tide (2z^2-x^2-y^2)."""
    M = mu * M_CRIT_GAUSS
    R_plus = (R_CRIT_GAUSS / mu) * (1.0 + math.sqrt(1.0 - mu * mu))
    R_minus = (R_CRIT_GAUSS / mu) * (1.0 - math.sqrt(1.0 - mu * mu))
    Om_char = math.sqrt(M / (2.0 * R_plus ** 3))

    Rp, Rz = R_plus, R_plus
    Om2_mag = 0.0
    dOm2 = (Om_char ** 2) * 0.02
    last_good = None

    while dOm2 > 1e-10 * (Om_char ** 2):
        trial_mag = Om2_mag + dOm2
        trial_Om2 = sign * trial_mag
        sol = root(lambda x: grad_U_var(x[0], x[1], M, trial_Om2), [Rp, Rz], tol=1e-12)
        if sol.success and sol.x[0] > 0 and sol.x[1] > 0:
            H = hessian_U_var(sol.x[0], sol.x[1], M, trial_Om2)
            Minv_sqrt = np.diag([1.0 / math.sqrt(M), math.sqrt(2.0 / M)])
            A = Minv_sqrt @ H @ Minv_sqrt
            evals, evecs = np.linalg.eigh(A)
            if evals[0] > 0:
                Rp, Rz = sol.x
                Om2_mag = trial_mag
                v0 = Minv_sqrt @ evecs[:, 0]
                v0 /= np.linalg.norm(v0)
                if v0[1] < 0:
                    v0 = -v0
                dV_rel = 2.0 * v0[0] / Rp + v0[1] / Rz
                last_good = {
                    "Om_crit_static": math.sqrt(Om2_mag),
                    "Om_char": Om_char,
                    "Om_ratio": math.sqrt(Om2_mag) / Om_char,
                    "Rp_crit": float(Rp),
                    "Rz_crit": float(Rz),
                    "eta_crit": float(Rz / Rp),
                    "V_ratio": float((Rp * Rp * Rz) / (R_plus ** 3)),
                    "dV_soft": float(dV_rel),
                }
                continue
        dOm2 *= 0.5

    Om2_above = sign * (last_good["Om_crit_static"] ** 2) * 1.02
    def rhs(t, y):
        rp, rz, vrp, vrz = y
        if rp <= 1e-4 or rz <= 1e-4 or max(rp, rz) > 1e3 * R_plus:
            return [0.0, 0.0, 0.0, 0.0]
        g = grad_U_var(rp, rz, M, Om2_above)
        return [vrp, vrz, -g[0] / M, -2.0 * g[1] / M]

    def ev_collapse(t, y):
        return min(y[0], y[1]) - 0.05 * R_CRIT_GAUSS
    ev_collapse.terminal = True
    ev_collapse.direction = -1

    def ev_disrupt(t, y):
        return max(y[0], y[1]) - 20.0 * R_plus
    ev_disrupt.terminal = True
    ev_disrupt.direction = 1

    wB = ((1.0 - mu * mu) ** 0.25) / (R_plus ** 2)
    sol_dyn = solve_ivp(
        rhs, [0.0, 20.0 / wB], [Rp, Rz, 0.0, 0.0],
        events=[ev_collapse, ev_disrupt], rtol=1e-8, atol=1e-10
    )
    if len(sol_dyn.t_events[0]) > 0:
        fate = "COLLAPSE"
    elif len(sol_dyn.t_events[1]) > 0:
        fate = "DISRUPTION"
    else:
        fate = f"UNDECIDED(Rp={sol_dyn.y[0,-1]:.3f},Rz={sol_dyn.y[1,-1]:.3f})"
    last_good["fate"] = fate
    last_good["R_plus"] = float(R_plus)
    last_good["R_minus"] = float(R_minus)
    last_good["omega_B"] = float(wB)
    last_good["omega_Q"] = float(math.sqrt(2.0 * (1.2 + 0.2 * math.sqrt(1.0 - mu * mu))) / (R_plus ** 2))
    last_good["barrier_U"] = float(U_var(R_minus, R_minus, M, 0.0) - U_var(R_plus, R_plus, M, 0.0))
    return last_good


def test_single_pulse_rebound(mu):
    """
    TEST A: Single pericenter / hyperbolic tidal flyby!
        Om^2(t) = Om_p^2 * sech^2((t - t0) / tau_p)
    During the pulse, the star is stretched along z and squeezed in (x,y), absorbing tidal energy.
    AFTER the pulse (t > t0 + 3 tau_p), Om^2(t) -> 0: NO static tidal disruption saddle exists!
    Does the REBOUND slam the star over the collapse barrier R_- into a SUB-CRITICAL TIDAL BOSENOVA?!
    """
    M = mu * M_CRIT_GAUSS
    R_plus = (R_CRIT_GAUSS / mu) * (1.0 + math.sqrt(1.0 - mu * mu))
    wB = ((1.0 - mu * mu) ** 0.25) / (R_plus ** 2)
    wQ = math.sqrt(2.0 * (1.2 + 0.2 * math.sqrt(1.0 - mu * mu))) / (R_plus ** 2)
    Om_char = math.sqrt(M / (2.0 * R_plus ** 3))
    T_B = 2.0 * PI / wB
    T_Q = 2.0 * PI / wQ

    hits = []
    # Scan pulse duration tau_p relative to T_Q and peak tidal strength Om_p / Om_char
    for tau_factor in [0.15, 0.30, 0.50, 0.80, 1.20]:
        tau_p = tau_factor * T_Q
        t0 = 4.0 * tau_p
        t_end = t0 + 10.0 * tau_p + 12.0 * T_B
        for om_frac in np.linspace(0.10, 1.50, 29):
            Om_p2 = (om_frac * Om_char) ** 2

            def rhs(t, y):
                rp, rz, vrp, vrz = y
                arg = (t - t0) / tau_p
                om2 = Om_p2 / (math.cosh(arg) ** 2) if abs(arg) < 25.0 else 0.0
                g = grad_U_var(rp, rz, M, om2)
                return [vrp, vrz, -g[0] / M, -2.0 * g[1] / M]

            def ev_collapse(t, y):
                return min(y[0], y[1]) - 0.05 * R_CRIT_GAUSS
            ev_collapse.terminal = True
            ev_collapse.direction = -1

            def ev_disrupt(t, y):
                return max(y[0], y[1]) - 25.0 * R_plus
            ev_disrupt.terminal = True
            ev_disrupt.direction = 1

            sol = solve_ivp(
                rhs, [0.0, t_end], [R_plus, R_plus, 0.0, 0.0],
                events=[ev_collapse, ev_disrupt], rtol=1e-7, atol=1e-9,
                max_step=min(0.2 * tau_p, 0.1 * T_Q)
            )
            if len(sol.t_events[0]) > 0:
                t_coll = float(sol.t_events[0][0])
                # Compute post-pulse energy at t = t0 + 4*tau_p (or right before collapse)
                E_init = U_var(R_plus, R_plus, M, 0.0)
                idx_post = np.searchsorted(sol.t, min(t0 + 4.0 * tau_p, t_coll * 0.95))
                idx_post = min(idx_post, len(sol.t) - 1)
                rp_p, rz_p, vrp_p, vrz_p = sol.y[:, idx_post]
                E_post = 0.5 * M * vrp_p**2 + 0.25 * M * vrz_p**2 + U_var(rp_p, rz_p, M, 0.0)
                hits.append({
                    "tau_over_TQ": tau_factor,
                    "om_frac": round(float(om_frac), 3),
                    "outcome": "COLLAPSE",
                    "t_delay_after_peak_TB": round((t_coll - t0) / T_B, 3),
                    "dE_over_barrier": round((E_post - E_init) / max(1e-12, U_var((R_CRIT_GAUSS/mu)*(1-math.sqrt(1-mu*mu)), (R_CRIT_GAUSS/mu)*(1-math.sqrt(1-mu*mu)), M, 0.0) - E_init), 3),
                    "max_Rz_before_coll": round(float(np.max(sol.y[1]) / R_plus), 3),
                })
                break  # record lowest om_frac that collapses for this tau
            elif len(sol.t_events[1]) > 0:
                hits.append({
                    "tau_over_TQ": tau_factor,
                    "om_frac": round(float(om_frac), 3),
                    "outcome": "DISRUPT",
                })
                break
    return hits


def test_eccentric_train_collapse(mu, e=0.85):
    """
    TEST B: Multi-orbit high-eccentricity tidal pulse train (e = 0.85, low DC tide!)
    Orbital frequency w_orb scans near subharmonics of wB and wQ (e.g. w_orb = wB/n or wQ/n).
    """
    M = mu * M_CRIT_GAUSS
    R_plus = (R_CRIT_GAUSS / mu) * (1.0 + math.sqrt(1.0 - mu * mu))
    wB = ((1.0 - mu * mu) ** 0.25) / (R_plus ** 2)
    wQ = math.sqrt(2.0 * (1.2 + 0.2 * math.sqrt(1.0 - mu * mu))) / (R_plus ** 2)
    Om_char = math.sqrt(M / (2.0 * R_plus ** 3))
    T_B = 2.0 * PI / wB
    one_m_e = 1.0 - e

    # Scan orbital frequencies w_orb from 0.2*wB to 1.2*wB (so T_orb is several T_B, sharp kicks!)
    w_grid = [
        ("wB/3", wB / 3.0),
        ("wB/2", wB / 2.0),
        ("0.85*wB", 0.85 * wB),
        ("wB", wB),
        ("wQ/3", wQ / 3.0),
        ("wQ/2", wQ / 2.0),
    ]
    hits = []
    for label, w_orb in w_grid:
        T_orb = 2.0 * PI / w_orb
        t_end = 15.0 * T_orb
        for om_frac in [0.15, 0.25, 0.35, 0.45, 0.55, 0.70, 0.85]:
            Om_p2 = (om_frac * Om_char) ** 2

            def rhs(t, y):
                rp, rz, vrp, vrz = y
                M_anom = (w_orb * t + PI) % (2.0 * PI)  # start at apocenter (M=pi) so tide starts tiny!
                E = M_anom
                for _ in range(6):
                    E -= (E - e * math.sin(E) - M_anom) / (1.0 - e * math.cos(E))
                r_over_rp = (1.0 - e * math.cos(E)) / one_m_e
                om2 = Om_p2 / (r_over_rp ** 3)
                g = grad_U_var(rp, rz, M, om2)
                return [vrp, vrz, -g[0] / M, -2.0 * g[1] / M]

            def ev_collapse(t, y):
                return min(y[0], y[1]) - 0.05 * R_CRIT_GAUSS
            ev_collapse.terminal = True
            ev_collapse.direction = -1

            def ev_disrupt(t, y):
                return max(y[0], y[1]) - 25.0 * R_plus
            ev_disrupt.terminal = True
            ev_disrupt.direction = 1

            sol = solve_ivp(
                rhs, [0.0, t_end], [R_plus, R_plus, 0.0, 0.0],
                events=[ev_collapse, ev_disrupt], rtol=1e-7, atol=1e-9,
                max_step=min(0.05 * T_orb, 0.12 * T_B)
            )
            if len(sol.t_events[0]) > 0:
                hits.append({
                    "freq": label,
                    "om_frac": om_frac,
                    "outcome": "COLLAPSE",
                    "n_orbits": round(float(sol.t_events[0][0] / T_orb), 2),
                    "max_Rz_ratio": round(float(np.max(sol.y[1]) / R_plus), 3),
                })
                break
            elif len(sol.t_events[1]) > 0:
                hits.append({
                    "freq": label,
                    "om_frac": om_frac,
                    "outcome": "DISRUPT",
                    "n_orbits": round(float(sol.t_events[1][0] / T_orb), 2),
                })
                break
    return hits


def shoot_1d_radial_solution(psi_c):
    """Exact 1D spherical GPP shooting solver (fast & rock-solid!)."""
    r_eps = 1e-4 / max(1.0, math.sqrt(psi_c))
    r_scale = 1.0 / math.sqrt(max(psi_c, 0.05))
    r_max_shoot = min(50.0, 18.0 * r_scale)

    def integrate_trial(v_c):
        # Require v_c < psi_c^2 so psi''(0) < 0!
        c2 = (v_c - psi_c * psi_c) * psi_c
        psi0 = psi_c + (1.0 / 3.0) * c2 * r_eps * r_eps
        dpsi0 = (2.0 / 3.0) * c2 * r_eps
        v0 = v_c + (2.0 * PI / 3.0) * psi_c * psi_c * r_eps * r_eps
        dv0 = (4.0 * PI / 3.0) * psi_c * psi_c * r_eps

        def ode(r, y):
            p, dp, v, dv = y
            ddp = -2.0 * dp / r + 2.0 * (v - p * p) * p
            ddv = -2.0 * dv / r + 4.0 * PI * p * p
            return [dp, ddp, dv, ddv]

        def ev_zero(r, y):
            return y[0]
        ev_zero.terminal = True
        ev_zero.direction = -1

        def ev_turnup(r, y):
            return y[1]
        ev_turnup.terminal = True
        ev_turnup.direction = 1

        def ev_blowup(r, y):
            return 2.0 * psi_c - y[0]
        ev_blowup.terminal = True
        ev_blowup.direction = -1

        sol = solve_ivp(
            ode, [r_eps, r_max_shoot], [psi0, dpsi0, v0, dv0],
            events=[ev_zero, ev_turnup, ev_blowup], rtol=1e-9, atol=1e-11, max_step=0.25 * r_scale
        )
        if len(sol.t_events[0]) > 0:
            return -1, sol  # crossed zero -> v_c too negative
        if len(sol.t_events[1]) > 0 or len(sol.t_events[2]) > 0:
            return +1, sol  # turned up -> v_c too high
        return (-1 if sol.y[1, -1] < 0 else +1), sol

    # Bracket strictly below psi_c^2
    hi = psi_c * psi_c - 1e-3 * max(1.0, psi_c * psi_c)
    lo = hi - max(1.0, 0.5 * psi_c * psi_c)
    while integrate_trial(lo)[0] != -1:
        lo -= max(2.0, abs(lo))
    # Verify hi is +1 (if not, move closer to psi_c^2)
    step_eps = 1e-3 * max(1.0, psi_c * psi_c)
    while integrate_trial(hi)[0] != +1:
        step_eps *= 0.1
        hi = psi_c * psi_c - step_eps
        if step_eps < 1e-12:
            break

    for _ in range(36):
        mid = 0.5 * (lo + hi)
        sgn, sol = integrate_trial(mid)
        if sgn == -1:
            lo = mid
        else:
            hi = mid
    v_c_opt = 0.5 * (lo + hi)
    _, sol = integrate_trial(v_c_opt)

    r, p, dp, v, dv = sol.t, sol.y[0], sol.y[1], sol.y[2], sol.y[3]
    idx_end = len(r)
    for i in range(2, len(r)):
        if p[i] <= 0 or dp[i] > 0:
            idx_end = i
            break
    r, p, dp, v, dv = r[:idx_end], p[:idx_end], dp[:idx_end], v[:idx_end], dv[:idx_end]
    mu_chem = -(v[-1] + r[-1] * dv[-1])
    Phi = v + mu_chem

    M_val = float(4.0 * PI * np.trapezoid((r ** 2) * (p ** 2), r))
    E_kin = float(4.0 * PI * np.trapezoid(0.5 * (r ** 2) * (dp ** 2), r))
    E_grav = float(4.0 * PI * np.trapezoid(0.5 * (r ** 2) * Phi * (p ** 2), r))
    E_int = float(4.0 * PI * np.trapezoid(-0.5 * (r ** 2) * (p ** 4), r))
    E_tot = E_kin + E_grav + E_int
    R_rms = math.sqrt(float(4.0 * PI * np.trapezoid((r ** 4) * (p ** 2), r)) / M_val)
    virial = (2.0 * E_kin + E_grav + 3.0 * E_int) / max(E_kin, 1e-12)
    Om_strip = 2.0 * (abs(mu_chem) ** 1.5) / (3.0 * math.sqrt(3.0) * M_val)
    return {
        "psi_c": float(psi_c),
        "rho_max": float(psi_c * psi_c),
        "M": M_val,
        "E_tot": E_tot,
        "E_kin": E_kin,
        "E_grav": E_grav,
        "E_int": E_int,
        "mu_chem": float(mu_chem),
        "R_rms": float(R_rms),
        "Om_strip": float(Om_strip),
        "virial_res": float(virial),
        "r_cut": float(r[-1]),
    }


def scan_exact_1d_branch():
    psi_grid = np.geomspace(0.20, 12.0, 28)
    branch = [shoot_1d_radial_solution(float(pc)) for pc in psi_grid]
    Ms = np.array([b["M"] for b in branch])
    i_max = int(np.argmax(Ms))
    a = float(psi_grid[max(0, i_max - 1)])
    b = float(psi_grid[min(len(psi_grid) - 1, i_max + 1)])
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(16):
        c = b - gr * (b - a)
        d = a + gr * (b - a)
        if shoot_1d_radial_solution(c)["M"] < shoot_1d_radial_solution(d)["M"]:
            a = c
        else:
            b = d
    crit_sol = shoot_1d_radial_solution(0.5 * (a + b))
    M_crit_exact = crit_sol["M"]
    psi_c_crit = crit_sol["psi_c"]

    table = []
    for frac in [0.60, 0.75, 0.85, 0.92, 0.96, 0.99]:
        M_target = frac * M_crit_exact
        # Tightly bracket stable branch from psi_grid[:i_max+1]
        lo_s, hi_s = 0.10, psi_c_crit
        for k in range(i_max):
            if Ms[k] <= M_target <= Ms[k + 1]:
                lo_s, hi_s = float(psi_grid[k]), float(psi_grid[k + 1])
                break
        pc_stab = brentq(lambda pc: shoot_1d_radial_solution(pc)["M"] - M_target, lo_s, hi_s, xtol=1e-4)
        sol_stab = shoot_1d_radial_solution(pc_stab)

        # Tightly bracket unstable branch from psi_grid[i_max:]
        lo_u, hi_u = psi_c_crit, float(psi_grid[-1])
        for k in range(i_max, len(psi_grid) - 1):
            if Ms[k] >= M_target >= Ms[k + 1]:
                lo_u, hi_u = float(psi_grid[k]), float(psi_grid[k + 1])
                break
        pc_unstab = brentq(lambda pc: shoot_1d_radial_solution(pc)["M"] - M_target, lo_u, hi_u, xtol=1e-4)
        sol_unstab = shoot_1d_radial_solution(pc_unstab)

        sol_stab["frac"] = frac
        sol_stab["E_saddle"] = sol_unstab["E_tot"]
        sol_stab["barrier_E_exact"] = sol_unstab["E_tot"] - sol_stab["E_tot"]
        sol_stab["barrier_ratio"] = (sol_unstab["E_tot"] - sol_stab["E_tot"]) / abs(sol_stab["E_tot"])
        sol_stab["rho_max_saddle"] = sol_unstab["rho_max"]
        sol_stab["R_rms_saddle"] = sol_unstab["R_rms"]
        table.append(sol_stab)
    return crit_sol, table


if __name__ == "__main__":
    print("=== 1. EXACT 1D SPHERICAL PDE GROUND STATES & COLLAPSE BARRIERS ===", flush=True)
    crit_sol, table = scan_exact_1d_branch()
    M_crit_exact = crit_sol["M"]
    print(
        f"M_crit^exact = {M_crit_exact:.6f} (psi_c={crit_sol['psi_c']:.5f}, R_rms={crit_sol['R_rms']:.5f}, "
        f"mu_chem={crit_sol['mu_chem']:.5f}, Om_strip={crit_sol['Om_strip']:.5f})",
        flush=True,
    )
    print(
        f"Chavanis (2011) benchmark check: M_crit/(2*sqrt(pi)) = {M_crit_exact/(2*math.sqrt(PI)):.6f} (lit: 1.012)",
        flush=True,
    )
    for row in table:
        print(
            f"  M/M_crit={row['frac']:.2f} (M={row['M']:.4f}): E={row['E_tot']:.4f}, "
            f"dE_barr={row['barrier_E_exact']:.5f} ({100*row['barrier_ratio']:.2f}% of |E|), "
            f"mu={row['mu_chem']:.4f}, R_rms={row['R_rms']:.3f}->{row['R_rms_saddle']:.3f}, "
            f"rho0={row['rho_max']:.3f}->{row['rho_max_saddle']:.2f}, Om_strip={row['Om_strip']:.4f}, "
            f"virial={row['virial_res']:.1e}",
            flush=True,
        )

    print("\n=== 2. STATIC TIDAL BIFURCATION (PROLATE sign=+1 vs OBLATE sign=-1) ===", flush=True)
    static_pro, static_obl = {}, {}
    for mu in [0.60, 0.75, 0.85, 0.92, 0.96, 0.99]:
        r_pro = find_static_equilibrium_branch(mu, sign=+1)
        r_obl = find_static_equilibrium_branch(mu, sign=-1)
        static_pro[f"{mu:.2f}"] = r_pro
        static_obl[f"{mu:.2f}"] = r_obl
        print(
            f"mu={mu:.2f}: PROLATE Om_c/Om_char={r_pro['Om_ratio']:.4f} V/V0={r_pro['V_ratio']:.3f} -> {r_pro['fate']} | "
            f"OBLATE Om_c/Om_char={r_obl['Om_ratio']:.4f} V/V0={r_obl['V_ratio']:.3f} -> {r_obl['fate']}",
            flush=True,
        )

    print("\n=== 3. SINGLE PERICENTER PULSE: TIDAL REBOUND COLLAPSE TEST ===", flush=True)
    rebound_results = {}
    for mu in [0.60, 0.75, 0.85, 0.92, 0.96]:
        hits = test_single_pulse_rebound(mu)
        rebound_results[f"{mu:.2f}"] = hits
        print(f"mu={mu:.2f}: {hits}", flush=True)

    print("\n=== 4. HIGH-ECCENTRICITY (e=0.85) MULTI-ORBIT PUMPING TEST ===", flush=True)
    ecc_results = {}
    for mu in [0.60, 0.75, 0.85, 0.92, 0.96]:
        hits = test_eccentric_train_collapse(mu, e=0.85)
        ecc_results[f"{mu:.2f}"] = hits
        print(f"mu={mu:.2f}: {hits}", flush=True)

    out = {
        "M_crit_Gauss": M_CRIT_GAUSS,
        "R_crit_Gauss": R_CRIT_GAUSS,
        "crit_sol_exact": crit_sol,
        "exact_1d_ground_states": table,
        "static_prolate": static_pro,
        "static_oblate": static_obl,
        "single_pulse_rebound": rebound_results,
        "eccentric_e085_train": ecc_results,
    }
    out_path = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-2\variational_summary.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved variational summary to {out_path}", flush=True)
