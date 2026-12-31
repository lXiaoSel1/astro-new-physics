"""
Seat B4 (Blind Red Team Adversary) - Track B
Script 1B: Fast, NaN-free Precision Follow-ups on:
  1. Exact M_crit(Ot2) curve (does static harmonic tide RAISE M_crit above 1.0?)
  2. Exact 3D Co-rotating Roche & Oblate (orbit-averaged) Harmonic Tidal Potential
  3. High-resolution phase diagram of Impulsive Kick (Loophole 1D) & Eccentric Resonance (Loophole 1E)

CPU only, max 4 threads, RAM < 2 GB.
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import numpy as np
from scipy.optimize import root
from scipy.integrate import solve_ivp
import json, time

from virial_roche_audit import E_and_grad, hessian_2d

def safe_grad_log(uv, mu, Ot2, mode="tidal"):
    x = np.exp(np.clip(uv[0], -8.0, 8.0))
    z = np.exp(np.clip(uv[1], -8.0, 8.0))
    _, g = E_and_grad(x, z, mu, Ot2, mode)
    return np.array([g[0] * x, g[1] * z])

def fast_integrate_2d(mu, x0, z0, vx0, vz0, Ot2_func, t_max=150.0):
    Rp = (1.0 + np.sqrt(max(0.0, 1.0 - mu*mu))) / mu
    z_disrupt = max(25.0, 12.0 * Rp)

    def rhs(t, y):
        x, z, vx, vz = y
        if x < 0.05 or z < 0.05 or x > 500.0 or z > 500.0:
            return [0.0, 0.0, 0.0, 0.0]
        _, g = E_and_grad(x, z, mu, Ot2_func(t), "tidal")
        return [vx, vz, -g[0], -2.0 * g[1]]

    def ev_collapse(t, y):
        return y[0]*y[0]*y[1] - 0.10
    ev_collapse.terminal = True
    ev_collapse.direction = -1

    def ev_disrupt(t, y):
        return z_disrupt - max(y[0], y[1])
    ev_disrupt.terminal = True
    ev_disrupt.direction = -1

    sol = solve_ivp(rhs, [0.0, t_max], [x0, z0, vx0, vz0], method="RK45",
                    events=[ev_collapse, ev_disrupt], rtol=1e-6, atol=1e-8, max_step=1.0)
    if len(sol.t_events[0]) > 0:
        return "COLLAPSE", float(sol.t_events[0][0])
    elif len(sol.t_events[1]) > 0:
        return "DISRUPT", float(sol.t_events[1][0])
    else:
        return "BOUND", float(sol.t[-1])

def trace_M_crit_vs_Ot2():
    print("=== 1. EXACT CRITICAL MASS SHIFT M_crit(Ot2) / M_crit(0) ===", flush=True)
    results = {"prolate_tidal": [], "oblate_orbit_avg": []}
    for label, sign in [("prolate_tidal", +1.0), ("oblate_orbit_avg", -1.0)]:
        print(f"\n  [{label}] (sign = {sign:+.0f}):", flush=True)
        for Ot2_mag in [0.001, 0.003, 0.006, 0.010, 0.015, 0.020, 0.025, 0.030, 0.035]:
            Ot2 = sign * Ot2_mag
            # Start at mu = 0.90, ramp Ot2 from 0 to Ot2 in log-radii
            mu = 0.90
            Rp = (1.0 + np.sqrt(1.0 - mu*mu)) / mu
            uv = np.array([np.log(Rp), np.log(Rp)])
            ok_init = True
            for f in np.linspace(0.05, 1.0, 30):
                sol = root(safe_grad_log, uv, args=(mu, f*Ot2, "tidal"), tol=1e-11)
                if not sol.success:
                    ok_init = False
                    break
                x, z = np.exp(sol.x[0]), np.exp(sol.x[1])
                H = hessian_2d(x, z, mu, f*Ot2, "tidal")
                if np.linalg.eigvalsh(H)[0] <= 1e-10:
                    ok_init = False
                    break
                uv = sol.x
            if not ok_init:
                # Try starting closer to mu = 0.98 where star is more compact!
                mu = 0.98
                Rp = (1.0 + np.sqrt(1.0 - mu*mu)) / mu
                uv = np.array([np.log(Rp), np.log(Rp)])
                ok_init = True
                for f in np.linspace(0.05, 1.0, 40):
                    sol = root(safe_grad_log, uv, args=(mu, f*Ot2, "tidal"), tol=1e-11)
                    if not sol.success:
                        ok_init = False; break
                    x, z = np.exp(sol.x[0]), np.exp(sol.x[1])
                    H = hessian_2d(x, z, mu, f*Ot2, "tidal")
                    if np.linalg.eigvalsh(H)[0] <= 1e-10:
                        ok_init = False; break
                    uv = sol.x
            if not ok_init:
                print(f"    Ot2={Ot2:+.4f}: no stable equilibrium found (disrupted even at mu=0.98)", flush=True)
                continue

            # Continue UPWARD in mu until Hessian loses positive definiteness!
            dmu = 0.005
            x, z = np.exp(uv[0]), np.exp(uv[1])
            last_good = (mu, x, z)
            for _ in range(400):
                mu_try = mu + dmu
                sol = root(safe_grad_log, uv, args=(mu_try, Ot2, "tidal"), tol=1e-11)
                ok = False
                if sol.success:
                    xt, zt = np.exp(sol.x[0]), np.exp(sol.x[1])
                    if 0.05 < xt < 100 and 0.05 < zt < 100:
                        H = hessian_2d(xt, zt, mu_try, Ot2, "tidal")
                        if np.linalg.eigvalsh(H)[0] > 1e-10:
                            ok = True
                            mu, uv, x, z = mu_try, sol.x, xt, zt
                            last_good = (mu, x, z)
                if not ok:
                    dmu *= 0.5
                    if dmu < 1e-6:
                        break
            mu_max, xm, zm = last_good
            rho_m = 1.0 / (xm*xm*zm)
            print(f"    Ot2={Ot2:+.4f}: M_crit(Ot2)/M_crit(0) = {mu_max:.6f} (shift = {(mu_max-1)*100:+.4f}%) | (x,z)=({xm:.4f},{zm:.4f}) | rho_c/rho_crit0={rho_m:.4f}", flush=True)
            results[label].append({"Ot2": Ot2, "mu_max": float(mu_max), "x": float(xm), "z": float(zm), "rho_rel": float(rho_m)})
    return results

def exact_3d_roche_audit():
    print("\n=== 2. EXACT 3D TRIAXIAL CO-ROTATING ROCHE AUDIT ===", flush=True)
    th, w_th = np.polynomial.legendre.leggauss(48)
    th = 0.25 * np.pi * (th + 1.0)
    w_th = 0.25 * np.pi * w_th
    u_q = np.tan(th)**2
    jac = 2.0 * np.tan(th) / (np.cos(th)**2)
    wq = 0.5 * w_th * jac

    def grad_3d_raw(v, mu, Ot2, pot_type):
        x, y, z = v
        denom = np.sqrt((u_q + x*x) * (u_q + y*y) * (u_q + z*z))
        dW_dx = np.sum(wq * x / ((u_q + x*x) * denom))
        dW_dy = np.sum(wq * y / ((u_q + y*y) * denom))
        dW_dz = np.sum(wq * z / ((u_q + z*z) * denom))
        if pot_type == "pure_tidal":
            dV = np.array([Ot2 * x, Ot2 * y, -2.0 * Ot2 * z])
        elif pot_type == "corotating_roche":
            dV = np.array([0.0, Ot2 * y, -3.0 * Ot2 * z])
        elif pot_type == "oblate_orbit_avg":
            dV = np.array([-0.5 * Ot2 * x, Ot2 * y, -0.5 * Ot2 * z])
        return np.array([
            -2.0/(3.0*mu*x**3) + dW_dx + 1.0/(3.0*x*x*y*z) + dV[0],
            -2.0/(3.0*mu*y**3) + dW_dy + 1.0/(3.0*x*y*y*z) + dV[1],
            -2.0/(3.0*mu*z**3) + dW_dz + 1.0/(3.0*x*y*z*z) + dV[2],
        ])

    def grad_3d_log(u, mu, Ot2, pot_type):
        v = np.exp(np.clip(u, -8.0, 8.0))
        return grad_3d_raw(v, mu, Ot2, pot_type) * v

    def hess_3d(v, mu, Ot2, pot_type, h=1e-5):
        H = np.zeros((3, 3))
        for i in range(3):
            ei = np.zeros(3); ei[i] = h
            H[:, i] = (grad_3d_raw(v+ei, mu, Ot2, pot_type) - grad_3d_raw(v-ei, mu, Ot2, pot_type)) / (2*h)
        return 0.5*(H + H.T)

    out = {}
    for mu in [0.70, 0.90, 0.95, 0.99]:
        Rp = (1.0 + np.sqrt(1.0 - mu*mu)) / mu
        out[str(mu)] = {}
        for pt in ["pure_tidal", "corotating_roche", "oblate_orbit_avg"]:
            u = np.array([np.log(Rp)]*3)
            Ot2 = 0.0
            step = 0.005 / (Rp**3)
            last = (0.0, np.array([Rp, Rp, Rp]), 1.0)
            rho_max = 1.0
            for _ in range(400):
                Ot2_try = Ot2 + step
                sol = root(grad_3d_log, u, args=(mu, Ot2_try, pt), tol=1e-11)
                if sol.success:
                    vt = np.exp(sol.x)
                    if np.all(vt > 0.05) and np.all(vt < 50.0):
                        H = hess_3d(vt, mu, Ot2_try, pt)
                        if np.linalg.eigvalsh(H)[0] > 1e-9:
                            Ot2 = Ot2_try
                            u = sol.x
                            rho_rel = (Rp**3) / (vt[0]*vt[1]*vt[2])
                            rho_max = max(rho_max, rho_rel)
                            last = (Ot2, vt.copy(), rho_rel)
                            continue
                step *= 0.5
                if step < 1e-8 / (Rp**3):
                    break
            Ot2_c, vc, rc = last
            print(f"  mu={mu:.2f} | {pt:16s} | Ot2_c={Ot2_c:.6f} | RocheP={2*Ot2_c*Rp**3:.4f} | xyz={np.round(vc,3)} | rho_c/rho0={rc:.4f} (max={rho_max:.4f})", flush=True)
            out[str(mu)][pt] = {"Ot2_c": float(Ot2_c), "roche_param": float(2*Ot2_c*Rp**3), "xyz": vc.tolist(), "rho_rel": float(rc), "rho_max": float(rho_max)}
    return out

def fine_impulsive_and_eccentric_scan():
    t0 = time.time()
    print("\n=== 3A. HIGH-RES IMPULSIVE KICK PHASE DIAGRAM (Loophole 1D) ===", flush=True)
    imp_map = {}
    for mu in [0.80, 0.85, 0.90, 0.93, 0.95, 0.97, 0.98, 0.99, 0.995]:
        Rp = (1.0 + np.sqrt(1.0 - mu*mu)) / mu
        om_nat = Rp**(-1.5)
        f_grid = np.linspace(0.05, 0.65, 121) # df = 0.005!
        coll, disr = [], []
        for f_eta in f_grid:
            eta = f_eta * om_nat
            st, tev = fast_integrate_2d(mu, Rp, Rp, -eta*Rp, +2.0*eta*Rp, lambda t: 0.0, t_max=100.0*Rp**1.5)
            if st == "COLLAPSE":
                coll.append(round(float(f_eta), 4))
            elif st == "DISRUPT":
                disr.append(round(float(f_eta), 4))
        c_str = f"[{min(coll):.3f}, {max(coll):.3f}] (n={len(coll)}/{len(f_grid)}, w={max(coll)-min(coll):.3f})" if coll else "NONE (0)"
        d_str = f"min={min(disr):.3f}" if disr else "NONE"
        print(f"  mu={mu:.3f}: COLLAPSE={c_str:42s} | DISRUPT {d_str}", flush=True)
        imp_map[str(mu)] = {"collapse_pts": coll, "disrupt_min": min(disr) if disr else None}

    print(f"  [Impulsive scan took {time.time()-t0:.1f}s]", flush=True)
    t1 = time.time()
    print("\n=== 3B. WIDE FREQUENCY SWEEP OF HARMONIC TIDAL DRIVING (mu=0.95, 0.98, 0.99) ===", flush=True)
    freq_map = {}
    for mu in [0.95, 0.98, 0.99]:
        Rp = (1.0 + np.sqrt(1.0 - mu*mu)) / mu
        H0 = hessian_2d(Rp, Rp, mu, 0.0, "tidal")
        w2_eigs, _ = np.linalg.eig(np.diag([1.0, 2.0]) @ H0)
        w0 = float(np.sqrt(min(w2_eigs.real)))
        w2 = float(np.sqrt(max(w2_eigs.real)))
        Ot2_roche = {0.95: 0.01495, 0.98: 0.01995, 0.99: 0.02244}[mu]
        coll_hits = []
        disr_hits = 0
        total_runs = 0
        for shape, power in [("sine", 1), ("ecc_pulse_p6", 6)]:
            for w_mult in np.linspace(0.5, 4.0, 15):
                w_d = w_mult * w0
                for amp_frac in [0.6, 1.0, 1.8, 3.0]:
                    total_runs += 1
                    amp = amp_frac * Ot2_roche
                    t_max = min(250.0, 20.0 * 2*np.pi / w_d)
                    st, tev = fast_integrate_2d(
                        mu, Rp, Rp, 0.0, 0.0,
                        lambda t, a=amp, w=w_d, p=power: a * (0.5 * (1.0 - np.cos(w * t)))**p,
                        t_max=t_max
                    )
                    if st == "COLLAPSE":
                        coll_hits.append((shape, round(float(w_mult), 2), amp_frac, round(tev*w_d/(2*np.pi), 2)))
                    elif st == "DISRUPT":
                        disr_hits += 1
        print(f"  mu={mu:.2f} (w0={w0:.3f}, w2={w2:.3f}): {len(coll_hits)}/{total_runs} COLLAPSE | {disr_hits}/{total_runs} DISRUPT", flush=True)
        if coll_hits:
            print(f"    Collapse hits (shape, w/w0, amp/Ot2_R, cycles): {coll_hits[:10]}", flush=True)
        freq_map[str(mu)] = {"n_total": total_runs, "n_collapse": len(coll_hits), "n_disrupt": disr_hits, "collapse_hits": coll_hits[:20]}
    print(f"  [Freq sweep took {time.time()-t1:.1f}s]", flush=True)
    return imp_map, freq_map

if __name__ == "__main__":
    r1 = trace_M_crit_vs_Ot2()
    r2 = exact_3d_roche_audit()
    r3a, r3b = fine_impulsive_and_eccentric_scan()
    out_path = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-4\virial_precision_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump({"M_crit_shift": r1, "roche_3d": r2, "impulsive_fine": r3a, "ecc_freq_sweep": r3b}, f, indent=2)
    print(f"\nSaved precision follow-ups to {out_path}", flush=True)
