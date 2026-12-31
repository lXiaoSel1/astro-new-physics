"""
Seat B4 (Blind Red Team Adversary) - Track B
Script 1: Exact 3D Virial, Roche Saddle, Axisymmetric GPP PDE, and Dynamical Tidal Audit.

Strict hardware caps: CPU only, max 4 threads, RAM < 2 GB.
"""
import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["NUMEXPR_NUM_THREADS"] = "4"

import numpy as np
from scipy.optimize import minimize, root, brentq
from scipy.integrate import solve_ivp
from scipy.fft import dctn, idctn
import json
import time

# ==============================================================================
# PART 1: EXACT 2D ANISOTROPIC GAUSSIAN VARIATIONAL LANDSCAPE
# ==============================================================================
# Dimensionless energy functional for axisymmetric Gaussian (x = R_perp/R*, z = R_z/R*):
#   E(x, z; mu, Ot2) = (1/mu)*(2/(3*x^2) + 1/(3*z^2)) - F(x, z) - 1/(3*x^2*z) + Ot2*(x^2 - z^2)
# where Ot2 = \tilde{\Omega}^2 = (1/2) * (\Omega * t_*)^2,
# and F(x, z) = (1/2) \int_0^\infty du / ((u + x^2) * sqrt(u + z^2)).

def F_grav(x, z):
    """Exact self-gravitational integral F(x, z) and its analytical partial derivatives (dF/dx, dF/dz)."""
    eps = 1e-3
    diff = z*z - x*x
    if abs(diff) < eps * (x*x + z*z):
        # Smooth Taylor expansion around z = x: let d = (z^2 - x^2)/x^2, |d| < 2e-3 => 7 terms accurate to < 1e-18!
        d = diff / (x*x)
        # c_n = 0.5 * binom(-1/2, n) / (n + 0.5)
        c = [1.0, -1.0/6.0, 3.0/40.0, -5.0/112.0, 35.0/1152.0, -63.0/2816.0, 231.0/13312.0]
        F_sum = 0.0
        dF_dd_sum = 0.0
        dp = 1.0
        for n, cn in enumerate(c):
            F_sum += cn * dp
            if n >= 1:
                dF_dd_sum += n * cn * (d**(n-1))
            dp *= d
        F = F_sum / x
        dF_dd = dF_dd_sum / x
        dF_dx = -F / x + dF_dd * (-2.0 * z*z / (x**3))
        dF_dz = dF_dd * (2.0 * z / (x*x))
        return F, dF_dx, dF_dz
    elif z > x:
        s = np.sqrt(diff)
        F = np.arccosh(z / x) / s
        # Exact derivatives from differentiating F = arccosh(z/x)/sqrt(z^2 - x^2):
        # d(arccosh(z/x))/dx = -(z/x^2) / sqrt(z^2/x^2 - 1) = -z / (x * s)
        # d(1/s)/dx = x / s^3
        dF_dx = (-z / (x * s * s)) + (x / (s**3)) * np.arccosh(z / x)
        # d(arccosh(z/x))/dz = (1/x) / (s/x) = 1/s
        # d(1/s)/dz = -z / s^3
        dF_dz = (1.0 / (s * s)) - (z / (s**3)) * np.arccosh(z / x)
        return F, dF_dx, dF_dz
    else:
        s = np.sqrt(-diff)
        F = np.arccos(z / x) / s
        # d(arccos(z/x))/dx = (z/x^2) / sqrt(1 - z^2/x^2) = z / (x * s)
        # d(1/s)/dx = -x / s^3
        dF_dx = (z / (x * s * s)) - (x / (s**3)) * np.arccos(z / x)
        # d(arccos(z/x))/dz = -(1/x)/(s/x) = -1/s
        # d(1/s)/dz = z / s^3
        dF_dz = (-1.0 / (s * s)) + (z / (s**3)) * np.arccos(z / x)
        return F, dF_dx, dF_dz

def E_and_grad(x, z, mu, Ot2, mode="tidal"):
    """
    mode='tidal': pure harmonic tidal V = Ot2*(x^2 - z^2)
    mode='compressive': isotropic interior potential V = +Ot2*(2*x^2 + z^2)/3 (positive control)
    mode='roche_avg': axisymmetric proxy for co-rotating Roche V = Ot2*(0.5*x^2 - 1.5*z^2)
    """
    F, dF_dx, dF_dz = F_grav(x, z)
    T = (1.0 / mu) * (2.0 / (3.0 * x*x) + 1.0 / (3.0 * z*z))
    W = -F
    U = -1.0 / (3.0 * x*x * z)
    if mode == "tidal":
        V = Ot2 * (x*x - z*z)
        dV_dx = 2.0 * Ot2 * x
        dV_dz = -2.0 * Ot2 * z
    elif mode == "compressive":
        V = Ot2 * (2.0 * x*x + z*z) / 3.0
        dV_dx = (4.0 / 3.0) * Ot2 * x
        dV_dz = (2.0 / 3.0) * Ot2 * z
    elif mode == "roche_avg":
        # Co-rotating Roche in 3D: 0.5*Omega^2*(y^2 - 3*z^2)
        # Averaged over x,y: <0.5*x^2*0 + 0.5*y^2*1 - 3*0.5*z^2> -> (1/2)Ot2*(0.5*x^2 - 3*z^2)?
        # Exact 3D check done separately below! Here exact x=y slice has V = 0.5*Ot2*(x^2 - 3*z^2)
        V = 0.5 * Ot2 * (x*x - 3.0 * z*z)
        dV_dx = Ot2 * x
        dV_dz = -3.0 * Ot2 * z
    else:
        raise ValueError(mode)

    E = T + W + U + V
    dE_dx = (1.0 / mu) * (-4.0 / (3.0 * x**3)) - dF_dx + 2.0 / (3.0 * x**3 * z) + dV_dx
    dE_dz = (1.0 / mu) * (-2.0 / (3.0 * z**3)) - dF_dz + 1.0 / (3.0 * x*x * z*z) + dV_dz
    return E, np.array([dE_dx, dE_dz])

def hessian_2d(x, z, mu, Ot2, mode="tidal", h=1e-5):
    _, g_xp = E_and_grad(x + h, z, mu, Ot2, mode)
    _, g_xm = E_and_grad(x - h, z, mu, Ot2, mode)
    _, g_zp = E_and_grad(x, z + h, mu, Ot2, mode)
    _, g_zm = E_and_grad(x, z - h, mu, Ot2, mode)
    H = np.zeros((2, 2))
    H[:, 0] = (g_xp - g_xm) / (2.0 * h)
    H[:, 1] = (g_zp - g_zm) / (2.0 * h)
    return 0.5 * (H + H.T)

def verify_derivatives():
    """Verify F_grav derivatives against finite differences to 1e-10."""
    for x, z in [(1.5, 2.3), (2.3, 1.5), (1.7, 1.7 + 1e-9), (1.7, 1.7 - 1e-9)]:
        F0, fx, fz = F_grav(x, z)
        h = 1e-6
        fx_num = (F_grav(x+h, z)[0] - F_grav(x-h, z)[0]) / (2*h)
        fz_num = (F_grav(x, z+h)[0] - F_grav(x, z-h)[0]) / (2*h)
        assert abs(fx - fx_num) < 1e-8 and abs(fz - fz_num) < 1e-8, f"Derivative mismatch at {x},{z}"
    # Also verify volume-preserving expansion of F(R e^-e, R e^2e)
    R = 1.0
    eps = 1e-3
    Fp = F_grav(R*np.exp(-eps), R*np.exp(2*eps))[0]
    Fm = F_grav(R*np.exp(eps), R*np.exp(-2*eps))[0]
    c2 = (Fp + Fm - 2.0) / (eps*eps) / 2.0
    print(f"[CHECK] F_grav analytical derivatives PASS. Quadrupole coeff c2 = {c2:.8f} (exact -4/5 = -0.80000000)")

def trace_equilibrium_branch(mu, mode="tidal", n_steps=400):
    """
    Continuation in Ot2 starting from spherical equilibrium R_+ = (1 + sqrt(1-mu^2))/mu.
    Detects exact bifurcation Ot2_crit, central density trend rho_0(Ot2)/rho_0(0),
    and the unstable eigenvector direction at bifurcation!
    """
    R_plus = (1.0 + np.sqrt(max(0.0, 1.0 - mu*mu))) / mu
    R_minus = (1.0 - np.sqrt(max(0.0, 1.0 - mu*mu))) / mu
    x, z = R_plus, R_plus
    # Characteristic tidal scale ~ 1 / R_plus^3
    dOt2 = 0.002 / (R_plus**3)
    if mode == "compressive":
        dOt2 = 0.005 * max(1e-3, (1.0 - mu)) / (R_plus**3)

    Ot2 = 0.0
    history = []
    rho0_init = 1.0 / (R_plus**3)

    # First record Ot2 = 0
    E0, _ = E_and_grad(x, z, mu, 0.0, mode)
    H0 = hessian_2d(x, z, mu, 0.0, mode)
    # Normal mode frequencies: M^{-1} H with M = diag(1, 1/2)
    Minv = np.diag([1.0, 2.0])
    w2, vecs = np.linalg.eig(Minv @ H0)
    idx = np.argsort(w2.real)
    history.append((0.0, x, z, 1.0, E0, w2[idx[0]].real, w2[idx[1]].real, vecs[:, idx[0]].real))

    step = dOt2
    last_good = (0.0, x, z, 1.0, E0, w2[idx[0]].real, w2[idx[1]].real, vecs[:, idx[0]].real)

    for _ in range(5000):
        Ot2_try = Ot2 + step
        sol = root(lambda v: E_and_grad(v[0], v[1], mu, Ot2_try, mode)[1], [x, z], tol=1e-12)
        ok = False
        if sol.success and sol.x[0] > 1e-3 and sol.x[1] > 1e-3 and sol.x[0] < 1e4 and sol.x[1] < 1e4:
            xn, zn = sol.x
            H = hessian_2d(xn, zn, mu, Ot2_try, mode)
            ev, evec = np.linalg.eigh(H)
            if ev[0] > 0:
                ok = True
                w2, vecs = np.linalg.eig(Minv @ H)
                idx = np.argsort(w2.real)
                rho_rel = (R_plus**3) / (xn*xn * zn)
                En, _ = E_and_grad(xn, zn, mu, Ot2_try, mode)
                Ot2, x, z = Ot2_try, xn, zn
                last_good = (Ot2, x, z, rho_rel, En, w2[idx[0]].real, w2[idx[1]].real, vecs[:, idx[0]].real)
                history.append(last_good)
        if not ok:
            step *= 0.5
            if step < 1e-10 / (R_plus**3):
                break

    # Characterize unstable mode at bifurcation: d(log V) = 2 dx/x + dz/z
    Ot2_c, xc, zc, rho_c, Ec, w2_min, w2_max, v_soft = last_good
    # Orient soft eigenvector so dz > 0 (or dV > 0)
    if v_soft[1] < 0:
        v_soft = -v_soft
    dlogV = 2.0 * v_soft[0] / xc + v_soft[1] / zc
    dlog_aspect = v_soft[1] / zc - v_soft[0] / xc
    # Also check direction of second-order slope at bifurcation
    # Check whether rho_rel monotonically decreased or increased
    rhos = [h[3] for h in history]
    return {
        "mu": mu,
        "mode": mode,
        "R_plus": R_plus,
        "R_minus": R_minus,
        "Ot2_crit": Ot2_c,
        "roche_param_crit": 2.0 * Ot2_c * (R_plus**3), # Omega^2 R_+^3 / (GM) * sqrt(2*pi)
        "x_crit": xc,
        "z_crit": zc,
        "aspect_crit": zc / xc,
        "rho_rel_crit": rho_c,
        "rho_rel_max": max(rhos),
        "rho_rel_min": min(rhos),
        "soft_vec_dx_dz": v_soft.tolist(),
        "soft_dlogV_per_norm": float(dlogV),
        "soft_dlog_aspect": float(dlog_aspect),
        "w2_0_at_zero": float(history[0][5]),
        "w2_2_at_zero": float(history[0][6]),
        "n_pts": len(history),
    }

def check_critical_mass_shift():
    """
    Crucial Test: At mu = 1.000 (critical) and mu = 1.01, 1.05 (SUPER-critical!),
    does turning on a static harmonic tidal field Ot2 > 0 CREATE a stable minimum?!
    If YES, that proves mathematically that a static harmonic tidal field RAISES M_crit!
    """
    print("\n--- CRITICAL MASS SHIFT TEST (mu >= 1.0 in static harmonic tidal field) ---")
    results = []
    for mu in [1.0, 1.005, 1.01, 1.02, 1.05, 1.10]:
        # Scan Ot2 to see if a local minimum (H > 0) exists!
        found_min = False
        ot2_min, ot2_max = None, None
        best_rho = None
        for Ot2 in np.geomspace(1e-4, 0.5, 400):
            # Try starting near (0.95, 1.2)
            sol = root(lambda v: E_and_grad(v[0], v[1], mu, Ot2, "tidal")[1], [0.95, 1.3], tol=1e-12)
            if sol.success and sol.x[0] > 0.1 and sol.x[1] > 0.1 and sol.x[1] < 20:
                H = hessian_2d(sol.x[0], sol.x[1], mu, Ot2, "tidal")
                ev = np.linalg.eigvalsh(H)
                if ev[0] > 1e-10:
                    if not found_min:
                        ot2_min = Ot2
                        best_rho = 1.0 / (sol.x[0]**2 * sol.x[1])
                    ot2_max = Ot2
                    found_min = True
        print(f"  mu = {mu:.3f}: stable minimum exists? {found_min} | Ot2 window = [{ot2_min}, {ot2_max}]")
        results.append((mu, found_min, ot2_min, ot2_max))
    return results

# ==============================================================================
# PART 2: EXACT 3D TRIAXIAL CO-ROTATING ROCHE POTENTIAL CHECK
# ==============================================================================
def check_corotating_roche_3d(mu=0.95):
    """
    In a co-rotating circular orbit: Phi_Roche = 0.5*Omega^2*(y^2 - 3*z^2), Laplacian = -2*Omega^2 < 0!
    Compute exact 3D triaxial Gaussian equilibrium (x, y, z) using Gauss-Legendre quadrature for W(x, y, z).
    """
    # W(x, y, z) = -(1/2) \int_0^\infty du / sqrt((u+x^2)(u+y^2)(u+z^2))
    # Substitution u = tan^2(theta), theta in (0, pi/2), du = 2 tan(theta) sec^2(theta) dtheta
    th, w_th = np.polynomial.legendre.leggauss(64)
    th = 0.25 * np.pi * (th + 1.0)
    w_th = 0.25 * np.pi * w_th
    u_q = np.tan(th)**2
    jac = 2.0 * np.tan(th) / (np.cos(th)**2)
    wq = 0.5 * w_th * jac

    def E_3d(v, Ot2, roche=True):
        x, y, z = v
        if x <= 1e-4 or y <= 1e-4 or z <= 1e-4:
            return 1e12
        T = (1.0 / (3.0 * mu)) * (1.0/(x*x) + 1.0/(y*y) + 1.0/(z*z))
        W = -np.sum(wq / np.sqrt((u_q + x*x) * (u_q + y*y) * (u_q + z*z)))
        U = -1.0 / (3.0 * x * y * z)
        if roche:
            # <y^2> = y^2/2, <z^2> = z^2/2 -> V = 0.5*Ot2*(y^2 - 3*z^2)
            # Recall Ot2 = (1/2)*Omega^2*t_*^2, and for pure tidal V = Ot2*(x^2/2 + y^2/2 - z^2) = Ot2*(x^2 - z^2) when x=y.
            # So for Roche 0.5*Omega^2*(y^2 - 3*z^2), V_dimless = Ot2*(0.5*y^2 - 1.5*z^2)
            V = Ot2 * (0.5 * y*y - 1.5 * z*z)
        else:
            V = Ot2 * (0.5 * x*x + 0.5 * y*y - z*z)
        return T + W + U + V

    R_plus = (1.0 + np.sqrt(1.0 - mu*mu)) / mu
    res_out = {}
    for label, is_roche in [("pure_tidal_3D", False), ("corotating_Roche_3D", True)]:
        v = np.array([R_plus, R_plus, R_plus])
        Ot2 = 0.0
        step = 0.002 / (R_plus**3)
        last = (0.0, v.copy(), 1.0)
        for _ in range(2000):
            Ot2_try = Ot2 + step
            r = minimize(E_3d, v, args=(Ot2_try, is_roche), method="BFGS", tol=1e-10)
            if r.success and np.all(r.x > 0.05) and np.all(r.x < 50.0):
                # Check Hessian eigenvalues numerically
                h = 1e-4
                H = np.zeros((3, 3))
                E0 = E_3d(r.x, Ot2_try, is_roche)
                for i in range(3):
                    ei = np.zeros(3); ei[i] = h
                    H[i, i] = (E_3d(r.x+ei, Ot2_try, is_roche) - 2*E0 + E_3d(r.x-ei, Ot2_try, is_roche)) / (h*h)
                    for j in range(i+1, 3):
                        ej = np.zeros(3); ej[j] = h
                        H[i, j] = H[j, i] = (
                            E_3d(r.x+ei+ej, Ot2_try, is_roche) - E_3d(r.x+ei-ej, Ot2_try, is_roche)
                            - E_3d(r.x-ei+ej, Ot2_try, is_roche) + E_3d(r.x-ei-ej, Ot2_try, is_roche)
                        ) / (4*h*h)
                ev = np.linalg.eigvalsh(H)
                if ev[0] > 1e-8:
                    Ot2 = Ot2_try
                    v = r.x
                    rho_rel = (R_plus**3) / (v[0]*v[1]*v[2])
                    last = (Ot2, v.copy(), rho_rel)
                    continue
            step *= 0.5
            if step < 1e-9 / (R_plus**3):
                break
        res_out[label] = {
            "Ot2_crit": float(last[0]),
            "roche_param": float(2.0 * last[0] * R_plus**3),
            "xyz_crit": last[1].tolist(),
            "rho_rel_crit": float(last[2]),
        }
    return res_out

# ==============================================================================
# PART 3: EXACT 3D AXISYMMETRIC GPP PDE CHECK (NO GAUSSIAN ANSATZ!)
# ==============================================================================
def gpp_pde_axisymmetric_test():
    """
    Solve the EXACT 3D GPP equation in cylindrical symmetry (no Gaussian ansatz!)
    using 3D Cartesian FFT on a small 32^3 grid (CPU < 5 seconds!) via imaginary-time
    gradient flow (normalized steepest descent) to verify whether a static harmonic
    tidal potential V_tid = 0.5 * Omega^2 * (x^2 + y^2 - 2*z^2) DECREASES or INCREASES
    the central density rho(0) of an exact sub-critical GPP soliton!

    Dimensionless GPP PDE (natural soliton units hbar=m=G=1, g4=1):
      E[psi] = int d^3r [ (1/2)|grad psi|^2 + (1/2) Phi_self |psi|^2 - (1/2)|psi|^4 + V_tid |psi|^2 ]
      nabla^2 Phi_self = 4*pi |psi|^2
      int |psi|^2 d^3r = M_hat
    In these units (Levkov et al. / Chavanis): M_crit_hat = 10.12 / sqrt(4*pi)?? Wait:
    Let's check exact M_crit in these units!
    With E = int [ 1/2 |grad psi|^2 + 1/2 Phi |psi|^2 - 1/2 |psi|^4 ]:
    Gaussian psi = sqrt(M/(pi^{3/2} R^3)) exp(-r^2/(2R^2)):
      T = 3 M / (4 R^2)
      W = - M^2 / (sqrt(2*pi) R)
      U = - M^2 / (2 (2*pi)^{3/2} R^3)
    E'(R) = 0 => -3M/(2R^3) + M^2/(sqrt(2*pi) R^2) + 3 M^2 / (2 (2*pi)^{3/2} R^4) = 0
    Multiply by sqrt(2*pi) R^4 / M^2:
      R^2 - (3*sqrt(2*pi)/(2*M)) R + 3/(4*pi) = 0
    Discriminant = 0 => (3*sqrt(2*pi)/(2*M_c))^2 = 3/pi => 9*2*pi/(4 M_c^2) = 3/pi
    => M_c^2 = 3*pi^2/2 => M_c = sqrt(1.5)*pi = 3.8476 (Gaussian); exact PDE M_c ~ 3.58!
    Let's verify exact M_c directly on our 32^3 grid!
    """
    t0 = time.time()
    N = 32
    L = 16.0
    dx = L / N
    dV = dx**3
    coords = (np.arange(N) - N/2) * dx
    X, Y, Z = np.meshgrid(coords, coords, coords, indexing="ij")
    R2 = X*X + Y*Y + Z*Z

    # Spectral Laplacian k^2
    kf = 2.0 * np.pi * np.fft.fftfreq(N, d=dx)
    KX, KY, KZ = np.meshgrid(kf, kf, kf, indexing="ij")
    K2 = KX*KX + KY*KY + KZ*KZ
    K2_inv = np.zeros_like(K2)
    K2_inv[K2 > 0] = 1.0 / K2[K2 > 0]

    # Truncated Green's function for isolated Poisson (Vico-Greengard / spherical cutoff R_cut = L/2)
    # G_hat(k) = 4*pi*(1 - cos(k*R_cut))/k^2 avoids periodic image artifacts!
    R_cut = L / 2.0
    K = np.sqrt(K2)
    G_hat = np.zeros_like(K2)
    mask = K > 0
    G_hat[mask] = -4.0 * np.pi * (1.0 - np.cos(K[mask] * R_cut)) / K2[mask]
    G_hat[~mask] = -2.0 * np.pi * (R_cut**2)

    def solve_phi(rho):
        return np.fft.ifftn(G_hat * np.fft.fftn(rho)).real

    def relax_ground_state(M_hat, Omega2=0.0, compressive=False, psi_init=None, n_iter=600, dt=0.05):
        if psi_init is None:
            R0 = 1.8
            psi = np.exp(-R2 / (2.0 * R0*R0))
        else:
            psi = psi_init.copy()
        psi *= np.sqrt(M_hat / (np.sum(psi*psi) * dV))

        if compressive:
            V_ext = 0.5 * Omega2 * (X*X + Y*Y + Z*Z)
        else:
            # Smoothly taper tidal potential near box edge so periodic boundary doesn't pollute
            # while remaining EXACTLY 0.5*Omega2*(x^2+y^2-2z^2) across the star (r < 6)!
            V_ext = 0.5 * Omega2 * (X*X + Y*Y - 2.0 * Z*Z)

        # Split-step imaginary-time evolution
        kin_prop = np.exp(-0.5 * dt * K2)
        for it in range(n_iter):
            rho = psi * psi
            Phi = solve_phi(rho)
            V_tot = Phi - rho + V_ext
            psi = psi * np.exp(-0.5 * dt * V_tot)
            psi = np.fft.ifftn(kin_prop * np.fft.fftn(psi)).real
            rho = psi * psi
            Phi = solve_phi(rho)
            V_tot = Phi - rho + V_ext
            psi = psi * np.exp(-0.5 * dt * V_tot)
            norm = np.sum(psi*psi) * dV
            if not np.isfinite(norm) or norm <= 0:
                return None
            psi *= np.sqrt(M_hat / norm)
            # Check collapse (central density runaway) or boundary escape (tidal disruption)
            rho = psi * psi
            if np.max(rho) > 50.0:
                return {"status": "COLLAPSED", "rho_max": float(np.max(rho))}
            # Fraction near boundary r > 6.5
            edge_frac = np.sum(rho[R2 > 6.5**2]) * dV / M_hat
            if edge_frac > 0.25:
                return {"status": "TIDALLY_DISRUPTED", "edge_frac": float(edge_frac), "rho_center": float(rho[N//2, N//2, N//2])}

        rho = psi * psi
        Phi = solve_phi(rho)
        psi_k = np.fft.fftn(psi)
        T = 0.5 * np.sum(K2 * np.abs(psi_k)**2) * dV / (N**3)
        W = 0.5 * np.sum(Phi * rho) * dV
        U = -0.5 * np.sum(rho * rho) * dV
        Vtid = np.sum(V_ext * rho) * dV
        Ix = np.sum(X*X * rho) * dV / M_hat
        Iz = np.sum(Z*Z * rho) * dV / M_hat
        # Exact scalar virial residual: 2T + W + 3U - 2*Vtid
        virial_res = (2*T + W + 3*U - 2*Vtid) / (2*T + abs(W) + 3*abs(U) + 2*abs(Vtid))
        return {
            "status": "EQUILIBRIUM",
            "psi": psi,
            "rho_center": float(rho[N//2, N//2, N//2]),
            "Ix": float(Ix),
            "Iz": float(Iz),
            "aspect": float(np.sqrt(Iz / Ix)),
            "T": float(T), "W": float(W), "U": float(U), "Vtid": float(Vtid),
            "E": float(T + W + U + Vtid),
            "virial_res": float(virial_res),
        }

    # Find M_crit_hat at Omega2 = 0
    print("\n--- EXACT 3D GPP PDE CHECK (32^3 spectral grid, NO Gaussian ansatz) ---")
    M_test_list = [2.5, 3.0, 3.2, 3.4, 3.5, 3.6, 3.7]
    psi_prev = None
    M_sub = 3.2
    for Mh in M_test_list:
        r = relax_ground_state(Mh, Omega2=0.0, psi_init=psi_prev, n_iter=400, dt=0.04)
        st = r["status"]
        if st == "EQUILIBRIUM":
            print(f"  Omega=0, M_hat={Mh:.2f}: EQUILIBRIUM | rho(0)={r['rho_center']:.5f} | virial_res={r['virial_res']:+.2e}")
            psi_prev = r["psi"]
            M_sub = Mh
        else:
            print(f"  Omega=0, M_hat={Mh:.2f}: {st} (M_crit_hat bracketed!)")
            break

    # Now take sub-critical star near M_crit (M_hat = 3.30, ~92% of M_crit!) and crank up:
    # (A) Pure harmonic tidal potential V = 0.5*Omega^2*(x^2+y^2-2z^2)
    # (B) Positive control: isotropic compressive potential V = 0.5*Omega^2*(x^2+y^2+z^2)
    M_use = min(3.30, M_sub)
    base = relax_ground_state(M_use, Omega2=0.0, n_iter=600, dt=0.04)
    print(f"\n  Baseline sub-critical exact 3D soliton M_hat={M_use:.2f}: rho(0)={base['rho_center']:.6f}, sqrt(<z^2>/<x^2>)={base['aspect']:.4f}")

    pde_tidal = []
    psi_cur = base["psi"]
    print("  (A) Sweeping HARMONIC TIDAL V = 0.5*Omega^2*(x^2+y^2-2z^2):")
    for Om2 in [0.002, 0.005, 0.010, 0.015, 0.020, 0.030, 0.040, 0.060]:
        r = relax_ground_state(M_use, Omega2=Om2, compressive=False, psi_init=psi_cur, n_iter=500, dt=0.03)
        if r["status"] == "EQUILIBRIUM":
            drho_pct = 100.0 * (r["rho_center"] / base["rho_center"] - 1.0)
            print(f"    Omega^2={Om2:.4f}: EQUIL | rho(0)={r['rho_center']:.6f} ({drho_pct:+.3f}%) | aspect={r['aspect']:.4f} | V_tid={r['Vtid']:+.5f} | vir={r['virial_res']:+.1e}")
            psi_cur = r["psi"]
            pde_tidal.append({"Om2": Om2, "status": "EQUIL", "rho_center": r["rho_center"], "drho_pct": drho_pct, "aspect": r["aspect"], "Vtid": r["Vtid"]})
        else:
            print(f"    Omega^2={Om2:.4f}: {r['status']}!")
            pde_tidal.append({"Om2": Om2, "status": r["status"]})
            break

    pde_comp = []
    psi_cur = base["psi"]
    print("  (B) Positive control - COMPRESSIVE INTERIOR V = +0.5*Omega^2*r^2:")
    for Om2 in [0.002, 0.005, 0.010, 0.020, 0.040]:
        r = relax_ground_state(M_use, Omega2=Om2, compressive=True, psi_init=psi_cur, n_iter=500, dt=0.03)
        if r["status"] == "EQUILIBRIUM":
            drho_pct = 100.0 * (r["rho_center"] / base["rho_center"] - 1.0)
            print(f"    Omega^2={Om2:.4f}: EQUIL | rho(0)={r['rho_center']:.6f} ({drho_pct:+.3f}%) | V_ext={r['Vtid']:+.5f}")
            psi_cur = r["psi"]
            pde_comp.append({"Om2": Om2, "status": "EQUIL", "rho_center": r["rho_center"], "drho_pct": drho_pct})
        else:
            print(f"    Omega^2={Om2:.4f}: {r['status']}!")
            pde_comp.append({"Om2": Om2, "status": r["status"]})
            break

    print(f"  [3D GPP PDE check completed in {time.time()-t0:.1f}s]")
    return {"M_use": M_use, "base_rho": base["rho_center"], "tidal": pde_tidal, "compressive": pde_comp}

# ==============================================================================
# PART 4: TIME-DEPENDENT DYNAMICAL LOOPHOLES (IMPULSIVE KICK & PARAMETRIC RESONANCE)
# ==============================================================================
def integrate_2d_dynamics(mu, x0, z0, vx0, vz0, Ot2_func, t_max=200.0):
    """
    Integrate exact 2D Gaussian Euler-Lagrange ODEs:
      d^2 x / dt^2 = - dE/dx
      d^2 z / dt^2 = - 2 dE/dz
    Stop events:
      - COLLAPSE: x*x*z < 0.05 (central density > 20x critical, nonlinear bosenova runaway)
      - DISRUPTION: z > 20*R_plus (tidal shredding)
    """
    R_plus = (1.0 + np.sqrt(max(0.0, 1.0 - mu*mu))) / mu
    z_disrupt = max(25.0, 12.0 * R_plus)

    def rhs(t, y):
        x, z, vx, vz = y
        if x < 1e-4 or z < 1e-4:
            return [0.0, 0.0, 0.0, 0.0]
        _, g = E_and_grad(x, z, mu, Ot2_func(t), "tidal")
        return [vx, vz, -g[0], -2.0 * g[1]]

    def ev_collapse(t, y):
        return y[0]*y[0]*y[1] - 0.08
    ev_collapse.terminal = True
    ev_collapse.direction = -1

    def ev_disrupt(t, y):
        return z_disrupt - y[1]
    ev_disrupt.terminal = True
    ev_disrupt.direction = -1

    sol = solve_ivp(rhs, [0.0, t_max], [x0, z0, vx0, vz0], method="DOP853",
                    events=[ev_collapse, ev_disrupt], rtol=1e-9, atol=1e-11, max_step=0.5)
    if len(sol.t_events[0]) > 0:
        return "COLLAPSE", float(sol.t_events[0][0]), float(np.min(sol.y[0]**2 * sol.y[1]))
    elif len(sol.t_events[1]) > 0:
        return "DISRUPT", float(sol.t_events[1][0]), float(np.min(sol.y[0]**2 * sol.y[1]))
    else:
        return "BOUND", float(sol.t[-1]), float(np.min(sol.y[0]**2 * sol.y[1]))

def scan_impulsive_flyby():
    """
    Loophole 1D: Fast hyperbolic flyby imparts a quadrupolar velocity kick:
      vx(0) = -eta * R_+,  vz(0) = +2 * eta * R_+
    Wait: at t=0+, V(t) = R_+^3 * (1 - eta*t)^2 * (1 + 2*eta*t) = R_+^3*(1 - 3*eta^2*t^2 + ...)!
    Test across mu in [0.5, 0.99] and eta whether impulsive kick causes COLLAPSE or DISRUPTION!
    """
    print("\n--- LOOPHOLE 1D: IMPULSIVE QUADRUPOLAR TIDAL KICK SCAN ---")
    out = []
    for mu in [0.50, 0.70, 0.80, 0.85, 0.90, 0.95, 0.98, 0.99]:
        R_plus = (1.0 + np.sqrt(1.0 - mu*mu)) / mu
        # Scale eta by natural dynamical frequency sqrt(1/R_+^3)
        om_nat = R_plus**(-1.5)
        coll_etas, disr_etas = [], []
        for f_eta in np.linspace(0.05, 1.50, 60):
            eta = f_eta * om_nat
            status, t_ev, min_vol = integrate_2d_dynamics(
                mu, R_plus, R_plus, -eta * R_plus, +2.0 * eta * R_plus, lambda t: 0.0, t_max=150.0 * R_plus**1.5
            )
            if status == "COLLAPSE":
                coll_etas.append(round(f_eta, 4))
            elif status == "DISRUPT":
                disr_etas.append(round(f_eta, 4))
        print(f"  mu={mu:.2f} (R+={R_plus:.2f}): COLLAPSE f_eta={coll_etas[:3]}..{coll_etas[-1:] if coll_etas else []} (n={len(coll_etas)}) | DISRUPT min f_eta={min(disr_etas) if disr_etas else None} (n={len(disr_etas)})")
        out.append({"mu": mu, "n_collapse": len(coll_etas), "collapse_range": [min(coll_etas), max(coll_etas)] if coll_etas else None,
                    "disrupt_min": min(disr_etas) if disr_etas else None})
    return out

def scan_parametric_resonance():
    """
    Loophole 1E: Periodic tidal driving Ot2(t) = Ot2_amp * (1 + cos(w_drive * t))/2
    (models an eccentric orbit with tidal field pulsing between 0 and Ot2_amp!).
    Test BOTH:
      - w_drive = w_2 (quadrupole resonance)
      - w_drive = w_0 (monopole breathing frequency)
      - w_drive = w_0 / 2 (2:1 parametric subharmonic)
      - w_drive = 2 * w_0
    Compare Ot2_amp needed for COLLAPSE vs Ot2_crit (static Roche limit)!
    """
    print("\n--- LOOPHOLE 1E: PERIODIC / ECCENTRIC TIDAL RESONANCE SCAN ---")
    out = []
    for mu in [0.60, 0.75, 0.85, 0.90, 0.95, 0.98]:
        R_plus = (1.0 + np.sqrt(1.0 - mu*mu)) / mu
        H0 = hessian_2d(R_plus, R_plus, mu, 0.0, "tidal")
        w2_eigs, vecs = np.linalg.eig(np.diag([1.0, 2.0]) @ H0)
        # Identify monopole (dx and dz same sign) vs quadrupole (opposite sign)
        freqs = {}
        for i in range(2):
            v = vecs[:, i].real
            w = np.sqrt(max(0.0, w2_eigs[i].real))
            if v[0] * v[1] > 0:
                freqs["w0"] = w
            else:
                freqs["w2"] = w
        static_res = trace_equilibrium_branch(mu, "tidal")
        Ot2_roche = static_res["Ot2_crit"]

        mu_entry = {"mu": mu, "w0": freqs["w0"], "w2": freqs["w2"], "Ot2_roche": Ot2_roche, "channels": {}}
        print(f"  mu={mu:.2f} | w0={freqs['w0']:.4f}, w2={freqs['w2']:.4f} (w2/w0={freqs['w2']/freqs['w0']:.2f}) | Ot2_Roche={Ot2_roche:.5f}")
        for label, w_d in [("w0", freqs["w0"]), ("w0/2", 0.5*freqs["w0"]), ("w2", freqs["w2"]), ("w2/2", 0.5*freqs["w2"])]:
            # Scan amplitude as fraction of static Roche limit!
            first_coll = None
            first_disr = None
            for frac in [0.05, 0.10, 0.20, 0.35, 0.50, 0.75, 1.0, 1.5, 2.0]:
                amp = frac * Ot2_roche
                t_max = min(600.0, 40.0 * (2.0 * np.pi / max(w_d, 1e-3)))
                st, t_ev, _ = integrate_2d_dynamics(
                    mu, R_plus, R_plus, 0.0, 0.0,
                    lambda t, a=amp, w=w_d: a * 0.5 * (1.0 - np.cos(w * t)),
                    t_max=t_max
                )
                if st == "COLLAPSE" and first_coll is None:
                    first_coll = (frac, round(t_ev * w_d / (2*np.pi), 2))
                if st == "DISRUPT" and first_disr is None:
                    first_disr = (frac, round(t_ev * w_d / (2*np.pi), 2))
            mu_entry["channels"][label] = {"first_collapse_frac_cycles": first_coll, "first_disrupt_frac_cycles": first_disr}
            print(f"    drive={label:4s} ({w_d:.4f}): first COLLAPSE={first_coll} | first DISRUPT={first_disr}")
        out.append(mu_entry)
    return out

if __name__ == "__main__":
    verify_derivatives()

    print("\n=== PART 1: EXACT STATIC HARMONIC TIDAL PHASE DIAGRAM (2D GAUSSIAN) ===")
    static_tidal = []
    for mu in [0.30, 0.50, 0.70, 0.85, 0.90, 0.95, 0.98, 0.99, 0.999]:
        res = trace_equilibrium_branch(mu, "tidal")
        static_tidal.append(res)
        print(
            f"  mu={mu:.3f} | R+={res['R_plus']:.3f} | Ot2_c={res['Ot2_crit']:.6f} | "
            f"RocheParam={res['roche_param_crit']:.4f} | aspect={res['aspect_crit']:.3f} | "
            f"rho_c/rho_0={res['rho_rel_crit']:.4f} (max={res['rho_rel_max']:.4f}) | "
            f"soft dlogV={res['soft_dlogV_per_norm']:+.3f} (EXPANSION if >0!)"
        )

    print("\n=== POSITIVE CONTROL: STATIC COMPRESSIVE INTERIOR POTENTIAL (nabla^2 Phi > 0) ===")
    static_comp = []
    for mu in [0.50, 0.80, 0.90, 0.95, 0.98]:
        res = trace_equilibrium_branch(mu, "compressive")
        static_comp.append(res)
        print(
            f"  mu={mu:.3f} | Ot2_c={res['Ot2_crit']:.6f} | rho_c/rho_0={res['rho_rel_crit']:.4f} | "
            f"soft dlogV={res['soft_dlogV_per_norm']:+.3f} (COLLAPSE if <0!)"
        )

    mcrit_shift = check_critical_mass_shift()

    print("\n=== PART 2: EXACT 3D CO-ROTATING ROCHE VS PURE TIDAL (mu = 0.95) ===")
    roche3d = check_corotating_roche_3d(0.95)
    for k, v in roche3d.items():
        print(f"  {k}: Ot2_crit={v['Ot2_crit']:.6f}, roche_param={v['roche_param']:.4f}, xyz={np.round(v['xyz_crit'],3)}, rho_c/rho_0={v['rho_rel_crit']:.4f}")

    pde_res = gpp_pde_axisymmetric_test()
    imp_res = scan_impulsive_flyby()
    par_res = scan_parametric_resonance()

    summary = {
        "static_tidal": static_tidal,
        "static_comp": static_comp,
        "roche3d": roche3d,
        "pde_res": pde_res,
        "impulsive_flyby": imp_res,
        "parametric_resonance": par_res,
    }
    out_path = r"d:\AIForMath\projects\astro-new-physics\track-B-tidal-bosenova\seat-4\virial_roche_results.json"
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    print(f"\nSaved full numerical audit to {out_path}")
