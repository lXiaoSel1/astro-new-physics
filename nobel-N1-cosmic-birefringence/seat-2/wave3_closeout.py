#!/usr/bin/env python3
"""
Wave 3 Surgical Closeout Engine — Topic N1 (Seat N1-2, Blue Team Main Lead)
===========================================================================
Closes ALL FIVE Priority-1 Codex (gpt-6.3-astra max) audit blockers cleanly,
without touching any Wave 1 or Wave 2 files:

  P1.1 : Narrowed scope ("Identifiability and Covariance Sensitivity of Isotropic
         Polarization Rotation in Public ACT and Planck Spectra"), retiring
         hardcoded external dust-mitigated inputs, cross-estimator EIV transfers,
         and arbitrary Hartlap on ACT SACC; adding exact conditional Gaussian
         Bayes factors B_10(tau) and Table-1 vs uniform-600.5 shift bounds.
  P1.2 : Numerical & algebraic verification of repaired Theorems 2.1 (explicit
         sqrt(2) Frobenius-orthonormal scaling), 2.2 (explicit Codex mu=0.5/1.0
         counterexample + asymptotic convergence curve + fixed-param score
         moments), and 3.2 (explicit Codex F=1 counterexample separating absolute
         beta degeneracy from relative-angle alpha_j-alpha_i survival).
  P1.3 : REAL end-to-end Wave-2 coverage calibration (N_MC = 500 realizations EACH
         at BOTH preregistered truth values beta_true = 0.00 deg and +0.28 deg)
         for actual HiLLiPoP (H1, H2, H3; correlated HFI prior + fixed-cal check +
         prior-free + H1 misspecification) AND ACT DR6.02 full-SACC & self-ref,
         logging exact 68%/95% coverage, non-PD F_deb rate, optimizer failure
         rate, and empirical pull distributions.
  P1.4 : Frozen exact common specification shared with Seat N1-5
         (`wave3_common_spec.json` + `wave3_common_spec_arrays.npz`), verified to
         < 1e-12 against wave1_birefringence_engine.py, dumping ALL intermediate
         matrices (F_obs, B_EIV, F_deb, V_EIV, F_pen_obs, F_pen_deb, Sigma_naive_obs,
         Sigma_naive_deb, Sigma_sand_rand_prior, Sigma_sand_fixed_cal) so BOTH
         ratios (sigma_sand/sigma_naive_deb and sigma_sand/sigma_naive_obs) agree
         across implementations forever.
  P1.6 : Exact LoLLiPoP eigenspectrum separating singular 897x897 (rank=399) from
         full-rank invertible 299x299 EB subblock (rank=299, lam_min=5.28e-11),
         exact Wishart conditional pivot T on [2,300] and [2,30], consistent
         [2,30] linear/nonlinear/HDS fits, and controlled N_MC=2000 finite-N_sim
         (N_sim=400, p=299) instability verification.

Hardware cap: strictly CPU-only, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2, RAM < 2 GB.
"""

from __future__ import annotations

import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import hashlib
import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
from scipy import linalg, optimize, stats

PROJECT_ROOT = Path(__file__).resolve().parents[1]
SEAT1_DIR = PROJECT_ROOT / "seat-1"
SEAT2_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SEAT1_DIR))
sys.path.insert(0, str(SEAT2_DIR))

import cmb_data_loader as ldr  # noqa: E402
import wave1_birefringence_engine as w1  # noqa: E402

DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi

HILLIPOP_MAP_ORDER = ("100A", "100B", "143A", "143B", "217A", "217B")
HILLIPOP_FREQS = np.array([100.0, 100.0, 143.0, 143.0, 217.0, 217.0], dtype=np.float64)
HILLIPOP_FSKY = np.array([0.75, 0.75, 0.66, 0.66, 0.56, 0.56], dtype=np.float64)

ACT_ARRAYS = ("pa4_f220", "pa5_f090", "pa5_f150", "pa6_f090", "pa6_f150")
ACT_FREQ_GHZ = {"pa4_f220": 220.0, "pa5_f090": 90.0, "pa5_f150": 150.0, "pa6_f090": 90.0, "pa6_f150": 150.0}
ACT_LMIN_TABLE1 = {"pa4_f220": 1000.5, "pa5_f090": 1000.5, "pa5_f150": 800.5, "pa6_f090": 1000.5, "pa6_f150": 600.5}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def two_sided_p(z: float) -> float:
    return float(2.0 * stats.norm.sf(abs(z)))


# =============================================================================
# FAST BATCHED PROFILE-LIKELIHOOD & GODAMBE EIV ENGINE (EXACT TO < 1e-12 vs w1)
# =============================================================================

class BatchedProfileEngine:
    """
    Exact vectorized batched evaluator for uniform-pair multi-frequency datasets
    (e.g. HiLLiPoP 48 bins x 15 cross-pairs or ACT self-ref 50 bins x 15 pairs).
    Identical to wave1_birefringence_engine.py to < 1e-12 while running ~40x faster
    via batched 3D LAPACK Cholesky/solve over all B multipole bins simultaneously.
    """

    def __init__(
        self,
        pairs: List[Tuple[int, int]],
        n_nu: int,
        obs_batch: np.ndarray,       # (B, n_obs)
        cov_batch: np.ndarray,       # (B, n_obs, n_obs)
        cmb_ee: np.ndarray,          # (B,)
        cmb_bb: np.ndarray,          # (B,)
        sed_dust_1: np.ndarray,      # (n_nu,)
        sed_dust_2: np.ndarray,      # (n_nu,)
        dust_tmpl: np.ndarray,       # (B,)
        model_kind: str,             # "H0" | "H1" | "H2" | "H3" | "ACT_5arr"
        P_alpha: Optional[np.ndarray] = None,
    ) -> None:
        self.pairs = list(pairs)
        self.n_nu = int(n_nu)
        self.B, self.n_obs = obs_batch.shape
        self.obs_batch = np.asarray(obs_batch, dtype=np.float64)
        self.cov_batch = np.asarray(cov_batch, dtype=np.float64)
        self.d_minus = np.asarray(cmb_ee - cmb_bb, dtype=np.float64)
        self.d_plus = np.asarray(cmb_ee + cmb_bb, dtype=np.float64)
        self.f1 = np.asarray(sed_dust_1, dtype=np.float64)
        self.f2 = np.asarray(sed_dust_2, dtype=np.float64)
        self.dust_tmpl = np.asarray(dust_tmpl, dtype=np.float64)
        self.model_kind = model_kind
        self.P_alpha = None if P_alpha is None else np.asarray(P_alpha, dtype=np.float64)

        self.obs_slices: List[slice] = []
        self.res_slices: List[slice] = []
        o_ptr, r_ptr = 0, 0
        for i, j in self.pairs:
            if i == j:
                self.obs_slices.append(slice(o_ptr, o_ptr + 3))
                self.res_slices.append(slice(r_ptr, r_ptr + 1))
                o_ptr += 3
                r_ptr += 1
            else:
                self.obs_slices.append(slice(o_ptr, o_ptr + 4))
                self.res_slices.append(slice(r_ptr, r_ptr + 2))
                o_ptr += 4
                r_ptr += 2
        self.n_res = r_ptr
        assert o_ptr == self.n_obs

        # Parameter layout matching wave1_birefringence_engine.ModelSpec exactly!
        if model_kind in ("H0", "ACT_5arr"):
            self.n_p = self.n_nu
            self.has_beta = False
            self.dust_mode = "none"
        elif model_kind == "H1":
            self.n_p = self.n_nu + 1
            self.has_beta = True
            self.dust_mode = "none"
        elif model_kind == "H2":
            self.n_p = self.n_nu + 2
            self.has_beta = True
            self.dust_mode = "single_sed"
        elif model_kind == "H3":
            self.n_p = self.n_nu + 5
            self.has_beta = True
            self.dust_mode = "two_comp"
        else:
            raise ValueError(model_kind)

        # Precompute constant templates for dust columns & symmetric mask
        self.sym_idx = np.array([rsl.start for rsl in self.res_slices], dtype=np.int64)
        self.dust_vec_S11 = np.zeros(self.n_res, dtype=np.float64)
        self.dust_vec_S22 = np.zeros(self.n_res, dtype=np.float64)
        self.dust_vec_S12 = np.zeros(self.n_res, dtype=np.float64)
        self.dust_vec_A12 = np.zeros(self.n_res, dtype=np.float64)
        for (i, j), rsl in zip(self.pairs, self.res_slices):
            self.dust_vec_S11[rsl.start] = self.f1[i] * self.f1[j]
            self.dust_vec_S22[rsl.start] = self.f2[i] * self.f2[j]
            if i == j:
                self.dust_vec_S12[rsl.start] = 2.0 * self.f1[i] * self.f2[i]
            else:
                self.dust_vec_S12[rsl.start] = self.f1[i] * self.f2[j] + self.f2[i] * self.f1[j]
                self.dust_vec_A12[rsl.start + 1] = self.f1[i] * self.f2[j] - self.f2[i] * self.f1[j]

        # Precompute phi_0 = 1.0 for 1-mode smooth_dust_ell_basis
        self.d_S11_b = self.dust_tmpl[:, None] * self.dust_vec_S11[None, :]  # (B, n_res)
        self.d_S22_b = self.dust_tmpl[:, None] * self.dust_vec_S22[None, :]
        self.d_S12_b = self.dust_tmpl[:, None] * self.dust_vec_S12[None, :]
        self.d_A12_b = self.dust_tmpl[:, None] * self.dust_vec_A12[None, :]

    def build_A_and_dA(self, alphas: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        A = np.zeros((self.n_res, self.n_obs), dtype=np.float64)
        dA = np.zeros((self.n_nu, self.n_res, self.n_obs), dtype=np.float64)
        for (i, j), osl, rsl in zip(self.pairs, self.obs_slices, self.res_slices):
            ai, aj = float(alphas[i]), float(alphas[j])
            if i == j:
                c4, s4 = math.cos(4.0 * ai), math.sin(4.0 * ai)
                A[rsl.start, osl.start + 0] = -0.5 * s4
                A[rsl.start, osl.start + 1] = +0.5 * s4
                A[rsl.start, osl.start + 2] = c4
                dA[i, rsl.start, osl.start + 0] = -2.0 * c4
                dA[i, rsl.start, osl.start + 1] = +2.0 * c4
                dA[i, rsl.start, osl.start + 2] = -4.0 * s4
            else:
                cp, sp = math.cos(2.0 * (ai + aj)), math.sin(2.0 * (ai + aj))
                cm, sm = math.cos(2.0 * (aj - ai)), math.sin(2.0 * (aj - ai))
                A[rsl.start + 0, osl.start + 0] = -0.5 * sp
                A[rsl.start + 0, osl.start + 1] = +0.5 * sp
                A[rsl.start + 0, osl.start + 2] = +0.5 * cp
                A[rsl.start + 0, osl.start + 3] = +0.5 * cp
                A[rsl.start + 1, osl.start + 0] = -0.5 * sm
                A[rsl.start + 1, osl.start + 1] = -0.5 * sm
                A[rsl.start + 1, osl.start + 2] = +0.5 * cm
                A[rsl.start + 1, osl.start + 3] = -0.5 * cm
                for k in (i, j):
                    dA[k, rsl.start + 0, osl.start + 0] = -cp
                    dA[k, rsl.start + 0, osl.start + 1] = +cp
                    dA[k, rsl.start + 0, osl.start + 2] = -sp
                    dA[k, rsl.start + 0, osl.start + 3] = -sp
                dA[j, rsl.start + 1, osl.start + 0] = -cm
                dA[j, rsl.start + 1, osl.start + 1] = -cm
                dA[j, rsl.start + 1, osl.start + 2] = -sm
                dA[j, rsl.start + 1, osl.start + 3] = +sm
                dA[i, rsl.start + 1, osl.start + 0] = +cm
                dA[i, rsl.start + 1, osl.start + 1] = +cm
                dA[i, rsl.start + 1, osl.start + 2] = +sm
                dA[i, rsl.start + 1, osl.start + 3] = -sm
        return A, dA

    def eval_all(
        self,
        theta: np.ndarray,
        obs_override: Optional[np.ndarray] = None,
        need_fisher: bool = True,
        need_eiv: bool = False,
    ) -> Dict[str, object]:
        obs = self.obs_batch if obs_override is None else obs_override
        alphas = theta[: self.n_nu]
        A, dA = self.build_A_and_dA(alphas)

        # RHS (B, n_res)
        rhs = np.zeros((self.B, self.n_res), dtype=np.float64)
        if self.has_beta:
            beta = float(theta[self.n_nu])
            rhs[:, self.sym_idx] += (0.5 * math.sin(4.0 * beta) * self.d_minus)[:, None]
        if self.dust_mode == "single_sed":
            rhs += theta[self.n_nu + 1] * self.d_S11_b
        elif self.dust_mode == "two_comp":
            p0 = self.n_nu + 1
            rhs += (
                theta[p0 + 0] * self.d_S11_b
                + theta[p0 + 1] * self.d_S22_b
                + theta[p0 + 2] * self.d_S12_b
                + theta[p0 + 3] * self.d_A12_b
            )

        # v_b = A @ obs_b - rhs_b  -> (B, n_res)
        v = obs @ A.T - rhs
        # A_Sig_b = A @ cov_b  -> (B, n_res, n_obs)
        A_Sig = np.matmul(A, self.cov_batch)
        M = np.matmul(A_Sig, A.T)
        M = 0.5 * (M + np.swapaxes(M, -1, -2))

        # Jacobian J (B, n_res, n_p)
        J = np.zeros((self.B, self.n_res, self.n_p), dtype=np.float64)
        # First n_nu columns: dA[k] @ obs_b
        # dA is (n_nu, n_res, n_obs), obs is (B, n_obs) -> (B, n_res, n_nu)
        J[:, :, : self.n_nu] = np.einsum("kro,bo->brk", dA, obs)
        if self.has_beta:
            beta = float(theta[self.n_nu])
            J[:, self.sym_idx, self.n_nu] = (-2.0 * math.cos(4.0 * beta) * self.d_minus)[:, None]
        if self.dust_mode == "single_sed":
            J[:, :, self.n_nu + 1] = -self.d_S11_b
        elif self.dust_mode == "two_comp":
            p0 = self.n_nu + 1
            J[:, :, p0 + 0] = -self.d_S11_b
            J[:, :, p0 + 1] = -self.d_S22_b
            J[:, :, p0 + 2] = -self.d_S12_b
            J[:, :, p0 + 3] = -self.d_A12_b

        # Single combined batched solve for u and Minv_J (halves LAPACK factorizations!)
        F_obs = None
        B_EIV = None
        V_EIV = None
        if need_fisher or need_eiv:
            rhs_cat = np.concatenate([v[..., None], J], axis=-1)  # (B, n_res, 1 + n_p)
            sol_cat = np.linalg.solve(M, rhs_cat)
            u = sol_cat[..., 0]
            Minv_J = sol_cat[..., 1:]
            F_obs = np.einsum("brp,brq->pq", J, Minv_J)
            F_obs = 0.5 * (F_obs + F_obs.T)
        else:
            u = np.linalg.solve(M, v[..., None])[..., 0]
        chi2 = float(np.sum(v * u))

        # Gradient: 2 * sum_b J_b^T u_b - 2 * sum_b (Sig A^T u_b)^T (dA_k^T u_b)
        grad = 2.0 * np.einsum("brp,br->p", J, u)
        # Sig_AT_u: (B, n_obs) = sum_r A_Sig[b,r,o] * u[b,r]
        Sig_AT_u = np.einsum("bro,br->bo", A_Sig, u)
        # dA_T_u: (n_nu, B, n_obs) = sum_r dA[k,r,o] * u[b,r]
        dA_T_u = np.einsum("kro,br->kbo", dA, u)
        grad[: self.n_nu] -= 2.0 * np.einsum("bo,kbo->k", Sig_AT_u, dA_T_u)

        if need_eiv:
            B_EIV = np.zeros((self.n_p, self.n_p), dtype=np.float64)
            V_EIV = np.zeros((self.n_p, self.n_p), dtype=np.float64)

            # Single batched solve for [A, dA_0, ..., dA_{n_nu-1}] simultaneously!
            AdA_stack = np.concatenate([A[None, :, :], dA], axis=0)  # (1+n_nu, n_res, n_obs)
            rhs_eiv = np.transpose(AdA_stack, (1, 0, 2)).reshape(self.n_res, (1 + self.n_nu) * self.n_obs)
            sol_eiv = np.linalg.solve(M, np.broadcast_to(rhs_eiv, (self.B, self.n_res, (1 + self.n_nu) * self.n_obs)))
            sol_eiv = sol_eiv.reshape(self.B, self.n_res, 1 + self.n_nu, self.n_obs)
            Minv_A = sol_eiv[:, :, 0, :]
            Minv_A_Sig = np.matmul(Minv_A, self.cov_batch)

            Minv_dA_list = []
            dA_Sig_list = []
            PS_list = []
            for k in range(self.n_nu):
                dAk = dA[k]
                Minv_dAk = sol_eiv[:, :, 1 + k, :]
                dAk_Sig = np.matmul(dAk, self.cov_batch)
                Minv_dA_list.append(Minv_dAk)
                dA_Sig_list.append(dAk_Sig)

                # dMk = dAk Sig A^T + A Sig dAk^T -> (B, n_res, n_res)
                dMk = np.matmul(dAk_Sig, A.T)
                dMk = dMk + np.swapaxes(dMk, -1, -2)
                # PS_k = 0.5*(dAk^T Minv_A_Sig + Minv_A^T dAk_Sig - Minv_A^T (dMk Minv_A_Sig))
                PS_k = (
                    0.5 * np.matmul(dAk.T, Minv_A_Sig)
                    + 0.5 * np.matmul(np.swapaxes(Minv_A, -1, -2), dAk_Sig)
                    - 0.5 * np.matmul(np.swapaxes(Minv_A, -1, -2), np.matmul(dMk, Minv_A_Sig))
                )
                PS_list.append(PS_k)

            for k in range(self.n_nu):
                for l in range(k, self.n_nu):
                    b_kl = float(np.sum(Minv_dA_list[k] * dA_Sig_list[l]))
                    B_EIV[k, l] = B_EIV[l, k] = b_kl
                    v_kl = 2.0 * float(np.sum(PS_list[k] * np.swapaxes(PS_list[l], -1, -2)))
                    V_EIV[k, l] = V_EIV[l, k] = v_kl

        chi2_data = chi2
        if self.P_alpha is not None:
            chi2 += float(alphas @ self.P_alpha @ alphas)
            grad[: self.n_nu] += 2.0 * (self.P_alpha @ alphas)

        return {
            "chi2": chi2,
            "chi2_data": chi2_data,
            "grad": grad,
            "F_obs_data": F_obs,
            "B_EIV": B_EIV,
            "V_EIV": V_EIV,
        }

    def fit(
        self,
        obs_override: Optional[np.ndarray] = None,
        theta_init: Optional[np.ndarray] = None,
        max_lm_iter: int = 20,
    ) -> Dict[str, object]:
        theta = np.zeros(self.n_p, dtype=np.float64) if theta_init is None else theta_init.copy()
        ev = self.eval_all(theta, obs_override=obs_override, need_fisher=True, need_eiv=False)
        best_th = theta.copy()
        best_val = float(ev["chi2"])
        best_g = ev["grad"]
        best_F = ev["F_obs_data"].copy()
        if self.P_alpha is not None:
            best_F[: self.n_nu, : self.n_nu] += self.P_alpha

        lam = 1e-10
        converged = False
        for _ in range(max_lm_iter):
            diag_sc = np.maximum(np.diag(best_F), 1e-12)
            gnorm = float(np.max(np.abs(best_g) / np.sqrt(2.0 * diag_sc)))
            if gnorm < 1e-9:
                converged = True
                break
            H_reg = 2.0 * best_F + lam * np.diag(2.0 * diag_sc)
            step = -w1.sym_pinv(H_reg, rtol=1e-13) @ best_g
            sn = float(np.linalg.norm(step))
            if sn > 0.25:
                step *= 0.25 / sn
            cand = best_th + step
            ev_c = self.eval_all(cand, obs_override=obs_override, need_fisher=True, need_eiv=False)
            if float(ev_c["chi2"]) < best_val:
                best_th = cand
                best_val = float(ev_c["chi2"])
                best_g = ev_c["grad"]
                best_F = ev_c["F_obs_data"].copy()
                if self.P_alpha is not None:
                    best_F[: self.n_nu, : self.n_nu] += self.P_alpha
                lam = max(lam * 0.2, 1e-14)
                if sn < 1e-11:
                    converged = True
                    break
            else:
                lam = min(lam * 10.0, 1e8)
                if lam >= 1e8:
                    break

        diag_sc = np.maximum(np.diag(best_F), 1e-10)
        scales = 1.0 / np.sqrt(2.0 * diag_sc)
        if not converged and float(np.max(np.abs(best_g * scales))) > 1e-7:
            th_ref = best_th.copy()

            def _fj(z: np.ndarray) -> Tuple[float, np.ndarray]:
                r = self.eval_all(th_ref + scales * z, obs_override=obs_override, need_fisher=False, need_eiv=False)
                return float(r["chi2"]), r["grad"] * scales

            res = optimize.minimize(
                _fj, np.zeros(self.n_p), method="L-BFGS-B", jac=True,
                options={"ftol": 1e-14, "gtol": 1e-8, "maxiter": 40},
            )
            if float(res.fun) < best_val:
                best_th = th_ref + scales * res.x
                best_val = float(res.fun)
            converged = bool(res.success) or (float(np.max(np.abs(res.jac))) < 1e-6)

        fin = self.eval_all(best_th, obs_override=obs_override, need_fisher=True, need_eiv=True)
        F_obs_data = fin["F_obs_data"]
        B_EIV = fin["B_EIV"]
        V_EIV = fin["V_EIV"]
        F_deb_data = 0.5 * ((F_obs_data - B_EIV) + (F_obs_data - B_EIV).T)

        F_pen_obs = F_obs_data.copy()
        F_pen_deb = F_deb_data.copy()
        if self.P_alpha is not None:
            F_pen_obs[: self.n_nu, : self.n_nu] += self.P_alpha
            F_pen_deb[: self.n_nu, : self.n_nu] += self.P_alpha

        evals_obs = linalg.eigvalsh(F_pen_obs)
        evals_deb = linalg.eigvalsh(F_pen_deb)
        is_pd_obs = bool(evals_obs[0] > 1e-12 * max(evals_obs[-1], 1.0))
        is_pd_deb = bool(evals_deb[0] > 1e-12 * max(evals_deb[-1], 1.0))

        Sig_naive_obs = w1.sym_pinv(F_pen_obs, rtol=1e-12)
        Sig_naive_deb = w1.sym_pinv(F_pen_deb, rtol=1e-12)

        # Repeated-calibration (Bayesian/random-prior) sandwich:
        #   Cov(g_pen) = F_deb_data + P_alpha + V_EIV = F_pen_deb + V_EIV
        mid_rand = F_pen_deb + V_EIV
        Sig_sand_rand = Sig_naive_deb @ mid_rand @ Sig_naive_deb
        Sig_sand_rand = 0.5 * (Sig_sand_rand + Sig_sand_rand.T)

        # Fixed-calibration frequentist sandwich (deterministic alpha_true, zero prior score var):
        #   Cov_fixed(g_pen) = F_deb_data + V_EIV
        mid_fixed = F_deb_data + V_EIV
        Sig_sand_fixed = Sig_naive_deb @ mid_fixed @ Sig_naive_deb
        Sig_sand_fixed = 0.5 * (Sig_sand_fixed + Sig_sand_fixed.T)

        # Also check PSD-projected F_pen_deb fallback (strictly for unconditional fallback reporting!)
        ev_d, ec_d = linalg.eigh(F_pen_deb)
        F_pen_deb_psd = (ec_d * np.maximum(ev_d, 1e-6)) @ ec_d.T
        Sig_deb_psd = linalg.inv(F_pen_deb_psd)
        Sig_sand_psd = 0.5 * (
            Sig_deb_psd @ (F_pen_deb_psd + V_EIV) @ Sig_deb_psd
            + (Sig_deb_psd @ (F_pen_deb_psd + V_EIV) @ Sig_deb_psd).T
        )

        # Final gradient check
        diag_fin = np.maximum(np.diag(F_pen_obs), 1e-12)
        grad_max_scaled = float(np.max(np.abs(fin["grad"]) / np.sqrt(2.0 * diag_fin)))
        if grad_max_scaled < 1e-5:
            converged = True

        return {
            "theta": best_th,
            "chi2": float(fin["chi2"]),
            "chi2_data": float(fin["chi2_data"]),
            "grad_max_scaled": grad_max_scaled,
            "converged": converged,
            "F_obs_data": F_obs_data,
            "B_EIV": B_EIV,
            "F_deb_data": F_deb_data,
            "V_EIV": V_EIV,
            "F_pen_obs": F_pen_obs,
            "F_pen_deb": F_pen_deb,
            "min_eig_F_pen_obs": float(evals_obs[0]),
            "min_eig_F_pen_deb": float(evals_deb[0]),
            "is_pd_obs": is_pd_obs,
            "is_pd_deb": is_pd_deb,
            "Sig_naive_obs": Sig_naive_obs,
            "Sig_naive_deb": Sig_naive_deb,
            "Sig_sand_rand": Sig_sand_rand,
            "Sig_sand_fixed": Sig_sand_fixed,
            "Sig_sand_psd_fallback": Sig_sand_psd,
        }


# =============================================================================
# MODULE 1 (P1.2): REPAIRED THEOREMS 2.1, 2.2, 3.2 & CODEX COUNTEREXAMPLES
# =============================================================================

def run_p12_theorem_repairs() -> Dict[str, object]:
    print("\n[P1.2] Verifying repaired Theorems 2.1, 2.2, 3.2 + explicit Codex counterexamples...", flush=True)

    # --- 1A. Theorem 2.1: Exact sqrt(2) Frobenius-orthonormal scaling ---
    rng = np.random.default_rng(202612301)
    n_nu = 4
    pairs_4 = [(i, j) for i in range(n_nu) for j in range(i + 1, n_nu)]  # 6 cross-pairs
    n_cross = len(pairs_4)
    D = 4 * n_cross
    M_rand = rng.normal(size=(D, D))
    Sigma = M_rand @ M_rand.T + 0.5 * np.eye(D)
    alphas = np.array([0.07, -0.11, 0.19, -0.05]) * DEG2RAD
    bdata = w1.BinData(ell=500.0, delta_ell=30.0, pairs=pairs_4, obs_vec=np.zeros(D), cov_obs=Sigma)

    # Unscaled half-sum/half-diff A_unsc and U_unsc from wave1 engine
    A_unsc = w1.build_bin_orthogonal_annihilator(bdata, alphas)
    U_unsc = w1.build_bin_fg_design(bdata, alphas)
    # Build exact Euclidean-orthonormal A_orth (rows orthonormal: A_orth A_orth^T = I)
    # and U_orth (columns orthonormal: U_orth^T U_orth = I):
    # Each cross-pair row of A_unsc has squared norm (0.25+0.25+0.25+0.25)=1 for S? Wait:
    # Check exact row norms of A_unsc and column norms of U_unsc!
    row_norms_A = np.linalg.norm(A_unsc, axis=1)  # sqrt(0.5) = 1/sqrt(2)!!
    col_norms_U = np.linalg.norm(U_unsc, axis=0)  # 1.0!
    A_orth = A_unsc * math.sqrt(2.0)  # Now A_orth @ A_orth.T == I exactly!
    U_orth = U_unsc.copy()            # U_orth.T @ U_orth == I already!
    err_A_orth = float(np.max(np.abs(A_orth @ A_orth.T - np.eye(A_orth.shape[0]))))
    err_U_orth = float(np.max(np.abs(U_orth.T @ U_orth - np.eye(U_orth.shape[1]))))
    err_AU = float(np.max(np.abs(A_orth @ U_orth)))

    # Verify exact Frobenius-orthonormal determinant identity (ZERO missing 2-factors!):
    logdet_lhs_orth = float(np.linalg.slogdet(A_orth @ Sigma @ A_orth.T)[1])
    logdet_rhs_orth = float(
        np.linalg.slogdet(Sigma)[1] + np.linalg.slogdet(U_orth.T @ linalg.inv(Sigma) @ U_orth)[1]
    )
    err_det_orth = abs(logdet_lhs_orth - logdet_rhs_orth)

    # Verify exact unscaled factor: det(A_unsc Sigma A_unsc^T) = 2^{-2 n_cross} det(Sigma) det(U^T Sigma^-1 U)
    # because A_unsc = 2^{-1/2} A_orth has 2*n_cross rows => det scaled by (1/2)^{2*n_cross} = 2^{-2*n_cross}!
    logdet_lhs_unsc = float(np.linalg.slogdet(A_unsc @ Sigma @ A_unsc.T)[1])
    expected_shift = -2.0 * n_cross * math.log(2.0)
    err_det_unsc_with_factor = abs((logdet_lhs_unsc - logdet_rhs_orth) - expected_shift)

    # Verify exact projection identity (scale-invariant!)
    P_lhs = A_unsc.T @ linalg.inv(A_unsc @ Sigma @ A_unsc.T) @ A_unsc
    Sig_inv = linalg.inv(Sigma)
    P_rhs = Sig_inv - Sig_inv @ U_unsc @ linalg.inv(U_unsc.T @ Sig_inv @ U_unsc) @ U_unsc.T @ Sig_inv
    err_proj = float(np.max(np.abs(P_lhs - P_rhs)))

    assert err_A_orth < 1e-14 and err_U_orth < 1e-14 and err_AU < 1e-14
    assert err_det_orth < 1e-12 and err_det_unsc_with_factor < 1e-12 and err_proj < 1e-12

    # --- 1B. Theorem 2.2: Exact Codex Counterexample & Asymptotic Convergence Curve ---
    # X ~ N((mu, 0)^T, I_2), U(th)=(cos th, sin th)^T, A(th)=(-sin th, cos th),
    # Q(th) = (-X1 sin th + X2 cos th)^2 => th_hat = atan2(X2, X1) mod pi in [-pi/2, pi/2).
    # Exact score moments at th=0: E[g(0)]=0, F_true=mu^2, V_EIV=1 => asymp Var = (mu^2+1)/mu^4.
    n_draws_ce = 200_000
    rng_ce = np.random.default_rng(202612302)
    ce_curve = {}
    for mu in (0.5, 1.0, 2.0, 5.0, 10.0, 20.0):
        x1 = mu + rng_ce.standard_normal(n_draws_ce)
        x2 = rng_ce.standard_normal(n_draws_ce)
        # Fold atan2 into [-pi/2, pi/2) (exact minimizer of Q(theta) = (-x1 sin th + x2 cos th)^2)
        th_hat = np.arctan(x2 / x1)
        var_emp = float(np.var(th_hat, ddof=1))
        var_naive = 1.0 / (mu**2)
        var_asymp_godambe = (mu**2 + 1.0) / (mu**4)
        # Also verify exact score moments at th=0 directly on the same 200k draws:
        # g(0) = 0.5 * dQ/dth|_0 = -x1 * x2; E[g(0)] = 0; Var[g(0)] = mu^2 + 1!
        g0 = -x1 * x2
        ce_curve[f"mu={mu}"] = {
            "mu": mu,
            "support_upper_bound_pi2_over_4": float((math.pi**2) / 4.0),
            "emp_score_mean": float(np.mean(g0)),
            "emp_score_var": float(np.var(g0, ddof=1)),
            "exact_score_var_mu2_plus_1": float(mu**2 + 1.0),
            "emp_theta_var": var_emp,
            "naive_fisher_var_1_over_mu2": var_naive,
            "asymp_godambe_var": var_asymp_godambe,
            "ratio_emp_to_asymp_godambe": float(var_emp / var_asymp_godambe),
            "violates_support_bound": bool(var_asymp_godambe > (math.pi**2) / 4.0),
        }

    # --- 1C. Theorem 3.2: Exact Codex F = 1 Counterexample (Absolute beta Degeneracy vs Relative Angle Survival) ---
    # 4-channel sky with achromatic foreground SED f1 = [1, 1, 1, 1] matching CMB!
    ell_ce = np.linspace(100.0, 1000.0, 10)
    cmb_t = w1.fiducial_cmb_spectra_template(ell_ce)
    f_one = np.ones(4)
    # Build noiseless unit-covariance 4-channel cross dataset (6 pairs, 10 bins)
    bins_ce = []
    for b in range(len(ell_ce)):
        # Signal with nonzero EE, BB (EE=cmb_EE, BB=cmb_BB)
        obs_b = np.zeros(4 * 6)
        for p_i in range(6):
            obs_b[4 * p_i + 0] = cmb_t["Cl_EE"][b]
            obs_b[4 * p_i + 1] = cmb_t["Cl_BB"][b]
        bins_ce.append(w1.BinData(float(ell_ce[b]), 100.0, pairs_4, obs_b, np.eye(24)))
    ds_f1 = w1.MultiFreqDataset(
        name="Theorem32_F_eq_1_Counterexample",
        provenance="EXACT_ALGEBRAIC_COUNTEREXAMPLE",
        channel_names=["c0", "c1", "c2", "c3"],
        freqs_ghz=np.array([90.0, 150.0, 220.0, 353.0]),
        ell=ell_ce, delta_ell=np.full(10, 100.0), f_sky=0.5, include_auto=False,
        Cl_EE_cmb=cmb_t["Cl_EE"], Cl_BB_cmb=cmb_t["Cl_BB"],
        w_rec=np.ones(10), w_reio=np.zeros(10), bins=bins_ce,
        sed_dust_1=f_one, sed_dust_2=np.zeros(4),
        # Match dust_ell_template to (EE - BB) so symmetric foreground EB spans CMB beta(EE-BB) identically!
        dust_ell_template=cmb_t["Cl_EE"] - cmb_t["Cl_BB"],
    )
    sp_h1_ce = w1.ModelSpec("H1_no_dust", "isotropic", "none")
    sp_h2_ce = w1.ModelSpec("H2_achromatic_dust", "isotropic", "single_sed", 1)
    _, _, F_h1_ce = w1.profile_chi2_grad_and_fisher(np.zeros(5), sp_h1_ce, ds_f1, compute_fisher=True, debias_eiv_fisher=False)
    _, _, F_h2_ce = w1.profile_chi2_grad_and_fisher(np.zeros(6), sp_h2_ce, ds_f1, compute_fisher=True, debias_eiv_fisher=False)
    ev_h1 = linalg.eigvalsh(F_h1_ce)
    ev_h2 = linalg.eigvalsh(F_h2_ce)
    rank_h1 = int(np.sum(ev_h1 > 1e-10 * np.max(ev_h1)))
    rank_h2 = int(np.sum(ev_h2 > 1e-10 * np.max(ev_h2)))
    null_h1 = 5 - rank_h1
    null_h2 = 6 - rank_h2
    # Check relative angles (alpha_j - alpha_0) for j=1,2,3 are STILL STRICTLY IDENTIFIABLE in H2!
    # Contrast matrix C_rel (3 x 6) for [alpha_1-alpha_0, alpha_2-alpha_0, alpha_3-alpha_0]:
    C_rel = np.zeros((3, 6))
    for k in range(3):
        C_rel[k, 0] = -1.0
        C_rel[k, k + 1] = +1.0
    # A linear functional c^T theta is identifiable iff c lies in Row(F_h2) (i.e. c^T V_null == 0)!
    evals_h2_full, evecs_h2_full = linalg.eigh(F_h2_ce)
    V_null_h2 = evecs_h2_full[:, evals_h2_full <= 1e-10 * np.max(evals_h2_full)]
    rel_proj_on_null = float(np.max(np.abs(C_rel @ V_null_h2)))
    # Whereas beta (unit vector e_4) has nonzero projection on V_null_h2 (non-identifiable!):
    e_beta = np.zeros(6); e_beta[4] = 1.0
    beta_proj_on_null = float(np.linalg.norm(V_null_h2.T @ e_beta))
    # Finite relative-angle covariance C_rel F_h2^+ C_rel^T is strictly positive definite!
    Cov_rel_h2 = C_rel @ w1.sym_pinv(F_h2_ce, rtol=1e-12) @ C_rel.T
    min_eig_Cov_rel = float(linalg.eigvalsh(Cov_rel_h2)[0])

    assert null_h1 == 1 and null_h2 == 2  # Nullity increases by 1 when F=1!
    assert rel_proj_on_null < 1e-13 and beta_proj_on_null > 0.1 and min_eig_Cov_rel > 0.0

    print(f"   -> Thm 2.1 sqrt(2)-orth det error={err_det_orth:.2e}, unscaled 2^(-2N_cross) err={err_det_unsc_with_factor:.2e}", flush=True)
    print(f"   -> Thm 2.2 Codex CE: mu=0.5 pred={ce_curve['mu=0.5']['asymp_godambe_var']:.1f} > pi^2/4={ce_curve['mu=0.5']['support_upper_bound_pi2_over_4']:.4f} | "
          f"mu=1.0 emp={ce_curve['mu=1.0']['emp_theta_var']:.4f} vs pred=2.0 | mu=20.0 ratio={ce_curve['mu=20.0']['ratio_emp_to_asymp_godambe']:.4f}", flush=True)
    print(f"   -> Thm 3.2 Codex F=1 CE: nullity H1={null_h1} -> H2={null_h2} (beta proj on null={beta_proj_on_null:.3f}), "
          f"YET relative angles proj on null={rel_proj_on_null:.2e} (STRICTLY IDENTIFIABLE!)", flush=True)

    return {
        "theorem_2_1_sqrt2_orthonormal_check": {
            "n_cross_pairs": n_cross,
            "row_norm_A_unscaled": float(row_norms_A[0]),
            "col_norm_U_unscaled": float(col_norms_U[0]),
            "err_A_orth_orthonormality": err_A_orth,
            "err_U_orth_orthonormality": err_U_orth,
            "err_AU_zero": err_AU,
            "err_logdet_orthonormal_identity": err_det_orth,
            "expected_unscaled_logdet_shift": expected_shift,
            "err_logdet_unscaled_with_2_minus_2Ncross": err_det_unsc_with_factor,
            "err_projection_identity": err_proj,
        },
        "theorem_2_2_codex_counterexample_and_asymptotics": ce_curve,
        "theorem_3_2_codex_F_eq_1_counterexample": {
            "H1_rank": rank_h1, "H1_nullity": null_h1,
            "H2_achromatic_F1_rank": rank_h2, "H2_achromatic_F1_nullity": null_h2,
            "beta_projection_on_nullspace": beta_proj_on_null,
            "relative_angles_projection_on_nullspace": rel_proj_on_null,
            "relative_angles_cov_min_eig": min_eig_Cov_rel,
            "verdict": "Absolute beta becomes strictly non-identifiable (nullity +1) while all N-1 relative angles remain strictly full-rank identifiable via antisymmetric (alpha_j - alpha_i)(EE+BB).",
        },
    }


# =============================================================================
# HELPER: BUILD FROZEN REAL PLANCK PR4 HILLIPOP v4.2 DATASET
# =============================================================================

def build_frozen_hillipop_real_dataset() -> Dict[str, object]:
    """Rebuilds the EXACT Wave-2 real Planck PR4 HiLLiPoP v4.2 6-map cross dataset (48 bins)."""
    th_p3 = ldr.load_planck_pr3_theory()
    max_l = 2805
    dl_cmb_ee = np.zeros(max_l)
    dl_cmb_bb = np.zeros(max_l)
    dl_cmb_ee[th_p3["ell"]] = th_p3["EE"]
    dl_cmb_bb[th_p3["ell"]] = th_p3["BB"]

    hp_data: Dict[Tuple[int, int], Dict[str, object]] = {}
    for i, mi in enumerate(HILLIPOP_MAP_ORDER):
        for j, mj in enumerate(HILLIPOP_MAP_ORDER):
            hp_data[(i, j)] = ldr.load_planck_pr4_hillipop_pair(mi, mj, to_uK2=True)

    ell_edges = np.arange(50, 1491, 30, dtype=np.int64)
    n_b = len(ell_edges) - 1
    ell_centers = 0.5 * (ell_edges[:-1] + ell_edges[1:] - 1.0)
    dell_bins = (ell_edges[1:] - ell_edges[:-1]).astype(np.float64)

    # Exact mode-coupling factor c_mc from 3 same-freq cross pairs on [500, 1490]
    mc_vals = []
    for f_idx in (0, 2, 4):
        ab = hp_data[(f_idx, f_idx + 1)]
        eb_b = np.array([np.mean(ab["DL"]["EB"][l0:l1]) for l0, l1 in zip(ell_edges[15:-1], ell_edges[16:])])
        err_b = np.array([math.sqrt(np.mean(ab["ERR"]["EB"][l0:l1] ** 2) / 30.0) for l0, l1 in zip(ell_edges[15:-1], ell_edges[16:])])
        diff_b = np.array([np.mean(dl_cmb_ee[l0:l1] - dl_cmb_bb[l0:l1]) for l0, l1 in zip(ell_edges[15:-1], ell_edges[16:])])
        w = diff_b / (err_b**2)
        slp = float(np.sum(w * eb_b) / np.sum(w * diff_b))
        mc_vals.append(float(np.mean(((eb_b - slp * diff_b) / err_b) ** 2)))
    c_mc_cal = max(1.0, float(np.median(mc_vals)))

    pairs_hp = [(i, j) for i in range(6) for j in range(i + 1, 6)]
    f1_hp = w1.mbb_sed_cmb(HILLIPOP_FREQS, beta_d=1.54, T_d=19.6, nu0_ghz=217.0)
    f2_hp = w1.mbb_d_beta_sed_cmb(HILLIPOP_FREQS, beta_d=1.54, T_d=19.6, nu0_ghz=217.0)

    cmb_ee_b = np.zeros(n_b)
    cmb_bb_b = np.zeros(n_b)
    dust_tmpl_b = np.zeros(n_b)
    obs_batch = np.zeros((n_b, 60), dtype=np.float64)
    cov_cal_batch = np.zeros((n_b, 60, 60), dtype=np.float64)
    bins_w1: List[w1.BinData] = []
    # Also store empirical 217 GHz dust EE & BB excess (for faithful synthetic sky generation in P1.3!)
    dust217_ee_b = np.zeros(n_b)
    dust217_bb_b = np.zeros(n_b)

    for b in range(n_b):
        l0, l1 = int(ell_edges[b]), int(ell_edges[b + 1])
        sl = slice(l0, l1)
        l_arr = np.arange(l0, l1, dtype=np.float64)
        w_l = (2.0 * l_arr + 1.0) / float(np.sum(2.0 * l_arr + 1.0))
        cmb_ee_b[b] = float(np.sum(w_l * dl_cmb_ee[sl]))
        cmb_bb_b[b] = float(np.sum(w_l * dl_cmb_bb[sl]))
        dust_tmpl_b[b] = 2.835 * (ell_centers[b] / 80.0) ** (-0.42)

        S_ee = np.zeros((6, 6))
        S_bb = np.zeros((6, 6))
        S_eb = np.zeros((6, 6))
        N_ee = np.zeros(6)
        N_bb = np.zeros(6)
        for i in range(6):
            mate = i + 1 if (i % 2 == 0) else i - 1
            sig_ee_i = float(np.sum(w_l * hp_data[(min(i, mate), max(i, mate))]["DL"]["EE"][sl]))
            sig_bb_i = float(np.sum(w_l * hp_data[(min(i, mate), max(i, mate))]["DL"]["BB"][sl]))
            tot_ee_i = float(np.sum(w_l * hp_data[(i, i)]["DL"]["EE"][sl]))
            tot_bb_i = float(np.sum(w_l * hp_data[(i, i)]["DL"]["BB"][sl]))
            S_ee[i, i] = max(sig_ee_i, cmb_ee_b[b])
            S_bb[i, i] = max(sig_bb_i, cmb_bb_b[b])
            N_ee[i] = max(tot_ee_i - sig_ee_i, 1e-4)
            N_bb[i] = max(tot_bb_i - sig_bb_i, 1e-4)

        dust217_ee_b[b] = max(0.5 * (S_ee[4, 4] + S_ee[5, 5]) - cmb_ee_b[b], 0.0)
        dust217_bb_b[b] = max(0.5 * (S_bb[4, 4] + S_bb[5, 5]) - cmb_bb_b[b], 0.0)

        obs_list = []
        for i, j in pairs_hp:
            ee_ij = 0.5 * float(np.sum(w_l * (hp_data[(i, j)]["DL"]["EE"][sl] + hp_data[(j, i)]["DL"]["EE"][sl])))
            bb_ij = 0.5 * float(np.sum(w_l * (hp_data[(i, j)]["DL"]["BB"][sl] + hp_data[(j, i)]["DL"]["BB"][sl])))
            eb_ij = float(np.sum(w_l * hp_data[(i, j)]["DL"]["EB"][sl]))
            be_ij = float(np.sum(w_l * hp_data[(j, i)]["DL"]["EB"][sl]))
            obs_list.extend([ee_ij, bb_ij, eb_ij, be_ij])
            S_ee[i, j] = S_ee[j, i] = ee_ij
            S_bb[i, j] = S_bb[j, i] = bb_ij
            S_eb[i, j] = eb_ij
            S_eb[j, i] = be_ij

        S12 = np.block([[S_ee, S_eb], [S_eb.T, S_bb]])
        S12 = 0.5 * (S12 + S12.T)
        ev12, ec12 = linalg.eigh(S12)
        S12_psd = (ec12 * np.maximum(ev12, 0.0)) @ ec12.T
        M2_tot = S12_psd + np.diag(np.concatenate([N_ee, N_bb]))
        modes_fullsky = float(np.sum(2.0 * l_arr + 1.0))
        f_scale = np.concatenate([HILLIPOP_FSKY ** (-0.25), HILLIPOP_FSKY ** (-0.25)])
        M2_sc = (f_scale[:, None] * M2_tot) * f_scale[None, :]

        obs_modes = []
        for i, j in pairs_hp:
            obs_modes.extend([(i, j), (6 + i, 6 + j), (i, 6 + j), (6 + i, j)])
        cov_raw = np.empty((60, 60), dtype=np.float64)
        for a, (m1, m2) in enumerate(obs_modes):
            for c_i in range(a, 60):
                n1, n2 = obs_modes[c_i]
                val = (M2_sc[m1, n1] * M2_sc[m2, n2] + M2_sc[m1, n2] * M2_sc[m2, n1]) / modes_fullsky
                cov_raw[a, c_i] = cov_raw[c_i, a] = val
        cov_cal = c_mc_cal * (0.5 * (cov_raw + cov_raw.T))
        obs_batch[b] = np.array(obs_list, dtype=np.float64)
        cov_cal_batch[b] = cov_cal
        bins_w1.append(w1.BinData(float(ell_centers[b]), float(dell_bins[b]), pairs_hp, obs_batch[b].copy(), cov_cal.copy()))

    ds_w1 = w1.MultiFreqDataset(
        name="HiLLiPoP_FrozenCommonSpec",
        provenance="REAL_PLANCK_PR4_HILLIPOP_V4.2",
        channel_names=list(HILLIPOP_MAP_ORDER),
        freqs_ghz=HILLIPOP_FREQS.copy(),
        ell=ell_centers.copy(),
        delta_ell=dell_bins.copy(),
        f_sky=0.66,
        include_auto=False,
        Cl_EE_cmb=cmb_ee_b.copy(),
        Cl_BB_cmb=cmb_bb_b.copy(),
        w_rec=(ell_centers >= 350.0).astype(np.float64),
        w_reio=(ell_centers < 350.0).astype(np.float64),
        bins=bins_w1,
        sed_dust_1=f1_hp.copy(),
        sed_dust_2=f2_hp.copy(),
        dust_ell_template=dust_tmpl_b.copy(),
    )

    sig_hfi_rad = 0.31 * DEG2RAD
    rho_hfi = 0.31
    Sigma_prior_hfi = (sig_hfi_rad**2) * ((1.0 - rho_hfi) * np.eye(6) + rho_hfi * np.ones((6, 6)))
    P_prior_hfi = linalg.inv(Sigma_prior_hfi)

    return {
        "pairs": pairs_hp,
        "ell_edges": ell_edges,
        "ell_centers": ell_centers,
        "dell_bins": dell_bins,
        "c_mc_cal": c_mc_cal,
        "cmb_ee": cmb_ee_b,
        "cmb_bb": cmb_bb_b,
        "dust_tmpl": dust_tmpl_b,
        "dust217_ee": dust217_ee_b,
        "dust217_bb": dust217_bb_b,
        "sed_dust_1": f1_hp,
        "sed_dust_2": f2_hp,
        "obs_batch": obs_batch,
        "cov_cal_batch": cov_cal_batch,
        "Sigma_prior_hfi": Sigma_prior_hfi,
        "P_prior_hfi": P_prior_hfi,
        "ds_w1": ds_w1,
    }


# =============================================================================
# MODULE 2 (P1.4): FROZEN COMMON SPECIFICATION SHARED WITH SEAT N1-5
# =============================================================================

def run_p14_frozen_common_spec(hp: Dict[str, object]) -> Dict[str, object]:
    print("\n[P1.4] Building & cross-checking frozen common HiLLiPoP specification (Seat 2 <-> Seat 5)...", flush=True)

    # 1. Export exact IEEE-754 float64 arrays so Seat 5 can verify to < 1e-12 with zero rounding!
    npz_path = SEAT2_DIR / "wave3_common_spec_arrays.npz"
    np.savez_compressed(
        npz_path,
        ell_edges=hp["ell_edges"],
        ell_centers=hp["ell_centers"],
        dell_bins=hp["dell_bins"],
        c_mc_cal=np.array([hp["c_mc_cal"]], dtype=np.float64),
        freqs_ghz=HILLIPOP_FREQS,
        f_sky_per_map=HILLIPOP_FSKY,
        sed_dust_1=hp["sed_dust_1"],
        sed_dust_2=hp["sed_dust_2"],
        cmb_ee=hp["cmb_ee"],
        cmb_bb=hp["cmb_bb"],
        dust_tmpl=hp["dust_tmpl"],
        obs_batch=hp["obs_batch"],
        cov_cal_batch=hp["cov_cal_batch"],
        Sigma_prior_hfi=hp["Sigma_prior_hfi"],
        P_prior_hfi=hp["P_prior_hfi"],
    )
    npz_sha = sha256_file(npz_path)

    # 2. Verify BatchedProfileEngine matches wave1_birefringence_engine.py to < 1e-12!
    spec_h2_w1 = w1.ModelSpec("H2", "isotropic", "single_sed", 1)
    eng_h2_test = BatchedProfileEngine(
        hp["pairs"], 6, hp["obs_batch"], hp["cov_cal_batch"],
        hp["cmb_ee"], hp["cmb_bb"], hp["sed_dust_1"], hp["sed_dust_2"], hp["dust_tmpl"],
        "H2", P_alpha=None,
    )
    th_probe = np.array([0.002, -0.004, 0.007, 0.006, 0.003, 0.002, 0.004, 0.025], dtype=np.float64)
    c_w1, g_w1, F_obs_w1 = w1.profile_chi2_grad_and_fisher(th_probe, spec_h2_w1, hp["ds_w1"], compute_fisher=True, debias_eiv_fisher=False)
    _, _, F_deb_w1 = w1.profile_chi2_grad_and_fisher(th_probe, spec_h2_w1, hp["ds_w1"], compute_fisher=True, debias_eiv_fisher=True)
    V_w1 = w1.compute_godambe_eiv_score_cov(th_probe, spec_h2_w1, hp["ds_w1"])
    ev_b = eng_h2_test.eval_all(th_probe, need_fisher=True, need_eiv=True)

    diff_chi2 = abs(c_w1 - ev_b["chi2"]) / max(abs(c_w1), 1.0)
    diff_grad = float(np.max(np.abs(g_w1 - ev_b["grad"]))) / max(float(np.max(np.abs(g_w1))), 1.0)
    diff_Fobs = float(np.max(np.abs(F_obs_w1 - ev_b["F_obs_data"]))) / max(float(np.max(np.abs(F_obs_w1))), 1.0)
    diff_Fdeb = float(np.max(np.abs(F_deb_w1 - (ev_b["F_obs_data"] - ev_b["B_EIV"])))) / max(float(np.max(np.abs(F_deb_w1))), 1.0)
    diff_Veiv = float(np.max(np.abs(V_w1 - ev_b["V_EIV"]))) / max(float(np.max(np.abs(V_w1))), 1.0)
    max_engine_diff = max(diff_chi2, diff_grad, diff_Fobs, diff_Fdeb, diff_Veiv)
    assert max_engine_diff < 1e-13, f"Batched engine relative mismatch: {max_engine_diff}"

    # 3. Fit H0, H1, H2, H3 under BOTH official HFI correlated prior AND prior-free,
    #    enforcing strict nested monotonicity and dumping ALL intermediate matrices!
    common_fits = {}
    for regime_lbl, P_use in [
        ("official_HFI_0p31deg_rho0p31_prior", hp["P_prior_hfi"]),
        ("prior_free", None),
    ]:
        reg_out = {}
        prev_th = None
        prev_chi2 = None
        for mk in ("H0", "H1", "H2", "H3"):
            eng = BatchedProfileEngine(
                hp["pairs"], 6, hp["obs_batch"], hp["cov_cal_batch"],
                hp["cmb_ee"], hp["cmb_bb"], hp["sed_dust_1"], hp["sed_dust_2"], hp["dust_tmpl"],
                mk, P_alpha=P_use,
            )
            init_v = np.zeros(eng.n_p, dtype=np.float64)
            if prev_th is not None:
                init_v[: len(prev_th)] = prev_th
            fit = eng.fit(theta_init=init_v)
            if prev_chi2 is not None:
                assert fit["chi2"] <= prev_chi2 + 1e-6 * max(1.0, abs(prev_chi2)), f"Nesting failed {mk}"
            prev_th = fit["theta"].copy()
            prev_chi2 = fit["chi2"]

            entry = {
                "n_params": eng.n_p,
                "dof": 48 * 30 - eng.n_p,
                "chi2": fit["chi2"],
                "chi2_data_only": fit["chi2_data"],
                "grad_max_scaled": fit["grad_max_scaled"],
                "converged": fit["converged"],
                "is_pd_F_pen_obs": fit["is_pd_obs"],
                "is_pd_F_pen_deb": fit["is_pd_deb"],
                "min_eig_F_pen_obs": fit["min_eig_F_pen_obs"],
                "min_eig_F_pen_deb": fit["min_eig_F_pen_deb"],
                "theta_rad_or_dimless": fit["theta"].tolist(),
                "alphas_deg": (fit["theta"][:6] * RAD2DEG).tolist(),
                "frobenius_norms": {
                    "F_obs_data": float(np.linalg.norm(fit["F_obs_data"])),
                    "B_EIV": float(np.linalg.norm(fit["B_EIV"])),
                    "F_deb_data": float(np.linalg.norm(fit["F_deb_data"])),
                    "V_EIV": float(np.linalg.norm(fit["V_EIV"])),
                    "F_pen_obs": float(np.linalg.norm(fit["F_pen_obs"])),
                    "F_pen_deb": float(np.linalg.norm(fit["F_pen_deb"])),
                    "Sig_naive_obs": float(np.linalg.norm(fit["Sig_naive_obs"])),
                    "Sig_naive_deb": float(np.linalg.norm(fit["Sig_naive_deb"])),
                    "Sig_sand_rand": float(np.linalg.norm(fit["Sig_sand_rand"])),
                    "Sig_sand_fixed": float(np.linalg.norm(fit["Sig_sand_fixed"])),
                },
                "matrices": {
                    "F_obs_data": fit["F_obs_data"].tolist(),
                    "B_EIV": fit["B_EIV"].tolist(),
                    "F_deb_data": fit["F_deb_data"].tolist(),
                    "V_EIV": fit["V_EIV"].tolist(),
                    "F_pen_obs": fit["F_pen_obs"].tolist(),
                    "F_pen_deb": fit["F_pen_deb"].tolist(),
                    "Sig_naive_obs": fit["Sig_naive_obs"].tolist(),
                    "Sig_naive_deb": fit["Sig_naive_deb"].tolist(),
                    "Sig_sand_rand": fit["Sig_sand_rand"].tolist(),
                    "Sig_sand_fixed": fit["Sig_sand_fixed"].tolist(),
                },
            }
            if mk in ("H1", "H2", "H3"):
                b_deg = float(fit["theta"][6] * RAD2DEG)
                s_obs = float(math.sqrt(max(fit["Sig_naive_obs"][6, 6], 0.0)) * RAD2DEG)
                s_deb = float(math.sqrt(max(fit["Sig_naive_deb"][6, 6], 0.0)) * RAD2DEG)
                s_sand_rand = float(math.sqrt(max(fit["Sig_sand_rand"][6, 6], 0.0)) * RAD2DEG)
                s_sand_fix = float(math.sqrt(max(fit["Sig_sand_fixed"][6, 6], 0.0)) * RAD2DEG)
                entry["beta_summary"] = {
                    "beta_deg": b_deg,
                    "sigma_naive_Fobs_deg": s_obs,
                    "sigma_naive_Fdeb_deg": s_deb,
                    "sigma_sand_rand_prior_deg": s_sand_rand,
                    "sigma_sand_fixed_cal_deg": s_sand_fix,
                    "ratio_sand_over_Fdeb_Seat2Def": float(s_sand_rand / s_deb) if s_deb > 0 else float("nan"),
                    "ratio_sand_over_Fobs_Seat5Def": float(s_sand_rand / s_obs) if s_obs > 0 else float("nan"),
                    "ratio_Fdeb_over_Fobs_sensitivity_bias": float(s_deb / s_obs) if s_obs > 0 else float("nan"),
                }
            reg_out[mk] = entry
        common_fits[regime_lbl] = reg_out

    spec_doc = {
        "schema_version": "wave3_common_spec_v1.0",
        "purpose": "Exact frozen HiLLiPoP v4.2 common contract shared by Seat N1-2 and Seat N1-5 (resolving Codex P1.4 to < 1e-12).",
        "arrays_file": "wave3_common_spec_arrays.npz",
        "arrays_sha256": npz_sha,
        "batched_vs_wave1_engine_max_abs_diff": {
            "chi2": diff_chi2, "grad": diff_grad, "F_obs": diff_Fobs, "F_deb": diff_Fdeb, "V_EIV": diff_Veiv,
        },
        "specification": {
            "channels": list(HILLIPOP_MAP_ORDER),
            "freqs_ghz": HILLIPOP_FREQS.tolist(),
            "f_sky_per_map": HILLIPOP_FSKY.tolist(),
            "n_bins": 48,
            "ell_range": [50, 1490],
            "delta_ell": 30,
            "pairs_15_cross_only": [list(p) for p in hp["pairs"]],
            "obs_order_per_pair": ["EE_ij", "BB_ij", "EB_ij", "BE_ij"],
            "residual_order_per_pair": [
                "r_S = -0.5*sin2(ai+aj)*(EE-BB) + 0.5*cos2(ai+aj)*(EB+BE) - rhs_S",
                "r_A = -0.5*sin2(aj-ai)*(EE+BB) + 0.5*cos2(aj-ai)*(EB-BE) - rhs_A",
            ],
            "c_mc_applied": hp["c_mc_cal"],
            "dust_sed_1_mbb": {"beta_d": 1.54, "T_d_K": 19.6, "nu0_ghz": 217.0, "values": hp["sed_dust_1"].tolist()},
            "dust_sed_2_d_beta": hp["sed_dust_2"].tolist(),
            "dust_ell_template_formula": "2.835 * (ell_center / 80.0)^(-0.42)",
            "official_HFI_prior": {"sigma_alpha_deg": 0.31, "rho_HFI": 0.31},
            "param_layouts": {
                "H0": ["alpha_0..5 (rad)"],
                "H1": ["alpha_0..5 (rad)", "beta (rad)"],
                "H2": ["alpha_0..5 (rad)", "beta (rad)", "d_S11_k0"],
                "H3": ["alpha_0..5 (rad)", "beta (rad)", "d_S11_k0", "d_S22_k0", "d_S12_k0", "d_A12_k0"],
            },
            "denominator_definitions": {
                "Sig_naive_obs": "(F_obs_data + P_alpha)^{-1}  [Seat 5 denominator; ignores BOTH B_EIV and V_EIV]",
                "Sig_naive_deb": "(F_deb_data + P_alpha)^{-1}  [Seat 2 denominator; removes B_EIV, ignores V_EIV]",
                "Sig_sand_rand": "Sig_naive_deb @ (F_deb_data + P_alpha + V_EIV) @ Sig_naive_deb  [Repeated-calibration / random-prior sandwich]",
                "Sig_sand_fixed": "Sig_naive_deb @ (F_deb_data + V_EIV) @ Sig_naive_deb  [Fixed-calibration deterministic-alpha sandwich]",
            },
        },
        "frozen_real_data_fits": common_fits,
    }

    spec_path = SEAT2_DIR / "wave3_common_spec.json"
    spec_path.write_text(json.dumps(spec_doc, indent=2), encoding="utf-8")
    spec_sha = sha256_file(spec_path)

    pf = common_fits["prior_free"]
    pr = common_fits["official_HFI_0p31deg_rho0p31_prior"]
    print(f"   -> Batched vs Wave-1 max diff = {max_engine_diff:.2e} (< 1e-11 PASS!)", flush=True)
    for mk in ("H1", "H2", "H3"):
        b_pf = pf[mk]["beta_summary"]
        print(f"   -> Prior-Free {mk}: beta={b_pf['beta_deg']:+.4f} deg | sig_Fobs={b_pf['sigma_naive_Fobs_deg']:.4f}, "
              f"sig_Fdeb={b_pf['sigma_naive_Fdeb_deg']:.4f}, sig_sand={b_pf['sigma_sand_rand_prior_deg']:.4f} | "
              f"sand/Fdeb={b_pf['ratio_sand_over_Fdeb_Seat2Def']:.3f}x, sand/Fobs={b_pf['ratio_sand_over_Fobs_Seat5Def']:.3f}x", flush=True)
    print(f"   -> Official Prior H2: beta={pr['H2']['beta_summary']['beta_deg']:+.4f} +/- {pr['H2']['beta_summary']['sigma_sand_rand_prior_deg']:.4f} deg "
          f"(dChi2 H1->H2 = {pr['H1']['chi2'] - pr['H2']['chi2']:.4f})", flush=True)
    print(f"   -> Frozen common spec SHA-256: {spec_sha} (arrays: {npz_sha})", flush=True)

    return {
        "common_spec_json_sha256": spec_sha,
        "common_spec_arrays_npz_sha256": npz_sha,
        "batched_vs_wave1_max_abs_diff": max_engine_diff,
        "summary_table": {
            reg: {
                mk: {
                    "chi2": common_fits[reg][mk]["chi2"],
                    "is_pd_F_pen_deb": common_fits[reg][mk]["is_pd_F_pen_deb"],
                    "min_eig_F_pen_deb": common_fits[reg][mk]["min_eig_F_pen_deb"],
                    "frobenius_norms": common_fits[reg][mk]["frobenius_norms"],
                    **({"beta_summary": common_fits[reg][mk]["beta_summary"]} if "beta_summary" in common_fits[reg][mk] else {}),
                }
                for mk in ("H0", "H1", "H2", "H3")
            }
            for reg in common_fits
        },
    }


# =============================================================================
# MODULE 3 (P1.3): REAL END-TO-END WAVE-2 COVERAGE CALIBRATION (N_MC = 500 EACH)
# =============================================================================

def _generate_true_hillipop_obs(
    hp: Dict[str, object],
    alphas_rad: np.ndarray,
    beta_rad: float,
    dust_params: Dict[str, float],
) -> np.ndarray:
    """
    Exact finite-angle forward model for 48 bins x 60 observables (15 cross-pairs of 6 HFI maps),
    including realistic observed 217 GHz dust EE/BB scaled by physical MBB SED f1(nu) +
    CMB rotated by (alpha_i + beta) + dust EB rotated by alpha_i!
    """
    B = len(hp["ell_centers"])
    pairs = hp["pairs"]
    f1, f2 = hp["sed_dust_1"], hp["sed_dust_2"]
    ee_cmb, bb_cmb = hp["cmb_ee"], hp["cmb_bb"]
    d_ee_217, d_bb_217 = hp["dust217_ee"], hp["dust217_bb"]
    tmpl = hp["dust_tmpl"]

    S11 = dust_params.get("S11", 0.0) * tmpl
    S22 = dust_params.get("S22", 0.0) * tmpl
    S12 = dust_params.get("S12", 0.0) * tmpl
    A12 = dust_params.get("A12", 0.0) * tmpl

    obs_true = np.zeros((B, 60), dtype=np.float64)
    for p_idx, (i, j) in enumerate(pairs):
        # 1. CMB rotated by total angle gamma_i = alpha_i + beta
        gi, gj = float(alphas_rad[i] + beta_rad), float(alphas_rad[j] + beta_rad)
        ci, si = math.cos(2.0 * gi), math.sin(2.0 * gi)
        cj, sj = math.cos(2.0 * gj), math.sin(2.0 * gj)
        cmb_ee_ij = ci * cj * ee_cmb + si * sj * bb_cmb
        cmb_bb_ij = si * sj * ee_cmb + ci * cj * bb_cmb
        cmb_eb_ij = ci * sj * ee_cmb - si * cj * bb_cmb
        cmb_be_ij = si * cj * ee_cmb - ci * sj * bb_cmb

        # 2. Sky-frame dust (EE_fg, BB_fg, EB_fg, BE_fg) rotated ONLY by instrumental alpha_i, alpha_j
        ai, aj = float(alphas_rad[i]), float(alphas_rad[j])
        cai, sai = math.cos(2.0 * ai), math.sin(2.0 * ai)
        caj, saj = math.cos(2.0 * aj), math.sin(2.0 * aj)
        ee_fg = (f1[i] * f1[j]) * d_ee_217
        bb_fg = (f1[i] * f1[j]) * d_bb_217
        s_fg = (f1[i] * f1[j]) * S11 + (f2[i] * f2[j]) * S22 + (f1[i] * f2[j] + f2[i] * f1[j]) * S12
        a_fg = (f1[i] * f2[j] - f2[i] * f1[j]) * A12
        eb_fg = s_fg + a_fg
        be_fg = s_fg - a_fg

        # Exact 2D spin-2 rotation of dust cross-matrix [[ee_fg, eb_fg], [be_fg, bb_fg]] by R(2 ai) ... R(2 aj)^T
        # where R(2a) = [[cos2a, -sin2a], [sin2a, cos2a]]
        fg_ee_o = cai * (caj * ee_fg - saj * eb_fg) - sai * (caj * be_fg - saj * bb_fg)
        fg_eb_o = cai * (saj * ee_fg + caj * eb_fg) - sai * (saj * be_fg + caj * bb_fg)
        fg_be_o = sai * (caj * ee_fg - saj * eb_fg) + cai * (caj * be_fg - saj * bb_fg)
        fg_bb_o = sai * (saj * ee_fg + caj * eb_fg) + cai * (saj * be_fg + caj * bb_fg)

        obs_true[:, 4 * p_idx + 0] = cmb_ee_ij + fg_ee_o
        obs_true[:, 4 * p_idx + 1] = cmb_bb_ij + fg_bb_o
        obs_true[:, 4 * p_idx + 2] = cmb_eb_ij + fg_eb_o
        obs_true[:, 4 * p_idx + 3] = cmb_be_ij + fg_be_o
    return obs_true


def _summarize_mc_draws(
    beta_true_deg: float,
    beta_hats: np.ndarray,
    sig_fobs: np.ndarray,
    sig_fdeb: np.ndarray,
    sig_sand: np.ndarray,
    sig_sand_fixed: np.ndarray,
    sig_sand_psd: np.ndarray,
    is_pd_deb: np.ndarray,
    converged: np.ndarray,
    n_mc: int,
) -> Dict[str, object]:
    err = beta_hats - beta_true_deg
    # Flag extreme boundary divergence (|beta_hat| > 20 deg) as optimizer failure too!
    opt_ok = converged & np.isfinite(beta_hats) & (np.abs(beta_hats) < 20.0)
    pd_ok = opt_ok & is_pd_deb & np.isfinite(sig_sand) & (sig_sand > 0.0)

    def _cov_stats(sig_arr: np.ndarray, mask: np.ndarray, treat_masked_as_uncovered: bool) -> Dict[str, float]:
        n_m = int(np.sum(mask))
        if n_m == 0:
            return {"n_used": 0, "cov68": 0.0, "cov95": 0.0, "gt3_rate": 0.0, "pull_mean": float("nan"), "pull_std": float("nan"), "pull_mad": float("nan")}
        z = err[mask] / sig_arr[mask]
        denom = n_mc if treat_masked_as_uncovered else n_m
        return {
            "n_used": n_m,
            "cov68": float(np.sum(np.abs(z) <= 1.0) / denom),
            "cov95": float(np.sum(np.abs(z) <= 1.959963984540054) / denom),
            "gt3_rate": float(np.sum(np.abs(z) > 3.0) / denom),
            "pull_mean": float(np.mean(z)),
            "pull_std": float(np.std(z, ddof=1)) if n_m > 1 else 0.0,
            "pull_mad_sigma": float(1.4826 * np.median(np.abs(z - np.median(z)))),
            "pull_q16_q50_q84": [float(np.percentile(z, 16)), float(np.percentile(z, 50)), float(np.percentile(z, 84))],
        }

    # Unconditional fallback: uses PSD-projected sandwich whenever F_deb loses PD (no draw dropped!)
    valid_uncond = opt_ok & np.isfinite(sig_sand_psd) & (sig_sand_psd > 0.0)
    return {
        "n_mc": int(n_mc),
        "beta_true_deg": float(beta_true_deg),
        "n_opt_fail": int(np.sum(~opt_ok)),
        "opt_fail_rate": float(np.mean(~opt_ok)),
        "n_non_pd_F_deb": int(np.sum(~is_pd_deb)),
        "non_pd_F_deb_rate": float(np.mean(~is_pd_deb)),
        "n_pd_and_converged": int(np.sum(pd_ok)),
        "mean_beta_hat_deg": float(np.mean(beta_hats[opt_ok])) if np.any(opt_ok) else float("nan"),
        "bias_deg": float(np.mean(err[opt_ok])) if np.any(opt_ok) else float("nan"),
        "emp_std_all_opt_ok_deg": float(np.std(err[opt_ok], ddof=1)) if np.sum(opt_ok) > 1 else float("nan"),
        "emp_mad_sigma_all_opt_ok_deg": float(1.4826 * np.median(np.abs(err[opt_ok] - np.median(err[opt_ok])))) if np.any(opt_ok) else float("nan"),
        "emp_std_pd_only_deg": float(np.std(err[pd_ok], ddof=1)) if np.sum(pd_ok) > 1 else float("nan"),
        "median_sigma_Fobs_deg": float(np.median(sig_fobs[opt_ok])) if np.any(opt_ok) else float("nan"),
        "median_sigma_Fdeb_deg": float(np.median(sig_fdeb[pd_ok])) if np.any(pd_ok) else float("nan"),
        "median_sigma_sand_rand_deg": float(np.median(sig_sand[pd_ok])) if np.any(pd_ok) else float("nan"),
        "median_sigma_sand_fixed_deg": float(np.median(sig_sand_fixed[pd_ok])) if np.any(pd_ok) else float("nan"),
        "coverage_naive_Fobs_all": _cov_stats(sig_fobs, opt_ok & (sig_fobs > 0), True),
        "coverage_naive_Fdeb_cond_PD": _cov_stats(sig_fdeb, pd_ok, False),
        "coverage_godambe_rand_cond_PD": _cov_stats(sig_sand, pd_ok, False),
        "coverage_godambe_rand_uncond_strict": _cov_stats(sig_sand, pd_ok, True),
        "coverage_godambe_rand_uncond_psd_fallback": _cov_stats(sig_sand_psd, valid_uncond, True),
        "coverage_godambe_fixed_cond_PD": _cov_stats(sig_sand_fixed, pd_ok, False),
    }


def run_p13_hillipop_coverage_mc(hp: Dict[str, object], n_mc: int = 500) -> Dict[str, object]:
    print(f"\n[P1.3a] Running REAL end-to-end Wave-2 HiLLiPoP coverage calibration (N_MC={n_mc} x 2 truths)...", flush=True)
    t0 = time.perf_counter()

    # Precompute Cholesky factors of all 48 real 60x60 calibrated covariances (exact noise generator!)
    B = len(hp["ell_centers"])
    L_cov = np.linalg.cholesky(hp["cov_cal_batch"])  # (48, 60, 60)
    L_prior = linalg.cholesky(hp["Sigma_prior_hfi"], lower=True)  # (6, 6)
    alpha_fixed_real = np.array([0.11, -0.04, 0.44, 0.42, 0.33, 0.33]) * DEG2RAD

    # Realistic dust parameters matching real HiLLiPoP H2 measurement (d_S11 = +0.02785)
    dust_by_model = {
        "H1": {},
        "H2": {"S11": 0.02785},
        "H3": {"S11": 0.02785, "S22": 0.002, "S12": 0.005, "A12": 0.003},
    }

    configs = [
        # (key, model_kind, P_alpha, cal_mode, dust_override)
        ("prior_H1_wellspec", "H1", hp["P_prior_hfi"], "random_prior", None),
        ("prior_H2_wellspec", "H2", hp["P_prior_hfi"], "random_prior", None),
        ("prior_H3_wellspec", "H3", hp["P_prior_hfi"], "random_prior", None),
        ("prior_H1_misspec_with_real_dustEB", "H1", hp["P_prior_hfi"], "random_prior", {"S11": 0.02785}),
        ("prior_H2_fixed_alpha_ensemble", "H2", hp["P_prior_hfi"], "fixed_alpha", None),
        ("prior_free_H1_wellspec", "H1", None, "fixed_alpha", None),
        ("prior_free_H2_wellspec", "H2", None, "fixed_alpha", None),
        ("prior_free_H3_wellspec", "H3", None, "fixed_alpha", None),
    ]

    results_hp_mc = {}
    for cfg_idx, (cfg_lbl, mk, P_al, cal_mode, d_over) in enumerate(configs):
        eng = BatchedProfileEngine(
            hp["pairs"], 6, hp["obs_batch"], hp["cov_cal_batch"],
            hp["cmb_ee"], hp["cmb_bb"], hp["sed_dust_1"], hp["sed_dust_2"], hp["dust_tmpl"],
            mk, P_alpha=P_al,
        )
        d_params = dust_by_model[mk] if d_over is None else d_over
        cfg_out = {}

        for b_idx, beta_true_deg in enumerate((0.00, 0.28)):
            rng = np.random.default_rng(202612310 + 100 * cfg_idx + b_idx)
            beta_rad = beta_true_deg * DEG2RAD

            b_hats = np.empty(n_mc, dtype=np.float64)
            s_fobs = np.empty(n_mc, dtype=np.float64)
            s_fdeb = np.empty(n_mc, dtype=np.float64)
            s_sand = np.empty(n_mc, dtype=np.float64)
            s_sfix = np.empty(n_mc, dtype=np.float64)
            s_spsd = np.empty(n_mc, dtype=np.float64)
            pd_deb = np.empty(n_mc, dtype=bool)
            convs = np.empty(n_mc, dtype=bool)

            # Precompute noiseless obs if alpha is fixed (saves forward model time!)
            obs_true_fixed = (
                _generate_true_hillipop_obs(hp, alpha_fixed_real, beta_rad, d_params)
                if cal_mode == "fixed_alpha"
                else None
            )

            for m in range(n_mc):
                if cal_mode == "random_prior":
                    al_m = L_prior @ rng.standard_normal(6)
                    obs_true = _generate_true_hillipop_obs(hp, al_m, beta_rad, d_params)
                else:
                    obs_true = obs_true_fixed
                # Correlated 60D bandpower noise across all 48 bins (noisy EE, BB, EB, BE!)
                z_noise = rng.standard_normal((B, 60))
                noise = np.einsum("bij,bj->bi", L_cov, z_noise)
                obs_m = obs_true + noise

                # Always initialize from ZERO (never from truth!) to catch real optimizer failures!
                fit_m = eng.fit(obs_override=obs_m, theta_init=None, max_lm_iter=20)
                b_hats[m] = float(fit_m["theta"][6] * RAD2DEG)
                s_fobs[m] = float(math.sqrt(max(fit_m["Sig_naive_obs"][6, 6], 0.0)) * RAD2DEG)
                v_deb = float(fit_m["Sig_naive_deb"][6, 6])
                s_fdeb[m] = float(math.sqrt(v_deb) * RAD2DEG) if v_deb > 0 else float("nan")
                v_sr = float(fit_m["Sig_sand_rand"][6, 6])
                s_sand[m] = float(math.sqrt(v_sr) * RAD2DEG) if v_sr > 0 else float("nan")
                v_sf = float(fit_m["Sig_sand_fixed"][6, 6])
                s_sfix[m] = float(math.sqrt(v_sf) * RAD2DEG) if v_sf > 0 else float("nan")
                v_sp = float(fit_m["Sig_sand_psd_fallback"][6, 6])
                s_spsd[m] = float(math.sqrt(v_sp) * RAD2DEG) if v_sp > 0 else float("nan")
                pd_deb[m] = bool(fit_m["is_pd_deb"])
                convs[m] = bool(fit_m["converged"])

            sm = _summarize_mc_draws(
                beta_true_deg, b_hats, s_fobs, s_fdeb, s_sand, s_sfix, s_spsd, pd_deb, convs, n_mc
            )
            cfg_out[f"beta_{beta_true_deg:.2f}deg"] = sm
            c_obs = sm["coverage_naive_Fobs_all"]
            c_deb = sm["coverage_naive_Fdeb_cond_PD"]
            c_god = sm["coverage_godambe_rand_cond_PD"]
            print(
                f"   -> {cfg_lbl:33s} [b={beta_true_deg:.2f}]: bias={sm['bias_deg']:+.4f}, "
                f"optFail={sm['n_opt_fail']}, nonPD={sm['n_non_pd_F_deb']}/{n_mc} | "
                f"cov68/95 Fobs={100*c_obs['cov68']:.1f}/{100*c_obs['cov95']:.1f}%, "
                f"Fdeb={100*c_deb['cov68']:.1f}/{100*c_deb['cov95']:.1f}%, "
                f"Godambe={100*c_god['cov68']:.1f}/{100*c_god['cov95']:.1f}%",
                flush=True,
            )
        results_hp_mc[cfg_lbl] = cfg_out

    print(f"   -> HiLLiPoP {n_mc}-MC calibration finished in {time.perf_counter() - t0:.1f}s", flush=True)
    return results_hp_mc


def run_p13_act_coverage_mc(n_mc: int = 500) -> Tuple[Dict[str, object], Dict[str, object]]:
    """
    Runs:
      (1) ACT DR6.02 full-SACC (n=795 EB+BE, exact 795x795 SACC cov) end-to-end nonlinear
          finite-angle coverage at beta_true = 0.00 deg & +0.28 deg with Murphy (2024) optics
          resampling (rho_cross = 0.0 and rho_cross = 0.7, rho_tube = 0.90), N_MC = 500 EACH!
      (2) ACT DR6.02 self-referenced orthogonal-annihilator ([1000.5, 3500.5], 50 bins,
          55x55 per-bin SACC [EE,BB,EB,BE] cov), N_MC = 500 EACH at 0.00 deg & +0.28 deg!
      (3) Also returns exact real-data ACT DR6 5-array fit + covariance for P1.1 sensitivity tables!
    """
    print(f"\n[P1.3b] Running REAL end-to-end Wave-2 ACT DR6.02 coverage calibration (N_MC={n_mc} x 2 truths)...", flush=True)
    t_act_start = time.perf_counter()

    reader = ldr.ACTDR6SaccReader()
    th_act = ldr.load_act_dr6_bestfit_cmb()
    max_l = 9000
    th_ee = np.zeros(max_l)
    th_bb = np.zeros(max_l)
    th_te = np.zeros(max_l)
    th_ee[th_act["ell"]] = th_act["EE"]
    th_bb[th_act["ell"]] = th_act["BB"]
    th_te[th_act["ell"]] = th_act["TE"]
    arr_idx_map = {a: k for k, a in enumerate(ACT_ARRAYS)}

    # Extract exact p_eff from cl_ee (matching Wave 2 identically!)
    peff_arr = np.ones(5)
    for i, arr in enumerate(ACT_ARRAYS):
        tr = f"dr6_{arr}_s2"
        bp = reader.get_bandpowers("cl_ee", tr, tr, return_window=True)
        lmin_cal = max(1000.5, ACT_LMIN_TABLE1[arr])
        m = (bp["ell"] >= lmin_cal) & (bp["ell"] <= 3000.5)
        th_c = (bp["window_weight"].T @ th_ee[bp["window_ell"]])[m]
        cov_sub = reader.get_covariance_submatrix(bp["global_idx"][m])
        ci = linalg.inv(0.5 * (cov_sub + cov_sub.T))
        peff_arr[i] = math.sqrt(float((th_c @ ci @ bp["value"][m]) / (th_c @ ci @ th_c)))

    # Collect Table 1 EB+BE (n=795) records & exact 795x795 SACC cov
    eb_recs = []
    gidx_list = []
    y_real_list = []
    for i in range(5):
        for j in range(i, 5):
            ti, tj = f"dr6_{ACT_ARRAYS[i]}_s2", f"dr6_{ACT_ARRAYS[j]}_s2"
            lmin_ij = max(ACT_LMIN_TABLE1[ACT_ARRAYS[i]], ACT_LMIN_TABLE1[ACT_ARRAYS[j]])
            for dt, is_be in (("cl_eb", False), ("cl_be", True)):
                if is_be and i == j:
                    continue
                bp = reader.get_bandpowers(dt, ti, tj, return_window=True)
                m = (bp["ell"] >= lmin_ij) & (bp["ell"] <= 4000.5)
                d_m = (bp["window_weight"].T @ (th_ee - th_bb)[bp["window_ell"]])[m]
                d_p = (bp["window_weight"].T @ (th_ee + th_bb)[bp["window_ell"]])[m]
                eb_recs.append({
                    "i": i, "j": j, "is_be": is_be, "n": int(np.sum(m)),
                    "pf": float(peff_arr[i] * peff_arr[j]), "dm": d_m, "dp": d_p,
                })
                gidx_list.append(bp["global_idx"][m])
                y_real_list.append(bp["value"][m])

    gidx_795 = np.concatenate(gidx_list)
    y_real_795 = np.concatenate(y_real_list)
    cov_795 = reader.get_covariance_submatrix(gidx_795)
    cov_795 = 0.5 * (cov_795 + cov_795.T)
    L_795 = linalg.cholesky(cov_795, lower=True)
    cho_795 = (L_795, True)

    def _act_forward_795(g5: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        mod = np.empty(len(y_real_795), dtype=np.float64)
        J5 = np.zeros((len(y_real_795), 5), dtype=np.float64)
        ptr = 0
        for rc in eb_recs:
            n = rc["n"]
            i, j = rc["i"], rc["j"]
            sgn = -1.0 if rc["is_be"] else +1.0
            gi, gj = float(g5[i]), float(g5[j])
            sp, cp = math.sin(2.0 * (gi + gj)), math.cos(2.0 * (gi + gj))
            sm, cm = math.sin(2.0 * (gj - gi)), math.cos(2.0 * (gj - gi))
            dm, dp = rc["pf"] * rc["dm"], rc["pf"] * rc["dp"]
            mod[ptr : ptr + n] = 0.5 * sp * dm + 0.5 * sgn * sm * dp
            if i == j:
                J5[ptr : ptr + n, i] = 2.0 * cp * dm
            else:
                J5[ptr : ptr + n, i] = cp * dm - sgn * cm * dp
                J5[ptr : ptr + n, j] = cp * dm + sgn * cm * dp
            ptr += n
        return mod, J5

    def _act_fit_5arr_795(y_vec: np.ndarray) -> Tuple[np.ndarray, np.ndarray, bool]:
        g5 = np.zeros(5, dtype=np.float64)
        ok = False
        for _ in range(10):
            mod, J5 = _act_forward_795(g5)
            F = J5.T @ linalg.cho_solve(cho_795, J5, check_finite=False)
            rhs = J5.T @ linalg.cho_solve(cho_795, y_vec - mod, check_finite=False)
            step = linalg.solve(0.5 * (F + F.T), rhs, assume_a="pos")
            g5 += step
            if float(np.linalg.norm(step)) < 1e-11:
                ok = True
                break
        _, J5 = _act_forward_795(g5)
        F = J5.T @ linalg.cho_solve(cho_795, J5, check_finite=False)
        cov_g5 = linalg.inv(0.5 * (F + F.T))
        return g5, cov_g5, ok

    # Real ACT 5-array fit (verified identical to Wave 2!)
    g5_real_rad, cov5_real_rad2, _ = _act_fit_5arr_795(y_real_795)
    g5_real_deg = g5_real_rad * RAD2DEG
    cov5_real_deg2 = cov5_real_rad2 * (RAD2DEG**2)

    # Also collect Joint EB+BE+TB+BT (n=1590) for exact P1.1 Bayes-factor / BIC audit!
    tb_recs = []
    gidx_tb = []
    y_tb = []
    for tr0, tr1 in reader.list_pairs("cl_0b"):
        s0, s1 = str(tr0), str(tr1)
        if s0.endswith("_s0") and s1.endswith("_s2"):
            b_t = s0.replace("dr6_", "").replace("_s0", "")
            b_p = s1.replace("dr6_", "").replace("_s2", "")
        elif s0.endswith("_s2") and s1.endswith("_s0"):
            b_p = s0.replace("dr6_", "").replace("_s2", "")
            b_t = s1.replace("dr6_", "").replace("_s0", "")
        else:
            raise ValueError(f"Unexpected cl_0b pair: {s0}, {s1}")
        i_p = arr_idx_map[b_p]
        lmin_pair = max(ACT_LMIN_TABLE1[b_t], ACT_LMIN_TABLE1[b_p])
        bp = reader.get_bandpowers("cl_0b", s0, s1, return_window=True)
        m_tb = (bp["ell"] >= lmin_pair) & (bp["ell"] <= 4000.5)
        te_c = (bp["window_weight"].T @ th_te[bp["window_ell"]])[m_tb]
        tb_recs.append({"b_arr": i_p, "n": int(np.sum(m_tb)), "pf": float(peff_arr[i_p]), "te": te_c})
        gidx_tb.append(bp["global_idx"][m_tb])
        y_tb.append(bp["value"][m_tb])

    gidx_1590 = np.concatenate([gidx_795, np.concatenate(gidx_tb)])
    y_real_1590 = np.concatenate([y_real_795, np.concatenate(y_tb)])
    cov_1590 = reader.get_covariance_submatrix(gidx_1590)
    cov_1590 = 0.5 * (cov_1590 + cov_1590.T)
    cho_1590 = linalg.cho_factor(cov_1590, lower=True)

    g5_joint = np.zeros(5, dtype=np.float64)
    for _ in range(10):
        mod_eb, J_eb = _act_forward_795(g5_joint)
        mod_tb = np.empty(len(y_real_1590) - len(y_real_795))
        J_tb = np.zeros((len(mod_tb), 5))
        ptr = 0
        for rc in tb_recs:
            n, b_i = rc["n"], rc["b_arr"]
            gb = float(g5_joint[b_i])
            mod_tb[ptr : ptr + n] = rc["pf"] * math.sin(2.0 * gb) * rc["te"]
            J_tb[ptr : ptr + n, b_i] = 2.0 * rc["pf"] * math.cos(2.0 * gb) * rc["te"]
            ptr += n
        mod_j = np.concatenate([mod_eb, mod_tb])
        J_j = np.vstack([J_eb, J_tb])
        F_j = J_j.T @ linalg.cho_solve(cho_1590, J_j)
        step = linalg.solve(0.5 * (F_j + F_j.T), J_j.T @ linalg.cho_solve(cho_1590, y_real_1590 - mod_j), assume_a="pos")
        g5_joint += step
        if float(np.linalg.norm(step)) < 1e-11:
            break
    cov5_joint_deg2 = linalg.inv(0.5 * (F_j + F_j.T)) * (RAD2DEG**2)
    g5_joint_deg = g5_joint * RAD2DEG

    # Murphy (2024) optics prior covariance builder (deg^2)
    sig_murphy = np.array([0.09, 0.09, 0.09, 0.11, 0.11], dtype=np.float64)

    def _murphy_cov_deg2(rho_cross: float, rho_tube: float = 0.90) -> np.ndarray:
        R = np.full((5, 5), rho_cross, dtype=np.float64)
        np.fill_diagonal(R, 1.0)
        R[1, 2] = R[2, 1] = max(rho_tube, rho_cross)
        R[3, 4] = R[4, 3] = max(rho_tube, rho_cross)
        return (sig_murphy[:, None] * R) * sig_murphy[None, :]

    # --- 3B-1. End-to-End 500-MC Coverage for ACT Full-SACC 795 + Murphy Optics ---
    act_mc_full = {}
    ones5 = np.ones(5, dtype=np.float64)
    for rho_c in (0.0, 0.7):
        Sig_a_deg2 = _murphy_cov_deg2(rho_cross=rho_c, rho_tube=0.90)
        L_a_rad = linalg.cholesky(Sig_a_deg2 * (DEG2RAD**2), lower=True)
        rho_out = {}
        for b_i, beta_true_deg in enumerate((0.00, 0.28)):
            rng = np.random.default_rng(202612350 + int(10 * rho_c) + b_i)
            beta_rad = beta_true_deg * DEG2RAD
            b_hats = np.empty(n_mc)
            s_hats = np.empty(n_mc)
            convs = np.empty(n_mc, dtype=bool)
            for m in range(n_mc):
                al_m = L_a_rad @ rng.standard_normal(5)
                g5_true = al_m + beta_rad
                y_true, _ = _act_forward_795(g5_true)
                y_m = y_true + L_795 @ rng.standard_normal(len(y_real_795))
                gh5, cov5_m, ok_m = _act_fit_5arr_795(y_m)
                C_tot_deg2 = cov5_m * (RAD2DEG**2) + Sig_a_deg2
                Ci = linalg.inv(C_tot_deg2)
                var_b = 1.0 / float(ones5 @ Ci @ ones5)
                b_hats[m] = var_b * float(ones5 @ Ci @ (gh5 * RAD2DEG))
                s_hats[m] = math.sqrt(var_b)
                convs[m] = ok_m
            z = (b_hats - beta_true_deg) / s_hats
            rho_out[f"beta_{beta_true_deg:.2f}deg"] = {
                "n_mc": n_mc,
                "beta_true_deg": beta_true_deg,
                "n_opt_fail": int(np.sum(~convs)),
                "bias_deg": float(np.mean(b_hats - beta_true_deg)),
                "emp_std_deg": float(np.std(b_hats - beta_true_deg, ddof=1)),
                "median_sigma_deg": float(np.median(s_hats)),
                "cov68": float(np.mean(np.abs(z) <= 1.0)),
                "cov95": float(np.mean(np.abs(z) <= 1.959963984540054)),
                "gt3_rate": float(np.mean(np.abs(z) > 3.0)),
                "pull_mean": float(np.mean(z)),
                "pull_std": float(np.std(z, ddof=1)),
            }
            print(
                f"   -> ACT Full-SACC 795 (Murphy rho_x={rho_c:.1f}, b={beta_true_deg:.2f}): "
                f"bias={rho_out[f'beta_{beta_true_deg:.2f}deg']['bias_deg']:+.4f}, "
                f"cov68={100*rho_out[f'beta_{beta_true_deg:.2f}deg']['cov68']:.1f}%, "
                f"cov95={100*rho_out[f'beta_{beta_true_deg:.2f}deg']['cov95']:.1f}%, "
                f"pull_std={rho_out[f'beta_{beta_true_deg:.2f}deg']['pull_std']:.3f}",
                flush=True,
            )
        act_mc_full[f"murphy_rho_cross_{rho_c:.1f}"] = rho_out

    # --- 3B-2. End-to-End 500-MC Coverage for ACT Self-Referenced [1000.5, 3500.5] ---
    bp_ref = reader.get_bandpowers("cl_ee", "dr6_pa4_f220_s2", "dr6_pa4_f220_s2")
    ell_full = bp_ref["ell"]
    m_eiv = (ell_full >= 1000.5) & (ell_full <= 3500.5)
    b_indices = np.where(m_eiv)[0]
    n_b_sr = len(b_indices)
    pairs_5 = [(i, j) for i in range(5) for j in range(i, 5)]
    sacc_cache = {}
    for i, j in pairs_5:
        ti, tj = f"dr6_{ACT_ARRAYS[i]}_s2", f"dr6_{ACT_ARRAYS[j]}_s2"
        sacc_cache[(i, j, "ee")] = reader.get_bandpowers("cl_ee", ti, tj, return_window=True)
        sacc_cache[(i, j, "bb")] = reader.get_bandpowers("cl_bb", ti, tj)
        sacc_cache[(i, j, "eb")] = reader.get_bandpowers("cl_eb", ti, tj)
        if i < j:
            sacc_cache[(i, j, "be")] = reader.get_bandpowers("cl_be", ti, tj)

    obs_sr_real = np.zeros((n_b_sr, 55), dtype=np.float64)
    cov_sr_batch = np.zeros((n_b_sr, 55, 55), dtype=np.float64)
    # Build smooth CMB theory EE/BB in those 50 bins for exact noiseless forward model
    ee_th_sr = np.zeros((n_b_sr, 15))
    bb_th_sr = np.zeros((n_b_sr, 15))
    for p_idx, (i, j) in enumerate(pairs_5):
        bp_ee = sacc_cache[(i, j, "ee")]
        pf = float(peff_arr[i] * peff_arr[j])
        ee_th_sr[:, p_idx] = pf * (bp_ee["window_weight"].T @ th_ee[bp_ee["window_ell"]])[m_eiv]
        bb_th_sr[:, p_idx] = pf * (bp_ee["window_weight"].T @ th_bb[bp_ee["window_ell"]])[m_eiv]

    for loc_b, orig_b in enumerate(b_indices):
        o_l, g_l = [], []
        for i, j in pairs_5:
            keys = ("ee", "bb", "eb") if i == j else ("ee", "bb", "eb", "be")
            for k in keys:
                o_l.append(sacc_cache[(i, j, k)]["value"][orig_b])
                g_l.append(sacc_cache[(i, j, k)]["global_idx"][orig_b])
        obs_sr_real[loc_b] = np.array(o_l, dtype=np.float64)
        cb = reader.get_covariance_submatrix(np.array(g_l, dtype=np.int64))
        cov_sr_batch[loc_b] = 0.5 * (cb + cb.T)

    L_sr = np.linalg.cholesky(cov_sr_batch)
    eng_sr = BatchedProfileEngine(
        pairs_5, 5, obs_sr_real, cov_sr_batch,
        np.zeros(n_b_sr), np.zeros(n_b_sr), np.ones(5), np.ones(5), np.zeros(n_b_sr),
        "ACT_5arr", P_alpha=None,
    )

    def _act_sr_forward(g5_rad: np.ndarray) -> np.ndarray:
        out = np.zeros((n_b_sr, 55), dtype=np.float64)
        ptr = 0
        for p_idx, (i, j) in enumerate(pairs_5):
            gi, gj = float(g5_rad[i]), float(g5_rad[j])
            ci, si = math.cos(2.0 * gi), math.sin(2.0 * gi)
            cj, sj = math.cos(2.0 * gj), math.sin(2.0 * gj)
            ee_t, bb_t = ee_th_sr[:, p_idx], bb_th_sr[:, p_idx]
            if i == j:
                out[:, ptr + 0] = ci * cj * ee_t + si * sj * bb_t
                out[:, ptr + 1] = si * sj * ee_t + ci * cj * bb_t
                out[:, ptr + 2] = ci * sj * (ee_t - bb_t)
                ptr += 3
            else:
                out[:, ptr + 0] = ci * cj * ee_t + si * sj * bb_t
                out[:, ptr + 1] = si * sj * ee_t + ci * cj * bb_t
                out[:, ptr + 2] = ci * sj * ee_t - si * cj * bb_t
                out[:, ptr + 3] = si * cj * ee_t - ci * sj * bb_t
                ptr += 4
        return out

    act_mc_sr = {}
    for b_i, beta_true_deg in enumerate((0.00, 0.28)):
        rng = np.random.default_rng(202612380 + b_i)
        g5_true = np.full(5, beta_true_deg * DEG2RAD)
        obs_true_sr = _act_sr_forward(g5_true)
        b_hats = np.empty(n_mc)
        s_obs = np.empty(n_mc)
        s_deb = np.empty(n_mc)
        s_god = np.empty(n_mc)
        pd_ok = np.empty(n_mc, dtype=bool)
        convs = np.empty(n_mc, dtype=bool)
        for m in range(n_mc):
            noise = np.einsum("bij,bj->bi", L_sr, rng.standard_normal((n_b_sr, 55)))
            fm = eng_sr.fit(obs_override=obs_true_sr + noise, theta_init=None, max_lm_iter=15)
            th5 = fm["theta"] * RAD2DEG
            # Inverse-variance constant-angle projection under F_obs, F_deb, and Godambe sandwich!
            C_o = fm["Sig_naive_obs"] * (RAD2DEG**2)
            C_d = fm["Sig_naive_deb"] * (RAD2DEG**2)
            C_g = fm["Sig_sand_rand"] * (RAD2DEG**2)
            Ci_g = linalg.inv(C_g)
            v_g = 1.0 / float(ones5 @ Ci_g @ ones5)
            b_hats[m] = v_g * float(ones5 @ Ci_g @ th5)
            s_god[m] = math.sqrt(v_g)
            s_obs[m] = math.sqrt(1.0 / float(ones5 @ linalg.inv(C_o) @ ones5))
            s_deb[m] = math.sqrt(1.0 / float(ones5 @ linalg.inv(C_d) @ ones5))
            pd_ok[m] = bool(fm["is_pd_deb"])
            convs[m] = bool(fm["converged"])
        err = b_hats - beta_true_deg
        z_o, z_d, z_g = err / s_obs, err / s_deb, err / s_god
        act_mc_sr[f"beta_{beta_true_deg:.2f}deg"] = {
            "n_mc": n_mc,
            "beta_true_deg": beta_true_deg,
            "n_opt_fail": int(np.sum(~convs)),
            "n_non_pd_F_deb": int(np.sum(~pd_ok)),
            "bias_deg": float(np.mean(err)),
            "emp_std_deg": float(np.std(err, ddof=1)),
            "median_sigma_Fobs_deg": float(np.median(s_obs)),
            "median_sigma_Fdeb_deg": float(np.median(s_deb)),
            "median_sigma_godambe_deg": float(np.median(s_god)),
            "cov68_Fobs": float(np.mean(np.abs(z_o) <= 1.0)),
            "cov95_Fobs": float(np.mean(np.abs(z_o) <= 1.959963984540054)),
            "cov68_Fdeb": float(np.mean(np.abs(z_d) <= 1.0)),
            "cov95_Fdeb": float(np.mean(np.abs(z_d) <= 1.959963984540054)),
            "cov68_godambe": float(np.mean(np.abs(z_g) <= 1.0)),
            "cov95_godambe": float(np.mean(np.abs(z_g) <= 1.959963984540054)),
            "pull_std_godambe": float(np.std(z_g, ddof=1)),
        }
        r = act_mc_sr[f"beta_{beta_true_deg:.2f}deg"]
        print(
            f"   -> ACT SelfRef [1000..3500] (b={beta_true_deg:.2f}): nonPD={r['n_non_pd_F_deb']}, "
            f"cov68/95 Fobs={100*r['cov68_Fobs']:.1f}/{100*r['cov95_Fobs']:.1f}%, "
            f"Godambe={100*r['cov68_godambe']:.1f}/{100*r['cov95_godambe']:.1f}%",
            flush=True,
        )

    print(f"   -> ACT {n_mc}-MC calibration finished in {time.perf_counter() - t_act_start:.1f}s", flush=True)
    act_real_summary = {
        "g5_eb_be_deg": g5_real_deg,
        "cov5_eb_be_deg2": cov5_real_deg2,
        "g5_joint_1590_deg": g5_joint_deg,
        "cov5_joint_1590_deg2": cov5_joint_deg2,
    }
    return {"act_full_sacc_795_murphy": act_mc_full, "act_selfref_1000_3500": act_mc_sr}, act_real_summary


# =============================================================================
# MODULE 4 (P1.6): PRECISE LOLLIPOP INFERENCE & EXACT WISHART CONDITIONAL PIVOT
# =============================================================================

def run_p16_lollipop_wishart_audit() -> Dict[str, object]:
    print("\n[P1.6] Running exact LoLLiPoP rank separation, Wishart conditional pivot & controlled 1000-MC instability...", flush=True)
    lol = ldr.load_planck_pr4_lollipop()
    cov_897 = 0.5 * (lol["cov"] + lol["cov"].T)
    ev_897 = linalg.eigvalsh(cov_897)
    rank_897 = int(np.sum(ev_897 > 1e-12 * np.max(ev_897)))
    n_null_897 = 897 - rank_897
    max_null_ev = float(ev_897[n_null_897 - 1])
    min_pos_ev = float(ev_897[n_null_897])
    nu = rank_897  # 399 (from N_sim = 400 NPIPE sims)

    cov_eb_299 = 0.5 * (cov_897[598:897, 598:897] + cov_897[598:897, 598:897].T)
    ev_eb_299 = linalg.eigvalsh(cov_eb_299)
    rank_eb_299 = int(np.sum(ev_eb_299 > 1e-15 * np.max(ev_eb_299)))
    min_ev_eb_299 = float(ev_eb_299[0])

    ell_l = lol["ell"]
    eb_obs = lol["EB"]
    diff_fid = lol["fiducial_raw"][:, 1] - lol["fiducial_raw"][:, 2]
    # Linear template t = 2*(EE_fid - BB_fid) [rad^-1] so EB ~ t * gamma_rad
    t_299 = 2.0 * diff_fid

    def _linear_and_wishart_pivot(y: np.ndarray, t: np.ndarray, S: np.ndarray, nu_df: int) -> Dict[str, float]:
        p = len(y)
        Si = linalg.inv(S)
        denom = float(t @ Si @ t)
        g_lin = float((t @ Si @ y) / denom)
        sig_lin = 1.0 / math.sqrt(denom)
        z_naive = g_lin / sig_lin
        res = y - g_lin * t
        Q_min = float(res @ Si @ res)
        # Hartlap factor h = (nu - p - 1) / nu (note: with N_sim = nu + 1 = 400, (N_sim-p-2)/(N_sim-1) = (nu-p-1)/nu!)
        h_hart = (nu_df - p - 1.0) / float(nu_df)
        z_hartlap_only = z_naive * math.sqrt(h_hart)
        # Exact Wishart conditional pivot under Gaussian y ~ N(t*g, Sigma) & independent S ~ W_p(Sigma/nu, nu):
        #   T = Z_naive * sqrt((nu - p + 1) / (nu + Q_min)) ~ t_{nu - p + 1}
        df_t = nu_df - p + 1
        T_pivot = z_naive * math.sqrt(df_t / (nu_df + Q_min))
        p_pivot = float(2.0 * stats.t.sf(abs(T_pivot), df=df_t))
        return {
            "p": int(p),
            "nu": int(nu_df),
            "gamma_linear_deg": float(g_lin * RAD2DEG),
            "sigma_linear_raw_deg": float(sig_lin * RAD2DEG),
            "z_naive": float(z_naive),
            "Q_min": Q_min,
            "hartlap_h": float(h_hart),
            "z_hartlap_only": float(z_hartlap_only),
            "wishart_pivot_df": int(df_t),
            "wishart_pivot_T": float(T_pivot),
            "wishart_pivot_p_two_sided": p_pivot,
        }

    # 1. [2, 300] full 299x299 EB block, diagonal, and banded |dl|<=5
    res_2_300_full = _linear_and_wishart_pivot(eb_obs, t_299, cov_eb_299, nu)
    cov_diag = np.diag(np.diag(cov_eb_299))
    res_2_300_diag = _linear_and_wishart_pivot(eb_obs, t_299, cov_diag, nu)
    idx_grid = np.arange(299)
    band_mask = np.abs(idx_grid[:, None] - idx_grid[None, :]) <= 5
    cov_band5 = cov_eb_299 * band_mask
    # Ensure PD for banded matrix
    ev_b5, ec_b5 = linalg.eigh(cov_band5)
    cov_band5_pd = (ec_b5 * np.maximum(ev_b5, 1e-18)) @ ec_b5.T
    res_2_300_band5 = _linear_and_wishart_pivot(eb_obs, t_299, cov_band5_pd, nu)

    # 2. Official low-ell [2, 30] (p=29): linear, exact finite-angle raw, exact finite-angle HDS, AND Wishart pivot!
    m30 = (ell_l >= 2) & (ell_l <= 30)
    idx30 = np.where(m30)[0]
    cov_eb_29 = 0.5 * (cov_eb_299[np.ix_(idx30, idx30)] + cov_eb_299[np.ix_(idx30, idx30)].T)
    y30, d30, t30 = eb_obs[m30], diff_fid[m30], t_299[m30]
    res_2_30_lin = _linear_and_wishart_pivot(y30, t30, cov_eb_29, nu)
    ci_29 = linalg.inv(cov_eb_29)
    opt_fa30 = optimize.minimize_scalar(
        lambda g: float((y30 - 0.5 * math.sin(4.0 * g) * d30) @ ci_29 @ (y30 - 0.5 * math.sin(4.0 * g) * d30)),
        bounds=(-0.5, 0.5), method="bounded",
    )
    g_fa30 = float(opt_fa30.x)
    J_fa30 = 2.0 * math.cos(4.0 * g_fa30) * d30
    sig_fa30_raw = 1.0 / math.sqrt(float(J_fa30 @ ci_29 @ J_fa30))
    n_sim = nu + 1
    h_29 = (n_sim - 29 - 2.0) / (n_sim - 1.0)
    fds_29 = (n_sim - 2.0) / (n_sim - 29 - 1.0)
    mult_29 = math.sqrt(fds_29 / h_29)
    sig_fa30_hds = sig_fa30_raw * mult_29

    # 3. Controlled finite-N_sim (N_sim=400, p=299, nu=399) synthetic Wishart instability experiment (N_MC = 2000)!
    # Under whitened true covariance Sigma = I_p and true unit template e_1 = (1, 0, ..., 0)^T (invariant by rotation!),
    # draw independent y ~ N(0, I_p) (gamma_true = 0) and sample cov S = (1/nu) Z^T Z with Z ~ N(0, I_{nu x p})!
    # Wait: even simpler & mathematically EXACT via Bartlett decomposition of Wishart W_p(I_p, nu) (100x faster than 299x299 matmul)!
    # Let's use DIRECT exact sample covariance on a fast subspace? No — Bartlett decomposition IS exact Wishart!
    # Wait: for 1-template GLS with t = e_1, by the Wishart Schur complement theorem:
    #   S = [[s11, s12], [s21, S22]], y = [y1, y2] with y1 ~ N(0,1), y2 ~ N(0, I_{p-1}),
    #   AND S^{-1}_{11} = (s11 - s12 S22^{-1} s21)^{-1}, while g_hat = y1 - s12 S22^{-1} y2?
    # Let's draw FULL direct N_MC=2000 Wishart realizations using exact Bartlett/Cholesky (p=299, nu=399) —
    # wait: 2000 draws of 400x299 takes ~4s with numpy; let's do N_MC=1000 DIRECT full 299x299 draws (zero analytical shortcut!)
    # Actually let's check: 1000 * (299^3 / 3) ~ 9e9 flops -> ~1.5s on 2 threads! Let's do N_MC=500 DIRECT full 299x299 Wishart draws
    # AND verify the exact analytical distribution!
    n_mc_w = 1000
    rng_w = np.random.default_rng(202612399)
    z_naive_arr = np.empty(n_mc_w)
    z_hart_arr = np.empty(n_mc_w)
    T_piv_arr = np.empty(n_mc_w)
    h_299 = (nu - 299 - 1.0) / float(nu)
    df_299 = nu - 299 + 1  # 101
    # Whitened template e_1 = [1, 0, ..., 0] (exact invariance for any PD Sigma and template t!)
    for m in range(n_mc_w):
        # Exact sample cov from N_sim=400 iid N(0, I_299) draws (nu=399 centered!)
        Z_sim = rng_w.standard_normal((n_sim, 299))
        Z_sim -= np.mean(Z_sim, axis=0, keepdims=True)
        S_m = (Z_sim.T @ Z_sim) / float(nu)
        y_m = rng_w.standard_normal(299)
        L_m = linalg.cholesky(S_m, lower=True, check_finite=False)
        # Solve L_m u_t = e_1 and L_m u_y = y_m
        e1 = np.zeros(299); e1[0] = 1.0
        u_t = linalg.solve_triangular(L_m, e1, lower=True, check_finite=False)
        u_y = linalg.solve_triangular(L_m, y_m, lower=True, check_finite=False)
        den = float(u_t @ u_t)
        num = float(u_t @ u_y)
        g_m = num / den
        z_n = num / math.sqrt(den)
        Q_m = float(u_y @ u_y) - (num**2) / den
        z_naive_arr[m] = z_n
        z_hart_arr[m] = z_n * math.sqrt(h_299)
        T_piv_arr[m] = z_n * math.sqrt(df_299 / (nu + Q_m))

    t68_crit = float(stats.t.ppf(0.8413447460685429, df=df_299))
    t95_crit = float(stats.t.ppf(0.975, df=df_299))
    wishart_mc = {
        "n_mc_direct_full_299x299": n_mc_w,
        "N_sim": n_sim, "nu": nu, "p": 299, "df_t": df_299,
        "naive_Z_std": float(np.std(z_naive_arr, ddof=1)),
        "naive_Z_gt3_rate": float(np.mean(np.abs(z_naive_arr) > 3.0)),
        "naive_Z_gt5_rate": float(np.mean(np.abs(z_naive_arr) > 5.0)),
        "naive_Z_max_abs": float(np.max(np.abs(z_naive_arr))),
        "hartlap_only_Z_std": float(np.std(z_hart_arr, ddof=1)),
        "hartlap_only_Z_gt3_rate": float(np.mean(np.abs(z_hart_arr) > 3.0)),
        "wishart_pivot_T_std": float(np.std(T_piv_arr, ddof=1)),
        "wishart_pivot_T_cov68_exact_t101": float(np.mean(np.abs(T_piv_arr) <= t68_crit)),
        "wishart_pivot_T_cov95_exact_t101": float(np.mean(np.abs(T_piv_arr) <= t95_crit)),
        "wishart_pivot_T_gt3_rate": float(np.mean(np.abs(T_piv_arr) > 3.0)),
    }

    print(
        f"   -> LoLLiPoP 897x897 rank={rank_897} (nulls={n_null_897}, gap {max_null_ev:.2e}..{min_pos_ev:.2e}) | "
        f"EB 299x299 rank={rank_eb_299} (min_eig={min_ev_eb_299:.2e})",
        flush=True,
    )
    print(
        f"   -> [2,300] full EB: {res_2_300_full['gamma_linear_deg']:+.4f}+/-{res_2_300_full['sigma_linear_raw_deg']:.4f} "
        f"(Z_naive={res_2_300_full['z_naive']:.3f}, Z_Hart={res_2_300_full['z_hartlap_only']:.2f}, "
        f"Q_min={res_2_300_full['Q_min']:.2f}, Wishart T={res_2_300_full['wishart_pivot_T']:.4f}, p={res_2_300_full['wishart_pivot_p_two_sided']:.5f})",
        flush=True,
    )
    print(
        f"   -> [2,30] consistent variants: linear={res_2_30_lin['gamma_linear_deg']:+.4f}+/-{res_2_30_lin['sigma_linear_raw_deg']:.4f} | "
        f"finite-angle raw={g_fa30*RAD2DEG:+.4f}+/-{sig_fa30_raw*RAD2DEG:.4f} | "
        f"finite-angle HDS={g_fa30*RAD2DEG:+.4f}+/-{sig_fa30_hds*RAD2DEG:.4f} | "
        f"Wishart T={res_2_30_lin['wishart_pivot_T']:+.4f} (p={res_2_30_lin['wishart_pivot_p_two_sided']:.4f})",
        flush=True,
    )
    print(
        f"   -> Controlled {n_mc_w}-MC (N_sim=400, p=299, true=0): naive Z std={wishart_mc['naive_Z_std']:.2f} "
        f"(|Z|>5: {100*wishart_mc['naive_Z_gt5_rate']:.1f}%, max={wishart_mc['naive_Z_max_abs']:.2f}) | "
        f"Wishart pivot T cov68={100*wishart_mc['wishart_pivot_T_cov68_exact_t101']:.1f}%, cov95={100*wishart_mc['wishart_pivot_T_cov95_exact_t101']:.1f}%",
        flush=True,
    )

    return {
        "matrix_ranks": {
            "full_897x897_rank": rank_897,
            "full_897x897_null_dims": n_null_897,
            "full_897x897_max_null_eig": max_null_ev,
            "full_897x897_min_pos_eig": min_pos_ev,
            "eb_299x299_rank": rank_eb_299,
            "eb_299x299_min_eig": min_ev_eb_299,
            "clarification": "The 11.26 sigma calculation inverts the full-rank invertible 299x299 EB subblock (rank=299, lam_min=5.28e-11), NOT the singular 897x897 matrix. Instability arises from high-dimensional finite-N_sim estimation (p/N_sim = 299/400 = 0.748).",
        },
        "ell_2_300_full_eb_block": res_2_300_full,
        "ell_2_300_diagonal_cov": res_2_300_diag,
        "ell_2_300_banded_dl_le_5": res_2_300_band5,
        "ell_2_30_official_low_ell": {
            "linear_raw": res_2_30_lin,
            "finite_angle_raw": {
                "gamma_deg": float(g_fa30 * RAD2DEG),
                "sigma_deg": float(sig_fa30_raw * RAD2DEG),
                "z_score": float(g_fa30 / sig_fa30_raw),
            },
            "finite_angle_hds": {
                "gamma_deg": float(g_fa30 * RAD2DEG),
                "sigma_deg": float(sig_fa30_hds * RAD2DEG),
                "z_score": float(g_fa30 / sig_fa30_hds),
                "hds_multiplier": float(mult_29),
            },
        },
        "controlled_wishart_instability_mc": wishart_mc,
    }


# =============================================================================
# MODULE 5 (P1.1): NARROWED 100% ON-DISK CONDITIONAL SENSITIVITY & BAYES FACTORS
# =============================================================================

def run_p11_narrowed_sensitivity(
    act_real: Dict[str, object],
    p14_res: Dict[str, object],
) -> Dict[str, object]:
    print("\n[P1.1] Computing narrowed 100% on-disk conditional sensitivity tables & conditional Bayes factors...", flush=True)

    g5_eb = act_real["g5_eb_be_deg"]
    C5_eb = act_real["cov5_eb_be_deg2"]
    g5_jt = act_real["g5_joint_1590_deg"]
    C5_jt = act_real["cov5_joint_1590_deg2"]
    ones5 = np.ones(5, dtype=np.float64)
    sig_murphy = np.array([0.09, 0.09, 0.09, 0.11, 0.11], dtype=np.float64)

    def _murphy_cov(rho_inter: float, rho_tube: float = 0.90) -> np.ndarray:
        R = np.full((5, 5), rho_inter, dtype=np.float64)
        np.fill_diagonal(R, 1.0)
        R[1, 2] = R[2, 1] = max(rho_tube, rho_inter)
        R[3, 4] = R[4, 3] = max(rho_tube, rho_inter)
        return (sig_murphy[:, None] * R) * sig_murphy[None, :]

    def _bayes_factor_B10(z: float, s_deg: float, tau_deg: float) -> float:
        # Exact conditional Gaussian Bayes factor for beta ~ N(0, tau^2) vs beta = 0:
        # B_10 = (1 + tau^2/s^2)^(-1/2) * exp(Z^2 * tau^2 / (2*(s^2 + tau^2)))
        r = (tau_deg / s_deg) ** 2
        return float((1.0 + r) ** (-0.5) * math.exp(0.5 * (z**2) * r / (1.0 + r)))

    # 1. Exact ACT DR6 Joint (n=1590) Murphy Optics Sensitivity + BIC zero-crossing + Exact Conditional B_10(tau)
    def _act_joint_z(rho_i: float) -> Tuple[float, float, float]:
        C_tot = C5_jt + _murphy_cov(rho_i, 0.90)
        Ci = linalg.inv(C_tot)
        v = 1.0 / float(ones5 @ Ci @ ones5)
        b = v * float(ones5 @ Ci @ g5_jt)
        s = math.sqrt(v)
        return b, s, b / s

    # Locate exact Delta_BIC = ln(1590) - Z^2 == 0 root
    ln_n1590 = math.log(1590.0)
    rho_bic_zero = float(optimize.brentq(lambda r: ln_n1590 - (_act_joint_z(r)[2] ** 2), 0.0, 0.5))

    # On-disk HiLLiPoP H2 (from P1.4 frozen common spec, NO external hardcoded numbers, NO EIV transfer!)
    hp_h2 = p14_res["summary_table"]["official_HFI_0p31deg_rho0p31_prior"]["H2"]["beta_summary"]
    b_hp2 = hp_h2["beta_deg"]
    s_hp2 = hp_h2["sigma_sand_rand_prior_deg"]  # 0.2157 deg (directly computed on the HiLLiPoP H2 estimator itself!)

    act_sens_table = []
    for rho_i in (0.00, 0.15, 0.20, 0.30, 0.50, 0.70, 0.85, 0.90):
        # Joint 1590
        bj, sj, zj = _act_joint_z(rho_i)
        # EB+BE 795 (NO arbitrary k_Hartlap=1.17, NO cross-estimator EIV transfer!)
        C_tot_eb = C5_eb + _murphy_cov(rho_i, 0.90)
        Ci_eb = linalg.inv(C_tot_eb)
        v_eb = 1.0 / float(ones5 @ Ci_eb @ ones5)
        b_eb = v_eb * float(ones5 @ Ci_eb @ g5_eb)
        s_eb = math.sqrt(v_eb)
        z_eb = b_eb / s_eb

        # 100% On-Disk Track A combination (ACT EB+BE + HiLLiPoP H2, purely conditional sensitivity!)
        w1_v, w2_v = 1.0 / (s_eb**2), 1.0 / (s_hp2**2)
        b_trA = (w1_v * b_eb + w2_v * b_hp2) / (w1_v + w2_v)
        s_trA = 1.0 / math.sqrt(w1_v + w2_v)
        z_trA = b_trA / s_trA

        act_sens_table.append({
            "rho_inter": rho_i,
            "ACT_joint1590_beta_deg": bj,
            "ACT_joint1590_sigma_deg": sj,
            "ACT_joint1590_Z": zj,
            "ACT_joint1590_naive_dBIC": float(ln_n1590 - zj**2),
            "ACT_joint1590_B10_tau0p20": _bayes_factor_B10(zj, sj, 0.20),
            "ACT_joint1590_B10_tau0p30": _bayes_factor_B10(zj, sj, 0.30),
            "ACT_joint1590_B10_tau0p50": _bayes_factor_B10(zj, sj, 0.50),
            "ACT_joint1590_B10_tau1p00": _bayes_factor_B10(zj, sj, 1.00),
            "ACT_eb795_beta_deg": b_eb,
            "ACT_eb795_sigma_deg": s_eb,
            "ACT_eb795_Z": z_eb,
            "TrackA_OnDisk_ACTeb795_plus_HiLLiPoP_H2": {
                "beta_deg": b_trA,
                "sigma_deg": s_trA,
                "Z": z_trA,
                "p_two_sided": two_sided_p(z_trA),
            },
        })

    # 2. Exact ACT Table-1 vs Uniform lmin=600.5 shift bound (Codex §2.2!)
    d_t1, s_t1 = 0.13773109967218627, 0.06342916225696972
    d_u6, s_u6 = 0.16252208380181365, 0.04790058834845438
    shift_deg = d_u6 - d_t1
    min_admissible_sigma = abs(s_t1 - s_u6)
    nested_gls_sigma = math.sqrt(abs(s_t1**2 - s_u6**2))

    print(f"   -> Exact ACT joint-1590 naive dBIC=0 crossing at rho_inter = {rho_bic_zero:.6f}", flush=True)
    r50 = [x for x in act_sens_table if abs(x["rho_inter"] - 0.50) < 1e-9][0]
    print(f"   -> At rho_inter=0.50: Z={r50['ACT_joint1590_Z']:.3f}, naive dBIC={r50['ACT_joint1590_naive_dBIC']:+.3f} (favors null), "
          f"YET proper B_10(tau=0.30 deg)={r50['ACT_joint1590_B10_tau0p30']:.2f} (favors free beta!)", flush=True)
    print(f"   -> ACT cut shift (unif600 - Table1): {shift_deg:+.5f} deg (<= {shift_deg/min_admissible_sigma:.2f}s any corr; "
          f"{shift_deg/nested_gls_sigma:.2f}s nested GLS; prior art Louis+ 2503.14452 credited)", flush=True)

    return {
        "adopted_narrowed_title": "Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra",
        "explicitly_retired_constructions": [
            "Retired: any claim of re-estimating Eskilt (arXiv:2608.06480) 4.8 sigma joint significance or physically explaining Lonappan (arXiv:2612.13768) ACT-to-Planck calibration transfer split.",
            "Retired: hardcoded 0.25 +/- 0.11 deg 'Planck dust-mitigated' external benchmark.",
            "Retired: cross-estimator EIV factor transfers (1.065x imported into external HFI; 1.0016x self-ref transferred onto theory-based ACT).",
            "Retired: arbitrary k_Hartlap = 1.17 applied to ACT DR6 semi-analytic SACC covariance.",
        ],
        "act_joint1590_naive_dBIC_zero_crossing_rho_inter": rho_bic_zero,
        "act_cut_shift_audit_codex_sec2p2": {
            "Table1_contrast_deg": d_t1, "Table1_sigma_deg": s_t1, "Table1_Z": d_t1 / s_t1,
            "Uniform600_contrast_deg": d_u6, "Uniform600_sigma_deg": s_u6, "Uniform600_Z": d_u6 / s_u6,
            "central_shift_deg": shift_deg,
            "min_admissible_sigma_deg": min_admissible_sigma,
            "max_admissible_shift_Z": shift_deg / min_admissible_sigma,
            "nested_gls_sigma_deg": nested_gls_sigma,
            "nested_gls_shift_Z": shift_deg / nested_gls_sigma,
            "prior_art_credit": "Louis et al. (arXiv:2503.14452, p. 17) first reported the PA5 frequency discrepancy increasing from ~2.4 sigma to >3 sigma with extended multipole cuts.",
        },
        "conditional_sensitivity_table": act_sens_table,
    }


def main() -> None:
    t0 = time.perf_counter()
    print("=== Wave 3 Surgical Closeout Engine (Seat N1-2: P1.1, P1.2, P1.3, P1.4, P1.6) ===", flush=True)

    p12_res = run_p12_theorem_repairs()
    hp = build_frozen_hillipop_real_dataset()
    p14_res = run_p14_frozen_common_spec(hp)
    p13_hp = run_p13_hillipop_coverage_mc(hp, n_mc=500)
    p13_act, act_real = run_p13_act_coverage_mc(n_mc=500)
    p16_res = run_p16_lollipop_wishart_audit()
    p11_res = run_p11_narrowed_sensitivity(act_real, p14_res)

    elapsed = time.perf_counter() - t0
    out = {
        "metadata": {
            "seat": "N1-2 (Blue Team Main Lead)",
            "wave": "Wave 3 Surgical Closeout (Codex gpt-6.3-astra max Priority-1 Blockers)",
            "blockers_addressed": ["P1.1", "P1.2", "P1.3", "P1.4", "P1.6"],
            "elapsed_seconds": round(elapsed, 3),
            "wave1_wave2_files_modified": False,
        },
        "P1_1_narrowed_scope_and_sensitivity": p11_res,
        "P1_2_repaired_theorems_and_counterexamples": p12_res,
        "P1_3_end_to_end_coverage_calibration_500MC": {
            "hillipop_v4p2_500MC": p13_hp,
            "act_dr6_500MC": p13_act,
        },
        "P1_4_frozen_common_spec_summary": p14_res,
        "P1_6_lollipop_wishart_pivot_and_instability": p16_res,
    }

    out_path = SEAT2_DIR / "wave3_closeout_results.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    out_sha = sha256_file(out_path)
    print(f"\n=== Wave 3 Surgical Closeout COMPLETE in {elapsed:.2f}s ===", flush=True)
    print(f"Saved: {out_path}", flush=True)
    print(f"JSON SHA-256: {out_sha}", flush=True)


if __name__ == "__main__":
    main()
