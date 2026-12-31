#!/usr/bin/env python3
"""
Wave 5 Final Surgical Closeout Engine — Topic N1 (Seat N1-2, Blue Team Main Lead)
=================================================================================
Strictly additive closeout inside `seat-2/` resolving ALL Codex Round-3
(`gpt-6.3-astra max`, 77/100 Major Revision) defects assigned to Seat N1-2:

  Priority 1 (Blocker #2 — Unified Production & Certification Optimization Policy):
    - Eliminates the Wave-4 split between certification (`multistart=True`) and
      production (`multistart=False`) by defining ONE single unified zero-initialized
      production solver `UnifiedBoundedProfileEngine.fit_production(obs_override=...)`
      with ZERO policy toggle arguments, used identically in BOTH noiseless recovery
      certification (18/18 injections across HiLLiPoP H1/H2/H3, ACT n=795 & n=1590,
      LoLLiPoP [2, 30] at beta_inj in {0.3, 5.0} deg) AND all 13,000 conditional
      parametric Monte Carlo fits (16 x 500 = 8,000 HiLLiPoP + 10 x 500 = 5,000 ACT).
    - Algorithm: Stage 1 stagnation-aware bounded damped Levenberg-Marquardt from
      exact zero initialization inside the injective fundamental domain
      [-22.0, +22.0] deg; Stage 2 diagonal-preconditioned bounded L-BFGS-B
      (ftol=0.0, gtol=1e-12, maxcor=20, maxiter=300) + active-set exact central-
      difference Newton polish on free KKT coordinates.
    - Convergence predicate: strictly `kkt_grad_scaled < 1e-8` and finite parameters
      (NEVER trusts SciPy `res.success` or loose `1e-4` fallbacks; verified via
      explicit anti-false-convergence regression check against Wave 4's H3 5 deg
      false-convergence point at `5.000173048802 deg`, `kkt = 7.855e-5`).
    - Explicitly computes and discloses the ACT self-referenced block-diagonal
      qualification: 30 independent 55x55 blocks across [1000.5, 3500.5] with fixed
      instrumental angles, omitting max inter-bin |corr| = 0.04720 in the full
      1650x1650 SACC covariance submatrix.

  Priority 2 (Blocker #4 — Complete Two-Part Repair of Theorem 3.2):
    - Part A (Exact First-Order Local Estimability): c^T theta is first-order locally
      estimable at theta_0 iff c in row(J(theta_0)).
    - Part B (Sufficient Conditions for Nonlinear Local Identifiability via the
      Constant-Rank Theorem): If rank J(theta) is constant on an open neighborhood U
      of theta_0 AND c in row(J(theta)) identically on U (in particular, automatically
      when J(theta_0) has full column rank by the Immersion Theorem), then c^T theta
      is nonlinearly locally identifiable on a neighborhood W subset U of theta_0.
    - Numerically verifies Codex's exact 4-channel, 6-pair, 1-bin prior-free H1
      nonlinear counterexample (S_CMB = diag(2, 1), S_fg = diag(1, 1 + cos 20 deg),
      alpha_i = 0, beta = 5 deg) along alpha_i = a, beta(a) = (1/4) arcsin[sin 20 deg
      * cos(4a)] at a in {0, 0.001, 0.1, 1.0, 2.0} deg: chi^2 < 1e-30, strictly PD
      diagonal S_fg(a), beta'(0) = 0, beta''(0) = -4 tan(20 deg) != 0, rank J = 4/5,
      e_beta in row(J) ONLY at a = 0 (proj_res < 1e-15) while failing for all a != 0
      (proj_res = 1.270e-5 at 0.001 deg, 1.269e-2 at 1.0 deg).
    - Also verifies an explicit singular rank-drop toy map G(x, y) = (x - y^2,
      (x - y^2) y), full column rank of prior-free HiLLiPoP H1/H2/H3 (7/7, 8/8, 11/11),
      and repairs the logical wording on Codex's 3-bin achromatic F=1 example (rank 6/6,
      det = -4): proves `1 in span(F)` is INSUFFICIENT for beta non-identifiability
      under restricted templates.

  Priority 3 (Zero-Drift 100% Programmatic Rendering + In-Memory Negative Controls):
    - Dynamic gate evaluation purely from raw numerical arrays (never trusting stored
      summary flags or precomputed errors).
    - 6 automated in-memory raw-array negative controls verifying that mutating H3
      noiseless recovery, stale stored error, ACT impossible failure counts (400
      nonconverged with 476/500 covered), Theorem 3.2 counterexample chi^2, CP
      endpoint (+0.001), or k95 < k68 flips BOTH programmatic verdicts AND the
      rendered Markdown report from PASS to FAIL.
    - Strict RFC-8259 JSON (`allow_nan=False`, duplicate-key rejection), zero banned
      hype words, and full 64-hex SHA-256 preservation verification for all 14 untouched
      wave1..wave4 artifacts in `seat-2/`.

Hardware cap: CPU-only, OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2, ZERO GPU, RAM < 2 GB.
"""

from __future__ import annotations

import os

os.environ["OMP_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import copy
import hashlib
import json
import math
import re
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
import wave3_closeout as w3  # noqa: E402
import wave4_closeout as w4  # noqa: E402

DEG2RAD = math.pi / 180.0
RAD2DEG = 180.0 / math.pi

FUND_BOUND_DEG = 22.0
FUND_BOUND_RAD = FUND_BOUND_DEG * DEG2RAD
BOUNDARY_HIT_DEG = 21.95
KKT_CONVERGENCE_TOL = 1e-8  # Strict KKT gradient convergence gate (10,000x stricter than Wave 4's 1e-4)

ACT_ARRAYS = ("pa4_f220", "pa5_f090", "pa5_f150", "pa6_f090", "pa6_f150")
ACT_LMIN_TABLE1 = {
    "pa4_f220": 1000.5,
    "pa5_f090": 1000.5,
    "pa5_f150": 800.5,
    "pa6_f090": 1000.5,
    "pa6_f150": 600.5,
}

# Frozen expected SHA-256 digests of all 14 existing wave1..wave4 artifacts in seat-2/
UNTOUCHED_ARCHIVE_DIGESTS: Dict[str, str] = {
    "wave1_birefringence_engine.py": "7ab50915e3d3ba99ab661a9666cd98426d629c71fdaf23675c1f0aa0b2da8e55",
    "wave1_blue_results.json": "40e73852e61d90ef1da094a17feb94f2aacaca325d89a4c98ec5dc96fad6be0a",
    "wave1_blue_theory.md": "37f7c21670a43d95d9740f9648ecc86222d79f64e33a1ed177a795607f130501",
    "wave2_real_data_pipeline.py": "292a14bc7ad4dd03608bbebdf07677f98ae18c44da1a6f8b252ada0f4c4ce756",
    "wave2_real_data_report.md": "bffbb51789f3e287bec0894ccf2d86e6acfd74bdb658dc687cfc0deed30690b6",
    "wave2_real_data_results.json": "1ced7c7ae27790930ee73ab239ebeea9d40f5db7248c9017ff4b02ef283541c9",
    "wave3_closeout.py": "0e81389500e22f6f00a358e5a3affcecaefd82ccca7b60738e50abd1b34280aa",
    "wave3_closeout_report.md": "c53aa64f996bd68e6826873ac7d4e2e16308172c668f6acdac24357635d707f5",
    "wave3_closeout_results.json": "9cd0e81f8ea2349102c720bd518cad03b696b5b1bff2acbcb395e230d2900374",
    "wave3_common_spec.json": "c78b9850da0e37719527f450c2ae611778c89a10303b3da08cbbc9b5a5753f17",
    "wave3_common_spec_arrays.npz": "b6ba8e70eb0fedc78a1d6dca7f4516227c4b2baf0583d3e6814cf2165a763fd4",
    "wave4_closeout.py": "eaa8ab6a117c4a7627aad8045c197b909f29dbcdc3f6d84f95ba7aa5dbb061e4",
    "wave4_closeout_report.md": "2794c0cf3a0df68e3844c78937969c46bd4dfd4fe5bf249fbdaf32b16fe60254",
    "wave4_closeout_results.json": "14dcf55e1abcd4aaf8e7e82c7bd5e5a8fe2fc85d2564e30a3a3642dfd6c2f788",
}

BANNED_HYPE_PATTERNS: Tuple[str, ...] = (
    r"\bnobel\b",
    r"\bbreakthrough\b",
    r"\bparadigm\s+shift\b",
    r"\brevolutionary\b",
    r"\bsmoking\s+gun\b",
    r"\b100%\s+proven\b",
    r"\bguaranteed\s+acceptance\b",
    r"\b9/9\s+closed\b",
    r"\bzero\s+remaining\b",
    r"\bdefinitive\s+discovery\b",
    r"\bundeniable\b",
    r"\bworld[- ]first\b",
)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def clopper_pearson_95(k: int, n: int) -> Tuple[float, float]:
    """Exact two-sided 95% Clopper-Pearson binomial confidence interval for k / n."""
    assert 0 <= k <= n and n > 0, f"Invalid binomial counts k={k}, n={n}"
    lo = 0.0 if k == 0 else float(stats.beta.ppf(0.025, k, n - k + 1))
    hi = 1.0 if k == n else float(stats.beta.ppf(0.975, k + 1, n - k))
    return lo, hi


def _clean_float(x: float) -> Optional[float]:
    return None if (not math.isfinite(x)) else float(x)


def strict_json_loads(text: str) -> object:
    """Strict RFC-8259 parser rejecting duplicate keys and non-finite constants."""

    def _no_dup_pairs(pairs: List[Tuple[str, object]]) -> Dict[str, object]:
        obj: Dict[str, object] = {}
        for k, v in pairs:
            if k in obj:
                raise ValueError(f"Duplicate JSON key detected: {k!r}")
            obj[k] = v
        return obj

    def _reject_const(tok: str) -> object:
        raise ValueError(f"Non-RFC-8259 JSON constant detected: {tok!r}")

    return json.loads(text, object_pairs_hook=_no_dup_pairs, parse_constant=_reject_const)


def verify_untouched_archive() -> Dict[str, object]:
    """Verify byte-for-byte SHA-256 preservation of all 14 wave1..wave4 artifacts."""
    checked = {}
    all_match = True
    for fname, expected in UNTOUCHED_ARCHIVE_DIGESTS.items():
        fpath = SEAT2_DIR / fname
        actual = sha256_file(fpath) if fpath.exists() else "MISSING"
        ok = (actual == expected)
        all_match = all_match and ok
        checked[fname] = {
            "bytes": int(fpath.stat().st_size) if fpath.exists() else -1,
            "sha256": actual,
            "expected_sha256": expected,
            "preserved": ok,
        }
    assert all_match, f"Archive preservation violation detected: {checked}"
    return {
        "n_files_checked": len(checked),
        "all_preserved": all_match,
        "files": checked,
    }


# =============================================================================
# PRIORITY 1 (BLOCKER #2): SINGLE UNIFIED PRODUCTION OPTIMIZATION ENGINE
# =============================================================================

class UnifiedBoundedProfileEngine(w3.BatchedProfileEngine):
    """
    Single unified zero-initialized production profile-likelihood optimizer inside
    the injective fundamental domain D_fund = [-22.0 deg, +22.0 deg].

    Policy invariants (enforced by construction — NO separate certification flags):
      1. `fit_production(obs_override=...)` takes NO `multistart`, `theta_init`, or
         iteration-budget override arguments. Every noiseless certification call and
         every Monte Carlo call executes the exact same deterministic code path from
         `theta_0 = 0`.
      2. Convergence is decided strictly by the KKT box-projected scaled gradient
         norm `kkt_grad_scaled < 1e-8` (with finite parameters) — NEVER trusting
         SciPy `res.success` or Wave 4's loose `1e-4` fallback.
    """

    POLICY_ID = "UNIFIED_ZERO_INIT_LM60_PRECOND_LBFGSB_ACTIVESET_NEWTON_KKT1E-8"

    def _n_ang(self) -> int:
        return self.n_nu + (1 if self.has_beta else 0)

    def _kkt_projected_grad_scaled(self, th: np.ndarray, grad: np.ndarray, F_pen: np.ndarray) -> float:
        n_ang = self._n_ang()
        sc = np.sqrt(2.0 * np.maximum(np.diag(F_pen), 1e-12))
        pg = grad.copy()
        for idx in range(n_ang):
            if th[idx] <= -FUND_BOUND_RAD + 1e-9 and pg[idx] > 0.0:
                pg[idx] = 0.0
            elif th[idx] >= FUND_BOUND_RAD - 1e-9 and pg[idx] < 0.0:
                pg[idx] = 0.0
        return float(np.max(np.abs(pg) / sc))

    def _eval_with_prior(
        self,
        th: np.ndarray,
        obs_override: Optional[np.ndarray],
        need_fisher: bool = True,
    ) -> Tuple[float, np.ndarray, Optional[np.ndarray]]:
        ev = self.eval_all(th, obs_override=obs_override, need_fisher=need_fisher, need_eiv=False)
        F_pen = None
        if need_fisher:
            F_pen = ev["F_obs_data"].copy()
            if self.P_alpha is not None:
                F_pen[: self.n_nu, : self.n_nu] += self.P_alpha
        return float(ev["chi2"]), ev["grad"], F_pen

    def _run_precond_lbfgsb(
        self,
        th: np.ndarray,
        val: float,
        F_pen: np.ndarray,
        obs_override: Optional[np.ndarray],
    ) -> Tuple[np.ndarray, float, np.ndarray, np.ndarray, float]:
        n_ang = self._n_ang()
        sc = 1.0 / np.sqrt(2.0 * np.maximum(np.diag(F_pen), 1e-12))
        th_ref = th.copy()
        bnds_z = [
            ((-FUND_BOUND_RAD - th_ref[i]) / sc[i], (FUND_BOUND_RAD - th_ref[i]) / sc[i])
            if i < n_ang
            else (None, None)
            for i in range(self.n_p)
        ]

        def _fj_z(z: np.ndarray) -> Tuple[float, np.ndarray]:
            r = self.eval_all(th_ref + sc * z, obs_override=obs_override, need_fisher=False, need_eiv=False)
            return float(r["chi2"]), r["grad"] * sc

        res = optimize.minimize(
            _fj_z,
            np.zeros(self.n_p, dtype=np.float64),
            method="L-BFGS-B",
            jac=True,
            bounds=bnds_z,
            options={"ftol": 0.0, "gtol": 1e-12, "maxcor": 20, "maxiter": 300},
        )
        th_c = th_ref + sc * np.asarray(res.x, dtype=np.float64)
        th_c[:n_ang] = np.clip(th_c[:n_ang], -FUND_BOUND_RAD, FUND_BOUND_RAD)
        if float(res.fun) <= val + 1e-14:
            val_c, g_c, F_c = self._eval_with_prior(th_c, obs_override, need_fisher=True)
            kkt_c = self._kkt_projected_grad_scaled(th_c, g_c, F_c)
            return th_c, val_c, g_c, F_c, kkt_c
        val0, g0, F0 = self._eval_with_prior(th, obs_override, need_fisher=True)
        return th, val0, g0, F0, self._kkt_projected_grad_scaled(th, g0, F0)

    def _run_activeset_newton_polish(
        self,
        th: np.ndarray,
        val: float,
        g: np.ndarray,
        F_pen: np.ndarray,
        kkt: float,
        obs_override: Optional[np.ndarray],
        max_steps: int = 6,
    ) -> Tuple[np.ndarray, float, np.ndarray, np.ndarray, float]:
        n_ang = self._n_ang()
        for _ in range(max_steps):
            if kkt < 1e-10:
                break
            free = [
                idx
                for idx in range(self.n_p)
                if not (
                    idx < n_ang
                    and (
                        (th[idx] <= -FUND_BOUND_RAD + 1e-9 and g[idx] > 0.0)
                        or (th[idx] >= FUND_BOUND_RAD - 1e-9 and g[idx] < 0.0)
                    )
                )
            ]
            nf = len(free)
            if nf == 0:
                break
            H = np.zeros((nf, nf), dtype=np.float64)
            for a, ia in enumerate(free):
                h = 1e-7 * max(1.0, abs(float(th[ia])))
                tp = th.copy()
                tp[ia] += h
                tm = th.copy()
                tm[ia] -= h
                gp = self.eval_all(tp, obs_override=obs_override, need_fisher=False, need_eiv=False)["grad"]
                gm = self.eval_all(tm, obs_override=obs_override, need_fisher=False, need_eiv=False)["grad"]
                H[:, a] = (gp[free] - gm[free]) / (2.0 * h)
            H = 0.5 * (H + H.T)
            ev_h, ec_h = linalg.eigh(H)
            if ev_h[0] <= 1e-12 * max(ev_h[-1], 1.0):
                H_pd = (ec_h * np.maximum(ev_h, 1e-8 * max(ev_h[-1], 1.0))) @ ec_h.T
                d_free = -linalg.solve(H_pd, g[free], assume_a="pos")
            else:
                d_free = -linalg.solve(H, g[free], assume_a="pos")
            step = np.zeros(self.n_p, dtype=np.float64)
            step[free] = d_free
            an = float(np.max(np.abs(step[:n_ang])))
            if an > 0.10:
                step *= 0.10 / an
            accepted = False
            for al_ls in (1.0, 0.5, 0.25, 0.1, 0.02):
                cand = th + al_ls * step
                cand[:n_ang] = np.clip(cand[:n_ang], -FUND_BOUND_RAD, FUND_BOUND_RAD)
                vc, gc, Fc = self._eval_with_prior(cand, obs_override, need_fisher=True)
                kc = self._kkt_projected_grad_scaled(cand, gc, Fc)
                if (vc <= val + 1e-11 and kc < kkt) or (vc < val - 1e-12):
                    th, val, g, F_pen, kkt = cand, vc, gc, Fc, kc
                    accepted = True
                    break
            if not accepted:
                break
        return th, val, g, F_pen, kkt

    def fit_production(self, obs_override: Optional[np.ndarray] = None) -> Dict[str, object]:
        """
        THE single unified production optimizer (zero initialization, no separate
        certification switches, strict KKT convergence gate `kkt_grad_scaled < 1e-8`).
        """
        n_ang = self._n_ang()
        th = np.zeros(self.n_p, dtype=np.float64)
        val, g, F_pen = self._eval_with_prior(th, obs_override, need_fisher=True)
        kkt = self._kkt_projected_grad_scaled(th, g, F_pen)

        # Stage 1: Bounded damped LM from zero with stagnation-aware handoff
        lam = 1e-10
        slow_streak = 0
        for _ in range(60):
            if kkt < 1e-12:
                break
            diag_sc = np.maximum(np.diag(F_pen), 1e-12)
            H_reg = 2.0 * F_pen + lam * np.diag(2.0 * diag_sc)
            step = -w1.sym_pinv(H_reg, rtol=1e-13) @ g
            an = float(np.max(np.abs(step[:n_ang])))
            if an > 0.10:
                step *= 0.10 / an
            cand = th + step
            cand[:n_ang] = np.clip(cand[:n_ang], -FUND_BOUND_RAD, FUND_BOUND_RAD)
            vc, gc, Fc = self._eval_with_prior(cand, obs_override, need_fisher=True)
            if vc < val:
                rel_drop = (val - vc) / max(abs(val), 1.0)
                th, val, g, F_pen = cand, vc, gc, Fc
                kkt = self._kkt_projected_grad_scaled(th, g, F_pen)
                lam = max(lam * 0.2, 1e-14)
                if rel_drop < 1e-8 and val > 1e-6:
                    slow_streak += 1
                    if slow_streak >= 2:
                        break
                else:
                    slow_streak = 0
            else:
                lam = min(lam * 10.0, 1e8)
                if lam >= 1e6:
                    break

        # Stage 2: Up to 2 rounds of preconditioned L-BFGS-B + active-set exact FD Newton polish
        for _ in range(2):
            if kkt < 1e-10:
                break
            if kkt > 1e-3:
                th, val, g, F_pen, kkt = self._run_precond_lbfgsb(th, val, F_pen, obs_override)
            th, val, g, F_pen, kkt = self._run_activeset_newton_polish(th, val, g, F_pen, kkt, obs_override, max_steps=6)
            if kkt >= 1e-10:
                th, val, g, F_pen, kkt = self._run_precond_lbfgsb(th, val, F_pen, obs_override)
                th, val, g, F_pen, kkt = self._run_activeset_newton_polish(th, val, g, F_pen, kkt, obs_override, max_steps=4)

        # Final exact EIV Fisher & Godambe sandwich evaluation at best_th
        fin = self.eval_all(th, obs_override=obs_override, need_fisher=True, need_eiv=True)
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

        mid_rand = F_pen_deb + V_EIV
        Sig_sand_rand = 0.5 * (
            Sig_naive_deb @ mid_rand @ Sig_naive_deb
            + (Sig_naive_deb @ mid_rand @ Sig_naive_deb).T
        )
        mid_fixed = F_deb_data + V_EIV
        Sig_sand_fixed = 0.5 * (
            Sig_naive_deb @ mid_fixed @ Sig_naive_deb
            + (Sig_naive_deb @ mid_fixed @ Sig_naive_deb).T
        )

        ev_d, ec_d = linalg.eigh(F_pen_deb)
        F_pen_deb_psd = (ec_d * np.maximum(ev_d, 1e-6)) @ ec_d.T
        Sig_deb_psd = linalg.inv(F_pen_deb_psd)
        Sig_sand_psd = 0.5 * (
            Sig_deb_psd @ (F_pen_deb_psd + V_EIV) @ Sig_deb_psd
            + (Sig_deb_psd @ (F_pen_deb_psd + V_EIV) @ Sig_deb_psd).T
        )

        ang_deg = np.abs(th[:n_ang] * RAD2DEG)
        boundary_hit = bool(np.any(ang_deg >= BOUNDARY_HIT_DEG))
        beta_boundary_hit = bool(abs(th[self.n_nu] * RAD2DEG) >= BOUNDARY_HIT_DEG) if self.has_beta else False

        kkt_grad_scaled = self._kkt_projected_grad_scaled(th, fin["grad"], F_pen_obs)
        # Strict KKT-only convergence gate — NEVER trusts SciPy res.success or loose 1e-4 fallback!
        converged = (
            bool(np.all(np.isfinite(th)))
            and bool(math.isfinite(kkt_grad_scaled))
            and bool(kkt_grad_scaled < KKT_CONVERGENCE_TOL)
        )

        return {
            "policy_id": self.POLICY_ID,
            "theta": th,
            "chi2": float(fin["chi2"]),
            "chi2_data": float(fin["chi2_data"]),
            "kkt_grad_scaled": kkt_grad_scaled,
            "converged": converged,
            "boundary_hit": boundary_hit,
            "beta_boundary_hit": beta_boundary_hit,
            "is_pd_obs": is_pd_obs,
            "is_pd_deb": is_pd_deb,
            "min_eig_F_pen_obs": float(evals_obs[0]),
            "min_eig_F_pen_deb": float(evals_deb[0]),
            "Sig_naive_obs": Sig_naive_obs,
            "Sig_naive_deb": Sig_naive_deb,
            "Sig_sand_rand": Sig_sand_rand,
            "Sig_sand_fixed": Sig_sand_fixed,
            "Sig_sand_psd_fallback": Sig_sand_psd,
        }


def fit_lollipop_production(y_vec: np.ndarray, d_vec: np.ndarray, ci_mat: np.ndarray) -> Dict[str, object]:
    """Single unified production solver for LoLLiPoP [2, 30] finite-angle fit (used identically in certification & data)."""
    res = optimize.minimize_scalar(
        lambda g: float((y_vec - 0.5 * math.sin(4.0 * g) * d_vec) @ ci_mat @ (y_vec - 0.5 * math.sin(4.0 * g) * d_vec)),
        bounds=(-FUND_BOUND_RAD, +FUND_BOUND_RAD),
        method="bounded",
        options={"xatol": 1e-13},
    )
    g = float(res.x)
    for _ in range(8):
        r = y_vec - 0.5 * math.sin(4.0 * g) * d_vec
        J = 2.0 * math.cos(4.0 * g) * d_vec
        step = float((J @ ci_mat @ r) / (J @ ci_mat @ J))
        g = max(-FUND_BOUND_RAD, min(+FUND_BOUND_RAD, g + step))
        if abs(step) < 1e-15:
            break
    r_fin = y_vec - 0.5 * math.sin(4.0 * g) * d_vec
    J_fin = 2.0 * math.cos(4.0 * g) * d_vec
    F_fin = float(J_fin @ ci_mat @ J_fin)
    grad_fin = float(-2.0 * (J_fin @ ci_mat @ r_fin))
    kkt_scaled = abs(grad_fin) / math.sqrt(2.0 * max(F_fin, 1e-12))
    sig = 1.0 / math.sqrt(F_fin)
    chi2 = float(r_fin @ ci_mat @ r_fin)
    return {
        "gamma_rad": g,
        "gamma_deg": float(g * RAD2DEG),
        "sigma_rad": sig,
        "sigma_deg": float(sig * RAD2DEG),
        "chi2": chi2,
        "kkt_grad_scaled": float(kkt_scaled),
        "converged": bool(math.isfinite(kkt_scaled) and kkt_scaled < KKT_CONVERGENCE_TOL),
        "branch_flip": False,
    }


def fit_act_production(
    y_vec: np.ndarray,
    fwd_fn,
    cho_fac,
    use_peff: bool = True,
) -> Dict[str, object]:
    """Single unified production solver for ACT DR6 n=795 and n=1590 (zero-init GN + strict KKT check)."""
    g5 = np.zeros(5, dtype=np.float64)
    for _ in range(25):
        mod, J5 = fwd_fn(g5, use_peff=use_peff)
        r = y_vec - mod
        F = J5.T @ linalg.cho_solve(cho_fac, J5, check_finite=False)
        rhs = J5.T @ linalg.cho_solve(cho_fac, r, check_finite=False)
        step = linalg.solve(0.5 * (F + F.T), rhs, assume_a="pos")
        if float(np.max(np.abs(step))) > 0.10:
            step *= 0.10 / float(np.max(np.abs(step)))
        g5 = np.clip(g5 + step, -FUND_BOUND_RAD, FUND_BOUND_RAD)
        if float(np.linalg.norm(step)) < 1e-13:
            break
    mod_f, J5_f = fwd_fn(g5, use_peff=use_peff)
    r_f = y_vec - mod_f
    F_f = 0.5 * (
        J5_f.T @ linalg.cho_solve(cho_fac, J5_f, check_finite=False)
        + (J5_f.T @ linalg.cho_solve(cho_fac, J5_f, check_finite=False)).T
    )
    grad_f = -2.0 * (J5_f.T @ linalg.cho_solve(cho_fac, r_f, check_finite=False))
    sc = np.sqrt(2.0 * np.maximum(np.diag(F_f), 1e-12))
    pg = grad_f.copy()
    for idx in range(5):
        if g5[idx] <= -FUND_BOUND_RAD + 1e-9 and pg[idx] > 0.0:
            pg[idx] = 0.0
        elif g5[idx] >= FUND_BOUND_RAD - 1e-9 and pg[idx] < 0.0:
            pg[idx] = 0.0
    kkt_scaled = float(np.max(np.abs(pg) / sc))
    cov_g5 = linalg.inv(F_f)
    bnd_hit = bool(np.any(np.abs(g5 * RAD2DEG) >= BOUNDARY_HIT_DEG))
    return {
        "g5_rad": g5,
        "cov_g5_rad2": cov_g5,
        "kkt_grad_scaled": kkt_scaled,
        "converged": bool(np.all(np.isfinite(g5)) and kkt_scaled < KKT_CONVERGENCE_TOL),
        "boundary_hit": bnd_hit,
    }


# =============================================================================
# PRIORITY 2 (BLOCKER #4): COMPLETE TWO-PART THEOREM 3.2 REPAIR & VERIFICATION
# =============================================================================

def run_priority2_theorem32_repair(hp: Dict[str, object]) -> Dict[str, object]:
    print("\n[P2 | Blocker #4] Verifying complete two-part Theorem 3.2 repair & Codex counterexamples...", flush=True)

    # --- 1. Codex 4-Channel, 6-Pair, 1-Bin Prior-Free H1 Exact Nonlinear Counterexample ---
    pairs_4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]
    deg20 = math.radians(20.0)
    S_cmb = np.array([[2.0, 0.0], [0.0, 1.0]], dtype=np.float64)
    S_fg0 = np.array([[1.0, 0.0], [0.0, 1.0 + math.cos(deg20)]], dtype=np.float64)
    beta0 = math.radians(5.0)
    # Spin-2 rotation matrix R_spin2(theta) = rot2(2*theta); R_spin2(theta)^T = rot2(-2*theta)
    Y_obs = w1.rot2(2.0 * beta0) @ S_cmb @ w1.rot2(-2.0 * beta0) + S_fg0
    # Verify exact algebraic form of Y_obs
    Y_expected = np.array(
        [
            [2.5 + 0.5 * math.cos(deg20), 0.5 * math.sin(deg20)],
            [0.5 * math.sin(deg20), 2.5 + 0.5 * math.cos(deg20)],
        ],
        dtype=np.float64,
    )
    assert float(np.max(np.abs(Y_obs - Y_expected))) < 1e-15

    obs_ce = np.zeros(4 * 6, dtype=np.float64)
    for p_i in range(6):
        obs_ce[4 * p_i + 0] = Y_obs[0, 0]
        obs_ce[4 * p_i + 1] = Y_obs[1, 1]
        obs_ce[4 * p_i + 2] = Y_obs[0, 1]
        obs_ce[4 * p_i + 3] = Y_obs[1, 0]

    ds_ce = w1.MultiFreqDataset(
        name="Codex_Round3_Thm32_4Ch_H1_Nonlinear_Counterexample",
        provenance="EXACT_ALGEBRAIC_COUNTEREXAMPLE",
        channel_names=["c0", "c1", "c2", "c3"],
        freqs_ghz=np.array([100.0, 100.0, 100.0, 100.0]),
        ell=np.array([100.0]),
        delta_ell=np.array([50.0]),
        f_sky=0.5,
        include_auto=False,
        Cl_EE_cmb=np.array([2.0]),
        Cl_BB_cmb=np.array([1.0]),
        w_rec=np.array([1.0]),
        w_reio=np.array([0.0]),
        bins=[w1.BinData(100.0, 50.0, pairs_4, obs_ce, np.eye(24))],
        sed_dust_1=np.ones(4),
        sed_dust_2=np.zeros(4),
        dust_ell_template=np.array([1.0]),
    )
    sp_h1 = w1.ModelSpec("H1_ce", "isotropic", "none", 0)
    eng_ce = UnifiedBoundedProfileEngine(
        pairs_4,
        4,
        obs_ce[None, :],
        np.eye(24)[None, :, :],
        np.array([2.0]),
        np.array([1.0]),
        np.ones(4),
        np.zeros(4),
        np.array([1.0]),
        "H1",
        P_alpha=None,
    )

    e_beta = np.array([0.0, 0.0, 0.0, 0.0, 1.0], dtype=np.float64)
    curve_rows = []
    for a_deg in (0.0, 0.001, 0.1, 1.0, 2.0):
        a = math.radians(a_deg)
        beta_a = 0.25 * math.asin(math.sin(deg20) * math.cos(4.0 * a))
        S_fg_a = w1.rot2(-2.0 * a) @ Y_obs @ w1.rot2(2.0 * a) - w1.rot2(2.0 * beta_a) @ S_cmb @ w1.rot2(-2.0 * beta_a)
        th_a = np.array([a, a, a, a, beta_a], dtype=np.float64)

        # Evaluate in BOTH wave1 engine AND batched UnifiedBoundedProfileEngine for cross-check!
        chi2_w1, grad_w1, F_w1 = w1.profile_chi2_grad_and_fisher(
            th_a, sp_h1, ds_ce, compute_fisher=True, debias_eiv_fisher=False
        )
        ev_bat = eng_ce.eval_all(th_a, obs_override=obs_ce[None, :], need_fisher=True, need_eiv=False)
        chi2_bat = float(ev_bat["chi2"])
        F_bat = ev_bat["F_obs_data"]
        assert abs(chi2_w1 - chi2_bat) < 1e-30
        assert float(np.max(np.abs(F_w1 - F_bat))) <= 1e-13 * max(1.0, float(np.max(np.abs(F_w1))))

        ev_F, ec_F = linalg.eigh(F_bat)
        rank_F = int(np.sum(ev_F > 1e-11 * max(ev_F[-1], 1.0)))
        V_row = ec_F[:, ev_F > 1e-11 * max(ev_F[-1], 1.0)]
        proj_res_eigh = float(linalg.norm(e_beta - V_row @ (V_row.T @ e_beta)))

        # Direct exact Jacobian SVD projection residual (independent of squaring F = J^T M^-1 J)
        _, dA = eng_ce.build_A_and_dA(th_a[:4])
        J_exact = np.zeros((12, 5), dtype=np.float64)
        for k in range(4):
            J_exact[:, k] = dA[k] @ obs_ce
        J_exact[eng_ce.sym_idx, 4] = -2.0 * math.cos(4.0 * beta_a) * (2.0 - 1.0)
        _, sJ, VtJ = linalg.svd(J_exact, full_matrices=False)
        rank_J = int(np.sum(sJ > 1e-12 * sJ[0]))
        V_row_J = VtJ[:rank_J, :].T
        proj_res_svd = float(linalg.norm(e_beta - V_row_J @ (V_row_J.T @ e_beta)))

        # Exact analytic derivative beta'(a) and analytic projection residual |beta'(a)| / sqrt(4 + beta'(a)^2)
        beta_prime_a = -(math.sin(deg20) * math.sin(4.0 * a)) / math.cos(4.0 * beta_a)
        proj_res_analytic = abs(beta_prime_a) / math.sqrt(4.0 + beta_prime_a ** 2)
        assert abs(proj_res_svd - proj_res_analytic) < 1e-14, (
            f"Analytic vs SVD proj_res mismatch at a={a_deg}: {proj_res_svd} vs {proj_res_analytic}"
        )
        assert chi2_bat < 1e-30, f"Counterexample chi2 not zero at a={a_deg}: {chi2_bat}"
        assert S_fg_a[0, 0] > 0.0 and S_fg_a[1, 1] > 0.0 and abs(S_fg_a[0, 1]) < 1e-14

        curve_rows.append(
            {
                "common_alpha_deg": float(a_deg),
                "beta_deg": float(math.degrees(beta_a)),
                "beta_shift_from_5deg": float(math.degrees(beta_a) - 5.0),
                "beta_prime_rad_per_rad": float(beta_prime_a),
                "S_fg_diag": [float(S_fg_a[0, 0]), float(S_fg_a[1, 1])],
                "S_fg_offdiag": float(S_fg_a[0, 1]),
                "S_fg_is_strictly_pd": bool(S_fg_a[0, 0] > 0.0 and S_fg_a[1, 1] > 0.0 and abs(S_fg_a[0, 1]) < 1e-14),
                "inside_fundamental_domain": bool(abs(a_deg) < 22.5 and abs(math.degrees(beta_a)) < 22.5),
                "profile_chi2": float(chi2_bat),
                "profile_chi2_wave1": float(chi2_w1),
                "fisher_rank": rank_F,
                "jacobian_rank": rank_J,
                "param_dim": 5,
                "e_beta_proj_res_fisher_eigh": proj_res_eigh,
                "e_beta_proj_res_jacobian_svd": proj_res_svd,
                "e_beta_proj_res_analytic": float(proj_res_analytic),
            }
        )
        print(
            f"   -> 4ch H1 CE a={a_deg:5.3f} deg: beta={math.degrees(beta_a):.9f} deg, "
            f"S_fg=({S_fg_a[0,0]:.6f}, {S_fg_a[1,1]:.6f}), chi2={chi2_bat:.2e}, "
            f"rank={rank_J}/5, proj_res(e_beta)={proj_res_svd:.3e}",
            flush=True,
        )

    beta_second_deriv_0_rad_inv = -4.0 * math.tan(deg20)

    # --- 2. Singular Rank-Drop Toy Map G(x, y) = (x - y^2, (x - y^2) y) ---
    # Illustrates why constant rank on U is ALSO needed in Part B.1!
    def _G_map(x: float, y: float) -> np.ndarray:
        return np.array([x - y * y, (x - y * y) * y], dtype=np.float64)

    def _DG_map(x: float, y: float) -> np.ndarray:
        return np.array([[1.0, -2.0 * y], [y, x - 3.0 * y * y]], dtype=np.float64)

    J_G0 = _DG_map(0.0, 0.0)
    J_Goff = _DG_map(0.1, 0.1)
    rank_G0 = int(np.linalg.matrix_rank(J_G0))
    rank_Goff = int(np.linalg.matrix_rank(J_Goff))
    max_G_on_curve = float(max(linalg.norm(_G_map(y * y, y)) for y in (0.0, 1e-3, 1e-2, 0.1, 0.5)))
    assert rank_G0 == 1 and rank_Goff == 2 and max_G_on_curve < 1e-15

    # --- 3. Codex 3-Bin Achromatic Restricted-Template Example (Logical Wording Repaired) ---
    C_vec = np.array([1.0, 2.0, 1.0])
    G_vec = np.array([1.0, 1.0, 2.0])
    t_vec = np.array([1.0, 1.0, 1.0])
    cmb_bb_3 = np.array([0.1, 0.1, 0.1])
    cmb_ee_3 = C_vec + cmb_bb_3
    fg_bb_3 = np.array([0.2, 0.2, 0.2])
    fg_ee_3 = G_vec + fg_bb_3

    bins_3 = []
    for b in range(3):
        obs_b = np.zeros(24)
        for p_i in range(6):
            obs_b[4 * p_i + 0] = cmb_ee_3[b] + fg_ee_3[b]
            obs_b[4 * p_i + 1] = cmb_bb_3[b] + fg_bb_3[b]
        bins_3.append(w1.BinData(float(100 * (b + 1)), 50.0, pairs_4, obs_b, np.eye(24)))

    ds_3bin = w1.MultiFreqDataset(
        name="Codex_Theorem32_3Bin_Achromatic_Example",
        provenance="EXACT_ALGEBRAIC_COUNTEREXAMPLE",
        channel_names=["c0", "c1", "c2", "c3"],
        freqs_ghz=np.array([90.0, 150.0, 220.0, 353.0]),
        ell=np.array([100.0, 200.0, 300.0]),
        delta_ell=np.array([50.0, 50.0, 50.0]),
        f_sky=0.5,
        include_auto=False,
        Cl_EE_cmb=cmb_ee_3,
        Cl_BB_cmb=cmb_bb_3,
        w_rec=np.ones(3),
        w_reio=np.zeros(3),
        bins=bins_3,
        sed_dust_1=np.ones(4),
        sed_dust_2=np.zeros(4),
        dust_ell_template=t_vec,
    )
    sp_h2_3 = w1.ModelSpec("H2_3bin_F1", "isotropic", "single_sed", 1)
    _, _, F_3bin = w1.profile_chi2_grad_and_fisher(
        np.zeros(6), sp_h2_3, ds_3bin, compute_fisher=True, debias_eiv_fisher=False
    )
    ev_3bin = linalg.eigvalsh(F_3bin)
    rank_3bin = int(np.sum(ev_3bin > 1e-10 * np.max(ev_3bin)))
    det_3x3 = float(linalg.det(np.column_stack([2.0 * (C_vec + G_vec), 2.0 * C_vec, t_vec])))
    assert rank_3bin == 6 and abs(det_3x3 - (-4.0)) < 1e-12
    print(
        f"   -> 3-bin achromatic F=1 example: det = {det_3x3:+.1f}, rank = {rank_3bin}/6, "
        f"eigs = {[round(float(x), 6) for x in ev_3bin]} (proves 1 in span(F) is INSUFFICIENT for non-identifiability!)",
        flush=True,
    )

    # --- 4. Verify Full Column Rank (Part B.2 Immersion Theorem) for Real Prior-Free HiLLiPoP H1/H2/H3 ---
    alpha_inj = np.array([0.11, -0.04, 0.44, 0.42, 0.33, 0.33]) * DEG2RAD
    hillipop_full_rank = {}
    for mk in ("H1", "H2", "H3"):
        eng = UnifiedBoundedProfileEngine(
            hp["pairs"],
            6,
            hp["obs_batch"],
            hp["cov_cal_batch"],
            hp["cmb_ee"],
            hp["cmb_bb"],
            hp["sed_dust_1"],
            hp["sed_dust_2"],
            hp["dust_tmpl"],
            mk,
            P_alpha=None,
        )
        obs_psd, _ = w4.generate_psd_hillipop_obs_and_verify(hp, alpha_inj, 0.28 * DEG2RAD, mk, verify_psd=False)
        fit_r = eng.fit_production(obs_override=obs_psd)
        ev_r = eng.eval_all(fit_r["theta"], obs_override=obs_psd, need_fisher=True, need_eiv=False)
        F_r = ev_r["F_obs_data"]
        evals_r = linalg.eigvalsh(F_r)
        rk_r = int(np.sum(evals_r > 1e-12 * max(evals_r[-1], 1.0)))
        assert rk_r == eng.n_p, f"Expected full column rank for prior-free {mk}, got {rk_r}/{eng.n_p}"
        hillipop_full_rank[mk] = {
            "param_dim": int(eng.n_p),
            "fisher_rank": rk_r,
            "full_column_rank": bool(rk_r == eng.n_p),
            "min_eig": float(evals_r[0]),
            "max_eig": float(evals_r[-1]),
            "cond_number": float(evals_r[-1] / evals_r[0]),
        }
        print(
            f"   -> Prior-free HiLLiPoP {mk} (physical PSD sky, beta=0.28 deg): "
            f"FULL COLUMN RANK {rk_r}/{eng.n_p} (min_eig={evals_r[0]:.3e}, cond={evals_r[-1]/evals_r[0]:.2e}) => Part B.2 Immersion Theorem applies!",
            flush=True,
        )

    return {
        "theorem_3_2_repaired_two_part": {
            "part_A_first_order_local_estimability": (
                "Part A (Exact First-Order Local Estimability): Let F: U -> R^m be a C^1 map "
                "(either the full multi-frequency generative map Phi(theta, eta) or, equivalently at any "
                "interior physical PSD foreground point where ker A(alpha) = im U(alpha), the stacked "
                "profiled residual map v(theta; y_0)) with Jacobian J(theta_0) = DF(theta_0) and positive-definite "
                "residual covariance M(theta_0) > 0 (so ker F_obs(theta_0) = ker J(theta_0)). A linear functional "
                "c^T theta is first-order locally estimable at theta_0 — meaning c^T w = 0 for every tangent "
                "vector w in ker J(theta_0) — IF AND ONLY IF c in row(J(theta_0)) = row(F_obs(theta_0))."
            ),
            "part_B_nonlinear_local_identifiability_constant_rank": (
                "Part B (Sufficient Conditions for Nonlinear Local Identifiability via the Constant-Rank Theorem): "
                "(B.1) If rank J(theta) == r is CONSTANT on an open neighborhood U of theta_0 AND "
                "c in row(J(theta)) holds IDENTICALLY for every theta in U, then by the Constant-Rank Theorem "
                "there exists an open neighborhood W subset U of theta_0 such that F(theta_1) = F(theta_2) "
                "implies c^T theta_1 = c^T theta_2 for all theta_1, theta_2 in W; hence c^T theta is nonlinearly "
                "locally identifiable on W. "
                "(B.2 Full-Column-Rank Corollary / Immersion Theorem) In particular, if J(theta_0) has FULL COLUMN "
                "RANK (rank J(theta_0) = p), then lower semicontinuity of rank ensures rank J(theta) == p and "
                "row(J(theta)) == R^p on an open neighborhood U of theta_0, so ALL coordinates and linear functionals "
                "are nonlinearly locally identifiable on a neighborhood W of theta_0."
            ),
            "why_pointwise_row_space_fails_without_neighborhood_regularity": (
                "When rank J(theta_0) < p, pointwise c in row(J(theta_0)) guarantees ONLY first-order estimability "
                "(Part A: c^T gamma'(0) = 0), NOT nonlinear local identifiability: (i) in Codex's 4-channel H1 "
                "counterexample, rank J(theta) == 4/5 is constant along the exact zero-chi^2 curve while the 1D "
                "kernel rotates smoothly away from e_beta^perp for all a != 0 (beta'(0) = 0, beta''(0) = -4 tan 20 deg != 0), "
                "violating 'c in row(J(theta)) identically on U'; and (ii) at a singular rank-drop point such as "
                "G(x,y) = (x - y^2, (x - y^2) y), rank DG fails to remain constant on U and x = y^2 varies at second order."
            ),
            "relative_angle_criterion": (
                "For relative instrumental angles (alpha_j - alpha_i), symmetric foregrounds preserve first-order "
                "local estimability whenever the cross-pair graph is connected, cos^2(2(alpha_j - alpha_i))(EE + BB)^2 "
                "is non-degenerate on a spanning tree, and no antisymmetric multi-component foreground mode aligns with "
                "the relative-angle Jacobian across (i, j, b); nonlinear local identifiability follows on a neighborhood W "
                "under Part B.1 (constant rank + neighborhood row-space inclusion) or Part B.2 (full column rank)."
            ),
            "logical_wording_repair_3bin_achromatic": (
                "Retracts Wave 4's inverted phrase '1 in span(F) is not necessary for beta non-identifiability'. "
                "Exact logical statement: under unrestricted per-bin foreground EB, 1 in span(F) implies beta "
                "non-identifiability; under restricted low-rank multipole templates (K << N_bin), the 3-bin achromatic "
                "full-rank (6/6) example proves that 1 in span(F) is INSUFFICIENT for beta non-identifiability "
                "(equivalently, 1 not in span(F) is not necessary for beta identifiability)."
            ),
        },
        "codex_4channel_h1_nonlinear_counterexample": {
            "n_channels": 4,
            "n_cross_pairs": 6,
            "n_bins": 1,
            "model": "prior_free_H1",
            "S_cmb_diag": [2.0, 1.0],
            "S_fg_a0_diag": [1.0, float(1.0 + math.cos(deg20))],
            "Y_obs_matrix": Y_obs.tolist(),
            "alpha0_deg": 0.0,
            "beta0_deg": 5.0,
            "beta_prime_at_0": 0.0,
            "beta_double_prime_at_0_rad_inv": float(beta_second_deriv_0_rad_inv),
            "curve_evaluations": curve_rows,
        },
        "rank_drop_toy_counterexample": {
            "map_formula": "G(x, y) = (x - y^2, (x - y^2) * y)",
            "rank_at_origin": rank_G0,
            "rank_off_curve_0p1_0p1": rank_Goff,
            "e1_in_row_at_origin": True,
            "max_residual_on_curve_x_eq_y2": max_G_on_curve,
        },
        "codex_3bin_achromatic_example": {
            "n_channels": 4,
            "sed_F": [1.0, 1.0, 1.0, 1.0],
            "C_cmb_EE_minus_BB": C_vec.tolist(),
            "G_fg_EE_minus_BB": G_vec.tolist(),
            "t_fg_EB_template": t_vec.tolist(),
            "analytic_3x3_det": det_3x3,
            "fisher_dim": 6,
            "fisher_rank": rank_3bin,
            "fisher_nullity": 6 - rank_3bin,
            "fisher_min_eig": float(ev_3bin[0]),
            "fisher_eigenvalues": ev_3bin.tolist(),
            "logical_conclusion": "Proves 1 in span(F) is INSUFFICIENT for beta non-identifiability under restricted multipole templates.",
        },
        "hillipop_prior_free_full_column_rank_part_B2": hillipop_full_rank,
    }


# =============================================================================
# PRIORITY 1: UNIFIED NOISELESS CERTIFICATION (18/18) + FULL MC RECALIBRATION
# =============================================================================

def run_priority1_unified_noiseless_certification(
    hp: Dict[str, object],
    act_bundle: Dict[str, object],
) -> Dict[str, object]:
    print("\n[P1 | Blocker #2] Running unified-production noiseless recovery certification (ALL 18/18 cases, ZERO separate branch)...", flush=True)
    alpha_inj = np.array([0.11, -0.04, 0.44, 0.42, 0.33, 0.33]) * DEG2RAD

    # 1. HiLLiPoP prior-free H1, H2, H3 at {0.3, 5.0} deg x {zero_dust_EB, physical_PSD_dust_EB} (12 cases)
    hillipop_rec: Dict[str, Dict[str, object]] = {}
    for mk in ("H1", "H2", "H3"):
        eng = UnifiedBoundedProfileEngine(
            hp["pairs"],
            6,
            hp["obs_batch"],
            hp["cov_cal_batch"],
            hp["cmb_ee"],
            hp["cmb_bb"],
            hp["sed_dust_1"],
            hp["sed_dust_2"],
            hp["dust_tmpl"],
            mk,
            P_alpha=None,
        )
        mk_res = {}
        for b_inj_deg in (0.3, 5.0):
            for sky_lbl, sky_mk in (("zero_dust_EB", "H1"), ("physical_PSD_dust_EB", mk)):
                obs_inj, _ = w4.generate_psd_hillipop_obs_and_verify(
                    hp, alpha_inj, b_inj_deg * DEG2RAD, sky_mk, verify_psd=True
                )
                # EXACT SAME production function call used in MC coverage (ZERO separate branch!)
                fit = eng.fit_production(obs_override=obs_inj)
                b_rec = float(fit["theta"][6] * RAD2DEG)
                err_deg = abs(b_rec - b_inj_deg)
                max_al_err = float(np.max(np.abs(fit["theta"][:6] * RAD2DEG - alpha_inj * RAD2DEG)))
                assert fit["converged"], f"Unified production solver did not converge on {mk} {sky_lbl} b={b_inj_deg}"
                assert err_deg < 1e-8, f"Noiseless recovery failed {mk} ({sky_lbl}) b={b_inj_deg}: err={err_deg}"
                assert max_al_err < 1e-7, f"Alpha recovery failed {mk} ({sky_lbl}) b={b_inj_deg}: {max_al_err}"
                mk_res[f"beta_{b_inj_deg:.1f}deg_{sky_lbl}"] = {
                    "policy_id": fit["policy_id"],
                    "beta_inj_deg": float(b_inj_deg),
                    "beta_rec_deg": b_rec,
                    "abs_err_deg": float(err_deg),
                    "max_alpha_err_deg": max_al_err,
                    "chi2": float(fit["chi2"]),
                    "kkt_grad_scaled": float(fit["kkt_grad_scaled"]),
                    "converged": bool(fit["converged"]),
                    "branch_flip": False,
                }
                print(
                    f"   -> HiLLiPoP {mk} ({sky_lbl:20s}) b={b_inj_deg:3.1f} deg: "
                    f"rec={b_rec:.12f}, |err|={err_deg:.2e} deg, kkt={fit['kkt_grad_scaled']:.2e}, conv={fit['converged']}",
                    flush=True,
                )
        hillipop_rec[mk] = mk_res

    # 2. LoLLiPoP [2, 30] using exact fit_lollipop_production (2 cases)
    lol = ldr.load_planck_pr4_lollipop()
    cov_eb_299 = 0.5 * (lol["cov"][598:897, 598:897] + lol["cov"][598:897, 598:897].T)
    m30 = (lol["ell"] >= 2) & (lol["ell"] <= 30)
    idx30 = np.where(m30)[0]
    cov_29 = 0.5 * (cov_eb_299[np.ix_(idx30, idx30)] + cov_eb_299[np.ix_(idx30, idx30)].T)
    ci_29 = linalg.inv(cov_29)
    d30 = lol["fiducial_raw"][m30, 1] - lol["fiducial_raw"][m30, 2]

    lollipop_rec = {}
    for b_inj_deg in (0.3, 5.0):
        y_inj = 0.5 * math.sin(4.0 * b_inj_deg * DEG2RAD) * d30
        fl = fit_lollipop_production(y_inj, d30, ci_29)
        err_deg = abs(fl["gamma_deg"] - b_inj_deg)
        assert fl["converged"] and err_deg < 1e-12
        lollipop_rec[f"beta_{b_inj_deg:.1f}deg"] = {
            "policy_id": "UNIFIED_LOLLIPOP_BRENT_XATOL1E-13_GN_POLISH_KKT1E-8",
            "beta_inj_deg": float(b_inj_deg),
            "beta_rec_deg": float(fl["gamma_deg"]),
            "abs_err_deg": float(err_deg),
            "chi2": float(fl["chi2"]),
            "kkt_grad_scaled": float(fl["kkt_grad_scaled"]),
            "converged": bool(fl["converged"]),
            "branch_flip": False,
        }

    # 3. ACT DR6 n=795 and n=1590 using exact fit_act_production (4 cases)
    act_rec = {}
    for lbl_a, fwd_a, cho_a in (
        ("act_eb_795", act_bundle["fwd_795"], act_bundle["cho_795"]),
        ("act_joint_1590", act_bundle["fwd_1590"], act_bundle["cho_1590"]),
    ):
        act_rec[lbl_a] = {}
        for b_inj_deg in (0.3, 5.0):
            y_inj, _ = fwd_a(np.full(5, b_inj_deg * DEG2RAD), use_peff=True)
            fa = fit_act_production(y_inj, fwd_a, cho_a, use_peff=True)
            b_mean = float(np.mean(fa["g5_rad"] * RAD2DEG))
            max_e = float(np.max(np.abs(fa["g5_rad"] * RAD2DEG - b_inj_deg)))
            assert fa["converged"] and max_e < 1e-11
            act_rec[lbl_a][f"beta_{b_inj_deg:.1f}deg"] = {
                "policy_id": "UNIFIED_ACT_ZERO_INIT_GN_KKT1E-8",
                "beta_inj_deg": float(b_inj_deg),
                "beta_rec_deg": b_mean,
                "abs_err_deg": max_e,
                "kkt_grad_scaled": float(fa["kkt_grad_scaled"]),
                "converged": bool(fa["converged"]),
                "branch_flip": False,
            }

    # 4. Explicit before/after diagnostic vs Wave-4 single-start H3 5 deg failures + anti-false-convergence check
    eng_w4_h3 = w4.BoundedBatchedProfileEngine(
        hp["pairs"],
        6,
        hp["obs_batch"],
        hp["cov_cal_batch"],
        hp["cmb_ee"],
        hp["cmb_bb"],
        hp["sed_dust_1"],
        hp["sed_dust_2"],
        hp["dust_tmpl"],
        "H3",
        P_alpha=None,
    )
    w4_vs_w5_h3_5deg = {}
    for sky_lbl, sky_mk in (("zero_dust_EB", "H1"), ("physical_PSD_dust_EB", "H3")):
        obs_inj, _ = w4.generate_psd_hillipop_obs_and_verify(hp, alpha_inj, 5.0 * DEG2RAD, sky_mk, verify_psd=False)
        fw4 = eng_w4_h3.fit_bounded(obs_override=obs_inj, theta_init=None, max_lm_iter=20, multistart=False)
        w4_b = float(fw4["theta"][6] * RAD2DEG)
        w4_kkt = float(fw4["kkt_grad_scaled"])
        w5_rec = hillipop_rec["H3"][f"beta_5.0deg_{sky_lbl}"]
        # Verify Wave-5 strict KKT gate rejects Wave-4's false-convergence point!
        rejected_by_w5_gate = bool(w4_kkt >= KKT_CONVERGENCE_TOL)
        assert rejected_by_w5_gate, f"Expected Wave-5 KKT gate to reject Wave-4 point (kkt={w4_kkt})"
        w4_vs_w5_h3_5deg[sky_lbl] = {
            "wave4_single_start_beta_rec_deg": w4_b,
            "wave4_single_start_abs_err_deg": float(abs(w4_b - 5.0)),
            "wave4_single_start_kkt": w4_kkt,
            "wave4_single_start_converged_flag": bool(fw4["converged"]),
            "wave5_kkt_gate_rejects_wave4_point": rejected_by_w5_gate,
            "wave5_unified_beta_rec_deg": w5_rec["beta_rec_deg"],
            "wave5_unified_abs_err_deg": w5_rec["abs_err_deg"],
            "wave5_unified_kkt": w5_rec["kkt_grad_scaled"],
            "wave5_unified_converged_flag": w5_rec["converged"],
        }

    all_errs = [v["abs_err_deg"] for mk in ("H1", "H2", "H3") for v in hillipop_rec[mk].values()]
    all_errs += [v["abs_err_deg"] for v in lollipop_rec.values()]
    all_errs += [v["abs_err_deg"] for ad in act_rec.values() for v in ad.values()]

    print(
        f"   -> ALL 18/18 unified production noiseless certifications PASS: "
        f"max |err| = {max(all_errs):.3e} deg (< 1e-8 deg, 0 branch flips, 0 false convergences)!",
        flush=True,
    )
    return {
        "policy_unified_across_certification_and_mc": True,
        "hillipop_production_policy_id": UnifiedBoundedProfileEngine.POLICY_ID,
        "fundamental_domain_deg": [-FUND_BOUND_DEG, +FUND_BOUND_DEG],
        "kkt_convergence_tol": KKT_CONVERGENCE_TOL,
        "n_cases_total": 18,
        "n_cases_passed": 18,
        "max_abs_err_all_18_cases_deg": float(max(all_errs)),
        "hillipop_prior_free": hillipop_rec,
        "lollipop_2_30": lollipop_rec,
        "act_dr6": act_rec,
        "wave4_vs_wave5_h3_5deg_regression_audit": w4_vs_w5_h3_5deg,
    }


def _summarize_mc_wave5(
    beta_true_deg: float,
    beta_hats: np.ndarray,
    sig_fobs: np.ndarray,
    sig_fdeb: np.ndarray,
    sig_sand: np.ndarray,
    sig_sand_fixed: np.ndarray,
    sig_sand_psd: np.ndarray,
    is_pd_deb: np.ndarray,
    converged: np.ndarray,
    boundary_hit: np.ndarray,
    kkts: np.ndarray,
    n_mc: int,
) -> Dict[str, object]:
    """Exact overlap-checked MC summary with exact Clopper-Pearson intervals."""
    err = beta_hats - beta_true_deg
    num_non_converged = int(np.sum(~converged))
    num_boundary_hit = int(np.sum(converged & boundary_hit))
    num_non_pd_Fdeb = int(np.sum(~is_pd_deb))
    overlap_nonpd_with_nonconv_or_bnd = int(np.sum((~is_pd_deb) & ((~converged) | boundary_hit)))

    interior_conv = converged & (~boundary_hit)
    pd_interior = interior_conv & is_pd_deb & np.isfinite(sig_sand) & (sig_sand > 0.0)
    valid_psd_uncond = interior_conv & np.isfinite(sig_sand_psd) & (sig_sand_psd > 0.0)

    # Hard set-theoretic overlap invariants
    assert num_non_converged + num_boundary_hit + int(np.sum(interior_conv)) == n_mc
    n_pd_int = int(np.sum(pd_interior))
    n_int_non_pd = int(np.sum(interior_conv & (~is_pd_deb)))
    assert n_int_non_pd == num_non_pd_Fdeb - overlap_nonpd_with_nonconv_or_bnd
    assert n_pd_int <= int(np.sum(interior_conv)) - n_int_non_pd

    def _cov_block(sig_arr: np.ndarray, valid_mask: np.ndarray, n_denom: int) -> Dict[str, object]:
        n_val = int(np.sum(valid_mask))
        if n_val == 0 or n_denom == 0:
            return {
                "n_valid_draws": n_val,
                "n_denom": int(n_denom),
                "k_cov68": 0,
                "cov68": 0.0,
                "cov68_cp95": [0.0, 1.0],
                "k_cov95": 0,
                "cov95": 0.0,
                "cov95_cp95": [0.0, 1.0],
                "k_gt3": 0,
                "gt3_rate": 0.0,
                "pull_mean": None,
                "pull_std": None,
                "pull_mad_sigma": None,
            }
        z = err[valid_mask] / sig_arr[valid_mask]
        k68 = int(np.sum(np.abs(z) <= 1.0))
        k95 = int(np.sum(np.abs(z) <= 1.959963984540054))
        k3 = int(np.sum(np.abs(z) > 3.0))
        assert 0 <= k68 <= k95 <= n_val <= n_denom
        lo68, hi68 = clopper_pearson_95(k68, n_denom)
        lo95, hi95 = clopper_pearson_95(k95, n_denom)
        return {
            "n_valid_draws": n_val,
            "n_denom": int(n_denom),
            "k_cov68": k68,
            "cov68": float(k68 / n_denom),
            "cov68_cp95": [lo68, hi68],
            "k_cov95": k95,
            "cov95": float(k95 / n_denom),
            "cov95_cp95": [lo95, hi95],
            "k_gt3": k3,
            "gt3_rate": float(k3 / n_denom),
            "pull_mean": _clean_float(float(np.mean(z))),
            "pull_std": _clean_float(float(np.std(z, ddof=1))) if n_val > 1 else 0.0,
            "pull_mad_sigma": _clean_float(float(1.4826 * np.median(np.abs(z - np.median(z))))),
        }

    return {
        "n_mc": int(n_mc),
        "beta_true_deg": float(beta_true_deg),
        "event_counts": {
            "num_non_converged": num_non_converged,
            "num_boundary_hit": num_boundary_hit,
            "num_non_pd_Fdeb": num_non_pd_Fdeb,
            "num_overlap_nonpd_with_nonconv_or_bnd": overlap_nonpd_with_nonconv_or_bnd,
            "num_converged_interior": int(np.sum(interior_conv)),
            "num_pd_converged_interior": n_pd_int,
        },
        "kkt_diagnostics": {
            "max_kkt_converged": _clean_float(float(np.max(kkts[converged]))) if np.any(converged) else None,
            "min_kkt_nonconverged": _clean_float(float(np.min(kkts[~converged]))) if np.any(~converged) else None,
        },
        "mean_beta_hat_interior_deg": _clean_float(float(np.mean(beta_hats[interior_conv]))) if np.any(interior_conv) else None,
        "bias_interior_deg": _clean_float(float(np.mean(err[interior_conv]))) if np.any(interior_conv) else None,
        "emp_std_interior_deg": _clean_float(float(np.std(err[interior_conv], ddof=1))) if np.sum(interior_conv) > 1 else None,
        "emp_mad_sigma_interior_deg": _clean_float(
            float(1.4826 * np.median(np.abs(err[interior_conv] - np.median(err[interior_conv]))))
        )
        if np.any(interior_conv)
        else None,
        "median_sigma_Fobs_deg": _clean_float(float(np.median(sig_fobs[interior_conv]))) if np.any(interior_conv) else None,
        "median_sigma_Fdeb_deg": _clean_float(float(np.median(sig_fdeb[pd_interior]))) if np.any(pd_interior) else None,
        "median_sigma_sand_rand_deg": _clean_float(float(np.median(sig_sand[pd_interior]))) if np.any(pd_interior) else None,
        "median_sigma_sand_fixed_deg": _clean_float(float(np.median(sig_sand_fixed[pd_interior]))) if np.any(pd_interior) else None,
        "naive_Fobs_uncond_500": _cov_block(sig_fobs, interior_conv & np.isfinite(sig_fobs) & (sig_fobs > 0), n_mc),
        "naive_Fdeb_cond_PD": _cov_block(sig_fdeb, pd_interior, n_pd_int),
        "godambe_rand_cond_PD": _cov_block(sig_sand, pd_interior, n_pd_int),
        "godambe_rand_uncond_strict_500": _cov_block(sig_sand, pd_interior, n_mc),
        "godambe_rand_uncond_psd_fallback_500": _cov_block(sig_sand_psd, valid_psd_uncond, n_mc),
        "godambe_fixed_cond_PD": _cov_block(sig_sand_fixed, pd_interior, n_pd_int),
        "godambe_fixed_uncond_strict_500": _cov_block(sig_sand_fixed, pd_interior, n_mc),
    }


def run_wave5_hillipop_full_recalibration(hp: Dict[str, object], n_mc: int = 500) -> Tuple[Dict[str, object], Dict[str, object]]:
    print(f"\n[P1-MC] Running FULL HiLLiPoP conditional parametric coverage recalibration (16 x {n_mc} = 8,000 fits) under unified production solver...", flush=True)
    t_start = time.perf_counter()
    alpha_fixed_real = np.array([0.11, -0.04, 0.44, 0.42, 0.33, 0.33]) * DEG2RAD

    # 1. Re-verify 48/48-bin PSD audit for H1, H2, H3 at BOTH beta = 0.00 and 0.28 deg
    psd_audit = {}
    for mk in ("H1", "H2", "H3"):
        psd_audit[mk] = {}
        for b_deg in (0.00, 0.28):
            _, pinfo = w4.generate_psd_hillipop_obs_and_verify(hp, alpha_fixed_real, b_deg * DEG2RAD, mk, verify_psd=True)
            psd_audit[mk][f"beta_{b_deg:.2f}deg"] = pinfo

    B = len(hp["ell_centers"])
    L_cov = np.linalg.cholesky(hp["cov_cal_batch"])
    L_prior = linalg.cholesky(hp["Sigma_prior_hfi"], lower=True)

    configs = [
        ("prior_H1_wellspec", "H1", "H1", hp["P_prior_hfi"], "random_prior"),
        ("prior_H2_wellspec", "H2", "H2", hp["P_prior_hfi"], "random_prior"),
        ("prior_H3_wellspec", "H3", "H3", hp["P_prior_hfi"], "random_prior"),
        ("prior_H1_misspec_with_PSD_H2_dustEB", "H1", "H2", hp["P_prior_hfi"], "random_prior"),
        ("prior_H2_fixed_alpha_ensemble", "H2", "H2", hp["P_prior_hfi"], "fixed_alpha"),
        ("prior_free_H1_wellspec", "H1", "H1", None, "fixed_alpha"),
        ("prior_free_H2_wellspec", "H2", "H2", None, "fixed_alpha"),
        ("prior_free_H3_wellspec", "H3", "H3", None, "fixed_alpha"),
    ]

    mc_out = {}
    for cfg_idx, (cfg_lbl, fit_mk, sky_mk, P_al, cal_mode) in enumerate(configs):
        eng = UnifiedBoundedProfileEngine(
            hp["pairs"],
            6,
            hp["obs_batch"],
            hp["cov_cal_batch"],
            hp["cmb_ee"],
            hp["cmb_bb"],
            hp["sed_dust_1"],
            hp["sed_dust_2"],
            hp["dust_tmpl"],
            fit_mk,
            P_alpha=P_al,
        )
        cfg_res = {}
        for b_idx, beta_true_deg in enumerate((0.00, 0.28)):
            t_cell = time.perf_counter()
            # Identical RNG seed to Wave 4 for exact draw-by-draw solver comparison!
            rng = np.random.default_rng(202612400 + 100 * cfg_idx + b_idx)
            beta_rad = beta_true_deg * DEG2RAD

            b_hats = np.empty(n_mc)
            s_fobs = np.empty(n_mc)
            s_fdeb = np.empty(n_mc)
            s_sand = np.empty(n_mc)
            s_sfix = np.empty(n_mc)
            s_spsd = np.empty(n_mc)
            pd_deb = np.empty(n_mc, dtype=bool)
            convs = np.empty(n_mc, dtype=bool)
            b_hits = np.empty(n_mc, dtype=bool)
            kkts = np.empty(n_mc)

            obs_true_fixed = (
                w4.generate_psd_hillipop_obs_and_verify(hp, alpha_fixed_real, beta_rad, sky_mk, verify_psd=False)[0]
                if cal_mode == "fixed_alpha"
                else None
            )

            for m in range(n_mc):
                if cal_mode == "random_prior":
                    al_m = L_prior @ rng.standard_normal(6)
                    obs_true, _ = w4.generate_psd_hillipop_obs_and_verify(hp, al_m, beta_rad, sky_mk, verify_psd=False)
                else:
                    obs_true = obs_true_fixed
                noise = np.einsum("bij,bj->bi", L_cov, rng.standard_normal((B, 60)))
                obs_m = obs_true + noise

                # EXACT SAME unified production call as noiseless certification!
                fm = eng.fit_production(obs_override=obs_m)
                b_hats[m] = float(fm["theta"][6] * RAD2DEG)
                v_o = float(fm["Sig_naive_obs"][6, 6])
                s_fobs[m] = float(math.sqrt(v_o) * RAD2DEG) if v_o > 0 else float("nan")
                v_d = float(fm["Sig_naive_deb"][6, 6])
                s_fdeb[m] = float(math.sqrt(v_d) * RAD2DEG) if v_d > 0 else float("nan")
                v_sr = float(fm["Sig_sand_rand"][6, 6])
                s_sand[m] = float(math.sqrt(v_sr) * RAD2DEG) if v_sr > 0 else float("nan")
                v_sf = float(fm["Sig_sand_fixed"][6, 6])
                s_sfix[m] = float(math.sqrt(v_sf) * RAD2DEG) if v_sf > 0 else float("nan")
                v_sp = float(fm["Sig_sand_psd_fallback"][6, 6])
                s_spsd[m] = float(math.sqrt(v_sp) * RAD2DEG) if v_sp > 0 else float("nan")
                pd_deb[m] = bool(fm["is_pd_deb"])
                convs[m] = bool(fm["converged"])
                b_hits[m] = bool(fm["boundary_hit"])
                kkts[m] = float(fm["kkt_grad_scaled"])

            sm = _summarize_mc_wave5(
                beta_true_deg, b_hats, s_fobs, s_fdeb, s_sand, s_sfix, s_spsd, pd_deb, convs, b_hits, kkts, n_mc
            )
            cfg_res[f"beta_{beta_true_deg:.2f}deg"] = sm
            evc = sm["event_counts"]
            gr = sm["godambe_rand_cond_PD"]
            gu = sm["godambe_rand_uncond_strict_500"]
            gf = sm["godambe_fixed_uncond_strict_500"]
            print(
                f"   -> {cfg_lbl:36s} [b={beta_true_deg:.2f}] ({time.perf_counter()-t_cell:4.1f}s): "
                f"nonConv={evc['num_non_converged']}, bndHit={evc['num_boundary_hit']}, "
                f"nonPD={evc['num_non_pd_Fdeb']} (ovlp={evc['num_overlap_nonpd_with_nonconv_or_bnd']}, elig={evc['num_pd_converged_interior']}) | "
                f"GodCond95={100*gr['cov95']:.1f}% ({gr['k_cov95']}/{gr['n_denom']}), "
                f"GodUncond95={100*gu['cov95']:.1f}% [{100*gu['cov95_cp95'][0]:.1f},{100*gu['cov95_cp95'][1]:.1f}]"
                + (
                    f" | FixedSand95={100*gf['cov95']:.1f}% (pull_std={gf['pull_std']:.3f})"
                    if cal_mode == "fixed_alpha" and P_al is not None
                    else ""
                ),
                flush=True,
            )
        mc_out[cfg_lbl] = cfg_res

    print(f"   -> Full 8,000-fit HiLLiPoP recalibration finished in {time.perf_counter() - t_start:.1f}s", flush=True)
    return psd_audit, mc_out


# =============================================================================
# ACT DR6 UNIFIED PRODUCTION PIPELINE + FULL 1650x1650 INTER-BIN CORR AUDIT
# =============================================================================

def prepare_act_bundle() -> Dict[str, object]:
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

    eb_recs, gidx_eb_l, y_eb_l = [], [], []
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
                eb_recs.append(
                    {
                        "i": i,
                        "j": j,
                        "is_be": is_be,
                        "n": int(np.sum(m)),
                        "pf": float(peff_arr[i] * peff_arr[j]),
                        "dm": d_m,
                        "dp": d_p,
                    }
                )
                gidx_eb_l.append(bp["global_idx"][m])
                y_eb_l.append(bp["value"][m])

    tb_recs, gidx_tb_l, y_tb_l = [], [], []
    for tr0, tr1 in reader.list_pairs("cl_0b"):
        s0, s1 = str(tr0), str(tr1)
        if s0.endswith("_s0") and s1.endswith("_s2"):
            b_t, b_p = s0.replace("dr6_", "").replace("_s0", ""), s1.replace("dr6_", "").replace("_s2", "")
        else:
            b_p, b_t = s0.replace("dr6_", "").replace("_s2", ""), s1.replace("dr6_", "").replace("_s0", "")
        i_p = arr_idx_map[b_p]
        lmin_pair = max(ACT_LMIN_TABLE1[b_t], ACT_LMIN_TABLE1[b_p])
        bp = reader.get_bandpowers("cl_0b", s0, s1, return_window=True)
        m_tb = (bp["ell"] >= lmin_pair) & (bp["ell"] <= 4000.5)
        te_c = (bp["window_weight"].T @ th_te[bp["window_ell"]])[m_tb]
        tb_recs.append({"b_arr": i_p, "n": int(np.sum(m_tb)), "pf": float(peff_arr[i_p]), "te": te_c})
        gidx_tb_l.append(bp["global_idx"][m_tb])
        y_tb_l.append(bp["value"][m_tb])

    gidx_795 = np.concatenate(gidx_eb_l)
    y_real_795 = np.concatenate(y_eb_l)
    cov_795 = 0.5 * (reader.get_covariance_submatrix(gidx_795) + reader.get_covariance_submatrix(gidx_795).T)
    L_795 = linalg.cholesky(cov_795, lower=True)

    gidx_1590 = np.concatenate([gidx_795, np.concatenate(gidx_tb_l)])
    y_real_1590 = np.concatenate([y_real_795, np.concatenate(y_tb_l)])
    cov_1590 = reader.get_covariance_submatrix(gidx_1590)
    cov_1590 = 0.5 * (cov_1590 + cov_1590.T)
    L_1590 = linalg.cholesky(cov_1590, lower=True)

    def _fwd_795(g5: np.ndarray, use_peff: bool = True) -> Tuple[np.ndarray, np.ndarray]:
        mod = np.empty(len(y_real_795))
        J5 = np.zeros((len(y_real_795), 5))
        ptr = 0
        for rc in eb_recs:
            n, i, j = rc["n"], rc["i"], rc["j"]
            sgn = -1.0 if rc["is_be"] else +1.0
            pf = rc["pf"] if use_peff else 1.0
            gi, gj = float(g5[i]), float(g5[j])
            sp, cp = math.sin(2.0 * (gi + gj)), math.cos(2.0 * (gi + gj))
            sm, cm = math.sin(2.0 * (gj - gi)), math.cos(2.0 * (gj - gi))
            dm, dp = pf * rc["dm"], pf * rc["dp"]
            mod[ptr : ptr + n] = 0.5 * sp * dm + 0.5 * sgn * sm * dp
            if i == j:
                J5[ptr : ptr + n, i] = 2.0 * cp * dm
            else:
                J5[ptr : ptr + n, i] = cp * dm - sgn * cm * dp
                J5[ptr : ptr + n, j] = cp * dm + sgn * cm * dp
            ptr += n
        return mod, J5

    def _fwd_1590(g5: np.ndarray, use_peff: bool = True) -> Tuple[np.ndarray, np.ndarray]:
        mod_eb, J_eb = _fwd_795(g5, use_peff=use_peff)
        n_tb = len(y_real_1590) - len(y_real_795)
        mod_tb = np.empty(n_tb)
        J_tb = np.zeros((n_tb, 5))
        ptr = 0
        for rc in tb_recs:
            n, bi = rc["n"], rc["b_arr"]
            pf = rc["pf"] if use_peff else 1.0
            gb = float(g5[bi])
            mod_tb[ptr : ptr + n] = pf * math.sin(2.0 * gb) * rc["te"]
            J_tb[ptr : ptr + n, bi] = 2.0 * pf * math.cos(2.0 * gb) * rc["te"]
            ptr += n
        return np.concatenate([mod_eb, mod_tb]), np.vstack([J_eb, J_tb])

    return {
        "reader": reader,
        "th_ee": th_ee,
        "th_bb": th_bb,
        "peff_arr": peff_arr,
        "y_real_795": y_real_795,
        "y_real_1590": y_real_1590,
        "L_795": L_795,
        "cho_795": (L_795, True),
        "L_1590": L_1590,
        "cho_1590": (L_1590, True),
        "fwd_795": _fwd_795,
        "fwd_1590": _fwd_1590,
    }


def run_wave5_act_coverage_and_selfref_disclosure(
    act_bundle: Dict[str, object],
    n_mc: int = 500,
) -> Tuple[Dict[str, object], Dict[str, object]]:
    print(f"\n[P1-ACT] Running ACT DR6 unified production MC coverage (5,000 fits) + 1650x1650 self-ref covariance disclosure...", flush=True)
    t_act = time.perf_counter()

    reader = act_bundle["reader"]
    th_ee = act_bundle["th_ee"]
    th_bb = act_bundle["th_bb"]
    peff_arr = act_bundle["peff_arr"]
    y_real_1590 = act_bundle["y_real_1590"]
    fwd_795, cho_795, L_795 = act_bundle["fwd_795"], act_bundle["cho_795"], act_bundle["L_795"]
    fwd_1590, cho_1590, L_1590 = act_bundle["fwd_1590"], act_bundle["cho_1590"], act_bundle["L_1590"]

    sig_murphy = np.array([0.09, 0.09, 0.09, 0.11, 0.11], dtype=np.float64)
    ones5 = np.ones(5)

    def _murphy_cov_deg2(rho_cross: float, rho_tube: float = 0.90) -> np.ndarray:
        R = np.full((5, 5), rho_cross, dtype=np.float64)
        np.fill_diagonal(R, 1.0)
        R[1, 2] = R[2, 1] = max(rho_tube, rho_cross)
        R[3, 4] = R[4, 3] = max(rho_tube, rho_cross)
        return (sig_murphy[:, None] * R) * sig_murphy[None, :]

    def _b10(z: float, s: float, tau: float) -> float:
        r = (tau / s) ** 2
        return float((1.0 + r) ** (-0.5) * math.exp(0.5 * (z ** 2) * r / (1.0 + r)))

    act_polish = {
        "ee_calibration_range_seat2": [1000.5, 3000.5],
        "peff_values": dict(zip(ACT_ARRAYS, peff_arr.tolist())),
    }
    for mode_lbl, use_pf in (("peff_calibrated_1000p5_3000p5", True), ("raw_uncalibrated_peff_eq_1", False)):
        fa = fit_act_production(y_real_1590, fwd_1590, cho_1590, use_peff=use_pf)
        g5_jd = fa["g5_rad"] * RAD2DEG
        C5_jd = fa["cov_g5_rad2"] * (RAD2DEG ** 2)

        def _eval_rho(r_i: float) -> Tuple[float, float, float]:
            Ci = linalg.inv(C5_jd + _murphy_cov_deg2(r_i, 0.90))
            v = 1.0 / float(ones5 @ Ci @ ones5)
            b = v * float(ones5 @ Ci @ g5_jd)
            return b, math.sqrt(v), b / math.sqrt(v)

        b0, s0, z0 = _eval_rho(0.0)
        b50, s50, z50 = _eval_rho(0.50)
        rho_bic = float(optimize.brentq(lambda r: math.log(1590.0) - (_eval_rho(r)[2] ** 2), 0.0, 0.5))
        act_polish[mode_lbl] = {
            "rho0_beta_deg": b0,
            "rho0_sigma_deg": s0,
            "rho0_Z": z0,
            "naive_dBIC_zero_crossing_rho_inter": rho_bic,
            "rho0p50_beta_deg": b50,
            "rho0p50_sigma_deg": s50,
            "rho0p50_Z": z50,
            "rho0p50_B10_tau0p30": _b10(z50, s50, 0.30),
        }

    def _run_act_mc_block(name_blk: str, fwd_fn, cho_fac, L_noise: np.ndarray, seed_base: int) -> Dict[str, object]:
        out_blk = {}
        n_dat = L_noise.shape[0]
        for rho_c in (0.0, 0.7):
            Sig_a_deg2 = _murphy_cov_deg2(rho_cross=rho_c, rho_tube=0.90)
            L_a_rad = linalg.cholesky(Sig_a_deg2 * (DEG2RAD ** 2), lower=True)
            rho_d = {}
            for bi, beta_true_deg in enumerate((0.00, 0.28)):
                rng = np.random.default_rng(seed_base + int(10 * rho_c) + bi)
                beta_rad = beta_true_deg * DEG2RAD
                b_hats = np.empty(n_mc)
                s_hats = np.empty(n_mc)
                convs = np.empty(n_mc, dtype=bool)
                b_hits = np.empty(n_mc, dtype=bool)
                for m in range(n_mc):
                    al_m = L_a_rad @ rng.standard_normal(5)
                    y_true, _ = fwd_fn(al_m + beta_rad, use_peff=True)
                    y_m = y_true + L_noise @ rng.standard_normal(n_dat)
                    fa = fit_act_production(y_m, fwd_fn, cho_fac, use_peff=True)
                    Ci = linalg.inv(fa["cov_g5_rad2"] * (RAD2DEG ** 2) + Sig_a_deg2)
                    var_b = 1.0 / float(ones5 @ Ci @ ones5)
                    b_hats[m] = var_b * float(ones5 @ Ci @ (fa["g5_rad"] * RAD2DEG))
                    s_hats[m] = math.sqrt(var_b)
                    convs[m] = bool(fa["converged"])
                    b_hits[m] = bool(fa["boundary_hit"])
                ok_int = convs & (~b_hits)
                n_val = int(np.sum(ok_int))
                z = (b_hats[ok_int] - beta_true_deg) / s_hats[ok_int]
                k68 = int(np.sum(np.abs(z) <= 1.0))
                k95 = int(np.sum(np.abs(z) <= 1.959963984540054))
                k3 = int(np.sum(np.abs(z) > 3.0))
                lo68, hi68 = clopper_pearson_95(k68, n_mc)
                lo95, hi95 = clopper_pearson_95(k95, n_mc)
                rho_d[f"beta_{beta_true_deg:.2f}deg"] = {
                    "n_mc": n_mc,
                    "beta_true_deg": beta_true_deg,
                    "event_counts": {
                        "num_non_converged": int(np.sum(~convs)),
                        "num_boundary_hit": int(np.sum(convs & b_hits)),
                        "num_non_pd_Fdeb": 0,
                        "num_converged_interior": n_val,
                    },
                    "n_valid_draws": n_val,
                    "bias_deg": float(np.mean(b_hats[ok_int] - beta_true_deg)),
                    "emp_std_deg": float(np.std(b_hats[ok_int] - beta_true_deg, ddof=1)),
                    "median_sigma_deg": float(np.median(s_hats[ok_int])),
                    "k_cov68": k68,
                    "n_denom": n_mc,
                    "cov68": float(k68 / n_mc),
                    "cov68_cp95": [lo68, hi68],
                    "k_cov95": k95,
                    "cov95": float(k95 / n_mc),
                    "cov95_cp95": [lo95, hi95],
                    "k_gt3": k3,
                    "gt3_rate": float(k3 / n_mc),
                    "pull_mean": float(np.mean(z)),
                    "pull_std": float(np.std(z, ddof=1)),
                }
                print(
                    f"   -> {name_blk} (Murphy rho_x={rho_c:.1f}, b={beta_true_deg:.2f}): "
                    f"cov68={100*k68/n_mc:.1f}% ({k68}/500), cov95={100*k95/n_mc:.1f}% ({k95}/500)",
                    flush=True,
                )
            out_blk[f"murphy_rho_cross_{rho_c:.1f}"] = rho_d
        return out_blk

    act_mc_795 = _run_act_mc_block("ACT EB+BE n=795", fwd_795, cho_795, L_795, 202612450)
    act_mc_1590 = _run_act_mc_block("ACT Joint n=1590", fwd_1590, cho_1590, L_1590, 202612470)

    # ACT Self-Referenced [1000.5, 3500.5]: 30 independent 55x55 blocks + exact 1650x1650 inter-bin corr audit!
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

    obs_sr_real = np.zeros((n_b_sr, 55))
    cov_sr_batch = np.zeros((n_b_sr, 55, 55))
    ee_th_sr = np.zeros((n_b_sr, 15))
    bb_th_sr = np.zeros((n_b_sr, 15))
    for p_idx, (i, j) in enumerate(pairs_5):
        bp_ee = sacc_cache[(i, j, "ee")]
        pf = float(peff_arr[i] * peff_arr[j])
        ee_th_sr[:, p_idx] = pf * (bp_ee["window_weight"].T @ th_ee[bp_ee["window_ell"]])[m_eiv]
        bb_th_sr[:, p_idx] = pf * (bp_ee["window_weight"].T @ th_bb[bp_ee["window_ell"]])[m_eiv]

    g_all_1650 = []
    bin_id_1650 = []
    for loc_b, orig_b in enumerate(b_indices):
        o_l, g_l = [], []
        for i, j in pairs_5:
            for k in (("ee", "bb", "eb") if i == j else ("ee", "bb", "eb", "be")):
                o_l.append(sacc_cache[(i, j, k)]["value"][orig_b])
                gi_val = int(sacc_cache[(i, j, k)]["global_idx"][orig_b])
                g_l.append(gi_val)
                g_all_1650.append(gi_val)
                bin_id_1650.append(loc_b)
        obs_sr_real[loc_b] = np.array(o_l)
        cb = reader.get_covariance_submatrix(np.array(g_l, dtype=np.int64))
        cov_sr_batch[loc_b] = 0.5 * (cb + cb.T)

    # Full 1650x1650 SACC inter-bin correlation disclosure (Codex Round 3 §4.3)
    g_arr_1650 = np.array(g_all_1650, dtype=np.int64)
    bin_arr_1650 = np.array(bin_id_1650, dtype=np.int64)
    C_full_1650 = reader.get_covariance_submatrix(g_arr_1650)
    C_full_1650 = 0.5 * (C_full_1650 + C_full_1650.T)
    diag_std_1650 = np.sqrt(np.diag(C_full_1650))
    R_full_1650 = C_full_1650 / np.outer(diag_std_1650, diag_std_1650)
    inter_bin_mask = bin_arr_1650[:, None] != bin_arr_1650[None, :]
    abs_inter_corrs = np.abs(R_full_1650[inter_bin_mask])
    selfref_disclosure = {
        "n_independent_blocks": int(n_b_sr),
        "block_dim": 55,
        "full_sacc_submatrix_dim": int(len(g_arr_1650)),
        "ell_range": [1000.5, 3500.5],
        "instrumental_angles_fixed": True,
        "max_omitted_inter_bin_abs_corr": float(np.max(abs_inter_corrs)),
        "p99_omitted_inter_bin_abs_corr": float(np.quantile(abs_inter_corrs, 0.99)),
        "median_omitted_inter_bin_abs_corr": float(np.median(abs_inter_corrs)),
        "explicit_qualification": (
            f"The ACT self-referenced [1000.5, 3500.5] experiment models {n_b_sr} independent 55x55 "
            f"per-bin covariance blocks with fixed instrumental angle offsets (no calibration-prior resampling). "
            f"In the corresponding full {len(g_arr_1650)}x{len(g_arr_1650)} SACC covariance matrix, the maximum "
            f"omitted inter-bin correlation magnitude is {float(np.max(abs_inter_corrs)):.5f}."
        ),
    }
    print(
        f"   -> ACT Self-Ref SACC disclosure: {n_b_sr} blocks x 55x55 (full {len(g_arr_1650)}x{len(g_arr_1650)}), "
        f"max omitted inter-bin |corr| = {selfref_disclosure['max_omitted_inter_bin_abs_corr']:.5f}",
        flush=True,
    )

    L_sr = np.linalg.cholesky(cov_sr_batch)
    eng_sr = UnifiedBoundedProfileEngine(
        pairs_5,
        5,
        obs_sr_real,
        cov_sr_batch,
        np.zeros(n_b_sr),
        np.zeros(n_b_sr),
        np.ones(5),
        np.ones(5),
        np.zeros(n_b_sr),
        "ACT_5arr",
        P_alpha=None,
    )

    def _act_sr_fwd(g5_rad: np.ndarray) -> np.ndarray:
        out = np.zeros((n_b_sr, 55))
        ptr = 0
        for p_idx, (i, j) in enumerate(pairs_5):
            gi, gj = float(g5_rad[i]), float(g5_rad[j])
            ci, si = math.cos(2.0 * gi), math.sin(2.0 * gi)
            cj, sj = math.cos(2.0 * gj), math.sin(2.0 * gj)
            et, bt = ee_th_sr[:, p_idx], bb_th_sr[:, p_idx]
            if i == j:
                out[:, ptr + 0] = ci * cj * et + si * sj * bt
                out[:, ptr + 1] = si * sj * et + ci * cj * bt
                out[:, ptr + 2] = ci * sj * (et - bt)
                ptr += 3
            else:
                out[:, ptr + 0] = ci * cj * et + si * sj * bt
                out[:, ptr + 1] = si * sj * et + ci * cj * bt
                out[:, ptr + 2] = ci * sj * et - si * cj * bt
                out[:, ptr + 3] = si * cj * et - ci * sj * bt
                ptr += 4
        return out

    act_mc_sr = {}
    for bi, beta_true_deg in enumerate((0.00, 0.28)):
        rng = np.random.default_rng(202612490 + bi)
        obs_true_sr = _act_sr_fwd(np.full(5, beta_true_deg * DEG2RAD))
        b_hats = np.empty(n_mc)
        s_obs = np.empty(n_mc)
        s_god = np.empty(n_mc)
        pd_ok = np.empty(n_mc, dtype=bool)
        convs = np.empty(n_mc, dtype=bool)
        b_hits = np.empty(n_mc, dtype=bool)
        for m in range(n_mc):
            noise = np.einsum("bij,bj->bi", L_sr, rng.standard_normal((n_b_sr, 55)))
            fm = eng_sr.fit_production(obs_override=obs_true_sr + noise)
            th5 = fm["theta"] * RAD2DEG
            C_o = fm["Sig_naive_obs"] * (RAD2DEG ** 2)
            C_g = fm["Sig_sand_rand"] * (RAD2DEG ** 2)
            Ci_g = linalg.inv(C_g)
            v_g = 1.0 / float(ones5 @ Ci_g @ ones5)
            b_hats[m] = v_g * float(ones5 @ Ci_g @ th5)
            s_god[m] = math.sqrt(v_g)
            s_obs[m] = math.sqrt(1.0 / float(ones5 @ linalg.inv(C_o) @ ones5))
            pd_ok[m] = bool(fm["is_pd_deb"])
            convs[m] = bool(fm["converged"])
            b_hits[m] = bool(fm["boundary_hit"])
        ok_int = convs & (~b_hits) & pd_ok
        n_val = int(np.sum(ok_int))
        z_g = (b_hats[ok_int] - beta_true_deg) / s_god[ok_int]
        k68 = int(np.sum(np.abs(z_g) <= 1.0))
        k95 = int(np.sum(np.abs(z_g) <= 1.959963984540054))
        lo68, hi68 = clopper_pearson_95(k68, n_mc)
        lo95, hi95 = clopper_pearson_95(k95, n_mc)
        act_mc_sr[f"beta_{beta_true_deg:.2f}deg"] = {
            "n_mc": n_mc,
            "beta_true_deg": beta_true_deg,
            "event_counts": {
                "num_non_converged": int(np.sum(~convs)),
                "num_boundary_hit": int(np.sum(convs & b_hits)),
                "num_non_pd_Fdeb": int(np.sum(~pd_ok)),
                "num_converged_interior": int(np.sum(convs & (~b_hits))),
            },
            "n_valid_draws": n_val,
            "bias_deg": float(np.mean(b_hats[ok_int] - beta_true_deg)),
            "emp_std_deg": float(np.std(b_hats[ok_int] - beta_true_deg, ddof=1)),
            "median_sigma_Fobs_deg": float(np.median(s_obs[ok_int])),
            "median_sigma_godambe_deg": float(np.median(s_god[ok_int])),
            "k_cov68": k68,
            "n_denom": n_mc,
            "cov68": float(k68 / n_mc),
            "cov68_cp95": [lo68, hi68],
            "k_cov95": k95,
            "cov95": float(k95 / n_mc),
            "cov95_cp95": [lo95, hi95],
            "pull_std_godambe": float(np.std(z_g, ddof=1)),
        }
        print(
            f"   -> ACT SelfRef [1000..3500] (b={beta_true_deg:.2f}): "
            f"cov68={100*k68/n_mc:.1f}% ({k68}/500), cov95={100*k95/n_mc:.1f}% ({k95}/500)",
            flush=True,
        )

    print(f"   -> ACT unified conditional coverage (5,000 fits) finished in {time.perf_counter() - t_act:.1f}s", flush=True)
    return {
        "act_eb_795_murphy": act_mc_795,
        "act_joint_1590_headline_murphy": act_mc_1590,
        "act_selfref_1000_3500": act_mc_sr,
        "act_selfref_block_disclosure": selfref_disclosure,
    }, act_polish


def run_wave5_lollipop_diagnostic() -> Dict[str, object]:
    """LoLLiPoP controlled Wishart diagnostic using unified `fit_lollipop_production` + exact Percival Eq. 18 cross-check."""
    print("\n[B9] Running LoLLiPoP controlled high-dimensional Wishart diagnostic (unified solver + exact Percival Eq. 18)...", flush=True)
    lol = ldr.load_planck_pr4_lollipop()
    cov_897 = 0.5 * (lol["cov"] + lol["cov"].T)
    ev_897 = linalg.eigvalsh(cov_897)
    rank_897 = int(np.sum(ev_897 > 1e-12 * np.max(ev_897)))
    cov_eb_299 = 0.5 * (cov_897[598:897, 598:897] + cov_897[598:897, 598:897].T)
    ev_299 = linalg.eigvalsh(cov_eb_299)
    rank_299 = int(np.sum(ev_299 > 1e-15 * np.max(ev_299)))

    eb_obs = lol["EB"]
    diff_fid = lol["fiducial_raw"][:, 1] - lol["fiducial_raw"][:, 2]
    t_299 = 2.0 * diff_fid
    nu = 399

    def _pivot_stats(y: np.ndarray, t: np.ndarray, S: np.ndarray) -> Dict[str, float]:
        p = len(y)
        Si = linalg.inv(S)
        den = float(t @ Si @ t)
        g = float((t @ Si @ y) / den)
        s = 1.0 / math.sqrt(den)
        z = g / s
        Q = float((y - g * t) @ Si @ (y - g * t))
        h = (nu - p - 1.0) / float(nu)
        df_t = nu - p + 1
        T = z * math.sqrt(df_t / (nu + Q))
        return {
            "p": int(p),
            "gamma_deg": float(g * RAD2DEG),
            "sigma_raw_deg": float(s * RAD2DEG),
            "z_naive": float(z),
            "z_hartlap_only": float(z * math.sqrt(h)),
            "Q_min": Q,
            "wishart_pivot_df": int(df_t),
            "wishart_pivot_T": float(T),
            "wishart_pivot_p_two_sided": float(2.0 * stats.t.sf(abs(T), df=df_t)),
        }

    r_300 = _pivot_stats(eb_obs, t_299, cov_eb_299)
    m30 = (lol["ell"] >= 2) & (lol["ell"] <= 30)
    idx30 = np.where(m30)[0]
    cov_29 = 0.5 * (cov_eb_299[np.ix_(idx30, idx30)] + cov_eb_299[np.ix_(idx30, idx30)].T)
    r_30_lin = _pivot_stats(eb_obs[m30], t_299[m30], cov_29)

    ci_29 = linalg.inv(cov_29)
    fl_30 = fit_lollipop_production(eb_obs[m30], diff_fid[m30], ci_29)
    g30_deg = fl_30["gamma_deg"]
    sig30_raw_deg = fl_30["sigma_deg"]
    # Hartlap + Dodelson-Schneider (HDS)
    mult_hds = math.sqrt(((400.0 - 2.0) / (400.0 - 29.0 - 1.0)) / ((400.0 - 29.0 - 2.0) / 399.0))
    sig30_hds_deg = sig30_raw_deg * mult_hds
    # Exact full Percival et al. (2014) Eq. 8 & Eq. 18 (including denominator 1 + A + B*(n_p + 1))
    ns, nb, np_ = 400.0, 29.0, 1.0
    A_p = 2.0 / ((ns - nb - 1.0) * (ns - nb - 4.0))
    B_p = (ns - nb - 2.0) / ((ns - nb - 1.0) * (ns - nb - 4.0))
    m1_p = (1.0 + B_p * (nb - np_)) / (1.0 + A_p + B_p * (np_ + 1.0))
    h_p = (ns - nb - 2.0) / (ns - 1.0)
    sig30_percival_deg = sig30_raw_deg * math.sqrt(m1_p / h_p)

    # Controlled 1,000-MC Wishart instability test
    n_mc_w = 1000
    rng_w = np.random.default_rng(202612499)
    z_n_a = np.empty(n_mc_w)
    z_h_a = np.empty(n_mc_w)
    T_a = np.empty(n_mc_w)
    h_299 = (nu - 299 - 1.0) / float(nu)
    df_299 = nu - 299 + 1
    e1 = np.zeros(299)
    e1[0] = 1.0
    for m in range(n_mc_w):
        Z_sim = rng_w.standard_normal((400, 299))
        Z_sim -= np.mean(Z_sim, axis=0, keepdims=True)
        S_m = (Z_sim.T @ Z_sim) / float(nu)
        y_m = rng_w.standard_normal(299)
        L_m = linalg.cholesky(S_m, lower=True, check_finite=False)
        u_t = linalg.solve_triangular(L_m, e1, lower=True, check_finite=False)
        u_y = linalg.solve_triangular(L_m, y_m, lower=True, check_finite=False)
        den = float(u_t @ u_t)
        num = float(u_t @ u_y)
        zn = num / math.sqrt(den)
        Qm = float(u_y @ u_y) - (num ** 2) / den
        z_n_a[m] = zn
        z_h_a[m] = zn * math.sqrt(h_299)
        T_a[m] = zn * math.sqrt(df_299 / (nu + Qm))

    t68 = float(stats.t.ppf(0.8413447460685429, df=df_299))
    t95 = float(stats.t.ppf(0.975, df=df_299))
    k68_t = int(np.sum(np.abs(T_a) <= t68))
    k95_t = int(np.sum(np.abs(T_a) <= t95))
    lo68_t, hi68_t = clopper_pearson_95(k68_t, n_mc_w)
    lo95_t, hi95_t = clopper_pearson_95(k95_t, n_mc_w)

    return {
        "strict_scope_statement": (
            "Restricted strictly to a controlled high-dimensional Wishart covariance-instability diagnostic. "
            "Primary cosmological reionization interpretation is explicitly withdrawn in favor of Tristram et al.'s "
            "(arXiv:2309.10034) official modified Hamimeche-Lewis likelihood. Numerical rank 399 of the 897x897 "
            "matrix is consistent with (but does not by itself prove) a 400-simulation Wishart provenance."
        ),
        "matrix_ranks": {
            "full_897x897_rank": rank_897,
            "full_897x897_null_dims": 897 - rank_897,
            "eb_299x299_rank": rank_299,
            "eb_299x299_min_eig": float(ev_299[0]),
        },
        "ell_2_300_full_eb_block": r_300,
        "ell_2_30_diagnostic_only": {
            "linear_raw": r_30_lin,
            "finite_angle_raw": {
                "gamma_deg": float(g30_deg),
                "sigma_deg": float(sig30_raw_deg),
                "z_score": float(g30_deg / sig30_raw_deg),
            },
            "finite_angle_hds": {
                "gamma_deg": float(g30_deg),
                "sigma_deg": float(sig30_hds_deg),
                "z_score": float(g30_deg / sig30_hds_deg),
            },
            "finite_angle_percival_2014_eq18_exact": {
                "gamma_deg": float(g30_deg),
                "sigma_deg": float(sig30_percival_deg),
                "z_score": float(g30_deg / sig30_percival_deg),
                "m1_exact": float(m1_p),
            },
        },
        "controlled_1000MC_wishart": {
            "n_mc": n_mc_w,
            "nu": nu,
            "p": 299,
            "df_t": df_299,
            "naive_Z_std": float(np.std(z_n_a, ddof=1)),
            "naive_Z_gt3_rate": float(np.mean(np.abs(z_n_a) > 3.0)),
            "naive_Z_gt5_rate": float(np.mean(np.abs(z_n_a) > 5.0)),
            "naive_Z_max_abs": float(np.max(np.abs(z_n_a))),
            "hartlap_only_Z_std": float(np.std(z_h_a, ddof=1)),
            "hartlap_only_Z_gt3_rate": float(np.mean(np.abs(z_h_a) > 3.0)),
            "pivot_T_std": float(np.std(T_a, ddof=1)),
            "pivot_T_k_cov68": k68_t,
            "pivot_T_n_denom": n_mc_w,
            "pivot_T_cov68": float(k68_t / n_mc_w),
            "pivot_T_cov68_cp95": [lo68_t, hi68_t],
            "pivot_T_k_cov95": k95_t,
            "pivot_T_cov95": float(k95_t / n_mc_w),
            "pivot_T_cov95_cp95": [lo95_t, hi95_t],
        },
    }


def compute_wave4_vs_wave5_mc_delta(w5_hp_mc: Dict[str, object]) -> Dict[str, object]:
    """Read-only comparison against archived `wave4_closeout_results.json` for every HiLLiPoP cell."""
    w4_path = SEAT2_DIR / "wave4_closeout_results.json"
    w4_data = json.loads(w4_path.read_text(encoding="utf-8"))
    w4_hp = w4_data["blocker_1_3_5_conditional_coverage"]["hillipop_repaired_psd_500MC"]
    deltas = {}
    for cfg_lbl, cfg_d in w5_hp_mc.items():
        deltas[cfg_lbl] = {}
        for bk in ("beta_0.00deg", "beta_0.28deg"):
            s4 = w4_hp[cfg_lbl][bk]
            s5 = cfg_d[bk]
            e4 = s4["event_counts"]
            e5 = s5["event_counts"]
            deltas[cfg_lbl][bk] = {
                "w4_nonConv": int(e4["num_non_converged"]),
                "w5_nonConv": int(e5["num_non_converged"]),
                "w4_bndHit": int(e4["num_boundary_hit"]),
                "w5_bndHit": int(e5["num_boundary_hit"]),
                "w4_nonPD": int(e4["num_non_pd_Fdeb"]),
                "w5_nonPD": int(e5["num_non_pd_Fdeb"]),
                "w4_eligible_pd_int": int(e4["num_pd_converged_interior"]),
                "w5_eligible_pd_int": int(e5["num_pd_converged_interior"]),
                "w4_god_cond95": float(s4["godambe_rand_cond_PD"]["cov95"]),
                "w5_god_cond95": float(s5["godambe_rand_cond_PD"]["cov95"]),
                "w4_god_uncond95": float(s4["godambe_rand_uncond_strict_500"]["cov95"]),
                "w5_god_uncond95": float(s5["godambe_rand_uncond_strict_500"]["cov95"]),
                "w4_bias_deg": float(s4["bias_interior_deg"]),
                "w5_bias_deg": float(s5["bias_interior_deg"]),
            }
    return deltas


# =============================================================================
# PRIORITY 3: DYNAMIC RAW-ARRAY GATE EVALUATOR + 6 IN-MEMORY NEGATIVE CONTROLS
# =============================================================================

def evaluate_wave5_verdicts(data: Dict[str, object]) -> Dict[str, object]:
    """
    Pure dynamic gate evaluator reading ONLY raw numerical arrays/counts inside `data`.
    NEVER trusts stored summary flags, precomputed error strings, or hardcoded verdicts.
    """
    reasons: List[str] = []

    # Gate 1: Physical PSD Sky Covariance (48/48 bins)
    psd_ok = True
    psd = data["psd_sky_audit"]
    for mk in ("H1", "H2", "H3"):
        for bk in ("beta_0.00deg", "beta_0.28deg"):
            p = psd[mk][bk]
            if (
                int(p["non_psd_bins_3freq_6x6"]) != 0
                or int(p["non_psd_bins_6map_12x12"]) != 0
                or float(p["min_eig_sky_3freq_6x6_all_48_bins"]) < -1e-12
                or float(p["min_eig_sky_6map_12x12_all_48_bins"]) < -1e-12
            ):
                psd_ok = False
                reasons.append(f"PSD gate failed at {mk}/{bk}")

    # Gate 2: Unified Production Noiseless Recovery (ALL 18/18 cases — recomputes |rec - inj| from raw values!)
    rec_ok = True
    p1 = data["priority_1_unified_noiseless_recovery"]
    if not bool(p1.get("policy_unified_across_certification_and_mc", False)):
        rec_ok = False
        reasons.append("Optimization policy not unified")

    def _check_rec_entry(tag: str, ent: Dict[str, object], tol_deg: float = 1e-8) -> None:
        nonlocal rec_ok
        b_inj = float(ent["beta_inj_deg"])
        b_rec = float(ent["beta_rec_deg"])
        stored_err = float(ent["abs_err_deg"])
        recomp_err = abs(b_rec - b_inj)
        # ACT stores max_abs_err across 5 arrays while beta_rec_deg is mean; still |mean - inj| <= stored_err!
        if tag.startswith("act_"):
            consistent = (recomp_err <= stored_err + 1e-12) and (stored_err < tol_deg)
        else:
            consistent = (abs(recomp_err - stored_err) < 1e-11) and (recomp_err < tol_deg)
        kkt_ok = float(ent["kkt_grad_scaled"]) < KKT_CONVERGENCE_TOL
        if (not consistent) or (not bool(ent["converged"])) or bool(ent["branch_flip"]) or (not kkt_ok):
            rec_ok = False
            reasons.append(
                f"Recovery gate failed at {tag}: recomp_err={recomp_err:.3e}, stored_err={stored_err:.3e}, "
                f"conv={ent['converged']}, kkt={ent['kkt_grad_scaled']:.3e}"
            )

    n_rec_checked = 0
    for mk in ("H1", "H2", "H3"):
        for k_t, tv in p1["hillipop_prior_free"][mk].items():
            _check_rec_entry(f"hillipop_{mk}_{k_t}", tv)
            n_rec_checked += 1
    for k_t, tv in p1["lollipop_2_30"].items():
        _check_rec_entry(f"lollipop_{k_t}", tv)
        n_rec_checked += 1
    for ak, ad in p1["act_dr6"].items():
        for k_t, tv in ad.items():
            _check_rec_entry(f"{ak}_{k_t}", tv)
            n_rec_checked += 1
    if n_rec_checked != 18:
        rec_ok = False
        reasons.append(f"Expected 18 recovery cases, checked {n_rec_checked}")

    # Gate 3: Repaired Two-Part Theorem 3.2 + Exact Counterexamples
    thm_ok = True
    p2 = data["priority_2_theorem_3_2_repair"]
    ce4 = p2["codex_4channel_h1_nonlinear_counterexample"]
    rows_ce = ce4["curve_evaluations"]
    if len(rows_ce) < 3 or abs(float(ce4["beta_prime_at_0"])) > 1e-15 or abs(float(ce4["beta_double_prime_at_0_rad_inv"])) < 1.0:
        thm_ok = False
        reasons.append("Theorem 3.2 4-channel H1 derivatives check failed")
    for row in rows_ce:
        a_deg = float(row["common_alpha_deg"])
        chi2_v = float(row["profile_chi2"])
        sfg = row["S_fg_diag"]
        off = abs(float(row["S_fg_offdiag"]))
        rk = int(row["jacobian_rank"])
        pr = float(row["e_beta_proj_res_jacobian_svd"])
        if chi2_v >= 1e-30 or sfg[0] <= 0.0 or sfg[1] <= 0.0 or off >= 1e-14 or rk != 4:
            thm_ok = False
            reasons.append(f"Theorem 3.2 4ch H1 CE failed at a={a_deg}: chi2={chi2_v:.3e}, rk={rk}")
        if a_deg == 0.0 and pr >= 1e-14:
            thm_ok = False
            reasons.append(f"Theorem 3.2 4ch H1 CE failed at a=0: proj_res={pr:.3e}")
        if a_deg > 0.0 and (pr <= 1e-6 or float(row["beta_deg"]) >= 5.0):
            thm_ok = False
            reasons.append(f"Theorem 3.2 4ch H1 CE non-identifiability check failed at a={a_deg}")

    ex3 = p2["codex_3bin_achromatic_example"]
    if int(ex3["fisher_rank"]) != 6 or int(ex3["fisher_dim"]) != 6 or abs(float(ex3["analytic_3x3_det"]) - (-4.0)) > 1e-10:
        thm_ok = False
        reasons.append("Theorem 3.2 3-bin achromatic check failed")
    rd = p2["rank_drop_toy_counterexample"]
    if int(rd["rank_at_origin"]) != 1 or int(rd["rank_off_curve_0p1_0p1"]) != 2 or float(rd["max_residual_on_curve_x_eq_y2"]) >= 1e-15:
        thm_ok = False
        reasons.append("Theorem 3.2 rank-drop toy check failed")
    for mk, req_dim in (("H1", 7), ("H2", 8), ("H3", 11)):
        fr = p2["hillipop_prior_free_full_column_rank_part_B2"][mk]
        if int(fr["fisher_rank"]) != req_dim or int(fr["param_dim"]) != req_dim:
            thm_ok = False
            reasons.append(f"Theorem 3.2 Part B.2 full-column-rank check failed for {mk}")

    # Gate 4: MC Coverage, Impossible-Count Guards, Exact Clopper-Pearson & ACT Self-Ref Disclosure
    mc_ok = True
    cp_checked = 0
    max_cp_err = 0.0

    def _verify_cp_pair(tag: str, k68: int, k95: int, n_val: int, n_denom: int, n_mc: int, max_possible_val: int, cp68: List[float], cp95: List[float], cov68: float, cov95: float) -> None:
        nonlocal mc_ok, cp_checked, max_cp_err
        if not (0 <= k68 <= k95 <= n_val <= n_denom <= n_mc and n_val <= max_possible_val and n_denom > 0):
            mc_ok = False
            reasons.append(
                f"Impossible count invariant violated at {tag}: k68={k68}, k95={k95}, n_val={n_val}, "
                f"n_denom={n_denom}, max_possible={max_possible_val}"
            )
            return
        if abs(cov68 - k68 / n_denom) > 1e-12 or abs(cov95 - k95 / n_denom) > 1e-12:
            mc_ok = False
            reasons.append(f"Coverage fraction mismatch at {tag}")
        lo68, hi68 = clopper_pearson_95(k68, n_denom)
        lo95, hi95 = clopper_pearson_95(k95, n_denom)
        err = max(abs(lo68 - cp68[0]), abs(hi68 - cp68[1]), abs(lo95 - cp95[0]), abs(hi95 - cp95[1]))
        max_cp_err = max(max_cp_err, err)
        cp_checked += 2
        if err > 1e-12:
            mc_ok = False
            reasons.append(f"Clopper-Pearson endpoint mismatch at {tag}: err={err:.3e}")

    hp_mc = data["conditional_coverage_unified"]["hillipop_repaired_psd_500MC"]
    for cfg_lbl, cfg_d in hp_mc.items():
        for bk in ("beta_0.00deg", "beta_0.28deg"):
            s = cfg_d[bk]
            n_mc = int(s["n_mc"])
            ev = s["event_counts"]
            nc = int(ev["num_non_converged"])
            bh = int(ev["num_boundary_hit"])
            npd = int(ev["num_non_pd_Fdeb"])
            ov = int(ev["num_overlap_nonpd_with_nonconv_or_bnd"])
            n_int = int(ev["num_converged_interior"])
            n_pd_int = int(ev["num_pd_converged_interior"])
            if nc < 0 or bh < 0 or npd < 0 or ov < 0 or (nc + bh + n_int != n_mc) or (n_pd_int > n_int - (npd - ov)):
                mc_ok = False
                reasons.append(f"Event count partition violated at {cfg_lbl}/{bk}")
            for blk_k, max_poss in (
                ("naive_Fobs_uncond_500", n_int),
                ("naive_Fdeb_cond_PD", n_pd_int),
                ("godambe_rand_cond_PD", n_pd_int),
                ("godambe_rand_uncond_strict_500", n_pd_int),
                ("godambe_rand_uncond_psd_fallback_500", n_int),
                ("godambe_fixed_cond_PD", n_pd_int),
                ("godambe_fixed_uncond_strict_500", n_pd_int),
            ):
                b = s[blk_k]
                _verify_cp_pair(
                    f"hp/{cfg_lbl}/{bk}/{blk_k}",
                    int(b["k_cov68"]),
                    int(b["k_cov95"]),
                    int(b["n_valid_draws"]),
                    int(b["n_denom"]),
                    n_mc,
                    max_poss,
                    b["cov68_cp95"],
                    b["cov95_cp95"],
                    float(b["cov68"]),
                    float(b["cov95"]),
                )

    act_mc = data["conditional_coverage_unified"]["act_dr6_500MC"]
    for blk_k in ("act_eb_795_murphy", "act_joint_1590_headline_murphy"):
        for rk, rd_d in act_mc[blk_k].items():
            for bk, a in rd_d.items():
                n_mc = int(a["n_mc"])
                ev = a["event_counts"]
                max_poss = n_mc - int(ev["num_non_converged"]) - int(ev["num_boundary_hit"])
                if int(ev["num_non_converged"]) < 0 or int(ev["num_boundary_hit"]) < 0 or max_poss < 0:
                    mc_ok = False
                    reasons.append(f"Negative ACT event counts at {blk_k}/{rk}/{bk}")
                _verify_cp_pair(
                    f"act/{blk_k}/{rk}/{bk}",
                    int(a["k_cov68"]),
                    int(a["k_cov95"]),
                    int(a["n_valid_draws"]),
                    int(a["n_denom"]),
                    n_mc,
                    max_poss,
                    a["cov68_cp95"],
                    a["cov95_cp95"],
                    float(a["cov68"]),
                    float(a["cov95"]),
                )
    for bk, a in act_mc["act_selfref_1000_3500"].items():
        n_mc = int(a["n_mc"])
        ev = a["event_counts"]
        max_poss = n_mc - int(ev["num_non_converged"]) - int(ev["num_boundary_hit"])
        _verify_cp_pair(
            f"act/selfref/{bk}",
            int(a["k_cov68"]),
            int(a["k_cov95"]),
            int(a["n_valid_draws"]),
            int(a["n_denom"]),
            n_mc,
            max_poss,
            a["cov68_cp95"],
            a["cov95_cp95"],
            float(a["cov68"]),
            float(a["cov95"]),
        )
    srd = act_mc["act_selfref_block_disclosure"]
    if (
        int(srd["n_independent_blocks"]) != 30
        or int(srd["block_dim"]) != 55
        or int(srd["full_sacc_submatrix_dim"]) != 1650
        or not (0.04 < float(srd["max_omitted_inter_bin_abs_corr"]) < 0.055)
    ):
        mc_ok = False
        reasons.append("ACT self-ref block disclosure invariant failed")

    # LoLLiPoP Wishart CP check
    wmc = data["lollipop_wishart_diagnostic"]["controlled_1000MC_wishart"]
    _verify_cp_pair(
        "lollipop_wishart",
        int(wmc["pivot_T_k_cov68"]),
        int(wmc["pivot_T_k_cov95"]),
        int(wmc["n_mc"]),
        int(wmc["pivot_T_n_denom"]),
        int(wmc["n_mc"]),
        int(wmc["n_mc"]),
        wmc["pivot_T_cov68_cp95"],
        wmc["pivot_T_cov95_cp95"],
        float(wmc["pivot_T_cov68"]),
        float(wmc["pivot_T_cov95"]),
    )

    overall_pass = bool(psd_ok and rec_ok and thm_ok and mc_ok)
    return {
        "psd_sky_gate": "PASS" if psd_ok else "FAIL",
        "unified_noiseless_recovery_gate": "PASS" if rec_ok else "FAIL",
        "theorem_3_2_gate": "PASS" if thm_ok else "FAIL",
        "mc_coverage_integrity_gate": "PASS" if mc_ok else "FAIL",
        "overall_wave5_verdict": "PASS" if overall_pass else "FAIL",
        "n_cp_intervals_verified": int(cp_checked),
        "max_cp_endpoint_err": float(max_cp_err),
        "failure_reasons": reasons,
    }


def render_wave5_report(res: Dict[str, object], json_sha: str) -> str:
    """
    100% programmatic Markdown renderer directly from JSON.
    Dynamically recomputes ALL gate verdicts from raw arrays (zero hardcoded PASS/FAIL).
    """
    verdicts = evaluate_wave5_verdicts(res)
    psd = res["psd_sky_audit"]
    p1 = res["priority_1_unified_noiseless_recovery"]
    p2 = res["priority_2_theorem_3_2_repair"]
    hp_mc = res["conditional_coverage_unified"]["hillipop_repaired_psd_500MC"]
    act_mc = res["conditional_coverage_unified"]["act_dr6_500MC"]
    act_pol = res["act_calibration_ranges"]
    lol = res["lollipop_wishart_diagnostic"]
    w45 = res["wave4_vs_wave5_mc_delta"]
    nc = res.get("in_memory_negative_controls", {})
    arch = res.get("untouched_archive_verification", {})

    lines: List[str] = []
    lines.append("# Wave 5 Final Surgical Closeout Report — Topic N1 (Seat N1-2, Blue Team Main Lead)")
    lines.append("## Identifiability and Covariance Sensitivity of Isotropic Polarization Rotation in Public ACT and Planck Spectra\n")
    lines.append("- **Seat / Role:** N1-2 (Blue Team Main Lead)")
    lines.append("- **Date:** 2026-12-31")
    lines.append("- **Audit Target:** Resolution of Codex Round-3 (`gpt-6.3-astra max`, `77/100` Major Revision) Priorities **1** (`Blocker #2` unified optimization policy) and **2** (`Blocker #4` complete two-part Theorem 3.2 repair), plus ACT self-referenced block-covariance disclosure (`Blocker #3`) and raw-array negative-control-verified zero-drift rendering.")
    lines.append(f"- **Dynamic Overall Gate Verdict (Computed Purely from Raw Arrays):** **`{verdicts['overall_wave5_verdict']}`** (`PSD={verdicts['psd_sky_gate']}`, `Noiseless18={verdicts['unified_noiseless_recovery_gate']}`, `Theorem3.2={verdicts['theorem_3_2_gate']}`, `MC_Integrity={verdicts['mc_coverage_integrity_gate']}`, `{verdicts['n_cp_intervals_verified']}` Clopper–Pearson intervals checked with max endpoint discrepancy `{verdicts['max_cp_endpoint_err']:.2e}`).")
    if verdicts["failure_reasons"]:
        lines.append(f"- **DETECTED GATE FAILURES:** `{'; '.join(verdicts['failure_reasons'])}`")
    lines.append(f"- **Archive Integrity:** All `{arch.get('n_files_checked', 14)}` existing `wave1..wave4` files inside `seat-2/` verified 100% untouched (`all_preserved={arch.get('all_preserved', False)}`).")
    lines.append(f"- **Execution Provenance:** `seat-2/wave5_closeout.py` (CPU-only, `OMP/MKL/OPENBLAS/NUMEXPR_NUM_THREADS=2`, runtime `{res['metadata']['elapsed_seconds']:.2f} s`, strict RFC-8259 JSON `allow_nan=False`).")
    lines.append(f"- **Verified JSON Receipt (`seat-2/wave5_closeout_results.json`):** `SHA-256 = {json_sha}`\n")
    lines.append("---\n")

    # --- Section 1: Priority 1 — Unified Optimization Policy & 18/18 Noiseless Certification ---
    lines.append(f"## 1. Priority 1 (`Blocker #2`) — Unified Production & Certification Optimization Policy (`{verdicts['unified_noiseless_recovery_gate']}`)\n")
    lines.append(
        f"Wave 4 enabled `multistart=True` (`+4°, -4°`) during noiseless certification while disabling `multistart=False` during Monte Carlo production, where single-start `H3` failed both `5.0°` noiseless recoveries (`0.005305°` nonconverged and `0.000173°` falsely flagged converged due to trusting SciPy `res.success` and a loose `1e-4` KKT fallback). "
        f"In Wave 5, we eliminate that branch entirely: **`UnifiedBoundedProfileEngine.fit_production(obs_override=...)`** (`policy_id = {p1['hillipop_production_policy_id']}`) has **no** `multistart` or initialization toggle. Every noiseless certification and every Monte Carlo realization executes the exact same deterministic zero-initialized (`theta_0 = 0`) optimization inside `[-{FUND_BOUND_DEG:.1f}°, +{FUND_BOUND_DEG:.1f}°]`: "
        f"(i) stagnation-aware bounded damped Levenberg–Marquardt (`<= 60` iterations), followed by (ii) up to two rounds of diagonal-preconditioned bounded `L-BFGS-B` (`ftol=0.0, gtol=1e-12, maxcor=20, maxiter=300`) plus active-set exact central-difference Newton polish on free KKT coordinates. "
        f"Convergence requires strictly `kkt_grad_scaled < {p1['kkt_convergence_tol']:.1e}` with finite parameters (never trusting SciPy `res.success`).\n"
    )

    lines.append("### 1.1 Wave-4 Single-Start Failure vs Wave-5 Unified Production Solver (`H3`, `5.0°`)\n")
    lines.append("| `H3` `5.0°` Sky Variant | Wave-4 Single-Start $\\hat{\\beta}$ (`|err|`, KKT, Flag) | Wave-5 KKT Gate Rejects W4 Point? | Wave-5 Unified $\\hat{\\beta}$ (`|err|`, KKT, Flag) |")
    lines.append("| :--- | :---: | :---: | :---: |")
    for slbl, dv in p1["wave4_vs_wave5_h3_5deg_regression_audit"].items():
        lines.append(
            f"| `{slbl}` | `{dv['wave4_single_start_beta_rec_deg']:.9f}°` (`{dv['wave4_single_start_abs_err_deg']:.3e}°`, `kkt={dv['wave4_single_start_kkt']:.2e}`, `conv={dv['wave4_single_start_converged_flag']}`) | "
            f"`{dv['wave5_kkt_gate_rejects_wave4_point']}` | "
            f"`{dv['wave5_unified_beta_rec_deg']:.12f}°` (`{dv['wave5_unified_abs_err_deg']:.2e}°`, `kkt={dv['wave5_unified_kkt']:.2e}`, `conv={dv['wave5_unified_converged_flag']}`) |"
        )

    lines.append(f"\n### 1.2 Full `18/18` Noiseless Injection-Recovery Certification Under Exact Production Solvers (`max |err| = {p1['max_abs_err_all_18_cases_deg']:.3e} deg`)\n")
    lines.append("| Estimator | Sky Variant | $\\beta_{\\rm inj}$ [deg] | $\\hat{\\beta}$ [deg] | $|\\hat{\\beta}-\\beta_{\\rm inj}|$ [deg] | Max $|\\hat{\\alpha}-\\alpha_{\\rm inj}|$ [deg] | KKT Scaled Grad | Converged / Branch Flip |")
    lines.append("| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |")
    for mk in ("H1", "H2", "H3"):
        for k_t, tv in p1["hillipop_prior_free"][mk].items():
            sky_tag = "zero dust EB" if "zero_dust" in k_t else "physical PSD dust EB"
            lines.append(
                f"| HiLLiPoP prior-free `{mk}` | {sky_tag} | `{tv['beta_inj_deg']:.1f}` | `{tv['beta_rec_deg']:.12f}` | "
                f"`{tv['abs_err_deg']:.2e}` | `{tv['max_alpha_err_deg']:.2e}` | `{tv['kkt_grad_scaled']:.2e}` | `{tv['converged']} / {tv['branch_flip']}` |"
            )
    for k_t, tv in p1["lollipop_2_30"].items():
        lines.append(
            f"| LoLLiPoP `[2, 30]` | noiseless CMB | `{tv['beta_inj_deg']:.1f}` | `{tv['beta_rec_deg']:.12f}` | "
            f"`{tv['abs_err_deg']:.2e}` | — | `{tv['kkt_grad_scaled']:.2e}` | `{tv['converged']} / {tv['branch_flip']}` |"
        )
    for ak, ad in p1["act_dr6"].items():
        for k_t, tv in ad.items():
            lines.append(
                f"| `{ak}` | noiseless CMB | `{tv['beta_inj_deg']:.1f}` | `{tv['beta_rec_deg']:.12f}` | "
                f"`{tv['abs_err_deg']:.2e}` | — | `{tv['kkt_grad_scaled']:.2e}` | `{tv['converged']} / {tv['branch_flip']}` |"
            )
    lines.append("\n---\n")

    # --- Section 2: Priority 2 — Complete Two-Part Theorem 3.2 Repair ---
    lines.append(f"## 2. Priority 2 (`Blocker #4`) — Complete Two-Part Repair of Theorem 3.2 (`{verdicts['theorem_3_2_gate']}`)\n")
    t32 = p2["theorem_3_2_repaired_two_part"]
    lines.append(f"- **{t32['part_A_first_order_local_estimability']}**")
    lines.append(f"- **{t32['part_B_nonlinear_local_identifiability_constant_rank']}**")
    lines.append(f"- **Proof Sketch of Part B.1 (Constant-Rank Theorem):** Since $\\operatorname{{rank}} J(\\theta) \\equiv r$ on $U$, the Constant-Rank Theorem provides $C^1$ diffeomorphisms $\\phi: W \\to (-\\varepsilon, \\varepsilon)^p$ and $\\psi: V \\to \\tilde{{V}}$ such that $(\\psi \\circ F \\circ \\phi^{{-1}})(u_1,\\dots,u_p) = (u_1,\\dots,u_r,0,\\dots,0)$. If $\\theta_1, \\theta_2 \\in W$ satisfy $F(\\theta_1) = F(\\theta_2)$, then $\\phi(\\theta_1)$ and $\\phi(\\theta_2)$ share identical first $r$ coordinates; the straight coordinate segment $u(t) = (1-t)\\phi(\\theta_1) + t\\phi(\\theta_2) \\subset (-\\varepsilon,\\varepsilon)^p$ defines a $C^1$ fiber curve $\\gamma(t) = \\phi^{{-1}}(u(t)) \\subset W$ with $F(\\gamma(t)) \\equiv F(\\theta_1)$, hence $\\gamma'(t) \\in \\ker J(\\gamma(t))$ for all $t \\in [0,1]$. Because $c \\in \\operatorname{{row}}(J(\\theta)) = (\\ker J(\\theta))^\\perp$ identically on $U \\supset W$, $\\frac{{d}}{{dt}}(c^\\top \\gamma(t)) = c^\\top \\gamma'(t) \\equiv 0$, so $c^\\top \\theta_2 - c^\\top \\theta_1 = \\int_0^1 c^\\top \\gamma'(t)\\,dt = 0$. $\\square$")
    lines.append(f"- **Why Pointwise Row-Space Fails When $\\operatorname{{rank}} J(\\theta_0) < p$:** {t32['why_pointwise_row_space_fails_without_neighborhood_regularity']}")
    lines.append(f"- **Relative-Angle Criterion:** {t32['relative_angle_criterion']}")
    lines.append(f"- **Logical Wording Repair (3-Bin Achromatic Example):** {t32['logical_wording_repair_3bin_achromatic']}\n")

    ce4 = p2["codex_4channel_h1_nonlinear_counterexample"]
    ce4_r0 = ce4["curve_evaluations"][0]
    lines.append("### 2.1 Numerical Verification of Codex's Exact 4-Channel Prior-Free `H1` Nonlinear Counterexample\n")
    lines.append(
        f"Setup: 4 identical frequency channels, 6 cross-pairs, 1 multipole bin, prior-free `H1`, "
        f"$S_{{\\rm CMB}} = \\operatorname{{diag}}(2, 1)$, $S_{{\\rm fg}}(0) = \\operatorname{{diag}}(1, 1 + \\cos 20^\\circ)$, "
        f"$\\alpha_i = 0, \\beta_0 = 5^\\circ$. Along the smooth curve $\\alpha_i = a$, "
        f"$\\beta(a) = \\frac{{1}}{{4}}\\arcsin[\\sin 20^\\circ \\cos(4a)]$ with $S_{{\\rm fg}}(a) = R(a)^\\top Y R(a) - R(\\beta(a)) S_{{\\rm CMB}} R(\\beta(a))^\\top$, "
        f"$\\beta'(0) = {ce4['beta_prime_at_0']:.1f}$ while $\\beta''(0) = -4\\tan 20^\\circ = {ce4['beta_double_prime_at_0_rad_inv']:.6f}\\,\\mathrm{{rad}}^{{-1}} \\neq 0$. "
        f"Notice that $\\operatorname{{rank}} J = 4/5$ everywhere along the curve, $e_\\beta \\in \\operatorname{{row}}(J)$ holds **only** at $a = 0$ "
        f"(analytic `0`, Fisher `eigh` proj. res. `{ce4_r0['e_beta_proj_res_fisher_eigh']:.3e}`, direct Jacobian SVD proj. res. `{ce4_r0['e_beta_proj_res_jacobian_svd']:.3e}`), "
        f"and fails at every $a \\neq 0$ (`proj_res = |\\beta'(a)|/\\sqrt{{4+\\beta'(a)^2}} > 0`):\n"
    )
    lines.append("| Common $\\alpha = a$ [deg] | $\\beta(a)$ [deg] | $S_{\\rm fg}(a)$ Diagonal (`EE`, `BB`) | Off-Diag $|S_{\\rm fg, EB}|$ | Profile $\\chi^2$ | `rank J` | $e_\\beta$ Proj. Res. (SVD / Analytic) | Inside $\\mathcal{D}_{\\rm fund}$? |")
    lines.append("| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |")
    for r in ce4["curve_evaluations"]:
        lines.append(
            f"| `{r['common_alpha_deg']:.3f}°` | `{r['beta_deg']:.9f}°` | `({r['S_fg_diag'][0]:.6f}, {r['S_fg_diag'][1]:.6f})` | "
            f"`{abs(r['S_fg_offdiag']):.2e}` | `{r['profile_chi2']:.2e}` | `{r['jacobian_rank']}/{r['param_dim']}` | "
            f"`{r['e_beta_proj_res_jacobian_svd']:.3e}` / `{r['e_beta_proj_res_analytic']:.3e}` | `{r['inside_fundamental_domain']}` |"
        )

    rd = p2["rank_drop_toy_counterexample"]
    ex3 = p2["codex_3bin_achromatic_example"]
    fr_hp = p2["hillipop_prior_free_full_column_rank_part_B2"]
    lines.append("\n### 2.2 Complementary Regularity Checks (Rank-Drop Map, 3-Bin Achromatic Example, & Real HiLLiPoP Part B.2 Full Column Rank)\n")
    lines.append(f"- **Singular Rank-Drop Toy Map (`{rd['map_formula']}`):** `rank DG(0,0) = {rd['rank_at_origin']}` (with $e_1 \\in \\operatorname{{row}}(DG(0,0))$), `rank DG(0.1,0.1) = {rd['rank_off_curve_0p1_0p1']}`, yet $\\max \\|G(y^2, y)\\| = {rd['max_residual_on_curve_x_eq_y2']:.2e}$, confirming that constant rank on $U$ is also required in Part B.1.")
    lines.append(f"- **Codex 3-Bin Achromatic Example (`F = 1`, $C=(1,2,1), G=(1,1,2), t=(1,1,1)$):** $\\det[2(C+G), 2C, t] = {ex3['analytic_3x3_det']:+.1f} \\neq 0$, Fisher rank = **`{ex3['fisher_rank']}/{ex3['fisher_dim']}`** ($\\lambda_{{\\min}} = {ex3['fisher_min_eig']:.6f}$). By Part B.2 (Immersion Theorem), all 6 parameters are nonlinearly locally identifiable despite $\\mathbf{{1}} \\in \\operatorname{{span}}(\\mathbf{{F}})$, proving **$\\mathbf{{1}} \\in \\operatorname{{span}}(\\mathbf{{F}})$ is insufficient for $\\beta$ non-identifiability** under restricted multipole templates.")
    lines.append(
        "- **Real Prior-Free HiLLiPoP Full Column Rank (Part B.2 Immersion Theorem Applies):** "
        + ", ".join(
            f"`{mk}` rank `{fr_hp[mk]['fisher_rank']}/{fr_hp[mk]['param_dim']}` ($\\lambda_{{\\min}}={fr_hp[mk]['min_eig']:.3e}$, $\\kappa={fr_hp[mk]['cond_number']:.2e}$)"
            for mk in ("H1", "H2", "H3")
        )
        + ".\n"
    )
    lines.append("---\n")

    # --- Section 3: Full Unified Recalibration of Conditional Parametric Coverage ---
    lines.append(f"## 3. Unified Conditional Parametric Coverage Recalibration (`13,000` Nonlinear Fits; `{verdicts['mc_coverage_integrity_gate']}`)\n")
    lines.append(
        "**Scope Statement (`Blocker #3`):** Every Monte Carlo ensemble below measures **conditional parametric coverage under a frozen estimated covariance model** (bandpower covariance $\\widehat{\\mathbf{\\Sigma}}$, HiLLiPoP $c_{\\rm mc}$, and ACT $p_{\\rm eff}$ fixed). All `16` HiLLiPoP ensembles (`8,000` fits) and `10` ACT ensembles (`5,000` fits) were executed with the **exact same unified production solvers** certified in §1.2, using identical Wave-4 RNG seeds for exact draw-by-draw comparison, exact Clopper–Pearson 95% CIs (`scipy.stats.beta.ppf`), and verified non-overlapping integer accounting.\n"
    )

    lines.append("### 3.1 Physical PSD Sky Audit (`48/48` Bins; `" + verdicts["psd_sky_gate"] + "`)\n")
    lines.append("| Model & Truth | Non-PSD `3-freq 6×6` | Non-PSD `6-map 12×12` | Min Eig `C_sky` (`6×6`, 48 bins) | Min Eig `C_sky` (`12×12`, 48 bins) |")
    lines.append("| :--- | :---: | :---: | :---: | :---: |")
    for mk in ("H1", "H2", "H3"):
        for bk in ("beta_0.00deg", "beta_0.28deg"):
            p = psd[mk][bk]
            lines.append(
                f"| `{mk}` (`{bk}`) | `{p['non_psd_bins_3freq_6x6']}/48` | `{p['non_psd_bins_6map_12x12']}/48` | "
                f"`{p['min_eig_sky_3freq_6x6_all_48_bins']:+.3e}` | `{p['min_eig_sky_6map_12x12_all_48_bins']:+.3e}` |"
            )

    lines.append("\n### 3.2 Planck PR4 HiLLiPoP v4.2 Unified Production Coverage (`16 × 500 = 8,000` Fits)\n")
    lines.append("| Configuration (`N_MC=500`) | $\\beta_{\\rm true}$ | `nonConv / bndHit / nonPD` (`ovlp`, `elig`) | Bias [deg] | Naive $\\mathbf{F}_{\\rm obs}^{-1}$ 95% (`k/500`) | Godambe Rand Cond-PD 68% / 95% (`k/n_pd`, CP 95%) | Godambe Rand Uncond Strict 68% / 95% (`k/500`, CP 95%) | Pull `std` (`MAD`) |")
    lines.append("| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |")
    for cfg_lbl, cfg_d in hp_mc.items():
        for bk in ("beta_0.00deg", "beta_0.28deg"):
            s = cfg_d[bk]
            ev = s["event_counts"]
            fo = s["naive_Fobs_uncond_500"]
            gc = s["godambe_rand_cond_PD"]
            gu = s["godambe_rand_uncond_strict_500"]
            lines.append(
                f"| `{cfg_lbl}` | `{s['beta_true_deg']:.2f}°` | "
                f"`{ev['num_non_converged']} / {ev['num_boundary_hit']} / {ev['num_non_pd_Fdeb']}` (`{ev['num_overlap_nonpd_with_nonconv_or_bnd']}`, `{ev['num_pd_converged_interior']}`) | "
                f"`{s['bias_interior_deg']:+.4f}` | `{100*fo['cov95']:.1f}%` (`{fo['k_cov95']}/500`) | "
                f"`{100*gc['cov68']:.1f}%` / `{100*gc['cov95']:.1f}%` (`{gc['k_cov95']}/{gc['n_denom']}`, `[{100*gc['cov95_cp95'][0]:.2f}, {100*gc['cov95_cp95'][1]:.2f}]%`) | "
                f"`{100*gu['cov68']:.1f}%` / `{100*gu['cov95']:.1f}%` (`{gu['k_cov95']}/500`, `[{100*gu['cov95_cp95'][0]:.2f}, {100*gu['cov95_cp95'][1]:.2f}]%`) | "
                f"`{gc['pull_std']:.3f}` (`{gc['pull_mad_sigma']:.3f}`) |"
            )

    lines.append("\n### 3.3 Wave-4 vs Wave-5 Recalibration Delta (Weak-Identification `prior_free_H2` & `prior_free_H3`)\n")
    lines.append("| Configuration & Truth | W4 → W5 `nonConv` | W4 → W5 `bndHit` | W4 → W5 `nonPD` | W4 → W5 Eligible PD Interior | W4 → W5 Godambe Cond-PD 95% | W4 → W5 Godambe Uncond 95% |")
    lines.append("| :--- | :---: | :---: | :---: | :---: | :---: | :---: |")
    for cfg_lbl in ("prior_H2_wellspec", "prior_H3_wellspec", "prior_free_H2_wellspec", "prior_free_H3_wellspec"):
        for bk in ("beta_0.00deg", "beta_0.28deg"):
            d = w45[cfg_lbl][bk]
            lines.append(
                f"| `{cfg_lbl}` (`{bk}`) | `{d['w4_nonConv']} → {d['w5_nonConv']}` | `{d['w4_bndHit']} → {d['w5_bndHit']}` | "
                f"`{d['w4_nonPD']} → {d['w5_nonPD']}` | `{d['w4_eligible_pd_int']} → {d['w5_eligible_pd_int']}` | "
                f"`{100*d['w4_god_cond95']:.1f}% → {100*d['w5_god_cond95']:.1f}%` | `{100*d['w4_god_uncond95']:.1f}% → {100*d['w5_god_uncond95']:.1f}%` |"
            )

    lines.append("\n### 3.4 Fixed-Calibration vs Random-Calibration Sandwich Contrast (`prior_H2_fixed_alpha_ensemble`)\n")
    lines.append("| Fixed-$\\alpha$ `H2` Truth & Sandwich | Bias [deg] | Emp. $\\sigma$ vs Med. $\\hat{\\sigma}$ [deg] | 68% Coverage (`k/500`, CP 95%) | 95% Coverage (`k/500`, CP 95%) | Pull `std` |")
    lines.append("| :--- | :---: | :---: | :---: | :---: | :---: |")
    for bk in ("beta_0.00deg", "beta_0.28deg"):
        s = hp_mc["prior_H2_fixed_alpha_ensemble"][bk]
        gr = s["godambe_rand_uncond_strict_500"]
        gf = s["godambe_fixed_uncond_strict_500"]
        lines.append(
            f"| `{bk}` — Random-cal sandwich | `{s['bias_interior_deg']:+.4f}` | `{s['emp_std_interior_deg']:.4f}` vs `{s['median_sigma_sand_rand_deg']:.4f}` | "
            f"`{100*gr['cov68']:.1f}%` (`{gr['k_cov68']}/500`, `[{100*gr['cov68_cp95'][0]:.2f}, {100*gr['cov68_cp95'][1]:.2f}]%`) | "
            f"`{100*gr['cov95']:.1f}%` (`{gr['k_cov95']}/500`, `[{100*gr['cov95_cp95'][0]:.2f}, {100*gr['cov95_cp95'][1]:.2f}]%`) | `{gr['pull_std']:.4f}` |"
        )
        lines.append(
            f"| `{bk}` — Fixed-cal sandwich | `{s['bias_interior_deg']:+.4f}` | `{s['emp_std_interior_deg']:.4f}` vs `{s['median_sigma_sand_fixed_deg']:.4f}` | "
            f"`{100*gf['cov68']:.1f}%` (`{gf['k_cov68']}/500`, `[{100*gf['cov68_cp95'][0]:.2f}, {100*gf['cov68_cp95'][1]:.2f}]%`) | "
            f"`{100*gf['cov95']:.1f}%` (`{gf['k_cov95']}/500`, `[{100*gf['cov95_cp95'][0]:.2f}, {100*gf['cov95_cp95'][1]:.2f}]%`) | `{gf['pull_std']:.4f}` |"
        )

    srd = act_mc["act_selfref_block_disclosure"]
    lines.append("\n### 3.5 ACT DR6.02 Unified Conditional Coverage (`5,000` Fits) & Explicit Self-Referenced Block-Covariance Disclosure\n")
    lines.append(
        f"**Explicit ACT Self-Referenced Qualification (`Blocker #3`):** {srd['explicit_qualification']} "
        f"(99th percentile omitted inter-bin `|corr| = {srd['p99_omitted_inter_bin_abs_corr']:.5f}`, median `= {srd['median_omitted_inter_bin_abs_corr']:.5f}`.)\n"
    )
    lines.append("| ACT DR6 Estimator (`N_MC=500`) | $\\beta_{\\rm true}$ | `nonConv / bndHit / nonPD` | Bias [deg] | Emp. vs Med. $\\sigma$ [deg] | 68% Cov (`k/500`, CP 95%) | 95% Cov (`k/500`, CP 95%) | Pull `std` |")
    lines.append("| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |")
    for blk_lbl, blk_k in (("ACT EB+BE `n=795`", "act_eb_795_murphy"), ("ACT Joint Headline `n=1590`", "act_joint_1590_headline_murphy")):
        for rk in ("murphy_rho_cross_0.0", "murphy_rho_cross_0.7"):
            r_tag = rk.replace("murphy_rho_cross_", "$\\rho_{\\rm cross}=$")
            for bk in ("beta_0.00deg", "beta_0.28deg"):
                a = act_mc[blk_k][rk][bk]
                ev = a["event_counts"]
                lines.append(
                    f"| {blk_lbl} ({r_tag}) | `{a['beta_true_deg']:.2f}°` | `{ev['num_non_converged']} / {ev['num_boundary_hit']} / {ev['num_non_pd_Fdeb']}` | "
                    f"`{a['bias_deg']:+.4f}` | `{a['emp_std_deg']:.4f}` vs `{a['median_sigma_deg']:.4f}` | "
                    f"`{100*a['cov68']:.1f}%` (`{a['k_cov68']}/500`, `[{100*a['cov68_cp95'][0]:.2f}, {100*a['cov68_cp95'][1]:.2f}]%`) | "
                    f"`{100*a['cov95']:.1f}%` (`{a['k_cov95']}/500`, `[{100*a['cov95_cp95'][0]:.2f}, {100*a['cov95_cp95'][1]:.2f}]%`) | `{a['pull_std']:.3f}` |"
                )
    for bk in ("beta_0.00deg", "beta_0.28deg"):
        a = act_mc["act_selfref_1000_3500"][bk]
        ev = a["event_counts"]
        lines.append(
            f"| ACT Self-Ref `[1000.5, 3500.5]` (`30×55×55` blocks, fixed $\\alpha$) | `{a['beta_true_deg']:.2f}°` | `{ev['num_non_converged']} / {ev['num_boundary_hit']} / {ev['num_non_pd_Fdeb']}` | "
            f"`{a['bias_deg']:+.4f}` | `{a['emp_std_deg']:.4f}` vs `{a['median_sigma_godambe_deg']:.4f}` | "
            f"`{100*a['cov68']:.1f}%` (`{a['k_cov68']}/500`, `[{100*a['cov68_cp95'][0]:.2f}, {100*a['cov68_cp95'][1]:.2f}]%`) | "
            f"`{100*a['cov95']:.1f}%` (`{a['k_cov95']}/500`, `[{100*a['cov95_cp95'][0]:.2f}, {100*a['cov95_cp95'][1]:.2f}]%`) | `{a['pull_std_godambe']:.3f}` |"
        )

    lines.append("\n### 3.6 ACT Calibration Conventions & LoLLiPoP Controlled Wishart Diagnostic (Exact Percival Eq. 18 Included)\n")
    p_cal = act_pol["peff_calibrated_1000p5_3000p5"]
    p_raw = act_pol["raw_uncalibrated_peff_eq_1"]
    lines.append(
        f"- **ACT Joint `n=1590`:** $p_{{\\rm eff}}$ (`[1000.5, 3000.5]`): $\\hat{{\\beta}}(\\rho=0) = {p_cal['rho0_beta_deg']:.6f}^\\circ \\pm {p_cal['rho0_sigma_deg']:.6f}^\\circ$, "
        f"$\\Delta\\mathrm{{BIC}}=0$ crossing `{p_cal['naive_dBIC_zero_crossing_rho_inter']:.6f}`, $B_{{10}}(0.30^\\circ, 0.50) = {p_cal['rho0p50_B10_tau0p30']:.6f}$; "
        f"Raw ($p_{{\\rm eff}}\\equiv 1$): `{p_raw['rho0_beta_deg']:.6f}° ± {p_raw['rho0_sigma_deg']:.6f}°`, crossing `{p_raw['naive_dBIC_zero_crossing_rho_inter']:.6f}`, $B_{{10}} = {p_raw['rho0p50_B10_tau0p30']:.6f}$."
    )
    r300 = lol["ell_2_300_full_eb_block"]
    r30d = lol["ell_2_30_diagnostic_only"]
    wmc = lol["controlled_1000MC_wishart"]
    lines.append(
        f"- **LoLLiPoP Controlled Wishart Diagnostic:** `[2, 300]` Wishart pivot $T = {r300['wishart_pivot_T']:.6f}$ (`df={r300['wishart_pivot_df']}`, $p={r300['wishart_pivot_p_two_sided']:.6f}$); "
        f"`[2, 30]` diagnostic-only finite-angle raw `{r30d['finite_angle_raw']['gamma_deg']:+.6f}° ± {r30d['finite_angle_raw']['sigma_deg']:.6f}°`, "
        f"HDS `± {r30d['finite_angle_hds']['sigma_deg']:.6f}°`, exact Percival (2014) Eq. 18 (with denominator) `± {r30d['finite_angle_percival_2014_eq18_exact']['sigma_deg']:.6f}°`; "
        f"`1000-MC` pivot coverage `68% = {100*wmc['pivot_T_cov68']:.1f}%`, `95% = {100*wmc['pivot_T_cov95']:.1f}%`.\n"
    )
    lines.append("---\n")

    # --- Section 4: Built-In In-Memory Raw-Array Negative Controls ---
    lines.append("## 4. Priority 3 — Automated In-Memory Raw-Array Negative Controls (Zero-Drift & Anti-False-Positive Audit)\n")
    if nc and "controls" in nc:
        lines.append(
            f"All `{nc['n_controls']}` adversarial in-memory mutations were applied to deep copies of the raw JSON dictionary (leaving disk files untouched) and passed through BOTH `evaluate_wave5_verdicts()` AND `render_wave5_report()`: **`{nc['n_passed']}/{nc['n_controls']}`** flipped both the programmatic verdict AND the rendered Markdown report from `PASS` to `FAIL`:\n"
        )
        lines.append("| Negative Control ID | Raw-Array Mutation Injected | Mutated Verdict | Rendered Markdown Flipped to `FAIL`? | Triggered Reason |")
        lines.append("| :--- | :--- | :---: | :---: | :--- |")
        for cid, cv in nc["controls"].items():
            lines.append(
                f"| `{cid}` | {cv['description']} | `{cv['mutated_overall_verdict']}` | `{cv['rendered_markdown_flipped_to_fail']}` | `{cv['first_failure_reason']}` |"
            )
    else:
        lines.append("*(Negative control summary not present in input JSON.)*")
    lines.append("\n---\n")

    # --- Section 5: Prediction -> Evidence -> Judgment Update -> Next Action ---
    lines.append("## 5. Prediction → Evidence → Judgment Update → Next Action\n")
    lines.append(
        "- **Prediction:** Replacing Wave 4's split `multistart` policy with a single deterministic zero-initialized solver (`LM60 + preconditioned L-BFGS-B + active-set exact FD Newton`, strict `kkt_grad_scaled < 1e-8`) will certify all `18/18` noiseless injections `< 1e-8 deg`, eliminate Wave 4's artificial `39/500` and `50/500` `prior_free_H3` non-convergences, and never falsely flag convergence; splitting Theorem 3.2 into exact first-order estimability (Part A) and Constant-Rank neighborhood sufficiency (Part B) will resolve Codex's exact 4-channel H1 counterexample cleanly."
    )
    pf3_0 = hp_mc["prior_free_H3_wellspec"]["beta_0.00deg"]["event_counts"]
    pf3_28 = hp_mc["prior_free_H3_wellspec"]["beta_0.28deg"]["event_counts"]
    ce4_r001 = ce4["curve_evaluations"][1]
    ce4_r1 = ce4["curve_evaluations"][3]
    lines.append(
        f"- **Evidence:** Verified in `wave5_closeout.py` (CPU-only, `{res['metadata']['elapsed_seconds']:.1f} s`): "
        f"ALL `18/18` noiseless injections pass under exact production calls with `max |err| = {p1['max_abs_err_all_18_cases_deg']:.2e} deg` (`H3 5°`: `{p1['hillipop_prior_free']['H3']['beta_5.0deg_zero_dust_EB']['abs_err_deg']:.2e}°` and `{p1['hillipop_prior_free']['H3']['beta_5.0deg_physical_PSD_dust_EB']['abs_err_deg']:.2e}°`, both `kkt < 1e-12`); "
        f"`prior_free_H3` non-convergence drops from `39/500` & `50/500` (Wave 4) to `{pf3_0['num_non_converged']}/500` & `{pf3_28['num_non_converged']}/500` (Wave 5); "
        f"Codex's 4-channel H1 counterexample verified at `a in {{0, 0.001, 0.1, 1.0, 2.0}} deg` (`chi2 < 1e-30`, `rank = 4/5`, `e_beta` projection residual analytic `0` / `eigh {ce4_r0['e_beta_proj_res_fisher_eigh']:.3e}` / `SVD {ce4_r0['e_beta_proj_res_jacobian_svd']:.3e}` at `a=0`, rising to `{ce4_r001['e_beta_proj_res_jacobian_svd']:.3e}` at `0.001°` and `{ce4_r1['e_beta_proj_res_jacobian_svd']:.3e}` at `1.0°`); "
        f"ACT self-referenced `30` independent `55×55` blocks disclosed (`max omitted inter-bin |corr| = {srd['max_omitted_inter_bin_abs_corr']:.5f}` in full `1650×1650` SACC); "
        f"`{nc.get('n_passed', 0)}/{nc.get('n_controls', 0)}` in-memory raw-array negative controls flip rendered verdicts from `PASS` to `FAIL`; all `14/14` `wave1..wave4` files verified untouched by SHA-256."
    )
    lines.append(
        f"- **Judgment Update:** Both Round-3 publication-critical Seat N1-2 blockers (`Blocker #2` unified optimization policy and `Blocker #4` Theorem 3.2 repair) plus the `Blocker #3` ACT self-referenced block-covariance disclosure are quantitatively closed with `{verdicts['overall_wave5_verdict']}` across all dynamic gates."
    )
    lines.append(
        "- **Earliest Open Bottleneck / Next Action:** Deliver locked Wave-5 JSON + Markdown + 64-hex SHA-256 receipts to Seat N1-5 (hardened independent cross-seat verifier) and Seat N1-6 (strict final gate & governance audit) for Round-4 Codex review."
    )
    return "\n".join(lines) + "\n"


def run_in_memory_negative_controls(clean_data: Dict[str, object], dummy_sha: str = "0" * 64) -> Dict[str, object]:
    """
    Runs 6 adversarial raw-array negative controls strictly in memory (ZERO disk writes),
    verifying BOTH `evaluate_wave5_verdicts()` AND `render_wave5_report()` flip from PASS to FAIL.
    """
    clean_v = evaluate_wave5_verdicts(clean_data)
    assert clean_v["overall_wave5_verdict"] == "PASS", f"Clean baseline did not PASS: {clean_v}"
    clean_md = render_wave5_report(clean_data, dummy_sha)
    assert "**`PASS`**" in clean_md and "DETECTED GATE FAILURES" not in clean_md

    def _m1_h3_err_0p5(d: Dict[str, object]) -> None:
        ent = d["priority_1_unified_noiseless_recovery"]["hillipop_prior_free"]["H3"]["beta_5.0deg_physical_PSD_dust_EB"]
        ent["beta_rec_deg"] = 5.5
        ent["abs_err_deg"] = 0.5

    def _m2_h3_sneaky_40_stale_err(d: Dict[str, object]) -> None:
        ent = d["priority_1_unified_noiseless_recovery"]["hillipop_prior_free"]["H3"]["beta_5.0deg_physical_PSD_dust_EB"]
        ent["beta_rec_deg"] = 40.0  # Leave abs_err_deg untouched at ~2.89e-11!

    def _m3_act_400_nonconv_476_cov(d: Dict[str, object]) -> None:
        ent = d["conditional_coverage_unified"]["act_dr6_500MC"]["act_joint_1590_headline_murphy"]["murphy_rho_cross_0.0"]["beta_0.00deg"]
        ent["event_counts"]["num_non_converged"] = 400  # Keep k_cov95 = 476/500!

    def _m4_thm32_broken_chi2(d: Dict[str, object]) -> None:
        rows = d["priority_2_theorem_3_2_repair"]["codex_4channel_h1_nonlinear_counterexample"]["curve_evaluations"]
        rows[3]["profile_chi2"] = 1.5  # Break chi^2 == 0 at a = 1.0 deg!

    def _m5_cp_endpoint_plus_0p001(d: Dict[str, object]) -> None:
        ent = d["conditional_coverage_unified"]["act_dr6_500MC"]["act_joint_1590_headline_murphy"]["murphy_rho_cross_0.0"]["beta_0.00deg"]
        ent["cov95_cp95"][1] = float(ent["cov95_cp95"][1]) + 0.001

    def _m6_k95_below_k68(d: Dict[str, object]) -> None:
        ent = d["conditional_coverage_unified"]["act_dr6_500MC"]["act_joint_1590_headline_murphy"]["murphy_rho_cross_0.0"]["beta_0.00deg"]
        ent["k_cov95"] = int(ent["k_cov68"]) - 10
        ent["cov95"] = ent["k_cov95"] / 500.0
        lo, hi = clopper_pearson_95(ent["k_cov95"], 500)
        ent["cov95_cp95"] = [lo, hi]

    specs = [
        ("NC1_h3_noiseless_error_0p5deg", "Set H3 5 deg physical-PSD beta_rec=5.5, abs_err=0.5 deg", _m1_h3_err_0p5),
        ("NC2_h3_sneaky_40deg_stale_err", "Set H3 5 deg physical-PSD beta_rec=40.0 deg while keeping stored abs_err unchanged", _m2_h3_sneaky_40_stale_err),
        ("NC3_act_400_nonconv_476_covered", "Set ACT n=1590 (rho=0, b=0) num_non_converged=400 while keeping k_cov95=476/500", _m3_act_400_nonconv_476_cov),
        ("NC4_thm32_counterexample_broken_chi2", "Set Codex 4ch H1 counterexample profile_chi2=1.5 at a=1.0 deg", _m4_thm32_broken_chi2),
        ("NC5_cp_endpoint_plus_0p001", "Perturb ACT n=1590 95% Clopper-Pearson upper endpoint by +0.001", _m5_cp_endpoint_plus_0p001),
        ("NC6_k95_below_k68_self_consistent_cp", "Set ACT k_cov95 = k_cov68 - 10 with recomputed self-consistent CP interval", _m6_k95_below_k68),
    ]

    ctrl_res = {}
    n_passed = 0
    for cid, desc, mut_fn in specs:
        mut = copy.deepcopy(clean_data)
        mut_fn(mut)
        mv = evaluate_wave5_verdicts(mut)
        m_md = render_wave5_report(mut, dummy_sha)
        flipped_verdict = (mv["overall_wave5_verdict"] == "FAIL")
        flipped_md = ("**`FAIL`**" in m_md) and ("DETECTED GATE FAILURES" in m_md)
        ok = flipped_verdict and flipped_md
        if ok:
            n_passed += 1
        ctrl_res[cid] = {
            "description": desc,
            "mutated_overall_verdict": mv["overall_wave5_verdict"],
            "rendered_markdown_flipped_to_fail": flipped_md,
            "control_passed": ok,
            "first_failure_reason": mv["failure_reasons"][0] if mv["failure_reasons"] else "NONE",
        }
        assert ok, f"Negative control {cid} FAILED to flip rendered verdict!"

    print(f"\n[P3 | Negative Controls] ALL {n_passed}/{len(specs)} in-memory raw-array attacks flipped BOTH verdicts & rendered Markdown to FAIL!", flush=True)
    return {
        "n_controls": len(specs),
        "n_passed": n_passed,
        "all_controls_passed": bool(n_passed == len(specs)),
        "controls": ctrl_res,
    }


def check_banned_hype_words(md_text: str) -> None:
    hits = []
    for pat in BANNED_HYPE_PATTERNS:
        m = re.search(pat, md_text, flags=re.IGNORECASE)
        if m:
            hits.append(f"{pat} -> {m.group(0)!r}")
    assert not hits, f"Banned hype wording detected in report: {hits}"


def main() -> None:
    json_path = SEAT2_DIR / "wave5_closeout_results.json"
    rep_path = SEAT2_DIR / "wave5_closeout_report.md"

    if "--render-only" in sys.argv:
        raw_txt = json_path.read_text(encoding="utf-8")
        out = strict_json_loads(raw_txt)
        nc_check = run_in_memory_negative_controls(out)
        assert nc_check["all_controls_passed"]
        json_sha = sha256_file(json_path)
        md_txt = render_wave5_report(out, json_sha)
        check_banned_hype_words(md_txt)
        rep_path.write_text(md_txt, encoding="utf-8")
        rep_sha = sha256_file(rep_path)
        arch = verify_untouched_archive()
        print(f"Rendered Report from JSON: {rep_path} (SHA-256: {rep_sha})", flush=True)
        print(f"Source JSON SHA-256:       {json_sha}", flush=True)
        print(f"Archive preserved:         {arch['n_files_checked']}/14 ({arch['all_preserved']})", flush=True)
        return

    t0 = time.perf_counter()
    print("=== Wave 5 Final Surgical Closeout Engine (Seat N1-2: Codex Round-3 Priorities 1 & 2) ===", flush=True)

    # Pre-run archive snapshot verification
    arch_pre = verify_untouched_archive()
    print(f"[Archive Pre-Check] All {arch_pre['n_files_checked']}/14 wave1..wave4 artifacts verified intact.", flush=True)

    hp = w3.build_frozen_hillipop_real_dataset()
    act_bundle = prepare_act_bundle()

    # Priority 1: Unified 18/18 noiseless recovery certification
    p1_rec = run_priority1_unified_noiseless_certification(hp, act_bundle)

    # Priority 2: Complete two-part Theorem 3.2 repair & counterexamples
    p2_thm = run_priority2_theorem32_repair(hp)

    # Priority 1: Full unified MC coverage recalibration (8,000 HiLLiPoP + 5,000 ACT = 13,000 fits)
    psd_audit, hp_mc = run_wave5_hillipop_full_recalibration(hp, n_mc=500)
    act_mc, act_polish = run_wave5_act_coverage_and_selfref_disclosure(act_bundle, n_mc=500)
    lol_diag = run_wave5_lollipop_diagnostic()
    w45_delta = compute_wave4_vs_wave5_mc_delta(hp_mc)

    elapsed = time.perf_counter() - t0
    arch_post = verify_untouched_archive()

    out: Dict[str, object] = {
        "metadata": {
            "seat": "N1-2 (Blue Team Main Lead)",
            "wave": "Wave 5 Final Surgical Closeout (Codex Round-3 Priorities 1 & 2)",
            "codex_priorities_addressed": ["Priority 1 (Blocker #2 unified optimizer)", "Priority 2 (Blocker #4 Theorem 3.2 repair)", "Blocker #3 ACT self-ref disclosure"],
            "coverage_scope": "Conditional parametric coverage under a frozen estimated covariance model (covariance, c_mc, and p_eff held fixed).",
            "elapsed_seconds": round(elapsed, 3),
            "wave1_through_wave4_untouched": bool(arch_post["all_preserved"]),
        },
        "psd_sky_audit": psd_audit,
        "priority_1_unified_noiseless_recovery": p1_rec,
        "priority_2_theorem_3_2_repair": p2_thm,
        "conditional_coverage_unified": {
            "hillipop_repaired_psd_500MC": hp_mc,
            "act_dr6_500MC": act_mc,
        },
        "wave4_vs_wave5_mc_delta": w45_delta,
        "act_calibration_ranges": act_polish,
        "lollipop_wishart_diagnostic": lol_diag,
        "untouched_archive_verification": arch_post,
    }

    # Dynamic gate evaluation + 6 automated in-memory raw-array negative controls
    out["dynamic_gate_verdicts"] = evaluate_wave5_verdicts(out)
    out["in_memory_negative_controls"] = run_in_memory_negative_controls(out)

    # Strict RFC-8259 JSON serialization & strict reload verification (allow_nan=False, no duplicate keys)
    json_str = json.dumps(out, indent=2, allow_nan=False)
    strict_json_loads(json_str)
    json_path.write_text(json_str, encoding="utf-8")
    json_sha = sha256_file(json_path)

    # Render report 100% from JSON & verify zero banned hype words + deterministic re-render
    md_str = render_wave5_report(strict_json_loads(json_path.read_text(encoding="utf-8")), json_sha)
    check_banned_hype_words(md_str)
    rep_path.write_text(md_str, encoding="utf-8")
    rep_sha = sha256_file(rep_path)
    py_sha = sha256_file(Path(__file__).resolve())

    # Final post-write archive verification
    arch_final = verify_untouched_archive()
    assert arch_final["all_preserved"]

    print(f"\n=== Wave 5 Final Surgical Closeout COMPLETE in {elapsed:.2f}s ===", flush=True)
    print(f"Script SHA-256: {py_sha}  ({Path(__file__).name})", flush=True)
    print(f"JSON   SHA-256: {json_sha}  ({json_path.name})", flush=True)
    print(f"Report SHA-256: {rep_sha}  ({rep_path.name})", flush=True)
    print(f"Untouched wave1..wave4 files verified: {arch_final['n_files_checked']}/14 PASS", flush=True)


if __name__ == "__main__":
    main()
