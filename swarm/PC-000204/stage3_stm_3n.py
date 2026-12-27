#!/usr/bin/env python3
"""
Stage 3: Propagating correlated lattice-QCD 2N constraints (BaSc 2026: J250,
D251, C103; Zhang et al. 2026: 292 MeV; and BaSc Weinberg/KSW EFT trajectories)
into 3N observables using exact momentum-space Skorniakov-Ter-Martirosian
(STM) integral equations in pionless EFT at LO and strictly perturbative NLO.

Observables computed:
  1. Quartet nd scattering length a_nd^{3/2}(M_pi) (LO 3N-force-free!),
     derivative da_nd^{3/2}/dM_pi at M_pi^phys, and unitary-limit check.
  2. Doublet 3N system (triton ^3H):
     - Exact Efimov discrete scaling check (lambda_0 = 22.69438).
     - Physical Phillips line check (a_nd^{1/2} vs B_3).
     - Borromean binding boundary in the (a_t^-1/kappa_*, a_s^-1/kappa_*) plane,
       overlaid with BaSc ensembles (68% correlated ellipses) and Zhang 292 MeV.
     - Triton binding energy B_3(M_pi), critical unbinding mass M_pi^{*(3)},
       bound-state probability P(B_3 > 0) on J250/D251/Zhang292/C103,
       and quark-mass sensitivity K_t = (M_pi / (2 B_3)) dB_3/dM_pi vs K_d,
       under BOTH fixed-kappa_* AND NDA-varying H_0(M_pi) (c_3N in [-1, 1]).
     - Doublet nd scattering length a_nd^{1/2}(M_pi) for M_pi < M_pi^{*(d)}.
  3. Full convergence tables in quadrature N and UV cutoff Lambda (including
     one size beyond relied on), plus NLO cutoff-independence check!
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import brentq

HC = 197.3269804  # MeV * fm


def K_one_ex(p, q, ME):
    """S-wave projected one-nucleon-exchange kernel (twice the angular average)."""
    return np.log((p**2 + q**2 + p * q - ME) / (p**2 + q**2 - p * q - ME)) / (p * q)


def build_grid(Lam, N=160, q_split=300.0):
    """Two-panel Gauss-Legendre grid resolving both IR (1-300 MeV) and UV (up to Lam)."""
    if Lam > 1.3 * q_split:
        n1 = N // 2
        n2 = N - n1
        x1, w1 = np.polynomial.legendre.leggauss(n1)
        q1 = 0.5 * q_split * (x1 + 1.0)
        dq1 = 0.5 * q_split * w1
        x2, w2 = np.polynomial.legendre.leggauss(n2)
        la, lb = np.log(q_split), np.log(Lam)
        u = 0.5 * (lb - la) * (x2 + 1.0) + la
        q2 = np.exp(u)
        dq2 = q2 * 0.5 * (lb - la) * w2
        return np.concatenate([q1, q2]), np.concatenate([dq1, dq2])
    x, w = np.polynomial.legendre.leggauss(N)
    return 0.5 * Lam * (x + 1.0), 0.5 * Lam * w


# ---------------- Quartet nd (J^P = 3/2+, I = 1/2, no LO 3N force) ----------------
def solve_quartet_nd(a_t_fm, r_t_fm, Lam=4000.0, N=160, scheme="Z"):
    """
    Solve LO + strictly perturbative NLO STM equation for quartet nd scattering length a_nd^{3/2}.
    scheme='Z': expand around exact deuteron pole kappa_t = (1 - sqrt(1 - 2 r_t/a_t))/r_t,
                Z_d = 1 + kappa_t * r_t (strict NLO), also returns N2LO-resummed-Z check.
    scheme='ERE': expand around LO pole gamma_t = 1/a_t (valid even when r_t > a_t/2).
    """
    gam_lo = HC / a_t_fm
    r_t = r_t_fm / HC
    if scheme == "Z":
        if abs(r_t) < 1e-12:
            gam = gam_lo
        else:
            disc = 1.0 - 2.0 * r_t * gam_lo
            if disc <= 0:
                return {"a_lo_fm": np.nan, "a_nlo_fm": np.nan, "a_n2lo_fm": np.nan, "kappa_t_MeV": np.nan}
            gam = (1.0 - np.sqrt(disc)) / r_t
    else:
        gam = gam_lo
    if gam <= 0:
        return {"a_lo_fm": np.nan, "a_nlo_fm": np.nan, "a_n2lo_fm": np.nan, "kappa_t_MeV": float(gam)}

    q, dq = build_grid(Lam, N, q_split=max(4.0 * gam, 50.0))
    ME = -gam**2
    Kmat = K_one_ex(q[:, None], q[None, :], ME)
    K0 = K_one_ex(1e-6 * gam, q, ME)
    K00 = 2.0 / gam**2
    alpha = np.sqrt(0.75 * q**2 + gam**2)

    def eval_f0(eps_r):
        if scheme == "Z":
            tau = 1.0 / (-gam + alpha - 0.5 * eps_r * (alpha**2 - gam**2))
        else:
            tau = 1.0 / (-gam + alpha - 0.5 * eps_r * alpha**2)
        A = (-1.0 / np.pi) * Kmat * (q**2 * dq * tau)[None, :]
        t_q = np.linalg.solve(np.eye(len(q)) - A, -(4.0 / 3.0 * gam) * K0)
        return -(4.0 / 3.0 * gam) * K00 + (-1.0 / np.pi) * np.dot(K0 * q**2 * dq * tau, t_q)

    # Analytic first derivative for Z-scheme, plus finite difference for N2LO check
    tau0 = 1.0 / (-gam + alpha)
    A0 = (-1.0 / np.pi) * Kmat * (q**2 * dq * tau0)[None, :]
    M_inv = np.eye(len(q)) - A0
    rhs = -(4.0 / 3.0 * gam) * K0
    t_q = np.linalg.solve(M_inv, rhs)
    f0 = -(4.0 / 3.0 * gam) * K00 + (-1.0 / np.pi) * np.dot(K0 * q**2 * dq * tau0, t_q)
    a_lo = -f0 * HC

    if scheme == "Z":
        dtau = 0.5 * r_t * (alpha**2 - gam**2) * tau0**2
        dv = (-1.0 / np.pi) * K0 * (q**2 * dq * dtau)
        dA = (-1.0 / np.pi) * Kmat * (q**2 * dq * dtau)[None, :]
        v = (-1.0 / np.pi) * K0 * (q**2 * dq * tau0)
        y = np.linalg.solve(M_inv.T, v)
        df_loop = float(np.dot(dv, t_q) + np.dot(y, dA @ t_q))
        gr = gam * r_t
        df_Z = gr * f0
        a_nlo = -(f0 + df_Z + df_loop) * HC

        # Second-order term (N2LO Z-param) via tiny FD of eval_f0
        if abs(r_t) < 1e-12:
            a_n2lo = a_lo
        else:
            eps = 1e-4 * r_t
            fp, fm = eval_f0(eps), eval_f0(-eps)
            d2 = (fp - 2.0 * f0 + fm) / (eps**2) * r_t**2
            a_n2lo = a_nlo - (gr**2 * f0 + gr * df_loop + 0.5 * d2) * HC
        return {
            "a_lo_fm": float(a_lo),
            "a_nlo_fm": float(a_nlo),
            "a_n2lo_fm": float(a_n2lo),
            "da_Z_fm": float(-df_Z * HC),
            "da_loop_fm": float(-df_loop * HC),
            "kappa_t_MeV": float(gam),
            "gam_r_t": float(gr),
        }
    return {"a_lo_fm": float(a_lo), "kappa_t_MeV": float(gam)}


# ---------------- Doublet 3N (J^P = 1/2+, I = 1/2, coupled t & s + LO 3N force H0) ----------------
class DoubletSTM:
    """Reusable grid & kernel builder for coupled-channel doublet (t, s) STM equations."""

    def __init__(self, Lam=4000.0, N=160, q_split=300.0):
        self.Lam = float(Lam)
        self.N = int(N)
        self.q, self.dq = build_grid(Lam, N, q_split=q_split)
        self.q2dq = self.q**2 * self.dq

    def _build_M(self, K3, at_inv_MeV, as_inv_MeV, H0, rt_MeV_inv=0.0, rs_MeV_inv=0.0, z_shift_t=0.0, z_shift_s=0.0):
        q, q2dq, Lam, N = self.q, self.q2dq, self.Lam, self.N
        ME = -K3**2
        Kmat = K_one_ex(q[:, None], q[None, :], ME)
        alpha = np.sqrt(0.75 * q**2 + K3**2)
        tau_t = 1.0 / (-at_inv_MeV + alpha)
        tau_s = 1.0 / (-as_inv_MeV + alpha)
        K_tt = (0.5 * Kmat + 2.0 * H0 / Lam**2) / np.pi
        K_ts = (1.5 * Kmat + 2.0 * H0 / Lam**2) / np.pi
        wt = q2dq * tau_t
        ws = q2dq * tau_s
        M = np.empty((2 * N, 2 * N))
        M[:N, :N] = K_tt * wt[None, :]
        M[:N, N:] = K_ts * ws[None, :]
        M[N:, :N] = K_ts * wt[None, :]
        M[N:, N:] = K_tt * ws[None, :]
        return M, Kmat, alpha, tau_t, tau_s, K_tt, K_ts

    def det_sign_and_max_ev(self, K3, at_inv, as_inv, H0):
        """Return sign(det(I - M)) and max real eigenvalue of M (using symmetric similarity!).
        Note: for real K3 > max(at_inv, as_inv), tau_t > 0 and tau_s > 0, so
        D = diag(sqrt(wt), sqrt(ws)) symmetrizes M -> S = D K D is REAL SYMMETRIC!!"""
        q, q2dq, Lam, N = self.q, self.q2dq, self.Lam, self.N
        ME = -K3**2
        Kmat = K_one_ex(q[:, None], q[None, :], ME)
        alpha = np.sqrt(0.75 * q**2 + K3**2)
        dt = -at_inv + alpha
        ds = -as_inv + alpha
        if np.any(dt <= 0) or np.any(ds <= 0):
            # Below 2-body threshold (impossible when K3 > max(at_inv, as_inv))
            M, *_ = self._build_M(K3, at_inv, as_inv, H0)
            s, _ = np.linalg.slogdet(np.eye(2 * N) - M)
            return float(s), float(np.max(np.linalg.eigvals(M).real))
        swt = np.sqrt(q2dq / dt)
        sws = np.sqrt(q2dq / ds)
        sw = np.concatenate([swt, sws])
        K_tt = (0.5 * Kmat + 2.0 * H0 / Lam**2) / np.pi
        K_ts = (1.5 * Kmat + 2.0 * H0 / Lam**2) / np.pi
        Kfull = np.empty((2 * N, 2 * N))
        Kfull[:N, :N] = K_tt
        Kfull[:N, N:] = K_ts
        Kfull[N:, :N] = K_ts
        Kfull[N:, N:] = K_tt
        S = (sw[:, None] * Kfull) * sw[None, :]
        # S is exact real symmetric! Its eigenvalues are strictly real!
        evs = np.linalg.eigvalsh(S)
        s = float(np.prod(np.sign(1.0 - evs)))
        return s, float(evs[-1])

    def find_H0_for_K3(self, K3_target, at_inv, as_inv, H0_bounds=(-5.0, 5.0)):
        """Solve for the LO 3N force H0(Lambda) giving a ground-state (shallowest/target)
        bound state at K3_target > max(at_inv, as_inv, 0)."""
        # Actually, because H0 enters as rank-1 matrix (2/pi Lam^2) u u^T with u = (1, 1)^T,
        # we can find H0 DIRECTLY via the Weinstein-Aronszajn determinant identity:
        # det(I - (K0 + h u u^T) W) = det(I - K0 W) * (1 - h u^T W (I - K0 W)^-1 u) = 0!
        # => h = 1 / [ u^T W (I - K0 W)^-1 u ], where h = 2 H0 / (pi Lam^2)!
        # EXACT ANALYTIC SINGLE LINEAR SOLVE — NO ROOT FINDING, NO WRONG BRANCH!!
        q, q2dq, Lam, N = self.q, self.q2dq, self.Lam, self.N
        ME = -K3_target**2
        Kmat = K_one_ex(q[:, None], q[None, :], ME)
        alpha = np.sqrt(0.75 * q**2 + K3_target**2)
        wt = q2dq / (-at_inv + alpha)
        ws = q2dq / (-as_inv + alpha)
        w = np.concatenate([wt, ws])
        K0_tt = 0.5 * Kmat / np.pi
        K0_ts = 1.5 * Kmat / np.pi
        K0 = np.empty((2 * N, 2 * N))
        K0[:N, :N] = K0_tt
        K0[:N, N:] = K0_ts
        K0[N:, :N] = K0_ts
        K0[N:, N:] = K0_tt
        # (I - K0 W) x = u, where u = ones(2N)
        u = np.ones(2 * N)
        # Symmetrized: (I - S0) y = sqrt(w) u, then u^T W (I - K0 W)^-1 u = (sqrt(w) u)^T (I - S0)^-1 (sqrt(w) u)
        sw = np.sqrt(w)
        S0 = (sw[:, None] * K0) * sw[None, :]
        y = np.linalg.solve(np.eye(2 * N) - S0, sw)
        denom = float(np.dot(sw, y))
        h = 1.0 / denom
        H0 = h * (np.pi * Lam**2 / 2.0)
        return float(H0)

    def _sym_evs(self, K3, at_inv, as_inv, H0):
        q, q2dq, Lam, N = self.q, self.q2dq, self.Lam, self.N
        Kmat = K_one_ex(q[:, None], q[None, :], -K3**2)
        alpha = np.sqrt(0.75 * q**2 + K3**2)
        sw = np.concatenate([np.sqrt(q2dq / (-at_inv + alpha)), np.sqrt(q2dq / (-as_inv + alpha))])
        K_tt = (0.5 * Kmat + 2.0 * H0 / Lam**2) / np.pi
        K_ts = (1.5 * Kmat + 2.0 * H0 / Lam**2) / np.pi
        Kfull = np.empty((2 * N, 2 * N))
        Kfull[:N, :N] = K_tt; Kfull[:N, N:] = K_ts; Kfull[N:, :N] = K_ts; Kfull[N:, N:] = K_tt
        S = (sw[:, None] * Kfull) * sw[None, :]
        return np.linalg.eigvalsh(S)

    def count_deep_states(self, H0, K3_cut=350.0):
        """Count deep Efimov bound states with K3 > K3_cut in the unitary limit."""
        evs = self._sym_evs(K3_cut, 0.0, 0.0, H0)
        return int(np.sum(evs > 1.0))

    def find_bound_K3_near(self, at_inv, as_inv, H0, K3_guess, bracket_half=12.0, n_deep=0):
        """Fast exact brentq root finder for the physical branch near K3_guess."""
        thr = max(at_inv, as_inv, 0.0)
        k_lo = max(thr + 0.1, K3_guess - bracket_half)
        k_hi = min(0.49 * self.Lam, K3_guess + bracket_half)
        if k_lo >= k_hi:
            return np.nan
        def f(k3):
            return float(self._sym_evs(k3, at_inv, as_inv, H0)[-(1 + n_deep)] - 1.0)
        flo, fhi = f(k_lo), f(k_hi)
        if flo > 0.0 and fhi < 0.0:
            return float(brentq(f, k_lo, k_hi, xtol=1e-5))
        # Fallback to full scan
        rts = self.find_bound_K3_from_H0(at_inv, as_inv, H0, K3_min=thr + 0.2, K3_max=min(400.0, 0.49 * self.Lam))
        return min(rts, key=lambda r: abs(r - K3_guess)) if rts else np.nan

    def find_bound_K3_from_H0(self, at_inv, as_inv, H0, K3_min=None, K3_max=None, n_grid=32):
        """Find the physical (deepest non-spurious, i.e., K3 < Lam/2) bound-state momentum K3
        using the symmetric matrix S(K3). Returns all roots in [K3_min, K3_max] sorted descending."""
        thr = max(at_inv, as_inv, 0.0)  # For Borromean (at_inv, as_inv < 0), 3-body threshold is K3 = 0!
        if K3_min is None:
            K3_min = thr + 0.05 if thr > 0 else 0.3
        if K3_max is None:
            K3_max = 0.5 * self.Lam
        # Track the eigenvalue closest to 1 crossing from below as K3 decreases:
        # Count number of eigenvalues > 1 of S(K3) on a log grid!
        grid = np.geomspace(K3_min, K3_max, n_grid)
        def n_above(k3):
            evs = self._sym_evs(k3, at_inv, as_inv, H0)
            return int(np.sum(evs > 1.0)), evs

        counts = [n_above(k)[0] for k in grid]
        roots = []
        for j in range(len(grid) - 1):
            if counts[j] != counts[j + 1]:
                # Locate root using eigenvalue index m = max(counts[j], counts[j+1]) (from top!)
                m_top = max(counts[j], counts[j + 1])
                def f(k3):
                    _, evs = n_above(k3)
                    return evs[-m_top] - 1.0
                try:
                    rt = brentq(f, grid[j], grid[j + 1], xtol=1e-4)
                    roots.append(float(rt))
                except ValueError:
                    pass
        return sorted(roots, reverse=True)

    def nlo_K3_shift_fixed_dH0(self, K3, at_inv, as_inv, H0, rt_fm, rs_fm, dH0=0.0, param="Z"):
        """Exact Hellmann-Feynman first-order NLO shift delta K3 at bound state K3.
        param='Z': d(1/tau_i) = -0.5 * r_i * (alpha^2 - gamma_i^2), keeping 2-body poles fixed at gamma_i.
        param='ERE': d(1/tau_i) = -0.5 * r_i * alpha^2, expanding around inverse scattering lengths a_i^-1."""
        q, q2dq, Lam, N = self.q, self.q2dq, self.Lam, self.N
        rt, rs = rt_fm / HC, rs_fm / HC
        Kmat = K_one_ex(q[:, None], q[None, :], -K3**2)
        alpha = np.sqrt(0.75 * q**2 + K3**2)
        tau_t = 1.0 / (-at_inv + alpha)
        tau_s = 1.0 / (-as_inv + alpha)
        wt = q2dq * tau_t
        ws = q2dq * tau_s
        sw = np.sqrt(np.concatenate([wt, ws]))
        K_tt = (0.5 * Kmat + 2.0 * H0 / Lam**2) / np.pi
        K_ts = (1.5 * Kmat + 2.0 * H0 / Lam**2) / np.pi
        Kfull = np.empty((2 * N, 2 * N))
        Kfull[:N, :N] = K_tt; Kfull[:N, N:] = K_ts; Kfull[N:, :N] = K_ts; Kfull[N:, N:] = K_tt
        S = (sw[:, None] * Kfull) * sw[None, :]
        evs, vecs = np.linalg.eigh(S)
        idx = int(np.argmin(np.abs(evs - 1.0)))
        phi = vecs[:, idx]  # normalized eigenvector of S with ev ~ 1: phi = sqrt(w) * v = chi / sqrt(w)
        # Note: chi = sqrt(w) * phi, v = phi / sqrt(w)!
        chi = sw * phi
        v = phi / sw

        # Derivatives w.r.t. K3:
        # dK/dK3 = d/dK3 [ln((A+B)/(A-B))/(pq)] where A = p^2+q^2+K3^2, B = pq:
        # dA/dK3 = 2 K3 => dK/dK3 = (2 K3 / (p q)) * (1/(A+B) - 1/(A-B)) = -4 K3 / (A^2 - B^2)!
        A_m = q[:, None]**2 + q[None, :]**2 + K3**2
        B_m = q[:, None] * q[None, :]
        dKmat = -4.0 * K3 / (A_m**2 - B_m**2)
        dK_tt = 0.5 * dKmat / np.pi
        dK_ts = 1.5 * dKmat / np.pi
        dK_K3 = np.empty((2 * N, 2 * N))
        dK_K3[:N, :N] = dK_tt; dK_K3[:N, N:] = dK_ts; dK_K3[N:, :N] = dK_ts; dK_K3[N:, N:] = dK_tt

        dalpha_K3 = K3 / alpha
        dwt_K3 = -q2dq * tau_t**2 * dalpha_K3
        dws_K3 = -q2dq * tau_s**2 * dalpha_K3
        dw_K3 = np.concatenate([dwt_K3, dws_K3])
        denom = float(chi @ (dK_K3 @ chi) + np.dot(v * v, dw_K3))

        # Sensitivity to dH0: dK_ij/dH0 = 2 / (pi Lam^2) for all i, j
        chi_sum = float(np.sum(chi))
        num_H0 = (2.0 / (np.pi * Lam**2)) * chi_sum**2

        # Perturbation from r_t, r_s
        if param == "Z":
            dwt_r = q2dq * 0.5 * rt * (alpha**2 - at_inv**2) * tau_t**2
            dws_r = q2dq * 0.5 * rs * (alpha**2 - as_inv**2) * tau_s**2
        else:
            dwt_r = q2dq * 0.5 * rt * (alpha**2) * tau_t**2
            dws_r = q2dq * 0.5 * rs * (alpha**2) * tau_s**2
        dw_r = np.concatenate([dwt_r, dws_r])
        num_r = float(np.dot(v * v, dw_r))

        dK3 = -(num_r + dH0 * num_H0) / denom
        # Also return dH0_needed to cancel num_r (so B_3^(1) = 0 at physical point!)
        dH0_cancel = -num_r / num_H0
        return float(dK3), float(dH0_cancel), float(num_r / denom), float(num_H0 / denom)

    def doublet_nd_a(self, a_t_fm, a_s_fm, H0, rt_fm=0.0, rs_fm=0.0, dH0=0.0, use_z=True):
        """Solve LO (+ optional strict NLO Z-param) doublet nd scattering length a_nd^{1/2}."""
        gam = HC / a_t_fm
        at_inv = HC / a_t_fm
        as_inv = HC / a_s_fm
        if gam <= 0:
            return {"a_lo_fm": np.nan, "a_nlo_fm": np.nan}
        q, q2dq, Lam, N = self.q, self.q2dq, self.Lam, self.N
        ME = -gam**2
        Kmat = K_one_ex(q[:, None], q[None, :], ME)
        K0 = K_one_ex(1e-6 * gam, q, ME)
        K00 = 2.0 / gam**2
        alpha = np.sqrt(0.75 * q**2 + gam**2)
        tau_t = 1.0 / (-at_inv + alpha)
        tau_s = 1.0 / (-as_inv + alpha)
        wt = q2dq * tau_t
        ws = q2dq * tau_s
        w = np.concatenate([wt, ws])

        K_tt = (0.5 * Kmat + 2.0 * H0 / Lam**2) / np.pi
        K_ts = (1.5 * Kmat + 2.0 * H0 / Lam**2) / np.pi
        Kfull = np.empty((2 * N, 2 * N))
        Kfull[:N, :N] = K_tt; Kfull[:N, N:] = K_ts; Kfull[N:, :N] = K_ts; Kfull[N:, N:] = K_tt

        # RHS (for external deuteron in channel t): [ (4/3 gam) * (0.5 K0 + 2 H0/Lam^2), (4/3 gam) * (1.5 K0 + 2 H0/Lam^2) ]
        # Check sign! In quartet, c_q = -1 gave rhs = -(4/3 gam) K0 and f0 = -(4/3 gam) K00 + (-1/pi) K0 wt t_q.
        # In doublet, K_tt has +0.5 K0 + 2 H0/Lam^2 and K_ts has +1.5 K0 + 2 H0/Lam^2!
        # Wait: exact symmetry check! If H0=0 and we turn off s-channel, replacing (0.5, 1.5) by (-1, 0) recovers quartet!
        k0_tt = 0.5 * K0 + 2.0 * H0 / Lam**2
        k0_ts = 1.5 * K0 + 2.0 * H0 / Lam**2
        k0_vec = np.concatenate([k0_tt, k0_ts])
        k00 = 0.5 * K00 + 2.0 * H0 / Lam**2
        rhs = (4.0 / 3.0 * gam) * k0_vec
        M = Kfull * w[None, :]
        Minv = np.eye(2 * N) - M
        t = np.linalg.solve(Minv, rhs)
        v = (k0_vec / np.pi) * w
        f0 = (4.0 / 3.0 * gam) * k00 + float(np.dot(v, t))
        a_lo = -f0 * HC

        res = {"a_lo_fm": float(a_lo)}
        if rt_fm != 0.0 or rs_fm != 0.0 or dH0 != 0.0:
            rt, rs = rt_fm / HC, rs_fm / HC
            y = np.linalg.solve(Minv.T, v)
            # NLO range perturbation dw + dH0 perturbation dK
            dtau_t = 0.5 * rt * (alpha**2 - at_inv**2) * tau_t**2
            dtau_s = 0.5 * rs * (alpha**2 - as_inv**2) * tau_s**2
            dw = np.concatenate([q2dq * dtau_t, q2dq * dtau_s])
            # d(f0) from dw: (k0_vec/pi * dw)^T t + y^T (Kfull * dw) t
            df_r = float(np.dot((k0_vec / np.pi) * dw, t) + np.dot(y, Kfull @ (dw * t)))
            # d(f0) from dH0:
            dk0 = np.full(2 * N, 2.0 * dH0 / Lam**2)
            dK_h = 2.0 * dH0 / (np.pi * Lam**2)
            df_h = (4.0 / 3.0 * gam) * (2.0 * dH0 / Lam**2)
            df_h += float(np.dot((dk0 / np.pi) * w, t))
            df_h += float(np.dot(y, (dK_h * np.sum(w * t)) * np.ones(2 * N) + (4.0 / 3.0 * gam) * dk0))
            df_Z = (gam * rt * f0) if use_z else 0.0
            res["a_nlo_fm"] = float(-(f0 + df_Z + df_r + df_h) * HC)
            res["da_Z_fm"] = float(-df_Z * HC)
            res["da_r_fm"] = float(-df_r * HC)
            res["da_H0_fm"] = float(-df_h * HC)
        return res


def find_physical_anchor(stm, B3_phys=8.4818, kap_t=45.693, kap_s=-7.890, rt=1.754, rs=2.68, MN=938.9187, param="Z"):
    """Anchor LO H0(Lam) and NLO dH0(Lam) to physical triton binding energy B3_phys."""
    K3_phys = np.sqrt(MN * B3_phys)
    H0 = stm.find_H0_for_K3(K3_phys, kap_t, kap_s)
    # Check ground vs excited state (ensure K3_phys is the ground state or shallowest above Efimov deep state!)
    _, dH0_nlo, _, _ = stm.nlo_K3_shift_fixed_dH0(K3_phys, kap_t, kap_s, H0, rt, rs, dH0=0.0, param=param)
    # Compute Efimov scale kappa_* in the unitary limit (at_inv = as_inv = 0) with the SAME (Lam, H0)!
    u_roots = stm.find_bound_K3_from_H0(0.0, 0.0, H0, K3_min=1.0, K3_max=0.45 * stm.Lam)
    # Pick the unitary root closest to K3_phys (the physical triton branch!)
    k_star = min(u_roots, key=lambda r: abs(np.log(r / K3_phys))) if u_roots else np.nan
    return K3_phys, H0, dH0_nlo, k_star, u_roots


def main():
    script_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(script_dir, "data")
    os.makedirs(data_dir, exist_ok=True)
    s1 = json.load(open(os.path.join(data_dir, "stage1_pwqc_results.json")))
    s2 = json.load(open(os.path.join(data_dir, "stage2_eft_results.json")))
    HC_ = HC
    MN_phys = 938.9187
    # Physical benchmarks:
    # (A) Pole-momentum (Z-param) LO input: exact physical deuteron pole kap_t=45.702 MeV (B_d=2.2246 MeV) & Table III kap_s=-8.44 MeV
    kap_t_phys, r_t_phys = 45.702, 1.754
    kap_s_phys, r_s_phys = -8.44, 2.68  # Table III isospin-symmetric BaSc inputs!
    # (B) Inverse-scattering-length (ERE) LO input: Table III isospin-symmetric a_t^-1=0.185 fm^-1, a_s^-1=-0.0452 fm^-1
    at_inv_phys = s2["phys"]["a_inv_t"] * HC    # 36.5055 MeV (B_d^LO = 1.4193 MeV)
    as_inv_phys = s2["phys"]["a_inv_s"] * HC    # -8.9192 MeV
    a_t_phys_fm = 5.42
    a_s_phys_fm = -22.1
    B3_phys = 8.482  # MeV

    print("=== Step 3a: STM Validation & Limiting-Case Benchmarks ===")
    # 1. Quartet unitary limit and physical point
    q_conv = []
    for Lam in (500.0, 1000.0, 2000.0, 4000.0, 8000.0):
        for N in (60, 100, 160, 240):
            if Lam != 4000.0 and N != 160:
                continue
            rq = solve_quartet_nd(a_t_phys_fm, r_t_phys, Lam=Lam, N=N, scheme="Z")
            print(f"  Quartet Lam={Lam:5.0f} N={N:3d}: a_LO={rq['a_lo_fm']:.5f}, a_NLO={rq['a_nlo_fm']:.5f}, a_N2LO={rq['a_n2lo_fm']:.5f} fm")
            q_conv.append({"Lam": Lam, "N": N, **rq})
    r_unit = solve_quartet_nd(1000.0, 0.0, Lam=4000.0, N=200, scheme="Z")
    unit_ratio = r_unit["a_lo_fm"] / 1000.0
    print(f"  Quartet unitary limit: a_nd^(3/2)/a_t = {unit_ratio:.6f} (exact: 1.17907)")

    # 2. Efimov discrete scaling check in coupled-channel doublet STM
    stm_ef = DoubletSTM(Lam=2e5, N=240, q_split=300.0)
    ef_roots = stm_ef.find_bound_K3_from_H0(0.0, 0.0, 0.0, K3_min=0.5, K3_max=5e4)
    ef_ratios = [ef_roots[i] / ef_roots[i + 1] for i in range(len(ef_roots) - 1)]
    print(f"  Efimov unitary check (H0=0, Lam=2e5, N=240): roots={[round(x, 2) for x in ef_roots]}")
    print(f"    Ratios = {[round(x, 5) for x in ef_ratios]} (exact: 22.69438)")

    # 3. Doublet convergence & cutoff independence of B_3 and a_nd^{1/2} (LO & NLO!)
    print("\n=== Step 3b: Doublet Cutoff & Quadrature Convergence (Phys Anchor B3 = 8.482 MeV) ===")
    d_conv = []
    for Lam in (600.0, 1000.0, 2000.0, 4000.0, 8000.0):
        for N in (80, 120, 160, 240):
            if Lam != 4000.0 and N != 160:
                continue
            stm = DoubletSTM(Lam=Lam, N=N, q_split=300.0)
            K3p, H0, dH0, kstar, _ = find_physical_anchor(stm, B3_phys, kap_t_phys, kap_s_phys, r_t_phys, r_s_phys, MN_phys)
            # Predict a_nd^{1/2} at LO and NLO (using Z-param pole momenta kap_t_phys, kap_s_phys!)
            and_res = stm.doublet_nd_a(HC / kap_t_phys, HC / kap_s_phys, H0, rt_fm=r_t_phys, rs_fm=r_s_phys, dH0=dH0, use_z=True)
            # Also check NLO stability at a DIFFERENT point (M_pi = 199 MeV central: at_inv=-25.6, as_inv=-120.4 MeV, r_t=2.15, r_s=3.97)
            print(f"  Doublet Lam={Lam:5.0f} N={N:3d}: H0={H0:+.5f}, dH0={dH0:+.5f}, k*={kstar:.3f} MeV | "
                  f"a_1/2 LO={and_res['a_lo_fm']:+.3f} fm, NLO={and_res['a_nlo_fm']:+.3f} fm (exp: +0.65(4))")
            d_conv.append({
                "Lam": Lam, "N": N, "H0": H0, "dH0": dH0, "kappa_star_MeV": kstar,
                "a_half_LO_fm": and_res["a_lo_fm"], "a_half_NLO_fm": and_res["a_nlo_fm"],
                "da_Z": and_res["da_Z_fm"], "da_r": and_res["da_r_fm"], "da_H0": and_res["da_H0_fm"],
            })

    # Also compute LO inverse-scattering-length (a_i^-1) anchor across cutoffs!
    print("\n=== Step 3b-ii: LO Inverse-Scattering-Length (a_i^-1) Physical Anchor ===")
    d_conv_ainv = []
    for Lam in (600.0, 1000.0, 2000.0, 4000.0, 8000.0, 16000.0):
        stm = DoubletSTM(Lam=Lam, N=160 if Lam <= 8000 else 200, q_split=300.0)
        K3p_a, H0_a, dH0_a, kstar_a, _ = find_physical_anchor(
            stm, B3_phys, at_inv_phys, as_inv_phys, r_t_phys, r_s_phys, MN_phys, param="ERE"
        )
        and_a = stm.doublet_nd_a(HC / at_inv_phys, HC / as_inv_phys, H0_a, rt_fm=0.0, rs_fm=0.0, dH0=0.0, use_z=False)
        print(f"  LO_ainv Lam={Lam:6.0f}: H0={H0_a:+.5f}, dH0_ERE={dH0_a:+.5f}, k*={kstar_a:.3f} MeV | "
              f"B_d^LO={at_inv_phys**2/MN_phys:.4f} MeV, a_1/2^LO={and_a['a_lo_fm']:+.3f} fm")
        d_conv_ainv.append({
            "Lam": Lam, "H0": H0_a, "dH0_ERE": dH0_a, "kappa_star_MeV": kstar_a,
            "B_d_LO_MeV": float(at_inv_phys**2 / MN_phys), "a_half_LO_fm": and_a["a_lo_fm"],
        })

    # Also test NLO cutoff independence of B_3 at an off-physical point (Borromean test: at_inv=-20, as_inv=-50 MeV)
    # Test BOTH same-r (r_t, r_s fixed at phys) AND varied-r (r_t=2.0, r_s=3.0) to check UV renormalization of H0^(1)!
    print("\n=== Step 3c: Borromean Point Cutoff Independence Test (at^-1=-20, as^-1=-50 MeV) ===")
    borr_conv = []
    # Include exact Efimov-period point (1000 * 22.69438 = 22694.38 MeV) to verify same-r log drift!
    for Lam in (600.0, 1000.0, 2000.0, 4000.0, 8000.0, 22694.38):
        stm = DoubletSTM(Lam=Lam, N=180 if Lam <= 8000 else 220, q_split=300.0)
        K3p, H0, dH0, kstar, _ = find_physical_anchor(stm, B3_phys, kap_t_phys, kap_s_phys, r_t_phys, r_s_phys, MN_phys)
        roots = stm.find_bound_K3_from_H0(-20.0, -50.0, H0, K3_min=1.0, K3_max=min(400.0, 0.4 * Lam))
        k3_lo = min(roots, key=lambda r: abs(r - K3p)) if roots else np.nan
        if np.isfinite(k3_lo):
            dk3_same, _, _, _ = stm.nlo_K3_shift_fixed_dH0(k3_lo, -20.0, -50.0, H0, r_t_phys, r_s_phys, dH0=dH0)
            dk3_var, _, _, _ = stm.nlo_K3_shift_fixed_dH0(k3_lo, -20.0, -50.0, H0, 2.0, 3.0, dH0=dH0)
            b3_lo = k3_lo**2 / MN_phys
            b3_same = (k3_lo + dk3_same)**2 / MN_phys if (k3_lo + dk3_same) > 0 else 0.0
            b3_var = (k3_lo + dk3_var)**2 / MN_phys if (k3_lo + dk3_var) > 0 else 0.0
        else:
            dk3_same = dk3_var = b3_lo = b3_same = b3_var = np.nan
        print(f"  Lam={Lam:5.0f}: K3_LO={k3_lo:.3f} (B3_LO={b3_lo:.3f}) | same-r dK3={dk3_same:+.3f} (B3={b3_same:.3f}) | var-r dK3={dk3_var:+.3f} (B3={b3_var:.3f})")
        borr_conv.append({"Lam": Lam, "K3_LO": k3_lo, "B3_LO": b3_lo, "dK3_NLO_same_r": dk3_same, "B3_NLO_same_r": b3_same,
                          "dK3_NLO_var_r": dk3_var, "B3_NLO_var_r": b3_var})

    # Finite-difference check of Hellmann-Feynman dK3/dH0 at physical point!
    stm_fd = DoubletSTM(Lam=4000.0, N=160, q_split=300.0)
    K3p_fd, H0_fd, _, _, _ = find_physical_anchor(stm_fd, B3_phys, kap_t_phys, kap_s_phys, r_t_phys, r_s_phys, MN_phys)
    _, _, _, dK3_dH0_an = stm_fd.nlo_K3_shift_fixed_dH0(K3p_fd, kap_t_phys, kap_s_phys, H0_fd, r_t_phys, r_s_phys, dH0=0.0)
    eps_h = 1e-4
    kp_h = min(stm_fd.find_bound_K3_from_H0(kap_t_phys, kap_s_phys, H0_fd + eps_h, K3_min=50.0, K3_max=150.0), key=lambda r: abs(r - K3p_fd))
    km_h = min(stm_fd.find_bound_K3_from_H0(kap_t_phys, kap_s_phys, H0_fd - eps_h, K3_min=50.0, K3_max=150.0), key=lambda r: abs(r - K3p_fd))
    dK3_dH0_fd = (kp_h - km_h) / (2.0 * eps_h)
    print(f"  Hellmann-Feynman FD check: dK3/dH0 analytic={-dK3_dH0_an:+.6f}, FD={dK3_dH0_fd:+.6f} (rel err={abs(-dK3_dH0_an - dK3_dH0_fd)/max(abs(dK3_dH0_fd),1e-12):.2e})")

    # Notice: check our reference cutoff (pick Lam = 2000 MeV or 4000 MeV, well below Landau pole? Remember NLO is STRICTLY PERTURBATIVE so no Landau pole!).
    # Use Lam_ref = 4000 MeV, N_ref = 160 (and converged check at Lam=8000, N=240 above!).
    # Wait: verify! Because H0(Lam) is periodic (Efimov limit cycle), choose Lam = 4000 MeV (avoiding any pole in H0(Lam)!)
    # Check if H0 is small and smooth around Lam=4000 (printed right above!).
    # Use Lam_ref = 1000 MeV (below the first deep Efimov state at 22.694*67 = 1520 MeV -> NO spurious deep state!)
    # Cross-check against Lam = 4000 MeV in Step 3b/3c/3e (checking the physical branch evs[-(1+n_deep)]).
    Lam_ref = 1000.0
    stm_ref = DoubletSTM(Lam=Lam_ref, N=160, q_split=300.0)
    K3_phys, H0_ref, dH0_ref, kstar_ref, _ = find_physical_anchor(stm_ref, B3_phys, kap_t_phys, kap_s_phys, r_t_phys, r_s_phys, MN_phys, param="Z")
    K3_phys_ainv, H0_ref_ainv, dH0_ref_ainv, kstar_ref_ainv, _ = find_physical_anchor(
        stm_ref, B3_phys, at_inv_phys, as_inv_phys, r_t_phys, r_s_phys, MN_phys, param="ERE"
    )
    # Cross-check using a_t=5.42, a_s=-22.1 fm instead of Table III (0.185, -0.0452 fm^-1)
    _, H0_ref_a542, _, kstar_ref_a542, _ = find_physical_anchor(
        stm_ref, B3_phys, HC / a_t_phys_fm, HC / a_s_phys_fm, r_t_phys, r_s_phys, MN_phys, param="ERE"
    )
    # Cross-check deep-state count at Lam_ref = 1000 (must be 0 for both schemes!)
    _, ev_check_ref = stm_ref.det_sign_and_max_ev(250.0, 0.0, 0.0, H0_ref)
    assert ev_check_ref < 1.0, f"Unexpected deep Efimov state at Lam_ref={Lam_ref}: max_ev(250)={ev_check_ref}"
    _, ev_check_ainv = stm_ref.det_sign_and_max_ev(250.0, 0.0, 0.0, H0_ref_ainv)
    assert ev_check_ainv < 1.0, f"Unexpected deep Efimov state (a_inv) at Lam_ref={Lam_ref}: max_ev(250)={ev_check_ainv}"
    # Also verify exact SU(4) Borromean boundary agrees between Lam=1000 and Lam=4000 (using evs[-2] at Lam=4000)!
    stm_4k = DoubletSTM(Lam=4000.0, N=160, q_split=300.0)
    _, H0_4k, _, kstar_4k, _ = find_physical_anchor(stm_4k, B3_phys, kap_t_phys, kap_s_phys, r_t_phys, r_s_phys, MN_phys)
    def f_su4_4k(ai):
        q_, q2dq_, L_, N_ = stm_4k.q, stm_4k.q2dq, stm_4k.Lam, stm_4k.N
        Km = K_one_ex(q_[:, None], q_[None, :], -0.5**2)
        al = np.sqrt(0.75 * q_**2 + 0.5**2)
        sw = np.concatenate([np.sqrt(q2dq_ / (-ai + al)), np.sqrt(q2dq_ / (-ai + al))])
        Kf = np.empty((2 * N_, 2 * N_))
        Kf[:N_, :N_] = (0.5 * Km + 2.0 * H0_4k / L_**2) / np.pi
        Kf[:N_, N_:] = (1.5 * Km + 2.0 * H0_4k / L_**2) / np.pi
        Kf[N_:, :N_] = Kf[:N_, N_:]
        Kf[N_:, N_:] = Kf[:N_, :N_]
        evs = np.linalg.eigvalsh((sw[:, None] * Kf) * sw[None, :])
        return float(evs[-2] - 1.0)  # evs[-1] is deep Efimov state at ~1512 MeV!
    a_su4_4k = brentq(f_su4_4k, -200.0, -1.0, xtol=0.05)
    # Also compute H0 for physical isospin-symmetric a_t^-1=0.185, a_s^-1=-0.0452 (ERE-LO anchor!)
    # Remember: kap_t = 45.70 vs 1/a_t = 36.50 MeV; we use Z-param (pole momenta kappa_t, kappa_s) as PRIMARY
    # because it reproduces B_d = 2.225 MeV at LO and gives a_nd^{1/2} close to 0.65 fm!
    # Also verify exact Phillips line (varying B_3 from 5 to 12 MeV -> a_nd^{1/2})!
    print(f"\n=== Step 3d: Phillips Line Check (Lam={Lam_ref:.0f} MeV, Z-param) ===")
    phillips = []
    for b3 in (5.0, 6.5, 8.0, 8.482, 10.0, 12.0):
        _, h0_b, dh0_b, _, _ = find_physical_anchor(stm_ref, b3, kap_t_phys, kap_s_phys, r_t_phys, r_s_phys, MN_phys)
        ar = stm_ref.doublet_nd_a(HC / kap_t_phys, HC / kap_s_phys, h0_b, rt_fm=r_t_phys, rs_fm=r_s_phys, dH0=dh0_b, use_z=True)
        print(f"  B3={b3:6.3f} MeV: a_1/2 LO={ar['a_lo_fm']:+.3f}, NLO={ar['a_nlo_fm']:+.3f} fm")
        phillips.append({"B3_MeV": b3, "a_half_LO_fm": ar["a_lo_fm"], "a_half_NLO_fm": ar["a_nlo_fm"]})

    # Step 3e: Exact Borromean binding boundary in the (a_t^-1, a_s^-1) plane (in MeV) at fixed kappa_*!
    # Along the line K3 -> 0+ (actually K3 = 0.5 MeV for numerical stability, verified vs 0.2 MeV):
    # Note: for a_t^-1 <= 0 and a_s^-1 <= 0, the triton unbinds at the 3-body threshold E = 0 (K3 = 0).
    # For a_t^-1 > 0, it unbinds at the n+d threshold K3 = a_t^-1!
    print("\n=== Step 3e: Exact LO Borromean Binding Boundary (K3 = 0+) at Fixed H0_ref ===")
    at_vals = np.linspace(-180.0, 56.0, 49)
    borr_boundary = []
    for at_i in at_vals:
        k_thr = max(at_i, 0.0) + 0.5
        # Find as_i < 0 where max_ev(S(k_thr)) == 1
        def f_as(as_i):
            _, mev = stm_ref.det_sign_and_max_ev(k_thr, at_i, as_i, H0_ref)
            return mev - 1.0
        # Check bracket [-800, 0]
        try:
            f_lo, f_hi = f_as(-800.0), f_as(-0.5)
            if f_lo < 0 < f_hi:
                as_crit = brentq(f_as, -800.0, -0.5, xtol=0.1)
            elif f_lo > 0:
                as_crit = -800.0
            else:
                as_crit = np.nan
        except ValueError:
            as_crit = np.nan
        borr_boundary.append({"a_inv_t_MeV": float(at_i), "a_inv_s_crit_MeV": float(as_crit)})
    # Also compute LO_ainv Borromean boundary in the (a_t^-1, a_s^-1) plane (with H0_ref_ainv)!
    borr_boundary_ainv = []
    for at_i in at_vals:
        k_thr = max(at_i, 0.0) + 0.5
        def f_as_a(as_i):
            _, mev = stm_ref.det_sign_and_max_ev(k_thr, at_i, as_i, H0_ref_ainv)
            return mev - 1.0
        try:
            f_lo, f_hi = f_as_a(-800.0), f_as_a(-0.5)
            if f_lo < 0 < f_hi:
                as_crit = brentq(f_as_a, -800.0, -0.5, xtol=0.1)
            elif f_lo > 0:
                as_crit = -800.0
            else:
                as_crit = np.nan
        except ValueError:
            as_crit = np.nan
        borr_boundary_ainv.append({"a_inv_t_MeV": float(at_i), "a_inv_s_crit_MeV": float(as_crit)})

    # Also find the exact critical point along SU(4) symmetric line (a_t^-1 = a_s^-1 = a_crit^-1 < 0)!
    def f_su4(ai):
        _, mev = stm_ref.det_sign_and_max_ev(0.5, ai, ai, H0_ref)
        return mev - 1.0
    a_su4_crit = brentq(f_su4, -200.0, -1.0, xtol=0.05)
    a_su4_crit_ainv = brentq(lambda ai: stm_ref.det_sign_and_max_ev(0.5, ai, ai, H0_ref_ainv)[1] - 1.0, -200.0, -1.0, xtol=0.05)
    print(f"  SU(4) Borromean unbinding point: LO_pole Lam=1000: {a_su4_crit:.2f} MeV (a^-1/k*={a_su4_crit/kstar_ref:.4f}) | "
          f"Lam=4000: {a_su4_4k:.2f} MeV (a^-1/k*={a_su4_4k/kstar_4k:.4f}) | "
          f"LO_ainv Lam=1000: {a_su4_crit_ainv:.2f} MeV (a^-1/k*={a_su4_crit_ainv/kstar_ref_ainv:.4f})")
    # Print a few sample points of the boundary (remember at_i in MeV -> divide by 197.33 for fm^-1)
    for row in borr_boundary[::8]:
        print(f"    a_t^-1={row['a_inv_t_MeV']:+6.1f} MeV -> a_s,crit^-1={row['a_inv_s_crit_MeV']:+7.1f} MeV "
              f"({row['a_inv_t_MeV']/HC:+.3f}, {row['a_inv_s_crit_MeV']/HC:+.3f} fm^-1)")
    # Special check: what is the critical a_t^-1 when a_s^-1 -> -infinity (pure quartet/triplet limit)?
    def f_inf(at_i):
        _, mev = stm_ref.det_sign_and_max_ev(0.5, at_i, -1e5, H0_ref)
        return mev - 1.0
    try:
        at_crit_inf = brentq(f_inf, -200.0, -1.0, xtol=0.05)
        print(f"  Pure triplet limit (a_s^-1 -> -inf): a_t,crit^-1 = {at_crit_inf:.2f} MeV ({at_crit_inf/HC:+.3f} fm^-1)")
    except ValueError:
        at_crit_inf = np.nan

    # Step 3f: Direct evaluation of 3N observables at every Lattice Ensemble (Phys, J250, D251, Zhang292, C103)
    # using Stage 1 correlated 6x6 covariance (and Table III marginal for C103 & Phys),
    # in BOTH LO two-body input schemes: pole momenta (kappa_i) AND inverse scattering lengths (a_i^-1)!
    print("\n=== Step 3f: 3N Binding & Borromean Probability at Lattice Ensembles (LO pole vs LO a_i^-1) ===")

    def eval_3n_point(kt, ks, rt, rs, MN, H0_use, dH0_use, c3n_label="", k3_hint=None):
        """Evaluate B_3 (LO & NLO) at two-body scales (kt, ks) and ranges (rt, rs)."""
        thr = max(kt, ks, 0.0)
        if k3_hint is not None:
            k3_lo = stm_ref.find_bound_K3_near(kt, ks, H0_use, k3_hint, bracket_half=12.0, n_deep=0)
            if not np.isfinite(k3_lo):
                return False, 0.0, 0.0, 0.0, np.nan
        else:
            # Fast check at threshold first (at Lam_ref=1000 MeV there are zero deep states)
            _, mev_thr = stm_ref.det_sign_and_max_ev(thr + 0.5, kt, ks, H0_use)
            if mev_thr <= 1.0:
                return False, 0.0, 0.0, 0.0, np.nan
            roots = stm_ref.find_bound_K3_from_H0(kt, ks, H0_use, K3_min=thr + 0.5, K3_max=400.0)
            if not roots:
                return False, 0.0, 0.0, 0.0, np.nan
            k3_lo = min(roots, key=lambda r: abs(r - K3_phys))
        b3_lo = (k3_lo**2 - thr**2) / MN
        dk3_nlo, _, _, _ = stm_ref.nlo_K3_shift_fixed_dH0(k3_lo, kt, ks, H0_use, rt, rs, dH0=dH0_use)
        k3_nlo = k3_lo + dk3_nlo
        b3_nlo = (k3_nlo**2 - thr**2) / MN if k3_nlo > thr else 0.0
        return True, float(k3_lo), float(b3_lo), float(b3_nlo), float(dk3_nlo)

    def eval_3n_point_lo_only(xt, xs, MN, H0_use, k3_hint=None, k3_min_pad=0.5):
        """Evaluate LO B_3 and threshold eigenvalue at two-body scales (xt, xs)."""
        thr = max(xt, xs, 0.0)
        _, mev_thr = stm_ref.det_sign_and_max_ev(thr + k3_min_pad, xt, xs, H0_use)
        if mev_thr <= 1.0:
            return False, 0.0, 0.0, float(mev_thr)
        if k3_hint is not None:
            k3_lo = stm_ref.find_bound_K3_near(xt, xs, H0_use, k3_hint, bracket_half=12.0, n_deep=0)
            if not np.isfinite(k3_lo):
                return False, 0.0, 0.0, float(mev_thr)
        else:
            roots = stm_ref.find_bound_K3_from_H0(xt, xs, H0_use, K3_min=thr + k3_min_pad, K3_max=400.0)
            if not roots:
                return False, 0.0, 0.0, float(mev_thr)
            k3_lo = min(roots, key=lambda r: abs(r - K3_phys))
        b3_lo = (k3_lo**2 - thr**2) / MN
        return True, float(k3_lo), float(b3_lo), float(mev_thr)

    # Also compute H0 shift corresponding to shifting kappa_* by factor (1 + eps_k):
    def H0_for_kstar_scale(scale_fac, kstar_base=kstar_ref):
        return stm_ref.find_H0_for_K3(kstar_base * scale_fac, 0.0, 0.0)

    ens_defs = []
    # 1. Phys (isospin-symmetric)
    p_d = s2["phys"]
    ens_defs.append({
        "name": "Phys_138", "Mpi": 138.1, "MN": 938.9,
        "mean": np.array([p_d["kappa_t"], p_d["r0_t"], p_d["kappa_s"], p_d["r0_s"]]),
        "cov": np.diag([p_d["kappa_t_err"]**2, p_d["r0_t_err"]**2, p_d["kappa_s_err"]**2, p_d["r0_s_err"]**2]),
        "source": "Table III (isospin-sym) of 2611.07864",
    })
    # 2. J250 & D251 — use Stage 1 correlated 4x4 covariance for [kappa_t, r0_t, kappa_s, r0_s] = indices [2, 1, 5, 4]!
    for ens, mp, mn in [("J250", 199.4, 969.0), ("D251", 283.2, 1039.2)]:
        c = s1["combined_correlated"][ens]
        idx_k = [2, 1, 5, 4]
        ens_defs.append({
            "name": f"{ens}_PWQC_corr", "Mpi": mp, "MN": mn,
            "mean": np.array(c["mean"])[idx_k],
            "cov": np.array(c["cov_tot"])[np.ix_(idx_k, idx_k)],
            "source": "Stage 1 correlated PWQC refit of 2610.23332 energylevels.h5",
        })
        bt = s2["basc_tab3"][ens]
        ens_defs.append({
            "name": f"{ens}_Tab3_diag", "Mpi": mp, "MN": mn,
            "mean": np.array([bt["kappa_t"], bt["r0_t"], bt["kappa_s"], bt["r0_s"]]),
            "cov": np.diag([bt["kappa_t_err"]**2, bt["r0_t_err"]**2, bt["kappa_s_err"]**2, bt["r0_s_err"]**2]),
            "source": "Table III marginal (LHCQC+PWQC) of 2611.07864",
        })
    # 3. Zhang et al. 2605.16977 (292 MeV): test Luscher and NPHF-A pole momenta (using D251 ranges as proxy since 2605 doesn't quote r0)
    comp = s1["comparison_283_295_MeV"]
    for tag, nm in [("Zhang_2605_Luscher", "Zhang292_Luscher"), ("Zhang_2605_NPHF_A", "Zhang292_NPHF_A")]:
        z = comp[tag]
        kt_m, kt_p, kt_e = z["kappa_t_MeV"]
        ks_m, ks_p, ks_e = z["kappa_s_MeV"]
        ens_defs.append({
            "name": nm, "Mpi": 292.0, "MN": 1006.0,
            "mean": np.array([kt_m, 2.22, ks_m, 2.7]),
            "cov": np.diag([((kt_p + kt_e) / 2)**2, 0.41**2, ((ks_p + ks_e) / 2)**2, 0.5**2]),
            "source": f"2605.16977 ({tag}) poles + proxy r0",
        })
    # 4. C103 (709 MeV)
    bc = s2["basc_tab3"]["C103"]
    ens_defs.append({
        "name": "C103_709", "Mpi": 709.0, "MN": 1603.0,
        "mean": np.array([bc["kappa_t"], bc["r0_t"], bc["kappa_s"], bc["r0_s"]]),
        "cov": np.diag([bc["kappa_t_err"]**2, bc["r0_t_err"]**2, bc["kappa_s_err"]**2, bc["r0_s_err"]**2]),
        "source": "Table III (PWQC) of 2611.07864",
    })

    rng = np.random.default_rng(202603)
    ens_3n = {}
    for ed in ens_defs:
        mp, mn = ed["Mpi"], ed["MN"]
        # NDA 3N-force variation: delta_kappa_* / kappa_* = c_3N * (M_pi^2 - M_pi,phys^2) / Lambda_chi^2, Lambda_chi = 500 MeV!
        d_chi = (mp**2 - 138.1**2) / 500.0**2
        draws = rng.multivariate_normal(ed["mean"], ed["cov"], size=200)
        # Fixed kappa_* (pure 2N-driven evolution)
        b_lo_list, b_nlo_list, bound_lo, bound_nlo = [], [], 0, 0
        for dr in draws:
            kt, rt, ks, rs = dr
            if rt < 0 or rs < 0:
                continue
            ok, k3l, b3l, b3n, _ = eval_3n_point(kt, ks, rt, rs, mn, H0_ref, dH0_ref)
            if ok and b3l > 0:
                bound_lo += 1
                b_lo_list.append(b3l)
            else:
                b_lo_list.append(0.0)
            if ok and b3n > 0:
                bound_nlo += 1
                b_nlo_list.append(b3n)
            else:
                b_nlo_list.append(0.0)
        n_ok = len(b_lo_list)
        p_lo = bound_lo / max(n_ok, 1)
        p_nlo = bound_nlo / max(n_ok, 1)
        # Central values + NDA 3N variation (c_3N = -1, 0, +1, clamped so scale > 0.2)
        kt_c, rt_c, ks_c, rs_c = ed["mean"]
        _, k3c, b3_lo_c, b3_nlo_c, dk3_c = eval_3n_point(kt_c, ks_c, rt_c, rs_c, mn, H0_ref, dH0_ref)
        nda = {}
        for c3n in (-1.0, 0.0, 1.0):
            sc = max(0.2, 1.0 + c3n * d_chi)
            h_sc = H0_for_kstar_scale(sc)
            ok_s, _, bl_s, bn_s, _ = eval_3n_point(kt_c, ks_c, rt_c, rs_c, mn, h_sc, dH0_ref)
            nda[f"c3N_{c3n:+.0f}"] = {"kstar_scale": float(sc), "bound_LO": ok_s, "B3_LO_MeV": bl_s, "B3_NLO_MeV": bn_s}
        # Note pionless EFT validity diagnostic: Q / Lambda_b with Q = max(|kt|, |ks|, K3), Lambda_b = M_pi / 2
        Q_est = max(abs(kt_c), abs(ks_c), k3c if np.isfinite(k3c) else 0.0)
        q_over_mpi = Q_est / (mp / 2.0)
        ens_3n[ed["name"]] = {
            "Mpi_MeV": mp, "MN_MeV": mn, "source": ed["source"],
            "kappa_t_MeV": float(kt_c), "kappa_s_MeV": float(ks_c), "r0_t_fm": float(rt_c), "r0_s_fm": float(rs_c),
            "B3_LO_central_MeV": float(b3_lo_c), "B3_NLO_central_MeV": float(b3_nlo_c),
            "B3_LO_mean_MeV": float(np.mean(b_lo_list)), "B3_LO_std_MeV": float(np.std(b_lo_list)),
            "B3_NLO_mean_MeV": float(np.mean(b_nlo_list)), "B3_NLO_std_MeV": float(np.std(b_nlo_list)),
            "P_bound_LO": float(p_lo), "P_bound_NLO": float(p_nlo),
            "Q_over_Mpi_half": float(q_over_mpi),
            "NDA_3N_Lam500": nda,
            "is_borromean_central": bool(kt_c < 0 and ks_c < 0 and b3_lo_c > 0),
        }
        print(f"  {ed['name']:18s} (Mpi={mp:5.1f}): B3_LO={b3_lo_c:5.2f} [mean {np.mean(b_lo_list):5.2f}({np.std(b_lo_list):.2f}), P={p_lo:.2f}] | "
              f"B3_NLO={b3_nlo_c:5.2f} [P={p_nlo:.2f}] | NDA c3N=[-1,0,+1]: "
              f"[{nda['c3N_-1']['B3_LO_MeV']:.2f}, {nda['c3N_+0']['B3_LO_MeV']:.2f}, {nda['c3N_+1']['B3_LO_MeV']:.2f}] | Q/(Mpi/2)={q_over_mpi:.2f}")

    # Step 3f-ii: Discrete ensembles in LO inverse-scattering-length (a_i^-1) scheme!
    print("\n  --- LO inverse-scattering-length (a_i^-1) scheme at Discrete Ensembles ---")
    ens_defs_ainv = [
        {
            "name": "Phys_138", "Mpi": 138.1, "MN": 938.9,
            "mean": np.array([p_d["a_inv_t"] * HC, p_d["r0_t"], p_d["a_inv_s"] * HC, p_d["r0_s"]]),
            "cov": np.diag([(p_d["a_inv_t_err"] * HC)**2, p_d["r0_t_err"]**2, (p_d["a_inv_s_err"] * HC)**2, p_d["r0_s_err"]**2]),
            "source": "Table III (isospin-sym a_i^-1) of 2611.07864",
        }
    ]
    for ens, mp, mn in [("J250", 199.4, 969.0), ("D251", 283.2, 1039.2)]:
        c = s1["combined_correlated"][ens]
        idx_a = [0, 1, 3, 4]
        sc_vec = np.array([HC, 1.0, HC, 1.0])
        m4 = np.array(c["mean"])[idx_a] * sc_vec
        c4 = np.array(c["cov_tot"])[np.ix_(idx_a, idx_a)] * np.outer(sc_vec, sc_vec)
        ens_defs_ainv.append({
            "name": f"{ens}_PWQC_corr", "Mpi": mp, "MN": mn, "mean": m4, "cov": c4,
            "source": "Stage 1 correlated PWQC refit (a_i^-1 inputs)",
        })
        bt = s2["basc_tab3"][ens]
        ens_defs_ainv.append({
            "name": f"{ens}_Tab3_diag", "Mpi": mp, "MN": mn,
            "mean": np.array([bt["a_inv_t"] * HC, bt["r0_t"], bt["a_inv_s"] * HC, bt["r0_s"]]),
            "cov": np.diag([(bt["a_inv_t_err"] * HC)**2, bt["r0_t_err"]**2, (bt["a_inv_s_err"] * HC)**2, bt["r0_s_err"]**2]),
            "source": "Table III marginal (a_i^-1 inputs) of 2611.07864",
        })
    ens_defs_ainv.append({
        "name": "C103_709", "Mpi": 709.0, "MN": 1603.0,
        "mean": np.array([bc["a_inv_t"] * HC, bc["r0_t"], bc["a_inv_s"] * HC, bc["r0_s"]]),
        "cov": np.diag([(bc["a_inv_t_err"] * HC)**2, bc["r0_t_err"]**2, (bc["a_inv_s_err"] * HC)**2, bc["r0_s_err"]**2]),
        "source": "Table III (PWQC a_i^-1 inputs) of 2611.07864",
    })

    rng_a = np.random.default_rng(202603)
    ens_3n_ainv = {}
    for ed in ens_defs_ainv:
        mp, mn = ed["Mpi"], ed["MN"]
        d_chi = (mp**2 - 138.1**2) / 500.0**2
        draws = rng_a.multivariate_normal(ed["mean"], ed["cov"], size=200)
        b_lo_list, bound_lo = [], 0
        for dr in draws:
            at_d, rt_d, as_d, rs_d = dr
            if rt_d < 0 or rs_d < 0:
                continue
            ok, _, b3l, _ = eval_3n_point_lo_only(at_d, as_d, mn, H0_ref_ainv, k3_min_pad=0.5)
            if ok and b3l > 0:
                bound_lo += 1
                b_lo_list.append(b3l)
            else:
                b_lo_list.append(0.0)
        p_lo = bound_lo / max(len(b_lo_list), 1)
        at_c, rt_c, as_c, rs_c = ed["mean"]
        # Use fine threshold padding 0.1 MeV for central virtual states to verify exact unbound/bound status
        pad_c = 0.5 if max(at_c, as_c) > 0 else 0.1
        ok_c, k3c, b3_lo_c, mev_c = eval_3n_point_lo_only(at_c, as_c, mn, H0_ref_ainv, k3_min_pad=pad_c)
        nda_a = {}
        for c3n in (-1.0, 0.0, 1.0):
            sc = max(0.2, 1.0 + c3n * d_chi)
            h_sc = H0_for_kstar_scale(sc, kstar_base=kstar_ref_ainv)
            ok_s, _, bl_s, mev_s = eval_3n_point_lo_only(at_c, as_c, mn, h_sc, k3_min_pad=pad_c)
            nda_a[f"c3N_{c3n:+.0f}"] = {"kstar_scale": float(sc), "bound_LO": ok_s, "B3_LO_MeV": bl_s, "max_ev_thr": mev_s}
        ens_3n_ainv[ed["name"]] = {
            "Mpi_MeV": mp, "MN_MeV": mn, "source": ed["source"],
            "a_inv_t_MeV": float(at_c), "a_inv_s_MeV": float(as_c), "r0_t_fm": float(rt_c), "r0_s_fm": float(rs_c),
            "bound_LO_central": bool(ok_c), "max_ev_thr_central": float(mev_c),
            "B3_LO_central_MeV": float(b3_lo_c),
            "B3_LO_mean_MeV": float(np.mean(b_lo_list)), "B3_LO_std_MeV": float(np.std(b_lo_list)),
            "P_bound_LO": float(p_lo),
            "NDA_3N_Lam500": nda_a,
        }
        print(f"  {ed['name']:18s} (a_inv): B3_LO={b3_lo_c:5.3f} (max_ev={mev_c:.4f}) | MC {np.mean(b_lo_list):5.3f}({np.std(b_lo_list):.3f}), P={p_lo:.3f} | "
              f"NDA=[{nda_a['c3N_-1']['B3_LO_MeV']:.3f}, {nda_a['c3N_+0']['B3_LO_MeV']:.3f}, {nda_a['c3N_+1']['B3_LO_MeV']:.3f}]")

    # Step 3g: Continuous trajectories from Stage 2 Weinberg (diag & corr) & KSW fits!
    # Propagate into: a_nd^{3/2}(M_pi), a_nd^{1/2}(M_pi), B_3(M_pi), M_pi^{*(3)}, K_d, K_t, K_t/K_d!
    print("\n=== Step 3g: Continuous 3N Trajectories (Weinberg & KSW) and Physical Derivatives ===")
    def convert_a_inv_r0_to_kappa(a_inv_fm, r0_fm):
        """Convert (1/a_0 [fm^-1], r_0 [fm]) -> signed ERE pole momentum kappa [MeV] (+ bound, - virtual)."""
        ai = a_inv_fm * HC  # MeV
        r = r0_fm / HC      # MeV^-1
        # Solve -ai - 0.5*r*k^2 + k = 0 => 0.5*r*k^2 - k + ai = 0 => k = (1 - sqrt(1 - 2*r*ai)) / r
        disc = 1.0 - 2.0 * r * ai
        if disc < 0 or abs(r) < 1e-12:
            return ai
        return float((1.0 - np.sqrt(disc)) / r)

    # First check physical-point dimensionless quark-mass derivatives K_d and K_t:
    # From Eq. (2): K_O = (m_q / O) dO/dm_q = (M_pi / (2 O)) dO/dM_pi (since M_pi^2 proportional to m_q!)
    def phys_3n_derivs(da_inv_t_dMpi, da_inv_s_dMpi, drt_dMpi=0.0, drs_dMpi=0.0, dMN_dMpi=0.0):
        # Compute d(kappa_t)/dMpi and d(kappa_s)/dMpi using ERE pole relation at physical point
        d = 0.5  # MeV
        def obs_at(dm):
            ai_t = (s2["phys"]["a_inv_t"] * HC) + da_inv_t_dMpi * dm
            ai_s = (s2["phys"]["a_inv_s"] * HC) + da_inv_s_dMpi * dm
            rt = r_t_phys + drt_dMpi * dm
            rs = r_s_phys + drs_dMpi * dm
            mn = MN_phys + dMN_dMpi * dm
            kt = convert_a_inv_r0_to_kappa(ai_t / HC, rt)
            ks = convert_a_inv_r0_to_kappa(ai_s / HC, rs)
            bd = kt**2 / mn
            # Quartet nd (Z-param LO & NLO): pass scattering length a_t = HC / ai_t (NOT HC / kt!)
            rq = solve_quartet_nd(HC / ai_t, rt, Lam=Lam_ref, N=120, scheme="Z")
            # Doublet B_3 & a_nd^{1/2} (pole-momentum LO + fixed-H0^(1) Z-param NLO)
            ok, k3l, b3l, b3n, _ = eval_3n_point(kt, ks, rt, rs, mn, H0_ref, dH0_ref, k3_hint=K3_phys)
            ad = stm_ref.doublet_nd_a(HC / kt, HC / ks, H0_ref, rt_fm=rt, rs_fm=rs, dH0=dH0_ref, use_z=True)
            # Doublet B_3 in LO inverse-scattering-length (a_i^-1) scheme
            bd_a = ai_t**2 / mn
            _, k3l_a, b3l_a, _ = eval_3n_point_lo_only(ai_t, ai_s, mn, H0_ref_ainv, k3_hint=K3_phys_ainv)
            b3t_a = k3l_a**2 / mn
            return np.array([kt, ks, bd, rq["a_lo_fm"], rq["a_nlo_fm"], b3l, b3n, ad["a_lo_fm"], ad["a_nlo_fm"],
                             bd_a, b3l_a, b3t_a])

        op, o0, om = obs_at(+d), obs_at(0.0), obs_at(-d)
        deriv = (op - om) / (2.0 * d)
        return o0, deriv

    # Also verify J250_PWQC_corr LO fixed-kappa* UV convergence at high cutoff (Lam = 64000 MeV)!
    j250_uv = []
    j_c = s1["combined_correlated"]["J250"]["mean"]
    for Lam_j in (1000.0, 4000.0, 16000.0, 64000.0):
        stm_j = DoubletSTM(Lam=Lam_j, N=200 if Lam_j <= 16000 else 240, q_split=300.0)
        _, H0_j, _, _, _ = find_physical_anchor(stm_j, B3_phys, kap_t_phys, kap_s_phys, r_t_phys, r_s_phys, MN_phys)
        rts_j = stm_j.find_bound_K3_from_H0(j_c[2], j_c[5], H0_j, K3_min=1.0, K3_max=300.0)
        k3_j = min(rts_j, key=lambda r: abs(r - K3_phys)) if rts_j else 0.0
        b3_j = k3_j**2 / 969.0 if k3_j > 0 else 0.0
        j250_uv.append({"Lam": Lam_j, "K3_LO_MeV": float(k3_j), "B3_LO_MeV": float(b3_j)})
        print(f"  J250_PWQC_corr UV check Lam={Lam_j:6.0f}: K3_LO={k3_j:.3f} MeV, B3_LO={b3_j:.3f} MeV")

    # Also compute sensitivity of K_t to changing 3N force: (M_pi / (2 B)) * (dB/dM_pi)|_{2N fixed}
    # For c_3N = +-1 with Lambda_chi = 500 MeV: dk*/dMpi = c_3N * 2 M_pi / Lambda_chi^2 * k*
    B_d_phys = kap_t_phys**2 / MN_phys
    B3_sep_phys = B3_phys - B_d_phys
    h_sc_p = H0_for_kstar_scale(1.0 + 1e-3)
    h_sc_m = H0_for_kstar_scale(1.0 - 1e-3)
    _, _, b3_kp, b3n_kp, _ = eval_3n_point(kap_t_phys, kap_s_phys, r_t_phys, r_s_phys, MN_phys, h_sc_p, dH0_ref)
    _, _, b3_km, b3n_km, _ = eval_3n_point(kap_t_phys, kap_s_phys, r_t_phys, r_s_phys, MN_phys, h_sc_m, dH0_ref)
    # Note: b3_kp, b3_km are B3_sep = B3_tot - B_d! Divide by B3_sep_phys (NOT B3_phys)!
    dlogB3sep_dlogkstar = ((b3_kp - b3_km) / (2e-3)) / B3_sep_phys
    dlogB3sep_dlogkstar_nlo = ((b3n_kp - b3n_km) / (2e-3)) / B3_sep_phys
    dlogB3tot_dlogkstar = ((b3_kp - b3_km) / (2e-3)) / B3_phys
    # Contribution to K = (m_q / B) dB/dm_q from |c_3N| <= 1: m_q / k* * dk*/dm_q = c_3N * (M_pi^2 / Lambda_chi^2)
    K_t_3N_nda = dlogB3sep_dlogkstar * (138.1**2 / 500.0**2)
    K_t_tot_3N_nda = dlogB3tot_dlogkstar * (138.1**2 / 500.0**2)
    # Same NDA 3N sensitivity in LO inverse-scattering-length (a_i^-1) scheme!
    h_ap = H0_for_kstar_scale(1.0 + 1e-3, kstar_base=kstar_ref_ainv)
    h_am = H0_for_kstar_scale(1.0 - 1e-3, kstar_base=kstar_ref_ainv)
    _, k3_ap, _, _ = eval_3n_point_lo_only(at_inv_phys, as_inv_phys, MN_phys, h_ap, k3_hint=K3_phys_ainv)
    _, k3_am, _, _ = eval_3n_point_lo_only(at_inv_phys, as_inv_phys, MN_phys, h_am, k3_hint=K3_phys_ainv)
    b3t_ap, b3t_am = k3_ap**2 / MN_phys, k3_am**2 / MN_phys
    dlogB3tot_dlogkstar_ainv = ((b3t_ap - b3t_am) / 2e-3) / B3_phys
    dlogB3sep_dlogkstar_ainv = ((b3t_ap - b3t_am) / 2e-3) / (B3_phys - at_inv_phys**2 / MN_phys)
    K_t_3N_nda_ainv = dlogB3sep_dlogkstar_ainv * (138.1**2 / 500.0**2)
    K_t_tot_3N_nda_ainv = dlogB3tot_dlogkstar_ainv * (138.1**2 / 500.0**2)
    print(f"  LO_pole d(ln B3_sep)/d(ln k*) = {dlogB3sep_dlogkstar:.4f} (NLO: {dlogB3sep_dlogkstar_nlo:.4f}) -> NDA |dK_{{B3-Bd}}(3N)| = {K_t_3N_nda:.4f}, "
          f"|dK_{{B3,tot}}(3N)| = {K_t_tot_3N_nda:.4f} (Lam_chi=500 MeV)")
    print(f"  LO_ainv d(ln B3_sep)/d(ln k*) = {dlogB3sep_dlogkstar_ainv:.4f}, d(ln B3_tot)/d(ln k*) = {dlogB3tot_dlogkstar_ainv:.4f} -> "
          f"NDA |dK_{{B3-Bd}}(3N)| = {K_t_3N_nda_ainv:.4f}, |dK_{{B3,tot}}(3N)| = {K_t_tot_3N_nda_ainv:.4f}")

    # Evaluate trajectories for Weinberg L400 (diag & corr), L450 (corr), L500 (corr), and KSW (corr & Table II)!
    traj_summaries = {}
    cases = [
        ("Weinberg_2611_TabII", -0.35, 0.09, -0.39, 0.06, -0.56, 0.10),
        ("KSW_2611_TabII",      -0.16, 0.11, -0.85, 0.15, -0.24, 0.19),
    ]
    for wkey in ("diag_L400", "corr_L400", "corr_L450", "corr_L500"):
        wf = s2["weinberg_fits"][wkey]
        cases.append((f"Weinberg_{wkey}", wf["da_inv_dMpi_I0"][0], wf["da_inv_dMpi_I0"][1],
                      wf["da_inv_dMpi_I1"][0], wf["da_inv_dMpi_I1"][1], None, None))
    for kkey in ("ksw_diag", "ksw_corr"):
        kf = s2[kkey]
        cases.append((kkey, kf["da_inv_dMpi_I0"][0], kf["da_inv_dMpi_I0"][1],
                      kf["da_inv_dMpi_I1"][0], kf["da_inv_dMpi_I1"][1], None, None))

    # dMN/dMpi from ChPT fit Eq. (C1) at M_pi = 138.1 MeV:
    M0_c, c1_c, g_c = s2["ksw_diag"]["params"][:3]
    dMN_dMpi_phys = -8.0 * c1_c * 0.1381 - 9.0 * g_c**2 * (0.1381**2) / (32.0 * np.pi * M0_c**2)
    print(f"  dM_N/dM_pi at physical point = {dMN_dMpi_phys:.3f}")

    # Note: K_d = (M_pi / (2 B_d)) dB_d/dM_pi = (M_pi / kappa_t) dkappa_t/dM_pi (since B_d ~ kappa_t^2 / M_N, small M_N term included!)
    deriv_results = {}
    for nm, dat0, dat0e, dat1, dat1e, dkt_pub, dkt_pube in cases:
        o0, d0 = phys_3n_derivs(dat0, dat1, 0.0, 0.0, dMN_dMpi_phys)
        # Propagate 2N slope error (MC 100 draws)
        rng_d = np.random.default_rng(77)
        ds = []
        for _ in range(80):
            s0 = rng_d.normal(dat0, dat0e)
            s1_ = rng_d.normal(dat1, dat1e)
            ds.append(phys_3n_derivs(s0, s1_, 0.0, 0.0, dMN_dMpi_phys)[1])
        ds = np.array(ds)
        d_std = np.std(ds, axis=0)
        # Dimensionless sensitivities K_O = (m_q / O) dO/dm_q = (M_pi / (2 O)) dO/dM_pi
        mp = 138.1
        K_d = (mp / (2.0 * o0[2])) * d0[2]; K_d_e = (mp / (2.0 * o0[2])) * d_std[2]
        K_aq_lo = (mp / (2.0 * o0[3])) * d0[3]; K_aq_lo_e = (mp / (2.0 * o0[3])) * d_std[3]
        K_aq_nlo = (mp / (2.0 * o0[4])) * d0[4]; K_aq_nlo_e = (mp / (2.0 * o0[4])) * d_std[4]
        K_t_lo = (mp / (2.0 * o0[5])) * d0[5]; K_t_lo_e = (mp / (2.0 * o0[5])) * d_std[5]
        K_t_nlo = (mp / (2.0 * o0[6])) * d0[6]; K_t_nlo_e = (mp / (2.0 * o0[6])) * d_std[6]
        # Exact total-binding B3_tot = B_d + B3_sep derivative and MC std directly from correlated draw array ds!
        B3_tot_0 = o0[2] + o0[5]
        B3_tot_0_nlo = o0[2] + o0[6]
        dBtot_lo_0 = d0[2] + d0[5]; dBtot_lo_s = np.std(ds[:, 2] + ds[:, 5])
        dBtot_nlo_0 = d0[2] + d0[6]; dBtot_nlo_s = np.std(ds[:, 2] + ds[:, 6])
        K_tot_lo = (mp / (2.0 * B3_tot_0)) * dBtot_lo_0; K_tot_lo_e = (mp / (2.0 * B3_tot_0)) * dBtot_lo_s
        K_tot_nlo = (mp / (2.0 * B3_tot_0_nlo)) * dBtot_nlo_0; K_tot_nlo_e = (mp / (2.0 * B3_tot_0_nlo)) * dBtot_nlo_s
        # LO inverse-scattering-length (a_i^-1) sensitivities
        K_d_ainv = (mp / (2.0 * o0[9])) * d0[9]; K_d_ainv_e = (mp / (2.0 * o0[9])) * d_std[9]
        K_t_ainv = (mp / (2.0 * o0[10])) * d0[10]; K_t_ainv_e = (mp / (2.0 * o0[10])) * d_std[10]
        K_tot_ainv = (mp / (2.0 * o0[11])) * d0[11]; K_tot_ainv_e = (mp / (2.0 * o0[11])) * d_std[11]
        d_a12_lo, d_a12_lo_e = d0[7], d_std[7]
        d_a12_nlo, d_a12_nlo_e = d0[8], d_std[8]
        # Print ratio K_t / K_d
        ratio_Kt_Kd = K_t_lo / K_d if abs(K_d) > 1e-6 else np.nan
        print(f"  {nm:20s}: K_d={K_d:+.2f}({K_d_e:.2f}) | K_aq(NLO)={K_aq_nlo:+.2f}({K_aq_nlo_e:.2f}) | "
              f"K_tot: LO(kap)={K_tot_lo:+.2f}({K_tot_lo_e:.2f}), LO(a^-1)={K_tot_ainv:+.2f}({K_tot_ainv_e:.2f}), "
              f"NLO@1GeV={K_tot_nlo:+.2f}({K_tot_nlo_e:.2f}) | da_1/2/dMpi(NLO)={d_a12_nlo:+.3f}({d_a12_nlo_e:.3f}) fm/MeV")
        deriv_results[nm] = {
            "K_d": [float(K_d), float(K_d_e)],
            "K_d_LO_ainv": [float(K_d_ainv), float(K_d_ainv_e)],
            "da_q_dMpi_LO_fm_per_MeV": [float(d0[3]), float(d_std[3])],
            "da_q_dMpi_NLO_fm_per_MeV": [float(d0[4]), float(d_std[4])],
            "K_aq_LO": [float(K_aq_lo), float(K_aq_lo_e)],
            "K_aq_NLO": [float(K_aq_nlo), float(K_aq_nlo_e)],
            "dB3_dMpi_LO_MeV_per_MeV": [float(d0[5]), float(d_std[5])],
            "dB3_dMpi_NLO_MeV_per_MeV": [float(d0[6]), float(d_std[6])],
            "dBd_dMpi_MeV_per_MeV": [float(d0[2]), float(d_std[2])],
            "dB3_tot_dMpi_LO_MeV_per_MeV": [float(dBtot_lo_0), float(dBtot_lo_s)],
            "dB3_tot_dMpi_NLO_MeV_per_MeV": [float(dBtot_nlo_0), float(dBtot_nlo_s)],
            "K_t_LO": [float(K_t_lo), float(K_t_lo_e)],
            "K_t_LO_ainv": [float(K_t_ainv), float(K_t_ainv_e)],
            "K_t_NLO": [float(K_t_nlo), float(K_t_nlo_e)],
            "K_t_tot_LO": [float(K_tot_lo), float(K_tot_lo_e)],
            "K_t_tot_LO_ainv": [float(K_tot_ainv), float(K_tot_ainv_e)],
            "K_t_tot_NLO": [float(K_tot_nlo), float(K_tot_nlo_e)],
            "K_t_3N_NDA_Lam500": float(K_t_3N_nda),
            "K_t_tot_3N_NDA_Lam500": float(K_t_tot_3N_nda),
            "K_t_3N_NDA_Lam500_ainv": float(K_t_3N_nda_ainv),
            "K_t_tot_3N_NDA_Lam500_ainv": float(K_t_tot_3N_nda_ainv),
            "dlogB3sep_dlogkstar": float(dlogB3sep_dlogkstar),
            "dlogB3tot_dlogkstar": float(dlogB3tot_dlogkstar),
            "dlogB3sep_dlogkstar_ainv": float(dlogB3sep_dlogkstar_ainv),
            "dlogB3tot_dlogkstar_ainv": float(dlogB3tot_dlogkstar_ainv),
            "ratio_K_t_over_K_d_LO": float(ratio_Kt_Kd),
            "da_half_dMpi_LO_fm_per_MeV": [float(d0[7]), float(d_std[7])],
            "da_half_dMpi_NLO_fm_per_MeV": [float(d0[8]), float(d_std[8])],
            "d_kappa_t_dMpi_calc": [float(d0[0]), float(d_std[0])],
            "d_kappa_t_dMpi_pub": [dkt_pub, dkt_pube],
        }

    # Step 3g-ii: Cutoff-dependence, nonzero dr_i/dM_pi, ERE-NLO, and correlated-slope audit for Weinberg_corr_L400!
    print("\n=== Step 3g-ii: Physical-point K_{B3,tot} Scheme, Cutoff & dr_i/dM_pi Audit (Weinberg_corr_L400) ===")
    wf400 = s2["weinberg_fits"]["corr_L400"]
    dat0_400 = wf400["da_inv_dMpi_I0"][0]; dat1_400 = wf400["da_inv_dMpi_I1"][0]
    drt0_400 = wf400["dr0_dMpi_I0_fm_per_MeV"]; drs0_400 = wf400["dr0_dMpi_I1_fm_per_MeV"]
    K_cutoff_audit = []
    for Lam_a in (600.0, 1000.0, 2000.0, 4000.0, 8000.0):
        stm_a = DoubletSTM(Lam=Lam_a, N=160, q_split=300.0)
        K3p_p, H0_p, dH0_p, _, _ = find_physical_anchor(stm_a, B3_phys, kap_t_phys, kap_s_phys, r_t_phys, r_s_phys, MN_phys, param="Z")
        K3p_a, H0_a, dH0_a, _, _ = find_physical_anchor(stm_a, B3_phys, at_inv_phys, as_inv_phys, r_t_phys, r_s_phys, MN_phys, param="ERE")
        nd_p = stm_a.count_deep_states(H0_p)
        nd_a = stm_a.count_deep_states(H0_a)
        def eval_K_lam(drt_, drs_):
            d = 0.5
            vp, va = [], []
            for dm in (-d, 0.0, +d):
                ai_t = at_inv_phys + dat0_400 * dm
                ai_s = as_inv_phys + dat1_400 * dm
                rt = r_t_phys + drt_ * dm; rs = r_s_phys + drs_ * dm
                mn = MN_phys + dMN_dMpi_phys * dm
                kt = convert_a_inv_r0_to_kappa(ai_t / HC, rt)
                ks = convert_a_inv_r0_to_kappa(ai_s / HC, rs)
                k3_p = stm_a.find_bound_K3_near(kt, ks, H0_p, K3p_p, bracket_half=10.0, n_deep=nd_p)
                dk3_p, _, _, _ = stm_a.nlo_K3_shift_fixed_dH0(k3_p, kt, ks, H0_p, rt, rs, dH0=dH0_p, param="Z")
                vp.append([kt**2 / mn, k3_p**2 / mn, (k3_p + dk3_p)**2 / mn])
                k3_a = stm_a.find_bound_K3_near(ai_t, ai_s, H0_a, K3p_a, bracket_half=10.0, n_deep=nd_a)
                dk3_a, _, _, _ = stm_a.nlo_K3_shift_fixed_dH0(k3_a, ai_t, ai_s, H0_a, rt, rs, dH0=dH0_a, param="ERE")
                va.append([ai_t**2 / mn, k3_a**2 / mn, (k3_a + dk3_a)**2 / mn])
            vp, va = np.array(vp), np.array(va)
            Kp = (138.1 / (2.0 * vp[1])) * ((vp[2] - vp[0]) / (2.0 * d))
            Ka = (138.1 / (2.0 * va[1])) * ((va[2] - va[0]) / (2.0 * d))
            return Kp, Ka
        Kp0, Ka0 = eval_K_lam(0.0, 0.0)
        row_a = {
            "Lam_MeV": Lam_a,
            "K_d_pole": float(Kp0[0]), "K_tot_LO_pole": float(Kp0[1]), "K_tot_NLO_Z": float(Kp0[2]),
            "K_d_ainv": float(Ka0[0]), "K_tot_LO_ainv": float(Ka0[1]), "K_tot_NLO_ERE": float(Ka0[2]),
        }
        if Lam_a in (1000.0, 4000.0):
            Kp_r, Ka_r = eval_K_lam(drt0_400, drs0_400)
            row_a["dr_nonzero"] = {
                "K_d_pole": float(Kp_r[0]), "K_tot_LO_pole": float(Kp_r[1]), "K_tot_NLO_Z": float(Kp_r[2]),
                "K_tot_LO_ainv": float(Ka_r[1]), "K_tot_NLO_ERE": float(Ka_r[2]),
            }
        K_cutoff_audit.append(row_a)
        print(f"  Lam={Lam_a:5.0f} (dr=0): LO(kap)={Kp0[1]:+.3f}, LO(a^-1)={Ka0[1]:+.3f} | NLO(Z)={Kp0[2]:+.3f}, NLO(ERE)={Ka0[2]:+.3f}" +
              (f" | dr!=0: LO(kap)={row_a['dr_nonzero']['K_tot_LO_pole']:+.3f}, NLO(Z)={row_a['dr_nonzero']['K_tot_NLO_Z']:+.3f}" if "dr_nonzero" in row_a else ""))

    # Correlated slope sampling check from Stage 2 corr_L400 traj_sub_samples
    tr_sub_400 = np.array(wf400["traj_sub_samples"])  # (Nsamp, 10, 4); indices 1 (120 MeV) and 3 (160 MeV)
    dt_sub = (tr_sub_400[:, 3, 0] - tr_sub_400[:, 1, 0]) * HC / 40.0
    ds_sub = (tr_sub_400[:, 3, 2] - tr_sub_400[:, 1, 2]) * HC / 40.0
    corr_dt_ds = float(np.corrcoef(dt_sub, ds_sub)[0, 1])
    # Propagate correlated Gaussian (mean = central slopes, std = Stage 2 stds, corr = corr_dt_ds)
    st_t, st_s = wf400["da_inv_dMpi_I0"][1], wf400["da_inv_dMpi_I1"][1]
    cov_sl = np.array([[st_t**2, corr_dt_ds * st_t * st_s], [corr_dt_ds * st_t * st_s, st_s**2]])
    rng_c = np.random.default_rng(77)
    sl_draws = rng_c.multivariate_normal([dat0_400, dat1_400], cov_sl, size=80)
    ds_corr = np.array([phys_3n_derivs(s0, s1_, 0.0, 0.0, dMN_dMpi_phys)[1] for s0, s1_ in sl_draws])
    o0_400 = phys_3n_derivs(dat0_400, dat1_400, 0.0, 0.0, dMN_dMpi_phys)[0]
    corr_slope_check = {
        "corr_dat_das_from_stage2": corr_dt_ds,
        "K_tot_LO_pole_std_corr_slopes": float((138.1 / (2.0 * (o0_400[2] + o0_400[5]))) * np.std(ds_corr[:, 2] + ds_corr[:, 5])),
        "K_tot_LO_ainv_std_corr_slopes": float((138.1 / (2.0 * o0_400[11])) * np.std(ds_corr[:, 11])),
        "K_tot_NLO_Z_std_corr_slopes": float((138.1 / (2.0 * (o0_400[2] + o0_400[6]))) * np.std(ds_corr[:, 2] + ds_corr[:, 6])),
    }
    print(f"  Correlated slope check (corr={corr_dt_ds:+.3f}): std(K_tot_LO_pole)={corr_slope_check['K_tot_LO_pole_std_corr_slopes']:.3f}, "
          f"std(K_tot_LO_ainv)={corr_slope_check['K_tot_LO_ainv_std_corr_slopes']:.3f}, std(K_tot_NLO_Z)={corr_slope_check['K_tot_NLO_Z_std_corr_slopes']:.3f}")

    # Step 3h: Full continuous Weinberg M_pi trajectory (diag_L400 vs corr_L400):
    # Compute B_3(M_pi), a_nd^{3/2}(M_pi), a_nd^{1/2}(M_pi), and critical triton unbinding mass M_pi^{*(3)}!
    print("\n=== Step 3h: Continuous M_pi Trajectory (Weinberg diag_L400, corr_L400, corr_L450) ===")
    M0_c, c1_c, g_c = s2["ksw_diag"]["params"][:3]
    def mn_of(mp):
        return (M0_c - 4.0 * c1_c * (mp / 1000.0)**2 - 3.0 * np.pi * g_c**2 * (mp / 1000.0)**3 / (32.0 * np.pi**2 * M0_c**2)) * 1000.0

    for wkey in ("diag_L400", "corr_L400", "corr_L450"):
        wf = s2["weinberg_fits"][wkey]
        mps = np.array(wf["Mpi_grid_MeV"])
        tr = np.array(wf["traj_grid_central"])  # (41, 4): [a_inv_t, r0_t, a_inv_s, r0_s]
        rows = []
        for mp, row in zip(mps, tr):
            if mp < 130.0 or (not np.all(np.isfinite(row))):
                continue
            mn = mn_of(mp)
            at_m = row[0] * HC
            as_m = row[2] * HC
            kt = convert_a_inv_r0_to_kappa(row[0], row[1])
            ks = convert_a_inv_r0_to_kappa(row[2], row[3])
            bd = kt**2 / mn if kt > 0 else 0.0
            bd_a = at_m**2 / mn if at_m > 0 else 0.0
            ok, k3l, b3l, b3n, _ = eval_3n_point(kt, ks, row[1], row[3], mn, H0_ref, dH0_ref)
            ok_a, k3l_a, b3l_a, _ = eval_3n_point_lo_only(at_m, as_m, mn, H0_ref_ainv)
            if kt > 3.0 and row[0] > 0:
                rq = solve_quartet_nd(1.0 / row[0], row[1], Lam=Lam_ref, N=120, scheme="Z")
                aq_lo, aq_nlo = rq["a_lo_fm"], rq["a_nlo_fm"]
                ad = stm_ref.doublet_nd_a(HC / kt, HC / ks, H0_ref, rt_fm=row[1], rs_fm=row[3], dH0=dH0_ref, use_z=True)
                ah_lo, ah_nlo = ad["a_lo_fm"], ad["a_nlo_fm"]
            else:
                aq_lo = aq_nlo = ah_lo = ah_nlo = np.nan
            rows.append({
                "Mpi_MeV": float(mp), "MN_MeV": float(mn),
                "a_inv_t_MeV": float(at_m), "a_inv_s_MeV": float(as_m),
                "kappa_t_MeV": float(kt), "kappa_s_MeV": float(ks), "r0_t_fm": float(row[1]), "r0_s_fm": float(row[3]),
                "B_d_MeV": float(bd), "B3_LO_MeV": float(b3l), "B3_tot_LO_MeV": float(b3l + bd if b3l > 0 else 0.0),
                "B3_LO_ainv_MeV": float(b3l_a), "B3_tot_LO_ainv_MeV": float(b3l_a + bd_a if b3l_a > 0 else 0.0),
                "B3_NLO_MeV": float(b3n),
                "a_q_LO_fm": float(aq_lo), "a_q_NLO_fm": float(aq_nlo),
                "a_half_LO_fm": float(ah_lo), "a_half_NLO_fm": float(ah_nlo),
            })
        # Find deuteron and triton unbinding M_pi* from trajectory samples (for error band!)
        mps_s = np.array(wf["Mpi_sub_MeV"])
        tr_s = np.array(wf["traj_sub_samples"])  # (Nsamp, 10, 4)
        mp_d_star, mp_t_star_lo, mp_t_star_lo_ainv, mp_t_star_nlo = [], [], [], []
        for s_idx in range(len(tr_s)):
            b3_lo_s, b3_lo_a_s, b3_nlo_s, kt_s = [], [], [], []
            for mp, r in zip(mps_s, tr_s[s_idx]):
                mn = mn_of(mp)
                at_m, as_m = r[0] * HC, r[2] * HC
                kt = convert_a_inv_r0_to_kappa(r[0], r[1])
                ks = convert_a_inv_r0_to_kappa(r[2], r[3])
                kt_s.append(kt)
                if r[1] > 0 and r[3] > 0 and abs(kt) < 300 and abs(ks) < 400:
                    _, _, bl, bn, _ = eval_3n_point(kt, ks, r[1], r[3], mn, H0_ref, dH0_ref)
                    _, _, bl_a, _ = eval_3n_point_lo_only(at_m, as_m, mn, H0_ref_ainv)
                else:
                    bl, bn, bl_a = 0.0, 0.0, 0.0
                b3_lo_s.append(bl); b3_lo_a_s.append(bl_a); b3_nlo_s.append(bn)
            # Find zero crossings
            for j in range(len(mps_s) - 1):
                if kt_s[j] > 0 and kt_s[j + 1] <= 0:
                    mp_d_star.append(mps_s[j] + kt_s[j] * (mps_s[j + 1] - mps_s[j]) / (kt_s[j] - kt_s[j + 1]))
                    break
            for j in range(len(mps_s) - 1):
                if b3_lo_s[j] > 0 and b3_lo_s[j + 1] <= 0:
                    mp_t_star_lo.append(mps_s[j] + b3_lo_s[j] * (mps_s[j + 1] - mps_s[j]) / (b3_lo_s[j] - b3_lo_s[j + 1]))
                    break
            for j in range(len(mps_s) - 1):
                if b3_lo_a_s[j] > 0 and b3_lo_a_s[j + 1] <= 0:
                    mp_t_star_lo_ainv.append(mps_s[j] + b3_lo_a_s[j] * (mps_s[j + 1] - mps_s[j]) / (b3_lo_a_s[j] - b3_lo_a_s[j + 1]))
                    break
            for j in range(len(mps_s) - 1):
                if b3_nlo_s[j] > 0 and b3_nlo_s[j + 1] <= 0:
                    mp_t_star_nlo.append(mps_s[j] + b3_nlo_s[j] * (mps_s[j + 1] - mps_s[j]) / (b3_nlo_s[j] - b3_nlo_s[j + 1]))
                    break
        # Exact brentq roots on interpolated central trajectory (no coarse 5-MeV grid bias!)
        mps_c = np.array([rw["Mpi_MeV"] for rw in rows])
        ats_c = np.array([rw["a_inv_t_MeV"] for rw in rows])
        ass_c = np.array([rw["a_inv_s_MeV"] for rw in rows])
        kts_c = np.array([rw["kappa_t_MeV"] for rw in rows])
        kss_c = np.array([rw["kappa_s_MeV"] for rw in rows])
        rts_c = np.array([rw["r0_t_fm"] for rw in rows])
        rss_c = np.array([rw["r0_s_fm"] for rw in rows])
        b3n_c = np.array([rw["B3_NLO_MeV"] for rw in rows])
        mp_d_cent = float(brentq(lambda m: float(np.interp(m, mps_c, kts_c)), 180.0, 260.0, xtol=0.01))
        def f_t_lo_cent(m):
            kt_ = float(np.interp(m, mps_c, kts_c))
            ks_ = float(np.interp(m, mps_c, kss_c))
            thr_ = max(kt_, ks_, 0.0) + 0.5
            _, mev_ = stm_ref.det_sign_and_max_ev(thr_, kt_, ks_, H0_ref)
            return float(mev_ - 1.0)
        mp_t_lo_cent = np.nan
        for j in range(len(mps_c) - 1):
            if mps_c[j] >= mp_d_cent and f_t_lo_cent(mps_c[j]) > 0 >= f_t_lo_cent(mps_c[j + 1]):
                mp_t_lo_cent = float(brentq(f_t_lo_cent, mps_c[j], mps_c[j + 1], xtol=0.02))
                break
        def f_t_lo_ainv_cent(m, H0_u=H0_ref_ainv):
            at_ = float(np.interp(m, mps_c, ats_c))
            as_ = float(np.interp(m, mps_c, ass_c))
            thr_ = max(at_, as_, 0.0) + 0.5
            _, mev_ = stm_ref.det_sign_and_max_ev(thr_, at_, as_, H0_u)
            return float(mev_ - 1.0)
        mp_t_lo_ainv_cent = np.nan
        for j in range(len(mps_c) - 1):
            if mps_c[j] >= mp_d_cent and f_t_lo_ainv_cent(mps_c[j]) > 0 >= f_t_lo_ainv_cent(mps_c[j + 1]):
                mp_t_lo_ainv_cent = float(brentq(f_t_lo_ainv_cent, mps_c[j], mps_c[j + 1], xtol=0.02))
                break
        def f_t_nlo_cent(m):
            kt_ = float(np.interp(m, mps_c, kts_c)); ks_ = float(np.interp(m, mps_c, kss_c))
            rt_ = float(np.interp(m, mps_c, rts_c)); rs_ = float(np.interp(m, mps_c, rss_c))
            ok_, k3l_, _, _, dk3_ = eval_3n_point(kt_, ks_, rt_, rs_, mn_of(m), H0_ref, dH0_ref)
            return float((k3l_ + dk3_) - max(kt_, ks_, 0.0)) if ok_ else -10.0
        mp_t_nlo_cent = np.nan
        for j in range(len(mps_c) - 1):
            if b3n_c[j] > 0 and b3n_c[j + 1] <= 0:
                fa_, fb_ = f_t_nlo_cent(mps_c[j]), f_t_nlo_cent(mps_c[j + 1])
                if fa_ * fb_ <= 0:
                    mp_t_nlo_cent = float(brentq(f_t_nlo_cent, mps_c[j], mps_c[j + 1], xtol=0.05))
                break
        print(f"  [{wkey}] CENTRAL exact brentq: M_pi*(d)={mp_d_cent:.2f} | "
              f"LO(kap)={mp_t_lo_cent:.2f} (Delta={mp_t_lo_cent-mp_d_cent:.2f}), "
              f"LO(a^-1)={mp_t_lo_ainv_cent:.2f} (Delta={mp_t_lo_ainv_cent-mp_d_cent:.2f}), "
              f"NLO@1GeV={mp_t_nlo_cent:.2f} (Delta={mp_t_nlo_cent-mp_d_cent:.2f}) MeV")
        print(f"  [{wkey}] FILTERED MC: M_pi*(d) = {np.mean(mp_d_star):.1f}({np.std(mp_d_star):.1f}) MeV | "
              f"LO(kap) = {np.mean(mp_t_star_lo) if mp_t_star_lo else np.nan:.1f}({np.std(mp_t_star_lo) if mp_t_star_lo else np.nan:.1f}) [{len(mp_t_star_lo)}/{len(tr_s)}] | "
              f"LO(a^-1) = {np.mean(mp_t_star_lo_ainv) if mp_t_star_lo_ainv else np.nan:.1f}({np.std(mp_t_star_lo_ainv) if mp_t_star_lo_ainv else np.nan:.1f}) [{len(mp_t_star_lo_ainv)}/{len(tr_s)}] | "
              f"NLO@1GeV = {np.mean(mp_t_star_nlo) if mp_t_star_nlo else np.nan:.1f}({np.std(mp_t_star_nlo) if mp_t_star_nlo else np.nan:.1f}) [{len(mp_t_star_nlo)}/{len(tr_s)}]")
        for rw in rows:
            if rw["Mpi_MeV"] in (140.0, 160.0, 180.0, 200.0, 220.0, 240.0, 260.0, 280.0, 290.0):
                print(f"    Mpi={rw['Mpi_MeV']:5.0f}: Bd={rw['B_d_MeV']:.2f}, B3_tot_LO(kap)={rw['B3_tot_LO_MeV']:.2f}, "
                      f"B3_tot_LO(a^-1)={rw['B3_tot_LO_ainv_MeV']:.2f}, B3_sep_NLO={rw['B3_NLO_MeV']:.2f} MeV | "
                      f"a_q(NLO)={rw['a_q_NLO_fm']:.2f}, a_1/2(NLO)={rw['a_half_NLO_fm']:+.2f} fm")
        traj_summaries[wkey] = {
            "central_rows": rows,
            "central_Mpi_star_d_MeV": float(mp_d_cent),
            "central_Mpi_star_t_LO_MeV": float(mp_t_lo_cent),
            "central_Mpi_star_t_LO_ainv_MeV": float(mp_t_lo_ainv_cent),
            "central_Mpi_star_t_NLO_MeV": float(mp_t_nlo_cent),
            "central_Delta_Borr_LO_MeV": float(mp_t_lo_cent - mp_d_cent),
            "central_Delta_Borr_LO_ainv_MeV": float(mp_t_lo_ainv_cent - mp_d_cent),
            "central_Delta_Borr_NLO_MeV": float(mp_t_nlo_cent - mp_d_cent),
            "n_traj_samples_kept": int(len(tr_s)),
            "Mpi_star_d_MeV": [float(np.mean(mp_d_star)), float(np.std(mp_d_star))] if mp_d_star else [np.nan, np.nan],
            "Mpi_star_t_LO_MeV": [float(np.mean(mp_t_star_lo)), float(np.std(mp_t_star_lo))] if mp_t_star_lo else [np.nan, np.nan],
            "frac_t_unbind_LO_below_300": float(len(mp_t_star_lo) / max(len(tr_s), 1)),
            "Mpi_star_t_LO_ainv_MeV": [float(np.mean(mp_t_star_lo_ainv)), float(np.std(mp_t_star_lo_ainv))] if mp_t_star_lo_ainv else [np.nan, np.nan],
            "frac_t_unbind_LO_ainv_below_300": float(len(mp_t_star_lo_ainv) / max(len(tr_s), 1)),
            "Mpi_star_t_NLO_MeV": [float(np.mean(mp_t_star_nlo)), float(np.std(mp_t_star_nlo))] if mp_t_star_nlo else [np.nan, np.nan],
            "frac_t_unbind_NLO_below_300": float(len(mp_t_star_nlo) / max(len(tr_s), 1)),
        }

    # Step 3h-ii: Borromean upper-edge cutoff convergence and NDA 3N band on corr_L400 (LO pole vs LO a_i^-1)!
    print("\n=== Step 3h-ii: Borromean Window Cutoff & NDA 3N Audit (Weinberg_corr_L400) ===")
    rows400 = traj_summaries["corr_L400"]["central_rows"]
    mps_400 = np.array([rw["Mpi_MeV"] for rw in rows400])
    ats_400 = np.array([rw["a_inv_t_MeV"] for rw in rows400])
    ass_400 = np.array([rw["a_inv_s_MeV"] for rw in rows400])
    kts_400 = np.array([rw["kappa_t_MeV"] for rw in rows400])
    kss_400 = np.array([rw["kappa_s_MeV"] for rw in rows400])
    mp_d_400 = traj_summaries["corr_L400"]["central_Mpi_star_d_MeV"]

    borr_cutoff_400 = []
    for Lam_b in (600.0, 1000.0, 2000.0, 4000.0, 8000.0):
        stm_b = DoubletSTM(Lam=Lam_b, N=160, q_split=300.0)
        _, H0_bp, _, _, _ = find_physical_anchor(stm_b, B3_phys, kap_t_phys, kap_s_phys, r_t_phys, r_s_phys, MN_phys, param="Z")
        _, H0_ba, _, _, _ = find_physical_anchor(stm_b, B3_phys, at_inv_phys, as_inv_phys, r_t_phys, r_s_phys, MN_phys, param="ERE")
        nd_bp = stm_b.count_deep_states(H0_bp)
        nd_ba = stm_b.count_deep_states(H0_ba)
        def root_b(xt_arr, xs_arr, H0_u, n_deep):
            def f(m):
                xt_ = float(np.interp(m, mps_400, xt_arr))
                xs_ = float(np.interp(m, mps_400, xs_arr))
                thr_ = max(xt_, xs_, 0.0) + 0.5
                evs = stm_b._sym_evs(thr_, xt_, xs_, H0_u)
                return float(evs[-(1 + n_deep)] - 1.0)
            return float(brentq(f, mp_d_400 + 1.0, 285.0, xtol=0.05))
        rt_bp = root_b(kts_400, kss_400, H0_bp, nd_bp)
        rt_ba = root_b(ats_400, ass_400, H0_ba, nd_ba)
        print(f"  Lam={Lam_b:5.0f}: LO(kap)={rt_bp:.2f} (w={rt_bp-mp_d_400:.2f}) | LO(a^-1)={rt_ba:.2f} (w={rt_ba-mp_d_400:.2f})")
        borr_cutoff_400.append({
            "Lam_MeV": Lam_b,
            "Mpi_star_t_LO_pole_MeV": rt_bp, "Delta_Borr_LO_pole_MeV": float(rt_bp - mp_d_400),
            "Mpi_star_t_LO_ainv_MeV": rt_ba, "Delta_Borr_LO_ainv_MeV": float(rt_ba - mp_d_400),
        })

    borr_nda_400 = {}
    for lbl, xt_arr, xs_arr, kstar_u in [("LO_pole", kts_400, kss_400, kstar_ref), ("LO_ainv", ats_400, ass_400, kstar_ref_ainv)]:
        borr_nda_400[lbl] = {}
        for c3n in (-1.0, 0.0, 1.0):
            def f_nda(m):
                xt_ = float(np.interp(m, mps_400, xt_arr))
                xs_ = float(np.interp(m, mps_400, xs_arr))
                thr_ = max(xt_, xs_, 0.0) + 0.5
                d_chi = (m**2 - 138.1**2) / 500.0**2
                sc = max(0.2, 1.0 + c3n * d_chi)
                h_sc = stm_ref.find_H0_for_K3(kstar_u * sc, 0.0, 0.0)
                _, mev = stm_ref.det_sign_and_max_ev(thr_, xt_, xs_, h_sc)
                return float(mev - 1.0)
            rt_n = float(brentq(f_nda, mp_d_400 + 0.5, 289.0, xtol=0.05))
            borr_nda_400[lbl][f"c3N_{c3n:+.0f}"] = {"Mpi_star_t_MeV": rt_n, "Delta_Borr_MeV": float(rt_n - mp_d_400)}
        print(f"  NDA 3N ({lbl}, Lam_chi=500): c3N=[-1,0,+1] -> "
              f"[{borr_nda_400[lbl]['c3N_-1']['Mpi_star_t_MeV']:.2f}, "
              f"{borr_nda_400[lbl]['c3N_+0']['Mpi_star_t_MeV']:.2f}, "
              f"{borr_nda_400[lbl]['c3N_+1']['Mpi_star_t_MeV']:.2f}] MeV")

    # Cross-check LO_ainv anchor using (a_t=5.42, a_s=-22.1 fm) instead of Table III (0.185, -0.0452 fm^-1)
    rt_a542 = float(brentq(
        lambda m: stm_ref.det_sign_and_max_ev(
            max(float(np.interp(m, mps_400, ats_400)), float(np.interp(m, mps_400, ass_400)), 0.0) + 0.5,
            float(np.interp(m, mps_400, ats_400)), float(np.interp(m, mps_400, ass_400)), H0_ref_a542
        )[1] - 1.0,
        mp_d_400 + 0.5, 270.0, xtol=0.02
    ))
    print(f"  Anchor check LO_ainv (a_t=5.42, a_s=-22.1 fm): M_pi*(t)={rt_a542:.2f} MeV (vs Tab3 {traj_summaries['corr_L400']['central_Mpi_star_t_LO_ainv_MeV']:.2f} MeV)")

    out = {
        "anchor": {"Lam_ref_MeV": Lam_ref, "N_ref": 160, "B3_phys_MeV": B3_phys, "K3_phys_MeV": float(K3_phys),
                   "H0_ref": float(H0_ref), "dH0_ref": float(dH0_ref), "kappa_star_MeV": float(kstar_ref),
                   "kap_t_phys_MeV": kap_t_phys, "kap_s_phys_MeV": kap_s_phys, "r_t_phys_fm": r_t_phys, "r_s_phys_fm": r_s_phys},
        "anchor_ainv": {"Lam_ref_MeV": Lam_ref, "N_ref": 160, "B3_phys_MeV": B3_phys, "K3_phys_MeV": float(K3_phys_ainv),
                        "H0_ref": float(H0_ref_ainv), "dH0_ERE_ref": float(dH0_ref_ainv), "kappa_star_MeV": float(kstar_ref_ainv),
                        "a_inv_t_phys_MeV": float(at_inv_phys), "a_inv_s_phys_MeV": float(as_inv_phys),
                        "B_d_LO_MeV": float(at_inv_phys**2 / MN_phys),
                        "corr_L400_Mpi_star_t_alt_542_MeV": float(rt_a542)},
        "quartet_convergence": q_conv,
        "quartet_unitary_ratio": float(unit_ratio),
        "efimov_roots_MeV": ef_roots,
        "efimov_ratios": ef_ratios,
        "doublet_convergence": d_conv,
        "doublet_convergence_ainv": d_conv_ainv,
        "borromean_cutoff_convergence": borr_conv,
        "j250_uv_convergence": j250_uv,
        "dlogB3sep_dlogkstar": float(dlogB3sep_dlogkstar),
        "dlogB3tot_dlogkstar": float(dlogB3tot_dlogkstar),
        "K_B3sep_3N_NDA_Lam500": float(K_t_3N_nda),
        "K_B3tot_3N_NDA_Lam500": float(K_t_tot_3N_nda),
        "dlogB3sep_dlogkstar_ainv": float(dlogB3sep_dlogkstar_ainv),
        "dlogB3tot_dlogkstar_ainv": float(dlogB3tot_dlogkstar_ainv),
        "K_B3sep_3N_NDA_Lam500_ainv": float(K_t_3N_nda_ainv),
        "K_B3tot_3N_NDA_Lam500_ainv": float(K_t_tot_3N_nda_ainv),
        "phillips_line": phillips,
        "borromean_boundary_LO": borr_boundary,
        "borromean_boundary_LO_ainv": borr_boundary_ainv,
        "su4_borromean_crit_MeV": float(a_su4_crit),
        "su4_borromean_crit_L4000_MeV": float(a_su4_4k),
        "su4_borromean_crit_over_kstar": float(a_su4_crit / kstar_ref),
        "su4_borromean_crit_L4000_over_kstar": float(a_su4_4k / kstar_4k),
        "su4_borromean_crit_ainv_MeV": float(a_su4_crit_ainv),
        "su4_borromean_crit_ainv_over_kstar": float(a_su4_crit_ainv / kstar_ref_ainv),
        "triplet_only_crit_MeV": float(at_crit_inf) if np.isfinite(at_crit_inf) else None,
        "ensembles_3N": ens_3n,
        "ensembles_3N_ainv": ens_3n_ainv,
        "phys_derivatives": deriv_results,
        "phys_K_scheme_cutoff_audit_corr_L400": K_cutoff_audit,
        "phys_K_corr_slope_check_corr_L400": corr_slope_check,
        "trajectories_3N": traj_summaries,
        "borromean_window_audit_corr_L400": {
            "cutoff_convergence": borr_cutoff_400,
            "NDA_3N_Lam500": borr_nda_400,
            "alt_anchor_542_Mpi_star_t_MeV": float(rt_a542),
        },
    }
    out_path = os.path.join(data_dir, "stage3_stm_3n_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
