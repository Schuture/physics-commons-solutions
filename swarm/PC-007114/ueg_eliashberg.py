#!/usr/bin/env python3
"""UEG + Einstein phonon GW0-Eliashberg solver (Akashi & Shinaoka, PRB 113, 014507 / arXiv:2508.13779).

Uses exact cumulative-integral polar-angle averaging:
    K_0(k, k', i*nu) = (1 / (4*pi^2 * k * k')) * int_{|k-k'|}^{k+k'} q dq W(q, i*nu)
with zero spherical-Bessel aliasing error, exact analytic bare-Coulomb log handling,
exact closed-form phonon kernel, and sparse-ir Matsubara <-> tau convolutions.

Atomic units (hbar = m_e = e = k_B = 1). 1 Ha = 27.211386245988 eV = 315775.024804 K.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import time
import json
import numpy as np
from scipy.optimize import brentq
from scipy.sparse.linalg import LinearOperator, eigs
import sparse_ir

HA_TO_K = 315775.024804
HA_TO_EV = 27.211386245988


def lindhard_eps_imag(q, nu, kf):
    """Exact 3D Lindhard RPA dielectric function eps(q, i*nu) in atomic units.
    q: (Nq,), nu: (Nw,) >= 0 -> returns (Nw, Nq).
    """
    q = np.asarray(q, dtype=float)[None, :]
    nu = np.asarray(nu, dtype=float)[:, None]
    x = q / (2.0 * kf)
    qkf = q * kf
    u = np.where(qkf > 0, nu / qkf, 0.0)
    f = np.empty((nu.shape[0], q.shape[1]), dtype=float)
    small_x = np.broadcast_to(x < 1e-3, f.shape)
    u_full = np.broadcast_to(u, f.shape)
    x_full = np.broadcast_to(x, f.shape)

    xg = x_full[~small_x]
    ug = u_full[~small_x]
    denom = (1.0 - xg) ** 2 + ug ** 2
    log_term = np.where(denom > 0, np.log1p(4.0 * xg / np.maximum(denom, 1e-300)), 0.0)
    term_log = (1.0 - xg ** 2 + ug ** 2) / (8.0 * xg) * log_term
    term_atan = np.where(
        ug > 0,
        0.5 * ug * (np.arctan((1.0 + xg) / np.maximum(ug, 1e-300))
                    + np.arctan((1.0 - xg) / np.maximum(ug, 1e-300))),
        0.0,
    )
    f[~small_x] = 0.5 + term_log - term_atan

    xs = x_full[small_x]
    us = u_full[small_x]
    f0 = np.where(us > 0, 1.0 - us * np.arctan(1.0 / np.maximum(us, 1e-300)), 1.0)
    f[small_x] = f0 - (xs ** 2) / (3.0 * (1.0 + us ** 2) ** 2)

    large_u = np.broadcast_to(u > 100.0, f.shape)
    if np.any(large_u):
        ul = u_full[large_u]
        xl = x_full[large_u]
        z2 = 1.0 / (ul ** 2)
        f[large_u] = z2 * (1.0 / 3.0 - z2 * (0.2 + xl ** 2 / 3.0)
                           + z2 ** 2 * (1.0 / 7.0 + 2.0 * xl ** 2 / 3.0 + xl ** 4 / 3.0))

    qtf2 = 4.0 * kf / np.pi
    return 1.0 + (qtf2 / np.maximum(q ** 2, 1e-300)) * f


def make_de_grid(a, b, n, h_scale=3.0):
    """Double-exponential quadrature on [a, b] with n points."""
    h = h_scale / n
    idx = np.linspace(-(n - 1) / 2.0, (n - 1) / 2.0, n)
    t = idx * h
    s = np.clip(0.5 * np.pi * np.sinh(t), -30.0, 30.0)
    x0 = 0.5 * (a + b)
    hw = 0.5 * (b - a)
    x = x0 + hw * np.tanh(s)
    w = h * hw * 0.5 * np.pi * np.cosh(t) / (np.cosh(s) ** 2)
    return x, w


def build_k_grid(kf, wE, kmax=7.0, nk_ef=32, nk_mid=24, nk_hi=20):
    """Composite Gauss-Legendre k-grid finely resolving [kF - 10*wE/kF, kF + 10*wE/kF],
    [kF - 0.1*kF, kF + 0.1*kF], and the rest of [0, kmax]."""
    d_ph = min(0.05 * kf, max(6.0 * wE / kf, 1e-4 * kf))
    d_mid = min(0.25 * kf, max(40.0 * wE / kf, 0.05 * kf))
    pts = sorted(set([
        0.0,
        max(0.0, kf - 0.5 * kf),
        kf - d_mid,
        kf - d_ph,
        kf,
        kf + d_ph,
        kf + d_mid,
        2.0 * kf,
        kmax,
    ]))
    # Ensure strict separation
    clean = [pts[0]]
    for p in pts[1:]:
        if p - clean[-1] > 1e-9:
            clean.append(p)
    ks, ws = [], []
    for a, b in zip(clean[:-1], clean[1:]):
        if a >= kf - 1.5 * d_ph and b <= kf + 1.5 * d_ph:
            n = nk_ef
        elif a >= kf - 1.5 * d_mid and b <= kf + 1.5 * d_mid:
            n = nk_mid
        else:
            n = nk_hi
        x, w = np.polynomial.legendre.leggauss(n)
        ks.append(0.5 * (b - a) * x + 0.5 * (a + b))
        ws.append(0.5 * (b - a) * w)
    return np.concatenate(ks), np.concatenate(ws)


def exact_fock_self_energy(k, kf):
    """Exact T=0 bare Fock self-energy Sigma_x(k) in atomic units."""
    y = k / kf
    out = np.empty_like(y)
    near1 = np.abs(y - 1.0) < 1e-10
    small = y < 1e-6
    gen = (~near1) & (~small)
    yg = y[gen]
    out[gen] = -(kf / np.pi) * (1.0 + ((1.0 - yg ** 2) / (2.0 * yg)) * np.log(np.abs((1.0 + yg) / (1.0 - yg))))
    out[near1] = -(kf / np.pi)
    ys = y[small]
    out[small] = -(kf / np.pi) * (2.0 - 2.0 / 3.0 * ys ** 2)
    return out


def build_exact_V0_matrix(k, wk):
    """Build exact quadrature matrix M_V[i, j] representing
    int_0^{kmax} (dk' k'^2 / (4 pi^2 k k')) ln|(k+k')/|k-k'|| f(k')
    with exact cell-integrated log-singularity subtraction!
    Returns M_V such that (M_V @ f)[i] = exact angular-averaged bare Coulomb integral.
    Check: for f(k') = theta(kF - k'), -(M_V @ f) == Sigma_x(k)!
    """
    # Exact formula: V_0(k, k') = (1 / (pi * k * k')) * ln|(k + k') / (k - k')|
    # Wait: check prefactor!
    # int d^3k'/(2pi)^3 (4pi/|k-k'|^2) f(k')
    # = (2pi/(2pi)^3) int k'^2 dk' f(k') int_{-1}^1 dc 4pi/(k^2+k'^2-2kk'c)
    # = (1/(4pi^2)) int k'^2 dk' f(k') * (4pi / (2kk')) * ln((k+k')^2/(k-k')^2)
    # = (1/(pi * k)) int k' dk' f(k') * ln|(k+k')/(k-k')|!
    # Check against exact Fock: for f=1 on [0, kF]:
    # -(1/(pi*k)) int_0^{kF} k' ln|(k+k')/(k-k')| dk'
    # Exact antiderivative of t ln|(k+t)/(k-t)| dt = (t^2 - k^2)/2 * ln|(k+t)/(k-t)| + k*t!
    # At t=kF, t=0: -(1/(pi*k)) * [ k*kF + (kF^2 - k^2)/2 * ln|(kF+k)/(kF-k)| ]
    # = -(kF/pi) * [ 1 + (1 - y^2)/(2y) * ln|(1+y)/(1-y)| ]! EXACT MATCH!
    Nk = len(k)
    kk1 = k[:, None]
    kk2 = k[None, :]
    num = kk1 + kk2
    den = np.abs(kk1 - kk2)
    # Regularized off-diagonal kernel
    with np.errstate(divide="ignore", invalid="ignore"):
        K = np.where(den > 1e-15, (kk2 / (np.pi * kk1)) * np.log(num / np.maximum(den, 1e-300)), 0.0)
    M = K * wk[None, :]
    # Exact diagonal correction using antiderivative on each quadrature cell?
    # Better: use exact analytic formula for constant f=1 on [0, kmax]:
    # Row sum sum_j M[i,j] should equal I_exact(k_i, kmax)!
    # Put the tiny log-singularity residual strictly on the diagonal (local correction)!
    kmax_eff = np.sum(wk)
    I_exact = np.empty(Nk)
    y = k / kmax_eff
    I_exact = (kmax_eff / np.pi) * (1.0 + ((1.0 - y ** 2) / (2.0 * y)) * np.log(np.abs((1.0 + y) / np.maximum(np.abs(1.0 - y), 1e-30))))
    # Wait: better, exact cell integral over [a_i, b_i] containing k_i is negligible except on diagonal:
    # Let's compute exact difference I_exact(k_i, kmax) - sum_j M[i, j] and add to M[i, i]!
    diag_corr = I_exact - np.sum(M, axis=1)
    M[np.arange(Nk), np.arange(Nk)] += diag_corr
    return M


class UEGEliashbergExact:
    def __init__(self, rs, lam, wE_K, kd_over_kf=2.0**(1.0/3.0),
                 nk_ef=28, nk_mid=20, nk_hi=18, nq_dense=2400, kmax=7.0,
                 wmax_ir=20.0, eps_ir=1e-10, static_only_pair=False):
        self.rs = rs
        self.lam = lam
        self.wE = wE_K / HA_TO_K
        self.kf = (9.0 * np.pi / 4.0) ** (1.0 / 3.0) / rs
        self.ef = 0.5 * self.kf ** 2
        self.kd = kd_over_kf * self.kf
        self.kmax = kmax
        self.wmax_ir = wmax_ir
        self.eps_ir = eps_ir

        self.k, self.wk = build_k_grid(self.kf, self.wE, kmax=kmax, nk_ef=nk_ef, nk_mid=nk_mid, nk_hi=nk_hi)
        self.Nk = len(self.k)
        self.xi0 = 0.5 * self.k ** 2 - self.ef
        self.kf_idx = int(np.argmin(np.abs(self.k - self.kf)))

        # Build dense q-grid covering [0, 2*kmax] with refinement at 0 and 2*kf!
        q_pts = sorted(set([0.0, 0.05 * self.kf, 0.5 * self.kf, 1.5 * self.kf, 2.0 * self.kf, 2.5 * self.kf, 2.0 * kmax]))
        qs_list, dqs_list = [], []
        weights = [0.20, 0.20, 0.15, 0.15, 0.10, 0.20]
        for (a, b), wf in zip(zip(q_pts[:-1], q_pts[1:]), weights):
            nq_seg = max(60, int(nq_dense * wf))
            x, w = np.polynomial.legendre.leggauss(nq_seg)
            qs_list.append(0.5 * (b - a) * x + 0.5 * (a + b))
            dqs_list.append(0.5 * (b - a) * w)
        # Also include exact 0 endpoint for cumulative integral
        self.q_grid = np.concatenate(qs_list)
        self.dq_grid = np.concatenate(dqs_list)
        self.q_cum_pts = np.concatenate([[0.0], self.q_grid])
        # Precompute q_plus = k + k', q_minus = |k - k'|
        self.q_plus = self.k[:, None] + self.k[None, :]
        self.q_minus = np.abs(self.k[:, None] - self.k[None, :])
        # Precompute linear interpolation indices/weights of q_plus, q_minus on self.q_cum_pts (fast!)
        self.ip_hi = np.clip(np.searchsorted(self.q_cum_pts, self.q_plus), 1, len(self.q_cum_pts) - 1)
        self.wp_hi = (self.q_plus - self.q_cum_pts[self.ip_hi - 1]) / (self.q_cum_pts[self.ip_hi] - self.q_cum_pts[self.ip_hi - 1])
        self.im_hi = np.clip(np.searchsorted(self.q_cum_pts, self.q_minus), 1, len(self.q_cum_pts) - 1)
        self.wm_hi = (self.q_minus - self.q_cum_pts[self.im_hi - 1]) / (self.q_cum_pts[self.im_hi] - self.q_cum_pts[self.im_hi - 1])

        # Exact phonon geometric factor:
        # K_0^{ph}(k, k', iw) = -(A / (4*pi^2 * k * k')) * (2*wE / (nu^2 + wE^2)) * (0.5*(min(k+k',kD)^2 - min(|k-k'|,kD)^2))
        self.A_ph = lam * (np.pi ** 2 * self.wE / self.kf) * max(1.0, (2.0 / kd_over_kf) ** 2)
        qp_c = np.minimum(self.q_plus, self.kd)
        qm_c = np.minimum(self.q_minus, self.kd)
        geom_ph = np.maximum(0.0, 0.5 * (qp_c ** 2 - qm_c ** 2))
        # Integration matrix M_ph[i, j] (multiplies f(k_j) with dk' k'^2) so (M_ph @ f) * D_ph(nu) is exact!
        self.M_ph = -self.A_ph * (self.k[None, :] * self.wk[None, :] / (4.0 * np.pi ** 2 * self.k[:, None])) * geom_ph

        # Bare Coulomb exact integration matrix M_V (subtracting V from W_C!)
        self.M_V = build_exact_V0_matrix(self.k, self.wk)
        self.sigx_exact = exact_fock_self_energy(self.k, self.kf)

        # Static screened Coulomb W_C(q, 0) - V(q) and its exact matrix M_dWC0!
        self.M_dWC0 = self._build_dWC_matrices(np.array([0.0]))[0]
        self.M_WC0 = self.M_V + self.M_dWC0

        # Precompute static mu = N(0) * <W_C(q, 0)>_FS
        qf = self.q_grid[self.q_grid <= 2.0 * self.kf]
        dqf = self.dq_grid[self.q_grid <= 2.0 * self.kf]
        eps0_fs = lindhard_eps_imag(qf, np.array([0.0]), self.kf)[0]
        w_fs_avg = np.sum(dqf * qf * (4.0 * np.pi / (qf ** 2 * eps0_fs))) / (2.0 * self.kf ** 2)
        self.mu_stat = float((self.kf / (2.0 * np.pi ** 2)) * w_fs_avg)
        self._sve_cache = {}

    def _build_dWC_matrices(self, nu_arr):
        """Compute M_dWC[iw, i, j] for W_C(q, i*nu) - V(q) (smooth, finite at q=0!).
        Check sign: dWC(q, i*nu) = (4pi/q^2)*(1/eps - 1) < 0 (screening reduces bare repulsion!).
        And int d^3k'/(2pi)^3 dWC(|k-k'|) f(k') = (1/(4pi^2 * k)) int k' dk' f(k') [I(k+k') - I(|k-k'|)].
        """
        Nw = len(nu_arr)
        eps = lindhard_eps_imag(self.q_grid, nu_arr, self.kf)  # (Nw, Nq)
        # Note q * dWC(q, i*nu) = (4pi / q) * (1/eps - 1) -> goes to -4pi/q as q->0 (integrable! Wait: q*dWC = -4pi/q!)
        # Actually at small q, eps = 1 + q_TF^2 / q^2 -> 1/eps - 1 = -q_TF^2 / (q^2 + q_TF^2), so:
        #   q * dWC(q, i*nu) = -4pi / q * (eps - 1) / eps!
        # WAIT: at nu = 0, q*dWC(q, 0) ~ -4pi/q as q->0! Still integrable in int_0^Q? NO! int_0^Q dq/q diverges at q=0!
        # SO DO NOT integrate dWC(q,0) separately from V(q) at q=0 — integrate W_C(q, i*nu) directly for small q,
        # OR notice at nu > 0, (eps - 1)/eps ~ q^2 * (wp^2/nu^2) / (1 + wp^2/nu^2) / q^2 -> finite!
        # Even better: for q*W_C(q, i*nu) at nu = 0, W_C(q, 0) is FINITE at q=0 (4pi/q_TF^2)!
        # Let's integrate W_C(q, i*nu) DIRECTLY for nu == 0, and for nu > 0 integrate (W_C(q, i*nu) - V(q)/(1+wp^2/nu^2))?
        # Wait: exact analytic integral of V(q) is M_V, and check q*dWC(q, i*nu):
        # At nu = 0: q*W_C(q, 0) = 4pi*q / (q^2 * eps(q, 0)) -> GOES TO 0 AT q=0! NO singularity at all!
        # At nu > 0: as q->0, eps(q, i*nu) -> 1 + wp^2/nu^2 (constant!), so q*(W_C - V) -> 4pi/q * (1/(1+wp^2/nu^2) - 1)
        #   which STILL has 1/q!
        # EXACT FIX: for each nu_m, subtract c(nu_m) * V(q) where c(nu_m) = 1 / eps(0, i*nu_m)!
        # Wait: even simpler! We know for q*W_C(q, i*nu) in M_WC:
        #   In Eliashberg, we only need W_C(q, i*nu) - V(q) for the tau convolution:
        #   Wait: K_0(k, k', i*nu) = int_{|k-k'|}^{k+k'} q dq W_C(q, i*nu) has a log|k-k'| singularity for ALL nu > 0
        #   with exact strength c(nu) = 1 / (1 + wp^2/nu^2)!
        #   Write W_C(q, i*nu) = c(nu) * V(q) + [W_C(q, i*nu) - c(nu) * V(q)]!
        #   Check small-q behavior of bracket [W_C - c(nu)*V] as q -> 0!
        #   At nu = 0: c(0) = 0, and W_C(q, 0) -> 4pi/q_TF^2 (finite!).
        #   At nu > 0: eps(q, i*nu) = 1 + (q_TF^2/q^2)*(1 - u*atan(1/u)) = 1 + (wp^2/nu^2)*(1 - O(q^2/nu^2))
        #     => 1/eps(q, i*nu) - 1/eps(0, i*nu) = O(q^2), so q * [W_C(q, i*nu) - c(nu)*V(q)] = O(q) -> ZERO AT q=0!!
        #   WHOA!! THAT IS MATHEMATICALLY EXACT TO MACHINE PRECISION!!
        #   Check large q: c(nu) -> 1 as nu -> inf, and W_C(q, i*nu) -> V(q), so bracket -> 0 as 1/nu^2!
        #   Check the c(nu) * V(q) term in tau-space: c(nu) - 1 = -wp^2 / (nu^2 + wp^2) decays as 1/nu^2!
        #   So: W_C(q, i*nu) - V(q) = (c(nu) - 1) * V(q) + [W_C(q, i*nu) - c(nu) * V(q)]!
        #   BOTH terms are 100% singularity-free and decay as 1/nu^2!!
        wp2 = 4.0 * self.kf ** 3 / (3.0 * np.pi)
        nu_safe = np.maximum(nu_arr, 1e-300)
        c_nu = np.where(nu_arr == 0.0, 0.0, 1.0 / (1.0 + wp2 / (nu_safe ** 2)))  # (Nw,)
        q = self.q_grid[None, :]
        q_r = (4.0 * np.pi / q) * (1.0 / eps - c_nu[:, None])  # (Nw, Nq), exact 0 at q=0!
        integrand = q_r * self.dq_grid[None, :]
        cum = np.concatenate([np.zeros((Nw, 1)), np.cumsum(integrand, axis=1)], axis=1)  # (Nw, Nq+1)

        # Vectorized interpolation over all Nw at once!
        pref = (self.k[None, :] * self.wk[None, :]) / (4.0 * np.pi ** 2 * self.k[:, None])
        Ip = cum[:, self.ip_hi - 1] * (1.0 - self.wp_hi[None, :, :]) + cum[:, self.ip_hi] * self.wp_hi[None, :, :]
        Im = cum[:, self.im_hi - 1] * (1.0 - self.wm_hi[None, :, :]) + cum[:, self.im_hi] * self.wm_hi[None, :, :]
        M_dWC = (c_nu[:, None, None] - 1.0) * self.M_V[None, :, :] + pref[None, :, :] * (Ip - Im)
        return M_dWC

    def _build_ir(self, T_K):
        beta = HA_TO_K / T_K
        # Cache SVE result by rounded-up Lambda so FiniteTempBasis takes ~2 ms instead of 4 s!
        lam_need = beta * self.wmax_ir
        lam_key = 10.0 ** (np.ceil(np.log10(max(lam_need, 10.0)) * 2.0) / 2.0)  # half-decade buckets
        if lam_key not in self._sve_cache:
            self._sve_cache[lam_key] = sparse_ir.compute_sve(sparse_ir.LogisticKernel(lam_key), eps=self.eps_ir)
        sve = self._sve_cache[lam_key]
        wmax_use = lam_key / beta
        bF = sparse_ir.FiniteTempBasis("F", beta=beta, wmax=wmax_use, eps=self.eps_ir, sve_result=sve)
        bB = sparse_ir.FiniteTempBasis("B", beta=beta, wmax=wmax_use, eps=self.eps_ir, sve_result=sve)
        smpl_wF = sparse_ir.MatsubaraSampling(bF, positive_only=True)
        smpl_wB = sparse_ir.MatsubaraSampling(bB, positive_only=True)
        smpl_tF = sparse_ir.TauSampling(bF)
        tau = smpl_tF.sampling_points
        return {
            "beta": beta, "T": 1.0 / beta,
            "bF": bF, "bB": bB,
            "smpl_wF": smpl_wF, "smpl_wB": smpl_wB, "smpl_tF": smpl_tF,
            "tau": tau, "uB_tau": bB.u(tau), "uF_beta": bF.u(beta), "uF_0": bF.u(0.0),
            "wnF": smpl_wF.sampling_points * np.pi / beta,
            "wnB": smpl_wB.sampling_points * np.pi / beta,
            "trim": int(2 * bF.size // 3),
        }

    def _f_to_tau(self, ir, g_iw):
        return ir["smpl_tF"].evaluate(ir["smpl_wF"].fit(g_iw, axis=0), axis=0).real

    def _tau_to_f(self, ir, g_tau, trim=False):
        g_l = ir["smpl_tF"].fit(g_tau, axis=0)
        if trim:
            g_l[ir["trim"]:] = 0.0
        return ir["smpl_wF"].evaluate(g_l, axis=0)

    def _b_to_tauF(self, ir, w_iw):
        w_l = ir["smpl_wB"].fit(w_iw, axis=0)
        return np.tensordot(ir["uB_tau"].T, w_l, axes=([1], [0])).real

    def _calc_n_k(self, ir, G_iw, chi_ref):
        wnF = ir["wnF"][:, None]
        xi_ref = self.xi0 + chi_ref
        G_ref = 1.0 / (1j * wnF - xi_ref[None, :])
        dG_l = ir["smpl_tF"].fit(self._f_to_tau(ir, G_iw - G_ref), axis=0)
        dn = -(ir["uF_beta"] @ dG_l).real
        f_ref = 1.0 / (np.exp(np.clip(ir["beta"] * xi_ref, -500, 500)) + 1.0)
        return np.clip(f_ref + dn, 0.0, 1.0)

    def _get_kernels_tau(self, ir, mode):
        D_ph = 2.0 * self.wE / (ir["wnB"] ** 2 + self.wE ** 2)
        D_ph_tau = self._b_to_tauF(ir, D_ph)  # (Ntau,)
        if mode == "ph_only":
            return D_ph_tau, None, None
        if mode == "stat":
            return D_ph_tau, None, self.M_WC0
        # Full dynamical W_C - V + instantaneous V
        M_dWC_iw = self._build_dWC_matrices(ir["wnB"])
        M_dWC_tau = self._b_to_tauF(ir, M_dWC_iw)
        return D_ph_tau, M_dWC_tau, self.M_V

    def _apply_normal_sigma(self, ir, G_iw, n_k, D_ph_tau, M_dWC_tau, M_inst, keep_chi=True):
        G_tau = self._f_to_tau(ir, G_iw)  # (Ntau, Nk)
        # Phonon part: -tau_to_f( D_ph_tau * (M_ph @ G_tau) )
        GW_ph_tau = D_ph_tau[:, None] * (G_tau @ self.M_ph.T)
        Sigma = -self._tau_to_f(ir, GW_ph_tau)

        if M_dWC_tau is not None:
            GWC_tau = (M_dWC_tau @ G_tau[:, :, None])[:, :, 0]
            Sigma -= self._tau_to_f(ir, GWC_tau)

        if M_inst is not None:
            # Instantaneous: -M_inst @ n_k
            sig_inst = -(M_inst @ n_k)
            Sigma = Sigma + sig_inst[None, :]

        chi = Sigma.real
        if keep_chi:
            w1, w2 = ir["wnF"][0], ir["wnF"][1]
            c1 = np.interp(self.kf, self.k, chi[0])
            c2 = np.interp(self.kf, self.k, chi[1])
            chi0_kf = c1 - (c2 - c1) * (w1 ** 2) / (w2 ** 2 - w1 ** 2)
            Sigma = (chi - chi0_kf) + 1j * Sigma.imag
        else:
            Sigma = 1j * Sigma.imag
        return Sigma

    def solve_normal(self, ir, norm_mode, D_ph_tau, M_dWC_tau, M_inst, max_iter=60, tol=1e-8, mix=0.5):
        wnF = ir["wnF"][:, None]
        G0 = 1.0 / (1j * wnF - self.xi0[None, :])
        f0 = 1.0 / (np.exp(np.clip(ir["beta"] * self.xi0, -500, 500)) + 1.0)
        if norm_mode == "ph":
            use_dWC, use_inst, keep_chi, one_shot = None, None, True, False
        elif norm_mode == "stat_no_chi":
            use_dWC, use_inst, keep_chi, one_shot = None, None, True, False
        elif norm_mode == "stat_w_chi":
            use_dWC, use_inst, keep_chi, one_shot = None, self.M_WC0, True, False
        elif norm_mode == "dyn_Z":
            use_dWC, use_inst, keep_chi, one_shot = M_dWC_tau, M_inst, False, False
        elif norm_mode == "dyn_G0W0":
            use_dWC, use_inst, keep_chi, one_shot = M_dWC_tau, M_inst, True, True
        elif norm_mode in ("dyn_full", "dyn_chi_sub", "dyn_chi_qp", "dyn_qp_disp"):
            use_dWC, use_inst, keep_chi, one_shot = M_dWC_tau, M_inst, True, False
        else:
            raise ValueError(norm_mode)

        Sigma = np.zeros_like(G0)
        G, n_k = G0.copy(), f0.copy()
        w1, w2 = ir["wnF"][0], ir["wnF"][1]
        for it in range(max_iter):
            S_new = self._apply_normal_sigma(ir, G, n_k, D_ph_tau, use_dWC, use_inst, keep_chi=keep_chi)
            if norm_mode == "dyn_Z":
                S_ph = self._apply_normal_sigma(ir, G, n_k, D_ph_tau, None, None, keep_chi=True)
                S_new = S_ph.real + 1j * S_new.imag
            elif norm_mode == "dyn_chi_sub":
                S_stat = self._apply_normal_sigma(ir, G, n_k, D_ph_tau, None, self.M_WC0, keep_chi=True)
                S_ph = self._apply_normal_sigma(ir, G, n_k, D_ph_tau, None, None, keep_chi=True)
                S_new = (S_new.real - S_stat.real + S_ph.real) + 1j * S_new.imag
            elif norm_mode == "dyn_chi_qp":
                S_ph = self._apply_normal_sigma(ir, G, n_k, D_ph_tau, None, None, keep_chi=True)
                chi_c = S_new.real - S_ph.real
                chi_c_0 = chi_c[0] - (chi_c[1] - chi_c[0]) * (w1 ** 2) / (w2 ** 2 - w1 ** 2)
                S_new = (S_ph.real + (chi_c - chi_c_0[None, :])) + 1j * S_new.imag
            elif norm_mode == "dyn_qp_disp":
                S_ph = self._apply_normal_sigma(ir, G, n_k, D_ph_tau, None, None, keep_chi=True)
                chi_c = S_new.real - S_ph.real
                im_c = S_new.imag - S_ph.imag
                chi_c_0 = chi_c[0] - (chi_c[1] - chi_c[0]) * (w1 ** 2) / (w2 ** 2 - w1 ** 2)
                s1, s2 = im_c[0] / w1, im_c[1] / w2
                dSw_c_k = s1 - (s2 - s1) * (w1 ** 2) / (w2 ** 2 - w1 ** 2)
                Zc_m1 = -dSw_c_k
                S_new = (S_ph.real + (chi_c - chi_c_0[None, :]) + (Zc_m1 * self.xi0)[None, :]) + 1j * S_new.imag
            if one_shot:
                Sigma = S_new
                G = 1.0 / (1j * wnF - self.xi0[None, :] - Sigma)
                break
            err = float(np.max(np.abs(S_new - Sigma)))
            Sigma = (1.0 - mix) * Sigma + mix * S_new
            G = 1.0 / (1j * wnF - self.xi0[None, :] - Sigma)
            n_k = self._calc_n_k(ir, G, Sigma[-1].real)
            if err < tol:
                break
        return Sigma, G, it + 1

    def max_eigenvalue(self, T_K, pair_mode, norm_mode):
        ir = self._build_ir(T_K)
        D_ph_tau, M_dWC_tau, M_inst = self._get_kernels_tau(ir, pair_mode)
        if norm_mode in ("dyn_Z", "dyn_G0W0", "dyn_full", "dyn_chi_sub", "dyn_chi_qp", "dyn_qp_disp") and M_dWC_tau is None:
            _, M_dWC_n, M_inst_n = self._get_kernels_tau(ir, "dyn")
        else:
            M_dWC_n, M_inst_n = M_dWC_tau, M_inst
        Sigma, G, n_it = self.solve_normal(ir, norm_mode, D_ph_tau, M_dWC_n, M_inst_n)
        inv_Theta = np.abs(G) ** 2
        NwF = len(ir["wnF"])
        shape = (NwF, self.Nk)
        dim = NwF * self.Nk

        def matvec(v):
            phi = v.reshape(shape)
            F_tau = self._f_to_tau(ir, (phi * inv_Theta).astype(complex))
            # Phonon part
            Kphi = -self._tau_to_f(ir, D_ph_tau[:, None] * (F_tau @ self.M_ph.T), trim=True).real
            if M_dWC_tau is not None:
                Kphi -= self._tau_to_f(ir, (M_dWC_tau @ F_tau[:, :, None])[:, :, 0], trim=True).real
            if M_inst is not None:
                F0 = (ir["uF_0"] @ ir["smpl_tF"].fit(F_tau, axis=0)).real
                Kphi -= (M_inst @ F0)[None, :]
            return Kphi.reshape(-1)

        op = LinearOperator((dim, dim), matvec=matvec, dtype=float)
        v0 = np.exp(-((self.xi0[None, :] / (3.0 * self.wE)) ** 2) - (ir["wnF"][:, None] / (3.0 * self.wE)) ** 2).reshape(-1)
        vals, _ = eigs(op, k=2, which="LR", v0=v0, tol=1e-6, maxiter=500)
        eig = float(np.max(vals.real))

        # Diagnostics at (kF, 0), including phonon vs Coulomb separation
        w1, w2 = ir["wnF"][0], ir["wnF"][1]
        s1 = np.interp(self.kf, self.k, Sigma[0].imag) / w1
        s2 = np.interp(self.kf, self.k, Sigma[1].imag) / w2
        dSw = float(s1 - (s2 - s1) * (w1 ** 2) / (w2 ** 2 - w1 ** 2))
        n_k_conv = self._calc_n_k(ir, G, Sigma[-1].real)
        S_ph_only = self._apply_normal_sigma(ir, G, n_k_conv, D_ph_tau, None, None, keep_chi=True)
        sp1 = np.interp(self.kf, self.k, S_ph_only[0].imag) / w1
        sp2 = np.interp(self.kf, self.k, S_ph_only[1].imag) / w2
        dSw_ph = float(sp1 - (sp2 - sp1) * (w1 ** 2) / (w2 ** 2 - w1 ** 2))
        dSw_c = dSw - dSw_ph
        c0 = Sigma[0].real - (Sigma[1].real - Sigma[0].real) * (w1 ** 2) / (w2 ** 2 - w1 ** 2)
        m_lo = np.where(self.k < self.kf - 0.01 * self.kf)[0][-1]
        m_hi = np.where(self.k > self.kf + 0.01 * self.kf)[0][0]
        dSe = float((c0[m_hi] - c0[m_lo]) / (self.xi0[m_hi] - self.xi0[m_lo]))
        info = {
            "dSw": dSw, "dSw_ph": dSw_ph, "dSw_c": dSw_c, "dSe": dSe,
            "z": 1.0 / (1.0 - dSw), "z_c": 1.0 / (1.0 - dSw_c),
            "mstar_el": (1.0 - dSw_c) / (1.0 + dSe),
            "mstar": (1.0 - dSw) / (1.0 + dSe), "n_norm_iter": n_it,
            "eig": eig, "eig_imag": float(vals[np.argmax(vals.real)].imag),
            "NwF": NwF, "NwB": len(ir["wnB"]), "Nk": self.Nk, "mu_stat": self.mu_stat,
        }
        return eig, info

    def find_tc(self, pair_mode, norm_mode, T_lo=1.0, T_hi=500.0, tol_K=0.05, T_guess=None):
        f = lambda T: self.max_eigenvalue(T, pair_mode, norm_mode)[0] - 1.0
        if T_guess is not None:
            lo, hi = max(T_lo, 0.55 * T_guess), min(T_hi, 1.55 * T_guess)
            v_lo, v_hi = f(lo), f(hi)
            if v_lo > 0 > v_hi:
                tc = brentq(f, lo, hi, xtol=tol_K, maxiter=25)
                _, info = self.max_eigenvalue(tc, pair_mode, norm_mode)
                return float(tc), info
        Ts = np.geomspace(T_lo, T_hi, 10)
        prev_T, prev_v = None, None
        for T in Ts:
            v = f(T)
            if prev_v is None and v < 0:
                return 0.0, {"below": T_lo, "eig_lo": float(v + 1.0)}
            if prev_v is not None and v < 0 and prev_v > 0:
                tc = brentq(f, prev_T, T, xtol=tol_K, maxiter=25)
                _, info = self.max_eigenvalue(tc, pair_mode, norm_mode)
                return float(tc), info
            prev_T, prev_v = T, v
        return float(T_hi), {"above": T_hi, "eig_hi": float(prev_v + 1.0)}


def sanity_check():
    s = UEGEliashbergExact(2.0, 0.6, 300.0)
    f0 = (s.k <= s.kf).astype(float)
    sigx_num = -(s.M_V @ f0)
    print(f"Fock exact check (rs=2, Nk={s.Nk}): max_err={np.max(np.abs(sigx_num - s.sigx_exact)):.5f}, at kF={sigx_num[s.kf_idx]:.5f} vs exact {s.sigx_exact[s.kf_idx]:.5f}")
    # Check static mu vs analytic TF
    qtf2 = 4.0 * s.kf / np.pi
    mu_tf = (s.kf / (2.0 * np.pi ** 2)) * (2.0 * np.pi / s.kf ** 2) * np.log(1.0 + 4.0 * s.kf ** 2 / qtf2)
    print(f"Static mu_RPA={s.mu_stat:.4f} (mu_TF={mu_tf:.4f})")
    eig10, info10 = s.max_eigenvalue(10.0, "ph_only", "ph")
    print(f"ph_only at T=10 K: eig={eig10:.4f}, dSw={info10['dSw']:+.4f} (expect ~-0.6), imag={info10['eig_imag']:.2e}")


def run_benchmark():
    refs = [
        (2.0, 0.6, 300.0,  {"ph_only": 16.8, "stat": 7.4,  "dyn_ph_norm": 17.8, "dyn_G0W0": 3.0,  "dyn_Z": 9.5,   "dyn_full": 4.4}),
        (2.0, 1.2, 1000.0, {"ph_only": 139.0,"stat": 93.5, "dyn_ph_norm": 140.6,"dyn_G0W0": 48.9, "dyn_Z": 102.1, "dyn_full": 69.2}),
        (5.0, 0.6, 300.0,  {"ph_only": 17.0, "stat": 5.2,  "dyn_ph_norm": 324.1,"dyn_G0W0": 6.9,  "dyn_Z": 48.8,  "dyn_full": 13.6}),
        (5.0, 1.2, 1000.0, {"ph_only": 141.9,"stat": 82.2, "dyn_ph_norm": 436.4,"dyn_G0W0": 45.9, "dyn_Z": 173.5, "dyn_full": 85.2}),
        # Also run H3S valence density r_s = 1.334!
        (1.334, 1.2, 1000.0, {}),
        (1.334, 1.84, 1000.0, {}),
    ]
    out = []
    t0 = time.time()
    for rs, lam, wE, ref in refs:
        s = UEGEliashbergExact(rs, lam, wE, nk_ef=16, nk_mid=12, nk_hi=10, nq_dense=1200, kmax=7.0, eps_ir=1e-9)
        row = {"rs": rs, "lam": lam, "wE_K": wE, "mu_stat": s.mu_stat, "ref": ref, "calc": {}}
        print(f"\n=== UEG rs={rs}, lam={lam}, wE={wE} K (Nk={s.Nk}, mu_stat={s.mu_stat:.4f}) ===", flush=True)
        configs = [
            ("ph_only",     "ph_only",  "ph"),
            ("stat",        "stat",     "stat_no_chi"),
            ("stat_w_chi",  "stat",     "stat_w_chi"),
            ("dyn_ph_norm", "dyn_full", "ph"),
            ("dyn_G0W0",    "dyn_full", "dyn_G0W0"),
            ("dyn_Z",       "dyn_full", "dyn_Z"),
            ("dyn_chi_qp",  "dyn_full", "dyn_chi_qp"),
            ("dyn_qp_disp", "dyn_full", "dyn_qp_disp"),
            ("dyn_full",    "dyn_full", "dyn_full"),
            ("dyn_chi_sub", "dyn_full", "dyn_chi_sub"),
        ]
        for label, pm, nm in configs:
            T_hi = 600.0 if (rs == 5.0 and pm == "dyn_full" and nm == "ph") or lam > 1.5 else 300.0
            tg = ref.get(label, None)
            tc, info = s.find_tc(pm, nm, T_lo=1.0, T_hi=T_hi, tol_K=0.05, T_guess=tg)
            rval = ref.get(label, None)
            diff_str = f" (ref={rval:.1f}, diff={tc-rval:+.2f})" if rval is not None else ""
            print(f"  {label:12s}: Tc={tc:6.2f} K{diff_str} | dSw={info.get('dSw',0):+.4f} dSe={info.get('dSe',0):+.4f} z={info.get('z',0):.4f} m*={info.get('mstar',0):.4f}", flush=True)
            row["calc"][label] = {"Tc_K": round(tc, 3), **info}
        out.append(row)
    print(f"\nElapsed: {time.time()-t0:.1f} s")
    data_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    os.makedirs(data_dir, exist_ok=True)
    with open(os.path.join(data_dir, "ueg_benchmark.json"), "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    sanity_check()
    run_benchmark()
