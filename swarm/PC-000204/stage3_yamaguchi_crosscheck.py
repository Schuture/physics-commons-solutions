#!/usr/bin/env python3
"""
Independent 3N cross-check using exact momentum-space Faddeev equations with
rank-1 separable Yamaguchi potentials V_i(p', p) = -lam_i g_i(p') g_i(p),
g_i(p) = 1 / (p^2 + beta_i^2), matched EXACTLY to two-nucleon (a_0, r_0).

Unlike the zero-range STM equation with a sharp cutoff Lambda + counterterm H_0,
the Yamaguchi Faddeev equation is UV-finite without a cutoff! It provides a
completely independent numerical check of:
  1. Quartet nd scattering length a_nd^{3/2} (zero-range limit beta -> inf
     gives 5.09 fm; finite beta gives ~6.3 fm at physical point!).
  2. Doublet triton binding energy B_3 and the Borromean binding survival on
     BaSc J250 / D251 / C103 (with a rank-1 finite-range 3N force OR direct
     finite-range Yamaguchi prediction compared to STM LO+NLO!).
"""
import json
import os
import numpy as np
from scipy.optimize import brentq

HC = 197.3269804


def yamaguchi_params(a_fm, r0_fm):
    """Exact analytic match of Yamaguchi (beta [MeV], lam_eff = 4pi/(M_N*lam) [MeV^-3])
    to (a_0 [fm], r_0 [fm]). Exact relation: r_0 = 3/beta - 4/(a*beta^2)."""
    a_inv = HC / a_fm   # MeV
    r0 = r0_fm / HC     # MeV^-1
    disc = 9.0 - 16.0 * r0 * a_inv
    if disc <= 0 or r0 <= 0:
        raise ValueError(f"No real Yamaguchi fit for a={a_fm}, r0={r0_fm} (disc={disc})")
    beta = (3.0 + np.sqrt(disc)) / (2.0 * r0)
    # From -a_inv = (4pi*beta^4)/(M_N*lam) - beta/2  =>  (M_N*lam)/(4pi) = beta^4 / (beta/2 - a_inv)
    denom = 0.5 * beta - a_inv
    if denom <= 0:
        raise ValueError(f"Non-positive Yamaguchi coupling denom={denom} for a={a_fm}, r0={r0_fm}")
    # Define c_lam = M_N * lam / (4 pi) [MeV^3] so tau_i(E2) = 1 / (-1/c_lam + 1/(2 beta (beta + sqrt(-M_N E2))^2))
    # Wait check sign! G(p^2) = -M_N / (8 pi beta (beta - ip)^2) = -(M_N/(4pi)) * 1/(2 beta (beta + alpha)^2)
    # t(E2) = -1 / (lam^-1 + G) = -(4pi/M_N) / (1/c_lam - 1/(2 beta (beta + alpha)^2))!
    # Check at alpha = 0 (p = 0): 1/c_lam - 1/(2 beta^3) = (0.5 beta - a_inv)/beta^4 - 0.5/beta^3 = -a_inv / beta^4!
    # So t(0) = -(4pi/M_N) * (-beta^4 / a_inv) = +(4pi/M_N) * a * beta^4 = (4pi/M_N) * a * g(0)^-2! EXACT!
    c_lam = beta**4 / denom
    # Also compute exact bound-state momentum kappa (if a_inv > 0):
    kappa = np.nan
    if a_inv > 0:
        # 1/c_lam = 1/(2 beta (beta + kap)^2) -> (beta + kap)^2 = c_lam / (2 beta)
        kappa = np.sqrt(c_lam / (2.0 * beta)) - beta
    return float(beta), float(c_lam), float(kappa)


def Z_yamaguchi(p, q, ME, bi, bj):
    """Exact S-wave projected exchange kernel Z_ij(p, q; E) for Yamaguchi form factors:
    Z_ij(p, q; E) = (1/2) int_{-1}^1 dz / [ (q^2/4 + p^2 + p.q + bi^2) * (p^2/4 + q^2 + p.q + bj^2) * (p^2+q^2+p.q-ME) ]
    Wait: in Jacobi coordinates, spectator p, pair momentum in dimer j is |p + q/2|;
    in dimer i is |q + p/2|; energy denom is p^2 + q^2 + p.q - ME!"""
    # Use 24-pt Gauss-Legendre angular integration over z = cos(theta) for bulletproof exactness!
    zs, wzs = Z_yamaguchi._gl
    # p: (N1,1,1), q: (1,N2,1), z: (1,1,Nz)
    p_ = p[:, :, None]
    q_ = q[:, :, None]
    pqz = p_ * q_ * zs[None, None, :]
    d1 = p_**2 + 0.25 * q_**2 + pqz + bi**2
    d2 = q_**2 + 0.25 * p_**2 + pqz + bj**2
    d0 = p_**2 + q_**2 + pqz - ME
    return np.sum(wzs[None, None, :] / (d1 * d2 * d0), axis=-1)


Z_yamaguchi._gl = np.polynomial.legendre.leggauss(24)


def tau_yam(q, ME, beta, c_lam):
    """Normalized Yamaguchi dimer propagator: tau = 1 / (-1/c_lam + 1/(2 beta (beta + alpha)^2)),
    scaled to match STM tau_STM = 1/(-a_inv + alpha) in beta -> inf limit via beta^4!
    Actually keep exact units:
      Z_ij ~ beta^-4 * K_STM(p,q), and tau_yam ~ beta^4 * tau_STM!
    Check sign for bound state (alpha = kap < alpha(q)):
      At alpha = kap, -1/c_lam + 1/(2 beta (beta+kap)^2) = 0.
      For alpha > kap, 1/(2 beta (beta+alpha)^2) < 1/c_lam, so denom < 0!
      Wait: in STM, tau_STM = 1/(-kap + alpha) > 0 for alpha > kap!
      So define tau_pos(q) = 1 / (1/c_lam - 1/(2 beta (beta + alpha)^2)) > 0 for alpha > kap!
      Check beta -> inf limit (with c_lam ~ 2 beta^3 * (1 + 2 a_inv/beta)):
      1/c_lam - 1/(2 beta (beta+alpha)^2) = (1/(2 beta^3)) * [(1 - 2 a_inv/beta) - (1 - 2 alpha/beta)] = (-a_inv + alpha) / beta^4!
      So tau_pos -> beta^4 / (-a_inv + alpha) = beta^4 * tau_STM!! EXACT!!
    Check kernel factor: in STM, kernel is (C_ij / pi) * K_one_ex * q^2 dq * tau_STM,
    where K_one_ex = 2 * (0.5 int dz / d0) = int_{-1}^1 dz / d0!
    So Z_yamaguchi (using wzs WITHOUT 0.5!) equals beta_i^-2 * beta_j^-2 * K_one_ex as beta -> inf!
    Hence matrix M_ij = (C_ij / pi) * Z_ij * q^2 dq * tau_pos_j EXACTLY reproduces STM as beta -> inf!"""
    alpha = np.sqrt(0.75 * q**2 - ME)
    return 1.0 / (1.0 / c_lam - 1.0 / (2.0 * beta * (beta + alpha)**2))


def solve_yamaguchi_quartet(a_t_fm, r_t_fm, N=96):
    bt, ct, kt = yamaguchi_params(a_t_fm, r_t_fm)
    # Two-panel grid resolving BOTH IR scale ~ kt and UV form-factor scale ~ bt!
    n1 = N // 2
    n2 = N - n1
    q_split = max(min(5.0 * kt, 0.5 * bt), 1.0)
    x1, w1 = np.polynomial.legendre.leggauss(n1)
    q1 = 0.5 * q_split * (x1 + 1.0)
    dq1 = 0.5 * q_split * w1
    x2, w2 = np.polynomial.legendre.leggauss(n2)
    # Map [-1, 1] -> [q_split, inf) via tangent/rational shifted by 0.5*bt
    s2 = max(0.5 * bt, 5.0 * q_split)
    t2 = 0.5 * (x2 + 1.0)  # [0, 1]
    q2 = q_split + s2 * t2 / (1.0 - t2)
    dq2 = 0.5 * w2 * s2 / (1.0 - t2)**2
    q = np.concatenate([q1, q2])
    dq = np.concatenate([dq1, dq2])
    ME = -kt**2
    Zmat = Z_yamaguchi(q[:, None], q[None, :], ME, bt, bt)
    Z0 = Z_yamaguchi(np.array([[1e-6]]), q[None, :], ME, bt, bt)[0]
    Z00 = Z_yamaguchi(np.array([[1e-6]]), np.array([[1e-6]]), ME, bt, bt)[0, 0]
    tau = tau_yam(q, ME, bt, ct)
    # Residue of tau_pos(q) at q = 0 (alpha = kt):
    # d/dq^2 [1/c_lam - 1/(2 bt (bt + alpha)^2)] = +1/(bt (bt + alpha)^3) * (3/(8 alpha))
    # => Res_q^2(tau_pos) = 8 kt bt (bt + kt)^3 / 3!
    # Check beta -> inf limit: 8 kt bt^4 / 3 (matches STM's (8 kt / 3) * bt^4!).
    # External form factor g_t(0)^2 = bt^-4 -> external factor = (4 kt / 3) * (1 + kt/bt)^3!
    ext_fac = (4.0 / 3.0) * kt * bt * (bt + kt)**3
    A = (-1.0 / np.pi) * Zmat * (q**2 * dq * tau)[None, :]
    t_q = np.linalg.solve(np.eye(N) - A, -ext_fac * Z0)
    f0 = -ext_fac * Z00 + (-1.0 / np.pi) * np.dot(Z0 * q**2 * dq * tau, t_q)
    return {"a_q_fm": float(-f0 * HC), "beta_t_MeV": bt, "kappa_t_MeV": kt}


def solve_yamaguchi_doublet_B3(a_t_fm, r_t_fm, a_s_fm, r_s_fm, MN=938.9187, N=80):
    """Exact rank-1 Yamaguchi 3N doublet ground-state binding energy B_3 (NO 3N force!)."""
    bt, ct, kt = yamaguchi_params(a_t_fm, r_t_fm)
    bs, cs, ks = yamaguchi_params(a_s_fm, r_s_fm)
    x, w = np.polynomial.legendre.leggauss(N)
    scale = 0.4 * max(bt, bs)
    q = scale * (1.0 + x) / (1.0 - x)
    dq = w * 2.0 * scale / (1.0 - x)**2
    q2dq = q**2 * dq

    def max_ev(K3):
        ME = -K3**2
        Ztt = Z_yamaguchi(q[:, None], q[None, :], ME, bt, bt)
        Zts = Z_yamaguchi(q[:, None], q[None, :], ME, bt, bs)
        Zss = Z_yamaguchi(q[:, None], q[None, :], ME, bs, bs)
        tt = tau_yam(q, ME, bt, ct)
        ts = tau_yam(q, ME, bs, cs)
        sw = np.sqrt(np.concatenate([q2dq * tt, q2dq * ts]))
        Kfull = np.empty((2 * N, 2 * N))
        Kfull[:N, :N] = 0.5 * Ztt / np.pi
        Kfull[:N, N:] = 1.5 * Zts / np.pi
        Kfull[N:, :N] = 1.5 * Zts.T / np.pi
        Kfull[N:, N:] = 0.5 * Zss / np.pi
        S = (sw[:, None] * Kfull) * sw[None, :]
        return float(np.linalg.eigvalsh(S)[-1])

    thr = max(kt, 0.0) if np.isfinite(kt) else 0.0
    k_lo = thr + 0.5 if thr > 0 else 0.5
    k_hi = 450.0
    f_lo, f_hi = max_ev(k_lo) - 1.0, max_ev(k_hi) - 1.0
    if f_lo <= 0:
        return {"bound": False, "B3_MeV": 0.0, "K3_MeV": 0.0, "beta_t_MeV": bt, "beta_s_MeV": bs, "max_ev_thr": float(f_lo + 1.0)}
    k3 = brentq(lambda k: max_ev(k) - 1.0, k_lo, k_hi, xtol=1e-3)
    b3 = (k3**2 - thr**2) / MN
    return {"bound": True, "B3_MeV": float(b3), "K3_MeV": float(k3), "beta_t_MeV": bt, "beta_s_MeV": bs, "max_ev_thr": float(f_lo + 1.0)}


class Yamaguchi3NF:
    """UV-finite rank-1 Yamaguchi 2N + rank-1 separable 3N force:
    K_3N(p, q) = (2 * c3 / pi) * h_i(p) * h_j(q),
    with h_i(p) = beta_i^{-2} * (beta_3^2 / (p^2 + beta_3^2)), anchored to exact B_3^phys = 8.482 MeV."""

    def __init__(self, beta3_MeV=400.0, N=80):
        self.beta3 = float(beta3_MeV)
        self.N = int(N)
        x, w = np.polynomial.legendre.leggauss(N)
        scale = 0.4 * max(350.0, beta3_MeV)
        self.q = scale * (1.0 + x) / (1.0 - x)
        self.dq = w * 2.0 * scale / (1.0 - x)**2
        self.q2dq = self.q**2 * self.dq
        self.h0 = (self.beta3**2) / (self.q**2 + self.beta3**2)

    def _build_S0_and_u(self, K3, a_t_fm, r_t_fm, a_s_fm, r_s_fm):
        bt, ct, kt = yamaguchi_params(a_t_fm, r_t_fm)
        bs, cs, ks = yamaguchi_params(a_s_fm, r_s_fm)
        q, q2dq, N = self.q, self.q2dq, self.N
        ME = -K3**2
        Ztt = Z_yamaguchi(q[:, None], q[None, :], ME, bt, bt)
        Zts = Z_yamaguchi(q[:, None], q[None, :], ME, bt, bs)
        Zss = Z_yamaguchi(q[:, None], q[None, :], ME, bs, bs)
        tt = tau_yam(q, ME, bt, ct)
        ts = tau_yam(q, ME, bs, cs)
        sw = np.sqrt(np.concatenate([q2dq * tt, q2dq * ts]))
        K0 = np.empty((2 * N, 2 * N))
        K0[:N, :N] = 0.5 * Ztt / np.pi
        K0[:N, N:] = 1.5 * Zts / np.pi
        K0[N:, :N] = 1.5 * Zts.T / np.pi
        K0[N:, N:] = 0.5 * Zss / np.pi
        S0 = (sw[:, None] * K0) * sw[None, :]
        u = np.concatenate([self.h0 / (bt**2), self.h0 / (bs**2)])
        return S0, sw, u, kt, ks, bt, bs

    def find_c3_for_K3(self, K3_target, a_t_fm, r_t_fm, a_s_fm, r_s_fm):
        """Exact Weinstein-Aronszajn solve for c3 giving a bound state at K3_target."""
        S0, sw, u, *_ = self._build_S0_and_u(K3_target, a_t_fm, r_t_fm, a_s_fm, r_s_fm)
        v = sw * u
        y = np.linalg.solve(np.eye(2 * self.N) - S0, v)
        return float((np.pi / 2.0) / np.dot(v, y))

    def max_ev(self, K3, a_t_fm, r_t_fm, a_s_fm, r_s_fm, c3):
        S0, sw, u, kt, ks, *_ = self._build_S0_and_u(K3, a_t_fm, r_t_fm, a_s_fm, r_s_fm)
        v = sw * u
        S = S0 + (2.0 * c3 / np.pi) * np.outer(v, v)
        return float(np.linalg.eigvalsh(S)[-1]), kt, ks

    def solve_B3(self, a_t_fm, r_t_fm, a_s_fm, r_s_fm, c3, MN=938.9187, k_hi=300.0):
        _, _, kt = yamaguchi_params(a_t_fm, r_t_fm)
        _, _, ks = yamaguchi_params(a_s_fm, r_s_fm)
        thr = max(kt if np.isfinite(kt) else 0.0, ks if np.isfinite(ks) else 0.0, 0.0)
        k_lo = thr + 0.2 if thr > 0 else 0.2
        ev_lo, _, _ = self.max_ev(k_lo, a_t_fm, r_t_fm, a_s_fm, r_s_fm, c3)
        bd = thr**2 / MN if thr > 0 else 0.0
        if ev_lo <= 1.0:
            return {"bound": False, "B3_sep_MeV": 0.0, "B3_tot_MeV": 0.0, "K3_MeV": 0.0, "max_ev_thr": ev_lo, "B_d_MeV": float(bd)}
        k3 = brentq(lambda k: self.max_ev(k, a_t_fm, r_t_fm, a_s_fm, r_s_fm, c3)[0] - 1.0, k_lo, k_hi, xtol=1e-5)
        b3_tot = k3**2 / MN
        return {"bound": True, "B3_sep_MeV": float(b3_tot - bd), "B3_tot_MeV": float(b3_tot), "K3_MeV": float(k3),
                "max_ev_thr": ev_lo, "B_d_MeV": float(bd)}

    def doublet_a_half(self, a_t_fm, r_t_fm, a_s_fm, r_s_fm, c3):
        """Doublet nd scattering length a_nd^{1/2} in Yamaguchi + rank-1 3N force."""
        bt, ct, kt = yamaguchi_params(a_t_fm, r_t_fm)
        bs, cs, _ = yamaguchi_params(a_s_fm, r_s_fm)
        q, q2dq, N = self.q, self.q2dq, self.N
        ME = -kt**2
        Ztt = Z_yamaguchi(q[:, None], q[None, :], ME, bt, bt)
        Zts = Z_yamaguchi(q[:, None], q[None, :], ME, bt, bs)
        Zss = Z_yamaguchi(q[:, None], q[None, :], ME, bs, bs)
        Z0t = Z_yamaguchi(np.array([[1e-6]]), q[None, :], ME, bt, bt)[0]
        Z0s = Z_yamaguchi(np.array([[1e-6]]), q[None, :], ME, bt, bs)[0]
        Z00 = Z_yamaguchi(np.array([[1e-6]]), np.array([[1e-6]]), ME, bt, bt)[0, 0]
        tt = tau_yam(q, ME, bt, ct)
        ts = tau_yam(q, ME, bs, cs)
        w = np.concatenate([q2dq * tt, q2dq * ts])
        u = np.concatenate([self.h0 / (bt**2), self.h0 / (bs**2)])
        u0 = 1.0 / (bt**2)
        Kfull = np.empty((2 * N, 2 * N))
        Kfull[:N, :N] = 0.5 * Ztt / np.pi
        Kfull[:N, N:] = 1.5 * Zts / np.pi
        Kfull[N:, :N] = 1.5 * Zts.T / np.pi
        Kfull[N:, N:] = 0.5 * Zss / np.pi
        Kfull += (2.0 * c3 / np.pi) * np.outer(u, u)
        k0_vec = np.concatenate([0.5 * Z0t, 1.5 * Z0s]) + (2.0 * c3 * u0) * u
        k00 = 0.5 * Z00 + 2.0 * c3 * (u0**2)
        ext_fac = (4.0 / 3.0) * kt * bt * (bt + kt)**3
        t = np.linalg.solve(np.eye(2 * N) - Kfull * w[None, :], ext_fac * k0_vec)
        f0 = ext_fac * k00 + float(np.dot((k0_vec / np.pi) * w, t))
        return float(-f0 * HC)


def main():
    print("=== Independent Yamaguchi Rank-1 Separable Faddeev 3N Cross-Check ===")
    # 1. Quartet nd physical benchmark (classic Yamaguchi: a_3/2 ~ 6.28 fm, zero-range limit -> 5.09 fm!)
    rq_phys = solve_yamaguchi_quartet(5.42, 1.754, N=96)
    print(f"  Quartet physical (a_t=5.42, r_t=1.754): a_nd^(3/2) = {rq_phys['a_q_fm']:.4f} fm (beta_t={rq_phys['beta_t_MeV']:.1f} MeV, kap_t={rq_phys['kappa_t_MeV']:.2f} MeV; exp=6.35(2))")
    # Zero-range limit check: r_t -> 0.02 fm => beta_t -> inf => a_nd -> LO STM 5.0918 fm!
    rq_zr = solve_yamaguchi_quartet(HC / 45.693, 0.02, N=96)
    print(f"  Quartet zero-range limit (kap_t=45.693, r_t=0.02 fm): a_nd^(3/2) = {rq_zr['a_q_fm']:.4f} fm (STM LO: 5.0918 fm)")
    # Unitary limit check:
    rq_u = solve_yamaguchi_quartet(500.0, 0.05, N=96)
    print(f"  Quartet unitary check: a_nd/a_t = {rq_u['a_q_fm']/500.0:.5f} (exact: 1.17907)")

    # 2. Doublet Yamaguchi triton B_3 at Phys, J250 (Tab III & PWQC corr), D251, C103
    script_dir = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(script_dir, "data")
    s1 = json.load(open(os.path.join(data_dir, "stage1_pwqc_results.json")))
    s2 = json.load(open(os.path.join(data_dir, "stage2_eft_results.json")))
    j_m = s1["combined_correlated"]["J250"]["mean"]
    cases = [
        ("Phys_138", 5.42, 1.754, -22.1, 2.68, 938.9),
        ("J250_199_Tab3", -1.0 / 0.13, 2.15, -1.65, 3.97, 969.0),
        ("J250_199_PWQC_corr", 1.0 / j_m[0], j_m[1], 1.0 / j_m[3], j_m[4], 969.0),
        ("D251_283", -4.9, 2.22, -0.79, 5.8, 1039.2),
        ("C103_709", -1.46, 1.76, -0.69, 2.59, 1603.0),
    ]
    rows = []
    print("\n  Doublet Yamaguchi (no 3N force, exact finite-range match to a_0, r_0):")
    for nm, at, rt, as_, rs, mn in cases:
        try:
            r = solve_yamaguchi_doublet_B3(at, rt, as_, rs, MN=mn, N=80)
            print(f"    {nm:10s}: bound={str(r['bound']):5s}, B3={r['B3_MeV']:6.3f} MeV, K3={r['K3_MeV']:6.2f} MeV, "
                  f"bt={r['beta_t_MeV']:.1f}, bs={r['beta_s_MeV']:.1f} MeV, max_ev(thr)={r['max_ev_thr']:.4f}")
            rows.append({"name": nm, **r})
        except Exception as e:
            print(f"    {nm:10s}: FAILED ({e})")

    # Convergence table for Yamaguchi Phys B3 and a_3/2:
    conv = []
    for N in (32, 48, 64, 96, 128):
        aq = solve_yamaguchi_quartet(5.42, 1.754, N=N)["a_q_fm"]
        b3 = solve_yamaguchi_doublet_B3(5.42, 1.754, -22.1, 2.68, MN=938.9, N=N)["B3_MeV"]
        print(f"  Convergence N={N:3d}: a_3/2={aq:.6f} fm, B3={b3:.6f} MeV")
        conv.append({"N": N, "a_q_fm": aq, "B3_MeV": b3})

    # 3. Finite-range (no-3NF) Yamaguchi cross-check of Borromean window & physical-point K_B3_tot
    M0_c, c1_c, g_c = s2["ksw_diag"]["params"][:3]
    def mn_of(mp):
        return (M0_c - 4.0 * c1_c * (mp / 1000.0)**2 - 3.0 * np.pi * g_c**2 * (mp / 1000.0)**3 / (32.0 * np.pi**2 * M0_c**2)) * 1000.0
    dMN_dMpi_phys = -8.0 * c1_c * 0.1381 - 9.0 * g_c**2 * (0.1381**2) / (32.0 * np.pi * M0_c**2)

    borr_yam = {}
    print("\n  Yamaguchi finite-range (no 3NF) Borromean upper edge along Weinberg trajectories:")
    for wkey in ("diag_L400", "corr_L400", "corr_L450"):
        wfw = s2["weinberg_fits"][wkey]
        mps_w = np.array(wfw["Mpi_grid_MeV"])
        tr_w = np.array(wfw["traj_grid_central"])
        mk = (mps_w >= 130.0) & np.all(np.isfinite(tr_w), axis=1)
        mps_w, tr_w = mps_w[mk], tr_w[mk]
        mp_dw = float(brentq(lambda m: float(np.interp(m, mps_w, tr_w[:, 0])), 180.0, 260.0, xtol=0.01))
        def f_yam(m):
            at_v = float(np.interp(m, mps_w, tr_w[:, 0]))
            rt_v = float(np.interp(m, mps_w, tr_w[:, 1]))
            as_v = float(np.interp(m, mps_w, tr_w[:, 2]))
            rs_v = float(np.interp(m, mps_w, tr_w[:, 3]))
            if abs(at_v) < 1e-4:
                at_v = -1e-4
            ry = solve_yamaguchi_doublet_B3(1.0 / at_v, rt_v, 1.0 / as_v, rs_v, MN=mn_of(m), N=64)
            return ry["max_ev_thr"] - 1.0
        rt_y = float(brentq(f_yam, mp_dw + 0.5, 260.0, xtol=0.05))
        print(f"    [{wkey}] M_pi*(d)={mp_dw:.2f} -> M_pi*(t,Yamaguchi)={rt_y:.2f} MeV (width={rt_y - mp_dw:.2f} MeV)")
        borr_yam[wkey] = {
            "Mpi_star_d_MeV": mp_dw,
            "Mpi_star_t_MeV": rt_y,
            "Delta_Borr_MeV": float(rt_y - mp_dw),
        }

    # Physical-point sensitivities K_d, K_{B3-Bd}, K_{B3,tot} in Yamaguchi (no 3NF) for Weinberg_corr_L400
    wf400 = s2["weinberg_fits"]["corr_L400"]
    at_inv_phys = s2["phys"]["a_inv_t"] * HC
    as_inv_phys = s2["phys"]["a_inv_s"] * HC
    r_t_phys, r_s_phys, MN_phys = 1.754, 2.68, 938.9187
    dat0 = wf400["da_inv_dMpi_I0"][0]
    dat1 = wf400["da_inv_dMpi_I1"][0]
    drt0 = wf400["dr0_dMpi_I0_fm_per_MeV"]
    drs0 = wf400["dr0_dMpi_I1_fm_per_MeV"]
    phys_K_yam = {}
    for lbl, drt_, drs_ in [("dr_zero", 0.0, 0.0), ("dr_corr_L400", drt0, drs0)]:
        d = 0.5
        vals = []
        for dm in (-d, 0.0, +d):
            at_v = (at_inv_phys + dat0 * dm) / HC
            as_v = (as_inv_phys + dat1 * dm) / HC
            rt_v = r_t_phys + drt_ * dm
            rs_v = r_s_phys + drs_ * dm
            mn_v = MN_phys + dMN_dMpi_phys * dm
            ry = solve_yamaguchi_doublet_B3(1.0 / at_v, rt_v, 1.0 / as_v, rs_v, MN=mn_v, N=80)
            _, _, kt_y = yamaguchi_params(1.0 / at_v, rt_v)
            bd_y = kt_y**2 / mn_v
            b3_tot_y = ry["K3_MeV"]**2 / mn_v
            vals.append([bd_y, ry["B3_MeV"], b3_tot_y])
        vals = np.array(vals)
        Ks = (138.1 / (2.0 * vals[1])) * ((vals[2] - vals[0]) / (2.0 * d))
        phys_K_yam[lbl] = {
            "B_d_MeV": float(vals[1, 0]),
            "B3_sep_MeV": float(vals[1, 1]),
            "B3_tot_MeV": float(vals[1, 2]),
            "K_d": float(Ks[0]),
            "K_B3_minus_Bd": float(Ks[1]),
            "K_B3_tot": float(Ks[2]),
        }
        print(f"  Yamaguchi phys K [{lbl}]: Bd={vals[1,0]:.3f}, B3_tot={vals[1,2]:.3f} MeV | "
              f"K_d={Ks[0]:+.3f}, K_sep={Ks[1]:+.3f}, K_tot={Ks[2]:+.3f}")

    # 4. Anchored UV-finite Yamaguchi + rank-1 3N force (exact B_3^phys = 8.482 MeV) across beta_3 = 200..600 MeV
    print("\n  Anchored finite-range Yamaguchi + rank-1 3N force (exact B_3^phys = 8.482 MeV):")
    K3_phys = np.sqrt(MN_phys * 8.482)
    at_phys_fm = HC / at_inv_phys
    as_phys_fm = HC / as_inv_phys
    ym_3nf_rows = []
    # Preload central trajectories for diag_L400, corr_L400, corr_L450
    traj_cache = {}
    for wkey in ("diag_L400", "corr_L400", "corr_L450"):
        wfw = s2["weinberg_fits"][wkey]
        mps_w = np.array(wfw["Mpi_grid_MeV"]); tr_w = np.array(wfw["traj_grid_central"])
        mk = (mps_w >= 130.0) & np.all(np.isfinite(tr_w), axis=1)
        mps_w, tr_w = mps_w[mk], tr_w[mk]
        mp_dw = float(brentq(lambda m: float(np.interp(m, mps_w, tr_w[:, 0])), 180.0, 260.0, xtol=0.01))
        traj_cache[wkey] = (mps_w, tr_w, mp_dw)

    for beta3 in (200.0, 300.0, 400.0, 500.0, 600.0):
        ym = Yamaguchi3NF(beta3_MeV=beta3, N=80)
        c3 = ym.find_c3_for_K3(K3_phys, at_phys_fm, r_t_phys, as_phys_fm, r_s_phys)
        a12 = ym.doublet_a_half(at_phys_fm, r_t_phys, as_phys_fm, r_s_phys, c3)
        a12_no3n = ym.doublet_a_half(at_phys_fm, r_t_phys, as_phys_fm, r_s_phys, 0.0)
        ks_dict = {}
        for lbl, drt_, drs_ in [("dr_zero", 0.0, 0.0), ("dr_corr_L400", drt0, drs0)]:
            d = 0.5
            vals = []
            for dm in (-d, 0.0, +d):
                at_f = HC / (at_inv_phys + dat0 * dm)
                as_f = HC / (as_inv_phys + dat1 * dm)
                rt_f = r_t_phys + drt_ * dm
                rs_f = r_s_phys + drs_ * dm
                mn_f = MN_phys + dMN_dMpi_phys * dm
                rr = ym.solve_B3(at_f, rt_f, as_f, rs_f, c3, MN=mn_f)
                vals.append([rr["B_d_MeV"], rr["B3_sep_MeV"], rr["B3_tot_MeV"]])
            vals = np.array(vals)
            Ks = (138.1 / (2.0 * vals[1])) * ((vals[2] - vals[0]) / (2.0 * d))
            ks_dict[lbl] = {"K_d": float(Ks[0]), "K_B3_minus_Bd": float(Ks[1]), "K_B3_tot": float(Ks[2])}
        borr_3nf = {}
        for wkey, (mps_w, tr_w, mp_dw) in traj_cache.items():
            if beta3 != 400.0 and wkey != "corr_L400":
                continue
            def f_ym3(m):
                at_v = float(np.interp(m, mps_w, tr_w[:, 0]))
                rt_v = float(np.interp(m, mps_w, tr_w[:, 1]))
                as_v = float(np.interp(m, mps_w, tr_w[:, 2]))
                rs_v = float(np.interp(m, mps_w, tr_w[:, 3]))
                if abs(at_v) < 1e-4:
                    at_v = -1e-4
                ev, _, _ = ym.max_ev(0.2, 1.0 / at_v, rt_v, 1.0 / as_v, rs_v, c3)
                return ev - 1.0
            rt_3 = float(brentq(f_ym3, mp_dw + 0.1, 260.0, xtol=0.05))
            borr_3nf[wkey] = {"Mpi_star_d_MeV": mp_dw, "Mpi_star_t_MeV": rt_3, "Delta_Borr_MeV": float(rt_3 - mp_dw)}
        rj_3 = ym.solve_B3(1.0 / j_m[0], j_m[1], 1.0 / j_m[3], j_m[4], c3, MN=969.0)
        row_3 = {
            "beta3_MeV": beta3, "c3_beta3_sq": float(c3 * beta3**2),
            "a_half_fm": a12, "a_half_no3nf_fm": a12_no3n,
            "phys_K_corr_L400": ks_dict,
            "borromean_window": borr_3nf,
            "J250_PWQC_corr_max_ev_thr": rj_3["max_ev_thr"],
            "J250_PWQC_corr_bound": rj_3["bound"],
        }
        ym_3nf_rows.append(row_3)
        b400 = borr_3nf["corr_L400"]
        print(f"    beta3={beta3:5.0f}: a_1/2={a12:+.3f} fm | K_tot(dr=0)={ks_dict['dr_zero']['K_B3_tot']:+.3f}, "
              f"K_tot(dr!=0)={ks_dict['dr_corr_L400']['K_B3_tot']:+.3f} | "
              f"corr_L400 M_pi*(t)={b400['Mpi_star_t_MeV']:.2f} (w={b400['Delta_Borr_MeV']:.2f}) | "
              f"J250 max_ev={rj_3['max_ev_thr']:.4f}")

    # Quadrature convergence check for Yamaguchi3NF at beta3=400 MeV (N=48, 80, 128)
    conv_3nf = []
    for N_c in (48, 80, 128):
        ym_c = Yamaguchi3NF(beta3_MeV=400.0, N=N_c)
        c3_c = ym_c.find_c3_for_K3(K3_phys, at_phys_fm, r_t_phys, as_phys_fm, r_s_phys)
        a12_c = ym_c.doublet_a_half(at_phys_fm, r_t_phys, as_phys_fm, r_s_phys, c3_c)
        conv_3nf.append({"N": N_c, "c3_beta3_sq": float(c3_c * 400.0**2), "a_half_fm": a12_c})
        print(f"    Yamaguchi+3NF conv (beta3=400) N={N_c:3d}: c3*b3^2={c3_c*400.0**2:+.8f}, a_1/2={a12_c:+.6f} fm")

    out = {
        "quartet_phys": rq_phys,
        "quartet_zero_range_limit": rq_zr,
        "quartet_unitary_ratio": float(rq_u["a_q_fm"] / 500.0),
        "doublet_ensembles": rows,
        "convergence": conv,
        "borromean_window_yamaguchi": borr_yam,
        "phys_K_yamaguchi_corr_L400": phys_K_yam,
        "anchored_yamaguchi_3nf": ym_3nf_rows,
        "anchored_yamaguchi_3nf_convergence": conv_3nf,
    }
    os.makedirs(data_dir, exist_ok=True)
    out_path = os.path.join(data_dir, "stage3_yamaguchi_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
