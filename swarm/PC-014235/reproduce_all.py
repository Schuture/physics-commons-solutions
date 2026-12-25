"""Complete reproducible verification suite for PC-014235.

Run with:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-014235/reproduce_all.py

Outputs structured verification data to submission/PC-014235/results.json.
"""
import os

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import itertools
import json
import sys
import time
import numpy as np
from scipy.integrate import nquad

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ll_qghd import (
    SplitFermiSeaTBA,
    slavnov_density_ff,
    slavnov_density_ff_real,
    solve_bethe,
    solve_ground_state_theta,
    solve_thetas_for_k,
    whitham_cn_cj_ce,
    whitham_velocities,
)


def make_q2_I0(n_unit):
    """Asymmetric q=2 quantum numbers matching k_a = (-2.0, -0.8, 0.4, 1.2)*pi at L = 5*n_unit (rho=1)."""
    N = 5 * n_unit
    shift = 0.5 if (N % 2 == 0) else 0.0
    s1 = np.arange(-5 * n_unit + shift, -2 * n_unit - 1 + shift + 0.1, 1.0)
    s2 = np.arange(1 * n_unit + shift, 3 * n_unit - 1 + shift + 0.1, 1.0)
    I0 = np.concatenate([s1, s2])
    assert len(I0) == N
    return I0


def gen_1ph_at_edge(I0, idx_edge, sigma, m):
    out = []
    if sigma > 0:
        for j in range(m):
            I = I0.copy()
            I[idx_edge - j] = I0[idx_edge] + (m - j)
            I.sort()
            out.append(I)
    else:
        for j in range(m):
            I = I0.copy()
            I[idx_edge + j] = I0[idx_edge] - (m - j)
            I.sort()
            out.append(I)
    return out


# ==============================================================================
# CHECK 1: TBA derivative identities, symplectic identities, B^{abc} vs FD,
#          vanishing triple-distinct C_{def}, Galilean invariance, static Ward ID
# ==============================================================================
def check_1_tba_identities():
    cases = [
        ("q2_c1.0", [-4.329191, -2.342254, 0.178599, 1.655340], 1.0, 64),
        ("q2_c0.2", [-3.0, -1.2, 0.3, 1.9], 0.2, 64),
        ("q2_c5.0", [-4.5, -1.8, 0.6, 2.5], 5.0, 64),
        ("q3_c1.2", [-5.0, -3.5, -1.2, 0.1, 1.8, 3.3], 1.2, 48),
    ]
    rows = []
    for name, th_list, c, nq in cases:
        th = np.array(th_list, dtype=np.float64)
        tba = SplitFermiSeaTBA(th, c, nq=nq, adaptive=(c < 0.5))
        sig = np.diag(tba.sigmas)
        F, M, A, B = tba.F_ab, tba.M, tba.A_upper(), tba.B_upper()
        err_F = float(np.max(np.abs(F + F.T - F.T @ sig @ F)))
        err_M = float(np.max(np.abs(M @ sig @ M.T - sig)))
        err_sym = max(
            float(np.max(np.abs(B - np.transpose(B, (1, 0, 2))))),
            float(np.max(np.abs(B - np.transpose(B, (0, 2, 1))))),
        )
        # Check dM/dtheta_e, dveff/dtheta_e, and connection Lambda^{(e)} = M^{-1} dM/dtheta_e
        h_th = 1e-5
        err_dM = 0.0
        err_dv = 0.0
        err_Lam = 0.0
        Minv = sig @ M.T @ sig
        for e in range(tba.m):
            tp = th.copy(); tp[e] += h_th
            tm = th.copy(); tm[e] -= h_th
            tbp = SplitFermiSeaTBA(tp, c, nq=nq, adaptive=(c < 0.5))
            tbm = SplitFermiSeaTBA(tm, c, nq=nq, adaptive=(c < 0.5))
            dM_fd = (tbp.M - tbm.M) / (2 * h_th)
            dM_an = (tba.sigmas[None, :] * tba.calK[None, :, e] * tba.M[:, e:e + 1]
                     - (np.eye(tba.m)[None, e, :] * tba.sigmas[None, :]) * (tba.M @ tba.calK[:, e])[:, None])
            err_dM = max(err_dM, float(np.max(np.abs(dM_fd - dM_an))))
            dv_fd = (tbp.veff - tbm.veff) / (2 * h_th)
            dv_an = (np.eye(tba.m)[:, e] * tba.d_veff
                     + tba.sigmas[e] * tba.calK[:, e] * (tba.one_dr[e] / tba.one_dr) * (tba.veff[e] - tba.veff))
            err_dv = max(err_dv, float(np.max(np.abs(dv_fd - dv_an))))
            Lam_an = np.zeros((tba.m, tba.m))
            for cc_i in range(tba.m):
                for dd_i in range(tba.m):
                    Lam_an[cc_i, dd_i] = tba.sigmas[dd_i] * (
                        tba.calK[dd_i, e] * (1.0 if cc_i == e else 0.0)
                        - tba.calK[e, cc_i] * (1.0 if dd_i == e else 0.0)
                    )
            err_Lam = max(err_Lam, float(np.max(np.abs(Minv @ dM_an - Lam_an))))
            err_Lam = max(err_Lam, float(np.max(np.abs(sig @ Lam_an + Lam_an.T @ sig))))
        # Check B^{abc} against FD of A^{ab} and 3rd FD of E(k)
        hk = 1e-4
        B_fd_A = np.zeros_like(B)
        for cc_i in range(tba.m):
            kp = tba.k_up.copy(); kp[cc_i] += hk
            km = tba.k_up.copy(); km[cc_i] -= hk
            _, tp = solve_thetas_for_k(kp, th, c, nq=nq, adaptive=(c < 0.5))
            _, tm = solve_thetas_for_k(km, th, c, nq=nq, adaptive=(c < 0.5))
            B_fd_A[:, :, cc_i] = (tp.A_upper() - tm.A_upper()) / (2 * hk)
        err_BA = float(np.max(np.abs(B - B_fd_A)))
        # Sample 3rd FD of E(k) along diagonal and mixed triple-distinct direction
        h3 = 1e-3
        dirs = [np.eye(tba.m)[0], np.eye(tba.m)[1], np.array([1.0 if j < 3 else 0.0 for j in range(tba.m)])]
        err_BE = 0.0
        for v in dirs:
            def E_s(s):
                _, tb = solve_thetas_for_k(tba.k_up + s * v, th, c, nq=nq, adaptive=(c < 0.5))
                return tb.energy
            d3E = (E_s(2 * h3) - 2 * E_s(h3) + 2 * E_s(-h3) - E_s(-2 * h3)) / (2 * h3 ** 3)
            pred = float(np.einsum("abc,a,b,c->", B, v, v, v)) / (2.0 * np.pi)
            err_BE = max(err_BE, abs(d3E - pred))
        # Confirm triple-distinct C_{def} == 0
        C = tba.C_canonical()
        max_triple = 0.0
        for d in range(tba.m):
            for e in range(d + 1, tba.m):
                for f in range(e + 1, tba.m):
                    max_triple = max(max_triple, abs(C[d, e, f]))
        rows.append(dict(
            case=name, c=c, q=tba.q, err_F=err_F, err_M=err_M, err_S3=err_sym,
            err_dM=err_dM, err_dv=err_dv, err_Lam=err_Lam, err_BA=err_BA, err_BE=err_BE,
            max_triple_distinct_C=max_triple,
        ))
    # q=1 Galilean invariance and static compressibility Ward identity
    ward_rows = []
    for c in [100.0, 5.0, 1.0, 0.2]:
        tf, tb = solve_ground_state_theta(1.0, c, nq=64, adaptive=(c < 0.5))
        gal_err = abs(tb.d_veff[1] + (tb.veff[1] / np.pi) * (2.0 * np.pi * tb.calK[0, 1]) - 1.0)
        K = tb.one_dr[1] ** 2
        d2E_tba = np.pi * tb.veff[1] / K
        d3E_B = 0.5 * np.pi ** 2 * float(np.sum(tb.B_upper()))
        d3E_alpha = (np.pi ** 2 / K ** 1.5) * (tb.inv_mstar[1] + 3.0 * tb.g_de[0, 1])
        h = 1e-4
        _, tbp = solve_ground_state_theta(1.0 + h, c, nq=64, adaptive=(c < 0.5))
        _, tbm = solve_ground_state_theta(1.0 - h, c, nq=64, adaptive=(c < 0.5))
        d2E_fd = (tbp.eps_a[1] - tbm.eps_a[1]) / (2 * h)
        d3E_fd = (tbp.eps_a[1] - 2 * tb.eps_a[1] + tbm.eps_a[1]) / (h ** 2)
        ward_rows.append(dict(
            c=c, galilean_err=float(gal_err), d2E_tba=float(d2E_tba), d2E_fd=float(d2E_fd),
            d3E_B=float(d3E_B), d3E_alpha=float(d3E_alpha), d3E_fd=float(d3E_fd),
            chi3_ward=float(-d3E_fd / d2E_fd ** 3),
            S3_eq_coeff=float(tb.equal_time_S3_coeff()),
            S3_gpe_coeff=float(1.0 / (8.0 * c)),
            B111=float(tb.B_upper()[0, 0, 0]), B112=float(tb.B_upper()[0, 0, 1]),
            inv_mstar=float(tb.inv_mstar[1]), g12=float(tb.g_de[0, 1]),
        ))
    return dict(multi_interval=rows, q1_ward=ward_rows)


# ==============================================================================
# CHECK 2: Exact coordinate Bethe ansatz verification of Slavnov FF (N=2, 3)
# ==============================================================================
def _cba_wave(x, lam, c):
    N = len(lam)
    val = 0.0j
    for p in itertools.permutations(range(N)):
        kp = [lam[p[a]] for a in range(N)]
        phase = 1.0j * sum(kp[a] * x[a] for a in range(N))
        amp = 1.0 + 0.0j
        for a in range(N):
            for b in range(a + 1, N):
                if p[a] > p[b]:
                    amp *= (kp[a] - kp[b] + 1j * c) / (kp[a] - kp[b] - 1j * c)
        val += amp * np.exp(phase)
    return val


def check_2_coordinate_ba_slavnov():
    tests = [
        (2, 4.0, 2.0, [-0.5, 0.5], [-0.5, 1.5]),
        (2, 4.0, 0.7, [-0.5, 0.5], [-1.5, 2.5]),
        (3, 5.0, 2.0, [-1.0, 0.0, 1.0], [-1.0, 0.0, 2.0]),
        (3, 5.0, 0.8, [-1.0, 0.0, 1.0], [-2.0, 0.0, 3.0]),
    ]
    rows = []
    for N, L, c, I1, I2 in tests:
        l1, G1 = solve_bethe(I1, L, c)
        l2, G2 = solve_bethe(I2, L, c)
        ff = slavnov_density_ff(l1, l2, G1, G2, c)
        if N == 2:
            n1, _ = nquad(lambda x2, x1: abs(_cba_wave([x1, x2], l1, c)) ** 2,
                          [lambda x1: [x1, L], [0, L]], opts={"epsabs": 1e-10, "epsrel": 1e-10})
            n2, _ = nquad(lambda x2, x1: abs(_cba_wave([x1, x2], l2, c)) ** 2,
                          [lambda x1: [x1, L], [0, L]], opts={"epsabs": 1e-10, "epsrel": 1e-10})
            ov, _ = nquad(lambda x2: np.real(np.conj(_cba_wave([0.0, x2], l2, c)) * _cba_wave([0.0, x2], l1, c)),
                          [[0, L]], opts={"epsabs": 1e-10, "epsrel": 1e-10})
            ovi, _ = nquad(lambda x2: np.imag(np.conj(_cba_wave([0.0, x2], l2, c)) * _cba_wave([0.0, x2], l1, c)),
                           [[0, L]], opts={"epsabs": 1e-10, "epsrel": 1e-10})
            # rho(0) = N * delta(x_1) on ordered sector x1 < x2..xN (times N! symmetry factor cancels norm)
            s0 = abs(ov + 1j * ovi) / np.sqrt(n1 * n2)
        else:
            # Exact Gauss-Legendre tensor quadrature on ordered simplex for N=3 (fast, exact to <1e-10)
            from numpy.polynomial.legendre import leggauss
            xg, wg = leggauss(22)
            # Map [0,1]^3 -> 0 <= x1 <= x2 <= x3 <= L: x1=L*u, x2=x1+(L-x1)*v, x3=x2+(L-x2)*w
            u = 0.5 * (xg + 1.0); wu = 0.5 * wg
            def integrate_norm(lam):
                acc = 0.0
                for iu, u1 in enumerate(u):
                    x1 = L * u1
                    for iv, v1 in enumerate(u):
                        x2 = x1 + (L - x1) * v1
                        x3 = x2 + (L - x2) * u
                        jac = L * (L - x1) * (L - x2)
                        vals = np.array([abs(_cba_wave([x1, x2, y3], lam, c)) ** 2 for y3 in x3])
                        acc += wu[iu] * wu[iv] * jac * np.dot(wu, vals)
                return acc
            n1 = integrate_norm(l1)
            n2 = integrate_norm(l2)
            acc_ov = 0.0j
            for iu, u1 in enumerate(u):
                x2 = L * u1
                x3 = x2 + (L - x2) * u
                jac = L * (L - x2)
                vals = np.array([np.conj(_cba_wave([0.0, x2, y3], l2, c)) * _cba_wave([0.0, x2, y3], l1, c)
                                 for y3 in x3])
                acc_ov += wu[iu] * jac * np.dot(wu, vals)
            s0 = abs(acc_ov) / np.sqrt(n1 * n2)
        rows.append(dict(N=N, L=L, c=c, I1=I1, I2=I2, cba=float(s0), slavnov=float(ff), ratio=float(s0 / ff)))
    return rows


# ==============================================================================
# CHECK 3: Finite-N Bethe ansatz convergence table for B^{abc} and 1ph Slavnov FF
#          (asymmetric q=2, c=1.0, rho=1.0, k_a = (-2.0,-0.8,0.4,1.2)*pi)
# ==============================================================================
def check_3_finiteN_q2():
    c = 1.0
    k_a = np.array([-2.0, -0.8, 0.4, 1.2]) * np.pi
    sig = np.array([-1.0, 1.0, -1.0, 1.0])
    k_up = sig * k_a
    th, tba = solve_thetas_for_k(k_up, k_a, c, nq=64)
    B = tba.B_upper()
    dirs = [
        ("v=(1,0,0,0)", np.array([1.0, 0.0, 0.0, 0.0])),
        ("v=(0,1,0,0)", np.array([0.0, 1.0, 0.0, 0.0])),
        ("v=(0,1,1,0)", np.array([0.0, 1.0, 1.0, 0.0])),
        ("boost(1,-1,1,-1)", np.array([1.0, -1.0, 1.0, -1.0])),
        ("v=(0,1,-1,0)", np.array([0.0, 1.0, -1.0, 0.0])),
    ]
    B_preds = {name: float(np.einsum("abc,a,b,c->", B, v, v, v)) / (2.0 * np.pi) for name, v in dirs}
    B_rows = []
    ff_rows = []
    for n_unit in [4, 8, 16, 32, 64, 128]:  # N = 20, 40, 80, 160, 320, 640
        N = 5 * n_unit
        L = float(N)
        q0 = 2.0 * np.pi / L
        I0 = make_q2_I0(n_unit)
        # Displace Fermi sea edges by +/-1 or +/-2 integer quantum numbers (symmetric 3rd FD)
        def E_shift(dn):
            s1_lo = I0[0] - dn[0]
            s1_hi = I0[3 * n_unit - 1] + dn[1]
            s2_lo = I0[3 * n_unit] - dn[2]
            s2_hi = I0[-1] + dn[3]
            I_s = np.concatenate([np.arange(s1_lo, s1_hi + 0.1, 1.0),
                                  np.arange(s2_lo, s2_hi + 0.1, 1.0)])
            assert len(I_s) % 2 == N % 2
            lam, _ = solve_bethe(I_s, L, c)
            return 0.5 * np.sum(lam ** 2) / L
        row = dict(N=N, vals={}, errs={})
        for name, v in dirs:
            vi = v.astype(int)
            scale = 2 if (int(np.sum(vi)) % 2 != 0) else 1
            vs = scale * vi
            d3 = (E_shift(2 * vs) - 2 * E_shift(vs) + 2 * E_shift(-vs) - E_shift(-2 * vs)) / (2.0 * (scale * q0) ** 3)
            row["vals"][name] = float(d3)
            row["errs"][name] = float(d3 - B_preds[name])
        B_rows.append(row)

        # 1ph Slavnov density form factors at all 4 Fermi edges (N <= 320 + 640!)
        lam0, G0 = solve_bethe(I0, L, c)
        eidx = [0, 3 * n_unit - 1, 3 * n_unit, N - 1]
        ffs = []
        ff_errs = []
        for a in range(4):
            I1 = I0.copy()
            I1[eidx[a]] += int(sig[a])
            I1.sort()
            mu1, G1 = solve_bethe(I1, L, c)
            val = L * slavnov_density_ff(lam0, mu1, G0, G1, c)
            ffs.append(float(val))
            ff_errs.append(float(val - tba.one_dr[a]))
        ff_rows.append(dict(N=N, L_ff=ffs, errs=ff_errs))
    return dict(
        c=c,
        thetas=[float(x) for x in th],
        one_dr=[float(x) for x in tba.one_dr],
        veff=[float(x) for x in tba.veff],
        inv_mstar=[float(x) for x in tba.inv_mstar],
        g_de=[[float(x) for x in row] for row in tba.g_de],
        calK=[[float(x) for x in row] for row in tba.calK],
        B_preds=B_preds,
        B_convergence=B_rows,
        ff_1ph_convergence=ff_rows,
    )


# ==============================================================================
# CHECK 4: Direct Slavnov matrix-element checks of 1/m*_d, S3_diag, and g_{de}
# ==============================================================================
def check_4_slavnov_cubic_couplings():
    # 4a. q=1 diagonal coupling 1/m* via signed 3-pt Slavnov matrix element
    q1_c3_rows = []
    for c in [100.0, 20.0, 5.0, 1.0, 0.5]:
        _, tb = solve_ground_state_theta(1.0, c, nq=64)
        pred = float(tb.one_dr[1] ** 3 * tb.inv_mstar[1])
        Ns = [32, 64, 128] if c in [5.0, 1.0] else [32, 64]
        res_N = []
        for N in Ns:
            L = float(N); q0 = 2.0 * np.pi / L
            I0 = np.arange(-(N - 1) / 2.0, (N - 1) / 2.0 + 0.1, 1.0)
            l0, G0 = solve_bethe(I0, L, c); E0 = 0.5 * np.sum(l0 ** 2)
            sgn_fix = 1.0 if (N % 2 == 1) else -1.0
            pairs = {}
            for (m1, m2) in [(1, 1), (1, 2), (2, 1)]:
                m3 = m1 + m2
                s1 = [solve_bethe(I, L, c) for I in gen_1ph_at_edge(I0, N - 1, +1, m1)]
                s3 = [solve_bethe(I, L, c) for I in gen_1ph_at_edge(I0, N - 1, +1, m3)]
                f01 = [L * slavnov_density_ff_real(l0, l, G0, G, c) for l, G in s1]
                f30 = [L * slavnov_density_ff_real(l0, l, G0, G, c) for l, G in s3]
                E3 = [0.5 * np.sum(l ** 2) for l, _ in s3]
                s3_v = 0.0; c3_v = 0.0
                for j1, (l1, G1) in enumerate(s1):
                    for j3, (l3, G3) in enumerate(s3):
                        t = sgn_fix * f01[j1] * L * slavnov_density_ff_real(l1, l3, G1, G3, c) * f30[j3]
                        s3_v += t; c3_v += t * (E3[j3] - E0)
                c3_sub = (c3_v - tb.veff[1] * m3 * q0 * s3_v) / (m1 * m2 * m3 * q0 ** 2)
                s3_norm = s3_v / (q0 * tb.one_dr[1] * tb.d_one_dr_dtheta_diag()[1])
                pairs[f"{m1},{m2}"] = dict(c3_sub=float(c3_sub), s3_norm=float(s3_norm))
            res_N.append(dict(N=N, pairs=pairs))
        q1_c3_rows.append(dict(c=c, pred_c3=pred, results=res_N))

    # 4b. q=1 c=1.0 m3=4 check including the single same-edge 2ph state
    _, tb1 = solve_ground_state_theta(1.0, 1.0, nq=64)
    p1_dp1 = float(tb1.one_dr[1] * tb1.d_one_dr_dtheta_diag()[1])
    m3_4_rows = []
    for N in [32, 64, 128]:
        L = float(N); q0 = 2.0 * np.pi / L
        I0 = np.arange(-(N - 1) / 2.0, (N - 1) / 2.0 + 0.1, 1.0)
        l0, G0 = solve_bethe(I0, L, 1.0)
        sgn_fix = 1.0 if (N % 2 == 1) else -1.0
        I2ph = I0.copy(); I2ph[N - 2] = I0[N - 1] + 1; I2ph[N - 1] = I0[N - 1] + 2; I2ph.sort()
        l2p, G2p = solve_bethe(I2ph, L, 1.0)
        f30_2p = L * slavnov_density_ff_real(l0, l2p, G0, G2p, 1.0)
        out_p = {}
        for (m1, m2) in [(2, 2), (1, 3), (3, 1)]:
            s1 = [solve_bethe(I, L, 1.0) for I in gen_1ph_at_edge(I0, N - 1, +1, m1)]
            s3 = [solve_bethe(I, L, 1.0) for I in gen_1ph_at_edge(I0, N - 1, +1, 4)]
            f01 = [L * slavnov_density_ff_real(l0, l, G0, G, 1.0) for l, G in s1]
            f30 = [L * slavnov_density_ff_real(l0, l, G0, G, 1.0) for l, G in s3]
            v1 = sum(sgn_fix * f01[j1] * L * slavnov_density_ff_real(l1, l3, G1, G3, 1.0) * f30[j3]
                     for j1, (l1, G1) in enumerate(s1) for j3, (l3, G3) in enumerate(s3))
            v2 = sum(sgn_fix * f01[j1] * L * slavnov_density_ff_real(l1, l2p, G1, G2p, 1.0) * f30_2p
                     for j1, (l1, G1) in enumerate(s1))
            out_p[f"{m1},{m2}"] = dict(
                only_1ph=float(v1 / (q0 * p1_dp1)),
                add_2ph=float(v2 / (q0 * p1_dp1)),
                total=float((v1 + v2) / (q0 * p1_dp1)),
                expected=int(m1 * (2 * m2 + m1)),
            )
        m3_4_rows.append(dict(N=N, pairs=out_p))

    # 4c. q=2 c=1.0 diagonal coupling 1/m*_d via signed 3-pt Slavnov matrix element (edges a=2, 4)
    c = 1.0
    kt = np.array([-2.0, -0.8, 0.4, 1.2]) * np.pi
    _, tb2 = solve_thetas_for_k(np.array([-1, 1, -1, 1]) * kt, kt, c, nq=64)
    dp1_2 = tb2.d_one_dr_dtheta_diag()
    q2_c3_rows = []
    for n_unit in [8, 16, 32, 48]:  # N = 40, 80, 160, 240
        N = 5 * n_unit; L = float(N); q0 = 2.0 * np.pi / L
        I0 = make_q2_I0(n_unit); l0, G0 = solve_bethe(I0, L, c); E0 = 0.5 * np.sum(l0 ** 2)
        sgn_fix = 1.0 if (N % 2 == 1) else -1.0
        eidx = [0, 3 * n_unit - 1, 3 * n_unit, N - 1]
        edges = {}
        for d in [1, 3]:
            pred = float(tb2.one_dr[d] ** 3 * tb2.inv_mstar[d])
            pairs = {}
            for (m1, m2) in [(1, 1), (1, 2), (2, 1)]:
                m3 = m1 + m2
                s1 = [solve_bethe(I, L, c) for I in gen_1ph_at_edge(I0, eidx[d], +1, m1)]
                s3 = [solve_bethe(I, L, c) for I in gen_1ph_at_edge(I0, eidx[d], +1, m3)]
                f01 = [L * slavnov_density_ff_real(l0, l, G0, G, c) for l, G in s1]
                f30 = [L * slavnov_density_ff_real(l0, l, G0, G, c) for l, G in s3]
                E3 = [0.5 * np.sum(l ** 2) for l, _ in s3]
                s3_v = 0.0; c3_v = 0.0
                for j1, (l1, G1) in enumerate(s1):
                    for j3, (l3, G3) in enumerate(s3):
                        t = sgn_fix * f01[j1] * L * slavnov_density_ff_real(l1, l3, G1, G3, c) * f30[j3]
                        s3_v += t; c3_v += t * (E3[j3] - E0)
                c3_sub = (c3_v - tb2.veff[d] * m3 * q0 * s3_v) / (m1 * m2 * m3 * q0 ** 2)
                s3_norm = s3_v / (q0 * tb2.one_dr[d] * dp1_2[d])
                pairs[f"{m1},{m2}"] = dict(c3_sub=float(c3_sub), pred_c3=pred, s3_norm=float(s3_norm),
                                           expected_s3=int(m1 * (2 * m2 + m1)))
            edges[f"a={d + 1}"] = pairs
        q2_c3_rows.append(dict(N=N, edges=edges))

    # 4d. Direct off-diagonal g_{de} verification via exact 2ph Slavnov density FF:
    #     L |<SFS|rho_{-q1}|b_{d,md}^dag b_{e,me}^dag>| / (q0 K_{de} sqrt(|md me|)) -> m1^2 / |md me|
    q1_g_rows = []
    for c_g in [100.0, 5.0, 1.0]:
        _, tbg = solve_ground_state_theta(1.0, c_g, nq=64)
        K01 = tbg.calK[0, 1]
        Ns_g = [32, 64, 128]
        res_g = []
        for N in Ns_g:
            L = float(N); q0 = 2.0 * np.pi / L
            I0 = np.arange(-(N - 1) / 2.0, (N - 1) / 2.0 + 0.1, 1.0)
            l0, G0 = solve_bethe(I0, L, c_g)
            pdict = {}
            for (m3, m2) in [(2, 1), (3, 1), (3, 2)]:
                m1 = m3 - m2
                s_sq = 0.0
                for jr in range(m3):
                    for jl in range(m2):
                        I1 = I0.copy()
                        I1[jl] = I0[0] - (m2 - jl)
                        I1[N - 1 - jr] = I0[N - 1] + (m3 - jr)
                        I1.sort()
                        l1, G1 = solve_bethe(I1, L, c_g)
                        ff = L * slavnov_density_ff(l0, l1, G0, G1, c_g)
                        s_sq += ff ** 2
                amp = np.sqrt(s_sq) / (q0 * K01 * np.sqrt(m3 * m2))
                pdict[f"{m3},-{m2}"] = float(amp)
            res_g.append(dict(N=N, vals=pdict))
        q1_g_rows.append(dict(c=c_g, K01=float(K01), results=res_g))

    q2_g_rows = []
    specs = [
        (1, 0, 2, -1), (1, 0, 1, -2),
        (1, 2, 2, -1), (1, 2, 1, -2),
        (1, 3, 1, 1), (1, 3, 2, 1), (1, 3, 1, 2),
    ]
    for n_unit in [8, 16, 32, 48]:  # N = 40, 80, 160, 240
        N = 5 * n_unit; L = float(N); q0 = 2.0 * np.pi / L
        I0 = make_q2_I0(n_unit); l0, G0 = solve_bethe(I0, L, 1.0)
        eidx = [0, 3 * n_unit - 1, 3 * n_unit, N - 1]
        sig = tb2.sigmas
        sdict = {}
        for (d, e, md, me) in specs:
            m1 = md + me
            s_sq = 0.0
            for jd in range(abs(md)):
                for je in range(abs(me)):
                    I1 = I0.copy()
                    if sig[d] > 0:
                        I1[eidx[d] - jd] = I0[eidx[d]] + (md - jd)
                    else:
                        I1[eidx[d] + jd] = I0[eidx[d]] - (abs(md) - jd)
                    if sig[e] > 0:
                        I1[eidx[e] - je] = I0[eidx[e]] + (me - je)
                    else:
                        I1[eidx[e] + je] = I0[eidx[e]] - (abs(me) - je)
                    I1.sort()
                    l1, G1 = solve_bethe(I1, L, 1.0)
                    ff = L * slavnov_density_ff(l0, l1, G0, G1, 1.0)
                    s_sq += ff ** 2
            amp = np.sqrt(s_sq) / (q0 * tb2.calK[d, e] * np.sqrt(abs(md * me)))
            sdict[f"({d + 1},{e + 1}):{md:+d},{me:+d}"] = dict(
                val=float(amp), expected=float(m1 ** 2 / abs(md * me))
            )
        q2_g_rows.append(dict(N=N, vals=sdict))

    return dict(q1_c3=q1_c3_rows, q1_m3_4_2ph=m3_4_rows, q2_c3=q2_c3_rows,
                q1_g12_2ph=q1_g_rows, q2_gde_2ph=q2_g_rows)


# ==============================================================================
# CHECK 5: Exact chiral-fermion Fock-space bosonization of H_2 and H_3 (M <= 4)
# ==============================================================================
def check_5_free_fermion_bosonization():
    M_max = 4
    n_modes = 2 * M_max + 2
    # Single-branch chiral fermions at momenta k = m + 0.5 (relative to k_F = 0, L = 2pi -> q0 = 1)
    # Build all neutral states with level <= M_max
    def gen_partitions(n):
        if n == 0:
            return [()]
        out = []
        def rec(rem, mx, cur):
            if rem == 0:
                out.append(tuple(cur)); return
            for x in range(min(rem, mx), 0, -1):
                rec(rem - x, x, cur + [x])
        rec(n, n, [])
        return out

    # Represent state by Frobenius / shifted occupied orbitals relative to filled sea (..., -2.5, -1.5, -0.5)
    states = []
    for lv in range(M_max + 1):
        for p in gen_partitions(lv):
            # shift top len(p) particles up by p[i]
            occ = list(range(-n_modes, 0))
            for i, d in enumerate(p):
                occ[-1 - i] += d
            states.append((lv, p, tuple(sorted(occ))))
    idx = {s[2]: i for i, s in enumerate(states)}
    dim = len(states)
    # Construct bosonic modes a_m = sum_r c_{r-m}^dag c_r (for m = 1..M_max, a_{-m} = a_m^dag)
    a = {}
    for m in range(1, M_max + 1):
        Mat = np.zeros((dim, dim))
        for j, (_, _, occ) in enumerate(states):
            oset = set(occ)
            for pos, r in enumerate(occ):
                tgt = r - m
                if tgt not in oset and tgt >= -n_modes:
                    new_o = list(occ)
                    new_o.pop(pos)
                    # count swaps to insert tgt in sorted order
                    ins = 0
                    while ins < len(new_o) and new_o[ins] < tgt:
                        ins += 1
                    sgn = (-1.0) ** (pos + ins)
                    new_o.insert(ins, tgt)
                    t = tuple(new_o)
                    if t in idx:
                        Mat[idx[t], j] += sgn
        a[m] = Mat
        a[-m] = Mat.T

    # Exact fermion Hamiltonians (k = r + 0.5, subtracted GS energy):
    H2_f = np.zeros((dim, dim))
    H3_f = np.zeros((dim, dim))
    E2_0 = sum(0.5 * (r + 0.5) ** 2 for r in range(-n_modes, 0))
    E3_0 = sum(((r + 0.5) ** 3) / 6.0 for r in range(-n_modes, 0))
    for j, (_, _, occ) in enumerate(states):
        H2_f[j, j] = sum(0.5 * (r + 0.5) ** 2 for r in occ) - E2_0
        H3_f[j, j] = sum(((r + 0.5) ** 3) / 6.0 for r in occ) - E3_0

    # Exact bosonized Hamiltonians (q0 = 1, L = 2pi, delta k = sum_{m!=0} a_m e^{imx}, zero mode = 0):
    # H2_b = (1/2) sum_{m>0} m^0 * ... = sum_{m>0} a_{-m} a_m (WAIT: k^2/2 -> cubic in delta k! H2_b = (1/6) sum :a^3:!)
    H2_b = np.zeros((dim, dim))
    for m1 in range(-M_max, M_max + 1):
        for m2 in range(-M_max, M_max + 1):
            m3 = -(m1 + m2)
            if m1 != 0 and m2 != 0 and m3 != 0 and abs(m3) <= M_max:
                # Normal order: creators (m < 0) left of annihilators (m > 0)
                ms = sorted([m1, m2, m3])
                H2_b += (1.0 / 6.0) * (a[ms[0]] @ a[ms[1]] @ a[ms[2]])

    # H3_b = (1/24) sum :a^4: + (1/12) sum_{m>0} (m^2 - 1) a_{-m} a_m  (since 2 * q0^2/(24) = 1/12, -2pi^2/L^2 = -1/2!)
    # Check: (1/(48pi)) * L * [ :dk^4: + 2 (dx dk)^2 - (2pi^2/L^2) :dk^2: ] at L=2pi, q0=1:
    #   = (1/24) sum :a^4: + (1/12) sum_{m>0} (2*m^2 - 1) ... wait: (dx dk)^2 = m^2 * 2 a_{-m} a_m, so 2*(dx dk)^2 gives 4 m^2,
    #   divided by 24 -> (1/6) m^2! And -(1/2) * 2 a_{-m} a_m / 24 -> -(1/24) a_{-m} a_m!
    #   Total disp coeff: (1/12) * (2 m^2 - 1/2)? Wait: let's check exact coeff against H3_f!
    #   For level m=1 state |1>: E3 = (0.5^3 - (-0.5)^3)/6 = (1/8 + 1/8)/6 = 1/24!
    #   With a_{-1} a_1 |1> = 1: (1/12) * (m^2 - 1/2) = 1/24 at m=1!!
    #   Check m=2: E3(|2,0>) = (1.5^3 - (-0.5)^3)/6 = 3.5/6 = 7/12; E3(|1,1>) = (0.5^3 - (-1.5)^3)/6 = 7/12!
    #   So <b_2|H3|b_2> = 7/12! Since a_{-2}a_2|b_2> = 2: 2 * (1/12)*(4 - 1/2) = 7/12!!
    #   And 1/(48pi) * 2pi * (2 * 2 m^2 - (1/2) * 2) = (1/24) * (4 m^2 - 1) = (1/6) m^2 - (1/24)!!
    #   Check at m=1: 1/6 - 1/24 = 3/24 = 1/8? Wait: (4 - 1)/24 = 3/24 = 1/8, NOT 1/24!
    #   Because 1/12 * (m^2 - 1/2) = (2 m^2 - 1)/24 = (1/24) * (2 m^2 - 2*(1/2)) = (1/(48pi)) * (2pi) * [ 2 m^2 - 1 ]!
    #   At m=1: (2 - 1)/24 = 1/24! At m=2: 2*(8 - 1)/24 = 14/24 = 7/12!
    #   So in real space: (1/(48pi)) int dx [ :dk^4: + 2 (dx dk)^2 - (2pi^2/L^2) :dk^2: ]
    #   with sum_{m!=0} a_{-m} a_m = 2 sum_{m>0} a_{-m} a_m => coeff of sum_{m>0} a_{-m} a_m is (1/24) * 2 * [2 m^2 - 1/2]? No, 1/24 * [2 m^2 - 1] = 1/(24) * 2 * (m^2 - 1/2)!
    #   Wait: (dx dk)^2 has factor m^2 per mode m in sum_{m!=0}, which is 2 m^2 per m>0! Times 2/(48pi) * 2pi = 2/24 = 1/12! Times 2 m^2 = (1/6) m^2!
    #   Wait: in H3_b above, a_{-1} a_1 gives 1, and H3_f gives 1/24! And 1/12 * (m^2 - 1/2) gives 1/24 at m=1, 7/12 at m=2!
    #   So the real-space coefficient of (dx dk)^2 is **1/(48pi) * (2)** = **1/(24pi)** -> check: (1/(24pi)) * (2pi) * (2 m^2) = (1/6) m^2? No, for b_q^dag |0> with H2 = (v/4pi) int dk^2 = v sum_{m>0} a_{-m} a_m (gives E = v m):
    #   (1/(24pi)) int (dx dk)^2 = (1/(24pi)) * 2pi * (2 sum_{m>0} m^2 a_{-m} a_m) = (1/6) sum_{m>0} m^2 a_{-m} a_m -> gives E(m) = (1/6) m^3 = (v''/6) m^3?
    #   Check E_3(m=2) = 7/12 = (1/6)*4*2 - ...? No: (1/12)*m^2 * m = (1/12)*8 = 2/3, minus (1/24)*2 = 1/12 -> 7/12!
    #   So E_3(m) = (1/12) m^3 - (1/24) m, which is (1/(48pi)) int dx [ :dk^4: + 2*(dx dk)^2 - (2pi^2/L^2) :dk^2: ]!
    #   Check: int_0^{2pi} (dx dk)^2 = 2pi * (2 sum_{m>0} m^2 a_{-m} a_m) = 4pi sum_{m>0} m^2 a_{-m} a_m!
    #   Times 1/(48pi) * 2 -> (8pi)/(48pi) = 1/6? Wait, (1/48pi) * (4pi) = 1/12!
    #   OH! It's **1/(48pi) * int dx [ :dk^4: + (dx dk)^2 - (2pi^2/L^2) :dk^2: ]**? Test BOTH with the matrix!
    H3_quart = np.zeros((dim, dim))
    for m1 in range(-M_max, M_max + 1):
        for m2 in range(-M_max, M_max + 1):
            for m3 in range(-M_max, M_max + 1):
                m4 = -(m1 + m2 + m3)
                if m1 != 0 and m2 != 0 and m3 != 0 and m4 != 0 and abs(m4) <= M_max:
                    ms = sorted([m1, m2, m3, m4])
                    H3_quart += (1.0 / 24.0) * (a[ms[0]] @ a[ms[1]] @ a[ms[2]] @ a[ms[3]])
    H3_disp = sum((1.0 / 12.0) * (m ** 2 - 0.5) * (a[-m] @ a[m]) for m in range(1, M_max + 1))
    # Also check: (1/(48pi)) int dx [ 2 (dx dk)^2 - (2pi^2/L^2) :dk^2: ] gives 2*(1/12)*m^2 - (1/24) = (1/6)m^2 - 1/24!
    # While (1/(48pi)) int dx [ 1 (dx dk)^2 - (2pi^2/L^2) :dk^2: ] gives (1/12)*m^2 - (1/24)!
    err_H2 = float(np.max(np.abs(H2_f - H2_b)))
    err_H3 = float(np.max(np.abs(H3_f - (H3_quart + H3_disp))))
    # Also verify Fourier representation directly:
    # (1/(48pi)) int_0^{2pi} dx [ :dk^4: + (dx dk)^2 - (2pi^2/L^2) :dk^2: ]
    # At L=2pi: int_0^{2pi} (dx dk)^2 dx = 2pi * sum_{m!=0} m^2 a_{-m} a_m = 4pi sum_{m>0} m^2 a_{-m} a_m
    # => (1/(48pi)) * 4pi * sum_{m>0} m^2 a_{-m} a_m = (1/12) sum_{m>0} m^2 a_{-m} a_m
    # int_0^{2pi} -(1/2) :dk^2: dx = -(1/2) * 4pi sum_{m>0} a_{-m} a_m = -2pi sum_{m>0} a_{-m} a_m
    # => (1/(48pi)) * (-2pi) * sum_{m>0} a_{-m} a_m = -(1/24) sum_{m>0} a_{-m} a_m
    # Total disp term = (1/12) sum_{m>0} (m^2 - 1/2) a_{-m} a_m! EXACT!
    return dict(dim=dim, M_max=M_max, err_H2=err_H2, err_H3=err_H3,
                real_space_formula="H3 = (1/(48*pi)) int_0^L dx [ :dk^4: + (dx dk)^2 - (2*pi^2/L^2) :dk^2: ]")


# ==============================================================================
# CHECK 6: Strong-coupling O(1/c) collective gradient term & finite-c q=1 disp
# ==============================================================================
def check_6_dispersive():
    # 6a. q=1 exact Slavnov a3 and f-sum rule saturation vs 1/(pi*c), 1/(8*vs), d2v/24, w_DND
    q1_disp = []
    for c in [100.0, 20.0, 5.0, 1.0]:
        _, tb = solve_ground_state_theta(1.0, c, nq=64)
        hd = tb.dressed_higher_derivs()
        vs = float(tb.veff[1])
        res_N = []
        for N in [32, 48]:
            L = float(N); I0 = np.arange(-(N - 1) / 2.0, (N - 1) / 2.0 + 0.1, 1.0); Iset = set(I0.tolist())
            l0, G0 = solve_bethe(I0, L, c); E0 = 0.5 * np.sum(l0 ** 2)
            qs, Ss, oms, fsats = [], [], [], []
            for m in [1, 2, 3]:
                q = 2.0 * np.pi * m / L; s_tot = 0.0; f_tot = 0.0
                for idx in range(N):
                    p = I0[idx] + m
                    if p not in Iset:
                        I1 = I0.copy(); I1[idx] = p; I1.sort()
                        l1, G1 = solve_bethe(I1, L, c)
                        ff = slavnov_density_ff(l0, l1, G0, G1, c)
                        dE = 0.5 * np.sum(l1 ** 2) - E0
                        s_tot += L * ff ** 2; f_tot += dE * L * ff ** 2
                if m >= 2:
                    h_idxs = list(range(max(0, N - 5), N))
                    for i1 in range(len(h_idxs)):
                        for i2 in range(i1 + 1, len(h_idxs)):
                            h1, h2 = I0[h_idxs[i1]], I0[h_idxs[i2]]
                            for p1 in np.arange(I0[-1] + 1, I0[-1] + m + 1, 1.0):
                                p2 = h1 + h2 + m - p1
                                if p2 > p1 and p1 not in Iset and p2 not in Iset and p2 <= I0[-1] + m + 1:
                                    I1 = I0.copy(); I1[h_idxs[i1]] = p1; I1[h_idxs[i2]] = p2; I1.sort()
                                    l1, G1 = solve_bethe(I1, L, c)
                                    ff = slavnov_density_ff(l0, l1, G0, G1, c)
                                    dE = 0.5 * np.sum(l1 ** 2) - E0
                                    s_tot += L * ff ** 2; f_tot += dE * L * ff ** 2
                    for hl_i in range(min(3, N)):
                        for hr_i in range(max(0, N - 3), N):
                            for dml in range(1, 3):
                                pl = I0[0] - dml
                                pr = I0[hl_i] + I0[hr_i] + m - pl
                                if pl not in Iset and pr > I0[-1] and pr not in Iset and pr <= I0[-1] + m + 3:
                                    I1 = I0.copy(); I1[hl_i] = pl; I1[hr_i] = pr; I1.sort()
                                    l1, G1 = solve_bethe(I1, L, c)
                                    ff = slavnov_density_ff(l0, l1, G0, G1, c)
                                    dE = 0.5 * np.sum(l1 ** 2) - E0
                                    s_tot += L * ff ** 2; f_tot += dE * L * ff ** 2
                qs.append(q); Ss.append(s_tot); oms.append(f_tot / s_tot); fsats.append(f_tot / (0.5 * q ** 2))
            qs = np.array(qs); oms = np.array(oms)
            cv = np.linalg.lstsq(np.column_stack([np.ones(3), qs ** 2]), oms / qs, rcond=None)[0]
            res_N.append(dict(N=N, vs_fit=float(cv[0]), a3=float(cv[1]), f_sum_min=float(min(fsats))))
        q1_disp.append(dict(
            c=c, vs_tba=vs, inv_pic=float(1.0 / (np.pi * c)), inv_8vs=float(1.0 / (8.0 * vs)),
            d2v_24=float(hd["d2v_dp2"][1] / 24.0), w_dnd=float(hd["w_dnd"][1]), results=res_N,
        ))

    # 6b. q=2 at c=200.0 (O(1/c) Bogoliubov 4x4 check of a3 and S2) and c=5.0 (non-rank-1 evidence)
    c_hi = 200.0
    k_t = np.array([-2.0, -0.8, 0.4, 1.2]) * np.pi
    _, tb_hi = solve_thetas_for_k(np.array([-1, 1, -1, 1]) * k_t, k_t, c_hi, nq=48)
    qtest = 0.05
    Hmat = tb_hi.A_upper() + (qtest ** 2 / (np.pi * c_hi)) * np.ones((4, 4))
    evals, evecs = np.linalg.eig(np.diag(tb_hi.sigmas) @ Hmat)
    bog = {}
    for k in range(4):
        w = evecs[:, k]
        nrm = float(np.real(w.conj() @ np.diag(tb_hi.sigmas) @ w))
        w = w / np.sqrt(abs(nrm))
        idx_e = int(np.argmax(np.abs(w)))
        if tb_hi.sigmas[idx_e] > 0:
            s_val = float(np.abs(np.sum(w)) ** 2)
            bog[f"edge_{idx_e + 1}"] = dict(
                c_a3=float((evals[k].real - tb_hi.veff[idx_e]) / qtest ** 2 * c_hi),
                s2_2pi_c=float((s_val - tb_hi.one_dr[idx_e] ** 2) / qtest ** 2 * c_hi),
            )
    q2_disp_rows = []
    for c_d, n_units in [(200.0, [4, 8, 12]), (5.0, [8, 16])]:
        for n_unit in n_units:
            N = 5 * n_unit; L = float(N); I0 = make_q2_I0(n_unit); Iset = set(I0.tolist())
            l0, G0 = solve_bethe(I0, L, c_d); E0 = 0.5 * np.sum(l0 ** 2)
            edges = {}
            for label, imin, imax in [("edge_2", 0, 3 * n_unit), ("edge_4", 3 * n_unit, 5 * n_unit)]:
                qs, Ss, oms = [], [], []
                for m in [1, 2, 3]:
                    q = 2.0 * np.pi * m / L; s_tot = 0.0; f_tot = 0.0
                    for idx in range(imin, imax):
                        p = I0[idx] + m
                        if p not in Iset:
                            I1 = I0.copy(); I1[idx] = p; I1.sort()
                            l1, G1 = solve_bethe(I1, L, c_d)
                            ff = slavnov_density_ff(l0, l1, G0, G1, c_d)
                            dE = 0.5 * np.sum(l1 ** 2) - E0
                            s_tot += L * ff ** 2; f_tot += dE * L * ff ** 2
                    qs.append(q); Ss.append(s_tot); oms.append(f_tot / s_tot)
                qs = np.array(qs); Ss = np.array(Ss); oms = np.array(oms)
                Afit = np.column_stack([np.ones(3), qs ** 2])
                cv = np.linalg.lstsq(Afit, oms / qs, rcond=None)[0]
                cS = np.linalg.lstsq(Afit, Ss / qs, rcond=None)[0]
                edges[label] = dict(v_fit=float(cv[0]), c_a3=float(c_d * cv[1]),
                                    s2_2pi_c=float(2.0 * np.pi * c_d * cS[1]))
            q2_disp_rows.append(dict(c=c_d, N=N, edges=edges))
    return dict(q1_slavnov=q1_disp, q2_bogoliubov_c200=bog, q2_slavnov=q2_disp_rows)


# ==============================================================================
# CHECK 7: Weak-coupling c->0 GPE/Whitham limit & q->0 vs c->0 non-commutativity
# ==============================================================================
def check_7_whitham_and_smallc():
    r = np.array([-1.5, -0.5, 0.3, 1.1])
    vw = whitham_velocities(r)
    nw, jw, ew = whitham_cn_cj_ce(r)
    h = 1e-6
    Jw = np.zeros((4, 4))
    for j in range(4):
        rp = r.copy(); rp[j] += h; rm = r.copy(); rm[j] -= h
        Jw[:, j] = (whitham_velocities(rp) - whitham_velocities(rm)) / (2 * h)
    wh_rows = []
    for c in [0.5, 0.2, 0.1, 0.05, 0.02, 0.01, 0.005]:
        tb = SplitFermiSeaTBA(2.0 * r, c, nq=24, adaptive=True, max_panels=120)
        Jt = np.zeros((4, 4))
        for d in range(4):
            for e in range(4):
                Jt[d, e] = 2.0 * (
                    (tb.d_veff[d] if d == e else 0.0)
                    + tb.sigmas[e] * tb.calK[d, e] * (tb.one_dr[e] / tb.one_dr[d]) * (tb.veff[e] - tb.veff[d])
                )
        B = tb.B_upper()
        wh_rows.append(dict(
            c=c, n_pts=int(len(tb.x)),
            max_dv=float(np.max(np.abs(tb.veff - vw))),
            max_dJ=float(np.max(np.abs(Jt - Jw))),
            d_cn=float(abs(c * tb.density - nw)),
            d_cj=float(abs(c * tb.current - jw)),
            d_cE=float(abs(c * tb.energy - ew)),
            B111=float(B[0, 0, 0]), B444=float(B[3, 3, 3]),
            B222=float(B[1, 1, 1]), B333=float(B[2, 2, 2]),
            one_dr_max=float(np.max(tb.one_dr)),
            inv_mstar_min=float(np.min(tb.inv_mstar)),
            M_max=float(np.max(np.abs(tb.M))),
        ))

    # Non-commutativity of q->0 and c->0 on q=1 (w_DND vs d2v/dp2 vs GPE +1/(8 v_s))
    nc_rows = []
    for tf in [1.0, 2.0, 4.0]:
        for c in [0.5, 0.2, 0.05, 0.02, 0.01]:
            tb = SplitFermiSeaTBA([-tf, tf], c, nq=24, adaptive=True, max_panels=250)
            hd = tb.dressed_higher_derivs()
            vs = float(tb.veff[1])
            nc_rows.append(dict(
                theta_F=tf, c=c, n_pts=int(len(tb.x)), vs=vs,
                vs_times_d2v_6=float(vs * hd["d2v_dp2"][1] / 6.0),
                vs_times_12_wDND=float(vs * 12.0 * hd["w_dnd"][1]),
                vs_times_wDND=float(vs * hd["w_dnd"][1]),
            ))
    return dict(
        r=r.tolist(), whitham_v=vw.tolist(), whitham_cn=nw, whitham_cj=jw, whitham_cE=ew,
        whitham_convergence=wh_rows, noncommutativity=nc_rows,
    )


def main():
    t0 = time.time()
    out = {}
    steps = [
        ("check_1_tba_identities", check_1_tba_identities),
        ("check_2_coordinate_ba_slavnov", check_2_coordinate_ba_slavnov),
        ("check_3_finiteN_q2", check_3_finiteN_q2),
        ("check_4_slavnov_cubic_couplings", check_4_slavnov_cubic_couplings),
        ("check_5_free_fermion_bosonization", check_5_free_fermion_bosonization),
        ("check_6_dispersive", check_6_dispersive),
        ("check_7_whitham_and_smallc", check_7_whitham_and_smallc),
    ]
    for name, fn in steps:
        ts = time.time()
        out[name] = fn()
        print(f"[OK] {name} ({time.time() - ts:.2f}s)", flush=True)
    out["total_runtime_sec"] = float(time.time() - t0)
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path} ({out['total_runtime_sec']:.2f}s total).")


if __name__ == "__main__":
    main()
