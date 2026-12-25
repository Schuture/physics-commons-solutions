#!/usr/bin/env python3
"""Independent verification checks for calc_1overN.c:
1. Exact Kmax convergence (40, 60, 80, 120) of O(1/N) unitary thermodynamics
   (f1, df1/dD, df1/dmu, delta_D1) using forward differences (avoiding the
   Delta < Delta_0 Thouless instability), plus Euler scaling check.
2. Exact periodic 5-harmonic (N_h = 2) Nambu-Bloch finite-difference test of
   the kernel matrices T and B at q=0.2, K=(0.7,0,0.9), W=1.3 for all 3 modes
   (A||x, A||y, longitudinal), verifying zero boundary error and exact
   T_{0,1} = sigma_3 T_{1,0}^T sigma_3 symmetry.
3. Exact finite-difference thermodynamics checks at BEC4 (mu=-2, inv_a=2.08)
   and BCS3 (mu=1, inv_a=-1.0), verifying chi^(1)(0) = +d^2 f1 / dmu^2.
"""
import numpy as np


def make_grid(np1=64, np2=64, nct=32, ps=3.0):
    t1, w1 = np.polynomial.legendre.leggauss(np1)
    t2, w2 = np.polynomial.legendre.leggauss(np2)
    p1 = 0.5 * ps * (t1 + 1.0); dp1 = 0.5 * ps * w1
    y = 0.5 * (t2 + 1.0) / ps; p2 = 1.0 / y; dp2 = (0.5 / ps) / y**2 * w2
    pp = np.concatenate([p1, p2])
    ww = np.concatenate([dp1, dp2]) * pp**2 / (4.0 * np.pi**2)
    ct, wct = np.polynomial.legendre.leggauss(nct)
    return pp, ww, ct, wct


def gap_n0(mu, inv_a):
    t, w = np.polynomial.legendre.leggauss(160)
    ps = 4.0
    p = np.concatenate([0.5 * ps * (t + 1.0), 1.0 / (0.5 * (t + 1.0) / ps)])
    dp = np.concatenate([0.5 * ps * w, (0.5 * w / ps) / (0.5 * (t + 1.0) / ps)**2])
    lo, hi = 1e-5, 25.0
    for _ in range(120):
        D = 0.5 * (lo + hi); x = 0.5 * p * p - mu; E = np.sqrt(x * x + D * D)
        if np.sum(dp * (p * p / (2.0 * E) - 1.0)) / (2.0 * np.pi**2) + inv_a / (4.0 * np.pi) > 0:
            lo = D
        else:
            hi = D
    D = 0.5 * (lo + hi); x = 0.5 * p * p - mu; E = np.sqrt(x * x + D * D)
    emx = np.where(x > 0, D * D / (E + x), E - x)
    n0 = np.sum(dp * p * p * emx / E) / (2.0 * np.pi**2)
    return D, n0


def eval_M11(mu, D, inv_a, pp, ww, ct, wct):
    ep = 0.5 * pp[:, None]**2; xp = ep - mu; Ep = np.sqrt(xp**2 + D**2)
    emx_p = np.where(xp > 0, D * D / (Ep + xp), Ep - xp)
    vp2 = 0.5 * emx_p / Ep; uvp = 0.5 * D / Ep; dEp = emx_p - mu
    wt = ww[:, None] * wct[None, :]
    A = np.sum(wt * (2.0 * dEp / (2.0 * ep) / (2.0 * Ep) + (2.0 * vp2 - vp2**2) / (2.0 * Ep))) - inv_a / (4.0 * np.pi)
    B = np.sum(wt * (uvp**2 / Ep))
    return 2.0 * (A + B)


def eval_f1(mu, D, inv_a, pp, ww, ct, wct, Kmax=40.0, nK=36, nW=44, Kmid=5.0):
    tK, wK = np.polynomial.legendre.leggauss(nK)
    tW, wW = np.polynomial.legendre.leggauss(nW)
    K1 = 0.5 * Kmid * (tK + 1.0); dK1 = 0.5 * Kmid * wK
    y = 1.0 / Kmax + 0.5 * (1.0 / Kmid - 1.0 / Kmax) * (tK + 1.0)
    K2 = 1.0 / y; dK2 = 0.5 * (1.0 / Kmid - 1.0 / Kmax) / y**2 * wK
    ep = 0.5 * pp[:, None]**2; xp = ep - mu; Ep = np.sqrt(xp**2 + D**2)
    emx_p = np.where(xp > 0, D * D / (Ep + xp), Ep - xp)
    vp2 = 0.5 * emx_p / Ep; uvp = 0.5 * D / Ep; dEp = emx_p - mu
    wt = ww[:, None] * wct[None, :]
    sf = 0.0
    for K, dK in zip(np.concatenate([K1, K2]), np.concatenate([dK1, dK2])):
        q2 = pp[:, None]**2 + K * K - 2.0 * pp[:, None] * K * ct[None, :]
        eq = 0.5 * q2; xq = eq - mu; Eq = np.sqrt(xq**2 + D**2)
        emx_q = np.where(xq > 0, D * D / (Eq + xq), Eq - xq)
        vq2 = 0.5 * emx_q / Eq; uvq = 0.5 * D / Eq
        S0 = ep + eq; SE = Ep + Eq
        sc = max(0.05, 0.25 * K * K + 0.6 * K) if mu < 0 else max(1.0, 0.25 * K * K + 2.0 * abs(mu))
        W1 = sc * 0.5 * (tW + 1.0); dW1 = sc * 0.5 * wW
        s = 0.5 * (tW + 1.0); W2 = sc / s**2; dW2 = sc * 2.0 / s**3 * 0.5 * wW
        sw = 0.0
        for W, dW in zip(np.concatenate([W1, W2]), np.concatenate([dW1, dW2])):
            z = 0.25 * K * K - 1j * W; sqz = np.sqrt(z)
            shift = abs(z) > 0.5
            Aref = -inv_a / (4.0 * np.pi) + (sqz / (4.0 * np.pi) - mu / (4.0 * np.pi * sqz) if shift else sqz / (4.0 * np.pi))
            invSE = 1.0 / (SE - 1j * W)
            if shift:
                invS0 = 1.0 / (S0 - 1j * W)
                fAp = 2.0 * emx_p * invS0 * invSE + 4.0 * mu * dEp * invS0 * invS0 * invSE + (2.0 * vp2 - vp2 * vq2) * invSE
            else:
                fAp = 2.0 * dEp / (S0 - 1j * W) * invSE + (2.0 * vp2 - vp2 * vq2) * invSE
            Ap = Aref + np.sum(wt * fAp)
            Am = -np.sum(wt * vp2 * vq2 * np.conj(invSE))
            B = np.sum(wt * uvp * uvq * 2.0 * invSE.real)
            A = Ap + Am
            sw += dW * np.log((A.real**2 + A.imag**2 - B * B) / (Ap.real**2 + Ap.imag**2))
        sf += (K * K * dK / (4.0 * np.pi**3)) * sw
    return sf


def check_thermo():
    pp, ww, ct, wct = make_grid(80, 80, 40, 3.0)
    print("=== CHECK 1: Unitarity O(1/N) thermodynamics & Kmax convergence ===")
    Du, n0u = gap_n0(1.0, 0.0)
    # Exact M11(0,0) via (K=0, W=0) shifted limit:
    ep = 0.5 * pp[:, None]**2; xp = ep - 1.0; Ep = np.sqrt(xp**2 + Du**2)
    M11u = 4.0 * np.sum(ww[:, None] * wct[None, :] * (Du**2 / (4.0 * Ep**3)))
    h = 0.002
    for Kmax in [40.0, 60.0, 80.0, 120.0]:
        f0 = eval_f1(1.0, Du, 0.0, pp, ww, ct, wct, Kmax=Kmax, nK=36, nW=44)
        fp1 = eval_f1(1.0, Du + h, 0.0, pp, ww, ct, wct, Kmax=Kmax, nK=36, nW=44)
        fp2 = eval_f1(1.0, Du + 2 * h, 0.0, pp, ww, ct, wct, Kmax=Kmax, nK=36, nW=44)
        fm1 = eval_f1(1.0 - h, Du, 0.0, pp, ww, ct, wct, Kmax=Kmax, nK=36, nW=44)
        fm2 = eval_f1(1.0 - 2 * h, Du, 0.0, pp, ww, ct, wct, Kmax=Kmax, nK=36, nW=44)
        dD = (-3.0 * f0 + 4.0 * fp1 - fp2) / (2.0 * h)
        dmu = (3.0 * f0 - 4.0 * fm1 + fm2) / (2.0 * h)
        euler = 0.4 * (dmu + Du * dD)
        print(f"  Kmax={Kmax:5.1f}: f1={f0:+.9f}  df1/dmu/n0={dmu/n0u:+.6f}  df1/dD/n0={dD/n0u:+.6f}  "
              f"dD1={-dD/M11u:+.7f}  Euler_err={abs(euler-f0)/abs(f0)*100:.3f}%")
    print(f"  (VSR2007 Eqs. (3.35)-(3.36): df1/dmu/n0 = -0.542, df1/dD/n0 = -0.216; exact M11={M11u:.9f})")

    print("\n=== CHECK 2: Exact finite-diff chi^(1)(0) = +d^2 f1/dmu^2 at BEC4 and BCS3 ===")
    for name, mu0, inv_a, hmu in [("BEC4", -2.0, 2.08, 0.02), ("BCS3", 1.0, -1.0, 0.01)]:
        fs = []
        for dm in (-2, -1, 0, 1, 2):
            m = mu0 + dm * hmu
            Dm, n0m = gap_n0(m, inv_a)
            fs.append(eval_f1(m, Dm, inv_a, pp, ww, ct, wct, Kmax=40.0, nK=32, nW=40))
            if dm == 0:
                D0, n00 = Dm, n0m
        n1 = -(fs[0] - 8 * fs[1] + 8 * fs[3] - fs[4]) / (12.0 * hmu)
        chi1_0 = (-fs[0] + 16 * fs[1] - 30 * fs[2] + 16 * fs[3] - fs[4]) / (12.0 * hmu**2)
        Dp, _ = gap_n0(mu0 + 1e-3, inv_a); Dm, _ = gap_n0(mu0 - 1e-3, inv_a)
        r0 = -(Dp - Dm) / 2e-3
        print(f"  {name} (mu={mu0}, inv_a={inv_a}, 1/kFa={inv_a/(3*np.pi**2*n00)**(1/3):+.4f}): "
              f"D={D0:.6f}, n0={n00:.6f}, f1={fs[2]:+.6f}, n1/n0={n1/n00:+.5f}, r0={r0:+.6f}, chi1(0)={chi1_0:+.6f}")


def check_periodic_bloch():
    print("\n=== CHECK 3: Exact periodic 5-harmonic Bloch matrix vs I3/I4 TB kernels ===")
    mu, D = 1.0, 1.162200561777
    r0 = -D
    Kx, Kz, W, q = 0.7, 0.9, 1.3, 0.2
    p0x, p0y, p0z = 0.8, 0.3, 0.5
    Nper = 5  # periodic ring r = 0,1,2,3,4 (p_z -> p_z + r*q mod 5*q)
    Mdim = 2 * Nper
    s0 = np.eye(2); s1 = np.array([[0, 1], [1, 0]]); s3 = np.array([[1, 0], [0, -1]])
    tau0 = np.array([[0, -1], [-1, 0]], dtype=complex)
    tau1 = np.array([[0, -1j], [1j, 0]], dtype=complex)
    taus = [tau0, tau1]

    def make_P(px, py, pz, s):
        xi = 0.5 * (px**2 + py**2 + pz**2) - mu; E = np.sqrt(xi**2 + D**2)
        h3, h1 = xi / E, -D / E
        return E, 0.5 * np.array([[1 + s * h3, s * h1], [s * h1, 1 - s * h3]])

    def I3(s0_, z0, s1_, z1, s2_, z2):
        U = [z for s, z in ((s0_, z0), (s1_, z1), (s2_, z2)) if s < 0]
        L = [z for s, z in ((s0_, z0), (s1_, z1), (s2_, z2)) if s > 0]
        if len(U) == 1: return -1.0 / ((L[0] - U[0]) * (L[1] - U[0]))
        if len(U) == 2: return  1.0 / ((L[0] - U[0]) * (L[0] - U[1]))
        return 0.0

    def I4(s0_, z0, s1_, z1, s2_, z2, s3_, z3):
        U = [z for s, z in ((s0_, z0), (s1_, z1), (s2_, z2), (s3_, z3)) if s < 0]
        L = [z for s, z in ((s0_, z0), (s1_, z1), (s2_, z2), (s3_, z3)) if s > 0]
        if len(U) == 1: return -1.0 / ((L[0] - U[0]) * (L[1] - U[0]) * (L[2] - U[0]))
        if len(U) == 3: return -1.0 / ((L[0] - U[0]) * (L[0] - U[1]) * (L[0] - U[2]))
        if len(U) == 2:
            a1, a2 = U; b1, b2 = L
            return (b1 + b2 - a1 - a2) / ((b1 - a1) * (b2 - a1) * (b1 - a2) * (b2 - a2))
        return 0.0

    def pz_of(base, r):
        return base + r * q

    def build_H_per(px, py, pz_base, A_val, mode):
        H = np.zeros((Mdim, Mdim), dtype=float)
        V = (-px * s0) if mode == 0 else ((-py * s0) if mode == 1 else (s3 - r0 * s1))
        for r in range(Nper):
            xi = 0.5 * (px**2 + py**2 + pz_of(pz_base, r)**2) - mu
            H[2 * r:2 * r + 2, 2 * r:2 * r + 2] = xi * s3 - D * s1
            rp = (r + 1) % Nper
            H[2 * r:2 * r + 2, 2 * rp:2 * rp + 2] += A_val * V
            H[2 * rp:2 * rp + 2, 2 * r:2 * r + 2] += A_val * V
        return H

    def M_per(A_val, mode):
        H1 = build_H_per(p0x, p0y, p0z, A_val, mode)
        H2 = build_H_per(p0x - Kx, p0y, p0z - Kz, A_val, mode)
        e1, u1 = np.linalg.eigh(H1); e2, u2 = np.linalg.eigh(H2)
        Wmat = np.zeros((Mdim, Mdim), dtype=complex)
        for i in range(Mdim):
            for j in range(Mdim):
                if e1[i] > 0 and e2[j] < 0: Wmat[i, j] = -1.0 / (e1[i] - e2[j] - 1j * W)
                elif e1[i] < 0 and e2[j] > 0: Wmat[i, j] = -1.0 / (e2[j] - e1[i] + 1j * W)
        O = {}
        for n in (-1, 0, 1):
            S = np.zeros((Nper, Nper), dtype=complex)
            for r in range(Nper):
                S[r, (r - n) % Nper] = 1.0
            for a in (0, 1):
                O[(n, a)] = u1.T @ np.kron(S, taus[a]) @ u2
        idx = [0, 1]  # n=0, +1
        M = np.zeros((4, 4), dtype=complex)
        for ii, n in enumerate(idx):
            for a in (0, 1):
                for jj, m in enumerate(idx):
                    for b in (0, 1):
                        M[2 * ii + a, 2 * jj + b] = np.sum(Wmat * O[(n, a)] * np.conj(O[(m, b)]))
        return M

    def accum_TB_per(r, mode):
        rp, rm = (r + 1) % Nper, (r - 1) % Nper
        v1 = p0x if mode == 0 else (p0y if mode == 1 else 1.0)
        v2 = (p0x - Kx) if mode == 0 else (p0y if mode == 1 else 1.0)
        V = s0 if mode < 2 else (s3 - r0 * s1)
        pr1  = [make_P(p0x, p0y, pz_of(p0z, r), s) for s in (-1, 1)]
        pr1p = [make_P(p0x, p0y, pz_of(p0z, rp), s) for s in (-1, 1)]
        pr1m = [make_P(p0x, p0y, pz_of(p0z, rm), s) for s in (-1, 1)]
        pr2  = [make_P(p0x - Kx, p0y, pz_of(p0z - Kz, r), s) for s in (-1, 1)]
        pr2p = [make_P(p0x - Kx, p0y, pz_of(p0z - Kz, rp), s) for s in (-1, 1)]
        pr2m = [make_P(p0x - Kx, p0y, pz_of(p0z - Kz, rm), s) for s in (-1, 1)]
        Z = lambda pr, sh: [(2 * s - 1) * pr[s][0] + sh for s in (0, 1)]
        Z1, Z1p, Z1m = Z(pr1, -0.5j * W), Z(pr1p, -0.5j * W), Z(pr1m, -0.5j * W)
        Z2, Z2p, Z2m = Z(pr2, +0.5j * W), Z(pr2p, +0.5j * W), Z(pr2m, +0.5j * W)
        T = np.zeros((2, 2), dtype=complex); B = np.zeros((2, 2), dtype=complex)
        for sa in (0, 1):
            for sb in (0, 1):
                for sc in (0, 1):
                    if sa == sb == sc: continue
                    iv1 = v1 * I3(2 * sa - 1, Z1p[sa], 2 * sb - 1, Z1[sb], 2 * sc - 1, Z2[sc])
                    iv2 = v2 * I3(2 * sc - 1, Z1p[sc], 2 * sa - 1, Z2p[sa], 2 * sb - 1, Z2[sb])
                    for a in (0, 1):
                        for b in (0, 1):
                            T[a, b] += iv1 * np.trace(pr1p[sa][1] @ V @ pr1[sb][1] @ taus[a] @ pr2[sc][1] @ taus[b])
                            T[a, b] += iv2 * np.trace(pr1p[sc][1] @ taus[a] @ pr2p[sa][1] @ V @ pr2[sb][1] @ taus[b])
        for P1q, Z1q, P2q, Z2q in ((pr1p, Z1p, pr2p, Z2p), (pr1m, Z1m, pr2m, Z2m)):
            for sa in (0, 1):
                for sb in (0, 1):
                    for sc in (0, 1):
                        for sd in (0, 1):
                            if sa == sb == sc == sd: continue
                            iv1 = v1 * v1 * I4(2 * sa - 1, Z1[sa], 2 * sb - 1, Z1q[sb], 2 * sc - 1, Z1[sc], 2 * sd - 1, Z2[sd])
                            iv2 = v2 * v2 * I4(2 * sd - 1, Z1[sd], 2 * sa - 1, Z2[sa], 2 * sb - 1, Z2q[sb], 2 * sc - 1, Z2[sc])
                            iv3 = v1 * v2 * I4(2 * sa - 1, Z1[sa], 2 * sb - 1, Z1q[sb], 2 * sc - 1, Z2q[sc], 2 * sd - 1, Z2[sd])
                            for a in (0, 1):
                                for b in (0, 1):
                                    B[a, b] += iv1 * np.trace(pr1[sa][1] @ V @ P1q[sb][1] @ V @ pr1[sc][1] @ taus[a] @ pr2[sd][1] @ taus[b])
                                    B[a, b] += iv2 * np.trace(pr1[sd][1] @ taus[a] @ pr2[sa][1] @ V @ P2q[sb][1] @ V @ pr2[sc][1] @ taus[b])
                                    B[a, b] += iv3 * np.trace(pr1[sa][1] @ V @ P1q[sb][1] @ taus[a] @ P2q[sc][1] @ V @ pr2[sd][1] @ taus[b])
        return T, B

    eps = 1e-4
    for mode in (0, 1, 2):
        M0 = M_per(0.0, mode); Mp = M_per(eps, mode); Mm = M_per(-eps, mode)
        dM = (Mp - Mm) / (2 * eps)
        d2M = (Mp - 2 * M0 + Mm) / (eps * eps)
        T_sum = sum(accum_TB_per(r, mode)[0] for r in range(Nper))
        B_sum = sum(accum_TB_per(r, mode)[1] for r in range(Nper))
        sgn = 1.0 if mode < 2 else -1.0
        T10, T01 = dM[2:4, 0:2], dM[0:2, 2:4]
        M00_b, M11_b = M0[0:2, 0:2], M0[2:4, 2:4]
        invM00, invM11 = np.linalg.inv(M00_b), np.linalg.inv(M11_b)
        T21_tb = s3 @ (sgn * T_sum).T @ s3
        tr_exact = np.trace(invM00 @ T01 @ invM11 @ T10)
        tr_right = np.trace(invM00 @ (sgn * T_sum) @ invM11 @ T21_tb)
        tr_wrong = np.trace(invM11 @ (sgn * T_sum) @ invM00 @ T21_tb)
        print(f"  mode={mode}: max|T01 - sgn*T_tb|={np.max(np.abs(T01 - sgn * T_sum)):.2e}  "
              f"max|B_bloch/2 - B_tb|={np.max(np.abs(d2M[0:2, 0:2] / 2.0 - B_sum)):.2e}  "
              f"max|T01 - S3*T10^T*S3|={np.max(np.abs(T01 - s3 @ T10.T @ s3)):.2e}  "
              f"contr_err(right/wrong)={abs(tr_right - tr_exact):.2e}/{abs(tr_wrong - tr_exact):.2e}")


if __name__ == "__main__":
    check_thermo()
    check_periodic_bloch()
