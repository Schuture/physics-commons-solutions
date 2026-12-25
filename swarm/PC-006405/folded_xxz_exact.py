#!/usr/bin/env python3
"""Exact finite-time moments, central peak P(Q_t=0), excess kurtosis, ED verification,
and comparison against arXiv:2611.33274 for the infinite folded XXZ chain (Delta -> inf),
using the exact MGF of arXiv:2609.37512 Eqs. (11)-(18).

Note: includes the exact L'Hopital limit at theta = 0:
  (T_0^2 F_t)(x) = 1/4 + (1/12) * J_{x+1}(t)^2,
which is required for machine-precision agreement with ED and exact asymptotics.
"""
import json
import os
import time
import numpy as np
import mpmath as mp
from scipy.integrate import quad
from scipy.special import gammaln, gamma as gam, jv


def exact_folded_stats(t, x_max=None, n_max=None, M_th=None, return_P=False, active_cut=46.0):
    """Evaluate exact Var(Q_t), E[Q_t^4], gamma_4(t), and P(Q_t=0..6) from arXiv:2609.37512."""
    sig_n = np.sqrt(2.0 * t / (3.0 * np.pi))
    if n_max is None:
        n_max = int(np.ceil(7.0 * sig_n + 25))
    if x_max is None:
        x_max = int(np.ceil(n_max / 3.0 + 6.0 * np.sqrt(n_max / 4.5 + 1.0) + 12))
    if M_th is None:
        M_th = max(64, int(np.ceil(n_max + 20)))
        if M_th % 2 == 1:
            M_th += 1

    j_arr = np.arange(0, M_th // 2 + 1)
    th = 2.0 * np.pi * j_arr / M_th
    e_th = np.exp(1j * th)
    g = (1.0 + 3.0 * e_th) / 4.0
    om = -0.75 * np.sin(0.5 * th) ** 2
    if t >= 16.0:
        tr_lo = max(1.0, t / np.pi - 0.55 * x_max)
        active = (-om * tr_lo) < active_cut
    else:
        active = np.ones_like(th, dtype=bool)
    th_a, e_a, g_a, om_a = th[active], e_th[active], g[active], om[active]
    na = len(th_a)

    M_top = int(np.ceil(t + 42))
    J = jv(np.arange(0, x_max + 4 + M_top + 10), t)
    det_arr = np.ones((x_max + 3, na), dtype=np.float64)
    for x in range(0, min(x_max + 3, M_top)):
        mx = M_top - x
        V = np.zeros((mx, mx), dtype=np.float64)
        for a in range(mx):
            cnt = mx - a
            V[a, :cnt] = J[x + 1 + a : x + 1 + a + cnt]
        s = np.linalg.svd(V, compute_uv=False)
        lam = s * s
        det_arr[x] = np.exp(np.sum(np.log(1.0 + om_a[:, None] * lam[None, :]), axis=1))

    xs = np.arange(x_max + 3)
    F = (g_a[None, :] ** xs[:, None]) * det_arr
    T = np.zeros((3, x_max + 1, na), dtype=np.complex128)
    T[0] = F[: x_max + 1]
    den = 3.0 * (e_a[1:] - 1.0)
    c1 = 3.0 * e_a[1:] - 1.0
    T1_full = np.zeros((x_max + 2, na), dtype=np.complex128)
    T1_full[:, 0] = 0.5
    T1_full[:, 1:] = (c1[None, :] * F[: x_max + 2, 1:] - 2.0 * F[1 : x_max + 3, 1:]) / den[None, :]
    T[1] = T1_full[: x_max + 1]
    # Exact L'Hopital limit at theta = 0: (T_0^2 F_t)(x) = 1/4 + (1/12) * J_{x+1}(t)^2
    T[2, :, 0] = 0.25 + (1.0 / 12.0) * (J[1 : x_max + 2] ** 2)
    T[2, :, 1:] = (c1[None, :] * T1_full[: x_max + 1, 1:] - 2.0 * T1_full[1 : x_max + 2, 1:]) / den[None, :]

    ns = np.arange(1, n_max + 1)
    wt = np.full(na, 2.0 / M_th)
    wt[0] = 1.0 / M_th
    if active[-1]:
        wt[-1] = 1.0 / M_th
    E_mat = np.exp(-1j * np.outer(ns, th_a)) * wt[None, :]
    P = np.empty((3, x_max + 1, n_max), dtype=np.float64)
    for a in range(3):
        P[a] = np.real(T[a] @ E_mat.T)

    varQ = 0.0
    m4Q = 0.0
    norm_sub = 0.0
    P_dist = {q: 0.0 for q in range(7)}
    for eps in (0, 1):
        for n in range(1, n_max + 1):
            ks = np.arange(eps, n + 1)
            B = np.exp(
                gammaln(n + 1)
                - gammaln(ks + 1)
                - gammaln(n - ks + 1)
                + ks * np.log(2.0 / 3.0)
                + (n - ks) * np.log(1.0 / 3.0)
            )
            mask = B > 1e-18
            km, Bm = ks[mask], B[mask]
            eps_p = (eps + km) % 2
            a_idx = eps + eps_p
            xk = km // 2 + np.where(km % 2 == 0, 0, (0 if eps == 0 else 1))
            x_arg = xk - eps
            mm = n - km
            d = (((-1) ** mm) * (1 + (-1) ** (eps + km)) - (1 + (-1) ** eps)) / 4.0
            aa = mm // 2 + 1
            bb = (mm + 1) // 2
            N_ab = aa + bb
            s = np.where(mm == 0, km / 2.0 + d, km * aa / N_ab - km / 2.0 + d)
            mu2_A = np.where(mm == 0, 0.0, km * aa * bb * (km + N_ab) / (N_ab ** 2 * (N_ab + 1.0)))
            g2 = mu2_A + s ** 2
            wt_p = (4.0 / 3.0) * Bm * P[a_idx, x_arg, n - 1]
            norm_sub += float(np.sum(wt_p))
            varQ += float(np.sum(wt_p * g2))
            if return_P:
                for idx_k in np.where(np.abs(wt_p) > 1e-15)[0]:
                    kv, mv, dv, wv = int(km[idx_k]), int(mm[idx_k]), float(d[idx_k]), float(wt_p[idx_k])
                    if mv == 0:
                        qv = kv / 2.0 + dv
                        m4Q += wv * qv ** 4
                        aq = abs(qv)
                        if aq < 1e-9:
                            P_dist[0] += wv
                        elif aq < 6.5 and abs(aq - round(aq)) < 1e-9:
                            P_dist[int(round(aq))] += 0.5 * wv
                    else:
                        a0 = mv // 2
                        b0 = (mv + 1) // 2 - 1
                        As = np.arange(0, kv + 1)
                        logW = (
                            gammaln(As + a0 + 1)
                            - gammaln(As + 1)
                            - gammaln(a0 + 1)
                            + gammaln(kv - As + b0 + 1)
                            - gammaln(kv - As + 1)
                            - gammaln(b0 + 1)
                            - (gammaln(kv + mv + 1) - gammaln(kv + 1) - gammaln(mv + 1))
                        )
                        W = np.exp(logW)
                        qs = As - kv / 2.0 + dv
                        m4Q += wv * float(np.sum(W * qs ** 4))
                        aqs = np.abs(qs)
                        m0 = aqs < 1e-9
                        if np.any(m0):
                            P_dist[0] += wv * float(np.sum(W[m0]))
                        for q in range(1, 7):
                            mq = np.abs(aqs - q) < 1e-9
                            if np.any(mq):
                                P_dist[q] += 0.5 * wv * float(np.sum(W[mq]))
    if return_P:
        P_dist[0] += 1.0 - norm_sub
        g4 = (m4Q - 3.0 * varQ ** 2) / (varQ ** 2)
        return varQ, m4Q, g4, P_dist, norm_sub
    return varQ


def ed_folded_varQ_obc(L, ts):
    """Exact diagonalization of open folded XXZ chain (cut at R = L//2 - 1)."""
    dim = 1 << L
    R = L // 2 - 1
    S_L = np.array([sum(0.5 if ((st >> j) & 1) else -0.5 for j in range(R + 1)) for st in range(dim)])
    # Sector-diagonalize by total Sz to handle L=12 cleanly
    by_n = [[] for _ in range(L + 1)]
    for st in range(dim):
        by_n[st.bit_count()].append(st)
    S2 = float(np.mean(S_L ** 2))
    corr_t = np.zeros(len(ts), dtype=np.float64)
    for nup in range(L + 1):
        sts = by_n[nup]
        m = len(sts)
        if m == 0:
            continue
        idx = {s: i for i, s in enumerate(sts)}
        H = np.zeros((m, m), dtype=np.float64)
        for i, st in enumerate(sts):
            for j in range(1, L - 2):
                if ((st >> j) & 1) != ((st >> (j + 1)) & 1) and ((st >> (j - 1)) & 1) == ((st >> (j + 2)) & 1):
                    H[idx[st ^ (1 << j) ^ (1 << (j + 1))], i] -= 0.5
        sl_b = S_L[sts]
        if m == 1:
            corr_t += sl_b[0] ** 2
        else:
            evals, evecs = np.linalg.eigh(H)
            SL_e = (evecs.T * sl_b[None, :]) @ evecs
            W = SL_e ** 2
            dE = evals[:, None] - evals[None, :]
            for ti, t in enumerate(ts):
                corr_t[ti] += float(np.sum(W * np.cos(dE * t)))
    return {t: 2.0 * (S2 - corr_t[ti] / dim) for ti, t in enumerate(ts)}


def compute_folded_drude(L, hs):
    """Exact PBC Sz-block ED for lim_{T->inf} (1/T) int_0^T <J(t)J(0)>_h / L dt."""
    by_n = [[] for _ in range(L + 1)]
    for st in range(1 << L):
        by_n[st.bit_count()].append(st)
    res_CJ = np.zeros(len(hs), dtype=np.float64)
    res_Z = np.zeros(len(hs), dtype=np.float64)
    for nup in range(L + 1):
        sts = by_n[nup]
        m = len(sts)
        if m == 0:
            continue
        idx = {s: i for i, s in enumerate(sts)}
        H = np.zeros((m, m), dtype=np.float64)
        Jop = np.zeros((m, m), dtype=np.complex128)
        for i, st in enumerate(sts):
            for j in range(L):
                j1, jm, j2 = (j + 1) % L, (j - 1) % L, (j + 2) % L
                b1, b2 = (st >> j) & 1, (st >> j1) & 1
                if b1 != b2 and ((st >> jm) & 1) == ((st >> j2) & 1):
                    ni = idx[st ^ (1 << j) ^ (1 << j1)]
                    H[ni, i] -= 0.5
                    Jop[ni, i] += -0.5j * (b2 - b1)
        if m == 1:
            J2_row = np.array([0.0])
        else:
            evals, evecs = np.linalg.eigh(H)
            Je = evecs.T @ Jop @ evecs
            deg = np.abs(evals[:, None] - evals[None, :]) < 1e-10
            J2_row = np.sum(np.abs(Je) ** 2 * deg, axis=1)
        sz = nup - 0.5 * L
        for hi, h in enumerate(hs):
            w = np.exp(2.0 * h * sz)
            res_Z[hi] += m * w
            res_CJ[hi] += w * float(np.sum(J2_row))
    return res_CJ / (L * res_Z)


def tba_inf_h(h, Smax=80):
    th = np.array(
        [1.0 / (np.sinh((s + 1) * h) / np.sinh(h)) ** 2 if abs(h) > 1e-8 else 1.0 / (s + 1) ** 2 for s in range(1, Smax + 1)]
    )
    M = np.eye(Smax)
    rhs = np.zeros(Smax)
    rhs[0] = 0.5
    for i in range(Smax):
        if i > 0:
            M[i, i - 1] = -0.5 * (1.0 - th[i - 1])
        if i < Smax - 1:
            M[i, i + 1] = -0.5 * (1.0 - th[i + 1])
    rtot = np.linalg.solve(M, rhs)
    r1, th1 = rtot[0], th[0]
    rho1 = th1 * r1
    m1 = 2.0 * np.sinh(2 * h) / (2.0 * np.cosh(2 * h) + 1.0) if abs(h) > 1e-8 else 0.0
    CJ = rho1 * (1.0 - th1) * (0.5 / r1 ** 2) * m1 ** 2
    C_mazur = rho1 * (1.0 - th1) * (0.5 / r1 ** 2) * (4.0 / 3.0) ** 2
    return r1, th1, m1, CJ, C_mazur


def compute_Wbar(n):
    tot = 0.0
    for eps in (0, 1):
        ks = np.arange(eps, n + 1)
        B = np.exp(
            gammaln(n + 1) - gammaln(ks + 1) - gammaln(n - ks + 1) + ks * np.log(2.0 / 3.0) + (n - ks) * np.log(1.0 / 3.0)
        )
        mask = B > 1e-18
        km, Bm = ks[mask], B[mask]
        a = eps + ((eps + km) % 2)
        mm = n - km
        d = 0.25 * ((-1) ** mm) * (1 + (-1) ** (eps + km)) - 0.25 * (1 + (-1) ** eps)
        At = km / 2.0 - d
        ok = (np.abs(At - np.round(At)) < 1e-9) & (At >= -1e-9) & (At <= km + 1e-9)
        if not np.any(ok):
            continue
        km, Bm, a, mm = km[ok], Bm[ok], a[ok], mm[ok]
        Av = np.round(At[ok]).astype(int)
        w0 = np.zeros_like(Bm)
        m0 = mm == 0
        if np.any(m0):
            w0[m0] = (Av[m0] == km[m0]).astype(float)
        mp_m = ~m0
        if np.any(mp_m):
            a0 = mm[mp_m] // 2
            b0 = (mm[mp_m] + 1) // 2 - 1
            kv, mv, av_v = km[mp_m], mm[mp_m], Av[mp_m]
            w0[mp_m] = np.exp(
                gammaln(av_v + a0 + 1)
                - gammaln(av_v + 1)
                - gammaln(a0 + 1)
                + gammaln(kv - av_v + b0 + 1)
                - gammaln(kv - av_v + 1)
                - gammaln(b0 + 1)
                - (gammaln(kv + mv + 1) - gammaln(kv + 1) - gammaln(mv + 1))
            )
        tot += (4.0 / 3.0) * float(np.sum((2.0 ** (1 - a) / np.sqrt(3.0)) * Bm * w0))
    return tot


def compute_cP1(N_max=3000):
    s_C = 0.0
    for n in range(1, N_max + 1):
        s_C += compute_Wbar(n) - np.sqrt(3.0 / (np.pi * n))
    a_ev = (compute_Wbar(N_max) - np.sqrt(3.0 / (np.pi * N_max))) * (N_max ** 1.5)
    a_od = (compute_Wbar(N_max - 1) - np.sqrt(3.0 / (np.pi * (N_max - 1)))) * ((N_max - 1) ** 1.5)
    tail = 2.0 * (0.5 * (a_ev + a_od)) / np.sqrt(N_max + 0.5)
    C_tot = s_C + tail
    A_ex = 5.0 / (2.0 * np.sqrt(3.0))
    B_ex = np.sqrt(3.0 / np.pi) * float(mp.zeta(0.5))
    return -(A_ex + B_ex + C_tot), A_ex, B_ex, C_tot, a_ev, a_od


def Ftilde(q, mu):
    def integrand(z):
        w = mu + (1.0 - mu) * np.sqrt(0.5 * np.pi) * abs(z)
        return np.exp(-0.5 * z ** 2 - 0.5 * q ** 2 / w) / (2.0 * np.pi * np.sqrt(w))
    return quad(integrand, -15, 15, points=[0.0], limit=200)[0]


def main():
    c0 = 1.0 / (np.pi * np.sqrt(3.0))
    c2 = -np.sqrt(3.0) / 8.0
    cP0 = float(gam(0.25) * 3.0 ** 0.25 / (np.pi ** 0.75 * np.sqrt(2.0)))
    g4_MW = 1.5 * np.pi - 3.0
    cg_ex = -7.0 * np.sqrt(3.0) * np.pi / 6.0

    print("=== 1. ED vs exact arXiv:2609.37512 Eq. (11) (open BC) ===")
    ts_ed = [0.5, 1.0, 2.0, 4.0]
    ed10 = ed_folded_varQ_obc(10, ts_ed)
    ed12 = ed_folded_varQ_obc(12, ts_ed)
    ed_rows = []
    for t in ts_ed:
        ex = exact_folded_stats(t, return_P=False)
        print(f"  t={t:4.1f}: ED(L=10)={ed10[t]:.10f}, ED(L=12)={ed12[t]:.10f}, Exact={ex:.10f}, |L12-Ex|={abs(ed12[t]-ex):.2e}")
        ed_rows.append({"t": t, "ed10": ed10[t], "ed12": ed12[t], "exact": ex})

    print("\n=== 2. Finite-size Mazur bound L*C_J(h=0,L) and finite-h Drude weight (PBC) ===")
    hs = [0.0, 0.2, 0.4, 0.8]
    mazur_rows = []
    for L in [6, 8, 10, 12]:
        cj = compute_folded_drude(L, hs)
        print(f"  L={L:2d}: L*CJ(0)={L*cj[0]:.6f}, CJ(0.2)={cj[1]:.6f}, CJ(0.4)={cj[2]:.6f}, CJ(0.8)={cj[3]:.6f}")
        mazur_rows.append({"L": L, "L_CJ0": float(L * cj[0]), "CJ": [float(v) for v in cj]})
    tba_rows = [tba_inf_h(h) for h in hs]
    print(f"  TBA : L*CJ(0)={tba_rows[0][4]:.6f}, CJ(0.2)={tba_rows[1][3]:.6f}, CJ(0.4)={tba_rows[2][3]:.6f}, CJ(0.8)={tba_rows[3][3]:.6f}")

    print("\n=== 3. Exact c_P1 (N_max=3000 with parity-averaged tail) ===")
    cP1, A_ex, B_ex, C_tot, a_ev, a_od = compute_cP1(3000)
    print(f"  A = 5/(2*sqrt(3)) = {A_ex:+.8f}, B = sqrt(3/pi)*zeta(1/2) = {B_ex:+.8f}, C = {C_tot:+.8f}")
    print(f"  c_P1 = {cP1:.8f} (a_ev={a_ev:+.5f}, a_od={a_od:+.5f})")

    print("\n=== 4. Exact time series t = 4..512 (VarQ, P(Q=0..4), gamma_4) ===")
    time_rows = []
    for t in [4.0, 8.0, 16.0, 32.0, 64.0, 128.0, 256.0, 384.0, 512.0]:
        t0 = time.time()
        vQ, m4, g4, Pd, ns = exact_folded_stats(t, return_P=True)
        c2_eff = (vQ - c0 * np.sqrt(t)) * np.sqrt(t)
        cP1_eff = (Pd[0] - cP0 * t ** (-0.25)) * np.sqrt(t)
        cg_eff = (g4 - g4_MW) * np.sqrt(t)
        print(
            f"  t={t:5.1f} ({time.time()-t0:4.1f}s) | VarQ={vQ:.7f} c2_eff={c2_eff:+.7f} (err={c2_eff-c2:+.6f}) "
            f"| t^0.25*P0={Pd[0]*t**0.25:.6f} (cP1_eff+cP1)*t^0.25={(cP1_eff+cP1)*t**0.25:+.4f} "
            f"| g4={g4:.6f} cg_eff={cg_eff:+.4f} (err={cg_eff-cg_ex:+.4f})",
            flush=True,
        )
        time_rows.append(
            {
                "t": t, "elapsed_s": time.time() - t0, "Pr_n_ge_1": ns,
                "VarQ": vQ, "c2_eff": c2_eff, "c2_err": c2_eff - c2,
                "P0": Pd[0], "P_q": {str(q): Pd[q] for q in range(7)},
                "cP1_eff": cP1_eff, "g4": g4, "cg_eff": cg_eff, "cg_err": cg_eff - cg_ex,
            }
        )

    print("\n=== 5. Convergence check at t=64 (M_th, n_max, x_max) ===")
    ref64 = exact_folded_stats(64.0, x_max=110, n_max=140, M_th=200, return_P=True)
    conv_rows = []
    for xm, nm, mth in [(40, 60, 80), (50, 75, 100), (65, 95, 120), (80, 110, 150), (110, 140, 200)]:
        r = exact_folded_stats(64.0, x_max=xm, n_max=nm, M_th=mth, return_P=True)
        print(f"  (x={xm:3d}, n={nm:3d}, M={mth:3d}): |dVarQ|={abs(r[0]-ref64[0]):.2e}, |dP0|={abs(r[3][0]-ref64[3][0]):.2e}, |dg4|={abs(r[2]-ref64[2]):.2e}")
        conv_rows.append({"x_max": xm, "n_max": nm, "M_th": mth, "dVarQ": abs(r[0] - ref64[0]), "dP0": abs(r[3][0] - ref64[3][0]), "dg4": abs(r[2] - ref64[2])})

    print("\n=== 6. Non-integer t oscillation test around t=64 ===")
    osc_rows = []
    for t in [64.0, 64.4, 64.8, 65.2, 65.6, 66.0]:
        vQ = exact_folded_stats(t, return_P=False)
        c2_eff = (vQ - c0 * np.sqrt(t)) * np.sqrt(t)
        print(f"  t={t:4.1f}: c2_eff={c2_eff:+.8f}, err={c2_eff-c2:+.8f}, sin(2t)={np.sin(2*t):+.3f}")
        osc_rows.append({"t": t, "VarQ": vQ, "c2_eff": c2_eff, "err": c2_eff - c2, "sin2t": float(np.sin(2 * t))})

    print("\n=== 7. Comparison vs arXiv:2611.33274 Gaussian mixture (u_1 = 4/3) ===")
    c_asym_SG = 2.0 * np.sqrt(2.0) / np.pi ** 1.5
    sg_comp = {}
    for label, f_inf in [("SG_r1_1over4", 4.0 / 9.0), ("TBA_1over8", 2.0 / 9.0)]:
        cP1_sg = c_asym_SG * np.sqrt(f_inf) / (c0 ** 0.75)
        cg_sg = -2.0 * g4_MW * f_inf / c0
        print(f"  {label}: V_fast={f_inf:+.6f} (exact c1=0), cP1_SG={cP1_sg:.6f} (exact {cP1:.6f}), cg_SG={cg_sg:.4f} (exact {cg_ex:.4f})")
        sg_comp[label] = {"V_fast": f_inf, "cP1_SG": cP1_sg, "cP1_rel_SG": cP1_sg / cP0, "cg_SG": cg_sg}
    # Also exact finite-t values at t=64, 256 for Ftilde_mu(0)
    ftilde_rows = []
    for t in [64.0, 256.0]:
        ex_row = [r for r in time_rows if r["t"] == t][0]
        row = {"t": t, "exact_VarQ": ex_row["VarQ"], "exact_P0": ex_row["P0"], "exact_g4": ex_row["g4"]}
        for label, f_inf in [("SG_r1_1over4", 4.0 / 9.0), ("TBA_1over8", 2.0 / 9.0)]:
            sig2 = c0 * np.sqrt(t) + f_inf
            mu = f_inf / sig2
            row[label] = {"VarQ": sig2, "P0": Ftilde(0.0, mu) / np.sqrt(sig2), "g4": g4_MW * (1.0 - mu) ** 2}
        ftilde_rows.append(row)

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "folded_xxz_data.json")
    with open(out_path, "w") as fp:
        json.dump(
            {
                "constants": {"c0": c0, "c1": 0.0, "c2": c2, "cP0": cP0, "cP1": cP1, "g4_MW": g4_MW, "c_gamma": cg_ex},
                "ed_check": ed_rows,
                "mazur_check": mazur_rows,
                "tba_inf_h": [{"h": hs[i], "r1": tba_rows[i][0], "th1": tba_rows[i][1], "m1": tba_rows[i][2], "CJ": tba_rows[i][3], "C_mazur": tba_rows[i][4]} for i in range(len(hs))],
                "time_series": time_rows,
                "convergence_t64": conv_rows,
                "oscillation_t64": osc_rows,
                "sg_comparison_asymp": sg_comp,
                "sg_comparison_finite_t": ftilde_rows,
            },
            fp,
            indent=2,
        )
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
