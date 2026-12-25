#!/usr/bin/env python3
"""
Self-contained verification suite for PC-014492:
  "All-multiplicity double-copy amplitude expansion for Einstein gravity in AdS4"

Usage (1 CPU thread):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 ./submission/PC-014492/verify_pc014492.py
  (add --fast to run only 1 of the 3 five-point Witten-diagram helicity sectors)

Saves exact summary metrics to ./submission/PC-014492/verification_results.json.
"""
import argparse
import json
import os
import re
import time
from itertools import combinations

import mpmath as mp
import sympy as sp

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
import sys
sys.path.insert(0, SCRIPT_DIR)

import fg_perturbiner as fgp
from fg_perturbiner import FGSolver, ZFunc, correlator_from_fg, energy_val, make_tt_pol, matadd, matmul, solve_Lk, tr3

mp.mp.dps = 100
fgp.ZERO_TOL = mp.mpf('1e-80')

dot3 = lambda a, b: sum(a[c] * b[c] for c in range(3))
dot4 = lambda a, b: sum(a[c] * b[c] for c in range(4))
apply_mat = lambda M, v: [sum(M[a][b] * v[b] for b in range(3)) for a in range(3)]


def fstr(x, n=12):
    return mp.nstr(x, n)


# ---------------------------------------------------------------------------
# Helpers: flat-space Berends-Giele YM, KLT, BGJPS loader, explicit G_3, ADM
# ---------------------------------------------------------------------------
def ym_bg_amp(K, E, order):
    n = len(order)
    legs = order[:-1]
    J = {(i,): list(E[i]) for i in legs}
    P = {(i,): list(K[i]) for i in legs}
    for length in range(2, n):
        for start in range(n - length):
            w = tuple(legs[start:start + length])
            pw = [sum(K[x][m] for x in w) for m in range(4)]
            P[w] = pw
            sw = dot4(pw, pw)
            jw = [mp.mpc(0)] * 4
            for b in range(1, length):
                w1, w2 = w[:b], w[b:]
                J1, J2, P1, P2 = J[w1], J[w2], P[w1], P[w2]
                j1j2, p2j1, p1j2 = dot4(J1, J2), dot4(P2, J1), dot4(P1, J2)
                for m in range(4):
                    jw[m] += 2 * p2j1 * J2[m] - 2 * p1j2 * J1[m] + j1j2 * (P1[m] - P2[m])
            for b in range(1, length - 1):
                for c in range(b + 1, length):
                    J1, J2, J3 = J[w[:b]], J[w[b:c]], J[w[c:]]
                    j12, j23, j13 = dot4(J1, J2), dot4(J2, J3), dot4(J1, J3)
                    for m in range(4):
                        jw[m] += 2 * J2[m] * j13 - J1[m] * j23 - J3[m] * j12
            J[w] = [c / sw for c in jw] if length < n - 1 else jw
    return dot4(E[order[-1]], J[tuple(legs)])


def klt_4pt(K, E):
    s12 = dot4([K[1][m] + K[2][m] for m in range(4)], [K[1][m] + K[2][m] for m in range(4)])
    return s12 * ym_bg_amp(K, E, [1, 2, 3, 4]) * ym_bg_amp(K, E, [1, 2, 4, 3])


def klt_5pt(K, E):
    s = lambda i, j: dot4([K[i][m] + K[j][m] for m in range(4)], [K[i][m] + K[j][m] for m in range(4)])
    return (
        s(1, 2) * s(3, 4) * ym_bg_amp(K, E, [1, 2, 3, 4, 5]) * ym_bg_amp(K, E, [2, 1, 4, 3, 5])
        + s(1, 3) * s(2, 4) * ym_bg_amp(K, E, [1, 3, 2, 4, 5]) * ym_bg_amp(K, E, [3, 1, 4, 2, 5])
    )


def make_null_momenta(n):
    raw = [
        [mp.mpf('1.3'), mp.mpf('0.7'), mp.mpf('-0.5')],
        [mp.mpf('-0.9'), mp.mpf('1.1'), mp.mpf('0.8')],
        [mp.mpf('0.4'), mp.mpf('-1.6'), mp.mpf('1.2')],
        [mp.mpf('0.6'), mp.mpf('0.9'), mp.mpf('-1.1')],
    ]
    K = {}
    for i in range(1, n - 1):
        kv = raw[i - 1]
        K[i] = [mp.mpc(kv[0]), mp.mpc(kv[1]), mp.mpc(kv[2]), mp.mpc(0, 1) * mp.sqrt(dot3(kv, kv))]
    P = [sum(K[i][m] for i in range(1, n - 1)) for m in range(4)]
    P2 = dot4(P, P)
    q3 = [mp.mpf('1.1'), mp.mpf('-0.3'), mp.mpf('0.7')]
    q = [mp.mpc(q3[0]), mp.mpc(q3[1]), mp.mpc(q3[2]), mp.mpc(0, 1) * mp.sqrt(dot3(q3, q3))]
    alpha = -P2 / (2 * dot4(q, P))
    K[n - 1] = [alpha * q[m] for m in range(4)]
    K[n] = [-P[m] - K[n - 1][m] for m in range(4)]
    for i in range(1, n + 1):
        assert abs(dot4(K[i], K[i])) < mp.mpf('1e-70')
    for m in range(4):
        assert abs(sum(K[i][m] for i in range(1, n + 1))) < mp.mpf('1e-70')
    return K


def make_3_null():
    z = (24 + mp.sqrt(24 ** 2 - 4 * 5 * 117)) / 10
    k3 = [mp.mpc(1), mp.mpc(2), mp.mpc(2)]
    k4 = [mp.mpc(4), mp.mpc(1), z]
    w3, w4 = mp.sqrt(dot3(k3, k3)), mp.sqrt(dot3(k4, k4))
    k12 = [-(k3[a] + k4[a]) for a in range(3)]
    w12 = -(w3 + w4)
    return k12, w12, k3, w3, k4, w4


def flat_space_residue_from_fg(ks, ws, ets, N):
    """Computes -2 * k_{N+1} * (N-1)! * (e_{N+1} : Smn_N[full, z^N]) = 3 * Res_{E_T^{-N}} M_{N+1}."""
    sol = FGSolver(ks, ets, enforce_constant_dirichlet=True)
    for w_size in range(1, N + 1):
        for w in combinations(range(1, N + 1), w_size):
            kv = [sum(ks[i][a] for i in w) for a in range(3)]
            sol.k_vec[w] = kv
            sol.E_map[w] = ws[w[0]] if w_size == 1 else mp.sqrt(dot3(kv, kv))
    for size in range(1, N):
        for w in combinations(range(1, N + 1), size):
            if size == 1:
                sol.solve_order_1(w[0])
            else:
                sol.solve_word(w, need_full_h=True)
    _, _, Smn, _ = sol.sources_for_word(tuple(range(1, N + 1)))
    ekey_full = tuple((i,) for i in range(1, N + 1))
    val = mp.mpc(0)
    for i in range(3):
        for j in range(3):
            cs = Smn[i][j].terms.get(ekey_full, [])
            if len(cs) > N:
                val += ets[N + 1][i][j] * cs[N]
    return -2 * ws[N + 1] * mp.factorial(N - 1) * val


def M3_flat_tensors(kA, tA, kB, tB, kC, tC):
    def decomp(k, t):
        ep, tp = make_tt_pol(k, +1)
        em, tm = make_tt_pol(k, -1)
        return [(tr3(matmul(t, tm)) / 4, ep), (tr3(matmul(t, tp)) / 4, em)]
    tot = mp.mpc(0)
    for cA, eA in decomp(kA, tA):
        for cB, eB in decomp(kB, tB):
            for cC, eC in decomp(kC, tC):
                A3 = dot3(eA, eB) * dot3(eC, kA) + dot3(eB, eC) * dot3(eA, kB) + dot3(eC, eA) * dot3(eB, kC)
                tot += cA * cB * cC * (A3 ** 2)
    return tot


def load_bgjps():
    wfc_path = os.path.join(SCRIPT_DIR, 'graviton-quartic-WFC.txt')
    with open(wfc_path, 'r', encoding='utf-8') as f:
        expr_py = re.sub(
            r'\b(\d+)\b',
            r'mp.mpf(\1)',
            f.read().strip().replace('^', '**').replace('ee[', 'ee(').replace('ek[', 'ek(').replace(']', ')'),
        )
    code = compile(expr_py, '<bgjps>', 'eval')

    def eval_fn(ks, evs, ns_override=None, stu_override=None):
        n1, n2, n3, n4 = ns_override if ns_override else [mp.sqrt(dot3(ks[i], ks[i])) for i in range(1, 5)]
        if stu_override:
            s_, t_, u_ = stu_override
        else:
            s_ = mp.sqrt(dot3([ks[1][a] + ks[2][a] for a in range(3)], [ks[1][a] + ks[2][a] for a in range(3)]))
            t_ = mp.sqrt(dot3([ks[1][a] + ks[3][a] for a in range(3)], [ks[1][a] + ks[3][a] for a in range(3)]))
            u_ = mp.sqrt(dot3([ks[1][a] + ks[4][a] for a in range(3)], [ks[1][a] + ks[4][a] for a in range(3)]))
        env = {
            'mp': mp, 'Mp': mp.mpf(1), 'H': mp.mpf(1),
            'k1': n1, 'k2': n2, 'k3': n3, 'k4': n4, 's': s_, 't': t_, 'u': u_,
            'ee': lambda a, b: dot3(evs[int(a)], evs[int(b)]),
            'ek': lambda a, b: dot3(evs[int(a)], ks[int(b)]),
        }
        return eval(code, {'__builtins__': {}}, env)

    return eval_fn


def solve_exp_4pt(ks, evs):
    """Exact 4-point correlator for exponential boundary metric g_{(0)} = exp(H_{(0)})."""
    ets = {i: [[evs[i][a] * evs[i][b] for b in range(3)] for a in range(3)] for i in range(1, 5)}
    sol = FGSolver(ks, ets, enforce_constant_dirichlet=True)
    for i in [1, 2, 3]:
        sol.solve_order_1(i)
    for w in [(1, 2), (1, 3), (2, 3)]:
        kv, k = sol.get_k(w)
        k2 = k ** 2
        khat = [kv[a] / k for a in range(3)]
        Pi = [[(mp.mpc(1 if a == b else 0) - khat[a] * khat[b]) for b in range(3)] for a in range(3)]
        Sz, SH, Smn, R3_nl = sol.sources_for_word(w)
        Pi_Sz = [sum((Pi[mu][nu] * Sz[nu] for nu in range(3)), ZFunc.zero()) for mu in range(3)]
        k_Sz = sum((kv[nu] * Sz[nu] for nu in range(3)), ZFunc.zero())
        V_p = [(2 / k2 * Pi_Sz[mu]).clean() for mu in range(3)]
        tau_p = (mp.mpc(0, -2) / k2 * k_Sz).clean()
        V = [fgp.integrate_dz_general(V_p[mu], sol.E_map) for mu in range(3)]
        tau = fgp.integrate_dz_general(tau_p, sol.E_map)
        # Exponential metric shift: H_{12}(0) = -(1/2)(e_1 e_2 + e_2 e_1), i.e. bdy = +(1/2)(e_1 e_2 + e_2 e_1)!
        a, b = w
        bdy_mat = [[mp.mpf('0.5') * sum(ets[a][i][r] * ets[b][r][j] + ets[b][i][r] * ets[a][r][j] for r in range(3))
                    for j in range(3)] for i in range(3)]
        bdy_k = [sum(bdy_mat[i][r] * kv[r] for r in range(3)) for i in range(3)]
        bdy_Pi_k = [sum(Pi[i][r] * bdy_k[r] for r in range(3)) for i in range(3)]
        V0 = [mp.mpc(0, -1) / k2 * bdy_Pi_k[i] for i in range(3)]
        tau0 = sum(Pi[i][j] * bdy_mat[i][j] for i in range(3) for j in range(3))
        sig0 = sum(khat[i] * khat[j] * bdy_mat[i][j] for i in range(3) for j in range(3))
        V = [(V[i] - V[i].eval_0() + V0[i]).clean() for i in range(3)]
        tau = (tau - tau.eval_0() + tau0).clean()
        sigma_p = (-tau_p - mp.mpf('0.5') * (SH + k2 * tau).mul_z(1)).clean()
        sigma = fgp.integrate_dz_general(sigma_p, sol.E_map)
        sigma = (sigma - sigma.eval_0() + sig0).clean()
        hLT = [[(mp.mpc(0, 1) * (kv[i] * V[j] + kv[j] * V[i]) + mp.mpf('0.5') * tau * Pi[i][j] + sigma * khat[i] * khat[j]).clean()
                for j in range(3)] for i in range(3)]
        PiM = [[sum((Pi[i][r] * (-2 * Smn[r][j]) for r in range(3)), ZFunc.zero()) for j in range(3)] for i in range(3)]
        PM = [[sum((PiM[i][r] * Pi[r][j] for r in range(3)), ZFunc.zero()) for j in range(3)] for i in range(3)]
        trP = PM[0][0] + PM[1][1] + PM[2][2]
        rhs_TT = [[(PM[i][j] - mp.mpf('0.5') * Pi[i][j] * trP).clean() for j in range(3)] for i in range(3)]
        bdy_TT = [[sum(Pi[i][r] * bdy_mat[r][s] * Pi[s][j] for r in range(3) for s in range(3)) for j in range(3)] for i in range(3)]
        trB = sum(bdy_TT[i][i] for i in range(3))
        bdy_TT = [[bdy_TT[i][j] - mp.mpf('0.5') * Pi[i][j] * trB for j in range(3)] for i in range(3)]
        hTT = [[ZFunc.zero() for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(i, 3):
                s = ZFunc.zero() if rhs_TT[i][j].is_zero() else solve_Lk(rhs_TT[i][j], w, k, sol.E_map, enforce_dirichlet=True)
                if abs(bdy_TT[i][j]) > fgp.ZERO_TOL:
                    s = (s + ZFunc({(w,): [bdy_TT[i][j], bdy_TT[i][j] * k]})).clean()
                hTT[i][j] = s
                hTT[j][i] = s
        sol.h[w] = matadd(hTT, hLT)
        sol.compute_derived(w)
        sol.R3_full[w] = sol.mat_clean(matadd(sol.linear_R3(kv, sol.h[w]), R3_nl))
    sol.solve_word((1, 2, 3), need_full_h=False)
    # Exact variation of S_ren[g0 = exp(H)] w.r.t. eps_4: tr(g0^{-1} (d_4 g0) g0^{-1} g3),
    # with det(exp(H)) = exp(tr(H)) = 1, g0^{-1} = exp(-H), and
    #   d_4(exp(H)) = e_4 + (1/2){e_4, H} + (1/6)(e_4 H^2 + H e_4 H + H^2 e_4) + ...
    I3m = [[mp.mpc(1 if i == j else 0) for j in range(3)] for i in range(3)]
    def d_add(A, B, c=1):
        out = dict(A)
        for w, M in B.items():
            cM = [[c * x for x in row] for row in M]
            out[w] = matadd(out[w], cM) if w in out else cM
        return out
    def d_mul(A, B, maxl=3):
        out = {}
        for w1, M1 in A.items():
            for w2, M2 in B.items():
                if len(w1) + len(w2) > maxl or (set(w1) & set(w2)):
                    continue
                w = tuple(sorted(w1 + w2))
                P = matmul(M1, M2)
                out[w] = matadd(out[w], P) if w in out else P
        return out
    H0 = {(i,): ets[i] for i in [1, 2, 3]}
    H0_2 = d_mul(H0, H0)
    ginv0 = d_add(d_add({(): I3m}, H0, -1), H0_2, mp.mpf('0.5'))
    e4d = {(): ets[4]}
    dg1 = d_add(d_mul(e4d, H0), d_mul(H0, e4d))
    dg2 = d_add(d_add(d_mul(e4d, H0_2), d_mul(d_mul(H0, e4d), H0)), d_mul(H0_2, e4d))
    dg = d_add(d_add(e4d, dg1, mp.mpf('0.5')), dg2, mp.mpf(1) / 6)
    g3d = {w: sol.extract_g3(w) for w in [(1,), (2,), (3,), (1, 2), (1, 3), (2, 3), (1, 2, 3)]}
    # Add the Dirichlet homogeneous shift bdy123 = (H^3/6)_{123} in h_{(1,2,3)}(z):
    # bdy123^{TT} b_0(k_4; z) contributes +(k_4^3 / 3) tr(e_4 bdy123) to tr(e_4 g_{(3),123}).
    H0_3 = d_mul(H0_2, H0)
    k4n = sol.get_k((1, 2, 3))[1]
    M_exp = d_mul(d_mul(ginv0, dg), d_mul(ginv0, g3d))
    return tr3(M_exp[(1, 2, 3)]) + (k4n ** 3 / 3) * tr3(matmul(ets[4], [[x / 6 for x in row] for row in H0_3[(1, 2, 3)]]))


def apply_G3_integral(src, k, E_map):
    def int_0_to_z(p, a):
        if abs(a) < mp.mpf('1e-60'):
            poly = [mp.mpc(0)] * (p + 2)
            poly[p + 1] = mp.mpc(1) / (p + 1)
            return ('const', poly)
        fac = mp.factorial(p) / (a ** (p + 1))
        return ('split', fac, [-fac * (a ** m) / mp.factorial(m) for m in range(p + 1)])

    def int_z_to_inf(p, a):
        fac = mp.factorial(p) / (a ** (p + 1))
        return [fac * (a ** m) / mp.factorial(m) for m in range(p + 1)]

    def poly_mul(A, B):
        r = [mp.mpc(0)] * (len(A) + len(B) - 1)
        for i, x in enumerate(A):
            for j, y in enumerate(B):
                r[i + j] += x * y
        return r

    def add_term(d, ek, poly):
        if ek in d:
            u = d[ek]
            if len(poly) > len(u):
                u.extend([mp.mpc(0)] * (len(poly) - len(u)))
            for i, c in enumerate(poly):
                u[i] += c
        else:
            d[ek] = list(poly)

    out = {}
    src = src.clean()
    k_key = next((w,) for w, val in E_map.items() if abs(val - k) < mp.mpf('1e-55'))
    pref = mp.mpc(1) / (2 * k ** 3)
    for ek, cs in src.terms.items():
        E = energy_val(ek, E_map)
        c0 = cs[0] if len(cs) > 0 else mp.mpc(0)
        c1 = cs[1] if len(cs) > 1 else mp.mpc(0)
        assert abs(c1 - E * c0) < mp.mpf('1e-55') * (1 + abs(c0) + abs(c1))
        if abs(c0) > fgp.ZERO_TOL:
            S = k ** 2 - E ** 2
            add_term(out, ek, [c0 / S, c0 * E / S])
            add_term(out, k_key, [-c0 / S, -c0 * k / S])
        for r in range(2, len(cs)):
            cr = cs[r]
            if abs(cr) <= fgp.ZERO_TOL:
                continue
            p = r - 2
            a1, a2 = E - k, E + k
            i1_0, i1_1 = int_0_to_z(p, a1), int_0_to_z(p + 1, a1)
            i2_0, i2_1 = int_z_to_inf(p, a2), int_z_to_inf(p + 1, a2)
            i3_0, i3_1 = mp.factorial(p) / (a2 ** (p + 1)), mp.factorial(p + 1) / (a2 ** (p + 2))
            hom_c = -pref * cr * (-(i3_0 + k * i3_1))
            if i1_0[0] == 'split':
                hom_c += -pref * cr * i1_0[1]
                add_term(out, ek, [-pref * cr * x for x in poly_mul([1, k], i1_0[2])])
            else:
                add_term(out, k_key, [-pref * cr * x for x in poly_mul([1, k], i1_0[1])])
            if i1_1[0] == 'split':
                hom_c += -pref * cr * (-k) * i1_1[1]
                add_term(out, ek, [-pref * cr * (-k) * x for x in poly_mul([1, k], i1_1[2])])
            else:
                add_term(out, k_key, [-pref * cr * (-k) * x for x in poly_mul([1, k], i1_1[1])])
            add_term(out, k_key, [hom_c, hom_c * k])
            p2 = [(i2_0[m] if m < len(i2_0) else 0) + k * (i2_1[m] if m < len(i2_1) else 0)
                  for m in range(max(len(i2_0), len(i2_1)))]
            add_term(out, ek, [-pref * cr * x for x in poly_mul([1, -k], p2)])
    return ZFunc(out).clean()


def adm_witten_order_N(ks, ets, N):
    items = list(range(1, N + 1))
    sol = FGSolver(ks, ets, enforce_constant_dirichlet=True)
    gam = {}
    for i in items:
        sol.solve_order_1(i)
        gam[(i,)] = sol.h[(i,)]
    for w in combinations(items, 2):
        kv, k = sol.get_k(w)
        k2 = k ** 2
        khat = [kv[a] / k for a in range(3)]
        Pi = [[(mp.mpc(1 if a == b else 0) - khat[a] * khat[b]) for b in range(3)] for a in range(3)]
        Sz, SH, Smn, _ = sol.sources_for_word(w)
        Pi_Sz = [sum((Pi[mu][nu] * Sz[nu] for nu in range(3)), ZFunc.zero()) for mu in range(3)]
        k_Sz = sum((kv[nu] * Sz[nu] for nu in range(3)), ZFunc.zero())
        V = [(fgp.integrate_dz_general((2 / k2 * Pi_Sz[mu]).clean(), sol.E_map)) for mu in range(3)]
        V = [(v - v.eval_0()).clean() for v in V]
        tau_p = (mp.mpc(0, -2) / k2 * k_Sz).clean()
        tau = fgp.integrate_dz_general(tau_p, sol.E_map)
        tau = (tau - tau.eval_0()).clean()
        sigma_p = (-tau_p - mp.mpf('0.5') * (SH + k2 * tau).mul_z(1)).clean()
        sigma = fgp.integrate_dz_general(sigma_p, sol.E_map)
        sigma = (sigma - sigma.eval_0()).clean()
        hLT = [[(mp.mpc(0, 1) * (kv[a] * V[b] + kv[b] * V[a]) + mp.mpf('0.5') * tau * Pi[a][b] + sigma * khat[a] * khat[b]).clean()
                for b in range(3)] for a in range(3)]
        PiM = [[sum((Pi[i][a] * (-2 * Smn[a][j]) for a in range(3)), ZFunc.zero()) for j in range(3)] for i in range(3)]
        PM = [[sum((PiM[i][b] * Pi[b][j] for b in range(3)), ZFunc.zero()) for j in range(3)] for i in range(3)]
        trP = PM[0][0] + PM[1][1] + PM[2][2]
        rhs_TT = [[(PM[i][j] - mp.mpf('0.5') * Pi[i][j] * trP).clean() for j in range(3)] for i in range(3)]
        hTT = [[ZFunc.zero() for _ in range(3)] for _ in range(3)]
        for i in range(3):
            for j in range(i, 3):
                s = apply_G3_integral(rhs_TT[i][j], k, sol.E_map) if not rhs_TT[i][j].is_zero() else ZFunc.zero()
                hTT[i][j] = s
                hTT[j][i] = s
        gam[w] = [[(hTT[a][b] + hLT[a][b]).clean() for b in range(3)] for a in range(3)]

    I3 = [[ZFunc.const(1 if i == j else 0) for j in range(3)] for i in range(3)]

    def s_add(A, B, c=1):
        out = dict(A)
        for w, v in B.items():
            if w in out:
                out[w] = (
                    [[(out[w][i][j] + c * v[i][j]).clean() for j in range(3)] for i in range(3)]
                    if isinstance(v, list) else (out[w] + c * v).clean()
                )
            else:
                out[w] = (
                    [[(c * v[i][j]).clean() for j in range(3)] for i in range(3)]
                    if isinstance(v, list) else (c * v).clean()
                )
        return out

    def s_mul_mat(A, B):
        out = {}
        for w1, M1 in A.items():
            for w2, M2 in B.items():
                if len(w1) + len(w2) > N or (set(w1) & set(w2)):
                    continue
                w = tuple(sorted(w1 + w2))
                P = [[sum((M1[i][k] * M2[k][j] for k in range(3)), ZFunc.zero()).clean() for j in range(3)] for i in range(3)]
                out[w] = [[(out[w][i][j] + P[i][j]).clean() for j in range(3)] for i in range(3)] if w in out else P
        return out

    def s_mul_sc(A, B):
        out = {}
        for w1, v1 in A.items():
            for w2, v2 in B.items():
                if len(w1) + len(w2) > N or (set(w1) & set(w2)):
                    continue
                w = tuple(sorted(w1 + w2))
                p = (v1 * v2).clean()
                out[w] = (out[w] + p).clean() if w in out else p
        return out

    s_tr = lambda A: {w: (M[0][0] + M[1][1] + M[2][2]).clean() for w, M in A.items()}
    ginv_d = {(): I3}
    cur = gam
    for p in range(1, N + 1):
        if p > 1:
            cur = s_mul_mat(cur, gam)
        ginv_d = s_add(ginv_d, cur, (-1) ** p)
    trlog = {}
    cur = gam
    for p in range(1, N + 1):
        if p > 1:
            cur = s_mul_mat(cur, gam)
        trlog = s_add(trlog, s_tr(cur), mp.mpf((-1) ** (p - 1)) / p)
    sqrtg_d = {(): ZFunc.const(1)}
    for sz in range(1, N + 1):
        for w in combinations(items, sz):
            val = ZFunc.zero()
            for mask in range(1, 1 << sz):
                w1 = tuple(w[i] for i in range(sz) if (mask >> i) & 1)
                w2 = tuple(w[i] for i in range(sz) if not ((mask >> i) & 1))
                if w1 in trlog and w2 in sqrtg_d:
                    val = val + len(w1) * mp.mpf('0.5') * trlog[w1] * sqrtg_d[w2]
            val = (val * (mp.mpf(1) / sz)).clean()
            if not val.is_zero():
                sqrtg_d[w] = val

    D_d = {w: [[M[i][j].diff_z(sol.E_map) for j in range(3)] for i in range(3)] for w, M in gam.items()}
    A_d = s_mul_mat(ginv_d, D_d)
    trA_d = s_tr(A_d)
    kin_d = {w: (mp.mpf('0.25') * v).clean() for w, v in s_add(s_tr(s_mul_mat(A_d, A_d)), s_mul_sc(trA_d, trA_d), -1).items()}
    d_h = {}
    for w, M in gam.items():
        kv, _ = sol.get_k(w)
        d_h[w] = [[[mp.mpc(0, 1) * kv[a] * M[i][j] for j in range(3)] for i in range(3)] for a in range(3)]
    Gam = {}
    for w1, Ginv in ginv_d.items():
        for w2, dh in d_h.items():
            if len(w1) + len(w2) > N or (set(w1) & set(w2)):
                continue
            w = tuple(sorted(w1 + w2))
            G = [[[sum((mp.mpf('0.5') * Ginv[r][q] * (dh[m][n][q] + dh[n][m][q] - dh[q][m][n]) for q in range(3)), ZFunc.zero()).clean()
                   for n in range(3)] for m in range(3)] for r in range(3)]
            Gam[w] = [[[(Gam[w][r][m][n] + G[r][m][n]).clean() for n in range(3)] for m in range(3)] for r in range(3)] if w in Gam else G
    R3_d = {}
    for w, G in Gam.items():
        kv, _ = sol.get_k(w)
        R3_d[w] = [[sum((mp.mpc(0, 1) * kv[r] * G[r][m][n] - mp.mpc(0, 1) * kv[n] * G[r][m][r] for r in range(3)), ZFunc.zero()).clean()
                    for n in range(3)] for m in range(3)]
    for w1, G1 in Gam.items():
        for w2, G2 in Gam.items():
            if len(w1) + len(w2) > N or (set(w1) & set(w2)):
                continue
            w = tuple(sorted(w1 + w2))
            if w not in R3_d:
                R3_d[w] = [[ZFunc.zero() for _ in range(3)] for _ in range(3)]
            for m in range(3):
                for n in range(3):
                    val = ZFunc.zero()
                    for r in range(3):
                        for p in range(3):
                            val = val + G1[r][r][p] * G2[p][m][n] - G1[r][n][p] * G2[p][m][r]
                    R3_d[w][m][n] = (R3_d[w][m][n] + val).clean()
    R3_sc = s_tr(s_mul_mat(ginv_d, R3_d))
    W = tuple(items)
    L_num = s_mul_sc(sqrtg_d, s_add(kin_d, R3_sc, -1)).get(W, ZFunc.zero())
    CT_num = s_mul_sc(sqrtg_d, R3_sc).get(W, ZFunc.zero())
    inv_eps, log_eps, finite = mp.mpc(0), mp.mpc(0), mp.mpc(0)
    for ek, cs in L_num.terms.items():
        if ek == ():
            inv_eps += cs[0] if cs else 0
            continue
        E = energy_val(ek, sol.E_map)
        p0 = cs[0] if len(cs) > 0 else 0
        p1 = cs[1] if len(cs) > 1 else 0
        inv_eps += p0
        log_eps += p1 - p0 * E
        finite += -p0 * E - (p1 - p0 * E) * mp.log(E)
        for r in range(2, len(cs)):
            finite += cs[r] * mp.factorial(r - 2) / (E ** (r - 1))
    inv_eps += CT_num.eval_0()
    return finite, abs(inv_eps), abs(log_eps)


# ---------------------------------------------------------------------------
# Test sections
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--fast', action='store_true')
    args = ap.parse_args()
    t_start = time.time()
    out = {'mp_dps': 100, 'tests': {}}

    # Generic non-coplanar 3D momentum set 1 (used for 5pt) & set 2 (distinct magnitudes)
    k1 = [mp.mpf('1.3'), mp.mpf('0.7'), mp.mpf('-0.5')]
    k2 = [mp.mpf('-0.9'), mp.mpf('1.1'), mp.mpf('0.8')]
    k3 = [mp.mpf('0.4'), mp.mpf('-1.6'), mp.mpf('1.2')]
    k4 = [mp.mpf('0.6'), mp.mpf('0.9'), mp.mpf('-1.1')]
    k5 = [-(k1[a] + k2[a] + k3[a] + k4[a]) for a in range(3)]
    ks5 = {1: k1, 2: k2, 3: k3, 4: k4, 5: k5}
    k4_pt4 = [-(k1[a] + k2[a] + k3[a]) for a in range(3)]
    ks4 = {1: k1, 2: k2, 3: k3, 4: k4_pt4}

    # --- 1. Symbolic 4D Einstein-Hilbert vs ADM + GHY + CT, and G_3 vs solve_Lk ---
    print('[1] ADM vs 4D Einstein-Hilbert & radial Green function G_3...')
    t, x, y, z = sp.symbols('t x y z', positive=True)
    gam = sp.Matrix([
        [1 + t * z + x ** 2 * z ** 2 / 3, t * x / 2 + y * z / 5, t * z ** 2 / 7],
        [t * x / 2 + y * z / 5, 1 + y * z / 2 + z ** 3 / 11, x * y / 4],
        [t * z ** 2 / 7, x * y / 4, 1 + t * y * z / 3 + x * z / 6],
    ])
    sub = {t: sp.Rational(1, 3), x: sp.Rational(2, 5), y: sp.Rational(3, 7), z: sp.Rational(5, 4)}
    def ricci_at(M, coords):
        n = len(coords)
        Mv = M.subs(sub)
        Minv = Mv.inv()
        dM = [[[sp.diff(M[i, j], coords[a]).subs(sub) for j in range(n)] for i in range(n)] for a in range(n)]
        d2M = [[[[sp.diff(M[i, j], coords[a], coords[b]).subs(sub) for j in range(n)] for i in range(n)] for b in range(n)] for a in range(n)]
        dMinv = [[[-sum(Minv[i, p] * dM[a][p][q] * Minv[q, j] for p in range(n) for q in range(n)) for j in range(n)] for i in range(n)] for a in range(n)]
        G = [[[sp.Rational(1, 2) * sum(Minv[r, q] * (dM[m][k][q] + dM[k][m][q] - dM[q][m][k]) for q in range(n)) for k in range(n)] for m in range(n)] for r in range(3 if n == 3 else 4)]
        dG = [[[[sp.Rational(1, 2) * sum(
            dMinv[a][r][q] * (dM[m][k][q] + dM[k][m][q] - dM[q][m][k])
            + Minv[r, q] * (d2M[a][m][k][q] + d2M[a][k][m][q] - d2M[a][q][m][k]) for q in range(n)
        ) for k in range(n)] for m in range(n)] for r in range(n)] for a in range(n)]
        R = sp.Matrix([[sum(dG[r][r][m][k] - dG[k][r][m][r] + sum(G[r][r][p] * G[p][m][k] - G[r][k][p] * G[p][m][r] for p in range(n)) for r in range(n)) for k in range(n)] for m in range(n)])
        return (Minv * R).trace(), Mv, Minv
    g4 = sp.Matrix(4, 4, lambda i, j: gam[i, j] if i < 3 and j < 3 else (1 if i == 3 and j == 3 else 0)) / z ** 2
    R4, g4v, _ = ricci_at(g4, [t, x, y, z])
    R3, gamv, gaminv = ricci_at(gam, [t, x, y])
    A_sym = gam.inv() * sp.Matrix(3, 3, lambda i, j: sp.diff(gam[i, j], z))
    Av = gaminv * sp.Matrix(3, 3, lambda i, j: sp.diff(gam[i, j], z)).subs(sub)
    EH = -sp.sqrt(g4v.det()) * (R4 + 6)
    L_adm = (sp.sqrt(gamv.det()) / sub[z] ** 2) * (sp.Rational(1, 4) * ((Av * Av).trace() - Av.trace() ** 2) - R3)
    td = sp.diff(sp.sqrt(gam.det()) * (-2 / z ** 3 + A_sym.trace() / z ** 2), z).subs(sub)
    eh_diff = sp.simplify(EH - (L_adm + td))
    assert eh_diff == 0

    Em_g = {(1,): mp.mpf('1.3'), (2,): mp.mpf('1.7'), (1, 2): mp.mpf('2.1')}
    src_g = ZFunc({((1,), (2,)): [mp.mpc(1), mp.mpf('3.0'), mp.mpf('2.21'), mp.mpc('0.4'), mp.mpc('-0.2')]})
    u_g3 = apply_G3_integral(src_g, mp.mpf('2.1'), Em_g)
    u_lk = solve_Lk(src_g, (1, 2), mp.mpf('2.1'), Em_g, enforce_dirichlet=True)
    z0 = mp.mpf('0.7')
    du = u_g3.diff_z(Em_g)
    ode_res = abs(-du.diff_z(Em_g).eval_at(z0, Em_g) + (2 / z0) * du.eval_at(z0, Em_g) + mp.mpf('2.1') ** 2 * u_g3.eval_at(z0, Em_g) - src_g.eval_at(z0, Em_g))
    g3_diff = abs(u_g3.eval_at(z0, Em_g) - u_lk.eval_at(z0, Em_g))
    assert ode_res < mp.mpf('1e-90') and g3_diff < mp.mpf('1e-90')
    out['tests']['adm_and_G3'] = {
        'eh_minus_adm_minus_td': str(eh_diff),
        'G3_ode_residual': fstr(ode_res, 5),
        'G3_u0': fstr(abs(u_g3.eval_0()), 5),
        'G3_minus_solve_Lk': fstr(g3_diff, 5),
    }

    # --- 2. Exact FG basis B(E; a+|R|), z^{-1} tr(A), even h^{(0)}, 10/10 EoMs, boxed formula ---
    print('[2] Basis theorem B(E; a+|R|), EoMs, boxed formula F(pi|5), recursive factorization...')
    ets5 = {i: make_tt_pol(ks5[i], 1 if i <= 3 else -1)[1] for i in range(1, 6)}
    sol5 = FGSolver(ks5, ets5, enforce_constant_dirichlet=True)
    for i in [1, 2, 3, 4]:
        sol5.solve_order_1(i)
    eom_max = mp.mpf(0)
    for w in [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4), (1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4)]:
        sol5.solve_word(w, need_full_h=True)
        ezz, ez, emn = sol5.check_equations(w)
        eom_max = max(eom_max, ezz, ez, emn)
    _, _, Smn5, _ = sol5.sources_for_word((1, 2, 3, 4))
    hTT5, hLT5, hw5 = sol5.solve_word((1, 2, 3, 4), need_full_h=False)
    assert eom_max < mp.mpf('1e-90')

    def basis_stats(mat_list, word_len):
        max_exc, max_f1 = -999, mp.mpf(0)
        for H in mat_list:
            for i in range(3):
                for j in range(3):
                    for ek, cs in H[i][j].clean().terms.items():
                        u = set().union(*ek) if ek else set()
                        max_exc = max(max_exc, (len(cs) - 1) - (len(ek) + word_len - len(u)))
                        E = energy_val(ek, sol5.E_map)
                        c0 = cs[0] if len(cs) > 0 else 0
                        c1 = cs[1] if len(cs) > 1 else 0
                        max_f1 = max(max_f1, abs(c1 - E * c0))
        return max_exc, max_f1

    exc_tt, f1_tt = basis_stats([hTT5], 4)
    exc_lt, f1_lt = basis_stats([hLT5], 4)
    assert exc_tt <= 0 and exc_lt <= 0 and max(f1_tt, f1_lt) < mp.mpf('1e-90')

    trA_0, trA_f1, trA_exc = mp.mpf(0), mp.mpf(0), -999
    for w in [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4), (1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4)]:
        trA = (sol5.A[w][0][0] + sol5.A[w][1][1] + sol5.A[w][2][2]).clean()
        for ek, cs in trA.terms.items():
            trA_0 = max(trA_0, abs(cs[0]))
            f = cs[1:]
            u = set().union(*ek) if ek else set()
            trA_exc = max(trA_exc, (len(f) - 1) - (len(ek) + len(w) - len(u) - 1))
            E = energy_val(ek, sol5.E_map)
            trA_f1 = max(trA_f1, abs((f[1] if len(f) > 1 else 0) - E * (f[0] if len(f) > 0 else 0)))
    assert trA_exc <= 0 and max(trA_0, trA_f1) < mp.mpf('1e-90')

    odd_h0 = mp.mpf(0)
    for H in [sol5.h[(1, 2)], sol5.h[(1, 2, 3)], hTT5, hLT5]:
        for i in range(3):
            for j in range(3):
                cs = H[i][j].clean().terms.get((), [])
                for r in range(1, len(cs), 2):
                    odd_h0 = max(odd_h0, abs(cs[r]))
    assert odd_h0 < mp.mpf('1e-90')

    # Boxed energy-pole formula vs exact g_{(3)} across ALL 14 full-set + 16 proper-subset + 1 empty (Q=empty) blocks at 5pt!
    k5n = sol5.get_k((1, 2, 3, 4))[1]
    rhs5 = ZFunc.zero()
    for a in range(3):
        for b in range(3):
            rhs5 = rhs5 + (-2 * ets5[5][a][b]) * Smn5[b][a]
    rhs5 = rhs5.clean()
    # Distribute u_0^{W} * k5^3 / 3 across ALL pi != {W} (including pi = empty!)
    box_max_err = mp.mpf(0)
    c0_w = sum(ets5[5][a][b] * hTT5[b][a].clean().terms.get(((1, 2, 3, 4),), [0])[0] for a in range(3) for b in range(3))
    c0_rest = mp.mpc(0)
    box_sum = mp.mpc(0)
    f_box_empty = mp.mpc(0)
    n_full, n_prop, n_empty = 0, 0, 0
    for ek, cs in rhs5.terms.items():
        E_ek = energy_val(ek, sol5.E_map)
        c0 = cs[0] if len(cs) > 0 else mp.mpc(0)
        E_T = E_ek + k5n
        f_box = c0 * (-E_T + E_ek * k5n / E_T)
        for r in range(2, len(cs)):
            f_box += cs[r] * (mp.factorial(r - 2) / (E_T ** (r - 1)) + k5n * mp.factorial(r - 1) / (E_T ** r))
        f_box /= 3
        box_sum += f_box
        # Compare against exact g3[ek] - u0[ek] * k5n^3 / 3
        u0_ek = sum(ets5[5][a][b] * hTT5[b][a].clean().terms[ek][0] for a in range(3) for b in range(3) if ek in hTT5[b][a].clean().terms)
        c0_rest += u0_ek
        g3_ek = sum(ets5[5][a][b] * ZFunc({ek: hTT5[b][a].clean().terms[ek]}).coeff_z(3, sol5.E_map)
                    for a in range(3) for b in range(3) if ek in hTT5[b][a].clean().terms)
        g3_sub = g3_ek - u0_ek * (k5n ** 3) / 3
        box_max_err = max(box_max_err, abs(f_box - g3_sub))
        u_set = set().union(*ek) if ek else set()
        if len(u_set) == 4:
            n_full += 1
        elif len(u_set) > 0:
            n_prop += 1
        else:
            n_empty += 1
            f_box_empty = f_box
    u0_empty = sum(ets5[5][a][b] * hTT5[b][a].clean().terms.get((), [0])[0] for a in range(3) for b in range(3))
    g3_total = sum(ets5[5][a][b] * hw5[b][a].coeff_z(3, sol5.E_map) for a in range(3) for b in range(3))
    empty_err = abs(f_box_empty + (k5n ** 3 / 3) * u0_empty)
    box_total_err = abs(box_sum - g3_total)
    assert n_full == 14 and n_prop == 16 and n_empty == 1
    assert box_max_err < mp.mpf('1e-90') and empty_err < mp.mpf('1e-90') and box_total_err < mp.mpf('1e-90')
    assert abs(c0_w + c0_rest) < mp.mpf('1e-90')

    # Verify exact recursive factorization for (12,3,4|5), (14,2,3|5), (12,34|5), (123,4|5)
    def unm_F(ks_u, ts_u, a):
        sol_u = FGSolver(ks_u, ts_u, enforce_constant_dirichlet=True)
        for i in range(1, a + 1):
            sol_u.solve_order_1(i)
        for sz in range(2, a):
            for w in combinations(range(1, a + 1), sz):
                sol_u.solve_word(w, need_full_h=True)
        _, _, Smn_u, _ = sol_u.sources_for_word(tuple(range(1, a + 1)))
        ek_u = tuple((i,) for i in range(1, a + 1))
        k_last = sol_u.get_k(tuple(range(1, a + 1)))[1]
        E_u = sum(sol_u.E_map[(i,)] for i in range(1, a + 1))
        rhs_u = sum(((-2 * ts_u[a + 1][p][q]) * Smn_u[q][p] for p in range(3) for q in range(3)), ZFunc.zero()).clean()
        cs = rhs_u.terms[ek_u]
        E_T = E_u + k_last
        val = cs[0] * (-E_T + E_u * k_last / E_T)
        for r in range(2, len(cs)):
            val += cs[r] * (mp.factorial(r - 2) / (E_T ** (r - 1)) + k_last * mp.factorial(r - 1) / (E_T ** r))
        return val / 3

    def merged_eps(w):
        return [[sol5.h[w][i][j].clean().terms.get((w,), [mp.mpc(0)])[0] for j in range(3)] for i in range(3)]

    def full_F(ek):
        cs = rhs5.terms[ek]
        E_ek = energy_val(ek, sol5.E_map)
        E_T = E_ek + k5n
        val = cs[0] * (-E_T + E_ek * k5n / E_T)
        for r in range(2, len(cs)):
            val += cs[r] * (mp.factorial(r - 2) / (E_T ** (r - 1)) + k5n * mp.factorial(r - 1) / (E_T ** r))
        return val / 3

    rec_errs = {}
    for label, ek, words in [
        ('(12,3,4|5)', ((1, 2), (3,), (4,)), [(1, 2), (3,), (4,)]),
        ('(14,2,3|5)', ((1, 4), (2,), (3,)), [(1, 4), (2,), (3,)]),
        ('(12,34|5)', ((1, 2), (3, 4)), [(1, 2), (3, 4)]),
        ('(123,4|5)', ((1, 2, 3), (4,)), [(1, 2, 3), (4,)]),
    ]:
        ks_u = {idx + 1: sol5.get_k(w)[0] for idx, w in enumerate(words)}
        ks_u[len(words) + 1] = ks5[5]
        ts_u = {idx + 1: (merged_eps(w) if len(w) > 1 else ets5[w[0]]) for idx, w in enumerate(words)}
        ts_u[len(words) + 1] = ets5[5]
        err = abs(full_F(ek) - unm_F(ks_u, ts_u, len(words)))
        assert err < mp.mpf('1e-90')
        rec_errs[label] = fstr(err, 5)
    # Check strictly TT merged polarizations eps^{(1)}(12) and eps^{(1)}(123)
    tt_merged = {}
    for w in [(1, 2), (1, 2, 3)]:
        ew = merged_eps(w)
        kw = sol5.get_k(w)[0]
        div_e = max(abs(sum(kw[a] * ew[a][b] for a in range(3))) for b in range(3))
        tr_e = abs(tr3(ew))
        assert max(div_e, tr_e) < mp.mpf('1e-95')
        tt_merged[str(w)] = {'|k.eps|': fstr(div_e, 5), '|tr(eps)|': fstr(tr_e, 5)}

    out['tests']['basis_and_factorization'] = {
        'max_eom_res_orders_2_3': fstr(eom_max, 5),
        'hTT_5pt_deg_excess': exc_tt,
        'hLT_5pt_deg_excess': exc_lt,
        'hTT_5pt_max_c1_minus_Ec0': fstr(f1_tt, 5),
        'hLT_5pt_max_c1_minus_Ec0': fstr(f1_lt, 5),
        'trA_max_at_0': fstr(trA_0, 5),
        'trA_deg_excess': trA_exc,
        'trA_max_f1_minus_Ef0': fstr(trA_f1, 5),
        'h0_max_odd_z': fstr(odd_h0, 5),
        'boxed_formula_5pt_full_count': n_full,
        'boxed_formula_5pt_proper_count': n_prop,
        'boxed_formula_5pt_empty_count': n_empty,
        'boxed_formula_max_err': fstr(box_max_err, 5),
        'boxed_formula_total_err': fstr(box_total_err, 5),
        'F_empty_val': fstr(f_box_empty, 10),
        'u0_empty_val': fstr(u0_empty, 10),
        'F_empty_minus_minus_k53_u0_over_3': fstr(empty_err, 5),
        'dirichlet_c0_balance': fstr(abs(c0_w + c0_rest), 5),
        'recursive_factorization_errs': rec_errs,
        'merged_TT_checks': tt_merged,
    }

    # --- 3. Exact 3pt formula, 2-pt merged mode, and 4pt BGJPS (2212.07370) match (2 kinematic points!) ---
    print('[3] Exact 3pt formula & 4pt match to BGJPS (arXiv:2212.07370) on 2 kinematic points...')
    bgjps = load_bgjps()
    p1, p2 = k1, k2
    p3 = [-(p1[a] + p2[a]) for a in range(3)]
    ps = {1: p1, 2: p2, 3: p3}
    ns3 = [mp.sqrt(dot3(ps[i], ps[i])) for i in [1, 2, 3]]
    E3 = sum(ns3)
    I3 = -E3 + (ns3[0] * ns3[1] + ns3[1] * ns3[2] + ns3[2] * ns3[0]) / E3 + ns3[0] * ns3[1] * ns3[2] / E3 ** 2
    res_3pt = {}
    for hset in [(1, 1, 1), (1, 1, -1), (1, -1, -1)]:
        pevs = {i: make_tt_pol(ps[i], hset[i - 1])[0] for i in [1, 2, 3]}
        pets = {i: make_tt_pol(ps[i], hset[i - 1])[1] for i in [1, 2, 3]}
        m3, _ = correlator_from_fg(ps, pets, 2, enforce_const=True)
        A3 = dot3(pevs[1], pevs[2]) * dot3(pevs[3], p1) + dot3(pevs[2], pevs[3]) * dot3(pevs[1], p2) + dot3(pevs[3], pevs[1]) * dot3(pevs[2], p3)
        tr123 = tr3(matmul(pets[1], matmul(pets[2], pets[3])))
        m3_pred = (I3 * A3 ** 2 - sum(n ** 3 for n in ns3) * tr123) / 3
        err = abs(m3 - m3_pred)
        assert err < mp.mpf('1e-95')
        res_3pt[str(hset)] = fstr(err, 5)

    # Check 3->2 Maldacena soft-graviton theorem (linear and exponential metric)
    k1_s = [mp.mpf('1.3'), mp.mpf('0.7'), mp.mpf('-0.5')]
    k3_s = [mp.mpc(0), mp.mpc(0), mp.mpf('1e-15')]
    k2_s = [-(k1_s[a] + k3_s[a]) for a in range(3)]
    e3_s = [[mp.mpc(1), mp.mpc(0), mp.mpc(0)], [mp.mpc(0), mp.mpc(-1), mp.mpc(0)], [mp.mpc(0), mp.mpc(0), mp.mpc(0)]]
    _, t1_s = make_tt_pol(k1_s, 1)
    _, t2_s = make_tt_pol(k2_s, 1)
    n1_s = mp.sqrt(dot3(k1_s, k1_s))
    m3_soft, _ = correlator_from_fg({1: k1_s, 2: k2_s, 3: k3_s}, {1: t1_s, 2: t2_s, 3: e3_s}, 2, enforce_const=True)
    dM2_k = -mp.mpf('0.5') * n1_s * dot3(k1_s, apply_mat(e3_s, k1_s)) * tr3(matmul(t1_s, t2_s))
    dM2_e = -mp.mpf(2) / 3 * (n1_s ** 3) * tr3(matmul(e3_s, matmul(t1_s, t2_s)))
    soft_32_lin = abs(m3_soft / (dM2_k + dM2_e) - 1)
    soft_32_exp = abs((m3_soft - dM2_e) / dM2_k - 1)
    assert soft_32_lin < mp.mpf('1e-13') and soft_32_exp < mp.mpf('1e-13')

    # 4pt BGJPS match across all 4 helicities + S_4 symmetry on 2 kinematic points
    ks4_alt = {
        1: [mp.mpf('2.1'), mp.mpf('-1.4'), mp.mpf('0.3')],
        2: [mp.mpf('-0.7'), mp.mpf('2.3'), mp.mpf('1.9')],
        3: [mp.mpf('-1.8'), mp.mpf('-0.6'), mp.mpf('-0.8')],
    }
    ks4_alt[4] = [-(ks4_alt[1][a] + ks4_alt[2][a] + ks4_alt[3][a]) for a in range(3)]
    bgjps_res = {}
    for pt_name, kset in [('pt1', ks4), ('pt2', ks4_alt)]:
        bgjps_res[pt_name] = {}
        for hset in [(1, 1, 1, 1), (1, 1, 1, -1), (1, 1, -1, -1), (1, -1, 1, -1)]:
            evs = {i: make_tt_pol(kset[i], hset[i - 1])[0] for i in range(1, 5)}
            ets = {i: make_tt_pol(kset[i], hset[i - 1])[1] for i in range(1, 5)}
            m4_exp = solve_exp_4pt(kset, evs)
            m4_bg = bgjps(kset, evs)
            ratio_err = abs(m4_exp / (4 * m4_bg) - mp.mpf(1) / 3)
            # S_4 permutation check (1 <-> 4) on linear metric too:
            m4_lin1, _ = correlator_from_fg(kset, ets, 3, enforce_const=True)
            perm = [4, 2, 3, 1]
            m4_lin2, _ = correlator_from_fg({i + 1: kset[perm[i]] for i in range(4)}, {i + 1: ets[perm[i]] for i in range(4)}, 3, enforce_const=True)
            s4_lin = abs(m4_lin1 - m4_lin2)
            assert ratio_err < mp.mpf('1e-95') and s4_lin < mp.mpf('1e-95')
            bgjps_res[pt_name][str(hset)] = {'|(3/4)m4_exp/BGJPS-1|': fstr(ratio_err * 3, 5), '|m4_lin_S4|': fstr(s4_lin, 5)}
    out['tests']['3pt_and_4pt_BGJPS'] = {
        '3pt_exact_errs': res_3pt,
        'soft_3to2_lin_rel_err': fstr(soft_32_lin, 5),
        'soft_3to2_exp_rel_err': fstr(soft_32_exp, 5),
        'BGJPS_match': bgjps_res,
    }

    # --- 4. Exact 5pt S_5 symmetry (2 kinematic points) & 5pt diffeomorphism Ward identity ---
    print('[4] 5pt S_5 permutation symmetry & 5pt diffeomorphism Ward identity...')
    s5_res = {}
    for hset in [(1, 1, 1, 1, 1), (1, 1, 1, 1, -1), (1, 1, 1, -1, -1)]:
        ets = {i: make_tt_pol(ks5[i], hset[i - 1])[1] for i in range(1, 6)}
        m1, _ = correlator_from_fg(ks5, ets, 4, enforce_const=True)
        perm = [5, 2, 3, 4, 1]
        m2, _ = correlator_from_fg({i + 1: ks5[perm[i]] for i in range(5)}, {i + 1: ets[perm[i]] for i in range(5)}, 4, enforce_const=True)
        err = abs(m1 - m2)
        assert err < mp.mpf('1e-90')
        s5_res[str(hset)] = {'M5': fstr(m1, 14), '|M5 - M5(1<->5)|': fstr(err, 5)}

    # 5pt Ward identity: nabla_{(0)}^mu T_{mu nu} = 0 at O(eps_1 eps_2 eps_3 eps_4)
    items = [1, 2, 3, 4]
    I3m = [[mp.mpc(1 if i == j else 0) for j in range(3)] for i in range(3)]
    def sd_add(A, B, c=1):
        res = dict(A)
        for w, v in B.items():
            if w in res:
                res[w] = matadd(res[w], [[c * x for x in r] for r in v]) if isinstance(v, list) else res[w] + c * v
            else:
                res[w] = [[c * x for x in r] for r in v] if isinstance(v, list) else c * v
        return res
    def sd_mul(A, B):
        res = {}
        for w1, M1 in A.items():
            for w2, M2 in B.items():
                if len(w1) + len(w2) > 4 or (set(w1) & set(w2)):
                    continue
                w = tuple(sorted(w1 + w2))
                P = matmul(M1, M2)
                res[w] = matadd(res[w], P) if w in res else P
        return res
    h0 = {(i,): ets5[i] for i in items}
    ginv0 = {(): I3m}
    trlog = {}
    cur = h0
    for p in range(1, 5):
        if p > 1:
            cur = sd_mul(cur, h0)
        ginv0 = sd_add(ginv0, cur, (-1) ** p)
        for w, M in cur.items():
            trlog[w] = trlog.get(w, mp.mpc(0)) + (mp.mpf((-1) ** (p - 1)) / p) * tr3(M)
    sqrtg = {(): mp.mpc(1)}
    for sz in range(1, 5):
        for w in combinations(items, sz):
            val = mp.mpc(0)
            for mask in range(1, 1 << sz):
                w1 = tuple(w[i] for i in range(sz) if (mask >> i) & 1)
                w2 = tuple(w[i] for i in range(sz) if not ((mask >> i) & 1))
                val += len(w1) * mp.mpf('0.5') * trlog.get(w1, 0) * sqrtg[w2]
            sqrtg[w] = val / sz
    g3_d = {w: sol5.extract_g3(w) for sz in range(1, 5) for w in combinations(items, sz)}
    # Need g3 for full word (1,2,3,4) too:
    g3_d[(1, 2, 3, 4)] = [[hw5[i][j].coeff_z(3, sol5.E_map) for j in range(3)] for i in range(3)]
    ig3 = sd_mul(ginv0, g3_d)
    T = {}
    for w1, s in sqrtg.items():
        for w2, M in ig3.items():
            if len(w1) + len(w2) > 4 or (set(w1) & set(w2)):
                continue
            w = tuple(sorted(w1 + w2))
            SM = [[s * x for x in r] for r in M]
            T[w] = matadd(T[w], SM) if w in T else SM
    Tup = sd_mul(T, ginv0)
    W4 = (1, 2, 3, 4)
    kW = [sum(ks5[i][a] for i in W4) for a in range(3)]
    ward_asym = max(abs(Tup[W4][i][j] - Tup[W4][j][i]) for i in range(3) for j in range(3))
    ward_res = []
    for nu in range(3):
        div = sum(mp.mpc(0, 1) * kW[mu] * T[W4][mu][nu] for mu in range(3))
        conn = sum(
            mp.mpf('0.5') * mp.mpc(0, 1) * ks5[i][nu] * sum(ets5[i][mu][q] * Tup[tuple(x for x in items if x != i)][mu][q] for mu in range(3) for q in range(3))
            for i in items
        )
        assert abs(div - conn) < mp.mpf('1e-90')
        ward_res.append({'nu': nu, '|div_T|': fstr(abs(div), 8), '|div_T-Gamma_T|': fstr(abs(div - conn), 5)})
    out['tests']['5pt_S5_and_Ward'] = {'S5_symmetry': s5_res, 'ward_asym': fstr(ward_asym, 5), 'ward_components': ward_res}

    # --- 5. Independent 4D ADM Witten diagrams (N = 3, 4, 5) ---
    print('[5] Independent 4D ADM Witten diagrams (N = 3, 4, 5; explicit G_3, gamma^(1..2) only)...')
    mp.mp.dps = 80
    fgp.ZERO_TOL = mp.mpf('1e-65')
    witten_res = []
    configs = [
        (3, [(1, 1, 1), (1, 1, -1), (1, -1, -1)]),
        (4, [(1, 1, 1, 1), (1, 1, 1, -1), (1, 1, -1, -1), (1, -1, 1, -1)]),
        (5, [(1, 1, 1, 1, 1)] if args.fast else [(1, 1, 1, 1, 1), (1, 1, 1, 1, -1), (1, 1, 1, -1, -1)]),
    ]
    for N, hsets in configs:
        ks_n = {1: k1, 2: k2, 3: k3, 4: k4}
        ks_n = {i: ks_n[i] for i in range(1, N)}
        ks_n[N] = [-sum(ks_n[i][a] for i in range(1, N)) for a in range(3)]
        for hset in hsets:
            t0 = time.time()
            ets_n = {i: make_tt_pol(ks_n[i], hset[i - 1])[1] for i in range(1, N + 1)}
            sw, uv1, uvlog = adm_witten_order_N(ks_n, ets_n, N)
            mfg, _ = correlator_from_fg(ks_n, ets_n, N - 1, enforce_const=True)
            err = abs(sw + mp.mpf('1.5') * mfg)
            assert err < mp.mpf('1e-70') and uv1 < mp.mpf('1e-70') and uvlog < mp.mpf('1e-70')
            witten_res.append({
                'N': N, 'hels': list(hset),
                'S_Witten/M_FG': fstr(sw / mfg, 20),
                '|S_Witten+1.5*M_FG|': fstr(err, 5),
                '|1/eps|': fstr(uv1, 5), '|log_eps|': fstr(uvlog, 5),
                'seconds': round(time.time() - t0, 1),
            })
            print(f'   N={N} {hset}: err={fstr(err, 4)} ({time.time() - t0:.1f}s)')
    mp.mp.dps = 100
    fgp.ZERO_TOL = mp.mpf('1e-80')
    out['tests']['witten_diagrams'] = witten_res

    # --- 6. Flat-space leading-pole KLT theorem (3pt, 4pt, 5pt, and 5pt merged partitions!) ---
    print('[6] Leading-pole KLT theorem (3pt, 4pt, 5pt, and merged 5pt partitions)...')
    klt_res = {}
    k12n, w12n, k3n, w3n, k4n, w4n = make_3_null()
    es3 = {1: make_tt_pol(k12n, 1)[0], 2: make_tt_pol(k3n, 1)[0], 3: make_tt_pol(k4n, 1)[0]}
    ts3 = {1: make_tt_pol(k12n, 1)[1], 2: make_tt_pol(k3n, 1)[1], 3: make_tt_pol(k4n, 1)[1]}
    r3 = flat_space_residue_from_fg({1: k12n, 2: k3n, 3: k4n}, {1: w12n, 2: w3n, 3: w4n}, ts3, 2)
    A3_n = dot3(es3[1], es3[2]) * dot3(es3[3], k12n) + dot3(es3[2], es3[3]) * dot3(es3[1], k3n) + dot3(es3[3], es3[1]) * dot3(es3[2], k4n)
    assert abs(r3 / (w12n * w3n * w4n * A3_n ** 2) - 1) < mp.mpf('1e-90')
    klt_res['3pt_(+++)'] = fstr(r3 / (w12n * w3n * w4n * A3_n ** 2), 20)

    K4 = make_null_momenta(4)
    ks4f = {i: K4[i][:3] for i in range(1, 5)}
    ws4f = {i: K4[i][3] / mp.mpc(0, 1) for i in range(1, 5)}
    for hset in [(1, 1, 1, 1), (1, -1, 1, -1)]:
        E4f = {i: make_tt_pol(ks4f[i], hset[i - 1])[0] + [mp.mpc(0)] for i in range(1, 5)}
        ts4f = {i: make_tt_pol(ks4f[i], hset[i - 1])[1] for i in range(1, 5)}
        r4 = flat_space_residue_from_fg(ks4f, ws4f, ts4f, 3)
        mk4 = klt_4pt(K4, E4f)
        rat4 = r4 / (mp.fprod(ws4f.values()) * mk4)
        assert abs(rat4 + mp.mpf(1) / 8) < mp.mpf('1e-90')
        klt_res[f'4pt_{hset}'] = fstr(rat4, 20)
    # Direct on-shell M_4^exp * E_T^3 -> -1/24
    q_s = [mp.mpf('0.3'), mp.mpf('0.5'), mp.mpf('-0.7')]
    w_match = lambda kv, w0: (-mp.sqrt(dot3(kv, kv)) if abs(mp.sqrt(dot3(kv, kv)) + w0) < abs(mp.sqrt(dot3(kv, kv)) - w0) else mp.sqrt(dot3(kv, kv)))
    d_on = mp.mpf('1e-14')
    ks4d = {1: [ks4f[1][a] + d_on * q_s[a] for a in range(3)], 2: ks4f[2], 3: ks4f[3], 4: [ks4f[4][a] - d_on * q_s[a] for a in range(3)]}
    ns4d = [w_match(ks4d[i], ws4f[i]) for i in range(1, 5)]
    evs4d = {i: make_tt_pol(ks4d[i], 1)[0] for i in range(1, 5)}
    E4f_p = {i: make_tt_pol(ks4f[i], 1)[0] + [mp.mpc(0)] for i in range(1, 5)}
    m4_et3_rat = (mp.mpf(4) / 3 * bgjps(ks4d, evs4d, ns_override=ns4d) * sum(ns4d) ** 3) / (mp.fprod(ws4f.values()) * klt_4pt(K4, E4f_p))
    assert abs(m4_et3_rat + mp.mpf(1) / 24) < mp.mpf('1e-12')
    klt_res['4pt_direct_ET3_over_prodw_klt'] = fstr(m4_et3_rat, 16)

    K5 = make_null_momenta(5)
    ks5f = {i: K5[i][:3] for i in range(1, 6)}
    ws5f = {i: K5[i][3] / mp.mpc(0, 1) for i in range(1, 6)}
    h5_t = (1, -1, 1, -1, 1)
    E5f = {i: make_tt_pol(ks5f[i], h5_t[i - 1])[0] + [mp.mpc(0)] for i in range(1, 6)}
    ts5f = {i: make_tt_pol(ks5f[i], h5_t[i - 1])[1] for i in range(1, 6)}
    r5 = flat_space_residue_from_fg(ks5f, ws5f, ts5f, 4)
    mk5 = klt_5pt(K5, E5f)
    rat5 = r5 / (mp.fprod(ws5f.values()) * mk5)
    assert abs(rat5 - mp.mpf(3) / 32) < mp.mpf('1e-90')
    klt_res['5pt_(1,-1,1,-1,1)'] = fstr(rat5, 20)
    # Direct on-shell M_5 * E_T^4 -> +1/32
    d5 = mp.mpf('1e-12')
    ks5d = {1: [ks5f[1][a] + d5 * q_s[a] for a in range(3)], 2: ks5f[2], 3: ks5f[3], 4: ks5f[4], 5: [ks5f[5][a] - d5 * q_s[a] for a in range(3)]}
    ws5d = {i: w_match(ks5d[i], ws5f[i]) for i in range(1, 6)}
    ts5d = {i: make_tt_pol(ks5d[i], h5_t[i - 1])[1] for i in range(1, 6)}
    em5d = {(i,): ws5d[i] for i in range(1, 6)}
    for sz in range(2, 5):
        for w in combinations(range(1, 5), sz):
            em5d[w] = ws5d[5] if sz == 4 else mp.sqrt(dot3([sum(ks5d[i][a] for i in w) for a in range(3)], [sum(ks5d[i][a] for i in w) for a in range(3)]))
    m5d, _ = correlator_from_fg(ks5d, ts5d, 4, e_map_override=em5d, enforce_const=True)
    m5_et4_rat = (m5d * sum(ws5d.values()) ** 4) / (mp.fprod(ws5f.values()) * mk5)
    assert abs(m5_et4_rat - mp.mpf(1) / 32) < mp.mpf('1e-10')
    klt_res['5pt_direct_ET4_over_prodw_klt'] = fstr(m5_et4_rat, 16)

    # 5pt merged partial-energy leading poles: (12,3,4|5), (12,34|5), (123,4|5)
    k1m = [mp.mpc('0.7'), mp.mpc('-0.3'), mp.mpc('0.5')]
    sol_m4 = FGSolver({1: k1m, 2: [K4[1][a] - k1m[a] for a in range(3)], 3: K4[2][:3], 4: K4[3][:3], 5: K4[4][:3]},
                      {1: make_tt_pol(k1m, 1)[1], 2: make_tt_pol([K4[1][a] - k1m[a] for a in range(3)], -1)[1],
                       3: make_tt_pol(K4[2][:3], 1)[1], 4: make_tt_pol(K4[3][:3], -1)[1], 5: make_tt_pol(K4[4][:3], 1)[1]},
                      enforce_constant_dirichlet=True)
    sol_m4.k_vec[(1, 2)] = K4[1][:3]
    sol_m4.E_map[(1, 2)] = ws4f[1]
    sol_m4.solve_order_1(1)
    sol_m4.solve_order_1(2)
    sol_m4.solve_word((1, 2), need_full_h=False)
    eps12_m4 = [[sol_m4.h[(1, 2)][i][j].clean().terms.get(((1, 2),), [mp.mpc(0)])[0] for j in range(3)] for i in range(3)]
    e12p, t12p = make_tt_pol(K4[1][:3], 1)
    e12m, t12m = make_tt_pol(K4[1][:3], -1)
    cp, cm = tr3(matmul(eps12_m4, t12m)) / 4, tr3(matmul(eps12_m4, t12p)) / 4
    res_m4 = flat_space_residue_from_fg({1: K4[1][:3], 2: K4[2][:3], 3: K4[3][:3], 4: K4[4][:3]},
                                        ws4f, {1: eps12_m4, 2: sol_m4.pols[3], 3: sol_m4.pols[4], 4: sol_m4.pols[5]}, 3)
    ev3m, ev4m, ev5m = make_tt_pol(K4[2][:3], 1)[0], make_tt_pol(K4[3][:3], -1)[0], make_tt_pol(K4[4][:3], 1)[0]
    mk_m4 = cp * klt_4pt(K4, {1: e12p + [0], 2: ev3m + [0], 3: ev4m + [0], 4: ev5m + [0]}) + cm * klt_4pt(K4, {1: e12m + [0], 2: ev3m + [0], 3: ev4m + [0], 4: ev5m + [0]})
    rat_m4 = res_m4 / (mp.fprod(ws4f.values()) * mk_m4)
    assert abs(rat_m4 + mp.mpf(1) / 8) < mp.mpf('1e-90')
    klt_res['5pt_merged_(12,3,4|5)'] = fstr(rat_m4, 20)

    k3m = [mp.mpc('-0.4'), mp.mpc('0.8'), mp.mpc('-0.2')]
    ks_m3 = {1: k1m, 2: [k12n[a] - k1m[a] for a in range(3)], 3: k3m, 4: [k3n[a] - k3m[a] for a in range(3)], 5: k4n}
    sol_m3 = FGSolver(ks_m3, {i: make_tt_pol(ks_m3[i], 1 if i % 2 else -1)[1] for i in range(1, 6)}, enforce_constant_dirichlet=True)
    for w, val in [((1, 2), w12n), ((3, 4), w3n), ((5,), w4n)]:
        sol_m3.k_vec[w] = [sum(ks_m3[i][a] for i in w) for a in range(3)]
        sol_m3.E_map[w] = val
    for i in [1, 2, 3, 4]:
        sol_m3.solve_order_1(i)
    sol_m3.solve_word((1, 2), need_full_h=False)
    sol_m3.solve_word((3, 4), need_full_h=False)
    e12 = [[sol_m3.h[(1, 2)][i][j].clean().terms.get(((1, 2),), [mp.mpc(0)])[0] for j in range(3)] for i in range(3)]
    e34 = [[sol_m3.h[(3, 4)][i][j].clean().terms.get(((3, 4),), [mp.mpc(0)])[0] for j in range(3)] for i in range(3)]
    rat_1234 = flat_space_residue_from_fg({1: k12n, 2: k3n, 3: k4n}, {1: w12n, 2: w3n, 3: w4n}, {1: e12, 2: e34, 3: sol_m3.pols[5]}, 2) / (w12n * w3n * w4n * M3_flat_tensors(k12n, e12, k3n, e34, k4n, sol_m3.pols[5]))
    assert abs(rat_1234 - 1) < mp.mpf('1e-90')
    klt_res['5pt_merged_(12,34|5)'] = fstr(rat_1234, 20)

    k2m = [mp.mpc('-0.2'), mp.mpc('0.9'), mp.mpc('-0.4')]
    ks_m3b = {1: k1m, 2: k2m, 3: [k12n[a] - k1m[a] - k2m[a] for a in range(3)], 4: k3n, 5: k4n}
    sol_m3b = FGSolver(ks_m3b, {i: make_tt_pol(ks_m3b[i], 1)[1] for i in range(1, 6)}, enforce_constant_dirichlet=True)
    for w, val in [((1, 2, 3), w12n), ((4,), w3n), ((5,), w4n)]:
        sol_m3b.k_vec[w] = [sum(ks_m3b[i][a] for i in w) for a in range(3)]
        sol_m3b.E_map[w] = val
    for i in [1, 2, 3]:
        sol_m3b.solve_order_1(i)
    for w in [(1, 2), (1, 3), (2, 3)]:
        sol_m3b.solve_word(w, need_full_h=True)
    sol_m3b.solve_word((1, 2, 3), need_full_h=False)
    e123 = [[sol_m3b.h[(1, 2, 3)][i][j].clean().terms.get(((1, 2, 3),), [mp.mpc(0)])[0] for j in range(3)] for i in range(3)]
    rat_1234b = flat_space_residue_from_fg({1: k12n, 2: k3n, 3: k4n}, {1: w12n, 2: w3n, 3: w4n}, {1: e123, 2: sol_m3b.pols[4], 3: sol_m3b.pols[5]}, 2) / (w12n * w3n * w4n * M3_flat_tensors(k12n, e123, k3n, sol_m3b.pols[4], k4n, sol_m3b.pols[5]))
    assert abs(rat_1234b - 1) < mp.mpf('1e-90')
    klt_res['5pt_merged_(123,4|5)'] = fstr(rat_1234b, 20)
    out['tests']['klt_leading_poles'] = klt_res

    # --- 7. Double-copy obstructions from arXiv:2606.23776 ---
    print('[7] Double-copy tests & 4 obstructions from arXiv:2606.23776...')
    # (7a) Dilaton trace: E_R^{-2} true kinematics (vanishes) vs generic E_T != 0 (O(1) error!)
    k1_d = [mp.mpc('0.7'), mp.mpc('-0.3'), mp.mpc('0.5')]
    k2_d = [k12n[a] - k1_d[a] for a in range(3)]
    ks_d = {1: k1_d, 2: k2_d, 3: k3n, 4: k4n}
    w1_d, w2_d = mp.sqrt(dot3(k1_d, k1_d)), mp.sqrt(dot3(k2_d, k2_d))
    S12_d = w12n ** 2 - (w1_d + w2_d) ** 2
    k12_2 = dot3(k12n, k12n)
    Pi12 = [[(mp.mpc(1 if a == b else 0) - k12n[a] * k12n[b] / k12_2) for b in range(3)] for a in range(3)]
    td_ = mp.sqrt(dot3([k1_d[a] + k3n[a] for a in range(3)], [k1_d[a] + k3n[a] for a in range(3)]))
    ud_ = mp.sqrt(dot3([k1_d[a] + k4n[a] for a in range(3)], [k1_d[a] + k4n[a] for a in range(3)]))
    er2_check = {}
    for hset in [(1, 1, 1, 1), (1, 1, 1, -1), (1, -1, 1, -1)]:
        evs = {i: make_tt_pol(ks_d[i], hset[i - 1])[0] for i in range(1, 5)}
        rr = mp.mpf('1e-4')
        eg_er2 = sum(
            bgjps(ks_d, evs, ns_override=[w1_d, w2_d, w3n, w4n], stu_override=(w12n + rr * mp.exp(2 * mp.pi * mp.mpc(0, 1) * j / 16), td_, ud_))
            * (rr * mp.exp(2 * mp.pi * mp.mpc(0, 1) * j / 16)) ** 2 for j in range(16)
        ) / 16
        V12 = [dot3(evs[1], evs[2]) * (k1_d[m] - k2_d[m]) + 2 * dot3(k2_d, evs[1]) * evs[2][m] - 2 * dot3(k1_d, evs[2]) * evs[1][m] for m in range(3)]
        V34 = [dot3(evs[3], evs[4]) * (k3n[m] - k4n[m]) + 2 * dot3(k4n, evs[3]) * evs[4][m] - 2 * dot3(k3n, evs[4]) * evs[3][m] for m in range(3)]
        V12P, V34P = apply_mat(Pi12, V12), apply_mat(Pi12, V34)
        fac = (1 / S12_d - 2 * w1_d * w2_d / S12_d ** 2) * w12n * w3n * w4n
        tt_pred = -mp.mpf(1) / 64 * fac * (dot3(V12P, V34P) ** 2 - mp.mpf('0.5') * dot3(V12P, V12P) * dot3(V34P, V34P))
        er2_check[str(hset)] = {'|eg/tt-1|': fstr(abs(eg_er2 / tt_pred - 1), 5), '|V34P^2|': fstr(abs(dot3(V34P, V34P)), 5)}
    # Generic E_T != 0 dilaton ratios
    k12g = [ks4[1][a] + ks4[2][a] for a in range(3)]
    k12g2 = dot3(k12g, k12g)
    Pi12g = [[(mp.mpc(1 if a == b else 0) - k12g[a] * k12g[b] / k12g2) for b in range(3)] for a in range(3)]
    dil_generic = {}
    for hset in [(1, 1, 1, 1), (1, 1, 1, -1), (1, 1, -1, -1), (1, -1, 1, -1)]:
        evs = {i: make_tt_pol(ks4[i], hset[i - 1])[0] for i in range(1, 5)}
        V12 = [dot3(evs[1], evs[2]) * (ks4[1][m] - ks4[2][m]) + 2 * dot3(ks4[2], evs[1]) * evs[2][m] - 2 * dot3(ks4[1], evs[2]) * evs[1][m] for m in range(3)]
        V34 = [dot3(evs[3], evs[4]) * (ks4[3][m] - ks4[4][m]) + 2 * dot3(ks4[4], evs[3]) * evs[4][m] - 2 * dot3(ks4[3], evs[4]) * evs[3][m] for m in range(3)]
        V12P, V34P = apply_mat(Pi12g, V12), apply_mat(Pi12g, V34)
        dil = -mp.mpf('0.5') * dot3(V12P, V12P) * dot3(V34P, V34P)
        tt = dot3(V12P, V34P) ** 2 + dil
        dil_generic[str(hset)] = {'|V12P^2|': fstr(abs(dot3(V12P, V12P)), 6), '|V34P^2|': fstr(abs(dot3(V34P, V34P)), 6), '|dil|/|tt|': fstr(abs(dil / tt), 6)}

    # (7b) BCJ Jacobi & KLT S_4 breaking without energy conservation
    def S_ab(K, a, b):
        return dot4([K[a][m] + K[b][m] for m in range(4)], [K[a][m] + K[b][m] for m in range(4)])
    def V_4d(K, E, a, b):
        ea, eb, ka, kb = E[a], E[b], K[a], K[b]
        return [dot4(ea, eb) * (ka[m] - kb[m]) + 2 * dot4(kb, ea) * eb[m] - 2 * dot4(ka, eb) * ea[m] for m in range(4)]
    def bcj_triple(K, E):
        e1, e2, e3, e4 = E[1], E[2], E[3], E[4]
        ns_ = dot4(V_4d(K, E, 1, 2), V_4d(K, E, 3, 4)) + S_ab(K, 1, 2) * (dot4(e1, e3) * dot4(e2, e4) - dot4(e1, e4) * dot4(e2, e3))
        nt_ = dot4(V_4d(K, E, 2, 3), V_4d(K, E, 1, 4)) + S_ab(K, 2, 3) * (dot4(e2, e1) * dot4(e3, e4) - dot4(e2, e4) * dot4(e3, e1))
        nu_ = dot4(V_4d(K, E, 3, 1), V_4d(K, E, 2, 4)) + S_ab(K, 3, 1) * (dot4(e3, e2) * dot4(e1, e4) - dot4(e3, e4) * dot4(e1, e2))
        return ns_, nt_, nu_
    Ef_1 = {i: make_tt_pol(ks4f[i], 1)[0] + [mp.mpc(0)] for i in range(1, 5)}
    nsf, ntf, nuf = bcj_triple(K4, Ef_1)
    assert abs(nsf + ntf + nuf) < mp.mpf('1e-90')
    ns4_a = {i: mp.sqrt(dot3(ks4[i], ks4[i])) for i in range(1, 5)}
    K4_ads = {i: list(ks4[i]) + [mp.mpc(0, 1) * ns4_a[i]] for i in range(1, 5)}
    jac_ads = {}
    for hset in [(1, 1, 1, 1), (1, 1, -1, -1), (1, -1, 1, -1)]:
        Ea = {i: make_tt_pol(ks4[i], hset[i - 1])[0] + [mp.mpc(0)] for i in range(1, 5)}
        sa, ta, ua = bcj_triple(K4_ads, Ea)
        jac_ads[str(hset)] = fstr(abs(sa + ta + ua), 8)
    Ea_p = {i: make_tt_pol(ks4[i], 1)[0] + [mp.mpc(0)] for i in range(1, 5)}
    klt12 = S_ab(K4_ads, 1, 2) * ym_bg_amp(K4_ads, Ea_p, [1, 2, 3, 4]) * ym_bg_amp(K4_ads, Ea_p, [1, 2, 4, 3])
    klt13 = S_ab(K4_ads, 1, 3) * ym_bg_amp(K4_ads, Ea_p, [1, 3, 2, 4]) * ym_bg_amp(K4_ads, Ea_p, [1, 3, 4, 2])
    klt14 = S_ab(K4_ads, 1, 4) * ym_bg_amp(K4_ads, Ea_p, [1, 4, 2, 3]) * ym_bg_amp(K4_ads, Ea_p, [1, 4, 3, 2])

    # (7c) Helicity-dependent E_T^{-2}/E_T^{-3} and E_T^{-1}/E_T^{-3} Laurent ratios on MHV (1,1,1,1) vs (1,-1,1,-1)
    s_f = mp.sqrt(dot3([ks4f[1][a] + ks4f[2][a] for a in range(3)], [ks4f[1][a] + ks4f[2][a] for a in range(3)]))
    t_f = mp.sqrt(dot3([ks4f[1][a] + ks4f[3][a] for a in range(3)], [ks4f[1][a] + ks4f[3][a] for a in range(3)]))
    u_f = mp.sqrt(dot3([ks4f[1][a] + ks4f[4][a] for a in range(3)], [ks4f[1][a] + ks4f[4][a] for a in range(3)]))
    laurent = {}
    for hset in [(1, 1, 1, 1), (1, -1, 1, -1)]:
        evs = {i: make_tt_pol(ks4f[i], hset[i - 1])[0] for i in range(1, 5)}
        rr = mp.mpf('1e-3')
        fvals = [(rr * mp.exp(2 * mp.pi * mp.mpc(0, 1) * j / 16),
                  bgjps(ks4f, evs, ns_override=[ws4f[1], ws4f[2], ws4f[3], ws4f[4] + rr * mp.exp(2 * mp.pi * mp.mpc(0, 1) * j / 16)], stu_override=(s_f, t_f, u_f)))
                 for j in range(16)]
        c3 = sum(fv * ep ** 3 for ep, fv in fvals) / 16
        c2 = sum(fv * ep ** 2 for ep, fv in fvals) / 16
        c1 = sum(fv * ep for ep, fv in fvals) / 16
        laurent[str(hset)] = {'c-2/c-3': fstr(c2 / c3, 12), 'c-1/c-3': fstr(c1 / c3, 12)}

    # (7d) Exact cancellation c4/c3 = S/(6E) + O(S^2) in e5:Smn[((1,),(2,))] on true on-shell E_{1,2,5}->0
    k1p = [mp.mpc(1), mp.mpc(2), mp.mpc(2)]
    k2p = [mp.mpc(2), mp.mpc(1), mp.mpc(-2)]
    k5p = [mp.mpc(4), mp.mpc(4), mp.mpc(2)]
    k3p = [mp.mpf('1.3'), mp.mpf('-0.7'), mp.mpf('0.5')]
    ep9 = mp.mpf('1e-9')
    k5pe = [(1 + ep9) * k5p[a] for a in range(3)]
    k4pe = [-(k1p[a] + k2p[a] + k5pe[a] + k3p[a]) for a in range(3)]
    ksp = {1: k1p, 2: k2p, 3: k3p, 4: k4pe, 5: k5pe}
    etsp = {i: make_tt_pol(ksp[i], 1 if i <= 3 else -1)[1] for i in range(1, 6)}
    solp = FGSolver(ksp, etsp, enforce_constant_dirichlet=True)
    for w, val in [((1,), mp.mpc(3)), ((2,), mp.mpc(3)), ((3,), mp.sqrt(dot3(k3p, k3p))), ((4,), mp.sqrt(dot3(k4pe, k4pe))), ((5,), -6 * (1 + ep9)), ((1, 2, 3, 4), -6 * (1 + ep9))]:
        solp.k_vec[w] = [sum(ksp[i][a] for i in w) for a in range(3)]
        solp.E_map[w] = val
    for i in [1, 2, 3, 4]:
        solp.solve_order_1(i)
    for w in [(1, 2), (1, 3), (1, 4), (2, 3), (2, 4), (3, 4), (1, 2, 3), (1, 2, 4), (1, 3, 4), (2, 3, 4)]:
        solp.solve_word(w, need_full_h=True)
    _, _, Smnp, _ = solp.sources_for_word((1, 2, 3, 4))
    cs_p = [sum(etsp[5][a][b] * Smnp[b][a].clean().terms.get(((1,), (2,)), [])[r] for a in range(3) for b in range(3) if len(Smnp[b][a].clean().terms.get(((1,), (2,)), [])) > r) for r in range(5)]
    Sp = (-6 * (1 + ep9)) ** 2 - mp.mpc(36)
    c4_c3_err = abs(cs_p[4] / cs_p[3] - Sp / 36)
    assert c4_c3_err < mp.mpf('1e-16')

    out['tests']['double_copy_obstructions'] = {
        'ER2_on_shell_pure_TT': er2_check,
        'dilaton_generic_ET_nonzero': dil_generic,
        'flat_jacobi_residual': fstr(abs(nsf + ntf + nuf), 5),
        'ads_ET': fstr(sum(ns4_a.values()), 8),
        'ads_jacobi_violation': jac_ads,
        'ads_S12_S23_S31_sum': fstr(S_ab(K4_ads, 1, 2) + S_ab(K4_ads, 2, 3) + S_ab(K4_ads, 3, 1), 10),
        'ads_klt_S4_breaking': {
            '|klt12|': fstr(abs(klt12), 8),
            '|klt12-klt13|/|klt12|': fstr(abs(klt12 - klt13) / abs(klt12), 6),
            '|klt12-klt14|/|klt12|': fstr(abs(klt12 - klt14) / abs(klt12), 6),
        },
        'laurent_ratios_MHV': laurent,
        'proper_subset_c4_over_c3_minus_S_over_6E': fstr(c4_c3_err, 5),
    }

    # --- 8. Exact I_{2,2}^{BGJPS} == I_{2,2}^{Mei} == I_ER & 2-pt exponential merged mode ---
    print('[8] Exact I_{2,2} identity & 2-particle TT merged mode...')
    a1, a2, a3, a4, sv = mp.mpf('1.3'), mp.mpf('1.7'), mp.mpf('0.9'), mp.mpf('1.1'), mp.mpf('2.2')
    E = a1 + a2 + a3 + a4
    E12, E34 = a1 + a2, a3 + a4
    EL, ER = E12 + sv, E34 + sv
    S12 = sv ** 2 - E12 ** 2
    I3_s = lambda x, y, z: -(x + y + z) + (x * y + y * z + z * x) / (x + y + z) + x * y * z / (x + y + z) ** 2
    I_ER = (1 / S12 - 2 * a1 * a2 / S12 ** 2) * (I3_s(E12, a3, a4) - I3_s(sv, a3, a4)) + (a1 * a2 / S12) * (1 / E + E34 / E ** 2 + 2 * a3 * a4 / E ** 3)
    I_Mei = (1 / E + a1 * a2 / (E ** 2 * EL) + a3 * a4 / (E ** 2 * ER) + 2 * a1 * a2 * a3 * a4 * sv / (E ** 2 * EL ** 2 * ER ** 2)
             + a3 * a4 * sv / (E * EL * ER ** 2) + a1 * a2 * sv / (E * EL ** 2 * ER) + 2 * a1 * a2 * a3 * a4 / (E ** 3 * EL * ER)
             - (a1 * a2 + a3 * a4) * sv / (E ** 2 * EL * ER) - sv ** 2 / (E * EL * ER))
    assert abs(I_ER - I_Mei) < mp.mpf('1e-95')
    # Check 2-particle exponential TT merged mode coefficients a0, a2:
    sol2 = FGSolver(ks4, {i: make_tt_pol(ks4[i], 1 if i <= 2 else -1)[1] for i in range(1, 5)}, enforce_constant_dirichlet=True)
    sol2.solve_order_1(1)
    sol2.solve_order_1(2)
    hTT12, _, _ = sol2.solve_word((1, 2), need_full_h=False)
    k12v, k12n = sol2.get_k((1, 2))
    k12h = [k12v[a] / k12n for a in range(3)]
    Pi12_m = [[(mp.mpc(1 if a == b else 0) - k12h[a] * k12h[b]) for b in range(3)] for a in range(3)]
    n1_, n2_ = sol2.E_map[(1,)], sol2.E_map[(2,)]
    E12_ = n1_ + n2_
    S12_ = k12n ** 2 - E12_ ** 2
    ep12, tp12 = make_tt_pol(k12v, 1)
    ev1_, ev2_ = make_tt_pol(ks4[1], 1)[0], make_tt_pol(ks4[2], 1)[0]
    A3_12p = dot3(ev1_, ev2_) * dot3(ep12, ks4[1]) + dot3(ev2_, ep12) * dot3(ev1_, ks4[2]) + dot3(ep12, ev1_) * dot3(ev2_, [-k12v[a] for a in range(3)])
    ee_12p = tr3(matmul(tp12, matmul(sol2.pols[1], sol2.pols[2])))
    c_e = [sum(tp12[a][b] * hTT12[b][a].clean().terms[((1,), (2,))][r] for a in range(3) for b in range(3) if len(hTT12[b][a].clean().terms[((1,), (2,))]) > r) for r in range(3)]
    # Linear metric h_{12}^{TT} has +ee_12p on b_0 and +k_1 k_2 ee_12p on b_2;
    # subtracting (1/2)(h_1 h_2 + h_2 h_1) = ee_12p*(b_0 + k_1 k_2 b_2) in gamma = exp(H) cancels ee_12p identically!
    pred_c0 = (1 / S12_ - 2 * n1_ * n2_ / S12_ ** 2) * A3_12p ** 2 + ee_12p
    pred_c2 = (n1_ * n2_ / S12_) * A3_12p ** 2 + n1_ * n2_ * ee_12p
    err_c0 = abs(c_e[0] - pred_c0)
    err_c2 = abs(c_e[2] - pred_c2)
    assert err_c0 < mp.mpf('1e-95') and err_c2 < mp.mpf('1e-95')
    # Check exact -1/4 prefactor in eps^{(1),exp}(12) = -(1/4)*(1/S12 - 2 k1 k2/S12^2)*S12^2 * P^{TT}[A^{(1)}(12) x A^{(1)}(12)]
    V12_m = [dot3(ev1_, ev2_) * (ks4[1][m] - ks4[2][m]) + 2 * dot3(ks4[2], ev1_) * ev2_[m] - 2 * dot3(ks4[1], ev2_) * ev1_[m] for m in range(3)]
    A12_m = [-V12_m[m] / S12_ for m in range(3)]
    AA_12 = [[A12_m[i] * A12_m[j] for j in range(3)] for i in range(3)]
    PAA = matmul(matmul(Pi12_m, AA_12), Pi12_m)
    trPAA = tr3(PAA)
    TT_AA = [[PAA[i][j] - mp.mpf('0.5') * Pi12_m[i][j] * trPAA for j in range(3)] for i in range(3)]
    eps12_exp = [[hTT12[i][j].clean().terms.get(((1, 2),), [0])[0] + mp.mpf('0.5') * sum(
        Pi12_m[i][r] * (sol2.pols[1][r][q] * sol2.pols[2][q][s] + sol2.pols[2][r][q] * sol2.pols[1][q][s]) * Pi12_m[s][j]
        for r in range(3) for q in range(3) for s in range(3)
    ) for j in range(3)] for i in range(3)]
    tr_e12_raw = sum(Pi12_m[r][s] * (sol2.pols[1][r][q] * sol2.pols[2][q][s] + sol2.pols[2][r][q] * sol2.pols[1][q][s])
                     for r in range(3) for q in range(3) for s in range(3))
    eps12_exp = [[eps12_exp[i][j] - mp.mpf('0.25') * Pi12_m[i][j] * tr_e12_raw for j in range(3)] for i in range(3)]
    eps12_pred = [[-mp.mpf('0.25') * (1 / S12_ - 2 * n1_ * n2_ / S12_ ** 2) * (S12_ ** 2) * TT_AA[i][j] for j in range(3)] for i in range(3)]
    eps12_pref_err = abs(tr3(matmul(tp12, eps12_exp)) / tr3(matmul(tp12, [[(1 / S12_ - 2 * n1_ * n2_ / S12_ ** 2) * (S12_ ** 2) * TT_AA[i][j] for j in range(3)] for i in range(3)])) + mp.mpf('0.25'))
    assert eps12_pref_err < mp.mpf('1e-95')
    out['tests']['I22_and_merged_12'] = {
        '|I_ER - I_Mei|': fstr(abs(I_ER - I_Mei), 5),
        'hTT12_c0_match': fstr(err_c0, 5),
        'hTT12_c2_match': fstr(err_c2, 5),
        'eps12_exp_over_S12_TT_AA_plus_quarter': fstr(eps12_pref_err, 5),
        'hTT12_c0_val': fstr(c_e[0], 10),
        'hTT12_c2_val': fstr(c_e[2], 10),
        'A3_12p_sq': fstr(A3_12p ** 2, 10),
        'ee_12p': fstr(ee_12p, 10),
        'S12': fstr(S12_, 10),
    }

    out['elapsed_seconds'] = round(time.time() - t_start, 2)
    out['fast_mode'] = args.fast
    res_path = os.path.join(SCRIPT_DIR, 'verification_results.json')
    with open(res_path, 'w', encoding='utf-8') as f:
        json.dump(out, f, indent=2)
    print(f'ALL CHECKS PASSED in {out["elapsed_seconds"]}s -> {res_path}')


if __name__ == '__main__':
    main()
