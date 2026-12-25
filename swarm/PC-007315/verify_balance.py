#!/usr/bin/env python3
"""Exact transition-matrix stationarity verification (pi @ P == pi) and detailed-balance check
for all 3-XORSAT updates (incl. non-reversible block_cl_ST and ichiki_ST) and Potts WSK/Kempe moves."""
import numpy as np

def check_xorsat_updates(T=0.30):
    beta = 1.0 / T
    clauses = [(0,1,2),(0,3,4),(1,3,5),(2,4,5),(0,4,5),(1,2,3)]
    J = [1, -1, 1, 1, -1, 1]
    N = 6
    ns = 1 << N
    def energy(state):
        s = [1 if (state >> i) & 1 else -1 for i in range(N)]
        return sum(1 for (a,b,c), ja in zip(clauses, J) if ja * s[a] * s[b] * s[c] < 0)
    E = np.array([energy(st) for st in range(ns)], dtype=float)
    pi = np.exp(-beta * E); pi /= pi.sum()

    def build_block_hb(subsets):
        P = np.zeros((ns, ns))
        for S in subsets:
            mask = sum(1 << v for v in S)
            for st in range(ns):
                base = st & ~mask
                group = [base | m for m in range(ns) if (m & ~mask) == 0]
                ws = np.exp(-beta * E[group]); ws /= ws.sum()
                for g, w in zip(group, ws):
                    P[st, g] += w / len(subsets)
        return P

    def build_block_st(subsets):
        # Exact 8-state Suwa-Todo cyclic allocation matching xorsat_sim.cpp::block_cl_ST
        P = np.zeros((ns, ns))
        for S in subsets:
            mask = sum(1 << v for v in S)
            for st in range(ns):
                base = st & ~mask
                # absolute index 0..7 ordered by bits of S
                group = []
                for c in range(8):
                    g = base
                    for r, v in enumerate(S):
                        if (c >> r) & 1: g |= (1 << v)
                    group.append(g)
                c_cur = sum(((st >> v) & 1) << r for r, v in enumerate(S))
                es = E[group]
                emin = es.min()
                ws = np.exp(-beta * (es - emin)); ws /= ws.sum()
                k0 = int(np.argmax(ws))
                u = [ws[(k0 + x) % 8] for x in range(8)]
                Sa = np.cumsum([0.0] + u)
                ac = (c_cur - k0) % 8
                lo = Sa[ac] + u[0]; hi = Sa[ac + 1] + u[0]
                for bd in range(8):
                    ov = 0.0
                    for sh in [0.0, 1.0]:
                        l2 = max(lo - sh, Sa[bd]); h2 = min(hi - sh, Sa[bd + 1])
                        if h2 > l2: ov += h2 - l2
                    dest = (k0 + bd) % 8
                    if ws[c_cur] > 0:
                        P[st, group[dest]] += (ov / ws[c_cur]) / len(subsets)
        return P

    def build_multi_glauber(subsets):
        P = np.zeros((ns, ns))
        for S in subsets:
            mask = sum(1 << v for v in S)
            for st in range(ns):
                nxt = st ^ mask
                acc = 1.0 / (1.0 + np.exp(beta * (E[nxt] - E[st])))
                P[st, nxt] += acc / len(subsets)
                P[st, st] += (1.0 - acc) / len(subsets)
        return P

    P_g = build_multi_glauber([[i] for i in range(N)])
    P_c2 = build_multi_glauber([[cl[(sk+1)%3], cl[(sk+2)%3]] for cl in clauses for sk in range(3)])
    P_c3 = build_multi_glauber([list(cl) for cl in clauses])
    P_b1 = build_block_hb([list(cl) for cl in clauses])
    P_bst = build_block_st([list(cl) for cl in clauses])
    var_cl = [[a for a, cl in enumerate(clauses) if v in cl] for v in range(N)]
    b2_sets = [sorted(set(clauses[var_cl[v][ia]]) | set(clauses[var_cl[v][ib]]))
               for v in range(N) for ia in range(len(var_cl[v])) for ib in range(len(var_cl[v])) if ia != ib]
    P_b2 = build_block_hb(b2_sets)

    # Test block_cl_ST at T=1.5 too (where non-reversibility is huge, O(1) db_err!)
    for name, P in [('glauber', P_g), ('clause2', P_c2), ('clause3', P_c3),
                    ('block_cl', P_b1), ('block_cl_ST', P_bst), ('block2cl', P_b2)]:
        print(f"XORSAT T={T:.2f} {name:12s}: row_err={np.max(np.abs(P.sum(1)-1)):.2e} "
              f"stat_err={np.max(np.abs(pi@P-pi)):.2e} db_err={np.max(np.abs(pi[:,None]*P-pi[None,:]*P.T)):.2e}")

    # Higher T check to confirm block_cl_ST genuinely breaks detailed balance!
    T2 = 1.50; b2 = 1.0 / T2
    pi2 = np.exp(-b2 * E); pi2 /= pi2.sum()
    P_bst2 = np.zeros((ns, ns))
    for S in [list(cl) for cl in clauses]:
        mask = sum(1 << v for v in S)
        for st in range(ns):
            base = st & ~mask
            group = [base | sum(((c >> r) & 1) << v for r, v in enumerate(S)) for c in range(8)]
            c_cur = sum(((st >> v) & 1) << r for r, v in enumerate(S))
            es = E[group]; ws = np.exp(-b2 * (es - es.min())); ws /= ws.sum()
            k0 = int(np.argmax(ws)); u = [ws[(k0+x)%8] for x in range(8)]; Sa = np.cumsum([0.0]+u)
            ac = (c_cur - k0) % 8; lo = Sa[ac] + u[0]; hi = Sa[ac+1] + u[0]
            for bd in range(8):
                ov = sum(max(0.0, min(hi-sh, Sa[bd+1]) - max(lo-sh, Sa[bd])) for sh in (0.0, 1.0))
                P_bst2[st, group[(k0+bd)%8]] += (ov / ws[c_cur]) / len(clauses)
    print(f"XORSAT T={T2:.2f} {'block_cl_ST':12s}: row_err={np.max(np.abs(P_bst2.sum(1)-1)):.2e} "
          f"stat_err={np.max(np.abs(pi2@P_bst2-pi2)):.2e} db_err={np.max(np.abs(pi2[:,None]*P_bst2-pi2[None,:]*P_bst2.T)):.2e} (non-reversible!)")

    # 2-copy Ichiki-Ohzeki Suwa-Todo at T=1.50 (confirm non-reversible + exact product Boltzmann!)
    N2 = 3; cl1 = [(0,1,2)]; J1 = [1]; J2 = [-1]; ns1 = 1 << N2; nsj = ns1 * ns1
    E1 = np.array([1.0 if J1[0]*((1 if (s>>0)&1 else -1)*(1 if (s>>1)&1 else -1)*(1 if (s>>2)&1 else -1))<0 else 0.0 for s in range(ns1)])
    E2 = np.array([1.0 if J2[0]*((1 if (s>>0)&1 else -1)*(1 if (s>>1)&1 else -1)*(1 if (s>>2)&1 else -1))<0 else 0.0 for s in range(ns1)])
    pij = np.array([np.exp(-b2*(E1[a]+E2[b])) for a in range(ns1) for b in range(ns1)]); pij /= pij.sum()
    P_io = np.zeros((nsj, nsj))
    for i in range(N2):
        for a in range(ns1):
            for b in range(ns1):
                st = a*ns1 + b
                abs_s1=[1,1,-1,-1]; abs_s2=[1,-1,-1,1]
                s1o = 1 if (a>>i)&1 else -1; s2o = 1 if (b>>i)&1 else -1
                c_cur = 0 if (s1o>0 and s2o>0) else (1 if (s1o>0 and s2o<0) else (2 if (s1o<0 and s2o<0) else 3))
                sts = []; ws = np.zeros(4)
                for c in range(4):
                    an = a ^ (1<<i) if abs_s1[c] != s1o else a
                    bn = b ^ (1<<i) if abs_s2[c] != s2o else b
                    sts.append(an*ns1 + bn); ws[c] = np.exp(-b2*(E1[an]+E2[bn]))
                ws /= ws.sum(); k0 = int(np.argmax(ws)); u = [ws[(k0+x)%4] for x in range(4)]
                Sa = np.cumsum([0.0]+u); ac = (c_cur-k0)%4; lo = Sa[ac]+u[0]; hi = Sa[ac+1]+u[0]
                for bd in range(4):
                    ov = sum(max(0.0, min(hi-sh, Sa[bd+1]) - max(lo-sh, Sa[bd])) for sh in (0.0, 1.0))
                    P_io[st, sts[(k0+bd)%4]] += (ov / ws[c_cur]) / N2
    print(f"XORSAT T={T2:.2f} {'ichiki_ST':12s}: row_err={np.max(np.abs(P_io.sum(1)-1)):.2e} "
          f"stat_err={np.max(np.abs(pij@P_io-pij)):.2e} db_err={np.max(np.abs(pij[:,None]*P_io-pij[None,:]*P_io.T)):.2e} (non-reversible!)")

def check_potts_updates(T=0.5, q=3):
    N = 4; edges = [(0,1),(1,2),(2,3),(3,0),(0,2)]
    w = 0.0 if T == 0 else np.exp(-1.0 / T); p_bond = 1.0 - w
    states = []
    def gen(cur):
        if len(cur) == N: states.append(tuple(cur)); return
        for c in range(q): gen(cur + [c])
    gen([])
    idx = {s: i for i, s in enumerate(states)}; ns = len(states)
    pi = np.array([w**sum(1 for u,v in edges if s[u]==s[v]) for s in states], dtype=float); pi /= pi.sum()
    # 1. Single-cluster WSK/Kempe (unrestricted and size<=Kmax)
    for Kmax, tag in [(0, "kempe_1cl"), (2, "kempe_K2")]:
        P = np.zeros((ns, ns))
        for si, s in enumerate(states):
            if pi[si] == 0: continue
            for i in range(N):
                a = s[i]
                for b in range(q):
                    if b == a: continue
                    biedges = [(u,v) for u,v in edges if (s[u]==a and s[v]==b) or (s[u]==b and s[v]==a)]
                    for bm in range(1 << len(biedges)):
                        prob_bm = 1.0; adj = [[] for _ in range(N)]
                        for k, (u,v) in enumerate(biedges):
                            if (bm >> k) & 1: prob_bm *= p_bond; adj[u].append(v); adj[v].append(u)
                            else: prob_bm *= (1.0 - p_bond)
                        vis = {i}; stk = [i]
                        while stk:
                            u = stk.pop()
                            for v in adj[u]:
                                if v not in vis: vis.add(v); stk.append(v)
                        ns_t = list(s)
                        if Kmax == 0 or len(vis) <= Kmax:
                            for u in vis: ns_t[u] = b if ns_t[u] == a else a
                        P[si, idx[tuple(ns_t)]] += prob_bm / (N * (q - 1))
        sup = pi > 0
        print(f"POTTS q={q} T={T:.2f} {tag:10s}: row_err={np.max(np.abs(P[sup].sum(1)-1)):.2e} "
              f"stat_err={np.max(np.abs(pi@P-pi)):.2e} db_err={np.max(np.abs(pi[:,None]*P-pi[None,:]*P.T)):.2e}")
    # 2. Exact q^2-state edge heat-bath
    Pe = np.zeros((ns, ns))
    for si, s in enumerate(states):
        if pi[si] == 0: continue
        for u, v in edges:
            grp = []; ws = []
            for a in range(q):
                for b in range(q):
                    t = list(s); t[u] = a; t[v] = b
                    gi = idx[tuple(t)]; grp.append(gi); ws.append(pi[gi])
            ws = np.array(ws); ws /= ws.sum()
            for gi, wt in zip(grp, ws): Pe[si, gi] += wt / len(edges)
    sup = pi > 0
    print(f"POTTS q={q} T={T:.2f} {'edge_hb':10s}: row_err={np.max(np.abs(Pe[sup].sum(1)-1)):.2e} "
          f"stat_err={np.max(np.abs(pi@Pe-pi)):.2e} db_err={np.max(np.abs(pi[:,None]*Pe-pi[None,:]*Pe.T)):.2e}")

if __name__ == "__main__":
    check_xorsat_updates(0.30)
    check_potts_updates(0.50, 3)
    check_potts_updates(0.00, 3)
