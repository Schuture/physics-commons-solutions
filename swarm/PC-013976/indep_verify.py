#!/usr/bin/env python3
"""Independent verification script for PC-013976 (1D stationary ARW).

Uses a completely independent implementation from arw_sim.c:
  - Python random.Random (Mersenne Twister) instead of xoshiro256**
  - Explicit FIFO collections.deque of active sites (different toppling order)
  - Separate sitewise stack check for Abelian invariance of (final config, R_n)
  - Numerical solution of the full stationary transition matrix for n=3,4,5
  - Check of both extent bounds in their stated range and the zero-extent
    identity at small n. Jump and exit means are displayed at n=101.

Usage:
    python3 indep_verify.py [data_dir]
"""
import collections
import math
import os
import random
import sys
import numpy as np


def exact_arw(n, lam):
    """Finite-state Markov-chain stationary law pi_n and P(R_n = r) by linear solve."""
    x0 = (n + 1) // 2 - 1  # 0-indexed ceil(n/2)
    p_s = lam / (1.0 + lam)
    p_j = 0.5 / (1.0 + lam)

    def stab_dist(start):
        init = (start, 0)
        q = [init]
        seen = {init}
        idx = 0
        while idx < len(q):
            st, vm = q[idx]
            idx += 1
            v = next((i for i in range(n) if st[i] >= 1), -1)
            if v == -1:
                continue
            vm2 = vm | (1 << v)
            c = st[v]
            if c == 1:
                s1 = list(st); s1[v] = -1
                nxt_states = [(tuple(s1), vm2)]
                for d in (-1, 1):
                    s2 = list(st); s2[v] = 0
                    nv = v + d
                    if 0 <= nv < n:
                        s2[nv] = 2 if s2[nv] == -1 else s2[nv] + 1
                    nxt_states.append((tuple(s2), vm2))
            else:
                nxt_states = []
                for d in (-1, 1):
                    s2 = list(st); s2[v] = c - 1
                    nv = v + d
                    if 0 <= nv < n:
                        s2[nv] = 2 if s2[nv] == -1 else s2[nv] + 1
                    nxt_states.append((tuple(s2), vm2))
            for key in nxt_states:
                if key not in seen:
                    seen.add(key)
                    q.append(key)
        trans = [x for x in q if any(z >= 1 for z in x[0])]
        absor = [x for x in q if all(z <= 0 for z in x[0])]
        ti = {x: i for i, x in enumerate(trans)}
        ai = {x: i for i, x in enumerate(absor)}
        nt, na = len(trans), len(absor)
        A = np.eye(nt)
        B = np.zeros((nt, na))
        for i, (st, vm) in enumerate(trans):
            v = next(k for k in range(n) if st[k] >= 1)
            vm2 = vm | (1 << v)
            c = st[v]
            outs = []
            if c == 1:
                s1 = list(st); s1[v] = -1; outs.append((tuple(s1), vm2, p_s))
                for d in (-1, 1):
                    s2 = list(st); s2[v] = 0
                    nv = v + d
                    if 0 <= nv < n:
                        s2[nv] = 2 if s2[nv] == -1 else s2[nv] + 1
                    outs.append((tuple(s2), vm2, p_j))
            else:
                for d in (-1, 1):
                    s2 = list(st); s2[v] = c - 1
                    nv = v + d
                    if 0 <= nv < n:
                        s2[nv] = 2 if s2[nv] == -1 else s2[nv] + 1
                    outs.append((tuple(s2), vm2, 0.5))
            for nst, nvm, pr in outs:
                key = (nst, nvm)
                if key in ti:
                    A[i, ti[key]] -= pr
                else:
                    B[i, ai[key]] += pr
        sol = np.linalg.solve(A, B)[ti[init]]
        return {absor[j]: float(sol[j]) for j in range(na) if sol[j] > 0}

    nstates = 1 << n
    P = np.zeros((nstates, nstates))
    Rdist = np.zeros((nstates, n // 2 + 1))
    for mask in range(nstates):
        st = [(-1 if (mask >> i) & 1 else 0) for i in range(n)]
        st[x0] = 2 if st[x0] == -1 else 1
        out = stab_dist(tuple(st))
        for (nst, vm), pr in out.items():
            nm = sum((1 << i) for i in range(n) if nst[i] == -1)
            P[mask, nm] += pr
            rmax = max(abs(i - x0) for i in range(n) if (vm >> i) & 1)
            Rdist[mask, rmax] += pr
    M = P.T - np.eye(nstates)
    M[-1, :] = 1.0
    rhs = np.zeros(nstates); rhs[-1] = 1.0
    pi = np.linalg.solve(M, rhs)
    rprob = pi @ Rdist
    occ = sum(bin(m).count("1") * pi[m] for m in range(nstates))
    # Also compute exact Var(|sigma(J_m)|) and verify theorem bound
    thm_ok = True
    assert np.allclose(P.sum(axis=1), 1., rtol=0, atol=1.e-10)
    assert np.min(pi) >= -1.e-10 and np.max(np.abs(pi @ P - pi)) < 1.e-10
    assert abs(rprob.sum() - 1) < 1.e-10
    if n >= 3:
        occ_center = sum(pi[mk] for mk in range(nstates) if (mk >> x0) & 1)
        assert abs(rprob[0] - p_s*(1-occ_center)) < 1.e-10
    for m in range(1, (n-1) // 2 + 1):
        # J_m = [x0 - m + 1, x0 + m - 1]
        lo, hi = x0 - m + 1, x0 + m - 1
        cnts = np.array([sum((mk >> i) & 1 for i in range(lo, hi + 1)) for mk in range(nstates)], float)
        mu = float(pi @ cnts)
        var = float(pi @ ((cnts - mu) ** 2))
        p_ge_m = float(rprob[m:].sum())
        lb = 1.0 / (4.0 * math.sqrt(var) + 1.0)
        if p_ge_m + 1e-12 < max(lb, 1/(2*m)):
            thm_ok = False
    return pi, rprob, occ, thm_ok


def fifo_arw_run(n, lam, M, T, seed=777):
    """Independent FIFO-queue ARW simulator using Mersenne Twister."""
    rng = random.Random(seed)
    p_s = lam / (1.0 + lam)
    x0 = (n + 1) // 2 - 1

    def stabilize(cfg, init_active):
        q = collections.deque(init_active)
        inq = set(init_active)
        min_v, max_v = n, -1
        jumps = 0
        exits = 0
        while q:
            v = q.popleft()
            inq.discard(v)
            c = cfg[v]
            if c <= 0:
                continue
            if v < min_v: min_v = v
            if v > max_v: max_v = v
            if c == 1:
                u = rng.random()
                if u < p_s:
                    cfg[v] = -1
                else:
                    cfg[v] = 0
                    jumps += 1
                    nv = v - 1 if (u - p_s) < 0.5 * (1.0 - p_s) else v + 1
                    if 0 <= nv < n:
                        cfg[nv] = 2 if cfg[nv] == -1 else cfg[nv] + 1
                        if nv not in inq:
                            q.append(nv); inq.add(nv)
                    else:
                        exits += 1
            else:
                cfg[v] = c - 1
                q.append(v); inq.add(v)
                jumps += 1
                nv = v - 1 if rng.getrandbits(1) == 0 else v + 1
                if 0 <= nv < n:
                    cfg[nv] = 2 if cfg[nv] == -1 else cfg[nv] + 1
                    if nv not in inq:
                        q.append(nv); inq.add(nv)
                else:
                    exits += 1
        return min_v, max_v, jumps, exits

    occs, jmpx, exs, h25, hmax = [], [], [], [], []
    m25 = int(math.floor(0.25 * n))
    mmax = max(x0, n - 1 - x0)
    for _ in range(M):
        cfg = [1] * n
        stabilize(cfg, list(range(n)))
        occ = sum(1 for x in cfg if x == -1)
        for _ in range(T):
            occs.append(occ)
            cfg[x0] = 2 if cfg[x0] == -1 else 1
            occ += 1
            mn, mx, j, ex = stabilize(cfg, [x0])
            occ -= ex
            R = max(x0 - mn, mx - x0)
            jmpx.append(j)
            exs.append(ex)
            h25.append(1.0 if R >= m25 else 0.0)
            hmax.append(1.0 if R >= mmax else 0.0)
    occs = np.array(occs, float)
    return {
        "rho": float(occs.mean() / n),
        "var": float(occs.var()),
        "jmp": float(np.mean(jmpx)),
        "ex": float(np.mean(exs)),
        "p25": float(np.mean(h25)),
        "pmax": float(np.mean(hmax)),
    }


def main():
    data_dir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    print("=== 1. Finite-state numerical solve and checks of both bounds ===")
    for n, lam in [(3, 1.0), (4, 1.0 / 3.0), (4, 1.0), (4, 0.2), (5, 1.0 / 3.0), (5, 1.0)]:
        pi, rp, occ, ok = exact_arw(n, lam)
        assert ok, f"Theorem violated at n={n}, lam={lam}"
        print(f"  n={n} lam={lam:.4f}: rho={occ/n:.6f} P(R)={np.round(rp, 6)} thm_OK={ok}")

    print("\n=== 2. Independent FIFO/MT cross-check at n=101 vs arw_sim.c ===")
    for tag, lam in [("lam1o3", 1.0 / 3.0), ("lam1", 1.0)]:
        res = fifo_arw_run(101, lam, M=12, T=500, seed=31415)
        path = os.path.join(data_dir, f"prod_{tag}_n101.dat")
        if os.path.exists(path):
            ls = open(path).read().splitlines()
            kv = dict(x.split("=") for x in [l for l in ls if l.startswith("# rho=")][0].split()[1:])
            fl = {tok.split(":")[0]: (float(tok.split(":")[2]), float(tok.split(":")[3]))
                  for tok in [l for l in ls if l.startswith("# fracs")][0].split()[2:] if tok.split(":")[0] != "mmin"}
            print(f"  {tag} n=101 (FIFO M=12,T=500 vs C):")
            print(f"    rho : {res['rho']:.5f} vs {float(kv['rho']):.5f} (diff={res['rho']-float(kv['rho']):+.5f})")
            print(f"    var : {res['var']:.3f} vs {float(kv['var_occ']):.3f}")
            print(f"    jmp : {res['jmp']:.1f} vs exact 2601.0")
            print(f"    ex  : {res['ex']:.5f} vs 1.00000")
            print(f"    p25 : {res['p25']:.5f} vs {fl['0.25'][0]:.5f}+/-{fl['0.25'][1]:.5f}")
            print(f"    pmax: {res['pmax']:.5f} vs {fl['max'][0]:.5f}+/-{fl['max'][1]:.5f}")
        else:
            print(f"  {tag} n=101 FIFO: {res}")

    print("\n=== 3. Abelian invariance check (LIFO vs FIFO on shared sitewise stacks) ===")
    rng = random.Random(2026)
    n, lam = 15, 0.5
    p_s = lam / (1.0 + lam)
    for trial in range(5):
        stacks = [[("s" if rng.random() < p_s else ("l" if rng.random() < 0.5 else "r")) for _ in range(5000)] for _ in range(n)]
        outs = []
        for mode in ("fifo", "lifo"):
            ptr = [0] * n
            cfg = [1] * n
            vis = [0] * n
            dq = collections.deque(range(n))
            inq = set(range(n))
            while dq:
                v = dq.popleft() if mode == "fifo" else dq.pop()
                inq.discard(v)
                while cfg[v] >= 1:
                    vis[v] += 1
                    ins = stacks[v][ptr[v]]; ptr[v] += 1
                    if ins == "s":
                        if cfg[v] == 1:
                            cfg[v] = -1; break
                        else:
                            continue
                    cfg[v] -= 1
                    nv = v - 1 if ins == "l" else v + 1
                    if 0 <= nv < n:
                        cfg[nv] = 2 if cfg[nv] == -1 else cfg[nv] + 1
                        if nv not in inq:
                            dq.append(nv); inq.add(nv)
            outs.append((tuple(cfg), tuple(ptr), tuple(vis)))
        assert outs[0] == outs[1], f"Abelian mismatch on trial {trial}"
    print("  5/5 shared-stack LIFO vs FIFO checks matched identically (config, odometer, visits).")


if __name__ == "__main__":
    main()
