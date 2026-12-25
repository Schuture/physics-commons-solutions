import numpy as np
from fractions import Fraction
import subprocess, sys

def exact_arw_stationary(n, lam, driving="center"):
    """Compute EXACT transition matrix of driven-dissipative 1D ARW on {1..n}
    with absorbing sinks at 0 and n+1, sleep rate lam, and solve pi P = pi
    AND exact P(R_n = r) from pi."""
    # Active states: (cfg_tuple_of_len_n) where entry is -1 (sleep), 0, 1, 2, ...
    # Actually solve backward / Gaussian elimination per added particle.
    # For a given stable state s (0..2^n-1), compute exact distribution of (s', R).
    x0 = (n + 1) // 2 - 1  # 0-indexed
    p_sleep = lam / (1.0 + lam)
    p_jump = 0.5 / (1.0 + lam)

    # First compute exact absorption matrix for single-avalanche starting from each transient state
    # To avoid huge state space, only explore reachable states from stable + delta_{x0}
    def stab_dist(start_state):
        # BFS to collect transient states reachable from start_state
        # Use deterministic choice: always topple leftmost active site! (Abelian property!)
        # Wait: R_n is ALSO independent of toppling order (same set of visited sites = {v: f(v)>0})!
        # Track (state_tuple, visited_mask)
        init = (start_state, 0)
        q = [init]
        seen = {init}
        idx = 0
        while idx < len(q):
            st, vm = q[idx]; idx += 1
            # find leftmost active
            v = -1
            for i in range(n):
                if st[i] >= 1:
                    v = i; break
            if v == -1:
                continue
            vm2 = vm | (1 << v)
            c = st[v]
            if c == 1:
                trans = []
                # sleep
                s1 = list(st); s1[v] = -1
                trans.append((tuple(s1), vm2, p_sleep))
                # left
                for d in (-1, 1):
                    s2 = list(st); s2[v] = 0
                    nv = v + d
                    if 0 <= nv < n:
                        s2[nv] = 2 if s2[nv] == -1 else s2[nv] + 1
                    trans.append((tuple(s2), vm2, p_jump))
            else:
                trans = []
                for d in (-1, 1):
                    s2 = list(st); s2[v] = c - 1
                    nv = v + d
                    if 0 <= nv < n:
                        s2[nv] = 2 if s2[nv] == -1 else s2[nv] + 1
                    trans.append((tuple(s2), vm2, 0.5))
            for nxt in [(a, b) for a, b, _ in trans]:
                if nxt not in seen:
                    seen.add(nxt)
                    q.append(nxt)
        # Separate transient vs absorbing
        trans_list = []
        abs_list = []
        for x in q:
            if any(z >= 1 for z in x[0]):
                trans_list.append(x)
            else:
                abs_list.append(x)
        ti = {x: i for i, x in enumerate(trans_list)}
        ai = {x: i for i, x in enumerate(abs_list)}
        nt, na = len(trans_list), len(abs_list)
        if nt == 0:
            return {init: 1.0}
        I_minus_Q = np.eye(nt)
        Rmat = np.zeros((nt, na))
        for i, (st, vm) in enumerate(trans_list):
            v = next(k for k in range(n) if st[k] >= 1)
            vm2 = vm | (1 << v)
            c = st[v]
            if c == 1:
                outs = []
                s1 = list(st); s1[v] = -1; outs.append((tuple(s1), vm2, p_sleep))
                for d in (-1, 1):
                    s2 = list(st); s2[v] = 0
                    nv = v + d
                    if 0 <= nv < n:
                        s2[nv] = 2 if s2[nv] == -1 else s2[nv] + 1
                    outs.append((tuple(s2), vm2, p_jump))
            else:
                outs = []
                for d in (-1, 1):
                    s2 = list(st); s2[v] = c - 1
                    nv = v + d
                    if 0 <= nv < n:
                        s2[nv] = 2 if s2[nv] == -1 else s2[nv] + 1
                    outs.append((tuple(s2), vm2, 0.5))
            for nst, nvm, pr in outs:
                key = (nst, nvm)
                if key in ti:
                    I_minus_Q[i, ti[key]] -= pr
                else:
                    Rmat[i, ai[key]] += pr
        B = np.linalg.solve(I_minus_Q, Rmat)
        row = B[ti[init]]
        out = {}
        for j, (st, vm) in enumerate(abs_list):
            if row[j] > 0:
                out[(st, vm)] = row[j]
        return out

    nstates = 1 << n
    P = np.zeros((nstates, nstates))
    Rdist = np.zeros((nstates, n // 2 + 2))
    for mask in range(nstates):
        st = [(-1 if ((mask >> i) & 1) else 0) for i in range(n)]
        st[x0] = 2 if st[x0] == -1 else 1
        out = stab_dist(tuple(st))
        for (nst, vm), pr in out.items():
            nmask = sum((1 << i) for i in range(n) if nst[i] == -1)
            P[mask, nmask] += pr
            rmax = max(abs(i - x0) for i in range(n) if (vm >> i) & 1)
            Rdist[mask, rmax] += pr
    # Solve pi P = pi, sum pi = 1
    A = P.T - np.eye(nstates)
    A[-1, :] = 1.0
    b = np.zeros(nstates); b[-1] = 1.0
    pi = np.linalg.solve(A, b)
    rprob = pi @ Rdist
    return pi, rprob[: n // 2 + 1]

if __name__ == "__main__":
    for (n, lam) in [(3, 1.0), (4, 1.0), (4, 0.5), (4, 2.5), (5, 1.0)]:
        pi, rp = exact_arw_stationary(n, lam)
        out = subprocess.check_output(
            ["./.tmp/PC-013976/arw_sim", "small", str(n), str(lam), "2000000", "12345"]
        ).decode().strip().splitlines()
        sim_pi = np.array([float(tok.split(":")[1]) for tok in out[1].split()[1:]])
        sim_rp = np.array([float(tok.split(":")[1]) for tok in out[2].split()[1:]])
        occ = sum(bin(m).count("1") * pi[m] for m in range(1 << n))
        print(f"n={n} lam={lam}: exact_occ={occ:.8f} | {out[0]}")
        print(f"  max|pi_sim - pi_exact| = {np.max(np.abs(sim_pi - pi)):.6f}  L1 = {np.sum(np.abs(sim_pi - pi)):.6f}")
        print(f"  max|R_sim  - R_exact|  = {np.max(np.abs(sim_rp - rp)):.6f}  exact_R={np.round(rp, 6)}")
