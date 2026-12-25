import math
import itertools
from collections import defaultdict, Counter
import numpy as np

# 1. Exact Kasteleyn / Pfaffian matching count on 2D tori (square, honeycomb, triangular)
def pfaffian_float(A):
    # Parlett-Reid / Gaussian elimination for real skew-symmetric matrix
    # Better: use exact integer/float check or scipy/log
    n = A.shape[0]
    if n % 2 == 1:
        return 0.0
    M = A.astype(np.float64).copy()
    pf = 1.0
    for i in range(0, n - 1, 2):
        # pivot in col i, rows i+1..n-1
        k = i + 1 + int(np.argmax(np.abs(M[i+1:, i])))
        if abs(M[k, i]) < 1e-12:
            return 0.0
        if k != i + 1:
            M[[i+1, k], :] = M[[k, i+1], :]
            M[:, [i+1, k]] = M[:, [k, i+1]]
            pf = -pf
        v = M[i, i+1]
        pf *= v
        if i + 2 < n:
            tau = M[i, i+2:] / v
            # Schur complement update
            M[i+2:, i+2:] -= np.outer(tau, M[i+1, i+2:]) - np.outer(M[i+1, i+2:], tau)
    return pf

def count_square_torus(Lx, Ly):
    # Exact Kasteleyn (1961) formula using product over k for 4 spin structures
    total = 0.0
    signs = [(-1, 1, 1, 1)]
    for bx in (0, 1):
        for by in (0, 1):
            # Build skew-symmetric adjacency matrix with Kasteleyn orientation on plane + twist bx, by
            N = Lx * Ly
            K = np.zeros((N, N), dtype=np.float64)
            def idx(x, y): return (x % Lx) * Ly + (y % Ly)
            for x in range(Lx):
                for y in range(Ly):
                    u = idx(x, y)
                    # horizontal edge (x,y)->(x+1,y): sign +1 (twist if x==Lx-1)
                    v = idx(x+1, y)
                    s = 1.0 if x < Lx - 1 else (-1.0 if bx else 1.0)
                    # Kasteleyn on square: horiz +1, vert (-1)^x
                    if u < v:
                        K[u, v] += s; K[v, u] -= s
                    else:
                        K[u, v] -= s; K[v, u] += s
                    # vertical edge (x,y)->(x,y+1)
                    v = idx(x, y+1)
                    s = (1.0 if x % 2 == 0 else -1.0) * (1.0 if y < Ly - 1 else (-1.0 if by else 1.0))
                    if u < v:
                        K[u, v] += s; K[v, u] -= s
                    else:
                        K[u, v] -= s; K[v, u] += s
            pf = pfaffian_float(K)
            # Determine Arf combination later via direct check on 2x2/4x4:
            # standard formula: (|pf00|+|pf01|+|pf10|-|pf11|)/2 or signed sum
            total += pf if (bx, by) != (1, 1) else -pf
    # Just return individual abs Pfaffians for clarity
    pfs = {}
    for bx in (0, 1):
        for by in (0, 1):
            N = Lx * Ly
            K = np.zeros((N, N), dtype=np.float64)
            def idx(x, y): return (x % Lx) * Ly + (y % Ly)
            for x in range(Lx):
                for y in range(Ly):
                    u = idx(x, y)
                    v = idx(x+1, y)
                    s = 1.0 * (-1.0 if (bx and x == Lx - 1) else 1.0)
                    K[u, v] += s; K[v, u] -= s
                    v = idx(x, y+1)
                    s = (1.0 if x % 2 == 0 else -1.0) * (-1.0 if (by and y == Ly - 1) else 1.0)
                    K[u, v] += s; K[v, u] -= s
            pfs[(bx, by)] = pfaffian_float(K)
    # Count = 0.5 * (-p00 + p01 + p10 + p11) up to signs depending on parity of Lx,Ly
    s_best = max(abs(0.5*(a*pfs[(0,0)]+b*pfs[(0,1)]+c*pfs[(1,0)]+d*pfs[(1,1)]))
                 for a,b,c,d in [(-1,1,1,1),(1,-1,1,1),(1,1,-1,1),(1,1,1,-1)])
    # Specifically for even Lx, Ly:
    return round(0.5 * (abs(pfs[(0,0)]) + abs(pfs[(0,1)]) + abs(pfs[(1,0)]) + abs(pfs[(1,1)]))) if Lx==2 else round(s_best)

def count_honeycomb_torus(Lx, Ly):
    # Lx x Ly unit cells, 2*Lx*Ly vertices (A=(x,y,0), B=(x,y,1))
    # Bipartite! So det(M) counts matchings (with complex phases or 4 spin structures)
    dets = []
    for bx in (0, 1):
        for by in (0, 1):
            n = Lx * Ly
            M = np.zeros((n, n), dtype=np.float64)
            def idx(x, y): return (x % Lx) * Ly + (y % Ly)
            for x in range(Lx):
                for y in range(Ly):
                    u = idx(x, y)
                    # A(x,y) connects to B(x,y), B(x-1,y), B(x,y-1)
                    M[u, idx(x, y)] += 1.0
                    M[u, idx(x-1, y)] += (-1.0 if (bx and x == 0) else 1.0)
                    M[u, idx(x, y-1)] += (-1.0 if (by and y == 0) else 1.0) * (1.0)
            dets.append(np.linalg.det(M))
    # Wait: Kasteleyn orientation on honeycomb needs sign (-1) on one edge parity? Actually on a hexagon product of signs around cycle = -1.
    # Orient A->B as +1,+1,+1 => around hexagon: +1,-1,+1,-1,+1,-1 = -1 ALREADY!
    best = 0.0
    for signs in itertools.product((-1, 1), repeat=4):
        if sum(signs) == 2 or sum(signs) == -2:
            val = 0.5 * sum(s*d for s, d in zip(signs, dets))
            if val > best:
                best = val
    return round(best), [round(d) for d in dets]

def count_triangular_torus(Lx, Ly):
    # Triangular lattice: edges (1,0), (0,1), (1,-1)
    # Kasteleyn orientation: around every triangle product = -1.
    # Direct rule on (x,y):
    #   (x,y) -> (x+1,y): +1
    #   (x,y) -> (x,y+1): (-1)^x   ... wait check triangle (x,y)-(x+1,y)-(x,y+1):
    #     (x,y)->(x+1,y): +1, (x+1,y)->(x,y+1): diag (1,-1), (x,y+1)->(x,y): -(-1)^x.
    #     Choose diag (x,y)->(x+1,y-1) = (-1)^x -> product around CCW up-tri:
    #     (x,y)->(x+1,y) [+1], (x+1,y)->(x,y+1) [-( -1)^x], (x,y+1)->(x,y) [-(-1)^x] => product = +1!
    #     To make CCW product = -1 on BOTH up and down triangles:
    #     Let e_h(x,y) = +1, e_v(x,y) = (-1)^x, e_d(x,y) [from (x,y) to (x+1,y-1)] = -(-1)^x.
    #     Wait: up-tri (x,y)->(x+1,y)->(x,y+1)->(x,y): (+1) * (+(-1)^x) * (-(-1)^x) = -1! Check (x+1,y)->(x,y+1) is REVERSE of (x,y+1)->(x+1,y) which has e_d(x,y+1)=-(-1)^x, so reverse is +(-1)^x! Product = -1!
    #     down-tri (x+1,y)->(x+1,y+1)->(x,y+1)->(x+1,y): (+(-1)^(x+1)) * (-1) * (-(-1)^x) = (-(-1)^x)*(-1)*(-(-1)^x) = -1!
    pfs = []
    N = Lx * Ly
    def idx(x, y): return (x % Lx) * Ly + (y % Ly)
    for bx in (0, 1):
        for by in (0, 1):
            K = np.zeros((N, N), dtype=np.float64)
            for x in range(Lx):
                for y in range(Ly):
                    u = idx(x, y)
                    # horiz (1,0)
                    v = idx(x+1, y)
                    s = 1.0 * (-1.0 if (bx and x == Lx - 1) else 1.0)
                    K[u, v] += s; K[v, u] -= s
                    # vert (0,1)
                    v = idx(x, y+1)
                    s = (1.0 if x % 2 == 0 else -1.0) * (-1.0 if (by and y == Ly - 1) else 1.0)
                    K[u, v] += s; K[v, u] -= s
                    # diag (1,-1)
                    v = idx(x+1, y-1)
                    sx = -1.0 if (bx and x == Lx - 1) else 1.0
                    sy = -1.0 if (by and y == 0) else 1.0
                    s = -(1.0 if x % 2 == 0 else -1.0) * sx * sy
                    K[u, v] += s; K[v, u] -= s
            pfs.append(pfaffian_float(K))
    best = max(0.5 * sum(s*p for s, p in zip(signs, pfs))
               for signs in itertools.product((-1, 1), repeat=4) if sum(signs) in (-2, 2))
    return round(best), [round(p) for p in pfs]

print("=== SQUARE TORUS COUNTS ===")
for Lx, Ly in [(2,2),(4,4),(4,6),(6,6),(8,8)]:
    print(f"Sq {Lx}x{Ly} (V={Lx*Ly}): {count_square_torus(Lx, Ly)}")

print("\n=== HONEYCOMB TORUS COUNTS (Lx x Ly unit cells, V=2*Lx*Ly) ===")
for Lx, Ly in [(2,2),(3,3),(3,4),(4,4),(4,5),(4,6),(5,5),(6,6)]:
    cnt, dets = count_honeycomb_torus(Lx, Ly)
    print(f"Hc {Lx}x{Ly} (V={2*Lx*Ly}): {cnt}  dets={dets}")

print("\n=== TRIANGULAR TORUS COUNTS (V=Lx*Ly) ===")
for Lx, Ly in [(2,2),(4,4),(4,6),(6,6),(4,8),(6,8)]:
    cnt, pfs = count_triangular_torus(Lx, Ly)
    print(f"Tri {Lx}x{Ly} (V={Lx*Ly}): {cnt}  pfs={pfs}")

# 2. Check our stacked staggered cubic torus construction for ALL alternating cycles <= 10!
def build_cubic_staggered(Lx, Ly, Lz, c_vec, d_vec):
    # c_vec length Lz//2 for even z, d_vec length Lz//2 for odd z
    def idx(x, y, z):
        return ((x % Lx) * Ly + (y % Ly)) * Lz + (z % Lz)
    partner = [-1] * (Lx * Ly * Lz)
    for z in range(Lz):
        k = z // 2
        if z % 2 == 0:
            c = c_vec[k]
            for x in range(Lx):
                for y in range(Ly):
                    if (x + y) % 2 == c:
                        u = idx(x, y, z)
                        v = idx(x + 1, y, z)
                        partner[u] = v
                        partner[v] = u
        else:
            d = d_vec[k]
            for x in range(Lx):
                for y in range(Ly):
                    if (x + y) % 2 == d:
                        u = idx(x, y, z)
                        v = idx(x, y + 1, z)
                        partner[u] = v
                        partner[v] = u
    assert all(p != -1 for p in partner)
    # Build adjacency
    adj = [[] for _ in range(Lx * Ly * Lz)]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                u = idx(x, y, z)
                for dx, dy, dz in [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]:
                    adj[u].append(idx(x+dx, y+dy, z+dz))
    return partner, adj, idx

def shortest_alt_cycle(partner, adj, max_len=10):
    N = len(partner)
    # Find min length even alternating cycle (empty edge -> dimer edge -> ...)
    found = Counter()
    for start in range(N):
        # Start with dimer (start -> partner[start])
        p0 = partner[start]
        def dfs(cur, depth, visited):
            # next step must be an EMPTY edge
            for nxt in adj[cur]:
                if nxt == partner[cur]:
                    continue
                if nxt == start and depth >= 4:
                    found[depth] += 1
                    continue
                if depth + 2 <= max_len and nxt not in visited:
                    pnxt = partner[nxt]
                    if pnxt not in visited:
                        visited.add(nxt); visited.add(pnxt)
                        dfs(pnxt, depth + 2, visited)
                        visited.remove(nxt); visited.remove(pnxt)
        dfs(p0, 2, {start, p0})
    return {k: v // k for k, v in sorted(found.items())}

print("\n=== CUBIC STAGGERED LAYERS: SHORTEST ALTERNATING CYCLES ===")
for L, c_vec, d_vec in [
    (4, [0, 1], [0, 1]),
    (4, [0, 1], [0, 0]),
    (4, [0, 0], [0, 0]),
    (6, [0, 1, 0], [0, 1, 0]),
    (6, [0, 0, 1], [0, 0, 1]),
    (8, [0, 1, 0, 1], [0, 1, 0, 1]),
    (8, [0, 0, 1, 1], [0, 0, 1, 1]),
]:
    partner, adj, idx = build_cubic_staggered(L, L, L, c_vec, d_vec)
    # Check winding numbers Wx, Wy, Wz
    Wx = Wy = Wz = 0
    for x in range(L):
        for y in range(L):
            for z in range(L):
                u = idx(x, y, z)
                v = partner[u]
                if (x + y + z) % 2 == 0: # B -> W
                    ux, uy, uz = x, y, z
                    # recover coords
                    vz = v % L; tmp = v // L; vy = tmp % L; vx = tmp // L
                    if ux == 0 and vx == 1: Wx += 1
                    elif ux == 1 and vx == 0: Wx -= 1
                    if uy == 0 and vy == 1: Wy += 1
                    elif uy == 1 and vy == 0: Wy -= 1
                    if uz == 0 and vz == 1: Wz += 1
                    elif uz == 1 and vz == 0: Wz -= 1
    # Note: Wx above only checks plane x=0..1; compute full average for sanity
    # Max len 10 for L=4, 8 for L=6,8 (fast)
    ml = 10 if L == 4 else 8
    cycs = shortest_alt_cycle(partner, adj, max_len=ml)
    print(f"L={L} c={c_vec} d={d_vec} W=({Wx},{Wy},{Wz}) alt_cycles<={ml}: {cycs}")
