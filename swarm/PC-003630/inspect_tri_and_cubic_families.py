"""Exploratory finite checks. Triangular cycle totals include sector-changing flips."""
import math
from collections import Counter

# 1. Exact check of the 3 butterfly-only orientations on Tri Lx x Ly + their Z2xZ2 windings
def tri_adj(Lx, Ly):
    idx = lambda x, y: (x % Lx) * Ly + (y % Ly)
    adj = [[idx(x+dx, y+dy) for dx, dy in [(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)]]
           for x in range(Lx) for y in range(Ly)]
    return adj, idx

def tri_wind(Lx, Ly, pt):
    idx = lambda x, y: (x % Lx) * Ly + (y % Ly)
    wx = wy = 0
    for x in range(Lx):
        for y in range(Ly):
            u = idx(x, y)
            v = pt[u]
            vx, vy = v // Ly, v % Ly
            # edges crossing x = Lx-1 -> 0: (1,0) and (1,-1)
            if x == Lx - 1 and vx == 0:
                wx ^= 1
            # edges crossing y = Ly-1 -> 0: (0,1) and (-1,1)
            if y == Ly - 1 and vy == 0:
                wy ^= 1
    return (wx, wy)

def count_short_cycles(adj, pt, max_len=8):
    N = len(adj)
    c = Counter()
    for st in range(N):
        p0 = pt[st]
        if p0 < st: continue
        def dfs(cur, depth, vis):
            for nxt in adj[cur]:
                if nxt == pt[cur]: continue
                if nxt == st:
                    if depth >= 3: c[depth + 1] += 1
                    continue
                if depth + 3 <= max_len and nxt not in vis and nxt > st:
                    pn = pt[nxt]
                    if pn not in vis and pn > st:
                        vis.add(nxt); vis.add(pn)
                        dfs(pn, depth + 2, vis)
                        vis.remove(nxt); vis.remove(pn)
        dfs(p0, 1, {st, p0})
    return dict(sorted(c.items()))

def build_butterfly(Lx, Ly, orient, sx, sy):
    # Rotate the plane involution and only then project to the quotient.
    px, py = [(2, 4), (4, 2), (4, 4)][orient]
    if Lx % px or Ly % py:
        return None
    adj, idx = tri_adj(Lx, Ly)
    pt = []
    for x in range(Lx):
        for y in range(Ly):
            u, v = x-sx, y-sy
            for _ in range(orient):
                u, v = u+v, -u
            dx, dy = ((0,1),(0,-1),(1,-1),(-1,1))[(v-2*u) % 4]
            for _ in range(orient):
                dx, dy = -dy, dx+dy
            pt.append(idx(x+dx, y+dy))
    assert all(p in adj[u] and pt[p] == u for u, p in enumerate(pt))
    return pt

print("=== TRIANGULAR BUTTERFLY-ONLY ORIENTATIONS ===")
for Lx, Ly in [(4,4), (4,6), (4,8), (8,8), (12,12)]:
    adj, _ = tri_adj(Lx, Ly)
    all_pts = set()
    by_w = Counter()
    for o in (0, 1, 2):
        pts_o = set()
        for sx in range(4):
            for sy in range(4):
                pt = build_butterfly(Lx, Ly, o, sx, sy)
                if pt is None: continue
                t = tuple(pt)
                if t not in pts_o:
                    pts_o.add(t)
                    all_pts.add(t)
                    w = tri_wind(Lx, Ly, pt)
                    by_w[w] += 1
        if pts_o and Lx <= 8 and Ly <= 8:
            assert len(pts_o) == 4
            sample = min(pts_o)
            cy = count_short_cycles(adj, sample, max_len=8)
            ws = Counter(tri_wind(Lx, Ly, list(t)) for t in pts_o)
            print(f"  {Lx}x{Ly} orient={o}: {len(pts_o)} distinct, winds={dict(ws)}, all cycles<=8 (including winding)={cy}")
    print(f"  TOTAL {Lx}x{Ly}: {len(all_pts)} distinct butterfly-only states, winds={dict(by_w)}")

# 2. Boundary strips of the periodic square graph.
print("\n=== SQUARE BOUNDARY COUNTS ===")
for L in (4, 6, 8, 10):
    print(f"  Square {L}x{L} boundary Wx=k, Wy={L//2}-k: "
          f"{[math.comb(L//2,k) for k in range(L//2+1)]}")

# Explicit search from representative black sites in a single 8x8 example.
L = 8
def sq_idx(x, y): return (x%L)*L + (y%L)
sq_adj = [[sq_idx(x+dx,y+dy) for dx,dy in [(1,0),(-1,0),(0,1),(0,-1)]] for x in range(L) for y in range(L)]
pt = [-1]*(L*L)
choices = [0, 1, 0, 1] # k=2 -> W=(2, 2)
for s, ch in enumerate(choices):
    for x in range(L):
        y = (2*s - x) % L
        u = sq_idx(x, y)
        v = sq_idx(x+1, y) if ch == 0 else sq_idx(x, y+1)
        pt[u] = v; pt[v] = u
assert all(p != -1 for p in pt)
# Check homology-0 cycles <= 12 (should be 0!)
h0 = 0; hw = 0
for x in range(L):
    for y in range(L):
        if (x+y)%2 != 0: continue
        st = sq_idx(x,y); p0 = pt[st]
        if x != 0: continue # strip symmetry
        def dfs(cur, depth, dx, dy, vis):
            global h0, hw
            cx, cy = cur//L, cur%L
            for ddx, ddy in [(1,0),(-1,0),(0,1),(0,-1)]:
                nxt = sq_idx(cx+ddx, cy+ddy)
                if nxt == pt[cur]: continue
                ndx, ndy = dx+ddx, dy+ddy
                if nxt == st:
                    if depth >= 3:
                        if (ndx, ndy) == (0,0): h0 += 1
                        else: hw += 1
                    continue
                if depth + 3 <= 12 and nxt not in vis:
                    pn = pt[nxt]
                    if pn not in vis:
                        px, py = pn//L, pn%L
                        sdx = px - nxt//L
                        if sdx == L-1: sdx = -1
                        elif sdx == -(L-1): sdx = 1
                        sdy = py - nxt%L
                        if sdy == L-1: sdy = -1
                        elif sdy == -(L-1): sdy = 1
                        vis.add(nxt); vis.add(pn)
                        dfs(pn, depth+2, ndx+sdx, ndy+sdy, vis)
                        vis.remove(nxt); vis.remove(pn)
        px, py = p0//L, p0%L
        dfs(p0, 1, (px-x)%L, (py-y)%L, {st, p0})
assert h0 == 0
print(f"Square 8x8 boundary (2,2) from x=0: H1=0 cycles<=12 = {h0}, H1!=0 cycles<=12 = {hw}")
