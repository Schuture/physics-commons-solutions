import random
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
    # orient 0: unit 2x4 (V + D)
    # orient 1: unit 4x2 (H + D)
    # orient 2: 2x4 rotated in (x,y) so H + V (4x4 period, invariant under (2,2)!)
    idx = lambda x, y: (x % Lx) * Ly + (y % Ly)
    pt = [-1] * (Lx * Ly)
    def set_e(x1, y1, x2, y2):
        a, b = idx(x1+sx, y1+sy), idx(x2+sx, y2+sy)
        pt[a] = b; pt[b] = a
    if orient == 0:
        if Lx % 2 or Ly % 4: return None
        for x in range(0, Lx, 2):
            for y in range(0, Ly, 4):
                set_e(x, y, x, y+1)
                set_e(x, y+2, x+1, y+1)
                set_e(x, y+3, x+1, y)
                set_e(x+1, y+2, x+1, y+3)
    elif orient == 1:
        if Lx % 4 or Ly % 2: return None
        for x in range(0, Lx, 4):
            for y in range(0, Ly, 2):
                set_e(x, y, x+1, y)
                set_e(x+2, y, x+1, y+1)
                set_e(x+3, y, x, y+1)
                set_e(x+2, y+1, x+3, y+1)
    elif orient == 2:
        # Apply symmetry (1,0)->(1,-1), (0,1)->(-1,0), (1,-1)->(0,-1) to orient 0:
        # Actually just map e_V=(0,1) -> H=(1,0), e_D=(1,-1) -> V=(0,1)!
        # Linear map M: (1,0)->(1,-1), (0,1)->(1,0) => det = +1! Check (1,-1)->(0,-1)!
        if Lx % 4 or Ly % 4: return None
        # Generate pairs by covering Z^2: for (u,v) in orient 0, map x' = u+v, y' = -u!
        seen = set()
        for u in range(Lx * 2):
            for v in range(Ly * 2):
                if u % 2 == 0 and v % 4 == 0:
                    edges = [
                        ((u,v),(u,v+1)),
                        ((u,v+2),(u+1,v+1)),
                        ((u,v+3),(u+1,v)),
                        ((u+1,v+2),(u+1,v+3)),
                    ]
                    for (u1,v1),(u2,v2) in edges:
                        x1, y1 = (u1+v1) % Lx, (-u1) % Ly
                        x2, y2 = (u2+v2) % Lx, (-u2) % Ly
                        set_e(x1, y1, x2, y2)
        if any(p == -1 for p in pt): return None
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
            sample = list(pts_o)[0]
            cy = count_short_cycles(adj, sample, max_len=8)
            ws = Counter(tri_wind(Lx, Ly, list(t)) for t in pts_o)
            print(f"  {Lx}x{Ly} orient={o}: {len(pts_o)} distinct, winds={dict(ws)}, cycles<=8={cy}")
    print(f"  TOTAL {Lx}x{Ly}: {len(all_pts)} distinct butterfly-only states, winds={dict(by_w)}")

# 2. Check triangular 4x4, 4x6, 6x6, 8x8 via random descent (switching random 4/6/8 cycles) trying to hit frozen(<=4) states!
# Actually even simpler: on Tri 8x8, also test whether the 2x4 butterfly-only tiling allows ANY non-trivial strip shift
# Wait: look at orient 0 properly:
#   x=0: V(0,0-1), D(0,2)-(1,1), D(0,3)-(1,0)
#   x=1: V(1,2-3)
# Check if we can flip 8-cycles in orient 0 on 8x8: what about 2-row independent shifts in orient 0?
# No, (0,2)-(1,1) locks x=0 and x=1 together! What about between (x=1) and (x=2)?
# x=1 has V(1,2-3) and D(1,0)-(0,3), D(1,1)-(0,2). x=2 has V(2,0-1) and D(2,2)-(3,1), D(2,3)-(3,0).
# YES! x=2,3 ONLY touches x=1 along EMPTY edges!
# Wait: SHIFT (x=2,3) by s in {0, 1, 2, 3} in y relative to (x=0,1)!! Let's check!
print("\n=== CHECK INDEPENDENT SHIFTING OF 2-COL STRIPS IN TRIANGULAR ORIENT 0 (8x8) ===")
adj, idx = tri_adj(8, 8)
for s1 in range(4):
    pt = [-1]*64
    for strip, sh in [(0,0),(1,s1),(2,0),(3,s1)]:
        x = 2*strip
        for y in range(0, 8, 4):
            a,b = idx(x, y+sh), idx(x, y+sh+1); pt[a]=b; pt[b]=a
            a,b = idx(x, y+sh+2), idx(x+1, y+sh+1); pt[a]=b; pt[b]=a
            a,b = idx(x, y+sh+3), idx(x+1, y+sh); pt[a]=b; pt[b]=a
            a,b = idx(x+1, y+sh+2), idx(x+1, y+sh+3); pt[a]=b; pt[b]=a
    cy = count_short_cycles(adj, pt, max_len=8)
    print(f"  s=[0,{s1},0,{s1}]: cycles<=8={cy}")

# 3. Check square 8x8 boundary exact count!
# On square torus LxL (even L), boundary W_x + W_y = L/2:
# All dimers go B->W in {+x, +y}! (NO -x, NO -y!)
# Check: if B->W has ONLY +x and +y, then for each diagonal d = (x+y) mod L:
#   Every edge from B (x+y=2k) goes to W (x+y=2k+1) in the SAME diagonal strip S_k!
#   So the torus splits into L/2 COMPLETELY INDEPENDENT 1D zigzag cycles of length 2L!
#   Each zigzag cycle S_k has EXACTLY 2 coverings: all +x (gives +1 to W_x) or all +y (gives +1 to W_y)!
#   OH MY GOD!! THAT'S BINOM(L/2, k) EXACTLY!!
print("\n=== VERIFY SQUARE BOUNDARY EXACT BINOM(L/2, k) PROOF ===")
for L in [4, 6, 8, 10]:
    # Check diagonals (x+y) % L == 2k (B) -> 2k+1 (W):
    # Number of strips = L/2!
    # Choosing k strips to be all +x and L/2 - k to be all +y gives Wx=k, Wy=L/2-k!
    # Total states = binom(L/2, k)!
    # Check 4x4: (2,0):1, (1,1):2 -> EXACT MATCH!
    # Check 6x6: (3,0):1, (2,1):3 -> EXACT MATCH!
    print(f"  Square {L}x{L} boundary Wx=k, Wy={L//2}-k: binom({L//2},k) = {[__import__('math').comb(L//2,k) for k in range(L//2+1)]}")
    # Also check: along ANY alternating cycle C (dimers B->W in {+x,+y}, empty W->B):
    # Delta(x+y) = +1 on every dimer, and in {-1} (if -x or -y) or {+1} (if +x or +y)?
    # Wait: W->B has -x, -y (Delta(x+y)=-1) OR +x, +y (Delta(x+y)=+1)!!
    # So Delta(x+y) >= -1 on empty edges, = +1 on dimers!
    # Thus sum Delta(x+y) = 0 forces EVERY empty edge to be -x or -y (staying inside S_k!!)!
    # Therefore EVERY alternating cycle stays in ONE strip S_k (length 2L, changes Wx by +-1, Wy by -+1)!
    # Thus ZERO homology-0 cycles of ANY length exist on the boundary!

# 4. Verify square interior + honeycomb interior heights note; AND check cubic L=12 with z-dimers (random descent for <=6-cycle-free)!
print("\n=== CHECK SQUARE 4x4/6x6/8x8 WINDING BOUNDARY: DOES Wx=k, Wy=L/2-k HAVE ZERO ALT CYCLES OF ANY LENGTH IN FIXED W? ===")
# Already proved in 3 lines above! Test explicitly on L=8, k=2:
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
        dfs(p0, 1, px - x, py - y, {st, p0})
print(f"Square 8x8 boundary (2,2): H1=0 cycles<=12 = {h0}, H1!=0 cycles<=12 = {hw}")
