from collections import Counter

def build_cubic_staggered(L, c_vec, d_vec):
    def idx(x, y, z):
        return ((x % L) * L + (y % L)) * L + (z % L)
    partner = [-1] * (L**3)
    for z in range(L):
        k = z // 2
        if z % 2 == 0:
            c = c_vec[k]
            for x in range(L):
                for y in range(L):
                    if (x + y) % 2 == c:
                        u = idx(x, y, z); v = idx(x + 1, y, z)
                        partner[u] = v; partner[v] = u
        else:
            d = d_vec[k]
            for x in range(L):
                for y in range(L):
                    if (x + y) % 2 == d:
                        u = idx(x, y, z); v = idx(x, y + 1, z)
                        partner[u] = v; partner[v] = u
    assert all(p != -1 for p in partner)
    return partner

def check_homology0_cycles(L, partner, max_len=10):
    def idx(x, y, z): return ((x % L) * L + (y % L)) * L + (z % L)
    def step_vec(u, v):
        uz = u % L; t = u // L; uy = t % L; ux = t // L
        vz = v % L; t = v // L; vy = t % L; vx = t // L
        def d1(a, b):
            d = b - a
            if d == L - 1: return -1
            if d == -(L - 1): return 1
            return d
        return d1(ux, vx), d1(uy, vy), d1(uz, vz)
    h0 = Counter()
    hw = Counter()
    for start in [idx(x, 0, z) for z in range(L) for x in (0, 1)]:
        p0 = partner[start]
        dx0, dy0, dz0 = step_vec(start, p0)
        def dfs(cur, depth, dx, dy, dz, visited):
            cz = cur % L; t = cur // L; cy = t % L; cx = t // L
            for ddx, ddy, ddz in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
                nxt = idx(cx + ddx, cy + ddy, cz + ddz)
                if nxt == partner[cur]: continue
                ndx, ndy, ndz = dx + ddx, dy + ddy, dz + ddz
                if nxt == start:
                    if depth >= 4:
                        if (ndx, ndy, ndz) == (0, 0, 0):
                            h0[depth] += 1
                        else:
                            hw[depth] += 1
                    continue
                if depth + 2 <= max_len and nxt not in visited:
                    pnxt = partner[nxt]
                    if pnxt not in visited:
                        sdx, sdy, sdz = step_vec(nxt, pnxt)
                        visited.add(nxt); visited.add(pnxt)
                        dfs(pnxt, depth + 2, ndx + sdx, ndy + sdy, ndz + sdz, visited)
                        visited.remove(nxt); visited.remove(pnxt)
        dfs(p0, 2, dx0, dy0, dz0, {start, p0})
    return dict(sorted(h0.items())), dict(sorted(hw.items()))

print("=== CHECK L=4, 6 ALL PATTERNS FOR HOMOLOGY-0 CYCLES <= 10 ===")
for L, c_vec, d_vec in [
    (4, [0, 1], [0, 1]),
    (4, [0, 0], [0, 1]),
    (4, [0, 0], [0, 0]),
    (6, [0, 1, 0], [0, 1, 0]),
    (6, [0, 0, 1], [0, 1, 0]),
]:
    p = build_cubic_staggered(L, c_vec, d_vec)
    h0, hw = check_homology0_cycles(L, p, max_len=10)
    print(f"L={L} c={c_vec} d={d_vec}: H1=0 cycles<=10: {h0} | H1!=0: {hw}")

# Verify exact 3D winding numbers (sum over full plane!) of build_cubic_staggered
def cubic_winding(L, partner):
    Wx = Wy = Wz = 0
    for u in range(L**3):
        v = partner[u]
        uz = u % L; t = u // L; uy = t % L; ux = t // L
        vz = v % L; t = v // L; vy = t % L; vx = t // L
        if (ux + uy + uz) % 2 == 0: # B -> W
            if ux == 0 and vx == 1: Wx += 1
            elif ux == 1 and vx == 0: Wx -= 1
            if uy == 0 and vy == 1: Wy += 1
            elif uy == 1 and vy == 0: Wy -= 1
            if uz == 0 and vz == 1: Wz += 1
            elif uz == 1 and vz == 0: Wz -= 1
    return (Wx, Wy, Wz)

for L in [4, 8, 12]:
    k = L // 2
    c = [0]*(k//2) + [1]*(k//2)
    d = [0]*(k//2) + [1]*(k//2)
    p = build_cubic_staggered(L, c, d)
    print(f"L={L} balanced W={cubic_winding(L, p)}")
    # Test every single plane x=x0 gives same Wx
    Wxs = set()
    for x0 in range(L):
        w = 0
        for y in range(L):
            for z in range(L):
                u = (x0 * L + y) * L + z
                v = p[u]
                vz = v % L; t = v // L; vy = t % L; vx = t // L
                if vx == (x0 + 1) % L:
                    w += 1 if (x0 + y + z) % 2 == 0 else -1
        Wxs.add(w)
    print(f"  Wx across all x0 planes: {Wxs}")

# Also test whether flipping the length-12 cycle on L=12 unlocks 4-cycles!
p12 = build_cubic_staggered(12, [0,1,0,1,0,1], [0,1,0,1,0,1])
cyc12 = [(0,0,0),(1,0,0),(1,0,1),(1,1,1),(1,1,2),(0,1,2)]
# Wait, use our DFS to actually get an ordered 12-cycle and flip it!
def find_one_12cycle(L, partner):
    def idx(x, y, z): return ((x % L) * L + (y % L)) * L + (z % L)
    start = idx(0, 0, 0)
    p0 = partner[start]
    res = []
    def dfs(cur, path, vis):
        if res: return
        cz = cur % L; t = cur // L; cy = t % L; cx = t // L
        for dx, dy, dz in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
            nxt = idx(cx+dx, cy+dy, cz+dz)
            if nxt == partner[cur]: continue
            if nxt == start and len(path) == 12:
                res.append(list(path)); return
            if len(path) + 2 <= 12 and nxt not in vis:
                pn = partner[nxt]
                if pn not in vis:
                    vis.add(nxt); vis.add(pn)
                    dfs(pn, path + [nxt, pn], vis)
                    vis.remove(nxt); vis.remove(pn)
    dfs(p0, [start, p0], {start, p0})
    return res[0]

c12 = find_one_12cycle(12, p12)
p12_new = p12[:]
for i in range(0, 12, 2):
    a, b = c12[i+1], c12[(i+2)%12]
    p12_new[a] = b; p12_new[b] = a
h0_after, _ = check_homology0_cycles(12, p12_new, max_len=8)
print(f"After flipping one 12-cycle in L=12 staggered: H1=0 cycles<=8: {h0_after}")

# Also test: Can a 4x4x2 block (from Noflip4.png!) be checked for 4-, 6-, 8-cycles?
# Read Noflip4.png left-to-right (4 floors z=0,1,2,3, 8x8 each; top row y=0):
# In floor 0 (leftmost), small squares are vertical dimers z=0..1 (gray) or z=3..0 (white? No, floor 0 has all gray!).
# Notice every 2x2 shift? Actually floor 0:
# y=0: [V][H01][V][.]... let's transcribe carefully from the image!
# Floor 0 (8x8, row 0 = top, col 0 = left):
#   row 0: V(0,0), H(0,1-2), V_down(0,3), V(0,4), H(0,5-6), V_down(0,7)  -- wait! V(0,3) is a vertical tile covering (0,3)-(1,3)!
#   Look closer: col 0 has (0,0)=small gray, (1,0)=H(1,0-1), (2,0)-(3,0)=V_inplane!
#   Yes, it's a 4x4x2 periodic pinwheel! Let's verify:
#   4x4 tile in floor 0:
#     (0,0)=Z, (0,1-2)=H, (0,3)=V_inplane_down(0-1,3)
#     (1,0-1)=H, (1,2)=Z, (1,3)=cont
#     (2,0)=V_down(2-3,0), (2,1)=Z, (2,2-3)=H
#     (3,0)=cont, (3,1-2)=H, (3,3)=Z
#   Check parity! Z positions: (0,0),(1,2),(2,1),(3,3) -> wait (0,0) even, (1,2) odd, (2,1) odd, (3,3) even!
#   Let's check tile (0,3)-(1,3) is (3,0)-(3,1) in floor 0:
#   Wait in image: row 0: [s] [==] [|top] [s] [|top] [==]  (8 cols: 0=s, 1-2=H, 3=V(0-1), 4=s, 5=V(0-1), 6-7=H!)
#   Wait it's mirrored! Check if 4x4 tile with 4 Z's works on periodic 4x4x2:
f0_inplane = [((0,1),(0,2)), ((1,0),(1,1)), ((2,2),(2,3)), ((3,1),(3,2))]
# Wait (1,1) overlaps (0,1)? No, (0,1),(0,2) covers col 1,2. So row 1 col 2 is Z? Then col 0,1 is H! Check (2,1): Z, (2,2-3) H, (3,1-2) H -> (3,1) free, (2,0)-(3,0) V!
# Let's check exact coordinates of the 4x4 periodic pinwheel:
# Row 0: Z(0,0), H(0,1-2), V(0-1,3)
# Row 1: H(1,0-1), Z(1,2), [V(0-1,3)]
# Row 2: V(2-3,0), Z(2,1), H(2,2-3)
# Row 3: [V(2-3,0)], H(3,1-2), Z(3,3)
# Wait! In row 1: (1,2) is Z, (1,3) is V, so (1,0)-(1,1) is H. In row 2: (2,0) is V, (2,1) is Z, so (2,2)-(2,3) is H. In row 3: (3,0) is V, (3,3) is Z, so (3,1)-(3,2) is H.
# Every cell in 4x4 covered ONCE! Check Z parities: (0,0)=E, (1,2)=O, (2,1)=O, (3,3)=E -> balanced (2 E, 2 O)!
# Wait: on floor 1, shift in x,y by (1,1) or put white Z's (connecting z=1 to z=2!) at the other parity?
# On floor 1, the 4 gray Z's from floor 0 occupy (0,0),(1,2),(2,1),(3,3)! Put the remaining 12 cells as 4 in-plane + 4 white Z's!
# Can we solve all completions on 4x4x2 with those fixed Z's? Easy: we can write a tiny check in C++/Python!
z0 = [(0,0),(1,2),(2,1),(3,3)]
# In floor 1, try rotating floor 0 by 90 deg or shifting by (2,0)/(0,2):
def try_pinwheel(L):
    # Check 4x4x2 periodic pinwheel from Noflip4.png (exact 4 floors repeated!)
    # Floor 0 (top=y0, left=x0): Z_gray at (0,0),(2,1)? Look at png:
    # row0: (0,0)G (0,1-2)H (0,3)V (0,4)G (0,5)V (0,6-7)H
    # row1: (1,0-1)H (1,2)G (1,3)V (1,4-5)H (1,6)G (1,7)V  <-- wait no: col5 is V(0-1), col6 is G?
    # Let's check my 4x4 exact cover first!
    def idx(x, y, z): return ((x % 4) * 4 + (y % 4)) * 2 + (z % 2)
    f0 = [((0,1),(0,2)), ((1,0),(1,1)), ((2,2),(2,3)), ((3,1),(3,2)), ((0,3),(1,3)), ((2,0),(3,0))]
    # Check cover of f0 + z0
    cov = set(z0)
    for a, b in f0:
        assert a not in cov and b not in cov
        cov.add(a); cov.add(b)
    assert len(cov) == 16
    # On z=1, z0 are already occupied by z0->(z=0)!
    # Notice if f1 = f0 shifted or reflected:
    # Try f1 = {(a[0]+0, a[1]+0)...} -> then z0 gives 4-cycle? No, Z's are parallel?
    # Wait: (0,0,0)-(0,0,1) and (1,2,0)-(1,2,1) aren't adjacent! So NO vertical 4-cycles between z0!
    # What if f1 = f0 shifted so no two in-plane dimers align across z=0,1!
    for dx in range(4):
        for dy in range(4):
            f1 = [(((a[0]+dx)%4,(a[1]+dy)%4), ((b[0]+dx)%4,(b[1]+dy)%4)) for a, b in f0]
            # check disjoint from z0
            ok = True
            s = set(z0)
            for a, b in f1:
                if a in s or b in s: ok = False; break
                s.add(a); s.add(b)
            if not ok: continue
            # Build partner on 4x4x2 periodic (no white z=1->2 needed if only 2 floors, all z0 cover z=0..1)
            # Tile on 8x8x4? Repeat 2x2x2:
            partner = [-1]*32
            for a, b in z0:
                u = idx(a[0],a[1],0); v = idx(a[0],a[1],1)
                partner[u] = v; partner[v] = u
            for a, b in f0:
                u = idx(a[0],a[1],0); v = idx(b[0],b[1],0)
                partner[u] = v; partner[v] = u
            for a, b in f1:
                u = idx(a[0],a[1],1); v = idx(b[0],b[1],1)
                partner[u] = v; partner[v] = u
            # Check 4-cycles on 4x4x2 (note Lz=2 has double z-edges, check 4-cycles using step_vec!)
            def adj4(u):
                uz = u%2; t=u//2; uy=t%4; ux=t//4
                return [idx(ux+1,uy,uz),idx(ux-1,uy,uz),idx(ux,uy+1,uz),idx(ux,uy-1,uz),idx(ux,uy,uz+1)]
            n4 = 0
            for u in range(32):
                pu = partner[u]
                for v in adj4(pu):
                    if v == u: continue
                    pv = partner[v]
                    if u in adj4(pv) and pv != pu:
                        n4 += 1
            print(f"4x4x2 pinwheel shift ({dx},{dy}): 4-cycles={n4//4}")
try_pinwheel(4)
