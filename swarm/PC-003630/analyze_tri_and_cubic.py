import sys
from collections import Counter

# 1. Analyze the butterfly-only configuration on the triangular torus Lx x Ly!
# From Roising & Zhang (2023) Fig. 5 right panel (and let's find ALL ell=4 and ell=6 singletons on Tri 4x4, 4x6, 6x6 by exact periodic search!)
def tri_adj(Lx, Ly):
    def idx(x, y): return (x % Lx) * Ly + (y % Ly)
    adj = [[] for _ in range(Lx * Ly)]
    for x in range(Lx):
        for y in range(Ly):
            u = idx(x, y)
            for dx, dy in [(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)]:
                adj[u].append(idx(x+dx, y+dy))
    return adj, idx

def count_alt_cycles(adj, partner, max_len=6):
    N = len(adj)
    found = Counter()
    for start in range(N):
        p0 = partner[start]
        if p0 < start: continue
        def dfs(cur, depth, vis):
            for nxt in adj[cur]:
                if nxt == partner[cur]: continue
                if nxt == start:
                    if depth >= 3:
                        found[depth + 1] += 1
                    continue
                if depth + 3 <= max_len and nxt not in vis and nxt > start:
                    pn = partner[nxt]
                    if pn not in vis and pn > start:
                        vis.add(nxt); vis.add(pn)
                        dfs(pn, depth + 2, vis)
                        vis.remove(nxt); vis.remove(pn)
        dfs(p0, 1, {start, p0})
    return dict(sorted(found.items()))

def check_tri_periodic_frozen(Lx, Ly):
    # Enumerate ALL periodic matchings on unit cell (ux, uy) and check if any have ZERO 4-cycles or ZERO 4,6-cycles!
    adj, idx = tri_adj(Lx, Ly)
    # Use a 2x2, 2x4, 4x2, 4x4 unit cell tiled onto (Lx, Ly)
    for ux, uy in [(2,2), (2,3), (3,2), (2,4), (4,2)]:
        if Lx % ux != 0 or Ly % uy != 0: continue
        # Build small torus ux x uy to enumerate periodic dimer patterns
        uadj, uidx = tri_adj(ux, uy)
        # enumerate all matchings on ux x uy
        n = ux * uy
        if n > 8: continue
        used = [False]*n
        up = [-1]*n
        # Define offsets (dx, dy) from u to v
        dirs = [(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)]
        found4 = 0; found6 = 0
        def bt():
            nonlocal found4, found6
            u = -1
            for i in range(n):
                if not used[i]: u = i; break
            if u == -1:
                # tile onto Lx x Ly!
                # Recover shift per u
                partner = [-1]*(Lx*Ly)
                for tx in range(0, Lx, ux):
                    for ty in range(0, Ly, uy):
                        for i in range(n):
                            ix, iy = i // uy, i % uy
                            j = up[i]
                            jx, jy = j // uy, j % uy
                            # pick canonical minimal displacement matching dirs
                            # Note: for ux=2, both (1,0) and (-1,0) exist; skip ambiguity by storing edge dir directly!
                return
        # Better: backtrack choosing directed edge (dx, dy) for each vertex in unit cell
        chosen = [None]*n
        def bt_dir():
            nonlocal found4, found6
            u = -1
            for i in range(n):
                if chosen[i] is None: u = i; break
            if u == -1:
                # tile onto Lx x Ly
                partner = [-1]*(Lx*Ly)
                ok = True
                for i in range(n):
                    ix, iy = i // uy, i % uy
                    dx, dy = chosen[i]
                    for tx in range(0, Lx, ux):
                        for ty in range(0, Ly, uy):
                            a = idx(tx + ix, ty + iy)
                            b = idx(tx + ix + dx, ty + iy + dy)
                            if partner[a] != -1 and partner[a] != b: ok = False
                            if partner[b] != -1 and partner[b] != a: ok = False
                            partner[a] = b; partner[b] = a
                if not ok or any(p == -1 for p in partner): return
                c = count_alt_cycles(adj, partner, max_len=6)
                if 4 not in c:
                    found4 += 1
                    if 6 not in c:
                        found6 += 1
                        if found6 <= 4:
                            # print pattern
                            print(f"  {Lx}x{Ly} unit {ux}x{uy} FROZEN(<=6): {chosen} cycles<=6={c}")
                    elif found4 <= 4:
                        print(f"  {Lx}x{Ly} unit {ux}x{uy} FROZEN(4 only): {chosen} cycles<=6={c}")
                return
            ix, iy = u // uy, u % uy
            for dx, dy in dirs:
                v = uidx(ix + dx, iy + dy)
                if v == u or chosen[v] is not None: continue
                chosen[u] = (dx, dy)
                chosen[v] = (-dx, -dy)
                bt_dir()
                chosen[u] = None
                chosen[v] = None
        bt_dir()
        print(f"Summary Tri {Lx}x{Ly} unit {ux}x{uy}: frozen4={found4}, frozen6={found6}")

print("=== TRIANGULAR TORUS PERIODIC FROZEN PATTERNS ===")
check_tri_periodic_frozen(6, 6)
check_tri_periodic_frozen(8, 8)
print("\n=== CHECK 1D-STAGGERED / STRIPE VARIATIONS OF TRIANGULAR 2x2 PATTERN ===")
# Check if we can independently shift rows of the 2x2 frozen6 pattern!
adj, idx = tri_adj(8, 8)
# Once we see the 2x2 frozen6 pattern, we'll inspect shifting it!

# 2. Check our cubic 2D-stacked staggered theorem + search for ANY 2D-independent (exp(L^2)) 3D ell=4 or ell=6 frozen state!
# First test: can a 3D tiling on 4x4x4 have NO 4-cycles with z-dimers (like Noflip4.png)?
# Let's transcribe Noflip4.png carefully and verify!
# Look at Noflip4.png again (8x8x4):
# Floor 0 (top left panel, y=0..7 top to bottom, x=0..7 left to right):
#   Small square = z-dimer (between floor 0 and 1, or 3 and 0)
#   Gray small square = z(0,1); White small square = z(1,2) / z(3,0).
#   Floor 0: all gray small squares! Notice rows:
#     y=0: (0,0)G, (1,0)-(2,0)H, (3,0)-(3,1)V, (4,0)G, (5,0)-(5,1)V, (6,0)-(7,0)H
#     y=1: (0,1)-(1,1)H, (2,1)G, (3,1)v, (4,1)-(5,1)? NO! Wait look at y=1 in leftmost image:
#     x=0..7: [===] [s] [|] [s] [|] [===]  -> wait (0,1)-(1,1)H, (2,1)s, (3,1)v(down from y=0), (4,1)-(5,1)?? No, x=4 is small in y=0, in y=1 x=4 is H(4,1)-(5,1)? Wait (5,0)-(5,1) is V!
#     Let's just count pixels/run a quick 4x4x4 search for 4-cycle-free tilings with z-dimers!
print("\n=== SEARCH 4x4x2 PERIODIC CUBIC TILINGS WITH Z-DIMERS (NO 4-CYCLES) ===")
# Enumerate a 4x4 floor z=0 with 4 z-dimers in a 2x2-shifted symmetric pattern (like Noflip4):
# z0 = {(0,0),(2,1),(1,3),(3,2)}? Check parity: 0+0=0, 2+1=1, 1+3=0, 3+2=1 -> balanced!
# Actually try z0 = {(0,0),(1,2),(2,1),(3,3)} -> 0,1,1,0!
def search_cubic_no4_no6(Lx, Ly, Lz):
    def cidx(x, y, z): return ((x%Lx)*Ly + (y%Ly))*Lz + (z%Lz)
    adj = [[] for _ in range(Lx*Ly*Lz)]
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                u = cidx(x,y,z)
                for dx,dy,dz in [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]:
                    adj[u].append(cidx(x+dx,y+dy,z+dz))
    # Search floor0 with exact pattern z0 = {(0,0),(1,2),(2,1),(3,3)}, plus 6 horizontal dimers
    f0_base = [((0,1),(0,2)), ((1,0),(1,1)), ((2,2),(2,3)), ((3,1),(3,2)), ((0,3),(1,3)), ((2,0),(3,0))]
    z_pos = [(0,0),(1,2),(2,1),(3,3)]
    # In floor 1, try z1 = shift of z0? In 4x4x4, white z-dimers connect z=1->2, gray connect z=0->1 and z=2->3!
    # Also try Lz=4 with f0, f1, f2, f3 shifted, and check if ANY pattern has 0 4-cycles and 0 6-cycles!
    for f0 in [f0_base]:
        # Test flipping parity of (0,0)-(0,1) vs z_pos!
        # No, test building a 4x4x2 tiling with z0 between 0-1 and z1 between 1-0:
        # On z=0, (0,0),(1,2),(2,1),(3,3) go z=0->1. Remaining 12 covered by f0.
        # On z=1, (0,0),(1,2),(2,1),(3,3) go z=1->0 (occupied). Wait: remaining 12 can be ANY matching of the complement!
        # Let's check 4-cycles on 4x4x4 (z=0->1 has z0, z=1->2 has z1, z=2->3 has z2, z=3->0 has z3):
        # On each floor z=0..3, 4 sites connect to z-1 and 4 sites connect to z+1, remaining 8 sites are 4 in-plane dimers!
        # That's literally Noflip4.png! Notice in Noflip4.png floor 0 has 8 small gray squares (connecting z=0 to z=1? Wait: 4x4 has 4 small squares? Count left panel of Noflip4.png:
        # Row 0: 2 small squares (x=0, x=4? Wait x=0,3,6!). It's 8x8 with 16 small squares = 4 per 4x4 quadrant, wait: row 0 has (0,0), (3,0), (6,0)? No, look again:
        # Left panel row 0: small(0), horiz(1-2), vert(3), small(4), vert(5), horiz(6-7) -> 8 cols!
        # Row 1: horiz(0-1), small(2), [vert3], horiz(4-5)? No, x=4 is small(0) then horiz? Wait x=5 is vert!
        # Okay skip transcribing png manually; let's just check whether an in-plane 4-cycle exists in ANY shift of z0/f0!
        pass
    # Quick exact check of 4-cycles and 6-cycles on 4x4x4 with purely horizontal staggered + vertical?
    # Wait: check a 3D tiling with x, y, AND z dimers! e.g. shift by (1,1,1):
    # What about L=6, dimer from (x,y,z) according to (x+y+z) mod 3:
    #   mod 0 -> +x, mod 1 -> +y, mod 2 -> +z (wait parity! B->W needs mod 2!)
    # Check ALL translationally invariant (2x2x2 unit cell) matchings on 6x6x6 for frozen4 and frozen6!
    # Wait: 2x2x2 has 8 vertices, only a few hundred matchings — instant!
    Lx = Ly = Lz = 6
    def idx6(x,y,z): return ((x%6)*6 + (y%6))*6 + (z%6)
    adj6 = [[idx6(x+dx,y+dy,z+dz) for dx,dy,dz in [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]]
            for x in range(6) for y in range(6) for z in range(6)]
    dirs = [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
    def idx2(x,y,z): return ((x%2)*2 + (y%2))*2 + (z%2)
    chosen = [None]*8
    f4 = 0; f6 = 0; f8 = 0
    seen_types = set()
    def bt2():
        nonlocal f4, f6, f8
        u = -1
        for i in range(8):
            if chosen[i] is None: u = i; break
        if u == -1:
            # check contains all 3 axes?
            axes = set(tuple(abs(c) for c in d) for d in chosen)
            key = tuple(sorted(chosen))
            if key in seen_types: return
            seen_types.add(key)
            # tile onto 6x6x6
            p = [-1]*(6**3)
            for i in range(8):
                iz = i%2; t=i//2; iy=t%2; ix=t//2
                dx, dy, dz = chosen[i]
                for tx in range(0, 6, 2):
                    for ty in range(0, 6, 2):
                        for tz in range(0, 6, 2):
                            a = idx6(tx+ix, ty+iy, tz+iz)
                            b = idx6(tx+ix+dx, ty+iy+dy, tz+iz+dz)
                            p[a] = b; p[b] = a
            if any(x == -1 for x in p): return
            # check cycles <= 8 starting from 2x2x2 corner (0..1)^3
            c = Counter()
            for x in range(2):
                for y in range(2):
                    for z in range(2):
                        st = idx6(x,y,z)
                        p0 = p[st]
                        def dfs(cur, depth, vis):
                            for nxt in adj6[cur]:
                                if nxt == p[cur]: continue
                                if nxt == st:
                                    if depth >= 3: c[depth+1] += 1
                                    continue
                                if depth + 3 <= 8 and nxt not in vis:
                                    pn = p[nxt]
                                    if pn not in vis:
                                        vis.add(nxt); vis.add(pn)
                                        dfs(pn, depth+2, vis)
                                        vis.remove(nxt); vis.remove(pn)
                        dfs(p0, 1, {st, p0})
            if 4 not in c:
                f4 += 1
                if 6 not in c:
                    f6 += 1
                    if 8 not in c:
                        f8 += 1
                    if len(axes) == 3 and f6 <= 10:
                        print(f"  3-axis 2x2x2 FROZEN(<=6) axes={len(axes)} c<=8={dict(sorted(c.items()))} chosen={chosen}")
            return
        iz = u%2; t=u//2; iy=t%2; ix=t//2
        for dx, dy, dz in dirs:
            v = idx2(ix+dx, iy+dy, iz+dz)
            if v == u or chosen[v] is not None: continue
            chosen[u] = (dx,dy,dz); chosen[v] = (-dx,-dy,-dz)
            bt2()
            chosen[u] = None; chosen[v] = None
    bt2()
    print(f"2x2x2 periodic on 6x6x6 (distinct patterns): frozen4={f4}, frozen6={f6}, frozen8={f8}")

search_cubic_no4_no6(4, 4, 4)
