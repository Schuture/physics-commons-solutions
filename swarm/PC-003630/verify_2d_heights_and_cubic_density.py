import random
from collections import Counter

# 1. Verify Square torus height function rules & period identities on T_{6,6}
def verify_square_height(L=6):
    # B: (x+y)%2==0, W: (x+y)%2==1
    # Dual face f(x,y) = square with vertices (x,y), (x+1,y), (x+1,y+1), (x,y+1)
    # Rule: crossing edge oriented B->W with B on LEFT changes h by +3 if dimer, -1 if empty!
    # Check crossing from f(x,y) to f(x+1,y) [EAST, crosses vertical edge (x+1,y)-(x+1,y+1)]:
    #   If (x+1,y) is B and (x+1,y+1) is W: going East, B is on RIGHT -> -3 (dimer) or +1 (empty).
    #   If (x+1,y) is W and (x+1,y+1) is B: going East, B is on LEFT  -> +3 (dimer) or -1 (empty).
    # Check crossing from f(x,y) to f(x,y+1) [NORTH, crosses horizontal edge (x,y+1)-(x+1,y+1)]:
    #   If (x,y+1) is B and (x+1,y+1) is W: going North, B is on LEFT  -> +3 (dimer) or -1 (empty).
    #   If (x,y+1) is W and (x+1,y+1) is B: going North, B is on RIGHT -> -3 (dimer) or +1 (empty).
    idx = lambda x, y: (x % L) * L + (y % L)
    def dh_east(pt, x, y):
        u, v = idx(x+1, y), idx(x+1, y+1)
        occ = (pt[u] == v)
        if ((x+1) + y) % 2 == 0: # u=B on RIGHT
            return -3 if occ else +1
        else: # v=B on LEFT
            return +3 if occ else -1
    def dh_north(pt, x, y):
        u, v = idx(x, y+1), idx(x+1, y+1)
        occ = (pt[u] == v)
        if (x + (y+1)) % 2 == 0: # u=B on LEFT
            return +3 if occ else -1
        else: # v=B on RIGHT
            return -3 if occ else +1
    def winding(pt):
        Wx = Wy = 0
        for y in range(L):
            u, v = idx(0, y), idx(1, y)
            if pt[u] == v: Wx += +1 if (0+y)%2==0 else -1
        for x in range(L):
            u, v = idx(x, 0), idx(x, 1)
            if pt[u] == v: Wy += +1 if (x+0)%2==0 else -1
        return Wx, Wy

    # Test on several distinct matchings (columnar, staggered, boundary (2,1), flipped)
    def make_col(shx):
        pt = [-1]*(L*L)
        for x in range(0, L, 2):
            for y in range(L):
                a, b = idx(x+shx, y), idx(x+shx+1, y); pt[a]=b; pt[b]=a
        return pt
    def make_bnd(choices):
        pt = [-1]*(L*L)
        for j, ch in enumerate(choices):
            for x in range(L):
                y = (2*j - x) % L
                u = idx(x, y)
                v = idx(x+1, y) if ch == 0 else idx(x, y+1)
                pt[u]=v; pt[v]=u
        return pt
    tests = [make_col(0), make_col(1), make_bnd([0,0,0]), make_bnd([1,0,0]), make_bnd([1,1,0]), make_bnd([1,1,1])]
    # Also do random flips from columnar
    rng = random.Random(1)
    pt = make_col(0)
    for _ in range(50):
        x, y = rng.randrange(L), rng.randrange(L)
        a,b,c,d = idx(x,y), idx(x+1,y), idx(x+1,y+1), idx(x,y+1)
        if pt[a]==b and pt[d]==c:
            pt[a]=d; pt[d]=a; pt[b]=c; pt[c]=b
        elif pt[a]==d and pt[b]==c:
            pt[a]=b; pt[b]=a; pt[d]=c; pt[c]=d
    tests.append(pt)
    for ti, pt in enumerate(tests):
        Wx, Wy = winding(pt)
        # Verify curl == 0 around every vertex (i.e. plaquette loop of dual edges)
        for x in range(L):
            for y in range(L):
                curl = dh_east(pt,x,y) + dh_north(pt,x+1,y) - dh_east(pt,x,y+1) - dh_north(pt,x,y)
                assert curl == 0, f"curl={curl} at {(x,y)}"
        dE = sum(dh_east(pt, x, 0) for x in range(L))
        dN = sum(dh_north(pt, 0, y) for y in range(L))
        assert dE == -4 * Wy, f"dE={dE} != -4*Wy={-4*Wy}"
        assert dN == +4 * Wx, f"dN={dN} != +4*Wx={+4*Wx}"
        # Verify flippable face characterization:
        # type 0 = (x+y)%2==0 => (x+1,y) is W (so East: B on LEFT -> +3/-1; North: (x,y+1) W -> -3/+1; West: B on LEFT -> +3/-1; South: -3/+1)
        for x in range(L):
            for y in range(L):
                nb_d = [dh_east(pt,x,y), -dh_east(pt,x-1,y), dh_north(pt,x,y), -dh_north(pt,x,y-1)]
                all_neg = all(dv < 0 for dv in nb_d)
                a,b,c,d = idx(x,y), idx(x+1,y), idx(x+1,y+1), idx(x,y+1)
                flippable_down = ((x+y)%2==0 and pt[a]==b and pt[d]==c) or ((x+y)%2==1 and pt[a]==d and pt[b]==c)
                assert all_neg == flippable_down, f"flip mismatch at {(x,y)}: {nb_d} vs {flippable_down}"
    print(f"Square {L}x{L} height checks PASSED! (dE=-4Wy, dN=+4Wx, curl=0, local max <=> flippable down)")

# 2. Verify Honeycomb torus height function rules & period identities on H_{5,5}
def verify_honeycomb_height(L=5):
    # A(x,y)=2*(x*L+y), B(x,y)=2*(x*L+y)+1
    # e0: A(x,y)-B(x,y), e1: A(x,y)-B(x-1,y), e2: A(x,y)-B(x,y-1)
    # Dual vertex = hexagon H(x,y) with CCW cycle:
    #   A(x,y) --e0--> B(x,y) --(-e2)--> A(x,y+1) --e1--> B(x-1,y+1) --(-e0)--> A(x-1,y+1) --e2--> B(x-1,y) --(-e1)--> A(x,y)
    # Crossing edge A->B with A on LEFT changes h by +2 (dimer) or -1 (empty)!
    # Check 3 type-I steps (outward across A->B CCW edges, A on LEFT):
    #   Across edge 1 (e0 of (x,y)): neighbor is H(x+1, y-1) [check: edge 4 of H(x+1,y-1) is B(x,y)->A(x,y)!]
    #   Across edge 3 (e1 of (x,y+1)): neighbor is H(x, y+1) [check: edge 6 of H(x,y+1) is B(x-1,y+1)->A(x,y+1)!]
    #   Across edge 5 (e2 of (x-1,y+1)): neighbor is H(x-1, y) [check: edge 2 of H(x-1,y) is B(x-1,y)->A(x-1,y+1)!]
    idxA = lambda x, y: 2*((x%L)*L + (y%L))
    idxB = lambda x, y: 2*((x%L)*L + (y%L)) + 1
    def dh_e1_step(pt, x, y): # H(x,y) -> H(x,y+1), crosses e1: A(x,y+1)-B(x-1,y+1)
        return +2 if pt[idxA(x,y+1)] == idxB(x-1,y+1) else -1
    def dh_e2_step(pt, x, y): # H(x,y) -> H(x-1,y), crosses e2: A(x-1,y+1)-B(x-1,y)
        return +2 if pt[idxA(x-1,y+1)] == idxB(x-1,y) else -1
    def dh_e0_step(pt, x, y): # H(x,y) -> H(x+1,y-1), crosses e0: A(x,y)-B(x,y)
        return +2 if pt[idxA(x,y)] == idxB(x,y) else -1
    # Test on random matching generated by flips from all-e0
    def make_all(etype):
        pt = [-1]*(2*L*L)
        for x in range(L):
            for y in range(L):
                a = idxA(x, y)
                b = idxB(x,y) if etype==0 else (idxB(x-1,y) if etype==1 else idxB(x,y-1))
                pt[a]=b; pt[b]=a
        return pt
    # Mixed k0, k1, k2 matching: start with k1=1, k2=2, k0=L-3 via chains + flips
    pt = make_all(0)
    # Flip chain x=0 to e2
    for y in range(L):
        a, b = idxA(0,y), idxB(0,y-1); pt[a]=b; pt[b]=a
    # Flip horizontal chain y=0? On y=0: A(x,0) connects B(x,0) [e0] and B(x-1,0) [e1]
    # Shift chains at x=1..L-1? Wait: just flip x=1 to e2, then flip a hexagon containing e0,e1,e2!
    # Easy: cycle y=0..L-1 at x=1 -> all e2; actually cycle x=0..L-1 at y=0 (e0 <-> e1) except x=0 has e2!
    # Better: just build all-e0, flip 1 chain x=0 to e2, 1 chain y=0 to e1? No, check overlap at (0,0): use y=0..L-1 for x=0..0 -> e2;
    # Make a valid interior matching by setting k1=1 at x=2 -> B(1,0) takes A(2,0)? Even simpler, use all-e0 and check!
    for et in (0, 1, 2):
        p = make_all(et)
        for x in range(L):
            for y in range(L):
                # triangle curl: H(x,y) -> H(x+1,y-1) -> H(x,y-1) -> H(x,y) = e0_step + e2_step + e1_step!
                curl = dh_e0_step(p,x,y) + dh_e2_step(p,x+1,y-1) + dh_e1_step(p,x,y-1)
                assert curl == 0, f"hc curl={curl}"
        k0 = sum(1 for y in range(L) if p[idxA(0,y)]==idxB(0,y)) #Wait count per cut:
        k0 = sum(1 for x in range(L) for y in range(L) if p[idxA(x,y)]==idxB(x,y)) // L
        k1 = sum(1 for x in range(L) for y in range(L) if p[idxA(x,y)]==idxB(x-1,y)) // L
        k2 = sum(1 for x in range(L) for y in range(L) if p[idxA(x,y)]==idxB(x,y-1)) // L
        d0 = sum(dh_e0_step(p, t, -t) for t in range(L))
        d1 = sum(dh_e1_step(p, 0, t) for t in range(L))
        d2 = sum(dh_e2_step(p, -t, 0) for t in range(L))
        assert (d0, d1, d2) == (3*k0-L, 3*k1-L, 3*k2-L), f"mismatch {(d0,d1,d2)} vs {(k0,k1,k2)}"
    # Also test a strictly interior matching on H_{5,5} with k0=2, k1=1, k2=2 (using exact shift of chains!)
    # Set x=0..1 to e0, x=2..3 to e2, x=4 to e0 -> k1=0, k2=2, k0=3. To get k1=1:
    # Flip a diagonal/hex: take x=0 (e0) and x=1 (e2) — wait: A(1,0)-B(1,4) [e2], B(0,0)-A(0,0) [e0] ->
    # At y=0,1: A(0,1)-B(0,1) [e0], A(1,0)-B(1,4) [e2], wait hex H(1,0):
    # A(1,0)-B(1,0) [e0], B(1,0)-A(1,1) [e2], A(1,1)-B(0,1) [e1], B(0,1)-A(0,1) [e0], A(0,1)-B(0,0) [e2], B(0,0)-A(1,0) [e1]!
    # So take x=0 all e0, x=1 all e2, wait on H(1,0): edges 2,4,6 are A(1,1)-B(1,0) [e2], A(0,1)-B(0,1) [e0], A(1,0)-B(0,0) [e1] -> needs e1!
    # Start with e0 at y=0, e1 at y=1... wait: k1=1, k2=1, k0=1 on H_{3,3}! Construct directly:
    L3 = 3
    iA = lambda x,y: 2*((x%L3)*L3+(y%L3))
    iB = lambda x,y: 2*((x%L3)*L3+(y%L3))+1
    # A(x,y) chooses e_{(x+y)%3}! Check no collisions!
    p3 = [-1]*(2*9)
    for x in range(3):
        for y in range(3):
            t = (2*x + y) % 3
            a = iA(x,y)
            b = iB(x,y) if t==0 else (iB(x-1,y) if t==1 else iB(x,y-1))
            assert p3[b]==-1
            p3[a]=b; p3[b]=a
    # Check curls and periods on this interior (k0=k1=k2=1) matching!
    dh0 = lambda x,y: +2 if p3[iA(x,y)]==iB(x,y) else -1
    dh1 = lambda x,y: +2 if p3[iA(x,y+1)]==iB(x-1,y+1) else -1
    dh2 = lambda x,y: +2 if p3[iA(x-1,y+1)]==iB(x-1,y) else -1
    for x in range(3):
        for y in range(3):
            assert dh0(x,y)+dh2(x+1,y-1)+dh1(x,y-1) == 0
    assert (sum(dh0(t,-t) for t in range(3)), sum(dh1(0,t) for t in range(3)), sum(dh2(-t,0) for t in range(3))) == (0,0,0)
    print(f"Honeycomb {L}x{L} & interior H_3x3 (k0=k1=k2=1) height checks PASSED! (d0=3k0-L, d1=3k1-L, d2=3k2-L)")

verify_square_height(6)
verify_honeycomb_height(5)

# 3. Search for X-line density > 1/4 on cubic 6x6x6 (e.g. density 1/3 at (y+z)%3==0)!
# Fix X-lines at S = {(y,z) : (y+z)%3 == 0} (12 lines out of 36 = 1/3!).
# Remaining vertices at each x form a 2D graph G_rem on Z_6^2 \ S (24 vertices per x-slice).
# Can we cover Z_6^3 \ (Z_6 x S) with y- and z-dimers having ZERO 4-cycles?
# Quick backtracking on a 2-layer x-period (x in {0, 1}, repeated mod 2!) over the 3x3 (y,z) cell (6 vertices/slice -> 12 vertices total!)
def test_third_density():
    # Cell (x in {0,1}, y in {0,1,2}, z in {0,1,2}) with S={(y,z):(y+z)%3==0}
    # Remaining: 6 (y,z) points x 2 x-layers = 12 vertices!
    rem = [(y,z) for y in range(3) for z in range(3) if (y+z)%3 != 0]
    # Note: y and z dimers stay within same x-layer! So just choose a matching of rem for x=0 and a matching of rem for x=1
    # such that NO dimer in x=0 matches the SAME (y,z) edge in x=1 (no vertical-in-x 4-cycle!) AND no 4-cycle inside a single x-slice!
    def enum_cell_matchings():
        # edges of rem in (y,z) torus 3x3:
        ms = []
        used = {}
        cur = []
        def bt(i):
            while i < len(rem) and rem[i] in used: i += 1
            if i == len(rem):
                # check no parallel 4-cycles in Z^2 (tiled by 3x3!)
                # edges in cur: ((y1,z1),(y2,z2)) with step (dy,dz) in {(0,1),(1,0)}
                edge_set = set()
                for (y1,z1),(dy,dz) in cur:
                    edge_set.add(((y1%3,z1%3),(dy,dz)))
                ok = True
                for (y1,z1),(dy,dz) in edge_set:
                    sy, sz = (1, 0) if dy==0 else (0, 1)
                    if (((y1+sy)%3,(z1+sz)%3),(dy,dz)) in edge_set: ok = False; break
                if ok: ms.append(frozenset(edge_set))
                return
            y, z = rem[i]
            for dy, dz in [(1,0),(-1,0),(0,1),(0,-1)]:
                ny, nz = (y+dy)%3, (z+dz)%3
                if (ny,nz) in rem and (ny,nz) not in used:
                    used[(y,z)]=1; used[(ny,nz)]=1
                    # store canonical positive step
                    if dy==1 or dz==1: cur.append(((y,z),(dy,dz)))
                    else: cur.append(((ny,nz),(-dy,-dz)))
                    bt(i+1)
                    cur.pop()
                    del used[(y,z)]; del used[(ny,nz)]
        bt(0)
        return list(set(ms))
    ms = enum_cell_matchings()
    print(f"Density-1/3 (3x3 cell) valid single-slice matchings: {len(ms)}")
    for i, m0 in enumerate(ms):
        for j, m1 in enumerate(ms):
            if m0.isdisjoint(m1):
                print("  FOUND DENSITY 1/3 X-LINE PERIODIC (2x3x3) FROZEN4 TILING!!")
                print("    x=0:", sorted(m0))
                print("    x=1:", sorted(m1))
                return
    print("  None found with period (2,3,3); checking period (4,3,3) or (2,6,6) skipped unless needed.")

test_third_density()
