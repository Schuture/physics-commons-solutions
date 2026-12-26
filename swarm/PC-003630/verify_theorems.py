#!/usr/bin/env python3
"""Finite checks for the constructions of PC-003630. See solution.md for proofs.

Verifies:
  1. Square torus height rules, period identities, and boundary frozenness (<=12).
  2. Honeycomb torus height rules, period identities, and local hexagon flips.
  3. Triangular torus exact 2x4 butterfly-only pattern across three orientations:
     zero homology-0 cycles <= 6, nonzero length-8 cycles, exact translate counts
     and Z_2 x Z_2 winding sectors matching exact dimer_enum runs.
  4. Cubic torus ell=4 constructions on the following even sizes:
     - Exact density-1/3 X-line family (6 | L) on L=6, 12, 18.
     - Patched X-line family with limiting density 1/3 (L = 6k+4, k>=1) on L=10, 16, 22, 28.
     - Patched X-line family with limiting density 1/3 (L = 6k+14, k>=0) on L=14, 20, 26, 32.
     - Exact density-1/4 X-line family (4 | L, background periods 2x4x4) on L=4, 8, 12.
     Tests signed cuts at zero and nonzero winding. See also verify_flux.py.
  5. Cubic torus ell=4,6,8,10 stacked staggered layers:
     - Exhaustive check of all 16 local (c0,d0,c1,d1) patterns on L=12 (H1=0 cycles <= 10).
     - Exact winding check for L=4, 6, 8, 10, 12 (W=(0,0,0) for 4|L; (+-L/2,+-L/2,0) for L=2 mod 4).
     - Explicit homology-0 12-cycle on L=12 and unlocking of 4,6,8-cycles upon flipping it.

Usage: python3 -B verify_theorems.py (leave assertions enabled)
"""
import math
import random
from collections import Counter


if not __debug__:
    raise RuntimeError('These checks require Python assertions. Run without -O.')


# ==============================================================================
# 1. SQUARE TORUS
# ==============================================================================
def verify_square():
    print("=== 1. SQUARE TORUS ===")
    L = 6
    idx = lambda x, y: (x % L) * L + (y % L)

    def dh_east(pt, x, y):
        u, v = idx(x + 1, y), idx(x + 1, y + 1)
        occ = (pt[u] == v)
        return (-3 if occ else 1) if ((x + 1 + y) % 2 == 0) else (3 if occ else -1)

    def dh_north(pt, x, y):
        u, v = idx(x, y + 1), idx(x + 1, y + 1)
        occ = (pt[u] == v)
        return (3 if occ else -1) if ((x + y + 1) % 2 == 0) else (-3 if occ else 1)

    def winding(pt):
        Wx = sum((1 if y % 2 == 0 else -1) for y in range(L) if pt[idx(0, y)] == idx(1, y))
        Wy = sum((1 if x % 2 == 0 else -1) for x in range(L) if pt[idx(x, 0)] == idx(x, 1))
        return Wx, Wy

    def make_col(shx):
        pt = [-1] * (L * L)
        for x in range(0, L, 2):
            for y in range(L):
                a, b = idx(x + shx, y), idx(x + shx + 1, y)
                pt[a] = b; pt[b] = a
        return pt

    def make_bnd(choices):
        pt = [-1] * (L * L)
        for j, ch in enumerate(choices):
            for x in range(L):
                y = (2 * j - x) % L
                u = idx(x, y)
                v = idx(x + 1, y) if ch == 0 else idx(x, y + 1)
                pt[u] = v; pt[v] = u
        return pt

    rng = random.Random(1)
    pt_rand = make_col(0)
    for _ in range(80):
        x, y = rng.randrange(L), rng.randrange(L)
        a, b, c, d = idx(x, y), idx(x + 1, y), idx(x + 1, y + 1), idx(x, y + 1)
        if pt_rand[a] == b and pt_rand[d] == c:
            pt_rand[a] = d; pt_rand[d] = a; pt_rand[b] = c; pt_rand[c] = b
        elif pt_rand[a] == d and pt_rand[b] == c:
            pt_rand[a] = b; pt_rand[b] = a; pt_rand[d] = c; pt_rand[c] = d

    tests = [make_col(0), make_col(1), make_bnd([0, 0, 0]), make_bnd([1, 0, 0]),
             make_bnd([1, 1, 0]), make_bnd([1, 1, 1]), pt_rand]
    for pt in tests:
        Wx, Wy = winding(pt)
        for x in range(L):
            for y in range(L):
                curl = dh_east(pt, x, y) + dh_north(pt, x + 1, y) - dh_east(pt, x, y + 1) - dh_north(pt, x, y)
                assert curl == 0
        assert sum(dh_east(pt, x, 0) for x in range(L)) == -4 * Wy
        assert sum(dh_north(pt, 0, y) for y in range(L)) == 4 * Wx
        for x in range(L):
            for y in range(L):
                nb = [dh_east(pt, x, y), -dh_east(pt, x - 1, y), dh_north(pt, x, y), -dh_north(pt, x, y - 1)]
                a, b, c, d = idx(x, y), idx(x + 1, y), idx(x + 1, y + 1), idx(x, y + 1)
                fl_dn = ((x + y) % 2 == 0 and pt[a] == b and pt[d] == c) or ((x + y) % 2 == 1 and pt[a] == d and pt[b] == c)
                assert all(v < 0 for v in nb) == fl_dn
    print(f"  Height checks passed on T_{{6,6}} ({len(tests)} matchings): curl=0, dE=-4Wy, dN=+4Wx, local-max<=>down-flippable.")

    verify_square_sector_examples()

    # Boundary T_{8,8}: check ALL k=0..4 (one representative each) have 0 H1=0 cycles <= 12
    L8 = 8
    idx8 = lambda x, y: (x % L8) * L8 + (y % L8)
    for k in range(5):
        choices = [1] * k + [0] * (L8 // 2 - k)
        pt = [-1] * (L8 * L8)
        for j, ch in enumerate(choices):
            for x in range(L8):
                y = (2 * j - x) % L8
                u = idx8(x, y)
                v = idx8(x + 1, y) if ch == 0 else idx8(x, y + 1)
                pt[u] = v; pt[v] = u
        # Verify exact winding (Wx, Wy)
        Wx = sum((1 if y % 2 == 0 else -1) for y in range(L8) if pt[idx8(0, y)] == idx8(1, y))
        Wy = sum((1 if x % 2 == 0 else -1) for x in range(L8) if pt[idx8(x, 0)] == idx8(x, 1))
        assert abs(Wx) + abs(Wy) == L8 // 2 and abs(Wx) == L8 // 2 - k
        # Translation by (1,-1) preserves this matching. Check black roots at x=0,1.
        h0 = Counter(); hw = Counter()
        def step(u, v):
            ux, uy = u // L8, u % L8; vx, vy = v // L8, v % L8
            def d1(a, b):
                d = b - a
                return -1 if d == L8 - 1 else (1 if d == -(L8 - 1) else d)
            return d1(ux, vx), d1(uy, vy)
        for x0 in (0, 1):
            for y0 in range(L8):
                if (x0 + y0) % 2 != 0: continue
                st = idx8(x0, y0); p0 = pt[st]; d0 = step(st, p0)
                def dfs(cur, depth, dx, dy, vis):
                    cx, cy = cur // L8, cur % L8
                    for sx, sy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                        nxt = idx8(cx + sx, cy + sy)
                        if nxt == pt[cur]: continue
                        if nxt == st:
                            if depth >= 3:
                                if (dx + sx, dy + sy) == (0, 0): h0[depth + 1] += 1
                                else: hw[depth + 1] += 1
                            continue
                        if depth + 3 <= 12 and nxt not in vis:
                            pn = pt[nxt]
                            if pn not in vis:
                                sd = step(nxt, pn)
                                vis.add(nxt); vis.add(pn)
                                dfs(pn, depth + 2, dx + sx + sd[0], dy + sy + sd[1], vis)
                                vis.remove(nxt); vis.remove(pn)
                dfs(p0, 1, d0[0], d0[1], {st, p0})
        assert not h0, f"Square 8x8 boundary k={k} had H1=0 cycle: {h0}"
        print(f"  Boundary T_{{8,8}} k={k} W=({Wx},{Wy}): H1=0 cycles<=12 = {{}}, H1!=0 cycles<=12 (from x=0,1 B) = {dict(sorted(hw.items()))}")


# ==============================================================================
# Square winding examples
# ==============================================================================
def verify_square_sector_examples():
    """Round the affine function of Section 3.1 using exact integer arithmetic."""
    count = 0
    for width, height in ((4,4), (4,6), (6,6), (6,8), (8,8), (8,10)):
        denom = width*height
        for wx in range(-height//2, height//2+1):
            for wy in range(-width//2, width//2+1):
                if 2*(abs(wx)*width+abs(wy)*height) >= denom:
                    continue
                # Reference residues at face (x,y) for a columnar matching.
                def rounded(x,y):
                    r = ((0,1),(3,2))[x%2][y%2]
                    a, b = -4*wy*height, 4*wx*width
                    target = a*x+b*y + (abs(a)-denom)*((x+y)%2)
                    return 4*((target-denom*r)//(4*denom)) + r

                covered = set()
                sx = sy = 0
                for x in range(width):
                    for y in range(height):
                        h = rounded(x,y)
                        sign = (-1)**(x+y)
                        east = sign*(rounded(x+1,y)-h)
                        north = -sign*(rounded(x,y+1)-h)
                        assert east in (-1,3) and north in (-1,3)
                        for value,X,Y,dx,dy in ((east,x+1,y,0,1),(north,x,y+1,1,0)):
                            if value != 3:
                                continue
                            u = X%width,Y%height
                            v = (X+dx)%width,(Y+dy)%height
                            assert u not in covered and v not in covered
                            covered.update((u,v))
                            sx += (-1)**(X+Y)*dx
                            sy += (-1)**(X+Y)*dy
                assert len(covered)==denom and (sx,sy)==(width*wx,height*wy)
                count += 1
    print(f"  Rounded heights realize all {count} strict-interior examples on six rectangles.")


# 2. Honeycomb torus
def verify_honeycomb():
    print("\n=== 2. HONEYCOMB TORUS ===")
    for L in range(2, 9):
        iA = lambda x, y: 2 * ((x % L) * L + (y % L))
        iB = lambda x, y: 2 * ((x % L) * L + (y % L)) + 1

        def check_hc_pt(pt, tag):
            dh0 = lambda x, y: 2 if pt[iA(x, y)] == iB(x, y) else -1
            dh1 = lambda x, y: 2 if pt[iA(x, y + 1)] == iB(x - 1, y + 1) else -1
            dh2 = lambda x, y: 2 if pt[iA(x - 1, y + 1)] == iB(x - 1, y) else -1
            for x in range(L):
                for y in range(L):
                    assert dh0(x, y) + dh2(x + 1, y - 1) + dh1(x, y - 1) == 0
                    assert dh0(x, y) + dh1(x + 1, y - 1) + dh2(x + 1, y) == 0
            k0 = sum(1 for x in range(L) for y in range(L) if pt[iA(x, y)] == iB(x, y)) // L
            k1 = sum(1 for x in range(L) for y in range(L) if pt[iA(x, y)] == iB(x - 1, y)) // L
            k2 = sum(1 for x in range(L) for y in range(L) if pt[iA(x, y)] == iB(x, y - 1)) // L
            d0 = sum(dh0(t, -t) for t in range(L))
            d1 = sum(dh1(0, t) for t in range(L))
            d2 = sum(dh2(-t, 0) for t in range(L))
            assert (d0, d1, d2) == (3 * k0 - L, 3 * k1 - L, 3 * k2 - L), (d0, d1, d2, k0, k1, k2)
            # Check that a local maximum allows the lowering hexagon flip.
            for x in range(L):
                for y in range(L):
                    nb = [dh0(x, y), dh1(x, y), dh2(x, y),
                          -dh0(x - 1, y + 1), -dh1(x, y - 1), -dh2(x + 1, y)]
                    fl_dn = (pt[iA(x, y)] != iB(x, y) and pt[iA(x, y + 1)] != iB(x - 1, y + 1) and pt[iA(x - 1, y + 1)] != iB(x - 1, y)
                             and pt[iA(x - 1, y + 1)] == iB(x - 1, y + 1) and pt[iA(x, y)] == iB(x - 1, y) and pt[iA(x, y + 1)] == iB(x, y))
                    assert all(v < 0 for v in nb) == fl_dn, f"hc flip mismatch ({tag}) at {(x,y)}: {nb} vs {fl_dn}"
            return (k0, k1, k2), (d0, d1, d2)

        # The residue construction in Section 4 realizes every integer triple.
        tested = 0
        for k1 in range(L+1):
            for k2 in range(L-k1+1):
                pt = [-1] * (2*L*L)
                for x in range(L):
                    for y in range(L):
                        r = (k2*x - k1*y) % L
                        a = iA(x,y)
                        b = iB(x-int(k2 <= r < k1+k2), y-int(r < k2))
                        assert pt[a] == pt[b] == -1
                        pt[a], pt[b] = b, a
                ks, ds = check_hc_pt(pt, f"L={L}, k1={k1}, k2={k2}")
                assert ks == (L-k1-k2,k1,k2)
                assert ds == tuple(3*k-L for k in ks)
                tested += 1
        print(f"  H_{{{L},{L}}}: {tested} triples realized. Curl, periods and hexagon flips checked.")


# ==============================================================================
# 3. TRIANGULAR TORUS (EXACT 2x4 BUTTERFLY-ONLY PATTERN, ALL 3 ORIENTATIONS)
# ==============================================================================
def verify_triangular():
    print("\n=== 3. TRIANGULAR TORUS (2x4 BUTTERFLY, THREE ORIENTATIONS) ===")
    # Basis vectors e1=(1,0), e2=(0,1), e3=(-1,1). 60 degree rotation R: (x,y) -> (-y, x+y).
    # Verify R(1,0)=(0,1), R(0,1)=(-1,1), R(-1,1)=(-1,0)=-e1.
    def rot(p, r):
        x, y = p
        for _ in range(r):
            x, y = -y, x + y
        return x, y

    base_edges = [((0, 0), (0, 1)), ((0, 2), (1, 1)), ((0, 3), (-1, 4)), ((1, 2), (1, 3))]
    base_p1, base_p2 = (2, 0), (0, 4)
    dirs = [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]

    def build_orient(Lx, Ly, r, sx, sy):
        # Check periodicity of lattice generated by p1, p2 inside Z_{Lx} x Z_{Ly}
        p1 = rot(base_p1, r); p2 = rot(base_p2, r)
        # Check (Lx, 0) and (0, Ly) lie in Z*p1 + Z*p2!
        det = p1[0] * p2[1] - p1[1] * p2[0]
        assert abs(det) == 8
        for vx, vy in ((Lx, 0), (0, Ly)):
            num1 = vx * p2[1] - vy * p2[0]
            num2 = p1[0] * vy - p1[1] * vx
            if num1 % det != 0 or num2 % det != 0:
                return None
        # Generate all coset reps in [0, Lx) x [0, Ly)
        idx = lambda x, y: (x % Lx) * Ly + (y % Ly)
        pt = [-1] * (Lx * Ly)
        # Enumerate the subgroup of shifts mod (Lx, Ly).
        seen = {(0, 0)}
        q = [(0, 0)]
        while q:
            cx, cy = q.pop()
            for dx, dy in (p1, p2, (-p1[0], -p1[1]), (-p2[0], -p2[1])):
                nx, ny = (cx + dx) % Lx, (cy + dy) % Ly
                if (nx, ny) not in seen:
                    seen.add((nx, ny)); q.append((nx, ny))
        assert len(seen) == Lx * Ly // 8
        for bx, by in seen:
            for a, b in base_edges:
                a1 = rot(a, r); b1 = rot(b, r)
                u = idx(bx + a1[0] + sx, by + a1[1] + sy)
                v = idx(bx + b1[0] + sx, by + b1[1] + sy)
                assert pt[u] == -1 and pt[v] == -1
                pt[u] = v; pt[v] = u
        assert all(p != -1 for p in pt)
        return tuple(pt)

    def tri_winding(Lx, Ly, pt):
        idx = lambda x, y: (x % Lx) * Ly + (y % Ly)
        wx = wy = 0
        for x in range(Lx):
            for y in range(Ly):
                u = idx(x, y)
                for dx, dy, cx, cy in ((1, 0, int(x == Lx - 1), 0),
                                       (0, 1, 0, int(y == Ly - 1)),
                                       (1, -1, int(x == Lx - 1), int(y == 0))):
                    if pt[u] == idx(x + dx, y + dy):
                        wx ^= cx; wy ^= cy
        return (wx, wy)

    # Check every alternating walk of 2 or 3 (dimer, empty edge) pairs
    # in the infinite template. Repeated vertices are allowed here.
    partner_dir = ((0, 1), (0, -1), (1, -1), (-1, 1))
    for pairs in (2, 3):
        trials = returns = 0
        for q0 in range(4):
            steps = [(0, 0)]
            for _ in range(pairs):
                moved = []
                for x, y in steps:
                    dx, dy = partner_dir[(q0 + y - 2 * x) % 4]
                    for ex, ey in dirs:
                        if (ex, ey) != (-dx, -dy):
                            moved.append((x + dx + ex, y + dy + ey))
                steps = moved
            trials += len(steps)
            returns += steps.count((0, 0))
        assert trials == 4 * 5**pairs and returns == 0
        print(f"  Plane, length {2*pairs}: {trials} alternating walks, {returns} closed.")

    # Section 5.1 gives a same-sector state with an active lozenge.
    loop = [(0, 0), (0, 1), (0, 2), (1, 1), (2, 1), (2, 0), (2, -1), (1, 0)]
    lozenge = [(0, 1), (0, 2), (-1, 3), (-1, 2)]

    def test_witness(Lx, Ly, r, pt):
        def project(cycle):
            vertices = []
            for v, nxt in zip(cycle, cycle[1:] + cycle[:1]):
                x, y = rot(v, r)
                a, b = rot(nxt, r)
                assert (a - x, b - y) in dirs
                vertices.append((x % Lx) * Ly + y % Ly)
            assert len(vertices) == len(set(vertices))
            return vertices

        c = project(loop)
        new = list(pt)
        for i, (a, b) in enumerate(zip(c, c[1:] + c[:1])):
            assert (pt[a] == b) == (i % 2 == 0)
            if i % 2 == 1:
                new[a] = b
                new[b] = a
        assert tri_winding(Lx, Ly, pt) == tri_winding(Lx, Ly, new)
        h = project(lozenge)
        assert new[h[0]] == h[1] and new[h[2]] == h[3]
        assert pt[h[2]] == h[3] and pt[h[0]] != h[1]

    def verify_crossings(Lx, Ly, r, pt):
        # Count each actual dimer crossing of each cut, before mod 2.
        xs, ys = [0] * Lx, [0] * Ly
        for u, v in enumerate(pt):
            x, y = divmod(u, Ly)
            a, b = divmod(v, Ly)
            assert pt[v] == u and ((a-x) % Lx, (b-y) % Ly) in {
                (dx % Lx, dy % Ly) for dx, dy in dirs}
            xs[x] += (a == (x + 1) % Lx)
            ys[y] += (b == (y + 1) % Ly)
        cx, cy = ((Ly//4, Lx//2), (Ly//2, Lx//4), (Ly//4, Lx//4))[r]
        assert set(xs) == {cx} and set(ys) == {cy}, (Lx, Ly, r, xs, ys)
        assert tri_winding(Lx, Ly, pt) == (cx % 2, cy % 2)

    def check_cycles(Lx, Ly, pt, max_len=8):
        idx = lambda x, y: (x % Lx) * Ly + (y % Ly)
        def step(u, v):
            ux, uy = u // Ly, u % Ly; vx, vy = v // Ly, v % Ly
            def d1(a, b, m):
                d = b - a
                return -1 if d == m - 1 else (1 if d == -(m - 1) else d)
            return d1(ux, vx, Lx), d1(uy, vy, Ly)
        h0 = Counter(); hw = Counter()
        for st in range(Lx * Ly):
            p0 = pt[st]
            if p0 < st: continue
            d0 = step(st, p0)
            def dfs(cur, depth, dx, dy, vis):
                cx, cy = cur // Ly, cur % Ly
                for sx, sy in dirs:
                    nxt = idx(cx + sx, cy + sy)
                    if nxt == pt[cur]: continue
                    if nxt == st:
                        if depth >= 3:
                            if (dx + sx, dy + sy) == (0, 0): h0[depth + 1] += 1
                            else: hw[depth + 1] += 1
                        continue
                    if depth + 3 <= max_len and nxt not in vis and nxt > st:
                        pn = pt[nxt]
                        if pn not in vis and pn > st:
                            sd = step(nxt, pn)
                            vis.add(nxt); vis.add(pn)
                            dfs(pn, depth + 2, dx + sx + sd[0], dy + sy + sd[1], vis)
                            vis.remove(nxt); vis.remove(pn)
            dfs(p0, 1, d0[0], d0[1], {st, p0})
        return dict(sorted(h0.items())), dict(sorted(hw.items()))

    sizes = [(4, 4), (4, 6), (4, 8), (6, 4), (6, 6), (6, 8), (8, 4),
             (8, 6), (8, 8), (12, 12), (32, 32), (32, 34), (34, 34),
             (34, 36), (36, 36), (38, 38)]
    for Lx, Ly in sizes:
        all_states = set()
        sector_counts = Counter()
        orient_info = []
        for r in (0, 1, 2):
            fits = (Ly % 4 == 0, Lx % 4 == 0, Ly % 4 == Lx % 4 == 0)[r]
            ostates = set()
            for sx in range(4):
                for sy in range(4):
                    pt = build_orient(Lx, Ly, r, sx, sy)
                    assert (pt is not None) == fits
                    if pt is not None:
                        ostates.add(pt)
            if not fits:
                continue
            assert len(ostates) == 4 and all_states.isdisjoint(ostates)
            sample = build_orient(Lx, Ly, r, 0, 0)
            test_witness(Lx, Ly, r, sample)
            # The test is on templates only, never the entire large torus graph.
            if max(Lx, Ly) <= 12:
                h0, _ = check_cycles(Lx, Ly, sample, max_len=8)
                assert set(h0) == {8} and h0[8] > 0, (Lx, Ly, r, h0)
            for pt in ostates:
                verify_crossings(Lx, Ly, r, pt)
            ws = Counter(tri_winding(Lx, Ly, pt) for pt in ostates)
            assert len(ws) == 1
            orient_info.append(f"r={r}:{len(ostates)}@{next(iter(ws))}")
            all_states.update(ostates)
            sector_counts.update(ws)
        if Lx == Ly:
            expected = {0: (12, 0, 0, 0), 4: (0, 4, 4, 4)}.get(Lx % 8, (0, 0, 0, 0))
            actual = tuple(sector_counts[x, y] for x in (0, 1) for y in (0, 1))
            assert actual == expected, (Lx, actual, expected)
        print(f"  Tri {Lx}x{Ly}: {len(all_states)} templates, "
              f"sectors={dict(sorted(sector_counts.items()))}  {', '.join(orient_info)}".rstrip())


# ==============================================================================
# 4. CUBIC TORUS ell=4 AREA-LAW LOWER BOUNDS (ALL EVEN L >= 4)
# ==============================================================================
# Exact seam & corner gadgets for patched density-1/3 families:
S_S = {(1, 1), (3, 1)}
M0_S = {((0, 0), 'z'), ((1, 2), 'z'), ((2, 0), 'y'), ((2, 1), 'z')}
M1_S = {((0, 0), 'y'), ((0, 1), 'z'), ((1, 2), 'y'), ((2, 0), 'z'), ((3, 2), 'z')}
CM0 = [((4, 3), (3, 3)), ((0, 0), (0, 1)), ((0, 2), (1, 2)), ((1, 4), (1, 3)),
       ((1, 1), (2, 1)), ((2, 0), (3, 0)), ((2, 2), (2, 3)), ((3, 1), (3, 2))]
CM1 = [((4, 1), (3, 1)), ((0, 0), (1, 0)), ((0, 2), (0, 3)), ((1, 1), (1, 2)),
       ((1, 3), (2, 3)), ((2, 0), (2, 1)), ((2, 2), (3, 2)), ((3, 4), (3, 3))]


def check_cubic_n4_and_W(L, pt):
    idx = lambda x, y, z: ((x % L) * L + (y % L)) * L + (z % L)
    assert len(pt) == L**3
    n4 = 0
    for u in range(L ** 3):
        p = pt[u]
        assert 0 <= p < len(pt) and pt[p] == u
        if p < u: continue
        ux, uy, uz = u // (L * L), (u // L) % L, u % L
        px, py, pz = p // (L * L), (p // L) % L, p % L
        delta = tuple((b - a) % L for a, b in ((ux, px), (uy, py), (uz, pz)))
        assert delta.count(0) == 2 and max(delta) in (1, L-1)
        if (ux + 1) % L == px or (ux - 1) % L == px:
            shifts = ((0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1))
        elif (uy + 1) % L == py or (uy - 1) % L == py:
            shifts = ((1, 0, 0), (-1, 0, 0), (0, 0, 1), (0, 0, -1))
        else:
            shifts = ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0))
        for sx, sy, sz in shifts:
            if pt[idx(ux + sx, uy + sy, uz + sz)] == idx(px + sx, py + sy, pz + sz):
                n4 += 1
    assert n4 == 0, f"L={L}: found {n4 // 2} active plaquettes"
    Wxs, Wys, Wzs = set(), set(), set()
    for c0 in range(L):
        wx = wy = wz = 0
        for a in range(L):
            for b in range(L):
                if pt[idx(c0, a, b)] == idx(c0 + 1, a, b): wx += 1 if (c0 + a + b) % 2 == 0 else -1
                if pt[idx(a, c0, b)] == idx(a, c0 + 1, b): wy += 1 if (a + c0 + b) % 2 == 0 else -1
                if pt[idx(a, b, c0)] == idx(a, b, c0 + 1): wz += 1 if (a + b + c0) % 2 == 0 else -1
        Wxs.add(wx); Wys.add(wy); Wzs.add(wz)
    return Wxs, Wys, Wzs


def check_2layer_n4_and_W(L, S_all, m0_edges, m1_edges):
    """Check the complement on the two slice types and the independent line sites.
    The two slices describe the period in x, not a separate length-2 torus.
    """
    idx2 = lambda x, y, z: ((x % 2) * L + (y % L)) * L + (z % L)
    pt2 = [-1] * (2 * L * L)
    for x, edges in ((0, m0_edges), (1, m1_edges)):
        for (y1, z1), (y2, z2) in edges:
            assert ((y2-y1) % L, (z2-z1) % L) in ((1, 0), (0, 1), (L-1, 0), (0, L-1))
            u, v = idx2(x, y1, z1), idx2(x, y2, z2)
            assert pt2[u] == -1 and pt2[v] == -1, f"L={L}: collision at x={x} {(y1,z1)}-{(y2,z2)}"
            pt2[u] = v; pt2[v] = u
    for x in (0, 1):
        emp = {(y, z) for y in range(L) for z in range(L) if pt2[idx2(x, y, z)] == -1}
        assert emp == S_all, f"L={L}: empty != S_all at x={x}"
    for y, z in S_all:
        for dy, dz in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            assert ((y + dy) % L, (z + dz) % L) not in S_all
    for u in range(2 * L * L):
        p = pt2[u]
        if p == -1 or p < u: continue
        ux, uy, uz = u // (L * L), (u // L) % L, u % L
        px, py, pz = p // (L * L), (p // L) % L, p % L
        shifts = ((1, 0, 0), (0, 0, 1), (0, 0, -1)) if uy != py else ((1, 0, 0), (0, 1, 0), (0, -1, 0))
        for sx, sy, sz in shifts:
            assert pt2[idx2(ux + sx, uy + sy, uz + sz)] != idx2(px + sx, py + sy, pz + sz)
    wys = {sum((1 if (x + c0 + z) % 2 == 0 else -1) for x in (0, 1) for z in range(L) if pt2[idx2(x, c0, z)] == idx2(x, c0 + 1, z)) for c0 in range(L)}
    wzs = {sum((1 if (x + y + c0) % 2 == 0 else -1) for x in (0, 1) for y in range(L) if pt2[idx2(x, y, c0)] == idx2(x, y, c0 + 1)) for c0 in range(L)}
    b = sum(1 for y, z in S_all if (y + z) % 2 == 0)
    w = len(S_all) - b
    assert wys == {0} and wzs == {0} and b == w, (L, wys, wzs, b, w)
    # Return crossings at y=0->1 as a diagnostic.
    y0_cross = [(x, z, 1 if (x + z) % 2 == 0 else -1) for x in (0, 1) for z in range(L) if pt2[idx2(x, 0, z)] == idx2(x, 1, z)]
    return len(S_all), b, w, y0_cross


def build_third_full(L, a_dict):
    assert L % 6 == 0
    idx = lambda x, y, z: ((x % L) * L + (y % L)) * L + (z % L)
    pt = [-1] * (L ** 3)
    for y in range(L):
        for z in range(L):
            r = (y + z) % 3
            if r == 0:
                ph = a_dict[(y, z)]
                for x in range(0, L, 2):
                    u, v = idx(x + ph, y, z), idx(x + ph + 1, y, z)
                    pt[u] = v; pt[v] = u
            elif r == 1:
                for x in range(L):
                    if x % 2 == 0:
                        u, v = idx(x, y, z), idx(x, y + 1, z)
                    else:
                        u, v = idx(x, y, z), idx(x, y, z + 1)
                    pt[u] = v; pt[v] = u
    assert all(p != -1 for p in pt)
    return pt


def build_patched_2layer(L, seams):
    in_s = {(s + d) % L for s in seams for d in range(4)}
    phase = [None] * L
    for i, s in enumerate(seams):
        cur = (s + 4) % L
        nxt = seams[(i + 1) % len(seams)]
        cnt = 0
        while cur != nxt:
            phase[cur] = cnt % 3
            cur = (cur + 1) % L; cnt += 1
        assert cnt % 3 == 0 and cnt >= 3
    S_all = set()
    m0 = []; m1 = []
    for y in range(L):
        if y in in_s: continue
        for z in range(L):
            if z in in_s: continue
            r = (phase[y] + phase[z]) % 3
            if r == 0: S_all.add((y, z))
            elif r == 1:
                m0.append(((y, z), ((y + 1) % L, z)))
                m1.append(((y, z), (y, (z + 1) % L)))
    # y-seams
    for ys in seams:
        for i, zs in enumerate(seams):
            cur = (zs + 4) % L
            nxt = seams[(i + 1) % len(seams)]
            while cur != nxt:
                z0 = cur
                m0.append((((ys + 3) % L, (z0 + 2) % L), ((ys + 4) % L, (z0 + 2) % L)))
                for dy, dz in S_S: S_all.add(((ys + dy) % L, (z0 + dz) % L))
                for (dy, dz), d in M0_S:
                    if d == 'y': m0.append((((ys + dy) % L, (z0 + dz) % L), ((ys + dy + 1) % L, (z0 + dz) % L)))
                    else: m0.append((((ys + dy) % L, (z0 + dz) % L), ((ys + dy) % L, (z0 + dz + 1) % L)))
                for (dy, dz), d in M1_S:
                    if d == 'y': m1.append((((ys + dy) % L, (z0 + dz) % L), ((ys + dy + 1) % L, (z0 + dz) % L)))
                    else: m1.append((((ys + dy) % L, (z0 + dz) % L), ((ys + dy) % L, (z0 + dz + 1) % L)))
                cur = (cur + 3) % L
    # z-seams (transpose y<->z, swap m0<->m1)
    for zs in seams:
        for i, ys in enumerate(seams):
            cur = (ys + 4) % L
            nxt = seams[(i + 1) % len(seams)]
            while cur != nxt:
                y0 = cur
                m1.append((((y0 + 2) % L, (zs + 3) % L), ((y0 + 2) % L, (zs + 4) % L)))
                for dz, dy in S_S: S_all.add(((y0 + dy) % L, (zs + dz) % L))
                for (dz, dy), d in M0_S:
                    if d == 'y': m1.append((((y0 + dy) % L, (zs + dz) % L), ((y0 + dy) % L, (zs + dz + 1) % L)))
                    else: m1.append((((y0 + dy) % L, (zs + dz) % L), ((y0 + dy + 1) % L, (zs + dz) % L)))
                for (dz, dy), d in M1_S:
                    if d == 'y': m0.append((((y0 + dy) % L, (zs + dz) % L), ((y0 + dy) % L, (zs + dz + 1) % L)))
                    else: m0.append((((y0 + dy) % L, (zs + dz) % L), ((y0 + dy + 1) % L, (zs + dz) % L)))
                cur = (cur + 3) % L
    # corners
    for ys in seams:
        for zs in seams:
            for (r1, s1), (r2, s2) in CM0:
                m0.append((((ys + r1) % L, (zs + s1) % L), ((ys + r2) % L, (zs + s2) % L)))
            for (r1, s1), (r2, s2) in CM1:
                m1.append((((ys + r1) % L, (zs + s1) % L), ((ys + r2) % L, (zs + s2) % L)))
    return S_all, m0, m1


def build_quarter_full(L, a_dict):
    assert L % 4 == 0
    idx = lambda x, y, z: ((x % L) * L + (y % L)) * L + (z % L)
    pt = [-1] * (L ** 3)
    def set_e(x1, y1, z1, x2, y2, z2):
        u, v = idx(x1, y1, z1), idx(x2, y2, z2)
        assert pt[u] == -1 and pt[v] == -1
        pt[u] = v; pt[v] = u
    for z in range(L):
        if z % 2 == 0:
            z2 = (z // 2) % 2
            for y in range(L):
                if (y - z2) % 2 == 1:
                    ph = a_dict[(y, z)]
                    for x in range(0, L, 2):
                        set_e(x + ph, y, z, x + ph + 1, y, z)
                else:
                    t = ((y - z2) // 2 + z2) % 2
                    for x in range(L):
                        dz = -1 if (x + t) % 2 == 0 else 1
                        set_e(x, y, z, x, y, z + dz)
        else:
            z2 = ((z - 1) // 2) % 2
            for x in range(L):
                for y in range(0, L, 2):
                    if (x + y // 2 + z2) % 2 == 0:
                        set_e(x, y, z, x, y + 1, z)
    assert all(p != -1 for p in pt)
    return pt


def build_patched_full(L, S, m0, m1, phases):
    """Lift the two transverse matchings to L slices and add the chosen lines."""
    pt = [-1] * L**3

    def put(u, v):
        assert pt[u] == pt[v] == -1 and u != v
        pt[u], pt[v] = v, u

    for x in range(L):
        left = x * L * L
        for (y, z), (yy, zz) in (m1 if x % 2 else m0):
            put(left + y * L + z, left + yy * L + zz)
        for y, z in S:
            if x % 2 == phases[y, z]:
                put(left + y * L + z, ((x + 1) % L) * L * L + y * L + z)
    assert -1 not in pt
    return pt


def line_family(L, kind):
    """Return the sorted set of line sites and a full matching constructor."""
    if kind == "third":
        assert L % 6 == 0
        keys = [(y, z) for y in range(L) for z in range(L) if (y+z) % 3 == 0]
        assert len(keys) == L**2 // 3
        return keys, lambda phases: build_third_full(L, phases)
    if kind == "quarter":
        assert L % 4 == 0
        keys = [(y, z) for y in range(L) for z in range(0, L, 2)
                if (y - z//2) % 2 == 1]
        assert len(keys) == L**2 // 4
        return keys, lambda phases: build_quarter_full(L, phases)
    if kind == "one seam":
        assert L >= 10 and L % 6 == 4
        seams = [L-4]
    else:
        assert kind == "two seams" and L >= 14 and L % 6 == 2
        seams = [3, L-4]
    S, m0, m1 = build_patched_2layer(L, seams)
    count, _, _, _ = check_2layer_n4_and_W(L, S, m0, m1)
    assert count == L * (L-4*len(seams)) // 3
    return sorted(S), lambda phases: build_patched_full(L, S, m0, m1, phases)


def line_prediction(phases):
    """Predict the flux via line orientations. Compare with actual cuts separately."""
    n_plus = sum((y + z + a) % 2 == 0 for (y, z), a in phases.items())
    n_minus = len(phases) - n_plus
    assert (n_plus - n_minus) % 2 == 0
    return (n_plus - n_minus) // 2


def phases_for_flux(keys, wx):
    assert len(keys) % 2 == 0 and abs(wx) <= len(keys)//2
    positive = len(keys)//2 + wx
    return {(y, z): (y + z + int(i >= positive)) % 2
            for i, (y, z) in enumerate(keys)}


def verify_cubic_ell4():
    print("\n=== 4A. CUBIC TORUS, NO ACTIVE PLAQUETTES AND SIGNED CUT FLUXES ===")
    rng = random.Random(2026)
    groups = [("third", (6, 12, 18)), ("one seam", (10, 16, 22, 28)),
              ("two seams", (14, 20, 26, 32)), ("quarter", (4, 8, 12))]
    for kind, sizes in groups:
        for L in sizes:
            keys, build = line_family(L, kind)
            s = len(keys)
            assert sum((-1)**(y+z) for y, z in keys) == 0
            # Measure every cut in all directions on the full periodic graph.
            for target in (0, 1, -1, s//2, -s//2):
                phases = phases_for_flux(keys, target)
                assert line_prediction(phases) == target
                assert check_cubic_n4_and_W(L, build(phases)) == ({target}, {0}, {0})
            phases = {k: rng.randrange(2) for k in keys}
            measured = check_cubic_n4_and_W(L, build(phases))
            assert measured == ({line_prediction(phases)}, {0}, {0})
            print(f"  {kind:9} L={L:2d}, s={s:3d}, Wx=0,+/-1,+/-{s//2}, "
                  f"random Wx={line_prediction(phases):3d}, Wy=Wz=0, "
                  f"count at zero={math.comb(s, s//2)}")


# ==============================================================================
# 5. CUBIC TORUS ell=4,6,8,10 STACKED STAGGERED LAYERS
# ==============================================================================
def build_staggered(L, c_vec, d_vec):
    idx = lambda x, y, z: ((x % L) * L + (y % L)) * L + (z % L)
    pt = [-1] * (L ** 3)
    for z in range(L):
        k = z // 2
        if z % 2 == 0:
            c = c_vec[k]
            for x in range(L):
                for y in range(L):
                    if (x + y) % 2 == c:
                        u, v = idx(x, y, z), idx(x + 1, y, z); pt[u] = v; pt[v] = u
        else:
            d = d_vec[k]
            for x in range(L):
                for y in range(L):
                    if (x + y) % 2 == d:
                        u, v = idx(x, y, z), idx(x, y + 1, z); pt[u] = v; pt[v] = u
    assert all(p != -1 for p in pt)
    return pt


def find_h0_cycles(L, pt, max_len, z_end=None, find_one_len=None):
    if z_end is None: z_end = L
    idx = lambda x, y, z: ((x % L) * L + (y % L)) * L + (z % L)
    def step(u, v):
        ux, uy, uz = u // (L * L), (u // L) % L, u % L
        vx, vy, vz = v // (L * L), (v // L) % L, v % L
        def d1(a, b):
            d = b - a
            return -1 if d == L - 1 else (1 if d == -(L - 1) else d)
        return d1(ux, vx), d1(uy, vy), d1(uz, vz)
    h0 = Counter(); example = []
    for z in range(z_end):
        for x in (0, 1):
            st = idx(x, 0, z); p0 = pt[st]; d0 = step(st, p0)
            def dfs(cur, depth, dx, dy, dz, vis, path):
                if find_one_len is not None and example: return
                cx, cy, cz = cur // (L * L), (cur // L) % L, cur % L
                for sx, sy, sz in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
                    nxt = idx(cx + sx, cy + sy, cz + sz)
                    if nxt == pt[cur]: continue
                    if nxt == st:
                        if depth >= 3 and (dx + sx, dy + sy, dz + sz) == (0, 0, 0):
                            h0[depth + 1] += 1
                            if find_one_len == depth + 1 and not example:
                                example.append(list(path))
                        continue
                    if depth + 3 <= max_len and nxt not in vis:
                        pn = pt[nxt]
                        if pn not in vis:
                            sd = step(nxt, pn)
                            vis.add(nxt); vis.add(pn)
                            if find_one_len is not None: path.extend([nxt, pn])
                            dfs(pn, depth + 2, dx + sx + sd[0], dy + sy + sd[1], dz + sz + sd[2], vis, path)
                            if find_one_len is not None: path.pop(); path.pop()
                            vis.remove(nxt); vis.remove(pn)
            dfs(p0, 1, d0[0], d0[1], d0[2], {st, p0}, [st, p0] if find_one_len is not None else [])
    return dict(sorted(h0.items())), example


def verify_cubic_staggered():
    print("\n=== 4B. CUBIC TORUS ell=4,6,8,10 STACKED STAGGERED LAYERS ===")
    # Exhaustive check of all 16 local (c0,d0,c1,d1) patterns on L=12 for H1=0 cycles <= 10
    L = 12
    for mask in range(16):
        c0, d0, c1, d1 = (mask >> 0) & 1, (mask >> 1) & 1, (mask >> 2) & 1, (mask >> 3) & 1
        pt = build_staggered(L, [c0, c1, 0, 1, 0, 1], [d0, d1, 0, 1, 0, 1])
        h0, _ = find_h0_cycles(L, pt, 10, z_end=4)
        assert not h0, f"Hit on mask={mask}: {h0}"
    print("  All 16 local (c0,d0,c1,d1) patterns on L=12: ZERO H1=0 cycles <= 10.")

    # Exact winding check for L=4, 6, 8, 10, 12
    for L in (4, 6, 8, 10, 12):
        k = L // 2
        c = [0] * (k // 2) + [1] * (k - k // 2)
        d = [0] * (k // 2) + [1] * (k - k // 2)
        pt = build_staggered(L, c, d)
        idx = lambda x, y, z: ((x % L) * L + (y % L)) * L + (z % L)
        Wxs = {sum((1 if (x0 + y + z) % 2 == 0 else -1) for y in range(L) for z in range(L) if pt[idx(x0, y, z)] == idx(x0 + 1, y, z)) for x0 in range(L)}
        Wys = {sum((1 if (x + y0 + z) % 2 == 0 else -1) for x in range(L) for z in range(L) if pt[idx(x, y0, z)] == idx(x, y0 + 1, z)) for y0 in range(L)}
        Wzs = {sum((1 if (x + y + z0) % 2 == 0 else -1) for x in range(L) for y in range(L) if pt[idx(x, y, z0)] == idx(x, y, z0 + 1)) for z0 in range(L)}
        exp_wx = sum(((-1) ** ci) * (L // 2) for ci in c)
        exp_wy = sum((-((-1) ** di)) * (L // 2) for di in d)
        assert Wxs == {exp_wx} and Wys == {exp_wy} and Wzs == {0}
        print(f"  L={L:2d}: W=({exp_wx},{exp_wy},0), binom(L/2, floor(L/4))^2 = {math.comb(k, k // 2) ** 2}")

    # Explicit 12-cycle on L=12 with c=[0,1,...], d=[0,1,...] and unlocking of 4,6,8-cycles
    pt12 = build_staggered(12, [0, 1, 0, 1, 0, 1], [0, 1, 0, 1, 0, 1])
    _, ex = find_h0_cycles(12, pt12, 12, z_end=1, find_one_len=12)
    assert ex
    c12 = ex[0]
    coords = [(u // 144, (u // 12) % 12, u % 12) for u in c12]
    z_cnt = Counter(coords[i][2] for i in range(0, 12, 2))
    assert z_cnt == {0:2, 1:2, 2:2}
    assert coords == [(0,0,0), (1,0,0), (1,1,0), (2,1,0), (2,1,1), (2,0,1),
                      (2,0,2), (1,0,2), (1,1,2), (0,1,2), (0,1,1), (0,0,1)]
    assert len(set(c12)) == 12 and all(pt12[c12[i]] == c12[i+1] for i in range(0,12,2))
    pt12_new = pt12[:]
    for i in range(0, 12, 2):
        a, b = c12[i + 1], c12[(i + 2) % 12]
        pt12_new[a] = b; pt12_new[b] = a
    assert all(u != v and pt12_new[v] == u for u,v in enumerate(pt12_new))
    h0_after, _ = find_h0_cycles(12, pt12_new, 8, z_end=12)
    assert set(h0_after) == {4,6,8}
    print(f"  L=12 12-cycle dimer layer counts={dict(sorted(z_cnt.items()))}; coords={coords}")
    print(f"  After flipping one 12-cycle on L=12: H1=0 cycles<=8 (z_start=0..11, x=0,1, y=0) = {h0_after}")


if __name__ == "__main__":
    verify_square()
    verify_honeycomb()
    verify_triangular()
    verify_cubic_ell4()
    verify_cubic_staggered()
    print("\nALL CHECKS PASSED.")
