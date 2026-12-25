from collections import Counter, defaultdict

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
                        u = idx(x, y, z)
                        v = idx(x + 1, y, z)
                        partner[u] = v; partner[v] = u
        else:
            d = d_vec[k]
            for x in range(L):
                for y in range(L):
                    if (x + y) % 2 == d:
                        u = idx(x, y, z)
                        v = idx(x, y + 1, z)
                        partner[u] = v; partner[v] = u
    assert all(p != -1 for p in partner)
    return partner

def check_cubic_cycles_local(L, partner, max_len=12, z_start=0, z_end=None):
    if z_end is None: z_end = L
    # Search starting at (0,0,z) and (1,0,z) for z in range(z_start, z_end)
    # Track net displacement (dx, dy, dz) in Z^3 (unwrapped!) to separate contractible vs winding!
    found_contract = Counter()
    found_winding = Counter()
    example_contract = {}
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

    starts = [idx(x, 0, z) for z in range(z_start, z_end) for x in (0, 1)]
    for start in starts:
        p0 = partner[start]
        dx0, dy0, dz0 = step_vec(start, p0)
        # Canonicalize: only follow cycles starting with dimer (start -> p0)
        def dfs(cur, depth, dx, dy, dz, visited):
            cz = cur % L; t = cur // L; cy = t % L; cx = t // L
            for ddx, ddy, ddz in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
                nxt = idx(cx + ddx, cy + ddy, cz + ddz)
                if nxt == partner[cur]:
                    continue
                ndx, ndy, ndz = dx + ddx, dy + ddy, dz + ddz
                if nxt == start:
                    if depth >= 4:
                        if (ndx, ndy, ndz) == (0, 0, 0):
                            found_contract[depth] += 1
                            if depth not in example_contract:
                                example_contract[depth] = sorted(list(visited))
                        else:
                            found_winding[depth] += 1
                    continue
                if depth + 2 <= max_len and nxt not in visited:
                    pnxt = partner[nxt]
                    if pnxt not in visited:
                        sdx, sdy, sdz = step_vec(nxt, pnxt)
                        visited.add(nxt); visited.add(pnxt)
                        dfs(pnxt, depth + 2, ndx + sdx, ndy + sdy, ndz + sdz, visited)
                        visited.remove(nxt); visited.remove(pnxt)
        dfs(p0, 2, dx0, dy0, dz0, {start, p0})
    return dict(sorted(found_contract.items())), dict(sorted(found_winding.items())), example_contract

print("=== CUBIC STAGGERED: SEPARATE CONTRACTIBLE vs WINDING (max_len=12 on L=12!) ===")
for L, c_vec, d_vec, ml in [
    (8,  [0, 1, 0, 1], [0, 1, 0, 1], 10),
    (10, [0, 1, 0, 1, 0], [0, 1, 0, 1, 0], 10),
    (12, [0, 1, 0, 1, 0, 1], [0, 1, 0, 1, 0, 1], 10),
    (12, [0, 1, 0, 1, 0, 1], [0, 0, 1, 1, 0, 1], 10),
    (12, [0, 0, 1, 1, 0, 1], [0, 1, 0, 0, 1, 1], 10),
    (12, [0, 1, 0, 1, 0, 1], [0, 1, 0, 1, 0, 1], 12),
]:
    p = build_cubic_staggered(L, c_vec, d_vec)
    fc, fw, ex = check_cubic_cycles_local(L, p, max_len=ml, z_start=0, z_end=4)
    print(f"L={L} ml={ml} c={c_vec} d={d_vec}")
    print(f"  contractible: {fc}  winding: {fw}")
    if ex:
        # Print one minimal contractible cycle as coords
        mlen = min(ex)
        coords = []
        for u in ex[mlen]:
            uz = u % L; t = u // L; uy = t % L; ux = t // L
            coords.append((ux, uy, uz))
        print(f"  example contract len={mlen}: {coords}")

# Also test L=12 with ALL 16 local (c0,d0,c1,d1) combinations at ml=10!
print("\n=== CHECK ALL 16 (c0,d0,c1,d1) PATTERNS FOR z=0..3 ON L=12 (ml=10) ===")
L = 12
hit = 0
for mask in range(16):
    c0, d0, c1, d1 = (mask>>0)&1, (mask>>1)&1, (mask>>2)&1, (mask>>3)&1
    c_vec = [c0, c1, 0, 1, 0, 1]
    d_vec = [d0, d1, 0, 1, 0, 1]
    p = build_cubic_staggered(L, c_vec, d_vec)
    fc, fw, _ = check_cubic_cycles_local(L, p, max_len=10, z_start=0, z_end=4)
    if fc:
        hit += 1
        print(f"  HIT (c0,d0,c1,d1)=({c0},{d0},{c1},{d1}): contract={fc}")
print(f"Total patterns with contractible cycle <=10: {hit}/16")

# Also check L=12 at ml=12 for (0,0,1,0) vs (0,1,0,1)
print("\n=== CHECK L=12 AT ml=12 FOR (c0,d0,c1,d1)=(0,0,1,0) and (0,0,1,1) ===")
for c0,d0,c1,d1 in [(0,0,1,0),(0,0,1,1),(0,1,1,0),(0,0,0,1)]:
    p = build_cubic_staggered(12, [c0,c1,0,1,0,1], [d0,d1,0,1,0,1])
    fc, fw, _ = check_cubic_cycles_local(12, p, max_len=12, z_start=0, z_end=3)
    print(f"  ({c0},{d0},{c1},{d1}): contract<=12: {fc}, winding<=12: {fw}")
