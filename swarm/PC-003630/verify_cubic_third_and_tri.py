"""Additional finite probes. See verify_flux.py for the full signed-cut histograms."""
import math, random
from collections import Counter

# 1. Cubic line construction for multiples of six.
def build_third_family(L, a_dict):
    assert L % 6 == 0
    idx = lambda x,y,z: ((x%L)*L + (y%L))*L + (z%L)
    pt = [-1]*(L**3)
    def set_e(x1,y1,z1,x2,y2,z2):
        u, v = idx(x1,y1,z1), idx(x2,y2,z2)
        assert pt[u] == -1 and pt[v] == -1
        pt[u] = v; pt[v] = u
    for y in range(L):
        for z in range(L):
            r = (y + z) % 3
            if r == 0:
                ph = a_dict[(y, z)]
                for x in range(0, L, 2):
                    set_e(x+ph, y, z, x+ph+1, y, z)
            elif r == 1:
                for x in range(L):
                    if x % 2 == 0: set_e(x, y, z, x, y+1, z)
                    else: set_e(x, y, z, x, y, z+1)
    assert all(p != -1 for p in pt)
    return pt

def check_n4_and_wind(L, pt):
    idx = lambda x,y,z: ((x%L)*L + (y%L))*L + (z%L)
    n4 = 0
    for u in range(L**3):
        p = pt[u]
        if p < u: continue
        ux, uy, uz = u//(L*L), (u//L)%L, u%L
        px, py, pz = p//(L*L), (p//L)%L, p%L
        if (ux+1)%L==px or (ux-1)%L==px: d = 0
        elif (uy+1)%L==py or (uy-1)%L==py: d = 1
        else: d = 2
        for sh in ((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)):
            if (d==0 and sh[0]) or (d==1 and sh[1]) or (d==2 and sh[2]): continue
            if pt[idx(ux+sh[0],uy+sh[1],uz+sh[2])] == idx(px+sh[0],py+sh[1],pz+sh[2]):
                n4 += 1
    Wxs, Wys, Wzs = set(), set(), set()
    for c0 in range(L):
        wx = wy = wz = 0
        for a in range(L):
            for b in range(L):
                if pt[idx(c0,a,b)] == idx(c0+1,a,b): wx += 1 if (c0+a+b)%2==0 else -1
                if pt[idx(a,c0,b)] == idx(a,c0+1,b): wy += 1 if (a+c0+b)%2==0 else -1
                if pt[idx(a,b,c0)] == idx(a,b,c0+1): wz += 1 if (a+b+c0)%2==0 else -1
        Wxs.add(wx); Wys.add(wy); Wzs.add(wz)
    return n4 // 2, Wxs, Wys, Wzs

def count_c6_sample(L, pt, x_max=2):
    idx = lambda x,y,z: ((x%L)*L + (y%L))*L + (z%L)
    dirs = [(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1)]
    def step(u, v):
        ux, uy, uz = u//(L*L), (u//L)%L, u%L
        vx, vy, vz = v//(L*L), (v//L)%L, v%L
        def d1(a,b):
            d=b-a
            if d==L-1: return -1
            if d==-(L-1): return 1
            return d
        return d1(ux,vx), d1(uy,vy), d1(uz,vz)
    c6 = 0
    for x in range(x_max):
        for y in range(L):
            for z in range(L):
                st = idx(x,y,z)
                if (x+y+z)%2 != 0: continue
                p0 = pt[st]
                d0 = step(st, p0)
                def dfs(cur, depth, dx, dy, dz, vis):
                    nonlocal c6
                    cx, cy, cz = cur//(L*L), (cur//L)%L, cur%L
                    for sx, sy, sz in dirs:
                        nxt = idx(cx+sx, cy+sy, cz+sz)
                        if nxt == pt[cur]: continue
                        if nxt == st:
                            if depth == 5 and (dx+sx, dy+sy, dz+sz) == (0,0,0): c6 += 1
                            continue
                        if depth + 3 <= 6 and nxt not in vis:
                            pn = pt[nxt]
                            if pn not in vis:
                                sd = step(nxt, pn)
                                vis.add(nxt); vis.add(pn)
                                dfs(pn, depth+2, dx+sx+sd[0], dy+sy+sd[1], dz+sz+sd[2], vis)
                                vis.remove(nxt); vis.remove(pn)
                dfs(p0, 1, d0[0], d0[1], d0[2], {st, p0})
    return c6

print("=== CUBIC DENSITY-1/3 X-LINE FAMILY (6 | L) ===")
rng = random.Random(314)
for L in [6, 12]:
    keys = [(y,z) for y in range(L) for z in range(L) if (y+z)%3 == 0]
    assert len(keys) == L*L // 3
    a_bal = {}
    for i, (y,z) in enumerate(keys):
        target = 1 if i % 2 == 0 else -1
        # At x=0, ph=0 gives (0,y,z)->(1,y,z) with sign (-1)^(y+z)
        a_bal[(y,z)] = 0 if ((-1)**(y+z) == target) else 1
    pt = build_third_family(L, a_bal)
    n4, wx, wy, wz = check_n4_and_wind(L, pt)
    assert (n4, wx, wy, wz) == (0, {0}, {0}, {0})
    c6 = count_c6_sample(L, pt, x_max=2)
    print(f"L={L} balanced ({len(keys)} X-lines, binom={math.comb(len(keys), len(keys)//2):.3e}): n4={n4} W=({wx},{wy},{wz}) c6_x<2={c6}")
    # The sign of a line is (-1)**(y+z+phase). Its mean contribution
    # over all L cuts is half this sign. Test odd flux and both extremes.
    for target in (1, -1, len(keys)//2, -len(keys)//2):
        phases = {k: (sum(k) + (i >= len(keys)//2 + target)) % 2
                  for i, k in enumerate(keys)}
        measured = check_n4_and_wind(L, build_third_family(L, phases))
        assert measured == (0, {target}, {0}, {0})
    for t in range(3):
        a_r = {k: rng.randint(0,1) for k in keys}
        ptr = build_third_family(L, a_r)
        n4r, wxr, wyr, wzr = check_n4_and_wind(L, ptr)
        net = sum((-1)**(y+z+a) for (y,z),a in a_r.items())
        assert net % 2 == 0 and wxr == {net//2}
        assert n4r == 0 and wyr == {0} and wzr == {0}
    print(f"  L={L}: verified Wx=+/-1, +/-{len(keys)//2} and 3 random choices, Wy=Wz=0")

# Other exploratory density tests, independent of the claimed lower bound.
def check_higher_density(p, q):
    # Check all independent sets of size >= (p*q)//3 + 1? Just test knight-move density 2/5 on 5x5!
    if (p, q) == (5, 5):
        S = {(y, z) for y in range(5) for z in range(5) if (y + 2*z) % 5 in (0, 2)}
        # Check independent set:
        ind = all(((y+dy)%5, (z+dz)%5) not in S for (y,z) in S for dy,dz in [(1,0),(-1,0),(0,1),(0,-1)])
        rem = [(y,z) for y in range(5) for z in range(5) if (y,z) not in S]
        print(f"5x5 S size={len(S)} (density {len(S)/25}), indep={ind}, rem={len(rem)} (must be even for matching!)")
    # Try 6x6 with size 14 or 16?
    # Note: maximum independent set of C_p x C_q with complement having NO 4-cycle matching?
    # Try 4x4 with size 6 (density 6/16 = 3/8 > 1/3)!
    if (p, q) == (4, 4):
        S = {(0,0),(0,2),(1,1),(2,0),(2,2),(3,1)} # 6? Wait (1,1) adj (0,1)? Ok!
        ind = all(((y+dy)%4, (z+dz)%4) not in S for (y,z) in S for dy,dz in [(1,0),(-1,0),(0,1),(0,-1)])
        print(f"4x4 S size={len(S)} (3/8), indep={ind}")
        # Check if 4x4 \ S (10 pts) has any matching with no 4-cycles!
        # Wait: (1,3) has neighbors (0,3),(2,3),(1,2),(1,0) — all in rem; (3,3) too.
        rem = {(y,z) for y in range(4) for z in range(4)} - S
        # Check if rem is balanced (bipartite)!
        b = sum(1 for y,z in rem if (y+z)%2==0)
        w = sum(1 for y,z in rem if (y+z)%2==1)
        print(f"  4x4 rem balanced? b={b}, w={w}") # 6 black in S => b=2, w=8 (NOT balanced!)
        # Both the complement and S must have balanced colors.
        all_pts = [(y,z) for y in range(4) for z in range(4)]
        best = 0
        for mask in range(1<<16):
            if bin(mask).count('1') <= best or bin(mask).count('1')%2 != 0: continue
            Sb = set(); Sw = set()
            for i in range(16):
                if (mask>>i)&1:
                    y,z = all_pts[i]
                    if (y+z)%2==0: Sb.add((y,z))
                    else: Sw.add((y,z))
            if len(Sb) != len(Sw): continue
            ok = True
            for y,z in Sb:
                for dy,dz in [(1,0),(-1,0),(0,1),(0,-1)]:
                    if ((y+dy)%4,(z+dz)%4) in Sw: ok=False; break
                if not ok: break
            if ok: best = len(Sb)*2
        print(f"  4x4 max balanced indep set size = {best}/16 (density {best/16})")

check_higher_density(5, 5)
check_higher_density(4, 4)

# 2. Verify exact butterfly-only (2x4) has ZERO homology-0 cycles of length <= 6 for ANY (2a)x(4b) (a>=2, b>=1)!
def verify_tri_butterfly_proof(Lx, Ly):
    idx = lambda x, y: (x%Lx)*Ly + (y%Ly)
    pt = [-1]*(Lx*Ly)
    for x in range(0, Lx, 2):
        for y in range(0, Ly, 4):
            for (x1,y1),(x2,y2) in [((0,0),(0,1)),((0,2),(1,1)),((0,3),(-1,4)),((1,2),(1,3))]:
                a,b = idx(x+x1,y+y1), idx(x+x2,y+y2)
                pt[a]=b; pt[b]=a
    dirs = [(1,0),(-1,0),(0,1),(0,-1),(1,-1),(-1,1)]
    def step(u, v):
        ux, uy = u//Ly, u%Ly
        vx, vy = v//Ly, v%Ly
        def d1(a,b,m):
            d=b-a
            if d==m-1: return -1
            if d==-(m-1): return 1
            return d
        return d1(ux,vx,Lx), d1(uy,vy,Ly)
    h0 = Counter(); hw = Counter()
    for st in range(Lx*Ly):
        p0 = pt[st]
        if p0 < st: continue
        dx0, dy0 = step(st, p0)
        def dfs(cur, depth, dx, dy, vis):
            cx, cy = cur//Ly, cur%Ly
            for sx, sy in dirs:
                nxt = idx(cx+sx, cy+sy)
                if nxt == pt[cur]: continue
                if nxt == st:
                    if depth >= 3:
                        if (dx+sx, dy+sy) == (0,0): h0[depth+1] += 1
                        else: hw[depth+1] += 1
                    continue
                if depth + 3 <= 8 and nxt not in vis and nxt > st:
                    pn = pt[nxt]
                    if pn not in vis and pn > st:
                        sd = step(nxt, pn)
                        vis.add(nxt); vis.add(pn)
                        dfs(pn, depth+2, dx+sx+sd[0], dy+sy+sd[1], vis)
                        vis.remove(nxt); vis.remove(pn)
        dfs(p0, 1, dx0, dy0, {st, p0})
    assert h0[4] == h0[6] == 0 and h0[8] > 0
    print(f"Tri {Lx}x{Ly} exact 2x4 butterfly: H1=0 cycles<=8={dict(sorted(h0.items()))} | H1!=0={dict(sorted(hw.items()))}")

print("\n=== TRIANGULAR BUTTERFLY H1=0 CHECK ===")
verify_tri_butterfly_proof(4, 4)
verify_tri_butterfly_proof(4, 8)
verify_tri_butterfly_proof(6, 8)
verify_tri_butterfly_proof(8, 8)
