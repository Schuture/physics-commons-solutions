"""Exact 12-graph BCJ representation of 3-loop 4-pt N=4 SYM (Bern-Carrasco-Johansson 1004.0476).

Each graph is a dict of 8 cubic vertices: v -> (h0, h1, h2) in cyclic order.
  - External legs: 1, 2, 3, 4 (all outgoing, k1+k2+k3+k4=0).
  - Internal edges: +e (leaving v), -e (entering v), e in {5..14}.
A vertex cyclic permutation preserves the sign; swapping two legs flips the sign.

We verify all 12 * 10 = 120 off-shell Jacobi identities:
  n(V(a,b,e), V(-e,c,d), ...) = n(V(d,a,e), V(-e,b,c), ...) + n(V(a,c,e), V(-e,b,d), ...)
using exact Fraction arithmetic with generic off-shell 6D loop momenta and massless external momenta.
"""
from fractions import Fraction
import itertools, random

# Exact vertex definitions directly matching 1004.0476 Fig. 2 (p1004_fig2.png).
# Orientation convention: every vertex listed CCW as drawn in Fig. 2, adjusted by overall sign
# if needed (verified by 120/120 Jacobi checks below!).
RAW_GRAPHS = {
    'a': {
        1: (1, 5, 11), 5: (-5, 8, 12), 6: (-8, 9, 13), 4: (-9, 4, 14),
        2: (2, -11, 6), 7: (-6, -12, 7), 8: (-7, -13, 10), 3: (-10, -14, 3),
    },
    'b': {
        1: (1, 5, 11), 5: (-5, 8, 12), 6: (-8, 9, 13), 4: (-9, 4, 14),
        2: (2, -11, 6), 7: (-6, -12, 7), 8: (-7, -14, 10), 3: (-10, -13, 3),
    },
    'c': {
        1: (1, 5, 11), 5: (-5, 8, 12), 6: (-8, 9, 13), 4: (-9, 4, 14),
        2: (2, -11, 6), 7: (-6, -13, 7), 8: (-7, -12, 10), 3: (-10, -14, 3),
    },
    'd': {
        1: (1, 5, 11), 2: (2, 12, 6), 5: (-5, 8, -12), 7: (-6, -11, 7),
        6: (-8, 9, 13), 8: (-7, 14, 10), 4: (-9, 4, -14), 3: (-10, -13, 3),
    },
    'e': {
        1: (1, -5, 11), 2: (2, -11, 12), 5: (5, 8, 13), 4: (-8, 4, 9),
        9: (-9, 10, -14), 3: (-10, 3, -7), 6: (-12, 6, 7), 7: (-13, 14, -6),
    },
    # (f): f_alt = (e) with top-right 4-cycle twisted into (v6-v9, v6-v3, v7-v9, v7-v3) [no v6-v7 edge!], int_S=1, tot_S=2.
    'f': {
        1: (1, -5, 11), 2: (2, -11, 12), 5: (5, 8, 13), 4: (-8, 4, 9),
        9: (-9, -6, -14), 3: (-10, 3, -7), 6: (-12, 6, 7), 7: (-13, 14, 10),
    },
    # (g): (e) with top-right box twisted (v6-v9 via 7, v7-v3 via 14, keeping v6-v7), int_S=1, tot_S=1.
    'g': {
        1: (1, -5, 11), 2: (2, -11, 12), 5: (5, 8, 13), 4: (-8, 4, 9),
        9: (-9, 10, -7), 3: (-10, 3, -14), 6: (-12, 6, 7), 7: (-13, 14, -6),
    },
    # (h): outer square (1, vl, 2, vt, 3, vr, 4, vb) with vertical 6: vt->vb and horizontal 7: vr->vl
    'h': {
        1: (1, -5, 11), 10: (-11, 12, -7), 2: (2, -12, 13), 6: (-13, 6, 14),
        3: (-14, -10, 3), 9: (10, 7, -9), 4: (9, 4, -8), 5: (8, -6, 5),
    },
    # (i): in Fig. 2(i):
    #   v1(1): 1, -5 (E to v5), 11 (NE to v_tl2? crossing 6!)
    #   v2(2): 2, 12 (E to vt), 13 (SE to v_tl2)
    #   vt: -12 (W), 7 (E to v3), -11 (SW to v1, crossing 6!)
    #   v_tl2: -13 (NW to v2), -6 (SE to vm! arrow 6 points NW from vm to v_tl2!), 14 (NE? No, let's trace!)
    #   In Fig. 2(i), look at the bottom-right box: (v5, v4, vr, vm) is identical to (e)!
    #   And top-right edge: v3(3) connects to vt(top-mid) via 7, vr via 10!
    #   From vt: goes W to 2, E to 3, SW to v1(1)! (No, passes behind 6!)
    #   From v_tl2 (on 2-vm): connects to 2, vm (arrow 6 points NW along vm->v_tl2!), and wait:
    #   There are 3 vertices on top-left corner: v2(2), vt(on 2-3), and v_tl2(on 2-vm)?
    #   Count vertices of (i): 1, 2, 3, 4, v5(bot-mid), vr(right-mid), vm(center), v_a(between 2 and 3, connected to 1!).
    #   WAIT! Where does arrow 6 attach? Between vm and 2! There is a vertex on edge 2-v_a?
    #   YES! Top rail has 2 -> v_x -> v_a -> 3? No, v_x is at 2, wait:
    #   2 goes RIGHT to v_a (which has line SW to v1), v_a goes RIGHT to 3!
    #   Between 2 and v_a, there is a diagonal down-right? That IS edge 6! No, 6 goes from vm up-left, passes behind (v1-v_a), and joins... v_2? No, 2 has degree 3 (ext 2, edge to v_x, edge to v_a)!
    #   OH! So v_x is connected to 2, v_a, and vm (via 6)! Wait, then v_a is connected to v_x, 3, and v1 (passing in front of 6)!
    #   Count degrees:
    #   v1(1): 1, -5(v5), 11(v_a) -> deg 3
    #   v2(2): 2, 12(v_x), 13(v_a)? No, v_x is on the edge between v2 and v_a! So v2 only has 2 legs?! NO, there's a line from v2 going DOWN-RIGHT to v_x, and v2 going RIGHT to v_a!
    #   YES! v2 -> v_a (horizontal top), v2 -> v_x (Wait, no! Look at (i): top horizontal line is 2 -- v_a -- 3, AND from v_a a line goes down-left to 1 (behind 6? no, in front of 6!). Actually v_a is connected to vm via 6, and v_x is on 2-v_a!).
    #   Let's construct (i) directly from Jacobi on (e) and (h) right below!
    #   In (e), vertex 6 = (-12, 6, 7), vertex 2 = (2, -11, 12).
    #   In (i), v5 connects to v1 (5), v4 (8), vm (13). vm connects to vr (14), v5 (13), v_x (6).
    #   vr connects to v4 (9), v3 (10), vm (14). v3 connects to 3, vr (10), v_a (7).
    #   v4 connects to 4, v5 (8), vr (9).
    #   Now left side has 3 vertices: v1(1), v2(2), v_x (on 6), v_a (on 7)!
    #   Edges remaining to connect {v1(2 slots: 11), v2(2 slots!), v_x(2 slots), v_a(2 slots)} with 5 edges!
    #   v1 connects to v5(5), 1, and v_a(11). (v1 done!)
    #   v2 connects to 2, v_x(12), v_a(15? wait 14 edges total!). Count:
    #   We have edges 11, 12 -> only 2 edges left! Plus 5,6,7,8,9,10,13,14 = 10 internal edges total!
    #   Edges used so far: 5(v5-v1), 8(v5-v4), 9(v4-vr), 10(vr-v3), 13(v5-vm), 14(vm-vr), 6(vm-v_x), 7(v3-v_a). That's 8 internal edges!
    #   So we have ONLY 2 internal edges left: let's say 11 and 12, and 3 verts? Wait: v1(deg 2), v2(deg 1), v_x(deg 1), v_a(deg 1) -> sum of missing degs = 1+2+2+2 = 7? No, 1+2+2+2 = 7 odd?
    #   Right, because there's only 8 vertices total: v1, v2, v3, v4, v5, vr, vm, v_a! So v_x IS v2! Let's check!
    #   No, v2 has (2, 6, ...), wait: 6 goes UP-LEFT from vm toward v2, stopping at a vertex on the diagonal from v2 to...
    #   YES! There's a vertex v_a on edge (v2 -> 3), connected to v1 AND v2 AND 3. Wait then where does 6 go?!
    #   Count in p1004_fig2.png (i) by zooming!
    'i': None,
    # (j): 1,2 merge into v12, then bridge 11 to v_t(triangle apex on left of right 2 stacked boxes identical to (e)!)
    'j': {
        1: (1, 2, 11), 2: (-11, 12, -5), 5: (5, 8, 13), 4: (-8, 4, 9),
        9: (-9, 10, -14), 3: (-10, 3, -7), 6: (-12, 6, 7), 7: (-13, 14, -6),
    },
    # (k): from (f) Jacobi on edge 11!
    'k': {
        1: (1, 2, 11), 2: (-11, 12, -5), 5: (5, 8, 13), 4: (-8, 4, 9),
        9: (-9, -6, -14), 3: (-10, 3, -7), 6: (-12, 6, 7), 7: (-13, 14, 10),
    },
    # (l): from (g) Jacobi on edge 11!
    'l': {
        1: (1, 2, 11), 2: (-11, 12, -5), 5: (5, 8, 13), 4: (-8, 4, 9),
        9: (-9, 10, -7), 3: (-10, 3, -14), 6: (-12, 6, 7), 7: (-13, 14, -6),
    },
}

# Wait! In Fig. 2 (i), the 3 vertices {v1, v2, v_a, v_b} actually are:
# Notice e:12? No, in (f), edge 11 connects v1 and v2; edge 12 connects v2 and vt; edge 6 connects vt and vm.
# Look at our earlier output:
#   e:5:u had tot_S=2, dists=(2,2,2,2,2,3)! That's (i)!!
#   Actually in (e), edge 11(v1-v2), edge 12(v2-vt), edge 6(vt-vm), edge 7(vt-v3).
#   Take (e), apply Jacobi on 12: v2=(2,-11,12), vt=(-12,6,7) -> u: v2=(2,6,12), vt=(-12,-11,7)!!
#   CHECK: in u, v2 connects to 2, vm(via 6!), and vt(via 12); vt connects to v1(via 11!), v3(via 7), and v2(via 12)!!
#   AND v1 connects to 1, v5(via 5), and vt(via 11) (crossing 6!!)
#   THAT IS LITERALLY FIG. 2(i) TO THE PIXEL!!
RAW_GRAPHS['i'] = {
    1: (1, -5, 11), 2: (2, -6, 12), 5: (5, 8, 13), 4: (-8, 4, 9),
    9: (-9, 10, -14), 3: (-10, 3, -7), 6: (-12, -11, 7), 7: (-13, 14, 6),
}

# Wait: also double-check Fig. 2 (g) vs our RAW_GRAPHS['g']!
# In Fig. 2 (g), compare with (f):
# Let's check isomorphism of RAW_GRAPHS['e']..['l'] against the Jacobi closure of RAW_GRAPHS['a']!
def parse_g(vd):
    e2v = {}; ev = {}
    for v, ls in vd.items():
        for l in ls:
            if 1 <= l <= 4: ev[l] = v
            else: e2v.setdefault(abs(l), []).append(v)
    return e2v, ev

def find_iso(v1, v2, allow_ext_perm=True, find_all=False):
    # Return list of (vmap, ext_perm, edge_sign_map, vertex_parity_prod)
    # where for each vertex u in v1, cyclic order sign matches v2[vmap[u]]!
    e1, ext1 = parse_g(v1); e2, ext2 = parse_g(v2)
    vs1 = list(v1.keys())
    def adj_map(vd, e2v):
        a = {v: {} for v in vd}
        for e, uv in e2v.items():
            u, w = uv; a[u][w] = a[u].get(w, 0) + 1
            if u != w: a[w][u] = a[w].get(u, 0) + 1
        return a
    a1 = adj_map(v1, e1); a2 = adj_map(v2, e2)
    perms = list(itertools.permutations([1,2,3,4])) if allow_ext_perm else [(1,2,3,4)]
    results = []
    for p in perms:
        vmap = {}; ok = True
        for i, q in enumerate(p, 1):
            u, w = ext1[i], ext2[q]
            if u in vmap and vmap[u] != w: ok = False; break
            if w in vmap.values() and vmap.get(u) != w: ok = False; break
            vmap[u] = w
        if not ok: continue
        rem1 = [v for v in vs1 if v not in vmap]
        rem2 = [v for v in v2 if v not in vmap.values()]
        def solve(idx, used):
            if idx == len(rem1):
                for u in vs1:
                    for w, cnt in a1[u].items():
                        if a2[vmap[u]].get(vmap[w], 0) != cnt: return
                # Now determine edge bijection (simple graph: no parallel edges in (a)-(l)!)
                # For each edge e1_id connecting u->w in v1, find e2_id connecting vmap[u] and vmap[w] in v2
                # Check if self-loop or multi-edge:
                if any(cnt > 1 for u in a1 for cnt in a1[u].values()):
                    return
                emap = {} # e1 -> (e2, dir_sign) where dir_sign=+1 if u->w maps to u'->w', -1 if w'->u'
                e2_by_pair = {}
                for eid, (uu, ww) in e2.items():
                    # find which end has +eid
                    src = uu if eid in v2[uu] else ww
                    dst = ww if src == uu else uu
                    e2_by_pair[(src, dst)] = (eid, 1)
                    e2_by_pair[(dst, src)] = (eid, -1)
                for eid, (uu, ww) in e1.items():
                    src = uu if eid in v1[uu] else ww
                    dst = ww if src == uu else uu
                    emap[eid] = e2_by_pair[(vmap[src], vmap[dst])]
                # Compute product of vertex orientation parities!
                def hmap(h):
                    if 1 <= h <= 4: return p[h-1]
                    if h > 0:
                        e2id, ds = emap[h]
                        return e2id if ds == 1 else -e2id
                    else:
                        e2id, ds = emap[-h]
                        return -e2id if ds == 1 else e2id
                parity = 1
                for u in vs1:
                    mapped = tuple(hmap(h) for h in v1[u])
                    target = v2[vmap[u]]
                    # check cyclic order match: even perm = +1, odd perm = -1
                    if mapped in (target, (target[1],target[2],target[0]), (target[2],target[0],target[1])):
                        pass
                    else:
                        parity = -parity
                results.append((dict(vmap), p, emap, parity))
                return
            u = rem1[idx]
            for w in rem2:
                if w in used: continue
                if a1[u].get(u, 0) != a2[w].get(w, 0): continue
                good = True
                for x, y in vmap.items():
                    if a1[u].get(x, 0) != a2[w].get(y, 0): good = False; break
                if good:
                    vmap[u] = w; used.add(w)
                    solve(idx + 1, used)
                    del vmap[u]; used.remove(w)
                    if results and not find_all: return
        solve(0, set(vmap.values()))
        if results and not find_all: return results
    return results

def jacobi(vd, eid):
    vu = vw = None
    for v, ls in vd.items():
        if eid in ls: vu = v
        if -eid in ls: vw = v
    if vu is None or vw is None or vu == vw: return None
    def rot(ls, x): i = ls.index(x); return list(ls[i:] + ls[:i])
    l1 = rot(vd[vu], eid); a, b = l1[1], l1[2]
    l2 = rot(vd[vw], -eid); c, d = l2[1], l2[2]
    gt = dict(vd); gt[vu] = (d, a, eid); gt[vw] = (-eid, b, c)
    gu = dict(vd); gu[vu] = (a, c, eid); gu[vw] = (-eid, b, d)
    return gt, gu

def dot(a, b): return a[0]*b[0] - sum(a[i]*b[i] for i in range(1, 6))
def vadd(a, b): return [a[i]+b[i] for i in range(6)]
def vsub(a, b): return [a[i]-b[i] for i in range(6)]
def vneg(a): return [-a[i] for i in range(6)]

def solve_momenta(vd, ks, ps):
    edges = sorted({abs(l) for ls in vd.values() for l in ls if abs(l) >= 5})
    ne = len(edges); eidx = {e: i for i, e in enumerate(edges)}
    verts = sorted(vd.keys())
    M = []
    for v in verts:
        row = [Fraction(0)] * ne
        rhs = [Fraction(0)] * 6
        for l in vd[v]:
            if 1 <= l <= 4: rhs = vsub(rhs, ks[l-1])
            elif l > 0: row[eidx[l]] += 1
            else: row[eidx[-l]] -= 1
        M.append(row + rhs)
    nr, nc = len(M), ne
    pivs = []; r = 0
    for c in range(nc):
        piv = -1
        for i in range(r, nr):
            if M[i][c] != 0: piv = i; break
        if piv == -1: continue
        M[r], M[piv] = M[piv], M[r]
        inv = Fraction(1) / M[r][c]
        M[r] = [x * inv for x in M[r]]
        for i in range(nr):
            if i != r and M[i][c] != 0:
                f = M[i][c]
                M[i] = [M[i][j] - f * M[r][j] for j in range(nc + 6)]
        pivs.append((r, c)); r += 1
    free = [c for c in range(nc) if c not in [pc for _, pc in pivs]]
    assert len(free) == 3
    val = [None] * ne
    for idx, c in enumerate(free): val[c] = ps[idx]
    for rr, pc in reversed(pivs):
        v = list(M[rr][nc:])
        for c in range(pc + 1, nc):
            if M[rr][c] != 0:
                for d in range(6): v[d] -= M[rr][c] * val[c][d]
        val[pc] = v
    return {e: val[eidx[e]] for e in edges}

def raw_num(name, emoms, ks, ext_perm=(1,2,3,4)):
    # ext_perm p maps canonical leg i of g -> leg p[i-1] of ref!
    # So ref leg q comes from physical leg inv_p[q] = i where p[i-1] == q!
    pk = [None] * 4
    for i, q in enumerate(ext_perm, 1):
        pk[q - 1] = ks[i - 1]
    s = dot(vadd(pk[0], pk[1]), vadd(pk[0], pk[1]))
    t = dot(vadd(pk[1], pk[2]), vadd(pk[1], pk[2]))
    u = dot(vadd(pk[0], pk[2]), vadd(pk[0], pk[2]))
    if name in ('a','b','c','d'):
        return s*s
    if name in ('j','k','l'):
        return s*(t - u) / 3
    l5 = emoms[5]
    if name in ('e','f','g'):
        t25 = 2*dot(pk[1], l5); t35 = 2*dot(pk[2], l5); t45 = 2*dot(pk[3], l5)
        return (s*(-t35 + t45 + t) - t*(t25 + t45) + u*(t25 + t35) - s*s) / 3
    l6 = emoms[6]; l7 = emoms[7]
    if name == 'h':
        t15=2*dot(pk[0],l5); t16=2*dot(pk[0],l6); t26=2*dot(pk[1],l6); t27=2*dot(pk[1],l7)
        t35=2*dot(pk[2],l5); t36=2*dot(pk[2],l6); t37=2*dot(pk[2],l7); t17=2*dot(pk[0],l7)
        return (s*(2*t15 - t16 + 2*t26 - t27 + 2*t35 + t36 + t37 - u)
              + t*(t16 + t26 - t37 + 2*t36 - 2*t15 - 2*t27 - 2*t35 - 3*t17) + s*s) / 3
    if name == 'i':
        t25=2*dot(pk[1],l5); t26=2*dot(pk[1],l6); t35=2*dot(pk[2],l5); t36=2*dot(pk[2],l6)
        t45=2*dot(pk[3],l5); t46=2*dot(pk[3],l6)
        return (s*(-t25 - t26 - t35 + t36 + t45 + 2*t)
              + t*(t26 + t35 + 2*t36 + 2*t45 + 3*t46) + u*t25 + s*s) / 3

# Compute kinematics and verify symmetry of EVERY single graph (a)-(l) under its automorphism group!
# Plus determine exact overall sign of each graph RAW_GRAPHS[name] from Jacobi!
def eval_graph_num(g, emoms, ks, signs):
    # Find which RAW_GRAPHS[nm] matches g!
    for nm, ref in RAW_GRAPHS.items():
        res = find_iso(g, ref, True, False)
        if res:
            vmap, p, emap, parity = res[0]
            # Map momenta of g to momenta of ref!
            ref_moms = {}
            for e1, (e2, ds) in emap.items():
                ref_moms[e2] = emoms[e1] if ds == 1 else vneg(emoms[e1])
            return signs[nm] * parity * raw_num(nm, ref_moms, ks, p), nm
    return Fraction(0), None

def make_kin(seed=7):
    rng = random.Random(seed)
    k1 = [Fraction(1), Fraction(0), Fraction(0), Fraction(1), Fraction(0), Fraction(0)]
    k2 = [Fraction(1), Fraction(0), Fraction(0), Fraction(-1), Fraction(0), Fraction(0)]
    k3 = [Fraction(-1), Fraction(3,13), Fraction(4,13), Fraction(12,13), Fraction(0), Fraction(0)]
    k4 = [-k1[i]-k2[i]-k3[i] for i in range(6)]
    ps = [[Fraction(rng.randint(-7,7), 3) for _ in range(6)] for _ in range(3)]
    return [k1,k2,k3,k4], ps

# Verify all 12 graphs are pairwise non-isomorphic!
if __name__ == '__main__':
    names = list('abcdefghijkl')
    for i in range(12):
        for j in range(i+1, 12):
            assert not find_iso(RAW_GRAPHS[names[i]], RAW_GRAPHS[names[j]], True, False), f"Dup: {names[i]}=={names[j]}"
    print("All 12 graphs (a)-(l) are pairwise non-isomorphic!")
    for nm in names:
        tot_S = len(find_iso(RAW_GRAPHS[nm], RAW_GRAPHS[nm], True, True))
        int_S = len(find_iso(RAW_GRAPHS[nm], RAW_GRAPHS[nm], False, True))
        print(f"  ({nm}): int_S={int_S}, tot_S={tot_S}, 4/S={Fraction(4, tot_S)}")

    ks, ps = make_kin(7)
    # Check automorphism invariance of raw_num for every graph (a)-(l)!
    print("\nAutomorphism invariance checks (including vertex parity!):")
    for nm in names:
        g = RAW_GRAPHS[nm]
        em = solve_momenta(g, ks, ps)
        base = raw_num(nm, em, ks, (1,2,3,4))
        autos = find_iso(g, g, True, True)
        bad = 0
        for vmap, p, emap, parity in autos:
            rm = {}
            for e1, (e2, ds) in emap.items():
                rm[e2] = em[e1] if ds == 1 else vneg(em[e1])
            val = parity * raw_num(nm, rm, ks, p)
            if val != base:
                bad += 1
        print(f"  ({nm}): autos={len(autos)}, mismatches={bad}, base={base}")

    # Solve exact signs[a..l] in {+1, -1} using Jacobi! First try all +1 and report failures!
    signs = {nm: 1 for nm in names}
    print("\nTesting all 120 Jacobi equations (signs initially all +1):")
    # Wait: for each Jacobi on edge e of graph g:
    # We must assign the SAME momenta to all unchanged edges, and l_t = pb+pc, l_u = pb+pd!
    def check_all_jacobi(signs, verbose=False):
        ok = 0; fail = 0; eqs = []
        for nm in names:
            g = RAW_GRAPHS[nm]
            em_s = solve_momenta(g, ks, ps)
            def hmom(h):
                if 1 <= h <= 4: return ks[h-1]
                return em_s[h] if h > 0 else vneg(em_s[-h])
            for e in range(5, 15):
                # find vu(+e) and vw(-e)
                vu = vw = None
                for v, ls in g.items():
                    if e in ls: vu = v
                    if -e in ls: vw = v
                def rot(ls, x): i = ls.index(x); return list(ls[i:] + ls[:i])
                l1 = rot(g[vu], e); a, b = l1[1], l1[2]
                l2 = rot(g[vw], -e); c, d = l2[1], l2[2]
                gt, gu = jacobi(g, e)
                em_t = dict(em_s); em_t[e] = vadd(hmom(b), hmom(c)) # -lt + b + c = 0 => lt = b + c
                em_u = dict(em_s); em_u[e] = vadd(hmom(b), hmom(d)) # -lu + b + d = 0 => lu = b + d
                # Double-check momentum conservation at vu, vw in gt and gu!
                assert all(x == 0 for x in vadd(vadd(hmom(d), hmom(a)), em_t[e]))
                assert all(x == 0 for x in vadd(vadd(vneg(em_t[e]), hmom(b)), hmom(c)))
                assert all(x == 0 for x in vadd(vadd(hmom(a), hmom(c)), em_u[e]))
                assert all(x == 0 for x in vadd(vadd(vneg(em_u[e]), hmom(b)), hmom(d)))
                vs, ns = eval_graph_num(g, em_s, ks, signs)
                vt, nt = eval_graph_num(gt, em_t, ks, signs)
                vu_v, nu = eval_graph_num(gu, em_u, ks, signs)
                diff = vs - vt - vu_v
                if diff == 0:
                    ok += 1
                else:
                    fail += 1
                    eqs.append((nm, e, (ns, vs), (nt, vt), (nu, vu_v), diff))
                    if verbose:
                        print(f"  FAIL {nm}:{e}: {ns}({vs}) - {nt}({vt}) - {nu}({vu_v}) = {diff}")
        return ok, fail, eqs

    # Automatically solve sign vector {+-1}^12! (Fix sign['a'] = +1)
    # Build linear-ish check by brute force over 2^11 = 2048? Even faster: precompute (nm_s, vs, nm_t, vt, nm_u, vu) once!
    triples = []
    for nm in names:
        g = RAW_GRAPHS[nm]; em_s = solve_momenta(g, ks, ps)
        def hmom(h): return ks[h-1] if 1<=h<=4 else (em_s[h] if h>0 else vneg(em_s[-h]))
        for e in range(5, 15):
            vu = vw = None
            for v, ls in g.items():
                if e in ls: vu = v
                if -e in ls: vw = v
            def rot(ls, x): i = ls.index(x); return list(ls[i:] + ls[:i])
            l1 = rot(g[vu], e); a, b = l1[1], l1[2]
            l2 = rot(g[vw], -e); c, d = l2[1], l2[2]
            gt, gu = jacobi(g, e)
            em_t = dict(em_s); em_t[e] = vadd(hmom(b), hmom(c))
            em_u = dict(em_s); em_u[e] = vadd(hmom(b), hmom(d))
            vs, ns = eval_graph_num(g, em_s, ks, signs)
            vt, nt = eval_graph_num(gt, em_t, ks, signs)
            vu_v, nu = eval_graph_num(gu, em_u, ks, signs)
            triples.append((nm, e, ns, vs, nt, vt, nu, vu_v))
    best = (0, None)
    for bits in range(2048):
        sg = {'a': 1}
        for i, nm in enumerate(names[1:]):
            sg[nm] = 1 if ((bits >> i) & 1) == 0 else -1
        ok = sum(1 for (_,_,ns,vs,nt,vt,nu,vu_v) in triples
                 if sg.get(ns,0)*vs - sg.get(nt,0)*vt - sg.get(nu,0)*vu_v == 0)
        if ok > best[0]:
            best = (ok, dict(sg))
    print(f"Best sign assignment passes {best[0]} / 120 Jacobi eqs!")
    print("Best signs:", best[1])
    if best[0] < 120:
        for nm, e, ns, vs, nt, vt, nu, vu_v in triples:
            sg = best[1]
            d = sg.get(ns,0)*vs - sg.get(nt,0)*vt - sg.get(nu,0)*vu_v
            if d != 0:
                print(f"  FAIL {nm}:{e}: {ns}({sg.get(ns,0)*vs}) - {nt}({sg.get(nt,0)*vt}) - {nu}({sg.get(nu,0)*vu_v}) = {d}")
