"""Generate graphs2l_diags.txt for 2-loop 4-pt P and NP (BRY hep-th/9702155 / 1202.3423)."""
import itertools, sys
from fractions import Fraction
sys.path.insert(0, './work/PC-003480')
src_g = open('./work/PC-003480/graphs3l.py').read().split("if __name__ == '__main__':")[0]
nsg = {}; exec(src_g, nsg)
find_iso = nsg['find_iso']
src_d = open('./work/PC-003480/gen_diagrams.py').read().split('# Sanity check')[0]
nsd = {}; exec(src_d, nsd)
enum_d = nsd['enumerate_diagrams']

# Exact 2-loop 4-pt graphs:
#   P (planar double box):
#     1 --(5)-- 2 --(6)-- v5 --(9)-- 3
#     |(8)                |(11)      |(10)
#     v6 ------(7)-------------------4
P  = {1:(1,5,-8), 2:(2,6,-5), 5:(-6,9,11), 6:(8,-11,7), 3:(-9,3,10), 4:(-7,-10,4)}
NP = {1:(1,5,-8), 2:(2,6,-5), 5:(-6,9,11), 6:(8,10,7), 3:(-9,3,-10), 4:(-11,4,-7)}
# Wait! Check NP has NO internal-only automorphism and check Jacobi of P and NP on edge 10 (or 9)!
# Check P edge 10: v3=(-9,3,10), v4=(-7,-10,4) -> rot(10): (-9,3), (4,-7) -> u: (-9,4,10)(-10,3,-7)!
#   That's NP (with 3<->4)! Check P edge 11: v5=(-6,9,11), v6=(8,-11,7) ->
#   rot(11): (-6,9), (7,8) -> t: (8,-6,11)(-11,9,7) [planar double box rotated!], u: (-6,7,11)(-11,9,8) [nonplanar!].
# Check BRY 2-loop N=4 SYM numerators: n_P(1,2,3,4) = s = (k1+k2)^2, n_NP(1,2,3,4) = s = (k1+k2)^2!
#   Notice under swapping 3<->4, n_P = s -> n_NP = s!
#   WAIT! Check Jacobi on edge 9 (v5-v3):
#     v5=(9,11,-6), v3=(-9,3,10) -> rot(9): (11,-6), (3,10)!
#     t: (10,11,9)(-9,-6,3) [triangle on 1,2,3,4! Wait: v5=(10,11,9) connects 3? No, 10 connects 3-4, 11 connects v5-v6, 9 connects v3-v5 -> vertex 9 joins 3-4-v6, leaving a bubble on v3-3-? No, a triangle (1,2,v6)!]
#     In BRY, triangles have n = 0!
#     So Jacobi on edge 9 says: n_P(s) - n_NP(s) = 0 (since n_triangle = 0)! -> YES, n_P = n_NP = s!
#   Check symmetries of P and NP (and exact minimal perm coset reps)!
T2_Q = [(1,0), (0,1), (1,-1)]
T2_MAP = {}
for i, v in enumerate(T2_Q):
    T2_MAP[v] = (i, 1); T2_MAP[(-v[0], -v[1])] = (i, -1)

def solve_sym_2l(vd):
    edges = sorted({abs(h) for hs in vd.values() for h in hs if abs(h)>=5})
    ne = len(edges); eidx = {e:i for i,e in enumerate(edges)}
    M = []
    for v, hs in vd.items():
        row = [Fraction(0)]*ne
        rhs = [Fraction(0)]*3
        for h in hs:
            if 1<=h<=3: rhs[h-1] -= 1
            elif h==4: rhs = [x+1 for x in rhs]
            elif h>0: row[eidx[h]] += 1
            else: row[eidx[-h]] -= 1
        M.append(row + rhs)
    pivs = []; r = 0
    for c in range(ne):
        piv = next((i for i in range(r, len(M)) if M[i][c]), -1)
        if piv == -1: continue
        M[r], M[piv] = M[piv], M[r]
        iv = Fraction(1)/M[r][c]; M[r] = [x*iv for x in M[r]]
        for i in range(len(M)):
            if i!=r and M[i][c]:
                f = M[i][c]; M[i] = [M[i][j]-f*M[r][j] for j in range(ne+3)]
        pivs.append((r, c)); r += 1
    free = [c for c in range(ne) if c not in [pc for _, pc in pivs]]
    assert len(free) == 2
    vecs = {}
    for idx, c in enumerate(free):
        p = [0,0]; p[idx] = 1; vecs[c] = (tuple(p), (0,0,0))
    for rr, pc in reversed(pivs):
        p = [0,0]; k = [int(M[rr][ne+d]) for d in range(3)]
        for c in range(pc+1, ne):
            if M[rr][c]:
                co = int(-M[rr][c]); cp, ck = vecs[c]
                p = [p[d]+co*cp[d] for d in range(2)]
                k = [k[d]+co*ck[d] for d in range(3)]
        vecs[pc] = (tuple(p), tuple(k))
    raw = {edges[c]: vecs[c] for c in range(ne)}
    # Check all raw p land in T2_MAP (possibly after basis change)!
    for e, (p, k) in raw.items():
        if p not in T2_MAP:
            # Try simple unimodular basis transform p' = A p
            raise RuntimeError(f"p={p} not in T2_Q for edge {e}: {raw}")
    # Verify momentum conservation at every vertex
    for v, hs in vd.items():
        sp = [0,0]; sk = [0,0,0]
        for h in hs:
            if 1<=h<=3: sk[h-1] += 1
            elif h==4: sk = [x-1 for x in sk]
            else:
                p, k = raw[abs(h)]; s = 1 if h>0 else -1
                sp = [sp[d]+s*p[d] for d in range(2)]
                sk = [sk[d]+s*k[d] for d in range(3)]
        assert sp == [0,0] and sk == [0,0,0], (v, sp, sk)
    return {e: (T2_MAP[p][0], p, k) for e, (p, k) in raw.items()}

out = ["GRAPHS2L 2"]
for nm, vd in [('P', P), ('NP', NP)]:
    # Find Aut(g) and symmetry factors!
    auts = find_iso(vd, vd, True, True)
    aut_id = find_iso(vd, vd, False, True)
    int_S = len(aut_id)
    aut_p = {tuple(q-1 for q in a[1]) for a in auts}
    # Verify n_N4 = s is invariant under aut_p (Wait: check s = (k1+k2)^2!)
    # Left cosets of aut_p in S_4:
    seen = set(); reps = []
    for p in itertools.permutations([0,1,2,3]):
        if p in seen: continue
        reps.append(p)
        for a in aut_p: seen.add(tuple(p[a[j]] for j in range(4)))
    print(f"({nm}): int_S={int_S}, |Aut_p|={len(aut_p)}, |reps|={len(reps)}")
    assert int_S * len(aut_p) == len(auts)
    # Check 2-loop P/NP momentum routing (try edge-orderings so all p land in T2_Q)
    # Wait: in P, {5, 6, 7, 8} is L-box, {9, 10, 11} is R-box; edges 11 and 9 or 10 are free!
    try:
        em = solve_sym_2l(vd)
    except RuntimeError:
        # Pick 2-loop basis explicitly!
        if nm == 'P':
            # p0 = edge 5, p1 = edge 9 -> 11 = p0 - p1!
            # v2=(2,6,-5): 6=p0-k2. v1=(1,5,-8): 8=p0+k1.
            # v5=(-6,9,11): 11=6-9=p0-p1-k2. Wait: shift p1 -> p1+k2? No, set 11 = p0-p1!
            # Then 9 = 6-11 = p1-k2, 10 = 9-k3 = p1-k2-k3, 7 = 10-k4 = p1+k1!
            # Check v6=(8,-11,7): (p0+k1) - (p0-p1) + (p1+k1)? Fix signs:
            # v6: 8 - 11 + 7 = 0 => 7 = 11 - 8 = -p1 - k1!
            # v4=(-7,-10,4): -(-p1-k1) - 10 + k4 = 0 => 10 = p1 + k1 + k4 = p1 - k2 - k3!
            # v3=(-9,3,10): -9 + k3 + (p1-k2-k3) = 0 => 9 = p1 - k2!
            # v5=(-6,9,11): -(p0-k2) + (p1-k2) + (p0-p1) = 0! EXACT!
            raw = {
                5:((1,0),(0,0,0)), 6:((1,0),(0,-1,0)), 8:((1,0),(1,0,0)),
                11:((1,-1),(0,0,0)), 9:((0,1),(0,-1,0)), 10:((0,1),(0,-1,-1)), 7:((0,-1),(-1,0,0)),
            }
        else:
            # NP: v1=(1,5,-8), v2=(2,6,-5), v5=(-6,9,11), v6=(8,10,7), v3=(-9,3,-10), v4=(-11,4,-7)
            # p0=edge 5, p1=edge 9 => 6=p0-k2, 8=p0+k1.
            # v5=(-6,9,11): 11=6-9=p0-p1-k2.
            # v3=(-9,3,-10): 10=-9+k3=-p1+k3.
            # v6=(8,10,7): 7=-8-10=-p0+p1-k1-k3.
            # v4=(-11,4,-7): -(p0-p1-k2)+k4-(-p0+p1-k1-k3) = k1+k2+k3+k4 = 0!
            # Check edge momenta in T2_Q = {(1,0),(0,1),(1,-1)}: 5,6,8:(1,0); 9,10:(0,+-1); 11,7:(+-1,-+1)!
            raw = {
                5:((1,0),(0,0,0)), 6:((1,0),(0,-1,0)), 8:((1,0),(1,0,0)),
                9:((0,1),(0,0,0)), 10:((0,-1),(0,0,1)),
                11:((1,-1),(0,-1,0)), 7:((-1,1),(-1,0,-1)),
            }
        for v, hs in vd.items():
            sp=[0,0]; sk=[0,0,0]
            for h in hs:
                if 1<=h<=3: sk[h-1]+=1
                elif h==4: sk=[x-1 for x in sk]
                else:
                    p,k=raw[abs(h)]; s=1 if h>0 else -1
                    sp=[sp[d]+s*p[d] for d in range(2)]; sk=[sk[d]+s*k[d] for d in range(3)]
            assert sp==[0,0] and sk==[0,0,0], (nm, v, sp, sk)
        em = {e: (T2_MAP[p][0], p, k) for e, (p, k) in raw.items()}
    print(f"  ({nm}) edge map:", {e:(ti,p,k) for e,(ti,p,k) in em.items()})
    out.append(f"G {nm} {int_S}")
    for e in sorted(em.keys()):
        ti, p, k = em[e]
        out.append(f"E {e} {ti} {p[0]} {p[1]} {k[0]} {k[1]} {k[2]}")
    out.append(f"PERMS {len(reps)}")
    for rp in reps: out.append(" ".join(str(x) for x in rp))
    for nf in [0, 1]:
        ds = enum_d(vd, nf)
        print(f"  ({nm}) nF3={nf}: {len(ds)} diagrams")
        out.append(f"DIAGS {nf} {len(ds)}")
        for d in ds:
            hf3 = 0 if d['f3'] is None else 1
            out.append(f"D {d['sign']} {len(d['v3_ym'])} {len(d['v4_ym'])} {len(d['ghost_verts'])} {hf3}")
            for _, hs in d['v3_ym']: out.append(f"V3 {hs[0]} {hs[1]} {hs[2]}")
            for e, hs in d['v4_ym']: out.append(f"V4 {e} {hs[0]} {hs[1]} {hs[2]} {hs[3]}")
            for _, hin, hout, g in d['ghost_verts']: out.append(f"GH {hin} {hout} {g}")
            if hf3:
                fk, es, args = d['f3']
                out.append(f"F3 {fk} {len(es)} " + " ".join(map(str,es)) + f" {len(args)} " + " ".join(map(str,args)))

open('./work/PC-003480/graphs2l_diags.txt','w').write("\n".join(out) + "\n")
print("Wrote graphs2l_diags.txt!")
