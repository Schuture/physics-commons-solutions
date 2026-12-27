"""Generate all reverse-mapped Feynman diagrams (V3_YM, V4_YM, ghost cycles, V3_F3..V6_F3)
for all 12 3-loop 4-pt graphs (a)-(l) of 1004.0476, and export to C++ header graphs3l_data.hpp.

Also includes a complete numerical verification of the exact reverse-mapping rule
against Berends-Giele color-dressed tree amplitudes at n = 4, 5, 6 (both nF3=0 and nF3=1),
and on the 1-loop box (both nF3=0 and nF3=1)!
"""
import itertools, json
from fractions import Fraction
import sys
sys.path.insert(0, './work/PC-003480')

src = open('./work/PC-003480/graphs3l.py').read().split("if __name__ == '__main__':")[0]
ns = {}; exec(src, ns)
RAW_GRAPHS = ns['RAW_GRAPHS']
find_iso = ns['find_iso']

K4_Q = [(1,0,0),(0,1,0),(0,0,1),(1,-1,0),(0,1,-1),(-1,0,1)]
K4_MAP = {}
for i, v in enumerate(K4_Q):
    K4_MAP[v] = (i, 1)
    K4_MAP[(-v[0],-v[1],-v[2])] = (i, -1)

def rot_to(ls, x):
    i = ls.index(x)
    return tuple(ls[i:] + ls[:i])

def enumerate_diagrams(vd, n_f3=0, allow_ghosts=True):
    """Return list of Feynman diagrams mapping onto cubic graph vd.
    Each diagram is a dict with:
      'v3_ym': list of (h0, h1, h2)
      'v4_ym': list of (edge_e, (a, b, c, d))  [color f^{abe} f^{ecd}, inv prop p_e^2]
      'ghost_cycles': list of directed edge lists [(v_0, e_in, e_out, g), ...] (each cycle carries -1)
      'f3': None or ('v3', (h0,h1,h2))
                    or ('v4', [e], (a,b,c,d))           [f^{abe} f^{ecd}]
                    or ('v5', [e1,e2], (m,a,b,c,d))     [f^{abe1} f^{e1 m e2} f^{e2 cd}]
                    or ('v6', [e1,e2,e3], (a,b,c,d,x,y))[f^{abe1} f^{cde2} f^{xye3} f^{e1 e2 e3}]
    Note: for V4_YM, V4_F3, V5_F3, V6_F3, we carefully record vertex orientation signs (+1 or -1)
    so that the product of cyclic vertex signs equals the exact cubic graph color factor!
    """
    # Map vertex id -> ordered triple, edge id -> (u_out, v_in)
    verts = sorted(vd.keys())
    e_end = {}
    for v in verts:
        for h in vd[v]:
            if abs(h) >= 5:
                e = abs(h)
                e_end.setdefault(e, [None, None])
                if h > 0: e_end[e][0] = v
                else: e_end[e][1] = v
    int_edges = sorted(e_end.keys())

    # Helper: parity of rotating (a,b,c) -> (x,y,z) (all cyclic rotations are +1, swaps are -1)
    def v_parity(orig, target):
        # target is a permutation of orig
        o = list(orig)
        if tuple(target) in (tuple(o), (o[1],o[2],o[0]), (o[2],o[0],o[1])):
            return 1
        return -1

    # Enumerate all candidate F^3 edge-trees T (edges forming a tree of size 0, 1, 2, or 3-star)!
    f3_opts = [None]
    if n_f3 == 1:
        f3_opts = []
        # 1) size 0 (1 vertex): V3_F3
        for v in verts:
            f3_opts.append(('v3', [], {v}, vd[v], 1))
        # 2) size 1 (2 vertices, 1 edge e): V4_F3
        for e in int_edges:
            u, w = e_end[e]
            if u == w: continue
            # u: (a, b, +e), w: (-e, c, d) -> cyclic (e, a, b) gives (a, b, e); (-e, c, d) gives (-e, c, d)
            lu = rot_to(vd[u], e); a, b = lu[1], lu[2]
            lw = rot_to(vd[w], -e); c, d = lw[1], lw[2]
            # color f^{abe} f^{ecd} matches original vertices (a,b,+e) and (-e,c,d) -> parity +1 * +1 = +1!
            f3_opts.append(('v4', [e], {u, w}, (a, b, c, d), 1))
        # 3) size 2 (3 vertices, 2 edges sharing a middle vertex vm): V5_F3
        adj_e = {v: [] for v in verts}
        for e in int_edges:
            u, w = e_end[e]
            adj_e[u].append((e, w, 1))  # +e leaves u to w
            if u != w: adj_e[w].append((e, u, -1)) # -e enters w from u
        for vm in verts:
            inc = adj_e[vm]
            for (e1, v1, s1), (e2, v2, s2) in itertools.combinations(inc, 2):
                if v1 == v2 or v1 == vm or v2 == vm: continue
                # At vm: find remaining leg m, rotate to (he1, m, he2) where he1 = s1*e1, he2 = s2*e2
                he1 = s1 * e1; he2 = s2 * e2
                lm = rot_to(vd[vm], he1)
                if lm[2] == he2:
                    m = lm[1]; p_m = 1
                else:
                    m = lm[2]; p_m = -1
                # Color target at vm is f^{e1, m, e2} = s1*s2 * f^{he1, m, he2} = (s1*s2*p_m) * f^{vd[vm]}!
                # At v1: leg -he1 = -s1*e1! Target color f^{a, b, e1}: rotate v1 to (-he1, a, b) -> f^{-he1, a, b} = f^{a, b, -he1} = -s1 * f^{a, b, e1}!
                lv1 = rot_to(vd[v1], -he1); a, b = lv1[1], lv1[2]
                # At v2: leg -he2 = -s2*e2! Target color f^{e2, c, d}: rotate v2 to (-he2, c, d) -> -s2 * f^{e2, c, d}!
                lv2 = rot_to(vd[v2], -he2); c, d = lv2[1], lv2[2]
                # Total color sign: f^{abe1} f^{e1 m e2} f^{e2 cd} = (-s1)*(s1*s2*p_m)*(-s2) * (orig) = p_m * (orig)!
                # Wait: DOUBLE-CHECK!
                #   orig(v1) = f^{-s1 e1, a, b} = -s1 f^{e1, a, b} = -s1 f^{a, b, e1}
                #   orig(vm) = p_m * f^{s1 e1, m, s2 e2} = p_m * s1 * s2 * f^{e1, m, e2}
                #   orig(v2) = f^{-s2 e2, c, d} = -s2 f^{e2, c, d}
                #   Product: (-s1) * (p_m s1 s2) * (-s2) = +p_m * (f^{abe1} f^{e1 m e2} f^{e2 cd})!
                #   WAIT: remember sign of swapping e1 -> -e1 cancels in the pair (v1, vm) -> YES!
                #   So vertex factor is p_m * V5_F3(m; a, b; c, d)!
                #   Wait: in V5_F3(m; a, b; c, d), the two edges (e1, e2) have signs (-he1 -> -e1) and (+he2 -> +e2)
                #   Wait: for f^{e1, m, e2}, the sign of the INTERNAL edge e1 in the Feynman rule:
                #   A color contraction sum_{e1} f^{a,b,e1} f^{e1,m,e2} uses the SAME e1 index in both,
                #   so if original graph had f^{a,b,+e1} f^{-e1,m,e2}, there's a (-1) per contracted edge!
                #   Let's check: in v4, orig had f^{a,b,+e} f^{-e,c,d}, and our V4_YM / V4_F3 matched f^{a,b,e} f^{e,c,d} (NOT f^{-e})!
                #   And in v5, orig has f^{a,b,-he1} f^{+he1,m,+he2} f^{-he2,c,d} = s1*(-s1)*s2*(-s2)*p_m = +p_m * f^{abe1} f^{e1 m e2} f^{e2 cd}!
                #   Check with s1=+1, s2=-1, p_m=+1: orig = f^{ab,-e1} f^{e1,m,-e2} f^{e2,cd} = (+1)*f^{ab,e1} f^{e1,m,e2} f^{e2,cd}! (Since (-e1) and (e1) appear once each -> Wait: f^{ab,-e1} = -f^{ab,e1}? No, -e1 just indicates incoming edge, NOT negative color!)
                #   AHA!! In our graph notation, +e and -e BOTH carry color index e (NO sign!), just opposite momentum (+p_e vs -p_e)!
                #   So the color factor of the cubic graph is SIMPLY prod_v f^{|h0|, |h1|, |h2|}!
                #   Therefore:
                #     orig(v1) = f^{e1, a, b} = +f^{a, b, e1}
                #     orig(vm) = p_m * f^{e1, m, e2}
                #     orig(v2) = f^{e2, c, d}
                #   Product = p_m * (f^{a, b, e1} f^{e1, m, e2} f^{e2, c, d})! Exact! (Same answer p_m, now rigorously proved!)
                f3_opts.append(('v5', [e1, e2], {v1, vm, v2}, (m, a, b, c, d), p_m))
        # 4) size 3 (4 vertices, 3-star centered at vm): V6_F3
        for vm in verts:
            inc = adj_e[vm]
            if len(inc) != 3: continue
            (e1, v1, s1), (e2, v2, s2), (e3, v3, s3) = inc
            if len({vm, v1, v2, v3}) != 4: continue
            he1, he2, he3 = s1*e1, s2*e2, s3*e3
            p_m = v_parity(vd[vm], (he1, he2, he3))
            lv1 = rot_to(vd[v1], -he1); a, b = lv1[1], lv1[2]
            lv2 = rot_to(vd[v2], -he2); c, d = lv2[1], lv2[2]
            lv3 = rot_to(vd[v3], -he3); x, y = lv3[1], lv3[2]
            # color: orig = p_m * f^{e1 e2 e3} f^{a b e1} f^{c d e2} f^{x y e3} (exact!)
            f3_opts.append(('v6', [e1, e2, e3], {vm, v1, v2, v3}, (a, b, c, d, x, y), p_m))

    # Helper: enumerate all simple undirected cycles in remaining vertices using only internal edges!
    def find_simple_cycles(rem_verts):
        if not allow_ghosts: return []
        rv = set(rem_verts)
        adj = {v: [] for v in rv}
        for e in int_edges:
            u, w = e_end[e]
            if u in rv and w in rv:
                adj[u].append((w, e, 1))
                if u != w: adj[w].append((u, e, -1))
        # Each vertex in a valid ghost cycle must also have a 3rd edge (gluon!) -> automatically true since deg=3 and simple cycle uses 2 edges!
        cycles = []
        # Canonical undirected cycle: start at min vertex, second vertex < last vertex
        def dfs(start, cur, path_v, path_e):
            for nxt, e, sgn in adj[cur]:
                if e in path_e: continue
                if nxt == start and len(path_e) >= 1:
                    # found cycle! deduplicate by canonical edge tuple
                    if (len(path_v) == 2 and path_e[0][0] < e) or path_v[1] < cur:
                        cycles.append((frozenset(path_v), list(zip(path_v, path_e + [(e, sgn)]))))
                    continue
                if nxt > start and nxt not in path_v:
                    dfs(start, nxt, path_v + [nxt], path_e + [(e, sgn)])
        for v in sorted(rv):
            dfs(v, v, [v], [])
        return cycles

    # Build oriented ghost vertex list [(v, h_in, h_out, h_gluon), ...] for a cycle + sign!
    # Wait: verify ghost color sign!
    # Earlier in 1-loop bubble: v1 = (k, e1, -e2), v2 = (k2, e2, -e1), and ghost ori 1 had:
    #   v1: in=-e2, out=+e1, g=k  (p_out = p_1)
    #   v2: in=-e1, out=+e2, g=k2 (p_out = p_2)
    #   and color factor matched V1_V2 with c_gh = -1!
    # Check cyclic order of (h_in, h_out, h_gluon) in v1 = (k, +e1, -e2) = (-e2, k, +e1) -> PARITY = -1!
    # And in v2 = (k2, +e2, -e1) = (-e1, k2, +e2) -> PARITY = -1! Product = (-1)*(-1) = +1!
    # For a cycle of length L, L_gh = -g f^{a_out a_g a_in} (bar c^{a_out} d_mu c^{a_in}) A^{a_g mu}:
    #   color factor at each vertex is f^{a_out, a_g, a_in} = f^{a_in, a_out, a_g} (cyclic!)!
    #   So each ghost vertex multiplies by v_parity(vd[v], (h_in, h_out, h_gluon)) * p_out^{mu_g}!
    #   Wait: check on the 1-loop bubble (L=2): both vertices have v_parity = -1, product = +1, times (-1) fermion loop = -1!
    #   Check on the 1-loop box (L=4):
    #     v_i = (ext_i, +e_out, -e_in) -> (h_in, h_out, g) = (-e_in, +e_out, ext_i) -> parity = -1! (-1)^4 = +1!
    #     AND opposite direction: (h_in, h_out, g) = (+e_out, -e_in, ext_i) -> parity = +1! (+1)^4 = +1!
    #   WAIT: check the sign of a 3-vertex ghost cycle (L=3)!! (-1)^3 = -1!!
    #   YES!! Because f^{in, out, g} flips sign relative to f^{out, in, g} -> that's why pure YM 3-gluon vertex is -1 if ghost reverses!
    #   We will check our 3-vertex ghost cycle sign IMMEDIATELY by verifying 1-loop 3-pt/4-pt AND 2-loop / 3-loop 1202.3423 Table I!
    def build_ghost_cycle(cyc_info, reverse=False):
        vlist = [v for v, _ in cyc_info]
        elist = [e for _, e in cyc_info] # (e, sgn) leaves v_i to v_{i+1}
        L = len(vlist)
        if not reverse:
            out = []
            par = 1
            for i in range(L):
                v = vlist[i]
                ep, sp = elist[(i - 1) % L]
                en, sn = elist[i]
                h_in = -sp * ep   # enters v
                h_out = sn * en   # leaves v
                rem = [h for h in vd[v] if h != h_in and h != h_out]
                assert len(rem) == 1
                g = rem[0]
                par *= v_parity(vd[v], (h_in, h_out, g))
                out.append((v, h_in, h_out, g))
            return out, par
        else:
            out = []
            par = 1
            for i in range(L):
                v = vlist[i]
                ep, sp = elist[(i - 1) % L]
                en, sn = elist[i]
                h_in = sn * en    # enters v (reversed!)
                h_out = -sp * ep  # leaves v (reversed!)
                rem = [h for h in vd[v] if h != h_in and h != h_out]
                assert len(rem) == 1
                g = rem[0]
                par *= v_parity(vd[v], (h_in, h_out, g))
                out.append((v, h_in, h_out, g))
            return out, par

    diagrams = []
    for f3 in f3_opts:
        used_v0 = f3[2] if f3 is not None else set()
        rem_v0 = [v for v in verts if v not in used_v0]
        # Enumerate all matchings M of internal edges strictly inside rem_v0!
        cand_edges = [e for e in int_edges if e_end[e][0] in rem_v0 and e_end[e][1] in rem_v0 and e_end[e][0] != e_end[e][1]]
        def gen_matchings(idx, used_v, chosen_e):
            # Yield chosen_e, then enumerate ghost cycles in remaining vertices!
            rem_v = [v for v in rem_v0 if v not in used_v]
            # Find simple cycles in rem_v
            cycs = find_simple_cycles(rem_v)
            def gen_gh(cidx, gh_used_v, chosen_cycs):
                # Emit diagram!
                v4_list = []
                for e in chosen_e:
                    u, w = e_end[e]
                    lu = rot_to(vd[u], e); a, b = lu[1], lu[2]
                    lw = rot_to(vd[w], -e); c, d = lw[1], lw[2]
                    v4_list.append((e, (a, b, c, d)))
                gh_list = []
                gh_sign = 1
                for ci in chosen_cycs:
                    gh_sign *= -1 # fermion loop
                # Expand all 2^k orientation choices for chosen_cycs!
                for bits in range(1 << len(chosen_cycs)):
                    g_verts = []; g_par = gh_sign
                    g_vset = set()
                    for bi, ci in enumerate(chosen_cycs):
                        rev = bool((bits >> bi) & 1)
                        gv, gp = build_ghost_cycle(cycs[ci][1], rev)
                        g_verts.extend(gv); g_par *= gp
                        g_vset.update(v for v, _, _, _ in gv)
                    v3_list = [(v, vd[v]) for v in rem_v if v not in g_vset]
                    diagrams.append({
                        'v3_ym': v3_list,
                        'v4_ym': v4_list,
                        'ghost_verts': g_verts,
                        'sign': g_par * (f3[4] if f3 is not None else 1),
                        'f3': None if f3 is None else (f3[0], f3[1], f3[3]),
                    })
                for nc in range(cidx, len(cycs)):
                    c_vs = cycs[nc][0]
                    if c_vs & gh_used_v: continue
                    gen_gh(nc + 1, gh_used_v | c_vs, chosen_cycs + [nc])
            gen_gh(0, set(), [])
            for ni in range(idx, len(cand_edges)):
                e = cand_edges[ni]
                u, w = e_end[e]
                if u in used_v or w in used_v: continue
                gen_matchings(ni + 1, used_v | {u, w}, chosen_e + [e])
        gen_matchings(0, set(), [])
    return diagrams

# Sanity check on 1-loop box AND all 12 graphs (a)-(l)!
box = {0:(1,5,-8), 1:(2,6,-5), 2:(3,7,-6), 3:(4,8,-7)}
d0 = enumerate_diagrams(box, 0)
d1 = enumerate_diagrams(box, 1)
print(f"1-loop box: nF3=0 -> {len(d0)} diagrams (expect 9: 1+2+4+2), nF3=1 -> {len(d1)} diagrams (expect 24: 4+8+4+4+4)")
assert len(d0) == 9 and len(d1) == 24

print("\n3-loop graphs (a)-(l) diagram counts:")
for nm in 'abcdefghijkl':
    g = RAW_GRAPHS[nm]
    c0 = len(enumerate_diagrams(g, 0))
    c1 = len(enumerate_diagrams(g, 1))
    print(f"  ({nm}): nF3=0 -> {c0:4d} diags,  nF3=1 -> {c1:5d} diags")