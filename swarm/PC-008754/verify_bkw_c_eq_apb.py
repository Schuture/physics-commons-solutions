"""
Reproducible numerical verification for Theorem A (exact positive BKW coupling
on the anisotropic antiferroelectric curve c = a + b, Delta = -1, q = 4) of PC-008754:
  1. Periodic 4x2 even annulus at lam = 0 (c = a + b) for (a,b,c) = (1.4,0.6,2.0) and (0.6,1.4,2.0):
     verifies exact weight match between the 6V measure mu^-_A (h_out=2, h_in in 4Z+2),
     the loop expansion, and critical anisotropic FK(q=4) conditioned on {S_{ell_nc} in 4Z}.
  2. Planar even annulus WITH an outer boundary chord (0,4)-(1,3) for (1.4,0.6,2.0) and (0.6,1.4,2.0):
     verifies k(eta_tilde) + k^*(eta_tilde) - ell(eta) = 1, even parity of ell_nc(eta),
     closed formula ell = 2k + |eta| + |E_bdy| - |V_even| - 2, exact 6V weights for all 512
     valid height functions, and exact conditional law P(eta_e = 1 | h) = w_e / c independently
     across type-c edges.
  3. Exact SRW parity identity P(S_N == r mod 4) = 1/2 for all even N in {2,...,20} and r in {0,2}.
"""
import cmath
import math
from collections import defaultdict
from itertools import product


def uf_components(verts, edges):
    par = {v: v for v in verts}
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    k = len(verts)
    for u, v in edges:
        ru, rv = find(u), find(v)
        if ru != rv:
            par[ru] = rv
            k -= 1
    return k, find


def check_periodic_annulus(t):
    """W=4, H=2 periodic even annulus at lam=0 (q=4, c=a+b=2)."""
    a = 2.0 * (1.0 - t)
    b = 2.0 * t
    c = 2.0
    W = 4
    verts = [(i, j) for j in (2, 3) for i in range(W)]

    sixv_weights = defaultdict(float)
    fk_loop_sum_4Z = 0.0
    for bits in product((0, 1), repeat=8):
        adj = {}
        def add_edge(u, v, info):
            adj.setdefault(u, []).append((v, info))
            adj.setdefault(v, []).append((u, info))
        for i in (0, 2):
            add_edge(('V', i, 2), ('V', i + 1, 2), ('bdy_bot',))
            add_edge(('V', i, 4), ('V', i + 1, 4), ('bdy_top',))
        ew = 1.0
        for idx, (i, j) in enumerate(verts):
            open_e = bits[idx]
            W_e, E_e = ('H', i, j), ('H', (i + 1) % W, j)
            S_e, N_e = ('V', i, j), ('V', i, j + 1)
            is_Ea = ((i + j) % 2 == 0)
            if is_Ea:
                if open_e:
                    ew *= (a / b)
                    add_edge(W_e, N_e, ('v', i, j))
                    add_edge(S_e, E_e, ('v', i, j))
                else:
                    add_edge(W_e, S_e, ('v', i, j))
                    add_edge(N_e, E_e, ('v', i, j))
            else:
                if open_e:
                    ew *= (b / a)
                    add_edge(W_e, S_e, ('v', i, j))
                    add_edge(N_e, E_e, ('v', i, j))
                else:
                    add_edge(W_e, N_e, ('v', i, j))
                    add_edge(S_e, E_e, ('v', i, j))

        visited = set()
        loop_data = []
        for start in adj:
            if start in visited:
                continue
            loop = []
            cur, prev, prev_info = start, None, None
            while True:
                visited.add(cur)
                nl = adj[cur]
                if prev is None:
                    nxt, info = nl[0]
                elif nl[0][0] == prev and nl[0][1] == prev_info:
                    nxt, info = nl[1]
                else:
                    nxt, info = nl[0]
                loop.append((cur, nxt, info))
                prev, prev_info, cur = cur, info, nxt
                if cur == start:
                    break
            dx = 0.0
            for u, v, info in loop:
                if info[0] in ('bdy_bot', 'bdy_top'):
                    dx += 1.0 if (v[1] - u[1]) % W == 1 else -1.0
                else:
                    _, i, j = info
                    ru = 0.0 if u[0] == 'V' else (-0.5 if u[1] == i else 0.5)
                    rv = 0.0 if v[0] == 'V' else (-0.5 if v[1] == i else 0.5)
                    dx += rv - ru
            loop_data.append((loop, round(dx) != 0, round(dx)))

        n_c = sum(1 for _, nc, _ in loop_data if not nc)
        n_nc = sum(1 for _, nc, _ in loop_data if nc)
        assert n_nc % 2 == 0
        fk_loop_sum_4Z += ew * (2.0 ** n_c) * (2.0 ** (n_nc - 1) if n_nc > 0 else 1.0)

        for eps_t in product((1, -1), repeat=len(loop_data)):
            dh = 0
            v_types = {}
            for l_idx, eps in enumerate(eps_t):
                loop, is_nc, dx = loop_data[l_idx]
                if is_nc:
                    dh += -round(dx / W) * eps
                for u, v, info in loop:
                    if info[0] == 'v':
                        a_from, a_to = (u, v) if eps == 1 else (v, u)
                        v_types.setdefault((info[1], info[2]), []).append((a_from, a_to))
            if dh % 4 != 0:
                continue
            h_dict = {}
            for (i, j), arcs in v_types.items():
                dirs = {}
                for a_from, a_to in arcs:
                    for node, state in ((a_from, 'in'), (a_to, 'out')):
                        lbl = ('W' if node[1] == i else 'E') if node[0] == 'H' else ('S' if node[2] == j else 'N')
                        dirs[lbl] = state
                h_dict[(i, j)] = (dirs['W'], dirs['E'], dirs['S'], dirs['N'])
            sixv_weights[(dh, tuple(sorted(h_dict.items())))] += ew

    scale = (a * b) ** 4
    max_err = 0.0
    z_6v_direct = 0.0
    for (dh, h_items), w in sixv_weights.items():
        wt_abc = 1.0
        for (i, j), (dW, dE, dS, dN) in h_items:
            if dW == dS and dW != dE:
                wt_abc *= a
            elif dW == dN and dW != dE:
                wt_abc *= b
            elif dW == dE and dS == dN and dW != dS:
                wt_abc *= c
            else:
                raise RuntimeError("Ice rule violated")
        z_6v_direct += wt_abc
        max_err = max(max_err, abs(w * scale - wt_abc))
    assert max_err < 1e-11
    assert abs(sum(sixv_weights.values()) * scale - z_6v_direct) < 1e-10
    assert abs(fk_loop_sum_4Z * scale - z_6v_direct) < 1e-10
    print(f"[Periodic 4x2 annulus] (a,b,c)=({a:.1f},{b:.1f},{c:.1f}): |configs|={len(sixv_weights)}, "
          f"Z={z_6v_direct:.6f}, max_err={max_err:.3e}")


def check_planar_annulus_with_chord(a, b):
    """Planar even annulus with outer boundary chord (0,4)-(1,3) at c = a + b."""
    c = a + b
    gamma_in = [(0, 0), (1, 1), (0, 2), (-1, 1)]
    gamma_out = [
        (-2, 0), (-3, 1), (-2, 2), (-1, 3), (0, 4), (1, 5), (2, 4),
        (1, 3), (2, 2), (3, 1), (2, 0), (1, -1), (0, -2), (-1, -1),
    ]

    def pt_in_poly(x, y, poly):
        ins = False
        n = len(poly)
        for k in range(n):
            x1, y1 = poly[k]
            x2, y2 = poly[(k + 1) % n]
            if (y1 > y) != (y2 > y) and x < x1 + (y - y1) * (x2 - x1) / (y2 - y1):
                ins = not ins
        return ins

    def eset(poly):
        return {tuple(sorted((poly[k], poly[(k + 1) % len(poly)]))) for k in range(len(poly))}

    bdy_all = eset(gamma_in) | eset(gamma_out)
    V_even = sorted(set(gamma_in) | set(gamma_out))
    V_odd = []
    for x in range(-4, 5):
        for y in range(-3, 6):
            if pt_in_poly(x, y, gamma_out) and not pt_in_poly(x, y, gamma_in):
                if (x + y) % 2 == 0 and (x, y) not in V_even:
                    V_even.append((x, y))
                elif (x + y) % 2 == 1:
                    V_odd.append((x, y))
    Ve_s, Vo_s = set(V_even), set(V_odd)
    E_int, e_info = [], []
    for u in V_even:
        for dx, dy in ((1, 1), (1, -1)):
            v = (u[0] + dx, u[1] + dy)
            e = tuple(sorted((u, v)))
            if v in Ve_s and e not in bdy_all:
                mx, my = (u[0] + v[0]) / 2.0, (u[1] + v[1]) / 2.0
                if pt_in_poly(mx, my, gamma_out) and not pt_in_poly(mx, my, gamma_in):
                    E_int.append(e)
                    if dx == dy:
                        o1, o2, we, wbe = (u[0], u[1] + 1), (u[0] + 1, u[1]), a, b
                    else:
                        o1, o2, we, wbe = (u[0] + 1, u[1]), (u[0], u[1] - 1), b, a
                    assert o1 in Vo_s and o2 in Vo_s
                    e_info.append((u, v, o1, o2, we, wbe))
    assert ((0, 4), (1, 3)) in E_int

    def mid(ev, od):
        return (ev, od)

    bdy_mids_adj = defaultdict(list)
    for u, v in bdy_all:
        is_Ea = ((v[0] - u[0]) == (v[1] - u[1]))
        o_cands = [(u[0], u[1] + 1), (u[0] + 1, u[1])] if is_Ea else [(u[0] + 1, u[1]), (u[0], u[1] - 1)]
        o_in = [o for o in o_cands if o in Vo_s]
        assert len(o_in) == 1
        o = o_in[0]
        bdy_mids_adj[mid(u, o)].append(mid(v, o))
        bdy_mids_adj[mid(v, o)].append(mid(u, o))

    def angle_hole(ev, o):
        return math.atan2((ev[1] + o[1]) / 2.0 - 1.0, (ev[0] + o[0]) / 2.0)

    def wrap(da):
        while da <= -math.pi:
            da += 2 * math.pi
        while da > math.pi:
            da -= 2 * math.pi
        return da

    ratio_set = set()
    bkw_6v = defaultdict(float)
    bkw_cond = defaultdict(lambda: defaultdict(float))
    for bits in product((0, 1), repeat=len(E_int)):
        open_e = [E_int[i] for i, bit in enumerate(bits) if bit]
        closed_e = [(e_info[i][2], e_info[i][3]) for i, bit in enumerate(bits) if not bit]
        k_p, _ = uf_components(V_even, list(bdy_all) + open_e)
        k_d, _ = uf_components(V_odd, closed_e)

        adj = {m: list(nbrs) for m, nbrs in bdy_mids_adj.items()}
        def add(m1, m2):
            adj.setdefault(m1, []).append(m2)
            adj.setdefault(m2, []).append(m1)
        for i, bit in enumerate(bits):
            u, v, o1, o2, _, _ = e_info[i]
            if bit:
                add(mid(u, o1), mid(v, o1))
                add(mid(u, o2), mid(v, o2))
            else:
                add(mid(u, o1), mid(u, o2))
                add(mid(v, o1), mid(v, o2))

        vis = set()
        loops = []
        for start in adj:
            if start in vis:
                continue
            loop = []
            cur, prev, ang_sum = start, None, 0.0
            while True:
                vis.add(cur)
                n1, n2 = adj[cur]
                nxt = n2 if n1 == prev else n1
                ang_sum += wrap(angle_hole(*nxt) - angle_hole(*cur))
                loop.append((cur, nxt))
                prev, cur = cur, nxt
                if cur == start:
                    break
            wind = round(ang_sum / (2 * math.pi))
            assert abs(wind) in (0, 1)
            loops.append((loop, wind != 0))
        ell = len(loops)
        assert k_p + k_d - ell == 1
        assert ell == 2 * k_p + len(open_e) + len(bdy_all) - len(V_even) - 2
        ell_nc = sum(1 for _, nc in loops if nc)
        assert ell_nc % 2 == 0

        ew = 1.0
        fk_w = float(4 ** k_p)
        for i, bit in enumerate(bits):
            if bit:
                ew *= (e_info[i][4] / e_info[i][5])
                fk_w *= (2.0 * e_info[i][4] / e_info[i][5])
        ratio_set.add(round(fk_w / ((2.0 ** ell) * ew), 10))

        for eps_t in product((1, -1), repeat=ell):
            diffs = defaultdict(list)
            def add_diff(f1, f2, d):
                diffs[f1].append((f2, d))
                diffs[f2].append((f1, -d))
            for l_idx, (loop, _) in enumerate(loops):
                eps = eps_t[l_idx]
                for (e1, o1), (e2, o2) in loop:
                    if e1 == e2:
                        v1, v2 = (o1[0] - e1[0], o1[1] - e1[1]), (o2[0] - e1[0], o2[1] - e1[1])
                        dh = eps * (1 if (v1[0] * v2[1] - v1[1] * v2[0]) > 0 else -1)
                        add_diff(('E', e1), ('O', o1), dh)
                        add_diff(('E', e1), ('O', o2), dh)
                    else:
                        v1, v2 = (e1[0] - o1[0], e1[1] - o1[1]), (e2[0] - o1[0], e2[1] - o1[1])
                        dh = eps * (1 if (v1[0] * v2[1] - v1[1] * v2[0]) > 0 else -1)
                        add_diff(('O', o1), ('E', e1), dh)
                        add_diff(('O', o1), ('E', e2), dh)
            h = {('E', gamma_out[0]): 2}
            stack = [('E', gamma_out[0])]
            while stack:
                node = stack.pop()
                for nxt, d in diffs[node]:
                    val = h[node] + d
                    if nxt in h:
                        assert h[nxt] == val
                    else:
                        h[nxt] = val
                        stack.append(nxt)
            assert all(h[('E', v)] == 2 for v in gamma_out)
            h_in_vals = {h[('E', v)] for v in gamma_in}
            assert len(h_in_vals) == 1
            if (next(iter(h_in_vals)) - 2) % 4 != 0:
                continue
            h_key = tuple(h[('E', v)] for v in V_even) + tuple(h[('O', o)] for o in V_odd)
            bkw_6v[h_key] += ew
            bkw_cond[h_key][bits] += ew

    scale = 1.0
    for _, _, _, _, _, wbe in e_info:
        scale *= wbe
    max_err = 0.0
    for h_key, w_bkw in bkw_6v.items():
        he = dict(zip(V_even, h_key[:len(V_even)]))
        ho = dict(zip(V_odd, h_key[len(V_even):]))
        wt_true = 1.0
        type_c = []
        for idx, (u, v, o1, o2, we, wbe) in enumerate(e_info):
            if he[u] == he[v] and ho[o1] != ho[o2]:
                wt_true *= we
            elif he[u] != he[v] and ho[o1] == ho[o2]:
                wt_true *= wbe
            elif he[u] == he[v] and ho[o1] == ho[o2]:
                wt_true *= c
                type_c.append(idx)
            else:
                raise RuntimeError("Invalid height")
        max_err = max(max_err, abs(w_bkw * scale - wt_true))
        for idx in type_c:
            p1 = sum(wv for bt, wv in bkw_cond[h_key].items() if bt[idx] == 1) / w_bkw
            assert abs(p1 - e_info[idx][4] / c) < 1e-12
        if len(type_c) >= 2:
            i1, i2 = type_c[0], type_c[1]
            p11 = sum(wv for bt, wv in bkw_cond[h_key].items() if bt[i1] == 1 and bt[i2] == 1) / w_bkw
            assert abs(p11 - (e_info[i1][4] / c) * (e_info[i2][4] / c)) < 1e-12
    assert max_err < 1e-10 and len(ratio_set) == 1
    print(f"[Planar annulus + chord] (a,b,c)=({a:.1f},{b:.1f},{c:.1f}): |Ve|={len(V_even)}, |Vo|={len(V_odd)}, "
          f"|E_int|={len(E_int)}, |valid h|={len(bkw_6v)}, fk/loop={sorted(ratio_set)}, max_err={max_err:.3e}")


def check_srw_parity():
    for N in range(2, 22, 2):
        for r in (0, 2):
            p = sum(math.comb(N, k) for k in range(N + 1) if ((2 * k - N) - r) % 4 == 0) / (2 ** N)
            assert abs(p - 0.5) < 1e-15
    print("[SRW parity] P(S_N == r mod 4) = 1/2 for all even N in {2,...,20} and r in {0,2}: PASSED")


if __name__ == "__main__":
    check_periodic_annulus(0.3)
    check_periodic_annulus(0.7)
    check_planar_annulus_with_chord(1.4, 0.6)
    check_planar_annulus_with_chord(0.6, 1.4)
    check_srw_parity()
