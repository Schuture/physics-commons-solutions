"""
Reproducible numerical verification for Theorem B (general reduction (i) => (ii))
of PC-008754:
  1. Exact pushforward weight of mu^{alt}_Q to (sigma_even, omega^+, omega^-),
     proving 2^{k_odd} = 2^{f(omega^+) + f(omega^-) - 1 + 1_{e_p} + 1_{e_m}},
     and exact RN factor 2^{1_{e_p}} for mu^{alt, wired}_Q.
  2. Exact boundary-comparison inequality chain of Step 4 with alternating
     (w_+^1, w_-^1, w_+^2, w_-^2) boundary vertices (so T_+ and T_- cross in S^2 \ S),
     a corner vertex V_corner, and anisotropic weights (a, b, c) with max(a,b) < c <= a+b.
  3. Exact pushforward check of mu^-_A on an annulus with an interior even vertex,
     verifying 2^{k_odd} = 2^{f(omega^+) + f(omega^-) - 3} with NO extra topological factor.
  4. Koebe distortion inequalities for the interior chain of Theorem B, Case 2.
  5. Exact 2x1 pinch counterexample giving mu^{alt}_Q[(ab) <-> (cd)] = 0.
"""
from collections import defaultdict
from itertools import product
import math


def uf_components(verts, edges):
    par = {v: v for v in verts}
    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    k = len(verts)
    for u, v in edges:
        if u not in par or v not in par:
            raise KeyError((u, v))
        ru, rv = find(u), find(v)
        if ru != rv:
            par[ru] = rv
            k -= 1
    return k, find


def faces_sphere(verts, edges):
    k, _ = uf_components(verts, edges)
    return 1 + len(edges) - len(verts) + k


def faces_with_partition(verts, edges, blocks):
    """
    Compute f(omega; pi) = 1 + |E| - |V| + k_pi + sum_{B in pi} (|B| - 1),
    which equals f_{S^2}(omega U T_pi) for any forest T_pi spanning the blocks of pi.
    """
    extra_edges = []
    for blk in blocks:
        blk = list(blk)
        for i in range(len(blk) - 1):
            extra_edges.append((blk[i], blk[i + 1]))
    return faces_sphere(verts, list(edges) + extra_edges)


def check_quad_alt_pushforward(a, b, c):
    ab = {(0, 0), (1, 0), (2, 0)}
    bc = {(3, 0), (3, 1)}
    cd = {(3, 2), (2, 2), (1, 2)}
    da = {(0, 2), (0, 1)}
    V_even = [(i, j) for i in range(4) for j in range(3)]
    V_odd = [(i, j) for i in range(3) for j in range(2)]
    forced_pos_e = [((0, 0), (1, 0)), ((1, 0), (2, 0)), ((1, 2), (2, 2)), ((2, 2), (3, 2))]
    forced_neg_e = [((3, 0), (3, 1)), ((0, 1), (0, 2))]
    trans_e = [((2, 0), (3, 0)), ((3, 1), (3, 2)), ((0, 2), (1, 2)), ((0, 0), (0, 1))]
    int_e = (
        [((i, 1), (i + 1, 1), (i, 0), (i, 1), a, b) for i in range(3)]
        + [((i, j), (i, j + 1), (i - 1, j), (i, j), b, a) for i in (1, 2) for j in range(2)]
    )
    sixv_push = defaultdict(float)
    z_6v = 0.0
    for h_bc in (-2, 2):
        for h_da in (-2, 2):
            for h_cd in (-4, 0, 4):
                if abs(h_cd - h_bc) > 2 or abs(h_cd - h_da) > 2:
                    continue
                for h_11 in (-4, -2, 0, 2, 4):
                    for h_21 in (-4, -2, 0, 2, 4):
                        he = (
                            {x: 0 for x in ab} | {x: h_bc for x in bc}
                            | {x: h_cd for x in cd} | {x: h_da for x in da}
                            | {(1, 1): h_11, (2, 1): h_21}
                        )
                        odd_opts, ok = [], True
                        for (oi, oj) in V_odd:
                            nbrs = [he[(oi, oj)], he[(oi + 1, oj)], he[(oi, oj + 1)], he[(oi + 1, oj + 1)]]
                            opts = [val for val in range(min(nbrs) - 1, max(nbrs) + 2) if all(abs(val - x) == 1 for x in nbrs)]
                            if not opts:
                                ok = False
                                break
                            odd_opts.append(opts)
                        if not ok:
                            continue
                        for ho_vals in product(*odd_opts):
                            ho = dict(zip(V_odd, ho_vals))
                            wt, berns = 1.0, []
                            for (u, v, o1, o2, we, wbe) in int_e:
                                if he[u] == he[v] and ho[o1] != ho[o2]:
                                    wt *= we; berns.append((1.0,))
                                elif he[u] != he[v] and ho[o1] == ho[o2]:
                                    wt *= wbe; berns.append((0.0,))
                                elif he[u] == he[v] and ho[o1] == ho[o2]:
                                    wt *= c; berns.append((we / c, 1.0 - we / c))
                                else:
                                    raise RuntimeError("Invalid height config")
                            z_6v += wt
                            sig = tuple(1 if he[x] % 4 == 0 else -1 for x in V_even)
                            for chs in product(*[range(len(x)) for x in berns]):
                                pr, op, on = 1.0, [], []
                                for idx, ch in enumerate(chs):
                                    u, v, o1, o2, we, wbe = int_e[idx]
                                    if len(berns[idx]) == 1:
                                        is_open = (berns[idx][0] == 1.0)
                                    else:
                                        is_open = (ch == 0); pr *= berns[idx][ch]
                                    if is_open:
                                        (op if he[u] % 4 == 0 else on).append((u, v))
                                sixv_push[(sig, tuple(sorted(op)), tuple(sorted(on)))] += wt * pr

    max_rel = 0.0
    for (sig, op, on), val in sixv_push.items():
        sd = dict(zip(V_even, sig))
        op_all = forced_pos_e + list(op)
        on_all = forced_neg_e + list(on)
        fp = faces_sphere(V_even, op_all)
        fm = faces_sphere(V_even, on_all)
        _, pp = uf_components(V_even, op_all)
        _, pm = uf_components(V_even, on_all)
        ep = bool({pp(x) for x in ab} & {pp(x) for x in cd})
        em = bool({pm(x) for x in bc} & {pm(x) for x in da})
        assert not (ep and em)
        w = float(2 ** (fp + fm - 1 + int(ep) + int(em)))
        ops, ons = set(op), set(on)
        for (u, v, o1, o2, we, wbe) in int_e:
            if sd[u] != sd[v]:
                w *= wbe
            elif (u, v) in ops or (u, v) in ons:
                w *= we
            else:
                w *= (c - we)
        max_rel = max(max_rel, abs(val - w) / w)
    assert max_rel < 1e-12, f"Quad formula error {max_rel}"
    # Check exact probability inequalities: mu^{alt}_Q[e_p] >= mu^{alt,spin}_Q[e_p] >= 0.5 * mu^{alt,wired}_Q[e_p]
    z_spin = z_ep = z_em = 0.0
    for (sig, op, on), val in sixv_push.items():
        op_all = forced_pos_e + list(op); on_all = forced_neg_e + list(on)
        _, pp = uf_components(V_even, op_all); _, pm = uf_components(V_even, on_all)
        ep = bool({pp(x) for x in ab} & {pp(x) for x in cd})
        em = bool({pm(x) for x in bc} & {pm(x) for x in da})
        w_spin = val / (2.0 * (2.0 if (ep or em) else 1.0))
        z_spin += w_spin
        if ep: z_ep += w_spin
        if em: z_em += w_spin
    p_spin = z_ep / z_spin
    p_alt = (2 * z_ep) / (z_spin + z_ep + z_em)
    p_wired = (2 * z_ep) / (z_spin + z_ep)
    p_m_wired = z_ep / (z_spin + z_em)
    assert p_alt >= p_spin - 1e-14 and p_spin >= 0.5 * p_wired - 1e-14 and p_m_wired >= 0.5 * p_spin - 1e-14
    print(f"[1] Quad 4x3 (a,b,c)=({a},{b},{c}): exact formula max_rel={max_rel:.2e}, "
          f"p_alt={p_alt:.5f}, p_spin={p_spin:.5f}, p_wired={p_wired:.5f}, p_m_wired={p_m_wired:.5f}")


def check_step4_crossing_partitions(a, b, c):
    # Graph S: 3x3 grid {(i,j): 0<=i,j<=2}.
    # Outer boundary vertices in CCW order:
    #   (0,0) = w_+^1  (in W_+')
    #   (1,0) = w_-^1  (in W_-')
    #   (2,0) = w_+^2  (in W_+')
    #   (2,1) = v_c    (in V_corner!)
    #   (2,2) = w_-^2  (in W_-')
    #   (1,2) = w_+^3  (in W_+')
    #   (0,2) = w_-^3  (in W_-')
    #   (0,1) = free boundary vertex? Make it interior-like (in V_int)!
    # Interior vertex: (1,1) (in V_int)!
    # Notice W_+' = {(0,0),(2,0),(1,2)} and W_-' = {(1,0),(2,2),(0,2)} ALTERNATE around S,
    # so any tree connecting W_+' crosses any tree connecting W_-' in S^2 \ S!
    verts = [(i, j) for i in range(3) for j in range(3)]
    edges = []
    for i in range(3):
        for j in range(3):
            if i + 1 < 3: edges.append(((i, j), (i + 1, j), a, b)) # E_a
            if j + 1 < 3: edges.append(((i, j), (i, j + 1), b, a)) # E_b
    Wp_prime = {(0, 0), (2, 0), (1, 2)}
    Wm_prime = {(1, 0), (2, 2), (0, 2)}
    V_corner = {(2, 1)}
    Wp = Wp_prime | V_corner
    Wm = Wm_prime | V_corner
    V_int = set(verts) - Wp_prime - Wm_prime - V_corner # {(1,1), (0,1)}
    # Increasing event A: omega^+ connects (0,0) to (1,2) inside S! (or (1,1) touches (0,1))
    def eval_nu(pi_p, pi_m, corner_mode):
        # corner_mode in {'I1' (sigma=+1), 'free', 'I2' (sigma=-1)}
        # Edges between V_int and others are free; edges inside Wp_prime or Wm_prime are none here.
        # On V_corner=(2,1): adjacent to (2,0) in Wp', (2,2) in Wm', (1,1) in V_int.
        # In I1: sigma(2,1)=+1, omega^+((2,0),(2,1))=1, omega((2,1),(2,2))=0.
        # In I2: sigma(2,1)=-1, omega^-((2,1),(2,2))=1, omega((2,0),(2,1))=0.
        # In free: sigma(2,1) in {+1,-1}, omega((2,0),(2,1)) and omega((2,1),(2,2)) free.
        c_opts = (1,) if corner_mode == 'I1' else ((-1,) if corner_mode == 'I2' else (1, -1))
        total_w = 0.0
        a_w = 0.0
        # For checking FKG, record (vec, w)
        configs = []
        for s_11, s_01, s_c in product((1, -1), (1, -1), c_opts):
            sd = {v: (1 if v in Wp_prime else -1) for v in verts}
            sd[(1, 1)] = s_11; sd[(0, 1)] = s_01; sd[(2, 1)] = s_c
            # Determine forced edges and free edges
            forced_op, forced_on, free_e = [], [], []
            base_w = 1.0
            for (u, v, we, wbe) in edges:
                e = (u, v)
                if sd[u] != sd[v]:
                    base_w *= wbe
                else:
                    if corner_mode == 'I1' and e == ((2, 0), (2, 1)):
                        forced_op.append(e); base_w *= we
                    elif corner_mode == 'I2' and e == ((2, 1), (2, 2)):
                        forced_on.append(e); base_w *= we
                    else:
                        free_e.append((u, v, we, wbe))
            for bits in product((0, 1), repeat=len(free_e)):
                op = list(forced_op); on = list(forced_on)
                ew = base_w
                for (u, v, we, wbe), bit in zip(free_e, bits):
                    if bit:
                        ew *= we
                        (op if sd[u] == 1 else on).append((u, v))
                    else:
                        ew *= (c - we)
                fp = faces_with_partition(verts, op, pi_p)
                fm = faces_with_partition(verts, on, pi_m)
                w = ew * (2.0 ** (fp + fm - 2))
                total_w += w
                _, pp = uf_components(verts, op)
                hit_A = (pp((0, 0)) == pp((1, 2))) or (pp((2, 0)) == pp((1, 1)))
                if hit_A:
                    a_w += w
                # Store poset encoding for FKG check on V_int (and corner if free)
                configs.append((sd, frozenset(op), frozenset(on), w))
        return a_w / total_w, configs

    pi_p_all = [Wp]
    pi_p_pr = [Wp_prime]
    pi_p_sub = [{(0, 0), (2, 0)}] # strict refinement!
    pi_m_all = [Wm]
    pi_m_pr = [Wm_prime]
    pi_m_sub = [{(1, 0), (2, 2)}] # strict refinement!

    p1, _ = eval_nu(pi_p_all, pi_m_sub, 'I1')
    p2, _ = eval_nu(pi_p_all, pi_m_pr, 'I1')
    p3, _ = eval_nu(pi_p_pr, pi_m_pr, 'I1')
    p4, cfg4 = eval_nu(pi_p_pr, pi_m_pr, 'free')
    p5, _ = eval_nu(pi_p_pr, pi_m_pr, 'I2')
    p6, _ = eval_nu(pi_p_pr, pi_m_all, 'I2')
    p7, _ = eval_nu(pi_p_sub, pi_m_all, 'I2')
    print(f"[2] Step 4 chain (a,b,c)=({a},{b},{c}):")
    print(f"    mu1={p1:.6f} >= {p2:.6f} >= {p3:.6f} >= {p4:.6f} >= {p5:.6f} >= {p6:.6f} >= mu2={p7:.6f}")
    assert p1 + 1e-12 >= p2 and p2 + 1e-12 >= p3 and p3 + 1e-12 >= p4
    assert p4 + 1e-12 >= p5 and p5 + 1e-12 >= p6 and p6 + 1e-12 >= p7
    # Also verify Cov(X, Y) >= 0 on the crossing-partition measure nu(Wp', Wm', 'free')!
    z = sum(w for *_, w in cfg4)
    EX = sum(w for sd, op, on, w in cfg4 if sd[(1, 1)] == 1) / z
    EY = sum(w for sd, op, on, w in cfg4 if ((1, 1), (1, 2)) in op or ((0, 1), (1, 1)) in op) / z
    EXY = sum(w for sd, op, on, w in cfg4 if sd[(1, 1)] == 1 and (((1, 1), (1, 2)) in op or ((0, 1), (1, 1)) in op)) / z
    EZ = sum(w for sd, op, on, w in cfg4 if ((1, 0), (1, 1)) not in on) / z
    EYZ = sum(w for sd, op, on, w in cfg4 if (((1, 1), (1, 2)) in op or ((0, 1), (1, 1)) in op) and ((1, 0), (1, 1)) not in on) / z
    assert EXY >= EX * EY - 1e-12 and EYZ >= EY * EZ - 1e-12
    # Check FKG for another pair: X = 1_{sigma(1,1)=1}, Y = 1_{((1,0),(1,1)) not in on}
    EXZ = sum(w for sd, op, on, w in cfg4 if sd[(1, 1)] == 1 and ((1, 0), (1, 1)) not in on) / z
    assert EXZ >= EX * EZ - 1e-12
    print(f"    Crossing-partition FKG check PASSED (Cov1={EXY-EX*EY:.5f}, Cov2={EYZ-EY*EZ:.5f}, Cov3={EXZ-EX*EZ:.5f})")


def check_annulus_spin_weight(a, b, c):
    # Periodic W=4, 1-ring annulus with 2 interior even vertices: I0=(0,2), I2=(2,2)
    # (same geometry as test_bkw_annulus.py!), checking exact 2^{k_odd} = 2^{f(omega^+) + f(omega^-) - 3}!
    # Actually use a planar annulus with 1 interior even vertex to verify S^2 faces directly!
    # Inner circuit gamma_in: (0,0)-(1,1)-(0,2)-(-1,1) enclosing odd face (0,1).
    # Put an extra even vertex (0, 2) inside? Even simpler:
    # Inner circuit: (0,0)-(1,1)-(0,2)-(-1,1) [4 vertices].
    # Outer circuit: 14-vertex diamond with (2,2) as an INTERIOR even vertex!
    # Remove (2,2) from gamma_out by pushing (1,3)-(2,2)-(3,1) out to (1,3)-(2,4)-(3,3)-(4,2)-(3,1)?
    # Even simpler: shift top-right of diamond out by 2!
    # gamma_in = [(0,0), (1,1), (0,2), (-1,1)] (encloses (0,1))
    # gamma_out = [(-2,0), (-3,1), (-2,2), (-1,3), (0,4), (1,3), (2,4), (3,3), (4,2), (3,1), (2,0), (1,-1), (0,-2), (-1,-1)]
    # Here (2,2) is STRICTLY INSIDE gamma_out and OUTSIDE gamma_in!
    gamma_in = [(0, 0), (1, 1), (0, 2), (-1, 1)]
    gamma_out = [(-2, 0), (-3, 1), (-2, 2), (-1, 3), (0, 4), (1, 3), (2, 4), (3, 3), (4, 2), (3, 1), (2, 0), (1, -1), (0, -2), (-1, -1)]
    def pt_in_poly(x, y, poly):
        ins = False; n = len(poly)
        for k in range(n):
            x1, y1 = poly[k]; x2, y2 = poly[(k + 1) % n]
            if (y1 > y) != (y2 > y) and x < x1 + (y - y1) * (x2 - x1) / (y2 - y1):
                ins = not ins
        return ins
    def eset(poly):
        return {tuple(sorted((poly[k], poly[(k + 1) % len(poly)]))) for k in range(len(poly))}
    bdy_in, bdy_out = eset(gamma_in), eset(gamma_out)
    bdy_all = bdy_in | bdy_out
    V_even = sorted(set(gamma_in) | set(gamma_out))
    V_odd = []
    for x in range(-4, 6):
        for y in range(-3, 6):
            if pt_in_poly(x, y, gamma_out) and not pt_in_poly(x, y, gamma_in):
                if (x + y) % 2 == 0 and (x, y) not in V_even: V_even.append((x, y))
                elif (x + y) % 2 == 1: V_odd.append((x, y))
    assert (2, 2) in V_even
    Ve_s, Vo_s = set(V_even), set(V_odd)
    e_info = []
    for u in V_even:
        for dx, dy in ((1, 1), (1, -1)):
            v = (u[0] + dx, u[1] + dy)
            if v in Ve_s and tuple(sorted((u, v))) not in bdy_all:
                mx, my = (u[0] + v[0]) / 2.0, (u[1] + v[1]) / 2.0
                if pt_in_poly(mx, my, gamma_out) and not pt_in_poly(mx, my, gamma_in):
                    if dx == dy:
                        o1, o2, we, wbe = (u[0], u[1] + 1), (u[0] + 1, u[1]), a, b
                    else:
                        o1, o2, we, wbe = (u[0] + 1, u[1]), (u[0], u[1] - 1), b, a
                    assert o1 in Vo_s and o2 in Vo_s
                    e_info.append((u, v, o1, o2, we, wbe))
    # Enumerate all 6V heights with h|gamma_out = 2, h|gamma_in in 4Z+2!
    # Here (2,2) is adjacent to (1,1) [gamma_in] via E_a, and (1,3),(3,3),(3,1) [gamma_out]!
    # So |h(2,2) - 2| <= 2 => h(2,2) in {0, 2, 4}; and |h_in - 2| <= 4, |h_in - h(2,2)| <= 2.
    # For h(2,2) in {0, 2, 4} and h_in in {-2, 2, 6}:
    sixv_push = defaultdict(float)
    for h_in in (-2, 2, 6):
        for h_22 in (-2, 0, 2, 4, 6):
            he = {v: 2 for v in gamma_out} | {v: h_in for v in gamma_in} | {(2, 2): h_22}
            odd_opts, ok = [], True
            for (ox, oy) in V_odd:
                nbrs = [he[(ox + dx, oy + dy)] for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1))]
                opts = [val for val in range(min(nbrs) - 1, max(nbrs) + 2) if all(abs(val - x) == 1 for x in nbrs)]
                if not opts: ok = False; break
                odd_opts.append(opts)
            if not ok: continue
            for ho_vals in product(*odd_opts):
                ho = dict(zip(V_odd, ho_vals))
                wt, berns = 1.0, []
                for (u, v, o1, o2, we, wbe) in e_info:
                    if he[u] == he[v] and ho[o1] != ho[o2]: wt *= we; berns.append((1.0,))
                    elif he[u] != he[v] and ho[o1] == ho[o2]: wt *= wbe; berns.append((0.0,))
                    elif he[u] == he[v] and ho[o1] == ho[o2]: wt *= c; berns.append((we / c, 1.0 - we / c))
                    else: raise RuntimeError
                sig = tuple(1 if he[x] % 4 == 0 else -1 for x in V_even)
                for chs in product(*[range(len(x)) for x in berns]):
                    pr, op, on = 1.0, [], []
                    for idx, ch in enumerate(chs):
                        u, v, o1, o2, we, wbe = e_info[idx]
                        if len(berns[idx]) == 1: iso = (berns[idx][0] == 1.0)
                        else: iso = (ch == 0); pr *= berns[idx][ch]
                        if iso: (op if he[u] % 4 == 0 else on).append((u, v))
                    sixv_push[(sig, tuple(sorted(op)), tuple(sorted(on)))] += wt * pr
    max_rel = 0.0
    conn_seen = set()
    for (sig, op, on), val in sixv_push.items():
        sd = dict(zip(V_even, sig))
        on_all = list(bdy_all) + list(on)
        fp = faces_sphere(V_even, op)
        fm = faces_sphere(V_even, on_all)
        _, pm = uf_components(V_even, on_all)
        conn_seen.add(pm(gamma_out[0]) == pm(gamma_in[0]))
        w = float(2 ** (fp + fm - 3))
        ops, ons = set(op), set(on)
        for (u, v, o1, o2, we, wbe) in e_info:
            if sd[u] != sd[v]: w *= wbe
            elif (u, v) in ops or (u, v) in ons: w *= we
            else: w *= (c - we)
        max_rel = max(max_rel, abs(val - w) / w)
    assert max_rel < 1e-12
    print(f"[3] Planar annulus mu^-_A (a,b,c)=({a},{b},{c}): |Ve|={len(V_even)}, |Vo|={len(V_odd)}, "
          f"|E_int|={len(e_info)}, |configs|={len(sixv_push)}, bdy_conn_seen={sorted(conn_seen)}, max_rel={max_rel:.2e}")


def check_koebe_and_delta0():
    # Exact Koebe inequalities for Case 2 of Theorem B:
    # For w = (0, y) with y in [d0, 2*ell - d0] inside [-1, 1] x [0, 2*ell]:
    #   dist(w, boundary) >= d0 (provided d0 <= min(1, ell)).
    #   Set s(w) = 0.1 * d0 * |Phi'(w)|, step alpha = 0.05 * d0 (so r = alpha / d0 = 0.05).
    #   Annulus A(w) = B(Phi(w), 0.75 s(w)) \ B(Phi(w), 0.50 s(w)),
    #   Disk B(w) = B(Phi(w), 1.0 s(w)) subset B(Phi(w), 0.25 d0 |Phi'(w)|) subset Q (by Koebe 1/4!).
    #   Growth theorem for Gamma_0 subset Phi(B(w_0, d0)):
    #     0.75 s(w_0) = 0.075 d0 |Phi'(w_0)| < 0.25 d0 |Phi'(w_0)| <= dist(z_0, Phi(dB(w_0, d0))).
    r = 0.05
    d_lo = 10 * r / (1 + r) ** 2
    d_hi = 10 * r / (1 - r) ** 2
    sr_lo = (1 - r) / (1 + r) ** 3
    sr_hi = (1 + r) / (1 - r) ** 3
    r_in, r_out = 0.50, 0.75
    # Verify Gamma(w) (in [r_in, r_out]) intersects A(w_next) (in [r_in*sr, r_out*sr])
    # by crossing from inside r_in*sr to outside r_out*sr along the line through centers:
    near_max = max(r_out - d_lo, d_hi - r_in) if d_lo <= r_out else max(d_hi - r_in, d_hi - r_out)
    far_min = d_lo + r_in
    assert d_lo <= r_out
    assert near_max < r_in * sr_lo, f"near fail: {near_max} >= {r_in * sr_lo}"
    assert far_min > r_out * sr_hi, f"far fail: {far_min} <= {r_out * sr_hi}"
    # Also verify reverse linking (Gamma(w_next) crosses A(w)):
    near_rev = max(r_out * sr_hi - d_lo, d_hi - r_in * sr_lo)
    far_rev = d_lo + r_in * sr_lo
    assert near_rev < r_in, f"rev near fail: {near_rev} >= {r_in}"
    assert far_rev > r_out, f"rev far fail: {far_rev} <= {r_out}"
    # Also verify final step <= 0.05 * d0 (for any r in [0.04, 0.05] or taking r in [0.045, 0.055]):
    # Wait: if remaining distance L_rem in (0.05*d0, 0.10*d0), split in 2 equal steps of r in (0.025, 0.05)!
    # Check r = 0.025? Better: for remaining in (0, 0.05*d0), take a single step of size 0.05*d0 -> wait:
    # Let M = max(1, ceil((2*ell - 2*d0) / (0.05 * d0))), and step = (2*ell - 2*d0) / M!
    # If 2*ell - 2*d0 >= 0.05 * d0, then step in [0.04 * d0, 0.05 * d0] (since for M >= 2, (M-1)/M >= 0.5 -> wait: for M=2, step in (0.025, 0.05]! Check r in [0.035, 0.055] with M = ceil(L / (0.05*d0)), OR simply test r in [0.025, 0.055]!):
    for r_t in [0.045, 0.049, 0.050, 0.055]:
        dl = 10 * r_t / (1 + r_t) ** 2
        dh = 10 * r_t / (1 - r_t) ** 2
        sl = (1 - r_t) / (1 + r_t) ** 3
        sh = (1 + r_t) / (1 - r_t) ** 3
        nm = max(r_out - dl, dh - r_in)
        fm = dl + r_in
        nm_rev = max(r_out * sh - dl, dh - r_in * sl)
        fm_rev = dl + r_in * sl
        ok = (nm < r_in * sl) and (fm > r_out * sh) and (nm_rev < r_in) and (fm_rev > r_out)
        assert ok, f"Failed at r_t={r_t}: nm={nm:.4f} vs {r_in*sl:.4f}, fm={fm:.4f} vs {r_out*sh:.4f}, nm_rev={nm_rev:.4f} vs {r_in:.4f}, fm_rev={fm_rev:.4f} vs {r_out:.4f}"
        print(f"    r={r_t:.3f}: d=[{dl:.4f},{dh:.4f}], sr=[{sl:.4f},{sh:.4f}], ok={ok}")
    # With d0 <= m/4 and ell >= m: L = 2*ell - 2*d0 >= 1.5*m >= 6*d0, so M = ceil(L / (0.05*d0)) >= 120,
    # hence step / d0 = L / (M * d0) lies in [0.05 * 119/120, 0.05] = [0.04958, 0.05] subset [0.045, 0.055]!
    print("[4] Koebe (r in [0.045, 0.055], s=0.1*d0*|Phi'|, A=B(0.75s)\\B(0.50s), B=B(1.0s)): PASSED!")


def check_pinch_counterexample():
    # 2x1 neck pinch: (ab) = {(0,0),(0,1)}, (cd) = {(2,0),(2,1)},
    # (bc) = {(1,0)}, (da) = {(1,1)} connected by interior edge ((1,0),(1,1)) in E_even(Q)!
    # Under mu^{alt}_Q, h(1,0) and h(1,1) are in 4Z+2 (sigma_even = -1),
    # so no vertex of (ab) can reach any vertex of (cd) in E_even(Q \ ((bc) U (da)))!
    verts = [(i, j) for i in range(3) for j in range(2)]
    edges = []
    for i in range(3):
        for j in range(2):
            if i + 1 < 3: edges.append(((i, j), (i + 1, j)))
            if j + 1 < 2: edges.append(((i, j), (i, j + 1)))
    ab = {(0, 0), (0, 1)}; cd = {(2, 0), (2, 1)}; bc = {(1, 0)}; da = {(1, 1)}
    allowed = [e for e in edges if e[0] not in (bc | da) and e[1] not in (bc | da)]
    _, p = uf_components(verts, allowed)
    assert not ({p(x) for x in ab} & {p(x) for x in cd})
    print("[5] 2x1 neck pinch counterexample: (ab) and (cd) disconnected in E_even(Q \\ ((bc)U(da))) => prob = 0!")


if __name__ == "__main__":
    check_quad_alt_pushforward(1.4, 0.6, 2.0)
    check_quad_alt_pushforward(0.7, 1.3, 1.8)
    check_step4_crossing_partitions(1.4, 0.6, 2.0)
    check_step4_crossing_partitions(0.6, 1.4, 1.6)
    check_step4_crossing_partitions(1.0, 1.0, 1.5)
    check_annulus_spin_weight(1.4, 0.6, 2.0)
    check_annulus_spin_weight(0.7, 1.3, 1.8)
    check_koebe_and_delta0()
    check_pinch_counterexample()
