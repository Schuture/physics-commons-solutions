"""
Reproducible check of two obstructions for extending Theorem A to -1 < Delta < 1/2:
  1. Six-vertex IRF Yang-Baxter star-triangle transformation does NOT preserve the
     omega^+ connectivity partition of the three boundary even faces (E1, E2, E3)
     for Delta in [-1/2, 1/2) (only pair connection probabilities are preserved for
     all-equal odd faces O = (1, 1, 1)).
  2. Complex-weight BKW at q = 1 (Delta = -1/2, lam = pi/3) gives a negative real
     weight (-1) for the event h(x) - h(y) = 0 with N_x = N_y = 1 non-contractible loop.
"""
import cmath
import math
from itertools import product


def irf_weight(s_e1, s_e2, s_o1, s_o2, u, zeta, swap=False):
    # Six-vertex weights parametrized by zeta = arccos(-Delta), u in (0, zeta):
    #   a(u) = sin(zeta - u), b(u) = sin(u), c = sin(zeta)
    # If swap=False: (e1==e2, o1!=o2) -> a, (e1!=e2, o1==o2) -> b, (e1==e2, o1==o2) -> c.
    # If swap=True: swap a <-> b.
    if s_e1 != s_e2 and s_o1 != s_o2:
        return 0.0
    a = math.sin(zeta - u)
    b = math.sin(u)
    c = math.sin(zeta)
    if swap:
        a, b = b, a
    if s_e1 == s_e2 and s_o1 == s_o2:
        return c
    if s_e1 == s_e2:
        return a
    return b


def check_irf_ybe_and_omega_plus(zeta, u, v):
    # Hexagon boundary spins: 3 even faces E1, E2, E3 and 3 odd faces O1, O2, O3 alternating
    # around the hexagon: E1 - O1 - E2 - O2 - E3 - O3 - E1.
    # LHS (star with central ODD face o_c): connects E1, E2, E3 via 3 vertices:
    #   v1: (E1, E2; O1, o_c) with param u
    #   v2: (E2, E3; O2, o_c) with param zeta - u - v
    #   v3: (E3, E1; O3, o_c) with param v
    # RHS (star with central EVEN face e_c): connects O1, O2, O3 via 3 vertices:
    #   w1: (e_c, E1; O3, O1) with param zeta - u - v
    #   w2: (e_c, E2; O1, O2) with param v
    #   w3: (e_c, E3; O2, O3) with param u
    # Verify exact YBE for the matching swap choice (swap = (True, False, True) on LHS or similar):
    def lhs_val(E, O, mask):
        s = 0.0
        for oc in (0, 2): # odd heights mod 4: -1, +1 -> shift to 0, 2; even heights -> 0, 2 (say h_E in {0, 2}, h_O in {1, 3})
            # Use valid integer heights relative to E1 = 0:
            # Wait: check 6V weight with even in {0, 2} and odd in {1, 3} mod 4!
            pass
        return s

    # Use integer spins in {0, 1} representing {0, 2} for even and {1, 3} for odd;
    # 6V rule allows (E1,E2,O1,O2) unless E1!=E2 and O1!=O2.
    # Note: in the height function, if E = (0,0,0) and O = (1,1,1), then a central
    # odd face oc can take values {-1, +1} (2 choices!) and a central even face ec can take {0, 2}!
    # For exact YBE on spins mod 4, brute-force the 64 swap masks on (u, zeta-u-v, v) for all 64 boundary spins!
    def check_mask(mask):
        s0, s1, s2, s3, s4, s5 = [(mask >> k) & 1 for k in range(6)]
        max_d = 0.0
        for E in product((0, 1), repeat=3):
            for O in product((0, 1), repeat=3):
                L = sum(
                    irf_weight(E[0], E[1], O[0], oc, u, zeta, bool(s0))
                    * irf_weight(E[1], E[2], O[1], oc, u + v, zeta, bool(s1))
                    * irf_weight(E[2], E[0], O[2], oc, v, zeta, bool(s2))
                    for oc in (0, 1)
                )
                R = sum(
                    irf_weight(ec, E[0], O[2], O[0], u + v, zeta, bool(s3))
                    * irf_weight(ec, E[1], O[0], O[1], v, zeta, bool(s4))
                    * irf_weight(ec, E[2], O[1], O[2], u, zeta, bool(s5))
                    for ec in (0, 1)
                )
                max_d = max(max_d, abs(L - R))
        return max_d

    best_mask, best_d = min(((m, check_mask(m)) for m in range(64)), key=lambda x: x[1])
    assert best_d < 1e-12, f"No YBE found! best={best_d}"
    s0, s1, s2, s3, s4, s5 = [bool((best_mask >> k) & 1) for k in range(6)]

    # Now fix E = (0, 0, 0) [all in 4Z, i.e., sigma_even = +1] and O = (1, 1, 1) [all odd equal to 1]!
    # Compute the induced distribution of the omega^+ connectivity partition of {E1, E2, E3}
    # on LHS (3 edges (E1,E2), (E2,E3), (E3,E1)) and RHS (3 edges (ec,E1), (ec,E2), (ec,E3))!
    # Partition labels: '123' (all connected), '12|3', '23|1', '13|2', '1|2|3' (all isolated).
    def part_of_edges(active_pairs, n=3, extra_node=False):
        par = list(range(n + (1 if extra_node else 0)))
        def find(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        for x, y in active_pairs:
            rx, ry = find(x), find(y)
            if rx != ry: par[rx] = ry
        groups = {}
        for i in range(n):
            groups.setdefault(find(i), []).append(str(i + 1))
        return "|".join(sorted("".join(g) for g in groups.values()))

    c = math.sin(zeta)
    def edge_open_prob(e1, e2, o1, o2, param, sw):
        if e1 != e2: return 0.0
        if o1 != o2: return 1.0
        return (math.sin(param) if sw else math.sin(zeta - param)) / c

    lhs_dist = {k: 0.0 for k in ("123", "12|3", "1|23", "13|2", "1|2|3")}
    z_lhs = 0.0
    for oc in (0, 1):
        w = (
            irf_weight(0, 0, 1, oc, u, zeta, s0)
            * irf_weight(0, 0, 1, oc, u + v, zeta, s1)
            * irf_weight(0, 0, 1, oc, v, zeta, s2)
        )
        z_lhs += w
        ps = [
            edge_open_prob(0, 0, 1, oc, u, s0),
            edge_open_prob(0, 0, 1, oc, u + v, s1),
            edge_open_prob(0, 0, 1, oc, v, s2),
        ]
        e_pairs = [(0, 1), (1, 2), (2, 0)]
        for bits in product((0, 1), repeat=3):
            pr = 1.0
            act = []
            for bit, p, ep in zip(bits, ps, e_pairs):
                pr *= p if bit else (1.0 - p)
                if bit: act.append(ep)
            lhs_dist[part_of_edges(act)] += w * pr
    lhs_dist = {k: val / z_lhs for k, val in lhs_dist.items()}

    rhs_dist = {k: 0.0 for k in ("123", "12|3", "1|23", "13|2", "1|2|3")}
    z_rhs = 0.0
    for ec in (0, 1):
        w = (
            irf_weight(ec, 0, 1, 1, u + v, zeta, s3)
            * irf_weight(ec, 0, 1, 1, v, zeta, s4)
            * irf_weight(ec, 0, 1, 1, u, zeta, s5)
        )
        z_rhs += w
        ps = [
            edge_open_prob(ec, 0, 1, 1, u + v, s3),
            edge_open_prob(ec, 0, 1, 1, v, s4),
            edge_open_prob(ec, 0, 1, 1, u, s5),
        ]
        e_pairs = [(3, 0), (3, 1), (3, 2)]
        for bits in product((0, 1), repeat=3):
            pr = 1.0
            act = []
            for bit, p, ep in zip(bits, ps, e_pairs):
                pr *= p if bit else (1.0 - p)
                if bit: act.append(ep)
            rhs_dist[part_of_edges(act, extra_node=True)] += w * pr
    rhs_dist = {k: val / z_rhs for k, val in rhs_dist.items()}

    # Pair connection probabilities:
    def pair_probs(d):
        return (d["123"] + d["12|3"], d["123"] + d["1|23"], d["123"] + d["13|2"])
    pp_l, pp_r = pair_probs(lhs_dist), pair_probs(rhs_dist)
    max_pair_diff = max(abs(x - y) for x, y in zip(pp_l, pp_r))
    max_part_diff = max(abs(lhs_dist[k] - rhs_dist[k]) for k in lhs_dist)
    print(f"[YBE] zeta={zeta:.4f} (Delta={-math.cos(zeta):.4f}), u={u:.3f}, v={v:.3f}, mask={bin(best_mask)}, ybe_err={best_d:.2e}")
    print(f"      P(pair) diff={max_pair_diff:.2e}, P(partition) max diff={max_part_diff:.6f}")
    print(f"      LHS P(123)={lhs_dist['123']:.6f}, RHS P(123)={rhs_dist['123']:.6f}  |  LHS P(1|2|3)={lhs_dist['1|2|3']:.6f}, RHS P(1|2|3)={rhs_dist['1|2|3']:.6f}")
    assert max_pair_diff < 1e-12
    assert max_part_diff > 1e-4
    # Neither stochastically dominates the other: P_L(123) - P_R(123) and P_L(1|2|3) - P_R(1|2|3) have same sign!
    # Wait: P(123) larger AND P(1|2|3) larger means strictly incomparable in stochastic dominance!
    d123 = lhs_dist["123"] - rhs_dist["123"]
    d1_2_3 = lhs_dist["1|2|3"] - rhs_dist["1|2|3"]
    assert d123 * d1_2_3 > 0, f"Unexpected signs: d123={d123}, d1_2_3={d1_2_3}"
    print(f"      Incomparable in partition domination: d(123)={d123:+.6f}, d(1|2|3)={d1_2_3:+.6f} (same sign!)")


def check_bkw_negative_q1():
    # At q = 1 (Delta = -1/2), lam = arccos(sqrt(1)/2) = pi/3.
    # For N_x = 1 loop surrounding x and N_y = 1 loop surrounding y (no loop surrounding both):
    # weight of h(x) - h(y) = 0 is E[1_{S_1 - S_1' = 0} * e^{i * lam * (S_1 + S_1')}]
    #   = (1/4) * (e^{2i*lam} + e^{-2i*lam}) = 0.5 * cos(2*pi/3) = -0.25?
    # Wait: with loop factor sqrt(q) = 2 cos(lam) = 1:
    # sum_{eps_x, eps_y in {+-1}} e^{i*lam*(eps_x + eps_y)} * 1_{eps_x == eps_y}
    #   = e^{2i*lam} + e^{-2i*lam} = 2 cos(2*pi/3) = -1 < 0!
    lam = math.pi / 3.0
    w_zero = sum(cmath.exp(1j * lam * (ex + ey)) for ex in (-1, 1) for ey in (-1, 1) if ex == ey)
    assert abs(w_zero.imag) < 1e-15 and abs(w_zero.real + 1.0) < 1e-14
    # Wait: also check P(S_1 + S_1' == 0): sum over ex == -ey gives 2 > 0; check h(x) - h(y) == 0 where h(x) = +eps_x, h(y) = +eps_y => eps_x == eps_y gives -1!
    print(f"[BKW q=1, lam=pi/3] N_x=N_y=1: sum_{{eps_x=eps_y}} e^{{i*lam*(eps_x+eps_y)}} = {w_zero.real:.4f} (< 0!)")


if __name__ == "__main__":
    check_irf_ybe_and_omega_plus(math.pi / 3, 0.25, 0.35)
    check_irf_ybe_and_omega_plus(math.pi / 2, 0.40, 0.55)
    check_bkw_negative_q1()
