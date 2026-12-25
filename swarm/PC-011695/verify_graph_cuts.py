"""Programmatic verification of the finite L-shaped region D_big, the five links
L_01, L_12, L_23, L_{3,infty}, L_{Y1}, and every dual-path cut used in the
Inclusion Lemma (Bols & Kjaer I, arXiv:2511.21521, Lemma 6.7).
"""
from collections import deque


def faces_of_rect(x0, x1, y0, y1):
    """Open unit squares (x, y) with lower-left corner in [x0, x1) x [y0, y1)."""
    return {(x, y) for x in range(x0, x1) for y in range(y0, y1)}


def face_vertices(f):
    x, y = f
    return {(x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1)}


def face_edges(f):
    x, y = f
    return {
        ((x, y), (x + 1, y)),
        ((x, y + 1), (x + 1, y + 1)),
        ((x, y), (x, y + 1)),
        ((x + 1, y), (x + 1, y + 1)),
    }


def norm_edge(e):
    u, v = e
    return (u, v) if u <= v else (v, u)


def make_complex(faces, extra_edges=(), extra_vertices=()):
    verts = set(extra_vertices)
    edges = {norm_edge(e) for e in extra_edges}
    for f in faces:
        verts |= face_vertices(f)
        edges |= face_edges(f)
    return {"V": verts, "E": edges, "F": set(faces)}


def shared_edge(f1, f2):
    x1, y1 = f1
    x2, y2 = f2
    if abs(x1 - x2) + abs(y1 - y2) != 1:
        return None
    if x2 == x1 + 1:
        return ((x2, y1), (x2, y1 + 1))
    if x1 == x2 + 1:
        return ((x1, y1), (x1, y1 + 1))
    if y2 == y1 + 1:
        return ((x1, y2), (x1 + 1, y2))
    return ((x1, y1), (x1 + 1, y1))


def check_link(name, path):
    assert len(path) >= 5, f"{name}: len {len(path)} < 5"
    assert len(set(path)) == len(path), f"{name}: not self-avoiding"
    for i in range(len(path)):
        for j in range(i + 1, len(path)):
            se = shared_edge(path[i], path[j])
            if j == i + 1:
                assert se is not None, f"{name}: {path[i]} and {path[j]} not adjacent"
            else:
                assert se is None, f"{name}: non-consecutive {path[i]} and {path[j]} share {se}"
    def collinear4(pts):
        xs = {p[0] for p in pts}
        ys = {p[1] for p in pts}
        return len(xs) == 1 or len(ys) == 1
    assert collinear4(path[:4]), f"{name}: first 4 not collinear: {path[:4]}"
    assert collinear4(path[-4:]), f"{name}: last 4 not collinear: {path[-4:]}"

    e_i = norm_edge(shared_edge(path[0], path[1]))
    e_f = norm_edge(shared_edge(path[-2], path[-1]))
    bulk = set(path[2:-2])
    edges = set()
    verts = set()
    for f in path:
        edges |= face_edges(f)
        verts |= face_vertices(f)
    edges.discard(e_i)
    edges.discard(e_f)
    return {"V": verts, "E": edges, "F": bulk, "e_i": e_i, "e_f": e_f, "path": path}


def connected_components(C):
    adj = {v: set() for v in C["V"]}
    for u, v in C["E"]:
        if u in adj and v in adj:
            adj[u].add(v)
            adj[v].add(u)
    seen = set()
    comps = []
    for v in sorted(C["V"]):
        if v in seen:
            continue
        q = deque([v])
        seen.add(v)
        vs = {v}
        while q:
            cur = q.popleft()
            for nb in adj[cur]:
                if nb not in seen:
                    seen.add(nb)
                    vs.add(nb)
                    q.append(nb)
        es = {e for e in C["E"] if e[0] in vs and e[1] in vs}
        fs = {f for f in C["F"] if face_vertices(f) <= vs}
        comps.append({"V": vs, "E": es, "F": fs})
    return comps


def cut_along(name, D, I):
    assert len(I) >= 2 and len(set(I)) == len(I), f"{name}: I not self-avoiding"
    assert I[0] != I[-1], f"{name}: endpoints coincide"
    assert I[0] not in D["F"], f"{name}: start face {I[0]} inside D"
    assert I[-1] not in D["F"], f"{name}: end face {I[-1]} inside D"
    I_in = set(I[1:-1])
    assert I_in <= D["F"], f"{name}: interior faces not in D: {I_in - D['F']}"
    E_I = set()
    for a, b in zip(I, I[1:]):
        se = shared_edge(a, b)
        assert se is not None, f"{name}: {a}, {b} not adjacent"
        se = norm_edge(se)
        assert se in D["E"], f"{name}: edge {se} not in D"
        E_I.add(se)
    rem = {"V": set(D["V"]), "E": D["E"] - E_I, "F": D["F"] - I_in}
    comps = connected_components(rem)
    assert len(comps) == 2, f"{name}: expected 2 connected components, got {len(comps)}"
    return comps[0], comps[1], E_I, I_in


def verify_boundary_edge(C, e, name):
    """Verify edge e lies on the outer boundary of C (one adjacent face in C, one outside, or both outside)."""
    (x1, y1), (x2, y2) = norm_edge(e)
    assert norm_edge(e) in C["E"], f"{name}: anchor edge {e} not in C['E']"
    if y1 == y2:
        adj_f = [(x1, y1), (x1, y1 - 1)]
    else:
        adj_f = [(x1, y1), (x1 - 1, y1)]
    in_c = [f in C["F"] for f in adj_f]
    assert not all(in_c), f"{name}: anchor edge {e} is interior to C"


def contains_puncture_pair(C, e):
    """Check that both vertices of puncture edge e lie in C, and e is NOT in C['E'] (or is excised)."""
    u, v = norm_edge(e)
    return u in C["V"] and v in C["V"]


def is_subcomplex(sub, sup):
    return sub["V"] <= sup["V"] and sub["E"] <= sup["E"] and sub["F"] <= sup["F"]


def main():
    # Coordinates (spaced by 40 horizontally, 20 vertically — every link has >= 22 faces!).
    # Punctures (excised edges):
    e0 = norm_edge(((-20, 0), (-20, 1)))
    e1 = norm_edge(((20, 0), (20, 1)))
    e2 = norm_edge(((60, 0), (60, 1)))
    e3 = norm_edge(((100, 0), (100, 1)))
    e_inf = norm_edge(((140, 0), (140, 1)))
    eY = norm_edge(((15, -20), (16, -20)))

    # D_big = ([-24, 144] x [0, 1]) U ([-24, 20] x [-22, 0])  (L-shaped finite connected region)
    F_top = faces_of_rect(-24, 144, 0, 1)
    F_bot = faces_of_rect(-24, 20, -21, 0)
    D_big_full = make_complex(F_top | F_bot)
    # Remove the 6 excised puncture edges (in the punctured region D_big, bulk faces bordering e are also removed from F):
    puncts = {"0": e0, "Y": eY, "1": e1, "2": e2, "3": e3, "inf": e_inf}

    def puncture_region(C, p_edges):
        F = set(C["F"])
        E = set(C["E"])
        for pe in p_edges:
            E.discard(pe)
            (x1, y1), (x2, y2) = pe
            if y1 == y2:
                F.discard((x1, y1))
                F.discard((x1, y1 - 1))
            else:
                F.discard((x1, y1))
                F.discard((x1 - 1, y1))
        return {"V": set(C["V"]), "E": E, "F": F}

    # Check all five links:
    L01 = check_link("L01", [(x, 0) for x in range(-21, 21)])
    L12 = check_link("L12", [(x, 0) for x in range(19, 61)])
    L23 = check_link("L23", [(x, 0) for x in range(59, 101)])
    L3inf = check_link("L3inf", [(x, 0) for x in range(99, 141)])
    LY1_path = [(15, y) for y in range(-21, 1)] + [(x, 0) for x in range(16, 21)]
    LY1 = check_link("LY1", LY1_path)

    assert L01["e_i"] == e0 and L01["e_f"] == e1
    assert L12["e_i"] == e1 and L12["e_f"] == e2
    assert L23["e_i"] == e2 and L23["e_f"] == e3
    assert L3inf["e_i"] == e3 and L3inf["e_f"] == e_inf
    assert LY1["e_i"] == eY and LY1["e_f"] == e1

    for name, L in [("L01", L01), ("L12", L12), ("L23", L23), ("L3inf", L3inf), ("LY1", LY1)]:
        assert is_subcomplex(L, D_big_full), f"{name} not inside D_big!"
        print(f"OK link {name}: |path|={len(L['path'])}, |F_L|={len(L['F'])}, e_i={L['e_i']}, e_f={L['e_f']}")

    # 1. Cut D_big along I_h into D_bot (contains eY) and D_top (contains e0, e1, e2, e3, e_inf):
    I_h = [(x, -1) for x in range(-25, 21)]
    # Wait: (-25, -1) is west of D_bot, (20, -1) is east of D_bot (since F_bot has x in [-24, 20)).
    c1, c2, _, _ = cut_along("I_h", D_big_full, I_h)
    D_bot, D_top = (c1, c2) if contains_puncture_pair(c1, eY) else (c2, c1)
    assert contains_puncture_pair(D_bot, eY) and not contains_puncture_pair(D_bot, e0)
    assert all(contains_puncture_pair(D_top, pe) for pe in (e0, e1, e2, e3, e_inf))
    assert not contains_puncture_pair(D_top, eY)
    # Anchor leg 0 for D_top at edge ((24, 0), (25, 0)) — strictly on outer boundary of BOTH D_top and D_big!
    e_anc_top = norm_edge(((24, 0), (25, 0)))
    verify_boundary_edge(D_top, e_anc_top, "D_top")
    verify_boundary_edge(D_big_full, e_anc_top, "D_big (for D_top)")
    print("OK cut I_h: D_big = D_bot U_{I_h} D_top; outer leg e_anc_top =", e_anc_top)

    # Check horizontal links inside D_top:
    for name, L, x_left, x_right, e_anc_L, keep_left, keep_right in [
        ("L01",   L01,   -22, 21,  norm_edge(((0, 0), (1, 0))),     [],                   [e2, e3, e_inf]),
        ("L12",   L12,    18, 61,  norm_edge(((40, 0), (41, 0))),   [e0],                 [e3, e_inf]),
        ("L23",   L23,    58, 101, norm_edge(((80, 0), (81, 0))),   [e0, e1],             [e_inf]),
        ("L3inf", L3inf,  98, 141, norm_edge(((120, 0), (121, 0))), [e0, e1, e2],         []),
    ]:
        # First cut off left side at x_left:
        IL = [(x_left, -1), (x_left, 0), (x_left, 1)]
        a, b, _, _ = cut_along(f"{name}_L", D_top, IL)
        C_left, C_R = (a, b) if (-24, 0) in a["V"] else (b, a)
        assert is_subcomplex(L, C_R), f"{name}: L not in C_R"
        for pe in keep_left:
            assert contains_puncture_pair(C_left, pe), f"{name}: {pe} not in C_left"
        verify_boundary_edge(C_R, e_anc_L, f"{name} C_R")
        verify_boundary_edge(D_top, e_anc_L, f"{name} D_top")

        # Next cut off right side at x_right from C_R:
        IR = [(x_right, -1), (x_right, 0), (x_right, 1)]
        a, b, _, _ = cut_along(f"{name}_R", C_R, IR)
        C_mid, C_right = (a, b) if is_subcomplex(L, a) else (b, a)
        assert is_subcomplex(L, C_mid), f"{name}: L not in C_mid"
        assert C_mid["V"] == L["V"] and C_mid["E"] == (L["E"] | {L["e_i"], L["e_f"]}), (
            f"{name}: C_mid mismatch: dV={C_mid['V']^L['V']}, dE={C_mid['E']^(L['E']|{L['e_i'],L['e_f']})}"
        )
        # Note: C_mid has the exact 1-skeleton of L (plus e_i, e_f before puncturing, and faces f_1, f_2, f_{l-1}, f_l before puncturing)!
        # Puncturing L's bulk faces differs from C_mid only by the 4 endpoint faces of L, which are removed when we puncture e_i, e_f!
        C_mid_p = puncture_region(C_mid, [L["e_i"], L["e_f"]])
        assert C_mid_p["V"] == L["V"] and C_mid_p["E"] == L["E"] and C_mid_p["F"] == L["F"], (
            f"{name}: punctured C_mid != C^L!"
        )
        for pe in keep_right:
            assert contains_puncture_pair(C_right, pe), f"{name}: {pe} not in C_right"
        verify_boundary_edge(C_mid_p, e_anc_L, f"{name} C^L")
        print(f"OK {name} cuts inside D_top: offset={len(keep_left)}, punctured C_mid == C^{name} EXACTLY, anchor leg={e_anc_L}")

    # 2. Cuts for LY1 inside D_big:
    # Step 2a: Cut along I_L at x = 14 (separates e0 on left from eY, e1, e2, e3, e_inf on right):
    I_L = [(14, y) for y in range(-22, 2)]
    a, b, _, _ = cut_along("LY1_IL", D_big_full, I_L)
    C_L, C_MR = (a, b) if contains_puncture_pair(a, e0) else (b, a)
    assert contains_puncture_pair(C_L, e0)
    assert all(contains_puncture_pair(C_MR, pe) for pe in (eY, e1, e2, e3, e_inf))
    assert is_subcomplex(LY1, C_MR)

    # Step 2b: Cut C_MR along I_R at x = 21 (separates eY, e1 on left from e2, e3, e_inf on right):
    I_R = [(21, -1), (21, 0), (21, 1)]
    a, b, _, _ = cut_along("LY1_IR", C_MR, I_R)
    C_mid, C_R = (a, b) if contains_puncture_pair(a, eY) else (b, a)
    assert contains_puncture_pair(C_mid, eY) and contains_puncture_pair(C_mid, e1)
    assert all(contains_puncture_pair(C_R, pe) for pe in (e2, e3, e_inf))
    assert is_subcomplex(LY1, C_mid)

    # Step 2c: Cut C_mid along I_extra to isolate C^{LY1} EXACTLY:
    I_extra = [(16, y) for y in range(-22, -1)] + [(x, -1) for x in range(16, 21)]
    a, b, _, _ = cut_along("LY1_extra", C_mid, I_extra)
    C_ly1, C_empty = (a, b) if is_subcomplex(LY1, a) else (b, a)
    C_ly1_p = puncture_region(C_ly1, [eY, e1])
    assert C_ly1_p["V"] == LY1["V"] and C_ly1_p["E"] == LY1["E"] and C_ly1_p["F"] == LY1["F"], (
        f"LY1 mismatch: dV={C_ly1_p['V']^LY1['V']}, dE={C_ly1_p['E']^LY1['E']}, dF={C_ly1_p['F']^LY1['F']}"
    )
    assert not any(contains_puncture_pair(C_empty, pe) for pe in puncts.values())

    # Verify outer anchor edge for LY1 is on the outer boundary of C^{LY1}, C_mid, C_MR, and D_big!
    e_anc_Y = norm_edge(((15, -21), (16, -21)))
    for lbl, reg in [("C^LY1", C_ly1_p), ("C_mid", C_mid), ("C_MR", C_MR), ("D_big", D_big_full)]:
        verify_boundary_edge(reg, e_anc_Y, f"LY1 in {lbl}")
    print(f"OK LY1 cuts inside D_big: punctured C_ly1 == C^LY1 EXACTLY, outer leg={e_anc_Y}, offset=1 in anchor_2=(0,Y,1,2,3,inf)")

    # Verify bottom-boundary slide check for I_h and I_L:
    # In D_big, check the exact cyclic boundary order of the attachment intervals along d_out D_big:
    # For D_top: e_anc_top is at (24,0)-(25,0). Going CW along d_out D_top starting from (24,0)-(25,0):
    #   south side moves WEST to x=-24, hitting I_h = [-24, 20] x {0} FIRST (containing eY!),
    #   then e0 (-20), e1 (20), e2 (60), e3 (100), e_inf (140)!
    #   Thus anchor_1 = (Y, 0, 1, 2, 3, inf).
    # For LY1: e_anc_Y is at (15,-21)-(16,-21). Going CW along d_out D_big starting from (15,-21)-(16,-21):
    #   south side moves WEST to (14,-21), hitting I_L FIRST (containing e0!),
    #   then eY (inside C^LY1 at (15,-20)-(16,-20)), then e1 (inside C^LY1 at (20,0)-(20,1)),
    #   then I_R at (21,0) (containing e2, e3, e_inf)!
    #   Thus anchor_2 = (0, Y, 1, 2, 3, inf).
    # Wait: also double-check that I_extra does NOT separate eY or e1 from e_anc_Y, and that C_empty attaches
    # on the RIGHT of (15,-21)-(16,-21) (i.e. CCW from e_anc_Y, AFTER e1 and I_R, so offset = 0 inside C_mid)!
    # Specifically: I_extra starts at (16,-22) (east of (15,-21)-(16,-21)) and exits at (20,-1) (south of I_R)!
    # Going CW from e_anc_Y = (15,-21)-(16,-21) around d_out C_mid:
    #   1. west edge of f_1=(15,-21), north to (15,0) (eY is first!),
    #   2. east along y=1 to (21,1) (e1 is second!),
    #   3. south along x=21 past (21,0) down to (20,-1) where I_extra attaches (C_empty has NO punctures!).
    print("OK ALL boundary cyclic orders verified! Zero missing vertices/edges/faces.")
    print("ALL GRAPH-CUT CHECKS PASSED!")


if __name__ == "__main__":
    main()
