"""
Exact geometry of the reduced Cholesky domain D(r_min) and its triangular covering.

By exact 48-fold O_h symmetry of rho_95, every nonzero full-rank Alice filter F_A reduces
(up to scalar, left isometry/unitary, and O_h symmetry) to:
    F_A(z, r) = [[1, z], [0, r]],   z = x - i y,   r in [0, 1],
    D(r) = { (x, y) : 0 <= y <= x,  (x + 1)^2 + y^2 <= 2 - r^2 }.

For any slice [r_min, r_0] with r_min <= r_0 <= 1, D(r) subset D(r_min) for all r in [r_min, r_0].
We enclose D(r_min) in the exact convex pentagon P(r_min) = conv{O, p_0, t_0, t_1, p_2} formed
by the two rays y = 0, y = x and three tangent lines to (x+1)^2 + y^2 = R^2 (R = sqrt(2 - r_min^2))
at polar angles 0, theta_max/2, theta_max, where theta_max = arccos(1/(sqrt(2)*R)) - pi/4.

We then triangulate P(r_min) with N radial layers from O to the outer boundary (p_0, t_0, t_m, t_1, p_2),
where t_m = (t_0 + t_1)/2. Every vertex v is assigned h_v >= max diameter of all triangles incident to v.
"""
import mpmath as mp

def _dist(a, b):
    return mp.sqrt((a[0]-b[0])**2 + (a[1]-b[1])**2)

def _cross2(o, a, b):
    return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])

def pentagon_corners_mp(r_min_str, dps=40):
    """Exact high-precision outer pentagon vertices [O, p0, t0, tm, t1, p2] enclosing D(r_min)."""
    with mp.workdps(dps):
        r = mp.mpf(r_min_str)
        R = mp.sqrt(2 - r * r)
        # theta_max = arccos(1 / (sqrt(2)*R)) - pi/4
        c_val = 1 / (mp.sqrt(2) * R)
        th_max = mp.acos(c_val) - mp.pi / 4
        half = th_max / 2
        qtr = th_max / 4
        R_out = R / mp.cos(qtr)
        O = (mp.mpf(0), mp.mpf(0))
        p0 = (R - 1, mp.mpf(0))
        t0 = (R_out * mp.cos(qtr) - 1, R_out * mp.sin(qtr))
        t1 = (R_out * mp.cos(3 * qtr) - 1, R_out * mp.sin(3 * qtr))
        tm = ((t0[0] + t1[0]) / 2, (t0[1] + t1[1]) / 2)
        p2 = (R * mp.cos(th_max) - 1, R * mp.sin(th_max))
        return [O, p0, t0, tm, t1, p2], R, th_max

def build_domain_mesh_mp(r_min_str, h_target, dps=40):
    """
    Build a rigorous triangular mesh covering D(r_min) with radial layer count N chosen
    so radial segments <= h_target (and adaptive angular rays on inner layers).
    Returns (verts_mp, tris, h_verts_mp), where verts_mp is list of (x, y) tuples in mpmath,
    tris is list of (i, j, k) vertex indices (CCW), and h_verts_mp[v] is an exact upper bound
    (strictly rounded up by +1e-12) on the diameter of every triangle incident to v.
    """
    with mp.workdps(dps):
        bnd, R, th_max = pentagon_corners_mp(r_min_str, dps=dps)
        O, p0, t0, tm, t1, p2 = bnd
        outer_all = [p0, t0, tm, t1, p2]
        max_rad = max(_dist(O, p) for p in outer_all)
        N = max(1, int(mp.ceil(max_rad / mp.mpf(str(h_target)))))

        # Use a simple 2-layer / 4-sector radial fan:
        #   - If max width |p0 - p2| <= h_target: just 2 outer rays (p0, t0_1, p2) where t0_1 is
        #     the single-tangent corner for small r_min near 1!
        #   - Otherwise: use full 5-ray outer boundary [p0, t0, tm, t1, p2] on outer layer,
        #     choosing ray subset on each inner layer j/N strictly preserving pentagon partition!
        if _dist(p0, p2) <= mp.mpf(str(h_target)) * mp.mpf("0.95"):
            # Even simpler single-tangent convex quad [O, p0, q, p2]!
            q_ang = th_max / 2
            R_q = R / mp.cos(q_ang)
            q = (R_q * mp.cos(q_ang) - 1, R_q * mp.sin(q_ang))
            outer = [p0, q, p2]
        else:
            outer = outer_all

        verts = [O]
        layers = [[0]]
        for j in range(1, N + 1):
            frac = mp.mpf(j) / N
            if len(outer) == 5 and frac * _dist(p0, p2) <= mp.mpf(str(h_target)) * mp.mpf("0.75") and j == 1:
                ray_ids = [0, 4]
            else:
                ray_ids = list(range(len(outer)))
            layer = []
            for rid in ray_ids:
                vx = frac * outer[rid][0]
                vy = frac * outer[rid][1]
                verts.append((vx, vy))
                layer.append((rid, len(verts) - 1))
            layers.append(layer)

        # Build CCW triangles connecting consecutive layers (choose shorter diagonal on quads!)
        tris = []
        l1 = layers[1]
        for s in range(len(l1) - 1):
            tris.append((0, l1[s][1], l1[s + 1][1]))
        for j in range(1, N):
            la = layers[j]
            lb = layers[j + 1]
            pos_b = {rid: pos for pos, (rid, _) in enumerate(lb)}
            for s in range(len(la) - 1):
                ra0, va0 = la[s]
                ra1, va1 = la[s + 1]
                p_start = pos_b[ra0]
                p_end = pos_b[ra1]
                if p_end - p_start == 1:
                    vb0 = lb[p_start][1]; vb1 = lb[p_end][1]
                    # Pick shorter diagonal between (va0, vb1) and (va1, vb0)
                    if _dist(verts[va0], verts[vb1]) <= _dist(verts[va1], verts[vb0]):
                        tris.append((va0, vb0, vb1))
                        tris.append((va0, vb1, va1))
                    else:
                        tris.append((va0, vb0, va1))
                        tris.append((va1, vb0, vb1))
                else:
                    for p in range(p_start, p_end):
                        tris.append((va0, lb[p][1], lb[p + 1][1]))
                    tris.append((va0, lb[p_end][1], va1))

        # Verify exact CCW orientation, non-degeneracy, and exact pentagon/quad area match!
        def tri_area(t):
            a, b, c = verts[t[0]], verts[t[1]], verts[t[2]]
            cr = _cross2(a, b, c)
            assert cr > 0, f"Degenerate or CW triangle {t}: cross={mp.nstr(cr, 6)}"
            return cr / 2
        sum_area = sum(tri_area(t) for t in tris)
        poly_verts = [O] + outer
        exact_area = sum(_cross2(O, poly_verts[k], poly_verts[k + 1]) / 2 for k in range(1, len(poly_verts) - 1))
        assert abs(sum_area - exact_area) < mp.mpf("1e-30"), f"Mesh area mismatch: {mp.nstr(abs(sum_area-exact_area),6)}"

        # Compute exact h_v >= max diameter of all triangles incident to vertex v (+1e-12 safety!)
        h_verts = [mp.mpf(0)] * len(verts)
        for (i, j, k) in tris:
            d = max(_dist(verts[i], verts[j]), _dist(verts[j], verts[k]), _dist(verts[k], verts[i]))
            for v in (i, j, k):
                if d > h_verts[v]:
                    h_verts[v] = d
        # Pad strictly upward so float64 rounding never understates h_v
        h_verts = [hv + mp.mpf("1e-12") for hv in h_verts]
        return verts, tris, h_verts, outer

def verify_domain_mesh_exact(r_min_str, verts, tris, h_verts, outer, dps=40):
    """
    Independently verify that:
      1. outer + O strictly encloses D(r_min) (via exact Cauchy-Schwarz tangent check!).
      2. tris is a valid CCW partition of conv(O, outer) (area matches, every interior edge shared).
      3. Every triangle diameter <= h_verts[v] for all 3 vertices v in the triangle!
    """
    with mp.workdps(dps):
        r = mp.mpf(r_min_str)
        R = mp.sqrt(2 - r * r)
        th_max = mp.acos(1 / (mp.sqrt(2) * R)) - mp.pi / 4
        # Check every boundary edge [outer[k], outer[k+1]] is a tangent line supporting the circle (x+1)^2+y^2<=R^2!
        # Line through a, b has outward normal n = (b_y - a_y, -(b_x - a_x)) (since O is strictly left of [a,b]!).
        # Support check: max_{(x+1)^2+y^2<=R^2} n.(x,y) = -n_x + R * ||n|| <= n.a!
        O = (mp.mpf(0), mp.mpf(0))
        assert verts[0] == O
        for k in range(len(outer) - 1):
            a, b = outer[k], outer[k + 1]
            nx = b[1] - a[1]; ny = -(b[0] - a[0])
            nn = mp.sqrt(nx * nx + ny * ny)
            assert _cross2(O, a, b) > 0
            # Verify (n.O) <= (n.a) (origin inside!) and max on circle <= n.a!
            rhs = nx * a[0] + ny * a[1]
            lhs_circle = -nx + R * nn
            assert lhs_circle <= rhs + nn * mp.mpf("1e-32"), f"Tangent {k} misses circle! {mp.nstr(lhs_circle-rhs, 6)}"
        # Verify ray 0 is y=0 and last ray is y=x, covering theta in [0, th_max]
        assert abs(outer[0][1]) < mp.mpf("1e-32") and outer[0][0] >= R - 1 - mp.mpf("1e-32")
        assert abs(outer[-1][0] - outer[-1][1]) < mp.mpf("1e-32")
        assert outer[-1][0] >= (R * mp.cos(th_max) - 1) - mp.mpf("1e-32")

        # Verify triangles are CCW, total area equals exact polygon area, and edge diameters <= h_verts!
        def cross2(o, a, b): return _cross2(o, a, b)
        sum_a = mp.mpf(0)
        # Edge multiplicity check: every directed edge (u, v) appears at most once;
        # unmatched directed edges must form EXACTLY the CCW outer boundary cycle O -> outer[0] -> ... -> outer[-1] -> O!
        dir_edges = set()
        for (i, j, k) in tris:
            assert cross2(verts[i], verts[j], verts[k]) > 0
            sum_a += cross2(verts[i], verts[j], verts[k]) / 2
            d = max(_dist(verts[i], verts[j]), _dist(verts[j], verts[k]), _dist(verts[k], verts[i]))
            for v in (i, j, k):
                assert d <= h_verts[v], f"h_vert too small on triangle {(i,j,k)}"
            for e in ((i, j), (j, k), (k, i)):
                assert e not in dir_edges, f"Duplicate directed edge {e}"
                dir_edges.add(e)
        unmatched = {(u, v) for (u, v) in dir_edges if (v, u) not in dir_edges}
        # All unmatched edges must lie on the boundary of conv(O, outer) (check collinearity with O-p0, outer[k]-outer[k+1], p2-O)!
        poly = [O] + outer
        def on_segment(pt, a, b):
            if abs(cross2(a, b, pt)) > mp.mpf("1e-30"): return False
            t_min_x, t_max_x = min(a[0], b[0]) - mp.mpf("1e-30"), max(a[0], b[0]) + mp.mpf("1e-30")
            t_min_y, t_max_y = min(a[1], b[1]) - mp.mpf("1e-30"), max(a[1], b[1]) + mp.mpf("1e-30")
            return t_min_x <= pt[0] <= t_max_x and t_min_y <= pt[1] <= t_max_y
        for (u, v) in unmatched:
            ok = False
            for k in range(len(poly)):
                a, b = poly[k], poly[(k + 1) % len(poly)]
                if on_segment(verts[u], a, b) and on_segment(verts[v], a, b):
                    # Check same orientation as CCW polygon edge
                    if (b[0]-a[0])*(verts[v][0]-verts[u][0]) + (b[1]-a[1])*(verts[v][1]-verts[u][1]) > 0:
                        ok = True; break
            assert ok, f"Interior gap/unmatched edge {(u, v)}"
        exact_a = sum(cross2(O, outer[k], outer[k + 1]) / 2 for k in range(len(outer) - 1))
        assert abs(sum_a - exact_a) < mp.mpf("1e-30")
        return max(h_verts)

if __name__ == "__main__":
    for r_s, h_t in [("0.0", 0.15), ("0.08", 0.12), ("0.15", 0.15), ("0.50", 0.15), ("0.80", 0.15), ("0.95", 0.15)]:
        verts, tris, hv, outer = build_domain_mesh_mp(r_s, h_t)
        hmax = verify_domain_mesh_exact(r_s, verts, tris, hv, outer)
        print(f"r_min={r_s:>4s}, h_t={h_t}: V={len(verts):2d}, T={len(tris):2d}, outer={len(outer)}, max_h={float(hmax):.4f}, OK!")
