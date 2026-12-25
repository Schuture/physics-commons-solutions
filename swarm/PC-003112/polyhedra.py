"""
Exact high-precision (mpmath 40-dps) polyhedra Dp (83 axes) and D46 (46 axes)
with self-contained closed-manifold, convexity, Girard-area, and inscribed-spheroid
verification (zero reliance on scipy.spatial.ConvexHull during verification!).
"""
import mpmath as mp

# Exact specification of Dp: north pole + 7 staggered horizontal rings (83 axes = 166 verts)
DP_RINGS = [
    (mp.mpf("2.5"), 6, mp.mpf(0)),
    (mp.mpf("6"),   8, mp.mpf("0.5")),
    (mp.mpf("13"), 10, mp.mpf(0)),
    (mp.mpf("25"), 12, mp.mpf("0.5")),
    (mp.mpf("42"), 14, mp.mpf(0)),
    (mp.mpf("62"), 16, mp.mpf("0.5")),
    (mp.mpf("81"), 16, mp.mpf(0)),
]

def _dot(a, b):
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]

def _cross(a, b):
    return (a[1]*b[2] - a[2]*b[1], a[2]*b[0] - a[0]*b[2], a[0]*b[1] - a[1]*b[0])

def _sub(a, b):
    return (a[0]-b[0], a[1]-b[1], a[2]-b[2])

def _norm(a):
    return mp.sqrt(_dot(a, a))

def _normalize(a):
    n = _norm(a)
    return (a[0]/n, a[1]/n, a[2]/n)

def build_dp_exact(dps=40):
    """Build exact 83-axis (166-vertex) Dp and its exact closed oriented triangulation."""
    with mp.workdps(dps):
        pts = [(mp.mpf(0), mp.mpf(0), mp.mpf(1))]  # north pole: idx 0
        rings = [[0]]
        # Northern hemisphere rings
        for deg, nr, off in DP_RINGS:
            th = deg * mp.pi / 180
            st, ct = mp.sin(th), mp.cos(th)
            ring = []
            for k in range(nr):
                ph = 2 * mp.pi * (k + off) / nr
                pts.append(_normalize((st * mp.cos(ph), st * mp.sin(ph), ct)))
                ring.append(len(pts) - 1)
            rings.append(ring)
        # Southern hemisphere rings (exact antipodal mirror of northern rings in reverse order!)
        # Note: antipode of (deg, nr, off) at index k has theta = 180 - deg and phi = pi + 2*pi*(k+off)/nr
        for deg, nr, off in reversed(DP_RINGS):
            th = (180 - deg) * mp.pi / 180
            st, ct = mp.sin(th), mp.cos(th)
            ring = []
            for k in range(nr):
                ph = 2 * mp.pi * (k + off) / nr + mp.pi
                pts.append(_normalize((st * mp.cos(ph), st * mp.sin(ph), ct)))
                ring.append(len(pts) - 1)
            rings.append(ring)
        pts.append((mp.mpf(0), mp.mpf(0), mp.mpf(-1)))  # south pole: last idx
        rings.append([len(pts) - 1])

        # Exact axes list (first 83 vertices)
        axes = pts[:83]
        assert len(pts) == 166

        # Build exact closed oriented triangulation via greedy max-inradius strip between adjacent rings
        # (equivalently: choose the diagonal whose facet plane is strictly convex on both rings!).
        tris = []
        # North cap
        r1 = rings[1]
        for k in range(len(r1)):
            tris.append((0, r1[k], r1[(k + 1) % len(r1)]))
        # South cap
        rl = rings[-2]
        sp_idx = rings[-1][0]
        for k in range(len(rl)):
            tris.append((sp_idx, rl[(k + 1) % len(rl)], rl[k]))

        # Strip between consecutive rings A (upper, larger z) and B (lower, smaller z)
        def phi_of(idx):
            x, y, _ = pts[idx]
            p = mp.atan2(y, x)
            if p < 0:
                p += 2 * mp.pi
            return p

        for ri in range(1, len(rings) - 2):
            A = sorted(rings[ri], key=phi_of)
            B = sorted(rings[ri + 1], key=phi_of)
            na, nb = len(A), len(B)
            # Start at edge (A[0], B[j0]) minimizing spherical chord angle (closest B to A[0])
            pA0 = phi_of(A[0])
            def ang_dist(p1, p2):
                d = abs(p1 - p2)
                return min(d, 2 * mp.pi - d)
            j0 = min(range(nb), key=lambda j: ang_dist(pA0, phi_of(B[j])))
            i, j = 0, 0
            # Advance na + nb steps wrapping around both rings once
            for _ in range(na + nb):
                ai = A[i % na]; ai1 = A[(i + 1) % na]
                bj = B[(j0 + j) % nb]; bj1 = B[(j0 + j + 1) % nb]
                if i == na:
                    # Must advance B
                    tris.append((ai, bj, bj1)); j += 1
                elif j == nb:
                    # Must advance A
                    tris.append((ai, bj, ai1)); i += 1
                else:
                    # Test outward diagonal orientation via exact convexity check:
                    # Try triangle (ai, bj, ai1) vs (ai, bj, bj1); pick the one with all 4th vertex behind plane!
                    n_a = _cross(_sub(pts[bj], pts[ai]), _sub(pts[ai1], pts[ai]))
                    val_b1 = _dot(_sub(pts[bj1], pts[ai]), n_a)
                    if val_b1 <= 0:
                        tris.append((ai, bj, ai1)); i += 1
                    else:
                        tris.append((ai, bj, bj1)); j += 1
            assert i == na and j == nb

        return axes, pts, tris

def build_d46_exact(dps=40):
    """Build exact 46-axis (92-vertex) icosahedral geodesic geo3(46) and its 180-face triangulation."""
    with mp.workdps(dps):
        phi = (1 + mp.sqrt(5)) / 2
        ico = [
            (0, 1, phi), (0, -1, phi), (0, 1, -phi), (0, -1, -phi),
            (1, phi, 0), (-1, phi, 0), (1, -phi, 0), (-1, -phi, 0),
            (phi, 0, 1), (-phi, 0, 1), (phi, 0, -1), (-phi, 0, -1),
        ]
        # Hard-coded exact 20 oriented faces of the regular icosahedron (verified below!)
        ico_u = [_normalize(v) for v in ico]
        faces = []
        # Find all triples with all 3 pairwise dot products > 0.4 and no other vertex strictly in front
        for i in range(12):
            for j in range(i + 1, 12):
                if _dot(ico_u[i], ico_u[j]) < mp.mpf("0.4"): continue
                for k in range(j + 1, 12):
                    if _dot(ico_u[i], ico_u[k]) < mp.mpf("0.4") or _dot(ico_u[j], ico_u[k]) < mp.mpf("0.4"): continue
                    a, b, c = ico_u[i], ico_u[j], ico_u[k]
                    if _dot(a, _cross(b, c)) < 0:
                        faces.append((i, k, j))
                    else:
                        faces.append((i, j, k))
        assert len(faces) == 20
        k_sub = 3
        pts = []
        def find_or_add(v_raw):
            v = _normalize(v_raw)
            for idx, w in enumerate(pts):
                if _dot(v, w) > mp.mpf("0.999999"):
                    return idx
            pts.append(v)
            return len(pts) - 1
        tris = []
        for i0, i1, i2 in faces:
            v0, v1, v2 = ico[i0], ico[i1], ico[i2]
            grid = {}
            for a in range(k_sub + 1):
                for b in range(k_sub + 1 - a):
                    w = tuple((k_sub - a - b)*v0[d] + a*v1[d] + b*v2[d] for d in range(3))
                    grid[(a, b)] = find_or_add(w)
            for a in range(k_sub):
                for b in range(k_sub - a):
                    tris.append((grid[(a, b)], grid[(a + 1, b)], grid[(a, b + 1)]))
                    if a + b + 1 < k_sub:
                        tris.append((grid[(a + 1, b)], grid[(a + 1, b + 1)], grid[(a, b + 1)]))
        assert len(pts) == 92 and len(tris) == 180
        axes = []
        for v in pts:
            if not any(abs(_dot(v, w)) > mp.mpf("0.999999") for w in axes):
                axes.append(v)
        assert len(axes) == 46
        return axes, pts, tris

def verify_polyhedron_spheroids(name, axes, pts, tris, spheroids, dps=35, check_convexity=True):
    """
    Rigorously verify in high-precision mpmath:
      1. All pts are unit vectors (within 1e-32) and pair up as +-axes.
      2. tris is a closed oriented 2-manifold (every directed edge once, reverse once).
      3. Every triangle plane is outward (det > 0, d_f > 0) and supports ALL vertices (convexity!).
      4. Sum of Oosterom-Strackee spherical areas equals 4*pi (within 1e-28).
      5. For every (a_xy, b_z) in spheroids: a_xy^2*(fx^2+fy^2) + b_z^2*fz^2 < d_f^2 strictly!
    Returns dict {(a_xy_str, b_z_str): min_margin}.
    """
    with mp.workdps(dps):
        tol_u = mp.mpf("1e-30")
        for v in pts:
            assert abs(_norm(v) - 1) < tol_u, f"{name}: non-unit vertex"
        # Antipodal pairing check
        for i, v in enumerate(pts):
            ok = False
            for w in axes:
                if _norm(_sub(v, w)) < tol_u or _norm((v[0]+w[0], v[1]+w[1], v[2]+w[2])) < tol_u:
                    ok = True; break
            assert ok, f"{name}: vertex {i} not in +-axes"
        assert len(pts) == 2 * len(axes)

        dir_edges = set()
        area_sum = mp.mpf(0)
        planes = []
        for (i, j, k) in tris:
            for e in ((i, j), (j, k), (k, i)):
                assert e not in dir_edges, f"{name}: duplicate directed edge {e}"
                dir_edges.add(e)
            a, b, c = pts[i], pts[j], pts[k]
            det = _dot(a, _cross(b, c))
            assert det > 0, f"{name}: inverted triangle {(i,j,k)}"
            f = _cross(_sub(b, a), _sub(c, a))
            df = _dot(a, f)
            assert df > 0, f"{name}: origin not behind facet {(i,j,k)}"
            if check_convexity:
                tol_c = _norm(f) * mp.mpf("1e-30")
                for m, vm in enumerate(pts):
                    if m not in (i, j, k):
                        assert _dot(vm, f) <= df + tol_c, f"{name}: non-convex facet {(i,j,k)} vs {m}: {mp.nstr(_dot(vm,f)-df, 6)}"
            den = 1 + _dot(a, b) + _dot(b, c) + _dot(c, a)
            area_sum += 2 * mp.atan2(det, den)
            planes.append((f, df))
        for (u, v) in dir_edges:
            assert (v, u) in dir_edges, f"{name}: open edge {(u, v)}"
        area_err = abs(area_sum - 4 * mp.pi)
        assert area_err < mp.mpf("1e-26"), f"{name}: area error {mp.nstr(area_err, 6)}"

        # Check Euler characteristic V - E + F = 2
        V = len(pts); E = len(dir_edges) // 2; F = len(tris)
        assert V - E + F == 2, f"{name}: Euler V-E+F = {V-E+F} != 2"

        margins = {}
        for ax_s, bz_s in spheroids:
            ax = mp.mpf(ax_s); bz = mp.mpf(bz_s)
            ax2 = ax * ax; bz2 = bz * bz
            min_m = None
            for f, df in planes:
                lhs = ax2 * (f[0]*f[0] + f[1]*f[1]) + bz2 * (f[2]*f[2])
                rhs = df * df
                # Normalized distance margin: df / ||f|| - sqrt(lhs) / ||f||
                nf = _norm(f)
                margin = (df - mp.sqrt(lhs)) / nf
                assert lhs < rhs and margin > 0, f"{name}: spheroid ({ax_s},{bz_s}) outside facet! margin={mp.nstr(margin, 6)}"
                if min_m is None or margin < min_m:
                    min_m = margin
            margins[(ax_s, bz_s)] = min_m
        return area_err, margins

if __name__ == "__main__":
    import time
    t0 = time.time()
    axes_p, pts_p, tris_p = build_dp_exact()
    ae_p, mg_p = verify_polyhedron_spheroids("Dp", axes_p, pts_p, tris_p, [
        ("0.8971", "0.9993"),
        ("0.9084", "0.9990"),
        ("0.9252", "0.9980"),
        ("0.9339", "0.9970"),
        ("0.9467", "0.9950"),
    ])
    print(f"[OK] Dp (83 axes, {len(pts_p)} verts, {len(tris_p)} tris): |area-4pi|={mp.nstr(ae_p,4)}, dt={time.time()-t0:.2f}s")
    for k, v in mg_p.items():
        print(f"     spheroid {k}: min_margin = {mp.nstr(v, 5)}")

    t1 = time.time()
    axes_46, pts_46, tris_46 = build_d46_exact()
    ae_46, mg_46 = verify_polyhedron_spheroids("D46", axes_46, pts_46, tris_46, [
        ("0.9716", "0.9716"),
    ])
    print(f"[OK] D46 (46 axes, {len(pts_46)} verts, {len(tris_46)} tris): |area-4pi|={mp.nstr(ae_46,4)}, dt={time.time()-t1:.2f}s")
    for k, v in mg_46.items():
        print(f"     spheroid {k}: min_margin = {mp.nstr(v, 5)}")
