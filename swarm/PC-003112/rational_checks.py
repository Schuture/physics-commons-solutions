"""Integer checks of the filter cover, spheroids and vertex certificates.

The floating-point and mpmath routines propose numbers and combinatorics.
After conversion to integers, the checks make no assumptions about the
accuracy of those proposals. See solution.md, sections 5 and 6.
"""
from fractions import Fraction
from math import isqrt
from pathlib import Path
import json
import os

for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
import geometry
import polyhedra


D = 10**15
RESTORED = (2, 5, 13, 14, 21, 26, 28, 45, 53, 54)
HERE = Path(__file__).resolve().parent / "certs"
I4 = np.array([1, 1, 1, 1] + [0]*12, dtype=object)
TRIU = np.triu_indices(4, 1)


def dec(s):
    """A decimal schedule entry in units of 1/D."""
    assert isinstance(s, str)
    x = Fraction(s) * D
    assert x.denominator == 1
    return x.numerator


def inventory(root, schedule):
    """Fail before expensive checks if even one scheduled archive is absent."""
    assert __debug__ and len(schedule) == 61
    files = {f"slice_{i:02d}.npz" for i in range(61)}
    have = {p.name for p in root.glob("slice_*.npz")}
    assert files == have, f"missing {sorted(files-have)}, unexpected {sorted(have-files)}"
    end = 0
    for i, sl in enumerate(schedule):
        assert sl["idx"] == i and sl["poly"] in ("Dp", "D46")
        lo, hi = dec(sl["r_lo"]), dec(sl["r_hi"])
        assert end == lo < hi <= D
        end = hi
        assert 0 < dec(sl["axy"]) <= D and 0 < dec(sl["bz"]) <= D
        p, eta = dec(sl["p_xi"]), dec(sl["eta_p"])
        assert 0 <= p <= D and 0 < eta <= D
        if i == 0:
            mu, cap = dec(sl["mu"]), dec(sl["ec"])
            assert sl["kind"] == "asym" and (p, eta) == (0, D)
            assert mu > 0 and 0 < cap <= D and mu*cap >= D*hi
        else:
            assert sl["kind"] == "geom"
            if not p:
                assert 3*eta**2 < 2*D**2
    assert end == D


def det2(a, b):
    return a[0]*b[1] - a[1]*b[0]


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def edges(t):
    i, j, k = t
    return (i, j), (j, k), (k, i)


def boundary(triangles):
    directed = set()
    for tri in triangles:
        for u, v in edges(tri):
            assert u != v and (u, v) not in directed
            directed.add((u, v))
    return {(u, v) for u, v in directed if (v, u) not in directed}


def mesh(sl):
    """Exact oriented triangle cover in grid units and squared diameters."""
    raw, triangles, _, _ = geometry.build_domain_mesh_mp(
        sl["r_lo"], float(sl["h_target"]), dps=40)
    # Expand about the origin before rounding so tangent edges have slack.
    # Only the final integer inequalities supply the proof of containment.
    points = [tuple(round(float(c) * (D + 100000)) for c in v) for v in raw]
    assert points[0] == (0, 0) and len(set(points)) == len(points)
    assert all(0 <= y <= x for x, y in points)
    h2 = [0] * len(points)
    for tri in triangles:
        assert all(0 <= i < len(points) for i in tri)
        a, b, c = [points[i] for i in tri]
        assert det2(sub(b, a), sub(c, a)) > 0
        sides = [sub(points[i], points[j]) for i, j in edges(tri)]
        diam2 = max(dot(s, s) for s in sides)
        for i in tri:
            h2[i] = max(h2[i], diam2)
    assert min(h2) > 0

    # All unpaired edges form a single positively oriented boundary.
    # The outer chain has strictly increasing polar angle and lies beyond
    # the disk in every intervening direction.
    fringe = boundary(triangles)
    follow = dict(fringe)
    assert len(follow) == len(fringe) and set(follow) == set(follow.values())
    r2 = 2*D*D - dec(sl["r_lo"])**2
    u = 0
    sections = []
    while follow:
        v = follow.pop(u)
        a, b = points[u], points[v]
        if a[1] == b[1] == 0:
            assert b[0] > a[0]
            sections.append(0)
        elif a[0] == a[1] and b[0] == b[1]:
            assert a[0] > b[0]
            sections.append(2)
        else:
            assert det2(a, b) > 0
            n = b[1] - a[1], a[0] - b[0]
            offset = dot(n, (a[0]+D, a[1]))
            assert offset > 0 and offset**2 >= r2 * dot(n, n)
            sections.append(1)
        u = v
    assert u == 0 and sections == sorted(sections) and set(sections) == {0, 1, 2}
    return points, h2


def axes_for(poly, shape_pairs):
    """Closed outward-oriented radial cover, checked using integer normals."""
    build = {"Dp": polyhedra.build_dp_exact, "D46": polyhedra.build_d46_exact}[poly]
    axes, pts, triangles = build(dps=40)

    def grid(p):
        return tuple(round(float(c) * (D - 20)) for c in p)

    dirs = [grid(p) for p in axes]
    points = [grid(p) for p in pts]
    assert len(dirs) == {"Dp": 83, "D46": 46}[poly]
    assert len(set(points)) == len(points) == 2*len(dirs)
    assert set(points) == set(dirs) | {tuple(-v for v in d) for d in dirs}
    assert all(0 < dot(d, d) <= D**2 for d in dirs)
    assert triangles and not boundary(triangles)
    assert {i for tri in triangles for i in tri} == set(range(len(points)))
    for tri in triangles:
        a, b, c = (points[i] for i in tri)
        x, y, z = sub(b, a)
        u, v, w = sub(c, a)
        n = y*w - z*v, z*u - x*w, x*v - y*u
        offset = dot(a, n)
        assert offset > 0
        for ax, bz in shape_pairs:
            assert ax**2 * (n[0]**2 + n[1]**2) + bz**2 * n[2]**2 < offset**2
    return np.array(dirs, dtype=object)


def positive4(row, shift):
    """Strict Schur pivots of a Hermitian 4x4 matrix minus shift*I.

    Layout: four diagonals, six upper real parts, six upper imaginary
    parts. Unlike the .npz HS layout, these are the actual entries.
    Each Schur complement is multiplied by its positive pivot.
    """
    a,b,c,d,u,v,w,x,y,z,U,V,W,X,Y,Z = row
    a, b, c, d = a-shift, b-shift, c-shift, d-shift
    assert a > 0
    b, c, d = a*b-u*u-U*U, a*c-v*v-V*V, a*d-w*w-W*W
    x, X = a*x-u*v-U*V, a*X-u*V+U*v
    y, Y = a*y-u*w-U*W, a*Y-u*W+U*w
    z, Z = a*z-v*w-V*W, a*Z-v*W+V*w
    assert b > 0
    c, d = b*c-x*x-X*X, b*d-y*y-Y*Y
    z, Z = b*z-x*y-X*Y, b*Z-x*Y+X*y
    assert c > 0 and c*d > z*z+Z*Z


def pack(r, i):
    """Hermitian integer matrices in real, imaginary parts to 16 entries."""
    assert np.array_equal(r, r.T) and np.array_equal(i, -i.T)
    return np.concatenate([r.diagonal(), r[TRIU], i[TRIU]])


def norm2(row):
    return sum(x*x for x in row[:4]) + 2*sum(x*x for x in row[4:])


def grid_weights(data):
    """Choose exact rational matrices close to the proposed HS vectors."""
    vals = np.asarray(data, dtype=np.float64).reshape(-1, 16).copy()
    assert np.isfinite(vals).all() and np.max(np.abs(vals)) <= 1
    vals[:, 4:] /= np.sqrt(2.)
    return np.rint(vals*D).astype(np.int64)


def rotation(proposal):
    """The returned integer matrix divided by sqrt(norm) is exactly unitary."""
    assert proposal.shape == (2, 2) and np.isfinite(proposal).all()
    # Global phase is immaterial. Select two approximate SU(2) parameters.
    a, b = proposal[:, 0] * np.exp(-.5j*np.angle(np.linalg.det(proposal)))
    x, y, u, v = (round(float(t)*D) for t in (a.real, a.imag, b.real, b.imag))
    norm = x*x + y*y + u*u + v*v
    assert norm > 0
    unit = np.eye(4, dtype=object)
    return (np.kron(np.array([[x, -u], [u, x]], dtype=object), unit),
            np.kron(np.array([[y, v], [v, -y]], dtype=object), unit), norm)


def target(sl, xy, h2, rot, s):
    """Pauli blocks of the normalized aligned target with sqrt(3) set to s/D.

    Return integer numerators and a common positive denominator. All affine
    dependence on sqrt(3) is confined to the off-diagonal entries of C.
    """
    # The blocks of 320*rho are A, C/D, C.T/D, B. See rho95_exact.py.
    A = np.diag(np.array([21, 21, 59, 59], dtype=object))
    B = np.diag(np.array([59, 59, 21, 21], dtype=object))
    C = np.array([[0, 0, 0, 19*D], [-19*s, 0, 0, 0],
                  [0, -19*D, 0, 0], [0, 0, -19*s, 0]], dtype=object)
    x, y = xy
    den = 3 * D**2 * 320
    # z = (x - i y)/D. h2 is in units of D^-2.
    r00 = 3*D**2*A + (3*(x*x + y*y)-h2)*B + 3*x*(C.T + C)
    i00 = 3*y*(C - C.T)
    if sl["kind"] == "asym":
        r = lo = dec(sl["mu"])
        mult = D**2 + dec(sl["ec"])**2
        r00 = (r00 - 3*r*r*B)*D**2
        i00 = i00*D**2
        den *= mult
    else:
        r, lo = dec(sl["r_hi"]), dec(sl["r_lo"])
        mult = 1
    positive4(pack(r00, i00), 34*den//1000)
    assert 34*den % 1000 == 0
    r01 = 3*r*mult*(C + x*B)
    i01 = -3*r*mult*y*B
    r11 = 3*r*lo*mult*B
    real = np.block([[r00, r01], [r01.T, r11]])
    imag = np.block([[i00, i01], [-i01.T, np.zeros_like(i00)]])
    tr = np.trace(real)
    assert tr > 0

    ur, ui, norm = rot
    tmp_r = real @ ur - imag @ ui
    tmp_i = real @ ui + imag @ ur
    re = ur.T @ tmp_r + ui.T @ tmp_i
    im = ur.T @ tmp_i - ui.T @ tmp_r
    assert sum(re.diagonal()) == tr*norm
    b00, b11 = pack(re[:4,:4], im[:4,:4]), pack(re[4:,4:], im[4:,4:])
    bx = pack(re[:4,4:] + re[4:,:4], im[:4,4:] + im[4:,:4])
    by = pack(im[4:,:4] - im[:4,4:], re[:4,4:] - re[4:,:4])
    return np.stack([b00+b11, bx, by, b00-b11]), tr*norm


def check_vertex(sl, xy, h2, dirs, data, v):
    """Exact positivity and two rational upper bounds on the residuals."""
    bits = data[f"S_{v}"]
    m = len(dirs)
    k = len(bits)
    assert 1 <= k <= 1024 and bits.shape == (k, (m+7)//8) and bits.dtype == np.uint8
    signs = 2*np.unpackbits(bits, axis=1)[:, :m].astype(np.int64) - 1
    sig = grid_weights(data[f"sig_{v}"])
    r0, r1 = grid_weights(np.stack([data[f"R0_{v}"], data[f"R1_{v}"]])).tolist()
    chi = np.array(grid_weights(data[f"chi_{v}"]).tolist(), dtype=object)
    assert sig.shape == (k, 16) and chi.shape == (3, 16)
    for row in sig.tolist() + [r0, r1]:
        positive4(row, 4*10**7)  # 4e-8 * D
    r0, r1 = np.array(r0, dtype=object), np.array(r1, dtype=object)
    da, d1 = [round(float(t)*D) for t in data[f"d_{v}"]]
    assert da in (4*10**10, 8*10**10, 2*10**11) and d1 == 2*10**9

    # The only fixed-width sums contain at most k terms of magnitude <= D.
    # All further operations are Python integer operations.
    assert np.max(np.abs(sig)) <= D and k*D < 2**63
    mb = np.array(sig.sum(axis=0).tolist(), dtype=object)
    moment = np.array((signs.T @ sig).tolist(), dtype=object)
    residual = D*moment - dirs @ chi
    e_bound = sum(isqrt(norm2(row)) + 1 for row in residual)
    assert 4*e_bound < da*D, f"moment bound failed on vertex {v}"

    eta, p = dec(sl["eta_p"]), dec(sl["p_xi"])
    ax, bz = dec(sl["axy"]), dec(sl["bz"])
    bias = (D-eta)*p
    # Four Pauli blocks including both absorption reserves, over 4*D^3.
    fit = np.stack([
        D**2 * (4*(mb + r0 + r1) + (da+d1)*I4),
        4*eta*ax*chi[0],
        4*eta*ax*chi[1],
        4*(bias*mb + eta*bz*chi[2] + D**2*(r0-r1)) + da*bias*I4,
    ])
    rot = rotation(data[f"U_{v}"])
    root = isqrt(3*D**2)
    bound = 0
    denominator = None
    for s in (root, root+1):
        exact, n = target(sl, xy, h2, rot, s)
        assert denominator is None or n == denominator
        denominator = n
        errs = (4*D**3)*exact - n*fit
        # For a Pauli expansion with factor 1/2 the squared Frobenius
        # norm is half the sum over the four squared block norms.
        sq = sum(norm2(row) for row in errs)
        bound = max(bound, isqrt((D**2 * sq)//(2*(4*D**3*n)**2)) + 1)
    assert 8*bound < d1, f"matrix bound failed on vertex {v}"
    return k, e_bound, da*D//4 - e_bound, bound, d1//8 - bound


def summary(rows):
    k, e, se, m, sm = zip(*rows)
    return (f"V={len(rows)} K_max={max(k)} E_upper={max(e)/D**2:.9e} "
            f"E_slack={min(se)/D**2:.9e} M_upper={max(m)/D:.9e} M_slack={min(sm)/D:.9e}")


def run(root=HERE, verbose=True):
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    schedule = json.loads((root / "schedule.json").read_text())
    inventory(root, schedule)
    directions = {}
    for name in ("Dp", "D46"):
        shapes = {(dec(sl["axy"]), dec(sl["bz"])) for sl in schedule if sl["poly"] == name}
        directions[name] = axes_for(name, shapes)
        print(f"[OK] {name} integer radial cover, {len(shapes)} spheroids", flush=True)
    all_rows, subset = [], []
    for sl in schedule:
        i = sl["idx"]
        coords, h2 = mesh(sl)
        dirs = directions[sl["poly"]]
        with np.load(root/f"slice_{i:02d}.npz", allow_pickle=False) as data:
            assert int(data["V"]) == len(coords) and int(data["m"]) == len(dirs)
            rows = [check_vertex(sl, xy, h2[v], dirs, data, v) for v, xy in enumerate(coords)]
        all_rows.extend(rows)
        if i in RESTORED:
            subset.extend(rows)
        if verbose:
            print(f"  slice {i:02d} [{sl['r_lo']},{sl['r_hi']}] {summary(rows)}", flush=True)
    assert len(all_rows) == 1044 and len(subset) == 180
    print("[OK] exact bounds on restored vertices:", summary(subset))
    print("[OK] exact bounds on all vertices:     ", summary(all_rows))
    print("[OK] A0 > 0.034 I and all hidden/boundary matrices > 4e-8 I")
    return all_rows


if __name__ == "__main__":
    run()
