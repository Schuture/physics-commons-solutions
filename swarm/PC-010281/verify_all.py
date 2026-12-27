#!/usr/bin/env python3
"""
Standalone exact-arithmetic verifier for PC-010281:
  1. Verifies exact rational zero-marginal ellipsoid LHV certificates (certs/P1..P6.json.gz):
       - Every v_i in Q^3 satisfies ||v_i||_2^2 == 1 exactly.
       - The triangulated boundary of P = conv(+/- V) is a closed, connected, origin-enclosing,
         outward-supporting polytope (every directed edge paired once with its reverse, h_f > 0,
         all +/- v_k satisfy n_f . (+/- v_k) <= h_f, and ray (1, 1/7, 1/13) pierces exactly 1 triangle).
       - Exact ellipsoidal inclusion: n_{f,1}^2 * a1^2 + (n_{f,2}^2 + n_{f,3}^2) * a2^2 <= h_f^2.
       - Exact DIB+23 Lemma 1 residual bound over exact Python integers:
         (p_nu)^2 * sum_{i,j} (P_{ij} - X_{ij})^2 <= (q_nu - p_nu)^2,  sum w_lam <= W_denom.
  2. Checks the six exact box endpoints and rational upper Riemann bounds for
     the chords covering the XY region up to s_1 = 9785611521837/10^13.
     The proof uses the published Werner model of arXiv:1609.06114. We
     bound its visibility from below by 0.6828, and also check the geometry
     for the alternative starting coordinate 0.6874.
  3. Checks the three-qubit symmetric extension and the reduced two-qubit
     violation of I_{3322} (local bound zero, CHSH <= 2, I_{3322} > 0.016).
  4. Spot-checks the periodic-ring Jordan-Wigner XY bound and the 3-site open-chain
     Heisenberg bound (-4 <= H_3 <= +2) by floating-point diagonalization (illustrative only).
"""

import gzip
import json
import math
import os
from fractions import Fraction
from functools import lru_cache

if not __debug__:
    raise SystemExit("Assertions are required. Run without -O and without PYTHONOPTIMIZE.")

HERE = os.path.dirname(os.path.abspath(__file__))

# (nu*a1_sq*t1, nu*a2_sq*t2) in units of 10^-13. These exact endpoints
# pin the advertised boxes independently of the vertex and atom lists.
BOXES = {
    "P1": (7384664009428, 5593055717834),
    "P2": (8162799921000, 4770481222878),
    "P3": (8932582623393, 3638541279780),
    "P4": (9446177713320, 2565212559984),
    "P5": (9644505746400, 1972435106760),
    "P6": (9785611521837, 1474401923750),
}


def cross(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def ray_hits_triangle(ray, u0, u1, u2):
    """Exact Moller-Trumbore check for ray t * d (t > 0) hitting closed triangle (u0, u1, u2)."""
    e1 = sub(u1, u0)
    e2 = sub(u2, u0)
    h = cross(ray, e2)
    det = dot(e1, h)
    if det == 0:
        return False
    inv_det = Fraction(1, 1) / det
    s = (-u0[0], -u0[1], -u0[2])
    u = dot(s, h) * inv_det
    if u < 0 or u > 1:
        return False
    q = cross(s, e1)
    v = dot(ray, q) * inv_det
    if v < 0 or u + v > 1:
        return False
    t = dot(e2, q) * inv_det
    if t <= 0:
        return False
    assert u != 0 and v != 0 and u + v != 1, "Ray hit triangle boundary (choose generic ray)"
    return True


def verify_polytope_and_ellipsoid(V, simplices, a1_sq, a2_sq):
    """Exact Fraction verification that E(a1, a2, a2) subset conv(+/- V)."""
    # 1. Exact unit sphere check
    for i, v in enumerate(V):
        assert dot(v, v) == 1, f"Vertex {i} not on unit sphere: {dot(v, v)}"
    verts = V + [(-v[0], -v[1], -v[2]) for v in V]
    n_verts = len(verts)
    # Check all 2m vertices distinct
    assert len(set(verts)) == n_verts, "Duplicate vertices in +/- V"

    # Clear each vertex's denominator once for the face support tests.
    homogeneous = []
    for v in verts:
        d = math.lcm(*(x.denominator for x in v))
        homogeneous.append((tuple(int(x * d) for x in v), d))

    # 2. Orient each triangle outward, check support, and pair the edges.
    directed_edges = {}
    adj = {i: set() for i in range(n_verts)}
    faces = []
    used_verts = set()
    assert simplices, "Empty list of faces"
    for simp in simplices:
        assert len(simp) == 3 and all(type(i) is int and 0 <= i < n_verts for i in simp)
        i0, i1, i2 = simp
        u0, u1, u2 = verts[i0], verts[i1], verts[i2]
        nf = cross(sub(u1, u0), sub(u2, u0))
        assert nf != (0, 0, 0), "Degenerate triangle"
        hf = dot(nf, u0)
        assert hf != 0, "Face passes through origin"
        if hf < 0:
            i1, i2 = i2, i1
            u1, u2 = u2, u1
            nf = (-nf[0], -nf[1], -nf[2])
            hf = -hf
        # Support check against ALL 2m vertices
        scale = math.lcm(hf.denominator, *(x.denominator for x in nf))
        n = tuple(int(x * scale) for x in nf)
        h = int(hf * scale)
        for k, (vk, d) in enumerate(homogeneous):
            assert dot(n, vk) <= h * d, f"Vertex {k} violates face {simp}"
        # Ellipsoidal inclusion check: n1^2 * a1^2 + (n2^2 + n3^2) * a2^2 <= hf^2
        lhs = nf[0] * nf[0] * a1_sq + (nf[1] * nf[1] + nf[2] * nf[2]) * a2_sq
        rhs = hf * hf
        assert lhs <= rhs, f"Ellipsoid escapes face {simp}: {float(lhs)} > {float(rhs)}"
        # Directed edges
        for ea, eb in ((i0, i1), (i1, i2), (i2, i0)):
            assert (ea, eb) not in directed_edges, f"Duplicate directed edge {(ea, eb)}"
            directed_edges[(ea, eb)] = True
            adj[ea].add(eb)
            adj[eb].add(ea)
        used_verts.update((i0, i1, i2))
        faces.append((u0, u1, u2))

    # Every directed edge must have its exact reverse
    for ea, eb in directed_edges:
        assert (eb, ea) in directed_edges, f"Unpaired edge {(ea, eb)}"

    assert len(used_verts) == n_verts, "Some vertices are missing from the surface"
    assert n_verts - len(directed_edges) // 2 + len(faces) == 2, "Euler characteristic"
    # Connectedness check
    start = next(iter(used_verts))
    seen = {start}
    stack = [start]
    while stack:
        cur = stack.pop()
        for nxt in adj[cur]:
            if nxt not in seen:
                seen.add(nxt)
                stack.append(nxt)
    assert seen == used_verts, "Boundary surface not connected"

    # Two auxiliary ray checks. Lemma 2.3 gives the covering argument.
    ray = (Fraction(1), Fraction(1, 7), Fraction(1, 13))
    hits = sum(1 for (u0, u1, u2) in faces if ray_hits_triangle(ray, u0, u1, u2))
    assert hits == 1, f"Ray hit {hits} triangles (expected 1)"
    ray2 = (-Fraction(1, 3), Fraction(1), -Fraction(1, 11))
    hits2 = sum(1 for (u0, u1, u2) in faces if ray_hits_triangle(ray2, u0, u1, u2))
    assert hits2 == 1, f"Ray2 hit {hits2} triangles (expected 1)"

    return len(faces), len(used_verts)


def verify_cert_file(path, expected_name=None):
    with gzip.open(path, "rt", encoding="utf-8") as gf:
        obj = json.load(gf)
    name = obj["name"]
    if expected_name is not None:
        assert name == expected_name, f"{path} contains {name}, expected {expected_name}"
    m = obj["m"]
    assert type(m) is int and m > 0
    # The file format stores rational coordinates and parameters as strings.
    assert all(isinstance(s, str) for tri in obj["V"] for s in tri)
    assert all(isinstance(obj[k], str) for k in ("a1_sq", "a2_sq", "t1", "t2", "nu"))
    V = [tuple(Fraction(s) for s in p) for p in obj["V"]]
    assert len(V) == m and all(len(v) == 3 for v in V)
    simplices = obj["simplices"]
    a1_sq = Fraction(obj["a1_sq"])
    a2_sq = Fraction(obj["a2_sq"])
    t1 = Fraction(obj["t1"])
    t2 = Fraction(obj["t2"])
    nu = Fraction(obj["nu"])
    W_denom = obj["W_denom"]
    assert type(W_denom) is int and W_denom > 0
    atoms = obj["atoms"]
    assert atoms, "Empty atom list"
    assert a1_sq > 0 and a2_sq > 0 and t1 > 0 and t2 > 0
    assert Fraction(0) < nu < Fraction(1)

    n_faces, n_used = verify_polytope_and_ellipsoid(V, simplices, a1_sq, a2_sq)

    # Exact integer verification of (nu/(1-nu))^2 * ||P - X||_F^2 <= 1
    w_sum = 0
    # Compute common denominator L_v for all V coordinates
    L_v = 1
    for p in V:
        for c in p:
            L_v = math.lcm(L_v, c.denominator)
    V_int = [[int(c * L_v) for c in p] for p in V]
    L_t = math.lcm(t1.denominator, t2.denominator)
    t1_int = int(t1 * L_t)
    t2_int = int(t2 * L_t)
    # P_int[i][j] = P[i][j] * (L_v^2 * L_t)
    P_scale = L_v * L_v * L_t
    P_int = [[0] * m for _ in range(m)]
    for i in range(m):
        vi0, vi1, vi2 = V_int[i]
        for j in range(m):
            vj0, vj1, vj2 = V_int[j]
            P_int[i][j] = -(t1_int * vi0 * vj0 + t2_int * (vi1 * vj1 + vi2 * vj2))

    # For each i, accumulate weights with a_i b_j = +1 in base 2**bits,
    # one digit per j. Every partial digit is between 0 and sum(w) <= W_denom
    # so no carry can occur. Python integers have arbitrary precision.
    bits = W_denom.bit_length()
    places = [1 << (bits * j) for j in range(m)]
    ones = sum(places)
    packed = [0] * m
    for w, a_hex, b_hex in atoms:
        assert type(w) is int and w > 0
        w_sum += w
        assert w_sum <= W_denom, f"Weight sum {w_sum} > {W_denom}"
        am = int(a_hex, 16)
        bm = int(b_hex, 16)
        assert 0 <= am < (1 << m) and 0 <= bm < (1 << m)
        positive = sum(place for j, place in enumerate(places) if (bm >> j) & 1)
        plus = w * positive
        minus = w * (ones - positive)
        for i in range(m):
            packed[i] += plus if (am >> i) & 1 else minus

    # Subtract the mass of the negative outcomes from that of the positive ones.
    mask = (1 << bits) - 1
    X_int = [[2 * ((row >> (bits * j)) & mask) - w_sum for j in range(m)] for row in packed]

    # Common scale S = P_scale * W_denom
    sum_sq_int = 0
    for i in range(m):
        pi = P_int[i]
        xi = X_int[i]
        for j in range(m):
            d = pi[j] * W_denom - xi[j] * P_scale
            sum_sq_int += d * d
    S = P_scale * W_denom
    p_nu = nu.numerator
    q_nu = nu.denominator
    # Need: p_nu^2 * sum_sq_int <= (q_nu - p_nu)^2 * S^2
    lhs = p_nu * p_nu * sum_sq_int
    rhs = (q_nu - p_nu) * (q_nu - p_nu) * S * S
    assert lhs <= rhs, f"{name}: residual ball check failed!"
    # Conversion to float is for display only, after the integer inequality.
    dist_est = math.sqrt(sum_sq_int / (S * S))
    s1_c = nu * a1_sq * t1
    s2_c = nu * a2_sq * t2
    assert (s1_c * 10**13, s2_c * 10**13) == BOXES[name], f"{name}: box changed"
    print(
        f"  [PASS] {name}: bytes={os.path.getsize(path)}, m={m}, faces={n_faces}, used_verts={n_used}, atoms={len(atoms)}, "
        f"w_sum={w_sum}, W_denom={W_denom}, dist={dist_est:.9f}, C={lhs / rhs:.9f}, "
        f"nu={float(nu):.5f}, "
        f"certified=({float(s1_c):.13f}, {float(s2_c):.13f})"
    )
    return name, s1_c, s2_c


def verify_pi_bounds():
    """Machin's identity and alternating bounds, all in rational arithmetic."""

    def atan_bounds(n):
        # Sum through the negative term j=7 and then through the positive term j=8.
        lo = sum(Fraction((-1) ** j, (2 * j + 1) * n ** (2 * j + 1)) for j in range(8))
        return lo, lo + Fraction(1, 17 * n**17)

    a_lo, a_hi = atan_bounds(5)
    b_lo, b_hi = atan_bounds(239)
    assert Fraction("3.1415926") < 16 * a_lo - 4 * b_hi
    assert 16 * a_hi - 4 * b_lo < Fraction("3.1416")
    print("  [PASS] 3.1415926 < pi < 3.1416 (Machin bounds).")


@lru_cache(maxsize=2500)
def cos_upper_bound(x: Fraction, terms=10) -> Fraction:
    """Rigorous rational upper bound on cos(x) for x in [0, pi]."""
    # Alternating Taylor series with decreasing terms for x <= pi: take even partial sum ending at +x^(4k)/(4k)!
    # Only the omitted tail must decrease. Its first term is negative.
    assert Fraction(0) <= x <= Fraction(315, 100)
    s = Fraction(0)
    term = Fraction(1)
    x2 = x * x
    # Stop at j = 2*terms so the last included term is positive.
    for n in range(2 * terms + 1):
        if n == 0:
            term = Fraction(1)
        else:
            term = -term * x2 / Fraction((2 * n - 1) * (2 * n))
        s += term
    # Verify monotonicity of |term| after 2*terms
    next_ratio = x2 / Fraction((4 * terms + 1) * (4 * terms + 2))
    assert next_ratio < 1
    return s


def ceil_sqrt_rat(u: Fraction, digits=10**10) -> Fraction:
    """Exact rational q >= sqrt(u) for u >= 0."""
    assert u >= 0
    if u == 0:
        return Fraction(0)
    # Find integer k such that (k / digits)^2 >= u <=> k^2 >= u * digits^2
    val = u * digits * digits
    target = (val.numerator + val.denominator - 1) // val.denominator
    k = math.isqrt(target)
    while k * k < target:
        k += 1
    return Fraction(k, digits)


@lru_cache(maxsize=16)
def exact_xy_upper_bound(c1: Fraction, c2: Fraction, N=400) -> Fraction:
    """
    Rigorous rational upper bound on (1/pi) * int_0^pi sqrt(c1^2+c2^2 + 2 c1 c2 cos(2k)) dk
    = (2/pi) * int_0^{pi/2} sqrt(c1^2+c2^2 + 2 c1 c2 cos(2k)) dk.
    Since cos(2k) is strictly decreasing on [0, pi/2], bounding k_r = r * pi_lo / (2N) <= r*pi/(2N)
    and upper-bounding cos(2 k_r) = cos(r * pi_lo / N) gives an upper bound.
    """
    assert c1 > 0 and c2 > 0
    pi_lo = Fraction(31415926, 10000000)  # < pi
    base = c1 * c1 + c2 * c2
    two_c = 2 * c1 * c2
    total = Fraction(0)
    for r in range(N):
        ang_lo = Fraction(r, N) * pi_lo
        u_hi = min(Fraction(1), cos_upper_bound(ang_lo, terms=8))
        rad_hi = base + two_c * u_hi
        assert rad_hi >= 0
        total += ceil_sqrt_rat(rad_hi, digits=10**8)
    return total / Fraction(N)


def verify_xy_chords(certified, v0_frac, label):
    """Test each supporting inequality needed for the polygonal cover in Theorem 3."""
    print(f"\n=== Exact rational XY-envelope check ({label}, v0={float(v0_frac):.4f}) ===")
    two_over_pi_hi = Fraction(2, 1) / Fraction("3.1415926")
    assert two_over_pi_hi < Fraction("0.636620") < v0_frac
    print(f"  [PASS] s2 <= 2/pi < 0.636620 < v0 = {float(v0_frac):.6f}")

    # Q lies on the right edge of the anchor box.
    assert Fraction(62, 100) <= v0_frac
    pts = [("Q", v0_frac, Fraction(62, 100))] + certified
    for i in range(len(pts) - 1):
        nA, xA, yA = pts[i]
        nB, xB, yB = pts[i + 1]
        assert xA < xB and yA > yB
        c1 = yA - yB
        c2 = xB - xA
        b = c1 * xA + c2 * yA
        N = 300
        e_ub = exact_xy_upper_bound(c1, c2, N=N)
        if e_ub > b:
            N = 2400
            e_ub = exact_xy_upper_bound(c1, c2, N=N)
        margin = b - e_ub
        assert margin > 0, f"Chord {nA}->{nB} did not clear exact XY upper bound!"
        assert margin > Fraction("0.000002263"), "Section 3.3 margin not reached"
        print(
            f"  [PASS] {nA}->{nB}: N={N}, upper={float(e_ub):.12f}, "
            f"b={float(b):.12f}, margin={float(margin):+.12f}"
        )
    print(f"  [PASS] Chords cover the XY region through s1 = {pts[-1][1]}.")


def verify_2ext_i3322():
    """Check the extension and its two-qubit reduction in Section 4."""
    print("\n=== Exact rational 2-extendible I_{3322} violation check ===")
    path = os.path.join(HERE, "witness_2ext_i3322.json")
    with open(path) as f:
        w = json.load(f)
    # 1. Verify exact local bound of I3322 over all 64 deterministic strategies!
    # 4 * I3322 = -4 + A1 + A2 - B1 - B2 + A1(B1+B2+B3) + A2(B1+B2-B3) + A3(B1-B2) <= 0
    hA = [Fraction(1, 4), Fraction(1, 4), Fraction(0)]
    hB = [Fraction(-1, 4), Fraction(-1, 4), Fraction(0)]
    J = [
        [Fraction(1, 4), Fraction(1, 4), Fraction(1, 4)],
        [Fraction(1, 4), Fraction(1, 4), Fraction(-1, 4)],
        [Fraction(1, 4), Fraction(-1, 4), Fraction(0)],
    ]
    const = Fraction(-1)
    lmax = max(
        const
        + sum(hA[i] * a[i] for i in range(3))
        + sum(hB[j] * b[j] for j in range(3))
        + sum(J[i][j] * a[i] * b[j] for i in range(3) for j in range(3))
        for a in [(x, y, z) for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]
        for b in [(x, y, z) for x in (-1, 1) for y in (-1, 1) for z in (-1, 1)]
    )
    assert lmax == 0, f"I3322 local max = {lmax} != 0"
    print("  [PASS] Exact enumeration of all 64 deterministic strategies confirms I_{3322} <= 0.")

    # 2. Build real rational pure state |psi_{A B1 B2}> in C^2 x Sym^2(C^2):
    # |psi> = sum_{a in {0,1}} (c[a,0]|a00> + c[a,1]*(|a01>+|a10>)/sqrt(2) + c[a,2]|a11>)
    # To avoid sqrt(2), parameterize directly by T[a, b1, b2] with T[a,0,1] == T[a,1,0] exact rationals!
    T3 = [[[Fraction(x) for x in row] for row in mat] for mat in w["T3"]]
    for a in range(2):
        assert T3[a][0][1] == T3[a][1][0], "Not B1<->B2 symmetric!"
    norm2 = sum(T3[a][b1][b2] ** 2 for a in range(2) for b1 in range(2) for b2 in range(2))
    assert norm2 > 0
    # Compute rho_{AB1} = (1/norm2) * sum_{b2} T3[a,b1,b2] T3[a',b1',b2]
    rho = [[Fraction(0)] * 4 for _ in range(4)]
    for a in range(2):
        for b1 in range(2):
            for ap in range(2):
                for b1p in range(2):
                    val = sum(T3[a][b1][b2] * T3[ap][b1p][b2] for b2 in range(2))
                    rho[2 * a + b1][2 * ap + b1p] = val / norm2
    # Check trace == 1 and symmetry
    assert sum(rho[i][i] for i in range(4)) == 1
    for i in range(4):
        for j in range(4):
            assert rho[i][j] == rho[j][i]
    # Check rho_{AB2} == rho_{AB1} explicitly!
    for a in range(2):
        for b2 in range(2):
            for ap in range(2):
                for b2p in range(2):
                    val2 = sum(T3[a][b1][b2] * T3[ap][b1][b2p] for b1 in range(2)) / norm2
                    assert val2 == rho[2 * a + b2][2 * ap + b2p]

    # Operators with a single Y have zero expectation on this real symmetric
    # density matrix. Include Y tensor Y explicitly.
    X = [[0, 1], [1, 0]]
    Z = [[1, 0], [0, -1]]
    I2 = [[1, 0], [0, 1]]
    YY = [[0, 0, 0, -1], [0, 0, 1, 0], [0, 1, 0, 0], [-1, 0, 0, 0]]

    def kron(A, B):
        return [[A[i // 2][j // 2] * B[i % 2][j % 2] for j in range(4)] for i in range(4)]

    def tr_prod(operator):
        return sum(operator[i][j] * rho[j][i] for i in range(4) for j in range(4))

    rA = [tr_prod(kron(X, I2)), Fraction(0), tr_prod(kron(Z, I2))]
    rB = [tr_prod(kron(I2, X)), Fraction(0), tr_prod(kron(I2, Z))]
    T = [
        [tr_prod(kron(X, X)), Fraction(0), tr_prod(kron(X, Z))],
        [Fraction(0), tr_prod(YY), Fraction(0)],
        [tr_prod(kron(Z, X)), Fraction(0), tr_prod(kron(Z, Z))],
    ]

    # Verify unit vectors in xz-plane (exact Pythagorean rationals)
    a_vecs = [[Fraction(s) for s in v] for v in w["a_vecs"]]
    b_vecs = [[Fraction(s) for s in v] for v in w["b_vecs"]]
    assert len(a_vecs) == len(b_vecs) == 3
    for v in a_vecs + b_vecs:
        assert len(v) == 3 and v[1] == 0
        assert dot(v, v) == 1, f"Non-unit vector {v}"

    val = (
        const
        + sum(hA[i] * dot(a_vecs[i], rA) for i in range(3))
        + sum(hB[j] * dot(b_vecs[j], rB) for j in range(3))
        + sum(
            J[i][j] * sum(a_vecs[i][k] * T[k][q] * b_vecs[j][q] for k in range(3) for q in range(3))
            for i in range(3)
            for j in range(3)
        )
    )
    assert val > Fraction(16, 1000), f"Expected I3322 > 0.016, got {float(val)}"
    assert dot(rA, rA) != dot(rB, rB), "Unequal single-site marginals required here"
    nA = math.sqrt(float(dot(rA, rA)))
    nB = math.sqrt(float(dot(rB, rB)))
    # Exact Fraction proof that CHSH <= 2:
    # T is block-diagonal: M = [[Txx, Txz], [Tzx, Tzz]] and Tyy.
    # Need sum of largest two singular values squared <= 1, i.e.:
    #   (1) tr(M^T M) <= 1, and (2) lambda_max(M^T M) <= 1 - Tyy^2,
    # where (2) holds iff B = (1 - Tyy^2) I_2 - M^T M is PSD (tr(B) >= 0 and det(B) >= 0).
    a00 = T[0][0] * T[0][0] + T[2][0] * T[2][0]
    a01 = T[0][0] * T[0][2] + T[2][0] * T[2][2]
    a11 = T[0][2] * T[0][2] + T[2][2] * T[2][2]
    assert a00 + a11 <= 1, "CHSH > 2 from xz block"
    cap = Fraction(1) - T[1][1] * T[1][1]
    b00 = cap - a00
    b11 = cap - a11
    assert b00 + b11 >= 0 and b00 * b11 - a01 * a01 >= 0, "CHSH > 2 from xz+yy"
    print(
        f"  [PASS] 2-ext state: I_{{3322}} ~= {float(val):+.10f} (> 0.016), ||rA||={nA:.5f}, ||rB||={nB:.5f}, exact CHSH <= 2."
    )


def verify_spin_chain_identities():
    """Floating-point diagnostics, independent of the rational proofs."""
    for var in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[var] = "1"
    try:
        import numpy as np
    except ImportError as exc:
        raise SystemExit(
            "NumPy is required for the numerical spot-checks. See requirements.txt."
        ) from exc

    print("\n=== Numerical diagonalization spot-checks only (tolerance 1e-10) ===")
    X = np.array([[0, 1], [1, 0]], dtype=float)
    Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
    Z = np.array([[1, 0], [0, -1]], dtype=float)
    I2 = np.eye(2, dtype=complex)

    def bond_op(L, i, j, opA, opB):
        mats = [I2] * L
        mats[i] = opA
        mats[j] = opB
        M = mats[0]
        for k in range(1, L):
            M = np.kron(M, mats[k])
        return M

    # 1. Isotropic open-chain XY: E_0(L) agrees with -2 sum_{k=1}^L |cos(pi*k/(L+1))|
    for L in range(2, 8):
        H = sum(bond_op(L, i, i + 1, X, X) + bond_op(L, i, i + 1, Y, Y) for i in range(L - 1))
        e_ed = float(np.min(np.linalg.eigvalsh(H.real)))
        e_jw = -2.0 * sum(abs(math.cos(math.pi * k / (L + 1))) for k in range(1, L + 1))
        assert abs(e_ed - e_jw) < 1e-10, f"L={L}: ED={e_ed}, JW={e_jw}"
    print("  [PASS] Open-chain XY E_0(L) agrees with -2 sum_{k=1}^L |cos(pi k/(L+1))| for L=2..7.")

    # 2. Anisotropic periodic ring. Compare both parity grids with the spin Hamiltonian.
    for L in (4, 6, 8):
        for c1, c2 in [(1.0, 0.0), (1.0, 0.35), (1.0, 0.7), (1.0, 1.0)]:
            H = -sum(
                c1 * bond_op(L, i, (i + 1) % L, X, X) + c2 * bond_op(L, i, (i + 1) % L, Y, Y)
                for i in range(L)
            )
            e_ed = float(np.min(np.linalg.eigvalsh(H.real)))
            ep = -sum(
                math.sqrt(c1**2 + c2**2 + 2 * c1 * c2 * math.cos(2 * (2 * n + 1) * math.pi / L))
                for n in range(L)
            )
            em = -sum(
                math.sqrt(c1**2 + c2**2 + 2 * c1 * c2 * math.cos(2 * (2 * n) * math.pi / L))
                for n in range(L)
            )
            assert abs(e_ed - min(ep, em)) < 1e-10
    print("  [PASS] Anisotropic periodic-ring XY parity-sector formula for L=4,6,8.")

    # 3. 3-site open-chain Heisenberg bound: -4 <= sigma_1.sigma_2 + sigma_2.sigma_3 <= +2
    H3 = sum(
        bond_op(3, i, i + 1, X, X) + bond_op(3, i, i + 1, Y, Y) + bond_op(3, i, i + 1, Z, Z)
        for i in range(2)
    )
    ev3 = np.linalg.eigvalsh(H3.real)
    assert abs(float(ev3[0]) + 4.0) < 1e-10 and abs(float(ev3[-1]) - 2.0) < 1e-10
    print(
        "  [PASS] 3-site open Heisenberg chain: eigvals in [-4, +2] (per-bond >= -2, so v <= 2/3 < 0.6828 < 0.6874)."
    )


def verify_hqvb_v1_lower_bound(target: Fraction):
    """Exact Fraction proof that v_1 = (999*689/10^6) * cos^4(pi/50) > target."""
    # Since cos(x) >= 1 - x^2/2 for all real x, and pi < 31416/10000:
    pi_hi = Fraction(31416, 10000)
    x_hi = pi_hi / Fraction(50)
    c_lo = Fraction(1) - x_hi * x_hi / Fraction(2)
    assert c_lo > 0
    v1_lo = Fraction(999 * 689, 10**6) * (c_lo**4)
    assert v1_lo > Fraction("0.682892359") > target, f"v1_lo={float(v1_lo)} <= {float(target)}"
    print(
        f"  [PASS] Exact Fraction bound: v_1 = (999*689/10^6)*cos^4(pi/50) >= {float(v1_lo):.9f} > {float(target):.4f}."
    )


def main():
    print("=== Verifying exact rational LHV certificates ===")
    certified = []
    total_bytes = 0
    paths = {k: os.path.join(HERE, "certs", f"{k}.json.gz") for k in BOXES}
    missing = [os.path.basename(path) for path in paths.values() if not os.path.isfile(path)]
    if missing:
        raise SystemExit(f"Missing from certs/: {', '.join(missing)}. See solution.md, Section 8.")
    for name, path in paths.items():
        certified.append(verify_cert_file(path, name))
        total_bytes += os.path.getsize(path)
    print(f"  [PASS] All {len(certified)} box endpoints verified, {total_bytes} bytes.")
    verify_pi_bounds()
    v1_lo = Fraction(6828, 10000)
    verify_hqvb_v1_lower_bound(v1_lo)
    verify_xy_chords(certified, v1_lo, "Hirsch et al. v_1 > 0.6828")
    verify_xy_chords(certified, Fraction(6874, 10000), "alternative starting coordinate")
    verify_2ext_i3322()
    verify_spin_chain_identities()
    print("\nALL EXACT CHECKS PASSED!")


if __name__ == "__main__":
    main()
