#!/usr/bin/env python3
"""Numerical verification of geometric, Peierls, and renormalization bounds for PC-002248."""
import math

def rot(pt, deg):
    th = math.radians(deg)
    c, s = math.cos(th), math.sin(th)
    return (c * pt[0] - s * pt[1], s * pt[0] + c * pt[1])

def verify_all():
    # 1. Theorem 3: 2-dependent site percolation Peierls bound on Z^2
    eps0 = 0.5 * (20.0 ** -25)
    C_val = math.ceil(25 * math.log2(20) + 1)
    assert 2.0 ** (-C_val) <= eps0
    K_val = math.ceil(math.log(2.0) / (-math.log1p(-eps0)))
    assert 2.0 ** (-1.0 / K_val) >= 1.0 - eps0
    contour_sum_thm3 = sum(l * (8.0 / 20.0) ** l for l in range(4, 500))
    assert contour_sum_thm3 < 0.25
    # Verify strip packing constants in Theorem 3 (assuming h_0 >= 4*(D+2))
    # S = C*(h_0 + ceil(2D) + 2) <= 1.5*C*h_0; 2S + ceil(2D) + 2 <= 3.5*C*h_0 < 4*C*h_0
    for D in [0.1, 1.0, 2.5, 10.0, 100.0]:
        h0 = math.ceil(4 * (D + 2))
        gap = math.ceil(2 * D) + 2
        assert gap <= 0.5 * h0
        S = C_val * (h0 + gap)
        assert S <= 1.5 * C_val * h0
        assert 2 * S + gap <= 4.0 * C_val * h0
    print(f"[PASS] Thm 3: eps0={eps0:.3e}, C={C_val}, K={K_val}, Peierls sum={contour_sum_thm3:.6f}")

    # 2. Theorem 1 (C_4): circuit in A(s, 5s) from V(1.01s, 6s)
    r_in_c4 = 1.98
    r_out_c4 = math.hypot(3.01, 3.01)
    assert r_in_c4 > 1.0 and r_out_c4 < 5.0
    # 5-dependent bond percolation on Z^2 (edges independent if endpoint Euclidean dist >= 5)
    sq_verts = sum(1 for a in range(-6, 7) for b in range(-6, 7) if math.hypot(a, b) < 5.0)
    assert 4 * sq_verts < 600
    # Sum of dual contours: <= sum_{l>=4} l * 4^l * (1/10)^l < 0.25
    assert sum(l * (0.4 ** l) for l in range(4, 500)) < 0.25
    print(f"[PASS] Thm 1 (C_4): circuit radii=[{r_in_c4:.2f}, {r_out_c4:.4f}], dep<=4*{sq_verts}={4*sq_verts}<600")

    # 3. Theorem 1 (C_3): basic crossing rotations
    # (a) V(L, 2L) = [-0.5, 0.5] x [-1, 1] rotated by 120 deg implies H(L, 2L)
    bot = [rot((x, -1.0), 120) for x in (-0.5, 0.5)]
    top = [rot((x, 1.0), 120) for x in (-0.5, 0.5)]
    assert min(p[0] for p in bot) > 0.5 and max(p[0] for p in top) < -0.5
    assert min(p[1] for p in bot + top) > -1.0 and max(p[1] for p in bot + top) < 1.0
    # (b) H(2s, s) = [-1, 1] x [-0.5, 0.5] rotated by 120 deg implies V(1.90s, 1.16s) (and H(1.90s, 1.16s))
    left = [rot((-1.0, y), 120) for y in (-0.5, 0.5)]
    right = [rot((1.0, y), 120) for y in (-0.5, 0.5)]
    assert max(p[1] for p in left) < -0.58 and min(p[1] for p in right) > 0.58
    assert min(p[0] for p in left + right) > -0.95 and max(p[0] for p in left + right) < 0.95
    assert 0.95 < 1.0 and 0.58 > 0.5
    # (c) Circuit in A(L/6, 5L) from V(1.01L, 8L): shifted R_0 inside [0.19L, 1.22L] x [-4.6L, 4.6L]
    x0, x1, y0, y1 = 0.19, 1.22, -4.6, 4.6
    assert x0 > 1.0 / 6.0 and math.hypot(x1, y1) < 5.0
    bot1 = [rot((x, y0), 120) for x in (x0, x1)]
    top1 = [rot((x, y1), 120) for x in (x0, x1)]
    assert min(p[0] for p in bot1) > 3.37 and max(p[0] for p in top1) < -4.07
    assert min(p[1] for p in bot1 + top1) > -2.14 and max(p[1] for p in bot1 + top1) < 3.36
    assert min(p[0] for p in bot1) > x1 and max(p[0] for p in top1) < x0
    assert min(p[1] for p in bot1 + top1) > y0 and max(p[1] for p in bot1 + top1) < y1
    # (d) Verify C_3 v_p(2n) <= 3600 v_p(n)^2 projection bounds
    t1 = (-0.5, math.sqrt(3.0) / 2.0)
    n1 = (-math.sqrt(3.0) / 2.0, -0.5)
    t2 = (-0.5, -math.sqrt(3.0) / 2.0)
    n2 = (math.sqrt(3.0) / 2.0, -0.5)
    # x0 in [0.5kn, 0.5(k+1)n], stays in [x0-2n, x0+2n] x [0, n]
    for dx_box in [(-2.0, 2.5)]:  # relative to 0.5kn
        ts1 = [x * t1[0] + y * t1[1] for x in dx_box for y in (0.0, 1.0)]
        assert max(ts1) - min(ts1) < 4.5
        ts2 = [x * t2[0] + y * t2[1] for x in dx_box for y in (0.0, 1.0)]
        assert max(ts2) - min(ts2) < 4.5
    # n1-drop for +2n exit: at least 3*sqrt(3)/4 = 1.299 > 1.15
    assert 3.0 * math.sqrt(3.0) / 4.0 > 1.29
    # Hexagon annulus outer circumradius < 3n
    assert 4.0 / math.sqrt(3.0) < 2.31
    assert 8.0 / math.sqrt(3.0) < 4.65
    # Triangular lattice 7-dependence bound (L = 6.2 c1 r, V(6.3 c1 r, 3 c1 r))
    tri_verts = sum(
        1 for a in range(-12, 13) for b in range(-12, 13)
        if math.hypot(a - 0.5 * b, (math.sqrt(3.0) / 2.0) * b) < 7.0
    )
    assert tri_verts == 169 and 6 * tri_verts == 1014 < 1100
    assert math.hypot(6.3, 3.0) < 6.98 and 2.0 * 7.98 < 21.0
    # Hexagonal dual contour sum (degree 3 => <= 3^l walks, eps1 = 1e-1100)
    contour_sum_tri = sum(l * (3.0 / 10.0) ** l for l in range(4, 500))
    assert contour_sum_tri < 0.08
    # Angle distortion under diag(1, kappa) for kappa in [0.48, 2.02]
    min_sin = min((min(k, 1.0 / k) * math.sqrt(3.0) / 2.0) for k in [0.48, 0.75, 1.0, 1.5, 2.02])
    assert min_sin > 0.41
    # Check Subcase 2 & 3 of C_3: V(1.01L, 0.49L) at L = 6.2 c_1 r gives V(6.3 c_1 r, 3 c_1 r)
    assert 1.01 * 6.2 < 6.3 and 0.49 * 6.2 > 3.0
    # Check annulus spacing for L = 6 * 40^j * r: A(L/6, 5L) = A(40^j r, 30 * 40^j r)
    assert 30 < 40
    # Check 3-direction parallelogram gluing overlap: width m, angle pi/3 -> m/sin(pi/3) < 1.2m < 2m
    assert 1.0 / math.sin(math.pi / 3.0) < 1.2
    print(f"[PASS] Thm 1 (C_3): rot120 checks ok, tri dep<=6*{tri_verts}={6*tri_verts}<1100, Peierls={contour_sum_tri:.6f}, min_sin={min_sin:.4f}")

    # 4. Theorem 2 (D_4 nonplanar): 2-dependent Z^2 edges + Step 1 + notched K_Box + Step 5 slit
    dep2_edges = 4 * 25
    assert dep2_edges == 100
    # Shifted R_0 in C_3: [0.19, 1.22] x [-4.6, 4.6] inside A(1/6, 5)
    assert 0.19 > 1.0 / 6.0 and math.hypot(1.22, 4.6) < 5.0
    # Theorem 2 Step 1 horizontal stretching for n >= 10000 r0, m >= n/40
    r0 = 100.0
    for n_mult in [10000, 50000]:
        n_val = n_mult * r0
        for m_frac in [1.0 / 40.0, 1.0 / 27.0, 0.5, 1.0, 3.0]:
            m_val = math.ceil(m_frac * n_val)
            s_val = math.floor(0.1 * min(m_val, n_val))
            assert s_val >= 24 * r0 and 4 * s_val < m_val
            assert 2 * m_val - 4 * s_val >= math.floor(1.6 * m_val)
            assert math.ceil((n_val // 2) / s_val) <= 209
            assert m_val - 3 * s_val >= 170 * r0
    # Theorem 2 Step 4 Case 3 notched K_Box (M=19 r0, c_notch=6 r0 + 2, 50 r0 buffer)
    assert 19 - 2 * 6 == 7 and 7 > 6  # M - 2 c_notch > 6 r0 (handles radius-3 r0 block!)
    assert 5 + 19 + 6 == 30  # 30 r0 + 2 D0 + 2 < 30.5 r0 + 2
    assert 2 * 6 == 12  # A_left/A_right gap >= 12 r0 - 2 D0 > 11.5 r0 > 10 r0
    assert 50 - 30.5 > 19  # Y/A_right gap > 18.5 r0 > 10 r0
    # Step 4 conclusion k >= 56000 r0 with M = 19 r0
    n_min = (56000 // (28 * 19)) * 19
    assert n_min > 1000 and 56 * 19 < n_min
    # Theorem 2 Step 5: c_1 = 2 * 3^K, n >= 700 r0 => 5 c_1 n >= 21000 r0 >= 10000 r0
    assert 4 < 2 * 3 and 5 * 2 * 3 * 700 >= 10000
    # Theorem 2 Step 5 slit width 16 r0 > 2*(3 r0 + D0)
    assert 16 > 2 * 3.25
    # Theorem 2 Step 4 Case 1: 20 segments on X (8n), 38 on Y (15n), shift 0.8n => gap >= 0.2n
    assert 20 * 4 == 80 and 38 * 4 >= 150 and 10 - 8 >= 2
    print(f"[PASS] Thm 2 (D_4 nonplanar): 2-dep Z^2 edges<={dep2_edges}, Step 1/K_Box(M=19)/slit/Case1 checks ok")

    # 5. Theorem 1 non-coexistence gap check (C_3): gap >= 3 arcs of length 2D => 6D, exits within D => sep >= 4D
    assert 3 * 2 - 2 == 4
    print("[PASS] C_3 non-coexistence separation >= 4D")

if __name__ == "__main__":
    verify_all()
