#!/usr/bin/env python3
"""High-precision scan of chiral twist angle alpha for m=1..6 continuum arms
and discrete BNT scars (including exact N=9912 rosette comparison), plus exact
analytical asymptotic crossover scaling R_c(m -> m')/a and m*(R/a, E_d/(Ya^2)).
"""
import math
import numpy as np
from scipy.optimize import minimize
import sys
sys.path.insert(0, ".tmp/PC-015712")
from bnt_12vertex_arms import ico_frames, sphere_point, build_arm_points_and_charges, bnt_energy_over_YR2
from discrete_bnt_arms import chi_vec


def eval_12v_continuum(m, twist_deg, th_end, n_quad=16, arm_phis_deg=None):
    verts, e1s, e2s = ico_frames()
    if arm_phis_deg is None:
        arm_phis_deg = [360.0 * j / m for j in range(m)]
    xi, wi = np.polynomial.legendre.leggauss(n_quad)
    x0 = math.cos(th_end)
    xs = 0.5 * (1.0 - x0) * xi + 0.5 * (1.0 + x0)
    ws = 0.5 * (1.0 - x0) * wi
    twist = math.radians(twist_deg)
    pts_list, q_list = [], []
    q_rem = 1.0 - 6.0 * (1.0 - math.cos(th_end))
    if abs(q_rem) > 1e-14:
        pts_list.append(verts)
        q_list.append(np.full(12, q_rem))
    for j in range(m):
        phi = math.radians(arm_phis_deg[j]) + twist
        for xq, wq in zip(xs, ws):
            th = math.acos(xq)
            p = np.array([sphere_point(verts[i], e1s[i], e2s[i], th, phi) for i in range(12)])
            pts_list.append(p)
            q_list.append(np.full(12, (6.0 / m) * wq))
    pts = np.vstack(pts_list)
    q = np.concatenate(q_list)
    u = 0.5 * (1.0 - np.clip(pts @ pts.T, -1.0, 1.0))
    return (math.pi / 72.0) * float(q @ chi_vec(u) @ q)


def main():
    theta_c = math.acos(5.0 / 6.0)
    print("=== FINE CHIRAL TWIST SCAN alpha (0=vertex, 36=face, 18=mid-edge/chiral I) ===")
    for m in [2, 3, 4, 5, 6]:
        # Full period mod 72 (or 360/m)
        step = 3.0 if m in (3, 5) else 6.0
        angs = np.arange(0.0, 72.0 + 1e-9, step)
        if m == 2:
            angs = np.arange(0.0, 180.0 + 1e-9, 6.0)
        es = [eval_12v_continuum(m, float(a), theta_c, n_quad=14) for a in angs]
        imin = int(np.argmin(es))
        imax = int(np.argmax(es))
        e0 = eval_12v_continuum(m, 0.0, theta_c, n_quad=14)
        e36 = eval_12v_continuum(m, 36.0, theta_c, n_quad=14)
        print(f"  m={m}: min at alpha={angs[imin]:5.1f}° (E={es[imin]:.8f}), max at {angs[imax]:5.1f}° (E={es[imax]:.8f}), "
              f"E(0°)={e0:.8f}, E(36°)={e36:.8f}, max/min={es[imax]/es[imin]:.3f}x")
        if m == 5:
            print("    m=5 full profile (alpha -> E/(YR^2)):")
            for a, e in zip(angs, es):
                if a <= 36.0 + 1e-9:
                    print(f"      alpha={a:4.1f}°: {e:.8f}")

    # Check discrete N=9912 with m=5, k=2 across alpha = 0, 7.5, 14.3, 18, 24, 36 deg!
    print("\n=== DISCRETE BNT m=5, k=2 AT N=9912 (R/a=26.136) ACROSS TWIST ANGLE alpha ===")
    Ra = 26.136
    phis5 = [72.0 * j for j in range(5)]
    for tw in [0.0, 7.5, 12.0, 15.0, 18.0, 24.0, 30.0, 36.0]:
        def obj(x):
            if np.any(x < 0.015) or np.any(x > 0.7) or x[1] - x[0] < 0.02:
                return 1e6
            pts, q = build_arm_points_and_charges(5, phis5, Ra, [x] * 5, tw)
            _, e_el, _ = bnt_energy_over_YR2(pts, q, Ra, 0.0)
            return e_el * Ra * Ra / 12.0
        res = minimize(obj, np.array([0.09, 0.27]), method="Nelder-Mead", options={"maxiter": 200})
        print(f"  m=5 k=2 tw={tw:4.1f}°: E_el/(Ya^2/vtx) = {res.fun:.5f}, r°={[round(math.degrees(v),2) for v in np.sort(res.x)]}")

    # Also test N=9912 exact CCD defect coordinates plugged directly into BNT (zero optimization!)
    print("\n=== PLUG REAL CCD N=9912 (m=5, 10 disl/vtx) vs N=5792 vs N=4352 DEFECT COORDS INTO BNT ===")
    from analyze_ccd import load_points, sphere_delaunay_adj
    for N in [972, 1382, 2502, 2832, 3182, 4352, 5792, 9912]:
        pts = load_points(f".tmp/PC-015712/ccd_s1/points_{N}_1.dat")
        _, deg, _ = sphere_delaunay_adj(pts)
        idx_def = np.where(deg != 6)[0]
        q_def = (6 - deg[idx_def]).astype(float)
        p_def = pts[idx_def]
        Ra_n = math.sqrt(math.sqrt(3.0) * N / (8.0 * math.pi))
        u = 0.5 * (1.0 - np.clip(p_def @ p_def.T, -1.0, 1.0))
        E_el = (math.pi / 72.0) * float(q_def @ chi_vec(u) @ q_def) * Ra_n * Ra_n / 12.0
        Nd_v = float(np.sum(deg == 7)) / 12.0
        print(f"  CCD N={N:4d} (R/a={Ra_n:5.2f}): Nd/vtx={Nd_v:5.2f}, BNT E_el/(Ya^2/vtx)={E_el:.5f}, bare={0.026367*Ra_n*Ra_n/12:.5f}")


if __name__ == "__main__":
    main()
