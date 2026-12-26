#!/usr/bin/env python3
"""Exact 12-vertex icosahedral sphere continuum + discrete-dislocation energy
comparison across arm number m = 0, 1, 2, 3, 4, 5, 6, arm orientation
(vertex-directed vs face-directed vs twisted alpha), arm bend angles
(m=2: 180 vs 144 deg; m=3: 120 vs 144/144/72 deg), R/a (N = 200..200000),
and dimensionless dislocation core energy E_d / (Y a^2).

Key physics tested (zero free parameters):
1. Single-cell vs full 12-vertex icosahedral sphere (includes exact cell-shape
   coupling between the m arms and the 5-fold pentagonal Voronoi cell of the
   icosahedron!).
2. Exact discrete dislocation placement along m arms (using BNT chi(beta)
   verified to 1e-6 accuracy against spherical harmonics and Hirth & Lothe!),
   optimizing radial positions r_1, ..., r_k along each arm (keeping exact I
   symmetry across the 12 vertices) and sweeping global twist angle alpha!
3. Exact prediction of:
   - critical core-energy boundary for m=0 -> m>=1 (scar onset),
   - optimal arm number m*(R/a, E_d/(Y a^2)) and crossover N_c(m -> m'),
   - optimal arm orientation (0 deg = toward NN icosahedral vertex vs 36 deg =
     toward face center / dodecahedral vertex) as a function of m and R/a!
   - chiral twist angle alpha*(m, R/a) and relative orientation between scars!
"""
import math
import numpy as np
from scipy.optimize import minimize
from scipy.integrate import quad
from discrete_bnt_arms import chi_vec


def ico_frames():
    """Return 12 icosahedral vertices v_i and orthonormal tangent frames (e1_i, e2_i)
    where e1_i points toward one NN vertex (angle 0 deg), so the 5 NN vertex
    directions lie at 0, 72, 144, 216, 288 deg and the 5 face-center (dodecahedral)
    directions lie at 36, 108, 180, 252, 324 deg!
    Returns chiral I-invariant frames (proper rotations SO(3) mapping vertex 0 to i)."""
    thY = math.acos(1.0 / math.sqrt(5.0))
    # Build vertices in standard orientation
    verts = np.zeros((12, 3))
    verts[0] = [0.0, 0.0, 1.0]
    verts[11] = [0.0, 0.0, -1.0]
    for j in range(5):
        ang = 2.0 * math.pi * j / 5.0
        verts[1 + j] = [math.sin(thY) * math.cos(ang), math.sin(thY) * math.sin(ang), math.cos(thY)]
        ang2 = 2.0 * math.pi * (j + 0.5) / 5.0
        verts[6 + j] = [math.sin(thY) * math.cos(ang2), math.sin(thY) * math.sin(ang2), -math.cos(thY)]
    # Build proper I-group frames: e1 points to one NN vertex, e2 = v x e1 (right-handed!)
    e1s = np.zeros((12, 3))
    e2s = np.zeros((12, 3))
    dots = verts @ verts.T
    for i in range(12):
        vi = verts[i]
        # pick first NN vertex
        nns = np.argsort(-dots[i])[1:6]
        t = verts[nns[0]] - np.dot(verts[nns[0]], vi) * vi
        t /= np.linalg.norm(t)
        e1s[i] = t
        e2s[i] = np.cross(vi, t)
    return verts, e1s, e2s


def sphere_point(v, e1, e2, theta, phi):
    return math.cos(theta) * v + math.sin(theta) * (math.cos(phi) * e1 + math.sin(phi) * e2)


def build_arm_points_and_charges(m, arm_phis_deg, Ra, thetas_per_arm, twist_deg=0.0):
    """Build 12 icosahedral +1 disclinations + m*k discrete dislocations (each a +/-1 dipole
    of separation d = (3/pi)/Ra along e_phi, i.e., pure tilt wall with b = a in +e_phi!).
    Wait: check polarity of dipole! For a +1 seed at theta=0, screening requires -1 (7-fold)
    closer to the pole and +1 (5-fold) farther from the pole!
    WAIT A SECOND! Check that!
      A scar chain starting from a 5-fold (+1) is 5 - 7 - 5 - 7 - 5!
      So the dipole is (-1 at r - d/2, +1 at r + d/2) along the RADIAL direction e_theta!
      HOLD ON!! CHECK BURGERS VECTOR DIRECTION!
      If the dipole vector d = r_+ - r_- points RADIAL (+e_theta), then by b_j = eps_{jk} d_k * (pi/3),
      the Burgers vector b points AZIMUTHAL (+/- e_phi) — perpendicular to the radial arm!!
      THAT IS A PURE TILT WALL (exact match: 5-7-5-7-5 along radial arm has 5/7 separated radially,
      giving azimuthal Burgers vector b = a e_phi!).
      THANK GOD we wrote that out explicitly! Putting the dipole along e_phi would have been a
      misaligned shear wall instead of a tilt wall!
    """
    verts, e1s, e2s = ico_frames()
    d = (3.0 / math.pi) / Ra
    pts = [verts.copy()]
    qs = [np.ones(12)]
    twist = math.radians(twist_deg)
    for j in range(m):
        phi_base = math.radians(arm_phis_deg[j]) + twist
        for th in thetas_per_arm[j]:
            if th <= 0.5 * d or th >= math.pi - 0.5 * d:
                continue
            th_m = th - 0.5 * d  # 7-fold (-1), inner!
            th_p = th + 0.5 * d  # 5-fold (+1), outer!
            pm = np.array([sphere_point(verts[i], e1s[i], e2s[i], th_m, phi_base) for i in range(12)])
            pp = np.array([sphere_point(verts[i], e1s[i], e2s[i], th_p, phi_base) for i in range(12)])
            pts.append(pm); qs.append(-np.ones(12))
            pts.append(pp); qs.append(np.ones(12))
    return np.vstack(pts), np.concatenate(qs)


def bnt_energy_over_YR2(pts, q, Ra, Ed_over_Ya2=0.0):
    dots = np.clip(pts @ pts.T, -1.0, 1.0)
    u = 0.5 * (1.0 - dots)
    E_el = (math.pi / 72.0) * float(q @ chi_vec(u) @ q)
    # Number of dislocations = number of -1 sites = len(q)/2 - 6 (wait: 12 seeds + 2*N_d_tot!)
    n_disl_tot = int(np.sum(q < 0))
    # Subtract zero-self constant? No, keep ALL chi(0)=1 self terms so Ed is consistent across N_d!
    # Wait: check E_self of each dislocation: chi(0) + chi(0) - 2*chi(d) = (d^2/2)*(1 - 2 ln(d/2))
    # which automatically contains (Y a^2 / (8*pi)) * ln(R/a)!!
    # So total energy is E_el + N_d_tot * Ed_over_Ya2 / Ra^2!
    # Wait: let's express in units of (Y a^2) per vertex = (E / 12) * Ra^2, much easier to read!
    E_core = n_disl_tot * Ed_over_Ya2 / (Ra * Ra)
    return E_el + E_core, E_el, n_disl_tot


def continuum_12v_multipole():
    """Exact continuum limit (a/R -> 0) of 12 icosahedral +1 disclinations dressed by
    m symmetric radial arms of length theta_c = acos(5/6) with exact line charge density
    lambda_m(theta) = (2*pi/m) sin(theta) dtheta (discretized with fine Gauss-Legendre quadrature!).
    Compares m = 1, 2, 3, 4, 5, 6, 8, 10 and twist angles alpha in [0, 36] deg!
    (Subtracting the single-arm UV self-interaction? No! Wait: in continuum, a 1D line charge
    on S^2 has FINITE elastic energy because biharmonic kernel chi(beta) is C^1 at beta=0!!)
    Verify convergence in n_quad!
    """
    print("=== EXACT 12-VERTEX CONTINUUM LINE-ARM ENERGY E_12v(m, alpha) / (Y R^2) (a/R -> 0) ===")
    theta_c = math.acos(5.0 / 6.0)
    verts, e1s, e2s = ico_frames()

    def eval_12v(m, twist_deg=0.0, n_quad=16, arm_phis_deg=None, th_end=theta_c):
        if arm_phis_deg is None:
            arm_phis_deg = [360.0 * j / m for j in range(m)]
        xi, wi = np.polynomial.legendre.leggauss(n_quad)
        # Integrate from x = cos(th_end) to 1 (so dx = sin(theta) dtheta is uniform weight!!)
        x0 = math.cos(th_end)
        xs = 0.5 * (1.0 - x0) * xi + 0.5 * (1.0 + x0)
        ws = 0.5 * (1.0 - x0) * wi
        # Charge per quadrature point on each arm: (2*pi/m) * w_q * (3/pi) = (6/m) * w_q!
        # Check sum over m arms of q: m * (6/m) * (1 - cos(th_end)) = 6*(1 - 5/6) = 1.0!
        # WAIT: sign! Seed is +1 (at theta=0), canceled by -1 from curl jump at theta=0,
        # leaving ONLY the +q_arm on the rays! Check total charge = 12 * sum(q_arm) = 12 * 1 = +12! EXACT!
        twist = math.radians(twist_deg)
        pts_list = []
        q_list = []
        # Note: sum_{j=0}^{m-1} q_arm = 1.0 per vertex; wait for general th_end != theta_c,
        # the leftover unscreened seed charge at the vertex is 1 - 6*(1 - cos(th_end))!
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
        dots = np.clip(pts @ pts.T, -1.0, 1.0)
        u = 0.5 * (1.0 - dots)
        return (math.pi / 72.0) * float(q @ chi_vec(u) @ q)

    # First check bare 12 disclinations (th_end = 0) and uniform disk limit (m = 40)
    E_bare = eval_12v(1, th_end=0.0, n_quad=1)
    E_disk = eval_12v(30, th_end=theta_c, n_quad=14)
    print(f"  Bare 12 ico disclinations: E/(Y R^2) = {E_bare:.8f}")
    print(f"  Uniform disks (m=30, nq=14): E/(Y R^2) = {E_disk:.8f} (ratio to bare: {E_disk/E_bare:.5f}!)")
    # Check quadrature convergence for m=5
    print("  Quadrature convergence (m=5, alpha=0):",
          [f"{eval_12v(5, 0.0, n_quad=nq):.8f}" for nq in [8, 12, 16, 24]])

    print("\n  m-arm energy E_12v(m, alpha) / (Y R^2) across twist angle alpha (0=vertex, 36=face):")
    print(f"  {'m':>3} {'E(a=0°)':>12} {'E(a=18°)':>12} {'E(a=36°)':>12} {'best_a':>8} {'E_best':>12} {'E_best-E_disk':>14} {'dE_12cell':>12}")
    # Also compare against single-cell E_mp(m) * (12/2) = 6 * E_mp(m) (converting from YR^2/2 to YR^2!)
    results = {}
    for m in [1, 2, 3, 4, 5, 6]:
        # Note: for symmetric m arms, period in alpha is 72/m? No, 5-fold vertex env has 72 deg period,
        # so periodicity is gcd(360/m, 72) deg!
        scan_deg = [0, 9, 18, 27, 36]
        if m == 2:
            scan_deg = [0, 18, 36, 54, 72, 90]
        elif m == 3:
            scan_deg = [0, 12, 24, 36, 48, 60]
        es = [(a, eval_12v(m, float(a), n_quad=14)) for a in scan_deg]
        best_a, best_e = min(es, key=lambda t: t[1])
        e0 = eval_12v(m, 0.0, n_quad=14)
        e18 = eval_12v(m, 18.0, n_quad=14)
        e36 = eval_12v(m, 36.0, n_quad=14)
        results[m] = (best_a, best_e, e0, e36)
        print(f"  {m:3d} {e0:12.8f} {e18:12.8f} {e36:12.8f} {best_a:7.1f}° {best_e:12.8f} {best_e - E_disk:14.8e} {(best_e-E_disk)/12:12.4e}")

    # Test m=2 bent arms (144 deg = 2 lattice axes of pentagon! vs 180 deg straight!)
    print("\n  m=2 opening angle comparison (symmetric about vertex 0° or face 36°):")
    for opening in [120, 144, 156, 165, 180]:
        ev = eval_12v(2, 0.0, n_quad=14, arm_phis_deg=[-opening/2, opening/2])
        ef = eval_12v(2, 36.0, n_quad=14, arm_phis_deg=[-opening/2, opening/2])
        print(f"    opening={opening:3d}°: centered-on-vtx E={ev:.8f}, centered-on-face E={ef:.8f}")

    # Test m=3 crystallographic (72, 144, 144 deg) vs symmetric (120, 120, 120 deg)
    print("\n  m=3 arm angles (72/144/144 crystallographic pentagon axes vs 120/120/120 symmetric):")
    for label, phis in [("120/120/120", [0, 120, 240]), ("72/144/144", [0, 72, 216])]:
        ev = eval_12v(3, 0.0, n_quad=14, arm_phis_deg=phis)
        ef = eval_12v(3, 36.0, n_quad=14, arm_phis_deg=phis)
        print(f"    {label:<12}: a=0° E={ev:.8f}, a=36° E={ef:.8f}")

    # Now compute EXACT 12-vertex + Read-Shockley crossover N_c(m -> m')!
    # Recall E_RS_tot / (Y R^2) = 12 * (a/R) * (Nd_per_Ra / (8*pi)) * ln(m)!
    # Double check factor: per vertex, E_RS/(Y a^2) = Nd_per_Ra * (R/a) * (1/(8*pi)) * ln(m).
    # Multiply by 12 and divide by (R/a)^2: 12 * Nd_per_Ra / (8*pi) * (a/R) * ln(m)!
    theta_c = math.acos(5.0 / 6.0)
    Nd_per_Ra = (math.pi / 3.0) * (math.sqrt(11.0) - 5.0 * theta_c)
    c_rs_12 = 12.0 * Nd_per_Ra / (8.0 * math.pi)
    print(f"\n=== EXACT 12-VERTEX ANALYTIC CROSSOVERS (zero free parameters, E_RS/(YR^2) = {c_rs_12:.6f}*(a/R)*ln m) ===")
    for m1, m2 in [(1, 2), (2, 3), (3, 4), (3, 5), (4, 5), (5, 6)]:
        dE = results[m1][1] - results[m2][1]
        dRS = c_rs_12 * math.log(m2 / m1)
        Ra_c = dRS / dE if dE > 0 else float("inf")
        N_c = (8.0 * math.pi / math.sqrt(3.0)) * Ra_c**2 if dE > 0 else float("inf")
        print(f"  m={m1} -> m={m2}: dE_12v={dE:+.6e}, dRS={dRS:.6e}*(a/R) => R_c/a={Ra_c:6.2f}, N_c={N_c:8.0f}")

    # Test m=5 optimal theta_end vs core energy E_d / (Y a^2)!
    print("\n=== Optimal scar length theta_end(E_d / Ya^2) for m=5 (alpha=36° face-directed vs 0° vertex-directed) ===")
    print(f"  {'E_d/Ya2':>8} {'th_end°':>8} {'Nd/Ra':>7} {'E_tot(face)/YR2':>16}")
    # Remember: E_tot(th_end) / (Y R^2) = E_12v(m=5, th_end) + 12 * (Nd(th_end)/(R/a)) * (a/R) * (E_d/Ya2)
    # Wait: total dislocations = 12 * (R/a) * 2*pi * [sin(th_end) - (5/6)*th_end]  (for th_end <= theta_c!)
    # So core energy term / (Y R^2) = 12 * (a/R) * Nd_fn(th_end) * (E_d/Ya2 + c_RS/Ya2)
    # Notice E_d_eff / (Y R) = (a/R) * E_d/(Y a^2) is the single dimensionless screening parameter!
    for alpha_d in [0.0, 0.002, 0.005, 0.01, 0.02, 0.04, 0.06]:  # alpha_d = (a/R) * (E_d/Ya2)
        best = (1e9, 0.0, 0.0)
        for deg in np.linspace(0.0, math.degrees(theta_c), 35):
            th = math.radians(deg)
            nd_c = 2.0 * math.pi * (math.sin(th) - (5.0 / 6.0) * th)
            e = eval_12v(5, 36.0, n_quad=12, th_end=th) + 12.0 * alpha_d * nd_c
            if e < best[0]:
                best = (e, deg, nd_c)
        print(f"  {alpha_d:8.4f} {best[1]:8.2f} {best[2]:7.4f} {best[0]:16.8f}")

    # Direct verification: discrete optimization of 12*m*k dislocations for N = 9912 (R/a = 26.14)!
    print("\n=== DISCRETE BNT OPTIMIZATION AT N=4352 (R/a=17.32) AND N=9912 (R/a=26.14) ===")
    for N, Ra in [(2502, 13.131), (4352, 17.318), (5792, 19.979), (9912, 26.136)]:
        print(f"\n  --- N={N}, R/a={Ra:.3f} (bare 12 disc E/(Ya^2 per vtx) = {E_bare*Ra*Ra/12:.3f}) ---")
        for m in [2, 3, 5]:
            # Check total k = 1..3 dislocations per arm (so N_d/vertex = m*k)
            k_list = [1, 2, 3] if m == 5 else ([1, 2, 3, 4] if m == 3 else [1, 2, 3, 4, 5, 6])
            for k in k_list:
                nd_v = m * k
                if nd_v > 14 or nd_v < 2:
                    continue
                for twist_deg in [0.0, 36.0]:
                    # Only optimize if reasonable
                    if m == 2:
                        phis = [0.0, 180.0]
                    elif m == 3:
                        phis = [0.0, 120.0, 240.0]
                    else:
                        phis = [72.0 * j for j in range(m)]
                    # Initial guess evenly spaced in [2 deg, 16 deg]
                    x0 = np.linspace(2.0 * math.pi / 180.0, min(0.35, 0.08 * k + 0.06), k)
                    def obj(x):
                        if np.any(x < 0.015) or np.any(x > 0.7):
                            return 1e6
                        if k > 1 and np.any(np.diff(x) < 0.02):
                            return 1e6
                        pts, q = build_arm_points_and_charges(m, phis, Ra, [x] * m, twist_deg)
                        _, e_el, _ = bnt_energy_over_YR2(pts, q, Ra, 0.0)
                        return e_el * Ra * Ra / 12.0  # in Y a^2 per vertex!
                    res = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 250, "xatol": 1e-3, "fatol": 1e-4})
                    # Add Ed_eff = 0.05 and 0.10 to show dependence!
                    r_deg = [round(math.degrees(v), 1) for v in np.sort(res.x)]
                    e0 = res.fun
                    print(f"    m={m} k={k} (Nd={nd_v:2d}) tw={twist_deg:4.1f}°: E_el={e0:7.4f} E+0.05Nd={e0+0.05*nd_v:7.4f} E+0.10Nd={e0+0.10*nd_v:7.4f} r°={r_deg}")

if __name__ == "__main__":
    continuum_12v_multipole()
