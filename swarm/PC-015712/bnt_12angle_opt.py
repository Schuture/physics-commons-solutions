#!/usr/bin/env python3
"""Global 12-angle optimization of continuum m-arm grain boundary scars on S^2!

Fixes the arbitrary frame choice in ico_frames(): instead of locking all 12
vertices to an arbitrary single-neighbor choice (which breaks I-symmetry for
m = 1, 2, 3, 4, 6!), we independently optimize ALL 12 orientation angles
(alpha_0, ..., alpha_11) in [0, 2*pi/m) across multiple random starts (and
explicitly test uniform chiral I-symmetry for m=5)!

Computes with zero free parameters:
1. True ground-state continuum energy E_12v*(m) / (Y R^2) for m = 1..6 (and disk m=30).
2. True optimal relative orientations (angle differences between neighboring scars
   and signed angles alpha_i mod 72 deg relative to NN vertex directions!).
   - Directly tests whether m=5 locks spontaneously into uniform chiral I symmetry
     with all 12 vertices at alpha* ~ 21 deg!
   - Directly tests m=2 straight (180°) vs bent (144°), and m=3 symmetric (120°)
     vs crystallographic (72/144/144) with all 12 orientations freely optimized!
3. Exact 12-vertex crossovers R_c/a and N_c(m -> m') using the TRUE 12-angle ground states!
4. Discrete BNT phase diagram using those TRUE 12-angle optimal orientations!
Outputs .tmp/PC-015712/bnt_12angle_opt.json.
"""
import json, math, sys
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, ".tmp/PC-015712")
from bnt_12vertex_arms import ico_frames, sphere_point, bnt_energy_over_YR2
from discrete_bnt_arms import chi_vec

THETA_C = math.acos(5.0 / 6.0)
ND_COEF = (math.pi / 3.0) * (math.sqrt(11.0) - 5.0 * THETA_C)
C_RS_12 = 12.0 * ND_COEF / (8.0 * math.pi)
C0_BNT = 0.0263667109


def build_vertex_arm_pts(vi, e1i, e2i, arm_phis_rad, alpha, xs, ws):
    """Return (m*nq, 3) points and (m*nq,) charges for one vertex."""
    m = len(arm_phis_rad)
    nq = len(xs)
    pts = np.empty((m * nq, 3))
    qs = np.empty(m * nq)
    st = np.sqrt(1.0 - xs * xs)
    idx = 0
    for j in range(m):
        phi = arm_phis_rad[j] + alpha
        dir_v = math.cos(phi) * e1i + math.sin(phi) * e2i
        pts[idx:idx+nq] = xs[:, None] * vi[None, :] + st[:, None] * dir_v[None, :]
        qs[idx:idx+nq] = (6.0 / m) * ws
        idx += nq
    return pts, qs


def optimize_12_angles(m, arm_phis_deg=None, n_quad=12, n_restarts=10, seed=42, lock_uniform=False):
    rng = np.random.default_rng(seed)
    verts, e1s, e2s = ico_frames()
    if arm_phis_deg is None:
        arm_phis_deg = [360.0 * j / m for j in range(m)]
    arm_phis_rad = [math.radians(p) for p in arm_phis_deg]
    # Check if symmetric under 2*pi/m
    is_sym = (len(arm_phis_deg) == m and all(abs(arm_phis_deg[j] - 360.0 * j / m) < 1e-9 for j in range(m)))
    period = (2.0 * math.pi / m) if is_sym else (2.0 * math.pi)

    xi, wi = np.polynomial.legendre.leggauss(n_quad)
    x0 = math.cos(THETA_C)
    xs = 0.5 * (1.0 - x0) * xi + 0.5 * (1.0 + x0)
    ws = 0.5 * (1.0 - x0) * wi

    # Precompute interaction energy matrix E_self (constant per vertex) and fast single-vertex eval
    # Using exact (pi/72) * q^T chi(u) q!
    # For speed, precompute coarse angle table? No, 12*m*nq ~ 12*5*10 = 600 points, wait 12 vertices:
    # changing vertex i only recomputes 11*K^2 pairs (~11*50*50 = 27k -> <0.3 ms in numpy!).
    def eval_all(alphas):
        plist, qlist = [], []
        for i in range(12):
            p, q = build_vertex_arm_pts(verts[i], e1s[i], e2s[i], arm_phis_rad, float(alphas[i]), xs, ws)
            plist.append(p); qlist.append(q)
        pts = np.vstack(plist); qs = np.concatenate(qlist)
        u = 0.5 * (1.0 - np.clip(pts @ pts.T, -1.0, 1.0))
        return (math.pi / 72.0) * float(qs @ chi_vec(u) @ qs)

    if lock_uniform:
        # 1D scan over [0, 72 deg) with 1 deg resolution!
        grid = np.linspace(0.0, math.radians(72.0), 73)
        es = [eval_all(np.full(12, a)) for a in grid]
        bi = int(np.argmin(es))
        return float(es[bi]), np.full(12, float(grid[bi])), verts, e1s, e2s

    # Coordinate descent with multi-scale golden/grid refinement per vertex!
    best_e = 1e9
    best_a = None
    # Precompute single-vertex self term (identical for all i!)
    p0, q0 = build_vertex_arm_pts(verts[0], e1s[0], e2s[0], arm_phis_rad, 0.0, xs, ws)
    u0 = 0.5 * (1.0 - np.clip(p0 @ p0.T, -1.0, 1.0))
    e_self_1 = (math.pi / 72.0) * float(q0 @ chi_vec(u0) @ q0)
    fac = 2.0 * (math.pi / 72.0)  # factor 2 for cross terms i != j

    def eval_vertex_vs_others(i, alpha_i, p_cache, q_cache):
        pi, qi = build_vertex_arm_pts(verts[i], e1s[i], e2s[i], arm_phis_rad, alpha_i, xs, ws)
        po = np.vstack([p_cache[j] for j in range(12) if j != i])
        qo = np.concatenate([q_cache[j] for j in range(12) if j != i])
        u = 0.5 * (1.0 - np.clip(pi @ po.T, -1.0, 1.0))
        return fac * float(qi @ chi_vec(u) @ qo)

    # First check canonical uniform alphas (0, 18, 21, 24, 36 deg)
    starts = [np.full(12, math.radians(a)) for a in [0.0, 21.0, 36.0]]
    for _ in range(n_restarts):
        starts.append(rng.uniform(0.0, period, 12))

    for st_a in starts:
        alphas = st_a.copy()
        p_cache = [None] * 12
        q_cache = [None] * 12
        for i in range(12):
            p_cache[i], q_cache[i] = build_vertex_arm_pts(verts[i], e1s[i], e2s[i], arm_phis_rad, float(alphas[i]), xs, ws)
        for sweep in range(4):
            n_grid = 18 if sweep == 0 else (13 if sweep == 1 else 9)
            half_w = 0.5 * period if sweep == 0 else (math.radians(15.0) if sweep == 1 else (math.radians(4.0) if sweep == 2 else math.radians(1.0)))
            order = rng.permutation(12)
            for i in order:
                if sweep == 0:
                    cands = np.linspace(0.0, period, n_grid, endpoint=False)
                else:
                    cands = alphas[i] + np.linspace(-half_w, half_w, n_grid)
                be, ba = 1e9, alphas[i]
                for ca in cands:
                    e = eval_vertex_vs_others(i, float(ca), p_cache, q_cache)
                    if e < be:
                        be, ba = e, float(ca)
                alphas[i] = ba % period
                p_cache[i], q_cache[i] = build_vertex_arm_pts(verts[i], e1s[i], e2s[i], arm_phis_rad, float(alphas[i]), xs, ws)
        etot = eval_all(alphas)
        if etot < best_e:
            best_e = etot
            best_a = alphas.copy()
    return best_e, best_a, verts, e1s, e2s


def analyze_angles(verts, e1s, e2s, arm_phis_deg, alphas):
    """Return canonical signed arm angles in [-36, +36] deg relative to nearest NN vertex
    direction at each vertex, plus pairwise arm-tip alignment check."""
    dots = verts @ verts.T
    per_v = []
    all_abs = []
    all_signed = []
    for i in range(12):
        vi, e1, e2 = verts[i], e1s[i], e2s[i]
        nns = np.argsort(-dots[i])[1:6]
        nn_phis = []
        for j in nns:
            t = verts[j] - float(verts[j] @ vi) * vi
            t /= np.linalg.norm(t)
            nn_phis.append(math.atan2(float(t @ e2), float(t @ e1)))
        vs = []
        for p0 in arm_phis_deg:
            phi = math.radians(p0) + alphas[i]
            sd = min((((phi - np0 + math.pi) % (2.0 * math.pi)) - math.pi for np0 in nn_phis), key=abs)
            sdd = math.degrees(sd)
            vs.append(round(sdd, 1))
            all_abs.append(abs(sdd))
            all_signed.append(sdd)
        per_v.append(vs)
    # Check handedness: do ALL 12 vertices have the same sign of alpha (chiral I)?
    # Check mean of signed angles per vertex
    v_means = [float(np.mean(x)) for x in per_v]
    return {
        "per_vertex_sdiff_deg": per_v,
        "abs_sdiff_mean": float(np.mean(all_abs)),
        "abs_sdiff_std": float(np.std(all_abs)),
        "abs_sdiff_min_max": [float(np.min(all_abs)), float(np.max(all_abs))],
        "signed_sdiff_vertex_means": [round(x, 1) for x in v_means],
    }


def main():
    out = {}
    # High-precision baseline check with n_quad=12 vs n_quad=18 for m=5 uniform
    e5_u12, a5_u12, verts, e1s, e2s = optimize_12_angles(5, n_quad=12, lock_uniform=True)
    e5_u18, a5_u18, _, _, _ = optimize_12_angles(5, n_quad=18, lock_uniform=True)
    print(f"m=5 uniform quad check: nq=12 -> {e5_u12:.8f} (a={math.degrees(a5_u12[0]):.1f}°), nq=18 -> {e5_u18:.8f} (a={math.degrees(a5_u18[0]):.1f}°)")

    # Optimize all 12 independent angles for m = 1..6!
    print("\n=== TRUE 12-ANGLE GLOBAL GROUND STATE E_12v*(m) / (Y R^2) (n_quad=10, 8 restarts) ===")
    res_m = {}
    for m in [1, 2, 3, 4, 5, 6]:
        n_rest = 10 if m <= 3 else 6
        e, a, verts, e1s, e2s = optimize_12_angles(m, n_quad=10, n_restarts=n_rest, seed=100 + m)
        # Re-evaluate winner at n_quad=16 for exact energy!
        arm_phis_deg = [360.0 * j / m for j in range(m)]
        xi, wi = np.polynomial.legendre.leggauss(16)
        x0 = math.cos(THETA_C)
        xs = 0.5 * (1.0 - x0) * xi + 0.5 * (1.0 + x0)
        ws = 0.5 * (1.0 - x0) * wi
        pl, ql = [], []
        for i in range(12):
            p, q = build_vertex_arm_pts(verts[i], e1s[i], e2s[i], [math.radians(x) for x in arm_phis_deg], float(a[i]), xs, ws)
            pl.append(p); ql.append(q)
        pts = np.vstack(pl); qs = np.concatenate(ql)
        u = 0.5 * (1.0 - np.clip(pts @ pts.T, -1.0, 1.0))
        e_hi = (math.pi / 72.0) * float(qs @ chi_vec(u) @ qs)
        ang_info = analyze_angles(verts, e1s, e2s, arm_phis_deg, a)
        # Compare uniform locked angle (for m=5 exact, for others arbitrary frame)
        res_m[m] = {"E_YR2": e_hi, "alphas_deg": [round(math.degrees(x), 2) for x in a], "angles": ang_info}
        print(f"  m={m}: E*={e_hi:.8f} | |alpha_v|={ang_info['abs_sdiff_mean']:4.1f}+-{ang_info['abs_sdiff_std']:4.1f}° "
              f"[{ang_info['abs_sdiff_min_max'][0]:.1f},{ang_info['abs_sdiff_min_max'][1]:.1f}] | v0..3={ang_info['per_vertex_sdiff_deg'][:4]}", flush=True)
    out["global_12angle_sym"] = {str(k): v for k, v in res_m.items()}

    # Test m=5 profile locked vs unlocked (did unlocking break I symmetry?)
    print(f"  m=5 check: locked I-sym E={e5_u18:.8f} (a={math.degrees(a5_u18[0]):.1f}°), unlocked 12-angle E={res_m[5]['E_YR2']:.8f}")
    # Also print full m=5 profile locked I-sym (0..36 deg, step 3 deg)
    prof5 = []
    xi, wi = np.polynomial.legendre.leggauss(16)
    x0 = math.cos(THETA_C)
    xs = 0.5 * (1.0 - x0) * xi + 0.5 * (1.0 + x0)
    ws = 0.5 * (1.0 - x0) * wi
    phis5 = [math.radians(72.0 * j) for j in range(5)]
    for deg in np.arange(0.0, 36.1, 3.0):
        pl, ql = [], []
        for i in range(12):
            p, q = build_vertex_arm_pts(verts[i], e1s[i], e2s[i], phis5, math.radians(float(deg)), xs, ws)
            pl.append(p); ql.append(q)
        pts = np.vstack(pl); qs = np.concatenate(ql)
        u = 0.5 * (1.0 - np.clip(pts @ pts.T, -1.0, 1.0))
        e = (math.pi / 72.0) * float(qs @ chi_vec(u) @ qs)
        prof5.append({"alpha_deg": float(deg), "E_YR2": e})
    # Fine 0.5-deg min for m=5
    fine5 = []
    for deg in np.arange(18.0, 24.1, 0.5):
        pl, ql = [], []
        for i in range(12):
            p, q = build_vertex_arm_pts(verts[i], e1s[i], e2s[i], phis5, math.radians(float(deg)), xs, ws)
            pl.append(p); ql.append(q)
        pts = np.vstack(pl); qs = np.concatenate(ql)
        u = 0.5 * (1.0 - np.clip(pts @ pts.T, -1.0, 1.0))
        fine5.append((float(deg), (math.pi / 72.0) * float(qs @ chi_vec(u) @ qs)))
    a5_star, e5_star = min(fine5, key=lambda t: t[1])
    print(f"  m=5 fine I-sym min: alpha*={a5_star:.1f} deg, E*={e5_star:.8f}, E(0)={prof5[0]['E_YR2']:.8f} ({prof5[0]['E_YR2']/e5_star:.2f}x), E(36)={prof5[-1]['E_YR2']:.8f} ({prof5[-1]['E_YR2']/e5_star:.2f}x)")
    out["m5_I_sym_profile"] = prof5
    out["m5_I_sym_min"] = {"alpha_star_deg": a5_star, "E_star_YR2": e5_star}

    # Test m=2 bent 144° vs straight 180°, and m=3 72/144/144 vs 120/120/120 with ALL 12 angles optimized!
    print("\n=== 12-ANGLE BENT vs STRAIGHT (m=2) AND CRYSTALLOGRAPHIC vs SYMMETRIC (m=3) ===")
    shapes = {}
    for label, phis in [
        ("m2_180", [0.0, 180.0]),
        ("m2_144", [0.0, 144.0]),
        ("m2_120", [0.0, 120.0]),
        ("m3_120_120_120", [0.0, 120.0, 240.0]),
        ("m3_72_144_144", [0.0, 72.0, 216.0]),
    ]:
        e, a, verts, e1s, e2s = optimize_12_angles(len(phis), arm_phis_deg=phis, n_quad=10, n_restarts=8, seed=200 + len(label))
        pl, ql = [], []
        for i in range(12):
            p, q = build_vertex_arm_pts(verts[i], e1s[i], e2s[i], [math.radians(x) for x in phis], float(a[i]), xs, ws)
            pl.append(p); ql.append(q)
        pts = np.vstack(pl); qs = np.concatenate(ql)
        u = 0.5 * (1.0 - np.clip(pts @ pts.T, -1.0, 1.0))
        eh = (math.pi / 72.0) * float(qs @ chi_vec(u) @ qs)
        shapes[label] = {"E_YR2": eh, "angles": analyze_angles(verts, e1s, e2s, phis, a)}
        print(f"  {label:<16}: E*={eh:.8f} | |alpha_v|={shapes[label]['angles']['abs_sdiff_mean']:4.1f}+-{shapes[label]['angles']['abs_sdiff_std']:4.1f}°")
    out["shape_comparison_12angle"] = shapes

    # Exact 12-vertex crossovers using TRUE 12-angle ground states!
    print("\n=== TRUE 12-ANGLE CROSSOVERS R_c/a, N_c (zero free parameters!) ===")
    cross = []
    for m1, m2 in [(1, 2), (2, 3), (3, 4), (3, 5), (4, 5), (5, 6)]:
        dE = res_m[m1]["E_YR2"] - res_m[m2]["E_YR2"]
        dRS = C_RS_12 * math.log(m2 / m1)
        Ra_c = dRS / dE if dE > 0 else float("inf")
        N_c = (8.0 * math.pi / math.sqrt(3.0)) * Ra_c * Ra_c if dE > 0 else float("inf")
        cross.append({"transition": f"{m1}->{m2}", "dE_YR2": dE, "dRS_coef": dRS, "Ra_c": Ra_c, "N_c": N_c})
        print(f"  m={m1}->{m2}: dE={dE:+.6e}, dRS={dRS:.6e}*(a/R) => R_c/a={Ra_c:7.2f}, N_c={N_c:11.0f}")
    out["crossovers_12angle"] = cross

    # Check m*(N) across N = 50..1e8
    print("\n=== TRUE 12-ANGLE CONTINUUM m*(N) ===")
    m_star_N = []
    for N in [50, 100, 500, 1000, 2000, 3000, 4352, 5792, 9912, 20000, 35000, 50000, 100000, 1000000, 30000000]:
        Ra = math.sqrt(math.sqrt(3.0) * N / (8.0 * math.pi))
        bm = min(range(1, 7), key=lambda m: res_m[m]["E_YR2"] + (C_RS_12 / Ra) * math.log(m))
        m_star_N.append({"N": N, "Ra": Ra, "m_star": bm})
        print(f"  N={N:9d} (R/a={Ra:7.2f}): m*={bm}")
    out["m_star_of_N"] = m_star_N

    # Also test discrete BNT at N=972, 1382, 2502, 4352, 5792, 9912 using the TRUE 12-angle optimal orientations!
    print("\n=== DISCRETE BNT AT TRUE 12-ANGLE OPTIMAL ORIENTATIONS (varying E_d_BNT / Ya^2) ===")
    disc = {}
    for N in [972, 1382, 2502, 4352, 5792, 9912]:
        Ra = math.sqrt(math.sqrt(3.0) * N / (8.0 * math.pi))
        ebare = C0_BNT * Ra * Ra / 12.0
        d = (3.0 / math.pi) / Ra
        cands = []
        for m in [1, 2, 3, 5]:
            alphas_m = [math.radians(a) for a in res_m[m]["alphas_deg"]]
            if m == 5:
                alphas_m = [math.radians(a5_star)] * 12
            phis = [2.0 * math.pi * j / m for j in range(m)]
            ks = [1, 2] if m == 5 else ([1, 2, 3] if m == 3 else ([1, 2, 3, 4] if m == 2 else [1, 2, 3, 4]))
            for k in ks:
                nd_v = m * k
                if nd_v > (12 if N >= 5000 else (10 if N >= 2500 else 6)):
                    continue
                x0 = np.linspace(0.05, min(0.32, 0.07 * k + 0.05), k)
                def obj(x):
                    if np.any(x < 0.02) or np.any(x > 0.65):
                        return 1e6
                    xs_s = np.sort(x)
                    if k > 1 and np.any(np.diff(xs_s) < 0.02):
                        return 1e6
                    pl = [verts.copy()]
                    ql = [np.ones(12)]
                    for j in range(m):
                        for th in xs_s:
                            if th <= 0.5 * d:
                                continue
                            pm = np.array([sphere_point(verts[i], e1s[i], e2s[i], th - 0.5 * d, phis[j] + alphas_m[i]) for i in range(12)])
                            pp = np.array([sphere_point(verts[i], e1s[i], e2s[i], th + 0.5 * d, phis[j] + alphas_m[i]) for i in range(12)])
                            pl.append(pm); ql.append(-np.ones(12))
                            pl.append(pp); ql.append(np.ones(12))
                    pts_d = np.vstack(pl); qs_d = np.concatenate(ql)
                    _, e_el, _ = bnt_energy_over_YR2(pts_d, qs_d, Ra, 0.0)
                    return e_el * Ra * Ra / 12.0
                r = minimize(obj, x0, method="Nelder-Mead", options={"maxiter": 180, "xatol": 2e-3, "fatol": 1e-4})
                cands.append((m, k, nd_v, float(r.fun), [round(math.degrees(v), 2) for v in np.sort(r.x)]))
        wins = {}
        for ed in [-0.03, -0.01, 0.0, 0.005, 0.01, 0.02, 0.04]:
            best = (0, 0, 0, ebare, [])
            for c in cands:
                et = c[3] + ed * c[2]
                if et < best[3]:
                    best = (c[0], c[1], c[2], et, c[4])
            wins[str(ed)] = {"m": best[0], "k": best[1], "Nd_vtx": best[2], "dE": best[3] - ebare, "r_deg": best[4]}
        print(f"  N={N:4d} (R/a={Ra:5.2f}): " + "  ".join(f"Ed={ed:+.3f}:m={wins[str(ed)]['m']}(k={wins[str(ed)]['k']})" for ed in [-0.03, 0.0, 0.005, 0.02, 0.04]), flush=True)
        # Save best per m at Ed=+0.005
        bp = {}
        for m in [1, 2, 3, 5]:
            sub = [c for c in cands if c[0] == m]
            if sub:
                b = min(sub, key=lambda c: c[3] + 0.005 * c[2])
                bp[str(m)] = {"k": b[1], "Nd_vtx": b[2], "E_el": b[3], "dE_at_005": b[3] + 0.005 * b[2] - ebare, "r_deg": b[4]}
        disc[str(N)] = {"Ra": Ra, "E_bare": ebare, "winners": wins, "best_per_m_Ed005": bp}
    out["discrete_bnt_12angle"] = disc

    with open(".tmp/PC-015712/bnt_12angle_opt.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved .tmp/PC-015712/bnt_12angle_opt.json")


if __name__ == "__main__":
    main()
