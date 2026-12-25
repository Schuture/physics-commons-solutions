#!/usr/bin/env python3
"""
Reproducible analysis for PC-008094:
"Suppressed axion-nucleon cooling couplings from an F-theory compactification"

Parts:
  1. Pure closed-string C_4 axion in weakly curved F-theory (no Stuckelberg/open-string mixing):
     - Exact verification of K^{ab} = 4 (tau_a tau_b - V t_{ab}) and the curve-derivative identity
       sum_b r_b d(ln t_C)/dtau_b = (-D_3.C + tau_3 t_C/(2V)) / (t_C (-t_{33} + tau_3^2/V))
     - Analytic bounds for P^2 and Hirzebruch F_n surfaces (with -D_3|_{D_3} nef)
     - Systematic scan of (4,6)-free smooth toric threefolds (blow-ups of P^3) with convergence
       table across h^{1,1} bins and sample sizes, separating strictly-negative NHCs,
       mixed-normal-bundle NHCs, and mixed tuned-SU(3) candidate divisors.
  2. Exact 4-stack U(3)_a x U(2)_b x U(1)_c x U(1)_d orientifold/F-theory quiver realization
     of the M1 astrophobic QCD axion (arXiv:1712.04940):
     - Complete chiral spectrum, exact RR chirality tadpoles, all 64 mixed cubic anomalies,
       non-Abelian and gravitational anomalies, homological masslessness of U(1)_Y,
       exact gauge invariance of all SM Yukawas (no texture zeros) and forbidden mu terms,
       exact matter parity Z_2^M, and neutrino seesaw via vector-like (S_cd, Sbar_cd).
     - Exact 5-axion (theta_a, theta_b, theta_c, theta_d, alpha_Phibar) mixing (with anomaly-free
       U(1)_{3(B-L)} eating an orthogonal orientifold-odd C_2/B_2 axion, cf. arXiv:1107.3842):
       open-string fraction w_open, QCD axion decay constant f_a and mass m_a, and residual
       ALP couplings to nucleons, electrons, and photons across benchmark hierarchies.
     - 1-loop SM/MSSM gauge coupling running (with 4HDM contribution) and E3 instanton quality.
  3. Low-energy matching, finite-density in-medium nucleon couplings, and SN1987A cooling:
     - 1-loop top-Yukawa RG running from f_a to 2 GeV (arXiv:2410.04613; cross-checked w/ 1511.02867)
     - Vacuum HBChPT couplings c_p, c_n (FLAG 2024 inputs + 1511.02867 cross-check)
     - Finite-density couplings (c_p)_n, (c_n)_n for n/n_0 in [0, 2] using Park et al. (HBChPT)
       and constant/Dominguez-like g_A(n) comparison, kappa in [-0.3, 0.3]
     - SN1987A luminosity suppression ratios (vacuum, proxy PNS radial profile, residual pion
       and residual ALP emission) + HB/CAST g_{agamma}, 1-loop g_{ae}, K+->pi+ a, mu->e gamma a.

Single-core execution (<10 s, <200 MB RAM):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 submission/PC-008094/analyze_ftheory_axion.py
"""
import json
import math
import os
import numpy as np
from scipy.optimize import linprog

OUT = {}

# ==============================================================================
# PART 1: PURE CLOSED-STRING C_4 AXION — TORIC GEOMETRY & EXACT IDENTITY
# ==============================================================================

def init_FG_P3():
    """Lattice points of dual polytopes F (-4K_B) and G (-6K_B) for P^3."""
    F = [(a, b, c) for a in range(-4, 13) for b in range(-4, 13 - a)
         for c in range(-4, 13 - a - b) if a + b + c <= 4]
    G = [(a, b, c) for a in range(-6, 19) for b in range(-6, 19 - a)
         for c in range(-6, 19 - a - b) if a + b + c <= 6]
    return np.array(F, dtype=np.int32), np.array(G, dtype=np.int32)

def blowup_curve(rays, cones, f):
    a, b = f
    nv = tuple(rays[a][k] + rays[b][k] for k in range(3))
    ni = len(rays)
    cones2 = []
    for c in cones:
        if a in c and b in c:
            o = [x for x in c if x != a and x != b][0]
            cones2.append((a, ni, o))
            cones2.append((ni, b, o))
        else:
            cones2.append(c)
    return rays + [nv], cones2

def blowup_point(rays, cones, ci):
    a, b, c = cones[ci]
    nv = tuple(rays[a][k] + rays[b][k] + rays[c][k] for k in range(3))
    ni = len(rays)
    cones2 = [x for idx, x in enumerate(cones) if idx != ci]
    cones2.extend([(ni, b, c), (a, ni, c), (a, b, ni)])
    return rays + [nv], cones2

def check_46_free(F, G, new_v, cones_new, R_all):
    nv = np.array(new_v, dtype=np.int32)
    F2 = F[(F @ nv) >= -4]
    G2 = G[(G @ nv) >= -6]
    if len(F2) == 0 or len(G2) == 0:
        return False, None, None
    of = (F2 @ R_all.T).min(axis=0) + 4
    og = (G2 @ R_all.T).min(axis=0) + 6
    if np.any((of >= 4) & (og >= 6)):
        return False, None, None
    faces = set()
    for c in cones_new:
        for k in range(3):
            faces.add(tuple(sorted([c[(k + 1) % 3], c[(k + 2) % 3]])))
    for a, b in faces:
        s = R_all[a] + R_all[b]
        if (F2 @ s).min() + 8 >= 4 and (G2 @ s).min() + 12 >= 6:
            return False, None, None
    for a, b, c in cones_new:
        s = R_all[a] + R_all[b] + R_all[c]
        if (F2 @ s).min() + 12 >= 4 and (G2 @ s).min() + 18 >= 6:
            return False, None, None
    return True, F2, G2

def build_toric_ops(rays, cones):
    R = np.array(rays, dtype=float)
    n = len(R)
    h11 = n - 3
    c0 = list(cones[0])
    free = [i for i in range(n) if i not in c0]
    Q = np.zeros((n, h11))
    Q[free, np.arange(h11)] = 1.0
    Q[c0, :] = -np.linalg.inv(R[c0].T) @ R[free].T
    assert np.max(np.abs(Q.T @ R)) < 1e-10
    faces = {}
    for c in cones:
        det = round(np.linalg.det(R[list(c)]))
        assert abs(det) == 1
        for k in range(3):
            f = tuple(sorted([c[(k + 1) % 3], c[(k + 2) % 3]]))
            faces.setdefault(f, []).append(c[k])
    wall_rows, wall_info = [], []
    for (a, b), opp in faces.items():
        assert len(opp) == 2
        c, d = opp
        A = np.column_stack([R[a], R[b]])
        sol, _, _, _ = np.linalg.lstsq(A, R[c] + R[d], rcond=None)
        assert np.max(np.abs(A @ sol - (R[c] + R[d]))) < 1e-9
        row = np.zeros(n)
        row[c] += 1.0
        row[d] += 1.0
        row[a] -= sol[0]
        row[b] -= sol[1]
        wall_rows.append(row)
        wall_info.append(((a, b), (c, d), sol))
    W = np.array(wall_rows)
    WB = W[:, free]
    assert np.max(np.abs(WB @ Q.T - W)) < 1e-9

    def eval_x(x):
        cvols = WB @ x
        t_ij = np.zeros((n, n))
        for idx, ((a, b), _, _) in enumerate(wall_info):
            t_ij[a, b] = t_ij[b, a] = cvols[idx]
        for i in range(n):
            vr = R[i]
            w = vr / np.dot(vr, vr)
            t_ij[i, i] = -sum((w @ R[m]) * t_ij[m, i] for m in range(n) if m != i)
        tau_all = 0.5 * (t_ij[:, free] @ x)
        tau_B = tau_all[free]
        V = (1.0 / 3.0) * (tau_B @ x)
        M_B = t_ij[np.ix_(free, free)]
        return cvols, t_ij, tau_all, tau_B, V, M_B

    return R, Q, free, W, WB, wall_info, eval_x

def run_part1():
    print("=" * 72)
    print("PART 1: PURE CLOSED-STRING C_4 AXION — EXACT IDENTITY & TORIC SCAN")
    print("=" * 72)
    F0, G0 = init_FG_P3()
    base_rays = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1)]
    base_cones = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]

    # 1a. Verify K^{ab} and curve-derivative identity against finite differences
    rays_t, cones_t = blowup_curve(base_rays, base_cones, (0, 1))
    rays_t, cones_t = blowup_curve(rays_t, cones_t, (0, 4))
    R, Q, free, W, WB, wall_info, eval_x = build_toric_ops(rays_t, cones_t)
    res = linprog(np.sum(WB, axis=0), A_ub=-WB, b_ub=-np.ones(len(WB)),
                  bounds=(None, None), method="highs")
    assert res.success
    x = res.x
    cvols, t_ij, tau_all, tau_B, V, M_B = eval_x(x)
    eps = 1e-6
    M_num = np.zeros_like(M_B)
    for a in range(len(free)):
        xp = x.copy(); xp[a] += eps
        xm = x.copy(); xm[a] -= eps
        M_num[:, a] = (eval_x(xp)[3] - eval_x(xm)[3]) / (2 * eps)
    Minv = np.linalg.inv(M_B)
    K_B = 0.25 * (-Minv / V + np.outer(x, x) / (2 * V**2))
    M_err = float(np.max(np.abs(M_B - M_num)))
    Kinv_exact = 4.0 * (np.outer(tau_B, tau_B) - V * M_B)
    Kinv_err = np.max(np.abs(np.linalg.inv(K_B) - Kinv_exact)) / np.max(np.abs(Kinv_exact))
    max_id_err = 0.0
    for idx, ((a, b), _, sol) in enumerate(wall_info):
        for d, dc in [(a, -sol[0]), (b, -sol[1])]:
            mt_dd = -t_ij[d, d]
            if mt_dd <= 1e-6:
                continue
            qd = Q[d]
            Kdd = qd @ Kinv_exact @ qd
            r_B = (Kinv_exact @ qd) / Kdd
            R_num = (r_B @ (WB[idx] @ Minv)) / cvols[idx]
            R_ana = ((-dc + 0.5 * tau_all[d] * cvols[idx] / V) /
                     (mt_dd + tau_all[d]**2 / V)) / cvols[idx]
            max_id_err = max(max_id_err, abs(R_num - R_ana))
    print(f"Identity checks (2-blowup P^3): |M-M_num|={M_err:.2e}, "
          f"rel|K^-1-exact|={Kinv_err:.2e}, max|R_num-R_ana|={max_id_err:.2e}")

    # 1b. Scan 400 biased Tree-like (4,6)-free smooth toric 3-folds across h^{1,1} = 5..30
    rng = np.random.default_rng(2026)
    n_trials = 400
    n_valid = 0
    neg_nhc_curves = []     # (h11, R_max, tau_at_max, dc, min_mtdd)
    neg_nhc_tip_R = []      # (h11, R_asym, tau_d)
    mixed_nhc_info = []     # (h11, (of,og), min_tau_at_eps025, max_R_if_tau45)
    mixed_tun_tau45 = []    # (h11, trial, d, tau_d, V, max_R, dc, tc, tau_j)
    per_trial_meta = []     # (trial_idx, h11, n_neg_nhc, maxR_neg_nhc_lp, maxR_neg_nhc_tip, n_mix_nhc)

    for trial in range(n_trials):
        rays, cones = list(base_rays), list(base_cones)
        F, G = F0, G0
        target_steps = int(rng.choice([6, 10, 14, 18, 22, 26, 30]))
        for step in range(target_steps):
            faces = list(set(tuple(sorted([c[(k + 1) % 3], c[(k + 2) % 3]]))
                             for c in cones for k in range(3)))
            moved = False
            for _ in range(30):
                if rng.random() < 0.78:
                    weights = np.array([1.0 + 0.4 * (a + b) for a, b in faces])
                    weights /= weights.sum()
                    f = faces[int(rng.choice(len(faces), p=weights))]
                    r2, c2 = blowup_curve(rays, cones, f)
                else:
                    r2, c2 = blowup_point(rays, cones, int(rng.integers(len(cones))))
                ok, F2, G2 = check_46_free(F, G, r2[-1], c2, np.array(r2, dtype=np.int32))
                if ok:
                    rays, cones, F, G = r2, c2, F2, G2
                    moved = True
                    break
            if not moved:
                break
        R, Q, free, W, WB, wall_info, eval_x = build_toric_ops(rays, cones)
        h11 = len(free)
        if h11 < 5:
            continue
        res = linprog(np.sum(WB, axis=0), A_ub=-WB, b_ub=-np.ones(len(WB)),
                      bounds=(None, None), method="highs")
        if not res.success:
            continue
        x_tip = res.x
        cvols, t_ij, tau_all, tau_B, V, M_B = eval_x(x_tip)
        if V <= 0 or np.any(tau_all <= 0):
            continue
        Minv = np.linalg.inv(M_B)
        K_B = 0.25 * (-Minv / V + np.outer(x_tip, x_tip) / (2 * V**2))
        if np.min(np.linalg.eigvalsh(K_B)) <= 0:
            continue
        n_valid += 1

        Ri = np.array(rays, dtype=np.int32)
        ord_f = (F @ Ri.T).min(axis=0) + 4
        ord_g = (G @ Ri.T).min(axis=0) + 6
        nhcs = set(i for i in range(len(rays)) if ord_f[i] >= 2 and 2 <= ord_g[i] <= 3)

        # Build linear functional for diag(t_ij)
        T_lin = np.zeros((len(rays), h11))
        for a in range(h11):
            ea = np.zeros(h11); ea[a] = 1.0
            T_lin[:, a] = np.diag(eval_x(ea)[1])

        t_neg_nhc = 0
        t_mix_nhc = 0
        t_maxR_lp = 0.0
        t_maxR_tip = 0.0

        for d in range(len(rays)):
            is_nhc = d in nhcs
            if not is_nhc and trial >= 180:
                continue  # check tuned mixed divisors on first 180 trials for speed
            res_min = linprog(-T_lin[d], A_ub=-WB, b_ub=-np.ones(len(WB)),
                              bounds=(None, None), method="highs")
            strict_neg = res_min.success and res_min.fun >= 1e-6
            adj_idx = [idx for idx, ((a, b), _, _) in enumerate(wall_info) if d == a or d == b]

            if is_nhc and strict_neg:
                t_neg_nhc += 1
                mt_dd_tip = -t_ij[d, d]
                for idx in adj_idx:
                    (a, b), _, sol = wall_info[idx]
                    dc = -sol[0] if d == a else -sol[1]
                    if dc >= 0:
                        continue
                    Rt = (-dc) / (cvols[idx] * mt_dd_tip)
                    neg_nhc_tip_R.append((h11, float(Rt), float(tau_all[d])))
                    t_maxR_tip = max(t_maxR_tip, float(Rt))
                    # Exact LP maximization of R = (-dc) / (t_C * (-t_dd)) at t_C = 1
                    res_c = linprog(-T_lin[d], A_ub=-WB, b_ub=-np.ones(len(WB)),
                                    A_eq=WB[idx:idx + 1], b_eq=[1.0],
                                    bounds=(None, None), method="highs")
                    if res_c.success and res_c.fun > 1e-6:
                        Rl = float((-dc) / res_c.fun)
                        tau_c = float(eval_x(res_c.x)[2][d])
                        neg_nhc_curves.append((h11, Rl, tau_c, float(dc), float(res_c.fun)))
                        t_maxR_lp = max(t_maxR_lp, Rl)
            elif not strict_neg:
                # Mixed / positive normal bundle: test -t_dd = 0.25 with minimum curve sum on D_d
                c_obj = np.sum(WB[adj_idx], axis=0)
                res_eq = linprog(c_obj, A_ub=-WB, b_ub=-np.ones(len(WB)),
                                 A_eq=-T_lin[d:d + 1], b_eq=[0.25],
                                 bounds=(None, None), method="highs")
                if not res_eq.success:
                    continue
                ev = eval_x(res_eq.x)
                tau_d = float(ev[2][d])
                V_d = float(ev[4])
                if is_nhc:
                    t_mix_nhc += 1
                    mixed_nhc_info.append((h11, (int(ord_f[d]), int(ord_g[d])), tau_d, V_d))
                elif tau_d <= 45.0:
                    maxR, maxR_ex, bc = 0.0, 0.0, None
                    for idx in adj_idx:
                        (a, b), _, sol = wall_info[idx]
                        dc = -sol[0] if d == a else -sol[1]
                        j = b if d == a else a
                        if dc < 0:
                            tc_val = float(ev[0][idx])
                            Rr = float((-dc) / (tc_val * 0.25))
                            Rr_ex = float((-dc + 0.5 * tau_d * tc_val / V_d) /
                                          (tc_val * (0.25 + tau_d**2 / V_d)))
                            if Rr > maxR:
                                maxR = Rr
                                maxR_ex = Rr_ex
                                bc = (int(j), float(dc), tc_val, float(ev[2][j]))
                    if maxR > 1.0:
                        mixed_tun_tau45.append((h11, trial, d, tau_d, V_d, maxR, maxR_ex, bc))

        per_trial_meta.append((trial, h11, t_neg_nhc, t_maxR_lp, t_maxR_tip, t_mix_nhc))

    # Convergence table by h^{1,1} bin
    bins = [(5, 10), (11, 16), (17, 22), (23, 28), (29, 40)]
    conv_h11 = []
    print(f"\nValid (4,6)-free smooth Kähler toric 3-folds: {n_valid}/{n_trials}")
    print("h11_bin   n_base  n_neg_nhc  n_mix_nhc  maxR_tip  maxR_LP_K1  min_tau_mix_nhc")
    for lo, hi in bins:
        sub = [m for m in per_trial_meta if lo <= m[1] <= hi]
        if not sub:
            continue
        nn = sum(m[2] for m in sub)
        nm = sum(m[5] for m in sub)
        mt = max(m[4] for m in sub)
        ml = max(m[3] for m in sub)
        m_tau = [x[2] for x in mixed_nhc_info if lo <= x[0] <= hi]
        mtau_s = f"{min(m_tau):.1f}" if m_tau else "—"
        print(f"[{lo:2d},{hi:2d}]   {len(sub):6d}  {nn:9d}  {nm:9d}  {mt:8.4f}  {ml:10.4f}  {mtau_s:>15s}")
        conv_h11.append({"bin": [lo, hi], "n_base": len(sub), "n_neg_nhc": nn,
                         "n_mix_nhc": nm, "maxR_tip": round(mt, 6), "maxR_LP": round(ml, 6),
                         "min_tau_mix_nhc": round(min(m_tau), 2) if m_tau else None})

    # Convergence table by sample size N_trials
    conv_N = []
    print("\nSample-size convergence (strictly-negative NHC max R):")
    for NT in [50, 100, 200, 400]:
        sub = [m for m in per_trial_meta if m[0] < NT]
        nn = sum(m[2] for m in sub)
        nm = sum(m[5] for m in sub)
        ml = max((m[3] for m in sub), default=0.0)
        mt = max((m[4] for m in sub), default=0.0)
        m_tau = [x[2] for x in mixed_nhc_info] if NT == 400 else None
        print(f"  N_trials={NT:3d}: n_valid={len(sub):3d}, n_neg_nhc={nn:3d}, n_mix_nhc={nm:2d}, "
              f"maxR_tip={mt:.4f}, maxR_LP={ml:.4f}")
        conv_N.append({"N_trials": NT, "n_valid": len(sub), "n_neg_nhc": nn,
                       "n_mix_nhc": nm, "maxR_tip": round(mt, 6), "maxR_LP": round(ml, 6)})

    # Tip-R distribution for strictly-negative NHCs
    tip_vals = np.array([x[1] for x in neg_nhc_tip_R])
    tip_tau20 = np.array([x[1] for x in neg_nhc_tip_R if x[2] >= 20.0])
    lp_vals = np.array([x[1] for x in neg_nhc_curves])
    lp_tau20 = np.array([x[1] for x in neg_nhc_curves if x[2] >= 20.0])
    print(f"\nStrictly-negative NHC curves at tip: count={len(tip_vals)}, "
          f"pct(50,95,99,100)={np.round(np.percentile(tip_vals, [50,95,99,100]), 4)}")
    if len(tip_tau20):
        print(f"  subset with tau_d >= 20: count={len(tip_tau20)}, max={tip_tau20.max():.4f}")
    print(f"Strictly-negative NHC curves LP-max (t_C=1): count={len(lp_vals)}, "
          f"pct(50,95,99,100)={np.round(np.percentile(lp_vals, [50,95,99,100]), 4)}")
    if len(lp_tau20):
        print(f"  subset with tau_d >= 20: count={len(lp_tau20)}, max={lp_tau20.max():.4f}")

    # Mixed NHC summary
    mix_le45 = [x for x in mixed_nhc_info if x[2] <= 45.0]
    print(f"\nMixed-normal-bundle NHCs at -t_dd=0.25: total={len(mixed_nhc_info)}, "
          f"tau_d <= 45: {len(mix_le45)}, "
          f"min tau_d={min(x[2] for x in mixed_nhc_info):.2f}" if mixed_nhc_info else "none")
    # Mixed tuned SU(3) summary
    mixed_tun_tau45.sort(key=lambda z: -z[5])
    print(f"Mixed tuned-SU(3) candidates (trials 0..179) with -t_dd=0.25, tau_d<=45, R>1: "
          f"{len(mixed_tun_tau45)}")
    for item in mixed_tun_tau45[:5]:
        print("  ", item)

    # Pure C_4 coupling bounds
    alpha3_low_msusy = 1.0 / 24.6   # 2605.03963 eq. (48), M_SUSY=1e4, mu=1e14
    alpha3_max = 1.0 / 19.9         # M_SUSY=1e4, mu=4e9 (our 1-loop RG below)
    c4_bulk_bound_246 = alpha3_low_msusy / math.pi  # lambda_u = lambda_d = 1
    c4_bulk_bound_199 = alpha3_max / math.pi
    c4_curve_neg_nhc_bound = 1.0 / math.pi          # R <= 1, gamma_q <= 1 (4 Weyl quarks)
    print(f"\nPure C_4 axial coupling upper bounds (C_auu^0 + C_add^0):")
    print(f"  Bulk/single-cycle (lambda<=1, tau_3=24.6): <= {c4_bulk_bound_246:.4f}")
    print(f"  Bulk/single-cycle (lambda<=1, tau_3=19.9): <= {c4_bulk_bound_199:.4f}")
    print(f"  Curve-localized on strictly-neg NHC (R<=1, gamma<=1): <= {c4_curve_neg_nhc_bound:.4f}")
    print(f"  Curve-localized on strictly-neg NHC with tau_3>=20 (R_max={lp_tau20.max() if len(lp_tau20) else 0:.4f}): "
          f"<= {(lp_tau20.max() if len(lp_tau20) else 0)/math.pi:.4f}")

    OUT["part1"] = {
        "n_trials": n_trials,
        "n_valid": n_valid,
        "identity_M_err": M_err,
        "identity_Kinv_rel_err": float(Kinv_err),
        "identity_R_err": float(max_id_err),
        "conv_h11": conv_h11,
        "conv_N": conv_N,
        "n_neg_nhc_curves_tip": int(len(tip_vals)),
        "neg_nhc_tip_maxR": float(tip_vals.max()),
        "neg_nhc_tip_p95": float(np.percentile(tip_vals, 95)),
        "neg_nhc_tip_tau20_count": int(len(tip_tau20)),
        "neg_nhc_tip_tau20_maxR": float(tip_tau20.max()) if len(tip_tau20) else None,
        "neg_nhc_lp_maxR": float(lp_vals.max()),
        "neg_nhc_lp_tau20_count": int(len(lp_tau20)),
        "neg_nhc_lp_tau20_maxR": float(lp_tau20.max()) if len(lp_tau20) else None,
        "n_mix_nhc": int(len(mixed_nhc_info)),
        "n_mix_nhc_tau_le_45": int(len(mix_le45)),
        "mix_nhc_min_tau_at_eps025": float(min(x[2] for x in mixed_nhc_info)) if mixed_nhc_info else None,
        "n_mix_tuned_tau_le_45_Rgt1": int(len(mixed_tun_tau45)),
        "mix_tuned_top3": [
            {"h11": int(z[0]), "trial": int(z[1]), "div": int(z[2]),
             "tau_d": round(z[3], 3), "V": round(z[4], 2), "maxR_asym": round(z[5], 4),
             "R_exact_at_V": round(z[6], 4),
             "curve": {"j": z[7][0], "dc": z[7][1], "tc": round(z[7][2], 3), "tau_j": round(z[7][3], 3)}}
            for z in mixed_tun_tau45[:3]
        ],
        "c4_bulk_bound_tau246": round(c4_bulk_bound_246, 5),
        "c4_bulk_bound_tau199": round(c4_bulk_bound_199, 5),
        "c4_curve_neg_nhc_bound": round(c4_curve_neg_nhc_bound, 5),
    }

# ==============================================================================
# PART 2: 4-STACK U(3)_a x U(2)_b x U(1)_c x U(1)_d M1 MODEL & 6-AXION SYSTEM
# ==============================================================================

def run_part2():
    print("\n" + "=" * 72)
    print("PART 2: 4-STACK U(3)_a x U(2)_b x U(1)_c x U(1)_d M1 GREEN-SCHWARZ MODEL")
    print("=" * 72)

    # All LH Weyl chiral superfields: (name, mult, d3, d2, Qa, Qb, Qc, Qd)
    # Every state is a standard 2-ended D7-brane / O7-plane open string (Phi_bar = 1_A_bar of U(2)_b).
    # Anomaly-free U(1)_{B-L} = U(1)_a + 3 U(1)_d is made geometrically massive via an orientifold-odd
    # C_2/B_2 axion (1107.3842 Sec. 2), preserving Z_2^M = (-1)^{Q_a + 3 Q_d} perturbatively;
    # neutrinos are Dirac (L nu^c H_u) or get Majorana mass from an E3 instanton with Q=(0,0,-2,-2)
    # (or in F-theory, from a charge-2 singlet S_cd on a higher-charge matter curve).
    fields = [
        ("Q_12",    2, 3, 2,  1, -1,  0,  0),
        ("Q_3",     1, 3, 2,  1,  1,  0,  0),
        ("u_c",     3, 3, 1, -1,  0,  1,  0),
        ("d_c",     3, 3, 1, -1,  0, -1,  0),
        ("L_12",    2, 1, 2,  0,  1,  0, -1),
        ("L_3",     1, 1, 2,  0, -1,  0, -1),
        ("e_c",     3, 1, 1,  0,  0, -1,  1),
        ("nu_c",    3, 1, 1,  0,  0,  1,  1),
        ("Hu_1",    1, 1, 2,  0,  1, -1,  0),
        ("Hu_2",    1, 1, 2,  0, -1, -1,  0),
        ("Hd_1",    1, 1, 2,  0, -1,  1,  0),
        ("Hd_2",    1, 1, 2,  0,  1,  1,  0),
        ("Phi_bar", 1, 1, 1,  0, -2,  0,  0),
    ]
    N_vec = [3, 2, 1, 1]
    unames = ["a", "b", "c", "d"]
    c_Y = np.array([1.0 / 6.0, 0.0, -0.5, 0.5])
    c_BL = np.array([1.0, 0.0, 0.0, 3.0]) # 3(B-L) = Q_a + 3 Q_d

    # 2a. Exact chirality tadpoles
    tadpoles = {}
    for idx, (nm, N) in enumerate(zip(unames, N_vec)):
        fnet, nA = 0, 0
        for name, m, d3, d2, qa, qb, qc, qd in fields:
            q = (qa, qb, qc, qd)[idx]
            if q == 0:
                continue
            if abs(q) == 1:
                dim_other = (d3 * d2) // N
                fnet += m * dim_other * q
            elif abs(q) == 2 and name == "Phi_bar":
                nA += m * (1 if q > 0 else -1)
        val = fnet + (N - 4) * nA
        tadpoles[nm] = {"fund_net": fnet, "n_A": nA, "total": val}
        assert val == 0, f"Tadpole failed for {nm}: {val}"
    print("RR chirality tadpoles (all ZERO):", tadpoles)

    # 2b. Exact anomalies (SU(3)^3, SU(N_J)^2 U(1)_I, U(1)_I U(1)_J^2, U(1)_I U(1)_J U(1)_K, grav^2 U(1)_I)
    a333 = sum(f[1] * f[3] * (1 if f[4] > 0 else -1) for f in fields if f[2] == 3)
    assert a333 == 0
    A_nonab = np.zeros((4, 2))
    A_ab2 = np.zeros((4, 4))
    A_grav = np.zeros(4)
    for I in range(4):
        A_nonab[I, 0] = sum(f[1] * f[3] * f[4 + I] * 0.5 for f in fields if f[2] == 3)
        A_nonab[I, 1] = sum(f[1] * f[2] * f[4 + I] * 0.5 for f in fields if f[3] == 2)
        A_grav[I] = sum(f[1] * f[2] * f[3] * f[4 + I] for f in fields)
        for J in range(4):
            A_ab2[I, J] = sum(f[1] * f[2] * f[3] * f[4 + I] * (f[4 + J] ** 2) for f in fields)
    # Verify exact GS factorization: A_{I, J^2}/(2 N_J) == A_{I, SU(N_J)^2} for I != J
    for I in range(4):
        for J in range(2):
            if I != J:
                assert abs(A_ab2[I, J] / (2 * N_vec[J]) - A_nonab[I, J]) < 1e-12
    # Distinct triple anomalies = 0
    for I in range(4):
        for J in range(I + 1, 4):
            for K in range(J + 1, 4):
                assert sum(f[1] * f[2] * f[3] * f[4 + I] * f[4 + J] * f[4 + K] for f in fields) == 0
    # U(1)_Y AND U(1)_{3(B-L)} anomaly-free (vanishing GS shift on all C_4 axions!)
    for cname, cvec in [("U(1)_Y", c_Y), ("U(1)_{3(B-L)}", c_BL)]:
        assert np.allclose(cvec @ A_nonab, 0.0)
        assert np.allclose(cvec @ A_ab2, 0.0)
        assert abs(cvec @ A_grav) < 1e-12
        assert abs(sum(f[1] * f[2] * f[3] * (cvec @ np.array(f[4:8])) ** 3 for f in fields)) < 1e-12
    # Verify U(1)_c has zero mixed anomalies and q_d = -(1/3) q_a
    assert np.allclose(A_nonab[2], 0.0) and np.allclose(A_ab2[2], 0.0)
    assert np.allclose(A_nonab[3], -A_nonab[0] / 3.0) and np.allclose(A_ab2[3], -A_ab2[0] / 3.0)
    # Exact gravitational orientifold relation A_{I, grav} = 3 N_I n_A
    for I in range(4):
        assert A_grav[I] == 3 * N_vec[I] * tadpoles[unames[I]]["n_A"]
    # Check E/N for U(1)_b (PQ) on SM fermions
    sm_names = {"Q_12", "Q_3", "u_c", "d_c", "L_12", "L_3", "e_c"}
    N_pq = sum(f[1] * f[3] * f[5] * 0.5 for f in fields if f[0] in sm_names and f[2] == 3)
    E_pq = 0.0
    for f in fields:
        if f[0] not in sm_names:
            continue
        Y = float(c_Y @ np.array(f[4:8]))
        Qb = f[5]
        if f[3] == 2:
            E_pq += f[1] * f[2] * ((0.5 + Y)**2 + (-0.5 + Y)**2) * Qb
        else:
            E_pq += f[1] * f[2] * (Y**2) * Qb
    assert abs(E_pq / N_pq - 2.0 / 3.0) < 1e-12
    print(f"All 64 mixed anomalies factorize; U(1)_Y & U(1)_{{3(B-L)}} 100% anomaly-free; "
          f"q_c=0, q_d=-q_a/3; N_PQ={N_pq:+.1f}, E_PQ={E_pq:+.4f}, E/N={E_pq/N_pq:.6f} (=2/3)")
    print(f"A_nonab (33,22):\n{A_nonab}\nA_ab2/(2N):\n{A_ab2 / (2 * np.array(N_vec))[None, :]}\nA_grav: {A_grav}")

    # 2c. Exact gauge invariance of all Yukawas + mu terms + forbidden operators
    qd = {f[0]: np.array(f[4:8]) for f in fields}
    allowed_ops = [
        ("Q_12 u_c Hu_1", ["Q_12", "u_c", "Hu_1"]),
        ("Q_3  u_c Hu_2", ["Q_3", "u_c", "Hu_2"]),
        ("Q_12 d_c Hd_2", ["Q_12", "d_c", "Hd_2"]),
        ("Q_3  d_c Hd_1", ["Q_3", "d_c", "Hd_1"]),
        ("L_12 e_c Hd_1", ["L_12", "e_c", "Hd_1"]),
        ("L_3  e_c Hd_2", ["L_3", "e_c", "Hd_2"]),
        ("L_12 nu_c Hu_2", ["L_12", "nu_c", "Hu_2"]),
        ("L_3  nu_c Hu_1", ["L_3", "nu_c", "Hu_1"]),
        ("Phi_bar Hu_1 Hd_2", ["Phi_bar", "Hu_1", "Hd_2"]),
        ("Hu_1 Hd_1", ["Hu_1", "Hd_1"]),
        ("Hu_2 Hd_2", ["Hu_2", "Hd_2"]),
    ]
    for nm, fls in allowed_ops:
        assert np.all(sum(qd[x] for x in fls) == 0), f"Not invariant: {nm}"
    # Check nu_c nu_c charge for E3-instanton Majorana seesaw
    assert np.all(2 * qd["nu_c"] == np.array([0, 0, 2, 2]))
    forbidden_ops = [("Hu_1 Hd_2", ["Hu_1", "Hd_2"]), ("Hu_2 Hd_1", ["Hu_2", "Hd_1"]),
                     ("Q_3 u_c Hu_1", ["Q_3", "u_c", "Hu_1"]), ("Q_12 u_c Hu_2", ["Q_12", "u_c", "Hu_2"]),
                     ("Q_3 d_c Hd_2", ["Q_3", "d_c", "Hd_2"]), ("Q_12 d_c Hd_1", ["Q_12", "d_c", "Hd_1"]),
                     ("Phi_bar Hu_2 Hd_1", ["Phi_bar", "Hu_2", "Hd_1"])]
    for nm, fls in forbidden_ops:
        assert not np.all(sum(qd[x] for x in fls) == 0)
    # Exact matter parity Z_2^M = (-1)^{Q_a + 3 Q_d}
    for nm, m, d3, d2, qa, qb, qc, qd_ in fields:
        par = (-1) ** (qa + 3 * qd_)
        expected = -1 if nm in {"Q_12", "Q_3", "u_c", "d_c", "L_12", "L_3", "e_c", "nu_c"} else +1
        assert par == expected, f"Parity mismatch for {nm}: {par}"
    print("All 11 allowed operators exact zero-charge; all 7 forbidden operators blocked; Z_2^M exact.")

    # 2d. 1-loop gauge coupling running (incl. 4HDM: 2 pairs of (H_u, H_d) in MSSM or 4 doublets in SM)
    MZ = 91.1876
    ainv_MZ = np.array([59.0, 29.6, 8.5]) # GUT-norm (alpha_1 = 5/3 alpha_Y)
    b_SM_4HDM = np.array([41/10 + 3/10, -19/6 + 3/6, -7.0])
    b_MSSM_2p = np.array([33/5 + 3/5, 1.0 + 1.0, -3.0]) # 2 pairs of (Hu, Hd)
    rg_table = []
    print("\n1-loop gauge coupling running (4-Higgs-doublet model):")
    for mu in [1e9, 4e9, 1e10]:
        for MS in [1e4, 1e6, 1e7, mu]:
            ainv = ainv_MZ - (b_SM_4HDM / (2 * math.pi)) * math.log(MS / MZ) \
                           - (b_MSSM_2p / (2 * math.pi)) * math.log(mu / MS)
            aYinv = (5.0 / 3.0) * ainv[0]
            tau_cd = aYinv - ainv[2] / 6.0  # (tau_c + tau_d)/2
            print(f"  mu={mu:.0e}, M_SUSY={MS:.0e}: a3^-1={ainv[2]:5.2f}, a2^-1={ainv[1]:5.2f}, "
                  f"aY^-1={aYinv:5.2f}, (tau_c+tau_d)/2={tau_cd:5.2f}")
            rg_table.append({"mu_GeV": mu, "M_SUSY_GeV": MS,
                             "a3_inv": round(float(ainv[2]), 2),
                             "a2_inv": round(float(ainv[1]), 2),
                             "aY_inv": round(float(aYinv), 2),
                             "tau_cd_avg": round(float(tau_cd), 2)})
    # Also check E3 instanton suppression at M_pl=2.435e18, V=2.5e16 (N=8,791), gs=1
    M_pl = 2.435e18
    V_bench = 2.5e16
    m_s_bench = M_pl / math.sqrt(4 * math.pi * V_bench)
    Lambda_QCD4 = (0.0755) ** 4
    print(f"\nBenchmark N~8,791: V={V_bench:.1e}, m_s={m_s_bench:.2e} GeV")
    e3_table = []
    for tau in [16.0, 17.0, 18.0, 20.0, 21.0, 22.0, 22.8, 25.0, 67.0]:
        lam4 = (8 * math.pi * tau / (128.0 * V_bench**2)) * (M_pl**4) * math.exp(-2 * math.pi * tau)
        ratio = lam4 / Lambda_QCD4
        print(f"  tau={tau:4.1f}: Lambda_E3^4={lam4:.2e} GeV^4, ratio/Lambda_QCD^4={ratio:.2e}")
        e3_table.append({"tau": tau, "Lambda_E3_4_GeV4": float(f"{lam4:.3e}"),
                         "ratio_to_QCD": float(f"{ratio:.3e}")})

    # 2e. Exact 5-axion (theta_a, theta_b, theta_c, theta_d, alpha_Phibar) diagonalization
    # (U(1)_{3(B-L)} eats an orthogonal orientifold-odd C_2/B_2 axion c_-.)
    # Eaten C_4/open generators:
    #   q_b = (+2, +2,   0, -2, -2)  [U(1)_b, from -2*A_{b,J} and Q_b(Phi_bar)=-2]
    #   q_a = ( 0, -9, +18,  0,  0)  [U(1)_a, from -2*A_{a,J}; note q_d = -q_a/3]
    # QCD potential direction (gauge-invariant!): g_QCD = (1, 0, 0, 0, +1)!
    # Check: g_QCD . q_b = 2 - 2 = 0; g_QCD . q_a = 0!
    def solve_5axion(fa, fb, fc, fd, vphi, ms_val, label=""):
        fs = np.array([fa, fb, fc, fd, vphi], dtype=float)
        qb = np.array([2, 2, 0, -2, -2], dtype=float)
        qa = np.array([0, -9, 18, 0, 0], dtype=float)
        gq = np.array([1, 0, 0, 0, 1], dtype=float)
        assert abs(gq @ qb) < 1e-12 and abs(gq @ qa) < 1e-12
        e1, e2 = qb * fs, qa * fs
        gc = gq / fs
        M = np.vstack([e1 / np.linalg.norm(e1), e2 / np.linalg.norm(e2),
                       gc / np.linalg.norm(gc)])
        _, _, Vt = np.linalg.svd(M)
        V_alp = Vt[3:].T  # (5, 2)
        f_a = 1.0 / np.linalg.norm(gc)
        m_a_meV = 5.7e9 / f_a
        w_open = float((gc * f_a / fs)[4] * f_a)
        assert abs(w_open - fa**2 / (fa**2 + vphi**2)) < 1e-12
        alp_ta = (V_alp / fs[:, None])[0, :]
        alp_alpha = (V_alp / fs[:, None])[4, :]
        alp_tb = (V_alp / fs[:, None])[1, :]
        alp_tc = (V_alp / fs[:, None])[2, :]
        alp_td = (V_alp / fs[:, None])[3, :]
        # Gauge invariance: theta_em = (1/6)*theta_a + theta_b + (1/2)*(theta_c+theta_d) + (2/3)*alpha_Phibar
        q_em = np.array([1.0 / 6.0, 1.0, 0.5, 0.5, 2.0 / 3.0], dtype=float)
        assert abs(q_em @ qb) < 1e-12 and abs(q_em @ qa) < 1e-12
        assert np.allclose(alp_ta, -alp_alpha)
        # Rotate 2D ALP basis so ALP_1 carries 100% of alpha_Phibar and ALP_2 is purely closed-string
        aq = float(np.linalg.norm(alp_alpha))
        u1 = alp_alpha / aq
        u2 = np.array([-u1[1], u1[0]])
        c_em_vec = (1.0 / 6.0) * alp_ta + alp_tb + 0.5 * (alp_tc + alp_td) + (2.0 / 3.0) * alp_alpha
        assert np.allclose(c_em_vec, alp_tb + 0.5 * (alp_tc + alp_td) + 0.5 * alp_alpha)
        # Residual ALP_1 nucleon couplings (no gluon coupling! M1 at tanb=1.19)
        s2, c2 = 0.5861, 0.4139
        Cp_alp = 0.847 * s2 - 0.407 * c2 - 0.035 * c2
        Cn_alp = 0.847 * c2 - 0.407 * s2 - 0.035 * c2
        mp, me, alpha_em = 0.93827, 0.511e-3, 1.0 / 137.036
        gap_res = mp * aq * abs(Cp_alp)
        gan_res = mp * aq * abs(Cn_alp)
        gN_rss = math.hypot(gap_res, gan_res)
        # Electron coupling: under Option A (delta_e = s_beta^2), tree-level (-s_beta^2+delta_e)*alp_alpha=0!
        # Residual is 1-loop photon-induced + direct C_4 Kahler (~m_e/(4pi*tau_b*f_b)).
        g_ag1 = float((alpha_em / (2 * math.pi)) * abs(c_em_vec @ u1))
        g_ag2 = float((alpha_em / (2 * math.pi)) * abs(c_em_vec @ u2))
        gae_1l_1 = float((3 * alpha_em**2 / (4 * math.pi**2)) * abs(c_em_vec @ u1) * math.log(f_a / me) * me)
        gae_noMix_1 = float(me * s2 * aq)
        # Implied |t_II| = ms^2 / (2*pi*g_s^2*f_I^2) (with K_TTbar ~ 1/(4 V |t_II|), theta_YM = 2*pi*theta,
        # L = -M_pl^2 K_TTbar (d theta)^2 = -0.5 [M_pl^2/(8 pi^2 V |t_II|)] (d theta_YM)^2, m_s = g_s M_pl/sqrt(4 pi V)).
        t_imp = [round(ms_val**2 / (2 * math.pi * f**2), 1) for f in (fa, fb, fc, fd)]
        E_over_N_eff = (1.0 / 6.0) * (1.0 - w_open) + (2.0 / 3.0) * w_open
        print(f"  {label}: m_a={m_a_meV:5.1f} meV, w={w_open:.4f}, E/N_eff={E_over_N_eff:.4f}, "
              f"g_N,res={gN_rss:.2e} (p={gap_res:.2e},n={gan_res:.2e}), "
              f"gae_1l={gae_1l_1:.1e} [noMix={gae_noMix_1:.1e}], "
              f"g_ag=({g_ag1:.2e}, {g_ag2:.2e}), |t_II|={t_imp}")
        return {
            "label": label, "f_input_GeV": [fa, fb, fc, fd, vphi],
            "ms_GeV": float(f"{ms_val:.3e}"),
            "t_II_implied": t_imp,
            "f_a_GeV": float(f_a), "m_a_meV": round(m_a_meV, 2), "w_open": round(w_open, 5),
            "E_over_N_eff": round(E_over_N_eff, 5),
            "aq_ALP1_GeVinv": float(f"{aq:.6e}"),
            "g_ap_res": float(f"{gap_res:.3e}"), "g_an_res": float(f"{gan_res:.3e}"),
            "g_N_rss_res": float(f"{gN_rss:.3e}"),
            "g_ae_res_1loop": float(f"{gae_1l_1:.3e}"),
            "g_ae_res_noMix": float(f"{gae_noMix_1:.3e}"),
            "g_agamma_ALP1_GeVinv": float(f"{g_ag1:.3e}"),
            "g_agamma_ALP2_GeVinv": float(f"{g_ag2:.3e}"),
        }

    print("\n5-axion diagonalization (alpha-aligned ALP basis; U(1)_{3(B-L)} eats odd C_2/B_2 axion):")
    V_eq7 = 10 ** (4.7 * math.log10(8791) - 2.1)
    ms_eq7 = 2.435e18 / math.sqrt(4 * math.pi * V_eq7)
    V_10k = 10 ** (4.7 * math.log10(10000) - 2.1)
    ms_10k = 2.435e18 / math.sqrt(4 * math.pi * V_10k)
    ax_benches = [
        solve_5axion(3.8e8, 3.8e8, 3.8e8, 3.8e8, 5.0e7, m_s_bench, "B1 (all local 3.8e8, vp=5e7)"),
        solve_5axion(3.8e8, 2.21e8, 1.49e8, 1.49e8, 6.0e7, m_s_bench, "B2 (N=8791 V=2.5e16, vp=6e7)"),
        solve_5axion(3.8e8, 2.21e8, 1.49e8, 1.49e8, 8.0e7, m_s_bench, "B3 (N=8791 V=2.5e16, vp=8e7)"),
        solve_5axion(3.2e8, 2.11e8, 1.43e8, 1.43e8, 6.0e7, ms_eq7,    "B4 (N=8791 eq7 V=2.74e16, vp=6e7)"),
        solve_5axion(2.3e8, 1.55e8, 1.06e8, 1.06e8, 5.0e7, ms_10k,    "B5 (N=10000 eq7 V=5.0e16, vp=5e7)"),
        solve_5axion(3.8e8, 2.40e8, 1.70e8, 1.70e8, 6.0e7, m_s_bench, "B6 (N=8791 tighter, vp=6e7)"),
    ]

    OUT["part2"] = {
        "tadpoles": tadpoles,
        "A_nonab": A_nonab.tolist(),
        "A_ab2": A_ab2.tolist(),
        "A_grav": A_grav.tolist(),
        "E_over_N": float(E_pq / N_pq),
        "rg_table": rg_table,
        "e3_table": e3_table,
        "m_s_bench_GeV": float(f"{m_s_bench:.3e}"),
        "axion_benchmarks": ax_benches,
    }

# ==============================================================================
# PART 3: LOW-ENERGY MATCHING, FINITE-DENSITY EFFECTS & SN1987A EMISSIVITY
# ==============================================================================

def run_part3():
    print("\n" + "=" * 72)
    print("PART 3: RG RUNNING, VACUUM/FINITE-DENSITY MATCHING & SN1987A EMISSIVITY")
    print("=" * 72)

    # FLAG 2024 inputs (arXiv:2410.04613 Sec. II.1)
    z0 = 0.465
    w0 = 0.0233
    Du, Dd, Ds = 0.847, -0.407, -0.035
    gA0 = Du - Dd          # 1.254 from FLAG central (2410.04613 uses beta-decay 1.2754)
    gA0_exp = 1.2754
    g0ud = Du + Dd         # 0.440
    # 1-loop top-Yukawa RG coefficients at f_a = 1e8 GeV (2410.04613 Sec. II.1)
    rt_u, rt_d, rt_s = -0.2276, 0.2290, 0.2290

    # Cross-check with Grilli di Cortona et al. 2015 (1511.02867 eq. (54)):
    #   c_p = -0.47 + 0.88 c_u^0 - 0.39 c_d^0 - 0.038 c_s^0 - 0.012 c_c^0 - 0.009 c_b^0 - 0.0035 c_t^0
    #   c_n = -0.02 + 0.88 c_d^0 - 0.39 c_u^0 - 0.038 c_s^0 - 0.012 c_c^0 - 0.009 c_b^0 - 0.0035 c_t^0
    def gdC_cp_cn(w_open, tanb, use_rg=True):
        s2 = tanb**2 / (1.0 + tanb**2)
        c2 = 1.0 - s2
        cu0, cc0, ct0 = w_open * s2, w_open * s2, -w_open * c2
        cd0, cs0, cb0 = w_open * c2, w_open * c2, -w_open * s2
        cu = cu0 + (rt_u * ct0 if use_rg else 0.0)
        cd = cd0 + (rt_d * ct0 if use_rg else 0.0)
        cs = cs0 + (rt_s * ct0 if use_rg else 0.0)
        cp = -0.47 + 0.88*cu - 0.39*cd - 0.038*cs - 0.012*cc0 - 0.009*cb0 - 0.0035*ct0
        cn = -0.02 + 0.88*cd - 0.39*cu - 0.038*cs - 0.012*cc0 - 0.009*cb0 - 0.0035*ct0
        return cp, cn

    # In-medium functions (arXiv:2410.04613 eqs. (14)-(24))
    b1, b2, b3 = 0.35, -0.022, 0.017
    fpi = 92.2  # MeV
    Lam_chi = 700.0
    mN = 938.27
    mpi = 135.0
    cD_c, c43_c = -0.85, 9.1  # central LECs from 2410.04613 eq. (22)
    n0_MeV3 = 0.16 * (197.327**3)  # 0.16 fm^-3 in MeV^3

    def gA_in_medium(n_over_n0, model="park"):
        if model == "const" or n_over_n0 <= 0:
            return gA0_exp
        kF = 270.0 * (n_over_n0 ** (1.0 / 3.0))
        x = mpi / kF
        I_x = 1.0 - 3.0 * x**2 + 3.0 * (x**3) * math.atan(1.0 / x)
        n_val = n_over_n0 * n0_MeV3
        corr = (n_val / (fpi**2 * Lam_chi)) * (cD_c / (4.0 * gA0_exp) - (I_x / 3.0) * (c43_c + Lam_chi / (2.0 * mN)))
        if model == "dominguez":
            # Mild linear shift proxy (~0.25x Park shift, noted qualitatively in 2410.04613 Fig. 2)
            corr *= 0.25
        return gA0_exp * (1.0 + corr)

    def cp_cn_medium(w_open, tanb, n_over_n0=0.0, Yp=0.3, kappa=0.0, gA_model="park", use_rg=True):
        s2 = tanb**2 / (1.0 + tanb**2)
        c2 = 1.0 - s2
        cu = w_open * (s2 - (rt_u * c2 if use_rg else 0.0))
        cd = w_open * (c2 - (rt_d * c2 if use_rg else 0.0))
        cs = w_open * (c2 - (rt_s * c2 if use_rg else 0.0))
        # Note sign: c_t^0 = -w_open * c2, so c_q = c_q^0 + r_q^t * c_t^0 = w_open*(... - r_q^t * c2)!
        Z = 1.0 - 2.0 * b2 * (1.0 - 2.0 * Yp) * n_over_n0
        W = 1.0 - (b1 + b2 * (1.0 - 2.0 * Yp) - b3) * n_over_n0
        z = z0 * Z
        w = w0 * W
        g0_n = g0ud * (1.0 + kappa * n_over_n0)
        gA_n = gA_in_medium(n_over_n0, model=gA_model)
        # Use exact (2)-(3) written in terms of (g0_n, gA_n, Ds)
        c_sum = (cu + cd - (1.0 + z) / (1.0 + z + w)) * g0_n + 2.0 * (cs - w / (1.0 + z + w)) * Ds
        c_diff = (cu - cd - (1.0 - z) / (1.0 + z + w)) * gA_n
        return 0.5 * (c_sum + c_diff), 0.5 * (c_sum - c_diff), c_sum, c_diff

    # Find optimal tan(beta) minimizing |c_p - c_n| in vacuum (w_open = 1.0 and 0.98)
    def opt_tanb(w_open, n_over_n0=0.0, Yp=0.3):
        grid = np.linspace(0.5, 2.5, 4001)
        vals = [abs(cp_cn_medium(w_open, tb, n_over_n0, Yp)[3]) for tb in grid]
        return float(grid[int(np.argmin(vals))])

    tb_vac_100 = opt_tanb(1.0)
    tb_vac_098 = opt_tanb(0.983)
    tb_n1_098 = opt_tanb(0.983, n_over_n0=1.0, Yp=0.3)
    print(f"Optimal tan(beta): vac(w=1.0)={tb_vac_100:.4f}, vac(w=0.983)={tb_vac_098:.4f}, "
          f"n/n0=1,Yp=0.3(w=0.983)={tb_n1_098:.4f}")

    # KSVZ reference (w_open = 0)
    cp_k, cn_k, csum_k, cdiff_k = cp_cn_medium(0.0, 1.0, 0.0, 0.3)
    print(f"KSVZ vac (FLAG24): c_p={cp_k:+.4f}, c_n={cn_k:+.4f}, c_p+c_n={csum_k:+.4f}, c_p-c_n={cdiff_k:+.4f}")
    cp_k1, cn_k1, _, _ = cp_cn_medium(0.0, 1.0, 1.0, 0.3)
    print(f"KSVZ n=n0,Yp=0.3:  c_p={cp_k1:+.4f}, c_n={cn_k1:+.4f}")

    # Cross-check with 1511.02867 eq. (54) (both no-RG at tanb=sqrt(2) and RG-evolved at tanb=1.19)
    cp_g_norg, cn_g_norg = gdC_cp_cn(0.983, math.sqrt(2.0), use_rg=False)
    cp_f_norg, cn_f_norg, _, _ = cp_cn_medium(0.983, math.sqrt(2.0), 0.0, 0.3, use_rg=False)
    cp_g_rg, cn_g_rg = gdC_cp_cn(0.983, 1.19, use_rg=True)
    cp_f_rg, cn_f_rg, _, _ = cp_cn_medium(0.983, 1.19, 0.0, 0.3, use_rg=True)
    print(f"Cross-check M1(w=0.983, tanb=sqrt(2), NO RG): FLAG24=({cp_f_norg:+.4f},{cn_f_norg:+.4f}), "
          f"GdC15=({cp_g_norg:+.4f},{cn_g_norg:+.4f})")
    print(f"Cross-check M1(w=0.983, tanb=1.19, WITH RG):  FLAG24=({cp_f_rg:+.4f},{cn_f_rg:+.4f}), "
          f"GdC15=({cp_g_rg:+.4f},{cn_g_rg:+.4f})")

    # Pure C_4 upper bound comparison (no top-quark cancellation assumed; optimistic c_u^0+c_d^0=1/pi, c_u^0-c_d^0=1/3, c_{s,c,b,t}=0)
    def pure_c4_cp_cn(sum_ud):
        cu = 0.5 * (sum_ud + (1.0 - z0) / (1.0 + z0))
        cd = 0.5 * (sum_ud - (1.0 - z0) / (1.0 + z0))
        csum = (cu + cd - (1.0 + z0) / (1.0 + z0 + w0)) * g0ud + 2.0 * (-w0 / (1.0 + z0 + w0)) * Ds
        cdiff = (cu - cd - (1.0 - z0) / (1.0 + z0 + w0)) * gA0_exp
        return 0.5 * (csum + cdiff), 0.5 * (csum - cdiff)

    cp_c4_bulk, cn_c4_bulk = pure_c4_cp_cn(0.0129)
    cp_c4_nhc, cn_c4_nhc = pure_c4_cp_cn(1.0 / math.pi)
    print(f"Pure C_4 optimistic max (bulk 0.013): c_p={cp_c4_bulk:+.4f}, c_n={cn_c4_bulk:+.4f}, "
          f"m_a_max_rel={15.0 * abs(cp_k) / math.hypot(cp_c4_bulk, cn_c4_bulk):.1f} meV")
    print(f"Pure C_4 optimistic max (NHC 1/pi):   c_p={cp_c4_nhc:+.4f}, c_n={cn_c4_nhc:+.4f}, "
          f"m_a_max_rel={15.0 * abs(cp_k) / math.hypot(cp_c4_nhc, cn_c4_nhc):.1f} meV")

    # Table across w_open values (B1..B6) at optimal tan(beta), vacuum and finite density
    print("\nM1 vacuum & SN1987A benchmark table (alpha_em=1/137.036, m_N=0.9383 GeV):")
    mN_GeV = 0.93827
    alpha_em = 1.0 / 137.036
    # Use a 10-point schematic PNS shell profile mimicking SFHo-s18.8 at t_pb=1 s (Fig. 1 of 2410.04613)
    # (r_km, n/n0, Yp, T_MeV) — explicitly labeled as schematic proxy!
    pns_shells = [
        (1.0,  1.80, 0.28, 17.0),
        (3.0,  1.65, 0.28, 19.0),
        (5.0,  1.45, 0.27, 23.0),
        (7.0,  1.20, 0.26, 30.0),
        (8.5,  0.98, 0.25, 36.0),  # peak T shell
        (10.0, 0.72, 0.23, 33.0),
        (11.5, 0.45, 0.20, 26.0),
        (13.0, 0.25, 0.16, 18.0),
        (15.0, 0.10, 0.12, 11.0),
        (17.0, 0.03, 0.10,  6.0),
    ]
    def pns_proxy_integral(cp_cn_fn, f_eff, with_np=False):
        """Schematic PNS integral sum_shells wt * [((c_n X_n)^2 + (c_p X_p)^2) (+ 2 X_n X_p (c_n^2+c_p^2))] / f_eff^2."""
        tot = 0.0
        for r, nn0, Yp, T in pns_shells:
            wt = (nn0**2) * (T**3.5) * (r**2)
            cp, cn = cp_cn_fn(nn0, Yp)
            val = (cn * (1 - Yp))**2 + (cp * Yp)**2
            if with_np:
                val += 2.0 * Yp * (1 - Yp) * (cn**2 + cp**2)
            tot += wt * val / (f_eff**2)
        return tot

    # Reference KSVZ(15 meV) vacuum-coupling PNS integrals
    L_K15_nonp = pns_proxy_integral(lambda n, y: cp_cn_medium(0.0, 1.0, 0.0, y, 0.0, "const")[:2], 3.80e8, False)
    L_K15_np = pns_proxy_integral(lambda n, y: cp_cn_medium(0.0, 1.0, 0.0, y, 0.0, "const")[:2], 3.80e8, True)
    s2_alp, c2_alp = 0.5861, 0.4139
    Cp_alp_ref = 0.847 * s2_alp - 0.407 * c2_alp - 0.035 * c2_alp
    Cn_alp_ref = 0.847 * c2_alp - 0.407 * s2_alp - 0.035 * c2_alp

    m1_table = []
    b_map = {b["label"].split()[0]: b for b in OUT["part2"]["axion_benchmarks"]}
    for label, fa, vphi, bkey in [
        ("KSVZ (15 meV)",    3.80e8, np.inf, None),
        ("M1-B1 (115 meV)",  3.80e8, 5.0e7,  "B1"),
        ("M1-B2 (96 meV)",   3.80e8, 6.0e7,  "B2"),
        ("M1-B3 (73 meV)",   3.80e8, 8.0e7,  "B3"),
        ("M1-B4 (97 meV)",   3.20e8, 6.0e7,  "B4"),
        ("M1-B5 (117 meV)",  2.30e8, 5.0e7,  "B5"),
        ("M1-B6 (96 meV)",   3.80e8, 6.0e7,  "B6"),
        ("M1 (45 meV)",      3.80e8, 1.33e8, None),
    ]:
        if np.isinf(vphi):
            w_open = 0.0
            f_a = fa
            tb = 1.0
        else:
            f_a = 1.0 / math.sqrt(1.0 / fa**2 + 1.0 / vphi**2)
            w_open = (f_a / vphi) ** 2
            tb = opt_tanb(w_open, 0.98, 0.25)
        m_a_meV = 5.7e9 / f_a
        cp, cn, csum, cdiff = cp_cn_medium(w_open, tb, 0.0, 0.25)
        cp_m, cn_m, csum_m, cdiff_m = cp_cn_medium(w_open, tb, 0.98, 0.25, 0.0, "park")
        gap = mN_GeV * abs(cp) / f_a
        gan = mN_GeV * abs(cn) / f_a
        g_rss = math.hypot(gap, gan)
        gap_m = mN_GeV * abs(cp_m) / f_a
        gan_m = mN_GeV * abs(cn_m) / f_a
        g_rss_m = math.hypot(gap_m, gan_m)
        g_rss_res = b_map[bkey]["g_N_rss_res"] if bkey else 0.0
        aq_alp1 = b_map[bkey]["aq_ALP1_GeVinv"] if bkey else 0.0
        g_rss_tot_vac = math.hypot(g_rss, g_rss_res)
        g_rss_tot_peak = math.hypot(g_rss_m, g_rss_res)
        # Strict 1712.04940 SN1987A bound: g_ap^2 + g_an^2 < 3.6e-19 (g_rss < 6.00e-10)
        sn_bound_sq = 3.6e-19
        frac_vac = (g_rss_tot_vac**2) / sn_bound_sq
        frac_peak = (g_rss_tot_peak**2) / sn_bound_sq
        # Effective E/N along g_QCD = (1, 0, 0, 0, 1): (1/6)(1 - w_open) + (2/3) w_open
        E_over_N = 0.0 if w_open == 0.0 else (1.0 / 6.0) * (1.0 - w_open) + (2.0 / 3.0) * w_open
        gag = (alpha_em / (2 * math.pi * f_a)) * abs(E_over_N - 1.92)
        # 1-loop photon-induced electron coupling (separating UV (E/N)*ln(f_a/m_e) and IR -1.92*ln(Lambda_QCD/m_e))
        C_ae_1l = (3 * alpha_em**2 / (4 * math.pi**2)) * (
            E_over_N * math.log(f_a / 0.511e-3) - 1.92 * math.log(1.0 / 0.511e-3)
        )
        gae_1l = abs(C_ae_1l) * 0.511e-3 / f_a
        Br_K_CKM = 1e-2 * (m_a_meV / 200.0)**2 * (0.0086 * 0.041)**2 if w_open > 0 else 0.0
        # Consistent PNS integrals for BOTH QCD axion AND ALP_1 (no np and with schematic np term)
        Lq_nonp = pns_proxy_integral(lambda n, y: cp_cn_medium(w_open, tb, n, y, 0.0, "park")[:2], f_a, False)
        Lq_vac_nonp = pns_proxy_integral(lambda n, y: cp_cn_medium(w_open, tb, 0.0, y, 0.0, "const")[:2], f_a, False)
        Lq_kp_nonp = pns_proxy_integral(lambda n, y: cp_cn_medium(w_open, tb, n, y, 0.3, "park")[:2], f_a, False)
        Lq_km_nonp = pns_proxy_integral(lambda n, y: cp_cn_medium(w_open, tb, n, y, -0.3, "park")[:2], f_a, False)
        La_nonp = pns_proxy_integral(lambda n, y: (Cp_alp_ref, Cn_alp_ref), 1.0 / aq_alp1, False) if aq_alp1 > 0 else 0.0
        Lq_np = pns_proxy_integral(lambda n, y: cp_cn_medium(w_open, tb, n, y, 0.0, "park")[:2], f_a, True)
        La_np = pns_proxy_integral(lambda n, y: (Cp_alp_ref, Cn_alp_ref), 1.0 / aq_alp1, True) if aq_alp1 > 0 else 0.0
        r_med_over_vac = Lq_nonp / Lq_vac_nonp
        frac_worst_medvac = (g_rss**2 * r_med_over_vac + g_rss_res**2) / sn_bound_sq
        L_q_r_nonp = Lq_nonp / L_K15_nonp
        L_a_r_nonp = La_nonp / L_K15_nonp
        L_tot_r_nonp = L_q_r_nonp + L_a_r_nonp
        L_q_r_np = Lq_np / L_K15_np
        L_a_r_np = La_np / L_K15_np
        L_tot_r_np = L_q_r_np + L_a_r_np
        L_kp = Lq_kp_nonp / L_K15_nonp
        L_km = Lq_km_nonp / L_K15_nonp
        _, _, _, cd_18 = cp_cn_medium(w_open, tb, 1.80, 0.28, 0.0, "park")
        scale_f = (3.80e8 / f_a) ** 2
        pi_sup_18 = (cd_18 / (cp_k - cn_k)) ** 2 * scale_f
        print(f"  {label:16s} w={w_open:.3f} E/N={E_over_N:.3f} tb={tb:.3f} | vac({cp:+.3f},{cn:+.3f}) | "
              f"pk/SN17={frac_peak:.3f} (vac={frac_vac:.3f}, wst={frac_worst_medvac:.3f}) | "
              f"PNS/K15={L_q_r_nonp:.3f}+{L_a_r_nonp:.3f}={L_tot_r_nonp:.3f} [np:{L_tot_r_np:.3f}] | "
              f"med/vac={r_med_over_vac:.2f} | gag={gag:.2e} | gae1l={gae_1l:.1e} | BrK={Br_K_CKM:.1e}")
        m1_table.append({
            "label": label, "f_a_GeV": float(f_a), "m_a_meV": round(m_a_meV, 2),
            "w_open": round(w_open, 4), "E_over_N_eff": round(E_over_N, 4), "tanb": round(tb, 4),
            "cp_vac": round(cp, 4), "cn_vac": round(cn, 4),
            "cp_n1": round(cp_m, 4), "cn_n1": round(cn_m, 4),
            "g_ap_vac": float(f"{gap:.3e}"), "g_an_vac": float(f"{gan:.3e}"),
            "g_rss_vac": float(f"{g_rss:.3e}"),
            "g_rss_peak_n098": float(f"{g_rss_m:.3e}"),
            "g_rss_alp1": float(f"{g_rss_res:.3e}"),
            "g_tot_vac_sq_over_3p6em19": round(frac_vac, 3),
            "g_tot_peak_sq_over_3p6em19": round(frac_peak, 3),
            "g_tot_worst_medvac_over_3p6em19": round(frac_worst_medvac, 3),
            "g_ap_n1": float(f"{gap_m:.3e}"), "g_an_n1": float(f"{gan_m:.3e}"),
            "L_qcd_pns_nonp_over_KSVZ15": round(L_q_r_nonp, 4),
            "L_alp1_pns_nonp_over_KSVZ15": round(L_a_r_nonp, 4),
            "L_tot_pns_nonp_over_KSVZ15": round(L_tot_r_nonp, 4),
            "L_qcd_pns_np_over_KSVZ15": round(L_q_r_np, 4),
            "L_alp1_pns_np_over_KSVZ15": round(L_a_r_np, 4),
            "L_tot_pns_np_over_KSVZ15": round(L_tot_r_np, 4),
            "L_qcd_pns_nonp_kappa_range": [round(min(L_kp, L_km), 4), round(max(L_kp, L_km), 4)],
            "med_over_vac_ratio": round(r_med_over_vac, 3),
            "pi_N_ratio_at_1p8n0": round(pi_sup_18, 4),
            "g_agamma_GeVinv": float(f"{gag:.3e}"),
            "g_ae_1loop": float(f"{gae_1l:.3e}"),
            "Br_K_pi_a_CKM": float(f"{Br_K_CKM:.3e}"),
        })

    # Finite-density sweep table for M1-B2 (N=8,791 benchmark, w=0.9757, m_a=96.2 meV)
    w_b2 = 1.0 - (1.0 / (1.0 + (3.8e8 / 6.0e7) ** 2))
    tb_b2 = opt_tanb(w_b2, 0.98, 0.25)
    fd_table = []
    print(f"\nFinite-density sweep for M1-B2 (w={w_b2:.4f}, tanb={tb_b2:.4f}, Yp=0.25, kappa=0, Park):")
    for nn0 in [0.0, 0.5, 0.98, 1.5, 2.0]:
        cp, cn, cs, cd = cp_cn_medium(w_b2, tb_b2, nn0, 0.25, 0.0, "park")
        cp_d, cn_d, _, cd_d = cp_cn_medium(w_b2, tb_b2, nn0, 0.25, 0.0, "dominguez")
        print(f"  n/n0={nn0:4.2f}: gA_park/gA0={gA_in_medium(nn0,'park')/gA0_exp:.3f}, "
              f"cp={cp:+.4f}, cn={cn:+.4f}, cp+cn={cs:+.4f}, cp-cn={cd:+.4f} "
              f"(dominguez: cp={cp_d:+.4f}, cn={cn_d:+.4f})")
        fd_table.append({"n_over_n0": nn0,
                         "gA_park_ratio": round(gA_in_medium(nn0, "park") / gA0_exp, 4),
                         "cp_park": round(cp, 4), "cn_park": round(cn, 4),
                         "csum_park": round(cs, 4), "cdiff_park": round(cd, 4),
                         "cp_dom": round(cp_d, 4), "cn_dom": round(cn_d, 4)})

    # Exact mu -> e gamma a constraint for Option A lepton-mixing electrophobia
    # 1712.04940: f_a / omega_{emu} > 2e9 GeV, omega_{emu} = sqrt(delta_e * delta_mu), delta_e = s_beta^2
    s2_b2 = tb_b2**2 / (1.0 + tb_b2**2)
    f_a_b2 = 1.0 / math.sqrt(1.0 / 3.8e8**2 + 1.0 / 6.0e7**2)
    delta_mu_max = (f_a_b2 / 2e9) ** 2 / s2_b2
    br_tau_ea = 7e-6 * ((5.7e9 / f_a_b2) / 200.0) ** 2
    print(f"\nOption-A lepton-mixing electrophobia (M1-B2): delta_e={s2_b2:.3f}, "
          f"delta_mu <= {delta_mu_max:.2e}, BR(tau->ea) ~ {br_tau_ea:.2e}")

    OUT["part3"] = {
        "tb_vac_w100": round(tb_vac_100, 4),
        "tb_vac_w0983": round(tb_vac_098, 4),
        "tb_n1_w0983": round(tb_n1_098, 4),
        "ksvz_vac": {"cp": round(cp_k, 4), "cn": round(cn_k, 4)},
        "gdc15_crosscheck": {
            "norg_sqrt2": {"flag24": [round(cp_f_norg, 4), round(cn_f_norg, 4)],
                           "gdc15": [round(cp_g_norg, 4), round(cn_g_norg, 4)]},
            "rg_1p19": {"flag24": [round(cp_f_rg, 4), round(cn_f_rg, 4)],
                        "gdc15": [round(cp_g_rg, 4), round(cn_g_rg, 4)]},
        },
        "pure_c4_optimistic": {
            "bulk_0013": {"cp": round(cp_c4_bulk, 4), "cn": round(cn_c4_bulk, 4)},
            "nhc_invpi": {"cp": round(cp_c4_nhc, 4), "cn": round(cn_c4_nhc, 4)},
        },
        "m1_table": m1_table,
        "fd_table_b2": fd_table,
        "lepton_mixing_b2": {
            "delta_e": round(s2_b2, 4),
            "delta_mu_max": float(f"{delta_mu_max:.3e}"),
            "br_tau_ea": float(f"{br_tau_ea:.3e}"),
        },
    }

if __name__ == "__main__":
    run_part1()
    run_part2()
    run_part3()
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_data.json")
    with open(out_path, "w") as f:
        json.dump(OUT, f, indent=2)
    print(f"\nSaved summary data to {out_path}")
