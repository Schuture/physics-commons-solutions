#!/usr/bin/env python3
"""Numerical companion to PC-008094 (partial result).

1. Closed-string metric identities and a sampled toric scan.
2. Local four-stack charge checks, gauge running, E3 scales and a diagonal
   five-phase model. Kinetic data and the singlet VEV are inputs.
3. Shared QCD axion and ALP_1 top-Yukawa matching. The derivative-coupling
   diagnostics and the separate arXiv:2410.19902v2 rescaling use different
   normalizations. They are never added to infer a cooling bound.

Run with Python 3, NumPy and SciPy as described in solution.md, section 5.
"""

import argparse
import json
import math
from pathlib import Path
import warnings

import numpy as np
from scipy.optimize import OptimizeWarning, brentq, linprog as scipy_linprog


def linprog(*args, **kwargs):
    """Pass a single-thread limit to HiGHS even when SciPy does not expose it."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", "Unrecognized options detected.*threads", OptimizeWarning)
        return scipy_linprog(*args, options={"threads": 1}, **kwargs)


OUT = {}

# ==============================================================================
# PART 1: PURE CLOSED-STRING C_4 AXION — TORIC GEOMETRY & EXACT IDENTITY
# ==============================================================================


def init_FG_P3():
    """Lattice points of dual polytopes F (-4K_B) and G (-6K_B) for P^3."""
    F = [
        (a, b, c)
        for a in range(-4, 13)
        for b in range(-4, 13 - a)
        for c in range(-4, 13 - a - b)
        if a + b + c <= 4
    ]
    G = [
        (a, b, c)
        for a in range(-6, 19)
        for b in range(-6, 19 - a)
        for c in range(-6, 19 - a - b)
        if a + b + c <= 6
    ]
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
    assert np.max(np.abs(Q - np.rint(Q))) < 1e-9
    Q = np.rint(Q)
    assert np.all(Q.T @ R == 0)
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
        # A smooth cone has a unimodular ray triple. Restore the integral
        # relation and check it before using the sign of an intersection.
        assert np.max(np.abs(np.rint(sol) - sol)) < 1e-9
        sol = np.rint(sol)
        assert np.all(A @ sol == R[c] + R[d])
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


def sample_blowups(rng, rays, cones, F, G):
    """Original sampling rule. Set iteration in this generator can depend
    on Python version, so the default run replays the archived accepted moves.
    Each move is a pair of ray indices (curve) or a cone index (point).
    """
    moves = []
    target_steps = int(rng.choice([6, 10, 14, 18, 22, 26, 30]))
    for _ in range(target_steps):
        faces = list(set(tuple(sorted([c[(k + 1) % 3], c[(k + 2) % 3]])) for c in cones for k in range(3)))
        for _ in range(30):
            if rng.random() < 0.78:
                weights = np.array([1.0 + 0.4 * (a + b) for a, b in faces])
                weights /= weights.sum()
                move = list(faces[int(rng.choice(len(faces), p=weights))])
                r2, c2 = blowup_curve(rays, cones, move)
            else:
                move = [int(rng.integers(len(cones)))]
                r2, c2 = blowup_point(rays, cones, move[0])
            ok, F2, G2 = check_46_free(F, G, r2[-1], c2, np.array(r2, dtype=np.int32))
            if ok:
                rays, cones, F, G = r2, c2, F2, G2
                moves.append(move)
                break
        else:
            break
    return moves


def replay_blowups(moves, rays, cones, F, G):
    for move in moves:
        if len(move) == 2:
            assert sum(set(move).issubset(c) for c in cones) == 2
            rays, cones = blowup_curve(rays, cones, move)
        else:
            assert len(move) == 1 and 0 <= move[0] < len(cones)
            rays, cones = blowup_point(rays, cones, move[0])
        ok, F, G = check_46_free(F, G, rays[-1], cones, np.array(rays, dtype=np.int32))
        assert ok
    return rays, cones, F, G


def run_part1(verify_paths=False):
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
    res = linprog(np.sum(WB, axis=0), A_ub=-WB, b_ub=-np.ones(len(WB)), bounds=(None, None), method="highs")
    assert res.success
    x = res.x
    cvols, t_ij, tau_all, tau_B, V, M_B = eval_x(x)
    eps = 1e-6
    M_num = np.zeros_like(M_B)
    for a in range(len(free)):
        xp = x.copy()
        xp[a] += eps
        xm = x.copy()
        xm[a] -= eps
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
            R_ana = ((-dc + 0.5 * tau_all[d] * cvols[idx] / V) / (mt_dd + tau_all[d] ** 2 / V)) / cvols[idx]
            max_id_err = max(max_id_err, abs(R_num - R_ana))
    print(
        f"Identity checks (2-blowup P^3): |M-M_num|={M_err:.2e}, "
        f"rel|K^-1-exact|={Kinv_err:.2e}, max|R_num-R_ana|={max_id_err:.2e}"
    )

    # 1b. Same biased sample of toric fans used for the original scan.
    histories = json.loads(Path(__file__).with_name("toric_paths.json").read_text(encoding="utf-8"))
    n_trials = len(histories)
    assert n_trials == 400
    if verify_paths:
        rng = np.random.default_rng(2026)
        for trial, moves in enumerate(histories):
            regenerated = sample_blowups(rng, base_rays, base_cones, F0, G0)
            assert regenerated == moves, f"Sample changed at trial {trial}, see section 5"
        print("All 400 histories regenerated from seed 2026.")
    n_valid = 0
    lp_audit = None
    neg_nhc_curves = []  # (h11, R_max, tau_at_max, dc, min_mtdd)
    neg_nhc_tip_R = []  # (h11, R_asym, tau_d)
    mixed_nhc_info = []  # (h11, (of,og), min_tau_at_eps025, max_R_if_tau45)
    mixed_tun_tau45 = []  # (h11, trial, d, tau_d, V, max_R, dc, tc, tau_j)
    per_trial_meta = []  # (trial_idx, h11, n_neg_nhc, maxR_neg_nhc_lp, maxR_neg_nhc_tip, n_mix_nhc)

    for trial, moves in enumerate(histories):
        rays, cones, F, G = replay_blowups(moves, base_rays, base_cones, F0, G0)
        R, Q, free, W, WB, wall_info, eval_x = build_toric_ops(rays, cones)
        h11 = len(free)
        if h11 < 5:
            continue
        res = linprog(
            np.sum(WB, axis=0), A_ub=-WB, b_ub=-np.ones(len(WB)), bounds=(None, None), method="highs"
        )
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
            ea = np.zeros(h11)
            ea[a] = 1.0
            T_lin[:, a] = np.diag(eval_x(ea)[1])

        # The coefficients of -t_dd are intersection numbers in an integral basis.
        assert np.max(np.abs(T_lin - np.rint(T_lin))) < 1e-8
        T_lin = np.rint(T_lin)
        t_neg_nhc = 0
        t_mix_nhc = 0
        t_maxR_lp = 0.0
        t_maxR_tip = 0.0

        for d in range(len(rays)):
            is_nhc = d in nhcs
            if not is_nhc and trial >= 180:
                continue  # check tuned mixed divisors on first 180 trials for speed
            res_min = linprog(
                -T_lin[d], A_ub=-WB, b_ub=-np.ones(len(WB)), bounds=(None, None), method="highs"
            )
            # A finite minimum or a reported unbounded objective can be used.
            # Do not silently classify numerical failures as mixed divisors.
            assert res_min.status in (0, 3), (trial, d, res_min.message)
            if (trial, d) == (232, 9):
                # This particular LP returned a numerical failure with the
                # unrounded wall matrix. Export integer primal/dual witnesses.
                W_int = WB.astype(np.int64)
                obj = -T_lin[d].astype(np.int64)
                x_int = np.rint(res_min.x).astype(np.int64)
                y_int = -np.rint(res_min.ineqlin.marginals).astype(np.int64)
                assert np.min(W_int @ x_int) >= 1 and np.min(y_int) >= 0
                assert np.array_equal(W_int.T @ y_int, obj)
                assert x_int @ obj == y_int.sum()
                lp_audit = {
                    "trial": trial,
                    "divisor": d,
                    "primal": x_int.tolist(),
                    "dual": y_int.tolist(),
                    "minimum": int(y_int.sum()),
                }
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
                    # LP restricted to t_C=1. This does not optimize off the slice.
                    res_c = linprog(
                        -T_lin[d],
                        A_ub=-WB,
                        b_ub=-np.ones(len(WB)),
                        A_eq=WB[idx : idx + 1],
                        b_eq=[1.0],
                        bounds=(None, None),
                        method="highs",
                    )
                    assert res_c.status in (0, 2), (trial, d, idx, res_c.message)
                    if res_c.success:
                        assert res_c.fun > 1e-6
                        assert np.min(WB @ res_c.x) >= 1 - 1e-7
                        assert abs(WB[idx] @ res_c.x - 1) < 1e-7
                        Rl = float((-dc) / res_c.fun)
                        tau_c = float(eval_x(res_c.x)[2][d])
                        neg_nhc_curves.append((h11, Rl, tau_c, float(dc), float(res_c.fun)))
                        t_maxR_lp = max(t_maxR_lp, Rl)
            elif not strict_neg:
                # Mixed / positive normal bundle: test -t_dd = 0.25 with minimum curve sum on D_d
                c_obj = np.sum(WB[adj_idx], axis=0)
                res_eq = linprog(
                    c_obj,
                    A_ub=-WB,
                    b_ub=-np.ones(len(WB)),
                    A_eq=-T_lin[d : d + 1],
                    b_eq=[0.25],
                    bounds=(None, None),
                    method="highs",
                )
                assert res_eq.status in (0, 2), (trial, d, res_eq.message)
                if not res_eq.success:
                    continue
                assert np.min(WB @ res_eq.x) >= 1 - 1e-7
                assert abs(-T_lin[d] @ res_eq.x - 0.25) < 1e-7
                ev = eval_x(res_eq.x)
                tau_d = float(ev[2][d])
                V_d = float(ev[4])
                if is_nhc:
                    t_mix_nhc += 1
                    mixed_nhc_info.append((h11, (int(ord_f[d]), int(ord_g[d])), tau_d, V_d))
                elif tau_d <= 45.0 + 1e-8:
                    maxR, maxR_ex, bc = 0.0, 0.0, None
                    for idx in adj_idx:
                        (a, b), _, sol = wall_info[idx]
                        dc = -sol[0] if d == a else -sol[1]
                        j = b if d == a else a
                        if dc < 0:
                            tc_val = float(ev[0][idx])
                            Rr = float((-dc) / (tc_val * 0.25))
                            Rr_ex = float(
                                (-dc + 0.5 * tau_d * tc_val / V_d) / (tc_val * (0.25 + tau_d**2 / V_d))
                            )
                            if Rr > maxR:
                                maxR = Rr
                                maxR_ex = Rr_ex
                                bc = (int(j), float(dc), tc_val, float(ev[2][j]))
                    if maxR > 1.0 + 1e-8:
                        mixed_tun_tau45.append((h11, trial, d, tau_d, V_d, maxR, maxR_ex, bc))

        per_trial_meta.append((trial, h11, t_neg_nhc, t_maxR_lp, t_maxR_tip, t_mix_nhc))

    assert n_valid == n_trials and lp_audit is not None
    # Summary by h^{1,1} bin
    bins = [(5, 10), (11, 16), (17, 22), (23, 28), (29, 40)]
    conv_h11 = []
    print(f"\nSmooth toric trials passing the toric (4,6) and metric screens: {n_valid}/{n_trials}")
    print("h11_bin   n_base  n_neg_nhc  n_mix_nhc  maxR_tip  maxR_slice  min_tau_mix_nhc")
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
        conv_h11.append(
            {
                "bin": [lo, hi],
                "n_base": len(sub),
                "n_neg_nhc": nn,
                "n_mix_nhc": nm,
                "maxR_tip": round(mt, 6),
                "maxR_LP": round(ml, 6),
                "min_tau_mix_nhc": round(min(m_tau), 2) if m_tau else None,
            }
        )

    # Prefixes of this single biased sample
    conv_N = []
    print("\nSample prefixes (negative NHC candidates, largest sampled R):")
    for NT in [50, 100, 200, 400]:
        sub = [m for m in per_trial_meta if m[0] < NT]
        nn = sum(m[2] for m in sub)
        nm = sum(m[5] for m in sub)
        ml = max((m[3] for m in sub), default=0.0)
        mt = max((m[4] for m in sub), default=0.0)
        print(
            f"  N_trials={NT:3d}: n_valid={len(sub):3d}, n_neg_nhc={nn:3d}, n_mix_nhc={nm:2d}, "
            f"maxR_tip={mt:.4f}, maxR_LP={ml:.4f}"
        )
        conv_N.append(
            {
                "N_trials": NT,
                "n_valid": len(sub),
                "n_neg_nhc": nn,
                "n_mix_nhc": nm,
                "maxR_tip": round(mt, 6),
                "maxR_LP": round(ml, 6),
            }
        )

    # Tip-R distribution for negative NHC candidates
    tip_vals = np.array([x[1] for x in neg_nhc_tip_R])
    tip_tau20 = np.array([x[1] for x in neg_nhc_tip_R if x[2] >= 20.0 - 1e-8])
    lp_vals = np.array([x[1] for x in neg_nhc_curves])
    lp_tau20 = np.array([x[1] for x in neg_nhc_curves if x[2] >= 20.0 - 1e-8])
    print(
        f"\nCurves on negative NHC candidates at tip: count={len(tip_vals)}, "
        f"pct(50,95,99,100)={np.round(np.percentile(tip_vals, [50, 95, 99, 100]), 4)}"
    )
    if len(tip_tau20):
        print(f"  subset with tau_d >= 20: count={len(tip_tau20)}, max={tip_tau20.max():.4f}")
    print(
        f"Selected NHC curves on LP slice (t_C=1): count={len(lp_vals)}, "
        f"pct(50,95,99,100)={np.round(np.percentile(lp_vals, [50, 95, 99, 100]), 4)}"
    )
    if len(lp_tau20):
        print(f"  subset with tau_d >= 20: count={len(lp_tau20)}, max={lp_tau20.max():.4f}")

    # Mixed NHC summary
    mix_le45 = [x for x in mixed_nhc_info if x[2] <= 45.0 + 1e-8]
    print(
        f"\nMixed NHC sample points at -t_dd=0.25: total={len(mixed_nhc_info)}, "
        f"tau_d <= 45: {len(mix_le45)}, "
        f"min tau_d={min(x[2] for x in mixed_nhc_info):.2f}"
        if mixed_nhc_info
        else "none"
    )
    # Sample points outside the NHC selection
    mixed_tun_tau45.sort(key=lambda z: -z[5])
    print(
        f"Mixed non-NHC sample points (trials 0..179) with -t_dd=0.25, tau_d<=45, R>1: {len(mixed_tun_tau45)}"
    )
    for item in mixed_tun_tau45[:5]:
        print("  ", item)

    # Pure C_4 coupling bounds
    alpha3_low_msusy = 1.0 / 24.6  # 2605.03963v4 eq. (2.48)
    alpha3_max = 1.0 / 19.9  # M_SUSY=1e4, mu=4e9 (our 1-loop RG below)
    c4_bulk_bound_246 = alpha3_low_msusy / math.pi  # lambda_u = lambda_d = 1
    c4_bulk_bound_199 = alpha3_max / math.pi
    c4_curve_R_le_one = 1.0 / math.pi  # R <= 1, gamma_q <= 1 (4 Weyl quarks)
    print("\nPure C_4 leading large-volume scales (C_auu^0 + C_add^0):")
    print(f"  Bulk/single-cycle (lambda<=1, tau_3=24.6): <= {c4_bulk_bound_246:.4f}")
    print(f"  Bulk/single-cycle (lambda<=1, tau_3=19.9): <= {c4_bulk_bound_199:.4f}")
    print(f"  Curve-localized in the analytic cases (R<=1, gamma<=1): <= {c4_curve_R_le_one:.4f}")
    print(
        f"  Illustrative scale for sampled LP points with tau_3>=20 (R_max={lp_tau20.max() if len(lp_tau20) else 0:.4f}): "
        f"<= {(lp_tau20.max() if len(lp_tau20) else 0) / math.pi:.4f}"
    )

    OUT["part1"] = {
        "n_trials": n_trials,
        "n_valid": n_valid,
        "lp_audit": lp_audit,
        "identity_M_err": M_err,
        "identity_Kinv_rel_err": float(Kinv_err),
        "identity_R_err": float(max_id_err),
        "conv_h11": conv_h11,
        "conv_N": conv_N,
        "n_neg_nhc": sum(m[2] for m in per_trial_meta),
        "n_neg_nhc_curves_tip": int(len(tip_vals)),
        "neg_nhc_tip_median": float(np.median(tip_vals)),
        "n_neg_nhc_curves_lp": int(len(lp_vals)),
        "neg_nhc_lp_median": float(np.median(lp_vals)),
        "neg_nhc_lp_p95": float(np.percentile(lp_vals, 95)),
        "lp_scope": "Minimum of -t_dd restricted to t_C=1. Tau cuts apply to the returned points.",
        "mixed_scope": "Minimum adjacent curve sum at -t_dd=0.25, not a minimization of tau_d.",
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
            {
                "h11": int(z[0]),
                "trial": int(z[1]),
                "div": int(z[2]),
                "tau_d": round(z[3], 3),
                "V": round(z[4], 2),
                "maxR_asym": round(z[5], 4),
                "R_exact_at_V": round(z[6], 4),
                "curve": {"j": z[7][0], "dc": z[7][1], "tc": round(z[7][2], 3), "tau_j": round(z[7][3], 3)},
            }
            for z in mixed_tun_tau45[:3]
        ],
        "c4_bulk_bound_tau246": round(c4_bulk_bound_246, 5),
        "c4_bulk_bound_tau199": round(c4_bulk_bound_199, 5),
        "c4_curve_R_le_one": round(c4_curve_R_le_one, 5),
    }


# ==============================================================================
# PART 2: 4-STACK U(3)_a x U(2)_b x U(1)_c x U(1)_d M1 MODEL & 5-AXION SYSTEM
# ==============================================================================

# Five phases (theta_a, theta_b, theta_c, theta_d, alpha_Phibar), diagonal metric.
# (U(1)_{3(B-L)} eats an orthogonal orientifold-odd C_2/B_2 axion c_-.)
# Rows are local shift vectors for a,b,c,d. Their first four columns
# factorize the cubic anomaly tensor. The last is Q_I(Phi_bar).
SHIFTS = np.array([[0, -9, 18, 0, 0], [2, 2, 0, -2, -2], [0, 0, 0, 0, 0], [0, 3, -6, 0, 0]], dtype=int)


def solve_5axion(f3, fb, fc, fd, vphi, ms_val, label=""):
    fs = np.array([f3, fb, fc, fd, vphi], dtype=float)
    qa, qb = SHIFTS[:2]
    gq = np.array([1, 0, 0, 0, 1], dtype=float)
    assert abs(gq @ qb) < 1e-12 and abs(gq @ qa) < 1e-12
    e1, e2 = qb * fs, qa * fs
    gc = gq / fs
    M = np.vstack([e1 / np.linalg.norm(e1), e2 / np.linalg.norm(e2), gc / np.linalg.norm(gc)])
    _, _, Vt = np.linalg.svd(M)
    V_alp = Vt[3:].T  # (5, 2)
    f_a = 1.0 / np.linalg.norm(gc)
    m_a_meV = 5.7e9 / f_a
    w_open = float((gc * f_a / fs)[4] * f_a)
    assert abs(w_open - f3**2 / (f3**2 + vphi**2)) < 1e-12
    alp_ta = (V_alp / fs[:, None])[0, :]
    alp_alpha = (V_alp / fs[:, None])[4, :]
    alp_tb = (V_alp / fs[:, None])[1, :]
    alp_tc = (V_alp / fs[:, None])[2, :]
    alp_td = (V_alp / fs[:, None])[3, :]
    # Gauge invariance: theta_em = (1/6)*theta_a + theta_b + (1/2)*(theta_c+theta_d) + (2/3)*alpha_Phibar
    q_em = np.array([1.0 / 6.0, 1.0, 0.5, 0.5, 2.0 / 3.0], dtype=float)
    assert abs(q_em @ qb) < 1e-12 and abs(q_em @ qa) < 1e-12
    assert np.max(np.abs(M @ V_alp)) < 1e-14
    assert np.linalg.norm(alp_ta + alp_alpha) < 1e-13 * np.linalg.norm(alp_alpha)
    # ALP_1 carries the entire *residual* projection of alpha_Phibar.
    aq = float(np.linalg.norm(alp_alpha))
    # Independent analytic projection after removing the two gauge directions
    # and the QCD direction. This check is sensitive at aq ~ 1e-9 GeV^-1.
    S = f3**2 + vphi**2
    H = fd**2 + 4 * fb**2 * fc**2 / (fb**2 + 4 * fc**2)
    assert math.isclose(aq**2, H / (S * (S + H)), rel_tol=1e-12)
    u1 = alp_alpha / aq
    u2 = np.array([-u1[1], u1[0]])
    c_em_vec = (1.0 / 6.0) * alp_ta + alp_tb + 0.5 * (alp_tc + alp_td) + (2.0 / 3.0) * alp_alpha
    assert np.linalg.norm(c_em_vec - (alp_tb + 0.5 * (alp_tc + alp_td) + 0.5 * alp_alpha)) < 1e-13 * aq
    assert abs(alp_alpha @ u2) < 1e-13 * aq
    tb = opt_tanb(w_open, PEAK_N, PEAK_Y)
    uv_alp, ir_alp = m1_quarks(1.0, tb)
    s2 = uv_alp[0]
    Cp_alp, Cn_alp = alp_nucleons(tb)
    Cp_pk, Cn_pk = alp_nucleons(tb, PEAK_N, PEAK_Y)
    mp, me, alpha_em = M_N_GEV, M_E_GEV, ALPHA_EM
    gap_res = mp * aq * abs(Cp_alp)
    gan_res = mp * aq * abs(Cn_alp)
    gN_rss = math.hypot(gap_res, gan_res)
    # With delta_e = s_beta^2, the open electron current cancels at tree level.
    # Only the photon-induced piece and an unmixed comparison are evaluated.
    g_ag1 = float((alpha_em / (2 * math.pi)) * abs(c_em_vec @ u1))
    g_ag2 = float((alpha_em / (2 * math.pi)) * abs(c_em_vec @ u2))
    gae_1l_1 = float((3 * alpha_em**2 / (4 * math.pi**2)) * abs(c_em_vec @ u1) * math.log(f_a / me) * me)
    gae_noMix_1 = float(me * s2 * aq)
    # Implied |t_II| = ms^2 / (2*pi*g_s^2*f_I^2) (with K_TTbar ~ 1/(4 V |t_II|), theta_YM = 2*pi*theta,
    # L = -M_pl^2 K_TTbar (d theta)^2 = -0.5 [M_pl^2/(8 pi^2 V |t_II|)] (d theta_YM)^2, m_s = g_s M_pl/sqrt(4 pi V)).
    t_imp = [round(ms_val**2 / (2 * math.pi * f**2), 1) for f in (f3, fb, fc, fd)]
    E_over_N_eff = (1.0 / 6.0) * (1.0 - w_open) + (2.0 / 3.0) * w_open
    print(
        f"  {label}: m_a={m_a_meV:5.1f} meV, w={w_open:.4f}, E/N_eff={E_over_N_eff:.4f}, "
        f"g_N,res={gN_rss:.2e} (p={gap_res:.2e},n={gan_res:.2e}), "
        f"gae_1l={gae_1l_1:.1e} [noMix={gae_noMix_1:.1e}], "
        f"g_ag=({g_ag1:.2e}, {g_ag2:.2e}), |t_II|={t_imp}"
    )
    return {
        "label": label,
        "f_input_GeV": [f3, fb, fc, fd, vphi],
        "ms_GeV": ms_val,
        "volume": (2.435e18 / ms_val) ** 2 / (4 * math.pi),
        "t_II_implied": t_imp,
        "f_a_GeV": float(f_a),
        "m_a_meV": float(m_a_meV),
        "w_open": w_open,
        "E_over_N_eff": E_over_N_eff,
        "tanb": tb,
        "aq_ALP1_GeVinv": aq,
        "ALP1_UV_udst": list(uv_alp),
        "ALP1_2GeV_uds": list(ir_alp),
        "Cp_ALP1_vac": Cp_alp,
        "Cn_ALP1_vac": Cn_alp,
        "Cp_ALP1_peak": Cp_pk,
        "Cn_ALP1_peak": Cn_pk,
        "g_ap_res": gap_res,
        "g_an_res": gan_res,  # magnitudes as in the original table
        "g_N_rss_res": gN_rss,
        "g_N_rss_res_peak": mp * aq * math.hypot(Cp_pk, Cn_pk),
        "g_ae_res_1loop": float(f"{gae_1l_1:.3e}"),
        "g_ae_res_noMix": float(f"{gae_noMix_1:.3e}"),
        "g_agamma_ALP1_GeVinv": float(f"{g_ag1:.3e}"),
        "g_agamma_ALP2_GeVinv": float(f"{g_ag2:.3e}"),
    }


def run_part2():
    print("\n" + "=" * 72)
    print("PART 2: 4-STACK U(3)_a x U(2)_b x U(1)_c x U(1)_d M1 GREEN-SCHWARZ MODEL")
    print("=" * 72)

    # All LH Weyl chiral superfields: (name, mult, d3, d2, Qa, Qb, Qc, Qd).
    # Base 4-stack assignment and 4 Higgs doublets follow Ibanez, Marchesano &
    # Rabadan, arXiv:hep-th/0105155 (Tables 1 & 3 and footnote 6, b <-> b*),
    # modified by flipping one lepton doublet (L_3: b->d to b'->d) and adding
    # the U(2)_b conjugate antisymmetric singlet Phi_bar (b'->b, n_A = -1).
    # The geometry and an independent mass for 3(B-L) are assumptions.
    # A Majorana mass would require an additional source of (0,0,-2,-2).
    fields = [
        ("Q_12", 2, 3, 2, 1, -1, 0, 0),
        ("Q_3", 1, 3, 2, 1, 1, 0, 0),
        ("u_c", 3, 3, 1, -1, 0, 1, 0),
        ("d_c", 3, 3, 1, -1, 0, -1, 0),
        ("L_12", 2, 1, 2, 0, 1, 0, -1),
        ("L_3", 1, 1, 2, 0, -1, 0, -1),
        ("e_c", 3, 1, 1, 0, 0, -1, 1),
        ("nu_c", 3, 1, 1, 0, 0, 1, 1),
        ("Hu_1", 1, 1, 2, 0, 1, -1, 0),
        ("Hu_2", 1, 1, 2, 0, -1, -1, 0),
        ("Hd_1", 1, 1, 2, 0, -1, 1, 0),
        ("Hd_2", 1, 1, 2, 0, 1, 1, 0),
        ("Phi_bar", 1, 1, 1, 0, -2, 0, 0),
    ]
    N_vec = [3, 2, 1, 1]
    unames = ["a", "b", "c", "d"]
    c_Y = np.array([1.0 / 6.0, 0.0, -0.5, 0.5])
    c_BL = np.array([1.0, 0.0, 0.0, 3.0])  # 3(B-L) = Q_a + 3 Q_d

    # 2a. Local chiral-index conditions, not global tadpole equations.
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
    print("Local chiral-index checks:", tadpoles)

    # 2b. Exact anomalies (SU(3)^3, SU(2) Witten parity, SU(N_J)^2 U(1)_I, U(1)_I U(1)_J^2, U(1)_I U(1)_J U(1)_K, grav^2 U(1)_I)
    a333 = sum(f[1] * f[3] * (1 if f[4] > 0 else -1) for f in fields if f[2] == 3)
    assert a333 == 0
    n_su2_doublets = sum(f[1] * f[2] for f in fields if f[3] == 2)
    assert n_su2_doublets == 16 and n_su2_doublets % 2 == 0
    A_nonab = np.zeros((4, 2))
    A_ab2 = np.zeros((4, 4))
    A_grav = np.zeros(4)
    for idx in range(4):
        A_nonab[idx, 0] = sum(f[1] * f[3] * f[4 + idx] * 0.5 for f in fields if f[2] == 3)
        A_nonab[idx, 1] = sum(f[1] * f[2] * f[4 + idx] * 0.5 for f in fields if f[3] == 2)
        A_grav[idx] = sum(f[1] * f[2] * f[3] * f[4 + idx] for f in fields)
        for J in range(4):
            A_ab2[idx, J] = sum(f[1] * f[2] * f[3] * f[4 + idx] * (f[4 + J] ** 2) for f in fields)
    # Check off-diagonal Green-Schwarz factorization.
    for idx in range(4):
        for J in range(2):
            if idx != J:
                assert abs(A_ab2[idx, J] / (2 * N_vec[J]) - A_nonab[idx, J]) < 1e-12
    # Compute all ordered Abelian triples directly as integers. In particular,
    # a diagonal (I,I,I) entry has three equal contributions to the polynomial.
    assert np.array_equal(SHIFTS[:, :2], -2 * A_nonab)
    assert np.array_equal(SHIFTS[:, 4], np.array(fields[-1][4:]))
    tensor = np.zeros((4, 4, 4), dtype=int)
    for idx in range(4):
        for J in range(4):
            for K in range(4):
                tensor[idx, J, K] = sum(f[1] * f[2] * f[3] * f[4 + idx] * f[4 + J] * f[4 + K] for f in fields)
                predicted = -sum(
                    N_vec[j] * SHIFTS[i, j] for i, j, k in ((idx, J, K), (J, K, idx), (K, idx, J)) if j == k
                )
                assert tensor[idx, J, K] == predicted
    # The cubic polynomial vanishes on the span of Y and 3(B-L). Mixed
    # triangles involving the massive Abelian directions need not vanish.
    for cname, cvec in [("U(1)_Y", c_Y), ("U(1)_{3(B-L)}", c_BL)]:
        assert np.allclose(cvec @ SHIFTS, 0)
        assert np.allclose(cvec @ A_nonab, 0.0)
        assert np.allclose(cvec @ A_ab2, 0.0)
        assert abs(cvec @ A_grav) < 1e-12
        assert abs(sum(f[1] * f[2] * f[3] * (cvec @ np.array(f[4:8])) ** 3 for f in fields)) < 1e-12
    # Check the selected mixed coefficients and q_d = -(1/3) q_a
    assert np.allclose(A_nonab[2], 0.0) and np.allclose(A_ab2[2], 0.0)
    assert np.allclose(A_nonab[3], -A_nonab[0] / 3.0) and np.allclose(A_ab2[3], -A_ab2[0] / 3.0)
    # Exact gravitational orientifold relation A_{I, grav} = 3 N_I n_A
    for idx in range(4):
        assert A_grav[idx] == 3 * N_vec[idx] * tadpoles[unames[idx]]["n_A"]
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
            E_pq += f[1] * f[2] * ((0.5 + Y) ** 2 + (-0.5 + Y) ** 2) * Qb
        else:
            E_pq += f[1] * f[2] * (Y**2) * Qb
    assert abs(E_pq / N_pq - 2.0 / 3.0) < 1e-12
    print(
        f"Checked 64 cubic tensor entries and vanishing Y and 3(B-L) shifts in this sector. "
        f"N_PQ={N_pq:+.1f}, E_PQ={E_pq:+.4f}, E/N={E_pq / N_pq:.6f}"
    )
    print(
        f"A_nonab (33,22):\n{A_nonab}\nA_ab2/(2N):\n{A_ab2 / (2 * np.array(N_vec))[None, :]}\nA_grav: {A_grav}"
    )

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
    forbidden_ops = [
        ("Hu_1 Hd_2", ["Hu_1", "Hd_2"]),
        ("Hu_2 Hd_1", ["Hu_2", "Hd_1"]),
        ("Q_3 u_c Hu_1", ["Q_3", "u_c", "Hu_1"]),
        ("Q_12 u_c Hu_2", ["Q_12", "u_c", "Hu_2"]),
        ("Q_3 d_c Hd_2", ["Q_3", "d_c", "Hd_2"]),
        ("Q_12 d_c Hd_1", ["Q_12", "d_c", "Hd_1"]),
        ("Phi_bar Hu_2 Hd_1", ["Phi_bar", "Hu_2", "Hd_1"]),
    ]
    for nm, fls in forbidden_ops:
        assert not np.all(sum(qd[x] for x in fls) == 0)
    # Local matter parity Z_2^M = (-1)^{Q_a + 3 Q_d}
    for nm, m, d3, d2, qa, qb, qc, qd_ in fields:
        par = (-1) ** (qa + 3 * qd_)
        expected = -1 if nm in {"Q_12", "Q_3", "u_c", "d_c", "L_12", "L_3", "e_c", "nu_c"} else +1
        assert par == expected, f"Parity mismatch for {nm}: {par}"
    print("11 allowed and 7 forbidden charge sums checked, along with matter parity.")

    # Verify that the matter charges actually give the axial UV inputs of
    # m1_quarks. The coefficients are affine functions of sin^2(beta).
    def axial_before_mixing(left, right_c, tanb):
        d = (1.0 - tanb**2) / (1.0 + tanb**2)
        effective = np.array([0.0, 1.0, 0.0, 0.0]) - 2 * d * c_Y
        return float((qd[left] + qd[right_c]) @ effective / (2 * N_pq))

    for tanb in (0.5, 1.0, 2.5):
        from_fields = [
            axial_before_mixing(left, right, tanb)
            for left, right in [("Q_12", "u_c"), ("Q_12", "d_c"), ("Q_12", "d_c"), ("Q_3", "u_c")]
        ]
        assert np.allclose(from_fields, m1_quarks(1.0, tanb)[0], rtol=0, atol=1e-14)
        assert abs(axial_before_mixing("Q_3", "d_c", tanb) + from_fields[0]) < 1e-14
        assert abs(axial_before_mixing("L_12", "e_c", tanb) + from_fields[0]) < 1e-14
        assert abs(axial_before_mixing("L_3", "e_c", tanb) - from_fields[1]) < 1e-14

    # 2c'. Quantitative comparison with Ibanez, Marchesano & Rabadan (IMR),
    # arXiv:hep-th/0105155 (Table 1, footnote 6 b <-> b* orientation, Table 3).
    imr_tab1 = [
        ("Q_L", 1, 3, 2, 1, -1, 0, 0),
        ("q_L", 2, 3, 2, 1, 1, 0, 0),
        ("u_c", 3, 3, 1, -1, 0, 1, 0),
        ("d_c", 3, 3, 1, -1, 0, -1, 0),
        ("L", 3, 1, 2, 0, -1, 0, -1),
        ("e_c", 3, 1, 1, 0, 0, -1, 1),
        ("nu_c", 3, 1, 1, 0, 0, 1, 1),
    ]
    imr_alt = [
        ("Q_12", 2, 3, 2, 1, -1, 0, 0),
        ("Q_3", 1, 3, 2, 1, 1, 0, 0),
        ("u_c", 3, 3, 1, -1, 0, 1, 0),
        ("d_c", 3, 3, 1, -1, 0, -1, 0),
        ("L_123", 3, 1, 2, 0, 1, 0, -1),
        ("e_c", 3, 1, 1, 0, 0, -1, 1),
        ("nu_c", 3, 1, 1, 0, 0, 1, 1),
    ]
    imr_table3_higgs = {
        "Hu_1": ("h_1", 1, -1, 0.5),
        "Hd_1": ("h_2", -1, 1, -0.5),
        "Hu_2": ("H_1", -1, -1, 0.5),
        "Hd_2": ("H_2", 1, 1, -0.5),
    }
    for name, (_, qb_h, qc_h, y_h) in imr_table3_higgs.items():
        qvec = qd[name]
        assert qvec.tolist() == [0, qb_h, qc_h, 0]
        assert abs(float(c_Y @ qvec) - y_h) < 1e-12
    assert np.array_equal(qd["Hu_1"] + qd["Hd_2"], np.array([0, 2, 0, 0]))

    def imr_diagnostics(spec, shifts_4x4):
        n_pq = sum(f[1] * f[3] * f[5] * 0.5 for f in spec if f[2] == 3)
        e_pq = 0.0
        for f in spec:
            y_val = float(c_Y @ np.array(f[4:8]))
            qb_val = f[5]
            if f[3] == 2:
                e_pq += f[1] * f[2] * ((0.5 + y_val) ** 2 + (-0.5 + y_val) ** 2) * qb_val
            else:
                e_pq += f[1] * f[2] * (y_val**2) * qb_val
        a_su2_b = sum(f[1] * f[2] * f[5] * 0.5 for f in spec if f[3] == 2)
        a_grav_b = sum(f[1] * f[2] * f[3] * f[5] for f in spec)
        tr_qb3 = sum(f[1] * f[2] * f[3] * (f[5] ** 3) for f in spec)
        fund_b = sum(f[1] * ((f[2] * f[3]) // 2) * f[5] for f in spec if abs(f[5]) == 1)
        for ii in range(4):
            for jj in range(4):
                for kk in range(4):
                    tr = sum(f[1] * f[2] * f[3] * f[4 + ii] * f[4 + jj] * f[4 + kk] for f in spec)
                    pred = -sum(
                        N_vec[j_] * shifts_4x4[i_, j_]
                        for i_, j_, k_ in ((ii, jj, kk), (jj, kk, ii), (kk, ii, jj))
                        if j_ == k_
                    )
                    assert tr == pred, f"IMR cubic mismatch at {(ii, jj, kk)}"
        assert np.allclose(c_Y @ shifts_4x4, 0) and np.allclose(c_BL @ shifts_4x4, 0)
        return {
            "N_PQ": float(n_pq),
            "E_PQ": float(e_pq),
            "E_over_N": float(e_pq / n_pq),
            "fund_net_b": int(fund_b),
            "A_SU2_Qb": float(a_su2_b),
            "A_grav_Qb": int(a_grav_b),
            "Tr_Qb3": int(tr_qb3),
            "q_b_row": shifts_4x4[1].tolist(),
        }

    q_imr_tab1 = np.array([[0, -9, 18, 0], [-2, 0, 0, 6], [0, 0, 0, 0], [0, 3, -6, 0]], dtype=int)
    q_imr_alt = np.array([[0, -9, 18, 0], [2, 0, 0, -6], [0, 0, 0, 0], [0, 3, -6, 0]], dtype=int)
    imr_tab1_diag = imr_diagnostics(imr_tab1, q_imr_tab1)
    imr_alt_diag = imr_diagnostics(imr_alt, q_imr_alt)
    assert abs(imr_tab1_diag["E_over_N"] + 4.0 / 3.0) < 1e-12
    assert abs(imr_alt_diag["E_over_N"] + 4.0 / 3.0) < 1e-12
    # Universal charged-lepton coupling in IMR (b <-> b*): all 3 L have (0,1,0,-1)
    for tanb in (0.5, 1.0, 2.5):
        s2 = tanb**2 / (1.0 + tanb**2)
        d_beta = 1.0 - 2.0 * s2
        eff = np.array([0.0, 1.0, 0.0, 0.0]) - 2 * d_beta * c_Y
        c_lep_imr = float((np.array([0, 1, 0, -1]) + qd["e_c"]) @ eff / (2 * imr_alt_diag["N_PQ"]))
        assert abs(c_lep_imr + s2) < 1e-14
    # Intermediate check: flipping L_3 without adding Phi_bar leaves fund_net_b = -2
    imr_flipped_only = [f for f in fields if f[0] not in {"Hu_1", "Hu_2", "Hd_1", "Hd_2", "Phi_bar"}]
    fund_b_flipped_only = sum(f[1] * ((f[2] * f[3]) // 2) * f[5] for f in imr_flipped_only if abs(f[5]) == 1)
    assert fund_b_flipped_only == -2
    imr_comparison = {
        "source": "Ibanez, Marchesano and Rabadan, arXiv:hep-th/0105155 (Tables 1 & 3, footnote 6)",
        "table1": imr_tab1_diag,
        "footnote6_b_swapped": imr_alt_diag,
        "modified_local": {
            "N_PQ": float(N_pq),
            "E_PQ": float(E_pq),
            "E_over_N": float(E_pq / N_pq),
            "fund_net_b": int(tadpoles["b"]["fund_net"]),
            "n_A_b": int(tadpoles["b"]["n_A"]),
            "total_chiral_index_b": int(tadpoles["b"]["total"]),
            "A_SU2_Qb": float(A_nonab[1, 1]),
            "A_grav_Qb": int(A_grav[1]),
            "Tr_Qb3": int(tensor[1, 1, 1]),
            "q_b_row": SHIFTS[1, :4].tolist(),
            "q_b_open_shift": int(SHIFTS[1, 4]),
        },
        "flipped_L3_without_Phi_bar_fund_net_b": int(fund_b_flipped_only),
        "table3_higgs_map": {k: v[0] for k, v in imr_table3_higgs.items()},
    }
    print(
        f"IMR (hep-th/0105155) comparison: E/N={imr_alt_diag['E_over_N']:.6f} -> {E_pq / N_pq:.6f}, "
        f"q_b={imr_alt_diag['q_b_row']} -> {SHIFTS[1, :4].tolist()} (open {int(SHIFTS[1, 4])}), "
        f"Tr(Qb^3)={imr_alt_diag['Tr_Qb3']} -> {int(tensor[1, 1, 1])}"
    )

    # 2d. 1-loop gauge coupling running (incl. 4HDM: 2 pairs of (H_u, H_d) in MSSM or 4 doublets in SM)
    MZ = 91.1876
    ainv_MZ = np.array([59.0, 29.6, 8.5])  # GUT-norm (alpha_1 = 5/3 alpha_Y)
    b_SM_4HDM = np.array([41 / 10 + 3 / 10, -19 / 6 + 3 / 6, -7.0])
    b_MSSM_2p = np.array([33 / 5 + 3 / 5, 1.0 + 1.0, -3.0])  # 2 pairs of (Hu, Hd)
    rg_table = []
    print("\n1-loop gauge coupling running (4-Higgs-doublet model):")
    for mu in [1e9, 4e9, 1e10]:
        for MS in [1e4, 1e6, 1e7, mu]:
            ainv = (
                ainv_MZ
                - (b_SM_4HDM / (2 * math.pi)) * math.log(MS / MZ)
                - (b_MSSM_2p / (2 * math.pi)) * math.log(mu / MS)
            )
            aYinv = (5.0 / 3.0) * ainv[0]
            tau_cd = aYinv - ainv[2] / 6.0  # (tau_c + tau_d)/2
            print(
                f"  mu={mu:.0e}, M_SUSY={MS:.0e}: a3^-1={ainv[2]:5.2f}, a2^-1={ainv[1]:5.2f}, "
                f"aY^-1={aYinv:5.2f}, (tau_c+tau_d)/2={tau_cd:5.2f}"
            )
            rg_table.append(
                {
                    "mu_GeV": mu,
                    "M_SUSY_GeV": MS,
                    "a3_inv": round(float(ainv[2]), 2),
                    "a2_inv": round(float(ainv[1]), 2),
                    "aY_inv": round(float(aYinv), 2),
                    "tau_cd_avg": round(float(tau_cd), 2),
                }
            )
    # Also check E3 instanton suppression at M_pl=2.435e18, V=2.5e16 (N=8,791), gs=1
    M_pl = 2.435e18
    V_bench = 2.5e16
    m_s_bench = M_pl / math.sqrt(4 * math.pi * V_bench)
    Lambda_QCD4 = (0.0755) ** 4
    print(f"\nBenchmark N~8,791: V={V_bench:.1e}, m_s={m_s_bench:.2e} GeV")

    def e3_amplitude(tau):
        return (8 * math.pi * tau / (128.0 * V_bench**2)) * (M_pl**4) * math.exp(-2 * math.pi * tau)

    tau_equal = brentq(lambda t: e3_amplitude(t) / Lambda_QCD4 - 1, 16, 17)
    e3_table = []
    for tau in [16.0, 17.0, 18.0, 20.0, 21.0, 22.0, 22.8, 22.82, 25.0, 67.0]:
        lam4 = e3_amplitude(tau)
        ratio = lam4 / Lambda_QCD4
        print(f"  tau={tau:5.2f}: Lambda_E3^4={lam4:.2e} GeV^4, ratio/Lambda_QCD^4={ratio:.2e}")
        e3_table.append({"tau": tau, "Lambda_E3_4_GeV4": lam4, "ratio_to_QCD": ratio})

    print("\n5-axion diagonalization (alpha-aligned ALP basis; U(1)_{3(B-L)} eats odd C_2/B_2 axion):")
    V_fit = 10 ** (4.7 * math.log10(8791) - 2.1)
    ms_fit = 2.435e18 / math.sqrt(4 * math.pi * V_fit)
    V_10k = 10 ** (4.7 * math.log10(10000) - 2.1)
    ms_10k = 2.435e18 / math.sqrt(4 * math.pi * V_10k)
    ax_benches = [
        solve_5axion(3.8e8, 3.8e8, 3.8e8, 3.8e8, 5.0e7, m_s_bench, "B1 (all local 3.8e8, vp=5e7)"),
        solve_5axion(3.8e8, 2.21e8, 1.49e8, 1.49e8, 6.0e7, m_s_bench, "B2 (N=8791 V=2.5e16, vp=6e7)"),
        solve_5axion(3.8e8, 2.21e8, 1.49e8, 1.49e8, 8.0e7, m_s_bench, "B3 (N=8791 V=2.5e16, vp=8e7)"),
        solve_5axion(3.2e8, 2.11e8, 1.43e8, 1.43e8, 6.0e7, ms_fit, "B4 (N=8791 fit V=2.74e16, vp=6e7)"),
        solve_5axion(2.3e8, 1.55e8, 1.06e8, 1.06e8, 5.0e7, ms_10k, "B5 (N=10000 fit V=5.01e16, vp=5e7)"),
        solve_5axion(3.8e8, 2.40e8, 1.70e8, 1.70e8, 6.0e7, m_s_bench, "B6 (N=8791 tighter, vp=6e7)"),
    ]

    OUT["part2"] = {
        "tadpoles": tadpoles,
        "local_shifts": SHIFTS.tolist(),
        "abelian_cubic_entries_checked": int(tensor.size),
        "charged_fields": {f[0]: list(f[1:]) for f in fields},
        "field_columns": ["multiplicity", "dim3", "dim2", "Qa", "Qb", "Qc", "Qd"],
        "allowed_ops": [nm for nm, _ in allowed_ops],
        "forbidden_ops": [nm for nm, _ in forbidden_ops],
        "A_nonab": A_nonab.tolist(),
        "A_ab2": A_ab2.tolist(),
        "A_grav": A_grav.tolist(),
        "E_over_N": float(E_pq / N_pq),
        "imr_comparison": imr_comparison,
        "rg_table": rg_table,
        "e3_table": e3_table,
        "tau_E3_equal_QCD": tau_equal,
        "V_fit_8791": V_fit,
        "V_fit_10000": V_10k,
        "m_s_bench_GeV": float(f"{m_s_bench:.3e}"),
        "axion_benchmarks": ax_benches,
    }


# ==============================================================================
# SHARED MATCHING FOR THE QCD AXION AND THE RESIDUAL ALP
# ==============================================================================

# FLAG 2024 inputs (arXiv:2410.04613 Sec. II.1)
PEAK_N, PEAK_Y = 0.98, 0.25
z0 = 0.465
w0 = 0.0233
Du, Dd, Ds = 0.847, -0.407, -0.035
gA0_exp = 1.2754
g0ud = Du + Dd  # 0.440
# 1-loop top-Yukawa RG coefficients at f_a = 1e8 GeV (2410.04613 Sec. II.1)
rt_u, rt_d, rt_s = -0.2276, 0.2290, 0.2290


def m1_quarks(weight, tanb, use_rg=True):
    """Return (u,d,s,t) before running and (u,d,s) at 2 GeV.

    weight=w_open for the QCD axion, 1 for ALP_1 per unit open phase.
    The dimensional factor 1/f_a or aq is applied only to the matched result.
    Both particles have the same Higgs angle and the same r_q^t coefficients.
    """
    s2 = tanb**2 / (1.0 + tanb**2)
    c2 = 1.0 - s2
    uv = (weight * s2, weight * c2, weight * c2, -weight * c2)
    ct = uv[3]
    ir = tuple(q + r * ct for q, r in zip(uv[:3], (rt_u, rt_d, rt_s))) if use_rg else uv[:3]
    return uv, ir


def gdC_cp_cn(w_open, tanb, use_rg=True):
    """Auxiliary coefficient comparison using arXiv:1511.02867 Eq. (50).

    Feeding evolved u,d,s into this UV fit is only a numerical diagnostic.
    """
    (cc0, _, _, ct0), (cu, cd, cs) = m1_quarks(w_open, tanb, use_rg)
    cb0 = -cc0
    cp = -0.47 + 0.88 * cu - 0.39 * cd - 0.038 * cs - 0.012 * cc0 - 0.009 * cb0 - 0.0035 * ct0
    cn = -0.02 + 0.88 * cd - 0.39 * cu - 0.038 * cs - 0.012 * cc0 - 0.009 * cb0 - 0.0035 * ct0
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
    if model not in ("const", "park", "quarter_shift"):
        raise ValueError(f"Unknown axial response: {model}")
    if model == "const" or n_over_n0 <= 0:
        return gA0_exp
    kF = 270.0 * (n_over_n0 ** (1.0 / 3.0))
    x = mpi / kF
    I_x = 1.0 - 3.0 * x**2 + 3.0 * (x**3) * math.atan(1.0 / x)
    n_val = n_over_n0 * n0_MeV3
    corr = (n_val / (fpi**2 * Lam_chi)) * (
        cD_c / (4.0 * gA0_exp) - (I_x / 3.0) * (c43_c + Lam_chi / (2.0 * mN))
    )
    if model == "quarter_shift":
        # Sensitivity test only. Retain one quarter of the Park shift.
        corr *= 0.25
    return gA0_exp * (1.0 + corr)


def cp_cn_medium(weight, tanb, n_over_n0=0.0, Yp=0.3, kappa=0.0, gA_model="park", use_rg=True, *, gluon=1):
    """Return (p,n,p+n,p-n) for gluon anomaly 1 (QCD) or 0 (ALP).

    See arXiv:2410.04613v2 Eqs. (4)-(6), (18)-(22), (24).
    Only a QCD-anomalous field has the chiral-rotation subtraction.
    """
    _, (cu, cd, cs) = m1_quarks(weight, tanb, use_rg)
    Z = 1.0 - 2.0 * b2 * (1.0 - 2.0 * Yp) * n_over_n0
    W = 1.0 - (b1 + b2 * (1.0 - 2.0 * Yp) - b3) * n_over_n0
    z = z0 * Z
    w = w0 * W
    g0_n = g0ud * (1.0 + kappa * n_over_n0)
    gA_n = gA_in_medium(n_over_n0, model=gA_model)
    subtraction = gluon / (1.0 + z + w)
    c_sum = (cu + cd - (1.0 + z) * subtraction) * g0_n + 2.0 * (cs - w * subtraction) * Ds
    c_diff = (cu - cd - (1.0 - z) * subtraction) * gA_n
    return 0.5 * (c_sum + c_diff), 0.5 * (c_sum - c_diff), c_sum, c_diff


def alp_nucleons(tanb, n_over_n0=0.0, Yp=0.3, kappa=0.0, gA_model="park"):
    """Per-unit-open-phase ALP_1 coefficients. There is no ALP_2 open phase."""
    return cp_cn_medium(1.0, tanb, n_over_n0, Yp, kappa, gA_model, gluon=0)[:2]


def opt_tanb(w_open, n_over_n0=0.0, Yp=0.3):
    """Original grid, minimizing the QCD isovector coupling, never re-fit for ALP_1."""
    grid = np.linspace(0.5, 2.5, 4001)
    vals = [abs(cp_cn_medium(w_open, tb, n_over_n0, Yp)[3]) for tb in grid]
    return float(grid[int(np.argmin(vals))])


# ==============================================================================
# PART 3: LOW-ENERGY MATCHING, FINITE-DENSITY EFFECTS & SN1987A EMISSIVITY
# ==============================================================================

# Schematic sampling points (radius in km, n/n0, Yp, T in MeV).
# No simulated data or radial bin widths. Maximum T defines the peak.
PNS_SHELLS = (
    (1.0, 1.80, 0.28, 17.0),
    (3.0, 1.65, 0.28, 19.0),
    (5.0, 1.45, 0.27, 23.0),
    (7.0, 1.20, 0.26, 30.0),
    (8.5, PEAK_N, PEAK_Y, 36.0),
    (10.0, 0.72, 0.23, 33.0),
    (11.5, 0.45, 0.20, 26.0),
    (13.0, 0.25, 0.16, 18.0),
    (15.0, 0.10, 0.12, 11.0),
    (17.0, 0.03, 0.10, 6.0),
)
M_N_GEV, M_E_GEV, ALPHA_EM = 0.93827, 0.511e-3, 1.0 / 137.036
K15_F = 3.8e8
SN_BOUND_SQ = 3.6e-19

# Springmann, Stadlbauer, Stelzl & Weiler, arXiv:2410.19902v2,
# Sec. III, Eqs. (12)-(15). The quoted f and m bounds are rounded
# independently. Use f throughout the luminosity rescaling.
SSSW = {
    "source": "https://arxiv.org/pdf/2410.19902v2#page=4",
    "channel": "QCD shift breaking, NN to NN a, published LO+NLO normalization",
    "time_s": 1.0,
    "L_nu_erg_per_s": 5.5e52,
    "CL_percent": 68,
    "f_lower_limit_GeV": {"central": 1.1e8, "plus": 0.4e8, "minus": 0.6e8},
    "m_upper_limit_meV": {"central": 53.0, "plus": 73.0, "minus": 13.0},
    "scope": "Separate rescaling, not added to the derivative shell ratios.",
}


def shift_breaking(f_a):
    """Approximate luminosity for the published channel in its own SN model.

    At fixed stellar input and for negligible axion mass, L scales as 1/f_a^2.
    Endpoint values vary the quoted f limit, not the local model or mixing.
    """
    lim = SSSW["f_lower_limit_GeV"]
    central = lim["central"]
    ratio = (central / f_a) ** 2
    return {
        "L_over_Lnu": ratio,
        "L_erg_per_s": ratio * SSSW["L_nu_erg_per_s"],
        "L_over_Lnu_at_f_limit_endpoints": [
            ((central - lim["minus"]) / f_a) ** 2,
            ((central + lim["plus"]) / f_a) ** 2,
        ],
        "above_central_f_lower_limit": f_a > central,
    }


def pns_proxy_integral(nucleons, inverse_scale, with_np=False):
    """Derivative-only sample sum. inverse_scale = 1/f_a for Q or aq for A."""
    if inverse_scale == 0:
        return 0.0
    total = 0.0
    for r, n, y, T in PNS_SHELLS:
        cp, cn = nucleons(n, y)
        val = (cn * (1.0 - y)) ** 2 + (cp * y) ** 2
        if with_np:
            val += 2.0 * y * (1.0 - y) * (cn**2 + cp**2)
        total += n**2 * T**3.5 * r**2 * val
    return total * inverse_scale**2


def k15_normalizations():
    """Both denominators use *vacuum* KSVZ coefficients at all sample points."""
    k_vac = cp_cn_medium(0.0, 1.0)[:2]
    return {
        name: pns_proxy_integral(lambda n, y: k_vac, 1.0 / K15_F, name == "np") for name in ("nonp", "np")
    }


def compare_benchmark(info, k15):
    """Compare the two ALP prescriptions at one fixed benchmark, without retuning."""
    label = info["label"].split()[0]
    if label.startswith("B"):
        label = "M1-" + label
    f_a = info["f_a_GeV"]
    w_open = info["w_open"]
    tb = info["tanb"]
    aq = info["aq_ALP1_GeVinv"]
    mass = 5.7e9 / f_a
    e_over_n = info["E_over_N_eff"]
    uv_q, ir_q = m1_quarks(w_open, tb)

    def qcd(n, y, kappa=0.0, gA_model="park"):
        return cp_cn_medium(w_open, tb, n, y, kappa, gA_model)[:2]

    def alp(n, y, kappa=0.0, gA_model="park"):
        return alp_nucleons(tb, n, y, kappa, gA_model) if aq else (0.0, 0.0)

    qv, qp = qcd(0.0, PEAK_Y), qcd(PEAK_N, PEAK_Y)
    av, ap = alp(0.0, PEAK_Y), alp(PEAK_N, PEAK_Y)
    # The same top term must run the direct current carried by both fields.
    # Check the identity Q = KSVZ + w_open A at every density before squaring.
    if aq:
        for _, n, y, _ in PNS_SHELLS + ((0.0, 0.0, PEAK_Y, 0.0),):
            k = cp_cn_medium(0.0, 1.0, n, y)[:2]
            for qn, kn, an in zip(qcd(n, y), k, alp(n, y)):
                assert math.isclose(qn, kn + w_open * an, rel_tol=0, abs_tol=2e-15)

    gqv = M_N_GEV * math.hypot(*qv) / f_a
    gqp = M_N_GEV * math.hypot(*qp) / f_a
    gav = M_N_GEV * math.hypot(*av) * aq
    gap = M_N_GEV * math.hypot(*ap) * aq
    if aq:
        assert math.isclose(gav, info["g_N_rss_res"], rel_tol=1e-13)
        assert math.isclose(gap, info["g_N_rss_res_peak"], rel_tol=1e-13)

    # Unitless g^2 ratios, summed incoherently over different emitted particles.
    vac = (gqv**2 + gav**2) / SN_BOUND_SQ
    peak = (gqp**2 + gap**2) / SN_BOUND_SQ
    peak_fixed = (gqp**2 + gav**2) / SN_BOUND_SQ
    values = {
        "label": label,
        "f_a_GeV": f_a,
        "m_a_meV": mass,
        "w_open": w_open,
        "E_over_N_eff": e_over_n,
        "tanb": tb,
        "aq_ALP1_GeVinv": aq,
        "QCD_UV_udst": list(uv_q),
        "QCD_2GeV_uds": list(ir_q),
        "cp_vac": qv[0],
        "cn_vac": qv[1],
        "cp_peak": qp[0],
        "cn_peak": qp[1],
        "g_ap_vac": M_N_GEV * abs(qv[0]) / f_a,
        "g_an_vac": M_N_GEV * abs(qv[1]) / f_a,
        "g_ap_peak": M_N_GEV * abs(qp[0]) / f_a,
        "g_an_peak": M_N_GEV * abs(qp[1]) / f_a,
        "g_rss_vac": gqv,
        "g_rss_peak_n098": gqp,
        "Cp_ALP1_vac": av[0],
        "Cn_ALP1_vac": av[1],
        "Cp_ALP1_peak": ap[0],
        "Cn_ALP1_peak": ap[1],
        "g_rss_alp1": gav,
        "g_rss_alp1_peak": gap,
        "g_tot_vac_sq_over_3p6em19": vac,
        "g_tot_peak_sq_over_3p6em19": peak,
        "g_tot_peak_vac_alp_sq_over_3p6em19": peak_fixed,
    }
    # Q is evaluated in medium. For each kernel the main result uses A in
    # medium too. The sensitivity column freezes only A at its evolved vacuum value.
    for suffix, reference in k15.items():
        use_np = suffix == "np"
        q = pns_proxy_integral(qcd, 1.0 / f_a, use_np) / reference
        a = pns_proxy_integral(alp, aq, use_np) / reference
        a_fixed = pns_proxy_integral(lambda n, y: av, aq, use_np) / reference
        values[f"L_qcd_pns_{suffix}_over_KSVZ15"] = q
        values[f"L_alp1_pns_{suffix}_over_KSVZ15"] = a
        values[f"L_tot_pns_{suffix}_over_KSVZ15"] = q + a
        values[f"L_alp1_pns_{suffix}_vac_alp_over_KSVZ15"] = a_fixed
        values[f"L_tot_pns_{suffix}_vac_alp_over_KSVZ15"] = q + a_fixed

    q_fixed = pns_proxy_integral(lambda n, y: qv, 1.0 / f_a) / k15["nonp"]
    r_med = values["L_qcd_pns_nonp_over_KSVZ15"] / q_fixed
    # Original "conservative" prescription uses only the QCD med/vac factor.
    worst = (gqv**2 * r_med + gav**2) / SN_BOUND_SQ
    values["med_over_vac_ratio"] = r_med
    values["g_tot_worst_medvac_over_3p6em19"] = worst
    values["L_qcd_vac_nonp_over_KSVZ15"] = q_fixed

    # Retain the original Q-only variations. Also vary g0 for both particles
    # together to show the sensitivity of the joint peak and shell diagnostics.
    sensitivity = []
    for kappa, model in [(-0.3, "park"), (0.3, "park"), (0.0, "quarter_shift")]:
        q = pns_proxy_integral(lambda n, y: qcd(n, y, kappa, model), 1.0 / f_a) / k15["nonp"]
        a = pns_proxy_integral(lambda n, y: alp(n, y, kappa, model), aq) / k15["nonp"]
        qpk = qcd(PEAK_N, PEAK_Y, kappa, model)
        apk = alp(PEAK_N, PEAK_Y, kappa, model)
        gpk2 = M_N_GEV**2 * ((math.hypot(*qpk) / f_a) ** 2 + (math.hypot(*apk) * aq) ** 2)
        sensitivity.append(
            {
                "kappa": kappa,
                "gA": "park" if model == "park" else "quarter_shift",
                "peak_ratio": gpk2 / SN_BOUND_SQ,
                "L_qcd_nonp": q,
                "L_alp1_nonp": a,
                "L_tot_nonp": q + a,
            }
        )
    values["sensitivity"] = sensitivity
    values["L_qcd_pns_nonp_kappa_endpoints"] = [s["L_qcd_nonp"] for s in sensitivity[:2]]

    # This is only the squared isovector derivative coupling, not a pion rate.
    def isovector(pair):
        return pair[0] - pair[1]

    k_diff = isovector(cp_cn_medium(0.0, 1.0))
    values["isovector_sq_over_K15"] = {
        tag: {"Q": (isovector(q) * K15_F / f_a / k_diff) ** 2, "A": (isovector(a) * K15_F * aq / k_diff) ** 2}
        for tag, q, a in [("vac", qv, av), ("peak", qp, ap), ("n1p80", qcd(1.8, 0.28), alp(1.8, 0.28))]
    }
    # Stand-alone shift-breaking channel for the QCD axion ONLY.
    values["SSSW"] = shift_breaking(f_a)

    # Ancillary photon and flavour estimates in the conventions of the original.
    values["g_agamma_GeVinv"] = ALPHA_EM / (2 * math.pi * f_a) * abs(e_over_n - 1.92)
    c_e = (3 * ALPHA_EM**2 / (4 * math.pi**2)) * (
        e_over_n * math.log(f_a / M_E_GEV) - 1.92 * math.log(1.0 / M_E_GEV)
    )
    values["g_ae_1loop"] = abs(c_e) * M_E_GEV / f_a
    values["Br_K_pi_a_CKM"] = 1e-2 * (mass / 200.0) ** 2 * (0.0086 * 0.041) ** 2 if w_open else 0.0
    print(
        f"  {label:18s} m={mass:6.2f} tb={tb:.4f} A_v=({av[0]:+.5f},{av[1]:+.5f}) "
        f"vac={vac:.4f} peak={peak:.4f} peak(A vac)={peak_fixed:.4f} proxy={worst:.4f}"
    )
    print(
        f"    PNS/K15: {values['L_qcd_pns_nonp_over_KSVZ15']:.4f} + "
        f"{values['L_alp1_pns_nonp_over_KSVZ15']:.4f} = {values['L_tot_pns_nonp_over_KSVZ15']:.4f} "
        f"(np: {values['L_tot_pns_np_over_KSVZ15']:.4f}). "
        f"Separately, SSSW/Lnu ~ {values['SSSW']['L_over_Lnu']:.3f}"
    )
    return values


def benchmarks_and_controls():
    """The controls carry no ALP by construction. The second one is Q-only."""
    f3, vphi = 3.8e8, 1.33e8
    w = f3**2 / (f3**2 + vphi**2)
    yield {
        "label": "KSVZ15",
        "f_a_GeV": K15_F,
        "w_open": 0.0,
        "tanb": 1.0,
        "E_over_N_eff": 0.0,
        "aq_ALP1_GeVinv": 0.0,
    }
    yield from OUT["part2"]["axion_benchmarks"]
    yield {
        "label": "M1-Q-only",
        "f_a_GeV": vphi * math.sqrt(w),
        "w_open": w,
        "tanb": opt_tanb(w, PEAK_N, PEAK_Y),
        "E_over_N_eff": (1.0 - w) / 6.0 + 2.0 * w / 3.0,
        "aq_ALP1_GeVinv": 0.0,
    }


def below_one(rows):
    """Strict comparisons only for the actual B1-B6 benchmarks."""
    tests = {
        "vacuum": "g_tot_vac_sq_over_3p6em19",
        "peak_medium": "g_tot_peak_sq_over_3p6em19",
        "peak_vac_alp": "g_tot_peak_vac_alp_sq_over_3p6em19",
        "conservative": "g_tot_worst_medvac_over_3p6em19",
        "shell_nonp": "L_tot_pns_nonp_over_KSVZ15",
        "shell_np": "L_tot_pns_np_over_KSVZ15",
        "shell_nonp_vac_alp": "L_tot_pns_nonp_vac_alp_over_KSVZ15",
        "shell_np_vac_alp": "L_tot_pns_np_vac_alp_over_KSVZ15",
    }
    benches = [r for r in rows if r["label"].startswith("M1-B")]
    passed = {name: [r["label"] for r in benches if r[key] < 1] for name, key in tests.items()}
    passed["SSSW_central"] = [r["label"] for r in benches if r["SSSW"]["L_over_Lnu"] < 1]
    return passed


def run_part3():
    print("\n" + "=" * 72)
    print("PART 3: RG RUNNING, VACUUM/FINITE-DENSITY MATCHING & SN1987A EMISSIVITY")
    print("=" * 72)

    tb_vac_100 = opt_tanb(1.0)
    tb_vac_098 = opt_tanb(0.983)
    tb_n1_098 = opt_tanb(0.983, n_over_n0=1.0, Yp=0.3)
    print(
        f"Optimal tan(beta): vac(w=1.0)={tb_vac_100:.4f}, vac(w=0.983)={tb_vac_098:.4f}, "
        f"n/n0=1,Yp=0.3(w=0.983)={tb_n1_098:.4f}"
    )

    # KSVZ reference (w_open = 0)
    cp_k, cn_k, csum_k, cdiff_k = cp_cn_medium(0.0, 1.0, 0.0, 0.3)
    print(
        f"KSVZ vac (FLAG24): c_p={cp_k:+.4f}, c_n={cn_k:+.4f}, c_p+c_n={csum_k:+.4f}, c_p-c_n={cdiff_k:+.4f}"
    )
    cp_k1, cn_k1, _, _ = cp_cn_medium(0.0, 1.0, 1.0, 0.3)
    print(f"KSVZ n=n0,Yp=0.3:  c_p={cp_k1:+.4f}, c_n={cn_k1:+.4f}")

    # Cross-check with 1511.02867 eq. (50) (both no-RG at tanb=sqrt(2) and RG-evolved at tanb=1.19)
    cp_g_norg, cn_g_norg = gdC_cp_cn(0.983, math.sqrt(2.0), use_rg=False)
    cp_f_norg, cn_f_norg, _, _ = cp_cn_medium(0.983, math.sqrt(2.0), 0.0, 0.3, use_rg=False)
    cp_g_rg, cn_g_rg = gdC_cp_cn(0.983, 1.19, use_rg=True)
    cp_f_rg, cn_f_rg, _, _ = cp_cn_medium(0.983, 1.19, 0.0, 0.3, use_rg=True)
    print(
        f"Cross-check M1(w=0.983, tanb=sqrt(2), NO RG): FLAG24=({cp_f_norg:+.4f},{cn_f_norg:+.4f}), "
        f"GdC15=({cp_g_norg:+.4f},{cn_g_norg:+.4f})"
    )
    print(
        f"Cross-check M1(w=0.983, tanb=1.19, WITH RG):  FLAG24=({cp_f_rg:+.4f},{cn_f_rg:+.4f}), "
        f"GdC15=({cp_g_rg:+.4f},{cn_g_rg:+.4f})"
    )

    # Pure C_4 diagnostics with u-d=(1-z0)/(1+z0), other quark currents zero.
    def pure_c4_cp_cn(sum_ud):
        cu = 0.5 * (sum_ud + (1.0 - z0) / (1.0 + z0))
        cd = 0.5 * (sum_ud - (1.0 - z0) / (1.0 + z0))
        csum = (cu + cd - (1.0 + z0) / (1.0 + z0 + w0)) * g0ud + 2.0 * (-w0 / (1.0 + z0 + w0)) * Ds
        cdiff = (cu - cd - (1.0 - z0) / (1.0 + z0 + w0)) * gA0_exp
        return 0.5 * (csum + cdiff), 0.5 * (csum - cdiff)

    cp_c4_bulk, cn_c4_bulk = pure_c4_cp_cn(0.0129)
    cp_c4_curve, cn_c4_curve = pure_c4_cp_cn(1.0 / math.pi)
    print(f"Pure C_4 vacuum comparison at U=0.0129: c_p={cp_c4_bulk:+.4f}, c_n={cn_c4_bulk:+.4f}")
    print(f"Pure C_4 vacuum comparison at U=1/pi: c_p={cp_c4_curve:+.4f}, c_n={cn_c4_curve:+.4f}")

    k15 = k15_normalizations()
    m1_table = [compare_benchmark(b, k15) for b in benchmarks_and_controls()]
    passes = below_one(m1_table)
    print("Benchmark ratios below 1 (excluding controls):", passes)

    # Finite-density sweep at the same angle and open weight used in the B2 row.
    b2_row = next(b for b in m1_table if b["label"] == "M1-B2")
    w_b2 = b2_row["w_open"]
    tb_b2 = b2_row["tanb"]
    fd_table = []
    print(f"\nFinite-density sweep for M1-B2 (w={w_b2:.4f}, tanb={tb_b2:.4f}, Yp=0.25, kappa=0, Park):")
    for nn0 in [0.0, 0.5, 0.98, 1.5, 2.0]:
        cp, cn, cs, cd = cp_cn_medium(w_b2, tb_b2, nn0, 0.25, 0.0, "park")
        cp_d, cn_d, _, cd_d = cp_cn_medium(w_b2, tb_b2, nn0, 0.25, 0.0, "quarter_shift")
        print(
            f"  n/n0={nn0:4.2f}: gA_park/gA0={gA_in_medium(nn0, 'park') / gA0_exp:.3f}, "
            f"cp={cp:+.4f}, cn={cn:+.4f}, cp+cn={cs:+.4f}, cp-cn={cd:+.4f} "
            f"(quarter_shift: cp={cp_d:+.4f}, cn={cn_d:+.4f})"
        )
        cp_a, cn_a = alp_nucleons(tb_b2, nn0, PEAK_Y)
        fd_table.append(
            {
                "n_over_n0": nn0,
                "Cp_ALP1_park": cp_a,
                "Cn_ALP1_park": cn_a,
                "gA_park_ratio": round(gA_in_medium(nn0, "park") / gA0_exp, 4),
                "cp_park": round(cp, 4),
                "cn_park": round(cn, 4),
                "csum_park": round(cs, 4),
                "cdiff_park": round(cd, 4),
                "cp_quarter": round(cp_d, 4),
                "cn_quarter": round(cn_d, 4),
            }
        )

    # Indicative single-field lepton flavor constraint with tree-level alignment
    # 1712.04940: f_a / omega_{emu} > 2e9 GeV, omega_{emu} = sqrt(delta_e * delta_mu), delta_e = s_beta^2
    s2_b2 = tb_b2**2 / (1.0 + tb_b2**2)
    f_a_b2 = b2_row["f_a_GeV"]
    delta_mu_max = (f_a_b2 / 2e9) ** 2 / s2_b2
    br_tau_ea = 7e-6 * ((5.7e9 / f_a_b2) / 200.0) ** 2
    print(
        f"\nOption-A lepton-mixing electrophobia (M1-B2): delta_e={s2_b2:.3f}, "
        f"delta_mu <= {delta_mu_max:.2e}, BR(tau->ea) ~ {br_tau_ea:.2e}"
    )

    mix_b2 = next(b for b in OUT["part2"]["axion_benchmarks"] if b["label"].split()[0] == "B2")
    v_b2, ms_b2 = mix_b2["f_input_GeV"][-1], mix_b2["ms_GeV"]
    OUT["part3"] = {
        "indicative_scales_B2": {
            "omega12_squared_max": 7.3e-11 / (1e-2 * (b2_row["m_a_meV"] / 200.0) ** 2),
            "v_squared_over_ms_squared": (v_b2 / ms_b2) ** 2,
            "lambda_for_100_GeV": 100.0 / v_b2,
        },
        "tb_vac_w100": round(tb_vac_100, 4),
        "tb_vac_w0983": round(tb_vac_098, 4),
        "tb_n1_w0983": round(tb_n1_098, 4),
        "ksvz_vac": {"cp": round(cp_k, 4), "cn": round(cn_k, 4)},
        "gdc15_crosscheck": {
            "norg_sqrt2": {
                "flag24": [round(cp_f_norg, 4), round(cn_f_norg, 4)],
                "gdc15": [round(cp_g_norg, 4), round(cn_g_norg, 4)],
            },
            "rg_1p19": {
                "flag24": [round(cp_f_rg, 4), round(cn_f_rg, 4)],
                "gdc15": [round(cp_g_rg, 4), round(cn_g_rg, 4)],
            },
        },
        "pure_c4_optimistic": {
            "bulk_00129": {"cp": round(cp_c4_bulk, 4), "cn": round(cn_c4_bulk, 4)},
            "curve_invpi": {"cp": round(cp_c4_curve, 4), "cn": round(cn_c4_curve, 4)},
        },
        "conventions": {
            "running": "u,d,s at 2 GeV = UV + r_q^t C_t^0 for QCD and ALP1",
            "rt_uds": [rt_u, rt_d, rt_s],
            "gA_vac": gA0_exp,
            "g0ud_vac": g0ud,
            "Delta_s": Ds,
            "mass_ratio_z": z0,
            "mass_ratio_w": w0,
            "mN_GeV": M_N_GEV,
            "g_sq_reference": SN_BOUND_SQ,
            "normalization": "g magnitudes, signed c or C. QCD uses 1/f_a, ALP1 uses aq.",
            "default": "Park kappa=0 for both in peak and derivative shell columns.",
            "vac_alp": "QCD in medium, ALP1 frozen at its RG-evolved vacuum values.",
            "worst_medvac": "QCD vacuum g^2 times QCD no-np med/vac plus ALP1 vacuum g^2.",
            "K15_vac_reference_sums": k15,
            "shell_columns": ["r_km", "n_over_n0", "Yp", "T_MeV"],
            "shells": PNS_SHELLS,
        },
        "SSSW_inputs": SSSW,
        "m1_table": m1_table,
        "benchmarks_below_one": passes,
        "fd_table_b2": fd_table,
        "lepton_mixing_b2": {
            "delta_e": round(s2_b2, 4),
            "delta_mu_max": float(f"{delta_mu_max:.3e}"),
            "br_tau_ea": float(f"{br_tau_ea:.3e}"),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--verify-paths",
        action="store_true",
        help="also regenerate the archived 400 blow-up histories with the original sampler",
    )
    parser.add_argument(
        "--matching-only",
        action="store_true",
        help="skip the toric scan and print parts 2 and 3 without replacing the full JSON",
    )
    parser.add_argument("--output", type=Path, help="optional destination for the calculated JSON")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run without -O so that charge, geometry and coupling checks are active.")
    if args.matching_only and args.verify_paths:
        parser.error("path verification requires the full run")
    if not args.matching_only:
        run_part1(verify_paths=args.verify_paths)
    run_part2()
    run_part3()
    if args.matching_only and args.output is None:
        return
    default = Path(__file__).resolve().with_name("results_data.json")
    path = args.output or default
    if args.matching_only and path.resolve() == default:
        parser.error("use a separate output file for a partial run")
    with path.open("w", encoding="utf-8") as f:
        json.dump(OUT, f, indent=2, allow_nan=False)
        f.write("\n")
    print(f"\nSaved summary data to {path.name}")


if __name__ == "__main__":
    main()
