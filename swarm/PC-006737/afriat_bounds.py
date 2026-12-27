#!/usr/bin/env python3
"""
Exact nonparametric Afriat-theorem LP feasible-region bounds for PC-006737.
Zero parameterization bias and zero (h1, h2) grid discretization bias!

By Afriat's theorem / convex extension, a finite collection of triples
{(p_i, z_i, g_i)}_{i=0}^{M-1} with g_i = (h1_i, h2_i) in [0, h_max]^2 extends
to a globally concave, non-decreasing function zeta(p1, p2) on R_+^2 if and
only if:
    z_j <= z_i + g_i . (p_j - p_i)   for all i, j.
When D_i = p_i . g_i + 3 - z_i >= 0 is also imposed, the piecewise-linear
extension zeta(p) = min_i [z_i + g_i . (p - p_i)] is the exact Legendre
transform of the concave hull of {(g_i, D_i)} with 0 <= D <= 3 everywhere.

For Lagrangian ratios R_p = zeta_p^L / zeta_2^L (comparing like-for-like with
DNS ESS ratios), we compute provably globally optimal joint bounds via exact
1D branch-and-bound over t = zeta_2^L using the monotonicity of:
    phi_min(t) = min{ zeta_p^L(zeta) : zeta feasible, zeta_2^L(zeta) >= t },
    psi_max(t) = max{ zeta_p^L(zeta) : zeta feasible, zeta_2^L(zeta) <= t }.
"""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog, brentq
from scipy.sparse import coo_matrix

HERE = Path(__file__).parent
DATA = json.loads((HERE / 'data' / 'dns_benchmarks.json').read_text())

EUL_SF = (
    [(p, 0.0, z, e) for p, z, e in DATA['eulerian_calibration']['zeta_long']['points_p_val_err']]
    + [(0.0, p, z, e) for p, z, e in DATA['eulerian_calibration']['zeta_tran']['points_p_val_err']]
    + [(p1, p2, z, e) for p1, p2, z, e in DATA['eulerian_calibration']['zeta_mixed']['points_p1_p2_val_err']]
)
EUL_GL = [(n, x, e) for n, x, e in DATA['eulerian_calibration']['xi_long_fit']]
EUL_GT = [(n, x, e) for n, x, e in DATA['eulerian_calibration']['xi_tran_fit']]


def build_and_solve_afriat(extra, sf_data=EUL_SF, gl=EUL_GL, gt=EUL_GT,
                           err_mult=2.0, D_nonneg=True, h_max=1.0, return_witness=False):
    nodes = [(0.0, 0.0)]
    bnd = [(0.0, 0.0)]
    for p1, p2, z, e in sf_data:
        nodes.append((float(p1), float(p2)))
        bnd.append((z - err_mult*e, z + err_mult*e))
    # Exact subdifferential gradient bounds:
    # rho_{n1,n2} <= R  <=>  zeta(n1 + R, n2) >= n1 + n2 - R
    # rho_{n1,n2} >= R  <=>  zeta(n1 + R, n2) <= n1 + n2 - R
    for n, xi, e in gl:
        rlo, rhi = 0.5*(xi - err_mult*e + n), 0.5*(xi + err_mult*e + n)
        nodes += [(n + rhi, 0.0), (n + rlo, 0.0)]
        bnd += [(n - rhi, None), (None, n - rlo)]
    for n, xi, e in gt:
        rlo, rhi = 0.5*(xi - err_mult*e + n), 0.5*(xi + err_mult*e + n)
        nodes += [(rhi, float(n)), (rlo, float(n))]
        bnd += [(n - rhi, None), (None, n - rlo)]
    for p1, p2, kind, val in extra:
        nodes.append((float(p1), float(p2)))
        if kind == 'le':
            bnd.append((None, float(val)))
        elif kind == 'ge':
            bnd.append((float(val), None))
        else:
            bnd.append((float(val), float(val)))

    merged = {}
    for pt, (lo, hi) in zip(nodes, bnd):
        k = (round(pt[0], 10), round(pt[1], 10))
        if k not in merged:
            merged[k] = [lo, hi]
        else:
            olo, ohi = merged[k]
            if lo is not None:
                merged[k][0] = lo if olo is None else max(olo, lo)
            if hi is not None:
                merged[k][1] = hi if ohi is None else min(ohi, hi)
    pts = list(merged.keys())
    M = len(pts)
    vb = []
    for k in pts:
        lo, hi = merged[k]
        if lo is not None and hi is not None and lo > hi + 1e-12:
            return (False, None) if return_witness else False
        vb.append((lo, hi))
    vb += [(0.0, h_max)] * (2*M)

    p1 = np.array([pt[0] for pt in pts], dtype=float)
    p2 = np.array([pt[1] for pt in pts], dtype=float)
    ii, jj = np.where(~np.eye(M, dtype=bool))
    n_af = len(ii)
    r_idx = np.arange(n_af)
    rows_i = np.concatenate([r_idx, r_idx, r_idx, r_idx])
    cols_i = np.concatenate([jj, ii, M + ii, 2*M + ii])
    data_i = np.concatenate([
        np.ones(n_af), -np.ones(n_af), -(p1[jj] - p1[ii]), -(p2[jj] - p2[ii])
    ])
    rhs = np.zeros(n_af)
    n_rows = n_af
    if D_nonneg:
        r_d = np.arange(n_af, n_af + M)
        idx_m = np.arange(M)
        rows_i = np.concatenate([rows_i, r_d, r_d, r_d])
        cols_i = np.concatenate([cols_i, idx_m, M + idx_m, 2*M + idx_m])
        data_i = np.concatenate([data_i, np.ones(M), -p1, -p2])
        rhs = np.concatenate([rhs, np.full(M, 3.0)])
        n_rows += M

    A_ub = coo_matrix((data_i, (rows_i, cols_i)), shape=(n_rows, 3*M)).tocsc()
    res = linprog(np.zeros(3*M), A_ub=A_ub, b_ub=rhs, bounds=vb, method='highs')
    if not return_witness:
        return bool(res.success)
    if not res.success:
        return False, None
    x = res.x
    max_viol = float(np.max(A_ub @ x - rhs))
    witness = {
        'nodes': [[pts[i][0], pts[i][1]] for i in range(M)],
        'z': [float(x[i]) for i in range(M)],
        'h1': [float(x[M + i]) for i in range(M)],
        'h2': [float(x[2*M + i]) for i in range(M)],
        'D': [float(pts[i][0]*x[M+i] + pts[i][1]*x[2*M+i] + 3.0 - x[i]) for i in range(M)],
        'max_ineq_violation': max_viol,
    }
    return True, witness


def verify_witness_extension(wit, sf_data=EUL_SF, gl=EUL_GL, gt=EUL_GT, err_mult=2.0, h_max=1.0):
    """Independently evaluate the piecewise-linear concave extension from an LP witness."""
    nodes = np.array(wit['nodes'], dtype=float)
    z = np.array(wit['z'], dtype=float)
    h1 = np.array(wit['h1'], dtype=float)
    h2 = np.array(wit['h2'], dtype=float)
    assert np.all(h1 >= -1e-9) and np.all(h1 <= h_max + 1e-9)
    assert np.all(h2 >= -1e-9) and np.all(h2 <= h_max + 1e-9)
    assert min(wit['D']) >= -1e-9
    assert wit['max_ineq_violation'] <= 1e-9

    def z_ext(p1_val, p2_val):
        return float(np.min(z + h1*(p1_val - nodes[:, 0]) + h2*(p2_val - nodes[:, 1])))

    max_sf_viol = max(
        max(0.0, (zv - err_mult*ev) - z_ext(p1, p2), z_ext(p1, p2) - (zv + err_mult*ev))
        for p1, p2, zv, ev in sf_data
    )
    max_gl_viol = 0.0
    for n, xv, ev in gl:
        p1_r = brentq(lambda x: z_ext(x, 0.0) + x - 2.0*n, 0.0, 3.0*n + 6.0, xtol=1e-12)
        xi = 2.0*p1_r - 3.0*n
        max_gl_viol = max(max_gl_viol, max(0.0, (xv - err_mult*ev) - xi, xi - (xv + err_mult*ev)))
    max_gt_viol = 0.0
    for n, xv, ev in gt:
        p1_r = brentq(lambda x: z_ext(x, float(n)) + x - float(n), 0.0, 3.0*n + 6.0, xtol=1e-12)
        xi = 2.0*p1_r - float(n)
        max_gt_viol = max(max_gt_viol, max(0.0, (xv - err_mult*ev) - xi, xi - (xv + err_mult*ev)))
    l2_vv = brentq(lambda e: z_ext(0.0, 2.0 + e) - e, 0.0, 4.0, xtol=1e-12)
    lps_vv = {p: brentq(lambda e: z_ext(0.0, float(p) + e) - e, 0.0, 4.0, xtol=1e-12) for p in [1, 2, 3, 4, 6, 8, 10]}
    # Independent primal check using ONLY (h2_i, D_i) via Eq. (4) of arXiv:2307.04846 directly:
    D_arr = np.array(wit['D'], dtype=float)
    mask_h2 = h2 < 1.0 - 1e-12
    lps_primal = {p: float(np.min((p*h2[mask_h2] + 3.0 - D_arr[mask_h2]) / (1.0 - h2[mask_h2]))) for p in [1, 2, 3, 4, 6, 8, 10]}
    max_primal_dual_diff = max(abs(lps_primal[p] - lps_vv[p]) for p in [1, 2, 3, 4, 6, 8, 10])
    assert max_primal_dual_diff < 1e-9, f"Primal-dual mismatch: {max_primal_dual_diff}"
    return {
        'max_sf_viol': float(max_sf_viol),
        'max_gl_viol': float(max_gl_viol),
        'max_gt_viol': float(max_gt_viol),
        'max_primal_dual_diff': float(max_primal_dual_diff),
        'ell_2_vv': float(l2_vv),
        'ell_p_vv': {str(k): float(v) for k, v in lps_vv.items()},
        'ratios_vv': {str(k): float(v / l2_vv) for k, v in lps_vv.items()},
    }


def min_feasible_err_mult(sf_data=EUL_SF, gl=EUL_GL, gt=EUL_GT, D_nonneg=True, h_max=1.0):
    lo, hi = 0.0, 5.0
    for _ in range(26):
        mid = 0.5*(lo + hi)
        if build_and_solve_afriat([], sf_data, gl, gt, mid, D_nonneg, h_max):
            hi = mid
        else:
            lo = mid
    return float(hi)


def extra_for(p, kind, zc, side):
    # side='le' tests existence of feasible spectrum with true_val <= zc
    # side='ge' tests existence of feasible spectrum with true_val >= zc
    if kind == 'A':
        chi = 0.5*(zc + 0.5*p)
        return [(chi, 2.0*p, 'ge' if side == 'le' else 'le', p - chi)]
    if kind == 'B':
        chi = 0.5*(zc + 0.5*p)
        return [(0.0, 2.0*p + chi, 'ge' if side == 'le' else 'le', p - chi)]
    if kind == 'uv':
        chi = 0.5*(zc + 0.5*p)
        return [(chi + p, float(p), 'ge' if side == 'le' else 'le', p - chi)]
    if kind == 'omg':
        R = 0.5*(zc + 1.5*p)
        return [(R, 1.5*p, 'ge' if side == 'le' else 'le', 1.5*p - R)]
    if kind == 'eps':
        chi = 0.5*(zc + 0.5*p)
        return [(chi + 2.0*p, 0.0, 'ge' if side == 'le' else 'le', p - chi)]
    if kind == 'lag_vv':
        # f(ell) = zeta(0, p + ell) - ell is decreasing in ell
        return [(0.0, p + zc, 'le' if side == 'le' else 'ge', zc)]
    if kind == 'lag_vu':
        return [(zc, float(p), 'le' if side == 'le' else 'ge', zc)]
    if kind == 'acc_C':
        # zeta_p^{a_C} = p/2 + xi_{0,p} = 2*rho_{0,p} - p/2 => R = 0.5*(zc + 0.5*p), z(R, p) >= p - R
        R = 0.5*(zc + 0.5*p)
        return [(R, float(p), 'ge' if side == 'le' else 'le', p - R)]
    raise ValueError(kind)


def compute_interval_raw(p, kind, err_mult=2.0, use_grad=True, D_nonneg=True, h_max=1.0,
                         sf_data=EUL_SF, gt_override=None, n_bisect=24):
    gl = EUL_GL if use_grad else []
    gt = (EUL_GT if gt_override is None else gt_override) if use_grad else []
    if not build_and_solve_afriat([], sf_data, gl, gt, err_mult, D_nonneg, h_max):
        return None
    lo_cap = 0.0 if kind.startswith('lag') else -0.3
    hi_cap = 4.0 if kind.startswith('lag') else 12.0
    lo, hi = lo_cap, hi_cap
    for _ in range(n_bisect):
        mid = 0.5*(lo + hi)
        if build_and_solve_afriat(extra_for(p, kind, mid, 'le'), sf_data, gl, gt, err_mult, D_nonneg, h_max):
            hi = mid
        else:
            lo = mid
    zmin_infeas, zmin_feas = lo, hi
    lo, hi = zmin_feas, hi_cap
    for _ in range(n_bisect):
        mid = 0.5*(lo + hi)
        if build_and_solve_afriat(extra_for(p, kind, mid, 'ge'), sf_data, gl, gt, err_mult, D_nonneg, h_max):
            lo = mid
        else:
            hi = mid
    zmax_feas, zmax_infeas = lo, hi
    return (zmin_infeas, zmin_feas, zmax_feas, zmax_infeas)


def compute_interval(p, kind, err_mult=2.0, use_grad=True, D_nonneg=True, h_max=1.0,
                     sf_data=EUL_SF, gt_override=None, n_bisect=24):
    raw = compute_interval_raw(p, kind, err_mult, use_grad, D_nonneg, h_max, sf_data, gt_override, n_bisect)
    if raw is None:
        return (None, None)
    return (round(float(raw[1]), 4), round(float(raw[2]), 4))


def compute_joint_lag_ratio_interval(p, base_kind='lag_vv', err_mult=2.0, use_grad=True,
                                     D_nonneg=True, h_max=1.0, sf_data=EUL_SF,
                                     gt_override=None, tol=1e-5, n_bisect=24, t2_raw=None):
    """
    Provably globally optimal joint Afriat LP bounds on R_p = zeta_p^L / zeta_2^L
    over all feasible concave spectra zeta (same spectrum realizing both zeta_2^L and zeta_p^L).
    Returns (r_lo, r_hi) rounded to 4 decimals, plus exact certification bounds.
    """
    if p == 2:
        return (1.0, 1.0), {'min_cert': (1.0, 1.0), 'max_cert': (1.0, 1.0)}
    gl = EUL_GL if use_grad else []
    gt = (EUL_GT if gt_override is None else gt_override) if use_grad else []
    if t2_raw is None:
        t2_raw = compute_interval_raw(2, base_kind, err_mult, use_grad, D_nonneg, h_max, sf_data, gt_override, n_bisect=n_bisect)
    if t2_raw is None:
        return (None, None), None
    t_inf, t_min, t_max, t_sup = t2_raw

    cache_min = {}
    def phi_min(t):
        # Returns (infeas_lo, feas_hi) for min{ell_p : ell_2 >= t}
        key = round(float(t), 11)
        if key in cache_min:
            return cache_min[key]
        ex2 = extra_for(2, base_kind, t, 'ge')
        lo, hi = 0.0, 4.0
        for _ in range(n_bisect):
            mid = 0.5*(lo + hi)
            if build_and_solve_afriat(ex2 + extra_for(p, base_kind, mid, 'le'), sf_data, gl, gt, err_mult, D_nonneg, h_max):
                hi = mid
            else:
                lo = mid
        cache_min[key] = (lo, hi)
        return (lo, hi)

    cache_max = {}
    def psi_max(t):
        # Returns (feas_lo, infeas_hi) for max{ell_p : ell_2 <= t}
        key = round(float(t), 11)
        if key in cache_max:
            return cache_max[key]
        ex2 = extra_for(2, base_kind, t, 'le')
        lo, hi = 0.0, 4.0
        for _ in range(n_bisect):
            mid = 0.5*(lo + hi)
            if build_and_solve_afriat(ex2 + extra_for(p, base_kind, mid, 'ge'), sf_data, gl, gt, err_mult, D_nonneg, h_max):
                lo = mid
            else:
                hi = mid
        cache_max[key] = (lo, hi)
        return (lo, hi)

    # --- Global minimum via exact branch-and-bound ---
    pmin_at_tmin = phi_min(t_min)
    pmin_at_tmax = phi_min(t_max)
    # Rigorous global lower bound on [t_inf, t_sup]: ell_p >= pmin_at_tmin[0], ell_2 <= t_sup
    # Achievable upper bound at t_max: ell_p <= pmin_at_tmax[1], ell_2 >= t_max
    if (pmin_at_tmax[1] / t_max) - (pmin_at_tmin[0] / t_sup) <= tol:
        min_cert = (float(pmin_at_tmin[0] / t_sup), float(pmin_at_tmax[1] / t_max))
    else:
        pts = list(np.linspace(t_min, t_max, 5))
        segs = [(t_inf, pts[0])] + [(pts[i], pts[i+1]) for i in range(len(pts)-1)] + [(pts[-1], t_sup)]
        # On (t_inf, t_min), ell_2 >= t_inf is weaker than t_min, so phi_min(t_inf) = absolute min of ell_p
        pmin_abs = phi_min(t_inf)
        for pt in pts:
            phi_min(pt)
        best_ub = min(phi_min(pt)[1] / pt for pt in pts)
        while True:
            seg_lbs = []
            for a, b in segs:
                pa_lo = pmin_abs[0] if a == t_inf else phi_min(a)[0]
                seg_lbs.append((pa_lo / b, a, b))
            glob_lb, a_star, b_star = min(seg_lbs, key=lambda x: x[0])
            if best_ub - glob_lb <= tol:
                break
            mid = 0.5*(a_star + b_star)
            if mid <= t_min:
                mid = t_min
            elif mid >= t_max:
                mid = t_max
            vm_lo, vm_hi = phi_min(mid)
            if vm_hi / mid < best_ub:
                best_ub = vm_hi / mid
            new_segs = []
            for lb, a, b in seg_lbs:
                if a == a_star and b == b_star:
                    if mid > a + 1e-12:
                        new_segs.append((a, mid))
                    if b > mid + 1e-12:
                        new_segs.append((mid, b))
                elif lb < best_ub - tol:
                    new_segs.append((a, b))
            segs = new_segs
        min_cert = (float(glob_lb), float(best_ub))

    # --- Global maximum via exact branch-and-bound ---
    pmax_at_tmin = psi_max(t_min)
    pmax_at_tmax = psi_max(t_max)
    if (pmax_at_tmax[1] / t_inf) - (pmax_at_tmin[0] / t_min) <= tol:
        max_cert = (float(pmax_at_tmin[0] / t_min), float(pmax_at_tmax[1] / t_inf))
    else:
        pts = list(np.linspace(t_min, t_max, 5))
        segs = [(t_inf, pts[0])] + [(pts[i], pts[i+1]) for i in range(len(pts)-1)] + [(pts[-1], t_sup)]
        pmax_abs = psi_max(t_sup)
        for pt in pts:
            psi_max(pt)
        best_lb = max(psi_max(pt)[0] / pt for pt in pts)
        while True:
            seg_ubs = []
            for a, b in segs:
                pb_hi = pmax_abs[1] if b == t_sup else psi_max(b)[1]
                seg_ubs.append((pb_hi / a, a, b))
            glob_ub, a_star, b_star = max(seg_ubs, key=lambda x: x[0])
            if glob_ub - best_lb <= tol:
                break
            mid = 0.5*(a_star + b_star)
            if mid <= t_min:
                mid = t_min
            elif mid >= t_max:
                mid = t_max
            vm_lo, vm_hi = psi_max(mid)
            if vm_lo / mid > best_lb:
                best_lb = vm_lo / mid
            new_segs = []
            for ub, a, b in seg_ubs:
                if a == a_star and b == b_star:
                    if mid > a + 1e-12:
                        new_segs.append((a, mid))
                    if b > mid + 1e-12:
                        new_segs.append((mid, b))
                elif ub > best_lb + tol:
                    new_segs.append((a, b))
            segs = new_segs
        max_cert = (float(best_lb), float(glob_ub))

    # Conservative outer interval (min_cert[0] <= true_min, true_max <= max_cert[1])
    return (round(min_cert[0], 4), round(max_cert[1], 4)), {'min_cert': min_cert, 'max_cert': max_cert}


def min_err_mult_for_lag_ratio_target(p, target_ratio, base_kind='lag_vv', tol=1e-4):
    """Find smallest err_mult >= 1.62 where joint lower bound of ell_p/ell_2 <= target_ratio."""
    lo, hi = 1.62, 5.0
    for _ in range(16):
        mid = 0.5*(lo + hi)
        iv, cert = compute_joint_lag_ratio_interval(p, base_kind=base_kind, err_mult=mid, tol=1e-4, n_bisect=20)
        if iv[0] is not None and cert['min_cert'][0] <= target_ratio:
            hi = mid
        else:
            lo = mid
    return round(float(hi), 3)


def main():
    out = {}
    # 1. Exact feasibility / concavity audit
    sf_nop3 = [x for x in EUL_SF if not (x[0] == 3.0 and x[1] == 0.0)]
    sf_nop3_12 = [x for x in sf_nop3 if not (x[0] == 1.0 and x[1] == 2.0)]
    sf_nop3_40 = [x for x in sf_nop3 if not (x[0] == 4.0 and x[1] == 0.0)]
    sf_exact_45_43 = [(p1, p2, z, 0.0 if (p1, p2) in [(3.0, 0.0), (1.0, 2.0)] else e) for p1, p2, z, e in EUL_SF]
    sf_1d_tran = [x for x in EUL_SF if x[0] == 0.0]
    sf_1d_tran_z03 = sf_1d_tran + [(0.0, 3.0, 1.0, 0.0)]
    feas = {
        'full_SF_and_grad_Dge0': round(min_feasible_err_mult(D_nonneg=True), 4),
        'full_SF_and_grad_Dfree': round(min_feasible_err_mult(D_nonneg=False), 4),
        'full_SF_and_grad_exact45_43': round(min_feasible_err_mult(sf_data=sf_exact_45_43, D_nonneg=True), 4),
        'SF_and_grad_drop_3_0': round(min_feasible_err_mult(sf_data=sf_nop3), 4),
        'SF_only_all': round(min_feasible_err_mult(gl=[], gt=[]), 4),
        'SF_only_drop_3_0': round(min_feasible_err_mult(sf_data=sf_nop3, gl=[], gt=[]), 4),
        'SF_only_drop_3_0_and_1_2': round(min_feasible_err_mult(sf_data=sf_nop3_12, gl=[], gt=[]), 4),
        'SF_only_drop_3_0_and_4_0': round(min_feasible_err_mult(sf_data=sf_nop3_40, gl=[], gt=[]), 4),
    }
    base_m = feas['full_SF_and_grad_Dge0']
    loo = []
    for idx, pt in enumerate(EUL_SF):
        m = min_feasible_err_mult(sf_data=EUL_SF[:idx]+EUL_SF[idx+1:])
        if m < base_m - 0.02:
            loo.append({'dropped': f'SF({int(pt[0])},{int(pt[1])})={pt[2]}+-{pt[3]}', 'min_err_mult': round(m, 4)})
    for idx, pt in enumerate(EUL_GT):
        m = min_feasible_err_mult(gt=EUL_GT[:idx]+EUL_GT[idx+1:])
        if m < base_m - 0.02:
            loo.append({'dropped': f'GradT({int(pt[0])})={pt[1]}+-{pt[2]}', 'min_err_mult': round(m, 4)})
    feas['leave_one_out_sensitive'] = loo
    out['feasibility_audit'] = feas
    print("=== Afriat LP Feasibility Audit ===")
    print(json.dumps(feas, indent=2))

    # 2. Primary intervals across err_mult = 2.0 (main), 2.5, 3.0, SF-only, D free, h_max=2, and xi_{0,8}=2.85!
    gt_285 = [(4, 0.420, 0.015), (6, 1.316, 0.030), (8, 2.850, 0.100)]
    scenarios = [
        ('em2.0_SF+grad_Dge0_h1',   dict(err_mult=2.0, use_grad=True,  D_nonneg=True,  h_max=1.0)),
        ('em2.5_SF+grad_Dge0_h1',   dict(err_mult=2.5, use_grad=True,  D_nonneg=True,  h_max=1.0)),
        ('em3.0_SF+grad_Dge0_h1',   dict(err_mult=3.0, use_grad=True,  D_nonneg=True,  h_max=1.0)),
        ('em2.0_SFonly_Dge0_h1',    dict(err_mult=2.0, use_grad=False, D_nonneg=True,  h_max=1.0)),
        ('em2.0_SF+grad_Dfree_h2',  dict(err_mult=2.0, use_grad=True,  D_nonneg=False, h_max=2.0)),
        ('em2.0_xi08_2.85_Dge0_h1', dict(err_mult=2.0, use_grad=True,  D_nonneg=True,  h_max=1.0, gt_override=gt_285)),
        ('em2.0_exact45_43_Dge0_h1', dict(err_mult=2.0, use_grad=True, D_nonneg=True,  h_max=1.0, sf_data=sf_exact_45_43)),
        ('em3.0_exact45_43_Dge0_h1', dict(err_mult=3.0, use_grad=True, D_nonneg=True,  h_max=1.0, sf_data=sf_exact_45_43)),
    ]
    out['intervals'] = {}
    out['joint_ratio_certs'] = {}
    csv_rows = []
    for sname, kw in scenarios:
        out['intervals'][sname] = {}
        out['joint_ratio_certs'][sname] = {}
        print(f"\n=== Scenario: {sname} ===")
        obs_list = [
            ('A', [1, 2, 3, 4, 5, 6, 8]),
            ('B', [1, 2, 3, 4, 5, 6, 8]),
            ('uv', [2, 4, 6, 8]),
            ('omg', [2, 4, 6, 8]),
            ('eps', [2, 4, 6, 8]),
            ('acc_C', [2, 4, 6, 8]),
            ('lag_vv', [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]),
            ('lag_vu', [1, 2, 3, 4, 5, 6, 7, 8, 9, 10]),
        ] if sname == 'em2.0_SF+grad_Dge0_h1' else [
            ('A', [2, 4, 6, 8]),
            ('B', [2, 4, 6, 8]),
            ('omg', [4, 6]),
            ('eps', [4, 6]),
            ('lag_vv', [2, 4, 6, 8, 10]),
            ('lag_vu', [2, 4, 6, 8, 10]),
        ]
        for kind, ps in obs_list:
            d = {}
            for p in ps:
                iv = compute_interval(p, kind, **kw)
                d[str(p)] = list(iv)
                csv_rows.append([sname, kind, p, iv[0], iv[1]])
            out['intervals'][sname][kind] = d
            print(f"  {kind:12s}: {d}")

        # Exact joint ratio bounds zeta_p^L / zeta_2^L (like-for-like vs DNS ESS ratios!)
        ratio_ps = [1, 2, 3, 4, 5, 6, 7, 8, 9, 10] if sname == 'em2.0_SF+grad_Dge0_h1' else [4, 6, 8, 10]
        for base_kind in ['lag_vv', 'lag_vu']:
            rname = f'{base_kind}_ratio'
            t2_raw = compute_interval_raw(2, base_kind, **kw)
            d = {}
            certs = {}
            for p in ratio_ps:
                iv, cert = compute_joint_lag_ratio_interval(p, base_kind=base_kind, t2_raw=t2_raw, **kw)
                d[str(p)] = list(iv)
                certs[str(p)] = cert
                csv_rows.append([sname, rname, p, iv[0], iv[1]])
            out['intervals'][sname][rname] = d
            out['joint_ratio_certs'][sname][rname] = certs
            print(f"  {rname:12s}: {d}")

    # 2b. 1D transverse-only diagnostic (with and without zeta_{0,3}=1) for comparison with 2D bivariate concavity
    out['tran_1d_diagnostic'] = {}
    for dname, sfd in [('1D_tran_only_em2.0', sf_1d_tran), ('1D_tran_z03eq1_em2.0', sf_1d_tran_z03)]:
        t2_raw = compute_interval_raw(2, 'lag_vv', err_mult=2.0, use_grad=False, sf_data=sfd)
        ratios_1d = {str(p): list(compute_joint_lag_ratio_interval(p, 'lag_vv', err_mult=2.0, use_grad=False, sf_data=sfd, t2_raw=t2_raw)[0]) for p in [4, 6, 8, 10]}
        out['tran_1d_diagnostic'][dname] = {
            'ell_2_abs': [round(float(t2_raw[1]), 4), round(float(t2_raw[2]), 4)],
            'lag_vv_ratio': ratios_1d,
        }
        print(f"  1D diagnostic {dname:20s}: ell_2={out['tran_1d_diagnostic'][dname]['ell_2_abs']} | ratios={ratios_1d}")

    # 3. Export explicit witness certificate for the extreme upper bound of Acc_A(p=2) at em=2.0
    z2_hi = out['intervals']['em2.0_SF+grad_Dge0_h1']['A']['2'][1]
    z2_wit = round(z2_hi - 1e-4, 4)
    ok, wit = build_and_solve_afriat(extra_for(2, 'A', z2_wit, 'ge'), err_mult=2.0, D_nonneg=True, h_max=1.0, return_witness=True)
    assert ok and wit['max_ineq_violation'] < 1e-9, f"Witness check failed: ok={ok}"
    out['witness_accA_p2_upper_em2'] = {'z2_A_upper': z2_hi, 'z2_A_witness': z2_wit, 'witness': wit}
    print(f"\nWitness for Acc_A(p=2) >= {z2_wit} (upper bound {z2_hi}, em=2.0): feasible={ok}, max_ineq_viol={wit['max_ineq_violation']:.2e}, min_D={min(wit['D']):.4f}")

    # 4. Export explicit witness certificate for simultaneous lower bounds of Lag_vv ratio (p=4,6,8,10) at em=2.0
    t2_raw_em2 = compute_interval_raw(2, 'lag_vv', err_mult=2.0)
    p4_raw_em2 = compute_interval_raw(4, 'lag_vv', err_mult=2.0)
    p6_raw_em2 = compute_interval_raw(6, 'lag_vv', err_mult=2.0)
    p8_raw_em2 = compute_interval_raw(8, 'lag_vv', err_mult=2.0)
    p10_raw_em2 = compute_interval_raw(10, 'lag_vv', err_mult=2.0)
    ex_lag_wit = (
        extra_for(2, 'lag_vv', t2_raw_em2[2] - 1e-6, 'ge')
        + extra_for(4, 'lag_vv', p4_raw_em2[1] + 1e-6, 'le')
        + extra_for(6, 'lag_vv', p6_raw_em2[1] + 1e-6, 'le')
        + extra_for(8, 'lag_vv', p8_raw_em2[1] + 1e-6, 'le')
        + extra_for(10, 'lag_vv', p10_raw_em2[1] + 1e-6, 'le')
    )
    ok_lw, lwit = build_and_solve_afriat(ex_lag_wit, err_mult=2.0, D_nonneg=True, h_max=1.0, return_witness=True)
    assert ok_lw, "Lagrangian ratio lower-bound witness failed!"
    lver = verify_witness_extension(lwit, err_mult=2.0)
    assert max(lver['max_sf_viol'], lver['max_gl_viol'], lver['max_gt_viol']) < 1e-9
    out['witness_lag_vv_ratio_lower_em2'] = {
        'verified_extension': lver,
        'witness': lwit,
    }
    print(f"Witness for simultaneous Lag_vv ratio lower bounds (em=2.0): feasible={ok_lw}, "
          f"ell_2={lver['ell_2_vv']:.5f}, ratios(4,6,8,10)=({lver['ratios_vv']['4']:.4f}, "
          f"{lver['ratios_vv']['6']:.4f}, {lver['ratios_vv']['8']:.4f}, {lver['ratios_vv']['10']:.4f}), "
          f"max_viol=({lver['max_sf_viol']:.1e}, {lver['max_gl_viol']:.1e}, {lver['max_gt_viol']:.1e})")

    # 4b. Joint single-spectrum witness simultaneously hitting DNS Acc_A(4)=1.60, Acc_A(6)=3.95, and Sawford (2015) exact ratios!
    t_joint = 1.0038
    ex_joint = [
        (0.5*(1.60 + 2.0), 8.0, 'eq', 4.0 - 0.5*(1.60 + 2.0)),
        (0.5*(3.95 + 3.0), 12.0, 'eq', 6.0 - 0.5*(3.95 + 3.0)),
        (0.0, 2.0 + t_joint, 'eq', t_joint),
        (0.0, 4.0 + 1.60*t_joint, 'eq', 1.60*t_joint),
        (0.0, 6.0 + 1.88*t_joint, 'eq', 1.88*t_joint),
        (0.0, 8.0 + 2.00*t_joint, 'eq', 2.00*t_joint),
        (0.0, 10.0 + 2.00*t_joint, 'eq', 2.00*t_joint),
    ]
    ok_jw, jwit = build_and_solve_afriat(ex_joint, err_mult=2.0, D_nonneg=True, h_max=1.0, return_witness=True)
    assert ok_jw, "Joint Acc_A(4,6) + Sawford witness failed!"
    jver = verify_witness_extension(jwit, err_mult=2.0)
    assert max(jver['max_sf_viol'], jver['max_gl_viol'], jver['max_gt_viol'], jver['max_primal_dual_diff']) < 1e-9
    jnodes = np.array(jwit['nodes'], dtype=float); jz = np.array(jwit['z'], dtype=float)
    jh1 = np.array(jwit['h1'], dtype=float); jh2 = np.array(jwit['h2'], dtype=float)
    def jz_ext(p1_v, p2_v): return float(np.min(jz + jh1*(p1_v - jnodes[:, 0]) + jh2*(p2_v - jnodes[:, 1])))
    j_accA = {str(p): float(2.0*brentq(lambda x: jz_ext(x, 2.0*p) + x - p, 0.0, p + 6.0, xtol=1e-12) - 0.5*p) for p in [2, 4, 6, 8]}
    j_accC = {str(p): float(2.0*brentq(lambda x: jz_ext(x, float(p)) + x - float(p), 0.0, 2.0*p + 6.0, xtol=1e-12) - 0.5*p) for p in [2, 4, 6, 8]}
    j_dC = {k: float(j_accA[k] - j_accC[k]) for k in ['2', '4', '6', '8']}
    out['witness_joint_acc46_sawford_em2'] = {
        'verified_extension': jver,
        'acc_A': j_accA,
        'acc_C': j_accC,
        'cancel_deficit': j_dC,
        'witness': jwit,
    }
    print(f"Joint single-spectrum witness (em=2.0): Acc_A(4,6,8)=({j_accA['4']:.4f},{j_accA['6']:.4f},{j_accA['8']:.4f}), "
          f"Delta_C(4,6,8)=({j_dC['4']:.3f},{j_dC['6']:.3f},{j_dC['8']:.3f}), "
          f"Lag_vv_ratio(4,6,8,10)=({jver['ratios_vv']['4']:.4f},{jver['ratios_vv']['6']:.4f},{jver['ratios_vv']['8']:.4f},{jver['ratios_vv']['10']:.4f})")

    # 5. Direct feasibility tests for DNS benchmarks (Acc p=2=0.25 and BS23 Lagrangian ratios)
    ok_25_em2 = build_and_solve_afriat(extra_for(2, 'A', 0.25, 'ge'), err_mult=2.0, D_nonneg=True, h_max=1.0)
    ok_25_em3 = build_and_solve_afriat(extra_for(2, 'A', 0.25, 'ge'), err_mult=3.0, D_nonneg=True, h_max=1.0)
    ok_25_em3_B = build_and_solve_afriat(extra_for(2, 'B', 0.25, 'ge'), err_mult=3.0, D_nonneg=True, h_max=1.0)
    out['p2_025_feasibility_test'] = {
        'Acc_A_ge_0.25_em2.0': ok_25_em2,
        'Acc_A_ge_0.25_em3.0': ok_25_em3,
        'Acc_B_ge_0.25_em3.0': ok_25_em3_B,
    }
    print("Direct LP test zeta_2^a >= 0.25:", out['p2_025_feasibility_test'])

    # Minimum error multiplier required to match BS23 DNS ratios (central and +1 sigma upper edge)
    bs23_targets = {
        'p4_central_1.53': (4, 1.53),
        'p4_upper1sig_1.54': (4, 1.54),
        'p6_central_1.74': (6, 1.74),
        'p6_upper1sig_1.76': (6, 1.76),
        'p8_central_1.83': (8, 1.83),
        'p8_upper1sig_1.86': (8, 1.86),
        'p10_central_1.83': (10, 1.83),
    }
    bs23_min_em = {k: min_err_mult_for_lag_ratio_target(p, val) for k, (p, val) in bs23_targets.items()}
    out['bs23_lag_ratio_min_err_mult'] = bs23_min_em
    print("Min err_mult for Lag_vv ratio to reach BS23 DNS:", bs23_min_em)

    out_dir = HERE / 'outputs'
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / 'afriat_bounds.json').write_text(json.dumps(out, indent=2))
    with (out_dir / 'afriat_bounds.csv').open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(['scenario', 'observable', 'p', 'lo', 'hi'])
        w.writerows(csv_rows)
    print(f"Saved {out_dir / 'afriat_bounds.json'} and .csv")


if __name__ == '__main__':
    main()
