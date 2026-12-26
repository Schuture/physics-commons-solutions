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
"""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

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

    rows, rhs = [], []
    for i in range(M):
        p1i, p2i = pts[i]
        for j in range(M):
            if i == j:
                continue
            p1j, p2j = pts[j]
            row = np.zeros(3*M)
            row[j] = 1.0
            row[i] = -1.0
            row[M + i] = -(p1j - p1i)
            row[2*M + i] = -(p2j - p2i)
            rows.append(row)
            rhs.append(0.0)
    if D_nonneg:
        for i in range(M):
            p1i, p2i = pts[i]
            row = np.zeros(3*M)
            row[i] = 1.0
            row[M + i] = -p1i
            row[2*M + i] = -p2i
            rows.append(row)
            rhs.append(3.0)

    A_ub = np.array(rows)
    b_ub = np.array(rhs)
    res = linprog(np.zeros(3*M), A_ub=A_ub, b_ub=b_ub, bounds=vb, method='highs')
    if not return_witness:
        return bool(res.success)
    if not res.success:
        return False, None
    x = res.x
    max_viol = float(np.max(A_ub @ x - b_ub))
    witness = {
        'nodes': [[pts[i][0], pts[i][1]] for i in range(M)],
        'z': [float(x[i]) for i in range(M)],
        'h1': [float(x[M + i]) for i in range(M)],
        'h2': [float(x[2*M + i]) for i in range(M)],
        'D': [float(pts[i][0]*x[M+i] + pts[i][1]*x[2*M+i] + 3.0 - x[i]) for i in range(M)],
        'max_ineq_violation': max_viol,
    }
    return True, witness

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

def compute_interval(p, kind, err_mult=2.0, use_grad=True, D_nonneg=True, h_max=1.0,
                     sf_data=EUL_SF, gt_override=None, n_bisect=20):
    gl = EUL_GL if use_grad else []
    gt = (EUL_GT if gt_override is None else gt_override) if use_grad else []
    if not build_and_solve_afriat([], sf_data, gl, gt, err_mult, D_nonneg, h_max):
        return (None, None)
    lo_cap = 0.0 if kind.startswith('lag') else -0.3
    hi_cap = 4.0 if kind.startswith('lag') else 12.0
    lo, hi = lo_cap, hi_cap
    for _ in range(n_bisect):
        mid = 0.5*(lo + hi)
        if build_and_solve_afriat(extra_for(p, kind, mid, 'le'), sf_data, gl, gt, err_mult, D_nonneg, h_max):
            hi = mid
        else:
            lo = mid
    zmin = hi
    lo, hi = zmin, hi_cap
    for _ in range(n_bisect):
        mid = 0.5*(lo + hi)
        if build_and_solve_afriat(extra_for(p, kind, mid, 'ge'), sf_data, gl, gt, err_mult, D_nonneg, h_max):
            lo = mid
        else:
            hi = mid
    zmax = lo
    return (round(float(zmin), 4), round(float(zmax), 4))

def main():
    out = {}
    # 1. Exact feasibility / concavity audit
    sf_nop3 = [x for x in EUL_SF if not (x[0] == 3.0 and x[1] == 0.0)]
    sf_nop3_12 = [x for x in sf_nop3 if not (x[0] == 1.0 and x[1] == 2.0)]
    sf_nop3_40 = [x for x in sf_nop3 if not (x[0] == 4.0 and x[1] == 0.0)]
    feas = {
        'full_SF_and_grad_Dge0': round(min_feasible_err_mult(D_nonneg=True), 4),
        'full_SF_and_grad_Dfree': round(min_feasible_err_mult(D_nonneg=False), 4),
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
    ]
    out['intervals'] = {}
    csv_rows = []
    for sname, kw in scenarios:
        out['intervals'][sname] = {}
        print(f"\n=== Scenario: {sname} ===")
        obs_list = [
            ('A', [1,2,3,4,5,6,8]),
            ('B', [1,2,3,4,5,6,8]),
            ('uv', [2,4,6,8]),
            ('omg', [2,4,6,8]),
            ('eps', [2,4,6,8]),
            ('acc_C', [2,4,6,8]),
            ('lag_vv', [1,2,3,4,6,8,10]),
            ('lag_vu', [1,2,4,6,8,10]),
        ] if sname == 'em2.0_SF+grad_Dge0_h1' else [
            ('A', [2,4,6,8]),
            ('B', [2,4,6,8]),
            ('omg', [4,6]),
            ('eps', [4,6]),
            ('lag_vv', [4,8,10]),
            ('lag_vu', [8,10]),
        ]
        for kind, ps in obs_list:
            d = {}
            for p in ps:
                iv = compute_interval(p, kind, **kw)
                d[str(p)] = list(iv)
                csv_rows.append([sname, kind, p, iv[0], iv[1]])
            out['intervals'][sname][kind] = d
            print(f"  {kind:6s}: {d}")

    # 3. Export explicit witness certificate for the extreme upper bound of Acc_A(p=2) at em=2.0
    z2_hi = out['intervals']['em2.0_SF+grad_Dge0_h1']['A']['2'][1]
    z2_wit = round(z2_hi - 1e-4, 4)  # strictly inside rounded upper bound
    ok, wit = build_and_solve_afriat(extra_for(2, 'A', z2_wit, 'ge'), err_mult=2.0, D_nonneg=True, h_max=1.0, return_witness=True)
    assert ok and wit['max_ineq_violation'] < 1e-9, f"Witness check failed: ok={ok}"
    out['witness_accA_p2_upper_em2'] = {'z2_A_upper': z2_hi, 'z2_A_witness': z2_wit, 'witness': wit}
    print(f"\nWitness for Acc_A(p=2) >= {z2_wit} (upper bound {z2_hi}, em=2.0): feasible={ok}, max_ineq_viol={wit['max_ineq_violation']:.2e}, min_D={min(wit['D']):.4f}")

    # Also verify DNS p=2=0.25 is infeasible even at em=3.0!
    ok_25_em2 = build_and_solve_afriat(extra_for(2, 'A', 0.25, 'ge'), err_mult=2.0, D_nonneg=True, h_max=1.0)
    ok_25_em3 = build_and_solve_afriat(extra_for(2, 'A', 0.25, 'ge'), err_mult=3.0, D_nonneg=True, h_max=1.0)
    ok_25_em3_B = build_and_solve_afriat(extra_for(2, 'B', 0.25, 'ge'), err_mult=3.0, D_nonneg=True, h_max=1.0)
    out['p2_025_feasibility_test'] = {
        'Acc_A_ge_0.25_em2.0': ok_25_em2,
        'Acc_A_ge_0.25_em3.0': ok_25_em3,
        'Acc_B_ge_0.25_em3.0': ok_25_em3_B,
    }
    print("Direct LP test zeta_2^a >= 0.25:", out['p2_025_feasibility_test'])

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
