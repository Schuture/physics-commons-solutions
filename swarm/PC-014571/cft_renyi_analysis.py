#!/usr/bin/env python3
"""Exact K-matrix edge-CFT Rényi entanglement entropy and finite-Ly TEE bias analysis.

Computes exact partition functions Z(alpha) = Tr exp(-alpha * H_E) for:
  - BIQH: K = [[0, 1], [1, 0]], |det K| = 1 (gamma_top = 0), general symmetric V > 0,
    with optional charge offset q0 (mod 1) representing incommensurate cylinder cuts.
  - Laughlin nu=1/2: K = [[2]], |det K| = 2 (gamma_top = 0.5 * ln 2).

Demonstrates analytically and numerically that:
  1. For any positive-definite V, the zero-mode Gaussian determinant cancels the Dedekind
     eta prefactor identically, leaving gamma_top = 0.5 * ln |det K|.
  2. For all finite Renyi orders alpha, the -pi * alpha * sum_j v_j / (12 Ly) Casimir
     term cancels in ln Z(alpha) - alpha * ln Z(1), leaving exponential O(exp(-pi Ly / (alpha * v_max)))
     corrections that are negative and peak around alpha ~ 5 for Ly = 6..10 and v_+ ~ 4..5.
  3. At alpha = inf (min-entropy S_inf = ln Z(1) + E_0), the Casimir term does NOT cancel:
       S_inf(Ly) = c_inf * Ly - gamma_top - pi * sum_j v_j / (12 Ly) + O(exp(-pi Ly / v_max)),
     giving a universal positive algebraic OLS bias:
       gamma_inf^OLS = gamma_top + (pi * sum_j v_j / 12) * b_{1/L}  (~ pi * sum_j v_j / (6 * L_eff)).
"""
import json
import math
import os
import numpy as np


def biqh_renyi_V(Ly, V, q0=0.0, N0=0.0, n_osc=800, lmax=24):
    """Exact (S_vn, S_2, S_5, S_inf) for K=[[0,1],[1,0]] with general 2x2 V > 0."""
    V = np.asarray(V, dtype=np.float64)
    Kinv = np.array([[0.0, 1.0], [1.0, 0.0]])
    eigvals = np.abs(np.linalg.eigvals(Kinv @ V))
    vp, vm = sorted(float(x) for x in eigvals)[::-1]
    M0 = Kinv @ V @ Kinv
    # Shift l by (l1_0, l2_0) where Q = l1 + l2 -> Q - q0, N = l1 - l2 -> N - N0
    l_shift = np.array([0.5 * (q0 + N0), 0.5 * (q0 - N0)], dtype=np.float64)
    ls = np.array([(l1, l2) for l1 in range(-lmax, lmax + 1) for l2 in range(-lmax, lmax + 1)],
                  dtype=np.float64) - l_shift[None, :]
    quad = 0.5 * np.einsum('ni,ij,nj->n', ls, M0, ls)
    e0_min = float(np.min(quad))
    beta = 2.0 * math.pi / Ly
    ks = np.arange(1, n_osc + 1, dtype=np.float64)

    def logZ(alpha):
        t = -alpha * beta * quad
        m = float(np.max(t))
        lz0 = m + math.log(float(np.sum(np.exp(t - m))))
        lzo = float(-np.sum(np.log(-np.expm1(-alpha * beta * vp * ks))))
        lzo += float(-np.sum(np.log(-np.expm1(-alpha * beta * vm * ks))))
        return lz0 + lzo

    lZ1 = logZ(1.0)
    da = 1e-6
    dlogZ = (logZ(1.0 + da) - logZ(1.0 - da)) / (2.0 * da)
    S_vn = lZ1 - dlogZ
    S_2 = -(logZ(2.0) - 2.0 * lZ1)
    S_5 = -(logZ(5.0) - 5.0 * lZ1) / 4.0
    S_inf = lZ1 + beta * e0_min
    return {'S_vn': S_vn, 'S_2': S_2, 'S_5': S_5, 'S_inf': S_inf, 'vp': vp, 'vm': vm}


def biqh_renyi(Ly, vp, vm, q0=0.0, N0=0.0, n_osc=800, lmax=24):
    """Diagonalized (vp, vm) BIQH: V11=V22=(vp+vm)/2, V12=(vp-vm)/2 (K_LL=1)."""
    V = np.array([[0.5 * (vp + vm), 0.5 * (vp - vm)],
                  [0.5 * (vp - vm), 0.5 * (vp + vm)]])
    return biqh_renyi_V(Ly, V, q0=q0, N0=N0, n_osc=n_osc, lmax=lmax)


def laughlin_renyi(Ly, v, q0=0.0, n_osc=800, Qmax=25):
    """Exact (S_vn, S_2, S_5, S_inf) for Laughlin K=[[2]] (gamma_top = 0.5 * ln 2)."""
    beta = 2.0 * math.pi / Ly
    qs = np.arange(-Qmax, Qmax + 1, dtype=np.float64) - q0
    quad = v * (qs ** 2)
    e0_min = float(np.min(quad))
    ks = np.arange(1, n_osc + 1, dtype=np.float64)

    def logZ(alpha):
        t = -alpha * beta * quad
        m = float(np.max(t))
        lz0 = m + math.log(float(np.sum(np.exp(t - m))))
        lzo = float(-np.sum(np.log(-np.expm1(-alpha * beta * v * ks))))
        return lz0 + lzo

    lZ1 = logZ(1.0)
    da = 1e-6
    S_vn = lZ1 - (logZ(1.0 + da) - logZ(1.0 - da)) / (2.0 * da)
    S_2 = -(logZ(2.0) - 2.0 * lZ1)
    S_5 = -(logZ(5.0) - 5.0 * lZ1) / 4.0
    S_inf = lZ1 + beta * e0_min
    return {'S_vn': S_vn, 'S_2': S_2, 'S_5': S_5, 'S_inf': S_inf}


def ols_gammas(xs, rows):
    xs = np.asarray(xs, dtype=np.float64)
    A = np.vstack([xs, np.ones_like(xs)]).T
    out = {}
    for k in ('S_vn', 'S_2', 'S_5', 'S_inf'):
        ys = np.array([r[k] for r in rows], dtype=np.float64)
        c, b = np.linalg.lstsq(A, ys, rcond=None)[0]
        out[k] = {'c': float(c), 'gamma': float(-b)}
    return out


def casimir_inf_bias(xs, v_sum, gamma_top=0.0):
    xs = np.asarray(xs, dtype=np.float64)
    A = np.vstack([xs, np.ones_like(xs)]).T
    _, b_inv = np.linalg.lstsq(A, 1.0 / xs, rcond=None)[0]
    return float(gamma_top + (math.pi * v_sum / 12.0) * b_inv)


def main():
    results = {}

    # 1. Verify exact theorem for general asymmetric V = [[3.5, 1.0], [1.0, 2.0]]
    V_asym = [[3.5, 1.0], [1.0, 2.0]]
    eigs = sorted(np.abs(np.linalg.eigvals(np.array([[0., 1.], [1., 0.]]) @ np.array(V_asym))), reverse=True)
    v_sum = float(sum(eigs))
    asym_table = []
    for L1, L2 in [(6, 10), (10, 14), (16, 24), (30, 50), (60, 100)]:
        xs = np.linspace(L1, L2, 5).tolist()
        rows = [biqh_renyi_V(L, V_asym) for L in xs]
        gs = ols_gammas(xs, rows)
        g_pred = casimir_inf_bias(xs, v_sum, gamma_top=0.0)
        asym_table.append({
            'window': [L1, L2],
            'gamma_vn': gs['S_vn']['gamma'],
            'gamma_2': gs['S_2']['gamma'],
            'gamma_5': gs['S_5']['gamma'],
            'gamma_inf': gs['S_inf']['gamma'],
            'casimir_inf_pred': g_pred,
        })
    results['biqh_asym_V_verification'] = {'V': V_asym, 'vp_vm': eigs, 'table': asym_table}

    # 2. BIQH at physical TeNPy velocities (vp, vm) = (4.28, 2.20) and (2.5, 2.5) on Ly=6,8,9,10,12,16,20
    phys_cases = {}
    for label, vp, vm, q0_map in [
        ('vp4.28_vm2.20_comm', 4.28, 2.20, {}),
        ('vp4.28_vm2.20_q0_exact', 4.28, 2.20,
         {L: (((L / 3.0) % 1.0) - 1.0 if ((L / 3.0) % 1.0) > 0.5 else ((L / 3.0) % 1.0))
          for L in (6, 8, 9, 10, 12, 14, 16, 20, 30, 40)}),
        ('vp2.50_vm2.50_comm', 2.50, 2.50, {}),
    ]:
        windows = {}
        for name, xs in [
            ('Ly_6_8_9', [6, 8, 9]),
            ('Ly_6_8_9_10', [6, 8, 9, 10]),
            ('Ly_10_12_14_16', [10, 12, 14, 16]),
            ('Ly_20_30_40', [20, 30, 40]),
        ]:
            rows = [biqh_renyi(L, vp, vm, q0=q0_map.get(L, 0.0)) for L in xs]
            gs = ols_gammas(xs, rows)
            windows[name] = {
                'xs': xs,
                'entropies': [{k: r[k] for k in ('S_vn', 'S_2', 'S_5', 'S_inf')} for r in rows],
                'gamma': {k: gs[k]['gamma'] for k in ('S_vn', 'S_2', 'S_5', 'S_inf')},
                'casimir_inf_pred': casimir_inf_bias(xs, vp + vm, 0.0),
            }
        phys_cases[label] = windows
    results['biqh_physical'] = phys_cases

    # 3. Laughlin K=2 control (v=2.0, gamma_top = 0.5*ln2 = 0.34657)
    laugh_table = []
    for name, xs in [('Ly_6_8_9_10', [6, 8, 9, 10]), ('Ly_12_16_20', [12, 16, 20]), ('Ly_30_40_60', [30, 40, 60])]:
        rows = [laughlin_renyi(L, 2.0, q0=0.0) for L in xs]
        gs = ols_gammas(xs, rows)
        laugh_table.append({
            'window': name,
            'xs': xs,
            'gamma': {k: gs[k]['gamma'] for k in ('S_vn', 'S_2', 'S_5', 'S_inf')},
            'casimir_inf_pred': casimir_inf_bias(xs, 2.0, 0.5 * math.log(2.0)),
        })
    results['laughlin_control'] = laugh_table

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'cft_renyi_benchmarks.json')
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, 'w') as f:
        json.dump(results, f, indent=2)

    print("=== BIQH asymmetric V=[[3.5,1],[1,2]] (vp,vm) =", [round(x, 4) for x in eigs], "===")
    for row in asym_table:
        print(f"  {row['window']}: gamma=[{row['gamma_vn']:.5f}, {row['gamma_2']:.5f}, {row['gamma_5']:.5f}, {row['gamma_inf']:.5f}]  Casimir_inf={row['casimir_inf_pred']:.5f}")
    print("=== BIQH vp=4.28, vm=2.20 ===")
    for label in ('vp4.28_vm2.20_comm', 'vp4.28_vm2.20_q0_exact', 'vp2.50_vm2.50_comm'):
        print(f"  [{label}]")
        for wn, w in phys_cases[label].items():
            g = w['gamma']
            print(f"    {wn:15s}: gamma=[{g['S_vn']:.4f}, {g['S_2']:.4f}, {g['S_5']:.4f}, {g['S_inf']:.4f}]  Casimir_inf={w['casimir_inf_pred']:.4f}")
    print("=== Laughlin K=2 (v=2.0, true gamma=0.34657) ===")
    for row in laugh_table:
        g = row['gamma']
        print(f"  {row['window']:15s}: gamma=[{g['S_vn']:.5f}, {g['S_2']:.5f}, {g['S_5']:.5f}, {g['S_inf']:.5f}]  Casimir_inf={row['casimir_inf_pred']:.5f}")
    print("Saved", out_path)


if __name__ == '__main__':
    main()
