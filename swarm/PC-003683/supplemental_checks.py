#!/usr/bin/env python3
"""
Supplemental checks for PC-003683:
  1. Resolve the [A3] lam=0.00 max T(4/3) threshold-grid artifact using threshold-clustered phi grids.
  2. Test finite-N q-deformed Theorem 4 convergence (lam=0.50, N=10, parity-even) as (m_max, M_s, K_th) increase,
     plus finite-N out-of-sample unitarity checks at lam=0.00 and lam=0.50.
  3. Check exact [A3] lam=0.00, 0.25, 0.50, 0.75 at s_* = 2.0 (in addition to 4/3).
  4. Verify small-lambda [B1] lam=0.00 relative unitarity violation (normalized to amplitude scale).
  5. Check finite-N q-deformed max g_B^2 at lam=0.25 and 0.75 (for completeness alongside 0.00 and 0.50).
"""
import json
import os
import sys
import warnings
import numpy as np
import cvxpy as cp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bootstrap_cs import (
    X0, R0, exact_gB2, exact_T_inf,
    build_multich_basis, make_s_grid, solve_multich_strict
)

warnings.filterwarnings('ignore', category=UserWarning)


def solve_1ch_clustered(lam, N_max=80, M_grid=400, n_thresh=30, eps_lo=1e-6, eps_hi=1e-2,
                        has_pole=False, objective='max_T', s_star=4.0/3.0, sB=2.0):
    s0 = 2.0
    r0 = np.sqrt(4.0 - s0)
    phi_u = np.pi * (np.arange(M_grid) + 0.5) / M_grid
    if n_thresh > 0:
        phi_t = np.geomspace(eps_lo, eps_hi, n_thresh)
        phi_hi = np.pi - np.geomspace(eps_lo, eps_hi, n_thresh)
        phi = np.unique(np.concatenate([phi_u, phi_t, phi_hi]))
    else:
        phi = phi_u
    rho = np.exp(1j * phi)
    sq4ms = r0 * (1.0 - rho) / (1.0 + rho)
    s_grid = 4.0 - sq4ms ** 2
    s_grid = s_grid.real + 1j * np.maximum(0.0, s_grid.imag)
    denom = 4.0 * np.sqrt(s_grid)

    cols = ([1.0 / (sB - s_grid) / denom] if has_pole else []) + [sq4ms / denom] + [(rho ** n) / denom for n in range(N_max + 1)]
    A = np.column_stack(cols)
    x = cp.Variable(A.shape[1])
    S_re = np.cos(np.pi * lam) - A.imag @ x
    S_im = A.real @ x
    cons = [cp.norm(cp.vstack([S_re, S_im]), 2, axis=0) <= 1.0]
    if has_pole:
        cons.append(x[0] >= 0)

    r_s = (r0 - np.sqrt(4.0 - s_star)) / (r0 + np.sqrt(4.0 - s_star))
    vec = ([1.0 / (sB - s_star)] if has_pole else []) + [np.sqrt(4.0 - s_star)] + [r_s ** n for n in range(N_max + 1)]
    expr = np.array(vec) @ x
    obj = cp.Minimize(expr) if objective == 'min_T' else cp.Maximize(expr)
    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    xv = x.value

    # Out-of-sample check including near-threshold s = 4 + 1e-8..4+1e-2
    phi_os = np.unique(np.concatenate([
        np.pi * (np.arange(2000) + 0.5) / 2000,
        np.geomspace(1e-6, 1e-2, 100),
        np.pi - np.geomspace(1e-6, 1e-2, 100),
    ]))
    rho_os = np.exp(1j * phi_os)
    sq_os = r0 * (1.0 - rho_os) / (1.0 + rho_os)
    s_os = 4.0 - sq_os ** 2
    s_os = s_os.real + 1j * np.maximum(0.0, s_os.imag)
    d_os = 4.0 * np.sqrt(s_os)
    cols_os = ([1.0 / (sB - s_os) / d_os] if has_pole else []) + [sq_os / d_os] + [(rho_os ** n) / d_os for n in range(N_max + 1)]
    S_os = np.cos(np.pi * lam) + 1j * (np.column_stack(cols_os) @ xv)
    return {
        'val': float(prob.value), 'status': prob.status,
        'os_viol': float(np.max(np.abs(S_os)) - 1.0),
        'S0_at_s_4p1e4': float(abs(np.cos(np.pi * lam) + 1j * (np.array(
            ([1.0 / (sB - 4.0001)] if has_pole else []) + [-0.01j] + [((r0 + 0.01j) / (r0 - 0.01j)) ** n for n in range(N_max + 1)]
        ) @ xv) / (4.0 * np.sqrt(4.0001)))),
        'n_grid': int(len(phi)),
    }


def solve_multich_finiteN_oos(lam, N_r, sB=2.0, N1=8, N2=3, m_max=4, M_s=60, K_th=32,
                              has_pole=True, objective='max_gB2', add_odd=True, tol=1e-9):
    sg = make_s_grid(M_s, s_hi=1e6, n_geom=20)
    th = 2.0 * np.pi * np.arange(K_th) / K_th
    BdFF, BeFF, BdFA, BeFA, nms = build_multich_basis(sg, th, sB=sB, N1=N1, N2=N2, has_pole=has_pole, add_odd=add_odd)
    ms = np.arange(-m_max, m_max + 1)
    E = np.exp(-1j * ms[:, None] * th[None, :]) / K_th
    proj = lambda B: np.einsum('mk,bjk->mjb', E, B) / (4.0 * np.sqrt(sg)[None, :, None])
    PI0, PA0 = proj(BdFA), proj(BeFA)
    Ps0, Pa0 = 0.5 * proj(BdFF + BeFF), 0.5 * proj(BdFF - BeFF)

    if lam == 0:
        c_Is, c_Ia, c_As = (N_r + 1.0) / 2, (N_r - 1.0) / 2, 0.5
        nu_s = nu_a = nu_I = 0.0
    else:
        kap = N_r / lam
        qn = lambda m: np.sin(np.pi * m / kap) / np.sin(np.pi / kap)
        c_Is, c_Ia, c_As = qn(N_r + 1) / qn(2), qn(N_r - 1) / qn(2), 1.0 / qn(2)
        nu_s, nu_a, nu_I = -1.0 / kap, +1.0 / kap, lam
    Cd, Ce, CA = c_Is + c_Ia, c_Is - c_Ia, 2.0 * c_As
    FI = PI0 + (Ce / Cd) * PA0
    FA = (CA / Cd) * PA0
    Fs = (1.0 / Cd) * Ps0
    Fa = (1.0 / Cd) * Pa0
    idI = np.cos(np.pi * nu_I) + 1j * np.sign(ms) * np.sin(np.pi * nu_I)
    ids = np.cos(np.pi * nu_s) + 1j * np.sign(ms) * np.sin(np.pi * nu_s)
    ida = np.cos(np.pi * nu_a) + 1j * np.sign(ms) * np.sin(np.pi * nu_a)

    y = cp.Variable(BdFF.shape[0])
    cons = [y[0] >= 0] if has_pole else []
    for im, m in enumerate(ms):
        cons.append(cp.norm(cp.vstack([idI[im].real - FI[im].imag @ y, idI[im].imag + FI[im].real @ y]), 2, axis=0) <= 1.0)
        cons.append(cp.norm(cp.vstack([1.0 - FA[im].imag @ y, FA[im].real @ y]), 2, axis=0) <= 1.0)
        if m % 2 == 0:
            cons.append(cp.norm(cp.vstack([ids[im].real - Fs[im].imag @ y, ids[im].imag + Fs[im].real @ y]), 2, axis=0) <= 1.0)
        else:
            cons.append(cp.norm(cp.vstack([ida[im].real - Fa[im].imag @ y, ida[im].imag + Fa[im].real @ y]), 2, axis=0) <= 1.0)
    obj = cp.Maximize(y[0])
    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    yv = y.value

    # Out-of-sample check on denser s-grid and higher |m| = m_max + 6
    s_os = np.unique(np.concatenate([4.0 + np.geomspace(1e-7, 1e-1, 30), np.linspace(4.1, 60.0, 50), np.geomspace(60.0, 1e8, 40)]))
    th_os = 2.0 * np.pi * np.arange(64) / 64
    B1o, B2o, B3o, B4o, _ = build_multich_basis(s_os, th_os, sB=sB, N1=N1, N2=N2, has_pole=has_pole, add_odd=add_odd)
    ms_os = np.arange(-(m_max + 6), m_max + 7)
    Eo = np.exp(-1j * ms_os[:, None] * th_os[None, :]) / 64
    pr = lambda B: np.einsum('mk,bjk,b->mj', Eo, B, yv) / (4.0 * np.sqrt(s_os)[None, :])
    FIo = pr(B3o) + (Ce / Cd) * pr(B4o)
    FAo = (CA / Cd) * pr(B4o)
    Fso = (1.0 / Cd) * 0.5 * pr(B1o + B2o)
    Fao = (1.0 / Cd) * 0.5 * pr(B1o - B2o)
    idIo = np.cos(np.pi * nu_I) + 1j * np.sign(ms_os) * np.sin(np.pi * nu_I)
    idso = np.cos(np.pi * nu_s) + 1j * np.sign(ms_os) * np.sin(np.pi * nu_s)
    idao = np.cos(np.pi * nu_a) + 1j * np.sign(ms_os) * np.sin(np.pi * nu_a)
    vI = float(np.max(np.abs(idIo[:, None] + 1j * FIo)) - 1.0)
    vA = float(np.max(np.abs(1.0 + 1j * FAo)) - 1.0)
    vs = float(np.max(np.abs(idso[ms_os % 2 == 0, None] + 1j * Fso[ms_os % 2 == 0])) - 1.0)
    va = float(np.max(np.abs(idao[ms_os % 2 == 1, None] + 1j * Fao[ms_os % 2 == 1])) - 1.0)
    return {
        'lam': lam, 'N': N_r, 'C_d': float(Cd), 'C_e': float(Ce), 'C_A': float(CA),
        'N1': N1, 'N2': N2, 'm_max': m_max, 'M_s': M_s, 'K_th': K_th, 'add_odd': add_odd,
        'val': float(prob.value), 'exact_inf': exact_gB2(sB, lam), 'ratio': float(prob.value) / exact_gB2(sB, lam),
        'status': prob.status, 'os_viol_I': vI, 'os_viol_A': vA, 'os_viol_s': vs, 'os_viol_a': va,
    }


def main():
    out = {}

    print("=== [S1] Resolution of [A3] lam=0.00 max T(4/3) threshold-grid artifact ===")
    s1 = []
    for n_th, eps_lo, M_g, N_m in [
        (0, 1e-6, 400, 80),
        (20, 1e-4, 400, 80),
        (30, 1e-6, 400, 80),
        (50, 1e-8, 400, 80),
        (60, 1e-10, 400, 80),
        (60, 1e-10, 600, 120),
    ]:
        r = solve_1ch_clustered(0.0, N_max=N_m, M_grid=M_g, n_thresh=n_th, eps_lo=eps_lo, eps_hi=1e-2, objective='max_T')
        r.update({'n_thresh': n_th, 'eps_lo': eps_lo, 'M_grid': M_g, 'N_max': N_m})
        s1.append(r)
        print(f"  n_th={n_th:2d} eps_lo={eps_lo:.0e} N={N_m:3d} M={M_g:3d} (pts={r['n_grid']:3d}): max_T(4/3)={r['val']:.6f} os_viol={r['os_viol']:+.2e} [{r['status']}]")
    out['S1_lam0_maxT43_clustering'] = s1

    print("\n=== [S2] Single-channel pole-free [min, max] T(2.0) (N=80, M=400 + threshold clustering) ===")
    s2 = []
    for lam in [0.0, 0.25, 0.50, 0.75]:
        t_lo = exact_T_inf(2.0, lam)
        t_hi = -exact_T_inf(2.0, 1.0 - lam)
        rmin = solve_1ch_clustered(lam, N_max=80, M_grid=400, n_thresh=40, eps_lo=1e-8, objective='min_T', s_star=2.0)
        rmax = solve_1ch_clustered(lam, N_max=80, M_grid=400, n_thresh=40, eps_lo=1e-8, objective='max_T', s_star=2.0)
        rec = {
            'lam': lam, 's_star': 2.0,
            'boot_min': rmin['val'], 'exact_inf': t_lo, 'os_viol_min': rmin['os_viol'], 'status_min': rmin['status'],
            'boot_max': rmax['val'], 'exact_thresh': t_hi, 'os_viol_max': rmax['os_viol'], 'status_max': rmax['status'],
        }
        s2.append(rec)
        print(f"  lam={lam:4.2f}: min={rmin['val']:10.5f} (ex {t_lo:10.5f}) | max={rmax['val']:10.5f} (ex {t_hi:10.5f}) [{rmin['status']}/{rmax['status']}]")
    out['S2_polefree_T2'] = s2

    print("\n=== [S3] Theorem 4 finite-N parity-even convergence at lam=0.50, N=10 ===")
    s3 = []
    for mm, Ms, Kth in [(4, 60, 32), (8, 80, 48), (12, 100, 64), (16, 120, 80)]:
        r = solve_multich_finiteN_oos(0.5, 10, N1=8, N2=3, m_max=mm, M_s=Ms, K_th=Kth, add_odd=False, tol=1e-9)
        s3.append(r)
        print(f"  m_max={mm:2d} M_s={Ms:3d} K_th={Kth:2d}: gB2={r['val']:.5f} violI={r['os_viol_I']:+.2e} violA={r['os_viol_A']:+.2e} [{r['status']}]")
    out['S3_theorem4_convergence'] = s3

    print("\n=== [S4] Finite-N q-deformed max g_B^2 at lam=0.25, 0.75 + OOS at lam=0.00, 0.50 ===")
    s4 = []
    for lam in [0.0, 0.25, 0.50, 0.75]:
        for N_r in [10, 50, 100]:
            r = solve_multich_finiteN_oos(lam, N_r, N1=8, N2=3, m_max=4, M_s=60, K_th=32, add_odd=True, tol=1e-8)
            s4.append(r)
            print(f"  lam={lam:4.2f} N={N_r:3d}: gB2={r['val']:8.4f} (inf {r['exact_inf']:8.4f}, rat={r['ratio']:.4f}) vI={r['os_viol_I']:+.1e} vA={r['os_viol_A']:+.1e} vs={r['os_viol_s']:+.1e} va={r['os_viol_a']:+.1e} [{r['status']}]")
    out['S4_finiteN_oos_all_lam'] = s4

    print("\n=== [S5] Multi-channel lam=0.00 max g_B^2 check with higher K_th=96 & m_max=14 ===")
    r_b_chk = solve_multich_strict(0.0, sB=2.0, N1=8, N2=4, m_max=14, M_s=100, K_th=96)
    print(f"  lam=0.00 (8,4,m=14,M=100,K=96): gB2={r_b_chk['val']:.4f} violI={r_b_chk['os_viol_I']:+.2e} ImA={r_b_chk['os_min_ImA']:+.2e} non2={r_b_chk['max_non_arg2_coeff']:.2e} [{r_b_chk['status']}]")
    out['S5_lam0_K96_check'] = r_b_chk

    print("\n=== [S6] Finite-N lam=0.50 N=10 odd refined (m_max=8, M_s=80, K_th=48) ===")
    r_odd_ref = solve_multich_finiteN_oos(0.5, 10, N1=8, N2=3, m_max=8, M_s=80, K_th=48, add_odd=True, tol=1e-9)
    print(f"  lam=0.50 N=10 (m=8,M=80,K=48,odd=True): gB2={r_odd_ref['val']:.4f} rat={r_odd_ref['ratio']:.5f} vI={r_odd_ref['os_viol_I']:+.2e} vA={r_odd_ref['os_viol_A']:+.2e} [{r_odd_ref['status']}]")
    out['S6_lam05_N10_odd_refined'] = r_odd_ref

    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'supplemental_results.json')
    with open(out_path, 'w') as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == '__main__':
    main()
