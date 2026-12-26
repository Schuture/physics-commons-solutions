#!/usr/bin/env python3
"""
2+1D rho-disk numerical S-matrix bootstrap with matter Chern-Simons modified identity
cos(pi*nu_c), relativistic Aharonov-Bohm forward divergence, and q-deformed / large-N crossing
(arXiv:2210.07272 eqs. (1.9)-(1.10), (1.12), (F.9)-(F.11) and arXiv:1404.6373).

Suites:
  A. Single-channel (no t,u cuts) rho-disk bootstrap vs Theorems 1 & 2 and exact 1404.6373:
     - Convergence table over (N_max, M_grid) for max g_B^2 (through N_max=160)
     - Scan of max g_B^2 over lambda and m_B^2
     - Pole-free [min T(s_*), max T(s_*)] at s_* = 4/3 (see supplemental_checks.py for 2)
     - 1D left-hand cut (sigma_- <= 0 on s <= 0) relaxation benchmark
  B. Parity-even regular multi-channel bootstrap, strict N -> inf (2210.07272 eq. (1.12)):
     - Sampled objectives only. See review_checks.py for the two disputed points.
     - Cutoff dependence in (N1, N2, m_max, M_s, K_th) and out-of-sample residuals
     - Pole-free [min T_I(4/3), max T_I(4/3)] across lambda
  C. Truncated finite-N model with q-deformed crossing (2210.07272 eq. (1.10)):
     - max g_B^2 and pole-free [min T_I(4/3), max T_I(4/3)] at N = 10, 20, 50, 100, 500
     - Direct test of Theorem 4 (finite-N parity-even rigidity at lambda = 0.50)

Run with:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 bootstrap_cs.py
"""
import json
import os
import time
import numpy as np
import mpmath as mp
import cvxpy as cp

mp.mp.dps = 40

X0 = 4.0 / 3.0
R0 = np.sqrt(4.0 - X0)


def H_M_mp(s):
    sq = mp.sqrt(s)
    return mp.log((mp.mpf('0.5') + 1 / sq) / (-mp.mpf('0.5') + 1 / sq)) / (8 * mp.pi * sq)


def exact_gB2(sB, lam):
    sB = mp.mpf(str(sB))
    lam = mp.mpf(str(lam))
    if lam == 0:
        return float(1 / mp.diff(H_M_mp, sB))
    sq = mp.sqrt(sB)
    a = 4 * mp.pi * lam * sq
    arg = a * H_M_mp(sB)
    b4t = a * mp.cosh(arg) / mp.sinh(arg)
    num = 4 * sq * mp.sin(mp.pi * lam) * (b4t * mp.cosh(arg) - a * mp.sinh(arg))
    den_fn = lambda s: (4 * mp.pi * lam * mp.sqrt(s) * mp.cosh(4 * mp.pi * lam * mp.sqrt(s) * H_M_mp(s))
                        - b4t * mp.sinh(4 * mp.pi * lam * mp.sqrt(s) * H_M_mp(s)))
    return float(-num / mp.diff(den_fn, sB))


def exact_T_inf(s, lam):
    s = mp.mpf(str(s))
    lam = mp.mpf(str(lam))
    if lam == 0:
        return float((-1 / H_M_mp(s)).real)
    sq = mp.sqrt(s)
    arg = 4 * mp.pi * lam * sq * H_M_mp(s)
    return float((-4 * sq * mp.sin(mp.pi * lam) * mp.cosh(arg) / mp.sinh(arg)).real)


# ---------------------------------------------------------------------------
# Suite A: Single-channel (no t,u cuts) 2+1D rho-disk bootstrap
# ---------------------------------------------------------------------------
def solve_1ch(lam, sB=2.0, N_max=40, M_grid=200, has_pole=True, objective='max_gB2', s_star=4.0/3.0, lhc_poles=None):
    s0 = 2.0
    r0 = np.sqrt(4.0 - s0)
    phi = np.pi * (np.arange(M_grid) + 0.5) / M_grid
    rho = np.exp(1j * phi)
    sq4ms = r0 * (1.0 - rho) / (1.0 + rho)
    s_grid = 4.0 - sq4ms ** 2
    s_grid = s_grid.real + 1j * np.maximum(0.0, s_grid.imag)
    denom = 4.0 * np.sqrt(s_grid)

    cols = []
    if has_pole:
        cols.append((1.0 / (sB - s_grid)) / denom)
    cols.append(sq4ms / denom)
    for n in range(N_max + 1):
        cols.append((rho ** n) / denom)
    A = np.column_stack(cols)
    x = cp.Variable(A.shape[1])

    if lhc_poles is not None:
        P_L = (1.0 / (s_grid[:, None] + lhc_poles[None, :])) / denom[:, None]
        mu = cp.Variable(len(lhc_poles), nonneg=True)
        S_re = np.cos(np.pi * lam) - A.imag @ x - P_L.imag @ mu
        S_im = A.real @ x + P_L.real @ mu
    else:
        mu = None
        S_re = np.cos(np.pi * lam) - A.imag @ x
        S_im = A.real @ x

    cons = [cp.norm(cp.vstack([S_re, S_im]), 2, axis=0) <= 1.0]
    if has_pole:
        cons.append(x[0] >= 0)

    if objective == 'max_gB2':
        obj = cp.Maximize(x[0])
    else:
        r_s = (r0 - np.sqrt(4.0 - s_star)) / (r0 + np.sqrt(4.0 - s_star))
        vec = []
        if has_pole:
            vec.append(1.0 / (sB - s_star))
        vec.append(np.sqrt(4.0 - s_star))
        vec.extend([r_s ** n for n in range(N_max + 1)])
        expr = np.array(vec) @ x
        obj = cp.Minimize(expr) if objective == 'min_T' else cp.Maximize(expr)

    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=1e-10, tol_gap_rel=1e-10, tol_feas=1e-10)
    xv = x.value
    # Out-of-sample check on 2000-point denser grid
    phi_os = np.pi * (np.arange(2000) + 0.5) / 2000
    rho_os = np.exp(1j * phi_os)
    sq_os = r0 * (1.0 - rho_os) / (1.0 + rho_os)
    s_os = 4.0 - sq_os ** 2
    s_os = s_os.real + 1j * np.maximum(0.0, s_os.imag)
    d_os = 4.0 * np.sqrt(s_os)
    cols_os = ([(1.0 / (sB - s_os)) / d_os] if has_pole else []) + [sq_os / d_os] + [(rho_os ** n) / d_os for n in range(N_max + 1)]
    A_os = np.column_stack(cols_os)
    S_os = np.cos(np.pi * lam) + 1j * (A_os @ xv)
    if lhc_poles is not None:
        S_os += 1j * ((1.0 / (s_os[:, None] + lhc_poles[None, :])) / d_os[:, None]) @ mu.value
    os_viol = float(np.max(np.abs(S_os)) - 1.0)
    return {
        'val': float(prob.value), 'status': prob.status, 'os_viol': os_viol,
        'c_inf': float(xv[1 if has_pole else 0]),
    }


# ---------------------------------------------------------------------------
# Suites B & C: Truncated 2+1D multi-channel rho-disk bootstrap
# ---------------------------------------------------------------------------
def build_multich_basis(s_grid, theta_grid, sB=2.0, N1=8, N2=4, has_pole=True, add_odd=False):
    S, TH = np.meshgrid(s_grid, theta_grid, indexing='ij')
    p2 = (S - 4.0) / 4.0
    T = -2.0 * p2 * (1.0 - np.cos(TH))
    U = 4.0 - S - T
    sqS = -1j * np.sqrt(np.maximum(0.0, S - 4.0))
    sqT = np.sqrt(4.0 - T)
    sqU = np.sqrt(4.0 - U)
    rS = (R0 - sqS) / (R0 + sqS)
    rT = (R0 - sqT) / (R0 + sqT)
    rU = (R0 - sqU) / (R0 + sqU)
    esq = 0.5 * (S - 4.0) * np.sqrt(S) * np.sin(TH)

    def ev(a1, a2, a3, q1, q2, q3, r1, r2, r3, e):
        cols, nms = [], []
        if has_pole:
            cols.append(1.0 / (sB - a2)); nms.append('pole2')
        cols.extend([q1, q2, q3, np.ones_like(r1)]); nms.extend(['sq1', 'sq2', 'sq3', 'c0'])
        for n in range(1, N1 + 1):
            cols.extend([r1 ** n, r2 ** n, r3 ** n])
            nms.extend([f'r1^{n}', f'r2^{n}', f'r3^{n}'])
        for a in range(1, N2):
            for b in range(1, N2 - a + 1):
                cols.extend([r1 ** a * r2 ** b, r1 ** a * r3 ** b, r2 ** a * r3 ** b])
                nms.extend([f'r1^{a}r2^{b}', f'r1^{a}r3^{b}', f'r2^{a}r3^{b}'])
        if add_odd:
            for idx_k, (qk, rk) in enumerate([(q1, r1), (q2, r2), (q3, r3)], 1):
                dk = 1.0 / (2.0 + qk) ** 2
                cols.extend([1j * e * dk, 1j * e * dk * rk])
                nms.extend([f'odd{idx_k}_0', f'odd{idx_k}_1'])
            cols.append(1j * e / ((2.0 + q1) * (2.0 + q3))); nms.append('odd_13')
        return np.stack(cols, axis=0), nms

    BdFF, nms = ev(S, T, U, sqS, sqT, sqU, rS, rT, rU, esq)
    BeFF, _ = ev(S, U, T, sqS, sqU, sqT, rS, rU, rT, -esq)
    # Crossing [1,-3 -> 4,-2]: (s_FF, t_FF, u_FF) = (u_FA, s_FA, t_FA) and det(p1,-p3,p4) = +det(p1,p2,p3),
    # so E_FF = +E_FA. (All Suite B and C3 runs use add_odd=False and are unaffected by esq.)
    BdFA, _ = ev(U, S, T, sqU, sqS, sqT, rU, rS, rT, esq)
    BeFA, _ = ev(U, T, S, sqU, sqT, sqS, rU, rT, rS, -esq)
    return BdFF, BeFF, BdFA, BeFA, nms


def make_s_grid(M_s, s_hi=1e8, n_geom=30):
    phi = np.linspace(1e-4, np.pi - 1e-4, M_s)
    g1 = (4.0 - (R0 * (1.0 - np.exp(1j * phi)) / (1.0 + np.exp(1j * phi))) ** 2).real
    g2 = 4.0 + np.geomspace(1e-6, s_hi, n_geom)
    return np.unique(np.concatenate([g1, g2]))


def solve_multich_strict(lam, sB=2.0, N1=8, N2=4, m_max=10, M_s=100, K_th=48,
                         has_pole=True, objective='max_gB2', add_odd=False,
                         tol=1e-9, s_grid_cache=None, return_solution=False):
    """Original sampled problem. Optionally save the primal vector for residual checks."""
    sg = make_s_grid(M_s) if s_grid_cache is None else s_grid_cache
    th = 2.0 * np.pi * np.arange(K_th) / K_th
    BdFF, BeFF, BdFA, BeFA, nms = build_multich_basis(sg, th, sB=sB, N1=N1, N2=N2, has_pole=has_pole, add_odd=add_odd)
    ms = np.arange(-m_max, m_max + 1)
    E = np.exp(-1j * ms[:, None] * th[None, :]) / K_th
    proj = lambda B: np.einsum('mk,bjk->mjb', E, B) / (4.0 * np.sqrt(sg)[None, :, None])
    PI, PA = proj(BdFA), proj(BeFA)
    Ps, Pa = 0.5 * proj(BdFF + BeFF), 0.5 * proj(BdFF - BeFF)

    sinc = 1.0 if lam == 0 else np.sin(np.pi * lam) / (np.pi * lam)
    idI = np.cos(np.pi * lam) + 1j * np.sign(ms) * np.sin(np.pi * lam)
    x = cp.Variable(BdFF.shape[0])
    cons = [x[0] >= 0] if has_pole else []
    for im, m in enumerate(ms):
        cons.append(cp.norm(cp.vstack([idI[im].real - sinc * PI[im].imag @ x,
                                       idI[im].imag + sinc * PI[im].real @ x]), 2, axis=0) <= 1.0)
        cons.append(PA[im].imag @ x >= 0)
        cons.append((Ps if m % 2 == 0 else Pa)[im].imag @ x >= 0)

    if objective == 'max_gB2':
        obj = cp.Maximize(sinc * x[0])
    else:
        vec = np.zeros(BdFF.shape[0])
        for i, nm in enumerate(nms):
            if nm == 'pole2': vec[i] = 1.0 / (sB - X0)
            elif nm in ('sq1', 'sq2', 'sq3'): vec[i] = np.sqrt(4.0 - X0)
            elif nm == 'c0': vec[i] = 1.0
        obj = cp.Minimize(sinc * (vec @ x)) if objective == 'min_TI' else cp.Maximize(sinc * (vec @ x))

    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    xv = x.value

    # Out-of-sample check: denser s-grid (threshold to 1e10) and higher |m| = m_max + 8
    s_os = np.unique(np.concatenate([4.0 + np.geomspace(1e-7, 1e-1, 40), np.linspace(4.1, 60.0, 60), np.geomspace(60.0, 1e10, 50)]))
    th_os = 2.0 * np.pi * np.arange(80) / 80
    B1o, B2o, B3o, B4o, _ = build_multich_basis(s_os, th_os, sB=sB, N1=N1, N2=N2, has_pole=has_pole, add_odd=add_odd)
    ms_os = np.arange(-(m_max + 8), m_max + 9)
    Eo = np.exp(-1j * ms_os[:, None] * th_os[None, :]) / 80
    FIo = sinc * np.einsum('mk,bjk,b->mj', Eo, B3o, xv) / (4.0 * np.sqrt(s_os)[None, :])
    FAo = np.einsum('mk,bjk,b->mj', Eo, B4o, xv) / (4.0 * np.sqrt(s_os)[None, :])
    Fso = 0.5 * np.einsum('mk,bjk,b->mj', Eo, B1o + B2o, xv) / (4.0 * np.sqrt(s_os)[None, :])
    Fao = 0.5 * np.einsum('mk,bjk,b->mj', Eo, B1o - B2o, xv) / (4.0 * np.sqrt(s_os)[None, :])
    ido = np.cos(np.pi * lam) + 1j * np.sign(ms_os) * np.sin(np.pi * lam)
    SIo = ido[:, None] + 1j * FIo
    viol_I = float(np.max(np.abs(SIo)) - 1.0)
    iw = np.unravel_index(np.argmax(np.abs(SIo)), SIo.shape)
    non2 = float(max(abs(xv[i]) for i, nm in enumerate(nms) if any(k in nm for k in ['r1', 'r3', 'sq1', 'sq3', 'odd'])))
    result = {
        'val': float(prob.value), 'status': prob.status,
        'os_viol_I': viol_I, 'os_worst_m': int(ms_os[iw[0]]), 'os_worst_s': float(s_os[iw[1]]),
        'os_min_ImA': float(np.min(FAo.imag)),
        'os_min_Ims': float(np.min(Fso[ms_os % 2 == 0].imag)),
        'os_min_Ima': float(np.min(Fao[ms_os % 2 == 1].imag)),
        'max_non_arg2_coeff': non2,
    }
    if return_solution:
        result['coefficients'] = dict(zip(nms, xv.tolist()))
        result['iterations'] = prob.solver_stats.num_iters
    return result


def solve_multich_finiteN(lam, N_r, sB=2.0, N1=8, N2=3, m_max=4, M_s=60, K_th=32,
                          has_pole=True, objective='max_gB2', add_odd=True, tol=1e-8):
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

    if objective == 'max_gB2':
        obj = cp.Maximize(y[0])
    else:
        vec = np.zeros(BdFF.shape[0])
        for i, nm in enumerate(nms):
            if nm in ('sq1', 'sq2', 'sq3'): vec[i] = np.sqrt(4.0 - X0)
            elif nm == 'c0': vec[i] = 1.0
        expr = (1.0 + Ce / Cd) * (vec @ y)
        obj = cp.Minimize(expr) if objective == 'min_TI' else cp.Maximize(expr)

    prob = cp.Problem(obj, cons)
    prob.solve(solver=cp.CLARABEL, tol_gap_abs=tol, tol_gap_rel=tol, tol_feas=tol)
    return {
        'val': float(prob.value) if prob.value is not None else None,
        'status': prob.status, 'C_d': float(Cd), 'C_e': float(Ce), 'C_A': float(CA),
    }


def main():
    t0 = time.time()
    results = {}

    # === SUITE A ===
    print("=== SUITE A: Single-channel rho-disk bootstrap vs Theorems 1 & 2 ===")
    conv_1ch = []
    for lam in [0.0, 0.25, 0.5, 0.75]:
        ge = exact_gB2(2.0, lam)
        for N_max, M_grid in [(10, 80), (20, 120), (40, 200), (80, 400), (120, 600), (160, 800)]:
            r = solve_1ch(lam, sB=2.0, N_max=N_max, M_grid=M_grid)
            r.update({'lam': lam, 'sB': 2.0, 'N_max': N_max, 'M_grid': M_grid, 'exact': ge, 'ratio': r['val'] / ge})
            conv_1ch.append(r)
            print(f"  [A1] lam={lam:4.2f} N={N_max:3d} M={M_grid:3d}: boot={r['val']:12.7f} ex={ge:12.7f} rat={r['ratio']:.8f} os_viol={r['os_viol']:+.2e} [{r['status']}]")
    results['A_conv_gB2'] = conv_1ch

    scan_1ch_gB2 = []
    for lam in [0.0, 0.25, 0.5, 0.75]:
        for sB in [0.5, 1.0, 2.0, 3.0, 3.5]:
            ge = exact_gB2(sB, lam)
            r = solve_1ch(lam, sB=sB, N_max=80, M_grid=400)
            r.update({'lam': lam, 'sB': sB, 'exact': ge, 'ratio': r['val'] / ge})
            scan_1ch_gB2.append(r)
    results['A_scan_gB2'] = scan_1ch_gB2
    print(f"  [A2] Completed {len(scan_1ch_gB2)} (lam, sB) scan points.")

    scan_1ch_T = []
    for lam in [0.0, 0.1, 0.25, 0.5, 0.75, 0.9]:
        t_lo = exact_T_inf(4.0 / 3.0, lam)
        t_hi = -exact_T_inf(4.0 / 3.0, 1.0 - lam)
        rmin = solve_1ch(lam, has_pole=False, objective='min_T', s_star=4.0 / 3.0, N_max=80, M_grid=400)
        rmax = solve_1ch(lam, has_pole=False, objective='max_T', s_star=4.0 / 3.0, N_max=80, M_grid=400)
        scan_1ch_T.append({
            'lam': lam, 's_star': 4.0 / 3.0,
            'boot_min': rmin['val'], 'exact_inf': t_lo, 'status_min': rmin['status'], 'os_viol_min': rmin['os_viol'],
            'boot_max': rmax['val'], 'exact_thresh': t_hi, 'status_max': rmax['status'], 'os_viol_max': rmax['os_viol'],
        })
        print(f"  [A3] lam={lam:4.2f}: min={rmin['val']:10.5f} (ex {t_lo:10.5f}) | max={rmax['val']:10.5f} (ex {t_hi:10.5f})")
    results['A_scan_polefree_T43'] = scan_1ch_T

    lhc_1d = []
    x_L = np.geomspace(1e-4, 1e4, 60)
    for lam in [0.0, 0.25, 0.5, 0.75]:
        ge = exact_gB2(2.0, lam)
        r = solve_1ch(lam, sB=2.0, N_max=30, M_grid=200, lhc_poles=x_L)
        r.update({'lam': lam, 'exact_no_LHC': ge, 'ratio': r['val'] / ge})
        lhc_1d.append(r)
        print(f"  [A4] 1D+LHC lam={lam:4.2f}: gB2={r['val']:10.4f} (no-LHC {ge:9.4f}, rat={r['ratio']:.3f}) [{r['status']}]")
    results['A_1D_LHC'] = lhc_1d

    # === SUITE B ===
    print("\n=== SUITE B: Parity-even regular multi-channel strict N->inf (2210.07272 eq. (1.12)) ===")
    scan_B = []
    for lam in [0.0, 0.05, 0.10, 0.12, 0.15, 0.20, 0.25, 0.35, 0.50, 0.75]:
        ge = exact_gB2(2.0, lam)
        r = solve_multich_strict(lam, sB=2.0, N1=8, N2=4, m_max=10, M_s=100, K_th=48)
        r.update({'lam': lam, 'exact_1404': ge, 'ratio': r['val'] / ge})
        scan_B.append(r)
        print(f"  [B1] lam={lam:4.2f}: gB2={r['val']:10.4f} (ex {ge:8.4f}, rat={r['ratio']:.5f}) violI={r['os_viol_I']:+.2e} ImA={r['os_min_ImA']:+.1e} non2={r['max_non_arg2_coeff']:.2e} [{r['status']}]")
    results['B_scan_gB2'] = scan_B

    conv_B = []
    for lam in [0.0, 0.25, 0.50, 0.75]:
        ge = exact_gB2(2.0, lam)
        for N1, N2, mm, Ms, Kth in [
            (6, 3, 6, 80, 32),
            (8, 4, 10, 100, 48),
            (10, 5, 12, 120, 64),
        ]:
            r = solve_multich_strict(lam, sB=2.0, N1=N1, N2=N2, m_max=mm, M_s=Ms, K_th=Kth)
            r.update({'lam': lam, 'N1': N1, 'N2': N2, 'm_max': mm, 'M_s': Ms, 'K_th': Kth, 'exact_1404': ge, 'ratio': r['val'] / ge})
            conv_B.append(r)
            print(f"  [B2] lam={lam:4.2f} ({N1},{N2},m={mm:2d},M={Ms:3d}): gB2={r['val']:10.4f} rat={r['ratio']:.5f} violI={r['os_viol_I']:+.2e} non2={r['max_non_arg2_coeff']:.2e} [{r['status']}]")
    results['B_conv_gB2'] = conv_B

    scan_B_T = []
    for lam in [0.0, 0.25, 0.50, 0.75]:
        t_lo = exact_T_inf(4.0 / 3.0, lam)
        t_hi = -exact_T_inf(4.0 / 3.0, 1.0 - lam)
        rmin = solve_multich_strict(lam, has_pole=False, objective='min_TI', N1=8, N2=4, m_max=10, M_s=100, K_th=48)
        rmax = solve_multich_strict(lam, has_pole=False, objective='max_TI', N1=8, N2=4, m_max=10, M_s=100, K_th=48)
        scan_B_T.append({
            'lam': lam,
            'boot_min': rmin['val'], 'exact_inf': t_lo, 'violI_min': rmin['os_viol_I'], 'non2_min': rmin['max_non_arg2_coeff'], 'status_min': rmin['status'],
            'boot_max': rmax['val'], 'exact_thresh': t_hi, 'violI_max': rmax['os_viol_I'], 'non2_max': rmax['max_non_arg2_coeff'], 'status_max': rmax['status'],
        })
        print(f"  [B3] pole-free lam={lam:4.2f}: min={rmin['val']:9.4f} (ex {t_lo:8.4f}, non2={rmin['max_non_arg2_coeff']:.1e}) | max={rmax['val']:9.4f} (ex {t_hi:8.4f}, non2={rmax['max_non_arg2_coeff']:.1e})")
    results['B_scan_polefree_T43'] = scan_B_T

    # === SUITE C ===
    print("\n=== SUITE C: Finite-N q-deformed crossing (2210.07272 eq. (1.10)) ===")
    scan_C_gB2 = []
    for lam in [0.0, 0.50]:
        ge = exact_gB2(2.0, lam)
        for N_r in [10, 20, 50, 100, 500]:
            r = solve_multich_finiteN(lam, N_r, sB=2.0, N1=8, N2=3, m_max=4, M_s=60, K_th=32, has_pole=True, add_odd=True)
            r.update({'lam': lam, 'N': N_r, 'exact_inf': ge, 'ratio': r['val'] / ge if r['val'] is not None else None})
            scan_C_gB2.append(r)
            print(f"  [C1] lam={lam:4.2f} N={N_r:3d} (Cd={r['C_d']:6.2f}): gB2={r['val']:10.4f} rat={r['ratio']:.5f} [{r['status']}]")
    results['C_finiteN_gB2'] = scan_C_gB2

    scan_C_T = []
    t_lo = exact_T_inf(4.0 / 3.0, 0.5)
    t_hi = -exact_T_inf(4.0 / 3.0, 0.5)
    for N_r in [10, 20, 50, 100, 500]:
        rmin = solve_multich_finiteN(0.5, N_r, N1=8, N2=3, m_max=4, M_s=60, K_th=32, has_pole=False, objective='min_TI', add_odd=True)
        rmax = solve_multich_finiteN(0.5, N_r, N1=8, N2=3, m_max=4, M_s=60, K_th=32, has_pole=False, objective='max_TI', add_odd=True)
        scan_C_T.append({
            'lam': 0.5, 'N': N_r, 'C_d': rmin['C_d'],
            'min_TI': rmin['val'], 'exact_inf': t_lo, 'status_min': rmin['status'],
            'max_TI': rmax['val'], 'exact_thresh': t_hi, 'status_max': rmax['status'],
        })
        print(f"  [C2] pole-free lam=0.50 N={N_r:3d}: [{rmin['val']:8.4f}, {rmax['val']:8.4f}] (inf: [{t_lo:.4f}, {t_hi:.4f}])")
    results['C_finiteN_polefree_lam05'] = scan_C_T

    # Check Theorem 4: lam=0.50, N=10, parity-even only (add_odd=False)
    r_th4 = solve_multich_finiteN(0.5, 10, sB=2.0, N1=8, N2=3, m_max=4, M_s=60, K_th=32, has_pole=True, add_odd=False)
    results['C_theorem4_check_N10_lam05_even'] = r_th4
    print(f"  [C3] Theorem 4 check (lam=0.5, N=10, parity-even): gB2={r_th4['val']:.5f} [{r_th4['status']}]")

    elapsed = time.time() - t0
    results['runtime_seconds'] = round(elapsed, 2)
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bootstrap_results.json')
    with open(out_path, 'w') as f:
        json.dump(results, f, indent=2)
    print(f"\nDone in {elapsed:.1f}s. Saved {out_path}")


if __name__ == '__main__':
    main()
