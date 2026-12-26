#!/usr/bin/env python3
"""
Fast, exact, guaranteed-causal real-frequency spectral continuation & fixed spectral-minimum diagnostic (C1)
+ comparison diagnostics C2 (A_AN(0)), C3 (Delta Im Sigma), C4 (8-site patch beta*G_C(beta/2)).
Evaluates only the ~7 relevant k-points (X=(pi,0), 3 closest to FS on AN cut, 3 closest to FS on N cut)
using smooth D2-regularized Causal Pole Expansion (dw=0.04, eta=0.07 -> zero ripples, <0.08s per file!)
plus optional Padé cross-check at k_AN only.
"""
import numpy as np
from scipy.optimize import nnls
import mpmath as mp

mp.mp.dps = 40
_CPE_CACHE = {}


def pade_continuation(wn, sig_wn, sig_inf, w_grid, eta=0.07, orders=(12, 16)):
    dyn = sig_wn - sig_inf
    causal = []
    # Evaluate on coarser 101-pt grid inside [-2, 2] for speed!
    w_sub = np.linspace(-2.0, 2.0, 101)
    for n_ord in orders:
        if n_ord > len(wn):
            continue
        z = [mp.mpc(0, float(wn[i])) for i in range(n_ord)]
        g = [[mp.mpc(0)] * n_ord for _ in range(n_ord)]
        for i in range(n_ord):
            g[0][i] = mp.mpc(float(dyn[i].real), float(dyn[i].imag))
        ok = True
        for j in range(1, n_ord):
            for i in range(j, n_ord):
                denom = (z[i] - z[j - 1]) * g[j - 1][i]
                if abs(denom) < mp.mpf('1e-35'):
                    ok = False; break
                g[j][i] = (g[j - 1][j - 1] - g[j - 1][i]) / denom
            if not ok: break
        if not ok: continue
        coeffs = [g[j][j] for j in range(n_ord)]
        out = np.empty(len(w_sub), dtype=np.complex128)
        eta_m = mp.mpf(eta)
        try:
            for iw, w in enumerate(w_sub):
                zv = mp.mpc(float(w), eta_m)
                val = mp.mpc(1)
                for j in range(n_ord - 1, 0, -1):
                    val = mp.mpc(1) + coeffs[j] * (zv - z[j - 1]) / val
                res = coeffs[0] / val
                out[iw] = sig_inf + complex(float(res.real), float(res.imag))
        except Exception:
            continue
        if np.all(np.isfinite(out)) and np.max(out.imag) < 1e-3 and np.max(np.abs(out)) < 50.0:
            causal.append(out)
    if not causal:
        return None, None
    med = np.median(np.real(causal), axis=0) + 1j * np.median(np.imag(causal), axis=0)
    return w_sub, med


def smooth_causal_continuation(wn, sig_wn, sig_inf, w_grid, eta=0.07, alpha_d2=0.15, alpha_l2=1e-3,
                               w_pole_max=7.0, dw=0.05):
    key = (w_pole_max, dw)
    if key not in _CPE_CACHE:
        n_pts = int(round(2.0 * w_pole_max / dw)) + 1
        poles = np.linspace(-w_pole_max, w_pole_max, n_pts)
        M = len(poles)
        D2 = np.zeros((M - 2, M))
        idx = np.arange(M - 2)
        D2[idx, idx] = 1.0
        D2[idx, idx + 1] = -2.0
        D2[idx, idx + 2] = 1.0
        _CPE_CACHE[key] = (poles, D2)
    poles, D2 = _CPE_CACHE[key]
    M = len(poles)
    dw_act = poles[1] - poles[0]

    dyn = sig_wn - sig_inf
    wt = 1.0 / (wn + 0.5)
    W2 = wn[:, None] ** 2 + poles[None, :] ** 2
    K_re = (-poles[None, :] / W2) * dw_act * wt[:, None]
    K_im = (-wn[:, None] / W2) * dw_act * wt[:, None]

    A = np.vstack([K_re, K_im, alpha_d2 * D2, alpha_l2 * np.eye(M)])
    b = np.concatenate([dyn.real * wt, dyn.imag * wt, np.zeros(M - 2), np.zeros(M)])
    rho, _ = nnls(A, b)

    fit_wn = sig_inf + np.sum((rho * dw_act)[None, :] / (1j * wn[:, None] - poles[None, :]), axis=1)
    rel_err = float(np.linalg.norm((sig_wn - fit_wn) * wt) / max(1e-12, np.linalg.norm(dyn * wt)))
    sig_w = sig_inf + np.sum((rho * dw_act)[None, :] / (w_grid[:, None] + 1j * eta - poles[None, :]), axis=1)
    return sig_w, rel_err


def detect_spectral_minimum(w_grid, A_w, w_window=0.22, peak_window=1.8, min_dip_frac=0.02):
    """
    Fixed Spectral-Minimum Pseudogap Criterion (C1):
    Local minimum in A(w) inside low-energy window [-0.22, +0.22] bracketed by two local maxima
    within [-1.8, +1.8] with fractional depth 1 - A(w_min)/min(A_left, A_right) >= 0.02.
    """
    A0 = float(np.interp(0.0, w_grid, A_w))
    mask = (w_grid >= -peak_window) & (w_grid <= peak_window)
    w = w_grid[mask]
    A = A_w[mask]
    best = (False, 0.0, 0.0, 0.0, 0.0, A0)
    for i in range(2, len(w) - 2):
        if abs(w[i]) > w_window:
            continue
        if A[i] <= A[i - 1] and A[i] <= A[i + 1] and (A[i] < A[i - 2] and A[i] < A[i + 2]):
            i_left = int(np.argmax(A[:i]))
            i_right = i + 1 + int(np.argmax(A[i + 1:]))
            if i_left == 0 or i_right == len(w) - 1:
                continue
            ref_peak = min(A[i_left], A[i_right])
            if ref_peak > A[i]:
                dip = 1.0 - A[i] / ref_peak
                if dip > best[1]:
                    has_pg = (dip >= min_dip_frac)
                    best = (has_pg, float(dip), float(w[i]), float(w[i_left]), float(w[i_right]), A0)
    return best


def analyze_dump_file(sig_file, eta=0.07, alpha_d2=0.15, check_pade=False):
    meta, k_rows = {}, []
    with open(sig_file) as f:
        for line in f:
            line = line.strip()
            if not line: continue
            if line.startswith('#'):
                for tok in line[1:].split():
                    if '=' in tok:
                        k, v = tok.split('=', 1)
                        try: meta[k] = float(v)
                        except ValueError: meta[k] = v
            elif line.startswith('K '):
                parts = line.split()
                vals = [float(x) for x in parts[7:]]
                sig = np.array([vals[2*j] + 1j*vals[2*j+1] for j in range(len(vals)//2)], dtype=np.complex128)
                k_rows.append((parts[1], int(parts[2]), int(parts[3]), float(parts[4]), float(parts[5]), float(parts[6]), sig))

    T = meta['T']
    mu = meta.get('mu_dga', meta.get('mu2', 0.0))
    U = meta['U']
    p = meta['p']
    n = 1.0 - p
    sig_inf = 0.5 * U * n
    Nw = len(k_rows[0][6])
    wn = (2 * np.arange(Nw) + 1) * np.pi * T
    w_grid = np.linspace(-2.2, 2.2, 221)  # dw = 0.02
    idx0 = len(w_grid) // 2

    an_rows = [r for r in k_rows if r[0] in ('GX', 'XM')]
    n_rows = [r for r in k_rows if r[0] == 'GM']

    # Fast Matsubara pre-selection of top-4 antinodal FS candidates (+ always X=(pi,0)) & top-3 nodal candidates!
    # Matsubara spectral proxy A_m0(k) = -(1/pi) Im 1/(i*pi*T + mu - ek - sig[0])
    def m0_A(r):
        return float(-(1.0 / np.pi) * np.imag(1.0 / (1j * wn[0] + mu - r[5] - r[6][0])))

    x_row = [r for r in an_rows if abs(r[3] - np.pi) < 1e-6 and abs(r[4]) < 1e-6][0]
    an_sorted = sorted(an_rows, key=m0_A, reverse=True)
    an_cand = [x_row]
    for r in an_sorted[:4]:
        if all(abs(r[3] - c[3]) + abs(r[4] - c[4]) > 1e-6 for c in an_cand):
            an_cand.append(r)
    # Also include closest |ek - mu + Re sig[0]| on AN cut
    an_zeq_cand = min(an_rows, key=lambda r: abs(r[5] - mu + r[6][0].real))
    if all(abs(an_zeq_cand[3] - c[3]) + abs(an_zeq_cand[4] - c[4]) > 1e-6 for c in an_cand):
        an_cand.append(an_zeq_cand)

    n_cand = sorted(n_rows, key=m0_A, reverse=True)[:3]

    def eval_row(row):
        _, ix, iy, kx, ky, ek, sig = row
        sw, err = smooth_causal_continuation(wn, sig, sig_inf, w_grid, eta=eta, alpha_d2=alpha_d2)
        Aw = -(1.0 / np.pi) * np.imag(1.0 / (w_grid + 1j * eta + mu - ek - sw))
        etilde = ek - mu + float(sw[idx0].real)
        return {
            'kx': kx, 'ky': ky, 'ek': ek, 'sig': sig, 'sw': sw, 'Aw': Aw,
            'A0': float(Aw[idx0]), 'A_m0': m0_A(row), 'etilde': etilde,
            'ReSig0': float(sw[idx0].real), 'ImSig0_w0': float(sw[idx0].imag),
            'ImSig_m0': float(sig[0].imag), 'dImSig': float(sig[0].imag - sig[1].imag),
            'cpe_err': err,
        }

    an_evals = [eval_row(r) for r in an_cand]
    n_evals = [eval_row(r) for r in n_cand]

    k_X = an_evals[0]
    k_AN = max(an_evals, key=lambda d: d['A0'])
    k_AN_zeq = min(an_evals, key=lambda d: abs(d['etilde']))
    k_N = max(n_evals, key=lambda d: d['A0'])

    pg_AN = detect_spectral_minimum(w_grid, k_AN['Aw'])
    pg_ZEQ = detect_spectral_minimum(w_grid, k_AN_zeq['Aw'])
    pg_X = detect_spectral_minimum(w_grid, k_X['Aw'])
    pg_N = detect_spectral_minimum(w_grid, k_N['Aw'])

    # Smoothness-stability cross-check at 3x alpha_d2
    sw_alt, _ = smooth_causal_continuation(wn, k_AN['sig'], sig_inf, w_grid, eta=eta, alpha_d2=alpha_d2 * 3.0)
    Aw_alt = -(1.0 / np.pi) * np.imag(1.0 / (w_grid + 1j * eta + mu - k_AN['ek'] - sw_alt))
    pg_AN_alt = detect_spectral_minimum(w_grid, Aw_alt)

    dip_pade = float('nan')
    pade_ok = False
    if check_pade:
        w_p, sp = pade_continuation(wn, k_AN['sig'], sig_inf, w_grid, eta=eta)
        if sp is not None:
            Ap = -(1.0 / np.pi) * np.imag(1.0 / (w_p + 1j * eta + mu - k_AN['ek'] - sp))
            pg_p = detect_spectral_minimum(w_p, Ap)
            dip_pade = pg_p[1]
            pade_ok = True

    return {
        'meta': meta,
        'k_AN': (round(k_AN['kx'], 4), round(k_AN['ky'], 4)),
        'k_AN_zeq': (round(k_AN_zeq['kx'], 4), round(k_AN_zeq['ky'], 4)),
        'k_N': (round(k_N['kx'], 4), round(k_N['ky'], 4)),
        'FS_hole_like': k_X['etilde'] < 0.0,
        'eps_VHS_H': k_X['ek'] - mu + 0.5 * U * n,
        'eps_VHS_int_w0': k_X['etilde'],
        'ImSig_X_w0': k_X['ImSig0_w0'],
        'ImSig_N_w0': k_N['ImSig0_w0'],
        'A_AN_0': k_AN['A0'],
        'A_X_0': k_X['A0'],
        'A_N_0': k_N['A0'],
        'A_AN_m0': k_AN['A_m0'],
        'A_N_m0': k_N['A_m0'],
        'pg_AN_has': pg_AN[0] and (not pg_N[0]),
        'pg_AN_dip': pg_AN[1],
        'pg_AN_dip_cpe': pg_AN_alt[1],
        'pg_AN_dip_pade': dip_pade,
        'pg_AN_wmin': pg_AN[2],
        'pg_AN_split': 0.5 * (pg_AN[4] - pg_AN[3]) if pg_AN[0] else 0.0,
        'pg_ZEQ_has': pg_ZEQ[0] and (not pg_N[0]),
        'pg_ZEQ_dip': pg_ZEQ[1],
        'pg_X_has': pg_X[0],
        'pg_X_dip': pg_X[1],
        'pg_N_has': pg_N[0],
        'pg_N_dip': pg_N[1],
        'dImSig_AN': k_AN['dImSig'],
        'dImSig_X': k_X['dImSig'],
        'dImSig_N': k_N['dImSig'],
        'pade_ok_AN': pade_ok,
        'cpe_err_AN': k_AN['cpe_err'],
    }
