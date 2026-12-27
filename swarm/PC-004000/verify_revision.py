#!/usr/bin/env python3
"""Independent numerical checks on the supplied PC-004000 data.

This file does not import any of the simulation or optimization routines.
It replays all saved subdivisions (abstract two-branch Gaussian state,
fixed-E0 strong-field calibration, field-scaled E <= E0 EN, field-scaled
CHSH, and Round-1 historical comparisons) with an alternative oscillator
construction and universal parity envelope, checks the high-squeezing
bounds in 60-digit Decimal arithmetic, and recomputes attained observables.
See bounds.md for the mathematical inequalities.
"""
from decimal import Decimal as Dec, localcontext
import json
from math import (asinh, ceil, cos, exp, expm1, hypot, log, log2, log1p, pi,
                  sin, sinh, sqrt, tan, tanh)
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

DATA = Path(__file__).resolve().parent / 'data'
LN2 = log(2)
OMEGA = 0.057
IP_AU = 0.5
A0_M = 5.29177210543e-11
LAM_800_M = 800e-9


def read(name):
    return json.loads((DATA / (name + '.json')).read_text())


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def close(got, expected, tol=1e-10, absolute=1e-13):
    if not abs(got - expected) <= absolute + tol * abs(expected):
        raise ArithmeticError(f"{got} differs from {expected}")


def x_from_sinh(u):
    if u <= 0:
        return 1.0
    t = hypot(1.0, u) + u
    return 1.0 / (t * t)


def analytic_interval(loss):
    """Sec. 2 of bounds.md, directly in unscaled coordinates."""
    with localcontext() as ctx:
        ctx.prec = 60
        ell = Dec(str(loss))
        eta = 1 - ell
        s = Dec('-10.4').exp()
        b = Dec('0.6') * s
        X, P = eta * s * s + ell, eta / (s * s) + ell
        a = (2 * eta).sqrt() * b
        v = a / (P * s * s)
        h = 2 * b * b / (s * s) - P * v * v
        k = (-h).exp()
        L = a + v
        low = (1 + k * k - (-2 * L * L / X).exp()).ln() / (2 * Dec(2).ln())
        high = (1 + k - (-L * L / (X - 1 / P)).exp()).ln() / Dec(2).ln()
        return float(low), float(high)


def shift(x, b, ell):
    # x = exp(-2r) in [0, 1]. L / sqrt(A) is finite even at x = 0.
    eta = 1 - ell
    return sqrt(2 * eta / (eta * x + ell)) * b * (2 - ell + ell * x) / (eta + ell * x)


def oscillator_interval(nu, w, h, levels=None):
    """Independent compression by a triangular Gram factor."""
    t = (nu - 1) / (nu + 1)
    n = (nu - 1) / 2
    a = w * sqrt(nu / 2)
    k = exp(-h)
    dy = min(4.0, 0.94 / n) if n else 4.0
    log_g = -log(1 - n * dy) + a * a * dy / (1 - n * dy)
    m = levels or max(5, ceil((log_g + 53) / log1p(dy)))
    p_tail = exp(log_g - m * log1p(dy))
    err = 2 * sqrt(p_tail) + k * t**m
    u = (1 - t) * a
    i = np.arange(m)
    c = np.zeros((m, m))
    c[i, i] = sqrt((1 - t) * exp(-a * u)) * t**(0.5 * i)
    for j in range(1, m):
        c[i[j:], i[:-j]] = c[i[j:] - 1, i[:-j]] * (u / j) * np.sqrt(i[j:])
    F = c @ c.T
    diag = (1 - t) * k * (-t)**i
    lower, upper = 1.0, err
    for sign in (1, -1):
        op = F.copy()
        op[i, i] += sign * diag
        ev, U = eigh(op, driver="evd", check_finite=False)
        V = U[:, ev < 0]
        if V.shape[1]:
            scale = 1 + np.linalg.norm(V.T @ V - np.eye(V.shape[1]))
            lower += max(0.0, -float(np.sum((op @ V) * V)) / scale)
        rem = np.linalg.norm(op - (U * ev) @ U.T)
        upper += 0.5 * (float(np.sum(np.abs(ev) * np.sum(U * U, axis=0))) + sqrt(m) * rem)
    require(upper + 1e-11 >= lower, 'inconsistent sign and reconstruction tests')
    return log2(lower), log2(upper)


def en_corners(ell, x0, x1, b0, b1, levels=None):
    eta = 1 - ell
    nu = sqrt((eta * x1 + ell) * (eta / x1 + ell))
    w = shift(x0, b1, ell)
    h = 2 * ell * b0 * b0 / (eta + ell * x1)
    return oscillator_interval(max(1.0, nu), w, h, levels)


def bisect(f, a, b, steps=50):
    """Return a narrow bracket for a function positive to the left."""
    for _ in range(steps):
        u = (a + b) / 2
        if f(u) > 0:
            a = u
        else:
            b = u
    return a, b


def parity_envelope(ell, r0, r1, b0, b1):
    """Universal outer parity envelope valid for all d >= 0 (bounds.md Sec. 5)."""
    eta = 1 - ell
    nu2 = (ell + eta * exp(2 * r0)) * (ell + eta * exp(-2 * r0))
    nu = sqrt(nu2)
    d2 = 2 * eta * b1 * b1 / (ell + eta * exp(-2 * r1))
    q2 = 2 * eta * b1 * b1 * exp(2 * r1) / (eta + ell * exp(-2 * r1))
    h = 2 * ell * b0 * b0 / (eta + ell * exp(-2 * r0))
    k = exp(-h)
    k2 = k * k
    z = 0.5 * (-expm1(-4 * d2))
    if d2 <= 0.75:
        w = min(d2, 0.5)
        z = min(z, 2 * w * exp(-2 * w))
    ub_cyl = (sqrt(8 * k2 + 2) if k >= 0.5 else (1 + 2 * k)) / nu
    ub_iso = 2 * sqrt(k2 + max(k2, z)) / nu
    if q2 == 0:
        return min(ub_cyl, 2 * sqrt(k2 + z) / nu)

    def mp(R):
        if (R - 1) * 2 * q2 <= 1:
            return k2
        lo, hi = bisect(lambda x: (R - 1) * (2 * q2 * sin(x) / x - 0.5 * (1 - cos(x))) - 1,
                        0.0, pi)
        return k2 * exp(-lo * lo / (8 * q2)) * (1 + (R - 1) * sin(0.5 * hi)**2)

    angle, _ = bisect(lambda u: 2 * q2 * tan(pi / 4 - u) - u, 0.0, pi / 4, 65)
    R = max(1.0, 1 / tan(angle))
    if z * R > mp(R) and z < k2:
        R, _ = bisect(lambda weight: mp(weight) - z * weight, 1.0, R, 42)
    ub_ell = 2 * sqrt(max(z * R, mp(R)) * (1 + 1 / R) / nu2)
    return min(ub_cyl, ub_iso, ub_ell)


def check_abstract_cover(kind, ell, b_max, cert, *, r_max=None, goal=None):
    """Decode and verify a 2D (squeezing, b) binary tree."""
    if kind == 'CHSH' and ell == 0.5:
        require(cert['tree'] == 'extension' and cert['max_upper'] == 2.0,
                '50% row must invoke the symmetric extension')
        return 2.0, 0
    if goal is None:
        goal = {'EN': 0.1, 'CHSH': 2.05}[kind]
    a, z = cert['domain']
    largest = 0.0
    if r_max is not None:
        close(a, exp(-2 * r_max) if kind == 'EN' else 0.0)
        close(z, 1.0 if kind == 'EN' else r_max)
        require(cert['tail_upper'] is None, 'unexpected tail')
    elif kind == 'EN':
        require(a == 0 and z == 1, 'missing part of squeezing range')
    else:
        require(a == 0 and z > 0, 'missing parameter domain')
        largest = sqrt(10 / (1 + 4 * ell * (1 - ell) * sinh(z)**2))
        close(largest, cert['tail_upper'])
    stack, count = [(a, z, 0.0, b_max)], 0
    for op in cert['tree']:
        x0, x1, b0, b1 = stack.pop()
        if op == 'g':
            m = (b0 + b1) / 2
            stack.extend([(x0, x1, m, b1), (x0, x1, b0, m)])
        elif op == 'r':
            m = (x0 + x1) / 2
            stack.extend([(m, x1, b0, b1), (x0, m, b0, b1)])
        else:
            require(op == '.', 'unknown tree instruction')
            count += 1
            if kind == 'EN':
                _, hi = en_corners(ell, x0, x1, b0, b1)
            else:
                hi = parity_envelope(ell, x0, x1, b0, b1)
            largest = max(largest, hi)
    require(not stack and count == cert['leaves'], 'incomplete subdivisions')
    require(largest + 1e-8 < goal, f'{kind} upper bound {largest} at loss {ell}')
    return largest, count


def eval_parity_pair(ell, b, r, p, parity_beta_im):
    x, eta = exp(-2 * r), 1 - ell
    A, B = eta * x + ell, eta / x + ell
    p0 = sqrt(2) * parity_beta_im
    close(p0, p * sqrt(B))
    v = sqrt(2 * eta) * b / (B * x)
    h = 2 * ell * b * b / (eta + ell * x)
    return 2 * exp(-h - p0 * p0 / B) * (abs(cos(2 * v * p0)) + abs(sin(2 * v * p0))) / sqrt(A * B)


def check_abstract_thresholds(data, covers):
    phase = data["feasibility_phase_map"]
    abs_covers = covers["abstract"]
    require(len(abs_covers) == len(phase) == 7, 'missing abstract rows')
    total = 0
    for cover, row, ell in zip(abs_covers, phase, [1e-4, 0.001, 0.01, 0.05, 0.1, 0.3, 0.5]):
        require(ell == row['loss'] == cover['loss'], 'loss mismatch')
        for kind in ('EN', 'CHSH'):
            th = row[kind]
            if kind == 'CHSH' and ell == 0.5:
                require(th['b_upper'] is None, 'spurious 50% CHSH point')
                check_abstract_cover(kind, ell, 0.0, cover[kind])
                print('  [abstract] 50% CHSH  <= 2 by symmetric extension')
                continue
            close(th['b_lower'] / th['b_upper'], 0.998)
            pt = th['working_point']
            b, r = th['b_upper'], pt['r']
            close(b, pt['beta_lab'])
            x, eta = exp(-2 * r), 1 - ell
            close(pt['delta_sq'], b * exp(r))
            close(pt['nu'], sqrt((ell + eta * x) * (ell + eta / x)))
            if kind == 'EN':
                val, hi_pt = en_corners(ell, x, x, b, b)
                require(hi_pt - val < 1e-8 and val > 0.1 + 1e-8, 'abstract EN target')
            else:
                x0, p, x1, pm = pt['scaled_settings']
                require(x0 == x1 == 0 and p == -pm, 'parity pair')
                val = eval_parity_pair(ell, b, r, p, pt['parity_beta_im'])
                require(val > 2.05 + 1e-8, 'abstract CHSH target')
            close(val, pt['achieved'], absolute=5e-10)
            hi, leaves = check_abstract_cover(kind, ell, th['b_lower'], cover[kind])
            close(hi, th['exclusion_max'], absolute=5e-9)
            total += leaves
            print(f'  [abstract] {ell:7.4g} {kind:<5s} upper at/below b- {hi:.10f}, '
                  f'value at b+ {pt["achieved"]:.10f}, {leaves} boxes')
        b_coh = row['b_min_EN01_coherent']
        close(en_corners(ell, 1.0, 1.0, b_coh, b_coh)[0], 0.10)
    print(f'Replayed {total} abstract boxes and all 13 working points.')


def check_strong_field(data, covers):
    """Independently replay all fixed-E0 and field-scaled certificates."""
    d0 = data['disp_coeff_ncyc10']
    E0 = data['E0_calibration_au']
    close(d0, 47.32157648159591)
    close(E0, 0.053)
    fe_rows = data['strong_field_fixed_E0']
    fe_certs = covers['fixed_E0']
    sc_rows = data['strong_field_scaled_CHSH']
    sc_certs = covers['scaled_CHSH']
    require(len(fe_rows) == len(fe_certs) == len(sc_rows) == len(sc_certs) == 7,
            'missing strong-field rows')

    # Check unconstrained field mismatch diagnostic and superseded 1%/5% checks.
    diag = data['unconstrained_field_diagnostic']
    sup = {r['loss']: r for r in diag['superseded_CHSH_checks']}
    for ell in (0.01, 0.05):
        r_old = sup[ell]['r_superseded']
        g_old = sup[ell]['g_superseded_au']
        E_imp = 2 * g_old * sinh(r_old)
        close(E_imp, sup[ell]['E_implied_au'])
        require(sup[ell]['CHSH_field_scaled'] < 2.0, 'field-scaled superseded CHSH must be < 2')
        # Recompute optimal symmetric-pair value at scaled b and verify it is close to reported.
        b_sc = d0 * g_old * (E_imp / E0)
        eta, x = 1 - ell, exp(-2 * r_old)
        nu = sqrt((ell + eta * x) * (ell + eta / x))
        q2 = 2 * eta * b_sc * b_sc / (x * (eta + ell * x))
        h = 2 * ell * b_sc * b_sc / (eta + ell * x)
        angle, _ = bisect(lambda u: 2 * q2 * tan(pi / 4 - u) - u, 0.0, pi / 4, 65)
        bell = 2 * exp(-h - angle * angle / (4 * q2)) * (cos(angle) + sin(angle)) / nu
        close(bell, sup[ell]['CHSH_field_scaled'], absolute=1e-7)

    # 1. Fixed E = E0 and field-scaled E <= E0 EN covers + fixed E = E0 CHSH covers.
    n_fe_en = n_sc_en = n_fe_ch = 0
    for row, cert, ell in zip(fe_rows, fe_certs, [1e-4, 0.001, 0.01, 0.05, 0.1, 0.3, 0.5]):
        require(ell == row['loss'] == cert['loss'], 'fixed-E0 loss mismatch')
        # EN working point
        en_th = row['EN']
        close(en_th['g_lower_au'] / en_th['g_upper_au'], 0.998)
        wp = en_th['working_point']
        g = en_th['g_upper_au']
        r = asinh(E0 / (2 * g))
        close(r, wp['r'])
        close(2 * g * sinh(r), E0)
        close(sinh(r)**2, wp['n_bar'])
        for side in ('lower', 'upper'):
            gs = en_th['g_' + side + '_au']
            vol = 2 * pi * OMEGA * (A0_M / LAM_800_M)**3 / gs**2
            close(vol, en_th['V_at_' + side + '_g'], absolute=1e-20)
        x = x_from_sinh(E0 / (2 * g))
        val, hi_pt = en_corners(ell, x, x, d0 * g, d0 * g)
        require(hi_pt - val < 1e-8 and val > 0.1 + 1e-8, 'fixed-E0 EN target')
        close(val, wp['achieved'], absolute=5e-10)

        # Replay 1D fixed-E0 EN cover on (0, g_lower]
        c1 = cert['EN_fixed_E0']
        stack, cnt, mx = [(0.0, en_th['g_lower_au'])], 0, 0.0
        for op in c1['tree']:
            g0, g1 = stack.pop()
            if op == 'g':
                gm = 0.5 * (g0 + g1)
                stack.extend([(gm, g1), (g0, gm)])
            else:
                require(op == '.', 'fixed-E0 EN tree op')
                cnt += 1
                x0 = 0.0 if g0 == 0.0 else x_from_sinh(E0 / (2 * g0))
                x1 = x_from_sinh(E0 / (2 * g1))
                _, hi = en_corners(ell, x0, x1, d0 * g0, d0 * g1)
                mx = max(mx, hi)
        require(not stack and cnt == c1['leaves'] and mx + 1e-8 < 0.1, 'fixed-E0 EN cover')
        close(mx, en_th['exclusion_max_fixed_E0'], absolute=5e-9)
        n_fe_en += cnt

        # Replay 2D scaled (E <= E0) EN cover on [0, 1] x [0, g_lower]
        c2 = cert['EN_scaled_E_le_E0']
        stack, cnt, mx = [(0.0, 1.0, 0.0, en_th['g_lower_au'])], 0, 0.0
        for op in c2['tree']:
            u0, u1, g0, g1 = stack.pop()
            if op == 'u':
                um = 0.5 * (u0 + u1)
                stack.extend([(um, u1, g0, g1), (u0, um, g0, g1)])
            elif op == 'g':
                gm = 0.5 * (g0 + g1)
                stack.extend([(u0, u1, gm, g1), (u0, u1, g0, gm)])
            else:
                require(op == '.', 'scaled EN tree op')
                cnt += 1
                x1 = x_from_sinh(u0 * E0 / (2 * g1)) if g1 > 0 else 0.0
                if g0 == 0.0 and u1 > 0.0:
                    x0 = 0.0
                elif u1 == 0.0:
                    x0 = 1.0
                else:
                    x0 = x_from_sinh(u1 * E0 / (2 * g0))
                _, hi = en_corners(ell, x0, x1, d0 * u0 * g0, d0 * u1 * g1)
                mx = max(mx, hi)
        require(not stack and cnt == c2['leaves'] and mx + 1e-8 < 0.1, 'scaled EN cover')
        close(mx, en_th['exclusion_max_scaled_E_le_E0'], absolute=5e-9)
        n_sc_en += cnt

        # Fixed-E0 CHSH
        ch_th = row['CHSH']
        cc = cert['CHSH_fixed_E0']
        g_lo_tail, g_hi_dom = cc['domain']
        r_cut = cc['r_cut']
        close(g_lo_tail, E0 / (2 * sinh(r_cut)))
        small_ub = sqrt(10 / (1 + 4 * ell * (1 - ell) * sinh(r_cut)**2))
        close(small_ub, cc['small_tail_ub'])
        if ch_th['g_upper_au'] is not None:
            goal = 2.05
            close(ch_th['g_lower_au'] / ch_th['g_upper_au'], 0.998)
            close(g_hi_dom, ch_th['g_lower_au'])
            wp = ch_th['working_point']
            g = ch_th['g_upper_au']
            r = asinh(E0 / (2 * g))
            close(r, wp['r'])
            x0, p, x1, pm = wp['scaled_settings']
            require(x0 == x1 == 0 and p == -pm, 'fixed-E0 CHSH pair')
            val = eval_parity_pair(ell, d0 * g, r, p, wp['parity_beta_im'])
            require(val > 2.05 + 1e-8, 'fixed-E0 CHSH target')
            close(val, wp['achieved'], absolute=5e-10)
            mx = small_ub
        else:
            goal = ch_th['certified_ceiling']
            require(goal < 2.0, 'fixed-E0 CHSH ceiling must be < 2')
            # Large-g analytic tail check: h >= 2*ell*(d0*g_hi)^2 => 1 + 2*k < goal
            k_tail = exp(-2 * ell * (d0 * g_hi_dom)**2)
            require(k_tail < 0.5, 'large-g tail k < 0.5')
            large_ub = 1.0 + 2.0 * k_tail
            close(large_ub, cc['large_tail_ub'])
            mx = max(small_ub, large_ub)
        if cc['tree']:
            stack, cnt = [(g_lo_tail, g_hi_dom)], 0
            for op in cc['tree']:
                g0, g1 = stack.pop()
                if op == 'g':
                    gm = 0.5 * (g0 + g1)
                    stack.extend([(gm, g1), (g0, gm)])
                else:
                    require(op == '.', 'fixed-E0 CHSH tree op')
                    cnt += 1
                    r0, r1 = asinh(E0 / (2 * g1)), asinh(E0 / (2 * g0))
                    hi = parity_envelope(ell, r0, r1, d0 * g0, d0 * g1)
                    mx = max(mx, hi)
            require(not stack and cnt == cc['leaves'], 'fixed-E0 CHSH cover incomplete')
            n_fe_ch += cnt
        else:
            require(g_lo_tail >= g_hi_dom and cc['leaves'] == 0, 'empty middle domain must overlap')
        require(mx + 1e-8 < goal, f'fixed-E0 CHSH bound {mx} at loss {ell}')

    # 2. Field-scaled CHSH 2D covers on [0, r_cut] x [0, g_lower]
    n_sc_ch = 0
    for row, cert, ell in zip(sc_rows, sc_certs, [1e-4, 0.001, 0.01, 0.05, 0.1, 0.3, 0.5]):
        require(ell == row['loss'] == cert['loss'], 'scaled CHSH loss mismatch')
        ch_th = row['CHSH']
        cc = cert['CHSH_scaled']
        if ell == 0.5:
            require(ch_th['g_upper_au'] is None and cc['tree'] == 'extension', '50% scaled CHSH')
            continue
        close(ch_th['g_lower_au'] / ch_th['g_upper_au'], 0.998)
        wp = ch_th['working_point']
        g, r = ch_th['g_upper_au'], wp['r']
        E_up = 2 * g * sinh(r)
        b_up = (2 * d0 / E0) * g * g * sinh(r)
        close(E_up, wp['E_au'])
        close(b_up, wp['beta_lab'])
        close(OMEGA * sqrt(2 * IP_AU) / E_up, wp['keldysh_gamma'])
        x0, p, x1, pm = wp['scaled_settings']
        require(x0 == x1 == 0 and p == -pm, 'scaled CHSH pair')
        val = eval_parity_pair(ell, b_up, r, p, wp['parity_beta_im'])
        require(val > 2.05 + 1e-8, 'scaled CHSH target')
        close(val, wp['achieved'], absolute=5e-10)
        (r_lo_d, r_cut), (g_lo_d, g_hi_d) = cc['domain']
        require(r_lo_d == 0 and g_lo_d == 0, 'scaled CHSH domain origin')
        close(g_hi_d, ch_th['g_lower_au'])
        mx = sqrt(10 / (1 + 4 * ell * (1 - ell) * sinh(r_cut)**2))
        close(mx, cc['tail_upper'])
        stack, cnt = [(0.0, r_cut, 0.0, g_hi_d)], 0
        for op in cc['tree']:
            r0, r1, g0, g1 = stack.pop()
            if op == 'g':
                gm = 0.5 * (g0 + g1)
                stack.extend([(r0, r1, gm, g1), (r0, r1, g0, gm)])
            elif op == 'r':
                rm = 0.5 * (r0 + r1)
                stack.extend([(rm, r1, g0, g1), (r0, rm, g0, g1)])
            else:
                require(op == '.', 'scaled CHSH tree op')
                cnt += 1
                b0 = (2 * d0 / E0) * g0 * g0 * sinh(r0)
                b1 = (2 * d0 / E0) * g1 * g1 * sinh(r1)
                hi = parity_envelope(ell, r0, r1, b0, b1)
                mx = max(mx, hi)
        require(not stack and cnt == cc['leaves'] and mx + 1e-8 < 2.05, 'scaled CHSH cover')
        close(mx, ch_th['exclusion_max'], absolute=5e-9)
        n_sc_ch += cnt

    # Verify uncapped EN witness at g = 1e-6 reaches E_N > 0.10 at E >> E0.
    wit = data['strong_field_scaled_EN_uncapped_witness']
    require(wit['E_over_E0'] > 100 and wit['E_N_lower'] > 0.10, 'uncapped EN witness')

    # 3. Independently verify complex trajectory displacement exclusions along E = E0.
    cplx = data['complex_trajectory_diagnostic']
    v0 = 0.8 * E0 / (sqrt(2.0) * OMEGA)
    d_re = v0 * (1.0 - cos(pi / 4.0)) / OMEGA**2
    d_im = -v0 * sin(pi / 4.0) / OMEGA**2
    close(d_re, cplx['d_re_analytic'])
    close(d_im, cplx['d_im_analytic'])
    for row in cplx['fixed_E0_EN_comparison']:
        ell = row['loss']
        g = row['g_au']
        r = asinh(E0 / (2 * g))
        eta, s2 = 1 - ell, exp(-2 * r)
        A, C = eta * s2 + ell, eta + ell * s2
        B = C / s2
        nu = sqrt(A * B)
        h_c = 2 * ell * ((d_re * g)**2 / C + s2 * (d_im * g)**2 / A)
        Lx = sqrt(2 * eta) * d_re * g * (1 + 1 / C)
        Lp = sqrt(2 * eta) * d_im * g * (1 + s2 / A)
        w_eff = hypot(Lx / sqrt(A), Lp / sqrt(B))
        lo_c, hi_c = oscillator_interval(nu, w_eff, h_c)
        require(hi_c - lo_c < 1e-9, 'wide complex EN check')
        close(lo_c, row['E_N_complex_thermal'], absolute=1e-10)
        if 'E_N_complex_grid_N600' in row:
            close(lo_c, row['E_N_complex_grid_N600'], absolute=1e-10)
        require(abs(row['diff']) < 1e-5, 'complex EN shift too large at high r')
    cplx_certs = covers['complex_fixed_E0_CHSH']
    n_cplx = 0
    for row in cplx['fixed_E0_CHSH_exclusions']:
        ell, goal = row['loss'], row['certified_ceiling']
        cc = cplx_certs[f"{ell:g}"]
        g_lo_tail, g_hi_dom = cc['domain']
        r_cut = cc['r_cut']
        close(g_lo_tail, E0 / (2 * sinh(r_cut)))
        small_ub = sqrt(10 / (1 + 4 * ell * (1 - ell) * sinh(r_cut)**2))
        close(small_ub, cc['small_tail_ub'])
        k_tail = exp(-2 * ell * (d_re * g_hi_dom)**2)
        require(k_tail < 0.5, 'complex large-g tail')
        large_ub = 1.0 + 2.0 * k_tail
        close(large_ub, cc['large_tail_ub'])
        mx = max(small_ub, large_ub)
        eta = 1 - ell
        stack, cnt = [(g_lo_tail, g_hi_dom)], 0
        for op in cc['tree']:
            g0, g1 = stack.pop()
            if op == 'g':
                gm = 0.5 * (g0 + g1)
                stack.extend([(gm, g1), (g0, gm)])
            else:
                require(op == '.', 'complex CHSH tree op')
                cnt += 1
                x0 = x_from_sinh(E0 / (2 * g0))
                x1 = x_from_sinh(E0 / (2 * g1))
                nu_lo = sqrt((eta * x1 + ell) * (eta / x1 + ell))
                h_lo = 2 * ell * ((d_re * g0)**2 / (eta + ell * x1)
                                  + x0 * (d_im * g0)**2 / (eta * x0 + ell))
                k_hi = exp(-h_lo)
                ub_iso = 2 * sqrt(k_hi**2 + max(k_hi**2, 0.5)) / nu_lo
                ub_cyl = (sqrt(8 * k_hi**2 + 2) if k_hi >= 0.5 else 1 + 2 * k_hi) / nu_lo
                mx = max(mx, min(ub_iso, ub_cyl))
        require(not stack and cnt == cc['leaves'] and mx + 1e-8 < goal, 'complex CHSH cover')
        close(mx, row['all_g_upper_bound'], absolute=5e-9)
        n_cplx += cnt

    print(f'Replayed strong-field certificates: fixed-E0 EN ({n_fe_en} boxes), '
          f'scaled E<=E0 EN ({n_sc_en} boxes), fixed-E0 CHSH ({n_fe_ch} boxes incl. '
          f'sharp all-g ceilings at 10-50%), scaled CHSH ({n_sc_ch} boxes), '
          f'complex-displacement fixed-E0 CHSH ({n_cplx} boxes at 5-10%).')


def check_old(data):
    """Recheck the Round-1 couplings on 0 <= r <= 4."""
    old = data['old_couplings_diagnostic']
    cases = [(0.01, 8.31e-5, 2.50e-4), (0.05, 1.90e-4, 5.70e-4)]
    require(len(old) == len(cases), 'missing original couplings')
    count = 0
    for row, (ell, g_e, g_c) in zip(old, cases):
        require(row['loss'] == ell and row['domain'] == [0.0, 4.0], 'old comparison range')
        for kind, g, goal in [('EN', g_e, 0.10), ('CHSH', g_c, 2.05)]:
            value = row[kind + '_found']
            close(row['old_g_' + kind + '_au'], g, absolute=0.0)
            b = data['disp_coeff_ncyc10'] * g
            r = row['r_' + kind]
            require(0 <= r <= 4.0, 'squeezing outside the old search range')
            eta, x = 1 - ell, exp(-2 * r)
            if kind == 'EN':
                low, high = en_corners(ell, x, x, b, b)
                require(high - low < 1e-9, 'old coupling oscillator cutoff')
                close(value, low)
            else:
                nu = sqrt((ell + eta * x) * (ell + eta / x))
                q2 = 2 * eta * b * b / (x * (eta + ell * x))
                h = 2 * ell * b * b / (eta + ell * x)
                angle, _ = bisect(lambda u: 2 * q2 * tan(pi / 4 - u) - u, 0.0, pi / 4, 65)
                bell = 2 * exp(-h - angle * angle / (4 * q2)) * (cos(angle) + sin(angle)) / nu
                close(value, bell)
            cert = row['upper_checks'][kind]
            hi, n = check_abstract_cover(kind, ell, b, cert, r_max=4.0, goal=value + 2e-5)
            count += n
            close(hi, cert['max_upper'], absolute=5e-9)
            require(value <= hi < min(value + 2e-5, goal), 'old coupling comparison')
    print(f'Replayed {count} boxes for the four Round-1 coupling comparisons.')


def check_sweep(data):
    """Recompute the observables for every listed loss and input squeezing."""
    rows = data['loss_sweep']
    expected = {(r, ell) for r in (10.4, 3.0, 2.0, 1.0, 0.0)
                for ell in (0.0, 1e-8, 1e-6, 1e-4, 0.01, 0.05, 0.10, 0.30)}
    require(len(rows) == len(expected) and {(v['r'], v['loss']) for v in rows} == expected,
            'missing parameters in loss sweep')
    for v in rows:
        ell, r, b = v['loss'], v['r'], v['beta_lab']
        eta, s = 1 - ell, exp(-r)
        A, B = eta * s * s + ell, eta / (s * s) + ell
        nu = sqrt(A * B)
        close(nu, v['nu'])
        close(v['eta'], eta)
        close(b / s, 0.6)
        close(v['implied_g_at_fixed_d0'] * data['disp_coeff_ncyc10'], b)
        if r != 10.4 or ell < 1e-6:
            lo, hi = en_corners(ell, s * s, s * s, b, b)
            close(lo, v['E_N'], absolute=1e-11)
            require(hi - lo < 1e-9, 'wide oscillator check in sweep')
        elif ell > 1e-6:
            lo, hi = analytic_interval(ell)
            close((lo + hi) / 2, v['E_N'], tol=1e-12, absolute=0.0)
        a = sqrt(2 * eta) * b
        f = a * exp(-2 * (b / s)**2) / (s * s)
        close(A * (B - 2 * f**2), v['M_CVQ'])
        d = a / sqrt(A)
        shift_p = a / (B * s * s)
        h = 2 * b * b / (s * s) - B * shift_p**2
        vectors = []
        for x, p in np.reshape(v['settings'], (2, 2)):
            angle = 2 * shift_p * p * sqrt(B)
            z = 0.5 * (exp(-(x - d)**2) - exp(-(x + d)**2))
            k = exp(-h - x * x)
            vectors.append(exp(-p * p) / nu * np.array([k * cos(angle), k * sin(angle), z]))
        u, w = vectors
        bell = np.linalg.norm(u + w) + np.linalg.norm(u - w)
        close(bell, v['B_CHSH'])
        hi = parity_envelope(ell, r, r, b, b)
        close(hi, v['B_CHSH_upper'])
        require(bell <= hi + 1e-11, 'parity envelope in sweep')
        if r == 10.4 and ell >= 1e-6:
            require(hi < 2.0 and v['M_CVQ'] >= 1.0, 'measurement test at high r')
        x, _ = bisect(lambda y: d - y * tanh(2 * d * y), 0.0, d + 1.0)
        close(exp(-(x - d)**2) * (-expm1(-4 * x * d)) / nu, v['B_sigz_only'], absolute=1e-15)
    print(f'Checked all {len(rows)} fixed-separation rows and parity settings.')


def check_loss(data):
    kv = data['kernel_verification']
    require(kv['ker_err'] < 1e-8 and kv['parity_err'] < 1e-12, 'Kraus check')
    conv = data['high_r_convergence']
    g = {(row['n_sig'], row['N_x']): row for row in conv['grid']}
    require(g[5.5, 80]['legacy_clipped'] == 0, 'legacy clipping')
    close(g[5.5, 240]['legacy_clipped'], 0.0037444389444, absolute=2e-12)
    close(g[5.5, 400]['legacy_clipped'], 0.0038265163203, absolute=2e-12)
    rows = [r for r in data['loss_sweep'] if r['r'] == 10.4]
    require(len(rows) == 8 and all(r['E_N'] > 0 for r in rows), 'missing residuals')
    x, b = exp(-20.8), 0.6 * exp(-10.4)
    for row in rows:
        ell = row["loss"]
        if ell == 0:
            close(row['E_N'], log2(1 + sqrt(1 - exp(-4 * 0.6**2))))
            continue
        a, z = analytic_interval(ell)
        for val, check in zip(row['Gaussian_bounds'], [a, z]):
            close(val, check, tol=2e-13, absolute=0.0)
        require(0 < a <= row['E_N'] <= z, 'Gaussian interval')
        if ell == 1e-6:
            lo, hi = en_corners(ell, x, x, b, b, levels=1152)
            close(lo, row['E_N'], absolute=5e-13)
            require(hi - lo < 1e-10, 'thermal residual')
            for key in [(8.5, 1120), (10.0, 1280)]:
                close(g[key]['E_N'], lo, absolute=1e-12)
            print(f'  Thermal and grid agreement at 1e-6 loss, E_N={lo:.12f}')
            d = b * sqrt((1 - ell) / ((1 - ell) * x + ell))
            pure = log2(1 + sqrt(-expm1(-4 * d * d)))
            close(pure, en_corners(0.0, 1.0, 1.0, d, d)[0])
            print(f'  Pure comparison at the same contrast, d_eff={d:.9f}, E_N={pure:.9f}')
        if ell in (0.01, 0.05):
            print(f'  {100*ell:g}% analytic bounds [{a:.12g}, {z:.12g}]')
    check_old(data)
    for case in data['threshold_cross_checks']:
        ell = case['loss']
        th = next(r for r in data['feasibility_phase_map'] if r["loss"] == ell)
        fe = next(r for r in data['strong_field_fixed_E0'] if r["loss"] == ell)
        sc = next(r for r in data['strong_field_scaled_CHSH'] if r["loss"] == ell)
        point_e, point_b = (th[q]['working_point'] for q in ("EN", "CHSH"))
        for grid in case['EN_point_grid'][-2:]:
            close(grid['E_N'], point_e['achieved'], absolute=2e-11)
        for fock in case['CHSH_point_lab_fock'][-2:]:
            close(fock['B_CHSH'], point_b['achieved'], tol=0, absolute=1e-10)
            close(fock['E_N'], case['CHSH_point_thermal_EN'], tol=0, absolute=1e-10)
        close(case['fixed_E0_CHSH_lab_fock']['B_CHSH'], fe['CHSH']['working_point']['achieved'],
              tol=0, absolute=1e-9)
        close(case['scaled_CHSH_lab_fock']['B_CHSH'], sc['CHSH']['working_point']['achieved'],
              tol=0, absolute=1e-9)
        fixed = case['EN_at_fixed_r4']
        b4 = fixed['beta_lab']
        x4 = exp(-8.0)
        lo, hi = en_corners(ell, x4, x4, b4, b4)
        require(lo > 0.1 and hi - lo < 1e-8, 'fixed r=4 example')
        close(lo, fixed['achieved'])
        close(lo, fixed['grid']['E_N'])
    print('High-squeezing, cross-check and Round-1 coupling checks passed.')


def check_other_models():
    tdse = read('tdse_single_mode')
    for row in tdse['single_photon'] + tdse['two_photon']:
        close(sum(row[k] for k in ('P_g', 'P_exc_bnd', 'P_ion')), 1.0, tol=1e-9)
        require(0 <= row['w_gc_capture'] <= 1.00000001, 'g,c filter')
        require(0 <= row['w_pm_capture'] <= 1.00000001, 'continuum filter')
    spdc = read('tmsv_biphoton_protocol')
    point = next(r for r in spdc['spdc_sweep'] if r['eta_i'] == 0.005 and r['lam'] == 0.1)
    ctrl = spdc['spdc_matched_dephasing']
    close(point['P_coinc'], ctrl['P_coinc'])
    require(point['rho_diag'] == ctrl['rho_diag'], 'different matched diagonals')
    for row in spdc['spdc_sweep'] + [ctrl, spdc['spdc_classical_control']]:
        a, b, c, d = row['rho_diag']
        close(a + b + c + d, 1.0)
        t = 2 * row['rho_offdiag_12']
        require(t * t <= 4 * b * c + 1e-12, 'unphysical coincidence block')
        score = 2 * sqrt(t * t + max(t * t, (a - b - c + d)**2))
        close(row['B_CHSH'], score)
        neg = max(0.0, sqrt((a - d)**2 + t * t) - a - d)
        close(row['E_N'], log2(1 + neg))
    a, b, c, d = point['rho_diag']
    t, z = 2 * point['rho_offdiag_12'], a - b - c + d
    sx, sz = np.array([[0.0, 1.0], [1.0, 0.0]]), np.diag([1.0, -1.0])
    b0, b1 = [(z * sz + u * t * sx) / sqrt(t * t + z * z) for u in (1.0, -1.0)]
    bell = np.kron(sz, b0 + b1) + np.kron(sx, b0 - b1)
    dephased = np.diag(ctrl['rho_diag'])
    state = dephased.copy()
    state[1, 2] = state[2, 1] = t / 2
    signal, control = np.trace(state @ bell), np.trace(dephased @ bell)
    close(signal, point['B_CHSH'])
    require(control <= ctrl['B_CHSH'] <= 2.0, 'matched Bell control')
    print(f'  Fixed analyzer CHSH {signal:.9f}, dephased {control:.9f}, '
          f'dephased optimum {ctrl["B_CHSH"]:.9f}')
    print('Finite-grid probability, matched control and conditional CHSH checks passed.')


def check_summary(data):
    """Check result.json against the underlying datasets."""
    report = json.loads((DATA.parent / 'result.json').read_text())
    require(report['verdict'] == 'partial', 'scope of conclusion')
    points = report['two_branch_loss']
    close(points['r'], 10.4)
    close(points['delta_sq'], 0.6)
    require([v['loss'] for v in points['values']] == [0.0, 1e-6, 0.01, 0.05], 'loss list')
    for v in points['values']:
        ref = next(x for x in data['loss_sweep'] if x['r'] == 10.4 and x['loss'] == v['loss'])
        for a, b in [('E_N', 'E_N'), ('lower', 'E_N_lower'), ('upper', 'E_N_upper'),
                     ('M_CVQ', 'M_CVQ'), ('CHSH', 'B_CHSH')]:
            close(v[a], ref[b], tol=1e-10, absolute=1e-16)
        require(v['method'] == ref['method'], 'loss method')
    # Abstract two-branch b brackets
    brackets = report['abstract_two_branch_brackets']
    require({(v['loss'], v['observable']) for v in brackets} ==
            {(e, k) for e in (0.01, 0.05) for k in ('EN', 'CHSH')}, 'abstract summary')
    for v in brackets:
        ref = next(x for x in data['feasibility_phase_map'] if x['loss'] == v['loss'])
        row = ref[v['observable']]
        for a, b in [('target', 'goal'), ('b_lower', 'b_lower'), ('b_upper', 'b_upper')]:
            close(v[a], row[b], absolute=1e-18)
        close(v['r_at_b_upper'], row['working_point']['r'])
        close(v['attained'], row['working_point']['achieved'])
    # Strong-field fixed-E0 brackets
    sf = report['strong_field_fixed_E0_brackets']
    require({(v['loss'], v['observable']) for v in sf} ==
            {(e, k) for e in (0.01, 0.05) for k in ('EN', 'CHSH')}, 'strong-field summary')
    for v in sf:
        ref = next(x for x in data['strong_field_fixed_E0'] if x['loss'] == v['loss'])
        row = ref[v['observable']]
        for a, b in [('target', 'goal'), ('g_lower', 'g_lower_au'), ('g_upper', 'g_upper_au'),
                     ('V_eff_lam3_at_g_upper', 'V_at_upper_g')]:
            close(v[a], row[b], absolute=1e-18)
        close(v['r_at_g_upper'], row['working_point']['r'])
        close(v['n_bar_at_g_upper'], row['working_point']['n_bar'])
        close(v['attained'], row['working_point']['achieved'])
    # Strong-field scaled CHSH brackets
    sc = report['strong_field_scaled_CHSH_brackets']
    require({(v['loss'], v['observable']) for v in sc} ==
            {(e, 'CHSH') for e in (0.01, 0.05)}, 'scaled CHSH summary')
    for v in sc:
        ref = next(x for x in data['strong_field_scaled_CHSH'] if x['loss'] == v['loss'])
        row = ref['CHSH']
        for a, b in [('target', 'goal'), ('g_lower', 'g_lower_au'), ('g_upper', 'g_upper_au')]:
            close(v[a], row[b], absolute=1e-18)
        wp = row['working_point']
        close(v['r_at_g_upper'], wp['r'])
        close(v['n_bar_at_g_upper'], wp['n_bar'])
        close(v['E_over_E0_at_g_upper'], wp['E_over_E0'])
        close(v['keldysh_gamma_at_g_upper'], wp['keldysh_gamma'])
        close(v['attained'], wp['achieved'])
    print('Numerical summary matches the data.')


def check_intervals_iv(data, covers):
    """Optional true directed-rounding interval-arithmetic verification via mpmath.iv.

    Certifies all 4 high-r Gaussian bounds, all 16 CHSH working points (> 2.05),
    and all 6,980 CHSH exclusion boxes (fixed-E0, abstract, field-scaled, complex)
    with directed rounding. Skipped cleanly if mpmath is not installed.
    """
    try:
        from mpmath import iv
    except ImportError:
        print('Skipping optional mpmath.iv directed-rounding pass (mpmath not installed).')
        return
    iv.dps = 30

    def iv_asinh(u):
        return iv.log(u + iv.sqrt(1 + u * u))

    def iv_sinh(x):
        return (iv.exp(x) - iv.exp(-x)) / 2

    def iv_p_env_upper(R_val, q2_hi):
        R = iv.mpf(repr(R_val))
        if float(((R - 1) * 2 * q2_hi).b) <= 1.0:
            return iv.mpf(1)
        q2f = float(q2_hi.b)
        lo_f, hi_f = 0.0, pi
        for _ in range(52):
            mid = 0.5 * (lo_f + hi_f)
            if (R_val - 1) * (2 * q2f * sin(mid) / mid - 0.5 * (1 - cos(mid))) - 1 > 0:
                lo_f = mid
            else:
                hi_f = mid
        lo_f = max(0.0, lo_f - 1e-12)
        hi_f = min(pi, hi_f + 1e-12)
        lo, hi = iv.mpf(repr(lo_f)), iv.mpf(repr(hi_f))
        if lo_f > 0:
            require(float(((R - 1) * (2 * q2_hi * iv.sin(lo) / lo - (1 - iv.cos(lo)) / 2) - 1).a) > 0,
                    'iv p-envelope lower bracket')
        if hi_f < pi:
            require(float(((R - 1) * (2 * q2_hi * iv.sin(hi) / hi - (1 - iv.cos(hi)) / 2) - 1).b) < 0,
                    'iv p-envelope upper bracket')
        return iv.exp(-(lo * lo) / (8 * q2_hi)) * (1 + (R - 1) * (iv.sin(hi / 2)**2))

    def iv_parity_upper(ell, r0, r1, b0, b1):
        eta = 1 - ell
        nu_lo = iv.sqrt((ell + eta * iv.exp(2 * r0)) * (ell + eta * iv.exp(-2 * r0)))
        d2_hi = 2 * eta * b1 * b1 / (ell + eta * iv.exp(-2 * r1))
        q2_hi = 2 * eta * b1 * b1 * iv.exp(2 * r1) / (eta + ell * iv.exp(-2 * r1))
        h_lo = 2 * ell * b0 * b0 / (eta + ell * iv.exp(-2 * r0))
        k_hi = iv.exp(-h_lo)
        k2_hi = k_hi * k_hi
        z_hi = (1 - iv.exp(-4 * d2_hi)) / 2
        if float(d2_hi.b) <= 0.75:
            m = iv.mpf(min(0.5, float(d2_hi.b)))
            z_sm = 2 * m * iv.exp(-2 * m)
            if float(z_sm.b) < float(z_hi.b):
                z_hi = z_sm
        ub_cyl = (iv.sqrt(8 * k2_hi + 2) if float(k_hi.b) >= 0.5 else 1 + 2 * k_hi) / nu_lo
        ub_iso = 2 * iv.sqrt(k2_hi + iv.mpf(max(float(k2_hi.b), float(z_hi.b)))) / nu_lo
        best = min(float(ub_cyl.b), float(ub_iso.b))
        q2f = float(q2_hi.b)
        if q2f == 0.0:
            return min(best, float((2 * iv.sqrt(k2_hi + z_hi) / nu_lo).b))
        lo_a, hi_a = 0.0, pi / 4
        for _ in range(55):
            mid = 0.5 * (lo_a + hi_a)
            if 2 * q2f * tan(pi / 4 - mid) - mid > 0:
                lo_a = mid
            else:
                hi_a = mid
        R_val = max(1.0, 1.0 / tan(lo_a))
        mp_hi = k2_hi * iv_p_env_upper(R_val, q2_hi)
        if R_val * float(z_hi.b) > float(mp_hi.b) and float(z_hi.b) < float(k2_hi.a):
            a_r, b_r = 1.0, R_val
            for _ in range(30):
                m_r = 0.5 * (a_r + b_r)
                if float((k2_hi * iv_p_env_upper(m_r, q2_hi)).b) - m_r * float(z_hi.b) > 0:
                    a_r = m_r
                else:
                    b_r = m_r
            R_val = a_r
            mp_hi = k2_hi * iv_p_env_upper(R_val, q2_hi)
        R_iv = iv.mpf(repr(R_val))
        M_hi = iv.mpf(max(float(mp_hi.b), float((R_iv * z_hi).b)))
        ub_ell = 2 * iv.sqrt(M_hi * (1 + 1 / R_iv)) / nu_lo
        return min(best, float(ub_ell.b))

    # 1. All 16 CHSH working points strictly > 2.05
    n_wp = 0
    for key in ('feasibility_phase_map', 'strong_field_fixed_E0', 'strong_field_scaled_CHSH'):
        for row in data[key]:
            wp = row['CHSH'].get('working_point')
            if not wp:
                continue
            ell = iv.mpf(repr(row['loss']))
            eta = 1 - ell
            b = iv.mpf(repr(wp['beta_lab']))
            r = iv.mpf(repr(wp['r']))
            p = iv.mpf(repr(wp['scaled_settings'][1]))
            s2 = iv.exp(-2 * r)
            A, C = eta * s2 + ell, eta + ell * s2
            nu = iv.sqrt(A * C / s2)
            h = 2 * ell * b * b / C
            q = iv.sqrt(2 * eta) * b / iv.sqrt(C * s2)
            val = 2 * iv.exp(-h - p * p) * (iv.cos(2 * q * p) + iv.sin(2 * q * p)) / nu
            require(float(val.a) > 2.05, f'iv CHSH working point {key} {row["loss"]}')
            n_wp += 1

    # 2. All 6,980 CHSH exclusion boxes in directed-rounding interval arithmetic
    E0_iv = iv.mpf('0.053')
    d0_iv = iv.mpf(repr(data['disp_coeff_ncyc10']))
    om_iv = iv.mpf('0.057')
    v0_iv = iv.mpf('0.8') * E0_iv / (iv.sqrt(2) * om_iv)
    dre_iv = v0_iv * (1 - iv.cos(iv.pi / 4)) / (om_iv**2)
    dim_iv = -v0_iv * iv.sin(iv.pi / 4) / (om_iv**2)
    total_iv = 0

    for row, cert in zip(data['strong_field_fixed_E0'], covers['fixed_E0']):
        ell = iv.mpf(repr(row['loss']))
        eta = 1 - ell
        ch = row['CHSH']
        cc = cert['CHSH_fixed_E0']
        goal = 2.05 if ch['g_upper_au'] is not None else ch['certified_ceiling']
        g_lo, g_hi = iv.mpf(repr(cc['domain'][0])), iv.mpf(repr(cc['domain'][1]))
        sh_lo = E0_iv / (2 * g_lo)
        require(float((iv.sqrt(10) / iv.sqrt(1 + 4 * eta * ell * sh_lo**2)).b) < goal, 'iv fe small tail')
        if ch['g_upper_au'] is None:
            k_lg = iv.exp(-2 * ell * (d0_iv * g_hi)**2)
            require(float(k_lg.b) < 0.5 and float((1 + 2 * k_lg).b) < goal, 'iv fe large tail')
        stack = [(g_lo, g_hi)]
        for op in cc['tree']:
            a, z = stack.pop()
            if op == 'g':
                m = (a + z) / 2
                stack.extend([(m, z), (a, m)])
            else:
                total_iv += 1
                require(iv_parity_upper(ell, iv_asinh(E0_iv / (2 * z)), iv_asinh(E0_iv / (2 * a)),
                                        d0_iv * a, d0_iv * z) < goal, 'iv fe box')

    for row, cert in zip(data['feasibility_phase_map'], covers['abstract']):
        if row['loss'] >= 0.5:
            continue
        ell = iv.mpf(repr(row['loss']))
        eta = 1 - ell
        b_max = iv.mpf(repr(row['CHSH']['b_lower']))
        cc = cert['CHSH']
        r_cut = iv.mpf(repr(cc['domain'][1]))
        require(float((iv.sqrt(10) / iv.sqrt(1 + 4 * eta * ell * iv_sinh(r_cut)**2)).b) < 2.05, 'iv abs tail')
        stack = [(iv.mpf(0), r_cut, iv.mpf(0), b_max)]
        for op in cc['tree']:
            r0, r1, b0, b1 = stack.pop()
            if op == 'g':
                bm = (b0 + b1) / 2
                stack.extend([(r0, r1, bm, b1), (r0, r1, b0, bm)])
            elif op == 'r':
                rm = (r0 + r1) / 2
                stack.extend([(rm, r1, b0, b1), (r0, rm, b0, b1)])
            else:
                total_iv += 1
                require(iv_parity_upper(ell, r0, r1, b0, b1) < 2.05, 'iv abs box')

    for row, cert in zip(data['strong_field_scaled_CHSH'], covers['scaled_CHSH']):
        if row['loss'] >= 0.5:
            continue
        ell = iv.mpf(repr(row['loss']))
        eta = 1 - ell
        g_max = iv.mpf(repr(row['CHSH']['g_lower_au']))
        cc = cert['CHSH_scaled']
        r_cut = iv.mpf(repr(cc['domain'][0][1]))
        require(float((iv.sqrt(10) / iv.sqrt(1 + 4 * eta * ell * iv_sinh(r_cut)**2)).b) < 2.05, 'iv sc tail')
        stack = [(iv.mpf(0), r_cut, iv.mpf(0), g_max)]
        for op in cc['tree']:
            r0, r1, g0, g1 = stack.pop()
            if op == 'g':
                gm = (g0 + g1) / 2
                stack.extend([(r0, r1, gm, g1), (r0, r1, g0, gm)])
            elif op == 'r':
                rm = (r0 + r1) / 2
                stack.extend([(rm, r1, g0, g1), (r0, rm, g0, g1)])
            else:
                total_iv += 1
                b0 = (2 * d0_iv / E0_iv) * g0 * g0 * iv_sinh(r0)
                b1 = (2 * d0_iv / E0_iv) * g1 * g1 * iv_sinh(r1)
                require(iv_parity_upper(ell, r0, r1, b0, b1) < 2.05, 'iv sc box')

    for row in data['complex_trajectory_diagnostic']['fixed_E0_CHSH_exclusions']:
        ell = iv.mpf(repr(row['loss']))
        eta = 1 - ell
        goal = row['certified_ceiling']
        cc = covers['complex_fixed_E0_CHSH'][f"{row['loss']:g}"]
        g_lo, g_hi = iv.mpf(repr(cc['domain'][0])), iv.mpf(repr(cc['domain'][1]))
        sh_lo = E0_iv / (2 * g_lo)
        require(float((iv.sqrt(10) / iv.sqrt(1 + 4 * eta * ell * sh_lo**2)).b) < goal, 'iv cplx small tail')
        k_lg = iv.exp(-2 * ell * (dre_iv * g_hi)**2)
        require(float(k_lg.b) < 0.5 and float((1 + 2 * k_lg).b) < goal, 'iv cplx large tail')
        stack = [(g_lo, g_hi)]
        for op in cc['tree']:
            g0, g1 = stack.pop()
            if op == 'g':
                gm = (g0 + g1) / 2
                stack.extend([(gm, g1), (g0, gm)])
            else:
                total_iv += 1
                t0 = iv.sqrt(1 + (E0_iv / (2 * g0))**2) + E0_iv / (2 * g0)
                t1 = iv.sqrt(1 + (E0_iv / (2 * g1))**2) + E0_iv / (2 * g1)
                x0, x1 = 1 / (t0 * t0), 1 / (t1 * t1)
                nu_lo = iv.sqrt((eta * x1 + ell) * (eta / x1 + ell))
                h_lo = 2 * ell * ((dre_iv * g0)**2 / (eta + ell * x1) + x0 * (dim_iv * g0)**2 / (eta * x0 + ell))
                k_hi = iv.exp(-h_lo)
                kb = iv.mpf(k_hi.b)
                k2b = kb * kb
                ub_iso = 2 * iv.sqrt(k2b + iv.mpf(max(float(k2b.b), 0.5))) / nu_lo
                ub_cyl = (iv.sqrt(8 * k2b + 2) if float(kb.b) >= 0.5 else 1 + 2 * kb) / nu_lo
                require(min(float(ub_iso.b), float(ub_cyl.b)) < goal, 'iv cplx box')

    # 3. Rigorous IEEE-754 + mpmath.iv certification of r=10.4 (1e-6), all 14 EN
    #    working points (> 0.10), and all 1,178 EN exclusion boxes (< 0.10).
    U_MACH = 2.0**-53

    def gamma(n):
        return (n * U_MACH) / (1.0 - n * U_MACH)

    def x_from_sinh_iv(u):
        if float(u.b) == 0.0:
            return iv.mpf(1)
        t = iv.sqrt(1 + u * u) + u
        return 1 / (t * t)

    def rigorous_osc_en(nu_iv, w_iv, h_iv, levels=None, need_lower=False):
        t_iv = (nu_iv - 1) / (nu_iv + 1)
        n_iv = (nu_iv - 1) / 2
        a_iv = w_iv * iv.sqrt(nu_iv / 2)
        k_iv = iv.exp(-h_iv)
        nf = float(n_iv.b)
        dy_f = min(4.0, 0.94 / nf) if nf > 0 else 4.0
        dy = iv.mpf(repr(dy_f))
        c_iv = 1 - n_iv * dy
        require(float(c_iv.a) > 0, 'iv tail moment condition')
        log_g = -iv.log(c_iv) + a_iv * a_iv * dy / c_iv
        m = levels or max(5, ceil((float(log_g.b) + 53.0) / log1p(dy_f)))
        p_tail_iv = iv.exp(log_g - m * iv.log(1 + dy))
        err_hi = float((2 * iv.sqrt(p_tail_iv) + k_iv * (t_iv**m)).b)
        u_iv = (1 - t_iv) * a_iv
        p0_iv = iv.sqrt((1 - t_iv) * iv.exp(-a_iv * u_iv))
        u_lo, u_hi = max(0.0, float(u_iv.a)), float(u_iv.b)
        p0_lo, p0_hi = max(0.0, float(p0_iv.a)), float(p0_iv.b)
        idx = np.arange(m)
        tp_lo, tp_hi = np.empty(m), np.empty(m)
        sqrt_t, cur = iv.sqrt(t_iv), iv.mpf(1)
        for q in range(m):
            tp_lo[q], tp_hi[q] = max(0.0, float(cur.a)), float(cur.b)
            cur = cur * sqrt_t
        C_lo, C_hi = np.zeros((m, m)), np.zeros((m, m))
        C_lo[idx, idx] = np.maximum(0.0, np.nextafter(p0_lo * tp_lo, -np.inf))
        C_hi[idx, idx] = np.nextafter(p0_hi * tp_hi, np.inf)
        rt = np.sqrt(np.arange(m, dtype=float))
        rt_lo = np.maximum(0.0, np.nextafter(rt, -np.inf))
        rt_hi = np.nextafter(rt, np.inf)
        for j in range(1, m):
            f_lo = np.maximum(0.0, np.nextafter(np.nextafter(u_lo / j, -np.inf) * rt_lo[j:], -np.inf))
            f_hi = np.nextafter(np.nextafter(u_hi / j, np.inf) * rt_hi[j:], np.inf)
            C_lo[idx[j:], idx[:-j]] = np.maximum(0.0, np.nextafter(C_lo[idx[j:] - 1, idx[:-j]] * f_lo, -np.inf))
            C_hi[idx[j:], idx[:-j]] = np.nextafter(C_hi[idx[j:] - 1, idx[:-j]] * f_hi, np.inf)
        gm = gamma(m + 3)
        F_lo = np.maximum(0.0, (1.0 - gm) * (C_lo @ C_lo.T) - m * 1e-300)
        F_hi = np.nextafter((1.0 + gm) * (C_hi @ C_hi.T), np.inf) + m * 1e-300
        d_lo, d_hi = np.empty(m), np.empty(m)
        cur, mt_iv = (1 - t_iv) * k_iv, -t_iv
        for q in range(m):
            d_lo[q], d_hi[q] = float(cur.a), float(cur.b)
            cur = cur * mt_iv
        lower_norm, upper_norm = 1.0, err_hi
        g_res, g_dot, g_frob = gamma(m + 6), gamma(m + 4), gamma(m * m + 4)
        for sign in (1, -1):
            op_lo, op_hi = F_lo.copy(), F_hi.copy()
            if sign == 1:
                op_lo[idx, idx] = np.nextafter(op_lo[idx, idx] + d_lo, -np.inf)
                op_hi[idx, idx] = np.nextafter(op_hi[idx, idx] + d_hi, np.inf)
            else:
                op_lo[idx, idx] = np.nextafter(op_lo[idx, idx] - d_hi, -np.inf)
                op_hi[idx, idx] = np.nextafter(op_hi[idx, idx] - d_lo, np.inf)
            op_mid = 0.5 * (op_lo + op_hi)
            op_mid = 0.5 * (op_mid + op_mid.T)
            rad = np.maximum(np.nextafter(np.abs(op_hi - op_mid), np.inf),
                             np.nextafter(np.abs(op_mid - op_lo), np.inf))
            delta_F = (1.0 + g_frob) * float(np.linalg.norm(rad)) + m * 1e-300
            ev, U = eigh(op_mid, driver="evd", check_finite=False)
            res_fl = op_mid - (U * ev) @ U.T
            abs_prod = float(np.linalg.norm((np.abs(U) * np.abs(ev)) @ np.abs(U).T))
            rho_rig = ((1.0 + g_res) * float(np.linalg.norm(res_fl))
                       + g_res * (abs_prod + float(np.linalg.norm(op_mid))) + m * m * 1e-300)
            u_sq = (1.0 + g_dot) * np.sum(U * U, axis=0)
            spec_ub = (1.0 + g_dot) * float(np.sum(np.abs(ev) * u_sq))
            upper_norm += 0.5 * (spec_ub + sqrt(m) * (delta_F + rho_rig)) * (1.0 + 4 * U_MACH)
            if need_lower:
                V = U[:, ev < 0]
                if V.shape[1]:
                    kv = V.shape[1]
                    G_err = V.T @ V - np.eye(kv)
                    eps_V = ((1.0 + g_dot) * float(np.linalg.norm(G_err))
                             + g_dot * float(np.linalg.norm(np.abs(V).T @ np.abs(V))))
                    W = op_mid @ V
                    tr_val = -float(np.sum(W * V))
                    w_err = g_dot * float(np.sum((np.abs(op_mid) @ np.abs(V)) * np.abs(V)))
                    neg_lb = max(0.0, (tr_val - w_err) / (1.0 + eps_V) - sqrt(kv) * delta_F)
                    lower_norm += neg_lb * (1.0 - 4 * U_MACH)
        lo_en = float((iv.log(iv.mpf(repr(lower_norm))) / iv.log(2)).a) if need_lower else 0.0
        hi_en = float((iv.log(iv.mpf(repr(upper_norm))) / iv.log(2)).b)
        return lo_en, hi_en

    def en_box_rigorous(ell, x0, x1, b0, b1):
        eta = 1 - ell
        nu_lo = iv.sqrt((eta * x1 + ell) * (eta / x1 + ell))
        w_hi = iv.sqrt(2 * eta / (eta * x0 + ell)) * b1 * (1 + 1 / (eta + ell * x0))
        h_lo = 2 * ell * b0 * b0 / (eta + ell * x1)
        _, hi = rigorous_osc_en(iv.mpf(max(1.0, float(nu_lo.a))),
                                iv.mpf(float(w_hi.b)), iv.mpf(max(0.0, float(h_lo.a))))
        return hi

    # 3a. Rigorous r=10.4, loss=1e-6 (m=1152)
    ell_h = iv.mpf('1e-6')
    eta_h = 1 - ell_h
    s_h = iv.exp(iv.mpf('-10.4'))
    b_h = iv.mpf('0.6') * s_h
    A_h, C_h = eta_h * s_h * s_h + ell_h, eta_h + ell_h * s_h * s_h
    lo_h, hi_h = rigorous_osc_en(iv.sqrt(A_h * C_h / (s_h * s_h)),
                                 iv.sqrt(2 * eta_h) * b_h * (1 + 1 / C_h) / iv.sqrt(A_h),
                                 2 * ell_h * b_h * b_h / C_h, levels=1152, need_lower=True)
    ref_h = next(r for r in data['loss_sweep'] if r['r'] == 10.4 and r['loss'] == 1e-6)['E_N']
    require(lo_h <= ref_h <= hi_h and hi_h - lo_h < 1e-11, 'rigorous r=10.4 1e-6 enclosure')

    # 3b. All 14 EN working points strictly > 0.10 (including all roundoff)
    n_en_wp = 0
    for row in data['feasibility_phase_map']:
        ell = iv.mpf(repr(row['loss']))
        eta = 1 - ell
        wp = row['EN']['working_point']
        b = iv.mpf(repr(wp['beta_lab']))
        x = iv.exp(-2 * iv.mpf(repr(wp['r'])))
        lo, _ = rigorous_osc_en(iv.sqrt((eta * x + ell) * (eta / x + ell)),
                                iv.sqrt(2 * eta / (eta * x + ell)) * b * (1 + 1 / (eta + ell * x)),
                                2 * ell * b * b / (eta + ell * x), need_lower=True)
        require(lo > 0.10, f'rigorous abstract EN wp {row["loss"]}')
        n_en_wp += 1
    for row in data['strong_field_fixed_E0']:
        ell = iv.mpf(repr(row['loss']))
        eta = 1 - ell
        g = iv.mpf(repr(row['EN']['g_upper_au']))
        x = x_from_sinh_iv(E0_iv / (2 * g))
        b = d0_iv * g
        lo, _ = rigorous_osc_en(iv.sqrt((eta * x + ell) * (eta / x + ell)),
                                iv.sqrt(2 * eta / (eta * x + ell)) * b * (1 + 1 / (eta + ell * x)),
                                2 * ell * b * b / (eta + ell * x), need_lower=True)
        require(lo > 0.10, f'rigorous fixed-E0 EN wp {row["loss"]}')
        n_en_wp += 1

    # 3c. All 1,178 EN exclusion boxes strictly < 0.10 (including all roundoff)
    total_en_iv = 0
    for row, cert in zip(data['feasibility_phase_map'], covers['abstract']):
        ell = iv.mpf(repr(row['loss']))
        b_max = iv.mpf(repr(row['EN']['b_lower']))
        stack = [(iv.mpf(0), iv.mpf(1), iv.mpf(0), b_max)]
        for op in cert['EN']['tree']:
            x0, x1, b0, b1 = stack.pop()
            if op == 'g':
                bm = (b0 + b1) / 2
                stack.extend([(x0, x1, bm, b1), (x0, x1, b0, bm)])
            elif op == 'r':
                xm = (x0 + x1) / 2
                stack.extend([(xm, x1, b0, b1), (x0, xm, b0, b1)])
            else:
                total_en_iv += 1
                require(en_box_rigorous(ell, x0, x1, b0, b1) < 0.10, 'rigorous abs EN box')
    for row, cert in zip(data['strong_field_fixed_E0'], covers['fixed_E0']):
        ell = iv.mpf(repr(row['loss']))
        g_max = iv.mpf(repr(row['EN']['g_lower_au']))
        stack = [(iv.mpf(0), g_max)]
        for op in cert['EN_fixed_E0']['tree']:
            g0, g1 = stack.pop()
            if op == 'g':
                gm = (g0 + g1) / 2
                stack.extend([(gm, g1), (g0, gm)])
            else:
                total_en_iv += 1
                x0 = iv.mpf(0) if float(g0.b) == 0.0 else x_from_sinh_iv(E0_iv / (2 * g0))
                x1 = x_from_sinh_iv(E0_iv / (2 * g1))
                require(en_box_rigorous(ell, x0, x1, d0_iv * g0, d0_iv * g1) < 0.10, 'rigorous fe EN box')
        stack = [(iv.mpf(0), iv.mpf(1), iv.mpf(0), g_max)]
        for op in cert['EN_scaled_E_le_E0']['tree']:
            u0, u1, g0, g1 = stack.pop()
            if op == 'u':
                um = (u0 + u1) / 2
                stack.extend([(um, u1, g0, g1), (u0, um, g0, g1)])
            elif op == 'g':
                gm = (g0 + g1) / 2
                stack.extend([(u0, u1, gm, g1), (u0, u1, g0, gm)])
            else:
                total_en_iv += 1
                x1 = x_from_sinh_iv(u0 * E0_iv / (2 * g1)) if float(g1.a) > 0 else iv.mpf(0)
                x0 = (iv.mpf(0) if (float(g0.b) == 0.0 and float(u1.a) > 0)
                      else (iv.mpf(1) if float(u1.b) == 0.0 else x_from_sinh_iv(u1 * E0_iv / (2 * g0))))
                require(en_box_rigorous(ell, x0, x1, d0_iv * u0 * g0, d0_iv * u1 * g1) < 0.10, 'rigorous sc EN box')

    # 4. High-r Gaussian bounds at r=10.4, delta_sq=0.6 in 50-digit iv
    iv.dps = 50
    for row in data['loss_sweep']:
        if row['r'] != 10.4 or row['loss'] == 0.0:
            continue
        ell = iv.mpf(repr(row['loss']))
        eta = 1 - ell
        s = iv.exp(iv.mpf('-10.4'))
        b = iv.mpf('0.6') * s
        X = eta * s * s + ell
        P = eta / (s * s) + ell
        a = iv.sqrt(2 * eta) * b
        v = a / (P * s * s)
        h = 2 * b * b / (s * s) - P * v * v
        k = iv.exp(-h)
        L = a + v
        lo_iv = iv.log(1 + k * k - iv.exp(-2 * L * L / X)) / (2 * iv.log(2))
        hi_iv = iv.log(1 + k - iv.exp(-L * L / (X - 1 / P))) / iv.log(2)
        lo_rep, hi_rep = row['Gaussian_bounds']
        close(float(lo_iv.a), lo_rep, tol=1e-12, absolute=0.0)
        close(float(hi_iv.b), hi_rep, tol=1e-12, absolute=0.0)
        require(0 < float(lo_iv.a) <= row['E_N'] <= float(hi_iv.b), 'iv high-r Gaussian interval')

    print(f'Directed-rounding + IEEE-754 roundoff pass certified {n_wp} CHSH and {n_en_wp} EN '
          f'working points, r=10.4 (1e-6: [{lo_h:.12f}, {hi_h:.12f}]), 7 high-r Gaussian '
          f'intervals, and all {total_iv} CHSH + {total_en_iv} EN exclusion boxes.')


if __name__ == '__main__':
    dati = read('dati_squeezed_loss')
    covers = read('threshold_covers')
    check_loss(dati)
    check_sweep(dati)
    check_abstract_thresholds(dati, covers)
    check_strong_field(dati, covers)
    check_other_models()
    check_summary(dati)
    check_intervals_iv(dati, covers)
