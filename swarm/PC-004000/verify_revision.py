#!/usr/bin/env python3
"""Independent numerical checks on the supplied PC-004000 data.

This file does not import any of the simulation or optimization routines.
It replays the saved subdivisions with an alternative oscillator construction,
checks the high-squeezing bounds in Decimal arithmetic and recomputes the
attained observables.  See bounds.md for the mathematical inequalities.
"""
from decimal import Decimal as Dec, localcontext
import json
from math import (ceil, cos, exp, expm1, log, log2, log1p, pi, sin, sinh, sqrt,
                  tan, tanh)
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

DATA = Path(__file__).resolve().parent / 'data'
LN2 = log(2)


def read(name):
    return json.loads((DATA/(name+'.json')).read_text())


def require(test, message):
    if not test:
        raise ArithmeticError(message)


def close(got, expected, tol=1e-10, absolute=1e-13):
    if not abs(got-expected) <= absolute+tol*abs(expected):
        raise ArithmeticError(f"{got} differs from {expected}")


def analytic_interval(loss):
    """Sec. 2 of bounds.md, directly in unscaled coordinates."""
    with localcontext() as ctx:
        ctx.prec = 60
        ell = Dec(str(loss))
        eta = 1-ell
        s = Dec('-10.4').exp()
        b = Dec('0.6')*s
        X, P = eta*s*s+ell, eta/(s*s)+ell
        a = (2*eta).sqrt()*b
        v = a/(P*s*s)
        h = 2*b*b/(s*s)-P*v*v
        k = (-h).exp()
        L = a+v
        low = (1+k*k-(-2*L*L/X).exp()).ln()/(2*Dec(2).ln())
        high = (1+k-(-L*L/(X-1/P)).exp()).ln()/Dec(2).ln()
        return float(low), float(high)


def shift(x, b, ell):
    # x=exp(-2r), in [0,1]. L / sqrt(A) is finite even at x=0.
    eta = 1-ell
    return sqrt(2*eta/(eta*x+ell))*b*(2-ell+ell*x)/(eta+ell*x)


def oscillator_interval(nu, w, h, levels=None):
    """Independent compression by a triangular Gram factor.

    The upper endpoint includes a reconstruction residual and a tail
    bound. The lower endpoint tests the negative subspace variationally.
    No accuracy of individual near-zero eigenvalues is required.
    """
    t = (nu-1)/(nu+1)
    n = (nu-1)/2
    a = w*sqrt(nu/2)
    k = exp(-h)
    # A single independent moment point y with n*(y-1) <= 0.94.
    dy = min(4., .94/n) if n else 4.
    log_g = -log(1-n*dy) + a*a*dy/(1-n*dy)
    m = levels or max(5, ceil((log_g+53)/log1p(dy)))
    p_tail = exp(log_g-m*log1p(dy))
    err = 2*sqrt(p_tail)+k*t**m
    # F = C C^T by expanding exp(t xy) in the generating function.
    # C_ij = sqrt(prefactor * t^j * i!/j!) u^(i-j)/(i-j)! for i>=j.
    u = (1-t)*a
    i = np.arange(m)
    c = np.zeros((m, m))
    c[i, i] = sqrt((1-t)*exp(-a*u))*t**(.5*i)
    for j in range(1, m):
        c[i[j:], i[:-j]] = c[i[j:]-1, i[:-j]]*(u/j)*np.sqrt(i[j:])
    F = c@c.T
    diag = (1-t)*k*(-t)**i
    lower, upper = 1., err
    for sign in (1, -1):
        op = F.copy()
        op[i, i] += sign*diag
        ev, U = eigh(op, driver="evd", check_finite=False)
        # Twice the retained negative mass weights the two half-blocks.
        V = U[:, ev < 0]
        if V.shape[1]:
            scale = 1+np.linalg.norm(V.T@V-np.eye(V.shape[1]))
            lower += max(0., -float(np.sum((op@V)*V))/scale)
        # ||sum lambda_i u_i u_i^T||_1 <= sum |lambda_i| ||u_i||^2
        # and ||remainder||_1 <= sqrt(m) ||remainder||_F.
        rem = np.linalg.norm(op - (U*ev)@U.T)
        upper += .5*(float(np.sum(np.abs(ev)*np.sum(U*U, axis=0)))+sqrt(m)*rem)
    require(upper+1e-11 >= lower, 'inconsistent sign and reconstruction tests')
    return log2(lower), log2(upper)


def en_corners(ell, x0, x1, b0, b1, levels=None):
    eta = 1-ell
    nu = sqrt((eta*x1+ell)*(eta/x1+ell))
    w = shift(x0, b1, ell)
    h = 2*ell*b0*b0/(eta+ell*x1)
    return oscillator_interval(max(1., nu), w, h, levels)


def bisect(f, a, b, steps=50):
    """Return a narrow bracket for a function positive to the left."""
    for _ in range(steps):
        u = (a+b)/2
        if f(u) > 0:
            a = u
        else:
            b = u
    return a, b


def parity_envelope(ell, r0, r1, b0, b1):
    """Outer ellipsoid check using bisection and an upper bound on the
    first-lobe maximum. Does not call the original parity optimizer.
    """
    eta = 1-ell
    nu2 = (ell+eta*exp(2*r0))*(ell+eta*exp(-2*r0))
    d2 = 2*eta*b1*b1/(ell+eta*exp(-2*r1))
    q2 = 2*eta*b1*b1*exp(2*r1)/(eta+ell*exp(-2*r1))
    k2 = exp(-4*ell*b0*b0/(eta+ell*exp(-2*r0)))
    if d2 > .75:
        return sqrt(10/nu2)
    w = min(d2, .5)
    z = 2*w*exp(-2*w)

    def mp(R):
        if (R-1)*2*q2 <= 1:
            return k2
        lo, hi = bisect(lambda x: (R-1)*(2*q2*sin(x)/x-.5*(1-cos(x)))-1,
                        0., pi)
        return k2*exp(-lo*lo/(8*q2))*(1+(R-1)*sin(.5*hi)**2)

    # Solve for the phase directly. Any R>=1 gives a valid upper bound.
    angle, _ = bisect(lambda u: 2*q2*tan(pi/4-u)-u, 0., pi/4, 65)
    R = max(1., 1/tan(angle))
    if z*R > mp(R) and z < k2:
        R, _ = bisect(lambda weight: mp(weight)-z*weight, 1., R, 42)
    return 2*sqrt(max(z*R, mp(R))*(1+1/R)/nu2)


def check_cover(kind, ell, b_max, cert, *, r_max=None, goal=None):
    """Decode the binary tree, independently checking every leaf."""
    if kind == 'CHSH' and ell == .5:
        require(cert['tree'] == 'extension' and cert['max_upper'] == 2.,
                '50% row must invoke the symmetric extension')
        return 2., 0
    if goal is None:
        goal = {'EN': .1, 'CHSH': 2.05}[kind]
    a, z = cert['domain']
    largest = 0.
    if r_max is not None:
        close(a, exp(-2*r_max) if kind == 'EN' else 0.)
        close(z, 1. if kind == 'EN' else r_max)
        require(cert['tail_upper'] is None, 'unexpected tail')
    elif kind == 'EN':
        require(a == 0 and z == 1, 'missing part of squeezing range')
    else:
        require(a == 0 and z > 0, 'missing parameter domain')
        largest = sqrt(10/(1+4*ell*(1-ell)*sinh(z)**2))
        close(largest, cert['tail_upper'])
    stack, count = [(a, z, 0., b_max)], 0
    for op in cert['tree']:
        x0, x1, b0, b1 = stack.pop()
        if op == 'g':
            m = (b0+b1)/2
            stack.extend([(x0, x1, m, b1), (x0, x1, b0, m)])
        elif op == 'r':
            m = (x0+x1)/2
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
    require(largest+1e-8 < goal, f'{kind} upper bound {largest} at loss {ell}')
    return largest, count


def check_achieved(row, d0, ell, kind):
    point = row['working_point']
    b, r = d0*row['g_upper_au'], point['r']
    close(b, point['beta_lab'])
    close(row['g_upper_au'], point['g_au'])
    close(row['V_at_upper_g'], point['V_eff_lam3'], absolute=1e-20)
    x, eta = exp(-2*r), 1-ell
    close(point['delta_sq'], b*exp(r))
    close(point['nu'], sqrt((ell+eta*x)*(ell+eta/x)))
    # Convert volume in SI lengths as an independent unit check.
    for side in ('lower', 'upper'):
        g = row['g_'+side+'_au']
        vol = 2*pi*.057*(5.29177210543e-11/800e-9)**3/g**2
        close(vol, row['V_at_'+side+'_g'], absolute=1e-20)
    if kind == 'EN':
        value, hi = en_corners(ell, x, x, b, b)
        require(hi-value < 1e-8, 'wide EN check')
        require(value > .1+1e-8, 'EN target missed')
    else:
        # Use the measured parity integral at the reported lab beta.
        A, B = eta*x+ell, eta/x+ell
        p0 = sqrt(2)*point['parity_beta_im']
        x0, p, x1, pm = point['scaled_settings']
        require(x0 == x1 == 0 and p == -pm, 'parity pair')
        close(p0, p*sqrt(B))
        v = sqrt(2*eta)*b/(B*x)
        h = 2*ell*b*b/(eta+ell*x)
        value = 2*exp(-h-p0*p0/B)*(abs(cos(2*v*p0))+abs(sin(2*v*p0)))/sqrt(A*B)
        require(value > 2.05+1e-8, 'CHSH target missed')
    close(value, point['achieved'], absolute=5e-10)


def check_thresholds(data):
    covers = read("threshold_covers")
    phase = data["feasibility_phase_map"]
    d0 = data['disp_coeff_ncyc10']
    require(len(covers) == len(phase) == 7, 'missing threshold rows')
    close(d0, 47.32157648159591)
    total = 0
    for cover, row, ell in zip(covers, phase, [1e-4, .001, .01, .05, .1, .3, .5]):
        require(ell == row['loss'] == cover['loss'], 'loss mismatch')
        for kind in ('EN', 'CHSH'):
            th = row[kind]
            if kind == 'CHSH' and ell == .5:
                require(th['g_upper_au'] is None, 'spurious 50% CHSH point')
                check_cover(kind, ell, 0., cover[kind])
                print('  50% CHSH  <= 2 by symmetric extension')
                continue
            close(th['g_lower_au']/th['g_upper_au'], .998)
            check_achieved(th, d0, ell, kind)
            hi, leaves = check_cover(kind, ell, d0*th['g_lower_au'], cover[kind])
            close(hi, th['exclusion_max'], absolute=5e-9)
            total += leaves
            print(f'  {ell:7.4g} {kind:<5s} upper at/below g- {hi:.10f}, '
                  f'value at g+ {th["working_point"]["achieved"]:.10f}, {leaves} boxes')
        b = d0*row['g_min_EN01_coherent_au']
        close(en_corners(ell, 1., 1., b, b)[0], .10)
    print(f'Replayed {total} boxes and all reported working points.')


def check_old(data):
    """Recheck the former couplings at their reported r, then over r in [0,4]."""
    old = data['old_couplings_diagnostic']
    cases = [(.01, 8.31e-5, 2.50e-4), (.05, 1.90e-4, 5.70e-4)]
    require(len(old) == len(cases), 'missing original couplings')
    count = 0
    for row, (ell, g_e, g_c) in zip(old, cases):
        require(row['loss'] == ell and row['domain'] == [0., 4.], 'old comparison range')
        for kind, g, goal in [('EN', g_e, .10), ('CHSH', g_c, 2.05)]:
            value = row[kind+'_found']
            close(row['old_g_'+kind+'_au'], g, absolute=0.)
            b = data['disp_coeff_ncyc10']*g
            r = row['r_'+kind]
            require(0 <= r <= 4., 'squeezing outside the old search range')
            eta, x = 1-ell, exp(-2*r)
            if kind == 'EN':
                low, high = en_corners(ell, x, x, b, b)
                require(high-low < 1e-9, 'old coupling oscillator cutoff')
                close(value, low)
            else:
                # Reconstruct the symmetric pair from its stationary phase.
                nu = sqrt((ell+eta*x)*(ell+eta/x))
                q2 = 2*eta*b*b/(x*(eta+ell*x))
                h = 2*ell*b*b/(eta+ell*x)
                angle, _ = bisect(lambda u: 2*q2*tan(pi/4-u)-u, 0., pi/4, 65)
                bell = 2*exp(-h-angle*angle/(4*q2))*(cos(angle)+sin(angle))/nu
                close(value, bell)
            cert = row['upper_checks'][kind]
            hi, n = check_cover(kind, ell, b, cert, r_max=4., goal=value+2e-5)
            count += n
            close(hi, cert['max_upper'], absolute=5e-9)
            require(value <= hi < min(value+2e-5, goal), 'old coupling comparison')
    print(f'Replayed {count} boxes for the four original coupling comparisons.')


def check_sweep(data):
    """Recompute the observables for every listed loss and input squeezing."""
    rows = data['loss_sweep']
    expected = {(r, ell) for r in (10.4, 3., 2., 1., 0.)
                for ell in (0., 1e-8, 1e-6, 1e-4, .01, .05, .10, .30)}
    require(len(rows) == len(expected) and {(v['r'], v['loss']) for v in rows} == expected,
            'missing parameters in loss sweep')
    for v in rows:
        ell, r, b = v['loss'], v['r'], v['beta_lab']
        eta, s = 1-ell, exp(-r)
        A, B = eta*s*s+ell, eta/(s*s)+ell
        nu = sqrt(A*B)
        close(nu, v['nu'])
        close(v['eta'], eta)
        close(b/s, .6)
        close(v['implied_g_au']*data['disp_coeff_ncyc10'], b)
        # For the strongly squeezed cases the independent compression and
        # Decimal checks are in check_loss. Use the Gram factor elsewhere.
        if r != 10.4 or ell < 1e-6:
            lo, hi = en_corners(ell, s*s, s*s, b, b)
            close(lo, v['E_N'], absolute=1e-11)
            require(hi-lo < 1e-9, 'wide oscillator check in sweep')
        elif ell > 1e-6:
            lo, hi = analytic_interval(ell)
            close((lo+hi)/2, v['E_N'], tol=1e-12, absolute=0.)
        # Quadrature conditional variances from the branch means and overlap.
        a = sqrt(2*eta)*b
        f = a*exp(-2*(b/s)**2)/(s*s)
        close(A*(B-2*f**2), v['M_CVQ'])
        # Evaluate both parities at the saved displacements.
        d = a/sqrt(A)
        shift_p = a/(B*s*s)
        h = 2*b*b/(s*s)-B*shift_p**2
        vectors = []
        for x, p in np.reshape(v['settings'], (2, 2)):
            angle = 2*shift_p*p*sqrt(B)
            z = .5*(exp(-(x-d)**2)-exp(-(x+d)**2))
            k = exp(-h-x*x)
            vectors.append(exp(-p*p)/nu*np.array([k*cos(angle), k*sin(angle), z]))
        u, w = vectors
        bell = np.linalg.norm(u+w)+np.linalg.norm(u-w)
        close(bell, v['B_CHSH'])
        hi = parity_envelope(ell, r, r, b, b)
        close(hi, v['B_CHSH_upper'])
        require(bell <= hi+1e-11, 'parity envelope in sweep')
        if r == 10.4 and ell >= 1e-6:
            require(hi < 2. and v['M_CVQ'] >= 1., 'measurement test at high r')
        # The maximum of the difference of the diagonal Gaussians occurs
        # at the unique positive root of x tanh(2 d x) = d.
        x, _ = bisect(lambda y: d-y*tanh(2*d*y), 0., d+1.)
        close(exp(-(x-d)**2)*(-expm1(-4*x*d))/nu, v['B_sigz_only'], absolute=1e-15)
    print(f'Checked all {len(rows)} fixed-separation rows and parity settings.')


def check_summary(data):
    """Check the numerical summary against the underlying datasets."""
    report = json.loads((DATA.parent/'result.json').read_text())
    require(report['verdict'] == 'partial', 'scope of conclusion')
    close(report['coupling_convention']['d0'], data['disp_coeff_ncyc10'])
    points = report['two_branch_loss']
    close(points['r'], 10.4)
    close(points['delta_sq'], .6)
    require([v['loss'] for v in points['values']] == [0., 1e-6, .01, .05], 'loss list')
    for v in points['values']:
        ref = next(x for x in data['loss_sweep'] if x['r'] == 10.4 and x['loss'] == v['loss'])
        for a, b in [('E_N', 'E_N'), ('lower', 'E_N_lower'), ('upper', 'E_N_upper'),
                     ('M_CVQ', 'M_CVQ'), ('CHSH', 'B_CHSH')]:
            close(v[a], ref[b], tol=1e-10, absolute=1e-16)
        require(v['method'] == ref['method'], 'loss method')
    brackets = report['coupling_brackets']
    require({(v['loss'], v['observable']) for v in brackets} ==
            {(e, k) for e in (.01, .05) for k in ('EN', 'CHSH')}, 'coupling summary')
    for v in brackets:
        ref = next(x for x in data['feasibility_phase_map'] if x['loss'] == v['loss'])
        row = ref[v['observable']]
        for a, b in [('target', 'goal'), ('g_lower', 'g_lower_au'), ('g_upper', 'g_upper_au'),
                     ('V_eff_lam3_at_g_upper', 'V_at_upper_g')]:
            close(v[a], row[b], absolute=1e-18)
        close(v['r_at_g_upper'], row['working_point']['r'])
        close(v['attained'], row['working_point']['achieved'])
    print('Numerical summary matches the data.')


def check_loss(data):
    kv = data['kernel_verification']
    require(kv['ker_err'] < 1e-8 and kv['parity_err'] < 1e-12, 'Kraus check')
    conv = data['high_r_convergence']
    g = {(row['n_sig'], row['N_x']): row for row in conv['grid']}
    require(g[5.5, 80]['legacy_clipped'] == 0, 'legacy clipping')
    close(g[5.5, 240]['legacy_clipped'], .0037444389444, absolute=2e-12)
    close(g[5.5, 400]['legacy_clipped'], .0038265163203, absolute=2e-12)
    rows = [r for r in data['loss_sweep'] if r['r'] == 10.4]
    require(len(rows) == 8 and all(r['E_N'] > 0 for r in rows), 'missing residuals')
    x, b = exp(-20.8), .6*exp(-10.4)
    for row in rows:
        ell = row["loss"]
        if ell == 0:
            close(row['E_N'], log2(1+sqrt(1-exp(-4*.6**2))))
            continue
        a, z = analytic_interval(ell)
        for val, check in zip(row['Gaussian_bounds'], [a, z]):
            close(val, check, tol=2e-13, absolute=0.)
        require(0 < a <= row['E_N'] <= z, 'Gaussian interval')
        if ell == 1e-6:
            lo, hi = en_corners(ell, x, x, b, b, levels=1152)
            close(lo, row['E_N'], absolute=5e-13)
            require(hi-lo < 1e-10, 'thermal residual')
            for key in [(8.5, 1120), (10., 1280)]:
                close(g[key]['E_N'], lo, absolute=1e-12)
            print(f'  Thermal and grid agreement at 1e-6 loss, E_N={lo:.12f}')
            # Counterexample to using contrast alone, Sec. 3.4.
            d = b*sqrt((1-ell)/((1-ell)*x+ell))
            pure = log2(1+sqrt(-expm1(-4*d*d)))
            close(pure, en_corners(0., 1., 1., d, d)[0])
            print(f'  Pure comparison at the same contrast, d_eff={d:.9f}, E_N={pure:.9f}')
        if ell in (.01, .05):
            print(f'  {100*ell:g}% analytic bounds [{a:.12g}, {z:.12g}]')
    check_old(data)
    for case in data['threshold_cross_checks']:
        ell = case['loss']
        th = next(r for r in data['feasibility_phase_map'] if r["loss"] == ell)
        point_e, point_b = (th[q]['working_point'] for q in ("EN", "CHSH"))
        for grid in case['EN_point_grid'][-2:]:
            close(grid['E_N'], point_e['achieved'], absolute=2e-11)
        for fock in case['CHSH_point_lab_fock'][-2:]:
            close(fock['B_CHSH'], point_b['achieved'], tol=0, absolute=1e-10)
            close(fock['E_N'], case['CHSH_point_thermal_EN'], tol=0, absolute=1e-10)
        fixed = case['EN_at_fixed_r4']
        b4 = fixed['g_au']*data['disp_coeff_ncyc10']
        x4 = exp(-8.)
        lo, hi = en_corners(ell, x4, x4, b4, b4)
        require(lo > .1 and hi-lo < 1e-8, 'fixed r=4 example')
        close(lo, fixed['achieved'])
        close(lo, fixed['grid']['E_N'])
    print('High-squeezing and original-coupling checks passed.')


def check_other_models():
    tdse = read('tdse_single_mode')
    for row in tdse['single_photon']+tdse['two_photon']:
        close(sum(row[k] for k in ('P_g', 'P_exc_bnd', 'P_ion')), 1., tol=1e-9)
        require(0 <= row['w_gc_capture'] <= 1.00000001, 'g,c filter')
        require(0 <= row['w_pm_capture'] <= 1.00000001, 'continuum filter')
    spdc = read('tmsv_biphoton_protocol')
    point = next(r for r in spdc['spdc_sweep'] if r['eta_i'] == .005 and r['lam'] == .1)
    ctrl = spdc['spdc_matched_dephasing']
    close(point['P_coinc'], ctrl['P_coinc'])
    require(point['rho_diag'] == ctrl['rho_diag'], 'different matched diagonals')
    for row in spdc['spdc_sweep'] + [ctrl, spdc['spdc_classical_control']]:
        a, b, c, d = row['rho_diag']
        close(a+b+c+d, 1.)
        t = 2*row['rho_offdiag_12']
        require(t*t <= 4*b*c+1e-12, 'unphysical coincidence block')
        # X state has correlation matrix diag(t,t,a-b-c+d).
        score = 2*sqrt(t*t+max(t*t,(a-b-c+d)**2))
        close(row['B_CHSH'], score)
        neg = max(0., sqrt((a-d)**2+t*t)-a-d)
        close(row['E_N'], log2(1+neg))
    # Check the explicit analyzers in Sec. 5.3 on the noisy state and
    # with the very same analyzers after deleting its coherence.
    a, b, c, d = point['rho_diag']
    t, z = 2*point['rho_offdiag_12'], a-b-c+d
    sx, sz = np.array([[0., 1.], [1., 0.]]), np.diag([1., -1.])
    b0, b1 = [(z*sz+u*t*sx)/sqrt(t*t+z*z) for u in (1., -1.)]
    bell = np.kron(sz, b0+b1)+np.kron(sx, b0-b1)
    dephased = np.diag(ctrl['rho_diag'])
    state = dephased.copy()
    state[1, 2] = state[2, 1] = t/2
    signal, control = np.trace(state@bell), np.trace(dephased@bell)
    close(signal, point['B_CHSH'])
    require(control <= ctrl['B_CHSH'] <= 2., 'matched Bell control')
    print(f'  Fixed analyzer CHSH {signal:.9f}, dephased {control:.9f}, '
          f'dephased optimum {ctrl["B_CHSH"]:.9f}')
    print('Finite-grid probability, matched control and conditional CHSH checks passed.')


if __name__ == '__main__':
    dati = read('dati_squeezed_loss')
    check_loss(dati)
    check_sweep(dati)
    check_thresholds(dati)
    check_other_models()
    check_summary(dati)
