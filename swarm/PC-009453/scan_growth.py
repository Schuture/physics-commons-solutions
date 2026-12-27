#!/usr/bin/env python3
"""Growth-rate scan for PC-009453. Normalized c=omega_1=1.

The cone solves propose finite Foster sums and dual weights. The results can be
checked independently of the optimizer using the saved coefficients.
"""
import csv
import json
from pathlib import Path
import time

import clarabel as cb
import numpy as np
from scipy import sparse
from scipy.optimize import minimize_scalar, root

HERE = Path(__file__).resolve().parent
SETTINGS = cb.DefaultSettings()
SETTINGS.verbose = False
SETTINGS.max_threads = 1
SETTINGS.tol_gap_abs = 2e-10
SETTINGS.tol_gap_rel = 2e-10
SETTINGS.tol_feas = 2e-10


def basis(s, t, p2):
    """Positive multiples of Foster kernels, compactified by t=Om^2/(p2+Om^2).

    t=0 gives 1/s, t=1 gives s/p2. Matrices are indexed by carrier then pole.
    """
    s = np.asarray(s).reshape(-1, 1)
    t = np.asarray(t).reshape(1, -1)
    return s / (s*s*(1-t) + p2*t)


def socp(s, poles, p2, center, rad, d=None):
    """Faraday: maximize coefficient of 1/s at fixed radius.
    Sheet: minimize necessary disk radius at fixed spacer thickness d.
    """
    B = basis(s, poles, p2)
    n, m = B.shape
    sheet = d is not None
    size = m + int(sheet)
    # Standard form: Ax + slack = b. Each block of slack is
    # (radius, real(Y)-center, imag(Y)), followed by nonnegative weights.
    A = np.zeros((3*n+m, size))
    b = np.zeros(3*n+m)
    cost = np.zeros(size)
    A[1:3*n:3, :m] = -B.real
    A[2:3*n:3, :m] = -B.imag
    A[3*n:, :m] = -np.eye(m)
    b[1:3*n:3] = -center
    if sheet:
        base = 1/np.tanh(s*d)
        b[1:3*n:3] += base.real
        b[2:3*n:3] = base.imag
        A[:3*n:3, m] = -1.
        cost[m] = 1.
    else:
        b[:3*n:3] = rad
        cost[0] = -1.
    cones = [cb.SecondOrderConeT(3) for _ in s] + [cb.NonnegativeConeT(m)]
    sol = cb.DefaultSolver(sparse.csc_matrix((size, size)), cost,
                           sparse.csc_matrix(A), b, cones, SETTINGS).solve()
    if str(sol.status) not in ('Solved', 'AlmostSolved', 'InsufficientProgress'):
        raise ArithmeticError(str(sol.status))
    coefs = np.maximum(0., np.array(sol.x[:m]))
    z = np.array(sol.z[:3*n]).reshape(-1, 3)
    q = -z[:, 1] - 1j*z[:, 2]
    return coefs, q, sol.obj_val


def extrema(f, left, right, count, level):
    """Find small local minima including endpoints. Used only to add cuts."""
    grid = np.linspace(left, right, count)
    val = f(grid)
    idx, = np.nonzero((val[1:-1] <= val[:-2]) & (val[1:-1] <= val[2:]) &
                      (val[1:-1] < level))
    x = [left, right]
    v = [val[0], val[-1]]
    for i in idx+1:
        out = minimize_scalar(lambda t: f(t).item(), bounds=(grid[i-1], grid[i+1]),
                              method="bounded", options={"xatol": 1.e-12})
        x.append(out.x)
        v.append(out.fun)
    return np.asarray(x), np.asarray(v)


def grow(grid, new):
    needed = [x for x in new if np.min(np.abs(grid-x)) > 1e-8]
    return np.sort(np.r_[grid, needed])


def project(nodes, grid, mass, threshold):
    """Initialize one weight per nearby extremum from the exchange solution."""
    idx = np.argmin(np.abs(grid[:, None]-nodes[None, :]), axis=1)
    weights = np.bincount(idx, weights=mass, minlength=len(nodes))
    keep = weights > threshold
    wmean = np.bincount(idx, weights=mass*grid, minlength=len(nodes))
    good = keep & (nodes > nodes[0]) & (nodes < nodes[-1])
    nodes[good] = wmean[good]/weights[good]
    return nodes[keep], weights[keep]


def polish(sigma, w2, center, radius, poles, a, w, q, tc, wc, d):
    """Optional compression and local refinement, never a feasibility test.

    At an interior carrier the disk error is stationary. At an interior pole
    both the dual kernel and its derivative vanish. Solve these equations on
    the proposed support, then recheck away from the support.
    """
    tc, u = project(np.sort(tc), poles, a, 1e-5)
    wc, v = project(np.sort(wc), w, np.abs(q), 1e-5)
    it = (tc > 0.) & (tc < 1.)
    iw = (wc > 1.) & (wc < w2)
    if not len(wc) or not len(tc) or (d is None and tc[0] != 0.):
        return None
    x0 = np.r_[u, v, tc[it], wc[iw]]
    if d is not None:
        x0 = np.append(x0, d)
    slices = np.cumsum([len(u), len(v), it.sum(), iw.sum()])

    def residual(x, unpack=False):
        aa, vv, tt, ww, dd = np.split(x, slices)
        t, f = tc.copy(), wc.copy()
        t[it], f[iw] = tt, ww
        s = sigma + 1j*f
        B = basis(s, t, w2)
        Y = B @ aa
        B_s = B/s[:, None] - 2*B**2*(1-t)
        Y_s = B_s @ aa
        if len(dd):
            Y += 1/np.tanh(dd[0]*s)
            Y_s -= dd[0]/np.sinh(dd[0]*s)**2
        e = (Y-center)/radius
        qq = vv*e
        if unpack:
            return t, aa, f, qq, dd[0] if len(dd) else None
        station = (qq.conj() @ B).real
        if not len(dd):
            station[0] -= 1
        B_t = B[:, it]**2 * (s - w2/s)[:, None]
        return np.r_[np.abs(e)**2-1, (e.conj()*Y_s).imag[iw], station,
                     (qq.conj() @ B_t).real, [vv.sum()-1] if len(dd) else []]

    with np.errstate(all='ignore'):
        ans = root(residual, x0, options={'xtol': 5.e-12, 'maxfev': 10*len(x0)+50})
        if not np.max(np.abs(residual(ans.x))) < 1.e-10:
            return None
        t, aa, f, qq, dd = residual(ans.x, unpack=True)
    if not (min(aa) >= 0 and min(t) >= 0 and max(t) <= 1 and
            min(f) >= 1 and max(f) <= w2 and np.all(np.diff(t) > 0) and
            np.all(np.diff(f) > 0) and (dd is None or dd > 0)):
        return None
    return t, aa, f, qq, dd


def optimize(sigma, w2, eps, start_d=None, *, margin=3e-8, verbose=False):
    """Alternate cone solves with pole and carrier exchange.

    For sheets use the radius multiplier to estimate a thickness step, restricted
    to the search interval. Only an explicit feasible construction is needed.
    """
    center = (1+eps)/(1-eps)
    r = 2*np.sqrt(eps)/(1-eps)
    p2 = w2
    om = np.linspace(.45, 1.4*w2, max(12, int(5*(w2-1)/sigma)))
    poles = np.r_[0., om**2/(om**2+p2), 1.]
    w = np.linspace(1., w2, max(7, int(2*(w2-1)/sigma)+1))
    dv = abs(np.log(eps))/(4*sigma)
    d = start_d
    for it in range(24):
        s = sigma + 1j*w
        a, q, val = socp(s, poles, p2, center, r-margin, d)
        # Insert carriers where the disk is most nearly violated.
        def slack(freq):
            z = sigma + 1j*np.asarray(freq)
            y = basis(z, poles, p2) @ a
            if d is not None:
                y += 1/np.tanh(d*z)
            return r - np.abs(y-center)

        # Insert poles where the dual condition is most nearly violated.
        def psi(t):
            return (q.conj() @ basis(s, t, p2)).real

        wc, slack_min = extrema(slack, 1., w2, 513, margin + max(0., val-r) + .002)
        tc, psi_min = extrema(psi, 0., 1., 1025, .01)
        if verbose:
            print(it, len(w), len(poles), d, val, slack_min.min(), psi_min.min())
        rad_diff = val - (r-margin) if d is not None else 0.
        good_w = min(slack_min) + rad_diff >= margin * .5
        good_t = min(psi_min) >= -1.e-8
        if it >= 2 and it % 2 == 0 or good_w and good_t:
            refined = polish(sigma, w2, center, r-margin, poles, a, w, q, tc, wc, d)
            if refined is not None:
                original = poles, a, w, q, d, s
                poles, a, w, q, d = refined
                s = sigma + 1j*w
                _, sl = extrema(slack, 1., w2, 1025, .001)
                tp, ps = extrema(psi, 0., 1., 2049, .01)
                if min(sl) > .8*margin and min(ps) > -3e-7 and (
                        start_d is None or start_d <= d <= dv):
                    tc, psi_min = tp, ps
                    if verbose:
                        print('polished', len(w), len(poles), d, sl.min(), ps.min())
                    break
                poles, a, w, q, d, s = original
        if good_w and good_t and abs(rad_diff) < 4.e-9:
            break
        w = grow(w, wc[slack_min + rad_diff < margin - 1.e-9])
        poles = grow(poles, tc[psi_min < -1.e-9])
        if d is not None and abs(rad_diff) > 1.e-10:
            # The dual weights give a derivative of the required disk radius.
            slope = np.vdot(q, -s/np.sinh(d*s)**2).real
            dn = d - rad_diff/slope if slope < -1.e-9 else .5*(d+dv)
            if dn >= dv and d >= dv - 1.e-8 and good_t and good_w:
                return {"d": dv, "poles": [], "w": [], "vacuum": True}
            d = max(start_d, min(dn, dv))
    else:
        raise ArithmeticError(f"exchange failed: sigma={sigma} w2={w2} eps={eps} d0={start_d}")
    if d is None:
        d = 1./a[0]
        # Add positive real weight to protect the kernel sign after rounding.
        # Where necessary, choose a carrier responsive to the offending pole.
        if min(psi_min) < -1e-10:
            t_bad = tc[np.argmin(psi_min)]
            j = np.argmax(basis(s, t_bad, p2).real)
            def relative_psi(t):
                return psi(t)/basis(s[j], t, p2).real.ravel()
            _, err = extrema(relative_psi, 0., 1., 4097, .001)
            q[j] += max(0., -min(err))*1.01
        q[0] += 1e-9 / min((1/s[0]).real, sigma/p2)
    return dict(d=float(d), poles=[[float(t), float(x)] for t, x in zip(poles, a) if x > 0.],
                w=[[float(f), float(z.real), float(z.imag)] for f, z in zip(w, q)], vacuum=False)


def dual_ratio(witness, sigma, eps):
    f, qr, qi = np.array(witness["w"]).T
    s = sigma + 1j*f
    q = qr + 1j*qi
    return np.vdot(q, 1/s).real / (((1+eps)*qr.sum() + 2*np.sqrt(eps)*np.abs(q).sum())/(1-eps))


# Rates in thousandths. The common grid covers all four coarse-grid high
# points. We extend it on the primary octave, and retain separate checks of
# the downward crossings and fast-growth bounds.
BENCHMARKS = {
    'octave_20dB': (2, .01, [(730, 770), (780, 820)], (3029, 3030)),
    'octave_10dB': (2, .10, [(660, 710)], (3130, 3131)),
    'wide_20dB': (5, .01, [(605, 655)], (1932, 1933)),
    'narrow_20dB': (1.2, .01, [(890, 930)], (7213, 7214)),
}


def grid(name):
    _, _, refined, cross = BENCHMARKS[name]
    start = 200 if name == 'octave_20dB' else 400
    rates = set(range(start, 3001, 10)) | {5000, 10000} | set(cross)
    for lo, hi in refined:
        rates.update(range(lo, hi+1))
    return [k/1000 for k in sorted(rates)]


def point(name, sigma):
    w2, eps, _, _ = BENCHMARKS[name]
    dr = abs(np.log(eps))*(1-1/w2)/(2*np.pi)
    far = optimize(sigma, w2, eps)
    lower = dual_ratio(far, sigma, eps)
    upper = far["d"]
    row = dict(benchmark=name, w1=1, w2=w2, eps=eps, sigma=sigma, d_roz=dr,
               far_lower=lower/dr, far_upper=upper/dr, far_width=(upper-lower)/dr,
               sheet_upper=None, gap_pct=None)
    witness = dict(benchmark=name, sigma=sigma, primal=far["poles"], dual=far["w"])
    if name == 'octave_20dB' and sigma <= 3:
        sheet = optimize(sigma, w2, eps, start_d=lower)
        witness["sheet_d"] = sheet["d"]
        witness["sheet"] = sheet["poles"]
        if sigma in (.753, .8, 1.):
            # Test near-optimality within the sheet class at the widest
            # bracket and the two points mentioned in the review.
            sheet["w"][0][1] += 1.e-9
            witness["sheet_dual"] = sheet["w"]
        row["sheet_upper"] = sheet["d"]/dr
        row["gap_pct"] = 100*(sheet["d"]/lower-1)
    return row, witness


def main():
    t0 = time.monotonic()
    with (HERE / 'table_growth_scan.csv').open('w', newline='') as out, \
            (HERE / 'growth_witnesses.jsonl').open('w') as coeff:
        writer = None
        for name in BENCHMARKS:
            rows = []
            for sigma in grid(name):
                row, witness = point(name, sigma)
                if writer is None:
                    writer = csv.DictWriter(out, fieldnames=list(row))
                    writer.writeheader()
                writer.writerow(row)
                rows.append(row)
                coeff.write(json.dumps(witness, allow_nan=False, separators=(',', ':'))+'\n')
                if len(rows) % 50 == 0:
                    out.flush()
                    coeff.flush()
                    print(name, len(rows), 'through', sigma, flush=True)
            print('largest sampled relaxed lower bound:', max(rows, key=lambda r: r["far_lower"]))
            if name == 'octave_20dB':
                print('widest sampled bracket:', max(rows, key=lambda r: r["gap_pct"] or 0.))
    print(f'Elapsed {time.monotonic()-t0:.1f}s')


if __name__ == '__main__':
    main()
