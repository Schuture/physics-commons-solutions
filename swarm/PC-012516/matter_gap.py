"""Trace the T=4 real-pair interval, independently of the Fourier calculation.

The local boundary at fixed w, the moving endpoints at fixed g, the condition
for net growth and the condition for a unique leading real mode are distinct.
Only the branch reached from the indicated lossless gap is studied.
"""
import numpy as np
from scipy.linalg import expm_frechet
from scipy.optimize import brentq, least_squares, minimize_scalar, root
from lorentz_cell import Gamma_4x4, M_lorentz_cell

XTOL = 2e-13
EYE = np.eye(4)
GRID_STEP = .0025


def cell(w, g):
    return M_lorentz_cell(w, 1.5, 2.5, 2., 2., g)


def damping_slopes(w):
    """First-order Floquet damping weights in Eq. (3.6), evaluated at g=0."""
    dG = np.diag([0., 0., 0., -1.])
    A, dA = expm_frechet(Gamma_4x4(w, 2.5, 0.), dG)
    B, dB = expm_frechet(2*Gamma_4x4(w, 1.5, 0.), 2*dG)
    lam, R = np.linalg.eig(A @ B @ A)
    dM = dA @ B @ A + A @ dB @ A + A @ B @ dA
    order = np.argsort(abs(lam))[::-1]
    deriv = np.diag(np.linalg.solve(R, dM @ R))
    f = -.5 * (deriv / lam).real[order]  # -2/T for T=4
    if max(abs(f[0]-f[3]), abs(f[1]-f[2]), abs(f[0]+f[1]-1.)) > 1.e-8:
        raise ArithmeticError("reversal or determinant slope check failed")
    return float(f[0]), float(f[1])


def discriminant(ev):
    """Quartic discriminant. Negative iff two simple real roots and one pair."""
    a, b, c, d = ev
    return float((((a-b)*(a-c)*(a-d)*(b-c)*(b-d)*(c-d))**2).real)


def disc(w, g):
    return discriminant(np.linalg.eigvals(cell(w, g)))


def modes(w, g, at_edge=False):
    """Inside the selected interval there are two *negative* real roots."""
    ev = np.linalg.eigvals(cell(w, g))
    ii = np.argsort(abs(ev.imag))
    pair, prop = ev[ii[:2]], ev[ii[2:]]
    if np.max(pair.real) >= 0 or min(abs(prop.imag)) < .01:
        raise ValueError("unexpected branch")
    if not at_edge and np.any(abs(pair.imag) > 2e-7):
        raise ValueError(f"(w,g)=({w},{g}) outside real-pair interval")
    # At coalescence use the smooth arithmetic mean to avoid sqrt(roundoff).
    r = -pair.real.mean() if at_edge else -pair.real.min()
    q = abs(prop[0])
    return float(r), float(q)


def dominance(w, g):
    r, q = modes(w, g)
    return r - q


def growth_det(w, g):
    # The negative multiplier that ceases to grow is -1 at the transition.
    return float(np.linalg.det(cell(w, g) + EYE))


def _first_crossing(points, values, function):
    """Refine the first sampled sign change from positive to nonpositive."""
    for i in range(1, len(points)):
        if values[i] <= 0:
            a, b = points[i-1], points[i]
            # At a coalescence replace the noisy root by the limiting value.
            def bounded(x):
                return values[i] if x == b else function(x)
            return float(brentq(bounded, a, b, xtol=XTOL))
    return None


def fixed_w(w, step=GRID_STEP):
    """Follow from g=0 until first loss of the real pair, at fixed w."""
    gs, grow, dom = [], [], []
    for g in np.arange(0., .4 + step / 2, step):
        ev = np.linalg.eigvals(cell(w, g))
        if discriminant(ev) >= 0:
            break
        real = ev[ev.imag == 0].real
        nonreal = ev[ev.imag != 0]
        if len(real) != 2 or real.max() >= 0 or abs(nonreal[0].imag) < .01:
            raise ValueError(f"wrong gap at {(w, g)}")
        r, q = -real.min(), abs(nonreal[0])
        gs.append(float(g))
        grow.append(float(r - 1))
        dom.append(float(r - q))
    else:
        raise ValueError("local closing was not bracketed")
    if not gs or min(grow[0], dom[0]) <= 0:
        raise ValueError(f"w={w} outside the lossless gap")

    gc = float(brentq(lambda x: disc(w, x), gs[-1], g, xtol=XTOL))
    rc, qc = modes(w, gc, at_edge=True)

    def coarse(margins):
        return next((x for x, v in zip(gs, margins) if v <= 0.), None)

    # Include the last fraction of a mesh step. This catches a very narrow
    # crossover just below the real-pair boundary around w=0.7998.
    gg = _first_crossing(gs + [gc], grow + [rc - 1.],
                         lambda x: modes(w, x)[0] - 1.)
    gd = _first_crossing(gs + [gc], dom + [rc - qc],
                         lambda x: dominance(w, x))
    if gg is None or abs(growth_det(w, gg)) > 1.e-9:
        raise ValueError("growth crossing failed its determinant check")
    if gd is not None and abs(dominance(w, gd)) > 1.e-7:
        raise ValueError("dominance crossing residual is too large")
    f_gap, f_prop = damping_slopes(w)
    return dict(w=float(w), g_grow=gg, g_dom=gd, g_close=gc,
                f_gap=f_gap, f_companion=f_prop,
                dom_status="crossing" if gd is not None else "leading_to_edge_on_scan",
                g_grow_grid=coarse(grow), g_dom_grid=coarse(dom), g_close_grid=float(g),
                r_gap_at_zero=grow[0]+1, r_gap_at_close=rc, q_at_close=qc,
                min_dom_margin_sampled=min(min(dom), rc-qc),
                r_at_dom=modes(w, gd)[0] if gd is not None else None)


def moving_edges(g):
    """Isolate both edges in w even when the interval is much narrower than 0.001."""
    def f(w):
        return disc(w, g)
    # Seed a local minimization. A mesh alone misses the gap at g=0.43.
    mesh = np.linspace(.60, .86, 131)
    i = int(np.argmin([f(w) for w in mesh]))
    if i == 0 or i == len(mesh)-1:
        raise RuntimeError("seed near search boundary")
    m = minimize_scalar(f, bounds=(mesh[i-1], mesh[i+1]), method="bounded",
                        options={"xatol": 1.e-14})
    if not m.success or m.fun >= 0 or f(.60) <= 0 or f(.86) <= 0:
        raise ValueError(f"interval not resolved at g={g}")
    lo = float(brentq(f, .60, m.x, xtol=XTOL))
    hi = float(brentq(f, m.x, .86, xtol=XTOL))
    modes((lo+hi)/2, g)
    return lo, hi


def at_fixed_g(g):
    """Moving endpoints, plus the resolved subintervals of growth and dominance."""
    lo, hi = moving_edges(g)
    grow_lo = grow_hi = None
    if g == 0:
        grow_lo, grow_hi = lo, hi
        wd = lo
    else:
        # A minimum below zero brackets the region containing a root below -1.
        def f(w):
            return growth_det(w, g)
        m = minimize_scalar(f, method="bounded", bounds=(lo, hi),
                            options={"xatol": 1.e-13})
        if m.fun < 0:
            grow_lo = float(brentq(f, lo, m.x, xtol=XTOL))
            grow_hi = float(brentq(f, m.x, hi, xtol=XTOL))
        r, q = modes(lo, g, at_edge=True)
        ru, qu = modes(hi, g, at_edge=True)
        if ru <= qu:
            raise ValueError("unexpected ordering at upper endpoint")
        if r >= q:
            wd = lo
        else:
            def margin(w):
                if w == lo:
                    return r - q
                if w == hi:
                    return ru - qu
                return dominance(w, g)
            wd = float(brentq(margin, lo, hi, xtol=XTOL))
    return dict(g=float(g), w_lower=lo, w_upper=hi, width=hi-lo,
                w_growth_lower=grow_lo, w_growth_upper=grow_hi,
                w_dominance_lower=wd, w_dominance_upper=hi)


def special_points():
    """Independent equations for three distinct features of the T=4 interval."""
    # Simultaneous coalescence and equality of the real and conjugate radii.
    # det(M)=exp(-4g), so a double negative root must be -exp(-g).
    def coincident(x):
        w, g = x
        mat = np.exp(g)*cell(w, g) + EYE
        # p(-1)=p'(-1)=0 for the scaled matrix (up to signs).
        derivative = sum(np.linalg.det(np.delete(np.delete(mat, j, 0), j, 1))
                         for j in range(4))
        return [np.linalg.det(mat), derivative]

    co = root(coincident, [.8, .37], tol=1.e-11)
    if not co.success or max(abs(co.fun)) > 1.e-9:
        raise RuntimeError("simultaneous condition failed")
    # The maximum of g_grow(w) is internal. Bracket around the scan maximum.
    def neg_threshold(w):
        return -brentq(lambda g: growth_det(w, g), 0., .25, xtol=XTOL)
    mx = minimize_scalar(neg_threshold, method="bounded", bounds=(.77, .81),
                         options={"xatol": 1.e-13})

    # A moving pair of edges can meet at a two-eigenvector degeneracy. Test
    # rank(M + r I)=2 via the Schur complement of its leading 2 x 2 block.
    def schur(x):
        w, g, r = x
        A = cell(w, g) + r*EYE
        return (A[2:, 2:] - A[2:, :2] @ np.linalg.solve(A[:2, :2], A[:2, 2:])).ravel()

    meet = least_squares(schur, [.853, .431, .843], xtol=1.e-14, ftol=1.e-14, gtol=1.e-14)
    if not meet.success or max(abs(meet.fun)) > 1.e-10:
        raise RuntimeError("moving-edge meeting failed")
    w, g, r = meet.x
    sv = np.linalg.svd(cell(w, g) + r*EYE, compute_uv=False)
    return dict(dominance_meets_close=dict(w=float(co.x[0]), g=float(co.x[1]),
                                          residual=float(max(abs(co.fun)))),
                growth_maximum=dict(w=float(mx.x), g=float(-mx.fun)),
                moving_edges_meet=dict(w=float(w), g=float(g), radius=float(r),
                                       singular_values=sv.tolist(),
                                       schur_residual=float(max(abs(meet.fun)))))


def benchmark_gap():
    """Tables over the whole initial momentum interval and over loss."""
    lossless = moving_edges(0.)
    ws = np.unique(np.r_[np.arange(1229, 1661)/2000, .61417, .6142, .79975,
                        .79979, .79980, .7999, .8301, .8302, .83023])
    if not (lossless[0] < ws.min() and ws.max() < lossless[1]):
        raise ValueError("momentum grid outside interval")
    fixed = [fixed_w(w) for w in ws]
    gs = np.unique(np.r_[np.arange(173)/400, .431, .4311, .43112, .431124,
                         .431125, .43113, .43115, .4312, .432, .435, .44])
    moving = [at_fixed_g(g) for g in gs]
    landmarks = special_points()
    print("  Lossless edges:", lossless)
    for row in fixed:
        if row["w"] in (.615, .622, .749, .7998, .800, .83):
            print("  w, g_grow, g_dom, g_close:", *(row[k] for k in
                                                    ("w", "g_grow", "g_dom", "g_close")))
    print("  Landmarks:", landmarks)
    return dict(lossless_edges=list(lossless), g_step=GRID_STEP, landmarks=landmarks,
                fixed_w=fixed, fixed_g=moving)
