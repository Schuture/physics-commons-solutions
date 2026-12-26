"""Direct mixed-state threshold searches for Sec. 3.5 of PC-004000.

For each lower endpoint, recursively cover a rectangle of couplings and
squeezings.  An upper endpoint is a concrete state and (for CHSH) two
concrete parities.  See bounds.md for all bounds and assumptions.
"""
from decimal import Decimal, ROUND_CEILING
from math import asinh, exp, log, pi, sin, sqrt, tan

import numpy as np
from scipy.optimize import brentq, minimize_scalar

if __package__:
    from .mixed_loss import (Branch, chsh_at, log_negativity, phase_chsh,
                             phase_setting, thermal_en)
else:
    from mixed_loss import (Branch, chsh_at, log_negativity, phase_chsh,
                            phase_setting, thermal_en)

OMEGA = 0.057
LAMBDA = 800e-9/5.29177210543e-11  # bohr
TARGET = {"EN": 0.10, "CHSH": 2.05}
LOSSES = (1e-4, 1e-3, 1e-2, 0.05, 0.10, 0.30, 0.50)
PAD = 2e-8  # extra slack in the small-coupling exclusion checks


def upward(g, digits=5):
    """Round a positive working coupling up before any substitution tests."""
    a = Decimal(str(g))
    return float(a.quantize(Decimal(1).scaleb(a.adjusted()+1-digits), rounding=ROUND_CEILING))


def mode_volume(g):
    return (2*pi*OMEGA/g**2)/LAMBDA**3


def r_for_nu(nu, loss):
    return asinh(sqrt((nu*nu-1)/(4*loss*(1-loss))))


def _p_envelope(R, q):
    """Sup_p exp(-2p^2) [1+(R-1) sin^2(2 q p)], R >= 1."""
    if 2*(R-1)*q*q <= 1:
        return 1.0

    def f(t):
        sinc = sin(t)/t if t != 0 else 1.0
        return (R-1)*(2*q*q*sinc-sin(t/2)**2)-1
    t = brentq(f, 0, pi, xtol=1e-14)
    return exp(-2*(t/(4*q))**2)*(1+(R-1)*sin(t/2)**2)


def parity_upper(nu_lo, d_hi, q_hi, h_lo):
    """Upper bound on CHSH for *all* displaced parities in a rectangle.

    Optimize a single ellipsoid weight for sharpness. Any R>=1 is valid.
    This bounds arbitrary complex settings and arbitrary matter axes.
    """
    if q_hi == 0:
        return 2*exp(-h_lo)/nu_lo
    if d_hi*d_hi > .75:
        return sqrt(10)/nu_lo
    k2 = exp(-2*h_lo)
    m = min(.5, d_hi*d_hi)
    z = 2*m*exp(-2*m)
    # Tangent ellipsoid for the pair (0,+/-p) in the xy plane.
    R = max(1., 1/tan(2*q_hi*phase_setting(q_hi)))
    mp = k2*_p_envelope(R, q_hi)
    if R*z > mp and z < k2:
        R = brentq(lambda r: r*z-k2*_p_envelope(r, q_hi), 1., R)
        mp = k2*_p_envelope(R, q_hi)
    return 2*sqrt(max(mp, R*z)*(1+1/R))/nu_lo


def _w(b, x, loss):
    """Scaled displacement w at x=exp(-2r), including x=0."""
    eta = 1-loss
    return sqrt(2*eta)*b*(1+1/(eta+loss*x))/sqrt(eta*x+loss)


def _box_en(loss, x0, x1, b0, b1):
    # x in [x0,x1] represents exp(-2r), so r is lowest at x1.
    low = Branch(b0, -log(x1)/2, loss)
    whi = _w(b1, x0, loss)
    ans = thermal_en(low.nu, whi, low.h, tol=2e-9)
    ub = ans["E_N"]+ans["truncation_bound_EN"]
    # Only the split preference uses a heuristic. Successful leaves use
    # an upper bound valid on the entire rectangle.
    dh = 2*loss*(b1*b1-b0*b0)/(1-loss+loss*x1)
    split_g = dh > .15*(1-_w(b1, x1, loss)/whi)
    return ub, split_g, ans["levels"]


def _box_chsh(loss, r0, r1, b0, b1):
    low, high = Branch(b0, r0, loss), Branch(b1, r1, loss)
    ub = parity_upper(low.nu, high.d, high.q, low.h)
    dh = 2*loss*(b1*b1-b0*b0)/(1-loss+loss*exp(-2*r0))
    split_g = dh > (r1-r0)*min(1., 4*high.q**2)
    return ub, split_g, 0


def cover(kind, loss, b_max, r_max=None, tree=None, target=None):
    """Check the full box b in [0,b_max], r>=0, or replay a saved tree.

    The preorder string encodes a binary tree of midpoint subdivisions.
    'r' bisects the squeezing coordinate, 'g' the amplitude, '.' a leaf.
    No optimizer enters these upper bounds. They are numerical enclosures,
    with a thermal tail bound and explicit margin, not interval arithmetic.
    """
    goal = TARGET[kind] if target is None else target
    if kind == "EN":
        check = _box_en
        domain = (0. if r_max is None else exp(-2*r_max), 1.)
        tail_ub = None
    elif kind == "CHSH":
        if loss >= .5:
            if goal <= 2+PAD:
                raise ValueError("threshold too small to use the extension bound")
            return dict(tree="extension", max_upper=2., leaves=1, tail_upper=2.)
        check = _box_chsh
        if r_max is None:
            # For |v| <= sqrt(1+1/4)/nu, B <= sqrt(10)/nu.
            cutoff = r_for_nu(sqrt(10)/(goal-1e-5), loss)
            domain = (0., cutoff)
            tail_ub = goal-1e-5
        else:
            domain, tail_ub = (0., r_max), None
    else:
        raise ValueError(kind)
    boxes = [(*domain, 0., b_max, 0)]
    ops, upper = [], []
    levels = 0
    while boxes:
        x0, x1, b0, b1, depth = boxes.pop()
        if depth > 80 or len(ops) > 200000:
            raise ArithmeticError(f"unresolved rectangle {kind, loss, x0, x1, b0, b1}")
        op = tree[len(ops)] if tree is not None else None
        if op is None or op == ".":
            ub, split_g, m = check(loss, x0, x1, b0, b1)
            levels = max(levels, m)
            if op is None:
                op = "." if ub+PAD < goal else ("g" if split_g else "r")
        ops.append(op)
        if op == ".":
            if not ub+PAD < goal:
                raise ArithmeticError(f"upper bound {ub} too large")
            upper.append(ub)
        elif op == "g":
            bm = (b0+b1)/2
            boxes.extend([(x0, x1, bm, b1, depth+1), (x0, x1, b0, bm, depth+1)])
        elif op == "r":
            xm = (x0+x1)/2
            boxes.extend([(xm, x1, b0, b1, depth+1), (x0, xm, b0, b1, depth+1)])
        else:
            raise ValueError("invalid split")
    if tree is not None and len(ops) != len(tree):
        raise ValueError("unused certificate entries")
    return dict(tree="".join(ops), leaves=len(upper), max_upper=max(upper),
                max_levels=levels, tail_upper=tail_ub, domain=domain, pad=PAD)


def _scan(f, hi, count=33):
    """Scan, refine every sampled maximum including edge cells, retain endpoints."""
    x = np.linspace(0, hi, count)
    vals = [f(float(z)) for z in x]
    best = max(zip(vals, x))
    for i, v in enumerate(vals):
        if (i and vals[i-1] > v) or (i+1 < count and vals[i+1] > v):
            continue
        bounds = (x[max(0, i-1)], x[min(count-1, i+1)])
        opt = minimize_scalar(lambda z: -f(z), bounds=bounds, method="bounded",
                              options={"xatol": 5e-9})
        best = max(best, (-opt.fun, opt.x))
    return float(best[0]), float(best[1])


def mixed_en(b, r, loss, tol=1e-10):
    a = Branch(b, r, loss)
    return thermal_en(a.nu, a.w, a.h, tol=tol)["E_N"]


def _get_candidate(kind, loss, d0):
    """Find feasible upper endpoints. The separate cover tests minimality."""
    if kind == "EN":
        if loss <= .05:
            # A finite large-squeezing candidate. Its optimality is NOT
            # assumed. Test the full range independently at the lower g.
            r = r_for_nu(22, loss)
            fun = lambda b: (mixed_en(b, r, loss, tol=2e-9), r)
        else:
            fun = lambda b: _scan(lambda x: mixed_en(b, x, loss, tol=2e-9), 1.5, 17)
        b_hi = min(.07, .14*sqrt(loss))
    else:
        r_bound = r_for_nu(sqrt(10)/TARGET[kind], loss)
        fun = lambda b: _scan(lambda r: phase_chsh(Branch(b, r, loss)), r_bound)
        b_hi = min(.26, .93*sqrt(loss))
    value = TARGET[kind]
    b = brentq(lambda u: fun(u)[0]-value, 1e-9, b_hi, xtol=1e-13)
    _, r = fun(b)
    # Print the exact same g, r and p that are tested. This avoids
    # rounding a barely feasible g down across a physical threshold.
    g = upward((b/d0)*(1+1e-5))
    r = round(r, 6)
    a = Branch(g*d0, r, loss)
    info = dict(g_au=g, r=r, V_eff_lam3=mode_volume(g),
                beta_lab=a.b, delta_sq=a.b*exp(a.r), nu=a.nu)
    if kind == "EN":
        en = log_negativity(a)
        actual = en["E_N"]
        info.update(levels=en["levels"], truncation_bound_EN=en["truncation_bound_EN"])
    else:
        p = round(phase_setting(a.q), 6)
        actual = chsh_at(a, (0., p, 0., -p))
        info.update(scaled_settings=[0., p, 0., -p], parity_beta_im=p*sqrt(a.B/2))
    if actual <= value+1e-8:
        raise ArithmeticError("witness failed to reach target")
    info.update(achieved=actual)
    return info


def threshold(kind, loss, d0, relative_gap=0.002):
    """Bracket the infimum coupling, without assuming monotonicity in g."""
    if kind == "CHSH" and loss >= .5:
        return (dict(goal=TARGET[kind], g_lower_au=None, g_upper_au=None,
                     V_at_upper_g=None, V_at_lower_g=None,
                     reason="two equal-transmittance output copies imply CHSH <= 2"),
                cover(kind, loss, 0.))
    point = _get_candidate(kind, loss, d0)
    high = point["g_au"]
    low = high*(1-relative_gap)
    cert = cover(kind, loss, d0*low)
    return (dict(goal=TARGET[kind], g_lower_au=low, g_upper_au=high,
                 V_at_upper_g=mode_volume(high), V_at_lower_g=mode_volume(low),
                 working_point=point, exclusion_max=max(cert["max_upper"], cert["tail_upper"] or 0.)),
            cert)


def coherent_en(b, loss):
    """r=0 cross-check from the two pure attenuated branches."""
    k = exp(-2*loss*b*b)
    inner_sq = exp(-4*(1-loss)*b*b)
    return log(1+0.5*(sqrt((1+k)**2-4*k*inner_sq)-(1-k)))/log(2)


def compare_old(d0):
    """Reevaluate the two reviewed, rounded coupling pairs on 0 <= r <= 4."""
    rows = []
    for loss, g_en, g_ch in [(0.01, 8.31e-5, 2.50e-4), (0.05, 1.90e-4, 5.70e-4)]:
        e, r_e = _scan(lambda r: mixed_en(g_en*d0, r, loss), 4.)
        c, r_c = _scan(lambda r: phase_chsh(Branch(g_ch*d0, r, loss)), 4., 65)
        # Check close upper bounds for the entire r interval and for arbitrary
        # complex displacements. The quoted maxima are numerical estimates.
        checks = {}
        for kind, g, target in [("EN", g_en, e+2e-5), ("CHSH", g_ch, c+2e-5)]:
            # Retain the entire little subdivision so a reader can also
            # replay the reviewers' fixed-coupling examples independently.
            checks[kind] = cover(kind, loss, g*d0, r_max=4., target=target)
        rows.append(dict(loss=loss, domain=[0., 4.], old_g_EN_au=g_en,
                         EN_found=e, r_EN=r_e, old_g_CHSH_au=g_ch,
                         CHSH_found=c, r_CHSH=r_c, upper_checks=checks))
    return rows


def feasibility_study(d0):
    rows, certificates = [], []
    for loss in LOSSES:
        row, cert = dict(loss=loss, eta=1-loss), dict(loss=loss)
        for kind in TARGET:
            row[kind], cert[kind] = threshold(kind, loss, d0)
        point = brentq(lambda b: coherent_en(b, loss)-.1, 0., .1)
        row["g_min_EN01_coherent_au"] = point/d0
        if abs(mixed_en(point, 0., loss)-.10) > 1e-10:
            raise ArithmeticError("coherent check failed")
        rows.append(row)
        certificates.append(cert)
        print(f'  loss={loss:7.4g} g+ EN={row["EN"]["g_upper_au"]:.8g}, '
              f'CHSH={row["CHSH"]["g_upper_au"]}, '
              f'leaves={cert["EN"]["leaves"]},{cert["CHSH"]["leaves"]}')
    return rows, certificates
