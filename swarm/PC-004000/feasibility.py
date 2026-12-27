"""Direct mixed-state threshold searches for Sec. 3.5 of PC-004000.

Two clearly separated studies are provided:
1. Abstract two-branch Gaussian state parameterized by dimensionless
   lab-frame half-displacement b >= 0 and squeezing r >= 0 (no ATI
   coupling or mode-volume interpretation).
2. Field-consistent strong-field ATI calibration checks tying E = 2g sinh r
   to E0 = 0.053 a.u. and d0 = 47.32157648:
   (a) fixed calibrated drive E = E0, b = d0*g, r = asinh(E0/(2g));
   (b) field-scaled displacement b(g, r) = d0*(E/E0)*g = (2*d0/E0)*g^2*sinh r,
       with E <= E0 for E_N and unrestricted r >= 0 for CHSH.

See bounds.md for all analytic bounds, operator reductions and assumptions.
"""
from decimal import Decimal, ROUND_CEILING
from math import asinh, exp, expm1, hypot, log, pi, sin, sinh, sqrt, tan

import numpy as np
from scipy.optimize import brentq, minimize_scalar

if __package__:
    from .mixed_loss import (Branch, chsh_at, log_negativity, optimize_parity,
                             phase_chsh, phase_setting, thermal_en)
else:
    from mixed_loss import (Branch, chsh_at, log_negativity, optimize_parity,
                            phase_chsh, phase_setting, thermal_en)

OMEGA = 0.057
IP_AU = 0.5
E0_AU = 0.053
LAMBDA = 800e-9 / 5.29177210543e-11  # bohr
TARGET = {"EN": 0.10, "CHSH": 2.05}
LOSSES = (1e-4, 1e-3, 1e-2, 0.05, 0.10, 0.30, 0.50)
PAD = 2e-8  # extra slack in the exclusion checks


def upward(val, digits=5):
    """Round a positive working parameter up before any substitution tests."""
    a = Decimal(str(val))
    return float(a.quantize(Decimal(1).scaleb(a.adjusted() + 1 - digits),
                            rounding=ROUND_CEILING))


def mode_volume(g):
    return (2 * pi * OMEGA / g**2) / LAMBDA**3


def r_for_nu(nu, loss):
    return asinh(sqrt((nu * nu - 1) / (4 * loss * (1 - loss))))


def x_from_sinh(u):
    """Compute exp(-2 * asinh(u)) stably without cancellation."""
    if u <= 0:
        return 1.0
    t = hypot(1.0, u) + u
    return 1.0 / (t * t)


def _p_envelope(R, q):
    """Sup_p exp(-2p^2) [1 + (R-1) sin^2(2 q p)], R >= 1."""
    if 2 * (R - 1) * q * q <= 1:
        return 1.0

    def f(t):
        sinc = sin(t) / t if t != 0 else 1.0
        return (R - 1) * (2 * q * q * sinc - sin(t / 2)**2) - 1

    t = brentq(f, 0, pi, xtol=1e-14)
    return exp(-2 * (t / (4 * q))**2) * (1 + (R - 1) * sin(t / 2)**2)


def parity_upper(nu_lo, d_hi, q_hi, h_lo):
    """Upper bound on CHSH for *all* displaced parities in a rectangle.

    Combines three analytic inequalities (bounds.md Sec. 5):
    - Anisotropic ellipsoid bound using z(d_hi) valid for all d_hi >= 0
      via coherent-state Cauchy-Schwarz (and tighter for d_hi^2 <= 3/4);
    - Isotropic xy ellipsoid bound (semi-axes k, k, sqrt(z))/nu;
    - Cylinder bound from v_x^2+v_y^2 <= k^2/nu^2 and |v_z| <= 1/(2 nu).
    """
    k = exp(-h_lo)
    k2 = k * k
    # Universal z bound: (e^{-(x-d)^2} - e^{-(x+d)^2})^2 / 4 <= z*(1 - e^{-2x^2})
    z = 0.5 * (-expm1(-4 * d_hi * d_hi))
    if d_hi * d_hi <= 0.75:
        m = min(0.5, d_hi * d_hi)
        z = min(z, 2 * m * exp(-2 * m))
    ub_cyl = (sqrt(8 * k2 + 2) if k >= 0.5 else (1 + 2 * k)) / nu_lo
    ub_iso = 2 * sqrt(k2 + max(k2, z)) / nu_lo
    if q_hi == 0:
        return min(ub_cyl, 2 * sqrt(k2 + z) / nu_lo)
    # Tangent ellipsoid for the pair (0, +/- p) in the xy plane.
    R = max(1.0, 1.0 / tan(2 * q_hi * phase_setting(q_hi)))
    mp = k2 * _p_envelope(R, q_hi)
    if R * z > mp and z < k2:
        R = brentq(lambda r: r * z - k2 * _p_envelope(r, q_hi), 1.0, R)
        mp = k2 * _p_envelope(R, q_hi)
    ub_ell = 2 * sqrt(max(mp, R * z) * (1 + 1 / R)) / nu_lo
    return min(ub_cyl, ub_iso, ub_ell)


def _w(b, x, loss):
    """Scaled displacement w at x = exp(-2r), including x = 0."""
    eta = 1 - loss
    return sqrt(2 * eta) * b * (1 + 1 / (eta + loss * x)) / sqrt(eta * x + loss)


def _box_en(loss, x0, x1, b0, b1):
    # x in [x0, x1] represents exp(-2r), so r is lowest at x1.
    low = Branch(b0, -log(x1) / 2, loss)
    whi = _w(b1, x0, loss)
    ans = thermal_en(low.nu, whi, low.h, tol=2e-9)
    ub = ans["E_N"] + ans["truncation_bound_EN"]
    dh = 2 * loss * (b1 * b1 - b0 * b0) / (1 - loss + loss * x1)
    split_b = dh > 0.15 * (1 - _w(b1, x1, loss) / whi)
    return ub, split_b, ans["levels"]


def _box_chsh(loss, r0, r1, b0, b1):
    low, high = Branch(b0, r0, loss), Branch(b1, r1, loss)
    ub = parity_upper(low.nu, high.d, high.q, low.h)
    dh = 2 * loss * (b1 * b1 - b0 * b0) / (1 - loss + loss * exp(-2 * r0))
    split_b = dh > (r1 - r0) * min(1.0, 4 * high.q**2)
    return ub, split_b, 0


def cover(kind, loss, b_max, r_max=None, tree=None, target=None):
    """Check the abstract 2D box b in [0, b_max], r >= 0, or replay a tree.

    The preorder string encodes a binary tree of midpoint subdivisions.
    'r' bisects the squeezing coordinate, 'g' the amplitude b, '.' a leaf.
    """
    goal = TARGET[kind] if target is None else target
    if kind == "EN":
        check = _box_en
        domain = (0.0 if r_max is None else exp(-2 * r_max), 1.0)
        tail_ub = None
    elif kind == "CHSH":
        if loss >= 0.5:
            if goal <= 2 + PAD:
                raise ValueError("threshold too small to use the extension bound")
            return dict(tree="extension", max_upper=2.0, leaves=1, tail_upper=2.0)
        check = _box_chsh
        if r_max is None:
            cutoff = r_for_nu(sqrt(10) / (goal - 1e-5), loss)
            domain = (0.0, cutoff)
            tail_ub = goal - 1e-5
        else:
            domain, tail_ub = (0.0, r_max), None
    else:
        raise ValueError(kind)
    boxes = [(*domain, 0.0, b_max, 0)]
    ops, upper = [], []
    levels = 0
    while boxes:
        x0, x1, b0, b1, depth = boxes.pop()
        if depth > 80 or len(ops) > 200000:
            raise ArithmeticError(f"unresolved rectangle {kind, loss, x0, x1, b0, b1}")
        op = tree[len(ops)] if tree is not None else None
        if op is None or op == ".":
            ub, split_b, m = check(loss, x0, x1, b0, b1)
            levels = max(levels, m)
            if op is None:
                op = "." if ub + PAD < goal else ("g" if split_b else "r")
        ops.append(op)
        if op == ".":
            if not ub + PAD < goal:
                raise ArithmeticError(f"upper bound {ub} too large")
            upper.append(ub)
        elif op == "g":
            bm = (b0 + b1) / 2
            boxes.extend([(x0, x1, bm, b1, depth + 1), (x0, x1, b0, bm, depth + 1)])
        elif op == "r":
            xm = (x0 + x1) / 2
            boxes.extend([(xm, x1, b0, b1, depth + 1), (x0, xm, b0, b1, depth + 1)])
        else:
            raise ValueError("invalid split")
    if tree is not None and len(ops) != len(tree):
        raise ValueError("unused certificate entries")
    return dict(tree="".join(ops), leaves=len(upper), max_upper=max(upper),
                max_levels=levels, tail_upper=tail_ub, domain=list(domain), pad=PAD)


def _scan(f, hi, count=33):
    """Scan, refine every sampled maximum including edge cells, retain endpoints."""
    x = np.linspace(0, hi, count)
    vals = [f(float(z)) for z in x]
    best = max(zip(vals, x))
    for i, v in enumerate(vals):
        if (i and vals[i - 1] > v) or (i + 1 < count and vals[i + 1] > v):
            continue
        bounds = (x[max(0, i - 1)], x[min(count - 1, i + 1)])
        opt = minimize_scalar(lambda z: -f(z), bounds=bounds, method="bounded",
                              options={"xatol": 5e-9})
        best = max(best, (-opt.fun, opt.x))
    return float(best[0]), float(best[1])


def mixed_en(b, r, loss, tol=1e-10):
    a = Branch(b, r, loss)
    return thermal_en(a.nu, a.w, a.h, tol=tol)["E_N"]


def coherent_en(b, loss):
    """r = 0 cross-check from the two pure attenuated branches."""
    k = exp(-2 * loss * b * b)
    inner_sq = exp(-4 * (1 - loss) * b * b)
    return log(1 + 0.5 * (sqrt((1 + k)**2 - 4 * k * inner_sq) - (1 - k))) / log(2)


# ---------------------------------------------------------------------------
# 1. Abstract two-branch Gaussian state thresholds in lab amplitude b (r >= 0)
# ---------------------------------------------------------------------------

def _get_abstract_candidate(kind, loss):
    """Find a feasible lab half-displacement b_+ for the abstract state."""
    if kind == "EN":
        if loss <= 0.05:
            r = r_for_nu(22, loss)
            fun = lambda b: (mixed_en(b, r, loss, tol=2e-9), r)
        else:
            fun = lambda b: _scan(lambda x: mixed_en(b, x, loss, tol=2e-9), 1.5, 17)
        b_hi = min(0.07, 0.14 * sqrt(loss))
    else:
        r_bound = r_for_nu(sqrt(10) / TARGET[kind], loss)
        fun = lambda b: _scan(lambda r: phase_chsh(Branch(b, r, loss)), r_bound)
        b_hi = min(0.26, 0.93 * sqrt(loss))
    value = TARGET[kind]
    b_raw = brentq(lambda u: fun(u)[0] - value, 1e-9, b_hi, xtol=1e-13)
    _, r = fun(b_raw)
    b = upward(b_raw * (1 + 1e-5), 5)
    r = round(r, 6)
    a = Branch(b, r, loss)
    info = dict(beta_lab=b, r=r, delta_sq=b * exp(r), nu=a.nu)
    if kind == "EN":
        en = log_negativity(a)
        actual = en["E_N"]
        info.update(levels=en["levels"], truncation_bound_EN=en["truncation_bound_EN"])
    else:
        p = round(phase_setting(a.q), 6)
        actual = chsh_at(a, (0.0, p, 0.0, -p))
        info.update(scaled_settings=[0.0, p, 0.0, -p], parity_beta_im=p * sqrt(a.B / 2))
    if actual <= value + 1e-8:
        raise ArithmeticError("abstract witness failed to reach target")
    info.update(achieved=actual)
    return info


def abstract_threshold(kind, loss, relative_gap=0.002):
    """Bracket the infimum lab displacement b over r >= 0."""
    if kind == "CHSH" and loss >= 0.5:
        return (dict(goal=TARGET[kind], b_lower=None, b_upper=None,
                     reason="two equal-transmittance output copies imply CHSH <= 2"),
                cover(kind, loss, 0.0))
    point = _get_abstract_candidate(kind, loss)
    high = point["beta_lab"]
    low = high * (1 - relative_gap)
    cert = cover(kind, loss, low)
    return (dict(goal=TARGET[kind], b_lower=low, b_upper=high,
                 working_point=point,
                 exclusion_max=max(cert["max_upper"], cert["tail_upper"] or 0.0)),
            cert)


def abstract_feasibility_study():
    """Abstract two-branch Gaussian state brackets in dimensionless b (r >= 0)."""
    rows, certificates = [], []
    for loss in LOSSES:
        row, cert = dict(loss=loss, eta=1 - loss), dict(loss=loss)
        for kind in TARGET:
            row[kind], cert[kind] = abstract_threshold(kind, loss)
        b_coh = brentq(lambda b: coherent_en(b, loss) - 0.1, 0.0, 0.1)
        row["b_min_EN01_coherent"] = b_coh
        if abs(mixed_en(b_coh, 0.0, loss) - 0.10) > 1e-10:
            raise ArithmeticError("coherent check failed")
        rows.append(row)
        certificates.append(cert)
        print(f'  [abstract] loss={loss:7.4g} b+ EN={row["EN"]["b_upper"]:.8g}, '
              f'CHSH={row["CHSH"]["b_upper"]}, '
              f'leaves={cert["EN"]["leaves"]},{cert["CHSH"]["leaves"]}')
    return rows, certificates


def unconstrained_field_diagnostic(d0, abstract_phase, E0=E0_AU):
    """Quantify why dividing unconstrained-r b-thresholds by fixed d0 is inconsistent.

    Reports the implied field E = 2*(b/d0)*sinh(r), ratio E0/E and mean
    photon number sinh^2(r) for each abstract working point, plus the direct
    field-scaled CHSH test on the superseded 1% and 5% working points.
    """
    rows = []
    for row in abstract_phase:
        loss = row["loss"]
        for kind in ("EN", "CHSH"):
            th = row[kind]
            if th["b_upper"] is None:
                continue
            wp = th["working_point"]
            b, r = wp["beta_lab"], wp["r"]
            g_naive = b / d0
            E_naive = 2 * g_naive * sinh(r)
            nbar = sinh(r)**2
            b_scaled = b * (E_naive / E0)
            br_sc = Branch(b_scaled, r, loss)
            if kind == "EN":
                sc_val = log_negativity(br_sc)["E_N"]
            else:
                sc_val = optimize_parity(br_sc)["B_CHSH_opt"]
            rows.append(dict(
                loss=loss, observable=kind, beta_lab=b, r=r,
                g_if_fixed_d0=g_naive, n_bar=nbar, E_implied_au=E_naive,
                E_over_E0=E_naive / E0, E0_over_E=E0 / E_naive,
                b_if_scaled_by_E_over_E0=b_scaled,
                observable_after_field_scaling=sc_val))
    # Also check the exact rounded superseded Round-1 1% and 5% CHSH working points.
    superseded = []
    for loss, g_old, r_old in [(0.01, 1.3537e-3, 1.261109),
                               (0.05, 2.2406e-3, 0.320428),
                               (0.30, 3.9418e-3, 0.114084)]:
        E_imp = 2 * g_old * sinh(r_old)
        b_old = d0 * g_old
        b_sc = b_old * (E_imp / E0)
        ch_old = optimize_parity(Branch(b_old, r_old, loss))["B_CHSH_opt"]
        ch_sc = optimize_parity(Branch(b_sc, r_old, loss))["B_CHSH_opt"]
        superseded.append(dict(
            loss=loss, g_superseded_au=g_old, r_superseded=r_old,
            n_bar=sinh(r_old)**2, E_implied_au=E_imp, E0_over_E=E0 / E_imp,
            CHSH_unscaled=ch_old, CHSH_field_scaled=ch_sc))
    return dict(E0_au=E0, d0=d0, abstract_points=rows,
                superseded_CHSH_checks=superseded)


# ---------------------------------------------------------------------------
# 2. Field-consistent strong-field ATI calibration:
#    (A) Fixed calibrated drive E = 2 g sinh(r) = E0 = 0.053 a.u.
#    (B) Field-scaled displacement b(g, r) = (2 d0 / E0) g^2 sinh(r)
# ---------------------------------------------------------------------------

def cover_fixed_E0_en(loss, g_max, d0, E0=E0_AU, goal=0.10):
    """1D exclusion tree on g in (0, g_max] along E = 2 g sinh(r) = E0."""
    boxes = [(0.0, g_max, 0)]
    ops, upper, levels = [], [], 0
    while boxes:
        g0, g1, depth = boxes.pop()
        if depth > 60 or len(ops) > 50000:
            raise ArithmeticError(f"unresolved fixed-E0 EN {loss, g0, g1}")
        x0 = 0.0 if g0 == 0.0 else x_from_sinh(E0 / (2 * g0))
        x1 = x_from_sinh(E0 / (2 * g1))
        low = Branch(d0 * g0, -0.5 * log(x1), loss)
        whi = _w(d0 * g1, x0, loss)
        ans = thermal_en(low.nu, whi, low.h, tol=2e-9)
        ub = ans["E_N"] + ans["truncation_bound_EN"]
        levels = max(levels, ans["levels"])
        if ub + PAD < goal:
            ops.append(".")
            upper.append(ub)
        else:
            ops.append("g")
            gm = 0.5 * (g0 + g1)
            boxes.extend([(gm, g1, depth + 1), (g0, gm, depth + 1)])
    return dict(tree="".join(ops), leaves=len(upper), max_upper=max(upper),
                max_levels=levels, domain=[0.0, g_max], pad=PAD)


def cover_fixed_E0_chsh(loss, g_max, d0, E0=E0_AU, goal=2.05):
    """1D exclusion tree along E = 2 g sinh(r) = E0 for CHSH.

    If g_max is None, certifies CHSH < goal for ALL g > 0 using:
    - small-g tail g in (0, g_lo]: sqrt(10)/nu <= goal - 1e-5;
    - large-g tail g in [g_hi, inf): (1 + 2*exp(-2*loss*(d0*g_hi)^2)) <= goal - 1e-4;
    - 1D midpoint bisection on [g_lo, g_hi].
    """
    r_cut = r_for_nu(sqrt(10.0) / (goal - 1e-5), loss)
    g_lo = E0 / (2 * sinh(r_cut))
    small_tail_ub = goal - 1e-5
    if g_max is None:
        k_req = min(0.45, 0.5 * (goal - 1e-4 - 1.0))
        g_hi = sqrt(-log(k_req) / (2 * loss)) / d0
        large_tail_ub = 1.0 + 2.0 * k_req
    else:
        g_hi = g_max
        large_tail_ub = None
    if g_lo >= g_hi:
        return dict(tree="", leaves=0, max_upper=small_tail_ub,
                    domain=[g_lo, g_hi], small_tail_ub=small_tail_ub,
                    large_tail_ub=large_tail_ub, r_cut=r_cut, pad=PAD)
    boxes = [(g_lo, g_hi, 0)]
    ops, upper = [], []
    while boxes:
        g0, g1, depth = boxes.pop()
        if depth > 60 or len(ops) > 50000:
            raise ArithmeticError(f"unresolved fixed-E0 CHSH {loss, g0, g1}")
        r0 = asinh(E0 / (2 * g1))
        r1 = asinh(E0 / (2 * g0))
        low = Branch(d0 * g0, r0, loss)
        high = Branch(d0 * g1, r1, loss)
        ub = parity_upper(low.nu, high.d, high.q, low.h)
        if ub + PAD < goal:
            ops.append(".")
            upper.append(ub)
        else:
            ops.append("g")
            gm = 0.5 * (g0 + g1)
            boxes.extend([(gm, g1, depth + 1), (g0, gm, depth + 1)])
    return dict(tree="".join(ops), leaves=len(upper), max_upper=max(upper),
                domain=[g_lo, g_hi], small_tail_ub=small_tail_ub,
                large_tail_ub=large_tail_ub, r_cut=r_cut, pad=PAD)


def cover_scaled_en_capped(loss, g_max, d0, E0=E0_AU, goal=0.10):
    """2D exclusion tree on (u, g) in [0, 1] x [0, g_max] with E = u*E0, b = d0*u*g."""
    boxes = [(0.0, 1.0, 0.0, g_max, 0)]
    ops, upper, levels = [], [], 0
    while boxes:
        u0, u1, g0, g1, depth = boxes.pop()
        if depth > 60 or len(ops) > 100000:
            raise ArithmeticError(f"unresolved scaled-EN {loss, u0, u1, g0, g1}")
        b0, b1 = d0 * u0 * g0, d0 * u1 * g1
        x1 = x_from_sinh(u0 * E0 / (2 * g1)) if g1 > 0 else 0.0
        if g0 == 0.0 and u1 > 0.0:
            x0 = 0.0
        elif u1 == 0.0:
            x0 = 1.0
        else:
            x0 = x_from_sinh(u1 * E0 / (2 * g0))
        low = Branch(b0, -0.5 * log(x1), loss)
        whi = _w(b1, x0, loss)
        ans = thermal_en(low.nu, whi, low.h, tol=2e-9)
        ub = ans["E_N"] + ans["truncation_bound_EN"]
        levels = max(levels, ans["levels"])
        if ub + PAD < goal:
            ops.append(".")
            upper.append(ub)
        elif (u1 - u0) > 0.5 * (g1 - g0) / g_max:
            ops.append("u")
            um = 0.5 * (u0 + u1)
            boxes.extend([(um, u1, g0, g1, depth + 1), (u0, um, g0, g1, depth + 1)])
        else:
            ops.append("g")
            gm = 0.5 * (g0 + g1)
            boxes.extend([(u0, u1, gm, g1, depth + 1), (u0, u1, g0, gm, depth + 1)])
    return dict(tree="".join(ops), leaves=len(upper), max_upper=max(upper),
                max_levels=levels, domain=[[0.0, 1.0], [0.0, g_max]], pad=PAD)


def cover_scaled_chsh(loss, g_max, d0, E0=E0_AU, goal=2.05):
    """2D exclusion tree on (r, g) in [0, r_cut] x [0, g_max] for b = (2*d0/E0)*g^2*sinh r."""
    if loss >= 0.5:
        return dict(tree="extension", max_upper=2.0, leaves=1, tail_upper=2.0)
    r_cut = r_for_nu(sqrt(10.0) / (goal - 1e-5), loss)
    tail_ub = goal - 1e-5
    boxes = [(0.0, r_cut, 0.0, g_max, 0)]
    ops, upper = [], []
    while boxes:
        r0, r1, g0, g1, depth = boxes.pop()
        if depth > 80 or len(ops) > 100000:
            raise ArithmeticError(f"unresolved scaled-CHSH {loss, r0, r1, g0, g1}")
        b0 = (2 * d0 / E0) * g0 * g0 * sinh(r0)
        b1 = (2 * d0 / E0) * g1 * g1 * sinh(r1)
        low, high = Branch(b0, r0, loss), Branch(b1, r1, loss)
        ub = parity_upper(low.nu, high.d, high.q, low.h)
        if ub + PAD < goal:
            ops.append(".")
            upper.append(ub)
        elif (g1 - g0) / g_max > (r1 - r0) / r_cut:
            ops.append("g")
            gm = 0.5 * (g0 + g1)
            boxes.extend([(r0, r1, gm, g1, depth + 1), (r0, r1, g0, gm, depth + 1)])
        else:
            ops.append("r")
            rm = 0.5 * (r0 + r1)
            boxes.extend([(rm, r1, g0, g1, depth + 1), (r0, rm, g0, g1, depth + 1)])
    return dict(tree="".join(ops), leaves=len(upper), max_upper=max(upper),
                tail_upper=tail_ub, domain=[[0.0, r_cut], [0.0, g_max]], pad=PAD)


def strong_field_fixed_E0_study(d0, E0=E0_AU, relative_gap=0.002):
    """Thresholds at the calibrated strong-field drive E = 2g sinh(r) = E0."""
    rows, certs = [], []
    for loss in LOSSES:
        row, cert = dict(loss=loss, eta=1 - loss), dict(loss=loss)
        # --- E_N >= 0.10 along E = E0 ---
        b_lo = 0.05 * sqrt(loss)
        b_hi = min(0.2, 0.25 * sqrt(loss))
        g_star = brentq(
            lambda g: mixed_en(d0 * g, asinh(E0 / (2 * g)), loss, tol=2e-9) - 0.10,
            b_lo / d0, b_hi / d0, xtol=1e-13)
        g_up = upward(g_star * (1 + 1e-5), 5)
        g_lo = g_up * (1 - relative_gap)
        r_up = asinh(E0 / (2 * g_up))
        a = Branch(d0 * g_up, r_up, loss)
        en = log_negativity(a)
        if en["E_N"] <= 0.10 + 1e-8:
            raise ArithmeticError("fixed-E0 EN witness missed target")
        c_en = cover_fixed_E0_en(loss, g_lo, d0, E0)
        c_sc_en = cover_scaled_en_capped(loss, g_lo, d0, E0)
        row["EN"] = dict(
            goal=0.10, g_lower_au=g_lo, g_upper_au=g_up,
            V_at_upper_g=mode_volume(g_up), V_at_lower_g=mode_volume(g_lo),
            working_point=dict(
                g_au=g_up, r=r_up, n_bar=sinh(r_up)**2, E_au=2 * g_up * sinh(r_up),
                beta_lab=a.b, delta_sq=a.b * exp(r_up), nu=a.nu,
                V_eff_lam3=mode_volume(g_up), achieved=en["E_N"],
                levels=en["levels"], truncation_bound_EN=en["truncation_bound_EN"]),
            exclusion_max_fixed_E0=c_en["max_upper"],
            exclusion_max_scaled_E_le_E0=c_sc_en["max_upper"])
        cert["EN_fixed_E0"] = c_en
        cert["EN_scaled_E_le_E0"] = c_sc_en

        # --- CHSH >= 2.05 along E = E0 ---
        if loss <= 0.05:
            gs = np.geomspace(1e-5, 0.03, 200)
            vals = [phase_chsh(Branch(d0 * g, asinh(E0 / (2 * g)), loss)) for g in gs]
            idx = next(i for i in range(len(gs) - 1) if vals[i] < 2.05 <= vals[i + 1])
            g_c = brentq(
                lambda g: phase_chsh(Branch(d0 * g, asinh(E0 / (2 * g)), loss)) - 2.05,
                gs[idx], gs[idx + 1], xtol=1e-13)
            g_cup = upward(g_c * (1 + 1e-5), 5)
            g_clo = g_cup * (1 - relative_gap)
            r_cup = asinh(E0 / (2 * g_cup))
            ac = Branch(d0 * g_cup, r_cup, loss)
            p_c = round(phase_setting(ac.q), 6)
            actual_c = chsh_at(ac, (0.0, p_c, 0.0, -p_c))
            if actual_c <= 2.05 + 1e-8:
                raise ArithmeticError("fixed-E0 CHSH witness missed target")
            c_ch = cover_fixed_E0_chsh(loss, g_clo, d0, E0, goal=2.05)
            row["CHSH"] = dict(
                goal=2.05, g_lower_au=g_clo, g_upper_au=g_cup,
                V_at_upper_g=mode_volume(g_cup), V_at_lower_g=mode_volume(g_clo),
                working_point=dict(
                    g_au=g_cup, r=r_cup, n_bar=sinh(r_cup)**2, E_au=2 * g_cup * sinh(r_cup),
                    beta_lab=ac.b, delta_sq=ac.b * exp(r_cup), nu=ac.nu,
                    V_eff_lam3=mode_volume(g_cup), scaled_settings=[0.0, p_c, 0.0, -p_c],
                    parity_beta_im=p_c * sqrt(ac.B / 2), achieved=actual_c),
                exclusion_max=max(c_ch["max_upper"], c_ch["small_tail_ub"]))
            cert["CHSH_fixed_E0"] = c_ch
        else:
            # Certify sharp all-g ceilings strictly below 2 at 10%, 30%, 50% loss.
            ceil_goal = {0.10: 1.86, 0.30: 1.26, 0.50: 1.05}[loss]
            c_ch = cover_fixed_E0_chsh(loss, None, d0, E0, goal=ceil_goal)
            row["CHSH"] = dict(
                goal=2.05, certified_ceiling=ceil_goal,
                g_lower_au=None, g_upper_au=None,
                V_at_upper_g=None, V_at_lower_g=None,
                all_g_upper_bound=max(c_ch["max_upper"], c_ch["small_tail_ub"],
                                      c_ch["large_tail_ub"]),
                reason=f"displaced-parity CHSH < {ceil_goal:.2f} for all g > 0 at E = E0")
            cert["CHSH_fixed_E0"] = c_ch
        rows.append(row)
        certs.append(cert)
        print(f'  [fixed E0] loss={loss:7.4g} g+ EN={g_up:.6g} (nbar={sinh(r_up)**2:.1f}), '
              f'CHSH={row["CHSH"]["g_upper_au"]}')
    return rows, certs


def strong_field_scaled_study(d0, E0=E0_AU, relative_gap=0.002):
    """CHSH thresholds under linear field scaling b(g, r) = (2*d0/E0)*g^2*sinh(r).

    For E_N >= 0.10, also records an uncapped counterexample showing arbitrarily
    small g works if E = 2g sinh(r) >> E0 is allowed; capping E <= E0 reproduces
    the fixed-E0 brackets (certified in strong_field_fixed_E0_study).
    """
    rows, certs = [], []
    for loss in LOSSES:
        row, cert = dict(loss=loss, eta=1 - loss), dict(loss=loss)
        if loss >= 0.5:
            row["CHSH"] = dict(
                goal=2.05, g_lower_au=None, g_upper_au=None,
                reason="two equal-transmittance output copies imply CHSH <= 2")
            cert["CHSH_scaled"] = cover_scaled_chsh(loss, 0.0, d0, E0)
        else:
            r_max = r_for_nu(sqrt(10.0) / 2.05, loss)

            def max_ch(g):
                return _scan(
                    lambda r: phase_chsh(Branch((2 * d0 / E0) * g * g * sinh(r), r, loss)),
                    r_max, count=65)

            gs = np.geomspace(1e-4, 0.05, 60)
            vs = [max_ch(g)[0] for g in gs]
            idx = next(i for i in range(len(gs) - 1) if vs[i] < 2.05 <= vs[i + 1])
            g_star = brentq(lambda g: max_ch(g)[0] - 2.05, gs[idx], gs[idx + 1], xtol=1e-11)
            _, r_star = max_ch(g_star)
            g_up = upward(g_star * (1 + 1e-5), 5)
            g_lo = g_up * (1 - relative_gap)
            r_up = round(r_star, 6)
            E_up = 2 * g_up * sinh(r_up)
            b_up = (2 * d0 / E0) * g_up * g_up * sinh(r_up)
            a = Branch(b_up, r_up, loss)
            p_up = round(phase_setting(a.q), 6)
            actual = chsh_at(a, (0.0, p_up, 0.0, -p_up))
            if actual <= 2.05 + 1e-8:
                raise ArithmeticError("field-scaled CHSH witness missed target")
            c_sc = cover_scaled_chsh(loss, g_lo, d0, E0)
            keldysh = OMEGA * sqrt(2 * IP_AU) / E_up
            row["CHSH"] = dict(
                goal=2.05, g_lower_au=g_lo, g_upper_au=g_up,
                working_point=dict(
                    g_au=g_up, r=r_up, n_bar=sinh(r_up)**2, E_au=E_up,
                    E_over_E0=E_up / E0, keldysh_gamma=keldysh,
                    beta_lab=b_up, delta_sq=b_up * exp(r_up), nu=a.nu,
                    scaled_settings=[0.0, p_up, 0.0, -p_up],
                    parity_beta_im=p_up * sqrt(a.B / 2), achieved=actual),
                exclusion_max=max(c_sc["max_upper"], c_sc["tail_upper"]))
            cert["CHSH_scaled"] = c_sc
        rows.append(row)
        certs.append(cert)
        wp = row["CHSH"].get("working_point")
        if wp:
            print(f'  [scaled CHSH] loss={loss:7.4g} g+={wp["g_au"]:.6g}, '
                  f'r={wp["r"]:.4f}, nbar={wp["n_bar"]:.3g}, '
                  f'E/E0={wp["E_over_E0"]:.3f}, leaves={cert["CHSH_scaled"]["leaves"]}')
    # Uncapped E_N witness at 1% loss showing why an upper cap E <= E0 is needed.
    g_tiny = 1e-6
    b_wit = 0.0102
    r_wit = asinh(b_wit / ((2 * d0 / E0) * g_tiny**2))
    br_wit = Branch(b_wit, r_wit, 0.01)
    lo_wit, hi_wit = log_negativity(br_wit)["E_N_lower"], log_negativity(br_wit)["E_N_upper"]
    uncapped = dict(
        loss=0.01, g_au=g_tiny, r=r_wit, E_au=2 * g_tiny * sinh(r_wit),
        E_over_E0=2 * g_tiny * sinh(r_wit) / E0, beta_lab=b_wit,
        E_N_lower=lo_wit, E_N_upper=hi_wit)
    return rows, certs, uncapped


def cover_complex_fixed_E0_chsh(loss, d_re, d_im, E0=E0_AU, goal=1.81):
    """1D exclusion tree for full complex trajectory displacement b = g*(d_re + i*d_im)
    along fixed E = 2g sinh(r) = E0, using the 2-mode coherent-state Cauchy-Schwarz
    ellipsoid bound and cylinder bound (bounds.md Sec. 5).
    """
    eta = 1 - loss
    r_cut = r_for_nu(sqrt(10.0) / (goal - 1e-5), loss)
    g_lo = E0 / (2 * sinh(r_cut))
    small_tail_ub = goal - 1e-5
    k_req = min(0.45, 0.5 * (goal - 1e-4 - 1.0))
    g_hi = sqrt(-log(k_req) / (2 * loss)) / abs(d_re)
    large_tail_ub = 1.0 + 2.0 * k_req
    boxes = [(g_lo, g_hi, 0)]
    ops, upper = [], []
    while boxes:
        g0, g1, depth = boxes.pop()
        if depth > 60 or len(ops) > 50000:
            raise ArithmeticError(f"unresolved complex CHSH {loss, g0, g1}")
        x0 = x_from_sinh(E0 / (2 * g0))
        x1 = x_from_sinh(E0 / (2 * g1))
        nu_lo = sqrt((eta * x1 + loss) * (eta / x1 + loss))
        h_lo = 2 * loss * ((d_re * g0)**2 / (eta + loss * x1)
                           + x0 * (d_im * g0)**2 / (eta * x0 + loss))
        k_hi = exp(-h_lo)
        ub_iso = 2 * sqrt(k_hi**2 + max(k_hi**2, 0.5)) / nu_lo
        ub_cyl = (sqrt(8 * k_hi**2 + 2) if k_hi >= 0.5 else 1 + 2 * k_hi) / nu_lo
        ub = min(ub_iso, ub_cyl)
        if ub + PAD < goal:
            ops.append(".")
            upper.append(ub)
        else:
            ops.append("g")
            gm = 0.5 * (g0 + g1)
            boxes.extend([(gm, g1, depth + 1), (g0, gm, depth + 1)])
    return dict(tree="".join(ops), leaves=len(upper), max_upper=max(upper),
                domain=[g_lo, g_hi], small_tail_ub=small_tail_ub,
                large_tail_ub=large_tail_ub, r_cut=r_cut, goal=goal, pad=PAD)


def compare_old(d0):
    """Historical check of the four Round-1 rounded couplings on 0 <= r <= 4."""
    rows = []
    for loss, g_en, g_ch in [(0.01, 8.31e-5, 2.50e-4), (0.05, 1.90e-4, 5.70e-4)]:
        e, r_e = _scan(lambda r: mixed_en(g_en * d0, r, loss), 4.0)
        c, r_c = _scan(lambda r: phase_chsh(Branch(g_ch * d0, r, loss)), 4.0, 65)
        checks = {}
        for kind, g, target in [("EN", g_en, e + 2e-5), ("CHSH", g_ch, c + 2e-5)]:
            checks[kind] = cover(kind, loss, g * d0, r_max=4.0, target=target)
        rows.append(dict(loss=loss, domain=[0.0, 4.0],
                         old_g_EN_au=g_en, old_b_EN=g_en * d0,
                         EN_found=e, r_EN=r_e,
                         old_g_CHSH_au=g_ch, old_b_CHSH=g_ch * d0,
                         CHSH_found=c, r_CHSH=r_c, upper_checks=checks))
    return rows
