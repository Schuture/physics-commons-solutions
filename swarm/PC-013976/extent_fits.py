"""Finite-size fits for the stationary ARW extent tail.

All fits here use the probabilities p_i and their chain standard errors s_i.
The response is P except where explicitly recorded as 1/P or log(P).
This module is imported by analyze_arw.py. No simulations are needed.
"""
import math
import numpy as np
from scipy.optimize import least_squares, minimize_scalar, brentq

W_GRID = tuple(i / 100 for i in range(10, 101, 5))
FRACTIONS = ("0.10", "0.20", "0.25", "0.35", "0.40", "0.45")


def _minimum(fun, x, values=None):
    """Refine each sampled valley, including edge cells. Return the best and others."""
    vals = np.array([fun(t) for t in x]) if values is None else values
    interior = np.flatnonzero((vals[1:-1] <= vals[:-2]) & (vals[1:-1] < vals[2:])) + 1
    candidates = []
    for i in (0, *interior, len(x) - 1):
        if i == 0 and vals[0] > vals[1]:
            continue
        if i == len(x) - 1 and vals[-1] > vals[-2]:
            continue
        lo, hi = x[max(0, i - 1)], x[min(i + 1, len(x) - 1)]
        fit = minimize_scalar(fun, bounds=(lo, hi), method="bounded",
                              options={"xatol": 1.e-13})
        if not fit.success:
            raise RuntimeError(fit.message)
        # Preserve a true boundary if roundoff makes two solutions indistinguishable.
        t = x[i] if vals[i] <= fit.fun + 1.e-11 else fit.x
        candidates.append((float(fun(t)), float(t)))
    candidates.sort()
    return candidates[0][1], candidates[1:]


def _se(jac):
    """Local SE of the last parameter, conditional on the given diagonal weights."""
    # Orthogonalize its derivative against the nuisance columns.
    target = jac[:, -1]
    other = jac[:, :-1]
    resid = target - other @ np.linalg.lstsq(other, target, rcond=None)[0]
    return float(1 / np.linalg.norm(resid))


def log_power(n, p, s):
    """Original log-log regression. Kept separate from the P-scale fit."""
    X = np.column_stack((np.ones(len(n)), -np.log(n))) * (p / s)[:, None]
    y = np.log(p) * p / s
    coef = np.linalg.lstsq(X, y, rcond=None)[0]
    return dict(response="log(P)", beta=coef[1], se=_se(X), C=np.exp(coef[0]),
                chi2=np.sum((y - X @ coef)**2), dof=len(p) - 2)


def _exp_fit(u, p, s):
    """Fit A exp(-r*u) to decreasing p, u increasing from 0 to 1.

    Profile A exactly. The endpoint residuals bound r for any fit as good
    as the straight line through the endpoints in (u,log p), if informative.
    A doubling bracket works too, including when u approaches a step.
    """
    y = p / s

    def eval_r(r):
        h = np.exp(-r * u) / s
        A = (y @ h) / (h @ h)
        f = A * h
        return np.sum((f - y)**2), A, (y - f) @ (f * u)

    hi = max(1., 2 * np.log(p[0] / p[-1]))
    while eval_r(hi)[2] < 0:
        hi *= 2
    r = brentq(lambda b: eval_r(b)[2], 0, hi, xtol=1.e-14)
    chi, A, _ = eval_r(r)
    return chi, A, r


def direct_power(n, p, s):
    """Fit a pure power in P. This is also a limit point of the shifted log."""
    x = np.log(n / n[0])
    chi, A, r = _exp_fit(x / x[-1], p, s)
    beta = r / x[-1]
    f = A * np.exp(-beta * x)
    jac = np.column_stack((f, -x * f)) / s[:, None]
    return dict(response="P", beta=beta, se=_se(jac), C=A * n[0]**beta,
                A=A, chi2=chi, dof=len(n) - 2)


def convexity_check(x, p, s, f):
    """Check the sufficient condition for a power to minimize Q over shifted logs.

    For a power f, any shifted log g has g/f convex in x=log(n/n0).
    The two normal equations annihilate affine functions. Each remaining
    hinge coefficient is tested here. See solution.md and certify_limit.py.
    """
    d = (f - p) * f / s**2
    errors = [float(d.sum()), float(d @ x)]
    hinges = [float(d @ np.maximum(0., x - t)) for t in x[1:-1]]
    return dict(affine_residuals=errors, hinge_sums=hinges,
                sufficient=min(hinges) > 1.e-6 and max(map(abs, errors)) < 1.e-6)


def shifted_log(n, p, s, power, path=False):
    """Uncapped C/(log n + c0)^k. Parameter domain c0 > -log n_min, C,k > 0.

    x = log(n/n_min), D = x_max and v = log(1+D/(c0+log n_min)).
    The fitted function is A exp(-r*u), u=log(1+(x/D)*expm1(v))/v.
    Thus k=r/v, log C = log A + k*log(D/expm1(v)). No large powers.
    v=0 is the power boundary and v=infinity separates the first point
    from a common remaining value. Search v/(1+v) including both endpoints.
    """
    x = np.log(n / n[0])
    D = x[-1]
    z = x / D

    def profile(v):
        if v == 0:
            return power["chi2"], power["A"], power["beta"] * D
        if np.isinf(v):
            u = (z > 0).astype(float)
        elif v < 40:
            u = np.log1p(z * np.expm1(v)) / v
        else:
            u = np.zeros(len(x))
            u[1:] = 1 + np.log(z[1:] + (1 - z[1:]) * np.exp(-v)) / v
        return _exp_fit(u, p, s)

    def unpack(q):
        return np.inf if q == 1 else q / (1 - q)

    score = lambda q: profile(unpack(q))[0]
    # Also search numerically even when a sufficient optimality check applies.
    q, _ = _minimum(score, np.linspace(0, 1, 101))
    v = unpack(q)
    chi, A, r = profile(v)
    f = power["A"] * np.exp(-power["beta"] * x)
    cert = convexity_check(x, p, s, f)
    if cert["sufficient"]:
        if abs(chi - power["chi2"]) > 1.e-7:
            raise ValueError("shift profile conflicts with the convexity check")
        v = 0.
        chi, A, r = profile(v)

    result = dict(response="P", chi2=chi, A=A, r=r, convexity_check=cert)
    if v == 0.:
        result.update(status="power_limit", v=0., limiting_beta=power["beta"],
                      c0=None, k=None, log_C=None, dof=None)
    elif np.isinf(v):
        result.update(status="step_limit", v=None, c0=None, k=None, log_C=None, dof=None)
    else:
        log_d = np.log(D) - (np.log(np.expm1(v)) if v < 40 else v + np.log1p(-np.exp(-v)))
        k = r / v
        result.update(status="interior", v=v, c0=np.exp(log_d) - np.log(n[0]),
                      k=k, log_C=np.log(A) + k * log_d, dof=len(n) - 3)
    if path:
        result["fixed_shift"] = []
        for c0 in (0., 10., 100., 1000., 1.e4, 1.e6, 1.e8):
            d = c0 + np.log(n[0])
            v0 = np.log1p(D / d)
            chi0, A0, r0 = profile(v0)
            result["fixed_shift"].append(dict(c0=c0, A=A0, k=r0 / v0,
                log_C=np.log(A0) + (r0 / v0) * np.log(d), chi2=chi0))
    return result


def mult_fit(n, p, s, w, power, fixed=None):
    """Free beta at a specified w in P=C*n^(-beta)*(1+b*n^(-w)).

    Use x=log(n/n0) and z=exp(-w*x). The two linear columns are
    e^(-beta*x)*(1-z) and e^(-beta*x)*z, coefficients A=C*n0^(-beta)
    and E=P(n0). Nonnegative coefficients allow either sign of b.
    """
    x = np.log(n / n[0])
    z = np.exp(-w*x)
    U = np.column_stack((1 - z, z)) / s[:, None]
    y = p / s

    def solve(beta):
        F = np.exp(-beta * x)[:, None] * U
        a = np.linalg.lstsq(F, y, rcond=None)[0]
        if min(a) < 0:  # projection onto the feasible edge of the 2-column cone
            k = int(np.argmax(a))
            a[1-k] = 0.
            a[k] = (F[:, k] @ y) / (F[:, k] @ F[:, k])
        f = F @ a
        return float(np.sum((y - f)**2)), a, F, f

    if fixed is None:
        # If Q <= Q_power the last/second fitted ordinate ratio is at least lo.
        # It is at most (x_last/x_second)*exp[-beta*(x_last-x_second)].
        e = np.sqrt(power["chi2"])
        lo = (p[-1] - s[-1]*e) / (p[1] + s[1]*e)
        if lo <= 0:
            raise ValueError("need an informative lower endpoint for this data set")
        upper = np.log(x[-1] / (x[1]*lo)) / (x[-1]-x[1])
        grid = np.linspace(0, upper, 501)
        # Vectorized two-column least squares to locate multiple local minima.
        G = np.exp(-grid[:, None] * x[None, :])
        h, j = G * U[:, 0], G * U[:, 1]
        hh, jj, hj = (h*h).sum(1), (j*j).sum(1), (h*j).sum(1)
        hy, jy = h @ y, j @ y
        det = hh * jj - hj**2
        a, b = (hy*jj - jy*hj) / det, (jy*hh - hy*hj) / det
        neg_a, neg_b = a < 0, b < 0
        b[neg_a], a[neg_a] = jy[neg_a] / jj[neg_a], 0
        a[neg_b], b[neg_b] = hy[neg_b] / hh[neg_b], 0
        values = ((a[:, None]*h + b[:, None]*j - y)**2).sum(1)
        beta, extras = _minimum(lambda t: solve(t)[0], grid, values)
    else:
        beta, extras = fixed, []
    chi, (A, E), F, f = solve(beta)
    if A <= 0 or E <= 0 or chi > power["chi2"] + 1.e-6 and fixed is None:
        raise ValueError("non-interior amplitudes or missed the pure-power submodel")
    se = _se(np.column_stack((F, -x*f))) if fixed is None and beta > 0 else None
    out = dict(response="P", w=w, beta=beta, se=se, C=A * n[0]**beta,
               b=(E/A - 1)*n[0]**w, relative_term_n_min=E/A-1,
               chi2=chi, dof=len(n) - (3 if fixed is None else 2))
    if extras:
        out["other_minima"] = [dict(beta=t, chi2=q) for q, t in extras]
    return out


def reciprocal_fit(n, p, s, log_model=False, fixed=None):
    """Fit 1/P=c1+c2*X^q with X=n or log(n), and SE(1/P)=s/p^2.

    Use difference of powers normalized to the endpoint range to avoid
    conditioning problems as q -> 0. Both families have the same treatment.
    """
    X = np.log(n) if log_model else n
    x = np.log(X)
    z = (x - x[0]) / (x[-1] - x[0])
    y, t = 1 / p, s / p**2

    def solve(r):
        if r == 0:
            u = z
        elif np.isinf(r):
            u = (z == 1).astype(float)
        else:
            u = np.exp(r*(z-1)) * np.expm1(-r*z) / np.expm1(-r)
        F = np.column_stack((np.ones(len(n)), u)) / t[:, None]
        a = np.linalg.lstsq(F, y / t, rcond=None)[0]
        return np.sum((F @ a - y/t)**2), a

    if fixed is None:
        unpack = lambda v: np.inf if v == 1 else v / (1 - v)
        v, _ = _minimum(lambda h: solve(unpack(h))[0], np.linspace(0, 1, 121))
        if not 0 < v < 1:
            raise ValueError("limiting reciprocal model, inspect before reporting a finite exponent")
        r = unpack(v)
        q = r / (x[-1] - x[0])
    else:
        q = fixed
        r = q * (x[-1] - x[0])
    chi, (a, d) = solve(r)
    if min(a, d) <= 0:
        raise ValueError("reciprocal fit not positive and increasing on the fit window")
    c1 = a - d / np.expm1(r)
    c2 = (d / np.expm1(r)) * np.exp(-q * x[0])
    jac = np.column_stack((np.ones(len(n)), X**q, c2 * X**q * x)) / t[:, None]
    out = dict(response="1/P", c1=c1, c2=c2, chi2=chi, dof=len(n) - (3 if fixed is None else 2))
    out["k" if log_model else "beta"] = q
    if fixed is None:
        out["se"] = _se(jac)
    return out


def reciprocal_direct(n, p, s, inverse, log_model=False):
    """Refit the two reciprocal models directly in P on identical data."""
    key = "k" if log_model else "beta"
    X = np.log(n) if log_model else n
    x = np.log(X / X[0])
    q = inverse[key]
    B = inverse["c2"] * X[0]**q
    A = inverse["c1"] + B

    def predict(z):
        aa, bb, qq = np.exp(z)
        return 1 / (aa + bb * np.expm1(qq * x))

    def jac(z):
        aa, bb, qq = np.exp(z)
        den = np.column_stack((np.full_like(x, aa), bb*np.expm1(qq*x), bb*qq*x*np.exp(qq*x)))
        return -(predict(z)**2 / s)[:, None] * den

    fit = least_squares(lambda z: (predict(z) - p) / s, np.log([A, B, q]),
                        jac=jac, x_scale="jac", ftol=1.e-13, xtol=1.e-13, gtol=1.e-13)
    if not fit.success:
        raise RuntimeError(fit.message)
    a, b, q = np.exp(fit.x)
    return {"response": "P", key: q, "se": q * _se(fit.jac), "c1": a-b, "c2": b/X[0]**q,
            "chi2": 2 * fit.cost, "dof": len(n)-3}


def fit_models(ns, ps, ses, *, detailed=False):
    """All extent models for a single (lambda, a, size window)."""
    n, p, s = (np.asarray(a, float) for a in (ns, ps, ses))
    if not (len(n) >= 4 and np.all(np.diff(n) > 0) and np.all(np.diff(p) < 0)
            and np.all((p > 0) & (p < 1)) and np.all(s > 0)):
        raise ValueError("expected increasing sizes, decreasing positive tails and positive SEs")
    power = direct_power(n, p, s)
    pade = reciprocal_fit(n, p, s)
    corrected = reciprocal_fit(n, p, s, True)
    varied = {f"{w:.2f}": mult_fit(n, p, s, w, power) for w in W_GRID}
    betas = [r["beta"] for r in varied.values()]
    scores = [r["chi2"] for r in varied.values()]
    fits = {
        "pow_all": log_power(n, p, s), "power_P": power,
        "mult_free_beta": varied, "mult_beta_range": [min(betas), max(betas)],
        "mult_chi2_range": [min(scores), max(scores)],
        "mult_best_grid_w": W_GRID[int(np.argmin(scores))],
        "pade_free": pade, "log_corrected": corrected,
        "pade_P": reciprocal_direct(n, p, s, pade),
        "log_corrected_P": reciprocal_direct(n, p, s, corrected, True),
        "polylog": shifted_log(n, p, s, power, path=detailed),
    }
    for beta in (0.25, 0.259):
        fits[f"pade_{beta}"] = reciprocal_fit(n, p, s, fixed=beta)
    if detailed:
        fits["fixed_quarter"] = mult_fit(n, p, s, 0.25, power, fixed=0.25)
        fits["pade_profile"] = {str(q): reciprocal_fit(n, p, s, fixed=q)["chi2"]
                                for q in (.2, .22, .24, .25, .259, .27, .28, .30)}
    mask = n >= 801
    if mask.sum() >= 3:
        fits["pow_ge801"] = log_power(n[mask], p[mask], s[mask])
    return fits
