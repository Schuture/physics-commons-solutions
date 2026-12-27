"""Log-space covariance model and generalized least squares for PC-013894.

The input is the list of *pointwise* means, with their constituent errors
and weights, plus the aligned BMWc table. All temperatures and fourth roots
of susceptibility are in MeV. The model is conditional on the pointwise
weights and Birge factors. It is not an estimate of the collaborations'
unpublished cross-temperature covariances.
"""

import math

import numpy as np
from scipy.interpolate import CubicSpline


def _assert_close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-14, rtol=2e-11)


def _gls(temperatures, means, cov, *, fixed_b=None):
    """Whiten with Cholesky, solve by QR. Use absolute errors throughout."""
    x = np.log(temperatures / 400.0)
    z = np.log(means)
    design = np.column_stack((np.ones(len(x)), -x))
    if fixed_b is not None:
        z = z + fixed_b * x
        design = design[:, :1]
    _assert_close(cov, cov.T)
    lower = np.linalg.cholesky(cov)
    q, r = np.linalg.qr(np.linalg.solve(lower, design), mode="reduced")
    # Influence matrix H = (X' V^-1 X)^-1 X' V^-1.
    influence = np.linalg.solve(r, np.linalg.solve(lower.T, q).T)
    beta = influence @ z
    inv_r = np.linalg.solve(r, np.eye(r.shape[0]))
    param_cov = inv_r @ inv_r.T
    _assert_close(influence @ design, np.eye(design.shape[1]))
    _assert_close(influence @ cov @ influence.T, param_cov)
    resid = np.linalg.solve(lower, z - design @ beta)
    return beta, param_cov, float(resid @ resid), influence


def fit_power_gls(temperatures, means, cov, label, components=None):
    """Fit log(Y/MeV) = log(A/MeV) - b log(T/400 MeV), also at b=2."""
    t = np.asarray(temperatures, float)
    y = np.asarray(means, float)
    v = np.asarray(cov, float)
    if np.any(y <= 0) or np.any(t <= 0) or len(t) < 3 or v.shape != (len(t), len(t)):
        raise ValueError("Check the positive data and covariance dimensions.")
    beta, u, chi2, h = _gls(t, y, v)
    fixed, uf, chi2f, _ = _gls(t, y, v, fixed_b=2.0)
    a, af = math.exp(beta[0]), math.exp(fixed[0])
    jac = np.diag([a, 1.0])
    ab = jac @ u @ jac
    out = {
        "label": label,
        "method": "GLS in ln(chi^1/4 / MeV), absolute covariance, linearized A error",
        "n": len(t),
        "T_range": [float(min(t)), float(max(t))],
        "T_MeV": t.tolist(),
        "A400_free": a,
        "A400_free_err": math.sqrt(ab[0, 0]),
        "b_free": float(beta[1]),
        "b_free_err": math.sqrt(ab[1, 1]),
        "chi2_free": chi2,
        "dof_free": len(t) - 2,
        "cov_logA_b": u.tolist(),
        "cov_A400_b": ab.tolist(),
        "corr_A400_b": float(u[0, 1] / math.sqrt(u[0, 0] * u[1, 1])),
        "A400_b2": af,
        "A400_b2_err": af * math.sqrt(uf[0, 0]),
        "chi2_b2": chi2f,
        "dof_b2": len(t) - 1,
    }
    if components is not None:
        _assert_close(sum(components.values()), v)
        out["influence_logA_b"] = h.tolist()
        # Propagate each independent covariance component through the SAME fit.
        # Their covariances, not the quoted standard deviations, are additive.
        contributions = {}
        for name, part in components.items():
            p = jac @ h @ part @ h.T @ jac
            p = (p + p.T) / 2
            if name == "scale":
                # A constant log shift is exactly an intercept shift.
                # Avoid reporting roundoff as a (possibly negative) variance.
                _assert_close(part, np.full_like(part, part[0, 0]))
                exact = np.diag([a*a*part[0, 0], 0.0])
                _assert_close(p, exact)
                p = exact
            contributions[name] = {
                "A400_err_MeV": math.sqrt(max(0, p[0, 0])),
                "b_err": math.sqrt(max(0, p[1, 1])),
                "cov_A400_b": p.tolist(),
            }
        _assert_close(sum(np.array(p["cov_A400_b"]) for p in contributions.values()), ab)
        out["error_components"] = contributions
    return out


def _covariance_terms(rows, bmwc_table):
    """Build the common covariance for 300-1000 MeV. Shorter fits use submatrices."""
    t = np.array([r["T_MeV"] for r in rows])
    y = np.array([r["chi14_iso_MeV"] for r in rows])
    items = [{v["name"]: v for v in r["inputs"]} for r in rows]

    def relative_error(key):
        return np.array([r[key] for r in rows]) / y

    def weighted(key, field):
        return np.array([d[key]["weight"] * d[key][field] if key in d else 0.0 for d in items]) / y

    # BMWc's value interpolator is a not-a-knot cubic in (log T, log Y).
    # L maps its tabulated log values to those used in each weighted mean.
    tb = np.array([r["T_MeV"] for r in bmwc_table])
    yb = np.array([r["chi14_iso_h2742"] for r in bmwc_table])
    tau = np.array([r["chi14_err_iso_h2742"] for r in bmwc_table]) / yb
    L = CubicSpline(np.log(tb), np.eye(len(tb)))(np.log(t))
    _assert_close(L @ np.log(yb), np.log([d["BMWc16"]["chi14_MeV"] for d in items]))
    a = weighted("BMWc16", "chi14_MeV")
    b = weighted("BMWc16", "err_MeV")
    _assert_close(a * (L @ tau), b)
    # Jacobian of log(mean) wrt the log knot values, times their errors.
    j = (a[:, None] * L) * tau
    spline = j @ j.T
    # The paper gives marginal errors. The comparison curve interpolates
    # fractional errors directly. Preserve those marginals as a floor if
    # independent knot propagation alone would reduce them between knots.
    remainder = b**2 - np.diag(spline)
    if np.min(remainder) < -2e-14:
        raise ValueError("The interpolated BMWc error is smaller than its propagation.")
    remainder[np.isin(t, tb)] = 0
    p = weighted("Pet16_all", "err_MeV")
    other = weighted("Ath22_SP", "err_MeV")**2 + weighted("Bonanno24_PTBC", "err_MeV")**2
    raw = relative_error("stat_single_MeV")
    st = relative_error("stat_birge_MeV")
    scale = relative_error("syst_scale_MeV")
    charm = relative_error("syst_charm_MeV")
    _assert_close(b**2 + p**2 + other, raw**2)
    _assert_close(scale, 0.03)
    parts = {
        "bmwc_knots": spline,
        "bmwc_interpolation_remainder": np.diag(np.maximum(0, remainder)),
        "petreczky_curve": np.outer(p, p),
        "sp_and_ptbc": np.diag(other),
        "birge_excess": np.diag(st**2 - raw**2),
        "scale": np.outer(scale, scale),
        "charm": np.outer(charm, charm),
    }
    v = sum(parts.values())
    _assert_close(np.diag(v), relative_error("tot_iso_MeV")**2)
    # For the sensitivity at rho>0, Corr(knot)=(1-rho)I+rho 11'.
    # Then j @ 1 = b and the interpolation remainder scales by (1-rho).
    _assert_close(j.sum(axis=1), b)
    converted = weighted("Pet16_all", "chi14_MeV") + weighted("Ath22_SP", "chi14_MeV") + weighted("Bonanno24_PTBC", "chi14_MeV")
    _assert_close(a + converted, np.ones_like(t))
    metadata = {
        "T_MeV": t.tolist(),
        "chi14_iso_MeV": y.tolist(),
        "BMWc_knot_T_MeV": tb.tolist(),
        "BMWc_knot_log_errors": tau.tolist(),
        "BMWc_log_spline_L": L.tolist(),
        "BMWc_fraction_of_mean": a.tolist(),
        "BMWc_weighted_log_errors": b.tolist(),
        "Petreczky_weighted_log_errors": p.tolist(),
        "scale_log_shift": scale.tolist(),
        "charm_log_shift": charm.tolist(),
        "converted_fraction_of_mean": converted.tolist(),
    }
    return t, y, parts, metadata


def correlated_fits(curve, bmwc_table):
    """Return both primary GLS fits, the log covariance and sensitivity checks."""
    high = [r for r in curve if 300 <= r["T_MeV"] <= 1000]
    t, y, parts, meta = _covariance_terms(high, bmwc_table)
    v = sum(parts.values())
    bs = np.array(meta["BMWc_weighted_log_errors"])
    p = np.array(meta["Petreczky_weighted_log_errors"])
    cconv = np.array(meta["charm_log_shift"]) * np.array(meta["converted_fraction_of_mean"])
    study_errors = v - parts["scale"] - parts["charm"]
    bm = parts["bmwc_knots"] + parts["bmwc_interpolation_remainder"]
    alt = {
        "scale_charm_shared_only": np.diag(np.diag(study_errors)) + parts["scale"] + parts["charm"],
        "bmwc_knot_rho_0.5": v + 0.5 * (np.outer(bs, bs) - bm),
        "bmwc_knot_rho_0.9": v + 0.9 * (np.outer(bs, bs) - bm),
        "no_interpolation_remainder": v - parts["bmwc_interpolation_remainder"],
        "petreczky_diagonal": v - parts["petreczky_curve"] + np.diag(p**2),
        "charm_on_converted_inputs_only": v - parts["charm"] + np.outer(cconv, cconv),
    }
    info = {
        "description": "Conditional model in ln(chi^1/4 / MeV). Scale and charm are separate coherent modes. Matrix order follows T_MeV. Take the leading 8x8 block for 300-600 MeV.",
        **meta,
        "log_covariance": v.tolist(),
        "correlation": (v / np.sqrt(np.outer(np.diag(v), np.diag(v)))).tolist(),
        "log_covariance_diagonal_by_component": {k: np.diag(a).tolist() for k, a in parts.items()},
        "sensitivity": {},
    }
    fits = []
    for upper in [600, 1000]:
        keep = t <= upper
        block = np.ix_(keep, keep)
        selected = {name: m[block] for name, m in parts.items()}
        label = f"Common scheme GLS (300-{upper})"
        fit = fit_power_gls(t[keep], y[keep], v[block], label, selected)
        fit["log_covariance_condition_number"] = float(np.linalg.cond(v[block]))
        fit["log_covariance_min_eigenvalue"] = float(np.linalg.eigvalsh(v[block])[0])
        fits.append(fit)
        variants = {name: fit_power_gls(t[keep], y[keep], matrix[block], name) for name, matrix in alt.items()}
        at_knot = keep & np.isin(t, meta["BMWc_knot_T_MeV"])
        variants["tabulated_BMWc_temperatures"] = fit_power_gls(
            t[at_knot], y[at_knot], v[np.ix_(at_knot, at_knot)], "No interpolated BMWc inputs"
        )
        info["sensitivity"][f"300-{upper}"] = variants
    return fits, info
