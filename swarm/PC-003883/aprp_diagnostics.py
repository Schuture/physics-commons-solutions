"""Exact grid-cell monthly Approximate Partial Radiative Perturbation (APRP).

Implements Taylor et al. (2007, J. Climate 20, 2530-2543) one-layer two-stream
shortwave decomposition for monthly climatologies (12, nlat, nlon), using:
  rsdt (S), rsut (R_all), rsutcs (R_clr), rsds (Qdn_all), rsdscs (Qdn_clr),
  rsus (Qup_all), rsuscs (Qup_clr), clt (cloud fraction in %).

Sign convention: downward-positive TOA net SW flux = S * (1 - A).
Thus a darkening surface (Delta alpha < 0) gives Delta SW_alb > 0 (warming).

Note: When overcast inversion is numerically ill-conditioned (tiny cloud fraction
c < 0.03 or polar night S < 1 W m^-2), the cell falls back cleanly to clear-sky
(c=0) so no artificial NaN/Inf contamination occurs, and the exact residual
Delta SW_actual - sum(terms) is always returned as a closure check.
"""
import numpy as np


def _albedo_1layer(alpha, mu, gamma):
    """Planetary albedo A = mu * (gamma + alpha - 2*alpha*gamma) / (1 - alpha*gamma)."""
    denom = np.maximum(1.0 - alpha * gamma, 1e-6)
    return mu * (gamma + alpha - 2.0 * alpha * gamma) / denom


def _invert_params(S, R, Qdn, Qup):
    """Invert (S, R, Qdn, Qup) -> (alpha, mu, gamma) with physical clipping."""
    safe_S = np.maximum(S, 1e-6)
    safe_Qdn = np.maximum(Qdn, 1e-6)
    alpha = np.clip(Qup / safe_Qdn, 0.0, 1.0)
    R_hat = np.clip(R / safe_S, 0.0, 1.0)
    Q_hat = np.clip(Qdn / safe_S, 0.0, 1.0)
    # Exact energy conservation in the 1-layer model: mu = R_hat + (1 - alpha) * Q_hat
    mu = np.clip(R_hat + (1.0 - alpha) * Q_hat, 1e-6, 1.0)
    # Exact inversion: gamma = (mu - Q_hat) / (mu - alpha * Q_hat)
    num = mu - Q_hat
    den = np.maximum(mu - alpha * Q_hat, 1e-6)
    gamma = np.clip(num / den, 0.0, 1.0)
    return alpha, mu, gamma


def state_params(rsdt, rsut, rsutcs, rsds, rsdscs, rsus, rsuscs, clt_pct, c_min=0.03, s_min=1.0):
    """Extract (c, alpha_clr, alpha_cld, mu_clr, mu_oc, gamma_clr, gamma_oc, valid)."""
    S = np.asarray(rsdt, dtype=np.float64)
    c = np.clip(np.asarray(clt_pct, dtype=np.float64) / 100.0, 0.0, 1.0)
    R_all = np.asarray(rsut, dtype=np.float64)
    R_clr = np.asarray(rsutcs, dtype=np.float64)
    Qd_all = np.asarray(rsds, dtype=np.float64)
    Qd_clr = np.asarray(rsdscs, dtype=np.float64)
    Qu_all = np.asarray(rsus, dtype=np.float64)
    Qu_clr = np.asarray(rsuscs, dtype=np.float64)

    valid = (S >= s_min) & np.isfinite(S) & np.isfinite(R_all) & np.isfinite(R_clr) & np.isfinite(Qd_all) & np.isfinite(Qd_clr)

    # Clear-sky parameters
    a_clr, mu_clr, g_clr = _invert_params(S, R_clr, Qd_clr, Qu_clr)

    # Overcast fluxes (only reliable when c >= c_min)
    c_safe = np.maximum(c, c_min)
    R_cld = np.where(c >= c_min, (R_all - (1.0 - c) * R_clr) / c_safe, R_clr)
    Qd_cld = np.where(c >= c_min, (Qd_all - (1.0 - c) * Qd_clr) / c_safe, Qd_clr)
    Qu_cld = np.where(c >= c_min, (Qu_all - (1.0 - c) * Qu_clr) / c_safe, Qu_clr)
    R_cld = np.clip(R_cld, 0.0, np.maximum(S, 0.0))
    Qd_cld = np.clip(Qd_cld, 0.0, np.maximum(S, 0.0))
    Qu_cld = np.clip(Qu_cld, 0.0, Qd_cld)
    bad_cld = (c < c_min) | (Qd_cld < 1e-3)
    a_cld, mu_cld, g_cld = _invert_params(S, R_cld, Qd_cld, Qu_cld)
    a_cld = np.where(bad_cld, a_clr, a_cld)
    mu_cld = np.where(bad_cld, mu_clr, mu_cld)
    g_cld = np.where(bad_cld, g_clr, g_cld)

    # Cloud-only parameters (Taylor 2007 Eqs. 14-15)
    mu_oc = np.clip(mu_cld / np.maximum(mu_clr, 1e-6), 0.0, 1.5)
    g_oc = np.clip(1.0 - (1.0 - g_cld) / np.maximum(1.0 - g_clr, 1e-6), 0.0, 1.0)
    c_eff = np.where(c >= c_min, c, 0.0)

    return dict(
        S=S, c=c_eff,
        a_clr=a_clr, a_cld=a_cld,
        mu_clr=mu_clr, mu_oc=mu_oc,
        g_clr=g_clr, g_oc=g_oc,
        R_all=R_all, R_clr=R_clr, valid=valid,
    )


def _plan_albedo(p):
    mu_cld = np.clip(p["mu_clr"] * p["mu_oc"], 0.0, 1.0)
    g_cld = np.clip(1.0 - (1.0 - p["g_clr"]) * (1.0 - p["g_oc"]), 0.0, 1.0)
    A_clr = _albedo_1layer(p["a_clr"], p["mu_clr"], p["g_clr"])
    A_cld = _albedo_1layer(p["a_cld"], mu_cld, g_cld)
    return (1.0 - p["c"]) * A_clr + p["c"] * A_cld


def decompose_aprp(p1, p2, w_lat, month_weights=None):
    """Two-sided APRP decomposition of downward TOA SW change (state 2 - state 1)."""
    S = 0.5 * (p1["S"] + p2["S"])
    valid = p1["valid"] | p2["valid"]

    def zero_invalid(x):
        return np.where(valid & np.isfinite(x), x, 0.0)

    def eval_with(base, overrides):
        q = dict(base)
        q.update(overrides)
        return _plan_albedo(q)

    def two_sided(keys_dict_fn):
        dA_fwd = eval_with(p1, keys_dict_fn(p2)) - _plan_albedo(p1)
        dA_bwd = _plan_albedo(p2) - eval_with(p2, keys_dict_fn(p1))
        return -S * 0.5 * (dA_fwd + dA_bwd)

    dSW_actual = zero_invalid(-(p2["R_all"] - p1["R_all"]))
    dSW_clr_actual = zero_invalid(-(p2["R_clr"] - p1["R_clr"]))
    dSW_model = zero_invalid(-S * (_plan_albedo(p2) - _plan_albedo(p1)))

    dSW_alb = zero_invalid(two_sided(lambda p: {"a_clr": p["a_clr"], "a_cld": p["a_cld"]}))
    dSW_alb_clr_sky = zero_invalid(two_sided(lambda p: {"a_clr": p["a_clr"]}))
    dSW_alb_cld_sky = zero_invalid(two_sided(lambda p: {"a_cld": p["a_cld"]}))

    A1_nc = _albedo_1layer(p1["a_clr"], p1["mu_clr"], p1["g_clr"])
    A2_nc = _albedo_1layer(p2["a_clr"], p2["mu_clr"], p2["g_clr"])
    A_nc_f = _albedo_1layer(p2["a_clr"], p1["mu_clr"], p1["g_clr"])
    A_nc_b = _albedo_1layer(p1["a_clr"], p2["mu_clr"], p2["g_clr"])
    dSW_alb_unmasked = zero_invalid(-S * 0.5 * ((A_nc_f - A1_nc) + (A2_nc - A_nc_b)))

    dSW_cld_amt = zero_invalid(two_sided(lambda p: {"c": p["c"]}))
    dSW_cld_scat = zero_invalid(two_sided(lambda p: {"g_oc": p["g_oc"]}))
    dSW_cld_abs = zero_invalid(two_sided(lambda p: {"mu_oc": p["mu_oc"]}))
    dSW_noncld_scat = zero_invalid(two_sided(lambda p: {"g_clr": p["g_clr"]}))
    dSW_noncld_abs = zero_invalid(two_sided(lambda p: {"mu_clr": p["mu_clr"]}))

    dSW_sum = (dSW_alb + dSW_cld_amt + dSW_cld_scat + dSW_cld_abs
               + dSW_noncld_scat + dSW_noncld_abs)
    dSW_resid = dSW_actual - dSW_sum

    out = dict(
        dSW_actual=dSW_actual, dSW_clr_actual=dSW_clr_actual, dSW_model=dSW_model,
        dSW_alb=dSW_alb, dSW_alb_clr_sky=dSW_alb_clr_sky, dSW_alb_cld_sky=dSW_alb_cld_sky,
        dSW_alb_unmasked=dSW_alb_unmasked,
        dSW_cld_amt=dSW_cld_amt, dSW_cld_scat=dSW_cld_scat, dSW_cld_abs=dSW_cld_abs,
        dSW_cld_total=dSW_cld_amt + dSW_cld_scat + dSW_cld_abs,
        dSW_noncld_scat=dSW_noncld_scat, dSW_noncld_abs=dSW_noncld_abs,
        dSW_noncld_total=dSW_noncld_scat + dSW_noncld_abs,
        dSW_resid=dSW_resid,
    )
    if dSW_actual.ndim == 3:
        if month_weights is None:
            mw = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31], dtype=np.float64)
        else:
            mw = np.asarray(month_weights, dtype=np.float64)
        mw = mw / mw.sum()
        ann_maps = {k: np.tensordot(mw, v, axes=([0], [0])) for k, v in out.items()}
        W = w_lat[:, None] * np.ones((1, dSW_actual.shape[2])) / dSW_actual.shape[2]
        glob = {k: float((v * W).sum()) for k, v in ann_maps.items()}
        return glob, ann_maps
    else:
        W = w_lat[:, None] * np.ones((1, dSW_actual.shape[1])) / dSW_actual.shape[1]
        glob = {k: float((v * W).sum()) for k, v in out.items()}
        return glob, out


if __name__ == "__main__":
    S = np.full((12, 4, 4), 200.0)
    c = np.zeros_like(S)
    def make_state(a, mu=0.8, g=0.1):
        Qd = S * mu * (1.0 - g) / (1.0 - a * g)
        Qu = a * Qd
        R = S * mu * (g + a - 2 * a * g) / (1.0 - a * g)
        return state_params(S, R, R, Qd, Qd, Qu, Qu, c)
    p1 = make_state(0.8)
    p2 = make_state(0.2)
    g, _ = decompose_aprp(p1, p2, np.full(4, 0.25))
    assert abs(g["dSW_resid"]) < 1e-10, f"Residual too large: {g['dSW_resid']}"
    assert abs(g["dSW_alb"] - g["dSW_actual"]) < 1e-10
    assert abs(g["dSW_cld_total"]) < 1e-10
    assert abs(g["dSW_noncld_total"]) < 1e-10
    assert g["dSW_alb"] > 0.0
    g0, _ = decompose_aprp(p1, p1, np.full(4, 0.25))
    assert max(abs(v) for v in g0.values()) < 1e-12
    def make_cloudy(a, c_val=0.7, mu_clr=0.85, g_clr=0.1, mu_oc=0.9, g_oc=0.5):
        mu_cld = mu_clr * mu_oc
        g_cld = 1.0 - (1.0 - g_clr) * (1.0 - g_oc)
        Qd_clr = S * mu_clr * (1.0 - g_clr) / (1.0 - a * g_clr)
        Qu_clr = a * Qd_clr
        R_clr = S * mu_clr * (g_clr + a - 2 * a * g_clr) / (1.0 - a * g_clr)
        Qd_cld = S * mu_cld * (1.0 - g_cld) / (1.0 - a * g_cld)
        Qu_cld = a * Qd_cld
        R_cld = S * mu_cld * (g_cld + a - 2 * a * g_cld) / (1.0 - a * g_cld)
        return state_params(
            S,
            (1 - c_val) * R_clr + c_val * R_cld, R_clr,
            (1 - c_val) * Qd_clr + c_val * Qd_cld, Qd_clr,
            (1 - c_val) * Qu_clr + c_val * Qu_cld, Qu_clr,
            np.full_like(S, c_val * 100.0),
        )
    gc, _ = decompose_aprp(make_cloudy(0.8), make_cloudy(0.2), np.full(4, 0.25))
    assert abs(gc["dSW_resid"]) < 1e-10, f"Cloudy residual: {gc['dSW_resid']}"
    assert abs(gc["dSW_alb"] - gc["dSW_actual"]) < 1e-10
    assert 0.2 < gc["dSW_alb"] / gc["dSW_alb_unmasked"] < 0.8
    print("APRP self-test PASSED:", {k: round(gc[k], 4) for k in ["dSW_actual", "dSW_alb", "dSW_alb_unmasked", "dSW_resid"]})
    print("  cloud masking ratio =", round(gc["dSW_alb"] / gc["dSW_alb_unmasked"], 4))
