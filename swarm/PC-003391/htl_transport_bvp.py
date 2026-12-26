#!/usr/bin/env python3
"""PC-003391. Direct sampling test of the submitted scalar HTL diffusion model.

The comparison changes the dispersive input in a model of the same force.
It cannot measure an extra CP source. All four regulators use the same
on-shell nodes within each model. No interpolation inside the active wall.
See solution.md for the assumptions, normalization and limitations.
"""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy import integrate, linalg, optimize
from numpy.polynomial.legendre import leggauss

REGULATORS = ("soft_gam", "abs_gam", "sqrt_abs_gam", "complex_re")
CASES = (
    (601, 28, 16),
    (901, 28, 16),
    (1161, 28, 16),
    (2401, 28, 16),
    (1161, 48, 16),
    (1161, 28, 24),
    (1161, 48, 24),
    (2401, 48, 24),
)
CONTROL_CASES = ((1161, 28, 16), (1161, 48, 24))
TEMPERATURE = 100.0
PARAMETERS = dict(
    T_GeV=TEMPERATURE,
    m0_over_T=0.70,
    dtheta=0.15,
    Lw_T=5.0,
    vw=0.10,
    D_T=6.0,
    c_M_GeV2=0.015,
    gamma_reg_GeV=11.5,
    p_max_T=10.0,
    z_min_T=-400.0,
    z_max_T=120.0,
    rel_wall_cut=1e-9,
    mass_step_fraction=1e-3,
)


def sm_top_thermal_masses(T: float = 100.0, scale: str = "EW") -> dict:
    """
    Standard Model 1-loop HTL thermal masses for t_L (Q_L) and t_R:
      m_{t_L}^2 = (g_s^2/6 + 3 g^2/32 + g'^2/288 + y_t^2/16) T^2
      m_{t_R}^2 = (g_s^2/6 + g'^2/18 + y_t^2/8) T^2
    Note: m_T is the k=0 plasma mass; large-k asymptotic mass is sqrt(2) * m_T.
    """
    if scale == "EW":
        # Near mu ~ M_Z - T (~100 GeV)
        g_s, g, gp, y_t = 1.22, 0.652, 0.357, 0.99
    elif scale == "piT":
        # Approximate MS-bar couplings at mu = pi T ~ 314 GeV (1-loop running from M_Z/m_t)
        g_s, g, gp, y_t = 1.12, 0.646, 0.360, 0.93
    else:
        raise ValueError(f"Unknown scale: {scale}")

    mL2_T2 = g_s**2 / 6.0 + 3.0 * g**2 / 32.0 + gp**2 / 288.0 + y_t**2 / 16.0
    mR2_T2 = g_s**2 / 6.0 + gp**2 / 18.0 + y_t**2 / 8.0
    return {
        "scale": scale,
        "T": T,
        "g_s": g_s,
        "g": g,
        "gp": gp,
        "y_t": y_t,
        "mL_over_T": math.sqrt(mL2_T2),
        "mR_over_T": math.sqrt(mR2_T2),
        "mL2_over_T2": mL2_T2,
        "mR2_over_T2": mR2_T2,
        "dm2_over_T2": mR2_T2 - mL2_T2,
        "mL": math.sqrt(mL2_T2) * T,
        "mR": math.sqrt(mR2_T2) * T,
        "m_avg_over_T": math.sqrt(0.5 * (mL2_T2 + mR2_T2)),
    }


def htl_derivs_real(
    Er: np.ndarray | float,
    pr: np.ndarray | float,
    mI: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """
    Analytic (A0, As, dA0/dEr, dA0/dpr, dAs/dEr, dAs/dpr) in the timelike region |Er| > pr.
    From Q0'(x) = 1 / (1 - x^2):
      dA0/dEr = 1 - (m^2 / p^2) * 1/(1 - x^2) = 1 + m^2 / (E^2 - p^2)
      dA0/dp  = (m^2 / p^2) [ Q0(x) + x / (1 - x^2) ]
      dAs/dEr = -(m^2 / p^2) [ Q0(x) + x / (1 - x^2) ] = -dA0/dp  (exact!)
      dAs/dp  = 1 - (m^2 / p^2) [ 1 - 2 x Q0(x) - x^2 / (1 - x^2) ]
    """
    Er_a, pr_a = np.broadcast_arrays(np.asarray(Er, float), np.asarray(pr, float))
    shape = Er_a.shape
    ef, pf = Er_a.ravel(), pr_a.ravel()
    m2 = mI * mI
    if m2 == 0.0:
        z = np.zeros(ef.size)
        o = np.ones(ef.size)
        return (
            ef.reshape(shape),
            pf.reshape(shape),
            o.reshape(shape),
            z.reshape(shape),
            z.reshape(shape),
            o.reshape(shape),
        )

    A0 = np.empty(ef.size)
    As = np.empty(ef.size)
    dA0E = np.empty(ef.size)
    dA0p = np.empty(ef.size)
    dAsE = np.empty(ef.size)
    dAsp = np.empty(ef.size)

    small_p = pf < 1e-2 * np.abs(ef)
    if np.any(small_p):
        es, ps = ef[small_p], pf[small_p]
        e2 = es * es
        r = ps / es
        r2 = r * r
        A0[small_p] = es - (m2 / es) * (1.0 + r2 / 3.0 + r2**2 / 5.0 + r2**3 / 7.0 + r2**4 / 9.0)
        As[small_p] = ps * (
            1.0 - (m2 / e2) * (1.0 / 3.0 + r2 / 5.0 + r2**2 / 7.0 + r2**3 / 9.0 + r2**4 / 11.0)
        )
        dA0E[small_p] = 1.0 + (m2 / e2) * (1.0 + r2 + r2**2 + r2**3 + r2**4)
        # dA0/dp = -(m^2/e^2) * (2/3 r + 4/5 r^3 + 6/7 r^5 + 8/9 r^7)
        dA0p[small_p] = (
            -(m2 / e2) * r * (2.0 / 3.0 + 4.0 / 5.0 * r2 + 6.0 / 7.0 * r2**2 + 8.0 / 9.0 * r2**3)
        )
        dAsE[small_p] = -dA0p[small_p]
        dAsp[small_p] = 1.0 - (m2 / e2) * (
            1.0 / 3.0 + 3.0 / 5.0 * r2 + 5.0 / 7.0 * r2**2 + 7.0 / 9.0 * r2**3 + 9.0 / 11.0 * r2**4
        )

    big_p = ~small_p
    if np.any(big_p):
        eb, pb = ef[big_p], np.maximum(pf[big_p], 1e-300)
        x = eb / pb
        Q0 = 0.5 * np.log(np.abs((x + 1.0) / np.maximum(np.abs(x - 1.0), 1e-15)))
        denom = eb * eb - pb * pb
        one_mx2_inv = (pb * pb) / (-denom)
        A0[big_p] = eb - (m2 / pb) * Q0
        As[big_p] = pb + (m2 / pb) * (1.0 - x * Q0)
        dA0E[big_p] = 1.0 + m2 / denom
        term = Q0 + x * one_mx2_inv
        dA0p[big_p] = (m2 / (pb * pb)) * term
        dAsE[big_p] = -dA0p[big_p]
        dAsp[big_p] = 1.0 - (m2 / (pb * pb)) * (1.0 - 2.0 * x * Q0 - x * x * one_mx2_inv)

    return tuple(arr.reshape(shape) for arr in (A0, As, dA0E, dA0p, dAsE, dAsp))


def find_mixed_htl_poles_pos(pr: float, h: int, mD: float, mL: float, mR: float) -> list[float]:
    """Original sign-change search in log(E-p), for positive quadrature p.

    A finite search can miss close pairs and poles too close to the light
    cone. Retain this prescription for the grid comparison only.
    """
    if pr <= 0:
        raise ValueError("Use positive radial nodes")

    def D0_logd(logd: float) -> float:
        d = math.exp(logd)
        E = pr + d
        x = 1.0 + d / pr
        Q0 = 0.5 * (math.log(x + 1.0) - logd + math.log(pr))
        AL0 = E - (mL * mL / pr) * Q0
        ALs = pr + (mL * mL / pr) * (1.0 - x * Q0)
        AR0 = E - (mR * mR / pr) * Q0
        ARs = pr + (mR * mR / pr) * (1.0 - x * Q0)
        return (AL0 + h * ALs) * (AR0 - h * ARs) - mD * mD

    m_hi = max(mL, mR)
    d_max = math.sqrt(pr * pr + mD * mD + 4.0 * m_hi * m_hi) + 2.0 * m_hi - pr + 1.0
    log_min = max(-45.0, math.log(2.0 * pr) - 2.2 * pr * pr / max(m_hi * m_hi, 1e-6) - 8.0)
    log_max = math.log(d_max)
    if log_min <= -45.0:
        grid = np.linspace(-30.0, log_max, 80)
    else:
        grid = np.linspace(log_min, log_max, 120)
    d_g = np.exp(grid)
    E_g = pr + d_g
    x_g = 1.0 + d_g / pr
    Q0_g = 0.5 * (np.log(x_g + 1.0) - grid + math.log(pr))
    inv_p = 1.0 / pr
    AL0_g = E_g - (mL * mL * inv_p) * Q0_g
    ALs_g = pr + (mL * mL * inv_p) * (1.0 - x_g * Q0_g)
    AR0_g = E_g - (mR * mR * inv_p) * Q0_g
    ARs_g = pr + (mR * mR * inv_p) * (1.0 - x_g * Q0_g)
    vals = (AL0_g + h * ALs_g) * (AR0_g - h * ARs_g) - mD * mD
    roots = []
    sign_ch = np.where(vals[:-1] * vals[1:] < 0.0)[0]
    for i in sign_ch:
        lg = optimize.brentq(D0_logd, float(grid[i]), float(grid[i + 1]), xtol=1e-13, rtol=1e-13)
        roots.append(pr + math.exp(lg))
    zeros = np.where(vals == 0.0)[0]
    for i in zeros:
        roots.append(float(E_g[i]))
    out = []
    for r in sorted(roots):
        if not out or abs(r - out[-1]) > 1e-11 * max(1.0, r):
            out.append(r)
    return out


def _gauss_p(nk, mL, mR, T, pmax_T):
    edges = [0.0, 0.45 * max(mL, mR), 1.6 * max(mL, mR), 3.0 * T, pmax_T * T]
    x, w = leggauss(max(nk // 4, 8))  # nk=28 requests 8 nodes in each panel
    return (
        np.concatenate([0.5 * (b - a) * x + 0.5 * (a + b) for a, b in zip(edges, edges[1:])]),
        np.concatenate([0.5 * (b - a) * w for a, b in zip(edges, edges[1:])]),
    )


def _gauss_angles(q, nct, rules):
    """Split cos(theta) at wall-frame k_z = 0 where the spin weight jumps."""
    x, w, y, v = rules
    c = np.broadcast_to(x, (q.size, nct)).copy()
    wc = np.broadcast_to(w, c.shape).copy()
    sel = (q > -1 + 1e-12) & (q < 1 - 1e-12)
    a = q[sel, None]
    c[sel, : nct // 2] = 0.5 * (a + 1) * y + 0.5 * (a - 1)
    c[sel, nct // 2 :] = 0.5 * (1 - a) * y + 0.5 * (a + 1)
    wc[sel, : nct // 2] = 0.5 * (a + 1) * v
    wc[sel, nct // 2 :] = 0.5 * (1 - a) * v
    return c, wc


def _slope(left, right, h):
    L, Ls, LE, Lp, LsE, Lsp = left
    R, Rs, RE, Rp, RsE, Rsp = right
    xl, xr = L + h * Ls, R - h * Rs
    dE = (LE + h * LsE) * xr + xl * (RE - h * RsE)
    dp = (Lp + h * Lsp) * xr + xl * (Rp - h * Rsp)
    return xl, xr, dE, dp


def _longitudinal(Er_arr, pr_arr, ct_arr, k0w_arr, kz_arr, gw, v_w, mIv, terms):
    """Wall-frame longitudinal components and fixed-energy derivatives."""
    A0r, Asr, dA0E, dA0p, dAsE, dAsp = terms
    pr_safe = np.maximum(pr_arr, 1e-30)
    small = pr_arr < 1e-2 * np.abs(Er_arr)
    m2 = mIv * mIv
    e2 = np.maximum(Er_arr * Er_arr, 1e-30)
    r2 = (pr_arr / np.maximum(np.abs(Er_arr), 1e-30)) ** 2
    oma_s = 1.0 - (m2 / e2) * (1.0 / 3.0 + r2 / 5.0 + r2**2 / 7.0)
    b_s = (2.0 * m2 / (3.0 * np.maximum(np.abs(Er_arr), 1e-30))) * (1.0 + r2 / 5.0 + 3.0 * r2**2 / 35.0)
    daE_s = -2.0 * (m2 / (e2 * np.maximum(np.abs(Er_arr), 1e-30))) * (1.0 / 3.0 + 2.0 * r2 / 5.0)
    dap_s = (m2 / e2) * (2.0 * pr_arr / (5.0 * e2))
    dbE_s = -(2.0 * m2 / (3.0 * e2)) * (1.0 + 3.0 * r2 / 5.0)
    dbp_s = (2.0 * m2 / (3.0 * np.maximum(np.abs(Er_arr), 1e-30))) * (2.0 * pr_arr / (5.0 * e2))

    oma_b = Asr / pr_safe
    b_b = oma_b * Er_arr - A0r
    d_oma_dE_b = dAsE / pr_safe
    d_oma_dp_b = (dAsp * pr_safe - Asr) / (pr_safe * pr_safe)
    daE_b, dap_b = -d_oma_dE_b, -d_oma_dp_b
    dbE_b = d_oma_dE_b * Er_arr + oma_b - dA0E
    dbp_b = d_oma_dp_b * Er_arr - dA0p

    one_ma = np.where(small, oma_s, oma_b)
    b_ = np.where(small, b_s, b_b)
    da_dE = np.where(small, daE_s, daE_b)
    da_dp = np.where(small, dap_s, dap_b)
    db_dE = np.where(small, dbE_s, dbE_b)
    db_dp = np.where(small, dbp_s, dbp_b)

    d_oma_dkzw = -(gw * v_w * da_dE + gw * ct_arr * da_dp)
    d_b_dkzw = gw * v_w * db_dE + gw * ct_arr * db_dp
    dA0w_dkzw = d_oma_dkzw * k0w_arr - gw * d_b_dkzw
    dAzw_dkzw = d_oma_dkzw * kz_arr + one_ma + gw * v_w * d_b_dkzw
    Az_term = one_ma * kz_arr + gw * v_w * b_
    return dA0w_dkzw, dAzw_dkzw, Az_term


def regulator(Q, gamma, name):
    """The four functions of Q in the submitted model at strictly positive gamma."""
    if gamma <= 0:
        raise ValueError("The diagnostic is defined for positive regulator only")
    if name == "soft_gam":
        return (Q * Q + gamma**4) ** (-0.25)
    if name == "abs_gam":
        return 1.0 / np.sqrt(np.maximum(Q, 0.0) + gamma * gamma)
    if name == "sqrt_abs_gam":
        return 1.0 / np.sqrt(np.abs(Q) + gamma * gamma)
    if name == "complex_re":
        return np.real(1.0 / (np.sqrt(Q + 0j) + 1j * gamma))
    raise ValueError(name)


def _shift(E, p, c, k0, kz, h, mL, mR, vw, gw, gamma, names):
    """Energy shift per m_D^2 theta' in the scalar ansatz, for all prescriptions."""
    left, right = htl_derivs_real(E, p, mL), htl_derivs_real(E, p, mR)
    _, _, dE, dp = _slope(left, right, h)
    vr = -dp / np.where(abs(dE) > 1e-30, dE, 1e-30)
    slope = gw * dE * (1.0 - vw * vr * c)
    inv = 1.0 / np.where(np.abs(slope) > 1e-30, slope, 1e-30)
    L0k, Lzk, Lz = _longitudinal(E, p, c, k0, kz, gw, vw, mL, left)
    R0k, Rzk, Rz = _longitudinal(E, p, c, k0, kz, gw, vw, mR, right)
    a = 0.5 * (left[0] + right[0])
    b = 0.5 * (left[1] + right[1])
    az = 0.5 * (Lz + Rz)
    diff = 0.5 * (Lz - Rz)
    Q = a * a - b * b + az * az
    P, B = 0.5 * (Lzk + Rzk), 0.5 * (L0k - R0k)
    s = h * np.sign(kz)
    # This is the original three-part expression summed at each node.
    # The ratio is clipped in this model even after applying the regulator.
    factors = np.stack([regulator(Q, gamma, name) for name in names])
    rho = np.clip(diff * factors, -0.5, 0.5)
    ref = -(s * P * factors) * inv
    even = -((-B + rho * P) * factors / (1 - rho * rho)) * inv
    odd = -(s * (rho * rho * P - rho * B) * factors / (1 - rho * rho)) * inv
    return ref + even + odd, Q


def _at_point(m, mp, tp, tpp, T, vw, mL, mR, radial, n_ct, rules, gamma, names, step):
    """Vectorize the old scalar integrand over poles and angles at one wall site."""
    nodes = []
    for p, wp in zip(*radial):
        for h in (1, -1):
            for E in find_mixed_htl_poles_pos(float(p), h, m, mL, mR):
                if E > p + 1e-12 * max(1.0, p) and E / T <= 700.0:
                    nodes.append((p, wp, h, E))
    p, wp, h, E = np.array(nodes).T
    xl, xr, dE, dp = _slope(htl_derivs_real(E, p, mL), htl_derivs_real(E, p, mR), h)
    keep = (np.abs(dE) >= 1e-12) & (np.abs(xl + xr) >= 1e-30)
    p, wp, h, E, xl, xr, dE, dp = (x[keep, None] for x in (p, wp, h, E, xl, xr, dE, dp))
    vr = -dp / dE
    weight = (xr / (xl + xr)) * (np.abs(xl + xr) / np.abs(dE))
    f = 1.0 / (np.exp(E / T) + 1.0)
    fp = -f * (1.0 - f) / T
    gw = 1.0 / math.sqrt(1.0 - vw * vw)
    c, wc = _gauss_angles((vw * E / p).ravel(), n_ct, rules)
    measure = wp * p * p / (4.0 * math.pi * math.pi) * wc
    k0 = gw * (E - vw * p * c)
    kz = gw * (p * c - vw * E)
    vz = (vr * c - vw) / (1.0 - vw * vr * c)
    inv_slope = 1.0 / (gw * dE * (1.0 - vw * vr * c))

    def expand(x):
        return np.broadcast_to(x, c.shape)

    F, Q = _shift(expand(E), expand(p), c, k0, kz, h, mL, mR, vw, gw, gamma, names)
    # Original one-sided difference at fixed wall (k_z,k_parallel).
    # Take the predictor and one residual correction with the old slope.
    dm = step * max(m, 1.0)
    m2 = m + dm
    kp2 = p * p * np.maximum(1.0 - c * c, 0.0)

    def transform(x):
        E2 = gw * (x + vw * kz)
        pz2 = gw * (kz + vw * x)
        p2 = np.sqrt(kp2 + pz2 * pz2)
        good = np.all(E2 > p2 * (1.0 + 1e-10), axis=1)
        return E2, p2, pz2, good

    k02 = k0 + (m2 * m2 - m * m) * inv_slope
    E2, p2, _, ok = transform(k02)
    L, Ls = htl_derivs_real(E2[ok], p2[ok], mL)[:2]
    R, Rs = htl_derivs_real(E2[ok], p2[ok], mR)[:2]
    residual = (L + h[ok] * Ls) * (R - h[ok] * Rs) - m2 * m2
    k02[ok] -= residual * inv_slope[ok]
    E2, p2, pz2, ok2 = transform(k02)
    ok &= ok2
    dF = np.zeros_like(F)
    F2, _ = _shift(
        E2[ok], p2[ok], pz2[ok] / p2[ok], k02[ok], kz[ok], h[ok], mL, mR, vw, gw, gamma, names
    )
    dF[:, ok] = (F2 - F[:, ok]) / dm
    derivative = (2 * m * mp * tp + m * m * tpp) * F + m * m * tp * mp * dF
    source = measure * (vw * gw * fp) * weight * derivative
    kin = measure * (-2.0 * fp * weight)
    return (
        source.sum(axis=(1, 2)),
        (vz * source).sum(axis=(1, 2)),
        kin.sum(),
        (kin * vz * vz).sum(),
        int((Q <= 0).sum()),
        Q.size,
        int((~ok).sum()),
    )


def wall_frame_moments_and_sources(
    z_grid,
    mD_z,
    mDp_z,
    theta_p_z,
    theta_pp_z,
    mD_pp_z,
    T,
    v_w,
    mL,
    mR,
    mode="full_mix",
    n_k=28,
    n_ct=16,
    k_max_T=10.0,
    gamma_reg=11.5,
    reg_mode="soft_gam",
    *,
    rel_cut=1e-9,
    step=1e-3,
):
    """Evaluate every active site directly. reg_mode='all' batches the four cases.

    Retain the submitted argument order. 'sc_htl' uses the rms thermal mass
    at the same regulator as 'full_mix'. No weak or nondegenerate variants.
    """
    if n_ct < 16 or n_ct % 2:
        raise ValueError("Use an even angular order >= 16")
    radial = _gauss_p(n_k, mL, mR, T, k_max_T)
    if mode == "sc_htl":
        mL = mR = math.sqrt(0.5 * (mL * mL + mR * mR))
    elif mode != "full_mix":
        raise ValueError(mode)
    rules = (*leggauss(n_ct), *leggauss(n_ct // 2))
    names = REGULATORS if reg_mode == "all" else (reg_mode,)
    nz = len(z_grid)
    S0, S1 = np.zeros((2, len(names), nz))
    K1, K5 = np.zeros((2, nz))
    active = (abs(theta_p_z) > rel_cut * max(abs(theta_p_z).max(), 1e-30)) | (
        abs(mDp_z) > rel_cut * max(abs(mDp_z).max(), 1e-30)
    )
    indices = np.union1d(np.flatnonzero(active), [0, nz - 1])
    nneg = ntotal = nguard = 0
    for i in indices:
        (S0[:, i], S1[:, i], K1[i], K5[i], neg, total, guard) = _at_point(
            float(mD_z[i]),
            float(mDp_z[i]),
            float(theta_p_z[i]),
            float(theta_pp_z[i]),
            T,
            v_w,
            mL,
            mR,
            radial,
            n_ct,
            rules,
            gamma_reg,
            names,
            step,
        )
        nneg += neg
        ntotal += total
        nguard += guard
    # Drop the inactive sources. Use linear interpolation only for the two
    # slowly varying coefficients in the inactive tails.
    S0[:, ~active] = S1[:, ~active] = 0.0
    for arr in (K1, K5):
        arr[~active] = np.interp(z_grid[~active], z_grid[indices], arr[indices])
    if not (np.isfinite(S0).all() and np.isfinite(S1).all() and (K1 > 0).all() and (K5 > 0).all()):
        raise ArithmeticError("Invalid moments")
    diag = dict(
        active=int(active.sum()),
        evaluated=len(indices),
        Q_nonpositive=nneg,
        angular_nodes=ntotal,
        guarded_pole_rows=nguard,
    )
    data = {
        name: dict(S0=S0[i], S1=S1[i], K1=K1, K5=K5, diag_counts=diag) for i, name in enumerate(names)
    }
    return data if reg_mode == "all" else data[reg_mode]


def solve_diffusion_bvp_fd(z, S0, S1, K1, K5, Gamma_M, D, v_w):
    """Uniform centered differences and Robin BCs, preserving the submitted BVP.

    Gamma_M in this function is the coefficient multiplying the chemical
    potential, with dimension E^3. The rate entering the BVP is 2 Gamma_M/K1.
    N_sym uses the original trapezoid through the last grid point z <= 0.
    N_to_zero appends the fraction of the final cell by linear interpolation.
    """
    nz = len(z)
    dz = z[1] - z[0]
    if not np.allclose(np.diff(z), dz, rtol=1e-10, atol=1e-12):
        raise ValueError("uniform grid required")
    S_eff = S0 - np.gradient((K1 / K5) * D * S1, z, edge_order=2)
    Gamma_eff = 2.0 * Gamma_M / K1
    cm = D / (dz * dz) + v_w / (2 * dz)
    cp = D / (dz * dz) - v_w / (2 * dz)
    ab = np.zeros((3, nz))
    ab[1] = -2 * D / (dz * dz) - Gamma_eff
    ab[2, :-1] = cm
    ab[0, 1:] = cp
    # Ghost points from n' = (vw/D)n at left and n' = -kappa_R n at right.
    ab[1, 0] -= 2 * dz * (v_w / D) * cm
    ab[0, 1] = 2 * D / (dz * dz)
    kappa_R = (math.sqrt(v_w * v_w + 4 * D * float(Gamma_eff[-1])) - v_w) / (2 * D)
    ab[1, -1] -= 2 * dz * kappa_R * cp
    ab[2, -2] = 2 * D / (dz * dz)
    n = linalg.solve_banded((1, 1), ab, -S_eff)
    residual = ab[1] * n + S_eff
    residual[:-1] += ab[0, 1:] * n[1:]
    residual[1:] += ab[2, :-1] * n[:-1]
    rel = float(np.max(abs(residual)) / max(np.max(abs(S_eff)), 1e-30))
    last = np.flatnonzero(z <= 0)[-1]
    N = float(np.trapezoid(n[: last + 1], z[: last + 1]))
    N0 = N + 0.5 * (-z[last]) * (n[last] + np.interp(0.0, z, n))
    return dict(
        nL=n,
        N_sym=N,
        N_to_zero=float(N0),
        S_eff=S_eff,
        Gamma_eff=Gamma_eff,
        kappa_R=kappa_R,
        max_residual_over_max_source=rel,
    )


def flux_control(z, mom, Gamma_M, D, vw, tol=1e-8):
    """Independent collocation control on a fixed set of direct source samples.

    Use the two fields n and J = D n' - vw n - F with F = D K1 S1 / K5.
    This avoids applying a difference stencil to F. Only the control uses
    piecewise-linear interpolation inside the active wall. Its N is integrated
    to exactly zero from the collocation polynomial.
    """
    K1, K5 = mom["K1"], mom["K5"]
    F = D * (K1 / K5) * mom["S1"]
    S0 = mom["S0"]
    rate = 2 * Gamma_M / K1
    alpha = (math.sqrt(vw * vw + 4 * D * float(rate[-1])) + vw) / 2

    def equations(x, y):
        density, flux = y
        return np.vstack(
            (
                (flux + vw * density + np.interp(x, z, F)) / D,
                np.interp(x, z, rate) * density - np.interp(x, z, S0),
            )
        )

    def boundary(left, right):
        return np.array([left[1] + F[0], right[1] + alpha * right[0] + F[-1]])

    ans = integrate.solve_bvp(equations, boundary, z, np.zeros((2, len(z))), tol=tol, max_nodes=25000)
    if not ans.success:
        raise ArithmeticError(ans.message)
    return dict(
        tol=tol,
        max_rms_residual=float(np.max(ans.rms_residuals)),
        nodes=ans.x.size,
        N_to_zero=float(ans.sol.integrate(z[0], 0.0)[0]),
    )


def wall_profile(z: np.ndarray, L_w: float, m0: float, dtheta: float, factor3: bool = False) -> tuple:
    """
    Standard kink bubble wall:
      f(z) = (1 + tanh(a * z / L_w)) / 2  (a = 1 standard EWBG; a = 3 matches 2611.38991 Eq. (6.1)).
    """
    a = 3.0 if factor3 else 1.0
    u = a * z / L_w
    th = np.tanh(u)
    sech2 = 1.0 / (np.cosh(np.clip(u, -350, 350)) ** 2)
    f = 0.5 * (1.0 + th)
    fp = 0.5 * (a / L_w) * sech2
    fpp = -((a / L_w) ** 2) * th * sech2
    return m0 * f, m0 * fp, m0 * fpp, dtheta * fp, dtheta * fpp


def wall_case(nz, nk, nct, *, params=PARAMETERS):
    """One joint grid. The wall inputs, radial panels and regulator match by pair."""
    T = params["T_GeV"]
    vw = params["vw"]
    sm = sm_top_thermal_masses(T)
    z = np.linspace(params["z_min_T"] / T, params["z_max_T"] / T, nz)
    m, mp, mpp, tp, tpp = wall_profile(z, params["Lw_T"] / T, params["m0_over_T"] * T, params["dtheta"])
    Gamma_M = params["c_M_GeV2"] * (m * m) / T
    data = {}
    control = {}
    for mode in ("sc_htl", "full_mix"):
        moments = wall_frame_moments_and_sources(
            z,
            m,
            mp,
            tp,
            tpp,
            mpp,
            T,
            vw,
            sm["mL"],
            sm["mR"],
            mode=mode,
            n_k=nk,
            n_ct=nct,
            k_max_T=params["p_max_T"],
            gamma_reg=params["gamma_reg_GeV"],
            reg_mode="all",
            rel_cut=params["rel_wall_cut"],
            step=params["mass_step_fraction"],
        )
        data[mode] = {}
        for name, mom in moments.items():
            bvp = solve_diffusion_bvp_fd(
                z, mom["S0"], mom["S1"], mom["K1"], mom["K5"], Gamma_M, params["D_T"] / T, vw
            )
            data[mode][name] = dict(
                N_sym=bvp["N_sym"],
                N_to_zero=bvp["N_to_zero"],
                max_residual_over_max_source=bvp["max_residual_over_max_source"],
            )
        data[mode]["sampling"] = moments[REGULATORS[0]]["diag_counts"]
        if (nz, nk, nct) in CONTROL_CASES:
            control[mode] = flux_control(z, moments["complex_re"], Gamma_M, params["D_T"] / T, vw)
    result = dict(
        nz=nz,
        nk_input=nk,
        n_p_actual=4 * max(nk // 4, 8),
        n_ct=nct,
        last_nonpositive_zT=float(z[z <= 0][-1] * T),
    )
    for mode in data:
        result[mode] = data[mode]
    for N, key in [("N_sym", "R_percent"), ("N_to_zero", "R_to_zero_percent")]:
        result[key] = {
            name: 100 * (data["full_mix"][name][N] / data["sc_htl"][name][N] - 1) for name in REGULATORS
        }
    if control:
        ratio = control["full_mix"]["N_to_zero"] / control["sc_htl"]["N_to_zero"]
        result["complex_re_flux_control"] = dict(
            **control,
            R_to_zero_percent=100 * (ratio - 1),
            change_vs_fd_to_zero_pp=100 * (ratio - 1) - result["R_to_zero_percent"]["complex_re"],
        )
    return result


def changes(rows):
    """Signed movements of the matched comparison, in percentage points."""
    lookup = {(r["nz"], r["nk_input"], r["n_ct"]): r for r in rows}
    out = []
    for a, b in [
        ((601, 28, 16), (901, 28, 16)),
        ((901, 28, 16), (1161, 28, 16)),
        ((1161, 28, 16), (2401, 28, 16)),
        ((1161, 28, 16), (1161, 48, 16)),
        ((1161, 28, 16), (1161, 28, 24)),
        ((1161, 28, 16), (1161, 48, 24)),
        ((2401, 28, 16), (2401, 48, 24)),
        ((1161, 48, 24), (2401, 48, 24)),
    ]:
        if a in lookup and b in lookup:
            delta = {
                name: lookup[b]["R_percent"][name] - lookup[a]["R_percent"][name] for name in REGULATORS
            }
            out.append(dict(before=a, after=b, percentage_points=delta))
    return out


def run(cases=CASES):
    rows = []
    for nz, nk, nct in cases:
        row = wall_case(nz, nk, nct)
        rows.append(row)
        print(
            nz,
            nk,
            nct,
            "active",
            row["full_mix"]["sampling"]["active"],
            *(f"{k} {v:+.6f}" for k, v in row["R_percent"].items()),
            flush=True,
        )
    return dict(
        scope="Grid diagnostics only. No density interval or zero-regulator extrapolation.",
        parameters=PARAMETERS,
        inputs=sm_top_thermal_masses(TEMPERATURE),
        rows=rows,
        changes=changes(rows),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case",
        type=int,
        nargs=3,
        action="append",
        metavar=("NZ", "NK", "NCT"),
        help="run just this grid (repeatable), default runs the grid comparison",
    )
    parser.add_argument("--output", type=Path, help="write JSON here instead of the default")
    args = parser.parse_args()
    output = run(args.case or CASES)
    target = args.output
    if not args.case and target is None:
        target = Path(__file__).with_name("numerical_results.json")
    if target:
        target.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
