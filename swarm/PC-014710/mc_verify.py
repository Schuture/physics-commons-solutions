#!/usr/bin/env python3
"""
Independent guiding-center Monte Carlo (SDE) verifier for PC-014710.
Zero imports from ce_operator_solver.py -- independently implements:
  - Periodic mirror magnetic field b(s) = B(s)/B_min and d ln(b)/ds
  - RK4 guiding-center mirror push conserving magnetic moment mu = (1-xi^2)/b(s)
  - Exact Ito SDE for arbitrary asymmetric pitch-angle rate nu(s, y, xi)
  - Exact Ito SDE for Chandrasekhar e-e energy diffusion C_{eps,ee}
  - Green-Kubo transport coefficients L_JJ, L_JQ, L_QJ, L_QQ with zero-current
    Onsager projection L_QQ^net = L_QQ - L_QJ * L_JQ / L_JJ.
  - Monoenergetic spatial diffusion S_D = <ds^2> / (2 dt D_0) testing both the
    asymptotic limit lam/l_B >> 1 and the finite-lam/l_B breakdown of bounce averaging.
"""

from __future__ import annotations
import json
import math
import time
import numpy as np
from numba import njit


# ---------------------------------------------------------------------------
# Numba-accelerated independent physics kernels (single-core or 2-thread safe)
# ---------------------------------------------------------------------------

@njit
def _b_and_dlnb(s: float, R: float, shape_id: int) -> tuple:
    """
    Periodic mirror profile on l_B = 1.
      shape_id = 0: sin2           b = 1 + (R-1) sin^2(pi s)
      shape_id = 1: secular_trough b = 1 + (R-1) sin^4(pi s)
    """
    if R <= 1.0 + 1e-12:
        return 1.0, 0.0
    sn = math.sin(math.pi * s)
    cs = math.cos(math.pi * s)
    if shape_id == 0:
        b = 1.0 + (R - 1.0) * sn * sn
        db = (R - 1.0) * 2.0 * math.pi * sn * cs
    else:
        sn2 = sn * sn
        b = 1.0 + (R - 1.0) * sn2 * sn2
        db = (R - 1.0) * 4.0 * math.pi * sn2 * sn * cs
    return b, db / b


@njit
def _erf_approx(x: float) -> float:
    return math.erf(x)


@njit
def _G_and_Gp(y: float) -> tuple:
    """Chandrasekhar G(y) and dG/dy."""
    sqpi = 1.7724538509055159
    if y < 1e-3:
        G = (2.0 / sqpi) * (y / 3.0 - y**3 / 5.0 + y**5 / 14.0)
        Gp = (2.0 / sqpi) * (1.0 / 3.0 - 3.0 * y**2 / 5.0 + 5.0 * y**4 / 14.0)
        return G, Gp
    ey = math.erf(y)
    em = math.exp(-y * y)
    G = (ey - (2.0 / sqpi) * y * em) / (2.0 * y * y)
    # d/dy [erf(y) - (2/sqrt(pi)) y e^-y^2] = (4/sqrt(pi)) y^2 e^-y^2
    Gp = (2.0 / sqpi) * em - 2.0 * G / y
    return G, Gp


@njit
def _nu_coulomb_pa(y: float, Z: float, include_ee: bool) -> float:
    ys = y if y > 1e-3 else 1e-3
    nu = Z / (ys * ys * ys)
    if include_ee:
        if y < 1e-3:
            nu += (4.0 / (3.0 * 1.7724538509055159)) / (ys * ys)
        else:
            G, _ = _G_and_Gp(y)
            nu += (math.erf(y) - G) / (y * y * y)
    return nu


@njit
def _nu_wave_asym_and_dxi(
    bs: float,
    y: float,
    xi: float,
    asym_amp: float,
    asym_ratio: float,
    fh_amp: float,
    lr_amp: float,
    b_crit: float,
) -> tuple:
    """
    Smooth test-wave scattering rate nu_wave(s, y, xi) and exact d(nu_wave)/dxi:
      - Smooth asymmetric HWI proxy (tests PDE vs MC exact asymmetric bounce-averaging!):
          nu_asym = (asym_amp / bs^2) * [ ((1 + asym_ratio)/2) - ((1 - asym_ratio)/2) * tanh(xi / 0.25) ]
        (when asym_ratio = 0.1, xi < 0 is scattered ~10x harder than xi > 0, matching Yerger+ 2025!)
      - Isotropic firehose proxy: fh_amp / bs^2
      - Trough-localized lion-roar proxy: lr_amp / bs^2 for bs <= b_crit (smoothed over 0.05)
    """
    inv_b2 = 1.0 / (bs * bs)
    nu = fh_amp * inv_b2
    dnu = 0.0
    if asym_amp > 0.0:
        w = 0.25
        th = math.tanh(xi / w)
        sech2 = 1.0 - th * th
        c0 = 0.5 * (1.0 + asym_ratio)
        c1 = 0.5 * (1.0 - asym_ratio)
        nu += asym_amp * inv_b2 * (c0 - c1 * th)
        dnu += -asym_amp * inv_b2 * c1 * sech2 / w
    if lr_amp > 0.0 and b_crit > 1.0:
        # Smooth logistic indicator around b_crit with width 0.03 * max(b_crit-1, 0.1)
        bw = 0.03 * max(b_crit - 1.0, 0.1)
        z = (bs - b_crit) / bw
        if z < 30.0:
            gate = 1.0 / (1.0 + math.exp(z)) if z > -30.0 else 1.0
            nu += lr_amp * inv_b2 * gate
    return nu, dnu


@njit
def _rk4_mirror_step(s: float, xi: float, v: float, dt: float, R: float, shape_id: int) -> tuple:
    """RK4 push for ds/dt = v xi, dxi/dt = -0.5*(1-xi^2)*v*dlnb/ds."""
    _, g1 = _b_and_dlnb(s, R, shape_id)
    k1s = v * xi
    k1x = -0.5 * (1.0 - xi * xi) * v * g1

    s2 = s + 0.5 * dt * k1s
    x2 = xi + 0.5 * dt * k1x
    if x2 > 1.0:
        x2 = 1.0
    elif x2 < -1.0:
        x2 = -1.0
    _, g2 = _b_and_dlnb(s2, R, shape_id)
    k2s = v * x2
    k2x = -0.5 * (1.0 - x2 * x2) * v * g2

    s3 = s + 0.5 * dt * k2s
    x3 = xi + 0.5 * dt * k2x
    if x3 > 1.0:
        x3 = 1.0
    elif x3 < -1.0:
        x3 = -1.0
    _, g3 = _b_and_dlnb(s3, R, shape_id)
    k3s = v * x3
    k3x = -0.5 * (1.0 - x3 * x3) * v * g3

    s4 = s + dt * k3s
    x4 = xi + dt * k3x
    if x4 > 1.0:
        x4 = 1.0
    elif x4 < -1.0:
        x4 = -1.0
    _, g4 = _b_and_dlnb(s4, R, shape_id)
    k4s = v * x4
    k4x = -0.5 * (1.0 - x4 * x4) * v * g4

    sn = s + (dt / 6.0) * (k1s + 2.0 * k2s + 2.0 * k3s + k4s)
    xn = xi + (dt / 6.0) * (k1x + 2.0 * k2x + 2.0 * k3x + k4x)
    if xn > 1.0:
        xn = 1.0
    elif xn < -1.0:
        xn = -1.0
    return sn, xn


@njit
def run_mono_diffusion_mc(
    Np: int,
    n_steps: int,
    dt: float,
    v_speed: float,
    R: float,
    shape_id: int,
    nu_const: float,
    seed: int,
    n_sub_mirror: int,
) -> tuple:
    """
    Monoenergetic spatial diffusion in periodic mirror field (l_B = 1) with
    constant pitch-angle scattering nu_const (so lam / l_B = v_speed / nu_const).
    Returns (S_D, S_D_err, max_mu_drift).
    """
    np.random.seed(seed)
    # Rejection sample initial s from flux-tube density p(s) ~ 1/b(s)
    s = np.empty(Np)
    xi = np.empty(Np)
    for i in range(Np):
        while True:
            sc = np.random.random()
            bc, _ = _b_and_dlnb(sc, R, shape_id)
            if np.random.random() < 1.0 / bc:
                s[i] = sc
                break
        xi[i] = 2.0 * np.random.random() - 1.0

    # Equilibrate for 0.25 of total steps? Wait: initial state is ALREADY exact equilibrium!
    # Start measuring MSD after t0 = 5 / nu_const (or 20% of run)
    n_burn = int(0.2 * n_steps)
    s0 = np.empty(Np)
    dt_m = dt / n_sub_mirror
    sq_dt = math.sqrt(dt)
    # Track mu drift on pure mirror check (when nu_const == 0)
    mu0 = np.empty(Np)
    for i in range(Np):
        bi, _ = _b_and_dlnb(s[i], R, shape_id)
        mu0[i] = (1.0 - xi[i] * xi[i]) / bi

    for step in range(n_steps):
        if step == n_burn:
            for i in range(Np):
                s0[i] = s[i]
        for i in range(Np):
            si = s[i]
            xij = xi[i]
            for _ in range(n_sub_mirror):
                si, xij = _rk4_mirror_step(si, xij, v_speed, dt_m, R, shape_id)
            if nu_const > 0.0:
                # Ito SDE for constant nu: dxi = -nu xi dt + sqrt((1-xi^2) nu) dW
                # Use 2 sub-steps for high accuracy near xi = +-1
                g = np.random.normal()
                om = max(1.0 - xij * xij, 0.0)
                xn = xij - nu_const * xij * dt + math.sqrt(om * nu_const) * sq_dt * g
                if xn > 1.0:
                    xn = 2.0 - xn
                elif xn < -1.0:
                    xn = -2.0 - xn
                if xn > 1.0:
                    xn = 1.0
                elif xn < -1.0:
                    xn = -1.0
                xij = xn
            s[i] = si
            xi[i] = xij

    # Compute MSD and standard error
    t_meas = (n_steps - n_burn) * dt
    disp2 = np.empty(Np)
    max_mu_err = 0.0
    for i in range(Np):
        ds = s[i] - s0[i]
        disp2[i] = ds * ds
        bi, _ = _b_and_dlnb(s[i], R, shape_id)
        mui = (1.0 - xi[i] * xi[i]) / bi
        err = abs(mui - mu0[i])
        if err > max_mu_err:
            max_mu_err = err
    D = 0.5 * np.mean(disp2) / t_meas
    D_err = 0.5 * np.std(disp2) / (math.sqrt(Np) * t_meas)
    D0 = (v_speed * v_speed) / (3.0 * max(nu_const, 1e-30))
    return D / D0, D_err / D0, max_mu_err


@njit
def run_green_kubo_mc(
    Np: int,
    n_lag: int,
    n_total: int,
    dt: float,
    v_th_lB: float,
    R: float,
    shape_id: int,
    Z: float,
    include_coulomb: bool,
    include_ee_pa: bool,
    include_ee_eps: bool,
    asym_amp: float,
    asym_ratio: float,
    fh_amp: float,
    lr_amp: float,
    b_crit: float,
    seed: int,
    n_sub_mirror: int,
    n_sub_sde: int,
    sample_stride: int,
    y_cap: float,
) -> tuple:
    """
    Exact equilibrium Green-Kubo Monte Carlo for the joint operator:
      C = C_ei + C_ee^T (no field-particle term C_ee^F) + C_asym + C_FH + C_LR + Mirror.
    Note: v_th_lB = v_the / (nu_0^B * l_B) = lam_0 / l_B >> 1 approaches bounce-averaging!
    Uses overlapping time-origins separated by sample_stride * dt for high SNR.
    Returns (L_JJ, L_JQ, L_QJ, L_QQ, L_QQ_net, mean_xi, mean_y2, std_LQQ_net_chunk).
    """
    np.random.seed(seed)
    # Sample equilibrium: s ~ 1/b(s), xi ~ U[-1,1], y ~ y^2 exp(-y^2) (Maxwellian speed = sqrt(gamma(3/2))/sqrt(2))
    # Recall y^2 = x ~ Gamma(shape=3/2, scale=1)!
    s = np.empty(Np)
    xi = np.empty(Np)
    y = np.empty(Np)
    for i in range(Np):
        while True:
            sc = np.random.random()
            bc, _ = _b_and_dlnb(sc, R, shape_id)
            if np.random.random() < 1.0 / bc:
                s[i] = sc
                break
        xi[i] = 2.0 * np.random.random() - 1.0
        # Gamma(1.5, 1) = (z1^2 + z2^2 + z3^2) / 2
        g1 = np.random.normal()
        g2 = np.random.normal()
        g3 = np.random.normal()
        yi = math.sqrt(0.5 * (g1 * g1 + g2 * g2 + g3 * g3))
        if yi < 0.05:
            yi = 0.05
        elif yi > y_cap:
            yi = y_cap
        y[i] = yi

    # Store rolling circular buffer of (j, q) over lag window of length n_lag
    # Sample every sample_stride steps so lag_dt = sample_stride * dt
    n_samps = n_total // sample_stride
    n_win = n_lag // sample_stride + 1
    buf_j = np.zeros((n_win, Np))
    buf_q = np.zeros((n_win, Np))

    C_JJ = np.zeros(n_win)
    C_JQ = np.zeros(n_win)
    C_QJ = np.zeros(n_win)
    C_QQ = np.zeros(n_win)
    n_orig = 0

    # 4 chunk accumulators for jackknife error bar on L_QQ_net
    n_chunks = 4
    c_JJ = np.zeros((n_chunks, n_win))
    c_JQ = np.zeros((n_chunks, n_win))
    c_QJ = np.zeros((n_chunks, n_win))
    c_QQ = np.zeros((n_chunks, n_win))
    c_cnt = np.zeros(n_chunks)

    dt_m = dt / n_sub_mirror
    dt_s = dt / n_sub_sde
    sq_dts = math.sqrt(dt_s)

    sum_xi = 0.0
    sum_y2 = 0.0
    n_diag = 0
    s_idx = 0
    for step in range(n_total):
        if step % sample_stride == 0:
            slot = s_idx % n_win
            for i in range(Np):
                yi = y[i]
                xii = xi[i]
                buf_j[slot, i] = yi * xii
                buf_q[slot, i] = yi * (yi * yi - 2.5) * xii
                sum_xi += xii
                sum_y2 += yi * yi
            n_diag += Np

            if s_idx >= n_win - 1:
                # origin is slot_0 = (s_idx - (n_win - 1)) % n_win
                # accumulate <a(t0 + k) b(t0)>
                orig_slot = (s_idx - (n_win - 1)) % n_win
                cid = min(n_chunks - 1, int(((s_idx - (n_win - 1)) * n_chunks) // max(1, n_samps - (n_win - 1))))
                for k in range(n_win):
                    tk = (orig_slot + k) % n_win
                    sjj = 0.0
                    sjq = 0.0
                    sqj = 0.0
                    sqq = 0.0
                    for i in range(Np):
                        j0 = buf_j[orig_slot, i]
                        q0 = buf_q[orig_slot, i]
                        jt = buf_j[tk, i]
                        qt = buf_q[tk, i]
                        sjj += jt * j0
                        sjq += jt * q0
                        sqj += qt * j0
                        sqq += qt * q0
                    invN = 1.0 / Np
                    C_JJ[k] += sjj * invN
                    C_JQ[k] += sjq * invN
                    C_QJ[k] += sqj * invN
                    C_QQ[k] += sqq * invN
                    c_JJ[cid, k] += sjj * invN
                    c_JQ[cid, k] += sjq * invN
                    c_QJ[cid, k] += sqj * invN
                    c_QQ[cid, k] += sqq * invN
                n_orig += 1
                c_cnt[cid] += 1.0
            s_idx += 1

        # Push particles one dt step
        for i in range(Np):
            si = s[i]
            xij = xi[i]
            yi = y[i]
            vi = yi * v_th_lB

            if R > 1.0 + 1e-12:
                for _ in range(n_sub_mirror):
                    si, xij = _rk4_mirror_step(si, xij, vi, dt_m, R, shape_id)
            else:
                si += vi * xij * dt

            bs, _ = _b_and_dlnb(si, R, shape_id)

            # Sub-stepped SDE (exact Ito drift + diffusion)
            for _ in range(n_sub_sde):
                # 1. Pitch-angle scattering
                nu_tot = 0.0
                if include_coulomb:
                    nu_tot += _nu_coulomb_pa(yi, Z, include_ee_pa)
                nu_w, dnu_w = _nu_wave_asym_and_dxi(bs, yi, xij, asym_amp, asym_ratio, fh_amp, lr_amp, b_crit)
                nu_tot += nu_w
                # Sub-step safety cap for very small y where nu_ei ~ y^-3 diverges:
                # use exact exponential decay when nu_tot * dt_s > 0.25 (preserves stationary U[-1,1] for speed-only nu!)
                nd = nu_tot * dt_s
                if nd > 0.25 and abs(dnu_w) * dt_s < 0.05:
                    # Exact isotropic pitch-angle relaxation: P_1 decays by exp(-nd), P_2 by exp(-3 nd)
                    # For very high nu (cold electrons y < 0.3 carrying ~0 heat flux), isotropic re-randomization
                    # keeps exact equilibrium without timestep instability!
                    if nd > 3.0:
                        xij = 2.0 * np.random.random() - 1.0
                    else:
                        n_inner = int(nd / 0.12) + 1
                        dti = dt_s / n_inner
                        sqi = math.sqrt(dti)
                        for _ in range(n_inner):
                            om = max(1.0 - xij * xij, 0.0)
                            gw = np.random.normal()
                            drift = -xij * nu_tot + 0.5 * om * dnu_w
                            xn = xij + drift * dti + math.sqrt(om * nu_tot) * sqi * gw
                            if xn > 1.0:
                                xn = 2.0 - xn
                            elif xn < -1.0:
                                xn = -2.0 - xn
                            if xn > 1.0:
                                xn = 1.0
                            elif xn < -1.0:
                                xn = -1.0
                            xij = xn
                else:
                    om = max(1.0 - xij * xij, 0.0)
                    gw = np.random.normal()
                    drift = -xij * nu_tot + 0.5 * om * dnu_w
                    xn = xij + drift * dt_s + math.sqrt(om * nu_tot) * sq_dts * gw
                    if xn > 1.0:
                        xn = 2.0 - xn
                    elif xn < -1.0:
                        xn = -2.0 - xn
                    if xn > 1.0:
                        xn = 1.0
                    elif xn < -1.0:
                        xn = -1.0
                    xij = xn

                # 2. Energy diffusion C_{eps,ee}
                if include_coulomb and include_ee_eps:
                    ys = max(yi, 0.05)
                    G, Gp = _G_and_Gp(ys)
                    drift_y = Gp / ys + G / (ys * ys) - 2.0 * G
                    diff_y = math.sqrt(max(2.0 * G / ys, 0.0))
                    gy = np.random.normal()
                    yn = yi + drift_y * dt_s + diff_y * sq_dts * gy
                    if yn < 0.05:
                        yn = 0.05 + (0.05 - yn)
                    if yn > y_cap:
                        yn = y_cap - (yn - y_cap)
                    if yn < 0.05:
                        yn = 0.05
                    elif yn > y_cap:
                        yn = y_cap
                    yi = yn

            s[i] = si
            xi[i] = xij
            y[i] = yi

    # Trapezoidal integration of autocorrelation functions over lag window [0, t_lag]
    lag_dt = sample_stride * dt
    L_JJ = 0.0
    L_JQ = 0.0
    L_QJ = 0.0
    L_QQ = 0.0
    for k in range(n_win):
        wt = 0.5 if (k == 0 or k == n_win - 1) else 1.0
        L_JJ += wt * lag_dt * C_JJ[k] / n_orig
        L_JQ += wt * lag_dt * C_JQ[k] / n_orig
        L_QJ += wt * lag_dt * C_QJ[k] / n_orig
        L_QQ += wt * lag_dt * C_QQ[k] / n_orig
    L_QQ_net = L_QQ - (L_JQ * L_QJ) / L_JJ

    # Chunk estimates for standard error
    c_vals = np.empty(n_chunks)
    for c in range(n_chunks):
        l_jj = 0.0
        l_jq = 0.0
        l_qj = 0.0
        l_qq = 0.0
        cnt = max(c_cnt[c], 1.0)
        for k in range(n_win):
            wt = 0.5 if (k == 0 or k == n_win - 1) else 1.0
            l_jj += wt * lag_dt * c_JJ[c, k] / cnt
            l_jq += wt * lag_dt * c_JQ[c, k] / cnt
            l_qj += wt * lag_dt * c_QJ[c, k] / cnt
            l_qq += wt * lag_dt * c_QQ[c, k] / cnt
        c_vals[c] = l_qq - (l_jq * l_qj) / l_jj
    se_LQQ_net = np.std(c_vals) / math.sqrt(n_chunks)

    return L_JJ, L_JQ, L_QJ, L_QQ, L_QQ_net, se_LQQ_net, sum_xi / n_diag, sum_y2 / n_diag


if __name__ == "__main__":
    t0 = time.time()
    print("=== Warmup & quick MC test ===")
    # 1. Exact Lorentz check (R=1, Z=1, no C_ee): analytic L_QQ_net = 16/sqrt(pi) = 9.027033
    r = run_green_kubo_mc(
        Np=4000, n_lag=1200, n_total=3600, dt=0.05, v_th_lB=10.0,
        R=1.0, shape_id=0, Z=1.0, include_coulomb=True, include_ee_pa=False, include_ee_eps=False,
        asym_amp=0.0, asym_ratio=1.0, fh_amp=0.0, lr_amp=0.0, b_crit=1.0,
        seed=42, n_sub_mirror=1, n_sub_sde=2, sample_stride=4, y_cap=6.0,
    )
    print(f"Lorentz Z=1 MC: L_JJ={r[0]:.3f} (ref 2.257), L_QQ_net={r[4]:.3f}+-{r[5]:.3f} (ref 9.027), "
          f"<xi>={r[6]:+.4f}, <y^2>={r[7]:.4f} (ref 1.500), dt_wall={time.time()-t0:.1f}s")
    # 2. Mirror monoenergetic S_D test (secular_trough R=2.87, lam/l_B=30)
    sd, sde, mue = run_mono_diffusion_mc(
        Np=4000, n_steps=4000, dt=0.01, v_speed=30.0, R=2.87, shape_id=1, nu_const=1.0, seed=7, n_sub_mirror=8
    )
    print(f"Mirror mono S_D (sin4 R=2.87, lam/lB=30): {sd:.4f}+-{sde:.4f} (analytic 0.122), elapsed={time.time()-t0:.1f}s")
