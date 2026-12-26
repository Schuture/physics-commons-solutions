#!/usr/bin/env python3
"""Exact spectral KHM + multi-direction structure-function + ESS + refined-similarity analysis for 2D SQG."""

import math
import numpy as np
import scipy.fft as sfft
from scipy.special import j1


def _cross_corr_fft(a_hat, b_hat, N, workers=1):
    """Return R_{a,b}(h) = <a(x) b(x+h)> on periodic grid (dx, dy indices matching np.roll(-shift))."""
    # Using numpy/scipy rfft2 convention: f(x) = (1/N^2) sum f_hat e^{i k.x}
    # <a(x) b(x+h)> = (1/N^4) sum a_hat^* b_hat e^{i k.h} = (1/N^2) irfft2(conj(a_hat) * b_hat)
    return sfft.irfft2(np.conj(a_hat) * b_hat, s=(N, N), workers=workers) * (1.0 / (N * N))


def radial_bin_2d(field, L, r_edges, workers=1, _geom_cache={}):
    """Isotropically average a periodic 2D correlation array C(h_x, h_y) over annuli r_edges."""
    N = field.shape[0]
    key = (N, float(L), r_edges.tobytes())
    if key not in _geom_cache:
        dx = L / N
        idx = np.fft.fftfreq(N, d=1.0 / N) * dx
        hx, hy = np.meshgrid(idx, idx)
        r = np.sqrt(hx * hx + hy * hy)
        r_bin = np.digitize(r.ravel(), r_edges) - 1
        nb = len(r_edges) - 1
        valid = (r_bin >= 0) & (r_bin < nb)
        bins = r_bin[valid]
        cnt = np.bincount(bins, minlength=nb)
        r_mean = np.full(nb, np.nan)
        ok = cnt > 0
        sr = np.bincount(bins, weights=r.ravel()[valid], minlength=nb)
        r_mean[ok] = sr[ok] / cnt[ok]
        _geom_cache[key] = (valid, bins, cnt, ok, r_mean, nb)
    valid, bins, cnt, ok, r_mean, nb = _geom_cache[key]
    sm = np.bincount(bins, weights=field.ravel()[valid], minlength=nb)
    out = np.full(nb, np.nan)
    out[ok] = sm[ok] / cnt[ok]
    return r_mean, out, cnt


def radial_project_vec_2d(Fx, Fy, L, r_edges):
    """Project periodic 2D vector correlation F(h) onto radial (h_hat) and transverse (h_hat^perp)."""
    N = Fx.shape[0]
    dx = L / N
    idx = np.fft.fftfreq(N, d=1.0 / N) * dx
    hx, hy = np.meshgrid(idx, idx)
    r = np.sqrt(hx * hx + hy * hy)
    inv_r = np.zeros_like(r)
    nz = r > 0
    inv_r[nz] = 1.0 / r[nz]
    F_par = Fx * (hx * inv_r) + Fy * (hy * inv_r)
    F_per = -Fx * (hy * inv_r) + Fy * (hx * inv_r)
    rm, fp, cnt = radial_bin_2d(F_par, L, r_edges)
    _, fpe, _ = radial_bin_2d(F_per, L, r_edges)
    return rm, fp, fpe, cnt


def exact_khm_snapshot(solver, r_edges):
    """Compute exact full-angle FFT-averaged KHM quantities on the current solver state.

    Returns dict of 1D arrays on radial bins:
        r, S3_par, S3_per, S_H_par, S_H_per, S2_th, S2_up, S2_ut,
        M_alpha, D_nu, Q_F (when last_F_hat is smooth; for white noise use exact theoretical Q_F!),
        a_omega_par (Bernard ageostrophic term <a_||(r e_1) omega(0)> = -<a_||(0) omega(r e_1)>).
    """
    N = solver.N
    L = solver.cfg.L
    w = solver.workers
    th_h = (solver.theta_hat * solver.dealias).astype(np.complex128)
    s_conv = 1.0 if solver.cfg.sign_conv == "minus" else -1.0
    kx64 = solver.kx.astype(np.float64)
    ky64 = solver.ky.astype(np.float64)
    ux_h = (s_conv * 1j * ky64 * solver.inv_k_64) * th_h
    uy_h = (-s_conv * 1j * kx64 * solver.inv_k_64) * th_h
    psi_h = solver.inv_k_64 * th_h

    th = sfft.irfft2(th_h, s=(N, N), workers=w)
    ux = sfft.irfft2(ux_h, s=(N, N), workers=w)
    uy = sfft.irfft2(uy_h, s=(N, N), workers=w)
    psi = sfft.irfft2(psi_h, s=(N, N), workers=w)

    th2_h = sfft.rfft2(th * th, workers=w)
    thux_h = sfft.rfft2(th * ux, workers=w)
    thuy_h = sfft.rfft2(th * uy, workers=w)
    thpsi_h = sfft.rfft2(th * psi, workers=w)
    psiux_h = sfft.rfft2(psi * ux, workers=w)
    psiuy_h = sfft.rfft2(psi * uy, workers=w)

    def R_minus(ah, bh):
        c = _cross_corr_fft(ah, bh, N, w)
        # c(-h) via periodic indexing: idx (0, N-1, ..., 1)
        idx = np.empty(N, dtype=np.int32)
        idx[0] = 0
        idx[1:] = np.arange(N - 1, 0, -1)
        return c - c[np.ix_(idx, idx)]

    # Exact F(h) = <(dtheta)^2 du>(h) = 2 R^-_{th*u, th} + R^-_{th^2, u}
    Fx = 2.0 * R_minus(thux_h, th_h) + R_minus(th2_h, ux_h)
    Fy = 2.0 * R_minus(thuy_h, th_h) + R_minus(th2_h, uy_h)
    rm, S3_par, S3_per, cnt = radial_project_vec_2d(Fx, Fy, L, r_edges)

    # Exact full-angle FFT higher-order odd mixed SFs: S5_par = <(dtheta)^4 du_par>, S7_par = <(dtheta)^6 du_par>
    th2 = th * th
    th3 = th2 * th
    th4 = th2 * th2
    th5 = th4 * th
    th6 = th4 * th2
    th3_h = sfft.rfft2(th3, workers=w)
    th4_h = sfft.rfft2(th4, workers=w)
    th5_h = sfft.rfft2(th5, workers=w)
    th6_h = sfft.rfft2(th6, workers=w)
    th2ux_h = sfft.rfft2(th2 * ux, workers=w); th2uy_h = sfft.rfft2(th2 * uy, workers=w)
    th3ux_h = sfft.rfft2(th3 * ux, workers=w); th3uy_h = sfft.rfft2(th3 * uy, workers=w)
    th4ux_h = sfft.rfft2(th4 * ux, workers=w); th4uy_h = sfft.rfft2(th4 * uy, workers=w)
    th5ux_h = sfft.rfft2(th5 * ux, workers=w); th5uy_h = sfft.rfft2(th5 * uy, workers=w)

    F5x = R_minus(th4_h, ux_h) + 4.0 * R_minus(th3ux_h, th_h) - 4.0 * R_minus(th3_h, thux_h) - 6.0 * R_minus(th2ux_h, th2_h)
    F5y = R_minus(th4_h, uy_h) + 4.0 * R_minus(th3uy_h, th_h) - 4.0 * R_minus(th3_h, thuy_h) - 6.0 * R_minus(th2uy_h, th2_h)
    _, S5_par, S5_per, _ = radial_project_vec_2d(F5x, F5y, L, r_edges)

    F7x = (R_minus(th6_h, ux_h) + 6.0 * R_minus(th5ux_h, th_h) - 6.0 * R_minus(th5_h, thux_h)
           + 15.0 * R_minus(th4_h, th2ux_h) - 15.0 * R_minus(th4ux_h, th2_h) + 20.0 * R_minus(th3ux_h, th3_h))
    F7y = (R_minus(th6_h, uy_h) + 6.0 * R_minus(th5uy_h, th_h) - 6.0 * R_minus(th5_h, thuy_h)
           + 15.0 * R_minus(th4_h, th2uy_h) - 15.0 * R_minus(th4uy_h, th2_h) + 20.0 * R_minus(th3uy_h, th3_h))
    _, S7_par, S7_per, _ = radial_project_vec_2d(F7x, F7y, L, r_edges)

    # Exact full-angle FFT scalar S4, S6 and Casimir conditional dissipation <(dtheta)^{2q-2} eps(x)>
    R31 = _cross_corr_fft(th3_h, th_h, N, w); R13 = _cross_corr_fft(th_h, th3_h, N, w)
    R22 = _cross_corr_fft(th2_h, th2_h, N, w)
    S4_2d = 2.0 * float(np.mean(th4)) - 4.0 * (R31 + R13) + 6.0 * R22
    _, S4_th_fft, _ = radial_bin_2d(S4_2d, L, r_edges)

    R51 = _cross_corr_fft(th5_h, th_h, N, w); R15 = _cross_corr_fft(th_h, th5_h, N, w)
    R42 = _cross_corr_fft(th4_h, th2_h, N, w); R24 = _cross_corr_fft(th2_h, th4_h, N, w)
    R33 = _cross_corr_fft(th3_h, th3_h, N, w)
    S6_2d = 2.0 * float(np.mean(th6)) - 6.0 * (R51 + R15) + 15.0 * (R42 + R24) - 20.0 * R33
    _, S6_th_fft, _ = radial_bin_2d(S6_2d, L, r_edges)

    eps_x = solver.get_dissipation_field().astype(np.float64, copy=False)
    eps_h = sfft.rfft2(eps_x, workers=w)
    te_h = sfft.rfft2(th * eps_x, workers=w)
    t2e_h = sfft.rfft2(th2 * eps_x, workers=w)
    t3e_h = sfft.rfft2(th3 * eps_x, workers=w)
    ce2_2d = float(np.mean(th2 * eps_x)) + _cross_corr_fft(eps_h, th2_h, N, w) - 2.0 * _cross_corr_fft(te_h, th_h, N, w)
    ce4_2d = (float(np.mean(th4 * eps_x)) + _cross_corr_fft(eps_h, th4_h, N, w)
              - 4.0 * _cross_corr_fft(te_h, th3_h, N, w) - 4.0 * _cross_corr_fft(t3e_h, th_h, N, w)
              + 6.0 * _cross_corr_fft(t2e_h, th2_h, N, w))
    _, ce2_fft, _ = radial_bin_2d(ce2_2d, L, r_edges)
    _, ce4_fft, _ = radial_bin_2d(ce4_2d, L, r_edges)

    # Exact J(h) = <dtheta dpsi du>(h) = R^-_{th*psi, u} + R^-_{th*u, psi} + R^-_{psi*u, th}
    Jx = R_minus(thpsi_h, ux_h) + R_minus(thux_h, psi_h) + R_minus(psiux_h, th_h)
    Jy = R_minus(thpsi_h, uy_h) + R_minus(thuy_h, psi_h) + R_minus(psiuy_h, th_h)
    _, SH_par, SH_per, _ = radial_project_vec_2d(Jx, Jy, L, r_edges)

    # Exact second-order structure functions
    Gamma = _cross_corr_fft(th_h, th_h, N, w)
    S2_th_2d = 2.0 * (Gamma[0, 0] - Gamma)
    _, S2_th, _ = radial_bin_2d(S2_th_2d, L, r_edges)

    # Velocity S2 longitudinal and transverse from R_xx, R_yy, R_xy
    Rxx = _cross_corr_fft(ux_h, ux_h, N, w)
    Ryy = _cross_corr_fft(uy_h, uy_h, N, w)
    Rxy = _cross_corr_fft(ux_h, uy_h, N, w)
    Ryx = _cross_corr_fft(uy_h, ux_h, N, w)
    idx = np.fft.fftfreq(N, d=1.0 / N) * (L / N)
    hx, hy = np.meshgrid(idx, idx)
    rr = np.sqrt(hx * hx + hy * hy)
    ir = np.zeros_like(rr)
    nz = rr > 0
    ir[nz] = 1.0 / rr[nz]
    ch = hx * ir
    sh = hy * ir
    # D_LL = 2 [ (Rxx(0)-Rxx) ch^2 + (Ryy(0)-Ryy) sh^2 + ((Rxy(0)-Rxy)+(Ryx(0)-Ryx)) ch sh ]
    Dxx = 2.0 * (Rxx[0, 0] - Rxx)
    Dyy = 2.0 * (Ryy[0, 0] - Ryy)
    Dxy = 2.0 * (Rxy[0, 0] - Rxy)
    Dyx = 2.0 * (Ryx[0, 0] - Ryx)
    S2_up_2d = Dxx * ch * ch + Dyy * sh * sh + (Dxy + Dyx) * ch * sh
    S2_ut_2d = Dxx * sh * sh + Dyy * ch * ch - (Dxy + Dyx) * ch * sh
    _, S2_up, _ = radial_bin_2d(S2_up_2d, L, r_edges)
    _, S2_ut, _ = radial_bin_2d(S2_ut_2d, L, r_edges)

    # Damping correlation M_alpha(h) = <theta(x) (L_alpha theta)(x+h)>
    if solver.cfg.alpha > 0 and solver.cfg.damp_type != "none":
        Lth_h = (solver.damp_op_64 / solver.cfg.alpha) * th_h
        M_2d = _cross_corr_fft(th_h, Lth_h, N, w)
    else:
        M_2d = np.zeros((N, N))
    M0 = float(M_2d[0, 0])
    _, M_r, _ = radial_bin_2d(M_2d, L, r_edges)

    # Viscous correlation D_m(h) = <theta(x) ((-Delta)^m theta)(x+h)> = <(Lambda^m theta)(x)(Lambda^m theta)(x+h)>
    Dm_h = (solver.k2_64 ** solver.cfg.m_visc) * th_h
    D_2d = _cross_corr_fft(th_h, Dm_h, N, w)
    D0 = float(D_2d[0, 0])
    _, D_r, _ = radial_bin_2d(D_2d, L, r_edges)

    # Smooth forcing cross-correlation Q_F(h) = 0.5*(<theta F'> + <theta' F>)
    if solver.cfg.forcing in ("C", "K", "D", "NG"):
        lf_h = solver.last_F_hat.astype(np.complex128)
        Q1 = _cross_corr_fft(th_h, lf_h, N, w)
        Q2 = _cross_corr_fft(lf_h, th_h, N, w)
        Q_2d = 0.5 * (Q1 + Q2)
        Q0 = float(Q_2d[0, 0])
        _, Q_r, _ = radial_bin_2d(Q_2d, L, r_edges)
        # Also Hamiltonian forcing correlation K_F(h) = 0.5*(<psi F'> + <psi' F>)
        K1 = _cross_corr_fft(psi_h, lf_h, N, w)
        K2 = _cross_corr_fft(lf_h, psi_h, N, w)
        K_2d = 0.5 * (K1 + K2)
        K0 = float(K_2d[0, 0])
        _, K_r, _ = radial_bin_2d(K_2d, L, r_edges)
    else:
        # Exact theoretical isotropic Q_F(h) and K_F(h) for white-in-time Gaussian forcing!
        # Q_F(h) = (1/2) sum_k |g_k|^2 e^{ik.h} => IFFT of 0.5 * force_amp_64^2 * N^4
        amp2 = 0.5 * (solver.force_amp_64 ** 2) * (N ** 4)
        Q_2d = sfft.irfft2(amp2.astype(np.complex128), s=(N, N), workers=w) * (1.0 / (N * N))
        Q0 = float(solver.exact_I)
        _, Q_r, _ = radial_bin_2d(Q_2d, L, r_edges)
        Kamp2 = amp2 * solver.inv_k_64
        K_2d = sfft.irfft2(Kamp2.astype(np.complex128), s=(N, N), workers=w) * (1.0 / (N * N))
        K0 = float(solver.exact_eta)
        _, K_r, _ = radial_bin_2d(K_2d, L, r_edges)

    # Bernard ageostrophic term: a = (-Delta)^{1/2}(u theta) - u omega
    om_sign = 1.0 if solver.cfg.sign_conv == "minus" else -1.0
    om_h = (om_sign * solver.k_64) * th_h
    om = sfft.irfft2(om_h, s=(N, N), workers=w)
    ax_h = solver.k_64 * thux_h - sfft.rfft2(ux * om, workers=w)
    ay_h = solver.k_64 * thuy_h - sfft.rfft2(uy * om, workers=w)
    # <a(0) omega(h)> = R_{a, omega}(h)
    Raox = _cross_corr_fft(ax_h, om_h, N, w)
    Raoy = _cross_corr_fft(ay_h, om_h, N, w)
    _, a_om_par, a_om_per, _ = radial_project_vec_2d(Raox, Raoy, L, r_edges)

    return {
        "r": rm,
        "cnt": cnt,
        "S3_par": S3_par,
        "S3_per": S3_per,
        "S5_par": S5_par,
        "S5_per": S5_per,
        "S7_par": S7_par,
        "S7_per": S7_per,
        "S4_th_fft": S4_th_fft,
        "S6_th_fft": S6_th_fft,
        "ce2_fft": ce2_fft,
        "ce4_fft": ce4_fft,
        "SH_par": SH_par,
        "SH_per": SH_per,
        "S2_th": S2_th,
        "S2_up": S2_up,
        "S2_ut": S2_ut,
        "M_r": M_r,
        "M0": M0,
        "D_r": D_r,
        "D0": D0,
        "Q_r": Q_r,
        "Q0": Q0,
        "K_r": K_r,
        "K0": K0,
        "a_om_par": a_om_par,
        "a_om_per": a_om_per,
    }


def make_log_shifts(N, n_max=32):
    """Return logarithmically spaced integer shifts s in [1, N//3]."""
    hi = max(2, N // 3)
    raw = np.unique(np.round(np.geomspace(1, hi, n_max)).astype(np.int32))
    # Ensure small shifts 1..6 are all present
    small = np.arange(1, min(7, hi + 1), dtype=np.int32)
    return np.unique(np.concatenate([small, raw]))


def high_order_sf_snapshot(solver, shifts=None, p_list=(1, 2, 3, 4, 5, 6, 7),
                           directions=((1, 0), (0, 1), (1, 1), (1, -1))):
    """Compute high-order single-field, mixed, Watanabe-Gotoh, skewness, and conditional-dissipation SFs.

    Evaluates increments along specified lattice direction vectors (dx_i, dy_i) * s:
      - Along axis dirs (1,0), (0,1): separation r = s * dx
      - Along diag dirs (1,1), (1,-1): separation r = s * sqrt(2) * dx
    Returns arrays sorted by exact separation r (grouped separately for axis vs diag to avoid mixing angles).
    """
    N = solver.N
    dx = solver.cfg.L / N
    if shifts is None:
        shifts = make_log_shifts(N, n_max=26)

    th, ux, uy, psi = solver.get_physical_fields()
    eps_x = solver.get_dissipation_field()
    # Cast to float64 for moment accuracy (prevents catastrophic overflow/rounding at p=7)
    th = th.astype(np.float64, copy=False)
    ux = ux.astype(np.float64, copy=False)
    uy = uy.astype(np.float64, copy=False)
    eps_x = eps_x.astype(np.float64, copy=False)

    # Separate axis dirs and diag dirs
    dir_groups = []
    for label, dlist in [
        ("axis", [d for d in directions if d[0] == 0 or d[1] == 0]),
        ("diag", [d for d in directions if d[0] != 0 and d[1] != 0]),
    ]:
        if dlist:
            norm = math.sqrt(dlist[0][0] ** 2 + dlist[0][1] ** 2)
            dir_groups.append((label, dlist, norm))

    r_list = []
    p_arr = list(p_list)
    keys_sf = ["S_th", "S_up", "S_ut", "S_mix", "S_wg"]
    acc = {k: [] for k in keys_sf}
    acc_signed = {
        "S3_th": [], "S3_up": [], "S3_ut": [], "S3_mix": [], "S3_mix_per": [],
        "SH_par": [], "S4_th_s": [], "S4_up_s": [],
        "cond_eps_0": [], "cond_eps_2": [], "cond_eps_4": [],
        "cond_eps_2_sym": [], "cond_eps_4_sym": [],
    }
    # Check x-only vs y-only anisotropy for S2_th and S3_mix
    aniso = {"S2_th_x": [], "S2_th_y": [], "S3_mix_x": [], "S3_mix_y": []}
    psi64 = psi.astype(np.float64, copy=False)

    for label, dlist, dnorm in dir_groups:
        for s in shifts:
            r = float(s * dnorm * dx)
            if r > 0.45 * solver.cfg.L:
                continue
            r_list.append(r)
            n_d = len(dlist)
            s_th = np.zeros(len(p_arr))
            s_up = np.zeros(len(p_arr))
            s_ut = np.zeros(len(p_arr))
            s_mix = np.zeros(len(p_arr))
            s_wg = np.zeros(len(p_arr))
            sg = {k: 0.0 for k in acc_signed}
            s2x = s2y = s3x = s3y = float("nan")

            for (ex, ey) in dlist:
                rx = int(ex * s)
                ry = int(ey * s)
                # Shift in numpy array (axis 1 = x, axis 0 = y)
                dth = np.roll(th, (-ry, -rx), axis=(0, 1)) - th
                dux = np.roll(ux, (-ry, -rx), axis=(0, 1)) - ux
                duy = np.roll(uy, (-ry, -rx), axis=(0, 1)) - uy
                dpsi = np.roll(psi64, (-ry, -rx), axis=(0, 1)) - psi64
                eh = ex / dnorm
                ev = ey / dnorm
                dup = dux * eh + duy * ev
                dut = -dux * ev + duy * eh
                ath = np.abs(dth)
                aup = np.abs(dup)
                aut = np.abs(dut)
                dth2 = dth * dth
                flux_mag = np.abs(dup * dth2)
                # Fast exact integer powers instead of slow float pow() (5x speedup at N>=512!)
                if p_arr == [1, 2, 3, 4, 5, 6, 7]:
                    ath2 = dth2; ath3 = ath2 * ath; ath4 = ath2 * ath2; ath5 = ath4 * ath; ath6 = ath4 * ath2
                    aup2 = aup * aup; aup3 = aup2 * aup; aup4 = aup2 * aup2; aup5 = aup4 * aup; aup6 = aup4 * aup2
                    aut2 = aut * aut; aut3 = aut2 * aut; aut4 = aut2 * aut2; aut5 = aut4 * aut; aut6 = aut4 * aut2
                    fm1 = np.cbrt(flux_mag); fm2 = fm1 * fm1; fm3 = flux_mag
                    fm4 = fm3 * fm1; fm5 = fm3 * fm2; fm6 = fm3 * fm3; fm7 = fm6 * fm1
                    s_th += np.array([ath.mean(), ath2.mean(), ath3.mean(), ath4.mean(), ath5.mean(), ath6.mean(), (ath6 * ath).mean()])
                    s_up += np.array([aup.mean(), aup2.mean(), aup3.mean(), aup4.mean(), aup5.mean(), aup6.mean(), (aup6 * aup).mean()])
                    s_ut += np.array([aut.mean(), aut2.mean(), aut3.mean(), aut4.mean(), aut5.mean(), aut6.mean(), (aut6 * aut).mean()])
                    s_mix += np.array([dup.mean(), (dup * ath).mean(), (dup * ath2).mean(), (dup * ath3).mean(), (dup * ath4).mean(), (dup * ath5).mean(), (dup * ath6).mean()])
                    s_wg += np.array([fm1.mean(), fm2.mean(), fm3.mean(), fm4.mean(), fm5.mean(), fm6.mean(), fm7.mean()])
                else:
                    for i, p in enumerate(p_arr):
                        s_th[i] += float(np.mean(ath ** p))
                        s_up[i] += float(np.mean(aup ** p))
                        s_ut[i] += float(np.mean(aut ** p))
                        s_mix[i] += float(np.mean(dup)) if p == 1 else float(np.mean(dup * (ath ** (p - 1))))
                        s_wg[i] += float(np.mean(flux_mag ** (p / 3.0)))

                dth3 = dth2 * dth
                sg["S3_th"] += float(np.mean(dth3))
                sg["S3_up"] += float(np.mean(dup ** 3))
                sg["S3_ut"] += float(np.mean(dut ** 3))
                sg["S3_mix"] += float(np.mean(dup * dth2))
                sg["S3_mix_per"] += float(np.mean(dut * dth2))
                sg["SH_par"] += float(np.mean(dup * dth * dpsi))
                sg["S4_th_s"] += float(np.mean(dth2 * dth2))
                sg["S4_up_s"] += float(np.mean((dup * dup) ** 2))
                # Conditional dissipation appearing in exact Casimir balance:
                # <(dtheta)^{2q-2} * 0.5*(eps(x) + eps(x+h))>
                eps_p = np.roll(eps_x, (-ry, -rx), axis=(0, 1))
                eps_avg = 0.5 * (eps_x + eps_p)
                sg["cond_eps_0"] += float(np.mean(eps_x))
                sg["cond_eps_2"] += float(np.mean(dth2 * eps_x))
                sg["cond_eps_4"] += float(np.mean((dth2 * dth2) * eps_x))
                sg["cond_eps_2_sym"] += float(np.mean(dth2 * eps_avg))
                sg["cond_eps_4_sym"] += float(np.mean((dth2 * dth2) * eps_avg))

                if ex == 1 and ey == 0:
                    s2x = float(np.mean(dth2))
                    s3x = float(np.mean(dup * dth2))
                elif ex == 0 and ey == 1:
                    s2y = float(np.mean(dth2))
                    s3y = float(np.mean(dup * dth2))

            acc["S_th"].append(s_th / n_d)
            acc["S_up"].append(s_up / n_d)
            acc["S_ut"].append(s_ut / n_d)
            acc["S_mix"].append(s_mix / n_d)
            acc["S_wg"].append(s_wg / n_d)
            for k in acc_signed:
                acc_signed[k].append(sg[k] / n_d)
            aniso["S2_th_x"].append(s2x)
            aniso["S2_th_y"].append(s2y)
            aniso["S3_mix_x"].append(s3x)
            aniso["S3_mix_y"].append(s3y)

    r_arr = np.array(r_list)
    order = np.argsort(r_arr)
    out = {"r": r_arr[order], "p_list": np.array(p_arr)}
    for k in keys_sf:
        out[k] = np.array(acc[k])[order]  # shape (n_r, n_p)
    for k in acc_signed:
        out[k] = np.array(acc_signed[k])[order]
    for k in aniso:
        out[k] = np.array(aniso[k])[order]
    return out


def refined_similarity_snapshot(solver, ell_list, q_list=None):
    """Compute coarse-grained dissipation moments <eps_ell^q>, <log(eps_ell/eps)>, Var[log(eps_ell/eps)].

    Uses circular top-hat filter in Fourier space: G_hat(k) = 2 * J1(k * ell / 2) / (k * ell / 2).
    """
    if q_list is None:
        q_list = np.array([1, 2, 3, 4, 5, 6, 7], dtype=np.float64) / 3.0
    eps_x = solver.get_dissipation_field().astype(np.float64, copy=False)
    eps_mean = float(np.mean(eps_x))
    eps_h = sfft.rfft2(eps_x, workers=solver.workers)
    k = solver.k.astype(np.float64, copy=False)
    N = solver.N

    n_ell = len(ell_list)
    n_q = len(q_list)
    moments = np.zeros((n_ell, n_q))
    log_mean = np.zeros(n_ell)
    log_var = np.zeros(n_ell)

    # Cache radial bin geometry and j1 filter kernels on solver!
    if not hasattr(solver, "_rss_cache") or len(solver._rss_cache[0]) != len(ell_list):
        Gs = []
        for ell in ell_list:
            arg = 0.5 * k * ell
            G = np.ones_like(arg)
            nz = arg > 1e-8
            G[nz] = 2.0 * j1(arg[nz]) / arg[nz]
            Gs.append(G)
        solver._rss_cache = (np.array(ell_list, dtype=np.float64), Gs)
    Gs = solver._rss_cache[1]

    for i, G in enumerate(Gs):
        el = sfft.irfft2(eps_h * G, s=(N, N), workers=solver.workers)
        # Note: Gibbs ringing can produce tiny negative values for top-hat filter; clip cleanly for log/fractional q
        floor = 1e-30 * max(eps_mean, 1e-30)
        el_pos = np.maximum(el, floor)
        for j, q in enumerate(q_list):
            moments[i, j] = float(np.mean(el_pos ** q))
        lg = np.log(el_pos / max(eps_mean, 1e-30))
        log_mean[i] = float(np.mean(lg))
        log_var[i] = float(np.var(lg))

    return {
        "ell": np.array(ell_list, dtype=np.float64),
        "q_list": np.array(q_list, dtype=np.float64),
        "eps_mean": eps_mean,
        "moments": moments,
        "log_mean": log_mean,
        "log_var": log_var,
    }


def khm_correction_integrals(r, Q_r, Q0, M_r, M0, D_r, D0, alpha, nu, eps_nu):
    """Evaluate exact 2D isotropic KHM terms C_F(l), C_alpha^+(l), C_nu(l) and predicted S3_par(l).

    Exact formula:
        S3_par(l) = -2 * eps_nu * l * [1 - C_F(l) + C_alpha^+(l) - C_nu(l)]
    where:
        C_F(l)     = (2 / (eps_nu l^2)) int_0^l r [Q0 - Q(r)] dr
        C_alpha(l) = (2 alpha / (eps_nu l^2)) int_0^l r [M0 - M(r)] dr
        C_nu(l)    = (2 nu / (eps_nu l^2)) int_0^l r D(r) dr
    """
    ok = np.isfinite(r) & np.isfinite(Q_r) & np.isfinite(M_r) & np.isfinite(D_r) & (r > 0)
    rr = r[ok]
    # Prepend r=0 exact values
    r0 = np.concatenate(([0.0], rr))
    iF = r0 * np.concatenate(([0.0], Q0 - Q_r[ok]))
    iA = r0 * np.concatenate(([0.0], M0 - M_r[ok]))
    iV = r0 * np.concatenate(([D0], D_r[ok]))
    # Note: iV at r=0 is 0*D0 = 0
    iV[0] = 0.0
    # Cumulative trapezoid
    dr = np.diff(r0)
    cF = np.cumsum(0.5 * (iF[:-1] + iF[1:]) * dr)
    cA = np.cumsum(0.5 * (iA[:-1] + iA[1:]) * dr)
    cV = np.cumsum(0.5 * (iV[:-1] + iV[1:]) * dr)
    denom = eps_nu * rr * rr
    CF = 2.0 * cF / denom
    CA = 2.0 * alpha * cA / denom
    CV = 2.0 * nu * cV / denom
    S3_pred = -2.0 * eps_nu * rr * (1.0 - CF + CA - CV)
    return rr, CF, CA, CV, S3_pred
