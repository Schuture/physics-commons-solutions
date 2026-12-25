#!/usr/bin/env python3
"""Convergent time-domain Regge-Wheeler-Zerilli (RWZ) solver in null coordinates
(u, v) using exact distributional delta / delta' edge-crossing integration of
the Martel-Poisson (2005, gr-qc/0502028) covariant master equations.

Single-threaded sparse C kernel (gcc -O3), <50 MB RAM, reproducible via:
  export TMPDIR=$PWD/.tmp/PC-005849 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
  python3 submission/PC-005849/rwz_plunge.py
"""
import ctypes
import functools
import json
import math
import os
import subprocess
import time
import numpy as np
from scipy.special import lpmv

print = functools.partial(print, flush=True)
_C_LIB = None


def _get_march_kernel():
    global _C_LIB
    if _C_LIB is not None:
        return _C_LIB
    tmpdir = os.environ.get("TMPDIR", ".tmp/PC-005849")
    os.makedirs(tmpdir, exist_ok=True)
    c_path = os.path.join(tmpdir, "_rwz_march.c")
    so_path = os.path.join(tmpdir, "_rwz_march.so")
    code = r"""
#include <stddef.h>
void march_uv_sparse(int nu, int nv, int j_obs, double qh,
                     const double *fV_k, int fV_offset,
                     int n_nz, const int *nz_i, const int *nz_j,
                     const double *nz_re, const double *nz_im,
                     double *psi_prev_re, double *psi_prev_im,
                     double *psi_cur_re, double *psi_cur_im,
                     double *obs_re, double *obs_im) {
    obs_re[0] = psi_prev_re[j_obs];
    obs_im[0] = psi_prev_im[j_obs];
    int p = 0;
    for (int i = 0; i < nu - 1; ++i) {
        psi_cur_re[0] = 0.0;
        psi_cur_im[0] = 0.0;
        for (int j = 0; j < nv - 1; ++j) {
            const double c = qh * fV_k[j - i + fV_offset];
            const double inv = 1.0 / (4.0 + c);
            const double a = (4.0 - c) * inv;
            double sr = 0.0, si = 0.0;
            while (p < n_nz && nz_i[p] == i && nz_j[p] == j) {
                sr += nz_re[p];
                si += nz_im[p];
                ++p;
            }
            psi_cur_re[j + 1] = a * (psi_prev_re[j + 1] + psi_cur_re[j]) - psi_prev_re[j] + inv * sr;
            psi_cur_im[j + 1] = a * (psi_prev_im[j + 1] + psi_cur_im[j]) - psi_prev_im[j] + inv * si;
        }
        obs_re[i + 1] = psi_cur_re[j_obs];
        obs_im[i + 1] = psi_cur_im[j_obs];
        double *tr = psi_prev_re; psi_prev_re = psi_cur_re; psi_cur_re = tr;
        double *ti = psi_prev_im; psi_prev_im = psi_cur_im; psi_cur_im = ti;
    }
}
"""
    if not os.path.exists(so_path) or "march_uv_sparse" not in (open(c_path).read() if os.path.exists(c_path) else ""):
        with open(c_path, "w") as f:
            f.write(code)
        subprocess.check_call(["gcc", "-O3", "-shared", "-fPIC", c_path, "-o", so_path])
    lib = ctypes.CDLL(so_path)
    dp = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
    ip = np.ctypeslib.ndpointer(dtype=np.int32, flags="C_CONTIGUOUS")
    lib.march_uv_sparse.argtypes = [
        ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_double,
        dp, ctypes.c_int, ctypes.c_int, ip, ip, dp, dp,
        dp, dp, dp, dp, dp, dp,
    ]
    lib.march_uv_sparse.restype = None
    _C_LIB = lib
    return lib


def r_star_of_r(r):
    return r + 2.0 * np.log(0.5 * r - 1.0)


def r_and_f_of_r_star(rs):
    """Overflow/underflow-free Newton inversion using y = log((r-2)/2), y + exp(y) = (r*-2)/2."""
    scalar = np.isscalar(rs)
    rs = np.atleast_1d(np.asarray(rs, dtype=np.float64))
    rhs = 0.5 * (rs - 2.0)
    rhs_p = np.maximum(rhs, 1.0)
    rhs_2 = np.maximum(rhs - np.log(rhs_p), 1.0)
    y = np.where(rhs > 1.0, np.log(rhs_p) - np.log(rhs_p) / (1.0 + rhs_p), rhs)
    y = np.where(rhs > 2.0, np.log(rhs_2), y)
    for _ in range(40):
        ey = np.exp(np.clip(y, -700.0, 700.0))
        step = (y + ey - rhs) / (1.0 + ey)
        y = y - step
        if np.max(np.abs(step)) < 1e-14:
            break
    ey = np.exp(np.clip(y, -700.0, 700.0))
    r = 2.0 + 2.0 * ey
    f = np.where(y > 50.0, 1.0 / (1.0 + np.exp(-np.clip(y, -700.0, 700.0))), ey / (1.0 + ey))
    if scalar:
        return float(r[0]), float(f[0])
    return r, f


def integrate_geodesic(E, L, r0, t0=0.0, t_max=500.0, dt_rk=0.01, mode="plunge", phi0=0.0, direction=-1):
    if mode == "circular":
        r = r0
        f = 1.0 - 2.0 / r
        E = f / math.sqrt(1.0 - 3.0 / r)
        L = math.sqrt(r / (1.0 - 3.0 / r))
        omega = 1.0 / (r ** 1.5)
        n = int(math.ceil((t_max - t0) / dt_rk)) + 1
        ts = np.linspace(t0, t_max, n)
        return dict(
            t=ts, r=np.full(n, r), rs=np.full(n, r_star_of_r(r)), phi=phi0 + omega * (ts - t0),
            rdot=np.zeros(n), rddot=np.zeros(n), phidot=np.full(n, omega), phiddot=np.zeros(n),
            E=E, L=L,
        )

    def d2r_dtau2(r):
        return -1.0 / (r * r) + L * L / (r ** 3) - 3.0 * L * L / (r ** 4)

    def state_rhs(y):
        r, vr = y[1], y[2]
        f = 1.0 - 2.0 / r
        return np.array([E / f, vr, d2r_dtau2(r), L / (r * r)])

    f0 = 1.0 - 2.0 / r0
    arg0 = E * E - f0 * (1.0 + L * L / (r0 * r0))
    if arg0 < -1e-12:
        raise ValueError(f"Forbidden initial radius r0={r0} for E={E}, L={L} (arg={arg0})")
    vr0 = direction * math.sqrt(max(arg0, 0.0))

    y = np.array([t0, r0, vr0, phi0], dtype=np.float64)
    ys = [y.copy()]
    while y[0] < t_max and y[1] > 2.0 + 1e-7 and y[1] < 2.0 * max(r0, 100.0) + 200.0:
        f_cur = 1.0 - 2.0 / y[1]
        dtau = min(dt_rk * f_cur / max(E, 0.1), 0.2 * dt_rk if y[1] < 6.0 else dt_rk)
        dtau = max(dtau, 1e-8)
        k1 = state_rhs(y)
        k2 = state_rhs(y + 0.5 * dtau * k1)
        k3 = state_rhs(y + 0.5 * dtau * k2)
        k4 = state_rhs(y + dtau * k3)
        y_next = y + (dtau / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        if y_next[1] <= 2.0 + 1e-9:
            break
        y = y_next
        ys.append(y.copy())

    ys = np.array(ys)
    ts, rs, vrs, phis = ys[:, 0], ys[:, 1], ys[:, 2], ys[:, 3]
    fs = 1.0 - 2.0 / rs
    ut = E / fs
    rdot = vrs / ut
    phidot = (L / (rs * rs)) / ut
    ar = d2r_dtau2(rs)
    dut_dtau = -2.0 * E * vrs / (rs * rs * fs * fs)
    rddot = (ar - rdot * dut_dtau) / (ut * ut)
    phiddot = (-2.0 * L * vrs / (rs ** 3) - phidot * dut_dtau) / (ut * ut)
    return dict(
        t=ts, r=rs, rs=r_star_of_r(rs), phi=phis,
        rdot=rdot, rddot=rddot, phidot=phidot, phiddot=phiddot,
        E=E, L=L,
    )


def ylm_equator(l, m):
    mm = abs(m)
    norm = math.sqrt((2 * l + 1) / (4.0 * math.pi) * math.factorial(l - mm) / math.factorial(l + mm))
    P = float(lpmv(mm, l, 0.0))
    dP_dth = -(l + mm) * float(lpmv(mm, l - 1, 0.0)) if l - 1 >= mm else 0.0
    sgn = (-1) ** mm if m < 0 else 1
    return sgn * norm * P, sgn * norm * dP_dth


def rwz_source_coeffs_even(l, m, E, L, r, rdot, rddot, phidot, phiddot, phi):
    lam = l * (l + 1)
    mu = (l - 1) * (l + 2)
    f = 1.0 - 2.0 / r
    fp = 2.0 / (r * r)
    Lam = mu + 6.0 / r
    ut = E / f
    ur = ut * rdot
    up = L / (r * r)
    Y0, _ = ylm_equator(l, m)
    Yc = Y0 * np.exp(-1j * m * phi)
    Y_ph = -1j * m * Yc
    Y_phph = (-m * m + 0.5 * lam) * Yc
    pref = 8.0 * math.pi / (r * r * ut)
    qtt = pref * ut * ut * Yc
    qrr = pref * ur * ur * Yc
    qr = (16.0 * math.pi / lam) * (ur * up / ut) * Y_ph
    qflat = 8.0 * math.pi * (up * up / ut) * Yc
    qsharp = (32.0 * math.pi * r * r / (mu * lam)) * (up * up / ut) * Y_phph
    h = f * qtt - qrr / f
    A = 4.0 * r * r * f * f / (lam * Lam)
    Ap = (4.0 / lam) * (2.0 * r * f / Lam + (r - 2.0) ** 2 * (6.0 / (r * r)) / (Lam * Lam))
    poly = mu * (mu - 2.0) + 12.0 * (mu - 3.0) / r + 84.0 / (r * r)
    G_fS = (
        f * (4.0 / Lam) * qr - f * (1.0 / r) * qsharp
        + (2.0 * f / (lam * Lam)) * ((24.0 / Lam) * qrr + 2.0 * r * f * qflat - (r / Lam) * poly * h)
        - Ap * h
    )
    F_fS = A * h
    G, F = -G_fS, -F_fS
    return G / f + F * fp / (f * f), F / (f * f)


def rwz_source_coeffs_odd(l, m, E, L, r, rdot, rddot, phidot, phiddot, phi):
    lam = l * (l + 1)
    mu = (l - 1) * (l + 2)
    f = 1.0 - 2.0 / r
    fp = 2.0 / (r * r)
    _, dY0 = ylm_equator(l, m)
    X_ph = dY0 * np.exp(-1j * m * phi)
    dX_ph_dt = -1j * m * phidot * X_ph
    c = 16.0 * math.pi * L / lam
    pr = c * (rdot / (r * r)) * X_ph
    dpr_dt = c * ((rddot / (r * r) - 2.0 * rdot * rdot / (r ** 3)) * X_ph + (rdot / (r * r)) * dX_ph_dt)
    pt = c * (1.0 / (r * r)) * X_ph
    F_fS = (2.0 * r / mu) * (f * f * pt - rdot * pr)
    G_fS = (
        (2.0 * r / mu) * dpr_dt + (2.0 / mu) * rdot * pr
        - (2.0 / mu) * (f * f + 2.0 * r * f * fp) * pt + (4.0 * f / (mu * r)) * pt
    )
    G, F = -G_fS, -F_fS
    return G / f + F * fp / (f * f), F / (f * f)


def potential_fV(r, l, parity, f=None):
    mu = (l - 1) * (l + 2)
    if f is None:
        f = 1.0 - 2.0 / r
    if parity == "odd":
        return f * (l * (l + 1) / (r * r) - 6.0 / (r ** 3))
    Lam = mu + 6.0 / r
    return (f / (Lam * Lam)) * (
        mu * mu * ((mu + 2.0) / (r * r) + 6.0 / (r ** 3)) + (36.0 / (r ** 4)) * (mu + 2.0 / r)
    )


def solve_mode_uv(geo, l, m, h, u_min, u_max, v_min, v_max, init_wave_packet=None):
    parity = "even" if (l + m) % 2 == 0 else "odd"
    nu = int(round((u_max - u_min) / h)) + 1
    nv = int(round((v_max - v_min) / h)) + 1
    us = u_min + h * np.arange(nu)
    vs = v_min + h * np.arange(nv)
    k_min, k_max = -(nu - 1), nv - 1
    rs_k = 0.5 * (v_min - u_min + np.arange(k_min, k_max + 1) * h)
    r_k, f_k = r_and_f_of_r_star(rs_k)
    fV_kc = np.ascontiguousarray(potential_fV(r_k, l, parity, f=f_k), dtype=np.float64)
    fV_offset = -k_min

    src_dict = {}
    def add_src(ic, jc, val):
        if 0 <= ic < nu - 1 and 0 <= jc < nv - 1:
            src_dict[(ic, jc)] = src_dict.get((ic, jc), 0.0j) + val

    if geo is not None:
        ts_g, rss_g = geo["t"], geo["rs"]
        us_g, vs_g = ts_g - rss_g, ts_g + rss_g
        src_fn = rwz_source_coeffs_even if parity == "even" else rwz_source_coeffs_odd

        def eval_src(tq):
            r = float(np.interp(tq, ts_g, geo["r"]))
            rd = float(np.interp(tq, ts_g, geo["rdot"]))
            rdd = float(np.interp(tq, ts_g, geo["rddot"]))
            ph = float(np.interp(tq, ts_g, geo["phi"]))
            phd = float(np.interp(tq, ts_g, geo["phidot"]))
            phdd = float(np.interp(tq, ts_g, geo["phiddot"]))
            tG, tF = src_fn(l, m, geo["E"], geo["L"], r, rd, rdd, phd, phdd, ph)
            return tG, tF, rd / (1.0 - 2.0 / r)

        u_lo, u_hi = us_g[0], us_g[-1]
        v_lo, v_hi = vs_g[0], vs_g[-1]
        t_enter = max(ts_g[0],
                      float(np.interp(u_min, us_g, ts_g)) if u_lo < u_min <= u_hi else ts_g[0],
                      float(np.interp(v_min, vs_g, ts_g)) if v_lo < v_min <= v_hi else ts_g[0])
        t_exit = min(ts_g[-1],
                     float(np.interp(u_max, us_g, ts_g)) if u_lo <= u_max < u_hi else ts_g[-1],
                     float(np.interp(v_max, vs_g, ts_g)) if v_lo <= v_max < v_hi else ts_g[-1])
        if t_exit > t_enter:
            events = [(t_enter, "start", -1), (t_exit, "end", -1)]
            for i in range(max(0, int(math.floor((u_lo - u_min) / h))), min(nu - 1, int(math.ceil((u_hi - u_min) / h))) + 1):
                if u_lo < us[i] < u_hi:
                    ti = float(np.interp(us[i], us_g, ts_g))
                    if t_enter < ti < t_exit:
                        events.append((ti, "u", i))
            for j in range(max(0, int(math.floor((v_lo - v_min) / h))), min(nv - 1, int(math.ceil((v_hi - v_min) / h))) + 1):
                if v_lo < vs[j] < v_hi:
                    tj = float(np.interp(vs[j], vs_g, ts_g))
                    if t_enter < tj < t_exit:
                        events.append((tj, "v", j))
            events.sort(key=lambda x: x[0])
            for s in range(len(events) - 1):
                ta, tb = events[s][0], events[s + 1][0]
                if tb - ta <= 1e-14:
                    continue
                tm = 0.5 * (ta + tb)
                ic = int(math.floor((float(np.interp(tm, ts_g, us_g)) - u_min) / h))
                jc = int(math.floor((float(np.interp(tm, ts_g, vs_g)) - v_min) / h))
                if 0 <= ic < nu - 1 and 0 <= jc < nv - 1:
                    tG, _, _ = eval_src(tm)
                    add_src(ic, jc, 2.0 * tG * (tb - ta))
            for tc, kind, idx in events:
                if kind == "u":
                    jc = int(math.floor((float(np.interp(tc, ts_g, vs_g)) - v_min) / h))
                    if 0 <= jc < nv - 1:
                        _, tF, rds = eval_src(tc)
                        val = 2.0 * tF / (1.0 - rds)
                        add_src(idx - 1, jc, -val)
                        add_src(idx, jc, val)
                elif kind == "v":
                    ic = int(math.floor((float(np.interp(tc, ts_g, us_g)) - u_min) / h))
                    if 0 <= ic < nu - 1:
                        _, tF, rds = eval_src(tc)
                        val = 2.0 * tF / (1.0 + rds)
                        add_src(ic, idx - 1, val)
                        add_src(ic, idx, -val)

    psi_prev = np.zeros(nv, dtype=np.complex128)
    if init_wave_packet is not None:
        psi_prev[:] = init_wave_packet(vs)

    if src_dict:
        keys = sorted(src_dict.keys())
        nz_i = np.array([k[0] for k in keys], dtype=np.int32)
        nz_j = np.array([k[1] for k in keys], dtype=np.int32)
        nz_v = np.array([src_dict[k] for k in keys], dtype=np.complex128)
        nz_re = np.ascontiguousarray(nz_v.real, dtype=np.float64)
        nz_im = np.ascontiguousarray(nz_v.imag, dtype=np.float64)
        n_nz = len(keys)
    else:
        nz_i = np.zeros(1, dtype=np.int32)
        nz_j = np.zeros(1, dtype=np.int32)
        nz_re = np.zeros(1, dtype=np.float64)
        nz_im = np.zeros(1, dtype=np.float64)
        n_nz = 0

    o_re, o_im = np.zeros(nu, dtype=np.float64), np.zeros(nu, dtype=np.float64)
    _get_march_kernel().march_uv_sparse(
        nu, nv, nv - 1, 0.25 * h * h, fV_kc, fV_offset,
        n_nz, nz_i, nz_j, nz_re, nz_im,
        np.ascontiguousarray(psi_prev.real, dtype=np.float64),
        np.ascontiguousarray(psi_prev.imag, dtype=np.float64),
        np.zeros(nv, dtype=np.float64), np.zeros(nv, dtype=np.float64),
        o_re, o_im,
    )
    psi_obs = o_re + 1j * o_im
    return us, psi_obs, np.gradient(psi_obs, h)


def run_plunge_case(E, L, r0, l_max, h, dt_pre, dt_post=100.0, v_extra=120.0, t_max=500.0):
    geo = integrate_geodesic(E, L, r0, t0=0.0, t_max=t_max, dt_rk=0.01, mode="plunge")
    idx_lr = int(np.argmin(np.abs(geo["r"] - 3.0)))
    u_lr = float(geo["t"][idx_lr] - geo["rs"][idx_lr])
    u_min = float(geo["t"][0] - geo["rs"][0]) - 10.0
    u_max = u_lr + dt_post
    v_min = float(geo["t"][0] + geo["rs"][0]) - 10.0
    v_max = u_max + v_extra
    u_cut = u_lr - dt_pre
    E_tot, J_tot = 0.0, 0.0
    by_l = {}
    for l in range(2, l_max + 1):
        pref = (l - 1) * l * (l + 1) * (l + 2) / (64.0 * math.pi)
        e_l, j_l = 0.0, 0.0
        for m in range(0, l + 1):
            us, psi, psid = solve_mode_uv(geo, l, m, h, u_min, u_max, v_min, v_max)
            mask = us >= u_cut
            mult = 1.0 if m == 0 else 2.0
            e_l += mult * pref * float(np.trapezoid(np.abs(psid[mask]) ** 2, us[mask]))
            j_l += mult * pref * float(np.trapezoid(np.real(1j * m * np.conj(psi[mask]) * psid[mask]), us[mask]))
        by_l[str(l)] = {"E": e_l, "J": j_l}
        E_tot += e_l
        J_tot += j_l
    return {
        "E_geod": E, "L_geod": L, "r0": r0, "h": h, "l_max": l_max,
        "u_min": u_min, "u_lr": u_lr, "u_cut": u_cut, "u_max": u_max,
        "E_rad_coeff": E_tot, "J_rad_coeff": J_tot,
        "M_f_minus_1_over_eps2_mhat2": -E_tot,
        "J_f_over_eps2_mhat2": -J_tot,
        "by_l": by_l,
    }


def main():
    t0 = time.time()
    out = {}

    # 1. Benchmark 1: Circular orbit r=7.9456 (Martel 2004 Table I: E_dot=2.0317e-4, L_dot=4.5446e-3)
    print("Benchmark 1: Circular orbit r=7.9456")
    geo_c = integrate_geodesic(0.0, 0.0, 7.9456, t0=0.0, t_max=360.0, dt_rk=0.01, mode="circular")
    rs_c = r_star_of_r(7.9456)
    circ = {}
    for h in [0.4, 0.2]:
        e_tot, l_tot = 0.0, 0.0
        for l in range(2, 6):
            pref = (l - 1) * l * (l + 1) * (l + 2) / (64.0 * math.pi)
            for m in range(0, l + 1):
                us, psi, psid = solve_mode_uv(geo_c, l, m, h, -15.0, 360.0 - rs_c, rs_c - 15.0, 360.0 + 100.0)
                mask = (us >= 200.0) & (us <= 340.72)
                dur = float(us[mask][-1] - us[mask][0])
                mult = 1.0 if m == 0 else 2.0
                e_tot += mult * pref * float(np.trapezoid(np.abs(psid[mask]) ** 2, us[mask])) / dur
                l_tot += mult * pref * float(np.trapezoid(np.real(1j * m * np.conj(psi[mask]) * psid[mask]), us[mask])) / dur
        circ[f"h={h}"] = {"E_dot": e_tot, "L_dot": l_tot, "ref_E_dot": 2.0317e-4, "ref_L_dot": 4.5446e-3}
        print(f"  h={h}: E_dot={e_tot:.6e}, L_dot={l_tot:.6e}")
    out["benchmark_circular_7p9456"] = circ

    # 2. Benchmark 2: Parabolic flyby p=8.201 (Martel 2004 Table II: E_inf=0.71130, L_inf=6.6010)
    print("Benchmark 2: Parabolic flyby p=8.201")
    L_para = 8.201 / math.sqrt(8.201 - 4.0)
    geo_p = integrate_geodesic(1.0, L_para, 40.0, t0=0.0, t_max=600.0, dt_rk=0.02, mode="plunge", direction=-1)
    u_peri = float(geo_p["t"][np.argmin(geo_p["r"])] - geo_p["rs"][np.argmin(geo_p["r"])])
    para = {}
    for h in [0.5, 0.25]:
        e_p, l_p = 0.0, 0.0
        for l in range(2, 6):
            pref = (l - 1) * l * (l + 1) * (l + 2) / (64.0 * math.pi)
            for m in range(0, l + 1):
                us, psi, psid = solve_mode_uv(geo_p, l, m, h, float(geo_p["t"][0]-geo_p["rs"][0])-10.0, u_peri+140.0,
                                              float(geo_p["t"][0]+geo_p["rs"][0])-10.0, u_peri+240.0)
                mask = us >= (u_peri - 120.0)
                mult = 1.0 if m == 0 else 2.0
                e_p += mult * pref * float(np.trapezoid(np.abs(psid[mask]) ** 2, us[mask]))
                l_p += mult * pref * float(np.trapezoid(np.real(1j * m * np.conj(psi[mask]) * psid[mask]), us[mask]))
        para[f"h={h}"] = {"E_inf": e_p, "L_inf": l_p, "ref_E_inf": 0.71130, "ref_L_inf": 6.6010}
        print(f"  h={h}: E_inf={e_p:.5f}, L_inf={l_p:.5f}")
    out["benchmark_parabolic_8p201"] = para

    # 3. Benchmark 3 + Convergence: Radial plunge E=1, L=0 (full m=0..l sum on equator == exact z-axis!)
    # Compare DRPP (1971) ~0.0104 (l=2 ~ 0.0091, l=3 ~ 0.0011, l=4 ~ 0.00018)
    print("Benchmark 3: Radial plunge E=1, L=0 convergence (r0=50, u_cut=u_lr-50)")
    rad_conv = {}
    for h in [0.4, 0.2, 0.1]:
        r = run_plunge_case(1.0, 0.0, 50.0, l_max=5, h=h, dt_pre=50.0, dt_post=90.0, v_extra=100.0, t_max=500.0)
        rad_conv[f"h={h}"] = {"E_rad": r["E_rad_coeff"], "by_l": {k: v["E"] for k, v in r["by_l"].items()}}
        print(f"  h={h}: E_rad={r['E_rad_coeff']:.6f}  l2={r['by_l']['2']['E']:.6f}  l3={r['by_l']['3']['E']:.6f}  l4={r['by_l']['4']['E']:.6f}  l5={r['by_l']['5']['E']:.6f}")
    # Also check window sensitivity at h=0.2 (r0=50)
    win = {}
    geo_r = integrate_geodesic(1.0, 0.0, 50.0, t0=0.0, t_max=500.0, dt_rk=0.01, mode="plunge")
    u_lr_r = float(geo_r["t"][np.argmin(np.abs(geo_r["r"] - 3.0))] - geo_r["rs"][np.argmin(np.abs(geo_r["r"] - 3.0))])
    waves_r = {}
    for l in range(2, 5):
        for m in range(0, l + 1):
            waves_r[(l, m)] = solve_mode_uv(geo_r, l, m, 0.2, float(geo_r["t"][0]-geo_r["rs"][0])-10.0, u_lr_r+90.0,
                                            float(geo_r["t"][0]+geo_r["rs"][0])-10.0, u_lr_r+190.0)
    for dt_pre in [30.0, 50.0, 70.0, 90.0]:
        et = 0.0
        for l in range(2, 5):
            pref = (l - 1) * l * (l + 1) * (l + 2) / (64.0 * math.pi)
            for m in range(0, l + 1):
                us, _, psid = waves_r[(l, m)]
                mask = us >= (u_lr_r - dt_pre)
                et += (1.0 if m == 0 else 2.0) * pref * float(np.trapezoid(np.abs(psid[mask]) ** 2, us[mask]))
        win[f"u_lr-{int(dt_pre)}"] = et
    out["radial_plunge_E1_L0"] = {"convergence": rad_conv, "window_sensitivity_h0p2_l2to4": win}
    print(f"  window sens (l=2..4): {win}")

    # 4. Non-radial plunge convergence at E=1, L=3.0 (h=0.4, 0.2, 0.1) + survey at h=0.2 (r0=45, dt_pre=60)
    print("Non-radial plunge convergence (E=1, L=3.0, r0=45, u_cut=u_lr-60)")
    l3_conv = {}
    for h in [0.4, 0.2, 0.1]:
        r = run_plunge_case(1.0, 3.0, 45.0, l_max=4, h=h, dt_pre=60.0, dt_post=90.0, v_extra=100.0, t_max=500.0)
        l3_conv[f"h={h}"] = {"E_rad": r["E_rad_coeff"], "J_rad": r["J_rad_coeff"], "by_l": r["by_l"]}
        print(f"  h={h}: E_rad={r['E_rad_coeff']:.6f}, J_rad={r['J_rad_coeff']:.6f}")
    out["plunge_E1_L3_convergence_l2to4"] = l3_conv

    print("Plunge survey (h=0.2, l_max=5, dt_pre=60)")
    survey = {}
    for name, E, L, r0, dt_pre in [
        ("E1.0_L0.0", 1.0, 0.0, 45.0, 60.0),
        ("E1.0_L1.0", 1.0, 1.0, 45.0, 60.0),
        ("E1.0_L2.0", 1.0, 2.0, 45.0, 60.0),
        ("E1.0_L3.0", 1.0, 3.0, 45.0, 60.0),
        ("E1.0_L3.5", 1.0, 3.5, 45.0, 60.0),
        ("E1.0_L3.9", 1.0, 3.9, 45.0, 90.0),
        ("E1.1_L2.0", 1.1, 2.0, 45.0, 60.0),
    ]:
        r = run_plunge_case(E, L, r0, l_max=5, h=0.2, dt_pre=dt_pre, dt_post=90.0, v_extra=100.0, t_max=500.0)
        survey[name] = r
        print(f"  {name}: E_rad={r['E_rad_coeff']:.6f}, J_rad={r['J_rad_coeff']:.6f}")
    out["plunge_survey_h0p2_lmax5"] = survey

    # 5. Gluing-data freedom parabola: smooth compactly supported (l=2, m=0) vacuum GW packet lambda * w
    print("Gluing-data freedom parabola check (h=0.2)")
    geo_g = integrate_geodesic(1.0, 0.0, 40.0, t0=0.0, t_max=400.0, dt_rk=0.01, mode="plunge")
    u_lr_g = float(geo_g["t"][np.argmin(np.abs(geo_g["r"] - 3.0))] - geo_g["rs"][np.argmin(np.abs(geo_g["r"] - 3.0))])
    u_min_g, u_max_g = float(geo_g["t"][0]-geo_g["rs"][0])-15.0, u_lr_g+90.0
    v_min_g, v_max_g = float(geo_g["t"][0]+geo_g["rs"][0])-15.0, u_lr_g+190.0
    vc = v_min_g + 35.0
    def wp_bump(v):
        s = (v - vc) / 10.0
        b = np.zeros_like(v, dtype=np.float64)
        mask = np.abs(s) < 1.0
        b[mask] = np.exp(-1.0 / (1.0 - s[mask] ** 2)) * np.sin(0.5 * (v[mask] - vc))
        return b
    pref20 = 24.0 / (64.0 * math.pi)
    us_g, psi_p, psid_p = solve_mode_uv(geo_g, 2, 0, 0.2, u_min_g, u_max_g, v_min_g, v_max_g)
    _, psi_w, psid_w = solve_mode_uv(None, 2, 0, 0.2, u_min_g, u_max_g, v_min_g, v_max_g, init_wave_packet=wp_bump)
    A_q = pref20 * float(np.trapezoid(np.abs(psid_p) ** 2, us_g))
    B_q = 2.0 * pref20 * float(np.trapezoid(np.real(np.conj(psid_p) * psid_w), us_g))
    C_q = pref20 * float(np.trapezoid(np.abs(psid_w) ** 2, us_g))
    vals = {}
    for lam in [-2.0, -1.0, 0.0, 0.5, 1.0, 2.0, 5.0]:
        _, _, psid_s = solve_mode_uv(geo_g, 2, 0, 0.2, u_min_g, u_max_g, v_min_g, v_max_g,
                                     init_wave_packet=(lambda v, L=lam: L * wp_bump(v)))
        E_s = pref20 * float(np.trapezoid(np.abs(psid_s) ** 2, us_g))
        E_pred = A_q + B_q * lam + C_q * lam * lam
        vals[str(lam)] = {"E_20_direct": E_s, "E_20_parabola": E_pred, "rel_diff": abs(E_s - E_pred) / max(E_s, 1e-15)}
    out["gluing_freedom_demo"] = {"A": A_q, "B": B_q, "C": C_q, "min_lambda": -B_q / (2.0 * C_q), "values": vals}
    print(f"  A={A_q:.6f}, B={B_q:.6f}, C={C_q:.6f} (max rel_diff={max(v['rel_diff'] for v in vals.values()):.2e})")

    out["runtime_sec"] = round(time.time() - t0, 2)
    with open("submission/PC-005849/rwz_plunge_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"DONE in {out['runtime_sec']} s.")


if __name__ == "__main__":
    main()
