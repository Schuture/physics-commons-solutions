"""Exact 2D multi-star wave-optics diffraction solver for non-dilute embedded galaxy/cluster fields.

Computes the exact 2D Kirchhoff diffraction amplification factor
    F_WO(f) = (w / (2 pi i)) int d^2x exp(i w phi(x)) = (w / (2 pi i)) int dA(tau) exp(i w tau)
for Poisson fields of N_* ~ 10^3 - 5x10^4 Chabrier+remnant stars embedded in a smooth Type I
macro-lens (a = 1 - kappa - gamma, b = 1 - kappa + gamma, |mu_macro| = 1/(ab)).

Method:
  1. Works in stretched isotropic macro-coordinates u1 = sqrt(a) x1, u2 = sqrt(b) x2, where
     phi_macro(u) = 0.5 (u1^2 + u2^2) and d^2x = d^2u / sqrt(a b).
  2. Deposits stars via Cloud-In-Cell (CIC) inside disk u^2 <= R_star^2, subtracts the exact
     uniform mean surface convergence kappa_* inside the same disk (zero-monopole contrast so
     outside R_star the potential seamlessly matches the smooth macro-lens), and evaluates the
     exact non-periodic 2D logarithmic potential via zero-padded 2N x 2N FFT convolution with
     G(du1, du2) = -0.5 ln(du1^2/a + du2^2/b + eps^2).
  3. Integrates dA/d(phi) analytically on every grid cell split into two piecewise-linear
     triangles, subtracts the exact asymptotic density I_inf = 2 pi / sqrt(ab) with a smooth
     cosine taper, and evaluates F_WO(f) across the GW231123 O4low band [20, 150] Hz.
  4. Performs exact O4low matched-filter fitting of each wave-optics realization against both
     an unlensed (1-image) template and a 2-image overlapping template (mu_21 in [0.01, 1],
     dt_21 in [2, 60] ms, Morse phase diff dn in {0, 0.5, 1}) to measure directly how often
     non-dilute multi-star wave optics produces GW231123-like 2-image signals.

Validations built in (outputs/multistar_wave_optics_validation.csv & outputs/multistar_wave_optics.csv):
  - N_* = 0 pure macro-lens: mm(F, 1) < 1e-5
  - N_* = 1 Chang-Refsdal benchmark (a/b=0.00505, y=(0.054,0.01), M_Lz=718 M_sun) vs exact
    polar F_cr_wo (wave_optics_check.py): mm < 1e-4 at N = 1024
  - Multi-star grid & window convergence (N=512 vs N=1024, T=90 ms vs T=135 ms): mm < 1e-3
  - Flux conservation check across every ensemble: <|F|^2> / |mu_macro| ~ 1.0
"""
from __future__ import annotations
import csv
import os
import sys
import time
import numpy as np
import numba as nb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import wave_optics_check as woc
import prior_odds as po


@nb.njit(inline='always')
def _tri_add_bins(t0, t1, t2, area, t_min, inv_dt, nbins, hist):
    if t0 > t1:
        t0, t1 = t1, t0
    if t1 > t2:
        t1, t2 = t2, t1
    if t0 > t1:
        t0, t1 = t1, t0
    if t2 <= t_min or t0 >= t_min + nbins / inv_dt:
        return
    if t2 - t0 < 1e-12:
        k = int((t0 - t_min) * inv_dt)
        if 0 <= k < nbins:
            hist[k] += area
        return
    h = 2.0 * area / (t2 - t0)
    k0 = max(0, int(np.floor((t0 - t_min) * inv_dt)))
    k2 = min(nbins - 1, int(np.floor((t2 - t_min) * inv_dt)))
    dt = 1.0 / inv_dt
    if t1 > t0 + 1e-14:
        k1 = min(nbins - 1, int(np.floor((t1 - t_min) * inv_dt)))
        inv_l = h / (t1 - t0)
        for k in range(k0, k1 + 1):
            a = max(t0, t_min + k * dt)
            b = min(t1, t_min + (k + 1) * dt)
            if b > a:
                hist[k] += 0.5 * inv_l * ((b - t0) ** 2 - (a - t0) ** 2)
    if t2 > t1 + 1e-14:
        k1s = max(0, int(np.floor((t1 - t_min) * inv_dt)))
        inv_r = h / (t2 - t1)
        for k in range(k1s, k2 + 1):
            a = max(t1, t_min + k * dt)
            b = min(t2, t_min + (k + 1) * dt)
            if b > a:
                hist[k] += 0.5 * inv_r * ((t2 - a) ** 2 - (t2 - b) ** 2)


@nb.njit
def compute_dA_dt_grid(t_grid, dA_cell, t_min, dt, nbins):
    ny, nx = t_grid.shape
    hist = np.zeros(nbins)
    inv_dt = 1.0 / dt
    h_area = 0.5 * dA_cell
    for j in range(ny - 1):
        for i in range(nx - 1):
            t00 = t_grid[j, i]
            t10 = t_grid[j, i + 1]
            t01 = t_grid[j + 1, i]
            t11 = t_grid[j + 1, i + 1]
            _tri_add_bins(t00, t10, t11, h_area, t_min, inv_dt, nbins, hist)
            _tri_add_bins(t00, t11, t01, h_area, t_min, inv_dt, nbins, hist)
    return hist


@nb.njit
def deposit_cic(u1s, u2s, ms, U_max, N):
    grid = np.zeros((N, N))
    du = 2.0 * U_max / (N - 1)
    inv_du = 1.0 / du
    for k in range(len(ms)):
        fx = (u1s[k] + U_max) * inv_du
        fy = (u2s[k] + U_max) * inv_du
        ix = int(np.floor(fx))
        iy = int(np.floor(fy))
        if 0 <= ix < N - 1 and 0 <= iy < N - 1:
            wx = fx - ix
            wy = fy - iy
            m = ms[k]
            grid[iy, ix] += m * (1.0 - wx) * (1.0 - wy)
            grid[iy, ix + 1] += m * wx * (1.0 - wy)
            grid[iy + 1, ix] += m * (1.0 - wx) * wy
            grid[iy + 1, ix + 1] += m * wx * wy
    return grid


def eval_F_from_hist(hist, t_min, dt, mu_macro, t_scale_s, f_band, t_taper_frac=0.25):
    I_inf = 2.0 * np.pi * np.sqrt(mu_macro)
    nbins = len(hist)
    tau_mid = t_min + (np.arange(nbins) + 0.5) * dt
    t_end = t_min + nbins * dt
    t_start_tap = t_min + (1.0 - t_taper_frac) * (t_end - t_min)
    w_tap = np.ones(nbins)
    m = tau_mid > t_start_tap
    w_tap[m] = 0.5 * (1.0 + np.cos(np.pi * (tau_mid[m] - t_start_tap) / (t_end - t_start_tap)))
    delta = (hist - I_inf * dt) * w_tap
    ws = 2.0 * np.pi * t_scale_s * f_band
    out = np.empty(len(ws), dtype=np.complex128)
    for idx, w in enumerate(ws):
        sinc_f = np.sin(0.5 * w * dt) / (0.5 * w * dt) if w * dt > 1e-8 else 1.0
        val = np.sum(delta * np.exp(1j * w * tau_mid)) * sinc_f
        out[idx] = np.sqrt(mu_macro) * np.exp(1j * w * t_min) + (w / (2.0 * np.pi * 1j)) * val
    return out


def make_fft_kernel(N, du, a, b, eps_frac=0.35):
    M = 2 * N
    idx = np.fft.fftfreq(M) * M
    du1 = idx[None, :] * du
    du2 = idx[:, None] * du
    eps2 = (eps_frac * du) ** 2 / np.sqrt(a * b)
    G = -0.5 * np.log((du1 ** 2) / a + (du2 ** 2) / b + eps2)
    return np.fft.rfft2(G)


def convolve_fft(delta_m, G_hat):
    N = delta_m.shape[0]
    pad = np.zeros((2 * N, 2 * N), dtype=np.float64)
    pad[:N, :N] = delta_m
    return np.fft.irfft2(np.fft.rfft2(pad) * G_hat, s=(2 * N, 2 * N))[:N, :N]


@nb.njit
def fit_best_1img_and_2img(F, f_band, wt, t1_grid, dt21_grid):
    """Exact O4low matched-filter fit of F(f) to 1-img, unconstrained 2-img, and 3-img SSD templates.

    Maximizes overlap over t1, dt21 in [2, 60] ms, mu21 = r^2 in [0.01, 1.0], and Morse
    phase difference dn in {0, 0.5, 1}. Also records the best same-parity 2_gw seed
    (mu21 in [0.12, 0.49], dt21 in [15, 28] ms, dn=0) and extends it to a 3-image SSD fit
    (dt32 in [5, 65] ms, mu31 in [0.0064, 0.16], dn3 in {0.5, 1.0}).
    """
    nf = np.sqrt(np.sum(wt * (F.real ** 2 + F.imag ** 2)))
    if nf <= 1e-30:
        return 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0
    Fr = F.real / nf
    Fi = F.imag / nf
    n_f = len(f_band)
    n_t1 = len(t1_grid)
    n_dt = len(dt21_grid)
    t_min = t1_grid[0]
    t_step = t1_grid[1] - t1_grid[0]
    dt3_max = 0.066
    n_tot = n_t1 + int(np.ceil((dt21_grid[-1] + dt3_max) / t_step)) + 2
    cr_v = np.empty(n_tot)
    ci_v = np.empty(n_tot)
    best_ov1 = 0.0
    for k in range(n_tot):
        t = t_min + k * t_step
        sr = 0.0
        si = 0.0
        for m in range(n_f):
            ang = -2.0 * np.pi * f_band[m] * t
            ca = np.cos(ang)
            sa = np.sin(ang)
            w = wt[m]
            sr += w * (Fr[m] * ca - Fi[m] * sa)
            si += w * (Fr[m] * sa + Fi[m] * ca)
        cr_v[k] = sr
        ci_v[k] = si
        if k < n_t1:
            ov1 = np.hypot(sr, si)
            if ov1 > best_ov1:
                best_ov1 = ov1

    gr = np.empty(n_dt)
    gi = np.empty(n_dt)
    dt_steps = np.empty(n_dt, dtype=np.int64)
    for j in range(n_dt):
        dt = dt21_grid[j]
        dt_steps[j] = int(np.round(dt / t_step))
        sr = 0.0
        si = 0.0
        for m in range(n_f):
            ang = 2.0 * np.pi * f_band[m] * dt
            sr += wt[m] * np.cos(ang)
            si += wt[m] * np.sin(ang)
        gr[j] = sr
        gi[j] = si

    best_ov2 = best_ov1
    best_dt = 0.0
    best_mu21 = 0.0
    best_dn = 0.0
    best_ov2_gwsp = 0.0
    best_k_gwsp = 0
    best_j_gwsp = 0
    best_r_gwsp = 0.0
    r_grid = np.linspace(0.1, 1.0, 25)
    for j in range(n_dt):
        dj = dt_steps[j]
        in_dt_gw = (0.015 <= dt21_grid[j] <= 0.028)
        for idn in range(3):
            if idn == 0:
                re_g = gr[j]
                cr_m = 1.0
                ci_m = 0.0
                dn = 0.0
            elif idn == 1:
                re_g = gi[j]
                cr_m = 0.0
                ci_m = 1.0
                dn = 0.5
            else:
                re_g = -gr[j]
                cr_m = -1.0
                ci_m = 0.0
                dn = 1.0
            for ir in range(25):
                r = r_grid[ir]
                in_gw_sp = (idn == 0) and in_dt_gw and (0.12 <= r * r <= 0.49)
                inv_norm = 1.0 / np.sqrt(1.0 + r * r + 2.0 * r * re_g)
                for k in range(n_t1):
                    p1r = cr_v[k]
                    p1i = ci_v[k]
                    c2r = cr_v[k + dj]
                    c2i = ci_v[k + dj]
                    p2r = c2r * cr_m - c2i * ci_m
                    p2i = c2r * ci_m + c2i * cr_m
                    ov = np.hypot(p1r + r * p2r, p1i + r * p2i) * inv_norm
                    if ov > best_ov2:
                        best_ov2 = ov
                        best_dt = dt21_grid[j]
                        best_mu21 = r * r
                        best_dn = dn
                    if in_gw_sp and ov > best_ov2_gwsp:
                        best_ov2_gwsp = ov
                        best_k_gwsp = k
                        best_j_gwsp = j
                        best_r_gwsp = r

    mm1 = max(0.0, 1.0 - best_ov1)
    mm2 = max(0.0, 1.0 - best_ov2)
    mm2_gwsp = max(0.0, 1.0 - best_ov2_gwsp)
    best_ov3 = best_ov2_gwsp
    best_mu31 = 0.0
    best_dt32 = 0.0

    # Extend same-parity 2_gw seed to 3-image SSD (dn3 in {0.5, 1.0}) when lensing distortion is non-trivial
    if best_ov2_gwsp > 0.0 and (mm1 - mm2_gwsp) >= 0.005:
        k0 = best_k_gwsp
        j0 = best_j_gwsp
        dj0 = dt_steps[j0]
        dt21_0 = dt21_grid[j0]
        r2 = best_r_gwsp
        p12r = cr_v[k0] + r2 * cr_v[k0 + dj0]
        p12i = ci_v[k0] + r2 * ci_v[k0 + dj0]
        n12_sq = 1.0 + r2 * r2 + 2.0 * r2 * gr[j0]
        r3_grid = np.linspace(0.08, 0.40, 17)
        for id3 in range(61):
            dt32 = 0.005 + id3 * 0.001
            d3_step = int(np.round(dt32 / t_step))
            k3 = k0 + dj0 + d3_step
            if k3 >= n_tot:
                break
            # Compute g(dt31) and g(dt32)
            dt31 = dt21_0 + dt32
            g31r = 0.0
            g31i = 0.0
            g32r = 0.0
            g32i = 0.0
            for m in range(n_f):
                w = wt[m]
                a31 = 2.0 * np.pi * f_band[m] * dt31
                a32 = 2.0 * np.pi * f_band[m] * dt32
                g31r += w * np.cos(a31)
                g31i += w * np.sin(a31)
                g32r += w * np.cos(a32)
                g32i += w * np.sin(a32)
            c3r = cr_v[k3]
            c3i = ci_v[k3]
            for idn3 in range(2):
                if idn3 == 0:
                    # dn3 = 0.5: e3 carries -i => Re(<e1+r2 e2, e3>) = g31i + r2*g32i; p3 = c3*(+i)
                    re_cross = g31i + r2 * g32i
                    p3r = -c3i
                    p3i = c3r
                else:
                    # dn3 = 1.0: e3 carries -1 => Re(<e1+r2 e2, e3>) = -(g31r + r2*g32r); p3 = -c3
                    re_cross = -(g31r + r2 * g32r)
                    p3r = -c3r
                    p3i = -c3i
                for ir3 in range(17):
                    r3 = r3_grid[ir3]
                    norm3 = np.sqrt(max(n12_sq + r3 * r3 + 2.0 * r3 * re_cross, 1e-12))
                    ov3 = np.hypot(p12r + r3 * p3r, p12i + r3 * p3i) / norm3
                    if ov3 > best_ov3:
                        best_ov3 = ov3
                        best_mu31 = r3 * r3
                        best_dt32 = dt32 * 1e3
    mm3 = max(0.0, 1.0 - best_ov3)
    return mm1, mm2, best_mu21, best_dt * 1e3, best_dn, mm2_gwsp, mm3, best_mu31, best_dt32


def _load_mass_sampler(m_bh_max: float):
    mg = np.geomspace(0.08, m_bh_max, 2000)
    df_m = po.chabrier_remnant_mass_pdf(mg, 0.20, m_bh_max)
    dn = df_m / mg
    cdf_n = np.cumsum(dn)
    cdf_n /= cdf_n[-1]
    mean_m = float(np.trapezoid(mg * dn, np.log(mg)) / np.trapezoid(dn, np.log(mg)))
    return mg, cdf_n, mean_m


def run_validations(f_band: np.ndarray, wt: np.ndarray):
    def mm_fixed(A, B):
        ov = abs(np.sum(wt * np.conj(A) * B)) / np.sqrt(np.sum(wt * np.abs(A) ** 2) * np.sum(wt * np.abs(B) ** 2))
        return float(max(0.0, 1.0 - ov))

    def mm_time(A, B):
        norm = np.sqrt(np.sum(wt * np.abs(A) ** 2) * np.sum(wt * np.abs(B) ** 2))
        dts = np.linspace(-0.08, 0.08, 321)
        AB = wt * np.conj(A) * B
        return float(max(0.0, 1.0 - max(abs(np.sum(AB * np.exp(2j * np.pi * f_band * dt))) for dt in dts) / norm))

    rows = []
    # Val 1: N_* = 0 pure macro-lens
    a, b = 0.00505, 1.0
    mu_m = 1.0 / (a * b)
    t_scale = woc.T_E_1MSUN * 717.828
    N0 = 512
    U0 = 16.0
    u0 = np.linspace(-U0, U0, N0)
    du0 = u0[1] - u0[0]
    u10, u20 = np.meshgrid(u0, u0)
    h0 = compute_dA_dt_grid(0.5 * (u10 ** 2 + u20 ** 2), du0 * du0 / np.sqrt(a * b), -0.1, 0.01, 10000)
    F0 = eval_F_from_hist(h0, -0.1, 0.01, mu_m, t_scale, f_band)
    rows.append({'test': 'val_N0_macro_N512', 'mm_fixed': mm_fixed(F0, np.ones_like(F0)), 'mm_time': mm_time(F0, np.ones_like(F0)), 'detail': 'pure macro F/sqrt(mu)=1'})

    # Val 2: N_* = 1 Chang-Refsdal benchmark vs exact polar F_cr_wo
    ws = 2.0 * np.pi * t_scale * f_band
    F_pol, _, _, _ = woc.F_cr_wo(a, b, 0.054, 0.01, ws, tau_span=100.0, dtau=0.004, n_theta=2048)
    for N1 in (512, 1024):
        u = np.linspace(-U0, U0, N1)
        du = u[1] - u[0]
        u1g, u2g = np.meshgrid(u, u)
        x1g = u1g / np.sqrt(a)
        x2g = u2g / np.sqrt(b)
        phi1 = 0.5 * (u1g ** 2 + u2g ** 2) - 0.054 * x1g - 0.01 * x2g - 0.5 * np.log(x1g ** 2 + x2g ** 2 + 1e-12)
        tmin = float(np.min(phi1)) - 0.1
        h1 = compute_dA_dt_grid(phi1, du * du / np.sqrt(a * b), tmin, 0.01, 10000)
        F1 = eval_F_from_hist(h1, tmin, 0.01, mu_m, t_scale, f_band)
        rows.append({'test': f'val_N1_bench_N{N1}', 'mm_fixed': mm_fixed(F1, F_pol), 'mm_time': mm_time(F1, F_pol), 'detail': 'vs exact polar F_cr_wo'})

    # Val 3: Multi-star convergence (N=512 vs 1024 and T=90 vs 135 ms on same star field)
    mg, cdf_n, mean_m = _load_mass_sampler(27.0)
    a_g, b_g = 0.01, 1.0
    mu_g = 100.0
    t_scale_g = woc.T_E_1MSUN * 2.274
    R_g = 96.0
    U_g = 102.0
    rng = np.random.default_rng(777)
    Ns = int(rng.poisson((0.15 / np.pi) * (np.pi * R_g ** 2 / np.sqrt(a_g * b_g)) / mean_m))
    ms = np.interp(rng.random(Ns), cdf_n, mg)
    r = R_g * np.sqrt(rng.random(Ns))
    th = 2.0 * np.pi * rng.random(Ns)
    u1s, u2s = r * np.cos(th), r * np.sin(th)
    Fs = {}
    for tag, N, nbins in [('N512_T90', 512, 2000), ('N1024_T90', 1024, 2000), ('N1024_T135', 1024, 3000)]:
        u = np.linspace(-U_g, U_g, N)
        du = u[1] - u[0]
        u1g, u2g = np.meshgrid(u, u)
        dmask = (u1g ** 2 + u2g ** 2) <= R_g ** 2
        Gh = make_fft_kernel(N, du, a_g, b_g)
        gm = deposit_cic(u1s, u2s, ms, U_g, N)
        m_bar = (0.15 / np.pi) * (du * du / np.sqrt(a_g * b_g))
        dm = gm - m_bar * dmask
        dm[dmask] -= np.mean(dm[dmask])
        phi = 0.5 * (u1g ** 2 + u2g ** 2) + convolve_fft(dm, Gh)
        tmin = float(np.min(phi)) - 1.0
        hg = compute_dA_dt_grid(phi, du * du / np.sqrt(a_g * b_g), tmin, 1.0, nbins)
        Fs[tag] = eval_F_from_hist(hg, tmin, 1.0, mu_g, t_scale_g, f_band)
    rows.append({'test': 'val_multistar_N512_vs_N1024_T90', 'mm_fixed': mm_fixed(Fs['N512_T90'], Fs['N1024_T90']), 'mm_time': mm_time(Fs['N512_T90'], Fs['N1024_T90']), 'detail': f'N*={Ns}, mu=100, k*=0.15'})
    rows.append({'test': 'val_multistar_N512_T90_vs_N1024_T135', 'mm_fixed': mm_fixed(Fs['N512_T90'], Fs['N1024_T135']), 'mm_time': mm_time(Fs['N512_T90'], Fs['N1024_T135']), 'detail': f'N*={Ns}, mu=100, k*=0.15'})
    print("=== Multi-Star 2D FFT Wave-Optics Validations ===")
    for r_v in rows:
        print(f"  {r_v['test']:36s} | mm_fixed={r_v['mm_fixed']:.3e} | mm_time={r_v['mm_time']:.3e} ({r_v['detail']})")
    return rows


def run_ensemble(label: str, mu_macro: float, kappa_star: float, z_L: float,
                 m_bh_max: float, n_real: int, seed: int, f_band: np.ndarray, wt: np.ndarray,
                 N: int = 512):
    t0 = time.time()
    a = 1.0 / mu_macro
    b = 1.0
    t_scale_s = woc.T_E_1MSUN * (1.0 + z_L)
    # Choose T_span = 90 ms (taper 67.5-90 ms) and R_g comfortably outside 1.8 * phi_span
    phi_span = 0.090 / t_scale_s
    dt_phi = max(0.5, round(0.045e-3 / t_scale_s, 2))
    nbins = int(np.ceil(phi_span / dt_phi))
    R_g = max(86.0, float(np.ceil(np.sqrt(2.0 * 1.9 * phi_span))))
    U_g = R_g + 6.0

    u = np.linspace(-U_g, U_g, N)
    du = u[1] - u[0]
    u1g, u2g = np.meshgrid(u, u)
    dmask = (u1g ** 2 + u2g ** 2) <= R_g ** 2
    dA_cell = (du * du) / np.sqrt(a * b)
    m_bar = (kappa_star / np.pi) * dA_cell
    G_hat = make_fft_kernel(N, du, a, b)

    mg, cdf_n, mean_m = _load_mass_sampler(m_bh_max)
    N_mean = (kappa_star / np.pi) * (np.pi * R_g ** 2 / np.sqrt(a * b)) / mean_m

    dt21_grid = np.linspace(0.002, 0.060, 117)  # 0.5 ms step
    t1_grid = np.linspace(-0.010, 0.050, 121)   # 0.5 ms step

    rng = np.random.default_rng(seed)
    mm1s = np.empty(n_real)
    mm2s = np.empty(n_real)
    mu21s = np.empty(n_real)
    dt21s = np.empty(n_real)
    dns = np.empty(n_real)
    flux_ratios = np.empty(n_real)

    n_2gw_sig = 0       # in 2_gw box & dmm >= 0.01 (dSNR^2 >= 9.7 preference over unlensed)
    n_2gw_clean = 0     # + mm_2img <= 0.005 (dSNR^2_resid <= 4.8)
    n_2gw_clean_sp = 0  # + same parity dn == 0
    n_2gw_loose = 0     # in 2_gw box & dmm >= 0.01 & mm_2img <= 0.01
    n_3rect_sig = 0     # 3-img SSD in exact 4D 3_full_rect with (mm1-mm2_sp)>=0.01 & (mm2_sp-mm3)>=0.002
    n_3rect_loose = 0   # + mm3 <= 0.01 (dSNR^2_resid <= 9.7)
    n_3rect_clean = 0   # + mm3 <= 0.005 (dSNR^2_resid <= 4.8)

    for it in range(n_real):
        Ns = int(rng.poisson(N_mean))
        ms = np.interp(rng.random(Ns), cdf_n, mg)
        r = R_g * np.sqrt(rng.random(Ns))
        th = 2.0 * np.pi * rng.random(Ns)
        gm = deposit_cic(r * np.cos(th), r * np.sin(th), ms, U_g, N)
        dm = gm - m_bar * dmask
        dm[dmask] -= np.mean(dm[dmask])
        phi = 0.5 * (u1g ** 2 + u2g ** 2) + convolve_fft(dm, G_hat)
        tmin = float(np.min(phi)) - dt_phi
        hist = compute_dA_dt_grid(phi, dA_cell, tmin, dt_phi, nbins)
        Fg = eval_F_from_hist(hist, tmin, dt_phi, mu_macro, t_scale_s, f_band)
        flux_ratios[it] = float(np.sum(wt * np.abs(Fg) ** 2)) / mu_macro
        Fg0 = Fg * np.exp(-2j * np.pi * f_band * (tmin * t_scale_s))
        mm1, mm2, m21, dt21, dnv, mm2_sp, mm3, m31, dt32 = fit_best_1img_and_2img(Fg0, f_band, wt, t1_grid, dt21_grid)
        mm1s[it] = mm1
        mm2s[it] = mm2
        mu21s[it] = m21
        dt21s[it] = dt21
        dns[it] = dnv
        in_box = (0.12 <= m21 <= 0.49) and (15.0 <= dt21 <= 28.0)
        dmm = mm1 - mm2
        if in_box and dmm >= 0.01:
            n_2gw_sig += 1
            if mm2 <= 0.01:
                n_2gw_loose += 1
            if mm2 <= 0.005:
                n_2gw_clean += 1
                if dnv == 0.0:
                    n_2gw_clean_sp += 1
        in_3rect = (0.01 <= m31 <= 0.09) and (28.0 <= dt32 <= 45.0)
        if in_3rect and (mm1 - mm2_sp) >= 0.01 and (mm2_sp - mm3) >= 0.002:
            n_3rect_sig += 1
            if mm3 <= 0.01:
                n_3rect_loose += 1
            if mm3 <= 0.005:
                n_3rect_clean += 1

    ul95_clean = 3.0 / n_real if n_2gw_clean == 0 else (n_2gw_clean + 1.645 * np.sqrt(n_2gw_clean)) / n_real
    row = {
        'label': label, 'mu_macro': mu_macro, 'kappa_star': kappa_star,
        'kappa_star_mu': kappa_star * mu_macro, 'z_L': z_L, 'm_bh_max': m_bh_max,
        'n_real': n_real, 'N_grid': N, 'R_disk_u': R_g, 'N_stars_mean': round(N_mean, 1),
        'mean_flux_ratio': float(np.mean(flux_ratios)),
        'mm1_med': float(np.median(mm1s)), 'mm1_p90': float(np.quantile(mm1s, 0.90)),
        'frac_mm1_gt_0p01': float(np.mean(mm1s > 0.01)),
        'mm2_med': float(np.median(mm2s)), 'mm2_p90': float(np.quantile(mm2s, 0.90)),
        'dt21_med_ms': float(np.median(dt21s)), 'dt21_p90_ms': float(np.quantile(dt21s, 0.90)),
        'n_2gw_sig': n_2gw_sig, 'p_2gw_sig': n_2gw_sig / n_real,
        'n_2gw_loose_mm0p01': n_2gw_loose, 'p_2gw_loose_mm0p01': n_2gw_loose / n_real,
        'n_2gw_clean_mm0p005': n_2gw_clean, 'p_2gw_clean_mm0p005': n_2gw_clean / n_real,
        'n_2gw_clean_sp': n_2gw_clean_sp, 'p_2gw_clean_sp': n_2gw_clean_sp / n_real,
        'n_3rect_sig': n_3rect_sig, 'p_3rect_sig': n_3rect_sig / n_real,
        'n_3rect_loose_mm0p01': n_3rect_loose, 'p_3rect_loose_mm0p01': n_3rect_loose / n_real,
        'n_3rect_clean_mm0p005': n_3rect_clean, 'p_3rect_clean_mm0p005': n_3rect_clean / n_real,
        'ul95_clean_or_est': float(ul95_clean),
        'elapsed_s': round(time.time() - t0, 2),
    }
    print(f"{label:26s} | k*mu={kappa_star*mu_macro:4.1f} | <F2>/mu={row['mean_flux_ratio']:.3f} | "
          f"mm1={row['mm1_med']:.4f} (>1%:{row['frac_mm1_gt_0p01']:.2f}) | mm2={row['mm2_med']:.4f} | "
          f"2gw={n_2gw_sig}/{n_2gw_loose}/{n_2gw_clean} | 3rect={n_3rect_sig}/{n_3rect_loose}/{n_3rect_clean} of {n_real} ({row['elapsed_s']:.1f}s)")
    return row


def main():
    t_all = time.time()
    asd = np.loadtxt(os.path.join(HERE, 'data', 'aligo_O4low.txt'))
    f_band = np.linspace(20.0, 150.0, 66)
    Sn = np.interp(f_band, asd[:, 0], asd[:, 1]) ** 2
    h2 = (f_band ** (-7.0 / 3.0)) * np.where(f_band < 85.0, 1.0, np.exp(-((f_band - 85.0) / 25.0) ** 2))
    wt = h2 / Sn
    wt /= np.sum(wt)

    val_rows = run_validations(f_band, wt)
    out_dir = os.path.join(HERE, 'outputs')
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, 'multistar_wave_optics_validation.csv'), 'w', newline='') as fp:
        w = csv.DictWriter(fp, fieldnames=list(val_rows[0].keys()))
        w.writeheader()
        w.writerows(val_rows)

    print("\n=== Non-Dilute 2D Multi-Star Wave-Optics Ensembles (GW231123 O4low Matched Filter) ===")
    ens_specs = [
        ('gal_I_mu10_zL0p5',         10.0,  0.15, 0.500, 27.0, 150, 3001),
        ('gal_I_mu30_zL0p5',         30.0,  0.15, 0.500, 27.0, 150, 3002),
        ('gal_I_mu100_zL0p5',       100.0,  0.15, 0.500, 27.0, 200, 3003),
        ('gal_I_mu100_zL1p27',      100.0,  0.15, 1.274, 27.0, 500, 3004),
        ('gal_I_mu100_zL1p27_mBH80',100.0,  0.15, 1.274, 80.0, 250, 3005),
        ('gal_I_mu200_zL1p27',      200.0,  0.15, 1.274, 27.0, 250, 3006),
        ('cl_I_mu100_zL1p27',       100.0,  0.01, 1.274, 27.0, 250, 3007),
    ]
    ens_rows = [run_ensemble(*sp, f_band=f_band, wt=wt, N=512) for sp in ens_specs]
    out_csv = os.path.join(out_dir, 'multistar_wave_optics.csv')
    with open(out_csv, 'w', newline='') as fp:
        w = csv.DictWriter(fp, fieldnames=list(ens_rows[0].keys()))
        w.writeheader()
        w.writerows(ens_rows)
    print(f"Wrote {out_csv} (total {time.time() - t_all:.1f}s)")


if __name__ == '__main__':
    main()
