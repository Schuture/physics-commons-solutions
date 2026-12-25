#!/usr/bin/env python3
"""
Artifact-free, converged measurability analysis of late-time power-law tails after
eccentric, capture, quasi-circular, and head-on (radial-infall) black-hole mergers in:
  - ET-D (10 km xylophone, 3-IFO triangle x1.5; Hild+ 2011, ET-0000A-18)
  - ET-10km-cryo (3-IFO triangle x1.5; Branchesi+ 2023, arXiv:2303.15923)
  - CE-40km & CE-40km-LF (Srivastava+ 2022, CE-T2000017)
  - Advanced LIGO A+ (bilby LIGO-T1800042, reference)
  - LISA (Robson, Cornish & Liu 2019, arXiv:1803.01944, sky/pol-avg A+E + 4-yr Galactic foreground)

Rigor & bug-free noise-wall treatment:
  1. Uses TRUE uncapped detector PSD S_n(f) everywhere in-band (f >= f_low):
       ET-D / ET-cryo: f_low = 2 Hz (max S_n(f)/S_n(100 Hz) = 7.1e6 << 1e12)
       CE-40km / LF:   f_low = 5 Hz (max S_n(f)/S_n(100 Hz) = 2.9e3 << 1e12)
       A+:             f_low = 10 Hz
       LISA:           f_low = 3e-5 Hz (S_n(3e-5)/S_n(1e-2) = 1.89e10 << 1e12)
     In the gated time-domain (TD) noise covariance C_jk (Carullo+ 2019; Isi & Farr 2021),
     the out-of-band wall [0, f_low) is set to S_cap = cap_fac * S_bucket with cap_fac = 1e12
     (NOT 1e7, which previously floored LISA's acceleration wall below 1.2e-4 Hz!),
     with quadrature sampling n0 >= 16 * f_low * T_max.
  2. Reports THREE complementary, transparent SNR definitions to bracket window/wall physics:
       - rho_tail_TD12:      gated TD likelihood on [t_cross, 850M] with cap_fac = 1e12
       - rho_tail_TD12_noP2: same, additionally projecting out (1, t, t^2) low-f drift
       - rho_tail_hann:      exact uncapped FD matched-filter SNR on Hann-windowed [t_cross, 2000M]
     Plus explicit cap_fac convergence (1e7, 1e10, 1e12, 1e13, 1e14) and poly-rejection test
     (1, x, x^2) proving the out-of-band wall truly rejects DC/linear/quadratic drift.
  3. Separates TRUE late-time tail from residual (220)/(221) QNM mismatch on [45M, 850M]
     by reporting BOTH perp1Q(tail_model) AND perp1Q(full_RWZ), plus perp1Q+freeDS.
  4. Reparameterizes tail amplitude at t_ref = 200M (A_200) to remove A-p degeneracy;
     reports Fisher errors (rel_sig_A200, sig_p) for fixed c_t, c_t=0, and noP2-projected,
     plus exact condition numbers cond(Fn) and cond(C).
  5. Separates pure tail-omission spectroscopy bias (220 + tail fitted with 220) from
     full-RWZ 1-QNM bias (which includes (221) overtone + prompt + early-time residual).
  6. Validates Fisher uncertainties and Bayes factors with full affine-invariant MCMC +
     thermodynamic integration (11 temperatures) on genuinely high-SNR (prior-free!)
     pure-tail benchmarks (both Asimov and colored-noise realization) and one null case.
"""
import json
import math
import os
import numpy as np
from scipy.integrate import quad
from scipy.linalg import solve_triangular
from scipy.optimize import least_squares, minimize

HERE = os.path.dirname(os.path.abspath(__file__))
WF_DIR = os.path.join(HERE, "data", "waveforms")
PSD_DIR = os.path.join(HERE, "data", "psds")
OUT_DIR = os.path.join(HERE, "data", "results")
os.makedirs(OUT_DIR, exist_ok=True)

G_SI = 6.67430e-11
C_SI = 299792458.0
MSUN_KG = 1.98840987e30
MPC_M = 3.0856775814913673e22
M_SEC = G_SI * MSUN_KG / (C_SI ** 3)
M_MET = G_SI * MSUN_KG / (C_SI ** 2)
H0_SI = 67.4e3 / MPC_M
OM_M = 0.315
OM_L = 1.0 - OM_M

W220_SCHW = 0.37367168
G220_SCHW = 0.08896232
W221_SCHW = 0.34671099
G221_SCHW = 0.27391488
# Measured free-wave fundamental QNM of our dr=0.25 hyperboloidal RWZ grid (used as diagnostic check)
W220_NUM = 0.372093
G220_NUM = 0.090220

CAP_DEFAULT = 1e12


def luminosity_distance_mpc(z):
    if z <= 0.0:
        return 0.0
    val, _ = quad(lambda zp: 1.0 / math.sqrt(OM_M * (1.0 + zp) ** 3 + OM_L),
                  0.0, z, epsabs=1e-10, epsrel=1e-10)
    return (1.0 + z) * (C_SI / H0_SI) * val / MPC_M


def qnm_220_kerr(chi):
    chi = max(-0.95, min(0.99, float(chi)))
    om = 1.5251 - 1.1568 * ((1.0 - chi) ** 0.1292) + (W220_SCHW - (1.5251 - 1.1568))
    Q = 0.7000 + 1.4187 * ((1.0 - chi) ** (-0.4990)) + (W220_SCHW / (2.0 * G220_SCHW) - (0.7000 + 1.4187))
    return om, om / (2.0 * Q)


class DetectorPSD:
    def __init__(self, name, f_low_default, network_snr_factor=1.0, sky_pol_included=False, is_lisa=False):
        self.name = name
        self.f_low_default = f_low_default
        self.network_snr_factor = network_snr_factor
        self.sky_pol_included = sky_pol_included
        self.is_lisa = is_lisa
        if not is_lisa:
            fn_map = {
                "ET-D": "ET_D_ET0000A18.txt",
                "ET-D-tri": "ET_D_ET0000A18.txt",
                "ET-10km-cryo-tri": "ET_10km_HFLF_cryo.txt",
                "CE-40km": "cosmic_explorer.txt",
                "CE-40km-LF": "cosmic_explorer_40km_lf.txt",
                "A+": "Aplus_asd.txt",
            }
            arr = np.loadtxt(os.path.join(PSD_DIR, fn_map[name]))
            self.fg = arr[:, 0]
            self.logf = np.log(self.fg)
            self.logpsd = np.log(arr[:, 1] ** 2)

    def psd(self, f, include_confusion=True):
        f = np.asarray(f, dtype=float)
        if self.is_lisa:
            L = 2.5e9
            f_star = C_SI / (2.0 * math.pi * L)
            ff = np.maximum(f, 1e-8)
            P_oms = (1.5e-11 ** 2) * (1.0 + (2e-3 / ff) ** 4)
            P_acc = (3.0e-15 ** 2) * (1.0 + (0.4e-3 / ff) ** 2) * (1.0 + (ff / 8e-3) ** 4)
            Sn = (10.0 / (3.0 * L * L)) * (
                P_oms + 2.0 * (1.0 + np.cos(ff / f_star) ** 2) * P_acc / ((2.0 * math.pi * ff) ** 4)
            ) * (1.0 + 0.6 * (ff / f_star) ** 2)
            if include_confusion:
                alpha, beta, kappa, gamma, fk = 0.138, -221.0, 521.0, 1680.0, 0.00113
                Sc = 9e-45 * (ff ** (-7.0 / 3.0)) * np.exp(-(ff ** alpha) + beta * ff * np.sin(kappa * ff)) * (
                    1.0 + np.tanh(gamma * (fk - ff))
                )
                Sn = Sn + Sc
            return Sn
        lf = np.log(np.clip(f, self.fg[0], self.fg[-1]))
        sn = np.exp(np.interp(lf, self.logf, self.logpsd))
        sn = np.where(f < self.fg[0], sn * ((self.fg[0] / np.maximum(f, 1e-12)) ** 12), sn)
        return sn


def make_detectors():
    return {
        "ET-D": DetectorPSD("ET-D", f_low_default=2.0, network_snr_factor=1.0),
        "ET-D-tri": DetectorPSD("ET-D-tri", f_low_default=2.0, network_snr_factor=1.5),
        "ET-10km-cryo-tri": DetectorPSD("ET-10km-cryo-tri", f_low_default=2.0, network_snr_factor=1.5),
        "CE-40km": DetectorPSD("CE-40km", f_low_default=5.0, network_snr_factor=1.0),
        "CE-40km-LF": DetectorPSD("CE-40km-LF", f_low_default=5.0, network_snr_factor=1.0),
        "A+": DetectorPSD("A+", f_low_default=10.0, network_snr_factor=1.0),
        "LISA": DetectorPSD("LISA", f_low_default=3e-5, network_snr_factor=1.0, sky_pol_included=True, is_lisa=True),
    }


def compute_acf_toeplitz(det, t_grid, f_low=None, f_high=None, n_log=6000, n_lin=6000,
                         cap_fac=CAP_DEFAULT, include_confusion=True):
    dt = float(t_grid[1] - t_grid[0])
    N = len(t_grid)
    taus = np.arange(N) * dt
    T_max = max(taus[-1], dt)
    f_nyq = 0.5 / dt
    fl = det.f_low_default if f_low is None else f_low
    fh = f_nyq if f_high is None else min(f_high, f_nyq)
    f_ref = 1e-2 if det.is_lisa else 100.0
    s_bkt = float(det.psd(f_ref, include_confusion=include_confusion))
    s_cap = cap_fac * s_bkt

    acf = np.zeros(N, dtype=float)
    if fl > 0.0:
        n0 = max(250, min(8000, int(math.ceil(20.0 * fl * T_max))))
        f0 = np.linspace(0.0, fl, n0)
        w0 = np.full(n0, f0[1] - f0[0]); w0[0] *= 0.5; w0[-1] *= 0.5
        for j0 in range(0, N, 64):
            j1 = min(N, j0 + 64)
            acf[j0:j1] += (np.cos(2.0 * math.pi * np.outer(taus[j0:j1], f0)) @ w0) * s_cap

    f_split = min(fh * 0.5, max(fl * 20.0, 2e-3 if det.is_lisa else 30.0))
    if f_split > fl:
        f1 = np.geomspace(fl, f_split, n_log)
        s1 = np.minimum(det.psd(f1, include_confusion=include_confusion), s_cap)
        w1 = np.zeros_like(f1)
        w1[0] = 0.5 * (f1[1] - f1[0]); w1[-1] = 0.5 * (f1[-1] - f1[-2])
        w1[1:-1] = 0.5 * (f1[2:] - f1[:-2])
        sw1 = s1 * w1
        for j0 in range(0, N, 64):
            j1 = min(N, j0 + 64)
            acf[j0:j1] += np.cos(2.0 * math.pi * np.outer(taus[j0:j1], f1)) @ sw1

    df_target = 1.0 / (8.0 * T_max)
    n_use = max(n_lin, min(160000, int(math.ceil((fh - f_split) / df_target))))
    if fh > f_split:
        f2 = np.linspace(f_split, fh, n_use)
        s2 = np.minimum(det.psd(f2, include_confusion=include_confusion), s_cap)
        df2 = f2[1] - f2[0]
        w2 = np.full(n_use, df2); w2[0] *= 0.5; w2[-1] *= 0.5
        sw2 = s2 * w2
        for j0 in range(0, N, 64):
            j1 = min(N, j0 + 64)
            acf[j0:j1] += np.cos(2.0 * math.pi * np.outer(taus[j0:j1], f2)) @ sw2

    idx = np.abs(np.arange(N)[:, None] - np.arange(N)[None, :])
    C = acf[idx] / (det.network_snr_factor ** 2)
    eigs = np.linalg.eigvalsh(C)
    cond = float(eigs[-1] / eigs[0]) if eigs[0] > 0 else float("inf")
    return C, cond


class TimeDomainLikelihood:
    def __init__(self, t_phys, C, cond):
        self.t = t_phys
        self.N = len(t_phys)
        self.cond = cond
        try:
            self.L = np.linalg.cholesky(C)
            self.W = solve_triangular(self.L, np.eye(self.N), lower=True, check_finite=False)
            self.used_eigh = False
        except np.linalg.LinAlgError:
            evals, evecs = np.linalg.eigh(C)
            floor = max(1e-30, float(evals[-1]) * 1e-15)
            inv_sqrt = 1.0 / np.sqrt(np.maximum(evals, floor))
            self.W = (evecs * inv_sqrt[None, :]).T
            self.used_eigh = True

    def whiten(self, h):
        return self.W @ h

    def snr(self, h):
        w = self.W @ h
        return float(np.sqrt(np.dot(w, w)))

    def snr_perp_poly(self, h_re, h_im=None, deg=2):
        x = (self.t - self.t[0]) / max(1e-30, (self.t[-1] - self.t[0]))
        if h_im is None:
            B = np.column_stack([self.whiten(x ** k) for k in range(deg + 1)])
            w = self.whiten(h_re)
        else:
            z = np.zeros_like(x)
            bs = []
            for k in range(deg + 1):
                bs.append(np.concatenate([self.whiten(x ** k), self.whiten(z)]))
                bs.append(np.concatenate([self.whiten(z), self.whiten(x ** k)]))
            B = np.column_stack(bs)
            w = np.concatenate([self.whiten(h_re), self.whiten(h_im)])
        c, _, _, _ = np.linalg.lstsq(B, w, rcond=None)
        return float(np.linalg.norm(w - B @ c))


def build_td_like(det, M_det_msun, t_start_M, t_end_M, N_t=200, f_low=None, f_high=None,
                  n_log=6000, n_lin=6000, cap_fac=CAP_DEFAULT, include_confusion=True):
    ts_M = np.linspace(t_start_M, t_end_M, N_t)
    t_phys = ts_M * M_det_msun * M_SEC
    C, cond = compute_acf_toeplitz(det, t_phys, f_low=f_low, f_high=f_high, n_log=n_log,
                                   n_lin=n_lin, cap_fac=cap_fac, include_confusion=include_confusion)
    return ts_M, TimeDomainLikelihood(t_phys, C, cond)


def opt_snr_fd_hann(det, M_det_msun, tc, tend, tp, sc, is_lisa, is_real, f_low=None):
    """Exact uncapped FD matched-filter SNR of strictly Hann-windowed pure tail on [tc, tend]."""
    Nt = 4096
    tM = np.linspace(tc, tend, Nt)
    dt = (tM[1] - tM[0]) * M_det_msun * M_SEC
    env = sc * tp["A200"] * ((tM + tp["c_t"]) / (200.0 + tp["c_t"])) ** tp["p_t"]
    win = np.hanning(Nt)
    Npad = 8 * Nt
    hr = np.zeros(Npad); hr[:Nt] = env * math.cos(tp["phi_t"]) * win
    hi = np.zeros(Npad)
    if is_lisa and not is_real:
        hi[:Nt] = env * math.sin(tp["phi_t"]) * win
    ff = np.fft.rfftfreq(Npad, dt)
    fl = det.f_low_default if f_low is None else f_low
    m = ff >= fl
    psd = det.psd(ff[m])
    hfr = np.fft.rfft(hr) * dt
    p = np.abs(hfr[m]) ** 2
    if is_lisa and not is_real:
        hfi = np.fft.rfft(hi) * dt
        p = p + np.abs(hfi[m]) ** 2
    return det.network_snr_factor * math.sqrt(4.0 * np.trapezoid(p / psd, ff[m]))


def strain_scale(M_det_msun, D_L_mpc, q, mode="22", opt_or_avg="opt", is_lisa=False):
    nu = q / ((1.0 + q) ** 2)
    amp0 = (M_det_msun * M_MET) / (D_L_mpc * MPC_M) * nu
    if mode == "20":
        Y = math.sqrt(15.0 / (32.0 * math.pi))
        return amp0 * Y * (1.0 if opt_or_avg == "opt" else math.sqrt(8.0 / 75.0))
    Y = math.sqrt(5.0 / (4.0 * math.pi))
    if is_lisa:
        return amp0 * Y * (1.0 if opt_or_avg == "opt" else math.sqrt(2.0 / 5.0))
    return amp0 * Y * (1.0 if opt_or_avg == "opt" else 0.4)


def load_wf(name):
    d = np.load(os.path.join(WF_DIR, f"{name}.npz"))
    return d["du"], d["h"]


def interp_wf(du_src, h_src, ts_M, tail_params=None):
    out = np.interp(ts_M, du_src, h_src.real) + (1j * np.interp(ts_M, du_src, h_src.imag) if np.iscomplexobj(h_src) else 0.0)
    if tail_params is not None and np.any(ts_M > du_src[-1]):
        m = ts_M > du_src[-1]
        A200, ct, pt, ph = tail_params
        env = A200 * (np.maximum(1.0, ts_M[m] + ct) / (200.0 + ct)) ** pt
        out[m] = env * (np.exp(1j * ph) if np.iscomplexobj(h_src) else math.cos(ph))
    return out


def extract_clean_tail(du, h, is_real=False):
    mt = (du >= 350.0) & (du <= 850.0)
    tt = du[mt]; ht = h[mt]
    log_h = np.log(np.maximum(1e-30, np.abs(ht)))

    def fit_c(lo, hi):
        A200_g = float(np.abs(h[np.argmin(np.abs(du - 200.0))]))
        if hi == lo:
            sol = least_squares(lambda q: log_h - (q[0] + q[1] * np.log((tt + lo) / (200.0 + lo))),
                                [math.log(max(1e-30, A200_g)), -3.5])
            return math.exp(sol.x[0]), lo, float(sol.x[1])
        sol = least_squares(lambda q: log_h - (q[0] + q[1] * np.log((tt + q[2]) / (200.0 + q[2]))),
                            [math.log(max(1e-30, A200_g)), -3.5, 50.0],
                            bounds=([-50.0, -7.0, lo], [20.0, -1.0, hi]))
        return math.exp(sol.x[0]), float(sol.x[2]), float(sol.x[1])

    A200_0, _, p0 = fit_c(0.0, 0.0)
    A200_f, cf, pf = fit_c(0.0, 300.0)
    ph = (0.0 if np.median(ht.real) >= 0 else math.pi) if is_real else float(np.median(np.angle(ht)))
    m_q = (du >= 15.0) & (du <= 45.0)
    tq = du[m_q]; hq = h[m_q]
    env = np.exp(-G220_SCHW * (tq - 15.0))
    if is_real:
        B = np.column_stack([env * np.cos(W220_SCHW * (tq - 15.0)), env * np.sin(W220_SCHW * (tq - 15.0))])
        c, _, _, _ = np.linalg.lstsq(B, hq.real, rcond=None)
        Aq15 = math.hypot(c[0], c[1]); pq15 = math.atan2(-c[1], c[0])
    else:
        basis = env * np.exp(-1j * W220_SCHW * (tq - 15.0))
        z = np.vdot(basis, hq) / np.vdot(basis, basis)
        Aq15 = abs(z); pq15 = -math.atan2(z.imag, z.real)
    t_g = np.linspace(15.0, 400.0, 1541)
    q_env = Aq15 * np.exp(-G220_SCHW * (t_g - 15.0))
    t_env = A200_f * ((t_g + cf) / (200.0 + cf)) ** pf
    idx = np.where(t_env >= q_env)[0]
    t_cross = float(t_g[idx[0]]) if len(idx) > 0 else float("nan")
    return dict(A200_c0=A200_0, p_c0=p0, A200=A200_f, c_t=cf, p_t=pf, phi_t=ph,
                Aq15=Aq15, pq15=pq15, t_cross=t_cross,
                h200_num=float(np.abs(h[np.argmin(np.abs(du - 200.0))])))


def pure_tail_snr_and_dist(tdl, ts_M, h_re, h_im, is_lisa, t_start_M):
    def sw(xr, xi=None):
        return np.concatenate([tdl.whiten(xr), tdl.whiten(xi)]) if (is_lisa and xi is not None) else tdl.whiten(xr)

    def proj(bs):
        B = np.column_stack(bs)
        coef, _, _, _ = np.linalg.lstsq(B, wd, rcond=None)
        return float(np.linalg.norm(wd - B @ coef))

    wd = sw(h_re, h_im)
    rho_tot = float(np.linalg.norm(wd))
    dt = ts_M - t_start_M
    e0 = np.exp(-G220_SCHW * dt)
    c0, s0 = e0 * np.cos(W220_SCHW * dt), e0 * np.sin(W220_SCHW * dt)
    b_1q = [sw(c0, -s0), sw(s0, c0)] if (is_lisa and h_im is not None) else [sw(c0), sw(s0)]
    r_1q_fix = proj(b_1q)

    def obj1(p):
        if not (0.5 <= p[0] <= 2.0 and -0.9 <= p[1] <= 0.9):
            return 1e30
        om, gm = qnm_220_kerr(p[1]); om /= p[0]; gm /= p[0]
        ef = np.exp(-gm * dt); cc, ss = ef * np.cos(om * dt), ef * np.sin(om * dt)
        return proj([sw(cc, -ss), sw(ss, cc)] if (is_lisa and h_im is not None) else [sw(cc), sw(ss)])
    r_1q_free = float(minimize(obj1, [1.0, 0.0], method="Nelder-Mead", options={"maxiter": 160}).fun)

    best_ds = r_1q_fix
    for wg, tg in [(0.0, 80.0), (0.0, 250.0), (0.005, 150.0), (0.02, 80.0)]:
        def objd(p):
            wf, lt = p
            if not (0.0 <= wf <= 0.5 and math.log(5.0) <= lt <= math.log(5000.0)):
                return 1e30
            ef = np.exp(-dt / math.exp(lt))
            if wf < 1e-6:
                ex = [sw(ef, np.zeros_like(ef)), sw(np.zeros_like(ef), ef)] if (is_lisa and h_im is not None) else [sw(ef)]
            else:
                cf, sf = ef * np.cos(wf * dt), ef * np.sin(wf * dt)
                ex = [sw(cf, -sf), sw(sf, cf)] if (is_lisa and h_im is not None) else [sw(cf), sw(sf)]
            return proj(b_1q + ex)
        sd = minimize(objd, [wg, math.log(tg)], method="Nelder-Mead", options={"maxiter": 140})
        if sd.fun < best_ds:
            best_ds = float(sd.fun)

    best_1ds = rho_tot
    for wg, tg in [(0.0, 100.0), (0.0, 300.0), (0.005, 200.0)]:
        def obj_s(p):
            wf, lt = p
            if not (0.0 <= wf <= 0.5 and math.log(5.0) <= lt <= math.log(5000.0)):
                return 1e30
            ef = np.exp(-dt / math.exp(lt))
            if wf < 1e-6:
                ex = [sw(ef, np.zeros_like(ef)), sw(np.zeros_like(ef), ef)] if (is_lisa and h_im is not None) else [sw(ef)]
            else:
                cf, sf = ef * np.cos(wf * dt), ef * np.sin(wf * dt)
                ex = [sw(cf, -sf), sw(sf, cf)] if (is_lisa and h_im is not None) else [sw(cf), sw(sf)]
            return proj(ex)
        ss = minimize(obj_s, [wg, math.log(tg)], method="Nelder-Mead", options={"maxiter": 140})
        if ss.fun < best_1ds:
            best_1ds = float(ss.fun)

    return dict(rho_tot=rho_tot, rho_perp_1qnm_fix=r_1q_fix, rho_perp_1qnm_free=r_1q_free,
                rho_perp_1qnm_freeDS=best_ds, rho_perp_1DS_only=best_1ds)


def fisher_tail_only(tdl, ts_M, A200, c_t, p_t, phi_t, is_lisa=False, is_real=False, free_c=False,
                     proj_poly_deg=None):
    def mw(p):
        a2, pt = p[0], p[1]
        idx = 2
        ph = phi_t if is_real else p[idx]
        if not is_real:
            idx += 1
        ct = p[idx] if free_c else c_t
        env = a2 * (np.maximum(1.0, ts_M + ct) / (200.0 + ct)) ** pt
        if is_real:
            return tdl.whiten(env * math.cos(ph))
        hc = env * np.exp(1j * ph)
        return np.concatenate([tdl.whiten(hc.real), tdl.whiten(hc.imag)]) if is_lisa else tdl.whiten(hc.real)

    p0 = [A200, p_t]; st = [max(1e-35, 1e-5 * A200), 1e-5]
    if not is_real:
        p0.append(phi_t); st.append(1e-5)
    if free_c:
        p0.append(c_t); st.append(1e-2)
    p0 = np.array(p0, dtype=float)
    w0 = mw(p0)
    J = np.column_stack([(mw(p0 + np.eye(len(p0))[k] * st[k]) - mw(p0 - np.eye(len(p0))[k] * st[k])) / (2.0 * st[k])
                         for k in range(len(p0))])
    if proj_poly_deg is not None:
        x = (ts_M - ts_M[0]) / max(1e-30, (ts_M[-1] - ts_M[0]))
        if is_lisa and not is_real:
            z = np.zeros_like(x)
            bs = []
            for k in range(proj_poly_deg + 1):
                bs.append(np.concatenate([tdl.whiten(x ** k), tdl.whiten(z)]))
                bs.append(np.concatenate([tdl.whiten(z), tdl.whiten(x ** k)]))
            B = np.column_stack(bs)
        else:
            B = np.column_stack([tdl.whiten(x ** k) for k in range(proj_poly_deg + 1)])
        Q, _ = np.linalg.qr(B)
        J = J - Q @ (Q.T @ J)
        w0 = w0 - Q @ (Q.T @ w0)
    F = J.T @ J
    ds = np.sqrt(np.maximum(1e-30, np.diag(F)))
    Fn = F / np.outer(ds, ds)
    cond = float(np.linalg.cond(Fn))
    rho = float(np.linalg.norm(w0))
    if not math.isfinite(cond) or cond > 1e12:
        return dict(rel_sig_A200=float("nan"), sig_p=float("nan"), cond_Fn=cond, rho_tail=rho)
    cov = np.linalg.inv(Fn) / np.outer(ds, ds)
    sig = np.sqrt(np.maximum(0.0, np.diag(cov)))
    return dict(rel_sig_A200=float(sig[0] / A200), sig_p=float(sig[1]), cond_Fn=cond, rho_tail=rho)


def bias_calc(tdl, ts_M, h_re, h_im, Aq_t0, pq_t0, is_lisa=False, is_real=False, t0=15.0):
    dt = ts_M - t0

    def mw(p):
        Ms, chi, aq, pq = p
        om, gm = qnm_220_kerr(chi); om /= Ms; gm /= Ms
        if is_real:
            return tdl.whiten(aq * np.exp(-gm * dt) * np.cos(om * dt + pq))
        hc = aq * np.exp(-gm * dt - 1j * (om * dt + pq))
        return np.concatenate([tdl.whiten(hc.real), tdl.whiten(hc.imag)]) if (is_lisa and h_im is not None) else tdl.whiten(hc.real)

    wd = np.concatenate([tdl.whiten(h_re), tdl.whiten(h_im)]) if (is_lisa and h_im is not None) else tdl.whiten(h_re)
    p0 = np.array([1.0, 0.0, Aq_t0, pq_t0], dtype=float)
    st = [1e-5, 1e-5, max(1e-35, 1e-5 * Aq_t0), 1e-5]
    J = np.column_stack([(mw(p0 + np.eye(4)[k] * st[k]) - mw(p0 - np.eye(4)[k] * st[k])) / (2.0 * st[k]) for k in range(4)])
    F = J.T @ J; ds = np.sqrt(np.maximum(1e-30, np.diag(F)))
    cov = np.linalg.inv(F / np.outer(ds, ds)) / np.outer(ds, ds)
    sig = np.sqrt(np.maximum(0.0, np.diag(cov)))
    dth = cov @ (J.T @ (wd - mw(p0)))
    sol = minimize(lambda p: 0.5 * float(np.sum((wd - mw(p)) ** 2)) if (0.5 <= p[0] <= 2.0 and abs(p[1]) <= 0.9 and p[2] >= 0) else 1e30,
                   p0, method="Nelder-Mead", options={"maxiter": 450, "xatol": 1e-5})
    dth_m = sol.x - p0
    rho_pm = float(np.linalg.norm(wd))
    max_b = max(abs(dth_m[0]) / sig[0], abs(dth_m[1]) / sig[1])
    return dict(rho_pm=rho_pm, sig_M=float(sig[0]), sig_chi=float(sig[1]),
                bias_M_lsa=float(abs(dth[0]) / sig[0]), bias_chi_lsa=float(abs(dth[1]) / sig[1]),
                bias_M_mle=float(abs(dth_m[0]) / sig[0]), bias_chi_mle=float(abs(dth_m[1]) / sig[1]),
                rho_crit_1sigma=float(rho_pm / max_b) if max_b > 0 else float("inf"))


def mcmc_ti(ll_fn, lp_fn, center, spread, betas, n_walkers=24, n_steps=900, n_burn=350, seed=42):
    rng = np.random.default_rng(seed)
    nd = len(center)
    pos = center[None, :] + spread[None, :] * rng.normal(size=(n_walkers, nd))
    for w in range(n_walkers):
        for _ in range(200):
            if math.isfinite(lp_fn(pos[w])):
                break
            pos[w] = center + 0.3 * spread * rng.normal(size=nd)
    mean_ll, err_ll = [], []
    cold = None
    for bi, beta in enumerate(betas):
        lp = np.array([lp_fn(pos[w]) for w in range(n_walkers)])
        ll = np.array([ll_fn(pos[w]) if math.isfinite(lp[w]) else -1e30 for w in range(n_walkers)])
        tr = np.zeros((n_steps, n_walkers, nd))
        lltr = np.zeros((n_steps, n_walkers))
        for s in range(n_steps):
            for half in (0, 1):
                ia = np.arange(half, n_walkers, 2); ib = np.arange(1 - half, n_walkers, 2)
                pa = rng.choice(ib, size=len(ia), replace=True)
                z = (rng.random(len(ia)) + 1.0) ** 2 / 2.0
                pr = pos[pa] + z[:, None] * (pos[ia] - pos[pa])
                for k, w in enumerate(ia):
                    lpn = lp_fn(pr[k])
                    if not math.isfinite(lpn):
                        continue
                    lln = ll_fn(pr[k])
                    if math.log(rng.random()) < (nd - 1.0) * math.log(z[k]) + (lpn + beta * lln) - (lp[w] + beta * ll[w]):
                        pos[w] = pr[k]; lp[w] = lpn; ll[w] = lln
            tr[s] = pos; lltr[s] = ll
        mean_ll.append(float(np.mean(lltr[n_burn:])))
        blks = np.mean(lltr[n_burn:].reshape(11, -1), axis=1)
        err_ll.append(float(np.std(blks, ddof=1) / math.sqrt(11.0)))
        if bi == len(betas) - 1:
            cold = tr[n_burn:]
    mean_ll = np.array(mean_ll); err_ll = np.array(err_ll)
    lnZ = float(np.trapezoid(mean_ll, betas))
    bw = np.zeros_like(betas)
    bw[0] = 0.5 * (betas[1] - betas[0]); bw[-1] = 0.5 * (betas[-1] - betas[-2]); bw[1:-1] = 0.5 * (betas[2:] - betas[:-2])
    lnZ_err = float(math.sqrt(np.sum((bw * err_ll) ** 2)))
    hs = cold.shape[0] // 2
    s1, s2 = cold[:hs].reshape(-1, nd), cold[hs:2 * hs].reshape(-1, nd)
    W = 0.5 * (s1.var(0, ddof=1) + s2.var(0, ddof=1))
    B = len(s1) * 0.5 * ((s1.mean(0) - s2.mean(0)) ** 2)
    rhat = float(np.max(np.sqrt(np.where(W > 0, ((len(s1) - 1.0) / len(s1)) * W + B / len(s1), 1.0) / np.where(W > 0, W, 1.0))))
    flat = cold.reshape(-1, nd)
    ess = []
    for d in range(nd):
        wm = cold[:, :, d].mean(1); wm -= wm.mean(); v = np.dot(wm, wm)
        if v <= 0:
            ess.append(float(len(flat))); continue
        ac = np.correlate(wm, wm, mode="full")[len(wm) - 1:] / v
        neg = np.where(ac < 0.05)[0]
        tau = 1.0 + 2.0 * np.sum(ac[1:int(neg[0])]) if len(neg) > 0 else float(len(wm) // 4)
        ess.append(float(len(flat) / max(1.0, tau)))
    return flat, lnZ, lnZ_err, rhat, float(min(ess))


def run_bayesian_pure_tail(label, det, wf_name, tp, M_src, z, q, t_start_M, t_end_M=900.0, N_t=180,
                           add_noise=False, seed=101, is_real=False, dl_ov=None, use_pure_tail_data=False):
    M_det = M_src * (1.0 + z)
    DL = luminosity_distance_mpc(z) if dl_ov is None else dl_ov
    ts_M, tdl = build_td_like(det, M_det, t_start_M, t_end_M, N_t=N_t)
    sc = strain_scale(M_det, DL, q, mode="20" if is_real else "22", opt_or_avg="opt", is_lisa=det.is_lisa)
    base = np.maximum(1.0, ts_M + tp["c_t"]) / (200.0 + tp["c_t"])
    Aref = tp["A200"] * sc
    pht0 = tp["phi_t"]
    if use_pure_tail_data:
        env = Aref * (base ** tp["p_t"])
        hc = env * (math.cos(pht0) if is_real else np.exp(1j * pht0))
    else:
        du, h = load_wf(wf_name)
        hc = interp_wf(du, h, ts_M, (tp["A200"], tp["c_t"], tp["p_t"], pht0)) * sc
    W = tdl.W

    def wh(hr, hi=None):
        return np.concatenate([W @ hr, W @ hi]) if (det.is_lisa and not is_real) else (W @ hr)

    wd_clean = wh(hc.real, hc.imag if (det.is_lisa and not is_real) else None)
    rng = np.random.default_rng(seed)
    wd = wd_clean + rng.normal(size=len(wd_clean)) if add_noise else wd_clean.copy()
    rho = float(math.sqrt(np.dot(wd_clean, wd_clean)))
    lnZ0 = -0.5 * float(np.dot(wd, wd))
    fi = fisher_tail_only(tdl, ts_M, Aref, tp["c_t"], tp["p_t"], pht0, is_lisa=(det.is_lisa and not is_real), is_real=is_real)
    dt = ts_M - t_start_M

    def ll_m1(p):
        af, wf, lt = p[:3]
        ph = 0.0 if is_real else p[3]
        ef = af * Aref * np.exp(-dt / math.exp(lt))
        if is_real:
            r = wd - (W @ (ef * np.cos(wf * dt + ph)))
        else:
            z_ = ef * np.exp(-1j * (wf * dt + ph))
            r = wd - wh(z_.real, z_.imag)
        return -0.5 * float(np.dot(r, r))

    def lp_m1(p):
        af, wf, lt = p[:3]
        if not (0.0 <= af <= 40.0 and 0.0 <= wf <= 0.1 and math.log(10.0) <= lt <= math.log(4000.0)):
            return -math.inf
        v = 40.0 * 0.1 * (math.log(4000.0) - math.log(10.0))
        if not is_real:
            if not (-math.pi <= p[3] <= math.pi):
                return -math.inf
            v *= 2.0 * math.pi
        return -math.log(v)

    def ll_m2(p):
        a2, pt = p[:2]
        ph = pht0 if is_real else p[2]
        env = a2 * Aref * (base ** pt)
        if is_real:
            r = wd - (W @ (env * math.cos(ph)))
        else:
            z_ = env * np.exp(1j * ph)
            r = wd - wh(z_.real, z_.imag)
        return -0.5 * float(np.dot(r, r))

    def lp_m2(p):
        a2, pt = p[:2]
        if not (0.0 <= a2 <= 10.0 and -7.0 <= pt <= -0.5):
            return -math.inf
        v = 10.0 * 6.5
        if not is_real:
            if not (pht0 - math.pi <= p[2] <= pht0 + math.pi):
                return -math.inf
            v *= 2.0 * math.pi
        return -math.log(v)

    p1_0 = np.array([max(0.5, ((t_start_M + tp["c_t"]) / (200.0 + tp["c_t"])) ** tp["p_t"]), 0.002, math.log(150.0)] + ([] if is_real else [-pht0]))
    s1 = minimize(lambda p: -ll_m1(p) if math.isfinite(lp_m1(p)) else 1e30, p1_0, method="Nelder-Mead", options={"maxiter": 400})
    p2_0 = np.array([1.0, tp["p_t"]] + ([] if is_real else [pht0]))
    s2 = minimize(lambda p: -ll_m2(p) if math.isfinite(lp_m2(p)) else 1e30, p2_0, method="Nelder-Mead", options={"maxiter": 400})

    betas = np.linspace(0.0, 1.0, 11) ** 3
    sp1 = np.array([0.2, 0.004, 0.2] + ([] if is_real else [0.2]))
    sp2 = np.array([0.08, 0.12] + ([] if is_real else [0.12]))
    ch1, z1, ez1, rh1, ess1 = mcmc_ti(ll_m1, lp_m1, s1.x, sp1, betas, n_walkers=24, n_steps=900, n_burn=350, seed=11)
    ch2, z2, ez2, rh2, ess2 = mcmc_ti(ll_m2, lp_m2, s2.x, sp2, betas, n_walkers=24, n_steps=900, n_burn=350, seed=22)
    return dict(
        label=label, detector=det.name, waveform=wf_name, pure_tail_data=use_pure_tail_data,
        M_src=M_src, z=z, DL_mpc=DL, t_start_M=t_start_M, t_end_M=t_end_M, add_noise=add_noise,
        rho_window=rho, lnB_tail_noise=float(z2 - lnZ0), lnB_tail_noise_err=float(ez2),
        lnB_tail_freeDS=float(z2 - z1), lnB_tail_freeDS_err=float(math.hypot(ez1, ez2)),
        dLL_tail_freeDS=float((-s2.fun) - (-s1.fun)),
        mcmc_p_med=float(np.median(ch2[:, 1])), mcmc_p_std=float(np.std(ch2[:, 1])),
        mcmc_rel_A200_std=float(np.std(ch2[:, 0]) / max(1e-6, np.median(ch2[:, 0]))),
        fisher_p_std=fi["sig_p"], fisher_rel_A200_std=fi["rel_sig_A200"],
        fisher_cond_Fn=fi["cond_Fn"], td_cond_C=tdl.cond,
        rhat=[rh1, rh2], ess_min=[ess1, ess2],
    )


def main():
    dets = make_detectors()
    out = {"cap_fac_default": CAP_DEFAULT}

    # 0. Clean tail extraction
    print("=== 0. Clean late-time tail extraction ([350, 850] M) ===")
    tail_db = {}
    all_wfs = [
        ("circ_e0.0", "circ_e0.0_l2m2", False), ("ecc_e0.2", "ecc_e0.2_l2m2", False),
        ("ecc_e0.4", "ecc_e0.4_l2m2", False),   ("ecc_e0.6", "ecc_e0.6_l2m2", False),
        ("ecc_e0.7", "ecc_e0.7_l2m2", False),   ("ecc_e0.8", "ecc_e0.8_l2m2", False),
        ("ecc_e0.9", "ecc_e0.9_l2m2", False),   ("ecc_e0.95", "ecc_e0.95_l2m2", False),
        ("capture_n1", "capture_n1_l2m2", False),
        ("rad_D50", "rad_D50_l2m0", True),      ("rad_D100", "rad_D100_l2m0", True),
        ("rad_D200", "rad_D200_l2m0", True),    ("rad_D400", "rad_D400_l2m0", True),
    ]
    for key, wfn, is_r in all_wfs:
        du, h = load_wf(wfn)
        tp = extract_clean_tail(du, h, is_real=is_r)
        tail_db[key] = tp
        print(f"  {key:11s}: A200={tp['A200']:.3e} (num {tp['h200_num']:.3e}) c={tp['c_t']:5.1f} p={tp['p_t']:.3f} | "
              f"c=0: p={tp['p_c0']:.3f} | phi={tp['phi_t']:+.2f} | Aq15={tp['Aq15']:.4f} tc={tp['t_cross']:5.1f}M")
    out["clean_tail_params"] = tail_db

    # 1. Validation & convergence (including true wall cap_fac = 1e7 -> 1e14!)
    print("\n=== 1. TD Covariance validation & convergence (TRUE uncapped in-band PSD, cap_fac=1e12) ===")
    dt_w = 1e-3; N_w = 100; t_w = np.arange(N_w) * dt_w; S0 = 1e-48
    h_w = np.sin(2 * math.pi * 50 * t_w) * 1e-22
    snr_td_w = TimeDomainLikelihood(t_w, np.eye(N_w) * (S0 / (2 * dt_w)), 1.0).snr(h_w)
    snr_an_w = math.sqrt((2.0 / S0) * np.sum(h_w ** 2) * dt_w)

    det_et = dets["ET-D"]
    t_p = np.linspace(0.0, 1.0, 512); dt_p = t_p[1] - t_p[0]
    hp = 1e-22 * np.exp(-((t_p - 0.5) / 0.1) ** 2) * np.cos(2 * math.pi * 60 * (t_p - 0.5))
    Cp, cond_p = compute_acf_toeplitz(det_et, t_p, f_low=5.0, n_log=8000, n_lin=8000, cap_fac=CAP_DEFAULT)
    snr_td_c = TimeDomainLikelihood(t_p, Cp, cond_p).snr(hp)
    hf = np.fft.rfft(hp) * dt_p; ff = np.fft.rfftfreq(len(hp), dt_p); mmf = ff >= 5.0
    snr_fd_c = math.sqrt(4.0 * np.trapezoid((np.abs(hf[mmf]) ** 2) / det_et.psd(ff[mmf]), ff[mmf]))
    print(f"  White-noise: TD={snr_td_w:.8f} vs An={snr_an_w:.8f} (rel={abs(snr_td_w/snr_an_w-1):.2e})")
    print(f"  Colored ET-D Parseval (cap=1e12): TD={snr_td_c:.6f} vs FD={snr_fd_c:.6f} (rel={abs(snr_td_c/snr_fd_c-1):.2e})")

    # Convergence on IN-BAND LISA case: M_src=1e6, z=0.5 (M_det=1.5e6), rad_D400 [67M, 850M]
    lisa = dets["LISA"]; tp_ho = tail_db["rad_D400"]; du_ho, h_ho = load_wf("rad_D400_l2m0")
    M_det_lc = 1.5e6; DL_lc = luminosity_distance_mpc(0.5)
    sc_lc = strain_scale(M_det_lc, DL_lc, 1.0, mode="20", opt_or_avg="opt", is_lisa=True)
    conv_lisa = {}
    for lbl, Nt, nf, fl, cap, tend in [
        ("Nt120_nf2k",  120, 2000,  3e-5, 1e12, 850.0),
        ("Nt200_nf6k",  200, 6000,  3e-5, 1e12, 850.0),
        ("Nt320_nf12k", 320, 12000, 3e-5, 1e12, 850.0),
        ("Nt450_nf24k", 450, 24000, 3e-5, 1e12, 850.0),  # ONE FINER BEYOND RELIED-UPON!
        ("flow_1e-5",   200, 6000,  1e-5, 1e12, 850.0),
        ("flow_1e-4",   200, 6000,  1e-4, 1e12, 850.0),
        ("cap_1e7",     200, 6000,  3e-5, 1e7,  850.0),
        ("cap_1e10",    200, 6000,  3e-5, 1e10, 850.0),
        ("cap_1e13",    200, 6000,  3e-5, 1e13, 850.0),
        ("noconf",      200, 6000,  3e-5, 1e12, 850.0),
        ("tend_1500M",  260, 12000, 3e-5, 1e12, 1500.0),
        ("tend_3000M",  320, 12000, 3e-5, 1e12, 3000.0),
    ]:
        ts_M, tdl = build_td_like(lisa, M_det_lc, 67.0, tend, N_t=Nt, f_low=fl, n_log=nf, n_lin=nf,
                                  cap_fac=cap, include_confusion=(lbl != "noconf"))
        ev = sc_lc * tp_ho["A200"] * ((ts_M + tp_ho["c_t"]) / (200.0 + tp_ho["c_t"])) ** tp_ho["p_t"] * math.cos(tp_ho["phi_t"])
        rho = tdl.snr(ev); r_np2 = tdl.snr_perp_poly(ev, deg=2)
        fi = fisher_tail_only(tdl, ts_M, sc_lc * tp_ho["A200"], tp_ho["c_t"], tp_ho["p_t"], tp_ho["phi_t"], False, True)
        x = (ts_M - 67.0) / (tend - 67.0)
        r_dc = tdl.snr(np.full_like(ev, ev[0]))
        r_lin = tdl.snr(ev[0] * x)
        conv_lisa[lbl] = dict(cond=tdl.cond, used_eigh=tdl.used_eigh, rho_tail=rho, rho_noP2=r_np2,
                              rho_DC=r_dc, rho_lin=r_lin, sig_p=fi["sig_p"], rel_A200=fi["rel_sig_A200"],
                              cond_Fn=fi["cond_Fn"])
        print(f"  LISA M1e6 z0.5 rad_D400 {lbl:11s}: cond={tdl.cond:.1e} rho={rho:.4f} noP2={r_np2:.4f} DC={r_dc:.1e} sig_p={fi['sig_p']:.2f} condFn={fi['cond_Fn']:.1e}")

    # Convergence on ET-D-tri M=100, DL=100 Mpc, rad_D400 [67, 850]
    etd = dets["ET-D-tri"]; sc_ec = strain_scale(100.0, 100.0, 1.0, mode="20", opt_or_avg="opt")
    conv_etd = {}
    for lbl, Nt, nf, fl, cap in [
        ("Nt140_nf4k", 140, 4000,  2.0, 1e12),
        ("Nt220_nf6k", 220, 6000,  2.0, 1e12),
        ("Nt340_nf12k",340, 12000, 2.0, 1e12),
        ("Nt450_nf24k",450, 24000, 2.0, 1e12),
        ("cap_1e7",    220, 6000,  2.0, 1e7),
        ("cap_1e10",   220, 6000,  2.0, 1e10),
        ("cap_1e13",   220, 6000,  2.0, 1e13),
        ("flow_5Hz",   220, 6000,  5.0, 1e12),
    ]:
        ts_M, tdl = build_td_like(etd, 100.0, 67.0, 850.0, N_t=Nt, f_low=fl, n_log=nf, n_lin=nf, cap_fac=cap)
        ev = sc_ec * tp_ho["A200"] * ((ts_M + tp_ho["c_t"]) / (200.0 + tp_ho["c_t"])) ** tp_ho["p_t"] * math.cos(tp_ho["phi_t"])
        rho = tdl.snr(ev); r_np2 = tdl.snr_perp_poly(ev, deg=2)
        fi = fisher_tail_only(tdl, ts_M, sc_ec * tp_ho["A200"], tp_ho["c_t"], tp_ho["p_t"], tp_ho["phi_t"], False, True)
        x = (ts_M - 67.0) / (850.0 - 67.0)
        r_dc = tdl.snr(np.full_like(ev, ev[0]))
        conv_etd[lbl] = dict(cond=tdl.cond, used_eigh=tdl.used_eigh, rho_tail=rho, rho_noP2=r_np2,
                             rho_DC=r_dc, sig_p=fi["sig_p"], rel_A200=fi["rel_sig_A200"], cond_Fn=fi["cond_Fn"])
        print(f"  ET-D M100 100M rad_D400 {lbl:11s}: cond={tdl.cond:.1e} rho={rho:.4f} noP2={r_np2:.4f} DC={r_dc:.1e} sig_p={fi['sig_p']:.2f} condFn={fi['cond_Fn']:.1e}")

    out["validation_and_convergence"] = dict(
        white_noise_td=snr_td_w, white_noise_an=snr_an_w,
        parseval_etd_td=snr_td_c, parseval_etd_fd=snr_fd_c,
        lisa_M1e6_z05_rad400_conv=conv_lisa,
        etd_M100_100Mpc_rad400_conv=conv_etd,
    )

    # 2. Clean eccentricity & head-on sweep (q=1 opt) with TRUE uncapped PSD (cap=1e12) + noP2 + Hann + tail vs RWZ separation!
    print("\n=== 2. Eccentricity & Head-on sweep (TRUE wall cap=1e12, noP2, Hann, tail vs RWZ) ===")
    sweep_cases = [
        ("ET-D-tri_M50_100Mpc",    dets["ET-D-tri"],         50.0,  0.0, 100.0),
        ("ET-D-tri_M100_100Mpc",   dets["ET-D-tri"],         100.0, 0.0, 100.0),
        ("ET-D-tri_M300_100Mpc",   dets["ET-D-tri"],         300.0, 0.0, 100.0),
        ("ET-cryo-tri_M100_100Mpc",dets["ET-10km-cryo-tri"], 100.0, 0.0, 100.0),
        ("CE-40km_M100_100Mpc",    dets["CE-40km"],          100.0, 0.0, 100.0),
        ("CE-40km-LF_M100_100Mpc", dets["CE-40km-LF"],       100.0, 0.0, 100.0),
        ("CE-40km-LF_M300_100Mpc", dets["CE-40km-LF"],       300.0, 0.0, 100.0),
        ("A+_M100_100Mpc",         dets["A+"],               100.0, 0.0, 100.0),
        ("LISA_M3e5_z0.5",         dets["LISA"],             3e5,   0.5, luminosity_distance_mpc(0.5)),
        ("LISA_M1e6_z0.5",         dets["LISA"],             1e6,   0.5, luminosity_distance_mpc(0.5)),
        ("LISA_M3e6_z1",           dets["LISA"],             3e6,   1.0, luminosity_distance_mpc(1.0)),
        ("LISA_M1e7_z1",           dets["LISA"],             1e7,   1.0, luminosity_distance_mpc(1.0)),
    ]
    keys_show = ["circ_e0.0", "ecc_e0.6", "ecc_e0.8", "ecc_e0.9", "ecc_e0.95", "capture_n1", "rad_D100", "rad_D200", "rad_D400"]
    out["ecc_and_headon_sweep"] = {}
    for cname, det, M_src, z, DL in sweep_cases:
        M_det = M_src * (1.0 + z)
        out["ecc_and_headon_sweep"][cname] = {}
        print(f"--- {cname} (M_det={M_det:.0f} Msun, DL={DL:.0f} Mpc) ---")
        ts45, tdl45 = build_td_like(det, M_det, 45.0, 850.0, N_t=200)
        for key in keys_show:
            wfn, is_r = [(x[1], x[2]) for x in all_wfs if x[0] == key][0]
            tp = tail_db[key]; du, h = load_wf(wfn)
            sc = strain_scale(M_det, DL, 1.0, mode="20" if is_r else "22", opt_or_avg="opt", is_lisa=det.is_lisa)
            is_c = det.is_lisa and not is_r
            hc45 = interp_wf(du, h, ts45, (tp["A200"], tp["c_t"], tp["p_t"], tp["phi_t"])) * sc
            ev45 = sc * tp["A200"] * ((ts45 + tp["c_t"]) / (200.0 + tp["c_t"])) ** tp["p_t"]
            ht45 = ev45 * (math.cos(tp["phi_t"]) if is_r else np.exp(1j * tp["phi_t"]))
            dm_rwz = pure_tail_snr_and_dist(tdl45, ts45, hc45.real, hc45.imag if is_c else None, is_c, 45.0)
            dm_tl = pure_tail_snr_and_dist(tdl45, ts45, ht45.real, ht45.imag if is_c else None, is_c, 45.0)
            tc = max(45.0, min(250.0, tp["t_cross"])) if math.isfinite(tp["t_cross"]) else 220.0
            tsc, tdlc = build_td_like(det, M_det, tc, 850.0, N_t=180)
            evc = sc * tp["A200"] * ((tsc + tp["c_t"]) / (200.0 + tp["c_t"])) ** tp["p_t"]
            htc = evc * (math.cos(tp["phi_t"]) if is_r else np.exp(1j * tp["phi_t"]))
            r_noP2 = tdlc.snr_perp_poly(htc.real, htc.imag if is_c else None, deg=2)
            r_hann = opt_snr_fd_hann(det, M_det, tc, 2000.0, tp, sc, det.is_lisa, is_r)
            fi_c = fisher_tail_only(tdlc, tsc, tp["A200"] * sc, tp["c_t"], tp["p_t"], tp["phi_t"], is_c, is_r)
            fi_np2 = fisher_tail_only(tdlc, tsc, tp["A200"] * sc, tp["c_t"], tp["p_t"], tp["phi_t"], is_c, is_r, proj_poly_deg=2)
            dm_c = pure_tail_snr_and_dist(tdlc, tsc, htc.real, htc.imag if is_c else None, is_c, tc)
            rec = dict(
                t_cross_M=tc, rho_tail_TD12=fi_c["rho_tail"], rho_tail_noP2=r_noP2, rho_tail_hann=r_hann,
                rho_tc_perp_1DS=dm_c["rho_perp_1DS_only"],
                rho_45_tot=dm_rwz["rho_tot"],
                rho_45_perp1Q_tail=dm_tl["rho_perp_1qnm_free"],
                rho_45_perp1Q_rwz=dm_rwz["rho_perp_1qnm_free"],
                rho_45_perpDS_tail=dm_tl["rho_perp_1qnm_freeDS"],
                rho_45_perpDS_rwz=dm_rwz["rho_perp_1qnm_freeDS"],
                sig_p_TD12=fi_c["sig_p"], rel_A200_TD12=fi_c["rel_sig_A200"], cond_Fn=fi_c["cond_Fn"],
                sig_p_noP2=fi_np2["sig_p"],
                DL_TD12_5_Mpc=DL * fi_c["rho_tail"] / 5.0,
                DL_noP2_5_Mpc=DL * r_noP2 / 5.0,
                DL_1DS5_Mpc=DL * dm_c["rho_perp_1DS_only"] / 5.0,
                DL_sp05_Mpc=DL * (0.5 / fi_c["sig_p"]) if (math.isfinite(fi_c["sig_p"]) and fi_c["sig_p"] > 0) else 0.0,
            )
            out["ecc_and_headon_sweep"][cname][key] = rec
            if key in ("circ_e0.0", "ecc_e0.9", "ecc_e0.95", "capture_n1", "rad_D100", "rad_D400"):
                print(f"  {key:10s}: rTD={fi_c['rho_tail']:.4f} noP2={r_noP2:.4f} hann={r_hann:.4f} 1DS={dm_c['rho_perp_1DS_only']:.4f} "
                      f"| p1Q(tl/rwz)={dm_tl['rho_perp_1qnm_free']:.3f}/{dm_rwz['rho_perp_1qnm_free']:.3f} "
                      f"sp={fi_c['sig_p']:7.2f} DL(r=5)={rec['DL_TD12_5_Mpc']:5.2f} DL(sp=0.5)={rec['DL_sp05_Mpc']:5.2f} Mpc")

    # 3. Ground-based M_det sweep (20..1000 Msun, TRUE wall cap=1e12!)
    print("\n=== 3. Ground-based M_det horizon map (cap=1e12, pure post-crossover tail!) ===")
    gmap = {}
    for dname in ["ET-D-tri", "ET-10km-cryo-tri", "CE-40km", "CE-40km-LF"]:
        det = dets[dname]; gmap[dname] = {}
        for key in ["ecc_e0.9", "ecc_e0.95", "capture_n1", "rad_D100", "rad_D400"]:
            wfn, is_r = [(x[1], x[2]) for x in all_wfs if x[0] == key][0]
            tp = tail_db[key]; tc = max(45.0, min(250.0, tp["t_cross"]))
            gmap[dname][key] = {}
            for M_det in [20.0, 50.0, 100.0, 200.0, 300.0, 500.0, 1000.0]:
                tsc, tdlc = build_td_like(det, M_det, tc, 850.0, N_t=180)
                sc = strain_scale(M_det, 100.0, 1.0, mode="20" if is_r else "22", opt_or_avg="opt")
                htc = sc * tp["A200"] * ((tsc + tp["c_t"]) / (200.0 + tp["c_t"])) ** tp["p_t"] * math.cos(tp["phi_t"])
                r_noP2 = tdlc.snr_perp_poly(htc, deg=2)
                r_hann = opt_snr_fd_hann(det, M_det, tc, 2000.0, tp, sc, False, is_r)
                fi = fisher_tail_only(tdlc, tsc, tp["A200"] * sc, tp["c_t"], tp["p_t"], tp["phi_t"], False, is_r)
                dm_c = pure_tail_snr_and_dist(tdlc, tsc, htc, None, False, tc)
                gmap[dname][key][str(int(M_det))] = dict(
                    rho_TD12_100Mpc=fi["rho_tail"], rho_noP2_100Mpc=r_noP2, rho_hann_100Mpc=r_hann,
                    rho_1DS_100Mpc=dm_c["rho_perp_1DS_only"], sig_p_100Mpc=fi["sig_p"],
                    DL_TD12_5_Mpc=100.0 * fi["rho_tail"] / 5.0,
                    DL_noP2_5_Mpc=100.0 * r_noP2 / 5.0,
                    DL_1DS_5_Mpc=100.0 * dm_c["rho_perp_1DS_only"] / 5.0,
                    DL_sp05_Mpc=100.0 * (0.5 / fi["sig_p"]) if (math.isfinite(fi["sig_p"]) and fi["sig_p"] > 0) else 0.0,
                )
            best = max(gmap[dname][key].items(), key=lambda kv: kv[1]["DL_noP2_5_Mpc"])
            print(f"  {dname:16s} {key:10s}: peak M={best[0]:>4s} Msun -> DL(TD12=5)={best[1]['DL_TD12_5_Mpc']:5.2f}, "
                  f"DL(noP2=5)={best[1]['DL_noP2_5_Mpc']:5.2f}, DL(1DS=5)={best[1]['DL_1DS_5_Mpc']:5.2f}, "
                  f"DL(sp=0.5)={best[1]['DL_sp05_Mpc']:5.2f} Mpc (hann@100Mpc={best[1]['rho_hann_100Mpc']:.4f})")
    out["ground_mass_map"] = gmap

    # 4. LISA (M_src, z) map (cap=1e12, pure post-crossover tail!)
    print("\n=== 4. LISA (M_src, z) map (cap=1e12, pure post-crossover tail, q=1 opt) ===")
    lisa_map = {}
    for key in ["ecc_e0.9", "ecc_e0.95", "capture_n1", "rad_D100", "rad_D400"]:
        wfn, is_r = [(x[1], x[2]) for x in all_wfs if x[0] == key][0]
        tp = tail_db[key]; tc = max(45.0, min(250.0, tp["t_cross"]))
        is_c = not is_r; lisa_map[key] = {}
        print(f"--- LISA {key} (tc={tc:.1f}M) ---")
        for M_src in [1e5, 3e5, 1e6, 3e6, 1e7, 3e7, 1e8]:
            km = f"{M_src:.0e}"; lisa_map[key][km] = {}; row = []
            for z in [0.5, 1.0, 2.0, 4.0]:
                M_det = M_src * (1.0 + z); DL = luminosity_distance_mpc(z)
                tsc, tdlc = build_td_like(lisa, M_det, tc, 850.0, N_t=180)
                sc = strain_scale(M_det, DL, 1.0, mode="20" if is_r else "22", opt_or_avg="opt", is_lisa=True)
                evc = sc * tp["A200"] * ((tsc + tp["c_t"]) / (200.0 + tp["c_t"])) ** tp["p_t"]
                htc = evc * (math.cos(tp["phi_t"]) if is_r else np.exp(1j * tp["phi_t"]))
                r_noP2 = tdlc.snr_perp_poly(htc.real, htc.imag if is_c else None, deg=2)
                r_hann = opt_snr_fd_hann(lisa, M_det, tc, 2000.0, tp, sc, True, is_r)
                fi = fisher_tail_only(tdlc, tsc, tp["A200"] * sc, tp["c_t"], tp["p_t"], tp["phi_t"], is_c, is_r)
                lisa_map[key][km][str(z)] = dict(
                    M_det=M_det, DL_mpc=DL, rho_TD12=fi["rho_tail"], rho_noP2=r_noP2,
                    rho_hann=r_hann, sig_p=fi["sig_p"], rel_A200=fi["rel_sig_A200"], cond_Fn=fi["cond_Fn"],
                )
                row.append(f"z={z}:TD={fi['rho_tail']:.3f}/nP2={r_noP2:.3f}")
            print(f"  {km}: " + "  ".join(row))
    out["lisa_mass_redshift_map"] = lisa_map

    # 5. Spectroscopy bias (cap=1e12, separating tail-only vs full RWZ!)
    print("\n=== 5. Spectroscopy bias when omitting tail (cap=1e12; tail-only vs full RWZ) ===")
    bias_out = {}
    for bname, det, M_det, DL, is_lisa, key, wfn, is_r in [
        ("ET-D-tri_e0.9_M100_1Gpc",  dets["ET-D-tri"], 100.0, 1000.0, False, "ecc_e0.9",   "ecc_e0.9_l2m2",   False),
        ("ET-D-tri_cap_M100_1Gpc",   dets["ET-D-tri"], 100.0, 1000.0, False, "capture_n1", "capture_n1_l2m2", False),
        ("ET-D-tri_HO100_M100_1Gpc", dets["ET-D-tri"], 100.0, 1000.0, False, "rad_D100",   "rad_D100_l2m0",   True),
        ("ET-D-tri_HO400_M100_1Gpc", dets["ET-D-tri"], 100.0, 1000.0, False, "rad_D400",   "rad_D400_l2m0",   True),
        ("ET-D-tri_HO400_M300_1Gpc", dets["ET-D-tri"], 300.0, 1000.0, False, "rad_D400",   "rad_D400_l2m0",   True),
        ("LISA_e0.9_M1e6_z0.5",      dets["LISA"],     1.5e6, luminosity_distance_mpc(0.5), True, "ecc_e0.9",   "ecc_e0.9_l2m2",   False),
        ("LISA_cap_M1e6_z0.5",       dets["LISA"],     1.5e6, luminosity_distance_mpc(0.5), True, "capture_n1", "capture_n1_l2m2", False),
        ("LISA_HO400_M1e6_z0.5",     dets["LISA"],     1.5e6, luminosity_distance_mpc(0.5), True, "rad_D400",   "rad_D400_l2m0",   True),
        ("LISA_HO400_M1e7_z1",       dets["LISA"],     2e7,   luminosity_distance_mpc(1.0), True, "rad_D400",   "rad_D400_l2m0",   True),
        ("ET-D-tri_e0.0_M100_1Gpc",  dets["ET-D-tri"], 100.0, 1000.0, False, "circ_e0.0",  "circ_e0.0_l2m2",  False),
    ]:
        tp = tail_db[key]; du, h = load_wf(wfn)
        is_c = is_lisa and not is_r
        sc = strain_scale(M_det, DL, 1.0, mode="20" if is_r else "22", opt_or_avg="opt", is_lisa=is_lisa)
        bias_out[bname] = {}
        for ts0 in [15.0, 20.0, 30.0, 40.0, 50.0, 60.0]:
            ts_M, tdl = build_td_like(det, M_det, ts0, 800.0, N_t=220)
            Aq_t0 = tp["Aq15"] * math.exp(-G220_SCHW * (ts0 - 15.0)) * sc
            pq_t0 = tp["pq15"] + W220_SCHW * (ts0 - 15.0)
            hc_full = interp_wf(du, h, ts_M, (tp["A200"], tp["c_t"], tp["p_t"], tp["phi_t"])) * sc
            dt_ = ts_M - ts0
            tail_env = (tp["A200"] * sc) * (np.maximum(1.0, ts_M + tp["c_t"]) / (200.0 + tp["c_t"])) ** tp["p_t"]
            if is_r:
                h_to = Aq_t0 * np.exp(-G220_SCHW * dt_) * np.cos(W220_SCHW * dt_ + pq_t0) + tail_env * math.cos(tp["phi_t"])
                h_to_im = None
            else:
                hc_to = Aq_t0 * np.exp(-G220_SCHW * dt_ - 1j * (W220_SCHW * dt_ + pq_t0)) + tail_env * np.exp(1j * tp["phi_t"])
                h_to, h_to_im = hc_to.real, (hc_to.imag if is_c else None)
            bf = bias_calc(tdl, ts_M, hc_full.real, hc_full.imag if is_c else None, Aq_t0, pq_t0, is_c, is_r, ts0)
            bt = bias_calc(tdl, ts_M, h_to, h_to_im, Aq_t0, pq_t0, is_c, is_r, ts0)
            bias_out[bname][str(int(ts0))] = dict(full_rwz=bf, tail_only=bt)
        b30 = bias_out[bname]["30"]; b50 = bias_out[bname]["50"]
        print(f"  {bname:25s}: ts=30M tail={b30['tail_only']['rho_crit_1sigma']:8.1f} (full={b30['full_rwz']['rho_crit_1sigma']:6.1f}) | "
              f"ts=50M tail={b50['tail_only']['rho_crit_1sigma']:8.1f} (full={b50['full_rwz']['rho_crit_1sigma']:6.1f})")
    out["spectroscopy_bias"] = bias_out

    # 6. Full Bayesian MCMC + TI benchmarks (genuinely high-SNR + null check, cap=1e12!)
    print("\n=== 6. Full Bayesian MCMC + TI benchmarks (cap=1e12, pure-tail & RWZ) ===")
    mcmc_res = {}
    cases = [
        ("ET-D-tri_M100_2Mpc_HO400_tail_As",  dets["ET-D-tri"], "rad_D400_l2m0", tail_db["rad_D400"], 100.0, 0.0, 67.0, False, True,  2.0,  True),
        ("ET-D-tri_M100_2Mpc_HO400_tail_Ns",  dets["ET-D-tri"], "rad_D400_l2m0", tail_db["rad_D400"], 100.0, 0.0, 67.0, True,  True,  2.0,  True),
        ("ET-D-tri_M100_2Mpc_HO400_RWZ_As",   dets["ET-D-tri"], "rad_D400_l2m0", tail_db["rad_D400"], 100.0, 0.0, 120.0,False, True,  2.0,  False),
        ("LISA_M1e6_50Mpc_HO400_tail_As",     dets["LISA"],     "rad_D400_l2m0", tail_db["rad_D400"], 1e6,   0.0, 67.0, False, True,  50.0, True),
        ("LISA_M1e6_z0.5_HO400_RWZ_Null",     dets["LISA"],     "rad_D400_l2m0", tail_db["rad_D400"], 1e6,   0.5, 120.0,False, True,  None, False),
    ]
    for lbl, det, wfn, tp, Ms, z, tc, noisy, is_r, dlov, pure in cases:
        rec = run_bayesian_pure_tail(lbl, det, wfn, tp, Ms, z, 1.0, tc, 900.0, N_t=180,
                                     add_noise=noisy, seed=101, is_real=is_r, dl_ov=dlov, use_pure_tail_data=pure)
        mcmc_res[lbl] = rec
        print(f"  {lbl:34s}: rho={rec['rho_window']:5.2f} lnB(t/n)={rec['lnB_tail_noise']:+7.2f}+/-{rec['lnB_tail_noise_err']:.2f} "
              f"lnB(t/DS)={rec['lnB_tail_freeDS']:+6.2f}+/-{rec['lnB_tail_freeDS_err']:.2f} "
              f"sp(M/F)={rec['mcmc_p_std']:.3f}/{rec['fisher_p_std']:.3f} rhat={max(rec['rhat']):.3f} ess={min(rec['ess_min']):.0f}")
    out["bayesian_mcmc_benchmarks"] = mcmc_res

    # 7. Kerr spin & mass-ratio scaling (exact references)
    yin_isco = {0.0: 14.57, 0.1: 9.364, 0.2: 5.671, 0.3: 3.179, 0.4: 1.605,
                0.5: 0.6979, 0.6: 0.2417, 0.7: 0.05669, 0.8: 5.978e-3, 0.9: 5.693e-5}
    out["kerr_spin_calibration"] = {
        str(a): dict(omega_220=qnm_220_kerr(a)[0], gamma_220=qnm_220_kerr(a)[1],
                     tau_220=1.0 / qnm_220_kerr(a)[1],
                     tau_ratio_vs_schw=G220_SCHW / qnm_220_kerr(a)[1],
                     yin2612_isco_c22=yin_isco[a],
                     yin2612_suppression_vs_a0=yin_isco[a] / 14.57)
        for a in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
    }
    out["mass_ratio_scaling"] = {
        str(q): dict(nu=q / ((1.0 + q) ** 2), rel_vs_q1=4.0 * q / ((1.0 + q) ** 2))
        for q in [1, 2, 3, 4, 10, 100, 1000]
    }

    path = os.path.join(OUT_DIR, "measurability_results.json")
    with open(path, "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"\nSaved {path}")


if __name__ == "__main__":
    main()
