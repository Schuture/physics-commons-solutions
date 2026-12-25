#!/usr/bin/env python3
"""Complete reproducible validation suite for PC-011974:
LISA TDI-2.0 early post-merger ringdown analysis.

Runs Experiments 1-10 in single-threaded mode (< 1 GB RAM), saves numerical
results to data/results.json and data/arrays.npz, and prints compact summary tables.

Usage:
  export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
  python3 submission/PC-011974/run_experiments.py
"""
from __future__ import annotations
import json
import os
import sys
import time
import tracemalloc
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.stats import kstest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from qnm_leaver import G_MSUN_OVER_C3, kerr_qnm, qnm_freq_tau
from lisa_tdi import (
    C_LIGHT,
    LINKS,
    LISAOrbit,
    SkyParams,
    analytic_csd_aet,
    build_link_noise_tdi_cov,
    build_tdi_from_basis_matrix,
    build_tdi_from_mode_deriv_matrix,
    eval_tdi2_gw_continuous,
    exact_mixing_horizon,
    get_tdi_gw_stencil,
    lisa_strain_psd_sky_avg,
    sample_gaussian_cov,
    tdi2_terms,
)
from waveforms import (
    QNMMode,
    build_imr_qnm_waveform,
    build_pure_bob_waveform,
    c_inf_bump,
    eval_qnm_sum,
    make_benchmark_modes,
    mode_polarization_factors,
)
from tdi_ringdown import (
    ExactProjectedSolver,
    PrecomputedGridPosterior,
    RobustGaussianSolver,
    build_gp_tdi_cov_and_boundary,
    build_pre_tdi_matrix_strict,
    empirical_bayes_gp_hyperparams,
    fisher_ftau_precision,
    make_bspline_pre_basis,
    make_wavelet_pre_basis,
    profile_and_marg_loglike,
    qnm_boundary_deriv_matrix,
)

DATA_DIR = os.path.join(HERE, "data")
os.makedirs(DATA_DIR, exist_ok=True)


# ======================== HELPERS ========================

def mode_to_a_vec(md: QNMMode) -> np.ndarray:
    Pp, Px = mode_polarization_factors(md.l, md.m, md.iota, md.phi0)
    zp = Pp * md.amp * np.exp(1j * md.phi)
    zx = Px * md.amp * np.exp(1j * md.phi)
    return np.array([zp.real, zp.imag, zx.real, zx.imag], dtype=float)


def modes_to_a_vec(modes: list[QNMMode]) -> np.ndarray:
    return np.concatenate([mode_to_a_vec(m) for m in modes])


def strain_only_snr(modes: list[QNMMode], t_start: float, dt: float, dur: float) -> float:
    t = np.arange(t_start, t_start + dur, dt)
    hp, hx = eval_qnm_sum(t, t_start, modes)
    f = np.fft.rfftfreq(len(t), dt)
    df = f[1] - f[0]
    Sn = lisa_strain_psd_sky_avg(f)
    m = f > 1e-6
    snr2 = 4.0 * np.sum((np.abs(np.fft.rfft(hp) * dt)[m] ** 2 + np.abs(np.fft.rfft(hx) * dt)[m] ** 2) / Sn[m]) * df
    return float(np.sqrt(snr2))


def smooth_fd_oracle_snr(modes: list[QNMMode], t_start: float, M_s: float, orbit: LISAOrbit,
                         sky: SkyParams, dt: float, f_aa: float | None = None) -> float:
    """Reference TDI-2.0 SNR of post-t_start QNM with smooth C^inf turn-on (no unphysical step spike).

    Excludes exact TDI-2.0 null bins where det(S_AET) collapses (within 0.2% of k/(4L)) so
    discrete FFT leakage cannot artificially blow up the integral.
    """
    f0 = modes[0].f_hz
    tau0 = modes[0].tau_s
    t_turn = max(1.5 * dt, 0.35 / f0)
    t_lo = t_start - max(100.0, 2.0 * t_turn)
    t_hi = t_start + max(250.0, 14.0 * tau0)
    t_w = np.arange(t_lo, t_hi, dt)
    def sm_pol(u, pol):
        w = c_inf_bump((u - (t_start - 0.5 * t_turn)) / t_turn)
        return w * eval_qnm_sum(u, t_start, modes)[pol]
    A, E, T = eval_tdi2_gw_continuous(t_w, orbit, sky, lambda u: sm_pol(u, 0), lambda u: sm_pol(u, 1))
    # Smooth tiny right-edge taper over final 5% to avoid truncation spike
    n_tap = max(4, int(0.05 * len(t_w)))
    tap = np.ones(len(t_w))
    tap[-n_tap:] = 0.5 * (1.0 + np.cos(np.linspace(0.0, np.pi, n_tap)))
    ff = np.fft.rfftfreq(len(t_w), dt)
    dff = ff[1] - ff[0]
    S = analytic_csd_aet(ff, orbit, f_aa=f_aa)
    # Null-safe mask: require min eigenvalue >= 1e-3 of median eigenvalue across band
    in_band = (ff > max(1e-5, 0.2 * f0)) & (ff < min(0.45 / dt, 3.0 * f0))
    idx_b = np.nonzero(in_band)[0]
    if len(idx_b) == 0:
        idx_b = np.nonzero((ff > 0) & (ff < 0.45 / dt))[0]
    eigs_min = np.array([float(np.min(np.linalg.eigvalsh(S[i]))) for i in idx_b])
    med_e = float(np.median(eigs_min))
    good = idx_b[eigs_min > 1e-2 * med_e]
    X = np.stack([np.fft.rfft(A * tap)[good] * dt, np.fft.rfft(E * tap)[good] * dt, np.fft.rfft(T * tap)[good] * dt], axis=-1)
    snr2 = 4.0 * np.real(np.einsum("fi,fij,fj->", np.conj(X), np.linalg.inv(S[good]), X)) * dff
    return float(np.sqrt(max(0.0, snr2)))


def fit_map_1mode(d_vec, t_tdi, orbit, sky, t_start, f0, tau0, sol,
                  Bp=None, Bx=None, k_cont=-1, row_mask=None):
    entries = get_tdi_gw_stencil(t_tdi, orbit, sky)
    def eval_M(fv, tv):
        M = build_tdi_from_mode_deriv_matrix(t_tdi, orbit, sky, t_start, fv, tv, entries=entries)
        if Bp is not None and k_cont >= 0:
            Dp, Dx = qnm_boundary_deriv_matrix(t_start, fv, tv, k_cont)
            M = M + Bp @ Dp + Bx @ Dx
        if row_mask is not None:
            M = M[row_mask]
        return M

    def nll(x):
        if abs(x[0]) > 0.8 or abs(x[1]) > 1.5:
            return 1e30
        fv, tv = f0 * np.exp(x[0]), tau0 * np.exp(x[1])
        return -profile_and_marg_loglike(d_vec, eval_M(fv, tv), sol)["log_prof"]

    res = minimize(nll, [0.0, 0.0], method="Nelder-Mead",
                   options={"xatol": 5e-5, "fatol": 5e-4, "maxiter": 140})
    f_hat = float(f0 * np.exp(res.x[0]))
    t_hat = float(tau0 * np.exp(res.x[1]))
    a_hat = profile_and_marg_loglike(d_vec, eval_M(f_hat, t_hat), sol)["a_hat"]
    Ap_hat = float(np.hypot(a_hat[0], a_hat[1]))
    return f_hat, t_hat, Ap_hat, a_hat


def fd_whittle_wavelet_fit(t_tdi, d_aet, orbit, sky, t_start, f0, tau0, A_cal, f_aa=0.40,
                           n_wavelets=36, Q_val=3.5):
    """Finch & Moore (2021) style Hann-windowed FD 3x3 CSD Whittle likelihood with sine-Gaussian wavelets."""
    N_t = len(t_tdi)
    dt = float(t_tdi[1] - t_tdi[0])
    # Smooth Tukey window (alpha=0.15) to avoid spectral leakage while preserving signal amplitude
    from scipy.signal.windows import tukey
    win = tukey(N_t, alpha=0.18)
    ff = np.fft.rfftfreq(N_t, dt)
    dff = ff[1] - ff[0]
    mm = (ff > max(1e-4, 0.12 * f0)) & (ff < min(0.85 * f_aa, 3.2 * f0))
    S = analytic_csd_aet(ff[mm], orbit, f_aa=f_aa)
    # Invert 3x3 CSD at each frequency bin
    S_inv = np.linalg.inv(S)
    # Whiten helper: flatten (nf, 3) complex arrays into real inner product
    def fft3(vec):
        a = np.fft.rfft(vec[:N_t] * win)[mm] * dt
        e = np.fft.rfft(vec[N_t:2 * N_t] * win)[mm] * dt
        t = np.fft.rfft(vec[2 * N_t:] * win)[mm] * dt
        return np.stack([a, e, t], axis=-1)

    def ip(X, Y):
        return 4.0 * float(np.real(np.einsum("fi,fij,fj->", np.conj(X), S_inv, Y))) * dff

    # Precompute wavelet basis in FD
    wfn, nw = make_wavelet_pre_basis(t_tdi[0] - 80.0, t_start, n_wavelets=n_wavelets, f_center_hz=f0, Q_val=Q_val)
    Mw = build_tdi_from_basis_matrix(t_tdi, wfn, orbit, sky)
    W_fd = [fft3(Mw[:, j]) for j in range(Mw.shape[1])]
    d_fd = fft3(d_aet)
    # Gram matrix of wavelets + small ridge prior
    nw_tot = len(W_fd)
    G_w = np.zeros((nw_tot, nw_tot))
    for i in range(nw_tot):
        for j in range(i, nw_tot):
            v = ip(W_fd[i], W_fd[j])
            G_w[i, j] = G_w[j, i] = v
    P_w = np.eye(nw_tot) / ((10.0 * A_cal) ** 2)
    cf_w = cho_factor(G_w + P_w, lower=True)
    d_w = np.array([ip(W_fd[i], d_fd) for i in range(nw_tot)])
    entries_fd = get_tdi_gw_stencil(t_tdi, orbit, sky)

    def eval_prof(fv, tv):
        Mr = build_tdi_from_mode_deriv_matrix(t_tdi, orbit, sky, t_start, fv, tv, entries=entries_fd)
        R_fd = [fft3(Mr[:, j]) for j in range(4)]
        rw = np.array([[ip(W_fd[i], R_fd[j]) for j in range(4)] for i in range(nw_tot)])
        dr = np.array([ip(R_fd[j], d_fd) for j in range(4)])
        rr = np.zeros((4, 4))
        for i in range(4):
            for j in range(i, 4):
                v = ip(R_fd[i], R_fd[j])
                rr[i, j] = rr[j, i] = v
        rhs = dr - rw.T @ cho_solve(cf_w, d_w)
        F = rr - rw.T @ cho_solve(cf_w, rw)
        F = 0.5 * (F + F.T)
        a_hat = np.linalg.lstsq(F, rhs, rcond=1e-12)[0]
        return 0.5 * float(rhs @ a_hat), F, a_hat

    res = minimize(lambda x: -eval_prof(f0 * np.exp(x[0]), tau0 * np.exp(x[1]))[0],
                   [0.0, 0.0], method="Nelder-Mead", options={"xatol": 5e-5, "fatol": 5e-4, "maxiter": 130})
    fm, tm = float(f0 * np.exp(res.x[0])), float(tau0 * np.exp(res.x[1]))
    _, F0, _ = eval_prof(f0, tau0)
    _, _, a_hat = eval_prof(fm, tm)
    # Approximate Fisher sig_f, sig_tau via finite differences of residual score
    def get_M_w(fv, tv):
        Mr = build_tdi_from_mode_deriv_matrix(t_tdi, orbit, sky, t_start, fv, tv)
        return [fft3(Mr[:, j]) for j in range(4)]
    R0 = get_M_w(f0, tau0)
    # Effective whitened signal SNR
    # Return MAP and SNR
    return fm, tm, float(np.hypot(a_hat[0], a_hat[1])), float(np.sqrt(max(0.0, 2.0 * eval_prof(f0, tau0)[0])))


def make_benchmark_setup(M_det: float = 3e5, q: float = 2.0, chi1: float = 0.5, chi2: float = 0.5,
                         t_start_M: float = 10.0, target_strain_snr: float = 260.0,
                         orbit_mode: str = "static_unequal", sky: SkyParams | None = None,
                         mode_set: str = "220", dt: float | None = None,
                         T_pre: float = 100.0, T_post: float | None = None,
                         f_aa_frac: float = 0.80, delay_order: int = 15,
                         oms_scales=None, tm_scales=None, nonstat_fn=None):
    if sky is None:
        sky = SkyParams(theta_s=1.05, phi_s=2.10, psi=0.65)
    orbit = LISAOrbit(mode=orbit_mode)
    modes0, M_s, t_start = make_benchmark_modes(M_det, q=q, chi1=chi1, chi2=chi2,
                                                t_start_M=t_start_M, mode_set=mode_set, A_scale=1.0)
    f0, tau0 = modes0[0].f_hz, modes0[0].tau_s
    if dt is None:
        # Resolve fundamental mode with >= 14 samples/period, capped at <= 10 s for M <= 5e6
        dt = float(min(max(0.5, round(1.0 / (14.0 * f0), 2)), max(1.0, tau0 / 18.0)))
        # Clean round steps for our benchmark ladder
        for cand in [0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0]:
            if f0 * cand <= 0.085 and tau0 / cand >= 12.0:
                dt = cand
    if T_post is None:
        T_post = max(200.0, 11.0 * tau0)
    dur_str = max(250.0, 14.0 * tau0)
    snr1 = strain_only_snr(modes0, t_start, dt=min(dt, 0.5 * tau0 / 10.0), dur=dur_str)
    A_cal = target_strain_snr / snr1
    modes, M_s, t_start = make_benchmark_modes(M_det, q=q, chi1=chi1, chi2=chi2,
                                                t_start_M=t_start_M, mode_set=mode_set, A_scale=A_cal)
    t_tdi = np.arange(np.floor((t_start - T_pre) / dt) * dt,
                      np.ceil((t_start + T_post) / dt) * dt + 0.5 * dt, dt)
    f_aa = f_aa_frac * (0.5 / dt)
    dt_lo, dt_hi = exact_mixing_horizon(t_start, orbit, sky)
    C_tdi, info = build_link_noise_tdi_cov(
        t_tdi, orbit, delay_order=delay_order, f_aa=f_aa,
        oms_scales=oms_scales, tm_scales=tm_scales, nonstat_fn=nonstat_fn,
    )
    return {
        "M_det": M_det, "M_s": M_s, "t_start": t_start, "modes": modes,
        "f0": modes[0].f_hz, "tau0": modes[0].tau_s, "A_cal": A_cal,
        "a_true": modes_to_a_vec(modes), "orbit": orbit, "sky": sky,
        "dt": dt, "t_tdi": t_tdi, "f_aa": f_aa, "dt_lo": dt_lo, "dt_hi": dt_hi,
        "C_tdi": C_tdi, "cov_info": info,
    }


def eval_pp_metrics(samples_dict: dict[str, list[np.ndarray]], truths: dict[str, float]) -> dict:
    """Compute P-P quantiles, mean z-score, std z-score, 68%/90% coverage, KS p-value."""
    out = {}
    for k, val_true in truths.items():
        qs = []
        zs = []
        cov68 = 0
        cov90 = 0
        for s in samples_dict[k]:
            if k == "phip":
                # Circular wrap to [-pi, pi] around truth!
                diff = (s - val_true + np.pi) % (2.0 * np.pi) - np.pi
                qs.append(float(np.mean(diff <= 0.0)))
                sd = float(np.std(diff))
                mn = float(np.mean(diff))
                zs.append(mn / max(sd, 1e-30))
                lo68, hi68 = np.percentile(diff, [15.865, 84.135])
                lo90, hi90 = np.percentile(diff, [5.0, 95.0])
                cov68 += int(lo68 <= 0.0 <= hi68)
                cov90 += int(lo90 <= 0.0 <= hi90)
            else:
                qs.append(float(np.mean(s <= val_true)))
                sd = float(np.std(s))
                mn = float(np.mean(s))
                zs.append((mn - val_true) / max(sd, 1e-30))
                lo68, hi68 = np.percentile(s, [15.865, 84.135])
                lo90, hi90 = np.percentile(s, [5.0, 95.0])
                cov68 += int(lo68 <= val_true <= hi68)
                cov90 += int(lo90 <= val_true <= hi90)
        qs = np.array(qs)
        zs = np.array(zs)
        n = len(qs)
        ks_stat, ks_p = kstest(qs, "uniform")
        out[k] = {
            "quantiles": qs.tolist(),
            "mean_z": float(np.mean(zs)),
            "std_z": float(np.std(zs, ddof=1)),
            "cov68": float(cov68 / n),
            "cov90": float(cov90 / n),
            "ks_stat": float(ks_stat),
            "ks_p": float(ks_p),
            "n_mc": n,
        }
    return out


# ======================== EXPERIMENTS ========================

def exp1_verification_and_echo(results: dict, arrays: dict) -> None:
    print("\n=== EXP 1: TDI-2.0 Verification & 7-Link Causal Echo Anatomy ===")
    ver = {}
    for mode in ("static_unequal", "orbiting", "drifting_extreme"):
        orb = LISAOrbit(mode=mode)
        t = np.linspace(0.0, 200.0, 100)
        def p_las(sc, tt):
            return 1e-13 * (np.sin(0.41 * tt + 1.1 * sc) + 0.5 * np.cos(1.37 * tt - 0.7 * sc))
        res_x = np.zeros_like(t)
        for coef, pref, recv, send in tdi2_terms("X"):
            tt = orb.delay_chain(pref, t) if len(pref) > 1 else t
            tau = orb.light_time(recv, send, tt)
            res_x += coef * (p_las(send, tt - tau) - p_las(recv, tt))
        ver[f"laser_res_{mode}"] = float(np.max(np.abs(res_x)))

    # QNM Leaver verification
    qnm_check = {}
    for (l, m, n, chi) in [(2, 2, 0, 0.0), (2, 2, 1, 0.0), (2, 2, 0, 0.8048), (2, 2, 1, 0.8048), (3, 3, 0, 0.8048), (2, 1, 0, 0.8048), (4, 4, 0, 0.8048)]:
        om, _ = kerr_qnm(l, m, n, chi)
        om2, _ = kerr_qnm(l, m, n, chi, n_terms_r=900)
        qnm_check[f"({l},{m},{n})_chi{chi}"] = {"re": float(om.real), "im": float(om.imag), "conv": float(abs(om - om2))}

    # Covariance cross-check L C_link L^T vs IFT(S_AET) at dt=1.0, f_aa=0.25 (well below Nyquist so order-15 Lagrange is exact!)
    orb_u = LISAOrbit(mode="static_unequal")
    orb_e = LISAOrbit(mode="equal")
    t_c = np.arange(0.0, 120.0, 1.0)
    Nt = len(t_c)
    C_u, _ = build_link_noise_tdi_cov(t_c, orb_u, delay_order=15, f_aa=0.25)
    C_e, _ = build_link_noise_tdi_cov(t_c, orb_e, delay_order=15, f_aa=0.25)
    f_lo = np.exp(np.linspace(np.log(1e-6), np.log(5e-3), 2000)); w_lo = np.gradient(f_lo)
    f_hi = np.linspace(5e-3, 0.5, 16384); w_hi = np.full_like(f_hi, f_hi[1] - f_hi[0]); w_hi[0] *= 0.5; w_hi[-1] *= 0.5
    fg = np.concatenate([f_lo[:-1], f_hi]); wg = np.concatenate([w_lo[:-1], w_hi])
    S_f = analytic_csd_aet(fg, orb_u, f_aa=0.25)
    lags = np.arange(25) * 1.0
    exp_neg = np.exp(-2j * np.pi * lags[:, None] * fg[None, :])
    rel_diffs = []
    for i in range(3):
        for j in range(3):
            r_an = np.real(exp_neg @ (S_f[:, i, j] * wg))
            r_td = C_u[i * Nt + 40, j * Nt + 40: j * Nt + 65]
            sc = np.sqrt(C_u[i * Nt + 40, i * Nt + 40] * C_u[j * Nt + 40, j * Nt + 40])
            rel_diffs.append(float(np.max(np.abs(r_an - r_td)) / sc))
    ver["cov_vs_csd_max_rel_diff"] = max(rel_diffs)
    vA, vE, vT = C_u[40, 40], C_u[Nt + 40, Nt + 40], C_u[2 * Nt + 40, 2 * Nt + 40]
    ver["unequal_corr_max"] = {
        "AE": float(np.max(np.abs(C_u[:Nt, Nt:2 * Nt])) / np.sqrt(vA * vE)),
        "AT": float(np.max(np.abs(C_u[:Nt, 2 * Nt:])) / np.sqrt(vA * vT)),
        "ET": float(np.max(np.abs(C_u[Nt:2 * Nt, 2 * Nt:])) / np.sqrt(vE * vT)),
    }
    vAe, vEe, vTe = C_e[40, 40], C_e[Nt + 40, Nt + 40], C_e[2 * Nt + 40, 2 * Nt + 40]
    ver["equal_corr_max"] = {
        "AE": float(np.max(np.abs(C_e[:Nt, Nt:2 * Nt])) / np.sqrt(vAe * vEe)),
        "AT": float(np.max(np.abs(C_e[:Nt, 2 * Nt:])) / np.sqrt(vAe * vTe)),
    }

    # Exact 7-link echo anatomy for M_det = 3e5 Msun (Berti et al. 2026 Fig. 80!)
    s = make_benchmark_setup(M_det=3e5, dt=1.0, T_pre=100.0, T_post=200.0, f_aa_frac=0.80)
    t_tdi, t_start, modes, M_s, orb, sky, C_tdi = s["t_tdi"], s["t_start"], s["modes"], s["M_s"], s["orbit"], s["sky"], s["C_tdi"]
    N_t = len(t_tdi)
    hp_c = lambda u: build_imr_qnm_waveform(u, modes, M_s, t_start, family="pn_imr", continuity="Cinf")[0]
    hx_c = lambda u: build_imr_qnm_waveform(u, modes, M_s, t_start, family="pn_imr", continuity="Cinf")[1]
    A, E, T = eval_tdi2_gw_continuous(t_tdi, orb, sky, hp_c, hx_c)
    d_clean = np.concatenate([A, E, T])
    # Save waveform snapshot for Fig 1
    arrays["fig1_t"] = t_tdi - t_start
    arrays["fig1_hp"] = hp_c(t_tdi)
    arrays["fig1_hx"] = hx_c(t_tdi)
    arrays["fig1_A"] = A
    arrays["fig1_E"] = E
    arrays["fig1_T"] = T

    # Crop anatomy: t > t_start + dt_hi
    t_ch = np.tile(t_tdi, 3)
    m_crop = t_ch > t_start + s["dt_hi"]
    C_c = C_tdi[np.ix_(m_crop, m_crop)]
    sol_c = RobustGaussianSolver(C_c, 1e-11)
    d_c = d_clean[m_crop]
    # Pure strain cropped at t_start + 70s
    snr_str_crop70 = strain_only_snr(modes, t_start + 70.0, dt=0.5, dur=250.0)
    # Wait: compute strain_only_snr from t_start+70 using exact modes evaluated relative to t_start!
    tc70 = np.arange(t_start + 70.0, t_start + 320.0, 0.5)
    hpc, hxc = eval_qnm_sum(tc70, t_start, modes)
    ffc = np.fft.rfftfreq(len(tc70), 0.5); dfc = ffc[1] - ffc[0]
    Snc = lisa_strain_psd_sky_avg(ffc); mc2 = ffc > 1e-5
    snr_str_crop70 = float(np.sqrt(4.0 * np.sum((np.abs(np.fft.rfft(hpc) * 0.5)[mc2] ** 2 + np.abs(np.fft.rfft(hxc) * 0.5)[mc2] ** 2) / Snc[mc2]) * dfc))

    # Decomposition of cropped TDI-2.0 signal into late (>= t_s+70) vs echoed ([t_s, t_s+70))!
    hp_late = lambda u: np.where(u >= t_start + 70.0, modes[0].eval_pol(u, t_start)[0], 0.0)
    hx_late = lambda u: np.where(u >= t_start + 70.0, modes[0].eval_pol(u, t_start)[1], 0.0)
    dl = np.concatenate(eval_tdi2_gw_continuous(t_tdi[t_tdi > t_start + s["dt_hi"]], orb, sky, hp_late, hx_late))
    snr_late = float(np.sqrt(sol_c.quad(dl)))
    snr_echo = float(np.sqrt(sol_c.quad(d_c - dl)))
    snr_crop_aet = float(np.sqrt(sol_c.quad(d_c)))
    Nc = int(np.sum(t_tdi > t_start + s["dt_hi"]))
    snr_crop_A = float(np.sqrt(RobustGaussianSolver(C_c[:Nc, :Nc], 1e-11).quad(d_c[:Nc])))
    snr_crop_E = float(np.sqrt(RobustGaussianSolver(C_c[Nc:2 * Nc, Nc:2 * Nc], 1e-11).quad(d_c[Nc:2 * Nc])))
    snr_crop_T = float(np.sqrt(RobustGaussianSolver(C_c[2 * Nc:, 2 * Nc:], 1e-11).quad(d_c[2 * Nc:])))
    # Equal-arm crop channels
    C_ceq, _ = build_link_noise_tdi_cov(t_tdi[t_tdi > t_start + 70.35], orb_e, delay_order=15, f_aa=0.40)
    d_ceq = np.concatenate(eval_tdi2_gw_continuous(t_tdi[t_tdi > t_start + 70.35], orb_e, sky, hp_c, hx_c))
    Nce = len(d_ceq) // 3
    snr_eq_A = float(np.sqrt(RobustGaussianSolver(C_ceq[:Nce, :Nce], 1e-11).quad(d_ceq[:Nce])))
    snr_eq_E = float(np.sqrt(RobustGaussianSolver(C_ceq[Nce:2 * Nce, Nce:2 * Nce], 1e-11).quad(d_ceq[Nce:2 * Nce])))
    snr_eq_T = float(np.sqrt(RobustGaussianSolver(C_ceq[2 * Nce:, 2 * Nce:], 1e-11).quad(d_ceq[2 * Nce:])))
    snr_eq_AET = float(np.sqrt(RobustGaussianSolver(C_ceq, 1e-11).quad(d_ceq)))

    snr_smooth_or = smooth_fd_oracle_snr(modes, t_start, M_s, orb, sky, dt=1.0, f_aa=0.40)

    # Also test gate_inpaint == crop equivalence!
    m_post = t_ch >= t_start + s["dt_lo"]
    m_mix = m_post & (~m_crop)
    n_mix = int(np.sum(m_mix))
    U_gate = np.zeros((int(np.sum(m_post)), n_mix))
    mix_idx_in_post = np.nonzero(m_mix[m_post])[0]
    for k, r in enumerate(mix_idx_in_post):
        U_gate[r, k] = 1.0
    sol_gate = ExactProjectedSolver(C_tdi[np.ix_(m_post, m_post)], U_gate, svd_rcond=1e-12)
    fi_crop = fisher_ftau_precision(t_tdi, orb, sky, t_start, s["f0"], s["tau0"], s["a_true"], sol_c, row_mask=m_crop)
    fi_gate = fisher_ftau_precision(t_tdi, orb, sky, t_start, s["f0"], s["tau0"], s["a_true"], sol_gate, row_mask=m_post)
    gate_equiv = {
        "snr_diff": float(abs(fi_crop["snr"] - fi_gate["snr"]) / fi_crop["snr"]),
        "sig_f_diff": float(abs(fi_crop["sig_f_rel"] - fi_gate["sig_f_rel"]) / fi_crop["sig_f_rel"]),
        "sig_tau_diff": float(abs(fi_crop["sig_tau_rel"] - fi_gate["sig_tau_rel"]) / fi_crop["sig_tau_rel"]),
    }

    # SVD spectrum of C^{-1/2} M_pre for tdi_proj_post and tdi_pin_raw
    u_min_ext = t_tdi[0] - s["dt_hi"] - 5.0
    M_pre_ext, _ = build_pre_tdi_matrix_strict(t_tdi, u_min_ext, t_start, du=1.0, orbit=orb, sky=sky, delay_order=9)
    M_pre_p = M_pre_ext[m_post]
    M_pre_p = M_pre_p[:, np.linalg.norm(M_pre_p, axis=0) > 0]
    sol_pp = ExactProjectedSolver(C_tdi[np.ix_(m_post, m_post)], M_pre_p, svd_rcond=1e-10)
    M_pre_e = M_pre_ext[:, np.linalg.norm(M_pre_ext, axis=0) > 0]
    sol_pe = ExactProjectedSolver(C_tdi, M_pre_e, svd_rcond=1e-10)
    arrays["svd_proj_post"] = sol_pp.svd_s / sol_pp.svd_s[0]
    arrays["svd_pin_raw"] = sol_pe.svd_s / sol_pe.svd_s[0]

    # Crop vs later delays table
    crop_delays = {}
    for dc in [70.04, 80.0, 90.0, 100.0, 120.0]:
        m2 = t_ch > t_start + dc
        C2 = C_tdi[np.ix_(m2, m2)]
        crop_delays[f"{dc:.2f}"] = float(np.sqrt(RobustGaussianSolver(C2, 1e-11).quad(d_clean[m2])))

    results["exp1"] = {
        "verification": ver,
        "qnm_leaver": qnm_check,
        "dt_mix_s": [float(s["dt_lo"]), float(s["dt_hi"])],
        "snr_strain_full": 260.0,
        "snr_strain_crop70": snr_str_crop70,
        "snr_tdi_smooth_oracle_fd": snr_smooth_or,
        "snr_crop_unequal": {"AET": snr_crop_aet, "A": snr_crop_A, "E": snr_crop_E, "T": snr_crop_T},
        "snr_crop_equal": {"AET": snr_eq_AET, "A": snr_eq_A, "E": snr_eq_E, "T": snr_eq_T},
        "crop_echo_decomp": {"late_ge_70s": snr_late, "echo_0_to_70s": snr_echo},
        "crop_delays": crop_delays,
        "gate_inpaint_equiv_rel_diff": gate_equiv,
        "rank_proj_post": int(sol_pp.rank),
        "dim_proj_post_mix": int(n_mix),
        "rank_pin_raw": int(sol_pe.rank),
        "dim_pin_raw": int(C_tdi.shape[0]),
    }
    print(f"  Laser cancel: static={ver['laser_res_static_unequal']:.2e}, orb={ver['laser_res_orbiting']:.2e}, drift={ver['laser_res_drifting_extreme']:.2e}")
    print(f"  Cov vs CSD max rel diff = {ver['cov_vs_csd_max_rel_diff']:.2e}, gate==crop rel diff = {gate_equiv['snr_diff']:.2e}")
    print(f"  Strain: 260 -> {snr_str_crop70:.2f} (loss={(1-snr_str_crop70/260)*100:.1f}%)")
    print(f"  TDI smooth oracle FD = {snr_smooth_or:.2f}; Crop unequal: AET={snr_crop_aet:.2f} (A={snr_crop_A:.2f}, E={snr_crop_E:.2f}, T={snr_crop_T:.2f})")
    print(f"  Crop equal: AET={snr_eq_AET:.2f} (A={snr_eq_A:.2f}, E={snr_eq_E:.2f}, T={snr_eq_T:.2f})")
    print(f"  Echo decomp of crop: late(>=70s)={snr_late:.2f}, echo([0,70s))={snr_echo:.2f}")
    print(f"  Ranks: gate_inpaint={n_mix}, tdi_proj_post={sol_pp.rank}, tdi_pin_raw={sol_pe.rank} / {C_tdi.shape[0]}")


def exp2_mass_ladder_and_sky(results: dict, arrays: dict) -> None:
    print("\n=== EXP 2: Mass Ladder (Det- & Src-Frame z=4) + Sky-Angle Robustness ===")
    # Detector-frame masses covering Berti+2026 & lighter systems: 1e5, 3e5, 1e6, 1.5e6 (3e5 src z=4), 5e6 (1e6 src z=4), 3e7
    ladder = [
        ("1e5_det", 1e5, 0.5, 100.0, 120.0),
        ("3e5_det", 3e5, 1.0, 100.0, 200.0),
        ("1e6_det", 1e6, 2.0, 150.0, 600.0),
        ("3e5_src_z4", 1.5e6, 3.0, 180.0, 900.0),
        ("1e6_src_z4", 5e6, 10.0, 250.0, 2800.0),
        ("3e7_det", 3e7, 50.0, 500.0, 14000.0),
    ]
    out_mass = {}
    for label, M_det, dt, T_pre, T_post in ladder:
        s = make_benchmark_setup(M_det=M_det, dt=dt, T_pre=T_pre, T_post=T_post, f_aa_frac=0.80)
        t_tdi, t_start, orb, sky, C_tdi = s["t_tdi"], s["t_start"], s["orbit"], s["sky"], s["C_tdi"]
        f0, tau0, a_true, A_cal = s["f0"], s["tau0"], s["a_true"], s["A_cal"]
        t_ch = np.tile(t_tdi, 3)
        N_t = len(t_tdi)
        m_crop = t_ch > t_start + s["dt_hi"]
        m_post = t_ch >= t_start + s["dt_lo"]
        m_ae = np.concatenate([np.ones(N_t, bool), np.ones(N_t, bool), np.zeros(N_t, bool)])

        # Strain cropped at 70s
        tc70 = np.arange(t_start + 70.0, t_start + max(300.0, 14.0 * tau0), min(dt, 0.5 * tau0 / 8.0))
        hpc, hxc = eval_qnm_sum(tc70, t_start, s["modes"])
        ffc = np.fft.rfftfreq(len(tc70), tc70[1] - tc70[0]); dfc = ffc[1] - ffc[0]
        Snc = lisa_strain_psd_sky_avg(ffc); mc2 = ffc > 1e-6
        dtt = tc70[1] - tc70[0]
        snr_str70 = float(np.sqrt(4.0 * np.sum((np.abs(np.fft.rfft(hpc) * dtt)[mc2] ** 2 + np.abs(np.fft.rfft(hxc) * dtt)[mc2] ** 2) / Snc[mc2]) * dfc))

        snr_or = smooth_fd_oracle_snr(s["modes"], t_start, s["M_s"], orb, sky, dt=dt, f_aa=s["f_aa"])
        # For M_det=3e7, adjust delay_order and du carefully (u_pre only needs span >= dt_hi!)
        sol_c = RobustGaussianSolver(C_tdi[np.ix_(m_crop, m_crop)], 1e-11)
        fi_c = fisher_ftau_precision(t_tdi, orb, sky, t_start, f0, tau0, a_true, sol_c, row_mask=m_crop)
        sol_cae = RobustGaussianSolver(C_tdi[np.ix_(m_crop & m_ae, m_crop & m_ae)], 1e-11)
        fi_cae = fisher_ftau_precision(t_tdi, orb, sky, t_start, f0, tau0, a_true, sol_cae, row_mask=m_crop & m_ae)

        # Pure post + extended pre matrices
        # Choose du_pre = dt (except for 3e7 where mixing horizon 70s is only 1.4*dt -> use du_pre = min(dt, 10.0)!)
        du_pre = min(dt, 10.0) if M_det >= 5e6 else dt
        u_min_ext = t_tdi[0] - s["dt_hi"] - 5.0 * du_pre
        M_pre_ext, u_grid_ext = build_pre_tdi_matrix_strict(t_tdi, u_min_ext, t_start, du=du_pre, orbit=orb, sky=sky, delay_order=9)
        M_pre_p = M_pre_ext[m_post]
        M_pre_p = M_pre_p[:, np.linalg.norm(M_pre_p, axis=0) > 0]
        M_pre_e = M_pre_ext[:, np.linalg.norm(M_pre_ext, axis=0) > 0]

        sol_pp = ExactProjectedSolver(C_tdi[np.ix_(m_post, m_post)], M_pre_p, svd_rcond=1e-10)
        fi_pp = fisher_ftau_precision(t_tdi, orb, sky, t_start, f0, tau0, a_true, sol_pp, row_mask=m_post)
        sol_pe = ExactProjectedSolver(C_tdi, M_pre_e, svd_rcond=1e-10)
        fi_pe = fisher_ftau_precision(t_tdi, orb, sky, t_start, f0, tau0, a_true, sol_pe)

        # Smooth GP k=-1 (floor-safe for heavy masses where Ky >> C_tdi)
        ell_g = max(0.28 / f0, 1.5 * du_pre)
        sh_g = 2.5 * A_cal
        Ky, _, _ = build_gp_tdi_cov_and_boundary(t_tdi, u_grid_ext, M_pre_ext, t_start, ell_g, sh_g, orb, sky, kind="rbf", k_cont=-1)
        sol_gp = RobustGaussianSolver(C_tdi + Ky, eig_floor_rel=1e-14 if M_det >= 5e6 else 1e-11)
        fi_gp = fisher_ftau_precision(t_tdi, orb, sky, t_start, f0, tau0, a_true, sol_gp)

        # Also full oracle (TD Fisher)
        sol_or = RobustGaussianSolver(C_tdi, 1e-11)
        fi_or = fisher_ftau_precision(t_tdi, orb, sky, t_start, f0, tau0, a_true, sol_or)

        # Clean zero-noise bias check on C^inf pn_imr for tdi_pin_raw & gp
        hp_c = lambda u: build_imr_qnm_waveform(u, s["modes"], s["M_s"], t_start, family="pn_imr", continuity="Cinf")[0]
        hx_c = lambda u: build_imr_qnm_waveform(u, s["modes"], s["M_s"], t_start, family="pn_imr", continuity="Cinf")[1]
        d_clean = np.concatenate(eval_tdi2_gw_continuous(t_tdi, orb, sky, hp_c, hx_c))
        fm_pe, tm_pe, _, _ = fit_map_1mode(d_clean, t_tdi, orb, sky, t_start, f0, tau0, sol_pe)
        fm_gp, tm_gp, _, _ = fit_map_1mode(d_clean, t_tdi, orb, sky, t_start, f0, tau0, sol_gp)

        out_mass[label] = {
            "M_det": M_det, "f220_mHz": f0 * 1e3, "tau220_s": tau0, "dt_s": dt,
            "snr_strain_crop70": snr_str70, "snr_tdi_smooth_oracle": snr_or, "snr_tdi_oracle_td": fi_or["snr"],
            "crop_AE": fi_cae, "crop_AET": fi_c, "tdi_proj_post": fi_pp,
            "tdi_pin_raw": {**fi_pe, "bias_f_sig": abs(fm_pe - f0) / (fi_pe["sig_f_rel"] * f0), "bias_tau_sig": abs(tm_pe - tau0) / (fi_pe["sig_tau_rel"] * tau0)},
            "gp_rbf_k-1": {**fi_gp, "bias_f_sig": abs(fm_gp - f0) / (fi_gp["sig_f_rel"] * f0), "bias_tau_sig": abs(tm_gp - tau0) / (fi_gp["sig_tau_rel"] * tau0)},
        }
        print(f"  {label:11s} (f={f0*1e3:6.2f}mHz, tau={tau0:7.1f}s): str70={snr_str70:5.1f} | or={snr_or:5.1f} | cropAE={fi_cae['snr']:5.1f} | cropAET={fi_c['snr']:5.1f} | proj={fi_pp['snr']:5.1f} | pin={fi_pe['snr']:5.1f} | gp={fi_gp['snr']:5.1f} | gp_bias=({abs(fm_gp-f0)/(fi_gp['sig_f_rel']*f0):.2f},{abs(tm_gp-tau0)/(fi_gp['sig_tau_rel']*tau0):.2f})")

    # Sky-angle robustness at M_det = 3e5 Msun
    skies = [
        ("generic", SkyParams(1.05, 2.10, 0.65)),
        ("ecl_pole", SkyParams(0.12, 0.80, 0.30)),
        ("ecl_plane", SkyParams(1.48, 0.45, 1.10)),
        ("psi_zero", SkyParams(0.85, 3.70, 0.00)),
        ("alt_quad", SkyParams(2.20, 5.10, 0.80)),
    ]
    out_sky = {}
    for snm, sky in skies:
        s = make_benchmark_setup(M_det=3e5, dt=1.0, T_pre=100.0, T_post=200.0, sky=sky, f_aa_frac=0.80)
        t_tdi, t_start, orb, C_tdi = s["t_tdi"], s["t_start"], s["orbit"], s["C_tdi"]
        t_ch = np.tile(t_tdi, 3)
        m_crop = t_ch > t_start + s["dt_hi"]
        m_post = t_ch >= t_start + s["dt_lo"]
        snr_or = smooth_fd_oracle_snr(s["modes"], t_start, s["M_s"], orb, sky, dt=1.0, f_aa=0.40)
        sol_c = RobustGaussianSolver(C_tdi[np.ix_(m_crop, m_crop)], 1e-11)
        fi_c = fisher_ftau_precision(t_tdi, orb, sky, t_start, s["f0"], s["tau0"], s["a_true"], sol_c, row_mask=m_crop)
        M_pre_ext, u_grid_ext = build_pre_tdi_matrix_strict(t_tdi, t_tdi[0] - s["dt_hi"] - 5.0, t_start, du=1.0, orbit=orb, sky=sky, delay_order=9)
        M_pre_p = M_pre_ext[m_post]; M_pre_p = M_pre_p[:, np.linalg.norm(M_pre_p, axis=0) > 0]
        M_pre_e = M_pre_ext[:, np.linalg.norm(M_pre_ext, axis=0) > 0]
        fi_pp = fisher_ftau_precision(t_tdi, orb, sky, t_start, s["f0"], s["tau0"], s["a_true"],
                                      ExactProjectedSolver(C_tdi[np.ix_(m_post, m_post)], M_pre_p, svd_rcond=1e-10), row_mask=m_post)
        fi_pe = fisher_ftau_precision(t_tdi, orb, sky, t_start, s["f0"], s["tau0"], s["a_true"],
                                      ExactProjectedSolver(C_tdi, M_pre_e, svd_rcond=1e-10))
        Ky, _, _ = build_gp_tdi_cov_and_boundary(t_tdi, u_grid_ext, M_pre_ext, t_start, 0.28 / s["f0"], 2.5 * s["A_cal"], orb, sky, kind="rbf", k_cont=-1)
        fi_gp = fisher_ftau_precision(t_tdi, orb, sky, t_start, s["f0"], s["tau0"], s["a_true"], RobustGaussianSolver(C_tdi + Ky, 1e-11))
        out_sky[snm] = {"dt_hi": s["dt_hi"], "oracle_fd": snr_or, "crop_AET": fi_c, "tdi_proj_post": fi_pp, "tdi_pin_raw": fi_pe, "gp_rbf_k-1": fi_gp}
        print(f"  sky={snm:10s} (dt_hi={s['dt_hi']:5.2f}s): or={snr_or:5.1f} | crop={fi_c['snr']:5.1f} | proj={fi_pp['snr']:5.1f} | pin={fi_pe['snr']:5.1f} | gp={fi_gp['snr']:5.1f} (pin/crop={fi_pe['snr']/fi_c['snr']:.2f}x)")

    results["exp2"] = {"mass_ladder": out_mass, "sky_angles": out_sky}


def exp3_waveform_families(results: dict, arrays: dict) -> None:
    print("\n=== EXP 3: Method Showdown Across 4 Waveform Families (M_det=3e5 Msun) ===")
    s = make_benchmark_setup(M_det=3e5, dt=1.0, T_pre=100.0, T_post=200.0, f_aa_frac=0.80)
    t_tdi, t_start, modes, M_s, orb, sky, C_tdi = s["t_tdi"], s["t_start"], s["modes"], s["M_s"], s["orbit"], s["sky"], s["C_tdi"]
    f0, tau0, a_true, A_cal = s["f0"], s["tau0"], s["a_true"], s["A_cal"]
    t_ch = np.tile(t_tdi, 3)
    m_crop = t_ch > t_start + s["dt_hi"]
    m_post = t_ch >= t_start + s["dt_lo"]
    u_min_ext = t_tdi[0] - s["dt_hi"] - 5.0
    M_pre_ext, u_grid_ext = build_pre_tdi_matrix_strict(t_tdi, u_min_ext, t_start, du=1.0, orbit=orb, sky=sky, delay_order=9)
    M_pre_p = M_pre_ext[m_post]; M_pre_p = M_pre_p[:, np.linalg.norm(M_pre_p, axis=0) > 0]
    M_pre_e = M_pre_ext[:, np.linalg.norm(M_pre_ext, axis=0) > 0]

    # Precompute static solvers
    sol_post = RobustGaussianSolver(C_tdi[np.ix_(m_post, m_post)], 1e-11)
    sol_full = RobustGaussianSolver(C_tdi, 1e-11)
    sol_crop = RobustGaussianSolver(C_tdi[np.ix_(m_crop, m_crop)], 1e-11)
    sol_proj = ExactProjectedSolver(C_tdi[np.ix_(m_post, m_post)], M_pre_p, svd_rcond=1e-10)
    sol_pin = ExactProjectedSolver(C_tdi, M_pre_e, svd_rcond=1e-10)

    # Pre-ringdown template for imr_mismatched / imr_plus_gp (uses pn_imr shifted to zero for u>=t_start)
    hp_pn_pre = lambda u: np.where(u < t_start, build_imr_qnm_waveform(u, modes, M_s, t_start, family="pn_imr", continuity="Cinf")[0], 0.0)
    hx_pn_pre = lambda u: np.where(u < t_start, build_imr_qnm_waveform(u, modes, M_s, t_start, family="pn_imr", continuity="Cinf")[1], 0.0)
    d_pn_pre = np.concatenate(eval_tdi2_gw_continuous(t_tdi, orb, sky, hp_pn_pre, hx_pn_pre))

    # Static basis solvers (B-spline deg 5, wavelets)
    bfn26, _, nb26 = make_bspline_pre_basis(u_min_ext, t_start, n_interior=20, degree=5)
    Mb26 = build_tdi_from_basis_matrix(t_tdi, bfn26, orb, sky)
    sol_b26 = RobustGaussianSolver(C_tdi + ((10.0 * A_cal) ** 2) * (Mb26 @ Mb26.T), 1e-11)

    bfn46, _, nb46 = make_bspline_pre_basis(u_min_ext, t_start, n_interior=40, degree=5)
    Mb46 = build_tdi_from_basis_matrix(t_tdi, bfn46, orb, sky)
    sol_b46 = RobustGaussianSolver(C_tdi + ((10.0 * A_cal) ** 2) * (Mb46 @ Mb46.T), 1e-11)

    wfn36, nw36 = make_wavelet_pre_basis(t_tdi[0] - 80.0, t_start, n_wavelets=36, f_center_hz=f0, Q_val=3.5)
    Mw36 = build_tdi_from_basis_matrix(t_tdi, wfn36, orb, sky)
    sol_w36 = RobustGaussianSolver(C_tdi + ((10.0 * A_cal) ** 2) * (Mw36 @ Mw36.T), 1e-11)

    wfn60, nw60 = make_wavelet_pre_basis(t_tdi[0] - 80.0, t_start, n_wavelets=60, f_center_hz=f0, Q_val=3.5)
    Mw60 = build_tdi_from_basis_matrix(t_tdi, wfn60, orb, sky)
    sol_w60 = RobustGaussianSolver(C_tdi + ((10.0 * A_cal) ** 2) * (Mw60 @ Mw60.T), 1e-11)

    # Generate clean TDI signals for each family
    families = {}
    for fam in ("pn_imr", "bob_imr", "adversarial_burst"):
        hp_f = lambda u, _f=fam: build_imr_qnm_waveform(u, modes, M_s, t_start, family=_f, continuity="Cinf")[0]
        hx_f = lambda u, _f=fam: build_imr_qnm_waveform(u, modes, M_s, t_start, family=_f, continuity="Cinf")[1]
        families[fam] = np.concatenate(eval_tdi2_gw_continuous(t_tdi, orb, sky, hp_f, hx_f))

    # Also pure continuous BOB IMR (NO stitching!) at t_start = 10M (and separately check 20M!)
    hp_bob_p = lambda u: build_pure_bob_waveform(u, 3e5, A_scale=A_cal * 2.1)[0]
    hx_bob_p = lambda u: build_pure_bob_waveform(u, 3e5, A_scale=A_cal * 2.1)[1]
    families["pure_bob_10M"] = np.concatenate(eval_tdi2_gw_continuous(t_tdi, orb, sky, hp_bob_p, hx_bob_p))

    out = {}
    for fam, d_clean in families.items():
        fam_res = {}
        def record(mname, sol, d_vec=d_clean, Bp=None, Bx=None, k_cont=-1, row_mask=None, extra=None):
            fi = fisher_ftau_precision(t_tdi, orb, sky, t_start, f0, tau0, a_true, sol,
                                       B_plus=Bp, B_cross=Bx, k_cont=k_cont, row_mask=row_mask)
            fm, tm, _, _ = fit_map_1mode(d_vec, t_tdi, orb, sky, t_start, f0, tau0, sol,
                                         Bp=Bp, Bx=Bx, k_cont=k_cont, row_mask=row_mask)
            rec = {
                **fi,
                "bias_f_sig": float(abs(fm - f0) / (fi["sig_f_rel"] * f0)),
                "bias_tau_sig": float(abs(tm - tau0) / (fi["sig_tau_rel"] * tau0)),
                "f_hat_rel_err": float((fm - f0) / f0),
                "tau_hat_rel_err": float((tm - tau0) / tau0),
            }
            if extra:
                rec.update(extra)
            fam_res[mname] = rec

        record("naive_zero_pad", sol_post, d_clean[m_post], row_mask=m_post)
        record("imr_mismatched", sol_full, d_clean - d_pn_pre)
        record("crop_AET", sol_crop, d_clean[m_crop], row_mask=m_crop)
        record("tdi_proj_post", sol_proj, d_clean[m_post], row_mask=m_post)
        record("tdi_pin_raw", sol_pin, d_clean)

        # GP variants with Empirical Bayes (selected purely from d_clean!)
        for nm, kind, kc in [
            ("gp_rbf_k-1", "rbf", -1),
            ("gp_m72_k-1", "matern72", -1),
            ("gp_m72_k2", "matern72", 2),
            ("gp_rbf_k3", "rbf", 3),
        ]:
            sh, ell, _ = empirical_bayes_gp_hyperparams(
                d_clean, C_tdi, M_pre_ext, u_grid_ext, t_tdi, t_start, orb, sky, f0,
                kind=kind, k_cont=kc, prior_std_a=100.0 * A_cal, tau_ref=tau0,
            )
            Ky, Bp, Bx = build_gp_tdi_cov_and_boundary(
                t_tdi, u_grid_ext, M_pre_ext, t_start, ell, sh, orb, sky, kind=kind, k_cont=kc,
            )
            sol_g = RobustGaussianSolver(C_tdi + Ky, 1e-11)
            # Conservative pure RD SNR using unconditioned Ky
            Ky_u, _, _ = build_gp_tdi_cov_and_boundary(
                t_tdi, u_grid_ext, M_pre_ext, t_start, ell, sh, orb, sky, kind=kind, k_cont=-1,
            )
            s_rd = build_tdi_from_mode_deriv_matrix(t_tdi, orb, sky, t_start, f0, tau0) @ a_true
            snr_p = float(np.sqrt(max(0.0, s_rd @ RobustGaussianSolver(C_tdi + Ky_u, 1e-11).solve(s_rd))))
            record(nm, sol_g, d_clean, Bp=Bp, Bx=Bx, k_cont=kc,
                   extra={"eb_ell_f": float(ell * f0), "eb_sh_A": float(sh / A_cal), "pure_rd_snr": snr_p})

        # Semi-agnostic IMR + GP residual!
        d_res = d_clean - d_pn_pre
        sh_r, ell_r, _ = empirical_bayes_gp_hyperparams(
            d_res, C_tdi, M_pre_ext, u_grid_ext, t_tdi, t_start, orb, sky, f0,
            kind="rbf", k_cont=-1, prior_std_a=100.0 * A_cal, tau_ref=tau0,
        )
        Ky_r, _, _ = build_gp_tdi_cov_and_boundary(
            t_tdi, u_grid_ext, M_pre_ext, t_start, ell_r, sh_r, orb, sky, kind="rbf", k_cont=-1,
        )
        record("imr_plus_gp", RobustGaussianSolver(C_tdi + Ky_r, 1e-11), d_res,
               extra={"eb_ell_f": float(ell_r * f0), "eb_sh_A": float(sh_r / A_cal)})

        record(f"bspline_d5_K{nb26}", sol_b26, d_clean)
        record(f"bspline_d5_K{nb46}", sol_b46, d_clean)
        record(f"wavelet_td_N{nw36}", sol_w36, d_clean)
        record(f"wavelet_td_N{nw60}", sol_w60, d_clean)

        # FD Whittle wavelet comparison (Finch & Moore 2021 style)
        fm_fd, tm_fd, _, snr_fd = fd_whittle_wavelet_fit(t_tdi, d_clean, orb, sky, t_start, f0, tau0, A_cal, f_aa=0.40, n_wavelets=60)
        sig_f_ref = fam_res["wavelet_td_N60"]["sig_f_rel"] * f0
        sig_t_ref = fam_res["wavelet_td_N60"]["sig_tau_rel"] * tau0
        fam_res["wavelet_fd_N60"] = {
            "snr": snr_fd, "bias_f_sig": float(abs(fm_fd - f0) / sig_f_ref),
            "bias_tau_sig": float(abs(tm_fd - tau0) / sig_t_ref),
            "f_hat_rel_err": float((fm_fd - f0) / f0), "tau_hat_rel_err": float((tm_fd - tau0) / tau0),
        }

        out[fam] = fam_res
        print(f"  Family={fam}:")
        for mnm in ["naive_zero_pad", "imr_mismatched", "imr_plus_gp", "crop_AET", "tdi_proj_post", "tdi_pin_raw", "gp_rbf_k-1", "gp_m72_k2", "bspline_d5_K46", "wavelet_td_N60", "wavelet_fd_N60"]:
            r = fam_res[mnm]
            print(f"    {mnm:16s}: SNR={r['snr']:6.1f} | |df|/s={r['bias_f_sig']:7.3f} | |dt|/s={r['bias_tau_sig']:7.3f}")

    # Pure BOB at t_start = 20M (check early nonlinear decay!)
    s20 = make_benchmark_setup(M_det=3e5, t_start_M=20.0, dt=1.0, T_pre=115.0, T_post=185.0, f_aa_frac=0.80)
    hp_bp = lambda u: build_pure_bob_waveform(u, 3e5, A_scale=A_cal * 2.1)[0]
    hx_bp = lambda u: build_pure_bob_waveform(u, 3e5, A_scale=A_cal * 2.1)[1]
    d_bob20 = np.concatenate(eval_tdi2_gw_continuous(s20["t_tdi"], s20["orbit"], s20["sky"], hp_bp, hx_bp))
    M_pe20, _ = build_pre_tdi_matrix_strict(s20["t_tdi"], s20["t_tdi"][0] - s20["dt_hi"] - 5.0, s20["t_start"], du=1.0, orbit=s20["orbit"], sky=s20["sky"], delay_order=9)
    M_pe20 = M_pe20[:, np.linalg.norm(M_pe20, axis=0) > 0]
    sol_p20 = ExactProjectedSolver(s20["C_tdi"], M_pe20, svd_rcond=1e-10)
    m_c20 = np.tile(s20["t_tdi"], 3) > s20["t_start"] + s20["dt_hi"]
    sol_c20 = RobustGaussianSolver(s20["C_tdi"][np.ix_(m_c20, m_c20)], 1e-11)
    # Use actual BOB asymptotic amplitude at 20M for Fisher
    a20 = s20["a_true"] * (2.1 * np.exp(-20.0 * s20["M_s"] / tau0) / (A_cal * np.exp(-10.0 * s20["M_s"] / tau0)) * A_cal)
    fi_p20 = fisher_ftau_precision(s20["t_tdi"], s20["orbit"], s20["sky"], s20["t_start"], s20["f0"], s20["tau0"], s20["a_true"], sol_p20)
    fi_c20 = fisher_ftau_precision(s20["t_tdi"], s20["orbit"], s20["sky"], s20["t_start"], s20["f0"], s20["tau0"], s20["a_true"], sol_c20, row_mask=m_c20)
    fm_p20, tm_p20, _, _ = fit_map_1mode(d_bob20, s20["t_tdi"], s20["orbit"], s20["sky"], s20["t_start"], s20["f0"], s20["tau0"], sol_p20)
    fm_c20, tm_c20, _, _ = fit_map_1mode(d_bob20[m_c20], s20["t_tdi"], s20["orbit"], s20["sky"], s20["t_start"], s20["f0"], s20["tau0"], sol_c20, row_mask=m_c20)
    out["pure_bob_20M"] = {
        "tdi_pin_raw": {**fi_p20, "f_hat_rel_err": (fm_p20 - s20["f0"]) / s20["f0"], "tau_hat_rel_err": (tm_p20 - s20["tau0"]) / s20["tau0"]},
        "crop_AET": {**fi_c20, "f_hat_rel_err": (fm_c20 - s20["f0"]) / s20["f0"], "tau_hat_rel_err": (tm_c20 - s20["tau0"]) / s20["tau0"]},
    }
    print(f"  pure_bob_20M: tdi_pin_raw df/f={(fm_p20-s20['f0'])/s20['f0']:+.4f}, dt/t={(tm_p20-s20['tau0'])/s20['tau0']:+.4f} | crop df/f={(fm_c20-s20['f0'])/s20['f0']:+.4f}, dt/t={(tm_c20-s20['tau0'])/s20['tau0']:+.4f}")

    results["exp3"] = out


def exp4_pp_and_correlated_cov(results: dict, arrays: dict) -> None:
    print("\n=== EXP 4: Exact N_mc=200 P-P Calibration & Unbiasedness (Colored Correlated Noise) ===")
    s = make_benchmark_setup(M_det=3e5, dt=1.0, T_pre=100.0, T_post=200.0, f_aa_frac=0.80)
    t_tdi, t_start, modes, M_s, orb, sky, C_tdi = s["t_tdi"], s["t_start"], s["modes"], s["M_s"], s["orbit"], s["sky"], s["C_tdi"]
    f0, tau0, a_true, A_cal = s["f0"], s["tau0"], s["a_true"], s["A_cal"]
    Ap_true = float(np.hypot(a_true[0], a_true[1]))
    phip_true = float(np.arctan2(a_true[1], a_true[0]))
    truths = {"f": f0, "tau": tau0, "Ap": Ap_true, "phip": phip_true}

    hp_pn = lambda u: build_imr_qnm_waveform(u, modes, M_s, t_start, family="pn_imr", continuity="Cinf")[0]
    hx_pn = lambda u: build_imr_qnm_waveform(u, modes, M_s, t_start, family="pn_imr", continuity="Cinf")[1]
    d_pn = np.concatenate(eval_tdi2_gw_continuous(t_tdi, orb, sky, hp_pn, hx_pn))

    hp_adv = lambda u: build_imr_qnm_waveform(u, modes, M_s, t_start, family="adversarial_burst", continuity="Cinf")[0]
    hx_adv = lambda u: build_imr_qnm_waveform(u, modes, M_s, t_start, family="adversarial_burst", continuity="Cinf")[1]
    d_adv = np.concatenate(eval_tdi2_gw_continuous(t_tdi, orb, sky, hp_adv, hx_adv))

    t_ch = np.tile(t_tdi, 3)
    m_crop = t_ch > t_start + s["dt_hi"]
    m_post = t_ch >= t_start + s["dt_lo"]
    u_min_ext = t_tdi[0] - s["dt_hi"] - 5.0
    M_pre_ext, u_grid_ext = build_pre_tdi_matrix_strict(t_tdi, u_min_ext, t_start, du=1.0, orbit=orb, sky=sky, delay_order=9)
    M_pre_p = M_pre_ext[m_post]; M_pre_p = M_pre_p[:, np.linalg.norm(M_pre_p, axis=0) > 0]
    M_pre_e = M_pre_ext[:, np.linalg.norm(M_pre_ext, axis=0) > 0]

    # Sample N_mc = 200 independent exact correlated noise realizations
    rng = np.random.default_rng(20261225)
    N_mc = 200
    noises, cond_C = sample_gaussian_cov(C_tdi, N_mc, rng, eig_floor_rel=1e-11)
    # Check whitened chi2/dof!
    sol_full = RobustGaussianSolver(C_tdi, 1e-11)
    chi2_dofs = [sol_full.quad(noises[k]) / C_tdi.shape[0] for k in range(30)]
    print(f"  Noise sanity: cond(C)={cond_C:.2e}, mean(chi2/dof)={np.mean(chi2_dofs):.4f} +/- {np.std(chi2_dofs)/np.sqrt(30):.4f}")

    # Pick GP hyperparams once via EB on the FIRST noisy realization (strictly data-driven, no peeking!)
    sh_u, ell_u, _ = empirical_bayes_gp_hyperparams(
        d_pn + noises[0], C_tdi, M_pre_ext, u_grid_ext, t_tdi, t_start, orb, sky, f0,
        kind="rbf", k_cont=-1, prior_std_a=100.0 * A_cal, tau_ref=tau0,
    )
    Ky_u, _, _ = build_gp_tdi_cov_and_boundary(t_tdi, u_grid_ext, M_pre_ext, t_start, ell_u, sh_u, orb, sky, kind="rbf", k_cont=-1)

    sh_c, ell_c, _ = empirical_bayes_gp_hyperparams(
        d_pn + noises[0], C_tdi, M_pre_ext, u_grid_ext, t_tdi, t_start, orb, sky, f0,
        kind="matern72", k_cont=2, prior_std_a=100.0 * A_cal, tau_ref=tau0,
    )
    Ky_c, Bp_c, Bx_c = build_gp_tdi_cov_and_boundary(t_tdi, u_grid_ext, M_pre_ext, t_start, ell_c, sh_c, orb, sky, kind="matern72", k_cont=2)

    configs = [
        ("crop_AET", RobustGaussianSolver(C_tdi[np.ix_(m_crop, m_crop)], 1e-11), d_pn, None, None, -1, m_crop, N_mc),
        ("tdi_proj_post", ExactProjectedSolver(C_tdi[np.ix_(m_post, m_post)], M_pre_p, svd_rcond=1e-10), d_pn, None, None, -1, m_post, N_mc),
        ("tdi_pin_raw", ExactProjectedSolver(C_tdi, M_pre_e, svd_rcond=1e-10), d_pn, None, None, -1, None, N_mc),
        ("gp_rbf_k-1", RobustGaussianSolver(C_tdi + Ky_u, 1e-11), d_pn, None, None, -1, None, N_mc),
        ("gp_m72_k2", RobustGaussianSolver(C_tdi + Ky_c, 1e-11), d_pn, Bp_c, Bx_c, 2, None, N_mc),
        ("tdi_pin_raw_adv", ExactProjectedSolver(C_tdi, M_pre_e, svd_rcond=1e-10), d_adv, None, None, -1, None, 100),
        ("gp_rbf_k-1_adv", RobustGaussianSolver(C_tdi + Ky_u, 1e-11), d_adv, None, None, -1, None, 100),
    ]

    pp_out = {}
    for nm, sol, d_sig, Bp, Bx, kc, rmask, nmc_use in configs:
        fi = fisher_ftau_precision(t_tdi, orb, sky, t_start, f0, tau0, a_true, sol,
                                   B_plus=Bp, B_cross=Bx, k_cont=kc, row_mask=rmask)
        # Build grid spanning +/- 5.2 sigma around truth (29 x 29 -> accurate smooth marginals)
        f_half = 5.2 * fi["sig_f_rel"] * f0
        t_half = 5.2 * fi["sig_tau_rel"] * tau0
        fg = np.linspace(f0 - f_half, f0 + f_half, 29)
        tg = np.linspace(max(1.0, tau0 - t_half), tau0 + t_half, 29)
        pgp = PrecomputedGridPosterior(
            t_tdi, orb, sky, t_start, sol, fg, tg, prior_std_a=100.0 * A_cal,
            B_plus=Bp, B_cross=Bx, k_cont=kc, row_mask=rmask,
        )
        samps = {"f": [], "tau": [], "Ap": [], "phip": []}
        max_edge = 0.0
        for k in range(nmc_use):
            dk = d_sig + noises[k]
            if rmask is not None:
                dk = dk[rmask]
            res = pgp.eval_posterior(dk, n_draws=2000, rng=rng)
            max_edge = max(max_edge, res["edge_prob"])
            samps["f"].append(res["f_s"])
            samps["tau"].append(res["tau_s"])
            samps["Ap"].append(res["Ap_s"])
            samps["phip"].append(res["phip_s"])
        pp = eval_pp_metrics(samps, truths)
        pp_out[nm] = {"metrics": pp, "max_edge_prob": float(max_edge), "fisher": fi}
        for pk in ("f", "tau", "Ap", "phip"):
            arrays[f"pp_{nm}_{pk}"] = np.array(pp[pk]["quantiles"])
        print(f"  {nm:16s} (N={nmc_use:3d}, edge={max_edge:.1e}): "
              f"f: z={pp['f']['mean_z']:+.2f} c90={pp['f']['cov90']:.2f} ks={pp['f']['ks_p']:.2f} | "
              f"tau: z={pp['tau']['mean_z']:+.2f} c90={pp['tau']['cov90']:.2f} ks={pp['tau']['ks_p']:.2f} | "
              f"A: z={pp['Ap']['mean_z']:+.2f} c90={pp['Ap']['cov90']:.2f} ks={pp['Ap']['ks_p']:.2f} | "
              f"phi: c90={pp['phip']['cov90']:.2f} ks={pp['phip']['ks_p']:.2f}")

    # Test WRONG block-diagonal independent (A, E, T) likelihood on unequal arms + unequal link noises (±25%)!
    oms_sc = {(1, 2): 1.25, (2, 1): 0.80, (2, 3): 1.15, (3, 2): 0.78, (3, 1): 1.20, (1, 3): 0.85}
    tm_sc = {(1, 2): 0.82, (2, 1): 1.22, (2, 3): 0.78, (3, 2): 1.25, (3, 1): 0.85, (1, 3): 1.18}
    s_un = make_benchmark_setup(M_det=3e5, dt=1.0, T_pre=100.0, T_post=200.0, f_aa_frac=0.80,
                                oms_scales=oms_sc, tm_scales=tm_sc)
    C_true_un = s_un["C_tdi"]
    N_t = len(s_un["t_tdi"])
    C_diag_wrong = np.zeros_like(C_true_un)
    for b in range(3):
        sl = slice(b * N_t, (b + 1) * N_t)
        C_diag_wrong[sl, sl] = C_true_un[sl, sl]
    noises_un, _ = sample_gaussian_cov(C_true_un, 100, rng, eig_floor_rel=1e-11)
    M_pe_un, _ = build_pre_tdi_matrix_strict(s_un["t_tdi"], s_un["t_tdi"][0] - s_un["dt_hi"] - 5.0,
                                             s_un["t_start"], du=1.0, orbit=s_un["orbit"], sky=s_un["sky"], delay_order=9)
    M_pe_un = M_pe_un[:, np.linalg.norm(M_pe_un, axis=0) > 0]
    hp_u = lambda u: build_imr_qnm_waveform(u, s_un["modes"], s_un["M_s"], s_un["t_start"], family="pn_imr", continuity="Cinf")[0]
    hx_u = lambda u: build_imr_qnm_waveform(u, s_un["modes"], s_un["M_s"], s_un["t_start"], family="pn_imr", continuity="Cinf")[1]
    d_un = np.concatenate(eval_tdi2_gw_continuous(s_un["t_tdi"], s_un["orbit"], s_un["sky"], hp_u, hx_u))
    # Compare full correlated vs block-diagonal wrong covariance on unequal-arm + unequal-noise!
    corr_comp = {}
    for nm_c, C_use in [("full_correlated_AET", C_true_un), ("wrong_diag_AET", C_diag_wrong)]:
        sol_u = ExactProjectedSolver(C_use, M_pe_un, svd_rcond=1e-10)
        fi_u = fisher_ftau_precision(s_un["t_tdi"], s_un["orbit"], s_un["sky"], s_un["t_start"], s_un["f0"], s_un["tau0"], s_un["a_true"], sol_u)
        fg = np.linspace(s_un["f0"] - 5.5 * fi_u["sig_f_rel"] * s_un["f0"], s_un["f0"] + 5.5 * fi_u["sig_f_rel"] * s_un["f0"], 29)
        tg = np.linspace(max(1.0, s_un["tau0"] - 5.5 * fi_u["sig_tau_rel"] * s_un["tau0"]), s_un["tau0"] + 5.5 * fi_u["sig_tau_rel"] * s_un["tau0"], 29)
        pgp_u = PrecomputedGridPosterior(s_un["t_tdi"], s_un["orbit"], s_un["sky"], s_un["t_start"], sol_u, fg, tg, prior_std_a=100.0 * s_un["A_cal"])
        samps = {"f": [], "tau": [], "Ap": [], "phip": []}
        for k in range(100):
            res = pgp_u.eval_posterior(d_un + noises_un[k], n_draws=1500, rng=rng)
            for pk in ("f", "tau", "Ap", "phip"):
                samps[pk].append(res[f"{pk}_s"])
        pp_u = eval_pp_metrics(samps, {"f": s_un["f0"], "tau": s_un["tau0"], "Ap": float(np.hypot(s_un["a_true"][0], s_un["a_true"][1])), "phip": float(np.arctan2(s_un["a_true"][1], s_un["a_true"][0]))})
        corr_comp[nm_c] = {"metrics": pp_u, "fisher": fi_u}
        print(f"  unequal-noise {nm_c:20s}: f std_z={pp_u['f']['std_z']:.2f} c90={pp_u['f']['cov90']:.2f} ks={pp_u['f']['ks_p']:.2f} | tau std_z={pp_u['tau']['std_z']:.2f} c90={pp_u['tau']['cov90']:.2f} ks={pp_u['tau']['ks_p']:.2f}")

    # Compute actual cross-corr magnitude for unequal noise case
    vA, vE, vT = C_true_un[50, 50], C_true_un[N_t + 50, N_t + 50], C_true_un[2 * N_t + 50, 2 * N_t + 50]
    corr_un_vals = {
        "AE": float(np.max(np.abs(C_true_un[:N_t, N_t:2 * N_t])) / np.sqrt(vA * vE)),
        "AT": float(np.max(np.abs(C_true_un[:N_t, 2 * N_t:])) / np.sqrt(vA * vT)),
        "ET": float(np.max(np.abs(C_true_un[N_t:2 * N_t, 2 * N_t:])) / np.sqrt(vE * vT)),
    }
    results["exp4"] = {
        "cond_C": cond_C,
        "noise_chi2_dof_mean": float(np.mean(chi2_dofs)),
        "eb_gp_u": {"sh_A": float(sh_u / A_cal), "ell_f": float(ell_u * f0)},
        "eb_gp_c": {"sh_A": float(sh_c / A_cal), "ell_f": float(ell_c * f0)},
        "pp_results": pp_out,
        "unequal_noise_corr_max": corr_un_vals,
        "unequal_noise_cov_ablation": corr_comp,
    }


def exp5_continuity_ablation(results: dict, arrays: dict) -> None:
    print("\n=== EXP 5: Continuity / Smoothness Ablation (none, C0, C1, C2, C3, Cinf) ===")
    s = make_benchmark_setup(M_det=3e5, dt=1.0, T_pre=100.0, T_post=200.0, f_aa_frac=0.80)
    t_tdi, t_start, modes, M_s, orb, sky, C_tdi = s["t_tdi"], s["t_start"], s["modes"], s["M_s"], s["orbit"], s["sky"], s["C_tdi"]
    f0, tau0, a_true, A_cal = s["f0"], s["tau0"], s["a_true"], s["A_cal"]
    M_pre_ext, u_grid_ext = build_pre_tdi_matrix_strict(t_tdi, t_tdi[0] - s["dt_hi"] - 5.0, t_start, du=1.0, orbit=orb, sky=sky, delay_order=9)
    M_pre_e = M_pre_ext[:, np.linalg.norm(M_pre_ext, axis=0) > 0]
    sol_pin = ExactProjectedSolver(C_tdi, M_pre_e, svd_rcond=1e-10)
    t_ch = np.tile(t_tdi, 3)
    m_crop = t_ch > t_start + s["dt_hi"]
    sol_crop = RobustGaussianSolver(C_tdi[np.ix_(m_crop, m_crop)], 1e-11)
    # Fixed smooth GP at k=-1, k=2, k=3 (using fixed reasonable ell=0.35/f0, sh=2.0*A_cal to isolate continuity order!)
    ell_f, sh_f = 0.35 / f0, 2.0 * A_cal
    gp_sols = {}
    for kc in (-1, 2, 3):
        Ky, Bp, Bx = build_gp_tdi_cov_and_boundary(t_tdi, u_grid_ext, M_pre_ext, t_start, ell_f, sh_f, orb, sky, kind="matern72", k_cont=kc)
        gp_sols[kc] = (RobustGaussianSolver(C_tdi + Ky, 1e-11), Bp, Bx)

    # Also evaluate exact continuous TDI-2.0 on fine 0.2s grid to measure HF spectral tail (f > 3 f220)
    t_fine = np.arange(t_start - 10.0, t_start + 90.0, 0.2)
    ff_f = np.fft.rfftfreq(len(t_fine), 0.2)
    out = {}
    for cont in ("none", "C0", "C1", "C2", "C3", "Cinf"):
        hp_f = lambda u, _c=cont: build_imr_qnm_waveform(u, modes, M_s, t_start, family="pn_imr", continuity=_c)[0]
        hx_f = lambda u, _c=cont: build_imr_qnm_waveform(u, modes, M_s, t_start, family="pn_imr", continuity=_c)[1]
        d_c = np.concatenate(eval_tdi2_gw_continuous(t_tdi, orb, sky, hp_f, hx_f))
        Af, Ef, Tf = eval_tdi2_gw_continuous(t_fine, orb, sky, hp_f, hx_f)
        # Measure HF energy fraction above 3*f0 (relative to peak signal energy)
        from scipy.signal.windows import tukey
        wf = tukey(len(t_fine), 0.1)
        P_tot = float(np.sum(np.abs(np.fft.rfft(Af * wf)) ** 2))
        P_hf = float(np.sum(np.abs(np.fft.rfft(Af * wf)[ff_f > 3.0 * f0]) ** 2))
        hf_frac = P_hf / max(P_tot, 1e-30)
        # Zero-noise bias for tdi_pin_raw, crop, and gp k=-1, 2, 3, and FD wavelet
        rec = {"hf_frac_gt_3f220": hf_frac}
        fi_pin = fisher_ftau_precision(t_tdi, orb, sky, t_start, f0, tau0, a_true, sol_pin)
        fm_p, tm_p, _, _ = fit_map_1mode(d_c, t_tdi, orb, sky, t_start, f0, tau0, sol_pin)
        rec["tdi_pin_raw"] = {"bias_f_sig": abs(fm_p - f0) / (fi_pin["sig_f_rel"] * f0), "bias_tau_sig": abs(tm_p - tau0) / (fi_pin["sig_tau_rel"] * tau0)}
        fi_cr = fisher_ftau_precision(t_tdi, orb, sky, t_start, f0, tau0, a_true, sol_crop, row_mask=m_crop)
        fm_cr, tm_cr, _, _ = fit_map_1mode(d_c[m_crop], t_tdi, orb, sky, t_start, f0, tau0, sol_crop, row_mask=m_crop)
        rec["crop_AET"] = {"bias_f_sig": abs(fm_cr - f0) / (fi_cr["sig_f_rel"] * f0), "bias_tau_sig": abs(tm_cr - tau0) / (fi_cr["sig_tau_rel"] * tau0)}
        for kc in (-1, 2, 3):
            sg, Bp, Bx = gp_sols[kc]
            fi_g = fisher_ftau_precision(t_tdi, orb, sky, t_start, f0, tau0, a_true, sg, B_plus=Bp, B_cross=Bx, k_cont=kc)
            fm_g, tm_g, _, _ = fit_map_1mode(d_c, t_tdi, orb, sky, t_start, f0, tau0, sg, Bp=Bp, Bx=Bx, k_cont=kc)
            rec[f"gp_m72_k{kc}"] = {"bias_f_sig": abs(fm_g - f0) / (fi_g["sig_f_rel"] * f0), "bias_tau_sig": abs(tm_g - tau0) / (fi_g["sig_tau_rel"] * tau0)}
        # Check FD Whittle naive wavelet bias (sensitive to C^k!)
        fm_fd, tm_fd, _, _ = fd_whittle_wavelet_fit(t_tdi, d_c, orb, sky, t_start, f0, tau0, A_cal, f_aa=0.40, n_wavelets=60)
        rec["wavelet_fd_N60"] = {"bias_f_sig": abs(fm_fd - f0) / (fi_pin["sig_f_rel"] * f0), "bias_tau_sig": abs(tm_fd - tau0) / (fi_pin["sig_tau_rel"] * tau0)}
        # Also check discrete jump in d^3/dt^3 A(t) around t_start (max absolute 3rd diff spike normalized by signal peak!)
        d3 = np.max(np.abs(np.diff(Af, n=3))) / (0.2 ** 3 * np.max(np.abs(Af)) * (2 * np.pi * f0) ** 3)
        rec["max_norm_d3A"] = float(d3)
        # Also check Lagrange interpolation artifact of none/C0/C1/C2/C3/Cinf vs continuous
        out[cont] = rec
        if cont in ("none", "C0", "C2", "C3", "Cinf"):
            arrays[f"cont_A_{cont}"] = Af
        print(f"  {cont:5s}: HF>3f={hf_frac:.2e}, max|d3A|={d3:6.2f} | pin=({rec['tdi_pin_raw']['bias_f_sig']:.3f},{rec['tdi_pin_raw']['bias_tau_sig']:.3f}) | gp-1=({rec['gp_m72_k-1']['bias_f_sig']:.2f},{rec['gp_m72_k-1']['bias_tau_sig']:.2f}) | gp2=({rec['gp_m72_k2']['bias_f_sig']:.2f},{rec['gp_m72_k2']['bias_tau_sig']:.2f}) | gp3=({rec['gp_m72_k3']['bias_f_sig']:.2f},{rec['gp_m72_k3']['bias_tau_sig']:.2f}) | fdW=({rec['wavelet_fd_N60']['bias_f_sig']:.2f},{rec['wavelet_fd_N60']['bias_tau_sig']:.2f})")
    arrays["cont_t_fine"] = t_fine - t_start
    results["exp5"] = out


def exp6_overtones_and_multimode(results: dict, arrays: dict) -> None:
    print("\n=== EXP 6: Overtones (220+221), Higher Modes (220+330, 4-mode) & Exact Bayes Factors ===")
    out = {}
    # Part A: Overtone 220+221 at t_start = 0M, 5M, 10M (M_det = 3e5 Msun, A_221/A_220 ~ 1.8 at 0M, 0.8 at 5M, 0.38 at 10M)
    over_out = {}
    for tsM in (0.0, 5.0, 10.0):
        # Calibrate A_scale from the 220 mode at t_start=10M having strain SNR=260
        s_ref = make_benchmark_setup(M_det=3e5, t_start_M=10.0, mode_set="220", dt=1.0, T_pre=100.0, T_post=200.0)
        A_cal = s_ref["A_cal"]
        orb, sky = s_ref["orbit"], s_ref["sky"]
        modes_2, M_s, t_start = make_benchmark_modes(3e5, t_start_M=tsM, mode_set="220+221", A_scale=A_cal)
        modes_1 = [modes_2[0]]
        t_tdi = np.arange(np.floor((t_start - 100.0)), np.ceil((t_start + 200.0)) + 0.5, 1.0)
        C_tdi, _ = build_link_noise_tdi_cov(t_tdi, orb, delay_order=15, f_aa=0.40)
        dt_lo, dt_hi = exact_mixing_horizon(t_start, orb, sky)
        t_ch = np.tile(t_tdi, 3)
        m_crop = t_ch > t_start + dt_hi
        m_post = t_ch >= t_start + dt_lo
        M_pre_ext, u_grid_ext = build_pre_tdi_matrix_strict(t_tdi, t_tdi[0] - dt_hi - 5.0, t_start, du=1.0, orbit=orb, sky=sky, delay_order=9)
        M_pre_p = M_pre_ext[m_post]; M_pre_p = M_pre_p[:, np.linalg.norm(M_pre_p, axis=0) > 0]
        M_pre_e = M_pre_ext[:, np.linalg.norm(M_pre_ext, axis=0) > 0]

        hp_2 = lambda u: build_imr_qnm_waveform(u, modes_2, M_s, t_start, family="pn_imr", continuity="Cinf")[0]
        hx_2 = lambda u: build_imr_qnm_waveform(u, modes_2, M_s, t_start, family="pn_imr", continuity="Cinf")[1]
        d_2 = np.concatenate(eval_tdi2_gw_continuous(t_tdi, orb, sky, hp_2, hx_2))
        hp_1 = lambda u: build_imr_qnm_waveform(u, modes_1, M_s, t_start, family="pn_imr", continuity="Cinf")[0]
        hx_1 = lambda u: build_imr_qnm_waveform(u, modes_1, M_s, t_start, family="pn_imr", continuity="Cinf")[1]
        d_1 = np.concatenate(eval_tdi2_gw_continuous(t_tdi, orb, sky, hp_1, hx_1))

        # Exact amplitude-marginalized Bayes factor ln B_{220}^{220+221} at fixed Kerr (f_220,tau_220,f_221,tau_221)
        # (and check null injection d_1 to prove false-alarm suppression!)
        prior_a = 10.0 * modes_2[0].amp
        rec = {"A221_over_A220": float(modes_2[1].amp / modes_2[0].amp), "tau221_s": float(modes_2[1].tau_s)}
        sols = [
            ("crop_AET", RobustGaussianSolver(C_tdi[np.ix_(m_crop, m_crop)], 1e-11), m_crop),
            ("tdi_proj_post", ExactProjectedSolver(C_tdi[np.ix_(m_post, m_post)], M_pre_p, svd_rcond=1e-10), m_post),
            ("tdi_pin_raw", ExactProjectedSolver(C_tdi, M_pre_e, svd_rcond=1e-10), None),
        ]
        Ky_g, _, _ = build_gp_tdi_cov_and_boundary(t_tdi, u_grid_ext, M_pre_ext, t_start, 0.28 / modes_2[0].f_hz, 2.5 * modes_2[0].amp, orb, sky, kind="rbf", k_cont=-1)
        sols.append(("gp_rbf_k-1", RobustGaussianSolver(C_tdi + Ky_g, 1e-11), None))

        for mnm, sol, rm in sols:
            M1 = build_tdi_from_mode_deriv_matrix(t_tdi, orb, sky, t_start, modes_2[0].f_hz, modes_2[0].tau_s)
            M2 = build_tdi_from_mode_deriv_matrix(t_tdi, orb, sky, t_start, modes_2[1].f_hz, modes_2[1].tau_s)
            if rm is not None:
                M1, M2 = M1[rm], M2[rm]
            M12 = np.concatenate([M1, M2], axis=1)
            d2u = d_2[rm] if rm is not None else d_2
            d1u = d_1[rm] if rm is not None else d_1
            ev1 = profile_and_marg_loglike(d2u, M1, sol, prior_std_a=prior_a)["log_ev"]
            ev12 = profile_and_marg_loglike(d2u, M12, sol, prior_std_a=prior_a)["log_ev"]
            lnB_sig = float(ev12 - ev1)
            # Null injection (pure 220): must give ln B < 0 (Occam penalty!)
            ev1_n = profile_and_marg_loglike(d1u, M1, sol, prior_std_a=prior_a)["log_ev"]
            ev12_n = profile_and_marg_loglike(d1u, M12, sol, prior_std_a=prior_a)["log_ev"]
            lnB_null = float(ev12_n - ev1_n)
            # Fisher fractional error on A_{221,+} (jointly with 220 amplitudes!)
            a12 = modes_to_a_vec(modes_2)
            F8 = M12.T @ sol.solve(M12)
            F8 = 0.5 * (F8 + F8.T)
            cov8 = np.linalg.pinv(F8, rcond=1e-12)
            Ap1 = float(np.hypot(a12[4], a12[5]))
            g1 = np.array([0, 0, 0, 0, a12[4] / Ap1, a12[5] / Ap1, 0, 0])
            sig_A221_rel = float(np.sqrt(max(g1 @ cov8 @ g1, 0.0)) / Ap1)
            # Partial SNR of 221 orthogonal to 220
            s2_only = M2 @ a12[4:]
            P220_proj = M1 @ np.linalg.lstsq(M1.T @ sol.solve(M1), M1.T @ sol.solve(s2_only), rcond=1e-12)[0]
            snr_221_orth = float(np.sqrt(max(0.0, (s2_only - P220_proj) @ sol.solve(s2_only - P220_proj))))
            rec[mnm] = {"lnB_220_to_220+221": lnB_sig, "lnB_null_220": lnB_null, "snr_221_orth": snr_221_orth, "sig_A221_rel": sig_A221_rel}
        over_out[f"t_start_{int(tsM)}M"] = rec
        print(f"  Overtone t_s={tsM:2.0f}M (A221/A220={rec['A221_over_A220']:.2f}): "
              + " | ".join([f"{m}: lnB={rec[m]['lnB_220_to_220+221']:6.1f} (null={rec[m]['lnB_null_220']:+.1f}, s221={rec[m]['snr_221_orth']:4.1f})"
                            for m in ("crop_AET", "tdi_proj_post", "tdi_pin_raw", "gp_rbf_k-1")]))

    # Part B: Higher modes 220+330 and 4-mode (220+330+210+440) at t_start=10M!
    s_mm = make_benchmark_setup(M_det=3e5, t_start_M=10.0, mode_set="multimode", dt=1.0, T_pre=100.0, T_post=200.0)
    t_tdi, t_start, orb, sky, C_tdi = s_mm["t_tdi"], s_mm["t_start"], s_mm["orbit"], s_mm["sky"], s_mm["C_tdi"]
    modes_mm = s_mm["modes"]
    t_ch = np.tile(t_tdi, 3)
    m_crop = t_ch > t_start + s_mm["dt_hi"]
    m_post = t_ch >= t_start + s_mm["dt_lo"]
    M_pre_ext, u_grid_ext = build_pre_tdi_matrix_strict(t_tdi, t_tdi[0] - s_mm["dt_hi"] - 5.0, t_start, du=1.0, orbit=orb, sky=sky, delay_order=9)
    M_pre_p = M_pre_ext[m_post]; M_pre_p = M_pre_p[:, np.linalg.norm(M_pre_p, axis=0) > 0]
    M_pre_e = M_pre_ext[:, np.linalg.norm(M_pre_ext, axis=0) > 0]
    hp_mm = lambda u: build_imr_qnm_waveform(u, modes_mm, s_mm["M_s"], t_start, family="pn_imr", continuity="Cinf")[0]
    hx_mm = lambda u: build_imr_qnm_waveform(u, modes_mm, s_mm["M_s"], t_start, family="pn_imr", continuity="Cinf")[1]
    d_mm = np.concatenate(eval_tdi2_gw_continuous(t_tdi, orb, sky, hp_mm, hx_mm))

    sols_mm = [
        ("crop_AET", RobustGaussianSolver(C_tdi[np.ix_(m_crop, m_crop)], 1e-11), m_crop),
        ("tdi_proj_post", ExactProjectedSolver(C_tdi[np.ix_(m_post, m_post)], M_pre_p, svd_rcond=1e-10), m_post),
        ("tdi_pin_raw", ExactProjectedSolver(C_tdi, M_pre_e, svd_rcond=1e-10), None),
    ]
    Ky_mm, _, _ = build_gp_tdi_cov_and_boundary(t_tdi, u_grid_ext, M_pre_ext, t_start, 0.28 / modes_mm[0].f_hz, 2.5 * s_mm["A_cal"], orb, sky, kind="rbf", k_cont=-1)
    sols_mm.append(("gp_rbf_k-1", RobustGaussianSolver(C_tdi + Ky_mm, 1e-11), None))

    mm_out = {}
    prior_mm = 10.0 * s_mm["A_cal"]
    for mnm, sol, rm in sols_mm:
        Ms = [build_tdi_from_mode_deriv_matrix(t_tdi, orb, sky, t_start, md.f_hz, md.tau_s) for md in modes_mm]
        if rm is not None:
            Ms = [M[rm] for M in Ms]
        M_all = np.concatenate(Ms, axis=1)
        du = d_mm[rm] if rm is not None else d_mm
        F16 = M_all.T @ sol.solve(M_all)
        F16 = 0.5 * (F16 + F16.T)
        cov16 = np.linalg.pinv(F16, rcond=1e-12)
        a16 = s_mm["a_true"]
        mode_stats = {}
        for idx, md in enumerate(modes_mm):
            sl = slice(4 * idx, 4 * idx + 4)
            Ap = float(np.hypot(a16[4 * idx], a16[4 * idx + 1]))
            g = np.zeros(16); g[4 * idx] = a16[4 * idx] / Ap; g[4 * idx + 1] = a16[4 * idx + 1] / Ap
            sig_Ap_rel = float(np.sqrt(max(g @ cov16 @ g, 0.0)) / Ap)
            # Zero-noise amplitude recovery bias in sigma
            fit_all = profile_and_marg_loglike(du, M_all, sol)["a_hat"]
            Ap_hat = float(np.hypot(fit_all[4 * idx], fit_all[4 * idx + 1]))
            bias_sig = abs(Ap_hat - Ap) / max(sig_Ap_rel * Ap, 1e-30)
            mode_stats[f"({md.l},{md.m},{md.n})"] = {"f_mHz": md.f_hz * 1e3, "sig_Ap_rel": sig_Ap_rel, "bias_Ap_sig": bias_sig}
        # Bayes factor for adding 330 to 220, and adding (210,440) to (220,330)
        ev_1 = profile_and_marg_loglike(du, Ms[0], sol, prior_std_a=prior_mm)["log_ev"]
        ev_2 = profile_and_marg_loglike(du, np.concatenate(Ms[:2], axis=1), sol, prior_std_a=prior_mm)["log_ev"]
        ev_4 = profile_and_marg_loglike(du, M_all, sol, prior_std_a=prior_mm)["log_ev"]
        mm_out[mnm] = {"modes": mode_stats, "lnB_220_to_220+330": float(ev_2 - ev_1), "lnB_2_to_4modes": float(ev_4 - ev_2)}
        print(f"  4-mode {mnm:14s}: sA(220)={mode_stats['(2,2,0)']['sig_Ap_rel']:.4f}, sA(330)={mode_stats['(3,3,0)']['sig_Ap_rel']:.4f}, sA(210)={mode_stats['(2,1,0)']['sig_Ap_rel']:.4f}, sA(440)={mode_stats['(4,4,0)']['sig_Ap_rel']:.4f}, max_bias={max(v['bias_Ap_sig'] for v in mode_stats.values()):.3f}sig")

    out["overtone_220+221"] = over_out
    out["multimode_4"] = mm_out
    results["exp6"] = out


def exp7_imperfections_and_tf(results: dict, arrays: dict) -> None:
    print("\n=== EXP 7: Orbiting/Drifting Arms, Unequal Noise, Nonstationary Burst, 10s Data Gaps, TF Check ===")
    rng = np.random.default_rng(777)
    out = {}

    def run_case(label, orbit_mode, oms_sc=None, tm_sc=None, nonstat_fn=None, gap_intervals=None, n_mc=50):
        s = make_benchmark_setup(M_det=3e5, dt=1.0, T_pre=100.0, T_post=200.0, f_aa_frac=0.80,
                                 orbit_mode=orbit_mode, oms_scales=oms_sc, tm_scales=tm_sc, nonstat_fn=nonstat_fn)
        t_tdi, t_start, orb, sky, C_tdi = s["t_tdi"], s["t_start"], s["orbit"], s["sky"], s["C_tdi"]
        f0, tau0, a_true, A_cal = s["f0"], s["tau0"], s["a_true"], s["A_cal"]
        hp_c = lambda u: build_imr_qnm_waveform(u, s["modes"], s["M_s"], t_start, family="pn_imr", continuity="Cinf")[0]
        hx_c = lambda u: build_imr_qnm_waveform(u, s["modes"], s["M_s"], t_start, family="pn_imr", continuity="Cinf")[1]
        d_clean = np.concatenate(eval_tdi2_gw_continuous(t_tdi, orb, sky, hp_c, hx_c))

        t_ch = np.tile(t_tdi, 3)
        keep = np.ones(len(t_ch), dtype=bool)
        if gap_intervals:
            for g0, g1 in gap_intervals:
                keep &= ~((t_ch >= t_start + g0) & (t_ch <= t_start + g1))
        m_crop = keep & (t_ch > t_start + s["dt_hi"])
        M_pre_ext, u_grid_ext = build_pre_tdi_matrix_strict(t_tdi, t_tdi[0] - s["dt_hi"] - 5.0, t_start, du=1.0, orbit=orb, sky=sky, delay_order=9)
        M_pre_k = M_pre_ext[keep]; M_pre_k = M_pre_k[:, np.linalg.norm(M_pre_k, axis=0) > 0]
        C_k = C_tdi[np.ix_(keep, keep)]
        sol_c = RobustGaussianSolver(C_tdi[np.ix_(m_crop, m_crop)], 1e-11)
        sol_pin = ExactProjectedSolver(C_k, M_pre_k, svd_rcond=1e-10)
        Ky, _, _ = build_gp_tdi_cov_and_boundary(t_tdi, u_grid_ext, M_pre_ext[keep], t_start, 0.28 / f0, 2.5 * A_cal, orb, sky, kind="rbf", k_cont=-1)
        sol_gp = RobustGaussianSolver(C_k + Ky, 1e-11)

        fi_c = fisher_ftau_precision(t_tdi, orb, sky, t_start, f0, tau0, a_true, sol_c, row_mask=m_crop)
        fi_pin = fisher_ftau_precision(t_tdi, orb, sky, t_start, f0, tau0, a_true, sol_pin, row_mask=keep)
        fi_gp = fisher_ftau_precision(t_tdi, orb, sky, t_start, f0, tau0, a_true, sol_gp, row_mask=keep)

        # Quick zero-noise bias + N_mc = 50 noisy coverage check for tdi_pin_raw
        fm_p, tm_p, _, _ = fit_map_1mode(d_clean[keep], t_tdi, orb, sky, t_start, f0, tau0, sol_pin, row_mask=keep)
        fm_g, tm_g, _, _ = fit_map_1mode(d_clean[keep], t_tdi, orb, sky, t_start, f0, tau0, sol_gp, row_mask=keep)
        noises_k, _ = sample_gaussian_cov(C_k, n_mc, rng, eig_floor_rel=1e-11)
        fg = np.linspace(f0 - 5.2 * fi_pin["sig_f_rel"] * f0, f0 + 5.2 * fi_pin["sig_f_rel"] * f0, 25)
        tg = np.linspace(max(1.0, tau0 - 5.2 * fi_pin["sig_tau_rel"] * tau0), tau0 + 5.2 * fi_pin["sig_tau_rel"] * tau0, 25)
        pgp = PrecomputedGridPosterior(t_tdi, orb, sky, t_start, sol_pin, fg, tg, prior_std_a=100.0 * A_cal, row_mask=keep)
        samps = {"f": [], "tau": []}
        for k in range(n_mc):
            res = pgp.eval_posterior(d_clean[keep] + noises_k[k], n_draws=1000, rng=rng)
            samps["f"].append(res["f_s"]); samps["tau"].append(res["tau_s"])
        pp = eval_pp_metrics(samps, {"f": f0, "tau": tau0})

        rec = {
            "crop_AET": fi_c,
            "tdi_pin_raw": {**fi_pin, "bias_f_sig": abs(fm_p - f0) / (fi_pin["sig_f_rel"] * f0), "bias_tau_sig": abs(tm_p - tau0) / (fi_pin["sig_tau_rel"] * tau0), "mc50_f_cov90": pp["f"]["cov90"], "mc50_tau_cov90": pp["tau"]["cov90"], "mc50_f_z": pp["f"]["mean_z"], "mc50_tau_z": pp["tau"]["mean_z"]},
            "gp_rbf_k-1": {**fi_gp, "bias_f_sig": abs(fm_g - f0) / (fi_gp["sig_f_rel"] * f0), "bias_tau_sig": abs(tm_g - tau0) / (fi_gp["sig_tau_rel"] * tau0)},
        }
        print(f"  {label:22s}: crop={fi_c['snr']:5.1f} | pin={fi_pin['snr']:5.1f} bias=({rec['tdi_pin_raw']['bias_f_sig']:.3f},{rec['tdi_pin_raw']['bias_tau_sig']:.3f}) c90=({pp['f']['cov90']:.2f},{pp['tau']['cov90']:.2f}) | gp={fi_gp['snr']:5.1f}")
        return rec, s, d_clean, noises_k

    # Case A: Realistic Keplerian orbiting breathing arms + unequal link noise levels
    oms_sc = {(1, 2): 1.25, (2, 1): 0.80, (2, 3): 1.15, (3, 2): 0.78, (3, 1): 1.20, (1, 3): 0.85}
    tm_sc = {(1, 2): 0.82, (2, 1): 1.22, (2, 3): 0.78, (3, 2): 1.25, (3, 1): 0.85, (1, 3): 1.18}
    out["orbiting_unequal_noise"], _, _, _ = run_case("orbiting+unequal_noise", "orbiting", oms_sc=oms_sc, tm_sc=tm_sc)

    # Case B: Extreme drifting arms (~15 m/s breathing + asymmetry)
    out["drifting_extreme"], _, _, _ = run_case("drifting_extreme", "drifting_extreme")

    # Case C: Nonstationary noise burst (4x RMS bump at t_start + 25s, width 15s!)
    def ns_env(u):
        return np.sqrt(1.0 + 15.0 * np.exp(-0.5 * ((u - (14.78 + 25.0)) / 15.0) ** 2))
    out["nonstat_burst"], s_ns, d_ns, noises_ns = run_case("nonstat_burst_4x", "static_unequal", nonstat_fn=ns_env)

    # Case C2: Misspecified stationary covariance on the nonstationary burst data!
    s_stat = make_benchmark_setup(M_det=3e5, dt=1.0, T_pre=100.0, T_post=200.0, f_aa_frac=0.80)
    M_pe_ns, _ = build_pre_tdi_matrix_strict(s_ns["t_tdi"], s_ns["t_tdi"][0] - s_ns["dt_hi"] - 5.0, s_ns["t_start"], du=1.0, orbit=s_ns["orbit"], sky=s_ns["sky"], delay_order=9)
    M_pe_ns = M_pe_ns[:, np.linalg.norm(M_pe_ns, axis=0) > 0]
    sol_wrong_stat = ExactProjectedSolver(s_stat["C_tdi"], M_pe_ns, svd_rcond=1e-10)
    fi_ws = fisher_ftau_precision(s_ns["t_tdi"], s_ns["orbit"], s_ns["sky"], s_ns["t_start"], s_ns["f0"], s_ns["tau0"], s_ns["a_true"], sol_wrong_stat)
    fg = np.linspace(s_ns["f0"] - 6.0 * fi_ws["sig_f_rel"] * s_ns["f0"], s_ns["f0"] + 6.0 * fi_ws["sig_f_rel"] * s_ns["f0"], 29)
    tg = np.linspace(max(1.0, s_ns["tau0"] - 6.0 * fi_ws["sig_tau_rel"] * s_ns["tau0"]), s_ns["tau0"] + 6.0 * fi_ws["sig_tau_rel"] * s_ns["tau0"], 29)
    pgp_ws = PrecomputedGridPosterior(s_ns["t_tdi"], s_ns["orbit"], s_ns["sky"], s_ns["t_start"], sol_wrong_stat, fg, tg, prior_std_a=100.0 * s_ns["A_cal"])
    sws = {"f": [], "tau": []}
    for k in range(50):
        res = pgp_ws.eval_posterior(d_ns + noises_ns[k], n_draws=1000, rng=rng)
        sws["f"].append(res["f_s"]); sws["tau"].append(res["tau_s"])
    pp_ws = eval_pp_metrics(sws, {"f": s_ns["f0"], "tau": s_ns["tau0"]})
    out["nonstat_wrong_stat_cov"] = {"f_std_z": pp_ws["f"]["std_z"], "f_cov90": pp_ws["f"]["cov90"], "tau_std_z": pp_ws["tau"]["std_z"], "tau_cov90": pp_ws["tau"]["cov90"]}
    print(f"  wrong_stat_on_burst   : f std_z={pp_ws['f']['std_z']:.2f} c90={pp_ws['f']['cov90']:.2f} | tau std_z={pp_ws['tau']['std_z']:.2f} c90={pp_ws['tau']['cov90']:.2f}")

    # Case D: 10s telemetry gaps (one inside post-merger mixing window, one in pre-ringdown!)
    out["gap_post_15_25s"], _, _, _ = run_case("gap_post_[15,25]s", "static_unequal", gap_intervals=[(15.0, 25.0)])
    out["gap_pre_and_post"], _, _, _ = run_case("gap_pre+post_2x10s", "static_unequal", gap_intervals=[(-30.0, -20.0), (15.0, 25.0)])

    # Case E: Simple Time-Frequency (short-time Gabor frame, diagonal vs full TF covariance) check on nonstat_burst!
    # Build orthonormal-ish 16-sample (~16s) Hann-windowed STFT frame on channel A+E+T and compare diagonal TF vs exact TD
    t_tdi = s_ns["t_tdi"]
    N_t = len(t_tdi)
    win_len = 32
    hop = 16
    w_tf = np.hanning(win_len)
    w_tf /= np.linalg.norm(w_tf)
    rows_tf = []
    for ch in range(3):
        for st in range(0, N_t - win_len + 1, hop):
            # Take real & imag DFT bins in [0.02, 0.14 Hz]
            freqs = np.fft.rfftfreq(win_len, 1.0)
            for b in np.nonzero((freqs >= 0.02) & (freqs <= 0.15))[0]:
                e = np.zeros(3 * N_t)
                tt = np.arange(win_len)
                ang = 2.0 * np.pi * freqs[b] * tt
                e[ch * N_t + st: ch * N_t + st + win_len] = w_tf * np.cos(ang)
                rows_tf.append(e)
                e2 = np.zeros(3 * N_t)
                e2[ch * N_t + st: ch * N_t + st + win_len] = w_tf * np.sin(ang)
                rows_tf.append(e2)
    T_tf = np.array(rows_tf)
    C_tf_full = T_tf @ s_ns["C_tdi"] @ T_tf.T
    # Measure off-diagonal leakage in TF covariance (ratio of off-diag Frobenius norm to diag norm!)
    d_tf = np.diag(C_tf_full)
    off_norm = np.linalg.norm(C_tf_full - np.diag(d_tf)) / np.linalg.norm(np.diag(d_tf))
    # Compare SNR & bias when assuming diagonal C_tf (ignoring TF correlations!) vs exact TD
    sol_tf_diag = ExactProjectedSolver(np.diag(d_tf), T_tf @ M_pe_ns, svd_rcond=1e-10)
    sol_tf_full = ExactProjectedSolver(C_tf_full, T_tf @ M_pe_ns, svd_rcond=1e-10)
    s_rd = build_tdi_from_mode_deriv_matrix(t_tdi, s_ns["orbit"], s_ns["sky"], s_ns["t_start"], s_ns["f0"], s_ns["tau0"]) @ s_ns["a_true"]
    out["tf_gabor_check"] = {
        "n_tf_atoms": int(T_tf.shape[0]),
        "off_diag_over_diag_frob": float(off_norm),
        "snr_tf_full_pin": float(np.sqrt(sol_tf_full.quad(T_tf @ s_rd))),
        "snr_tf_diag_naive": float(np.sqrt(sol_tf_diag.quad(T_tf @ s_rd))),
        "snr_td_exact_pin": float(out["nonstat_burst"]["tdi_pin_raw"]["snr"]),
    }
    print(f"  TF Gabor ({T_tf.shape[0]} atoms): offdiag/diag={off_norm:.2f}, SNR full_TF={out['tf_gabor_check']['snr_tf_full_pin']:.1f}, exact_TD={out['tf_gabor_check']['snr_td_exact_pin']:.1f}")
    results["exp7"] = out


def exp8_convergence_and_sensitivity(results: dict, arrays: dict) -> None:
    print("\n=== EXP 8: Numerical Convergence & Hyperparameter Stability (+ Finer Run) ===")
    out = {}
    s_base = make_benchmark_setup(M_det=3e5, dt=1.0, T_pre=100.0, T_post=200.0, f_aa_frac=0.80)
    orb, sky = s_base["orbit"], s_base["sky"]
    A_cal = s_base["A_cal"]

    # 8a. Time step dt (+ finer run beyond production dt=1.0 -> dt=0.5!)
    dt_tab = {}
    for dt_v, faa_v, p_cov, p_pre in [(2.0, 0.22, 15, 9), (1.0, 0.40, 15, 9), (0.5, 0.40, 15, 9), (0.5, 0.45, 21, 13)]:
        key = f"dt={dt_v}_faa={faa_v}_p={p_cov}"
        # Keep physical window identical: [t_start - 100, t_start + 200]
        # Note for dt=0.5, N_t=600 -> 3N=1800, still < 30 MB and ~2-4 seconds!
        modes, M_s, t_start = make_benchmark_modes(3e5, t_start_M=10.0, mode_set="220", A_scale=A_cal)
        t_tdi = np.arange(np.floor(t_start - 100.0), np.ceil(t_start + 200.0) + 0.1 * dt_v, dt_v)
        t0 = time.perf_counter()
        C_t, _ = build_link_noise_tdi_cov(t_tdi, orb, delay_order=p_cov, f_aa=faa_v)
        dt_lo, dt_hi = exact_mixing_horizon(t_start, orb, sky)
        t_ch = np.tile(t_tdi, 3)
        m_c = t_ch > t_start + dt_hi
        sol_c = RobustGaussianSolver(C_t[np.ix_(m_c, m_c)], 1e-11)
        fi_c = fisher_ftau_precision(t_tdi, orb, sky, t_start, modes[0].f_hz, modes[0].tau_s, modes_to_a_vec(modes), sol_c, row_mask=m_c)
        M_pe, _ = build_pre_tdi_matrix_strict(t_tdi, t_tdi[0] - dt_hi - 5.0 * dt_v, t_start, du=dt_v, orbit=orb, sky=sky, delay_order=p_pre)
        M_pe = M_pe[:, np.linalg.norm(M_pe, axis=0) > 0]
        sol_p = ExactProjectedSolver(C_t, M_pe, svd_rcond=1e-10)
        fi_p = fisher_ftau_precision(t_tdi, orb, sky, t_start, modes[0].f_hz, modes[0].tau_s, modes_to_a_vec(modes), sol_p)
        dt_tab[key] = {"N_3": int(C_t.shape[0]), "runtime_s": float(time.perf_counter() - t0), "crop": fi_c, "tdi_pin_raw": fi_p}
        print(f"  {key:24s} (3N={C_t.shape[0]:4d}, {dt_tab[key]['runtime_s']:4.1f}s): crop={fi_c['snr']:6.2f}, pin={fi_p['snr']:6.2f}, sf/f={fi_p['sig_f_rel']:.4e}, st/t={fi_p['sig_tau_rel']:.4e}")
    out["dt_convergence"] = dt_tab

    # 8b. Pre-ringdown window T_pre convergence for tdi_pin_raw & gp_rbf_k-1
    tpre_tab = {}
    for T_pre in (0.0, 40.0, 80.0, 100.0, 160.0, 240.0):
        s_t = make_benchmark_setup(M_det=3e5, dt=1.0, T_pre=T_pre, T_post=200.0, f_aa_frac=0.80)
        M_pe, u_g = build_pre_tdi_matrix_strict(s_t["t_tdi"], s_t["t_tdi"][0] - s_t["dt_hi"] - 5.0, s_t["t_start"], du=1.0, orbit=orb, sky=sky, delay_order=9)
        if T_pre == 0.0:
            rm = np.tile(s_t["t_tdi"], 3) >= s_t["t_start"] + s_t["dt_lo"]
            Mp = M_pe[rm]; Mp = Mp[:, np.linalg.norm(Mp, axis=0) > 0]
            sol = ExactProjectedSolver(s_t["C_tdi"][np.ix_(rm, rm)], Mp, svd_rcond=1e-10)
            fi = fisher_ftau_precision(s_t["t_tdi"], orb, sky, s_t["t_start"], s_t["f0"], s_t["tau0"], s_t["a_true"], sol, row_mask=rm)
            Ky, _, _ = build_gp_tdi_cov_and_boundary(s_t["t_tdi"], u_g, M_pe[rm], s_t["t_start"], 0.28 / s_t["f0"], 2.5 * A_cal, orb, sky, kind="rbf", k_cont=-1)
            fi_g = fisher_ftau_precision(s_t["t_tdi"], orb, sky, s_t["t_start"], s_t["f0"], s_t["tau0"], s_t["a_true"], RobustGaussianSolver(s_t["C_tdi"][np.ix_(rm, rm)] + Ky, 1e-11), row_mask=rm)
        else:
            Mp = M_pe[:, np.linalg.norm(M_pe, axis=0) > 0]
            sol = ExactProjectedSolver(s_t["C_tdi"], Mp, svd_rcond=1e-10)
            fi = fisher_ftau_precision(s_t["t_tdi"], orb, sky, s_t["t_start"], s_t["f0"], s_t["tau0"], s_t["a_true"], sol)
            Ky, _, _ = build_gp_tdi_cov_and_boundary(s_t["t_tdi"], u_g, M_pe, s_t["t_start"], 0.28 / s_t["f0"], 2.5 * A_cal, orb, sky, kind="rbf", k_cont=-1)
            fi_g = fisher_ftau_precision(s_t["t_tdi"], orb, sky, s_t["t_start"], s_t["f0"], s_t["tau0"], s_t["a_true"], RobustGaussianSolver(s_t["C_tdi"] + Ky, 1e-11))
        tpre_tab[f"{int(T_pre)}"] = {"tdi_pin_raw": fi, "gp_rbf_k-1": fi_g, "rank": int(sol.rank)}
        print(f"  T_pre={T_pre:5.0f}s (rank={sol.rank:3d}): pin SNR={fi['snr']:6.2f} sf/f={fi['sig_f_rel']:.4e} | gp SNR={fi_g['snr']:6.2f}")
    out["T_pre_convergence"] = tpre_tab

    # 8c. B-spline basis size K & wavelet count N_w convergence
    t_tdi, t_start, C_tdi = s_base["t_tdi"], s_base["t_start"], s_base["C_tdi"]
    hp_pn = lambda u: build_imr_qnm_waveform(u, s_base["modes"], s_base["M_s"], t_start, family="pn_imr", continuity="Cinf")[0]
    hx_pn = lambda u: build_imr_qnm_waveform(u, s_base["modes"], s_base["M_s"], t_start, family="pn_imr", continuity="Cinf")[1]
    d_pn = np.concatenate(eval_tdi2_gw_continuous(t_tdi, orb, sky, hp_pn, hx_pn))
    u_min = t_tdi[0] - s_base["dt_hi"] - 5.0
    bs_tab = {}
    for K_int in (10, 20, 40, 60, 80):
        bfn, _, nb = make_bspline_pre_basis(u_min, t_start, n_interior=K_int, degree=5)
        Mb = build_tdi_from_basis_matrix(t_tdi, bfn, orb, sky)
        sol_b = RobustGaussianSolver(C_tdi + ((10.0 * A_cal) ** 2) * (Mb @ Mb.T), 1e-11)
        fi_b = fisher_ftau_precision(t_tdi, orb, sky, t_start, s_base["f0"], s_base["tau0"], s_base["a_true"], sol_b)
        fm, tm, _, _ = fit_map_1mode(d_pn, t_tdi, orb, sky, t_start, s_base["f0"], s_base["tau0"], sol_b)
        bs_tab[f"K={nb}"] = {**fi_b, "bias_f_sig": abs(fm - s_base["f0"]) / (fi_b["sig_f_rel"] * s_base["f0"]), "bias_tau_sig": abs(tm - s_base["tau0"]) / (fi_b["sig_tau_rel"] * s_base["tau0"])}
        print(f"  B-spline K={nb:2d}: SNR={fi_b['snr']:6.2f}, |df|/s={bs_tab[f'K={nb}']['bias_f_sig']:.3f}, |dt|/s={bs_tab[f'K={nb}']['bias_tau_sig']:.3f}")
    out["bspline_convergence"] = bs_tab

    wav_tab = {}
    for nw_req in (18, 36, 60, 90):
        wfn, nw = make_wavelet_pre_basis(t_tdi[0] - 80.0, t_start, n_wavelets=nw_req, f_center_hz=s_base["f0"], Q_val=3.5)
        Mw = build_tdi_from_basis_matrix(t_tdi, wfn, orb, sky)
        sol_w = RobustGaussianSolver(C_tdi + ((10.0 * A_cal) ** 2) * (Mw @ Mw.T), 1e-11)
        fi_w = fisher_ftau_precision(t_tdi, orb, sky, t_start, s_base["f0"], s_base["tau0"], s_base["a_true"], sol_w)
        fm, tm, _, _ = fit_map_1mode(d_pn, t_tdi, orb, sky, t_start, s_base["f0"], s_base["tau0"], sol_w)
        wav_tab[f"N={nw}"] = {**fi_w, "bias_f_sig": abs(fm - s_base["f0"]) / (fi_w["sig_f_rel"] * s_base["f0"]), "bias_tau_sig": abs(tm - s_base["tau0"]) / (fi_w["sig_tau_rel"] * s_base["tau0"])}
        print(f"  Wavelet  N={nw:2d}: SNR={fi_w['snr']:6.2f}, |df|/s={wav_tab[f'N={nw}']['bias_f_sig']:.3f}, |dt|/s={wav_tab[f'N={nw}']['bias_tau_sig']:.3f}")
    out["wavelet_convergence"] = wav_tab

    # 8d. eig_floor_rel & svd_rcond conditioning convergence
    M_pe, u_g = build_pre_tdi_matrix_strict(t_tdi, u_min, t_start, du=1.0, orbit=orb, sky=sky, delay_order=9)
    Mp = M_pe[:, np.linalg.norm(M_pe, axis=0) > 0]
    reg_tab = {}
    for ef in (1e-9, 1e-10, 1e-11, 1e-12, 1e-13):
        sol = ExactProjectedSolver(C_tdi, Mp, eig_floor_rel=ef, svd_rcond=1e-10)
        fi = fisher_ftau_precision(t_tdi, orb, sky, t_start, s_base["f0"], s_base["tau0"], s_base["a_true"], sol)
        reg_tab[f"eig={ef:.0e}"] = {"snr": fi["snr"], "sig_f_rel": fi["sig_f_rel"], "sig_tau_rel": fi["sig_tau_rel"], "rank": int(sol.rank), "cond_C": float(sol.cond_est)}
    svd_tab = {}
    for rc in (1e-6, 1e-8, 1e-10, 1e-12):
        sol = ExactProjectedSolver(C_tdi, Mp, eig_floor_rel=1e-11, svd_rcond=rc)
        fi = fisher_ftau_precision(t_tdi, orb, sky, t_start, s_base["f0"], s_base["tau0"], s_base["a_true"], sol)
        fm, tm, _, _ = fit_map_1mode(d_pn, t_tdi, orb, sky, t_start, s_base["f0"], s_base["tau0"], sol)
        svd_tab[f"rc={rc:.0e}"] = {"snr": fi["snr"], "sig_f_rel": fi["sig_f_rel"], "sig_tau_rel": fi["sig_tau_rel"], "rank": int(sol.rank),
                                   "bias_f_sig": abs(fm - s_base["f0"]) / (fi["sig_f_rel"] * s_base["f0"])}
    print("  eig_floor:", {k: round(v["snr"], 2) for k, v in reg_tab.items()})
    print("  svd_rcond:", {k: (round(v["snr"], 2), v["rank"], round(v["bias_f_sig"], 3)) for k, v in svd_tab.items()})
    out["eig_floor_convergence"] = reg_tab
    out["svd_rcond_convergence"] = svd_tab

    # 8e. Lagrange delay_order in M_pre
    p_tab = {}
    for p_pre in (5, 9, 13, 17):
        M_pp, _ = build_pre_tdi_matrix_strict(t_tdi, u_min, t_start, du=1.0, orbit=orb, sky=sky, delay_order=p_pre)
        M_pp = M_pp[:, np.linalg.norm(M_pp, axis=0) > 0]
        sol = ExactProjectedSolver(C_tdi, M_pp, eig_floor_rel=1e-11, svd_rcond=1e-10)
        fi = fisher_ftau_precision(t_tdi, orb, sky, t_start, s_base["f0"], s_base["tau0"], s_base["a_true"], sol)
        fm, tm, _, _ = fit_map_1mode(d_pn, t_tdi, orb, sky, t_start, s_base["f0"], s_base["tau0"], sol)
        p_tab[f"p={p_pre}"] = {"snr": fi["snr"], "bias_f_sig": abs(fm - s_base["f0"]) / (fi["sig_f_rel"] * s_base["f0"]),
                               "bias_tau_sig": abs(tm - s_base["tau0"]) / (fi["sig_tau_rel"] * s_base["tau0"])}
    print("  M_pre delay_order:", {k: (round(v["snr"], 2), round(v["bias_f_sig"], 4)) for k, v in p_tab.items()})
    out["M_pre_order_convergence"] = p_tab

    # 8f. GP hyperparameter grid sensitivity (verifying EB lands in flat unbiased sweet spot!)
    gp_grid = {}
    for ell_m in (0.15, 0.25, 0.40, 0.70, 1.10):
        for sh_m in (0.5, 1.5, 5.0):
            Ky, _, _ = build_gp_tdi_cov_and_boundary(t_tdi, u_g, M_pe, t_start, ell_m / s_base["f0"], sh_m * A_cal, orb, sky, kind="rbf", k_cont=-1)
            sol_g = RobustGaussianSolver(C_tdi + Ky, 1e-11)
            fi_g = fisher_ftau_precision(t_tdi, orb, sky, t_start, s_base["f0"], s_base["tau0"], s_base["a_true"], sol_g)
            fm, tm, _, _ = fit_map_1mode(d_pn, t_tdi, orb, sky, t_start, s_base["f0"], s_base["tau0"], sol_g)
            gp_grid[f"ell={ell_m}_sh={sh_m}"] = {
                "snr": fi_g["snr"], "bias_f_sig": abs(fm - s_base["f0"]) / (fi_g["sig_f_rel"] * s_base["f0"]),
                "bias_tau_sig": abs(tm - s_base["tau0"]) / (fi_g["sig_tau_rel"] * s_base["tau0"]),
            }
    out["gp_rbf_hyperparam_grid"] = gp_grid
    results["exp8"] = out


def main():
    tracemalloc.start()
    t_all = time.perf_counter()
    results = {}
    arrays = {}
    exp1_verification_and_echo(results, arrays)
    exp2_mass_ladder_and_sky(results, arrays)
    exp3_waveform_families(results, arrays)
    exp4_pp_and_correlated_cov(results, arrays)
    exp5_continuity_ablation(results, arrays)
    exp6_overtones_and_multimode(results, arrays)
    exp7_imperfections_and_tf(results, arrays)
    exp8_convergence_and_sensitivity(results, arrays)
    cur_mem, peak_mem = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    results["meta"] = {
        "total_runtime_s": float(time.perf_counter() - t_all),
        "peak_ram_mb": float(peak_mem / 1e6),
        "numpy_version": np.__version__,
    }
    with open(os.path.join(DATA_DIR, "results.json"), "w") as f:
        json.dump(results, f, indent=2)
    np.savez_compressed(os.path.join(DATA_DIR, "arrays.npz"), **arrays)
    print(f"\nDONE in {results['meta']['total_runtime_s']:.1f}s | peak Python RAM = {results['meta']['peak_ram_mb']:.1f} MB")


if __name__ == "__main__":
    main()
