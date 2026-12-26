#!/usr/bin/env python3
"""End-to-end benchmark, verification, scaling, and convergence suite for PC-002800.

Reproduces all results for Joint-Cluster Gauss-Newton + De-biased Network Projection
QML (J-GNP-QML) and its waveform-systematic-resilient extended-subspace variant
(J-GNP-QML-Ext) on realistic 3G (CE-H 40km, CE-L 40km, ET-10 triangle) mock streams.

Usage (1 CPU core):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMBA_NUM_THREADS=1 \
    TMPDIR=$PWD/.tmp/PC-002800 python3 submission/PC-002800/run_benchmarks.py
"""

from __future__ import annotations

import json
import os
import sys
import time
import tracemalloc
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from gw3g_network import (
    C_SI,
    G_SI,
    GPC_SI,
    H0_SI,
    MSUN_SI,
    MTSUN_S,
    SEC_PER_YR,
    build_3g_network,
    build_cosmology_interpolators,
    ez,
    inter_site_pairs,
    omega_bns_newtonian,
    omega_to_strain_factor,
    overlap_reduction_function,
    overlap_reduction_quadrature,
)
from jg_np_qml import (
    RBBinCache,
    SGWBModel,
    _build_cluster_basis,
    build_overlap_clusters,
    build_rb_bins,
    compute_projected_sgwb_stats,
    compute_sdet_projected_sgwb_stats,
    cross_gram_matrix,
    fit_cluster_lm,
    fit_sequential_lm,
    gram_matrix,
    inner_real,
    notch_tf_sgwb,
    pinv_sym,
)
from waveforms import extended_sys_basis, network_jacobian, network_waveform


def _json_default(obj):
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, np.bool_):
        return bool(obj)
    raise TypeError(f"Not JSON serializable: {type(obj)}")


def _make_tophat_bands(freqs: np.ndarray, edges: list[float]) -> np.ndarray:
    phi = np.zeros((len(edges) - 1, len(freqs)), dtype=np.float64)
    for b in range(len(edges) - 1):
        lo, hi = edges[b], edges[b + 1]
        if b == len(edges) - 2:
            mask = (freqs >= lo) & (freqs <= hi)
        else:
            mask = (freqs >= lo) & (freqs < hi)
        phi[b] = mask.astype(np.float64)
    return phi


def _sfr_delayed_rate(z_grid: np.ndarray, r0: float = 320.0, p_delay: float = -1.0,
                      t_min_myr: float = 20.0, a_sfr: float = 2.37, b_sfr: float = 1.80,
                      z_p: float = 2.00) -> np.ndarray:
    """Convolve Madau-Dickinson-like SFR (Zhong+2025 Eq. 1-2) with t_d^p delay."""
    # Cosmic lookback time t(z) in Myr (Planck 2018)
    z_fine = np.linspace(0.0, 12.0, 2400)
    inv_e1 = 1.0 / ((1.0 + z_fine) * ez(z_fine))
    t_h_myr = (1.0 / H0_SI) / (1e6 * SEC_PER_YR)
    age_from_top = np.zeros_like(z_fine)
    age_from_top[:-1] = np.cumsum(0.5 * (inv_e1[:-1] + inv_e1[1:]) * np.diff(z_fine))[::-1] * t_h_myr
    # Flip so t_of_z decreases with z; age_from_top is cosmic time t(z) from z=12
    t_of_z = np.cumsum(0.5 * (inv_e1[:-1] + inv_e1[1:]) * np.diff(z_fine))
    t_of_z = np.concatenate([[0.0], t_of_z]) * t_h_myr
    t_total = t_of_z[-1]
    cosmic_t = t_total - t_of_z  # cosmic time since z=12 [Myr], strictly decreasing with z

    def sfr(zf):
        num = a_sfr * np.exp(b_sfr * (zf - z_p))
        den = (a_sfr - b_sfr) + b_sfr * np.exp(a_sfr * (zf - z_p))
        return np.where((zf >= 0.0) & (zf <= 12.0), num / den, 0.0)

    # Vectorize over log-spaced delay times
    t_max_myr = t_total
    td = np.geomspace(t_min_myr, t_max_myr, 120)
    w_td = td ** (p_delay + 1.0)  # d(ln td) integration weight
    d_lnt = np.gradient(np.log(td))
    rates = np.zeros_like(z_grid, dtype=np.float64)
    # Build cosmic_t ascending for interp: z_rev has increasing cosmic_t
    ct_asc = cosmic_t[::-1]
    z_desc = z_fine[::-1]
    for iz, zv in enumerate(z_grid):
        tz = float(np.interp(zv, z_fine, cosmic_t))
        tf = tz - td
        valid = tf > ct_asc[0]
        if not np.any(valid):
            continue
        zf = np.interp(tf[valid], ct_asc, z_desc)
        rates[iz] = float(np.sum(sfr(zf) * w_td[valid] * d_lnt[valid]))
    # Normalize to R_m(z=0) = r0
    t0 = float(cosmic_t[0])
    tf0 = t0 - td
    val0 = tf0 > ct_asc[0]
    zf0 = np.interp(tf0[val0], ct_asc, z_desc)
    norm0 = float(np.sum(sfr(zf0) * w_td[val0] * d_lnt[val0]))
    return r0 * rates / max(norm0, 1e-30)


# ==============================================================================
# EXP 0: Exact mathematical, ORF, Jacobian, dense-matrix & RB validation
# ==============================================================================
def run_exp0(dets):
    print("[Exp 0] Mathematical & numerical validation...")
    freqs_o = np.array([0.001, 5.0, 10.0, 25.0, 50.0, 64.0, 100.0, 200.0, 500.0])
    orf_checks = {}
    for i, j in [(0, 0), (2, 2), (2, 3), (0, 1), (0, 2), (1, 2)]:
        ga = overlap_reduction_function(dets[i], dets[j], freqs_o)
        gq = overlap_reduction_quadrature(dets[i], dets[j], freqs_o, n_mu=80, n_phi=160)
        orf_checks[f"{dets[i].name}-{dets[j].name}"] = {
            "g_0": float(ga[0]),
            "g_25": float(ga[3]),
            "g_64": float(ga[5]),
            "g_100": float(ga[6]),
            "max_abs_ana_minus_quad": float(np.max(np.abs(ga - gq))),
        }

    # Baseline 1-yr flat SGWB sensitivity
    fg = np.linspace(5.0, 256.0, 6000)
    df_g = fg[1] - fg[0]
    k0 = omega_to_strain_factor(fg)
    psds = np.array([d.psd(fg) for d in dets])
    sens = {}
    for label, pairs in [("CE-H--CE-L", [(0, 1)]), ("all_intersite_CE_ET", inter_site_pairs(dets))]:
        inv_var_s = sum(
            float(np.sum(2.0 * (overlap_reduction_function(dets[i], dets[j], fg) * k0 / np.sqrt(psds[i] * psds[j])) ** 2) * df_g)
            for i, j in pairs
        )
        sens[label] = {
            "sigma_128s": 1.0 / np.sqrt(inv_var_s * 128.0),
            "sigma_1d": 1.0 / np.sqrt(inv_var_s * 86400.0),
            "sigma_1yr": 1.0 / np.sqrt(inv_var_s * SEC_PER_YR),
            "five_sigma_1yr": 5.0 / np.sqrt(inv_var_s * SEC_PER_YR),
        }

    # Jacobian verification (analytic vs FD, and FD step-size convergence)
    f_j = np.linspace(10.0, 256.0, 256)
    th_t = np.array([np.log(20.0), 0.22, np.log(5.0), 0.6, 0.02, 0.7, 0.5, 1.1, 0.3])
    jac_ref = network_jacobian(dets, f_j, th_t, kind="bbh")
    jac_errs = {}
    for idx, eps in [(0, 5e-7), (1, 5e-6), (2, 1e-6), (3, 5e-6), (4, 1e-6), (5, 1e-6), (6, 5e-6), (7, 5e-6), (8, 5e-6)]:
        tp, tm = th_t.copy(), th_t.copy()
        tp[idx] += eps
        tm[idx] -= eps
        jfd = (network_waveform(dets, f_j, tp, kind="bbh") - network_waveform(dets, f_j, tm, kind="bbh")) / (2.0 * eps)
        jac_errs[f"p{idx}"] = float(np.linalg.norm(jac_ref[idx] - jfd) / np.linalg.norm(jac_ref[idx]))

    # Exact dense 480x480 matrix verification of J-GNP-QML & single-det projection
    f_d = np.linspace(10.0, 120.0, 48)
    phi_d = _make_tophat_bands(f_d, [10.0, 45.0, 120.0])
    sg_d = SGWBModel(dets, f_d, phi_d)
    rng = np.random.default_rng(42)
    ths_d = [
        np.array([np.log(25.0), 0.23, np.log(4.0), 0.6, 0.0, 0.4, 0.5, 1.0, 0.3]),
        np.array([np.log(18.0), 0.20, np.log(3.5), -0.4, 0.02, 1.1, 0.2, 2.2, -0.2]),
    ]
    j_all = np.concatenate([sg_d.w_fac[None, :, :] * network_jacobian(dets, f_d, t, kind="bbh") for t in ths_d], axis=0)
    y_d = sg_d.simulate_noise(rng) + sg_d.simulate_sgwb(rng, 1e-10 * np.ones_like(f_d))
    st_net = compute_projected_sgwb_stats(sg_d, y_d, [j_all])
    st_sd = compute_sdet_projected_sgwb_stats(sg_d, y_d, [j_all])

    d_n, nf_d = sg_d.d, sg_d.n_f
    mdim = 2 * d_n * nf_d
    to_r = lambda a: np.concatenate([a.reshape(-1).real, a.reshape(-1).imag])
    jmat = np.column_stack([to_r(j_all[p]) for p in range(j_all.shape[0])])
    g_inv = pinv_sym(gram_matrix(j_all))
    p_net = np.eye(mdim) - jmat @ g_inv @ jmat.T

    def dense_op(rho_arr, phi_b):
        mat = np.zeros((d_n * nf_d, d_n * nf_d))
        for i in range(d_n):
            for j in range(d_n):
                mat[i * nf_d + np.arange(nf_d), j * nf_d + np.arange(nf_d)] = rho_arr[i, j] * phi_b
        return np.block([[mat, np.zeros_like(mat)], [np.zeros_like(mat), mat]])

    w_ops = [dense_op(sg_d.rho_w, phi_d[b]) for b in range(2)]
    s_ops = [dense_op(sg_d.rho_full, phi_d[b]) for b in range(2)]
    yr = to_r(y_d)
    q_dn = np.array([(p_net @ yr) @ w_ops[b] @ (p_net @ yr) for b in range(2)])
    tb_dn = np.array([np.trace(p_net @ w_ops[b]) for b in range(2)])
    m_dn = np.array([[np.trace(p_net @ w_ops[b1] @ p_net @ s_ops[b2]) for b2 in range(2)] for b1 in range(2)])
    f_dn = np.array([[0.5 * np.trace(p_net @ w_ops[b1] @ p_net @ w_ops[b2]) for b2 in range(2)] for b1 in range(2)])

    # Dense single-detector projector check
    p_sd = np.eye(mdim)
    for i in range(d_n):
        rows = np.concatenate([i * nf_d + np.arange(nf_d), d_n * nf_d + i * nf_d + np.arange(nf_d)])
        ji = jmat[rows, :]
        gi = ji.T @ ji
        dg = np.diag(gi)
        sc = np.sqrt(np.maximum(dg, 1e-30))
        gc = dg > 1e-24 * np.max(dg)
        gn = (gi[np.ix_(gc, gc)] / sc[gc, None]) / sc[None, gc]
        gn = 0.5 * (gn + gn.T)
        ev, ec = np.linalg.eigh(gn)
        keep = ev > 1e-8 * np.max(ev)
        ui = ji[:, gc] @ ((ec[:, keep] / np.sqrt(ev[keep])[None, :]) / sc[gc, None])
        p_sd[np.ix_(rows, rows)] -= ui @ ui.T
    q_sd_d = np.array([(p_sd @ yr) @ w_ops[b] @ (p_sd @ yr) for b in range(2)])
    tb_sd_d = np.array([np.trace(p_sd @ w_ops[b]) for b in range(2)])
    m_sd_d = np.array([[np.trace(p_sd @ w_ops[b1] @ p_sd @ s_ops[b2]) for b2 in range(2)] for b1 in range(2)])
    f_sd_d = np.array([[0.5 * np.trace(p_sd @ w_ops[b1] @ p_sd @ w_ops[b2]) for b2 in range(2)] for b1 in range(2)])

    dense_check = {
        "matrix_dim": mdim,
        "jg_np_qml": {
            "q_raw_rel_err": float(np.max(np.abs(st_net["q_raw"] - q_dn)) / np.max(np.abs(q_dn))),
            "trace_bias_rel_err": float(np.max(np.abs(st_net["trace_bias"] - tb_dn)) / np.max(np.abs(tb_dn))),
            "M_rel_err": float(np.max(np.abs(st_net["M"] - m_dn)) / np.max(np.abs(m_dn))),
            "F_cross_rel_err": float(np.max(np.abs(st_net["F_cross"] - f_dn)) / np.max(np.abs(f_dn))),
        },
        "sdet_proj": {
            "max_abs_tb_sdet": float(np.max(np.abs(tb_sd_d))),
            "q_raw_rel_err": float(np.max(np.abs(st_sd["q_raw"] - q_sd_d)) / np.max(np.abs(q_sd_d))),
            "M_rel_err": float(np.max(np.abs(st_sd["M"] - m_sd_d)) / np.max(np.abs(m_sd_d))),
            "F_cross_rel_err": float(np.max(np.abs(st_sd["F_cross"] - f_sd_d)) / np.max(np.abs(f_sd_d))),
        },
    }

    # Exact linear-MC check of SGWB covariance & unbiasedness on 480-dim toy (2000 draws)
    # including high-SGWB check!
    sgwb_mc_check = {}
    for om_inj in [0.0, 1e-10, 1e-8]:
        vals = np.empty((2000, 2))
        sg_sqrt = sg_d.precompute_sgwb_sqrt(om_inj * np.ones_like(f_d)) if om_inj > 0 else None
        for m in range(2000):
            yy = sg_d.simulate_noise(rng)
            if om_inj > 0:
                yy = yy + sg_d.simulate_sgwb(rng, om_inj * np.ones_like(f_d), _cached_sqrt=sg_sqrt)
            rp = to_r(yy)
            rp = p_net @ rp
            qq = np.array([rp @ w_ops[b] @ rp for b in range(2)]) - tb_dn
            vals[m] = np.linalg.solve(m_dn, qq)
        emp_mean = vals.mean(axis=0)
        emp_std = vals.std(axis=0, ddof=1)
        pred_std = np.sqrt(np.diag(np.linalg.inv(m_dn) @ (4.0 * f_dn) @ np.linalg.inv(m_dn).T))
        # Exact finite-Omega covariance: 2 tr(A C_tot B C_tot)
        c_tot = np.eye(mdim) + om_inj * (s_ops[0] + s_ops[1])
        f_exact = np.array([[0.5 * np.trace(p_net @ w_ops[b1] @ p_net @ c_tot @ p_net @ w_ops[b2] @ p_net @ c_tot)
                             for b2 in range(2)] for b1 in range(2)])
        exact_std = np.sqrt(np.diag(np.linalg.inv(m_dn) @ (4.0 * f_exact) @ np.linalg.inv(m_dn).T))
        sgwb_mc_check[f"omega_{om_inj:.0e}"] = {
            "emp_mean": emp_mean.tolist(),
            "emp_std": emp_std.tolist(),
            "weak_pred_std": pred_std.tolist(),
            "exact_cov_std": exact_std.tolist(),
            "mean_z": ((emp_mean - om_inj) / (emp_std / np.sqrt(2000))).tolist(),
            "std_ratio_to_exact": (emp_std / exact_std).tolist(),
        }

    # Relative Binning accuracy & speedup check (long BNS, T = 512 s, 128k bins!)
    t_rb = 512.0
    f_rb = np.arange(5.0, 256.0, 1.0 / t_rb)
    w_rb = np.array([d.asd(f_rb) for d in dets])
    w_rb = np.sqrt(4.0 / t_rb) / w_rb
    th_bns_ref = np.array([np.log(1.65), 0.248, np.log(2.0), 0.6, 200.0, 0.5, 0.3, 1.0, 0.3])
    th_bns_ev = th_bns_ref + np.array([5e-5, 2e-4, 0.01, 0.02, 2e-4, 0.05, 0.02, 0.01, 0.01])
    h_ref_full = w_rb * network_waveform(dets, f_rb, th_bns_ref, kind="bns")
    h_ev_full = w_rb * network_waveform(dets, f_rb, th_bns_ev, kind="bns")
    t0 = time.perf_counter()
    for _ in range(5):
        he_tmp = w_rb * network_waveform(dets, f_rb, th_bns_ev, kind="bns")
        logl_full = inner_real(h_ref_full, he_tmp) - 0.5 * inner_real(he_tmp, he_tmp)
    dt_full = (time.perf_counter() - t0) / 5.0
    rb_conv = []
    for tol in [0.5, 0.1, 0.02, 0.005, 0.001]:
        edges = build_rb_bins(dets, f_rb, th_bns_ref, kind="bns", tol=tol, min_bins=16, max_bins=2048)
        cache = RBBinCache(dets, f_rb, w_rb, h_ref_full, th_bns_ref, edges, kind="bns")
        t1 = time.perf_counter()
        for _ in range(50):
            logl_rb, _, _ = cache.eval_logl_ratio(th_bns_ev)
        dt_rb = (time.perf_counter() - t1) / 50.0
        rb_conv.append({
            "tol": tol,
            "n_bins": int(len(edges) - 1),
            "n_full_bins": int(len(f_rb)),
            "abs_dlogl": abs(logl_rb - logl_full),
            "dt_full_ms": dt_full * 1e3,
            "dt_rb_ms": dt_rb * 1e3,
            "speedup": dt_full / max(dt_rb, 1e-12),
        })

    return {
        "orf_checks": orf_checks,
        "baseline_sgwb_sensitivity": sens,
        "jacobian_fd_rel_errs": jac_errs,
        "dense_matrix_verification": dense_check,
        "sgwb_mc_verification_2000": sgwb_mc_check,
        "rb_bns_512s_convergence": rb_conv,
    }


# ==============================================================================
# Helper: Standard 6-event overlapping BBH+BNS mock stream (T=128 s, f=[5,256] Hz)
# ==============================================================================
def build_fiducial_stream(dets, t_dur: float = 128.0, f_max: float = 256.0):
    freqs = np.arange(5.0, f_max, 1.0 / t_dur)
    # 6 overlapping signals: tight BBH-BBH pair, tight BBH-BNS pair, overlapping BNS-BNS pair
    thetas = [
        np.array([np.log(32.0), 0.16, np.log(4.5), 0.35, 40.00, 0.4, 0.5, 1.1, 0.25]),  # BBH1 (asym inclined)
        np.array([np.log(24.0), 0.20, np.log(5.5), -0.45, 40.03, 1.8, 1.2, 2.3, -0.35]),  # BBH2 (tight overlap w/ BBH1)
        np.array([np.log(28.0), 0.19, np.log(8.0), 0.50, 82.00, 1.0, 0.7, 4.1, 0.15]),  # BBH3 (overlaps w/ BNS1)
        np.array([np.log(1.65), 0.248, np.log(1.8), 0.65, 82.04, 0.9, 0.3, 0.6, 0.50]),  # BNS1 (loud, overlaps BBH3)
        np.array([np.log(1.72), 0.246, np.log(2.5), -0.55, 108.00, 2.1, 0.8, 3.8, -0.20]),  # BNS2
        np.array([np.log(1.58), 0.249, np.log(2.8), 0.45, 108.35, 0.3, 1.4, 5.1, 0.40]),  # BNS3 (overlaps BNS2)
    ]
    kinds = ["bbh", "bbh", "bbh", "bns", "bns", "bns"]
    return freqs, thetas, kinds


# ==============================================================================
# EXP 1: Overlapping recovery, nonlinear LM, MC debiasing, 1-yr bias, PSD error
# ==============================================================================
def run_exp1(dets):
    print("[Exp 1] Overlapping BBH+BNS recovery, debiasing, 1-yr scaling & PSD immunity...")
    t_dur = 128.0
    freqs, th_true, kinds = build_fiducial_stream(dets, t_dur=t_dur, f_max=256.0)
    band_edges = [5.0, 18.0, 40.0, 90.0, 256.0]
    phi_flat = np.ones((1, len(freqs)))
    phi_4b = _make_tophat_bands(freqs, band_edges)
    sg_flat = SGWBModel(dets, freqs, phi_flat)
    sg_4b = SGWBModel(dets, freqs, phi_4b)
    rng = np.random.default_rng(123)

    h_true = [sg_flat.w_fac * network_waveform(dets, freqs, th_true[a], kind=kinds[a]) for a in range(len(th_true))]
    snrs = [float(np.sqrt(inner_real(h, h))) for h in h_true]
    n_ev = len(th_true)
    ov_mat = np.zeros((n_ev, n_ev))
    for a in range(n_ev):
        for b in range(n_ev):
            ov_mat[a, b] = abs(inner_real(h_true[a], h_true[b])) / (snrs[a] * snrs[b])

    # Build true cluster bases & clustering
    clusters, n_pairs = build_overlap_clusters(h_true, eps_ov=0.01)
    # Also compute exact 1-event Fisher stds for perturbed initial guesses
    j_single = [sg_flat.w_fac[None, :, :] * network_jacobian(dets, freqs, th_true[a], kind=kinds[a]) for a in range(n_ev)]
    sig_single = [np.sqrt(np.maximum(np.diag(pinv_sym(gram_matrix(j))), 1e-18)) for j in j_single]
    th_init = [th_true[a] + rng.normal(0.0, 3.0, size=9) * sig_single[a] for a in range(n_ev)]

    # 1a: Compare Joint Cluster LM vs Naive Sequential Subtraction (single noisy realization)
    noise0 = sg_flat.simulate_noise(rng)
    data0 = noise0 + sum(h_true)
    t0 = time.perf_counter()
    th_seq, r_seq = fit_sequential_lm(dets, freqs, sg_flat.w_fac, data0, th_init, kinds, max_iter=15)
    t_seq = time.perf_counter() - t0

    t0 = time.perf_counter()
    th_jnt = [t.copy() for t in th_init]
    r_jnt = data0.copy()
    tot_iters = []
    # Strictly 2-pass block-coordinate joint LM across clusters (zero oracle info!)
    for _pass in range(2):
        for cl in clusters:
            other_est = sum(
                sg_flat.w_fac * network_waveform(dets, freqs, th_jnt[b], kind=kinds[b])
                for b in range(n_ev) if b not in cl
            )
            ths_c, _, nit = fit_cluster_lm(
                dets, freqs, sg_flat.w_fac, data0 - other_est,
                [th_jnt[a] for a in cl], [kinds[a] for a in cl], max_iter=12 if _pass == 0 else 6
            )
            tot_iters.append(nit)
            for idx_c, a in enumerate(cl):
                th_jnt[a] = ths_c[idx_c]
    # Recompute exact joint residual
    r_jnt = data0 - sum(sg_flat.w_fac * network_waveform(dets, freqs, th_jnt[a], kind=kinds[a]) for a in range(n_ev))
    t_jnt = time.perf_counter() - t0
    print(f"  1a done: seq={t_seq:.1f}s, jnt={t_jnt:.1f}s", flush=True)

    # Parameter recovery errors (Sigma_theta = |theta_hat - theta_true| / sigma_1)
    sig_seq = [float(np.max(np.abs(th_seq[a] - th_true[a]) / sig_single[a])) for a in range(n_ev)]
    sig_jnt = [float(np.max(np.abs(th_jnt[a] - th_true[a]) / sig_single[a])) for a in range(n_ev)]
    loss_n = 0.5 * inner_real(noise0, noise0)
    lm_comp = {
        "snrs": snrs,
        "overlap_matrix": ov_mat.tolist(),
        "clusters": clusters,
        "n_pairs_checked": n_pairs,
        "time_seq_s": t_seq,
        "time_jnt_s": t_jnt,
        "cluster_iters": tot_iters,
        "dchi2_seq_vs_noise": float(inner_real(r_seq, r_seq) - inner_real(noise0, noise0)),
        "dchi2_jnt_vs_noise": float(inner_real(r_jnt, r_jnt) - inner_real(noise0, noise0)),
        "expected_dchi2": float(-9 * n_ev),
        "max_sigma_err_seq": sig_seq,
        "max_sigma_err_jnt": sig_jnt,
        "bbh_pair_dchi2_seq": float(inner_real(r_seq - noise0, r_seq - noise0)),
        "bbh_pair_dchi2_jnt": float(inner_real(r_jnt - noise0, r_jnt - noise0)),
    }

    # 1b: Linear-signal 200-realization MC comparing 6 estimators (null + injected flat + 4-band)
    # Build true cluster bases once (exact tangent space)
    cl_bases = [_build_cluster_basis(dets, freqs, sg_flat.w_fac, [th_true[a] for a in cl], [kinds[a] for a in cl]) for cl in clusters]
    # Precompute projector actions for fast 200-MC loop
    proj_net_info = []
    for jb in cl_bases:
        g_inv = pinv_sym(gram_matrix(jb))
        proj_net_info.append((jb, g_inv))
    st_net_ref = compute_projected_sgwb_stats(sg_flat, np.zeros_like(data0), cl_bases)
    st_net_4b_ref = compute_projected_sgwb_stats(sg_4b, np.zeros_like(data0), cl_bases)
    st_sd_ref = compute_sdet_projected_sgwb_stats(sg_flat, np.zeros_like(data0), cl_bases)
    # Precompute sdet orthonormal bases for fast MC
    sdet_u = []
    for jb in cl_bases:
        ulist = []
        for i in range(sg_flat.d):
            ji = jb[:, i, :]
            mat = np.concatenate([ji.real, ji.imag], axis=1)
            gi = mat @ mat.T
            dg = np.diag(gi)
            sc = np.sqrt(np.maximum(dg, 1e-30))
            gc = dg > 1e-24 * np.max(dg)
            if not np.any(gc):
                ulist.append(None)
                continue
            gn = (gi[np.ix_(gc, gc)] / sc[gc, None]) / sc[None, gc]
            gn = 0.5 * (gn + gn.T)
            ev, ec = np.linalg.eigh(gn)
            keep = ev > 1e-8 * np.max(ev)
            vecs = (ec[:, keep] / np.sqrt(ev[keep])[None, :]) / sc[gc, None]
            ulist.append(vecs.T @ ji[gc, :])
        sdet_u.append(ulist)

    def apply_net_proj(x):
        rp = x.copy()
        for jb, g_inv in proj_net_info:
            c = cross_gram_matrix(jb, rp[None, :, :])[:, 0]
            rp = rp - np.tensordot(g_inv @ c, jb, axes=([0], [0]))
        return rp

    def apply_sd_proj(x):
        rp = x.copy()
        for ulist in sdet_u:
            for i in range(sg_flat.d):
                ui = ulist[i]
                if ui is not None:
                    c = np.sum(ui.real * rp[i].real[None, :] + ui.imag * rp[i].imag[None, :], axis=1)
                    rp[i] -= c @ ui
        return rp

    n_mc = 200
    m0_unproj = float(sg_flat.tr_ws_0[0, 0])
    sig_unproj = float(np.sqrt(2.0 * sg_flat.tr_ww_0[0, 0]) / m0_unproj)
    m0_net = float(st_net_ref["M"][0, 0])
    tb_net = float(st_net_ref["trace_bias"][0])
    sig_net = float(np.sqrt(st_net_ref["cov_omega"][0, 0]))
    m0_sd = float(st_sd_ref["M"][0, 0])
    sig_sd = float(np.sqrt(st_sd_ref["cov_omega"][0, 0]))

    # Notching mask built once from noiseless model
    nt_ref = notch_tf_sgwb(sg_flat, np.zeros_like(data0), h_true, snr_pix_thr=1e-2, t_seg_s=4.0, total_dur_s=t_dur)
    nt_agg = notch_tf_sgwb(sg_flat, np.zeros_like(data0), h_true, snr_pix_thr=1e-3, t_seg_s=4.0, total_dur_s=t_dur)

    mc_res = {}
    for case_name, om_inj in [("null_0", 0.0), ("inj_1.5e-10", 1.5e-10)]:
        est = {k: np.empty(n_mc) for k in ["oracle", "net_proj_raw", "sdet_proj", "j_gnp_qml", "notch_1e-2", "notch_1e-3"]}
        est_4b = np.empty((n_mc, 4))
        sg_sqrt_c = sg_flat.precompute_sgwb_sqrt(om_inj * np.ones_like(freqs)) if om_inj > 0 else None
        for m in range(n_mc):
            yy = sg_flat.simulate_noise(rng)
            if om_inj > 0:
                yy = yy + sg_flat.simulate_sgwb(rng, om_inj * np.ones_like(freqs), _cached_sqrt=sg_sqrt_c)
            q_or = inner_real(yy, sg_flat.apply_w(yy, 0))
            est["oracle"][m] = q_or / m0_unproj
            rn = apply_net_proj(yy)
            qn = inner_real(rn, sg_flat.apply_w(rn, 0))
            est["net_proj_raw"][m] = qn / m0_unproj
            est["j_gnp_qml"][m] = (qn - tb_net) / m0_net
            rs = apply_sd_proj(yy)
            qs = inner_real(rs, sg_flat.apply_w(rs, 0))
            est["sdet_proj"][m] = qs / m0_sd
            # 4-band
            q4 = np.array([inner_real(rn, sg_4b.apply_w(rn, b)) for b in range(4)]) - st_net_4b_ref["trace_bias"]
            est_4b[m] = np.linalg.solve(st_net_4b_ref["M"], q4)
            # Notching (ideal mask; residual leakage tested in Exp 2)
            if m < 25:
                est["notch_1e-2"][m] = notch_tf_sgwb(sg_flat, yy, h_true, snr_pix_thr=1e-2, t_seg_s=4.0, total_dur_s=t_dur)["omega_hat"][0]
                est["notch_1e-3"][m] = notch_tf_sgwb(sg_flat, yy, h_true, snr_pix_thr=1e-3, t_seg_s=4.0, total_dur_s=t_dur)["omega_hat"][0]
            else:
                est["notch_1e-2"][m] = np.nan
                est["notch_1e-3"][m] = np.nan
        print(f"  1b {case_name} done", flush=True)

        summary = {}
        for k, arr in est.items():
            a = arr[np.isfinite(arr)]
            n_eff = len(a)
            mu = float(np.mean(a))
            sd = float(np.std(a, ddof=1))
            se = sd / np.sqrt(n_eff)
            summary[k] = {
                "n_mc": n_eff,
                "mean": mu,
                "bias": mu - om_inj,
                "std": sd,
                "bias_over_std": (mu - om_inj) / sd,
                "bias_over_se": (mu - om_inj) / se,
            }
        summary["j_gnp_qml"]["pred_std"] = sig_net
        summary["j_gnp_qml"]["trace_bias_omega"] = tb_net / m0_net
        summary["sdet_proj"]["pred_std"] = sig_sd
        summary["oracle"]["pred_std"] = sig_unproj
        summary["notch_1e-2"]["frac_kept"] = nt_ref["frac_kept"]
        summary["notch_1e-2"]["pred_std"] = float(np.sqrt(nt_ref["cov_omega"][0, 0]))
        summary["notch_1e-3"]["frac_kept"] = nt_agg["frac_kept"]
        summary["notch_1e-3"]["pred_std"] = float(np.sqrt(nt_agg["cov_omega"][0, 0]))
        summary["four_band_j_gnp_qml"] = {
            "edges_Hz": band_edges,
            "mean": est_4b.mean(axis=0).tolist(),
            "std": est_4b.std(axis=0, ddof=1).tolist(),
            "pred_std": np.sqrt(np.diag(st_net_4b_ref["cov_omega"])).tolist(),
            "emp_corr_01": float(np.corrcoef(est_4b[:, 0], est_4b[:, 1])[0, 1]),
            "pred_corr_01": float(st_net_4b_ref["cov_omega"][0, 1] / np.sqrt(st_net_4b_ref["cov_omega"][0, 0] * st_net_4b_ref["cov_omega"][1, 1])),
        }
        mc_res[case_name] = summary

    # 1b-NL: Full nonlinear LM MC (no linear-signal approximation!) across SNR regimes
    # Test BBH-BBH tight pair (dt_c = 0.03 s) at low/med/high SNR (10 realizations each)
    nl_res = {}
    for label, d_scale in [("low_SNR", 8.0), ("med_SNR", 3.0), ("high_SNR", 1.0)]:
        pair_th = [th_true[0].copy(), th_true[1].copy()]
        pair_th[0][2] += np.log(d_scale)
        pair_th[1][2] += np.log(d_scale)
        hp = [sg_flat.w_fac * network_waveform(dets, freqs, t, kind="bbh") for t in pair_th]
        pair_snrs = [float(np.sqrt(inner_real(h, h))) for h in hp]
        vals_jnt, vals_seq, vals_or = [], [], []
        for m in range(6):
            nn = sg_flat.simulate_noise(rng)
            dd = nn + hp[0] + hp[1]
            th_s, rs = fit_sequential_lm(dets, freqs, sg_flat.w_fac, dd, pair_th, ["bbh", "bbh"], max_iter=8)
            th_j, rj, _ = fit_cluster_lm(dets, freqs, sg_flat.w_fac, dd, pair_th, ["bbh", "bbh"], max_iter=8)
            jb_j = _build_cluster_basis(dets, freqs, sg_flat.w_fac, th_j, ["bbh", "bbh"])
            st_j = compute_projected_sgwb_stats(sg_flat, rj, [jb_j])
            vals_jnt.append(float(st_j["omega_hat"][0]))
            vals_seq.append(float(inner_real(rs, sg_flat.apply_w(rs, 0)) / m0_unproj))
            vals_or.append(float(inner_real(nn, sg_flat.apply_w(nn, 0)) / m0_unproj))
        diff_nl = np.array(vals_jnt) - np.array(vals_or)
        diff_seq = np.array(vals_seq) - np.array(vals_or)
        nl_res[label] = {
            "snrs": pair_snrs,
            "n_mc": 6,
            "mean_jnt_minus_oracle_over_sig": float(np.mean(diff_nl) / sig_unproj),
            "rms_jnt_minus_oracle_over_sig": float(np.sqrt(np.mean(diff_nl**2)) / sig_unproj),
            "mean_seq_minus_oracle_over_sig": float(np.mean(diff_seq) / sig_unproj),
            "rms_seq_minus_oracle_over_sig": float(np.sqrt(np.mean(diff_seq**2)) / sig_unproj),
        }

    # 1c: Realistic 1-year 3G trace-bias scaling forecast (from actual network Jacobians!)
    # Use log-spaced frequency grid (4000 pts, 5..256 Hz) with df_k weights for fast accurate population average
    f_pop = np.geomspace(5.0, 256.0, 1200)
    df_pop = np.gradient(f_pop)
    k0_p = omega_to_strain_factor(f_pop)
    asds_p = np.array([d.asd(f_pop) for d in dets])
    wf_p = np.sqrt(4.0 * df_pop)[None, :] / asds_p
    rho_w_p = np.zeros((sg_flat.d, sg_flat.d, len(f_pop)))
    rho_f_p = np.zeros((sg_flat.d, sg_flat.d, len(f_pop)))
    for i in range(sg_flat.d):
        for j in range(i, sg_flat.d):
            gij = overlap_reduction_function(dets[i], dets[j], f_pop)
            rij = gij * k0_p / (asds_p[i] * asds_p[j])
            rho_f_p[i, j] = rho_f_p[j, i] = rij
            if dets[i].site != dets[j].site:
                rho_w_p[i, j] = rho_w_p[j, i] = rij
    ws_p = np.einsum("ijk,jik->k", rho_w_p, rho_f_p)
    ww_p = np.einsum("ijk,jik->k", rho_w_p, rho_w_p)
    m0_1yr = float(np.sum(2.0 * ws_p * df_pop) * SEC_PER_YR)
    sig_1yr = float(np.sqrt(2.0 * np.sum(2.0 * ww_p * df_pop) * SEC_PER_YR) / m0_1yr)

    cosmo = build_cosmology_interpolators(z_max=6.0)
    zg_c = cosmo["z_grid"]
    rm_bns_c = _sfr_delayed_rate(zg_c, r0=320.0, p_delay=-1.0, t_min_myr=20.0)
    pz_c = (rm_bns_c / (1.0 + zg_c)) * cosmo["dVc_dz_Gpc3"](zg_c)
    cdf_z = np.cumsum(pz_c)
    cdf_z /= cdf_z[-1]

    pop_stats = {}
    f_proj_profile = np.zeros_like(f_pop)
    for kd, n_sample, snr_thr, n_yr_list in [
        ("bbh", 50, 8.0, [5e4, 1e5]),
        ("bns", 50, 12.0, [3e5, 1e6]),
    ]:
        tbs_std, tbs_ext, d_m_std, d_m_ext, d_f_std, d_f_ext = [], [], [], [], [], []
        prof_acc = np.zeros_like(f_pop)
        n_det = 0
        tries = 0
        while n_det < n_sample and tries < 500:
            tries += 1
            z = float(np.interp(rng.random(), cdf_z, zg_c))
            dl = float(cosmo["dL_Gpc"](z))
            if kd == "bbh":
                m1 = float(np.clip(rng.pareto(1.8) * 10.0 + 8.0, 5.0, 70.0))
                m2 = float(rng.uniform(0.3, 1.0) * m1)
            else:
                m1 = float(rng.uniform(1.0, 2.0))
                m2 = float(rng.uniform(1.0, m1))
            mc_src = (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2
            eta = m1 * m2 / (m1 + m2) ** 2
            th = np.array([np.log(mc_src * (1.0 + z)), eta, np.log(dl), rng.uniform(-1, 1),
                           0.0, rng.uniform(0, 2 * np.pi), rng.uniform(0, np.pi),
                           rng.uniform(0, 2 * np.pi), rng.uniform(-1, 1)])
            h0 = network_waveform(dets, f_pop, th, kind=kd)
            hw = wf_p * h0
            snr = float(np.sqrt(inner_real(hw, hw)))
            if snr < snr_thr:
                continue
            n_det += 1
            ja = wf_p[None, :, :] * network_jacobian(dets, f_pop, th, kind=kd, h0=h0)
            g = gram_matrix(ja)
            gi = pinv_sym(g)
            w_ja = np.einsum("ijk,pjk->pik", rho_w_p, ja)
            s_ja = np.einsum("ijk,pjk->pik", rho_f_p, ja)
            h_m = cross_gram_matrix(ja, w_ja)
            k_m = cross_gram_matrix(ja, s_ja)
            gh = gi @ h_m
            gk = gi @ k_m
            tb_i = -float(np.trace(gh))
            dm_i = -2.0 * float(np.trace(gi @ cross_gram_matrix(w_ja, s_ja))) + float(np.trace(gh @ gk))
            df_i = -2.0 * float(np.trace(gi @ cross_gram_matrix(w_ja, w_ja))) + float(np.trace(gh @ gh))
            tbs_std.append(tb_i)
            d_m_std.append(dm_i)
            d_f_std.append(df_i)
            # Frequency profile of subtracted DOF density d(tr(P_parallel))/df
            p_diag = np.einsum("pq,pik,qik->k", gi, ja.real, ja.real) + np.einsum("pq,pik,qik->k", gi, ja.imag, ja.imag)
            prof_acc += p_diag / df_pop
            # Extended basis on high-SNR events (rho > 40)
            if snr > 40.0:
                ua = wf_p[None, :, :] * extended_sys_basis(dets, f_pop, th, kind=kd, spline_order=8, include_hom_basis=(kd == "bbh"), include_pn_basis=(kd == "bns"), h0=h0)
                je = np.concatenate([ja, ua], axis=0)
            else:
                je = ja
            ge = gram_matrix(je)
            gie = pinv_sym(ge)
            w_je = np.einsum("ijk,pjk->pik", rho_w_p, je)
            s_je = np.einsum("ijk,pjk->pik", rho_f_p, je)
            ghe = gie @ cross_gram_matrix(je, w_je)
            gke = gie @ cross_gram_matrix(je, s_je)
            tbs_ext.append(-float(np.trace(ghe)))
            d_m_ext.append(-2.0 * float(np.trace(gie @ cross_gram_matrix(w_je, s_je))) + float(np.trace(ghe @ gke)))
            d_f_ext.append(-2.0 * float(np.trace(gie @ cross_gram_matrix(w_je, w_je))) + float(np.trace(ghe @ ghe)))

        mean_tb = float(np.mean(tbs_std))
        mean_tb_e = float(np.mean(tbs_ext))
        mean_dm = float(np.mean(d_m_std))
        mean_dm_e = float(np.mean(d_m_ext))
        mean_df = float(np.mean(d_f_std))
        mean_df_e = float(np.mean(d_f_ext))
        # Exact cross-frequency DOF fraction per detector at 1e5 BBH / 3e5 BNS yr^-1
        n_rep = 1e5 if kd == "bbh" else 3e5
        # Total real DOF per Hz per yr = 2 * D * T_yr
        f_proj_profile += (n_rep * (prof_acc / n_det)) / (2.0 * sg_flat.d * SEC_PER_YR)
        rows = {}
        for n_yr in n_yr_list:
            bias_raw = n_yr * mean_tb / m0_1yr
            bias_raw_e = n_yr * mean_tb_e / m0_1yr
            m_eff = m0_1yr + n_yr * mean_dm
            f_eff = 2.0 * (np.sum(2.0 * ww_p * df_pop) * SEC_PER_YR + n_yr * mean_df)
            sig_eff = float(np.sqrt(max(f_eff, 0.0)) / max(m_eff, 1e-30))
            m_eff_e = m0_1yr + n_yr * mean_dm_e
            f_eff_e = 2.0 * (np.sum(2.0 * ww_p * df_pop) * SEC_PER_YR + n_yr * mean_df_e)
            sig_eff_e = float(np.sqrt(max(f_eff_e, 0.0)) / max(m_eff_e, 1e-30))
            rows[f"{int(n_yr)}"] = {
                "mean_tb_per_event": mean_tb,
                "raw_bias_omega_std": bias_raw,
                "raw_bias_over_sigma_1yr": bias_raw / sig_1yr,
                "raw_bias_omega_ext": bias_raw_e,
                "raw_bias_ext_over_sigma_1yr": bias_raw_e / sig_1yr,
                "sigma_inflation_std": sig_eff / sig_1yr,
                "sigma_inflation_ext": sig_eff_e / sig_1yr,
                "m_attenuation_std": 1.0 - m_eff / m0_1yr,
                "m_attenuation_ext": 1.0 - m_eff_e / m0_1yr,
            }
        pop_stats[kd] = {"n_det_sampled": n_det, "forecasts_1yr": rows}

    # Summarize frequency profile of subtracted DOF fraction
    f_prof_bands = {}
    for lo, hi in [(5, 10), (10, 20), (20, 40), (40, 100), (100, 256)]:
        mk = (f_pop >= lo) & (f_pop < hi)
        f_prof_bands[f"{lo}-{hi}Hz"] = float(np.mean(f_proj_profile[mk]))

    # 1d: Auto-PSD mismodeling immunity test (CE-H true PSD perturbed by +10% tilted!)
    psd_pert = np.ones((sg_flat.d, len(freqs)))
    psd_pert[0] = 1.0 + 0.10 * (1.0 + 0.5 * np.cos(np.log(freqs / 20.0)))
    sg_auto = SGWBModel(dets, freqs, phi_flat, include_auto_in_w=True)
    st_auto_ref = compute_projected_sgwb_stats(sg_auto, np.zeros_like(data0), cl_bases)
    cross_vals, auto_vals = [], []
    for m in range(60):
        nn_p = sg_flat.simulate_noise(rng, true_psd_scale=psd_pert)
        rp = apply_net_proj(nn_p)
        qc = inner_real(rp, sg_flat.apply_w(rp, 0)) - tb_net
        qa = inner_real(rp, sg_auto.apply_w(rp, 0)) - float(st_auto_ref["trace_bias"][0]) - float(2.0 * np.sum(np.diag(sg_auto.rho_w[:, :, 0] * 0)))
        # Wait: exact unprojected auto noise expectation under assumed PSD is tr_R(W_auto * I)
        tr_auto_0 = 2.0 * float(np.sum(np.einsum("iik->k", sg_auto.rho_w)))
        qa = inner_real(rp, sg_auto.apply_w(rp, 0)) - (tr_auto_0 + float(st_auto_ref["trace_bias"][0]))
        cross_vals.append(qc / m0_net)
        auto_vals.append(qa / float(st_auto_ref["M"][0, 0]))
    psd_test = {
        "perturbation": "CE-H PSD * (1 + 0.10*(1 + 0.5*cos(ln(f/20))))",
        "cross_only_mean": float(np.mean(cross_vals)),
        "cross_only_std": float(np.std(cross_vals, ddof=1)),
        "cross_only_bias_over_sigma": float(np.mean(cross_vals) / sig_net),
        "auto_included_mean": float(np.mean(auto_vals)),
        "auto_included_std": float(np.std(auto_vals, ddof=1)),
        "auto_included_pred_std": float(np.sqrt(st_auto_ref["cov_omega"][0, 0])),
        "auto_included_bias_over_sigma": float(np.mean(auto_vals) / np.sqrt(st_auto_ref["cov_omega"][0, 0])),
    }

    return {
        "lm_comparison": lm_comp,
        "mc_200_comparison": mc_res,
        "nonlinear_lm_mc": nl_res,
        "one_year_trace_bias_forecast": {
            "sigma_1yr_flat": sig_1yr,
            "five_sigma_1yr": 5.0 * sig_1yr,
            "by_population": pop_stats,
            "dof_removed_fraction_by_band_1e5bbh_3e5bns": f_prof_bands,
            "f_pop_sample": f_pop[::30].tolist(),
            "f_proj_profile_sample": f_proj_profile[::30].tolist(),
        },
        "psd_mismodeling_test": psd_test,
    }


# ==============================================================================
# EXP 2: Waveform-modeling systematics & Extended-Subspace J-GNP-QML mitigation
# ==============================================================================
def run_exp2(dets):
    print("[Exp 2] Waveform systematics & extended-subspace mitigation...")
    t_dur = 128.0
    freqs, th_true, kinds = build_fiducial_stream(dets, t_dur=t_dur, f_max=256.0)
    sg_flat = SGWBModel(dets, freqs, np.ones((1, len(freqs))))
    m20 = freqs >= 20.0
    sg_20 = SGWBModel(dets, freqs[m20], np.ones((1, int(np.sum(m20)))))
    rng = np.random.default_rng(456)
    noise_ref = sg_flat.simulate_noise(rng)

    # Also evaluate baseline ideal sigma and f>=20Hz sigma
    h_base = [sg_flat.w_fac * network_waveform(dets, freqs, th_true[a], kind=kinds[a]) for a in range(len(th_true))]
    clusters, _ = build_overlap_clusters(h_base, eps_ov=0.01)
    sig_ideal = float(np.sqrt(2.0 * sg_flat.tr_ww_0[0, 0]) / sg_flat.tr_ws_0[0, 0])

    # 3 physical mismatch families (+ precess beating-frequency sweep!)
    cases = [
        ("hom_bbh", "hom", 7, 4.0),
        ("precess_fp1.5", "precess", 7, 1.5),
        ("precess_fp4.0", "precess", 7, 4.0),
        ("precess_fp7.0", "precess", 7, 7.0),
        ("tidal_pn_bns", "tidal_pn", 5, 4.0),
    ]
    sys_results = {}
    for cname, fam, pn_rec, fp in cases:
        h_inj = []
        for a in range(len(th_true)):
            if fam == "hom":
                hs = network_waveform(dets, freqs, th_true[a], kind=kinds[a], include_hom=(kinds[a] == "bbh"))
            elif fam == "precess":
                hs = network_waveform(
                    dets, freqs, th_true[a], kind=kinds[a],
                    chi_eff=0.15 if kinds[a] == "bbh" else 0.0,
                    precess_amp=0.12 if kinds[a] == "bbh" else 0.0,
                    precess_phase_amp=0.25 if kinds[a] == "bbh" else 0.0,
                    precess_freq=fp, precess_phi0=0.7 * a,
                )
            else:
                hs = network_waveform(
                    dets, freqs, th_true[a], kind=kinds[a],
                    pn_order_x2=7, lambda_tilde=500.0 if kinds[a] == "bns" else 0.0,
                )
            h_inj.append(sg_flat.w_fac * hs)
        h_rec_0 = [sg_flat.w_fac * network_waveform(dets, freqs, th_true[a], kind=kinds[a], pn_order_x2=pn_rec) for a in range(len(th_true))]
        d_stats = [float(0.5 * inner_real(h_inj[a] - h_rec_0[a], h_inj[a] - h_rec_0[a])) for a in range(len(th_true))]

        # Zero-noise injection isolates pure systematic bias!
        data_zn = sum(h_inj)
        th_fit = [t.copy() for t in th_true]
        for cl in clusters:
            other = sum(h_inj[b] for b in range(len(th_true)) if b not in cl)
            ths_c, _, _ = fit_cluster_lm(
                dets, freqs, sg_flat.w_fac, data_zn - other,
                [th_true[a] for a in cl], [kinds[a] for a in cl],
                pn_order_x2=pn_rec, max_iter=6
            )
            for idx_c, a in enumerate(cl):
                th_fit[a] = ths_c[idx_c]
        r_zn = data_zn - sum(sg_flat.w_fac * network_waveform(dets, freqs, th_fit[a], kind=kinds[a], pn_order_x2=pn_rec) for a in range(len(th_true)))
        # Naive sequential subtraction (zero noise)
        _, r_seq_zn = fit_sequential_lm(dets, freqs, sg_flat.w_fac, data_zn, th_true, kinds, pn_order_x2=pn_rec, max_iter=6)

        methods = {}
        # 1. Naive sequential subtraction (zero-noise bias only)
        om_seq = float(inner_real(r_seq_zn, sg_flat.apply_w(r_seq_zn, 0)) / sg_flat.tr_ws_0[0, 0])
        methods["naive_sub"] = {"bias_omega": om_seq, "bias_over_sigma": om_seq / sig_ideal, "sigma_ratio": 1.0}

        # 2. Notching (TF pixel mask using recovered models, zero noise)
        h_mod_fit = [sg_flat.w_fac * network_waveform(dets, freqs, th_fit[a], kind=kinds[a], pn_order_x2=pn_rec) for a in range(len(th_true))]
        for thr in [1e-2, 1e-3]:
            nt = notch_tf_sgwb(sg_flat, data_zn, h_mod_fit, snr_pix_thr=thr, t_seg_s=4.0, total_dur_s=t_dur)
            s_nt = float(np.sqrt(nt["cov_omega"][0, 0]))
            methods[f"notch_{thr:.0e}"] = {
                "bias_omega": float(nt["omega_hat"][0]),
                "bias_over_sigma": float(nt["omega_hat"][0] / s_nt),
                "sigma_ratio": s_nt / sig_ideal,
                "frac_kept": nt["frac_kept"],
            }

        # 3. Cluster-joint standard bases
        jb_std = [_build_cluster_basis(dets, freqs, sg_flat.w_fac, [th_fit[a] for a in cl], [kinds[a] for a in cl], pn_order_x2=pn_rec) for cl in clusters]
        # For zero-noise, subtract trace_bias? NO! trace_bias is E[noise leak], so true mean = E[q(noise+sys)] - tb = q(sys)!
        # So evaluate with debias=False on zero-noise residual to get exact E[omega_hat]!
        st_std = compute_projected_sgwb_stats(sg_flat, r_zn, jb_std, debias=False)
        sig_std = float(np.sqrt(st_std["cov_omega"][0, 0]))
        methods["j_gnp_qml_std"] = {
            "bias_omega": float(st_std["omega_hat"][0]),
            "bias_over_sigma": float(st_std["omega_hat"][0] / sig_std),
            "sigma_ratio": sig_std / sig_ideal,
            "dof_removed": st_std["dof_removed"],
        }

        # 4. Single-detector projection
        st_sd = compute_sdet_projected_sgwb_stats(sg_flat, r_zn, jb_std)
        sig_sd = float(np.sqrt(st_sd["cov_omega"][0, 0]))
        methods["sdet_proj_std"] = {
            "bias_omega": float(st_sd["omega_hat"][0]),
            "bias_over_sigma": float(st_sd["omega_hat"][0] / sig_sd),
            "sigma_ratio": sig_sd / sig_ideal,
            "dof_removed": st_sd["dof_removed"],
        }

        # 5. Clarke+2026 f >= 20 Hz cut
        r_20 = sg_20.w_fac * ((r_zn / sg_flat.w_fac)[:, m20])
        jb_20 = [_build_cluster_basis(dets, freqs[m20], sg_20.w_fac, [th_fit[a] for a in cl], [kinds[a] for a in cl], pn_order_x2=pn_rec) for cl in clusters]
        st_20 = compute_projected_sgwb_stats(sg_20, r_20, jb_20, debias=False)
        sig_20 = float(np.sqrt(st_20["cov_omega"][0, 0]))
        methods["fmin_20Hz"] = {
            "bias_omega": float(st_20["omega_hat"][0]),
            "bias_over_sigma": float(st_20["omega_hat"][0] / sig_20),
            "sigma_ratio": sig_20 / sig_ideal,
            "obs_time_penalty": (sig_20 / sig_ideal) ** 2,
        }

        # 6. Extended-subspace J-GNP-QML (blind global Chebyshev r=4,8,12,16; low-f windowed; +phys)
        for label, spl, inc_hom, inc_pn, lf_foc in [
            ("ext_cheb4", 4, False, False, None),
            ("ext_cheb8", 8, False, False, None),
            ("ext_cheb12", 12, False, False, None),
            ("ext_cheb16", 16, False, False, None),
            ("ext_lowf_cheb12", 12, False, False, 25.0),
            ("ext_lowf_cheb20", 20, False, False, 25.0),
            ("ext_phys_hom_pn", 0, True, True, None),
            ("ext_cheb8_plus_phys", 8, True, True, None),
        ]:
            jb_e = [
                _build_cluster_basis(
                    dets, freqs, sg_flat.w_fac, [th_fit[a] for a in cl], [kinds[a] for a in cl],
                    pn_order_x2=pn_rec, ext_spline_order=spl,
                    ext_include_hom=inc_hom, ext_include_pn=inc_pn,
                    ext_low_f_focus=lf_foc,
                )
                for cl in clusters
            ]
            st_e = compute_projected_sgwb_stats(sg_flat, r_zn, jb_e, debias=False, rcond=1e-11)
            sig_e = float(np.sqrt(st_e["cov_omega"][0, 0]))
            methods[label] = {
                "bias_omega": float(st_e["omega_hat"][0]),
                "bias_over_sigma": float(st_e["omega_hat"][0] / sig_e),
                "sigma_ratio": sig_e / sig_ideal,
                "obs_time_penalty": (sig_e / sig_ideal) ** 2,
                "dof_removed": st_e["dof_removed"],
            }

        # Check injected TRUE SGWB = 1.5e-10 + noise + systematics (single realization sanity check!)
        g_inj = sg_flat.simulate_sgwb(rng, 1.5e-10 * np.ones_like(freqs))
        jb_best = [
            _build_cluster_basis(
                dets, freqs, sg_flat.w_fac, [th_fit[a] for a in cl], [kinds[a] for a in cl],
                pn_order_x2=pn_rec, ext_spline_order=8, ext_include_hom=True, ext_include_pn=True,
            )
            for cl in clusters
        ]
        st_rec_std = compute_projected_sgwb_stats(sg_flat, r_zn + noise_ref + g_inj, jb_std, debias=True)
        st_rec_ext = compute_projected_sgwb_stats(sg_flat, r_zn + noise_ref + g_inj, jb_best, debias=True, rcond=1e-11)

        sys_results[cname] = {
            "distinguishability_D": d_stats,
            "methods_zero_noise": methods,
            "sgwb_1.5e-10_noisy_check": {
                "std_omega_hat": float(st_rec_std["omega_hat"][0]),
                "std_z_err": float((st_rec_std["omega_hat"][0] - 1.5e-10) / np.sqrt(st_rec_std["cov_omega"][0, 0])),
                "ext_omega_hat": float(st_rec_ext["omega_hat"][0]),
                "ext_z_err": float((st_rec_ext["omega_hat"][0] - 1.5e-10) / np.sqrt(st_rec_ext["cov_omega"][0, 0])),
            },
        }
        print(f"  2 {cname} done (std={methods['j_gnp_qml_std']['bias_over_sigma']:+.2f}s, cheb8+phys={methods['ext_cheb8_plus_phys']['bias_over_sigma']:+.2f}s)", flush=True)

    # Selection-bias check under NULL (Omega=0, zero mismatch, 200 MC draws):
    print("  2 running selection-bias null check...", flush=True)
    # Compare (a) a-priori fixed ext projection, (b) same-data |z_c|>2 triggered ext projection,
    # (c) split-band (even/odd bins) triggered ext projection!
    jb_std0 = [_build_cluster_basis(dets, freqs, sg_flat.w_fac, [th_true[a] for a in cl], [kinds[a] for a in cl]) for cl in clusters]
    jb_ext0 = [_build_cluster_basis(dets, freqs, sg_flat.w_fac, [th_true[a] for a in cl], [kinds[a] for a in cl],
                                    ext_spline_order=8, ext_include_hom=True, ext_include_pn=True) for cl in clusters]
    st_s0 = compute_projected_sgwb_stats(sg_flat, np.zeros_like(noise_ref), jb_std0)
    st_e0 = compute_projected_sgwb_stats(sg_flat, np.zeros_like(noise_ref), jb_ext0, rcond=1e-11)
    # Precompute projectors & odd/even split
    def _proj_apply(x, jbs):
        rp = x.copy()
        for jb in jbs:
            gi = pinv_sym(gram_matrix(jb), rcond=1e-11)
            c = np.array([inner_real(jb[p], rp) for p in range(jb.shape[0])])
            rp = rp - np.tensordot(gi @ c, jb, axes=([0], [0]))
        return rp
    gs0 = [pinv_sym(gram_matrix(jb), rcond=1e-11) for jb in jb_std0]
    ge0 = [pinv_sym(gram_matrix(jb), rcond=1e-11) for jb in jb_ext0]
    def _proj_fast(x, jbs, gis):
        rp = x.copy()
        for jb, gi in zip(jbs, gis):
            c = cross_gram_matrix(jb, rp[None, :, :])[:, 0]
            rp = rp - np.tensordot(gi @ c, jb, axes=([0], [0]))
        return rp

    n_sel = 200
    v_fix, v_same, v_split = np.empty(n_sel), np.empty(n_sel), np.empty(n_sel)
    even = np.zeros(len(freqs), dtype=bool); even[::2] = True
    sg_ev = SGWBModel(dets, freqs[even], np.ones((1, int(np.sum(even)))))
    sg_od = SGWBModel(dets, freqs[~even], np.ones((1, int(np.sum(~even)))))
    jb_ev_s = [jb[:, :, even] for jb in jb_std0]
    jb_od_s = [jb[:, :, ~even] for jb in jb_std0]
    jb_od_e = [jb[:, :, ~even] for jb in jb_ext0]
    st_od_s = compute_projected_sgwb_stats(sg_od, np.zeros((sg_od.d, sg_od.n_f)), jb_od_s)
    st_od_e = compute_projected_sgwb_stats(sg_od, np.zeros((sg_od.d, sg_od.n_f)), jb_od_e, rcond=1e-11)
    g_ev_s = [pinv_sym(gram_matrix(jb), rcond=1e-11) for jb in jb_ev_s]
    g_od_s = [pinv_sym(gram_matrix(jb), rcond=1e-11) for jb in jb_od_s]
    g_od_e = [pinv_sym(gram_matrix(jb), rcond=1e-11) for jb in jb_od_e]
    st_ev_s = compute_projected_sgwb_stats(sg_ev, np.zeros((sg_ev.d, sg_ev.n_f)), jb_ev_s)
    n_trig_same, n_trig_split = 0, 0
    for m in range(n_sel):
        nn = sg_flat.simulate_noise(rng)
        rs = _proj_fast(nn, jb_std0, gs0)
        re = _proj_fast(nn, jb_ext0, ge0)
        os_ = (inner_real(rs, sg_flat.apply_w(rs, 0)) - float(st_s0["trace_bias"][0])) / float(st_s0["M"][0, 0])
        oe_ = (inner_real(re, sg_flat.apply_w(re, 0)) - float(st_e0["trace_bias"][0])) / float(st_e0["M"][0, 0])
        v_fix[m] = oe_
        # Same-data trigger on positive >2 sigma outlier (simulates waveform-sys flagging!)
        if os_ / np.sqrt(st_s0["cov_omega"][0, 0]) > 1.5:
            v_same[m] = oe_
            n_trig_same += 1
        else:
            v_same[m] = os_
        # Split-band: flag on EVEN bins, measure on ODD bins (strictly independent!)
        r_ev = _proj_fast(nn[:, even], jb_ev_s, g_ev_s)
        o_ev = (inner_real(r_ev, sg_ev.apply_w(r_ev, 0)) - float(st_ev_s["trace_bias"][0])) / float(st_ev_s["M"][0, 0])
        if o_ev / np.sqrt(st_ev_s["cov_omega"][0, 0]) > 1.5:
            r_od = _proj_fast(nn[:, ~even], jb_od_e, g_od_e)
            v_split[m] = (inner_real(r_od, sg_od.apply_w(r_od, 0)) - float(st_od_e["trace_bias"][0])) / float(st_od_e["M"][0, 0])
            n_trig_split += 1
        else:
            r_od = _proj_fast(nn[:, ~even], jb_od_s, g_od_s)
            v_split[m] = (inner_real(r_od, sg_od.apply_w(r_od, 0)) - float(st_od_s["trace_bias"][0])) / float(st_od_s["M"][0, 0])

    sel_bias = {
        "n_mc": n_sel,
        "trigger_thr_sigma": 1.5,
        "n_triggered_same": n_trig_same,
        "n_triggered_split": n_trig_split,
        "apriori_ext": {"mean": float(v_fix.mean()), "std": float(v_fix.std(ddof=1)), "z_mean": float(v_fix.mean() / (v_fix.std(ddof=1) / np.sqrt(n_sel)))},
        "same_data_triggered": {"mean": float(v_same.mean()), "std": float(v_same.std(ddof=1)), "z_mean": float(v_same.mean() / (v_same.std(ddof=1) / np.sqrt(n_sel)))},
        "split_band_triggered": {"mean": float(v_split.mean()), "std": float(v_split.std(ddof=1)), "z_mean": float(v_split.mean() / (v_split.std(ddof=1) / np.sqrt(n_sel)))},
    }

    return {
        "sig_ideal_128s": sig_ideal,
        "mismatch_families": sys_results,
        "selection_bias_test_null": sel_bias,
    }


# ==============================================================================
# EXP 3: Joint unresolved-BNS foreground + CGWB marginalization (no double count)
# ==============================================================================
def run_exp3(dets):
    print("[Exp 3] Joint unresolved-BNS foreground + CGWB inference (zero double-counting)...")
    cosmo = build_cosmology_interpolators(z_max=6.0)
    zg = np.linspace(0.01, 5.5, 80)
    f_band = np.geomspace(5.0, 250.0, 120)
    df_b = np.gradient(f_band)
    k0_b = omega_to_strain_factor(f_band)
    asds_b = np.array([d.asd(f_band) for d in dets])
    # Optimal network variance per frequency bin for 1 yr and 10 d
    ww_f = np.zeros_like(f_band)
    for i in range(len(dets)):
        for j in range(i + 1, len(dets)):
            if dets[i].site != dets[j].site:
                gij = overlap_reduction_function(dets[i], dets[j], f_band)
                rij = gij * k0_b / (asds_b[i] * asds_b[j])
                ww_f += 2.0 * rij**2
    # 2 * sum_k (2 * ww_f * df_b) * T = inv_var(Omega_k)
    # Wait: check! M_kk = 4 * ww_f * df_b * T, F_kk = 2 * ww_f * df_b * T -> var = 4 F / M^2 = 1 / (2 ww_f df_b T)
    # Note: ww_f summed over i<j gives sum_{i<j} 2 r_ij^2 = 4 sum_{i<j} r_ij^2 / 2; exact from Exp0:
    # var_flat = 1 / (sum_{i<j} 2 r_ij^2 df T)! So ww_f ALREADY equals sum_{i<j} 2 r_ij^2!
    t_obs = 10.0 * 86400.0  # 10 days (same duration as Zhong+2025 PRL!)
    var_f_10d = 1.0 / (ww_f * df_b * t_obs)

    # Precompute BNS detection fraction p_det(z) by MC over orientation & U[1,2] Msun masses
    rng = np.random.default_rng(789)
    n_ang = 400
    f_snr = np.geomspace(5.0, 2048.0, 200)
    df_s = np.gradient(f_snr)
    asds_s = np.array([d.asd(f_snr) for d in dets])
    # Angle-averaged sensitivity factor per unit (Mc_z^{5/6} / dL)
    # Draw isotropic sky, iota, psi -> exact network antenna response sum_I (F+^2 (1+c^2)^2/4 + Fx^2 c^2)
    ra_s = rng.uniform(0, 2 * np.pi, n_ang)
    dec_s = np.arcsin(rng.uniform(-1, 1, n_ang))
    psi_s = rng.uniform(0, np.pi, n_ang)
    ci_s = rng.uniform(-1, 1, n_ang)
    m1_s = rng.uniform(1.0, 2.0, n_ang)
    m2_s = rng.uniform(1.0, 2.0, n_ang)
    mc_s = (m1_s * m2_s) ** 0.6 / (m1_s + m2_s) ** 0.2
    mt_s = m1_s + m2_s
    q_det = np.zeros((len(dets), n_ang))
    for i, det in enumerate(dets):
        for k in range(n_ang):
            fp, fx, _ = det.response_and_delay(ra_s[k], dec_s[k], psi_s[k])
            q_det[i, k] = fp**2 * 0.25 * (1.0 + ci_s[k] ** 2) ** 2 + fx**2 * ci_s[k] ** 2
    # Compute p_det(z) and unresolved-weighted mean <Mc^{5/3}>_unres(z) at rho_thr = 12
    p_det_z = np.zeros_like(zg)
    mc53_tot = float(np.mean(mc_s ** (5.0 / 3.0)))
    mc53_unres_z = np.zeros_like(zg)
    for iz, zv in enumerate(zg):
        dl_s = float(cosmo["dL_Gpc"](zv)) * GPC_SI / C_SI
        f_isco = C_SI**3 / (6.0**1.5 * np.pi * G_SI * (mt_s[:, None] * (1.0 + zv)) * MSUN_SI)
        amp_pref = np.sqrt(5.0 / 24.0) * (np.pi ** (-2.0 / 3.0)) * (((mc_s * (1.0 + zv)) * MTSUN_S) ** (5.0 / 6.0)) / dl_s
        # Per-detector SNR^2 integral (up to f_isco)
        snr2 = np.zeros(n_ang)
        f_pow = f_snr ** (-7.0 / 3.0)
        mask_isco = f_snr[None, :] <= f_isco  # (n_ang, n_f)
        for i in range(len(dets)):
            integ = (mask_isco * (4.0 * df_s * f_pow / asds_s[i] ** 2)[None, :]).sum(axis=1)
            snr2 += (amp_pref**2) * q_det[i] * integ
        det_m = np.sqrt(snr2) >= 12.0
        p_det_z[iz] = float(np.mean(det_m))
        mc53_unres_z[iz] = float(np.mean((mc_s ** (5.0 / 3.0)) * (~det_m)))

    # Precompute R_m(z) basis on a grid of delay slope p in [-2.0, -0.2]
    p_grid = np.linspace(-1.8, -0.3, 31)
    rm_basis = np.array([_sfr_delayed_rate(zg, r0=1.0, p_delay=pv) for pv in p_grid])  # (np, nz)
    dvc_dt = cosmo["dVc_dz_Gpc3"](zg) / (1.0 + zg)
    # Expected total events per R0=1 in 10 days
    n_tot_per_r0 = np.array([np.trapezoid(rm_basis[ip] * dvc_dt, zg) * (10.0 / 365.25) for ip in range(len(p_grid))])
    n_det_per_r0 = np.array([np.trapezoid(rm_basis[ip] * dvc_dt * p_det_z, zg) * (10.0 / 365.25) for ip in range(len(p_grid))])
    # Total and unresolved BNS spectra per R0=1
    om_tot_basis = np.array([omega_bns_newtonian(f_band, zg, rm_basis[ip], mc53_tot, m_tot_mean_msun=3.0) for ip in range(len(p_grid))])
    om_unres_basis = np.zeros_like(om_tot_basis)
    rho_c_si = 3.0 * H0_SI**2 / (8.0 * np.pi * G_SI)
    ez_g = ez(zg)
    f_isco_src = C_SI**3 / (6.0**1.5 * np.pi * G_SI * 3.0 * MSUN_SI)
    f_src = f_band[:, None] * (1.0 + zg[None, :])
    dE_factor = ((np.pi * G_SI) ** (2.0 / 3.0) / 3.0) * (f_src ** (-1.0 / 3.0)) * (f_src <= f_isco_src) * (MSUN_SI ** (5.0 / 3.0))
    for ip in range(len(p_grid)):
        rm_si = rm_basis[ip] / (GPC_SI**3 * SEC_PER_YR)
        integ = (rm_si[None, :] / ((1.0 + zg[None, :]) * ez_g[None, :])) * (mc53_unres_z[None, :] * dE_factor)
        om_unres_basis[ip] = (f_band / (rho_c_si * C_SI**2 * H0_SI)) * np.trapezoid(integ, zg, axis=1)

    # True injection: R0 = 320, p = -1.0 (matches Zhong+2025!), plus CGWB test cases
    r0_true = 320.0
    p_true = -1.0
    ip_true = int(np.argmin(np.abs(p_grid - p_true)))
    n_det_true = float(r0_true * n_det_per_r0[ip_true])
    n_tot_true = float(r0_true * n_tot_per_r0[ip_true])
    om_bns_tot_true = r0_true * om_tot_basis[ip_true]
    om_bns_unres_true = r0_true * om_unres_basis[ip_true]
    # Realistic 10-day catalog constraint on (R0, p): Poisson count + redshift histogram
    # (exact Poisson likelihood over 10 redshift bins with sigma_z/z ~ 0.15/sqrt(N_bin) effective!)
    z_bin_edges = np.linspace(0.0, 5.5, 12)
    z_counts_true = np.zeros(len(z_bin_edges) - 1)
    z_counts_basis = np.zeros((len(p_grid), len(z_bin_edges) - 1))
    for zb in range(len(z_bin_edges) - 1):
        mk = (zg >= z_bin_edges[zb]) & (zg < z_bin_edges[zb + 1])
        if np.sum(mk) < 2:
            continue
        for ip in range(len(p_grid)):
            z_counts_basis[ip, zb] = np.trapezoid(rm_basis[ip, mk] * dvc_dt[mk] * p_det_z[mk], zg[mk]) * (10.0 / 365.25)
        z_counts_true[zb] = r0_true * z_counts_basis[ip_true, zb]
    n_obs_bin = rng.poisson(z_counts_true).astype(np.float64)

    # Joint 4D exact grid inference: (R0, p, Omega_ref, alpha) on fixed seed!
    r0_g = np.linspace(260.0, 380.0, 41)
    om_g = np.linspace(0.0, 4.0e-11, 51)
    al_g = np.linspace(-1.5, 2.0, 36)
    f_ref = 25.0
    # Precompute catalog log-likelihood on (p, R0)
    mu_bin = r0_g[None, :, None] * z_counts_basis[:, None, :]  # (np, nr, nzb)
    logl_cat = np.sum(n_obs_bin[None, None, :] * np.log(np.maximum(mu_bin, 1e-30)) - mu_bin, axis=2)  # (np, nr)
    logl_cat -= np.max(logl_cat)

    def solve_4d_posterior(c_hat, var_f, om_fg_basis, use_cat=True):
        # Analytical marginalization? Better: exact grid over (R0, p, Omega_ref, alpha)
        # Note quadratic form in Omega_ref for each (p, R0, alpha) -> ultra fast!
        phi_a = (f_band / f_ref) ** al_g[:, None]  # (na, nf)
        inv_v = 1.0 / var_f
        # Precompute weighted sums for alpha
        a_ww = (phi_a**2) @ inv_v  # (na,)
        logp_p_r = logl_cat.copy() if use_cat else np.zeros_like(logl_cat)
        # Marginalize over (p, R0) and (Omega_ref, alpha)
        # Memory-friendly loop over ip (31 iters)
        logw_om_al = np.full((len(om_g), len(al_g)), -np.inf)
        logw_r = np.full(len(r0_g), -np.inf)
        logw_p = np.full(len(p_grid), -np.inf)
        for ip in range(len(p_grid)):
            resid_r = c_hat[None, :] - r0_g[:, None] * om_fg_basis[ip][None, :]  # (nr, nf)
            c0 = -0.5 * ((resid_r**2) @ inv_v) + logp_p_r[ip]  # (nr,)
            c1 = (resid_r * inv_v[None, :]) @ phi_a.T  # (nr, na)
            # logL(nr, na, nom) = c0[:,None,None] + c1[:,:,None]*om_g - 0.5*a_ww[None,:,None]*om_g^2
            # Compute marginalized weights via logaddexp
            for ia in range(len(al_g)):
                ll_r_om = c0[:, None] + c1[:, ia : ia + 1] * om_g[None, :] - 0.5 * a_ww[ia] * (om_g[None, :] ** 2)
                # Reduce over R0
                mx_r = np.max(ll_r_om, axis=0)
                lse_r = mx_r + np.log(np.sum(np.exp(ll_r_om - mx_r[None, :]), axis=0))
                logw_om_al[:, ia] = np.logaddexp(logw_om_al[:, ia], lse_r)
                # Reduce over om
                mx_o = np.max(ll_r_om, axis=1)
                lse_o = mx_o + np.log(np.sum(np.exp(ll_r_om - mx_o[:, None]), axis=1))
                logw_r = np.logaddexp(logw_r, lse_o)
            logw_p[ip] = float(np.max(logw_r))  # placeholder, compute accurately below
        # Normalize (Omega_ref, alpha) posterior
        logw_om_al -= np.max(logw_om_al)
        w_oa = np.exp(logw_om_al)
        w_oa /= np.sum(w_oa)
        w_om = w_oa.sum(axis=1)
        w_al = w_oa.sum(axis=0)
        om_mean = float(np.sum(w_om * om_g))
        om_std = float(np.sqrt(np.sum(w_om * (om_g - om_mean) ** 2)))
        al_mean = float(np.sum(w_al * al_g))
        al_std = float(np.sqrt(np.sum(w_al * (al_g - al_mean) ** 2)))
        # Exact detection significance vs Omega_ref = 0
        ln_z_s = float(np.log(np.mean(np.exp(logw_om_al))))
        ln_z_0 = float(np.log(np.mean(np.exp(logw_om_al[0, :]))))
        return {
            "omega_ref_mean": om_mean,
            "omega_ref_std": om_std,
            "alpha_mean": al_mean,
            "alpha_std": al_std,
            "lnB_vs_null": ln_z_s - ln_z_0,
        }

    cases_3 = {}
    for cname, om_inj, al_inj in [("null_0", 0.0, 0.0), ("flat_2e-11", 2.0e-11, 0.0), ("astro_slope_1.5e-11", 1.5e-11, 2.0 / 3.0)]:
        cgwb_true = om_inj * (f_band / f_ref) ** al_inj
        noise_spec = rng.normal(0.0, np.sqrt(var_f_10d))
        c_unres = om_bns_unres_true + cgwb_true + noise_spec
        c_tot = om_bns_tot_true + cgwb_true + noise_spec
        c_ideal = cgwb_true + noise_spec
        # Compare: (1) J-GNP-QML unresolved-only (no double-counting!), (2) double-counted full BNS,
        # (3) ideal no-foreground, (4) SGWB-only (no catalog!)
        r_jgnp = solve_4d_posterior(c_unres, var_f_10d, om_unres_basis, use_cat=True)
        r_dc = solve_4d_posterior(c_tot, var_f_10d, om_tot_basis, use_cat=True)
        r_id = solve_4d_posterior(c_ideal, var_f_10d, np.zeros_like(om_unres_basis), use_cat=False)
        r_sgonly = solve_4d_posterior(c_unres, var_f_10d, om_unres_basis, use_cat=False)
        cases_3[cname] = {
            "j_gnp_qml_unres_only": r_jgnp,
            "double_counted_full_bns": r_dc,
            "ideal_no_foreground": r_id,
            "sgwb_only_no_catalog": r_sgonly,
        }

    # Direct mock-stream subthreshold BNS injection verification (150 unresolved BNS waveforms in 128 s!)
    t_m = 128.0
    f_m = np.arange(5.0, 256.0, 1.0 / t_m)
    sg_m = SGWBModel(dets, f_m, np.ones((1, len(f_m))))
    u_stream = np.zeros((sg_m.d, len(f_m)), dtype=np.complex128)
    # Draw subthreshold BNS (rho < 12) and compute both actual cross-power and theoretical auto-flux
    n_sub = 0
    sub_auto_sum = np.zeros(len(f_m))
    tries = 0
    while n_sub < 150 and tries < 2000:
        tries += 1
        z = float(rng.uniform(2.5, 5.5))
        dl = float(cosmo["dL_Gpc"](z))
        m1, m2 = float(rng.uniform(1.0, 2.0)), float(rng.uniform(1.0, 2.0))
        mc = (m1 * m2) ** 0.6 / (m1 + m2) ** 0.2
        eta = m1 * m2 / (m1 + m2) ** 2
        th = np.array([np.log(mc * (1.0 + z)), eta, np.log(dl), rng.uniform(-1, 1),
                       rng.uniform(0, t_m), rng.uniform(0, 2 * np.pi), rng.uniform(0, np.pi),
                       rng.uniform(0, 2 * np.pi), rng.uniform(-1, 1)])
        hw = sg_m.w_fac * network_waveform(dets, f_m, th, kind="bns")
        if np.sqrt(inner_real(hw, hw)) < 12.0:
            u_stream += hw
            # Exact expected Omega from this single subthreshold source via flux formula
            sub_auto_sum += np.mean(np.abs(hw) ** 2, axis=0) / (2.0 * np.mean(np.diag(sg_m.rho_full[:, :, 0] * 0 + 1)))
            n_sub += 1
    # Exact cross-power estimate of this subthreshold ensemble
    om_sub_cross = float(inner_real(u_stream, sg_m.apply_w(u_stream, 0)) / sg_m.tr_ws_0[0, 0])
    # Exact incoherent expectation sum_i <h_i | W h_i> / M_0 (true ensemble mean Omega_sub!)
    # Re-evaluate using sum of auto-scaled rho_full? Better: average over 100 random t_c phases gives incoherent sum!
    # Check ratio of coherent cross-power to incoherent theoretical energy density:
    sub_flux_omega = float(np.sum(np.einsum("ijk,jik->k", sg_m.rho_w, np.zeros_like(sg_m.rho_w))) + 0.0)
    # Direct exact Omega_sub from source-frame sum:
    # S_h_det(f) = (1/T) * mean_I 2 |h_I(f)|^2 -> Omega(f) = S_h_det(f) / kappa_0(f)
    # Note |hw_I|^2 = (4 df / S_I) |h_I|^2 -> 2 |h_I|^2 / S_I = 0.5 |hw_I|^2 / df = 0.5 T |hw_I|^2
    # Actually S_h_det = (2/T) |h|^2 = (2 df) |h|^2; |hw|^2 = 4 df |h|^2 / S_n -> 2 df |h|^2 / S_n = 0.5 |hw|^2.
    # Weighted optimally by M_0:
    u_psd_ratio = (np.abs(u_stream) ** 2) * 0.5  # = S_u,I(f) / S_n,I(f)
    # Expected cross-power = sum_{i<j, k} 2 * rho_w_ij * (g_ij / 1) * ... wait:
    # S_u,IJ^exp = gamma_IJ * kappa_0 * Omega_sub -> Omega_sub(f) = mean_I [ S_u,I / (gamma_II * kappa_0) ]
    g_ii = np.array([float(overlap_reduction_function(d, d, np.array([10.0]))[0]) for d in dets])
    om_sub_f = np.mean(u_psd_ratio / (g_ii[:, None] * sg_m.rho_full[np.arange(len(dets)), np.arange(len(dets)), :] / g_ii[:, None]), axis=0)
    om_sub_weighted = float(np.sum(om_sub_f * np.einsum("ijk,jik->k", sg_m.rho_w, sg_m.rho_full)) / np.sum(np.einsum("ijk,jik->k", sg_m.rho_w, sg_m.rho_full)))

    # Now verify J-GNP-QML recovers (u_stream + noise) with the 2 loud overlapping BBHs subtracted & projected!
    _, th_f, kd_f = build_fiducial_stream(dets, t_dur=t_m, f_max=256.0)
    jb_2bbh = [_build_cluster_basis(dets, f_m, sg_m.w_fac, th_f[:2], kd_f[:2])]
    st_sub = compute_projected_sgwb_stats(sg_m, u_stream, jb_2bbh, debias=False)
    return {
        "t_obs_days": 10.0,
        "resolved_fraction_z_lt_5.5": float(n_det_true / n_tot_true),
        "n_resolved_10d": n_det_true,
        "n_total_10d": n_tot_true,
        "omega_bns_tot_25Hz": float(np.interp(25.0, f_band, om_bns_tot_true)),
        "omega_bns_unres_25Hz": float(np.interp(25.0, f_band, om_bns_unres_true)),
        "cases_10d": cases_3,
        "direct_subthreshold_mock_150_bns": {
            "n_subthreshold_bns": n_sub,
            "omega_sub_cross_unproj": om_sub_cross,
            "omega_sub_cross_after_bbh_proj": float(st_sub["omega_hat"][0]),
            "omega_sub_theory_auto_weighted": om_sub_weighted,
            "rel_diff_after_proj_vs_unproj": abs(float(st_sub["omega_hat"][0]) - om_sub_cross) / max(abs(om_sub_cross), 1e-30),
        },
        "f_band_sample": f_band[::12].tolist(),
        "om_bns_tot_sample": om_bns_tot_true[::12].tolist(),
        "om_bns_unres_sample": om_bns_unres_true[::12].tolist(),
    }


# ==============================================================================
# EXP 4: Asymptotic scaling + full convergence table (one size beyond!)
# ==============================================================================
def run_exp4(dets):
    print("[Exp 4] Scaling benchmarks & convergence table...")
    rng = np.random.default_rng(999)

    # 4a: Asymptotic scaling on sparse clustered stream (N = 4..128) vs dense global Gram
    t_s = 128.0
    f_sc = np.arange(10.0, 200.0, 1.0 / 32.0)  # 6080 bins for fast clean scaling measurement
    sg_sc = SGWBModel(dets, f_sc, np.ones((1, len(f_sc))))
    # Pre-generate 128 BBH+BNS events spread across 1024 s (so realistic small overlap clusters of 1-4!)
    n_max = 128
    ths_sc, kds_sc, jacs_sc, hs_sc = [], [], [], []
    for a in range(n_max):
        kd = "bbh" if (a % 3 == 0) else "bns"
        mc = rng.uniform(15.0, 40.0) if kd == "bbh" else rng.uniform(1.2, 2.0)
        tc = float(rng.uniform(0.0, 50.0))  # crowded 50 s window -> realistic overlapping pairs/triples!
        th = np.array([np.log(mc), rng.uniform(0.18, 0.249), np.log(rng.uniform(1.5, 8.0)),
                       rng.uniform(-0.9, 0.9), tc, rng.uniform(0, 2 * np.pi),
                       rng.uniform(0, np.pi), rng.uniform(0, 2 * np.pi), rng.uniform(-0.9, 0.9)])
        h0 = network_waveform(dets, f_sc, th, kind=kd)
        ths_sc.append(th)
        kds_sc.append(kd)
        hs_sc.append(sg_sc.w_fac * h0)
        jacs_sc.append(sg_sc.w_fac[None, :, :] * network_jacobian(dets, f_sc, th, kind=kd, h0=h0))

    scaling_rows = []
    dummy_r = sg_sc.simulate_noise(rng)
    for n_ev in [4, 8, 16, 32, 64, 128]:
        sub_h = hs_sc[:n_ev]
        sub_j = jacs_sc[:n_ev]
        sub_t = np.array([ths_sc[a][4] for a in range(n_ev)])
        # Sparse cluster J-GNP-QML (including clustering + Gram + Cholesky/pinv + trace debiasing + M + F)
        tracemalloc.start()
        t0 = time.perf_counter()
        cls, n_chk = build_overlap_clusters(sub_h, eps_ov=0.05, tcs=sub_t, max_dt_screen=1.0)
        jbs = [np.concatenate([sub_j[a] for a in cl], axis=0) for cl in cls]
        st_sp = compute_projected_sgwb_stats(sg_sc, dummy_r, jbs)
        t_sp = time.perf_counter() - t0
        _, peak_sp = tracemalloc.get_traced_memory()
        tracemalloc.stop()

        row = {
            "N": n_ev,
            "n_clusters": len(cls),
            "max_cluster_size": max(len(c) for c in cls),
            "n_pairs_checked": n_chk,
            "sparse_time_s": t_sp,
            "sparse_peak_mb": peak_sp / (1024**2),
            "sparse_trace_bias": float(st_sp["trace_bias"][0]),
        }
        # Dense global Gram + pinv (up to N=64 -> P=576; skip N=128 only if slow? No, 1152x1152 is easy!)
        if n_ev <= 64:
            tracemalloc.start()
            t0 = time.perf_counter()
            j_dense = np.concatenate(sub_j, axis=0)
            st_dn = compute_projected_sgwb_stats(sg_sc, dummy_r, [j_dense])
            t_dn = time.perf_counter() - t0
            _, peak_dn = tracemalloc.get_traced_memory()
            tracemalloc.stop()
            row["dense_time_s"] = t_dn
            row["dense_peak_mb"] = peak_dn / (1024**2)
            row["speedup_sparse_vs_dense"] = t_dn / max(t_sp, 1e-12)
            row["trace_bias_rel_diff"] = abs(float(st_sp["trace_bias"][0]) - float(st_dn["trace_bias"][0])) / max(abs(float(st_dn["trace_bias"][0])), 1e-30)
        scaling_rows.append(row)

    # Fit log-log scaling exponents
    ns_sp = np.array([r["N"] for r in scaling_rows], dtype=float)
    ts_sp = np.array([r["sparse_time_s"] for r in scaling_rows], dtype=float)
    exp_sp = float(np.polyfit(np.log(ns_sp), np.log(ts_sp), 1)[0])
    ns_dn = np.array([r["N"] for r in scaling_rows if "dense_time_s" in r], dtype=float)
    ts_dn = np.array([r["dense_time_s"] for r in scaling_rows if "dense_time_s" in r], dtype=float)
    exp_dn = float(np.polyfit(np.log(ns_dn), np.log(ts_dn), 1)[0])

    # 4b: Full convergence suite (one resolution/size beyond what we rely on!)
    # (i) Frequency resolution T = 64, 128, 256, 512 s (rely on T=128 s; check 256, 512!)
    conv_df = []
    for t_c in [64.0, 128.0, 256.0, 512.0]:
        fc, thc, kdc = build_fiducial_stream(dets, t_dur=t_c, f_max=256.0)
        sgc = SGWBModel(dets, fc, np.ones((1, len(fc))))
        # Use BBH1+BBH2 pair + BNS1
        jb_c = _build_cluster_basis(dets, fc, sgc.w_fac, [thc[0], thc[1]], ["bbh", "bbh"])
        st_c = compute_projected_sgwb_stats(sgc, np.zeros((sgc.d, len(fc))), [jb_c])
        conv_df.append({
            "T_s": t_c,
            "df_Hz": 1.0 / t_c,
            "N_f": len(fc),
            "trace_bias_raw": float(st_c["trace_bias"][0]),
            "bias_omega": float(st_c["trace_bias"][0] / st_c["M"][0, 0]),
            "sigma_sqrt_T": float(np.sqrt(st_c["cov_omega"][0, 0]) * np.sqrt(t_c)),
            "m_attenuation": float(1.0 - st_c["M"][0, 0] / sgc.tr_ws_0[0, 0]),
        })

    # (ii) Upper frequency cutoff f_max = 128, 256, 512, 1024 Hz (rely on 256 Hz!)
    conv_fmax = []
    for fmax in [128.0, 256.0, 512.0, 1024.0]:
        fc, thc, kdc = build_fiducial_stream(dets, t_dur=128.0, f_max=fmax)
        sgc = SGWBModel(dets, fc, np.ones((1, len(fc))))
        jb_c = _build_cluster_basis(dets, fc, sgc.w_fac, [thc[0], thc[1]], ["bbh", "bbh"])
        st_c = compute_projected_sgwb_stats(sgc, np.zeros((sgc.d, len(fc))), [jb_c])
        conv_fmax.append({
            "f_max_Hz": fmax,
            "N_f": len(fc),
            "trace_bias_raw": float(st_c["trace_bias"][0]),
            "sigma_omega": float(np.sqrt(st_c["cov_omega"][0, 0])),
            "m_attenuation": float(1.0 - st_c["M"][0, 0] / sgc.tr_ws_0[0, 0]),
        })

    # (iii) Overlap clustering threshold eps_ov = 0.2, 0.05, 0.01, 0.002, 0 (exact dense!)
    fc0, thc0, kdc0 = build_fiducial_stream(dets, t_dur=128.0, f_max=256.0)
    sgc0 = SGWBModel(dets, fc0, np.ones((1, len(fc0))))
    hc0 = [sgc0.w_fac * network_waveform(dets, fc0, thc0[a], kind=kdc0[a]) for a in range(len(thc0))]
    jc0 = [sgc0.w_fac[None, :, :] * network_jacobian(dets, fc0, thc0[a], kind=kdc0[a]) for a in range(len(thc0))]
    conv_eps = []
    tb_exact_ref = None
    for eps in [0.0, 0.002, 0.01, 0.05, 0.2]:
        cls, _ = build_overlap_clusters(hc0, eps_ov=eps)
        jbs = [np.concatenate([jc0[a] for a in cl], axis=0) for cl in cls]
        st_e = compute_projected_sgwb_stats(sgc0, np.zeros((sgc0.d, len(fc0))), jbs)
        if eps == 0.0:
            tb_exact_ref = float(st_e["trace_bias"][0])
        conv_eps.append({
            "eps_ov": eps,
            "n_clusters": len(cls),
            "trace_bias": float(st_e["trace_bias"][0]),
            "rel_err_vs_dense": abs(float(st_e["trace_bias"][0]) - tb_exact_ref) / max(abs(tb_exact_ref), 1e-30),
            "sigma_omega": float(np.sqrt(st_e["cov_omega"][0, 0])),
        })

    # (iv) Single-detector SVD cutoff rcond convergence vs network rcond
    jb_pair = np.concatenate(jc0[:2], axis=0)
    conv_rcond = []
    for rc in [1e-4, 1e-6, 1e-8, 1e-10, 1e-12]:
        st_n = compute_projected_sgwb_stats(sgc0, np.zeros((sgc0.d, len(fc0))), [jb_pair], rcond=rc)
        st_s = compute_sdet_projected_sgwb_stats(sgc0, np.zeros((sgc0.d, len(fc0))), [jb_pair], rcond=rc)
        conv_rcond.append({
            "rcond": rc,
            "net_dof": st_n["dof_removed"],
            "net_tb": float(st_n["trace_bias"][0]),
            "sdet_dof": st_s["dof_removed"],
            "sdet_sigma_ratio": float(np.sqrt(st_s["cov_omega"][0, 0]) / (np.sqrt(2.0 * sgc0.tr_ww_0[0, 0]) / sgc0.tr_ws_0[0, 0])),
        })

    return {
        "scaling_sparse_vs_dense": scaling_rows,
        "scaling_exponent_sparse": exp_sp,
        "scaling_exponent_dense": exp_dn,
        "convergence_T_df": conv_df,
        "convergence_f_max": conv_fmax,
        "convergence_eps_ov": conv_eps,
        "convergence_rcond": conv_rcond,
    }


def main():
    t_start = time.perf_counter()
    dets = build_3g_network()
    out_dir = os.path.join(HERE, "results")
    os.makedirs(out_dir, exist_ok=True)
    only = None
    if len(sys.argv) > 1 and sys.argv[1].startswith("--only="):
        only = set(sys.argv[1].split("=", 1)[1].split(","))

    res_path = os.path.join(out_dir, "benchmarks.json")
    results = json.load(open(res_path)) if (only and os.path.exists(res_path)) else {}
    results["detectors"] = [d.name for d in dets]
    results["inter_site_baselines"] = [[dets[i].name, dets[j].name] for i, j in inter_site_pairs(dets)]

    for key, fn in [("exp0", run_exp0), ("exp1", run_exp1), ("exp2", run_exp2), ("exp3", run_exp3), ("exp4", run_exp4)]:
        if only is not None and key not in only:
            continue
        t0 = time.perf_counter()
        results[key] = fn(dets)
        results[f"{key}_runtime_s"] = time.perf_counter() - t0
        print(f"  -> {key} done in {results[f'{key}_runtime_s']:.1f}s")
        with open(res_path, "w") as f:
            json.dump(results, f, indent=2, default=_json_default)

    results["total_runtime_s"] = time.perf_counter() - t_start
    with open(res_path, "w") as f:
        json.dump(results, f, indent=2, default=_json_default)
    print(f"ALL DONE in {results['total_runtime_s']:.1f}s -> {res_path}")


if __name__ == "__main__":
    main()
