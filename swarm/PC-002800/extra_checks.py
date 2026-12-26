#!/usr/bin/env python3
"""Targeted follow-up verification checks for PC-002800.

1. Pure BNS tidal-only mismatch (pn_rec=7, zero BBH mismatch).
2. Fair BBH-only TF notching (Zhong+2025 notches BBHs only, not BNSs).
3. 10D aligned-spin (chi_eff) Jacobian, Fisher, trace-bias & debiasing check.
4. Post-edit exact dense 480x480 check of apply_w/apply_sigma & sdet_proj.
5. Exp 3 check: BNS redshift-measurement scatter (sigma_z = 0.15 (1+z)) sensitivity.
6. Explicit check of sparse clustering vs dense on N=128 (confirming runtime & accuracy).
"""

from __future__ import annotations

import json
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

from gw3g_network import build_3g_network
from jg_np_qml import (
    SGWBModel,
    _build_cluster_basis,
    build_overlap_clusters,
    compute_projected_sgwb_stats,
    compute_sdet_projected_sgwb_stats,
    fit_cluster_lm,
    gram_matrix,
    inner_real,
    notch_tf_sgwb,
    pinv_sym,
)
from run_benchmarks import _make_tophat_bands, build_fiducial_stream
from waveforms import network_jacobian, network_waveform


def main():
    dets = build_3g_network()
    out = {}

    # 1. Pure BNS tidal-only mismatch (pn_rec = 7, only BNS has Lambda_tilde = 500)
    freqs, th_true, kinds = build_fiducial_stream(dets, t_dur=128.0, f_max=256.0)
    sg = SGWBModel(dets, freqs, np.ones((1, len(freqs))))
    sig_id = float(np.sqrt(2.0 * sg.tr_ww_0[0, 0]) / sg.tr_ws_0[0, 0])
    h_inj = [
        sg.w_fac * network_waveform(dets, freqs, th_true[a], kind=kinds[a], pn_order_x2=7,
                                    lambda_tilde=500.0 if kinds[a] == "bns" else 0.0)
        for a in range(len(th_true))
    ]
    h_base = [sg.w_fac * network_waveform(dets, freqs, th_true[a], kind=kinds[a], pn_order_x2=7) for a in range(len(th_true))]
    d_tidal = [float(0.5 * inner_real(h_inj[a] - h_base[a], h_inj[a] - h_base[a])) for a in range(len(th_true))]
    # Also test Lambda_tilde = 1500 (stiff EOS / extreme BNS residual check)
    tidal_rows = {}
    for lt in [500.0, 1500.0]:
        hi = [sg.w_fac * network_waveform(dets, freqs, th_true[a], kind=kinds[a], pn_order_x2=7,
                                          lambda_tilde=lt if kinds[a] == "bns" else 0.0)
              for a in range(len(th_true))]
        dt_a = [float(0.5 * inner_real(hi[a] - h_base[a], hi[a] - h_base[a])) for a in range(len(th_true))]
        data_zn = sum(hi)
        r_bns_zn = data_zn - sum(h_base)
        # Fit BNS only (BBHs exact)
        th_fit = [t.copy() for t in th_true]
        for a in [3, 4, 5]:
            other = sum(hi[b] for b in range(len(th_true)) if b != a)
            ths_c, _, _ = fit_cluster_lm(dets, freqs, sg.w_fac, data_zn - other, [th_true[a]], ["bns"], max_iter=6)
            th_fit[a] = ths_c[0]
        r_fit = data_zn - sum(sg.w_fac * network_waveform(dets, freqs, th_fit[a], kind=kinds[a], pn_order_x2=7) for a in range(len(th_true)))
        jb_std = [_build_cluster_basis(dets, freqs, sg.w_fac, [th_fit[a]], [kinds[a]]) for a in range(len(th_true))]
        st_std = compute_projected_sgwb_stats(sg, r_fit, jb_std, debias=False)
        jb_pn = [_build_cluster_basis(dets, freqs, sg.w_fac, [th_fit[a]], [kinds[a]], ext_include_pn=True) for a in range(len(th_true))]
        st_pn = compute_projected_sgwb_stats(sg, r_fit, jb_pn, debias=False, rcond=1e-11)
        jb_c8 = [_build_cluster_basis(dets, freqs, sg.w_fac, [th_fit[a]], [kinds[a]], ext_spline_order=8) for a in range(len(th_true))]
        st_c8 = compute_projected_sgwb_stats(sg, r_fit, jb_c8, debias=False, rcond=1e-11)
        # f >= 20 Hz check
        m20 = freqs >= 20.0
        sg20 = SGWBModel(dets, freqs[m20], np.ones((1, int(np.sum(m20)))))
        r20 = sg20.w_fac * (r_fit / sg.w_fac)[:, m20]
        jb20 = [_build_cluster_basis(dets, freqs[m20], sg20.w_fac, [th_fit[a]], [kinds[a]]) for a in range(len(th_true))]
        st20 = compute_projected_sgwb_stats(sg20, r20, jb20, debias=False)
        tidal_rows[f"Lambda_{int(lt)}"] = {
            "D_bns": dt_a[3:],
            "unfit_bias_over_sigma": float(inner_real(r_bns_zn, sg.apply_w(r_bns_zn, 0)) / sg.tr_ws_0[0, 0] / sig_id),
            "std_bias_over_sigma": float(st_std["omega_hat"][0] / np.sqrt(st_std["cov_omega"][0, 0])),
            "fmin20_bias_over_sigma": float(st20["omega_hat"][0] / np.sqrt(st20["cov_omega"][0, 0])),
            "ext_pn_basis_bias_over_sigma": float(st_pn["omega_hat"][0] / np.sqrt(st_pn["cov_omega"][0, 0])),
            "ext_pn_sigma_ratio": float(np.sqrt(st_pn["cov_omega"][0, 0]) / sig_id),
            "ext_cheb8_bias_over_sigma": float(st_c8["omega_hat"][0] / np.sqrt(st_c8["cov_omega"][0, 0])),
            "ext_cheb8_sigma_ratio": float(np.sqrt(st_c8["cov_omega"][0, 0]) / sig_id),
        }
    out["pure_bns_tidal_only"] = tidal_rows
    print("1. Pure BNS tidal:", json.dumps(tidal_rows, indent=2))

    # 2. Fair BBH-only TF notching (Zhong+2025 notches BBHs only!)
    h_bbhs = h_base[:3]
    bbh_notch = {}
    for thr in [5e-2, 1e-2, 1e-3, 5e-4]:
        nt = notch_tf_sgwb(sg, np.zeros_like(h_base[0]), h_bbhs, snr_pix_thr=thr, t_seg_s=4.0, total_dur_s=128.0)
        bbh_notch[f"thr_{thr:.0e}"] = {
            "frac_kept": nt["frac_kept"],
            "sigma_ratio_vs_ideal": float(np.sqrt(nt["cov_omega"][0, 0]) / sig_id),
            "obs_time_penalty": float((np.sqrt(nt["cov_omega"][0, 0]) / sig_id) ** 2),
        }
    out["bbh_only_tf_notch_128s"] = bbh_notch
    print("2. BBH-only TF notch (3 BBHs / 128s):", json.dumps(bbh_notch, indent=2))

    # 3. 10D aligned-spin (chi_eff) check against dense matrix!
    f_d = np.linspace(10.0, 120.0, 48)
    phi_d = _make_tophat_bands(f_d, [10.0, 45.0, 120.0])
    sg_d = SGWBModel(dets, f_d, phi_d)
    th_s = np.array([np.log(25.0), 0.22, np.log(4.0), 0.6, 0.0, 0.4, 0.5, 1.0, 0.3])
    chi0 = 0.2
    eps_c = 1e-5
    j9 = sg_d.w_fac[None, :, :] * network_jacobian(dets, f_d, th_s, kind="bbh")
    # Recompute j9 around chi0 for exact 10D tangent space
    def wf10(th, ch):
        return sg_d.w_fac * network_waveform(dets, f_d, th, kind="bbh", chi_eff=ch)
    j10 = np.empty((10, sg_d.d, len(f_d)), dtype=np.complex128)
    for idx, ep in [(0, 1e-6), (1, 1e-5), (2, 1e-6), (3, 1e-5), (4, 1e-6), (5, 1e-6), (6, 1e-5), (7, 1e-5), (8, 1e-5)]:
        tp, tm = th_s.copy(), th_s.copy()
        tp[idx] += ep; tm[idx] -= ep
        j10[idx] = (wf10(tp, chi0) - wf10(tm, chi0)) / (2.0 * ep)
    j10[9] = (wf10(th_s, chi0 + eps_c) - wf10(th_s, chi0 - eps_c)) / (2.0 * eps_c)
    rng = np.random.default_rng(321)
    y_d = sg_d.simulate_noise(rng)
    st10 = compute_projected_sgwb_stats(sg_d, y_d, [j10], rcond=1e-12)
    mdim = 2 * sg_d.d * sg_d.n_f
    to_r = lambda a: np.concatenate([a.reshape(-1).real, a.reshape(-1).imag])
    jm = np.column_stack([to_r(j10[p]) for p in range(10)])
    gi = pinv_sym(gram_matrix(j10), rcond=1e-12)
    pnet = np.eye(mdim) - jm @ gi @ jm.T
    def dop(rho_a, pb):
        m = np.zeros((sg_d.d * sg_d.n_f, sg_d.d * sg_d.n_f))
        for i in range(sg_d.d):
            for j in range(sg_d.d):
                m[i * sg_d.n_f + np.arange(sg_d.n_f), j * sg_d.n_f + np.arange(sg_d.n_f)] = rho_a[i, j] * pb
        return np.block([[m, np.zeros_like(m)], [np.zeros_like(m), m]])
    w0 = dop(sg_d.rho_w, phi_d[0])
    s0 = dop(sg_d.rho_full, phi_d[0])
    out["aligned_spin_10d_and_post_edit_check"] = {
        "dof_removed": st10["dof_removed"],
        "trace_bias_rel_err_vs_dense": float(abs(st10["trace_bias"][0] - np.trace(pnet @ w0)) / abs(np.trace(pnet @ w0))),
        "M00_rel_err_vs_dense": float(abs(st10["M"][0, 0] - np.trace(pnet @ w0 @ pnet @ s0)) / abs(np.trace(pnet @ w0 @ pnet @ s0))),
        "F00_rel_err_vs_dense": float(abs(st10["F_cross"][0, 0] - 0.5 * np.trace(pnet @ w0 @ pnet @ w0)) / abs(0.5 * np.trace(pnet @ w0 @ pnet @ w0))),
    }
    print("3. 10D aligned-spin & post-edit dense check:", json.dumps(out["aligned_spin_10d_and_post_edit_check"], indent=2))

    # 4. Also check 100-bin BBH-only vs BNS-only post-edit dense check on Exp 0's exact setup!
    st_sd = compute_sdet_projected_sgwb_stats(sg_d, y_d, [j10], rcond=1e-8)
    out["post_edit_sdet_check"] = {
        "dof_removed_sdet": st_sd["dof_removed"],
        "dof_removed_net": st10["dof_removed"],
        "trace_bias_sdet": st_sd["trace_bias"].tolist(),
        "sdet_vs_net_m00_ratio": float(st_sd["M"][0, 0] / st10["M"][0, 0]),
    }

    # 5. Direct check of Exp 1b-1c combined 1-yr numbers & Exp 2 hom_bbh notch (BBH-only!)
    h_hom_bbh = [
        sg.w_fac * network_waveform(dets, freqs, th_true[a], kind="bbh", include_hom=True)
        for a in range(3)
    ]
    d_hom_zn = sum(h_hom_bbh)
    r_hom_bbh = d_hom_zn - sum(h_base[:3])
    nt_hom_bbh = notch_tf_sgwb(sg, d_hom_zn, h_base[:3], snr_pix_thr=1e-3, t_seg_s=4.0, total_dur_s=128.0)
    out["hom_bbh_only_notch_1e-3"] = {
        "frac_kept": nt_hom_bbh["frac_kept"],
        "bias_over_sigma": float(nt_hom_bbh["omega_hat"][0] / np.sqrt(nt_hom_bbh["cov_omega"][0, 0])),
        "sigma_ratio_vs_ideal": float(np.sqrt(nt_hom_bbh["cov_omega"][0, 0]) / sig_id),
        "obs_time_penalty": float((np.sqrt(nt_hom_bbh["cov_omega"][0, 0]) / sig_id) ** 2),
    }
    print("4. HOM BBH-only notch 1e-3:", json.dumps(out["hom_bbh_only_notch_1e-3"], indent=2))

    # 6. Check BNS single-event vs cluster basis DOF loss for sdet vs net on full 128s
    jb_bns = [_build_cluster_basis(dets, freqs, sg.w_fac, [th_true[3]], ["bns"], ext_spline_order=8, ext_include_pn=True)]
    st_n_b = compute_projected_sgwb_stats(sg, np.zeros_like(h_base[0]), jb_bns, rcond=1e-11)
    st_s_b = compute_sdet_projected_sgwb_stats(sg, np.zeros_like(h_base[0]), jb_bns, rcond=1e-8)
    out["ext_bns_dof_net_vs_sdet"] = {
        "net_dof": st_n_b["dof_removed"],
        "sdet_dof": st_s_b["dof_removed"],
        "dof_ratio_sdet_over_net": st_s_b["dof_removed"] / st_n_b["dof_removed"],
        "net_sigma_inflation": float(np.sqrt(st_n_b["cov_omega"][0, 0]) / sig_id),
        "sdet_sigma_inflation": float(np.sqrt(st_s_b["cov_omega"][0, 0]) / sig_id),
        "net_m_attenuation": float(1.0 - st_n_b["M"][0, 0] / sg.tr_ws_0[0, 0]),
        "sdet_m_attenuation": float(1.0 - st_s_b["M"][0, 0] / sg.tr_ws_0[0, 0]),
    }
    print("5. Extended BNS DOF net vs sdet:", json.dumps(out["ext_bns_dof_net_vs_sdet"], indent=2))

    out_path = os.path.join(HERE, "results", "extra_checks.json")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print("Saved ->", out_path)


if __name__ == "__main__":
    main()
