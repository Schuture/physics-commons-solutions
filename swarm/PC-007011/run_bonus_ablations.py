#!/usr/bin/env python3
"""
Targeted physics ablations for PC-007011 (primary = flat f_NL prior, with
Andrews+2026 Gaussian f_NL prior also recorded):
1. Number density ablation (nbar = 1e-4 matching Andrews+2026 arXiv:2603.20855,
   vs 3e-4 fiducial, vs 1e-3 high-density) on FastPM(64^3)+cubic+Poisson mocks
   (Gaussian ICs, f_NL = 0; identical mock fields analyzed with local & eq models).
2. Primordial bias prior ablation:
   - Local: universality fixed b_phi vs free b_phi with prior sigma(b_phi) = 0.5, 1.0, 2.0
     (cf. Sullivan & Chen 2025, arXiv:2410.18039) at f_NL = 50.
   - Equilateral: b_psi = 1.0 scale-dependent bias channel vs b_psi = 0 (cf. Sharma+2025, arXiv:2511.14677).
3. Bispectrum triangle-binning convergence (Delta k_B = 0.020 vs 0.030).

Uses N_g = 64^3, N_pm = 64^3 with matched-seed control variates.
Usage:
  OMP_NUM_THREADS=1 python3 run_bonus_ablations.py
"""
import json
import math
import os
import time
import numpy as np

from sim_fastpm import Cosmology, make_kgrid
from field_model import ForwardModel2LPT, DELTA_C, P_UNIVERSAL
from run_pb_analysis import (
    build_pk_setup, build_bispectrum_setup, measure_summary, build_fastpm_tracer_k,
)


def eval_fisher(derivs, C, prior_std, idx, dm_arr=None):
    Cs = C[np.ix_(idx, idx)]
    sd = np.sqrt(np.maximum(np.diag(Cs), 1e-300))
    R = Cs / np.outer(sd, sd)
    Ri = np.linalg.inv(R)
    Dw = derivs[:, idx] / sd[None, :]
    pinv_diag = np.array([0.0 if (not np.isfinite(s) or s > 1e11) else 1.0 / (s**2) for s in prior_std])
    Pinv = np.diag(pinv_diag)
    H = Dw @ Ri @ Dw.T + Pinv
    Hi = np.linalg.inv(H)
    sig = math.sqrt(max(Hi[0, 0], 0.0))
    if dm_arr is None:
        return sig, None
    b_arr = (Hi @ (Dw @ (Ri @ (dm_arr[:, idx] / sd).T)))[0]
    return sig, b_arr


def run_nbar_and_binning_ablation():
    cosmo = Cosmology()
    N_g = 64; L = 1000.0; z = 0.5; k_ic = 0.195; dV = (L / N_g)**3
    b1L, b2L, bK2L, b_nab = 1.0, 0.5, -0.3, 0.0
    b3L_t, b_dK2L_t = 0.8, -0.5

    k_edges_P = np.array([0.005, 0.012, 0.020, 0.030, 0.042, 0.056, 0.072,
                          0.090, 0.105, 0.120, 0.135, 0.150, 0.165, 0.180, 0.195])
    k_edges_B20 = np.array([0.005, 0.020, 0.040, 0.060, 0.080, 0.100, 0.120, 0.140, 0.160, 0.180])
    k_edges_B30 = np.array([0.005, 0.030, 0.060, 0.090, 0.120, 0.150, 0.180])
    k_edges_OC = np.array([0.005, 0.050, 0.100, 0.140])

    k1, kr, _, _ = make_kgrid(N_g, L); dx = L / N_g
    W = (np.sinc(k1*dx/(2*np.pi))**3)[:,None,None]*(np.sinc(k1*dx/(2*np.pi))**3)[None,:,None]*(np.sinc(kr*dx/(2*np.pi))**3)[None,None,:]
    deconv_g = np.where(W > 0.1, 1.0 / W, 0.0)

    out = {"nbar_ablation": {}, "bphi_prior_ablation": {}, "bpsi_ablation": {}, "dkB_convergence": {}}

    # 1. b_phi prior ablation from saved pb_arrays_local.npz (at f_NL = 0 and f_NL = 50 analytic derivative!)
    # Note: at f_NL = 50, dP/db_phi = f_NL * (2 b1E / M_z) * P_L + (f_NL / M_z)^2 * 2 b_phi * P_L!
    # We compute exact 7-param Fisher [f_NL, b1L, b2L, bK2L, b_nab, ln_Peps, b_phi] on saved local box!
    arr_l = np.load("pb_arrays_local.npz")
    res_l = json.load(open("pb_results_local.json"))
    C_l = arr_l["C_emp"]; D_l = arr_l["derivs"]
    kP_c = arr_l["k_P_c"]; kB_c = arr_l["k_B_c"]; tris = arr_l["tris"]
    nP = len(kP_c); nB = len(tris); n_cov = res_l["n_cov"]
    prior_l = np.array([100.0, 1e12, 3.0, 3.0, 5.0, 1e12])  # Andrews+2026 Gauss f_NL prior (also evaluate flat below)
    fm_l = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="local", k_ic=k_ic)
    pk_s = build_pk_setup(N_g, L, np.array([0.005,0.012,0.020,0.030,0.042,0.056,0.072,0.090,0.105,0.120,0.135,0.150,0.165,0.180,0.195,0.210,0.225]), np.array([0.005,0.025,0.050,0.075,0.100,0.120,0.140]))
    b_s = build_bispectrum_setup(N_g, L, k_edges_B20)
    b_phi_fid = 2.0 * DELTA_C * (1.0 + b1L - P_UNIVERSAL)
    # At f_NL = 50, d_vec / db_phi = (f_NL / b_phi_fid) * d_vec_scale_dep / df_NL (dominant term in P & B)!
    # Measure exact dP, dB / db_phi at f_NL = 50 via 12 paired 2LPT boxes (fixing primordial phiNG at f_NL=50!)
    d_bphi = np.zeros(D_l.shape[1])
    d_fnl50 = np.zeros(D_l.shape[1])
    fnl_test = 50.0; dbp = 0.3; df_t = 20.0
    for s in range(12):
        x = np.random.default_rng(310000 + s).standard_normal((N_g, N_g, N_g))
        ops = fm_l.forward_operators(x, fnl_test)
        dp = fm_l.combine_delta_and_coeffs(ops, fnl_test, b1L, b2L, bK2L, b_nab, b_phi_override=b_phi_fid + dbp)
        dm = fm_l.combine_delta_and_coeffs(ops, fnl_test, b1L, b2L, bK2L, b_nab, b_phi_override=b_phi_fid - dbp)
        pp, bp, ocp = measure_summary(dp, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        pm, bm, ocm = measure_summary(dm, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        d_bphi += (np.concatenate([pp, bp, ocp]) - np.concatenate([pm, bm, ocm])) / (2.0 * dbp)
        opsp = fm_l.forward_operators(x, fnl_test + df_t)
        opsm = fm_l.forward_operators(x, fnl_test - df_t)
        fp = fm_l.combine_delta_and_coeffs(opsp, fnl_test + df_t, b1L, b2L, bK2L, b_nab)
        fm_ = fm_l.combine_delta_and_coeffs(opsm, fnl_test - df_t, b1L, b2L, bK2L, b_nab)
        pfp, bfp, ocfp = measure_summary(fp, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        pfm, bfm, ocfm = measure_summary(fm_, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        d_fnl50 += (np.concatenate([pfp, bfp, ocfp]) - np.concatenate([pfm, bfm, ocfm])) / (2.0 * df_t)
    d_bphi /= 12.0; d_fnl50 /= 12.0
    D7 = np.vstack([D_l, d_bphi[None, :]])
    D7[0] = d_fnl50
    for kpair in [(0.18, 0.10), (0.14, 0.14), (0.18, 0.18)]:
        idx = np.array([b for b in range(nP) if kP_c[b] <= kpair[0]+1e-6] + [nP+ti for ti,(i,j,l) in enumerate(tris) if kB_c[l] <= kpair[1]+1e-6])
        hf = (n_cov - 1.0) / (n_cov - len(idx) - 2.0)
        row = {}
        for lbl, sig_bp in [("fixed_univ", 1e-6), ("prior_0.5", 0.5), ("prior_1.0", 1.0), ("prior_2.0", 2.0), ("flat_bphi", 1e12)]:
            p7 = np.append(prior_l, sig_bp)
            s_fnl, _ = eval_fisher(D7, C_l * hf, p7, idx)
            # Also flat f_NL prior (primary)
            p7f = p7.copy(); p7f[0] = 1e12
            s_fnl_flat, _ = eval_fisher(D7, C_l * hf, p7f, idx)
            row[lbl] = {"sig": s_fnl, "sig_flat_fnl": s_fnl_flat}
        out["bphi_prior_ablation"][f"{kpair[0]:.2f}_{kpair[1]:.2f}"] = row
    print("[b_phi prior ablation @ f_NL=50, b_phi_fid=%.3f]" % b_phi_fid)
    for kp, row in out["bphi_prior_ablation"].items():
        print(f"  ({kp}): " + " | ".join(f"{k}={v['sig']:.1f} (flat={v['sig_flat_fnl']:.1f})" for k, v in row.items()))

    # 2. Triangle-binning convergence (Delta k_B = 0.020 vs 0.030) under PRIMARY flat f_NL prior
    pk_s2 = build_pk_setup(N_g, L, k_edges_P, k_edges_OC)
    b_s20 = build_bispectrum_setup(N_g, L, k_edges_B20)
    b_s30 = build_bispectrum_setup(N_g, L, k_edges_B30)
    p_flat = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12])
    for sh, df_s, p_std in [("local", 40.0, p_flat),
                            ("equilateral", 200.0, p_flat)]:
        fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape=sh, k_ic=k_ic)
        nP2 = len(k_edges_P) - 1; nB30 = len(b_s30["tris"])
        ntot30 = nP2 + nB30 + 2 * (len(k_edges_OC) - 1)
        def ev30(dk):
            p, b, oc = measure_summary(dk, N_g, L, pk_s2, b_s30, oc_k_cut=0.14)
            return np.concatenate([p, b, oc])
        D30 = np.zeros((6, ntot30))
        steps = [df_s, 0.05, 0.08, 0.08, 0.25, 0.03]
        for s in range(16):
            x = np.random.default_rng(410000 + s).standard_normal((N_g, N_g, N_g))
            o0 = fm.forward_operators(x, 0.0)
            D30[0] += (ev30(fm.combine_delta_and_coeffs(fm.forward_operators(x, df_s), df_s, b1L, b2L, bK2L, b_nab))
                       - ev30(fm.combine_delta_and_coeffs(fm.forward_operators(x, -df_s), -df_s, b1L, b2L, bK2L, b_nab))) / (2*df_s)
            for ip in range(1, 5):
                pp = [b1L, b2L, bK2L, b_nab]; pm = [b1L, b2L, bK2L, b_nab]
                pp[ip-1] += steps[ip]; pm[ip-1] -= steps[ip]
                D30[ip] += (ev30(fm.combine_delta_and_coeffs(o0, 0.0, *pp)) - ev30(fm.combine_delta_and_coeffs(o0, 0.0, *pm))) / (2*steps[ip])
        D30 /= 16.0; D30[5, :nP2] = 1.0 / 3e-4
        nc = 240
        Vc = np.zeros((nc, ntot30))
        for s in range(nc):
            x = np.random.default_rng(420000 + s).standard_normal((N_g, N_g, N_g))
            en = np.fft.rfftn(np.random.default_rng(430000 + s).normal(0.0, math.sqrt((1.0/3e-4)/dV), (N_g, N_g, N_g))); en[0,0,0] = 0.0
            Vc[s] = ev30(fm.combine_delta_and_coeffs(fm.forward_operators(x, 0.0), 0.0, b1L, b2L, bK2L, b_nab) + en)
        C30 = np.cov(Vc, rowvar=False)
        res_ref = json.load(open(f"pb_results_{sh}.json"))
        rec = {}
        for k in [0.10, 0.12, 0.14, 0.16, 0.18]:
            idx = np.array([b for b in range(nP2) if pk_s2["k_centers"][b] <= k+1e-6]
                           + [nP2+ti for ti,(i,j,l) in enumerate(b_s30["tris"]) if b_s30["k_centers"][l] <= k+1e-6])
            hf = (nc - 1.0) / (nc - len(idx) - 2.0)
            s30, _ = eval_fisher(D30, C30 * hf, p_std, idx)
            s20 = res_ref["PB_full"]["gb3"][f"{k:.2f}_{k:.2f}"]["sig_model"]
            rec[f"{k:.2f}"] = {"sig_dkB020": s20, "sig_dkB030": s30, "n_bins_030": int(len(idx)), "ratio_030_020": s30 / s20}
        out["dkB_convergence"][sh] = rec
        print(f"[dkB convergence {sh}]: " + " | ".join(f"k={k}: {v['sig_dkB020']:.1f} vs {v['sig_dkB030']:.1f} ({v['ratio_030_020']:.3f})" for k, v in rec.items()))

    # 3. Number density ablation (nbar = 1e-4, 3e-4, 1e-3) on shared f_NL=0 FastPM(64^3)+cubic+Poisson mocks (PRIMARY flat f_NL prior)
    for sh, df_s, p_std in [("local", 40.0, p_flat),
                            ("equilateral", 200.0, p_flat)]:
        fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape=sh, k_ic=k_ic)
        nP2 = len(k_edges_P) - 1; nB30 = len(b_s30["tris"]); ntot30 = nP2 + nB30 + 2*(len(k_edges_OC)-1)
        def ev30(dk):
            p, b, oc = measure_summary(dk, N_g, L, pk_s2, b_s30, oc_k_cut=0.14)
            return np.concatenate([p, b, oc])
        steps = [df_s, 0.05, 0.08, 0.08, 0.25, 0.03]
        D30 = np.zeros((6, ntot30))
        for s in range(12):
            x = np.random.default_rng(410000 + s).standard_normal((N_g, N_g, N_g))
            o0 = fm.forward_operators(x, 0.0)
            D30[0] += (ev30(fm.combine_delta_and_coeffs(fm.forward_operators(x, df_s), df_s, b1L, b2L, bK2L, b_nab))
                       - ev30(fm.combine_delta_and_coeffs(fm.forward_operators(x, -df_s), -df_s, b1L, b2L, bK2L, b_nab))) / (2*df_s)
            for ip in range(1, 5):
                pp = [b1L, b2L, bK2L, b_nab]; pm = [b1L, b2L, bK2L, b_nab]
                pp[ip-1] += steps[ip]; pm[ip-1] -= steps[ip]
                D30[ip] += (ev30(fm.combine_delta_and_coeffs(o0, 0.0, *pp)) - ev30(fm.combine_delta_and_coeffs(o0, 0.0, *pm))) / (2*steps[ip])
        D30 /= 12.0
        # Cache 12 FastPM(64^3)+cubic clean fields once per shape!
        d_clean_list = []
        x_list = []
        for s in range(12):
            xw = np.random.default_rng(50000 + s).standard_normal((N_g, N_g, N_g))
            x_list.append(xw)
            d_clean_list.append(build_fastpm_tracer_k(
                xw, cosmo, 64, N_g, L, z, sh, 0.0, k_ic, b1L, b2L, bK2L, b_nab,
                b3L_t, b_dK2L_t, n_steps=10, use_fastpm=True, noise_mode="none", nbar=3e-4, deconv_g=deconv_g,
            ))
        out["nbar_ablation"][sh] = {}
        for nb in [1e-4, 3e-4, 1e-3]:
            Pe = 1.0 / nb
            Dn = D30.copy(); Dn[5, :nP2] = Pe
            # Note: B(k1,k2,k3) has Poisson shot-noise term (P_g(k1)+P_g(k2)+P_g(k3))/nbar + 1/nbar^2,
            # so dB/d(ln P_eps) is small and absorbed in matched Gaussian noise covariance check;
            # here we evaluate exact Gaussian-noise baseline subtraction: subtract model P_eps and Poisson B_shot = (P1+P2+P3)*Peps + Peps^2!
            # Actually: our control d_ctrl already contains Peps, so for diffs on Poisson we also shift by exact theoretical shot bias only if modeled;
            # in run_pb_analysis.py, the analysis likelihood uses Gaussian noise (so B_eps = 1/nbar^2 is NOT subtracted, matching 2509.09673 Sec VII!).
            nc = 200
            Vc = np.zeros((nc, ntot30))
            for s in range(nc):
                x = np.random.default_rng(440000 + s).standard_normal((N_g, N_g, N_g))
                en = np.fft.rfftn(np.random.default_rng(450000 + s).normal(0.0, math.sqrt(Pe/dV), (N_g, N_g, N_g))); en[0,0,0] = 0.0
                Vc[s] = ev30(fm.combine_delta_and_coeffs(fm.forward_operators(x, 0.0), 0.0, b1L, b2L, bK2L, b_nab) + en)
            Cn = np.cov(Vc, rowvar=False)
            diffs_p = np.zeros((12, ntot30))
            for s in range(12):
                ek = np.fft.rfftn(np.random.default_rng(60000 + s).normal(0.0, math.sqrt(Pe/dV), (N_g, N_g, N_g))); ek[0,0,0] = 0.0
                vc = ev30(fm.combine_delta_and_coeffs(fm.forward_operators(x_list[s], 0.0), 0.0, b1L, b2L, bK2L, b_nab) + ek)
                dg_x = np.fft.irfftn(d_clean_list[s], s=(N_g, N_g, N_g), axes=(0, 1, 2))
                lam = np.maximum(1.0 + dg_x, 0.0) * (nb * dV)
                vp = np.zeros(ntot30)
                for ip in range(4):
                    c = np.random.default_rng(95000 + int(nb*1e5) + s*10 + ip).poisson(lam)
                    dp = np.fft.rfftn(c / np.mean(c) - 1.0); dp[0,0,0] = 0.0
                    vp += ev30(dp) / 4.0
                diffs_p[s] = vp - vc
            row = {}
            for k in [0.06, 0.09, 0.12, 0.15, 0.18]:
                idx_p = np.array([b for b in range(nP2) if pk_s2["k_centers"][b] <= k+1e-6])
                idx_pb = np.array(list(idx_p) + [nP2+ti for ti,(i,j,l) in enumerate(b_s30["tris"]) if b_s30["k_centers"][l] <= k+1e-6])
                idx_as = np.array([b for b in range(nP2) if pk_s2["k_centers"][b] <= 0.195+1e-6]
                                  + [nP2+ti for ti,(i,j,l) in enumerate(b_s30["tris"]) if b_s30["k_centers"][l] <= k+1e-6])
                hf_pb = (nc-1.0)/(nc-len(idx_pb)-2.0); hf_as = (nc-1.0)/(nc-len(idx_as)-2.0)
                spb, bpb = eval_fisher(Dn, Cn*hf_pb, p_std, idx_pb, diffs_p)
                sas, bas = eval_fisher(Dn, Cn*hf_as, p_std, idx_as, diffs_p)
                row[f"{k:.2f}"] = {
                    "pb_sig": spb, "pb_bs": float(np.mean(bpb)/spb), "pb_se": float(np.std(bpb,ddof=1)/math.sqrt(12)/spb),
                    "as_sig": sas, "as_bs": float(np.mean(bas)/sas),
                }
            out["nbar_ablation"][sh][f"{nb:.0e}"] = row
            print(f"[nbar {sh} {nb:.0e}] " + " | ".join(f"k={k}: PB={v['pb_sig']:.1f}({v['pb_bs']:+.2f}) as={v['as_sig']:.1f}({v['as_bs']:+.2f})" for k, v in row.items()))

    # 4. Equilateral b_psi = 1.0 check (scale-dependent equilateral PNG bias channel, Sharma+2025 arXiv:2511.14677)
    fm_e0 = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="equilateral", k_ic=k_ic, b_psi_fid=0.0)
    fm_e1 = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="equilateral", k_ic=k_ic, b_psi_fid=1.0)
    Pe = 1.0 / 3e-4; p_eq = p_flat
    nP2 = len(k_edges_P)-1; nB30 = len(b_s30["tris"]); ntot30 = nP2+nB30+2*(len(k_edges_OC)-1)
    def ev30(dk):
        p, b, oc = measure_summary(dk, N_g, L, pk_s2, b_s30, oc_k_cut=0.14)
        return np.concatenate([p, b, oc])
    D0 = np.zeros((6, ntot30)); D1 = np.zeros((6, ntot30))
    df_s = 200.0; steps = [df_s, 0.05, 0.08, 0.08, 0.25, 0.03]
    for s in range(16):
        x = np.random.default_rng(410000 + s).standard_normal((N_g, N_g, N_g))
        o0 = fm_e0.forward_operators(x, 0.0)
        D0[0] += (ev30(fm_e0.combine_delta_and_coeffs(fm_e0.forward_operators(x, df_s), df_s, b1L, b2L, bK2L, b_nab))
                  - ev30(fm_e0.combine_delta_and_coeffs(fm_e0.forward_operators(x, -df_s), -df_s, b1L, b2L, bK2L, b_nab))) / (2*df_s)
        D1[0] += (ev30(fm_e1.combine_delta_and_coeffs(fm_e1.forward_operators(x, df_s), df_s, b1L, b2L, bK2L, b_nab))
                  - ev30(fm_e1.combine_delta_and_coeffs(fm_e1.forward_operators(x, -df_s), -df_s, b1L, b2L, bK2L, b_nab))) / (2*df_s)
        for ip in range(1, 5):
            pp = [b1L, b2L, bK2L, b_nab]; pm = [b1L, b2L, bK2L, b_nab]
            pp[ip-1] += steps[ip]; pm[ip-1] -= steps[ip]
            dv = (ev30(fm_e0.combine_delta_and_coeffs(o0, 0.0, *pp)) - ev30(fm_e0.combine_delta_and_coeffs(o0, 0.0, *pm))) / (2*steps[ip])
            D0[ip] += dv; D1[ip] += dv
    D0 /= 16.0; D1 /= 16.0; D0[5, :nP2] = Pe; D1[5, :nP2] = Pe
    nc = 240; Vc = np.zeros((nc, ntot30))
    for s in range(nc):
        x = np.random.default_rng(420000 + s).standard_normal((N_g, N_g, N_g))
        en = np.fft.rfftn(np.random.default_rng(430000 + s).normal(0.0, math.sqrt(Pe/dV), (N_g, N_g, N_g))); en[0,0,0] = 0.0
        Vc[s] = ev30(fm_e0.combine_delta_and_coeffs(fm_e0.forward_operators(x, 0.0), 0.0, b1L, b2L, bK2L, b_nab) + en)
    Ceq = np.cov(Vc, rowvar=False)
    for k in [0.12, 0.15, 0.18]:
        idx_p = np.array([b for b in range(nP2) if pk_s2["k_centers"][b] <= k+1e-6])
        idx_pb = np.array(list(idx_p) + [nP2+ti for ti,(i,j,l) in enumerate(b_s30["tris"]) if b_s30["k_centers"][l] <= k+1e-6])
        hfp = (nc-1.0)/(nc-len(idx_p)-2.0); hfpb = (nc-1.0)/(nc-len(idx_pb)-2.0)
        p0, _ = eval_fisher(D0, Ceq*hfp, p_eq, idx_p); p1, _ = eval_fisher(D1, Ceq*hfp, p_eq, idx_p)
        pb0, _ = eval_fisher(D0, Ceq*hfpb, p_eq, idx_pb); pb1, _ = eval_fisher(D1, Ceq*hfpb, p_eq, idx_pb)
        out["bpsi_ablation"][f"{k:.2f}"] = {"P_bpsi0": p0, "P_bpsi1": p1, "PB_bpsi0": pb0, "PB_bpsi1": pb1}
    print("[equilateral b_psi=1.0] " + " | ".join(f"k={k}: P {v['P_bpsi0']:.0f}->{v['P_bpsi1']:.0f}, PB {v['PB_bpsi0']:.0f}->{v['PB_bpsi1']:.0f}" for k, v in out["bpsi_ablation"].items()))

    with open("bonus_ablations.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved bonus_ablations.json")


if __name__ == "__main__":
    run_nbar_and_binning_ablation()
