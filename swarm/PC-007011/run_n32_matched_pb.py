#!/usr/bin/env python3
"""
Apples-to-apples N_g = 32^3 matched P, P+B, and exact 3D HMC FLI comparison
using IDENTICAL seeds, cosmology, FastPM(64^3, 10 steps) mocks, 2nd-order
Lagrangian bias model, priors, and noise model as run_hmc_fli_suite!

Saves n32_pb_matched_{shape}.json for direct side-by-side FLI vs P+B error
ratios at matched k_max = 0.06, 0.08, 0.095 h/Mpc.

Usage:
  OMP_NUM_THREADS=1 python3 run_n32_matched_pb.py
"""
import json
import math
import os
import time
import numpy as np

from sim_fastpm import Cosmology, make_kgrid
from field_model import ForwardModel2LPT
from run_pb_analysis import (
    build_pk_setup, build_bispectrum_setup, measure_summary, build_fastpm_tracer_k,
    build_bstoch_templates,
)


def eval_fisher(derivs, C, prior_std, idx, dm_arr=None):
    Cs = C[np.ix_(idx, idx)]
    sd = np.sqrt(np.maximum(np.diag(Cs), 1e-300))
    R = Cs / np.outer(sd, sd)
    Ri = np.linalg.inv(R)
    Dw = derivs[:, idx] / sd[None, :]
    Pinv = np.diag(1.0 / (prior_std**2))
    H = Dw @ Ri @ Dw.T + Pinv
    Hi = np.linalg.inv(H)
    sig = math.sqrt(max(Hi[0, 0], 0.0))
    if dm_arr is None:
        return sig, None
    b_arr = (Hi @ (Dw @ (Ri @ (dm_arr[:, idx] / sd).T)))[0]
    return sig, b_arr


def run_shape_n32(shape, out_dir="."):
    cosmo = Cosmology()
    N_g = 32; N_pm = 64; L = 1000.0; z = 0.5; k_ic = 0.095; nbar = 3e-4
    P_eps_fid = 1.0 / nbar; dV = (L / N_g)**3
    b1L, b2L, bK2L, b_nab = 1.0, 0.5, -0.3, 0.0
    b3L_t, b_dK2L_t = 0.8, -0.5

    if shape == "local":
        df_step = 40.0
        prior_std_gauss = np.array([100.0, 1e12, 3.0, 3.0, 5.0, 1e12])
    else:
        df_step = 200.0
        prior_std_gauss = np.array([1000.0, 1e12, 3.0, 3.0, 5.0, 1e12])
    prior_std = prior_std_gauss.copy(); prior_std[0] = 1e12  # PRIMARY: flat f_NL prior
    steps = [df_step, 0.05, 0.08, 0.08, 0.25, 0.03]

    k1, kr, _, _ = make_kgrid(N_g, L)
    dx = L / N_g
    W = (np.sinc(k1 * dx / (2 * np.pi))**3)[:, None, None] * (np.sinc(k1 * dx / (2 * np.pi))**3)[None, :, None] * (np.sinc(kr * dx / (2 * np.pi))**3)[None, None, :]
    deconv_g = np.where(W > 0.1, 1.0 / W, 0.0)

    k_edges_P = np.array([0.005, 0.015, 0.025, 0.040, 0.060, 0.080, 0.095])
    k_edges_B = np.array([0.005, 0.025, 0.045, 0.060, 0.080, 0.095])
    k_edges_OC = np.array([0.005, 0.045, 0.095])
    pk_setup = build_pk_setup(N_g, L, k_edges_P, k_edges_OC)
    b_setup = build_bispectrum_setup(N_g, L, k_edges_B)
    nP = len(k_edges_P) - 1; nB = len(b_setup["tris"])
    n_tot = nP + nB + 2 * (len(k_edges_OC) - 1)
    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape=shape, k_ic=k_ic)

    def ev(dk):
        p, b, oc = measure_summary(dk, N_g, L, pk_setup, b_setup, oc_k_cut=0.095)
        return np.concatenate([p, b, oc])

    # Derivatives (paired, 24 seeds)
    n_der = 24
    derivs = np.zeros((6, n_tot))
    for s in range(n_der):
        x = np.random.default_rng(1000 + s).standard_normal((N_g, N_g, N_g))
        ops0 = fm.forward_operators(x, 0.0)
        opsp = fm.forward_operators(x, +df_step)
        opsm = fm.forward_operators(x, -df_step)
        dp = fm.combine_delta_and_coeffs(opsp, +df_step, b1L, b2L, bK2L, b_nab)
        dm = fm.combine_delta_and_coeffs(opsm, -df_step, b1L, b2L, bK2L, b_nab)
        derivs[0] += (ev(dp) - ev(dm)) / (2.0 * df_step)
        for ip in range(1, 5):
            pp = [b1L, b2L, bK2L, b_nab]; pm = [b1L, b2L, bK2L, b_nab]
            pp[ip - 1] += steps[ip]; pm[ip - 1] -= steps[ip]
            derivs[ip] += (ev(fm.combine_delta_and_coeffs(ops0, 0.0, *pp)) - ev(fm.combine_delta_and_coeffs(ops0, 0.0, *pm))) / (2.0 * steps[ip])
    derivs /= n_der
    derivs[5, :nP] = P_eps_fid

    # Covariance (400 matched 2LPT + Gaussian noise)
    n_cov = 400
    V_cov = np.zeros((n_cov, n_tot))
    for s in range(n_cov):
        x = np.random.default_rng(20000 + s).standard_normal((N_g, N_g, N_g))
        en = np.fft.rfftn(np.random.default_rng(30000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
        en[0, 0, 0] = 0.0
        V_cov[s] = ev(fm.combine_delta_and_coeffs(fm.forward_operators(x, 0.0), 0.0, b1L, b2L, bK2L, b_nab) + en)
    C_emp = np.cov(V_cov, rowvar=False)
    mu_m = np.mean(V_cov, axis=0)

    # Paired mocks (same 10 seeds 50000+s as run_hmc_fli_suite!)
    n_mock = 16
    diffs = {mt: np.zeros((n_mock, n_tot)) for mt in ["null", "grav", "gb3", "gb3_poiss"]}
    for s in range(n_mock):
        xw = np.random.default_rng(50000 + s).standard_normal((N_g, N_g, N_g))
        ek = np.fft.rfftn(np.random.default_rng(60000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
        ek[0, 0, 0] = 0.0
        vc = ev(fm.combine_delta_and_coeffs(fm.forward_operators(xw, 0.0), 0.0, b1L, b2L, bK2L, b_nab) + ek)
        x0 = np.random.default_rng(70000 + s).standard_normal((N_g, N_g, N_g))
        e0 = np.fft.rfftn(np.random.default_rng(80000 + s).normal(0.0, math.sqrt(P_eps_fid / dV), (N_g, N_g, N_g)))
        e0[0, 0, 0] = 0.0
        diffs["null"][s] = ev(fm.combine_delta_and_coeffs(fm.forward_operators(x0, 0.0), 0.0, b1L, b2L, bK2L, b_nab) + e0) - mu_m
        dg = build_fastpm_tracer_k(xw, cosmo, N_pm, N_g, L, z, shape, 0.0, k_ic, b1L, b2L, bK2L, b_nab, 0.0, 0.0, n_steps=10, use_fastpm=True, noise_mode="none", nbar=nbar, deconv_g=deconv_g) + ek
        diffs["grav"][s] = ev(dg) - vc
        db_c = build_fastpm_tracer_k(xw, cosmo, N_pm, N_g, L, z, shape, 0.0, k_ic, b1L, b2L, bK2L, b_nab, b3L_t, b_dK2L_t, n_steps=10, use_fastpm=True, noise_mode="none", nbar=nbar, deconv_g=deconv_g)
        diffs["gb3"][s] = ev(db_c + ek) - vc
        dg_x = np.fft.irfftn(db_c, s=(N_g, N_g, N_g), axes=(0, 1, 2))
        lam = np.maximum(1.0 + dg_x, 0.0) * (nbar * dV)
        vp = np.zeros(n_tot)
        for ip in range(4):
            c = np.random.default_rng(90000 + s * 10 + ip).poisson(lam)
            dp = np.fft.rfftn(c / np.mean(c) - 1.0); dp[0, 0, 0] = 0.0
            vp += ev(dp) / 4.0
        diffs["gb3_poiss"][s] = vp - vc

    kP_c = pk_setup["k_centers"]; kB_c = b_setup["k_centers"]; tris = b_setup["tris"]
    t_A0, t_B1 = build_bstoch_templates(mu_m, nbar, kP_c, kB_c, tris, n_tot, mode="P_det")
    derivs8 = np.vstack([derivs, t_A0[None, :], t_B1[None, :]])
    prior_std8 = np.append(prior_std, [1e12, 1e12])
    prior_std_gauss8 = np.append(prior_std_gauss, [1e12, 1e12])
    out = {"shape": shape, "mock_f_nl_true": 0.0, "shared_gaussian_ic_mocks": True,
           "primary_fnl_prior": "flat", "primary_bstoch_model": "8-param (flat A_shot0, B_shot)",
           "N_g": N_g, "N_pm": N_pm, "L": L, "z": z, "nbar": nbar,
           "n_cov": n_cov, "n_mock": n_mock, "k_P_c": kP_c.tolist(), "k_B_c": kB_c.tolist(),
           "results": {}, "results_gauss_prior": {}, "results_no_bstoch_6p": {}}
    print(f"\n=== N=32 Matched P / P+B [{shape}] (8-param flat f_NL, A_shot0, B_shot) ===")
    for kF in [0.06, 0.08, 0.095]:
        idx_P = np.array([b for b in range(nP) if kP_c[b] <= kF + 1e-6])
        idx_PB = np.array(list(idx_P) + [nP + ti for ti, (i, j, l) in enumerate(tris) if kB_c[l] <= kF + 1e-6])
        hf_P = (n_cov - 1.0) / (n_cov - len(idx_P) - 2.0)
        hf_PB = (n_cov - 1.0) / (n_cov - len(idx_PB) - 2.0)
        kkey = f"{kF:.3f}".rstrip("0").rstrip(".") if kF != 0.095 else "0.095"
        for okey, d_pb, pr_p, pr_pb in [
            ("results", derivs8, prior_std, prior_std8),
            ("results_gauss_prior", derivs8, prior_std_gauss, prior_std_gauss8),
            ("results_no_bstoch_6p", derivs, prior_std, prior_std),
        ]:
            rec = {}
            for mname, d_use, pr_use, idx, hf in [
                ("P_only", derivs, pr_p, idx_P, hf_P),
                ("PB_full", d_pb, pr_pb, idx_PB, hf_PB),
            ]:
                sig, _ = eval_fisher(d_use, C_emp * hf, pr_use, idx)
                rm = {"sig": sig, "n_bins": int(len(idx))}
                for mt in ["null", "grav", "gb3", "gb3_poiss"]:
                    _, ba = eval_fisher(d_use, C_emp * hf, pr_use, idx, diffs[mt])
                    bm = float(np.mean(ba)); bse = float(np.std(ba, ddof=1) / math.sqrt(n_mock))
                    rm[mt] = {"bias": bm, "bias_se": bse, "b_over_s": bm / sig, "b_over_s_se": bse / sig}
                rec[mname] = rm
            out[okey][kkey] = rec
        rp, rb = out["results"][kkey]["P_only"], out["results"][kkey]["PB_full"]
        rb6 = out["results_no_bstoch_6p"][kkey]["PB_full"]
        print(f"  kF={kF}: P sig={rp['sig']:.1f} (gb3={rp['gb3']['b_over_s']:+.3f}, poiss={rp['gb3_poiss']['b_over_s']:+.3f}) | "
              f"P+B_8p({rb['n_bins']}) sig={rb['sig']:.1f} (grav={rb['grav']['b_over_s']:+.3f}, gb3={rb['gb3']['b_over_s']:+.3f}, poiss={rb['gb3_poiss']['b_over_s']:+.3f}) "
              f"[6p: sig={rb6['sig']:.1f}, poiss={rb6['gb3_poiss']['b_over_s']:+.3f}]")

    out_path = os.path.join(out_dir, f"n32_pb_matched_{shape}.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    for sh in ["local", "equilateral"]:
        run_shape_n32(sh)
