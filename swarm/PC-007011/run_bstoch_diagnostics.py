#!/usr/bin/env python3
"""
Targeted diagnostics for the 8-parameter P+B model with the two standard
stochastic bispectrum terms:
  B_stoch(k1, k2, k3) = A_shot0 / nbar^2 + B_shot * (P_det(k1) + P_det(k2) + P_det(k3)) / nbar.

Runs three complementary checks (all reproducible on <= 2 CPU cores):
  1. Component separation (N_g=64^3, N_pm=96^3, n_mock=32, n_poiss=16):
     Separates unclipped FastPM+cubic (`gb3`), void-rectified `max(1+dg,0)`
     FastPM+cubic with Gaussian noise (`gb3_clip`), void-rectified Poisson
     (`gb3_poiss`), pure Poisson increment (`poiss_only = gb3_poiss - gb3_clip`),
     and 2LPT void-rectification (`2lpt_clip`) vs pure 2LPT Poisson (`2lpt_poiss_only`).
  2. Matched Poisson-sampled covariance check (N_g=64^3, n_cov=1000):
     Compares 8-parameter flat-prior uncertainties, biases, and scale-cut gains
     using the Gaussian-noise covariance C_gauss (from pb_arrays_*.npz) vs a
     matched 1000-box Poisson-sampled 2LPT covariance C_poiss, plus Godambe
     sandwich uncertainties.
  3. Extended-k scale-cut test (N_g=96^3, N_pm=96^3, k_ic=0.285, k_P<=0.28,
     k_B<=0.24, f_NL=0, n_der=24, n_cov=600, n_mock=48, n_poiss=8):
     Tests whether pushing cutoffs beyond the baseline k_B=0.18 ceiling restores
     an asymmetric P(k_P)+B(k_B) gain once (A_shot0, B_shot) are marginalized.

Outputs `bstoch_diagnostics.json`.
Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 run_bstoch_diagnostics.py --workers 2
"""
import argparse
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

from sim_fastpm import Cosmology, make_kgrid
from field_model import ForwardModel2LPT
from run_pb_analysis import (
    _worker_init, _setup_grids, measure_summary, build_fastpm_grav_and_gb3_k,
)


def _split(n, nw):
    all_s = list(range(n))
    return [all_s[i::nw] for i in range(nw) if all_s[i::nw]]


def build_bstoch_templates(mu_model, nbar, k_P_c, k_B_c, tris, n_tot):
    nP = len(k_P_c)
    Peps = 1.0 / nbar
    P_det = np.maximum(mu_model[:nP] - Peps, 0.0)
    P_B_det = np.interp(k_B_c, k_P_c, P_det)
    t0 = np.zeros(n_tot)
    t1 = np.zeros(n_tot)
    for ti, (i, j, l) in enumerate(tris):
        t0[nP + ti] = Peps**2
        t1[nP + ti] = Peps * (P_B_det[i] + P_B_det[j] + P_B_det[l])
    return t0, t1


def eval_8p(D8, C_model, C_true, prior8, idx, diff_arr=None):
    Cm = C_model[np.ix_(idx, idx)]
    Ct = C_true[np.ix_(idx, idx)]
    sd = np.sqrt(np.maximum(np.diag(Cm), 1e-300))
    Ri = np.linalg.inv(Cm / np.outer(sd, sd))
    Dw = D8[:, idx] / sd[None, :]
    pinv = np.diag([0.0 if (not np.isfinite(s) or s > 1e11) else 1.0 / (s**2) for s in prior8])
    Hi = np.linalg.inv(Dw @ Ri @ Dw.T + pinv)
    sig_m = math.sqrt(max(Hi[0, 0], 0.0))
    Jt_w = Ct / np.outer(sd, sd)
    J_s = Dw @ Ri @ Jt_w @ Ri @ Dw.T
    cov_G = Hi @ (J_s + pinv) @ Hi
    sig_G = math.sqrt(max(cov_G[0, 0], 0.0))
    if diff_arr is None:
        return sig_m, sig_G, None, None
    b_arr = (Hi @ (Dw @ (Ri @ (diff_arr[:, idx] / sd).T)))[0]
    bm = float(np.mean(b_arr))
    bse = float(np.std(b_arr, ddof=1) / math.sqrt(len(b_arr)))
    return sig_m, sig_G, bm, bse


# ---------- Part 1: Clipping vs pure Poisson component separation (N=64^3) ----------

def _comp_worker(cfg):
    seeds = cfg["seeds"]
    N_g, N_pm, L, z, k_ic, nbar, n_poiss = (
        cfg["N_g"], cfg["N_pm"], cfg["L"], cfg["z"], cfg["k_ic"], cfg["nbar"], cfg["n_poiss"]
    )
    Peps = 1.0 / nbar; dV = (L / N_g)**3
    cosmo = Cosmology()
    pk_s, b_s, deconv_g = _setup_grids(N_g, L, cfg["k_edges_P"], cfg["k_edges_B"], cfg["k_edges_OC"])
    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="local", k_ic=k_ic)
    n_tot = len(pk_s["k_centers"]) + len(b_s["tris"]) + 2 * len(pk_s["oc_centers"])

    def ev(dk):
        p, b, o = measure_summary(dk, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        return np.concatenate([p, b, o])

    m = len(seeds)
    d_gb3 = np.empty((m, n_tot))
    d_clip = np.empty((m, n_tot))
    d_poiss = np.empty((m, n_tot))
    d_2clip = np.empty((m, n_tot))
    d_2poiss = np.empty((m, n_tot))
    fneg_g = np.empty(m); fneg_2 = np.empty(m)
    mpos_g = np.empty(m); mpos_2 = np.empty(m)

    for i, s in enumerate(seeds):
        xw = np.random.default_rng(50000 + s).standard_normal((N_g, N_g, N_g))
        eps0 = np.fft.rfftn(np.random.default_rng(60000 + s).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g)))
        eps0[0, 0, 0] = 0.0
        ops = fm.forward_operators(xw, 0.0)
        d_ctrl_clean = fm.combine_delta_and_coeffs(ops, 0.0, 1.0, 0.5, -0.3, 0.0)
        vc0 = ev(d_ctrl_clean + eps0)

        _, d_gb3_clean = build_fastpm_grav_and_gb3_k(
            xw, cosmo, N_pm, N_g, L, z, "local", 0.0, k_ic,
            1.0, 0.5, -0.3, 0.0, 0.8, -0.5, n_steps=10, deconv_g=deconv_g,
        )
        d_gb3[i] = ev(d_gb3_clean + eps0) - vc0

        dg_x = np.fft.irfftn(d_gb3_clean, s=(N_g, N_g, N_g), axes=(0, 1, 2))
        fneg_g[i] = float(np.mean(dg_x < -1.0))
        pos_g = np.maximum(1.0 + dg_x, 0.0); mpos_g[i] = float(np.mean(pos_g))
        d_clip_clean = np.fft.rfftn(pos_g / mpos_g[i] - 1.0); d_clip_clean[0, 0, 0] = 0.0
        d_clip[i] = ev(d_clip_clean + eps0) - vc0

        d2_x = np.fft.irfftn(d_ctrl_clean, s=(N_g, N_g, N_g), axes=(0, 1, 2))
        fneg_2[i] = float(np.mean(d2_x < -1.0))
        pos_2 = np.maximum(1.0 + d2_x, 0.0); mpos_2[i] = float(np.mean(pos_2))
        d_2c_clean = np.fft.rfftn(pos_2 / mpos_2[i] - 1.0); d_2c_clean[0, 0, 0] = 0.0
        d_2clip[i] = ev(d_2c_clean + eps0) - vc0

        lam_g = pos_g * (nbar * dV)
        lam_2 = pos_2 * (nbar * dV)
        vpg = np.zeros(n_tot); vp2 = np.zeros(n_tot); vc_acc = vc0.copy()
        for ip in range(n_poiss):
            cg = np.random.default_rng(90000 + s * 100 + ip).poisson(lam_g)
            dkg = np.fft.rfftn(cg / np.mean(cg) - 1.0); dkg[0, 0, 0] = 0.0
            vpg += ev(dkg)
            c2 = np.random.default_rng(290000 + s * 100 + ip).poisson(lam_2)
            dk2 = np.fft.rfftn(c2 / np.mean(c2) - 1.0); dk2[0, 0, 0] = 0.0
            vp2 += ev(dk2)
            if ip > 0:
                em = np.fft.rfftn(np.random.default_rng(190000 + s * 100 + ip).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g)))
                em[0, 0, 0] = 0.0
                vc_acc += ev(d_ctrl_clean + em)
        d_poiss[i] = (vpg - vc_acc) / float(n_poiss)
        d_2poiss[i] = (vp2 - vc_acc) / float(n_poiss)

    return d_gb3, d_clip, d_poiss, d_2clip, d_2poiss, fneg_g, fneg_2, mpos_g, mpos_2


# ---------- Part 2: Matched Poisson-sampled 2LPT covariance (N=64^3) ----------

def _poiss_cov_worker(cfg):
    seeds = cfg["seeds"]
    N_g, L, z, k_ic, nbar = cfg["N_g"], cfg["L"], cfg["z"], cfg["k_ic"], cfg["nbar"]
    dV = (L / N_g)**3
    cosmo = Cosmology()
    pk_s, b_s, _ = _setup_grids(N_g, L, cfg["k_edges_P"], cfg["k_edges_B"], cfg["k_edges_OC"])
    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="local", k_ic=k_ic)
    n_tot = len(pk_s["k_centers"]) + len(b_s["tris"]) + 2 * len(pk_s["oc_centers"])
    out = np.empty((len(seeds), n_tot), dtype=np.float64)
    for i, s in enumerate(seeds):
        xw = np.random.default_rng(30000 + s).standard_normal((N_g, N_g, N_g))
        ops = fm.forward_operators(xw, 0.0)
        d_clean = fm.combine_delta_and_coeffs(ops, 0.0, 1.0, 0.5, -0.3, 0.0)
        dg_x = np.fft.irfftn(d_clean, s=(N_g, N_g, N_g), axes=(0, 1, 2))
        lam = np.maximum(1.0 + dg_x, 0.0) * (nbar * dV)
        c = np.random.default_rng(340000 + s).poisson(lam)
        dp = np.fft.rfftn(c / np.mean(c) - 1.0); dp[0, 0, 0] = 0.0
        p, b, o = measure_summary(dp, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        out[i] = np.concatenate([p, b, o])
    return out


# ---------- Part 3: Extended-k suite (N_g=96^3, N_pm=96^3, k_ic=0.285) ----------

def _ext_der_worker(cfg):
    seeds = cfg["seeds"]
    N_g, L, z, k_ic, nbar = cfg["N_g"], cfg["L"], cfg["z"], cfg["k_ic"], cfg["nbar"]
    b1L, b2L, bK2L, b_nab = cfg["b_fid"]
    df_loc, df_eq = 40.0, 200.0
    steps_b = [0.1, 0.15, 0.15, 0.5, 0.05]
    Peps = 1.0 / nbar; dV = (L / N_g)**3
    cosmo = Cosmology()
    pk_s, b_s, _ = _setup_grids(N_g, L, cfg["k_edges_P"], cfg["k_edges_B"], cfg["k_edges_OC"])
    fm_l = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="local", k_ic=k_ic)
    fm_e = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="equilateral", k_ic=k_ic)
    n_tot = len(pk_s["k_centers"]) + len(b_s["tris"]) + 2 * len(pk_s["oc_centers"])

    def ev(dk):
        p, b, o = measure_summary(dk, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        return np.concatenate([p, b, o])

    dl = np.zeros((6, n_tot)); de = np.zeros((6, n_tot))
    for s in seeds:
        x = np.random.default_rng(810000 + s).standard_normal((N_g, N_g, N_g))
        ek = np.fft.rfftn(np.random.default_rng(820000 + s).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g))); ek[0, 0, 0] = 0.0
        o0 = fm_l.forward_operators(x, 0.0)
        d0 = fm_l.combine_delta_and_coeffs(o0, 0.0, b1L, b2L, bK2L, b_nab)
        dl[0] += (ev(fm_l.combine_delta_and_coeffs(fm_l.forward_operators(x, +df_loc), +df_loc, b1L, b2L, bK2L, b_nab) + ek)
                  - ev(fm_l.combine_delta_and_coeffs(fm_l.forward_operators(x, -df_loc), -df_loc, b1L, b2L, bK2L, b_nab) + ek)) / (2.0 * df_loc)
        de[0] += (ev(fm_e.combine_delta_and_coeffs(fm_e.forward_operators(x, +df_eq), +df_eq, b1L, b2L, bK2L, b_nab) + ek)
                  - ev(fm_e.combine_delta_and_coeffs(fm_e.forward_operators(x, -df_eq), -df_eq, b1L, b2L, bK2L, b_nab) + ek)) / (2.0 * df_eq)
        for ip, (db1, db2, dbk, dbn) in enumerate([(steps_b[0],0,0,0),(0,steps_b[1],0,0),(0,0,steps_b[2],0),(0,0,0,steps_b[3])], start=1):
            dv = (ev(fm_l.combine_delta_and_coeffs(o0, 0.0, b1L+db1, b2L+db2, bK2L+dbk, b_nab+dbn) + ek)
                  - ev(fm_l.combine_delta_and_coeffs(o0, 0.0, b1L-db1, b2L-db2, bK2L-dbk, b_nab-dbn) + ek)) / (2.0 * steps_b[ip-1])
            dl[ip] += dv; de[ip] += dv
        h = steps_b[4]
        dv = (ev(d0 + ek * math.exp(0.5 * h)) - ev(d0 + ek * math.exp(-0.5 * h))) / (2.0 * h)
        dl[5] += dv; de[5] += dv
    return dl, de


def _ext_cov_worker(cfg):
    seeds = cfg["seeds"]
    N_g, L, z, k_ic, nbar = cfg["N_g"], cfg["L"], cfg["z"], cfg["k_ic"], cfg["nbar"]
    b1L, b2L, bK2L, b_nab = cfg["b_fid"]
    Peps = 1.0 / nbar; dV = (L / N_g)**3
    cosmo = Cosmology()
    pk_s, b_s, _ = _setup_grids(N_g, L, cfg["k_edges_P"], cfg["k_edges_B"], cfg["k_edges_OC"])
    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="local", k_ic=k_ic)
    n_tot = len(pk_s["k_centers"]) + len(b_s["tris"]) + 2 * len(pk_s["oc_centers"])
    out = np.empty((len(seeds), n_tot), dtype=np.float64)
    for i, s in enumerate(seeds):
        x = np.random.default_rng(830000 + s).standard_normal((N_g, N_g, N_g))
        ek = np.fft.rfftn(np.random.default_rng(840000 + s).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g))); ek[0, 0, 0] = 0.0
        ops = fm.forward_operators(x, 0.0)
        d = fm.combine_delta_and_coeffs(ops, 0.0, b1L, b2L, bK2L, b_nab) + ek
        p, b, o = measure_summary(d, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        out[i] = np.concatenate([p, b, o])
    return out


def _ext_mock_worker(cfg):
    seeds = cfg["seeds"]
    N_g, N_pm, L, z, k_ic, nbar, n_poiss = (
        cfg["N_g"], cfg["N_pm"], cfg["L"], cfg["z"], cfg["k_ic"], cfg["nbar"], cfg["n_poiss"]
    )
    b1L, b2L, bK2L, b_nab = cfg["b_fid"]
    b3L, b_dK2L = cfg["b_cub"]
    Peps = 1.0 / nbar; dV = (L / N_g)**3
    cosmo = Cosmology()
    pk_s, b_s, deconv_g = _setup_grids(N_g, L, cfg["k_edges_P"], cfg["k_edges_B"], cfg["k_edges_OC"])
    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="local", k_ic=k_ic)
    n_tot = len(pk_s["k_centers"]) + len(b_s["tris"]) + 2 * len(pk_s["oc_centers"])

    def ev(dk):
        p, b, o = measure_summary(dk, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        return np.concatenate([p, b, o])

    m = len(seeds)
    d_grav = np.empty((m, n_tot)); d_gb3 = np.empty((m, n_tot))
    d_clip = np.empty((m, n_tot)); d_poiss = np.empty((m, n_tot))
    fneg = np.empty(m)
    for i, s in enumerate(seeds):
        xw = np.random.default_rng(850000 + s).standard_normal((N_g, N_g, N_g))
        eps0 = np.fft.rfftn(np.random.default_rng(860000 + s).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g))); eps0[0, 0, 0] = 0.0
        ops = fm.forward_operators(xw, 0.0)
        d_ctrl = fm.combine_delta_and_coeffs(ops, 0.0, b1L, b2L, bK2L, b_nab)
        vc0 = ev(d_ctrl + eps0)
        dg_c, db_c = build_fastpm_grav_and_gb3_k(
            xw, cosmo, N_pm, N_g, L, z, "local", 0.0, k_ic,
            b1L, b2L, bK2L, b_nab, b3L, b_dK2L, n_steps=10, deconv_g=deconv_g,
        )
        d_grav[i] = ev(dg_c + eps0) - vc0
        d_gb3[i] = ev(db_c + eps0) - vc0
        dg_x = np.fft.irfftn(db_c, s=(N_g, N_g, N_g), axes=(0, 1, 2))
        fneg[i] = float(np.mean(dg_x < -1.0))
        pos = np.maximum(1.0 + dg_x, 0.0)
        dc_k = np.fft.rfftn(pos / np.mean(pos) - 1.0); dc_k[0, 0, 0] = 0.0
        d_clip[i] = ev(dc_k + eps0) - vc0

        lam = pos * (nbar * dV)
        vp = np.zeros(n_tot); vc_acc = vc0.copy()
        for ip in range(n_poiss):
            c = np.random.default_rng(870000 + s * 100 + ip).poisson(lam)
            dk = np.fft.rfftn(c / np.mean(c) - 1.0); dk[0, 0, 0] = 0.0
            vp += ev(dk)
            if ip > 0:
                em = np.fft.rfftn(np.random.default_rng(880000 + s * 100 + ip).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g))); em[0, 0, 0] = 0.0
                vc_acc += ev(d_ctrl + em)
        d_poiss[i] = (vp - vc_acc) / float(n_poiss)
    return d_grav, d_gb3, d_clip, d_poiss, fneg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--n-comp", type=int, default=32)
    ap.add_argument("--n-pcov", type=int, default=1000)
    ap.add_argument("--ext-nder", type=int, default=24)
    ap.add_argument("--ext-ncov", type=int, default=600)
    ap.add_argument("--ext-nmock", type=int, default=48)
    ap.add_argument("--ext-npoiss", type=int, default=8)
    ap.add_argument("--out-dir", type=str, default=".")
    args = ap.parse_args()
    workers = max(1, min(args.workers, 2))
    t_all = time.time()

    k_edges_P64 = np.array([0.005, 0.012, 0.020, 0.030, 0.042, 0.056, 0.072,
                            0.090, 0.105, 0.120, 0.135, 0.150, 0.165, 0.180,
                            0.195, 0.210, 0.225])
    k_edges_B64 = np.array([0.005, 0.020, 0.040, 0.060, 0.080, 0.100, 0.120,
                            0.140, 0.160, 0.180])
    k_edges_OC64 = np.array([0.005, 0.025, 0.050, 0.075, 0.100, 0.120, 0.140])

    out = {}

    with ProcessPoolExecutor(max_workers=workers, initializer=_worker_init) as ex:
        # ---- PART 1: Clipping vs pure-Poisson component separation ----
        t0 = time.time()
        cfg1 = dict(N_g=64, N_pm=96, L=1000.0, z=0.5, k_ic=0.195, nbar=3e-4, n_poiss=16,
                    k_edges_P=k_edges_P64, k_edges_B=k_edges_B64, k_edges_OC=k_edges_OC64)
        res1 = list(ex.map(_comp_worker, [dict(cfg1, seeds=ch) for ch in _split(args.n_comp, workers)]))
        n_tot64 = res1[0][0].shape[1]
        d_gb3 = np.empty((args.n_comp, n_tot64)); d_clip = np.empty((args.n_comp, n_tot64))
        d_poiss = np.empty((args.n_comp, n_tot64)); d_2clip = np.empty((args.n_comp, n_tot64))
        d_2poiss = np.empty((args.n_comp, n_tot64))
        fneg_g = np.empty(args.n_comp); fneg_2 = np.empty(args.n_comp)
        mpos_g = np.empty(args.n_comp); mpos_2 = np.empty(args.n_comp)
        for ci, r in enumerate(res1):
            d_gb3[ci::workers], d_clip[ci::workers], d_poiss[ci::workers] = r[0], r[1], r[2]
            d_2clip[ci::workers], d_2poiss[ci::workers] = r[3], r[4]
            fneg_g[ci::workers], fneg_2[ci::workers], mpos_g[ci::workers], mpos_2[ci::workers] = r[5], r[6], r[7], r[8]
        print(f"[1/3] Clipping vs Poisson separation ({args.n_comp} FastPM 96^3 boxes, 16 draws) in {time.time()-t0:.1f}s | "
              f"frac_neg gb3={fneg_g.mean():.4f} (mean_pos={mpos_g.mean():.5f}), 2lpt={fneg_2.mean():.4f}")

        comp_out = {
            "n_mock": args.n_comp, "n_poiss": 16,
            "frac_neg_gb3": float(fneg_g.mean()), "mean_pos_gb3": float(mpos_g.mean()),
            "frac_neg_2lpt": float(fneg_2.mean()), "mean_pos_2lpt": float(mpos_2.mean()),
            "shapes": {},
        }
        for sh in ["local", "equilateral"]:
            arr = np.load(os.path.join(args.out_dir, f"pb_arrays_{sh}.npz"))
            derivs = arr["derivs"]; C_emp = arr["C_emp"]; mu = arr["mu_model"]
            k_P_c = arr["k_P_c"]; k_B_c = arr["k_B_c"]; tris = arr["tris"]
            nP = len(k_P_c); n_cov = arr["V_cov"].shape[0]
            t0_v, t1_v = build_bstoch_templates(mu, 3e-4, k_P_c, k_B_c, tris, n_tot64)
            D8 = np.vstack([derivs, t0_v[None, :], t1_v[None, :]])
            pr8 = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12, 1e12, 1e12])
            sh_rec = {}
            for k in [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18]:
                idx = np.array([b for b in range(nP) if k_P_c[b] <= k + 1e-6]
                               + [nP + ti for ti, (i, j, l) in enumerate(tris) if k_B_c[l] <= k + 1e-6])
                hf = (n_cov - 1.0) / (n_cov - len(idx) - 2.0)
                row = {}
                for nm, da in [
                    ("gb3", d_gb3),
                    ("gb3_clip", d_clip),
                    ("gb3_poiss", d_poiss),
                    ("poiss_only", d_poiss - d_clip),
                    ("2lpt_clip", d_2clip),
                    ("2lpt_poiss_only", d_2poiss - d_2clip),
                ]:
                    sm, _, bm, bse = eval_8p(D8, C_emp * hf, C_emp * hf, pr8, idx, da)
                    row[nm] = {"sig": sm, "bs": bm / sm, "bs_se": bse / sm}
                sh_rec[f"{k:.2f}"] = row
            comp_out["shapes"][sh] = sh_rec
            print(f"  Component breakdown [{sh}] k=0.14 / k=0.18 (8p flat):")
            for kk in ["0.14", "0.18"]:
                rw = sh_rec[kk]
                print(f"    k={kk}: gb3={rw['gb3']['bs']:+.3f} | clip={rw['gb3_clip']['bs']:+.3f} | "
                      f"poiss={rw['gb3_poiss']['bs']:+.3f} | poiss_only={rw['poiss_only']['bs']:+.3f}±{rw['poiss_only']['bs_se']:.3f} | "
                      f"2lpt_clip={rw['2lpt_clip']['bs']:+.3f}")
        out["clipping_vs_poisson"] = comp_out

        # ---- PART 2: Matched Poisson-sampled 2LPT covariance (n_cov=1000) ----
        t0 = time.time()
        cfg2 = dict(N_g=64, L=1000.0, z=0.5, k_ic=0.195, nbar=3e-4,
                    k_edges_P=k_edges_P64, k_edges_B=k_edges_B64, k_edges_OC=k_edges_OC64)
        res2 = list(ex.map(_poiss_cov_worker, [dict(cfg2, seeds=ch) for ch in _split(args.n_pcov, workers)]))
        V_pcov = np.empty((args.n_pcov, n_tot64), dtype=np.float64)
        for ci, a in enumerate(res2):
            V_pcov[ci::workers] = a
        C_poiss = np.cov(V_pcov, rowvar=False)
        print(f"[2/3] Poisson-sampled 2LPT covariance ({args.n_pcov} boxes) in {time.time()-t0:.1f}s")

        pcov_out = {"n_cov": args.n_pcov, "shapes": {}}
        kP_grid64 = [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18, 0.20]
        kB_grid64 = [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18]
        for sh in ["local", "equilateral"]:
            arr = np.load(os.path.join(args.out_dir, f"pb_arrays_{sh}.npz"))
            derivs = arr["derivs"]; C_gauss_emp = arr["C_emp"]; mu = arr["mu_model"]
            k_P_c = arr["k_P_c"]; k_B_c = arr["k_B_c"]; tris = arr["tris"]
            nP = len(k_P_c)
            t0_v, t1_v = build_bstoch_templates(mu, 3e-4, k_P_c, k_B_c, tris, n_tot64)
            D8 = np.vstack([derivs, t0_v[None, :], t1_v[None, :]])
            pr8 = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12, 1e12, 1e12])
            dp_arr = arr["diff_gb3_poiss"]

            cuts_g, cuts_p = {}, {}
            for kP in kP_grid64:
                for kB in kB_grid64:
                    if kB > kP + 1e-6:
                        continue
                    idx = np.array([b for b in range(nP) if k_P_c[b] <= kP + 1e-6]
                                   + [nP + ti for ti, (i, j, l) in enumerate(tris) if k_B_c[l] <= kB + 1e-6])
                    hf = (args.n_pcov - 1.0) / (args.n_pcov - len(idx) - 2.0)
                    sg, sgg_p, bg, bseg = eval_8p(D8, C_gauss_emp * hf, C_poiss * hf, pr8, idx, dp_arr)
                    sp, _, bp, bsep = eval_8p(D8, C_poiss * hf, C_poiss * hf, pr8, idx, dp_arr)
                    key = f"{kP:.2f}_{kB:.2f}"
                    cuts_g[key] = {"sig_Cg": sg, "sig_G_Cg_Cp": sgg_p, "bs_Cg": bg / sg, "bs_G": bg / sgg_p}
                    cuts_p[key] = {"sig_Cp": sp, "bs_Cp": bp / sp, "bs_Cp_se": bsep / sp}
            veq = [(k, cuts_p[f"{k:.2f}_{k:.2f}"]) for k in kB_grid64 if abs(cuts_p[f"{k:.2f}_{k:.2f}"]["bs_Cp"]) <= 0.25]
            vas = [(key, v) for key, v in cuts_p.items() if abs(v["bs_Cp"]) <= 0.25]
            beq = min(veq, key=lambda x: x[1]["sig_Cp"])
            bas = min(vas, key=lambda x: x[1]["sig_Cp"])
            pcov_out["shapes"][sh] = {
                "best_Cp_uncon": {
                    "matched": f"{beq[0]:.2f}", "matched_sig": beq[1]["sig_Cp"], "matched_bs": beq[1]["bs_Cp"],
                    "asym": bas[0], "asym_sig": bas[1]["sig_Cp"], "asym_bs": bas[1]["bs_Cp"],
                    "ratio": beq[1]["sig_Cp"] / bas[1]["sig_Cp"],
                },
                "diag_comparison": {
                    f"{k:.2f}": {**cuts_g[f"{k:.2f}_{k:.2f}"], **cuts_p[f"{k:.2f}_{k:.2f}"]}
                    for k in kB_grid64
                },
            }
            print(f"  Poisson cov [{sh}] best (|b/s|<=0.25): eq={beq[0]:.2f}({beq[1]['sig_Cp']:.1f},{beq[1]['bs_Cp']:+.3f}) | "
                  f"as={bas[0]}({bas[1]['sig_Cp']:.1f},{bas[1]['bs_Cp']:+.3f}) | ratio={beq[1]['sig_Cp']/bas[1]['sig_Cp']:.4f} | "
                  f"k=0.18 sig(Cg)={cuts_g['0.18_0.18']['sig_Cg']:.1f} vs sig(Cp)={cuts_p['0.18_0.18']['sig_Cp']:.1f} vs Godambe={cuts_g['0.18_0.18']['sig_G_Cg_Cp']:.1f}")
        out["poisson_covariance_check"] = pcov_out

        # ---- PART 3: Extended-k suite (N_g=96^3, N_pm=96^3, k_ic=0.285, k_P<=0.28, k_B<=0.24) ----
        t0 = time.time()
        k_edges_P96 = np.array([0.005, 0.015, 0.030, 0.050, 0.070, 0.090, 0.110, 0.130,
                                0.150, 0.170, 0.190, 0.210, 0.230, 0.250, 0.270, 0.285])
        k_edges_B96 = np.array([0.005, 0.030, 0.060, 0.090, 0.120, 0.150, 0.180, 0.210, 0.240])
        k_edges_OC96 = np.array([0.005, 0.070, 0.140])
        pk96, b96, _ = _setup_grids(96, 1000.0, k_edges_P96, k_edges_B96, k_edges_OC96)
        nP96 = len(pk96["k_centers"]); nB96 = len(b96["tris"])
        n_tot96 = nP96 + nB96 + 2 * len(pk96["oc_centers"])
        cfg3 = dict(N_g=96, N_pm=96, L=1000.0, z=0.5, k_ic=0.285, nbar=3e-4, n_poiss=args.ext_npoiss,
                    b_fid=(1.0, 0.5, -0.3, 0.0), b_cub=(0.8, -0.5),
                    k_edges_P=k_edges_P96, k_edges_B=k_edges_B96, k_edges_OC=k_edges_OC96)

        der3 = list(ex.map(_ext_der_worker, [dict(cfg3, seeds=ch) for ch in _split(args.ext_nder, workers)]))
        D_loc96 = sum(r[0] for r in der3) / args.ext_nder
        D_eq96 = sum(r[1] for r in der3) / args.ext_nder
        print(f"[3a/3] Extended-k derivatives ({args.ext_nder} seeds, N=96^3) in {time.time()-t0:.1f}s")

        t1 = time.time()
        cov3 = list(ex.map(_ext_cov_worker, [dict(cfg3, seeds=ch) for ch in _split(args.ext_ncov, workers)]))
        V_cov96 = np.empty((args.ext_ncov, n_tot96))
        for ci, a in enumerate(cov3):
            V_cov96[ci::workers] = a
        mu96 = np.mean(V_cov96, axis=0)
        C96 = np.cov(V_cov96, rowvar=False)
        print(f"[3b/3] Extended-k covariance ({args.ext_ncov} 2LPT 96^3 boxes) in {time.time()-t1:.1f}s")

        t2 = time.time()
        mk3 = list(ex.map(_ext_mock_worker, [dict(cfg3, seeds=ch) for ch in _split(args.ext_nmock, workers)]))
        dg96 = np.empty((args.ext_nmock, n_tot96)); db96 = np.empty((args.ext_nmock, n_tot96))
        dc96 = np.empty((args.ext_nmock, n_tot96)); dp96 = np.empty((args.ext_nmock, n_tot96))
        fneg96 = np.empty(args.ext_nmock)
        for ci, r in enumerate(mk3):
            dg96[ci::workers], db96[ci::workers], dc96[ci::workers], dp96[ci::workers], fneg96[ci::workers] = r
        print(f"[3c/3] Extended-k FastPM mocks ({args.ext_nmock} 96^3 boxes, {args.ext_npoiss} draws) in {time.time()-t2:.1f}s | frac_neg={fneg96.mean():.4f}")

    kP_c96 = pk96["k_centers"]; kB_c96 = b96["k_centers"]; tris96 = b96["tris"]
    t0_96, t1_96 = build_bstoch_templates(mu96, 3e-4, kP_c96, kB_c96, tris96, n_tot96)
    kP_grid96 = [0.09, 0.12, 0.15, 0.18, 0.21, 0.24, 0.27, 0.285]
    kB_grid96 = [0.09, 0.12, 0.15, 0.18, 0.21, 0.24]
    pr8 = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12, 1e12, 1e12])
    pr6 = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12])

    ext_out = {
        "N_g": 96, "N_pm": 96, "k_ic": 0.285, "n_der": args.ext_nder, "n_cov": args.ext_ncov,
        "n_mock": args.ext_nmock, "n_poiss": args.ext_npoiss, "frac_neg_gb3": float(fneg96.mean()),
        "k_P_c": kP_c96.tolist(), "k_B_c": kB_c96.tolist(), "n_tris": len(tris96),
        "kP_grid": kP_grid96, "kB_grid": kB_grid96, "shapes": {},
    }
    diffs96 = {"grav": dg96, "gb3": db96, "gb3_clip": dc96, "gb3_poiss": dp96}
    for sh, D6 in [("local", D_loc96), ("equilateral", D_eq96)]:
        D8 = np.vstack([D6, t0_96[None, :], t1_96[None, :]])
        sh_res = {"P_only": {}, "PB_8p_flat": {}, "PB_6p_nobstoch": {}, "best_8p_flat": {}}
        for mt, da in diffs96.items():
            sh_res["P_only"][mt] = {}
            sh_res["PB_8p_flat"][mt] = {}
            sh_res["PB_6p_nobstoch"][mt] = {}
            for kP in kP_grid96:
                idx_p = np.array([b for b in range(nP96) if kP_c96[b] <= kP + 1e-6])
                hfp = (args.ext_ncov - 1.0) / (args.ext_ncov - len(idx_p) - 2.0)
                sp, _, bp, bsep = eval_8p(D6, C96 * hfp, C96 * hfp, pr6, idx_p, da)
                sh_res["P_only"][mt][f"{kP:.3f}"] = {"sig": sp, "bs": bp / sp, "bs_se": bsep / sp}
                for kB in kB_grid96:
                    if kB > kP + 1e-6:
                        continue
                    idx = np.array(list(idx_p) + [nP96 + ti for ti, (i, j, l) in enumerate(tris96) if kB_c96[l] <= kB + 1e-6])
                    hf = (args.ext_ncov - 1.0) / (args.ext_ncov - len(idx) - 2.0)
                    s8, _, b8, bse8 = eval_8p(D8, C96 * hf, C96 * hf, pr8, idx, da)
                    s6, _, b6, bse6 = eval_8p(D6, C96 * hf, C96 * hf, pr6, idx, da)
                    key = f"{kP:.3f}_{kB:.3f}"
                    sh_res["PB_8p_flat"][mt][key] = {"sig": s8, "bs": b8 / s8, "bs_se": bse8 / s8, "n_bins": int(len(idx))}
                    sh_res["PB_6p_nobstoch"][mt][key] = {"sig": s6, "bs": b6 / s6, "bs_se": bse6 / s6}
            # Best cuts (unconstrained AND monotone-prefix) at tau = 0.25
            pb = sh_res["PB_8p_flat"][mt]
            veq = [(k, pb[f"{k:.3f}_{k:.3f}"]) for k in kB_grid96 if abs(pb[f"{k:.3f}_{k:.3f}"]["bs"]) <= 0.25]
            vas = [(key, v) for key, v in pb.items() if abs(v["bs"]) <= 0.25]
            beq = min(veq, key=lambda x: x[1]["sig"]) if veq else None
            bas = min(vas, key=lambda x: x[1]["sig"]) if vas else None
            meq = None
            mcands = []
            for k in kB_grid96:
                kk = f"{k:.3f}_{k:.3f}"
                if abs(pb[kk]["bs"]) <= 0.25:
                    meq = (k, pb[kk])
                    mcands.append((kk, pb[kk]))
                else:
                    break
            for kP in kP_grid96:
                for kB in kB_grid96:
                    if kB > kP + 1e-6:
                        break
                    kk = f"{kP:.3f}_{kB:.3f}"
                    v = pb[kk]
                    if abs(v["bs"]) <= 0.25:
                        mcands.append((kk, v))
                    else:
                        break
            mas = min(mcands, key=lambda x: x[1]["sig"]) if mcands else None
            sh_res["best_8p_flat"][mt] = {
                "uncon": {
                    "matched": f"{beq[0]:.3f}" if beq else None, "matched_sig": beq[1]["sig"] if beq else None, "matched_bs": beq[1]["bs"] if beq else None,
                    "asym": bas[0] if bas else None, "asym_sig": bas[1]["sig"] if bas else None, "asym_bs": bas[1]["bs"] if bas else None,
                    "ratio": (beq[1]["sig"] / bas[1]["sig"]) if (beq and bas) else None,
                },
                "mono": {
                    "matched": f"{meq[0]:.3f}" if meq else None, "matched_sig": meq[1]["sig"] if meq else None, "matched_bs": meq[1]["bs"] if meq else None,
                    "asym": mas[0] if mas else None, "asym_sig": mas[1]["sig"] if mas else None, "asym_bs": mas[1]["bs"] if mas else None,
                    "ratio": (meq[1]["sig"] / mas[1]["sig"]) if (meq and mas) else None,
                },
            }
        ext_out["shapes"][sh] = sh_res
        print(f"\n=== Extended-k (N=96^3, kP<=0.285, kB<=0.24) [{sh.upper()}] (8p flat) ===")
        for mt in ["grav", "gb3", "gb3_clip", "gb3_poiss"]:
            bu = sh_res["best_8p_flat"][mt]["uncon"]
            bm = sh_res["best_8p_flat"][mt]["mono"]
            print(f"  {mt:9s}: UNCON eq={bu['matched']}({bu['matched_sig']:.1f},{bu['matched_bs']:+.2f}) vs as={bu['asym']}({bu['asym_sig']:.1f},{bu['asym_bs']:+.2f}) rat={bu['ratio']:.3f}"
                  f" | MONO eq={bm['matched']}({bm['matched_sig']:.1f}) vs as={bm['asym']}({bm['asym_sig']:.1f}) rat={bm['ratio']:.3f}" if (bu["ratio"] and bm["ratio"]) else f"  {mt}: {bu} | {bm}")
            if mt in ("gb3", "gb3_poiss"):
                print("    matched diag:", " | ".join(
                    f"{k:.2f}:{sh_res['PB_8p_flat'][mt][f'{k:.3f}_{k:.3f}']['sig']:.1f}({sh_res['PB_8p_flat'][mt][f'{k:.3f}_{k:.3f}']['bs']:+.2f})"
                    for k in kB_grid96))
                print("    P_only:      ", " | ".join(
                    f"{k:.2f}:{sh_res['P_only'][mt][f'{k:.3f}']['sig']:.1f}({sh_res['P_only'][mt][f'{k:.3f}']['bs']:+.2f})"
                    for k in kP_grid96))
    out["extended_k_n96"] = ext_out
    out["dt_s"] = time.time() - t_all
    out_path = os.path.join(args.out_dir, "bstoch_diagnostics.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['dt_s']:.1f}s")


if __name__ == "__main__":
    main()
