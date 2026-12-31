#!/usr/bin/env python3
"""
Nearly clip-free ELG-like (b1E = 1.3) Poisson-sampled FastPM(96^3) control check
for PC-007011:
  b1L = 0.3 (b1E = 1.3), b2L = 0.2, bK2L = -0.15, b_nab = 0.0,
  unmodeled cubic bias b3L = 0.4, b_dK2L = -0.25,
  L = 1000 Mpc/h, z = 0.5, nbar = 3e-4 (h/Mpc)^3, N_g = 64^3, N_pm = 96^3.

Reduces the void-rectification fraction frac(1 + delta_g < 0) from 12.8% (fiducial
b1E = 2.0) to ~1.0% (mean(max(1+dg,0)) ~ 1.0015), directly testing whether the
intermediate-scale equilateral bias bump (k = 0.10-0.16) and tight-prior gain
disappear when void-clipping is eliminated.

Outputs `lowclip_check.json`.
Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
    python3 run_lowclip_check.py --workers 2
"""
import argparse
import json
import math
import os
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

from sim_fastpm import Cosmology
from field_model import ForwardModel2LPT
from run_pb_analysis import (
    _worker_init, _setup_grids, measure_summary, build_fastpm_grav_and_gb3_k,
    build_bstoch_templates, analyze_prior_suite,
)


def _split(n, nw):
    all_s = list(range(n))
    return [all_s[i::nw] for i in range(nw) if all_s[i::nw]]


def _lc_der_worker(cfg):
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
        x = np.random.default_rng(910000 + s).standard_normal((N_g, N_g, N_g))
        ek = np.fft.rfftn(np.random.default_rng(920000 + s).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g))); ek[0, 0, 0] = 0.0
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


def _lc_cov_worker(cfg):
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
        x = np.random.default_rng(930000 + s).standard_normal((N_g, N_g, N_g))
        ek = np.fft.rfftn(np.random.default_rng(940000 + s).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g))); ek[0, 0, 0] = 0.0
        ops = fm.forward_operators(x, 0.0)
        d = fm.combine_delta_and_coeffs(ops, 0.0, b1L, b2L, bK2L, b_nab) + ek
        p, b, o = measure_summary(d, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        out[i] = np.concatenate([p, b, o])
    return out


def _lc_mock_worker(cfg):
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
    v_null = np.empty((m, n_tot))
    d_grav = np.empty((m, n_tot))
    d_gb3 = np.empty((m, n_tot))
    d_poiss = np.empty((m, n_tot))
    fneg = np.empty(m); mpos = np.empty(m)
    for i, s in enumerate(seeds):
        xw = np.random.default_rng(950000 + s).standard_normal((N_g, N_g, N_g))
        eps0 = np.fft.rfftn(np.random.default_rng(960000 + s).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g))); eps0[0, 0, 0] = 0.0
        ops = fm.forward_operators(xw, 0.0)
        d_ctrl = fm.combine_delta_and_coeffs(ops, 0.0, b1L, b2L, bK2L, b_nab)
        vc0 = ev(d_ctrl + eps0)

        x0 = np.random.default_rng(970000 + s).standard_normal((N_g, N_g, N_g))
        e0 = np.fft.rfftn(np.random.default_rng(980000 + s).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g))); e0[0, 0, 0] = 0.0
        v_null[i] = ev(fm.combine_delta_and_coeffs(fm.forward_operators(x0, 0.0), 0.0, b1L, b2L, bK2L, b_nab) + e0)

        dg_c, db_c = build_fastpm_grav_and_gb3_k(
            xw, cosmo, N_pm, N_g, L, z, "local", 0.0, k_ic,
            b1L, b2L, bK2L, b_nab, b3L, b_dK2L, n_steps=10, deconv_g=deconv_g,
        )
        d_grav[i] = ev(dg_c + eps0) - vc0
        d_gb3[i] = ev(db_c + eps0) - vc0
        dg_x = np.fft.irfftn(db_c, s=(N_g, N_g, N_g), axes=(0, 1, 2))
        fneg[i] = float(np.mean(dg_x < -1.0))
        pos = np.maximum(1.0 + dg_x, 0.0); mpos[i] = float(np.mean(pos))
        lam = pos * (nbar * dV)
        vp = np.zeros(n_tot); vc_acc = vc0.copy()
        for ip in range(n_poiss):
            c = np.random.default_rng(990000 + s * 100 + ip).poisson(lam)
            dk = np.fft.rfftn(c / np.mean(c) - 1.0); dk[0, 0, 0] = 0.0
            vp += ev(dk)
            if ip > 0:
                em = np.fft.rfftn(np.random.default_rng(1090000 + s * 100 + ip).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g))); em[0, 0, 0] = 0.0
                vc_acc += ev(d_ctrl + em)
        d_poiss[i] = (vp - vc_acc) / float(n_poiss)
    return v_null, d_grav, d_gb3, d_poiss, fneg, mpos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--n-der", type=int, default=24)
    ap.add_argument("--n-cov", type=int, default=600)
    ap.add_argument("--n-mock", type=int, default=48)
    ap.add_argument("--n-poiss", type=int, default=16)
    ap.add_argument("--out-dir", type=str, default=".")
    args = ap.parse_args()
    workers = max(1, min(args.workers, 2))
    t0 = time.time()

    k_edges_P = np.array([0.005, 0.012, 0.020, 0.030, 0.042, 0.056, 0.072,
                          0.090, 0.105, 0.120, 0.135, 0.150, 0.165, 0.180,
                          0.195, 0.210, 0.225])
    k_edges_B = np.array([0.005, 0.020, 0.040, 0.060, 0.080, 0.100, 0.120,
                          0.140, 0.160, 0.180])
    k_edges_OC = np.array([0.005, 0.025, 0.050, 0.075, 0.100, 0.120, 0.140])
    pk_s, b_s, _ = _setup_grids(64, 1000.0, k_edges_P, k_edges_B, k_edges_OC)
    nP = len(pk_s["k_centers"]); nB = len(b_s["tris"]); nOC = 2 * len(pk_s["oc_centers"])
    n_tot = nP + nB + nOC
    cfg = dict(N_g=64, N_pm=96, L=1000.0, z=0.5, k_ic=0.195, nbar=3e-4, n_poiss=args.n_poiss,
               b_fid=(0.3, 0.2, -0.15, 0.0), b_cub=(0.4, -0.25),
               k_edges_P=k_edges_P, k_edges_B=k_edges_B, k_edges_OC=k_edges_OC)

    with ProcessPoolExecutor(max_workers=workers, initializer=_worker_init) as ex:
        der = list(ex.map(_lc_der_worker, [dict(cfg, seeds=ch) for ch in _split(args.n_der, workers)]))
        D_loc = sum(r[0] for r in der) / args.n_der
        D_eq = sum(r[1] for r in der) / args.n_der
        print(f"  [1/3] Low-clip derivatives ({args.n_der} seeds) in {time.time()-t0:.1f}s")

        t1 = time.time()
        cov = list(ex.map(_lc_cov_worker, [dict(cfg, seeds=ch) for ch in _split(args.n_cov, workers)]))
        V_cov = np.empty((args.n_cov, n_tot))
        for ci, a in enumerate(cov):
            V_cov[ci::workers] = a
        mu = np.mean(V_cov, axis=0)
        C_emp = np.cov(V_cov, rowvar=False)
        C_gauss = np.diag(np.diag(C_emp))
        print(f"  [2/3] Low-clip covariance ({args.n_cov} boxes) in {time.time()-t1:.1f}s")

        t2 = time.time()
        mk = list(ex.map(_lc_mock_worker, [dict(cfg, seeds=ch) for ch in _split(args.n_mock, workers)]))
        vn = np.empty((args.n_mock, n_tot)); dg = np.empty((args.n_mock, n_tot))
        db = np.empty((args.n_mock, n_tot)); dp = np.empty((args.n_mock, n_tot))
        fneg = np.empty(args.n_mock); mpos = np.empty(args.n_mock)
        for ci, r in enumerate(mk):
            vn[ci::workers], dg[ci::workers], db[ci::workers], dp[ci::workers], fneg[ci::workers], mpos[ci::workers] = r
        print(f"  [3/3] Low-clip FastPM mocks ({args.n_mock} boxes, {args.n_poiss} draws) in {time.time()-t2:.1f}s | "
              f"frac_neg={fneg.mean():.5f}, mean_pos={mpos.mean():.6f}")

    diffs = dict(null=vn - mu[None, :], grav=dg, gb3=db, gb3_poiss=dp)
    kP_c, kB_c, kOC_c, tris = pk_s["k_centers"], b_s["k_centers"], pk_s["oc_centers"], b_s["tris"]
    kP_grid = [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18, 0.20]
    kB_grid = [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18]
    t_A0, t_B1 = build_bstoch_templates(mu, 3e-4, kP_c, kB_c, tris, n_tot, mode="P_det")
    B_poiss_th = t_A0 + t_B1

    out = {
        "b_true": dict(b1L=0.3, b1E=1.3, b2L=0.2, bK2L=-0.15, b_nab=0.0, b3L=0.4, b_dK2L=-0.25),
        "n_der": args.n_der, "n_cov": args.n_cov, "n_mock": args.n_mock, "n_poiss": args.n_poiss,
        "frac_neg_gb3": float(fneg.mean()), "mean_pos_gb3": float(mpos.mean()),
        "shapes": {}, "dt_s": time.time() - t0,
    }
    for sh, D6 in [("local", D_loc), ("equilateral", D_eq)]:
        D8 = np.vstack([D6, t_A0[None, :], t_B1[None, :]])
        pr8 = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12, 1e12, 1e12])
        pr6 = pr8[:6].copy()
        res8 = analyze_prior_suite(sh, D8, C_emp, C_gauss, diffs, pr8, kP_c, kB_c, kOC_c, tris, args.n_cov, args.n_mock, kP_grid, kB_grid, 0.14, n_boot=2000)
        res6 = analyze_prior_suite(sh, D6, C_emp, C_gauss, diffs, pr6, kP_c, kB_c, kOC_c, tris, args.n_cov, args.n_mock, kP_grid, kB_grid, 0.14, n_boot=2000)

        # Poisson-centered EFT prior sweep N(1, sig_c^2) on gb3_poiss
        diffs_sub = dict(diffs, gb3_poiss=diffs["gb3_poiss"] - B_poiss_th[None, :])
        poiss_ctr = {}
        for sc in [0.0, 0.1, 0.5, 1.0, 2.0, 5.0, 1e12]:
            lbl = "fixed" if sc == 0.0 else ("flat" if sc > 1e11 else f"{sc:g}")
            Du = D6 if sc == 0.0 else D8
            pru = pr6 if sc == 0.0 else np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12, sc, sc])
            r_sc = analyze_prior_suite(sh, Du, C_emp, C_gauss, diffs_sub, pru, kP_c, kB_c, kOC_c, tris, args.n_cov, args.n_mock, kP_grid, kB_grid, 0.14, thresholds=(0.25,), n_boot=500)
            poiss_ctr[lbl] = r_sc["best_cuts"]["gb3_poiss_0.25"]

        diag_8p = {f"{k:.2f}": {mt: {
            "sig": res8["PB_full"][mt][f"{k:.2f}_{k:.2f}"]["sig_model"],
            "bs": res8["PB_full"][mt][f"{k:.2f}_{k:.2f}"]["bias_over_sig_model"],
            "bs_se": res8["PB_full"][mt][f"{k:.2f}_{k:.2f}"]["bias_over_sig_se"],
        } for mt in ["gb3", "gb3_poiss"]} for k in kB_grid}

        out["shapes"][sh] = {
            "best_8p_flat": res8["best_cuts"],
            "boot_8p_flat_poiss_025": res8["bootstrap"]["gb3_poiss"]["0.25"],
            "best_6p_nobstoch": res6["best_cuts"],
            "diag_8p_flat": diag_8p,
            "poisson_centered_prior_sweep": poiss_ctr,
        }
        b8 = res8["best_cuts"]["gb3_poiss_0.25"]
        b6 = res6["best_cuts"]["gb3_poiss_0.25"]
        print(f"\n=== LOW-CLIP ELG-like (b1E=1.3, frac_neg={fneg.mean():.4f}) [{sh.upper()}] ===")
        print(f"  6p no-B_stoch: eq={b6['matched']}({b6['matched_sig']:.1f}) vs as={b6['asym']}({b6['asym_sig']:.1f}) rat={b6['ratio']:.3f}")
        print(f"  8p FLAT: UNCON eq={b8['matched']}({b8['matched_sig']:.1f}) vs as={b8['asym']}({b8['asym_sig']:.1f}) rat={b8['ratio']:.3f} | "
              f"MONO eq={b8['mono_matched']}({b8['mono_matched_sig']:.1f}) vs as={b8['mono_asym']}({b8['mono_asym_sig']:.1f}) rat={b8['mono_ratio']:.3f}")
        print("  8p diag gb3_poiss:", " | ".join(f"{k}:{v['gb3_poiss']['sig']:.1f}({v['gb3_poiss']['bs']:+.3f}±{v['gb3_poiss']['bs_se']:.3f})" for k, v in diag_8p.items()))
        print("  Poiss-ctr N(1, sig_c^2):", " | ".join(f"{lbl}:UN={r['ratio']:.3f}/MO={r['mono_ratio']:.3f}" for lbl, r in poiss_ctr.items()))

    with open(os.path.join(args.out_dir, "lowclip_check.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved lowclip_check.json in {out['dt_s']:.1f}s")


if __name__ == "__main__":
    main()
