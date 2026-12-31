#!/usr/bin/env python3
"""
Strictly positive Eulerian power-law bias mock test at fiducial high bias
(b1E ~ 2.0, frac_neg ~ 0.13% vs 12.77% in polynomial gb3) for PC-007011.

Constructs a PATCHY/BORG-style non-negative FastPM(96^3) galaxy intensity field
  rho_g(x) proportional to max(1 + delta_m^{PM}(x), 0)^alpha  (alpha = 1.77)
matching the fiducial b1E ~ 2.0 large-scale bias while avoiding the 12.77%
hard-wall max(1 + delta_g, 0) void-rectification clipping of the polynomial
cubic-bias field and introducing an independent all-orders Eulerian bias
prescription (b2, b3, b4, ...).

Evaluates 32 FastPM(96^3) boxes (16 Poisson draws/box) directly against the
exact fiducial 1000-box covariance and 48-seed 2nd-order Lagrangian EFT model
from pb_arrays_{local,equilateral}.npz under:
  - 6-parameter (no B_stoch)
  - 8-parameter flat priors on (f_NL, A_shot0, B_shot)
  - Poisson-centered EFT prior sweep N((1,1), sig_c^2 I)
separating `plaw_gauss` (Gaussian noise), `plaw_poiss` (discrete Poisson),
and `plaw_poiss_only = plaw_poiss - plaw_gauss` (pure Poisson increment).

Outputs `posbias_check.json`.
Usage:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 run_posbias_check.py --workers 2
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
    build_bstoch_templates,
)
from run_ablations import select_cuts


def _split(n, nw):
    all_s = list(range(n))
    return [all_s[i::nw] for i in range(nw) if all_s[i::nw]]


def _pb_worker(cfg):
    seeds = cfg["seeds"]
    N_g, N_pm, L, z, k_ic, nbar, n_poiss, alpha = (
        cfg["N_g"], cfg["N_pm"], cfg["L"], cfg["z"], cfg["k_ic"],
        cfg["nbar"], cfg["n_poiss"], cfg["alpha"]
    )
    b1L, b2L, bK2L, b_nab = cfg["b_fid"]
    Peps = 1.0 / nbar; dV = (L / N_g)**3
    cosmo = Cosmology()
    pk_s, b_s, deconv_g = _setup_grids(N_g, L, cfg["k_edges_P"], cfg["k_edges_B"], cfg["k_edges_OC"])
    fm = ForwardModel2LPT(N_g, L, cosmo, z=z, shape="local", k_ic=k_ic)
    n_tot = len(pk_s["k_centers"]) + len(b_s["tris"]) + 2 * len(pk_s["oc_centers"])

    def ev(dk):
        p, b, o = measure_summary(dk, N_g, L, pk_s, b_s, oc_k_cut=0.14)
        return np.concatenate([p, b, o])

    m = len(seeds)
    d_gauss = np.empty((m, n_tot))
    d_poiss = np.empty((m, n_tot))
    fneg_m = np.empty(m)
    for i, s in enumerate(seeds):
        xw = np.random.default_rng(70000 + s).standard_normal((N_g, N_g, N_g))
        eps0 = np.fft.rfftn(np.random.default_rng(75000 + s).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g)))
        eps0[0, 0, 0] = 0.0
        ops = fm.forward_operators(xw, 0.0)
        d_ctrl = fm.combine_delta_and_coeffs(ops, 0.0, b1L, b2L, bK2L, b_nab)
        vc0 = ev(d_ctrl + eps0)

        # Pure FastPM dark-matter density (TSC-deconvolved) -> strictly non-negative power-law intensity
        dm_k, _ = build_fastpm_grav_and_gb3_k(
            xw, cosmo, N_pm, N_g, L, z, "local", 0.0, k_ic,
            0.0, 0.0, 0.0, 0.0, 0.0, 0.0, n_steps=10, deconv_g=deconv_g,
        )
        rho_m = 1.0 + np.fft.irfftn(dm_k, s=(N_g, N_g, N_g), axes=(0, 1, 2))
        fneg_m[i] = float(np.mean(rho_m < 0.0))
        rho_pos = np.maximum(rho_m, 0.0) ** alpha
        rho_norm = rho_pos / float(np.mean(rho_pos))
        dg_plaw_k = np.fft.rfftn(rho_norm - 1.0); dg_plaw_k[0, 0, 0] = 0.0

        vg_acc = ev(dg_plaw_k + eps0)
        vc_acc = vc0.copy()
        vp_acc = np.zeros(n_tot)
        lam = rho_norm * (nbar * dV)
        for ip in range(n_poiss):
            c = np.random.default_rng(1500000 + s * 100 + ip).poisson(lam)
            dk = np.fft.rfftn(c / np.mean(c) - 1.0); dk[0, 0, 0] = 0.0
            vp_acc += ev(dk)
            if ip > 0:
                em = np.fft.rfftn(np.random.default_rng(1600000 + s * 100 + ip).normal(0.0, math.sqrt(Peps / dV), (N_g, N_g, N_g)))
                em[0, 0, 0] = 0.0
                vc_acc += ev(d_ctrl + em)
                vg_acc += ev(dg_plaw_k + em)
        d_gauss[i] = (vg_acc - vc_acc) / float(n_poiss)
        d_poiss[i] = (vp_acc - vc_acc) / float(n_poiss)
    return d_gauss, d_poiss, fneg_m


def eval_suite(D_u, pr_u, C_emp, n_cov, diff_mat, cuts_meta, kP_grid, kB_grid):
    n_mock = diff_mat.shape[0]
    pinv = np.diag([0.0 if (not np.isfinite(s) or s > 1e11) else 1.0 / (s**2) for s in pr_u])
    sigs = np.empty(len(cuts_meta))
    B_mat = np.empty((len(cuts_meta), n_mock))
    for ci, (_, _, idx) in enumerate(cuts_meta):
        hf = (n_cov - 1.0) / (n_cov - len(idx) - 2.0)
        Cs = (C_emp * hf)[np.ix_(idx, idx)]
        sd = np.sqrt(np.maximum(np.diag(Cs), 1e-300))
        Ri = np.linalg.inv(Cs / np.outer(sd, sd))
        Dw = D_u[:, idx] / sd[None, :]
        Hi = np.linalg.inv(Dw @ Ri @ Dw.T + pinv)
        sigs[ci] = math.sqrt(max(Hi[0, 0], 0.0))
        B_mat[ci] = (Hi @ (Dw @ (Ri @ (diff_mat[:, idx] / sd).T)))[0]
    bs = np.mean(B_mat, axis=1) / sigs
    se = np.std(B_mat, axis=1, ddof=1) / (math.sqrt(n_mock) * sigs)
    cmap = {m[0]: (float(sigs[i]), float(bs[i])) for i, m in enumerate(cuts_meta)}
    sel = select_cuts(cmap, kP_grid, kB_grid, 0.25)
    diag = {m[0].split("_")[0]: {"sig": float(sigs[i]), "bs": float(bs[i]), "bs_se": float(se[i])}
            for i, m in enumerate(cuts_meta) if m[1]}
    return sel, diag


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--n-mock", type=int, default=32)
    ap.add_argument("--n-poiss", type=int, default=16)
    ap.add_argument("--alpha", type=float, default=1.77)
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
    cfg = dict(N_g=64, N_pm=96, L=1000.0, z=0.5, k_ic=0.195, nbar=3e-4, n_poiss=args.n_poiss,
               alpha=args.alpha, b_fid=(1.0, 0.5, -0.3, 0.0),
               k_edges_P=k_edges_P, k_edges_B=k_edges_B, k_edges_OC=k_edges_OC)

    with ProcessPoolExecutor(max_workers=workers, initializer=_worker_init) as ex:
        res_w = list(ex.map(_pb_worker, [dict(cfg, seeds=ch) for ch in _split(args.n_mock, workers)]))
    n_tot = res_w[0][0].shape[1]
    d_gauss = np.empty((args.n_mock, n_tot))
    d_poiss = np.empty((args.n_mock, n_tot))
    fneg_m = np.empty(args.n_mock)
    for ci, (dg, dp, fn) in enumerate(res_w):
        d_gauss[ci::workers] = dg
        d_poiss[ci::workers] = dp
        fneg_m[ci::workers] = fn
    d_poiss_only = d_poiss - d_gauss
    print(f"Generated {args.n_mock} positive power-law (alpha={args.alpha}) FastPM(96^3) mocks in {time.time()-t0:.1f}s | "
          f"frac(rho_m<0)={fneg_m.mean():.5f}")

    out = {
        "alpha": args.alpha, "n_mock": args.n_mock, "n_poiss": args.n_poiss,
        "frac_neg_rho_m": float(fneg_m.mean()),
        "shapes": {},
    }
    for sh in ["local", "equilateral"]:
        arr = np.load(f"pb_arrays_{sh}.npz")
        js = json.load(open(f"pb_results_{sh}.json"))
        D6 = arr["derivs"]; C_emp = arr["C_emp"]; mu = arr["mu_model"]
        kP_c = arr["k_P_c"]; kB_c = arr["k_B_c"]; tris = arr["tris"]
        nP = len(kP_c); n_cov = js["n_cov"]; nbar = js["nbar"]
        kP_grid = js["kP_grid"]; kB_grid = js["kB_grid"]
        t_A0, t_B1 = build_bstoch_templates(mu, nbar, kP_c, kB_c, tris, n_tot, mode="P_det")
        B_poiss_th = t_A0 + t_B1
        D8 = np.vstack([D6, t_A0[None, :], t_B1[None, :]])
        pr6 = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12])
        pr8 = np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12, 1e12, 1e12])
        cuts_meta = []
        for kP in kP_grid:
            for kB in kB_grid:
                if kB <= kP + 1e-6:
                    idx = np.array([b for b in range(nP) if kP_c[b] <= kP + 1e-6]
                                   + [nP + ti for ti, (i, j, l) in enumerate(tris) if kB_c[l] <= kB + 1e-6], dtype=int)
                    if n_cov > len(idx) + 5:
                        cuts_meta.append((f"{kP:.2f}_{kB:.2f}", abs(kP - kB) < 1e-9, idx))

        s6_p, dg6_p = eval_suite(D6, pr6, C_emp, n_cov, d_poiss, cuts_meta, kP_grid, kB_grid)
        s8_g, dg8_g = eval_suite(D8, pr8, C_emp, n_cov, d_gauss, cuts_meta, kP_grid, kB_grid)
        s8_p, dg8_p = eval_suite(D8, pr8, C_emp, n_cov, d_poiss, cuts_meta, kP_grid, kB_grid)
        _, dg8_po = eval_suite(D8, pr8, C_emp, n_cov, d_poiss_only, cuts_meta, kP_grid, kB_grid)

        poiss_ctr = {}
        d_sub = d_poiss - B_poiss_th[None, :]
        for sc in [0.0, 0.1, 0.5, 1.0, 2.0, 5.0, 1e12]:
            lbl = "fixed" if sc == 0.0 else ("flat" if sc > 1e11 else f"{sc:g}")
            Du = D6 if sc == 0.0 else D8
            pru = pr6 if sc == 0.0 else np.array([1e12, 1e12, 3.0, 3.0, 5.0, 1e12, sc, sc])
            ssc, dsc = eval_suite(Du, pru, C_emp, n_cov, d_sub, cuts_meta, kP_grid, kB_grid)
            ssc["k018_bs"] = dsc["0.18"]["bs"]
            poiss_ctr[lbl] = ssc

        out["shapes"][sh] = {
            "plaw_poiss_6p": {"best": s6_p, "diag": dg6_p},
            "plaw_gauss_8p_flat": {"best": s8_g, "diag": dg8_g},
            "plaw_poiss_8p_flat": {"best": s8_p, "diag": dg8_p},
            "plaw_poiss_only_8p_flat": {"diag": dg8_po},
            "poisson_centered_prior_sweep": poiss_ctr,
        }
        print(f"\n=== POSITIVE POWER-LAW (alpha={args.alpha}, b1E~2.0) [{sh.upper()}] ===")
        print(f"  6p no-B_stoch (poiss): U={s6_p['ratio']:.3f} ({s6_p['matched']}/{s6_p['asym']}, b18={dg6_p['0.18']['bs']:+.2f})")
        print(f"  8p FLAT (gauss):       U={s8_g['ratio']:.3f} ({s8_g['matched']}/{s8_g['asym']}) / M={s8_g['mono_ratio']:.3f} | "
              + " ".join(f"{k}:{v['bs']:+.2f}" for k, v in dg8_g.items()))
        print(f"  8p FLAT (poiss):       U={s8_p['ratio']:.3f} ({s8_p['matched']}/{s8_p['asym']}) / M={s8_p['mono_ratio']:.3f} | "
              + " ".join(f"{k}:{v['bs']:+.2f}" for k, v in dg8_p.items()))
        print("  8p FLAT (poiss_only):  " + " ".join(f"{k}:{v['bs']:+.3f}±{v['bs_se']:.3f}" for k, v in dg8_po.items()))
        print("  Poiss-ctr N(1, sig_c): " + " | ".join(f"{l}:U={r['ratio']:.3f}/M={r['mono_ratio']:.3f}(b18={r['k018_bs']:+.2f})" for l, r in poiss_ctr.items()))

    out["dt_s"] = time.time() - t0
    out_path = os.path.join(args.out_dir, "posbias_check.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path} in {out['dt_s']:.1f}s")


if __name__ == "__main__":
    main()
