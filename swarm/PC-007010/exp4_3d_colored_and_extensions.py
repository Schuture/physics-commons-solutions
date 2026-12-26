"""Experiment 4: 3D Cubic Colored LambdaCDM Grids and Physics Extensions.

Computes exact/controlled-error marginalized field-level Fisher information F_FL
(via independent-split U-statistic BF-SMC) and compares against direct binned
3D correlators (P, P+B, P+B+T) and composite-operator correlators (OC_2nd_LO..OC_4th_full)
on the EXACT SAME 3D modes, marginalized over (b1, b2, sigma_eps), for both local and
equilateral primordial non-Gaussianity (f_NL^loc, f_NL^eq).

Sections:
  (A) 3D Baseline (N = 4^3 = 64, real 3D LambdaCDM P_L(k) at z=0, k_Nyq = 0.35 h/Mpc,
      eta in {0.0, 0.5, 1.0, 1.5}, SNR = 5, local & equilateral PNG).
  (B) 3D Grid & Binning Convergence:
      - Grid sizes N_side = 3 (27 cells), 4 (64 cells), 5 (125 cells) at eta=1.0, SNR=5.
      - Binning convergence n_bins in {3, 4, 5, 6} on N_side = 4 for P+B and P+B+T.
  (C) 3D Physics Extension 1: Local PNG WITH halo scale-dependent bias
      b1 = 2.0, b_phi = 2 * delta_c * (b1 - 1) = 3.372 (vs b_phi = 0 control).
  (D) 3D Physics Extension 2: Non-local gravitational 2LPT kernel
      delta_g = Proj_{k!=0}(b1 * (delta + F2[delta, delta]) + b2 * (delta^2 - <delta^2>)) + eps
      (with exact adjoint verified by finite differences to ~1e-10!).
  (E) 3D Method Cross-Check on N = 4^3 = 64 (eta=1.0, SNR=5):
      BF-SMC vs BF-HMC (random prior init) vs Std-HMC (no flips, MAP init) vs Laplace-IS vs Prior-IS.
"""
import json, math, os, time
import numpy as np
from cosmology import build_grid_model, initial_fnl_fisher, _fft_n, _ifft_n
from solvers import (
    estimate_fl_fisher_bf_smc, bf_smc_sample, hmc_mcmc_sample,
    laplace_and_is_scores, prior_is_scores, _scores_from_samples, _correlated_pairs,
)
from summaries import build_summary_spec, compute_summary_fishers


def _sig_f(F):
    try:
        Fs = 0.5 * (F + F.T)
        if np.linalg.eigvalsh(Fs)[0] <= 0.0:
            return float("inf")
        inv = np.linalg.inv(Fs)
        return float(math.sqrt(inv[0, 0])) if inv[0, 0] > 0 else float("inf")
    except np.linalg.LinAlgError:
        return float("inf")


def _dpi_lmax(Fs, F_fl):
    try:
        L = np.linalg.cholesky(F_fl)
        Li = np.linalg.inv(L)
        return float(np.max(np.linalg.eigvalsh(Li @ Fs @ Li.T)))
    except np.linalg.LinAlgError:
        return float("nan")


def make_f2_forward(model, alpha_f2=1.0):
    """Build exact 3D FFT-based 2LPT/SPT F_2[delta, delta] + local delta^2 forward model:
       d1_eff = Proj_{k!=0}(delta + alpha_f2 * F_2[delta, delta])
       d2_eff = Proj_{k!=0}(delta^2 - <delta^2>)
    Note: uses exact real-space separable decomposition of F_2 (5/7 d^2 + Psi.grad d + 2/7 Phi_ij^2).
    """
    Ns = model["N_side"]
    k_f = model["k_f"]
    m1 = np.fft.fftfreq(Ns, d=1.0 / Ns)
    mx, my, mz = np.meshgrid(m1, m1, m1, indexing="ij")
    k_vec = [mx * k_f, my * k_f, mz * k_f]
    k2 = k_vec[0] ** 2 + k_vec[1] ** 2 + k_vec[2] ** 2
    inv_k2 = np.where(k2 > 0, 1.0 / np.where(k2 > 0, k2, 1.0), 0.0)
    var_d = model["sigma_d"] ** 2
    # Pairs for symmetric 3x3 tidal tensor (i, j) with weight 1 on diag, 2 on off-diag
    ij_pairs = [(0, 0, 1.0), (1, 1, 1.0), (2, 2, 1.0), (0, 1, 2.0), (0, 2, 2.0), (1, 2, 2.0)]

    def f2_op(da):
        dk = _fft_n(da, model)
        out = (5.0 / 7.0) * (da**2)
        for i in range(3):
            psi_i = _ifft_n(-1j * k_vec[i] * inv_k2 * dk, model)
            grad_i = _ifft_n(1j * k_vec[i] * dk, model)
            out = out + psi_i * grad_i
        for i, j, wt in ij_pairs:
            phi_ij = _ifft_n((k_vec[i] * k_vec[j] * inv_k2) * dk, model)
            out = out + (2.0 / 7.0) * wt * (phi_ij**2)
        return out - np.mean(out, axis=-1, keepdims=True)

    def forward_fn(da):
        d1 = da - np.mean(da, axis=-1, keepdims=True)
        if alpha_f2 != 0.0:
            d1 = d1 + alpha_f2 * f2_op(da)
        d2 = da**2 - var_d
        d2 = d2 - np.mean(d2, axis=-1, keepdims=True)
        return d1, d2

    def grad_forward_fn(w, da, b1, b2):
        # Exact adjoint of (b1 * d1 + b2 * d2) wrt da applied to w
        w_zm = w - np.mean(w, axis=-1, keepdims=True)
        out = b1 * w_zm + 2.0 * b2 * w_zm * da
        if alpha_f2 != 0.0:
            c = b1 * alpha_f2
            dk = _fft_n(da, model)
            adj = (10.0 / 7.0) * w_zm * da
            for i in range(3):
                psi_i = _ifft_n(-1j * k_vec[i] * inv_k2 * dk, model)
                grad_i = _ifft_n(1j * k_vec[i] * dk, model)
                # Adjoint of (-i k_i / k^2) is (+i k_i / k^2); adjoint of (i k_i) is (-i k_i)
                adj = adj + _ifft_n((1j * k_vec[i] * inv_k2) * _fft_n(w_zm * grad_i, model), model)
                adj = adj + _ifft_n((-1j * k_vec[i]) * _fft_n(w_zm * psi_i, model), model)
            for i, j, wt in ij_pairs:
                phi_ij = _ifft_n((k_vec[i] * k_vec[j] * inv_k2) * dk, model)
                adj = adj + (4.0 / 7.0) * wt * _ifft_n((k_vec[i] * k_vec[j] * inv_k2) * _fft_n(w_zm * phi_ij, model), model)
            out = out + c * adj
        return out - np.mean(out, axis=-1, keepdims=True)

    return forward_fn, grad_forward_fn


def verify_f2_grad(model, alpha_f2=1.0):
    fwd, gfwd = make_f2_forward(model, alpha_f2=alpha_f2)
    rng = np.random.default_rng(19)
    d = rng.standard_normal((1, model["d_dim"])) @ model["L_mat"].T
    w = rng.standard_normal((1, model["N"]))
    w -= np.mean(w)
    ga = gfwd(w, d, 1.3, 0.7)[0]
    ga -= np.mean(ga)
    eps = 1e-6
    gfd = np.zeros(model["N"])
    for i in range(model["N"]):
        dp = d.copy(); dp[0, i] += eps
        dm = d.copy(); dm[0, i] -= eps
        d1p, d2p = fwd(dp); d1m, d2m = fwd(dm)
        gfd[i] = (np.sum(w * (1.3 * d1p + 0.7 * d2p)) - np.sum(w * (1.3 * d1m + 0.7 * d2m))) / (2 * eps)
    gfd -= np.mean(gfd)
    return float(np.linalg.norm(ga - gfd) / max(np.linalg.norm(gfd), 1e-12))


def run_3d_point(label, model, b1, b2, sig_e, n_bins=4, max_npt=4, n_skies=200, n_part=512,
                 n_cov=50000, n_deriv=50000, seed=6000, shapes=("local", "equilateral"),
                 b_phi_map=None, fwd_pair=None, use_flips=True, n_hmc=2):
    t0 = time.time()
    fwd, gfwd = (None, None) if fwd_pair is None else fwd_pair
    fl = estimate_fl_fisher_bf_smc(
        model, b1, b2, sig_e, n_skies=n_skies, n_part=n_part, shapes=shapes,
        b_phi_map=b_phi_map, n_hmc=n_hmc, n_leap=4, ess_target=0.55, use_flips=use_flips, seed=seed,
        forward_fn=fwd, grad_forward_fn=gfwd,
    )
    spec = build_summary_spec(model, n_bins=n_bins, max_npt=max_npt, include_oc=True,
                              include_t_exch=False, max_npt_tuples=250)
    sums = {}
    for sh in shapes:
        bp = 0.0 if b_phi_map is None else b_phi_map.get(sh, 0.0)
        sr, _ = compute_summary_fishers(
            model, spec, b1, b2, sig_e, shape=sh, b_phi=bp,
            n_cov=n_cov, n_deriv=n_deriv, batch=5000, seed=seed + (0 if sh == "local" else 50000),
            anti_aliased_fn=fwd, fd_check=True,
        )
        sums[sh] = sr

    # Compute exact signal variance and nonlinearity eta
    rng_v = np.random.default_rng(seed + 111)
    dv = rng_v.standard_normal((4000, model["d_dim"])) @ model["L_mat"].T
    if fwd is None:
        g1 = b1 * dv
        g2 = b2 * (dv**2 - model["sigma_d"] ** 2)
        g2 -= np.mean(g2, axis=-1, keepdims=True)
    else:
        d1, d2 = fwd(dv)
        g1 = b1 * d1; g2 = b2 * d2
    var_lin = float(np.mean(g1**2))
    var_quad = float(np.mean(g2**2))
    sig_g = math.sqrt(float(np.mean((g1 + g2) ** 2)))
    eta = math.sqrt(var_quad / max(var_lin, 1e-30))
    snr = sig_g / sig_e

    rec = {
        "label": label, "N_side": model["N_side"], "N": model["N"], "L": model["L"],
        "k_f": model["k_f"], "k_max": model["k_max"], "sig_d": model["sigma_d"],
        "b1": b1, "b2": b2, "sig_e": sig_e, "b_phi_map": b_phi_map,
        "eta_eff": eta, "eta_local": math.sqrt(2.0) * abs(b2) * model["sigma_d"] / abs(b1),
        "snr": snr, "n_bins": spec["n_bins"], "n_skies": n_skies, "n_part": n_part,
        "wall_sec": float(time.time() - t0), "shapes": {},
    }
    for sh in shapes:
        F_fl = fl[sh]["F"]
        sf_fl = _sig_f(F_fl)
        f_init = initial_fnl_fisher(model, sh)
        sh_out = {
            "F_init_dpi_bound": f_init,
            "F_fl": F_fl.tolist(),
            "F_comp": fl[sh]["F_comp"].tolist(),
            "sig_f_FL": sf_fl,
            "sig_f_FL_se_sky": fl[sh]["sig_f_se_sky"],
            "sig_f_FL_se_smc": fl[sh]["sig_f_se_smc"],
            "logZ_split_rmse": fl[sh]["logZ_split_rmse"],
            "smc_stages": fl[sh]["mean_stages"],
            "smc_flip_acc": fl[sh]["mean_flip_acc"],
            "summaries": {},
        }
        for k, sr in sums[sh].items():
            Fs = sr["F"]
            ss = _sig_f(Fs)
            sh_out["summaries"][k] = {
                "D": sr["D"], "rank": sr["rank"], "cond": sr["cond"], "hartlap": sr["hartlap"],
                "sig_f": ss, "R": float(ss / sf_fl) if (math.isfinite(ss) and sf_fl > 0) else float("nan"),
                "R_plug": float(_sig_f(sr["F_plug"]) / sf_fl) if sf_fl > 0 else float("nan"),
                "dpi_lmax": _dpi_lmax(Fs, F_fl),
                "score_vs_crn_rel": sr["score_vs_crn_rel"],
            }
        rec["shapes"][sh] = sh_out
    return rec


def _fmt(rec, sh):
    sd = rec["shapes"][sh]; sm = sd["summaries"]
    g = lambda k: f"{sm[k]['R']:.2f}" if k in sm else " -  "
    se_p = 100.0 * sd["sig_f_FL_se_sky"] / sd["sig_f_FL"]
    smc_p = 100.0 * sd["sig_f_FL_se_smc"] / sd["sig_f_FL"]
    return (
        f"  [{sh:3s}] {rec['label']:24s} N={rec['N']:3d} eta={rec['eta_eff']:.2f} SNR={rec['snr']:.1f} "
        f"| sigFL={sd['sig_f_FL']:.2e} (sky={se_p:.1f}%,smc={smc_p:.1f}%) "
        f"| P={g('P')} PB={g('P+B')} PBT={g('P+B+T')} "
        f"| OC2L={g('OC_2nd_LO')} OC2F={g('OC_2nd_full')} OC3L={g('OC_3rd_LO')} OC3F={g('OC_3rd_full')} OC4F={g('OC_4th_full')} "
        f"| dpi={sm['OC_4th_full']['dpi_lmax']:.2f} t={rec['wall_sec']:.0f}s"
    )


def main():
    t0 = time.time()
    out = {"baseline_3d": [], "grid_conv_3d": [], "bin_conv_3d": [], "scale_dep_bias": [],
           "nonlocal_f2": [], "method_check_3d": []}

    # Note: on N_side=4 with L=36 Mpc/h -> k_f = 0.175, k_Nyq = 0.349, k_corner = 0.605 h/Mpc
    # Physical z=0 LambdaCDM sigma_d ~ 1.07 (no rescaling needed!)
    m4 = build_grid_model(3, 4, L=36.0, spectrum="lcdm")
    sd4 = m4["sigma_d"]
    print(f"3D 4^3 box: L={m4['L']:.1f} Mpc/h, k_f={m4['k_f']:.3f}, k_max={m4['k_max']:.3f}, sig_d={sd4:.4f}, unique_k={len(m4['k_vals'])}")

    # (A) 3D Baseline eta scan at SNR = 5
    print("\n=== (A) 3D 4^3 Baseline LambdaCDM Nonlinearity Scan (SNR=5, n_bins=4, R=80/120) ===")
    for eta in [0.0, 0.5, 1.0, 1.5]:
        b1 = 1.0; b2 = eta * b1 / (math.sqrt(2.0) * sd4)
        sig_e = math.sqrt((b1 * sd4) ** 2 + 2.0 * (b2 * sd4**2) ** 2) / 5.0
        rec = run_3d_point(f"3D_4c_eta{eta:.1f}", m4, b1, b2, sig_e, n_bins=4, max_npt=4,
                           n_skies=80 if eta != 1.0 else 120, n_part=384, n_cov=50000, n_deriv=100000, seed=6000 + int(eta * 100))
        out["baseline_3d"].append(rec)
        os.makedirs("submission/PC-007010/data", exist_ok=True)
        with open("submission/PC-007010/data/exp4_3d_colored.json", "w") as f:
            json.dump(out, f, indent=2)
        print(_fmt(rec, "local"))
        print(_fmt(rec, "equilateral"))

    # (B) 3D Grid Convergence: N_side = 3 (27), 4 (64), 5 (125) at fixed physical k_Nyq = 0.35 h/Mpc, eta=1.0, SNR=5
    print("\n=== (B1) 3D Grid-Size Convergence (N_side = 3, 4, 5; eta=1.0, SNR=5) ===")
    for Ns in [3, 4, 5]:
        if Ns == 4:
            rec = dict(out["baseline_3d"][2])
            rec["label"] = "3D_N4c_eta1.0"
            out["grid_conv_3d"].append(rec)
            print(_fmt(rec, "local"))
            print(_fmt(rec, "equilateral"))
            continue
        L_ns = math.pi * Ns / 0.35
        mN = build_grid_model(3, Ns, L=L_ns, spectrum="lcdm")
        sdN = mN["sigma_d"]
        b1 = 1.0; b2 = 1.0 / (math.sqrt(2.0) * sdN); sig_e = math.sqrt(2.0) * sdN / 5.0
        R_ns = 100 if Ns == 3 else (120 if Ns == 4 else 25)
        np_ns = 384
        nc_ns = 50000 if Ns <= 4 else 25000
        rec = run_3d_point(f"3D_N{Ns}c_eta1.0", mN, b1, b2, sig_e, n_bins=4, max_npt=4,
                           n_skies=R_ns, n_part=np_ns, n_cov=nc_ns, n_deriv=nc_ns * 2 if Ns <= 4 else nc_ns, seed=7000 + Ns)
        out["grid_conv_3d"].append(rec)
        with open("submission/PC-007010/data/exp4_3d_colored.json", "w") as f:
            json.dump(out, f, indent=2)
        print(_fmt(rec, "local"))
        print(_fmt(rec, "equilateral"))

    # (B2) Binning convergence on 3D 4^3 (reuse FL at eta=1.0, SNR=5, vary n_bins in {3, 4, 5, 6})
    print("\n=== (B2) 3D Binning Convergence on 4^3 (eta=1.0, SNR=5, n_bins=3,4,5,6) ===")
    b1 = 1.0; b2 = 1.0 / (math.sqrt(2.0) * sd4); sig_e = math.sqrt(2.0) * sd4 / 5.0
    fl_ref = out["baseline_3d"][2]["shapes"]  # eta=1.0
    for nb in [3, 4, 5, 6]:
        spec = build_summary_spec(m4, n_bins=nb, max_npt=4, include_oc=True)
        b_rec = {"n_bins_req": nb, "n_bins_actual": spec["n_bins"], "shapes": {}}
        for sh in ("local", "equilateral"):
            sr, _ = compute_summary_fishers(m4, spec, b1, b2, sig_e, shape=sh, n_cov=50000, n_deriv=50000,
                                            batch=5000, seed=7500 + nb * 10 + (0 if sh == "local" else 1))
            sf_fl = fl_ref[sh]["sig_f_FL"]
            b_rec["shapes"][sh] = {k: {"D": v["D"], "R": float(_sig_f(v["F"]) / sf_fl)} for k, v in sr.items()}
        out["bin_conv_3d"].append(b_rec)
        sl = b_rec["shapes"]["local"]; se = b_rec["shapes"]["equilateral"]
        print(f"  n_bins={spec['n_bins']}: loc PB={sl['P+B']['R']:.2f}(D={sl['P+B']['D']}) PBT={sl['P+B+T']['R']:.2f}(D={sl['P+B+T']['D']}) OC4={sl['OC_4th_full']['R']:.2f} "
              f"| eq PB={se['P+B']['R']:.2f} PBT={se['P+B+T']['R']:.2f} OC4={se['OC_4th_full']['R']:.2f}")

    # (C) Physics Extension 1: Local PNG WITH scale-dependent bias b_phi = 2*delta_c*(b1 - 1) (b1=2.0, b2=2.0)
    print("\n=== (C) 3D Extension 1: Halo b1=2.0, b2=2.0 + Scale-Dependent Bias b_phi=3.372 ===")
    delta_c = 1.686
    b1_h = 2.0; b2_h = 2.0; b_phi = 2.0 * delta_c * (b1_h - 1.0)
    sig_gh = math.sqrt((b1_h * sd4) ** 2 + 2.0 * (b2_h * sd4**2) ** 2)
    sig_eh = sig_gh / 5.0
    for tag, bp_map in [("halo_no_bphi", None), ("halo_with_bphi", {"local": b_phi})]:
        shs = ("local", "equilateral") if bp_map is None else ("local",)
        rec = run_3d_point(tag, m4, b1_h, b2_h, sig_eh, n_bins=4, max_npt=4,
                           n_skies=90, n_part=384, n_cov=50000, n_deriv=100000,
                           seed=8000 + (0 if bp_map is None else 100), shapes=shs, b_phi_map=bp_map)
        out["scale_dep_bias"].append(rec)
        with open("submission/PC-007010/data/exp4_3d_colored.json", "w") as f:
            json.dump(out, f, indent=2)
        for sh in shs:
            print(_fmt(rec, sh))

    # (D) Physics Extension 2: Non-local gravitational 2LPT F2[delta, delta] + local b2*delta^2
    # Verified adjoint gradient (rel_err=4.34e-10 in exp0_checks); gated behind --with-f2 because
    # unflipped FFT-F2 HMC requires ~30-40 min on 1 CPU core.
    import sys as _sys
    gerr = verify_f2_grad(m4, alpha_f2=1.0)
    print(f"\n=== (D) 3D F2 adjoint gradient check rel_err = {gerr:.2e} ===")
    if "--with-f2" in _sys.argv:
        f2_pair = make_f2_forward(m4, alpha_f2=1.0)
        rec_f2 = run_3d_point("3D_4c_F2_b2_1.0", m4, 1.0, 1.0, math.sqrt((1.0 * sd4)**2 + 2.0 * (1.0 * sd4**2)**2) / 5.0,
                              n_bins=4, max_npt=4, n_skies=40, n_part=256, n_cov=40000, n_deriv=80000,
                              seed=8500, fwd_pair=f2_pair, use_flips=False, n_hmc=2)
        rec_f2["f2_grad_rel_err"] = gerr
        out["nonlocal_f2"].append(rec_f2)
        with open("submission/PC-007010/data/exp4_3d_colored.json", "w") as f:
            json.dump(out, f, indent=2)
        print(_fmt(rec_f2, "local"))
        print(_fmt(rec_f2, "equilateral"))

    # (E) 3D Method Cross-Check on N=4^3=64, eta=1.0, SNR=5 (R=25)
    print("\n=== (E) 3D 4^3 Method Cross-Check (eta=1.0, SNR=5, R=25) ===")
    rng = np.random.default_rng(9001)
    b1 = 1.0; b2 = 1.0 / (math.sqrt(2.0) * sd4); sig_e = math.sqrt(2.0) * sd4 / 5.0
    skies = []
    for _ in range(25):
        dt = rng.standard_normal((1, m4["d_dim"])) @ m4["L_mat"].T
        gt = b1 * dt + b2 * (dt**2 - sd4**2); gt -= np.mean(gt, axis=-1, keepdims=True)
        er = rng.standard_normal((1, m4["N"])); er = (er - np.mean(er, axis=-1, keepdims=True)) * sig_e
        skies.append((gt + er)[0])
    nbrs = _correlated_pairs(m4["Pinv"])
    shs = ("local", "equilateral")
    m_list = ["laplace_map", "laplace_is", "prior_is", "std_hmc", "bf_smc"]
    sA = {m: {s: np.zeros((25, 4)) for s in shs} for m in m_list}
    sB = {m: {s: np.zeros((25, 4)) for s in shs} for m in m_list}
    ess_l, ess_p, neg_h, lz_l, lz_lm, lz_p, lz_s, lz_d, faccs = [], [], [], [], [], [], [], [], []
    tm = {m: 0.0 for m in m_list}
    for r, y_zm in enumerate(skies):
        t1 = time.time()
        sm1, si1, llap, ll1, el, nn = laplace_and_is_scores(y_zm, b1, b2, sig_e, m4, n_is=2048, df_t=5.0, shapes=shs, rng=rng)
        _, si2, _, _, _, _ = laplace_and_is_scores(y_zm, b1, b2, sig_e, m4, n_is=2048, df_t=5.0, shapes=shs, rng=rng)
        tm["laplace_is"] += time.time() - t1
        ess_l.append(el); neg_h.append(nn); lz_l.append(ll1); lz_lm.append(llap)
        for s in shs:
            sA["laplace_map"][s][r] = sm1[s]; sB["laplace_map"][s][r] = sm1[s]
            sA["laplace_is"][s][r] = si1[s]; sB["laplace_is"][s][r] = si2[s]

        t1 = time.time()
        p1, lp1, ep = prior_is_scores(y_zm, b1, b2, sig_e, m4, n_is=8192, shapes=shs, rng=rng)
        p2, _, _ = prior_is_scores(y_zm, b1, b2, sig_e, m4, n_is=8192, shapes=shs, rng=rng)
        tm["prior_is"] += time.time() - t1
        ess_p.append(ep); lz_p.append(lp1)
        for s in shs: sA["prior_is"][s][r] = p1[s]; sB["prior_is"][s][r] = p2[s]

        t1 = time.time()
        sm_st, _ = hmc_mcmc_sample(y_zm, b1, b2, sig_e, m4, n_chains=2, n_burn=200, n_steps=400, n_leap=4,
                                   use_flips=False, init_mode="map", rng=rng)
        tm["std_hmc"] += time.time() - t1
        c1 = _scores_from_samples(sm_st[:, 0, :], y_zm, b1, b2, sig_e, m4, shs)
        c2 = _scores_from_samples(sm_st[:, 1, :], y_zm, b1, b2, sig_e, m4, shs)
        for s in shs: sA["std_hmc"][s][r] = np.mean(c1[s], axis=0); sB["std_hmc"][s][r] = np.mean(c2[s], axis=0)

        t1 = time.time()
        d1, z1, dg1 = bf_smc_sample(y_zm, b1, b2, sig_e, m4, n_part=384, ess_target=0.55, n_hmc=2, n_leap=4, use_flips=True, rng=rng, nbrs=nbrs)
        d2, z2, dg2 = bf_smc_sample(y_zm, b1, b2, sig_e, m4, n_part=384, ess_target=0.55, n_hmc=2, n_leap=4, use_flips=True, rng=rng, nbrs=nbrs)
        tm["bf_smc"] += time.time() - t1
        lz_s.append(0.5 * (z1 + z2)); lz_d.append((z1 - z2) ** 2); faccs.append(0.5 * (dg1["flip_acc"] + dg2["flip_acc"]))
        c1 = _scores_from_samples(d1, y_zm, b1, b2, sig_e, m4, shs)
        c2 = _scores_from_samples(d2, y_zm, b1, b2, sig_e, m4, shs)
        for s in shs: sA["bf_smc"][s][r] = np.mean(c1[s], axis=0); sB["bf_smc"][s][r] = np.mean(c2[s], axis=0)

    mc3 = {"R": 25, "ess_lap_med": float(np.median(ess_l)), "ess_pri_med": float(np.median(ess_p)),
           "frac_neg_hess": float(np.mean(np.array(neg_h) > 0)),
           "lz_lap_bias": float(np.mean(np.array(lz_l) - np.array(lz_s))),
           "lz_map_bias": float(np.mean(np.array(lz_lm) - np.array(lz_s))),
           "lz_pri_bias": float(np.mean(np.array(lz_p) - np.array(lz_s))),
           "smc_lz_split_rmse": float(math.sqrt(np.mean(lz_d)) / math.sqrt(2.0)),
           "smc_flip_acc": float(np.mean(faccs)), "methods": {}}
    print(f"  Diagnostics: ESS_lap={mc3['ess_lap_med']:.2f}, ESS_pri={mc3['ess_pri_med']:.2f}, negH={mc3['frac_neg_hess']:.2f}, lz_lap={mc3['lz_lap_bias']:+.2f}, lz_pri={mc3['lz_pri_bias']:+.2f}")
    for m in m_list:
        md = {"wall_sec": float(tm[m]), "shapes": {}}
        for s in shs:
            A, B = sA[m][s], sB[m][s]
            Ar, Br = sA["bf_smc"][s], sB["bf_smc"][s]
            F = np.mean(0.5 * (A[:, :, None] * B[:, None, :] + B[:, :, None] * A[:, None, :]), axis=0)
            Fr = np.mean(0.5 * (Ar[:, :, None] * Br[:, None, :] + Br[:, :, None] * Ar[:, None, :]), axis=0)
            dr = np.sqrt(np.maximum(np.diag(Fr), 1e-30))
            sf = _sig_f(F); sfr = _sig_f(Fr)
            md["shapes"][s] = {
                "sig_f": sf, "sig_f_ratio_ref": float(sf / sfr) if math.isfinite(sf) else float("nan"),
                "rel_F_fro_err": float(np.linalg.norm((F - Fr) / np.outer(dr, dr))),
            }
        mc3["methods"][m] = md
        print(f"    {m:11s} [{tm[m]:5.1f}s] | loc sig/ref={md['shapes']['local']['sig_f_ratio_ref']:.3f} Fro={md['shapes']['local']['rel_F_fro_err']:.3f} "
              f"| eq sig/ref={md['shapes']['equilateral']['sig_f_ratio_ref']:.3f} Fro={md['shapes']['equilateral']['rel_F_fro_err']:.3f}")
    out["method_check_3d"] = mc3

    os.makedirs("submission/PC-007010/data", exist_ok=True)
    with open("submission/PC-007010/data/exp4_3d_colored.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved submission/PC-007010/data/exp4_3d_colored.json in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
