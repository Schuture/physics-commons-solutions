"""Experiment 3: Spatially Correlated 1D Colored LambdaCDM Study.

Computes marginalized field-level Fisher information F_FL (via independent-split U-statistic
BF-SMC with exact Jacobian-1 involution T_S) and compares order-by-order against:
  - Direct binned correlators on the EXACT SAME modes (0 < |k| <= k_max):
      P, P+B, P+B+T (full binned trispectrum), P+B+T_exch (+ exchange q-channel),
      P+B+T+5, P+B+T+5+6 (on N_bins <= 4-5 where tuples remain compact)
  - Composite-operator correlators (OCs, matching arXiv:2606.18227):
      OC_2nd_LO (~P+B), OC_2nd_full, OC_3rd_LO (~P+B+T), OC_3rd_full (~6pt), OC_4th_full (~8pt)
for BOTH local and equilateral primordial non-Gaussianity (f_NL^loc, f_NL^eq),
with ALL errors marginalized over the EXACT SAME bias and noise parameters (b1, b2, sigma_eps)!

Sections:
  (A) Nonlinearity scan eta in {0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0} at N=16, SNR=5
      (plus SNR in {2, 5, 10} at eta=1.0).
  (B) Physical R(k_max) scan at fixed tracer (b1=1, b2=1, sig_e=0.5) using LambdaCDM
      sigma_delta(k_max) for k_max in {0.10, 0.14, 0.20, 0.30, 0.40, 0.50} h/Mpc (N=16).
  (C) Grid-size convergence N in {8, 16, 32, 64} at fixed physical k_max=0.40, eta=1.0, SNR=5.
  (D) Anti-aliased sharp-k-filtered forward model (matching arXiv:2606.18227: delta^2
      computed on a 2x enlarged grid and sharp-k filtered to k <= k_max) vs collocation grid
      at N=16, eta=1.0, SNR=5 — testing whether the information gap survives sharp-k filtering!
  (E) Direct Pietroni & Schmidt (2604.25385) Eq. (47) mode-level kurtosis check T/(2 P^2).
"""
import json, math, os, time
import numpy as np
from cosmology import build_grid_model, sigma_delta_3d, initial_fnl_fisher
from solvers import estimate_fl_fisher_bf_smc
from summaries import build_summary_spec, compute_summary_fishers


def _sig_f(F):
    try:
        F_sym = 0.5 * (F + F.T)
        if np.linalg.eigvalsh(F_sym)[0] <= 0.0:
            return float("inf")
        inv = np.linalg.inv(F_sym)
        return float(math.sqrt(inv[0, 0])) if inv[0, 0] > 0 else float("inf")
    except np.linalg.LinAlgError:
        return float("inf")


def _sig_f_fix_sige(F):
    try:
        F3 = 0.5 * (F[:3, :3] + F[:3, :3].T)
        if np.linalg.eigvalsh(F3)[0] <= 0.0:
            return float("inf")
        inv = np.linalg.inv(F3)
        return float(math.sqrt(inv[0, 0])) if inv[0, 0] > 0 else float("inf")
    except np.linalg.LinAlgError:
        return float("inf")


def _dpi_lmax(F_sub, F_fl):
    try:
        L = np.linalg.cholesky(F_fl)
        Li = np.linalg.inv(L)
        return float(np.max(np.linalg.eigvalsh(Li @ F_sub @ Li.T)))
    except np.linalg.LinAlgError:
        return float("nan")


def _make_antialiased_forward(model, pad=2):
    """Compute delta^2 on a pad*N enlarged grid, then sharp-k filter back to model modes (0 < |k| <= k_max),
    matching the anti-aliased LEFTfield procedure of arXiv:2606.18227."""
    N = model["N"]
    Np = pad * N
    # Exact 1D zero-padding FFT matrix P_up: (Np, N) and adjoint P_dn = P_up^T
    # Wait: unitary padding/truncation for even N splits Nyquist mode equally!
    def pad_to_large(da):
        # da: (M, N)
        dk = np.fft.fft(da, axis=-1) / math.sqrt(N)
        dk_p = np.zeros((da.shape[0], Np), dtype=np.complex128)
        h = N // 2
        dk_p[:, :h] = dk[:, :h]
        dk_p[:, -h + 1 :] = dk[:, h + 1 :]
        if N % 2 == 0:
            dk_p[:, h] = 0.5 * dk[:, h]
            dk_p[:, -h] = 0.5 * dk[:, h]
        return np.fft.ifft(dk_p, axis=-1).real * math.sqrt(Np) * math.sqrt(Np / N)

    def trunc_to_small(ga):
        gk = np.fft.fft(ga, axis=-1) / math.sqrt(Np)
        gk_s = np.zeros((ga.shape[0], N), dtype=np.complex128)
        h = N // 2
        gk_s[:, 1:h] = gk[:, 1:h]  # exclude k=0!
        gk_s[:, h + 1 :] = gk[:, -h + 1 :]
        if N % 2 == 0:
            gk_s[:, h] = 0.5 * (gk[:, h] + gk[:, -h])
        return np.fft.ifft(gk_s, axis=-1).real * math.sqrt(N) * math.sqrt(N / Np)

    # Check exact adjointness of pad_to_large and trunc_to_small on zero-mean subspace:
    # Let S(d) = trunc(pad(d)^2); J_S^T(v) = 2 * trunc(pad(d) * pad(v))!
    # Verify scaling: pad_to_large(d) has exact same real-space amplitude as d (since sqrt(Np)*sqrt(Np/N) = Np/sqrt(N), times 1/sqrt(N) = Np/N -> cancels ifft's 1/Np!).
    def forward_fn(da):
        dp = pad_to_large(da)
        d2 = trunc_to_small(dp**2)
        d1 = da - np.mean(da, axis=-1, keepdims=True)
        return d1, d2

    def grad_forward_fn(w, da, b1, b2):
        # Returns (d g / d da)^T w = b1 * P0(w) + 2*b2 * trunc_adj(pad(da) * pad_adj(w))
        # Since pad_to_large scales amplitude by 1 and trunc_to_small scales by 1 (orthogonal proj),
        # the exact adjoint wrt inner product sum_x a_x b_x is identical (except Nyquist weight factor 0.5 handled consistently)!
        # Wait: verify with exact finite-diff test at import/main!
        w_zm = w - np.mean(w, axis=-1, keepdims=True)
        dp = pad_to_large(da)
        wp = pad_to_large(w_zm)
        return b1 * w_zm + 2.0 * b2 * trunc_to_small(dp * wp)

    return forward_fn, grad_forward_fn


def _verify_aa_grad(forward_fn, grad_forward_fn, model):
    rng = np.random.default_rng(7)
    d = rng.standard_normal((1, model["d_dim"])) @ model["L_mat"].T
    w = rng.standard_normal((1, model["N"]))
    w -= np.mean(w)
    g_an = grad_forward_fn(w, d, 1.0, 0.7)[0]
    eps = 1e-6
    g_fd = np.zeros(model["N"])
    for i in range(model["N"]):
        dp = d.copy(); dp[0, i] += eps
        dm = d.copy(); dm[0, i] -= eps
        d1p, d2p = forward_fn(dp); d1m, d2m = forward_fn(dm)
        fp = np.sum(w * (1.0 * d1p + 0.7 * d2p))
        fm = np.sum(w * (1.0 * d1m + 0.7 * d2m))
        g_fd[i] = (fp - fm) / (2 * eps)
    # Project both to zero-mean subspace (since delta has zero mean)
    ga = g_an - np.mean(g_an); gf = g_fd - np.mean(g_fd)
    return float(np.linalg.norm(ga - gf) / max(np.linalg.norm(gf), 1e-12))


def run_point(label, model, b1, b2, sig_e, n_bins=4, max_npt=6, n_skies=400, n_part=512,
              n_cov=80000, n_deriv=80000, seed=1000, include_t_exch=True,
              aa_pair=None, shapes=("local", "equilateral"), n_hmc=2):
    t0 = time.time()
    fwd, gfwd = (None, None) if aa_pair is None else aa_pair
    fl = estimate_fl_fisher_bf_smc(
        model, b1, b2, sig_e, n_skies=n_skies, n_part=n_part, shapes=shapes,
        n_hmc=n_hmc, n_leap=4, ess_target=0.55, use_flips=(fwd is None), seed=seed,
        forward_fn=fwd, grad_forward_fn=gfwd,
    )
    spec = build_summary_spec(
        model, n_bins=n_bins, max_npt=max_npt, include_oc=True,
        include_t_exch=include_t_exch, max_npt_tuples=250,
    )
    # Compute summary Fishers for each shape
    sums = {}
    for sh in shapes:
        s_res, F_comp_s = compute_summary_fishers(
            model, spec, b1, b2, sig_e, shape=sh,
            n_cov=n_cov, n_deriv=n_deriv, batch=10000, seed=seed + (0 if sh == "local" else 50000),
            anti_aliased_fn=fwd, fd_check=True,
        )
        sums[sh] = s_res

    eta = math.sqrt(2.0) * abs(b2) * model["sigma_d"] / abs(b1)
    sig_g = math.sqrt((b1 * model["sigma_d"]) ** 2 + 2.0 * (b2 * model["sigma_d"] ** 2) ** 2)
    snr = sig_g / sig_e

    # Measure mode-level excess kurtosis K_PS = Var(y^2)/(2 P^2) - 1 across modes as PS26 Eq. 47 diagnostic!
    rng_k = np.random.default_rng(seed + 333)
    z_k = rng_k.standard_normal((20000, model["d_dim"]))
    d_k = z_k @ model["L_mat"].T
    if fwd is None:
        g_k = b1 * d_k + b2 * (d_k**2 - model["sigma_d"] ** 2)
        g_k -= np.mean(g_k, axis=-1, keepdims=True)
    else:
        d1_k, d2_k = fwd(d_k)
        g_k = b1 * d1_k + b2 * d2_k
    er = rng_k.standard_normal((20000, model["N"]))
    er = (er - np.mean(er, axis=-1, keepdims=True)) * sig_e
    yk = np.fft.fft(g_k + er, axis=-1) / math.sqrt(model["N"])
    pk = np.abs(yk[:, 1 : model["N"] // 2 + 1]) ** 2
    P_mean = np.mean(pk, axis=0)
    # For Gaussian complex mode, E[|y_k|^4] = 2 P^2 (real Nyquist: 3 P^2)
    P_kurt = np.mean(pk**2, axis=0) / (2.0 * P_mean**2) - 1.0
    if model["N"] % 2 == 0:
        P_kurt[-1] = float(np.mean(pk[:, -1] ** 2) / (3.0 * P_mean[-1] ** 2) - 1.0)
    # Also compute pixel-space K_PS = c_4(y)/(2 c_2(y)^2)
    y_r = (g_k + er).ravel()
    c2 = float(np.var(y_r)); c4 = float(np.mean(y_r**4) - 3.0 * c2**2)
    K_ps_pix = c4 / (2.0 * c2**2)

    rec = {
        "label": label, "N": model["N"], "k_f": model["k_f"], "k_max": model["k_max"],
        "sig_d": model["sigma_d"], "b1": b1, "b2": b2, "sig_e": sig_e,
        "eta": eta, "snr": snr, "n_bins": spec["n_bins"], "n_skies": n_skies, "n_part": n_part,
        "anti_aliased": aa_pair is not None,
        "K_ps_pixel": K_ps_pix, "K_ps_mode_max": float(np.max(P_kurt)),
        "wall_sec": float(time.time() - t0),
        "shapes": {},
    }
    for sh in shapes:
        F_fl = fl[sh]["F"]
        sf_fl = _sig_f(F_fl)
        sf_fl_12 = _sig_f_fix_sige(F_fl)
        sb2_fl = float("nan")
        try:
            F_fl_s = 0.5 * (F_fl + F_fl.T)
            if np.linalg.eigvalsh(F_fl_s)[0] > 0.0:
                iv = np.linalg.inv(F_fl_s)[2, 2]
                if iv > 0:
                    sb2_fl = float(math.sqrt(iv))
        except np.linalg.LinAlgError:
            pass
        f_init = initial_fnl_fisher(model, sh)
        sh_out = {
            "F_init_dpi_bound": f_init,
            "F_fl": F_fl.tolist(),
            "F_fl_plug": fl[sh]["F_plug"].tolist(),
            "F_comp": fl[sh]["F_comp"].tolist(),
            "sig_f_FL": sf_fl,
            "sig_f_FL_fix_sige": sf_fl_12,
            "sig_f_FL_se_sky": fl[sh]["sig_f_se_sky"],
            "sig_f_FL_se_smc": fl[sh]["sig_f_se_smc"],
            "sig_b2_FL": sb2_fl,
            "logZ_split_rmse": fl[sh]["logZ_split_rmse"],
            "smc_stages": fl[sh]["mean_stages"],
            "smc_flip_acc": fl[sh]["mean_flip_acc"],
            "summaries": {},
        }
        for k, sr in sums[sh].items():
            Fs = sr["F"]
            s_s = _sig_f(Fs)
            s_s_plug = _sig_f(sr["F_plug"])
            s_s_12 = _sig_f_fix_sige(Fs)
            sb2_s = float("nan")
            try:
                F_s = 0.5 * (Fs + Fs.T)
                if np.linalg.eigvalsh(F_s)[0] > 0.0:
                    iv = np.linalg.inv(F_s)[2, 2]
                    if iv > 0:
                        sb2_s = float(math.sqrt(iv))
            except np.linalg.LinAlgError:
                pass
            sh_out["summaries"][k] = {
                "D": sr["D"], "rank": sr["rank"], "cond": sr["cond"], "hartlap": sr["hartlap"],
                "sig_f": s_s, "sig_f_plug": s_s_plug,
                "sig_f_A": _sig_f(sr["F_A"]), "sig_f_B": _sig_f(sr["F_B"]),
                "R": float(s_s / sf_fl) if (math.isfinite(s_s) and sf_fl > 0) else float("nan"),
                "R_plug": float(s_s_plug / sf_fl) if (math.isfinite(s_s_plug) and sf_fl > 0) else float("nan"),
                "R_fix_sige": float(s_s_12 / sf_fl_12) if (math.isfinite(s_s_12) and sf_fl_12 > 0) else float("nan"),
                "R_b2": float(sb2_s / sb2_fl) if (math.isfinite(sb2_s) and math.isfinite(sb2_fl) and sb2_fl > 0) else float("nan"),
                "dpi_lmax": _dpi_lmax(Fs, F_fl),
                "score_vs_crn_rel": sr["score_vs_crn_rel"],
            }
        rec["shapes"][sh] = sh_out
    return rec


def _fmt_line(rec, sh):
    sd = rec["shapes"][sh]
    sm = sd["summaries"]
    def g(k):
        return f"{sm[k]['R']:.2f}" if k in sm else " -  "
    def gd(k):
        return f"{sm[k]['dpi_lmax']:.2f}" if k in sm else "-"
    se_pct = 100.0 * sd["sig_f_FL_se_sky"] / sd["sig_f_FL"]
    smc_pct = 100.0 * sd["sig_f_FL_se_smc"] / sd["sig_f_FL"]
    return (
        f"  [{sh:3s}] {rec['label']:24s} eta={rec['eta']:.2f} SNR={rec['snr']:.1f} K={rec['K_ps_pixel']:.2f} "
        f"| sigFL={sd['sig_f_FL']:.2e} (sky={se_pct:.1f}%,smc={smc_pct:.1f}%) "
        f"| PB={g('P+B')} PBT={g('P+B+T')} PBTe={g('P+B+T_exch')} 5={g('P+B+T+5')} 6={g('P+B+T+5+6')} "
        f"| OC2L={g('OC_2nd_LO')} OC2F={g('OC_2nd_full')} OC3L={g('OC_3rd_LO')} OC3F={g('OC_3rd_full')} OC4F={g('OC_4th_full')} "
        f"| dpi(OC4)={gd('OC_4th_full')} t={rec['wall_sec']:.0f}s"
    )


def main():
    t0 = time.time()
    out_path = "submission/PC-007010/data/exp3_1d_colored.json"
    if os.path.exists(out_path):
        out = json.load(open(out_path))
        print(f"Resuming from {out_path}: eta={len(out['eta_scan'])}, snr={len(out['snr_scan'])}, kmax={len(out['kmax_scan'])}, N={len(out['N_conv'])}, aa={len(out['antialiased'])}")
    else:
        out = {"eta_scan": [], "snr_scan": [], "kmax_scan": [], "N_conv": [], "antialiased": []}

    def _done(section, lbl):
        return any(r["label"] == lbl for r in out[section])

    def _save():
        os.makedirs("submission/PC-007010/data", exist_ok=True)
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    # (A) Nonlinearity scan at N=16, k_max=0.40, SNR=5
    print("=== (A) 1D Colored LambdaCDM: Nonlinearity Scan (N=16, k_max=0.40, SNR=5) ===")
    sd_04 = sigma_delta_3d(0.40)
    mod16 = build_grid_model(1, 16, k_max=0.40, sigma_delta_target=sd_04, spectrum="lcdm")
    for eta in [0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0]:
        lbl = f"N16_eta{eta:.2f}"
        if _done("eta_scan", lbl):
            continue
        b1 = 1.0
        b2 = eta * b1 / (math.sqrt(2.0) * sd_04)
        sig_e = math.sqrt((b1 * sd_04) ** 2 + 2.0 * (b2 * sd_04**2) ** 2) / 5.0
        rec = run_point(lbl, mod16, b1, b2, sig_e, n_bins=4, max_npt=6,
                        n_skies=250, n_part=384, n_cov=100000, n_deriv=160000, seed=1000 + int(eta * 100))
        out["eta_scan"].append(rec)
        _save()
        print(_fmt_line(rec, "local"))
        print(_fmt_line(rec, "equilateral"))

    # (A2) SNR scan at eta=1.0, N=16
    print("\n=== (A2) 1D Colored LambdaCDM: SNR Scan (N=16, eta=1.0) ===")
    b1 = 1.0; b2 = 1.0 / (math.sqrt(2.0) * sd_04); sig_g = math.sqrt(2.0) * sd_04
    for snr in [2.0, 5.0, 10.0]:
        lbl = f"N16_eta1_SNR{snr:.0f}"
        if _done("snr_scan", lbl):
            continue
        rec = run_point(lbl, mod16, b1, b2, sig_g / snr, n_bins=4, max_npt=6,
                        n_skies=250, n_part=384 if snr <= 5 else 640, n_cov=100000, n_deriv=160000,
                        seed=2000 + int(snr * 10))
        out["snr_scan"].append(rec)
        _save()
        print(_fmt_line(rec, "local"))
        print(_fmt_line(rec, "equilateral"))

    # (B) Physical R(k_max) scan at fixed tracer (b1=1, b2=1, sig_e=0.5, matching 2606.18227!)
    print("\n=== (B) Physical R(k_max) Scan (N=16, b1=1, b2=1, sig_e=0.5, z=0 LambdaCDM) ===")
    for kmax in [0.10, 0.14, 0.20, 0.30, 0.40, 0.50]:
        lbl = f"kmax_{kmax:.2f}"
        if _done("kmax_scan", lbl):
            continue
        sd = sigma_delta_3d(kmax)
        mk = build_grid_model(1, 16, k_max=kmax, sigma_delta_target=sd, spectrum="lcdm")
        rec = run_point(lbl, mk, 1.0, 1.0, 0.5, n_bins=4, max_npt=6,
                        n_skies=250, n_part=384, n_cov=100000, n_deriv=160000, seed=3000 + int(kmax * 100))
        out["kmax_scan"].append(rec)
        _save()
        print(_fmt_line(rec, "local"))
        print(_fmt_line(rec, "equilateral"))

    # (C) Grid-size convergence N in {8, 16, 32, 64} at fixed physical k_max=0.40, eta=1.0, SNR=5
    print("\n=== (C) Grid-Size Convergence N in {8, 16, 32, 64} (eta=1.0, SNR=5, n_bins=4) ===")
    for N in [8, 16, 32, 64]:
        lbl = f"conv_N{N}"
        if _done("N_conv", lbl):
            continue
        mN = build_grid_model(1, N, k_max=0.40, sigma_delta_target=sd_04, spectrum="lcdm")
        b1 = 1.0; b2 = 1.0 / (math.sqrt(2.0) * sd_04); sig_e = math.sqrt(2.0) * sd_04 / 5.0
        n_sk = 200 if N <= 32 else 80
        n_pt = 384
        rec = run_point(lbl, mN, b1, b2, sig_e, n_bins=4, max_npt=5 if N >= 32 else 6,
                        n_skies=n_sk, n_part=n_pt, n_cov=80000, n_deriv=120000, seed=4000 + N,
                        include_t_exch=(N <= 32))
        out["N_conv"].append(rec)
        _save()
        print(_fmt_line(rec, "local"))
        print(_fmt_line(rec, "equilateral"))

    # (D) Anti-aliased sharp-k-filtered forward model (matching 2606.18227) vs collocation
    if not _done("antialiased", "N16_AA_eta1_SNR5"):
        print("\n=== (D) Anti-Aliased Sharp-k-Filtered Forward Model Check (N=16, eta=1.0, SNR=5) ===")
        aa_fwd, aa_gfwd = _make_antialiased_forward(mod16, pad=2)
        gerr = _verify_aa_grad(aa_fwd, aa_gfwd, mod16)
        print(f"  AA gradient check rel_err = {gerr:.2e}")
        b1 = 1.0; b2 = 1.0 / (math.sqrt(2.0) * sd_04); sig_e = math.sqrt(2.0) * sd_04 / 5.0
        rec_aa = run_point("N16_AA_eta1_SNR5", mod16, b1, b2, sig_e, n_bins=4, max_npt=6,
                           n_skies=200, n_part=384, n_cov=80000, n_deriv=120000, seed=5000,
                           aa_pair=(aa_fwd, aa_gfwd), n_hmc=3)
        rec_aa["aa_grad_rel_err"] = gerr
        out["antialiased"].append(rec_aa)
        _save()
        print(_fmt_line(rec_aa, "local"))
        print(_fmt_line(rec_aa, "equilateral"))

    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
