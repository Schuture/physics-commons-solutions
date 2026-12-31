"""Experiment 3: Spatially Correlated 1D Colored LambdaCDM Study.

Computes marginalized field-level Fisher information F_FL (via independent-split U-statistic
BF-SMC with approximate-symmetry Jacobian-1 involution proposal T_S) and compares order-by-order against:
  - Direct exact-k-shell (default n_bins=None) and N_bin-converged n-point correlators on the EXACT SAME modes (0 < |k| <= k_max):
      P, P+B, P+B+T (full trispectrum), P+B+T_exch (+ exchange q-channel),
      P+B+T+5, P+B+T+5+6 (in exact-shell small grids and explicit N_bin-convergence scans)
  - Composite-operator correlators (OCs, matching arXiv:2606.18227):
      OC_2nd_LO (~P+B), OC_2nd_full, OC_3rd_LO (~P+B+T), OC_3rd_full (~6pt), OC_4th_full (~8pt)
for BOTH local and equilateral primordial non-Gaussianity (f_NL^loc, f_NL^eq),
with ALL errors marginalized over the EXACT SAME bias and noise parameters (b1, b2, sigma_eps),
and with full K=5-block antithetic CRN jackknife + repeated-seed Monte Carlo uncertainties on
every correlator-side Fisher matrix and every quoted R = sigma_S / sigma_FL.

Usage:
  python3 exp3_1d_colored_correlators.py                   # full run (resumes if JSON exists)
  python3 exp3_1d_colored_correlators.py --summaries-only  # recompute exact-shell & bin-conv 5-block CRN summaries
"""
import json, math, os, sys, time
import numpy as np
from cosmology import build_grid_model, sigma_delta_3d, initial_fnl_fisher
from solvers import estimate_fl_fisher_bf_smc
from summaries import build_summary_spec, compute_summary_fishers_blocks


DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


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
        L = np.linalg.cholesky(0.5 * (F_fl + F_fl.T))
        Li = np.linalg.inv(L)
        return float(np.max(np.linalg.eigvalsh(Li @ (0.5 * (F_sub + F_sub.T)) @ Li.T)))
    except np.linalg.LinAlgError:
        return float("nan")


def _smc_se_from_F_plug(F_split, F_plug, n_skies, seed=99):
    """Exact Gaussian propagation of single-cloud SMC score noise covariance Sigma_smc = F_plug - F_split
    into the marginalized sigma(f_NL) of F_split (replaces pre-fix ~0 sign-flip bootstrap)."""
    F_s = 0.5 * (F_split + F_split.T)
    F_p = 0.5 * (F_plug + F_plug.T)
    Sigma = 0.5 * ((F_p - F_s) + (F_p - F_s).T)
    ev_s, ec_s = np.linalg.eigh(F_s)
    if ev_s[0] <= 0.0:
        return float("nan")
    ev_m, ec_m = np.linalg.eigh(Sigma)
    Sigma_pd = ec_m @ np.diag(np.maximum(ev_m, 0.0)) @ ec_m.T
    # Delta-method variance of F_split = (1/R) sum 0.5*(sA sB^T + sB sA^T) conditional on the R true scores:
    # Cov(dF_ij, dF_kl) = (1/(2R)) [ F_ik Sigma_jl + F_il Sigma_jk + F_jk Sigma_il + F_jl Sigma_ik + Sigma_ik Sigma_jl + Sigma_il Sigma_jk ]
    # Simulate directly using sqrt(F_s) as surrogate score vectors so mean(s s^T) = F_s!
    rng = np.random.default_rng(seed)
    sq_F = ec_s @ np.diag(np.sqrt(ev_s))
    sq_S = ec_m @ np.diag(np.sqrt(np.maximum(ev_m, 0.0)))
    # Draw R fixed surrogate score vectors with exact empirical covariance F_s
    U = rng.standard_normal((n_skies, 4))
    Uc = U @ np.linalg.inv(np.linalg.cholesky((U.T @ U) / n_skies)).T
    S0 = Uc @ sq_F.T
    vals = []
    for _ in range(300):
        eA = rng.standard_normal((n_skies, 4)) @ sq_S.T
        eB = rng.standard_normal((n_skies, 4)) @ sq_S.T
        Ap, Bp = S0 + eA, S0 + eB
        Fp = np.mean(0.5 * (Ap[:, :, None] * Bp[:, None, :] + Bp[:, :, None] * Ap[:, None, :]), axis=0)
        v = _sig_f(Fp)
        if math.isfinite(v):
            vals.append(v)
    return float(np.std(vals)) if vals else float("nan")


def _make_antialiased_forward(model, pad=2):
    """Compute delta^2 on a pad*N enlarged grid, then sharp-k filter back to model modes (0 < |k| <= k_max),
    matching the anti-aliased LEFTfield procedure of arXiv:2606.18227."""
    N = model["N"]
    Np = pad * N

    def pad_to_large(da):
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
        gk_s[:, 1:h] = gk[:, 1:h]
        gk_s[:, h + 1 :] = gk[:, -h + 1 :]
        if N % 2 == 0:
            gk_s[:, h] = 0.5 * (gk[:, h] + gk[:, -h])
        return np.fft.ifft(gk_s, axis=-1).real * math.sqrt(N) * math.sqrt(N / Np)

    def forward_fn(da):
        dp = pad_to_large(da)
        d2 = trunc_to_small(dp**2)
        d1 = da - np.mean(da, axis=-1, keepdims=True)
        return d1, d2

    def grad_forward_fn(w, da, b1, b2):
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
    ga = g_an - np.mean(g_an); gf = g_fd - np.mean(g_fd)
    return float(np.linalg.norm(ga - gf) / max(np.linalg.norm(gf), 1e-12))


def _attach_summaries(rec, model, b1, b2, sig_e, n_bins=None, max_npt=5, include_t_exch=False,
                      max_npt_tuples=500, n_blocks=5, n_cov_per_block=30000, n_deriv_pairs_per_block=8000,
                      seed=1000, fwd=None, shapes=("local", "equilateral")):
    """Compute 5-block antithetic CRN summary Fishers + jackknife/repeated-seed MC uncertainties
    and attach them (plus combined R uncertainties) to rec. Defaults to exact k-shells (n_bins=None)."""
    spec = build_summary_spec(
        model, n_bins=n_bins, max_npt=max_npt, include_oc=True,
        include_t_exch=include_t_exch, max_npt_tuples=max_npt_tuples,
    )
    rec["n_bins"] = int(spec["n_bins"])
    rec["n_exact_shells"] = int(len(model["k_vals"]))
    rec["exact_shells"] = bool(spec["n_bins"] == len(model["k_vals"]))
    sums = compute_summary_fishers_blocks(
        model, spec, b1, b2, sig_e, shapes=shapes,
        n_blocks=n_blocks, n_cov_per_block=n_cov_per_block,
        n_deriv_pairs_per_block=n_deriv_pairs_per_block,
        batch=10000, seed=seed, anti_aliased_fn=fwd,
    )
    for sh in shapes:
        sh_out = rec["shapes"][sh]
        F_fl = np.array(sh_out["F_fl"], dtype=np.float64)
        sf_fl = float(sh_out["sig_f_FL"])
        sf_fl_12 = float(sh_out["sig_f_FL_fix_sige"])
        sb2_fl = float(sh_out["sig_b2_FL"])
        # Ensure true SMC-only SE is populated from F_fl_plug if available
        if "F_fl_plug" in sh_out and (sh_out.get("sig_f_FL_se_smc", 0.0) < 1e-6 * sf_fl):
            F_fl_p = np.array(sh_out["F_fl_plug"], dtype=np.float64)
            sh_out["sig_f_FL_se_smc"] = _smc_se_from_F_plug(F_fl, F_fl_p, rec["n_skies"], seed=seed + 71)
        se_sky = float(sh_out["sig_f_FL_se_sky"])
        se_smc = float(sh_out["sig_f_FL_se_smc"])
        rel_fl = math.sqrt((se_sky / sf_fl) ** 2 + ((se_smc / sf_fl) ** 2 if math.isfinite(se_smc) else 0.0))
        sh_out["summaries"] = {}
        for k, sr in sums[sh].items():
            Fs = sr["F"]
            s_s = sr["sig_f"]
            s_s_plug = _sig_f(sr["F_plug"])
            s_s_12 = sr["sig_f_fix_sige"]
            sb2_s = float("nan")
            try:
                F_s = 0.5 * (Fs + Fs.T)
                if np.linalg.eigvalsh(F_s)[0] > 0.0:
                    iv = np.linalg.inv(F_s)[2, 2]
                    if iv > 0:
                        sb2_s = float(math.sqrt(iv))
            except np.linalg.LinAlgError:
                pass
            R_val = float(s_s / sf_fl) if (math.isfinite(s_s) and sf_fl > 0) else float("nan")
            rel_mc = sr["sig_f_rel_se_mc"]
            R_se_corr = float(R_val * rel_mc) if (math.isfinite(R_val) and math.isfinite(rel_mc)) else float("nan")
            R_se_fl = float(R_val * rel_fl) if math.isfinite(R_val) else float("nan")
            R_se_tot = float(R_val * math.sqrt(rel_mc**2 + rel_fl**2)) if (math.isfinite(R_val) and math.isfinite(rel_mc)) else float("nan")
            dpi = _dpi_lmax(Fs, F_fl)
            corr_unstable = bool(sr["unstable"])
            dpi_flag = bool(math.isfinite(dpi) and dpi > 1.25)
            sh_out["summaries"][k] = {
                "D": sr["D"], "rank": sr["rank"], "cond": sr["cond"], "hartlap": sr["hartlap"],
                "n_blocks": sr["n_blocks"], "n_cov_total": sr["n_cov_total"], "n_deriv_total": sr["n_deriv_total"],
                "sig_f": s_s, "sig_f_plug": s_s_plug,
                "sig_f_se_mc": sr["sig_f_se_mc"], "sig_f_rel_se_mc": rel_mc,
                "sig_f_blocks": sr["sig_f_blocks"], "sig_f_blocks_sd": sr["sig_f_blocks_sd"],
                "R": R_val, "R_plug": float(s_s_plug / sf_fl) if (math.isfinite(s_s_plug) and sf_fl > 0) else float("nan"),
                "R_se_corr": R_se_corr, "R_se_fl": R_se_fl, "R_se_tot": R_se_tot,
                "R_fix_sige": float(s_s_12 / sf_fl_12) if (math.isfinite(s_s_12) and sf_fl_12 > 0) else float("nan"),
                "R_b2": float(sb2_s / sb2_fl) if (math.isfinite(sb2_s) and math.isfinite(sb2_fl) and sb2_fl > 0) else float("nan"),
                "dpi_lmax": dpi,
                "corr_unstable": corr_unstable,
                "dpi_flag": dpi_flag,
                "unstable": corr_unstable,
            }
    return rec


def run_point(label, model, b1, b2, sig_e, n_bins=None, max_npt=5, max_npt_tuples=500, n_skies=250, n_part=384,
              n_blocks=5, n_cov_per_block=30000, n_deriv_pairs_per_block=8000,
              seed=1000, include_t_exch=False, aa_pair=None,
              shapes=("local", "equilateral"), n_hmc=2):
    t0 = time.time()
    fwd, gfwd = (None, None) if aa_pair is None else aa_pair
    fl = estimate_fl_fisher_bf_smc(
        model, b1, b2, sig_e, n_skies=n_skies, n_part=n_part, shapes=shapes,
        n_hmc=n_hmc, n_leap=4, ess_target=0.55, use_flips=(fwd is None), seed=seed,
        forward_fn=fwd, grad_forward_fn=gfwd,
    )
    eta = math.sqrt(2.0) * abs(b2) * model["sigma_d"] / abs(b1)
    sig_g = math.sqrt((b1 * model["sigma_d"]) ** 2 + 2.0 * (b2 * model["sigma_d"] ** 2) ** 2)
    snr = sig_g / sig_e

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
    P_kurt = np.mean(pk**2, axis=0) / (2.0 * P_mean**2) - 1.0
    if model["N"] % 2 == 0:
        P_kurt[-1] = float(np.mean(pk[:, -1] ** 2) / (3.0 * P_mean[-1] ** 2) - 1.0)
    y_r = (g_k + er).ravel()
    c2 = float(np.var(y_r))
    c4 = float(np.mean(y_r**4) - 3.0 * c2**2)
    K_ps_pix = c4 / (2.0 * c2**2)

    rec = {
        "label": label, "N": model["N"], "k_f": model["k_f"], "k_max": model["k_max"],
        "sig_d": model["sigma_d"], "b1": b1, "b2": b2, "sig_e": sig_e,
        "eta": eta, "snr": snr, "n_bins": n_bins, "n_skies": n_skies, "n_part": n_part,
        "anti_aliased": aa_pair is not None,
        "K_ps_pixel": K_ps_pix, "K_ps_mode_max": float(np.max(P_kurt)),
        "wall_sec": 0.0,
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
        rec["shapes"][sh] = {
            "F_init_dpi_bound": initial_fnl_fisher(model, sh),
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
    _attach_summaries(
        rec, model, b1, b2, sig_e, n_bins=n_bins, max_npt=max_npt,
        include_t_exch=include_t_exch, max_npt_tuples=max_npt_tuples, n_blocks=n_blocks,
        n_cov_per_block=n_cov_per_block, n_deriv_pairs_per_block=n_deriv_pairs_per_block,
        seed=seed, fwd=fwd, shapes=shapes,
    )
    rec["wall_sec"] = float(time.time() - t0)
    return rec


def _fmt_line(rec, sh):
    sd = rec["shapes"][sh]
    sm = sd["summaries"]
    def g(k):
        if k not in sm:
            return " - "
        v = sm[k]
        flg = "†" if v.get("unstable") else ""
        return f"{v['R']:.2f}±{v['R_se_corr']:.2f}c/{v['R_se_tot']:.2f}t{flg}"
    se_pct = 100.0 * sd["sig_f_FL_se_sky"] / sd["sig_f_FL"]
    smc_pct = 100.0 * sd["sig_f_FL_se_smc"] / sd["sig_f_FL"]
    return (
        f"  [{sh:3s}] {rec['label']:18s} sigFL={sd['sig_f_FL']:.2e}(sky={se_pct:.1f}%,smc={smc_pct:.1f}%) "
        f"| PB={g('P+B')} | PBT={g('P+B+T')} | 5={g('P+B+T+5')} | OC3F={g('OC_3rd_full')} | OC4F={g('OC_4th_full')}"
    )


def _compute_pooled_N16_repeat(out):
    """Pool the 3 independent runs at identical N=16, k_max=0.40, eta=1.0, SNR=5
    (eta_scan, snr_scan, N_conv -> 700 total skies) to quantify replicate consistency."""
    reps = []
    for sec in ("eta_scan", "snr_scan", "N_conv"):
        for r in out.get(sec, []):
            if r["N"] == 16 and abs(r["eta"] - 1.0) < 0.05 and abs(r["snr"] - 5.0) < 0.15:
                reps.append((sec, r))
    if len(reps) < 2:
        return None
    total_skies = sum(r["n_skies"] for _, r in reps)
    pooled = {"n_reps": len(reps), "total_skies": total_skies, "labels": [r["label"] for _, r in reps], "shapes": {}}
    for sh in ("local", "equilateral"):
        # Sky-weighted average of F_fl (exact pooled Fisher across all 700 independent skies!)
        F_fl_pool = sum(r["n_skies"] * np.array(r["shapes"][sh]["F_fl"]) for _, r in reps) / float(total_skies)
        sig_fl_pool = _sig_f(F_fl_pool)
        # Pooled FL SE across the 3 independent runs
        fl_vals = [r["shapes"][sh]["sig_f_FL"] for _, r in reps]
        fl_ses = [r["shapes"][sh]["sig_f_FL_se_sky"] for _, r in reps]
        se_fl_pool = math.sqrt(sum((r["n_skies"] / total_skies) ** 2 * (se**2) for (_, r), se in zip(reps, fl_ses)))
        sum_info = {}
        for k in ("P+B", "P+B+T", "P+B+T_exch", "P+B+T+5", "P+B+T+5+6",
                  "OC_2nd_LO", "OC_2nd_full", "OC_3rd_LO", "OC_3rd_full", "OC_4th_full"):
            if not all((k in r["shapes"][sh]["summaries"] and "sig_f_se_mc" in r["shapes"][sh]["summaries"][k]) for _, r in reps):
                continue
            s_vals = [r["shapes"][sh]["summaries"][k]["sig_f"] for _, r in reps]
            s_ses = [r["shapes"][sh]["summaries"][k]["sig_f_se_mc"] for _, r in reps]
            r_vals = [r["shapes"][sh]["summaries"][k]["R"] for _, r in reps]
            s_mean = float(np.mean(s_vals))
            s_se_pool = float(math.sqrt(sum(v**2 for v in s_ses)) / len(reps))
            R_pool = s_mean / sig_fl_pool
            R_se_corr = R_pool * (s_se_pool / s_mean)
            R_se_tot = R_pool * math.sqrt((s_se_pool / s_mean) ** 2 + (se_fl_pool / sig_fl_pool) ** 2)
            sum_info[k] = {
                "sig_f_reps": s_vals, "sig_f_mean": s_mean, "sig_f_sd_reps": float(np.std(s_vals, ddof=1)),
                "sig_f_se_pooled": s_se_pool,
                "R_reps": r_vals, "R_pooled": R_pool, "R_se_corr": R_se_corr, "R_se_tot": R_se_tot,
            }
        pooled["shapes"][sh] = {
            "sig_f_FL_reps": fl_vals, "sig_f_FL_pooled": sig_fl_pool, "sig_f_FL_se_pooled": se_fl_pool,
            "summaries": sum_info,
        }
    return pooled


def main():
    t0 = time.time()
    summaries_only = "--summaries-only" in sys.argv
    os.makedirs(DATA_DIR, exist_ok=True)
    out_path = os.path.join(DATA_DIR, "exp3_1d_colored.json")
    if os.path.exists(out_path):
        out = json.load(open(out_path))
        print(f"Loaded {out_path} (summaries_only={summaries_only})")
    else:
        out = {"eta_scan": [], "snr_scan": [], "kmax_scan": [], "N_conv": [], "antialiased": []}

    def _find(section, lbl):
        for r in out[section]:
            if r["label"] == lbl:
                return r
        return None

    def _save():
        out["pooled_N16_eta1_SNR5"] = _compute_pooled_N16_repeat(out)
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    def _do_point(section, lbl, model, b1, b2, sig_e, n_bins=None, max_npt=5, max_npt_tuples=500,
                  n_skies=250, n_part=384, n_blocks=5, n_cov_b=30000, n_dp_b=8000,
                  seed=1000, include_t_exch=False, aa_pair=None, n_hmc=2):
        rec = _find(section, lbl)
        if rec is not None and summaries_only:
            fwd = None if aa_pair is None else aa_pair[0]
            _attach_summaries(
                rec, model, b1, b2, sig_e, n_bins=n_bins, max_npt=max_npt,
                include_t_exch=include_t_exch, max_npt_tuples=max_npt_tuples, n_blocks=n_blocks,
                n_cov_per_block=n_cov_b, n_deriv_pairs_per_block=n_dp_b,
                seed=seed, fwd=fwd,
            )
            _save()
            print(_fmt_line(rec, "local"))
            print(_fmt_line(rec, "equilateral"))
            return rec
        if rec is not None:
            return rec
        rec = run_point(
            lbl, model, b1, b2, sig_e, n_bins=n_bins, max_npt=max_npt, max_npt_tuples=max_npt_tuples,
            n_skies=n_skies, n_part=n_part, n_blocks=n_blocks, n_cov_per_block=n_cov_b,
            n_deriv_pairs_per_block=n_dp_b, seed=seed, include_t_exch=include_t_exch,
            aa_pair=aa_pair, n_hmc=n_hmc,
        )
        out[section].append(rec)
        _save()
        print(_fmt_line(rec, "local"))
        print(_fmt_line(rec, "equilateral"))
        return rec

    # (A) Nonlinearity scan at N=16, k_max=0.40, SNR=5 (exact 8 k-shells)
    print("=== (A) 1D Colored LambdaCDM: Nonlinearity Scan (N=16, exact 8 k-shells, k_max=0.40, SNR=5) ===")
    sd_04 = sigma_delta_3d(0.40)
    mod16 = build_grid_model(1, 16, k_max=0.40, sigma_delta_target=sd_04, spectrum="lcdm")
    for eta in [0.0, 0.25, 0.5, 0.75, 1.0, 1.5, 2.0]:
        b1 = 1.0
        b2 = eta * b1 / (math.sqrt(2.0) * sd_04)
        sig_e = math.sqrt((b1 * sd_04) ** 2 + 2.0 * (b2 * sd_04**2) ** 2) / 5.0
        _do_point("eta_scan", f"N16_eta{eta:.2f}", mod16, b1, b2, sig_e, seed=1000 + int(eta * 100))

    # (A2) SNR scan at eta=1.0, N=16 (exact 8 k-shells)
    print("\n=== (A2) 1D Colored LambdaCDM: SNR Scan (N=16, exact 8 k-shells, eta=1.0) ===")
    b1 = 1.0; b2 = 1.0 / (math.sqrt(2.0) * sd_04); sig_g = math.sqrt(2.0) * sd_04
    for snr in [2.0, 5.0, 10.0]:
        _do_point("snr_scan", f"N16_eta1_SNR{snr:.0f}", mod16, b1, b2, sig_g / snr,
                  n_part=384 if snr <= 5 else 640, seed=2000 + int(snr * 10))

    # (B) Physical R(k_max) scan at fixed tracer (b1=1, b2=1, sig_e=0.5, exact 8 k-shells)
    print("\n=== (B) Physical R(k_max) Scan (N=16, exact 8 k-shells, b1=1, b2=1, sig_e=0.5, z=0 LambdaCDM) ===")
    for kmax in [0.10, 0.14, 0.20, 0.30, 0.40, 0.50]:
        sd = sigma_delta_3d(kmax)
        mk = build_grid_model(1, 16, k_max=kmax, sigma_delta_target=sd, spectrum="lcdm")
        _do_point("kmax_scan", f"kmax_{kmax:.2f}", mk, 1.0, 1.0, 0.5, seed=3000 + int(kmax * 100))

    # (C) Grid-size convergence N in {8, 16, 32, 64} at exact k-shells (4, 8, 16, 32)
    print("\n=== (C) Grid-Size Convergence N in {8, 16, 32, 64} (eta=1.0, SNR=5, exact k-shells) ===")
    for N in [8, 16, 32, 64]:
        mN = build_grid_model(1, N, k_max=0.40, sigma_delta_target=sd_04, spectrum="lcdm")
        b1 = 1.0; b2 = 1.0 / (math.sqrt(2.0) * sd_04); sig_e = math.sqrt(2.0) * sd_04 / 5.0
        n_sk = 200 if N <= 32 else 80
        nc_b = 30000 if N <= 16 else 40000
        nd_b = 8000 if N <= 16 else 10000
        mx = 6 if N == 8 else (5 if N == 16 else (4 if N == 32 else 3))
        _do_point("N_conv", f"conv_N{N}", mN, b1, b2, sig_e, n_bins=None, max_npt=mx,
                  max_npt_tuples=500, n_skies=n_sk, n_cov_b=nc_b, n_dp_b=nd_b,
                  seed=4000 + N, include_t_exch=(N == 8))

    # (D) Anti-aliased sharp-k-filtered forward model (exact 8 k-shells)
    print("\n=== (D) Anti-Aliased Sharp-k-Filtered Forward Model Check (N=16, exact 8 k-shells, eta=1.0, SNR=5) ===")
    aa_fwd, aa_gfwd = _make_antialiased_forward(mod16, pad=2)
    gerr = _verify_aa_grad(aa_fwd, aa_gfwd, mod16)
    print(f"  AA gradient check rel_err = {gerr:.2e}")
    b1 = 1.0; b2 = 1.0 / (math.sqrt(2.0) * sd_04); sig_e = math.sqrt(2.0) * sd_04 / 5.0
    rec_aa = _do_point("antialiased", "N16_AA_eta1_SNR5", mod16, b1, b2, sig_e,
                       n_bins=None, max_npt=5, max_npt_tuples=500,
                       n_skies=200, n_cov_b=30000, n_dp_b=8000, seed=5000,
                       aa_pair=(aa_fwd, aa_gfwd), n_hmc=3)
    rec_aa["aa_grad_rel_err"] = gerr
    _save()

    # (E) 1D k-bin convergence scans (P+B, P+B+T, +T_exch, +5pt, +6pt, and OCs across n_bins up to exact shells)
    print("\n=== (E) 1D k-Bin Convergence Scans (N=16, N=32, N=64, and k_max=0.50) ===")
    def _run_bin_scan(tag, model, b1_v, b2_v, se_v, fl_ref_shapes, bin_cfgs, seed_base):
        rows = []
        for nb_req, mx, mx_tup, inc_tex, nc_b, nd_b in bin_cfgs:
            sp = build_summary_spec(
                model, n_bins=nb_req, max_npt=mx, include_oc=True,
                include_t_exch=inc_tex, max_npt_tuples=mx_tup,
            )
            sums = compute_summary_fishers_blocks(
                model, sp, b1_v, b2_v, se_v, shapes=("local", "equilateral"),
                n_blocks=5, n_cov_per_block=nc_b, n_deriv_pairs_per_block=nd_b,
                batch=10000, seed=seed_base + sp["n_bins"] * 17,
            )
            brow = {
                "n_bins_req": nb_req,
                "n_bins_actual": int(sp["n_bins"]),
                "exact_shells": bool(sp["n_bins"] == len(model["k_vals"])),
                "n_exact_shells": int(len(model["k_vals"])),
                "shapes": {},
            }
            for sh in ("local", "equilateral"):
                sf_fl = float(fl_ref_shapes[sh]["sig_f_FL"])
                se_sky = float(fl_ref_shapes[sh]["sig_f_FL_se_sky"])
                se_smc = float(fl_ref_shapes[sh].get("sig_f_FL_se_smc", 0.0))
                rel_fl = math.sqrt((se_sky / sf_fl) ** 2 + ((se_smc / sf_fl) ** 2 if math.isfinite(se_smc) else 0.0))
                brow["shapes"][sh] = {}
                for k, v in sums[sh].items():
                    ss = v["sig_f"]
                    Rv = float(ss / sf_fl) if (math.isfinite(ss) and sf_fl > 0) else float("nan")
                    rm = v["sig_f_rel_se_mc"]
                    brow["shapes"][sh][k] = {
                        "D": v["D"], "rank": v["rank"], "cond": v["cond"], "hartlap": v["hartlap"],
                        "n_cov_total": v["n_cov_total"], "n_deriv_total": v["n_deriv_total"],
                        "sig_f": ss, "sig_f_se_mc": v["sig_f_se_mc"], "sig_f_rel_se_mc": rm,
                        "R": Rv,
                        "R_se_corr": float(Rv * rm) if (math.isfinite(Rv) and math.isfinite(rm)) else float("nan"),
                        "R_se_fl": float(Rv * rel_fl) if math.isfinite(Rv) else float("nan"),
                        "R_se_tot": float(Rv * math.sqrt(rm**2 + rel_fl**2)) if (math.isfinite(Rv) and math.isfinite(rm)) else float("nan"),
                        "unstable": bool(v["unstable"]),
                    }
            rows.append(brow)
            sl = brow["shapes"]["local"]; se_s = brow["shapes"]["equilateral"]
            def _f(d, k):
                if k not in d: return "-"
                fl = "†" if d[k]["unstable"] else ""
                return f"{d[k]['R']:.2f}±{d[k]['R_se_corr']:.2f}{fl}"
            print(f"  [{tag:14s}] nb={brow['n_bins_actual']:2d}{' (ex)' if brow['exact_shells'] else '     '}: "
                  f"loc PB={_f(sl,'P+B')} PBT={_f(sl,'P+B+T')} 5={_f(sl,'P+B+T+5')} OC3F={_f(sl,'OC_3rd_full')} "
                  f"| eq PB={_f(se_s,'P+B')} PBT={_f(se_s,'P+B+T')} 5={_f(se_s,'P+B+T+5')} OC3F={_f(se_s,'OC_3rd_full')}")
        return rows

    bin_conv_1d = {}
    # (E1) 1D N=64, k_max=0.40, eta=1.0, SNR=5 (exact = 32 shells)
    rec64 = _find("N_conv", "conv_N64")
    m64 = build_grid_model(1, 64, k_max=0.40, sigma_delta_target=sd_04, spectrum="lcdm")
    b1_0 = 1.0; b2_0 = 1.0 / (math.sqrt(2.0) * sd_04); se_0 = math.sqrt(2.0) * sd_04 / 5.0
    bin_conv_1d["N64_eta1_SNR5"] = _run_bin_scan(
        "N64_eta1_SNR5", m64, b1_0, b2_0, se_0, rec64["shapes"],
        [
            (4,  6,  250, False, 30000, 8000),
            (6,  6,  900, False, 30000, 8000),
            (8,  5, 1100, False, 30000, 8000),
            (12, 4,  250, False, 35000, 8000),
            (16, 4,  250, False, 30000, 6000),
            (None, 3, 250, False, 40000, 10000),
        ],
        seed_base=5640,
    )
    out["bin_conv_1d"] = bin_conv_1d; _save()

    # (E2) 1D N=32, k_max=0.40, eta=1.0, SNR=5 (exact = 16 shells)
    rec32 = _find("N_conv", "conv_N32")
    m32 = build_grid_model(1, 32, k_max=0.40, sigma_delta_target=sd_04, spectrum="lcdm")
    bin_conv_1d["N32_eta1_SNR5"] = _run_bin_scan(
        "N32_eta1_SNR5", m32, b1_0, b2_0, se_0, rec32["shapes"],
        [
            (4,  5,  250, False, 30000, 8000),
            (6,  5,  500, False, 30000, 8000),
            (8,  5, 1100, False, 30000, 8000),
            (12, 4,  250, False, 35000, 8000),
            (None, 4, 250, False, 40000, 10000),
        ],
        seed_base=5320,
    )
    out["bin_conv_1d"] = bin_conv_1d; _save()

    # (E3) 1D N=16 pooled 700-sky (k_max=0.40, eta=1.0, SNR=5, exact = 8 shells)
    pooled16 = _compute_pooled_N16_repeat(out)
    fl_pool16 = {
        sh: {
            "sig_f_FL": pooled16["shapes"][sh]["sig_f_FL_pooled"],
            "sig_f_FL_se_sky": pooled16["shapes"][sh]["sig_f_FL_se_pooled"],
            "sig_f_FL_se_smc": 0.0,
        }
        for sh in ("local", "equilateral")
    }
    bin_conv_1d["N16_eta1_SNR5_pooled"] = _run_bin_scan(
        "N16_pooled", mod16, b1_0, b2_0, se_0, fl_pool16,
        [
            (4,  6, 1200, True, 30000, 8000),
            (6,  6, 1200, True, 30000, 8000),
            (None, 6, 1200, True, 30000, 8000),
        ],
        seed_base=5160,
    )
    out["bin_conv_1d"] = bin_conv_1d; _save()

    # (E4) 1D N=16 k_max=0.50 (b1=b2=1, sig_e=0.5, eta=1.83, SNR=5.4, exact = 8 shells)
    rec_k05 = _find("kmax_scan", "kmax_0.50")
    mk05 = build_grid_model(1, 16, k_max=0.50, sigma_delta_target=sigma_delta_3d(0.50), spectrum="lcdm")
    bin_conv_1d["N16_kmax0.50"] = _run_bin_scan(
        "N16_kmax0.50", mk05, 1.0, 1.0, 0.5, rec_k05["shapes"],
        [
            (4,  6, 1200, True, 30000, 8000),
            (6,  6, 1200, True, 30000, 8000),
            (None, 6, 1200, True, 30000, 8000),
        ],
        seed_base=5500,
    )
    out["bin_conv_1d"] = bin_conv_1d; _save()

    if "--ncov-check" in sys.argv:
        print("\n=== (F) 1D N=64 Exact 32-Shell N_cov Convergence Check (D=373) ===")
        sp32 = build_summary_spec(m64, n_bins=None, max_npt=3, include_oc=True, include_t_exch=False)
        sfl_l = rec64["shapes"]["local"]["sig_f_FL"]
        sfl_e = rec64["shapes"]["equilateral"]["sig_f_FL"]
        nc_rows = []
        for nc_b, nd_b in [(10000, 4000), (20000, 8000), (40000, 12000), (80000, 20000)]:
            res = compute_summary_fishers_blocks(
                m64, sp32, b1_0, b2_0, se_0, shapes=("local", "equilateral"),
                n_blocks=5, n_cov_per_block=nc_b, n_deriv_pairs_per_block=nd_b,
                batch=10000, seed=9100 + nc_b,
            )
            row = {"n_cov_total": 5 * nc_b, "n_deriv_total": 10 * nd_b}
            for k in ("P+B", "OC_3rd_full"):
                vl = res["local"][k]; ve = res["equilateral"][k]
                row[k] = {
                    "D": vl["D"], "hartlap": vl["hartlap"], "cond": vl["cond"],
                    "R_loc": vl["sig_f"] / sfl_l, "se_loc": vl["sig_f_se_mc"] / sfl_l,
                    "R_eq": ve["sig_f"] / sfl_e, "se_eq": ve["sig_f_se_mc"] / sfl_e,
                }
            nc_rows.append(row)
        out["ncov_conv_1d_N64"] = nc_rows
        _save()

    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
