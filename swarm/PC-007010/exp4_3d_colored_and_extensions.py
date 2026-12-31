"""Experiment 4: 3D Cubic Colored LambdaCDM Grids and Physics Extensions.

Computes marginalized field-level Fisher information F_FL (via independent-split U-statistic
BF-SMC with approximate-symmetry Jacobian-1 involution proposal T_S) and compares against
direct exact-spherical-k-shell (default n_bins=None) 3D correlators (P, P+B, P+B+T, P+B+T_exch)
and composite-operator correlators (OC_2nd_LO..OC_4th_full) on the EXACT SAME 3D modes,
marginalized over (b1, b2, sigma_eps), for both local and equilateral primordial non-Gaussianity
(f_NL^loc, f_NL^eq), with K=5-block antithetic CRN jackknife + repeated-seed Monte Carlo
uncertainties and explicit N_bin convergence scans on 4^3 and 5^3.

Usage:
  python3 exp4_3d_colored_and_extensions.py                   # full run
  python3 exp4_3d_colored_and_extensions.py --summaries-only  # recompute exact-shell & bin-conv 5-block CRN summaries
"""
import json, math, os, sys, time
import numpy as np
from cosmology import build_grid_model, initial_fnl_fisher, _fft_n, _ifft_n
from solvers import (
    estimate_fl_fisher_bf_smc, bf_smc_sample, hmc_mcmc_sample, pt_hmc_sample,
    laplace_and_is_scores, prior_is_scores, _scores_from_samples, _correlated_pairs,
)
from summaries import build_summary_spec, compute_summary_fishers_blocks


DATA_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")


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
        L = np.linalg.cholesky(0.5 * (F_fl + F_fl.T))
        Li = np.linalg.inv(L)
        return float(np.max(np.linalg.eigvalsh(Li @ (0.5 * (Fs + Fs.T)) @ Li.T)))
    except np.linalg.LinAlgError:
        return float("nan")


def make_f2_forward(model, alpha_f2=1.0):
    """Build exact 3D FFT-based 2LPT/SPT F_2[delta, delta] + local delta^2 forward model."""
    Ns = model["N_side"]
    k_f = model["k_f"]
    m1 = np.fft.fftfreq(Ns, d=1.0 / Ns)
    mx, my, mz = np.meshgrid(m1, m1, m1, indexing="ij")
    k_vec = [mx * k_f, my * k_f, mz * k_f]
    k2 = k_vec[0] ** 2 + k_vec[1] ** 2 + k_vec[2] ** 2
    inv_k2 = np.where(k2 > 0, 1.0 / np.where(k2 > 0, k2, 1.0), 0.0)
    var_d = model["sigma_d"] ** 2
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
        w_zm = w - np.mean(w, axis=-1, keepdims=True)
        out = b1 * w_zm + 2.0 * b2 * w_zm * da
        if alpha_f2 != 0.0:
            c = b1 * alpha_f2
            dk = _fft_n(da, model)
            adj = (10.0 / 7.0) * w_zm * da
            for i in range(3):
                psi_i = _ifft_n(-1j * k_vec[i] * inv_k2 * dk, model)
                grad_i = _ifft_n(1j * k_vec[i] * dk, model)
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


def _attach_3d_summaries(rec, model, b1, b2, sig_e, n_bins=None, max_npt=4, include_t_exch=False,
                         n_blocks=5, n_cov_per_block=30000, n_deriv_pairs_per_block=8000,
                         seed=6000, shapes=("local", "equilateral"), b_phi_map=None, fwd=None):
    spec = build_summary_spec(model, n_bins=n_bins, max_npt=max_npt, include_oc=True,
                              include_t_exch=include_t_exch, max_npt_tuples=250)
    rec["n_bins"] = int(spec["n_bins"])
    rec["n_exact_shells"] = int(len(model["k_vals"]))
    rec["exact_shells"] = bool(spec["n_bins"] == len(model["k_vals"]))
    sums = compute_summary_fishers_blocks(
        model, spec, b1, b2, sig_e, shapes=shapes, b_phi_map=b_phi_map,
        n_blocks=n_blocks, n_cov_per_block=n_cov_per_block,
        n_deriv_pairs_per_block=n_deriv_pairs_per_block,
        batch=5000, seed=seed, anti_aliased_fn=fwd,
    )
    for sh in shapes:
        sh_out = rec["shapes"][sh]
        F_fl = np.array(sh_out["F_fl"], dtype=np.float64)
        sf_fl = float(sh_out["sig_f_FL"])
        se_sky = float(sh_out["sig_f_FL_se_sky"])
        se_smc = float(sh_out.get("sig_f_FL_se_smc", 0.0))
        rel_fl = math.sqrt((se_sky / sf_fl) ** 2 + ((se_smc / sf_fl) ** 2 if math.isfinite(se_smc) else 0.0))
        sh_out["summaries"] = {}
        for k, sr in sums[sh].items():
            Fs = sr["F"]
            ss = sr["sig_f"]
            R_val = float(ss / sf_fl) if (math.isfinite(ss) and sf_fl > 0) else float("nan")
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
                "sig_f": ss, "sig_f_se_mc": sr["sig_f_se_mc"], "sig_f_rel_se_mc": rel_mc,
                "sig_f_blocks": sr["sig_f_blocks"], "sig_f_blocks_sd": sr["sig_f_blocks_sd"],
                "R": R_val, "R_plug": float(_sig_f(sr["F_plug"]) / sf_fl) if sf_fl > 0 else float("nan"),
                "R_se_corr": R_se_corr, "R_se_fl": R_se_fl, "R_se_tot": R_se_tot,
                "dpi_lmax": dpi,
                "corr_unstable": corr_unstable,
                "dpi_flag": dpi_flag,
                "unstable": corr_unstable,
            }
    return rec


def run_3d_point(label, model, b1, b2, sig_e, n_bins=None, max_npt=4, include_t_exch=False,
                 n_skies=80, n_part=384, n_blocks=5, n_cov_per_block=30000, n_deriv_pairs_per_block=8000,
                 seed=6000, shapes=("local", "equilateral"),
                 b_phi_map=None, fwd_pair=None, use_flips=True, n_hmc=2):
    t0 = time.time()
    fwd, gfwd = (None, None) if fwd_pair is None else fwd_pair
    fl = estimate_fl_fisher_bf_smc(
        model, b1, b2, sig_e, n_skies=n_skies, n_part=n_part, shapes=shapes,
        b_phi_map=b_phi_map, n_hmc=n_hmc, n_leap=4, ess_target=0.55, use_flips=use_flips, seed=seed,
        forward_fn=fwd, grad_forward_fn=gfwd,
    )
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
        "snr": snr, "n_bins": n_bins, "n_skies": n_skies, "n_part": n_part,
        "wall_sec": 0.0, "shapes": {},
    }
    for sh in shapes:
        F_fl = fl[sh]["F"]
        rec["shapes"][sh] = {
            "F_init_dpi_bound": initial_fnl_fisher(model, sh),
            "F_fl": F_fl.tolist(),
            "F_fl_plug": fl[sh]["F_plug"].tolist(),
            "F_comp": fl[sh]["F_comp"].tolist(),
            "sig_f_FL": _sig_f(F_fl),
            "sig_f_FL_se_sky": fl[sh]["sig_f_se_sky"],
            "sig_f_FL_se_smc": fl[sh]["sig_f_se_smc"],
            "logZ_split_rmse": fl[sh]["logZ_split_rmse"],
            "smc_stages": fl[sh]["mean_stages"],
            "smc_flip_acc": fl[sh]["mean_flip_acc"],
            "summaries": {},
        }
    _attach_3d_summaries(
        rec, model, b1, b2, sig_e, n_bins=n_bins, max_npt=max_npt, include_t_exch=include_t_exch,
        n_blocks=n_blocks, n_cov_per_block=n_cov_per_block,
        n_deriv_pairs_per_block=n_deriv_pairs_per_block,
        seed=seed, shapes=shapes, b_phi_map=b_phi_map, fwd=fwd,
    )
    rec["wall_sec"] = float(time.time() - t0)
    return rec


def _fmt(rec, sh):
    sd = rec["shapes"][sh]; sm = sd["summaries"]
    def g(k):
        if k not in sm: return " - "
        v = sm[k]; flg = "†" if v.get("unstable") else ""
        return f"{v['R']:.2f}±{v['R_se_corr']:.2f}c/{v['R_se_tot']:.2f}t{flg}"
    se_p = 100.0 * sd["sig_f_FL_se_sky"] / sd["sig_f_FL"]
    return (
        f"  [{sh:3s}] {rec['label']:18s} N={rec['N']:3d} eta={rec['eta_eff']:.2f} "
        f"| sigFL={sd['sig_f_FL']:.2e}(sky={se_p:.1f}%) "
        f"| PB={g('P+B')} | PBT={g('P+B+T')} | OC3F={g('OC_3rd_full')} | OC4F={g('OC_4th_full')}"
    )


def main():
    t0 = time.time()
    summaries_only = "--summaries-only" in sys.argv
    only_3d_pt = "--run-3d-pt" in sys.argv
    only_4c_pt = "--run-4c-pt" in sys.argv
    os.makedirs(DATA_DIR, exist_ok=True)
    out_path = os.path.join(DATA_DIR, "exp4_3d_colored.json")
    if os.path.exists(out_path):
        out = json.load(open(out_path))
        print(f"Loaded {out_path} (summaries_only={summaries_only})")
    else:
        out = {"baseline_3d": [], "grid_conv_3d": [], "bin_conv_3d": [], "scale_dep_bias": [],
               "nonlocal_f2": [], "method_check_3d": []}

    def _save():
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    def _find(section, lbl):
        for r in out[section]:
            if r["label"] == lbl:
                return r
        return None

    m4 = build_grid_model(3, 4, L=36.0, spectrum="lcdm")
    sd4 = m4["sigma_d"]
    print(f"3D 4^3 box: L={m4['L']:.1f} Mpc/h, k_f={m4['k_f']:.3f}, k_max={m4['k_max']:.3f}, sig_d={sd4:.4f}, unique_k={len(m4['k_vals'])}")

    # (A) 3D Baseline eta scan at SNR = 5 (exact 9 spherical k-shells)
    print("\n=== (A) 3D 4^3 Baseline LambdaCDM Nonlinearity Scan (SNR=5, exact 9 k-shells) ===")
    for eta in [0.0, 0.5, 1.0, 1.5]:
        lbl = f"3D_4c_eta{eta:.1f}"
        b1 = 1.0; b2 = eta * b1 / (math.sqrt(2.0) * sd4)
        sig_e = math.sqrt((b1 * sd4) ** 2 + 2.0 * (b2 * sd4**2) ** 2) / 5.0
        inc_tex = (abs(eta - 1.0) < 1e-6)
        rec = _find("baseline_3d", lbl)
        if rec is not None and summaries_only:
            _attach_3d_summaries(rec, m4, b1, b2, sig_e, n_bins=None, max_npt=4, include_t_exch=inc_tex,
                                 n_blocks=5, n_cov_per_block=30000, n_deriv_pairs_per_block=8000,
                                 seed=6000 + int(eta * 100))
        elif rec is None:
            rec = run_3d_point(lbl, m4, b1, b2, sig_e, n_bins=None, max_npt=4, include_t_exch=inc_tex,
                               n_skies=80 if eta != 1.0 else 120, n_part=384,
                               n_blocks=5, n_cov_per_block=30000, n_deriv_pairs_per_block=8000,
                               seed=6000 + int(eta * 100))
            out["baseline_3d"].append(rec)
        _save()
        print(_fmt(rec, "local"))
        print(_fmt(rec, "equilateral"))

    # (B1) 3D Grid Convergence: N_side = 3, 4, 5 (exact spherical k-shells: 3, 9, 9)
    print("\n=== (B1) 3D Grid-Size Convergence (N_side = 3, 4, 5; eta=1.0, SNR=5, exact k-shells) ===")
    for Ns in [3, 4, 5]:
        lbl = f"3D_N{Ns}c_eta1.0"
        if Ns == 4:
            rec = dict(out["baseline_3d"][2])
            rec["label"] = lbl
            existing = _find("grid_conv_3d", lbl)
            if existing is not None:
                out["grid_conv_3d"][out["grid_conv_3d"].index(existing)] = rec
            else:
                out["grid_conv_3d"].append(rec)
            _save()
            print(_fmt(rec, "local"))
            print(_fmt(rec, "equilateral"))
            continue
        L_ns = math.pi * Ns / 0.35
        mN = build_grid_model(3, Ns, L=L_ns, spectrum="lcdm")
        sdN = mN["sigma_d"]
        b1 = 1.0; b2 = 1.0 / (math.sqrt(2.0) * sdN); sig_e = math.sqrt(2.0) * sdN / 5.0
        nc_b = 30000
        nd_b = 8000
        rec = _find("grid_conv_3d", lbl)
        if rec is not None and summaries_only:
            _attach_3d_summaries(rec, mN, b1, b2, sig_e, n_bins=None, max_npt=4,
                                 n_blocks=5, n_cov_per_block=nc_b, n_deriv_pairs_per_block=nd_b,
                                 seed=7000 + Ns)
        elif rec is None:
            rec = run_3d_point(lbl, mN, b1, b2, sig_e, n_bins=None, max_npt=4,
                               n_skies=100 if Ns == 3 else 25, n_part=384,
                               n_blocks=5, n_cov_per_block=nc_b, n_deriv_pairs_per_block=nd_b,
                               seed=7000 + Ns)
            out["grid_conv_3d"].append(rec)
        _save()
        print(_fmt(rec, "local"))
        print(_fmt(rec, "equilateral"))

    # (B2) Binning convergence on 3D 4^3 (n_bins = 3, 4, 5, 6, 8, 9 [exact shells]) and 5^3 (4, 6, 9 [exact])
    if not only_3d_pt and not only_4c_pt:
        print("\n=== (B2) 3D Binning Convergence on 4^3 (eta=1.0, SNR=5, n_bins=3,4,5,6,8,9 [exact]) ===")
        b1 = 1.0; b2 = 1.0 / (math.sqrt(2.0) * sd4); sig_e = math.sqrt(2.0) * sd4 / 5.0
        fl_ref = out["baseline_3d"][2]["shapes"]
        new_bin_conv = []
        for nb in [3, 4, 5, 6, 8, 9]:
            inc_tex = nb in (4, 6, 9)
            spec = build_summary_spec(m4, n_bins=None if nb == 9 else nb, max_npt=4, include_oc=True,
                                      include_t_exch=inc_tex)
            sums = compute_summary_fishers_blocks(
                m4, spec, b1, b2, sig_e, shapes=("local", "equilateral"),
                n_blocks=5, n_cov_per_block=25000, n_deriv_pairs_per_block=6000,
                batch=5000, seed=7500 + nb * 10,
            )
            b_rec = {
                "n_bins_req": nb,
                "n_bins_actual": int(spec["n_bins"]),
                "exact_shells": bool(spec["n_bins"] == len(m4["k_vals"])),
                "n_exact_shells": int(len(m4["k_vals"])),
                "shapes": {},
            }
            for sh in ("local", "equilateral"):
                sf_fl = fl_ref[sh]["sig_f_FL"]
                rel_fl = fl_ref[sh]["sig_f_FL_se_sky"] / sf_fl
                b_rec["shapes"][sh] = {}
                for k, v in sums[sh].items():
                    Rv = float(v["sig_f"] / sf_fl) if math.isfinite(v["sig_f"]) else float("nan")
                    rm = v["sig_f_rel_se_mc"]
                    b_rec["shapes"][sh][k] = {
                        "D": v["D"], "rank": v["rank"], "cond": v["cond"], "hartlap": v["hartlap"],
                        "R": Rv,
                        "R_se_corr": float(Rv * rm) if (math.isfinite(Rv) and math.isfinite(rm)) else float("nan"),
                        "R_se_fl": float(Rv * rel_fl) if math.isfinite(Rv) else float("nan"),
                        "R_se_tot": float(Rv * math.sqrt(rm**2 + rel_fl**2)) if (math.isfinite(Rv) and math.isfinite(rm)) else float("nan"),
                        "sig_f_rel_se_mc": rm,
                        "unstable": bool(v["unstable"]),
                    }
            new_bin_conv.append(b_rec)
            sl = b_rec["shapes"]["local"]; se = b_rec["shapes"]["equilateral"]
            tex_s = f" Tex={sl['P+B+T_exch']['R']:.2f}/{se['P+B+T_exch']['R']:.2f}" if "P+B+T_exch" in sl else ""
            print(f"  4^3 n_bins={spec['n_bins']}{' (ex)' if b_rec['exact_shells'] else '     '}: "
                  f"loc PB={sl['P+B']['R']:.2f}±{sl['P+B']['R_se_corr']:.2f} PBT={sl['P+B+T']['R']:.2f}±{sl['P+B+T']['R_se_corr']:.2f} OC3F={sl['OC_3rd_full']['R']:.2f}±{sl['OC_3rd_full']['R_se_corr']:.2f} "
                  f"| eq PB={se['P+B']['R']:.2f}±{se['P+B']['R_se_corr']:.2f} PBT={se['P+B+T']['R']:.2f}±{se['P+B+T']['R_se_corr']:.2f} OC3F={se['OC_3rd_full']['R']:.2f}±{se['OC_3rd_full']['R_se_corr']:.2f}{tex_s}")
        out["bin_conv_3d"] = new_bin_conv
        _save()

        # Also check 3D 5^3 binning convergence (n_bins = 4, 6, 9 [exact shells])
        print("\n=== (B3) 3D Binning Convergence on 5^3 (eta=1.0, SNR=5, n_bins=4,6,9 [exact]) ===")
        L5 = math.pi * 5 / 0.35
        m5 = build_grid_model(3, 5, L=L5, spectrum="lcdm")
        sd5 = m5["sigma_d"]
        b1_5 = 1.0; b2_5 = 1.0 / (math.sqrt(2.0) * sd5); se_5 = math.sqrt(2.0) * sd5 / 5.0
        rec5 = _find("grid_conv_3d", "3D_N5c_eta1.0")
        fl_ref5 = rec5["shapes"]
        bin_conv_5c = []
        for nb in [4, 6, 9]:
            spec = build_summary_spec(m5, n_bins=None if nb == 9 else nb, max_npt=4, include_oc=True, include_t_exch=False)
            sums = compute_summary_fishers_blocks(
                m5, spec, b1_5, b2_5, se_5, shapes=("local", "equilateral"),
                n_blocks=5, n_cov_per_block=25000, n_deriv_pairs_per_block=6000,
                batch=5000, seed=7800 + nb * 10,
            )
            b_rec = {
                "n_bins_req": nb,
                "n_bins_actual": int(spec["n_bins"]),
                "exact_shells": bool(spec["n_bins"] == len(m5["k_vals"])),
                "n_exact_shells": int(len(m5["k_vals"])),
                "shapes": {},
            }
            for sh in ("local", "equilateral"):
                sf_fl = fl_ref5[sh]["sig_f_FL"]
                rel_fl = fl_ref5[sh]["sig_f_FL_se_sky"] / sf_fl
                b_rec["shapes"][sh] = {}
                for k, v in sums[sh].items():
                    Rv = float(v["sig_f"] / sf_fl) if math.isfinite(v["sig_f"]) else float("nan")
                    rm = v["sig_f_rel_se_mc"]
                    b_rec["shapes"][sh][k] = {
                        "D": v["D"], "rank": v["rank"], "cond": v["cond"], "hartlap": v["hartlap"],
                        "R": Rv,
                        "R_se_corr": float(Rv * rm) if (math.isfinite(Rv) and math.isfinite(rm)) else float("nan"),
                        "R_se_fl": float(Rv * rel_fl) if math.isfinite(Rv) else float("nan"),
                        "R_se_tot": float(Rv * math.sqrt(rm**2 + rel_fl**2)) if (math.isfinite(Rv) and math.isfinite(rm)) else float("nan"),
                        "sig_f_rel_se_mc": rm,
                        "unstable": bool(v["unstable"]),
                    }
            bin_conv_5c.append(b_rec)
            sl = b_rec["shapes"]["local"]; se = b_rec["shapes"]["equilateral"]
            print(f"  5^3 n_bins={spec['n_bins']}{' (ex)' if b_rec['exact_shells'] else '     '}: "
                  f"loc PB={sl['P+B']['R']:.2f}±{sl['P+B']['R_se_corr']:.2f} PBT={sl['P+B+T']['R']:.2f}±{sl['P+B+T']['R_se_corr']:.2f} OC3F={sl['OC_3rd_full']['R']:.2f}±{sl['OC_3rd_full']['R_se_corr']:.2f} "
                  f"| eq PB={se['P+B']['R']:.2f}±{se['P+B']['R_se_corr']:.2f} PBT={se['P+B+T']['R']:.2f}±{se['P+B+T']['R_se_corr']:.2f} OC3F={se['OC_3rd_full']['R']:.2f}±{se['OC_3rd_full']['R_se_corr']:.2f}")
        out["bin_conv_3d_5c"] = bin_conv_5c
        _save()

    # (C) Physics Extension 1: Halo b1=2, b2=2 + Scale-Dependent Bias b_phi=3.372 (exact 9 k-shells)
    print("\n=== (C) 3D Extension 1: Halo b1=2.0, b2=2.0 + Scale-Dependent Bias b_phi=3.372 (exact 9 k-shells) ===")
    delta_c = 1.686
    b1_h = 2.0; b2_h = 2.0; b_phi = 2.0 * delta_c * (b1_h - 1.0)
    sig_gh = math.sqrt((b1_h * sd4) ** 2 + 2.0 * (b2_h * sd4**2) ** 2)
    sig_eh = sig_gh / 5.0
    for tag, bp_map in [("halo_no_bphi", None), ("halo_with_bphi", {"local": b_phi})]:
        shs = ("local", "equilateral") if bp_map is None else ("local",)
        rec = _find("scale_dep_bias", tag)
        if rec is not None and summaries_only:
            _attach_3d_summaries(rec, m4, b1_h, b2_h, sig_eh, n_bins=None, max_npt=4,
                                 n_blocks=5, n_cov_per_block=30000, n_deriv_pairs_per_block=8000,
                                 seed=8000 + (0 if bp_map is None else 100), shapes=shs, b_phi_map=bp_map)
        elif rec is None:
            rec = run_3d_point(tag, m4, b1_h, b2_h, sig_eh, n_bins=None, max_npt=4,
                               n_skies=90, n_part=384, n_blocks=5, n_cov_per_block=30000,
                               n_deriv_pairs_per_block=8000,
                               seed=8000 + (0 if bp_map is None else 100), shapes=shs, b_phi_map=bp_map)
            out["scale_dep_bias"].append(rec)
        _save()
        for sh in shs:
            print(_fmt(rec, sh))

    # (D) F2 gradient check (and optional --with-f2)
    gerr = verify_f2_grad(m4, alpha_f2=1.0)
    print(f"\n=== (D) 3D F2 adjoint gradient check rel_err = {gerr:.2e} ===")
    if "--with-f2" in sys.argv:
        f2_pair = make_f2_forward(m4, alpha_f2=1.0)
        rec_f2 = run_3d_point("3D_4c_F2_b2_1.0", m4, 1.0, 1.0, math.sqrt((1.0 * sd4)**2 + 2.0 * (1.0 * sd4**2)**2) / 5.0,
                              n_bins=4, max_npt=4, n_skies=40, n_part=256, n_blocks=5,
                              n_cov_per_block=12000, n_deriv_pairs_per_block=5000,
                              seed=8500, fwd_pair=f2_pair, use_flips=False, n_hmc=2)
        rec_f2["f2_grad_rel_err"] = gerr
        out["nonlocal_f2"].append(rec_f2)
        _save()

    # (E) 3D Method Cross-Check on N=4^3=64, eta=1.0, SNR=5 (R=25) with independent 4-chain flip-free PT-HMC
    if only_4c_pt or (not summaries_only and not only_3d_pt and not out.get("method_check_3d")):
        print("\n=== (E) 3D 4^3=64 Independent Flip-Free 4-Chain PT-HMC Method Cross-Check (eta=1.0, SNR=5, R=25) ===")
        rng = np.random.default_rng(9001)
        b1 = 1.0; b2 = 1.0 / (math.sqrt(2.0) * sd4); sig_e = math.sqrt(2.0) * sd4 / 5.0
        R4 = 25
        skies = []
        for _ in range(R4):
            dt = rng.standard_normal((1, m4["d_dim"])) @ m4["L_mat"].T
            gt = b1 * dt + b2 * (dt**2 - sd4**2); gt -= np.mean(gt, axis=-1, keepdims=True)
            er = rng.standard_normal((1, m4["N"])); er = (er - np.mean(er, axis=-1, keepdims=True)) * sig_e
            skies.append((gt + er)[0])
        nbrs = _correlated_pairs(m4["Pinv"])
        shs = ("local", "equilateral")
        m_list = ["laplace_map", "laplace_is", "prior_is", "std_hmc", "bf_smc", "bf_smc_1024", "pt_hmc"]
        s_ch = {m: {s: np.zeros((4 if m == "pt_hmc" else 2, R4, 4)) for s in shs} for m in m_list}
        ess_l, ess_p, neg_h, lz_l, lz_lm, lz_p, lz_s, lz_d, faccs = [], [], [], [], [], [], [], [], []
        lz_pt, lz_pt_v, sw4 = [], [], []
        tm = {m: 0.0 for m in m_list}
        for r, y_zm in enumerate(skies):
            t1 = time.time()
            sm1, si1, llap, ll1, el, nn = laplace_and_is_scores(y_zm, b1, b2, sig_e, m4, n_is=2048, df_t=5.0, shapes=shs, rng=rng)
            _, si2, _, _, _, _ = laplace_and_is_scores(y_zm, b1, b2, sig_e, m4, n_is=2048, df_t=5.0, shapes=shs, rng=rng)
            tm["laplace_is"] += time.time() - t1
            ess_l.append(el); neg_h.append(nn); lz_l.append(ll1); lz_lm.append(llap)
            for s in shs:
                s_ch["laplace_map"][s][0, r] = sm1[s]; s_ch["laplace_map"][s][1, r] = sm1[s]
                s_ch["laplace_is"][s][0, r] = si1[s]; s_ch["laplace_is"][s][1, r] = si2[s]

            t1 = time.time()
            p1, lp1, ep = prior_is_scores(y_zm, b1, b2, sig_e, m4, n_is=8192, shapes=shs, rng=rng)
            p2, _, _ = prior_is_scores(y_zm, b1, b2, sig_e, m4, n_is=8192, shapes=shs, rng=rng)
            tm["prior_is"] += time.time() - t1
            ess_p.append(ep); lz_p.append(lp1)
            for s in shs: s_ch["prior_is"][s][0, r] = p1[s]; s_ch["prior_is"][s][1, r] = p2[s]

            t1 = time.time()
            sm_st, _ = hmc_mcmc_sample(y_zm, b1, b2, sig_e, m4, n_chains=2, n_burn=200, n_steps=400, n_leap=4,
                                       use_flips=False, init_mode="map", rng=rng)
            tm["std_hmc"] += time.time() - t1
            c1 = _scores_from_samples(sm_st[:, 0, :], y_zm, b1, b2, sig_e, m4, shs)
            c2 = _scores_from_samples(sm_st[:, 1, :], y_zm, b1, b2, sig_e, m4, shs)
            for s in shs: s_ch["std_hmc"][s][0, r] = np.mean(c1[s], 0); s_ch["std_hmc"][s][1, r] = np.mean(c2[s], 0)

            t1 = time.time()
            d1, z1, dg1 = bf_smc_sample(y_zm, b1, b2, sig_e, m4, n_part=384, ess_target=0.55, n_hmc=2, n_leap=4, use_flips=True, rng=rng, nbrs=nbrs)
            d2, z2, dg2 = bf_smc_sample(y_zm, b1, b2, sig_e, m4, n_part=384, ess_target=0.55, n_hmc=2, n_leap=4, use_flips=True, rng=rng, nbrs=nbrs)
            tm["bf_smc"] += time.time() - t1
            lz_s.append(0.5 * (z1 + z2)); lz_d.append((z1 - z2) ** 2); faccs.append(0.5 * (dg1["flip_acc"] + dg2["flip_acc"]))
            c1 = _scores_from_samples(d1, y_zm, b1, b2, sig_e, m4, shs)
            c2 = _scores_from_samples(d2, y_zm, b1, b2, sig_e, m4, shs)
            for s in shs: s_ch["bf_smc"][s][0, r] = np.mean(c1[s], 0); s_ch["bf_smc"][s][1, r] = np.mean(c2[s], 0)

            t1 = time.time()
            d1, _, _ = bf_smc_sample(y_zm, b1, b2, sig_e, m4, n_part=1024, ess_target=0.55, n_hmc=2, n_leap=4, use_flips=True, rng=rng, nbrs=nbrs)
            d2, _, _ = bf_smc_sample(y_zm, b1, b2, sig_e, m4, n_part=1024, ess_target=0.55, n_hmc=2, n_leap=4, use_flips=True, rng=rng, nbrs=nbrs)
            tm["bf_smc_1024"] += time.time() - t1
            c1 = _scores_from_samples(d1, y_zm, b1, b2, sig_e, m4, shs)
            c2 = _scores_from_samples(d2, y_zm, b1, b2, sig_e, m4, shs)
            for s in shs: s_ch["bf_smc_1024"][s][0, r] = np.mean(c1[s], 0); s_ch["bf_smc_1024"][s][1, r] = np.mean(c2[s], 0)

            t1 = time.time()
            s_pt, z_pt, d_pt = pt_hmc_sample(y_zm, b1, b2, sig_e, m4, n_chains=4, n_temps=32, n_burn=400, n_steps=1600, n_leap=4, beta_min=5e-4, rng=rng)
            tm["pt_hmc"] += time.time() - t1
            lz_pt.append(float(np.mean(z_pt))); lz_pt_v.append(float(np.var(z_pt, ddof=1))); sw4.append(d_pt["swap_acc"])
            for ci in range(4):
                cc = _scores_from_samples(s_pt[:, ci, :], y_zm, b1, b2, sig_e, m4, shs)
                for s in shs: s_ch["pt_hmc"][s][ci, r] = np.mean(cc[s], 0)

        def _ustat4(S):
            C = S.shape[0]; Ss = np.sum(S, 0)
            F = ((Ss.T @ Ss) / R4 - sum((S[c].T @ S[c]) / R4 for c in range(C))) / (C * (C - 1.0))
            return 0.5 * (F + F.T)

        lz_pt_a = np.array(lz_pt)
        mc3 = {"R": R4, "primary_ref": "pt_hmc",
               "pt_swap_acc": float(np.mean(sw4)),
               "pt_lz_split_rmse": float(math.sqrt(np.mean(lz_pt_v))),
               "ess_lap_med": float(np.median(ess_l)), "ess_pri_med": float(np.median(ess_p)),
               "frac_neg_hess": float(np.mean(np.array(neg_h) > 0)),
               "lz_lap_bias": float(np.mean(np.array(lz_l) - lz_pt_a)),
               "lz_map_bias": float(np.mean(np.array(lz_lm) - lz_pt_a)),
               "lz_pri_bias": float(np.mean(np.array(lz_p) - lz_pt_a)),
               "lz_smc_bias_vs_pt": float(np.mean(np.array(lz_s) - lz_pt_a)),
               "lz_smc_rmse_vs_pt": float(np.sqrt(np.mean((np.array(lz_s) - lz_pt_a) ** 2))),
               "smc_lz_split_rmse": float(math.sqrt(np.mean(lz_d)) / math.sqrt(2.0)),
               "smc_flip_acc": float(np.mean(faccs)), "methods": {}}
        print(f"  PT-HMC(4ch, swap={mc3['pt_swap_acc']:.3f}, lz_sp={mc3['pt_lz_split_rmse']:.3f}) | "
              f"dlnZ vs PT: bf_smc={mc3['lz_smc_bias_vs_pt']:+.3f}(rmse={mc3['lz_smc_rmse_vs_pt']:.3f}), lap_is={mc3['lz_lap_bias']:+.2f}, map={mc3['lz_map_bias']:+.2f}, pri={mc3['lz_pri_bias']:+.2f}")
        for m in m_list:
            md = {"wall_sec": float(tm[m]), "shapes": {}}
            for s in shs:
                F = _ustat4(s_ch[m][s]); Fr = _ustat4(s_ch["pt_hmc"][s])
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
        _save()

    # (F) Independent flip-free 4-chain PT-HMC ground-truth validation on 3D 3^3 = 27 (eta=1.0, SNR=5, R=40)
    if "--run-3d-pt" in sys.argv or (not summaries_only and not only_4c_pt and not out.get("method_check_3d_3c_pt")):
        print("\n=== (F) 3D 3^3=27 Independent Flip-Free 4-Chain PT-HMC Cross-Check (eta=1.0, SNR=5, R=40) ===")
        L3 = math.pi * 3 / 0.35
        m3 = build_grid_model(3, 3, L=L3, spectrum="lcdm")
        sd3 = m3["sigma_d"]
        b1_3 = 1.0; b2_3 = 1.0 / (math.sqrt(2.0) * sd3); sig_e_3 = math.sqrt(2.0) * sd3 / 5.0
        R3 = 40
        rng3 = np.random.default_rng(9301)
        skies3 = []
        for _ in range(R3):
            dt = rng3.standard_normal((1, m3["d_dim"])) @ m3["L_mat"].T
            gt = b1_3 * dt + b2_3 * (dt**2 - sd3**2); gt -= np.mean(gt, axis=-1, keepdims=True)
            er = rng3.standard_normal((1, m3["N"])); er = (er - np.mean(er, axis=-1, keepdims=True)) * sig_e_3
            skies3.append((gt + er)[0])
        nbrs3 = _correlated_pairs(m3["Pinv"])
        shs = ("local", "equilateral")
        m_list3 = ["laplace_map", "laplace_is", "std_hmc", "bf_smc", "bf_smc_1024", "pt_hmc"]
        s_ch = {m: {s: np.zeros((4 if m == "pt_hmc" else 2, R3, 4)) for s in shs} for m in m_list3}
        tm3 = {m: 0.0 for m in m_list3}
        lz_pt, lz_pt_v, lz_sm, lz_sm_d, lz_li, lz_lm = [], [], [], [], [], []
        sw3, fa3 = [], []
        for r, y_zm in enumerate(skies3):
            t1 = time.time()
            sm1, si1, llap, ll1, _, _ = laplace_and_is_scores(y_zm, b1_3, b2_3, sig_e_3, m3, n_is=2048, df_t=5.0, shapes=shs, rng=rng3)
            _, si2, _, _, _, _ = laplace_and_is_scores(y_zm, b1_3, b2_3, sig_e_3, m3, n_is=2048, df_t=5.0, shapes=shs, rng=rng3)
            tm3["laplace_is"] += time.time() - t1
            lz_li.append(ll1); lz_lm.append(llap)
            for s in shs:
                s_ch["laplace_map"][s][0, r] = sm1[s]; s_ch["laplace_map"][s][1, r] = sm1[s]
                s_ch["laplace_is"][s][0, r] = si1[s]; s_ch["laplace_is"][s][1, r] = si2[s]

            t1 = time.time()
            sm_st, _ = hmc_mcmc_sample(y_zm, b1_3, b2_3, sig_e_3, m3, n_chains=2, n_burn=200, n_steps=400, n_leap=4,
                                       use_flips=False, init_mode="map", rng=rng3)
            tm3["std_hmc"] += time.time() - t1
            c1 = _scores_from_samples(sm_st[:, 0, :], y_zm, b1_3, b2_3, sig_e_3, m3, shs)
            c2 = _scores_from_samples(sm_st[:, 1, :], y_zm, b1_3, b2_3, sig_e_3, m3, shs)
            for s in shs: s_ch["std_hmc"][s][0, r] = np.mean(c1[s], 0); s_ch["std_hmc"][s][1, r] = np.mean(c2[s], 0)

            t1 = time.time()
            d1, z1, dg1 = bf_smc_sample(y_zm, b1_3, b2_3, sig_e_3, m3, n_part=384, ess_target=0.55, n_hmc=2, n_leap=4, use_flips=True, rng=rng3, nbrs=nbrs3)
            d2, z2, dg2 = bf_smc_sample(y_zm, b1_3, b2_3, sig_e_3, m3, n_part=384, ess_target=0.55, n_hmc=2, n_leap=4, use_flips=True, rng=rng3, nbrs=nbrs3)
            tm3["bf_smc"] += time.time() - t1
            lz_sm.append(0.5 * (z1 + z2)); lz_sm_d.append((z1 - z2) ** 2); fa3.append(0.5 * (dg1["flip_acc"] + dg2["flip_acc"]))
            c1 = _scores_from_samples(d1, y_zm, b1_3, b2_3, sig_e_3, m3, shs)
            c2 = _scores_from_samples(d2, y_zm, b1_3, b2_3, sig_e_3, m3, shs)
            for s in shs: s_ch["bf_smc"][s][0, r] = np.mean(c1[s], 0); s_ch["bf_smc"][s][1, r] = np.mean(c2[s], 0)

            t1 = time.time()
            d1, _, _ = bf_smc_sample(y_zm, b1_3, b2_3, sig_e_3, m3, n_part=1024, ess_target=0.55, n_hmc=2, n_leap=4, use_flips=True, rng=rng3, nbrs=nbrs3)
            d2, _, _ = bf_smc_sample(y_zm, b1_3, b2_3, sig_e_3, m3, n_part=1024, ess_target=0.55, n_hmc=2, n_leap=4, use_flips=True, rng=rng3, nbrs=nbrs3)
            tm3["bf_smc_1024"] += time.time() - t1
            c1 = _scores_from_samples(d1, y_zm, b1_3, b2_3, sig_e_3, m3, shs)
            c2 = _scores_from_samples(d2, y_zm, b1_3, b2_3, sig_e_3, m3, shs)
            for s in shs: s_ch["bf_smc_1024"][s][0, r] = np.mean(c1[s], 0); s_ch["bf_smc_1024"][s][1, r] = np.mean(c2[s], 0)

            t1 = time.time()
            s_pt, z_pt, d_pt = pt_hmc_sample(y_zm, b1_3, b2_3, sig_e_3, m3, n_chains=4, n_temps=24, n_burn=400, n_steps=1800, n_leap=4, beta_min=1e-3, rng=rng3)
            tm3["pt_hmc"] += time.time() - t1
            lz_pt.append(float(np.mean(z_pt))); lz_pt_v.append(float(np.var(z_pt, ddof=1))); sw3.append(d_pt["swap_acc"])
            for ci in range(4):
                cc = _scores_from_samples(s_pt[:, ci, :], y_zm, b1_3, b2_3, sig_e_3, m3, shs)
                for s in shs: s_ch["pt_hmc"][s][ci, r] = np.mean(cc[s], 0)

        def _ustat(S):
            C = S.shape[0]; Ss = np.sum(S, 0)
            F = ((Ss.T @ Ss) / R3 - sum((S[c].T @ S[c]) / R3 for c in range(C))) / (C * (C - 1.0))
            return 0.5 * (F + F.T)

        lz_pt_a = np.array(lz_pt)
        mc3c = {
            "N_side": 3, "N": 27, "R": R3, "primary_ref": "pt_hmc",
            "pt_swap_acc": float(np.mean(sw3)),
            "pt_lz_split_rmse": float(math.sqrt(np.mean(lz_pt_v))),
            "bf_smc_flip_acc": float(np.mean(fa3)),
            "bf_smc_lz_split_rmse": float(math.sqrt(np.mean(lz_sm_d)) / math.sqrt(2.0)),
            "bf_smc_lz_bias_vs_pt": float(np.mean(np.array(lz_sm) - lz_pt_a)),
            "bf_smc_lz_rmse_vs_pt": float(np.sqrt(np.mean((np.array(lz_sm) - lz_pt_a) ** 2))),
            "lap_is_lz_bias_vs_pt": float(np.mean(np.array(lz_li) - lz_pt_a)),
            "lap_map_lz_bias_vs_pt": float(np.mean(np.array(lz_lm) - lz_pt_a)),
            "methods": {},
        }
        print(f"  PT-HMC(4ch, swap={mc3c['pt_swap_acc']:.3f}, lz_sp={mc3c['pt_lz_split_rmse']:.3f}) | "
              f"BF-SMC dlnZ vs PT={mc3c['bf_smc_lz_bias_vs_pt']:+.3f} (rmse={mc3c['bf_smc_lz_rmse_vs_pt']:.3f}), lap_is={mc3c['lap_is_lz_bias_vs_pt']:+.2f}")
        for m in m_list3:
            md = {"wall_sec": float(tm3[m]), "shapes": {}}
            for s in shs:
                F = _ustat(s_ch[m][s]); Fr = _ustat(s_ch["pt_hmc"][s])
                dr = np.sqrt(np.maximum(np.diag(Fr), 1e-30))
                sf = _sig_f(F); sfr = _sig_f(Fr)
                md["shapes"][s] = {
                    "sig_f": sf, "sig_f_ratio_ref": float(sf / sfr) if math.isfinite(sf) else float("nan"),
                    "rel_F_fro_err": float(np.linalg.norm((F - Fr) / np.outer(dr, dr))),
                }
            mc3c["methods"][m] = md
            print(f"    {m:11s} [{tm3[m]:5.1f}s] | loc sig/ref={md['shapes']['local']['sig_f_ratio_ref']:.3f} Fro={md['shapes']['local']['rel_F_fro_err']:.3f} "
                  f"| eq sig/ref={md['shapes']['equilateral']['sig_f_ratio_ref']:.3f} Fro={md['shapes']['equilateral']['rel_F_fro_err']:.3f}")
        out["method_check_3d_3c_pt"] = mc3c
        _save()

    if "--ncov-check" in sys.argv:
        run_ncov_check_3d(out, out_path, m4, sd4)

    print(f"\nSaved {out_path} in {time.time()-t0:.1f}s")


def run_ncov_check_3d(out, out_path, m4, sd4):
    """Optional --ncov-check: verify exact-9-shell Hartlap covariance convergence on 4^3 and 5^3."""
    b1 = 1.0; b2 = 1.0 / (math.sqrt(2.0) * sd4); sig_e = math.sqrt(2.0) * sd4 / 5.0
    r4 = out["baseline_3d"][2]
    s4l, s4e = r4["shapes"]["local"]["sig_f_FL"], r4["shapes"]["equilateral"]["sig_f_FL"]
    sp4 = build_summary_spec(m4, n_bins=None, max_npt=4, include_oc=True, include_t_exch=False)
    rows4 = []
    for nc_b, nd_b in [(10000, 4000), (20000, 6000), (30000, 8000), (60000, 15000)]:
        res = compute_summary_fishers_blocks(
            m4, sp4, b1, b2, sig_e, shapes=("local", "equilateral"),
            n_blocks=5, n_cov_per_block=nc_b, n_deriv_pairs_per_block=nd_b,
            batch=5000, seed=9400 + nc_b,
        )
        row = {"n_cov_total": 5 * nc_b, "n_deriv_total": 10 * nd_b}
        for k in ("P+B", "P+B+T", "OC_3rd_full"):
            vl, ve = res["local"][k], res["equilateral"][k]
            row[k] = {
                "D": vl["D"], "hartlap": vl["hartlap"], "cond": vl["cond"],
                "R_loc": vl["sig_f"] / s4l, "se_loc": vl["sig_f_se_mc"] / s4l,
                "R_eq": ve["sig_f"] / s4e, "se_eq": ve["sig_f_se_mc"] / s4e,
            }
        rows4.append(row)
    L5 = math.pi * 5 / 0.35
    m5 = build_grid_model(3, 5, L=L5, spectrum="lcdm")
    sd5 = m5["sigma_d"]
    b1_5, b2_5, se_5 = 1.0, 1.0 / (math.sqrt(2.0) * sd5), math.sqrt(2.0) * sd5 / 5.0
    r5 = [r for r in out["grid_conv_3d"] if r["N_side"] == 5][0]
    s5l, s5e = r5["shapes"]["local"]["sig_f_FL"], r5["shapes"]["equilateral"]["sig_f_FL"]
    sp5 = build_summary_spec(m5, n_bins=None, max_npt=4, include_oc=True, include_t_exch=False)
    rows5 = []
    for nc_b, nd_b in [(15000, 4000), (30000, 8000), (60000, 12000)]:
        res = compute_summary_fishers_blocks(
            m5, sp5, b1_5, b2_5, se_5, shapes=("local", "equilateral"),
            n_blocks=5, n_cov_per_block=nc_b, n_deriv_pairs_per_block=nd_b,
            batch=5000, seed=9500 + nc_b,
        )
        row = {"n_cov_total": 5 * nc_b, "n_deriv_total": 10 * nd_b}
        for k in ("P+B", "P+B+T"):
            vl, ve = res["local"][k], res["equilateral"][k]
            row[k] = {
                "D": vl["D"], "hartlap": vl["hartlap"], "cond": vl["cond"],
                "R_loc": vl["sig_f"] / s5l, "se_loc": vl["sig_f_se_mc"] / s5l,
                "R_eq": ve["sig_f"] / s5e, "se_eq": ve["sig_f_se_mc"] / s5e,
            }
        rows5.append(row)
    out["ncov_conv_3d"] = {"4c": rows4, "5c": rows5}
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
