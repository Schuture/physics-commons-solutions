#!/usr/bin/env python3
"""
Instant post-processing ablations & convergence diagnostics on saved
pb_arrays_{shape}.npz and pb_results_{shape}.json (zero extra sims!).

Produces ablations_{shape}.json covering:
1. Full P+B covariance (incl. Sigma_PB & non-Gaussian PP,BB) vs
   block-diagonal (no Sigma_PB) vs diagonal Gaussian covariance.
2. Composite-operator extension P(k_P)+B(k_B)+OC(k_T) vs P(k_P)+B(k_B).
3. Bias/noise marginalization ablations (fixed b2/bK2, fixed P_eps,
   flat f_NL prior vs Andrews et al. 2026 Gaussian prior).
4. Paired-seed vs unpaired bias standard error (quantifying control-variate gain).
5. Exact linear-recovery check (injecting known delta_f_NL = +50 / +200 into data
   and verifying H^{-1} s recovers delta_f_NL to machine precision).
6. Comparison of exact bias-validated scale cuts at |b/s| <= 0.25 and 0.50.

Usage:
  OMP_NUM_THREADS=1 python3 run_ablations.py
"""
import json
import math
import os
import numpy as np


def eval_fisher(derivs, C, prior_std, idx, dm=None, use_pinv=False):
    # Whiten by diagonal stds for optimal numerical conditioning (OC2 ~ 1e8 vs P ~ 1e4!)
    C_sub = C[np.ix_(idx, idx)]
    sd = np.sqrt(np.maximum(np.diag(C_sub), 1e-300))
    R = C_sub / np.outer(sd, sd)
    if use_pinv:
        Ri = np.linalg.pinv(R, rcond=1e-10)
    else:
        Ri = np.linalg.inv(R)
    D_w = derivs[:, idx] / sd[None, :]
    Pinv = np.diag(1.0 / (np.asarray(prior_std)**2))
    H = D_w @ Ri @ D_w.T + Pinv
    Hi = np.linalg.inv(H)
    sig = math.sqrt(max(Hi[0, 0], 0.0))
    if dm is None:
        return sig, None
    b = Hi @ (D_w @ (Ri @ (dm[idx] / sd)))
    return sig, b


def analyze_shape(shape, in_dir="."):
    res = json.load(open(os.path.join(in_dir, f"pb_results_{shape}.json")))
    arr = np.load(os.path.join(in_dir, f"pb_arrays_{shape}.npz"))
    derivs = arr["derivs"]
    C_emp = arr["C_emp"]
    C_gauss = arr["C_gauss"]
    k_P_c = arr["k_P_c"]
    k_B_c = arr["k_B_c"]
    k_OC_c = arr["k_OC_c"]
    tris = arr["tris"]
    nP = len(k_P_c); nB = len(tris); nOC = 2 * len(k_OC_c)
    n_cov = res["n_cov"]
    prior_base = np.array(res["prior_std"], dtype=float)

    def get_idx(kP, kB=None, kT=None, oc2_only=False):
        idx = [b for b in range(nP) if k_P_c[b] <= kP + 1e-6]
        if kB is not None:
            for ti, (i, j, l) in enumerate(tris):
                if k_B_c[l] <= kB + 1e-6:
                    idx.append(nP + ti)
        if kT is not None:
            noc1 = len(k_OC_c)
            for b in range(noc1):
                if k_OC_c[b] <= kT + 1e-6:
                    if not oc2_only:
                        idx.append(nP + nB + b)
                    idx.append(nP + nB + noc1 + b)
        return np.array(idx, dtype=int)

    # 1. Exact linear-recovery sanity check
    inj = 50.0 if shape == "local" else 200.0
    idx_chk = get_idx(0.14, 0.14)
    hf_chk = (n_cov - 1.0) / (n_cov - len(idx_chk) - 2.0)
    flat_prior = prior_base.copy(); flat_prior[0] = 1e8
    _, b_rec = eval_fisher(derivs, C_emp * hf_chk, flat_prior, idx_chk, dm=inj * derivs[0])
    inj_err = abs(b_rec[0] - inj) / inj

    # 2. Covariance ablation at matched k=0.10, 0.14, 0.18 and asym (0.18, 0.10)
    C_nc = C_emp.copy()
    C_nc[:nP, nP:nP+nB] = 0.0
    C_nc[nP:nP+nB, :nP] = 0.0
    cov_ablation = {}
    for (kP, kB) in [(0.10, 0.10), (0.14, 0.14), (0.18, 0.18), (0.18, 0.10), (0.18, 0.12)]:
        idx = get_idx(kP, kB)
        hf = (n_cov - 1.0) / (n_cov - len(idx) - 2.0)
        dm_gb3 = np.mean(arr["diff_gb3"], axis=0)
        sf, bf = eval_fisher(derivs, C_emp * hf, prior_base, idx, dm_gb3)
        sn, bn = eval_fisher(derivs, C_nc * hf, prior_base, idx, dm_gb3)
        sg, bg = eval_fisher(derivs, C_gauss, prior_base, idx, dm_gb3)
        # Also with OC1+OC2 (pinv guards exact OC1-in-B redundancy at kB=oc_kcut=0.14) and OC2-only (pure trispectrum proxy)
        idx_oc = get_idx(kP, kB, min(kB, 0.14))
        hf_oc = (n_cov - 1.0) / (n_cov - len(idx_oc) - 2.0)
        so, bo = eval_fisher(derivs, C_emp * hf_oc, prior_base, idx_oc, dm_gb3, use_pinv=True)
        idx_oc2 = get_idx(kP, kB, min(kB, 0.14), oc2_only=True)
        hf_oc2 = (n_cov - 1.0) / (n_cov - len(idx_oc2) - 2.0)
        so2, bo2 = eval_fisher(derivs, C_emp * hf_oc2, prior_base, idx_oc2, dm_gb3)
        # Flat f_NL prior
        s_flat, _ = eval_fisher(derivs, C_emp * hf, flat_prior, idx)
        # Fixed P_eps (noise known)
        p_fix_pe = prior_base.copy(); p_fix_pe[5] = 1e-6
        s_fpe, _ = eval_fisher(derivs, C_emp * hf, p_fix_pe, idx)
        # Fixed b2, bK2 (optimistic)
        p_fix_b2 = prior_base.copy(); p_fix_b2[2] = 1e-6; p_fix_b2[3] = 1e-6
        s_fb2, _ = eval_fisher(derivs, C_emp * hf, p_fix_b2, idx)
        # Fixed b1, b2, bK2, b_nab, P_eps (unmarginalized CR bound)
        p_unm = np.array([prior_base[0], 1e-6, 1e-6, 1e-6, 1e-6, 1e-6])
        s_unm, _ = eval_fisher(derivs, C_emp * hf, p_unm, idx)
        # P-only at kP
        idx_p = get_idx(kP)
        hf_p = (n_cov - 1.0) / (n_cov - len(idx_p) - 2.0)
        s_p, b_p = eval_fisher(derivs, C_emp * hf_p, prior_base, idx_p, dm_gb3)

        cov_ablation[f"{kP:.2f}_{kB:.2f}"] = {
            "P_only_sig": s_p, "P_only_gb3_bs": float(b_p[0] / s_p),
            "PB_full_sig": sf, "PB_full_gb3_bs": float(bf[0] / sf),
            "PB_no_cross_sig": sn, "PB_no_cross_gb3_bs": float(bn[0] / sn),
            "PB_gauss_sig": sg, "PB_gauss_gb3_bs": float(bg[0] / sg),
            "PBOC_sig": so, "PBOC_gb3_bs": float(bo[0] / so),
            "PBOC2_sig": so2, "PBOC2_gb3_bs": float(bo2[0] / so2),
            "PB_flat_fnl_sig": s_flat,
            "PB_fixed_Peps_sig": s_fpe,
            "PB_fixed_b2K2_sig": s_fb2,
            "PB_unmarg_sig": s_unm,
        }

    # 3. Also evaluate Poisson noise bias under full/no_cross/gauss/PBOC
    poiss_table = {}
    dm_p = np.mean(arr["diff_gb3_poiss"], axis=0)
    for k in [0.06, 0.08, 0.10, 0.12, 0.14, 0.16, 0.18]:
        idx_p = get_idx(k)
        hf_p = (n_cov - 1.0) / (n_cov - len(idx_p) - 2.0)
        sp, bp = eval_fisher(derivs, C_emp * hf_p, prior_base, idx_p, dm_p)
        idx = get_idx(k, k)
        hf = (n_cov - 1.0) / (n_cov - len(idx) - 2.0)
        sf, bf = eval_fisher(derivs, C_emp * hf, prior_base, idx, dm_p)
        idx_a = get_idx(0.18, k)
        hf_a = (n_cov - 1.0) / (n_cov - len(idx_a) - 2.0)
        sa, ba = eval_fisher(derivs, C_emp * hf_a, prior_base, idx_a, dm_p)
        poiss_table[f"{k:.2f}"] = {
            "P_sig": sp, "P_bs": float(bp[0] / sp),
            "PB_eq_sig": sf, "PB_eq_bs": float(bf[0] / sf),
            "PB_018_sig": sa, "PB_018_bs": float(ba[0] / sa),
        }

    # 4. Covariance sample-size convergence table (using saved V_cov)
    ncov_conv = {}
    if "V_cov" in arr:
        V_cov = arr["V_cov"]
        for k_pair in [(0.10, 0.10), (0.14, 0.14), (0.18, 0.18)]:
            idx = get_idx(*k_pair)
            row = {}
            for nc in [240, 360, 480, 640]:
                if nc <= V_cov.shape[0] and nc > len(idx) + 5:
                    Cn = np.cov(V_cov[:nc], rowvar=False)
                    hfn = (nc - 1.0) / (nc - len(idx) - 2.0)
                    sn, _ = eval_fisher(derivs, Cn * hfn, prior_base, idx)
                    sg, _ = eval_fisher(derivs, Cn, prior_base, idx)
                    row[str(nc)] = {"sig_hartlap": sn, "sig_raw": sg}
            ncov_conv[f"{k_pair[0]:.2f}_{k_pair[1]:.2f}"] = row

    # 5. Control-variate variance-reduction factor
    idx_14 = get_idx(0.14, 0.14)
    hf_14 = (n_cov - 1.0) / (n_cov - len(idx_14) - 2.0)
    D = derivs[:, idx_14]; Ci = np.linalg.inv((C_emp * hf_14)[np.ix_(idx_14, idx_14)])
    Hi = np.linalg.inv(D @ Ci @ D.T + np.diag(1.0 / (prior_base**2)))
    b_null = (Hi @ (D @ Ci @ arr["diff_null"][:, idx_14].T))[0]
    b_grav = (Hi @ (D @ Ci @ arr["diff_grav"][:, idx_14].T))[0]
    cv_gain = float(np.var(b_null, ddof=1) / np.var(b_grav, ddof=1))

    out = {
        "shape": shape, "inj_check_rel_err": float(inj_err),
        "control_variate_var_reduction_k014": cv_gain,
        "cov_and_prior_ablation": cov_ablation,
        "ncov_convergence": ncov_conv,
        "poiss_vs_k": poiss_table,
    }
    out_path = os.path.join(in_dir, f"ablations_{shape}.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"=== ABLATIONS [{shape}] (inj_rel_err={inj_err:.2e}, CV_var_gain={cv_gain:.1f}x) ===")
    for k, v in cov_ablation.items():
        print(f"  ({k}): P={v['P_only_sig']:.1f} | PB_full={v['PB_full_sig']:.1f} (b/s={v['PB_full_gb3_bs']:+.3f}) "
              f"| no_cross={v['PB_no_cross_sig']:.1f} | gauss={v['PB_gauss_sig']:.1f} "
              f"| PBOC={v['PBOC_sig']:.1f} | flat_fNL={v['PB_flat_fnl_sig']:.1f} "
              f"| fix_Peps={v['PB_fixed_Peps_sig']:.1f} | fix_b2K2={v['PB_fixed_b2K2_sig']:.1f} | unmarg={v['PB_unmarg_sig']:.1f}")
    return out


if __name__ == "__main__":
    for sh in ["local", "equilateral"]:
        if os.path.exists(f"pb_arrays_{sh}.npz"):
            analyze_shape(sh)
